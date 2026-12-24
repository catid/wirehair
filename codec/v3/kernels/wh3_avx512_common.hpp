// Copyright (c) 2026 Christopher A. Taylor.  All rights reserved.
// BSD-3-Clause License.
#pragma once

// Shared 0-GFNI AVX-512F helpers included inside the anonymous namespace of
// `wh3_kernels_avx512.cpp` and `wh3_kernels_avx512_gfni.cpp` (0 weak/COMDAT symbols).

// Restores ds[0..p0-1] = L * y = b in-place inside L3 while ds[p0..n-1] == 0 (+0 B RAM).
// Note: UNPEEL_MASK (PREGATHERED | WANT_UNPEEL) is active strictly for K >= 4096 (exact degree 5, piv4 tape).
template <typename ColIdx>
WH3_AVX512_NOINLINE void avx512_unpeel_inplace_backward(const Wh3SparseStripPlanT<ColIdx>& plan,
                                                        uint8_t* WH3_RESTRICT ds) noexcept {
    if (!plan.has_piv4_tape()) return;
    const uint32_t p0 = plan.p0;
    const uint32_t pkt_count = plan.pkt_count;
    const uint32_t num_runs = plan.num_piv_runs;
    const uint32_t* WH3_RESTRICT runs = plan.piv_run_lens;
    const ColIdx* WH3_RESTRICT O = plan.O;
    const __m512i vzero = _mm512_setzero_si512();

    uint32_t step = 0u;
    uint32_t pkt  = 0u;
    for (uint32_t r = 0u; r < num_runs; ++r) {
        step += runs[r];
        pkt  += runs[r];
        if (step < p0) ++step;
    }

    auto walk_back_piv4 = WH3_ZMM_CAP(auto get4_fn) noexcept {
        for (uint32_t r = num_runs; r > 0u; --r) {
            while (step > pkt && static_cast<uint32_t>(O[step - 1u]) >= pkt_count) {
                --step;
                _mm512_storeu_si512(ds + static_cast<size_t>(step) * 64u, vzero);
            }
            const uint32_t cnt = runs[r - 1u];
            for (uint32_t k = 0u; k < cnt; ++k) {
                --step;
                --pkt;
                uint32_t c0, c1, c2, c3;
                get4_fn(pkt, c0, c1, c2, c3);
                const __m512i t0 = _mm512_ternarylogic_epi64(
                    _mm512_loadu_si512(ds + static_cast<size_t>(c0) * 64u),
                    _mm512_loadu_si512(ds + static_cast<size_t>(c1) * 64u),
                    _mm512_loadu_si512(ds + static_cast<size_t>(c2) * 64u), 0x96);
                const __m512i acc = _mm512_ternarylogic_epi64(
                    t0,
                    _mm512_loadu_si512(ds + static_cast<size_t>(c3) * 64u),
                    _mm512_loadu_si512(ds + static_cast<size_t>(step) * 64u), 0x96);
                _mm512_storeu_si512(ds + static_cast<size_t>(step) * 64u, acc);
            }
        }
    };
    if constexpr (sizeof(ColIdx) == 4u) {
        if (plan.piv4_lo16 != nullptr) {
            if (plan.piv4_hi4 == nullptr) {
                const uint16_t* WH3_RESTRICT p4_lo = plan.piv4_lo16;
                walk_back_piv4([&](uint32_t idx, uint32_t& c0, uint32_t& c1, uint32_t& c2, uint32_t& c3) noexcept {
                    const uint16_t* p = p4_lo + static_cast<size_t>(idx) * 4u;
                    c0 = p[0]; c1 = p[1]; c2 = p[2]; c3 = p[3];
                });
                return;
            }
            const uint16_t* WH3_RESTRICT p4_lo = plan.piv4_lo16;
            const uint8_t*  WH3_RESTRICT p4_hi = plan.piv4_hi4;
            walk_back_piv4([&](uint32_t idx, uint32_t& c0, uint32_t& c1, uint32_t& c2, uint32_t& c3) noexcept {
                const uint16_t* p = p4_lo + static_cast<size_t>(idx) * 4u;
                const uint32_t h  = p4_hi[idx];
                c0 = p[0]; c1 = p[1]; c2 = p[2]; c3 = p[3];
                if (h != 0u) [[unlikely]] {
                    c0 |= (h & 1u) << 16u;
                    c1 |= (h & 2u) << 15u;
                    c2 |= (h & 4u) << 14u;
                    c3 |= (h & 8u) << 13u;
                }
            });
            return;
        }
    }
    const ColIdx* WH3_RESTRICT p4_raw = plan.piv4_cols;
    walk_back_piv4([&](uint32_t idx, uint32_t& c0, uint32_t& c1, uint32_t& c2, uint32_t& c3) noexcept {
        const ColIdx* p = p4_raw + static_cast<size_t>(idx) * 4u;
        c0 = p[0]; c1 = p[1]; c2 = p[2]; c3 = p[3];
    });
}

template <typename ColIdx, typename Inputs, typename Next4Fn>
WH3_AVX512_NOINLINE void avx512_run_piv4_buckets_far_pf(const Wh3SparseStripPlanT<ColIdx>& plan,
                                                        Inputs input_ptrs,
                                                        size_t off,
                                                        uint8_t* WH3_RESTRICT const ds,
                                                        uint8_t* WH3_RESTRICT const rb0,
                                                        uint8_t* WH3_RESTRICT const rb1,
                                                        uint8_t* WH3_RESTRICT const rb2,
                                                        Next4Fn next4_fn) noexcept {
    const uint32_t p0 = plan.p0;
    const uint32_t pkt_count = plan.pkt_count;
    const uint32_t* WH3_RESTRICT const runs = plan.piv_run_lens;
    const uint32_t num_runs = plan.num_piv_runs;
    const ColIdx* WH3_RESTRICT const O = plan.O;
    const uint32_t* WH3_RESTRICT const pre_offsets = plan.pre_offsets;
    const ColIdx* WH3_RESTRICT const pre_cols = plan.pre_cols;
    const uint8_t* WH3_RESTRICT tc_ptr = plan.tag_coords_3;
    const __m512i vzero = _mm512_setzero_si512();

    uint32_t step = 0u;
    for (uint32_t run = 0u; run < num_runs; ++run) {
        const uint32_t end_step = step + runs[run];
        const uint32_t far_end = (end_step > 48u) ? (end_step - 48u) : 0u;
        const uint32_t pf_end  = (end_step > 16u) ? (end_step - 16u) : 0u;
        for (; step < far_end; ++step) {
            const uint8_t* pfp_far = input_ptrs[O[step + 48u]];
            if (pfp_far != nullptr) {
                _mm_prefetch(reinterpret_cast<const char*>(pfp_far + off), _MM_HINT_T2);
            }
            const uint8_t* pfp = input_ptrs[O[step + 16u]];
            if (pfp != nullptr) {
                _mm_prefetch(reinterpret_cast<const char*>(pfp + off), _MM_HINT_T0);
            }
            uint32_t c0, c1, c2, c3;
            next4_fn(c0, c1, c2, c3);
            const __m512i v0 = _mm512_loadu_si512(ds + static_cast<size_t>(c0) * 64u);
            const __m512i v1 = _mm512_loadu_si512(ds + static_cast<size_t>(c1) * 64u);
            const __m512i v2 = _mm512_loadu_si512(ds + static_cast<size_t>(c2) * 64u);
            const __m512i v3 = _mm512_loadu_si512(ds + static_cast<size_t>(c3) * 64u);
            const __m512i t0 = _mm512_ternarylogic_epi64(v0, v1, v2, 0x96);
            const uint8_t* sp_in = input_ptrs[O[step]];
            const __m512i vin = (sp_in != nullptr) ? _mm512_loadu_si512(sp_in + off) : vzero;
            const __m512i acc = _mm512_ternarylogic_epi64(t0, v3, vin, 0x96);
            _mm512_storeu_si512(ds + static_cast<size_t>(step) * 64u, acc);
            uint8_t* p0_b = rb0 + static_cast<size_t>(tc_ptr[0]) * 64u;
            uint8_t* p1_b = rb1 + static_cast<size_t>(tc_ptr[1]) * 64u;
            uint8_t* p2_b = rb2 + static_cast<size_t>(tc_ptr[2]) * 64u;
            tc_ptr += 3u;
            _mm512_storeu_si512(p0_b, _mm512_xor_si512(_mm512_loadu_si512(p0_b), acc));
            _mm512_storeu_si512(p1_b, _mm512_xor_si512(_mm512_loadu_si512(p1_b), acc));
            _mm512_storeu_si512(p2_b, _mm512_xor_si512(_mm512_loadu_si512(p2_b), acc));
        }
        for (; step < pf_end; ++step) {
            const uint8_t* pfp = input_ptrs[O[step + 16u]];
            if (pfp != nullptr) {
                _mm_prefetch(reinterpret_cast<const char*>(pfp + off), _MM_HINT_T0);
            }
            uint32_t c0, c1, c2, c3;
            next4_fn(c0, c1, c2, c3);
            const __m512i v0 = _mm512_loadu_si512(ds + static_cast<size_t>(c0) * 64u);
            const __m512i v1 = _mm512_loadu_si512(ds + static_cast<size_t>(c1) * 64u);
            const __m512i v2 = _mm512_loadu_si512(ds + static_cast<size_t>(c2) * 64u);
            const __m512i v3 = _mm512_loadu_si512(ds + static_cast<size_t>(c3) * 64u);
            const __m512i t0 = _mm512_ternarylogic_epi64(v0, v1, v2, 0x96);
            const uint8_t* sp_in = input_ptrs[O[step]];
            const __m512i vin = (sp_in != nullptr) ? _mm512_loadu_si512(sp_in + off) : vzero;
            const __m512i acc = _mm512_ternarylogic_epi64(t0, v3, vin, 0x96);
            _mm512_storeu_si512(ds + static_cast<size_t>(step) * 64u, acc);
            uint8_t* p0_b = rb0 + static_cast<size_t>(tc_ptr[0]) * 64u;
            uint8_t* p1_b = rb1 + static_cast<size_t>(tc_ptr[1]) * 64u;
            uint8_t* p2_b = rb2 + static_cast<size_t>(tc_ptr[2]) * 64u;
            tc_ptr += 3u;
            _mm512_storeu_si512(p0_b, _mm512_xor_si512(_mm512_loadu_si512(p0_b), acc));
            _mm512_storeu_si512(p1_b, _mm512_xor_si512(_mm512_loadu_si512(p1_b), acc));
            _mm512_storeu_si512(p2_b, _mm512_xor_si512(_mm512_loadu_si512(p2_b), acc));
        }
        for (; step < end_step; ++step) {
            uint32_t c0, c1, c2, c3;
            next4_fn(c0, c1, c2, c3);
            const __m512i v0 = _mm512_loadu_si512(ds + static_cast<size_t>(c0) * 64u);
            const __m512i v1 = _mm512_loadu_si512(ds + static_cast<size_t>(c1) * 64u);
            const __m512i v2 = _mm512_loadu_si512(ds + static_cast<size_t>(c2) * 64u);
            const __m512i v3 = _mm512_loadu_si512(ds + static_cast<size_t>(c3) * 64u);
            const __m512i t0 = _mm512_ternarylogic_epi64(v0, v1, v2, 0x96);
            const uint8_t* sp_in = input_ptrs[O[step]];
            const __m512i vin = (sp_in != nullptr) ? _mm512_loadu_si512(sp_in + off) : vzero;
            const __m512i acc = _mm512_ternarylogic_epi64(t0, v3, vin, 0x96);
            _mm512_storeu_si512(ds + static_cast<size_t>(step) * 64u, acc);
            uint8_t* p0_b = rb0 + static_cast<size_t>(tc_ptr[0]) * 64u;
            uint8_t* p1_b = rb1 + static_cast<size_t>(tc_ptr[1]) * 64u;
            uint8_t* p2_b = rb2 + static_cast<size_t>(tc_ptr[2]) * 64u;
            tc_ptr += 3u;
            _mm512_storeu_si512(p0_b, _mm512_xor_si512(_mm512_loadu_si512(p0_b), acc));
            _mm512_storeu_si512(p1_b, _mm512_xor_si512(_mm512_loadu_si512(p1_b), acc));
            _mm512_storeu_si512(p2_b, _mm512_xor_si512(_mm512_loadu_si512(p2_b), acc));
        }
        if (step < p0) {
            const uint32_t pr = static_cast<uint32_t>(O[step]) - pkt_count;
            const uint32_t beg = pre_offsets[pr];
            const uint32_t end = pre_offsets[pr + 1u];
            __m512i acc = vzero;
            if (end > beg) {
                const uint32_t last = end - 1u;
                for (uint32_t idx = beg; idx < last; ++idx) {
                    acc = _mm512_xor_si512(
                        acc, _mm512_loadu_si512(ds + static_cast<size_t>(pre_cols[idx]) * 64u));
                }
            }
            _mm512_storeu_si512(ds + static_cast<size_t>(step) * 64u, acc);
            uint8_t* p0_b = rb0 + static_cast<size_t>(tc_ptr[0]) * 64u;
            uint8_t* p1_b = rb1 + static_cast<size_t>(tc_ptr[1]) * 64u;
            uint8_t* p2_b = rb2 + static_cast<size_t>(tc_ptr[2]) * 64u;
            tc_ptr += 3u;
            _mm512_storeu_si512(p0_b, _mm512_xor_si512(_mm512_loadu_si512(p0_b), acc));
            _mm512_storeu_si512(p1_b, _mm512_xor_si512(_mm512_loadu_si512(p1_b), acc));
            _mm512_storeu_si512(p2_b, _mm512_xor_si512(_mm512_loadu_si512(p2_b), acc));
            ++step;
        }
    }
}
