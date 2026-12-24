// Copyright (c) 2026 Christopher A. Taylor.  All rights reserved.
// BSD-3-Clause License.
#pragma once

// Shared Strip64 in-L3 backward-unpeel helper included inside the anonymous namespace of
// `wh3_kernels_avx2.cpp`, `wh3_kernels_avx2_gfni.cpp`, and `wh3_kernels_neon.cpp` (0 weak/COMDAT symbols).

#if defined(_MSC_VER)
#define WH3_UNPEEL_NOINLINE __declspec(noinline)
#else
#define WH3_UNPEEL_NOINLINE __attribute__((noinline))
#endif

// Restores ds[0..p0-1] = L * y = b in-place inside L3 while ds[p0..n-1] == 0 (+0 B RAM).
// Active strictly for K >= 4096 (exact degree 5, piv4 tape).
template <typename ColIdx>
static WH3_UNPEEL_NOINLINE void strip64_unpeel_inplace_backward(const Wh3SparseStripPlanT<ColIdx>& plan,
                                                                uint8_t* WH3_RESTRICT ds) noexcept {
    if (!plan.has_piv4_tape()) return;
    const uint32_t p0 = plan.p0;
    const uint32_t pkt_count = plan.pkt_count;
    const uint32_t num_runs = plan.num_piv_runs;
    const uint32_t* WH3_RESTRICT runs = plan.piv_run_lens;
    const ColIdx* WH3_RESTRICT O = plan.O;
    const Strip64 vzero = strip64_zero();

    uint32_t step = 0u;
    uint32_t pkt  = 0u;
    for (uint32_t r = 0u; r < num_runs; ++r) {
        step += runs[r];
        pkt  += runs[r];
        if (step < p0) ++step;
    }

    auto walk_back_piv4 = [&](auto get4_fn) noexcept {
        for (uint32_t r = num_runs; r > 0u; --r) {
            while (step > pkt && static_cast<uint32_t>(O[step - 1u]) >= pkt_count) {
                --step;
                strip64_storeu(ds + static_cast<size_t>(step) * 64u, vzero);
            }
            const uint32_t cnt = runs[r - 1u];
            for (uint32_t k = 0u; k < cnt; ++k) {
                --step;
                --pkt;
                uint32_t c0, c1, c2, c3;
                get4_fn(pkt, c0, c1, c2, c3);
                Strip64 acc = strip64_loadu(ds + static_cast<size_t>(step) * 64u);
                acc = strip64_xor(acc, strip64_loadu(ds + static_cast<size_t>(c0) * 64u));
                acc = strip64_xor(acc, strip64_loadu(ds + static_cast<size_t>(c1) * 64u));
                acc = strip64_xor(acc, strip64_loadu(ds + static_cast<size_t>(c2) * 64u));
                acc = strip64_xor(acc, strip64_loadu(ds + static_cast<size_t>(c3) * 64u));
                strip64_storeu(ds + static_cast<size_t>(step) * 64u, acc);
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

#undef WH3_UNPEEL_NOINLINE
