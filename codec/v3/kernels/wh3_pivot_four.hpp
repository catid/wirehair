// Copyright (c) 2026 Christopher A. Taylor. All rights reserved.
// BSD-3-Clause License.
#pragma once

// Included inside the anonymous namespace of each AVX / NEON leaf.
// The generic panel and pencil operations still work on a single 64-byte
// stripe. Only the two walks over the sparse tape share index decoding.
#if defined(WH3_PIVOT_ZMM)
inline auto pivot_load(const uint8_t* p) noexcept { return _mm512_loadu_si512(p); }
inline auto pivot_zero() noexcept { return _mm512_setzero_si512(); }
inline auto pivot_xor(__m512i a, __m512i b) noexcept { return _mm512_xor_si512(a, b); }
inline void pivot_store(uint8_t* p, __m512i v) noexcept { _mm512_storeu_si512(p, v); }
#else
inline auto pivot_load(const uint8_t* p) noexcept { return strip64_loadu(p); }
inline auto pivot_zero() noexcept { return strip64_zero(); }
inline auto pivot_xor(Strip64 a, Strip64 b) noexcept { return strip64_xor(a, b); }
inline void pivot_store(uint8_t* p, Strip64 v) noexcept { strip64_storeu(p, v); }
#endif

template<bool Scatter, unsigned Taps>
#if defined(_MSC_VER)
__declspec(noinline)
#else
__attribute__((noinline))
#endif
void pivot_four(const Wh3SparseStripPlanU16& plan, const uint8_t* const* inputs,
                size_t off, uint8_t* base, uint8_t* buckets) noexcept {
    const size_t ds = size_t(plan.n + (plan.group_four == 1u ? 8u : 0u)) * 64u;
    const size_t bs = size_t(plan.m3_blk) * 512u;
    const auto* cols = Taps == 4 ? plan.piv4_cols : plan.piv5_cols;
    uint32_t step = 0;
    auto finish = [&](uint32_t g, auto x) {
        pivot_store(base + g * ds + step * 64u, x);
        if constexpr (Scatter) {
            const auto* tags = plan.tag_coords_3 + step * 3u;
            for (uint32_t b = 0; b < 3; ++b) {
                auto* dst = buckets + g * bs + (b * plan.m + tags[b]) * 64u;
                pivot_store(dst, pivot_xor(pivot_load(dst), x));
            }
        }
    };
    for (uint32_t run = 0; run < plan.num_piv_runs; ++run) {
        const uint32_t end = step + plan.piv_run_lens[run];
        for (; step < end; ++step, cols += Taps) {
#if defined(__GNUC__) || defined(__clang__)
            if (step + 12u < end) {
                const auto* next = inputs[plan.O[step + 12u]];
                if (next) {
                    __builtin_prefetch(next + off, 0, 3);
                    __builtin_prefetch(next + off + 64u, 0, 3);
                    __builtin_prefetch(next + off + 128u, 0, 3);
                    __builtin_prefetch(next + off + 192u, 0, 3);
                }
            }
#endif
            const auto* src = inputs[plan.O[step]];
            const size_t a = cols[0] * 64u, b = cols[1] * 64u;
            const size_t c = cols[2] * 64u, d = cols[3] * 64u;
            // Unrolling all four scatter updates at once spills vector
            // temporaries in GCC 13. Keep at most two stripes live.
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC unroll 2
#endif
            for (uint32_t g = 0; g < 4; ++g) {
                const auto* stripe = base + g * ds;
                auto v = src ? pivot_load(src + off + g * 64u) : pivot_zero();
                v = pivot_xor(v, pivot_xor(pivot_load(stripe + a), pivot_load(stripe + b)));
                v = pivot_xor(v, pivot_xor(pivot_load(stripe + c), pivot_load(stripe + d)));
                if constexpr (Taps == 5) v = pivot_xor(v, pivot_load(stripe + cols[4] * 64u));
                finish(g, v);
            }
        }
        if (step == plan.p0) break;
        const uint32_t row = plan.O[step] - plan.pkt_count;
        const auto beg = plan.pre_offsets[row], limit = plan.pre_offsets[row + 1u];
        for (uint32_t g = 0; g < 4; ++g) {
            auto v = pivot_zero();
            // The pivot itself is the last element of the remapped row.
            for (uint32_t j = beg; j + 1u < limit; ++j)
                v = pivot_xor(v, pivot_load(base + g * ds + plan.pre_cols[j] * 64u));
            finish(g, v);
        }
        ++step;
    }
}

template<class Solve>
#if defined(WH3_SOLVE_FOUR_NOINLINE)
#if defined(_MSC_VER)
__declspec(noinline)
#else
__attribute__((noinline))
#endif
#endif
bool solve_four_strips(const Wh3SparseStripPlanU16& plan, const uint8_t* const* inputs,
                       size_t off, uint8_t* base, uint8_t* w_buf, uint8_t* shared, uint8_t* ab, Solve solve) noexcept {
    const size_t ds = size_t(plan.n + (plan.group_four == 1u ? 8u : 0u)) * 64u;
    const size_t bs = size_t(plan.m3_blk) * 512u;
    const bool composed = plan.composed_Z_panels && plan.q_chk == 0u &&
                          (plan.r_blk == 0u || plan.composed_W_panels);
    if (!composed) {
        for (unsigned g = 0; g < 4; ++g)
            std::memset(base + g * ds + plan.p0 * 64u, 0, plan.u * 64u);
        std::memset(shared, 0, 4u * bs);
        if (plan.piv5_cols) pivot_four<true, 5>(plan, inputs, off, base, shared);
        else pivot_four<true, 4>(plan, inputs, off, base, shared);
    }
    // Consume buckets backwards. Each panel solve may reclaim its own
    // buckets and all higher addresses, so only three extra slices are live.
    for (unsigned g = 4; g-- > 0;) {
        auto* stripe = base + g * ds;
        uint8_t* wb = (plan.group_four == 1u) ? (stripe + plan.p0 * 64u) : w_buf;
        if (!solve(&plan, inputs, off + g * 64u, 64u, stripe, wb,
                   shared + g * bs, ab)) return false;
    }
    if (plan.out_proj == nullptr) {
        if (plan.piv5_cols) pivot_four<false, 5>(plan, inputs, off, base, nullptr);
        else pivot_four<false, 4>(plan, inputs, off, base, nullptr);
    }
    return true;
}
