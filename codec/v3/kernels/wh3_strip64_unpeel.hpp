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
#if !defined(WH3_STRIP64_SCHUR_ONLY)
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

#endif  // !defined(WH3_STRIP64_SCHUR_ONLY)

// WH-ALG-R4-01: Portable Strip64 homogeneous arity-pruned Pass-1 Schur solve into disjoint
// `y_stripe` (0 libc calls -> freestanding WASM reactor safe, <= 5 vector regs -> 0 spills).
template <typename ColIdx>
static WH3_UNPEEL_NOINLINE void strip64_schur_pass1_pregathered(
    const Wh3SparseStripPlanT<ColIdx>& plan,
    const uint8_t* WH3_RESTRICT rhs_stripe,
    uint8_t* WH3_RESTRICT y_stripe,
    uint8_t* WH3_RESTRICT buckets) noexcept {
    const uint32_t p0        = plan.p0;
    const uint32_t pkt_count = plan.pkt_count;
    const uint32_t m         = plan.m;
    const Strip64  vzero     = strip64_zero();
    uint8_t* WH3_RESTRICT const rb0 = buckets;
    uint8_t* WH3_RESTRICT const rb1 = buckets + static_cast<size_t>(m) * 64u;
    uint8_t* WH3_RESTRICT const rb2 = buckets + static_cast<size_t>(2u * m) * 64u;
    const uint8_t* WH3_RESTRICT tc_ptr = plan.tag_coords_3;
    const ColIdx* WH3_RESTRICT const O = plan.O;
    const uint32_t* WH3_RESTRICT const pre_offsets = plan.pre_offsets;
    const ColIdx* WH3_RESTRICT const pre_cols = plan.pre_cols;

    if (plan.has_piv4_tape()) {
        const uint32_t* WH3_RESTRICT const runs = plan.piv_run_lens;
        const uint32_t num_runs = plan.num_piv_runs;
        auto run_schur_piv4 = [&](auto next4_fn) noexcept {
            uint32_t step = 0u;
            for (uint32_t run = 0u; run < num_runs; ++run) {
                const uint32_t end_step = step + runs[run];
                for (; step < end_step; ++step) {
                    uint32_t c0, c1, c2, c3;
                    next4_fn(c0, c1, c2, c3);
                    Strip64 acc = strip64_loadu(rhs_stripe + static_cast<size_t>(step) * 64u);
                    if (sizeof(ColIdx) == 2u && ((plan.pad_reidx & WH3_STRIP_FLAG_PART_P0) != 0u)) {
                        if (c1 < p0) {
                            acc = strip64_xor(acc, strip64_xor(
                                strip64_loadu(y_stripe + static_cast<size_t>(c0) * 64u),
                                strip64_loadu(y_stripe + static_cast<size_t>(c1) * 64u)));
                            if (c2 < p0) {
                                if (c3 < p0) {
                                    acc = strip64_xor(acc, strip64_xor(
                                        strip64_loadu(y_stripe + static_cast<size_t>(c2) * 64u),
                                        strip64_loadu(y_stripe + static_cast<size_t>(c3) * 64u)));
                                } else {
                                    acc = strip64_xor(acc, strip64_loadu(y_stripe + static_cast<size_t>(c2) * 64u));
                                }
                            }
                        } else if (c0 < p0) {
                            acc = strip64_xor(acc, strip64_loadu(y_stripe + static_cast<size_t>(c0) * 64u));
                        }
                    } else {
                        if (c0 < p0) acc = strip64_xor(acc, strip64_loadu(y_stripe + static_cast<size_t>(c0) * 64u));
                        if (c1 < p0) acc = strip64_xor(acc, strip64_loadu(y_stripe + static_cast<size_t>(c1) * 64u));
                        if (c2 < p0) acc = strip64_xor(acc, strip64_loadu(y_stripe + static_cast<size_t>(c2) * 64u));
                        if (c3 < p0) acc = strip64_xor(acc, strip64_loadu(y_stripe + static_cast<size_t>(c3) * 64u));
                    }
                    strip64_storeu(y_stripe + static_cast<size_t>(step) * 64u, acc);
                    uint8_t* p0_b = rb0 + static_cast<size_t>(tc_ptr[0]) * 64u;
                    uint8_t* p1_b = rb1 + static_cast<size_t>(tc_ptr[1]) * 64u;
                    uint8_t* p2_b = rb2 + static_cast<size_t>(tc_ptr[2]) * 64u;
                    tc_ptr += 3u;
                    strip64_storeu(p0_b, strip64_xor(strip64_loadu(p0_b), acc));
                    strip64_storeu(p1_b, strip64_xor(strip64_loadu(p1_b), acc));
                    strip64_storeu(p2_b, strip64_xor(strip64_loadu(p2_b), acc));
                }
                if (step < p0) {
                    const uint32_t pr  = static_cast<uint32_t>(O[step]) - pkt_count;
                    const uint32_t beg = pre_offsets[pr];
                    const uint32_t end = pre_offsets[pr + 1u];
                    Strip64 acc = vzero;
                    if (end > beg) {
                        const uint32_t last = end - 1u;
                        for (uint32_t idx = beg; idx < last; ++idx) {
                            const uint32_t col = static_cast<uint32_t>(pre_cols[idx]);
                            if (col < p0) {
                                acc = strip64_xor(acc, strip64_loadu(y_stripe + static_cast<size_t>(col) * 64u));
                            }
                        }
                    }
                    strip64_storeu(y_stripe + static_cast<size_t>(step) * 64u, acc);
                    uint8_t* p0_b = rb0 + static_cast<size_t>(tc_ptr[0]) * 64u;
                    uint8_t* p1_b = rb1 + static_cast<size_t>(tc_ptr[1]) * 64u;
                    uint8_t* p2_b = rb2 + static_cast<size_t>(tc_ptr[2]) * 64u;
                    tc_ptr += 3u;
                    strip64_storeu(p0_b, strip64_xor(strip64_loadu(p0_b), acc));
                    strip64_storeu(p1_b, strip64_xor(strip64_loadu(p1_b), acc));
                    strip64_storeu(p2_b, strip64_xor(strip64_loadu(p2_b), acc));
                    ++step;
                }
            }
        };
        if constexpr (sizeof(ColIdx) == 4u) {
            if (plan.piv4_lo16 != nullptr) {
                if (plan.piv4_hi4 == nullptr) {
                    const uint16_t* WH3_RESTRICT p4_lo = plan.piv4_lo16;
                    run_schur_piv4([&](uint32_t& c0, uint32_t& c1, uint32_t& c2, uint32_t& c3) noexcept {
                        c0 = p4_lo[0]; c1 = p4_lo[1]; c2 = p4_lo[2]; c3 = p4_lo[3];
                        p4_lo += 4u;
                    });
                    return;
                }
                const uint16_t* WH3_RESTRICT p4_lo = plan.piv4_lo16;
                const uint8_t*  WH3_RESTRICT p4_hi = plan.piv4_hi4;
                run_schur_piv4([&](uint32_t& c0, uint32_t& c1, uint32_t& c2, uint32_t& c3) noexcept {
                    const uint32_t h = *p4_hi++;
                    c0 = p4_lo[0]; c1 = p4_lo[1]; c2 = p4_lo[2]; c3 = p4_lo[3];
                    p4_lo += 4u;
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
        run_schur_piv4([&](uint32_t& c0, uint32_t& c1, uint32_t& c2, uint32_t& c3) noexcept {
            c0 = p4_raw[0]; c1 = p4_raw[1]; c2 = p4_raw[2]; c3 = p4_raw[3];
            p4_raw += 4u;
        });
        return;
    }

    if (plan.piv5_cols != nullptr) {
        const ColIdx* WH3_RESTRICT p5 = plan.piv5_cols;
        const uint32_t* WH3_RESTRICT const runs = plan.piv_run_lens;
        const uint32_t num_runs = plan.num_piv_runs;
        uint32_t step = 0u;
        for (uint32_t run = 0u; run < num_runs; ++run) {
            const uint32_t end_step = step + runs[run];
            for (; step < end_step; ++step) {
                const uint32_t c0 = p5[0], c1 = p5[1], c2 = p5[2], c3 = p5[3], c4 = p5[4];
                p5 += 5u;
                Strip64 acc = strip64_loadu(rhs_stripe + static_cast<size_t>(step) * 64u);
                if (sizeof(ColIdx) == 2u && ((plan.pad_reidx & WH3_STRIP_FLAG_PART_P0) != 0u)) {
                    if (c1 < p0) {
                        acc = strip64_xor(acc, strip64_xor(
                            strip64_loadu(y_stripe + static_cast<size_t>(c0) * 64u),
                            strip64_loadu(y_stripe + static_cast<size_t>(c1) * 64u)));
                        if (c2 < p0) {
                            if (c3 < p0) {
                                acc = strip64_xor(acc, strip64_xor(
                                    strip64_loadu(y_stripe + static_cast<size_t>(c2) * 64u),
                                    strip64_loadu(y_stripe + static_cast<size_t>(c3) * 64u)));
                                if (c4 < p0) {
                                    acc = strip64_xor(acc, strip64_loadu(y_stripe + static_cast<size_t>(c4) * 64u));
                                }
                            } else {
                                acc = strip64_xor(acc, strip64_loadu(y_stripe + static_cast<size_t>(c2) * 64u));
                            }
                        }
                    } else if (c0 < p0) {
                        acc = strip64_xor(acc, strip64_loadu(y_stripe + static_cast<size_t>(c0) * 64u));
                    }
                } else {
                    if (c0 < p0) acc = strip64_xor(acc, strip64_loadu(y_stripe + static_cast<size_t>(c0) * 64u));
                    if (c1 < p0) acc = strip64_xor(acc, strip64_loadu(y_stripe + static_cast<size_t>(c1) * 64u));
                    if (c2 < p0) acc = strip64_xor(acc, strip64_loadu(y_stripe + static_cast<size_t>(c2) * 64u));
                    if (c3 < p0) acc = strip64_xor(acc, strip64_loadu(y_stripe + static_cast<size_t>(c3) * 64u));
                    if (c4 < p0) acc = strip64_xor(acc, strip64_loadu(y_stripe + static_cast<size_t>(c4) * 64u));
                }
                strip64_storeu(y_stripe + static_cast<size_t>(step) * 64u, acc);
                uint8_t* p0_b = rb0 + static_cast<size_t>(tc_ptr[0]) * 64u;
                uint8_t* p1_b = rb1 + static_cast<size_t>(tc_ptr[1]) * 64u;
                uint8_t* p2_b = rb2 + static_cast<size_t>(tc_ptr[2]) * 64u;
                tc_ptr += 3u;
                strip64_storeu(p0_b, strip64_xor(strip64_loadu(p0_b), acc));
                strip64_storeu(p1_b, strip64_xor(strip64_loadu(p1_b), acc));
                strip64_storeu(p2_b, strip64_xor(strip64_loadu(p2_b), acc));
            }
            if (step < p0) {
                const uint32_t pr  = static_cast<uint32_t>(O[step]) - pkt_count;
                const uint32_t beg = pre_offsets[pr];
                const uint32_t end = pre_offsets[pr + 1u];
                Strip64 acc = vzero;
                if (end > beg) {
                    const uint32_t last = end - 1u;
                    for (uint32_t idx = beg; idx < last; ++idx) {
                        const uint32_t col = static_cast<uint32_t>(pre_cols[idx]);
                        if (col < p0) {
                            acc = strip64_xor(acc, strip64_loadu(y_stripe + static_cast<size_t>(col) * 64u));
                        }
                    }
                }
                strip64_storeu(y_stripe + static_cast<size_t>(step) * 64u, acc);
                uint8_t* p0_b = rb0 + static_cast<size_t>(tc_ptr[0]) * 64u;
                uint8_t* p1_b = rb1 + static_cast<size_t>(tc_ptr[1]) * 64u;
                uint8_t* p2_b = rb2 + static_cast<size_t>(tc_ptr[2]) * 64u;
                tc_ptr += 3u;
                strip64_storeu(p0_b, strip64_xor(strip64_loadu(p0_b), acc));
                strip64_storeu(p1_b, strip64_xor(strip64_loadu(p1_b), acc));
                strip64_storeu(p2_b, strip64_xor(strip64_loadu(p2_b), acc));
                ++step;
            }
        }
        return;
    }

    for (uint32_t step = 0u; step < p0; ++step) {
        const uint32_t row = static_cast<uint32_t>(O[step]);
        Strip64 acc = strip64_loadu(rhs_stripe + static_cast<size_t>(step) * 64u);
        if (row < pkt_count) {
            const ColIdx* cs = plan.rx_supp + static_cast<size_t>(row) * plan.max_supp_deg;
            const uint32_t non_piv = (plan.max_supp_deg == 5u || cs[5] == col_sentinel<ColIdx>()) ? 4u : 5u;
            for (uint32_t t = 0u; t < non_piv; ++t) {
                const uint32_t col = static_cast<uint32_t>(cs[t]);
                if (col < p0) {
                    acc = strip64_xor(acc, strip64_loadu(y_stripe + static_cast<size_t>(col) * 64u));
                }
            }
        } else {
            const uint32_t pr  = row - pkt_count;
            const uint32_t beg = pre_offsets[pr];
            const uint32_t end = pre_offsets[pr + 1u];
            if (end > beg) {
                const uint32_t last = end - 1u;
                for (uint32_t idx = beg; idx < last; ++idx) {
                    const uint32_t col = static_cast<uint32_t>(pre_cols[idx]);
                    if (col < p0) {
                        acc = strip64_xor(acc, strip64_loadu(y_stripe + static_cast<size_t>(col) * 64u));
                    }
                }
            }
        }
        strip64_storeu(y_stripe + static_cast<size_t>(step) * 64u, acc);
        uint8_t* p0_b = rb0 + static_cast<size_t>(tc_ptr[0]) * 64u;
        uint8_t* p1_b = rb1 + static_cast<size_t>(tc_ptr[1]) * 64u;
        uint8_t* p2_b = rb2 + static_cast<size_t>(tc_ptr[2]) * 64u;
        tc_ptr += 3u;
        strip64_storeu(p0_b, strip64_xor(strip64_loadu(p0_b), acc));
        strip64_storeu(p1_b, strip64_xor(strip64_loadu(p1_b), acc));
        strip64_storeu(p2_b, strip64_xor(strip64_loadu(p2_b), acc));
    }
}

template <typename ColIdx>
static WH3_UNPEEL_NOINLINE void strip64_repeel_inplace_forward(
    const Wh3SparseStripPlanT<ColIdx>& plan,
    uint8_t* WH3_RESTRICT ds) noexcept {
    const uint32_t p0        = plan.p0;
    const uint32_t pkt_count = plan.pkt_count;
    const ColIdx* WH3_RESTRICT const O = plan.O;
    const uint32_t* WH3_RESTRICT const pre_offsets = plan.pre_offsets;
    const ColIdx* WH3_RESTRICT const pre_cols = plan.pre_cols;
    const Strip64 vzero = strip64_zero();

    if (plan.has_piv4_tape()) {
        Wh3Piv4Cursor<ColIdx> p4(plan);
        const uint32_t* WH3_RESTRICT const runs = plan.piv_run_lens;
        const uint32_t num_runs = plan.num_piv_runs;
        uint32_t step = 0u;
        for (uint32_t run = 0u; run < num_runs; ++run) {
            const uint32_t end_step = step + runs[run];
            for (; step < end_step; ++step) {
                uint32_t c0, c1, c2, c3;
                p4.next4(c0, c1, c2, c3);
                const Strip64 t01 = strip64_xor(strip64_loadu(ds + static_cast<size_t>(c0) * 64u),
                                                strip64_loadu(ds + static_cast<size_t>(c1) * 64u));
                const Strip64 t23 = strip64_xor(strip64_loadu(ds + static_cast<size_t>(c2) * 64u),
                                                strip64_loadu(ds + static_cast<size_t>(c3) * 64u));
                const Strip64 acc = strip64_xor(strip64_xor(t01, t23),
                                                strip64_loadu(ds + static_cast<size_t>(step) * 64u));
                strip64_storeu(ds + static_cast<size_t>(step) * 64u, acc);
            }
            if (step < p0) {
                const uint32_t pr  = static_cast<uint32_t>(O[step]) - pkt_count;
                const uint32_t beg = pre_offsets[pr];
                const uint32_t end = pre_offsets[pr + 1u];
                Strip64 acc = vzero;
                if (end > beg) {
                    const uint32_t last = end - 1u;
                    for (uint32_t idx = beg; idx < last; ++idx) {
                        acc = strip64_xor(acc, strip64_loadu(ds + static_cast<size_t>(pre_cols[idx]) * 64u));
                    }
                }
                strip64_storeu(ds + static_cast<size_t>(step) * 64u, acc);
                ++step;
            }
        }
        return;
    }

    if (plan.piv5_cols != nullptr) {
        const ColIdx* WH3_RESTRICT p5 = plan.piv5_cols;
        const uint32_t* WH3_RESTRICT const runs = plan.piv_run_lens;
        const uint32_t num_runs = plan.num_piv_runs;
        uint32_t step = 0u;
        for (uint32_t run = 0u; run < num_runs; ++run) {
            const uint32_t end_step = step + runs[run];
            for (; step < end_step; ++step) {
                const Strip64 t01 = strip64_xor(strip64_loadu(ds + static_cast<size_t>(p5[0]) * 64u),
                                                strip64_loadu(ds + static_cast<size_t>(p5[1]) * 64u));
                const Strip64 t23 = strip64_xor(strip64_loadu(ds + static_cast<size_t>(p5[2]) * 64u),
                                                strip64_loadu(ds + static_cast<size_t>(p5[3]) * 64u));
                const Strip64 t4v = strip64_xor(strip64_loadu(ds + static_cast<size_t>(p5[4]) * 64u),
                                                strip64_loadu(ds + static_cast<size_t>(step) * 64u));
                p5 += 5u;
                strip64_storeu(ds + static_cast<size_t>(step) * 64u, strip64_xor(strip64_xor(t01, t23), t4v));
            }
            if (step < p0) {
                const uint32_t pr  = static_cast<uint32_t>(O[step]) - pkt_count;
                const uint32_t beg = pre_offsets[pr];
                const uint32_t end = pre_offsets[pr + 1u];
                Strip64 acc = vzero;
                if (end > beg) {
                    const uint32_t last = end - 1u;
                    for (uint32_t idx = beg; idx < last; ++idx) {
                        acc = strip64_xor(acc, strip64_loadu(ds + static_cast<size_t>(pre_cols[idx]) * 64u));
                    }
                }
                strip64_storeu(ds + static_cast<size_t>(step) * 64u, acc);
                ++step;
            }
        }
        return;
    }

    for (uint32_t step = 0u; step < p0; ++step) {
        const uint32_t row = static_cast<uint32_t>(O[step]);
        Strip64 acc = strip64_loadu(ds + static_cast<size_t>(step) * 64u);
        if (row < pkt_count) {
            const ColIdx* cs = plan.rx_supp + static_cast<size_t>(row) * plan.max_supp_deg;
            const uint32_t non_piv = (plan.max_supp_deg == 5u || cs[5] == col_sentinel<ColIdx>()) ? 4u : 5u;
            for (uint32_t t = 0u; t < non_piv; ++t) {
                acc = strip64_xor(acc, strip64_loadu(ds + static_cast<size_t>(cs[t]) * 64u));
            }
        } else {
            const uint32_t pr  = row - pkt_count;
            const uint32_t beg = pre_offsets[pr];
            const uint32_t end = pre_offsets[pr + 1u];
            acc = vzero;
            if (end > beg) {
                const uint32_t last = end - 1u;
                for (uint32_t idx = beg; idx < last; ++idx) {
                    acc = strip64_xor(acc, strip64_loadu(ds + static_cast<size_t>(pre_cols[idx]) * 64u));
                }
            }
        }
        strip64_storeu(ds + static_cast<size_t>(step) * 64u, acc);
    }
}

#undef WH3_UNPEEL_NOINLINE
