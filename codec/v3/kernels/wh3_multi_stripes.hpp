// Copyright (c) 2026 Christopher A. Taylor.  All rights reserved.
// BSD-3-Clause License.
#pragma once

// Multi-stripe 0-GFNI sparse degree-5/6 bulk repair emitter included inside the
// anonymous namespace of avx512_gfni, avx512, avx2_gfni, avx2, and neon
// leaf TUs (0 weak/COMDAT symbols, 0 vector register spills).

#if defined(_MSC_VER)
#define WH3_MULTI_NOINLINE __declspec(noinline)
#else
#define WH3_MULTI_NOINLINE __attribute__((noinline))
#endif

#if defined(WH3_MULTI_ZMM)

template <typename ColIdx, uint32_t Deg>
static WH3_MULTI_NOINLINE void wh3_emit_multi_stripes_t(const uint8_t* table,
                                                        size_t ds,
                                                        const ColIdx* cols,
                                                        uint32_t count,
                                                        uint8_t* out,
                                                        size_t stride,
                                                        size_t off,
                                                        uint32_t num_s,
                                                        bool stream_nt,
                                                        bool fence_nt) noexcept {
    static_assert(Deg == 5u || Deg == 6u, "Deg must be 5 or 6");
    if (count == 0u || num_s == 0u) return;
    const bool aligned_nt = stream_nt &&
        ((reinterpret_cast<uintptr_t>(out + off) & 63u) == 0u) &&
        ((stride & 63u) == 0u);
    // Skip software prefetches when 4 stripes of d_table already fit in L1D (pm.k <= 128).
    const bool do_pf = (ds > 12288u);

    auto combine_zmm = [](const uint8_t* d, size_t a0, size_t a1, size_t a2,
                          size_t a3, size_t a4, size_t a5, bool has5) noexcept -> __m512i {
        const __m512i t0 = _mm512_ternarylogic_epi64(
            _mm512_loadu_si512(d + a0), _mm512_loadu_si512(d + a1), _mm512_loadu_si512(d + a2), 0x96);
        if constexpr (Deg == 5u) {
            (void)a5; (void)has5;
            return _mm512_ternarylogic_epi64(t0, _mm512_loadu_si512(d + a3), _mm512_loadu_si512(d + a4), 0x96);
        } else {
            if (has5) {
                const __m512i t1 = _mm512_ternarylogic_epi64(
                    _mm512_loadu_si512(d + a3), _mm512_loadu_si512(d + a4), _mm512_loadu_si512(d + a5), 0x96);
                return _mm512_xor_si512(t0, t1);
            }
            return _mm512_ternarylogic_epi64(t0, _mm512_loadu_si512(d + a3), _mm512_loadu_si512(d + a4), 0x96);
        }
    };

    if ((num_s & 3u) == 0u) {
        if (!aligned_nt && !do_pf) {
            uint8_t* dst_base = out + off;
            const uint8_t* t_cur = table;
            for (uint32_t s = 0u; s < num_s; s += 4u, t_cur += 4u * ds, dst_base += 256u) {
                const uint8_t* d0 = t_cur;
                const uint8_t* d1 = t_cur + ds;
                const uint8_t* d2 = t_cur + 2u * ds;
                const uint8_t* d3 = t_cur + 3u * ds;
                for (uint32_t i = 0u; i < count; ++i) {
                    const ColIdx* c = cols + static_cast<size_t>(i) * Deg;
                    const size_t a0 = static_cast<size_t>(c[0]) * 64u;
                    const size_t a1 = static_cast<size_t>(c[1]) * 64u;
                    const size_t a2 = static_cast<size_t>(c[2]) * 64u;
                    const size_t a3 = static_cast<size_t>(c[3]) * 64u;
                    const size_t a4 = static_cast<size_t>(c[4]) * 64u;
                    bool has5 = false;
                    size_t a5 = 0u;
                    if constexpr (Deg == 6u) {
                        has5 = (c[5] != col_sentinel<ColIdx>());
                        a5   = has5 ? (static_cast<size_t>(c[5]) * 64u) : 0u;
                    }
                    const __m512i x0 = combine_zmm(d0, a0, a1, a2, a3, a4, a5, has5);
                    const __m512i x1 = combine_zmm(d1, a0, a1, a2, a3, a4, a5, has5);
                    const __m512i x2 = combine_zmm(d2, a0, a1, a2, a3, a4, a5, has5);
                    const __m512i x3 = combine_zmm(d3, a0, a1, a2, a3, a4, a5, has5);
                    uint8_t* dst = dst_base + static_cast<size_t>(i) * stride;
                    _mm512_storeu_si512(dst +   0u, x0);
                    _mm512_storeu_si512(dst +  64u, x1);
                    _mm512_storeu_si512(dst + 128u, x2);
                    _mm512_storeu_si512(dst + 192u, x3);
                }
            }
            return;
        }
        uint8_t* dst_base = out + off;
        const uint8_t* t_cur = table;
        for (uint32_t s = 0u; s < num_s; s += 4u, t_cur += 4u * ds, dst_base += 256u) {
            const uint8_t* d0 = t_cur;
            const uint8_t* d1 = t_cur + ds;
            const uint8_t* d2 = t_cur + 2u * ds;
            const uint8_t* d3 = t_cur + 3u * ds;
            for (uint32_t i = 0u; i < count; ++i) {
                if (do_pf && i + 3u < count) {
                    const ColIdx* cn = cols + static_cast<size_t>(i + 3u) * Deg;
                    for (uint32_t k = 0u; k < 5u; ++k) {
                        const size_t ak = static_cast<size_t>(cn[k]) * 64u;
                        _mm_prefetch(reinterpret_cast<const char*>(d0 + ak), _MM_HINT_T0);
                        _mm_prefetch(reinterpret_cast<const char*>(d1 + ak), _MM_HINT_T0);
                        _mm_prefetch(reinterpret_cast<const char*>(d2 + ak), _MM_HINT_T0);
                        _mm_prefetch(reinterpret_cast<const char*>(d3 + ak), _MM_HINT_T0);
                    }
                    if constexpr (Deg == 6u) {
                        if (cn[5] != col_sentinel<ColIdx>()) {
                            const size_t a5p = static_cast<size_t>(cn[5]) * 64u;
                            _mm_prefetch(reinterpret_cast<const char*>(d0 + a5p), _MM_HINT_T0);
                            _mm_prefetch(reinterpret_cast<const char*>(d1 + a5p), _MM_HINT_T0);
                            _mm_prefetch(reinterpret_cast<const char*>(d2 + a5p), _MM_HINT_T0);
                            _mm_prefetch(reinterpret_cast<const char*>(d3 + a5p), _MM_HINT_T0);
                        }
                    }
                }
                const ColIdx* c = cols + static_cast<size_t>(i) * Deg;
                const size_t a0 = static_cast<size_t>(c[0]) * 64u;
                const size_t a1 = static_cast<size_t>(c[1]) * 64u;
                const size_t a2 = static_cast<size_t>(c[2]) * 64u;
                const size_t a3 = static_cast<size_t>(c[3]) * 64u;
                const size_t a4 = static_cast<size_t>(c[4]) * 64u;
                bool has5 = false;
                size_t a5 = 0u;
                if constexpr (Deg == 6u) {
                    has5 = (c[5] != col_sentinel<ColIdx>());
                    a5   = has5 ? (static_cast<size_t>(c[5]) * 64u) : 0u;
                }
                const __m512i x0 = combine_zmm(d0, a0, a1, a2, a3, a4, a5, has5);
                const __m512i x1 = combine_zmm(d1, a0, a1, a2, a3, a4, a5, has5);
                const __m512i x2 = combine_zmm(d2, a0, a1, a2, a3, a4, a5, has5);
                const __m512i x3 = combine_zmm(d3, a0, a1, a2, a3, a4, a5, has5);
                uint8_t* dst = dst_base + static_cast<size_t>(i) * stride;
                if (aligned_nt) {
                    _mm512_stream_si512(reinterpret_cast<__m512i*>(dst +   0u), x0);
                    _mm512_stream_si512(reinterpret_cast<__m512i*>(dst +  64u), x1);
                    _mm512_stream_si512(reinterpret_cast<__m512i*>(dst + 128u), x2);
                    _mm512_stream_si512(reinterpret_cast<__m512i*>(dst + 192u), x3);
                } else {
                    _mm512_storeu_si512(dst +   0u, x0);
                    _mm512_storeu_si512(dst +  64u, x1);
                    _mm512_storeu_si512(dst + 128u, x2);
                    _mm512_storeu_si512(dst + 192u, x3);
                }
            }
        }
        if (aligned_nt && fence_nt) _mm_sfence();
        return;
    }

    if (num_s == 2u) {
        const uint8_t* d0 = table;
        const uint8_t* d1 = table + ds;
        uint8_t* dst_base = out + off;
        for (uint32_t i = 0u; i < count; ++i) {
            if (do_pf && i + 4u < count) {
                const ColIdx* cn = cols + static_cast<size_t>(i + 4u) * Deg;
                for (uint32_t k = 0u; k < 5u; ++k) {
                    const size_t ak = static_cast<size_t>(cn[k]) * 64u;
                    _mm_prefetch(reinterpret_cast<const char*>(d0 + ak), _MM_HINT_T0);
                    _mm_prefetch(reinterpret_cast<const char*>(d1 + ak), _MM_HINT_T0);
                }
                if constexpr (Deg == 6u) {
                    if (cn[5] != col_sentinel<ColIdx>()) {
                        const size_t a5p = static_cast<size_t>(cn[5]) * 64u;
                        _mm_prefetch(reinterpret_cast<const char*>(d0 + a5p), _MM_HINT_T0);
                        _mm_prefetch(reinterpret_cast<const char*>(d1 + a5p), _MM_HINT_T0);
                    }
                }
            }
            const ColIdx* c = cols + static_cast<size_t>(i) * Deg;
            const size_t a0 = static_cast<size_t>(c[0]) * 64u;
            const size_t a1 = static_cast<size_t>(c[1]) * 64u;
            const size_t a2 = static_cast<size_t>(c[2]) * 64u;
            const size_t a3 = static_cast<size_t>(c[3]) * 64u;
            const size_t a4 = static_cast<size_t>(c[4]) * 64u;
            bool has5 = false;
            size_t a5 = 0u;
            if constexpr (Deg == 6u) {
                has5 = (c[5] != col_sentinel<ColIdx>());
                a5   = has5 ? (static_cast<size_t>(c[5]) * 64u) : 0u;
            }
            const __m512i x0 = combine_zmm(d0, a0, a1, a2, a3, a4, a5, has5);
            const __m512i x1 = combine_zmm(d1, a0, a1, a2, a3, a4, a5, has5);
            uint8_t* dst = dst_base + static_cast<size_t>(i) * stride;
            if (aligned_nt) {
                _mm512_stream_si512(reinterpret_cast<__m512i*>(dst +  0u), x0);
                _mm512_stream_si512(reinterpret_cast<__m512i*>(dst + 64u), x1);
            } else {
                _mm512_storeu_si512(dst +  0u, x0);
                _mm512_storeu_si512(dst + 64u, x1);
            }
        }
        if (aligned_nt && fence_nt) _mm_sfence();
        return;
    }

    for (uint32_t i = 0u; i < count; ++i) {
        if (do_pf && i + 4u < count) {
            const ColIdx* cn = cols + static_cast<size_t>(i + 4u) * Deg;
            for (uint32_t k = 0u; k < 5u; ++k) {
                const size_t ak = static_cast<size_t>(cn[k]) * 64u;
                for (uint32_t g = 0u; g < num_s; ++g) {
                    _mm_prefetch(reinterpret_cast<const char*>(table + static_cast<size_t>(g) * ds + ak), _MM_HINT_T0);
                }
            }
            if constexpr (Deg == 6u) {
                if (cn[5] != col_sentinel<ColIdx>()) {
                    const size_t a5p = static_cast<size_t>(cn[5]) * 64u;
                    for (uint32_t g = 0u; g < num_s; ++g) {
                        _mm_prefetch(reinterpret_cast<const char*>(table + static_cast<size_t>(g) * ds + a5p), _MM_HINT_T0);
                    }
                }
            }
        }
        const ColIdx* c = cols + static_cast<size_t>(i) * Deg;
        const size_t a0 = static_cast<size_t>(c[0]) * 64u;
        const size_t a1 = static_cast<size_t>(c[1]) * 64u;
        const size_t a2 = static_cast<size_t>(c[2]) * 64u;
        const size_t a3 = static_cast<size_t>(c[3]) * 64u;
        const size_t a4 = static_cast<size_t>(c[4]) * 64u;
        bool has5 = false;
        size_t a5 = 0u;
        if constexpr (Deg == 6u) {
            has5 = (c[5] != col_sentinel<ColIdx>());
            a5   = has5 ? (static_cast<size_t>(c[5]) * 64u) : 0u;
        }
        uint8_t* dst = out + static_cast<size_t>(i) * stride + off;
        for (uint32_t g = 0u; g < num_s; ++g) {
            const uint8_t* dg = table + static_cast<size_t>(g) * ds;
            const __m512i x   = combine_zmm(dg, a0, a1, a2, a3, a4, a5, has5);
            if (aligned_nt) {
                _mm512_stream_si512(reinterpret_cast<__m512i*>(dst + static_cast<size_t>(g) * 64u), x);
            } else {
                _mm512_storeu_si512(dst + static_cast<size_t>(g) * 64u, x);
            }
        }
    }
    if (aligned_nt && fence_nt) _mm_sfence();
}

#elif defined(WH3_MULTI_AVX2)

template <typename ColIdx, uint32_t Deg>
static WH3_MULTI_NOINLINE void wh3_emit_multi_stripes_t(const uint8_t* table,
                                                        size_t ds,
                                                        const ColIdx* cols,
                                                        uint32_t count,
                                                        uint8_t* out,
                                                        size_t stride,
                                                        size_t off,
                                                        uint32_t num_s,
                                                        bool stream_nt,
                                                        bool fence_nt) noexcept {
    static_assert(Deg == 5u || Deg == 6u, "Deg must be 5 or 6");
    if (count == 0u || num_s == 0u) return;
    const bool aligned_nt = stream_nt &&
        ((reinterpret_cast<uintptr_t>(out + off) & 63u) == 0u) &&
        ((stride & 63u) == 0u);
    const bool do_pf = (ds > 12288u);

    const uint32_t step_s = (num_s > 4u && (num_s & 3u) == 0u) ? 4u : num_s;
    for (uint32_t s0 = 0u; s0 < num_s; s0 += step_s) {
        const uint8_t* t_base = table + static_cast<size_t>(s0) * ds;
        uint8_t* dst_base     = out + off + static_cast<size_t>(s0) * 64u;
        // Compute and store one 64 B stripe at a time per packet so at most 6 YMMs
        // are live simultaneously (0 YMM spills on System V and Windows x64 ABIs).
        for (uint32_t i = 0u; i < count; ++i) {
            if (do_pf && i + 4u < count) {
                const ColIdx* cn = cols + static_cast<size_t>(i + 4u) * Deg;
                const size_t p0 = static_cast<size_t>(cn[0]) * 64u;
                const size_t p1 = static_cast<size_t>(cn[1]) * 64u;
                for (uint32_t g = 0u; g < step_s; ++g) {
                    const uint8_t* dg = t_base + static_cast<size_t>(g) * ds;
                    _mm_prefetch(reinterpret_cast<const char*>(dg + p0), _MM_HINT_T0);
                    _mm_prefetch(reinterpret_cast<const char*>(dg + p1), _MM_HINT_T0);
                    if constexpr (Deg == 6u) {
                        if (cn[5] != col_sentinel<ColIdx>()) {
                            _mm_prefetch(reinterpret_cast<const char*>(dg + static_cast<size_t>(cn[5]) * 64u), _MM_HINT_T0);
                        }
                    }
                }
            }
            const ColIdx* c = cols + static_cast<size_t>(i) * Deg;
            const size_t a0 = static_cast<size_t>(c[0]) * 64u;
            const size_t a1 = static_cast<size_t>(c[1]) * 64u;
            const size_t a2 = static_cast<size_t>(c[2]) * 64u;
            const size_t a3 = static_cast<size_t>(c[3]) * 64u;
            const size_t a4 = static_cast<size_t>(c[4]) * 64u;
            bool has5 = false;
            size_t a5 = 0u;
            if constexpr (Deg == 6u) {
                has5 = (c[5] != col_sentinel<ColIdx>());
                a5   = has5 ? (static_cast<size_t>(c[5]) * 64u) : 0u;
            }
            uint8_t* dst = dst_base + static_cast<size_t>(i) * stride;
            for (uint32_t g = 0u; g < step_s; ++g) {
                const uint8_t* dg = t_base + static_cast<size_t>(g) * ds;
                const Strip64 t01 = strip64_xor(strip64_loadu(dg + a0), strip64_loadu(dg + a1));
                const Strip64 t23 = strip64_xor(strip64_loadu(dg + a2), strip64_loadu(dg + a3));
                Strip64 acc = strip64_xor(strip64_xor(t01, t23), strip64_loadu(dg + a4));
                if constexpr (Deg == 6u) {
                    if (has5) acc = strip64_xor(acc, strip64_loadu(dg + a5));
                }
                uint8_t* p = dst + static_cast<size_t>(g) * 64u;
                if (aligned_nt) {
                    _mm256_stream_si256(reinterpret_cast<__m256i*>(p), acc.lo);
                    _mm256_stream_si256(reinterpret_cast<__m256i*>(p + 32u), acc.hi);
                } else {
                    strip64_storeu(p, acc);
                }
            }
        }
    }
    if (aligned_nt && fence_nt) _mm_sfence();
}

#elif defined(WH3_MULTI_NEON)

template <typename ColIdx, uint32_t Deg>
static WH3_MULTI_NOINLINE void wh3_emit_multi_stripes_t(const uint8_t* table,
                                                        size_t ds,
                                                        const ColIdx* cols,
                                                        uint32_t count,
                                                        uint8_t* out,
                                                        size_t stride,
                                                        size_t off,
                                                        uint32_t num_s,
                                                        bool stream_nt,
                                                        bool fence_nt) noexcept {
    static_assert(Deg == 5u || Deg == 6u, "Deg must be 5 or 6");
    if (count == 0u || num_s == 0u) return;
    const bool aligned_nt = stream_nt &&
        ((reinterpret_cast<uintptr_t>(out + off) & 15u) == 0u) &&
        ((stride & 15u) == 0u);
    const bool do_pf = (ds > 12288u);

    const uint32_t step_s = (num_s > 4u && (num_s & 3u) == 0u) ? 4u : num_s;
    for (uint32_t s0 = 0u; s0 < num_s; s0 += step_s) {
        const uint8_t* t_base = table + static_cast<size_t>(s0) * ds;
        uint8_t* dst_base     = out + off + static_cast<size_t>(s0) * 64u;
        // Finish each 64 B stripe before loading the next so <= 12 Q-registers are live
        // (0 Q-register spills on AArch64; uses EOR3 automatically in WH3_NEON_SHA3_TU).
        for (uint32_t i = 0u; i < count; ++i) {
#if defined(__GNUC__) || defined(__clang__)
            if (do_pf && i + 4u < count) {
                const ColIdx* cn = cols + static_cast<size_t>(i + 4u) * Deg;
                const size_t p0 = static_cast<size_t>(cn[0]) * 64u;
                const size_t p1 = static_cast<size_t>(cn[1]) * 64u;
                for (uint32_t g = 0u; g < step_s; ++g) {
                    const uint8_t* dg = t_base + static_cast<size_t>(g) * ds;
                    __builtin_prefetch(dg + p0, 0, 3);
                    __builtin_prefetch(dg + p1, 0, 3);
                    if constexpr (Deg == 6u) {
                        if (cn[5] != col_sentinel<ColIdx>()) {
                            __builtin_prefetch(dg + static_cast<size_t>(cn[5]) * 64u, 0, 3);
                        }
                    }
                }
            }
#endif
            const ColIdx* c = cols + static_cast<size_t>(i) * Deg;
            const size_t a0 = static_cast<size_t>(c[0]) * 64u;
            const size_t a1 = static_cast<size_t>(c[1]) * 64u;
            const size_t a2 = static_cast<size_t>(c[2]) * 64u;
            const size_t a3 = static_cast<size_t>(c[3]) * 64u;
            const size_t a4 = static_cast<size_t>(c[4]) * 64u;
            bool has5 = false;
            size_t a5 = 0u;
            if constexpr (Deg == 6u) {
                has5 = (c[5] != col_sentinel<ColIdx>());
                a5   = has5 ? (static_cast<size_t>(c[5]) * 64u) : 0u;
            }
            uint8_t* dst = dst_base + static_cast<size_t>(i) * stride;
            for (uint32_t g = 0u; g < step_s; ++g) {
                const uint8_t* dg = t_base + static_cast<size_t>(g) * ds;
                Strip64 acc = emit_xor3(strip64_loadu(dg + a0), strip64_loadu(dg + a1), strip64_loadu(dg + a2));
                if constexpr (Deg == 5u) {
                    acc = emit_xor3(acc, strip64_loadu(dg + a3), strip64_loadu(dg + a4));
                } else {
                    if (has5) {
                        const Strip64 t1 = emit_xor3(strip64_loadu(dg + a3), strip64_loadu(dg + a4), strip64_loadu(dg + a5));
                        acc = strip64_xor(acc, t1);
                    } else {
                        acc = emit_xor3(acc, strip64_loadu(dg + a3), strip64_loadu(dg + a4));
                    }
                }
                uint8_t* p = dst + static_cast<size_t>(g) * 64u;
                if (aligned_nt) {
                    strip64_store_nt(p, acc);
                } else {
                    strip64_storeu(p, acc);
                }
            }
        }
    }
#if defined(__GNUC__) || defined(__clang__)
    if (aligned_nt && fence_nt) {
        __asm__ volatile("dmb ishst" ::: "memory");
    }
#else
    (void)fence_nt;
#endif
}

#endif

template <typename ColIdx>
inline void wh3_emit_multi_stripes_dispatch(const uint8_t* table,
                                            size_t ds,
                                            const ColIdx* cols,
                                            uint32_t count,
                                            uint32_t deg,
                                            uint8_t* out,
                                            size_t stride,
                                            size_t off,
                                            uint32_t num_s,
                                            bool stream_nt,
                                            bool fence_nt) noexcept {
    if (deg == 5u) {
        wh3_emit_multi_stripes_t<ColIdx, 5u>(table, ds, cols, count, out, stride, off, num_s, stream_nt, fence_nt);
    } else if (deg == 6u) {
        wh3_emit_multi_stripes_t<ColIdx, 6u>(table, ds, cols, count, out, stride, off, num_s, stream_nt, fence_nt);
    }
}

#undef WH3_MULTI_NOINLINE
