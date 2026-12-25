// Copyright (c) 2026 Christopher A. Taylor.  All rights reserved.
// BSD-3-Clause License.
//
// AVX-512 + GFNI + VPCLMULQDQ leaf kernels for Wirehair V3 Pure-Binary +
// 48-Row GF(2^64) (0x1B) Matrix-Pencil Codec (K = 2 .. 262,144).
//
// Invariants:
//   - ZERO GF(2^8) / GF(2^16) / GF(2^32) math or Cauchy matrices.
//   - Always full 64-byte ZMM strips (8 x GF(2^64) lanes); never 32-byte strips.
//   - Unconditional fused 3-bucket scatter across arbitrary chk_blk (1-block check).
//   - Internal-linkage anonymous-namespace templates (0 weak / 0 COMDAT / 0 .init_array).
//   - 0 ZMM stack spills in verified GCC 13 / Clang 20 (-O2/-O3) builds and <= 4 KiB stack frames.

#include "wh3_kernels.hpp"
#include "wirehair/wirehair_v3.h"

#if (defined(__x86_64__) || defined(_M_X64)) && !defined(_M_ARM64EC) && !defined(__arm64ec__)

#include <cstring>
#include <immintrin.h>

#if defined(__clang__) && (!defined(__AVX512F__) || !defined(__AVX512BW__) || !defined(__AVX512DQ__) || !defined(__AVX512VL__) || !defined(__AVX2__) || !defined(__POPCNT__) || !defined(__GFNI__) || !defined(__PCLMUL__) || !defined(__VPCLMULQDQ__))
#define WH3_AVX512G_CLANG_ATTR_PUSHED 1
#pragma clang attribute push(__attribute__((target("avx512f,avx512bw,avx512dq,avx512vl,avx2,popcnt,gfni,pclmul,vpclmulqdq"))), apply_to=function)
#endif

#include "wh3_direct_four.hpp"

#if defined(_MSC_VER)
#include <intrin.h>
#define WH3_AVX512_NOINLINE __declspec(noinline)
#define WH3_AVX512_ALWAYS_INLINE __forceinline
#elif defined(__GNUC__) || defined(__clang__)
#define WH3_AVX512_NOINLINE __attribute__((noinline))
#define WH3_AVX512_ALWAYS_INLINE __attribute__((always_inline)) inline
#else
#define WH3_AVX512_NOINLINE
#define WH3_AVX512_ALWAYS_INLINE inline
#endif

#if defined(__clang__)
#define WH3_ZMM_CAP [&]
#elif defined(__GNUC__)
#define WH3_ZMM_CAP [&] __attribute__((always_inline))
#else
#define WH3_ZMM_CAP [&]
#endif

namespace wirehair {
namespace v3 {

namespace {

inline constexpr uint64_t kMask48 = (uint64_t{1u} << 48u) - 1u;

template <typename ColIdx>
WH3_AVX512_ALWAYS_INLINE constexpr ColIdx col_sentinel() noexcept {
    return static_cast<ColIdx>(~ColIdx{0u});
}

WH3_AVX512_ALWAYS_INLINE uint32_t ctz64_fast(uint64_t x) noexcept {
#if defined(_MSC_VER) && (defined(_M_X64) || defined(_M_ARM64))
    unsigned long idx = 0u;
    _BitScanForward64(&idx, x);
    return static_cast<uint32_t>(idx);
#elif defined(_MSC_VER)
    unsigned long idx = 0u;
    const uint32_t lo = static_cast<uint32_t>(x);
    if (lo != 0u) {
        _BitScanForward(&idx, lo);
        return static_cast<uint32_t>(idx);
    }
    _BitScanForward(&idx, static_cast<uint32_t>(x >> 32u));
    return static_cast<uint32_t>(idx) + 32u;
#else
    return static_cast<uint32_t>(__builtin_ctzll(x));
#endif
}

WH3_AVX512_ALWAYS_INLINE uint32_t popcnt64_fast(uint64_t x) noexcept {
#if defined(_MSC_VER) && (defined(_M_X64) || defined(_M_ARM64))
    return static_cast<uint32_t>(__popcnt64(x));
#elif defined(_MSC_VER)
    return static_cast<uint32_t>(__popcnt(static_cast<uint32_t>(x)) +
                                 __popcnt(static_cast<uint32_t>(x >> 32u)));
#else
    return static_cast<uint32_t>(__builtin_popcountll(x));
#endif
}

WH3_AVX512_ALWAYS_INLINE __m512i load_strip_u512(const uint8_t* src, size_t strip_len) noexcept {
    if (strip_len == 64u) {
        return _mm512_loadu_si512(src);
    }
    const __mmask64 km = (uint64_t{1u} << strip_len) - 1u;
    return _mm512_maskz_loadu_epi8(km, src);
}

WH3_AVX512_ALWAYS_INLINE void store_strip_u512(uint8_t* dst, __m512i v, size_t strip_len) noexcept {
    if (strip_len == 64u) {
        _mm512_storeu_si512(dst, v);
    } else {
        const __mmask64 km = (uint64_t{1u} << strip_len) - 1u;
        _mm512_mask_storeu_epi8(dst, km, v);
    }
}

template <typename Inputs>
WH3_AVX512_ALWAYS_INLINE __m512i load_rhs_512(Inputs input_ptrs,
                            uint32_t pkt_count,
                            uint32_t row,
                            size_t off,
                            size_t strip_len) noexcept {
    if (row < pkt_count) {
        const uint8_t* src = input_ptrs[row];
        if (src != nullptr) {
            return load_strip_u512(src + off, strip_len);
        }
    }
    return _mm512_setzero_si512();
}

// ============================================================================
// 1. Row & 64B Payload Primitives
// ============================================================================

void avx512_gfni_xor_row(uint8_t* dst, const uint8_t* src, size_t bytes) noexcept {
    size_t i = 0u;
    for (; i + 64u <= bytes; i += 64u) {
        _mm512_storeu_si512(dst + i, _mm512_xor_si512(_mm512_loadu_si512(dst + i),
                                                      _mm512_loadu_si512(src + i)));
    }
    if (i < bytes) {
        const __mmask64 km = (uint64_t{1u} << (bytes - i)) - 1u;
        const __m512i a = _mm512_maskz_loadu_epi8(km, dst + i);
        const __m512i b = _mm512_maskz_loadu_epi8(km, src + i);
        _mm512_mask_storeu_epi8(dst + i, km, _mm512_xor_si512(a, b));
    }
}

void avx512_gfni_xor_row_copy(uint8_t* dst, const uint8_t* a, const uint8_t* b, size_t bytes) noexcept {
    size_t i = 0u;
    for (; i + 64u <= bytes; i += 64u) {
        _mm512_storeu_si512(dst + i, _mm512_xor_si512(_mm512_loadu_si512(a + i),
                                                      _mm512_loadu_si512(b + i)));
    }
    if (i < bytes) {
        const __mmask64 km = (uint64_t{1u} << (bytes - i)) - 1u;
        const __m512i va = _mm512_maskz_loadu_epi8(km, a + i);
        const __m512i vb = _mm512_maskz_loadu_epi8(km, b + i);
        _mm512_mask_storeu_epi8(dst + i, km, _mm512_xor_si512(va, vb));
    }
}

void avx512_gfni_xor_64(uint8_t* dst64, const uint8_t* src64) noexcept {
    _mm512_storeu_si512(dst64, _mm512_xor_si512(_mm512_loadu_si512(dst64),
                                                _mm512_loadu_si512(src64)));
}

uint64_t avx512_gfni_or_reduce_64(const uint8_t* src64) noexcept {
    const __m512i v = _mm512_loadu_si512(src64);
    return (_mm512_test_epi64_mask(v, v) != 0u) ? 1u : 0u;
}

// ============================================================================
// 2. 8x64 Bit-Transpose & 2x Output-Block Tiled GFNI 8x8 Binary Panel Matvec
// ============================================================================

WH3_AVX512_ALWAYS_INLINE void avx512_transpose_8x64_regs(__m512i& r0, __m512i& r1, __m512i& r2, __m512i& r3,
                                                         __m512i& r4, __m512i& r5, __m512i& r6, __m512i& r7) noexcept {
    {
        const __m512i m55 = _mm512_set1_epi8(0x55);
        __m512i t;
        t = _mm512_ternarylogic_epi64(_mm512_srli_epi16(r0, 1), r1, m55, 0x28);
        r1 = _mm512_xor_si512(r1, t); r0 = _mm512_xor_si512(r0, _mm512_slli_epi16(t, 1));
        t = _mm512_ternarylogic_epi64(_mm512_srli_epi16(r2, 1), r3, m55, 0x28);
        r3 = _mm512_xor_si512(r3, t); r2 = _mm512_xor_si512(r2, _mm512_slli_epi16(t, 1));
        t = _mm512_ternarylogic_epi64(_mm512_srli_epi16(r4, 1), r5, m55, 0x28);
        r5 = _mm512_xor_si512(r5, t); r4 = _mm512_xor_si512(r4, _mm512_slli_epi16(t, 1));
        t = _mm512_ternarylogic_epi64(_mm512_srli_epi16(r6, 1), r7, m55, 0x28);
        r7 = _mm512_xor_si512(r7, t); r6 = _mm512_xor_si512(r6, _mm512_slli_epi16(t, 1));
    }
    {
        const __m512i m33 = _mm512_set1_epi8(0x33);
        __m512i t;
        t = _mm512_ternarylogic_epi64(_mm512_srli_epi16(r0, 2), r2, m33, 0x28);
        r2 = _mm512_xor_si512(r2, t); r0 = _mm512_xor_si512(r0, _mm512_slli_epi16(t, 2));
        t = _mm512_ternarylogic_epi64(_mm512_srli_epi16(r1, 2), r3, m33, 0x28);
        r3 = _mm512_xor_si512(r3, t); r1 = _mm512_xor_si512(r1, _mm512_slli_epi16(t, 2));
        t = _mm512_ternarylogic_epi64(_mm512_srli_epi16(r4, 2), r6, m33, 0x28);
        r6 = _mm512_xor_si512(r6, t); r4 = _mm512_xor_si512(r4, _mm512_slli_epi16(t, 2));
        t = _mm512_ternarylogic_epi64(_mm512_srli_epi16(r5, 2), r7, m33, 0x28);
        r7 = _mm512_xor_si512(r7, t); r5 = _mm512_xor_si512(r5, _mm512_slli_epi16(t, 2));
    }
    {
        const __m512i m0F = _mm512_set1_epi8(0x0F);
        __m512i t;
        t = _mm512_ternarylogic_epi64(_mm512_srli_epi16(r0, 4), r4, m0F, 0x28);
        r4 = _mm512_xor_si512(r4, t); r0 = _mm512_xor_si512(r0, _mm512_slli_epi16(t, 4));
        t = _mm512_ternarylogic_epi64(_mm512_srli_epi16(r1, 4), r5, m0F, 0x28);
        r5 = _mm512_xor_si512(r5, t); r1 = _mm512_xor_si512(r1, _mm512_slli_epi16(t, 4));
        t = _mm512_ternarylogic_epi64(_mm512_srli_epi16(r2, 4), r6, m0F, 0x28);
        r6 = _mm512_xor_si512(r6, t); r2 = _mm512_xor_si512(r2, _mm512_slli_epi16(t, 4));
        t = _mm512_ternarylogic_epi64(_mm512_srli_epi16(r3, 4), r7, m0F, 0x28);
        r7 = _mm512_xor_si512(r7, t); r3 = _mm512_xor_si512(r3, _mm512_slli_epi16(t, 4));
    }
}

inline void avx512_transpose_8x64_inline(uint8_t* rows_8x64) noexcept {
    __m512i r0 = _mm512_loadu_si512(rows_8x64 + 0u * 64u);
    __m512i r1 = _mm512_loadu_si512(rows_8x64 + 1u * 64u);
    __m512i r2 = _mm512_loadu_si512(rows_8x64 + 2u * 64u);
    __m512i r3 = _mm512_loadu_si512(rows_8x64 + 3u * 64u);
    __m512i r4 = _mm512_loadu_si512(rows_8x64 + 4u * 64u);
    __m512i r5 = _mm512_loadu_si512(rows_8x64 + 5u * 64u);
    __m512i r6 = _mm512_loadu_si512(rows_8x64 + 6u * 64u);
    __m512i r7 = _mm512_loadu_si512(rows_8x64 + 7u * 64u);
    avx512_transpose_8x64_regs(r0, r1, r2, r3, r4, r5, r6, r7);
    _mm512_storeu_si512(rows_8x64 + 0u * 64u, r0);
    _mm512_storeu_si512(rows_8x64 + 1u * 64u, r1);
    _mm512_storeu_si512(rows_8x64 + 2u * 64u, r2);
    _mm512_storeu_si512(rows_8x64 + 3u * 64u, r3);
    _mm512_storeu_si512(rows_8x64 + 4u * 64u, r4);
    _mm512_storeu_si512(rows_8x64 + 5u * 64u, r5);
    _mm512_storeu_si512(rows_8x64 + 6u * 64u, r6);
    _mm512_storeu_si512(rows_8x64 + 7u * 64u, r7);
}

void avx512_gfni_transpose_8x64(uint8_t* rows_8x64) noexcept {
    avx512_transpose_8x64_inline(rows_8x64);
}

// OPT-07a: Private GFNI packed-byte transpose (fwd: 32 ops, inv: 40 ops vs 60+60 canonical).
// Every byte holds 8 vertically packed bits from rows 0..7 at one (col, bit), so GFNI panel_matvec
// and panel_check_zero are 100% invariant to this private internal layout.
WH3_AVX512_ALWAYS_INLINE void avx512_gfni_byte_interleave_stage(__m512i& v0, __m512i& v1, __m512i& v2, __m512i& v3,
                                                                __m512i& v4, __m512i& v5, __m512i& v6, __m512i& v7) noexcept {
    const __m512i t0 = _mm512_unpacklo_epi8(v0, v4);
    const __m512i t1 = _mm512_unpackhi_epi8(v0, v4);
    const __m512i t2 = _mm512_unpacklo_epi8(v1, v5);
    const __m512i t3 = _mm512_unpackhi_epi8(v1, v5);
    const __m512i t4 = _mm512_unpacklo_epi8(v2, v6);
    const __m512i t5 = _mm512_unpackhi_epi8(v2, v6);
    const __m512i t6 = _mm512_unpacklo_epi8(v3, v7);
    const __m512i t7 = _mm512_unpackhi_epi8(v3, v7);
    v0 = t0; v1 = t1; v2 = t2; v3 = t3;
    v4 = t4; v5 = t5; v6 = t6; v7 = t7;
}

WH3_AVX512_ALWAYS_INLINE void avx512_gfni_priv_fwd_regs(__m512i& r0, __m512i& r1, __m512i& r2, __m512i& r3,
                                                        __m512i& r4, __m512i& r5, __m512i& r6, __m512i& r7) noexcept {
    const __m512i kBasis = _mm512_set1_epi64(0x0102040810204080LL);
    __m512i v0 = r7, v1 = r6, v2 = r5, v3 = r4;
    __m512i v4 = r3, v5 = r2, v6 = r1, v7 = r0;
    avx512_gfni_byte_interleave_stage(v0, v1, v2, v3, v4, v5, v6, v7);
    avx512_gfni_byte_interleave_stage(v0, v1, v2, v3, v4, v5, v6, v7);
    avx512_gfni_byte_interleave_stage(v0, v1, v2, v3, v4, v5, v6, v7);
    r0 = _mm512_gf2p8affine_epi64_epi8(kBasis, v0, 0);
    r1 = _mm512_gf2p8affine_epi64_epi8(kBasis, v1, 0);
    r2 = _mm512_gf2p8affine_epi64_epi8(kBasis, v2, 0);
    r3 = _mm512_gf2p8affine_epi64_epi8(kBasis, v3, 0);
    r4 = _mm512_gf2p8affine_epi64_epi8(kBasis, v4, 0);
    r5 = _mm512_gf2p8affine_epi64_epi8(kBasis, v5, 0);
    r6 = _mm512_gf2p8affine_epi64_epi8(kBasis, v6, 0);
    r7 = _mm512_gf2p8affine_epi64_epi8(kBasis, v7, 0);
}

WH3_AVX512_ALWAYS_INLINE void avx512_gfni_priv_inv_regs(__m512i& r0, __m512i& r1, __m512i& r2, __m512i& r3,
                                                        __m512i& r4, __m512i& r5, __m512i& r6, __m512i& r7) noexcept {
    const __m512i kBasis = _mm512_set1_epi64(0x0102040810204080LL);
    __m512i v0 = _mm512_gf2p8affine_epi64_epi8(kBasis, r0, 0);
    __m512i v1 = _mm512_gf2p8affine_epi64_epi8(kBasis, r1, 0);
    __m512i v2 = _mm512_gf2p8affine_epi64_epi8(kBasis, r2, 0);
    __m512i v3 = _mm512_gf2p8affine_epi64_epi8(kBasis, r3, 0);
    __m512i v4 = _mm512_gf2p8affine_epi64_epi8(kBasis, r4, 0);
    __m512i v5 = _mm512_gf2p8affine_epi64_epi8(kBasis, r5, 0);
    __m512i v6 = _mm512_gf2p8affine_epi64_epi8(kBasis, r6, 0);
    __m512i v7 = _mm512_gf2p8affine_epi64_epi8(kBasis, r7, 0);
    avx512_gfni_byte_interleave_stage(v0, v1, v2, v3, v4, v5, v6, v7);
    avx512_gfni_byte_interleave_stage(v0, v1, v2, v3, v4, v5, v6, v7);
    avx512_gfni_byte_interleave_stage(v0, v1, v2, v3, v4, v5, v6, v7);
    avx512_gfni_byte_interleave_stage(v0, v1, v2, v3, v4, v5, v6, v7);
    r0 = v7; r1 = v6; r2 = v5; r3 = v4;
    r4 = v3; r5 = v2; r6 = v1; r7 = v0;
}

WH3_AVX512_NOINLINE void avx512_gfni_priv_fwd_copy_pad(uint8_t* dst, const uint8_t* src,
                                                       uint32_t n_rows, uint32_t n_blk) noexcept {
    const __m512i vz = _mm512_setzero_si512();
    for (uint32_t b = 0u; b < n_blk; ++b) {
        const uint32_t base_r = b * 8u;
        __m512i r0 = (base_r + 0u < n_rows) ? _mm512_loadu_si512(src + static_cast<size_t>(base_r + 0u) * 64u) : vz;
        __m512i r1 = (base_r + 1u < n_rows) ? _mm512_loadu_si512(src + static_cast<size_t>(base_r + 1u) * 64u) : vz;
        __m512i r2 = (base_r + 2u < n_rows) ? _mm512_loadu_si512(src + static_cast<size_t>(base_r + 2u) * 64u) : vz;
        __m512i r3 = (base_r + 3u < n_rows) ? _mm512_loadu_si512(src + static_cast<size_t>(base_r + 3u) * 64u) : vz;
        __m512i r4 = (base_r + 4u < n_rows) ? _mm512_loadu_si512(src + static_cast<size_t>(base_r + 4u) * 64u) : vz;
        __m512i r5 = (base_r + 5u < n_rows) ? _mm512_loadu_si512(src + static_cast<size_t>(base_r + 5u) * 64u) : vz;
        __m512i r6 = (base_r + 6u < n_rows) ? _mm512_loadu_si512(src + static_cast<size_t>(base_r + 6u) * 64u) : vz;
        __m512i r7 = (base_r + 7u < n_rows) ? _mm512_loadu_si512(src + static_cast<size_t>(base_r + 7u) * 64u) : vz;
        avx512_gfni_priv_fwd_regs(r0, r1, r2, r3, r4, r5, r6, r7);
        uint8_t* dp = dst + static_cast<size_t>(b) * 512u;
        _mm512_storeu_si512(dp + 0u * 64u, r0); _mm512_storeu_si512(dp + 1u * 64u, r1);
        _mm512_storeu_si512(dp + 2u * 64u, r2); _mm512_storeu_si512(dp + 3u * 64u, r3);
        _mm512_storeu_si512(dp + 4u * 64u, r4); _mm512_storeu_si512(dp + 5u * 64u, r5);
        _mm512_storeu_si512(dp + 6u * 64u, r6); _mm512_storeu_si512(dp + 7u * 64u, r7);
    }
}

WH3_AVX512_NOINLINE void avx512_gfni_priv_inv_to_rows(uint8_t* dst, const uint8_t* src,
                                                      uint32_t n_rows, uint32_t n_blk) noexcept {
    for (uint32_t b = 0u; b < n_blk; ++b) {
        const uint8_t* sp = src + static_cast<size_t>(b) * 512u;
        __m512i r0 = _mm512_loadu_si512(sp + 0u * 64u); __m512i r1 = _mm512_loadu_si512(sp + 1u * 64u);
        __m512i r2 = _mm512_loadu_si512(sp + 2u * 64u); __m512i r3 = _mm512_loadu_si512(sp + 3u * 64u);
        __m512i r4 = _mm512_loadu_si512(sp + 4u * 64u); __m512i r5 = _mm512_loadu_si512(sp + 5u * 64u);
        __m512i r6 = _mm512_loadu_si512(sp + 6u * 64u); __m512i r7 = _mm512_loadu_si512(sp + 7u * 64u);
        avx512_gfni_priv_inv_regs(r0, r1, r2, r3, r4, r5, r6, r7);
        const uint32_t base_r = b * 8u;
        if (base_r + 8u <= n_rows) {
            uint8_t* dp = dst + static_cast<size_t>(base_r) * 64u;
            _mm512_storeu_si512(dp + 0u * 64u, r0); _mm512_storeu_si512(dp + 1u * 64u, r1);
            _mm512_storeu_si512(dp + 2u * 64u, r2); _mm512_storeu_si512(dp + 3u * 64u, r3);
            _mm512_storeu_si512(dp + 4u * 64u, r4); _mm512_storeu_si512(dp + 5u * 64u, r5);
            _mm512_storeu_si512(dp + 6u * 64u, r6); _mm512_storeu_si512(dp + 7u * 64u, r7);
        } else {
            const uint32_t rem = (n_rows > base_r) ? (n_rows - base_r) : 0u;
            uint8_t* dp = dst + static_cast<size_t>(base_r) * 64u;
            if (rem > 0u) _mm512_storeu_si512(dp + 0u * 64u, r0);
            if (rem > 1u) _mm512_storeu_si512(dp + 1u * 64u, r1);
            if (rem > 2u) _mm512_storeu_si512(dp + 2u * 64u, r2);
            if (rem > 3u) _mm512_storeu_si512(dp + 3u * 64u, r3);
            if (rem > 4u) _mm512_storeu_si512(dp + 4u * 64u, r4);
            if (rem > 5u) _mm512_storeu_si512(dp + 5u * 64u, r5);
            if (rem > 6u) _mm512_storeu_si512(dp + 6u * 64u, r6);
        }
    }
}

WH3_AVX512_NOINLINE void avx512_gfni_priv_fwd_blocks(uint8_t* base, uint32_t n_blk) noexcept {
    for (uint32_t b = 0u; b < n_blk; ++b) {
        uint8_t* p = base + static_cast<size_t>(b) * 512u;
        __m512i r0 = _mm512_loadu_si512(p + 0u * 64u); __m512i r1 = _mm512_loadu_si512(p + 1u * 64u);
        __m512i r2 = _mm512_loadu_si512(p + 2u * 64u); __m512i r3 = _mm512_loadu_si512(p + 3u * 64u);
        __m512i r4 = _mm512_loadu_si512(p + 4u * 64u); __m512i r5 = _mm512_loadu_si512(p + 5u * 64u);
        __m512i r6 = _mm512_loadu_si512(p + 6u * 64u); __m512i r7 = _mm512_loadu_si512(p + 7u * 64u);
        avx512_gfni_priv_fwd_regs(r0, r1, r2, r3, r4, r5, r6, r7);
        _mm512_storeu_si512(p + 0u * 64u, r0); _mm512_storeu_si512(p + 1u * 64u, r1);
        _mm512_storeu_si512(p + 2u * 64u, r2); _mm512_storeu_si512(p + 3u * 64u, r3);
        _mm512_storeu_si512(p + 4u * 64u, r4); _mm512_storeu_si512(p + 5u * 64u, r5);
        _mm512_storeu_si512(p + 6u * 64u, r6); _mm512_storeu_si512(p + 7u * 64u, r7);
    }
}

WH3_AVX512_NOINLINE void avx512_gfni_pivot_backsub_to_dst(uint8_t* dst_rows,
                                                          const uint8_t* w_src_transposed,
                                                          const uint8_t* x_src_transposed,
                                                          const uint64_t* y_blocks,
                                                          uint32_t rank_r,
                                                          uint32_t r_blk,
                                                          uint32_t f_blk) noexcept {
    for (uint32_t bi = 0u; bi < r_blk; ++bi) {
        const uint8_t* w_blk   = w_src_transposed + static_cast<size_t>(bi) * 512u;
        const uint64_t* y_row  = y_blocks + static_cast<size_t>(bi) * f_blk;
        __m512i r0 = _mm512_loadu_si512(w_blk + 0u * 64u);
        __m512i r1 = _mm512_loadu_si512(w_blk + 1u * 64u);
        __m512i r2 = _mm512_loadu_si512(w_blk + 2u * 64u);
        __m512i r3 = _mm512_loadu_si512(w_blk + 3u * 64u);
        __m512i r4 = _mm512_loadu_si512(w_blk + 4u * 64u);
        __m512i r5 = _mm512_loadu_si512(w_blk + 5u * 64u);
        __m512i r6 = _mm512_loadu_si512(w_blk + 6u * 64u);
        __m512i r7 = _mm512_loadu_si512(w_blk + 7u * 64u);
        uint32_t bj = 0u;
        for (; bj + 1u < f_blk; bj += 2u) {
            const uint64_t ma = y_row[bj];
            const uint64_t mb = y_row[bj + 1u];
            if ((ma | mb) == 0ULL) continue;
            const __m512i vma = _mm512_set1_epi64(static_cast<long long>(ma));
            const __m512i vmb = _mm512_set1_epi64(static_cast<long long>(mb));
            const uint8_t* sa = x_src_transposed + static_cast<size_t>(bj) * 512u;
            const uint8_t* sb = sa + 512u;
            r0 = _mm512_ternarylogic_epi64(r0, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sa + 0u * 64u), vma, 0), _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 0u * 64u), vmb, 0), 0x96);
            r1 = _mm512_ternarylogic_epi64(r1, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sa + 1u * 64u), vma, 0), _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 1u * 64u), vmb, 0), 0x96);
            r2 = _mm512_ternarylogic_epi64(r2, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sa + 2u * 64u), vma, 0), _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 2u * 64u), vmb, 0), 0x96);
            r3 = _mm512_ternarylogic_epi64(r3, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sa + 3u * 64u), vma, 0), _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 3u * 64u), vmb, 0), 0x96);
            r4 = _mm512_ternarylogic_epi64(r4, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sa + 4u * 64u), vma, 0), _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 4u * 64u), vmb, 0), 0x96);
            r5 = _mm512_ternarylogic_epi64(r5, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sa + 5u * 64u), vma, 0), _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 5u * 64u), vmb, 0), 0x96);
            r6 = _mm512_ternarylogic_epi64(r6, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sa + 6u * 64u), vma, 0), _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 6u * 64u), vmb, 0), 0x96);
            r7 = _mm512_ternarylogic_epi64(r7, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sa + 7u * 64u), vma, 0), _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 7u * 64u), vmb, 0), 0x96);
        }
        if (bj < f_blk) {
            const uint64_t ma = y_row[bj];
            if (ma != 0ULL) {
                const __m512i vma = _mm512_set1_epi64(static_cast<long long>(ma));
                const uint8_t* sa = x_src_transposed + static_cast<size_t>(bj) * 512u;
                r0 = _mm512_xor_si512(r0, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sa + 0u * 64u), vma, 0));
                r1 = _mm512_xor_si512(r1, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sa + 1u * 64u), vma, 0));
                r2 = _mm512_xor_si512(r2, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sa + 2u * 64u), vma, 0));
                r3 = _mm512_xor_si512(r3, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sa + 3u * 64u), vma, 0));
                r4 = _mm512_xor_si512(r4, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sa + 4u * 64u), vma, 0));
                r5 = _mm512_xor_si512(r5, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sa + 5u * 64u), vma, 0));
                r6 = _mm512_xor_si512(r6, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sa + 6u * 64u), vma, 0));
                r7 = _mm512_xor_si512(r7, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sa + 7u * 64u), vma, 0));
            }
        }
        avx512_gfni_priv_inv_regs(r0, r1, r2, r3, r4, r5, r6, r7);
        uint8_t* dp = dst_rows + static_cast<size_t>(bi) * 512u;
        const uint32_t base_r = bi * 8u;
        if (base_r + 8u <= rank_r) {
            _mm512_storeu_si512(dp + 0u * 64u, r0); _mm512_storeu_si512(dp + 1u * 64u, r1);
            _mm512_storeu_si512(dp + 2u * 64u, r2); _mm512_storeu_si512(dp + 3u * 64u, r3);
            _mm512_storeu_si512(dp + 4u * 64u, r4); _mm512_storeu_si512(dp + 5u * 64u, r5);
            _mm512_storeu_si512(dp + 6u * 64u, r6); _mm512_storeu_si512(dp + 7u * 64u, r7);
        } else {
            const uint32_t rem = (rank_r > base_r) ? (rank_r - base_r) : 0u;
            if (rem > 0u) _mm512_storeu_si512(dp + 0u * 64u, r0);
            if (rem > 1u) _mm512_storeu_si512(dp + 1u * 64u, r1);
            if (rem > 2u) _mm512_storeu_si512(dp + 2u * 64u, r2);
            if (rem > 3u) _mm512_storeu_si512(dp + 3u * 64u, r3);
            if (rem > 4u) _mm512_storeu_si512(dp + 4u * 64u, r4);
            if (rem > 5u) _mm512_storeu_si512(dp + 5u * 64u, r5);
            if (rem > 6u) _mm512_storeu_si512(dp + 6u * 64u, r6);
        }
    }
}

WH3_AVX512_NOINLINE void avx512_gfni_priv_inv_blocks(uint8_t* base, uint32_t n_blk) noexcept {
    for (uint32_t b = 0u; b < n_blk; ++b) {
        uint8_t* p = base + static_cast<size_t>(b) * 512u;
        __m512i r0 = _mm512_loadu_si512(p + 0u * 64u); __m512i r1 = _mm512_loadu_si512(p + 1u * 64u);
        __m512i r2 = _mm512_loadu_si512(p + 2u * 64u); __m512i r3 = _mm512_loadu_si512(p + 3u * 64u);
        __m512i r4 = _mm512_loadu_si512(p + 4u * 64u); __m512i r5 = _mm512_loadu_si512(p + 5u * 64u);
        __m512i r6 = _mm512_loadu_si512(p + 6u * 64u); __m512i r7 = _mm512_loadu_si512(p + 7u * 64u);
        avx512_gfni_priv_inv_regs(r0, r1, r2, r3, r4, r5, r6, r7);
        _mm512_storeu_si512(p + 0u * 64u, r0); _mm512_storeu_si512(p + 1u * 64u, r1);
        _mm512_storeu_si512(p + 2u * 64u, r2); _mm512_storeu_si512(p + 3u * 64u, r3);
        _mm512_storeu_si512(p + 4u * 64u, r4); _mm512_storeu_si512(p + 5u * 64u, r5);
        _mm512_storeu_si512(p + 6u * 64u, r6); _mm512_storeu_si512(p + 7u * 64u, r7);
    }
}

// Clang rematerializes zero/basis constants without spilling in the full 16-accumulator
// single-pass 2x8 loop (0 ZMM spills across OFF/USE/sparse); GCC -fprofile-use compiles
// zero-count instantiations at -Os, so two 4-row sub-passes bound live ZMMs to <= 18/32.
#if defined(__clang__)
template <bool AccumulateDst, bool TransposeOut>
WH3_AVX512_NOINLINE void avx512_gfni_panel_matvec_t(uint8_t* dst_transposed,
                                                    const uint8_t* src_transposed,
                                                    const uint64_t* gfni_blocks,
                                                    uint32_t out_blocks,
                                                    uint32_t in_blocks) noexcept {
    uint32_t bi = 0u;
    for (; bi + 1u < out_blocks; bi += 2u) {
        uint8_t* dst0 = dst_transposed + static_cast<size_t>(bi) * 512u;
        uint8_t* dst1 = dst0 + 512u;
        const uint64_t* row0 = gfni_blocks + static_cast<size_t>(bi) * in_blocks;
        const uint64_t* row1 = row0 + in_blocks;

        __m512i a0, a1, a2, a3, a4, a5, a6, a7;
        __m512i b0, b1, b2, b3, b4, b5, b6, b7;
        if constexpr (AccumulateDst) {
            a0 = _mm512_loadu_si512(dst0 + 0u * 64u); a1 = _mm512_loadu_si512(dst0 + 1u * 64u);
            a2 = _mm512_loadu_si512(dst0 + 2u * 64u); a3 = _mm512_loadu_si512(dst0 + 3u * 64u);
            a4 = _mm512_loadu_si512(dst0 + 4u * 64u); a5 = _mm512_loadu_si512(dst0 + 5u * 64u);
            a6 = _mm512_loadu_si512(dst0 + 6u * 64u); a7 = _mm512_loadu_si512(dst0 + 7u * 64u);
            b0 = _mm512_loadu_si512(dst1 + 0u * 64u); b1 = _mm512_loadu_si512(dst1 + 1u * 64u);
            b2 = _mm512_loadu_si512(dst1 + 2u * 64u); b3 = _mm512_loadu_si512(dst1 + 3u * 64u);
            b4 = _mm512_loadu_si512(dst1 + 4u * 64u); b5 = _mm512_loadu_si512(dst1 + 5u * 64u);
            b6 = _mm512_loadu_si512(dst1 + 6u * 64u); b7 = _mm512_loadu_si512(dst1 + 7u * 64u);
        } else {
            a0 = _mm512_setzero_si512(); a1 = a0; a2 = a0; a3 = a0;
            a4 = a0; a5 = a0; a6 = a0; a7 = a0;
            b0 = a0; b1 = a0; b2 = a0; b3 = a0;
            b4 = a0; b5 = a0; b6 = a0; b7 = a0;
        }

        uint32_t bj = 0u;
        for (; bj + 1u < in_blocks; bj += 2u) {
            const uint64_t m0a = row0[bj];
            const uint64_t m1a = row1[bj];
            const uint64_t m0b = row0[bj + 1u];
            const uint64_t m1b = row1[bj + 1u];
            if (m0a != 0u && m1a != 0u && m0b != 0u && m1b != 0u) {
                const __m512i vm0a = _mm512_set1_epi64(static_cast<long long>(m0a));
                const __m512i vm1a = _mm512_set1_epi64(static_cast<long long>(m1a));
                const __m512i vm0b = _mm512_set1_epi64(static_cast<long long>(m0b));
                const __m512i vm1b = _mm512_set1_epi64(static_cast<long long>(m1b));
                const uint8_t* sba = src_transposed + static_cast<size_t>(bj) * 512u;
                const uint8_t* sbb = sba + 512u;
                auto pair_row = WH3_ZMM_CAP(__m512i& accA, __m512i& accB, size_t roff) noexcept {
                    const __m512i sa = _mm512_loadu_si512(sba + roff);
                    const __m512i sb = _mm512_loadu_si512(sbb + roff);
                    accA = _mm512_ternarylogic_epi64(
                        accA,
                        _mm512_gf2p8affine_epi64_epi8(sa, vm0a, 0),
                        _mm512_gf2p8affine_epi64_epi8(sb, vm0b, 0), 0x96);
                    accB = _mm512_ternarylogic_epi64(
                        accB,
                        _mm512_gf2p8affine_epi64_epi8(sa, vm1a, 0),
                        _mm512_gf2p8affine_epi64_epi8(sb, vm1b, 0), 0x96);
                };
                pair_row(a0, b0, 0u * 64u); pair_row(a1, b1, 1u * 64u);
                pair_row(a2, b2, 2u * 64u); pair_row(a3, b3, 3u * 64u);
                pair_row(a4, b4, 4u * 64u); pair_row(a5, b5, 5u * 64u);
                pair_row(a6, b6, 6u * 64u); pair_row(a7, b7, 7u * 64u);
                continue;
            }
            for (uint32_t jj = bj; jj < bj + 2u; ++jj) {
                const uint64_t m0 = row0[jj];
                const uint64_t m1 = row1[jj];
                if ((m0 | m1) == 0u) continue;
                const uint8_t* sb = src_transposed + static_cast<size_t>(jj) * 512u;
                if (m0 != 0u && m1 != 0u) {
                    const __m512i vm0 = _mm512_set1_epi64(static_cast<long long>(m0));
                    const __m512i vm1 = _mm512_set1_epi64(static_cast<long long>(m1));
                    auto one_pair = WH3_ZMM_CAP(__m512i& accA, __m512i& accB, size_t roff) noexcept {
                        const __m512i sv = _mm512_loadu_si512(sb + roff);
                        accA = _mm512_xor_si512(accA, _mm512_gf2p8affine_epi64_epi8(sv, vm0, 0));
                        accB = _mm512_xor_si512(accB, _mm512_gf2p8affine_epi64_epi8(sv, vm1, 0));
                    };
                    one_pair(a0, b0, 0u * 64u); one_pair(a1, b1, 1u * 64u);
                    one_pair(a2, b2, 2u * 64u); one_pair(a3, b3, 3u * 64u);
                    one_pair(a4, b4, 4u * 64u); one_pair(a5, b5, 5u * 64u);
                    one_pair(a6, b6, 6u * 64u); one_pair(a7, b7, 7u * 64u);
                } else if (m0 != 0u) {
                    const __m512i vm0 = _mm512_set1_epi64(static_cast<long long>(m0));
                    a0 = _mm512_xor_si512(a0, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 0u * 64u), vm0, 0));
                    a1 = _mm512_xor_si512(a1, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 1u * 64u), vm0, 0));
                    a2 = _mm512_xor_si512(a2, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 2u * 64u), vm0, 0));
                    a3 = _mm512_xor_si512(a3, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 3u * 64u), vm0, 0));
                    a4 = _mm512_xor_si512(a4, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 4u * 64u), vm0, 0));
                    a5 = _mm512_xor_si512(a5, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 5u * 64u), vm0, 0));
                    a6 = _mm512_xor_si512(a6, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 6u * 64u), vm0, 0));
                    a7 = _mm512_xor_si512(a7, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 7u * 64u), vm0, 0));
                } else {
                    const __m512i vm1 = _mm512_set1_epi64(static_cast<long long>(m1));
                    b0 = _mm512_xor_si512(b0, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 0u * 64u), vm1, 0));
                    b1 = _mm512_xor_si512(b1, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 1u * 64u), vm1, 0));
                    b2 = _mm512_xor_si512(b2, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 2u * 64u), vm1, 0));
                    b3 = _mm512_xor_si512(b3, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 3u * 64u), vm1, 0));
                    b4 = _mm512_xor_si512(b4, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 4u * 64u), vm1, 0));
                    b5 = _mm512_xor_si512(b5, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 5u * 64u), vm1, 0));
                    b6 = _mm512_xor_si512(b6, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 6u * 64u), vm1, 0));
                    b7 = _mm512_xor_si512(b7, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 7u * 64u), vm1, 0));
                }
            }
        }
        if (bj < in_blocks) {
            const uint64_t m0 = row0[bj];
            const uint64_t m1 = row1[bj];
            if ((m0 | m1) != 0u) {
                const uint8_t* sb = src_transposed + static_cast<size_t>(bj) * 512u;
                if (m0 != 0u && m1 != 0u) {
                    const __m512i vm0 = _mm512_set1_epi64(static_cast<long long>(m0));
                    const __m512i vm1 = _mm512_set1_epi64(static_cast<long long>(m1));
                    auto one_pair = WH3_ZMM_CAP(__m512i& accA, __m512i& accB, size_t roff) noexcept {
                        const __m512i sv = _mm512_loadu_si512(sb + roff);
                        accA = _mm512_xor_si512(accA, _mm512_gf2p8affine_epi64_epi8(sv, vm0, 0));
                        accB = _mm512_xor_si512(accB, _mm512_gf2p8affine_epi64_epi8(sv, vm1, 0));
                    };
                    one_pair(a0, b0, 0u * 64u); one_pair(a1, b1, 1u * 64u);
                    one_pair(a2, b2, 2u * 64u); one_pair(a3, b3, 3u * 64u);
                    one_pair(a4, b4, 4u * 64u); one_pair(a5, b5, 5u * 64u);
                    one_pair(a6, b6, 6u * 64u); one_pair(a7, b7, 7u * 64u);
                } else if (m0 != 0u) {
                    const __m512i vm0 = _mm512_set1_epi64(static_cast<long long>(m0));
                    a0 = _mm512_xor_si512(a0, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 0u * 64u), vm0, 0));
                    a1 = _mm512_xor_si512(a1, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 1u * 64u), vm0, 0));
                    a2 = _mm512_xor_si512(a2, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 2u * 64u), vm0, 0));
                    a3 = _mm512_xor_si512(a3, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 3u * 64u), vm0, 0));
                    a4 = _mm512_xor_si512(a4, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 4u * 64u), vm0, 0));
                    a5 = _mm512_xor_si512(a5, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 5u * 64u), vm0, 0));
                    a6 = _mm512_xor_si512(a6, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 6u * 64u), vm0, 0));
                    a7 = _mm512_xor_si512(a7, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 7u * 64u), vm0, 0));
                } else {
                    const __m512i vm1 = _mm512_set1_epi64(static_cast<long long>(m1));
                    b0 = _mm512_xor_si512(b0, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 0u * 64u), vm1, 0));
                    b1 = _mm512_xor_si512(b1, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 1u * 64u), vm1, 0));
                    b2 = _mm512_xor_si512(b2, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 2u * 64u), vm1, 0));
                    b3 = _mm512_xor_si512(b3, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 3u * 64u), vm1, 0));
                    b4 = _mm512_xor_si512(b4, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 4u * 64u), vm1, 0));
                    b5 = _mm512_xor_si512(b5, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 5u * 64u), vm1, 0));
                    b6 = _mm512_xor_si512(b6, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 6u * 64u), vm1, 0));
                    b7 = _mm512_xor_si512(b7, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 7u * 64u), vm1, 0));
                }
            }
        }

        if constexpr (TransposeOut) {
            avx512_gfni_priv_inv_regs(a0, a1, a2, a3, a4, a5, a6, a7);
        }
        _mm512_storeu_si512(dst0 + 0u * 64u, a0); _mm512_storeu_si512(dst0 + 1u * 64u, a1);
        _mm512_storeu_si512(dst0 + 2u * 64u, a2); _mm512_storeu_si512(dst0 + 3u * 64u, a3);
        _mm512_storeu_si512(dst0 + 4u * 64u, a4); _mm512_storeu_si512(dst0 + 5u * 64u, a5);
        _mm512_storeu_si512(dst0 + 6u * 64u, a6); _mm512_storeu_si512(dst0 + 7u * 64u, a7);
        if constexpr (TransposeOut) {
            avx512_gfni_priv_inv_regs(b0, b1, b2, b3, b4, b5, b6, b7);
        }
        _mm512_storeu_si512(dst1 + 0u * 64u, b0); _mm512_storeu_si512(dst1 + 1u * 64u, b1);
        _mm512_storeu_si512(dst1 + 2u * 64u, b2); _mm512_storeu_si512(dst1 + 3u * 64u, b3);
        _mm512_storeu_si512(dst1 + 4u * 64u, b4); _mm512_storeu_si512(dst1 + 5u * 64u, b5);
        _mm512_storeu_si512(dst1 + 6u * 64u, b6); _mm512_storeu_si512(dst1 + 7u * 64u, b7);
    }
    for (; bi < out_blocks; ++bi) {
        uint8_t* dst_blk = dst_transposed + static_cast<size_t>(bi) * 512u;
        const uint64_t* row_mats = gfni_blocks + static_cast<size_t>(bi) * in_blocks;
        __m512i a0, a1, a2, a3, a4, a5, a6, a7;
        if constexpr (AccumulateDst) {
            a0 = _mm512_loadu_si512(dst_blk + 0u * 64u); a1 = _mm512_loadu_si512(dst_blk + 1u * 64u);
            a2 = _mm512_loadu_si512(dst_blk + 2u * 64u); a3 = _mm512_loadu_si512(dst_blk + 3u * 64u);
            a4 = _mm512_loadu_si512(dst_blk + 4u * 64u); a5 = _mm512_loadu_si512(dst_blk + 5u * 64u);
            a6 = _mm512_loadu_si512(dst_blk + 6u * 64u); a7 = _mm512_loadu_si512(dst_blk + 7u * 64u);
        } else {
            a0 = _mm512_setzero_si512(); a1 = a0; a2 = a0; a3 = a0;
            a4 = a0; a5 = a0; a6 = a0; a7 = a0;
        }
        uint32_t bj = 0u;
        for (; bj + 1u < in_blocks; bj += 2u) {
            const uint64_t m0 = row_mats[bj];
            const uint64_t m1 = row_mats[bj + 1u];
            if (m0 != 0u && m1 != 0u) {
                const __m512i vm0 = _mm512_set1_epi64(static_cast<long long>(m0));
                const __m512i vm1 = _mm512_set1_epi64(static_cast<long long>(m1));
                const uint8_t* sba = src_transposed + static_cast<size_t>(bj) * 512u;
                const uint8_t* sbb = sba + 512u;
                auto pair_one = WH3_ZMM_CAP(__m512i& acc, size_t roff) noexcept {
                    acc = _mm512_ternarylogic_epi64(
                        acc,
                        _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sba + roff), vm0, 0),
                        _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sbb + roff), vm1, 0), 0x96);
                };
                pair_one(a0, 0u * 64u); pair_one(a1, 1u * 64u);
                pair_one(a2, 2u * 64u); pair_one(a3, 3u * 64u);
                pair_one(a4, 4u * 64u); pair_one(a5, 5u * 64u);
                pair_one(a6, 6u * 64u); pair_one(a7, 7u * 64u);
            } else if (m0 != 0u) {
                const __m512i vm0 = _mm512_set1_epi64(static_cast<long long>(m0));
                const uint8_t* sb = src_transposed + static_cast<size_t>(bj) * 512u;
                a0 = _mm512_xor_si512(a0, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 0u * 64u), vm0, 0));
                a1 = _mm512_xor_si512(a1, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 1u * 64u), vm0, 0));
                a2 = _mm512_xor_si512(a2, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 2u * 64u), vm0, 0));
                a3 = _mm512_xor_si512(a3, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 3u * 64u), vm0, 0));
                a4 = _mm512_xor_si512(a4, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 4u * 64u), vm0, 0));
                a5 = _mm512_xor_si512(a5, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 5u * 64u), vm0, 0));
                a6 = _mm512_xor_si512(a6, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 6u * 64u), vm0, 0));
                a7 = _mm512_xor_si512(a7, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 7u * 64u), vm0, 0));
            } else if (m1 != 0u) {
                const __m512i vm1 = _mm512_set1_epi64(static_cast<long long>(m1));
                const uint8_t* sb = src_transposed + static_cast<size_t>(bj + 1u) * 512u;
                a0 = _mm512_xor_si512(a0, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 0u * 64u), vm1, 0));
                a1 = _mm512_xor_si512(a1, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 1u * 64u), vm1, 0));
                a2 = _mm512_xor_si512(a2, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 2u * 64u), vm1, 0));
                a3 = _mm512_xor_si512(a3, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 3u * 64u), vm1, 0));
                a4 = _mm512_xor_si512(a4, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 4u * 64u), vm1, 0));
                a5 = _mm512_xor_si512(a5, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 5u * 64u), vm1, 0));
                a6 = _mm512_xor_si512(a6, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 6u * 64u), vm1, 0));
                a7 = _mm512_xor_si512(a7, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 7u * 64u), vm1, 0));
            }
        }
        if (bj < in_blocks) {
            const uint64_t mat = row_mats[bj];
            if (mat != 0u) {
                const __m512i vmat = _mm512_set1_epi64(static_cast<long long>(mat));
                const uint8_t* sb = src_transposed + static_cast<size_t>(bj) * 512u;
                a0 = _mm512_xor_si512(a0, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 0u * 64u), vmat, 0));
                a1 = _mm512_xor_si512(a1, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 1u * 64u), vmat, 0));
                a2 = _mm512_xor_si512(a2, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 2u * 64u), vmat, 0));
                a3 = _mm512_xor_si512(a3, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 3u * 64u), vmat, 0));
                a4 = _mm512_xor_si512(a4, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 4u * 64u), vmat, 0));
                a5 = _mm512_xor_si512(a5, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 5u * 64u), vmat, 0));
                a6 = _mm512_xor_si512(a6, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 6u * 64u), vmat, 0));
                a7 = _mm512_xor_si512(a7, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 7u * 64u), vmat, 0));
            }
        }
        if constexpr (TransposeOut) {
            avx512_gfni_priv_inv_regs(a0, a1, a2, a3, a4, a5, a6, a7);
        }
        _mm512_storeu_si512(dst_blk + 0u * 64u, a0); _mm512_storeu_si512(dst_blk + 1u * 64u, a1);
        _mm512_storeu_si512(dst_blk + 2u * 64u, a2); _mm512_storeu_si512(dst_blk + 3u * 64u, a3);
        _mm512_storeu_si512(dst_blk + 4u * 64u, a4); _mm512_storeu_si512(dst_blk + 5u * 64u, a5);
        _mm512_storeu_si512(dst_blk + 6u * 64u, a6); _mm512_storeu_si512(dst_blk + 7u * 64u, a7);
    }
}

WH3_AVX512_NOINLINE bool avx512_gfni_panel_check_zero(const uint8_t* src_transposed,
                                                      const uint64_t* gfni_blocks,
                                                      uint32_t chk_blk,
                                                      uint32_t q_blk) noexcept {
    for (uint32_t bi = 0u; bi < chk_blk; ++bi) {
        const uint64_t* row_mats = gfni_blocks + static_cast<size_t>(bi) * q_blk;
        __m512i a0 = _mm512_setzero_si512(), a1 = a0, a2 = a0, a3 = a0;
        __m512i a4 = a0, a5 = a0, a6 = a0, a7 = a0;
        uint32_t bj = 0u;
        for (; bj + 1u < q_blk; bj += 2u) {
            const uint64_t m0 = row_mats[bj];
            const uint64_t m1 = row_mats[bj + 1u];
            if (m0 != 0u && m1 != 0u) {
                const __m512i vm0 = _mm512_set1_epi64(static_cast<long long>(m0));
                const __m512i vm1 = _mm512_set1_epi64(static_cast<long long>(m1));
                const uint8_t* sba = src_transposed + static_cast<size_t>(bj) * 512u;
                const uint8_t* sbb = sba + 512u;
                auto pair_one = WH3_ZMM_CAP(__m512i& acc, size_t roff) noexcept {
                    acc = _mm512_ternarylogic_epi64(
                        acc,
                        _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sba + roff), vm0, 0),
                        _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sbb + roff), vm1, 0), 0x96);
                };
                pair_one(a0, 0u * 64u); pair_one(a1, 1u * 64u);
                pair_one(a2, 2u * 64u); pair_one(a3, 3u * 64u);
                pair_one(a4, 4u * 64u); pair_one(a5, 5u * 64u);
                pair_one(a6, 6u * 64u); pair_one(a7, 7u * 64u);
            } else if (m0 != 0u) {
                const __m512i vm0 = _mm512_set1_epi64(static_cast<long long>(m0));
                const uint8_t* sb = src_transposed + static_cast<size_t>(bj) * 512u;
                a0 = _mm512_xor_si512(a0, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 0u * 64u), vm0, 0));
                a1 = _mm512_xor_si512(a1, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 1u * 64u), vm0, 0));
                a2 = _mm512_xor_si512(a2, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 2u * 64u), vm0, 0));
                a3 = _mm512_xor_si512(a3, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 3u * 64u), vm0, 0));
                a4 = _mm512_xor_si512(a4, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 4u * 64u), vm0, 0));
                a5 = _mm512_xor_si512(a5, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 5u * 64u), vm0, 0));
                a6 = _mm512_xor_si512(a6, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 6u * 64u), vm0, 0));
                a7 = _mm512_xor_si512(a7, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 7u * 64u), vm0, 0));
            } else if (m1 != 0u) {
                const __m512i vm1 = _mm512_set1_epi64(static_cast<long long>(m1));
                const uint8_t* sb = src_transposed + static_cast<size_t>(bj + 1u) * 512u;
                a0 = _mm512_xor_si512(a0, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 0u * 64u), vm1, 0));
                a1 = _mm512_xor_si512(a1, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 1u * 64u), vm1, 0));
                a2 = _mm512_xor_si512(a2, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 2u * 64u), vm1, 0));
                a3 = _mm512_xor_si512(a3, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 3u * 64u), vm1, 0));
                a4 = _mm512_xor_si512(a4, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 4u * 64u), vm1, 0));
                a5 = _mm512_xor_si512(a5, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 5u * 64u), vm1, 0));
                a6 = _mm512_xor_si512(a6, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 6u * 64u), vm1, 0));
                a7 = _mm512_xor_si512(a7, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 7u * 64u), vm1, 0));
            }
        }
        if (bj < q_blk) {
            const uint64_t mat = row_mats[bj];
            if (mat != 0u) {
                const __m512i vmat = _mm512_set1_epi64(static_cast<long long>(mat));
                const uint8_t* sb = src_transposed + static_cast<size_t>(bj) * 512u;
                a0 = _mm512_xor_si512(a0, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 0u * 64u), vmat, 0));
                a1 = _mm512_xor_si512(a1, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 1u * 64u), vmat, 0));
                a2 = _mm512_xor_si512(a2, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 2u * 64u), vmat, 0));
                a3 = _mm512_xor_si512(a3, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 3u * 64u), vmat, 0));
                a4 = _mm512_xor_si512(a4, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 4u * 64u), vmat, 0));
                a5 = _mm512_xor_si512(a5, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 5u * 64u), vmat, 0));
                a6 = _mm512_xor_si512(a6, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 6u * 64u), vmat, 0));
                a7 = _mm512_xor_si512(a7, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 7u * 64u), vmat, 0));
            }
        }
        const __m512i o0 = _mm512_ternarylogic_epi64(a0, a1, a2, 0xFE);
        const __m512i o1 = _mm512_ternarylogic_epi64(a3, a4, a5, 0xFE);
        const __m512i o2 = _mm512_ternarylogic_epi64(a6, a7, o0, 0xFE);
        const __m512i err = _mm512_or_si512(o1, o2);
        if (_mm512_test_epi64_mask(err, err) != 0u) return false;
    }
    return true;
}

#else
template <bool AccumulateDst, bool TransposeOut>
WH3_AVX512_NOINLINE void avx512_gfni_panel_matvec_t(uint8_t* dst_transposed,
                                                    const uint8_t* src_transposed,
                                                    const uint64_t* gfni_blocks,
                                                    uint32_t out_blocks,
                                                    uint32_t in_blocks) noexcept {
    uint32_t bi = 0u;
    // 2x output-block outer loop split into two 4-row sub-passes (roff = 0..192 and 256..448):
    // preserves 100% 2x L1D source cacheline reuse across row0 & row1 while bounding peak live
    // ZMM state to <= 18 / 32 registers (0 ZMM spills across GCC/Clang -O2/-O3/-Os & all PGO modes).
    for (; bi + 1u < out_blocks; bi += 2u) {
        uint8_t* dst0 = dst_transposed + static_cast<size_t>(bi) * 512u;
        uint8_t* dst1 = dst0 + 512u;
        const uint64_t* row0 = gfni_blocks + static_cast<size_t>(bi) * in_blocks;
        const uint64_t* row1 = row0 + in_blocks;

        for (uint32_t half = 0u; half < 2u; ++half) {
            const size_t h_off = static_cast<size_t>(half) * 256u;
            uint8_t* d0 = dst0 + h_off;
            uint8_t* d1 = dst1 + h_off;
            __m512i a0, a1, a2, a3, b0, b1, b2, b3;
            if constexpr (AccumulateDst) {
                a0 = _mm512_loadu_si512(d0 + 0u * 64u); a1 = _mm512_loadu_si512(d0 + 1u * 64u);
                a2 = _mm512_loadu_si512(d0 + 2u * 64u); a3 = _mm512_loadu_si512(d0 + 3u * 64u);
                b0 = _mm512_loadu_si512(d1 + 0u * 64u); b1 = _mm512_loadu_si512(d1 + 1u * 64u);
                b2 = _mm512_loadu_si512(d1 + 2u * 64u); b3 = _mm512_loadu_si512(d1 + 3u * 64u);
            } else {
                a0 = _mm512_setzero_si512(); a1 = a0; a2 = a0; a3 = a0;
                b0 = a0; b1 = a0; b2 = a0; b3 = a0;
            }

            uint32_t bj = 0u;
            for (; bj + 1u < in_blocks; bj += 2u) {
                const uint64_t m0a = row0[bj];
                const uint64_t m1a = row1[bj];
                const uint64_t m0b = row0[bj + 1u];
                const uint64_t m1b = row1[bj + 1u];
                if (m0a != 0u && m1a != 0u && m0b != 0u && m1b != 0u) {
                    const __m512i vm0a = _mm512_set1_epi64(static_cast<long long>(m0a));
                    const __m512i vm1a = _mm512_set1_epi64(static_cast<long long>(m1a));
                    const __m512i vm0b = _mm512_set1_epi64(static_cast<long long>(m0b));
                    const __m512i vm1b = _mm512_set1_epi64(static_cast<long long>(m1b));
                    const uint8_t* sba = src_transposed + static_cast<size_t>(bj) * 512u + h_off;
                    const uint8_t* sbb = sba + 512u;
                    auto pair_row = WH3_ZMM_CAP(__m512i& accA, __m512i& accB, size_t roff) noexcept {
                        const __m512i sa = _mm512_loadu_si512(sba + roff);
                        const __m512i sb = _mm512_loadu_si512(sbb + roff);
                        accA = _mm512_ternarylogic_epi64(
                            accA,
                            _mm512_gf2p8affine_epi64_epi8(sa, vm0a, 0),
                            _mm512_gf2p8affine_epi64_epi8(sb, vm0b, 0), 0x96);
                        accB = _mm512_ternarylogic_epi64(
                            accB,
                            _mm512_gf2p8affine_epi64_epi8(sa, vm1a, 0),
                            _mm512_gf2p8affine_epi64_epi8(sb, vm1b, 0), 0x96);
                    };
                    pair_row(a0, b0, 0u * 64u); pair_row(a1, b1, 1u * 64u);
                    pair_row(a2, b2, 2u * 64u); pair_row(a3, b3, 3u * 64u);
                    continue;
                }
                for (uint32_t jj = bj; jj < bj + 2u; ++jj) {
                    const uint64_t m0 = row0[jj];
                    const uint64_t m1 = row1[jj];
                    if ((m0 | m1) == 0u) continue;
                    const uint8_t* sb = src_transposed + static_cast<size_t>(jj) * 512u + h_off;
                    if (m0 != 0u && m1 != 0u) {
                        const __m512i vm0 = _mm512_set1_epi64(static_cast<long long>(m0));
                        const __m512i vm1 = _mm512_set1_epi64(static_cast<long long>(m1));
                        auto one_pair = WH3_ZMM_CAP(__m512i& accA, __m512i& accB, size_t roff) noexcept {
                            const __m512i sv = _mm512_loadu_si512(sb + roff);
                            accA = _mm512_xor_si512(accA, _mm512_gf2p8affine_epi64_epi8(sv, vm0, 0));
                            accB = _mm512_xor_si512(accB, _mm512_gf2p8affine_epi64_epi8(sv, vm1, 0));
                        };
                        one_pair(a0, b0, 0u * 64u); one_pair(a1, b1, 1u * 64u);
                        one_pair(a2, b2, 2u * 64u); one_pair(a3, b3, 3u * 64u);
                    } else if (m0 != 0u) {
                        const __m512i vm0 = _mm512_set1_epi64(static_cast<long long>(m0));
                        a0 = _mm512_xor_si512(a0, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 0u * 64u), vm0, 0));
                        a1 = _mm512_xor_si512(a1, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 1u * 64u), vm0, 0));
                        a2 = _mm512_xor_si512(a2, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 2u * 64u), vm0, 0));
                        a3 = _mm512_xor_si512(a3, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 3u * 64u), vm0, 0));
                    } else {
                        const __m512i vm1 = _mm512_set1_epi64(static_cast<long long>(m1));
                        b0 = _mm512_xor_si512(b0, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 0u * 64u), vm1, 0));
                        b1 = _mm512_xor_si512(b1, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 1u * 64u), vm1, 0));
                        b2 = _mm512_xor_si512(b2, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 2u * 64u), vm1, 0));
                        b3 = _mm512_xor_si512(b3, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 3u * 64u), vm1, 0));
                    }
                }
            }
            if (bj < in_blocks) {
                const uint64_t m0 = row0[bj];
                const uint64_t m1 = row1[bj];
                if ((m0 | m1) != 0u) {
                    const uint8_t* sb = src_transposed + static_cast<size_t>(bj) * 512u + h_off;
                    if (m0 != 0u && m1 != 0u) {
                        const __m512i vm0 = _mm512_set1_epi64(static_cast<long long>(m0));
                        const __m512i vm1 = _mm512_set1_epi64(static_cast<long long>(m1));
                        auto one_pair = WH3_ZMM_CAP(__m512i& accA, __m512i& accB, size_t roff) noexcept {
                            const __m512i sv = _mm512_loadu_si512(sb + roff);
                            accA = _mm512_xor_si512(accA, _mm512_gf2p8affine_epi64_epi8(sv, vm0, 0));
                            accB = _mm512_xor_si512(accB, _mm512_gf2p8affine_epi64_epi8(sv, vm1, 0));
                        };
                        one_pair(a0, b0, 0u * 64u); one_pair(a1, b1, 1u * 64u);
                        one_pair(a2, b2, 2u * 64u); one_pair(a3, b3, 3u * 64u);
                    } else if (m0 != 0u) {
                        const __m512i vm0 = _mm512_set1_epi64(static_cast<long long>(m0));
                        a0 = _mm512_xor_si512(a0, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 0u * 64u), vm0, 0));
                        a1 = _mm512_xor_si512(a1, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 1u * 64u), vm0, 0));
                        a2 = _mm512_xor_si512(a2, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 2u * 64u), vm0, 0));
                        a3 = _mm512_xor_si512(a3, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 3u * 64u), vm0, 0));
                    } else {
                        const __m512i vm1 = _mm512_set1_epi64(static_cast<long long>(m1));
                        b0 = _mm512_xor_si512(b0, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 0u * 64u), vm1, 0));
                        b1 = _mm512_xor_si512(b1, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 1u * 64u), vm1, 0));
                        b2 = _mm512_xor_si512(b2, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 2u * 64u), vm1, 0));
                        b3 = _mm512_xor_si512(b3, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 3u * 64u), vm1, 0));
                    }
                }
            }
            _mm512_storeu_si512(d0 + 0u * 64u, a0); _mm512_storeu_si512(d0 + 1u * 64u, a1);
            _mm512_storeu_si512(d0 + 2u * 64u, a2); _mm512_storeu_si512(d0 + 3u * 64u, a3);
            _mm512_storeu_si512(d1 + 0u * 64u, b0); _mm512_storeu_si512(d1 + 1u * 64u, b1);
            _mm512_storeu_si512(d1 + 2u * 64u, b2); _mm512_storeu_si512(d1 + 3u * 64u, b3);
        }

        if constexpr (TransposeOut) {
            for (uint32_t blk = 0u; blk < 2u; ++blk) {
                uint8_t* dp = dst0 + static_cast<size_t>(blk) * 512u;
                __m512i r0 = _mm512_loadu_si512(dp + 0u * 64u), r1 = _mm512_loadu_si512(dp + 1u * 64u);
                __m512i r2 = _mm512_loadu_si512(dp + 2u * 64u), r3 = _mm512_loadu_si512(dp + 3u * 64u);
                __m512i r4 = _mm512_loadu_si512(dp + 4u * 64u), r5 = _mm512_loadu_si512(dp + 5u * 64u);
                __m512i r6 = _mm512_loadu_si512(dp + 6u * 64u), r7 = _mm512_loadu_si512(dp + 7u * 64u);
                avx512_gfni_priv_inv_regs(r0, r1, r2, r3, r4, r5, r6, r7);
                _mm512_storeu_si512(dp + 0u * 64u, r0); _mm512_storeu_si512(dp + 1u * 64u, r1);
                _mm512_storeu_si512(dp + 2u * 64u, r2); _mm512_storeu_si512(dp + 3u * 64u, r3);
                _mm512_storeu_si512(dp + 4u * 64u, r4); _mm512_storeu_si512(dp + 5u * 64u, r5);
                _mm512_storeu_si512(dp + 6u * 64u, r6); _mm512_storeu_si512(dp + 7u * 64u, r7);
            }
        }
    }

    // 1-block remainder (`<= 14 / 32` ZMMs live)
    if (bi < out_blocks) {
        uint8_t* dst = dst_transposed + static_cast<size_t>(bi) * 512u;
        const uint64_t* row_mats = gfni_blocks + static_cast<size_t>(bi) * in_blocks;
        __m512i a0, a1, a2, a3, a4, a5, a6, a7;
        if constexpr (AccumulateDst) {
            a0 = _mm512_loadu_si512(dst + 0u * 64u); a1 = _mm512_loadu_si512(dst + 1u * 64u);
            a2 = _mm512_loadu_si512(dst + 2u * 64u); a3 = _mm512_loadu_si512(dst + 3u * 64u);
            a4 = _mm512_loadu_si512(dst + 4u * 64u); a5 = _mm512_loadu_si512(dst + 5u * 64u);
            a6 = _mm512_loadu_si512(dst + 6u * 64u); a7 = _mm512_loadu_si512(dst + 7u * 64u);
        } else {
            a0 = _mm512_setzero_si512(); a1 = a0; a2 = a0; a3 = a0;
            a4 = a0; a5 = a0; a6 = a0; a7 = a0;
        }
        uint32_t bj = 0u;
        for (; bj + 1u < in_blocks; bj += 2u) {
            const uint64_t m0 = row_mats[bj];
            const uint64_t m1 = row_mats[bj + 1u];
            if (m0 != 0u && m1 != 0u) {
                const __m512i vm0 = _mm512_set1_epi64(static_cast<long long>(m0));
                const __m512i vm1 = _mm512_set1_epi64(static_cast<long long>(m1));
                const uint8_t* sba = src_transposed + static_cast<size_t>(bj) * 512u;
                const uint8_t* sbb = sba + 512u;
                auto pair_one = WH3_ZMM_CAP(__m512i& acc, size_t roff) noexcept {
                    acc = _mm512_ternarylogic_epi64(
                        acc,
                        _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sba + roff), vm0, 0),
                        _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sbb + roff), vm1, 0), 0x96);
                };
                pair_one(a0, 0u * 64u); pair_one(a1, 1u * 64u);
                pair_one(a2, 2u * 64u); pair_one(a3, 3u * 64u);
                pair_one(a4, 4u * 64u); pair_one(a5, 5u * 64u);
                pair_one(a6, 6u * 64u); pair_one(a7, 7u * 64u);
            } else if (m0 != 0u) {
                const __m512i vm0 = _mm512_set1_epi64(static_cast<long long>(m0));
                const uint8_t* sb = src_transposed + static_cast<size_t>(bj) * 512u;
                a0 = _mm512_xor_si512(a0, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 0u * 64u), vm0, 0));
                a1 = _mm512_xor_si512(a1, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 1u * 64u), vm0, 0));
                a2 = _mm512_xor_si512(a2, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 2u * 64u), vm0, 0));
                a3 = _mm512_xor_si512(a3, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 3u * 64u), vm0, 0));
                a4 = _mm512_xor_si512(a4, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 4u * 64u), vm0, 0));
                a5 = _mm512_xor_si512(a5, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 5u * 64u), vm0, 0));
                a6 = _mm512_xor_si512(a6, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 6u * 64u), vm0, 0));
                a7 = _mm512_xor_si512(a7, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 7u * 64u), vm0, 0));
            } else if (m1 != 0u) {
                const __m512i vm1 = _mm512_set1_epi64(static_cast<long long>(m1));
                const uint8_t* sb = src_transposed + static_cast<size_t>(bj + 1u) * 512u;
                a0 = _mm512_xor_si512(a0, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 0u * 64u), vm1, 0));
                a1 = _mm512_xor_si512(a1, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 1u * 64u), vm1, 0));
                a2 = _mm512_xor_si512(a2, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 2u * 64u), vm1, 0));
                a3 = _mm512_xor_si512(a3, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 3u * 64u), vm1, 0));
                a4 = _mm512_xor_si512(a4, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 4u * 64u), vm1, 0));
                a5 = _mm512_xor_si512(a5, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 5u * 64u), vm1, 0));
                a6 = _mm512_xor_si512(a6, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 6u * 64u), vm1, 0));
                a7 = _mm512_xor_si512(a7, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 7u * 64u), vm1, 0));
            }
        }
        if (bj < in_blocks) {
            const uint64_t mat = row_mats[bj];
            if (mat != 0u) {
                const __m512i vmat = _mm512_set1_epi64(static_cast<long long>(mat));
                const uint8_t* sb = src_transposed + static_cast<size_t>(bj) * 512u;
                a0 = _mm512_xor_si512(a0, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 0u * 64u), vmat, 0));
                a1 = _mm512_xor_si512(a1, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 1u * 64u), vmat, 0));
                a2 = _mm512_xor_si512(a2, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 2u * 64u), vmat, 0));
                a3 = _mm512_xor_si512(a3, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 3u * 64u), vmat, 0));
                a4 = _mm512_xor_si512(a4, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 4u * 64u), vmat, 0));
                a5 = _mm512_xor_si512(a5, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 5u * 64u), vmat, 0));
                a6 = _mm512_xor_si512(a6, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 6u * 64u), vmat, 0));
                a7 = _mm512_xor_si512(a7, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 7u * 64u), vmat, 0));
            }
        }
        if constexpr (TransposeOut) {
            avx512_gfni_priv_inv_regs(a0, a1, a2, a3, a4, a5, a6, a7);
        }
        _mm512_storeu_si512(dst + 0u * 64u, a0); _mm512_storeu_si512(dst + 1u * 64u, a1);
        _mm512_storeu_si512(dst + 2u * 64u, a2); _mm512_storeu_si512(dst + 3u * 64u, a3);
        _mm512_storeu_si512(dst + 4u * 64u, a4); _mm512_storeu_si512(dst + 5u * 64u, a5);
        _mm512_storeu_si512(dst + 6u * 64u, a6); _mm512_storeu_si512(dst + 7u * 64u, a7);
    }
}

WH3_AVX512_NOINLINE bool avx512_gfni_panel_check_zero(const uint8_t* src_transposed,
                                                      const uint64_t* gfni_blocks,
                                                      uint32_t chk_blk,
                                                      uint32_t q_blk) noexcept {
    for (uint32_t bi = 0u; bi < chk_blk; ++bi) {
        const uint64_t* row_mats = gfni_blocks + static_cast<size_t>(bi) * q_blk;
        __m512i a0 = _mm512_setzero_si512(), a1 = a0, a2 = a0, a3 = a0;
        __m512i a4 = a0, a5 = a0, a6 = a0, a7 = a0;
        uint32_t bj = 0u;
        for (; bj + 1u < q_blk; bj += 2u) {
            const uint64_t m0 = row_mats[bj];
            const uint64_t m1 = row_mats[bj + 1u];
            if (m0 != 0u && m1 != 0u) {
                const __m512i vm0 = _mm512_set1_epi64(static_cast<long long>(m0));
                const __m512i vm1 = _mm512_set1_epi64(static_cast<long long>(m1));
                const uint8_t* sba = src_transposed + static_cast<size_t>(bj) * 512u;
                const uint8_t* sbb = sba + 512u;
                auto pair_one = WH3_ZMM_CAP(__m512i& acc, size_t roff) noexcept {
                    acc = _mm512_ternarylogic_epi64(
                        acc,
                        _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sba + roff), vm0, 0),
                        _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sbb + roff), vm1, 0), 0x96);
                };
                pair_one(a0, 0u * 64u); pair_one(a1, 1u * 64u);
                pair_one(a2, 2u * 64u); pair_one(a3, 3u * 64u);
                pair_one(a4, 4u * 64u); pair_one(a5, 5u * 64u);
                pair_one(a6, 6u * 64u); pair_one(a7, 7u * 64u);
            } else if (m0 != 0u) {
                const __m512i vm0 = _mm512_set1_epi64(static_cast<long long>(m0));
                const uint8_t* sb = src_transposed + static_cast<size_t>(bj) * 512u;
                a0 = _mm512_xor_si512(a0, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 0u * 64u), vm0, 0));
                a1 = _mm512_xor_si512(a1, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 1u * 64u), vm0, 0));
                a2 = _mm512_xor_si512(a2, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 2u * 64u), vm0, 0));
                a3 = _mm512_xor_si512(a3, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 3u * 64u), vm0, 0));
                a4 = _mm512_xor_si512(a4, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 4u * 64u), vm0, 0));
                a5 = _mm512_xor_si512(a5, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 5u * 64u), vm0, 0));
                a6 = _mm512_xor_si512(a6, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 6u * 64u), vm0, 0));
                a7 = _mm512_xor_si512(a7, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 7u * 64u), vm0, 0));
            } else if (m1 != 0u) {
                const __m512i vm1 = _mm512_set1_epi64(static_cast<long long>(m1));
                const uint8_t* sb = src_transposed + static_cast<size_t>(bj + 1u) * 512u;
                a0 = _mm512_xor_si512(a0, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 0u * 64u), vm1, 0));
                a1 = _mm512_xor_si512(a1, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 1u * 64u), vm1, 0));
                a2 = _mm512_xor_si512(a2, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 2u * 64u), vm1, 0));
                a3 = _mm512_xor_si512(a3, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 3u * 64u), vm1, 0));
                a4 = _mm512_xor_si512(a4, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 4u * 64u), vm1, 0));
                a5 = _mm512_xor_si512(a5, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 5u * 64u), vm1, 0));
                a6 = _mm512_xor_si512(a6, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 6u * 64u), vm1, 0));
                a7 = _mm512_xor_si512(a7, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 7u * 64u), vm1, 0));
            }
        }
        if (bj < q_blk) {
            const uint64_t mat = row_mats[bj];
            if (mat != 0u) {
                const __m512i vmat = _mm512_set1_epi64(static_cast<long long>(mat));
                const uint8_t* sb = src_transposed + static_cast<size_t>(bj) * 512u;
                a0 = _mm512_xor_si512(a0, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 0u * 64u), vmat, 0));
                a1 = _mm512_xor_si512(a1, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 1u * 64u), vmat, 0));
                a2 = _mm512_xor_si512(a2, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 2u * 64u), vmat, 0));
                a3 = _mm512_xor_si512(a3, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 3u * 64u), vmat, 0));
                a4 = _mm512_xor_si512(a4, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 4u * 64u), vmat, 0));
                a5 = _mm512_xor_si512(a5, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 5u * 64u), vmat, 0));
                a6 = _mm512_xor_si512(a6, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 6u * 64u), vmat, 0));
                a7 = _mm512_xor_si512(a7, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 7u * 64u), vmat, 0));
            }
        }
        const __m512i o0 = _mm512_ternarylogic_epi64(a0, a1, a2, 0xFE);
        const __m512i o1 = _mm512_ternarylogic_epi64(a3, a4, a5, 0xFE);
        const __m512i o2 = _mm512_ternarylogic_epi64(a6, a7, o0, 0xFE);
        const __m512i err = _mm512_or_si512(o1, o2);
        if (_mm512_test_epi64_mask(err, err) != 0u) return false;
    }
    return true;
}

#endif

void avx512_gfni_panel_matvec_64(uint8_t* dst_transposed,
                                 const uint8_t* src_transposed,
                                 const uint64_t* gfni_blocks,
                                 uint32_t out_blocks,
                                 uint32_t in_blocks) noexcept {
    avx512_gfni_panel_matvec_t<false, false>(dst_transposed, src_transposed, gfni_blocks, out_blocks, in_blocks);
}

void avx512_gfni_panel_matvec_xor_64(uint8_t* dst_transposed,
                                     const uint8_t* src_transposed,
                                     const uint64_t* gfni_blocks,
                                     uint32_t out_blocks,
                                     uint32_t in_blocks) noexcept {
    avx512_gfni_panel_matvec_t<true, false>(dst_transposed, src_transposed, gfni_blocks, out_blocks, in_blocks);
}

// ============================================================================
// 3. GF(2^64) (0x1B, theta = 2) Companion Primitives (<= 2 VPCLMULQDQ / strip!)
// ============================================================================

// OPT-01 (BUG-05): Exact 2-VPCLMULQDQ multiply using 0x1B = (1 + x)(1 + x^3) reduction.
// Marked NOINLINE so its straight-line 2-VPCLMULQDQ body stays outside every caller basic-block layout.
WH3_AVX512_NOINLINE __m512i avx512_gf64_mul_vec(__m512i va, uint64_t scalar) noexcept {
    const __m512i vb   = _mm512_set1_epi64(static_cast<long long>(scalar));
    const __m512i vlut = _mm512_broadcast_i32x4(
        _mm_setr_epi8(0x00, 0x1B, 0x2D, 0x36, 0x5A, 0x41, 0x77, 0x6C,
                      0, 0, 0, 0, 0, 0, 0, 0));
    const __m512i p0   = _mm512_clmulepi64_epi128(va, vb, 0x00);
    const __m512i p1   = _mm512_clmulepi64_epi128(va, vb, 0x11);
    const __m512i L    = _mm512_unpacklo_epi64(p0, p1);
    const __m512i H    = _mm512_unpackhi_epi64(p0, p1);
    const __m512i q    = _mm512_xor_si512(H, _mm512_slli_epi64(H, 1));
    const __m512i corr = _mm512_shuffle_epi8(vlut, _mm512_srli_epi64(H, 60));
    const __m512i lc   = _mm512_xor_si512(L, corr);
    return _mm512_ternarylogic_epi64(lc, q, _mm512_slli_epi64(q, 3), 0x96);
}

// P2A-P2-21 / S6-OPT-07: In-register 0-VPCLMULQDQ uncached GF(2^64) multiply via GFNI
// (0 stack tmp_map, 0 non-inlined scalar builder call across live acc, 11 ZMMs).
WH3_AVX512_NOINLINE __m512i avx512_gfni_gf64_mul_uncached_vec(__m512i x, uint64_t scalar) noexcept {
    const __m512i kByteShuf = _mm512_broadcast_i32x4(
        _mm_setr_epi8(0, 8, 1, 9, 2, 10, 3, 11, 4, 12, 5, 13, 6, 14, 7, 15));
    alignas(64) static constexpr uint16_t kWordPermArr[32] = {
        0u, 8u, 16u, 24u, 1u, 9u, 17u, 25u, 2u, 10u, 18u, 26u, 3u, 11u, 19u, 27u,
        4u, 12u, 20u, 28u, 5u, 13u, 21u, 29u, 6u, 14u, 22u, 30u, 7u, 15u, 23u, 31u
    };
    const __m512i kWordPerm = _mm512_loadu_si512(kWordPermArr);
    const __m512i kRev8Bytes = _mm512_broadcast_i32x4(
        _mm_setr_epi8(7, 6, 5, 4, 3, 2, 1, 0, 15, 14, 13, 12, 11, 10, 9, 8));
    const __m512i kMask7  = _mm512_set1_epi64(static_cast<long long>(0x00AA00AA00AA00AAULL));
    const __m512i kMask14 = _mm512_set1_epi64(static_cast<long long>(0x0000CCCC0000CCCCULL));
    const __m512i kMask28 = _mm512_set1_epi64(static_cast<long long>(0x00000000F0F0F0F0ULL));

    auto byte_t8 = WH3_ZMM_CAP(__m512i v) noexcept -> __m512i {
        return _mm512_permutexvar_epi16(kWordPerm, _mm512_shuffle_epi8(v, kByteShuf));
    };

    const __m512i xt = byte_t8(x);
    const __m512i vpoly = _mm512_set1_epi64(0x1B);
    auto xt1 = WH3_ZMM_CAP(__m512i w) noexcept -> __m512i {
        const __m512i hi = _mm512_srai_epi64(w, 63);
        return _mm512_xor_si512(_mm512_add_epi64(w, w), _mm512_and_si512(hi, vpoly));
    };
    const __m512i v0   = _mm512_set1_epi64(static_cast<long long>(scalar));
    const __m512i v01  = _mm512_mask_mov_epi64(v0,  static_cast<__mmask8>(0xAAu), xt1(v0));
    const __m512i v03  = _mm512_mask_mov_epi64(v01, static_cast<__mmask8>(0xCCu), xt1(xt1(v01)));
    __m512i V          = _mm512_mask_mov_epi64(v03, static_cast<__mmask8>(0xF0u), xt1(xt1(xt1(xt1(v03)))));
    __m512i yt = _mm512_setzero_si512();

    for (uint32_t ib = 0u; ib < 8u; ++ib) {
        __m512i m = byte_t8(V);
        __m512i t = _mm512_and_si512(_mm512_xor_si512(m, _mm512_srli_epi64(m, 7)), kMask7);
        m = _mm512_ternarylogic_epi64(m, t, _mm512_slli_epi64(t, 7), 0x96);
        t = _mm512_and_si512(_mm512_xor_si512(m, _mm512_srli_epi64(m, 14)), kMask14);
        m = _mm512_ternarylogic_epi64(m, t, _mm512_slli_epi64(t, 14), 0x96);
        t = _mm512_and_si512(_mm512_xor_si512(m, _mm512_srli_epi64(m, 28)), kMask28);
        m = _mm512_ternarylogic_epi64(m, t, _mm512_slli_epi64(t, 28), 0x96);
        m = _mm512_shuffle_epi8(m, kRev8Bytes);

        const __m512i xb = _mm512_permutexvar_epi64(_mm512_set1_epi64(static_cast<long long>(ib)), xt);
        yt = _mm512_xor_si512(yt, _mm512_gf2p8affine_epi64_epi8(xb, m, 0));

        if (ib < 7u) {
            const __m512i top8 = _mm512_srli_epi64(V, 56);
            const __m512i q1   = _mm512_xor_si512(top8, _mm512_slli_epi64(top8, 1));
            V = _mm512_ternarylogic_epi64(_mm512_slli_epi64(V, 8), q1, _mm512_slli_epi64(q1, 3), 0x96);
        }
    }
    return byte_t8(yt);
}

// OPT-01: 0-VPCLMULQDQ GF(2^64) constant-multiplier linear map for Krylov chains ci >= 1.
// Applies row-major map64[out_byte * 8 + in_byte] via 2-insn 8x8 byte transpose + 8 GFNI + tree fold.
WH3_AVX512_NOINLINE __m512i avx512_gfni_gf64_mul_map_vec(__m512i x, const uint64_t* map64) noexcept {
    const __m512i kByteShuf = _mm512_broadcast_i32x4(
        _mm_setr_epi8(0, 8, 1, 9, 2, 10, 3, 11, 4, 12, 5, 13, 6, 14, 7, 15));
    alignas(64) static constexpr uint16_t kWordPermArr[32] = {
        0u, 8u, 16u, 24u, 1u, 9u, 17u, 25u, 2u, 10u, 18u, 26u, 3u, 11u, 19u, 27u,
        4u, 12u, 20u, 28u, 5u, 13u, 21u, 29u, 6u, 14u, 22u, 30u, 7u, 15u, 23u, 31u
    };
    const __m512i kWordPerm = _mm512_loadu_si512(kWordPermArr);
    const __m512i xt = _mm512_permutexvar_epi16(kWordPerm, _mm512_shuffle_epi8(x, kByteShuf));
    const __m512i t0 = _mm512_gf2p8affine_epi64_epi8(xt, _mm512_loadu_si512(map64 + 0u * 8u), 0);
    const __m512i t1 = _mm512_gf2p8affine_epi64_epi8(xt, _mm512_loadu_si512(map64 + 1u * 8u), 0);
    const __m512i t2 = _mm512_gf2p8affine_epi64_epi8(xt, _mm512_loadu_si512(map64 + 2u * 8u), 0);
    const __m512i t3 = _mm512_gf2p8affine_epi64_epi8(xt, _mm512_loadu_si512(map64 + 3u * 8u), 0);
    const __m512i t4 = _mm512_gf2p8affine_epi64_epi8(xt, _mm512_loadu_si512(map64 + 4u * 8u), 0);
    const __m512i t5 = _mm512_gf2p8affine_epi64_epi8(xt, _mm512_loadu_si512(map64 + 5u * 8u), 0);
    const __m512i t6 = _mm512_gf2p8affine_epi64_epi8(xt, _mm512_loadu_si512(map64 + 6u * 8u), 0);
    const __m512i t7 = _mm512_gf2p8affine_epi64_epi8(xt, _mm512_loadu_si512(map64 + 7u * 8u), 0);
    auto fold256 = [](__m512i a, __m512i b) noexcept -> __m512i {
        return _mm512_xor_si512(_mm512_shuffle_i64x2(a, b, 0x44),
                                _mm512_shuffle_i64x2(a, b, 0xEE));
    };
    auto fold128 = [](__m512i a, __m512i b) noexcept -> __m512i {
        return _mm512_xor_si512(_mm512_shuffle_i64x2(a, b, 0x88),
                                _mm512_shuffle_i64x2(a, b, 0xDD));
    };
    const __m512i u02 = fold256(t0, t2);
    const __m512i u46 = fold256(t4, t6);
    const __m512i u13 = fold256(t1, t3);
    const __m512i u57 = fold256(t5, t7);
    const __m512i v0246 = fold128(u02, u46);
    const __m512i v1357 = fold128(u13, u57);
    const __m512i yt = _mm512_xor_si512(_mm512_unpacklo_epi64(v0246, v1357),
                                        _mm512_unpackhi_epi64(v0246, v1357));
    return _mm512_permutexvar_epi16(kWordPerm, _mm512_shuffle_epi8(yt, kByteShuf));
}

WH3_AVX512_ALWAYS_INLINE __m512i avx512_gf64_xt_vec(__m512i va, __m512i vpoly) noexcept {
    const __m512i mask = _mm512_srai_epi64(va, 63);
    const __m512i shl  = _mm512_add_epi64(va, va);
    return _mm512_ternarylogic_epi64(shl, mask, vpoly, 0x78);
}

void avx512_gfni_gf64_mul_64(uint8_t* dst64, const uint8_t* src64, uint64_t scalar) noexcept {
    _mm512_storeu_si512(dst64, avx512_gf64_mul_vec(_mm512_loadu_si512(src64), scalar));
}

void avx512_gfni_gf64_xt_64(uint8_t* dst64, const uint8_t* src64) noexcept {
    const __m512i vpoly = _mm512_set1_epi64(0x1B);
    _mm512_storeu_si512(dst64, avx512_gf64_xt_vec(_mm512_loadu_si512(src64), vpoly));
}

void avx512_gfni_gf64_xt_xor_64(uint8_t* dst64, const uint8_t* src64) noexcept {
    const __m512i vpoly = _mm512_set1_epi64(0x1B);
    const __m512i d = _mm512_loadu_si512(dst64);
    const __m512i s = _mm512_loadu_si512(src64);
    _mm512_storeu_si512(dst64, _mm512_xor_si512(avx512_gf64_xt_vec(d, vpoly), s));
}

void avx512_gfni_gf64_xor_xt_64(uint8_t* dst64, const uint8_t* src64) noexcept {
    const __m512i vpoly = _mm512_set1_epi64(0x1B);
    const __m512i d = _mm512_loadu_si512(dst64);
    const __m512i s = _mm512_loadu_si512(src64);
    _mm512_storeu_si512(dst64, _mm512_xor_si512(d, avx512_gf64_xt_vec(s, vpoly)));
}

// ============================================================================
// 4. 8-Wide SipHash-2-4 & Parameterized Retry-0 Support Samplers (u16 & u32)
// ============================================================================

WH3_AVX512_ALWAYS_INLINE void avx512_sipround(__m512i& v0, __m512i& v1, __m512i& v2, __m512i& v3) noexcept {
    v0 = _mm512_add_epi64(v0, v1);
    v1 = _mm512_xor_si512(_mm512_rol_epi64(v1, 13), v0);
    v0 = _mm512_rol_epi64(v0, 32);
    v2 = _mm512_add_epi64(v2, v3);
    v3 = _mm512_xor_si512(_mm512_rol_epi64(v3, 16), v2);
    v0 = _mm512_add_epi64(v0, v3);
    v3 = _mm512_xor_si512(_mm512_rol_epi64(v3, 21), v0);
    v2 = _mm512_add_epi64(v2, v1);
    v1 = _mm512_xor_si512(_mm512_rol_epi64(v1, 17), v2);
    v2 = _mm512_rol_epi64(v2, 32);
}

WH3_AVX512_ALWAYS_INLINE void avx512_sipround_x2(__m512i& a0, __m512i& a1, __m512i& a2, __m512i& a3,
                                                 __m512i& b0, __m512i& b1, __m512i& b2, __m512i& b3) noexcept {
    a0 = _mm512_add_epi64(a0, a1); b0 = _mm512_add_epi64(b0, b1);
    a1 = _mm512_xor_si512(_mm512_rol_epi64(a1, 13), a0); b1 = _mm512_xor_si512(_mm512_rol_epi64(b1, 13), b0);
    a0 = _mm512_rol_epi64(a0, 32); b0 = _mm512_rol_epi64(b0, 32);
    a2 = _mm512_add_epi64(a2, a3); b2 = _mm512_add_epi64(b2, b3);
    a3 = _mm512_xor_si512(_mm512_rol_epi64(a3, 16), a2); b3 = _mm512_xor_si512(_mm512_rol_epi64(b3, 16), b2);
    a0 = _mm512_add_epi64(a0, a3); b0 = _mm512_add_epi64(b0, b3);
    a3 = _mm512_xor_si512(_mm512_rol_epi64(a3, 21), a0); b3 = _mm512_xor_si512(_mm512_rol_epi64(b3, 21), b0);
    a2 = _mm512_add_epi64(a2, a1); b2 = _mm512_add_epi64(b2, b1);
    a1 = _mm512_xor_si512(_mm512_rol_epi64(a1, 17), a2); b1 = _mm512_xor_si512(_mm512_rol_epi64(b1, 17), b2);
    a2 = _mm512_rol_epi64(a2, 32); b2 = _mm512_rol_epi64(b2, 32);
}

WH3_AVX512_ALWAYS_INLINE __m512i avx512_siphash_8(__m512i iv0, __m512i iv1, __m512i iv2, __m512i iv3,
                                                  __m512i vb, __m512i vff, __m512i m) noexcept {
    __m512i v0 = iv0, v1 = iv1, v2 = iv2, v3 = _mm512_xor_si512(iv3, m);
    avx512_sipround(v0, v1, v2, v3); avx512_sipround(v0, v1, v2, v3);
    v0 = _mm512_xor_si512(v0, m);
    v3 = _mm512_xor_si512(v3, vb);
    avx512_sipround(v0, v1, v2, v3); avx512_sipround(v0, v1, v2, v3);
    v0 = _mm512_xor_si512(v0, vb);
    v2 = _mm512_xor_si512(v2, vff);
    avx512_sipround(v0, v1, v2, v3); avx512_sipround(v0, v1, v2, v3);
    avx512_sipround(v0, v1, v2, v3); avx512_sipround(v0, v1, v2, v3);
    return _mm512_xor_si512(_mm512_ternarylogic_epi64(v0, v1, v2, 0x96), v3);
}

WH3_AVX512_ALWAYS_INLINE void avx512_siphash_8x2(__m512i iv0, __m512i iv1, __m512i iv2, __m512i iv3,
                                                 __m512i vb, __m512i vff,
                                                 __m512i ma, __m512i mb,
                                                 __m512i& out_a, __m512i& out_b) noexcept {
    __m512i a0 = iv0, a1 = iv1, a2 = iv2, a3 = _mm512_xor_si512(iv3, ma);
    __m512i b0 = iv0, b1 = iv1, b2 = iv2, b3 = _mm512_xor_si512(iv3, mb);
    avx512_sipround_x2(a0, a1, a2, a3, b0, b1, b2, b3);
    avx512_sipround_x2(a0, a1, a2, a3, b0, b1, b2, b3);
    a0 = _mm512_xor_si512(a0, ma); b0 = _mm512_xor_si512(b0, mb);
    a3 = _mm512_xor_si512(a3, vb); b3 = _mm512_xor_si512(b3, vb);
    avx512_sipround_x2(a0, a1, a2, a3, b0, b1, b2, b3);
    avx512_sipround_x2(a0, a1, a2, a3, b0, b1, b2, b3);
    a0 = _mm512_xor_si512(a0, vb);  b0 = _mm512_xor_si512(b0, vb);
    a2 = _mm512_xor_si512(a2, vff); b2 = _mm512_xor_si512(b2, vff);
    avx512_sipround_x2(a0, a1, a2, a3, b0, b1, b2, b3);
    avx512_sipround_x2(a0, a1, a2, a3, b0, b1, b2, b3);
    avx512_sipround_x2(a0, a1, a2, a3, b0, b1, b2, b3);
    avx512_sipround_x2(a0, a1, a2, a3, b0, b1, b2, b3);
    out_a = _mm512_xor_si512(_mm512_ternarylogic_epi64(a0, a1, a2, 0x96), a3);
    out_b = _mm512_xor_si512(_mm512_ternarylogic_epi64(b0, b1, b2, 0x96), b3);
}

void avx512_gfni_siphash24_batch(uint64_t k0, uint64_t k1,
                                 const uint64_t* msgs, uint64_t* outs, size_t count) noexcept {
    const __m512i iv0 = _mm512_set1_epi64(static_cast<long long>(0x736f6d6570736575ULL ^ k0));
    const __m512i iv1 = _mm512_set1_epi64(static_cast<long long>(0x646f72616e646f6dULL ^ k1));
    const __m512i iv2 = _mm512_set1_epi64(static_cast<long long>(0x6c7967656e657261ULL ^ k0));
    const __m512i iv3 = _mm512_set1_epi64(static_cast<long long>(0x7465646279746573ULL ^ k1));
    const __m512i vb  = _mm512_set1_epi64(static_cast<long long>(uint64_t{8u} << 56u));
    const __m512i vff = _mm512_set1_epi64(0xFFLL);

    size_t i = 0u;
    for (; i + 16u <= count; i += 16u) {
        __m512i oa, ob;
        avx512_siphash_8x2(iv0, iv1, iv2, iv3, vb, vff,
                           _mm512_loadu_si512(msgs + i),
                           _mm512_loadu_si512(msgs + i + 8u), oa, ob);
        _mm512_storeu_si512(outs + i, oa);
        _mm512_storeu_si512(outs + i + 8u, ob);
    }
    for (; i + 8u <= count; i += 8u) {
        const __m512i m = _mm512_loadu_si512(msgs + i);
        _mm512_storeu_si512(outs + i, avx512_siphash_8(iv0, iv1, iv2, iv3, vb, vff, m));
    }
    if (i < count) {
        const __mmask8 km = static_cast<__mmask8>((1u << (count - i)) - 1u);
        const __m512i m = _mm512_maskz_loadu_epi64(km, msgs + i);
        _mm512_mask_storeu_epi64(outs + i, km, avx512_siphash_8(iv0, iv1, iv2, iv3, vb, vff, m));
    }
}

void avx512_gfni_siphash24_counter_batch(uint64_t k0, uint64_t k1,
                                         uint64_t ctr_start, uint64_t* outs, size_t count) noexcept {
    const __m512i iv0 = _mm512_set1_epi64(static_cast<long long>(0x736f6d6570736575ULL ^ k0));
    const __m512i iv1 = _mm512_set1_epi64(static_cast<long long>(0x646f72616e646f6dULL ^ k1));
    const __m512i iv2 = _mm512_set1_epi64(static_cast<long long>(0x6c7967656e657261ULL ^ k0));
    const __m512i iv3 = _mm512_set1_epi64(static_cast<long long>(0x7465646279746573ULL ^ k1));
    const __m512i vb  = _mm512_set1_epi64(static_cast<long long>(uint64_t{8u} << 56u));
    const __m512i vff = _mm512_set1_epi64(0xFFLL);
    const __m512i vstep8 = _mm512_set1_epi64(8LL);
    const __m512i vstep16 = _mm512_set1_epi64(16LL);
    __m512i m0 = _mm512_add_epi64(
        _mm512_set1_epi64(static_cast<long long>(ctr_start)),
        _mm512_set_epi64(7LL, 6LL, 5LL, 4LL, 3LL, 2LL, 1LL, 0LL));

    size_t i = 0u;
    for (; i + 16u <= count; i += 16u) {
        const __m512i m1 = _mm512_add_epi64(m0, vstep8);
        __m512i oa, ob;
        avx512_siphash_8x2(iv0, iv1, iv2, iv3, vb, vff, m0, m1, oa, ob);
        _mm512_storeu_si512(outs + i, oa);
        _mm512_storeu_si512(outs + i + 8u, ob);
        m0 = _mm512_add_epi64(m0, vstep16);
    }
    for (; i + 8u <= count; i += 8u) {
        _mm512_storeu_si512(outs + i, avx512_siphash_8(iv0, iv1, iv2, iv3, vb, vff, m0));
        m0 = _mm512_add_epi64(m0, vstep8);
    }
    if (i < count) {
        const __mmask8 km = static_cast<__mmask8>((1u << (count - i)) - 1u);
        _mm512_mask_storeu_epi64(outs + i, km, avx512_siphash_8(iv0, iv1, iv2, iv3, vb, vff, m0));
    }
}

inline bool avx512_support_rule_valid(const Wh3SupportRule* rule) noexcept {
    if (rule == nullptr) return false;
    const uint32_t a = rule->a;
    const uint32_t p = rule->p;
    const uint32_t draw_w = rule->draw_w;
    const uint32_t max_deg = rule->max_supp_deg;
    if (draw_w == 0u || draw_w > 24u || max_deg == 0u || max_deg > 6u) return false;
    if (5u + max_deg * draw_w > 128u) return false;
    if (static_cast<uint32_t>(rule->d0_a) > a || static_cast<uint32_t>(rule->d0_p) > p ||
        static_cast<uint32_t>(rule->d0_a) + static_cast<uint32_t>(rule->d0_p) > max_deg) return false;
    if (static_cast<uint32_t>(rule->d1_a) > a || static_cast<uint32_t>(rule->d1_p) > p ||
        static_cast<uint32_t>(rule->d1_a) + static_cast<uint32_t>(rule->d1_p) > max_deg) return false;
    if (static_cast<uint32_t>(rule->d2_a) > a || static_cast<uint32_t>(rule->d2_a) > max_deg) return false;
    return true;
}


template <typename ColIdx>
struct FastSuppRow20 {
    uint32_t r[6];
    uint32_t th[6];
    uint32_t b[6];
    ColIdx   fb[6];
};

template <typename ColIdx>
inline bool init_fast_supp_rows_20(const Wh3SupportRule* rule, FastSuppRow20<ColIdx> rows[3], uint32_t* out_mode) noexcept {
    if (rule->sel_t0 > rule->sel_t1) return false;
    const uint32_t w   = rule->draw_w;
    const uint32_t deg = rule->max_supp_deg;
    if (!((w == 20u && (deg == 6u || deg == 5u)) || (w == 24u && deg == 5u))) return false;
    if (static_cast<uint32_t>(rule->d0_a) + rule->d0_p != deg ||
        static_cast<uint32_t>(rule->d1_a) + rule->d1_p != deg ||
        rule->d2_a != deg) {
        return false;
    }
    const uint32_t two_w = 1u << w;
    const uint32_t a = rule->a;
    const uint32_t p = rule->p;
    const uint32_t da[3] = {rule->d0_a, rule->d1_a, rule->d2_a};
    const uint32_t dp[3] = {rule->d0_p, rule->d1_p, 0u};
    for (uint32_t ci = 0u; ci < 3u; ++ci) {
        for (uint32_t z = 0u; z < 6u; ++z) {
            rows[ci].b[z] = 0u;
#if defined(__GNUC__) || defined(__clang__)
            __asm__("" : "+m"(rows[ci].b[z]));
#endif
        }
        uint32_t k = 0u;
        for (uint32_t j = a - da[ci]; j < a; ++j, ++k) {
            const uint32_t rt = j + 1u;
            rows[ci].r[k]  = rt;
            rows[ci].th[k] = two_w % rt;
            rows[ci].fb[k] = static_cast<ColIdx>(j);
        }
        for (uint32_t j = p - dp[ci]; j < p; ++j, ++k) {
            const uint32_t rt = j + 1u;
            rows[ci].r[k]  = rt;
            rows[ci].th[k] = two_w % rt;
            rows[ci].b[k]  = a;
            rows[ci].fb[k] = static_cast<ColIdx>(a + j);
        }
    }
    *out_mode = (w == 24u) ? 24u : deg;
    return true;
}

template <typename ColIdx>
inline bool extract_fast_supp_lane_24_deg5(uint64_t lo,
                                           uint64_t hi,
                                           uint32_t sel_t0,
                                           uint32_t sel_t1,
                                           const FastSuppRow20<ColIdx> rows[3],
                                           ColIdx* dst) noexcept {
    const uint32_t sel = static_cast<uint32_t>(lo & 0x1Fu);
    const uint32_t ci  = static_cast<uint32_t>(sel >= sel_t0) + static_cast<uint32_t>(sel >= sel_t1);
    const FastSuppRow20<ColIdx>& rw = rows[ci];

    const uint64_t x0 = (lo >>  5u) & 0xFFFFFFULL;
    const uint64_t x1 = (lo >> 29u) & 0xFFFFFFULL;
    const uint64_t x2 = ((lo >> 53u) | (hi << 11u)) & 0xFFFFFFULL;
    const uint64_t x3 = (hi >> 13u) & 0xFFFFFFULL;
    const uint64_t x4 = (hi >> 37u) & 0xFFFFFFULL;

    const uint64_t p0 = x0 * rw.r[0];
    const uint64_t p1 = x1 * rw.r[1];
    const uint64_t p2 = x2 * rw.r[2];
    const uint64_t p3 = x3 * rw.r[3];
    const uint64_t p4 = x4 * rw.r[4];

    const uint32_t bad = static_cast<uint32_t>((static_cast<uint32_t>(p0) & 0xFFFFFFu) < rw.th[0]) |
                         static_cast<uint32_t>((static_cast<uint32_t>(p1) & 0xFFFFFFu) < rw.th[1]) |
                         static_cast<uint32_t>((static_cast<uint32_t>(p2) & 0xFFFFFFu) < rw.th[2]) |
                         static_cast<uint32_t>((static_cast<uint32_t>(p3) & 0xFFFFFFu) < rw.th[3]) |
                         static_cast<uint32_t>((static_cast<uint32_t>(p4) & 0xFFFFFFu) < rw.th[4]);
    if (bad != 0u) [[unlikely]] {
        return false;
    }

    const ColIdx c0 = static_cast<ColIdx>(rw.b[0] + static_cast<uint32_t>(p0 >> 24u));
    ColIdx c1 = static_cast<ColIdx>(rw.b[1] + static_cast<uint32_t>(p1 >> 24u));
    c1 = (c1 == c0) ? rw.fb[1] : c1;
    ColIdx c2 = static_cast<ColIdx>(rw.b[2] + static_cast<uint32_t>(p2 >> 24u));
    c2 = ((static_cast<uint32_t>(c2 == c0) | static_cast<uint32_t>(c2 == c1)) != 0u) ? rw.fb[2] : c2;
    ColIdx c3 = static_cast<ColIdx>(rw.b[3] + static_cast<uint32_t>(p3 >> 24u));
    c3 = ((static_cast<uint32_t>(c3 == c0) | static_cast<uint32_t>(c3 == c1) |
           static_cast<uint32_t>(c3 == c2)) != 0u) ? rw.fb[3] : c3;
    ColIdx c4 = static_cast<ColIdx>(rw.b[4] + static_cast<uint32_t>(p4 >> 24u));
    c4 = ((static_cast<uint32_t>(c4 == c0) | static_cast<uint32_t>(c4 == c1) |
           static_cast<uint32_t>(c4 == c2) | static_cast<uint32_t>(c4 == c3)) != 0u) ? rw.fb[4] : c4;

    dst[0] = c0; dst[1] = c1; dst[2] = c2; dst[3] = c3; dst[4] = c4;
    return true;
}

template <typename ColIdx, uint32_t Deg>
inline bool extract_fast_supp_lane_20(uint64_t lo,
                                      uint64_t hi,
                                      uint32_t sel_t0,
                                      uint32_t sel_t1,
                                      const FastSuppRow20<ColIdx> rows[3],
                                      ColIdx* dst) noexcept {
    const uint32_t sel = static_cast<uint32_t>(lo & 0x1Fu);
    const uint32_t ci  = static_cast<uint32_t>(sel >= sel_t0) + static_cast<uint32_t>(sel >= sel_t1);
    const FastSuppRow20<ColIdx>& rw = rows[ci];

    const uint64_t x0 = (lo >>  5u) & 0xFFFFFULL;
    const uint64_t x1 = (lo >> 25u) & 0xFFFFFULL;
    const uint64_t x2 = ((lo >> 45u) | (hi << 19u)) & 0xFFFFFULL;
    const uint64_t x3 = (hi >>  1u) & 0xFFFFFULL;
    const uint64_t x4 = (hi >> 21u) & 0xFFFFFULL;

    const uint64_t p0 = x0 * rw.r[0];
    const uint64_t p1 = x1 * rw.r[1];
    const uint64_t p2 = x2 * rw.r[2];
    const uint64_t p3 = x3 * rw.r[3];
    const uint64_t p4 = x4 * rw.r[4];

    uint32_t bad = static_cast<uint32_t>((static_cast<uint32_t>(p0) & 0xFFFFFu) < rw.th[0]) |
                   static_cast<uint32_t>((static_cast<uint32_t>(p1) & 0xFFFFFu) < rw.th[1]) |
                   static_cast<uint32_t>((static_cast<uint32_t>(p2) & 0xFFFFFu) < rw.th[2]) |
                   static_cast<uint32_t>((static_cast<uint32_t>(p3) & 0xFFFFFu) < rw.th[3]) |
                   static_cast<uint32_t>((static_cast<uint32_t>(p4) & 0xFFFFFu) < rw.th[4]);
    uint64_t p5 = 0ULL;
    if constexpr (Deg == 6u) {
        const uint64_t x5 = (hi >> 41u) & 0xFFFFFULL;
        p5 = x5 * rw.r[5];
        bad |= static_cast<uint32_t>((static_cast<uint32_t>(p5) & 0xFFFFFu) < rw.th[5]);
    }
    if (bad != 0u) [[unlikely]] {
        return false;
    }

    const ColIdx c0 = static_cast<ColIdx>(rw.b[0] + static_cast<uint32_t>(p0 >> 20u));
    ColIdx c1 = static_cast<ColIdx>(rw.b[1] + static_cast<uint32_t>(p1 >> 20u));
    c1 = (c1 == c0) ? rw.fb[1] : c1;
    ColIdx c2 = static_cast<ColIdx>(rw.b[2] + static_cast<uint32_t>(p2 >> 20u));
    c2 = ((static_cast<uint32_t>(c2 == c0) | static_cast<uint32_t>(c2 == c1)) != 0u) ? rw.fb[2] : c2;
    ColIdx c3 = static_cast<ColIdx>(rw.b[3] + static_cast<uint32_t>(p3 >> 20u));
    c3 = ((static_cast<uint32_t>(c3 == c0) | static_cast<uint32_t>(c3 == c1) |
           static_cast<uint32_t>(c3 == c2)) != 0u) ? rw.fb[3] : c3;
    ColIdx c4 = static_cast<ColIdx>(rw.b[4] + static_cast<uint32_t>(p4 >> 20u));
    c4 = ((static_cast<uint32_t>(c4 == c0) | static_cast<uint32_t>(c4 == c1) |
           static_cast<uint32_t>(c4 == c2) | static_cast<uint32_t>(c4 == c3)) != 0u) ? rw.fb[4] : c4;

    dst[0] = c0; dst[1] = c1; dst[2] = c2; dst[3] = c3; dst[4] = c4;
    if constexpr (Deg == 6u) {
        ColIdx c5 = static_cast<ColIdx>(rw.b[5] + static_cast<uint32_t>(p5 >> 20u));
        c5 = ((static_cast<uint32_t>(c5 == c0) | static_cast<uint32_t>(c5 == c1) |
               static_cast<uint32_t>(c5 == c2) | static_cast<uint32_t>(c5 == c3) |
               static_cast<uint32_t>(c5 == c4)) != 0u) ? rw.fb[5] : c5;
        dst[5] = c5;
    }
    return true;
}

template <typename ColIdx>
void avx512_sample_pc_support_retry0_impl(uint64_t sup_k0,
                                          uint64_t sup_k1,
                                          const Wh3SupportRule* rule,
                                          const uint32_t* pkt_ids,
                                          uint32_t id_base,
                                          size_t count,
                                          ColIdx* out_supp,
                                          uint32_t* out_reject_indices,
                                          size_t* out_reject_count) noexcept {
    if (!avx512_support_rule_valid(rule)) {
        for (size_t i = 0u; i < count; ++i) {
            out_reject_indices[i] = static_cast<uint32_t>(i);
        }
        *out_reject_count = count;
        return;
    }
    const __m512i iv0 = _mm512_set1_epi64(static_cast<long long>(0x736f6d6570736575ULL ^ sup_k0));
    const __m512i iv1 = _mm512_set1_epi64(static_cast<long long>(0x646f72616e646f6dULL ^ sup_k1));
    const __m512i iv2 = _mm512_set1_epi64(static_cast<long long>(0x6c7967656e657261ULL ^ sup_k0));
    const __m512i iv3 = _mm512_set1_epi64(static_cast<long long>(0x7465646279746573ULL ^ sup_k1));
    const __m512i vb  = _mm512_set1_epi64(static_cast<long long>(uint64_t{8u} << 56u));
    const __m512i vff = _mm512_set1_epi64(0xFFLL);
    const __m512i vhi_bit = _mm512_set1_epi64(static_cast<long long>(uint64_t{1u} << 32u));
    const __m256i vramp32 = _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7);

    const uint32_t sel_t0 = rule->sel_t0;
    const uint32_t sel_t1 = rule->sel_t1;
    size_t rej_cnt = 0u;
    alignas(64) uint64_t lo_arr[8];
    alignas(64) uint64_t hi_arr[8];

    FastSuppRow20<ColIdx> fast_rows_buf[3];
    FastSuppRow20<ColIdx>* fast_rows = fast_rows_buf;
#if defined(__GNUC__) || defined(__clang__)
    __asm__("" : "+r"(fast_rows));
#endif
    uint32_t fast_deg = 0u;
    if (init_fast_supp_rows_20<ColIdx>(rule, fast_rows, &fast_deg)) {
        size_t fi = 0u;
        while (fi < count) {
            const size_t n_batch = ((count - fi) >= 8u) ? 8u : (count - fi);
            __m512i mids;
            if (pkt_ids != nullptr) {
                if (n_batch == 8u) {
                    mids = _mm512_cvtepu32_epi64(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(pkt_ids + fi)));
                } else {
                    const __mmask8 km = static_cast<__mmask8>((1u << n_batch) - 1u);
                    mids = _mm512_cvtepu32_epi64(_mm256_maskz_loadu_epi32(km, pkt_ids + fi));
                }
            } else {
                const __m256i vbase32 = _mm256_set1_epi32(static_cast<int>(id_base + static_cast<uint32_t>(fi)));
                mids = _mm512_cvtepu32_epi64(_mm256_add_epi32(vbase32, vramp32));
            }
            __m512i vlo, vhi;
            avx512_siphash_8x2(iv0, iv1, iv2, iv3, vb, vff, mids, _mm512_or_si512(mids, vhi_bit), vlo, vhi);
            uint64_t* lp = lo_arr;
            uint64_t* hp = hi_arr;
#if defined(__GNUC__) || defined(__clang__)
            __asm__("" : "+r"(lp), "+r"(hp));
#endif


            _mm512_storeu_si512(reinterpret_cast<__m512i*>(lp), vlo);
            _mm512_storeu_si512(reinterpret_cast<__m512i*>(hp), vhi);
            if (fast_deg == 6u) {
                for (size_t lane = 0u; lane < n_batch; ++lane) {
                    if (!extract_fast_supp_lane_20<ColIdx, 6u>(
                            lp[lane], hp[lane], sel_t0, sel_t1, fast_rows, out_supp + (fi + lane) * 6u)) [[unlikely]] {
                        out_reject_indices[rej_cnt++] = static_cast<uint32_t>(fi + lane);
                    }
                }
            } else if (fast_deg == 24u) {
                for (size_t lane = 0u; lane < n_batch; ++lane) {
                    if (!extract_fast_supp_lane_24_deg5<ColIdx>(
                            lp[lane], hp[lane], sel_t0, sel_t1, fast_rows, out_supp + (fi + lane) * 5u)) [[unlikely]] {
                        out_reject_indices[rej_cnt++] = static_cast<uint32_t>(fi + lane);
                    }
                }
            } else {
                for (size_t lane = 0u; lane < n_batch; ++lane) {
                    if (!extract_fast_supp_lane_20<ColIdx, 5u>(
                            lp[lane], hp[lane], sel_t0, sel_t1, fast_rows, out_supp + (fi + lane) * 5u)) [[unlikely]] {
                        out_reject_indices[rej_cnt++] = static_cast<uint32_t>(fi + lane);
                    }
                }
            }
            fi += n_batch;
        }
        *out_reject_count = rej_cnt;
        return;
    }

    const uint32_t a = rule->a;
    const uint32_t p = rule->p;
    const uint32_t draw_w = rule->draw_w;
    const uint32_t max_supp_deg = rule->max_supp_deg;
    const uint64_t w_pow = uint64_t{1u} << draw_w;
    const uint64_t w_mask = w_pow - 1u;
    const uint32_t bases[2] = {0u, a};
    const uint32_t pops[2]  = {a, p};
    uint64_t th_a[6], th_p[6];
    for (uint32_t d = 0u; d < 6u; ++d) th_a[d] = (a > d) ? (w_pow % static_cast<uint64_t>(a - d)) : 0u;
    for (uint32_t d = 0u; d < 6u; ++d) th_p[d] = (p > d) ? (w_pow % static_cast<uint64_t>(p - d)) : 0u;
    const uint32_t d0_a = rule->d0_a, d0_p = rule->d0_p;
    const uint32_t d1_a = rule->d1_a, d1_p = rule->d1_p;
    const uint32_t d2_a = rule->d2_a;

    size_t i = 0u;
    while (i < count) {
        const size_t n_batch = ((count - i) >= 8u) ? 8u : (count - i);
        __m512i mids;
        if (pkt_ids != nullptr) {
            if (n_batch == 8u) {
                mids = _mm512_cvtepu32_epi64(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(pkt_ids + i)));
            } else {
                const __mmask8 km = static_cast<__mmask8>((1u << n_batch) - 1u);
                mids = _mm512_cvtepu32_epi64(_mm256_maskz_loadu_epi32(km, pkt_ids + i));
            }
        } else {
            const __m256i vbase32 = _mm256_set1_epi32(static_cast<int>(id_base + static_cast<uint32_t>(i)));
            mids = _mm512_cvtepu32_epi64(_mm256_add_epi32(vbase32, vramp32));
        }

        __m512i vlo, vhi;
        avx512_siphash_8x2(iv0, iv1, iv2, iv3, vb, vff, mids, _mm512_or_si512(mids, vhi_bit), vlo, vhi);
        uint64_t* lp = lo_arr;
        uint64_t* hp = hi_arr;
#if defined(__GNUC__) || defined(__clang__)
        __asm__("" : "+r"(lp), "+r"(hp));
#endif
        _mm512_storeu_si512(reinterpret_cast<__m512i*>(lp), vlo);
        _mm512_storeu_si512(reinterpret_cast<__m512i*>(hp), vhi);

        for (size_t lane = 0u; lane < n_batch; ++lane) {
            const uint64_t lo = lp[lane];
            const uint64_t hi = hp[lane];
            const uint32_t sel = static_cast<uint32_t>(lo & 0x1Fu);
            uint32_t d = 0u, hp = 0u;
            if (sel < sel_t0)      { d = d0_a; hp = d0_p; }
            else if (sel < sel_t1) { d = d1_a; hp = d1_p; }
            else                   { d = d2_a; hp = 0u; }

            ColIdx* dst = out_supp + (i + lane) * max_supp_deg;
            const uint32_t take[2] = {d, hp};
            uint32_t cnt = 0u;
            bool ok = true;
            for (uint32_t seg = 0u; seg < 2u; ++seg) {
                const uint32_t base = bases[seg];
                const uint32_t m_pop = pops[seg];
                const uint32_t t_cnt = take[seg];
                for (uint32_t j = m_pop - t_cnt; j < m_pop; ++j) {
                    const uint32_t bit_off = 5u + cnt * draw_w;
                    uint64_t x_t = (bit_off < 64u)
                        ? ((lo >> bit_off) | ((bit_off + draw_w > 64u) ? (hi << (64u - bit_off)) : 0u))
                        : (hi >> (bit_off - 64u));
                    x_t &= w_mask;
                    const uint64_t R_t = static_cast<uint64_t>(j + 1u);
                    const uint64_t prod = x_t * R_t;
                    const uint64_t r_mod = prod & w_mask;
                    const uint64_t th = (seg == 0u) ? th_a[a - 1u - j] : th_p[p - 1u - j];
                    if (r_mod < th) { ok = false; break; }
                    const ColIdx pos = static_cast<ColIdx>(base + static_cast<uint32_t>(prod >> draw_w));
                    bool exists = false;
                    for (uint32_t prev = 0u; prev < cnt; ++prev) {
                        if (dst[prev] == pos) { exists = true; break; }
                    }
                    dst[cnt++] = exists ? static_cast<ColIdx>(base + j) : pos;
                }
                if (!ok) break;
            }
            if (ok) {
                if (max_supp_deg == 6u && cnt == 5u) dst[5] = col_sentinel<ColIdx>();
            } else {
                out_reject_indices[rej_cnt++] = static_cast<uint32_t>(i + lane);
            }
        }
        i += n_batch;
    }
    *out_reject_count = rej_cnt;
}

void avx512_gfni_sample_pc_support_retry0_u16(uint64_t sup_k0, uint64_t sup_k1, const Wh3SupportRule* rule,
                                              const uint32_t* pkt_ids, uint32_t id_base, size_t count,
                                              uint16_t* out_supp, uint32_t* out_reject_indices,
                                              size_t* out_reject_count) noexcept {
    avx512_sample_pc_support_retry0_impl<uint16_t>(
        sup_k0, sup_k1, rule, pkt_ids, id_base, count, out_supp, out_reject_indices, out_reject_count);
}

void avx512_gfni_sample_pc_support_retry0_u32(uint64_t sup_k0, uint64_t sup_k1, const Wh3SupportRule* rule,
                                              const uint32_t* pkt_ids, uint32_t id_base, size_t count,
                                              uint32_t* out_supp, uint32_t* out_reject_indices,
                                              size_t* out_reject_count) noexcept {
    avx512_sample_pc_support_retry0_impl<uint32_t>(
        sup_k0, sup_k1, rule, pkt_ids, id_base, count, out_supp, out_reject_indices, out_reject_count);
}

// ============================================================================
// 5. Slabbed Symbolic F & H, M4RI RREF, Reverse Tag Prop & Krylov Pencil
// ============================================================================

template <typename ColIdx>
WH3_AVX512_ALWAYS_INLINE void avx512_get_plan_row(const Wh3SparseStripPlanT<ColIdx>& plan,
                                uint32_t row,
                                const ColIdx** out_ptr,
                                uint32_t* out_len) noexcept {
    if (row < plan.pkt_count) {
        const ColIdx* p = plan.rx_supp + static_cast<size_t>(row) * plan.max_supp_deg;
        *out_ptr = p;
        *out_len = (plan.max_supp_deg == 5u) ? 5u : ((p[5] == col_sentinel<ColIdx>()) ? 5u : 6u);
    } else {
        const uint32_t pr = row - plan.pkt_count;
        const uint32_t beg = plan.pre_offsets[pr];
        const uint32_t end = plan.pre_offsets[pr + 1u];
        *out_ptr = plan.pre_cols + beg;
        *out_len = end - beg;
    }
}

inline void avx512_xor_u64_words(uint64_t* dst, const uint64_t* src, uint32_t words) noexcept {
    if (words <= 4u) {
        if (words == 1u) { dst[0] ^= src[0]; return; }
        if (words == 2u) {
            _mm_storeu_si128(reinterpret_cast<__m128i*>(dst),
                             _mm_xor_si128(_mm_loadu_si128(reinterpret_cast<const __m128i*>(dst)),
                                           _mm_loadu_si128(reinterpret_cast<const __m128i*>(src))));
            return;
        }
        const __mmask8 km = static_cast<__mmask8>((1u << words) - 1u);
        _mm256_mask_storeu_epi64(dst, km,
                                 _mm256_xor_si256(_mm256_maskz_loadu_epi64(km, dst),
                                                  _mm256_maskz_loadu_epi64(km, src)));
        return;
    }
    uint32_t w = 0u;
    for (; w + 8u <= words; w += 8u) {
        _mm512_storeu_si512(dst + w, _mm512_xor_si512(_mm512_loadu_si512(dst + w), _mm512_loadu_si512(src + w)));
    }
    if (w < words) {
        const __mmask8 km = static_cast<__mmask8>((1u << (words - w)) - 1u);
        const __m512i a = _mm512_maskz_loadu_epi64(km, dst + w);
        const __m512i b = _mm512_maskz_loadu_epi64(km, src + w);
        _mm512_mask_storeu_epi64(dst + w, km, _mm512_xor_si512(a, b));
    }
}

inline void avx512_xor_copy_u64_words(uint64_t* dst, const uint64_t* a, const uint64_t* b, uint32_t words) noexcept {
    uint32_t w = 0u;
    for (; w + 8u <= words; w += 8u) {
        _mm512_storeu_si512(dst + w, _mm512_xor_si512(_mm512_loadu_si512(a + w), _mm512_loadu_si512(b + w)));
    }
    if (w < words) {
        const __mmask8 km = static_cast<__mmask8>((1u << (words - w)) - 1u);
        const __m512i va = _mm512_maskz_loadu_epi64(km, a + w);
        const __m512i vb = _mm512_maskz_loadu_epi64(km, b + w);
        _mm512_mask_storeu_epi64(dst + w, km, _mm512_xor_si512(va, vb));
    }
}

struct SlabOps1 {
    using V = uint64_t;
    static constexpr size_t kWords = 1u;
    static inline V zero() noexcept { return 0u; }
    static inline V ld(const uint64_t* p) noexcept { return *p; }
    static inline void st(uint64_t* p, V v) noexcept { *p = v; }
    static inline V xor2(V a, V b) noexcept { return a ^ b; }
    static inline V xor3(V a, V b, V c) noexcept { return a ^ b ^ c; }
};
struct SlabOps2 {
    using V = __m128i;
    static constexpr size_t kWords = 2u;
    static inline V zero() noexcept { return _mm_setzero_si128(); }
    static inline V ld(const uint64_t* p) noexcept { return _mm_loadu_si128(reinterpret_cast<const __m128i*>(p)); }
    static inline void st(uint64_t* p, V v) noexcept { _mm_storeu_si128(reinterpret_cast<__m128i*>(p), v); }
    static inline V xor2(V a, V b) noexcept { return _mm_xor_si128(a, b); }
    static inline V xor3(V a, V b, V c) noexcept { return _mm_ternarylogic_epi64(a, b, c, 0x96); }
};
struct SlabOps4 {
    using V = __m256i;
    static constexpr size_t kWords = 4u;
    static inline V zero() noexcept { return _mm256_setzero_si256(); }
    static inline V ld(const uint64_t* p) noexcept { return _mm256_loadu_si256(reinterpret_cast<const __m256i*>(p)); }
    static inline void st(uint64_t* p, V v) noexcept { _mm256_storeu_si256(reinterpret_cast<__m256i*>(p), v); }
    static inline V xor2(V a, V b) noexcept { return _mm256_xor_si256(a, b); }
    static inline V xor3(V a, V b, V c) noexcept { return _mm256_ternarylogic_epi64(a, b, c, 0x96); }
};
struct SlabOps8 {
    using V = __m512i;
    static constexpr size_t kWords = 8u;
    static inline V zero() noexcept { return _mm512_setzero_si512(); }
    static inline V ld(const uint64_t* p) noexcept { return _mm512_loadu_si512(p); }
    static inline void st(uint64_t* p, V v) noexcept { _mm512_storeu_si512(p, v); }
    static inline V xor2(V a, V b) noexcept { return _mm512_xor_si512(a, b); }
    static inline V xor3(V a, V b, V c) noexcept { return _mm512_ternarylogic_epi64(a, b, c, 0x96); }
};

template <typename ColIdx, typename Ops, uint32_t MaxDeg>
inline void avx512_symbolic_f_and_h_fast(const Wh3SparseStripPlanT<ColIdx>* plan,
                                         uint64_t* F_slab,
                                         uint64_t* H_aug,
                                         uint32_t w0,
                                         uint32_t u_words,
                                         uint32_t row_words) noexcept {
    using V = typename Ops::V;
    constexpr size_t kW = Ops::kWords;
    const uint32_t p0 = plan->p0;
    const uint32_t q  = plan->q;
    const uint32_t pkt_count = plan->pkt_count;
    const ColIdx* C = plan->C;
    const ColIdx* O = plan->O;
    const ColIdx* rx = plan->rx_supp;
    const uint32_t* pre_off = plan->pre_offsets;
    const ColIdx* pre_cols = plan->pre_cols;

    // OPT-03: Overwrite every active pivot F_slab[C[step]] directly without reading prior destination!
    for (uint32_t step = 0u; step < p0; ++step) {
        uint64_t* dst = F_slab + static_cast<size_t>(C[step]) * kW;
        const uint32_t row = static_cast<uint32_t>(O[step]);
        if (row < pkt_count) {
            const ColIdx* cs = rx + static_cast<size_t>(row) * MaxDeg;
            const V t0 = Ops::xor3(
                Ops::ld(F_slab + static_cast<size_t>(cs[0]) * kW),
                Ops::ld(F_slab + static_cast<size_t>(cs[1]) * kW),
                Ops::ld(F_slab + static_cast<size_t>(cs[2]) * kW));
            V acc;
            if constexpr (MaxDeg == 6u) {
                if (cs[5] != col_sentinel<ColIdx>()) {
                    acc = Ops::xor3(t0, Ops::ld(F_slab + static_cast<size_t>(cs[3]) * kW),
                                    Ops::ld(F_slab + static_cast<size_t>(cs[4]) * kW));
                } else {
                    acc = Ops::xor2(t0, Ops::ld(F_slab + static_cast<size_t>(cs[3]) * kW));
                }
            } else {
                acc = Ops::xor2(t0, Ops::ld(F_slab + static_cast<size_t>(cs[3]) * kW));
            }
            Ops::st(dst, acc);
        } else {
            const uint32_t pr = row - pkt_count;
            const uint32_t beg = pre_off[pr];
            const uint32_t end = pre_off[pr + 1u];
            V acc = Ops::zero();
            if (end > beg + 1u) {
                const uint32_t last = end - 1u;
                acc = Ops::ld(F_slab + static_cast<size_t>(pre_cols[beg]) * kW);
                uint32_t idx = beg + 1u;
                for (; idx + 1u < last; idx += 2u) {
                    acc = Ops::xor3(acc,
                                    Ops::ld(F_slab + static_cast<size_t>(pre_cols[idx]) * kW),
                                    Ops::ld(F_slab + static_cast<size_t>(pre_cols[idx + 1u]) * kW));
                }
                if (idx < last) {
                    acc = Ops::xor2(acc, Ops::ld(F_slab + static_cast<size_t>(pre_cols[idx]) * kW));
                }
            }
            Ops::st(dst, acc);
        }
    }
    for (uint32_t m_idx = 0u; m_idx < q; ++m_idx) {
        uint64_t* hrow = H_aug + static_cast<size_t>(m_idx) * row_words;
        uint64_t* hdst = hrow + w0;
        const uint32_t row = static_cast<uint32_t>(O[p0 + m_idx]);
        if (row < pkt_count) {
            const ColIdx* cs = rx + static_cast<size_t>(row) * MaxDeg;
            const V t0 = Ops::xor3(
                Ops::ld(F_slab + static_cast<size_t>(cs[0]) * kW),
                Ops::ld(F_slab + static_cast<size_t>(cs[1]) * kW),
                Ops::ld(F_slab + static_cast<size_t>(cs[2]) * kW));
            V acc;
            if constexpr (MaxDeg == 6u) {
                if (cs[5] != col_sentinel<ColIdx>()) {
                    const V t1 = Ops::xor3(
                        Ops::ld(F_slab + static_cast<size_t>(cs[3]) * kW),
                        Ops::ld(F_slab + static_cast<size_t>(cs[4]) * kW),
                        Ops::ld(F_slab + static_cast<size_t>(cs[5]) * kW));
                    acc = Ops::xor2(t0, t1);
                } else {
                    acc = Ops::xor3(t0, Ops::ld(F_slab + static_cast<size_t>(cs[3]) * kW),
                                    Ops::ld(F_slab + static_cast<size_t>(cs[4]) * kW));
                }
            } else {
                acc = Ops::xor3(t0, Ops::ld(F_slab + static_cast<size_t>(cs[3]) * kW),
                                Ops::ld(F_slab + static_cast<size_t>(cs[4]) * kW));
            }
            Ops::st(hdst, acc);
        } else {
            const uint32_t pr = row - pkt_count;
            const uint32_t beg = pre_off[pr];
            const uint32_t end = pre_off[pr + 1u];
            V acc = Ops::zero();
            if (beg < end) {
                acc = Ops::ld(F_slab + static_cast<size_t>(pre_cols[beg]) * kW);
                uint32_t idx = beg + 1u;
#if defined(__clang__)
                // Avoid spilling gather offsets for the one-word slab.
#pragma clang loop vectorize(disable) interleave(disable)
#endif
                for (; idx + 1u < end; idx += 2u) {
                    acc = Ops::xor3(acc,
                                    Ops::ld(F_slab + static_cast<size_t>(pre_cols[idx]) * kW),
                                    Ops::ld(F_slab + static_cast<size_t>(pre_cols[idx + 1u]) * kW));
                }
                if (idx < end) {
                    acc = Ops::xor2(acc, Ops::ld(F_slab + static_cast<size_t>(pre_cols[idx]) * kW));
                }
            }
            Ops::st(hdst, acc);
        }
        if (w0 == 0u && row_words > u_words) {
            for (uint32_t w = u_words; w < row_words; ++w) {
                hrow[w] = 0u;
            }
            const uint32_t diag_w = u_words + (m_idx >> 6u);
            if (diag_w < row_words) {
                hrow[diag_w] = uint64_t{1u} << (m_idx & 63u);
            }
        }
    }
}

template <typename ColIdx>
void avx512_symbolic_f_and_h_impl(const Wh3SparseStripPlanT<ColIdx>* plan,
                                  uint64_t* F_slab,
                                  uint64_t* H_aug,
                                  uint32_t w0,
                                  uint32_t sw,
                                  uint32_t u_words,
                                  uint32_t row_words) noexcept {
    if (plan->max_supp_deg == 5u || plan->max_supp_deg == 6u) {
        if (plan->max_supp_deg == 5u) {
            if (sw == 8u) { avx512_symbolic_f_and_h_fast<ColIdx, SlabOps8, 5u>(plan, F_slab, H_aug, w0, u_words, row_words); return; }
            if (sw == 4u) { avx512_symbolic_f_and_h_fast<ColIdx, SlabOps4, 5u>(plan, F_slab, H_aug, w0, u_words, row_words); return; }
            if (sw == 2u) { avx512_symbolic_f_and_h_fast<ColIdx, SlabOps2, 5u>(plan, F_slab, H_aug, w0, u_words, row_words); return; }
            if (sw == 1u) { avx512_symbolic_f_and_h_fast<ColIdx, SlabOps1, 5u>(plan, F_slab, H_aug, w0, u_words, row_words); return; }
        } else {
            if (sw == 8u) { avx512_symbolic_f_and_h_fast<ColIdx, SlabOps8, 6u>(plan, F_slab, H_aug, w0, u_words, row_words); return; }
            if (sw == 4u) { avx512_symbolic_f_and_h_fast<ColIdx, SlabOps4, 6u>(plan, F_slab, H_aug, w0, u_words, row_words); return; }
            if (sw == 2u) { avx512_symbolic_f_and_h_fast<ColIdx, SlabOps2, 6u>(plan, F_slab, H_aug, w0, u_words, row_words); return; }
            if (sw == 1u) { avx512_symbolic_f_and_h_fast<ColIdx, SlabOps1, 6u>(plan, F_slab, H_aug, w0, u_words, row_words); return; }
        }
    }

    const uint32_t p0 = plan->p0;
    const uint32_t q  = plan->q;
    // General sw path (OPT-03 overwrite-only contract)
    for (uint32_t step = 0u; step < p0; ++step) {
        const ColIdx piv_col = plan->C[step];
        const uint32_t row = static_cast<uint32_t>(plan->O[step]);
        const ColIdx* rcols = nullptr;
        uint32_t rlen = 0u;
        avx512_get_plan_row(*plan, row, &rcols, &rlen);
        uint64_t* dst = F_slab + static_cast<size_t>(piv_col) * sw;
        const uint32_t non_piv = (rlen > 0u) ? (rlen - 1u) : 0u;
        if (non_piv == 0u) {
            std::memset(dst, 0, static_cast<size_t>(sw) * sizeof(uint64_t));
        } else if (non_piv == 1u) {
            std::memcpy(dst, F_slab + static_cast<size_t>(rcols[0]) * sw, static_cast<size_t>(sw) * sizeof(uint64_t));
        } else {
            avx512_xor_copy_u64_words(dst, F_slab + static_cast<size_t>(rcols[0]) * sw,
                                      F_slab + static_cast<size_t>(rcols[1]) * sw, sw);
            for (uint32_t t = 2u; t < non_piv; ++t) {
                avx512_xor_u64_words(dst, F_slab + static_cast<size_t>(rcols[t]) * sw, sw);
            }
        }
    }
    for (uint32_t m_idx = 0u; m_idx < q; ++m_idx) {
        const uint32_t row = static_cast<uint32_t>(plan->O[p0 + m_idx]);
        const ColIdx* rcols = nullptr;
        uint32_t rlen = 0u;
        avx512_get_plan_row(*plan, row, &rcols, &rlen);
        uint64_t* hrow = H_aug + static_cast<size_t>(m_idx) * row_words;
        uint64_t* hdst = hrow + w0;
        if (rlen == 0u) {
            std::memset(hdst, 0, static_cast<size_t>(sw) * sizeof(uint64_t));
        } else if (rlen == 1u) {
            std::memcpy(hdst, F_slab + static_cast<size_t>(rcols[0]) * sw, static_cast<size_t>(sw) * sizeof(uint64_t));
        } else {
            avx512_xor_copy_u64_words(hdst, F_slab + static_cast<size_t>(rcols[0]) * sw,
                                      F_slab + static_cast<size_t>(rcols[1]) * sw, sw);
            for (uint32_t t = 2u; t < rlen; ++t) {
                avx512_xor_u64_words(hdst, F_slab + static_cast<size_t>(rcols[t]) * sw, sw);
            }
        }
        if (w0 == 0u && row_words > u_words) {
            for (uint32_t w = u_words; w < row_words; ++w) {
                hrow[w] = 0u;
            }
            const uint32_t diag_w = u_words + (m_idx >> 6u);
            if (diag_w < row_words) {
                hrow[diag_w] = uint64_t{1u} << (m_idx & 63u);
            }
        }
    }
}

void avx512_gfni_symbolic_f_and_h_u16(const Wh3SparseStripPlanU16* plan, uint64_t* F_slab, uint64_t* H_aug,
                                      uint32_t w0, uint32_t sw, uint32_t u_words, uint32_t row_words) noexcept {
    avx512_symbolic_f_and_h_impl<uint16_t>(plan, F_slab, H_aug, w0, sw, u_words, row_words);
}

void avx512_gfni_symbolic_f_and_h_u32(const Wh3SparseStripPlanU32* plan, uint64_t* F_slab, uint64_t* H_aug,
                                      uint32_t w0, uint32_t sw, uint32_t u_words, uint32_t row_words) noexcept {
    avx512_symbolic_f_and_h_impl<uint32_t>(plan, F_slab, H_aug, w0, sw, u_words, row_words);
}

// P2-OPT-06c (S6-OPT-06): Outlined 1..8-word L1D-pinned M4RI 4-entry Gray table build + sweep.
// Keeping this helper NOINLINE isolates ZMM live ranges from the pivot-search loop so GCC 13 -O3
// emits 0 ZMM spills and uses matched 64-bit V8DI `_mm512_xor_epi64` throughout.
WH3_AVX512_NOINLINE void avx512_gfni_m4ri_strip_le8(uint64_t* H_aug,
                                                    uint64_t* m4ri_tbl,
                                                    uint32_t q,
                                                    uint32_t row_words,
                                                    uint32_t blk_row_start,
                                                    uint32_t blk_cnt,
                                                    const uint32_t* blk_cols,
                                                    uint32_t w_off,
                                                    uint32_t cw_len) noexcept {
    const uint32_t tbl_sz = uint32_t{1u} << blk_cnt;
    const uint32_t blk_row_end = blk_row_start + blk_cnt;
    const bool contig = (blk_cols[blk_cnt - 1u] == blk_cols[0] + blk_cnt - 1u) &&
                        ((blk_cols[0] >> 6u) == (blk_cols[blk_cnt - 1u] >> 6u));
    const uint32_t cw0 = blk_cols[0] >> 6u;
    const uint32_t cs0 = blk_cols[0] & 63u;
    const uint32_t kmask = tbl_sz - 1u;

    uint32_t cws[8], css[8];
    const uint32_t nb = (blk_cnt <= 8u) ? blk_cnt : 8u;
    if (!contig) {
#if defined(__clang__)
#pragma clang loop vectorize(disable) interleave(disable)
#endif
        for (uint32_t b = 0u; b < nb; ++b) {
            cws[b] = blk_cols[b] >> 6u;
            css[b] = blk_cols[b] & 63u;
        }
    }

    auto extract_nib = [&](const uint64_t* rr) noexcept -> uint32_t {
        if (contig) return static_cast<uint32_t>((rr[cw0] >> cs0) & kmask);
        uint32_t nib = 0u;
#if defined(__clang__)
#pragma clang loop vectorize(disable) interleave(disable)
#endif
        for (uint32_t b = 0u; b < nb; ++b) {
            nib |= static_cast<uint32_t>((rr[cws[b]] >> css[b]) & 1u) << b;
#if defined(__GNUC__) && !defined(__clang__)
            __asm__("" : "+r"(nib));
#endif
        }
        return nib;
    };

    auto sweep_with = WH3_ZMM_CAP(uint32_t stride_w, auto xor_acc_fn) noexcept {
        auto sweep_range = WH3_ZMM_CAP(uint32_t r_beg, uint32_t r_end) noexcept {
            for (uint32_t r = r_beg; r < r_end; ++r) {
                uint64_t* rr = H_aug + static_cast<size_t>(r) * row_words;
                const uint32_t nib = extract_nib(rr);
                if (nib != 0u) {
                    xor_acc_fn(rr + w_off, m4ri_tbl + static_cast<size_t>(nib) * stride_w);
                }
            }
        };
        sweep_range(0u, blk_row_start);
        sweep_range(blk_row_end, q);
    };

    auto build_gray4 = WH3_ZMM_CAP(uint32_t stride_w, auto zero_fn, auto ld_fn, auto st_fn, auto xor_fn) noexcept {
        if (blk_cnt == 1u) {
            st_fn(m4ri_tbl, zero_fn());
            st_fn(m4ri_tbl + stride_w, ld_fn(H_aug + static_cast<size_t>(blk_row_start) * row_words + w_off));
            return;
        }
        const auto p0v = ld_fn(H_aug + static_cast<size_t>(blk_row_start + 0u) * row_words + w_off);
        const auto p1v = ld_fn(H_aug + static_cast<size_t>(blk_row_start + 1u) * row_words + w_off);
        const auto p01 = xor_fn(p0v, p1v);
        auto base = zero_fn();
        const uint32_t hi_sz = uint32_t{1u} << (blk_cnt - 2u);
        st_fn(m4ri_tbl + static_cast<size_t>(0u) * stride_w, base);
        st_fn(m4ri_tbl + static_cast<size_t>(1u) * stride_w, p0v);
        st_fn(m4ri_tbl + static_cast<size_t>(2u) * stride_w, p1v);
        st_fn(m4ri_tbl + static_cast<size_t>(3u) * stride_w, p01);
        for (uint32_t hi = 1u; hi < hi_sz; ++hi) {
            const uint32_t g_hi = hi ^ (hi >> 1u);
            const uint32_t bit = ctz64_fast(hi);
            const uint64_t* pr = H_aug + static_cast<size_t>(blk_row_start + 2u + bit) * row_words + w_off;
            base = xor_fn(base, ld_fn(pr));
            uint64_t* dst = m4ri_tbl + static_cast<size_t>(g_hi << 2u) * stride_w;
            st_fn(dst + static_cast<size_t>(0u) * stride_w, base);
            st_fn(dst + static_cast<size_t>(1u) * stride_w, xor_fn(base, p0v));
            st_fn(dst + static_cast<size_t>(2u) * stride_w, xor_fn(base, p1v));
            st_fn(dst + static_cast<size_t>(3u) * stride_w, xor_fn(base, p01));
        }
    };

    if (cw_len == 8u) {
        build_gray4(8u,
            []() noexcept -> __m512i { return _mm512_setzero_si512(); },
            [](const uint64_t* p) noexcept -> __m512i { return _mm512_loadu_si512(p); },
            [](uint64_t* p, __m512i v) noexcept { _mm512_storeu_si512(p, v); },
            [](__m512i a, __m512i b) noexcept -> __m512i { return _mm512_xor_epi64(a, b); });
        sweep_with(8u, [](uint64_t* d, const uint64_t* s) noexcept {
            _mm512_storeu_si512(d, _mm512_xor_epi64(_mm512_loadu_si512(d), _mm512_loadu_si512(s)));
        });
    } else if (cw_len == 1u) {
        build_gray4(1u,
            []() noexcept -> uint64_t { return 0u; },
            [](const uint64_t* p) noexcept -> uint64_t { return p[0]; },
            [](uint64_t* p, uint64_t v) noexcept { p[0] = v; },
            [](uint64_t a, uint64_t b) noexcept -> uint64_t { return a ^ b; });
        sweep_with(1u, [](uint64_t* d, const uint64_t* s) noexcept { d[0] ^= s[0]; });
    } else if (cw_len == 2u) {
        build_gray4(2u,
            []() noexcept -> __m128i { return _mm_setzero_si128(); },
            [](const uint64_t* p) noexcept -> __m128i { return _mm_loadu_si128(reinterpret_cast<const __m128i*>(p)); },
            [](uint64_t* p, __m128i v) noexcept { _mm_storeu_si128(reinterpret_cast<__m128i*>(p), v); },
            [](__m128i a, __m128i b) noexcept -> __m128i { return _mm_xor_si128(a, b); });
        sweep_with(2u, [](uint64_t* d, const uint64_t* s) noexcept {
            _mm_storeu_si128(reinterpret_cast<__m128i*>(d),
                             _mm_xor_si128(_mm_loadu_si128(reinterpret_cast<const __m128i*>(d)),
                                           _mm_loadu_si128(reinterpret_cast<const __m128i*>(s))));
        });
    } else if (cw_len <= 4u) {
        const __mmask8 km = static_cast<__mmask8>((1u << cw_len) - 1u);
        build_gray4(cw_len,
            []() noexcept -> __m256i { return _mm256_setzero_si256(); },
            [km](const uint64_t* p) noexcept -> __m256i { return _mm256_maskz_loadu_epi64(km, p); },
            [km](uint64_t* p, __m256i v) noexcept { _mm256_mask_storeu_epi64(p, km, v); },
            [](__m256i a, __m256i b) noexcept -> __m256i { return _mm256_xor_si256(a, b); });
        sweep_with(cw_len, [km](uint64_t* d, const uint64_t* s) noexcept {
            _mm256_mask_storeu_epi64(d, km,
                                     _mm256_xor_si256(_mm256_maskz_loadu_epi64(km, d),
                                                      _mm256_maskz_loadu_epi64(km, s)));
        });
    } else {
        const __mmask8 km = static_cast<__mmask8>((1u << cw_len) - 1u);
        build_gray4(cw_len,
            []() noexcept -> __m512i { return _mm512_setzero_si512(); },
            [km](const uint64_t* p) noexcept -> __m512i { return _mm512_maskz_loadu_epi64(km, p); },
            [km](uint64_t* p, __m512i v) noexcept { _mm512_mask_storeu_epi64(p, km, v); },
            [](__m512i a, __m512i b) noexcept -> __m512i { return _mm512_xor_epi64(a, b); });
        sweep_with(cw_len, [km](uint64_t* d, const uint64_t* s) noexcept {
            _mm512_mask_storeu_epi64(d, km,
                                     _mm512_xor_epi64(_mm512_maskz_loadu_epi64(km, d),
                                                      _mm512_maskz_loadu_epi64(km, s)));
        });
    }
}

uint32_t avx512_gfni_m4ri_rref(uint64_t* H_aug,
                               uint64_t* m4ri_tbl,
                               uint32_t tbl_max_entries,
                               uint8_t* is_piv,
                               uint16_t* piv_cols,
                               uint32_t q,
                               uint32_t u,
                               uint32_t row_words) noexcept {
    if (is_piv != nullptr && u > 0u) {
        std::memset(is_piv, 0, u);
    }
    if (q == 0u || u == 0u || tbl_max_entries < 2u || m4ri_tbl == nullptr) return 0u;
    // OPT-09 + P2-OPT-06b/c: Right-to-left L1D-pinned 8-word (64 B = 1 ZMM) column-strip tiling
    // (<= 16 KiB at k=8, <= 4 KiB at k=6), w_start = col >> 6, and 4-entry Gray table generation.
    const size_t tbl_cap_words = static_cast<size_t>(tbl_max_entries) * row_words;
    const uint32_t strip_w_cap = (row_words < 8u) ? row_words : 8u;
    const uint32_t tile_cap_entries = (strip_w_cap > 0u)
        ? static_cast<uint32_t>(tbl_cap_words / strip_w_cap) : tbl_max_entries;
    const uint32_t eff_entries = (tile_cap_entries > tbl_max_entries) ? tile_cap_entries : tbl_max_entries;

    uint32_t max_k = 1u;
    if (eff_entries >= 256u && q >= 512u)      max_k = 8u;
    else if (eff_entries >= 128u && q >= 192u) max_k = 7u;
    else if (eff_entries >= 64u && q >= 48u)   max_k = 6u;
    else if (eff_entries >= 32u && q >= 32u)   max_k = 5u;
    else if (eff_entries >= 16u)               max_k = 4u;
    else if (eff_entries >= 8u)                max_k = 3u;
    else if (eff_entries >= 4u)                max_k = 2u;

    uint32_t rank_r = 0u;
    uint32_t col = 0u;

    while (col < u && rank_r < q) {
        uint32_t blk_cols[8] = {};
        uint32_t blk_cnt = 0u;
        const uint32_t blk_row_start = rank_r;
        const uint32_t w_start = col >> 6u;

        while (col < u && rank_r < q && blk_cnt < max_k) {
            const uint32_t cw = col >> 6u;
            if (blk_cnt > 0u && (uint32_t{1u} << (blk_cnt + 1u)) > tbl_max_entries &&
                cw >= w_start + 8u) {
                break;
            }
            const uint32_t cs = col & 63u;
            const uint64_t cb = uint64_t{1u} << cs;

            uint32_t piv_col_bits = 0u;
#if defined(__clang__)
#pragma clang loop vectorize(disable) interleave(disable)
#endif
            for (uint32_t p = 0u; p < blk_cnt; ++p) {
                if ((H_aug[static_cast<size_t>(blk_row_start + p) * row_words + cw] & cb) != 0u) {
                    piv_col_bits |= (uint32_t{1u} << p);
                }
            }

            uint32_t piv = q;
            if (piv_col_bits == 0u) {
                for (uint32_t r = rank_r; r < q; ++r) {
                    if ((H_aug[static_cast<size_t>(r) * row_words + cw] & cb) != 0u) {
                        piv = r;
                        break;
                    }
                }
            } else if ((blk_cols[0] >> 6u) == cw) {
                uint64_t same_word_mask = cb;
                uint32_t pm = piv_col_bits;
                while (pm != 0u) {
                    const uint32_t p = ctz64_fast(pm);
                    pm &= (pm - 1u);
                    same_word_mask |= (uint64_t{1u} << (blk_cols[p] & 63u));
                }
                for (uint32_t r = rank_r; r < q; ++r) {
                    const uint64_t masked = H_aug[static_cast<size_t>(r) * row_words + cw] & same_word_mask;
                    if ((popcnt64_fast(masked) & 1u) != 0u) {
                        piv = r;
                        break;
                    }
                }
            } else {
                for (uint32_t r = rank_r; r < q; ++r) {
                    const uint64_t* rr = H_aug + static_cast<size_t>(r) * row_words;
                    uint64_t bit_val = (rr[cw] >> cs) & 1u;
                    uint32_t pm = piv_col_bits;
                    while (pm != 0u) {
                        const uint32_t p = ctz64_fast(pm);
                        pm &= (pm - 1u);
                        const uint32_t pc = blk_cols[p];
                        bit_val ^= ((rr[pc >> 6u] >> (pc & 63u)) & 1u);
                    }
                    if (bit_val != 0u) {
                        piv = r;
                        break;
                    }
                }
            }
            if (piv == q) {
                ++col;
                continue;
            }
            const uint32_t rem_w = row_words - w_start;
            if (piv != rank_r) {
                uint64_t* ra = H_aug + static_cast<size_t>(rank_r) * row_words + w_start;
                uint64_t* rb = H_aug + static_cast<size_t>(piv) * row_words + w_start;
                for (uint32_t w = 0u; w < rem_w; ++w) {
                    const uint64_t t = ra[w]; ra[w] = rb[w]; rb[w] = t;
                }
            }
            uint64_t* cur = H_aug + static_cast<size_t>(rank_r) * row_words;
            for (uint32_t p = 0u; p < blk_cnt; ++p) {
                const uint32_t pc = blk_cols[p];
                if ((cur[pc >> 6u] & (uint64_t{1u} << (pc & 63u))) != 0u) {
                    const uint64_t* pr = H_aug + static_cast<size_t>(blk_row_start + p) * row_words;
                    avx512_xor_u64_words(cur + w_start, pr + w_start, rem_w);
                }
            }
            for (uint32_t p = 0u; p < blk_cnt; ++p) {
                uint64_t* pr = H_aug + static_cast<size_t>(blk_row_start + p) * row_words;
                if ((pr[cw] & cb) != 0u) {
                    avx512_xor_u64_words(pr + w_start, cur + w_start, rem_w);
                }
            }
            blk_cols[blk_cnt] = col;
            piv_cols[rank_r] = static_cast<uint16_t>(col);
            if (is_piv != nullptr) is_piv[col] = 1u;
            ++blk_cnt;
            ++rank_r;
            ++col;
        }
        if (blk_cnt == 0u) break;

        const uint32_t rem_w = row_words - w_start;
        const uint32_t tbl_sz = uint32_t{1u} << blk_cnt;
        const uint32_t blk_row_end = blk_row_start + blk_cnt;

        if ((blk_cols[blk_cnt - 1u] >> 6u) < w_start + 8u &&
            static_cast<size_t>(tbl_sz) * ((rem_w < 8u) ? rem_w : 8u) <= tbl_cap_words) {
            // Right-to-left 8-word (64 B = 1 ZMM) L1D-pinned strips (<= 16 KiB even at k=8);
            // pivot word(s) live in strip 0 (processed LAST!).
            const uint32_t last_tw = ((rem_w - 1u) / 8u) * 8u;
            for (uint32_t tw_rev = last_tw + 8u; tw_rev > 0u; tw_rev -= 8u) {
                const uint32_t tw = tw_rev - 8u;
                const uint32_t cw_len = ((rem_w - tw) >= 8u) ? 8u : (rem_w - tw);
                avx512_gfni_m4ri_strip_le8(H_aug, m4ri_tbl, q, row_words,
                                           blk_row_start, blk_cnt, blk_cols, w_start + tw, cw_len);
            }
        } else {
            // Degenerate wide-pivot untiled fallback (guaranteed tbl_sz <= tbl_max_entries)
            const bool contig = (blk_cols[blk_cnt - 1u] == blk_cols[0] + blk_cnt - 1u) &&
                                ((blk_cols[0] >> 6u) == (blk_cols[blk_cnt - 1u] >> 6u));
            const uint32_t cw0 = blk_cols[0] >> 6u;
            const uint32_t cs0 = blk_cols[0] & 63u;
            const uint32_t kmask = tbl_sz - 1u;
            uint32_t cws[8], css[8];
            const uint32_t nb = (blk_cnt <= 8u) ? blk_cnt : 8u;
            if (!contig) {
#if defined(__clang__)
#pragma clang loop vectorize(disable) interleave(disable)
#endif
                for (uint32_t b = 0u; b < nb; ++b) {
                    cws[b] = blk_cols[b] >> 6u;
                    css[b] = blk_cols[b] & 63u;
                }
            }
            std::memset(m4ri_tbl, 0, static_cast<size_t>(rem_w) * sizeof(uint64_t));
            uint32_t prev_g = 0u;
            for (uint32_t idx = 1u; idx < tbl_sz; ++idx) {
                const uint32_t cur_g = idx ^ (idx >> 1u);
                const uint32_t bit = ctz64_fast(idx);
                const uint64_t* pr = H_aug + static_cast<size_t>(blk_row_start + bit) * row_words + w_start;
                const uint64_t* pt = m4ri_tbl + static_cast<size_t>(prev_g) * rem_w;
                uint64_t* dt = m4ri_tbl + static_cast<size_t>(cur_g) * rem_w;
                avx512_xor_copy_u64_words(dt, pt, pr, rem_w);
                prev_g = cur_g;
            }
            auto sweep_range = WH3_ZMM_CAP(uint32_t r_beg, uint32_t r_end) noexcept {
                for (uint32_t r = r_beg; r < r_end; ++r) {
                    uint64_t* rr = H_aug + static_cast<size_t>(r) * row_words;
                    uint32_t nib = 0u;
                    if (contig) {
                        nib = static_cast<uint32_t>((rr[cw0] >> cs0) & kmask);
                    } else {
#if defined(__clang__)
#pragma clang loop vectorize(disable) interleave(disable)
#endif
                        for (uint32_t b = 0u; b < nb; ++b) {
                            nib |= static_cast<uint32_t>((rr[cws[b]] >> css[b]) & 1u) << b;
#if defined(__GNUC__) && !defined(__clang__)
                            __asm__("" : "+r"(nib));
#endif
                        }
                    }
                    if (nib != 0u) {
                        avx512_xor_u64_words(rr + w_start, m4ri_tbl + static_cast<size_t>(nib) * rem_w, rem_w);
                    }
                }
            };
            sweep_range(0u, blk_row_start);
            sweep_range(blk_row_end, q);
        }
    }
    return rank_r;
}

template <typename ColIdx>
void avx512_reverse_tag_prop_96_impl(const Wh3SparseStripPlanT<ColIdx>* plan,
                                     const Wh3Tag96* tag_R,
                                     Wh3Tag96* TT) noexcept {
    const uint32_t n = plan->n;
    const uint32_t m = plan->m;
    const uint32_t p0 = plan->p0;
    const uint32_t pkt_count = plan->pkt_count;

    const Wh3Tag96* r0_tbl = tag_R;
    const Wh3Tag96* r1_tbl = tag_R + m;
    const Wh3Tag96* r2_tbl = tag_R + static_cast<size_t>(2u * m);
    auto ld128 = [](const Wh3Tag96* p) noexcept -> __m128i {
        return _mm_loadu_si128(reinterpret_cast<const __m128i*>(p));
    };
    auto st128 = [](Wh3Tag96* p, __m128i v) noexcept {
        _mm_storeu_si128(reinterpret_cast<__m128i*>(p), v);
    };
    auto xor128 = WH3_ZMM_CAP(uint32_t idx, __m128i v) noexcept {
        Wh3Tag96* p = TT + idx;
        st128(p, _mm_xor_si128(ld128(p), v));
    };

    const uint8_t* tc = plan->tag_coords_3;
    for (uint32_t c = 0u; c < n; ++c) {
        const __m128i a = ld128(r0_tbl + tc[0]);
        const __m128i b = ld128(r1_tbl + tc[1]);
        const __m128i d = ld128(r2_tbl + tc[2]);
        st128(TT + c, _mm_ternarylogic_epi64(a, b, d, 0x96));
        tc += 3u;
    }

    if (plan->max_supp_deg == 5u) {
        const ColIdx* C = plan->C;
        const ColIdx* O = plan->O;
        const ColIdx* rx = plan->rx_supp;
        const uint32_t* pre_off = plan->pre_offsets;
        const ColIdx* pre_cols = plan->pre_cols;
        for (uint32_t step = p0; step > 0u; --step) {
            const uint32_t k_idx = step - 1u;
            const __m128i tj = ld128(TT + C[k_idx]);
            const uint32_t row = static_cast<uint32_t>(O[k_idx]);
            if (row < pkt_count) {
                const ColIdx* cs = rx + static_cast<size_t>(row) * 5u;
                xor128(static_cast<uint32_t>(cs[0]), tj);
                xor128(static_cast<uint32_t>(cs[1]), tj);
                xor128(static_cast<uint32_t>(cs[2]), tj);
                xor128(static_cast<uint32_t>(cs[3]), tj);
            } else {
                const uint32_t pr = row - pkt_count;
                const uint32_t beg = pre_off[pr];
                const uint32_t end = pre_off[pr + 1u];
                const uint32_t last = (end > beg) ? (end - 1u) : beg;
                for (uint32_t idx = beg; idx < last; ++idx) {
                    xor128(static_cast<uint32_t>(pre_cols[idx]), tj);
                }
            }
        }
        return;
    }

    if (plan->max_supp_deg == 6u) {
        const ColIdx* C = plan->C;
        const ColIdx* O = plan->O;
        const ColIdx* rx = plan->rx_supp;
        const uint32_t* pre_off = plan->pre_offsets;
        const ColIdx* pre_cols = plan->pre_cols;
        for (uint32_t step = p0; step > 0u; --step) {
            const uint32_t k_idx = step - 1u;
            const __m128i tj = ld128(TT + C[k_idx]);
            const uint32_t row = static_cast<uint32_t>(O[k_idx]);
            if (row < pkt_count) {
                const ColIdx* cs = rx + static_cast<size_t>(row) * 6u;
                xor128(static_cast<uint32_t>(cs[0]), tj);
                xor128(static_cast<uint32_t>(cs[1]), tj);
                xor128(static_cast<uint32_t>(cs[2]), tj);
                xor128(static_cast<uint32_t>(cs[3]), tj);
                if (cs[5] != col_sentinel<ColIdx>()) {
                    xor128(static_cast<uint32_t>(cs[4]), tj);
                }
            } else {
                const uint32_t pr = row - pkt_count;
                const uint32_t beg = pre_off[pr];
                const uint32_t end = pre_off[pr + 1u];
                const uint32_t last = (end > beg) ? (end - 1u) : beg;
                for (uint32_t idx = beg; idx < last; ++idx) {
                    xor128(static_cast<uint32_t>(pre_cols[idx]), tj);
                }
            }
        }
        return;
    }

    for (uint32_t step = p0; step > 0u; --step) {
        const uint32_t k_idx = step - 1u;
        const __m128i tj = ld128(TT + plan->C[k_idx]);
        const uint32_t row = static_cast<uint32_t>(plan->O[k_idx]);
        const ColIdx* rcols = nullptr;
        uint32_t rlen = 0u;
        avx512_get_plan_row(*plan, row, &rcols, &rlen);
        const uint32_t non_piv = (rlen > 0u) ? (rlen - 1u) : 0u;
        for (uint32_t t = 0u; t < non_piv; ++t) {
            xor128(static_cast<uint32_t>(rcols[t]), tj);
        }
    }
}

void avx512_gfni_reverse_tag_prop_96_u16(const Wh3SparseStripPlanU16* plan, const Wh3Tag96* tag_R, Wh3Tag96* TT) noexcept {
    avx512_reverse_tag_prop_96_impl<uint16_t>(plan, tag_R, TT);
}

void avx512_gfni_reverse_tag_prop_96_u32(const Wh3SparseStripPlanU32* plan, const Wh3Tag96* tag_R, Wh3Tag96* TT) noexcept {
    avx512_reverse_tag_prop_96_impl<uint32_t>(plan, tag_R, TT);
}

// P2-OPT-10 (S6-OPT-05): Paired theta^2 Krylov forward Horner + back-substitution helpers.
WH3_AVX512_ALWAYS_INLINE __m512i avx512_gfni_krylov_horner_forward(const uint8_t* y_buf,
                                                                   uint32_t start,
                                                                   uint32_t len,
                                                                   __m512i vpoly,
                                                                   __m512i vlut2) noexcept {
    __m512i acc = _mm512_loadu_si512(y_buf + static_cast<size_t>(start + len - 1u) * 64u);
    uint32_t j = len - 1u;
    while (j >= 2u) {
        const __m512i r1 = _mm512_loadu_si512(y_buf + static_cast<size_t>(start + j - 1u) * 64u);
        const __m512i r0 = _mm512_loadu_si512(y_buf + static_cast<size_t>(start + j - 2u) * 64u);
        const __m512i rhs_pair = _mm512_xor_si512(avx512_gf64_xt_vec(r1, vpoly), r0);
        const __m512i corr = _mm512_shuffle_epi8(vlut2, _mm512_srli_epi64(acc, 62));
        acc = _mm512_ternarylogic_epi64(_mm512_slli_epi64(acc, 2), corr, rhs_pair, 0x96);
        j -= 2u;
    }
    if (j == 1u) {
        const __m512i r0 = _mm512_loadu_si512(y_buf + static_cast<size_t>(start) * 64u);
        acc = _mm512_xor_si512(avx512_gf64_xt_vec(acc, vpoly), r0);
    }
    return acc;
}

WH3_AVX512_ALWAYS_INLINE void avx512_gfni_krylov_finish_chain(uint8_t* y_buf,
                                                              uint32_t start,
                                                              uint32_t len,
                                                              uint64_t dep_mask,
                                                              __m512i u_last,
                                                              __m512i vpoly) noexcept {
    uint64_t earlier = dep_mask & ((uint64_t{1u} << start) - 1u);
    while (earlier != 0u) {
        const uint32_t i = ctz64_fast(earlier);
        earlier &= (earlier - 1u);
        uint8_t* dst = y_buf + static_cast<size_t>(i) * 64u;
        _mm512_storeu_si512(dst, _mm512_xor_si512(_mm512_loadu_si512(dst), u_last));
    }
    __m512i u_cur = u_last;
    for (uint32_t j = len - 1u; j > 0u; --j) {
        uint8_t* slot_j = y_buf + static_cast<size_t>(start + j) * 64u;
        __m512i next_u = _mm512_xor_si512(_mm512_loadu_si512(slot_j), avx512_gf64_xt_vec(u_cur, vpoly));
        if (((dep_mask >> (start + j)) & 1u) != 0u) {
            next_u = _mm512_xor_si512(next_u, u_last);
        }
        _mm512_storeu_si512(slot_j, u_cur);
        u_cur = next_u;
    }
    _mm512_storeu_si512(y_buf + static_cast<size_t>(start) * 64u, u_cur);
}

// Cold-path helper for secondary chains ci = num_chains - 1 down to 1: strictly 0 VPCLMULQDQ!
// Outlined so Chain 0 runs straight-line with zero enclosing chain loop in solve_krylov_chains.
WH3_AVX512_NOINLINE void avx512_gfni_solve_extra_chains(const Wh3PencilSchedule* sched,
                                                        const Wh3PencilGfniPanels* panels,
                                                        uint8_t* y_buf) noexcept {
    const auto reduction = []() noexcept {
        int64_t poly = 0x1B;
#if defined(__clang__)
        // Rematerialize the broadcast on each side of the multiply call.
        __asm__ volatile("" : "+r"(poly));
#endif
        return _mm512_set1_epi64(poly);
    };
    const __m512i vlut2 = _mm512_broadcast_i32x4(
        _mm_setr_epi8(0x00, 0x1B, 0x36, 0x2D, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0));
    for (uint32_t ci = sched->num_chains - 1u; ci >= 1u; --ci) {
        const Wh3KrylovChain& ch = sched->chains[ci];
        const uint64_t dep_mask = ch.desc & kMask48;
        const uint32_t start = static_cast<uint32_t>((ch.desc >> 48u) & 0x3Fu);
        const uint32_t len   = static_cast<uint32_t>((ch.desc >> 54u) & 0x3Fu);
        const __m512i acc = avx512_gfni_krylov_horner_forward(y_buf, start, len, reduction(), vlut2);
        __m512i u_last;
        if (panels != nullptr && ci <= panels->num_chain_maps) {
            u_last = avx512_gfni_gf64_mul_map_vec(acc, panels->chain_mul_gfni[ci - 1u]);
        } else {
            u_last = avx512_gfni_gf64_mul_uncached_vec(acc, ch.p_theta_inv);
        }
        avx512_gfni_krylov_finish_chain(y_buf, start, len, dep_mask, u_last, reduction());
    }
}

// OPT-01 (BUG-05) + P2-OPT-10 (S6-OPT-05) + P2A-P2-21 / S6-OPT-07:
// Unified Krylov chain solver executing <= 2 VPCLMULQDQ per 64B strip with paired theta^2 Horner!
// Chains ci = num_chains-1 .. 1 use 0-VPCLMULQDQ GFNI linear map (cached chain_mul_gfni[ci-1]
// or in-register uncached vector GFNI multiply); chain ci = 0 runs ONCE using 2-VPCLMULQDQ 0x1B reduction.
WH3_AVX512_NOINLINE void avx512_gfni_solve_krylov_chains(const Wh3PencilSchedule* sched,
                                                         const Wh3PencilGfniPanels* panels,
                                                         uint8_t* y_buf) noexcept {
    if (sched->num_chains == 0u) return;
    if (sched->num_chains > 1u) {
        avx512_gfni_solve_extra_chains(sched, panels, y_buf);
    }

    // Chain 0: straight-line, strictly 2 VPCLMULQDQ total per 64B strip (outside all loops)!
    const Wh3KrylovChain& ch = sched->chains[0];
    const uint64_t dep_mask = ch.desc & kMask48;
    const uint32_t start = static_cast<uint32_t>((ch.desc >> 48u) & 0x3Fu);
    const uint32_t len   = static_cast<uint32_t>((ch.desc >> 54u) & 0x3Fu);
    __m512i acc;
    {
        const __m512i vpoly = _mm512_set1_epi64(0x1B);
        const __m512i vlut2 = _mm512_broadcast_i32x4(
            _mm_setr_epi8(0x00, 0x1B, 0x36, 0x2D, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0));
        acc = avx512_gfni_krylov_horner_forward(y_buf, start, len, vpoly, vlut2);
    }
    const __m512i u_last = avx512_gf64_mul_vec(acc, ch.p_theta_inv);
    avx512_gfni_krylov_finish_chain(y_buf, start, len, dep_mask, u_last, _mm512_set1_epi64(0x1B));
}

WH3_AVX512_NOINLINE bool avx512_gfni_execute_pencil_64(const Wh3PencilSchedule* sched,
                                                       const uint64_t* orig_A,
                                                       const uint64_t* orig_B,
                                                       const uint8_t* rhs_h_x64,
                                                       uint8_t* out_x_f_x64,
                                                       uint8_t* scratch64) noexcept {
    if (sched->valid == 0u) return false;
    const uint32_t h = sched->h_rows;
    const uint32_t f = sched->f_cols;
    const uint32_t num_rec = sched->num_rec;
    const uint32_t m = sched->core_dim;
    const __m512i vpoly = _mm512_set1_epi64(0x1B);

    if (f == 0u) {
        __m512i acc = _mm512_setzero_si512();
        for (uint32_t r = 0u; r < h; ++r) {
            acc = _mm512_or_si512(acc, _mm512_loadu_si512(rhs_h_x64 + static_cast<size_t>(r) * 64u));
        }
        return _mm512_test_epi64_mask(acc, acc) == 0u;
    }

    uint8_t* r_cur = scratch64;
    uint8_t* y_buf = scratch64 + static_cast<size_t>(h) * 64u;
    std::memcpy(r_cur, rhs_h_x64, static_cast<size_t>(h) * 64u);
    std::memset(out_x_f_x64, 0, static_cast<size_t>(f) * 64u);

    for (uint32_t k = 0u; k < num_rec; ++k) {
        const __m512i pv = _mm512_loadu_si512(r_cur + static_cast<size_t>(sched->rec_piv_row[k]) * 64u);
        uint64_t em = sched->row_map[k];
        while (em != 0u) {
            const uint32_t r = ctz64_fast(em);
            em &= (em - 1u);
            uint8_t* dst = r_cur + static_cast<size_t>(r) * 64u;
            _mm512_storeu_si512(dst, _mm512_xor_si512(_mm512_loadu_si512(dst), pv));
        }
    }

    if (m > 0u) {
        for (uint32_t j = 0u; j < m; ++j) {
            __m512i acc = _mm512_setzero_si512();
            uint64_t lm = sched->row_map[num_rec + j];
            while (lm != 0u) {
                const uint32_t r = ctz64_fast(lm);
                lm &= (lm - 1u);
                acc = _mm512_xor_si512(acc, _mm512_loadu_si512(r_cur + static_cast<size_t>(r) * 64u));
            }
            _mm512_storeu_si512(y_buf + static_cast<size_t>(j) * 64u, acc);
        }

        avx512_gfni_solve_krylov_chains(sched, nullptr, y_buf);

        for (uint32_t j = 0u; j < m; ++j) {
            __m512i acc = _mm512_setzero_si512();
            uint64_t wm = sched->col_map[num_rec + j];
            while (wm != 0u) {
                const uint32_t c = ctz64_fast(wm);
                wm &= (wm - 1u);
                acc = _mm512_xor_si512(acc, _mm512_loadu_si512(y_buf + static_cast<size_t>(c) * 64u));
            }
            _mm512_storeu_si512(out_x_f_x64 + static_cast<size_t>(sched->core_col_map[j]) * 64u, acc);
        }
    }

    for (uint32_t k = num_rec; k > 0u; --k) {
        const uint32_t step = k - 1u;
        __m512i alpha = _mm512_loadu_si512(r_cur + static_cast<size_t>(sched->rec_piv_row[step]) * 64u);
        uint64_t am = sched->upper_A[step];
        while (am != 0u) {
            const uint32_t c = ctz64_fast(am);
            am &= (am - 1u);
            alpha = _mm512_xor_si512(alpha, _mm512_loadu_si512(out_x_f_x64 + static_cast<size_t>(c) * 64u));
        }
        uint64_t bm = sched->upper_B[step];
        if (bm != 0u) {
            __m512i bacc = _mm512_setzero_si512();
            while (bm != 0u) {
                const uint32_t c = ctz64_fast(bm);
                bm &= (bm - 1u);
                bacc = _mm512_xor_si512(bacc, _mm512_loadu_si512(out_x_f_x64 + static_cast<size_t>(c) * 64u));
            }
            alpha = _mm512_xor_si512(alpha, avx512_gf64_xt_vec(bacc, vpoly));
        }
        uint64_t vm = sched->col_map[step];
        while (vm != 0u) {
            const uint32_t c = ctz64_fast(vm);
            vm &= (vm - 1u);
            uint8_t* dst = out_x_f_x64 + static_cast<size_t>(c) * 64u;
            _mm512_storeu_si512(dst, _mm512_xor_si512(_mm512_loadu_si512(dst), alpha));
        }
    }

    if (m + num_rec == h && f == h) return true;
    __m512i err_or = _mm512_setzero_si512();
    for (uint32_t r = 0u; r < h; ++r) {
        __m512i acc = _mm512_loadu_si512(rhs_h_x64 + static_cast<size_t>(r) * 64u);
        uint64_t am = orig_A[r];
        while (am != 0u) {
            const uint32_t c = ctz64_fast(am);
            am &= (am - 1u);
            acc = _mm512_xor_si512(acc, _mm512_loadu_si512(out_x_f_x64 + static_cast<size_t>(c) * 64u));
        }
        uint64_t bm = orig_B[r];
        if (bm != 0u) {
            __m512i bacc = _mm512_setzero_si512();
            while (bm != 0u) {
                const uint32_t c = ctz64_fast(bm);
                bm &= (bm - 1u);
                bacc = _mm512_xor_si512(bacc, _mm512_loadu_si512(out_x_f_x64 + static_cast<size_t>(c) * 64u));
            }
            acc = _mm512_xor_si512(acc, avx512_gf64_xt_vec(bacc, vpoly));
        }
        err_or = _mm512_or_si512(err_or, acc);
    }
    return _mm512_test_epi64_mask(err_or, err_or) == 0u;
}

// OPT-07c: Single-pass fused orig_A + orig_B pencil verifier (-50% x_transposed loads, ~25/32 ZMMs).
// OPT-07c: Zero-spill (<= 17/32 ZMMs live at every instruction, even under GCC -fprofile-use -Os!)
// GFNI pencil verifier exploiting F2-linearity & bijectivity of avx512_gfni_priv_{fwd,inv}_regs.
WH3_AVX512_NOINLINE bool avx512_gfni_verify_pencil_fused(const uint8_t* x_transposed,
                                                         const uint64_t* orig_A_gfni,
                                                         const uint64_t* orig_B_gfni,
                                                         const uint8_t* rhs_h_x64,
                                                         uint32_t h,
                                                         uint32_t h_blk,
                                                         uint32_t f_blk) noexcept {
    auto accum_panel_row = WH3_ZMM_CAP(__m512i& r0, __m512i& r1, __m512i& r2, __m512i& r3,
                                       __m512i& r4, __m512i& r5, __m512i& r6, __m512i& r7,
                                       const uint64_t* row_mats) noexcept {
        uint32_t bj = 0u;
        for (; bj + 1u < f_blk; bj += 2u) {
            const uint64_t m0 = row_mats[bj];
            const uint64_t m1 = row_mats[bj + 1u];
            if (m0 != 0u && m1 != 0u) {
                const __m512i vm0 = _mm512_set1_epi64(static_cast<long long>(m0));
                const __m512i vm1 = _mm512_set1_epi64(static_cast<long long>(m1));
                const uint8_t* sba = x_transposed + static_cast<size_t>(bj) * 512u;
                const uint8_t* sbb = sba + 512u;
                auto pair_one = WH3_ZMM_CAP(__m512i& acc, size_t roff) noexcept {
                    acc = _mm512_ternarylogic_epi64(
                        acc,
                        _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sba + roff), vm0, 0),
                        _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sbb + roff), vm1, 0), 0x96);
                };
                pair_one(r0, 0u * 64u); pair_one(r1, 1u * 64u);
                pair_one(r2, 2u * 64u); pair_one(r3, 3u * 64u);
                pair_one(r4, 4u * 64u); pair_one(r5, 5u * 64u);
                pair_one(r6, 6u * 64u); pair_one(r7, 7u * 64u);
            } else if (m0 != 0u) {
                const __m512i vm0 = _mm512_set1_epi64(static_cast<long long>(m0));
                const uint8_t* sb = x_transposed + static_cast<size_t>(bj) * 512u;
                r0 = _mm512_xor_si512(r0, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 0u * 64u), vm0, 0));
                r1 = _mm512_xor_si512(r1, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 1u * 64u), vm0, 0));
                r2 = _mm512_xor_si512(r2, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 2u * 64u), vm0, 0));
                r3 = _mm512_xor_si512(r3, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 3u * 64u), vm0, 0));
                r4 = _mm512_xor_si512(r4, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 4u * 64u), vm0, 0));
                r5 = _mm512_xor_si512(r5, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 5u * 64u), vm0, 0));
                r6 = _mm512_xor_si512(r6, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 6u * 64u), vm0, 0));
                r7 = _mm512_xor_si512(r7, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 7u * 64u), vm0, 0));
            } else if (m1 != 0u) {
                const __m512i vm1 = _mm512_set1_epi64(static_cast<long long>(m1));
                const uint8_t* sb = x_transposed + static_cast<size_t>(bj + 1u) * 512u;
                r0 = _mm512_xor_si512(r0, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 0u * 64u), vm1, 0));
                r1 = _mm512_xor_si512(r1, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 1u * 64u), vm1, 0));
                r2 = _mm512_xor_si512(r2, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 2u * 64u), vm1, 0));
                r3 = _mm512_xor_si512(r3, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 3u * 64u), vm1, 0));
                r4 = _mm512_xor_si512(r4, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 4u * 64u), vm1, 0));
                r5 = _mm512_xor_si512(r5, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 5u * 64u), vm1, 0));
                r6 = _mm512_xor_si512(r6, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 6u * 64u), vm1, 0));
                r7 = _mm512_xor_si512(r7, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 7u * 64u), vm1, 0));
            }
        }
        if (bj < f_blk) {
            const uint64_t mat = row_mats[bj];
            if (mat != 0u) {
                const __m512i vmat = _mm512_set1_epi64(static_cast<long long>(mat));
                const uint8_t* sb = x_transposed + static_cast<size_t>(bj) * 512u;
                r0 = _mm512_xor_si512(r0, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 0u * 64u), vmat, 0));
                r1 = _mm512_xor_si512(r1, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 1u * 64u), vmat, 0));
                r2 = _mm512_xor_si512(r2, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 2u * 64u), vmat, 0));
                r3 = _mm512_xor_si512(r3, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 3u * 64u), vmat, 0));
                r4 = _mm512_xor_si512(r4, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 4u * 64u), vmat, 0));
                r5 = _mm512_xor_si512(r5, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 5u * 64u), vmat, 0));
                r6 = _mm512_xor_si512(r6, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 6u * 64u), vmat, 0));
                r7 = _mm512_xor_si512(r7, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sb + 7u * 64u), vmat, 0));
            }
        }
    };

    for (uint32_t bi = 0u; bi < h_blk; ++bi) {
        const uint64_t* rowA = orig_A_gfni + static_cast<size_t>(bi) * f_blk;
        const uint64_t* rowB = orig_B_gfni + static_cast<size_t>(bi) * f_blk;
        __m512i b0 = _mm512_setzero_si512(), b1 = b0, b2 = b0, b3 = b0;
        __m512i b4 = b0, b5 = b0, b6 = b0, b7 = b0;

        accum_panel_row(b0, b1, b2, b3, b4, b5, b6, b7, rowB);
        avx512_gfni_priv_inv_regs(b0, b1, b2, b3, b4, b5, b6, b7);

        const uint32_t base_r = bi * 8u;
        const uint32_t rem = (h > base_r) ? ((h - base_r >= 8u) ? 8u : (h - base_r)) : 0u;
        {
            const __m512i vpoly = _mm512_set1_epi64(0x1B);
            const __m512i vz = _mm512_setzero_si512();
            const uint8_t* rp = rhs_h_x64 + static_cast<size_t>(base_r) * 64u;
            b0 = (rem > 0u) ? _mm512_xor_si512(avx512_gf64_xt_vec(b0, vpoly), _mm512_loadu_si512(rp + 0u * 64u)) : vz;
            b1 = (rem > 1u) ? _mm512_xor_si512(avx512_gf64_xt_vec(b1, vpoly), _mm512_loadu_si512(rp + 1u * 64u)) : vz;
            b2 = (rem > 2u) ? _mm512_xor_si512(avx512_gf64_xt_vec(b2, vpoly), _mm512_loadu_si512(rp + 2u * 64u)) : vz;
            b3 = (rem > 3u) ? _mm512_xor_si512(avx512_gf64_xt_vec(b3, vpoly), _mm512_loadu_si512(rp + 3u * 64u)) : vz;
            b4 = (rem > 4u) ? _mm512_xor_si512(avx512_gf64_xt_vec(b4, vpoly), _mm512_loadu_si512(rp + 4u * 64u)) : vz;
            b5 = (rem > 5u) ? _mm512_xor_si512(avx512_gf64_xt_vec(b5, vpoly), _mm512_loadu_si512(rp + 5u * 64u)) : vz;
            b6 = (rem > 6u) ? _mm512_xor_si512(avx512_gf64_xt_vec(b6, vpoly), _mm512_loadu_si512(rp + 6u * 64u)) : vz;
            b7 = (rem > 7u) ? _mm512_xor_si512(avx512_gf64_xt_vec(b7, vpoly), _mm512_loadu_si512(rp + 7u * 64u)) : vz;
        }

        avx512_gfni_priv_fwd_regs(b0, b1, b2, b3, b4, b5, b6, b7);
        accum_panel_row(b0, b1, b2, b3, b4, b5, b6, b7, rowA);

        __m512i err_or;
        if (rem == 8u) {
            err_or = _mm512_or_si512(
                _mm512_or_si512(_mm512_or_si512(b0, b1), _mm512_or_si512(b2, b3)),
                _mm512_or_si512(_mm512_or_si512(b4, b5), _mm512_or_si512(b6, b7)));
        } else {
            avx512_gfni_priv_inv_regs(b0, b1, b2, b3, b4, b5, b6, b7);
            err_or = _mm512_setzero_si512();
            if (rem > 0u) err_or = _mm512_or_si512(err_or, b0);
            if (rem > 1u) err_or = _mm512_or_si512(err_or, b1);
            if (rem > 2u) err_or = _mm512_or_si512(err_or, b2);
            if (rem > 3u) err_or = _mm512_or_si512(err_or, b3);
            if (rem > 4u) err_or = _mm512_or_si512(err_or, b4);
            if (rem > 5u) err_or = _mm512_or_si512(err_or, b5);
            if (rem > 6u) err_or = _mm512_or_si512(err_or, b6);
        }
        if (_mm512_test_epi64_mask(err_or, err_or) != 0u) return false;
    }
    return true;
}

WH3_AVX512_NOINLINE bool avx512_gfni_execute_pencil_64_panels_impl(const Wh3PencilSchedule* sched,
                                                                   const Wh3PencilGfniPanels* panels,
                                                                   const uint64_t* orig_A,
                                                                   const uint64_t* orig_B,
                                                                   const uint8_t* rhs_h_x64,
                                                                   uint8_t* out_x_f_x64,
                                                                   uint8_t* scratch64,
                                                                   uint8_t* x_transposed_out,
                                                                   bool r_cur_pretransposed = false) noexcept {
    alignas(64) uint8_t x_tmp[6u * 512u];
    if (panels == nullptr || panels->valid == 0u || sched->f_cols == 0u) {
        uint8_t* x_row_dst = (out_x_f_x64 != nullptr) ? out_x_f_x64 : x_tmp;
        const bool ok = avx512_gfni_execute_pencil_64(sched, orig_A, orig_B, rhs_h_x64, x_row_dst, scratch64);
        if (ok && x_transposed_out != nullptr && sched->f_cols > 0u) {
            const uint32_t fb = (sched->f_cols + 7u) / 8u;
            avx512_gfni_priv_fwd_copy_pad(x_transposed_out, x_row_dst, sched->f_cols, fb);
        }
        return ok;
    }
    if (sched->valid == 0u) return false;
    const uint32_t h = sched->h_rows;
    const uint32_t f = sched->f_cols;
    const uint32_t num_rec = sched->num_rec;
    const uint32_t m = sched->core_dim;
    const uint32_t h_blk = panels->h_blk;
    const uint32_t m_blk = panels->m_blk;
    const uint32_t f_blk = panels->f_blk;
    const __m512i vzero = _mm512_setzero_si512();
    const __m512i vpoly = _mm512_set1_epi64(0x1B);

    uint8_t* r_cur = scratch64;
    uint8_t* y_buf = scratch64 + static_cast<size_t>(h_blk) * 512u;

    if (num_rec == 0u) {
        if (m > 0u) {
            if (!r_cur_pretransposed) {
                avx512_gfni_priv_fwd_copy_pad(r_cur, rhs_h_x64, h, h_blk);
            }
            avx512_gfni_panel_matvec_t<false, true>(y_buf, r_cur, panels->L_core_gfni, m_blk, h_blk);
            avx512_gfni_solve_krylov_chains(sched, panels, y_buf);
            avx512_gfni_priv_fwd_copy_pad(y_buf, y_buf, m, m_blk);
            uint8_t* x_t_dst = (x_transposed_out != nullptr && f_blk <= h_blk) ? x_transposed_out : x_tmp;
            avx512_gfni_panel_matvec_t<false, false>(x_t_dst, y_buf, panels->W_core_gfni, f_blk, m_blk);
            if (!(m == h && f == h) &&
                !avx512_gfni_verify_pencil_fused(
                    x_t_dst, panels->orig_A_gfni, panels->orig_B_gfni, rhs_h_x64, h, h_blk, f_blk)) {
                return false;
            }
            if (x_transposed_out != nullptr && x_t_dst != x_transposed_out) {
                std::memcpy(x_transposed_out, x_t_dst, static_cast<size_t>(f_blk) * 512u);
            }
            if (out_x_f_x64 != nullptr) {
                avx512_gfni_priv_inv_to_rows(out_x_f_x64, x_t_dst, f, f_blk);
            }
            return true;
        }
        if (out_x_f_x64 != nullptr) {
            std::memset(out_x_f_x64, 0, static_cast<size_t>(f) * 64u);
        }
        if (x_transposed_out != nullptr) {
            std::memset(x_transposed_out, 0, static_cast<size_t>(f_blk) * 512u);
        }
        __m512i err_or = vzero;
        for (uint32_t r = 0u; r < h; ++r) {
            err_or = _mm512_or_si512(err_or, _mm512_loadu_si512(rhs_h_x64 + static_cast<size_t>(r) * 64u));
        }
        return _mm512_test_epi64_mask(err_or, err_or) == 0u;
    }

    uint8_t* x_row_dst = (out_x_f_x64 != nullptr) ? out_x_f_x64 : x_tmp;
    std::memcpy(r_cur, rhs_h_x64, static_cast<size_t>(h) * 64u);
    const uint32_t h_pad = h_blk * 8u;
    for (uint32_t z = h; z < h_pad; ++z) {
        _mm512_storeu_si512(r_cur + static_cast<size_t>(z) * 64u, vzero);
    }

    for (uint32_t k = 0u; k < num_rec; ++k) {
        const __m512i pv = _mm512_loadu_si512(r_cur + static_cast<size_t>(sched->rec_piv_row[k]) * 64u);
        uint64_t em = sched->row_map[k];
        while (em != 0u) {
            const uint32_t r = ctz64_fast(em);
            em &= (em - 1u);
            uint8_t* dst = r_cur + static_cast<size_t>(r) * 64u;
            _mm512_storeu_si512(dst, _mm512_xor_si512(_mm512_loadu_si512(dst), pv));
        }
    }

    if (m > 0u) {
        avx512_gfni_priv_fwd_blocks(r_cur, h_blk);
        avx512_gfni_panel_matvec_t<false, true>(y_buf, r_cur, panels->L_core_gfni, m_blk, h_blk);
        avx512_gfni_priv_inv_blocks(r_cur, h_blk);

        avx512_gfni_solve_krylov_chains(sched, panels, y_buf);

        avx512_gfni_priv_fwd_copy_pad(y_buf, y_buf, m, m_blk);
        avx512_gfni_panel_matvec_t<false, false>(x_tmp, y_buf, panels->W_core_gfni, f_blk, m_blk);
        avx512_gfni_priv_inv_to_rows(x_row_dst, x_tmp, f, f_blk);
    } else {
        std::memset(x_row_dst, 0, static_cast<size_t>(f) * 64u);
    }

    for (uint32_t k = num_rec; k > 0u; --k) {
        const uint32_t step = k - 1u;
        __m512i alpha = _mm512_loadu_si512(r_cur + static_cast<size_t>(sched->rec_piv_row[step]) * 64u);
        uint64_t am = sched->upper_A[step];
        while (am != 0u) {
            const uint32_t c = ctz64_fast(am);
            am &= (am - 1u);
            alpha = _mm512_xor_si512(alpha, _mm512_loadu_si512(x_row_dst + static_cast<size_t>(c) * 64u));
        }
        uint64_t bm = sched->upper_B[step];
        if (bm != 0u) {
            __m512i bacc = vzero;
            while (bm != 0u) {
                const uint32_t c = ctz64_fast(bm);
                bm &= (bm - 1u);
                bacc = _mm512_xor_si512(bacc, _mm512_loadu_si512(x_row_dst + static_cast<size_t>(c) * 64u));
            }
            alpha = _mm512_xor_si512(alpha, avx512_gf64_xt_vec(bacc, vpoly));
        }
        uint64_t vm = sched->col_map[step];
        while (vm != 0u) {
            const uint32_t c = ctz64_fast(vm);
            vm &= (vm - 1u);
            uint8_t* dst = x_row_dst + static_cast<size_t>(c) * 64u;
            _mm512_storeu_si512(dst, _mm512_xor_si512(_mm512_loadu_si512(dst), alpha));
        }
    }

    if (m + num_rec == h && f == h) {
        if (x_transposed_out != nullptr) {
            avx512_gfni_priv_fwd_copy_pad(x_transposed_out, x_row_dst, f, f_blk);
        }
        return true;
    }
    uint8_t* x_t_dst = (x_transposed_out != nullptr) ? x_transposed_out : x_tmp;
    avx512_gfni_priv_fwd_copy_pad(x_t_dst, x_row_dst, f, f_blk);
    return avx512_gfni_verify_pencil_fused(
        x_t_dst, panels->orig_A_gfni, panels->orig_B_gfni, rhs_h_x64, h, h_blk, f_blk);
}

bool avx512_gfni_execute_pencil_64_panels(const Wh3PencilSchedule* sched,
                                          const Wh3PencilGfniPanels* panels,
                                          const uint64_t* orig_A,
                                          const uint64_t* orig_B,
                                          const uint8_t* rhs_h_x64,
                                          uint8_t* out_x_f_x64,
                                          uint8_t* scratch64) noexcept {
    return avx512_gfni_execute_pencil_64_panels_impl(
        sched, panels, orig_A, orig_B, rhs_h_x64, out_x_f_x64, scratch64, nullptr);
}

// ============================================================================
// 6. Whole-Strip 64B Payload Solver & Batched 5/6-Way Emitter (u16 & u32)
// ============================================================================


#include "wh3_avx512_common.hpp"
template <typename ColIdx, typename Inputs>
inline void avx512_run_sparse_pivots(const Wh3SparseStripPlanT<ColIdx>& plan,
                                     Inputs input_ptrs,
                                     size_t off,
                                     size_t strip_len,
                                     uint8_t* d_stripe,
                                     uint8_t* buckets_opt, bool in_l3_repeel = false) noexcept {
    const uint32_t p0 = plan.p0;
    const uint32_t pkt_count = plan.pkt_count;
    const bool reidx = (plan.reindexed_d_stripe != 0u);
    const __m512i vzero = _mm512_setzero_si512();

    uint8_t* b0 = buckets_opt;
    uint8_t* b1 = (buckets_opt != nullptr) ? (buckets_opt + static_cast<size_t>(plan.m) * 64u) : nullptr;
    uint8_t* b2 = (buckets_opt != nullptr) ? (buckets_opt + static_cast<size_t>(2u * plan.m) * 64u) : nullptr;
    const uint8_t* tag_coords_3 = plan.tag_coords_3;

    if (plan.has_piv4_tape() && strip_len == 64u && reidx) {
        uint8_t* WH3_RESTRICT const ds = d_stripe;
        uint8_t* WH3_RESTRICT const rb0 = b0;
        uint8_t* WH3_RESTRICT const rb1 = b1;
        uint8_t* WH3_RESTRICT const rb2 = b2;
        const uint32_t* WH3_RESTRICT const runs = plan.piv_run_lens;
        const uint32_t num_runs = plan.num_piv_runs;
        const ColIdx* WH3_RESTRICT const O = plan.O;
        const uint32_t* WH3_RESTRICT const pre_offsets = plan.pre_offsets;
        const ColIdx* WH3_RESTRICT const pre_cols = plan.pre_cols;

        auto run_fast_piv4 = WH3_ZMM_CAP(auto next4_fn) noexcept {
            if (buckets_opt != nullptr && (plan.pad_reidx & WH3_STRIP_FLAG_PREGATHERED) != 0u) {
                const uint8_t* WH3_RESTRICT tc_ptr = tag_coords_3;
                uint32_t step = 0u;
                for (uint32_t run = 0u; run < num_runs; ++run) {
                    const uint32_t end_step = step + runs[run];
                    for (; step < end_step; ++step) {
                        uint32_t c0, c1, c2, c3;
                        next4_fn(c0, c1, c2, c3);
                        const __m512i v0 = _mm512_loadu_si512(ds + static_cast<size_t>(c0) * 64u);
                        const __m512i v1 = _mm512_loadu_si512(ds + static_cast<size_t>(c1) * 64u);
                        const __m512i v2 = _mm512_loadu_si512(ds + static_cast<size_t>(c2) * 64u);
                        const __m512i v3 = _mm512_loadu_si512(ds + static_cast<size_t>(c3) * 64u);
                        const __m512i t0 = _mm512_ternarylogic_epi64(v0, v1, v2, 0x96);
                        const __m512i vin = _mm512_loadu_si512(ds + static_cast<size_t>(step) * 64u);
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
                return;
            }
            if (buckets_opt == nullptr && in_l3_repeel) {
                uint32_t step = 0u;
                for (uint32_t run = 0u; run < num_runs; ++run) {
                    const uint32_t end_step = step + runs[run];
                    for (; step < end_step; ++step) {
                        uint32_t c0, c1, c2, c3;
                        next4_fn(c0, c1, c2, c3);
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
                        ++step;
                    }
                }
                return;
            }
            if (buckets_opt != nullptr) {
                if ((plan.pad_reidx & WH3_STRIP_FLAG_WANT_UNPEEL) != 0u) [[unlikely]] {
                    avx512_run_piv4_buckets_far_pf(plan, input_ptrs, off, ds, rb0, rb1, rb2, next4_fn);
                    return;
                }
                const uint8_t* WH3_RESTRICT tc_ptr = tag_coords_3;
                uint32_t step = 0u;
                for (uint32_t run = 0u; run < num_runs; ++run) {
                    const uint32_t end_step = step + runs[run];
                    const uint32_t pf_end = (end_step > 16u) ? (end_step - 16u) : 0u;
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
                return;
            }

            uint32_t step = 0u;
            for (uint32_t run = 0u; run < num_runs; ++run) {
                const uint32_t end_step = step + runs[run];
                const uint32_t pf_end = (end_step > 17u) ? (end_step - 17u) : 0u;
                for (; step + 1u < pf_end; step += 2u) {
                    const uint8_t* pfp0 = input_ptrs[O[step + 16u]];
                    const uint8_t* pfp1 = input_ptrs[O[step + 17u]];
                    if (pfp0 != nullptr) _mm_prefetch(reinterpret_cast<const char*>(pfp0 + off), _MM_HINT_T0);
                    if (pfp1 != nullptr) _mm_prefetch(reinterpret_cast<const char*>(pfp1 + off), _MM_HINT_T0);
                    const uint8_t* sp0 = input_ptrs[O[step]];
                    const uint8_t* sp1 = input_ptrs[O[step + 1u]];
                    const __m512i vin0 = (sp0 != nullptr) ? _mm512_loadu_si512(sp0 + off) : vzero;
                    const __m512i vin1 = (sp1 != nullptr) ? _mm512_loadu_si512(sp1 + off) : vzero;
                    uint32_t c0, c1, c2, c3, c4, c5, c6, c7;
                    next4_fn(c0, c1, c2, c3);
                    next4_fn(c4, c5, c6, c7);
                    const __m512i t0 = _mm512_ternarylogic_epi64(
                        _mm512_loadu_si512(ds + static_cast<size_t>(c0) * 64u),
                        _mm512_loadu_si512(ds + static_cast<size_t>(c1) * 64u),
                        _mm512_loadu_si512(ds + static_cast<size_t>(c2) * 64u), 0x96);
                    _mm512_storeu_si512(
                        ds + static_cast<size_t>(step) * 64u,
                        _mm512_ternarylogic_epi64(
                            t0, _mm512_loadu_si512(ds + static_cast<size_t>(c3) * 64u), vin0, 0x96));
                    const __m512i t1 = _mm512_ternarylogic_epi64(
                        _mm512_loadu_si512(ds + static_cast<size_t>(c4) * 64u),
                        _mm512_loadu_si512(ds + static_cast<size_t>(c5) * 64u),
                        _mm512_loadu_si512(ds + static_cast<size_t>(c6) * 64u), 0x96);
                    _mm512_storeu_si512(
                        ds + static_cast<size_t>(step + 1u) * 64u,
                        _mm512_ternarylogic_epi64(
                            t1, _mm512_loadu_si512(ds + static_cast<size_t>(c7) * 64u), vin1, 0x96));
                }
                for (; step < end_step; ++step) {
                    const uint8_t* sp_in = input_ptrs[O[step]];
                    const __m512i vin = (sp_in != nullptr) ? _mm512_loadu_si512(sp_in + off) : vzero;
                    uint32_t c0, c1, c2, c3;
                    next4_fn(c0, c1, c2, c3);
                    const __m512i t0 = _mm512_ternarylogic_epi64(
                        _mm512_loadu_si512(ds + static_cast<size_t>(c0) * 64u),
                        _mm512_loadu_si512(ds + static_cast<size_t>(c1) * 64u),
                        _mm512_loadu_si512(ds + static_cast<size_t>(c2) * 64u), 0x96);
                    _mm512_storeu_si512(
                        ds + static_cast<size_t>(step) * 64u,
                        _mm512_ternarylogic_epi64(
                            t0, _mm512_loadu_si512(ds + static_cast<size_t>(c3) * 64u), vin, 0x96));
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
                    ++step;
                }
            }
        };

        if constexpr (sizeof(ColIdx) == 4u) {
            if (plan.piv4_lo16 != nullptr) {
                if (plan.piv4_hi4 == nullptr) {
                    const uint16_t* WH3_RESTRICT p4_lo = plan.piv4_lo16;
                    run_fast_piv4([&](uint32_t& c0, uint32_t& c1, uint32_t& c2, uint32_t& c3) noexcept {
                        c0 = p4_lo[0]; c1 = p4_lo[1]; c2 = p4_lo[2]; c3 = p4_lo[3];
                        p4_lo += 4u;
                    });
                    return;
                }
                const uint16_t* WH3_RESTRICT p4_lo = plan.piv4_lo16;
                const uint8_t*  WH3_RESTRICT p4_hi = plan.piv4_hi4;
                run_fast_piv4([&](uint32_t& c0, uint32_t& c1, uint32_t& c2, uint32_t& c3) noexcept {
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
        run_fast_piv4([&](uint32_t& c0, uint32_t& c1, uint32_t& c2, uint32_t& c3) noexcept {
            c0 = p4_raw[0]; c1 = p4_raw[1]; c2 = p4_raw[2]; c3 = p4_raw[3];
            p4_raw += 4u;
        });
        return;
    }

    // General piv4_cols path (strip_len < 64 or !reidx; required whenever piv4_cols aliases rx_supp!)
    if (plan.has_piv4_tape()) {
        Wh3Piv4Cursor<ColIdx> p4(plan);
        const uint32_t* runs = plan.piv_run_lens;
        const uint32_t num_runs = plan.num_piv_runs;
        const ColIdx* O = plan.O;
        const uint32_t* pre_offsets = plan.pre_offsets;
        const ColIdx* pre_cols = plan.pre_cols;
        uint32_t step = 0u;
        for (uint32_t run = 0u; run < num_runs; ++run) {
            const uint32_t end_step = step + runs[run];
            for (; step < end_step; ++step) {
                const uint32_t dst_slot = reidx ? step : static_cast<uint32_t>(plan.C[step]);
                const __m512i vin = load_rhs_512(input_ptrs, pkt_count, static_cast<uint32_t>(O[step]), off, strip_len);
                uint32_t c0, c1, c2, c3;
                p4.next4(c0, c1, c2, c3);
                const __m512i t0 = _mm512_ternarylogic_epi64(
                    _mm512_loadu_si512(d_stripe + static_cast<size_t>(c0) * 64u),
                    _mm512_loadu_si512(d_stripe + static_cast<size_t>(c1) * 64u),
                    _mm512_loadu_si512(d_stripe + static_cast<size_t>(c2) * 64u), 0x96);
                const __m512i acc = _mm512_ternarylogic_epi64(
                    t0, _mm512_loadu_si512(d_stripe + static_cast<size_t>(c3) * 64u), vin, 0x96);
                _mm512_storeu_si512(d_stripe + static_cast<size_t>(dst_slot) * 64u, acc);
                if (buckets_opt != nullptr) {
                    const uint8_t* tc = tag_coords_3 + static_cast<size_t>(dst_slot) * 3u;
                    uint8_t* p0_b = b0 + static_cast<size_t>(tc[0]) * 64u;
                    uint8_t* p1_b = b1 + static_cast<size_t>(tc[1]) * 64u;
                    uint8_t* p2_b = b2 + static_cast<size_t>(tc[2]) * 64u;
                    _mm512_storeu_si512(p0_b, _mm512_xor_si512(_mm512_loadu_si512(p0_b), acc));
                    _mm512_storeu_si512(p1_b, _mm512_xor_si512(_mm512_loadu_si512(p1_b), acc));
                    _mm512_storeu_si512(p2_b, _mm512_xor_si512(_mm512_loadu_si512(p2_b), acc));
                }
            }
            if (step < p0) {
                const uint32_t dst_slot = reidx ? step : static_cast<uint32_t>(plan.C[step]);
                const uint32_t pr = static_cast<uint32_t>(O[step]) - pkt_count;
                const uint32_t beg = pre_offsets[pr];
                const uint32_t end = pre_offsets[pr + 1u];
                __m512i acc = vzero;
                if (end > beg) {
                    const uint32_t last = end - 1u;
                    for (uint32_t idx = beg; idx < last; ++idx) {
                        acc = _mm512_xor_si512(
                            acc, _mm512_loadu_si512(d_stripe + static_cast<size_t>(pre_cols[idx]) * 64u));
                    }
                }
                _mm512_storeu_si512(d_stripe + static_cast<size_t>(dst_slot) * 64u, acc);
                if (buckets_opt != nullptr) {
                    const uint8_t* tc = tag_coords_3 + static_cast<size_t>(dst_slot) * 3u;
                    uint8_t* p0_b = b0 + static_cast<size_t>(tc[0]) * 64u;
                    uint8_t* p1_b = b1 + static_cast<size_t>(tc[1]) * 64u;
                    uint8_t* p2_b = b2 + static_cast<size_t>(tc[2]) * 64u;
                    _mm512_storeu_si512(p0_b, _mm512_xor_si512(_mm512_loadu_si512(p0_b), acc));
                    _mm512_storeu_si512(p1_b, _mm512_xor_si512(_mm512_loadu_si512(p1_b), acc));
                    _mm512_storeu_si512(p2_b, _mm512_xor_si512(_mm512_loadu_si512(p2_b), acc));
                }
                ++step;
            }
        }
        return;
    }

    // WH3-OPT-DEG6: Exact degree-6 packed piv5_cols fastpath (branch-free strip_len==64 && reidx, 2 parallel vpternlogq!)
    if (plan.piv5_cols != nullptr && strip_len == 64u && reidx) {
        const ColIdx* p5 = plan.piv5_cols;
        const uint32_t* runs = plan.piv_run_lens;
        const uint32_t num_runs = plan.num_piv_runs;
        const ColIdx* O = plan.O;
        const uint32_t* pre_offsets = plan.pre_offsets;
        const ColIdx* pre_cols = plan.pre_cols;

        if (buckets_opt != nullptr) {
            const uint8_t* tc_ptr = tag_coords_3;
            uint32_t step = 0u;
            for (uint32_t run = 0u; run < num_runs; ++run) {
                const uint32_t end_step = step + runs[run];
                for (; step < end_step; ++step) {
                    const uint8_t* sp = input_ptrs[O[step]];
                    const __m512i vin = (sp != nullptr) ? _mm512_loadu_si512(sp + off) : vzero;
                    const __m512i t0 = _mm512_ternarylogic_epi64(
                        _mm512_loadu_si512(d_stripe + static_cast<size_t>(p5[0]) * 64u),
                        _mm512_loadu_si512(d_stripe + static_cast<size_t>(p5[1]) * 64u),
                        _mm512_loadu_si512(d_stripe + static_cast<size_t>(p5[2]) * 64u), 0x96);
                    const __m512i t1 = _mm512_ternarylogic_epi64(
                        _mm512_loadu_si512(d_stripe + static_cast<size_t>(p5[3]) * 64u),
                        _mm512_loadu_si512(d_stripe + static_cast<size_t>(p5[4]) * 64u), vin, 0x96);
                    p5 += 5u;
                    const __m512i acc = _mm512_xor_si512(t0, t1);
                    _mm512_storeu_si512(d_stripe + static_cast<size_t>(step) * 64u, acc);
                    uint8_t* p0_b = b0 + static_cast<size_t>(tc_ptr[0]) * 64u;
                    uint8_t* p1_b = b1 + static_cast<size_t>(tc_ptr[1]) * 64u;
                    uint8_t* p2_b = b2 + static_cast<size_t>(tc_ptr[2]) * 64u;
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
                                acc, _mm512_loadu_si512(d_stripe + static_cast<size_t>(pre_cols[idx]) * 64u));
                        }
                    }
                    _mm512_storeu_si512(d_stripe + static_cast<size_t>(step) * 64u, acc);
                    uint8_t* p0_b = b0 + static_cast<size_t>(tc_ptr[0]) * 64u;
                    uint8_t* p1_b = b1 + static_cast<size_t>(tc_ptr[1]) * 64u;
                    uint8_t* p2_b = b2 + static_cast<size_t>(tc_ptr[2]) * 64u;
                    tc_ptr += 3u;
                    _mm512_storeu_si512(p0_b, _mm512_xor_si512(_mm512_loadu_si512(p0_b), acc));
                    _mm512_storeu_si512(p1_b, _mm512_xor_si512(_mm512_loadu_si512(p1_b), acc));
                    _mm512_storeu_si512(p2_b, _mm512_xor_si512(_mm512_loadu_si512(p2_b), acc));
                    ++step;
                }
            }
            return;
        }

        uint32_t step = 0u;
        for (uint32_t run = 0u; run < num_runs; ++run) {
            const uint32_t end_step = step + runs[run];
            for (; step < end_step; ++step) {
                const uint8_t* sp = input_ptrs[O[step]];
                const __m512i vin = (sp != nullptr) ? _mm512_loadu_si512(sp + off) : vzero;
                const __m512i t0 = _mm512_ternarylogic_epi64(
                    _mm512_loadu_si512(d_stripe + static_cast<size_t>(p5[0]) * 64u),
                    _mm512_loadu_si512(d_stripe + static_cast<size_t>(p5[1]) * 64u),
                    _mm512_loadu_si512(d_stripe + static_cast<size_t>(p5[2]) * 64u), 0x96);
                const __m512i t1 = _mm512_ternarylogic_epi64(
                    _mm512_loadu_si512(d_stripe + static_cast<size_t>(p5[3]) * 64u),
                    _mm512_loadu_si512(d_stripe + static_cast<size_t>(p5[4]) * 64u), vin, 0x96);
                p5 += 5u;
                _mm512_storeu_si512(d_stripe + static_cast<size_t>(step) * 64u, _mm512_xor_si512(t0, t1));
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
                            acc, _mm512_loadu_si512(d_stripe + static_cast<size_t>(pre_cols[idx]) * 64u));
                    }
                }
                _mm512_storeu_si512(d_stripe + static_cast<size_t>(step) * 64u, acc);
                ++step;
            }
        }
        return;
    }

    if (plan.piv5_cols != nullptr) {
        const ColIdx* p5 = plan.piv5_cols;
        const uint32_t* runs = plan.piv_run_lens;
        const uint32_t num_runs = plan.num_piv_runs;
        const ColIdx* O = plan.O;
        const uint32_t* pre_offsets = plan.pre_offsets;
        const ColIdx* pre_cols = plan.pre_cols;
        uint32_t step = 0u;
        for (uint32_t run = 0u; run < num_runs; ++run) {
            const uint32_t end_step = step + runs[run];
            for (; step < end_step; ++step) {
                const uint32_t dst_slot = reidx ? step : static_cast<uint32_t>(plan.C[step]);
                const __m512i vin = (strip_len == 64u)
                    ? ((input_ptrs[O[step]] != nullptr) ? _mm512_loadu_si512(input_ptrs[O[step]] + off) : vzero)
                    : load_rhs_512(input_ptrs, pkt_count, static_cast<uint32_t>(O[step]), off, strip_len);
                const __m512i t0 = _mm512_ternarylogic_epi64(
                    _mm512_loadu_si512(d_stripe + static_cast<size_t>(p5[0]) * 64u),
                    _mm512_loadu_si512(d_stripe + static_cast<size_t>(p5[1]) * 64u),
                    _mm512_loadu_si512(d_stripe + static_cast<size_t>(p5[2]) * 64u), 0x96);
                const __m512i t1 = _mm512_ternarylogic_epi64(
                    _mm512_loadu_si512(d_stripe + static_cast<size_t>(p5[3]) * 64u),
                    _mm512_loadu_si512(d_stripe + static_cast<size_t>(p5[4]) * 64u), vin, 0x96);
                const __m512i acc = _mm512_xor_si512(t0, t1);
                p5 += 5u;
                _mm512_storeu_si512(d_stripe + static_cast<size_t>(dst_slot) * 64u, acc);
                if (buckets_opt != nullptr) {
                    const uint8_t* tc = tag_coords_3 + static_cast<size_t>(dst_slot) * 3u;
                    uint8_t* p0_b = b0 + static_cast<size_t>(tc[0]) * 64u;
                    uint8_t* p1_b = b1 + static_cast<size_t>(tc[1]) * 64u;
                    uint8_t* p2_b = b2 + static_cast<size_t>(tc[2]) * 64u;
                    _mm512_storeu_si512(p0_b, _mm512_xor_si512(_mm512_loadu_si512(p0_b), acc));
                    _mm512_storeu_si512(p1_b, _mm512_xor_si512(_mm512_loadu_si512(p1_b), acc));
                    _mm512_storeu_si512(p2_b, _mm512_xor_si512(_mm512_loadu_si512(p2_b), acc));
                }
            }
            if (step < p0) {
                const uint32_t dst_slot = reidx ? step : static_cast<uint32_t>(plan.C[step]);
                const uint32_t pr = static_cast<uint32_t>(O[step]) - pkt_count;
                const uint32_t beg = pre_offsets[pr];
                const uint32_t end = pre_offsets[pr + 1u];
                __m512i acc = vzero;
                if (end > beg) {
                    const uint32_t last = end - 1u;
                    for (uint32_t idx = beg; idx < last; ++idx) {
                        acc = _mm512_xor_si512(
                            acc, _mm512_loadu_si512(d_stripe + static_cast<size_t>(pre_cols[idx]) * 64u));
                    }
                }
                _mm512_storeu_si512(d_stripe + static_cast<size_t>(dst_slot) * 64u, acc);
                if (buckets_opt != nullptr) {
                    const uint8_t* tc = tag_coords_3 + static_cast<size_t>(dst_slot) * 3u;
                    uint8_t* p0_b = b0 + static_cast<size_t>(tc[0]) * 64u;
                    uint8_t* p1_b = b1 + static_cast<size_t>(tc[1]) * 64u;
                    uint8_t* p2_b = b2 + static_cast<size_t>(tc[2]) * 64u;
                    _mm512_storeu_si512(p0_b, _mm512_xor_si512(_mm512_loadu_si512(p0_b), acc));
                    _mm512_storeu_si512(p1_b, _mm512_xor_si512(_mm512_loadu_si512(p1_b), acc));
                    _mm512_storeu_si512(p2_b, _mm512_xor_si512(_mm512_loadu_si512(p2_b), acc));
                }
                ++step;
            }
        }
        return;
    }

    // Fast deg-6 path (K <= 2,048: vpternlogq 3-way XOR + optional 5th non-pivot, 0 get_plan_row calls!)
    if (plan.max_supp_deg == 6u && strip_len == 64u && reidx) {
        const ColIdx* O = plan.O;
        const ColIdx* rx = plan.rx_supp;
        const uint32_t* pre_offsets = plan.pre_offsets;
        const ColIdx* pre_cols = plan.pre_cols;
        if (buckets_opt != nullptr) {
            const uint8_t* tc_ptr = tag_coords_3;
            for (uint32_t step = 0u; step < p0; ++step) {
                const uint32_t row = static_cast<uint32_t>(O[step]);
                __m512i acc;
                if (row < pkt_count) {
                    const uint8_t* sp = input_ptrs[row];
                    const __m512i vin = (sp != nullptr) ? _mm512_loadu_si512(sp + off) : vzero;
                    const ColIdx* cs = rx + static_cast<size_t>(row) * 6u;
                    const __m512i t0 = _mm512_ternarylogic_epi64(
                        _mm512_loadu_si512(d_stripe + static_cast<size_t>(cs[0]) * 64u),
                        _mm512_loadu_si512(d_stripe + static_cast<size_t>(cs[1]) * 64u),
                        _mm512_loadu_si512(d_stripe + static_cast<size_t>(cs[2]) * 64u), 0x96);
                    acc = _mm512_ternarylogic_epi64(
                        t0, _mm512_loadu_si512(d_stripe + static_cast<size_t>(cs[3]) * 64u), vin, 0x96);
                    if (cs[5] != col_sentinel<ColIdx>()) {
                        acc = _mm512_xor_si512(acc, _mm512_loadu_si512(d_stripe + static_cast<size_t>(cs[4]) * 64u));
                    }
                } else {
                    const uint32_t pr = row - pkt_count;
                    const uint32_t beg = pre_offsets[pr], end = pre_offsets[pr + 1u];
                    acc = vzero;
                    if (end > beg) {
                        const uint32_t last = end - 1u;
                        for (uint32_t idx = beg; idx < last; ++idx) {
                            acc = _mm512_xor_si512(acc, _mm512_loadu_si512(d_stripe + static_cast<size_t>(pre_cols[idx]) * 64u));
                        }
                    }
                }
                _mm512_storeu_si512(d_stripe + static_cast<size_t>(step) * 64u, acc);
                uint8_t* p0_b = b0 + static_cast<size_t>(tc_ptr[0]) * 64u;
                uint8_t* p1_b = b1 + static_cast<size_t>(tc_ptr[1]) * 64u;
                uint8_t* p2_b = b2 + static_cast<size_t>(tc_ptr[2]) * 64u;
                tc_ptr += 3u;
                _mm512_storeu_si512(p0_b, _mm512_xor_si512(_mm512_loadu_si512(p0_b), acc));
                _mm512_storeu_si512(p1_b, _mm512_xor_si512(_mm512_loadu_si512(p1_b), acc));
                _mm512_storeu_si512(p2_b, _mm512_xor_si512(_mm512_loadu_si512(p2_b), acc));
            }
        } else {
            for (uint32_t step = 0u; step < p0; ++step) {
                const uint32_t row = static_cast<uint32_t>(O[step]);
                __m512i acc;
                if (row < pkt_count) {
                    const uint8_t* sp = input_ptrs[row];
                    const __m512i vin = (sp != nullptr) ? _mm512_loadu_si512(sp + off) : vzero;
                    const ColIdx* cs = rx + static_cast<size_t>(row) * 6u;
                    const __m512i t0 = _mm512_ternarylogic_epi64(
                        _mm512_loadu_si512(d_stripe + static_cast<size_t>(cs[0]) * 64u),
                        _mm512_loadu_si512(d_stripe + static_cast<size_t>(cs[1]) * 64u),
                        _mm512_loadu_si512(d_stripe + static_cast<size_t>(cs[2]) * 64u), 0x96);
                    acc = _mm512_ternarylogic_epi64(
                        t0, _mm512_loadu_si512(d_stripe + static_cast<size_t>(cs[3]) * 64u), vin, 0x96);
                    if (cs[5] != col_sentinel<ColIdx>()) {
                        acc = _mm512_xor_si512(acc, _mm512_loadu_si512(d_stripe + static_cast<size_t>(cs[4]) * 64u));
                    }
                } else {
                    const uint32_t pr = row - pkt_count;
                    const uint32_t beg = pre_offsets[pr], end = pre_offsets[pr + 1u];
                    acc = vzero;
                    if (end > beg) {
                        const uint32_t last = end - 1u;
                        for (uint32_t idx = beg; idx < last; ++idx) {
                            acc = _mm512_xor_si512(acc, _mm512_loadu_si512(d_stripe + static_cast<size_t>(pre_cols[idx]) * 64u));
                        }
                    }
                }
                _mm512_storeu_si512(d_stripe + static_cast<size_t>(step) * 64u, acc);
            }
        }
        return;
    }

    // General path (piv4_cols == nullptr: deg 6 partial/non-reidx or variable rx_offsets)
    for (uint32_t step = 0u; step < p0; ++step) {
        const uint32_t dst_slot = reidx ? step : static_cast<uint32_t>(plan.C[step]);
        const uint32_t row = static_cast<uint32_t>(plan.O[step]);
        __m512i acc = load_rhs_512(input_ptrs, pkt_count, row, off, strip_len);
        const ColIdx* rcols = nullptr;
        uint32_t rlen = 0u;
        avx512_get_plan_row(plan, row, &rcols, &rlen);
        const uint32_t non_piv = (rlen > 0u) ? (rlen - 1u) : 0u;
        for (uint32_t t = 0u; t < non_piv; ++t) {
            acc = _mm512_xor_si512(acc, _mm512_loadu_si512(d_stripe + static_cast<size_t>(rcols[t]) * 64u));
        }
        _mm512_storeu_si512(d_stripe + static_cast<size_t>(dst_slot) * 64u, acc);
        if (buckets_opt != nullptr) {
            const uint8_t* tc = tag_coords_3 + static_cast<size_t>(dst_slot) * 3u;
            uint8_t* p0_b = b0 + static_cast<size_t>(tc[0]) * 64u;
            uint8_t* p1_b = b1 + static_cast<size_t>(tc[1]) * 64u;
            uint8_t* p2_b = b2 + static_cast<size_t>(tc[2]) * 64u;
            _mm512_storeu_si512(p0_b, _mm512_xor_si512(_mm512_loadu_si512(p0_b), acc));
            _mm512_storeu_si512(p1_b, _mm512_xor_si512(_mm512_loadu_si512(p1_b), acc));
            _mm512_storeu_si512(p2_b, _mm512_xor_si512(_mm512_loadu_si512(p2_b), acc));
        }
    }
}

template <typename ColIdx, typename Inputs, bool GroupFour = false>
bool avx512_gfni_solve_strip_64_impl(const Wh3SparseStripPlanT<ColIdx>* plan,
                                     Inputs input_ptrs,
                                     size_t off,
                                     size_t strip_len,
                                     uint8_t* d_stripe,
                                     uint8_t* w_buf,
                                     uint8_t* shared_stage,
                                     uint8_t* ab_buf) noexcept {
    if (strip_len > 64u || (strip_len & 7u) != 0u) {
        return false;
    }
    const uint32_t p0 = plan->p0;
    const uint32_t u  = plan->u;
    const uint32_t q  = plan->q;
    const uint32_t h  = plan->h;
    const uint32_t h2_blk = plan->h2_blk;
    const bool reidx = (plan->reindexed_d_stripe != 0u);
    const __m512i vzero = _mm512_setzero_si512();
    const __m512i vpoly = _mm512_set1_epi64(0x1B);

    // P2-OPT-03: Write transposed W directly into d_stripe + 64 * p0 whenever safe.
    uint8_t* const d_piv_base = d_stripe + static_cast<size_t>(p0) * 64u;
    const bool direct_w = reidx && (w_buf == d_piv_base || (plan->rank_r & 7u) == 0u);
    uint8_t* const w_dst = direct_w ? d_piv_base : w_buf;
    const bool w_overlaps_x = direct_w && ((plan->rank_r & 7u) != 0u);

    const bool use_composed_rhs =
        (plan->composed_Z_panels != nullptr && plan->q_chk == 0u &&
         (plan->r_blk == 0u || plan->composed_W_panels != nullptr));

    if (use_composed_rhs) {
        // OPT-02: Precomputed small-K composed encoder RHS (W, Z) directly from source packets!
        const uint32_t k_blk = (plan->pkt_count + 7u) / 8u;
        for (uint32_t bk = 0u; bk < k_blk; ++bk) {
            const uint32_t base_r = bk * 8u;
            __m512i r0 = load_rhs_512(input_ptrs, plan->pkt_count, base_r + 0u, off, strip_len);
            __m512i r1 = load_rhs_512(input_ptrs, plan->pkt_count, base_r + 1u, off, strip_len);
            __m512i r2 = load_rhs_512(input_ptrs, plan->pkt_count, base_r + 2u, off, strip_len);
            __m512i r3 = load_rhs_512(input_ptrs, plan->pkt_count, base_r + 3u, off, strip_len);
            __m512i r4 = load_rhs_512(input_ptrs, plan->pkt_count, base_r + 4u, off, strip_len);
            __m512i r5 = load_rhs_512(input_ptrs, plan->pkt_count, base_r + 5u, off, strip_len);
            __m512i r6 = load_rhs_512(input_ptrs, plan->pkt_count, base_r + 6u, off, strip_len);
            __m512i r7 = load_rhs_512(input_ptrs, plan->pkt_count, base_r + 7u, off, strip_len);
            avx512_gfni_priv_fwd_regs(r0, r1, r2, r3, r4, r5, r6, r7);
            uint8_t* dp = shared_stage + static_cast<size_t>(bk) * 512u;
            _mm512_storeu_si512(dp + 0u * 64u, r0); _mm512_storeu_si512(dp + 1u * 64u, r1);
            _mm512_storeu_si512(dp + 2u * 64u, r2); _mm512_storeu_si512(dp + 3u * 64u, r3);
            _mm512_storeu_si512(dp + 4u * 64u, r4); _mm512_storeu_si512(dp + 5u * 64u, r5);
            _mm512_storeu_si512(dp + 6u * 64u, r6); _mm512_storeu_si512(dp + 7u * 64u, r7);
        }
        if (plan->r_blk > 0u) {
            avx512_gfni_panel_matvec_t<false, false>(w_dst, shared_stage, plan->composed_W_panels, plan->r_blk, k_blk);
        }
        avx512_gfni_panel_matvec_t<false, true>(ab_buf, shared_stage, plan->composed_Z_panels, h2_blk, k_blk);
    } else {
        if constexpr (!GroupFour) {
            if (reidx) {
                for (uint32_t i = p0; i < plan->n; ++i) {
                    _mm512_storeu_si512(d_stripe + static_cast<size_t>(i) * 64u, vzero);
                }
            } else {
                for (uint32_t i = 0u; i < u; ++i) {
                    _mm512_storeu_si512(d_stripe + static_cast<size_t>(plan->C[p0 + i]) * 64u, vzero);
                }
            }

            // Unconditional fused 3-bucket scatter across ALL chk_blk and strip_len (0 extra full-graph scans!)
            const size_t m3_padded = static_cast<size_t>(plan->m3_blk) * 8u;
            for (size_t i = 0u; i < m3_padded; ++i) {
                _mm512_storeu_si512(shared_stage + i * 64u, vzero);
            }
            avx512_run_sparse_pivots(*plan, input_ptrs, off, strip_len, d_stripe, shared_stage);
        }
        avx512_gfni_priv_fwd_blocks(shared_stage, plan->m3_blk);
        if (plan->r_blk > 0u) {
            avx512_gfni_panel_matvec_t<false, false>(ab_buf, shared_stage, plan->R_panels, h2_blk, plan->m3_blk);
        } else {
            avx512_gfni_panel_matvec_t<false, true>(ab_buf, shared_stage, plan->R_panels, h2_blk, plan->m3_blk);
        }

        // 2. Gather residual RHS e[0..q-1] -> bit-transpose -> check Q_bot in-register -> w = Q_top * e
        if (q > 0u) {
            const ColIdx* r5 = plan->res5_cols;
            const ColIdx* r6 = plan->res6_cols;
            for (uint32_t m_idx = 0u; m_idx < q; ++m_idx) {
                const uint32_t row = static_cast<uint32_t>(plan->O[p0 + m_idx]);
                __m512i acc = load_rhs_512(input_ptrs, plan->pkt_count, row, off, strip_len);
                if (r5 != nullptr && row < plan->pkt_count) {
                    const __m512i v0 = _mm512_loadu_si512(d_stripe + static_cast<size_t>(r5[0]) * 64u);
                    const __m512i v1 = _mm512_loadu_si512(d_stripe + static_cast<size_t>(r5[1]) * 64u);
                    const __m512i v2 = _mm512_loadu_si512(d_stripe + static_cast<size_t>(r5[2]) * 64u);
                    const __m512i v3 = _mm512_loadu_si512(d_stripe + static_cast<size_t>(r5[3]) * 64u);
                    const __m512i v4 = _mm512_loadu_si512(d_stripe + static_cast<size_t>(r5[4]) * 64u);
                    r5 += 5u;
                    const __m512i t0 = _mm512_ternarylogic_epi64(v0, v1, v2, 0x96);
                    const __m512i t1 = _mm512_ternarylogic_epi64(v3, v4, acc, 0x96);
                    acc = _mm512_xor_si512(t0, t1);
                } else if (r6 != nullptr && row < plan->pkt_count) {
                    const __m512i t0 = _mm512_ternarylogic_epi64(
                        _mm512_loadu_si512(d_stripe + static_cast<size_t>(r6[0]) * 64u),
                        _mm512_loadu_si512(d_stripe + static_cast<size_t>(r6[1]) * 64u),
                        _mm512_loadu_si512(d_stripe + static_cast<size_t>(r6[2]) * 64u), 0x96);
                    const __m512i t1 = _mm512_ternarylogic_epi64(
                        _mm512_loadu_si512(d_stripe + static_cast<size_t>(r6[3]) * 64u),
                        _mm512_loadu_si512(d_stripe + static_cast<size_t>(r6[4]) * 64u),
                        _mm512_loadu_si512(d_stripe + static_cast<size_t>(r6[5]) * 64u), 0x96);
                    r6 += 6u;
                    acc = _mm512_ternarylogic_epi64(t0, t1, acc, 0x96);
                } else if (plan->max_supp_deg == 6u && row < plan->pkt_count) {
                    const ColIdx* cs = plan->rx_supp + static_cast<size_t>(row) * 6u;
                    const __m512i t0 = _mm512_ternarylogic_epi64(
                        _mm512_loadu_si512(d_stripe + static_cast<size_t>(cs[0]) * 64u),
                        _mm512_loadu_si512(d_stripe + static_cast<size_t>(cs[1]) * 64u),
                        _mm512_loadu_si512(d_stripe + static_cast<size_t>(cs[2]) * 64u), 0x96);
                    const __m512i t1 = _mm512_ternarylogic_epi64(
                        _mm512_loadu_si512(d_stripe + static_cast<size_t>(cs[3]) * 64u),
                        _mm512_loadu_si512(d_stripe + static_cast<size_t>(cs[4]) * 64u), acc, 0x96);
                    acc = _mm512_xor_si512(t0, t1);
                    if (cs[5] != col_sentinel<ColIdx>()) {
                        acc = _mm512_xor_si512(acc, _mm512_loadu_si512(d_stripe + static_cast<size_t>(cs[5]) * 64u));
                    }
                } else {
                    const ColIdx* rcols = nullptr;
                    uint32_t rlen = 0u;
                    avx512_get_plan_row(*plan, row, &rcols, &rlen);
                    for (uint32_t t = 0u; t < rlen; ++t) {
                        acc = _mm512_xor_si512(acc, _mm512_loadu_si512(d_stripe + static_cast<size_t>(rcols[t]) * 64u));
                    }
                }
                _mm512_storeu_si512(shared_stage + static_cast<size_t>(m_idx) * 64u, acc);
            }
            avx512_gfni_priv_fwd_copy_pad(shared_stage, shared_stage, q, plan->q_blk);
            if (plan->q_chk > 0u) {
                if (!avx512_gfni_panel_check_zero(shared_stage, plan->Q_bot_panels, plan->chk_blk, plan->q_blk)) {
                    return false;
                }
            }
            const bool do_unpeel_q =
                (plan->group_four == 0u) && reidx && strip_len == 64u &&
                plan->checks_only == 0u && plan->out_proj == nullptr && plan->u > 0u &&
                ((plan->pad_reidx & WH3_STRIP_FLAG_UNPEEL_MASK) != 0u) &&
                plan->has_piv4_tape();
            if (do_unpeel_q) {
                avx512_unpeel_inplace_backward(*plan, d_stripe);
            }
            if (plan->r_blk > 0u) {
                avx512_gfni_panel_matvec_t<false, false>(w_dst, shared_stage, plan->Q_top_panels, plan->r_blk, plan->q_blk);
            }
        } else if ((plan->group_four == 0u) && reidx && strip_len == 64u &&
                   plan->checks_only == 0u && plan->out_proj == nullptr && plan->u > 0u &&
                   ((plan->pad_reidx & WH3_STRIP_FLAG_UNPEEL_MASK) != 0u) &&
                   plan->has_piv4_tape()) {
            avx512_unpeel_inplace_backward(*plan, d_stripe);
        }

        // 3. Accumulate U_p*w with fused output transpose -> (rhs_A, rhs_B) -> rhs_h = rhs_A ^ xt(rhs_B)
        if (plan->r_blk > 0u) {
            avx512_gfni_panel_matvec_t<true, true>(ab_buf, w_dst, plan->U_p_panels, h2_blk, plan->r_blk);
        }
    }

    uint8_t* rh_buf = ab_buf;
    uint8_t* if_buf = ab_buf + static_cast<size_t>(h) * 64u;
    const bool fuse_rhs_transpose =
        (plan->pencil_panels != nullptr && plan->pencil_panels->valid != 0u &&
         plan->pencil != nullptr && plan->pencil->valid != 0u &&
         plan->pencil->num_rec == 0u && plan->pencil->core_dim == h &&
         plan->pencil->f_cols == h && h > 0u && (h & 7u) == 0u);
    if (fuse_rhs_transpose) {
        const uint32_t hb = h >> 3u;
        for (uint32_t bh = 0u; bh < hb; ++bh) {
            const size_t bo = static_cast<size_t>(bh) * 512u;
            __m512i r0 = _mm512_xor_si512(_mm512_loadu_si512(rh_buf + bo + 0u * 64u), avx512_gf64_xt_vec(_mm512_loadu_si512(if_buf + bo + 0u * 64u), vpoly));
            __m512i r1 = _mm512_xor_si512(_mm512_loadu_si512(rh_buf + bo + 1u * 64u), avx512_gf64_xt_vec(_mm512_loadu_si512(if_buf + bo + 1u * 64u), vpoly));
            __m512i r2 = _mm512_xor_si512(_mm512_loadu_si512(rh_buf + bo + 2u * 64u), avx512_gf64_xt_vec(_mm512_loadu_si512(if_buf + bo + 2u * 64u), vpoly));
            __m512i r3 = _mm512_xor_si512(_mm512_loadu_si512(rh_buf + bo + 3u * 64u), avx512_gf64_xt_vec(_mm512_loadu_si512(if_buf + bo + 3u * 64u), vpoly));
            __m512i r4 = _mm512_xor_si512(_mm512_loadu_si512(rh_buf + bo + 4u * 64u), avx512_gf64_xt_vec(_mm512_loadu_si512(if_buf + bo + 4u * 64u), vpoly));
            __m512i r5 = _mm512_xor_si512(_mm512_loadu_si512(rh_buf + bo + 5u * 64u), avx512_gf64_xt_vec(_mm512_loadu_si512(if_buf + bo + 5u * 64u), vpoly));
            __m512i r6 = _mm512_xor_si512(_mm512_loadu_si512(rh_buf + bo + 6u * 64u), avx512_gf64_xt_vec(_mm512_loadu_si512(if_buf + bo + 6u * 64u), vpoly));
            __m512i r7 = _mm512_xor_si512(_mm512_loadu_si512(rh_buf + bo + 7u * 64u), avx512_gf64_xt_vec(_mm512_loadu_si512(if_buf + bo + 7u * 64u), vpoly));
            avx512_gfni_priv_fwd_regs(r0, r1, r2, r3, r4, r5, r6, r7);
            uint8_t* dp = shared_stage + bo;
            _mm512_storeu_si512(dp + 0u * 64u, r0); _mm512_storeu_si512(dp + 1u * 64u, r1);
            _mm512_storeu_si512(dp + 2u * 64u, r2); _mm512_storeu_si512(dp + 3u * 64u, r3);
            _mm512_storeu_si512(dp + 4u * 64u, r4); _mm512_storeu_si512(dp + 5u * 64u, r5);
            _mm512_storeu_si512(dp + 6u * 64u, r6); _mm512_storeu_si512(dp + 7u * 64u, r7);
        }
    } else {
        for (uint32_t r = 0u; r < h; ++r) {
            const __m512i ra = _mm512_loadu_si512(rh_buf + static_cast<size_t>(r) * 64u);
            const __m512i rb = _mm512_loadu_si512(if_buf + static_cast<size_t>(r) * 64u);
            _mm512_storeu_si512(rh_buf + static_cast<size_t>(r) * 64u,
                               _mm512_xor_si512(ra, avx512_gf64_xt_vec(rb, vpoly)));
        }
    }

    // 4. Solve h x f binary pencil via Krylov + GFNI panels (deferring x untranspose past Y_panels when w_overlaps_x!)
    uint8_t* x_t_keep  = ((plan->rank_r > 0u || plan->out_proj != nullptr) && plan->free_f > 0u) ? shared_stage : nullptr;
    const bool defer_x = (plan->out_proj != nullptr || (reidx && w_overlaps_x)) && (x_t_keep != nullptr) &&
                         (plan->pencil_panels != nullptr) && (plan->pencil_panels->valid != 0u) &&
                         (plan->pencil->num_rec == 0u) && (plan->pencil->core_dim > 0u);
    uint8_t* x_out_buf = defer_x
        ? nullptr
        : ((plan->out_proj == nullptr && reidx && !w_overlaps_x) ? (d_stripe + static_cast<size_t>(p0 + plan->rank_r) * 64u) : if_buf);
    if (!avx512_gfni_execute_pencil_64_panels_impl(plan->pencil, plan->pencil_panels,
                                                   plan->orig_A, plan->orig_B, rh_buf, x_out_buf,
                                                   shared_stage, x_t_keep, fuse_rhs_transpose)) {
        return false;
    }
    if (plan->checks_only != 0u) [[unlikely]] return true;
    if (const Wh3OutputProjPlan* proj = plan->out_proj; proj != nullptr) {
        if (!proj->folded && plan->rank_r > 0u && plan->free_f > 0u) {
            avx512_gfni_panel_matvec_t<true, false>(w_dst, x_t_keep, plan->Y_panels, plan->r_blk, plan->f_blk);
        }
        if (plan->r_blk > 0u) {
            if (plan->f_blk > 0u) {
                avx512_gfni_panel_matvec_t<false, false>(ab_buf, w_dst, proj->M_p_panels, proj->m_blk, plan->r_blk);
                avx512_gfni_panel_matvec_t<true, true>(ab_buf, x_t_keep, proj->M_f_panels, proj->m_blk, plan->f_blk);
            } else {
                avx512_gfni_panel_matvec_t<false, true>(ab_buf, w_dst, proj->M_p_panels, proj->m_blk, plan->r_blk);
            }
        } else if (plan->f_blk > 0u) {
            avx512_gfni_panel_matvec_t<false, true>(ab_buf, x_t_keep, proj->M_f_panels, proj->m_blk, plan->f_blk);
        } else {
            std::memset(ab_buf, 0, static_cast<size_t>(proj->m_rows) * 64u);
        }
        std::memcpy(d_piv_base, ab_buf, static_cast<size_t>(proj->m_rows) * 64u);
        _mm512_storeu_si512(d_piv_base + static_cast<size_t>(proj->m_rows) * 64u, _mm512_setzero_si512());
        return true;
    }

    // 5. Pivot inactive back-sub: d_piv = w ^ Y * d_free (fused exact-rank store directly into d_piv_base!)
    if (plan->rank_r > 0u) {
        if (reidx && !direct_w) {
            if (plan->free_f > 0u) {
                avx512_gfni_pivot_backsub_to_dst(
                    d_piv_base, w_buf, x_t_keep, plan->Y_panels, plan->rank_r, plan->r_blk, plan->f_blk);
            } else {
                avx512_gfni_priv_inv_to_rows(d_piv_base, w_buf, plan->rank_r, plan->r_blk);
            }
        } else if (plan->free_f > 0u) {
            avx512_gfni_panel_matvec_t<true, true>(w_dst, x_t_keep, plan->Y_panels, plan->r_blk, plan->f_blk);
        } else {
            avx512_gfni_priv_inv_blocks(w_dst, plan->r_blk);
        }
    }

    // 6. Scatter inactive cols into d_stripe & replay forward sparse pivots (0 w_overlaps_x memcpy!)
    if (reidx) {
        if (defer_x) {
            avx512_gfni_priv_inv_to_rows(
                d_stripe + static_cast<size_t>(p0 + plan->rank_r) * 64u,
                x_t_keep, plan->free_f, plan->f_blk);
        } else if (w_overlaps_x && plan->free_f > 0u) {
            std::memcpy(d_stripe + static_cast<size_t>(p0 + plan->rank_r) * 64u,
                        if_buf, static_cast<size_t>(plan->free_f) * 64u);
        }
    } else {
        for (uint32_t i = 0u; i < plan->rank_r; ++i) {
            _mm512_storeu_si512(d_stripe + static_cast<size_t>(plan->C[p0 + plan->piv_cols[i]]) * 64u,
                               _mm512_loadu_si512(w_dst + static_cast<size_t>(i) * 64u));
        }
        for (uint32_t c = 0u; c < plan->free_f; ++c) {
            _mm512_storeu_si512(d_stripe + static_cast<size_t>(plan->C[p0 + plan->free_cols[c]]) * 64u,
                               _mm512_loadu_si512(if_buf + static_cast<size_t>(c) * 64u));
        }
    }
    if constexpr (!GroupFour) {
        if (!use_composed_rhs && reidx && plan->u == 0u && (plan->has_piv4_tape() || plan->piv5_cols != nullptr)) {
            return true;
        }
        if (!use_composed_rhs && reidx && strip_len == 64u && plan->out_proj == nullptr && plan->u > 0u &&
            ((plan->pad_reidx & WH3_STRIP_FLAG_UNPEEL_MASK) != 0u) &&
            plan->has_piv4_tape()) {
            avx512_run_sparse_pivots(*plan, input_ptrs, off, strip_len, d_stripe, nullptr, true);
            return true;
        }
        avx512_run_sparse_pivots(*plan, input_ptrs, off, strip_len, d_stripe, nullptr);
    }
    return true;
}

#define WH3_PIVOT_ZMM
#define WH3_SOLVE_FOUR_NOINLINE
#include "wh3_pivot_four.hpp"
#undef WH3_SOLVE_FOUR_NOINLINE
#undef WH3_PIVOT_ZMM

template <typename ColIdx, typename Inputs, bool GroupFour = false>
#if defined(_MSC_VER)
__declspec(noinline)
#else
__attribute__((noinline))
#endif
bool avx512_gfni_solve_strip_64_schur_y_impl(const Wh3SparseStripPlanT<ColIdx>* plan,
                                     Inputs input_ptrs,
                                     size_t off,
                                     size_t strip_len,
                                     uint8_t* d_stripe,
                                     uint8_t* w_buf,
                                     uint8_t* shared_stage,
                                     uint8_t* ab_buf) noexcept {
    if (strip_len > 64u || (strip_len & 7u) != 0u) {
        return false;
    }
    const uint32_t p0 = plan->p0;
    const uint32_t u  = plan->u;
    const uint32_t q  = plan->q;
    const uint32_t h  = plan->h;
    const uint32_t h2_blk = plan->h2_blk;
    const bool reidx = (plan->reindexed_d_stripe != 0u);
    const __m512i vzero = _mm512_setzero_si512();
    const __m512i vpoly = _mm512_set1_epi64(0x1B);

    const bool schur_y = !GroupFour && reidx && (strip_len == 64u) &&
                         (plan->group_four == 0u) && (plan->checks_only == 0u) &&
                         (plan->out_proj == nullptr) &&
                         ((plan->pad_reidx & WH3_STRIP_FLAG_SCHUR_Y) != 0u);
    uint8_t* const y_stripe = schur_y ? w_buf : nullptr;
    // P2-OPT-03: Write transposed W directly into d_stripe + 64 * p0 whenever safe.
    uint8_t* const d_piv_base = d_stripe + static_cast<size_t>(p0) * 64u;
    const bool direct_w = reidx && (schur_y || w_buf == d_piv_base || (plan->rank_r & 7u) == 0u);
    uint8_t* const w_dst = direct_w ? d_piv_base : w_buf;
    const bool w_overlaps_x = direct_w && ((plan->rank_r & 7u) != 0u);

    const bool use_composed_rhs =
        (plan->composed_Z_panels != nullptr && plan->q_chk == 0u &&
         (plan->r_blk == 0u || plan->composed_W_panels != nullptr));

    if (use_composed_rhs) {
        // OPT-02: Precomputed small-K composed encoder RHS (W, Z) directly from source packets!
        const uint32_t k_blk = (plan->pkt_count + 7u) / 8u;
        for (uint32_t bk = 0u; bk < k_blk; ++bk) {
            const uint32_t base_r = bk * 8u;
            __m512i r0 = load_rhs_512(input_ptrs, plan->pkt_count, base_r + 0u, off, strip_len);
            __m512i r1 = load_rhs_512(input_ptrs, plan->pkt_count, base_r + 1u, off, strip_len);
            __m512i r2 = load_rhs_512(input_ptrs, plan->pkt_count, base_r + 2u, off, strip_len);
            __m512i r3 = load_rhs_512(input_ptrs, plan->pkt_count, base_r + 3u, off, strip_len);
            __m512i r4 = load_rhs_512(input_ptrs, plan->pkt_count, base_r + 4u, off, strip_len);
            __m512i r5 = load_rhs_512(input_ptrs, plan->pkt_count, base_r + 5u, off, strip_len);
            __m512i r6 = load_rhs_512(input_ptrs, plan->pkt_count, base_r + 6u, off, strip_len);
            __m512i r7 = load_rhs_512(input_ptrs, plan->pkt_count, base_r + 7u, off, strip_len);
            avx512_gfni_priv_fwd_regs(r0, r1, r2, r3, r4, r5, r6, r7);
            uint8_t* dp = shared_stage + static_cast<size_t>(bk) * 512u;
            _mm512_storeu_si512(dp + 0u * 64u, r0); _mm512_storeu_si512(dp + 1u * 64u, r1);
            _mm512_storeu_si512(dp + 2u * 64u, r2); _mm512_storeu_si512(dp + 3u * 64u, r3);
            _mm512_storeu_si512(dp + 4u * 64u, r4); _mm512_storeu_si512(dp + 5u * 64u, r5);
            _mm512_storeu_si512(dp + 6u * 64u, r6); _mm512_storeu_si512(dp + 7u * 64u, r7);
        }
        if (plan->r_blk > 0u) {
            avx512_gfni_panel_matvec_t<false, false>(w_dst, shared_stage, plan->composed_W_panels, plan->r_blk, k_blk);
        }
        avx512_gfni_panel_matvec_t<false, true>(ab_buf, shared_stage, plan->composed_Z_panels, h2_blk, k_blk);
    } else {
        if constexpr (!GroupFour) {
            const size_t m3_padded = static_cast<size_t>(plan->m3_blk) * 8u;
            for (size_t i = 0u; i < m3_padded; ++i) {
                _mm512_storeu_si512(shared_stage + i * 64u, vzero);
            }
            if (schur_y) {
                for (uint32_t i = p0; i < plan->n; ++i) {
                    _mm512_storeu_si512(y_stripe + static_cast<size_t>(i) * 64u, vzero);
                }
                if (plan->rank_r + plan->free_f < u) [[unlikely]] {
                    for (uint32_t i = p0; i < plan->n; ++i) {
                        _mm512_storeu_si512(d_stripe + static_cast<size_t>(i) * 64u, vzero);
                    }
                }
                avx512_schur_pass1_pregathered(*plan, d_stripe, y_stripe, shared_stage);
            } else {
                if (reidx) {
                    for (uint32_t i = p0; i < plan->n; ++i) {
                        _mm512_storeu_si512(d_stripe + static_cast<size_t>(i) * 64u, vzero);
                    }
                } else {
                    for (uint32_t i = 0u; i < u; ++i) {
                        _mm512_storeu_si512(d_stripe + static_cast<size_t>(plan->C[p0 + i]) * 64u, vzero);
                    }
                }
                avx512_run_sparse_pivots(*plan, input_ptrs, off, strip_len, d_stripe, shared_stage);
            }
        }
        avx512_gfni_priv_fwd_blocks(shared_stage, plan->m3_blk);
        if (plan->r_blk > 0u) {
            avx512_gfni_panel_matvec_t<false, false>(ab_buf, shared_stage, plan->R_panels, h2_blk, plan->m3_blk);
        } else {
            avx512_gfni_panel_matvec_t<false, true>(ab_buf, shared_stage, plan->R_panels, h2_blk, plan->m3_blk);
        }

        // 2. Gather residual RHS e[0..q-1] -> bit-transpose -> check Q_bot in-register -> w = Q_top * e
        const uint8_t* const p1_stripe = schur_y ? y_stripe : d_stripe;
        if (q > 0u) {
            const ColIdx* r5 = plan->res5_cols;
            const ColIdx* r6 = plan->res6_cols;
            for (uint32_t m_idx = 0u; m_idx < q; ++m_idx) {
                const uint32_t row = static_cast<uint32_t>(plan->O[p0 + m_idx]);
                __m512i acc = load_rhs_512(input_ptrs, plan->pkt_count, row, off, strip_len);
                if (r5 != nullptr && row < plan->pkt_count) {
                    const __m512i v0 = _mm512_loadu_si512(p1_stripe + static_cast<size_t>(r5[0]) * 64u);
                    const __m512i v1 = _mm512_loadu_si512(p1_stripe + static_cast<size_t>(r5[1]) * 64u);
                    const __m512i v2 = _mm512_loadu_si512(p1_stripe + static_cast<size_t>(r5[2]) * 64u);
                    const __m512i v3 = _mm512_loadu_si512(p1_stripe + static_cast<size_t>(r5[3]) * 64u);
                    const __m512i v4 = _mm512_loadu_si512(p1_stripe + static_cast<size_t>(r5[4]) * 64u);
                    r5 += 5u;
                    const __m512i t0 = _mm512_ternarylogic_epi64(v0, v1, v2, 0x96);
                    const __m512i t1 = _mm512_ternarylogic_epi64(v3, v4, acc, 0x96);
                    acc = _mm512_xor_si512(t0, t1);
                } else if (r6 != nullptr && row < plan->pkt_count) {
                    const __m512i t0 = _mm512_ternarylogic_epi64(
                        _mm512_loadu_si512(p1_stripe + static_cast<size_t>(r6[0]) * 64u),
                        _mm512_loadu_si512(p1_stripe + static_cast<size_t>(r6[1]) * 64u),
                        _mm512_loadu_si512(p1_stripe + static_cast<size_t>(r6[2]) * 64u), 0x96);
                    const __m512i t1 = _mm512_ternarylogic_epi64(
                        _mm512_loadu_si512(p1_stripe + static_cast<size_t>(r6[3]) * 64u),
                        _mm512_loadu_si512(p1_stripe + static_cast<size_t>(r6[4]) * 64u),
                        _mm512_loadu_si512(p1_stripe + static_cast<size_t>(r6[5]) * 64u), 0x96);
                    r6 += 6u;
                    acc = _mm512_ternarylogic_epi64(t0, t1, acc, 0x96);
                } else if (plan->max_supp_deg == 6u && row < plan->pkt_count) {
                    const ColIdx* cs = plan->rx_supp + static_cast<size_t>(row) * 6u;
                    const __m512i t0 = _mm512_ternarylogic_epi64(
                        _mm512_loadu_si512(p1_stripe + static_cast<size_t>(cs[0]) * 64u),
                        _mm512_loadu_si512(p1_stripe + static_cast<size_t>(cs[1]) * 64u),
                        _mm512_loadu_si512(p1_stripe + static_cast<size_t>(cs[2]) * 64u), 0x96);
                    const __m512i t1 = _mm512_ternarylogic_epi64(
                        _mm512_loadu_si512(p1_stripe + static_cast<size_t>(cs[3]) * 64u),
                        _mm512_loadu_si512(p1_stripe + static_cast<size_t>(cs[4]) * 64u), acc, 0x96);
                    acc = _mm512_xor_si512(t0, t1);
                    if (cs[5] != col_sentinel<ColIdx>()) {
                        acc = _mm512_xor_si512(acc, _mm512_loadu_si512(p1_stripe + static_cast<size_t>(cs[5]) * 64u));
                    }
                } else {
                    const ColIdx* rcols = nullptr;
                    uint32_t rlen = 0u;
                    avx512_get_plan_row(*plan, row, &rcols, &rlen);
                    for (uint32_t t = 0u; t < rlen; ++t) {
                        acc = _mm512_xor_si512(acc, _mm512_loadu_si512(p1_stripe + static_cast<size_t>(rcols[t]) * 64u));
                    }
                }
                _mm512_storeu_si512(shared_stage + static_cast<size_t>(m_idx) * 64u, acc);
            }
            avx512_gfni_priv_fwd_copy_pad(shared_stage, shared_stage, q, plan->q_blk);
            if (plan->q_chk > 0u) {
                if (!avx512_gfni_panel_check_zero(shared_stage, plan->Q_bot_panels, plan->chk_blk, plan->q_blk)) {
                    return false;
                }
            }
            const bool do_unpeel_q =
                !schur_y && (plan->group_four == 0u) && reidx && strip_len == 64u &&
                plan->checks_only == 0u && plan->out_proj == nullptr && plan->u > 0u &&
                ((plan->pad_reidx & WH3_STRIP_FLAG_UNPEEL_MASK) != 0u) &&
                plan->has_piv4_tape();
            if (do_unpeel_q) {
                avx512_unpeel_inplace_backward(*plan, d_stripe);
            }
            if (plan->r_blk > 0u) {
                avx512_gfni_panel_matvec_t<false, false>(w_dst, shared_stage, plan->Q_top_panels, plan->r_blk, plan->q_blk);
            }
        } else if (!schur_y && (plan->group_four == 0u) && reidx && strip_len == 64u &&
                   plan->checks_only == 0u && plan->out_proj == nullptr && plan->u > 0u &&
                   ((plan->pad_reidx & WH3_STRIP_FLAG_UNPEEL_MASK) != 0u) &&
                   plan->has_piv4_tape()) {
            avx512_unpeel_inplace_backward(*plan, d_stripe);
        }

        // 3. Accumulate U_p*w with fused output transpose -> (rhs_A, rhs_B) -> rhs_h = rhs_A ^ xt(rhs_B)
        if (plan->r_blk > 0u) {
            avx512_gfni_panel_matvec_t<true, true>(ab_buf, w_dst, plan->U_p_panels, h2_blk, plan->r_blk);
        }
    }

    uint8_t* rh_buf = ab_buf;
    uint8_t* if_buf = ab_buf + static_cast<size_t>(h) * 64u;
    const bool fuse_rhs_transpose =
        (plan->pencil_panels != nullptr && plan->pencil_panels->valid != 0u &&
         plan->pencil != nullptr && plan->pencil->valid != 0u &&
         plan->pencil->num_rec == 0u && plan->pencil->core_dim == h &&
         plan->pencil->f_cols == h && h > 0u && (h & 7u) == 0u);
    if (fuse_rhs_transpose) {
        const uint32_t hb = h >> 3u;
        for (uint32_t bh = 0u; bh < hb; ++bh) {
            const size_t bo = static_cast<size_t>(bh) * 512u;
            __m512i r0 = _mm512_xor_si512(_mm512_loadu_si512(rh_buf + bo + 0u * 64u), avx512_gf64_xt_vec(_mm512_loadu_si512(if_buf + bo + 0u * 64u), vpoly));
            __m512i r1 = _mm512_xor_si512(_mm512_loadu_si512(rh_buf + bo + 1u * 64u), avx512_gf64_xt_vec(_mm512_loadu_si512(if_buf + bo + 1u * 64u), vpoly));
            __m512i r2 = _mm512_xor_si512(_mm512_loadu_si512(rh_buf + bo + 2u * 64u), avx512_gf64_xt_vec(_mm512_loadu_si512(if_buf + bo + 2u * 64u), vpoly));
            __m512i r3 = _mm512_xor_si512(_mm512_loadu_si512(rh_buf + bo + 3u * 64u), avx512_gf64_xt_vec(_mm512_loadu_si512(if_buf + bo + 3u * 64u), vpoly));
            __m512i r4 = _mm512_xor_si512(_mm512_loadu_si512(rh_buf + bo + 4u * 64u), avx512_gf64_xt_vec(_mm512_loadu_si512(if_buf + bo + 4u * 64u), vpoly));
            __m512i r5 = _mm512_xor_si512(_mm512_loadu_si512(rh_buf + bo + 5u * 64u), avx512_gf64_xt_vec(_mm512_loadu_si512(if_buf + bo + 5u * 64u), vpoly));
            __m512i r6 = _mm512_xor_si512(_mm512_loadu_si512(rh_buf + bo + 6u * 64u), avx512_gf64_xt_vec(_mm512_loadu_si512(if_buf + bo + 6u * 64u), vpoly));
            __m512i r7 = _mm512_xor_si512(_mm512_loadu_si512(rh_buf + bo + 7u * 64u), avx512_gf64_xt_vec(_mm512_loadu_si512(if_buf + bo + 7u * 64u), vpoly));
            avx512_gfni_priv_fwd_regs(r0, r1, r2, r3, r4, r5, r6, r7);
            uint8_t* dp = shared_stage + bo;
            _mm512_storeu_si512(dp + 0u * 64u, r0); _mm512_storeu_si512(dp + 1u * 64u, r1);
            _mm512_storeu_si512(dp + 2u * 64u, r2); _mm512_storeu_si512(dp + 3u * 64u, r3);
            _mm512_storeu_si512(dp + 4u * 64u, r4); _mm512_storeu_si512(dp + 5u * 64u, r5);
            _mm512_storeu_si512(dp + 6u * 64u, r6); _mm512_storeu_si512(dp + 7u * 64u, r7);
        }
    } else {
        for (uint32_t r = 0u; r < h; ++r) {
            const __m512i ra = _mm512_loadu_si512(rh_buf + static_cast<size_t>(r) * 64u);
            const __m512i rb = _mm512_loadu_si512(if_buf + static_cast<size_t>(r) * 64u);
            _mm512_storeu_si512(rh_buf + static_cast<size_t>(r) * 64u,
                               _mm512_xor_si512(ra, avx512_gf64_xt_vec(rb, vpoly)));
        }
    }

    // 4. Solve h x f binary pencil via Krylov + GFNI panels (deferring x untranspose past Y_panels when w_overlaps_x!)
    uint8_t* x_t_keep  = ((plan->rank_r > 0u || plan->out_proj != nullptr) && plan->free_f > 0u) ? shared_stage : nullptr;
    const bool defer_x = (plan->out_proj != nullptr || (reidx && w_overlaps_x)) && (x_t_keep != nullptr) &&
                         (plan->pencil_panels != nullptr) && (plan->pencil_panels->valid != 0u) &&
                         (plan->pencil->num_rec == 0u) && (plan->pencil->core_dim > 0u);
    uint8_t* x_out_buf = defer_x
        ? nullptr
        : ((plan->out_proj == nullptr && reidx && !w_overlaps_x) ? (d_stripe + static_cast<size_t>(p0 + plan->rank_r) * 64u) : if_buf);
    if (!avx512_gfni_execute_pencil_64_panels_impl(plan->pencil, plan->pencil_panels,
                                                   plan->orig_A, plan->orig_B, rh_buf, x_out_buf,
                                                   shared_stage, x_t_keep, fuse_rhs_transpose)) {
        return false;
    }
    if (plan->checks_only != 0u) [[unlikely]] return true;
    if (const Wh3OutputProjPlan* proj = plan->out_proj; proj != nullptr) {
        if (!proj->folded && plan->rank_r > 0u && plan->free_f > 0u) {
            avx512_gfni_panel_matvec_t<true, false>(w_dst, x_t_keep, plan->Y_panels, plan->r_blk, plan->f_blk);
        }
        if (plan->r_blk > 0u) {
            if (plan->f_blk > 0u) {
                avx512_gfni_panel_matvec_t<false, false>(ab_buf, w_dst, proj->M_p_panels, proj->m_blk, plan->r_blk);
                avx512_gfni_panel_matvec_t<true, true>(ab_buf, x_t_keep, proj->M_f_panels, proj->m_blk, plan->f_blk);
            } else {
                avx512_gfni_panel_matvec_t<false, true>(ab_buf, w_dst, proj->M_p_panels, proj->m_blk, plan->r_blk);
            }
        } else if (plan->f_blk > 0u) {
            avx512_gfni_panel_matvec_t<false, true>(ab_buf, x_t_keep, proj->M_f_panels, proj->m_blk, plan->f_blk);
        } else {
            std::memset(ab_buf, 0, static_cast<size_t>(proj->m_rows) * 64u);
        }
        std::memcpy(d_piv_base, ab_buf, static_cast<size_t>(proj->m_rows) * 64u);
        _mm512_storeu_si512(d_piv_base + static_cast<size_t>(proj->m_rows) * 64u, _mm512_setzero_si512());
        return true;
    }

    // 5. Pivot inactive back-sub: d_piv = w ^ Y * d_free (fused exact-rank store directly into d_piv_base!)
    if (plan->rank_r > 0u) {
        if (reidx && !direct_w) {
            if (plan->free_f > 0u) {
                avx512_gfni_pivot_backsub_to_dst(
                    d_piv_base, w_buf, x_t_keep, plan->Y_panels, plan->rank_r, plan->r_blk, plan->f_blk);
            } else {
                avx512_gfni_priv_inv_to_rows(d_piv_base, w_buf, plan->rank_r, plan->r_blk);
            }
        } else if (plan->free_f > 0u) {
            avx512_gfni_panel_matvec_t<true, true>(w_dst, x_t_keep, plan->Y_panels, plan->r_blk, plan->f_blk);
        } else {
            avx512_gfni_priv_inv_blocks(w_dst, plan->r_blk);
        }
    }

    // 6. Scatter inactive cols into d_stripe & replay forward sparse pivots (0 w_overlaps_x memcpy!)
    if (reidx) {
        if (defer_x) {
            avx512_gfni_priv_inv_to_rows(
                d_stripe + static_cast<size_t>(p0 + plan->rank_r) * 64u,
                x_t_keep, plan->free_f, plan->f_blk);
        } else if (w_overlaps_x && plan->free_f > 0u) {
            std::memcpy(d_stripe + static_cast<size_t>(p0 + plan->rank_r) * 64u,
                        if_buf, static_cast<size_t>(plan->free_f) * 64u);
        }
    } else {
        for (uint32_t i = 0u; i < plan->rank_r; ++i) {
            _mm512_storeu_si512(d_stripe + static_cast<size_t>(plan->C[p0 + plan->piv_cols[i]]) * 64u,
                               _mm512_loadu_si512(w_dst + static_cast<size_t>(i) * 64u));
        }
        for (uint32_t c = 0u; c < plan->free_f; ++c) {
            _mm512_storeu_si512(d_stripe + static_cast<size_t>(plan->C[p0 + plan->free_cols[c]]) * 64u,
                               _mm512_loadu_si512(if_buf + static_cast<size_t>(c) * 64u));
        }
    }
    if constexpr (!GroupFour) {
        if (!use_composed_rhs && schur_y) {
            if (plan->u == 0u) {
                std::memcpy(d_stripe, y_stripe, static_cast<size_t>(p0) * 64u);
                return true;
            }
            if (plan->has_piv4_tape()) {
                avx512_run_sparse_pivots(*plan, input_ptrs, off, strip_len, d_stripe, nullptr, true);
            } else {
                avx512_repeel_nonpiv4_inplace_forward(*plan, d_stripe);
            }
            return true;
        }
        if (!use_composed_rhs && reidx && plan->u == 0u && (plan->has_piv4_tape() || plan->piv5_cols != nullptr)) {
            return true;
        }
        if (!use_composed_rhs && reidx && strip_len == 64u && plan->out_proj == nullptr && plan->u > 0u &&
            ((plan->pad_reidx & WH3_STRIP_FLAG_UNPEEL_MASK) != 0u) &&
            plan->has_piv4_tape()) {
            avx512_run_sparse_pivots(*plan, input_ptrs, off, strip_len, d_stripe, nullptr, true);
            return true;
        }
        avx512_run_sparse_pivots(*plan, input_ptrs, off, strip_len, d_stripe, nullptr);
    }
    return true;
}

#define WH3_PIVOT_ZMM
#define WH3_SOLVE_FOUR_NOINLINE
#include "wh3_pivot_four.hpp"
#undef WH3_SOLVE_FOUR_NOINLINE
#undef WH3_PIVOT_ZMM

bool avx512_gfni_solve_strip_64_u16(const Wh3SparseStripPlanU16* plan, const uint8_t* const* input_ptrs,
                                    size_t off, size_t strip_len, uint8_t* d_stripe, uint8_t* w_buf,
                                    uint8_t* shared_stage, uint8_t* ab_buf) noexcept {
    if (plan->group_four) {
        return solve_four_strips(*plan, input_ptrs, off, d_stripe, w_buf, shared_stage, ab_buf,
                                 avx512_gfni_solve_strip_64_impl<uint16_t, const uint8_t* const*, true>);
    }
    if (plan->slot_inputs) {
        return avx512_gfni_solve_strip_64_impl<uint16_t>(
        plan, Wh3InputView{plan->slot_inputs}, off, strip_len, d_stripe, w_buf, shared_stage, ab_buf);
    }
    if ((plan->pad_reidx & WH3_STRIP_FLAG_SCHUR_Y) != 0u) [[unlikely]] {
        return avx512_gfni_solve_strip_64_schur_y_impl<uint16_t>(
            plan, input_ptrs, off, strip_len, d_stripe, w_buf, shared_stage, ab_buf);
    }
    return avx512_gfni_solve_strip_64_impl<uint16_t>(
        plan, input_ptrs, off, strip_len, d_stripe, w_buf, shared_stage, ab_buf);
}

bool avx512_gfni_solve_strip_64_u32(const Wh3SparseStripPlanU32* plan, const uint8_t* const* input_ptrs,
                                    size_t off, size_t strip_len, uint8_t* d_stripe, uint8_t* w_buf,
                                    uint8_t* shared_stage, uint8_t* ab_buf) noexcept {
    if ((plan->pad_reidx & WH3_STRIP_FLAG_SCHUR_Y) != 0u) [[unlikely]] {
        return avx512_gfni_solve_strip_64_schur_y_impl<uint32_t>(
            plan, input_ptrs, off, strip_len, d_stripe, w_buf, shared_stage, ab_buf);
    }
    return avx512_gfni_solve_strip_64_impl<uint32_t>(
        plan, input_ptrs, off, strip_len, d_stripe, w_buf, shared_stage, ab_buf);
}

template <typename ColIdx>
void avx512_emit_sparse_64_impl(const uint8_t* d_stripe,
                                const ColIdx* emit_cols,
                                const uint32_t* dst_indices,
                                size_t count,
                                uint32_t max_supp_deg,
                                void* const* dst_ptrs,
                                uint8_t* dst_base,
                                size_t dst_stride,
                                size_t off,
                                size_t strip_len) noexcept {
    const bool want_nt = ((max_supp_deg & WH3_EMIT_FLAG_STREAM_NT) != 0u) && (strip_len == 64u);
    const bool need_sfence = ((max_supp_deg & WH3_EMIT_FLAG_STREAM_NT_NOFENCE) == 0u);
    const uint32_t deg = max_supp_deg & 0xFFu;
    const bool lookahead = (max_supp_deg & WH3_EMIT_FLAG_PREFETCH) && count >= 64u;
    auto store_nt_checked = [](uint8_t* p, __m512i v) noexcept {
        if ((reinterpret_cast<uintptr_t>(p) & 63u) == 0u) {
            _mm512_stream_si512(reinterpret_cast<__m512i*>(p), v);
        } else {
            _mm512_storeu_si512(p, v);
        }
    };

    if (strip_len == 64u && deg == 5u) {
        auto emit_one_5 = WH3_ZMM_CAP(const ColIdx* cs) noexcept -> __m512i {
            const __m512i t0 = _mm512_ternarylogic_epi64(
                _mm512_loadu_si512(d_stripe + static_cast<size_t>(cs[0]) * 64u),
                _mm512_loadu_si512(d_stripe + static_cast<size_t>(cs[1]) * 64u),
                _mm512_loadu_si512(d_stripe + static_cast<size_t>(cs[2]) * 64u), 0x96);
            return _mm512_ternarylogic_epi64(
                t0,
                _mm512_loadu_si512(d_stripe + static_cast<size_t>(cs[3]) * 64u),
                _mm512_loadu_si512(d_stripe + static_cast<size_t>(cs[4]) * 64u), 0x96);
        };
        if (dst_ptrs != nullptr) {
            if (want_nt) {
                if (dst_indices == nullptr) {
                    size_t i = 0u;
                    for (; i + 1u < count; i += 2u) {
                        const __m512i a0 = emit_one_5(emit_cols + i * 5u);
                        const __m512i a1 = emit_one_5(emit_cols + (i + 1u) * 5u);
                        store_nt_checked(static_cast<uint8_t*>(dst_ptrs[i]) + off, a0);
                        store_nt_checked(static_cast<uint8_t*>(dst_ptrs[i + 1u]) + off, a1);
                    }
                    if (i < count) {
                        store_nt_checked(static_cast<uint8_t*>(dst_ptrs[i]) + off, emit_one_5(emit_cols + i * 5u));
                    }
                } else {
                    size_t i = 0u;
                    for (; i + 1u < count; i += 2u) {
                        const __m512i a0 = emit_one_5(emit_cols + i * 5u);
                        const __m512i a1 = emit_one_5(emit_cols + (i + 1u) * 5u);
                        store_nt_checked(static_cast<uint8_t*>(dst_ptrs[dst_indices[i]]) + off, a0);
                        store_nt_checked(static_cast<uint8_t*>(dst_ptrs[dst_indices[i + 1u]]) + off, a1);
                    }
                    if (i < count) {
                        store_nt_checked(static_cast<uint8_t*>(dst_ptrs[dst_indices[i]]) + off, emit_one_5(emit_cols + i * 5u));
                    }
                }
                if (need_sfence) _mm_sfence();
                return;
            }
            if (dst_indices == nullptr) {
                size_t i = 0u;
                const size_t pf_lim = (count > 14u) ? (count - 14u) : 0u;
                for (; i + 1u < pf_lim; i += 2u) {
                    _mm_prefetch(static_cast<const char*>(dst_ptrs[i + 12u]) + off, _MM_HINT_T0);
                    _mm_prefetch(static_cast<const char*>(dst_ptrs[i + 13u]) + off, _MM_HINT_T0);
                    const __m512i a0 = emit_one_5(emit_cols + i * 5u);
                    const __m512i a1 = emit_one_5(emit_cols + (i + 1u) * 5u);
                    _mm512_storeu_si512(static_cast<uint8_t*>(dst_ptrs[i]) + off, a0);
                    _mm512_storeu_si512(static_cast<uint8_t*>(dst_ptrs[i + 1u]) + off, a1);
                }
                for (; i + 1u < count; i += 2u) {
                    const __m512i a0 = emit_one_5(emit_cols + i * 5u);
                    const __m512i a1 = emit_one_5(emit_cols + (i + 1u) * 5u);
                    _mm512_storeu_si512(static_cast<uint8_t*>(dst_ptrs[i]) + off, a0);
                    _mm512_storeu_si512(static_cast<uint8_t*>(dst_ptrs[i + 1u]) + off, a1);
                }
                if (i < count) {
                    _mm512_storeu_si512(static_cast<uint8_t*>(dst_ptrs[i]) + off, emit_one_5(emit_cols + i * 5u));
                }
            } else {
                size_t i = 0u;
                const size_t pf_lim = (count > 14u) ? (count - 14u) : 0u;
                for (; i + 1u < pf_lim; i += 2u) {
                    _mm_prefetch(static_cast<const char*>(dst_ptrs[dst_indices[i + 12u]]) + off, _MM_HINT_T0);
                    _mm_prefetch(static_cast<const char*>(dst_ptrs[dst_indices[i + 13u]]) + off, _MM_HINT_T0);
                    const __m512i a0 = emit_one_5(emit_cols + i * 5u);
                    const __m512i a1 = emit_one_5(emit_cols + (i + 1u) * 5u);
                    _mm512_storeu_si512(static_cast<uint8_t*>(dst_ptrs[dst_indices[i]]) + off, a0);
                    _mm512_storeu_si512(static_cast<uint8_t*>(dst_ptrs[dst_indices[i + 1u]]) + off, a1);
                }
                for (; i + 1u < count; i += 2u) {
                    const __m512i a0 = emit_one_5(emit_cols + i * 5u);
                    const __m512i a1 = emit_one_5(emit_cols + (i + 1u) * 5u);
                    _mm512_storeu_si512(static_cast<uint8_t*>(dst_ptrs[dst_indices[i]]) + off, a0);
                    _mm512_storeu_si512(static_cast<uint8_t*>(dst_ptrs[dst_indices[i + 1u]]) + off, a1);
                }
                if (i < count) {
                    _mm512_storeu_si512(static_cast<uint8_t*>(dst_ptrs[dst_indices[i]]) + off, emit_one_5(emit_cols + i * 5u));
                }
            }
            return;
        }
        const bool aligned_nt = want_nt &&
            ((reinterpret_cast<uintptr_t>(dst_base + off) & 63u) == 0u) &&
            ((dst_stride & 63u) == 0u);
        if (dst_indices == nullptr) {
            uint8_t* dst = dst_base + off;
            const ColIdx* cs = emit_cols;
            if (aligned_nt) {
                size_t i = 0u;
                if (lookahead && count >= 512u) {
                    for (; i + 7u < count; i += 2u) {
                        const ColIdx* next = cs + 30u;
                        for (uint32_t pk = 0u; pk < 10u; ++pk) {
                            _mm_prefetch(reinterpret_cast<const char*>(d_stripe + static_cast<size_t>(next[pk]) * 64u), _MM_HINT_T0);
                        }
                        const __m512i a0 = emit_one_5(cs);
                        const __m512i a1 = emit_one_5(cs + 5u);
                        _mm512_stream_si512(reinterpret_cast<__m512i*>(dst), a0);
                        _mm512_stream_si512(reinterpret_cast<__m512i*>(dst + dst_stride), a1);
                        dst += dst_stride * 2u;
                        cs += 10u;
                    }
                }
                for (; i + 1u < count; i += 2u) {
                    const __m512i a0 = emit_one_5(cs);
                    const __m512i a1 = emit_one_5(cs + 5u);
                    _mm512_stream_si512(reinterpret_cast<__m512i*>(dst), a0);
                    _mm512_stream_si512(reinterpret_cast<__m512i*>(dst + dst_stride), a1);
                    dst += dst_stride * 2u;
                    cs += 10u;
                }
                if (i < count) {
                    _mm512_stream_si512(reinterpret_cast<__m512i*>(dst), emit_one_5(cs));
                }
                if (need_sfence) _mm_sfence();
                return;
            }
            size_t i = 0u;
            if (lookahead && count >= 512u) {
                for (; i + 7u < count; i += 2u) {
                    const ColIdx* next = cs + 30u;
                    for (uint32_t pk = 0u; pk < 10u; ++pk) {
                        _mm_prefetch(reinterpret_cast<const char*>(d_stripe + static_cast<size_t>(next[pk]) * 64u), _MM_HINT_T0);
                    }
                    const __m512i a0 = emit_one_5(cs);
                    const __m512i a1 = emit_one_5(cs + 5u);
                    _mm512_storeu_si512(dst, a0);
                    _mm512_storeu_si512(dst + dst_stride, a1);
                    dst += dst_stride * 2u;
                    cs += 10u;
                }
            }
            for (; i + 1u < count; i += 2u) {
                const __m512i a0 = emit_one_5(cs);
                const __m512i a1 = emit_one_5(cs + 5u);
                _mm512_storeu_si512(dst, a0);
                _mm512_storeu_si512(dst + dst_stride, a1);
                dst += dst_stride * 2u;
                cs += 10u;
            }
            if (i < count) {
                _mm512_storeu_si512(dst, emit_one_5(cs));
            }
            return;
        }
        if (aligned_nt) {
            size_t i = 0u;
            for (; i + 1u < count; i += 2u) {
                const __m512i a0 = emit_one_5(emit_cols + i * 5u);
                const __m512i a1 = emit_one_5(emit_cols + (i + 1u) * 5u);
                _mm512_stream_si512(
                    reinterpret_cast<__m512i*>(dst_base + static_cast<size_t>(dst_indices[i]) * dst_stride + off), a0);
                _mm512_stream_si512(
                    reinterpret_cast<__m512i*>(dst_base + static_cast<size_t>(dst_indices[i + 1u]) * dst_stride + off), a1);
            }
            if (i < count) {
                _mm512_stream_si512(
                    reinterpret_cast<__m512i*>(dst_base + static_cast<size_t>(dst_indices[i]) * dst_stride + off),
                    emit_one_5(emit_cols + i * 5u));
            }
            if (need_sfence) _mm_sfence();
            return;
        }
        {
            size_t i = 0u;
            const size_t pf_lim = (count > 8u) ? (count - 8u) : 0u;
            for (; i + 1u < pf_lim; i += 2u) {
                _mm_prefetch(reinterpret_cast<const char*>(dst_base + static_cast<size_t>(dst_indices[i + 6u]) * dst_stride + off), _MM_HINT_T0);
                _mm_prefetch(reinterpret_cast<const char*>(dst_base + static_cast<size_t>(dst_indices[i + 7u]) * dst_stride + off), _MM_HINT_T0);
                const __m512i a0 = emit_one_5(emit_cols + i * 5u);
                const __m512i a1 = emit_one_5(emit_cols + (i + 1u) * 5u);
                _mm512_storeu_si512(dst_base + static_cast<size_t>(dst_indices[i]) * dst_stride + off, a0);
                _mm512_storeu_si512(dst_base + static_cast<size_t>(dst_indices[i + 1u]) * dst_stride + off, a1);
            }
            for (; i + 1u < count; i += 2u) {
                const __m512i a0 = emit_one_5(emit_cols + i * 5u);
                const __m512i a1 = emit_one_5(emit_cols + (i + 1u) * 5u);
                _mm512_storeu_si512(dst_base + static_cast<size_t>(dst_indices[i]) * dst_stride + off, a0);
                _mm512_storeu_si512(dst_base + static_cast<size_t>(dst_indices[i + 1u]) * dst_stride + off, a1);
            }
            if (i < count) {
                _mm512_storeu_si512(dst_base + static_cast<size_t>(dst_indices[i]) * dst_stride + off, emit_one_5(emit_cols + i * 5u));
            }
            return;
        }
    }

    if (strip_len == 64u && deg == 6u) {
        auto emit_one_6 = WH3_ZMM_CAP(const ColIdx* cs) noexcept -> __m512i {
            const __m512i t0 = _mm512_ternarylogic_epi64(
                _mm512_loadu_si512(d_stripe + static_cast<size_t>(cs[0]) * 64u),
                _mm512_loadu_si512(d_stripe + static_cast<size_t>(cs[1]) * 64u),
                _mm512_loadu_si512(d_stripe + static_cast<size_t>(cs[2]) * 64u), 0x96);
            const ColIdx c5 = cs[5];
            if (c5 != col_sentinel<ColIdx>()) {
                const __m512i t1 = _mm512_ternarylogic_epi64(
                    _mm512_loadu_si512(d_stripe + static_cast<size_t>(cs[3]) * 64u),
                    _mm512_loadu_si512(d_stripe + static_cast<size_t>(cs[4]) * 64u),
                    _mm512_loadu_si512(d_stripe + static_cast<size_t>(c5) * 64u), 0x96);
                return _mm512_xor_si512(t0, t1);
            }
            return _mm512_ternarylogic_epi64(
                t0,
                _mm512_loadu_si512(d_stripe + static_cast<size_t>(cs[3]) * 64u),
                _mm512_loadu_si512(d_stripe + static_cast<size_t>(cs[4]) * 64u), 0x96);
        };
        if (dst_ptrs != nullptr) {
            if (want_nt) {
                if (dst_indices == nullptr) {
                    size_t i = 0u;
                    for (; i + 1u < count; i += 2u) {
                        const __m512i a0 = emit_one_6(emit_cols + i * 6u);
                        const __m512i a1 = emit_one_6(emit_cols + (i + 1u) * 6u);
                        store_nt_checked(static_cast<uint8_t*>(dst_ptrs[i]) + off, a0);
                        store_nt_checked(static_cast<uint8_t*>(dst_ptrs[i + 1u]) + off, a1);
                    }
                    if (i < count) {
                        store_nt_checked(static_cast<uint8_t*>(dst_ptrs[i]) + off, emit_one_6(emit_cols + i * 6u));
                    }
                } else {
                    size_t i = 0u;
                    for (; i + 1u < count; i += 2u) {
                        const __m512i a0 = emit_one_6(emit_cols + i * 6u);
                        const __m512i a1 = emit_one_6(emit_cols + (i + 1u) * 6u);
                        store_nt_checked(static_cast<uint8_t*>(dst_ptrs[dst_indices[i]]) + off, a0);
                        store_nt_checked(static_cast<uint8_t*>(dst_ptrs[dst_indices[i + 1u]]) + off, a1);
                    }
                    if (i < count) {
                        store_nt_checked(static_cast<uint8_t*>(dst_ptrs[dst_indices[i]]) + off, emit_one_6(emit_cols + i * 6u));
                    }
                }
                if (need_sfence) _mm_sfence();
                return;
            }
            if (dst_indices == nullptr) {
                size_t i = 0u;
                for (; i + 1u < count; i += 2u) {
                    if (i + 13u < count) {
                        _mm_prefetch(static_cast<const char*>(dst_ptrs[i + 12u]) + off, _MM_HINT_T0);
                        _mm_prefetch(static_cast<const char*>(dst_ptrs[i + 13u]) + off, _MM_HINT_T0);
                    }
                    const __m512i a0 = emit_one_6(emit_cols + i * 6u);
                    const __m512i a1 = emit_one_6(emit_cols + (i + 1u) * 6u);
                    _mm512_storeu_si512(static_cast<uint8_t*>(dst_ptrs[i]) + off, a0);
                    _mm512_storeu_si512(static_cast<uint8_t*>(dst_ptrs[i + 1u]) + off, a1);
                }
                if (i < count) {
                    _mm512_storeu_si512(static_cast<uint8_t*>(dst_ptrs[i]) + off, emit_one_6(emit_cols + i * 6u));
                }
            } else {
                size_t i = 0u;
                for (; i + 1u < count; i += 2u) {
                    if (i + 13u < count) {
                        _mm_prefetch(static_cast<const char*>(dst_ptrs[dst_indices[i + 12u]]) + off, _MM_HINT_T0);
                        _mm_prefetch(static_cast<const char*>(dst_ptrs[dst_indices[i + 13u]]) + off, _MM_HINT_T0);
                    }
                    const __m512i a0 = emit_one_6(emit_cols + i * 6u);
                    const __m512i a1 = emit_one_6(emit_cols + (i + 1u) * 6u);
                    _mm512_storeu_si512(static_cast<uint8_t*>(dst_ptrs[dst_indices[i]]) + off, a0);
                    _mm512_storeu_si512(static_cast<uint8_t*>(dst_ptrs[dst_indices[i + 1u]]) + off, a1);
                }
                if (i < count) {
                    _mm512_storeu_si512(static_cast<uint8_t*>(dst_ptrs[dst_indices[i]]) + off, emit_one_6(emit_cols + i * 6u));
                }
            }
            return;
        }
        const bool aligned_nt = want_nt &&
            ((reinterpret_cast<uintptr_t>(dst_base + off) & 63u) == 0u) &&
            ((dst_stride & 63u) == 0u);
        if (dst_indices == nullptr) {
            uint8_t* dst = dst_base + off;
            const ColIdx* cs = emit_cols;
            if (aligned_nt) {
                size_t i = 0u;
                for (; i + 1u < count; i += 2u) {
                    const __m512i a0 = emit_one_6(cs);
                    const __m512i a1 = emit_one_6(cs + 6u);
                    _mm512_stream_si512(reinterpret_cast<__m512i*>(dst), a0);
                    _mm512_stream_si512(reinterpret_cast<__m512i*>(dst + dst_stride), a1);
                    dst += dst_stride * 2u;
                    cs += 12u;
                }
                if (i < count) {
                    _mm512_stream_si512(reinterpret_cast<__m512i*>(dst), emit_one_6(cs));
                }
                if (need_sfence) _mm_sfence();
                return;
            }
            size_t i = 0u;
            for (; i + 1u < count; i += 2u) {
                const __m512i a0 = emit_one_6(cs);
                const __m512i a1 = emit_one_6(cs + 6u);
                _mm512_storeu_si512(dst, a0);
                _mm512_storeu_si512(dst + dst_stride, a1);
                dst += dst_stride * 2u;
                cs += 12u;
            }
            if (i < count) {
                _mm512_storeu_si512(dst, emit_one_6(cs));
            }
            return;
        }
        if (aligned_nt) {
            size_t i = 0u;
            for (; i + 1u < count; i += 2u) {
                const __m512i a0 = emit_one_6(emit_cols + i * 6u);
                const __m512i a1 = emit_one_6(emit_cols + (i + 1u) * 6u);
                _mm512_stream_si512(
                    reinterpret_cast<__m512i*>(dst_base + static_cast<size_t>(dst_indices[i]) * dst_stride + off), a0);
                _mm512_stream_si512(
                    reinterpret_cast<__m512i*>(dst_base + static_cast<size_t>(dst_indices[i + 1u]) * dst_stride + off), a1);
            }
            if (i < count) {
                _mm512_stream_si512(
                    reinterpret_cast<__m512i*>(dst_base + static_cast<size_t>(dst_indices[i]) * dst_stride + off),
                    emit_one_6(emit_cols + i * 6u));
            }
            if (need_sfence) _mm_sfence();
            return;
        }
        {
            size_t i = 0u;
            const bool pf_dst = (dst_stride >= 4096u);
            for (; i + 1u < count; i += 2u) {
                if (pf_dst && i + 7u < count) {
                    _mm_prefetch(reinterpret_cast<const char*>(dst_base + static_cast<size_t>(dst_indices[i + 6u]) * dst_stride + off), _MM_HINT_T0);
                    _mm_prefetch(reinterpret_cast<const char*>(dst_base + static_cast<size_t>(dst_indices[i + 7u]) * dst_stride + off), _MM_HINT_T0);
                }
                const __m512i a0 = emit_one_6(emit_cols + i * 6u);
                const __m512i a1 = emit_one_6(emit_cols + (i + 1u) * 6u);
                _mm512_storeu_si512(dst_base + static_cast<size_t>(dst_indices[i]) * dst_stride + off, a0);
                _mm512_storeu_si512(dst_base + static_cast<size_t>(dst_indices[i + 1u]) * dst_stride + off, a1);
            }
            if (i < count) {
                _mm512_storeu_si512(dst_base + static_cast<size_t>(dst_indices[i]) * dst_stride + off, emit_one_6(emit_cols + i * 6u));
            }
            return;
        }
    }

    for (size_t i = 0u; i < count; ++i) {
        const ColIdx* cs = emit_cols + i * deg;
        const __m512i t0 = _mm512_ternarylogic_epi64(
            _mm512_loadu_si512(d_stripe + static_cast<size_t>(cs[0]) * 64u),
            _mm512_loadu_si512(d_stripe + static_cast<size_t>(cs[1]) * 64u),
            _mm512_loadu_si512(d_stripe + static_cast<size_t>(cs[2]) * 64u), 0x96);
        __m512i acc = _mm512_ternarylogic_epi64(
            t0,
            _mm512_loadu_si512(d_stripe + static_cast<size_t>(cs[3]) * 64u),
            _mm512_loadu_si512(d_stripe + static_cast<size_t>(cs[4]) * 64u), 0x96);
        if (deg == 6u && cs[5] != col_sentinel<ColIdx>()) {
            acc = _mm512_xor_si512(acc, _mm512_loadu_si512(d_stripe + static_cast<size_t>(cs[5]) * 64u));
        }
        const size_t slot = (dst_indices != nullptr) ? static_cast<size_t>(dst_indices[i]) : i;
        uint8_t* dst = (dst_ptrs != nullptr) ? static_cast<uint8_t*>(dst_ptrs[slot]) : (dst_base + slot * dst_stride);
        store_strip_u512(dst + off, acc, strip_len);
    }
}

void avx512_gfni_emit_sparse_64_u16(const uint8_t* d_stripe, const uint16_t* emit_cols, const uint32_t* dst_indices,
                                    size_t count, uint32_t max_supp_deg, void* const* dst_ptrs,
                                    uint8_t* dst_base, size_t dst_stride, size_t off, size_t strip_len) noexcept {
    avx512_emit_sparse_64_impl<uint16_t>(
        d_stripe, emit_cols, dst_indices, count, max_supp_deg, dst_ptrs, dst_base, dst_stride, off, strip_len);
}

void avx512_gfni_emit_sparse_64_u32(const uint8_t* d_stripe, const uint32_t* emit_cols, const uint32_t* dst_indices,
                                    size_t count, uint32_t max_supp_deg, void* const* dst_ptrs,
                                    uint8_t* dst_base, size_t dst_stride, size_t off, size_t strip_len) noexcept {
    avx512_emit_sparse_64_impl<uint32_t>(
        d_stripe, emit_cols, dst_indices, count, max_supp_deg, dst_ptrs, dst_base, dst_stride, off, strip_len);
}

const Wh3KernelTable kAvx512GfniTable = {
    "AVX512_GFNI",
    static_cast<uint32_t>(WirehairV3Isa_AVX512_GFNI),
    0u,
    &avx512_gfni_xor_row,
    &avx512_gfni_xor_row_copy,
    &avx512_gfni_gf64_mul_64,
    &avx512_gfni_gf64_xt_64,
    &avx512_gfni_siphash24_batch,
    &avx512_gfni_siphash24_counter_batch,
    &avx512_gfni_sample_pc_support_retry0_u16,
    &avx512_gfni_sample_pc_support_retry0_u32,
    &avx512_gfni_symbolic_f_and_h_u16,
    &avx512_gfni_symbolic_f_and_h_u32,
    &avx512_gfni_m4ri_rref,
    &avx512_gfni_reverse_tag_prop_96_u16,
    &avx512_gfni_reverse_tag_prop_96_u32,
    &avx512_gfni_solve_strip_64_u16,
    &avx512_gfni_solve_strip_64_u32,
    &avx512_gfni_emit_sparse_64_u16,
    &avx512_gfni_emit_sparse_64_u32
};

[[maybe_unused]] const Wh3IsaTestHooks kAvx512GfniTestHooks = {
    "AVX512_GFNI",
    static_cast<uint32_t>(WirehairV3Isa_AVX512_GFNI),
    0u,
    &avx512_gfni_xor_64,
    &avx512_gfni_or_reduce_64,
    &avx512_gfni_transpose_8x64,
    &avx512_gfni_panel_matvec_64,
    &avx512_gfni_panel_matvec_xor_64,
    &avx512_gfni_gf64_xt_xor_64,
    &avx512_gfni_gf64_xor_xt_64,
    &avx512_gfni_execute_pencil_64,
    &avx512_gfni_execute_pencil_64_panels
};

}  // namespace


namespace {
struct VpclmulFour {
    static constexpr size_t bytes = 64;
    struct Acc { __m512i even, odd; };
    static Acc zero() noexcept { return {_mm512_setzero_si512(), _mm512_setzero_si512()}; }
    static __m512i load(const uint8_t* p) noexcept { return _mm512_loadu_si512(p); }
    static void mac(Acc& a, __m512i x, uint64_t c) noexcept {
        const auto y = _mm512_set1_epi64(static_cast<long long>(c));
        a.even = _mm512_xor_si512(a.even, _mm512_clmulepi64_epi128(x, y, 0));
        a.odd  = _mm512_xor_si512(a.odd, _mm512_clmulepi64_epi128(x, y, 17));
    }
    static __m512i fold(__m512i x) noexcept {
        const auto poly = _mm512_set1_epi64(0x1b);
        const auto h = _mm512_clmulepi64_epi128(x, poly, 1);
        return _mm512_ternarylogic_epi64(x, h, _mm512_clmulepi64_epi128(h, poly, 1), 0x96);
    }
    static void store(uint8_t* p, Acc a) noexcept {
        _mm512_storeu_si512(p, _mm512_unpacklo_epi64(fold(a.even), fold(a.odd)));
    }
};
#define WH3_MULTI_ZMM 1
#include "wh3_multi_stripes.hpp"
#undef WH3_MULTI_ZMM
} // namespace

void wh3_emit_multi_stripes_u16_avx512_gfni(const uint8_t* table, size_t ds, const uint16_t* cols,
                                            uint32_t count, uint32_t deg, uint8_t* out, size_t stride,
                                            size_t off, uint32_t num_s, bool stream_nt, bool fence_nt) noexcept {
    wh3_emit_multi_stripes_dispatch<uint16_t>(table, ds, cols, count, deg, out, stride, off, num_s, stream_nt, fence_nt);
}

void wh3_emit_multi_stripes_u32_avx512_gfni(const uint8_t* table, size_t ds, const uint32_t* cols,
                                            uint32_t count, uint32_t deg, uint8_t* out, size_t stride,
                                            size_t off, uint32_t num_s, bool stream_nt, bool fence_nt) noexcept {
    wh3_emit_multi_stripes_dispatch<uint32_t>(table, ds, cols, count, deg, out, stride, off, num_s, stream_nt, fence_nt);
}

void wh3_emit_four_avx512_gfni(const uint64_t* w, const uint8_t* const* src, uint32_t k,
                              size_t lanes, uint8_t* dst, size_t stride) noexcept {
    emit_four_dense<VpclmulFour>(w, src, k, lanes, dst, stride);
}

void wh3_emit_direct_w_avx512_gfni(const uint64_t* w_coeffs,
                                   const uint8_t* const* src_ptrs,
                                   uint32_t k,
                                   size_t num_u64_lanes,
                                   uint8_t* dst) noexcept {
    if (num_u64_lanes == 0u) return;
    const __m512i vpoly = _mm512_set1_epi64(0x1BLL);
    auto reduce_512 = [&](__m512i ae, __m512i ao) noexcept -> __m512i {
        const __m512i m1e = _mm512_clmulepi64_epi128(ae,  vpoly, 0x01);
        const __m512i m2e = _mm512_clmulepi64_epi128(m1e, vpoly, 0x01);
        const __m512i re  = _mm512_ternarylogic_epi64(ae, m1e, m2e, 0x96);
        const __m512i m1o = _mm512_clmulepi64_epi128(ao,  vpoly, 0x01);
        const __m512i m2o = _mm512_clmulepi64_epi128(m1o, vpoly, 0x01);
        const __m512i ro  = _mm512_ternarylogic_epi64(ao, m1o, m2o, 0x96);
        return _mm512_mask_blend_epi64(0xAAu, re, _mm512_bslli_epi128(ro, 8));
    };

    size_t lane = 0u;
    for (; lane + 8u <= num_u64_lanes; lane += 8u) {
        const size_t off = lane * 8u;
        __m512i ae = _mm512_setzero_si512();
        __m512i ao = _mm512_setzero_si512();
        for (uint32_t j = 0u; j < k; ++j) {
            const uint64_t c = w_coeffs[j];
            const __m512i vc = _mm512_set1_epi64(static_cast<long long>(c));
            const __m512i vs = _mm512_loadu_si512(src_ptrs[j] + off);
            ae = _mm512_xor_si512(ae, _mm512_clmulepi64_epi128(vs, vc, 0x00));
            ao = _mm512_xor_si512(ao, _mm512_clmulepi64_epi128(vs, vc, 0x11));
        }
        _mm512_storeu_si512(dst + off, reduce_512(ae, ao));
    }
    if (lane < num_u64_lanes) {
        const size_t rem = num_u64_lanes - lane;
        const __mmask8 lmask = static_cast<__mmask8>((1u << rem) - 1u);
        const size_t off = lane * 8u;
        __m512i ae = _mm512_setzero_si512();
        __m512i ao = _mm512_setzero_si512();
        for (uint32_t j = 0u; j < k; ++j) {
            const uint64_t c = w_coeffs[j];
            const __m512i vc = _mm512_set1_epi64(static_cast<long long>(c));
            const __m512i vs = _mm512_maskz_loadu_epi64(lmask, src_ptrs[j] + off);
            ae = _mm512_xor_si512(ae, _mm512_clmulepi64_epi128(vs, vc, 0x00));
            ao = _mm512_xor_si512(ao, _mm512_clmulepi64_epi128(vs, vc, 0x11));
        }
        _mm512_mask_storeu_epi64(dst + off, lmask, reduce_512(ae, ao));
    }
}


namespace {
WH3_AVX512_ALWAYS_INLINE __m512i wh3_reduce_gf64_512(__m512i ae, __m512i ao) noexcept {
    const __m512i vpoly = _mm512_set1_epi64(0x1BLL);
    const __m512i m1e   = _mm512_clmulepi64_epi128(ae,  vpoly, 0x01);
    const __m512i m2e   = _mm512_clmulepi64_epi128(m1e, vpoly, 0x01);
    const __m512i re    = _mm512_ternarylogic_epi64(ae, m1e, m2e, 0x96);
    const __m512i m1o   = _mm512_clmulepi64_epi128(ao,  vpoly, 0x01);
    const __m512i m2o   = _mm512_clmulepi64_epi128(m1o, vpoly, 0x01);
    const __m512i ro    = _mm512_ternarylogic_epi64(ao, m1o, m2o, 0x96);
    return _mm512_mask_blend_epi64(0xAAu, re, _mm512_bslli_epi128(ro, 8));
}
} // namespace

void wh3_direct_r4_dot_avx512_gfni(const uint64_t* beta_m_by_k,
                                   const uint8_t* const* in_ptrs,
                                   uint32_t k_total,
                                   uint32_t m_out,
                                   uint8_t* const* out_ptrs,
                                   size_t vec_beg,
                                   size_t vec_end,
                                   uint32_t tail_lanes,
                                   uint8_t* tile_scratch,
                                   size_t tile_scratch_bytes) noexcept {
    if ((vec_beg >= vec_end && tail_lanes == 0u) || m_out == 0u || m_out > 4u) return;

    const size_t cap_vecs_per_row = (tile_scratch != nullptr)
        ? ((tile_scratch_bytes / 128u) / m_out)
        : 0u;
    const size_t max_l1_vecs = 256u / m_out; // <= 32 KiB L1D accumulator footprint
    const size_t tile_v = (cap_vecs_per_row < max_l1_vecs) ? cap_vecs_per_row : max_l1_vecs;

    if (vec_beg < vec_end) {
        auto* zbase = reinterpret_cast<__m512i*>(tile_scratch);
        if (tile_v == 0u) {
            // Register-only fallback (0 stack %zmm arrays, <= 14 live ZMMs)
            for (size_t v = vec_beg; v < vec_end; ++v) {
                const size_t off = v * 64u;
                __m512i ae0 = _mm512_setzero_si512(), ao0 = _mm512_setzero_si512();
                __m512i ae1 = _mm512_setzero_si512(), ao1 = _mm512_setzero_si512();
                __m512i ae2 = _mm512_setzero_si512(), ao2 = _mm512_setzero_si512();
                __m512i ae3 = _mm512_setzero_si512(), ao3 = _mm512_setzero_si512();
                for (uint32_t j = 0u; j < k_total; ++j) {
                    const uint64_t c0 = beta_m_by_k[j];
                    const uint64_t c1 = (m_out >= 2u) ? beta_m_by_k[k_total + j] : 0ULL;
                    const uint64_t c2 = (m_out >= 3u) ? beta_m_by_k[2u * k_total + j] : 0ULL;
                    const uint64_t c3 = (m_out >= 4u) ? beta_m_by_k[3u * k_total + j] : 0ULL;
                    if ((c0 | c1 | c2 | c3) == 0ULL) continue;
                    const __m512i vs = _mm512_loadu_si512(in_ptrs[j] + off);
                    if (c0 != 0ULL) {
                        const __m512i vc0 = _mm512_set1_epi64(static_cast<long long>(c0));
                        ae0 = _mm512_xor_si512(ae0, _mm512_clmulepi64_epi128(vs, vc0, 0x00));
                        ao0 = _mm512_xor_si512(ao0, _mm512_clmulepi64_epi128(vs, vc0, 0x11));
                    }
                    if (m_out >= 2u && c1 != 0ULL) {
                        const __m512i vc1 = _mm512_set1_epi64(static_cast<long long>(c1));
                        ae1 = _mm512_xor_si512(ae1, _mm512_clmulepi64_epi128(vs, vc1, 0x00));
                        ao1 = _mm512_xor_si512(ao1, _mm512_clmulepi64_epi128(vs, vc1, 0x11));
                    }
                    if (m_out >= 3u && c2 != 0ULL) {
                        const __m512i vc2 = _mm512_set1_epi64(static_cast<long long>(c2));
                        ae2 = _mm512_xor_si512(ae2, _mm512_clmulepi64_epi128(vs, vc2, 0x00));
                        ao2 = _mm512_xor_si512(ao2, _mm512_clmulepi64_epi128(vs, vc2, 0x11));
                    }
                    if (m_out >= 4u && c3 != 0ULL) {
                        const __m512i vc3 = _mm512_set1_epi64(static_cast<long long>(c3));
                        ae3 = _mm512_xor_si512(ae3, _mm512_clmulepi64_epi128(vs, vc3, 0x00));
                        ao3 = _mm512_xor_si512(ao3, _mm512_clmulepi64_epi128(vs, vc3, 0x11));
                    }
                }
                _mm512_storeu_si512(out_ptrs[0] + off, wh3_reduce_gf64_512(ae0, ao0));
                if (m_out >= 2u) _mm512_storeu_si512(out_ptrs[1] + off, wh3_reduce_gf64_512(ae1, ao1));
                if (m_out >= 3u) _mm512_storeu_si512(out_ptrs[2] + off, wh3_reduce_gf64_512(ae2, ao2));
                if (m_out >= 4u) _mm512_storeu_si512(out_ptrs[3] + off, wh3_reduce_gf64_512(ae3, ao3));
            }
        } else if (m_out == 1u) {
            __m512i* ae0 = zbase;
            __m512i* ao0 = zbase + tile_v;
            uint8_t* dst0 = out_ptrs[0];
            for (size_t vb = vec_beg; vb < vec_end; vb += tile_v) {
                const size_t cnt = (vec_end - vb < tile_v) ? (vec_end - vb) : tile_v;
                const size_t byte_off = vb * 64u;
                for (size_t v = 0u; v < cnt; ++v) {
                    _mm512_store_si512(ae0 + v, _mm512_setzero_si512());
                    _mm512_store_si512(ao0 + v, _mm512_setzero_si512());
                }
                for (uint32_t j = 0u; j < k_total; ++j) {
                    const uint64_t c0 = beta_m_by_k[j];
                    if (c0 == 0ULL) continue;
                    const uint8_t* sp = in_ptrs[j] + byte_off;
                    if (c0 == 1ULL) {
                        for (size_t v = 0u; v < cnt; ++v) {
                            const __m512i vs = _mm512_loadu_si512(sp + v * 64u);
                            _mm512_store_si512(ae0 + v, _mm512_xor_si512(_mm512_load_si512(ae0 + v), _mm512_maskz_mov_epi64(0x55u, vs)));
                            _mm512_store_si512(ao0 + v, _mm512_xor_si512(_mm512_load_si512(ao0 + v), _mm512_bsrli_epi128(vs, 8)));
                        }
                    } else {
                        const __m512i vc0 = _mm512_set1_epi64(static_cast<long long>(c0));
                        for (size_t v = 0u; v < cnt; ++v) {
                            const __m512i vs = _mm512_loadu_si512(sp + v * 64u);
                            _mm512_store_si512(ae0 + v, _mm512_xor_si512(_mm512_load_si512(ae0 + v), _mm512_clmulepi64_epi128(vs, vc0, 0x00)));
                            _mm512_store_si512(ao0 + v, _mm512_xor_si512(_mm512_load_si512(ao0 + v), _mm512_clmulepi64_epi128(vs, vc0, 0x11)));
                        }
                    }
                }
                for (size_t v = 0u; v < cnt; ++v) {
                    _mm512_storeu_si512(dst0 + byte_off + v * 64u, wh3_reduce_gf64_512(_mm512_load_si512(ae0 + v), _mm512_load_si512(ao0 + v)));
                }
            }
        } else if (m_out == 2u) {
            __m512i* ae0 = zbase;
            __m512i* ao0 = ae0 + tile_v;
            __m512i* ae1 = ao0 + tile_v;
            __m512i* ao1 = ae1 + tile_v;
            const uint64_t* b0 = beta_m_by_k;
            const uint64_t* b1 = beta_m_by_k + k_total;
            for (size_t vb = vec_beg; vb < vec_end; vb += tile_v) {
                const size_t cnt = (vec_end - vb < tile_v) ? (vec_end - vb) : tile_v;
                const size_t byte_off = vb * 64u;
                for (size_t v = 0u; v < cnt; ++v) {
                    const __m512i z = _mm512_setzero_si512();
                    _mm512_store_si512(ae0 + v, z); _mm512_store_si512(ao0 + v, z);
                    _mm512_store_si512(ae1 + v, z); _mm512_store_si512(ao1 + v, z);
                }
                for (uint32_t j = 0u; j < k_total; ++j) {
                    const uint64_t c0 = b0[j], c1 = b1[j];
                    if ((c0 | c1) == 0ULL) continue;
                    const __m512i vc0 = _mm512_set1_epi64(static_cast<long long>(c0));
                    const __m512i vc1 = _mm512_set1_epi64(static_cast<long long>(c1));
                    const uint8_t* sp = in_ptrs[j] + byte_off;
                    for (size_t v = 0u; v < cnt; ++v) {
                        const __m512i vs = _mm512_loadu_si512(sp + v * 64u);
                        _mm512_store_si512(ae0 + v, _mm512_xor_si512(_mm512_load_si512(ae0 + v), _mm512_clmulepi64_epi128(vs, vc0, 0x00)));
                        _mm512_store_si512(ao0 + v, _mm512_xor_si512(_mm512_load_si512(ao0 + v), _mm512_clmulepi64_epi128(vs, vc0, 0x11)));
                        _mm512_store_si512(ae1 + v, _mm512_xor_si512(_mm512_load_si512(ae1 + v), _mm512_clmulepi64_epi128(vs, vc1, 0x00)));
                        _mm512_store_si512(ao1 + v, _mm512_xor_si512(_mm512_load_si512(ao1 + v), _mm512_clmulepi64_epi128(vs, vc1, 0x11)));
                    }
                }
                for (size_t v = 0u; v < cnt; ++v) {
                    _mm512_storeu_si512(out_ptrs[0] + byte_off + v * 64u, wh3_reduce_gf64_512(_mm512_load_si512(ae0 + v), _mm512_load_si512(ao0 + v)));
                    _mm512_storeu_si512(out_ptrs[1] + byte_off + v * 64u, wh3_reduce_gf64_512(_mm512_load_si512(ae1 + v), _mm512_load_si512(ao1 + v)));
                }
            }
        } else if (m_out == 3u) {
            __m512i* ae0 = zbase;
            __m512i* ao0 = ae0 + tile_v;
            __m512i* ae1 = ao0 + tile_v;
            __m512i* ao1 = ae1 + tile_v;
            __m512i* ae2 = ao1 + tile_v;
            __m512i* ao2 = ae2 + tile_v;
            const uint64_t* b0 = beta_m_by_k;
            const uint64_t* b1 = b0 + k_total;
            const uint64_t* b2 = b1 + k_total;
            for (size_t vb = vec_beg; vb < vec_end; vb += tile_v) {
                const size_t cnt = (vec_end - vb < tile_v) ? (vec_end - vb) : tile_v;
                const size_t byte_off = vb * 64u;
                for (size_t v = 0u; v < cnt; ++v) {
                    const __m512i z = _mm512_setzero_si512();
                    _mm512_store_si512(ae0 + v, z); _mm512_store_si512(ao0 + v, z);
                    _mm512_store_si512(ae1 + v, z); _mm512_store_si512(ao1 + v, z);
                    _mm512_store_si512(ae2 + v, z); _mm512_store_si512(ao2 + v, z);
                }
                for (uint32_t j = 0u; j < k_total; ++j) {
                    const uint64_t c0 = b0[j], c1 = b1[j], c2 = b2[j];
                    if ((c0 | c1 | c2) == 0ULL) continue;
                    const __m512i vc0 = _mm512_set1_epi64(static_cast<long long>(c0));
                    const __m512i vc1 = _mm512_set1_epi64(static_cast<long long>(c1));
                    const __m512i vc2 = _mm512_set1_epi64(static_cast<long long>(c2));
                    const uint8_t* sp = in_ptrs[j] + byte_off;
                    for (size_t v = 0u; v < cnt; ++v) {
                        const __m512i vs = _mm512_loadu_si512(sp + v * 64u);
                        _mm512_store_si512(ae0 + v, _mm512_xor_si512(_mm512_load_si512(ae0 + v), _mm512_clmulepi64_epi128(vs, vc0, 0x00)));
                        _mm512_store_si512(ao0 + v, _mm512_xor_si512(_mm512_load_si512(ao0 + v), _mm512_clmulepi64_epi128(vs, vc0, 0x11)));
                        _mm512_store_si512(ae1 + v, _mm512_xor_si512(_mm512_load_si512(ae1 + v), _mm512_clmulepi64_epi128(vs, vc1, 0x00)));
                        _mm512_store_si512(ao1 + v, _mm512_xor_si512(_mm512_load_si512(ao1 + v), _mm512_clmulepi64_epi128(vs, vc1, 0x11)));
                        _mm512_store_si512(ae2 + v, _mm512_xor_si512(_mm512_load_si512(ae2 + v), _mm512_clmulepi64_epi128(vs, vc2, 0x00)));
                        _mm512_store_si512(ao2 + v, _mm512_xor_si512(_mm512_load_si512(ao2 + v), _mm512_clmulepi64_epi128(vs, vc2, 0x11)));
                    }
                }
                for (size_t v = 0u; v < cnt; ++v) {
                    _mm512_storeu_si512(out_ptrs[0] + byte_off + v * 64u, wh3_reduce_gf64_512(_mm512_load_si512(ae0 + v), _mm512_load_si512(ao0 + v)));
                    _mm512_storeu_si512(out_ptrs[1] + byte_off + v * 64u, wh3_reduce_gf64_512(_mm512_load_si512(ae1 + v), _mm512_load_si512(ao1 + v)));
                    _mm512_storeu_si512(out_ptrs[2] + byte_off + v * 64u, wh3_reduce_gf64_512(_mm512_load_si512(ae2 + v), _mm512_load_si512(ao2 + v)));
                }
            }
        } else {
            __m512i* ae0 = zbase;
            __m512i* ao0 = ae0 + tile_v;
            __m512i* ae1 = ao0 + tile_v;
            __m512i* ao1 = ae1 + tile_v;
            __m512i* ae2 = ao1 + tile_v;
            __m512i* ao2 = ae2 + tile_v;
            __m512i* ae3 = ao2 + tile_v;
            __m512i* ao3 = ae3 + tile_v;
            const uint64_t* b0 = beta_m_by_k;
            const uint64_t* b1 = b0 + k_total;
            const uint64_t* b2 = b1 + k_total;
            const uint64_t* b3 = b2 + k_total;
            for (size_t vb = vec_beg; vb < vec_end; vb += tile_v) {
                const size_t cnt = (vec_end - vb < tile_v) ? (vec_end - vb) : tile_v;
                const size_t byte_off = vb * 64u;
                for (size_t v = 0u; v < cnt; ++v) {
                    const __m512i z = _mm512_setzero_si512();
                    _mm512_store_si512(ae0 + v, z); _mm512_store_si512(ao0 + v, z);
                    _mm512_store_si512(ae1 + v, z); _mm512_store_si512(ao1 + v, z);
                    _mm512_store_si512(ae2 + v, z); _mm512_store_si512(ao2 + v, z);
                    _mm512_store_si512(ae3 + v, z); _mm512_store_si512(ao3 + v, z);
                }
                for (uint32_t j = 0u; j < k_total; ++j) {
                    const uint64_t c0 = b0[j], c1 = b1[j], c2 = b2[j], c3 = b3[j];
                    if ((c0 | c1 | c2 | c3) == 0ULL) continue;
                    const __m512i vc0 = _mm512_set1_epi64(static_cast<long long>(c0));
                    const __m512i vc1 = _mm512_set1_epi64(static_cast<long long>(c1));
                    const __m512i vc2 = _mm512_set1_epi64(static_cast<long long>(c2));
                    const __m512i vc3 = _mm512_set1_epi64(static_cast<long long>(c3));
                    const uint8_t* sp = in_ptrs[j] + byte_off;
                    for (size_t v = 0u; v < cnt; ++v) {
                        const __m512i vs = _mm512_loadu_si512(sp + v * 64u);
                        _mm512_store_si512(ae0 + v, _mm512_xor_si512(_mm512_load_si512(ae0 + v), _mm512_clmulepi64_epi128(vs, vc0, 0x00)));
                        _mm512_store_si512(ao0 + v, _mm512_xor_si512(_mm512_load_si512(ao0 + v), _mm512_clmulepi64_epi128(vs, vc0, 0x11)));
                        _mm512_store_si512(ae1 + v, _mm512_xor_si512(_mm512_load_si512(ae1 + v), _mm512_clmulepi64_epi128(vs, vc1, 0x00)));
                        _mm512_store_si512(ao1 + v, _mm512_xor_si512(_mm512_load_si512(ao1 + v), _mm512_clmulepi64_epi128(vs, vc1, 0x11)));
                        _mm512_store_si512(ae2 + v, _mm512_xor_si512(_mm512_load_si512(ae2 + v), _mm512_clmulepi64_epi128(vs, vc2, 0x00)));
                        _mm512_store_si512(ao2 + v, _mm512_xor_si512(_mm512_load_si512(ao2 + v), _mm512_clmulepi64_epi128(vs, vc2, 0x11)));
                        _mm512_store_si512(ae3 + v, _mm512_xor_si512(_mm512_load_si512(ae3 + v), _mm512_clmulepi64_epi128(vs, vc3, 0x00)));
                        _mm512_store_si512(ao3 + v, _mm512_xor_si512(_mm512_load_si512(ao3 + v), _mm512_clmulepi64_epi128(vs, vc3, 0x11)));
                    }
                }
                for (size_t v = 0u; v < cnt; ++v) {
                    _mm512_storeu_si512(out_ptrs[0] + byte_off + v * 64u, wh3_reduce_gf64_512(_mm512_load_si512(ae0 + v), _mm512_load_si512(ao0 + v)));
                    _mm512_storeu_si512(out_ptrs[1] + byte_off + v * 64u, wh3_reduce_gf64_512(_mm512_load_si512(ae1 + v), _mm512_load_si512(ao1 + v)));
                    _mm512_storeu_si512(out_ptrs[2] + byte_off + v * 64u, wh3_reduce_gf64_512(_mm512_load_si512(ae2 + v), _mm512_load_si512(ao2 + v)));
                    _mm512_storeu_si512(out_ptrs[3] + byte_off + v * 64u, wh3_reduce_gf64_512(_mm512_load_si512(ae3 + v), _mm512_load_si512(ao3 + v)));
                }
            }
        }
    }

    if (tail_lanes > 0u) {
        const __mmask8 lmask = static_cast<__mmask8>((1u << tail_lanes) - 1u);
        const size_t off = vec_end * 64u;
        __m512i ae0 = _mm512_setzero_si512(), ao0 = _mm512_setzero_si512();
        __m512i ae1 = _mm512_setzero_si512(), ao1 = _mm512_setzero_si512();
        __m512i ae2 = _mm512_setzero_si512(), ao2 = _mm512_setzero_si512();
        __m512i ae3 = _mm512_setzero_si512(), ao3 = _mm512_setzero_si512();
        for (uint32_t j = 0u; j < k_total; ++j) {
            const uint64_t c0 = beta_m_by_k[j];
            const uint64_t c1 = (m_out >= 2u) ? beta_m_by_k[k_total + j] : 0ULL;
            const uint64_t c2 = (m_out >= 3u) ? beta_m_by_k[2u * k_total + j] : 0ULL;
            const uint64_t c3 = (m_out >= 4u) ? beta_m_by_k[3u * k_total + j] : 0ULL;
            if ((c0 | c1 | c2 | c3) == 0ULL) continue;
            const __m512i vs = _mm512_maskz_loadu_epi64(lmask, in_ptrs[j] + off);
            if (c0 != 0ULL) {
                const __m512i vc0 = _mm512_set1_epi64(static_cast<long long>(c0));
                ae0 = _mm512_xor_si512(ae0, _mm512_clmulepi64_epi128(vs, vc0, 0x00));
                ao0 = _mm512_xor_si512(ao0, _mm512_clmulepi64_epi128(vs, vc0, 0x11));
            }
            if (m_out >= 2u && c1 != 0ULL) {
                const __m512i vc1 = _mm512_set1_epi64(static_cast<long long>(c1));
                ae1 = _mm512_xor_si512(ae1, _mm512_clmulepi64_epi128(vs, vc1, 0x00));
                ao1 = _mm512_xor_si512(ao1, _mm512_clmulepi64_epi128(vs, vc1, 0x11));
            }
            if (m_out >= 3u && c2 != 0ULL) {
                const __m512i vc2 = _mm512_set1_epi64(static_cast<long long>(c2));
                ae2 = _mm512_xor_si512(ae2, _mm512_clmulepi64_epi128(vs, vc2, 0x00));
                ao2 = _mm512_xor_si512(ao2, _mm512_clmulepi64_epi128(vs, vc2, 0x11));
            }
            if (m_out >= 4u && c3 != 0ULL) {
                const __m512i vc3 = _mm512_set1_epi64(static_cast<long long>(c3));
                ae3 = _mm512_xor_si512(ae3, _mm512_clmulepi64_epi128(vs, vc3, 0x00));
                ao3 = _mm512_xor_si512(ao3, _mm512_clmulepi64_epi128(vs, vc3, 0x11));
            }
        }
        _mm512_mask_storeu_epi64(out_ptrs[0] + off, lmask, wh3_reduce_gf64_512(ae0, ao0));
        if (m_out >= 2u) _mm512_mask_storeu_epi64(out_ptrs[1] + off, lmask, wh3_reduce_gf64_512(ae1, ao1));
        if (m_out >= 3u) _mm512_mask_storeu_epi64(out_ptrs[2] + off, lmask, wh3_reduce_gf64_512(ae2, ao2));
        if (m_out >= 4u) _mm512_mask_storeu_epi64(out_ptrs[3] + off, lmask, wh3_reduce_gf64_512(ae3, ao3));
    }
}

const Wh3KernelTable* get_wh3_kernels_avx512_gfni() noexcept {
    return &kAvx512GfniTable;
}

#if defined(WH3_TEST_HOOKS)
const Wh3IsaTestHooks* get_wh3_test_hooks_avx512_gfni() noexcept {
    return &kAvx512GfniTestHooks;
}
#endif

}  // namespace v3
}  // namespace wirehair

#if defined(WH3_AVX512G_CLANG_ATTR_PUSHED)
#pragma clang attribute pop
#undef WH3_AVX512G_CLANG_ATTR_PUSHED
#endif

#endif  // x86_64
