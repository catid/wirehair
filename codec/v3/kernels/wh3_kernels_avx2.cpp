// Copyright (c) 2026 Christopher A. Taylor.  All rights reserved.
// BSD-3-Clause License.
//
// Plain AVX2 + 128-bit PCLMULQDQ (ZERO EVEX, ZERO GFNI, ZERO 256/512-bit VPCLMULQDQ, ZERO POPCNT)
// leaf kernels for Wirehair V3 Pure-Binary + 48-Row GF(2^64) (0x1B) Matrix-Pencil Codec.
//
// Invariants:
//   - VEX.256 only: ZERO EVEX/AVX-512, ZERO GFNI (`vgf2p8*`), ZERO 256/512-bit `vpclmulqdq %ymm/%zmm`.
//   - 256-bit `vpshufb` 4-bit nibble LUTs for 8x8 GF(2) bit-panels (2x4-YMM 128B register tiling).
//   - 8x 128-bit `_mm_clmulepi64_si128` + 256-bit `vpshufb` 0x1B reduction (1 PCLMUL/lane).
//   - Always full 64-byte (2 x YMM) strips; unconditional fused 3-bucket scatter across all chk_blk.
//   - Null-safe `input_ptrs[row] == nullptr`; 0 weak/COMDAT symbols; 0 .init_array / __cxa_guard.

#include "wh3_kernels.hpp"
#include "wirehair/wirehair_v3.h"

#if (defined(__x86_64__) || defined(_M_X64)) && !defined(_M_ARM64EC) && !defined(__arm64ec__)

#include <cstring>
#include <immintrin.h>

#if defined(__clang__) && (!defined(__AVX2__) || !defined(__PCLMUL__))
#define WH3_AVX2_CLANG_ATTR_PUSHED 1
#pragma clang attribute push(__attribute__((target("avx2,pclmul"))), apply_to=function)
#endif

#include "wh3_emit_prefetch.hpp"
#include "wh3_direct_four_x86.hpp"

#if defined(_MSC_VER)
#include <intrin.h>
#define WH3_AVX2_NOINLINE __declspec(noinline)
#elif defined(__GNUC__) || defined(__clang__)
#define WH3_AVX2_NOINLINE __attribute__((noinline))
#else
#define WH3_AVX2_NOINLINE
#endif

namespace wirehair {
namespace v3 {

namespace {

inline constexpr uint64_t kMask48 = (uint64_t{1u} << 48u) - 1u;

template <typename ColIdx>
inline constexpr ColIdx col_sentinel() noexcept {
    return static_cast<ColIdx>(~ColIdx{0u});
}

inline uint32_t ctz64_fast(uint64_t x) noexcept {
#if defined(_MSC_VER) && defined(_M_X64)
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
    return 32u + static_cast<uint32_t>(idx);
#else
    return static_cast<uint32_t>(__builtin_ctzll(x));
#endif
}

inline uint32_t parity64_fast(uint64_t x) noexcept {
    x ^= x >> 32u;
    x ^= x >> 16u;
    x ^= x >> 8u;
    x ^= x >> 4u;
    return static_cast<uint32_t>((0x6996u >> (x & 0xFu)) & 1u);
}

struct Strip64 {
    __m256i lo;
    __m256i hi;
};

inline Strip64 strip64_zero() noexcept {
    const __m256i z = _mm256_setzero_si256();
    return {z, z};
}

inline Strip64 strip64_loadu(const uint8_t* p) noexcept {
    return {
        _mm256_loadu_si256(reinterpret_cast<const __m256i*>(p)),
        _mm256_loadu_si256(reinterpret_cast<const __m256i*>(p + 32u))
    };
}

inline void strip64_storeu(uint8_t* p, Strip64 v) noexcept {
    _mm256_storeu_si256(reinterpret_cast<__m256i*>(p), v.lo);
    _mm256_storeu_si256(reinterpret_cast<__m256i*>(p + 32u), v.hi);
}

inline Strip64 strip64_xor(Strip64 a, Strip64 b) noexcept {
    return {_mm256_xor_si256(a.lo, b.lo), _mm256_xor_si256(a.hi, b.hi)};
}

inline Strip64 strip64_or(Strip64 a, Strip64 b) noexcept {
    return {_mm256_or_si256(a.lo, b.lo), _mm256_or_si256(a.hi, b.hi)};
}

inline bool strip64_is_zero(Strip64 a) noexcept {
    const __m256i o = _mm256_or_si256(a.lo, a.hi);
    return _mm256_testz_si256(o, o) != 0;
}

inline Strip64 load_strip_len(const uint8_t* src, size_t strip_len) noexcept {
    if (strip_len == 64u) {
        return strip64_loadu(src);
    }
    alignas(32) uint8_t tmp[64] = {};
    if (strip_len > 0u) {
        std::memcpy(tmp, src, strip_len);
    }
    return strip64_loadu(tmp);
}

inline void store_strip_len(uint8_t* dst, Strip64 v, size_t strip_len) noexcept {
    if (strip_len == 64u) {
        strip64_storeu(dst, v);
        return;
    }
    if (strip_len > 0u) {
        alignas(32) uint8_t tmp[64];
        strip64_storeu(tmp, v);
        std::memcpy(dst, tmp, strip_len);
    }
}

template <typename Inputs>
inline Strip64 load_rhs_64(Inputs input_ptrs,
                           uint32_t pkt_count,
                           uint32_t row,
                           size_t off,
                           size_t strip_len) noexcept {
    if (row < pkt_count) {
        const uint8_t* src = input_ptrs[row];
        if (src != nullptr) {
            return load_strip_len(src + off, strip_len);
        }
    }
    return strip64_zero();
}

// ============================================================================
// 1. Row & 64B Payload Primitives
// ============================================================================

void avx2_xor_row(uint8_t* dst, const uint8_t* src, size_t bytes) noexcept {
    size_t i = 0u;
    for (; i + 64u <= bytes; i += 64u) {
        const __m256i a0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst + i));
        const __m256i b0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(src + i));
        const __m256i a1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst + i + 32u));
        const __m256i b1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(src + i + 32u));
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i), _mm256_xor_si256(a0, b0));
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i + 32u), _mm256_xor_si256(a1, b1));
    }
    for (; i + 32u <= bytes; i += 32u) {
        const __m256i a = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst + i));
        const __m256i b = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(src + i));
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i), _mm256_xor_si256(a, b));
    }
    for (; i + 16u <= bytes; i += 16u) {
        const __m128i a = _mm_loadu_si128(reinterpret_cast<const __m128i*>(dst + i));
        const __m128i b = _mm_loadu_si128(reinterpret_cast<const __m128i*>(src + i));
        _mm_storeu_si128(reinterpret_cast<__m128i*>(dst + i), _mm_xor_si128(a, b));
    }
    for (; i < bytes; ++i) dst[i] ^= src[i];
}

void avx2_xor_row_copy(uint8_t* dst, const uint8_t* a, const uint8_t* b, size_t bytes) noexcept {
    size_t i = 0u;
    for (; i + 64u <= bytes; i += 64u) {
        const __m256i va0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(a + i));
        const __m256i vb0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(b + i));
        const __m256i va1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(a + i + 32u));
        const __m256i vb1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(b + i + 32u));
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i), _mm256_xor_si256(va0, vb0));
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i + 32u), _mm256_xor_si256(va1, vb1));
    }
    for (; i + 32u <= bytes; i += 32u) {
        const __m256i va = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(a + i));
        const __m256i vb = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(b + i));
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i), _mm256_xor_si256(va, vb));
    }
    for (; i + 16u <= bytes; i += 16u) {
        const __m128i va = _mm_loadu_si128(reinterpret_cast<const __m128i*>(a + i));
        const __m128i vb = _mm_loadu_si128(reinterpret_cast<const __m128i*>(b + i));
        _mm_storeu_si128(reinterpret_cast<__m128i*>(dst + i), _mm_xor_si128(va, vb));
    }
    for (; i < bytes; ++i) dst[i] = static_cast<uint8_t>(a[i] ^ b[i]);
}

void avx2_xor_64(uint8_t* dst64, const uint8_t* src64) noexcept {
    strip64_storeu(dst64, strip64_xor(strip64_loadu(dst64), strip64_loadu(src64)));
}

uint64_t avx2_or_reduce_64(const uint8_t* src64) noexcept {
    return strip64_is_zero(strip64_loadu(src64)) ? 0u : 1u;
}

// ============================================================================
// 2. 8x64 Bit-Transpose & 256-bit vpshufb Nibble-LUT Panel Matvec
// ============================================================================

inline void avx2_transpose_8x32_half(uint8_t* base) noexcept {
    const __m256i m55 = _mm256_set1_epi8(0x55);
    const __m256i m33 = _mm256_set1_epi8(0x33);
    const __m256i m0F = _mm256_set1_epi8(0x0F);

    __m256i r0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(base + 0u * 64u));
    __m256i r1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(base + 1u * 64u));
    __m256i r2 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(base + 2u * 64u));
    __m256i r3 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(base + 3u * 64u));
    __m256i r4 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(base + 4u * 64u));
    __m256i r5 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(base + 5u * 64u));
    __m256i r6 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(base + 6u * 64u));
    __m256i r7 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(base + 7u * 64u));

    auto swap_stage = [](__m256i& a, __m256i& b, __m256i mask, int sh) noexcept {
        const __m256i t = _mm256_and_si256(_mm256_xor_si256(_mm256_srli_epi16(a, sh), b), mask);
        b = _mm256_xor_si256(b, t);
        a = _mm256_xor_si256(a, _mm256_slli_epi16(t, sh));
#if defined(__GNUC__) && !defined(__clang__)
        // Keep each final pair together so GCC does not spill the shifted masks.
        if (sh == 4) __asm__("" : "+x"(a), "+x"(b));
#endif
    };

    swap_stage(r0, r1, m55, 1); swap_stage(r2, r3, m55, 1);
    swap_stage(r4, r5, m55, 1); swap_stage(r6, r7, m55, 1);

    swap_stage(r0, r2, m33, 2); swap_stage(r1, r3, m33, 2);
    swap_stage(r4, r6, m33, 2); swap_stage(r5, r7, m33, 2);

    swap_stage(r0, r4, m0F, 4); swap_stage(r1, r5, m0F, 4);
    swap_stage(r2, r6, m0F, 4); swap_stage(r3, r7, m0F, 4);

    _mm256_storeu_si256(reinterpret_cast<__m256i*>(base + 0u * 64u), r0);
    _mm256_storeu_si256(reinterpret_cast<__m256i*>(base + 1u * 64u), r1);
    _mm256_storeu_si256(reinterpret_cast<__m256i*>(base + 2u * 64u), r2);
    _mm256_storeu_si256(reinterpret_cast<__m256i*>(base + 3u * 64u), r3);
    _mm256_storeu_si256(reinterpret_cast<__m256i*>(base + 4u * 64u), r4);
    _mm256_storeu_si256(reinterpret_cast<__m256i*>(base + 5u * 64u), r5);
    _mm256_storeu_si256(reinterpret_cast<__m256i*>(base + 6u * 64u), r6);
    _mm256_storeu_si256(reinterpret_cast<__m256i*>(base + 7u * 64u), r7);
}

inline void avx2_transpose_8x64_inline(uint8_t* rows_8x64) noexcept {
    avx2_transpose_8x32_half(rows_8x64);
    avx2_transpose_8x32_half(rows_8x64 + 32u);
}

WH3_AVX2_NOINLINE void avx2_transpose_8x64_blocks(uint8_t* base, uint32_t n_blk) noexcept {
    for (uint32_t b = 0u; b < n_blk; ++b) {
        avx2_transpose_8x64_inline(base + static_cast<size_t>(b) * 512u);
    }
}

void avx2_transpose_8x64(uint8_t* rows_8x64) noexcept {
    avx2_transpose_8x64_inline(rows_8x64);
}

inline __m128i build_nibble_lut16(uint8_t c0, uint8_t c1, uint8_t c2, uint8_t c3) noexcept {
    const uint64_t b01 = (static_cast<uint64_t>(c0) << 8u) |
                         (static_cast<uint64_t>(c1) << 16u) |
                         (static_cast<uint64_t>(static_cast<uint8_t>(c0 ^ c1)) << 24u);
    const uint64_t l0 = b01 | ((b01 ^ (static_cast<uint64_t>(c2) * 0x01010101ULL)) << 32u);
    const uint64_t l1 = l0 ^ (static_cast<uint64_t>(c3) * 0x0101010101010101ULL);
    return _mm_set_epi64x(static_cast<long long>(l1), static_cast<long long>(l0));
}

inline void avx2_affine_lut32(uint64_t mat, uint8_t* dst32) noexcept {
    uint64_t x = ((mat & 0x00000000000000FFULL) << 56u) |
                 ((mat & 0x000000000000FF00ULL) << 40u) |
                 ((mat & 0x0000000000FF0000ULL) << 24u) |
                 ((mat & 0x00000000FF000000ULL) <<  8u) |
                 ((mat & 0x000000FF00000000ULL) >>  8u) |
                 ((mat & 0x0000FF0000000000ULL) >> 24u) |
                 ((mat & 0x00FF000000000000ULL) >> 40u) |
                 ((mat & 0xFF00000000000000ULL) >> 56u);
    uint64_t t = (x ^ (x >> 7u)) & 0x00AA00AA00AA00AAULL;
    x = x ^ t ^ (t << 7u);
    t = (x ^ (x >> 14u)) & 0x0000CCCC0000CCCCULL;
    x = x ^ t ^ (t << 14u);
    t = (x ^ (x >> 28u)) & 0x00000000F0F0F0F0ULL;
    x = x ^ t ^ (t << 28u);

    const __m128i lo128 = build_nibble_lut16(static_cast<uint8_t>(x),
                                             static_cast<uint8_t>(x >> 8u),
                                             static_cast<uint8_t>(x >> 16u),
                                             static_cast<uint8_t>(x >> 24u));
    const __m128i hi128 = build_nibble_lut16(static_cast<uint8_t>(x >> 32u),
                                             static_cast<uint8_t>(x >> 40u),
                                             static_cast<uint8_t>(x >> 48u),
                                             static_cast<uint8_t>(x >> 56u));
    _mm_storeu_si128(reinterpret_cast<__m128i*>(dst32), lo128);
    _mm_storeu_si128(reinterpret_cast<__m128i*>(dst32 + 16u), hi128);
}

inline void avx2_load_lut32(const uint8_t* cell32, __m256i& tlo, __m256i& thi) noexcept {
    tlo = _mm256_broadcastsi128_si256(_mm_loadu_si128(reinterpret_cast<const __m128i*>(cell32)));
    thi = _mm256_broadcastsi128_si256(_mm_loadu_si128(reinterpret_cast<const __m128i*>(cell32 + 16u)));
}

// OPT-05 / WH3-OPT-3 + P2A-P1-01 + S7-OPT-04: 2x output-block x 4-YMM (128B) register tiling.
// When UseLut32 == false, builds each 32B LUT ONCE into an L1D-hot 1,024 B B_J=16 tile.
// When UseLut32 == true, streams all in_blocks in a single accumulator pass (512 B dst traffic/blk).
template <bool UseLut32>
WH3_AVX2_NOINLINE void avx2_panel_matvec_t(uint8_t* dst_transposed,
                                           const uint8_t* src_transposed,
                                           const uint64_t* gfni_blocks,
                                           const uint8_t* lut32,
                                           uint32_t out_blocks,
                                           uint32_t in_blocks,
                                           bool accumulate_dst) noexcept {
    if (out_blocks == 0u) return;
    if (in_blocks == 0u) {
        if (!accumulate_dst) {
            std::memset(dst_transposed, 0, static_cast<size_t>(out_blocks) * 512u);
        }
        return;
    }
    const __m256i m0F = _mm256_set1_epi8(0x0F);
    alignas(32) uint8_t lut_tile[UseLut32 ? 32u : (2u * 16u * 32u)];
    const uint32_t bj_step = UseLut32 ? in_blocks : 16u;

    uint32_t bi = 0u;
    for (; bi + 1u < out_blocks; bi += 2u) {
        uint8_t* dst0 = dst_transposed + static_cast<size_t>(bi) * 512u;
        uint8_t* dst1 = dst0 + 512u;
        const uint64_t* row0 = gfni_blocks + static_cast<size_t>(bi) * in_blocks;
        const uint64_t* row1 = row0 + in_blocks;
        const uint8_t* lrow0 = UseLut32 ? (lut32 + static_cast<size_t>(bi) * in_blocks * 32u) : nullptr;
        const uint8_t* lrow1 = UseLut32 ? (lrow0 + static_cast<size_t>(in_blocks) * 32u) : nullptr;

        for (uint32_t bj0 = 0u; bj0 < in_blocks; bj0 += bj_step) {
            const uint32_t jb = ((in_blocks - bj0) >= bj_step) ? bj_step : (in_blocks - bj0);
            const bool load_dst = accumulate_dst || (bj0 > 0u);
            if constexpr (!UseLut32) {
                for (uint32_t j = 0u; j < jb; ++j) {
                    const uint64_t m0 = row0[bj0 + j];
                    const uint64_t m1 = row1[bj0 + j];
                    if (m0 != 0u) avx2_affine_lut32(m0, lut_tile + static_cast<size_t>(j) * 32u);
                    if (m1 != 0u) avx2_affine_lut32(m1, lut_tile + static_cast<size_t>(16u + j) * 32u);
                }
            }
            const uint8_t* lt0 = UseLut32 ? (lrow0 + static_cast<size_t>(bj0) * 32u) : lut_tile;
            const uint8_t* lt1 = UseLut32 ? (lrow1 + static_cast<size_t>(bj0) * 32u) : (lut_tile + 16u * 32u);

            for (size_t off_b = 0u; off_b < 512u; off_b += 128u) {
                __m256i a0, a1, a2, a3, b0, b1, b2, b3;
                if (load_dst) {
                    a0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst0 + off_b + 0u));
                    a1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst0 + off_b + 32u));
                    a2 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst0 + off_b + 64u));
                    a3 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst0 + off_b + 96u));
                    b0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst1 + off_b + 0u));
                    b1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst1 + off_b + 32u));
                    b2 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst1 + off_b + 64u));
                    b3 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst1 + off_b + 96u));
                } else {
                    const __m256i z = _mm256_setzero_si256();
                    a0 = z; a1 = z; a2 = z; a3 = z;
                    b0 = z; b1 = z; b2 = z; b3 = z;
                }
                for (uint32_t j = 0u; j < jb; ++j) {
                    const uint64_t m0 = row0[bj0 + j];
                    const uint64_t m1 = row1[bj0 + j];
                    if (m0 != 0u && m1 != 0u) {
                        const uint8_t* sb = src_transposed + static_cast<size_t>(bj0 + j) * 512u + off_b;
                        __m256i tlo0, thi0, tlo1, thi1;
                        avx2_load_lut32(lt0 + static_cast<size_t>(j) * 32u, tlo0, thi0);
                        avx2_load_lut32(lt1 + static_cast<size_t>(j) * 32u, tlo1, thi1);
                        auto step_pair = [&](__m256i& accA, __m256i& accB, size_t d) noexcept {
                            const __m256i v  = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sb + d));
                            const __m256i lo = _mm256_and_si256(v, m0F);
                            const __m256i hi = _mm256_and_si256(_mm256_srli_epi16(v, 4), m0F);
                            accA = _mm256_xor_si256(accA, _mm256_shuffle_epi8(tlo0, lo));
                            accB = _mm256_xor_si256(accB, _mm256_shuffle_epi8(tlo1, lo));
#if defined(__GNUC__)
                            // Finish both low nibbles before starting the high pair. This
                            // keeps the full 2x4 tile in the 16 available vector registers.
                            __asm__("" : "+x"(accA), "+x"(accB));
#endif
                            accA = _mm256_xor_si256(accA, _mm256_shuffle_epi8(thi0, hi));
                            accB = _mm256_xor_si256(accB, _mm256_shuffle_epi8(thi1, hi));
                        };
                        step_pair(a0, b0, 0u);  step_pair(a1, b1, 32u);
                        step_pair(a2, b2, 64u); step_pair(a3, b3, 96u);
                    } else if (m0 != 0u) {
                        const uint8_t* sb = src_transposed + static_cast<size_t>(bj0 + j) * 512u + off_b;
                        __m256i tlo0, thi0;
                        avx2_load_lut32(lt0 + static_cast<size_t>(j) * 32u, tlo0, thi0);
                        auto step_one = [&](__m256i& accA, size_t d) noexcept {
                            const __m256i v  = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sb + d));
                            const __m256i lo = _mm256_and_si256(v, m0F);
                            const __m256i hi = _mm256_and_si256(_mm256_srli_epi16(v, 4), m0F);
                            accA = _mm256_xor_si256(accA, _mm256_xor_si256(_mm256_shuffle_epi8(tlo0, lo),
                                                                           _mm256_shuffle_epi8(thi0, hi)));
                        };
                        step_one(a0, 0u); step_one(a1, 32u); step_one(a2, 64u); step_one(a3, 96u);
                    } else if (m1 != 0u) {
                        const uint8_t* sb = src_transposed + static_cast<size_t>(bj0 + j) * 512u + off_b;
                        __m256i tlo1, thi1;
                        avx2_load_lut32(lt1 + static_cast<size_t>(j) * 32u, tlo1, thi1);
                        auto step_one = [&](__m256i& accB, size_t d) noexcept {
                            const __m256i v  = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sb + d));
                            const __m256i lo = _mm256_and_si256(v, m0F);
                            const __m256i hi = _mm256_and_si256(_mm256_srli_epi16(v, 4), m0F);
                            accB = _mm256_xor_si256(accB, _mm256_xor_si256(_mm256_shuffle_epi8(tlo1, lo),
                                                                           _mm256_shuffle_epi8(thi1, hi)));
                        };
                        step_one(b0, 0u); step_one(b1, 32u); step_one(b2, 64u); step_one(b3, 96u);
                    }
                }
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst0 + off_b + 0u),  a0);
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst0 + off_b + 32u), a1);
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst0 + off_b + 64u), a2);
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst0 + off_b + 96u), a3);
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst1 + off_b + 0u),  b0);
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst1 + off_b + 32u), b1);
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst1 + off_b + 64u), b2);
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst1 + off_b + 96u), b3);
            }
        }
    }
    if (bi < out_blocks) {
        uint8_t* dst_blk = dst_transposed + static_cast<size_t>(bi) * 512u;
        const uint64_t* row_mats = gfni_blocks + static_cast<size_t>(bi) * in_blocks;
        const uint8_t* lrow = UseLut32 ? (lut32 + static_cast<size_t>(bi) * in_blocks * 32u) : nullptr;
        for (uint32_t bj0 = 0u; bj0 < in_blocks; bj0 += bj_step) {
            const uint32_t jb = ((in_blocks - bj0) >= bj_step) ? bj_step : (in_blocks - bj0);
            const bool load_dst = accumulate_dst || (bj0 > 0u);
            if constexpr (!UseLut32) {
                for (uint32_t j = 0u; j < jb; ++j) {
                    const uint64_t m = row_mats[bj0 + j];
                    if (m != 0u) avx2_affine_lut32(m, lut_tile + static_cast<size_t>(j) * 32u);
                }
            }
            const uint8_t* lt = UseLut32 ? (lrow + static_cast<size_t>(bj0) * 32u) : lut_tile;
            for (size_t off_b = 0u; off_b < 512u; off_b += 256u) {
                __m256i a0, a1, a2, a3, a4, a5, a6, a7;
                if (load_dst) {
                    a0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst_blk + off_b + 0u));
                    a1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst_blk + off_b + 32u));
                    a2 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst_blk + off_b + 64u));
                    a3 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst_blk + off_b + 96u));
                    a4 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst_blk + off_b + 128u));
                    a5 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst_blk + off_b + 160u));
                    a6 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst_blk + off_b + 192u));
                    a7 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst_blk + off_b + 224u));
                } else {
                    const __m256i z = _mm256_setzero_si256();
                    a0 = z; a1 = z; a2 = z; a3 = z; a4 = z; a5 = z; a6 = z; a7 = z;
                }
                for (uint32_t j = 0u; j < jb; ++j) {
                    if (row_mats[bj0 + j] == 0u) continue;
                    const uint8_t* sb = src_transposed + static_cast<size_t>(bj0 + j) * 512u + off_b;
                    __m256i tlo, thi;
                    avx2_load_lut32(lt + static_cast<size_t>(j) * 32u, tlo, thi);
                    auto step = [&](__m256i& acc, size_t d) noexcept {
                        const __m256i v  = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sb + d));
                        const __m256i lo = _mm256_and_si256(v, m0F);
                        const __m256i hi = _mm256_and_si256(_mm256_srli_epi16(v, 4), m0F);
                        acc = _mm256_xor_si256(acc, _mm256_xor_si256(_mm256_shuffle_epi8(tlo, lo),
                                                                     _mm256_shuffle_epi8(thi, hi)));
                    };
                    step(a0, 0u);   step(a1, 32u);  step(a2, 64u);  step(a3, 96u);
                    step(a4, 128u); step(a5, 160u); step(a6, 192u); step(a7, 224u);
                }
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst_blk + off_b + 0u), a0);
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst_blk + off_b + 32u), a1);
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst_blk + off_b + 64u), a2);
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst_blk + off_b + 96u), a3);
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst_blk + off_b + 128u), a4);
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst_blk + off_b + 160u), a5);
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst_blk + off_b + 192u), a6);
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst_blk + off_b + 224u), a7);
            }
        }
    }
}

inline void avx2_panel_matvec_impl(uint8_t* dst_transposed,
                                   const uint8_t* src_transposed,
                                   const uint64_t* gfni_blocks,
                                   uint32_t out_blocks,
                                   uint32_t in_blocks,
                                   bool accumulate_dst,
                                   const uint8_t* lut32 = nullptr) noexcept {
    if (lut32 != nullptr) {
        avx2_panel_matvec_t<true>(dst_transposed, src_transposed, gfni_blocks, lut32, out_blocks, in_blocks, accumulate_dst);
    } else {
        avx2_panel_matvec_t<false>(dst_transposed, src_transposed, gfni_blocks, nullptr, out_blocks, in_blocks, accumulate_dst);
    }
}

// S7-OPT-05: Reuse 16-cell (512 B) LUT tile across both 256 B output slices (2 -> 1 LUT builds!).
WH3_AVX2_NOINLINE bool avx2_panel_check_zero(const uint8_t* src_transposed,
                                             const uint64_t* gfni_blocks,
                                             uint32_t out_blocks,
                                             uint32_t in_blocks) noexcept {
    const __m256i m0F = _mm256_set1_epi8(0x0F);
    const __m256i vz = _mm256_setzero_si256();
    alignas(32) uint8_t lut_tile[16u * 32u];
    const uint32_t cached = (in_blocks < 16u) ? in_blocks : 16u;
    for (uint32_t bi = 0u; bi < out_blocks; ++bi) {
        const uint64_t* row_mats = gfni_blocks + static_cast<size_t>(bi) * in_blocks;
        for (uint32_t bj = 0u; bj < cached; ++bj) {
            if (row_mats[bj] != 0u) avx2_affine_lut32(row_mats[bj], lut_tile + static_cast<size_t>(bj) * 32u);
        }
        for (size_t off_b = 0u; off_b < 512u; off_b += 256u) {
            __m256i a0 = vz, a1 = vz, a2 = vz, a3 = vz, a4 = vz, a5 = vz, a6 = vz, a7 = vz;
            for (uint32_t bj = 0u; bj < in_blocks; ++bj) {
                const uint64_t m = row_mats[bj];
                if (m == 0u) continue;
                const uint8_t* sb = src_transposed + static_cast<size_t>(bj) * 512u + off_b;
                __m256i tlo, thi;
                if (bj < cached) {
                    avx2_load_lut32(lut_tile + static_cast<size_t>(bj) * 32u, tlo, thi);
                } else {
                    alignas(32) uint8_t cell32[32];
                    avx2_affine_lut32(m, cell32);
                    avx2_load_lut32(cell32, tlo, thi);
                }
                auto step = [&](__m256i& acc, size_t d) noexcept {
                    const __m256i v  = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sb + d));
                    const __m256i lo = _mm256_and_si256(v, m0F);
                    const __m256i hi = _mm256_and_si256(_mm256_srli_epi16(v, 4), m0F);
                    acc = _mm256_xor_si256(acc, _mm256_xor_si256(_mm256_shuffle_epi8(tlo, lo),
                                                                 _mm256_shuffle_epi8(thi, hi)));
                };
                step(a0, 0u);   step(a1, 32u);  step(a2, 64u);  step(a3, 96u);
                step(a4, 128u); step(a5, 160u); step(a6, 192u); step(a7, 224u);
            }
            const __m256i o0 = _mm256_or_si256(_mm256_or_si256(a0, a1), _mm256_or_si256(a2, a3));
            const __m256i o1 = _mm256_or_si256(_mm256_or_si256(a4, a5), _mm256_or_si256(a6, a7));
            const __m256i err = _mm256_or_si256(o0, o1);
            if (_mm256_testz_si256(err, err) == 0) return false;
        }
    }
    return true;
}

void avx2_panel_matvec_64(uint8_t* dst_transposed, const uint8_t* src_transposed,
                          const uint64_t* gfni_blocks, uint32_t out_blocks,
                          uint32_t in_blocks) noexcept {
    avx2_panel_matvec_impl(dst_transposed, src_transposed, gfni_blocks, out_blocks, in_blocks, false);
}

void avx2_panel_matvec_xor_64(uint8_t* dst_transposed, const uint8_t* src_transposed,
                              const uint64_t* gfni_blocks, uint32_t out_blocks,
                              uint32_t in_blocks) noexcept {
    avx2_panel_matvec_impl(dst_transposed, src_transposed, gfni_blocks, out_blocks, in_blocks, true);
}

// ============================================================================
// 3. GF(2^64) Arithmetic (0x1B) — 128-bit PCLMULQDQ (1 CLMUL/lane + 8-entry VPSHUFB)
// ============================================================================

inline __m256i avx2_gf64_xt_256(__m256i x, __m256i vzero, __m256i v1b) noexcept {
    const __m256i sign_mask = _mm256_cmpgt_epi64(vzero, x);
    return _mm256_xor_si256(_mm256_slli_epi64(x, 1), _mm256_and_si256(sign_mask, v1b));
}

inline Strip64 avx2_gf64_xt_strip(Strip64 x, __m256i vzero, __m256i v1b) noexcept {
    return {avx2_gf64_xt_256(x.lo, vzero, v1b), avx2_gf64_xt_256(x.hi, vzero, v1b)};
}

// 8x 128-bit PCLMULQDQ + 256-bit 0x1B = (1+x)(1+x^3) shift-XOR reduction (ZERO 256/512-bit VPCLMULQDQ!)
inline __m256i avx2_gf64_mul_256(__m256i a, __m128i vb, __m256i vlut_d) noexcept {
    const __m128i s0 = _mm256_castsi256_si128(a);
    const __m128i s1 = _mm256_extracti128_si256(a, 1);
    const __m128i p00 = _mm_clmulepi64_si128(s0, vb, 0x00);
    const __m128i p01 = _mm_clmulepi64_si128(s0, vb, 0x01);
    const __m128i p10 = _mm_clmulepi64_si128(s1, vb, 0x00);
    const __m128i p11 = _mm_clmulepi64_si128(s1, vb, 0x01);
    const __m256i vL = _mm256_inserti128_si256(_mm256_castsi128_si256(_mm_unpacklo_epi64(p00, p01)),
                                               _mm_unpacklo_epi64(p10, p11), 1);
    const __m256i vH = _mm256_inserti128_si256(_mm256_castsi128_si256(_mm_unpackhi_epi64(p00, p01)),
                                               _mm_unpackhi_epi64(p10, p11), 1);
    const __m256i vQ    = _mm256_xor_si256(vH, _mm256_add_epi64(vH, vH));
    const __m256i vD    = _mm256_srli_epi64(vH, 60);
    const __m256i vCorr = _mm256_shuffle_epi8(vlut_d, vD);
    return _mm256_xor_si256(_mm256_xor_si256(vL, vCorr),
                            _mm256_xor_si256(vQ, _mm256_slli_epi64(vQ, 3)));
}

inline Strip64 avx2_gf64_mul_strip(Strip64 a, uint64_t b) noexcept {
    const __m128i vb     = _mm_set1_epi64x(static_cast<long long>(b));
    const __m256i vlut_d = _mm256_broadcastsi128_si256(
        _mm_setr_epi8(0x00, 0x1B, 0x2D, 0x36, 0x5A, 0x41, 0x77, 0x6C,
                      0, 0, 0, 0, 0, 0, 0, 0));
    return {
        avx2_gf64_mul_256(a.lo, vb, vlut_d),
        avx2_gf64_mul_256(a.hi, vb, vlut_d)
    };
}

void avx2_gf64_mul_64(uint8_t* dst64, const uint8_t* src64, uint64_t b) noexcept {
    strip64_storeu(dst64, avx2_gf64_mul_strip(strip64_loadu(src64), b));
}

void avx2_gf64_xt_64(uint8_t* dst64, const uint8_t* src64) noexcept {
    const __m256i vz = _mm256_setzero_si256();
    const __m256i v1b = _mm256_set1_epi64x(0x1B);
    strip64_storeu(dst64, avx2_gf64_xt_strip(strip64_loadu(src64), vz, v1b));
}

void avx2_gf64_xt_xor_64(uint8_t* dst64, const uint8_t* src64) noexcept {
    const __m256i vz = _mm256_setzero_si256();
    const __m256i v1b = _mm256_set1_epi64x(0x1B);
    strip64_storeu(dst64, strip64_xor(avx2_gf64_xt_strip(strip64_loadu(dst64), vz, v1b), strip64_loadu(src64)));
}

void avx2_gf64_xor_xt_64(uint8_t* dst64, const uint8_t* src64) noexcept {
    const __m256i vz = _mm256_setzero_si256();
    const __m256i v1b = _mm256_set1_epi64x(0x1B);
    strip64_storeu(dst64, strip64_xor(strip64_loadu(dst64), avx2_gf64_xt_strip(strip64_loadu(src64), vz, v1b)));
}

// ============================================================================
// 4. 4-Wide AVX2 SipHash-2-4 & Retry-0 Support Sampler
// ============================================================================

inline __m256i avx2_rotl64(__m256i v, int r) noexcept {
    return _mm256_or_si256(_mm256_slli_epi64(v, r), _mm256_srli_epi64(v, 64 - r));
}

inline void avx2_sipround(__m256i& v0, __m256i& v1, __m256i& v2, __m256i& v3, __m256i rot16) noexcept {
    v0 = _mm256_add_epi64(v0, v1);
    v1 = avx2_rotl64(v1, 13);
    v1 = _mm256_xor_si256(v1, v0);
    v0 = _mm256_shuffle_epi32(v0, 0xB1);
    v2 = _mm256_add_epi64(v2, v3);
    v3 = _mm256_shuffle_epi8(v3, rot16);
    v3 = _mm256_xor_si256(v3, v2);
    v0 = _mm256_add_epi64(v0, v3);
    v3 = avx2_rotl64(v3, 21);
    v3 = _mm256_xor_si256(v3, v0);
    v2 = _mm256_add_epi64(v2, v1);
    v1 = avx2_rotl64(v1, 17);
    v1 = _mm256_xor_si256(v1, v2);
    v2 = _mm256_shuffle_epi32(v2, 0xB1);
}

inline __m256i avx2_siphash_4(__m256i iv0, __m256i iv1, __m256i iv2, __m256i iv3,
                              __m256i vb, __m256i vff, __m256i rot16, __m256i m) noexcept {
#if defined(__GNUC__) && !defined(__clang__)
    // Keep the four initial vectors in registers through the batch loop.
    __asm__("" : "+x"(iv0), "+x"(iv1), "+x"(iv2), "+x"(iv3));
#endif
    __m256i v0 = iv0, v1 = iv1, v2 = iv2, v3 = _mm256_xor_si256(iv3, m);
    avx2_sipround(v0, v1, v2, v3, rot16);
    avx2_sipround(v0, v1, v2, v3, rot16);
    v0 = _mm256_xor_si256(v0, m);
    v3 = _mm256_xor_si256(v3, vb);
    avx2_sipround(v0, v1, v2, v3, rot16);
    avx2_sipround(v0, v1, v2, v3, rot16);
    v0 = _mm256_xor_si256(v0, vb);
    v2 = _mm256_xor_si256(v2, vff);
    avx2_sipround(v0, v1, v2, v3, rot16);
    avx2_sipround(v0, v1, v2, v3, rot16);
    avx2_sipround(v0, v1, v2, v3, rot16);
    avx2_sipround(v0, v1, v2, v3, rot16);
    return _mm256_xor_si256(_mm256_xor_si256(v0, v1), _mm256_xor_si256(v2, v3));
}

inline __m256i avx2_rot16_mask() noexcept {
    return _mm256_broadcastsi128_si256(
        _mm_setr_epi8(6, 7, 0, 1, 2, 3, 4, 5, 14, 15, 8, 9, 10, 11, 12, 13));
}

void avx2_siphash24_batch(uint64_t k0, uint64_t k1, const uint64_t* msgs,
                          uint64_t* out, size_t count) noexcept {
    const __m256i iv0   = _mm256_set1_epi64x(static_cast<long long>(k0 ^ 0x736f6d6570736575ULL));
    const __m256i iv1   = _mm256_set1_epi64x(static_cast<long long>(k1 ^ 0x646f72616e646f6dULL));
    const __m256i iv2   = _mm256_set1_epi64x(static_cast<long long>(k0 ^ 0x6c7967656e657261ULL));
    const __m256i iv3   = _mm256_set1_epi64x(static_cast<long long>(k1 ^ 0x7465646279746573ULL));
    const __m256i vb    = _mm256_set1_epi64x(static_cast<long long>(uint64_t{8u} << 56u));
    const __m256i vff   = _mm256_set1_epi64x(0xFFLL);
    const __m256i rot16 = avx2_rot16_mask();

    size_t i = 0u;
    for (; i + 4u <= count; i += 4u) {
        const __m256i m = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(msgs + i));
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(out + i), avx2_siphash_4(iv0, iv1, iv2, iv3, vb, vff, rot16, m));
    }
    if (i < count) {
        const __m256i mask = _mm256_cmpgt_epi64(_mm256_set1_epi64x(static_cast<long long>(count - i)),
                                                _mm256_set_epi64x(3, 2, 1, 0));
        const __m256i vm = _mm256_maskload_epi64(reinterpret_cast<const long long*>(msgs + i), mask);
        _mm256_maskstore_epi64(reinterpret_cast<long long*>(out + i), mask,
                               avx2_siphash_4(iv0, iv1, iv2, iv3, vb, vff, rot16, vm));
    }
}

void avx2_siphash24_counter_batch(uint64_t k0, uint64_t k1, uint64_t ctr_start,
                                  uint64_t* out, size_t count) noexcept {
    const __m256i iv0   = _mm256_set1_epi64x(static_cast<long long>(k0 ^ 0x736f6d6570736575ULL));
    const __m256i iv1   = _mm256_set1_epi64x(static_cast<long long>(k1 ^ 0x646f72616e646f6dULL));
    const __m256i iv2   = _mm256_set1_epi64x(static_cast<long long>(k0 ^ 0x6c7967656e657261ULL));
    const __m256i iv3   = _mm256_set1_epi64x(static_cast<long long>(k1 ^ 0x7465646279746573ULL));
    const __m256i vb    = _mm256_set1_epi64x(static_cast<long long>(uint64_t{8u} << 56u));
    const __m256i vff   = _mm256_set1_epi64x(0xFFLL);
    const __m256i rot16 = avx2_rot16_mask();
    const __m256i vinc  = _mm256_set1_epi64x(4LL);
    __m256i vm = _mm256_add_epi64(_mm256_set1_epi64x(static_cast<long long>(ctr_start)),
                                  _mm256_set_epi64x(3LL, 2LL, 1LL, 0LL));

    for (size_t i = 0u; i < count; i += 4u) {
        const __m256i values = avx2_siphash_4(iv0, iv1, iv2, iv3, vb, vff, rot16, vm);
        if (count - i < 4u) {
            const __m256i mask = _mm256_cmpgt_epi64(_mm256_set1_epi64x(static_cast<long long>(count - i)),
                                                    _mm256_set_epi64x(3, 2, 1, 0));
            _mm256_maskstore_epi64(reinterpret_cast<long long*>(out + i), mask, values);
            break;
        }
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(out + i), values);
        vm = _mm256_add_epi64(vm, vinc);
    }
}

inline bool avx2_support_rule_valid(const Wh3SupportRule* rule) noexcept {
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
void avx2_sample_pc_support_retry0_impl(uint64_t sup_k0, uint64_t sup_k1,
                                        const Wh3SupportRule* rule,
                                        const uint32_t* pkt_ids,
                                        uint32_t id_base,
                                        size_t count,
                                        ColIdx* out_supp,
                                        uint32_t* out_reject_indices,
                                        size_t* out_reject_count) noexcept {
    if (!avx2_support_rule_valid(rule)) {
        for (size_t i = 0u; i < count; ++i) {
            out_reject_indices[i] = static_cast<uint32_t>(i);
        }
        *out_reject_count = count;
        return;
    }
    const uint32_t a = rule->a;
    const uint32_t p = rule->p;
    const uint32_t draw_w = rule->draw_w;
    const uint32_t max_supp_deg = rule->max_supp_deg;
    const uint64_t w_pow = uint64_t{1u} << draw_w;
    const uint64_t w_mask = w_pow - 1u;

    uint64_t th_a[6] = {};
    uint64_t th_p[6] = {};
    for (uint32_t t = 0u; t < 6u; ++t) th_a[t] = (a > t) ? (w_pow % static_cast<uint64_t>(a - t)) : 0u;
    for (uint32_t t = 0u; t < 6u; ++t) th_p[t] = (p > t) ? (w_pow % static_cast<uint64_t>(p - t)) : 0u;

    const __m256i iv0   = _mm256_set1_epi64x(static_cast<long long>(sup_k0 ^ 0x736f6d6570736575ULL));
    const __m256i iv1   = _mm256_set1_epi64x(static_cast<long long>(sup_k1 ^ 0x646f72616e646f6dULL));
    const __m256i iv2   = _mm256_set1_epi64x(static_cast<long long>(sup_k0 ^ 0x6c7967656e657261ULL));
    const __m256i iv3   = _mm256_set1_epi64x(static_cast<long long>(sup_k1 ^ 0x7465646279746573ULL));
    const __m256i vb    = _mm256_set1_epi64x(static_cast<long long>(uint64_t{8u} << 56u));
    const __m256i vff   = _mm256_set1_epi64x(0xFFLL);
    const __m256i rot16 = avx2_rot16_mask();
    const __m256i vhi_bit = _mm256_set1_epi64x(static_cast<long long>(uint64_t{1u} << 32u));
    const __m128i vramp32 = _mm_setr_epi32(0, 1, 2, 3);

    const uint32_t sel_t0 = rule->sel_t0;
    const uint32_t sel_t1 = rule->sel_t1;
    const uint32_t d0_a = rule->d0_a, d0_p = rule->d0_p;
    const uint32_t d1_a = rule->d1_a, d1_p = rule->d1_p;
    const uint32_t d2_a = rule->d2_a;
    const uint32_t bases[2] = {0u, a};
    const uint32_t pops[2]  = {a, p};
    size_t rej_cnt = 0u;
    alignas(32) uint64_t lo_arr[4];
    alignas(32) uint64_t hi_arr[4];

    size_t i = 0u;
    while (i < count) {
        const size_t n_batch = ((count - i) >= 4u) ? 4u : (count - i);
        __m256i mids;
        if (pkt_ids != nullptr) {
            if (n_batch == 4u) {
                mids = _mm256_cvtepu32_epi64(_mm_loadu_si128(reinterpret_cast<const __m128i*>(pkt_ids + i)));
            } else {
                // Avoid a variable-size memcpy call with the batch state live.
                mids = _mm256_setr_epi64x(pkt_ids[i], n_batch > 1u ? pkt_ids[i + 1u] : 0u,
                                          n_batch > 2u ? pkt_ids[i + 2u] : 0u, 0);
            }
        } else {
            const __m128i vbase32 = _mm_set1_epi32(static_cast<int>(id_base + static_cast<uint32_t>(i)));
            mids = _mm256_cvtepu32_epi64(_mm_add_epi32(vbase32, vramp32));
        }

        const __m256i vlo = avx2_siphash_4(iv0, iv1, iv2, iv3, vb, vff, rot16, mids);
        const __m256i vhi = avx2_siphash_4(iv0, iv1, iv2, iv3, vb, vff, rot16, _mm256_or_si256(mids, vhi_bit));
        _mm256_store_si256(reinterpret_cast<__m256i*>(lo_arr), vlo);
        _mm256_store_si256(reinterpret_cast<__m256i*>(hi_arr), vhi);

        for (size_t lane = 0u; lane < n_batch; ++lane) {
            const uint64_t lo = lo_arr[lane];
            const uint64_t hi = hi_arr[lane];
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

void avx2_sample_pc_support_retry0_u16(uint64_t sup_k0, uint64_t sup_k1, const Wh3SupportRule* rule,
                                       const uint32_t* pkt_ids, uint32_t id_base, size_t count,
                                       uint16_t* out_supp, uint32_t* out_reject_indices,
                                       size_t* out_reject_count) noexcept {
    avx2_sample_pc_support_retry0_impl<uint16_t>(
        sup_k0, sup_k1, rule, pkt_ids, id_base, count, out_supp, out_reject_indices, out_reject_count);
}

void avx2_sample_pc_support_retry0_u32(uint64_t sup_k0, uint64_t sup_k1, const Wh3SupportRule* rule,
                                       const uint32_t* pkt_ids, uint32_t id_base, size_t count,
                                       uint32_t* out_supp, uint32_t* out_reject_indices,
                                       size_t* out_reject_count) noexcept {
    avx2_sample_pc_support_retry0_impl<uint32_t>(
        sup_k0, sup_k1, rule, pkt_ids, id_base, count, out_supp, out_reject_indices, out_reject_count);
}

// ============================================================================
// 5. Slabbed Symbolic F & H, M4RI RREF, Reverse Tag Prop & Krylov Pencil
// ============================================================================

template <typename ColIdx>
inline void avx2_get_plan_row(const Wh3SparseStripPlanT<ColIdx>& plan,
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

inline void avx2_xor_u64_words(uint64_t* dst, const uint64_t* src, uint32_t words) noexcept {
    uint32_t w = 0u;
    for (; w + 4u <= words; w += 4u) {
        const __m256i a = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst + w));
        const __m256i b = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(src + w));
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + w), _mm256_xor_si256(a, b));
    }
    for (; w < words; ++w) dst[w] ^= src[w];
}

inline void avx2_xor_copy_u64_words(uint64_t* dst, const uint64_t* a, const uint64_t* b, uint32_t words) noexcept {
    uint32_t w = 0u;
    for (; w + 4u <= words; w += 4u) {
        const __m256i va = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(a + w));
        const __m256i vb = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(b + w));
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + w), _mm256_xor_si256(va, vb));
    }
    for (; w < words; ++w) dst[w] = a[w] ^ b[w];
}

struct SlabOps1 {
    using V = uint64_t;
    static constexpr size_t kWords = 1u;
    static inline V zero() noexcept { return 0u; }
    static inline V ld(const uint64_t* p) noexcept { return *p; }
    static inline void st(uint64_t* p, V v) noexcept { *p = v; }
    static inline V xor2(V a, V b) noexcept { return a ^ b; }
};
struct SlabOps2 {
    using V = __m128i;
    static constexpr size_t kWords = 2u;
    static inline V zero() noexcept { return _mm_setzero_si128(); }
    static inline V ld(const uint64_t* p) noexcept { return _mm_loadu_si128(reinterpret_cast<const __m128i*>(p)); }
    static inline void st(uint64_t* p, V v) noexcept { _mm_storeu_si128(reinterpret_cast<__m128i*>(p), v); }
    static inline V xor2(V a, V b) noexcept { return _mm_xor_si128(a, b); }
};
struct SlabOps4 {
    using V = __m256i;
    static constexpr size_t kWords = 4u;
    static inline V zero() noexcept { return _mm256_setzero_si256(); }
    static inline V ld(const uint64_t* p) noexcept { return _mm256_loadu_si256(reinterpret_cast<const __m256i*>(p)); }
    static inline void st(uint64_t* p, V v) noexcept { _mm256_storeu_si256(reinterpret_cast<__m256i*>(p), v); }
    static inline V xor2(V a, V b) noexcept { return _mm256_xor_si256(a, b); }
};
struct SlabOps8 {
    using V = Strip64;
    static constexpr size_t kWords = 8u;
    static inline V zero() noexcept { return strip64_zero(); }
    static inline V ld(const uint64_t* p) noexcept { return strip64_loadu(reinterpret_cast<const uint8_t*>(p)); }
    static inline void st(uint64_t* p, V v) noexcept { strip64_storeu(reinterpret_cast<uint8_t*>(p), v); }
    static inline V xor2(V a, V b) noexcept { return strip64_xor(a, b); }
};

template <typename ColIdx, typename Ops, uint32_t MaxDeg>
inline void avx2_symbolic_f_and_h_fast(const Wh3SparseStripPlanT<ColIdx>* plan,
                                       uint64_t* F_slab, uint64_t* H_aug,
                                       uint32_t w0, uint32_t u_words, uint32_t row_words) noexcept {
    using V = typename Ops::V;
    constexpr size_t kW = Ops::kWords;
    const uint32_t p0 = plan->p0, q = plan->q, pkt_count = plan->pkt_count;
    const ColIdx* C = plan->C;
    const ColIdx* O = plan->O;
    const ColIdx* rx = plan->rx_supp;
    const uint32_t* pre_off = plan->pre_offsets;
    const ColIdx* pre_cols = plan->pre_cols;

    // OPT-03: Overwrite every active pivot row directly (0 reads of prior F_slab[piv]!)
    for (uint32_t step = 0u; step < p0; ++step) {
        uint64_t* dst = F_slab + static_cast<size_t>(C[step]) * kW;
        const uint32_t row = static_cast<uint32_t>(O[step]);
        V acc;
        if (row < pkt_count) {
            const ColIdx* cs = rx + static_cast<size_t>(row) * MaxDeg;
            const V t01 = Ops::xor2(Ops::ld(F_slab + static_cast<size_t>(cs[0]) * kW),
                                    Ops::ld(F_slab + static_cast<size_t>(cs[1]) * kW));
            const V t23 = Ops::xor2(Ops::ld(F_slab + static_cast<size_t>(cs[2]) * kW),
                                    Ops::ld(F_slab + static_cast<size_t>(cs[3]) * kW));
            acc = Ops::xor2(t01, t23);
            if constexpr (MaxDeg == 6u) {
                if (cs[5] != col_sentinel<ColIdx>()) {
                    acc = Ops::xor2(acc, Ops::ld(F_slab + static_cast<size_t>(cs[4]) * kW));
                }
            }
        } else {
            const uint32_t pr = row - pkt_count;
            const uint32_t beg = pre_off[pr], end = pre_off[pr + 1u];
            acc = Ops::zero();
            if (end > beg + 1u) {
                const uint32_t last = end - 1u;
                acc = Ops::ld(F_slab + static_cast<size_t>(pre_cols[beg]) * kW);
                for (uint32_t idx = beg + 1u; idx < last; ++idx) {
                    acc = Ops::xor2(acc, Ops::ld(F_slab + static_cast<size_t>(pre_cols[idx]) * kW));
                }
            }
        }
        Ops::st(dst, acc);
    }
    for (uint32_t m_idx = 0u; m_idx < q; ++m_idx) {
        uint64_t* hrow = H_aug + static_cast<size_t>(m_idx) * row_words;
        uint64_t* hdst = hrow + w0;
        const uint32_t row = static_cast<uint32_t>(O[p0 + m_idx]);
        V acc;
        if (row < pkt_count) {
            const ColIdx* cs = rx + static_cast<size_t>(row) * MaxDeg;
            const V t01 = Ops::xor2(Ops::ld(F_slab + static_cast<size_t>(cs[0]) * kW),
                                    Ops::ld(F_slab + static_cast<size_t>(cs[1]) * kW));
            const V t23 = Ops::xor2(Ops::ld(F_slab + static_cast<size_t>(cs[2]) * kW),
                                    Ops::ld(F_slab + static_cast<size_t>(cs[3]) * kW));
            acc = Ops::xor2(Ops::xor2(t01, t23), Ops::ld(F_slab + static_cast<size_t>(cs[4]) * kW));
            if constexpr (MaxDeg == 6u) {
                if (cs[5] != col_sentinel<ColIdx>()) {
                    acc = Ops::xor2(acc, Ops::ld(F_slab + static_cast<size_t>(cs[5]) * kW));
                }
            }
        } else {
            const uint32_t pr = row - pkt_count;
            const uint32_t beg = pre_off[pr], end = pre_off[pr + 1u];
            acc = Ops::zero();
            if (beg < end) {
                acc = Ops::ld(F_slab + static_cast<size_t>(pre_cols[beg]) * kW);
                for (uint32_t idx = beg + 1u; idx < end; ++idx) {
                    acc = Ops::xor2(acc, Ops::ld(F_slab + static_cast<size_t>(pre_cols[idx]) * kW));
                }
            }
        }
        Ops::st(hdst, acc);
        if (w0 == 0u && row_words > u_words) {
            for (uint32_t w = u_words; w < row_words; ++w) hrow[w] = 0u;
            const uint32_t diag_w = u_words + (m_idx >> 6u);
            if (diag_w < row_words) hrow[diag_w] = uint64_t{1u} << (m_idx & 63u);
        }
    }
}

template <typename ColIdx>
void avx2_symbolic_f_and_h_impl(const Wh3SparseStripPlanT<ColIdx>* plan,
                                uint64_t* F_slab, uint64_t* H_aug,
                                uint32_t w0, uint32_t sw,
                                uint32_t u_words, uint32_t row_words) noexcept {
    if (plan->max_supp_deg == 5u || plan->max_supp_deg == 6u) {
        if (plan->max_supp_deg == 5u) {
            if (sw == 8u) { avx2_symbolic_f_and_h_fast<ColIdx, SlabOps8, 5u>(plan, F_slab, H_aug, w0, u_words, row_words); return; }
            if (sw == 4u) { avx2_symbolic_f_and_h_fast<ColIdx, SlabOps4, 5u>(plan, F_slab, H_aug, w0, u_words, row_words); return; }
            if (sw == 2u) { avx2_symbolic_f_and_h_fast<ColIdx, SlabOps2, 5u>(plan, F_slab, H_aug, w0, u_words, row_words); return; }
            if (sw == 1u) { avx2_symbolic_f_and_h_fast<ColIdx, SlabOps1, 5u>(plan, F_slab, H_aug, w0, u_words, row_words); return; }
        } else {
            if (sw == 8u) { avx2_symbolic_f_and_h_fast<ColIdx, SlabOps8, 6u>(plan, F_slab, H_aug, w0, u_words, row_words); return; }
            if (sw == 4u) { avx2_symbolic_f_and_h_fast<ColIdx, SlabOps4, 6u>(plan, F_slab, H_aug, w0, u_words, row_words); return; }
            if (sw == 2u) { avx2_symbolic_f_and_h_fast<ColIdx, SlabOps2, 6u>(plan, F_slab, H_aug, w0, u_words, row_words); return; }
            if (sw == 1u) { avx2_symbolic_f_and_h_fast<ColIdx, SlabOps1, 6u>(plan, F_slab, H_aug, w0, u_words, row_words); return; }
        }
    }
    const uint32_t p0 = plan->p0;
    const uint32_t q  = plan->q;

    // General sw overwrite-only path (OPT-03)
    for (uint32_t step = 0u; step < p0; ++step) {
        const ColIdx piv_col = plan->C[step];
        const uint32_t row = static_cast<uint32_t>(plan->O[step]);
        const ColIdx* rcols = nullptr;
        uint32_t rlen = 0u;
        avx2_get_plan_row(*plan, row, &rcols, &rlen);
        uint64_t* dst = F_slab + static_cast<size_t>(piv_col) * sw;
        const uint32_t non_piv = (rlen > 0u) ? (rlen - 1u) : 0u;
        if (non_piv == 0u) {
            std::memset(dst, 0, static_cast<size_t>(sw) * sizeof(uint64_t));
        } else if (non_piv == 1u) {
            std::memcpy(dst, F_slab + static_cast<size_t>(rcols[0]) * sw, static_cast<size_t>(sw) * sizeof(uint64_t));
        } else {
            avx2_xor_copy_u64_words(dst, F_slab + static_cast<size_t>(rcols[0]) * sw,
                                    F_slab + static_cast<size_t>(rcols[1]) * sw, sw);
            for (uint32_t t = 2u; t < non_piv; ++t) {
                avx2_xor_u64_words(dst, F_slab + static_cast<size_t>(rcols[t]) * sw, sw);
            }
        }
    }
    for (uint32_t m_idx = 0u; m_idx < q; ++m_idx) {
        const uint32_t row = static_cast<uint32_t>(plan->O[p0 + m_idx]);
        const ColIdx* rcols = nullptr;
        uint32_t rlen = 0u;
        avx2_get_plan_row(*plan, row, &rcols, &rlen);
        uint64_t* hrow = H_aug + static_cast<size_t>(m_idx) * row_words;
        uint64_t* hdst = hrow + w0;
        if (rlen == 0u) {
            std::memset(hdst, 0, static_cast<size_t>(sw) * sizeof(uint64_t));
        } else if (rlen == 1u) {
            std::memcpy(hdst, F_slab + static_cast<size_t>(rcols[0]) * sw, static_cast<size_t>(sw) * sizeof(uint64_t));
        } else {
            avx2_xor_copy_u64_words(hdst, F_slab + static_cast<size_t>(rcols[0]) * sw,
                                    F_slab + static_cast<size_t>(rcols[1]) * sw, sw);
            for (uint32_t t = 2u; t < rlen; ++t) {
                avx2_xor_u64_words(hdst, F_slab + static_cast<size_t>(rcols[t]) * sw, sw);
            }
        }
        if (w0 == 0u && row_words > u_words) {
            for (uint32_t w = u_words; w < row_words; ++w) hrow[w] = 0u;
            const uint32_t diag_w = u_words + (m_idx >> 6u);
            if (diag_w < row_words) hrow[diag_w] = uint64_t{1u} << (m_idx & 63u);
        }
    }
}

void avx2_symbolic_f_and_h_u16(const Wh3SparseStripPlanU16* plan, uint64_t* F_slab, uint64_t* H_aug,
                               uint32_t w0, uint32_t sw, uint32_t u_words, uint32_t row_words) noexcept {
    avx2_symbolic_f_and_h_impl<uint16_t>(plan, F_slab, H_aug, w0, sw, u_words, row_words);
}

void avx2_symbolic_f_and_h_u32(const Wh3SparseStripPlanU32* plan, uint64_t* F_slab, uint64_t* H_aug,
                               uint32_t w0, uint32_t sw, uint32_t u_words, uint32_t row_words) noexcept {
    avx2_symbolic_f_and_h_impl<uint32_t>(plan, F_slab, H_aug, w0, sw, u_words, row_words);
}

#if defined(__GNUC__) && !defined(__clang__)
// GCC otherwise packs lambda captures into YMM temporaries that spill across the outer loop.
__attribute__((optimize("no-tree-slp-vectorize")))
#endif
uint32_t avx2_m4ri_rref(uint64_t* H_aug, uint64_t* m4ri_tbl, uint32_t tbl_max_entries,
                        uint8_t* is_piv, uint16_t* piv_cols, uint32_t q, uint32_t u,
                        uint32_t row_words) noexcept {
    if (is_piv != nullptr && u > 0u) {
        std::memset(is_piv, 0, u);
    }
    if (q == 0u || u == 0u || tbl_max_entries < 2u || m4ri_tbl == nullptr) return 0u;
    // OPT-09 + P2-OPT-06b/c: Right-to-left 8-word (64 B) L1D-pinned column-strip tiling
    // (<= 16 KiB at k=8), w_start = col >> 6, and 4-entry Gray table build.
    const size_t tbl_cap_words = static_cast<size_t>(tbl_max_entries) * row_words;
    const uint32_t strip_w_cap = (row_words < 8u) ? row_words : 8u;
    const uint32_t tile_cap_entries = (strip_w_cap > 0u)
        ? static_cast<uint32_t>(tbl_cap_words / strip_w_cap) : tbl_max_entries;
    const uint32_t eff_entries = (tile_cap_entries > tbl_max_entries) ? tile_cap_entries : tbl_max_entries;

    uint32_t max_k = 1u;
    if (eff_entries >= 256u && q >= 896u)      max_k = 8u;
    else if (eff_entries >= 128u && q >= 384u) max_k = 7u;
    else if (eff_entries >= 64u && q >= 48u)   max_k = 6u;
    else if (eff_entries >= 32u && q >= 32u)   max_k = 5u;
    else if (eff_entries >= 16u)               max_k = 4u;
    else if (eff_entries >= 8u)                max_k = 3u;
    else if (eff_entries >= 4u)                max_k = 2u;

    uint32_t rank_r = 0u, col = 0u;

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
            for (uint32_t p = 0u; p < blk_cnt; ++p) {
                if ((H_aug[static_cast<size_t>(blk_row_start + p) * row_words + cw] & cb) != 0u) {
                    piv_col_bits |= (uint32_t{1u} << p);
                }
            }
            uint32_t piv = q;
            if (piv_col_bits == 0u) {
                for (uint32_t r = rank_r; r < q; ++r) {
                    if ((H_aug[static_cast<size_t>(r) * row_words + cw] & cb) != 0u) { piv = r; break; }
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
                    if (parity64_fast(H_aug[static_cast<size_t>(r) * row_words + cw] & same_word_mask) != 0u) {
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
                    if (bit_val != 0u) { piv = r; break; }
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
                for (uint32_t w = 0u; w < rem_w; ++w) { const uint64_t t = ra[w]; ra[w] = rb[w]; rb[w] = t; }
            }
            uint64_t* cur = H_aug + static_cast<size_t>(rank_r) * row_words;
            for (uint32_t p = 0u; p < blk_cnt; ++p) {
                const uint32_t pc = blk_cols[p];
                if ((cur[pc >> 6u] & (uint64_t{1u} << (pc & 63u))) != 0u) {
                    avx2_xor_u64_words(cur + w_start, H_aug + static_cast<size_t>(blk_row_start + p) * row_words + w_start, rem_w);
                }
            }
            for (uint32_t p = 0u; p < blk_cnt; ++p) {
                uint64_t* pr = H_aug + static_cast<size_t>(blk_row_start + p) * row_words;
                if ((pr[cw] & cb) != 0u) {
                    avx2_xor_u64_words(pr + w_start, cur + w_start, rem_w);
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
        const bool contig = (blk_cols[blk_cnt - 1u] == blk_cols[0] + blk_cnt - 1u) &&
                            ((blk_cols[0] >> 6u) == (blk_cols[blk_cnt - 1u] >> 6u));
        const uint32_t cw0 = blk_cols[0] >> 6u;
        const uint32_t cs0 = blk_cols[0] & 63u;
        const uint32_t kmask = tbl_sz - 1u;

        uint32_t cws[8] = {}, css[8] = {};
        const uint32_t nb = blk_cnt;
        if (!contig) {
#if defined(__clang__)
            // At most eight columns. Keep the shift mask out of the outer loop.
#pragma clang loop vectorize(disable) interleave(disable)
#endif
            for (uint32_t b = 0u; b < nb; ++b) { cws[b] = blk_cols[b] >> 6u; css[b] = blk_cols[b] & 63u; }
        }

        auto sweep_with = [&](uint32_t w_off, uint32_t stride_w, auto xor_acc_fn) noexcept {
            auto sweep_range = [&](uint32_t r_beg, uint32_t r_end) noexcept {
                if (contig) {
                    for (uint32_t r = r_beg; r < r_end; ++r) {
                        uint64_t* rr = H_aug + static_cast<size_t>(r) * row_words;
                        const uint32_t nib = static_cast<uint32_t>((rr[cw0] >> cs0) & kmask);
                        if (nib != 0u) xor_acc_fn(rr + w_off, m4ri_tbl + static_cast<size_t>(nib) * stride_w);
                    }
                } else {
                    for (uint32_t r = r_beg; r < r_end; ++r) {
                        uint64_t* rr = H_aug + static_cast<size_t>(r) * row_words;
                        uint32_t nib = 0u;
                        for (uint32_t b = 0u; b < nb; ++b) nib |= static_cast<uint32_t>((rr[cws[b]] >> css[b]) & 1u) << b;
                        if (nib != 0u) xor_acc_fn(rr + w_off, m4ri_tbl + static_cast<size_t>(nib) * stride_w);
                    }
                }
            };
            sweep_range(0u, blk_row_start);
            sweep_range(blk_row_end, q);
        };

        auto build_gray4 = [&](uint32_t w_off, uint32_t stride_w, auto zero_fn, auto ld_fn, auto st_fn, auto xor_fn) noexcept {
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

        auto run_strip_le8 = [&](uint32_t w_off, uint32_t cw_len) noexcept {
            if (cw_len == 1u) {
                build_gray4(w_off, 1u,
                    []() noexcept -> uint64_t { return 0u; },
                    [](const uint64_t* p) noexcept -> uint64_t { return p[0]; },
                    [](uint64_t* p, uint64_t v) noexcept { p[0] = v; },
                    [](uint64_t a, uint64_t b) noexcept -> uint64_t { return a ^ b; });
                sweep_with(w_off, 1u, [](uint64_t* d, const uint64_t* s) noexcept { d[0] ^= s[0]; });
            } else if (cw_len == 2u) {
                build_gray4(w_off, 2u,
                    []() noexcept -> __m128i { return _mm_setzero_si128(); },
                    [](const uint64_t* p) noexcept -> __m128i { return _mm_loadu_si128(reinterpret_cast<const __m128i*>(p)); },
                    [](uint64_t* p, __m128i v) noexcept { _mm_storeu_si128(reinterpret_cast<__m128i*>(p), v); },
                    [](__m128i a, __m128i b) noexcept -> __m128i { return _mm_xor_si128(a, b); });
                sweep_with(w_off, 2u, [](uint64_t* d, const uint64_t* s) noexcept {
                    _mm_storeu_si128(reinterpret_cast<__m128i*>(d),
                                     _mm_xor_si128(_mm_loadu_si128(reinterpret_cast<const __m128i*>(d)),
                                                   _mm_loadu_si128(reinterpret_cast<const __m128i*>(s))));
                });
            } else if (cw_len == 3u) {
                __m128i p0 = _mm_setzero_si128();
                uint64_t p2 = 0u;
                _mm_storeu_si128(reinterpret_cast<__m128i*>(m4ri_tbl), p0);
                m4ri_tbl[2] = 0u;
                for (uint32_t idx = 1u; idx < tbl_sz; ++idx) {
                    const uint32_t cur_g = idx ^ (idx >> 1u);
                    const uint32_t bit = ctz64_fast(idx);
                    const uint64_t* pr = H_aug + static_cast<size_t>(blk_row_start + bit) * row_words + w_off;
                    p0 = _mm_xor_si128(p0, _mm_loadu_si128(reinterpret_cast<const __m128i*>(pr)));
                    p2 ^= pr[2];
                    uint64_t* dt = m4ri_tbl + static_cast<size_t>(cur_g) * 3u;
                    _mm_storeu_si128(reinterpret_cast<__m128i*>(dt), p0);
                    dt[2] = p2;
                }
                sweep_with(w_off, 3u, [](uint64_t* d, const uint64_t* s) noexcept {
                    _mm_storeu_si128(reinterpret_cast<__m128i*>(d),
                                     _mm_xor_si128(_mm_loadu_si128(reinterpret_cast<const __m128i*>(d)),
                                                   _mm_loadu_si128(reinterpret_cast<const __m128i*>(s))));
                    d[2] ^= s[2];
                });
            } else if (cw_len == 4u) {
                build_gray4(w_off, 4u,
                    []() noexcept -> __m256i { return _mm256_setzero_si256(); },
                    [](const uint64_t* p) noexcept -> __m256i { return _mm256_loadu_si256(reinterpret_cast<const __m256i*>(p)); },
                    [](uint64_t* p, __m256i v) noexcept { _mm256_storeu_si256(reinterpret_cast<__m256i*>(p), v); },
                    [](__m256i a, __m256i b) noexcept -> __m256i { return _mm256_xor_si256(a, b); });
                sweep_with(w_off, 4u, [](uint64_t* d, const uint64_t* s) noexcept {
                    _mm256_storeu_si256(reinterpret_cast<__m256i*>(d),
                                        _mm256_xor_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(d)),
                                                         _mm256_loadu_si256(reinterpret_cast<const __m256i*>(s))));
                });
            } else if (cw_len == 8u) {
                build_gray4(w_off, 8u,
                    []() noexcept -> Strip64 { return strip64_zero(); },
                    [](const uint64_t* p) noexcept -> Strip64 { return strip64_loadu(reinterpret_cast<const uint8_t*>(p)); },
                    [](uint64_t* p, Strip64 v) noexcept { strip64_storeu(reinterpret_cast<uint8_t*>(p), v); },
                    [](Strip64 a, Strip64 b) noexcept -> Strip64 { return strip64_xor(a, b); });
                sweep_with(w_off, 8u, [](uint64_t* d, const uint64_t* s) noexcept {
                    _mm256_storeu_si256(reinterpret_cast<__m256i*>(d),
                                        _mm256_xor_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(d)),
                                                         _mm256_loadu_si256(reinterpret_cast<const __m256i*>(s))));
                    _mm256_storeu_si256(reinterpret_cast<__m256i*>(d + 4u),
                                        _mm256_xor_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(d + 4u)),
                                                         _mm256_loadu_si256(reinterpret_cast<const __m256i*>(s + 4u))));
                });
            } else {
                std::memset(m4ri_tbl, 0, static_cast<size_t>(cw_len) * sizeof(uint64_t));
                uint32_t prev_g = 0u;
                for (uint32_t idx = 1u; idx < tbl_sz; ++idx) {
                    const uint32_t cur_g = idx ^ (idx >> 1u);
                    const uint32_t bit = ctz64_fast(idx);
                    avx2_xor_copy_u64_words(m4ri_tbl + static_cast<size_t>(cur_g) * cw_len,
                                            m4ri_tbl + static_cast<size_t>(prev_g) * cw_len,
                                            H_aug + static_cast<size_t>(blk_row_start + bit) * row_words + w_off, cw_len);
                    prev_g = cur_g;
                }
                sweep_with(w_off, cw_len, [cw_len](uint64_t* d, const uint64_t* s) noexcept {
                    avx2_xor_u64_words(d, s, cw_len);
                });
            }
        };

        if (rem_w <= 8u) {
            run_strip_le8(w_start, rem_w);
        } else if ((blk_cols[blk_cnt - 1u] >> 6u) < w_start + 8u &&
                   static_cast<size_t>(tbl_sz) * 8u <= tbl_cap_words) {
            const uint32_t last_tw = ((rem_w - 1u) / 8u) * 8u;
            for (uint32_t tw_rev = last_tw + 8u; tw_rev > 0u; tw_rev -= 8u) {
                const uint32_t tw = tw_rev - 8u;
                const uint32_t cw_len = ((rem_w - tw) >= 8u) ? 8u : (rem_w - tw);
                run_strip_le8(w_start + tw, cw_len);
            }
        } else {
            std::memset(m4ri_tbl, 0, static_cast<size_t>(rem_w) * sizeof(uint64_t));
            uint32_t prev_g = 0u;
            for (uint32_t idx = 1u; idx < tbl_sz; ++idx) {
                const uint32_t cur_g = idx ^ (idx >> 1u);
                const uint32_t bit = ctz64_fast(idx);
                avx2_xor_copy_u64_words(m4ri_tbl + static_cast<size_t>(cur_g) * rem_w,
                                        m4ri_tbl + static_cast<size_t>(prev_g) * rem_w,
                                        H_aug + static_cast<size_t>(blk_row_start + bit) * row_words + w_start, rem_w);
                prev_g = cur_g;
            }
            sweep_with(w_start, rem_w, [rem_w](uint64_t* d, const uint64_t* s) noexcept {
                avx2_xor_u64_words(d, s, rem_w);
            });
        }
    }
    return rank_r;
}

template <typename ColIdx>
void avx2_reverse_tag_prop_96_impl(const Wh3SparseStripPlanT<ColIdx>* plan,
                                   const Wh3Tag96* tag_R, Wh3Tag96* TT) noexcept {
    const uint32_t n = plan->n, m = plan->m, p0 = plan->p0, pkt_count = plan->pkt_count;
    const Wh3Tag96* r0_tbl = tag_R;
    const Wh3Tag96* r1_tbl = tag_R + m;
    const Wh3Tag96* r2_tbl = tag_R + static_cast<size_t>(2u * m);
    auto ld128 = [](const Wh3Tag96* p) noexcept -> __m128i {
        return _mm_loadu_si128(reinterpret_cast<const __m128i*>(p));
    };
    auto st128 = [](Wh3Tag96* p, __m128i v) noexcept {
        _mm_storeu_si128(reinterpret_cast<__m128i*>(p), v);
    };
    auto xor128 = [&](uint32_t idx, __m128i v) noexcept {
        Wh3Tag96* p = TT + idx;
        st128(p, _mm_xor_si128(ld128(p), v));
    };

    const uint8_t* tc = plan->tag_coords_3;
    for (uint32_t c = 0u; c < n; ++c) {
        st128(TT + c, _mm_xor_si128(_mm_xor_si128(ld128(r0_tbl + tc[0]), ld128(r1_tbl + tc[1])), ld128(r2_tbl + tc[2])));
        tc += 3u;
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
                if (cs[5] != col_sentinel<ColIdx>()) xor128(static_cast<uint32_t>(cs[4]), tj);
            } else {
                const uint32_t pr = row - pkt_count;
                const uint32_t beg = pre_off[pr], end = pre_off[pr + 1u];
                const uint32_t last = (end > beg) ? (end - 1u) : beg;
                for (uint32_t idx = beg; idx < last; ++idx) xor128(static_cast<uint32_t>(pre_cols[idx]), tj);
            }
        }
        return;
    }

    for (uint32_t step = p0; step > 0u; --step) {
        const uint32_t k_idx = step - 1u;
        const __m128i tj = ld128(TT + plan->C[k_idx]);
        const uint32_t row = static_cast<uint32_t>(plan->O[k_idx]);
        if (plan->max_supp_deg == 5u && row < pkt_count) {
            const ColIdx* cs = plan->rx_supp + static_cast<size_t>(row) * 5u;
            xor128(static_cast<uint32_t>(cs[0]), tj);
            xor128(static_cast<uint32_t>(cs[1]), tj);
            xor128(static_cast<uint32_t>(cs[2]), tj);
            xor128(static_cast<uint32_t>(cs[3]), tj);
        } else {
            const ColIdx* rcols = nullptr;
            uint32_t rlen = 0u;
            avx2_get_plan_row(*plan, row, &rcols, &rlen);
            const uint32_t non_piv = (rlen > 0u) ? (rlen - 1u) : 0u;
            for (uint32_t t = 0u; t < non_piv; ++t) xor128(static_cast<uint32_t>(rcols[t]), tj);
        }
    }
}

void avx2_reverse_tag_prop_96_u16(const Wh3SparseStripPlanU16* plan, const Wh3Tag96* tag_R, Wh3Tag96* TT) noexcept {
    avx2_reverse_tag_prop_96_impl<uint16_t>(plan, tag_R, TT);
}

void avx2_reverse_tag_prop_96_u32(const Wh3SparseStripPlanU32* plan, const Wh3Tag96* tag_R, Wh3Tag96* TT) noexcept {
    avx2_reverse_tag_prop_96_impl<uint32_t>(plan, tag_R, TT);
}

WH3_AVX2_NOINLINE bool avx2_execute_pencil_64(const Wh3PencilSchedule* sched,
                                              const uint64_t* orig_A, const uint64_t* orig_B,
                                              const uint8_t* rhs_h_x64, uint8_t* out_x_f_x64,
                                              uint8_t* scratch64) noexcept {
    if (sched->valid == 0u) return false;
    const uint32_t h = sched->h_rows, f = sched->f_cols, num_rec = sched->num_rec, m = sched->core_dim;
    const __m256i vz = _mm256_setzero_si256();
    const __m256i v1b = _mm256_set1_epi64x(0x1B);

    if (f == 0u) {
        Strip64 acc = strip64_zero();
        for (uint32_t r = 0u; r < h; ++r) acc = strip64_or(acc, strip64_loadu(rhs_h_x64 + static_cast<size_t>(r) * 64u));
        return strip64_is_zero(acc);
    }

    uint8_t* r_cur = scratch64;
    uint8_t* y_buf = scratch64 + static_cast<size_t>(h) * 64u;
    std::memcpy(r_cur, rhs_h_x64, static_cast<size_t>(h) * 64u);
    std::memset(out_x_f_x64, 0, static_cast<size_t>(f) * 64u);

    for (uint32_t k = 0u; k < num_rec; ++k) {
        const Strip64 pv = strip64_loadu(r_cur + static_cast<size_t>(sched->rec_piv_row[k]) * 64u);
        uint64_t em = sched->row_map[k];
        while (em != 0u) {
            const uint32_t r = ctz64_fast(em); em &= (em - 1u);
            uint8_t* dst = r_cur + static_cast<size_t>(r) * 64u;
            strip64_storeu(dst, strip64_xor(strip64_loadu(dst), pv));
        }
    }

    if (m > 0u) {
        for (uint32_t j = 0u; j < m; ++j) {
            Strip64 acc = strip64_zero();
            uint64_t lm = sched->row_map[num_rec + j];
            while (lm != 0u) {
                const uint32_t r = ctz64_fast(lm); lm &= (lm - 1u);
                acc = strip64_xor(acc, strip64_loadu(r_cur + static_cast<size_t>(r) * 64u));
            }
            strip64_storeu(y_buf + static_cast<size_t>(j) * 64u, acc);
        }

        for (uint32_t ci = sched->num_chains; ci > 0u; --ci) {
            const Wh3KrylovChain& ch = sched->chains[ci - 1u];
            const uint64_t dep_mask = ch.desc & kMask48;
            const uint32_t start = static_cast<uint32_t>((ch.desc >> 48u) & 0x3Fu);
            const uint32_t len   = static_cast<uint32_t>((ch.desc >> 54u) & 0x3Fu);

            Strip64 acc = strip64_loadu(y_buf + static_cast<size_t>(start + len - 1u) * 64u);
            for (uint32_t j = len - 1u; j > 0u; --j) {
                acc = strip64_xor(avx2_gf64_xt_strip(acc, vz, v1b),
                                  strip64_loadu(y_buf + static_cast<size_t>(start + j - 1u) * 64u));
            }
            const Strip64 u_last = avx2_gf64_mul_strip(acc, ch.p_theta_inv);

            uint64_t earlier = dep_mask & ((uint64_t{1u} << start) - 1u);
            while (earlier != 0u) {
                const uint32_t i = ctz64_fast(earlier); earlier &= (earlier - 1u);
                uint8_t* dst = y_buf + static_cast<size_t>(i) * 64u;
                strip64_storeu(dst, strip64_xor(strip64_loadu(dst), u_last));
            }

            Strip64 u_cur = u_last;
            for (uint32_t j = len - 1u; j > 0u; --j) {
                uint8_t* slot_j = y_buf + static_cast<size_t>(start + j) * 64u;
                Strip64 next_u = strip64_xor(strip64_loadu(slot_j), avx2_gf64_xt_strip(u_cur, vz, v1b));
                if (((dep_mask >> (start + j)) & 1u) != 0u) next_u = strip64_xor(next_u, u_last);
                strip64_storeu(slot_j, u_cur);
                u_cur = next_u;
            }
            strip64_storeu(y_buf + static_cast<size_t>(start) * 64u, u_cur);
        }

        for (uint32_t j = 0u; j < m; ++j) {
            Strip64 acc = strip64_zero();
            uint64_t wm = sched->col_map[num_rec + j];
            while (wm != 0u) {
                const uint32_t c = ctz64_fast(wm); wm &= (wm - 1u);
                acc = strip64_xor(acc, strip64_loadu(y_buf + static_cast<size_t>(c) * 64u));
            }
            strip64_storeu(out_x_f_x64 + static_cast<size_t>(sched->core_col_map[j]) * 64u, acc);
        }
    }

    for (uint32_t k = num_rec; k > 0u; --k) {
        const uint32_t step = k - 1u;
        Strip64 alpha = strip64_loadu(r_cur + static_cast<size_t>(sched->rec_piv_row[step]) * 64u);
        uint64_t am = sched->upper_A[step];
        while (am != 0u) {
            const uint32_t c = ctz64_fast(am); am &= (am - 1u);
            alpha = strip64_xor(alpha, strip64_loadu(out_x_f_x64 + static_cast<size_t>(c) * 64u));
        }
        uint64_t bm = sched->upper_B[step];
        if (bm != 0u) {
            Strip64 bacc = strip64_zero();
            while (bm != 0u) {
                const uint32_t c = ctz64_fast(bm); bm &= (bm - 1u);
                bacc = strip64_xor(bacc, strip64_loadu(out_x_f_x64 + static_cast<size_t>(c) * 64u));
            }
            alpha = strip64_xor(alpha, avx2_gf64_xt_strip(bacc, vz, v1b));
        }
        uint64_t vm = sched->col_map[step];
        while (vm != 0u) {
            const uint32_t c = ctz64_fast(vm); vm &= (vm - 1u);
            uint8_t* dst = out_x_f_x64 + static_cast<size_t>(c) * 64u;
            strip64_storeu(dst, strip64_xor(strip64_loadu(dst), alpha));
        }
    }

    if (m + num_rec == h && f == h) return true;
    Strip64 err_or = strip64_zero();
    for (uint32_t r = 0u; r < h; ++r) {
        Strip64 acc = strip64_loadu(rhs_h_x64 + static_cast<size_t>(r) * 64u);
        uint64_t am = orig_A[r];
        while (am != 0u) {
            const uint32_t c = ctz64_fast(am); am &= (am - 1u);
            acc = strip64_xor(acc, strip64_loadu(out_x_f_x64 + static_cast<size_t>(c) * 64u));
        }
        uint64_t bm = orig_B[r];
        if (bm != 0u) {
            Strip64 bacc = strip64_zero();
            while (bm != 0u) {
                const uint32_t c = ctz64_fast(bm); bm &= (bm - 1u);
                bacc = strip64_xor(bacc, strip64_loadu(out_x_f_x64 + static_cast<size_t>(c) * 64u));
            }
            acc = strip64_xor(acc, avx2_gf64_xt_strip(bacc, vz, v1b));
        }
        err_or = strip64_or(err_or, acc);
    }
    return strip64_is_zero(err_or);
}

WH3_AVX2_NOINLINE bool avx2_execute_pencil_64_panels_impl(const Wh3PencilSchedule* sched,
                                                          const Wh3PencilGfniPanels* panels,
                                                          const uint64_t* orig_A, const uint64_t* orig_B,
                                                          const uint8_t* rhs_h_x64, uint8_t* out_x_f_x64,
                                                          uint8_t* scratch64, uint8_t* x_transposed_out,
                                                          const uint8_t* pencil_lut32 = nullptr) noexcept {
    if (panels == nullptr || panels->valid == 0u || sched->f_cols == 0u) {
        const bool ok = avx2_execute_pencil_64(sched, orig_A, orig_B, rhs_h_x64, out_x_f_x64, scratch64);
        if (ok && x_transposed_out != nullptr && sched->f_cols > 0u) {
            const uint32_t f_blk = (sched->f_cols + 7u) / 8u;
            std::memcpy(x_transposed_out, out_x_f_x64, static_cast<size_t>(sched->f_cols) * 64u);
            if (sched->f_cols < f_blk * 8u) {
                std::memset(x_transposed_out + static_cast<size_t>(sched->f_cols) * 64u, 0,
                            static_cast<size_t>(f_blk * 8u - sched->f_cols) * 64u);
            }
            avx2_transpose_8x64_blocks(x_transposed_out, f_blk);
        }
        return ok;
    }
    if (sched->valid == 0u) return false;
    const uint32_t h = sched->h_rows, f = sched->f_cols, num_rec = sched->num_rec, m = sched->core_dim;
    const uint32_t h_blk = panels->h_blk, m_blk = panels->m_blk, f_blk = panels->f_blk;
    const __m256i vz = _mm256_setzero_si256();
    const __m256i v1b = _mm256_set1_epi64x(0x1B);
    const bool sq_bij    = (m + num_rec == h && f == h);
    const uint8_t* l_lut = (pencil_lut32 != nullptr) ? (pencil_lut32 + 0u) : nullptr;
    const uint8_t* w_lut = (pencil_lut32 != nullptr) ? (pencil_lut32 + 1152u) : nullptr;
    const uint8_t* a_lut = (pencil_lut32 != nullptr && !sq_bij) ? (pencil_lut32 + 2304u) : nullptr;
    const uint8_t* b_lut = (pencil_lut32 != nullptr && !sq_bij) ? (pencil_lut32 + 3456u) : nullptr;

    uint8_t* r_cur = scratch64;
    uint8_t* y_buf = scratch64 + static_cast<size_t>(h_blk) * 512u;
    alignas(32) uint8_t x_tmp[6u * 512u];

    std::memcpy(r_cur, rhs_h_x64, static_cast<size_t>(h) * 64u);
    if (h < h_blk * 8u) std::memset(r_cur + static_cast<size_t>(h) * 64u, 0, static_cast<size_t>(h_blk * 8u - h) * 64u);

    for (uint32_t k = 0u; k < num_rec; ++k) {
        const Strip64 pv = strip64_loadu(r_cur + static_cast<size_t>(sched->rec_piv_row[k]) * 64u);
        uint64_t em = sched->row_map[k];
        while (em != 0u) {
            const uint32_t r = ctz64_fast(em); em &= (em - 1u);
            uint8_t* dst = r_cur + static_cast<size_t>(r) * 64u;
            strip64_storeu(dst, strip64_xor(strip64_loadu(dst), pv));
        }
    }

    if (m > 0u) {
        avx2_transpose_8x64_blocks(r_cur, h_blk);
        avx2_panel_matvec_impl(y_buf, r_cur, panels->L_core_gfni, m_blk, h_blk, false, l_lut);
        if (num_rec > 0u) avx2_transpose_8x64_blocks(r_cur, h_blk);
        avx2_transpose_8x64_blocks(y_buf, m_blk);

        for (uint32_t ci = sched->num_chains; ci > 0u; --ci) {
            const Wh3KrylovChain& ch = sched->chains[ci - 1u];
            const uint64_t dep_mask = ch.desc & kMask48;
            const uint32_t start = static_cast<uint32_t>((ch.desc >> 48u) & 0x3Fu);
            const uint32_t len   = static_cast<uint32_t>((ch.desc >> 54u) & 0x3Fu);

            Strip64 acc = strip64_loadu(y_buf + static_cast<size_t>(start + len - 1u) * 64u);
            for (uint32_t j = len - 1u; j > 0u; --j) {
                acc = strip64_xor(avx2_gf64_xt_strip(acc, vz, v1b),
                                  strip64_loadu(y_buf + static_cast<size_t>(start + j - 1u) * 64u));
            }
            const Strip64 u_last = avx2_gf64_mul_strip(acc, ch.p_theta_inv);

            uint64_t earlier = dep_mask & ((uint64_t{1u} << start) - 1u);
            while (earlier != 0u) {
                const uint32_t i = ctz64_fast(earlier); earlier &= (earlier - 1u);
                uint8_t* dst = y_buf + static_cast<size_t>(i) * 64u;
                strip64_storeu(dst, strip64_xor(strip64_loadu(dst), u_last));
            }

            Strip64 u_cur = u_last;
            for (uint32_t j = len - 1u; j > 0u; --j) {
                uint8_t* slot_j = y_buf + static_cast<size_t>(start + j) * 64u;
                Strip64 next_u = strip64_xor(strip64_loadu(slot_j), avx2_gf64_xt_strip(u_cur, vz, v1b));
                if (((dep_mask >> (start + j)) & 1u) != 0u) next_u = strip64_xor(next_u, u_last);
                strip64_storeu(slot_j, u_cur);
                u_cur = next_u;
            }
            strip64_storeu(y_buf + static_cast<size_t>(start) * 64u, u_cur);
        }

        if (m < m_blk * 8u) std::memset(y_buf + static_cast<size_t>(m) * 64u, 0, static_cast<size_t>(m_blk * 8u - m) * 64u);
        avx2_transpose_8x64_blocks(y_buf, m_blk);
        avx2_panel_matvec_impl(x_tmp, y_buf, panels->W_core_gfni, f_blk, m_blk, false, w_lut);

        if (num_rec == 0u) {
            if (!(m == h && f == h)) {
                avx2_panel_matvec_impl(r_cur, x_tmp, panels->orig_A_gfni, h_blk, f_blk, false, a_lut);
                avx2_panel_matvec_impl(y_buf, x_tmp, panels->orig_B_gfni, h_blk, f_blk, false, b_lut);
                avx2_transpose_8x64_blocks(r_cur, h_blk);
                avx2_transpose_8x64_blocks(y_buf, h_blk);
                Strip64 err_or = strip64_zero();
                for (uint32_t r = 0u; r < h; ++r) {
                    const Strip64 vr = strip64_loadu(rhs_h_x64 + static_cast<size_t>(r) * 64u);
                    const Strip64 va = strip64_loadu(r_cur + static_cast<size_t>(r) * 64u);
                    const Strip64 vb = avx2_gf64_xt_strip(strip64_loadu(y_buf + static_cast<size_t>(r) * 64u), vz, v1b);
                    err_or = strip64_or(err_or, strip64_xor(vr, strip64_xor(va, vb)));
                }
                if (!strip64_is_zero(err_or)) return false;
            }
            if (x_transposed_out != nullptr) std::memcpy(x_transposed_out, x_tmp, static_cast<size_t>(f_blk) * 512u);
            avx2_transpose_8x64_blocks(x_tmp, f_blk);
            std::memcpy(out_x_f_x64, x_tmp, static_cast<size_t>(f) * 64u);
            return true;
        }
        avx2_transpose_8x64_blocks(x_tmp, f_blk);
        std::memcpy(out_x_f_x64, x_tmp, static_cast<size_t>(f) * 64u);
    } else {
        std::memset(out_x_f_x64, 0, static_cast<size_t>(f) * 64u);
    }

    for (uint32_t k = num_rec; k > 0u; --k) {
        const uint32_t step = k - 1u;
        Strip64 alpha = strip64_loadu(r_cur + static_cast<size_t>(sched->rec_piv_row[step]) * 64u);
        uint64_t am = sched->upper_A[step];
        while (am != 0u) {
            const uint32_t c = ctz64_fast(am); am &= (am - 1u);
            alpha = strip64_xor(alpha, strip64_loadu(out_x_f_x64 + static_cast<size_t>(c) * 64u));
        }
        uint64_t bm = sched->upper_B[step];
        if (bm != 0u) {
            Strip64 bacc = strip64_zero();
            while (bm != 0u) {
                const uint32_t c = ctz64_fast(bm); bm &= (bm - 1u);
                bacc = strip64_xor(bacc, strip64_loadu(out_x_f_x64 + static_cast<size_t>(c) * 64u));
            }
            alpha = strip64_xor(alpha, avx2_gf64_xt_strip(bacc, vz, v1b));
        }
        uint64_t vm = sched->col_map[step];
        while (vm != 0u) {
            const uint32_t c = ctz64_fast(vm); vm &= (vm - 1u);
            uint8_t* dst = out_x_f_x64 + static_cast<size_t>(c) * 64u;
            strip64_storeu(dst, strip64_xor(strip64_loadu(dst), alpha));
        }
    }

    if (m + num_rec == h && f == h) {
        if (x_transposed_out != nullptr) {
            std::memcpy(x_transposed_out, out_x_f_x64, static_cast<size_t>(f) * 64u);
            if (f < f_blk * 8u) std::memset(x_transposed_out + static_cast<size_t>(f) * 64u, 0, static_cast<size_t>(f_blk * 8u - f) * 64u);
            avx2_transpose_8x64_blocks(x_transposed_out, f_blk);
        }
        return true;
    }
    std::memcpy(x_tmp, out_x_f_x64, static_cast<size_t>(f) * 64u);
    if (f < f_blk * 8u) std::memset(x_tmp + static_cast<size_t>(f) * 64u, 0, static_cast<size_t>(f_blk * 8u - f) * 64u);
    avx2_transpose_8x64_blocks(x_tmp, f_blk);
    avx2_panel_matvec_impl(r_cur, x_tmp, panels->orig_A_gfni, h_blk, f_blk, false, a_lut);
    avx2_panel_matvec_impl(y_buf, x_tmp, panels->orig_B_gfni, h_blk, f_blk, false, b_lut);
    avx2_transpose_8x64_blocks(r_cur, h_blk);
    avx2_transpose_8x64_blocks(y_buf, h_blk);
    Strip64 err_or = strip64_zero();
    for (uint32_t r = 0u; r < h; ++r) {
        const Strip64 vr = strip64_loadu(rhs_h_x64 + static_cast<size_t>(r) * 64u);
        const Strip64 va = strip64_loadu(r_cur + static_cast<size_t>(r) * 64u);
        const Strip64 vb = avx2_gf64_xt_strip(strip64_loadu(y_buf + static_cast<size_t>(r) * 64u), vz, v1b);
        err_or = strip64_or(err_or, strip64_xor(vr, strip64_xor(va, vb)));
    }
    if (!strip64_is_zero(err_or)) return false;
    if (x_transposed_out != nullptr) std::memcpy(x_transposed_out, x_tmp, static_cast<size_t>(f_blk) * 512u);
    return true;
}

bool avx2_execute_pencil_64_panels(const Wh3PencilSchedule* sched,
                                   const Wh3PencilGfniPanels* panels,
                                   const uint64_t* orig_A, const uint64_t* orig_B,
                                   const uint8_t* rhs_h_x64, uint8_t* out_x_f_x64,
                                   uint8_t* scratch64) noexcept {
    return avx2_execute_pencil_64_panels_impl(sched, panels, orig_A, orig_B, rhs_h_x64, out_x_f_x64, scratch64, nullptr, nullptr);
}

// ============================================================================
// 6. Whole-Strip 64B Payload Solver & Batched 5/6-Way Emitter (u16 & u32)
// ============================================================================


#include "wh3_strip64_unpeel.hpp"

template <typename ColIdx, typename Inputs>
inline void avx2_prefetch_input(Inputs input_ptrs, const ColIdx* order,
                                uint32_t step, uint32_t end_step, size_t off) noexcept {
    constexpr uint32_t distance = 12u;
    if (end_step - step > distance) {
        const uint8_t* future = input_ptrs[order[step + distance]];
        if (future != nullptr) {
            _mm_prefetch(reinterpret_cast<const char*>(future + off), _MM_HINT_T0);
        }
    }
}

template <typename ColIdx, typename Inputs>
void avx2_run_sparse_pivots(const Wh3SparseStripPlanT<ColIdx>& plan,
                            Inputs input_ptrs,
                            size_t off, size_t strip_len,
                            uint8_t* WH3_RESTRICT d_stripe, uint8_t* buckets_opt,
                            bool in_l3_repeel = false) noexcept {
    const uint32_t p0 = plan.p0, pkt_count = plan.pkt_count;
    const bool reidx = (plan.reindexed_d_stripe != 0u);
    uint8_t* WH3_RESTRICT b0 = buckets_opt;
    uint8_t* WH3_RESTRICT b1 = (buckets_opt != nullptr) ? (buckets_opt + static_cast<size_t>(plan.m) * 64u) : nullptr;
    uint8_t* WH3_RESTRICT b2 = (buckets_opt != nullptr) ? (buckets_opt + static_cast<size_t>(2u * plan.m) * 64u) : nullptr;
    const uint8_t* WH3_RESTRICT tag_coords_3 = plan.tag_coords_3;

    if (plan.has_piv4_tape() && strip_len == 64u && reidx) {
        Wh3Piv4Cursor<ColIdx> p4(plan);
        const uint32_t* WH3_RESTRICT const runs = plan.piv_run_lens;
        const uint32_t num_runs = plan.num_piv_runs;
        const ColIdx* WH3_RESTRICT const O = plan.O;
        const uint32_t* WH3_RESTRICT const pre_offsets = plan.pre_offsets;
        const ColIdx* WH3_RESTRICT const pre_cols = plan.pre_cols;

        if (buckets_opt != nullptr && (plan.pad_reidx & WH3_STRIP_FLAG_PREGATHERED) != 0u) {
            const uint8_t* WH3_RESTRICT tc_ptr = tag_coords_3;
            uint32_t step = 0u;
            for (uint32_t run = 0u; run < num_runs; ++run) {
                const uint32_t end_step = step + runs[run];
                for (; step < end_step; ++step) {
                    uint32_t c0, c1, c2, c3;
                    p4.next4(c0, c1, c2, c3);
                    Strip64 acc = strip64_loadu(d_stripe + static_cast<size_t>(step) * 64u);
                    acc = strip64_xor(acc, strip64_loadu(d_stripe + static_cast<size_t>(c0) * 64u));
                    acc = strip64_xor(acc, strip64_loadu(d_stripe + static_cast<size_t>(c1) * 64u));
                    acc = strip64_xor(acc, strip64_loadu(d_stripe + static_cast<size_t>(c2) * 64u));
                    acc = strip64_xor(acc, strip64_loadu(d_stripe + static_cast<size_t>(c3) * 64u));
                    strip64_storeu(d_stripe + static_cast<size_t>(step) * 64u, acc);
                    uint8_t* p0_b = b0 + static_cast<size_t>(tc_ptr[0]) * 64u;
                    uint8_t* p1_b = b1 + static_cast<size_t>(tc_ptr[1]) * 64u;
                    uint8_t* p2_b = b2 + static_cast<size_t>(tc_ptr[2]) * 64u;
                    tc_ptr += 3u;
                    strip64_storeu(p0_b, strip64_xor(strip64_loadu(p0_b), acc));
                    strip64_storeu(p1_b, strip64_xor(strip64_loadu(p1_b), acc));
                    strip64_storeu(p2_b, strip64_xor(strip64_loadu(p2_b), acc));
                }
                if (step < p0) {
                    const uint32_t pr = static_cast<uint32_t>(O[step]) - pkt_count;
                    const uint32_t beg = pre_offsets[pr], end = pre_offsets[pr + 1u];
                    Strip64 acc = strip64_zero();
                    if (end > beg) {
                        for (uint32_t idx = beg; idx + 1u < end; ++idx) {
                            acc = strip64_xor(acc, strip64_loadu(d_stripe + static_cast<size_t>(pre_cols[idx]) * 64u));
                        }
                    }
                    strip64_storeu(d_stripe + static_cast<size_t>(step) * 64u, acc);
                    uint8_t* p0_b = b0 + static_cast<size_t>(tc_ptr[0]) * 64u;
                    uint8_t* p1_b = b1 + static_cast<size_t>(tc_ptr[1]) * 64u;
                    uint8_t* p2_b = b2 + static_cast<size_t>(tc_ptr[2]) * 64u;
                    tc_ptr += 3u;
                    strip64_storeu(p0_b, strip64_xor(strip64_loadu(p0_b), acc));
                    strip64_storeu(p1_b, strip64_xor(strip64_loadu(p1_b), acc));
                    strip64_storeu(p2_b, strip64_xor(strip64_loadu(p2_b), acc));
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
                    p4.next4(c0, c1, c2, c3);
                    Strip64 acc = strip64_loadu(d_stripe + static_cast<size_t>(step) * 64u);
                    acc = strip64_xor(acc, strip64_loadu(d_stripe + static_cast<size_t>(c0) * 64u));
                    acc = strip64_xor(acc, strip64_loadu(d_stripe + static_cast<size_t>(c1) * 64u));
                    acc = strip64_xor(acc, strip64_loadu(d_stripe + static_cast<size_t>(c2) * 64u));
                    acc = strip64_xor(acc, strip64_loadu(d_stripe + static_cast<size_t>(c3) * 64u));
                    strip64_storeu(d_stripe + static_cast<size_t>(step) * 64u, acc);
                }
                if (step < p0) {
                    const uint32_t pr = static_cast<uint32_t>(O[step]) - pkt_count;
                    const uint32_t beg = pre_offsets[pr], end = pre_offsets[pr + 1u];
                    Strip64 acc = strip64_zero();
                    if (end > beg) {
                        for (uint32_t idx = beg; idx + 1u < end; ++idx) {
                            acc = strip64_xor(acc, strip64_loadu(d_stripe + static_cast<size_t>(pre_cols[idx]) * 64u));
                        }
                    }
                    strip64_storeu(d_stripe + static_cast<size_t>(step) * 64u, acc);
                    ++step;
                }
            }
            return;
        }
        if (buckets_opt != nullptr) {
            const uint8_t* WH3_RESTRICT tc_ptr = tag_coords_3;
            uint32_t step = 0u;
            for (uint32_t run = 0u; run < num_runs; ++run) {
                const uint32_t end_step = step + runs[run];
                for (; step < end_step; ++step) {
                    avx2_prefetch_input(input_ptrs, O, step, end_step, off);
                    const uint8_t* sp = input_ptrs[O[step]];
                    const Strip64 vin = (sp != nullptr) ? strip64_loadu(sp + off) : strip64_zero();
                    uint32_t c0, c1, c2, c3;
                    p4.next4(c0, c1, c2, c3);
                    const Strip64 t01 = strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(c0) * 64u),
                                                    strip64_loadu(d_stripe + static_cast<size_t>(c1) * 64u));
                    const Strip64 t23 = strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(c2) * 64u),
                                                    strip64_loadu(d_stripe + static_cast<size_t>(c3) * 64u));
                    const Strip64 acc = strip64_xor(strip64_xor(t01, t23), vin);
                    strip64_storeu(d_stripe + static_cast<size_t>(step) * 64u, acc);
                    uint8_t* p0_b = b0 + static_cast<size_t>(tc_ptr[0]) * 64u;
                    uint8_t* p1_b = b1 + static_cast<size_t>(tc_ptr[1]) * 64u;
                    uint8_t* p2_b = b2 + static_cast<size_t>(tc_ptr[2]) * 64u;
                    tc_ptr += 3u;
                    strip64_storeu(p0_b, strip64_xor(strip64_loadu(p0_b), acc));
                    strip64_storeu(p1_b, strip64_xor(strip64_loadu(p1_b), acc));
                    strip64_storeu(p2_b, strip64_xor(strip64_loadu(p2_b), acc));
                }
                if (step < p0) {
                    const uint32_t pr = static_cast<uint32_t>(O[step]) - pkt_count;
                    const uint32_t beg = pre_offsets[pr], end = pre_offsets[pr + 1u];
                    Strip64 acc = strip64_zero();
                    if (end > beg) {
                        for (uint32_t idx = beg; idx + 1u < end; ++idx) {
                            acc = strip64_xor(acc, strip64_loadu(d_stripe + static_cast<size_t>(pre_cols[idx]) * 64u));
                        }
                    }
                    strip64_storeu(d_stripe + static_cast<size_t>(step) * 64u, acc);
                    uint8_t* p0_b = b0 + static_cast<size_t>(tc_ptr[0]) * 64u;
                    uint8_t* p1_b = b1 + static_cast<size_t>(tc_ptr[1]) * 64u;
                    uint8_t* p2_b = b2 + static_cast<size_t>(tc_ptr[2]) * 64u;
                    tc_ptr += 3u;
                    strip64_storeu(p0_b, strip64_xor(strip64_loadu(p0_b), acc));
                    strip64_storeu(p1_b, strip64_xor(strip64_loadu(p1_b), acc));
                    strip64_storeu(p2_b, strip64_xor(strip64_loadu(p2_b), acc));
                    ++step;
                }
            }
            return;
        }

        uint32_t step = 0u;
        for (uint32_t run = 0u; run < num_runs; ++run) {
            const uint32_t end_step = step + runs[run];
            for (; step < end_step; ++step) {
                avx2_prefetch_input(input_ptrs, O, step, end_step, off);
                const uint8_t* sp = input_ptrs[O[step]];
                const Strip64 vin = (sp != nullptr) ? strip64_loadu(sp + off) : strip64_zero();
                uint32_t c0, c1, c2, c3;
                p4.next4(c0, c1, c2, c3);
                const Strip64 t01 = strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(c0) * 64u),
                                                strip64_loadu(d_stripe + static_cast<size_t>(c1) * 64u));
                const Strip64 t23 = strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(c2) * 64u),
                                                strip64_loadu(d_stripe + static_cast<size_t>(c3) * 64u));
                strip64_storeu(d_stripe + static_cast<size_t>(step) * 64u, strip64_xor(strip64_xor(t01, t23), vin));
            }
            if (step < p0) {
                const uint32_t pr = static_cast<uint32_t>(O[step]) - pkt_count;
                const uint32_t beg = pre_offsets[pr], end = pre_offsets[pr + 1u];
                Strip64 acc = strip64_zero();
                if (end > beg) {
                    for (uint32_t idx = beg; idx + 1u < end; ++idx) {
                        acc = strip64_xor(acc, strip64_loadu(d_stripe + static_cast<size_t>(pre_cols[idx]) * 64u));
                    }
                }
                strip64_storeu(d_stripe + static_cast<size_t>(step) * 64u, acc);
                ++step;
            }
        }
        return;
    }

    if (plan.has_piv4_tape()) {
        Wh3Piv4Cursor<ColIdx> p4(plan);
        const uint32_t* WH3_RESTRICT const runs = plan.piv_run_lens;
        const uint32_t num_runs = plan.num_piv_runs;
        const ColIdx* WH3_RESTRICT const O = plan.O;
        const uint32_t* WH3_RESTRICT const pre_offsets = plan.pre_offsets;
        const ColIdx* WH3_RESTRICT const pre_cols = plan.pre_cols;
        uint32_t step = 0u;
        for (uint32_t run = 0u; run < num_runs; ++run) {
            const uint32_t end_step = step + runs[run];
            for (; step < end_step; ++step) {
                const uint32_t dst_slot = reidx ? step : static_cast<uint32_t>(plan.C[step]);
                const Strip64 vin = load_rhs_64(input_ptrs, pkt_count, static_cast<uint32_t>(O[step]), off, strip_len);
                uint32_t c0, c1, c2, c3;
                p4.next4(c0, c1, c2, c3);
                const Strip64 t01 = strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(c0) * 64u),
                                                strip64_loadu(d_stripe + static_cast<size_t>(c1) * 64u));
                const Strip64 t23 = strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(c2) * 64u),
                                                strip64_loadu(d_stripe + static_cast<size_t>(c3) * 64u));
                const Strip64 acc = strip64_xor(strip64_xor(t01, t23), vin);
                strip64_storeu(d_stripe + static_cast<size_t>(dst_slot) * 64u, acc);
                if (buckets_opt != nullptr) {
                    const uint8_t* tc = tag_coords_3 + static_cast<size_t>(dst_slot) * 3u;
                    uint8_t* p0_b = b0 + static_cast<size_t>(tc[0]) * 64u;
                    uint8_t* p1_b = b1 + static_cast<size_t>(tc[1]) * 64u;
                    uint8_t* p2_b = b2 + static_cast<size_t>(tc[2]) * 64u;
                    strip64_storeu(p0_b, strip64_xor(strip64_loadu(p0_b), acc));
                    strip64_storeu(p1_b, strip64_xor(strip64_loadu(p1_b), acc));
                    strip64_storeu(p2_b, strip64_xor(strip64_loadu(p2_b), acc));
                }
            }
            if (step < p0) {
                const uint32_t dst_slot = reidx ? step : static_cast<uint32_t>(plan.C[step]);
                const uint32_t pr = static_cast<uint32_t>(O[step]) - pkt_count;
                const uint32_t beg = pre_offsets[pr], end = pre_offsets[pr + 1u];
                Strip64 acc = strip64_zero();
                if (end > beg) {
                    for (uint32_t idx = beg; idx + 1u < end; ++idx) {
                        acc = strip64_xor(acc, strip64_loadu(d_stripe + static_cast<size_t>(pre_cols[idx]) * 64u));
                    }
                }
                strip64_storeu(d_stripe + static_cast<size_t>(dst_slot) * 64u, acc);
                if (buckets_opt != nullptr) {
                    const uint8_t* tc = tag_coords_3 + static_cast<size_t>(dst_slot) * 3u;
                    uint8_t* p0_b = b0 + static_cast<size_t>(tc[0]) * 64u;
                    uint8_t* p1_b = b1 + static_cast<size_t>(tc[1]) * 64u;
                    uint8_t* p2_b = b2 + static_cast<size_t>(tc[2]) * 64u;
                    strip64_storeu(p0_b, strip64_xor(strip64_loadu(p0_b), acc));
                    strip64_storeu(p1_b, strip64_xor(strip64_loadu(p1_b), acc));
                    strip64_storeu(p2_b, strip64_xor(strip64_loadu(p2_b), acc));
                }
                ++step;
            }
        }
        return;
    }

    // WH3-OPT-DEG6: Exact degree-6 packed piv5_cols fastpath
    if (plan.piv5_cols != nullptr) {
        const ColIdx* WH3_RESTRICT p5 = plan.piv5_cols;
        const uint32_t* WH3_RESTRICT const runs = plan.piv_run_lens;
        const uint32_t num_runs = plan.num_piv_runs;
        const ColIdx* WH3_RESTRICT const O = plan.O;
        const uint32_t* WH3_RESTRICT const pre_offsets = plan.pre_offsets;
        const ColIdx* WH3_RESTRICT const pre_cols = plan.pre_cols;
        uint32_t step = 0u;
        for (uint32_t run = 0u; run < num_runs; ++run) {
            const uint32_t end_step = step + runs[run];
            for (; step < end_step; ++step) {
                if (strip_len == 64u) avx2_prefetch_input(input_ptrs, O, step, end_step, off);
                const uint32_t dst_slot = reidx ? step : static_cast<uint32_t>(plan.C[step]);
                const Strip64 vin = load_rhs_64(input_ptrs, pkt_count, static_cast<uint32_t>(O[step]), off, strip_len);
                const Strip64 t01 = strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(p5[0]) * 64u),
                                                strip64_loadu(d_stripe + static_cast<size_t>(p5[1]) * 64u));
                const Strip64 t23 = strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(p5[2]) * 64u),
                                                strip64_loadu(d_stripe + static_cast<size_t>(p5[3]) * 64u));
                const Strip64 t4v = strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(p5[4]) * 64u), vin);
                p5 += 5u;
                const Strip64 acc = strip64_xor(strip64_xor(t01, t23), t4v);
                strip64_storeu(d_stripe + static_cast<size_t>(dst_slot) * 64u, acc);
                if (buckets_opt != nullptr) {
                    const uint8_t* tc = tag_coords_3 + static_cast<size_t>(dst_slot) * 3u;
                    uint8_t* p0_b = b0 + static_cast<size_t>(tc[0]) * 64u;
                    uint8_t* p1_b = b1 + static_cast<size_t>(tc[1]) * 64u;
                    uint8_t* p2_b = b2 + static_cast<size_t>(tc[2]) * 64u;
                    strip64_storeu(p0_b, strip64_xor(strip64_loadu(p0_b), acc));
                    strip64_storeu(p1_b, strip64_xor(strip64_loadu(p1_b), acc));
                    strip64_storeu(p2_b, strip64_xor(strip64_loadu(p2_b), acc));
                }
            }
            if (step < p0) {
                const uint32_t dst_slot = reidx ? step : static_cast<uint32_t>(plan.C[step]);
                const uint32_t pr = static_cast<uint32_t>(O[step]) - pkt_count;
                const uint32_t beg = pre_offsets[pr], end = pre_offsets[pr + 1u];
                Strip64 acc = strip64_zero();
                if (end > beg) {
                    for (uint32_t idx = beg; idx + 1u < end; ++idx) {
                        acc = strip64_xor(acc, strip64_loadu(d_stripe + static_cast<size_t>(pre_cols[idx]) * 64u));
                    }
                }
                strip64_storeu(d_stripe + static_cast<size_t>(dst_slot) * 64u, acc);
                if (buckets_opt != nullptr) {
                    const uint8_t* tc = tag_coords_3 + static_cast<size_t>(dst_slot) * 3u;
                    uint8_t* p0_b = b0 + static_cast<size_t>(tc[0]) * 64u;
                    uint8_t* p1_b = b1 + static_cast<size_t>(tc[1]) * 64u;
                    uint8_t* p2_b = b2 + static_cast<size_t>(tc[2]) * 64u;
                    strip64_storeu(p0_b, strip64_xor(strip64_loadu(p0_b), acc));
                    strip64_storeu(p1_b, strip64_xor(strip64_loadu(p1_b), acc));
                    strip64_storeu(p2_b, strip64_xor(strip64_loadu(p2_b), acc));
                }
                ++step;
            }
        }
        return;
    }

    if (plan.max_supp_deg == 6u && strip_len == 64u && reidx) {
        const ColIdx* WH3_RESTRICT const O = plan.O;
        const ColIdx* WH3_RESTRICT const rx = plan.rx_supp;
        const uint32_t* WH3_RESTRICT const pre_offsets = plan.pre_offsets;
        const ColIdx* WH3_RESTRICT const pre_cols = plan.pre_cols;
        if (buckets_opt != nullptr) {
            const uint8_t* WH3_RESTRICT tc_ptr = tag_coords_3;
            for (uint32_t step = 0u; step < p0; ++step) {
                const uint32_t row = static_cast<uint32_t>(O[step]);
                Strip64 acc;
                if (row < pkt_count) {
                    const uint8_t* sp = input_ptrs[row];
                    const Strip64 vin = (sp != nullptr) ? strip64_loadu(sp + off) : strip64_zero();
                    const ColIdx* cs = rx + static_cast<size_t>(row) * 6u;
                    const Strip64 t01 = strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(cs[0]) * 64u),
                                                    strip64_loadu(d_stripe + static_cast<size_t>(cs[1]) * 64u));
                    const Strip64 t23 = strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(cs[2]) * 64u),
                                                    strip64_loadu(d_stripe + static_cast<size_t>(cs[3]) * 64u));
                    acc = strip64_xor(strip64_xor(t01, t23), vin);
                    if (cs[5] != col_sentinel<ColIdx>()) {
                        acc = strip64_xor(acc, strip64_loadu(d_stripe + static_cast<size_t>(cs[4]) * 64u));
                    }
                } else {
                    const uint32_t pr = row - pkt_count;
                    const uint32_t beg = pre_offsets[pr], end = pre_offsets[pr + 1u];
                    acc = strip64_zero();
                    if (end > beg) {
                        for (uint32_t idx = beg; idx + 1u < end; ++idx) {
                            acc = strip64_xor(acc, strip64_loadu(d_stripe + static_cast<size_t>(pre_cols[idx]) * 64u));
                        }
                    }
                }
                strip64_storeu(d_stripe + static_cast<size_t>(step) * 64u, acc);
                uint8_t* p0_b = b0 + static_cast<size_t>(tc_ptr[0]) * 64u;
                uint8_t* p1_b = b1 + static_cast<size_t>(tc_ptr[1]) * 64u;
                uint8_t* p2_b = b2 + static_cast<size_t>(tc_ptr[2]) * 64u;
                tc_ptr += 3u;
                strip64_storeu(p0_b, strip64_xor(strip64_loadu(p0_b), acc));
                strip64_storeu(p1_b, strip64_xor(strip64_loadu(p1_b), acc));
                strip64_storeu(p2_b, strip64_xor(strip64_loadu(p2_b), acc));
            }
        } else {
            for (uint32_t step = 0u; step < p0; ++step) {
                const uint32_t row = static_cast<uint32_t>(O[step]);
                Strip64 acc;
                if (row < pkt_count) {
                    const uint8_t* sp = input_ptrs[row];
                    const Strip64 vin = (sp != nullptr) ? strip64_loadu(sp + off) : strip64_zero();
                    const ColIdx* cs = rx + static_cast<size_t>(row) * 6u;
                    const Strip64 t01 = strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(cs[0]) * 64u),
                                                    strip64_loadu(d_stripe + static_cast<size_t>(cs[1]) * 64u));
                    const Strip64 t23 = strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(cs[2]) * 64u),
                                                    strip64_loadu(d_stripe + static_cast<size_t>(cs[3]) * 64u));
                    acc = strip64_xor(strip64_xor(t01, t23), vin);
                    if (cs[5] != col_sentinel<ColIdx>()) {
                        acc = strip64_xor(acc, strip64_loadu(d_stripe + static_cast<size_t>(cs[4]) * 64u));
                    }
                } else {
                    const uint32_t pr = row - pkt_count;
                    const uint32_t beg = pre_offsets[pr], end = pre_offsets[pr + 1u];
                    acc = strip64_zero();
                    if (end > beg) {
                        for (uint32_t idx = beg; idx + 1u < end; ++idx) {
                            acc = strip64_xor(acc, strip64_loadu(d_stripe + static_cast<size_t>(pre_cols[idx]) * 64u));
                        }
                    }
                }
                strip64_storeu(d_stripe + static_cast<size_t>(step) * 64u, acc);
            }
        }
        return;
    }

    for (uint32_t step = 0u; step < p0; ++step) {
        const uint32_t dst_slot = reidx ? step : static_cast<uint32_t>(plan.C[step]);
        const uint32_t row = static_cast<uint32_t>(plan.O[step]);
        Strip64 acc = load_rhs_64(input_ptrs, pkt_count, row, off, strip_len);
        const ColIdx* rcols = nullptr;
        uint32_t rlen = 0u;
        avx2_get_plan_row(plan, row, &rcols, &rlen);
        const uint32_t non_piv = (rlen > 0u) ? (rlen - 1u) : 0u;
        for (uint32_t t = 0u; t < non_piv; ++t) {
            acc = strip64_xor(acc, strip64_loadu(d_stripe + static_cast<size_t>(rcols[t]) * 64u));
        }
        strip64_storeu(d_stripe + static_cast<size_t>(dst_slot) * 64u, acc);
        if (buckets_opt != nullptr) {
            const uint8_t* tc = tag_coords_3 + static_cast<size_t>(dst_slot) * 3u;
            uint8_t* p0_b = b0 + static_cast<size_t>(tc[0]) * 64u;
            uint8_t* p1_b = b1 + static_cast<size_t>(tc[1]) * 64u;
            uint8_t* p2_b = b2 + static_cast<size_t>(tc[2]) * 64u;
            strip64_storeu(p0_b, strip64_xor(strip64_loadu(p0_b), acc));
            strip64_storeu(p1_b, strip64_xor(strip64_loadu(p1_b), acc));
            strip64_storeu(p2_b, strip64_xor(strip64_loadu(p2_b), acc));
        }
    }
}

template <typename ColIdx, typename Inputs>
bool avx2_solve_strip_64_impl(const Wh3SparseStripPlanT<ColIdx>* plan,
                              Inputs input_ptrs, size_t off, size_t strip_len,
                              uint8_t* d_stripe, uint8_t* w_buf,
                              uint8_t* shared_stage, uint8_t* ab_buf) noexcept {
    if (strip_len > 64u || (strip_len & 7u) != 0u) {
        return false;
    }
    const uint32_t p0 = plan->p0, u = plan->u, q = plan->q, h = plan->h, h2_blk = plan->h2_blk;
    const bool reidx = (plan->reindexed_d_stripe != 0u);
    const __m256i vz = _mm256_setzero_si256();
    const __m256i v1b = _mm256_set1_epi64x(0x1B);

    uint8_t* const d_piv_base = d_stripe + static_cast<size_t>(p0) * 64u;
    const bool direct_w = reidx && (w_buf == d_piv_base || (plan->rank_r & 7u) == 0u);
    uint8_t* const w_dst = direct_w ? d_piv_base : w_buf;
    const bool w_overlaps_x = direct_w && ((plan->rank_r & 7u) != 0u);

    const bool use_composed_rhs =
        (plan->composed_Z_panels != nullptr && plan->q_chk == 0u &&
         (plan->r_blk == 0u || plan->composed_W_panels != nullptr));

    if (use_composed_rhs) {
        // OPT-02: Precomputed small-K composed RHS panels directly from source packets
        const uint32_t k_blk = (plan->pkt_count + 7u) / 8u;
        for (uint32_t bk = 0u; bk < k_blk; ++bk) {
            const uint32_t base_r = bk * 8u;
            uint8_t* dp = shared_stage + static_cast<size_t>(bk) * 512u;
            // Unrolling all eight short-strip loads exhausts the YMM registers.
#if defined(__clang__)
#pragma clang loop unroll(disable)
#elif defined(__GNUC__)
#pragma GCC unroll 1
#endif
            for (uint32_t r = 0u; r < 8u; ++r) {
                strip64_storeu(dp + static_cast<size_t>(r) * 64u,
                               load_rhs_64(input_ptrs, plan->pkt_count, base_r + r, off, strip_len));
            }
#if defined(__clang__)
            // Don't carry the transpose masks across short-strip copies.
            avx2_transpose_8x64_blocks(dp, 1u);
#else
            avx2_transpose_8x64_inline(dp);
#endif
        }
        const uint8_t* cz_lut = plan->R_lut32;
        const uint8_t* cw_lut = (cz_lut != nullptr)
            ? (cz_lut + static_cast<size_t>(h2_blk) * k_blk * 32u)
            : nullptr;
        if (plan->r_blk > 0u) {
            avx2_panel_matvec_impl(w_dst, shared_stage, plan->composed_W_panels, plan->r_blk, k_blk, false, cw_lut);
        }
        avx2_panel_matvec_impl(ab_buf, shared_stage, plan->composed_Z_panels, h2_blk, k_blk, false, cz_lut);
        avx2_transpose_8x64_blocks(ab_buf, h2_blk);
    } else {
        if (!plan->group_four) {
            if (reidx) {
                if (plan->n > p0) std::memset(d_stripe + static_cast<size_t>(p0) * 64u, 0, static_cast<size_t>(plan->n - p0) * 64u);
            } else {
                for (uint32_t i = 0u; i < u; ++i) strip64_storeu(d_stripe + static_cast<size_t>(plan->C[p0 + i]) * 64u, strip64_zero());
            }

            const size_t m3_padded = static_cast<size_t>(plan->m3_blk) * 8u;
            std::memset(shared_stage, 0, m3_padded * 64u);
            avx2_run_sparse_pivots(*plan, input_ptrs, off, strip_len, d_stripe, shared_stage);
        }
        avx2_transpose_8x64_blocks(shared_stage, plan->m3_blk);
        avx2_panel_matvec_impl(ab_buf, shared_stage, plan->R_panels, h2_blk, plan->m3_blk, false, plan->R_lut32);

        if (q > 0u) {
            const size_t e_padded = static_cast<size_t>(plan->q_blk) * 8u;
            const ColIdx* r5 = plan->res5_cols;
            const ColIdx* r6 = plan->res6_cols;
            for (uint32_t m_idx = 0u; m_idx < q; ++m_idx) {
                const uint32_t row = static_cast<uint32_t>(plan->O[p0 + m_idx]);
                Strip64 acc = load_rhs_64(input_ptrs, plan->pkt_count, row, off, strip_len);
                if (r5 != nullptr && row < plan->pkt_count) {
                    const Strip64 t01 = strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(r5[0]) * 64u),
                                                    strip64_loadu(d_stripe + static_cast<size_t>(r5[1]) * 64u));
                    const Strip64 t23 = strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(r5[2]) * 64u),
                                                    strip64_loadu(d_stripe + static_cast<size_t>(r5[3]) * 64u));
                    acc = strip64_xor(strip64_xor(t01, t23),
                                      strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(r5[4]) * 64u), acc));
                    r5 += 5u;
                } else if (r6 != nullptr && row < plan->pkt_count) {
                    const Strip64 t01 = strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(r6[0]) * 64u),
                                                    strip64_loadu(d_stripe + static_cast<size_t>(r6[1]) * 64u));
                    const Strip64 t23 = strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(r6[2]) * 64u),
                                                    strip64_loadu(d_stripe + static_cast<size_t>(r6[3]) * 64u));
                    const Strip64 t45 = strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(r6[4]) * 64u),
                                                    strip64_loadu(d_stripe + static_cast<size_t>(r6[5]) * 64u));
                    r6 += 6u;
                    acc = strip64_xor(strip64_xor(t01, t23), strip64_xor(t45, acc));
                } else if (plan->max_supp_deg == 6u && row < plan->pkt_count) {
                    const ColIdx* cs = plan->rx_supp + static_cast<size_t>(row) * 6u;
                    const Strip64 t01 = strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(cs[0]) * 64u),
                                                    strip64_loadu(d_stripe + static_cast<size_t>(cs[1]) * 64u));
                    const Strip64 t23 = strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(cs[2]) * 64u),
                                                    strip64_loadu(d_stripe + static_cast<size_t>(cs[3]) * 64u));
                    acc = strip64_xor(strip64_xor(t01, t23),
                                      strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(cs[4]) * 64u), acc));
                    if (cs[5] != col_sentinel<ColIdx>()) {
                        acc = strip64_xor(acc, strip64_loadu(d_stripe + static_cast<size_t>(cs[5]) * 64u));
                    }
                } else {
                    const ColIdx* rcols = nullptr;
                    uint32_t rlen = 0u;
                    avx2_get_plan_row(*plan, row, &rcols, &rlen);
                    for (uint32_t t = 0u; t < rlen; ++t) {
                        acc = strip64_xor(acc, strip64_loadu(d_stripe + static_cast<size_t>(rcols[t]) * 64u));
                    }
                }
                strip64_storeu(shared_stage + static_cast<size_t>(m_idx) * 64u, acc);
            }
            if (q < e_padded) std::memset(shared_stage + static_cast<size_t>(q) * 64u, 0, (e_padded - q) * 64u);
            avx2_transpose_8x64_blocks(shared_stage, plan->q_blk);
            if (plan->q_chk > 0u) {
                if (!avx2_panel_check_zero(shared_stage, plan->Q_bot_panels, plan->chk_blk, plan->q_blk)) {
                    return false;
                }
            }
            if ((plan->group_four == 0u) && reidx && strip_len == 64u &&
                plan->checks_only == 0u && plan->out_proj == nullptr && plan->u > 0u &&
                ((plan->pad_reidx & WH3_STRIP_FLAG_UNPEEL_MASK) != 0u) &&
                plan->has_piv4_tape()) {
                strip64_unpeel_inplace_backward(*plan, d_stripe);
            }
            if (plan->r_blk > 0u) {
                avx2_panel_matvec_impl(w_dst, shared_stage, plan->Q_top_panels, plan->r_blk, plan->q_blk, false);
            }
        } else if ((plan->group_four == 0u) && reidx && strip_len == 64u &&
                   plan->checks_only == 0u && plan->out_proj == nullptr && plan->u > 0u &&
                   ((plan->pad_reidx & WH3_STRIP_FLAG_UNPEEL_MASK) != 0u) &&
                   plan->has_piv4_tape()) {
            strip64_unpeel_inplace_backward(*plan, d_stripe);
        }

        if (plan->r_blk > 0u) avx2_panel_matvec_impl(ab_buf, w_dst, plan->U_p_panels, h2_blk, plan->r_blk, true);
        avx2_transpose_8x64_blocks(ab_buf, h2_blk);
    }

    uint8_t* rh_buf = ab_buf;
    uint8_t* if_buf = ab_buf + static_cast<size_t>(h) * 64u;
    for (uint32_t r = 0u; r < h; ++r) {
        const Strip64 ra = strip64_loadu(rh_buf + static_cast<size_t>(r) * 64u);
        const Strip64 rb = strip64_loadu(if_buf + static_cast<size_t>(r) * 64u);
        strip64_storeu(rh_buf + static_cast<size_t>(r) * 64u, strip64_xor(ra, avx2_gf64_xt_strip(rb, vz, v1b)));
    }

    uint8_t* x_out_buf = (plan->out_proj == nullptr && reidx && !w_overlaps_x)
        ? (d_stripe + static_cast<size_t>(p0 + plan->rank_r) * 64u) : if_buf;
    uint8_t* x_t_keep  = ((plan->rank_r > 0u || plan->out_proj != nullptr) && plan->free_f > 0u) ? shared_stage : nullptr;
    if (!avx2_execute_pencil_64_panels_impl(plan->pencil, plan->pencil_panels,
                                            plan->orig_A, plan->orig_B, rh_buf, x_out_buf,
                                            shared_stage, x_t_keep, plan->pencil_lut32)) {
        return false;
    }
    if (plan->checks_only != 0u) [[unlikely]] return true;
    if (const Wh3OutputProjPlan* proj = plan->out_proj; proj != nullptr) {
        if (!proj->folded && plan->rank_r > 0u && plan->free_f > 0u) {
            avx2_panel_matvec_impl(w_dst, x_t_keep, plan->Y_panels, plan->r_blk, plan->f_blk, true, plan->Y_lut32);
        }
        if (plan->r_blk > 0u) {
            avx2_panel_matvec_impl(ab_buf, w_dst, proj->M_p_panels, proj->m_blk, plan->r_blk, false, proj->M_p_lut32);
            if (plan->f_blk > 0u) {
                avx2_panel_matvec_impl(ab_buf, x_t_keep, proj->M_f_panels, proj->m_blk, plan->f_blk, true, proj->M_f_lut32);
            }
        } else if (plan->f_blk > 0u) {
            avx2_panel_matvec_impl(ab_buf, x_t_keep, proj->M_f_panels, proj->m_blk, plan->f_blk, false, proj->M_f_lut32);
        } else {
            std::memset(ab_buf, 0, static_cast<size_t>(proj->m_blk) * 512u);
        }
        avx2_transpose_8x64_blocks(ab_buf, proj->m_blk);
        std::memcpy(d_piv_base, ab_buf, static_cast<size_t>(proj->m_rows) * 64u);
        std::memset(d_piv_base + static_cast<size_t>(proj->m_rows) * 64u, 0, 64u);
        return true;
    }

    if (plan->rank_r > 0u) {
        if (plan->free_f > 0u) {
            avx2_panel_matvec_impl(w_dst, x_t_keep, plan->Y_panels, plan->r_blk, plan->f_blk, true, plan->Y_lut32);
        }
        avx2_transpose_8x64_blocks(w_dst, plan->r_blk);
    }

    if (reidx) {
        if (!direct_w && plan->rank_r > 0u) {
            std::memcpy(d_piv_base, w_buf, static_cast<size_t>(plan->rank_r) * 64u);
        }
        if (w_overlaps_x && plan->free_f > 0u) {
            std::memcpy(d_stripe + static_cast<size_t>(p0 + plan->rank_r) * 64u,
                        if_buf, static_cast<size_t>(plan->free_f) * 64u);
        }
    } else {
        for (uint32_t i = 0u; i < plan->rank_r; ++i) {
            strip64_storeu(d_stripe + static_cast<size_t>(plan->C[p0 + plan->piv_cols[i]]) * 64u,
                           strip64_loadu(w_dst + static_cast<size_t>(i) * 64u));
        }
        for (uint32_t c = 0u; c < plan->free_f; ++c) {
            strip64_storeu(d_stripe + static_cast<size_t>(plan->C[p0 + plan->free_cols[c]]) * 64u,
                           strip64_loadu(if_buf + static_cast<size_t>(c) * 64u));
        }
    }
    if (!plan->group_four) {
        if (!use_composed_rhs && reidx && plan->u == 0u && (plan->has_piv4_tape() || plan->piv5_cols != nullptr)) {
            return true;
        }
        if (!use_composed_rhs && reidx && strip_len == 64u && plan->out_proj == nullptr && plan->u > 0u &&
            ((plan->pad_reidx & WH3_STRIP_FLAG_UNPEEL_MASK) != 0u) &&
            plan->has_piv4_tape()) {
            avx2_run_sparse_pivots(*plan, input_ptrs, off, strip_len, d_stripe, nullptr, true);
            return true;
        }
        avx2_run_sparse_pivots(*plan, input_ptrs, off, strip_len, d_stripe, nullptr);
    }
    return true;
}

#include "wh3_pivot_four.hpp"

template <typename ColIdx, typename Inputs>
#if defined(_MSC_VER)
__declspec(noinline)
#else
__attribute__((noinline))
#endif
bool avx2_solve_strip_64_schur_y_impl(const Wh3SparseStripPlanT<ColIdx>* plan,
                              Inputs input_ptrs, size_t off, size_t strip_len,
                              uint8_t* d_stripe, uint8_t* w_buf,
                              uint8_t* shared_stage, uint8_t* ab_buf) noexcept {
    if (strip_len > 64u || (strip_len & 7u) != 0u) {
        return false;
    }
    const uint32_t p0 = plan->p0, u = plan->u, q = plan->q, h = plan->h, h2_blk = plan->h2_blk;
    const bool reidx = (plan->reindexed_d_stripe != 0u);
    const __m256i vz = _mm256_setzero_si256();
    const __m256i v1b = _mm256_set1_epi64x(0x1B);

    uint8_t* const d_piv_base = d_stripe + static_cast<size_t>(p0) * 64u;
    const bool schur_y = reidx && (strip_len == 64u) &&
                         (plan->group_four == 0u) && (plan->checks_only == 0u) &&
                         (plan->out_proj == nullptr) &&
                         ((plan->pad_reidx & WH3_STRIP_FLAG_SCHUR_Y) != 0u);
    uint8_t* const y_stripe = schur_y ? w_buf : nullptr;
    const bool direct_w = reidx && (schur_y || w_buf == d_piv_base || (plan->rank_r & 7u) == 0u);
    uint8_t* const w_dst = direct_w ? d_piv_base : w_buf;
    const bool w_overlaps_x = direct_w && ((plan->rank_r & 7u) != 0u);

    const bool use_composed_rhs =
        (plan->composed_Z_panels != nullptr && plan->q_chk == 0u &&
         (plan->r_blk == 0u || plan->composed_W_panels != nullptr));

    if (use_composed_rhs) {
        // OPT-02: Precomputed small-K composed RHS panels directly from source packets
        const uint32_t k_blk = (plan->pkt_count + 7u) / 8u;
        for (uint32_t bk = 0u; bk < k_blk; ++bk) {
            const uint32_t base_r = bk * 8u;
            uint8_t* dp = shared_stage + static_cast<size_t>(bk) * 512u;
            // Unrolling all eight short-strip loads exhausts the YMM registers.
#if defined(__clang__)
#pragma clang loop unroll(disable)
#elif defined(__GNUC__)
#pragma GCC unroll 1
#endif
            for (uint32_t r = 0u; r < 8u; ++r) {
                strip64_storeu(dp + static_cast<size_t>(r) * 64u,
                               load_rhs_64(input_ptrs, plan->pkt_count, base_r + r, off, strip_len));
            }
#if defined(__clang__)
            // Don't carry the transpose masks across short-strip copies.
            avx2_transpose_8x64_blocks(dp, 1u);
#else
            avx2_transpose_8x64_inline(dp);
#endif
        }
        const uint8_t* cz_lut = plan->R_lut32;
        const uint8_t* cw_lut = (cz_lut != nullptr)
            ? (cz_lut + static_cast<size_t>(h2_blk) * k_blk * 32u)
            : nullptr;
        if (plan->r_blk > 0u) {
            avx2_panel_matvec_impl(w_dst, shared_stage, plan->composed_W_panels, plan->r_blk, k_blk, false, cw_lut);
        }
        avx2_panel_matvec_impl(ab_buf, shared_stage, plan->composed_Z_panels, h2_blk, k_blk, false, cz_lut);
        avx2_transpose_8x64_blocks(ab_buf, h2_blk);
    } else {
        if (!plan->group_four) {
            const size_t m3_padded = static_cast<size_t>(plan->m3_blk) * 8u;
            std::memset(shared_stage, 0, m3_padded * 64u);
            if (schur_y) {
                if (plan->n > p0) std::memset(y_stripe + static_cast<size_t>(p0) * 64u, 0, static_cast<size_t>(plan->n - p0) * 64u);
                if (plan->rank_r + plan->free_f < u && plan->n > p0) {
                    std::memset(d_stripe + static_cast<size_t>(p0) * 64u, 0, static_cast<size_t>(plan->n - p0) * 64u);
                }
                strip64_schur_pass1_pregathered(*plan, d_stripe, y_stripe, shared_stage);
            } else {
                if (reidx) {
                    if (plan->n > p0) std::memset(d_stripe + static_cast<size_t>(p0) * 64u, 0, static_cast<size_t>(plan->n - p0) * 64u);
                } else {
                    for (uint32_t i = 0u; i < u; ++i) strip64_storeu(d_stripe + static_cast<size_t>(plan->C[p0 + i]) * 64u, strip64_zero());
                }
                avx2_run_sparse_pivots(*plan, input_ptrs, off, strip_len, d_stripe, shared_stage);
            }
        }
        avx2_transpose_8x64_blocks(shared_stage, plan->m3_blk);
        avx2_panel_matvec_impl(ab_buf, shared_stage, plan->R_panels, h2_blk, plan->m3_blk, false, plan->R_lut32);

        const uint8_t* const p1_stripe = schur_y ? y_stripe : d_stripe;
        if (q > 0u) {
            const size_t e_padded = static_cast<size_t>(plan->q_blk) * 8u;
            const ColIdx* r5 = plan->res5_cols;
            const ColIdx* r6 = plan->res6_cols;
            for (uint32_t m_idx = 0u; m_idx < q; ++m_idx) {
                const uint32_t row = static_cast<uint32_t>(plan->O[p0 + m_idx]);
                Strip64 acc = load_rhs_64(input_ptrs, plan->pkt_count, row, off, strip_len);
                if (r5 != nullptr && row < plan->pkt_count) {
                    const Strip64 t01 = strip64_xor(strip64_loadu(p1_stripe + static_cast<size_t>(r5[0]) * 64u),
                                                    strip64_loadu(p1_stripe + static_cast<size_t>(r5[1]) * 64u));
                    const Strip64 t23 = strip64_xor(strip64_loadu(p1_stripe + static_cast<size_t>(r5[2]) * 64u),
                                                    strip64_loadu(p1_stripe + static_cast<size_t>(r5[3]) * 64u));
                    acc = strip64_xor(strip64_xor(t01, t23),
                                      strip64_xor(strip64_loadu(p1_stripe + static_cast<size_t>(r5[4]) * 64u), acc));
                    r5 += 5u;
                } else if (r6 != nullptr && row < plan->pkt_count) {
                    const Strip64 t01 = strip64_xor(strip64_loadu(p1_stripe + static_cast<size_t>(r6[0]) * 64u),
                                                    strip64_loadu(p1_stripe + static_cast<size_t>(r6[1]) * 64u));
                    const Strip64 t23 = strip64_xor(strip64_loadu(p1_stripe + static_cast<size_t>(r6[2]) * 64u),
                                                    strip64_loadu(p1_stripe + static_cast<size_t>(r6[3]) * 64u));
                    const Strip64 t45 = strip64_xor(strip64_loadu(p1_stripe + static_cast<size_t>(r6[4]) * 64u),
                                                    strip64_loadu(p1_stripe + static_cast<size_t>(r6[5]) * 64u));
                    r6 += 6u;
                    acc = strip64_xor(strip64_xor(t01, t23), strip64_xor(t45, acc));
                } else if (plan->max_supp_deg == 6u && row < plan->pkt_count) {
                    const ColIdx* cs = plan->rx_supp + static_cast<size_t>(row) * 6u;
                    const Strip64 t01 = strip64_xor(strip64_loadu(p1_stripe + static_cast<size_t>(cs[0]) * 64u),
                                                    strip64_loadu(p1_stripe + static_cast<size_t>(cs[1]) * 64u));
                    const Strip64 t23 = strip64_xor(strip64_loadu(p1_stripe + static_cast<size_t>(cs[2]) * 64u),
                                                    strip64_loadu(p1_stripe + static_cast<size_t>(cs[3]) * 64u));
                    acc = strip64_xor(strip64_xor(t01, t23),
                                      strip64_xor(strip64_loadu(p1_stripe + static_cast<size_t>(cs[4]) * 64u), acc));
                    if (cs[5] != col_sentinel<ColIdx>()) {
                        acc = strip64_xor(acc, strip64_loadu(p1_stripe + static_cast<size_t>(cs[5]) * 64u));
                    }
                } else {
                    const ColIdx* rcols = nullptr;
                    uint32_t rlen = 0u;
                    avx2_get_plan_row(*plan, row, &rcols, &rlen);
                    for (uint32_t t = 0u; t < rlen; ++t) {
                        acc = strip64_xor(acc, strip64_loadu(p1_stripe + static_cast<size_t>(rcols[t]) * 64u));
                    }
                }
                strip64_storeu(shared_stage + static_cast<size_t>(m_idx) * 64u, acc);
            }
            if (q < e_padded) std::memset(shared_stage + static_cast<size_t>(q) * 64u, 0, (e_padded - q) * 64u);
            avx2_transpose_8x64_blocks(shared_stage, plan->q_blk);
            if (plan->q_chk > 0u) {
                if (!avx2_panel_check_zero(shared_stage, plan->Q_bot_panels, plan->chk_blk, plan->q_blk)) {
                    return false;
                }
            }
            if (!schur_y && (plan->group_four == 0u) && reidx && strip_len == 64u &&
                plan->checks_only == 0u && plan->out_proj == nullptr && plan->u > 0u &&
                ((plan->pad_reidx & WH3_STRIP_FLAG_UNPEEL_MASK) != 0u) &&
                plan->has_piv4_tape()) {
                strip64_unpeel_inplace_backward(*plan, d_stripe);
            }
            if (plan->r_blk > 0u) {
                avx2_panel_matvec_impl(w_dst, shared_stage, plan->Q_top_panels, plan->r_blk, plan->q_blk, false);
            }
        } else if (!schur_y && (plan->group_four == 0u) && reidx && strip_len == 64u &&
                   plan->checks_only == 0u && plan->out_proj == nullptr && plan->u > 0u &&
                   ((plan->pad_reidx & WH3_STRIP_FLAG_UNPEEL_MASK) != 0u) &&
                   plan->has_piv4_tape()) {
            strip64_unpeel_inplace_backward(*plan, d_stripe);
        }

        if (plan->r_blk > 0u) avx2_panel_matvec_impl(ab_buf, w_dst, plan->U_p_panels, h2_blk, plan->r_blk, true);
        avx2_transpose_8x64_blocks(ab_buf, h2_blk);
    }

    uint8_t* rh_buf = ab_buf;
    uint8_t* if_buf = ab_buf + static_cast<size_t>(h) * 64u;
    for (uint32_t r = 0u; r < h; ++r) {
        const Strip64 ra = strip64_loadu(rh_buf + static_cast<size_t>(r) * 64u);
        const Strip64 rb = strip64_loadu(if_buf + static_cast<size_t>(r) * 64u);
        strip64_storeu(rh_buf + static_cast<size_t>(r) * 64u, strip64_xor(ra, avx2_gf64_xt_strip(rb, vz, v1b)));
    }

    uint8_t* x_out_buf = (plan->out_proj == nullptr && reidx && !w_overlaps_x)
        ? (d_stripe + static_cast<size_t>(p0 + plan->rank_r) * 64u) : if_buf;
    uint8_t* x_t_keep  = ((plan->rank_r > 0u || plan->out_proj != nullptr) && plan->free_f > 0u) ? shared_stage : nullptr;
    if (!avx2_execute_pencil_64_panels_impl(plan->pencil, plan->pencil_panels,
                                            plan->orig_A, plan->orig_B, rh_buf, x_out_buf,
                                            shared_stage, x_t_keep, plan->pencil_lut32)) {
        return false;
    }
    if (plan->checks_only != 0u) [[unlikely]] return true;
    if (const Wh3OutputProjPlan* proj = plan->out_proj; proj != nullptr) {
        if (!proj->folded && plan->rank_r > 0u && plan->free_f > 0u) {
            avx2_panel_matvec_impl(w_dst, x_t_keep, plan->Y_panels, plan->r_blk, plan->f_blk, true, plan->Y_lut32);
        }
        if (plan->r_blk > 0u) {
            avx2_panel_matvec_impl(ab_buf, w_dst, proj->M_p_panels, proj->m_blk, plan->r_blk, false, proj->M_p_lut32);
            if (plan->f_blk > 0u) {
                avx2_panel_matvec_impl(ab_buf, x_t_keep, proj->M_f_panels, proj->m_blk, plan->f_blk, true, proj->M_f_lut32);
            }
        } else if (plan->f_blk > 0u) {
            avx2_panel_matvec_impl(ab_buf, x_t_keep, proj->M_f_panels, proj->m_blk, plan->f_blk, false, proj->M_f_lut32);
        } else {
            std::memset(ab_buf, 0, static_cast<size_t>(proj->m_blk) * 512u);
        }
        avx2_transpose_8x64_blocks(ab_buf, proj->m_blk);
        std::memcpy(d_piv_base, ab_buf, static_cast<size_t>(proj->m_rows) * 64u);
        std::memset(d_piv_base + static_cast<size_t>(proj->m_rows) * 64u, 0, 64u);
        return true;
    }

    if (plan->rank_r > 0u) {
        if (plan->free_f > 0u) {
            avx2_panel_matvec_impl(w_dst, x_t_keep, plan->Y_panels, plan->r_blk, plan->f_blk, true, plan->Y_lut32);
        }
        avx2_transpose_8x64_blocks(w_dst, plan->r_blk);
    }

    if (reidx) {
        if (!direct_w && plan->rank_r > 0u) {
            std::memcpy(d_piv_base, w_buf, static_cast<size_t>(plan->rank_r) * 64u);
        }
        if (w_overlaps_x && plan->free_f > 0u) {
            std::memcpy(d_stripe + static_cast<size_t>(p0 + plan->rank_r) * 64u,
                        if_buf, static_cast<size_t>(plan->free_f) * 64u);
        }
    } else {
        for (uint32_t i = 0u; i < plan->rank_r; ++i) {
            strip64_storeu(d_stripe + static_cast<size_t>(plan->C[p0 + plan->piv_cols[i]]) * 64u,
                           strip64_loadu(w_dst + static_cast<size_t>(i) * 64u));
        }
        for (uint32_t c = 0u; c < plan->free_f; ++c) {
            strip64_storeu(d_stripe + static_cast<size_t>(plan->C[p0 + plan->free_cols[c]]) * 64u,
                           strip64_loadu(if_buf + static_cast<size_t>(c) * 64u));
        }
    }
    if (!plan->group_four) {
        if (!use_composed_rhs && schur_y) {
            if (plan->u == 0u) {
                for (uint32_t i = 0u; i < p0; ++i) {
                    strip64_storeu(d_stripe + static_cast<size_t>(i) * 64u,
                                   strip64_loadu(y_stripe + static_cast<size_t>(i) * 64u));
                }
                return true;
            }
            if (plan->has_piv4_tape()) {
                avx2_run_sparse_pivots(*plan, input_ptrs, off, strip_len, d_stripe, nullptr, true);
            } else {
                strip64_repeel_inplace_forward(*plan, d_stripe);
            }
            return true;
        }
        if (!use_composed_rhs && reidx && plan->u == 0u && (plan->has_piv4_tape() || plan->piv5_cols != nullptr)) {
            return true;
        }
        if (!use_composed_rhs && reidx && strip_len == 64u && plan->out_proj == nullptr && plan->u > 0u &&
            ((plan->pad_reidx & WH3_STRIP_FLAG_UNPEEL_MASK) != 0u) &&
            plan->has_piv4_tape()) {
            avx2_run_sparse_pivots(*plan, input_ptrs, off, strip_len, d_stripe, nullptr, true);
            return true;
        }
        avx2_run_sparse_pivots(*plan, input_ptrs, off, strip_len, d_stripe, nullptr);
    }
    return true;
}

#include "wh3_pivot_four.hpp"

bool avx2_solve_strip_64_u16(const Wh3SparseStripPlanU16* plan, const uint8_t* const* input_ptrs,
                             size_t off, size_t strip_len, uint8_t* d_stripe, uint8_t* w_buf,
                             uint8_t* shared_stage, uint8_t* ab_buf) noexcept {
    if ((plan->pad_reidx & WH3_STRIP_FLAG_SCHUR_Y) != 0u) [[unlikely]] {
        return avx2_solve_strip_64_schur_y_impl<uint16_t>(
            plan, input_ptrs, off, strip_len, d_stripe, w_buf, shared_stage, ab_buf);
    }
    if (plan->group_four) {
        return solve_four_strips(*plan, input_ptrs, off, d_stripe, w_buf, shared_stage, ab_buf,
                                 avx2_solve_strip_64_impl<uint16_t, const uint8_t* const*>);
    }
    if (plan->slot_inputs) {
        return avx2_solve_strip_64_impl<uint16_t>(plan, Wh3InputView{plan->slot_inputs}, off, strip_len, d_stripe, w_buf, shared_stage, ab_buf);
    }
    return avx2_solve_strip_64_impl<uint16_t>(plan, input_ptrs, off, strip_len, d_stripe, w_buf, shared_stage, ab_buf);
}

bool avx2_solve_strip_64_u32(const Wh3SparseStripPlanU32* plan, const uint8_t* const* input_ptrs,
                             size_t off, size_t strip_len, uint8_t* d_stripe, uint8_t* w_buf,
                             uint8_t* shared_stage, uint8_t* ab_buf) noexcept {
    if ((plan->pad_reidx & WH3_STRIP_FLAG_SCHUR_Y) != 0u) [[unlikely]] {
        return avx2_solve_strip_64_schur_y_impl<uint32_t>(
            plan, input_ptrs, off, strip_len, d_stripe, w_buf, shared_stage, ab_buf);
    }
    return avx2_solve_strip_64_impl<uint32_t>(plan, input_ptrs, off, strip_len, d_stripe, w_buf, shared_stage, ab_buf);
}

template <typename ColIdx>
void avx2_emit_sparse_64_impl(const uint8_t* d_stripe, const ColIdx* emit_cols, const uint32_t* dst_indices,
                              size_t count, uint32_t max_supp_deg, void* const* dst_ptrs,
                              uint8_t* dst_base, size_t dst_stride, size_t off, size_t strip_len) noexcept {
    const bool want_nt = ((max_supp_deg & WH3_EMIT_FLAG_STREAM_NT) != 0u) && (strip_len == 64u);
    const bool need_sfence = ((max_supp_deg & WH3_EMIT_FLAG_STREAM_NT_NOFENCE) == 0u);
    const uint32_t deg = max_supp_deg & 0xFFu;
    const bool lookahead = (max_supp_deg & WH3_EMIT_FLAG_PREFETCH) && count >= 64u;
    auto store_nt64 = [](uint8_t* p, Strip64 v) noexcept {
        _mm256_stream_si256(reinterpret_cast<__m256i*>(p), v.lo);
        _mm256_stream_si256(reinterpret_cast<__m256i*>(p + 32u), v.hi);
    };
    auto store_nt_checked = [&](uint8_t* p, Strip64 v) noexcept {
        if ((reinterpret_cast<uintptr_t>(p) & 63u) == 0u) store_nt64(p, v);
        else strip64_storeu(p, v);
    };

    if (strip_len == 64u && deg == 5u && dst_ptrs != nullptr && dst_indices == nullptr && !want_nt) {
        size_t i = 0u;
        for (; i + 1u < count; i += 2u) {
            const ColIdx* c0 = emit_cols + i * 5u;
            if (lookahead && i + 7u < count) {
                prefetch_support(d_stripe, c0 + 30u, 5u);
                prefetch_support(d_stripe, c0 + 35u, 5u);
            }
            const ColIdx* c1 = c0 + 5u;
            const Strip64 a0 = strip64_xor(strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(c0[0]) * 64u),
                                                       strip64_loadu(d_stripe + static_cast<size_t>(c0[1]) * 64u)),
                                           strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(c0[2]) * 64u),
                                                       strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(c0[3]) * 64u),
                                                                   strip64_loadu(d_stripe + static_cast<size_t>(c0[4]) * 64u))));
            const Strip64 a1 = strip64_xor(strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(c1[0]) * 64u),
                                                       strip64_loadu(d_stripe + static_cast<size_t>(c1[1]) * 64u)),
                                           strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(c1[2]) * 64u),
                                                       strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(c1[3]) * 64u),
                                                                   strip64_loadu(d_stripe + static_cast<size_t>(c1[4]) * 64u))));
            strip64_storeu(static_cast<uint8_t*>(dst_ptrs[i]) + off, a0);
            strip64_storeu(static_cast<uint8_t*>(dst_ptrs[i + 1u]) + off, a1);
        }
        if (i < count) {
            const ColIdx* cs = emit_cols + i * 5u;
            const Strip64 a = strip64_xor(strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(cs[0]) * 64u),
                                                      strip64_loadu(d_stripe + static_cast<size_t>(cs[1]) * 64u)),
                                          strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(cs[2]) * 64u),
                                                      strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(cs[3]) * 64u),
                                                                  strip64_loadu(d_stripe + static_cast<size_t>(cs[4]) * 64u))));
            strip64_storeu(static_cast<uint8_t*>(dst_ptrs[i]) + off, a);
        }
        return;
    }

    if (strip_len == 64u && deg == 6u && dst_ptrs != nullptr && dst_indices == nullptr && !want_nt) {
        auto emit_one_6 = [&](const ColIdx* cs) noexcept -> Strip64 {
            Strip64 acc = strip64_xor(strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(cs[0]) * 64u),
                                                  strip64_loadu(d_stripe + static_cast<size_t>(cs[1]) * 64u)),
                                      strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(cs[2]) * 64u),
                                                  strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(cs[3]) * 64u),
                                                              strip64_loadu(d_stripe + static_cast<size_t>(cs[4]) * 64u))));
            if (cs[5] != col_sentinel<ColIdx>()) {
                acc = strip64_xor(acc, strip64_loadu(d_stripe + static_cast<size_t>(cs[5]) * 64u));
            }
            return acc;
        };
        size_t i = 0u;
        for (; i + 1u < count; i += 2u) {
            if (i + 13u < count) {
                _mm_prefetch(static_cast<const char*>(dst_ptrs[i + 12u]) + off, _MM_HINT_T0);
                _mm_prefetch(static_cast<const char*>(dst_ptrs[i + 13u]) + off, _MM_HINT_T0);
            }
            if (lookahead && i + 7u < count) {
                prefetch_support(d_stripe, emit_cols + (i + 6u) * 6u, 6u);
                prefetch_support(d_stripe, emit_cols + (i + 7u) * 6u, 6u);
            }
            const Strip64 a0 = emit_one_6(emit_cols + i * 6u);
            const Strip64 a1 = emit_one_6(emit_cols + (i + 1u) * 6u);
            strip64_storeu(static_cast<uint8_t*>(dst_ptrs[i]) + off, a0);
            strip64_storeu(static_cast<uint8_t*>(dst_ptrs[i + 1u]) + off, a1);
        }
        if (i < count) strip64_storeu(static_cast<uint8_t*>(dst_ptrs[i]) + off, emit_one_6(emit_cols + i * 6u));
        return;
    }

    if (want_nt) {
        const bool aligned_base = (dst_ptrs == nullptr) &&
            ((reinterpret_cast<uintptr_t>(dst_base + off) & 63u) == 0u) &&
            ((dst_stride & 63u) == 0u);
        for (size_t i = 0u; i < count; ++i) {
            const ColIdx* cs = emit_cols + i * deg;
            if (lookahead && i + 6u < count) prefetch_support(d_stripe, cs + 6u * deg, deg);
            Strip64 acc = strip64_xor(strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(cs[0]) * 64u),
                                                  strip64_loadu(d_stripe + static_cast<size_t>(cs[1]) * 64u)),
                                      strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(cs[2]) * 64u),
                                                  strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(cs[3]) * 64u),
                                                              strip64_loadu(d_stripe + static_cast<size_t>(cs[4]) * 64u))));
            if (deg == 6u && cs[5] != col_sentinel<ColIdx>()) {
                acc = strip64_xor(acc, strip64_loadu(d_stripe + static_cast<size_t>(cs[5]) * 64u));
            }
            const size_t slot = (dst_indices != nullptr) ? static_cast<size_t>(dst_indices[i]) : i;
            if (aligned_base) {
                store_nt64(dst_base + slot * dst_stride + off, acc);
            } else {
                uint8_t* dst = (dst_ptrs != nullptr) ? static_cast<uint8_t*>(dst_ptrs[slot]) : (dst_base + slot * dst_stride);
                store_nt_checked(dst + off, acc);
            }
        }
        if (need_sfence) _mm_sfence();
        return;
    }

    for (size_t i = 0u; i < count; ++i) {
        const ColIdx* cs = emit_cols + i * deg;
        if (lookahead && i + 6u < count) prefetch_support(d_stripe, cs + 6u * deg, deg);
        Strip64 acc = strip64_xor(strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(cs[0]) * 64u),
                                              strip64_loadu(d_stripe + static_cast<size_t>(cs[1]) * 64u)),
                                  strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(cs[2]) * 64u),
                                              strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(cs[3]) * 64u),
                                                          strip64_loadu(d_stripe + static_cast<size_t>(cs[4]) * 64u))));
        if (deg == 6u && cs[5] != col_sentinel<ColIdx>()) {
            acc = strip64_xor(acc, strip64_loadu(d_stripe + static_cast<size_t>(cs[5]) * 64u));
        }
        const size_t slot = (dst_indices != nullptr) ? static_cast<size_t>(dst_indices[i]) : i;
        uint8_t* dst = (dst_ptrs != nullptr) ? static_cast<uint8_t*>(dst_ptrs[slot]) : (dst_base + slot * dst_stride);
        store_strip_len(dst + off, acc, strip_len);
    }
}

void avx2_emit_sparse_64_u16(const uint8_t* d_stripe, const uint16_t* emit_cols, const uint32_t* dst_indices,
                             size_t count, uint32_t max_supp_deg, void* const* dst_ptrs,
                             uint8_t* dst_base, size_t dst_stride, size_t off, size_t strip_len) noexcept {
    avx2_emit_sparse_64_impl<uint16_t>(
        d_stripe, emit_cols, dst_indices, count, max_supp_deg, dst_ptrs, dst_base, dst_stride, off, strip_len);
}

void avx2_emit_sparse_64_u32(const uint8_t* d_stripe, const uint32_t* emit_cols, const uint32_t* dst_indices,
                             size_t count, uint32_t max_supp_deg, void* const* dst_ptrs,
                             uint8_t* dst_base, size_t dst_stride, size_t off, size_t strip_len) noexcept {
    avx2_emit_sparse_64_impl<uint32_t>(
        d_stripe, emit_cols, dst_indices, count, max_supp_deg, dst_ptrs, dst_base, dst_stride, off, strip_len);
}

const Wh3KernelTable kAvx2Table = {
    "AVX2",
    static_cast<uint32_t>(WirehairV3Isa_AVX2),
    0u,
    &avx2_xor_row,
    &avx2_xor_row_copy,
    &avx2_gf64_mul_64,
    &avx2_gf64_xt_64,
    &avx2_siphash24_batch,
    &avx2_siphash24_counter_batch,
    &avx2_sample_pc_support_retry0_u16,
    &avx2_sample_pc_support_retry0_u32,
    &avx2_symbolic_f_and_h_u16,
    &avx2_symbolic_f_and_h_u32,
    &avx2_m4ri_rref,
    &avx2_reverse_tag_prop_96_u16,
    &avx2_reverse_tag_prop_96_u32,
    &avx2_solve_strip_64_u16,
    &avx2_solve_strip_64_u32,
    &avx2_emit_sparse_64_u16,
    &avx2_emit_sparse_64_u32
};

[[maybe_unused]] const Wh3IsaTestHooks kAvx2TestHooks = {
    "AVX2",
    static_cast<uint32_t>(WirehairV3Isa_AVX2),
    0u,
    &avx2_xor_64,
    &avx2_or_reduce_64,
    &avx2_transpose_8x64,
    &avx2_panel_matvec_64,
    &avx2_panel_matvec_xor_64,
    &avx2_gf64_xt_xor_64,
    &avx2_gf64_xor_xt_64,
    &avx2_execute_pencil_64,
    &avx2_execute_pencil_64_panels
};

#define WH3_MULTI_AVX2 1
#include "wh3_multi_stripes.hpp"
#undef WH3_MULTI_AVX2

}  // namespace

void wh3_emit_multi_stripes_u16_avx2(const uint8_t* table, size_t ds, const uint16_t* cols,
                                     uint32_t count, uint32_t deg, uint8_t* out, size_t stride,
                                     size_t off, uint32_t num_s, bool stream_nt, bool fence_nt) noexcept {
    wh3_emit_multi_stripes_dispatch<uint16_t>(table, ds, cols, count, deg, out, stride, off, num_s, stream_nt, fence_nt);
}

void wh3_emit_multi_stripes_u32_avx2(const uint8_t* table, size_t ds, const uint32_t* cols,
                                     uint32_t count, uint32_t deg, uint8_t* out, size_t stride,
                                     size_t off, uint32_t num_s, bool stream_nt, bool fence_nt) noexcept {
    wh3_emit_multi_stripes_dispatch<uint32_t>(table, ds, cols, count, deg, out, stride, off, num_s, stream_nt, fence_nt);
}

void wh3_emit_four_avx2(const uint64_t* w, const uint8_t* const* src, uint32_t k,
                              size_t lanes, uint8_t* dst, size_t stride) noexcept {
    emit_four_dense<PclmulFour>(w, src, k, lanes, dst, stride);
}

void wh3_emit_direct_w_avx2(const uint64_t* w_coeffs,
               const uint8_t* const* src_ptrs,
               uint32_t k,
               size_t num_u64_lanes,
               uint8_t* dst) noexcept {
    if (num_u64_lanes == 0u) return;
    const __m128i vpoly = _mm_set1_epi64x(0x1BLL);
    auto reduce_pair = [&](__m128i ae, __m128i ao) noexcept -> __m128i {
        const __m128i m1e = _mm_clmulepi64_si128(ae,  vpoly, 0x01);
        const __m128i m2e = _mm_clmulepi64_si128(m1e, vpoly, 0x01);
        const __m128i re  = _mm_xor_si128(ae, _mm_xor_si128(m1e, m2e));
        const __m128i m1o = _mm_clmulepi64_si128(ao,  vpoly, 0x01);
        const __m128i m2o = _mm_clmulepi64_si128(m1o, vpoly, 0x01);
        const __m128i ro  = _mm_xor_si128(ao, _mm_xor_si128(m1o, m2o));
        return _mm_unpacklo_epi64(re, ro);
    };

    size_t lane = 0u;
    for (; lane + 4u <= num_u64_lanes; lane += 4u) {
        const size_t off = lane * 8u;
        __m128i ae0 = _mm_setzero_si128();
        __m128i ao0 = _mm_setzero_si128();
        __m128i ae1 = _mm_setzero_si128();
        __m128i ao1 = _mm_setzero_si128();
        for (uint32_t j = 0u; j < k; ++j) {
            const uint64_t c = w_coeffs[j];
            const __m128i vc = _mm_set1_epi64x(static_cast<long long>(c));
            const uint8_t* sp = src_ptrs[j] + off;
            const __m128i s0 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(sp));
            const __m128i s1 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(sp + 16u));
            ae0 = _mm_xor_si128(ae0, _mm_clmulepi64_si128(s0, vc, 0x00));
            ao0 = _mm_xor_si128(ao0, _mm_clmulepi64_si128(s0, vc, 0x11));
            ae1 = _mm_xor_si128(ae1, _mm_clmulepi64_si128(s1, vc, 0x00));
            ao1 = _mm_xor_si128(ao1, _mm_clmulepi64_si128(s1, vc, 0x11));
        }
        _mm_storeu_si128(reinterpret_cast<__m128i*>(dst + off),       reduce_pair(ae0, ao0));
        _mm_storeu_si128(reinterpret_cast<__m128i*>(dst + off + 16u), reduce_pair(ae1, ao1));
    }
    if (lane + 2u <= num_u64_lanes) {
        const size_t off = lane * 8u;
        __m128i ae = _mm_setzero_si128();
        __m128i ao = _mm_setzero_si128();
        for (uint32_t j = 0u; j < k; ++j) {
            const uint64_t c = w_coeffs[j];
            const __m128i vc = _mm_set1_epi64x(static_cast<long long>(c));
            const __m128i s0 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(src_ptrs[j] + off));
            ae = _mm_xor_si128(ae, _mm_clmulepi64_si128(s0, vc, 0x00));
            ao = _mm_xor_si128(ao, _mm_clmulepi64_si128(s0, vc, 0x11));
        }
        _mm_storeu_si128(reinterpret_cast<__m128i*>(dst + off), reduce_pair(ae, ao));
        lane += 2u;
    }
    if (lane < num_u64_lanes) {
        const size_t off = lane * 8u;
        __m128i ae = _mm_setzero_si128();
        for (uint32_t j = 0u; j < k; ++j) {
            const uint64_t c = w_coeffs[j];
            const __m128i vc = _mm_cvtsi64_si128(static_cast<long long>(c));
            const __m128i s0 = _mm_loadl_epi64(reinterpret_cast<const __m128i*>(src_ptrs[j] + off));
            ae = _mm_xor_si128(ae, _mm_clmulepi64_si128(s0, vc, 0x00));
        }
        const __m128i m1 = _mm_clmulepi64_si128(ae, vpoly, 0x01);
        const __m128i m2 = _mm_clmulepi64_si128(m1, vpoly, 0x01);
        _mm_storel_epi64(reinterpret_cast<__m128i*>(dst + off), _mm_xor_si128(ae, _mm_xor_si128(m1, m2)));
    }
}

const Wh3KernelTable* get_wh3_kernels_avx2() noexcept {
    return &kAvx2Table;
}

#if defined(WH3_TEST_HOOKS)
const Wh3IsaTestHooks* get_wh3_test_hooks_avx2() noexcept {
    return &kAvx2TestHooks;
}
#endif

}  // namespace v3
}  // namespace wirehair

#if defined(WH3_AVX2_CLANG_ATTR_PUSHED)
#pragma clang attribute pop
#undef WH3_AVX2_CLANG_ATTR_PUSHED
#endif

#endif  // x86_64
