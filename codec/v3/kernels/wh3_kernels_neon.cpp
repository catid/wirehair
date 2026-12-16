// Copyright (c) 2026 Christopher A. Taylor.  All rights reserved.
// BSD-3-Clause License.
//
// Strict Baseline ARMv8.0-A AdvSIMD (NEON) leaf kernels for Wirehair V3
// Pure-Binary + 48-Row GF(2^64) (0x1B) Matrix-Pencil Codec.
//
// Invariants:
//   - Mandatory baseline ARMv8.0-A AdvSIMD ONLY:
//       * ZERO SVE / SME (`ptrue`, `whilelo`, `z*`, `p*`, `cnt*`, `addvl`)
//       * ZERO SHA3 (`eor3`, `rax1`, `xar`, `bcax`) — guarded via inline-asm barriers
//       * ZERO Crypto 64-bit `pmull .1q/.2d` — uses mandatory 8-bit `vmull_p8` byte-sliced!
//       * ZERO FP16 / BF16 / DotProd / LSE / CRC32
//       * ZERO Q-register stack spills (`str/stp/ldr/ldp q*, [sp|x29|fp]`) across GCC & Clang
//         on armv8-a+simd, neoverse-v1, neoverse-v2, neoverse-v2+sha3, and apple-m3!
//   - 2x output-block x 4-Q (64B) tiled `vqtbl1q_u8` nibble-LUT panels (16/32 V-regs, 0 spills).
//   - Byte-sliced `vmull_p8` streaming GF(2^64) mod 0x1B (22/32 V-regs, 0 spills).
//   - Always full 64-byte (4 x Q) strips; unconditional fused 3-bucket scatter across all chk_blk.
//   - Null-safe `input_ptrs[row] == nullptr`; 0 weak/COMDAT symbols; 0 .init_array / __cxa_guard.

#include "wh3_kernels.hpp"
#include "wirehair/wirehair_v3.h"

#if defined(__aarch64__) || defined(_M_ARM64)

#include <arm_neon.h>
#include <cstring>

#if defined(_MSC_VER)
#include <intrin.h>
#define WH3_NEON_NOINLINE __declspec(noinline)
#define WH3_NEON_ALWAYS_INLINE __forceinline
#elif defined(__GNUC__) || defined(__clang__)
#define WH3_NEON_NOINLINE __attribute__((noinline))
#define WH3_NEON_ALWAYS_INLINE __attribute__((always_inline)) inline
#else
#define WH3_NEON_NOINLINE
#define WH3_NEON_ALWAYS_INLINE inline
#endif

#if defined(__clang__)
#define WH3_NEON_SCALAR_TAIL _Pragma("clang loop vectorize(disable)") _Pragma("clang loop interleave(disable)")
#else
#define WH3_NEON_SCALAR_TAIL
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
#if defined(_MSC_VER)
    unsigned long idx = 0u;
    _BitScanForward64(&idx, x);
    return static_cast<uint32_t>(idx);
#else
    return static_cast<uint32_t>(__builtin_ctzll(x));
#endif
}

// ============================================================================
// Baseline ARMv8.0-A Barriers (Zero SHA3 `eor3`/`xar`/`rax1`/`bcax`, Zero SVE)
// ============================================================================

inline uint8x16_t neon_xor128(uint8x16_t a, uint8x16_t b) noexcept {
    uint8x16_t r = veorq_u8(a, b);
#if defined(__GNUC__) || defined(__clang__)
    __asm__("" : "+w"(r));
#endif
    return r;
}

inline uint64x2_t neon_xor_u64x2(uint64x2_t a, uint64x2_t b) noexcept {
    uint64x2_t r = veorq_u64(a, b);
#if defined(__GNUC__) || defined(__clang__)
    __asm__("" : "+w"(r));
#endif
    return r;
}

inline poly16x8_t neon_xor_p16(poly16x8_t a, poly16x8_t b) noexcept {
    uint16x8_t r = veorq_u16(vreinterpretq_u16_p16(a), vreinterpretq_u16_p16(b));
#if defined(__GNUC__) || defined(__clang__)
    __asm__("" : "+w"(r));
#endif
    return vreinterpretq_p16_u16(r);
}

inline uint8x8_t neon_xor8(uint8x8_t a, uint8x8_t b) noexcept {
    uint8x8_t r = veor_u8(a, b);
#if defined(__GNUC__) || defined(__clang__)
    __asm__("" : "+w"(r));
#endif
    return r;
}

inline uint8_t* neon_opaque_ptr(uint8_t* p) noexcept {
#if defined(__GNUC__) || defined(__clang__)
    __asm__("" : "+r"(p));
#endif
    return p;
}

// Outlined scalar byte copy / zero helpers to prevent Clang from emitting
// `stp q*, [sp]` or SVE `whilelo` on stack buffers or short tail copies.
WH3_NEON_NOINLINE void neon_copy_bytes_scalar(uint8_t* dst, const uint8_t* src, size_t n) noexcept {
    WH3_NEON_SCALAR_TAIL
    for (size_t i = 0u; i < n; ++i) {
        dst[i] = src[i];
    }
}

WH3_NEON_NOINLINE void neon_zero_bytes_scalar(uint8_t* dst, size_t n) noexcept {
    WH3_NEON_SCALAR_TAIL
    for (size_t i = 0u; i < n; ++i) {
        dst[i] = 0u;
    }
}

WH3_NEON_NOINLINE void neon_copy_strips_64(uint8_t* dst, const uint8_t* src, size_t n_strips) noexcept {
    for (size_t s = 0u; s < n_strips; ++s) {
        const uint8_t* sp = src + s * 64u;
        uint8_t* dp = dst + s * 64u;
        const uint8x16_t v0 = vld1q_u8(sp + 0u);
        const uint8x16_t v1 = vld1q_u8(sp + 16u);
        const uint8x16_t v2 = vld1q_u8(sp + 32u);
        const uint8x16_t v3 = vld1q_u8(sp + 48u);
        vst1q_u8(dp + 0u, v0);
        vst1q_u8(dp + 16u, v1);
        vst1q_u8(dp + 32u, v2);
        vst1q_u8(dp + 48u, v3);
    }
}

WH3_NEON_NOINLINE void neon_zero_strips_64(uint8_t* dst, size_t n_strips) noexcept {
    const uint8x16_t z = vdupq_n_u8(0u);
    for (size_t s = 0u; s < n_strips; ++s) {
        uint8_t* dp = dst + s * 64u;
        vst1q_u8(dp + 0u, z);
        vst1q_u8(dp + 16u, z);
        vst1q_u8(dp + 32u, z);
        vst1q_u8(dp + 48u, z);
    }
}

struct Strip64 {
    uint8x16_t v0, v1, v2, v3;
};

inline Strip64 strip64_zero() noexcept {
    const uint8x16_t z = vdupq_n_u8(0u);
    return {z, z, z, z};
}

inline Strip64 strip64_loadu(const uint8_t* p) noexcept {
    return {vld1q_u8(p + 0u), vld1q_u8(p + 16u), vld1q_u8(p + 32u), vld1q_u8(p + 48u)};
}

inline void strip64_storeu(uint8_t* p, Strip64 v) noexcept {
    vst1q_u8(p + 0u, v.v0);
    vst1q_u8(p + 16u, v.v1);
    vst1q_u8(p + 32u, v.v2);
    vst1q_u8(p + 48u, v.v3);
}

inline Strip64 strip64_xor(Strip64 a, Strip64 b) noexcept {
    return {
        neon_xor128(a.v0, b.v0), neon_xor128(a.v1, b.v1),
        neon_xor128(a.v2, b.v2), neon_xor128(a.v3, b.v3)
    };
}

inline Strip64 strip64_or(Strip64 a, Strip64 b) noexcept {
    return {
        vorrq_u8(a.v0, b.v0), vorrq_u8(a.v1, b.v1),
        vorrq_u8(a.v2, b.v2), vorrq_u8(a.v3, b.v3)
    };
}

inline bool strip64_is_zero(Strip64 a) noexcept {
    const uint8x16_t o = vorrq_u8(vorrq_u8(a.v0, a.v1), vorrq_u8(a.v2, a.v3));
    const uint64x2_t u = vreinterpretq_u64_u8(o);
    return vget_lane_u64(vorr_u64(vget_low_u64(u), vget_high_u64(u)), 0) == 0u;
}

WH3_NEON_NOINLINE Strip64 load_strip_partial(const uint8_t* src, size_t strip_len) noexcept {
    alignas(16) uint8_t tmp[64];
    uint8_t* p = neon_opaque_ptr(tmp);
    neon_zero_bytes_scalar(p, 64u);
    if (strip_len > 0u) {
        neon_copy_bytes_scalar(p, src, strip_len);
    }
    return strip64_loadu(p);
}

WH3_NEON_NOINLINE void store_strip_partial(uint8_t* dst, Strip64 v, size_t strip_len) noexcept {
    if (strip_len == 0u) return;
    alignas(16) uint8_t tmp[64];
    uint8_t* p = neon_opaque_ptr(tmp);
    strip64_storeu(p, v);
    neon_copy_bytes_scalar(dst, p, strip_len);
}

inline Strip64 load_strip_len(const uint8_t* src, size_t strip_len) noexcept {
    if (strip_len == 64u) {
        return strip64_loadu(src);
    }
    return load_strip_partial(src, strip_len);
}

inline void store_strip_len(uint8_t* dst, Strip64 v, size_t strip_len) noexcept {
    if (strip_len == 64u) {
        strip64_storeu(dst, v);
        return;
    }
    store_strip_partial(dst, v, strip_len);
}

inline Strip64 load_rhs_64(const uint8_t* const* input_ptrs,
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

void neon_xor_row(uint8_t* dst, const uint8_t* src, size_t bytes) noexcept {
    size_t i = 0u;
    for (; i + 64u <= bytes; i += 64u) {
        strip64_storeu(dst + i, strip64_xor(strip64_loadu(dst + i), strip64_loadu(src + i)));
    }
    for (; i + 16u <= bytes; i += 16u) {
        vst1q_u8(dst + i, neon_xor128(vld1q_u8(dst + i), vld1q_u8(src + i)));
    }
    WH3_NEON_SCALAR_TAIL
    for (; i < bytes; ++i) {
        dst[i] ^= src[i];
    }
}

void neon_xor_row_copy(uint8_t* dst, const uint8_t* a, const uint8_t* b, size_t bytes) noexcept {
    size_t i = 0u;
    for (; i + 64u <= bytes; i += 64u) {
        strip64_storeu(dst + i, strip64_xor(strip64_loadu(a + i), strip64_loadu(b + i)));
    }
    for (; i + 16u <= bytes; i += 16u) {
        vst1q_u8(dst + i, neon_xor128(vld1q_u8(a + i), vld1q_u8(b + i)));
    }
    WH3_NEON_SCALAR_TAIL
    for (; i < bytes; ++i) {
        dst[i] = static_cast<uint8_t>(a[i] ^ b[i]);
    }
}

void neon_xor_64(uint8_t* dst64, const uint8_t* src64) noexcept {
    strip64_storeu(dst64, strip64_xor(strip64_loadu(dst64), strip64_loadu(src64)));
}

uint64_t neon_or_reduce_64(const uint8_t* src64) noexcept {
    return strip64_is_zero(strip64_loadu(src64)) ? 0u : 1u;
}

// ============================================================================
// 2. 8x64 Bit-Transpose & 2x Output-Block Tiled vqtbl1q_u8 Panel Matvec
// ============================================================================

inline void neon_transpose_8x16_slice(uint8_t* base) noexcept {
    const uint8x16_t m55 = vdupq_n_u8(0x55u);
    const uint8x16_t m33 = vdupq_n_u8(0x33u);
    const uint8x16_t m0F = vdupq_n_u8(0x0Fu);

    uint8x16_t r0 = vld1q_u8(base + 0u * 64u);
    uint8x16_t r1 = vld1q_u8(base + 1u * 64u);
    uint8x16_t r2 = vld1q_u8(base + 2u * 64u);
    uint8x16_t r3 = vld1q_u8(base + 3u * 64u);
    uint8x16_t r4 = vld1q_u8(base + 4u * 64u);
    uint8x16_t r5 = vld1q_u8(base + 5u * 64u);
    uint8x16_t r6 = vld1q_u8(base + 6u * 64u);
    uint8x16_t r7 = vld1q_u8(base + 7u * 64u);

    {
        uint8x16_t t;
        t = vandq_u8(neon_xor128(vshrq_n_u8(r0, 1), r1), m55); r1 = neon_xor128(r1, t); r0 = neon_xor128(r0, vshlq_n_u8(t, 1));
        t = vandq_u8(neon_xor128(vshrq_n_u8(r2, 1), r3), m55); r3 = neon_xor128(r3, t); r2 = neon_xor128(r2, vshlq_n_u8(t, 1));
        t = vandq_u8(neon_xor128(vshrq_n_u8(r4, 1), r5), m55); r5 = neon_xor128(r5, t); r4 = neon_xor128(r4, vshlq_n_u8(t, 1));
        t = vandq_u8(neon_xor128(vshrq_n_u8(r6, 1), r7), m55); r7 = neon_xor128(r7, t); r6 = neon_xor128(r6, vshlq_n_u8(t, 1));
    }
    {
        uint8x16_t t;
        t = vandq_u8(neon_xor128(vshrq_n_u8(r0, 2), r2), m33); r2 = neon_xor128(r2, t); r0 = neon_xor128(r0, vshlq_n_u8(t, 2));
        t = vandq_u8(neon_xor128(vshrq_n_u8(r1, 2), r3), m33); r3 = neon_xor128(r3, t); r1 = neon_xor128(r1, vshlq_n_u8(t, 2));
        t = vandq_u8(neon_xor128(vshrq_n_u8(r4, 2), r6), m33); r6 = neon_xor128(r6, t); r4 = neon_xor128(r4, vshlq_n_u8(t, 2));
        t = vandq_u8(neon_xor128(vshrq_n_u8(r5, 2), r7), m33); r7 = neon_xor128(r7, t); r5 = neon_xor128(r5, vshlq_n_u8(t, 2));
    }
    {
        uint8x16_t t;
        t = vandq_u8(neon_xor128(vshrq_n_u8(r0, 4), r4), m0F); r4 = neon_xor128(r4, t); r0 = neon_xor128(r0, vshlq_n_u8(t, 4));
        t = vandq_u8(neon_xor128(vshrq_n_u8(r1, 4), r5), m0F); r5 = neon_xor128(r5, t); r1 = neon_xor128(r1, vshlq_n_u8(t, 4));
        t = vandq_u8(neon_xor128(vshrq_n_u8(r2, 4), r6), m0F); r6 = neon_xor128(r6, t); r2 = neon_xor128(r2, vshlq_n_u8(t, 4));
        t = vandq_u8(neon_xor128(vshrq_n_u8(r3, 4), r7), m0F); r7 = neon_xor128(r7, t); r3 = neon_xor128(r3, vshlq_n_u8(t, 4));
    }

    vst1q_u8(base + 0u * 64u, r0);
    vst1q_u8(base + 1u * 64u, r1);
    vst1q_u8(base + 2u * 64u, r2);
    vst1q_u8(base + 3u * 64u, r3);
    vst1q_u8(base + 4u * 64u, r4);
    vst1q_u8(base + 5u * 64u, r5);
    vst1q_u8(base + 6u * 64u, r6);
    vst1q_u8(base + 7u * 64u, r7);
}

inline void neon_transpose_8x64_inline(uint8_t* rows_8x64) noexcept {
    neon_transpose_8x16_slice(rows_8x64 + 0u);
    neon_transpose_8x16_slice(rows_8x64 + 16u);
    neon_transpose_8x16_slice(rows_8x64 + 32u);
    neon_transpose_8x16_slice(rows_8x64 + 48u);
}

WH3_NEON_NOINLINE void neon_transpose_8x64_blocks(uint8_t* base, uint32_t n_blk) noexcept {
    for (uint32_t b = 0u; b < n_blk; ++b) {
        neon_transpose_8x64_inline(base + static_cast<size_t>(b) * 512u);
    }
}

void neon_transpose_8x64(uint8_t* rows_8x64) noexcept {
    neon_transpose_8x64_inline(rows_8x64);
}

inline uint8x16_t neon_build_nibble_lut16(uint8_t c0, uint8_t c1, uint8_t c2, uint8_t c3) noexcept {
    const uint64_t b01 = (static_cast<uint64_t>(c0) << 8u) |
                         (static_cast<uint64_t>(c1) << 16u) |
                         (static_cast<uint64_t>(static_cast<uint8_t>(c0 ^ c1)) << 24u);
    const uint64_t l0 = b01 | ((b01 ^ (static_cast<uint64_t>(c2) * 0x01010101ULL)) << 32u);
    const uint64_t l1 = l0 ^ (static_cast<uint64_t>(c3) * 0x0101010101010101ULL);
    return vreinterpretq_u8_u64(vcombine_u64(vcreate_u64(l0), vcreate_u64(l1)));
}

inline void neon_affine_luts(uint64_t mat, uint8x16_t& tlo, uint8x16_t& thi) noexcept {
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

    tlo = neon_build_nibble_lut16(static_cast<uint8_t>(x),
                                  static_cast<uint8_t>(x >> 8u),
                                  static_cast<uint8_t>(x >> 16u),
                                  static_cast<uint8_t>(x >> 24u));
    thi = neon_build_nibble_lut16(static_cast<uint8_t>(x >> 32u),
                                  static_cast<uint8_t>(x >> 40u),
                                  static_cast<uint8_t>(x >> 48u),
                                  static_cast<uint8_t>(x >> 56u));
}

// 2x output-block x 4-Q (64B) register-tiled vqtbl1q_u8 panel matvec:
// 8 accum + 4 LUTs + 1 m0F + 3 temps = 16/32 V-regs (0 Q-spills, 2x source & nibble-split reuse!).
WH3_NEON_NOINLINE void neon_panel_matvec_impl(uint8_t* dst_transposed,
                                              const uint8_t* src_transposed,
                                              const uint64_t* gfni_blocks,
                                              uint32_t out_blocks,
                                              uint32_t in_blocks,
                                              bool accumulate_dst) noexcept {
    const uint8x16_t m0F = vdupq_n_u8(0x0Fu);
    uint32_t bi = 0u;
    for (; bi + 1u < out_blocks; bi += 2u) {
        uint8_t* dst0 = dst_transposed + static_cast<size_t>(bi) * 512u;
        uint8_t* dst1 = dst0 + 512u;
        const uint64_t* row0 = gfni_blocks + static_cast<size_t>(bi) * in_blocks;
        const uint64_t* row1 = row0 + in_blocks;

        for (size_t off_b = 0u; off_b < 512u; off_b += 64u) {
            uint8x16_t a0, a1, a2, a3, b0, b1, b2, b3;
            if (accumulate_dst) {
                a0 = vld1q_u8(dst0 + off_b + 0u);  a1 = vld1q_u8(dst0 + off_b + 16u);
                a2 = vld1q_u8(dst0 + off_b + 32u); a3 = vld1q_u8(dst0 + off_b + 48u);
                b0 = vld1q_u8(dst1 + off_b + 0u);  b1 = vld1q_u8(dst1 + off_b + 16u);
                b2 = vld1q_u8(dst1 + off_b + 32u); b3 = vld1q_u8(dst1 + off_b + 48u);
            } else {
                const uint8x16_t z = vdupq_n_u8(0u);
                a0 = z; a1 = z; a2 = z; a3 = z;
                b0 = z; b1 = z; b2 = z; b3 = z;
            }
            for (uint32_t bj = 0u; bj < in_blocks; ++bj) {
                const uint64_t m0 = row0[bj];
                const uint64_t m1 = row1[bj];
                if ((m0 | m1) == 0u) continue;
                const uint8_t* sb = src_transposed + static_cast<size_t>(bj) * 512u + off_b;
                if (m0 != 0u && m1 != 0u) {
                    uint8x16_t tlo0, thi0, tlo1, thi1;
                    neon_affine_luts(m0, tlo0, thi0);
                    neon_affine_luts(m1, tlo1, thi1);
                    auto step_pair = [&](uint8x16_t& aa, uint8x16_t& bb, size_t d) noexcept {
                        const uint8x16_t v  = vld1q_u8(sb + d);
                        const uint8x16_t lo = vandq_u8(v, m0F);
                        const uint8x16_t hi = vshrq_n_u8(v, 4);
                        aa = neon_xor128(aa, neon_xor128(vqtbl1q_u8(tlo0, lo), vqtbl1q_u8(thi0, hi)));
                        bb = neon_xor128(bb, neon_xor128(vqtbl1q_u8(tlo1, lo), vqtbl1q_u8(thi1, hi)));
                    };
                    step_pair(a0, b0, 0u);  step_pair(a1, b1, 16u);
                    step_pair(a2, b2, 32u); step_pair(a3, b3, 48u);
                } else if (m0 != 0u) {
                    uint8x16_t tlo0, thi0;
                    neon_affine_luts(m0, tlo0, thi0);
                    auto step_one = [&](uint8x16_t& aa, size_t d) noexcept {
                        const uint8x16_t v  = vld1q_u8(sb + d);
                        const uint8x16_t lo = vandq_u8(v, m0F);
                        const uint8x16_t hi = vshrq_n_u8(v, 4);
                        aa = neon_xor128(aa, neon_xor128(vqtbl1q_u8(tlo0, lo), vqtbl1q_u8(thi0, hi)));
                    };
                    step_one(a0, 0u); step_one(a1, 16u); step_one(a2, 32u); step_one(a3, 48u);
                } else {
                    uint8x16_t tlo1, thi1;
                    neon_affine_luts(m1, tlo1, thi1);
                    auto step_one = [&](uint8x16_t& bb, size_t d) noexcept {
                        const uint8x16_t v  = vld1q_u8(sb + d);
                        const uint8x16_t lo = vandq_u8(v, m0F);
                        const uint8x16_t hi = vshrq_n_u8(v, 4);
                        bb = neon_xor128(bb, neon_xor128(vqtbl1q_u8(tlo1, lo), vqtbl1q_u8(thi1, hi)));
                    };
                    step_one(b0, 0u); step_one(b1, 16u); step_one(b2, 32u); step_one(b3, 48u);
                }
            }
            vst1q_u8(dst0 + off_b + 0u, a0);  vst1q_u8(dst0 + off_b + 16u, a1);
            vst1q_u8(dst0 + off_b + 32u, a2); vst1q_u8(dst0 + off_b + 48u, a3);
            vst1q_u8(dst1 + off_b + 0u, b0);  vst1q_u8(dst1 + off_b + 16u, b1);
            vst1q_u8(dst1 + off_b + 32u, b2); vst1q_u8(dst1 + off_b + 48u, b3);
        }
    }
    if (bi < out_blocks) {
        uint8_t* dst_blk = dst_transposed + static_cast<size_t>(bi) * 512u;
        const uint64_t* row_mats = gfni_blocks + static_cast<size_t>(bi) * in_blocks;
        for (size_t off_b = 0u; off_b < 512u; off_b += 128u) {
            uint8x16_t a0, a1, a2, a3, a4, a5, a6, a7;
            if (accumulate_dst) {
                a0 = vld1q_u8(dst_blk + off_b + 0u);  a1 = vld1q_u8(dst_blk + off_b + 16u);
                a2 = vld1q_u8(dst_blk + off_b + 32u); a3 = vld1q_u8(dst_blk + off_b + 48u);
                a4 = vld1q_u8(dst_blk + off_b + 64u); a5 = vld1q_u8(dst_blk + off_b + 80u);
                a6 = vld1q_u8(dst_blk + off_b + 96u); a7 = vld1q_u8(dst_blk + off_b + 112u);
            } else {
                const uint8x16_t z = vdupq_n_u8(0u);
                a0 = z; a1 = z; a2 = z; a3 = z; a4 = z; a5 = z; a6 = z; a7 = z;
            }
            for (uint32_t bj = 0u; bj < in_blocks; ++bj) {
                const uint64_t m = row_mats[bj];
                if (m == 0u) continue;
                const uint8_t* sb = src_transposed + static_cast<size_t>(bj) * 512u + off_b;
                uint8x16_t tlo, thi;
                neon_affine_luts(m, tlo, thi);
                auto step = [&](uint8x16_t& aa, size_t d) noexcept {
                    const uint8x16_t v  = vld1q_u8(sb + d);
                    const uint8x16_t lo = vandq_u8(v, m0F);
                    const uint8x16_t hi = vshrq_n_u8(v, 4);
                    aa = neon_xor128(aa, neon_xor128(vqtbl1q_u8(tlo, lo), vqtbl1q_u8(thi, hi)));
                };
                step(a0, 0u);  step(a1, 16u); step(a2, 32u); step(a3, 48u);
                step(a4, 64u); step(a5, 80u); step(a6, 96u); step(a7, 112u);
            }
            vst1q_u8(dst_blk + off_b + 0u, a0);  vst1q_u8(dst_blk + off_b + 16u, a1);
            vst1q_u8(dst_blk + off_b + 32u, a2); vst1q_u8(dst_blk + off_b + 48u, a3);
            vst1q_u8(dst_blk + off_b + 64u, a4); vst1q_u8(dst_blk + off_b + 80u, a5);
            vst1q_u8(dst_blk + off_b + 96u, a6); vst1q_u8(dst_blk + off_b + 112u, a7);
        }
    }
}

void neon_panel_matvec_64(uint8_t* dst_transposed, const uint8_t* src_transposed,
                          const uint64_t* gfni_blocks, uint32_t out_blocks,
                          uint32_t in_blocks) noexcept {
    neon_panel_matvec_impl(dst_transposed, src_transposed, gfni_blocks, out_blocks, in_blocks, false);
}

void neon_panel_matvec_xor_64(uint8_t* dst_transposed, const uint8_t* src_transposed,
                              const uint64_t* gfni_blocks, uint32_t out_blocks,
                              uint32_t in_blocks) noexcept {
    neon_panel_matvec_impl(dst_transposed, src_transposed, gfni_blocks, out_blocks, in_blocks, true);
}

// ============================================================================
// 3. GF(2^64) Arithmetic (0x1B) — Baseline ARMv8.0-A Byte-Sliced `vmull_p8`
// ============================================================================

inline uint64x2_t neon_const_1b() noexcept {
    uint64_t c = 0x1Bu;
#if defined(__GNUC__) || defined(__clang__)
    __asm__ volatile("" : "+r"(c));
#endif
    return vdupq_n_u64(c);
}

inline uint8x16_t neon_gf64_xt_128(uint8x16_t x, uint64x2_t v1b) noexcept {
    const uint64x2_t u = vreinterpretq_u64_u8(x);
    const uint64x2_t mask = vreinterpretq_u64_s64(vshrq_n_s64(vreinterpretq_s64_u64(u), 63));
    const uint64x2_t shl  = vshlq_n_u64(u, 1);
    const uint64x2_t red  = vandq_u64(mask, v1b);
    return vreinterpretq_u8_u64(neon_xor_u64x2(shl, red));
}

inline Strip64 neon_gf64_xt_strip(Strip64 x) noexcept {
    const uint64x2_t v1b = neon_const_1b();
    return {
        neon_gf64_xt_128(x.v0, v1b), neon_gf64_xt_128(x.v1, v1b),
        neon_gf64_xt_128(x.v2, v1b), neon_gf64_xt_128(x.v3, v1b)
    };
}

// 8x8 byte transpose involution on 8 x uint8x8_t (D-registers).
inline void neon_transpose_8x8_bytes(uint8x8_t& r0, uint8x8_t& r1, uint8x8_t& r2, uint8x8_t& r3,
                                     uint8x8_t& r4, uint8x8_t& r5, uint8x8_t& r6, uint8x8_t& r7) noexcept {
    const uint8x8_t t0 = vtrn1_u8(r0, r1), t1 = vtrn2_u8(r0, r1);
    const uint8x8_t t2 = vtrn1_u8(r2, r3), t3 = vtrn2_u8(r2, r3);
    const uint8x8_t t4 = vtrn1_u8(r4, r5), t5 = vtrn2_u8(r4, r5);
    const uint8x8_t t6 = vtrn1_u8(r6, r7), t7 = vtrn2_u8(r6, r7);

    const uint8x8_t u0 = vreinterpret_u8_u16(vtrn1_u16(vreinterpret_u16_u8(t0), vreinterpret_u16_u8(t2)));
    const uint8x8_t u2 = vreinterpret_u8_u16(vtrn2_u16(vreinterpret_u16_u8(t0), vreinterpret_u16_u8(t2)));
    const uint8x8_t u1 = vreinterpret_u8_u16(vtrn1_u16(vreinterpret_u16_u8(t1), vreinterpret_u16_u8(t3)));
    const uint8x8_t u3 = vreinterpret_u8_u16(vtrn2_u16(vreinterpret_u16_u8(t1), vreinterpret_u16_u8(t3)));
    const uint8x8_t u4 = vreinterpret_u8_u16(vtrn1_u16(vreinterpret_u16_u8(t4), vreinterpret_u16_u8(t6)));
    const uint8x8_t u6 = vreinterpret_u8_u16(vtrn2_u16(vreinterpret_u16_u8(t4), vreinterpret_u16_u8(t6)));
    const uint8x8_t u5 = vreinterpret_u8_u16(vtrn1_u16(vreinterpret_u16_u8(t5), vreinterpret_u16_u8(t7)));
    const uint8x8_t u7 = vreinterpret_u8_u16(vtrn2_u16(vreinterpret_u16_u8(t5), vreinterpret_u16_u8(t7)));

    r0 = vreinterpret_u8_u32(vtrn1_u32(vreinterpret_u32_u8(u0), vreinterpret_u32_u8(u4)));
    r4 = vreinterpret_u8_u32(vtrn2_u32(vreinterpret_u32_u8(u0), vreinterpret_u32_u8(u4)));
    r1 = vreinterpret_u8_u32(vtrn1_u32(vreinterpret_u32_u8(u1), vreinterpret_u32_u8(u5)));
    r5 = vreinterpret_u8_u32(vtrn2_u32(vreinterpret_u32_u8(u1), vreinterpret_u32_u8(u5)));
    r2 = vreinterpret_u8_u32(vtrn1_u32(vreinterpret_u32_u8(u2), vreinterpret_u32_u8(u6)));
    r6 = vreinterpret_u8_u32(vtrn2_u32(vreinterpret_u32_u8(u2), vreinterpret_u32_u8(u6)));
    r3 = vreinterpret_u8_u32(vtrn1_u32(vreinterpret_u32_u8(u3), vreinterpret_u32_u8(u7)));
    r7 = vreinterpret_u8_u32(vtrn2_u32(vreinterpret_u32_u8(u3), vreinterpret_u32_u8(u7)));
}

// Streaming byte-sliced GF(2^64) mod (x^64 + x^4 + x^3 + x + 1) using ONLY baseline ARMv8.0-A
// 8-bit `vmull_p8` (ZERO Crypto 64-bit `pmull .1q/.2d`, peak 22/32 V-regs -> 0 Q-spills!).
WH3_NEON_NOINLINE Strip64 neon_gf64_mul_strip(Strip64 a, uint64_t b) noexcept {
    uint8x8_t x0 = vget_low_u8(a.v0),  x1 = vget_high_u8(a.v0);
    uint8x8_t x2 = vget_low_u8(a.v1),  x3 = vget_high_u8(a.v1);
    uint8x8_t x4 = vget_low_u8(a.v2),  x5 = vget_high_u8(a.v2);
    uint8x8_t x6 = vget_low_u8(a.v3),  x7 = vget_high_u8(a.v3);
    neon_transpose_8x8_bytes(x0, x1, x2, x3, x4, x5, x6, x7);

    const poly8x8_t pX[8] = {
        vreinterpret_p8_u8(x0), vreinterpret_p8_u8(x1), vreinterpret_p8_u8(x2), vreinterpret_p8_u8(x3),
        vreinterpret_p8_u8(x4), vreinterpret_p8_u8(x5), vreinterpret_p8_u8(x6), vreinterpret_p8_u8(x7)
    };
    const poly8x8_t vB  = vreinterpret_p8_u64(vcreate_u64(b));
    const poly8x8_t v1B = vdup_n_p8(0x1Bu);

    auto mul_b = [&](poly8x8_t xi, int j) noexcept -> poly16x8_t {
        switch (j) {
            case 0: return vmull_p8(xi, vdup_lane_p8(vB, 0));
            case 1: return vmull_p8(xi, vdup_lane_p8(vB, 1));
            case 2: return vmull_p8(xi, vdup_lane_p8(vB, 2));
            case 3: return vmull_p8(xi, vdup_lane_p8(vB, 3));
            case 4: return vmull_p8(xi, vdup_lane_p8(vB, 4));
            case 5: return vmull_p8(xi, vdup_lane_p8(vB, 5));
            case 6: return vmull_p8(xi, vdup_lane_p8(vB, 6));
            default: return vmull_p8(xi, vdup_lane_p8(vB, 7));
        }
    };

    uint8x8_t R[8];
    uint8x8_t prev_hi = vdup_n_u8(0u);

    // Diagonals k = 0..7 -> exact low 64 bits P[0..7] stored into R[0..7], carry in prev_hi = hi_7.
    for (int k = 0; k < 8; ++k) {
        poly16x8_t dk = mul_b(pX[0], k);
        for (int i = 1; i <= k; ++i) {
            dk = neon_xor_p16(dk, mul_b(pX[i], k - i));
        }
        const uint16x8_t du = vreinterpretq_u16_p16(dk);
        R[k]    = neon_xor8(prev_hi, vmovn_u16(du));
        prev_hi = vshrn_n_u16(du, 8);
    }

    // Diagonals k = 8..14 -> stream P[8..14] and immediately fold mod x^64 + 0x1B into R[0..7]!
    for (int k = 8; k < 15; ++k) {
        const int i_beg = k - 7;
        poly16x8_t dk = mul_b(pX[i_beg], k - i_beg);
        for (int i = i_beg + 1; i < 8; ++i) {
            dk = neon_xor_p16(dk, mul_b(pX[i], k - i));
        }
        const uint16x8_t du = vreinterpretq_u16_p16(dk);
        const uint8x8_t pk  = neon_xor8(prev_hi, vmovn_u16(du));
        prev_hi             = vshrn_n_u16(du, 8);

        const uint16x8_t red = vreinterpretq_u16_p16(vmull_p8(vreinterpret_p8_u8(pk), v1B));
        const int m = k - 8;
        R[m]     = neon_xor8(R[m], vmovn_u16(red));
        R[m + 1] = neon_xor8(R[m + 1], vshrn_n_u16(red, 8));
    }

    // Final byte P[15] = prev_hi (bit 7 == 0, deg <= 6): fold into R[7] and carry (<= 7) into R[0].
    {
        const uint16x8_t red  = vreinterpretq_u16_p16(vmull_p8(vreinterpret_p8_u8(prev_hi), v1B));
        R[7] = neon_xor8(R[7], vmovn_u16(red));
        const uint8x8_t carry = vshrn_n_u16(red, 8);
        const uint16x8_t red2 = vreinterpretq_u16_p16(vmull_p8(vreinterpret_p8_u8(carry), v1B));
        R[0] = neon_xor8(R[0], vmovn_u16(red2));
    }

    neon_transpose_8x8_bytes(R[0], R[1], R[2], R[3], R[4], R[5], R[6], R[7]);
    return {
        vcombine_u8(R[0], R[1]), vcombine_u8(R[2], R[3]),
        vcombine_u8(R[4], R[5]), vcombine_u8(R[6], R[7])
    };
}

void neon_gf64_mul_64(uint8_t* dst64, const uint8_t* src64, uint64_t b) noexcept {
    strip64_storeu(dst64, neon_gf64_mul_strip(strip64_loadu(src64), b));
}

void neon_gf64_xt_64(uint8_t* dst64, const uint8_t* src64) noexcept {
    strip64_storeu(dst64, neon_gf64_xt_strip(strip64_loadu(src64)));
}

void neon_gf64_xt_xor_64(uint8_t* dst64, const uint8_t* src64) noexcept {
    strip64_storeu(dst64, strip64_xor(neon_gf64_xt_strip(strip64_loadu(dst64)), strip64_loadu(src64)));
}

void neon_gf64_xor_xt_64(uint8_t* dst64, const uint8_t* src64) noexcept {
    strip64_storeu(dst64, strip64_xor(strip64_loadu(dst64), neon_gf64_xt_strip(strip64_loadu(src64))));
}

// ============================================================================
// 4. 2-Wide NEON SipHash-2-4 & Retry-0 Support Sampler (Zero `xar`/`rax1`/`eor3`)
// ============================================================================

template <int R>
inline uint64x2_t neon_rotl64_2(uint64x2_t v) noexcept {
    uint64x2_t res = vorrq_u64(vshlq_n_u64(v, R), vshrq_n_u64(v, 64 - R));
#if defined(__GNUC__) || defined(__clang__)
    __asm__("" : "+w"(res));
#endif
    return res;
}

inline uint64x2_t neon_rotl32_2(uint64x2_t v) noexcept {
    uint64x2_t res = vreinterpretq_u64_u32(vrev64q_u32(vreinterpretq_u32_u64(v)));
#if defined(__GNUC__) || defined(__clang__)
    __asm__("" : "+w"(res));
#endif
    return res;
}

WH3_NEON_ALWAYS_INLINE void neon_sipround(uint64x2_t& v0, uint64x2_t& v1, uint64x2_t& v2, uint64x2_t& v3) noexcept {
    v0 = vaddq_u64(v0, v1);
    v1 = neon_rotl64_2<13>(v1);
    v1 = neon_xor_u64x2(v1, v0);
    v0 = neon_rotl32_2(v0);
    v2 = vaddq_u64(v2, v3);
    v3 = neon_rotl64_2<16>(v3);
    v3 = neon_xor_u64x2(v3, v2);
    v0 = vaddq_u64(v0, v3);
    v3 = neon_rotl64_2<21>(v3);
    v3 = neon_xor_u64x2(v3, v0);
    v2 = vaddq_u64(v2, v1);
    v1 = neon_rotl64_2<17>(v1);
    v1 = neon_xor_u64x2(v1, v2);
    v2 = neon_rotl32_2(v2);
}

WH3_NEON_ALWAYS_INLINE uint64x2_t neon_siphash_2(uint64x2_t iv0, uint64x2_t iv1, uint64x2_t iv2, uint64x2_t iv3,
                                                 uint64x2_t vb, uint64x2_t vff, uint64x2_t m) noexcept {
    uint64x2_t v0 = iv0, v1 = iv1, v2 = iv2, v3 = neon_xor_u64x2(iv3, m);
    neon_sipround(v0, v1, v2, v3);
    neon_sipround(v0, v1, v2, v3);
    v0 = neon_xor_u64x2(v0, m);
    v3 = neon_xor_u64x2(v3, vb);
    neon_sipround(v0, v1, v2, v3);
    neon_sipround(v0, v1, v2, v3);
    v0 = neon_xor_u64x2(v0, vb);
    v2 = neon_xor_u64x2(v2, vff);
    neon_sipround(v0, v1, v2, v3);
    neon_sipround(v0, v1, v2, v3);
    neon_sipround(v0, v1, v2, v3);
    neon_sipround(v0, v1, v2, v3);
    return neon_xor_u64x2(neon_xor_u64x2(v0, v1), neon_xor_u64x2(v2, v3));
}

void neon_siphash24_batch(uint64_t k0, uint64_t k1, const uint64_t* msgs,
                          uint64_t* out, size_t count) noexcept {
    const uint64x2_t iv0 = vdupq_n_u64(k0 ^ 0x736f6d6570736575ULL);
    const uint64x2_t iv1 = vdupq_n_u64(k1 ^ 0x646f72616e646f6dULL);
    const uint64x2_t iv2 = vdupq_n_u64(k0 ^ 0x6c7967656e657261ULL);
    const uint64x2_t iv3 = vdupq_n_u64(k1 ^ 0x7465646279746573ULL);
    const uint64x2_t vb  = vdupq_n_u64(uint64_t{8u} << 56u);
    const uint64x2_t vff = vdupq_n_u64(0xFFULL);

    size_t i = 0u;
    for (; i + 2u <= count; i += 2u) {
        const uint64x2_t m = vld1q_u64(msgs + i);
        vst1q_u64(out + i, neon_siphash_2(iv0, iv1, iv2, iv3, vb, vff, m));
    }
    if (i < count) {
        const uint64x2_t m = vcombine_u64(vcreate_u64(msgs[i]), vcreate_u64(0u));
        const uint64x2_t r = neon_siphash_2(iv0, iv1, iv2, iv3, vb, vff, m);
        out[i] = vgetq_lane_u64(r, 0);
    }
}

void neon_siphash24_counter_batch(uint64_t k0, uint64_t k1, uint64_t ctr_start,
                                  uint64_t* out, size_t count) noexcept {
    const uint64x2_t iv0 = vdupq_n_u64(k0 ^ 0x736f6d6570736575ULL);
    const uint64x2_t iv1 = vdupq_n_u64(k1 ^ 0x646f72616e646f6dULL);
    const uint64x2_t iv2 = vdupq_n_u64(k0 ^ 0x6c7967656e657261ULL);
    const uint64x2_t iv3 = vdupq_n_u64(k1 ^ 0x7465646279746573ULL);
    const uint64x2_t vb  = vdupq_n_u64(uint64_t{8u} << 56u);
    const uint64x2_t vff = vdupq_n_u64(0xFFULL);
    const uint64x2_t vinc = vdupq_n_u64(2u);
    uint64x2_t vm = vcombine_u64(vcreate_u64(ctr_start), vcreate_u64(ctr_start + 1u));

    size_t i = 0u;
    for (; i + 2u <= count; i += 2u) {
        vst1q_u64(out + i, neon_siphash_2(iv0, iv1, iv2, iv3, vb, vff, vm));
        vm = vaddq_u64(vm, vinc);
    }
    if (i < count) {
        const uint64x2_t r = neon_siphash_2(iv0, iv1, iv2, iv3, vb, vff, vm);
        out[i] = vgetq_lane_u64(r, 0);
    }
}

template <typename ColIdx>
void neon_sample_pc_support_retry0_impl(uint64_t sup_k0, uint64_t sup_k1,
                                        const Wh3SupportRule* rule,
                                        const uint32_t* pkt_ids,
                                        uint32_t id_base,
                                        size_t count,
                                        ColIdx* out_supp,
                                        uint32_t* out_reject_indices,
                                        size_t* out_reject_count) noexcept {
    const uint32_t a = rule->a;
    const uint32_t p = rule->p;
    const uint32_t draw_w = rule->draw_w;
    const uint32_t max_supp_deg = rule->max_supp_deg;
    const uint64_t w_pow = uint64_t{1u} << draw_w;
    const uint64_t w_mask = w_pow - 1u;

    uint64_t th_a[6];
    uint64_t th_p[6];
    const uint32_t max_a = (rule->d0_a >= rule->d1_a)
                               ? ((rule->d0_a >= rule->d2_a) ? rule->d0_a : rule->d2_a)
                               : ((rule->d1_a >= rule->d2_a) ? rule->d1_a : rule->d2_a);
    const uint32_t max_p = (rule->d0_p >= rule->d1_p) ? rule->d0_p : rule->d1_p;
    WH3_NEON_SCALAR_TAIL
    for (uint32_t t = 0u; t < max_a; ++t) th_a[t] = w_pow % static_cast<uint64_t>(a - t);
    WH3_NEON_SCALAR_TAIL
    for (uint32_t t = 0u; t < max_p; ++t) th_p[t] = w_pow % static_cast<uint64_t>(p - t);

    const uint64x2_t iv0 = vdupq_n_u64(sup_k0 ^ 0x736f6d6570736575ULL);
    const uint64x2_t iv1 = vdupq_n_u64(sup_k1 ^ 0x646f72616e646f6dULL);
    const uint64x2_t iv2 = vdupq_n_u64(sup_k0 ^ 0x6c7967656e657261ULL);
    const uint64x2_t iv3 = vdupq_n_u64(sup_k1 ^ 0x7465646279746573ULL);
    const uint64x2_t vb  = vdupq_n_u64(uint64_t{8u} << 56u);
    const uint64x2_t vff = vdupq_n_u64(0xFFULL);
    const uint64x2_t vhi_bit = vdupq_n_u64(uint64_t{1u} << 32u);

    const uint32_t bases[2] = {0u, a};
    const uint32_t pops[2]  = {a, p};
    size_t rej_cnt = 0u;

    size_t i = 0u;
    while (i < count) {
        const size_t n_batch = ((count - i) >= 2u) ? 2u : 1u;
        const uint64_t m0 = (pkt_ids != nullptr) ? static_cast<uint64_t>(pkt_ids[i]) : static_cast<uint64_t>(id_base + static_cast<uint32_t>(i));
        const uint64_t m1 = (n_batch == 2u)
            ? ((pkt_ids != nullptr) ? static_cast<uint64_t>(pkt_ids[i + 1u]) : static_cast<uint64_t>(id_base + static_cast<uint32_t>(i + 1u)))
            : 0u;
        const uint64x2_t mids = vcombine_u64(vcreate_u64(m0), vcreate_u64(m1));
        const uint64x2_t vlo  = neon_siphash_2(iv0, iv1, iv2, iv3, vb, vff, mids);
        const uint64x2_t vhi  = neon_siphash_2(iv0, iv1, iv2, iv3, vb, vff, vorrq_u64(mids, vhi_bit));
        const uint64_t lo0 = vgetq_lane_u64(vlo, 0);
        const uint64_t lo1 = vgetq_lane_u64(vlo, 1);
        const uint64_t hi0 = vgetq_lane_u64(vhi, 0);
        const uint64_t hi1 = vgetq_lane_u64(vhi, 1);

        WH3_NEON_SCALAR_TAIL
        for (size_t lane = 0u; lane < n_batch; ++lane) {
            const uint64_t lo = (lane == 0u) ? lo0 : lo1;
            const uint64_t hi = (lane == 0u) ? hi0 : hi1;
            const uint32_t sel = static_cast<uint32_t>(lo & 0x1Fu);
            uint32_t d = 0u, hp = 0u;
            if (sel < rule->sel_t0)      { d = rule->d0_a; hp = rule->d0_p; }
            else if (sel < rule->sel_t1) { d = rule->d1_a; hp = rule->d1_p; }
            else                         { d = rule->d2_a; hp = 0u; }

            ColIdx* dst = out_supp + (i + lane) * max_supp_deg;
            const uint32_t take[2] = {d, hp};
            uint32_t cnt = 0u;
            bool ok = true;
            for (uint32_t seg = 0u; seg < 2u; ++seg) {
                const uint32_t base = bases[seg];
                const uint32_t m_pop = pops[seg];
                const uint32_t t_cnt = take[seg];
                WH3_NEON_SCALAR_TAIL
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
                    WH3_NEON_SCALAR_TAIL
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

void neon_sample_pc_support_retry0_u16(uint64_t sup_k0, uint64_t sup_k1, const Wh3SupportRule* rule,
                                       const uint32_t* pkt_ids, uint32_t id_base, size_t count,
                                       uint16_t* out_supp, uint32_t* out_reject_indices,
                                       size_t* out_reject_count) noexcept {
    neon_sample_pc_support_retry0_impl<uint16_t>(
        sup_k0, sup_k1, rule, pkt_ids, id_base, count, out_supp, out_reject_indices, out_reject_count);
}

void neon_sample_pc_support_retry0_u32(uint64_t sup_k0, uint64_t sup_k1, const Wh3SupportRule* rule,
                                       const uint32_t* pkt_ids, uint32_t id_base, size_t count,
                                       uint32_t* out_supp, uint32_t* out_reject_indices,
                                       size_t* out_reject_count) noexcept {
    neon_sample_pc_support_retry0_impl<uint32_t>(
        sup_k0, sup_k1, rule, pkt_ids, id_base, count, out_supp, out_reject_indices, out_reject_count);
}

// ============================================================================
// 5. Slabbed Symbolic F & H, M4RI RREF, Reverse Tag Prop & Krylov Pencil
// ============================================================================

template <typename ColIdx>
inline void neon_get_plan_row(const Wh3SparseStripPlanT<ColIdx>& plan,
                              uint32_t row,
                              const ColIdx** out_ptr,
                              uint32_t* out_len) noexcept {
    if (row < plan.pkt_count) {
        if (plan.rx_offsets == nullptr) {
            const ColIdx* p = plan.rx_supp + static_cast<size_t>(row) * plan.max_supp_deg;
            *out_ptr = p;
            *out_len = (plan.max_supp_deg == 5u) ? 5u : ((p[5] == col_sentinel<ColIdx>()) ? 5u : 6u);
        } else {
            const uint32_t beg = plan.rx_offsets[row];
            const uint32_t end = plan.rx_offsets[row + 1u];
            *out_ptr = plan.rx_supp + beg;
            *out_len = end - beg;
        }
    } else {
        const uint32_t pr = row - plan.pkt_count;
        const uint32_t beg = plan.pre_offsets[pr];
        const uint32_t end = plan.pre_offsets[pr + 1u];
        *out_ptr = plan.pre_cols + beg;
        *out_len = end - beg;
    }
}

inline void neon_xor_u64_words(uint64_t* dst, const uint64_t* src, uint32_t words) noexcept {
    uint32_t w = 0u;
    for (; w + 2u <= words; w += 2u) {
        vst1q_u64(dst + w, neon_xor_u64x2(vld1q_u64(dst + w), vld1q_u64(src + w)));
    }
    if (w < words) dst[w] ^= src[w];
}

inline void neon_xor_copy_u64_words(uint64_t* dst, const uint64_t* a, const uint64_t* b, uint32_t words) noexcept {
    uint32_t w = 0u;
    for (; w + 2u <= words; w += 2u) {
        vst1q_u64(dst + w, neon_xor_u64x2(vld1q_u64(a + w), vld1q_u64(b + w)));
    }
    if (w < words) dst[w] = a[w] ^ b[w];
}

template <typename ColIdx>
void neon_symbolic_f_and_h_impl(const Wh3SparseStripPlanT<ColIdx>* plan,
                                uint64_t* F_slab, uint64_t* H_aug,
                                uint32_t w0, uint32_t sw,
                                uint32_t u_words, uint32_t row_words) noexcept {
    const uint32_t p0 = plan->p0;
    const uint32_t q  = plan->q;
    const uint32_t pkt_count = plan->pkt_count;

    if (sw == 8u && plan->rx_offsets == nullptr && plan->max_supp_deg == 5u) {
        const ColIdx* C = plan->C;
        const ColIdx* O = plan->O;
        const ColIdx* rx = plan->rx_supp;
        const uint32_t* pre_off = plan->pre_offsets;
        const ColIdx* pre_cols = plan->pre_cols;
        auto ld8 = [&](size_t col) noexcept -> Strip64 {
            return strip64_loadu(reinterpret_cast<const uint8_t*>(F_slab + col * 8u));
        };
        for (uint32_t step = 0u; step < p0; ++step) {
            uint8_t* dst = reinterpret_cast<uint8_t*>(F_slab + static_cast<size_t>(C[step]) * 8u);
            const uint32_t row = static_cast<uint32_t>(O[step]);
            Strip64 acc = strip64_loadu(dst);
            if (row < pkt_count) {
                const ColIdx* cs = rx + static_cast<size_t>(row) * 5u;
                acc = strip64_xor(acc, strip64_xor(strip64_xor(ld8(cs[0]), ld8(cs[1])),
                                                   strip64_xor(ld8(cs[2]), ld8(cs[3]))));
            } else {
                const uint32_t pr = row - pkt_count;
                const uint32_t beg = pre_off[pr], end = pre_off[pr + 1u];
                if (end > beg) {
                    const uint32_t last = end - 1u;
                    for (uint32_t idx = beg; idx < last; ++idx) acc = strip64_xor(acc, ld8(pre_cols[idx]));
                }
            }
            strip64_storeu(dst, acc);
        }
        for (uint32_t m_idx = 0u; m_idx < q; ++m_idx) {
            uint64_t* hrow = H_aug + static_cast<size_t>(m_idx) * row_words;
            uint8_t* hdst = reinterpret_cast<uint8_t*>(hrow + w0);
            const uint32_t row = static_cast<uint32_t>(O[p0 + m_idx]);
            Strip64 acc = strip64_loadu(hdst);
            if (row < pkt_count) {
                const ColIdx* cs = rx + static_cast<size_t>(row) * 5u;
                acc = strip64_xor(acc, strip64_xor(strip64_xor(ld8(cs[0]), ld8(cs[1])),
                                                   strip64_xor(ld8(cs[2]), strip64_xor(ld8(cs[3]), ld8(cs[4])))));
            } else {
                const uint32_t pr = row - pkt_count;
                const uint32_t beg = pre_off[pr], end = pre_off[pr + 1u];
                for (uint32_t idx = beg; idx < end; ++idx) acc = strip64_xor(acc, ld8(pre_cols[idx]));
            }
            strip64_storeu(hdst, acc);
            if (w0 == 0u) hrow[u_words + (m_idx >> 6u)] = uint64_t{1u} << (m_idx & 63u);
        }
        return;
    }

    for (uint32_t step = 0u; step < p0; ++step) {
        const ColIdx piv_col = plan->C[step];
        const uint32_t row = static_cast<uint32_t>(plan->O[step]);
        const ColIdx* rcols = nullptr;
        uint32_t rlen = 0u;
        neon_get_plan_row(*plan, row, &rcols, &rlen);
        uint64_t* dst = F_slab + static_cast<size_t>(piv_col) * sw;
        const uint32_t non_piv = (rlen > 0u) ? (rlen - 1u) : 0u;
        for (uint32_t t = 0u; t < non_piv; ++t) {
            neon_xor_u64_words(dst, F_slab + static_cast<size_t>(rcols[t]) * sw, sw);
        }
    }
    for (uint32_t m_idx = 0u; m_idx < q; ++m_idx) {
        const uint32_t row = static_cast<uint32_t>(plan->O[p0 + m_idx]);
        const ColIdx* rcols = nullptr;
        uint32_t rlen = 0u;
        neon_get_plan_row(*plan, row, &rcols, &rlen);
        uint64_t* hrow = H_aug + static_cast<size_t>(m_idx) * row_words;
        uint64_t* hdst = hrow + w0;
        for (uint32_t t = 0u; t < rlen; ++t) {
            neon_xor_u64_words(hdst, F_slab + static_cast<size_t>(rcols[t]) * sw, sw);
        }
        if (w0 == 0u) hrow[u_words + (m_idx >> 6u)] = uint64_t{1u} << (m_idx & 63u);
    }
}

void neon_symbolic_f_and_h_u16(const Wh3SparseStripPlanU16* plan, uint64_t* F_slab, uint64_t* H_aug,
                               uint32_t w0, uint32_t sw, uint32_t u_words, uint32_t row_words) noexcept {
    neon_symbolic_f_and_h_impl<uint16_t>(plan, F_slab, H_aug, w0, sw, u_words, row_words);
}

void neon_symbolic_f_and_h_u32(const Wh3SparseStripPlanU32* plan, uint64_t* F_slab, uint64_t* H_aug,
                               uint32_t w0, uint32_t sw, uint32_t u_words, uint32_t row_words) noexcept {
    neon_symbolic_f_and_h_impl<uint32_t>(plan, F_slab, H_aug, w0, sw, u_words, row_words);
}

uint32_t neon_m4ri_rref(uint64_t* H_aug, uint64_t* m4ri_tbl, uint32_t tbl_max_entries,
                        uint8_t* is_piv, uint16_t* piv_cols, uint32_t q, uint32_t u,
                        uint32_t row_words) noexcept {
    if (q == 0u || u == 0u || tbl_max_entries < 2u || m4ri_tbl == nullptr) return 0u;
    uint32_t max_k = 1u;
    if (tbl_max_entries >= 64u && q >= 48u) max_k = 6u;
    else if (tbl_max_entries >= 32u && q >= 32u) max_k = 5u;
    else if (tbl_max_entries >= 16u) max_k = 4u;
    else if (tbl_max_entries >= 8u)  max_k = 3u;
    else if (tbl_max_entries >= 4u)  max_k = 2u;

    uint32_t rank_r = 0u, col = 0u;
    uint32_t first_free_word = (u + 63u) / 64u;

    while (col < u && rank_r < q) {
        uint32_t blk_cols[6];
        uint32_t blk_cnt = 0u;
        const uint32_t blk_row_start = rank_r;
        uint32_t w_start = (first_free_word < (col >> 6u)) ? first_free_word : (col >> 6u);

        while (col < u && rank_r < q && blk_cnt < max_k) {
            const uint32_t cw = col >> 6u;
            const uint32_t cs = col & 63u;
            const uint64_t cb = uint64_t{1u} << cs;
            uint32_t piv_col_bits = 0u;
            WH3_NEON_SCALAR_TAIL
            for (uint32_t p = 0u; p < blk_cnt; ++p) {
                if ((H_aug[static_cast<size_t>(blk_row_start + p) * row_words + cw] & cb) != 0u) {
                    piv_col_bits |= (uint32_t{1u} << p);
                }
            }
            uint32_t piv = q;
            if (piv_col_bits == 0u) {
                WH3_NEON_SCALAR_TAIL
                for (uint32_t r = rank_r; r < q; ++r) {
                    if ((H_aug[static_cast<size_t>(r) * row_words + cw] & cb) != 0u) { piv = r; break; }
                }
            } else {
                WH3_NEON_SCALAR_TAIL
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
                if (cw < first_free_word) {
                    first_free_word = cw;
                    if (first_free_word < w_start) w_start = first_free_word;
                }
                ++col;
                continue;
            }
            const uint32_t rem_w = row_words - w_start;
            if (piv != rank_r) {
                uint64_t* ra = H_aug + static_cast<size_t>(rank_r) * row_words + w_start;
                uint64_t* rb = H_aug + static_cast<size_t>(piv) * row_words + w_start;
                WH3_NEON_SCALAR_TAIL
                for (uint32_t w = 0u; w < rem_w; ++w) { const uint64_t t = ra[w]; ra[w] = rb[w]; rb[w] = t; }
            }
            uint64_t* cur = H_aug + static_cast<size_t>(rank_r) * row_words;
            for (uint32_t p = 0u; p < blk_cnt; ++p) {
                const uint32_t pc = blk_cols[p];
                if ((cur[pc >> 6u] & (uint64_t{1u} << (pc & 63u))) != 0u) {
                    neon_xor_u64_words(cur + w_start, H_aug + static_cast<size_t>(blk_row_start + p) * row_words + w_start, rem_w);
                }
            }
            for (uint32_t p = 0u; p < blk_cnt; ++p) {
                uint64_t* pr = H_aug + static_cast<size_t>(blk_row_start + p) * row_words;
                if ((pr[cw] & cb) != 0u) {
                    neon_xor_u64_words(pr + w_start, cur + w_start, rem_w);
                }
            }
            blk_cols[blk_cnt] = col;
            piv_cols[rank_r] = static_cast<uint16_t>(col);
            is_piv[col] = 1u;
            ++blk_cnt;
            ++rank_r;
            ++col;
        }
        if (blk_cnt == 0u) break;

        const uint32_t rem_w = row_words - w_start;
        const uint32_t tbl_sz = uint32_t{1u} << blk_cnt;
        WH3_NEON_SCALAR_TAIL
        for (uint32_t w = 0u; w < rem_w; ++w) m4ri_tbl[w] = 0u;
        uint32_t prev_g = 0u;
        for (uint32_t idx = 1u; idx < tbl_sz; ++idx) {
            const uint32_t cur_g = idx ^ (idx >> 1u);
            const uint32_t bit = ctz64_fast(idx);
            neon_xor_copy_u64_words(m4ri_tbl + static_cast<size_t>(cur_g) * rem_w,
                                    m4ri_tbl + static_cast<size_t>(prev_g) * rem_w,
                                    H_aug + static_cast<size_t>(blk_row_start + bit) * row_words + w_start,
                                    rem_w);
            prev_g = cur_g;
        }

        const uint32_t blk_row_end = blk_row_start + blk_cnt;
        const bool contig = (blk_cols[blk_cnt - 1u] == blk_cols[0] + blk_cnt - 1u) &&
                            ((blk_cols[0] >> 6u) == (blk_cols[blk_cnt - 1u] >> 6u));
        const uint32_t cw0 = blk_cols[0] >> 6u;
        const uint32_t cs0 = blk_cols[0] & 63u;
        const uint32_t kmask = tbl_sz - 1u;

        auto sweep_range = [&](uint32_t r_beg, uint32_t r_end) noexcept {
            if (contig) {
                for (uint32_t r = r_beg; r < r_end; ++r) {
                    uint64_t* rr = H_aug + static_cast<size_t>(r) * row_words;
                    const uint32_t nib = static_cast<uint32_t>((rr[cw0] >> cs0) & kmask);
                    if (nib != 0u) neon_xor_u64_words(rr + w_start, m4ri_tbl + static_cast<size_t>(nib) * rem_w, rem_w);
                }
            } else {
                uint32_t cws[6], css[6];
                const uint32_t nb = (blk_cnt <= 6u) ? blk_cnt : 6u;
                WH3_NEON_SCALAR_TAIL
                for (uint32_t b = 0u; b < nb; ++b) { cws[b] = blk_cols[b] >> 6u; css[b] = blk_cols[b] & 63u; }
                for (uint32_t r = r_beg; r < r_end; ++r) {
                    uint64_t* rr = H_aug + static_cast<size_t>(r) * row_words;
                    uint32_t nib = 0u;
                    WH3_NEON_SCALAR_TAIL
                    for (uint32_t b = 0u; b < nb; ++b) nib |= static_cast<uint32_t>((rr[cws[b]] >> css[b]) & 1u) << b;
                    if (nib != 0u) neon_xor_u64_words(rr + w_start, m4ri_tbl + static_cast<size_t>(nib) * rem_w, rem_w);
                }
            }
        };
        sweep_range(0u, blk_row_start);
        sweep_range(blk_row_end, q);
    }
    return rank_r;
}

template <typename ColIdx>
void neon_reverse_tag_prop_96_impl(const Wh3SparseStripPlanT<ColIdx>* plan,
                                   const Wh3Tag96* tag_R, Wh3Tag96* TT) noexcept {
    const uint32_t n = plan->n, m = plan->m, p0 = plan->p0, pkt_count = plan->pkt_count;
    const Wh3Tag96* r0_tbl = tag_R;
    const Wh3Tag96* r1_tbl = tag_R + m;
    const Wh3Tag96* r2_tbl = tag_R + static_cast<size_t>(2u * m);
    auto ld128 = [](const Wh3Tag96* p) noexcept -> uint8x16_t {
        return vld1q_u8(reinterpret_cast<const uint8_t*>(p));
    };
    auto st128 = [](Wh3Tag96* p, uint8x16_t v) noexcept {
        vst1q_u8(reinterpret_cast<uint8_t*>(p), v);
    };
    auto xor128 = [&](uint32_t idx, uint8x16_t v) noexcept {
        Wh3Tag96* p = TT + idx;
        st128(p, neon_xor128(ld128(p), v));
    };

    const uint8_t* tc = plan->tag_coords_3;
    for (uint32_t c = 0u; c < n; ++c) {
        st128(TT + c, neon_xor128(neon_xor128(ld128(r0_tbl + tc[0]), ld128(r1_tbl + tc[1])), ld128(r2_tbl + tc[2])));
        tc += 3u;
    }

    for (uint32_t step = p0; step > 0u; --step) {
        const uint32_t k_idx = step - 1u;
        const uint8x16_t tj = ld128(TT + plan->C[k_idx]);
        const uint32_t row = static_cast<uint32_t>(plan->O[k_idx]);
        if (plan->rx_offsets == nullptr && plan->max_supp_deg == 5u && row < pkt_count) {
            const ColIdx* cs = plan->rx_supp + static_cast<size_t>(row) * 5u;
            xor128(static_cast<uint32_t>(cs[0]), tj);
            xor128(static_cast<uint32_t>(cs[1]), tj);
            xor128(static_cast<uint32_t>(cs[2]), tj);
            xor128(static_cast<uint32_t>(cs[3]), tj);
        } else {
            const ColIdx* rcols = nullptr;
            uint32_t rlen = 0u;
            neon_get_plan_row(*plan, row, &rcols, &rlen);
            const uint32_t non_piv = (rlen > 0u) ? (rlen - 1u) : 0u;
            for (uint32_t t = 0u; t < non_piv; ++t) xor128(static_cast<uint32_t>(rcols[t]), tj);
        }
    }
}

void neon_reverse_tag_prop_96_u16(const Wh3SparseStripPlanU16* plan, const Wh3Tag96* tag_R, Wh3Tag96* TT) noexcept {
    neon_reverse_tag_prop_96_impl<uint16_t>(plan, tag_R, TT);
}

void neon_reverse_tag_prop_96_u32(const Wh3SparseStripPlanU32* plan, const Wh3Tag96* tag_R, Wh3Tag96* TT) noexcept {
    neon_reverse_tag_prop_96_impl<uint32_t>(plan, tag_R, TT);
}

WH3_NEON_NOINLINE bool neon_execute_pencil_64(const Wh3PencilSchedule* sched,
                                              const uint64_t* orig_A, const uint64_t* orig_B,
                                              const uint8_t* rhs_h_x64, uint8_t* out_x_f_x64,
                                              uint8_t* scratch64) noexcept {
    if (sched->valid == 0u) return false;
    const uint32_t h = sched->h_rows, f = sched->f_cols, num_rec = sched->num_rec, m = sched->core_dim;

    if (f == 0u) {
        Strip64 acc = strip64_zero();
        for (uint32_t r = 0u; r < h; ++r) acc = strip64_or(acc, strip64_loadu(rhs_h_x64 + static_cast<size_t>(r) * 64u));
        return strip64_is_zero(acc);
    }

    uint8_t* r_cur = scratch64;
    uint8_t* y_buf = scratch64 + static_cast<size_t>(h) * 64u;
    neon_copy_strips_64(r_cur, rhs_h_x64, h);
    neon_zero_strips_64(out_x_f_x64, f);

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
                acc = strip64_xor(neon_gf64_xt_strip(acc),
                                  strip64_loadu(y_buf + static_cast<size_t>(start + j - 1u) * 64u));
            }
            const Strip64 u_last = neon_gf64_mul_strip(acc, ch.p_theta_inv);

            uint64_t earlier = dep_mask & ((uint64_t{1u} << start) - 1u);
            while (earlier != 0u) {
                const uint32_t i = ctz64_fast(earlier); earlier &= (earlier - 1u);
                uint8_t* dst = y_buf + static_cast<size_t>(i) * 64u;
                strip64_storeu(dst, strip64_xor(strip64_loadu(dst), u_last));
            }

            Strip64 u_cur = u_last;
            for (uint32_t j = len - 1u; j > 0u; --j) {
                uint8_t* slot_j = y_buf + static_cast<size_t>(start + j) * 64u;
                Strip64 next_u = strip64_xor(strip64_loadu(slot_j), neon_gf64_xt_strip(u_cur));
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
            alpha = strip64_xor(alpha, neon_gf64_xt_strip(bacc));
        }
        uint64_t vm = sched->col_map[step];
        while (vm != 0u) {
            const uint32_t c = ctz64_fast(vm); vm &= (vm - 1u);
            uint8_t* dst = out_x_f_x64 + static_cast<size_t>(c) * 64u;
            strip64_storeu(dst, strip64_xor(strip64_loadu(dst), alpha));
        }
    }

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
            acc = strip64_xor(acc, neon_gf64_xt_strip(bacc));
        }
        err_or = strip64_or(err_or, acc);
    }
    return strip64_is_zero(err_or);
}

WH3_NEON_NOINLINE bool neon_execute_pencil_64_panels(const Wh3PencilSchedule* sched,
                                                     const Wh3PencilGfniPanels* panels,
                                                     const uint64_t* orig_A, const uint64_t* orig_B,
                                                     const uint8_t* rhs_h_x64, uint8_t* out_x_f_x64,
                                                     uint8_t* scratch64) noexcept {
    if (panels == nullptr || panels->valid == 0u || sched->f_cols == 0u) {
        return neon_execute_pencil_64(sched, orig_A, orig_B, rhs_h_x64, out_x_f_x64, scratch64);
    }
    if (sched->valid == 0u) return false;
    const uint32_t h = sched->h_rows, f = sched->f_cols, num_rec = sched->num_rec, m = sched->core_dim;
    const uint32_t h_blk = panels->h_blk, m_blk = panels->m_blk, f_blk = panels->f_blk;

    uint8_t* r_cur = scratch64;
    uint8_t* y_buf = scratch64 + static_cast<size_t>(h_blk) * 512u;
    alignas(16) uint8_t x_tmp_raw[6u * 512u];
    uint8_t* x_tmp = neon_opaque_ptr(x_tmp_raw);

    neon_copy_strips_64(r_cur, rhs_h_x64, h);
    if (h < h_blk * 8u) neon_zero_strips_64(r_cur + static_cast<size_t>(h) * 64u, h_blk * 8u - h);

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
        neon_transpose_8x64_blocks(r_cur, h_blk);
        neon_panel_matvec_impl(y_buf, r_cur, panels->L_core_gfni, m_blk, h_blk, false);
        if (num_rec > 0u) neon_transpose_8x64_blocks(r_cur, h_blk);
        neon_transpose_8x64_blocks(y_buf, m_blk);

        for (uint32_t ci = sched->num_chains; ci > 0u; --ci) {
            const Wh3KrylovChain& ch = sched->chains[ci - 1u];
            const uint64_t dep_mask = ch.desc & kMask48;
            const uint32_t start = static_cast<uint32_t>((ch.desc >> 48u) & 0x3Fu);
            const uint32_t len   = static_cast<uint32_t>((ch.desc >> 54u) & 0x3Fu);

            Strip64 acc = strip64_loadu(y_buf + static_cast<size_t>(start + len - 1u) * 64u);
            for (uint32_t j = len - 1u; j > 0u; --j) {
                acc = strip64_xor(neon_gf64_xt_strip(acc),
                                  strip64_loadu(y_buf + static_cast<size_t>(start + j - 1u) * 64u));
            }
            const Strip64 u_last = neon_gf64_mul_strip(acc, ch.p_theta_inv);

            uint64_t earlier = dep_mask & ((uint64_t{1u} << start) - 1u);
            while (earlier != 0u) {
                const uint32_t i = ctz64_fast(earlier); earlier &= (earlier - 1u);
                uint8_t* dst = y_buf + static_cast<size_t>(i) * 64u;
                strip64_storeu(dst, strip64_xor(strip64_loadu(dst), u_last));
            }

            Strip64 u_cur = u_last;
            for (uint32_t j = len - 1u; j > 0u; --j) {
                uint8_t* slot_j = y_buf + static_cast<size_t>(start + j) * 64u;
                Strip64 next_u = strip64_xor(strip64_loadu(slot_j), neon_gf64_xt_strip(u_cur));
                if (((dep_mask >> (start + j)) & 1u) != 0u) next_u = strip64_xor(next_u, u_last);
                strip64_storeu(slot_j, u_cur);
                u_cur = next_u;
            }
            strip64_storeu(y_buf + static_cast<size_t>(start) * 64u, u_cur);
        }

        if (m < m_blk * 8u) neon_zero_strips_64(y_buf + static_cast<size_t>(m) * 64u, m_blk * 8u - m);
        neon_transpose_8x64_blocks(y_buf, m_blk);
        neon_panel_matvec_impl(x_tmp, y_buf, panels->W_core_gfni, f_blk, m_blk, false);

        if (num_rec == 0u) {
            neon_panel_matvec_impl(r_cur, x_tmp, panels->orig_A_gfni, h_blk, f_blk, false);
            neon_panel_matvec_impl(y_buf, x_tmp, panels->orig_B_gfni, h_blk, f_blk, false);
            neon_transpose_8x64_blocks(x_tmp, f_blk);
            neon_copy_strips_64(out_x_f_x64, x_tmp, f);
            neon_transpose_8x64_blocks(r_cur, h_blk);
            neon_transpose_8x64_blocks(y_buf, h_blk);
            Strip64 err_or = strip64_zero();
            for (uint32_t r = 0u; r < h; ++r) {
                const Strip64 vr = strip64_loadu(rhs_h_x64 + static_cast<size_t>(r) * 64u);
                const Strip64 va = strip64_loadu(r_cur + static_cast<size_t>(r) * 64u);
                const Strip64 vb = neon_gf64_xt_strip(strip64_loadu(y_buf + static_cast<size_t>(r) * 64u));
                err_or = strip64_or(err_or, strip64_xor(vr, strip64_xor(va, vb)));
            }
            return strip64_is_zero(err_or);
        }
        neon_transpose_8x64_blocks(x_tmp, f_blk);
        neon_copy_strips_64(out_x_f_x64, x_tmp, f);
    } else {
        neon_zero_strips_64(out_x_f_x64, f);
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
            alpha = strip64_xor(alpha, neon_gf64_xt_strip(bacc));
        }
        uint64_t vm = sched->col_map[step];
        while (vm != 0u) {
            const uint32_t c = ctz64_fast(vm); vm &= (vm - 1u);
            uint8_t* dst = out_x_f_x64 + static_cast<size_t>(c) * 64u;
            strip64_storeu(dst, strip64_xor(strip64_loadu(dst), alpha));
        }
    }

    neon_copy_strips_64(x_tmp, out_x_f_x64, f);
    if (f < f_blk * 8u) neon_zero_strips_64(x_tmp + static_cast<size_t>(f) * 64u, f_blk * 8u - f);
    neon_transpose_8x64_blocks(x_tmp, f_blk);
    neon_panel_matvec_impl(r_cur, x_tmp, panels->orig_A_gfni, h_blk, f_blk, false);
    neon_panel_matvec_impl(y_buf, x_tmp, panels->orig_B_gfni, h_blk, f_blk, false);
    neon_transpose_8x64_blocks(r_cur, h_blk);
    neon_transpose_8x64_blocks(y_buf, h_blk);
    Strip64 err_or = strip64_zero();
    for (uint32_t r = 0u; r < h; ++r) {
        const Strip64 vr = strip64_loadu(rhs_h_x64 + static_cast<size_t>(r) * 64u);
        const Strip64 va = strip64_loadu(r_cur + static_cast<size_t>(r) * 64u);
        const Strip64 vb = neon_gf64_xt_strip(strip64_loadu(y_buf + static_cast<size_t>(r) * 64u));
        err_or = strip64_or(err_or, strip64_xor(vr, strip64_xor(va, vb)));
    }
    return strip64_is_zero(err_or);
}

// ============================================================================
// 6. Whole-Strip 64B Payload Solver & Batched 5/6-Way Emitter (u16 & u32)
// ============================================================================

template <typename ColIdx>
void neon_run_sparse_pivots(const Wh3SparseStripPlanT<ColIdx>& plan,
                            const uint8_t* const* input_ptrs,
                            size_t off, size_t strip_len,
                            uint8_t* d_stripe, uint8_t* buckets_opt) noexcept {
    const uint32_t p0 = plan.p0, pkt_count = plan.pkt_count;
    const bool reidx = (plan.reindexed_d_stripe != 0u);
    uint8_t* b0 = buckets_opt;
    uint8_t* b1 = (buckets_opt != nullptr) ? (buckets_opt + static_cast<size_t>(plan.m) * 64u) : nullptr;
    uint8_t* b2 = (buckets_opt != nullptr) ? (buckets_opt + static_cast<size_t>(2u * plan.m) * 64u) : nullptr;
    const uint8_t* tag_coords_3 = plan.tag_coords_3;

    if (plan.piv4_cols != nullptr && strip_len == 64u && reidx) {
        const ColIdx* p4 = plan.piv4_cols;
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
                    const Strip64 vin = (sp != nullptr) ? strip64_loadu(sp + off) : strip64_zero();
                    const Strip64 t01 = strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(p4[0]) * 64u),
                                                    strip64_loadu(d_stripe + static_cast<size_t>(p4[1]) * 64u));
                    const Strip64 t23 = strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(p4[2]) * 64u),
                                                    strip64_loadu(d_stripe + static_cast<size_t>(p4[3]) * 64u));
                    p4 += 4u;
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
                const uint8_t* sp = input_ptrs[O[step]];
                const Strip64 vin = (sp != nullptr) ? strip64_loadu(sp + off) : strip64_zero();
                const Strip64 t01 = strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(p4[0]) * 64u),
                                                strip64_loadu(d_stripe + static_cast<size_t>(p4[1]) * 64u));
                const Strip64 t23 = strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(p4[2]) * 64u),
                                                strip64_loadu(d_stripe + static_cast<size_t>(p4[3]) * 64u));
                p4 += 4u;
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

    if (plan.piv4_cols != nullptr) {
        const ColIdx* p4 = plan.piv4_cols;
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
                const Strip64 vin = load_rhs_64(input_ptrs, pkt_count, static_cast<uint32_t>(O[step]), off, strip_len);
                const Strip64 t01 = strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(p4[0]) * 64u),
                                                strip64_loadu(d_stripe + static_cast<size_t>(p4[1]) * 64u));
                const Strip64 t23 = strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(p4[2]) * 64u),
                                                strip64_loadu(d_stripe + static_cast<size_t>(p4[3]) * 64u));
                p4 += 4u;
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

    for (uint32_t step = 0u; step < p0; ++step) {
        const uint32_t dst_slot = reidx ? step : static_cast<uint32_t>(plan.C[step]);
        const uint32_t row = static_cast<uint32_t>(plan.O[step]);
        Strip64 acc = load_rhs_64(input_ptrs, pkt_count, row, off, strip_len);
        const ColIdx* rcols = nullptr;
        uint32_t rlen = 0u;
        neon_get_plan_row(plan, row, &rcols, &rlen);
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

template <typename ColIdx>
bool neon_solve_strip_64_impl(const Wh3SparseStripPlanT<ColIdx>* plan,
                              const uint8_t* const* input_ptrs, size_t off, size_t strip_len,
                              uint8_t* d_stripe, uint8_t* w_buf,
                              uint8_t* shared_stage, uint8_t* ab_buf) noexcept {
    const uint32_t p0 = plan->p0, u = plan->u, q = plan->q, h = plan->h, h2_blk = plan->h2_blk;
    const bool reidx = (plan->reindexed_d_stripe != 0u);

    if (reidx) {
        if (plan->n > p0) neon_zero_strips_64(d_stripe + static_cast<size_t>(p0) * 64u, plan->n - p0);
    } else {
        for (uint32_t i = 0u; i < u; ++i) strip64_storeu(d_stripe + static_cast<size_t>(plan->C[p0 + i]) * 64u, strip64_zero());
    }

    const size_t m3_padded = static_cast<size_t>(plan->m3_blk) * 8u;
    neon_zero_strips_64(shared_stage, m3_padded);
    neon_run_sparse_pivots(*plan, input_ptrs, off, strip_len, d_stripe, shared_stage);
    neon_transpose_8x64_blocks(shared_stage, plan->m3_blk);
    neon_panel_matvec_impl(ab_buf, shared_stage, plan->R_panels, h2_blk, plan->m3_blk, false);

    if (q > 0u) {
        const size_t e_padded = static_cast<size_t>(plan->q_blk) * 8u;
        const ColIdx* r5 = plan->res5_cols;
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
            } else {
                const ColIdx* rcols = nullptr;
                uint32_t rlen = 0u;
                neon_get_plan_row(*plan, row, &rcols, &rlen);
                for (uint32_t t = 0u; t < rlen; ++t) {
                    acc = strip64_xor(acc, strip64_loadu(d_stripe + static_cast<size_t>(rcols[t]) * 64u));
                }
            }
            strip64_storeu(shared_stage + static_cast<size_t>(m_idx) * 64u, acc);
        }
        if (q < e_padded) neon_zero_strips_64(shared_stage + static_cast<size_t>(q) * 64u, e_padded - q);
        neon_transpose_8x64_blocks(shared_stage, plan->q_blk);
        if (plan->q_chk > 0u) {
            alignas(16) uint8_t chk_blk_raw[512];
            uint8_t* cp = neon_opaque_ptr(chk_blk_raw);
            for (uint32_t bi = 0u; bi < plan->chk_blk; ++bi) {
                neon_panel_matvec_impl(cp, shared_stage,
                                       plan->Q_bot_panels + static_cast<size_t>(bi) * plan->q_blk,
                                       1u, plan->q_blk, false);
                Strip64 err_or = strip64_zero();
                for (size_t r = 0u; r < 8u; ++r) err_or = strip64_or(err_or, strip64_loadu(cp + r * 64u));
                if (!strip64_is_zero(err_or)) return false;
            }
        }
        if (plan->r_blk > 0u) {
            neon_panel_matvec_impl(w_buf, shared_stage, plan->Q_top_panels, plan->r_blk, plan->q_blk, false);
        }
    }

    if (plan->r_blk > 0u) neon_panel_matvec_impl(ab_buf, w_buf, plan->U_p_panels, h2_blk, plan->r_blk, true);
    neon_transpose_8x64_blocks(ab_buf, h2_blk);

    uint8_t* rh_buf = ab_buf;
    uint8_t* if_buf = ab_buf + static_cast<size_t>(h) * 64u;
    for (uint32_t r = 0u; r < h; ++r) {
        const Strip64 ra = strip64_loadu(rh_buf + static_cast<size_t>(r) * 64u);
        const Strip64 rb = strip64_loadu(if_buf + static_cast<size_t>(r) * 64u);
        strip64_storeu(rh_buf + static_cast<size_t>(r) * 64u, strip64_xor(ra, neon_gf64_xt_strip(rb)));
    }

    if (!neon_execute_pencil_64_panels(plan->pencil, plan->pencil_panels,
                                       plan->orig_A, plan->orig_B, rh_buf, if_buf, shared_stage)) {
        return false;
    }

    if (plan->rank_r > 0u) {
        if (plan->free_f > 0u) {
            const size_t f_padded = static_cast<size_t>(plan->f_blk) * 8u;
            if (plan->free_f < f_padded) neon_zero_strips_64(if_buf + static_cast<size_t>(plan->free_f) * 64u, f_padded - plan->free_f);
            neon_transpose_8x64_blocks(if_buf, plan->f_blk);
            neon_panel_matvec_impl(w_buf, if_buf, plan->Y_panels, plan->r_blk, plan->f_blk, true);
            neon_transpose_8x64_blocks(if_buf, plan->f_blk);
        }
        neon_transpose_8x64_blocks(w_buf, plan->r_blk);
    }

    if (reidx) {
        neon_copy_strips_64(d_stripe + static_cast<size_t>(p0) * 64u, w_buf, plan->rank_r);
        neon_copy_strips_64(d_stripe + static_cast<size_t>(p0 + plan->rank_r) * 64u, if_buf, plan->free_f);
    } else {
        for (uint32_t i = 0u; i < plan->rank_r; ++i) {
            strip64_storeu(d_stripe + static_cast<size_t>(plan->C[p0 + plan->piv_cols[i]]) * 64u,
                           strip64_loadu(w_buf + static_cast<size_t>(i) * 64u));
        }
        for (uint32_t c = 0u; c < plan->free_f; ++c) {
            strip64_storeu(d_stripe + static_cast<size_t>(plan->C[p0 + plan->free_cols[c]]) * 64u,
                           strip64_loadu(if_buf + static_cast<size_t>(c) * 64u));
        }
    }
    neon_run_sparse_pivots(*plan, input_ptrs, off, strip_len, d_stripe, nullptr);
    return true;
}

bool neon_solve_strip_64_u16(const Wh3SparseStripPlanU16* plan, const uint8_t* const* input_ptrs,
                             size_t off, size_t strip_len, uint8_t* d_stripe, uint8_t* w_buf,
                             uint8_t* shared_stage, uint8_t* ab_buf) noexcept {
    return neon_solve_strip_64_impl<uint16_t>(plan, input_ptrs, off, strip_len, d_stripe, w_buf, shared_stage, ab_buf);
}

bool neon_solve_strip_64_u32(const Wh3SparseStripPlanU32* plan, const uint8_t* const* input_ptrs,
                             size_t off, size_t strip_len, uint8_t* d_stripe, uint8_t* w_buf,
                             uint8_t* shared_stage, uint8_t* ab_buf) noexcept {
    return neon_solve_strip_64_impl<uint32_t>(plan, input_ptrs, off, strip_len, d_stripe, w_buf, shared_stage, ab_buf);
}

template <typename ColIdx>
void neon_emit_sparse_64_impl(const uint8_t* d_stripe, const ColIdx* emit_cols, const uint32_t* dst_indices,
                              size_t count, uint32_t max_supp_deg, uint8_t* const* dst_ptrs,
                              uint8_t* dst_base, size_t dst_stride, size_t off, size_t strip_len) noexcept {
    if (strip_len == 64u && max_supp_deg == 5u && dst_ptrs != nullptr && dst_indices == nullptr) {
        size_t i = 0u;
        for (; i + 1u < count; i += 2u) {
            const ColIdx* c0 = emit_cols + i * 5u;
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
            strip64_storeu(dst_ptrs[i] + off, a0);
            strip64_storeu(dst_ptrs[i + 1u] + off, a1);
        }
        if (i < count) {
            const ColIdx* cs = emit_cols + i * 5u;
            const Strip64 a = strip64_xor(strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(cs[0]) * 64u),
                                                      strip64_loadu(d_stripe + static_cast<size_t>(cs[1]) * 64u)),
                                          strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(cs[2]) * 64u),
                                                      strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(cs[3]) * 64u),
                                                                  strip64_loadu(d_stripe + static_cast<size_t>(cs[4]) * 64u))));
            strip64_storeu(dst_ptrs[i] + off, a);
        }
        return;
    }

    for (size_t i = 0u; i < count; ++i) {
        const ColIdx* cs = emit_cols + i * max_supp_deg;
        Strip64 acc = strip64_xor(strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(cs[0]) * 64u),
                                              strip64_loadu(d_stripe + static_cast<size_t>(cs[1]) * 64u)),
                                  strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(cs[2]) * 64u),
                                              strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(cs[3]) * 64u),
                                                          strip64_loadu(d_stripe + static_cast<size_t>(cs[4]) * 64u))));
        if (max_supp_deg == 6u && cs[5] != col_sentinel<ColIdx>()) {
            acc = strip64_xor(acc, strip64_loadu(d_stripe + static_cast<size_t>(cs[5]) * 64u));
        }
        const size_t slot = (dst_indices != nullptr) ? static_cast<size_t>(dst_indices[i]) : i;
        uint8_t* dst = (dst_ptrs != nullptr) ? dst_ptrs[slot] : (dst_base + slot * dst_stride);
        store_strip_len(dst + off, acc, strip_len);
    }
}

void neon_emit_sparse_64_u16(const uint8_t* d_stripe, const uint16_t* emit_cols, const uint32_t* dst_indices,
                             size_t count, uint32_t max_supp_deg, uint8_t* const* dst_ptrs,
                             uint8_t* dst_base, size_t dst_stride, size_t off, size_t strip_len) noexcept {
    neon_emit_sparse_64_impl<uint16_t>(
        d_stripe, emit_cols, dst_indices, count, max_supp_deg, dst_ptrs, dst_base, dst_stride, off, strip_len);
}

void neon_emit_sparse_64_u32(const uint8_t* d_stripe, const uint32_t* emit_cols, const uint32_t* dst_indices,
                             size_t count, uint32_t max_supp_deg, uint8_t* const* dst_ptrs,
                             uint8_t* dst_base, size_t dst_stride, size_t off, size_t strip_len) noexcept {
    neon_emit_sparse_64_impl<uint32_t>(
        d_stripe, emit_cols, dst_indices, count, max_supp_deg, dst_ptrs, dst_base, dst_stride, off, strip_len);
}

const Wh3KernelTable kNeonTable = {
    "NEON",
    static_cast<uint32_t>(WirehairV3Isa_NEON),
    0u,
    &neon_xor_row,
    &neon_xor_row_copy,
    &neon_xor_64,
    &neon_or_reduce_64,
    &neon_transpose_8x64,
    &neon_panel_matvec_64,
    &neon_panel_matvec_xor_64,
    &neon_gf64_mul_64,
    &neon_gf64_xt_64,
    &neon_gf64_xt_xor_64,
    &neon_gf64_xor_xt_64,
    &neon_siphash24_batch,
    &neon_siphash24_counter_batch,
    &neon_sample_pc_support_retry0_u16,
    &neon_sample_pc_support_retry0_u32,
    &neon_symbolic_f_and_h_u16,
    &neon_symbolic_f_and_h_u32,
    &neon_m4ri_rref,
    &neon_reverse_tag_prop_96_u16,
    &neon_reverse_tag_prop_96_u32,
    &neon_execute_pencil_64,
    &neon_execute_pencil_64_panels,
    &neon_solve_strip_64_u16,
    &neon_solve_strip_64_u32,
    &neon_emit_sparse_64_u16,
    &neon_emit_sparse_64_u32
};

}  // namespace

const Wh3KernelTable* get_wh3_kernels_neon() noexcept {
    return &kNeonTable;
}

}  // namespace v3
}  // namespace wirehair

#else

namespace wirehair {
namespace v3 {

const Wh3KernelTable* get_wh3_kernels_neon() noexcept {
    return get_wh3_kernels_scalar();
}

}  // namespace v3
}  // namespace wirehair

#endif
