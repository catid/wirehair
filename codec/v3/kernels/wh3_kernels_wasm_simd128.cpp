// Copyright (c) 2026 Christopher A. Taylor.  All rights reserved.
// BSD-3-Clause License.
//
// WebAssembly SIMD128 (<wasm_simd128.h>) leaf kernels for Wirehair V3
// Pure-Binary + 32/48-Row GF(2^64) (0x1B) Matrix-Pencil Codec.
//
// Invariants:
//   - Isolated per-TU `-msimd128` compilation (0 SIMD128 instructions in baseline/scalar TUs).
//   - 2x output-block x 4x-unrolled 64B (`4 x v128_t`) `wasm_i8x16_swizzle` 4-bit nibble-LUT
//     8x8 pure-binary bit-panels (consuming precomputed OPT-05 `R_lut32`/`Y_lut32`/`pencil_lut32`).
//   - 24-`v128.bitselect` 8x16-byte bit-matrix transpose (`wasm_transpose_8x64`).
//   - Deinterleaved byte-plane Karatsuba `wasm_i8x16_swizzle` 8-lane GF(2^64) mod 0x1B multiplier
//     + 4-op `i64x2.shl`/`i64x2.shr_s` companion shift (`gf64_xt_64`).
//   - 2-wide `i64x2` SipHash-2-4 & Retry-0 support samplers (`u16` & `u32`).
//   - Always full 64-byte (`4 x v128_t`) strips; null-safe `input_ptrs[row] == nullptr`;
//     0 COMDATs, 0 global ctors, 0 dynamic heap allocations.

#include "wh3_kernels.hpp"
#include "wirehair/wirehair_v3.h"

#if defined(__wasm_simd128__)

#include <wasm_simd128.h>
#include <cstring>

#if defined(__GNUC__) || defined(__clang__)
#define WH3_WASM_NOINLINE __attribute__((noinline))
#define WH3_WASM_ALWAYS_INLINE __attribute__((always_inline)) inline
#define WH3_RESTRICT __restrict__
#else
#define WH3_WASM_NOINLINE
#define WH3_WASM_ALWAYS_INLINE inline
#define WH3_RESTRICT
#endif

#if defined(__clang__)
#define WH3_WASM_SCALAR_TAIL _Pragma("clang loop vectorize(disable)") _Pragma("clang loop interleave(disable)")
#else
#define WH3_WASM_SCALAR_TAIL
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
    return static_cast<uint32_t>(__builtin_ctzll(x));
}

inline uint32_t parity64_fast(uint64_t x) noexcept {
    x ^= x >> 32u;
    x ^= x >> 16u;
    x ^= x >> 8u;
    x ^= x >> 4u;
    return static_cast<uint32_t>((0x6996u >> (x & 0xFu)) & 1u);
}

// ============================================================================
// 1. 64-Byte (4 x v128_t) Strip & Row XOR Primitives
// ============================================================================

WH3_WASM_ALWAYS_INLINE v128_t wh3_wasm_swizzle(v128_t lut, v128_t idx) noexcept {
#if defined(__wasm_relaxed_simd__)
    return wasm_i8x16_relaxed_swizzle(lut, idx);
#else
    return wasm_i8x16_swizzle(lut, idx);
#endif
}

struct Strip64 {
    v128_t v0, v1, v2, v3;
};

WH3_WASM_ALWAYS_INLINE Strip64 strip64_zero() noexcept {
    const v128_t z = wasm_i8x16_const_splat(0);
    return {z, z, z, z};
}

WH3_WASM_ALWAYS_INLINE Strip64 strip64_loadu(const uint8_t* p) noexcept {
    return {
        wasm_v128_load(p + 0u),
        wasm_v128_load(p + 16u),
        wasm_v128_load(p + 32u),
        wasm_v128_load(p + 48u)
    };
}

WH3_WASM_ALWAYS_INLINE void strip64_storeu(uint8_t* p, Strip64 v) noexcept {
    wasm_v128_store(p + 0u,  v.v0);
    wasm_v128_store(p + 16u, v.v1);
    wasm_v128_store(p + 32u, v.v2);
    wasm_v128_store(p + 48u, v.v3);
}

WH3_WASM_ALWAYS_INLINE Strip64 strip64_xor(Strip64 a, Strip64 b) noexcept {
    return {
        wasm_v128_xor(a.v0, b.v0),
        wasm_v128_xor(a.v1, b.v1),
        wasm_v128_xor(a.v2, b.v2),
        wasm_v128_xor(a.v3, b.v3)
    };
}

WH3_WASM_ALWAYS_INLINE Strip64 strip64_or(Strip64 a, Strip64 b) noexcept {
    return {
        wasm_v128_or(a.v0, b.v0),
        wasm_v128_or(a.v1, b.v1),
        wasm_v128_or(a.v2, b.v2),
        wasm_v128_or(a.v3, b.v3)
    };
}

WH3_WASM_ALWAYS_INLINE bool strip64_is_zero(Strip64 a) noexcept {
    const v128_t o = wasm_v128_or(wasm_v128_or(a.v0, a.v1), wasm_v128_or(a.v2, a.v3));
    return !wasm_v128_any_true(o);
}

WH3_WASM_NOINLINE void wasm_copy_strips_64(uint8_t* dst, const uint8_t* src, size_t n_strips) noexcept {
    for (size_t s = 0u; s < n_strips; ++s) {
        strip64_storeu(dst + s * 64u, strip64_loadu(src + s * 64u));
    }
}

WH3_WASM_NOINLINE void wasm_zero_strips_64(uint8_t* dst, size_t n_strips) noexcept {
    const Strip64 z = strip64_zero();
    for (size_t s = 0u; s < n_strips; ++s) {
        strip64_storeu(dst + s * 64u, z);
    }
}

inline Strip64 load_strip_len(const uint8_t* src, size_t strip_len) noexcept {
    if (strip_len == 64u) {
        return strip64_loadu(src);
    }
    alignas(16) uint8_t tmp[64] = {};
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
        alignas(16) uint8_t tmp[64];
        strip64_storeu(tmp, v);
        std::memcpy(dst, tmp, strip_len);
    }
}

template <typename Inputs>
WH3_WASM_ALWAYS_INLINE Strip64 load_rhs_64(Inputs input_ptrs, uint32_t pkt_count,
                                           uint32_t row, size_t off, size_t strip_len) noexcept {
    if (row >= pkt_count) return strip64_zero();
    const uint8_t* sp = input_ptrs[row];
    if (sp == nullptr) return strip64_zero();
    return load_strip_len(sp + off, strip_len);
}

void wasm_xor_row(uint8_t* dst, const uint8_t* src, size_t bytes) noexcept {
    size_t i = 0u;
    for (; i + 64u <= bytes; i += 64u) {
        strip64_storeu(dst + i, strip64_xor(strip64_loadu(dst + i), strip64_loadu(src + i)));
    }
    for (; i + 16u <= bytes; i += 16u) {
        wasm_v128_store(dst + i, wasm_v128_xor(wasm_v128_load(dst + i), wasm_v128_load(src + i)));
    }
    if (i + 8u <= bytes) {
        uint64_t a, b;
        std::memcpy(&a, dst + i, 8u);
        std::memcpy(&b, src + i, 8u);
        a ^= b;
        std::memcpy(dst + i, &a, 8u);
        i += 8u;
    }
    WH3_WASM_SCALAR_TAIL
    for (; i < bytes; ++i) {
        dst[i] = static_cast<uint8_t>(dst[i] ^ src[i]);
    }
}

void wasm_xor_row_copy(uint8_t* dst, const uint8_t* a, const uint8_t* b, size_t bytes) noexcept {
    size_t i = 0u;
    for (; i + 64u <= bytes; i += 64u) {
        strip64_storeu(dst + i, strip64_xor(strip64_loadu(a + i), strip64_loadu(b + i)));
    }
    for (; i + 16u <= bytes; i += 16u) {
        wasm_v128_store(dst + i, wasm_v128_xor(wasm_v128_load(a + i), wasm_v128_load(b + i)));
    }
    if (i + 8u <= bytes) {
        uint64_t va, vb;
        std::memcpy(&va, a + i, 8u);
        std::memcpy(&vb, b + i, 8u);
        va ^= vb;
        std::memcpy(dst + i, &va, 8u);
        i += 8u;
    }
    WH3_WASM_SCALAR_TAIL
    for (; i < bytes; ++i) {
        dst[i] = static_cast<uint8_t>(a[i] ^ b[i]);
    }
}

void wasm_xor_64(uint8_t* dst64, const uint8_t* src64) noexcept {
    strip64_storeu(dst64, strip64_xor(strip64_loadu(dst64), strip64_loadu(src64)));
}

uint64_t wasm_or_reduce_64(const uint8_t* src64) noexcept {
    return strip64_is_zero(strip64_loadu(src64)) ? 0u : 1u;
}

// ============================================================================
// 2. 8x64 Bit-Transpose & 2x-Block x 64B Tiled `wasm_i8x16_swizzle` Panels
// ============================================================================

inline void wasm_transpose_8x16_slice(uint8_t* base) noexcept {
    const v128_t m55 = wasm_i8x16_const_splat(0x55);
    const v128_t m33 = wasm_i8x16_const_splat(0x33);
    const v128_t m0F = wasm_i8x16_const_splat(0x0F);

    v128_t r0 = wasm_v128_load(base + 0u * 64u);
    v128_t r1 = wasm_v128_load(base + 1u * 64u);
    v128_t r2 = wasm_v128_load(base + 2u * 64u);
    v128_t r3 = wasm_v128_load(base + 3u * 64u);
    v128_t r4 = wasm_v128_load(base + 4u * 64u);
    v128_t r5 = wasm_v128_load(base + 5u * 64u);
    v128_t r6 = wasm_v128_load(base + 6u * 64u);
    v128_t r7 = wasm_v128_load(base + 7u * 64u);

    {
        v128_t a, b;
        a = r0; b = r1;
        r0 = wasm_v128_bitselect(a, wasm_i16x8_shl(b, 1), m55);
        r1 = wasm_v128_bitselect(wasm_u16x8_shr(a, 1), b, m55);
        a = r2; b = r3;
        r2 = wasm_v128_bitselect(a, wasm_i16x8_shl(b, 1), m55);
        r3 = wasm_v128_bitselect(wasm_u16x8_shr(a, 1), b, m55);
        a = r4; b = r5;
        r4 = wasm_v128_bitselect(a, wasm_i16x8_shl(b, 1), m55);
        r5 = wasm_v128_bitselect(wasm_u16x8_shr(a, 1), b, m55);
        a = r6; b = r7;
        r6 = wasm_v128_bitselect(a, wasm_i16x8_shl(b, 1), m55);
        r7 = wasm_v128_bitselect(wasm_u16x8_shr(a, 1), b, m55);
    }
    {
        v128_t a, b;
        a = r0; b = r2;
        r0 = wasm_v128_bitselect(a, wasm_i16x8_shl(b, 2), m33);
        r2 = wasm_v128_bitselect(wasm_u16x8_shr(a, 2), b, m33);
        a = r1; b = r3;
        r1 = wasm_v128_bitselect(a, wasm_i16x8_shl(b, 2), m33);
        r3 = wasm_v128_bitselect(wasm_u16x8_shr(a, 2), b, m33);
        a = r4; b = r6;
        r4 = wasm_v128_bitselect(a, wasm_i16x8_shl(b, 2), m33);
        r6 = wasm_v128_bitselect(wasm_u16x8_shr(a, 2), b, m33);
        a = r5; b = r7;
        r5 = wasm_v128_bitselect(a, wasm_i16x8_shl(b, 2), m33);
        r7 = wasm_v128_bitselect(wasm_u16x8_shr(a, 2), b, m33);
    }
    {
        v128_t a, b;
        a = r0; b = r4;
        r0 = wasm_v128_bitselect(a, wasm_i16x8_shl(b, 4), m0F);
        r4 = wasm_v128_bitselect(wasm_u16x8_shr(a, 4), b, m0F);
        a = r1; b = r5;
        r1 = wasm_v128_bitselect(a, wasm_i16x8_shl(b, 4), m0F);
        r5 = wasm_v128_bitselect(wasm_u16x8_shr(a, 4), b, m0F);
        a = r2; b = r6;
        r2 = wasm_v128_bitselect(a, wasm_i16x8_shl(b, 4), m0F);
        r6 = wasm_v128_bitselect(wasm_u16x8_shr(a, 4), b, m0F);
        a = r3; b = r7;
        r3 = wasm_v128_bitselect(a, wasm_i16x8_shl(b, 4), m0F);
        r7 = wasm_v128_bitselect(wasm_u16x8_shr(a, 4), b, m0F);
    }

    wasm_v128_store(base + 0u * 64u, r0);
    wasm_v128_store(base + 1u * 64u, r1);
    wasm_v128_store(base + 2u * 64u, r2);
    wasm_v128_store(base + 3u * 64u, r3);
    wasm_v128_store(base + 4u * 64u, r4);
    wasm_v128_store(base + 5u * 64u, r5);
    wasm_v128_store(base + 6u * 64u, r6);
    wasm_v128_store(base + 7u * 64u, r7);
}

inline void wasm_transpose_8x64_inline(uint8_t* rows_8x64) noexcept {
    wasm_transpose_8x16_slice(rows_8x64 + 0u);
    wasm_transpose_8x16_slice(rows_8x64 + 16u);
    wasm_transpose_8x16_slice(rows_8x64 + 32u);
    wasm_transpose_8x16_slice(rows_8x64 + 48u);
}

WH3_WASM_NOINLINE void wasm_transpose_8x64_blocks(uint8_t* base, uint32_t n_blk) noexcept {
    for (uint32_t b = 0u; b < n_blk; ++b) {
        wasm_transpose_8x64_inline(base + static_cast<size_t>(b) * 512u);
    }
}

void wasm_transpose_8x64(uint8_t* rows_8x64) noexcept {
    wasm_transpose_8x64_inline(rows_8x64);
}

inline v128_t wasm_build_nibble_lut16(uint8_t c0, uint8_t c1, uint8_t c2, uint8_t c3) noexcept {
    const uint64_t b01 = (static_cast<uint64_t>(c0) << 8u) |
                         (static_cast<uint64_t>(c1) << 16u) |
                         (static_cast<uint64_t>(static_cast<uint8_t>(c0 ^ c1)) << 24u);
    const uint64_t l0 = b01 | ((b01 ^ (static_cast<uint64_t>(c2) * 0x01010101ULL)) << 32u);
    const uint64_t l1 = l0 ^ (static_cast<uint64_t>(c3) * 0x0101010101010101ULL);
    return wasm_i64x2_make(static_cast<int64_t>(l0), static_cast<int64_t>(l1));
}

struct WasmLut32 {
    v128_t lo;
    v128_t hi;
};

WH3_WASM_ALWAYS_INLINE WasmLut32 wasm_affine_lut32_regs(uint64_t mat) noexcept {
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

    return WasmLut32{
        wasm_build_nibble_lut16(static_cast<uint8_t>(x),
                                static_cast<uint8_t>(x >> 8u),
                                static_cast<uint8_t>(x >> 16u),
                                static_cast<uint8_t>(x >> 24u)),
        wasm_build_nibble_lut16(static_cast<uint8_t>(x >> 32u),
                                static_cast<uint8_t>(x >> 40u),
                                static_cast<uint8_t>(x >> 48u),
                                static_cast<uint8_t>(x >> 56u))
    };
}

template <bool UseLut32>
WH3_WASM_NOINLINE void wasm_panel_matvec_t(uint8_t* dst_transposed,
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
    const v128_t m0F = wasm_i8x16_const_splat(0x0F);

    if constexpr (!UseLut32) {
        uint32_t bi = 0u;
        for (; bi + 1u < out_blocks; bi += 2u) {
            uint8_t* dst0 = dst_transposed + static_cast<size_t>(bi) * 512u;
            uint8_t* dst1 = dst0 + 512u;
            if (!accumulate_dst) {
                wasm_zero_strips_64(dst0, 16u);
            }
            const uint64_t* row0 = gfni_blocks + static_cast<size_t>(bi) * in_blocks;
            const uint64_t* row1 = row0 + in_blocks;
            for (uint32_t j = 0u; j < in_blocks; ++j) {
                const uint64_t m0 = row0[j];
                const uint64_t m1 = row1[j];
                const uint8_t* s_base = src_transposed + static_cast<size_t>(j) * 512u;
                if (m0 != 0u && m1 != 0u) {
                    const WasmLut32 lut0 = wasm_affine_lut32_regs(m0);
                    const WasmLut32 lut1 = wasm_affine_lut32_regs(m1);
                    const v128_t tlo0 = lut0.lo, thi0 = lut0.hi;
                    const v128_t tlo1 = lut1.lo, thi1 = lut1.hi;
                    for (size_t off_b = 0u; off_b < 512u; off_b += 64u) {
                        v128_t a0 = wasm_v128_load(dst0 + off_b + 0u);
                        v128_t a1 = wasm_v128_load(dst0 + off_b + 16u);
                        v128_t a2 = wasm_v128_load(dst0 + off_b + 32u);
                        v128_t a3 = wasm_v128_load(dst0 + off_b + 48u);
                        v128_t b0 = wasm_v128_load(dst1 + off_b + 0u);
                        v128_t b1 = wasm_v128_load(dst1 + off_b + 16u);
                        v128_t b2 = wasm_v128_load(dst1 + off_b + 32u);
                        v128_t b3 = wasm_v128_load(dst1 + off_b + 48u);
                        auto step_pair = [&](v128_t& aa, v128_t& bb, size_t d) noexcept {
                            const v128_t v  = wasm_v128_load(s_base + off_b + d);
                            const v128_t lo = wasm_v128_and(v, m0F);
                            const v128_t hi = wasm_v128_and(wasm_u16x8_shr(v, 4), m0F);
                            aa = wasm_v128_xor(aa, wasm_v128_xor(wh3_wasm_swizzle(tlo0, lo), wh3_wasm_swizzle(thi0, hi)));
                            bb = wasm_v128_xor(bb, wasm_v128_xor(wh3_wasm_swizzle(tlo1, lo), wh3_wasm_swizzle(thi1, hi)));
                        };
                        step_pair(a0, b0, 0u);  step_pair(a1, b1, 16u);
                        step_pair(a2, b2, 32u); step_pair(a3, b3, 48u);
                        wasm_v128_store(dst0 + off_b + 0u,  a0); wasm_v128_store(dst0 + off_b + 16u, a1);
                        wasm_v128_store(dst0 + off_b + 32u, a2); wasm_v128_store(dst0 + off_b + 48u, a3);
                        wasm_v128_store(dst1 + off_b + 0u,  b0); wasm_v128_store(dst1 + off_b + 16u, b1);
                        wasm_v128_store(dst1 + off_b + 32u, b2); wasm_v128_store(dst1 + off_b + 48u, b3);
                    }
                } else if (m0 != 0u) {
                    const WasmLut32 lut0 = wasm_affine_lut32_regs(m0);
                    const v128_t tlo0 = lut0.lo, thi0 = lut0.hi;
                    for (size_t off_b = 0u; off_b < 512u; off_b += 64u) {
                        v128_t a0 = wasm_v128_load(dst0 + off_b + 0u);
                        v128_t a1 = wasm_v128_load(dst0 + off_b + 16u);
                        v128_t a2 = wasm_v128_load(dst0 + off_b + 32u);
                        v128_t a3 = wasm_v128_load(dst0 + off_b + 48u);
                        auto step_one = [&](v128_t& aa, size_t d) noexcept {
                            const v128_t v  = wasm_v128_load(s_base + off_b + d);
                            const v128_t lo = wasm_v128_and(v, m0F);
                            const v128_t hi = wasm_v128_and(wasm_u16x8_shr(v, 4), m0F);
                            aa = wasm_v128_xor(aa, wasm_v128_xor(wh3_wasm_swizzle(tlo0, lo), wh3_wasm_swizzle(thi0, hi)));
                        };
                        step_one(a0, 0u); step_one(a1, 16u); step_one(a2, 32u); step_one(a3, 48u);
                        wasm_v128_store(dst0 + off_b + 0u,  a0); wasm_v128_store(dst0 + off_b + 16u, a1);
                        wasm_v128_store(dst0 + off_b + 32u, a2); wasm_v128_store(dst0 + off_b + 48u, a3);
                    }
                } else if (m1 != 0u) {
                    const WasmLut32 lut1 = wasm_affine_lut32_regs(m1);
                    const v128_t tlo1 = lut1.lo, thi1 = lut1.hi;
                    for (size_t off_b = 0u; off_b < 512u; off_b += 64u) {
                        v128_t b0 = wasm_v128_load(dst1 + off_b + 0u);
                        v128_t b1 = wasm_v128_load(dst1 + off_b + 16u);
                        v128_t b2 = wasm_v128_load(dst1 + off_b + 32u);
                        v128_t b3 = wasm_v128_load(dst1 + off_b + 48u);
                        auto step_one = [&](v128_t& bb, size_t d) noexcept {
                            const v128_t v  = wasm_v128_load(s_base + off_b + d);
                            const v128_t lo = wasm_v128_and(v, m0F);
                            const v128_t hi = wasm_v128_and(wasm_u16x8_shr(v, 4), m0F);
                            bb = wasm_v128_xor(bb, wasm_v128_xor(wh3_wasm_swizzle(tlo1, lo), wh3_wasm_swizzle(thi1, hi)));
                        };
                        step_one(b0, 0u); step_one(b1, 16u); step_one(b2, 32u); step_one(b3, 48u);
                        wasm_v128_store(dst1 + off_b + 0u,  b0); wasm_v128_store(dst1 + off_b + 16u, b1);
                        wasm_v128_store(dst1 + off_b + 32u, b2); wasm_v128_store(dst1 + off_b + 48u, b3);
                    }
                }
            }
        }
        if (bi < out_blocks) {
            uint8_t* dst_blk = dst_transposed + static_cast<size_t>(bi) * 512u;
            if (!accumulate_dst) {
                wasm_zero_strips_64(dst_blk, 8u);
            }
            const uint64_t* row_mats = gfni_blocks + static_cast<size_t>(bi) * in_blocks;
            for (uint32_t j = 0u; j < in_blocks; ++j) {
                const uint64_t m = row_mats[j];
                if (m == 0u) continue;
                const WasmLut32 lut = wasm_affine_lut32_regs(m);
                const v128_t tlo = lut.lo, thi = lut.hi;
                const uint8_t* s_base = src_transposed + static_cast<size_t>(j) * 512u;
                for (size_t off_b = 0u; off_b < 512u; off_b += 64u) {
                    v128_t a0 = wasm_v128_load(dst_blk + off_b + 0u);
                    v128_t a1 = wasm_v128_load(dst_blk + off_b + 16u);
                    v128_t a2 = wasm_v128_load(dst_blk + off_b + 32u);
                    v128_t a3 = wasm_v128_load(dst_blk + off_b + 48u);
                    auto step = [&](v128_t& aa, size_t d) noexcept {
                        const v128_t v  = wasm_v128_load(s_base + off_b + d);
                        const v128_t lo = wasm_v128_and(v, m0F);
                        const v128_t hi = wasm_v128_and(wasm_u16x8_shr(v, 4), m0F);
                        aa = wasm_v128_xor(aa, wasm_v128_xor(wh3_wasm_swizzle(tlo, lo), wh3_wasm_swizzle(thi, hi)));
                    };
                    step(a0, 0u); step(a1, 16u); step(a2, 32u); step(a3, 48u);
                    wasm_v128_store(dst_blk + off_b + 0u,  a0); wasm_v128_store(dst_blk + off_b + 16u, a1);
                    wasm_v128_store(dst_blk + off_b + 32u, a2); wasm_v128_store(dst_blk + off_b + 48u, a3);
                }
            }
        }
        return;
    }

    uint32_t bi = 0u;
    for (; bi + 1u < out_blocks; bi += 2u) {
        uint8_t* dst0 = dst_transposed + static_cast<size_t>(bi) * 512u;
        uint8_t* dst1 = dst0 + 512u;
        const uint64_t* row0 = gfni_blocks + static_cast<size_t>(bi) * in_blocks;
        const uint64_t* row1 = row0 + in_blocks;
        const uint8_t* lt0 = lut32 + static_cast<size_t>(bi) * in_blocks * 32u;
        const uint8_t* lt1 = lt0 + static_cast<size_t>(in_blocks) * 32u;

        for (size_t off_b = 0u; off_b < 512u; off_b += 64u) {
            v128_t a0, a1, a2, a3;
            v128_t b0, b1, b2, b3;
            if (accumulate_dst) {
                a0 = wasm_v128_load(dst0 + off_b + 0u);  a1 = wasm_v128_load(dst0 + off_b + 16u);
                a2 = wasm_v128_load(dst0 + off_b + 32u); a3 = wasm_v128_load(dst0 + off_b + 48u);
                b0 = wasm_v128_load(dst1 + off_b + 0u);  b1 = wasm_v128_load(dst1 + off_b + 16u);
                b2 = wasm_v128_load(dst1 + off_b + 32u); b3 = wasm_v128_load(dst1 + off_b + 48u);
            } else {
                const v128_t z = wasm_i8x16_const_splat(0);
                a0 = z; a1 = z; a2 = z; a3 = z;
                b0 = z; b1 = z; b2 = z; b3 = z;
            }
            for (uint32_t j = 0u; j < in_blocks; ++j) {
                const uint64_t m0 = row0[j];
                const uint64_t m1 = row1[j];
                if (m0 != 0u && m1 != 0u) {
                    const uint8_t* sb = src_transposed + static_cast<size_t>(j) * 512u + off_b;
                    const uint8_t* c0 = lt0 + static_cast<size_t>(j) * 32u;
                    const uint8_t* c1 = lt1 + static_cast<size_t>(j) * 32u;
                    const v128_t tlo0 = wasm_v128_load(c0);
                    const v128_t thi0 = wasm_v128_load(c0 + 16u);
                    const v128_t tlo1 = wasm_v128_load(c1);
                    const v128_t thi1 = wasm_v128_load(c1 + 16u);
                    auto step_pair = [&](v128_t& aa, v128_t& bb, size_t d) noexcept {
                        const v128_t v  = wasm_v128_load(sb + d);
                        const v128_t lo = wasm_v128_and(v, m0F);
                        const v128_t hi = wasm_v128_and(wasm_u16x8_shr(v, 4), m0F);
                        aa = wasm_v128_xor(aa, wasm_v128_xor(wh3_wasm_swizzle(tlo0, lo), wh3_wasm_swizzle(thi0, hi)));
                        bb = wasm_v128_xor(bb, wasm_v128_xor(wh3_wasm_swizzle(tlo1, lo), wh3_wasm_swizzle(thi1, hi)));
                    };
                    step_pair(a0, b0, 0u);  step_pair(a1, b1, 16u);
                    step_pair(a2, b2, 32u); step_pair(a3, b3, 48u);
                } else if (m0 != 0u) {
                    const uint8_t* sb = src_transposed + static_cast<size_t>(j) * 512u + off_b;
                    const uint8_t* c0 = lt0 + static_cast<size_t>(j) * 32u;
                    const v128_t tlo0 = wasm_v128_load(c0);
                    const v128_t thi0 = wasm_v128_load(c0 + 16u);
                    auto step_one = [&](v128_t& aa, size_t d) noexcept {
                        const v128_t v  = wasm_v128_load(sb + d);
                        const v128_t lo = wasm_v128_and(v, m0F);
                        const v128_t hi = wasm_v128_and(wasm_u16x8_shr(v, 4), m0F);
                        aa = wasm_v128_xor(aa, wasm_v128_xor(wh3_wasm_swizzle(tlo0, lo), wh3_wasm_swizzle(thi0, hi)));
                    };
                    step_one(a0, 0u); step_one(a1, 16u); step_one(a2, 32u); step_one(a3, 48u);
                } else if (m1 != 0u) {
                    const uint8_t* sb = src_transposed + static_cast<size_t>(j) * 512u + off_b;
                    const uint8_t* c1 = lt1 + static_cast<size_t>(j) * 32u;
                    const v128_t tlo1 = wasm_v128_load(c1);
                    const v128_t thi1 = wasm_v128_load(c1 + 16u);
                    auto step_one = [&](v128_t& bb, size_t d) noexcept {
                        const v128_t v  = wasm_v128_load(sb + d);
                        const v128_t lo = wasm_v128_and(v, m0F);
                        const v128_t hi = wasm_v128_and(wasm_u16x8_shr(v, 4), m0F);
                        bb = wasm_v128_xor(bb, wasm_v128_xor(wh3_wasm_swizzle(tlo1, lo), wh3_wasm_swizzle(thi1, hi)));
                    };
                    step_one(b0, 0u); step_one(b1, 16u); step_one(b2, 32u); step_one(b3, 48u);
                }
            }
            wasm_v128_store(dst0 + off_b + 0u,  a0); wasm_v128_store(dst0 + off_b + 16u, a1);
            wasm_v128_store(dst0 + off_b + 32u, a2); wasm_v128_store(dst0 + off_b + 48u, a3);
            wasm_v128_store(dst1 + off_b + 0u,  b0); wasm_v128_store(dst1 + off_b + 16u, b1);
            wasm_v128_store(dst1 + off_b + 32u, b2); wasm_v128_store(dst1 + off_b + 48u, b3);
        }
    }
    if (bi < out_blocks) {
        uint8_t* dst_blk = dst_transposed + static_cast<size_t>(bi) * 512u;
        const uint64_t* row_mats = gfni_blocks + static_cast<size_t>(bi) * in_blocks;
        const uint8_t* lt = lut32 + static_cast<size_t>(bi) * in_blocks * 32u;
        for (size_t off_b = 0u; off_b < 512u; off_b += 64u) {
            v128_t a0, a1, a2, a3;
            if (accumulate_dst) {
                a0 = wasm_v128_load(dst_blk + off_b + 0u);  a1 = wasm_v128_load(dst_blk + off_b + 16u);
                a2 = wasm_v128_load(dst_blk + off_b + 32u); a3 = wasm_v128_load(dst_blk + off_b + 48u);
            } else {
                const v128_t z = wasm_i8x16_const_splat(0);
                a0 = z; a1 = z; a2 = z; a3 = z;
            }
            for (uint32_t j = 0u; j < in_blocks; ++j) {
                if (row_mats[j] == 0u) continue;
                const uint8_t* sb = src_transposed + static_cast<size_t>(j) * 512u + off_b;
                const uint8_t* c  = lt + static_cast<size_t>(j) * 32u;
                const v128_t tlo  = wasm_v128_load(c);
                const v128_t thi  = wasm_v128_load(c + 16u);
                auto step = [&](v128_t& aa, size_t d) noexcept {
                    const v128_t v  = wasm_v128_load(sb + d);
                    const v128_t lo = wasm_v128_and(v, m0F);
                    const v128_t hi = wasm_v128_and(wasm_u16x8_shr(v, 4), m0F);
                    aa = wasm_v128_xor(aa, wasm_v128_xor(wh3_wasm_swizzle(tlo, lo), wh3_wasm_swizzle(thi, hi)));
                };
                step(a0, 0u); step(a1, 16u); step(a2, 32u); step(a3, 48u);
            }
            wasm_v128_store(dst_blk + off_b + 0u,  a0); wasm_v128_store(dst_blk + off_b + 16u, a1);
            wasm_v128_store(dst_blk + off_b + 32u, a2); wasm_v128_store(dst_blk + off_b + 48u, a3);
        }
    }
}

inline void wasm_panel_matvec_impl(uint8_t* dst_transposed,
                                   const uint8_t* src_transposed,
                                   const uint64_t* gfni_blocks,
                                   uint32_t out_blocks,
                                   uint32_t in_blocks,
                                   bool accumulate_dst,
                                   const uint8_t* lut32 = nullptr) noexcept {
    if (lut32 != nullptr) {
        wasm_panel_matvec_t<true>(dst_transposed, src_transposed, gfni_blocks, lut32, out_blocks, in_blocks, accumulate_dst);
    } else {
        wasm_panel_matvec_t<false>(dst_transposed, src_transposed, gfni_blocks, nullptr, out_blocks, in_blocks, accumulate_dst);
    }
}

WH3_WASM_NOINLINE bool wasm_panel_check_zero(const uint8_t* src_transposed,
                                             const uint64_t* gfni_blocks,
                                             uint32_t out_blocks,
                                             uint32_t in_blocks) noexcept {
    const v128_t m0F = wasm_i8x16_const_splat(0x0F);
    alignas(16) uint8_t acc512[512];
    for (uint32_t bi = 0u; bi < out_blocks; ++bi) {
        const uint64_t* row_mats = gfni_blocks + static_cast<size_t>(bi) * in_blocks;
        bool started = false;
        for (uint32_t bj = 0u; bj < in_blocks; ++bj) {
            const uint64_t m = row_mats[bj];
            if (m == 0u) continue;
            const WasmLut32 lut = wasm_affine_lut32_regs(m);
            const v128_t tlo = lut.lo, thi = lut.hi;
            const uint8_t* sb = src_transposed + static_cast<size_t>(bj) * 512u;
            if (!started) {
                for (size_t off_b = 0u; off_b < 512u; off_b += 16u) {
                    const v128_t v  = wasm_v128_load(sb + off_b);
                    const v128_t lo = wasm_v128_and(v, m0F);
                    const v128_t hi = wasm_v128_and(wasm_u16x8_shr(v, 4), m0F);
                    wasm_v128_store(acc512 + off_b, wasm_v128_xor(wh3_wasm_swizzle(tlo, lo), wh3_wasm_swizzle(thi, hi)));
                }
                started = true;
            } else {
                for (size_t off_b = 0u; off_b < 512u; off_b += 16u) {
                    const v128_t v   = wasm_v128_load(sb + off_b);
                    const v128_t lo  = wasm_v128_and(v, m0F);
                    const v128_t hi  = wasm_v128_and(wasm_u16x8_shr(v, 4), m0F);
                    const v128_t cur = wasm_v128_load(acc512 + off_b);
                    wasm_v128_store(acc512 + off_b, wasm_v128_xor(cur, wasm_v128_xor(wh3_wasm_swizzle(tlo, lo), wh3_wasm_swizzle(thi, hi))));
                }
            }
        }
        if (started) {
            v128_t o0 = wasm_v128_load(acc512);
            for (size_t off_b = 16u; off_b < 512u; off_b += 16u) {
                o0 = wasm_v128_or(o0, wasm_v128_load(acc512 + off_b));
            }
            if (wasm_v128_any_true(o0)) return false;
        }
    }
    return true;
}

void wasm_panel_matvec_64(uint8_t* dst_transposed, const uint8_t* src_transposed,
                          const uint64_t* gfni_blocks, uint32_t out_blocks,
                          uint32_t in_blocks) noexcept {
    wasm_panel_matvec_impl(dst_transposed, src_transposed, gfni_blocks, out_blocks, in_blocks, false);
}

void wasm_panel_matvec_xor_64(uint8_t* dst_transposed, const uint8_t* src_transposed,
                              const uint64_t* gfni_blocks, uint32_t out_blocks,
                              uint32_t in_blocks) noexcept {
    wasm_panel_matvec_impl(dst_transposed, src_transposed, gfni_blocks, out_blocks, in_blocks, true);
}

// ============================================================================
// 3. GF(2^64) Arithmetic (0x1B) — Zero-Deinterleave 16-Swizzle ByteMap
// ============================================================================

WH3_WASM_ALWAYS_INLINE v128_t wasm_gf64_xt_128(v128_t x, v128_t v1b) noexcept {
    const v128_t mask = wasm_i64x2_shr(x, 63);
    const v128_t shl  = wasm_i64x2_shl(x, 1);
    return wasm_v128_xor(shl, wasm_v128_and(mask, v1b));
}

WH3_WASM_ALWAYS_INLINE Strip64 wasm_gf64_xt_strip(Strip64 x) noexcept {
    const v128_t v1b = wasm_i64x2_const_splat(0x1B);
    return {
        wasm_gf64_xt_128(x.v0, v1b),
        wasm_gf64_xt_128(x.v1, v1b),
        wasm_gf64_xt_128(x.v2, v1b),
        wasm_gf64_xt_128(x.v3, v1b)
    };
}

struct WasmNibbles {
    v128_t lo;
    v128_t hi;
};

WH3_WASM_ALWAYS_INLINE WasmNibbles wasm_split_nibbles(v128_t x) noexcept {
    const v128_t m0F = wasm_i8x16_const_splat(0x0F);
    return {
        wasm_v128_and(x, m0F),
        wasm_v128_and(wasm_u16x8_shr(x, 4), m0F)
    };
}

// Precomputed 256B nibble-swizzle linear map for constant `c` in GF(2^64) mod (x^64 + x^4 + x^3 + x + 1).
// `map[i]` maps every input byte `X_k` (at lane byte k) to byte `i` of `(X_k * c) mod P(x)`.
// Shifting `map[i](X)` by `8*i` bits in `u64x2` lanes accumulates the exact 120-bit product
// with zero byte deinterleaving/interleaving and 4-op 0x1B reduction.
struct WasmGf64Mul {
    WasmLut32 map[8];

    WasmGf64Mul() noexcept = default;

    explicit WasmGf64Mul(uint64_t c) noexcept {
        init(c);
    }

    inline void init(uint64_t c) noexcept {
        uint64_t p[8];
        for (unsigned k = 0u; k < 8u; ++k) {
            p[k] = c;
            c = (c << 1u) ^ ((0ULL - (c >> 63u)) & 0x1BULL);
        }
        for (unsigned i = 0u; i < 8u; ++i) {
            const unsigned s = 8u * i;
            map[i] = WasmLut32{
                wasm_build_nibble_lut16(static_cast<uint8_t>(p[0] >> s),
                                        static_cast<uint8_t>(p[1] >> s),
                                        static_cast<uint8_t>(p[2] >> s),
                                        static_cast<uint8_t>(p[3] >> s)),
                wasm_build_nibble_lut16(static_cast<uint8_t>(p[4] >> s),
                                        static_cast<uint8_t>(p[5] >> s),
                                        static_cast<uint8_t>(p[6] >> s),
                                        static_cast<uint8_t>(p[7] >> s))
            };
        }
    }

    WH3_WASM_ALWAYS_INLINE v128_t mul1(WasmNibbles x) const noexcept {
        v128_t lo = wasm_v128_xor(wh3_wasm_swizzle(map[0].lo, x.lo), wh3_wasm_swizzle(map[0].hi, x.hi));
        v128_t hi = wasm_i64x2_const_splat(0);
#pragma clang loop unroll(full)
        for (unsigned i = 1u; i < 8u; ++i) {
            const v128_t v = wasm_v128_xor(wh3_wasm_swizzle(map[i].lo, x.lo), wh3_wasm_swizzle(map[i].hi, x.hi));
            lo = wasm_v128_xor(lo, wasm_i64x2_shl(v, 8u * i));
            hi = wasm_v128_xor(hi, wasm_u64x2_shr(v, 64u - 8u * i));
        }
        const v128_t t = wasm_v128_xor(hi, wasm_i64x2_shl(hi, 1));
        return wasm_v128_xor(lo, wasm_v128_xor(t, wasm_i64x2_shl(t, 3)));
    }

    WH3_WASM_ALWAYS_INLINE Strip64 mul_strip(WasmNibbles n0, WasmNibbles n1,
                                             WasmNibbles n2, WasmNibbles n3) const noexcept {
        const v128_t m0lo = map[0].lo, m0hi = map[0].hi;
        v128_t lo0 = wasm_v128_xor(wh3_wasm_swizzle(m0lo, n0.lo), wh3_wasm_swizzle(m0hi, n0.hi));
        v128_t lo1 = wasm_v128_xor(wh3_wasm_swizzle(m0lo, n1.lo), wh3_wasm_swizzle(m0hi, n1.hi));
        v128_t lo2 = wasm_v128_xor(wh3_wasm_swizzle(m0lo, n2.lo), wh3_wasm_swizzle(m0hi, n2.hi));
        v128_t lo3 = wasm_v128_xor(wh3_wasm_swizzle(m0lo, n3.lo), wh3_wasm_swizzle(m0hi, n3.hi));
        const v128_t z = wasm_i64x2_const_splat(0);
        v128_t hi0 = z, hi1 = z, hi2 = z, hi3 = z;
#pragma clang loop unroll(full)
        for (unsigned i = 1u; i < 8u; ++i) {
            const v128_t mlo = map[i].lo, mhi = map[i].hi;
            const v128_t v0 = wasm_v128_xor(wh3_wasm_swizzle(mlo, n0.lo), wh3_wasm_swizzle(mhi, n0.hi));
            const v128_t v1 = wasm_v128_xor(wh3_wasm_swizzle(mlo, n1.lo), wh3_wasm_swizzle(mhi, n1.hi));
            const v128_t v2 = wasm_v128_xor(wh3_wasm_swizzle(mlo, n2.lo), wh3_wasm_swizzle(mhi, n2.hi));
            const v128_t v3 = wasm_v128_xor(wh3_wasm_swizzle(mlo, n3.lo), wh3_wasm_swizzle(mhi, n3.hi));
            lo0 = wasm_v128_xor(lo0, wasm_i64x2_shl(v0, 8u * i));
            hi0 = wasm_v128_xor(hi0, wasm_u64x2_shr(v0, 64u - 8u * i));
            lo1 = wasm_v128_xor(lo1, wasm_i64x2_shl(v1, 8u * i));
            hi1 = wasm_v128_xor(hi1, wasm_u64x2_shr(v1, 64u - 8u * i));
            lo2 = wasm_v128_xor(lo2, wasm_i64x2_shl(v2, 8u * i));
            hi2 = wasm_v128_xor(hi2, wasm_u64x2_shr(v2, 64u - 8u * i));
            lo3 = wasm_v128_xor(lo3, wasm_i64x2_shl(v3, 8u * i));
            hi3 = wasm_v128_xor(hi3, wasm_u64x2_shr(v3, 64u - 8u * i));
        }
        auto fold = [](v128_t lo, v128_t hi) noexcept {
            const v128_t t = wasm_v128_xor(hi, wasm_i64x2_shl(hi, 1));
            return wasm_v128_xor(lo, wasm_v128_xor(t, wasm_i64x2_shl(t, 3)));
        };
        return {fold(lo0, hi0), fold(lo1, hi1), fold(lo2, hi2), fold(lo3, hi3)};
    }
};

WH3_WASM_NOINLINE void wasm_gf64_mul_64(uint8_t* dst64, const uint8_t* src64, uint64_t b) noexcept {
    if (b == 0ULL) {
        strip64_storeu(dst64, strip64_zero());
        return;
    }
    const Strip64 a = strip64_loadu(src64);
    if (b == 1ULL) {
        strip64_storeu(dst64, a);
        return;
    }
    const WasmGf64Mul m(b);
    strip64_storeu(dst64, m.mul_strip(
        wasm_split_nibbles(a.v0), wasm_split_nibbles(a.v1),
        wasm_split_nibbles(a.v2), wasm_split_nibbles(a.v3)));
}

void wasm_gf64_xt_64(uint8_t* dst64, const uint8_t* src64) noexcept {
    strip64_storeu(dst64, wasm_gf64_xt_strip(strip64_loadu(src64)));
}

void wasm_gf64_xt_xor_64(uint8_t* dst64, const uint8_t* src64) noexcept {
    strip64_storeu(dst64, strip64_xor(wasm_gf64_xt_strip(strip64_loadu(dst64)), strip64_loadu(src64)));
}

void wasm_gf64_xor_xt_64(uint8_t* dst64, const uint8_t* src64) noexcept {
    strip64_storeu(dst64, strip64_xor(strip64_loadu(dst64), wasm_gf64_xt_strip(strip64_loadu(src64))));
}

// ============================================================================
// 4. 2-Wide `i64x2` SipHash-2-4 & Retry-0 Support Samplers
// ============================================================================

template <int R>
WH3_WASM_ALWAYS_INLINE v128_t wasm_rotl64_2(v128_t v) noexcept {
    return wasm_v128_or(wasm_i64x2_shl(v, R), wasm_u64x2_shr(v, 64 - R));
}

WH3_WASM_ALWAYS_INLINE v128_t wasm_rotl16_2(v128_t v) noexcept {
    return wasm_i16x8_shuffle(v, v, 3, 0, 1, 2, 7, 4, 5, 6);
}

WH3_WASM_ALWAYS_INLINE v128_t wasm_rotl32_2(v128_t v) noexcept {
    return wasm_i32x4_shuffle(v, v, 1, 0, 3, 2);
}

WH3_WASM_ALWAYS_INLINE void wasm_sipround(v128_t& v0, v128_t& v1, v128_t& v2, v128_t& v3) noexcept {
    v0 = wasm_i64x2_add(v0, v1);
    v1 = wasm_rotl64_2<13>(v1);
    v1 = wasm_v128_xor(v1, v0);
    v0 = wasm_rotl32_2(v0);
    v2 = wasm_i64x2_add(v2, v3);
    v3 = wasm_rotl16_2(v3);
    v3 = wasm_v128_xor(v3, v2);
    v0 = wasm_i64x2_add(v0, v3);
    v3 = wasm_rotl64_2<21>(v3);
    v3 = wasm_v128_xor(v3, v0);
    v2 = wasm_i64x2_add(v2, v1);
    v1 = wasm_rotl64_2<17>(v1);
    v1 = wasm_v128_xor(v1, v2);
    v2 = wasm_rotl32_2(v2);
}

WH3_WASM_ALWAYS_INLINE v128_t wasm_siphash_2(v128_t iv0, v128_t iv1, v128_t iv2, v128_t iv3,
                                             v128_t vb, v128_t vff, v128_t m) noexcept {
    v128_t v0 = iv0, v1 = iv1, v2 = iv2, v3 = wasm_v128_xor(iv3, m);
    wasm_sipround(v0, v1, v2, v3);
    wasm_sipround(v0, v1, v2, v3);
    v0 = wasm_v128_xor(v0, m);
    v3 = wasm_v128_xor(v3, vb);
    wasm_sipround(v0, v1, v2, v3);
    wasm_sipround(v0, v1, v2, v3);
    v0 = wasm_v128_xor(v0, vb);
    v2 = wasm_v128_xor(v2, vff);
    wasm_sipround(v0, v1, v2, v3);
    wasm_sipround(v0, v1, v2, v3);
    wasm_sipround(v0, v1, v2, v3);
    wasm_sipround(v0, v1, v2, v3);
    return wasm_v128_xor(wasm_v128_xor(v0, v1), wasm_v128_xor(v2, v3));
}

void wasm_siphash24_batch(uint64_t k0, uint64_t k1, const uint64_t* msgs,
                          uint64_t* out, size_t count) noexcept {
    const v128_t iv0 = wasm_i64x2_splat(static_cast<int64_t>(k0 ^ 0x736f6d6570736575ULL));
    const v128_t iv1 = wasm_i64x2_splat(static_cast<int64_t>(k1 ^ 0x646f72616e646f6dULL));
    const v128_t iv2 = wasm_i64x2_splat(static_cast<int64_t>(k0 ^ 0x6c7967656e657261ULL));
    const v128_t iv3 = wasm_i64x2_splat(static_cast<int64_t>(k1 ^ 0x7465646279746573ULL));
    const v128_t vb  = wasm_i64x2_const_splat(static_cast<int64_t>(uint64_t{8u} << 56u));
    const v128_t vff = wasm_i64x2_const_splat(0xFF);

    size_t i = 0u;
    for (; i + 2u <= count; i += 2u) {
        const v128_t m = wasm_v128_load(msgs + i);
        wasm_v128_store(out + i, wasm_siphash_2(iv0, iv1, iv2, iv3, vb, vff, m));
    }
    if (i < count) {
        const v128_t m = wasm_i64x2_make(static_cast<int64_t>(msgs[i]), 0);
        const v128_t r = wasm_siphash_2(iv0, iv1, iv2, iv3, vb, vff, m);
        out[i] = static_cast<uint64_t>(wasm_i64x2_extract_lane(r, 0));
    }
}

void wasm_siphash24_counter_batch(uint64_t k0, uint64_t k1, uint64_t ctr_start,
                                  uint64_t* out, size_t count) noexcept {
    const v128_t iv0  = wasm_i64x2_splat(static_cast<int64_t>(k0 ^ 0x736f6d6570736575ULL));
    const v128_t iv1  = wasm_i64x2_splat(static_cast<int64_t>(k1 ^ 0x646f72616e646f6dULL));
    const v128_t iv2  = wasm_i64x2_splat(static_cast<int64_t>(k0 ^ 0x6c7967656e657261ULL));
    const v128_t iv3  = wasm_i64x2_splat(static_cast<int64_t>(k1 ^ 0x7465646279746573ULL));
    const v128_t vb   = wasm_i64x2_const_splat(static_cast<int64_t>(uint64_t{8u} << 56u));
    const v128_t vff  = wasm_i64x2_const_splat(0xFF);
    const v128_t vinc = wasm_i64x2_const_splat(2);
    v128_t vm = wasm_i64x2_make(static_cast<int64_t>(ctr_start), static_cast<int64_t>(ctr_start + 1u));

    size_t i = 0u;
    for (; i + 2u <= count; i += 2u) {
        wasm_v128_store(out + i, wasm_siphash_2(iv0, iv1, iv2, iv3, vb, vff, vm));
        vm = wasm_i64x2_add(vm, vinc);
    }
    if (i < count) {
        const v128_t r = wasm_siphash_2(iv0, iv1, iv2, iv3, vb, vff, vm);
        out[i] = static_cast<uint64_t>(wasm_i64x2_extract_lane(r, 0));
    }
}

template <typename ColIdx>
void wasm_sample_pc_support_retry0_impl(uint64_t sup_k0, uint64_t sup_k1,
                                        const Wh3SupportRule* rule,
                                        const uint32_t* pkt_ids,
                                        uint32_t id_base,
                                        size_t count,
                                        ColIdx* out_supp,
                                        uint32_t* out_reject_indices,
                                        size_t* out_reject_count) noexcept {
    if (rule == nullptr ||
        rule->draw_w == 0u || rule->draw_w > 24u ||
        rule->max_supp_deg == 0u || rule->max_supp_deg > 6u ||
        5u + rule->max_supp_deg * rule->draw_w > 128u ||
        rule->d0_a > rule->a || rule->d0_p > rule->p || rule->d0_a + rule->d0_p > rule->max_supp_deg ||
        rule->d1_a > rule->a || rule->d1_p > rule->p || rule->d1_a + rule->d1_p > rule->max_supp_deg ||
        rule->d2_a > rule->a || rule->d2_a > rule->max_supp_deg) {
        WH3_WASM_SCALAR_TAIL
        for (size_t i = 0u; i < count; ++i) out_reject_indices[i] = static_cast<uint32_t>(i);
        *out_reject_count = count;
        return;
    }
    const uint32_t a = rule->a;
    const uint32_t p = rule->p;
    const uint32_t draw_w = rule->draw_w;
    const uint32_t max_supp_deg = rule->max_supp_deg;
    const uint64_t w_pow = uint64_t{1u} << draw_w;
    const uint64_t w_mask = w_pow - 1u;

    uint64_t th_a[6];
    uint64_t th_p[6];
    WH3_WASM_SCALAR_TAIL
    for (uint32_t t = 0u; t < 6u; ++t) th_a[t] = (a > t) ? (w_pow % static_cast<uint64_t>(a - t)) : 0u;
    WH3_WASM_SCALAR_TAIL
    for (uint32_t t = 0u; t < 6u; ++t) th_p[t] = (p > t) ? (w_pow % static_cast<uint64_t>(p - t)) : 0u;

    const v128_t iv0 = wasm_i64x2_splat(static_cast<int64_t>(sup_k0 ^ 0x736f6d6570736575ULL));
    const v128_t iv1 = wasm_i64x2_splat(static_cast<int64_t>(sup_k1 ^ 0x646f72616e646f6dULL));
    const v128_t iv2 = wasm_i64x2_splat(static_cast<int64_t>(sup_k0 ^ 0x6c7967656e657261ULL));
    const v128_t iv3 = wasm_i64x2_splat(static_cast<int64_t>(sup_k1 ^ 0x7465646279746573ULL));
    const v128_t vb  = wasm_i64x2_const_splat(static_cast<int64_t>(uint64_t{8u} << 56u));
    const v128_t vff = wasm_i64x2_const_splat(0xFF);
    const v128_t vhi_bit = wasm_i64x2_const_splat(static_cast<int64_t>(uint64_t{1u} << 32u));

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
        const v128_t mids = wasm_i64x2_make(static_cast<int64_t>(m0), static_cast<int64_t>(m1));
        const v128_t vlo  = wasm_siphash_2(iv0, iv1, iv2, iv3, vb, vff, mids);
        const v128_t vhi  = wasm_siphash_2(iv0, iv1, iv2, iv3, vb, vff, wasm_v128_or(mids, vhi_bit));
        const uint64_t lo0 = static_cast<uint64_t>(wasm_i64x2_extract_lane(vlo, 0));
        const uint64_t lo1 = static_cast<uint64_t>(wasm_i64x2_extract_lane(vlo, 1));
        const uint64_t hi0 = static_cast<uint64_t>(wasm_i64x2_extract_lane(vhi, 0));
        const uint64_t hi1 = static_cast<uint64_t>(wasm_i64x2_extract_lane(vhi, 1));

        WH3_WASM_SCALAR_TAIL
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
                WH3_WASM_SCALAR_TAIL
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
                    WH3_WASM_SCALAR_TAIL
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

void wasm_sample_pc_support_retry0_u16(uint64_t sup_k0, uint64_t sup_k1, const Wh3SupportRule* rule,
                                       const uint32_t* pkt_ids, uint32_t id_base, size_t count,
                                       uint16_t* out_supp, uint32_t* out_reject_indices,
                                       size_t* out_reject_count) noexcept {
    wasm_sample_pc_support_retry0_impl<uint16_t>(
        sup_k0, sup_k1, rule, pkt_ids, id_base, count, out_supp, out_reject_indices, out_reject_count);
}

void wasm_sample_pc_support_retry0_u32(uint64_t sup_k0, uint64_t sup_k1, const Wh3SupportRule* rule,
                                       const uint32_t* pkt_ids, uint32_t id_base, size_t count,
                                       uint32_t* out_supp, uint32_t* out_reject_indices,
                                       size_t* out_reject_count) noexcept {
    wasm_sample_pc_support_retry0_impl<uint32_t>(
        sup_k0, sup_k1, rule, pkt_ids, id_base, count, out_supp, out_reject_indices, out_reject_count);
}

// ============================================================================
// 5. Symbolic F/H Slab, M4RI RREF, 96-Bit Tag Prop & Matrix-Pencil Execution
// ============================================================================

template <typename ColIdx>
inline void wasm_get_plan_row(const Wh3SparseStripPlanT<ColIdx>& plan, uint32_t row,
                              const ColIdx** out_cols, uint32_t* out_len) noexcept {
    if (row < plan.pkt_count) {
        const ColIdx* cs = plan.rx_supp + static_cast<size_t>(row) * plan.max_supp_deg;
        *out_cols = cs;
        *out_len  = (plan.max_supp_deg == 6u && cs[5] == col_sentinel<ColIdx>()) ? 5u : plan.max_supp_deg;
    } else {
        const uint32_t pr = row - plan.pkt_count;
        const uint32_t beg = plan.pre_offsets[pr];
        *out_cols = plan.pre_cols + beg;
        *out_len  = plan.pre_offsets[pr + 1u] - beg;
    }
}

inline void wasm_xor_u64_words(uint64_t* dst, const uint64_t* src, uint32_t words) noexcept {
    uint32_t i = 0u;
    for (; i + 8u <= words; i += 8u) {
        uint8_t* dp = reinterpret_cast<uint8_t*>(dst + i);
        const uint8_t* sp = reinterpret_cast<const uint8_t*>(src + i);
        strip64_storeu(dp, strip64_xor(strip64_loadu(dp), strip64_loadu(sp)));
    }
    for (; i + 2u <= words; i += 2u) {
        wasm_v128_store(dst + i, wasm_v128_xor(wasm_v128_load(dst + i), wasm_v128_load(src + i)));
    }
    if (i < words) {
        dst[i] ^= src[i];
    }
}

inline void wasm_xor_copy_u64_words(uint64_t* dst, const uint64_t* a, const uint64_t* b, uint32_t words) noexcept {
    uint32_t i = 0u;
    for (; i + 8u <= words; i += 8u) {
        uint8_t* dp = reinterpret_cast<uint8_t*>(dst + i);
        const uint8_t* ap = reinterpret_cast<const uint8_t*>(a + i);
        const uint8_t* bp = reinterpret_cast<const uint8_t*>(b + i);
        strip64_storeu(dp, strip64_xor(strip64_loadu(ap), strip64_loadu(bp)));
    }
    for (; i + 2u <= words; i += 2u) {
        wasm_v128_store(dst + i, wasm_v128_xor(wasm_v128_load(a + i), wasm_v128_load(b + i)));
    }
    if (i < words) {
        dst[i] = a[i] ^ b[i];
    }
}

struct WasmSlab1 {
    static constexpr uint32_t kWords = 1u;
    using Vec = uint64_t;
    static inline Vec zero() noexcept { return 0u; }
    static inline Vec load(const uint64_t* p) noexcept { return *p; }
    static inline Vec xr(Vec a, Vec b) noexcept { return a ^ b; }
    static inline void store(uint64_t* p, Vec v) noexcept { *p = v; }
};

struct WasmSlab2 {
    static constexpr uint32_t kWords = 2u;
    using Vec = v128_t;
    static inline Vec zero() noexcept { return wasm_i64x2_const_splat(0); }
    static inline Vec load(const uint64_t* p) noexcept { return wasm_v128_load(p); }
    static inline Vec xr(Vec a, Vec b) noexcept { return wasm_v128_xor(a, b); }
    static inline void store(uint64_t* p, Vec v) noexcept { wasm_v128_store(p, v); }
};

struct WasmSlab4 {
    static constexpr uint32_t kWords = 4u;
    struct Vec { v128_t v0, v1; };
    static inline Vec zero() noexcept {
        const v128_t z = wasm_i64x2_const_splat(0);
        return Vec{z, z};
    }
    static inline Vec load(const uint64_t* p) noexcept {
        return Vec{wasm_v128_load(p), wasm_v128_load(p + 2u)};
    }
    static inline Vec xr(Vec a, Vec b) noexcept {
        return Vec{wasm_v128_xor(a.v0, b.v0), wasm_v128_xor(a.v1, b.v1)};
    }
    static inline void store(uint64_t* p, Vec v) noexcept {
        wasm_v128_store(p, v.v0);
        wasm_v128_store(p + 2u, v.v1);
    }
};

struct WasmSlab8 {
    static constexpr uint32_t kWords = 8u;
    using Vec = Strip64;
    static inline Vec zero() noexcept { return strip64_zero(); }
    static inline Vec load(const uint64_t* p) noexcept {
        return strip64_loadu(reinterpret_cast<const uint8_t*>(p));
    }
    static inline Vec xr(Vec a, Vec b) noexcept { return strip64_xor(a, b); }
    static inline void store(uint64_t* p, Vec v) noexcept {
        strip64_storeu(reinterpret_cast<uint8_t*>(p), v);
    }
};

template <typename ColIdx, typename SlabOps, uint32_t MaxDeg>
WH3_WASM_NOINLINE void wasm_symbolic_f_and_h_fast(const Wh3SparseStripPlanT<ColIdx>* plan,
                                                  uint64_t* F_slab, uint64_t* H_aug,
                                                  uint32_t w0, uint32_t u_words, uint32_t row_words) noexcept {
    constexpr uint32_t SW = SlabOps::kWords;
    using Vec = typename SlabOps::Vec;
    const uint32_t p0 = plan->p0;
    const uint32_t q  = plan->q;
    const uint32_t pkt_count = plan->pkt_count;
    const ColIdx* C = plan->C;
    const ColIdx* O = plan->O;
    const ColIdx* rx = plan->rx_supp;
    const uint32_t* pre_off = plan->pre_offsets;
    const ColIdx* pre_cols = plan->pre_cols;
    auto ld = [&](size_t col) noexcept -> Vec {
        return SlabOps::load(F_slab + col * SW);
    };

    for (uint32_t step = 0u; step < p0; ++step) {
        uint64_t* dst = F_slab + static_cast<size_t>(C[step]) * SW;
        const uint32_t row = static_cast<uint32_t>(O[step]);
        Vec acc;
        if (row < pkt_count) {
            const ColIdx* cs = rx + static_cast<size_t>(row) * MaxDeg;
            acc = SlabOps::xr(SlabOps::xr(ld(cs[0]), ld(cs[1])),
                              SlabOps::xr(ld(cs[2]), ld(cs[3])));
            if constexpr (MaxDeg == 6u) {
                if (cs[5] != col_sentinel<ColIdx>()) {
                    acc = SlabOps::xr(acc, ld(cs[4]));
                }
            }
        } else {
            const uint32_t pr = row - pkt_count;
            const uint32_t beg = pre_off[pr], end = pre_off[pr + 1u];
            acc = SlabOps::zero();
            if (end > beg) {
                const uint32_t last = end - 1u;
                WH3_WASM_SCALAR_TAIL
                for (uint32_t idx = beg; idx < last; ++idx) {
                    acc = SlabOps::xr(acc, ld(pre_cols[idx]));
                }
            }
        }
        SlabOps::store(dst, acc);
    }

    for (uint32_t m_idx = 0u; m_idx < q; ++m_idx) {
        uint64_t* hrow = H_aug + static_cast<size_t>(m_idx) * row_words;
        uint64_t* hdst = hrow + w0;
        const uint32_t row = static_cast<uint32_t>(O[p0 + m_idx]);
        Vec acc;
        if (row < pkt_count) {
            const ColIdx* cs = rx + static_cast<size_t>(row) * MaxDeg;
            acc = SlabOps::xr(SlabOps::xr(ld(cs[0]), ld(cs[1])),
                              SlabOps::xr(ld(cs[2]), SlabOps::xr(ld(cs[3]), ld(cs[4]))));
            if constexpr (MaxDeg == 6u) {
                if (cs[5] != col_sentinel<ColIdx>()) {
                    acc = SlabOps::xr(acc, ld(cs[5]));
                }
            }
        } else {
            const uint32_t pr = row - pkt_count;
            const uint32_t beg = pre_off[pr], end = pre_off[pr + 1u];
            acc = SlabOps::zero();
            WH3_WASM_SCALAR_TAIL
            for (uint32_t idx = beg; idx < end; ++idx) {
                acc = SlabOps::xr(acc, ld(pre_cols[idx]));
            }
        }
        SlabOps::store(hdst, acc);
        if (w0 == 0u && row_words > u_words) {
            WH3_WASM_SCALAR_TAIL
            for (uint32_t w = u_words; w < row_words; ++w) hrow[w] = 0u;
            const uint32_t diag_w = u_words + (m_idx >> 6u);
            if (diag_w < row_words) hrow[diag_w] = uint64_t{1u} << (m_idx & 63u);
        }
    }
}

template <typename ColIdx>
WH3_WASM_NOINLINE void wasm_symbolic_f_and_h_general(const Wh3SparseStripPlanT<ColIdx>* plan,
                                                     uint64_t* F_slab, uint64_t* H_aug,
                                                     uint32_t w0, uint32_t sw,
                                                     uint32_t u_words, uint32_t row_words) noexcept {
    const uint32_t p0 = plan->p0, q = plan->q;
    for (uint32_t step = 0u; step < p0; ++step) {
        const uint32_t piv_col = static_cast<uint32_t>(plan->C[step]);
        const uint32_t row     = static_cast<uint32_t>(plan->O[step]);
        const ColIdx* rcols = nullptr;
        uint32_t rlen = 0u;
        wasm_get_plan_row(*plan, row, &rcols, &rlen);
        uint64_t* dst = F_slab + static_cast<size_t>(piv_col) * sw;
        const uint32_t non_piv = (rlen > 0u) ? (rlen - 1u) : 0u;
        if (non_piv == 0u) {
            WH3_WASM_SCALAR_TAIL
            for (uint32_t w = 0u; w < sw; ++w) dst[w] = 0u;
        } else {
            const uint64_t* src0 = F_slab + static_cast<size_t>(rcols[0]) * sw;
            WH3_WASM_SCALAR_TAIL
            for (uint32_t w = 0u; w < sw; ++w) dst[w] = src0[w];
            for (uint32_t t = 1u; t < non_piv; ++t) {
                wasm_xor_u64_words(dst, F_slab + static_cast<size_t>(rcols[t]) * sw, sw);
            }
        }
    }
    for (uint32_t m_idx = 0u; m_idx < q; ++m_idx) {
        const uint32_t row = static_cast<uint32_t>(plan->O[p0 + m_idx]);
        const ColIdx* rcols = nullptr;
        uint32_t rlen = 0u;
        wasm_get_plan_row(*plan, row, &rcols, &rlen);
        uint64_t* hrow = H_aug + static_cast<size_t>(m_idx) * row_words;
        uint64_t* hdst = hrow + w0;
        if (rlen == 0u) {
            WH3_WASM_SCALAR_TAIL
            for (uint32_t w = 0u; w < sw; ++w) hdst[w] = 0u;
        } else {
            const uint64_t* src0 = F_slab + static_cast<size_t>(rcols[0]) * sw;
            WH3_WASM_SCALAR_TAIL
            for (uint32_t w = 0u; w < sw; ++w) hdst[w] = src0[w];
            for (uint32_t t = 1u; t < rlen; ++t) {
                wasm_xor_u64_words(hdst, F_slab + static_cast<size_t>(rcols[t]) * sw, sw);
            }
        }
        if (w0 == 0u && row_words > u_words) {
            WH3_WASM_SCALAR_TAIL
            for (uint32_t w = u_words; w < row_words; ++w) hrow[w] = 0u;
            const uint32_t diag_w = u_words + (m_idx >> 6u);
            if (diag_w < row_words) hrow[diag_w] = uint64_t{1u} << (m_idx & 63u);
        }
    }
}

template <typename ColIdx>
void wasm_symbolic_f_and_h_impl(const Wh3SparseStripPlanT<ColIdx>* plan,
                                uint64_t* F_slab, uint64_t* H_aug,
                                uint32_t w0, uint32_t sw,
                                uint32_t u_words, uint32_t row_words) noexcept {
    if (plan->max_supp_deg == 5u || plan->max_supp_deg == 6u) {
        if (plan->max_supp_deg == 5u) {
            if (sw == 8u) { wasm_symbolic_f_and_h_fast<ColIdx, WasmSlab8, 5u>(plan, F_slab, H_aug, w0, u_words, row_words); return; }
            if (sw == 4u) { wasm_symbolic_f_and_h_fast<ColIdx, WasmSlab4, 5u>(plan, F_slab, H_aug, w0, u_words, row_words); return; }
            if (sw == 2u) { wasm_symbolic_f_and_h_fast<ColIdx, WasmSlab2, 5u>(plan, F_slab, H_aug, w0, u_words, row_words); return; }
            if (sw == 1u) { wasm_symbolic_f_and_h_fast<ColIdx, WasmSlab1, 5u>(plan, F_slab, H_aug, w0, u_words, row_words); return; }
        } else {
            if (sw == 8u) { wasm_symbolic_f_and_h_fast<ColIdx, WasmSlab8, 6u>(plan, F_slab, H_aug, w0, u_words, row_words); return; }
            if (sw == 4u) { wasm_symbolic_f_and_h_fast<ColIdx, WasmSlab4, 6u>(plan, F_slab, H_aug, w0, u_words, row_words); return; }
            if (sw == 2u) { wasm_symbolic_f_and_h_fast<ColIdx, WasmSlab2, 6u>(plan, F_slab, H_aug, w0, u_words, row_words); return; }
            if (sw == 1u) { wasm_symbolic_f_and_h_fast<ColIdx, WasmSlab1, 6u>(plan, F_slab, H_aug, w0, u_words, row_words); return; }
        }
    }
    wasm_symbolic_f_and_h_general<ColIdx>(plan, F_slab, H_aug, w0, sw, u_words, row_words);
}

void wasm_symbolic_f_and_h_u16(const Wh3SparseStripPlanU16* plan, uint64_t* F_slab, uint64_t* H_aug,
                               uint32_t w0, uint32_t sw, uint32_t u_words, uint32_t row_words) noexcept {
    wasm_symbolic_f_and_h_impl<uint16_t>(plan, F_slab, H_aug, w0, sw, u_words, row_words);
}

void wasm_symbolic_f_and_h_u32(const Wh3SparseStripPlanU32* plan, uint64_t* F_slab, uint64_t* H_aug,
                               uint32_t w0, uint32_t sw, uint32_t u_words, uint32_t row_words) noexcept {
    wasm_symbolic_f_and_h_impl<uint32_t>(plan, F_slab, H_aug, w0, sw, u_words, row_words);
}

uint32_t wasm_m4ri_rref(uint64_t* H_aug, uint64_t* m4ri_tbl, uint32_t tbl_max_entries,
                        uint8_t* is_piv, uint16_t* piv_cols, uint32_t q, uint32_t u,
                        uint32_t row_words) noexcept {
    if (is_piv != nullptr && u > 0u) std::memset(is_piv, 0, u);
    if (q == 0u || u == 0u || tbl_max_entries < 2u || m4ri_tbl == nullptr) return 0u;
    uint32_t max_k = 1u;
    if (tbl_max_entries >= 256u && q >= 512u) max_k = 8u;
    else if (tbl_max_entries >= 128u && q >= 192u) max_k = 7u;
    else if (tbl_max_entries >= 64u && q >= 48u) max_k = 6u;
    else if (tbl_max_entries >= 32u && q >= 32u) max_k = 5u;
    else if (tbl_max_entries >= 16u) max_k = 4u;
    else if (tbl_max_entries >= 8u)  max_k = 3u;
    else if (tbl_max_entries >= 4u)  max_k = 2u;

    uint32_t rank_r = 0u, col = 0u;

    while (col < u && rank_r < q) {
        uint32_t blk_cols[8];
        uint32_t blk_cnt = 0u;
        const uint32_t blk_row_start = rank_r;
        const uint32_t w_start = col >> 6u;

        while (col < u && rank_r < q && blk_cnt < max_k) {
            const uint32_t cw = col >> 6u;
            const uint32_t cs = col & 63u;
            const uint64_t cb = uint64_t{1u} << cs;
            uint32_t piv_col_bits = 0u;
            WH3_WASM_SCALAR_TAIL
            for (uint32_t p = 0u; p < blk_cnt; ++p) {
                if ((H_aug[static_cast<size_t>(blk_row_start + p) * row_words + cw] & cb) != 0u) {
                    piv_col_bits |= (uint32_t{1u} << p);
                }
            }
            uint32_t piv = q;
            if (piv_col_bits == 0u) {
                WH3_WASM_SCALAR_TAIL
                for (uint32_t r = rank_r; r < q; ++r) {
                    if ((H_aug[static_cast<size_t>(r) * row_words + cw] & cb) != 0u) { piv = r; break; }
                }
            } else {
                uint64_t same_word_mask = cb;
                uint32_t other_piv_bits = 0u;
                uint32_t pm = piv_col_bits;
                while (pm != 0u) {
                    const uint32_t p = ctz64_fast(pm);
                    pm &= (pm - 1u);
                    const uint32_t pc = blk_cols[p];
                    if ((pc >> 6u) == cw) {
                        same_word_mask |= (uint64_t{1u} << (pc & 63u));
                    } else {
                        other_piv_bits |= (uint32_t{1u} << p);
                    }
                }
                if (other_piv_bits == 0u) {
                    WH3_WASM_SCALAR_TAIL
                    for (uint32_t r = rank_r; r < q; ++r) {
                        const uint64_t wv = H_aug[static_cast<size_t>(r) * row_words + cw] & same_word_mask;
                        if (parity64_fast(wv) != 0u) { piv = r; break; }
                    }
                } else {
                    WH3_WASM_SCALAR_TAIL
                    for (uint32_t r = rank_r; r < q; ++r) {
                        const uint64_t* rr = H_aug + static_cast<size_t>(r) * row_words;
                        uint32_t bit_val = parity64_fast(rr[cw] & same_word_mask);
                        uint32_t om = other_piv_bits;
                        while (om != 0u) {
                            const uint32_t p = ctz64_fast(om);
                            om &= (om - 1u);
                            const uint32_t pc = blk_cols[p];
                            bit_val ^= static_cast<uint32_t>((rr[pc >> 6u] >> (pc & 63u)) & 1u);
                        }
                        if (bit_val != 0u) { piv = r; break; }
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
                WH3_WASM_SCALAR_TAIL
                for (uint32_t w = 0u; w < rem_w; ++w) { const uint64_t t = ra[w]; ra[w] = rb[w]; rb[w] = t; }
            }
            uint64_t* cur = H_aug + static_cast<size_t>(rank_r) * row_words;
            for (uint32_t p = 0u; p < blk_cnt; ++p) {
                const uint32_t pc = blk_cols[p];
                if ((cur[pc >> 6u] & (uint64_t{1u} << (pc & 63u))) != 0u) {
                    wasm_xor_u64_words(cur + w_start, H_aug + static_cast<size_t>(blk_row_start + p) * row_words + w_start, rem_w);
                }
            }
            for (uint32_t p = 0u; p < blk_cnt; ++p) {
                uint64_t* pr = H_aug + static_cast<size_t>(blk_row_start + p) * row_words;
                if ((pr[cw] & cb) != 0u) {
                    wasm_xor_u64_words(pr + w_start, cur + w_start, rem_w);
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
        const uint64_t kmask = tbl_sz - 1u;
        uint32_t cws[8], css[8];
        const uint32_t nb = blk_cnt;
        WH3_WASM_SCALAR_TAIL
        for (uint32_t b = 0u; b < nb; ++b) {
            cws[b] = blk_cols[b] >> 6u;
            css[b] = blk_cols[b] & 63u;
        }

        WH3_WASM_SCALAR_TAIL
        for (uint32_t w = 0u; w < rem_w; ++w) m4ri_tbl[w] = 0u;
        uint32_t prev_g = 0u;
        for (uint32_t idx = 1u; idx < tbl_sz; ++idx) {
            const uint32_t cur_g = idx ^ (idx >> 1u);
            const uint32_t bit = ctz64_fast(idx);
            wasm_xor_copy_u64_words(m4ri_tbl + static_cast<size_t>(cur_g) * rem_w,
                                    m4ri_tbl + static_cast<size_t>(prev_g) * rem_w,
                                    H_aug + static_cast<size_t>(blk_row_start + bit) * row_words + w_start,
                                    rem_w);
            prev_g = cur_g;
        }
        auto sweep_range = [&](uint32_t r_beg, uint32_t r_end) noexcept {
            if (contig) {
                for (uint32_t r = r_beg; r < r_end; ++r) {
                    uint64_t* rr = H_aug + static_cast<size_t>(r) * row_words;
                    const uint32_t nib = static_cast<uint32_t>((rr[cw0] >> cs0) & kmask);
                    if (nib != 0u) wasm_xor_u64_words(rr + w_start, m4ri_tbl + static_cast<size_t>(nib) * rem_w, rem_w);
                }
            } else {
                for (uint32_t r = r_beg; r < r_end; ++r) {
                    uint64_t* rr = H_aug + static_cast<size_t>(r) * row_words;
                    uint32_t nib = 0u;
                    WH3_WASM_SCALAR_TAIL
                    for (uint32_t b = 0u; b < nb; ++b) nib |= static_cast<uint32_t>((rr[cws[b]] >> css[b]) & 1u) << b;
                    if (nib != 0u) wasm_xor_u64_words(rr + w_start, m4ri_tbl + static_cast<size_t>(nib) * rem_w, rem_w);
                }
            }
        };
        sweep_range(0u, blk_row_start);
        sweep_range(blk_row_end, q);
    }
    return rank_r;
}

template <typename ColIdx>
void wasm_reverse_tag_prop_96_impl(const Wh3SparseStripPlanT<ColIdx>* plan,
                                   const Wh3Tag96* tag_R, Wh3Tag96* TT) noexcept {
    const uint32_t n = plan->n, m = plan->m, p0 = plan->p0, pkt_count = plan->pkt_count;
    const Wh3Tag96* r0_tbl = tag_R;
    const Wh3Tag96* r1_tbl = tag_R + m;
    const Wh3Tag96* r2_tbl = tag_R + static_cast<size_t>(2u * m);
    auto ld128 = [](const Wh3Tag96* p) noexcept -> v128_t { return wasm_v128_load(p); };
    auto st128 = [](Wh3Tag96* p, v128_t v) noexcept { wasm_v128_store(p, v); };
    auto xor128 = [&](uint32_t idx, v128_t v) noexcept {
        Wh3Tag96* p = TT + idx;
        st128(p, wasm_v128_xor(ld128(p), v));
    };

    const uint8_t* tc = plan->tag_coords_3;
    for (uint32_t c = 0u; c < n; ++c) {
        st128(TT + c, wasm_v128_xor(wasm_v128_xor(ld128(r0_tbl + tc[0]), ld128(r1_tbl + tc[1])), ld128(r2_tbl + tc[2])));
        tc += 3u;
    }

    for (uint32_t step = p0; step > 0u; --step) {
        const uint32_t k_idx = step - 1u;
        const v128_t tj = ld128(TT + plan->C[k_idx]);
        const uint32_t row = static_cast<uint32_t>(plan->O[k_idx]);
        if (row < pkt_count &&
            (plan->max_supp_deg == 5u || plan->max_supp_deg == 6u)) {
            const ColIdx* cs = plan->rx_supp + static_cast<size_t>(row) * plan->max_supp_deg;
            xor128(static_cast<uint32_t>(cs[0]), tj);
            xor128(static_cast<uint32_t>(cs[1]), tj);
            xor128(static_cast<uint32_t>(cs[2]), tj);
            xor128(static_cast<uint32_t>(cs[3]), tj);
            if (plan->max_supp_deg == 6u && cs[5] != col_sentinel<ColIdx>()) {
                xor128(static_cast<uint32_t>(cs[4]), tj);
            }
        } else {
            const ColIdx* rcols = nullptr;
            uint32_t rlen = 0u;
            wasm_get_plan_row(*plan, row, &rcols, &rlen);
            const uint32_t non_piv = (rlen > 0u) ? (rlen - 1u) : 0u;
            for (uint32_t t = 0u; t < non_piv; ++t) xor128(static_cast<uint32_t>(rcols[t]), tj);
        }
    }
}

void wasm_reverse_tag_prop_96_u16(const Wh3SparseStripPlanU16* plan, const Wh3Tag96* tag_R, Wh3Tag96* TT) noexcept {
    wasm_reverse_tag_prop_96_impl<uint16_t>(plan, tag_R, TT);
}

void wasm_reverse_tag_prop_96_u32(const Wh3SparseStripPlanU32* plan, const Wh3Tag96* tag_R, Wh3Tag96* TT) noexcept {
    wasm_reverse_tag_prop_96_impl<uint32_t>(plan, tag_R, TT);
}

WH3_WASM_NOINLINE bool wasm_execute_pencil_64(const Wh3PencilSchedule* sched,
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
    wasm_copy_strips_64(r_cur, rhs_h_x64, h);
    wasm_zero_strips_64(out_x_f_x64, f);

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
                acc = strip64_xor(wasm_gf64_xt_strip(acc),
                                  strip64_loadu(y_buf + static_cast<size_t>(start + j - 1u) * 64u));
            }
            uint8_t* const slot0 = y_buf + static_cast<size_t>(start) * 64u;
            strip64_storeu(slot0, acc);
            wasm_gf64_mul_64(slot0, slot0, ch.p_theta_inv);
            const Strip64 u_last = strip64_loadu(slot0);

            uint64_t earlier = dep_mask & ((uint64_t{1u} << start) - 1u);
            while (earlier != 0u) {
                const uint32_t i = ctz64_fast(earlier); earlier &= (earlier - 1u);
                uint8_t* dst = y_buf + static_cast<size_t>(i) * 64u;
                strip64_storeu(dst, strip64_xor(strip64_loadu(dst), u_last));
            }

            Strip64 u_cur = u_last;
            for (uint32_t j = len - 1u; j > 0u; --j) {
                uint8_t* slot_j = y_buf + static_cast<size_t>(start + j) * 64u;
                Strip64 next_u = strip64_xor(strip64_loadu(slot_j), wasm_gf64_xt_strip(u_cur));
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
            alpha = strip64_xor(alpha, wasm_gf64_xt_strip(bacc));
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
            acc = strip64_xor(acc, wasm_gf64_xt_strip(bacc));
        }
        err_or = strip64_or(err_or, acc);
    }
    return strip64_is_zero(err_or);
}

WH3_WASM_NOINLINE bool wasm_execute_pencil_64_panels_impl(const Wh3PencilSchedule* sched,
                                                          const Wh3PencilGfniPanels* panels,
                                                          const uint64_t* orig_A, const uint64_t* orig_B,
                                                          const uint8_t* rhs_h_x64, uint8_t* out_x_f_x64,
                                                          uint8_t* scratch64, uint8_t* x_transposed_out,
                                                          const uint8_t* pencil_lut32 = nullptr) noexcept {
    if (panels == nullptr || panels->valid == 0u || sched->f_cols == 0u) {
        const bool ok = wasm_execute_pencil_64(sched, orig_A, orig_B, rhs_h_x64, out_x_f_x64, scratch64);
        if (ok && x_transposed_out != nullptr && sched->f_cols > 0u) {
            const uint32_t f_blk = (sched->f_cols + 7u) / 8u;
            wasm_copy_strips_64(x_transposed_out, out_x_f_x64, sched->f_cols);
            if (sched->f_cols < f_blk * 8u) {
                wasm_zero_strips_64(x_transposed_out + static_cast<size_t>(sched->f_cols) * 64u,
                                    f_blk * 8u - sched->f_cols);
            }
            wasm_transpose_8x64_blocks(x_transposed_out, f_blk);
        }
        return ok;
    }
    if (sched->valid == 0u) return false;
    const uint32_t h = sched->h_rows, f = sched->f_cols, num_rec = sched->num_rec, m = sched->core_dim;
    const uint32_t h_blk = panels->h_blk, m_blk = panels->m_blk, f_blk = panels->f_blk;
    const bool sq_bij    = (m + num_rec == h && f == h);
    const uint8_t* l_lut = (pencil_lut32 != nullptr) ? (pencil_lut32 + 0u) : nullptr;
    const uint8_t* w_lut = (pencil_lut32 != nullptr) ? (pencil_lut32 + 1152u) : nullptr;
    const uint8_t* a_lut = (pencil_lut32 != nullptr && !sq_bij) ? (pencil_lut32 + 2304u) : nullptr;
    const uint8_t* b_lut = (pencil_lut32 != nullptr && !sq_bij) ? (pencil_lut32 + 3456u) : nullptr;

    uint8_t* r_cur = scratch64;
    uint8_t* y_buf = scratch64 + static_cast<size_t>(h_blk) * 512u;
    alignas(16) uint8_t x_tmp[6u * 512u];

    wasm_copy_strips_64(r_cur, rhs_h_x64, h);
    if (h < h_blk * 8u) wasm_zero_strips_64(r_cur + static_cast<size_t>(h) * 64u, h_blk * 8u - h);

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
        wasm_transpose_8x64_blocks(r_cur, h_blk);
        wasm_panel_matvec_impl(y_buf, r_cur, panels->L_core_gfni, m_blk, h_blk, false, l_lut);
        if (num_rec > 0u) wasm_transpose_8x64_blocks(r_cur, h_blk);
        wasm_transpose_8x64_blocks(y_buf, m_blk);

        for (uint32_t ci = sched->num_chains; ci > 0u; --ci) {
            const Wh3KrylovChain& ch = sched->chains[ci - 1u];
            const uint64_t dep_mask = ch.desc & kMask48;
            const uint32_t start = static_cast<uint32_t>((ch.desc >> 48u) & 0x3Fu);
            const uint32_t len   = static_cast<uint32_t>((ch.desc >> 54u) & 0x3Fu);

            Strip64 acc = strip64_loadu(y_buf + static_cast<size_t>(start + len - 1u) * 64u);
            for (uint32_t j = len - 1u; j > 0u; --j) {
                acc = strip64_xor(wasm_gf64_xt_strip(acc),
                                  strip64_loadu(y_buf + static_cast<size_t>(start + j - 1u) * 64u));
            }
            uint8_t* const slot0 = y_buf + static_cast<size_t>(start) * 64u;
            strip64_storeu(slot0, acc);
            wasm_gf64_mul_64(slot0, slot0, ch.p_theta_inv);
            const Strip64 u_last = strip64_loadu(slot0);

            uint64_t earlier = dep_mask & ((uint64_t{1u} << start) - 1u);
            while (earlier != 0u) {
                const uint32_t i = ctz64_fast(earlier); earlier &= (earlier - 1u);
                uint8_t* dst = y_buf + static_cast<size_t>(i) * 64u;
                strip64_storeu(dst, strip64_xor(strip64_loadu(dst), u_last));
            }

            Strip64 u_cur = u_last;
            for (uint32_t j = len - 1u; j > 0u; --j) {
                uint8_t* slot_j = y_buf + static_cast<size_t>(start + j) * 64u;
                Strip64 next_u = strip64_xor(strip64_loadu(slot_j), wasm_gf64_xt_strip(u_cur));
                if (((dep_mask >> (start + j)) & 1u) != 0u) next_u = strip64_xor(next_u, u_last);
                strip64_storeu(slot_j, u_cur);
                u_cur = next_u;
            }
            strip64_storeu(y_buf + static_cast<size_t>(start) * 64u, u_cur);
        }

        if (m < m_blk * 8u) wasm_zero_strips_64(y_buf + static_cast<size_t>(m) * 64u, m_blk * 8u - m);
        wasm_transpose_8x64_blocks(y_buf, m_blk);
        wasm_panel_matvec_impl(x_tmp, y_buf, panels->W_core_gfni, f_blk, m_blk, false, w_lut);

        if (num_rec == 0u) {
            if (!sq_bij) {
                wasm_panel_matvec_impl(r_cur, x_tmp, panels->orig_A_gfni, h_blk, f_blk, false, a_lut);
                wasm_panel_matvec_impl(y_buf, x_tmp, panels->orig_B_gfni, h_blk, f_blk, false, b_lut);
                wasm_transpose_8x64_blocks(r_cur, h_blk);
                wasm_transpose_8x64_blocks(y_buf, h_blk);
                Strip64 err_or = strip64_zero();
                for (uint32_t r = 0u; r < h; ++r) {
                    const Strip64 vr = strip64_loadu(rhs_h_x64 + static_cast<size_t>(r) * 64u);
                    const Strip64 va = strip64_loadu(r_cur + static_cast<size_t>(r) * 64u);
                    const Strip64 vb = wasm_gf64_xt_strip(strip64_loadu(y_buf + static_cast<size_t>(r) * 64u));
                    err_or = strip64_or(err_or, strip64_xor(vr, strip64_xor(va, vb)));
                }
                if (!strip64_is_zero(err_or)) return false;
            }
            if (x_transposed_out != nullptr) wasm_copy_strips_64(x_transposed_out, x_tmp, static_cast<size_t>(f_blk) * 8u);
            wasm_transpose_8x64_blocks(x_tmp, f_blk);
            wasm_copy_strips_64(out_x_f_x64, x_tmp, f);
            return true;
        }
        wasm_transpose_8x64_blocks(x_tmp, f_blk);
        wasm_copy_strips_64(out_x_f_x64, x_tmp, f);
    } else {
        wasm_zero_strips_64(out_x_f_x64, f);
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
            alpha = strip64_xor(alpha, wasm_gf64_xt_strip(bacc));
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
            wasm_copy_strips_64(x_transposed_out, out_x_f_x64, f);
            if (f < f_blk * 8u) wasm_zero_strips_64(x_transposed_out + static_cast<size_t>(f) * 64u, f_blk * 8u - f);
            wasm_transpose_8x64_blocks(x_transposed_out, f_blk);
        }
        return true;
    }
    wasm_copy_strips_64(x_tmp, out_x_f_x64, f);
    if (f < f_blk * 8u) wasm_zero_strips_64(x_tmp + static_cast<size_t>(f) * 64u, f_blk * 8u - f);
    wasm_transpose_8x64_blocks(x_tmp, f_blk);
    wasm_panel_matvec_impl(r_cur, x_tmp, panels->orig_A_gfni, h_blk, f_blk, false, a_lut);
    wasm_panel_matvec_impl(y_buf, x_tmp, panels->orig_B_gfni, h_blk, f_blk, false, b_lut);
    wasm_transpose_8x64_blocks(r_cur, h_blk);
    wasm_transpose_8x64_blocks(y_buf, h_blk);
    Strip64 err_or = strip64_zero();
    for (uint32_t r = 0u; r < h; ++r) {
        const Strip64 vr = strip64_loadu(rhs_h_x64 + static_cast<size_t>(r) * 64u);
        const Strip64 va = strip64_loadu(r_cur + static_cast<size_t>(r) * 64u);
        const Strip64 vb = wasm_gf64_xt_strip(strip64_loadu(y_buf + static_cast<size_t>(r) * 64u));
        err_or = strip64_or(err_or, strip64_xor(vr, strip64_xor(va, vb)));
    }
    if (!strip64_is_zero(err_or)) return false;
    if (x_transposed_out != nullptr) wasm_copy_strips_64(x_transposed_out, x_tmp, static_cast<size_t>(f_blk) * 8u);
    return true;
}

bool wasm_execute_pencil_64_panels(const Wh3PencilSchedule* sched,
                                   const Wh3PencilGfniPanels* panels,
                                   const uint64_t* orig_A, const uint64_t* orig_B,
                                   const uint8_t* rhs_h_x64, uint8_t* out_x_f_x64,
                                   uint8_t* scratch64) noexcept {
    return wasm_execute_pencil_64_panels_impl(sched, panels, orig_A, orig_B, rhs_h_x64, out_x_f_x64, scratch64, nullptr, nullptr);
}

// ============================================================================
// 6. Whole-Strip 64B Payload Solver & Batched 5/6-Way Emitter (`u16` & `u32`)
// ============================================================================

#define WH3_STRIP64_SCHUR_ONLY 1
#include "wh3_strip64_unpeel.hpp"
#undef WH3_STRIP64_SCHUR_ONLY

template <typename ColIdx, typename Inputs>
WH3_WASM_NOINLINE void wasm_run_sparse_pivots(const Wh3SparseStripPlanT<ColIdx>& plan,
                                              Inputs input_ptrs,
                                              size_t off, size_t strip_len,
                                              uint8_t* WH3_RESTRICT d_stripe,
                                              uint8_t* buckets_opt) noexcept {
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

        if (buckets_opt != nullptr) {
            const uint8_t* WH3_RESTRICT tc_ptr = tag_coords_3;
            uint32_t step = 0u;
            for (uint32_t run = 0u; run < num_runs; ++run) {
                const uint32_t end_step = step + runs[run];
                for (; step < end_step; ++step) {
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

    if (plan.piv5_cols != nullptr && strip_len == 64u && reidx) {
        const ColIdx* WH3_RESTRICT p5 = plan.piv5_cols;
        const uint32_t* WH3_RESTRICT const runs = plan.piv_run_lens;
        const uint32_t num_runs = plan.num_piv_runs;
        const ColIdx* WH3_RESTRICT const O = plan.O;
        const uint32_t* WH3_RESTRICT const pre_offsets = plan.pre_offsets;
        const ColIdx* WH3_RESTRICT const pre_cols = plan.pre_cols;

        if (buckets_opt != nullptr) {
            const uint8_t* WH3_RESTRICT tc_ptr = tag_coords_3;
            uint32_t step = 0u;
            for (uint32_t run = 0u; run < num_runs; ++run) {
                const uint32_t end_step = step + runs[run];
                for (; step < end_step; ++step) {
                    const uint8_t* sp = input_ptrs[O[step]];
                    const Strip64 vin = (sp != nullptr) ? strip64_loadu(sp + off) : strip64_zero();
                    const Strip64 t01 = strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(p5[0]) * 64u),
                                                    strip64_loadu(d_stripe + static_cast<size_t>(p5[1]) * 64u));
                    const Strip64 t23 = strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(p5[2]) * 64u),
                                                    strip64_loadu(d_stripe + static_cast<size_t>(p5[3]) * 64u));
                    const Strip64 t4v = strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(p5[4]) * 64u), vin);
                    p5 += 5u;
                    const Strip64 acc = strip64_xor(strip64_xor(t01, t23), t4v);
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
                const Strip64 t01 = strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(p5[0]) * 64u),
                                                strip64_loadu(d_stripe + static_cast<size_t>(p5[1]) * 64u));
                const Strip64 t23 = strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(p5[2]) * 64u),
                                                strip64_loadu(d_stripe + static_cast<size_t>(p5[3]) * 64u));
                const Strip64 t4v = strip64_xor(strip64_loadu(d_stripe + static_cast<size_t>(p5[4]) * 64u), vin);
                p5 += 5u;
                strip64_storeu(d_stripe + static_cast<size_t>(step) * 64u, strip64_xor(strip64_xor(t01, t23), t4v));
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

    for (uint32_t step = 0u; step < p0; ++step) {
        const uint32_t dst_slot = reidx ? step : static_cast<uint32_t>(plan.C[step]);
        const uint32_t row = static_cast<uint32_t>(plan.O[step]);
        Strip64 acc = load_rhs_64(input_ptrs, pkt_count, row, off, strip_len);
        const ColIdx* rcols = nullptr;
        uint32_t rlen = 0u;
        wasm_get_plan_row(plan, row, &rcols, &rlen);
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
bool wasm_solve_strip_64_impl(const Wh3SparseStripPlanT<ColIdx>* plan,
                              Inputs input_ptrs, size_t off, size_t strip_len,
                              uint8_t* d_stripe, uint8_t* w_buf,
                              uint8_t* shared_stage, uint8_t* ab_buf) noexcept {
    if (strip_len > 64u || (strip_len & 7u) != 0u) return false;
    const uint32_t p0 = plan->p0, u = plan->u, q = plan->q, h = plan->h, h2_blk = plan->h2_blk;
    const bool reidx = (plan->reindexed_d_stripe != 0u);
    uint8_t* const d_piv_base = d_stripe + static_cast<size_t>(p0) * 64u;
    const bool direct_w = reidx && (w_buf == d_piv_base || (plan->rank_r & 7u) == 0u);
    uint8_t* const w_dst = direct_w ? d_piv_base : w_buf;
    const bool w_overlaps_x = direct_w && ((plan->rank_r & 7u) != 0u);

    const bool use_composed_rhs =
        (plan->composed_Z_panels != nullptr && plan->q_chk == 0u &&
         (plan->r_blk == 0u || plan->composed_W_panels != nullptr));

    if (use_composed_rhs) {
        const uint32_t k_blk = (plan->pkt_count + 7u) / 8u;
        for (uint32_t bk = 0u; bk < k_blk; ++bk) {
            const uint32_t base_r = bk * 8u;
            uint8_t* dp = shared_stage + static_cast<size_t>(bk) * 512u;
            for (uint32_t r = 0u; r < 8u; ++r) {
                strip64_storeu(dp + static_cast<size_t>(r) * 64u,
                               load_rhs_64(input_ptrs, plan->pkt_count, base_r + r, off, strip_len));
            }
            wasm_transpose_8x64_inline(dp);
        }
        const uint8_t* cz_lut = plan->R_lut32;
        const uint8_t* cw_lut = (cz_lut != nullptr)
            ? (cz_lut + static_cast<size_t>(h2_blk) * k_blk * 32u)
            : nullptr;
        if (plan->r_blk > 0u) {
            wasm_panel_matvec_impl(w_dst, shared_stage, plan->composed_W_panels, plan->r_blk, k_blk, false, cw_lut);
        }
        wasm_panel_matvec_impl(ab_buf, shared_stage, plan->composed_Z_panels, h2_blk, k_blk, false, cz_lut);
        wasm_transpose_8x64_blocks(ab_buf, h2_blk);
    } else {
        if (!plan->group_four) {
            if (reidx) {
                if (plan->n > p0) wasm_zero_strips_64(d_stripe + static_cast<size_t>(p0) * 64u, plan->n - p0);
            } else {
                for (uint32_t j = 0u; j < u; ++j) {
                    strip64_storeu(d_stripe + static_cast<size_t>(plan->C[p0 + j]) * 64u, strip64_zero());
                }
            }
            wasm_zero_strips_64(shared_stage, static_cast<size_t>(plan->m3_blk) * 8u);
            wasm_run_sparse_pivots(*plan, input_ptrs, off, strip_len, d_stripe, shared_stage);
        }

        wasm_transpose_8x64_blocks(shared_stage, plan->m3_blk);
        wasm_panel_matvec_impl(ab_buf, shared_stage, plan->R_panels, h2_blk, plan->m3_blk, false, plan->R_lut32);

        if (q > 0u) {
            const uint32_t e_padded = plan->q_blk * 8u;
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
                } else {
                    const ColIdx* rcols = nullptr;
                    uint32_t rlen = 0u;
                    wasm_get_plan_row(*plan, row, &rcols, &rlen);
                    for (uint32_t t = 0u; t < rlen; ++t) {
                        acc = strip64_xor(acc, strip64_loadu(d_stripe + static_cast<size_t>(rcols[t]) * 64u));
                    }
                }
                strip64_storeu(shared_stage + static_cast<size_t>(m_idx) * 64u, acc);
            }
            if (q < e_padded) wasm_zero_strips_64(shared_stage + static_cast<size_t>(q) * 64u, e_padded - q);
            wasm_transpose_8x64_blocks(shared_stage, plan->q_blk);
            if (plan->q_chk > 0u) {
                if (!wasm_panel_check_zero(shared_stage, plan->Q_bot_panels, plan->chk_blk, plan->q_blk)) {
                    return false;
                }
            }
            if (plan->r_blk > 0u) {
                wasm_panel_matvec_impl(w_dst, shared_stage, plan->Q_top_panels, plan->r_blk, plan->q_blk, false);
            }
        }

        if (plan->r_blk > 0u) wasm_panel_matvec_impl(ab_buf, w_dst, plan->U_p_panels, h2_blk, plan->r_blk, true);
        wasm_transpose_8x64_blocks(ab_buf, h2_blk);
    }

    uint8_t* rh_buf = ab_buf;
    uint8_t* if_buf = ab_buf + static_cast<size_t>(h) * 64u;
    for (uint32_t r = 0u; r < h; ++r) {
        const Strip64 ra = strip64_loadu(rh_buf + static_cast<size_t>(r) * 64u);
        const Strip64 rb = strip64_loadu(if_buf + static_cast<size_t>(r) * 64u);
        strip64_storeu(rh_buf + static_cast<size_t>(r) * 64u, strip64_xor(ra, wasm_gf64_xt_strip(rb)));
    }

    uint8_t* x_out_buf = (plan->out_proj == nullptr && reidx && !w_overlaps_x) ? (d_stripe + static_cast<size_t>(p0 + plan->rank_r) * 64u) : if_buf;
    uint8_t* x_t_keep  = ((plan->rank_r > 0u || plan->out_proj != nullptr) && plan->free_f > 0u) ? shared_stage : nullptr;
    if (!wasm_execute_pencil_64_panels_impl(plan->pencil, plan->pencil_panels,
                                            plan->orig_A, plan->orig_B, rh_buf, x_out_buf,
                                            shared_stage, x_t_keep, plan->pencil_lut32)) {
        return false;
    }
    if (plan->checks_only != 0u) [[unlikely]] return true;
    if (const Wh3OutputProjPlan* proj = plan->out_proj; proj != nullptr) {
        if (!proj->folded && plan->rank_r > 0u && plan->free_f > 0u) {
            wasm_panel_matvec_impl(w_dst, x_t_keep, plan->Y_panels, plan->r_blk, plan->f_blk, true, plan->Y_lut32);
        }
        if (plan->r_blk > 0u) {
            wasm_panel_matvec_impl(ab_buf, w_dst, proj->M_p_panels, proj->m_blk, plan->r_blk, false, proj->M_p_lut32);
            if (plan->f_blk > 0u) {
                wasm_panel_matvec_impl(ab_buf, x_t_keep, proj->M_f_panels, proj->m_blk, plan->f_blk, true, proj->M_f_lut32);
            }
        } else if (plan->f_blk > 0u) {
            wasm_panel_matvec_impl(ab_buf, x_t_keep, proj->M_f_panels, proj->m_blk, plan->f_blk, false, proj->M_f_lut32);
        } else {
            wasm_zero_strips_64(ab_buf, static_cast<size_t>(proj->m_blk) * 8u);
        }
        wasm_transpose_8x64_blocks(ab_buf, proj->m_blk);
        wasm_copy_strips_64(d_piv_base, ab_buf, proj->m_rows);
        wasm_zero_strips_64(d_piv_base + static_cast<size_t>(proj->m_rows) * 64u, 1u);
        return true;
    }

    if (plan->rank_r > 0u) {
        if (plan->free_f > 0u) {
            wasm_panel_matvec_impl(w_dst, x_t_keep, plan->Y_panels, plan->r_blk, plan->f_blk, true, plan->Y_lut32);
        }
        wasm_transpose_8x64_blocks(w_dst, plan->r_blk);
    }

    if (reidx) {
        if (!direct_w && plan->rank_r > 0u) {
            wasm_copy_strips_64(d_piv_base, w_buf, plan->rank_r);
        }
        if (w_overlaps_x && plan->free_f > 0u) {
            wasm_copy_strips_64(d_stripe + static_cast<size_t>(p0 + plan->rank_r) * 64u, if_buf, plan->free_f);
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
    if (!plan->group_four) wasm_run_sparse_pivots(*plan, input_ptrs, off, strip_len, d_stripe, nullptr);
    return true;
}

#include "wh3_pivot_four.hpp"

template <typename ColIdx, typename Inputs>
#if defined(_MSC_VER)
__declspec(noinline)
#else
__attribute__((noinline))
#endif
bool wasm_solve_strip_64_schur_y_impl(const Wh3SparseStripPlanT<ColIdx>* plan,
                              Inputs input_ptrs, size_t off, size_t strip_len,
                              uint8_t* d_stripe, uint8_t* w_buf,
                              uint8_t* shared_stage, uint8_t* ab_buf) noexcept {
    if (strip_len > 64u || (strip_len & 7u) != 0u) return false;
    const uint32_t p0 = plan->p0, u = plan->u, q = plan->q, h = plan->h, h2_blk = plan->h2_blk;
    const bool reidx = (plan->reindexed_d_stripe != 0u);
    const bool schur_y = reidx && (strip_len == 64u) &&
                         (plan->group_four == 0u) && (plan->checks_only == 0u) &&
                         (plan->out_proj == nullptr) &&
                         ((plan->pad_reidx & WH3_STRIP_FLAG_SCHUR_Y) != 0u);
    uint8_t* const y_stripe = schur_y ? w_buf : nullptr;
    uint8_t* const d_piv_base = d_stripe + static_cast<size_t>(p0) * 64u;
    const bool direct_w = reidx && (schur_y || w_buf == d_piv_base || (plan->rank_r & 7u) == 0u);
    uint8_t* const w_dst = direct_w ? d_piv_base : w_buf;
    const bool w_overlaps_x = direct_w && ((plan->rank_r & 7u) != 0u);

    const bool use_composed_rhs =
        (plan->composed_Z_panels != nullptr && plan->q_chk == 0u &&
         (plan->r_blk == 0u || plan->composed_W_panels != nullptr));

    if (use_composed_rhs) {
        const uint32_t k_blk = (plan->pkt_count + 7u) / 8u;
        for (uint32_t bk = 0u; bk < k_blk; ++bk) {
            const uint32_t base_r = bk * 8u;
            uint8_t* dp = shared_stage + static_cast<size_t>(bk) * 512u;
            for (uint32_t r = 0u; r < 8u; ++r) {
                strip64_storeu(dp + static_cast<size_t>(r) * 64u,
                               load_rhs_64(input_ptrs, plan->pkt_count, base_r + r, off, strip_len));
            }
            wasm_transpose_8x64_inline(dp);
        }
        const uint8_t* cz_lut = plan->R_lut32;
        const uint8_t* cw_lut = (cz_lut != nullptr)
            ? (cz_lut + static_cast<size_t>(h2_blk) * k_blk * 32u)
            : nullptr;
        if (plan->r_blk > 0u) {
            wasm_panel_matvec_impl(w_dst, shared_stage, plan->composed_W_panels, plan->r_blk, k_blk, false, cw_lut);
        }
        wasm_panel_matvec_impl(ab_buf, shared_stage, plan->composed_Z_panels, h2_blk, k_blk, false, cz_lut);
        wasm_transpose_8x64_blocks(ab_buf, h2_blk);
    } else {
        if (!plan->group_four) {
            wasm_zero_strips_64(shared_stage, static_cast<size_t>(plan->m3_blk) * 8u);
            if (schur_y) {
                if (plan->n > p0) wasm_zero_strips_64(y_stripe + static_cast<size_t>(p0) * 64u, plan->n - p0);
                if (plan->rank_r + plan->free_f < u && plan->n > p0) {
                    wasm_zero_strips_64(d_stripe + static_cast<size_t>(p0) * 64u, plan->n - p0);
                }
                strip64_schur_pass1_pregathered(*plan, d_stripe, y_stripe, shared_stage);
            } else {
                if (reidx) {
                    if (plan->n > p0) wasm_zero_strips_64(d_stripe + static_cast<size_t>(p0) * 64u, plan->n - p0);
                } else {
                    for (uint32_t j = 0u; j < u; ++j) {
                        strip64_storeu(d_stripe + static_cast<size_t>(plan->C[p0 + j]) * 64u, strip64_zero());
                    }
                }
                wasm_run_sparse_pivots(*plan, input_ptrs, off, strip_len, d_stripe, shared_stage);
            }
        }

        wasm_transpose_8x64_blocks(shared_stage, plan->m3_blk);
        wasm_panel_matvec_impl(ab_buf, shared_stage, plan->R_panels, h2_blk, plan->m3_blk, false, plan->R_lut32);

        const uint8_t* const p1_stripe = schur_y ? y_stripe : d_stripe;
        if (q > 0u) {
            const uint32_t e_padded = plan->q_blk * 8u;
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
                } else {
                    const ColIdx* rcols = nullptr;
                    uint32_t rlen = 0u;
                    wasm_get_plan_row(*plan, row, &rcols, &rlen);
                    for (uint32_t t = 0u; t < rlen; ++t) {
                        acc = strip64_xor(acc, strip64_loadu(p1_stripe + static_cast<size_t>(rcols[t]) * 64u));
                    }
                }
                strip64_storeu(shared_stage + static_cast<size_t>(m_idx) * 64u, acc);
            }
            if (q < e_padded) wasm_zero_strips_64(shared_stage + static_cast<size_t>(q) * 64u, e_padded - q);
            wasm_transpose_8x64_blocks(shared_stage, plan->q_blk);
            if (plan->q_chk > 0u) {
                if (!wasm_panel_check_zero(shared_stage, plan->Q_bot_panels, plan->chk_blk, plan->q_blk)) {
                    return false;
                }
            }
            if (plan->r_blk > 0u) {
                wasm_panel_matvec_impl(w_dst, shared_stage, plan->Q_top_panels, plan->r_blk, plan->q_blk, false);
            }
        }

        if (plan->r_blk > 0u) wasm_panel_matvec_impl(ab_buf, w_dst, plan->U_p_panels, h2_blk, plan->r_blk, true);
        wasm_transpose_8x64_blocks(ab_buf, h2_blk);
    }

    uint8_t* rh_buf = ab_buf;
    uint8_t* if_buf = ab_buf + static_cast<size_t>(h) * 64u;
    for (uint32_t r = 0u; r < h; ++r) {
        const Strip64 ra = strip64_loadu(rh_buf + static_cast<size_t>(r) * 64u);
        const Strip64 rb = strip64_loadu(if_buf + static_cast<size_t>(r) * 64u);
        strip64_storeu(rh_buf + static_cast<size_t>(r) * 64u, strip64_xor(ra, wasm_gf64_xt_strip(rb)));
    }

    uint8_t* x_out_buf = (plan->out_proj == nullptr && reidx && !w_overlaps_x) ? (d_stripe + static_cast<size_t>(p0 + plan->rank_r) * 64u) : if_buf;
    uint8_t* x_t_keep  = ((plan->rank_r > 0u || plan->out_proj != nullptr) && plan->free_f > 0u) ? shared_stage : nullptr;
    if (!wasm_execute_pencil_64_panels_impl(plan->pencil, plan->pencil_panels,
                                            plan->orig_A, plan->orig_B, rh_buf, x_out_buf,
                                            shared_stage, x_t_keep, plan->pencil_lut32)) {
        return false;
    }
    if (plan->checks_only != 0u) [[unlikely]] return true;
    if (const Wh3OutputProjPlan* proj = plan->out_proj; proj != nullptr) {
        if (!proj->folded && plan->rank_r > 0u && plan->free_f > 0u) {
            wasm_panel_matvec_impl(w_dst, x_t_keep, plan->Y_panels, plan->r_blk, plan->f_blk, true, plan->Y_lut32);
        }
        if (plan->r_blk > 0u) {
            wasm_panel_matvec_impl(ab_buf, w_dst, proj->M_p_panels, proj->m_blk, plan->r_blk, false, proj->M_p_lut32);
            if (plan->f_blk > 0u) {
                wasm_panel_matvec_impl(ab_buf, x_t_keep, proj->M_f_panels, proj->m_blk, plan->f_blk, true, proj->M_f_lut32);
            }
        } else if (plan->f_blk > 0u) {
            wasm_panel_matvec_impl(ab_buf, x_t_keep, proj->M_f_panels, proj->m_blk, plan->f_blk, false, proj->M_f_lut32);
        } else {
            wasm_zero_strips_64(ab_buf, static_cast<size_t>(proj->m_blk) * 8u);
        }
        wasm_transpose_8x64_blocks(ab_buf, proj->m_blk);
        wasm_copy_strips_64(d_piv_base, ab_buf, proj->m_rows);
        wasm_zero_strips_64(d_piv_base + static_cast<size_t>(proj->m_rows) * 64u, 1u);
        return true;
    }

    if (plan->rank_r > 0u) {
        if (plan->free_f > 0u) {
            wasm_panel_matvec_impl(w_dst, x_t_keep, plan->Y_panels, plan->r_blk, plan->f_blk, true, plan->Y_lut32);
        }
        wasm_transpose_8x64_blocks(w_dst, plan->r_blk);
    }

    if (reidx) {
        if (!direct_w && plan->rank_r > 0u) {
            wasm_copy_strips_64(d_piv_base, w_buf, plan->rank_r);
        }
        if (w_overlaps_x && plan->free_f > 0u) {
            wasm_copy_strips_64(d_stripe + static_cast<size_t>(p0 + plan->rank_r) * 64u, if_buf, plan->free_f);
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
                wasm_copy_strips_64(d_stripe, y_stripe, p0);
            } else {
                strip64_repeel_inplace_forward(*plan, d_stripe);
            }
            return true;
        }
        wasm_run_sparse_pivots(*plan, input_ptrs, off, strip_len, d_stripe, nullptr);
    }
    return true;
}

#include "wh3_pivot_four.hpp"

bool wasm_solve_strip_64_u16(const Wh3SparseStripPlanU16* plan, const uint8_t* const* input_ptrs,
                             size_t off, size_t strip_len, uint8_t* d_stripe, uint8_t* w_buf,
                             uint8_t* shared_stage, uint8_t* ab_buf) noexcept {
    if ((plan->pad_reidx & WH3_STRIP_FLAG_SCHUR_Y) != 0u) [[unlikely]] {
        return wasm_solve_strip_64_schur_y_impl<uint16_t>(
            plan, input_ptrs, off, strip_len, d_stripe, w_buf, shared_stage, ab_buf);
    }
    if (plan->group_four) {
        return solve_four_strips(*plan, input_ptrs, off, d_stripe, w_buf, shared_stage, ab_buf,
                                 wasm_solve_strip_64_impl<uint16_t, const uint8_t* const*>);
    }
    if (plan->slot_inputs) {
        return wasm_solve_strip_64_impl<uint16_t>(plan, Wh3InputView{plan->slot_inputs}, off, strip_len, d_stripe, w_buf, shared_stage, ab_buf);
    }
    return wasm_solve_strip_64_impl<uint16_t>(plan, input_ptrs, off, strip_len, d_stripe, w_buf, shared_stage, ab_buf);
}

bool wasm_solve_strip_64_u32(const Wh3SparseStripPlanU32* plan, const uint8_t* const* input_ptrs,
                             size_t off, size_t strip_len, uint8_t* d_stripe, uint8_t* w_buf,
                             uint8_t* shared_stage, uint8_t* ab_buf) noexcept {
    if ((plan->pad_reidx & WH3_STRIP_FLAG_SCHUR_Y) != 0u) [[unlikely]] {
        return wasm_solve_strip_64_schur_y_impl<uint32_t>(
            plan, input_ptrs, off, strip_len, d_stripe, w_buf, shared_stage, ab_buf);
    }
    return wasm_solve_strip_64_impl<uint32_t>(plan, input_ptrs, off, strip_len, d_stripe, w_buf, shared_stage, ab_buf);
}

template <typename ColIdx>
WH3_WASM_ALWAYS_INLINE Strip64 emit_sparse_row(const uint8_t* stripe, const ColIdx* cols,
                                               uint32_t deg) noexcept {
    auto load = [&](unsigned j) noexcept {
        return strip64_loadu(stripe + static_cast<size_t>(cols[j]) * 64u);
    };
    Strip64 acc = strip64_xor(strip64_xor(load(0), load(1)), load(2));
    acc = strip64_xor(acc, strip64_xor(load(3), load(4)));
    if (deg == 6u && cols[5] != col_sentinel<ColIdx>()) {
        acc = strip64_xor(acc, load(5));
    }
    return acc;
}

template <uint32_t Degree, typename ColIdx, typename Destination>
WH3_WASM_NOINLINE void emit_sparse_pairs(const uint8_t* stripe, const ColIdx* cols,
                                         size_t count, const Destination& dst) noexcept {
    auto emit = [&](size_t i) noexcept {
        strip64_storeu(dst(i), emit_sparse_row(stripe, cols + i * Degree, Degree));
    };
    size_t i = 0u;
    for (; i + 1u < count; i += 2u) {
        emit(i);
        emit(i + 1u);
    }
    if (i < count) emit(i);
}

template <typename ColIdx>
void wasm_emit_sparse_64_impl(const uint8_t* d_stripe, const ColIdx* emit_cols, const uint32_t* dst_indices,
                              size_t count, uint32_t max_supp_deg, void* const* dst_ptrs,
                              uint8_t* dst_base, size_t dst_stride, size_t off, size_t strip_len) noexcept {
    const uint32_t deg = max_supp_deg & 0xFFu;
    if (strip_len == 64u && (deg == 5u || deg == 6u)) {
        auto emit = [&](const auto& destination) noexcept {
            if (deg == 5u) emit_sparse_pairs<5u>(d_stripe, emit_cols, count, destination);
            else emit_sparse_pairs<6u>(d_stripe, emit_cols, count, destination);
        };
        if (dst_ptrs) {
            emit([=](size_t i) { return static_cast<uint8_t*>(dst_ptrs[dst_indices ? dst_indices[i] : i]) + off; });
        } else if (dst_indices) {
            emit([=](size_t i) { return dst_base + off + static_cast<size_t>(dst_indices[i]) * dst_stride; });
        } else {
            emit([=](size_t i) { return dst_base + off + i * dst_stride; });
        }
        return;
    }

    for (size_t i = 0u; i < count; ++i) {
        const Strip64 acc = emit_sparse_row(d_stripe, emit_cols + i * deg, deg);
        const size_t slot = (dst_indices != nullptr) ? static_cast<size_t>(dst_indices[i]) : i;
        uint8_t* dst = (dst_ptrs != nullptr) ? static_cast<uint8_t*>(dst_ptrs[slot]) : (dst_base + slot * dst_stride);
        store_strip_len(dst + off, acc, strip_len);
    }
}

void wasm_emit_sparse_64_u16(const uint8_t* d_stripe, const uint16_t* emit_cols, const uint32_t* dst_indices,
                             size_t count, uint32_t max_supp_deg, void* const* dst_ptrs,
                             uint8_t* dst_base, size_t dst_stride, size_t off, size_t strip_len) noexcept {
    wasm_emit_sparse_64_impl<uint16_t>(
        d_stripe, emit_cols, dst_indices, count, max_supp_deg, dst_ptrs, dst_base, dst_stride, off, strip_len);
}

void wasm_emit_sparse_64_u32(const uint8_t* d_stripe, const uint32_t* emit_cols, const uint32_t* dst_indices,
                             size_t count, uint32_t max_supp_deg, void* const* dst_ptrs,
                             uint8_t* dst_base, size_t dst_stride, size_t off, size_t strip_len) noexcept {
    wasm_emit_sparse_64_impl<uint32_t>(
        d_stripe, emit_cols, dst_indices, count, max_supp_deg, dst_ptrs, dst_base, dst_stride, off, strip_len);
}

const Wh3KernelTable kWasmSimd128Table = {
    "WASM_SIMD128",
    static_cast<uint32_t>(WirehairV3Isa_WASM_SIMD128),
    0u,
    &wasm_xor_row,
    &wasm_xor_row_copy,
    &wasm_gf64_mul_64,
    &wasm_gf64_xt_64,
    &wasm_siphash24_batch,
    &wasm_siphash24_counter_batch,
    &wasm_sample_pc_support_retry0_u16,
    &wasm_sample_pc_support_retry0_u32,
    &wasm_symbolic_f_and_h_u16,
    &wasm_symbolic_f_and_h_u32,
    &wasm_m4ri_rref,
    &wasm_reverse_tag_prop_96_u16,
    &wasm_reverse_tag_prop_96_u32,
    &wasm_solve_strip_64_u16,
    &wasm_solve_strip_64_u32,
    &wasm_emit_sparse_64_u16,
    &wasm_emit_sparse_64_u32
};

[[maybe_unused]] const Wh3IsaTestHooks kWasmSimd128TestHooks = {
    "WASM_SIMD128",
    static_cast<uint32_t>(WirehairV3Isa_WASM_SIMD128),
    0u,
    &wasm_xor_64,
    &wasm_or_reduce_64,
    &wasm_transpose_8x64,
    &wasm_panel_matvec_64,
    &wasm_panel_matvec_xor_64,
    &wasm_gf64_xt_xor_64,
    &wasm_gf64_xor_xt_64,
    &wasm_execute_pencil_64,
    &wasm_execute_pencil_64_panels
};

}  // namespace

void wh3_emit_four_wasm_simd128(const uint64_t* w, const uint8_t* const* src, uint32_t k,
                                size_t lanes, uint8_t* dst, size_t stride) noexcept {
    if (lanes == 0u) return;
    const size_t bytes = lanes * 8u;
    bool init[4] = {false, false, false, false};

    for (uint32_t j = 0u; j < k; ++j) {
        const uint64_t c[4] = {w[j], w[k + j], w[2u * k + j], w[3u * k + j]};
        if ((c[0] | c[1] | c[2] | c[3]) == 0ULL) continue;

        WasmGf64Mul m[4];
        for (unsigned r = 0u; r < 4u; ++r) {
            if (c[r] > 1ULL) m[r].init(c[r]);
        }

        const uint8_t* sp = src[j];
        size_t off = 0u;
        for (; off + 64u <= bytes; off += 64u) {
            const Strip64 s = strip64_loadu(sp + off);
            const WasmNibbles n0 = wasm_split_nibbles(s.v0);
            const WasmNibbles n1 = wasm_split_nibbles(s.v1);
            const WasmNibbles n2 = wasm_split_nibbles(s.v2);
            const WasmNibbles n3 = wasm_split_nibbles(s.v3);
            for (unsigned r = 0u; r < 4u; ++r) {
                if (c[r] == 0ULL) continue;
                uint8_t* dp = dst + r * stride + off;
                const Strip64 p = (c[r] == 1ULL) ? s : m[r].mul_strip(n0, n1, n2, n3);
                if (init[r]) strip64_storeu(dp, strip64_xor(strip64_loadu(dp), p));
                else         strip64_storeu(dp, p);
            }
        }
        for (; off + 16u <= bytes; off += 16u) {
            const v128_t sv = wasm_v128_load(sp + off);
            const WasmNibbles nx = wasm_split_nibbles(sv);
            for (unsigned r = 0u; r < 4u; ++r) {
                if (c[r] == 0ULL) continue;
                uint8_t* dp = dst + r * stride + off;
                const v128_t pv = (c[r] == 1ULL) ? sv : m[r].mul1(nx);
                if (init[r]) wasm_v128_store(dp, wasm_v128_xor(wasm_v128_load(dp), pv));
                else         wasm_v128_store(dp, pv);
            }
        }
        if (off < bytes) {
            const v128_t sv = wasm_v128_load64_zero(sp + off);
            const WasmNibbles nx = wasm_split_nibbles(sv);
            for (unsigned r = 0u; r < 4u; ++r) {
                if (c[r] == 0ULL) continue;
                uint8_t* dp = dst + r * stride + off;
                const v128_t pv = (c[r] == 1ULL) ? sv : m[r].mul1(nx);
                const v128_t ov = init[r] ? wasm_v128_xor(wasm_v128_load64_zero(dp), pv) : pv;
                wasm_v128_store64_lane(dp, ov, 0);
            }
        }
        for (unsigned r = 0u; r < 4u; ++r) {
            if (c[r] != 0ULL) init[r] = true;
        }
    }
    for (unsigned r = 0u; r < 4u; ++r) {
        if (!init[r]) std::memset(dst + r * stride, 0, bytes);
    }
}

void wh3_emit_direct_w_wasm_simd128(const uint64_t* w_coeffs,
                                    const uint8_t* const* src_ptrs,
                                    uint32_t k,
                                    size_t num_u64_lanes,
                                    uint8_t* dst) noexcept {
    if (num_u64_lanes == 0u) return;
    const size_t bytes = num_u64_lanes * 8u;
    bool initialized = false;

    for (uint32_t j = 0u; j < k; ++j) {
        const uint64_t c = w_coeffs[j];
        if (c == 0ULL) continue;
        const uint8_t* sp = src_ptrs[j];
        if (c == 1ULL) {
            if (!initialized) {
                std::memcpy(dst, sp, bytes);
                initialized = true;
            } else {
                wasm_xor_row(dst, sp, bytes);
            }
            continue;
        }
        const WasmGf64Mul m(c);
        size_t off = 0u;
        if (!initialized) {
            for (; off + 64u <= bytes; off += 64u) {
                const Strip64 s = strip64_loadu(sp + off);
                strip64_storeu(dst + off, m.mul_strip(
                    wasm_split_nibbles(s.v0), wasm_split_nibbles(s.v1),
                    wasm_split_nibbles(s.v2), wasm_split_nibbles(s.v3)));
            }
            for (; off + 16u <= bytes; off += 16u) {
                wasm_v128_store(dst + off, m.mul1(wasm_split_nibbles(wasm_v128_load(sp + off))));
            }
            if (off < bytes) {
                const v128_t pv = m.mul1(wasm_split_nibbles(wasm_v128_load64_zero(sp + off)));
                wasm_v128_store64_lane(dst + off, pv, 0);
            }
            initialized = true;
        } else {
            for (; off + 64u <= bytes; off += 64u) {
                const Strip64 s = strip64_loadu(sp + off);
                const Strip64 p = m.mul_strip(
                    wasm_split_nibbles(s.v0), wasm_split_nibbles(s.v1),
                    wasm_split_nibbles(s.v2), wasm_split_nibbles(s.v3));
                strip64_storeu(dst + off, strip64_xor(strip64_loadu(dst + off), p));
            }
            for (; off + 16u <= bytes; off += 16u) {
                const v128_t pv = m.mul1(wasm_split_nibbles(wasm_v128_load(sp + off)));
                wasm_v128_store(dst + off, wasm_v128_xor(wasm_v128_load(dst + off), pv));
            }
            if (off < bytes) {
                const v128_t pv = m.mul1(wasm_split_nibbles(wasm_v128_load64_zero(sp + off)));
                wasm_v128_store64_lane(dst + off, wasm_v128_xor(wasm_v128_load64_zero(dst + off), pv), 0);
            }
        }
    }
    if (!initialized) {
        std::memset(dst, 0, bytes);
    }
}

const Wh3KernelTable* get_wh3_kernels_wasm_simd128() noexcept {
    return &kWasmSimd128Table;
}

#if defined(WH3_TEST_HOOKS)
const Wh3IsaTestHooks* get_wh3_test_hooks_wasm_simd128() noexcept {
    return &kWasmSimd128TestHooks;
}
#endif

}  // namespace v3
}  // namespace wirehair

#else

namespace wirehair {
namespace v3 {

const Wh3KernelTable* get_wh3_kernels_wasm_simd128() noexcept {
    return get_wh3_kernels_scalar();
}

#if defined(WH3_TEST_HOOKS)
const Wh3IsaTestHooks* get_wh3_test_hooks_wasm_simd128() noexcept {
    return get_wh3_test_hooks_scalar();
}
#endif

}  // namespace v3
}  // namespace wirehair

#endif
