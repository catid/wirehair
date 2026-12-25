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

#if defined(_MSC_VER) && !defined(__clang__)
#include <arm64_neon.h>
#else
#include <arm_neon.h>
#endif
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
#if defined(__GNUC__)
#pragma GCC optimize("no-tree-vectorize")
#endif
#define WH3_NEON_SCALAR_TAIL
#endif

// GCC must see the dense loop and its NEON operations with identical
// optimization settings or it outlines the MACs and stacks the accumulators.
#include "wh3_direct_four.hpp"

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

inline uint32_t parity64_fast(uint64_t x) noexcept {
    x ^= x >> 32u;
    x ^= x >> 16u;
    x ^= x >> 8u;
    x ^= x >> 4u;
    return static_cast<uint32_t>((0x6996u >> (x & 0xFu)) & 1u);
}

// ============================================================================
// Baseline ARMv8.0-A Barriers (Zero SHA3 `eor3`/`xar`/`rax1`/`bcax`, Zero SVE)
// ============================================================================

// The isolated SHA3 build leaves XOR chains visible to the optimizer so
// adjacent lookups and multi-source strips can use three-input EOR3.
inline uint8x16_t neon_xor128(uint8x16_t a, uint8x16_t b) noexcept {
    uint8x16_t r = veorq_u8(a, b);
#if !defined(WH3_NEON_SHA3_TU) && (defined(__GNUC__) || defined(__clang__))
    __asm__("" : "+w"(r));
#endif
    return r;
}

inline uint64x2_t neon_xor_u64x2(uint64x2_t a, uint64x2_t b) noexcept {
    uint64x2_t r = veorq_u64(a, b);
#if !defined(WH3_NEON_SHA3_TU) && (defined(__GNUC__) || defined(__clang__))
    __asm__("" : "+w"(r));
#endif
    return r;
}

#if !defined(WH3_NEON_PMULL_TU)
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
#endif

inline uint8_t* neon_opaque_ptr(uint8_t* p) noexcept {
#if defined(__GNUC__) || defined(__clang__)
    __asm__("" : "+r"(p));
#endif
    return p;
}

// P1-19: ARMv8.0-A byte-element `ld1`/`st1 {.16b}` requires only 1-byte alignment even under
// hardware `SCTLR_EL1.A == 1` (`-mstrict-align` / OpenBSD), preventing Clang/LLVM from lowering
// `vld1q_u8`/`vst1q_u8` into 16 scalar `ldrb`/`strb` + stack-slot Q-register spills!
WH3_NEON_ALWAYS_INLINE uint8x16_t neon_ld1q_u8(const uint8_t* p) noexcept {
#if (defined(__GNUC__) || defined(__clang__)) && (defined(__OpenBSD__) || defined(__STRICT_ALIGNMENT__))
    uint8x16_t r;
    __asm__("ld1 {%0.16b}, [%1]" : "=w"(r) : "r"(p) : "memory");
    return r;
#else
    return vld1q_u8(p);
#endif
}

WH3_NEON_ALWAYS_INLINE void neon_st1q_u8(uint8_t* p, uint8x16_t v) noexcept {
#if (defined(__GNUC__) || defined(__clang__)) && (defined(__OpenBSD__) || defined(__STRICT_ALIGNMENT__))
    __asm__("st1 {%0.16b}, [%1]" : : "w"(v), "r"(p) : "memory");
#else
    vst1q_u8(p, v);
#endif
}

WH3_NEON_ALWAYS_INLINE uint64x2_t neon_ld1q_u64(const uint64_t* p) noexcept {
#if (defined(__GNUC__) || defined(__clang__)) && (defined(__OpenBSD__) || defined(__STRICT_ALIGNMENT__))
    return vreinterpretq_u64_u8(neon_ld1q_u8(reinterpret_cast<const uint8_t*>(p)));
#else
    return vld1q_u64(p);
#endif
}

WH3_NEON_ALWAYS_INLINE void neon_st1q_u64(uint64_t* p, uint64x2_t v) noexcept {
#if (defined(__GNUC__) || defined(__clang__)) && (defined(__OpenBSD__) || defined(__STRICT_ALIGNMENT__))
    neon_st1q_u8(reinterpret_cast<uint8_t*>(p), vreinterpretq_u8_u64(v));
#else
    vst1q_u64(p, v);
#endif
}

// S4B-OPT-08: Exact-width 16/8/4/2/1 B partial strip copy/zero (no 64-iter byte loops, 0 Q-spills!)
WH3_NEON_NOINLINE void neon_copy_strips_64(uint8_t* dst, const uint8_t* src, size_t n_strips) noexcept {
    for (size_t s = 0u; s < n_strips; ++s) {
        const uint8_t* sp = src + s * 64u;
        uint8_t* dp = dst + s * 64u;
        const uint8x16_t v0 = neon_ld1q_u8(sp + 0u);
        const uint8x16_t v1 = neon_ld1q_u8(sp + 16u);
        const uint8x16_t v2 = neon_ld1q_u8(sp + 32u);
        const uint8x16_t v3 = neon_ld1q_u8(sp + 48u);
        neon_st1q_u8(dp + 0u, v0);
        neon_st1q_u8(dp + 16u, v1);
        neon_st1q_u8(dp + 32u, v2);
        neon_st1q_u8(dp + 48u, v3);
    }
}

WH3_NEON_NOINLINE void neon_zero_strips_64(uint8_t* dst, size_t n_strips) noexcept {
    const uint8x16_t z = vdupq_n_u8(0u);
    for (size_t s = 0u; s < n_strips; ++s) {
        uint8_t* dp = dst + s * 64u;
        neon_st1q_u8(dp + 0u, z);
        neon_st1q_u8(dp + 16u, z);
        neon_st1q_u8(dp + 32u, z);
        neon_st1q_u8(dp + 48u, z);
    }
}

struct Strip64 {
    uint8x16_t v0, v1, v2, v3;
};

WH3_NEON_ALWAYS_INLINE Strip64 strip64_zero() noexcept {
    const uint8x16_t z = vdupq_n_u8(0u);
    return {z, z, z, z};
}

WH3_NEON_ALWAYS_INLINE Strip64 strip64_loadu(const uint8_t* p) noexcept {
    return {neon_ld1q_u8(p + 0u), neon_ld1q_u8(p + 16u), neon_ld1q_u8(p + 32u), neon_ld1q_u8(p + 48u)};
}

WH3_NEON_ALWAYS_INLINE void strip64_storeu(uint8_t* p, Strip64 v) noexcept {
    neon_st1q_u8(p + 0u, v.v0);
    neon_st1q_u8(p + 16u, v.v1);
    neon_st1q_u8(p + 32u, v.v2);
    neon_st1q_u8(p + 48u, v.v3);
}

WH3_NEON_ALWAYS_INLINE void strip64_store_nt(uint8_t* p, Strip64 v) noexcept {
#if (defined(__GNUC__) || defined(__clang__)) && !defined(__OpenBSD__) && !defined(__STRICT_ALIGNMENT__)
    if ((reinterpret_cast<uintptr_t>(p) & 15u) == 0u) {
        __asm__ volatile(
            "stnp %q0, %q1, [%4]\n\t"
            "stnp %q2, %q3, [%4, #32]"
            :
            : "w"(v.v0), "w"(v.v1), "w"(v.v2), "w"(v.v3), "r"(p)
            : "memory");
        return;
    }
#endif
    strip64_storeu(p, v);
}

WH3_NEON_ALWAYS_INLINE Strip64 strip64_xor(Strip64 a, Strip64 b) noexcept {
    return {
        neon_xor128(a.v0, b.v0), neon_xor128(a.v1, b.v1),
        neon_xor128(a.v2, b.v2), neon_xor128(a.v3, b.v3)
    };
}

WH3_NEON_ALWAYS_INLINE Strip64 strip64_or(Strip64 a, Strip64 b) noexcept {
    return {
        vorrq_u8(a.v0, b.v0), vorrq_u8(a.v1, b.v1),
        vorrq_u8(a.v2, b.v2), vorrq_u8(a.v3, b.v3)
    };
}

WH3_NEON_ALWAYS_INLINE bool strip64_is_zero(Strip64 a) noexcept {
    const uint8x16_t o = vorrq_u8(vorrq_u8(a.v0, a.v1), vorrq_u8(a.v2, a.v3));
    const uint64x2_t u = vreinterpretq_u64_u8(o);
    return vget_lane_u64(vorr_u64(vget_low_u64(u), vget_high_u64(u)), 0) == 0u;
}

WH3_NEON_ALWAYS_INLINE uint32_t load_le32_gpr(const uint8_t* p) noexcept {
    return static_cast<uint32_t>(p[0]) |
           (static_cast<uint32_t>(p[1]) << 8u) |
           (static_cast<uint32_t>(p[2]) << 16u) |
           (static_cast<uint32_t>(p[3]) << 24u);
}

WH3_NEON_ALWAYS_INLINE uint64_t load_le64_gpr(const uint8_t* p) noexcept {
    return static_cast<uint64_t>(load_le32_gpr(p)) |
           (static_cast<uint64_t>(load_le32_gpr(p + 4u)) << 32u);
}

WH3_NEON_ALWAYS_INLINE void store_le32_gpr(uint8_t* p, uint32_t w) noexcept {
    p[0] = static_cast<uint8_t>(w);
    p[1] = static_cast<uint8_t>(w >> 8u);
    p[2] = static_cast<uint8_t>(w >> 16u);
    p[3] = static_cast<uint8_t>(w >> 24u);
}

WH3_NEON_ALWAYS_INLINE void store_le64_gpr(uint8_t* p, uint64_t w) noexcept {
    store_le32_gpr(p, static_cast<uint32_t>(w));
    store_le32_gpr(p + 4u, static_cast<uint32_t>(w >> 32u));
}

WH3_NEON_ALWAYS_INLINE uint64_t load_u64_tail_gpr(const uint8_t* p, size_t n) noexcept {
    if (n >= 8u) return load_le64_gpr(p);
    uint64_t v = 0u;
    uint32_t sh = 0u;
    if (n >= 4u) {
        v = static_cast<uint64_t>(load_le32_gpr(p));
        p += 4u;
        n -= 4u;
        sh = 32u;
    }
    if (n >= 2u) {
        const uint32_t w = static_cast<uint32_t>(p[0]) | (static_cast<uint32_t>(p[1]) << 8u);
        v |= static_cast<uint64_t>(w) << sh;
        p += 2u;
        n -= 2u;
        sh += 16u;
    }
    if (n != 0u) {
        v |= static_cast<uint64_t>(*p) << sh;
    }
    return v;
}

WH3_NEON_ALWAYS_INLINE void store_u64_tail_gpr(uint8_t* p, uint64_t v, size_t n) noexcept {
    if (n >= 8u) {
        store_le64_gpr(p, v);
        return;
    }
    if (n >= 4u) {
        store_le32_gpr(p, static_cast<uint32_t>(v));
        p += 4u;
        v >>= 32u;
        n -= 4u;
    }
    if (n >= 2u) {
        p[0] = static_cast<uint8_t>(v);
        p[1] = static_cast<uint8_t>(v >> 8u);
        p += 2u;
        v >>= 16u;
        n -= 2u;
    }
    if (n != 0u) {
        *p = static_cast<uint8_t>(v);
    }
}

WH3_NEON_ALWAYS_INLINE uint8x16_t load_128_partial(const uint8_t* src, size_t strip_len, size_t off_k) noexcept {
    if (strip_len >= off_k + 16u) return neon_ld1q_u8(src + off_k);
    if (strip_len <= off_k) return vdupq_n_u8(0u);
    const size_t rem = strip_len - off_k;
    const uint64_t lo = load_u64_tail_gpr(src + off_k, rem);
    const uint64_t hi = (rem > 8u) ? load_u64_tail_gpr(src + off_k + 8u, rem - 8u) : 0u;
    return vreinterpretq_u8_u64(vcombine_u64(vcreate_u64(lo), vcreate_u64(hi)));
}

WH3_NEON_ALWAYS_INLINE void store_128_partial(uint8_t* dst, uint8x16_t v, size_t strip_len, size_t off_k) noexcept {
    if (strip_len >= off_k + 16u) {
        neon_st1q_u8(dst + off_k, v);
        return;
    }
    if (strip_len <= off_k) return;
    const size_t rem = strip_len - off_k;
    const uint64x2_t u = vreinterpretq_u64_u8(v);
    store_u64_tail_gpr(dst + off_k, vgetq_lane_u64(u, 0), rem);
    if (rem > 8u) {
        store_u64_tail_gpr(dst + off_k + 8u, vgetq_lane_u64(u, 1), rem - 8u);
    }
}

WH3_NEON_ALWAYS_INLINE Strip64 load_strip_len(const uint8_t* src, size_t strip_len) noexcept {
    if (strip_len == 64u) {
        return strip64_loadu(src);
    }
    return {
        load_128_partial(src, strip_len, 0u),
        load_128_partial(src, strip_len, 16u),
        load_128_partial(src, strip_len, 32u),
        load_128_partial(src, strip_len, 48u)
    };
}

WH3_NEON_ALWAYS_INLINE void store_strip_len(uint8_t* dst, Strip64 v, size_t strip_len) noexcept {
    if (strip_len == 64u) {
        strip64_storeu(dst, v);
        return;
    }
    store_128_partial(dst, v.v0, strip_len, 0u);
    store_128_partial(dst, v.v1, strip_len, 16u);
    store_128_partial(dst, v.v2, strip_len, 32u);
    store_128_partial(dst, v.v3, strip_len, 48u);
}

template <typename Inputs>
WH3_NEON_ALWAYS_INLINE Strip64 load_rhs_64(Inputs input_ptrs,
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
        neon_st1q_u8(dst + i, neon_xor128(neon_ld1q_u8(dst + i), neon_ld1q_u8(src + i)));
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
        neon_st1q_u8(dst + i, neon_xor128(neon_ld1q_u8(a + i), neon_ld1q_u8(b + i)));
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

    uint8x16_t r0 = neon_ld1q_u8(base + 0u * 64u);
    uint8x16_t r1 = neon_ld1q_u8(base + 1u * 64u);
    uint8x16_t r2 = neon_ld1q_u8(base + 2u * 64u);
    uint8x16_t r3 = neon_ld1q_u8(base + 3u * 64u);
    uint8x16_t r4 = neon_ld1q_u8(base + 4u * 64u);
    uint8x16_t r5 = neon_ld1q_u8(base + 5u * 64u);
    uint8x16_t r6 = neon_ld1q_u8(base + 6u * 64u);
    uint8x16_t r7 = neon_ld1q_u8(base + 7u * 64u);

    {
        uint8x16_t a, b;
        a = r0; b = r1; r0 = vbslq_u8(m55, a, vshlq_n_u8(b, 1)); r1 = vbslq_u8(m55, vshrq_n_u8(a, 1), b);
        a = r2; b = r3; r2 = vbslq_u8(m55, a, vshlq_n_u8(b, 1)); r3 = vbslq_u8(m55, vshrq_n_u8(a, 1), b);
        a = r4; b = r5; r4 = vbslq_u8(m55, a, vshlq_n_u8(b, 1)); r5 = vbslq_u8(m55, vshrq_n_u8(a, 1), b);
        a = r6; b = r7; r6 = vbslq_u8(m55, a, vshlq_n_u8(b, 1)); r7 = vbslq_u8(m55, vshrq_n_u8(a, 1), b);
    }
    {
        uint8x16_t a, b;
        a = r0; b = r2; r0 = vbslq_u8(m33, a, vshlq_n_u8(b, 2)); r2 = vbslq_u8(m33, vshrq_n_u8(a, 2), b);
        a = r1; b = r3; r1 = vbslq_u8(m33, a, vshlq_n_u8(b, 2)); r3 = vbslq_u8(m33, vshrq_n_u8(a, 2), b);
        a = r4; b = r6; r4 = vbslq_u8(m33, a, vshlq_n_u8(b, 2)); r6 = vbslq_u8(m33, vshrq_n_u8(a, 2), b);
        a = r5; b = r7; r5 = vbslq_u8(m33, a, vshlq_n_u8(b, 2)); r7 = vbslq_u8(m33, vshrq_n_u8(a, 2), b);
    }
    {
        uint8x16_t a, b;
        a = r0; b = r4; r0 = vsliq_n_u8(a, b, 4); r4 = vsriq_n_u8(b, a, 4);
        a = r1; b = r5; r1 = vsliq_n_u8(a, b, 4); r5 = vsriq_n_u8(b, a, 4);
        a = r2; b = r6; r2 = vsliq_n_u8(a, b, 4); r6 = vsriq_n_u8(b, a, 4);
        a = r3; b = r7; r3 = vsliq_n_u8(a, b, 4); r7 = vsriq_n_u8(b, a, 4);
    }

    neon_st1q_u8(base + 0u * 64u, r0);
    neon_st1q_u8(base + 1u * 64u, r1);
    neon_st1q_u8(base + 2u * 64u, r2);
    neon_st1q_u8(base + 3u * 64u, r3);
    neon_st1q_u8(base + 4u * 64u, r4);
    neon_st1q_u8(base + 5u * 64u, r5);
    neon_st1q_u8(base + 6u * 64u, r6);
    neon_st1q_u8(base + 7u * 64u, r7);
#if defined(__GNUC__) && !defined(__clang__)
    // GCC 13 interleaves butterflies and spills Q registers. Finish one
    // slice before loading the next, without a hardware fence.
    __asm__ volatile("" ::: "memory");
#endif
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

struct NeonLut32 {
    uint8x16_t lo;
    uint8x16_t hi;
};

WH3_NEON_ALWAYS_INLINE NeonLut32 neon_affine_lut32_regs(uint64_t mat) noexcept {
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

    return NeonLut32{
        neon_build_nibble_lut16(static_cast<uint8_t>(x),
                                static_cast<uint8_t>(x >> 8u),
                                static_cast<uint8_t>(x >> 16u),
                                static_cast<uint8_t>(x >> 24u)),
        neon_build_nibble_lut16(static_cast<uint8_t>(x >> 32u),
                                static_cast<uint8_t>(x >> 40u),
                                static_cast<uint8_t>(x >> 48u),
                                static_cast<uint8_t>(x >> 56u))
    };
}

// OPT-05 / WH3-OPT-3 / S7-OPT-04: 2x output-block x 4-Q (64B) register-tiled vqtbl1q_u8 panel matvec:
// 8 accum + 4 LUTs + 1 m0F + 3 temps = 16 caller-saved V-regs (0 Q-spills!).
// When UseLut32 == false, builds each 32B LUT ONCE into an L1D-hot 1,024 B B_J=16 tile (8x -> 1x LUT builds!).
// When UseLut32 == true, streams all in_blocks in a single pass reading precomputed 32B LUTs directly (0 LUT builds!).
template <bool UseLut32>
WH3_NEON_NOINLINE void neon_panel_matvec_t(uint8_t* dst_transposed,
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
    const uint8x16_t m0F = vdupq_n_u8(0x0Fu);

    if constexpr (!UseLut32) {
        // 100% register-pure LUT path (0 stack buffers, 1x LUT build per (bi, j), <= 13 Q-regs -> 0 Q-spills!)
        uint32_t bi = 0u;
        for (; bi + 1u < out_blocks; bi += 2u) {
            uint8_t* dst0 = dst_transposed + static_cast<size_t>(bi) * 512u;
            uint8_t* dst1 = dst0 + 512u;
            if (!accumulate_dst) {
                neon_zero_strips_64(dst0, 16u);
            }
            const uint64_t* row0 = gfni_blocks + static_cast<size_t>(bi) * in_blocks;
            const uint64_t* row1 = row0 + in_blocks;
            for (uint32_t j = 0u; j < in_blocks; ++j) {
                const uint64_t m0 = row0[j];
                const uint64_t m1 = row1[j];
                const uint8_t* s_base = src_transposed + static_cast<size_t>(j) * 512u;
                if (m0 != 0u && m1 != 0u) {
                    const NeonLut32 lut0 = neon_affine_lut32_regs(m0);
                    const NeonLut32 lut1 = neon_affine_lut32_regs(m1);
                    const uint8x16_t tlo0 = lut0.lo, thi0 = lut0.hi;
                    const uint8x16_t tlo1 = lut1.lo, thi1 = lut1.hi;
                    for (size_t off_b = 0u; off_b < 512u; off_b += 64u) {
                        uint8x16_t a0 = neon_ld1q_u8(dst0 + off_b + 0u);
                        uint8x16_t a1 = neon_ld1q_u8(dst0 + off_b + 16u);
                        uint8x16_t a2 = neon_ld1q_u8(dst0 + off_b + 32u);
                        uint8x16_t a3 = neon_ld1q_u8(dst0 + off_b + 48u);
                        uint8x16_t b0 = neon_ld1q_u8(dst1 + off_b + 0u);
                        uint8x16_t b1 = neon_ld1q_u8(dst1 + off_b + 16u);
                        uint8x16_t b2 = neon_ld1q_u8(dst1 + off_b + 32u);
                        uint8x16_t b3 = neon_ld1q_u8(dst1 + off_b + 48u);
                        auto step_pair = [&](uint8x16_t& aa, uint8x16_t& bb, size_t d) noexcept {
                            const uint8x16_t v  = neon_ld1q_u8(s_base + off_b + d);
                            const uint8x16_t lo = vandq_u8(v, m0F);
                            const uint8x16_t hi = vshrq_n_u8(v, 4);
                            aa = neon_xor128(aa, neon_xor128(vqtbl1q_u8(tlo0, lo), vqtbl1q_u8(thi0, hi)));
                            bb = neon_xor128(bb, neon_xor128(vqtbl1q_u8(tlo1, lo), vqtbl1q_u8(thi1, hi)));
                        };
                        step_pair(a0, b0, 0u);  step_pair(a1, b1, 16u);
                        step_pair(a2, b2, 32u); step_pair(a3, b3, 48u);
                        neon_st1q_u8(dst0 + off_b + 0u,  a0); neon_st1q_u8(dst0 + off_b + 16u, a1);
                        neon_st1q_u8(dst0 + off_b + 32u, a2); neon_st1q_u8(dst0 + off_b + 48u, a3);
                        neon_st1q_u8(dst1 + off_b + 0u,  b0); neon_st1q_u8(dst1 + off_b + 16u, b1);
                        neon_st1q_u8(dst1 + off_b + 32u, b2); neon_st1q_u8(dst1 + off_b + 48u, b3);
                    }
                } else if (m0 != 0u) {
                    const NeonLut32 lut0 = neon_affine_lut32_regs(m0);
                    const uint8x16_t tlo0 = lut0.lo, thi0 = lut0.hi;
                    for (size_t off_b = 0u; off_b < 512u; off_b += 64u) {
                        uint8x16_t a0 = neon_ld1q_u8(dst0 + off_b + 0u);
                        uint8x16_t a1 = neon_ld1q_u8(dst0 + off_b + 16u);
                        uint8x16_t a2 = neon_ld1q_u8(dst0 + off_b + 32u);
                        uint8x16_t a3 = neon_ld1q_u8(dst0 + off_b + 48u);
                        auto step_one = [&](uint8x16_t& aa, size_t d) noexcept {
                            const uint8x16_t v  = neon_ld1q_u8(s_base + off_b + d);
                            const uint8x16_t lo = vandq_u8(v, m0F);
                            const uint8x16_t hi = vshrq_n_u8(v, 4);
                            aa = neon_xor128(aa, neon_xor128(vqtbl1q_u8(tlo0, lo), vqtbl1q_u8(thi0, hi)));
                        };
                        step_one(a0, 0u); step_one(a1, 16u); step_one(a2, 32u); step_one(a3, 48u);
                        neon_st1q_u8(dst0 + off_b + 0u,  a0); neon_st1q_u8(dst0 + off_b + 16u, a1);
                        neon_st1q_u8(dst0 + off_b + 32u, a2); neon_st1q_u8(dst0 + off_b + 48u, a3);
                    }
                } else if (m1 != 0u) {
                    const NeonLut32 lut1 = neon_affine_lut32_regs(m1);
                    const uint8x16_t tlo1 = lut1.lo, thi1 = lut1.hi;
                    for (size_t off_b = 0u; off_b < 512u; off_b += 64u) {
                        uint8x16_t b0 = neon_ld1q_u8(dst1 + off_b + 0u);
                        uint8x16_t b1 = neon_ld1q_u8(dst1 + off_b + 16u);
                        uint8x16_t b2 = neon_ld1q_u8(dst1 + off_b + 32u);
                        uint8x16_t b3 = neon_ld1q_u8(dst1 + off_b + 48u);
                        auto step_one = [&](uint8x16_t& bb, size_t d) noexcept {
                            const uint8x16_t v  = neon_ld1q_u8(s_base + off_b + d);
                            const uint8x16_t lo = vandq_u8(v, m0F);
                            const uint8x16_t hi = vshrq_n_u8(v, 4);
                            bb = neon_xor128(bb, neon_xor128(vqtbl1q_u8(tlo1, lo), vqtbl1q_u8(thi1, hi)));
                        };
                        step_one(b0, 0u); step_one(b1, 16u); step_one(b2, 32u); step_one(b3, 48u);
                        neon_st1q_u8(dst1 + off_b + 0u,  b0); neon_st1q_u8(dst1 + off_b + 16u, b1);
                        neon_st1q_u8(dst1 + off_b + 32u, b2); neon_st1q_u8(dst1 + off_b + 48u, b3);
                    }
                }
            }
        }
        if (bi < out_blocks) {
            uint8_t* dst_blk = dst_transposed + static_cast<size_t>(bi) * 512u;
            if (!accumulate_dst) {
                neon_zero_strips_64(dst_blk, 8u);
            }
            const uint64_t* row_mats = gfni_blocks + static_cast<size_t>(bi) * in_blocks;
            for (uint32_t j = 0u; j < in_blocks; ++j) {
                const uint64_t m = row_mats[j];
                if (m == 0u) continue;
                const NeonLut32 lut = neon_affine_lut32_regs(m);
                const uint8x16_t tlo = lut.lo, thi = lut.hi;
                const uint8_t* s_base = src_transposed + static_cast<size_t>(j) * 512u;
                for (size_t off_b = 0u; off_b < 512u; off_b += 128u) {
                    uint8x16_t a0 = neon_ld1q_u8(dst_blk + off_b + 0u);
                    uint8x16_t a1 = neon_ld1q_u8(dst_blk + off_b + 16u);
                    uint8x16_t a2 = neon_ld1q_u8(dst_blk + off_b + 32u);
                    uint8x16_t a3 = neon_ld1q_u8(dst_blk + off_b + 48u);
                    uint8x16_t a4 = neon_ld1q_u8(dst_blk + off_b + 64u);
                    uint8x16_t a5 = neon_ld1q_u8(dst_blk + off_b + 80u);
                    uint8x16_t a6 = neon_ld1q_u8(dst_blk + off_b + 96u);
                    uint8x16_t a7 = neon_ld1q_u8(dst_blk + off_b + 112u);
                    auto step = [&](uint8x16_t& aa, size_t d) noexcept {
                        const uint8x16_t v  = neon_ld1q_u8(s_base + off_b + d);
                        const uint8x16_t lo = vandq_u8(v, m0F);
                        const uint8x16_t hi = vshrq_n_u8(v, 4);
                        aa = neon_xor128(aa, neon_xor128(vqtbl1q_u8(tlo, lo), vqtbl1q_u8(thi, hi)));
                    };
                    step(a0, 0u);  step(a1, 16u); step(a2, 32u); step(a3, 48u);
                    step(a4, 64u); step(a5, 80u); step(a6, 96u); step(a7, 112u);
                    neon_st1q_u8(dst_blk + off_b + 0u,  a0); neon_st1q_u8(dst_blk + off_b + 16u, a1);
                    neon_st1q_u8(dst_blk + off_b + 32u, a2); neon_st1q_u8(dst_blk + off_b + 48u, a3);
                    neon_st1q_u8(dst_blk + off_b + 64u, a4); neon_st1q_u8(dst_blk + off_b + 80u, a5);
                    neon_st1q_u8(dst_blk + off_b + 96u, a6); neon_st1q_u8(dst_blk + off_b + 112u, a7);
                }
            }
        }
        return;
    }

    // UseLut32 == true: 0 stack buffers, streams precomputed 32B arena LUTs directly!
    uint32_t bi = 0u;
    for (; bi + 1u < out_blocks; bi += 2u) {
        uint8_t* dst0 = dst_transposed + static_cast<size_t>(bi) * 512u;
        uint8_t* dst1 = dst0 + 512u;
        const uint64_t* row0 = gfni_blocks + static_cast<size_t>(bi) * in_blocks;
        const uint64_t* row1 = row0 + in_blocks;
        const uint8_t* lt0 = lut32 + static_cast<size_t>(bi) * in_blocks * 32u;
        const uint8_t* lt1 = lt0 + static_cast<size_t>(in_blocks) * 32u;

        for (size_t off_b = 0u; off_b < 512u; off_b += 64u) {
            uint8x16_t a0, a1, a2, a3;
            uint8x16_t b0, b1, b2, b3;
            if (accumulate_dst) {
                a0 = neon_ld1q_u8(dst0 + off_b + 0u);   a1 = neon_ld1q_u8(dst0 + off_b + 16u);
                a2 = neon_ld1q_u8(dst0 + off_b + 32u);  a3 = neon_ld1q_u8(dst0 + off_b + 48u);
                b0 = neon_ld1q_u8(dst1 + off_b + 0u);   b1 = neon_ld1q_u8(dst1 + off_b + 16u);
                b2 = neon_ld1q_u8(dst1 + off_b + 32u);  b3 = neon_ld1q_u8(dst1 + off_b + 48u);
            } else {
                const uint8x16_t z = vdupq_n_u8(0u);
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
                    const uint8x16_t tlo0 = neon_ld1q_u8(c0);
                    const uint8x16_t thi0 = neon_ld1q_u8(c0 + 16u);
                    const uint8x16_t tlo1 = neon_ld1q_u8(c1);
                    const uint8x16_t thi1 = neon_ld1q_u8(c1 + 16u);
                    auto step_pair = [&](uint8x16_t& aa, uint8x16_t& bb, size_t d) noexcept {
                        const uint8x16_t v  = neon_ld1q_u8(sb + d);
                        const uint8x16_t lo = vandq_u8(v, m0F);
                        const uint8x16_t hi = vshrq_n_u8(v, 4);
                        aa = neon_xor128(aa, neon_xor128(vqtbl1q_u8(tlo0, lo), vqtbl1q_u8(thi0, hi)));
                        bb = neon_xor128(bb, neon_xor128(vqtbl1q_u8(tlo1, lo), vqtbl1q_u8(thi1, hi)));
                    };
                    step_pair(a0, b0, 0u);  step_pair(a1, b1, 16u);
                    step_pair(a2, b2, 32u); step_pair(a3, b3, 48u);
                } else if (m0 != 0u) {
                    const uint8_t* sb = src_transposed + static_cast<size_t>(j) * 512u + off_b;
                    const uint8_t* c0 = lt0 + static_cast<size_t>(j) * 32u;
                    const uint8x16_t tlo0 = neon_ld1q_u8(c0);
                    const uint8x16_t thi0 = neon_ld1q_u8(c0 + 16u);
                    auto step_one = [&](uint8x16_t& aa, size_t d) noexcept {
                        const uint8x16_t v  = neon_ld1q_u8(sb + d);
                        const uint8x16_t lo = vandq_u8(v, m0F);
                        const uint8x16_t hi = vshrq_n_u8(v, 4);
                        aa = neon_xor128(aa, neon_xor128(vqtbl1q_u8(tlo0, lo), vqtbl1q_u8(thi0, hi)));
                    };
                    step_one(a0, 0u);  step_one(a1, 16u); step_one(a2, 32u); step_one(a3, 48u);
                } else if (m1 != 0u) {
                    const uint8_t* sb = src_transposed + static_cast<size_t>(j) * 512u + off_b;
                    const uint8_t* c1 = lt1 + static_cast<size_t>(j) * 32u;
                    const uint8x16_t tlo1 = neon_ld1q_u8(c1);
                    const uint8x16_t thi1 = neon_ld1q_u8(c1 + 16u);
                    auto step_one = [&](uint8x16_t& bb, size_t d) noexcept {
                        const uint8x16_t v  = neon_ld1q_u8(sb + d);
                        const uint8x16_t lo = vandq_u8(v, m0F);
                        const uint8x16_t hi = vshrq_n_u8(v, 4);
                        bb = neon_xor128(bb, neon_xor128(vqtbl1q_u8(tlo1, lo), vqtbl1q_u8(thi1, hi)));
                    };
                    step_one(b0, 0u);  step_one(b1, 16u); step_one(b2, 32u); step_one(b3, 48u);
                }
            }
            neon_st1q_u8(dst0 + off_b + 0u,  a0); neon_st1q_u8(dst0 + off_b + 16u, a1);
            neon_st1q_u8(dst0 + off_b + 32u, a2); neon_st1q_u8(dst0 + off_b + 48u, a3);
            neon_st1q_u8(dst1 + off_b + 0u,  b0); neon_st1q_u8(dst1 + off_b + 16u, b1);
            neon_st1q_u8(dst1 + off_b + 32u, b2); neon_st1q_u8(dst1 + off_b + 48u, b3);
        }
    }
    if (bi < out_blocks) {
        uint8_t* dst_blk = dst_transposed + static_cast<size_t>(bi) * 512u;
        const uint64_t* row_mats = gfni_blocks + static_cast<size_t>(bi) * in_blocks;
        const uint8_t* lt = lut32 + static_cast<size_t>(bi) * in_blocks * 32u;
        for (size_t off_b = 0u; off_b < 512u; off_b += 128u) {
            uint8x16_t a0, a1, a2, a3, a4, a5, a6, a7;
            if (accumulate_dst) {
                a0 = neon_ld1q_u8(dst_blk + off_b + 0u);  a1 = neon_ld1q_u8(dst_blk + off_b + 16u);
                a2 = neon_ld1q_u8(dst_blk + off_b + 32u); a3 = neon_ld1q_u8(dst_blk + off_b + 48u);
                a4 = neon_ld1q_u8(dst_blk + off_b + 64u); a5 = neon_ld1q_u8(dst_blk + off_b + 80u);
                a6 = neon_ld1q_u8(dst_blk + off_b + 96u); a7 = neon_ld1q_u8(dst_blk + off_b + 112u);
            } else {
                const uint8x16_t z = vdupq_n_u8(0u);
                a0 = z; a1 = z; a2 = z; a3 = z; a4 = z; a5 = z; a6 = z; a7 = z;
            }
            for (uint32_t j = 0u; j < in_blocks; ++j) {
                if (row_mats[j] == 0u) continue;
                const uint8_t* sb = src_transposed + static_cast<size_t>(j) * 512u + off_b;
                const uint8_t* c0 = lt + static_cast<size_t>(j) * 32u;
                const uint8x16_t tlo = neon_ld1q_u8(c0);
                const uint8x16_t thi = neon_ld1q_u8(c0 + 16u);
                auto step = [&](uint8x16_t& aa, size_t d) noexcept {
                    const uint8x16_t v  = neon_ld1q_u8(sb + d);
                    const uint8x16_t lo = vandq_u8(v, m0F);
                    const uint8x16_t hi = vshrq_n_u8(v, 4);
                    aa = neon_xor128(aa, neon_xor128(vqtbl1q_u8(tlo, lo), vqtbl1q_u8(thi, hi)));
                };
                step(a0, 0u);  step(a1, 16u); step(a2, 32u); step(a3, 48u);
                step(a4, 64u); step(a5, 80u); step(a6, 96u); step(a7, 112u);
            }
            neon_st1q_u8(dst_blk + off_b + 0u,  a0); neon_st1q_u8(dst_blk + off_b + 16u, a1);
            neon_st1q_u8(dst_blk + off_b + 32u, a2); neon_st1q_u8(dst_blk + off_b + 48u, a3);
            neon_st1q_u8(dst_blk + off_b + 64u, a4); neon_st1q_u8(dst_blk + off_b + 80u, a5);
            neon_st1q_u8(dst_blk + off_b + 96u, a6); neon_st1q_u8(dst_blk + off_b + 112u, a7);
        }
    }
}

inline void neon_panel_matvec_impl(uint8_t* dst_transposed,
                                   const uint8_t* src_transposed,
                                   const uint64_t* gfni_blocks,
                                   uint32_t out_blocks,
                                   uint32_t in_blocks,
                                   bool accumulate_dst,
                                   const uint8_t* lut32 = nullptr) noexcept {
    if (lut32 != nullptr) {
        neon_panel_matvec_t<true>(dst_transposed, src_transposed, gfni_blocks, lut32, out_blocks, in_blocks, accumulate_dst);
    } else {
        neon_panel_matvec_t<false>(dst_transposed, src_transposed, gfni_blocks, nullptr, out_blocks, in_blocks, accumulate_dst);
    }
}

WH3_NEON_NOINLINE bool neon_panel_check_zero(const uint8_t* src_transposed,
                                             const uint64_t* gfni_blocks,
                                             uint32_t out_blocks,
                                             uint32_t in_blocks) noexcept {
    const uint8x16_t m0F = vdupq_n_u8(0x0Fu);
    const uint8x16_t vz = vdupq_n_u8(0u);
    // 100% register-pure zero-LUT-stack consistency check (<= 13 Q-regs -> 0 Q-spills, -544 B stack!)
    for (uint32_t bi = 0u; bi < out_blocks; ++bi) {
        const uint64_t* row_mats = gfni_blocks + static_cast<size_t>(bi) * in_blocks;
        for (size_t off_b = 0u; off_b < 512u; off_b += 128u) {
            uint8x16_t a0 = vz, a1 = vz, a2 = vz, a3 = vz, a4 = vz, a5 = vz, a6 = vz, a7 = vz;
            for (uint32_t bj = 0u; bj < in_blocks; ++bj) {
                const uint64_t m = row_mats[bj];
                if (m == 0u) continue;
                const NeonLut32 lut = neon_affine_lut32_regs(m);
                const uint8x16_t tlo = lut.lo, thi = lut.hi;
                const uint8_t* sb = src_transposed + static_cast<size_t>(bj) * 512u + off_b;
                auto step = [&](uint8x16_t& aa, size_t d) noexcept {
                    const uint8x16_t v  = neon_ld1q_u8(sb + d);
                    const uint8x16_t lo = vandq_u8(v, m0F);
                    const uint8x16_t hi = vshrq_n_u8(v, 4);
                    aa = neon_xor128(aa, vqtbl1q_u8(tlo, lo));
                    aa = neon_xor128(aa, vqtbl1q_u8(thi, hi));
                };
                step(a0, 0u);  step(a1, 16u); step(a2, 32u); step(a3, 48u);
                step(a4, 64u); step(a5, 80u); step(a6, 96u); step(a7, 112u);
            }
            const uint8x16_t o0 = vorrq_u8(vorrq_u8(a0, a1), vorrq_u8(a2, a3));
            const uint8x16_t o1 = vorrq_u8(vorrq_u8(a4, a5), vorrq_u8(a6, a7));
            const uint64x2_t u  = vreinterpretq_u64_u8(vorrq_u8(o0, o1));
            if (vget_lane_u64(vorr_u64(vget_low_u64(u), vget_high_u64(u)), 0) != 0u) return false;
        }
    }
    return true;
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

WH3_NEON_ALWAYS_INLINE Strip64 neon_gf64_xt_strip(Strip64 x) noexcept {
    const uint64x2_t v1b = neon_const_1b();
    return {
        neon_gf64_xt_128(x.v0, v1b), neon_gf64_xt_128(x.v1, v1b),
        neon_gf64_xt_128(x.v2, v1b), neon_gf64_xt_128(x.v3, v1b)
    };
}

#if !defined(WH3_NEON_PMULL_TU)
// S7-OPT-01: 3-stage 128-bit UZP1/UZP2 .16b forward 8x8 byte transpose (12 UZP + 4 high-extracts = 16 ops).
// Transforms Strip64 (8 lanes x 8 bytes) into byte-sliced x0..x7 (byte k of all 8 lanes in xk).
inline void neon_transpose_strip64_to_8d(Strip64 a,
                                         uint8x8_t& x0, uint8x8_t& x1, uint8x8_t& x2, uint8x8_t& x3,
                                         uint8x8_t& x4, uint8x8_t& x5, uint8x8_t& x6, uint8x8_t& x7) noexcept {
    const uint8x16_t a0 = vuzp1q_u8(a.v0, a.v1), a1 = vuzp2q_u8(a.v0, a.v1);
    const uint8x16_t a2 = vuzp1q_u8(a.v2, a.v3), a3 = vuzp2q_u8(a.v2, a.v3);

    const uint8x16_t b0 = vuzp1q_u8(a0, a2), b1 = vuzp2q_u8(a0, a2);
    const uint8x16_t b2 = vuzp1q_u8(a1, a3), b3 = vuzp2q_u8(a1, a3);

    const uint8x16_t c0 = vuzp1q_u8(b0, b2);  // bytes 0 | bytes 1
    const uint8x16_t c1 = vuzp2q_u8(b0, b2);  // bytes 4 | bytes 5
    const uint8x16_t c2 = vuzp1q_u8(b1, b3);  // bytes 2 | bytes 3
    const uint8x16_t c3 = vuzp2q_u8(b1, b3);  // bytes 6 | bytes 7

    x0 = vget_low_u8(c0); x1 = vget_high_u8(c0);
    x2 = vget_low_u8(c2); x3 = vget_high_u8(c2);
    x4 = vget_low_u8(c1); x5 = vget_high_u8(c1);
    x6 = vget_low_u8(c3); x7 = vget_high_u8(c3);
#if defined(__GNUC__) || defined(__clang__)
    // Complete transpose before Pass 1 pmull so generic armv8-a+simd frees c0..c3 Q-regs (0 Q-spills).
    __asm__("" : "+w"(x0), "+w"(x1), "+w"(x2), "+w"(x3), "+w"(x4), "+w"(x5), "+w"(x6), "+w"(x7));
#endif
}

// S7-OPT-01: 3-stage 128-bit ZIP1/ZIP2 (.16b/.8h/.4s) inverse 8x8 byte transpose (4 combine + 12 ZIP = 16 ops).
// Transforms byte-sliced r0..r7 back into Strip64 (8 lanes x 8 bytes).
inline Strip64 neon_transpose_8d_to_strip64(uint8x8_t r0, uint8x8_t r1, uint8x8_t r2, uint8x8_t r3,
                                            uint8x8_t r4, uint8x8_t r5, uint8x8_t r6, uint8x8_t r7) noexcept {
    const uint8x16_t q0 = vcombine_u8(r0, r4);
    const uint8x16_t q1 = vcombine_u8(r1, r5);
    const uint8x16_t q2 = vcombine_u8(r2, r6);
    const uint8x16_t q3 = vcombine_u8(r3, r7);

    const uint16x8_t s0 = vreinterpretq_u16_u8(vzip1q_u8(q0, q1));  // L0..7[0,1]
    const uint16x8_t s1 = vreinterpretq_u16_u8(vzip2q_u8(q0, q1));  // L0..7[4,5]
    const uint16x8_t s2 = vreinterpretq_u16_u8(vzip1q_u8(q2, q3));  // L0..7[2,3]
    const uint16x8_t s3 = vreinterpretq_u16_u8(vzip2q_u8(q2, q3));  // L0..7[6,7]

    const uint32x4_t t0 = vreinterpretq_u32_u16(vzip1q_u16(s0, s2));  // L0..3[0..3]
    const uint32x4_t t1 = vreinterpretq_u32_u16(vzip2q_u16(s0, s2));  // L4..7[0..3]
    const uint32x4_t t2 = vreinterpretq_u32_u16(vzip1q_u16(s1, s3));  // L0..3[4..7]
    const uint32x4_t t3 = vreinterpretq_u32_u16(vzip2q_u16(s1, s3));  // L4..7[4..7]

    return {
        vreinterpretq_u8_u32(vzip1q_u32(t0, t2)),
        vreinterpretq_u8_u32(vzip2q_u32(t0, t2)),
        vreinterpretq_u8_u32(vzip1q_u32(t1, t3)),
        vreinterpretq_u8_u32(vzip2q_u32(t1, t3))
    };
}

// OPT-10 / S7-OPT-01: Baseline ARMv8.0-A 57-PMULL (4+4 Karatsuba) byte-sliced GF(2^64) mod 0x1B!
// Uses ONLY mandatory 8-bit `vmull_p8` (`PMULL .8H`), ZERO Crypto 64-bit `pmull .1q/.2d`,
// 3-stage 128-bit UZP/ZIP transpose (32 vs 56 ops), and D = L_hi ^ H_lo Karatsuba state reuse
// (12 vs 16 live accum D-regs across Pass 3, -4 XORs, 0 Q-spills across all 12 ARM64 targets!).
WH3_NEON_ALWAYS_INLINE void neon_mul4_bytes(poly8x8_t a0, poly8x8_t a1, poly8x8_t a2, poly8x8_t a3,
                                            poly8x8_t vC, uint8x8_t out[8]) noexcept {
    const poly8x8_t c0 = vdup_lane_p8(vC, 0);
    const poly8x8_t c1 = vdup_lane_p8(vC, 1);
    const poly8x8_t c2 = vdup_lane_p8(vC, 2);
    const poly8x8_t c3 = vdup_lane_p8(vC, 3);
    uint16x8_t du;
    uint8x8_t prev_hi;

    du = vreinterpretq_u16_p16(vmull_p8(a0, c0));
    out[0] = vmovn_u16(du); prev_hi = vshrn_n_u16(du, 8);

    du = vreinterpretq_u16_p16(neon_xor_p16(vmull_p8(a0, c1), vmull_p8(a1, c0)));
    out[1] = neon_xor8(prev_hi, vmovn_u16(du)); prev_hi = vshrn_n_u16(du, 8);

    du = vreinterpretq_u16_p16(neon_xor_p16(neon_xor_p16(vmull_p8(a0, c2), vmull_p8(a1, c1)), vmull_p8(a2, c0)));
    out[2] = neon_xor8(prev_hi, vmovn_u16(du)); prev_hi = vshrn_n_u16(du, 8);

    du = vreinterpretq_u16_p16(neon_xor_p16(neon_xor_p16(vmull_p8(a0, c3), vmull_p8(a1, c2)),
                                            neon_xor_p16(vmull_p8(a2, c1), vmull_p8(a3, c0))));
    out[3] = neon_xor8(prev_hi, vmovn_u16(du)); prev_hi = vshrn_n_u16(du, 8);

    du = vreinterpretq_u16_p16(neon_xor_p16(neon_xor_p16(vmull_p8(a1, c3), vmull_p8(a2, c2)), vmull_p8(a3, c1)));
    out[4] = neon_xor8(prev_hi, vmovn_u16(du)); prev_hi = vshrn_n_u16(du, 8);

    du = vreinterpretq_u16_p16(neon_xor_p16(vmull_p8(a2, c3), vmull_p8(a3, c2)));
    out[5] = neon_xor8(prev_hi, vmovn_u16(du)); prev_hi = vshrn_n_u16(du, 8);

    du = vreinterpretq_u16_p16(vmull_p8(a3, c3));
    out[6] = neon_xor8(prev_hi, vmovn_u16(du));
    out[7] = vshrn_n_u16(du, 8);
#if defined(__clang__)
    __asm__("" : "+w"(out[0]), "+w"(out[7]));
#elif defined(__GNUC__)
    __asm__ volatile("" : "+w"(out[0]), "+w"(out[1]), "+w"(out[2]), "+w"(out[3]),
                          "+w"(out[4]), "+w"(out[5]), "+w"(out[6]), "+w"(out[7]));
#endif
}
#endif

#if defined(WH3_NEON_PMULL_TU)
WH3_NEON_ALWAYS_INLINE uint64x2_t neon_pmull_lo_u64(uint64x2_t a, uint64x2_t b) noexcept {
#if defined(__GNUC__) || defined(__clang__)
    uint64x2_t r;
    __asm__("pmull %0.1q, %1.1d, %2.1d" : "=w"(r) : "w"(a), "w"(b));
    return r;
#else
    return vreinterpretq_u64_p128(vmull_p64(
        vgetq_lane_p64(vreinterpretq_p64_u64(a), 0),
        vgetq_lane_p64(vreinterpretq_p64_u64(b), 0)));
#endif
}

WH3_NEON_ALWAYS_INLINE uint64x2_t neon_pmull_hi_u64(uint64x2_t a, uint64x2_t b) noexcept {
#if defined(__GNUC__) || defined(__clang__)
    uint64x2_t r;
    __asm__("pmull2 %0.1q, %1.2d, %2.2d" : "=w"(r) : "w"(a), "w"(b));
    return r;
#else
    return vreinterpretq_u64_p128(vmull_high_p64(
        vreinterpretq_p64_u64(a), vreinterpretq_p64_u64(b)));
#endif
}

WH3_NEON_ALWAYS_INLINE uint64x2_t neon_pmull_reduce_pair(uint64x2_t pe, uint64x2_t po) noexcept {
    const uint64x2_t v1b   = vdupq_n_u64(0x1BULL);
    const uint64x2_t lo    = vuzp1q_u64(pe, po);
    const uint64x2_t hi    = vuzp2q_u64(pe, po);
    const uint64x2_t m1e   = neon_pmull_lo_u64(hi, v1b);
    const uint64x2_t m1o   = neon_pmull_hi_u64(hi, v1b);
    const uint64x2_t m1_lo = vuzp1q_u64(m1e, m1o);
    const uint64x2_t m1_hi = vuzp2q_u64(m1e, m1o);
    // Multiplication by the degree-4 polynomial leaves at most four
    // overflow bits per lane. Their product with 0x1B fits in one byte,
    // so one PMUL completes both lanes without another PMULL/PMULL2 pair.
    const uint64x2_t m2 = vreinterpretq_u64_p8(vmulq_p8(
        vreinterpretq_p8_u64(m1_hi), vreinterpretq_p8_u64(v1b)));
#if defined(WH3_NEON_SHA3_TU)
    return wh3_sha3_fold(lo, m1_lo, m2);
#else
    return veorq_u64(veorq_u64(lo, m1_lo), m2);
#endif
}

WH3_NEON_ALWAYS_INLINE uint64x2_t neon_pmull_mul_128(uint8x16_t a_bytes, uint64x2_t vb) noexcept {
    const uint64x2_t ua = vreinterpretq_u64_u8(a_bytes);
    const uint64x2_t pe = neon_pmull_lo_u64(ua, vb);
    const uint64x2_t po = neon_pmull_hi_u64(ua, vb);
    return neon_pmull_reduce_pair(pe, po);
}

WH3_NEON_ALWAYS_INLINE Strip64 neon_gf64_mul_strip(Strip64 a, uint64_t b) noexcept {
    const uint64x2_t vb = vdupq_n_u64(b);
    Strip64 out;
    out.v0 = vreinterpretq_u8_u64(neon_pmull_mul_128(a.v0, vb));
    out.v1 = vreinterpretq_u8_u64(neon_pmull_mul_128(a.v1, vb));
    out.v2 = vreinterpretq_u8_u64(neon_pmull_mul_128(a.v2, vb));
    out.v3 = vreinterpretq_u8_u64(neon_pmull_mul_128(a.v3, vb));
    return out;
}
#else
#if defined(__clang__)
WH3_NEON_NOINLINE
#else
WH3_NEON_ALWAYS_INLINE
#endif
Strip64 neon_gf64_mul_strip(Strip64 a, uint64_t b) noexcept {
    uint8x8_t x0, x1, x2, x3, x4, x5, x6, x7;
    neon_transpose_strip64_to_8d(a, x0, x1, x2, x3, x4, x5, x6, x7);

    const uint32_t b_lo32 = static_cast<uint32_t>(b);
    const uint32_t b_hi32 = static_cast<uint32_t>(b >> 32u);
    const uint32_t b_sm32 = b_lo32 ^ b_hi32;

    uint8x8_t R[8];
    uint8x8_t D[4];
    uint8x8_t U[8];

    // Pass 1: L = X_lo * B_lo (16 vmull_p8); keep R[0..3] = L_lo and D[0..3] = L_hi.
    {
        uint8x8_t L[8];
        neon_mul4_bytes(vreinterpret_p8_u8(x0), vreinterpret_p8_u8(x1),
                        vreinterpret_p8_u8(x2), vreinterpret_p8_u8(x3),
                        vreinterpret_p8_u64(vcreate_u64(static_cast<uint64_t>(b_lo32))), L);
        R[0] = L[0]; R[1] = L[1]; R[2] = L[2]; R[3] = L[3];
        D[0] = L[4]; D[1] = L[5]; D[2] = L[6]; D[3] = L[7];
    }

    // Form X_sum in place in x0..x3 (frees X_lo immediately).
    x0 = neon_xor8(x0, x4); x1 = neon_xor8(x1, x5);
    x2 = neon_xor8(x2, x6); x3 = neon_xor8(x3, x7);

    // Pass 2: H = X_hi * B_hi (16 vmull_p8; x4..x7 die here!).
    // D = L_hi ^ H_lo, U[4..7] = H_hi -> only 12 accum D-regs live into Pass 3.
    {
        uint8x8_t H[8];
        neon_mul4_bytes(vreinterpret_p8_u8(x4), vreinterpret_p8_u8(x5),
                        vreinterpret_p8_u8(x6), vreinterpret_p8_u8(x7),
                        vreinterpret_p8_u64(vcreate_u64(static_cast<uint64_t>(b_hi32))), H);
        D[0] = neon_xor8(D[0], H[0]); D[1] = neon_xor8(D[1], H[1]);
        D[2] = neon_xor8(D[2], H[2]); D[3] = neon_xor8(D[3], H[3]);
        U[4] = H[4]; U[5] = H[5]; U[6] = H[6]; U[7] = H[7];
    }

    // Pass 3: S = X_sum * B_sum (16 vmull_p8; x0..x3 die here!).
    // R[4..7] = R[0..3] ^ D ^ S_lo, U[0..3] = U[4..7] ^ D ^ S_hi.
    {
        uint8x8_t S[8];
        neon_mul4_bytes(vreinterpret_p8_u8(x0), vreinterpret_p8_u8(x1),
                        vreinterpret_p8_u8(x2), vreinterpret_p8_u8(x3),
                        vreinterpret_p8_u64(vcreate_u64(static_cast<uint64_t>(b_sm32))), S);
        R[4] = neon_xor8(neon_xor8(R[0], D[0]), S[0]);
        R[5] = neon_xor8(neon_xor8(R[1], D[1]), S[1]);
        R[6] = neon_xor8(neon_xor8(R[2], D[2]), S[2]);
        R[7] = neon_xor8(neon_xor8(R[3], D[3]), S[3]);
        U[0] = neon_xor8(neon_xor8(U[4], D[0]), S[4]);
        U[1] = neon_xor8(neon_xor8(U[5], D[1]), S[5]);
        U[2] = neon_xor8(neon_xor8(U[6], D[2]), S[6]);
        U[3] = neon_xor8(neon_xor8(U[7], D[3]), S[7]);
    }

    // Pass 4: Fold U[0..7] = P[8..15] mod x^64 + 0x1B (9 vmull_p8 -> 57 total!)
    const poly8x8_t v1B = vdup_n_p8(0x1Bu);
    for (int m = 0; m < 7; ++m) {
        const uint16x8_t red = vreinterpretq_u16_p16(vmull_p8(vreinterpret_p8_u8(U[m]), v1B));
        R[m]     = neon_xor8(R[m], vmovn_u16(red));
        R[m + 1] = neon_xor8(R[m + 1], vshrn_n_u16(red, 8));
    }
    {
        const uint16x8_t red  = vreinterpretq_u16_p16(vmull_p8(vreinterpret_p8_u8(U[7]), v1B));
        R[7] = neon_xor8(R[7], vmovn_u16(red));
        const uint8x8_t carry = vshrn_n_u16(red, 8);
        const uint16x8_t red2 = vreinterpretq_u16_p16(vmull_p8(vreinterpret_p8_u8(carry), v1B));
        R[0] = neon_xor8(R[0], vmovn_u16(red2));
    }

    return neon_transpose_8d_to_strip64(R[0], R[1], R[2], R[3], R[4], R[5], R[6], R[7]);
}
#endif

WH3_NEON_NOINLINE void neon_gf64_mul_64(uint8_t* dst64, const uint8_t* src64, uint64_t b) noexcept {
    strip64_storeu(dst64, neon_gf64_mul_strip(strip64_loadu(src64), b));
}

#if !defined(WH3_NEON_PMULL_TU)
WH3_NEON_NOINLINE void neon_gf64_mul_xor_64(uint8_t* dst64, const uint8_t* src64, uint64_t b) noexcept {
    const Strip64 prod = neon_gf64_mul_strip(strip64_loadu(src64), b);
    uint8_t* const dp = neon_opaque_ptr(dst64);
    strip64_storeu(dp, strip64_xor(strip64_loadu(dp), prod));
}
#endif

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
        const uint64x2_t m = neon_ld1q_u64(msgs + i);
        neon_st1q_u64(out + i, neon_siphash_2(iv0, iv1, iv2, iv3, vb, vff, m));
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
        neon_st1q_u64(out + i, neon_siphash_2(iv0, iv1, iv2, iv3, vb, vff, vm));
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
    if (rule == nullptr ||
        rule->draw_w == 0u || rule->draw_w > 24u ||
        rule->max_supp_deg == 0u || rule->max_supp_deg > 6u ||
        5u + rule->max_supp_deg * rule->draw_w > 128u ||
        rule->d0_a > rule->a || rule->d0_p > rule->p || rule->d0_a + rule->d0_p > rule->max_supp_deg ||
        rule->d1_a > rule->a || rule->d1_p > rule->p || rule->d1_a + rule->d1_p > rule->max_supp_deg ||
        rule->d2_a > rule->a || rule->d2_a > rule->max_supp_deg) {
        WH3_NEON_SCALAR_TAIL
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
    WH3_NEON_SCALAR_TAIL
    for (uint32_t t = 0u; t < 6u; ++t) th_a[t] = (a > t) ? (w_pow % static_cast<uint64_t>(a - t)) : 0u;
    WH3_NEON_SCALAR_TAIL
    for (uint32_t t = 0u; t < 6u; ++t) th_p[t] = (p > t) ? (w_pow % static_cast<uint64_t>(p - t)) : 0u;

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

WH3_NEON_NOINLINE void neon_xor_u64_words(uint64_t* dst, const uint64_t* src, uint32_t words) noexcept {
    uint32_t w = 0u;
    for (; w + 8u <= words; w += 8u) {
        uint8_t* dp = reinterpret_cast<uint8_t*>(dst + w);
        const uint8_t* sp = reinterpret_cast<const uint8_t*>(src + w);
        strip64_storeu(dp, strip64_xor(strip64_loadu(dp), strip64_loadu(sp)));
    }
    for (; w + 2u <= words; w += 2u) {
        neon_st1q_u64(dst + w, neon_xor_u64x2(neon_ld1q_u64(dst + w), neon_ld1q_u64(src + w)));
    }
    if (w < words) dst[w] ^= src[w];
}

inline void neon_xor_copy_u64_words(uint64_t* dst, const uint64_t* a, const uint64_t* b, uint32_t words) noexcept {
    uint32_t w = 0u;
    for (; w + 8u <= words; w += 8u) {
        uint8_t* dp = reinterpret_cast<uint8_t*>(dst + w);
        const uint8_t* ap = reinterpret_cast<const uint8_t*>(a + w);
        const uint8_t* bp = reinterpret_cast<const uint8_t*>(b + w);
        strip64_storeu(dp, strip64_xor(strip64_loadu(ap), strip64_loadu(bp)));
    }
    for (; w + 2u <= words; w += 2u) {
        neon_st1q_u64(dst + w, neon_xor_u64x2(neon_ld1q_u64(a + w), neon_ld1q_u64(b + w)));
    }
    if (w < words) dst[w] = a[w] ^ b[w];
}

struct NeonSlab1 {
    static constexpr uint32_t kWords = 1u;
    using Vec = uint64_t;
    static inline Vec zero() noexcept { return 0u; }
    static inline Vec load(const uint64_t* p) noexcept { return *p; }
    static inline Vec xr(Vec a, Vec b) noexcept { return a ^ b; }
    static inline void store(uint64_t* p, Vec v) noexcept { *p = v; }
};

struct NeonSlab2 {
    static constexpr uint32_t kWords = 2u;
    using Vec = uint64x2_t;
    static inline Vec zero() noexcept { return vdupq_n_u64(0u); }
    static inline Vec load(const uint64_t* p) noexcept { return neon_ld1q_u64(p); }
    static inline Vec xr(Vec a, Vec b) noexcept { return neon_xor_u64x2(a, b); }
    static inline void store(uint64_t* p, Vec v) noexcept { neon_st1q_u64(p, v); }
};

struct NeonSlab4 {
    static constexpr uint32_t kWords = 4u;
    struct Vec { uint64x2_t v0, v1; };
    static inline Vec zero() noexcept {
        const uint64x2_t z = vdupq_n_u64(0u);
        return Vec{z, z};
    }
    static inline Vec load(const uint64_t* p) noexcept {
        return Vec{neon_ld1q_u64(p), neon_ld1q_u64(p + 2u)};
    }
    static inline Vec xr(Vec a, Vec b) noexcept {
        return Vec{neon_xor_u64x2(a.v0, b.v0), neon_xor_u64x2(a.v1, b.v1)};
    }
    static inline void store(uint64_t* p, Vec v) noexcept {
        neon_st1q_u64(p, v.v0);
        neon_st1q_u64(p + 2u, v.v1);
    }
};

struct NeonSlab8 {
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
WH3_NEON_NOINLINE void neon_symbolic_f_and_h_fast(const Wh3SparseStripPlanT<ColIdx>* plan,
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
                WH3_NEON_SCALAR_TAIL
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
            WH3_NEON_SCALAR_TAIL
            for (uint32_t idx = beg; idx < end; ++idx) {
                acc = SlabOps::xr(acc, ld(pre_cols[idx]));
            }
        }
        SlabOps::store(hdst, acc);
        if (w0 == 0u && row_words > u_words) {
            WH3_NEON_SCALAR_TAIL
            for (uint32_t w = u_words; w < row_words; ++w) hrow[w] = 0u;
            const uint32_t diag_w = u_words + (m_idx >> 6u);
            if (diag_w < row_words) hrow[diag_w] = uint64_t{1u} << (m_idx & 63u);
        }
    }
}

template <typename ColIdx>
WH3_NEON_NOINLINE void neon_symbolic_f_and_h_general(const Wh3SparseStripPlanT<ColIdx>* plan,
                                                     uint64_t* F_slab, uint64_t* H_aug,
                                                     uint32_t w0, uint32_t sw,
                                                     uint32_t u_words, uint32_t row_words) noexcept {
    const uint32_t p0 = plan->p0;
    const uint32_t q  = plan->q;
    for (uint32_t step = 0u; step < p0; ++step) {
        const ColIdx piv_col = plan->C[step];
        const uint32_t row = static_cast<uint32_t>(plan->O[step]);
        const ColIdx* rcols = nullptr;
        uint32_t rlen = 0u;
        neon_get_plan_row(*plan, row, &rcols, &rlen);
        uint64_t* dst = F_slab + static_cast<size_t>(piv_col) * sw;
        const uint32_t non_piv = (rlen > 0u) ? (rlen - 1u) : 0u;
        if (non_piv == 0u) {
            WH3_NEON_SCALAR_TAIL
            for (uint32_t w = 0u; w < sw; ++w) dst[w] = 0u;
        } else {
            const uint64_t* src0 = F_slab + static_cast<size_t>(rcols[0]) * sw;
            WH3_NEON_SCALAR_TAIL
            for (uint32_t w = 0u; w < sw; ++w) dst[w] = src0[w];
            for (uint32_t t = 1u; t < non_piv; ++t) {
                neon_xor_u64_words(dst, F_slab + static_cast<size_t>(rcols[t]) * sw, sw);
            }
        }
    }
    for (uint32_t m_idx = 0u; m_idx < q; ++m_idx) {
        const uint32_t row = static_cast<uint32_t>(plan->O[p0 + m_idx]);
        const ColIdx* rcols = nullptr;
        uint32_t rlen = 0u;
        neon_get_plan_row(*plan, row, &rcols, &rlen);
        uint64_t* hrow = H_aug + static_cast<size_t>(m_idx) * row_words;
        uint64_t* hdst = hrow + w0;
        if (rlen == 0u) {
            WH3_NEON_SCALAR_TAIL
            for (uint32_t w = 0u; w < sw; ++w) hdst[w] = 0u;
        } else {
            const uint64_t* src0 = F_slab + static_cast<size_t>(rcols[0]) * sw;
            WH3_NEON_SCALAR_TAIL
            for (uint32_t w = 0u; w < sw; ++w) hdst[w] = src0[w];
            for (uint32_t t = 1u; t < rlen; ++t) {
                neon_xor_u64_words(hdst, F_slab + static_cast<size_t>(rcols[t]) * sw, sw);
            }
        }
        if (w0 == 0u && row_words > u_words) {
            WH3_NEON_SCALAR_TAIL
            for (uint32_t w = u_words; w < row_words; ++w) hrow[w] = 0u;
            const uint32_t diag_w = u_words + (m_idx >> 6u);
            if (diag_w < row_words) hrow[diag_w] = uint64_t{1u} << (m_idx & 63u);
        }
    }
}

template <typename ColIdx>
void neon_symbolic_f_and_h_impl(const Wh3SparseStripPlanT<ColIdx>* plan,
                                uint64_t* F_slab, uint64_t* H_aug,
                                uint32_t w0, uint32_t sw,
                                uint32_t u_words, uint32_t row_words) noexcept {
    if (plan->max_supp_deg == 5u || plan->max_supp_deg == 6u) {
        if (plan->max_supp_deg == 5u) {
            if (sw == 8u) { neon_symbolic_f_and_h_fast<ColIdx, NeonSlab8, 5u>(plan, F_slab, H_aug, w0, u_words, row_words); return; }
            if (sw == 4u) { neon_symbolic_f_and_h_fast<ColIdx, NeonSlab4, 5u>(plan, F_slab, H_aug, w0, u_words, row_words); return; }
            if (sw == 2u) { neon_symbolic_f_and_h_fast<ColIdx, NeonSlab2, 5u>(plan, F_slab, H_aug, w0, u_words, row_words); return; }
            if (sw == 1u) { neon_symbolic_f_and_h_fast<ColIdx, NeonSlab1, 5u>(plan, F_slab, H_aug, w0, u_words, row_words); return; }
        } else {
            if (sw == 8u) { neon_symbolic_f_and_h_fast<ColIdx, NeonSlab8, 6u>(plan, F_slab, H_aug, w0, u_words, row_words); return; }
            if (sw == 4u) { neon_symbolic_f_and_h_fast<ColIdx, NeonSlab4, 6u>(plan, F_slab, H_aug, w0, u_words, row_words); return; }
            if (sw == 2u) { neon_symbolic_f_and_h_fast<ColIdx, NeonSlab2, 6u>(plan, F_slab, H_aug, w0, u_words, row_words); return; }
            if (sw == 1u) { neon_symbolic_f_and_h_fast<ColIdx, NeonSlab1, 6u>(plan, F_slab, H_aug, w0, u_words, row_words); return; }
        }
    }
    neon_symbolic_f_and_h_general<ColIdx>(plan, F_slab, H_aug, w0, sw, u_words, row_words);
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
    if (is_piv != nullptr && u > 0u) std::memset(is_piv, 0, u);
    if (q == 0u || u == 0u || tbl_max_entries < 2u || m4ri_tbl == nullptr) return 0u;
    uint32_t max_k = 1u;
#if defined(WH3_NEON_SHA3_TU)
    // Apple Silicon (128 KiB L1d) & Neoverse-V2 (64 KiB L1d) comfortably fit 256 x 64B = 16 KiB M4RI tables.
    // On Cortex-A53 / Cortex-A72 (Pi 3 / Zero 2 W / Pi 4, 32 KiB L1d) and Cortex-A76 (Pi 5), cap at 128 x 64B = 8 KiB!
    if (tbl_max_entries >= 256u && q >= 512u) max_k = 8u;
    else if (tbl_max_entries >= 128u && q >= 192u) max_k = 7u;
#else
    if (tbl_max_entries >= 128u && q >= 192u) max_k = 7u;
#endif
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
        // S6-OPT-04: All entries strictly left of col are zero in rows >= rank_r,
        // so words < (col >> 6) are unaffected by pivoting/elimination in this block.
        const uint32_t w_start = col >> 6u;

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
                    WH3_NEON_SCALAR_TAIL
                    for (uint32_t r = rank_r; r < q; ++r) {
                        const uint64_t wv = H_aug[static_cast<size_t>(r) * row_words + cw] & same_word_mask;
                        if (parity64_fast(wv) != 0u) { piv = r; break; }
                    }
                } else {
                    WH3_NEON_SCALAR_TAIL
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
        uint32_t cws[8], css[8];
        const uint32_t nb = (blk_cnt <= 8u) ? blk_cnt : 8u;
        if (!contig) {
            WH3_NEON_SCALAR_TAIL
            for (uint32_t b = 0u; b < nb; ++b) { cws[b] = blk_cols[b] >> 6u; css[b] = blk_cols[b] & 63u; }
        }

        if (blk_cnt >= 7u && rem_w > 8u) {
            // OPT-09: L1D-pinned right-to-left 8-word (64B) chunked sweep for k=7/8
            // (256 x 64B = 16 KiB <= L1D; pivot bits in left words survive until the final chunk).
            for (uint32_t w_end = row_words; w_end > w_start; ) {
                const uint32_t chunk_w = ((w_end - w_start) >= 8u) ? 8u : (w_end - w_start);
                const uint32_t w_off = w_end - chunk_w;
                w_end = w_off;

                if (chunk_w == 8u) {
                    uint8_t* tbl_b = reinterpret_cast<uint8_t*>(m4ri_tbl);
                    const uint8_t* piv_ptrs[8];
                    WH3_NEON_SCALAR_TAIL
                    for (uint32_t b = 0u; b < blk_cnt; ++b) {
                        piv_ptrs[b] = reinterpret_cast<const uint8_t*>(
                            H_aug + static_cast<size_t>(blk_row_start + b) * row_words + w_off);
                    }
                    Strip64 cur_v = strip64_zero();
                    strip64_storeu(tbl_b, cur_v);
                    for (uint32_t idx = 1u; idx < tbl_sz; ++idx) {
                        const uint32_t cur_g = idx ^ (idx >> 1u);
                        const uint32_t bit = ctz64_fast(idx);
                        cur_v = strip64_xor(cur_v, strip64_loadu(piv_ptrs[bit]));
                        strip64_storeu(tbl_b + static_cast<size_t>(cur_g) * 64u, cur_v);
                    }
                    auto sweep_chunk8 = [&](uint32_t r_beg, uint32_t r_end) noexcept {
                        if (contig) {
                            for (uint32_t r = r_beg; r < r_end; ++r) {
                                uint64_t* rr = H_aug + static_cast<size_t>(r) * row_words;
                                const uint32_t nib = static_cast<uint32_t>((rr[cw0] >> cs0) & kmask);
                                if (nib != 0u) {
                                    uint8_t* dp = reinterpret_cast<uint8_t*>(rr + w_off);
                                    strip64_storeu(dp, strip64_xor(strip64_loadu(dp),
                                                                   strip64_loadu(tbl_b + static_cast<size_t>(nib) * 64u)));
                                }
                            }
                        } else {
                            for (uint32_t r = r_beg; r < r_end; ++r) {
                                uint64_t* rr = H_aug + static_cast<size_t>(r) * row_words;
                                uint32_t nib = 0u;
                                WH3_NEON_SCALAR_TAIL
                                for (uint32_t b = 0u; b < nb; ++b) nib |= static_cast<uint32_t>((rr[cws[b]] >> css[b]) & 1u) << b;
                                if (nib != 0u) {
                                    uint8_t* dp = reinterpret_cast<uint8_t*>(rr + w_off);
                                    strip64_storeu(dp, strip64_xor(strip64_loadu(dp),
                                                                   strip64_loadu(tbl_b + static_cast<size_t>(nib) * 64u)));
                                }
                            }
                        }
                    };
                    sweep_chunk8(0u, blk_row_start);
                    sweep_chunk8(blk_row_end, q);
                } else {
                    WH3_NEON_SCALAR_TAIL
                    for (uint32_t w = 0u; w < chunk_w; ++w) m4ri_tbl[w] = 0u;
                    uint32_t prev_g = 0u;
                    for (uint32_t idx = 1u; idx < tbl_sz; ++idx) {
                        const uint32_t cur_g = idx ^ (idx >> 1u);
                        const uint32_t bit = ctz64_fast(idx);
                        neon_xor_copy_u64_words(m4ri_tbl + static_cast<size_t>(cur_g) * chunk_w,
                                                m4ri_tbl + static_cast<size_t>(prev_g) * chunk_w,
                                                H_aug + static_cast<size_t>(blk_row_start + bit) * row_words + w_off,
                                                chunk_w);
                        prev_g = cur_g;
                    }
                    auto sweep_chunk = [&](uint32_t r_beg, uint32_t r_end) noexcept {
                        if (contig) {
                            for (uint32_t r = r_beg; r < r_end; ++r) {
                                uint64_t* rr = H_aug + static_cast<size_t>(r) * row_words;
                                const uint32_t nib = static_cast<uint32_t>((rr[cw0] >> cs0) & kmask);
                                if (nib != 0u) neon_xor_u64_words(rr + w_off, m4ri_tbl + static_cast<size_t>(nib) * chunk_w, chunk_w);
                            }
                        } else {
                            for (uint32_t r = r_beg; r < r_end; ++r) {
                                uint64_t* rr = H_aug + static_cast<size_t>(r) * row_words;
                                uint32_t nib = 0u;
                                WH3_NEON_SCALAR_TAIL
                                for (uint32_t b = 0u; b < nb; ++b) nib |= static_cast<uint32_t>((rr[cws[b]] >> css[b]) & 1u) << b;
                                if (nib != 0u) neon_xor_u64_words(rr + w_off, m4ri_tbl + static_cast<size_t>(nib) * chunk_w, chunk_w);
                            }
                        }
                    };
                    sweep_chunk(0u, blk_row_start);
                    sweep_chunk(blk_row_end, q);
                }
            }
        } else {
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
            auto sweep_range = [&](uint32_t r_beg, uint32_t r_end) noexcept {
                if (contig) {
                    for (uint32_t r = r_beg; r < r_end; ++r) {
                        uint64_t* rr = H_aug + static_cast<size_t>(r) * row_words;
                        const uint32_t nib = static_cast<uint32_t>((rr[cw0] >> cs0) & kmask);
                        if (nib != 0u) neon_xor_u64_words(rr + w_start, m4ri_tbl + static_cast<size_t>(nib) * rem_w, rem_w);
                    }
                } else {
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
        return neon_ld1q_u8(reinterpret_cast<const uint8_t*>(p));
    };
    auto st128 = [](Wh3Tag96* p, uint8x16_t v) noexcept {
        neon_st1q_u8(reinterpret_cast<uint8_t*>(p), v);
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
            uint8_t* const slot0 = y_buf + static_cast<size_t>(start) * 64u;
            strip64_storeu(slot0, acc);
            neon_gf64_mul_64(slot0, slot0, ch.p_theta_inv);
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
            acc = strip64_xor(acc, neon_gf64_xt_strip(bacc));
        }
        err_or = strip64_or(err_or, acc);
    }
    return strip64_is_zero(err_or);
}

WH3_NEON_NOINLINE bool neon_execute_pencil_64_panels_impl(const Wh3PencilSchedule* sched,
                                                          const Wh3PencilGfniPanels* panels,
                                                          const uint64_t* orig_A, const uint64_t* orig_B,
                                                          const uint8_t* rhs_h_x64, uint8_t* out_x_f_x64,
                                                          uint8_t* scratch64, uint8_t* x_transposed_out,
                                                          const uint8_t* pencil_lut32 = nullptr) noexcept {
    if (panels == nullptr || panels->valid == 0u || sched->f_cols == 0u) {
        const bool ok = neon_execute_pencil_64(sched, orig_A, orig_B, rhs_h_x64, out_x_f_x64, scratch64);
        if (ok && x_transposed_out != nullptr && sched->f_cols > 0u) {
            const uint32_t f_blk = (sched->f_cols + 7u) / 8u;
            neon_copy_strips_64(x_transposed_out, out_x_f_x64, sched->f_cols);
            if (sched->f_cols < f_blk * 8u) {
                neon_zero_strips_64(x_transposed_out + static_cast<size_t>(sched->f_cols) * 64u,
                                    f_blk * 8u - sched->f_cols);
            }
            neon_transpose_8x64_blocks(x_transposed_out, f_blk);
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
        neon_panel_matvec_impl(y_buf, r_cur, panels->L_core_gfni, m_blk, h_blk, false, l_lut);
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
            uint8_t* const slot0 = y_buf + static_cast<size_t>(start) * 64u;
            strip64_storeu(slot0, acc);
            neon_gf64_mul_64(slot0, slot0, ch.p_theta_inv);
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
                Strip64 next_u = strip64_xor(strip64_loadu(slot_j), neon_gf64_xt_strip(u_cur));
                if (((dep_mask >> (start + j)) & 1u) != 0u) next_u = strip64_xor(next_u, u_last);
                strip64_storeu(slot_j, u_cur);
                u_cur = next_u;
            }
            strip64_storeu(y_buf + static_cast<size_t>(start) * 64u, u_cur);
        }

        if (m < m_blk * 8u) neon_zero_strips_64(y_buf + static_cast<size_t>(m) * 64u, m_blk * 8u - m);
        neon_transpose_8x64_blocks(y_buf, m_blk);
        neon_panel_matvec_impl(x_tmp, y_buf, panels->W_core_gfni, f_blk, m_blk, false, w_lut);

        if (num_rec == 0u) {
            if (!(m == h && f == h)) {
                neon_panel_matvec_impl(r_cur, x_tmp, panels->orig_A_gfni, h_blk, f_blk, false, a_lut);
                neon_panel_matvec_impl(y_buf, x_tmp, panels->orig_B_gfni, h_blk, f_blk, false, b_lut);
                neon_transpose_8x64_blocks(r_cur, h_blk);
                neon_transpose_8x64_blocks(y_buf, h_blk);
                Strip64 err_or = strip64_zero();
                for (uint32_t r = 0u; r < h; ++r) {
                    const Strip64 vr = strip64_loadu(rhs_h_x64 + static_cast<size_t>(r) * 64u);
                    const Strip64 va = strip64_loadu(r_cur + static_cast<size_t>(r) * 64u);
                    const Strip64 vb = neon_gf64_xt_strip(strip64_loadu(y_buf + static_cast<size_t>(r) * 64u));
                    err_or = strip64_or(err_or, strip64_xor(vr, strip64_xor(va, vb)));
                }
                if (!strip64_is_zero(err_or)) return false;
            }
            if (x_transposed_out != nullptr) neon_copy_strips_64(x_transposed_out, x_tmp, static_cast<size_t>(f_blk) * 8u);
            neon_transpose_8x64_blocks(x_tmp, f_blk);
            neon_copy_strips_64(out_x_f_x64, x_tmp, f);
            return true;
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

    if (m + num_rec == h && f == h) {
        if (x_transposed_out != nullptr) {
            neon_copy_strips_64(x_transposed_out, out_x_f_x64, f);
            if (f < f_blk * 8u) neon_zero_strips_64(x_transposed_out + static_cast<size_t>(f) * 64u, f_blk * 8u - f);
            neon_transpose_8x64_blocks(x_transposed_out, f_blk);
        }
        return true;
    }
    neon_copy_strips_64(x_tmp, out_x_f_x64, f);
    if (f < f_blk * 8u) neon_zero_strips_64(x_tmp + static_cast<size_t>(f) * 64u, f_blk * 8u - f);
    neon_transpose_8x64_blocks(x_tmp, f_blk);
    neon_panel_matvec_impl(r_cur, x_tmp, panels->orig_A_gfni, h_blk, f_blk, false, a_lut);
    neon_panel_matvec_impl(y_buf, x_tmp, panels->orig_B_gfni, h_blk, f_blk, false, b_lut);
    neon_transpose_8x64_blocks(r_cur, h_blk);
    neon_transpose_8x64_blocks(y_buf, h_blk);
    Strip64 err_or = strip64_zero();
    for (uint32_t r = 0u; r < h; ++r) {
        const Strip64 vr = strip64_loadu(rhs_h_x64 + static_cast<size_t>(r) * 64u);
        const Strip64 va = strip64_loadu(r_cur + static_cast<size_t>(r) * 64u);
        const Strip64 vb = neon_gf64_xt_strip(strip64_loadu(y_buf + static_cast<size_t>(r) * 64u));
        err_or = strip64_or(err_or, strip64_xor(vr, strip64_xor(va, vb)));
    }
    if (!strip64_is_zero(err_or)) return false;
    if (x_transposed_out != nullptr) neon_copy_strips_64(x_transposed_out, x_tmp, static_cast<size_t>(f_blk) * 8u);
    return true;
}

bool neon_execute_pencil_64_panels(const Wh3PencilSchedule* sched,
                                   const Wh3PencilGfniPanels* panels,
                                   const uint64_t* orig_A, const uint64_t* orig_B,
                                   const uint8_t* rhs_h_x64, uint8_t* out_x_f_x64,
                                   uint8_t* scratch64) noexcept {
    return neon_execute_pencil_64_panels_impl(sched, panels, orig_A, orig_B, rhs_h_x64, out_x_f_x64, scratch64, nullptr, nullptr);
}

// ============================================================================
// 6. Whole-Strip 64B Payload Solver & Batched 5/6-Way Emitter (u16 & u32)
// ============================================================================

// The pivot tape gathers input packets in peel order. Stay within the
// current run: the next O entry may be a precode row with no input slot.
template <typename ColIdx, typename Inputs>
WH3_NEON_ALWAYS_INLINE void neon_prefetch_input(Inputs input_ptrs,
                                                const ColIdx* order, uint32_t step,
                                                uint32_t end_step, size_t off) noexcept {
#if defined(__GNUC__) || defined(__clang__)
    constexpr uint32_t distance = 12u;
    if (end_step - step > distance) {
        const uint8_t* future = input_ptrs[order[step + distance]];
        if (future != nullptr) __builtin_prefetch(future + off, 0, 3);
    }
#else
    (void)input_ptrs; (void)order; (void)step; (void)end_step; (void)off;
#endif
}


#include "wh3_strip64_unpeel.hpp"

template <typename ColIdx, typename Inputs>
void neon_run_sparse_pivots(const Wh3SparseStripPlanT<ColIdx>& plan,
                            Inputs input_ptrs,
                            size_t off, size_t strip_len,
                            uint8_t* WH3_RESTRICT d_stripe, uint8_t* buckets_opt,
                            bool in_l3_repeel = false) noexcept {
    const uint32_t p0 = plan.p0, pkt_count = plan.pkt_count;
    // Staged strips already stream at cache-line stride. Sampling the first
    // pair is only a prefetch hint: all loads still follow the pivot order,
    // even if just these two packet addresses happen to be adjacent.
    const bool gather = pkt_count >= 2u &&
        reinterpret_cast<uintptr_t>(input_ptrs[1]) -
        reinterpret_cast<uintptr_t>(input_ptrs[0]) != 64u;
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
                    if (gather) neon_prefetch_input(input_ptrs, O, step, end_step, off);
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
                if (gather) neon_prefetch_input(input_ptrs, O, step, end_step, off);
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
                    if (gather) neon_prefetch_input(input_ptrs, O, step, end_step, off);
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
                if (gather) neon_prefetch_input(input_ptrs, O, step, end_step, off);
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

template <typename ColIdx, typename Inputs>
bool neon_solve_strip_64_impl(const Wh3SparseStripPlanT<ColIdx>* plan,
                              Inputs input_ptrs, size_t off, size_t strip_len,
                              uint8_t* d_stripe, uint8_t* w_buf,
                              uint8_t* shared_stage, uint8_t* ab_buf) noexcept {
    if (strip_len > 64u || (strip_len & 7u) != 0u) return false;
    const uint32_t p0 = plan->p0, u = plan->u, q = plan->q, h = plan->h, h2_blk = plan->h2_blk;
    const bool reidx = (plan->reindexed_d_stripe != 0u);
    uint8_t* const d_piv_base = d_stripe + static_cast<size_t>(p0) * 64u;
    // P2-OPT-03 (S6-OPT-01): Write transposed W directly into d_stripe[p0..p0+r_blk*8)
    // whenever reindexed and either rank_r is 8-row aligned or caller aliased w_buf == d_piv_base.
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
            for (uint32_t r = 0u; r < 8u; ++r) {
                strip64_storeu(dp + static_cast<size_t>(r) * 64u,
                               load_rhs_64(input_ptrs, plan->pkt_count, base_r + r, off, strip_len));
            }
            neon_transpose_8x64_inline(neon_opaque_ptr(dp));
        }
        const uint8_t* cz_lut = plan->R_lut32;
        const uint8_t* cw_lut = (cz_lut != nullptr)
            ? (cz_lut + static_cast<size_t>(h2_blk) * k_blk * 32u)
            : nullptr;
        if (plan->r_blk > 0u) {
            neon_panel_matvec_impl(w_dst, shared_stage, plan->composed_W_panels, plan->r_blk, k_blk, false, cw_lut);
        }
        neon_panel_matvec_impl(ab_buf, shared_stage, plan->composed_Z_panels, h2_blk, k_blk, false, cz_lut);
        neon_transpose_8x64_blocks(ab_buf, h2_blk);
    } else {
        if (!plan->group_four) {
            if (reidx) {
                if (plan->n > p0) neon_zero_strips_64(d_stripe + static_cast<size_t>(p0) * 64u, plan->n - p0);
            } else {
                for (uint32_t i = 0u; i < u; ++i) strip64_storeu(d_stripe + static_cast<size_t>(plan->C[p0 + i]) * 64u, strip64_zero());
            }

            const size_t m3_padded = static_cast<size_t>(plan->m3_blk) * 8u;
            neon_zero_strips_64(shared_stage, m3_padded);
            neon_run_sparse_pivots(*plan, input_ptrs, off, strip_len, d_stripe, shared_stage);
        }
        neon_transpose_8x64_blocks(shared_stage, plan->m3_blk);
        neon_panel_matvec_impl(ab_buf, shared_stage, plan->R_panels, h2_blk, plan->m3_blk, false, plan->R_lut32);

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
                if (!neon_panel_check_zero(shared_stage, plan->Q_bot_panels, plan->chk_blk, plan->q_blk)) {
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
                neon_panel_matvec_impl(w_dst, shared_stage, plan->Q_top_panels, plan->r_blk, plan->q_blk, false);
            }
        } else if ((plan->group_four == 0u) && reidx && strip_len == 64u &&
                   plan->checks_only == 0u && plan->out_proj == nullptr && plan->u > 0u &&
                   ((plan->pad_reidx & WH3_STRIP_FLAG_UNPEEL_MASK) != 0u) &&
                   plan->has_piv4_tape()) {
            strip64_unpeel_inplace_backward(*plan, d_stripe);
        }

        if (plan->r_blk > 0u) neon_panel_matvec_impl(ab_buf, w_dst, plan->U_p_panels, h2_blk, plan->r_blk, true);
        neon_transpose_8x64_blocks(ab_buf, h2_blk);
    }

    uint8_t* rh_buf = ab_buf;
    uint8_t* if_buf = ab_buf + static_cast<size_t>(h) * 64u;
    for (uint32_t r = 0u; r < h; ++r) {
        const Strip64 ra = strip64_loadu(rh_buf + static_cast<size_t>(r) * 64u);
        const Strip64 rb = strip64_loadu(if_buf + static_cast<size_t>(r) * 64u);
        strip64_storeu(rh_buf + static_cast<size_t>(r) * 64u, strip64_xor(ra, neon_gf64_xt_strip(rb)));
    }

    uint8_t* x_out_buf = (plan->out_proj == nullptr && reidx && !w_overlaps_x) ? (d_stripe + static_cast<size_t>(p0 + plan->rank_r) * 64u) : if_buf;
    uint8_t* x_t_keep  = ((plan->rank_r > 0u || plan->out_proj != nullptr) && plan->free_f > 0u) ? shared_stage : nullptr;
    if (!neon_execute_pencil_64_panels_impl(plan->pencil, plan->pencil_panels,
                                            plan->orig_A, plan->orig_B, rh_buf, x_out_buf,
                                            shared_stage, x_t_keep, plan->pencil_lut32)) {
        return false;
    }
    if (plan->checks_only != 0u) [[unlikely]] return true;
    if (const Wh3OutputProjPlan* proj = plan->out_proj; proj != nullptr) {
        if (!proj->folded && plan->rank_r > 0u && plan->free_f > 0u) {
            neon_panel_matvec_impl(w_dst, x_t_keep, plan->Y_panels, plan->r_blk, plan->f_blk, true, plan->Y_lut32);
        }
        if (plan->r_blk > 0u) {
            neon_panel_matvec_impl(ab_buf, w_dst, proj->M_p_panels, proj->m_blk, plan->r_blk, false, proj->M_p_lut32);
            if (plan->f_blk > 0u) {
                neon_panel_matvec_impl(ab_buf, x_t_keep, proj->M_f_panels, proj->m_blk, plan->f_blk, true, proj->M_f_lut32);
            }
        } else if (plan->f_blk > 0u) {
            neon_panel_matvec_impl(ab_buf, x_t_keep, proj->M_f_panels, proj->m_blk, plan->f_blk, false, proj->M_f_lut32);
        } else {
            for (uint32_t zi = 0u; zi < proj->m_blk * 8u; ++zi) {
                strip64_storeu(ab_buf + static_cast<size_t>(zi) * 64u, strip64_zero());
            }
        }
        neon_transpose_8x64_blocks(ab_buf, proj->m_blk);
        neon_copy_strips_64(d_piv_base, ab_buf, proj->m_rows);
        strip64_storeu(d_piv_base + static_cast<size_t>(proj->m_rows) * 64u, strip64_zero());
        return true;
    }

    if (plan->rank_r > 0u) {
        if (plan->free_f > 0u) {
            neon_panel_matvec_impl(w_dst, x_t_keep, plan->Y_panels, plan->r_blk, plan->f_blk, true, plan->Y_lut32);
        }
        neon_transpose_8x64_blocks(w_dst, plan->r_blk);
    }

    if (reidx) {
        if (!direct_w && plan->rank_r > 0u) {
            neon_copy_strips_64(d_piv_base, w_buf, plan->rank_r);
        }
        if (w_overlaps_x && plan->free_f > 0u) {
            neon_copy_strips_64(d_stripe + static_cast<size_t>(p0 + plan->rank_r) * 64u, if_buf, plan->free_f);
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
            neon_run_sparse_pivots(*plan, input_ptrs, off, strip_len, d_stripe, nullptr, true);
            return true;
        }
        neon_run_sparse_pivots(*plan, input_ptrs, off, strip_len, d_stripe, nullptr);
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
bool neon_solve_strip_64_schur_y_impl(const Wh3SparseStripPlanT<ColIdx>* plan,
                              Inputs input_ptrs, size_t off, size_t strip_len,
                              uint8_t* d_stripe, uint8_t* w_buf,
                              uint8_t* shared_stage, uint8_t* ab_buf) noexcept {
    if (strip_len > 64u || (strip_len & 7u) != 0u) return false;
    const uint32_t p0 = plan->p0, u = plan->u, q = plan->q, h = plan->h, h2_blk = plan->h2_blk;
    const bool reidx = (plan->reindexed_d_stripe != 0u);
    uint8_t* const d_piv_base = d_stripe + static_cast<size_t>(p0) * 64u;
    // P2-OPT-03 (S6-OPT-01): Write transposed W directly into d_stripe[p0..p0+r_blk*8)
    // whenever reindexed and either rank_r is 8-row aligned or caller aliased w_buf == d_piv_base.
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
            for (uint32_t r = 0u; r < 8u; ++r) {
                strip64_storeu(dp + static_cast<size_t>(r) * 64u,
                               load_rhs_64(input_ptrs, plan->pkt_count, base_r + r, off, strip_len));
            }
            neon_transpose_8x64_inline(neon_opaque_ptr(dp));
        }
        const uint8_t* cz_lut = plan->R_lut32;
        const uint8_t* cw_lut = (cz_lut != nullptr)
            ? (cz_lut + static_cast<size_t>(h2_blk) * k_blk * 32u)
            : nullptr;
        if (plan->r_blk > 0u) {
            neon_panel_matvec_impl(w_dst, shared_stage, plan->composed_W_panels, plan->r_blk, k_blk, false, cw_lut);
        }
        neon_panel_matvec_impl(ab_buf, shared_stage, plan->composed_Z_panels, h2_blk, k_blk, false, cz_lut);
        neon_transpose_8x64_blocks(ab_buf, h2_blk);
    } else {
        if (!plan->group_four) {
            const size_t m3_padded = static_cast<size_t>(plan->m3_blk) * 8u;
            neon_zero_strips_64(shared_stage, m3_padded);
            if (schur_y) {
                if (plan->n > p0) neon_zero_strips_64(y_stripe + static_cast<size_t>(p0) * 64u, plan->n - p0);
                if (plan->rank_r + plan->free_f < u && plan->n > p0) {
                    neon_zero_strips_64(d_stripe + static_cast<size_t>(p0) * 64u, plan->n - p0);
                }
                strip64_schur_pass1_pregathered(*plan, d_stripe, y_stripe, shared_stage);
            } else {
                if (reidx) {
                    if (plan->n > p0) neon_zero_strips_64(d_stripe + static_cast<size_t>(p0) * 64u, plan->n - p0);
                } else {
                    for (uint32_t i = 0u; i < u; ++i) strip64_storeu(d_stripe + static_cast<size_t>(plan->C[p0 + i]) * 64u, strip64_zero());
                }
                neon_run_sparse_pivots(*plan, input_ptrs, off, strip_len, d_stripe, shared_stage);
            }
        }
        neon_transpose_8x64_blocks(shared_stage, plan->m3_blk);
        neon_panel_matvec_impl(ab_buf, shared_stage, plan->R_panels, h2_blk, plan->m3_blk, false, plan->R_lut32);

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
                } else {
                    const ColIdx* rcols = nullptr;
                    uint32_t rlen = 0u;
                    neon_get_plan_row(*plan, row, &rcols, &rlen);
                    for (uint32_t t = 0u; t < rlen; ++t) {
                        acc = strip64_xor(acc, strip64_loadu(p1_stripe + static_cast<size_t>(rcols[t]) * 64u));
                    }
                }
                strip64_storeu(shared_stage + static_cast<size_t>(m_idx) * 64u, acc);
            }
            if (q < e_padded) neon_zero_strips_64(shared_stage + static_cast<size_t>(q) * 64u, e_padded - q);
            neon_transpose_8x64_blocks(shared_stage, plan->q_blk);
            if (plan->q_chk > 0u) {
                if (!neon_panel_check_zero(shared_stage, plan->Q_bot_panels, plan->chk_blk, plan->q_blk)) {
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
                neon_panel_matvec_impl(w_dst, shared_stage, plan->Q_top_panels, plan->r_blk, plan->q_blk, false);
            }
        } else if (!schur_y && (plan->group_four == 0u) && reidx && strip_len == 64u &&
                   plan->checks_only == 0u && plan->out_proj == nullptr && plan->u > 0u &&
                   ((plan->pad_reidx & WH3_STRIP_FLAG_UNPEEL_MASK) != 0u) &&
                   plan->has_piv4_tape()) {
            strip64_unpeel_inplace_backward(*plan, d_stripe);
        }

        if (plan->r_blk > 0u) neon_panel_matvec_impl(ab_buf, w_dst, plan->U_p_panels, h2_blk, plan->r_blk, true);
        neon_transpose_8x64_blocks(ab_buf, h2_blk);
    }

    uint8_t* rh_buf = ab_buf;
    uint8_t* if_buf = ab_buf + static_cast<size_t>(h) * 64u;
    for (uint32_t r = 0u; r < h; ++r) {
        const Strip64 ra = strip64_loadu(rh_buf + static_cast<size_t>(r) * 64u);
        const Strip64 rb = strip64_loadu(if_buf + static_cast<size_t>(r) * 64u);
        strip64_storeu(rh_buf + static_cast<size_t>(r) * 64u, strip64_xor(ra, neon_gf64_xt_strip(rb)));
    }

    uint8_t* x_out_buf = (plan->out_proj == nullptr && reidx && !w_overlaps_x) ? (d_stripe + static_cast<size_t>(p0 + plan->rank_r) * 64u) : if_buf;
    uint8_t* x_t_keep  = ((plan->rank_r > 0u || plan->out_proj != nullptr) && plan->free_f > 0u) ? shared_stage : nullptr;
    if (!neon_execute_pencil_64_panels_impl(plan->pencil, plan->pencil_panels,
                                            plan->orig_A, plan->orig_B, rh_buf, x_out_buf,
                                            shared_stage, x_t_keep, plan->pencil_lut32)) {
        return false;
    }
    if (plan->checks_only != 0u) [[unlikely]] return true;
    if (const Wh3OutputProjPlan* proj = plan->out_proj; proj != nullptr) {
        if (!proj->folded && plan->rank_r > 0u && plan->free_f > 0u) {
            neon_panel_matvec_impl(w_dst, x_t_keep, plan->Y_panels, plan->r_blk, plan->f_blk, true, plan->Y_lut32);
        }
        if (plan->r_blk > 0u) {
            neon_panel_matvec_impl(ab_buf, w_dst, proj->M_p_panels, proj->m_blk, plan->r_blk, false, proj->M_p_lut32);
            if (plan->f_blk > 0u) {
                neon_panel_matvec_impl(ab_buf, x_t_keep, proj->M_f_panels, proj->m_blk, plan->f_blk, true, proj->M_f_lut32);
            }
        } else if (plan->f_blk > 0u) {
            neon_panel_matvec_impl(ab_buf, x_t_keep, proj->M_f_panels, proj->m_blk, plan->f_blk, false, proj->M_f_lut32);
        } else {
            for (uint32_t zi = 0u; zi < proj->m_blk * 8u; ++zi) {
                strip64_storeu(ab_buf + static_cast<size_t>(zi) * 64u, strip64_zero());
            }
        }
        neon_transpose_8x64_blocks(ab_buf, proj->m_blk);
        neon_copy_strips_64(d_piv_base, ab_buf, proj->m_rows);
        strip64_storeu(d_piv_base + static_cast<size_t>(proj->m_rows) * 64u, strip64_zero());
        return true;
    }

    if (plan->rank_r > 0u) {
        if (plan->free_f > 0u) {
            neon_panel_matvec_impl(w_dst, x_t_keep, plan->Y_panels, plan->r_blk, plan->f_blk, true, plan->Y_lut32);
        }
        neon_transpose_8x64_blocks(w_dst, plan->r_blk);
    }

    if (reidx) {
        if (!direct_w && plan->rank_r > 0u) {
            neon_copy_strips_64(d_piv_base, w_buf, plan->rank_r);
        }
        if (w_overlaps_x && plan->free_f > 0u) {
            neon_copy_strips_64(d_stripe + static_cast<size_t>(p0 + plan->rank_r) * 64u, if_buf, plan->free_f);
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
                neon_run_sparse_pivots(*plan, input_ptrs, off, strip_len, d_stripe, nullptr, true);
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
            neon_run_sparse_pivots(*plan, input_ptrs, off, strip_len, d_stripe, nullptr, true);
            return true;
        }
        neon_run_sparse_pivots(*plan, input_ptrs, off, strip_len, d_stripe, nullptr);
    }
    return true;
}

#include "wh3_pivot_four.hpp"

bool neon_solve_strip_64_u16(const Wh3SparseStripPlanU16* plan, const uint8_t* const* input_ptrs,
                             size_t off, size_t strip_len, uint8_t* d_stripe, uint8_t* w_buf,
                             uint8_t* shared_stage, uint8_t* ab_buf) noexcept {
    if ((plan->pad_reidx & WH3_STRIP_FLAG_SCHUR_Y) != 0u) [[unlikely]] {
        return neon_solve_strip_64_schur_y_impl<uint16_t>(
            plan, input_ptrs, off, strip_len, d_stripe, w_buf, shared_stage, ab_buf);
    }
    if (plan->group_four) {
        return solve_four_strips(*plan, input_ptrs, off, d_stripe, w_buf, shared_stage, ab_buf,
                                 neon_solve_strip_64_impl<uint16_t, const uint8_t* const*>);
    }
    if (plan->slot_inputs) {
        return neon_solve_strip_64_impl<uint16_t>(plan, Wh3InputView{plan->slot_inputs}, off, strip_len, d_stripe, w_buf, shared_stage, ab_buf);
    }
    return neon_solve_strip_64_impl<uint16_t>(plan, input_ptrs, off, strip_len, d_stripe, w_buf, shared_stage, ab_buf);
}

bool neon_solve_strip_64_u32(const Wh3SparseStripPlanU32* plan, const uint8_t* const* input_ptrs,
                             size_t off, size_t strip_len, uint8_t* d_stripe, uint8_t* w_buf,
                             uint8_t* shared_stage, uint8_t* ab_buf) noexcept {
    if ((plan->pad_reidx & WH3_STRIP_FLAG_SCHUR_Y) != 0u) [[unlikely]] {
        return neon_solve_strip_64_schur_y_impl<uint32_t>(
            plan, input_ptrs, off, strip_len, d_stripe, w_buf, shared_stage, ab_buf);
    }
    return neon_solve_strip_64_impl<uint32_t>(plan, input_ptrs, off, strip_len, d_stripe, w_buf, shared_stage, ab_buf);
}

WH3_NEON_ALWAYS_INLINE Strip64 emit_xor3(Strip64 a, Strip64 b, Strip64 c) noexcept {
#if defined(WH3_NEON_SHA3_TU)
    auto fold = [](uint8x16_t x, uint8x16_t y, uint8x16_t z) noexcept {
        return vreinterpretq_u8_u64(wh3_sha3_fold(
            vreinterpretq_u64_u8(x), vreinterpretq_u64_u8(y), vreinterpretq_u64_u8(z)));
    };
    return {fold(a.v0, b.v0, c.v0), fold(a.v1, b.v1, c.v1),
            fold(a.v2, b.v2, c.v2), fold(a.v3, b.v3, c.v3)};
#else
    return strip64_xor(strip64_xor(a, b), c);
#endif
}

template <typename ColIdx>
WH3_NEON_ALWAYS_INLINE Strip64 emit_sparse_row(const uint8_t* stripe, const ColIdx* cols,
                                              uint32_t deg) noexcept {
    auto load = [&](unsigned j) noexcept {
        return strip64_loadu(stripe + static_cast<size_t>(cols[j]) * 64u);
    };
    Strip64 acc = emit_xor3(load(0), load(1), load(2));
    acc = emit_xor3(acc, load(3), load(4));
    if (deg == 6u && cols[5] != col_sentinel<ColIdx>()) {
        acc = strip64_xor(acc, load(5));
    }
    return acc;
}

// Specialize the address calculation once per batch. Finish each row
// before loading the next to bound the number of live vectors.
template <uint32_t Degree, typename ColIdx, typename Destination>
WH3_NEON_NOINLINE void emit_sparse_pairs(const uint8_t* stripe, const ColIdx* cols,
                                          size_t count, bool stream_nt, const Destination& dst) noexcept {
    auto emit = [&](size_t i) noexcept {
        const Strip64 v = emit_sparse_row(stripe, cols + i * Degree, Degree);
        if (stream_nt) strip64_store_nt(dst(i), v);
        else strip64_storeu(dst(i), v);
    };
    size_t i = 0u;
    for (; i + 1u < count; i += 2u) {
        emit(i);
        emit(i + 1u);
    }
    if (i < count) emit(i);
}

template <typename ColIdx>
void neon_emit_sparse_64_impl(const uint8_t* d_stripe, const ColIdx* emit_cols, const uint32_t* dst_indices,
                              size_t count, uint32_t max_supp_deg, void* const* dst_ptrs,
                              uint8_t* dst_base, size_t dst_stride, size_t off, size_t strip_len) noexcept {
    const uint32_t deg       = max_supp_deg & 0xFFu;
    // For pointer-array emission on Neoverse V2, cached stores keep the
    // alignment test and store hint out of the inner loop. Indexed decode
    // still uses streaming stores for large outputs.
    const bool stream_nt =
#if defined(__linux__)
        dst_ptrs == nullptr &&
#endif
        (max_supp_deg & WH3_EMIT_FLAG_STREAM_NT) != 0u;
    const bool     need_dmb  = stream_nt && ((max_supp_deg & WH3_EMIT_FLAG_STREAM_NT_NOFENCE) == 0u);
    auto finish_nt = [&]() noexcept {
#if defined(__GNUC__) || defined(__clang__)
        if (need_dmb) {
            __asm__ volatile("dmb ishst" ::: "memory");
        }
#else
        (void)need_dmb;
#endif
    };
    if (strip_len == 64u && (deg == 5u || deg == 6u)) {
        auto emit = [&](const auto& destination) noexcept {
            if (deg == 5u) emit_sparse_pairs<5u>(d_stripe, emit_cols, count, stream_nt, destination);
            else emit_sparse_pairs<6u>(d_stripe, emit_cols, count, stream_nt, destination);
        };
        if (dst_ptrs) {
            emit([=](size_t i) { return static_cast<uint8_t*>(dst_ptrs[dst_indices ? dst_indices[i] : i]) + off; });
        } else if (dst_indices) {
            emit([=](size_t i) { return dst_base + off + static_cast<size_t>(dst_indices[i]) * dst_stride; });
        } else {
            emit([=](size_t i) { return dst_base + off + i * dst_stride; });
        }
        finish_nt();
        return;
    }

    for (size_t i = 0u; i < count; ++i) {
        const Strip64 acc = emit_sparse_row(d_stripe, emit_cols + i * deg, deg);
        const size_t slot = (dst_indices != nullptr) ? static_cast<size_t>(dst_indices[i]) : i;
        uint8_t* dst = (dst_ptrs != nullptr) ? static_cast<uint8_t*>(dst_ptrs[slot]) : (dst_base + slot * dst_stride);
        if (strip_len == 64u && stream_nt) {
            strip64_store_nt(dst + off, acc);
        } else {
            store_strip_len(dst + off, acc, strip_len);
        }
    }
    finish_nt();
}

void neon_emit_sparse_64_u16(const uint8_t* d_stripe, const uint16_t* emit_cols, const uint32_t* dst_indices,
                             size_t count, uint32_t max_supp_deg, void* const* dst_ptrs,
                             uint8_t* dst_base, size_t dst_stride, size_t off, size_t strip_len) noexcept {
    neon_emit_sparse_64_impl<uint16_t>(
        d_stripe, emit_cols, dst_indices, count, max_supp_deg, dst_ptrs, dst_base, dst_stride, off, strip_len);
}

void neon_emit_sparse_64_u32(const uint8_t* d_stripe, const uint32_t* emit_cols, const uint32_t* dst_indices,
                             size_t count, uint32_t max_supp_deg, void* const* dst_ptrs,
                             uint8_t* dst_base, size_t dst_stride, size_t off, size_t strip_len) noexcept {
    neon_emit_sparse_64_impl<uint32_t>(
        d_stripe, emit_cols, dst_indices, count, max_supp_deg, dst_ptrs, dst_base, dst_stride, off, strip_len);
}

const Wh3KernelTable kNeonTable = {
#if defined(WH3_NEON_SHA3_TU)
    "NEON_SHA3",
    static_cast<uint32_t>(WirehairV3Isa_NEON_SHA3),
#elif defined(WH3_NEON_PMULL_TU)
    "NEON_PMULL",
    static_cast<uint32_t>(WirehairV3Isa_NEON_PMULL),
#else
    "NEON",
    static_cast<uint32_t>(WirehairV3Isa_NEON),
#endif
    0u,
    &neon_xor_row,
    &neon_xor_row_copy,
    &neon_gf64_mul_64,
    &neon_gf64_xt_64,
    &neon_siphash24_batch,
    &neon_siphash24_counter_batch,
    &neon_sample_pc_support_retry0_u16,
    &neon_sample_pc_support_retry0_u32,
    &neon_symbolic_f_and_h_u16,
    &neon_symbolic_f_and_h_u32,
    &neon_m4ri_rref,
    &neon_reverse_tag_prop_96_u16,
    &neon_reverse_tag_prop_96_u32,
    &neon_solve_strip_64_u16,
    &neon_solve_strip_64_u32,
    &neon_emit_sparse_64_u16,
    &neon_emit_sparse_64_u32
};

[[maybe_unused]] const Wh3IsaTestHooks kNeonTestHooks = {
#if defined(WH3_NEON_SHA3_TU)
    "NEON_SHA3",
    static_cast<uint32_t>(WirehairV3Isa_NEON_SHA3),
#elif defined(WH3_NEON_PMULL_TU)
    "NEON_PMULL",
    static_cast<uint32_t>(WirehairV3Isa_NEON_PMULL),
#else
    "NEON",
    static_cast<uint32_t>(WirehairV3Isa_NEON),
#endif
    0u,
    &neon_xor_64,
    &neon_or_reduce_64,
    &neon_transpose_8x64,
    &neon_panel_matvec_64,
    &neon_panel_matvec_xor_64,
    &neon_gf64_xt_xor_64,
    &neon_gf64_xor_xt_64,
    &neon_execute_pencil_64,
    &neon_execute_pencil_64_panels
};

#define WH3_MULTI_NEON 1
#include "wh3_multi_stripes.hpp"
#undef WH3_MULTI_NEON

}  // namespace

#if defined(WH3_NEON_SHA3_TU)
void wh3_emit_multi_stripes_u16_neon_sha3(
#elif defined(WH3_NEON_PMULL_TU)
void wh3_emit_multi_stripes_u16_neon_pmull(
#else
void wh3_emit_multi_stripes_u16_neon(
#endif
    const uint8_t* table, size_t ds, const uint16_t* cols,
    uint32_t count, uint32_t deg, uint8_t* out, size_t stride,
    size_t off, uint32_t num_s, bool stream_nt, bool fence_nt) noexcept {
    wh3_emit_multi_stripes_dispatch<uint16_t>(table, ds, cols, count, deg, out, stride, off, num_s, stream_nt, fence_nt);
}

#if defined(WH3_NEON_SHA3_TU)
void wh3_emit_multi_stripes_u32_neon_sha3(
#elif defined(WH3_NEON_PMULL_TU)
void wh3_emit_multi_stripes_u32_neon_pmull(
#else
void wh3_emit_multi_stripes_u32_neon(
#endif
    const uint8_t* table, size_t ds, const uint32_t* cols,
    uint32_t count, uint32_t deg, uint8_t* out, size_t stride,
    size_t off, uint32_t num_s, bool stream_nt, bool fence_nt) noexcept {
    wh3_emit_multi_stripes_dispatch<uint32_t>(table, ds, cols, count, deg, out, stride, off, num_s, stream_nt, fence_nt);
}

#if defined(WH3_NEON_PMULL_TU)
namespace {
struct PmullFour {
    static constexpr size_t bytes = 16;
    struct Acc { uint64x2_t even, odd; };
    static WH3_NEON_ALWAYS_INLINE Acc zero() noexcept { return {vdupq_n_u64(0), vdupq_n_u64(0)}; }
    static WH3_NEON_ALWAYS_INLINE uint64x2_t load(const uint8_t* p) noexcept { return vreinterpretq_u64_u8(neon_ld1q_u8(p)); }
    static WH3_NEON_ALWAYS_INLINE void mac(Acc& a, uint64x2_t x, uint64_t c) noexcept {
        const auto y = vdupq_n_u64(c);
        a.even = veorq_u64(a.even, neon_pmull_lo_u64(x, y));
        a.odd = veorq_u64(a.odd, neon_pmull_hi_u64(x, y));
    }
    static WH3_NEON_ALWAYS_INLINE void store(uint8_t* p, Acc a) noexcept {
        neon_st1q_u8(p, vreinterpretq_u8_u64(neon_pmull_reduce_pair(a.even, a.odd)));
    }
};
} // namespace

#if defined(WH3_NEON_SHA3_TU)
void wh3_emit_four_neon_sha3(const uint64_t* w, const uint8_t* const* src, uint32_t k,
                              size_t lanes, uint8_t* dst, size_t stride) noexcept {
#else
void wh3_emit_four_neon_pmull(const uint64_t* w, const uint8_t* const* src, uint32_t k,
                              size_t lanes, uint8_t* dst, size_t stride) noexcept {
#endif
    emit_four_dense<PmullFour>(w, src, k, lanes, dst, stride);
}

#if defined(WH3_NEON_SHA3_TU)
void wh3_emit_direct_w_neon_sha3(
#else
void wh3_emit_direct_w_neon_pmull(
#endif
                                  const uint64_t* w_coeffs,
                                  const uint8_t* const* src_ptrs,
                                  uint32_t k,
                                  size_t num_u64_lanes,
                                  uint8_t* dst) noexcept {
    if (num_u64_lanes == 0u) return;
    size_t lane = 0u;
    for (; lane + 4u <= num_u64_lanes; lane += 4u) {
        const size_t off = lane * 8u;
        uint64x2_t ae0 = vdupq_n_u64(0u), ao0 = vdupq_n_u64(0u);
        uint64x2_t ae1 = vdupq_n_u64(0u), ao1 = vdupq_n_u64(0u);
        for (uint32_t j = 0u; j < k; ++j) {
            const uint64_t c = w_coeffs[j];
            const uint64x2_t vc = vdupq_n_u64(c);
            const uint8_t* sp = src_ptrs[j] + off;
            const uint64x2_t s0 = vreinterpretq_u64_u8(neon_ld1q_u8(sp));
            const uint64x2_t s1 = vreinterpretq_u64_u8(neon_ld1q_u8(sp + 16u));
            ae0 = veorq_u64(ae0, neon_pmull_lo_u64(s0, vc));
            ao0 = veorq_u64(ao0, neon_pmull_hi_u64(s0, vc));
            ae1 = veorq_u64(ae1, neon_pmull_lo_u64(s1, vc));
            ao1 = veorq_u64(ao1, neon_pmull_hi_u64(s1, vc));
        }
        neon_st1q_u8(dst + off,       vreinterpretq_u8_u64(neon_pmull_reduce_pair(ae0, ao0)));
        neon_st1q_u8(dst + off + 16u, vreinterpretq_u8_u64(neon_pmull_reduce_pair(ae1, ao1)));
    }
    if (lane + 2u <= num_u64_lanes) {
        const size_t off = lane * 8u;
        uint64x2_t ae = vdupq_n_u64(0u), ao = vdupq_n_u64(0u);
        for (uint32_t j = 0u; j < k; ++j) {
            const uint64_t c = w_coeffs[j];
            const uint64x2_t vc = vdupq_n_u64(c);
            const uint64x2_t s0 = vreinterpretq_u64_u8(neon_ld1q_u8(src_ptrs[j] + off));
            ae = veorq_u64(ae, neon_pmull_lo_u64(s0, vc));
            ao = veorq_u64(ao, neon_pmull_hi_u64(s0, vc));
        }
        neon_st1q_u8(dst + off, vreinterpretq_u8_u64(neon_pmull_reduce_pair(ae, ao)));
        lane += 2u;
    }
    if (lane < num_u64_lanes) {
        const size_t off = lane * 8u;
        uint64x2_t ae = vdupq_n_u64(0u);
        for (uint32_t j = 0u; j < k; ++j) {
            const uint64_t c = w_coeffs[j];
            const uint64_t w = load_le64_gpr(src_ptrs[j] + off);
            const uint64x2_t vs = vcombine_u64(vcreate_u64(w), vcreate_u64(0u));
            ae = veorq_u64(ae, neon_pmull_lo_u64(vs, vdupq_n_u64(c)));
        }
        const uint64_t r = vgetq_lane_u64(neon_pmull_reduce_pair(ae, vdupq_n_u64(0u)), 0);
        store_le64_gpr(dst + off, r);
    }
}

#if defined(WH3_NEON_SHA3_TU)
const Wh3KernelTable* get_wh3_kernels_neon_sha3() noexcept {
    return &kNeonTable;
}

#if defined(WH3_TEST_HOOKS)
const Wh3IsaTestHooks* get_wh3_test_hooks_neon_sha3() noexcept {
    return &kNeonTestHooks;
}
#endif
#else
const Wh3KernelTable* get_wh3_kernels_neon_pmull() noexcept {
    return &kNeonTable;
}

#if defined(WH3_TEST_HOOKS)
const Wh3IsaTestHooks* get_wh3_test_hooks_neon_pmull() noexcept {
    return &kNeonTestHooks;
}
#endif
#endif
#else
namespace {
// AdvSIMD without Crypto. Byte products contribute to adjacent coefficient
// positions. Defer the two reduction steps until all sources are accumulated.
struct NeonFour {
    static constexpr size_t bytes = 8;
    struct Acc { uint8x16_t even, odd; };
    static WH3_NEON_ALWAYS_INLINE Acc zero() noexcept { return {vdupq_n_u8(0), vdupq_n_u8(0)}; }
    static WH3_NEON_ALWAYS_INLINE poly8x8_t load(const uint8_t* p) noexcept { return vreinterpret_p8_u8(vld1_u8(p)); }
    template<int I>
    static WH3_NEON_ALWAYS_INLINE void add(Acc& a, poly8x8_t x, poly8x8_t y) noexcept {
        const auto prod = vreinterpretq_u16_p16(vmull_p8(x, vdup_lane_p8(y, I)));
        const auto lo = vcombine_u8(vmovn_u16(prod), vdup_n_u8(0));
        const auto hi = vcombine_u8(vshrn_n_u16(prod, 8), vdup_n_u8(0));
        if constexpr (I == 0) {
            a.even = neon_xor128(a.even, lo);
            a.odd = neon_xor128(a.odd, hi);
        } else {
            a.even = neon_xor128(a.even, vextq_u8(vdupq_n_u8(0), lo, 16-I));
            a.odd = neon_xor128(a.odd, vextq_u8(vdupq_n_u8(0), hi, 16-I));
        }
    }
    static WH3_NEON_ALWAYS_INLINE void mac(Acc& a, poly8x8_t x, uint64_t c) noexcept {
        const auto y = vreinterpret_p8_u64(vcreate_u64(c));
        add<0>(a,x,y); add<1>(a,x,y); add<2>(a,x,y); add<3>(a,x,y);
        add<4>(a,x,y); add<5>(a,x,y); add<6>(a,x,y); add<7>(a,x,y);
    }
    static WH3_NEON_ALWAYS_INLINE void store(uint8_t* p, Acc a) noexcept {
        const auto z = vdup_n_u8(0);
        const auto poly = vdup_n_p8(0x1b);
        const auto product = veorq_u8(a.even, vextq_u8(vdupq_n_u8(0), a.odd, 15));
        const auto m1 = vreinterpretq_u16_p16(vmull_p8(vreinterpret_p8_u8(vget_high_u8(product)), poly));
        const auto hi = vshrn_n_u16(m1, 8);
        const auto m2 = vreinterpretq_u16_p16(vmull_p8(vreinterpret_p8_u8(vext_u8(hi,z,7)), poly));
        vst1_u8(p, veor_u8(veor_u8(vget_low_u8(product), vmovn_u16(m1)),
                          veor_u8(vext_u8(z,hi,7), vmovn_u16(m2))));
    }
};
} // namespace

void wh3_emit_four_neon(const uint64_t* w, const uint8_t* const* src, uint32_t k,
                              size_t lanes, uint8_t* dst, size_t stride) noexcept {
    emit_two_dense<NeonFour>(w, src, k, lanes, dst, stride);
    emit_two_dense<NeonFour>(w + 2u * k, src, k, lanes, dst + 2u * stride, stride);
}

void wh3_emit_direct_w_neon(const uint64_t* w_coeffs,
                            const uint8_t* const* src_ptrs,
                            uint32_t k,
                            size_t num_u64_lanes,
                            uint8_t* dst) noexcept {
    if (num_u64_lanes == 0u) return;
    const size_t full_strips = num_u64_lanes >> 3u;
    if (full_strips > 0u) {
        neon_zero_strips_64(dst, full_strips);
        for (uint32_t j = 0u; j < k; ++j) {
            const uint64_t c = w_coeffs[j];
            const uint8_t* sp = src_ptrs[j];
            if (c == 1ULL) {
                neon_xor_row(dst, sp, full_strips * 64u);
                continue;
            }
            for (size_t s_idx = 0u; s_idx < full_strips; ++s_idx) {
                const size_t off = s_idx * 64u;
                neon_gf64_mul_xor_64(dst + off, sp + off, c);
            }
        }
    }
    const size_t lane = full_strips * 8u;
    if (lane < num_u64_lanes) {
        const uint8x8_t  z8  = vdup_n_u8(0u);
        const uint8x16_t z16 = vdupq_n_u8(0u);
        const poly8x8_t  v1B = vdup_n_p8(0x1Bu);
        for (size_t l = lane; l < num_u64_lanes; ++l) {
            const size_t off    = l * 8u;
            uint8x16_t acc_even = z16;
            uint8x16_t acc_odd  = z16;
            for (uint32_t j = 0u; j < k; ++j) {
                const uint64_t c = w_coeffs[j];
                const uint8x8_t va_u8 = vld1_u8(src_ptrs[j] + off);
                if (vget_lane_u64(vreinterpret_u64_u8(va_u8), 0) == 0ULL) continue;
                if (c == 1ULL) {
                    acc_even = veorq_u8(acc_even, vcombine_u8(va_u8, z8));
                    continue;
                }
                const poly8x8_t va = vreinterpret_p8_u8(va_u8);
                const poly8x8_t vc = vreinterpret_p8_u64(vcreate_u64(c));
                {
                    const uint16x8_t m_0  = vreinterpretq_u16_p16(vmull_p8(va, vdup_lane_p8(vc, 0)));
                    acc_even = veorq_u8(acc_even, vcombine_u8(vmovn_u16(m_0), z8));
                    acc_odd  = veorq_u8(acc_odd,  vcombine_u8(vshrn_n_u16(m_0, 8), z8));
                }
#define WH3_NEON_TAIL_MAC_BYTE(V) do { \
                    const uint16x8_t m_v  = vreinterpretq_u16_p16(vmull_p8(va, vdup_lane_p8(vc, (V)))); \
                    const uint8x16_t lo_v = vcombine_u8(vmovn_u16(m_v), z8); \
                    const uint8x16_t hi_v = vcombine_u8(vshrn_n_u16(m_v, 8), z8); \
                    acc_even = veorq_u8(acc_even, vextq_u8(z16, lo_v, 16 - (V))); \
                    acc_odd  = veorq_u8(acc_odd,  vextq_u8(z16, hi_v, 16 - (V))); \
                } while (0)
                WH3_NEON_TAIL_MAC_BYTE(1);
                WH3_NEON_TAIL_MAC_BYTE(2);
                WH3_NEON_TAIL_MAC_BYTE(3);
                WH3_NEON_TAIL_MAC_BYTE(4);
                WH3_NEON_TAIL_MAC_BYTE(5);
                WH3_NEON_TAIL_MAC_BYTE(6);
                WH3_NEON_TAIL_MAC_BYTE(7);
#undef WH3_NEON_TAIL_MAC_BYTE
            }
            const uint8x16_t prod    = veorq_u8(acc_even, vextq_u8(z16, acc_odd, 15));
            uint8x8_t        r_lo    = vget_low_u8(prod);
            const uint8x8_t  r_hi    = vget_high_u8(prod);
            const uint16x8_t red1    = vreinterpretq_u16_p16(vmull_p8(vreinterpret_p8_u8(r_hi), v1B));
            r_lo                     = veor_u8(r_lo, vmovn_u16(red1));
            const uint8x8_t  red1_hi = vshrn_n_u16(red1, 8);
            r_lo                     = veor_u8(r_lo, vext_u8(z8, red1_hi, 7));
            const uint16x8_t red2    = vreinterpretq_u16_p16(vmull_p8(vreinterpret_p8_u8(vext_u8(red1_hi, z8, 7)), v1B));
            r_lo                     = veor_u8(r_lo, vmovn_u16(red2));
            vst1_u8(dst + off, r_lo);
        }
    }
}

const Wh3KernelTable* get_wh3_kernels_neon() noexcept {
    return &kNeonTable;
}

#if defined(WH3_TEST_HOOKS)
const Wh3IsaTestHooks* get_wh3_test_hooks_neon() noexcept {
    return &kNeonTestHooks;
}
#endif
#endif

}  // namespace v3
}  // namespace wirehair

#elif !defined(WH3_SWIFTPM_BUILD)

namespace wirehair {
namespace v3 {

#if defined(WH3_NEON_SHA3_TU)
// Scalar TU provides fallback stubs when WH3_COMPILED_NEON_SHA3 is absent.
#elif defined(WH3_NEON_PMULL_TU)
const Wh3KernelTable* get_wh3_kernels_neon_pmull() noexcept {
    return get_wh3_kernels_scalar();
}

#if defined(WH3_TEST_HOOKS)
const Wh3IsaTestHooks* get_wh3_test_hooks_neon_pmull() noexcept {
    return get_wh3_test_hooks_scalar();
}
#endif
#else
const Wh3KernelTable* get_wh3_kernels_neon() noexcept {
    return get_wh3_kernels_scalar();
}

#if defined(WH3_TEST_HOOKS)
const Wh3IsaTestHooks* get_wh3_test_hooks_neon() noexcept {
    return get_wh3_test_hooks_scalar();
}
#endif
#endif

}  // namespace v3
}  // namespace wirehair

#endif
