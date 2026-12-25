// Copyright (c) 2026 Christopher A. Taylor.  All rights reserved.
// BSD-3-Clause License.
//
// Pure-baseline scalar compute kernels & cross-ISA runtime dispatcher for
// Wirehair V3 Pure-Binary + 48-Row GF(2^64) Matrix-Pencil Codec.
//
// Invariants:
//   - ZERO GF(2^8) / GF(2^16) / GF(2^32) tables or Cauchy math anywhere.
//   - ZERO SIMD, ZERO tzcnt/lzcnt/popcnt, ZERO .init_array / __cxa_guard.
//   - Scalar tail loops disable Clang auto-vectorization so ARM64 -mcpu=neoverse-v1
//     never emits SVE whilelo/ptrue/eor3 in baseline TUs.

#include "wh3_kernels.hpp"
#include "wirehair/wirehair_v3.h"

#include <cstring>

#if !defined(_M_ARM64EC) && !defined(__arm64ec__) && (defined(__x86_64__) || defined(_M_X64))
#include <atomic>
#define WH3_SCALAR_HAS_X64_CPUID 1
#else
#define WH3_SCALAR_HAS_X64_CPUID 0
#endif

#if defined(_MSC_VER) && (defined(_M_X64) || defined(_M_IX86)) && !defined(_M_ARM64EC)
#include <intrin.h>
#endif
#if (defined(__aarch64__) || defined(_M_ARM64)) && !defined(WH3_FREESTANDING_AUDIT) && (!defined(__STDC_HOSTED__) || (__STDC_HOSTED__ == 1))
#if defined(__APPLE__)
#include <cerrno>
#include <sys/sysctl.h>
#define WH3_HAS_APPLE_SYSCTL 1
#elif (defined(__linux__) || defined(__ANDROID__)) && defined(__has_include)
#if __has_include(<sys/auxv.h>)
#include <sys/auxv.h>
#if __has_include(<asm/hwcap.h>)
#include <asm/hwcap.h>
#endif
#define WH3_HAS_SYS_AUXV 1
// AArch64 Linux UAPI bits for older libc and NDK headers.
#ifndef HWCAP_ASIMD
#define HWCAP_ASIMD (1UL << 1)
#endif
#ifndef HWCAP_PMULL
#define HWCAP_PMULL (1UL << 4)
#endif
#ifndef HWCAP_SHA3
#define HWCAP_SHA3 (1UL << 17)
#endif
#endif
#elif (defined(__FreeBSD__) || defined(__OpenBSD__)) && defined(__has_include)
#if __has_include(<sys/auxv.h>)
#include <sys/auxv.h>
#define WH3_HAS_BSD_AUXV 1
#endif
#elif defined(_WIN32)
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#endif
#endif

#if defined(__BYTE_ORDER__) && defined(__ORDER_BIG_ENDIAN__) && (__BYTE_ORDER__ == __ORDER_BIG_ENDIAN__)
#define WH3_IS_BIG_ENDIAN 1
#else
#define WH3_IS_BIG_ENDIAN 0
#endif

#if !WH3_IS_BIG_ENDIAN && \
    ((defined(__BYTE_ORDER__) && defined(__ORDER_LITTLE_ENDIAN__) && (__BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__)) || \
     defined(_WIN32) || defined(__x86_64__) || defined(__i386__) || defined(__aarch64__) || \
     defined(_M_X64) || defined(_M_IX86) || defined(_M_ARM64))
#define WH3_IS_LITTLE_ENDIAN 1
#else
#define WH3_IS_LITTLE_ENDIAN 0
#endif

#if defined(__clang__)
#define WH3_DISABLE_AUTOVEC _Pragma("clang loop vectorize(disable) interleave(disable)")
#else
#define WH3_DISABLE_AUTOVEC
#endif

#if defined(_MSC_VER)
#define WH3_SCALAR_ALWAYS_INLINE __forceinline
#elif defined(__GNUC__) || defined(__clang__)
#define WH3_SCALAR_ALWAYS_INLINE __attribute__((always_inline)) inline
#else
#define WH3_SCALAR_ALWAYS_INLINE inline
#endif

#if defined(__clang__) && (defined(__aarch64__) || defined(__arm64__))
// Prevent Clang ARM64 SLP auto-vectorization into NEON q-reg stack ops or SHA3 `eor3` in baseline scalar TU.
inline uint64_t scalar_no_slp(uint64_t v) noexcept {
    __asm__("" : "+r"(v));
    return v;
}
template <typename T>
inline T* scalar_opaque_ptr(T* p) noexcept {
    __asm__("" : "+r"(p));
    return p;
}
#else
inline uint64_t scalar_no_slp(uint64_t v) noexcept { return v; }
template <typename T>
inline T* scalar_opaque_ptr(T* p) noexcept { return p; }
#endif

namespace wirehair {
namespace v3 {

namespace {

inline constexpr uint64_t kMask55 = 0x5555555555555555ULL;
inline constexpr uint64_t kMask33 = 0x3333333333333333ULL;
inline constexpr uint64_t kMask0F = 0x0F0F0F0F0F0F0F0FULL;
inline constexpr uint64_t kMask48 = (uint64_t{1u} << 48u) - 1u;
inline constexpr uint64_t kGf64PolyLocal = 0x1Bu;

inline uint32_t scalar_ctz64(uint64_t x) noexcept {
    if (x == 0u) return 64u;
#if !defined(_M_ARM64EC) && !defined(__arm64ec__) && \
    (defined(__x86_64__) || defined(_M_X64)) && (defined(__GNUC__) || defined(__clang__))
    uint64_t r = 0u;
    __asm__("{bsfq %1, %0|bsf %0, %1}" : "=r"(r) : "rm"(x));
    return static_cast<uint32_t>(r);
#elif defined(_MSC_VER) && defined(_M_X64) && !defined(_M_ARM64EC)
    unsigned long idx = 0u;
    _BitScanForward64(&idx, x);
    return static_cast<uint32_t>(idx);
#else
    static constexpr uint8_t kDeBruijn64[64] = {
         0u,  1u, 48u,  2u, 57u, 49u, 28u,  3u,
        61u, 58u, 50u, 42u, 38u, 29u, 17u,  4u,
        62u, 55u, 59u, 36u, 53u, 51u, 43u, 22u,
        45u, 39u, 33u, 30u, 24u, 18u, 12u,  5u,
        63u, 47u, 56u, 27u, 60u, 41u, 37u, 16u,
        54u, 35u, 52u, 21u, 44u, 32u, 23u, 11u,
        46u, 26u, 40u, 15u, 34u, 20u, 31u, 10u,
        25u, 14u, 19u,  9u, 13u,  8u,  7u,  6u
    };
    const uint64_t lsb = x & (0u - x);
    return static_cast<uint32_t>(kDeBruijn64[(lsb * 0x03F79D71B4CB0A89ULL) >> 58u]);
#endif
}

inline uint32_t scalar_parity64(uint64_t x) noexcept {
    x ^= x >> 32u;
    x ^= x >> 16u;
    x ^= x >> 8u;
    x ^= x >> 4u;
    return static_cast<uint32_t>((0x6996u >> (x & 0xFu)) & 1u);
}

inline uint64_t rotl64_local(uint64_t x, uint32_t b) noexcept {
    return (x << b) | (x >> (64u - b));
}

inline void sipround_local(uint64_t& v0, uint64_t& v1, uint64_t& v2, uint64_t& v3) noexcept {
    v0 += v1;
    v1 = rotl64_local(v1, 13u) ^ v0;
    v0 = rotl64_local(v0, 32u);
    v2 += v3;
    v3 = rotl64_local(v3, 16u) ^ v2;
    v0 += v3;
    v3 = rotl64_local(v3, 21u) ^ v0;
    v2 += v1;
    v1 = rotl64_local(v1, 17u) ^ v2;
    v2 = rotl64_local(v2, 32u);
}

inline uint64_t load_le64(const uint8_t* p) noexcept {
#if WH3_IS_LITTLE_ENDIAN
    uint64_t v = 0u;
    std::memcpy(&v, p, 8u);
    return v;
#else
    return static_cast<uint64_t>(p[0]) |
           (static_cast<uint64_t>(p[1]) << 8u) |
           (static_cast<uint64_t>(p[2]) << 16u) |
           (static_cast<uint64_t>(p[3]) << 24u) |
           (static_cast<uint64_t>(p[4]) << 32u) |
           (static_cast<uint64_t>(p[5]) << 40u) |
           (static_cast<uint64_t>(p[6]) << 48u) |
           (static_cast<uint64_t>(p[7]) << 56u);
#endif
}

inline void store_le64(uint8_t* p, uint64_t v) noexcept {
#if WH3_IS_LITTLE_ENDIAN
    std::memcpy(p, &v, 8u);
#else
    WH3_DISABLE_AUTOVEC
    for (uint32_t i = 0u; i < 8u; ++i) {
        p[i] = static_cast<uint8_t>((v >> (8u * i)) & 0xFFu);
    }
#endif
}

struct ScalarStrip64 {
    uint64_t w[8];
};

inline ScalarStrip64 sstrip_zero() noexcept {
    return ScalarStrip64{{0u, 0u, 0u, 0u, 0u, 0u, 0u, 0u}};
}

inline ScalarStrip64 sstrip_load(const uint8_t* p) noexcept {
    ScalarStrip64 s;
    WH3_DISABLE_AUTOVEC
    for (size_t i = 0u; i < 8u; ++i) s.w[i] = scalar_no_slp(load_le64(p + i * 8u));
    return s;
}

inline void sstrip_store(uint8_t* p, const ScalarStrip64& s) noexcept {
    WH3_DISABLE_AUTOVEC
    for (size_t i = 0u; i < 8u; ++i) store_le64(p + i * 8u, scalar_no_slp(s.w[i]));
}

inline ScalarStrip64 sstrip_xor(const ScalarStrip64& a, const ScalarStrip64& b) noexcept {
    ScalarStrip64 r;
    WH3_DISABLE_AUTOVEC
    for (size_t i = 0u; i < 8u; ++i) r.w[i] = scalar_no_slp(a.w[i] ^ b.w[i]);
    return r;
}

inline void sstrip_xor_into(uint8_t* dst64, const ScalarStrip64& v) noexcept {
    WH3_DISABLE_AUTOVEC
    for (size_t i = 0u; i < 8u; ++i) {
        store_le64(dst64 + i * 8u, scalar_no_slp(load_le64(dst64 + i * 8u) ^ v.w[i]));
    }
}

template <typename Inputs>
WH3_SCALAR_ALWAYS_INLINE ScalarStrip64 sstrip_load_rhs(Inputs input_ptrs,
                                     uint32_t pkt_count,
                                     uint32_t row,
                                     size_t off,
                                     size_t strip_len) noexcept {
    if (row >= pkt_count) return sstrip_zero();
    const uint8_t* src = input_ptrs[row];
    if (src == nullptr) return sstrip_zero();
    if (strip_len == 64u) return sstrip_load(src + off);
    auto load_word = [&](size_t idx) noexcept -> uint64_t {
        const size_t pos = idx * 8u;
        if (pos + 8u <= strip_len) return scalar_no_slp(load_le64(src + off + pos));
        if (pos >= strip_len) return 0u;
        uint64_t tail = 0u;
        const size_t rem = strip_len - pos;
        WH3_DISABLE_AUTOVEC
        for (size_t b = 0u; b < rem; ++b) {
            tail |= static_cast<uint64_t>(src[off + pos + b]) << (8u * b);
        }
        return tail;
    };
    ScalarStrip64 s;
    s.w[0] = load_word(0u); s.w[1] = load_word(1u); s.w[2] = load_word(2u); s.w[3] = load_word(3u);
    s.w[4] = load_word(4u); s.w[5] = load_word(5u); s.w[6] = load_word(6u); s.w[7] = load_word(7u);
    return s;
}

WH3_SCALAR_ALWAYS_INLINE void sstrip_store_len(uint8_t* dst, const ScalarStrip64& s, size_t strip_len) noexcept {
    if (strip_len == 64u) {
        sstrip_store(dst, s);
        return;
    }
    auto store_word = [&](size_t idx, uint64_t v) noexcept {
        const size_t pos = idx * 8u;
        if (pos + 8u <= strip_len) {
            store_le64(dst + pos, scalar_no_slp(v));
        } else if (pos < strip_len) {
            const size_t rem = strip_len - pos;
            WH3_DISABLE_AUTOVEC
            for (size_t b = 0u; b < rem; ++b) {
                dst[pos + b] = static_cast<uint8_t>((v >> (8u * b)) & 0xFFu);
            }
        }
    };
    store_word(0u, s.w[0]); store_word(1u, s.w[1]); store_word(2u, s.w[2]); store_word(3u, s.w[3]);
    store_word(4u, s.w[4]); store_word(5u, s.w[5]); store_word(6u, s.w[6]); store_word(7u, s.w[7]);
}

void scalar_xor_row(uint8_t* dst, const uint8_t* src, size_t bytes) noexcept {
    size_t i = 0u;
    WH3_DISABLE_AUTOVEC
    for (; i + 8u <= bytes; i += 8u) {
        store_le64(dst + i, load_le64(dst + i) ^ load_le64(src + i));
    }
    WH3_DISABLE_AUTOVEC
    for (; i < bytes; ++i) {
        dst[i] ^= src[i];
    }
}

void scalar_xor_row_copy(uint8_t* dst, const uint8_t* a, const uint8_t* b, size_t bytes) noexcept {
    size_t i = 0u;
    WH3_DISABLE_AUTOVEC
    for (; i + 8u <= bytes; i += 8u) {
        store_le64(dst + i, load_le64(a + i) ^ load_le64(b + i));
    }
    WH3_DISABLE_AUTOVEC
    for (; i < bytes; ++i) {
        dst[i] = static_cast<uint8_t>(a[i] ^ b[i]);
    }
}

void scalar_xor_64(uint8_t* dst64, const uint8_t* src64) noexcept {
    WH3_DISABLE_AUTOVEC
    for (size_t i = 0u; i < 64u; i += 8u) {
        store_le64(dst64 + i, scalar_no_slp(load_le64(dst64 + i) ^ load_le64(src64 + i)));
    }
}

uint64_t scalar_or_reduce_64(const uint8_t* src64) noexcept {
    uint64_t acc = 0u;
    WH3_DISABLE_AUTOVEC
    for (size_t i = 0u; i < 64u; i += 8u) {
        acc = scalar_no_slp(acc | load_le64(src64 + i));
    }
    return (acc != 0u) ? 1u : 0u;
}

void scalar_transpose_8x64(uint8_t* rows_8x64) noexcept {
    WH3_DISABLE_AUTOVEC
    for (size_t w = 0u; w < 8u; ++w) {
        uint64_t r[8];
        WH3_DISABLE_AUTOVEC
        for (size_t j = 0u; j < 8u; ++j) {
            r[j] = scalar_no_slp(load_le64(rows_8x64 + j * 64u + w * 8u));
        }
        WH3_DISABLE_AUTOVEC
        for (size_t p = 0u; p < 8u; p += 2u) {
            const uint64_t t = scalar_no_slp(((r[p] >> 1u) ^ r[p + 1u]) & kMask55);
            r[p + 1u] = scalar_no_slp(r[p + 1u] ^ t);
            r[p] = scalar_no_slp(r[p] ^ (t << 1u));
        }
        WH3_DISABLE_AUTOVEC
        for (size_t base = 0u; base < 8u; base += 4u) {
            WH3_DISABLE_AUTOVEC
            for (size_t k = 0u; k < 2u; ++k) {
                const uint64_t t = scalar_no_slp(((r[base + k] >> 2u) ^ r[base + k + 2u]) & kMask33);
                r[base + k + 2u] = scalar_no_slp(r[base + k + 2u] ^ t);
                r[base + k] = scalar_no_slp(r[base + k] ^ (t << 2u));
            }
        }
        WH3_DISABLE_AUTOVEC
        for (size_t k = 0u; k < 4u; ++k) {
            const uint64_t t = scalar_no_slp(((r[k] >> 4u) ^ r[k + 4u]) & kMask0F);
            r[k + 4u] = scalar_no_slp(r[k + 4u] ^ t);
            r[k] = scalar_no_slp(r[k] ^ (t << 4u));
        }
        WH3_DISABLE_AUTOVEC
        for (size_t j = 0u; j < 8u; ++j) {
            store_le64(rows_8x64 + j * 64u + w * 8u, r[j]);
        }
    }
}

// OPT-05 / S7-OPT-02: 256B SWAR binary-doubling byte LUT construction (8 bytes/op)
// from an 8x8 GF(2) GFNI matrix (or directly from a precomputed 32B nibble LUT).
inline void scalar_build_affine_lut256(uint64_t gfni_mat, const uint8_t* cell_lut32, uint8_t lut256[256]) noexcept {
    if (cell_lut32 != nullptr) {
        const uint64_t lo0 = load_le64(cell_lut32);
        const uint64_t lo1 = load_le64(cell_lut32 + 8u);
        const uint8_t* hi = cell_lut32 + 16u;
        WH3_DISABLE_AUTOVEC
        for (uint32_t h = 0u; h < 16u; ++h) {
            const uint64_t hv = static_cast<uint64_t>(hi[h]) * 0x0101010101010101ULL;
            uint8_t* dst = lut256 + (h << 4u);
            store_le64(dst, lo0 ^ hv);
            store_le64(dst + 8u, lo1 ^ hv);
        }
        return;
    }
    // Byte-swap so row i sits in byte i, then 3-stage SWAR 8x8 bit-transpose
    // so byte k holds column k (output byte for input bit 1<<k).
    uint64_t x = ((gfni_mat & 0x00000000000000FFULL) << 56u) |
                 ((gfni_mat & 0x000000000000FF00ULL) << 40u) |
                 ((gfni_mat & 0x0000000000FF0000ULL) << 24u) |
                 ((gfni_mat & 0x00000000FF000000ULL) << 8u)  |
                 ((gfni_mat & 0x000000FF00000000ULL) >> 8u)  |
                 ((gfni_mat & 0x0000FF0000000000ULL) >> 24u) |
                 ((gfni_mat & 0x00FF000000000000ULL) >> 40u) |
                 ((gfni_mat & 0xFF00000000000000ULL) >> 56u);
    uint64_t t = (x ^ (x >> 7u)) & 0x00AA00AA00AA00AAULL;
    x = x ^ t ^ (t << 7u);
    t = (x ^ (x >> 14u)) & 0x0000CCCC0000CCCCULL;
    x = x ^ t ^ (t << 14u);
    t = (x ^ (x >> 28u)) & 0x00000000F0F0F0F0ULL;
    x = x ^ t ^ (t << 28u);

    // Seed bytes 0..7 in one 64-bit word (stages k=0..2), then double 8 bytes/iter (stages k=3..7).
    uint64_t w0 = (x & 0xFFULL) << 8u;
    w0 |= (w0 ^ (((x >> 8u) & 0xFFULL) * 0x0101ULL)) << 16u;
    w0 |= (w0 ^ (((x >> 16u) & 0xFFULL) * 0x01010101ULL)) << 32u;
    store_le64(lut256, w0);
    x >>= 24u;
#if defined(__clang__)
#pragma clang loop vectorize(disable) interleave(disable) unroll(disable)
#endif
    for (uint32_t k = 3u; k < 8u; ++k) {
        const uint64_t ck8 = (x & 0xFFULL) * 0x0101010101010101ULL;
        x >>= 8u;
        const size_t step = size_t{1u} << k;
        WH3_DISABLE_AUTOVEC
        for (size_t off = 0u; off < step; off += 8u) {
            store_le64(lut256 + step + off, load_le64(lut256 + off) ^ ck8);
        }
    }
}

void scalar_panel_matvec_impl(uint8_t* dst_transposed,
                              const uint8_t* src_transposed,
                              const uint64_t* gfni_blocks,
                              uint32_t out_blocks,
                              uint32_t in_blocks,
                              bool accumulate_dst,
                              const uint8_t* lut32 = nullptr) noexcept {
    alignas(8) uint8_t lut256[256];
    for (uint32_t bi = 0u; bi < out_blocks; ++bi) {
        uint8_t* dst_blk = dst_transposed + static_cast<size_t>(bi) * 512u;
        if (!accumulate_dst) {
            std::memset(dst_blk, 0, 512u);
        }
        const uint64_t* row_mats = gfni_blocks + static_cast<size_t>(bi) * in_blocks;
        const uint8_t* lrow = (lut32 != nullptr) ? (lut32 + static_cast<size_t>(bi) * in_blocks * 32u) : nullptr;
        for (uint32_t bj = 0u; bj < in_blocks; ++bj) {
            const uint64_t mat = row_mats[bj];
            if (mat == 0u) continue;
            const uint8_t* src_blk = src_transposed + static_cast<size_t>(bj) * 512u;
            scalar_build_affine_lut256(mat, (lrow != nullptr) ? (lrow + static_cast<size_t>(bj) * 32u) : nullptr, lut256);
            WH3_DISABLE_AUTOVEC
            for (size_t i = 0u; i < 512u; i += 8u) {
                const uint64_t sb = load_le64(src_blk + i);
                const uint64_t mapped =
                    static_cast<uint64_t>(lut256[sb & 0xFFu]) |
                    (static_cast<uint64_t>(lut256[(sb >> 8u) & 0xFFu]) << 8u) |
                    (static_cast<uint64_t>(lut256[(sb >> 16u) & 0xFFu]) << 16u) |
                    (static_cast<uint64_t>(lut256[(sb >> 24u) & 0xFFu]) << 24u) |
                    (static_cast<uint64_t>(lut256[(sb >> 32u) & 0xFFu]) << 32u) |
                    (static_cast<uint64_t>(lut256[(sb >> 40u) & 0xFFu]) << 40u) |
                    (static_cast<uint64_t>(lut256[(sb >> 48u) & 0xFFu]) << 48u) |
                    (static_cast<uint64_t>(lut256[(sb >> 56u) & 0xFFu]) << 56u);
                store_le64(dst_blk + i, load_le64(dst_blk + i) ^ mapped);
            }
        }
    }
}

bool scalar_panel_check_zero(const uint8_t* src_transposed,
                             const uint64_t* gfni_blocks,
                             uint32_t out_blocks,
                             uint32_t in_blocks) noexcept {
    alignas(8) uint8_t lut256_raw[256];
    uint8_t* lut256 = scalar_opaque_ptr(lut256_raw);
    uint64_t acc_raw[64];
    uint64_t* acc = scalar_opaque_ptr(acc_raw);
    for (uint32_t bi = 0u; bi < out_blocks; ++bi) {
        const uint64_t* row_mats = gfni_blocks + static_cast<size_t>(bi) * in_blocks;
        WH3_DISABLE_AUTOVEC
        for (size_t w = 0u; w < 64u; ++w) acc[w] = scalar_no_slp(0u);
        for (uint32_t bj = 0u; bj < in_blocks; ++bj) {
            const uint64_t mat = row_mats[bj];
            if (mat == 0u) continue;
            const uint8_t* src_blk = src_transposed + static_cast<size_t>(bj) * 512u;
            scalar_build_affine_lut256(mat, nullptr, lut256);
            WH3_DISABLE_AUTOVEC
            for (size_t w = 0u; w < 64u; ++w) {
                const uint64_t sb = load_le64(src_blk + w * 8u);
                const uint64_t mapped =
                    static_cast<uint64_t>(lut256[sb & 0xFFu]) |
                    (static_cast<uint64_t>(lut256[(sb >> 8u) & 0xFFu]) << 8u) |
                    (static_cast<uint64_t>(lut256[(sb >> 16u) & 0xFFu]) << 16u) |
                    (static_cast<uint64_t>(lut256[(sb >> 24u) & 0xFFu]) << 24u) |
                    (static_cast<uint64_t>(lut256[(sb >> 32u) & 0xFFu]) << 32u) |
                    (static_cast<uint64_t>(lut256[(sb >> 40u) & 0xFFu]) << 40u) |
                    (static_cast<uint64_t>(lut256[(sb >> 48u) & 0xFFu]) << 48u) |
                    (static_cast<uint64_t>(lut256[(sb >> 56u) & 0xFFu]) << 56u);
                acc[w] = scalar_no_slp(acc[w] ^ mapped);
            }
        }
        uint64_t any = 0u;
        WH3_DISABLE_AUTOVEC
        for (size_t w = 0u; w < 64u; ++w) any = scalar_no_slp(any | acc[w]);
        if (any != 0u) return false;
    }
    return true;
}

void scalar_panel_matvec_64(uint8_t* dst_transposed,
                            const uint8_t* src_transposed,
                            const uint64_t* gfni_blocks,
                            uint32_t out_blocks,
                            uint32_t in_blocks) noexcept {
    scalar_panel_matvec_impl(dst_transposed, src_transposed, gfni_blocks, out_blocks, in_blocks, false);
}

void scalar_panel_matvec_xor_64(uint8_t* dst_transposed,
                                const uint8_t* src_transposed,
                                const uint64_t* gfni_blocks,
                                uint32_t out_blocks,
                                uint32_t in_blocks) noexcept {
    scalar_panel_matvec_impl(dst_transposed, src_transposed, gfni_blocks, out_blocks, in_blocks, true);
}

inline uint64_t gf64_xt_u64(uint64_t a) noexcept {
    const uint64_t hi_mask = 0u - (a >> 63u);
    return scalar_no_slp((a << 1u) ^ (hi_mask & kGf64PolyLocal));
}

// OPT-15c: 4-bit Horner GF(2^64) (0x1B) multiply — precomputes 16-entry multiple table
// for `scalar` once per 64B strip and reduces 4 bits per step via x^64 mod (x^64+x^4+x^3+x+1).
void scalar_gf64_mul_64(uint8_t* dst64, const uint8_t* src64, uint64_t scalar) noexcept {
    static constexpr uint8_t kRed4[16] = {
        0x00u, 0x1Bu, 0x36u, 0x2Du, 0x6Cu, 0x77u, 0x5Au, 0x41u,
        0xD8u, 0xC3u, 0xEEu, 0xF5u, 0xB4u, 0xAFu, 0x82u, 0x99u
    };
    const uint64_t b1 = scalar;
    const uint64_t b2 = gf64_xt_u64(b1);
    const uint64_t b4 = gf64_xt_u64(b2);
    const uint64_t b8 = gf64_xt_u64(b4);
    uint64_t t[16];
    t[0]  = 0u;          t[1]  = b1;
    t[2]  = b2;          t[3]  = b2 ^ b1;
    t[4]  = b4;          t[5]  = b4 ^ b1;
    t[6]  = b4 ^ b2;     t[7]  = b4 ^ t[3];
    t[8]  = b8;          t[9]  = b8 ^ b1;
    t[10] = b8 ^ b2;     t[11] = b8 ^ t[3];
    t[12] = b8 ^ b4;     t[13] = b8 ^ t[5];
    t[14] = b8 ^ t[6];   t[15] = b8 ^ t[7];

    for (size_t i = 0u; i < 64u; i += 8u) {
        const uint64_t a = load_le64(src64 + i);
        uint64_t acc = t[a >> 60u];
        WH3_DISABLE_AUTOVEC
        for (int shift = 56; shift >= 0; shift -= 4) {
            acc = (acc << 4u) ^ static_cast<uint64_t>(kRed4[acc >> 60u]) ^ t[(a >> shift) & 0xFu];
        }
        store_le64(dst64 + i, acc);
    }
}

void scalar_gf64_xt_64(uint8_t* dst64, const uint8_t* src64) noexcept {
    WH3_DISABLE_AUTOVEC
    for (size_t i = 0u; i < 64u; i += 8u) {
        store_le64(dst64 + i, gf64_xt_u64(load_le64(src64 + i)));
    }
}

void scalar_gf64_xt_xor_64(uint8_t* dst64, const uint8_t* src64) noexcept {
    WH3_DISABLE_AUTOVEC
    for (size_t i = 0u; i < 64u; i += 8u) {
        const uint64_t d = load_le64(dst64 + i);
        const uint64_t s = load_le64(src64 + i);
        store_le64(dst64 + i, scalar_no_slp(gf64_xt_u64(d) ^ s));
    }
}

void scalar_gf64_xor_xt_64(uint8_t* dst64, const uint8_t* src64) noexcept {
    WH3_DISABLE_AUTOVEC
    for (size_t i = 0u; i < 64u; i += 8u) {
        const uint64_t d = load_le64(dst64 + i);
        const uint64_t s = load_le64(src64 + i);
        store_le64(dst64 + i, scalar_no_slp(d ^ gf64_xt_u64(s)));
    }
}

void scalar_siphash24_batch(uint64_t k0,
                            uint64_t k1,
                            const uint64_t* msgs,
                            uint64_t* outs,
                            size_t count) noexcept {
    const uint64_t iv0 = 0x736f6d6570736575ULL ^ k0;
    const uint64_t iv1 = 0x646f72616e646f6dULL ^ k1;
    const uint64_t iv2 = 0x6c7967656e657261ULL ^ k0;
    const uint64_t iv3 = 0x7465646279746573ULL ^ k1;
    const uint64_t b = uint64_t{8u} << 56u;

    WH3_DISABLE_AUTOVEC
    for (size_t i = 0u; i < count; ++i) {
        const uint64_t m = msgs[i];
        uint64_t v0 = iv0, v1 = iv1, v2 = iv2, v3 = iv3 ^ m;
        sipround_local(v0, v1, v2, v3);
        sipround_local(v0, v1, v2, v3);
        v0 ^= m;
        v3 ^= b;
        sipround_local(v0, v1, v2, v3);
        sipround_local(v0, v1, v2, v3);
        v0 ^= b;
        v2 ^= 0xFFULL;
        sipround_local(v0, v1, v2, v3);
        sipround_local(v0, v1, v2, v3);
        sipround_local(v0, v1, v2, v3);
        sipround_local(v0, v1, v2, v3);
        outs[i] = v0 ^ v1 ^ v2 ^ v3;
    }
}

void scalar_siphash24_counter_batch(uint64_t k0,
                                    uint64_t k1,
                                    uint64_t ctr_start,
                                    uint64_t* outs,
                                    size_t count) noexcept {
    const uint64_t iv0 = 0x736f6d6570736575ULL ^ k0;
    const uint64_t iv1 = 0x646f72616e646f6dULL ^ k1;
    const uint64_t iv2 = 0x6c7967656e657261ULL ^ k0;
    const uint64_t iv3 = 0x7465646279746573ULL ^ k1;
    const uint64_t b = uint64_t{8u} << 56u;

    WH3_DISABLE_AUTOVEC
    for (size_t i = 0u; i < count; ++i) {
        const uint64_t m = ctr_start + i;
        uint64_t v0 = iv0, v1 = iv1, v2 = iv2, v3 = iv3 ^ m;
        sipround_local(v0, v1, v2, v3);
        sipround_local(v0, v1, v2, v3);
        v0 ^= m;
        v3 ^= b;
        sipround_local(v0, v1, v2, v3);
        sipround_local(v0, v1, v2, v3);
        v0 ^= b;
        v2 ^= 0xFFULL;
        sipround_local(v0, v1, v2, v3);
        sipround_local(v0, v1, v2, v3);
        sipround_local(v0, v1, v2, v3);
        sipround_local(v0, v1, v2, v3);
        outs[i] = v0 ^ v1 ^ v2 ^ v3;
    }
}

template <typename ColIdx>
inline constexpr ColIdx col_sentinel() noexcept {
    return static_cast<ColIdx>(~ColIdx{0u});
}

template <typename ColIdx>
void scalar_sample_pc_support_retry0_impl(uint64_t sup_k0,
                                          uint64_t sup_k1,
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
        WH3_DISABLE_AUTOVEC
        for (size_t i = 0u; i < count; ++i) out_reject_indices[i] = static_cast<uint32_t>(i);
        *out_reject_count = count;
        return;
    }

    const uint64_t iv0 = 0x736f6d6570736575ULL ^ sup_k0;
    const uint64_t iv1 = 0x646f72616e646f6dULL ^ sup_k1;
    const uint64_t iv2 = 0x6c7967656e657261ULL ^ sup_k0;
    const uint64_t iv3 = 0x7465646279746573ULL ^ sup_k1;
    const uint64_t b = uint64_t{8u} << 56u;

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

    auto sip1 = [&](uint64_t m) noexcept -> uint64_t {
        uint64_t v0 = iv0, v1 = iv1, v2 = iv2, v3 = iv3 ^ m;
        sipround_local(v0, v1, v2, v3); sipround_local(v0, v1, v2, v3); v0 ^= m;
        v3 ^= b; sipround_local(v0, v1, v2, v3); sipround_local(v0, v1, v2, v3); v0 ^= b;
        v2 ^= 0xFFULL;
        sipround_local(v0, v1, v2, v3); sipround_local(v0, v1, v2, v3);
        sipround_local(v0, v1, v2, v3); sipround_local(v0, v1, v2, v3);
        return v0 ^ v1 ^ v2 ^ v3;
    };

    size_t rej_cnt = 0u;
    for (size_t i = 0u; i < count; ++i) {
        const uint32_t id = (pkt_ids != nullptr) ? pkt_ids[i] : (id_base + static_cast<uint32_t>(i));
        const uint64_t lo = sip1(static_cast<uint64_t>(id));
        const uint64_t hi = sip1(static_cast<uint64_t>(id) | (uint64_t{1u} << 32u));
        const uint32_t sel = static_cast<uint32_t>(lo & 0x1Fu);
        uint32_t d = 0u, hp = 0u;
        if (sel < rule->sel_t0)      { d = rule->d0_a; hp = rule->d0_p; }
        else if (sel < rule->sel_t1) { d = rule->d1_a; hp = rule->d1_p; }
        else                         { d = rule->d2_a; hp = 0u; }

        ColIdx* dst = out_supp + i * max_supp_deg;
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
            out_reject_indices[rej_cnt++] = static_cast<uint32_t>(i);
        }
    }
    *out_reject_count = rej_cnt;
}

void scalar_sample_pc_support_retry0_u16(uint64_t sup_k0, uint64_t sup_k1, const Wh3SupportRule* rule,
                                         const uint32_t* pkt_ids, uint32_t id_base, size_t count,
                                         uint16_t* out_supp, uint32_t* out_reject_indices,
                                         size_t* out_reject_count) noexcept {
    scalar_sample_pc_support_retry0_impl<uint16_t>(
        sup_k0, sup_k1, rule, pkt_ids, id_base, count, out_supp, out_reject_indices, out_reject_count);
}

void scalar_sample_pc_support_retry0_u32(uint64_t sup_k0, uint64_t sup_k1, const Wh3SupportRule* rule,
                                         const uint32_t* pkt_ids, uint32_t id_base, size_t count,
                                         uint32_t* out_supp, uint32_t* out_reject_indices,
                                         size_t* out_reject_count) noexcept {
    scalar_sample_pc_support_retry0_impl<uint32_t>(
        sup_k0, sup_k1, rule, pkt_ids, id_base, count, out_supp, out_reject_indices, out_reject_count);
}

template <typename ColIdx>
inline void get_plan_row(const Wh3SparseStripPlanT<ColIdx>& plan,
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

template <typename ColIdx>
void scalar_symbolic_f_and_h_impl(const Wh3SparseStripPlanT<ColIdx>* plan,
                                  uint64_t* F_slab,
                                  uint64_t* H_aug,
                                  uint32_t w0,
                                  uint32_t sw,
                                  uint32_t u_words,
                                  uint32_t row_words) noexcept {
    const uint32_t p0 = plan->p0;
    const uint32_t q  = plan->q;
    const uint32_t pkt_count = plan->pkt_count;

    if (plan->max_supp_deg == 5u || plan->max_supp_deg == 6u) {
        const uint32_t max_deg = plan->max_supp_deg;
        const ColIdx* C = plan->C;
        const ColIdx* O = plan->O;
        const ColIdx* rx = plan->rx_supp;
        const uint32_t* pre_off = plan->pre_offsets;
        const ColIdx* pre_cols = plan->pre_cols;

        for (uint32_t step = 0u; step < p0; ++step) {
            uint64_t* dst = F_slab + static_cast<size_t>(C[step]) * sw;
            const uint32_t row = static_cast<uint32_t>(O[step]);
            if (row < pkt_count) {
                const ColIdx* cs = rx + static_cast<size_t>(row) * max_deg;
                const uint64_t* s0 = F_slab + static_cast<size_t>(cs[0]) * sw;
                const uint64_t* s1 = F_slab + static_cast<size_t>(cs[1]) * sw;
                const uint64_t* s2 = F_slab + static_cast<size_t>(cs[2]) * sw;
                const uint64_t* s3 = F_slab + static_cast<size_t>(cs[3]) * sw;
                if (max_deg == 6u && cs[5] != col_sentinel<ColIdx>()) {
                    const uint64_t* s4 = F_slab + static_cast<size_t>(cs[4]) * sw;
                    WH3_DISABLE_AUTOVEC
                    for (uint32_t w = 0u; w < sw; ++w) dst[w] = s0[w] ^ s1[w] ^ s2[w] ^ s3[w] ^ s4[w];
                } else {
                    WH3_DISABLE_AUTOVEC
                    for (uint32_t w = 0u; w < sw; ++w) dst[w] = s0[w] ^ s1[w] ^ s2[w] ^ s3[w];
                }
            } else {
                const uint32_t pr = row - pkt_count;
                const uint32_t beg = pre_off[pr], end = pre_off[pr + 1u];
                if (end <= beg + 1u) {
                    WH3_DISABLE_AUTOVEC
                    for (uint32_t w = 0u; w < sw; ++w) dst[w] = 0u;
                } else {
                    const uint32_t last = end - 1u;
                    const uint64_t* s0 = F_slab + static_cast<size_t>(pre_cols[beg]) * sw;
                    WH3_DISABLE_AUTOVEC
                    for (uint32_t w = 0u; w < sw; ++w) dst[w] = s0[w];
                    for (uint32_t idx = beg + 1u; idx < last; ++idx) {
                        const uint64_t* sr = F_slab + static_cast<size_t>(pre_cols[idx]) * sw;
                        WH3_DISABLE_AUTOVEC
                        for (uint32_t w = 0u; w < sw; ++w) dst[w] ^= sr[w];
                    }
                }
            }
        }
        for (uint32_t m_idx = 0u; m_idx < q; ++m_idx) {
            uint64_t* hrow = H_aug + static_cast<size_t>(m_idx) * row_words;
            uint64_t* hdst = hrow + w0;
            const uint32_t row = static_cast<uint32_t>(O[p0 + m_idx]);
            if (row < pkt_count) {
                const ColIdx* cs = rx + static_cast<size_t>(row) * max_deg;
                const uint64_t* s0 = F_slab + static_cast<size_t>(cs[0]) * sw;
                const uint64_t* s1 = F_slab + static_cast<size_t>(cs[1]) * sw;
                const uint64_t* s2 = F_slab + static_cast<size_t>(cs[2]) * sw;
                const uint64_t* s3 = F_slab + static_cast<size_t>(cs[3]) * sw;
                const uint64_t* s4 = F_slab + static_cast<size_t>(cs[4]) * sw;
                if (max_deg == 6u && cs[5] != col_sentinel<ColIdx>()) {
                    const uint64_t* s5 = F_slab + static_cast<size_t>(cs[5]) * sw;
                    WH3_DISABLE_AUTOVEC
                    for (uint32_t w = 0u; w < sw; ++w) hdst[w] = s0[w] ^ s1[w] ^ s2[w] ^ s3[w] ^ s4[w] ^ s5[w];
                } else {
                    WH3_DISABLE_AUTOVEC
                    for (uint32_t w = 0u; w < sw; ++w) hdst[w] = s0[w] ^ s1[w] ^ s2[w] ^ s3[w] ^ s4[w];
                }
            } else {
                const uint32_t pr = row - pkt_count;
                const uint32_t beg = pre_off[pr], end = pre_off[pr + 1u];
                if (end <= beg) {
                    WH3_DISABLE_AUTOVEC
                    for (uint32_t w = 0u; w < sw; ++w) hdst[w] = 0u;
                } else {
                    const uint64_t* s0 = F_slab + static_cast<size_t>(pre_cols[beg]) * sw;
                    WH3_DISABLE_AUTOVEC
                    for (uint32_t w = 0u; w < sw; ++w) hdst[w] = s0[w];
                    for (uint32_t idx = beg + 1u; idx < end; ++idx) {
                        const uint64_t* sr = F_slab + static_cast<size_t>(pre_cols[idx]) * sw;
                        WH3_DISABLE_AUTOVEC
                        for (uint32_t w = 0u; w < sw; ++w) hdst[w] ^= sr[w];
                    }
                }
            }
            if (w0 == 0u && row_words > u_words) {
                WH3_DISABLE_AUTOVEC
                for (uint32_t w = u_words; w < row_words; ++w) hrow[w] = 0u;
                const uint32_t diag_w = u_words + (m_idx >> 6u);
                if (diag_w < row_words) hrow[diag_w] = uint64_t{1u} << (m_idx & 63u);
            }
        }
        return;
    }

    for (uint32_t step = 0u; step < p0; ++step) {
        const ColIdx piv_col = plan->C[step];
        const uint32_t row = static_cast<uint32_t>(plan->O[step]);
        const ColIdx* rcols = nullptr;
        uint32_t rlen = 0u;
        get_plan_row(*plan, row, &rcols, &rlen);
        uint64_t* dst = F_slab + static_cast<size_t>(piv_col) * sw;
        const uint32_t non_piv = (rlen > 0u) ? (rlen - 1u) : 0u;
        if (non_piv == 0u) {
            WH3_DISABLE_AUTOVEC
            for (uint32_t w = 0u; w < sw; ++w) dst[w] = 0u;
        } else {
            const uint64_t* src0 = F_slab + static_cast<size_t>(rcols[0]) * sw;
            WH3_DISABLE_AUTOVEC
            for (uint32_t w = 0u; w < sw; ++w) dst[w] = src0[w];
            for (uint32_t t = 1u; t < non_piv; ++t) {
                const uint64_t* src = F_slab + static_cast<size_t>(rcols[t]) * sw;
                WH3_DISABLE_AUTOVEC
                for (uint32_t w = 0u; w < sw; ++w) dst[w] ^= src[w];
            }
        }
    }
    for (uint32_t m_idx = 0u; m_idx < q; ++m_idx) {
        const uint32_t row = static_cast<uint32_t>(plan->O[p0 + m_idx]);
        const ColIdx* rcols = nullptr;
        uint32_t rlen = 0u;
        get_plan_row(*plan, row, &rcols, &rlen);
        uint64_t* hrow = H_aug + static_cast<size_t>(m_idx) * row_words;
        uint64_t* hdst = hrow + w0;
        if (rlen == 0u) {
            WH3_DISABLE_AUTOVEC
            for (uint32_t w = 0u; w < sw; ++w) hdst[w] = 0u;
        } else {
            const uint64_t* src0 = F_slab + static_cast<size_t>(rcols[0]) * sw;
            WH3_DISABLE_AUTOVEC
            for (uint32_t w = 0u; w < sw; ++w) hdst[w] = src0[w];
            for (uint32_t t = 1u; t < rlen; ++t) {
                const uint64_t* src = F_slab + static_cast<size_t>(rcols[t]) * sw;
                WH3_DISABLE_AUTOVEC
                for (uint32_t w = 0u; w < sw; ++w) hdst[w] ^= src[w];
            }
        }
        if (w0 == 0u && row_words > u_words) {
            WH3_DISABLE_AUTOVEC
            for (uint32_t w = u_words; w < row_words; ++w) hrow[w] = 0u;
            const uint32_t diag_w = u_words + (m_idx >> 6u);
            if (diag_w < row_words) hrow[diag_w] = uint64_t{1u} << (m_idx & 63u);
        }
    }
}

void scalar_symbolic_f_and_h_u16(const Wh3SparseStripPlanU16* plan, uint64_t* F_slab, uint64_t* H_aug,
                                 uint32_t w0, uint32_t sw, uint32_t u_words, uint32_t row_words) noexcept {
    scalar_symbolic_f_and_h_impl<uint16_t>(plan, F_slab, H_aug, w0, sw, u_words, row_words);
}

void scalar_symbolic_f_and_h_u32(const Wh3SparseStripPlanU32* plan, uint64_t* F_slab, uint64_t* H_aug,
                                 uint32_t w0, uint32_t sw, uint32_t u_words, uint32_t row_words) noexcept {
    scalar_symbolic_f_and_h_impl<uint32_t>(plan, F_slab, H_aug, w0, sw, u_words, row_words);
}

uint32_t scalar_m4ri_rref(uint64_t* H_aug,
                          uint64_t* m4ri_tbl,
                          uint32_t tbl_max_entries,
                          uint8_t* is_piv,
                          uint16_t* piv_cols,
                          uint32_t q,
                          uint32_t u,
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
    uint32_t rank_r = 0u;
    uint32_t col = 0u;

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
            WH3_DISABLE_AUTOVEC
            for (uint32_t p = 0u; p < blk_cnt; ++p) {
                if ((H_aug[static_cast<size_t>(blk_row_start + p) * row_words + cw] & cb) != 0u) {
                    piv_col_bits |= (uint32_t{1u} << p);
                }
            }
            uint32_t piv = q;
            if (piv_col_bits == 0u) {
                WH3_DISABLE_AUTOVEC
                for (uint32_t r = rank_r; r < q; ++r) {
                    if ((H_aug[static_cast<size_t>(r) * row_words + cw] & cb) != 0u) { piv = r; break; }
                }
            } else {
                uint64_t same_word_mask = cb;
                uint32_t other_piv_bits = 0u;
                uint32_t pm = piv_col_bits;
                while (pm != 0u) {
                    const uint32_t p = scalar_ctz64(pm);
                    pm &= (pm - 1u);
                    const uint32_t pc = blk_cols[p];
                    if ((pc >> 6u) == cw) {
                        same_word_mask |= (uint64_t{1u} << (pc & 63u));
                    } else {
                        other_piv_bits |= (uint32_t{1u} << p);
                    }
                }
                if (other_piv_bits == 0u) {
                    WH3_DISABLE_AUTOVEC
                    for (uint32_t r = rank_r; r < q; ++r) {
                        if (scalar_parity64(H_aug[static_cast<size_t>(r) * row_words + cw] & same_word_mask) != 0u) {
                            piv = r;
                            break;
                        }
                    }
                } else {
                    WH3_DISABLE_AUTOVEC
                    for (uint32_t r = rank_r; r < q; ++r) {
                        const uint64_t* rr = H_aug + static_cast<size_t>(r) * row_words;
                        uint32_t bit_val = scalar_parity64(rr[cw] & same_word_mask);
                        uint32_t om = other_piv_bits;
                        while (om != 0u) {
                            const uint32_t p = scalar_ctz64(om);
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
            if (piv != rank_r) {
                uint64_t* ra = H_aug + static_cast<size_t>(rank_r) * row_words;
                uint64_t* rb = H_aug + static_cast<size_t>(piv) * row_words;
                WH3_DISABLE_AUTOVEC
                for (uint32_t w = w_start; w < row_words; ++w) {
                    const uint64_t t = ra[w]; ra[w] = rb[w]; rb[w] = t;
                }
            }
            uint64_t* cur = H_aug + static_cast<size_t>(rank_r) * row_words;
            for (uint32_t p = 0u; p < blk_cnt; ++p) {
                const uint32_t pc = blk_cols[p];
                if ((cur[pc >> 6u] & (uint64_t{1u} << (pc & 63u))) != 0u) {
                    const uint64_t* pr = H_aug + static_cast<size_t>(blk_row_start + p) * row_words;
                    WH3_DISABLE_AUTOVEC
                    for (uint32_t w = w_start; w < row_words; ++w) cur[w] ^= pr[w];
                }
            }
            for (uint32_t p = 0u; p < blk_cnt; ++p) {
                uint64_t* pr = H_aug + static_cast<size_t>(blk_row_start + p) * row_words;
                if ((pr[cw] & cb) != 0u) {
                    WH3_DISABLE_AUTOVEC
                    for (uint32_t w = w_start; w < row_words; ++w) pr[w] ^= cur[w];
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
            WH3_DISABLE_AUTOVEC
            for (uint32_t b = 0u; b < nb; ++b) { cws[b] = blk_cols[b] >> 6u; css[b] = blk_cols[b] & 63u; }
        }

        if (blk_cnt >= 7u && rem_w > 8u) {
            // OPT-09: L1D-pinned right-to-left 8-word (64B) chunked sweep for k=7/8.
            for (uint32_t w_end = row_words; w_end > w_start; ) {
                const uint32_t chunk_w = ((w_end - w_start) >= 8u) ? 8u : (w_end - w_start);
                const uint32_t w_off = w_end - chunk_w;
                w_end = w_off;
                std::memset(m4ri_tbl, 0, static_cast<size_t>(chunk_w) * sizeof(uint64_t));
                uint32_t prev_g = 0u;
                for (uint32_t idx = 1u; idx < tbl_sz; ++idx) {
                    const uint32_t cur_g = idx ^ (idx >> 1u);
                    const uint32_t bit = scalar_ctz64(idx);
                    const uint64_t* pr = H_aug + static_cast<size_t>(blk_row_start + bit) * row_words + w_off;
                    const uint64_t* pt = m4ri_tbl + static_cast<size_t>(prev_g) * chunk_w;
                    uint64_t* dt = m4ri_tbl + static_cast<size_t>(cur_g) * chunk_w;
                    WH3_DISABLE_AUTOVEC
                    for (uint32_t w = 0u; w < chunk_w; ++w) dt[w] = pt[w] ^ pr[w];
                    prev_g = cur_g;
                }
                auto sweep_chunk = [&](uint32_t r_beg, uint32_t r_end) noexcept {
                    for (uint32_t r = r_beg; r < r_end; ++r) {
                        uint64_t* rr = H_aug + static_cast<size_t>(r) * row_words;
                        uint32_t nib = 0u;
                        if (contig) {
                            nib = static_cast<uint32_t>((rr[cw0] >> cs0) & kmask);
                        } else {
                            WH3_DISABLE_AUTOVEC
                            for (uint32_t b = 0u; b < nb; ++b) {
                                nib |= static_cast<uint32_t>((rr[cws[b]] >> css[b]) & 1u) << b;
                            }
                        }
                        if (nib != 0u) {
                            const uint64_t* add_r = m4ri_tbl + static_cast<size_t>(nib) * chunk_w;
                            uint64_t* dst = rr + w_off;
                            WH3_DISABLE_AUTOVEC
                            for (uint32_t w = 0u; w < chunk_w; ++w) dst[w] ^= add_r[w];
                        }
                    }
                };
                sweep_chunk(0u, blk_row_start);
                sweep_chunk(blk_row_end, q);
            }
        } else {
            std::memset(m4ri_tbl, 0, static_cast<size_t>(rem_w) * sizeof(uint64_t));
            uint32_t prev_g = 0u;
            for (uint32_t idx = 1u; idx < tbl_sz; ++idx) {
                const uint32_t cur_g = idx ^ (idx >> 1u);
                const uint32_t bit = scalar_ctz64(idx);
                const uint64_t* pr = H_aug + static_cast<size_t>(blk_row_start + bit) * row_words + w_start;
                const uint64_t* pt = m4ri_tbl + static_cast<size_t>(prev_g) * rem_w;
                uint64_t* dt = m4ri_tbl + static_cast<size_t>(cur_g) * rem_w;
                WH3_DISABLE_AUTOVEC
                for (uint32_t w = 0u; w < rem_w; ++w) dt[w] = pt[w] ^ pr[w];
                prev_g = cur_g;
            }
            auto sweep_range = [&](uint32_t r_beg, uint32_t r_end) noexcept {
                for (uint32_t r = r_beg; r < r_end; ++r) {
                    uint64_t* rr = H_aug + static_cast<size_t>(r) * row_words;
                    uint32_t nib = 0u;
                    if (contig) {
                        nib = static_cast<uint32_t>((rr[cw0] >> cs0) & kmask);
                    } else {
                        WH3_DISABLE_AUTOVEC
                        for (uint32_t b = 0u; b < nb; ++b) {
                            nib |= static_cast<uint32_t>((rr[cws[b]] >> css[b]) & 1u) << b;
                        }
                    }
                    if (nib != 0u) {
                        const uint64_t* add_r = m4ri_tbl + static_cast<size_t>(nib) * rem_w;
                        uint64_t* dst = rr + w_start;
                        WH3_DISABLE_AUTOVEC
                        for (uint32_t w = 0u; w < rem_w; ++w) dst[w] ^= add_r[w];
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
void scalar_reverse_tag_prop_96_impl(const Wh3SparseStripPlanT<ColIdx>* plan,
                                     const Wh3Tag96* tag_R,
                                     Wh3Tag96* TT) noexcept {
    const uint32_t n = plan->n;
    const uint32_t m = plan->m;
    const uint32_t p0 = plan->p0;
    const uint8_t* tc = plan->tag_coords_3;
    const Wh3Tag96* r0_tbl = tag_R;
    const Wh3Tag96* r1_tbl = tag_R + m;
    const Wh3Tag96* r2_tbl = tag_R + static_cast<size_t>(2u * m);
    WH3_DISABLE_AUTOVEC
    for (uint32_t c = 0u; c < n; ++c) {
        const Wh3Tag96& t0 = r0_tbl[tc[0]];
        const Wh3Tag96& t1 = r1_tbl[tc[1]];
        const Wh3Tag96& t2 = r2_tbl[tc[2]];
        uint64_t a01 = t0.a ^ t1.a;
        uint64_t b01 = t0.b ^ t1.b;


#if defined(__clang__) && (defined(__aarch64__) || defined(__arm64__))
        __asm__("" : "+r"(a01), "+r"(b01));
#endif
        TT[c].a = a01 ^ t2.a;
        TT[c].b = b01 ^ t2.b;
        tc += 3u;
    }
    const uint32_t pkt_count = plan->pkt_count;
    for (uint32_t step = p0; step > 0u; --step) {
        const uint32_t k_idx = step - 1u;
        const ColIdx piv_col = plan->C[k_idx];
        const uint32_t row = static_cast<uint32_t>(plan->O[k_idx]);
        const uint64_t ta = TT[piv_col].a;
        const uint64_t tb = TT[piv_col].b;
        if (row < pkt_count &&
            (plan->max_supp_deg == 5u || plan->max_supp_deg == 6u)) {
            const ColIdx* cs = plan->rx_supp + static_cast<size_t>(row) * plan->max_supp_deg;
            TT[cs[0]].a ^= ta; TT[cs[0]].b ^= tb;
            TT[cs[1]].a ^= ta; TT[cs[1]].b ^= tb;
            TT[cs[2]].a ^= ta; TT[cs[2]].b ^= tb;
            TT[cs[3]].a ^= ta; TT[cs[3]].b ^= tb;
            if (plan->max_supp_deg == 6u && cs[5] != col_sentinel<ColIdx>()) {
                TT[cs[4]].a ^= ta; TT[cs[4]].b ^= tb;
            }
        } else {
            const ColIdx* rcols = nullptr;
            uint32_t rlen = 0u;
            get_plan_row(*plan, row, &rcols, &rlen);
            const uint32_t non_piv = (rlen > 0u) ? (rlen - 1u) : 0u;
            for (uint32_t t = 0u; t < non_piv; ++t) {
                const ColIdx col = rcols[t];
                TT[col].a ^= ta;
                TT[col].b ^= tb;
            }
        }
    }
}

void scalar_reverse_tag_prop_96_u16(const Wh3SparseStripPlanU16* plan, const Wh3Tag96* tag_R, Wh3Tag96* TT) noexcept {
    scalar_reverse_tag_prop_96_impl<uint16_t>(plan, tag_R, TT);
}

void scalar_reverse_tag_prop_96_u32(const Wh3SparseStripPlanU32* plan, const Wh3Tag96* tag_R, Wh3Tag96* TT) noexcept {
    scalar_reverse_tag_prop_96_impl<uint32_t>(plan, tag_R, TT);
}

bool scalar_execute_pencil_64(const Wh3PencilSchedule* sched,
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

    if (f == 0u) {
        for (uint32_t r = 0u; r < h; ++r) {
            if (scalar_or_reduce_64(rhs_h_x64 + static_cast<size_t>(r) * 64u) != 0u) {
                return false;
            }
        }
        return true;
    }

    uint8_t* r_cur = scratch64;
    uint8_t* y_buf = scratch64 + static_cast<size_t>(h) * 64u;
    uint8_t* tmp0  = scratch64 + static_cast<size_t>(2u * h) * 64u;
    uint8_t* tmp1  = tmp0 + 64u;

    std::memcpy(r_cur, rhs_h_x64, static_cast<size_t>(h) * 64u);
    std::memset(out_x_f_x64, 0, static_cast<size_t>(f) * 64u);

    for (uint32_t k = 0u; k < num_rec; ++k) {
        const uint8_t* piv_r = r_cur + static_cast<size_t>(sched->rec_piv_row[k]) * 64u;
        uint64_t em = sched->row_map[k];
        while (em != 0u) {
            const uint32_t r = scalar_ctz64(em);
            em &= (em - 1u);
            scalar_xor_64(r_cur + static_cast<size_t>(r) * 64u, piv_r);
        }
    }

    if (m > 0u) {
        for (uint32_t j = 0u; j < m; ++j) {
            uint8_t* dst = y_buf + static_cast<size_t>(j) * 64u;
            std::memset(dst, 0, 64u);
            uint64_t lm = sched->row_map[num_rec + j];
            while (lm != 0u) {
                const uint32_t r = scalar_ctz64(lm);
                lm &= (lm - 1u);
                scalar_xor_64(dst, r_cur + static_cast<size_t>(r) * 64u);
            }
        }

        for (uint32_t ci = sched->num_chains; ci > 0u; --ci) {
            const Wh3KrylovChain& ch = sched->chains[ci - 1u];
            const uint64_t dep_mask = ch.desc & kMask48;
            const uint32_t start = static_cast<uint32_t>((ch.desc >> 48u) & 0x3Fu);
            const uint32_t len   = static_cast<uint32_t>((ch.desc >> 54u) & 0x3Fu);

            std::memcpy(tmp0, y_buf + static_cast<size_t>(start + len - 1u) * 64u, 64u);
            for (uint32_t j = len - 1u; j > 0u; --j) {
                scalar_gf64_xt_xor_64(tmp0, y_buf + static_cast<size_t>(start + j - 1u) * 64u);
            }
            scalar_gf64_mul_64(tmp1, tmp0, ch.p_theta_inv);

            uint64_t earlier = dep_mask & ((uint64_t{1u} << start) - 1u);
            while (earlier != 0u) {
                const uint32_t i = scalar_ctz64(earlier);
                earlier &= (earlier - 1u);
                scalar_xor_64(y_buf + static_cast<size_t>(i) * 64u, tmp1);
            }

            std::memcpy(tmp0, tmp1, 64u);
            for (uint32_t j = len - 1u; j > 0u; --j) {
                uint8_t* slot_j = y_buf + static_cast<size_t>(start + j) * 64u;
                scalar_gf64_xor_xt_64(slot_j, tmp0);
                if (((dep_mask >> (start + j)) & 1u) != 0u) {
                    scalar_xor_64(slot_j, tmp1);
                }
                WH3_DISABLE_AUTOVEC
                for (size_t b = 0u; b < 64u; b += 8u) {
                    const uint64_t va = load_le64(slot_j + b);
                    const uint64_t vb = load_le64(tmp0 + b);
                    store_le64(slot_j + b, vb);
                    store_le64(tmp0 + b, va);
                }
            }
            std::memcpy(y_buf + static_cast<size_t>(start) * 64u, tmp0, 64u);
        }

        for (uint32_t j = 0u; j < m; ++j) {
            uint8_t* dst = out_x_f_x64 + static_cast<size_t>(sched->core_col_map[j]) * 64u;
            uint64_t wm = sched->col_map[num_rec + j];
            while (wm != 0u) {
                const uint32_t c = scalar_ctz64(wm);
                wm &= (wm - 1u);
                scalar_xor_64(dst, y_buf + static_cast<size_t>(c) * 64u);
            }
        }
    }

    for (uint32_t k = num_rec; k > 0u; --k) {
        const uint32_t step = k - 1u;
        std::memcpy(tmp0, r_cur + static_cast<size_t>(sched->rec_piv_row[step]) * 64u, 64u);
        uint64_t am = sched->upper_A[step];
        while (am != 0u) {
            const uint32_t c = scalar_ctz64(am);
            am &= (am - 1u);
            scalar_xor_64(tmp0, out_x_f_x64 + static_cast<size_t>(c) * 64u);
        }
        uint64_t bm = sched->upper_B[step];
        if (bm != 0u) {
            std::memset(tmp1, 0, 64u);
            while (bm != 0u) {
                const uint32_t c = scalar_ctz64(bm);
                bm &= (bm - 1u);
                scalar_xor_64(tmp1, out_x_f_x64 + static_cast<size_t>(c) * 64u);
            }
            scalar_gf64_xor_xt_64(tmp0, tmp1);
        }
        uint64_t vm = sched->col_map[step];
        while (vm != 0u) {
            const uint32_t c = scalar_ctz64(vm);
            vm &= (vm - 1u);
            scalar_xor_64(out_x_f_x64 + static_cast<size_t>(c) * 64u, tmp0);
        }
    }

    if (m + num_rec == h && f == h) {
        return true;
    }
    for (uint32_t r = 0u; r < h; ++r) {
        std::memcpy(tmp0, rhs_h_x64 + static_cast<size_t>(r) * 64u, 64u);
        uint64_t am = orig_A[r];
        while (am != 0u) {
            const uint32_t c = scalar_ctz64(am);
            am &= (am - 1u);
            scalar_xor_64(tmp0, out_x_f_x64 + static_cast<size_t>(c) * 64u);
        }
        uint64_t bm = orig_B[r];
        if (bm != 0u) {
            std::memset(tmp1, 0, 64u);
            while (bm != 0u) {
                const uint32_t c = scalar_ctz64(bm);
                bm &= (bm - 1u);
                scalar_xor_64(tmp1, out_x_f_x64 + static_cast<size_t>(c) * 64u);
            }
            scalar_gf64_xor_xt_64(tmp0, tmp1);
        }
        if (scalar_or_reduce_64(tmp0) != 0u) {
            return false;
        }
    }
    return true;
}

bool scalar_execute_pencil_64_panels(const Wh3PencilSchedule* sched,
                                     const Wh3PencilGfniPanels* /*panels*/,
                                     const uint64_t* orig_A,
                                     const uint64_t* orig_B,
                                     const uint8_t* rhs_h_x64,
                                     uint8_t* out_x_f_x64,
                                     uint8_t* scratch64) noexcept {
    return scalar_execute_pencil_64(sched, orig_A, orig_B, rhs_h_x64, out_x_f_x64, scratch64);
}

template <typename ColIdx, typename Inputs>
bool scalar_solve_strip_64_impl(const Wh3SparseStripPlanT<ColIdx>* plan,
                                Inputs input_ptrs,
                                size_t off,
                                size_t strip_len,
                                uint8_t* d_stripe,
                                uint8_t* w_buf,
                                uint8_t* shared_stage,
                                uint8_t* ab_buf) noexcept {
    if (strip_len > 64u || (strip_len & 7u) != 0u) return false;
    const uint32_t p0 = plan->p0;
    const uint32_t u  = plan->u;
    const uint32_t q  = plan->q;
    const uint32_t m  = plan->m;
    const uint32_t h  = plan->h;
    const uint32_t h2_blk = plan->h2_blk;
    const bool reidx = (plan->reindexed_d_stripe != 0u);
    uint8_t* const d_piv_base = d_stripe + static_cast<size_t>(p0) * 64u;
    // P2-OPT-03 (S6-OPT-01): Write transposed W directly into d_stripe[p0..p0+r_blk*8)
    // whenever reindexed and either rank_r is 8-row aligned or caller aliased w_buf == d_piv_base.
    const bool direct_w = reidx && (w_buf == d_piv_base || (plan->rank_r & 7u) == 0u);
    uint8_t* const w_dst = direct_w ? d_piv_base : w_buf;
    const bool w_overlaps_x = direct_w && ((plan->rank_r & 7u) != 0u);

    auto run_pivots_scalar = [&](uint8_t* buckets_opt) noexcept {
        uint8_t* b0 = buckets_opt;
        uint8_t* b1 = (buckets_opt != nullptr) ? (buckets_opt + static_cast<size_t>(m) * 64u) : nullptr;
        uint8_t* b2 = (buckets_opt != nullptr) ? (buckets_opt + static_cast<size_t>(2u * m) * 64u) : nullptr;
        const uint8_t* tag_coords_3 = plan->tag_coords_3;

        if (plan->has_piv4_tape()) {
            Wh3Piv4Cursor<ColIdx> p4(*plan);
            uint32_t step = 0u;
            for (uint32_t run = 0u; run < plan->num_piv_runs; ++run) {
                const uint32_t end_step = step + plan->piv_run_lens[run];
                for (; step < end_step; ++step) {
                    uint32_t c0, c1, c2, c3;
                    p4.next4(c0, c1, c2, c3);
                    const uint32_t dst_slot = reidx ? step : static_cast<uint32_t>(plan->C[step]);
                    const uint32_t row = static_cast<uint32_t>(plan->O[step]);
                    const ScalarStrip64 vin = sstrip_load_rhs(input_ptrs, plan->pkt_count, row, off, strip_len);
                    const ScalarStrip64 t01 = sstrip_xor(sstrip_load(d_stripe + static_cast<size_t>(c0) * 64u),
                                                         sstrip_load(d_stripe + static_cast<size_t>(c1) * 64u));
                    const ScalarStrip64 t23 = sstrip_xor(sstrip_load(d_stripe + static_cast<size_t>(c2) * 64u),
                                                         sstrip_load(d_stripe + static_cast<size_t>(c3) * 64u));
                    const ScalarStrip64 acc = sstrip_xor(sstrip_xor(t01, t23), vin);
                    sstrip_store(d_stripe + static_cast<size_t>(dst_slot) * 64u, acc);
                    if (buckets_opt != nullptr) {
                        const uint8_t* tc = tag_coords_3 + static_cast<size_t>(dst_slot) * 3u;
                        sstrip_xor_into(b0 + static_cast<size_t>(tc[0]) * 64u, acc);
                        sstrip_xor_into(b1 + static_cast<size_t>(tc[1]) * 64u, acc);
                        sstrip_xor_into(b2 + static_cast<size_t>(tc[2]) * 64u, acc);
                    }
                }
                if (step < p0) {
                    const uint32_t dst_slot = reidx ? step : static_cast<uint32_t>(plan->C[step]);
                    const uint32_t pr = static_cast<uint32_t>(plan->O[step]) - plan->pkt_count;
                    const uint32_t beg = plan->pre_offsets[pr];
                    const uint32_t end = plan->pre_offsets[pr + 1u];
                    ScalarStrip64 acc = sstrip_zero();
                    if (end > beg) {
                        const uint32_t last = end - 1u;
                        for (uint32_t idx = beg; idx < last; ++idx) {
                            acc = sstrip_xor(acc, sstrip_load(d_stripe + static_cast<size_t>(plan->pre_cols[idx]) * 64u));
                        }
                    }
                    sstrip_store(d_stripe + static_cast<size_t>(dst_slot) * 64u, acc);
                    if (buckets_opt != nullptr) {
                        const uint8_t* tc = tag_coords_3 + static_cast<size_t>(dst_slot) * 3u;
                        sstrip_xor_into(b0 + static_cast<size_t>(tc[0]) * 64u, acc);
                        sstrip_xor_into(b1 + static_cast<size_t>(tc[1]) * 64u, acc);
                        sstrip_xor_into(b2 + static_cast<size_t>(tc[2]) * 64u, acc);
                    }
                    ++step;
                }
            }
            return;
        }
        if (plan->piv5_cols != nullptr) {
            const ColIdx* p5 = plan->piv5_cols;
            uint32_t step = 0u;
            for (uint32_t run = 0u; run < plan->num_piv_runs; ++run) {
                const uint32_t end_step = step + plan->piv_run_lens[run];
                for (; step < end_step; ++step) {
                    const uint32_t dst_slot = reidx ? step : static_cast<uint32_t>(plan->C[step]);
                    const uint32_t row = static_cast<uint32_t>(plan->O[step]);
                    const ScalarStrip64 vin = sstrip_load_rhs(input_ptrs, plan->pkt_count, row, off, strip_len);
                    const ScalarStrip64 t01 = sstrip_xor(sstrip_load(d_stripe + static_cast<size_t>(p5[0]) * 64u),
                                                         sstrip_load(d_stripe + static_cast<size_t>(p5[1]) * 64u));
                    const ScalarStrip64 t23 = sstrip_xor(sstrip_load(d_stripe + static_cast<size_t>(p5[2]) * 64u),
                                                         sstrip_load(d_stripe + static_cast<size_t>(p5[3]) * 64u));
                    const ScalarStrip64 t4v = sstrip_xor(sstrip_load(d_stripe + static_cast<size_t>(p5[4]) * 64u), vin);
                    p5 += 5u;
                    const ScalarStrip64 acc = sstrip_xor(sstrip_xor(t01, t23), t4v);
                    sstrip_store(d_stripe + static_cast<size_t>(dst_slot) * 64u, acc);
                    if (buckets_opt != nullptr) {
                        const uint8_t* tc = tag_coords_3 + static_cast<size_t>(dst_slot) * 3u;
                        sstrip_xor_into(b0 + static_cast<size_t>(tc[0]) * 64u, acc);
                        sstrip_xor_into(b1 + static_cast<size_t>(tc[1]) * 64u, acc);
                        sstrip_xor_into(b2 + static_cast<size_t>(tc[2]) * 64u, acc);
                    }
                }
                if (step < p0) {
                    const uint32_t dst_slot = reidx ? step : static_cast<uint32_t>(plan->C[step]);
                    const uint32_t pr = static_cast<uint32_t>(plan->O[step]) - plan->pkt_count;
                    const uint32_t beg = plan->pre_offsets[pr];
                    const uint32_t end = plan->pre_offsets[pr + 1u];
                    ScalarStrip64 acc = sstrip_zero();
                    if (end > beg) {
                        const uint32_t last = end - 1u;
                        for (uint32_t idx = beg; idx < last; ++idx) {
                            acc = sstrip_xor(acc, sstrip_load(d_stripe + static_cast<size_t>(plan->pre_cols[idx]) * 64u));
                        }
                    }
                    sstrip_store(d_stripe + static_cast<size_t>(dst_slot) * 64u, acc);
                    if (buckets_opt != nullptr) {
                        const uint8_t* tc = tag_coords_3 + static_cast<size_t>(dst_slot) * 3u;
                        sstrip_xor_into(b0 + static_cast<size_t>(tc[0]) * 64u, acc);
                        sstrip_xor_into(b1 + static_cast<size_t>(tc[1]) * 64u, acc);
                        sstrip_xor_into(b2 + static_cast<size_t>(tc[2]) * 64u, acc);
                    }
                    ++step;
                }
            }
            return;
        }
        for (uint32_t step = 0u; step < p0; ++step) {
            const uint32_t dst_slot = reidx ? step : static_cast<uint32_t>(plan->C[step]);
            const uint32_t row = static_cast<uint32_t>(plan->O[step]);
            ScalarStrip64 acc = sstrip_load_rhs(input_ptrs, plan->pkt_count, row, off, strip_len);
            const ColIdx* rcols = nullptr;
            uint32_t rlen = 0u;
            get_plan_row(*plan, row, &rcols, &rlen);
            const uint32_t non_piv = (rlen > 0u) ? (rlen - 1u) : 0u;
            for (uint32_t t = 0u; t < non_piv; ++t) {
                acc = sstrip_xor(acc, sstrip_load(d_stripe + static_cast<size_t>(rcols[t]) * 64u));
            }
            sstrip_store(d_stripe + static_cast<size_t>(dst_slot) * 64u, acc);
            if (buckets_opt != nullptr) {
                const uint8_t* tc = tag_coords_3 + static_cast<size_t>(dst_slot) * 3u;
                sstrip_xor_into(b0 + static_cast<size_t>(tc[0]) * 64u, acc);
                sstrip_xor_into(b1 + static_cast<size_t>(tc[1]) * 64u, acc);
                sstrip_xor_into(b2 + static_cast<size_t>(tc[2]) * 64u, acc);
            }
        }
    };

    const bool use_composed_rhs =
        (plan->composed_Z_panels != nullptr && plan->q_chk == 0u &&
         (plan->r_blk == 0u || plan->composed_W_panels != nullptr));

    if (use_composed_rhs) {
        const uint32_t k_blk = (plan->pkt_count + 7u) / 8u;
        for (uint32_t bk = 0u; bk < k_blk; ++bk) {
            const uint32_t base_r = bk * 8u;
            uint8_t* dp = shared_stage + static_cast<size_t>(bk) * 512u;
            for (uint32_t r = 0u; r < 8u; ++r) {
                sstrip_store(dp + static_cast<size_t>(r) * 64u,
                             sstrip_load_rhs(input_ptrs, plan->pkt_count, base_r + r, off, strip_len));
            }
            scalar_transpose_8x64(dp);
        }
        const uint8_t* cz_lut = plan->R_lut32;
        const uint8_t* cw_lut = (cz_lut != nullptr)
            ? (cz_lut + static_cast<size_t>(h2_blk) * k_blk * 32u)
            : nullptr;
        if (plan->r_blk > 0u) {
            scalar_panel_matvec_impl(w_dst, shared_stage, plan->composed_W_panels, plan->r_blk, k_blk, false, cw_lut);
        }
        scalar_panel_matvec_impl(ab_buf, shared_stage, plan->composed_Z_panels, h2_blk, k_blk, false, cz_lut);
        for (uint32_t bi = 0u; bi < h2_blk; ++bi) {
            scalar_transpose_8x64(ab_buf + static_cast<size_t>(bi) * 512u);
        }
    } else {
        if (reidx) {
            if (u > 0u) std::memset(d_stripe + static_cast<size_t>(p0) * 64u, 0, static_cast<size_t>(u) * 64u);
        } else {
            for (uint32_t i = 0u; i < u; ++i) {
                std::memset(d_stripe + static_cast<size_t>(plan->C[p0 + i]) * 64u, 0, 64u);
            }
        }

        const size_t m3_padded = static_cast<size_t>(plan->m3_blk) * 8u;
        std::memset(shared_stage, 0, m3_padded * 64u);
        run_pivots_scalar(shared_stage);
        for (uint32_t bj = 0u; bj < plan->m3_blk; ++bj) {
            scalar_transpose_8x64(shared_stage + static_cast<size_t>(bj) * 512u);
        }
        scalar_panel_matvec_impl(ab_buf, shared_stage, plan->R_panels, h2_blk, plan->m3_blk, false, plan->R_lut32);

        if (q > 0u) {
            const size_t e_padded = static_cast<size_t>(plan->q_blk) * 8u;
            const ColIdx* r5 = plan->res5_cols;
            const ColIdx* r6 = plan->res6_cols;
            for (uint32_t m_idx = 0u; m_idx < q; ++m_idx) {
                const uint32_t row = static_cast<uint32_t>(plan->O[p0 + m_idx]);
                ScalarStrip64 acc = sstrip_load_rhs(input_ptrs, plan->pkt_count, row, off, strip_len);
                if (r5 != nullptr && row < plan->pkt_count) {
                    const ScalarStrip64 t01 = sstrip_xor(sstrip_load(d_stripe + static_cast<size_t>(r5[0]) * 64u),
                                                         sstrip_load(d_stripe + static_cast<size_t>(r5[1]) * 64u));
                    const ScalarStrip64 t23 = sstrip_xor(sstrip_load(d_stripe + static_cast<size_t>(r5[2]) * 64u),
                                                         sstrip_load(d_stripe + static_cast<size_t>(r5[3]) * 64u));
                    acc = sstrip_xor(sstrip_xor(t01, t23),
                                     sstrip_xor(sstrip_load(d_stripe + static_cast<size_t>(r5[4]) * 64u), acc));
                    r5 += 5u;
                } else if (r6 != nullptr && row < plan->pkt_count) {
                    const ScalarStrip64 t01 = sstrip_xor(sstrip_load(d_stripe + static_cast<size_t>(r6[0]) * 64u),
                                                         sstrip_load(d_stripe + static_cast<size_t>(r6[1]) * 64u));
                    const ScalarStrip64 t23 = sstrip_xor(sstrip_load(d_stripe + static_cast<size_t>(r6[2]) * 64u),
                                                         sstrip_load(d_stripe + static_cast<size_t>(r6[3]) * 64u));
                    const ScalarStrip64 t45 = sstrip_xor(sstrip_load(d_stripe + static_cast<size_t>(r6[4]) * 64u),
                                                         sstrip_load(d_stripe + static_cast<size_t>(r6[5]) * 64u));
                    r6 += 6u;
                    acc = sstrip_xor(sstrip_xor(t01, t23), sstrip_xor(t45, acc));
                } else {
                    const ColIdx* rcols = nullptr;
                    uint32_t rlen = 0u;
                    get_plan_row(*plan, row, &rcols, &rlen);
                    for (uint32_t t = 0u; t < rlen; ++t) {
                        acc = sstrip_xor(acc, sstrip_load(d_stripe + static_cast<size_t>(rcols[t]) * 64u));
                    }
                }
                sstrip_store(shared_stage + static_cast<size_t>(m_idx) * 64u, acc);
            }
            if (q < e_padded) {
                std::memset(shared_stage + static_cast<size_t>(q) * 64u, 0, (e_padded - q) * 64u);
            }
            for (uint32_t bj = 0u; bj < plan->q_blk; ++bj) {
                scalar_transpose_8x64(shared_stage + static_cast<size_t>(bj) * 512u);
            }
            if (plan->q_chk > 0u) {
                if (!scalar_panel_check_zero(shared_stage, plan->Q_bot_panels, plan->chk_blk, plan->q_blk)) {
                    return false;
                }
            }
            if (plan->r_blk > 0u) {
                scalar_panel_matvec_impl(w_dst, shared_stage, plan->Q_top_panels, plan->r_blk, plan->q_blk, false);
            }
        }

        if (plan->r_blk > 0u) {
            scalar_panel_matvec_impl(ab_buf, w_dst, plan->U_p_panels, h2_blk, plan->r_blk, true);
        }
        for (uint32_t bi = 0u; bi < h2_blk; ++bi) {
            scalar_transpose_8x64(ab_buf + static_cast<size_t>(bi) * 512u);
        }
    }

    uint8_t* rh_buf = ab_buf;
    uint8_t* if_buf = ab_buf + static_cast<size_t>(h) * 64u;
    for (uint32_t r = 0u; r < h; ++r) {
        scalar_gf64_xor_xt_64(rh_buf + static_cast<size_t>(r) * 64u,
                              if_buf + static_cast<size_t>(r) * 64u);
    }

    if (!scalar_execute_pencil_64(plan->pencil, plan->orig_A, plan->orig_B, rh_buf, if_buf, shared_stage)) {
        return false;
    }
    if (plan->checks_only != 0u) [[unlikely]] return true;
    if (const Wh3OutputProjPlan* proj = plan->out_proj; proj != nullptr) {
        if (plan->free_f > 0u) {
            const size_t f_bytes  = static_cast<size_t>(plan->free_f) * 64u;
            const size_t f_padded = static_cast<size_t>(plan->f_blk) * 512u;
            std::memcpy(shared_stage, if_buf, f_bytes);
            if (f_bytes < f_padded) {
                std::memset(shared_stage + f_bytes, 0, f_padded - f_bytes);
            }
            for (uint32_t bj = 0u; bj < plan->f_blk; ++bj) {
                scalar_transpose_8x64(shared_stage + static_cast<size_t>(bj) * 512u);
            }
            if (!proj->folded && plan->rank_r > 0u) {
                scalar_panel_matvec_impl(w_dst, shared_stage, plan->Y_panels, plan->r_blk, plan->f_blk, true, plan->Y_lut32);
            }
        }
        if (plan->r_blk > 0u) {
            scalar_panel_matvec_impl(ab_buf, w_dst, proj->M_p_panels, proj->m_blk, plan->r_blk, false);
            if (plan->f_blk > 0u) {
                scalar_panel_matvec_impl(ab_buf, shared_stage, proj->M_f_panels, proj->m_blk, plan->f_blk, true);
            }
        } else if (plan->f_blk > 0u) {
            scalar_panel_matvec_impl(ab_buf, shared_stage, proj->M_f_panels, proj->m_blk, plan->f_blk, false);
        } else {
            std::memset(ab_buf, 0, static_cast<size_t>(proj->m_blk) * 512u);
        }
        for (uint32_t bi = 0u; bi < proj->m_blk; ++bi) {
            scalar_transpose_8x64(ab_buf + static_cast<size_t>(bi) * 512u);
        }
        std::memcpy(d_piv_base, ab_buf, static_cast<size_t>(proj->m_rows) * 64u);
        std::memset(d_piv_base + static_cast<size_t>(proj->m_rows) * 64u, 0, 64u);
        return true;
    }

    if (reidx) {
        if (plan->free_f > 0u) {
            if (w_overlaps_x) {
                // Save untransposed free_f strips in shared_stage (always >= (2*h+2)*64 >= free_f*64)
                // before Step 5 transposes if_buf in place and untransposes w_dst.
                std::memcpy(shared_stage, if_buf, static_cast<size_t>(plan->free_f) * 64u);
            } else {
                std::memcpy(d_stripe + static_cast<size_t>(p0 + plan->rank_r) * 64u,
                            if_buf, static_cast<size_t>(plan->free_f) * 64u);
            }
        }
    } else {
        for (uint32_t c = 0u; c < plan->free_f; ++c) {
            std::memcpy(d_stripe + static_cast<size_t>(plan->C[p0 + plan->free_cols[c]]) * 64u,
                        if_buf + static_cast<size_t>(c) * 64u, 64u);
        }
    }

    if (plan->rank_r > 0u) {
        if (plan->free_f > 0u) {
            const size_t f_padded = static_cast<size_t>(plan->f_blk) * 8u;
            if (plan->free_f < f_padded) {
                std::memset(if_buf + static_cast<size_t>(plan->free_f) * 64u, 0, (f_padded - plan->free_f) * 64u);
            }
            for (uint32_t bj = 0u; bj < plan->f_blk; ++bj) {
                scalar_transpose_8x64(if_buf + static_cast<size_t>(bj) * 512u);
            }
            scalar_panel_matvec_impl(w_dst, if_buf, plan->Y_panels, plan->r_blk, plan->f_blk, true, plan->Y_lut32);
        }
        for (uint32_t bi = 0u; bi < plan->r_blk; ++bi) {
            scalar_transpose_8x64(w_dst + static_cast<size_t>(bi) * 512u);
        }
        if (reidx) {
            if (!direct_w) {
                std::memcpy(d_piv_base, w_buf, static_cast<size_t>(plan->rank_r) * 64u);
            }
            if (w_overlaps_x && plan->free_f > 0u) {
                std::memcpy(d_stripe + static_cast<size_t>(p0 + plan->rank_r) * 64u,
                            shared_stage, static_cast<size_t>(plan->free_f) * 64u);
            }
        } else {
            for (uint32_t i = 0u; i < plan->rank_r; ++i) {
                std::memcpy(d_stripe + static_cast<size_t>(plan->C[p0 + plan->piv_cols[i]]) * 64u,
                            w_dst + static_cast<size_t>(i) * 64u, 64u);
            }
        }
    }
    run_pivots_scalar(nullptr);
    return true;
}

template <typename ColIdx, typename Inputs>
#if defined(_MSC_VER)
__declspec(noinline)
#else
__attribute__((noinline))
#endif
bool scalar_solve_strip_64_schur_y_impl(const Wh3SparseStripPlanT<ColIdx>* plan,
                                Inputs input_ptrs,
                                size_t off,
                                size_t strip_len,
                                uint8_t* d_stripe,
                                uint8_t* w_buf,
                                uint8_t* shared_stage,
                                uint8_t* ab_buf) noexcept {
    if (strip_len > 64u || (strip_len & 7u) != 0u) return false;
    const uint32_t p0 = plan->p0;
    const uint32_t u  = plan->u;
    const uint32_t q  = plan->q;
    const uint32_t m  = plan->m;
    const uint32_t h  = plan->h;
    const uint32_t h2_blk = plan->h2_blk;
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

    auto run_schur_scalar = [&](uint8_t* dst_s, bool pass1_to_y, uint8_t* buckets_opt) noexcept {
        uint8_t* b0 = buckets_opt;
        uint8_t* b1 = (buckets_opt != nullptr) ? (buckets_opt + static_cast<size_t>(m) * 64u) : nullptr;
        uint8_t* b2 = (buckets_opt != nullptr) ? (buckets_opt + static_cast<size_t>(2u * m) * 64u) : nullptr;
        const uint8_t* tag_coords_3 = plan->tag_coords_3;
        if (plan->has_piv4_tape()) {
            Wh3Piv4Cursor<ColIdx> p4(*plan);
            uint32_t step = 0u;
            for (uint32_t run = 0u; run < plan->num_piv_runs; ++run) {
                const uint32_t end_step = step + plan->piv_run_lens[run];
                for (; step < end_step; ++step) {
                    uint32_t c0, c1, c2, c3;
                    p4.next4(c0, c1, c2, c3);
                    ScalarStrip64 acc = sstrip_load(d_stripe + static_cast<size_t>(step) * 64u);
                    if (!pass1_to_y || c0 < p0) acc = sstrip_xor(acc, sstrip_load(dst_s + static_cast<size_t>(c0) * 64u));
                    if (!pass1_to_y || c1 < p0) acc = sstrip_xor(acc, sstrip_load(dst_s + static_cast<size_t>(c1) * 64u));
                    if (!pass1_to_y || c2 < p0) acc = sstrip_xor(acc, sstrip_load(dst_s + static_cast<size_t>(c2) * 64u));
                    if (!pass1_to_y || c3 < p0) acc = sstrip_xor(acc, sstrip_load(dst_s + static_cast<size_t>(c3) * 64u));
                    sstrip_store(dst_s + static_cast<size_t>(step) * 64u, acc);
                    if (buckets_opt != nullptr) {
                        const uint8_t* tc = tag_coords_3 + static_cast<size_t>(step) * 3u;
                        sstrip_xor_into(b0 + static_cast<size_t>(tc[0]) * 64u, acc);
                        sstrip_xor_into(b1 + static_cast<size_t>(tc[1]) * 64u, acc);
                        sstrip_xor_into(b2 + static_cast<size_t>(tc[2]) * 64u, acc);
                    }
                }
                if (step < p0) {
                    const uint32_t pr  = static_cast<uint32_t>(plan->O[step]) - plan->pkt_count;
                    const uint32_t beg = plan->pre_offsets[pr];
                    const uint32_t end = plan->pre_offsets[pr + 1u];
                    ScalarStrip64 acc{};
                    if (end > beg) {
                        const uint32_t last = end - 1u;
                        for (uint32_t idx = beg; idx < last; ++idx) {
                            const uint32_t col = static_cast<uint32_t>(plan->pre_cols[idx]);
                            if (!pass1_to_y || col < p0) {
                                acc = sstrip_xor(acc, sstrip_load(dst_s + static_cast<size_t>(col) * 64u));
                            }
                        }
                    }
                    sstrip_store(dst_s + static_cast<size_t>(step) * 64u, acc);
                    if (buckets_opt != nullptr) {
                        const uint8_t* tc = tag_coords_3 + static_cast<size_t>(step) * 3u;
                        sstrip_xor_into(b0 + static_cast<size_t>(tc[0]) * 64u, acc);
                        sstrip_xor_into(b1 + static_cast<size_t>(tc[1]) * 64u, acc);
                        sstrip_xor_into(b2 + static_cast<size_t>(tc[2]) * 64u, acc);
                    }
                    ++step;
                }
            }
            return;
        }
        if (plan->piv5_cols != nullptr) {
            const ColIdx* p5 = plan->piv5_cols;
            uint32_t step = 0u;
            for (uint32_t run = 0u; run < plan->num_piv_runs; ++run) {
                const uint32_t end_step = step + plan->piv_run_lens[run];
                for (; step < end_step; ++step) {
                    ScalarStrip64 acc = sstrip_load(d_stripe + static_cast<size_t>(step) * 64u);
                    for (uint32_t k = 0u; k < 5u; ++k) {
                        const uint32_t col = static_cast<uint32_t>(p5[k]);
                        if (!pass1_to_y || col < p0) {
                            acc = sstrip_xor(acc, sstrip_load(dst_s + static_cast<size_t>(col) * 64u));
                        }
                    }
                    p5 += 5u;
                    sstrip_store(dst_s + static_cast<size_t>(step) * 64u, acc);
                    if (buckets_opt != nullptr) {
                        const uint8_t* tc = tag_coords_3 + static_cast<size_t>(step) * 3u;
                        sstrip_xor_into(b0 + static_cast<size_t>(tc[0]) * 64u, acc);
                        sstrip_xor_into(b1 + static_cast<size_t>(tc[1]) * 64u, acc);
                        sstrip_xor_into(b2 + static_cast<size_t>(tc[2]) * 64u, acc);
                    }
                }
                if (step < p0) {
                    const uint32_t pr  = static_cast<uint32_t>(plan->O[step]) - plan->pkt_count;
                    const uint32_t beg = plan->pre_offsets[pr];
                    const uint32_t end = plan->pre_offsets[pr + 1u];
                    ScalarStrip64 acc{};
                    if (end > beg) {
                        const uint32_t last = end - 1u;
                        for (uint32_t idx = beg; idx < last; ++idx) {
                            const uint32_t col = static_cast<uint32_t>(plan->pre_cols[idx]);
                            if (!pass1_to_y || col < p0) {
                                acc = sstrip_xor(acc, sstrip_load(dst_s + static_cast<size_t>(col) * 64u));
                            }
                        }
                    }
                    sstrip_store(dst_s + static_cast<size_t>(step) * 64u, acc);
                    if (buckets_opt != nullptr) {
                        const uint8_t* tc = tag_coords_3 + static_cast<size_t>(step) * 3u;
                        sstrip_xor_into(b0 + static_cast<size_t>(tc[0]) * 64u, acc);
                        sstrip_xor_into(b1 + static_cast<size_t>(tc[1]) * 64u, acc);
                        sstrip_xor_into(b2 + static_cast<size_t>(tc[2]) * 64u, acc);
                    }
                    ++step;
                }
            }
            return;
        }
        for (uint32_t step = 0u; step < p0; ++step) {
            const uint32_t row = static_cast<uint32_t>(plan->O[step]);
            ScalarStrip64 acc = (row < plan->pkt_count)
                ? sstrip_load(d_stripe + static_cast<size_t>(step) * 64u)
                : ScalarStrip64{};
            const ColIdx* rcols = nullptr;
            uint32_t rlen = 0u;
            get_plan_row(*plan, row, &rcols, &rlen);
            const uint32_t non_piv = (rlen > 0u) ? (rlen - 1u) : 0u;
            for (uint32_t t = 0u; t < non_piv; ++t) {
                const uint32_t col = static_cast<uint32_t>(rcols[t]);
                if (!pass1_to_y || col < p0) {
                    acc = sstrip_xor(acc, sstrip_load(dst_s + static_cast<size_t>(col) * 64u));
                }
            }
            sstrip_store(dst_s + static_cast<size_t>(step) * 64u, acc);
            if (buckets_opt != nullptr) {
                const uint8_t* tc = tag_coords_3 + static_cast<size_t>(step) * 3u;
                sstrip_xor_into(b0 + static_cast<size_t>(tc[0]) * 64u, acc);
                sstrip_xor_into(b1 + static_cast<size_t>(tc[1]) * 64u, acc);
                sstrip_xor_into(b2 + static_cast<size_t>(tc[2]) * 64u, acc);
            }
        }
    };

    auto run_pivots_scalar = [&](uint8_t* buckets_opt) noexcept {
        uint8_t* b0 = buckets_opt;
        uint8_t* b1 = (buckets_opt != nullptr) ? (buckets_opt + static_cast<size_t>(m) * 64u) : nullptr;
        uint8_t* b2 = (buckets_opt != nullptr) ? (buckets_opt + static_cast<size_t>(2u * m) * 64u) : nullptr;
        const uint8_t* tag_coords_3 = plan->tag_coords_3;

        if (plan->has_piv4_tape()) {
            Wh3Piv4Cursor<ColIdx> p4(*plan);
            uint32_t step = 0u;
            for (uint32_t run = 0u; run < plan->num_piv_runs; ++run) {
                const uint32_t end_step = step + plan->piv_run_lens[run];
                for (; step < end_step; ++step) {
                    uint32_t c0, c1, c2, c3;
                    p4.next4(c0, c1, c2, c3);
                    const uint32_t dst_slot = reidx ? step : static_cast<uint32_t>(plan->C[step]);
                    const uint32_t row = static_cast<uint32_t>(plan->O[step]);
                    const ScalarStrip64 vin = sstrip_load_rhs(input_ptrs, plan->pkt_count, row, off, strip_len);
                    const ScalarStrip64 t01 = sstrip_xor(sstrip_load(d_stripe + static_cast<size_t>(c0) * 64u),
                                                         sstrip_load(d_stripe + static_cast<size_t>(c1) * 64u));
                    const ScalarStrip64 t23 = sstrip_xor(sstrip_load(d_stripe + static_cast<size_t>(c2) * 64u),
                                                         sstrip_load(d_stripe + static_cast<size_t>(c3) * 64u));
                    const ScalarStrip64 acc = sstrip_xor(sstrip_xor(t01, t23), vin);
                    sstrip_store(d_stripe + static_cast<size_t>(dst_slot) * 64u, acc);
                    if (buckets_opt != nullptr) {
                        const uint8_t* tc = tag_coords_3 + static_cast<size_t>(dst_slot) * 3u;
                        sstrip_xor_into(b0 + static_cast<size_t>(tc[0]) * 64u, acc);
                        sstrip_xor_into(b1 + static_cast<size_t>(tc[1]) * 64u, acc);
                        sstrip_xor_into(b2 + static_cast<size_t>(tc[2]) * 64u, acc);
                    }
                }
                if (step < p0) {
                    const uint32_t dst_slot = reidx ? step : static_cast<uint32_t>(plan->C[step]);
                    const uint32_t pr = static_cast<uint32_t>(plan->O[step]) - plan->pkt_count;
                    const uint32_t beg = plan->pre_offsets[pr];
                    const uint32_t end = plan->pre_offsets[pr + 1u];
                    ScalarStrip64 acc = sstrip_zero();
                    if (end > beg) {
                        const uint32_t last = end - 1u;
                        for (uint32_t idx = beg; idx < last; ++idx) {
                            acc = sstrip_xor(acc, sstrip_load(d_stripe + static_cast<size_t>(plan->pre_cols[idx]) * 64u));
                        }
                    }
                    sstrip_store(d_stripe + static_cast<size_t>(dst_slot) * 64u, acc);
                    if (buckets_opt != nullptr) {
                        const uint8_t* tc = tag_coords_3 + static_cast<size_t>(dst_slot) * 3u;
                        sstrip_xor_into(b0 + static_cast<size_t>(tc[0]) * 64u, acc);
                        sstrip_xor_into(b1 + static_cast<size_t>(tc[1]) * 64u, acc);
                        sstrip_xor_into(b2 + static_cast<size_t>(tc[2]) * 64u, acc);
                    }
                    ++step;
                }
            }
            return;
        }
        if (plan->piv5_cols != nullptr) {
            const ColIdx* p5 = plan->piv5_cols;
            uint32_t step = 0u;
            for (uint32_t run = 0u; run < plan->num_piv_runs; ++run) {
                const uint32_t end_step = step + plan->piv_run_lens[run];
                for (; step < end_step; ++step) {
                    const uint32_t dst_slot = reidx ? step : static_cast<uint32_t>(plan->C[step]);
                    const uint32_t row = static_cast<uint32_t>(plan->O[step]);
                    const ScalarStrip64 vin = sstrip_load_rhs(input_ptrs, plan->pkt_count, row, off, strip_len);
                    const ScalarStrip64 t01 = sstrip_xor(sstrip_load(d_stripe + static_cast<size_t>(p5[0]) * 64u),
                                                         sstrip_load(d_stripe + static_cast<size_t>(p5[1]) * 64u));
                    const ScalarStrip64 t23 = sstrip_xor(sstrip_load(d_stripe + static_cast<size_t>(p5[2]) * 64u),
                                                         sstrip_load(d_stripe + static_cast<size_t>(p5[3]) * 64u));
                    const ScalarStrip64 t4v = sstrip_xor(sstrip_load(d_stripe + static_cast<size_t>(p5[4]) * 64u), vin);
                    p5 += 5u;
                    const ScalarStrip64 acc = sstrip_xor(sstrip_xor(t01, t23), t4v);
                    sstrip_store(d_stripe + static_cast<size_t>(dst_slot) * 64u, acc);
                    if (buckets_opt != nullptr) {
                        const uint8_t* tc = tag_coords_3 + static_cast<size_t>(dst_slot) * 3u;
                        sstrip_xor_into(b0 + static_cast<size_t>(tc[0]) * 64u, acc);
                        sstrip_xor_into(b1 + static_cast<size_t>(tc[1]) * 64u, acc);
                        sstrip_xor_into(b2 + static_cast<size_t>(tc[2]) * 64u, acc);
                    }
                }
                if (step < p0) {
                    const uint32_t dst_slot = reidx ? step : static_cast<uint32_t>(plan->C[step]);
                    const uint32_t pr = static_cast<uint32_t>(plan->O[step]) - plan->pkt_count;
                    const uint32_t beg = plan->pre_offsets[pr];
                    const uint32_t end = plan->pre_offsets[pr + 1u];
                    ScalarStrip64 acc = sstrip_zero();
                    if (end > beg) {
                        const uint32_t last = end - 1u;
                        for (uint32_t idx = beg; idx < last; ++idx) {
                            acc = sstrip_xor(acc, sstrip_load(d_stripe + static_cast<size_t>(plan->pre_cols[idx]) * 64u));
                        }
                    }
                    sstrip_store(d_stripe + static_cast<size_t>(dst_slot) * 64u, acc);
                    if (buckets_opt != nullptr) {
                        const uint8_t* tc = tag_coords_3 + static_cast<size_t>(dst_slot) * 3u;
                        sstrip_xor_into(b0 + static_cast<size_t>(tc[0]) * 64u, acc);
                        sstrip_xor_into(b1 + static_cast<size_t>(tc[1]) * 64u, acc);
                        sstrip_xor_into(b2 + static_cast<size_t>(tc[2]) * 64u, acc);
                    }
                    ++step;
                }
            }
            return;
        }
        for (uint32_t step = 0u; step < p0; ++step) {
            const uint32_t dst_slot = reidx ? step : static_cast<uint32_t>(plan->C[step]);
            const uint32_t row = static_cast<uint32_t>(plan->O[step]);
            ScalarStrip64 acc = sstrip_load_rhs(input_ptrs, plan->pkt_count, row, off, strip_len);
            const ColIdx* rcols = nullptr;
            uint32_t rlen = 0u;
            get_plan_row(*plan, row, &rcols, &rlen);
            const uint32_t non_piv = (rlen > 0u) ? (rlen - 1u) : 0u;
            for (uint32_t t = 0u; t < non_piv; ++t) {
                acc = sstrip_xor(acc, sstrip_load(d_stripe + static_cast<size_t>(rcols[t]) * 64u));
            }
            sstrip_store(d_stripe + static_cast<size_t>(dst_slot) * 64u, acc);
            if (buckets_opt != nullptr) {
                const uint8_t* tc = tag_coords_3 + static_cast<size_t>(dst_slot) * 3u;
                sstrip_xor_into(b0 + static_cast<size_t>(tc[0]) * 64u, acc);
                sstrip_xor_into(b1 + static_cast<size_t>(tc[1]) * 64u, acc);
                sstrip_xor_into(b2 + static_cast<size_t>(tc[2]) * 64u, acc);
            }
        }
    };

    const bool use_composed_rhs =
        (plan->composed_Z_panels != nullptr && plan->q_chk == 0u &&
         (plan->r_blk == 0u || plan->composed_W_panels != nullptr));

    if (use_composed_rhs) {
        const uint32_t k_blk = (plan->pkt_count + 7u) / 8u;
        for (uint32_t bk = 0u; bk < k_blk; ++bk) {
            const uint32_t base_r = bk * 8u;
            uint8_t* dp = shared_stage + static_cast<size_t>(bk) * 512u;
            for (uint32_t r = 0u; r < 8u; ++r) {
                sstrip_store(dp + static_cast<size_t>(r) * 64u,
                             sstrip_load_rhs(input_ptrs, plan->pkt_count, base_r + r, off, strip_len));
            }
            scalar_transpose_8x64(dp);
        }
        const uint8_t* cz_lut = plan->R_lut32;
        const uint8_t* cw_lut = (cz_lut != nullptr)
            ? (cz_lut + static_cast<size_t>(h2_blk) * k_blk * 32u)
            : nullptr;
        if (plan->r_blk > 0u) {
            scalar_panel_matvec_impl(w_dst, shared_stage, plan->composed_W_panels, plan->r_blk, k_blk, false, cw_lut);
        }
        scalar_panel_matvec_impl(ab_buf, shared_stage, plan->composed_Z_panels, h2_blk, k_blk, false, cz_lut);
        for (uint32_t bi = 0u; bi < h2_blk; ++bi) {
            scalar_transpose_8x64(ab_buf + static_cast<size_t>(bi) * 512u);
        }
    } else {
        const size_t m3_padded = static_cast<size_t>(plan->m3_blk) * 8u;
        std::memset(shared_stage, 0, m3_padded * 64u);
        if (schur_y) {
            if (u > 0u) std::memset(y_stripe + static_cast<size_t>(p0) * 64u, 0, static_cast<size_t>(u) * 64u);
            if (plan->rank_r + plan->free_f < u) {
                std::memset(d_stripe + static_cast<size_t>(p0) * 64u, 0, static_cast<size_t>(u) * 64u);
            }
            run_schur_scalar(y_stripe, true, shared_stage);
        } else {
            if (reidx) {
                if (u > 0u) std::memset(d_stripe + static_cast<size_t>(p0) * 64u, 0, static_cast<size_t>(u) * 64u);
            } else {
                for (uint32_t i = 0u; i < u; ++i) {
                    std::memset(d_stripe + static_cast<size_t>(plan->C[p0 + i]) * 64u, 0, 64u);
                }
            }
            run_pivots_scalar(shared_stage);
        }
        for (uint32_t bj = 0u; bj < plan->m3_blk; ++bj) {
            scalar_transpose_8x64(shared_stage + static_cast<size_t>(bj) * 512u);
        }
        scalar_panel_matvec_impl(ab_buf, shared_stage, plan->R_panels, h2_blk, plan->m3_blk, false, plan->R_lut32);

        const uint8_t* const p1_stripe = schur_y ? y_stripe : d_stripe;
        if (q > 0u) {
            const size_t e_padded = static_cast<size_t>(plan->q_blk) * 8u;
            const ColIdx* r5 = plan->res5_cols;
            const ColIdx* r6 = plan->res6_cols;
            for (uint32_t m_idx = 0u; m_idx < q; ++m_idx) {
                const uint32_t row = static_cast<uint32_t>(plan->O[p0 + m_idx]);
                ScalarStrip64 acc = sstrip_load_rhs(input_ptrs, plan->pkt_count, row, off, strip_len);
                if (r5 != nullptr && row < plan->pkt_count) {
                    const ScalarStrip64 t01 = sstrip_xor(sstrip_load(p1_stripe + static_cast<size_t>(r5[0]) * 64u),
                                                         sstrip_load(p1_stripe + static_cast<size_t>(r5[1]) * 64u));
                    const ScalarStrip64 t23 = sstrip_xor(sstrip_load(p1_stripe + static_cast<size_t>(r5[2]) * 64u),
                                                         sstrip_load(p1_stripe + static_cast<size_t>(r5[3]) * 64u));
                    acc = sstrip_xor(sstrip_xor(t01, t23),
                                     sstrip_xor(sstrip_load(p1_stripe + static_cast<size_t>(r5[4]) * 64u), acc));
                    r5 += 5u;
                } else if (r6 != nullptr && row < plan->pkt_count) {
                    const ScalarStrip64 t01 = sstrip_xor(sstrip_load(p1_stripe + static_cast<size_t>(r6[0]) * 64u),
                                                         sstrip_load(p1_stripe + static_cast<size_t>(r6[1]) * 64u));
                    const ScalarStrip64 t23 = sstrip_xor(sstrip_load(p1_stripe + static_cast<size_t>(r6[2]) * 64u),
                                                         sstrip_load(p1_stripe + static_cast<size_t>(r6[3]) * 64u));
                    const ScalarStrip64 t45 = sstrip_xor(sstrip_load(p1_stripe + static_cast<size_t>(r6[4]) * 64u),
                                                         sstrip_load(p1_stripe + static_cast<size_t>(r6[5]) * 64u));
                    r6 += 6u;
                    acc = sstrip_xor(sstrip_xor(t01, t23), sstrip_xor(t45, acc));
                } else {
                    const ColIdx* rcols = nullptr;
                    uint32_t rlen = 0u;
                    get_plan_row(*plan, row, &rcols, &rlen);
                    for (uint32_t t = 0u; t < rlen; ++t) {
                        acc = sstrip_xor(acc, sstrip_load(p1_stripe + static_cast<size_t>(rcols[t]) * 64u));
                    }
                }
                sstrip_store(shared_stage + static_cast<size_t>(m_idx) * 64u, acc);
            }
            if (q < e_padded) {
                std::memset(shared_stage + static_cast<size_t>(q) * 64u, 0, (e_padded - q) * 64u);
            }
            for (uint32_t bj = 0u; bj < plan->q_blk; ++bj) {
                scalar_transpose_8x64(shared_stage + static_cast<size_t>(bj) * 512u);
            }
            if (plan->q_chk > 0u) {
                if (!scalar_panel_check_zero(shared_stage, plan->Q_bot_panels, plan->chk_blk, plan->q_blk)) {
                    return false;
                }
            }
            if (plan->r_blk > 0u) {
                scalar_panel_matvec_impl(w_dst, shared_stage, plan->Q_top_panels, plan->r_blk, plan->q_blk, false);
            }
        }

        if (plan->r_blk > 0u) {
            scalar_panel_matvec_impl(ab_buf, w_dst, plan->U_p_panels, h2_blk, plan->r_blk, true);
        }
        for (uint32_t bi = 0u; bi < h2_blk; ++bi) {
            scalar_transpose_8x64(ab_buf + static_cast<size_t>(bi) * 512u);
        }
    }

    uint8_t* rh_buf = ab_buf;
    uint8_t* if_buf = ab_buf + static_cast<size_t>(h) * 64u;
    for (uint32_t r = 0u; r < h; ++r) {
        scalar_gf64_xor_xt_64(rh_buf + static_cast<size_t>(r) * 64u,
                              if_buf + static_cast<size_t>(r) * 64u);
    }

    if (!scalar_execute_pencil_64(plan->pencil, plan->orig_A, plan->orig_B, rh_buf, if_buf, shared_stage)) {
        return false;
    }
    if (plan->checks_only != 0u) [[unlikely]] return true;
    if (const Wh3OutputProjPlan* proj = plan->out_proj; proj != nullptr) {
        if (plan->free_f > 0u) {
            const size_t f_bytes  = static_cast<size_t>(plan->free_f) * 64u;
            const size_t f_padded = static_cast<size_t>(plan->f_blk) * 512u;
            std::memcpy(shared_stage, if_buf, f_bytes);
            if (f_bytes < f_padded) {
                std::memset(shared_stage + f_bytes, 0, f_padded - f_bytes);
            }
            for (uint32_t bj = 0u; bj < plan->f_blk; ++bj) {
                scalar_transpose_8x64(shared_stage + static_cast<size_t>(bj) * 512u);
            }
            if (!proj->folded && plan->rank_r > 0u) {
                scalar_panel_matvec_impl(w_dst, shared_stage, plan->Y_panels, plan->r_blk, plan->f_blk, true, plan->Y_lut32);
            }
        }
        if (plan->r_blk > 0u) {
            scalar_panel_matvec_impl(ab_buf, w_dst, proj->M_p_panels, proj->m_blk, plan->r_blk, false);
            if (plan->f_blk > 0u) {
                scalar_panel_matvec_impl(ab_buf, shared_stage, proj->M_f_panels, proj->m_blk, plan->f_blk, true);
            }
        } else if (plan->f_blk > 0u) {
            scalar_panel_matvec_impl(ab_buf, shared_stage, proj->M_f_panels, proj->m_blk, plan->f_blk, false);
        } else {
            std::memset(ab_buf, 0, static_cast<size_t>(proj->m_blk) * 512u);
        }
        for (uint32_t bi = 0u; bi < proj->m_blk; ++bi) {
            scalar_transpose_8x64(ab_buf + static_cast<size_t>(bi) * 512u);
        }
        std::memcpy(d_piv_base, ab_buf, static_cast<size_t>(proj->m_rows) * 64u);
        std::memset(d_piv_base + static_cast<size_t>(proj->m_rows) * 64u, 0, 64u);
        return true;
    }

    if (reidx) {
        if (plan->free_f > 0u) {
            if (w_overlaps_x) {
                // Save untransposed free_f strips in shared_stage (always >= (2*h+2)*64 >= free_f*64)
                // before Step 5 transposes if_buf in place and untransposes w_dst.
                std::memcpy(shared_stage, if_buf, static_cast<size_t>(plan->free_f) * 64u);
            } else {
                std::memcpy(d_stripe + static_cast<size_t>(p0 + plan->rank_r) * 64u,
                            if_buf, static_cast<size_t>(plan->free_f) * 64u);
            }
        }
    } else {
        for (uint32_t c = 0u; c < plan->free_f; ++c) {
            std::memcpy(d_stripe + static_cast<size_t>(plan->C[p0 + plan->free_cols[c]]) * 64u,
                        if_buf + static_cast<size_t>(c) * 64u, 64u);
        }
    }

    if (plan->rank_r > 0u) {
        if (plan->free_f > 0u) {
            const size_t f_padded = static_cast<size_t>(plan->f_blk) * 8u;
            if (plan->free_f < f_padded) {
                std::memset(if_buf + static_cast<size_t>(plan->free_f) * 64u, 0, (f_padded - plan->free_f) * 64u);
            }
            for (uint32_t bj = 0u; bj < plan->f_blk; ++bj) {
                scalar_transpose_8x64(if_buf + static_cast<size_t>(bj) * 512u);
            }
            scalar_panel_matvec_impl(w_dst, if_buf, plan->Y_panels, plan->r_blk, plan->f_blk, true, plan->Y_lut32);
        }
        for (uint32_t bi = 0u; bi < plan->r_blk; ++bi) {
            scalar_transpose_8x64(w_dst + static_cast<size_t>(bi) * 512u);
        }
        if (reidx) {
            if (!direct_w) {
                std::memcpy(d_piv_base, w_buf, static_cast<size_t>(plan->rank_r) * 64u);
            }
            if (w_overlaps_x && plan->free_f > 0u) {
                std::memcpy(d_stripe + static_cast<size_t>(p0 + plan->rank_r) * 64u,
                            shared_stage, static_cast<size_t>(plan->free_f) * 64u);
            }
        } else {
            for (uint32_t i = 0u; i < plan->rank_r; ++i) {
                std::memcpy(d_stripe + static_cast<size_t>(plan->C[p0 + plan->piv_cols[i]]) * 64u,
                            w_dst + static_cast<size_t>(i) * 64u, 64u);
            }
        }
    }
    if (!use_composed_rhs && schur_y) {
        if (u == 0u) {
            std::memcpy(d_stripe, y_stripe, static_cast<size_t>(p0) * 64u);
        } else {
            run_schur_scalar(d_stripe, false, nullptr);
        }
        return true;
    }
    run_pivots_scalar(nullptr);
    return true;
}

bool scalar_solve_strip_64_u16(const Wh3SparseStripPlanU16* plan, const uint8_t* const* input_ptrs,
                               size_t off, size_t strip_len, uint8_t* d_stripe, uint8_t* w_buf,
                               uint8_t* shared_stage, uint8_t* ab_buf) noexcept {
    if ((plan->pad_reidx & WH3_STRIP_FLAG_SCHUR_Y) != 0u) [[unlikely]] {
        return scalar_solve_strip_64_schur_y_impl<uint16_t>(
            plan, input_ptrs, off, strip_len, d_stripe, w_buf, shared_stage, ab_buf);
    }
    if (plan->slot_inputs) {
        return scalar_solve_strip_64_impl<uint16_t>(
        plan, Wh3InputView{plan->slot_inputs}, off, strip_len, d_stripe, w_buf, shared_stage, ab_buf);
    }
    return scalar_solve_strip_64_impl<uint16_t>(
        plan, input_ptrs, off, strip_len, d_stripe, w_buf, shared_stage, ab_buf);
}

bool scalar_solve_strip_64_u32(const Wh3SparseStripPlanU32* plan, const uint8_t* const* input_ptrs,
                               size_t off, size_t strip_len, uint8_t* d_stripe, uint8_t* w_buf,
                               uint8_t* shared_stage, uint8_t* ab_buf) noexcept {
    if ((plan->pad_reidx & WH3_STRIP_FLAG_SCHUR_Y) != 0u) [[unlikely]] {
        return scalar_solve_strip_64_schur_y_impl<uint32_t>(
            plan, input_ptrs, off, strip_len, d_stripe, w_buf, shared_stage, ab_buf);
    }
    return scalar_solve_strip_64_impl<uint32_t>(
        plan, input_ptrs, off, strip_len, d_stripe, w_buf, shared_stage, ab_buf);
}

template <typename ColIdx>
void scalar_emit_sparse_64_impl(const uint8_t* d_stripe,
                                const ColIdx* emit_cols,
                                const uint32_t* dst_indices,
                                size_t count,
                                uint32_t max_supp_deg,
                                void* const* dst_ptrs,
                                uint8_t* dst_base,
                                size_t dst_stride,
                                size_t off,
                                size_t strip_len) noexcept {
    // P2-OPT-05: Strip high flag bits (WH3_EMIT_FLAG_STREAM_NT); scalar uses normal stores.
    const uint32_t deg = max_supp_deg & 0xFFu;
    for (size_t i = 0u; i < count; ++i) {
        const ColIdx* cs = emit_cols + i * deg;
        const ScalarStrip64 t01 = sstrip_xor(sstrip_load(d_stripe + static_cast<size_t>(cs[0]) * 64u),
                                             sstrip_load(d_stripe + static_cast<size_t>(cs[1]) * 64u));
        const ScalarStrip64 t23 = sstrip_xor(sstrip_load(d_stripe + static_cast<size_t>(cs[2]) * 64u),
                                             sstrip_load(d_stripe + static_cast<size_t>(cs[3]) * 64u));
        ScalarStrip64 acc = sstrip_xor(sstrip_xor(t01, t23),
                                       sstrip_load(d_stripe + static_cast<size_t>(cs[4]) * 64u));
        if (deg == 6u && cs[5] != col_sentinel<ColIdx>()) {
            acc = sstrip_xor(acc, sstrip_load(d_stripe + static_cast<size_t>(cs[5]) * 64u));
        }
        const size_t slot = (dst_indices != nullptr) ? static_cast<size_t>(dst_indices[i]) : i;
        uint8_t* dst = (dst_ptrs != nullptr) ? static_cast<uint8_t*>(dst_ptrs[slot]) : (dst_base + slot * dst_stride);
        sstrip_store_len(dst + off, acc, strip_len);
    }
}

void scalar_emit_sparse_64_u16(const uint8_t* d_stripe, const uint16_t* emit_cols, const uint32_t* dst_indices,
                               size_t count, uint32_t max_supp_deg, void* const* dst_ptrs,
                               uint8_t* dst_base, size_t dst_stride, size_t off, size_t strip_len) noexcept {
    scalar_emit_sparse_64_impl<uint16_t>(
        d_stripe, emit_cols, dst_indices, count, max_supp_deg, dst_ptrs, dst_base, dst_stride, off, strip_len);
}

void scalar_emit_sparse_64_u32(const uint8_t* d_stripe, const uint32_t* emit_cols, const uint32_t* dst_indices,
                               size_t count, uint32_t max_supp_deg, void* const* dst_ptrs,
                               uint8_t* dst_base, size_t dst_stride, size_t off, size_t strip_len) noexcept {
    scalar_emit_sparse_64_impl<uint32_t>(
        d_stripe, emit_cols, dst_indices, count, max_supp_deg, dst_ptrs, dst_base, dst_stride, off, strip_len);
}

const Wh3KernelTable kScalarTable = {
    "Scalar",
    static_cast<uint32_t>(WirehairV3Isa_Scalar),
    0u,
    &scalar_xor_row,
    &scalar_xor_row_copy,
    &scalar_gf64_mul_64,
    &scalar_gf64_xt_64,
    &scalar_siphash24_batch,
    &scalar_siphash24_counter_batch,
    &scalar_sample_pc_support_retry0_u16,
    &scalar_sample_pc_support_retry0_u32,
    &scalar_symbolic_f_and_h_u16,
    &scalar_symbolic_f_and_h_u32,
    &scalar_m4ri_rref,
    &scalar_reverse_tag_prop_96_u16,
    &scalar_reverse_tag_prop_96_u32,
    &scalar_solve_strip_64_u16,
    &scalar_solve_strip_64_u32,
    &scalar_emit_sparse_64_u16,
    &scalar_emit_sparse_64_u32
};

[[maybe_unused]] const Wh3IsaTestHooks kScalarTestHooks = {
    "Scalar",
    static_cast<uint32_t>(WirehairV3Isa_Scalar),
    0u,
    &scalar_xor_64,
    &scalar_or_reduce_64,
    &scalar_transpose_8x64,
    &scalar_panel_matvec_64,
    &scalar_panel_matvec_xor_64,
    &scalar_gf64_xt_xor_64,
    &scalar_gf64_xor_xt_64,
    &scalar_execute_pencil_64,
    &scalar_execute_pencil_64_panels
};

// ============================================================================
// Lock-Free Zero-.init_array Runtime CPUID / XGETBV / NEON Dispatcher
// ============================================================================

#if WH3_SCALAR_HAS_X64_CPUID
inline constexpr uint32_t kCapInit       = 1u << 0u;
inline constexpr uint32_t kCapSsse3      = 1u << 1u;
inline constexpr uint32_t kCapSse41      = 1u << 2u;
inline constexpr uint32_t kCapPclmul     = 1u << 3u;
inline constexpr uint32_t kCapPopcnt     = 1u << 4u;
inline constexpr uint32_t kCapAvx2       = 1u << 5u;
inline constexpr uint32_t kCapGfni       = 1u << 6u;
inline constexpr uint32_t kCapVpclmul    = 1u << 7u;
inline constexpr uint32_t kCapAvx512Core = 1u << 8u;

inline void cpuid_ex(uint32_t leaf, uint32_t subleaf, uint32_t out[4]) noexcept {
#if defined(_MSC_VER)
    int cpu_info[4] = {0, 0, 0, 0};
    __cpuidex(cpu_info, static_cast<int>(leaf), static_cast<int>(subleaf));
    for (int i = 0; i < 4; ++i) out[i] = static_cast<uint32_t>(cpu_info[i]);
#else
    __asm__ volatile(
        "cpuid"
        : "=a"(out[0]), "=b"(out[1]), "=c"(out[2]), "=d"(out[3])
        : "a"(leaf), "c"(subleaf));
#endif
}

inline uint64_t xgetbv_0() noexcept {
#if defined(_MSC_VER)
    return _xgetbv(0u);
#else
    uint32_t eax = 0u, edx = 0u;
    __asm__ volatile(".byte 0x0f, 0x01, 0xd0" : "=a"(eax), "=d"(edx) : "c"(0));
    return (static_cast<uint64_t>(edx) << 32u) | eax;
#endif
}

uint32_t detect_x86_caps_bits() noexcept {
    uint32_t bits = kCapInit;
    uint32_t r0[4] = {};
    cpuid_ex(0u, 0u, r0);
    const uint32_t max_leaf = r0[0];
    if (max_leaf < 1u) return bits;

    uint32_t r1[4] = {};
    cpuid_ex(1u, 0u, r1);
    if ((r1[2] >> 1u) & 1u)  bits |= kCapPclmul;
    if ((r1[2] >> 9u) & 1u)  bits |= kCapSsse3;
    if ((r1[2] >> 19u) & 1u) bits |= kCapSse41;
    if ((r1[2] >> 23u) & 1u) bits |= kCapPopcnt;
    const bool osxsave = ((r1[2] >> 27u) & 1u) != 0u;
    const bool avx     = ((r1[2] >> 28u) & 1u) != 0u;

    if (!osxsave || !avx || max_leaf < 7u) return bits;

    const uint64_t xcr0 = xgetbv_0();
    const bool os_avx    = (xcr0 & 0x6ULL) == 0x6ULL;
    const bool os_avx512 = (xcr0 & 0xE6ULL) == 0xE6ULL;
    if (!os_avx) return bits;

    uint32_t r7[4] = {};
    cpuid_ex(7u, 0u, r7);
    if ((r7[1] >> 5u) & 1u)  bits |= kCapAvx2;
    if ((r7[2] >> 8u) & 1u)  bits |= kCapGfni;
    if ((r7[2] >> 10u) & 1u) bits |= kCapVpclmul;

    const bool f512  = ((r7[1] >> 16u) & 1u) != 0u;
    const bool dq512 = ((r7[1] >> 17u) & 1u) != 0u;
    const bool bw512 = ((r7[1] >> 30u) & 1u) != 0u;
    const bool vl512 = ((r7[1] >> 31u) & 1u) != 0u;
    if (os_avx512 && f512 && dq512 && bw512 && vl512) bits |= kCapAvx512Core;
    return bits;
}

std::atomic<uint32_t> g_x86_caps{0u};

inline uint32_t get_x86_caps_bits() noexcept {
    uint32_t b = g_x86_caps.load(std::memory_order_relaxed);
    if ((b & kCapInit) == 0u) {
        b = detect_x86_caps_bits();
        g_x86_caps.store(b, std::memory_order_relaxed);
    }
    return b;
}
#endif

}  // namespace

void wh3_emit_direct_w_scalar(const uint64_t* w_coeffs,
                              const uint8_t* const* src_ptrs,
                              uint32_t k,
                              size_t num_u64_lanes,
                              uint8_t* dst) noexcept {
    if (num_u64_lanes == 0u) return;
    static constexpr uint8_t kRed4[16] = {
        0x00u, 0x1Bu, 0x36u, 0x2Du, 0x6Cu, 0x77u, 0x5Au, 0x41u,
        0xD8u, 0xC3u, 0xEEu, 0xF5u, 0xB4u, 0xAFu, 0x82u, 0x99u
    };
    std::memset(dst, 0, num_u64_lanes * 8u);
    for (uint32_t j = 0u; j < k; ++j) {
        const uint64_t b1 = w_coeffs[j];
        if (b1 == 0ULL) continue;
        const uint8_t* sp = src_ptrs[j];
        if (b1 == 1ULL) {
            scalar_xor_row(dst, sp, num_u64_lanes * 8u);
            continue;
        }
        const uint64_t b2 = gf64_xt_u64(b1);
        const uint64_t b4 = gf64_xt_u64(b2);
        const uint64_t b8 = gf64_xt_u64(b4);
        auto nib_mul = [&](uint64_t nib) noexcept -> uint64_t {
            return ((0ULL - (nib & 1ULL)) & b1) ^
                   ((0ULL - ((nib >> 1u) & 1ULL)) & b2) ^
                   ((0ULL - ((nib >> 2u) & 1ULL)) & b4) ^
                   ((0ULL - ((nib >> 3u) & 1ULL)) & b8);
        };
        WH3_DISABLE_AUTOVEC
        for (size_t l = 0u; l < num_u64_lanes; ++l) {
            const uint64_t a = load_le64(sp + l * 8u);
            if (a == 0ULL) continue;
            uint64_t acc = nib_mul(a >> 60u);
            WH3_DISABLE_AUTOVEC
            for (int shift = 56; shift >= 0; shift -= 4) {
                acc = (acc << 4u) ^ static_cast<uint64_t>(kRed4[acc >> 60u]) ^ nib_mul((a >> shift) & 0xFu);
            }
            store_le64(dst + l * 8u, load_le64(dst + l * 8u) ^ acc);
        }
    }
}

const Wh3KernelTable* get_wh3_kernels_scalar() noexcept {
    return &kScalarTable;
}

#if defined(WH3_TEST_HOOKS)
const Wh3IsaTestHooks* get_wh3_test_hooks_scalar() noexcept {
    return &kScalarTestHooks;
}
#endif

#if !defined(WH3_COMPILED_SSSE3)
const Wh3KernelTable* get_wh3_kernels_ssse3() noexcept { return nullptr; }
#if defined(WH3_TEST_HOOKS)
const Wh3IsaTestHooks* get_wh3_test_hooks_ssse3() noexcept { return nullptr; }
#endif
#endif
#if !defined(WH3_COMPILED_AVX2)
const Wh3KernelTable* get_wh3_kernels_avx2() noexcept { return nullptr; }
#if defined(WH3_TEST_HOOKS)
const Wh3IsaTestHooks* get_wh3_test_hooks_avx2() noexcept { return nullptr; }
#endif
#endif
#if !defined(WH3_COMPILED_AVX2_GFNI)
const Wh3KernelTable* get_wh3_kernels_avx2_gfni() noexcept { return nullptr; }
#if defined(WH3_TEST_HOOKS)
const Wh3IsaTestHooks* get_wh3_test_hooks_avx2_gfni() noexcept { return nullptr; }
#endif
#endif
#if !defined(WH3_COMPILED_AVX512)
const Wh3KernelTable* get_wh3_kernels_avx512() noexcept { return nullptr; }
#if defined(WH3_TEST_HOOKS)
const Wh3IsaTestHooks* get_wh3_test_hooks_avx512() noexcept { return nullptr; }
#endif
#endif
#if !defined(WH3_COMPILED_AVX512_GFNI)
const Wh3KernelTable* get_wh3_kernels_avx512_gfni() noexcept { return nullptr; }
#if defined(WH3_TEST_HOOKS)
const Wh3IsaTestHooks* get_wh3_test_hooks_avx512_gfni() noexcept { return nullptr; }
#endif
#endif
#if !defined(WH3_COMPILED_NEON)
const Wh3KernelTable* get_wh3_kernels_neon() noexcept { return nullptr; }
#if defined(WH3_TEST_HOOKS)
const Wh3IsaTestHooks* get_wh3_test_hooks_neon() noexcept { return nullptr; }
#endif
#endif
#if !defined(WH3_COMPILED_NEON_PMULL)
const Wh3KernelTable* get_wh3_kernels_neon_pmull() noexcept { return nullptr; }
#if defined(WH3_TEST_HOOKS)
const Wh3IsaTestHooks* get_wh3_test_hooks_neon_pmull() noexcept { return nullptr; }
#endif
#endif

namespace {

#if (defined(__aarch64__) || defined(_M_ARM64)) && defined(WH3_COMPILED_NEON) && !WH3_IS_BIG_ENDIAN
enum Arm64Cap : uint32_t {
    kArmReady = 1u << 0,
    kArmNeon  = 1u << 1,
    kArmPmull = 1u << 2,
    kArmSha3  = 1u << 3,
};

#if defined(WH3_HAS_APPLE_SYSCTL)
// `if_missing` applies only when the OS release does not publish `key` (or `legacy`) (`ENOENT`).
// An existing key with value 0 is always honored as unsupported.
bool apple_arm_feature(const char* key, const char* legacy = nullptr, bool if_missing = false) noexcept {
    int value = 0;
    size_t len = sizeof(value);
    if (sysctlbyname(key, &value, &len, nullptr, 0) == 0) {
        return len == sizeof(value) && value != 0;
    }
    if (errno != ENOENT) {
        return false;
    }
    if (legacy != nullptr) {
        value = 0;
        len = sizeof(value);
        if (sysctlbyname(legacy, &value, &len, nullptr, 0) == 0) {
            return len == sizeof(value) && value != 0;
        }
        if (errno != ENOENT) {
            return false;
        }
    }
    return if_missing;
}
#endif

uint32_t detect_arm64_caps_uncached() noexcept {
    uint32_t caps = kArmReady | kArmNeon;
#if defined(WH3_HAS_APPLE_SYSCTL)
    // Every 64-bit Apple ARM CPU implements FEAT_PMULL, while FEAT_* sysctl keys
    // first appeared in iOS 15 / macOS 12; treat ENOENT as present and honor explicit 0.
    if (apple_arm_feature("hw.optional.arm.FEAT_PMULL", "hw.optional.armv8_pmull", true)) caps |= kArmPmull;
    if ((caps & kArmPmull) &&
        apple_arm_feature("hw.optional.arm.FEAT_SHA3", "hw.optional.armv8_2_sha3", false)) caps |= kArmSha3;
#elif defined(WH3_HAS_SYS_AUXV)
#ifdef AT_HWCAP
    constexpr unsigned long kAtHwcap = AT_HWCAP;
#else
    constexpr unsigned long kAtHwcap = 16UL;
#endif
    const unsigned long hwcap = getauxval(kAtHwcap);
    if (!(hwcap & HWCAP_ASIMD)) return kArmReady;
    if (hwcap & HWCAP_PMULL) caps |= kArmPmull;
    if ((caps & kArmPmull) && (hwcap & HWCAP_SHA3)) caps |= kArmSha3;
#elif defined(WH3_HAS_BSD_AUXV)
#ifdef AT_HWCAP
    constexpr int kAtHwcap = AT_HWCAP;
#else
    constexpr int kAtHwcap = 25;
#endif
    unsigned long hwcap = 0;
    if (elf_aux_info(kAtHwcap, &hwcap, sizeof(hwcap)) == 0) {
        if (hwcap & (1UL << 4)) caps |= kArmPmull;
#ifdef HWCAP_SHA3
        constexpr unsigned long kBsdHwcapSha3 = HWCAP_SHA3;
#else
        constexpr unsigned long kBsdHwcapSha3 = (1UL << 17);
#endif
        if ((caps & kArmPmull) && (hwcap & kBsdHwcapSha3)) caps |= kArmSha3;
    }
#elif defined(_WIN32) && !defined(WH3_FREESTANDING_AUDIT) && (!defined(__STDC_HOSTED__) || __STDC_HOSTED__)
    constexpr DWORD kPfArmV8Crypto = 30u;
    constexpr DWORD kPfArmSha3     = 64u;
    if (IsProcessorFeaturePresent(kPfArmV8Crypto)) {
        caps |= kArmPmull | kArmAes;
        if (IsProcessorFeaturePresent(kPfArmSha3)) caps |= kArmSha3;
    }
#endif
    return caps;
}

// The word publishes no dependent data. Concurrent first probes are harmless.
inline uint32_t arm64_caps() noexcept {
#if defined(__GNUC__) || defined(__clang__)
    static uint32_t cached = 0u;
    uint32_t caps = __atomic_load_n(&cached, __ATOMIC_RELAXED);
    if (caps == 0u) {
        caps = detect_arm64_caps_uncached();
        __atomic_store_n(&cached, caps, __ATOMIC_RELAXED);
    }
    return caps;
#else
    static std::atomic<uint32_t> cached{0u};
    uint32_t caps = cached.load(std::memory_order_relaxed);
    if (caps == 0u) {
        caps = detect_arm64_caps_uncached();
        cached.store(caps, std::memory_order_relaxed);
    }
    return caps;
#endif
}
#endif

inline uint32_t preferred_wh3_isa_id(uint32_t isa_override) noexcept {
    if (isa_override > static_cast<uint32_t>(WirehairV3Isa_WASM_SIMD128)) {
        return 0u;
    }
    if (isa_override == static_cast<uint32_t>(WirehairV3Isa_Scalar)) {
        return static_cast<uint32_t>(WirehairV3Isa_Scalar);
    }
#if WH3_IS_BIG_ENDIAN
    // BUG-33: Force portable little-endian-emulating Scalar on big-endian hosts.
    return static_cast<uint32_t>(WirehairV3Isa_Scalar);
#elif WH3_SCALAR_HAS_X64_CPUID
    const uint32_t caps = get_x86_caps_bits();
    constexpr uint32_t kNeedSsse3      = kCapSsse3 | kCapSse41 | kCapPclmul;
    constexpr uint32_t kNeedAvx2       = kCapAvx2 | kCapPclmul;
    constexpr uint32_t kNeedAvx2Gfni   = kCapAvx2 | kCapGfni | kCapPclmul;
    constexpr uint32_t kNeedAvx512     = kCapAvx512Core | kCapAvx2 | kCapPopcnt | kCapPclmul;
    constexpr uint32_t kNeedAvx512Gfni = kCapAvx512Core | kCapAvx2 | kCapPopcnt | kCapGfni | kCapPclmul | kCapVpclmul;
    (void)caps;
    (void)kNeedSsse3;
    (void)kNeedAvx2;
    (void)kNeedAvx2Gfni;
    (void)kNeedAvx512;
    (void)kNeedAvx512Gfni;

    if (isa_override == static_cast<uint32_t>(WirehairV3Isa_Auto)) {
#if defined(WH3_COMPILED_AVX512_GFNI)
        if ((caps & kNeedAvx512Gfni) == kNeedAvx512Gfni) return static_cast<uint32_t>(WirehairV3Isa_AVX512_GFNI);
#endif
#if defined(WH3_COMPILED_AVX512)
        if ((caps & kNeedAvx512) == kNeedAvx512) return static_cast<uint32_t>(WirehairV3Isa_AVX512);
#endif
#if defined(WH3_COMPILED_AVX2_GFNI)
        if ((caps & kNeedAvx2Gfni) == kNeedAvx2Gfni) return static_cast<uint32_t>(WirehairV3Isa_AVX2_GFNI);
#endif
#if defined(WH3_COMPILED_AVX2)
        if ((caps & kNeedAvx2) == kNeedAvx2) return static_cast<uint32_t>(WirehairV3Isa_AVX2);
#endif
#if defined(WH3_COMPILED_SSSE3)
        if ((caps & kNeedSsse3) == kNeedSsse3) return static_cast<uint32_t>(WirehairV3Isa_SSSE3);
#endif
        return static_cast<uint32_t>(WirehairV3Isa_Scalar);
    }

    switch (isa_override) {
        case static_cast<uint32_t>(WirehairV3Isa_SSSE3):
#if defined(WH3_COMPILED_SSSE3)
            return ((caps & kNeedSsse3) == kNeedSsse3)
                ? static_cast<uint32_t>(WirehairV3Isa_SSSE3)
                : static_cast<uint32_t>(WirehairV3Isa_Scalar);
#else
            return static_cast<uint32_t>(WirehairV3Isa_Scalar);
#endif
        case static_cast<uint32_t>(WirehairV3Isa_AVX2):
#if defined(WH3_COMPILED_AVX2)
            return ((caps & kNeedAvx2) == kNeedAvx2)
                ? static_cast<uint32_t>(WirehairV3Isa_AVX2)
                : static_cast<uint32_t>(WirehairV3Isa_Scalar);
#else
            return static_cast<uint32_t>(WirehairV3Isa_Scalar);
#endif
        case static_cast<uint32_t>(WirehairV3Isa_AVX2_GFNI):
#if defined(WH3_COMPILED_AVX2_GFNI)
            return ((caps & kNeedAvx2Gfni) == kNeedAvx2Gfni)
                ? static_cast<uint32_t>(WirehairV3Isa_AVX2_GFNI)
                : static_cast<uint32_t>(WirehairV3Isa_Scalar);
#else
            return static_cast<uint32_t>(WirehairV3Isa_Scalar);
#endif
        case static_cast<uint32_t>(WirehairV3Isa_AVX512):
#if defined(WH3_COMPILED_AVX512)
            return ((caps & kNeedAvx512) == kNeedAvx512)
                ? static_cast<uint32_t>(WirehairV3Isa_AVX512)
                : static_cast<uint32_t>(WirehairV3Isa_Scalar);
#else
            return static_cast<uint32_t>(WirehairV3Isa_Scalar);
#endif
        case static_cast<uint32_t>(WirehairV3Isa_AVX512_GFNI):
#if defined(WH3_COMPILED_AVX512_GFNI)
            return ((caps & kNeedAvx512Gfni) == kNeedAvx512Gfni)
                ? static_cast<uint32_t>(WirehairV3Isa_AVX512_GFNI)
                : static_cast<uint32_t>(WirehairV3Isa_Scalar);
#else
            return static_cast<uint32_t>(WirehairV3Isa_Scalar);
#endif
        default:
            return static_cast<uint32_t>(WirehairV3Isa_Scalar);
    }
#elif (defined(__aarch64__) || defined(_M_ARM64)) && defined(WH3_COMPILED_NEON)
    const uint32_t caps = arm64_caps();
    const bool automatic = isa_override == WirehairV3Isa_Auto;
    // Only PMULL authorizes 64-bit polynomial multiplies. AES, DotProd,
    // I8MM and SVE2 are independent capabilities and never promote a leaf.
#if defined(WH3_COMPILED_NEON_PMULL)
    if (caps & kArmPmull) {
#if defined(WH3_COMPILED_NEON_SHA3)
        if ((automatic || isa_override == WirehairV3Isa_NEON_SHA3) && (caps & kArmSha3))
            return WirehairV3Isa_NEON_SHA3;
#endif
        if (automatic || isa_override == WirehairV3Isa_NEON_PMULL)
            return WirehairV3Isa_NEON_PMULL;
    }
#endif
    if ((automatic || isa_override == WirehairV3Isa_NEON) && (caps & kArmNeon))
        return WirehairV3Isa_NEON;
    return WirehairV3Isa_Scalar;
#elif defined(__wasm__) && defined(WH3_COMPILED_WASM_SIMD128)
    if (isa_override == static_cast<uint32_t>(WirehairV3Isa_Auto) ||
        isa_override == static_cast<uint32_t>(WirehairV3Isa_WASM_SIMD128)) {
        return static_cast<uint32_t>(WirehairV3Isa_WASM_SIMD128);
    }
    return static_cast<uint32_t>(WirehairV3Isa_Scalar);
#else
    (void)isa_override;
    return static_cast<uint32_t>(WirehairV3Isa_Scalar);
#endif
}

inline uint32_t resolve_wh3_isa_id(uint32_t requested) noexcept {
    const uint32_t selected = preferred_wh3_isa_id(requested);
    return (requested == WirehairV3Isa_Auto || selected == requested) ? selected : 0u;
}

}  // namespace

const Wh3KernelTable* select_wh3_kernels(uint32_t isa_override) noexcept {
    switch (resolve_wh3_isa_id(isa_override)) {
        case static_cast<uint32_t>(WirehairV3Isa_Scalar):      return &kScalarTable;
        case static_cast<uint32_t>(WirehairV3Isa_SSSE3):       return get_wh3_kernels_ssse3();
        case static_cast<uint32_t>(WirehairV3Isa_AVX2):        return get_wh3_kernels_avx2();
        case static_cast<uint32_t>(WirehairV3Isa_AVX2_GFNI):   return get_wh3_kernels_avx2_gfni();
        case static_cast<uint32_t>(WirehairV3Isa_AVX512):      return get_wh3_kernels_avx512();
        case static_cast<uint32_t>(WirehairV3Isa_AVX512_GFNI): return get_wh3_kernels_avx512_gfni();
        case static_cast<uint32_t>(WirehairV3Isa_NEON):        return get_wh3_kernels_neon();
        case WirehairV3Isa_NEON_PMULL: return get_wh3_kernels_neon_pmull();
#if defined(WH3_COMPILED_NEON_SHA3)
        case WirehairV3Isa_NEON_SHA3: return get_wh3_kernels_neon_sha3();
#endif
#if defined(WH3_COMPILED_WASM_SIMD128)
        case WirehairV3Isa_WASM_SIMD128: return get_wh3_kernels_wasm_simd128();
#endif
        default:                                               return nullptr;
    }
}

#if defined(WH3_TEST_HOOKS)
const Wh3IsaTestHooks* select_wh3_test_hooks(uint32_t isa_override) noexcept {
    switch (resolve_wh3_isa_id(isa_override)) {
        case static_cast<uint32_t>(WirehairV3Isa_Scalar):      return &kScalarTestHooks;
        case static_cast<uint32_t>(WirehairV3Isa_SSSE3):       return get_wh3_test_hooks_ssse3();
        case static_cast<uint32_t>(WirehairV3Isa_AVX2):        return get_wh3_test_hooks_avx2();
        case static_cast<uint32_t>(WirehairV3Isa_AVX2_GFNI):   return get_wh3_test_hooks_avx2_gfni();
        case static_cast<uint32_t>(WirehairV3Isa_AVX512):      return get_wh3_test_hooks_avx512();
        case static_cast<uint32_t>(WirehairV3Isa_AVX512_GFNI): return get_wh3_test_hooks_avx512_gfni();
        case static_cast<uint32_t>(WirehairV3Isa_NEON):        return get_wh3_test_hooks_neon();
        case WirehairV3Isa_NEON_PMULL: return get_wh3_test_hooks_neon_pmull();
#if defined(WH3_COMPILED_NEON_SHA3)
        case WirehairV3Isa_NEON_SHA3: return get_wh3_test_hooks_neon_sha3();
#endif
#if defined(WH3_COMPILED_WASM_SIMD128)
        case WirehairV3Isa_WASM_SIMD128: return get_wh3_test_hooks_wasm_simd128();
#endif
        default:                                               return nullptr;
    }
}
#endif

Wh3EmitFourFn select_wh3_four_emitter(uint32_t isa_id) noexcept {
    switch (isa_id) {
#if (defined(__x86_64__) || defined(_M_X64)) && !defined(_M_ARM64EC) && !defined(__arm64ec__)
# if defined(WH3_COMPILED_AVX2)
        case WirehairV3Isa_AVX2: return &wh3_emit_four_avx2;
# endif
# if defined(WH3_COMPILED_AVX2_GFNI)
        case WirehairV3Isa_AVX2_GFNI: return &wh3_emit_four_avx2_gfni;
# endif
# if defined(WH3_COMPILED_AVX512)
        case WirehairV3Isa_AVX512: return &wh3_emit_four_avx512;
# endif
# if defined(WH3_COMPILED_AVX512_GFNI)
        case WirehairV3Isa_AVX512_GFNI: return &wh3_emit_four_avx512_gfni;
# endif
#endif
#if (defined(__aarch64__) || defined(_M_ARM64)) && !WH3_IS_BIG_ENDIAN
# if defined(WH3_COMPILED_NEON)
        case WirehairV3Isa_NEON: return &wh3_emit_four_neon;
# endif
# if defined(WH3_COMPILED_NEON_PMULL)
        case WirehairV3Isa_NEON_PMULL: return &wh3_emit_four_neon_pmull;
# endif
# if defined(WH3_COMPILED_NEON_SHA3)
        case WirehairV3Isa_NEON_SHA3: return &wh3_emit_four_neon_sha3;
# endif
#endif
#if defined(__wasm_simd128__) && defined(WH3_COMPILED_WASM_SIMD128)
        case WirehairV3Isa_WASM_SIMD128: return &wh3_emit_four_wasm_simd128;
#endif
        default: return nullptr;
    }
}

Wh3DirectR4DotFn select_wh3_direct_r4_dot(uint32_t isa_id) noexcept {
#if (defined(__x86_64__) || defined(_M_X64)) && !defined(_M_ARM64EC) && !defined(__arm64ec__) && defined(WH3_COMPILED_AVX512_GFNI)
    if (isa_id == static_cast<uint32_t>(WirehairV3Isa_AVX512_GFNI)) {
        return &wh3_direct_r4_dot_avx512_gfni;
    }
#else
    (void)isa_id;
#endif
    return nullptr;
}

Wh3EmitDirectWFn select_wh3_direct_w_emitter(uint32_t isa_id) noexcept {
    switch (isa_id) {
#if (defined(__x86_64__) || defined(_M_X64)) && !defined(_M_ARM64EC) && !defined(__arm64ec__)
# if defined(WH3_COMPILED_SSSE3)
        case static_cast<uint32_t>(WirehairV3Isa_SSSE3):       return &wh3_emit_direct_w_ssse3;
# endif
# if defined(WH3_COMPILED_AVX2)
        case static_cast<uint32_t>(WirehairV3Isa_AVX2):        return &wh3_emit_direct_w_avx2;
# endif
# if defined(WH3_COMPILED_AVX2_GFNI)
        case static_cast<uint32_t>(WirehairV3Isa_AVX2_GFNI):   return &wh3_emit_direct_w_avx2_gfni;
# endif
# if defined(WH3_COMPILED_AVX512)
        case static_cast<uint32_t>(WirehairV3Isa_AVX512):      return &wh3_emit_direct_w_avx512;
# endif
# if defined(WH3_COMPILED_AVX512_GFNI)
        case static_cast<uint32_t>(WirehairV3Isa_AVX512_GFNI): return &wh3_emit_direct_w_avx512_gfni;
# endif
#endif
#if (defined(__aarch64__) || defined(_M_ARM64)) && !WH3_IS_BIG_ENDIAN
# if defined(WH3_COMPILED_NEON)
        case static_cast<uint32_t>(WirehairV3Isa_NEON):        return &wh3_emit_direct_w_neon;
# endif
# if defined(WH3_COMPILED_NEON_PMULL)
        case static_cast<uint32_t>(WirehairV3Isa_NEON_PMULL):  return &wh3_emit_direct_w_neon_pmull;
# endif
# if defined(WH3_COMPILED_NEON_SHA3)
        case static_cast<uint32_t>(WirehairV3Isa_NEON_SHA3):   return &wh3_emit_direct_w_neon_sha3;
# endif
#endif
#if defined(__wasm_simd128__) && defined(WH3_COMPILED_WASM_SIMD128)
        case static_cast<uint32_t>(WirehairV3Isa_WASM_SIMD128): return &wh3_emit_direct_w_wasm_simd128;
#endif
        case static_cast<uint32_t>(WirehairV3Isa_Scalar):
        default:                                               return &wh3_emit_direct_w_scalar;
    }
}

Wh3EmitMultiStripesU16Fn select_wh3_multi_stripes_u16(uint32_t isa_id) noexcept {
    switch (isa_id) {
#if (defined(__x86_64__) || defined(_M_X64)) && !defined(_M_ARM64EC) && !defined(__arm64ec__)
# if defined(WH3_COMPILED_AVX2)
        case WirehairV3Isa_AVX2: return &wh3_emit_multi_stripes_u16_avx2;
# endif
# if defined(WH3_COMPILED_AVX2_GFNI)
        case WirehairV3Isa_AVX2_GFNI: return &wh3_emit_multi_stripes_u16_avx2_gfni;
# endif
# if defined(WH3_COMPILED_AVX512)
        case WirehairV3Isa_AVX512: return &wh3_emit_multi_stripes_u16_avx512;
# endif
# if defined(WH3_COMPILED_AVX512_GFNI)
        case WirehairV3Isa_AVX512_GFNI: return &wh3_emit_multi_stripes_u16_avx512_gfni;
# endif
#endif
#if (defined(__aarch64__) || defined(_M_ARM64)) && !WH3_IS_BIG_ENDIAN
# if defined(WH3_COMPILED_NEON)
        case WirehairV3Isa_NEON: return &wh3_emit_multi_stripes_u16_neon;
# endif
# if defined(WH3_COMPILED_NEON_PMULL)
        case WirehairV3Isa_NEON_PMULL: return &wh3_emit_multi_stripes_u16_neon_pmull;
# endif
# if defined(WH3_COMPILED_NEON_SHA3)
        case WirehairV3Isa_NEON_SHA3: return &wh3_emit_multi_stripes_u16_neon_sha3;
# endif
#endif
        default: return nullptr;
    }
}

Wh3EmitMultiStripesU32Fn select_wh3_multi_stripes_u32(uint32_t isa_id) noexcept {
    switch (isa_id) {
#if (defined(__x86_64__) || defined(_M_X64)) && !defined(_M_ARM64EC) && !defined(__arm64ec__)
# if defined(WH3_COMPILED_AVX2)
        case WirehairV3Isa_AVX2: return &wh3_emit_multi_stripes_u32_avx2;
# endif
# if defined(WH3_COMPILED_AVX2_GFNI)
        case WirehairV3Isa_AVX2_GFNI: return &wh3_emit_multi_stripes_u32_avx2_gfni;
# endif
# if defined(WH3_COMPILED_AVX512)
        case WirehairV3Isa_AVX512: return &wh3_emit_multi_stripes_u32_avx512;
# endif
# if defined(WH3_COMPILED_AVX512_GFNI)
        case WirehairV3Isa_AVX512_GFNI: return &wh3_emit_multi_stripes_u32_avx512_gfni;
# endif
#endif
#if (defined(__aarch64__) || defined(_M_ARM64)) && !WH3_IS_BIG_ENDIAN
# if defined(WH3_COMPILED_NEON)
        case WirehairV3Isa_NEON: return &wh3_emit_multi_stripes_u32_neon;
# endif
# if defined(WH3_COMPILED_NEON_PMULL)
        case WirehairV3Isa_NEON_PMULL: return &wh3_emit_multi_stripes_u32_neon_pmull;
# endif
# if defined(WH3_COMPILED_NEON_SHA3)
        case WirehairV3Isa_NEON_SHA3: return &wh3_emit_multi_stripes_u32_neon_sha3;
# endif
#endif
        default: return nullptr;
    }
}

}  // namespace v3
}  // namespace wirehair
