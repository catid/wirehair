#pragma once

#include "wh3_kernels.hpp"
#include <cstddef>
#include <cstdint>
#include <cstring>
#if defined(_MSC_VER) && defined(_M_X64)
#include <intrin.h>
#endif

namespace wirehair_v3 {

// ============================================================================
// Baseline-Clean Bit Utilities (Zero popcnt / tzcnt / lzcnt SIMD emission!)
// ============================================================================

inline constexpr uint32_t wh3_popcount32(uint32_t x) noexcept {
    x = x - ((x >> 1) & 0x55555555u);
    x = (x & 0x33333333u) + ((x >> 2) & 0x33333333u);
    return (((x + (x >> 4)) & 0x0F0F0F0Fu) * 0x01010101u) >> 24;
}

inline constexpr uint32_t wh3_popcount64(uint64_t x) noexcept {
    return wh3_popcount32(static_cast<uint32_t>(x)) +
           wh3_popcount32(static_cast<uint32_t>(x >> 32));
}

inline constexpr uint32_t wh3_ctz32(uint32_t x) noexcept {
    if (x == 0u) return 32u;
    uint32_t n = 0u;
    if ((x & 0x0000FFFFu) == 0u) { n += 16u; x >>= 16; }
    if ((x & 0x000000FFu) == 0u) { n +=  8u; x >>=  8; }
    if ((x & 0x0000000Fu) == 0u) { n +=  4u; x >>=  4; }
    if ((x & 0x00000003u) == 0u) { n +=  2u; x >>=  2; }
    if ((x & 0x00000001u) == 0u) { n +=  1u; }
    return n;
}

inline constexpr uint32_t wh3_ctz64(uint64_t x) noexcept {
    if (x == 0ULL) return 64u;
    const uint32_t lo = static_cast<uint32_t>(x);
    return (lo != 0u) ? wh3_ctz32(lo) : (32u + wh3_ctz32(static_cast<uint32_t>(x >> 32)));
}

inline constexpr uint32_t wh3_bit_ceil32(uint32_t x) noexcept {
    if (x <= 1u) return 1u;
    --x;
    x |= x >> 1;
    x |= x >> 2;
    x |= x >> 4;
    x |= x >> 8;
    x |= x >> 16;
    return x + 1u;
}

inline constexpr uint32_t wh3_ceil_log2_u32(uint32_t x) noexcept {
    if (x <= 1u) return 1u;
    uint32_t r = 0u;
    uint32_t v = x - 1u;
    while (v > 0u) {
        v >>= 1;
        ++r;
    }
    return r;
}

// ============================================================================
// Portable Exact 128-Bit Unsigned Multiply-High (0% compiler divergence!)
// ============================================================================

inline constexpr uint64_t wh3_umul128_portable(uint64_t a, uint64_t b, uint64_t& out_hi) noexcept {
    const uint64_t a0  = a & 0xFFFFFFFFULL;
    const uint64_t a1  = a >> 32;
    const uint64_t b0  = b & 0xFFFFFFFFULL;
    const uint64_t b1  = b >> 32;
    const uint64_t p00 = a0 * b0;
    const uint64_t p01 = a0 * b1;
    const uint64_t p10 = a1 * b0;
    const uint64_t p11 = a1 * b1;
    const uint64_t mid = (p00 >> 32) + (p01 & 0xFFFFFFFFULL) + (p10 & 0xFFFFFFFFULL);
    out_hi = p11 + (p01 >> 32) + (p10 >> 32) + (mid >> 32);
    return (p00 & 0xFFFFFFFFULL) | (mid << 32);
}

inline uint64_t wh3_umul128(uint64_t a, uint64_t b, uint64_t& out_hi) noexcept {
#if defined(__SIZEOF_INT128__)
    const wh3_u128 prod = static_cast<wh3_u128>(a) * static_cast<wh3_u128>(b);
    out_hi = static_cast<uint64_t>(prod >> 64);
    return static_cast<uint64_t>(prod);
#elif defined(_MSC_VER) && defined(_M_X64)
    return _umul128(a, b, &out_hi);
#else
    return wh3_umul128_portable(a, b, out_hi);
#endif
}

// ============================================================================
// Zero-Allocation 64-Byte Aligned Bump Arena
// ============================================================================

struct Wh3Arena {
    uint8_t* base = nullptr;
    size_t   cap  = 0u;
    size_t   used = 0u;

    static constexpr size_t align_up(size_t n, size_t a = 64u) noexcept {
        return (n + (a - 1u)) & ~(a - 1u);
    }

    static bool add_bytes_checked(size_t& total, size_t count, size_t elem_bytes, size_t align = 64u) noexcept {
        if (count == 0u || elem_bytes == 0u) return true;
        if (count > (~size_t(0)) / elem_bytes) return false;
        const size_t bytes   = count * elem_bytes;
        const size_t aligned = align_up(total, align);
        if (aligned < total || bytes > (~size_t(0)) - aligned) return false;
        total = aligned + bytes;
        return true;
    }

    void* alloc_bytes(size_t n, size_t a = 64u) noexcept {
        const size_t off = align_up(used, a);
        if (off < used || off > cap) return nullptr;
        if (n == 0u) return base + off;
        if (n > cap - off) return nullptr;
        used = off + n;
        return base + off;
    }

    template <typename T>
    T* alloc_array(size_t count, size_t a = 64u) noexcept {
        if (count == 0u) return nullptr;
        if (count > (~size_t(0)) / sizeof(T)) return nullptr;
        return static_cast<T*>(alloc_bytes(count * sizeof(T), a));
    }
};

// ============================================================================
// Deterministic PRNGs, Bijections, 8x64 GF(2^24)* Cube Sketch & Keyed Rotor
// ============================================================================

struct Wh3SplitMix64 {
    uint64_t s;
    explicit constexpr Wh3SplitMix64(uint64_t seed = 1ULL) noexcept : s(seed) {}

    inline constexpr uint64_t next() noexcept {
        uint64_t z = (s += 0x9E3779B97F4A7C15ULL);
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31);
    }

    // Exact 64-bit multiply-high Lemire reduction (bit-exact across GCC, Clang, MSVC & 32-bit!)
    inline uint32_t bound(uint32_t range) noexcept {
        if (range <= 1u) return 0u;
        uint64_t hi = 0ULL;
        wh3_umul128(next(), static_cast<uint64_t>(range), hi);
        return static_cast<uint32_t>(hi);
    }

    inline constexpr uint32_t bound_portable(uint32_t range) noexcept {
        if (range <= 1u) return 0u;
        uint64_t hi = 0ULL;
        wh3_umul128_portable(next(), static_cast<uint64_t>(range), hi);
        return static_cast<uint32_t>(hi);
    }
};

// 24-bit (12+12) 4-round balanced Feistel permutation on [0, 2^24)
inline constexpr uint32_t wh3_feistel24(uint32_t x24, uint64_t key) noexcept {
    uint32_t l = x24 & 0xFFFu;
    uint32_t r = (x24 >> 12) & 0xFFFu;
    for (int rnd = 0; rnd < 4; ++rnd) {
        uint64_t z = ((static_cast<uint64_t>(r) ^ (key >> (rnd * 13))) +
                      0x9E3779B97F4A7C15ULL * static_cast<uint64_t>(rnd + 1));
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        const uint32_t f  = static_cast<uint32_t>(z >> 32) & 0xFFFu;
        const uint32_t nl = r;
        const uint32_t nr = l ^ f;
        l = nl;
        r = nr;
    }
    return l | (r << 12);
}

// Strict bijection {0 .. 2^24 - 2} -> GF(2^24)^* = {1 .. 2^24 - 1}:
// If pi(col + 1) == 0, redirects to pi(0) != 0 (guaranteed unused by any other x >= 1!).
inline constexpr uint32_t wh3_feistel24_nz(uint32_t col, uint64_t key) noexcept {
    uint32_t y = wh3_feistel24((col + 1u) & 0xFFFFFFu, key);
    if (y == 0u) y = wh3_feistel24(0u, key);
    return y;
}

// Multiplication in GF(2^24) = F_2[X] / (X^24 + X^4 + X^3 + X + 1) (0x100001B)
inline constexpr uint32_t wh3_gf24_mul(uint32_t a, uint32_t b) noexcept {
    a &= 0xFFFFFFu;
    b &= 0xFFFFFFu;
    uint32_t res = 0u;
    for (int i = 0; i < 24; ++i) {
        if ((b >> i) & 1u) res ^= a;
        const uint32_t hi = (a >> 23) & 1u;
        a = (a << 1) & 0xFFFFFFu;
        if (hi) a ^= 0x1Bu;
    }
    return res;
}

// L5 Certified 8x64 (512-bucket, 32 KiB L1D) One-Hot GF(2^24)^* Cube Sketch (provable d_min >= 6!):
// Packs 48-bit (v_c, v_c^3) in (GF(2^24)^*)^2 -> 8 x 6-bit bucket indices!
inline constexpr uint64_t wh3_cube8_sketch48(uint32_t col, uint64_t sketch_key) noexcept {
    const uint32_t v  = wh3_feistel24_nz(col, sketch_key);
    const uint32_t v2 = wh3_gf24_mul(v, v);
    const uint32_t v3 = wh3_gf24_mul(v2, v);
    return static_cast<uint64_t>(v) | (static_cast<uint64_t>(v3) << 24);
}

inline constexpr uint32_t wh3_ceil_log2_u64(uint64_t x) noexcept {
    if (x <= 1ULL) return 1u;
    uint32_t r = 0u;
    uint64_t v = x - 1ULL;
    while (v > 0ULL) {
        v >>= 1;
        ++r;
    }
    return r;
}

// 64-bit generalized balanced Feistel permutation on [0, 2^bits) (2 <= bits <= 62)
inline constexpr uint64_t wh3_feistel_u64(uint64_t x, uint32_t bits, uint64_t key) noexcept {
    const uint32_t a_bits = bits >> 1;
    const uint32_t b_bits = bits - a_bits;
    const uint64_t a_mask = (1ULL << a_bits) - 1ULL;
    const uint64_t b_mask = (1ULL << b_bits) - 1ULL;
    uint64_t l = x & a_mask;
    uint64_t r = (x >> a_bits) & b_mask;
    for (int rnd = 0; rnd < 4; ++rnd) {
        uint64_t z1 = (r ^ key) + 0x9E3779B97F4A7C15ULL * static_cast<uint64_t>(2 * rnd + 1);
        z1 = (z1 ^ (z1 >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z1 = (z1 ^ (z1 >> 27)) * 0x94D049BB133111EBULL;
        l ^= (z1 >> 32) & a_mask;

        uint64_t z2 = (l ^ ((key >> 17) | (key << 47))) + 0x94D049BB133111EBULL * static_cast<uint64_t>(2 * rnd + 2);
        z2 = (z2 ^ (z2 >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z2 = (z2 ^ (z2 >> 27)) * 0x94D049BB133111EBULL;
        r ^= (z2 >> 32) & b_mask;
    }
    return l | (r << a_bits);
}

// Exact Black-Rogaway cycle-walked Format-Preserving Bijection on [0, domain) (4 <= domain <= 2^62):
// Maps every x in [0, domain) 1-to-1 and uniformly onto [0, domain) in < 2 expected iterations!
inline constexpr uint64_t wh3_fpe_bijection_u64(uint64_t x, uint64_t domain, uint64_t key) noexcept {
    const uint32_t bits = (domain <= 4ULL) ? 2u : wh3_ceil_log2_u64(domain);
    uint64_t y = wh3_feistel_u64(x, bits, key);
    while (y >= domain) {
        y = wh3_feistel_u64(y, bits, key);
    }
    return y;
}

// Generalized balanced Feistel permutation on [0, 2^bits) (2 <= bits <= 20) for cycle-walked active sampling!
inline constexpr uint32_t wh3_feistel_bits(uint32_t x, uint32_t bits, uint64_t key) noexcept {
    const uint32_t a_bits = bits >> 1;
    const uint32_t b_bits = bits - a_bits;
    const uint32_t a_mask = (1u << a_bits) - 1u;
    const uint32_t b_mask = (1u << b_bits) - 1u;
    uint32_t l = x & a_mask;
    uint32_t r = (x >> a_bits) & b_mask;
    for (int rnd = 0; rnd < 4; ++rnd) {
        // Alternate half widths cleanly: (l:a, r:b) -> (nl = r:b, nr = l ^ F(r):a) -> swap Roles!
        uint64_t z1 = (static_cast<uint64_t>(r) ^ key) + 0x9E3779B97F4A7C15ULL * static_cast<uint64_t>(2 * rnd + 1);
        z1 = (z1 ^ (z1 >> 30)) * 0xBF58476D1CE4E5B9ULL;
        l ^= static_cast<uint32_t>(z1 >> 32) & a_mask;

        uint64_t z2 = (static_cast<uint64_t>(l) ^ (key >> 17)) + 0x94D049BB133111EBULL * static_cast<uint64_t>(2 * rnd + 2);
        z2 = (z2 ^ (z2 >> 27)) * 0x94D049BB133111EBULL;
        r ^= static_cast<uint32_t>(z2 >> 32) & b_mask;
    }
    return l | (r << a_bits);
}

// Exact overflow-safe binomial coefficient C(n, k) for n <= 65,536 and k in {0..4}
inline constexpr uint64_t wh3_binom_small(uint32_t n, uint32_t k) noexcept {
    if (k == 0u) return 1ULL;
    if (n < k)   return 0ULL;
    uint64_t r = n;
    if (k >= 2u) r = (r * (n - 1u)) / 2ULL;
    if (k >= 3u) r = (r * (n - 2u)) / 3ULL;
    if (k >= 4u) r = (r * (n - 3u)) / 4ULL;
    return r;
}

// Exact integer colexicographic unranking of `rank in [0, C(n, k))` -> strictly ascending `out[0..k-1]` (k <= 4, n <= 65536)
inline constexpr void wh3_unrank_small(uint64_t rank, uint32_t n, uint32_t k, uint32_t out_idx[4]) noexcept {
    uint32_t hi_bound = n;
    for (uint32_t rem_k = k; rem_k >= 1u; --rem_k) {
        if (rem_k == 1u) {
            out_idx[0] = static_cast<uint32_t>(rank);
            break;
        }
        uint32_t lo = rem_k - 1u;
        uint32_t hi = hi_bound - 1u;
        while (lo < hi) {
            const uint32_t mid = (lo + hi + 1u) >> 1;
            if (wh3_binom_small(mid, rem_k) <= rank) {
                lo = mid;
            } else {
                hi = mid - 1u;
            }
        }
        out_idx[rem_k - 1u] = lo;
        rank -= wh3_binom_small(lo, rem_k);
        hi_bound = lo;
    }
}

// Certified E1 Independent-Round Keyed Latin Rotor (Two-Partial-Round [q, q+2] Cross-Boundary Bound)
inline uint32_t wh3_keyed_latin_rotor(uint32_t pkt_id, uint32_t L_slots, uint64_t seed) noexcept {
    if (L_slots <= 1u) return 0u;
    const uint32_t mask  = L_slots - 1u;
    const uint32_t phase = pkt_id & mask;
    const uint64_t rnd   = static_cast<uint64_t>(pkt_id) / static_cast<uint64_t>(L_slots);
    uint64_t mix = (rnd * 0x9E3779B97F4A7C15ULL) ^ seed;
    mix = (mix ^ (mix >> 30)) * 0xBF58476D1CE4E5B9ULL;
    const uint32_t odd1 = static_cast<uint32_t>(mix) | 1u;
    const uint32_t odd2 = static_cast<uint32_t>(mix >> 32) | 1u;
    const uint32_t add1 = static_cast<uint32_t>((mix >> 16) ^ (rnd * 0x85EBCA6Bu));
    const uint32_t lgL  = wh3_ctz32(L_slots);
    const uint32_t sh   = (lgL / 2u >= 1u) ? (lgL / 2u) : 1u;
    uint32_t x = (phase * odd1) & mask;
    x ^= (x >> sh);
    x = ((x + add1) * odd2) & mask;
    x ^= (x >> sh);
    return x & mask;
}

// Deterministic 64-bit auxiliary mask [bits 0..11 = H_0 (L_0), bits 12..63 = U (Z)] for column c
inline uint64_t wh3_col_aux_mask64(uint64_t mask_key, uint32_t col_or_dummy) noexcept {
    uint64_t z = mask_key ^ (static_cast<uint64_t>(col_or_dummy) * 0x9E3779B97F4A7C15ULL + 0xBF58476D1CE4E5B9ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

// ============================================================================
// Portable Unconditional Wh3U128 S-TAIL Finite-Field Arithmetic (All 9 Moduli!)
// ============================================================================

struct Wh3U128 {
    uint64_t lo;
    uint64_t hi;

    static constexpr Wh3U128 zero() noexcept { return {0ULL, 0ULL}; }
    static constexpr Wh3U128 from_u64(uint64_t v) noexcept { return {v, 0ULL}; }
    constexpr bool is_zero() const noexcept { return (lo | hi) == 0ULL; }
    constexpr bool operator==(const Wh3U128& o) const noexcept { return lo == o.lo && hi == o.hi; }
    constexpr bool operator!=(const Wh3U128& o) const noexcept { return lo != o.lo || hi != o.hi; }
    constexpr Wh3U128 operator^(const Wh3U128& o) const noexcept { return {lo ^ o.lo, hi ^ o.hi}; }
    constexpr Wh3U128& operator^=(const Wh3U128& o) noexcept { lo ^= o.lo; hi ^= o.hi; return *this; }
    constexpr Wh3U128 operator&(const Wh3U128& o) const noexcept { return {lo & o.lo, hi & o.hi}; }
};

inline constexpr uint32_t wh3_tail_low_poly(uint32_t tail_bytes) noexcept {
    switch (tail_bytes) {
        case  5u: return 0x039u; // x^40  + x^5 + x^4 + x^3 + 1
        case  6u: return 0x02Du; // x^48  + x^5 + x^3 + x^2 + 1
        case  7u: return 0x095u; // x^56  + x^7 + x^4 + x^2 + 1 (E2b certified!)
        case  9u: return 0x05Fu; // x^72  + 0x5F
        case 10u: return 0x0AFu; // x^80  + 0xAF
        case 11u: return 0x03Fu; // x^88  + 0x3F
        case 12u: return 0x06Fu; // x^96  + 0x6F
        case 13u: return 0x01Bu; // x^104 + x^4 + x^3 + x + 1
        case 14u: return 0x039u; // x^112 + x^5 + x^4 + x^3 + 1
        default:  return 0x01Bu;
    }
}

inline constexpr Wh3U128 wh3_tail_mask(uint32_t tail_bytes) noexcept {
    const uint32_t deg = tail_bytes * 8u;
    if (deg < 64u)  return {(1ULL << deg) - 1ULL, 0ULL};
    if (deg == 64u) return {~0ULL, 0ULL};
    return {~0ULL, (1ULL << (deg - 64u)) - 1ULL};
}

inline Wh3U128 wh3_tail_load(const uint8_t* p, uint32_t tail_bytes) noexcept {
    Wh3U128 v{};
    const uint32_t lo_n = (tail_bytes < 8u) ? tail_bytes : 8u;
    for (uint32_t i = 0; i < lo_n; ++i) {
        v.lo |= static_cast<uint64_t>(p[i]) << (8u * i);
    }
    for (uint32_t i = 8u; i < tail_bytes; ++i) {
        v.hi |= static_cast<uint64_t>(p[i]) << (8u * (i - 8u));
    }
    return v;
}

inline void wh3_tail_store(uint8_t* p, Wh3U128 v, uint32_t tail_bytes) noexcept {
    const uint32_t lo_n = (tail_bytes < 8u) ? tail_bytes : 8u;
    for (uint32_t i = 0; i < lo_n; ++i) {
        p[i] = static_cast<uint8_t>((v.lo >> (8u * i)) & 0xFFu);
    }
    for (uint32_t i = 8u; i < tail_bytes; ++i) {
        p[i] = static_cast<uint8_t>((v.hi >> (8u * (i - 8u))) & 0xFFu);
    }
}

inline constexpr Wh3U128 wh3_tail_xtime(Wh3U128 x, uint32_t deg, uint64_t poly) noexcept {
    if (deg <= 64u) {
        const uint64_t hi_bit = (x.lo >> (deg - 1u)) & 1ULL;
        const uint64_t m = (deg == 64u) ? ~0ULL : ((1ULL << deg) - 1ULL);
        x.lo = (x.lo << 1) & m;
        x.hi = 0ULL;
        if (hi_bit) x.lo ^= poly;
        return x;
    }
    const uint64_t hi_bit = (x.hi >> (deg - 65u)) & 1ULL;
    const uint64_t m_hi   = (1ULL << (deg - 64u)) - 1ULL;
    x.hi = ((x.hi << 1) | (x.lo >> 63)) & m_hi;
    x.lo <<= 1;
    if (hi_bit) x.lo ^= poly;
    return x;
}

inline constexpr Wh3U128 wh3_tail_mul(Wh3U128 a, Wh3U128 b, uint32_t tail_bytes) noexcept {
    const uint32_t deg  = tail_bytes * 8u;
    const Wh3U128  mask = wh3_tail_mask(tail_bytes);
    const uint64_t poly = wh3_tail_low_poly(tail_bytes);
    a = a & mask;
    b = b & mask;
    if (a.is_zero() || b.is_zero()) return Wh3U128::zero();

    Wh3U128 tab[16];
    tab[0] = Wh3U128::zero();
    tab[1] = a;
    tab[2] = wh3_tail_xtime(tab[1], deg, poly);
    tab[4] = wh3_tail_xtime(tab[2], deg, poly);
    tab[8] = wh3_tail_xtime(tab[4], deg, poly);
    for (uint32_t m = 3u; m < 16u; ++m) {
        if ((m & (m - 1u)) != 0u) {
            const uint32_t lsb = m & (0u - m);
            tab[m] = tab[m ^ lsb] ^ tab[lsb];
        }
    }

    const int num_nibs = static_cast<int>(tail_bytes * 2u);
    Wh3U128 res{};
    for (int nib = num_nibs - 1; nib >= 0; --nib) {
        if (nib != num_nibs - 1) {
            res = wh3_tail_xtime(wh3_tail_xtime(wh3_tail_xtime(wh3_tail_xtime(res, deg, poly), deg, poly), deg, poly), deg, poly);
        }
        const uint32_t bit_pos = static_cast<uint32_t>(nib) * 4u;
        const uint32_t idx = (bit_pos < 64u)
            ? static_cast<uint32_t>((b.lo >> bit_pos) & 0xFULL)
            : static_cast<uint32_t>((b.hi >> (bit_pos - 64u)) & 0xFULL);
        res ^= tab[idx];
    }
    return res;
}

inline constexpr Wh3U128 wh3_tail_inv(Wh3U128 a, uint32_t tail_bytes) noexcept {
    a = a & wh3_tail_mask(tail_bytes);
    if (a.is_zero()) return Wh3U128::zero();
    const uint32_t deg = tail_bytes * 8u;
    Wh3U128 r  = Wh3U128::from_u64(1ULL);
    Wh3U128 sq = a;
    for (uint32_t i = 1u; i < deg; ++i) {
        sq = wh3_tail_mul(sq, sq, tail_bytes);
        r  = wh3_tail_mul(r, sq, tail_bytes);
    }
    return r;
}

// Compute exact sparse lane decomposition for arbitrary unpadded block_bytes S >= 7:
inline void wh3_split_sparse_lanes(
    uint32_t block_bytes,
    uint32_t& out_num_u64_lanes,
    uint32_t& out_tail_bytes) noexcept
{
    const uint32_t rem = block_bytes & 7u;
    if (rem == 0u) {
        out_num_u64_lanes = block_bytes >> 3;
        out_tail_bytes    = 0u;
    } else if (rem == 7u) {
        out_num_u64_lanes = block_bytes >> 3; // 0 when S == 7
        out_tail_bytes    = 7u;
    } else {
        out_num_u64_lanes = (block_bytes >> 3) - 1u;
        out_tail_bytes    = 8u + rem; // 9..14 bytes
    }
}

// ============================================================================
// Regime Geometry Helper & Regime Entry Points
// ============================================================================

inline WirehairV3Regime wh3_select_regime(uint32_t K) noexcept {
    if (K < 288u) return WirehairV3Regime_R0_Cauchy;
    if (K <= 60000u) return WirehairV3Regime_R1_Flat;
    return WirehairV3Regime_R2_Ring;
}

struct Wh3EncoderBase {
    uint32_t                 magic;
    WirehairV3Regime         regime;
    WirehairV3Descriptor     desc;
    uint32_t                 K;
    uint32_t                 block_bytes;
    uint32_t                 final_block_bytes;
    WirehairV3SourcePolicy   source_policy;
    WirehairV3Exec           exec;
    const Wh3KernelTable*    kernels;
    const uint8_t*           borrowed_msg;
    uint8_t*                 owned_msg;
    bool                     encoded_ready;
    void*                    regime_state;
};

struct Wh3DecoderBase {
    uint32_t                 magic;
    WirehairV3Regime         regime;
    WirehairV3Descriptor     desc;
    uint32_t                 K;
    uint32_t                 block_bytes;
    uint32_t                 final_block_bytes;
    uint32_t                 max_extra_repairs;
    WirehairV3Exec           exec;
    const Wh3KernelTable*    kernels;

    // Vacant-slot zero-copy packet staging pool:
    //   - Slots [0 .. K-1] live in `output_blocks` (either caller's external_output_buf or arena)
    //   - Slots [K .. K + max_extra_repairs - 1] live in `extra_blocks` (arena)
    uint8_t*                 output_blocks;
    uint8_t*                 extra_blocks;
    bool                     uses_external_output;

    // Per-systematic-ID state & unified full-pool free-slot stack [0 .. pool_capacity - 1]
    uint64_t*                sys_received_bits; // ceil(K / 64) words
    uint32_t*                free_slot_stack;   // [pool_capacity] — recycles ALL slots < pool_capacity!
    uint32_t                 free_top;
    uint32_t                 displaced_count;   // number of slot_state == 3u (multi-reserved async ring)

    // Reserved/committed slot metadata (capacity = K + max_extra_repairs)
    uint32_t                 pool_capacity;
    uint8_t*                 slot_state;        // 0 = free, 1 = reserved, 2 = committed, 3 = displaced_sys
    uint32_t*                slot_pkt_id;

    // Open-addressing hash table for committed repair IDs >= K (size = hash_cap = power of 2):
    // Sentinel occupancy is `hash_rx_pos[h] == UINT32_MAX` (supports packet_id == 0xFFFFFFFFu!)
    uint32_t                 hash_cap;
    uint32_t*                hash_rx_pos;       // UINT32_MAX = empty, else index into rx_ids/rx_slots

    // Committed packet list [0 .. committed_count - 1]
    uint32_t*                rx_ids;
    uint32_t*                rx_slots;
    uint32_t                 committed_count;
    uint32_t                 sys_received_count;
    bool                     decoded_ready;

    void*                    regime_state;
};

inline constexpr uint32_t WH3_ENCODER_MAGIC = 0x57483345u; // "WH3E"
inline constexpr uint32_t WH3_DECODER_MAGIC = 0x57483344u; // "WH3D"

// R0 Cauchy MDS entry points (wh3_r0_cauchy.cpp)
bool wh3_r0_encoder_layout(uint32_t K, uint32_t S, Wh3Arena* arena, Wh3EncoderBase* enc, size_t& total_bytes) noexcept;
WirehairV3Result wh3_r0_encoder_encode(Wh3EncoderBase* enc) noexcept;
WirehairV3Result wh3_r0_encoder_emit_repair(const Wh3EncoderBase* enc, uint32_t repair_id, uint8_t* out) noexcept;
WirehairV3Result wh3_r0_encoder_emit_repair_batch(
    const Wh3EncoderBase* enc,
    const uint32_t* repair_ids,
    void* const* repairs_out,
    uint32_t count) noexcept;

bool wh3_r0_decoder_layout(uint32_t K, uint32_t S, uint32_t max_extra, uint32_t max_workers, Wh3Arena* arena, Wh3DecoderBase* dec, size_t& total_bytes) noexcept;
WirehairV3Result wh3_r0_decoder_solve(Wh3DecoderBase* dec) noexcept;

// R1 Flat uint16_t entry points (wh3_r1_flat.cpp)
bool wh3_r1_encoder_layout(uint32_t K, uint32_t S, uint32_t max_workers, Wh3Arena* arena, Wh3EncoderBase* enc, size_t& total_bytes) noexcept;
WirehairV3Result wh3_r1_encoder_encode(Wh3EncoderBase* enc) noexcept;
WirehairV3Result wh3_r1_encoder_emit_repair(const Wh3EncoderBase* enc, uint32_t repair_id, uint8_t* out, uint32_t out_bytes) noexcept;

bool wh3_r1_decoder_layout(uint32_t K, uint32_t S, uint32_t max_extra, uint32_t max_workers, Wh3Arena* arena, Wh3DecoderBase* dec, size_t& total_bytes) noexcept;
WirehairV3Result wh3_r1_decoder_solve(Wh3DecoderBase* dec) noexcept;

// R2 Circular Ring entry points (wh3_r2_ring.cpp)
bool wh3_r2_encoder_layout(uint32_t K, uint32_t S, uint32_t max_workers, Wh3Arena* arena, Wh3EncoderBase* enc, size_t& total_bytes) noexcept;
WirehairV3Result wh3_r2_encoder_encode(Wh3EncoderBase* enc) noexcept;
WirehairV3Result wh3_r2_encoder_emit_repair(const Wh3EncoderBase* enc, uint32_t repair_id, uint8_t* out, uint32_t out_bytes) noexcept;

bool wh3_r2_decoder_layout(uint32_t K, uint32_t S, uint32_t max_extra, uint32_t max_workers, Wh3Arena* arena, Wh3DecoderBase* dec, size_t& total_bytes) noexcept;
WirehairV3Result wh3_r2_decoder_solve(Wh3DecoderBase* dec) noexcept;

// Strictly read-only (`const uint8_t*`) source block pointer!
// `prepared_last_block` MUST be pre-populated once sequentially inside `encode_block` (0 data races!)
inline const uint8_t* wh3_encoder_source_block_ptr(
    const Wh3EncoderBase* enc,
    uint32_t c,
    const uint8_t* prepared_last_block) noexcept
{
    const uint8_t* base = (enc->owned_msg != nullptr) ? enc->owned_msg : enc->borrowed_msg;
    if (c + 1u < enc->K || enc->final_block_bytes == enc->block_bytes || enc->owned_msg != nullptr) {
        return base + static_cast<size_t>(c) * enc->block_bytes;
    }
    return prepared_last_block;
}

inline void wh3_prepare_encoder_last_block(const Wh3EncoderBase* enc, uint8_t* pad_last_dst) noexcept {
    if (enc->owned_msg == nullptr && enc->borrowed_msg != nullptr && enc->final_block_bytes < enc->block_bytes) {
        const uint8_t* last_src = enc->borrowed_msg + static_cast<size_t>(enc->K - 1u) * enc->block_bytes;
        std::memcpy(pad_last_dst, last_src, enc->final_block_bytes);
        std::memset(pad_last_dst + enc->final_block_bytes, 0, enc->block_bytes - enc->final_block_bytes);
    }
}

} // namespace wirehair_v3
