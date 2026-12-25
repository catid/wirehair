// Copyright (c) 2026 Christopher A. Taylor.  All rights reserved.
// BSD-3-Clause License.
//
// Internal Pure-Binary + 48-Row GF(2^64) Matrix-Pencil Architecture Header
// for Wirehair V3 (K = 2 .. 262,144).
//
// Invariants:
//   - ZERO GF(2^8) / GF(2^16) / GF(2^32) tables or Cauchy matrices anywhere.
//   - ZERO SIMD, ZERO popcnt/tzcnt/lzcnt in baseline TUs.
//   - ZERO heap allocations (hot_alloc == 0), ZERO exceptions/RTTI, ZERO .init_array.

#ifndef WIREHAIR_V3_INTERNAL_HPP
#define WIREHAIR_V3_INTERNAL_HPP

#include "wh3_kernels.hpp"
#include "wirehair/wirehair_v3.h"

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <new>
#include <type_traits>

static_assert(std::atomic<uint32_t>::is_always_lock_free,
              "Wirehair V3 requires lock-free std::atomic<uint32_t>");

#if defined(_MSC_VER) && (defined(_M_X64) || defined(_M_IX86)) && !defined(_M_ARM64EC)
#include <intrin.h>
#endif

#if defined(__GNUC__) || defined(__clang__)
#define WH3_NOINLINE __attribute__((noinline))
#define WH3_COLD __attribute__((noinline, cold))
#define WH3_ALWAYS_INLINE __attribute__((always_inline)) inline
#elif defined(_MSC_VER)
#define WH3_NOINLINE __declspec(noinline)
#define WH3_COLD __declspec(noinline)
#define WH3_ALWAYS_INLINE __forceinline
#else
#define WH3_NOINLINE
#define WH3_COLD
#define WH3_ALWAYS_INLINE inline
#endif

namespace wirehair {
namespace v3 {

// ============================================================================
// Baseline-Clean Bit & Endian Utilities (ZERO popcnt / tzcnt / lzcnt leaks!)
// ============================================================================

static inline constexpr uint32_t wh3_popcount32(uint32_t x) noexcept {
    x = x - ((x >> 1u) & 0x55555555u);
    x = (x & 0x33333333u) + ((x >> 2u) & 0x33333333u);
    return (((x + (x >> 4u)) & 0x0F0F0F0Fu) * 0x01010101u) >> 24u;
}

static inline uint32_t wh3_ctz64(uint64_t x) noexcept {
    if (x == 0ULL) return 64u;
#if !defined(_M_ARM64EC) && !defined(__arm64ec__) && \
    defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    uint64_t r = 0u;
    __asm__("{bsfq %1, %0|bsf %0, %1}" : "=r"(r) : "rm"(x));
    return static_cast<uint32_t>(r);
#elif (defined(__aarch64__) || defined(__wasm__)) && (defined(__GNUC__) || defined(__clang__))
    return static_cast<uint32_t>(__builtin_ctzll(x));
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

static inline uint32_t wh3_bit_length64(uint64_t x) noexcept {
    if (x == 0ULL) return 0u;
#if !defined(_M_ARM64EC) && !defined(__arm64ec__) && \
    defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    uint64_t r = 0u;
    __asm__("{bsrq %1, %0|bsr %0, %1}" : "=r"(r) : "rm"(x));
    return static_cast<uint32_t>(r) + 1u;
#elif (defined(__aarch64__) || defined(__wasm__)) && (defined(__GNUC__) || defined(__clang__))
    return static_cast<uint32_t>(64u - __builtin_clzll(x));
#else
    uint32_t n = 1u;
    if ((x >> 32u) != 0ULL) { n += 32u; x >>= 32u; }
    if ((x >> 16u) != 0ULL) { n += 16u; x >>= 16u; }
    if ((x >>  8u) != 0ULL) { n +=  8u; x >>=  8u; }
    if ((x >>  4u) != 0ULL) { n +=  4u; x >>=  4u; }
    if ((x >>  2u) != 0ULL) { n +=  2u; x >>=  2u; }
    if ((x >>  1u) != 0ULL) { n +=  1u; }
    return n;
#endif
}

static inline uint32_t wh3_msb64(uint64_t x) noexcept {
    return (x == 0ULL) ? 0u : (wh3_bit_length64(x) - 1u);
}

static inline uint32_t wh3_load_le32(const uint8_t* p) noexcept {
    return static_cast<uint32_t>(p[0]) |
           (static_cast<uint32_t>(p[1]) << 8u) |
           (static_cast<uint32_t>(p[2]) << 16u) |
           (static_cast<uint32_t>(p[3]) << 24u);
}

static inline uint64_t wh3_load_le64(const uint8_t* p) noexcept {
    return static_cast<uint64_t>(wh3_load_le32(p)) |
           (static_cast<uint64_t>(wh3_load_le32(p + 4u)) << 32u);
}

static inline void wh3_store_le32(uint8_t* p, uint32_t v) noexcept {
    p[0] = static_cast<uint8_t>(v & 0xFFu);
    p[1] = static_cast<uint8_t>((v >> 8u) & 0xFFu);
    p[2] = static_cast<uint8_t>((v >> 16u) & 0xFFu);
    p[3] = static_cast<uint8_t>((v >> 24u) & 0xFFu);
}

static inline void wh3_store_le64(uint8_t* p, uint64_t v) noexcept {
    wh3_store_le32(p, static_cast<uint32_t>(v & 0xFFFFFFFFULL));
    wh3_store_le32(p + 4u, static_cast<uint32_t>(v >> 32u));
}

static inline constexpr size_t wh3_align_up_64(size_t v) noexcept {
    return (v + size_t{63u}) & ~size_t{63u};
}

static inline bool wh3_checked_add_sz(size_t a, size_t b, size_t* out) noexcept {
    if (b > (~size_t{0u}) - a) return false;
    *out = a + b;
    return true;
}

static inline bool wh3_checked_mul_sz(size_t a, size_t b, size_t* out) noexcept {
    if (a != 0u && b > (~size_t{0u}) / a) return false;
    *out = a * b;
    return true;
}

static inline bool wh3_checked_align_up_64(size_t v, size_t* out) noexcept {
    if (v > (~size_t{0u}) - size_t{63u}) return false;
    *out = (v + size_t{63u}) & ~size_t{63u};
    return true;
}

static inline bool wh3_ranges_overlap(const void* a, size_t a_len, const void* b, size_t b_len) noexcept {
    if (a == nullptr || b == nullptr || a_len == 0u || b_len == 0u) return false;
    const uintptr_t ua = reinterpret_cast<uintptr_t>(a);
    const uintptr_t ub = reinterpret_cast<uintptr_t>(b);
    if (ua > (~uintptr_t{0u}) - a_len || ub > (~uintptr_t{0u}) - b_len) return true;
    return (ua < ub + b_len) && (ub < ua + a_len);
}

// ============================================================================
// In-Place 64x64 SWAR Bit-Matrix Transpose
// ============================================================================

static inline constexpr void wh3_transpose_64x64(uint64_t m[64]) noexcept {
    constexpr uint64_t kMasks[6] = {
        0x5555555555555555ULL,
        0x3333333333333333ULL,
        0x0F0F0F0F0F0F0F0FULL,
        0x00FF00FF00FF00FFULL,
        0x0000FFFF0000FFFFULL,
        0x00000000FFFFFFFFULL
    };
    for (uint32_t stg = 0u; stg < 6u; ++stg) {
        const uint32_t w    = 1u << stg;
        const uint64_t mask = kMasks[stg];
        for (uint32_t i = 0u; i < 64u; i += 2u * w) {
            for (uint32_t k = 0u; k < w; ++k) {
                const uint64_t a0 = m[i + k];
                const uint64_t a1 = m[i + k + w];
                const uint64_t t  = ((a0 >> w) ^ a1) & mask;
                m[i + k]     = a0 ^ (t << w);
                m[i + k + w] = a1 ^ t;
            }
        }
    }
}

// ============================================================================
// Checked Phase-Union Layout Planner (Out-of-Line Core -> 0 COMDAT/WEAK Leaks!)
// ============================================================================

inline constexpr uint32_t WH3_PH_FSM_PERSIST  = 1u << 0u; // Always-live decoder/encoder header & receive pool
inline constexpr uint32_t WH3_PH_FSM_HASH     = 1u << 1u; // Repair hash & slot_rx_pos (survives all NeedMore retries!)
inline constexpr uint32_t WH3_PH_SOLVE_COMP   = 1u << 2u; // Solver Phases 0..3 (compile_pc_system; may return NeedMore)
inline constexpr uint32_t WH3_PH_SOLVE_PREVAL = 1u << 3u; // Read-only prevalidate before slot swaps (preserves rx_ids/rx_slots!)
inline constexpr uint32_t WH3_PH_SOLVE_EXEC   = 1u << 4u; // Solver Phase 4 (strip payload solve; runs after prevalidate & slot swaps!)
inline constexpr uint32_t WH3_PH_COUNT        = 5u;
inline constexpr uint32_t WH3_PH_ALL          = (1u << WH3_PH_COUNT) - 1u;
inline constexpr uint32_t WH3_PH_PRE_EXEC     = WH3_PH_FSM_PERSIST | WH3_PH_FSM_HASH | WH3_PH_SOLVE_COMP;

struct Wh3LayoutPlanner {
    uint8_t* base                    = nullptr;
    size_t   cap                     = 0u;
    size_t   peak_bytes              = 0u;
    size_t   phase_end[WH3_PH_COUNT] = {};
    bool     ok                      = true;
    bool     overflow                = false;
    bool     too_small               = false;

    WH3_ALWAYS_INLINE explicit Wh3LayoutPlanner(uint8_t* arena_base = nullptr, size_t arena_cap = 0u) noexcept
        : base(arena_base), cap(arena_cap) {}

    bool alloc_raw(void** ptr_out, size_t count, size_t elem_bytes, uint32_t phase_mask, size_t align = 64u) noexcept;

    template <typename T>
    WH3_ALWAYS_INLINE bool alloc(T** ptr_out, size_t count, uint32_t phase_mask, size_t align = 64u) noexcept {
        void* raw = nullptr;
        if (!alloc_raw(ptr_out ? &raw : nullptr, count, sizeof(T), phase_mask, align)) return false;
        if (ptr_out != nullptr) *ptr_out = static_cast<T*>(raw);
        return true;
    }

    bool finalize(size_t& out_aligned_bytes) noexcept;
};

// ============================================================================
// Portable Pure-Binary Wh3U128 S-TAIL Extension Fields (D in {56, 72..112} > 48!)
//   - Rabin-verified irreducible polynomials over GF(2) (ZERO __int128, ZERO GF(2^8)!)
// ============================================================================

struct Wh3U128 {
    uint64_t lo;
    uint64_t hi;

    WH3_ALWAYS_INLINE static constexpr Wh3U128 zero() noexcept { return {0ULL, 0ULL}; }
    WH3_ALWAYS_INLINE static constexpr Wh3U128 from_u64(uint64_t v) noexcept { return {v, 0ULL}; }
    WH3_ALWAYS_INLINE constexpr bool is_zero() const noexcept { return (lo | hi) == 0ULL; }
    WH3_ALWAYS_INLINE constexpr Wh3U128 operator^(const Wh3U128& o) const noexcept { return {lo ^ o.lo, hi ^ o.hi}; }
    WH3_ALWAYS_INLINE constexpr Wh3U128& operator^=(const Wh3U128& o) noexcept { lo ^= o.lo; hi ^= o.hi; return *this; }
    WH3_ALWAYS_INLINE constexpr Wh3U128 operator&(const Wh3U128& o) const noexcept { return {lo & o.lo, hi & o.hi}; }
};

static inline constexpr uint32_t wh3_tail_low_poly(uint32_t tail_bytes) noexcept {
    switch (tail_bytes) {
        case  7u: return 0x095u; // x^56  + x^7 + x^4 + x^2 + 1
        case  9u: return 0x05Fu; // x^72  + 0x5F
        case 10u: return 0x0AFu; // x^80  + 0xAF
        case 11u: return 0x03Fu; // x^88  + 0x3F
        case 12u: return 0x06Fu; // x^96  + 0x6F
        case 13u: return 0x01Bu; // x^104 + x^4 + x^3 + x + 1
        case 14u: return 0x039u; // x^112 + x^5 + x^4 + x^3 + 1
        default:  return 0x01Bu;
    }
}

static inline constexpr Wh3U128 wh3_tail_mask(uint32_t tail_bytes) noexcept {
    const uint32_t deg = tail_bytes * 8u;
    if (deg < 64u)  return {(uint64_t{1u} << deg) - 1ULL, 0ULL};
    if (deg == 64u) return {~uint64_t{0u}, 0ULL};
    return {~uint64_t{0u}, (uint64_t{1u} << (deg - 64u)) - 1ULL};
}

static inline Wh3U128 wh3_tail_load(const uint8_t* p, uint32_t tail_bytes) noexcept {
    Wh3U128 v{0ULL, 0ULL};
    const uint32_t lo_n = (tail_bytes < 8u) ? tail_bytes : 8u;
    for (uint32_t i = 0u; i < lo_n; ++i) {
        v.lo |= static_cast<uint64_t>(p[i]) << (8u * i);
    }
    for (uint32_t i = 8u; i < tail_bytes; ++i) {
        v.hi |= static_cast<uint64_t>(p[i]) << (8u * (i - 8u));
    }
    return v;
}

static inline void wh3_tail_store(uint8_t* p, Wh3U128 v, uint32_t tail_bytes) noexcept {
    const uint32_t lo_n = (tail_bytes < 8u) ? tail_bytes : 8u;
    for (uint32_t i = 0u; i < lo_n; ++i) {
        p[i] = static_cast<uint8_t>((v.lo >> (8u * i)) & 0xFFu);
    }
    for (uint32_t i = 8u; i < tail_bytes; ++i) {
        p[i] = static_cast<uint8_t>((v.hi >> (8u * (i - 8u))) & 0xFFu);
    }
}

static inline constexpr Wh3U128 wh3_tail_xtime(Wh3U128 x, uint32_t deg, uint64_t poly) noexcept {
    if (deg <= 64u) {
        const uint64_t hi_bit = (x.lo >> (deg - 1u)) & 1ULL;
        const uint64_t m = (deg == 64u) ? ~uint64_t{0u} : ((uint64_t{1u} << deg) - 1ULL);
        x.lo = (x.lo << 1u) & m;
        x.hi = 0ULL;
        if (hi_bit != 0ULL) x.lo ^= poly;
        return x;
    }
    const uint64_t hi_bit = (x.hi >> (deg - 65u)) & 1ULL;
    const uint64_t m_hi   = (uint64_t{1u} << (deg - 64u)) - 1ULL;
    x.hi = ((x.hi << 1u) | (x.lo >> 63u)) & m_hi;
    x.lo <<= 1u;
    if (hi_bit != 0ULL) x.lo ^= poly;
    return x;
}

static inline constexpr Wh3U128 wh3_tail_mul(Wh3U128 a, Wh3U128 b, uint32_t tail_bytes) noexcept {
    const uint32_t deg  = tail_bytes * 8u;
    const Wh3U128  mask = wh3_tail_mask(tail_bytes);
    const uint64_t poly = wh3_tail_low_poly(tail_bytes);
    a = a & mask;
    b = b & mask;
    if (a.is_zero() || b.is_zero()) return Wh3U128::zero();

    Wh3U128 tab[16]{};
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
    Wh3U128 res{0ULL, 0ULL};
    for (int nib = num_nibs - 1; nib >= 0; --nib) {
        if (nib != num_nibs - 1) {
            res = wh3_tail_xtime(
                wh3_tail_xtime(wh3_tail_xtime(wh3_tail_xtime(res, deg, poly), deg, poly), deg, poly),
                deg, poly);
        }
        const uint32_t bit_pos = static_cast<uint32_t>(nib) * 4u;
        const uint32_t idx = (bit_pos < 64u)
            ? static_cast<uint32_t>((b.lo >> bit_pos) & 0xFULL)
            : static_cast<uint32_t>((b.hi >> (bit_pos - 64u)) & 0xFULL);
        res ^= tab[idx];
    }
    return res;
}

// Binary polynomial Euclid. Maintain u == a*x and v == a*y modulo f.
// Removing a factor of t from u requires adding f to an odd x first.
static inline constexpr Wh3U128 wh3_tail_inverse_euclid(Wh3U128 u, uint32_t bytes) noexcept {
    if (u.is_zero()) return u;
    const uint32_t d = bytes * 8u;
    Wh3U128 f = Wh3U128::from_u64(wh3_tail_low_poly(bytes));
    if (d < 64u) f.lo |= uint64_t{1} << d;
    else f.hi = uint64_t{1} << (d - 64u);
    Wh3U128 v = f, x{1u, 0u}, y{};
    auto halve = [](Wh3U128 a) constexpr {
        return Wh3U128{(a.lo >> 1u) | (a.hi << 63u), a.hi >> 1u};
    };
    while (!u.is_zero()) {
        while ((u.lo & 1u) == 0u) {
            u = halve(u);
            x = halve((x.lo & 1u) ? (x ^ f) : x);
        }
        if (u.lo == 1u && u.hi == 0u) return x;
        if (u.hi < v.hi || (u.hi == v.hi && u.lo < v.lo)) {
            const Wh3U128 t = u, z = x;
            u = v; v = t;
            x = y; y = z;
        }
        u ^= v;
        x ^= y;
    }
    return Wh3U128::zero();
}

// Direct lookup for short companion chains. A full table for the longest
// chain would need 2^48 entries. Build each field separately at compile time.
struct Wh3ShortInverses {
    Wh3U128 values[16]{};
    constexpr explicit Wh3ShortInverses(uint32_t bytes) noexcept {
        for (unsigned i = 1; i < 16; ++i)
            values[i] = wh3_tail_inverse_euclid(Wh3U128::from_u64(i), bytes);
    }
};
static constexpr Wh3ShortInverses kShortInverses[] = {
    Wh3ShortInverses(7), Wh3ShortInverses(8), Wh3ShortInverses(9), Wh3ShortInverses(10),
    Wh3ShortInverses(11), Wh3ShortInverses(12), Wh3ShortInverses(13), Wh3ShortInverses(14)
};

static inline constexpr Wh3U128 wh3_tail_inv(Wh3U128 a, uint32_t tail_bytes) noexcept {
    a = a & wh3_tail_mask(tail_bytes);
    if (a.hi == 0u && a.lo < 16u && tail_bytes >= 7u && tail_bytes <= 14u)
        return kShortInverses[tail_bytes - 7u].values[a.lo];
    return wh3_tail_inverse_euclid(a, tail_bytes);
}

static inline void wh3_split_sparse_lanes(uint32_t block_bytes,
                                   uint32_t& out_num_u64_lanes,
                                   uint32_t& out_tail_bytes) noexcept {
    // P2A-P0-13: Guard sub-7-byte inputs against `(block_bytes >> 3u) - 1u` unsigned wraparound.
    if (block_bytes < 7u) {
        out_num_u64_lanes = 0u;
        out_tail_bytes    = block_bytes;
        return;
    }
    const uint32_t rem = block_bytes & 7u;
    if (rem == 0u) {
        out_num_u64_lanes = block_bytes >> 3u;
        out_tail_bytes    = 0u;
    } else if (rem == 7u) {
        out_num_u64_lanes = block_bytes >> 3u; // 0 when block_bytes == 7
        out_tail_bytes    = 7u;
    } else {
        out_num_u64_lanes = (block_bytes >> 3u) - 1u;
        out_tail_bytes    = 8u + rem; // 9..14 bytes
    }
}

// ============================================================================
// Pure-Binary BLOCK_PC Parameters & PRF Key Schedule (K = 2 .. 262,144)
// ============================================================================

struct Wh3PrfKeys {
    uint64_t sup_k0;
    uint64_t sup_k1;
    uint64_t chk_k0;
    uint64_t chk_k1;
    uint64_t tag_k0;
    uint64_t tag_k1;
};

struct Wh3PcParams {
    uint32_t       k;
    uint32_t       s;
    uint32_t       h;
    uint32_t       n;
    uint32_t       p;
    uint32_t       a;
    uint32_t       tag_m;
    uint32_t       tag_dim;
    uint32_t       c0;
    uint32_t       c1;
    uint32_t       default_ucap;
    Wh3SupportRule rule;
};

bool wh3_get_pc_params(uint32_t k, Wh3PcParams* out) noexcept;

static inline WirehairV3Regime wh3_select_regime(uint32_t k) noexcept {
    return (k <= 58368u) ? WirehairV3Regime_Pc16 : WirehairV3Regime_Pc32;
}

static inline bool wh3_use_u32_indices(const Wh3PcParams& pm, uint32_t max_extra_repairs) noexcept {
    return (wh3_select_regime(pm.k) == WirehairV3Regime_Pc32) ||
           (pm.n > 65533u) ||
           (static_cast<uint64_t>(pm.k) + static_cast<uint64_t>(max_extra_repairs) +
                static_cast<uint64_t>(pm.s) > 65533ULL);
}

uint64_t wh3_siphash24_u64(uint64_t k0, uint64_t k1, uint64_t msg_le) noexcept;

void wh3_derive_prf_keys_konly(uint64_t profile_id,
                               uint32_t seed,
                               uint32_t k,
                               const Wh3KernelTable& kt,
                               Wh3PrfKeys* out) noexcept;

void wh3_derive_prf_keys(const WirehairV3Descriptor& desc,
                         uint32_t k,
                         const Wh3KernelTable& kt,
                         Wh3PrfKeys* out) noexcept;

bool wh3_sample_pc_support_u16(const Wh3PcParams& pm,
                               const Wh3PrfKeys& keys,
                               uint32_t pkt_id,
                               uint16_t out_cols[6],
                               uint8_t* out_deg) noexcept;

bool wh3_sample_pc_support_u32(const Wh3PcParams& pm,
                               const Wh3PrfKeys& keys,
                               uint32_t pkt_id,
                               uint32_t out_cols[6],
                               uint8_t* out_deg) noexcept;

bool wh3_sample_pc_support_batch_u16(const Wh3PcParams& pm,
                                     const Wh3PrfKeys& keys,
                                     const Wh3KernelTable& kt,
                                     const WirehairV3Exec* opt_exec,
                                     const uint32_t* pkt_ids,
                                     uint32_t id_base,
                                     size_t count,
                                     uint16_t* out_supp) noexcept;

bool wh3_sample_pc_support_batch_u32(const Wh3PcParams& pm,
                                     const Wh3PrfKeys& keys,
                                     const Wh3KernelTable& kt,
                                     const WirehairV3Exec* opt_exec,
                                     const uint32_t* pkt_ids,
                                     uint32_t id_base,
                                     size_t count,
                                     uint32_t* out_supp) noexcept;

size_t wh3_build_precode_scratch_bytes(const Wh3PcParams& pm, bool use_u32) noexcept;

bool wh3_build_precode_and_tags_u16(const Wh3PcParams& pm,
                                    const Wh3PrfKeys& keys,
                                    const Wh3KernelTable& kt,
                                    uint32_t* precode_offsets,
                                    uint16_t* precode_cols,
                                    uint32_t* out_nnz,
                                    uint8_t* tag_coords_3,
                                    Wh3Tag96* tag_R,
                                    void* scratch,
                                    size_t scratch_bytes,
                                    const WirehairV3Exec* opt_exec = nullptr) noexcept;

bool wh3_build_precode_and_tags_u32(const Wh3PcParams& pm,
                                    const Wh3PrfKeys& keys,
                                    const Wh3KernelTable& kt,
                                    uint32_t* precode_offsets,
                                    uint32_t* precode_cols,
                                    uint32_t* out_nnz,
                                    uint8_t* tag_coords_3,
                                    Wh3Tag96* tag_R,
                                    void* scratch,
                                    size_t scratch_bytes,
                                    const WirehairV3Exec* opt_exec = nullptr) noexcept;

// ============================================================================
// Encoder & Decoder Handles + Pure-Binary BLOCK_PC Engine Entry Points
// ============================================================================

inline constexpr uint32_t WH3_PLAN_MAGIC    = 0x57483350u; // "WH3P"
inline constexpr uint32_t WH3_ENCODER_MAGIC = 0x57483345u; // "WH3E"
inline constexpr uint32_t WH3_DECODER_MAGIC = 0x57483344u; // "WH3D"
inline constexpr uint32_t WH3_DIRECT_W_MAX_K = 32u;

// Immutable payload-independent precompiled encoder plan (`WIREHAIR_3.0` P-01 + P-02).
// Every field and arena slice inside `[arena_base, arena_base + arena_cap)` is written strictly
// during `wirehair_v3_plan_init` and is 100% read-only thereafter (safe in PROT_READ mmap).
struct Wh3EncoderPlanBase {
    uint32_t              magic;
    WirehairV3Regime      regime;
    uint64_t              profile_id;
    uint32_t              K;
    uint32_t              seed;
    uint32_t              isa_override;
    uint32_t              prefix_supp_count;
    bool                  use_u32;
    bool                  has_composed_panels;
    bool                  has_direct_w;
    uint8_t               direct_count;
    uint8_t               direct_r4_count;
    const Wh3KernelTable* kernels;
    Wh3EmitDirectWFn      direct_w_fn;
    uint8_t*              arena_base;
    size_t                arena_cap;
    Wh3PcParams           pm;
    Wh3PrfKeys            keys;
    const void*           compiled_plan;  // immutable CompiledSystemT<uint16_t or uint32_t>*
    const void*           prefix_supp;    // immutable [prefix_supp_count][max_supp_deg] ColIdx
    const uint64_t*       direct_w;       // immutable [n * K] GF(2^64) matrix when has_direct_w
    const uint64_t*       direct_prefix;  // [direct_count] masks, then [direct_count][K] packed coefficients
    const uint64_t*       direct_r4_rows; // immutable [direct_r4_count * K] uncompacted GF(2^64) rows
    uint8_t*              plan_ws;       // compile scratch & persistent compiled_plan slice
    size_t                plan_ws_bytes;
};

struct Wh3EncoderBase {
    uint32_t                  magic;
    WirehairV3Regime          regime;
    WirehairV3Descriptor      desc;
    uint32_t                  K;
    uint32_t                  block_bytes;
    uint32_t                  final_block_bytes;
    uint32_t                  num_u64_lanes;
    uint32_t                  num_strips_64;
    uint32_t                  tail_bytes;
    bool                      use_u32;
    bool                      encoded_ready;
    bool                      use_direct_w;
    bool                      strip_resident;
    uint8_t                   wave_strips;
    uint8_t                   pad0[3];
    uint32_t                  supp_cap_pkts;
    WirehairV3Exec            exec;
    const Wh3KernelTable*     kernels;
    Wh3EmitDirectWFn          direct_w_fn;
    const Wh3EncoderPlanBase* ext_plan;
    uint8_t*                  owned_msg;     // [K * block_bytes] for Direct-W (nullptr when strip_resident)
    const uint8_t*            borrowed_msg;  // borrowed caller message when strip_resident
    const uint8_t**           src_ptrs;      // [K] persistent source pointer array
    void*                     supp_scratch;  // [supp_cap_pkts * max_supp_deg] ColIdx when strip_resident
    uint8_t*                  arena_base;
    size_t                    arena_cap;
    Wh3PcParams               pm;
    Wh3PrfKeys                keys;

    // Arena slices allocated by compute_encoder_arena_layout(_with_plan):
    uint8_t*                  d_table_64;       // [num_strips_64][n][64 B] strip-major reindexed D
    Wh3U128*                  d_tail;           // [n] optional S-TAIL lane when tail_bytes > 0
    uint8_t*                  padded_last_blk;  // [block_bytes] when final_block_bytes < block_bytes
    uint8_t*                  plan_ws;          // compiled SymbolicEncoderPlan + strip worker scratch (standalone only)
    size_t                    plan_ws_bytes;
    const void*               compiled_plan;    // CompiledSystemT<uint16_t or uint32_t>*
    uint8_t*                  exec_scratch;     // W_eff worker scratch slices for initialization
    size_t                    exec_scratch_per_worker;
    uint32_t                  max_strip_workers;
    mutable std::atomic<uint32_t> emit_scratch_claim;
};

enum Wh3PrevalStackMode : uint8_t {
    Wh3Preval_Arena     = 0u,
    Wh3Preval_SmallPtrs = 1u,
    Wh3Preval_Shared    = 2u,
    Wh3Preval_C2S       = 3u,
};

struct Wh3DecoderBase {
    uint32_t               magic;
    WirehairV3Regime       regime;
    WirehairV3Descriptor   desc;
    uint32_t               K;
    uint32_t               block_bytes;
    uint32_t               final_block_bytes;
    uint32_t               max_extra_repairs;
    WirehairV3Exec            exec;
    const Wh3KernelTable*     kernels;
    const Wh3EncoderPlanBase* ext_plan;
    uint8_t*                  arena_base;
    size_t                 arena_cap;
    Wh3PcParams            pm;
    Wh3PrfKeys             keys;

    // Vacant-slot zero-copy packet staging pool:
    uint8_t*               output_blocks;
    uint8_t*               extra_blocks;
    bool                   uses_external_output;
    bool                   small_pool;
    bool                   use_u32;
    bool                   decoded_ready;
    bool                   repair_hash_initialized;
    uint8_t                preval_stack_mode;
    bool                   corrupt;
    const uint8_t*         check_repair; // transient extra equation after decode

    // Per-systematic-ID state, 1-bit free-slot bitmap & 2-bit slot state
    uint64_t*              sys_received_bits;
    uint64_t*              free_slot_bits;
    uint64_t*              slot_state_2b;
    uint32_t               free_words;
    uint32_t               free_extra_hi;
    uint32_t               free_sys_hi;
    uint32_t               free_extra_count;
    uint32_t               max_repair_id;
    uint32_t               displaced_count;
    uint32_t               reserved_sys_count;
    uintptr_t              guard_arena_lo;
    uintptr_t              guard_arena_hi;
    uintptr_t              guard_ext_lo;
    uintptr_t              guard_ext_hi;

    uint32_t               pool_capacity;
    uint16_t*              slot_rx_pos16;
    uint32_t*              slot_rx_pos32;

    uint32_t               hash_cap;
    uint16_t*              hash_rx_pos16;
    uint32_t*              hash_rx_pos32;
    uint32_t*              extra_pkt_ids;

    uint32_t*              rx_ids;
    uint16_t*              rx_slots16;
    uint32_t*              rx_slots32;
    uint32_t               committed_count;
    uint32_t               sys_received_count;

    // Solver scratch workspace (comp_ws safe during NeedMore; preval_ws safe for rx_ids/rx_slots; full exec_ws for Phase 4!)
    uint8_t*               small_inputs;
    uint8_t*               comp_ws;
    size_t                 comp_ws_bytes;
    uint8_t*               preval_ws;
    size_t                 preval_ws_bytes;
    uint8_t*               exec_ws;
    size_t                 exec_ws_bytes;
    uint32_t               max_strip_workers;
    uint8_t                last_solve_compact;
    uint8_t                pad0[3];

    WH3_ALWAYS_INLINE uint8_t get_slot_state(uint32_t s) const noexcept {
        return static_cast<uint8_t>((slot_state_2b[s >> 5u] >> ((s & 31u) * 2u)) & 3ULL);
    }
    WH3_ALWAYS_INLINE void set_slot_state(uint32_t s, uint8_t st) noexcept {
        const uint32_t sh  = (s & 31u) * 2u;
        const uint64_t w   = slot_state_2b[s >> 5u];
        const uint8_t  old = static_cast<uint8_t>((w >> sh) & 3ULL);
        const uint8_t  nw  = static_cast<uint8_t>(st & 3u);
        if (s < K && old != nw) {
            if (nw == 1u)       ++reserved_sys_count;
            else if (old == 1u) --reserved_sys_count;
        }
        slot_state_2b[s >> 5u] = (w & ~(3ULL << sh)) | (static_cast<uint64_t>(nw) << sh);
    }
    WH3_ALWAYS_INLINE uint32_t get_rx_slot(uint32_t r) const noexcept {
        return small_pool ? static_cast<uint32_t>(rx_slots16[r]) : rx_slots32[r];
    }
    WH3_ALWAYS_INLINE void set_rx_slot(uint32_t r, uint32_t s) noexcept {
        if (small_pool) rx_slots16[r] = static_cast<uint16_t>(s);
        else            rx_slots32[r] = s;
    }
    WH3_ALWAYS_INLINE uint32_t get_slot_rx_pos(uint32_t s) const noexcept {
        return small_pool ? static_cast<uint32_t>(slot_rx_pos16[s]) : slot_rx_pos32[s];
    }
    WH3_ALWAYS_INLINE void set_slot_rx_pos(uint32_t s, uint32_t r) noexcept {
        if (small_pool) slot_rx_pos16[s] = static_cast<uint16_t>(r);
        else            slot_rx_pos32[s] = r;
    }
    WH3_ALWAYS_INLINE uint32_t get_hash_pos(uint32_t h) const noexcept {
        if (small_pool) {
            const uint16_t v = hash_rx_pos16[h];
            return (v == 0xFFFFu) ? UINT32_MAX : static_cast<uint32_t>(v);
        }
        return hash_rx_pos32[h];
    }
    WH3_ALWAYS_INLINE void set_hash_pos(uint32_t h, uint32_t r) noexcept {
        if (small_pool) hash_rx_pos16[h] = static_cast<uint16_t>(r);
        else            hash_rx_pos32[h] = r;
    }
    WH3_ALWAYS_INLINE void mark_slot_free_bit(uint32_t s) noexcept {
        const uint32_t w   = s >> 6u;
        const uint64_t bit = (1ULL << (s & 63u));
        const uint64_t old = free_slot_bits[w];
        free_slot_bits[w]  = old | bit;
        if (s >= K) {
            if ((old & bit) == 0ULL) ++free_extra_count;
            if (w > free_extra_hi) free_extra_hi = w;
        } else {
            if (w > free_sys_hi) free_sys_hi = w;
        }
    }
    WH3_ALWAYS_INLINE void clear_slot_free_bit(uint32_t s) noexcept {
        const uint32_t w   = s >> 6u;
        const uint64_t bit = (1ULL << (s & 63u));
        const uint64_t old = free_slot_bits[w];
        free_slot_bits[w]  = old & ~bit;
        if (s >= K && (old & bit) != 0ULL) {
            --free_extra_count;
        }
    }
};

// Solver layout & execution functions (wh3_pencil_solver.cpp)
bool wh3_pc_plan_layout(const Wh3PcParams& pm,
                        uint32_t max_workers,
                        uint32_t prefix_repair_cache,
                        Wh3LayoutPlanner& layout,
                        Wh3EncoderPlanBase* plan) noexcept;

WirehairV3Result wh3_pc_plan_compile(Wh3EncoderPlanBase* plan,
                                     const WirehairV3Exec* opt_exec) noexcept;

bool wh3_pc_encoder_layout_with_plan(const Wh3EncoderPlanBase& ext_plan,
                                     uint32_t block_bytes,
                                     uint32_t final_block_bytes,
                                     uint32_t max_workers,
                                     Wh3LayoutPlanner& layout,
                                     Wh3EncoderBase* enc,
                                     bool strip_resident = false) noexcept;

bool wh3_pc_encoder_layout(const Wh3PcParams& pm,
                           uint32_t block_bytes,
                           uint32_t final_block_bytes,
                           uint32_t max_workers,
                           Wh3LayoutPlanner& plan,
                           Wh3EncoderBase* enc,
                           bool strip_resident = false) noexcept;

WirehairV3Result wh3_pc_encoder_compile_plan(Wh3EncoderBase* enc) noexcept;
WirehairV3Result wh3_pc_encoder_encode(Wh3EncoderBase* enc, const uint8_t* message) noexcept;
void wh3_pc_encoder_scrub_temp_ptrs(Wh3EncoderBase* enc) noexcept;

WirehairV3Result wh3_pc_encoder_emit_single(const Wh3EncoderBase* enc,
                                            uint32_t packet_id,
                                            uint8_t* out,
                                            uint32_t out_bytes) noexcept;

struct RepairIds {
    const uint32_t* ids; // null for a range
    uint32_t first;

    uint32_t operator[](size_t i) const noexcept { return ids ? ids[i] : first + static_cast<uint32_t>(i); }
    const uint32_t* at(size_t i) const noexcept { return ids ? ids + i : nullptr; }
};

struct RepairOutput {
    uint8_t* base;
    size_t stride;

    uint8_t* operator[](size_t i) const noexcept { return base + i * stride; }
    RepairOutput slice(size_t i) const noexcept { return {(*this)[i], stride}; }
};

WirehairV3Result wh3_pc_encoder_emit(const Wh3EncoderBase* enc, RepairIds repair_ids,
                                    RepairOutput repairs_out, uint32_t count) noexcept;

static inline constexpr bool wh3_isa_supports_l3_slab(uint32_t isa_id) noexcept {
    return isa_id == WirehairV3Isa_AVX512_GFNI || isa_id == WirehairV3Isa_AVX512 ||
           isa_id == WirehairV3Isa_AVX2_GFNI   || isa_id == WirehairV3Isa_AVX2   ||
           isa_id == WirehairV3Isa_NEON_SHA3   || isa_id == WirehairV3Isa_NEON_PMULL ||
           isa_id == WirehairV3Isa_NEON;
}

bool wh3_pc_decoder_layout(const Wh3PcParams& pm,
                           uint32_t block_bytes,
                           uint32_t max_extra_repairs,
                           uint32_t max_workers,
                           uint32_t isa_id,
                           Wh3LayoutPlanner& plan,
                           Wh3DecoderBase* dec) noexcept;

// Two-stage transactional decoder entry points:
//   1. `wh3_pc_decoder_compile`: compiles the binary graph & Krylov schedule strictly
//      inside `dec->comp_ws` (zero physical slot mutations on `WirehairV3_NeedMore`!).
//      Sets `*out_requires_prevalidate = true` iff overdetermined (`q_chk > 0` or
//      `free_f < pm.h`) or `dec->reserved_sys_count > 0`.
//   2. `wh3_pc_decoder_prevalidate`: runs read-only strip + S-TAIL consistency checks
//      against untouched physical slots before any physical slot relocations.
//   3. `wh3_pc_decoder_execute`: solves all strips + S-TAIL and emits missing blocks.
WirehairV3Result wh3_pc_decoder_compile(Wh3DecoderBase* dec,
                                        void** out_compiled_sys,
                                        size_t* out_arena_used,
                                        bool* out_requires_prevalidate) noexcept;

WirehairV3Result wh3_pc_decoder_prevalidate(Wh3DecoderBase* dec,
                                            void* compiled_sys,
                                            size_t arena_used) noexcept;

WirehairV3Result wh3_pc_decoder_execute(Wh3DecoderBase* dec,
                                        void* compiled_sys,
                                        size_t arena_used) noexcept;

WirehairV3Result wh3_pc_try_direct_r4_decode(Wh3DecoderBase* dec, bool* out_handled) noexcept;

}  // namespace v3
}  // namespace wirehair

#endif  // WIREHAIR_V3_INTERNAL_HPP
