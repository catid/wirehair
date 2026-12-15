#pragma once

#include "wh3_kernels.hpp"
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <new>
#include <type_traits>
#if defined(_MSC_VER)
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

inline constexpr uint32_t wh3_popcnt64(uint64_t x) noexcept {
    x -= (x >> 1) & 0x5555555555555555ULL;
    x  = (x & 0x3333333333333333ULL) + ((x >> 2) & 0x3333333333333333ULL);
    x  = (x + (x >> 4)) & 0x0F0F0F0F0F0F0F0FULL;
    return static_cast<uint32_t>((x * 0x0101010101010101ULL) >> 56);
}

inline constexpr uint32_t wh3_msb32(uint32_t x) noexcept {
    uint32_t n = 0u;
    if ((x & 0xFFFF0000u) != 0u) { n += 16u; x >>= 16; }
    if ((x & 0x0000FF00u) != 0u) { n +=  8u; x >>=  8; }
    if ((x & 0x000000F0u) != 0u) { n +=  4u; x >>=  4; }
    if ((x & 0x0000000Cu) != 0u) { n +=  2u; x >>=  2; }
    if ((x & 0x00000002u) != 0u) { n +=  1u; }
    return n;
}

inline constexpr uint32_t wh3_msb64(uint64_t x) noexcept {
    const uint32_t hi = static_cast<uint32_t>(x >> 32);
    return (hi != 0u) ? (32u + wh3_msb32(hi)) : wh3_msb32(static_cast<uint32_t>(x));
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
        static_assert(std::is_trivial_v<T>, "Wh3Arena requires trivial types");
        if (count == 0u) return nullptr;
        if (count > (~size_t(0)) / sizeof(T)) return nullptr;
        void* raw = alloc_bytes(count * sizeof(T), a);
        return (raw != nullptr) ? ::new (raw) T[count] : nullptr;
    }
};

// ============================================================================
// Checked 8-Phase Lifetime-Union Arena Planner (`requirements == init` exact!)
// ============================================================================

inline constexpr uint32_t WH3_PH_P0     = 1u << 0; // Receive pool & post-decode state
inline constexpr uint32_t WH3_PH_P1     = 1u << 1; // Seed-fixed static code tables
inline constexpr uint32_t WH3_PH_S10    = 1u << 2; // Check CSR init & Stage 1.0 packet CSR
inline constexpr uint32_t WH3_PH_S11A   = 1u << 3; // Stage 1.1 reverse-CSR zero-rescan peeler
inline constexpr uint32_t WH3_PH_S11B   = 1u << 4; // Stage 1.1b linear peel/res edge packing
inline constexpr uint32_t WH3_PH_S12    = 1u << 5; // Stage 1.2 symbolic slab, M4RI LU/bsub & tags
inline constexpr uint32_t WH3_PH_S13    = 1u << 6; // Stage 1.3 closure Gauss-Jordan solve
inline constexpr uint32_t WH3_PH_S2     = 1u << 7; // Stage 2 payload strips & streamed DecOut
inline constexpr uint32_t WH3_PH_COUNT  = 8u;
inline constexpr uint32_t WH3_PH_ALL    = (1u << WH3_PH_COUNT) - 1u;
// Survives all NeedMore retries (S10..S13); dead once S13 succeeds and S2 irrevocably runs!
inline constexpr uint32_t WH3_PH_PRE_S2 = WH3_PH_ALL & ~WH3_PH_S2;

struct Wh3LayoutPlanner {
    struct AuditRecord {
        size_t   off;
        size_t   len;
        uint32_t mask;
    };

    uint8_t*    base                       = nullptr;
    size_t      cap                        = 0u;
    size_t      phase_cur[WH3_PH_COUNT]{};
    size_t      peak_bytes                 = 0u;
    bool        ok                         = true;
    uint32_t    rec_count                  = 0u;
    AuditRecord recs[128]{};

    explicit Wh3LayoutPlanner(uint8_t* arena_base = nullptr, size_t arena_cap = 0u) noexcept
        : base(arena_base), cap(arena_cap) {}

    bool alloc_raw(void** ptr_out, size_t count, size_t elem_bytes, uint32_t phase_mask, size_t align = 64u) noexcept {
        if (ptr_out != nullptr) *ptr_out = nullptr;
        if (!ok || phase_mask == 0u || (phase_mask & ~WH3_PH_ALL) != 0u) {
            ok = false;
            return false;
        }
        if (count == 0u || elem_bytes == 0u) return true;
        if (count > (~size_t(0)) / elem_bytes) {
            ok = false;
            return false;
        }
        const size_t bytes = count * elem_bytes;
        const size_t eff_align = (align == 0u) ? 1u : align;
        size_t start_off = 0u;
        for (;;) {
            if (bytes > (~size_t(0)) - start_off) {
                ok = false;
                return false;
            }
            const size_t cand_end = start_off + bytes;
            bool bumped = false;
            for (uint32_t i = 0u; i < rec_count; ++i) {
                if ((recs[i].mask & phase_mask) == 0u) continue;
                const size_t r0 = recs[i].off;
                const size_t r1 = r0 + recs[i].len;
                if (start_off < r1 && r0 < cand_end) {
                    const size_t next_off = Wh3Arena::align_up(r1, eff_align);
                    if (next_off < r1) {
                        ok = false;
                        return false;
                    }
                    start_off = next_off;
                    bumped    = true;
                    break;
                }
            }
            if (!bumped) break;
        }
        const size_t end_off = start_off + bytes;
        if (base != nullptr && end_off > cap) {
            ok = false;
            return false;
        }
        for (uint32_t ph = 0u; ph < WH3_PH_COUNT; ++ph) {
            if ((phase_mask & (1u << ph)) != 0u && end_off > phase_cur[ph]) {
                phase_cur[ph] = end_off;
            }
        }
        if (end_off > peak_bytes) peak_bytes = end_off;
        if (rec_count >= 128u) {
            ok = false;
            return false;
        }
        recs[rec_count++] = AuditRecord{start_off, bytes, phase_mask};
        if (base != nullptr && ptr_out != nullptr) {
            *ptr_out = base + start_off;
        }
        return true;
    }

    template <typename T>
    bool alloc(T** ptr_out, size_t count, uint32_t phase_mask, size_t align = 64u) noexcept {
        void* raw = nullptr;
        if (!alloc_raw(ptr_out ? &raw : nullptr, count, sizeof(T), phase_mask, align)) return false;
        if (ptr_out != nullptr) *ptr_out = static_cast<T*>(raw);
        return true;
    }

    size_t phase_mark(uint32_t phase_mask) const noexcept {
        size_t m = 0u;
        for (uint32_t ph = 0u; ph < WH3_PH_COUNT; ++ph) {
            if ((phase_mask & (1u << ph)) != 0u && phase_cur[ph] > m) m = phase_cur[ph];
        }
        return m;
    }

    bool finalize(size_t& out_aligned_bytes) const noexcept {
        if (!ok) return false;
        // Unconditional O(N^2) pairwise phase-lifetime disjointness audit:
        for (uint32_t i = 0u; i < rec_count; ++i) {
            const size_t a0 = recs[i].off;
            const size_t a1 = a0 + recs[i].len;
            for (uint32_t j = i + 1u; j < rec_count; ++j) {
                if ((recs[i].mask & recs[j].mask) == 0u) continue;
                const size_t b0 = recs[j].off;
                const size_t b1 = b0 + recs[j].len;
                if (a0 < b1 && b0 < a1) return false;
            }
        }
        const size_t aligned = Wh3Arena::align_up(peak_bytes, WIREHAIR_V3_ARENA_ALIGNMENT);
        if (aligned < peak_bytes) return false;
        if (base != nullptr && aligned > cap) return false;
        out_aligned_bytes = aligned;
        return true;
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

// In-place 64x64 bit-matrix transpose: out[b] bit j == in[j] bit b (LSB = bit 0)
inline constexpr void wh3_transpose_bit64x64(uint64_t m[64]) noexcept {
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

consteval bool wh3_verify_transpose_bit64x64() noexcept {
    uint64_t orig[64]{}, tr[64]{};
    for (uint32_t j = 0u; j < 64u; ++j) {
        orig[j] = (static_cast<uint64_t>(j + 1u) * 0x9E3779B97F4A7C15ULL) ^ (1ULL << j);
        tr[j]   = orig[j];
    }
    wh3_transpose_bit64x64(tr);
    for (uint32_t b = 0u; b < 64u; ++b) {
        for (uint32_t j = 0u; j < 64u; ++j) {
            if (((tr[b] >> j) & 1ULL) != ((orig[j] >> b) & 1ULL)) return false;
        }
    }
    return true;
}
static_assert(wh3_verify_transpose_bit64x64(), "64x64 bit transpose sanity check");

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

inline constexpr uint32_t wh3_bit_width64(uint64_t x) noexcept {
    uint32_t w = 0u;
    if (x >> 32) { w += 32u; x >>= 32; }
    if (x >> 16) { w += 16u; x >>= 16; }
    if (x >>  8) { w +=  8u; x >>=  8; }
    if (x >>  4) { w +=  4u; x >>=  4; }
    if (x >>  2) { w +=  2u; x >>=  2; }
    if (x >>  1) { w +=  1u; x >>=  1; }
    return w + static_cast<uint32_t>(x);
}

inline constexpr uint64_t wh3_binom2_fast(uint32_t n) noexcept {
    return (static_cast<uint64_t>(n) * static_cast<uint64_t>(n - 1u)) >> 1;
}

inline constexpr uint64_t wh3_binom3_fast(uint32_t n) noexcept {
    return (n < 3u) ? 0ULL
        : ((((static_cast<uint64_t>(n) * static_cast<uint64_t>(n - 1u)) >> 1) *
            static_cast<uint64_t>(n - 2u)) * 0xAAAAAAAAAAAAAAABULL);
}

inline constexpr uint64_t wh3_binom4_fast(uint32_t n) noexcept {
    if (n < 4u) return 0ULL;
    const uint64_t p1 = (static_cast<uint64_t>(n) * static_cast<uint64_t>(n - 1u)) >> 1;
    const uint64_t p2 = (static_cast<uint64_t>(n - 2u) * static_cast<uint64_t>(n - 3u)) >> 1;
    return ((p1 * p2) >> 1) * 0xAAAAAAAAAAAAAAABULL;
}

static_assert(wh3_binom3_fast(3u) == 1ULL && wh3_binom3_fast(65536u) == wh3_binom_small(65536u, 3u),
              "0-IDIV binom3 exactness");
static_assert(wh3_binom4_fast(4u) == 1ULL && wh3_binom4_fast(65536u) == wh3_binom_small(65536u, 4u),
              "0-IDIV binom4 exactness");

inline double wh3_fast_sqrt(double x) noexcept {
#if defined(__GNUC__) || defined(__clang__)
    return __builtin_sqrt(x);
#else
    return std::sqrt(x);
#endif
}

// Exact O(1) pure-integer-verified colexicographic unranking of `rank in [0, C(n, k))` -> strictly ascending `out[0..k-1]` (k <= 4, n <= 65536)
// Zero 64-bit hardware IDIV instructions, MSVC/GCC/Clang portable, constexpr-clean, and 100% bit-identical!
inline constexpr void wh3_unrank_small(uint64_t rank, uint32_t n, uint32_t k, uint32_t out_idx[4]) noexcept {
    out_idx[0] = 0u; out_idx[1] = 0u; out_idx[2] = 0u; out_idx[3] = 0u;
    if (std::is_constant_evaluated()) {
        uint32_t hi_bound = n;
        for (uint32_t rem_k = k; rem_k >= 1u; --rem_k) {
            if (rem_k == 1u) {
                out_idx[0] = static_cast<uint32_t>(rank);
                break;
            }
            uint32_t lo = rem_k - 1u;
            uint32_t hi = hi_bound;
            while (lo + 1u < hi) {
                const uint32_t mid = (lo + hi) >> 1;
                const bool ok = (wh3_binom_small(mid, rem_k) <= rank);
                lo = ok ? mid : lo;
                hi = ok ? hi  : mid;
            }
            out_idx[rem_k - 1u] = lo;
            rank -= wh3_binom_small(lo, rem_k);
            hi_bound = lo;
        }
    } else {
        uint32_t hi_bound = n;
        if (k == 4u) {
            uint32_t lo = 3u;
            const uint32_t max_lo = hi_bound - 1u;
            if (rank > 0ULL) {
                const double q4 = wh3_fast_sqrt(wh3_fast_sqrt(24.0 * static_cast<double>(rank))) + 1.5;
                lo = static_cast<uint32_t>(q4);
                if (lo < 3u)     lo = 3u;
                if (lo > max_lo) lo = max_lo;
                while (lo < max_lo && wh3_binom4_fast(lo + 1u) <= rank) ++lo;
                while (lo > 3u     && wh3_binom4_fast(lo) > rank)       --lo;
            }
            out_idx[3] = lo;
            rank -= wh3_binom4_fast(lo);
            hi_bound = lo;
            k = 3u;
        }
        if (k == 3u) {
            uint32_t lo = 2u;
            const uint32_t max_lo = hi_bound - 1u;
            if (rank > 0ULL) {
                const double y = 6.0 * static_cast<double>(rank);
                uint64_t bits = 0ULL, div3_hi = 0ULL;
                std::memcpy(&bits, &y, sizeof(double));
                wh3_umul128(bits, 0xAAAAAAAAAAAAAAABULL, div3_hi);
                uint64_t cb_bits = (div3_hi >> 1) + 0x2A9F7893E4428000ULL;
                double g = 1.0;
                std::memcpy(&g, &cb_bits, sizeof(double));
                g = (2.0 * g + y / (g * g)) * (1.0 / 3.0);
                g = (2.0 * g + y / (g * g)) * (1.0 / 3.0);
                lo = static_cast<uint32_t>(g) + 1u;
                if (lo < 2u)     lo = 2u;
                if (lo > max_lo) lo = max_lo;
                while (lo < max_lo && wh3_binom3_fast(lo + 1u) <= rank) ++lo;
                while (lo > 2u     && wh3_binom3_fast(lo) > rank)       --lo;
            }
            out_idx[2] = lo;
            rank -= wh3_binom3_fast(lo);
            hi_bound = lo;
            k = 2u;
        }
        if (k == 2u) {
            uint32_t lo = 1u;
            const uint32_t max_lo = hi_bound - 1u;
            if (rank > 0ULL) {
                const double d = static_cast<double>((rank << 3) + 1ULL);
                lo = (static_cast<uint32_t>(wh3_fast_sqrt(d)) + 1u) >> 1;
                if (lo < 1u)     lo = 1u;
                if (lo > max_lo) lo = max_lo;
                while (lo < max_lo && wh3_binom2_fast(lo + 1u) <= rank) ++lo;
                while (lo > 1u     && wh3_binom2_fast(lo) > rank)       --lo;
            }
            out_idx[1] = lo;
            rank -= wh3_binom2_fast(lo);
            k = 1u;
        }
        if (k == 1u) {
            out_idx[0] = static_cast<uint32_t>(rank);
        }
    }
}

// Certified E1 Independent-Round Keyed Latin Rotor (Two-Partial-Round [q, q+2] Cross-Boundary Bound)
inline uint32_t wh3_keyed_latin_rotor(uint32_t pkt_id, uint32_t L_slots, uint64_t seed) noexcept {
    if (L_slots <= 1u) return 0u;
    const uint32_t mask  = L_slots - 1u;
    const uint32_t lgL   = wh3_ctz32(L_slots);
    const uint32_t phase = pkt_id & mask;
    const uint64_t rnd   = ((L_slots & mask) == 0u)
        ? static_cast<uint64_t>(pkt_id >> lgL)
        : (static_cast<uint64_t>(pkt_id) / static_cast<uint64_t>(L_slots));
    uint64_t mix = (rnd * 0x9E3779B97F4A7C15ULL) ^ seed;
    mix = (mix ^ (mix >> 30)) * 0xBF58476D1CE4E5B9ULL;
    const uint32_t odd1 = static_cast<uint32_t>(mix) | 1u;
    const uint32_t odd2 = static_cast<uint32_t>(mix >> 32) | 1u;
    const uint32_t add1 = static_cast<uint32_t>((mix >> 16) ^ (rnd * 0x85EBCA6Bu));
    const uint32_t sh   = (lgL / 2u >= 1u) ? (lgL / 2u) : 1u;
    uint32_t x = (phase * odd1) & mask;
    x ^= (x >> sh);
    x = ((x + add1) * odd2) & mask;
    x ^= (x >> sh);
    return x & mask;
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
    uint8_t*                 detach_buf;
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
    bool                     small_pool;        // true when pool_capacity < 65535 (16-bit indices!)

    // Per-systematic-ID state, 1-bit free-slot bitmap & 2-bit slot state [0 .. pool_capacity - 1]
    uint64_t*                sys_received_bits; // ceil(K / 64) words
    uint64_t*                free_slot_bits;    // ceil(pool_capacity / 64) words (1 = free, 0 = non-free)
    uint64_t*                slot_state_2b;     // ceil(pool_capacity / 32) words (2 bits/slot: 0..3)
    uint32_t                 free_words;
    uint32_t                 free_extra_hi;     // word cursor for extra slots >= K (top-down)
    uint32_t                 free_sys_hi;       // word cursor for systematic slots < K (top-down)
    uint32_t                 displaced_count;   // number of slot_state == 3u (multi-reserved async ring)

    // Reserved/committed slot metadata (capacity = K + max_extra_repairs)
    uint32_t                 pool_capacity;
    uint16_t*                slot_rx_pos16;     // WH3_PH_PRE_S2 (survives retries, aliases Stage 2!)
    uint32_t*                slot_rx_pos32;

    // Non-power-of-2 Lemire-mulhi open-addressing hash table for committed repair IDs >= K (WH3_PH_PRE_S2):
    uint32_t                 hash_cap;
    uint16_t*                hash_rx_pos16;     // 0xFFFFu = empty (WH3_PH_PRE_S2)
    uint32_t*                hash_rx_pos32;     // UINT32_MAX = empty (WH3_PH_PRE_S2)
    uint32_t*                extra_pkt_ids;     // [max_extra_repairs] post-decode extra-slot repair IDs (WH3_PH_ALL, 64B!)

    // Committed packet list [0 .. committed_count - 1]
    uint32_t*                rx_ids;
    uint16_t*                rx_slots16;
    uint32_t*                rx_slots32;
    uint32_t                 committed_count;
    uint32_t                 sys_received_count;
    bool                     decoded_ready;

    void*                    regime_state;

    inline uint8_t get_slot_state(uint32_t s) const noexcept {
        return static_cast<uint8_t>((slot_state_2b[s >> 5] >> ((s & 31u) * 2u)) & 3ULL);
    }
    inline void set_slot_state(uint32_t s, uint8_t st) noexcept {
        const uint32_t sh = (s & 31u) * 2u;
        slot_state_2b[s >> 5] = (slot_state_2b[s >> 5] & ~(3ULL << sh)) | (static_cast<uint64_t>(st & 3u) << sh);
    }
    inline uint32_t get_rx_slot(uint32_t r) const noexcept {
        return small_pool ? static_cast<uint32_t>(rx_slots16[r]) : rx_slots32[r];
    }
    inline void set_rx_slot(uint32_t r, uint32_t s) noexcept {
        if (small_pool) rx_slots16[r] = static_cast<uint16_t>(s);
        else            rx_slots32[r] = s;
    }
    inline uint32_t get_slot_rx_pos(uint32_t s) const noexcept {
        return small_pool ? static_cast<uint32_t>(slot_rx_pos16[s]) : slot_rx_pos32[s];
    }
    inline void set_slot_rx_pos(uint32_t s, uint32_t r) noexcept {
        if (small_pool) slot_rx_pos16[s] = static_cast<uint16_t>(r);
        else            slot_rx_pos32[s] = r;
    }
    inline uint32_t get_hash_pos(uint32_t h) const noexcept {
        if (small_pool) {
            const uint16_t v = hash_rx_pos16[h];
            return (v == 0xFFFFu) ? UINT32_MAX : static_cast<uint32_t>(v);
        }
        return hash_rx_pos32[h];
    }
    inline void set_hash_pos(uint32_t h, uint32_t r) noexcept {
        if (small_pool) hash_rx_pos16[h] = static_cast<uint16_t>(r);
        else            hash_rx_pos32[h] = r;
    }
    inline void mark_slot_free_bit(uint32_t s) noexcept {
        const uint32_t w = s >> 6;
        free_slot_bits[w] |= (1ULL << (s & 63u));
        if (s >= K) {
            if (w > free_extra_hi) free_extra_hi = w;
        } else {
            if (w > free_sys_hi) free_sys_hi = w;
        }
    }
    inline void clear_slot_free_bit(uint32_t s) noexcept {
        free_slot_bits[s >> 6] &= ~(1ULL << (s & 63u));
    }
};

inline constexpr uint32_t WH3_ENCODER_MAGIC = 0x57483345u; // "WH3E"
inline constexpr uint32_t WH3_DECODER_MAGIC = 0x57483344u; // "WH3D"

// R0 Cauchy MDS entry points (wh3_r0_cauchy.cpp)
bool wh3_r0_encoder_layout(uint32_t K, uint32_t S, Wh3LayoutPlanner& plan, Wh3EncoderBase* enc) noexcept;
WirehairV3Result wh3_r0_encoder_encode(Wh3EncoderBase* enc) noexcept;
WirehairV3Result wh3_r0_encoder_emit_repair(const Wh3EncoderBase* enc, uint32_t repair_id, uint8_t* out) noexcept;
WirehairV3Result wh3_r0_encoder_emit_repair_batch(
    const Wh3EncoderBase* enc,
    const uint32_t* repair_ids,
    void* const* repairs_out,
    uint32_t count) noexcept;

bool wh3_r0_decoder_layout(uint32_t K, uint32_t S, uint32_t max_extra, uint32_t max_workers, Wh3LayoutPlanner& plan, Wh3DecoderBase* dec) noexcept;
WirehairV3Result wh3_r0_decoder_solve(Wh3DecoderBase* dec) noexcept;

// R1 Flat uint16_t entry points (wh3_r1_flat.cpp)
bool wh3_r1_encoder_layout(uint32_t K, uint32_t S, uint32_t max_workers, Wh3LayoutPlanner& plan, Wh3EncoderBase* enc) noexcept;
WirehairV3Result wh3_r1_encoder_encode(Wh3EncoderBase* enc) noexcept;
WirehairV3Result wh3_r1_encoder_emit_repair(const Wh3EncoderBase* enc, uint32_t repair_id, uint8_t* out, uint32_t out_bytes) noexcept;
WirehairV3Result wh3_r1_encoder_emit_repair_batch(const Wh3EncoderBase* enc, const uint32_t* repair_ids, void* const* repairs_out, uint32_t count) noexcept;

bool wh3_r1_decoder_layout(uint32_t K, uint32_t S, uint32_t max_extra, uint32_t max_workers, Wh3LayoutPlanner& plan, Wh3DecoderBase* dec) noexcept;
WirehairV3Result wh3_r1_decoder_solve(Wh3DecoderBase* dec) noexcept;

// R2 Circular Ring entry points (wh3_r2_ring.cpp)
bool wh3_r2_encoder_layout(uint32_t K, uint32_t S, uint32_t max_workers, Wh3LayoutPlanner& plan, Wh3EncoderBase* enc) noexcept;
WirehairV3Result wh3_r2_encoder_encode(Wh3EncoderBase* enc) noexcept;
WirehairV3Result wh3_r2_encoder_emit_repair(const Wh3EncoderBase* enc, uint32_t repair_id, uint8_t* out, uint32_t out_bytes) noexcept;
WirehairV3Result wh3_r2_encoder_emit_repair_batch(const Wh3EncoderBase* enc, const uint32_t* repair_ids, void* const* repairs_out, uint32_t count) noexcept;

bool wh3_r2_decoder_layout(uint32_t K, uint32_t S, uint32_t max_extra, uint32_t max_workers, Wh3LayoutPlanner& plan, Wh3DecoderBase* dec) noexcept;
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
