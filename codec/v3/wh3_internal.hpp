#pragma once

#include "wh3_kernels.hpp"
#include <cstddef>
#include <cstdint>
#include <cstring>

namespace wirehair_v3 {

// ============================================================================
// Baseline-Clean Bit Utilities (Zero popcnt / tzcnt / lzcnt SIMD emission!)
// ============================================================================

inline uint32_t wh3_popcount32(uint32_t x) noexcept {
    x = x - ((x >> 1) & 0x55555555u);
    x = (x & 0x33333333u) + ((x >> 2) & 0x33333333u);
    return (((x + (x >> 4)) & 0x0F0F0F0Fu) * 0x01010101u) >> 24;
}

inline uint32_t wh3_ctz32(uint32_t x) noexcept {
    if (x == 0u) return 32u;
    uint32_t n = 0u;
    if ((x & 0x0000FFFFu) == 0u) { n += 16u; x >>= 16; }
    if ((x & 0x000000FFu) == 0u) { n +=  8u; x >>=  8; }
    if ((x & 0x0000000Fu) == 0u) { n +=  4u; x >>=  4; }
    if ((x & 0x00000003u) == 0u) { n +=  2u; x >>=  2; }
    if ((x & 0x00000001u) == 0u) { n +=  1u; }
    return n;
}

inline uint32_t wh3_bit_ceil32(uint32_t x) noexcept {
    if (x <= 1u) return 1u;
    --x;
    x |= x >> 1;
    x |= x >> 2;
    x |= x >> 4;
    x |= x >> 8;
    x |= x >> 16;
    return x + 1u;
}

inline uint32_t wh3_floor_log2_u32(uint32_t x) noexcept {
    uint32_t r = 0u;
    while (x > 1u) {
        x >>= 1;
        ++r;
    }
    return r;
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
        const size_t bytes = count * elem_bytes;
        const size_t aligned = align_up(total, align);
        if (aligned < total || bytes > (~size_t(0)) - aligned) return false;
        total = aligned + bytes;
        return true;
    }

    void* alloc_bytes(size_t n, size_t a = 64u) noexcept {
        if (n == 0u) return base + used;
        const size_t off = align_up(used, a);
        if (off < used || off > cap || n > cap - off) return nullptr;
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
// Deterministic PRNGs, Bijections, Keyed 6x64 Feistel Sketch & Keyed Rotor
// ============================================================================

struct Wh3SplitMix64 {
    uint64_t s;
    explicit constexpr Wh3SplitMix64(uint64_t seed = 1ULL) noexcept : s(seed) {}

    inline uint64_t next() noexcept {
        uint64_t z = (s += 0x9E3779B97F4A7C15ULL);
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31);
    }

    // Exact 64-bit multiply-high Lemire reduction (0% 24-bit truncation bug at 4M!)
    inline uint32_t bound(uint32_t range) noexcept {
        if (range <= 1u) return 0u;
#if defined(__SIZEOF_INT128__)
        return static_cast<uint32_t>((static_cast<wh3_u128>(next()) * static_cast<wh3_u128>(range)) >> 64);
#else
        return static_cast<uint32_t>(next() % range);
#endif
    }
};

inline uint64_t wh3_rol64(uint64_t x, int r) noexcept {
    return (x << r) | (x >> (64 - r));
}

inline void wh3_arx128(uint64_t id, uint64_t k0, uint64_t k1, uint64_t& a, uint64_t& b) noexcept {
    a = (id ^ k0) + 0x9E3779B97F4A7C15ULL;
    b = ((id << 1) ^ k1) + 0xBF58476D1CE4E5B9ULL;
    for (int r = 0; r < 3; ++r) {
        a += b;
        b = wh3_rol64(b, 13) ^ a;
        a = wh3_rol64(a, 32) + b;
        b = wh3_rol64(b, 17) ^ a;
        a += 0x94D049BB133111EBULL * static_cast<uint64_t>(r + 1);
    }
}

// Fast 64-bit non-cryptographic payload fingerprint for duplicate-ID conflict detection
inline uint64_t wh3_fingerprint_bytes(const void* data, size_t len, uint32_t packet_id) noexcept {
    const uint8_t* p = static_cast<const uint8_t*>(data);
    uint64_t h0 = 0x9E3779B97F4A7C15ULL ^ (static_cast<uint64_t>(packet_id) * 0xBF58476D1CE4E5B9ULL);
    uint64_t h1 = 0xD1B54A32D192ED03ULL ^ static_cast<uint64_t>(len);
    size_t i = 0;
    for (; i + 8 <= len; i += 8) {
        uint64_t w = 0;
        std::memcpy(&w, p + i, 8);
        h0 = wh3_rol64(h0 ^ w, 27) * 0x94D049BB133111EBULL;
        h1 = (h1 + w) * 0xBF58476D1CE4E5B9ULL;
    }
    if (i < len) {
        uint64_t tail = 0;
        for (size_t k = i; k < len; ++k) {
            tail |= static_cast<uint64_t>(p[k]) << (8u * (k - i));
        }
        h0 ^= tail;
        h0 *= 0x94D049BB133111EBULL;
    }
    return (h0 ^ wh3_rol64(h1, 31) ^ (h0 >> 33));
}

// Certified E3b Keyed 36-bit 4-round balanced Feistel bijection (18+18 bits) -> 6x64 = 384 buckets
inline uint64_t wh3_keyed_feistel36(uint32_t col, uint64_t key) noexcept {
    uint32_t l = col & 0x3FFFFu;
    uint32_t r = (col >> 18) & 0x3FFFFu;
    for (int rnd = 0; rnd < 4; ++rnd) {
        uint64_t z = ((static_cast<uint64_t>(r) ^ (key >> (rnd * 11))) +
                      0x9E3779B97F4A7C15ULL * static_cast<uint64_t>(rnd + 1));
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        const uint32_t f  = static_cast<uint32_t>(z >> 27) & 0x3FFFFu;
        const uint32_t nl = r;
        const uint32_t nr = l ^ f;
        l = nl;
        r = nr;
    }
    return static_cast<uint64_t>(l) | (static_cast<uint64_t>(r) << 18);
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
// Exact Rabin-Certified S-TAIL Finite-Field Arithmetic (D in {40,48,56,72..112})
// ============================================================================

inline uint32_t wh3_tail_low_poly(uint32_t tail_bytes) noexcept {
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

#if defined(__SIZEOF_INT128__)
inline wh3_u128 wh3_tail_mask(uint32_t tail_bytes) noexcept {
    const uint32_t deg = tail_bytes * 8u;
    return (static_cast<wh3_u128>(1) << deg) - static_cast<wh3_u128>(1);
}

inline wh3_u128 wh3_tail_load(const uint8_t* p, uint32_t tail_bytes) noexcept {
    wh3_u128 v = 0;
    for (uint32_t i = 0; i < tail_bytes; ++i) {
        v |= static_cast<wh3_u128>(p[i]) << (8u * i);
    }
    return v;
}

inline void wh3_tail_store(uint8_t* p, wh3_u128 v, uint32_t tail_bytes) noexcept {
    for (uint32_t i = 0; i < tail_bytes; ++i) {
        p[i] = static_cast<uint8_t>((v >> (8u * i)) & 0xFFu);
    }
}

inline wh3_u128 wh3_tail_mul(wh3_u128 a, wh3_u128 b, uint32_t tail_bytes) noexcept {
    const uint32_t deg  = tail_bytes * 8u;
    const wh3_u128 mask = wh3_tail_mask(tail_bytes);
    const wh3_u128 poly = static_cast<wh3_u128>(wh3_tail_low_poly(tail_bytes));
    const wh3_u128 top  = static_cast<wh3_u128>(1) << (deg - 1u);
    a &= mask;
    b &= mask;
    wh3_u128 res = 0;
    while (b != 0) {
        if (b & 1u) res ^= a;
        b >>= 1;
        const bool hi = (a & top) != 0;
        a = (a << 1) & mask;
        if (hi) a ^= poly;
    }
    return res;
}

inline wh3_u128 wh3_tail_inv(wh3_u128 a, uint32_t tail_bytes) noexcept {
    const wh3_u128 mask = wh3_tail_mask(tail_bytes);
    a &= mask;
    if (a == 0) return 0;
    // a^(2^deg - 2) = prod_{i=1}^{deg-1} a^(2^i)
    const uint32_t deg = tail_bytes * 8u;
    wh3_u128 r  = 1;
    wh3_u128 sq = a;
    for (uint32_t i = 1; i < deg; ++i) {
        sq = wh3_tail_mul(sq, sq, tail_bytes);
        r  = wh3_tail_mul(r, sq, tail_bytes);
    }
    return r;
}
#endif

// Compute exact sparse lane decomposition for arbitrary unpadded block_bytes S >= 7:
//   - S == 7           : 0 u64 lanes, 1 tail lane of 7 B (D = 56 > 52)
//   - S >= 8, S%8 == 0 : S/8 u64 lanes, 0 tail lanes
//   - S >  8, S%8 == 7 : S/8 u64 lanes, 1 tail lane of 7 B (D = 56 > 52)
//   - S >  8, S%8 in 1..6: (S/8 - 1) u64 lanes, 1 tail lane of (8 + S%8) in 9..14 B (D = 72..112 > 52)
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

    // Per-systematic-ID state & repair hash table
    uint64_t*                sys_received_bits; // ceil(K / 64) words
    uint32_t*                vacant_sys_stack;  // vacant slots in [0..K-1] available to stage repairs
    uint32_t                 vacant_top;
    uint32_t                 extra_used;

    // Reserved/committed slot metadata (capacity = K + max_extra_repairs)
    uint32_t                 pool_capacity;
    uint8_t*                 slot_state;        // 0 = free, 1 = reserved, 2 = committed
    uint32_t*                slot_pkt_id;
    uint64_t*                slot_fingerprint;

    // Open-addressing hash table for committed repair IDs >= K (size = hash_cap = power of 2)
    uint32_t                 hash_cap;
    uint32_t*                hash_pkt_id;       // UINT32_MAX = empty
    uint32_t*                hash_slot;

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
bool wh3_r0_encoder_size(uint32_t K, uint32_t S, WirehairV3SourcePolicy pol, size_t& out_bytes) noexcept;
WirehairV3Result wh3_r0_encoder_init(Wh3EncoderBase* enc, Wh3Arena& arena) noexcept;
WirehairV3Result wh3_r0_encoder_encode(Wh3EncoderBase* enc) noexcept;
WirehairV3Result wh3_r0_encoder_emit_repair(const Wh3EncoderBase* enc, uint32_t repair_id, uint8_t* out) noexcept;

bool wh3_r0_decoder_size(uint32_t K, uint32_t S, uint32_t max_extra, uint32_t max_workers, size_t& out_bytes) noexcept;
WirehairV3Result wh3_r0_decoder_init(Wh3DecoderBase* dec, Wh3Arena& arena) noexcept;
WirehairV3Result wh3_r0_decoder_solve(Wh3DecoderBase* dec) noexcept;

// R1 Flat uint16_t entry points (wh3_r1_flat.cpp)
bool wh3_r1_encoder_size(uint32_t K, uint32_t S, WirehairV3SourcePolicy pol, uint32_t max_workers, size_t& out_bytes) noexcept;
WirehairV3Result wh3_r1_encoder_init(Wh3EncoderBase* enc, Wh3Arena& arena) noexcept;
WirehairV3Result wh3_r1_encoder_encode(Wh3EncoderBase* enc) noexcept;
WirehairV3Result wh3_r1_encoder_emit_repair(const Wh3EncoderBase* enc, uint32_t repair_id, uint8_t* out) noexcept;

bool wh3_r1_decoder_size(uint32_t K, uint32_t S, uint32_t max_extra, uint32_t max_workers, size_t& out_bytes) noexcept;
WirehairV3Result wh3_r1_decoder_init(Wh3DecoderBase* dec, Wh3Arena& arena) noexcept;
WirehairV3Result wh3_r1_decoder_solve(Wh3DecoderBase* dec) noexcept;

// R2 Circular Ring entry points (wh3_r2_ring.cpp)
bool wh3_r2_encoder_size(uint32_t K, uint32_t S, WirehairV3SourcePolicy pol, uint32_t max_workers, size_t& out_bytes) noexcept;
WirehairV3Result wh3_r2_encoder_init(Wh3EncoderBase* enc, Wh3Arena& arena) noexcept;
WirehairV3Result wh3_r2_encoder_encode(Wh3EncoderBase* enc) noexcept;
WirehairV3Result wh3_r2_encoder_emit_repair(const Wh3EncoderBase* enc, uint32_t repair_id, uint8_t* out) noexcept;

bool wh3_r2_decoder_size(uint32_t K, uint32_t S, uint32_t max_extra, uint32_t max_workers, size_t& out_bytes) noexcept;
WirehairV3Result wh3_r2_decoder_init(Wh3DecoderBase* dec, Wh3Arena& arena) noexcept;
WirehairV3Result wh3_r2_decoder_solve(Wh3DecoderBase* dec) noexcept;

// Helper to read pointer to source block `c` (0 <= c < K) on encoder
inline const uint8_t* wh3_encoder_source_block_ptr(
    const Wh3EncoderBase* enc,
    uint32_t c,
    uint8_t* temp_last_block) noexcept
{
    const uint8_t* base = (enc->owned_msg != nullptr) ? enc->owned_msg : enc->borrowed_msg;
    if (c + 1u < enc->K || enc->final_block_bytes == enc->block_bytes) {
        return base + static_cast<size_t>(c) * enc->block_bytes;
    }
    // Partial final block: copy only meaningful bytes [0..final_block_bytes) and zero-pad
    if (enc->owned_msg != nullptr) {
        return enc->owned_msg + static_cast<size_t>(c) * enc->block_bytes;
    }
    std::memcpy(temp_last_block, base + static_cast<size_t>(c) * enc->block_bytes, enc->final_block_bytes);
    std::memset(temp_last_block + enc->final_block_bytes, 0, enc->block_bytes - enc->final_block_bytes);
    return temp_last_block;
}

} // namespace wirehair_v3
