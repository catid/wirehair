// Copyright (c) 2026 Christopher A. Taylor.  All rights reserved.
// BSD-3-Clause License.
//
// Wirehair V3 Pure-Binary + 32/48-Row GF(2^64) (0x1B) Krylov Matrix-Pencil Solver
// (Direct Port of Serval v2 BLOCK_PC, Extended Continuously Across K = 2 .. 262,144).
//
// Architecture:
//   - Dual-width internal template `<typename ColIdx>` (`uint16_t` for Pc16 K <= 58,368 (with E <= 1,024);
//     `uint32_t` for Pc32 58,369 <= K <= 262,144) in anonymous namespace (0 weak/COMDAT leaks).
//   - Flat-CSR + DSU sparse inactivation peeling (4 B/row packed `rs_hot`, 0 `rs_touch` writes).
//   - Slabbed `symbolic_f_and_h` (`sw <= 8` u16, `sw <= 4` u32) bounding `F_slab` in L3 cache.
//   - SWAR or M4RI up to 8-bit Gray-code RREF -> deferred 8x8 GFNI bit-panel compilation.
//   - Reverse 64/96-bit heavy-tag propagation -> recursive singular-B' + cyclic Krylov
//     companion-chain `Wh3PencilSchedule` (<= 94 1-bit shifts + 1..3 GF(2^64) muls/strip).
//   - Pure-binary `Wh3U128` S-TAIL Krylov companion solver for odd `block_bytes >= 7`
//     (0 GF(2^8) tables, 0 wire padding, 0 extra failure probability).
//   - Stateful 2-stage encoder (`SymbolicEncoderPlan` + Strip-Major `D_table[strip][n][64 B]`)
//     with 100% const-pure lock-free `1T` & `63T` `strided emission` and `< 12 KiB` worker frames.
//   - 100% L99 missing-source support caching (`PackedEmit5` 12 B on Pc32, flat u16 on Pc16)
//     achieving flat L10/L50/L99 decode throughput within <= 1.09x `1T` zero-copy live RAM.

#include "wh3_internal.hpp"

namespace wirehair {
namespace v3 {

namespace {

inline constexpr uint64_t kMask48   = (uint64_t{1u} << 48u) - 1ULL;
inline constexpr uint64_t kGf64Poly = 0x1Bu;

struct Wh3BumpArena {
    uint8_t* base     = nullptr;
    size_t   cap      = 0u;
    size_t   orig_cap = 0u;
    size_t   pos      = 0u;
    size_t   peak     = 0u;

    void init(void* ws, size_t ws_bytes) noexcept {
        base     = static_cast<uint8_t*>(ws);
        // BUG-18: Mask capacity down to a multiple of 64 B so top-of-arena tail slices
        // (`arena->base + (arena->cap - aligned_bytes)`) are always 64-byte aligned!
        cap      = ws_bytes & ~size_t{63u};
        orig_cap = cap;
        pos      = 0u;
        peak     = 0u;
    }

    void note_peak() noexcept {
        const size_t tail_pinned = (orig_cap > cap) ? (orig_cap - cap) : 0u;
        const size_t used        = pos + tail_pinned;
        if (used > peak) peak = used;
    }

    size_t mark() const noexcept { return pos; }
    void rewind(size_t m) noexcept { pos = m; }

    size_t remaining() const noexcept {
        const size_t aligned_pos = wh3_align_up_64(pos);
        return (aligned_pos < cap) ? (cap - aligned_pos) : 0u;
    }

    void* alloc_bytes(size_t bytes) noexcept {
        if (pos > (~size_t{0u}) - 63u || bytes > (~size_t{0u}) - 63u) return nullptr;
        const size_t aligned_pos = wh3_align_up_64(pos);
        const size_t aligned_sz  = wh3_align_up_64(bytes);
        if (aligned_pos > cap || aligned_sz > cap - aligned_pos) return nullptr;
        void* p = base + aligned_pos;
        pos = aligned_pos + aligned_sz;
        note_peak();
        return p;
    }

    template <typename T>
    T* alloc(size_t count) noexcept {
        static_assert(!std::is_const_v<T> &&
                          std::is_trivially_default_constructible_v<T> &&
                          std::is_trivially_destructible_v<T>,
                      "Wh3BumpArena::alloc requires trivial non-const types");
        size_t bytes = 0u;
        if (!wh3_checked_mul_sz(count, sizeof(T), &bytes)) return nullptr;
        void* raw = alloc_bytes(bytes);
        if (raw == nullptr) return nullptr;
        if (count == 0u) return static_cast<T*>(raw);
        return ::new (raw) T[count];
    }
};

template <typename T>
inline T* start_trivial_array(void* p, size_t count) noexcept {
    static_assert(!std::is_const_v<T> &&
                      std::is_trivially_default_constructible_v<T> &&
                      std::is_trivially_destructible_v<T>,
                  "start_trivial_array requires trivial non-const types");
    return (count == 0u) ? static_cast<T*>(p) : ::new (p) T[count];
}

template <typename ColIdx>
inline constexpr ColIdx col_sentinel() noexcept {
    return static_cast<ColIdx>(~ColIdx{0u});
}

// ============================================================================
// Scalar GF(2^64) Helpers & 8x8 GFNI Bit-Panel Packers
// ============================================================================

inline uint64_t gf64_xt_scalar(uint64_t a) noexcept {
    const uint64_t m = 0ULL - (a >> 63u);
    return (a << 1u) ^ (m & kGf64Poly);
}





// Pure-register GF(2^64) multiply & Extended-GCD inversion for m <= 32 (K <= 256):
// eliminates 12..18 narrow-store-to-wide-ZMM-load forwarding stalls and 63 serial squarings!
WH3_NOINLINE uint64_t gf64_mul_reg(uint64_t a, uint64_t b) noexcept {
    uint64_t lo = 0ULL, hi = 0ULL;
    for (uint32_t k = 0u; k < 8u; ++k) {
        const uint64_t m = 0ULL - ((b >> k) & 1ULL);
        lo ^= (a << k) & m;
        if (k > 0u) hi ^= (a >> (64u - k)) & m;
    }
    for (uint32_t k = 8u; k < 64u; k += 8u) {
        const uint32_t byte = static_cast<uint32_t>((b >> k) & 0xFFu);
        if (byte != 0u) {
            uint64_t w_lo = 0ULL, w_hi = 0ULL;
            for (uint32_t j = 0u; j < 8u; ++j) {
                const uint64_t m = 0ULL - ((byte >> j) & 1u);
                const uint32_t sh = k + j;
                w_lo ^= (a << sh) & m;
                w_hi ^= (a >> (64u - sh)) & m;
            }
            lo ^= w_lo;
            hi ^= w_hi;
        }
    }
    const uint64_t mlo     = hi ^ (hi << 1u) ^ (hi << 3u) ^ (hi << 4u);
    const uint64_t ov_bits = (hi >> 60u) ^ (hi >> 61u) ^ (hi >> 63u);
    const uint64_t red     = ov_bits ^ (ov_bits << 1u) ^ (ov_bits << 3u) ^ (ov_bits << 4u);
    return lo ^ mlo ^ red;
}

WH3_NOINLINE uint64_t gf64_inv_egcd_scalar(uint64_t a) noexcept {
    if (a <= 1ULL) return a;
    uint32_t du = wh3_bit_length64(a) - 1u;
    uint64_t u  = a;
    uint64_t b  = 1ULL;
    const uint32_t s0 = 64u - du;
    uint64_t v  = kGf64Poly ^ (u << s0);
    uint64_t c  = (b << s0);
    while (u != 1ULL) {
        if (v == 1ULL) return c;
        uint32_t dv = wh3_bit_length64(v) - 1u;
        if (du < dv) {
            const uint64_t tu = u; u = v; v = tu;
            const uint64_t tb = b; b = c; c = tb;
            const uint32_t td = du; du = dv; dv = td;
        }
        const uint32_t sh = du - dv;
        u ^= (v << sh);
        b ^= (c << sh);
        du = wh3_bit_length64(u) - 1u;
    }
    return b;
}

inline uint64_t pack_8x8_gfni_from_col_bytes(uint64_t x) noexcept {
    uint64_t t = (x ^ (x >> 7u)) & UINT64_C(0x00AA00AA00AA00AA);
    x = x ^ t ^ (t << 7u);
    t = (x ^ (x >> 14u)) & UINT64_C(0x0000CCCC0000CCCC);
    x = x ^ t ^ (t << 14u);
    t = (x ^ (x >> 28u)) & UINT64_C(0x00000000F0F0F0F0);
    x = x ^ t ^ (t << 28u);
    return ((x & UINT64_C(0x00000000000000FF)) << 56u) |
           ((x & UINT64_C(0x000000000000FF00)) << 40u) |
           ((x & UINT64_C(0x0000000000FF0000)) << 24u) |
           ((x & UINT64_C(0x00000000FF000000)) <<  8u) |
           ((x & UINT64_C(0x000000FF00000000)) >>  8u) |
           ((x & UINT64_C(0x0000FF0000000000)) >> 24u) |
           ((x & UINT64_C(0x00FF000000000000)) >> 40u) |
           ((x & UINT64_C(0xFF00000000000000)) >> 56u);
}

// Inverse of `pack_8x8_gfni_from_col_bytes`: bswap64 FIRST, then 8x8 bit transpose!
inline uint64_t unpack_8x8_col_bytes_from_gfni(uint64_t mat) noexcept {
    uint64_t x = ((mat & UINT64_C(0x00000000000000FF)) << 56u) |
                 ((mat & UINT64_C(0x000000000000FF00)) << 40u) |
                 ((mat & UINT64_C(0x0000000000FF0000)) << 24u) |
                 ((mat & UINT64_C(0x00000000FF000000)) <<  8u) |
                 ((mat & UINT64_C(0x000000FF00000000)) >>  8u) |
                 ((mat & UINT64_C(0x0000FF0000000000)) >> 24u) |
                 ((mat & UINT64_C(0x00FF000000000000)) >> 40u) |
                 ((mat & UINT64_C(0xFF00000000000000)) >> 56u);
    uint64_t t = (x ^ (x >> 7u)) & UINT64_C(0x00AA00AA00AA00AA);
    x = x ^ t ^ (t << 7u);
    t = (x ^ (x >> 14u)) & UINT64_C(0x0000CCCC0000CCCC);
    x = x ^ t ^ (t << 14u);
    t = (x ^ (x >> 28u)) & UINT64_C(0x00000000F0F0F0F0);
    x = x ^ t ^ (t << 28u);
    return x;
}

inline uint64_t pack_8x8_gfni_block_aligned(const uint64_t* rows_words,
                                            size_t row_stride_words,
                                            uint32_t total_rows,
                                            uint32_t total_cols,
                                            uint32_t bi,
                                            uint32_t bj,
                                            uint32_t col_word_offset) noexcept {
    const uint32_t word_idx  = col_word_offset + (bj >> 3u);
    const uint32_t bit_shift = (bj & 7u) * 8u;
    const uint32_t rem_cols  = (bj * 8u < total_cols) ? (total_cols - bj * 8u) : 0u;
    const uint8_t  col_mask  = (rem_cols >= 8u) ? 0xFFu : static_cast<uint8_t>((1u << rem_cols) - 1u);
    uint64_t mat = 0ULL;
    const uint32_t r_base = bi * 8u;
    const uint32_t r_lim  = (r_base + 8u <= total_rows) ? 8u : (total_rows - r_base);
    for (uint32_t ri = 0u; ri < r_lim; ++ri) {
        const uint64_t* rw = rows_words + static_cast<size_t>(r_base + ri) * row_stride_words;
        const uint8_t mask = static_cast<uint8_t>((rw[word_idx] >> bit_shift) & col_mask);
        mat |= static_cast<uint64_t>(mask) << ((7u - ri) * 8u);
    }
    return mat;
}

// OPT-05: Scalar SWAR 32-byte `{lo16, hi16}` nibble-shuffle LUT builder matching
// `avx2_affine_luts(mat)` bit-for-bit for non-GFNI SIMD ISAs (SSSE3, AVX2, AVX512, NEON).
inline void build_nibble_lut16_scalar(uint8_t c0, uint8_t c1, uint8_t c2, uint8_t c3, uint8_t out16[16]) noexcept {
    const uint64_t b01 = (static_cast<uint64_t>(c1) << 16u) |
                         (static_cast<uint64_t>(c0) <<  8u) |
                         (static_cast<uint64_t>(static_cast<uint8_t>(c0 ^ c1)) << 24u);
    const uint64_t l0  = b01 | ((b01 ^ (static_cast<uint64_t>(c2) * UINT64_C(0x01010101))) << 32u);
    const uint64_t l1  = l0 ^ (static_cast<uint64_t>(c3) * UINT64_C(0x0101010101010101));
    wh3_store_le64(out16 + 0u, l0);
    wh3_store_le64(out16 + 8u, l1);
}

inline void pack_gfni_mat_to_lut32(uint64_t mat, uint8_t out32[32]) noexcept {
    if (mat == 0ULL) {
        std::memset(out32, 0, 32u);
        return;
    }
    const uint64_t x = unpack_8x8_col_bytes_from_gfni(mat);
    build_nibble_lut16_scalar(static_cast<uint8_t>(x),
                              static_cast<uint8_t>(x >>  8u),
                              static_cast<uint8_t>(x >> 16u),
                              static_cast<uint8_t>(x >> 24u),
                              out32);
    build_nibble_lut16_scalar(static_cast<uint8_t>(x >> 32u),
                              static_cast<uint8_t>(x >> 40u),
                              static_cast<uint8_t>(x >> 48u),
                              static_cast<uint8_t>(x >> 56u),
                              out32 + 16u);
}

inline void pack_gfni_panel_to_lut32(const uint64_t* gfni_blocks, size_t block_count, uint8_t* dst_lut32) noexcept {
    for (size_t i = 0u; i < block_count; ++i) {
        pack_gfni_mat_to_lut32(gfni_blocks[i], dst_lut32 + i * 32u);
    }
}

inline bool isa_wants_panel_lut32(uint32_t isa_id) noexcept {
    // Non-GFNI SIMD ISAs: SSSE3 (2), AVX2 (3), AVX512 without GFNI (5), ARM64 NEON (7), ARM64 NEON_PMULL (8)
    return (isa_id == 2u || isa_id == 3u || isa_id == 5u || isa_id == 7u || isa_id == 8u || isa_id == 9u || isa_id == 10u);
}

inline constexpr bool isa_is_arm_neon(uint32_t isa_id) noexcept {
    return (isa_id == static_cast<uint32_t>(WirehairV3Isa_NEON)) ||
           (isa_id == static_cast<uint32_t>(WirehairV3Isa_NEON_PMULL)) ||
           (isa_id == static_cast<uint32_t>(WirehairV3Isa_NEON_SHA3));
}

inline constexpr bool isa_direct_indices(uint32_t isa) noexcept {
#if defined(WH3_COMPILED_WASM_SIMD128)
    if (isa == WirehairV3Isa_WASM_SIMD128) return true;
#endif
    return (isa >= WirehairV3Isa_AVX2 && isa <= WirehairV3Isa_AVX512_GFNI);
}

inline constexpr uint32_t choose_decoder_strip_group(uint32_t k,
                                                     uint32_t num_strips_64,
                                                     uint32_t max_strip_workers,
                                                     bool has_inplace_w) noexcept {
    if (!has_inplace_w || num_strips_64 < 64u) return 1u;
#if defined(__aarch64__) || defined(_M_ARM64)
    // Pair two solved strips with two staged inputs. Each 128-byte read
    // covers one Apple cache line or two Neoverse lines per packet.
    if (num_strips_64 >= 256u && k > 64u && max_strip_workers <= 2u) return 4u;
#endif
    if (k <= 512u) return 8u;
    if (k <= 1024u || (k <= 4096u && num_strips_64 >= 256u &&
                       num_strips_64 / max_strip_workers >= 4u)) return 4u;
    return 1u;
}

inline size_t group_bucket_bytes(uint32_t group, uint32_t m3_blk) noexcept {
    return group == 4u ? 3u * size_t(m3_blk) * 512u : 0u;
}

// +--------------------------------------------------------------------------+
// | 3-Subphase L3-Tiled Monotonic Multi-Strip Slab Engine (G in {2,4,8,16})  |
// +--------------------------------------------------------------------------+
// | Eliminates random 4 KiB STLB page walks across K = 4,096..262,144:       |
// |                                                                          |
// |  output_blocks[0 .. K-1] (DRAM)      slab_base[0..G-1][0..n-1] (L3)      |
// |  +--------------------------+   (A)  +------------------------------+    |
// |  | slot 0: [G x 64 B] ------+------->| dg[0..G-1][slot_map[0]]      |    |
// |  | slot 1: [G x 64 B] ------+------->| dg[0..G-1][slot_map[1]]      |    |
// |  |   ... monotonic sweep ...|        |   (2-pass 256-blk STLB cap)  |    |
// |  +--------------------------+        +--------------+---------------+    |
// |                                                     |                    |
// |                                      (B) In-L3 Solve (Pass1 -> Unpeel    |
// |                                          b = L*y -> Pencil -> Repeel;    |
// |                                          0 input_ptrs DRAM/STLB reads!)  |
// |                                                     |                    |
// |  output_blocks[miss_id] (DRAM)                      v                    |
// |  +--------------------------+   (C)  +------------------------------+    |
// |  | 32 missing blocks pinned |<-------+ Emit all G strips while 32   |    |
// |  | in 64-entry L1 DTLB      |        | dest pages stay L1-DTLB hot  |    |
// |  +--------------------------+        +------------------------------+    |
// +--------------------------------------------------------------------------+
struct L3DecoderExtraPiv {
    const uint8_t* ptr;
    uint32_t       step;
    uint32_t       pad;
};

struct L3DecoderSlabParams {
    uint32_t slab_strips;   // 0 => baseline strip loop; >= 2 => monotonic multi-strip slab
    uint32_t solve_workers; // concurrent strips solved in Sub-phase B
    uint32_t y_strips;      // WH-ALG-R4-01: 0 => backward-unpeel, sw => disjoint Schur Y strips (0 unpeel!)
    size_t   total_bytes;   // required worker_full_base bytes when slab_strips >= 2
};

inline bool compute_l3_slab_params(const Wh3PcParams& pm,
                                   uint32_t block_bytes,
                                   uint32_t num_strips_64,
                                   uint32_t max_workers,
                                   uint32_t isa_id,
                                   uint32_t dec_strip_grp,
                                   size_t d_str_b,
                                   size_t w_buf_b,
                                   size_t shared_b,
                                   size_t ab_buf_b,
                                   L3DecoderSlabParams* out) noexcept {
    *out = {0u, 0u, 0u, 0u};
    if (!wh3_isa_supports_l3_slab(isa_id) ||
        pm.k < 4096u || num_strips_64 < 2u || dec_strip_grp > 1u || w_buf_b != 0u) {
        return true;
    }
    const uint64_t msg_bytes_est = static_cast<uint64_t>(pm.k) * static_cast<uint64_t>(block_bytes);
    if (msg_bytes_est < (8ULL << 20)) {
        return true;
    }
    const bool is_1t = (max_workers <= 1u);
    // Preserve strict 1T <= 1.0900x / 1.0980x zero-copy RAM gate at S <= 1,408 B (+0 B workspace change at S <= 2,048 B),
    // and keep MT S <= 2,048 B on strip-owned parallel execution without cross-CCD barrier starvation.
    if (block_bytes <= 2048u) {
        return true;
    }
    if (!is_1t && pm.k > 65536u) {
        return true;
    }
    uint32_t G = 2u;
    if (pm.k <= 4096u) {
        G = (num_strips_64 < 16u) ? num_strips_64 : 16u;
    } else if (pm.k <= 16384u) {
        G = (num_strips_64 < 8u) ? num_strips_64 : 8u;
    } else if (pm.k <= 65536u) {
        G = (num_strips_64 < 4u) ? num_strips_64 : 4u;
    } else {
        G = (num_strips_64 < 2u) ? num_strips_64 : 2u;
    }
    bool want_schur_y = (block_bytes >= 4096u) && (d_str_b > (512u << 10)) && (d_str_b < (2u << 20));
    if (is_1t && d_str_b > 0u) {
        const uint64_t max_extra = (msg_bytes_est * 35ULL) / 1000ULL;
        const uint64_t allow_extra_g = max_extra / static_cast<uint64_t>(d_str_b);
        const uint32_t g_lim = (allow_extra_g >= 15ULL) ? 16u : static_cast<uint32_t>(1ULL + allow_extra_g);
        if (g_lim < 2u) return true;
        if (!want_schur_y && block_bytes >= 4096u && g_lim == 3u) {
            want_schur_y = true;
        }
        // Carbon RAM Guardrail: total 1T strip buffers (G + y_strips) MUST NOT exceed g_lim!
        if (want_schur_y) {
            if (g_lim >= 3u) {
                if (G > g_lim - 1u) G = g_lim - 1u;
            } else {
                want_schur_y = false;
                if (G > g_lim) G = g_lim;
            }
        } else {
            if (G > g_lim) G = g_lim;
        }
        if (G < 2u) return true;
    }
    const uint32_t eff_mw = (!is_1t) ? ((max_workers < 64u) ? max_workers : 64u) : 1u;
    if (!is_1t && (G < eff_mw || block_bytes >= 32768u)) {
        return true;
    }
    uint32_t sw = 1u;
    if (!is_1t) {
        if (pm.k <= 65536u) {
            sw = (G < eff_mw) ? G : eff_mw;
        } else {
            sw = 1u;
        }
    }
    const uint32_t y_strips  = want_schur_y ? sw : 0u;
    const size_t slot_map_b  = wh3_align_up_64(static_cast<size_t>(pm.k) * sizeof(uint32_t));
    const size_t zero_step_b = wh3_align_up_64(static_cast<size_t>(pm.n + 64u) * sizeof(uint32_t));
    const size_t extra_cap   = static_cast<size_t>(pm.n - pm.k) + 4096u;
    const size_t extra_piv_b = wh3_align_up_64(extra_cap * sizeof(L3DecoderExtraPiv));
    const size_t stage23_b   = (G == 4u && d_str_b >= (2u << 20)) ? (static_cast<size_t>(eff_mw) * 34816u) : 0u;

    size_t g_slabs_b = 0u, per_sw_b = 0u, sw_total_b = 0u, tot = 0u;
    if (!wh3_checked_mul_sz(static_cast<size_t>(G + y_strips), d_str_b, &g_slabs_b) ||
        !wh3_checked_add_sz(shared_b, ab_buf_b, &per_sw_b) ||
        !wh3_checked_mul_sz(static_cast<size_t>(sw), per_sw_b, &sw_total_b)) {
        return false;
    }
    if (stage23_b > sw_total_b) sw_total_b = stage23_b;
    if (!wh3_checked_add_sz(g_slabs_b, sw_total_b, &tot) ||
        !wh3_checked_add_sz(tot, slot_map_b, &tot) ||
        !wh3_checked_add_sz(tot, zero_step_b, &tot) ||
        !wh3_checked_add_sz(tot, extra_piv_b, &tot)) {
        return false;
    }
    *out = {G, sw, y_strips, tot};
    return true;
}


inline size_t encoder_group_four_extra(const Wh3PcParams& pm, uint32_t block_bytes,
                                       uint32_t num_strips_64, uint32_t nw) noexcept {
    if (pm.k > 1024u && pm.k <= 4096u && block_bytes >= 16384u && (block_bytes & 63u) == 0u &&
        num_strips_64 >= 256u && nw > 1u && (num_strips_64 / nw) >= 4u) {
        const uint32_t m3_blk = ((3u * pm.tag_m) + 7u) / 8u;
        return group_bucket_bytes(4u, m3_blk);
    }
    return 0u;
}

consteval uint64_t gf64_mul_consteval(uint64_t a, uint64_t b) noexcept {
    uint64_t p = 0ULL;
    for (uint32_t i = 0u; i < 64u; ++i) {
        if (((b >> i) & 1ULL) != 0ULL) p ^= a;
        a = (a << 1u) ^ ((a >> 63u) != 0ULL ? kGf64Poly : 0ULL);
    }
    return p;
}

consteval uint64_t pack_8x8_gfni_consteval(uint64_t x) noexcept {
    uint64_t t = (x ^ (x >> 7u)) & UINT64_C(0x00AA00AA00AA00AA);
    x = x ^ t ^ (t << 7u);
    t = (x ^ (x >> 14u)) & UINT64_C(0x0000CCCC0000CCCC);
    x = x ^ t ^ (t << 14u);
    t = (x ^ (x >> 28u)) & UINT64_C(0x00000000F0F0F0F0);
    x = x ^ t ^ (t << 28u);
    return ((x & UINT64_C(0x00000000000000FF)) << 56u) |
           ((x & UINT64_C(0x000000000000FF00)) << 40u) |
           ((x & UINT64_C(0x0000000000FF0000)) << 24u) |
           ((x & UINT64_C(0x00000000FF000000)) <<  8u) |
           ((x & UINT64_C(0x000000FF00000000)) >>  8u) |
           ((x & UINT64_C(0x0000FF0000000000)) >> 24u) |
           ((x & UINT64_C(0x00FF000000000000)) >> 40u) |
           ((x & UINT64_C(0xFF00000000000000)) >> 56u);
}

struct ConstGfniChainMap64 {
    uint64_t m[64];
};

consteval ConstGfniChainMap64 make_const_gfni_chain_map(uint64_t c_inv) noexcept {
    ConstGfniChainMap64 res{};
    uint64_t cur = c_inv;
    for (uint32_t in_b = 0u; in_b < 8u; ++in_b) {
        uint64_t col_bytes[8]{};
        for (uint32_t j = 0u; j < 8u; ++j) {
            col_bytes[j] = cur;
            cur = (cur << 1u) ^ ((cur >> 63u) != 0ULL ? kGf64Poly : 0ULL);
        }
        for (uint32_t out_b = 0u; out_b < 8u; ++out_b) {
            uint64_t packed_col = 0ULL;
            for (uint32_t j = 0u; j < 8u; ++j) {
                packed_col |= ((col_bytes[j] >> (out_b * 8u)) & 0xFFULL) << (j * 8u);
            }
            res.m[out_b * 8u + in_b] = pack_8x8_gfni_consteval(packed_col);
        }
    }
    return res;
}

inline constexpr uint64_t kGf64Inv2 = UINT64_C(0x800000000000000D);
inline constexpr uint64_t kGf64Inv3 = UINT64_C(0xFFFFFFFFFFFFFFF6);
static_assert(gf64_mul_consteval(2ULL, kGf64Inv2) == 1ULL, "kGf64Inv2 must invert x in GF(2^64)/0x1B");
static_assert(gf64_mul_consteval(3ULL, kGf64Inv3) == 1ULL, "kGf64Inv3 must invert (x+1) in GF(2^64)/0x1B");
inline constexpr ConstGfniChainMap64 kGfniMapInv2 = make_const_gfni_chain_map(kGf64Inv2);
inline constexpr ConstGfniChainMap64 kGfniMapInv3 = make_const_gfni_chain_map(kGf64Inv3);

// ============================================================================
// 48-Row Recursive Singular-B' + Cyclic Krylov Companion-Chain Compiler
// ============================================================================

// Fast 3-stage SWAR 8x8 byte transpose: byte `r` of `x_out[c]` = byte `c` of `x_in[r]`.
inline void transpose_8x8_bytes_u64(uint64_t x[8]) noexcept {
    constexpr uint64_t kM1 = UINT64_C(0x00FF00FF00FF00FF);
    constexpr uint64_t kM2 = UINT64_C(0x0000FFFF0000FFFF);
    constexpr uint64_t kM4 = UINT64_C(0x00000000FFFFFFFF);
    for (uint32_t i = 0u; i < 8u; i += 2u) {
        const uint64_t t = ((x[i] >> 8u) ^ x[i + 1u]) & kM1;
        x[i]        ^= (t << 8u);
        x[i + 1u]   ^= t;
    }
    for (uint32_t i = 0u; i < 8u; i += 4u) {
        for (uint32_t k = 0u; k < 2u; ++k) {
            const uint64_t t = ((x[i + k] >> 16u) ^ x[i + k + 2u]) & kM2;
            x[i + k]      ^= (t << 16u);
            x[i + k + 2u] ^= t;
        }
    }
    for (uint32_t k = 0u; k < 4u; ++k) {
        const uint64_t t = ((x[k] >> 32u) ^ x[k + 4u]) & kM4;
        x[k]      ^= (t << 32u);
        x[k + 4u] ^= t;
    }
}

// Branch-free 5-stage 32x32 bit-matrix transpose on `m[0..31]` (packs pairs into 16 uint64_t registers!)
#if defined(__aarch64__) || defined(_M_ARM64)
#define WH3_X86_DEBLOAT_NOINLINE inline
#define wh3_transpose_64x64_local(m) wh3_transpose_64x64(m)
#else
#define WH3_X86_DEBLOAT_NOINLINE WH3_NOINLINE
WH3_NOINLINE void wh3_transpose_64x64_local(uint64_t m[64]) noexcept {
    wh3_transpose_64x64(m);
}
#endif

WH3_X86_DEBLOAT_NOINLINE void wh3_transpose_32x32_u64(uint64_t m[32]) noexcept {
    for (uint32_t i = 0u; i < 32u; i += 2u) {
        const uint64_t a0 = m[i], a1 = m[i + 1u];
        const uint64_t t  = ((a0 >> 1u) ^ a1) & 0x55555555ULL;
        m[i]      = a0 ^ (t << 1u);
        m[i + 1u] = a1 ^ t;
    }
    for (uint32_t i = 0u; i < 32u; i += 4u) {
        const uint64_t t0 = ((m[i]      >> 2u) ^ m[i + 2u]) & 0x33333333ULL;
        const uint64_t t1 = ((m[i + 1u] >> 2u) ^ m[i + 3u]) & 0x33333333ULL;
        m[i]      ^= (t0 << 2u); m[i + 2u] ^= t0;
        m[i + 1u] ^= (t1 << 2u); m[i + 3u] ^= t1;
    }
    for (uint32_t i = 0u; i < 32u; i += 8u) {
        for (uint32_t k = 0u; k < 4u; ++k) {
            const uint64_t t = ((m[i + k] >> 4u) ^ m[i + k + 4u]) & 0x0F0F0F0FULL;
            m[i + k]      ^= (t << 4u);
            m[i + k + 4u] ^= t;
        }
    }
    for (uint32_t i = 0u; i < 32u; i += 16u) {
        for (uint32_t k = 0u; k < 8u; ++k) {
            const uint64_t t = ((m[i + k] >> 8u) ^ m[i + k + 8u]) & 0x00FF00FFULL;
            m[i + k]      ^= (t << 8u);
            m[i + k + 8u] ^= t;
        }
    }
    for (uint32_t k = 0u; k < 16u; ++k) {
        const uint64_t t = ((m[k] >> 16u) ^ m[k + 16u]) & 0x0000FFFFULL;
        m[k]       ^= (t << 16u);
        m[k + 16u] ^= t;
    }
}

WH3_COLD bool compile_pencil_rect_fallback(const uint64_t* A_rows,
                                            const uint64_t* B_rows,
                                            const uint64_t* A_cols,
                                            const uint64_t* B_cols,
                                            uint32_t h_rows,
                                            uint32_t m,
                                            uint32_t num_rec,
                                            bool h_le_32,
                                            uint32_t t_dim,
                                            bool m_le_32,
                                            uint32_t m_tdim,
                                            uint64_t active_rows,
                                            uint64_t active_cols,
                                            uint64_t* inv_L_orig,
                                            uint64_t* T_cols,
                                            Wh3PencilSchedule* out) noexcept {
        uint64_t A_pack_buf[64];
        uint64_t B_pack_buf[64];
        const uint64_t* A_pack = A_rows;
        const uint64_t* B_pack = B_rows;
        if (num_rec == 0u) {
            for (uint32_t ci = 0u; ci < m; ++ci) {
                out->core_col_map[ci] = static_cast<uint8_t>(ci);
            }
        } else {
            uint32_t ci = 0u;
            uint64_t tmp = active_cols;
            while (tmp != 0ULL) {
                const uint32_t c = wh3_ctz64(tmp);
                tmp &= (tmp - 1ULL);
                out->core_col_map[ci] = static_cast<uint8_t>(c);
                A_pack_buf[ci] = A_cols[c];
                B_pack_buf[ci] = B_cols[c];
                ++ci;
            }
            for (; ci < t_dim; ++ci) {
                A_pack_buf[ci] = 0ULL;
                B_pack_buf[ci] = 0ULL;
            }
            if (h_le_32) {
                wh3_transpose_32x32_u64(A_pack_buf);
                wh3_transpose_32x32_u64(B_pack_buf);
            } else {
                wh3_transpose_64x64_local(A_pack_buf);
                wh3_transpose_64x64_local(B_pack_buf);
            }
            A_pack = A_pack_buf;
            B_pack = B_pack_buf;
        }

        uint32_t R_act = 0u;
        if (h_le_32) {
            uint64_t aug[32];
            if (num_rec == 0u) {
                R_act = h_rows;
                for (uint32_t r = 0u; r < h_rows; ++r) {
                    aug[r] = (B_pack[r] & 0xFFFFFFFFULL) | (uint64_t{1u} << (32u + r));
                }
            } else {
                uint64_t tmp = active_rows;
                while (tmp != 0ULL) {
                    const uint32_t r = wh3_ctz64(tmp);
                    tmp &= (tmp - 1ULL);
                    aug[R_act++] = (B_pack[r] & 0xFFFFFFFFULL) | (uint64_t{1u} << (32u + r));
                }
            }
            for (uint32_t col = 0u; col < m; ++col) {
                const uint64_t cbit = uint64_t{1u} << col;
                uint32_t piv = R_act;
                for (uint32_t r = col; r < R_act; ++r) {
                    if ((aug[r] & cbit) != 0ULL) {
                        piv = r;
                        break;
                    }
                }
                if (piv == R_act) return false;
                const uint64_t p_aug = aug[piv];
                aug[piv] = aug[col];
                aug[col] = p_aug;
                for (uint32_t r = 0u; r < R_act; ++r) {
                    if (r != col) {
                        const uint64_t mx = 0ULL - ((aug[r] >> col) & 1ULL);
                        aug[r] ^= (p_aug & mx);
                    }
                }
            }
            for (uint32_t i = 0u; i < m; ++i) {
                inv_L_orig[i] = aug[i] >> 32u;
            }
        } else {
            uint64_t B_copy[Wh3PencilSchedule::kMaxH];
            uint64_t tmp = active_rows;
            while (tmp != 0ULL) {
                const uint32_t r = wh3_ctz64(tmp);
                tmp &= (tmp - 1ULL);
                B_copy[R_act]     = B_pack[r];
                inv_L_orig[R_act] = uint64_t{1u} << r;
                ++R_act;
            }
            for (uint32_t col = 0u; col < m; ++col) {
                const uint64_t cbit = uint64_t{1u} << col;
                uint32_t piv = R_act;
                for (uint32_t r = col; r < R_act; ++r) {
                    if ((B_copy[r] & cbit) != 0ULL) {
                        piv = r;
                        break;
                    }
                }
                if (piv == R_act) return false;
                if (piv != col) {
                    const uint64_t tb = B_copy[col];     B_copy[col]     = B_copy[piv];     B_copy[piv]     = tb;
                    const uint64_t tl = inv_L_orig[col]; inv_L_orig[col] = inv_L_orig[piv]; inv_L_orig[piv] = tl;
                }
                const uint64_t pb = B_copy[col];
                const uint64_t pl = inv_L_orig[col];
                for (uint32_t r = 0u; r < col; ++r) {
                    const uint64_t mx = 0ULL - ((B_copy[r] >> col) & 1ULL);
                    B_copy[r]     ^= (pb & mx);
                    inv_L_orig[r] ^= (pl & mx);
                }
                for (uint32_t r = col + 1u; r < R_act; ++r) {
                    const uint64_t mx = 0ULL - ((B_copy[r] >> col) & 1ULL);
                    B_copy[r]     ^= (pb & mx);
                    inv_L_orig[r] ^= (pl & mx);
                }
            }
        }

        for (uint32_t i = 0u; i < m; ++i) {
            uint64_t tr = 0ULL;
            uint64_t lm = inv_L_orig[i];
            while (lm != 0ULL) {
                const uint32_t r = wh3_ctz64(lm);
                lm &= (lm - 1ULL);
                tr ^= A_pack[r];
            }
            T_cols[i] = tr;
        }
        for (uint32_t i = m; i < m_tdim; ++i) T_cols[i] = 0ULL;
        if (m_le_32) {
            wh3_transpose_32x32_u64(T_cols);
        } else {
            wh3_transpose_64x64_local(T_cols);
        }
        return true;
}

bool compile_pencil_schedule(const uint64_t* A_rows,
                             const uint64_t* B_rows,
                             uint32_t h_rows,
                             uint32_t f_cols,
                             const Wh3KernelTable& kt,
                             Wh3PencilSchedule* out,
                             const uint64_t* opt_A_cols = nullptr,
                             const uint64_t* opt_B_cols = nullptr) noexcept {
    if (out == nullptr || h_rows == 0u || h_rows > Wh3PencilSchedule::kMaxH || f_cols > h_rows) {
        return false;
    }
    // Zero only the 8-byte scalar header (never waste ~2.4 KiB memset on unused schedule tail slots!)
    out->valid        = 0u;
    out->h_rows       = static_cast<uint8_t>(h_rows);
    out->f_cols       = static_cast<uint8_t>(f_cols);
    out->num_rec      = 0u;
    out->core_dim     = 0u;
    out->num_chains   = 0u;
    out->total_shifts = 0u;

    if (f_cols == 0u) {
        out->valid = 1u;
        return true;
    }

    const bool h_le_32 = (h_rows <= 32u);
    const uint32_t t_dim = h_le_32 ? 32u : 64u;
    uint64_t cur_A[64];
    uint64_t cur_B[64];
    uint64_t A_cols[64];
    uint64_t B_cols[64];
    for (uint32_t r = 0u; r < h_rows; ++r) {
        cur_A[r] = A_rows[r];
        cur_B[r] = B_rows[r];
    }
    if (opt_A_cols != nullptr && opt_B_cols != nullptr) {
        for (uint32_t c = 0u; c < f_cols; ++c) {
            A_cols[c] = opt_A_cols[c];
            B_cols[c] = opt_B_cols[c];
        }
        for (uint32_t c = f_cols; c < t_dim; ++c) {
            A_cols[c] = 0ULL;
            B_cols[c] = 0ULL;
        }
    } else {
        for (uint32_t r = 0u; r < h_rows; ++r) {
            A_cols[r] = A_rows[r];
            B_cols[r] = B_rows[r];
        }
        for (uint32_t r = h_rows; r < t_dim; ++r) {
            A_cols[r] = 0ULL;
            B_cols[r] = 0ULL;
        }
        if (h_le_32) {
            wh3_transpose_32x32_u64(A_cols);
            wh3_transpose_32x32_u64(B_cols);
        } else {
            wh3_transpose_64x64_local(A_cols);
            wh3_transpose_64x64_local(B_cols);
        }
    }

    uint64_t active_rows  = (uint64_t{1u} << h_rows) - 1ULL;
    uint64_t active_cols  = (uint64_t{1u} << f_cols) - 1ULL;
    uint32_t num_rec      = 0u;
    uint32_t total_shifts = 0u;

    uint64_t piv_am[Wh3PencilSchedule::kMaxH];
    uint64_t piv_bm[Wh3PencilSchedule::kMaxH];
    uint64_t piv_vm[Wh3PencilSchedule::kMaxH];
    for (;;) {
        if (active_cols == 0ULL) break;
        uint64_t piv_mask = 0ULL;

        bool found_null = false;
        uint64_t null_am = 0ULL;
        uint64_t null_vm = 0ULL;

        uint64_t c_iter = active_cols;
        while (c_iter != 0ULL) {
            const uint32_t c = wh3_ctz64(c_iter);
            c_iter &= (c_iter - 1ULL);

            uint64_t am = A_cols[c] & active_rows;
            uint64_t bm = B_cols[c] & active_rows;
            uint64_t vm = uint64_t{1u} << c;

            while (bm != 0ULL) {
                const uint32_t lb  = wh3_bit_length64(bm) - 1u;
                const uint64_t bit = uint64_t{1u} << lb;
                if ((piv_mask & bit) == 0ULL) {
                    piv_mask |= bit;
                    piv_am[lb] = am;
                    piv_bm[lb] = bm;
                    piv_vm[lb] = vm;
                    break;
                }
                am ^= piv_am[lb];
                bm ^= piv_bm[lb];
                vm ^= piv_vm[lb];
            }
            if (bm == 0ULL) {
                found_null = true;
                null_am = am;
                null_vm = vm;
                break;
            }
        }

        if (!found_null) break;
        if (null_am == 0ULL) return false;

        const uint32_t p_row     = wh3_bit_length64(null_am) - 1u;
        const uint32_t q_col     = wh3_bit_length64(null_vm) - 1u;
        const uint64_t rem_cols  = active_cols ^ (uint64_t{1u} << q_col);
        const uint64_t elim_rows = null_am ^ (uint64_t{1u} << p_row);

        const uint64_t back_A = cur_A[p_row] & rem_cols;
        const uint64_t back_B = cur_B[p_row] & rem_cols;
        if (back_B != 0ULL) ++total_shifts;

        out->rec_piv_row[num_rec] = static_cast<uint8_t>(p_row);
        out->row_map[num_rec]     = elim_rows;
        out->col_map[num_rec]     = null_vm;
        out->upper_A[num_rec]     = back_A;
        out->upper_B[num_rec]     = back_B;
        ++num_rec;

        const uint64_t pa = cur_A[p_row];
        const uint64_t pb = cur_B[p_row];
        uint64_t er = elim_rows;
        while (er != 0ULL) {
            const uint32_t r = wh3_ctz64(er);
            er &= (er - 1ULL);
            cur_A[r] ^= pa;
            cur_B[r] ^= pb;
        }
        uint64_t ca = back_A;
        while (ca != 0ULL) {
            const uint32_t c = wh3_ctz64(ca);
            ca &= (ca - 1ULL);
            A_cols[c] ^= elim_rows;
        }
        uint64_t cb = back_B;
        while (cb != 0ULL) {
            const uint32_t c = wh3_ctz64(cb);
            cb &= (cb - 1ULL);
            B_cols[c] ^= elim_rows;
        }

        active_rows ^= (uint64_t{1u} << p_row);
        active_cols  = rem_cols;
    }

    out->num_rec = static_cast<uint8_t>(num_rec);
    const uint32_t m = f_cols - num_rec;
    out->core_dim = static_cast<uint8_t>(m);

    if (m == 0u) {
        out->num_chains   = 0u;
        out->total_shifts = static_cast<uint16_t>(total_shifts);
        out->valid        = 1u;
        return true;
    }

    const bool m_le_32 = (m <= 32u);
    const uint32_t m_tdim = m_le_32 ? 32u : 64u;
    const bool square_direct_b = (num_rec == 0u && m == h_rows);
    uint64_t inv_L_orig[Wh3PencilSchedule::kMaxH];
    uint64_t T_cols[64];

    if (square_direct_b) {
        // B is m x m invertible and `for (;;)` ALREADY computed B * piv_vm[lb] = piv_bm[lb]!
        // 6-line RREF cleanup turns piv_vm[r] directly into COLUMN r of B^{-1} (0 Gauss-Jordan, 0 T_cols transpose!)
        for (uint32_t ci = 0u; ci < m; ++ci) {
            out->core_col_map[ci] = static_cast<uint8_t>(ci);
        }
        for (uint32_t lb = 1u; lb < m; ++lb) {
            uint64_t low = piv_bm[lb] ^ (uint64_t{1u} << lb);
            while (low != 0ULL) {
                const uint32_t b = wh3_ctz64(low);
                low &= (low - 1ULL);
                piv_vm[lb] ^= piv_vm[b];
            }
        }
        for (uint32_t c = 0u; c < m; ++c) {
            uint64_t tc = 0ULL;
            uint64_t am = A_cols[c];
            while (am != 0ULL) {
                const uint32_t r = wh3_ctz64(am);
                am &= (am - 1ULL);
                tc ^= piv_vm[r];
            }
            T_cols[c] = tc;
        }
    } else [[unlikely]] {
        if (!compile_pencil_rect_fallback(
                A_rows, B_rows, A_cols, B_cols,
                h_rows, m, num_rec, h_le_32, t_dim, m_le_32, m_tdim,
                active_rows, active_cols, inv_L_orig, T_cols, out)) {
            return false;
        }
    }

    auto mat_vec_f2 = [&](uint64_t v) noexcept -> uint64_t {
        uint64_t res = 0ULL;
        while (v != 0ULL) {
            const uint32_t c = wh3_ctz64(v);
            v &= (v - 1ULL);
            res ^= T_cols[c];
        }
        return res;
    };

    uint64_t basis[64];
    uint64_t ech_rv[Wh3PencilSchedule::kMaxH];
    uint64_t ech_cm[Wh3PencilSchedule::kMaxH];
    uint64_t ech_mask = 0ULL;

    auto sift = [&](uint64_t v, uint64_t* out_cm) noexcept -> uint64_t {
        uint64_t cm  = 0ULL;
        uint64_t rem = v;
        while (rem != 0ULL) {
            const uint32_t lb = wh3_bit_length64(rem) - 1u;
            if (((ech_mask >> lb) & 1ULL) == 0ULL) break;
            rem ^= ech_rv[lb];
            cm  ^= ech_cm[lb];
        }
        *out_cm = cm;
        return rem;
    };

    uint64_t theta1 = 2ULL;
    if (!m_le_32 && m >= 1u) {
        alignas(64) uint8_t lane64[64]{};
        wh3_store_le64(lane64, 1ULL);
        kt.gf64_xt_64(lane64, lane64);
        theta1 = wh3_load_le64(lane64);
        if (theta1 != 2ULL) return false;
    }

    uint64_t chain_p_vals[Wh3PencilSchedule::kMaxH];
    uint32_t basis_len  = 0u;
    uint32_t num_chains = 0u;
    uint32_t seed_bit   = 0u;
    while (basis_len < m) {
        while (seed_bit < m) {
            uint64_t dummy = 0ULL;
            if (sift(uint64_t{1u} << seed_bit, &dummy) != 0ULL) break;
            ++seed_bit;
        }
        const uint32_t start = basis_len;
        uint64_t cur = uint64_t{1u} << seed_bit;
        for (;;) {
            uint64_t cm = 0ULL;
            const uint64_t rem = sift(cur, &cm);
            if (rem == 0ULL) {
                const uint32_t len   = basis_len - start;
                const uint64_t lead  = (len == 1u) ? theta1 : (uint64_t{1u} << len);
                const uint64_t p_val = lead | ((cm >> start) & ((uint64_t{1u} << len) - 1ULL));
                if (p_val == 0ULL) return false;
                out->chains[num_chains].desc =
                    (cm & kMask48) |
                    (static_cast<uint64_t>(start) << 48u) |
                    (static_cast<uint64_t>(len) << 54u);
                chain_p_vals[num_chains] = p_val;
                ++num_chains;
                total_shifts += 2u * (len - 1u);
                break;
            }
            const uint32_t idx = basis_len++;
            basis[idx]  = cur;
            const uint32_t lb = wh3_bit_length64(rem) - 1u;
            ech_mask   |= (uint64_t{1u} << lb);
            ech_rv[lb]  = rem;
            ech_cm[lb]  = cm ^ (uint64_t{1u} << idx);
            cur = mat_vec_f2(cur);
        }
    }

    // OPT-15b + PGO-OPT-3: Pure-register EGCD + Montgomery batch inversion across ALL m <= 48
    // (eliminates 9..18 narrow-store-to-ZMM-load forwarding stalls at h = 48 as well as h <= 32!)
    (void)kt;
    {
        uint32_t gen_idx[Wh3PencilSchedule::kMaxH];
        uint32_t gen_cnt = 0u;
        for (uint32_t ci = 0u; ci < num_chains; ++ci) {
            const uint64_t pv = chain_p_vals[ci];
            if (pv == 2ULL) {
                out->chains[ci].p_theta_inv = kGf64Inv2;
            } else if (pv == 3ULL) {
                out->chains[ci].p_theta_inv = kGf64Inv3;
            } else if (pv == 1ULL) {
                out->chains[ci].p_theta_inv = 1ULL;
            } else {
                gen_idx[gen_cnt++] = ci;
            }
        }
        if (gen_cnt == 1u) {
            const uint32_t ci0 = gen_idx[0];
            out->chains[ci0].p_theta_inv = gf64_inv_egcd_scalar(chain_p_vals[ci0]);
        } else if (gen_cnt > 1u) {
            uint64_t pref[Wh3PencilSchedule::kMaxH];
            pref[0] = chain_p_vals[gen_idx[0]];
            for (uint32_t gi = 1u; gi < gen_cnt; ++gi) {
                pref[gi] = gf64_mul_reg(pref[gi - 1u], chain_p_vals[gen_idx[gi]]);
            }
            uint64_t inv_acc = gf64_inv_egcd_scalar(pref[gen_cnt - 1u]);
            for (uint32_t gi = gen_cnt - 1u; gi > 0u; --gi) {
                const uint32_t ci = gen_idx[gi];
                out->chains[ci].p_theta_inv = gf64_mul_reg(inv_acc, pref[gi - 1u]);
                inv_acc = gf64_mul_reg(inv_acc, chain_p_vals[ci]);
            }
            out->chains[gen_idx[0]].p_theta_inv = inv_acc;
        }
    }

    // Reduce sifted lower-triangular echelon (W * ech_cm[lb] = ech_rv[lb]) directly to I_m:
    // ech_cm[i] becomes column i of W^{-1} in ~m^2/4 bit-ops (0 Gauss-Jordan loops or pivot scans!)
    for (uint32_t lb = 1u; lb < m; ++lb) {
        uint64_t low = ech_rv[lb] ^ (uint64_t{1u} << lb);
        while (low != 0ULL) {
            const uint32_t b = wh3_ctz64(low);
            low &= (low - 1ULL);
            ech_cm[lb] ^= ech_cm[b];
        }
    }

    for (uint32_t i = m; i < m_tdim; ++i) basis[i] = 0ULL;
    if (m_le_32) {
        wh3_transpose_32x32_u64(basis);
    } else {
        wh3_transpose_64x64_local(basis);
    }

    if (square_direct_b) {
        uint64_t M_cols[64];
        for (uint32_t r = 0u; r < m; ++r) {
            uint64_t mc = 0ULL;
            uint64_t bm = piv_vm[r];
            while (bm != 0ULL) {
                const uint32_t i = wh3_ctz64(bm);
                bm &= (bm - 1ULL);
                mc ^= ech_cm[i];
            }
            M_cols[r] = mc;
        }
        for (uint32_t r = m; r < m_tdim; ++r) M_cols[r] = 0ULL;
        if (m_le_32) {
            wh3_transpose_32x32_u64(M_cols);
        } else {
            wh3_transpose_64x64_local(M_cols);
        }
        for (uint32_t j = 0u; j < m; ++j) {
            out->row_map[j] = M_cols[j];
            out->col_map[j] = basis[j];
        }
    } else {
        for (uint32_t j = 0u; j < m; ++j) {
            out->row_map[num_rec + j] = 0ULL;
            out->col_map[num_rec + j] = basis[j];
        }
        for (uint32_t i = 0u; i < m; ++i) {
            const uint64_t li    = inv_L_orig[i];
            uint64_t       col_i = ech_cm[i];
            while (col_i != 0ULL) {
                const uint32_t j = wh3_ctz64(col_i);
                col_i &= (col_i - 1ULL);
                out->row_map[num_rec + j] ^= li;
            }
        }
    }

    out->num_chains   = static_cast<uint8_t>(num_chains);
    out->total_shifts = static_cast<uint16_t>(total_shifts);
    out->valid        = 1u;
    return true;
}

void pack_pencil_gfni_panels(const Wh3PencilSchedule& sched,
                             const uint64_t* orig_A,
                             const uint64_t* orig_B,
                             uint32_t isa_id,
                             Wh3PencilGfniPanels* out) noexcept {
    if (out == nullptr) return;
    if (sched.valid == 0u || sched.f_cols == 0u || sched.h_rows > Wh3PencilSchedule::kMaxH) {
        out->valid = 0u;
        return;
    }
    const bool sq_bij_fast =
        (static_cast<uint32_t>(sched.core_dim) + sched.num_rec == sched.h_rows) &&
        (sched.f_cols == sched.h_rows);
    if (!sq_bij_fast) {
        std::memset(out, 0, offsetof(Wh3PencilGfniPanels, chain_mul_gfni));
    } else {
        out->valid          = 0u;
        out->num_chain_maps = 0u;
        out->pad[0]         = 0u;
        out->pad[1]         = 0u;
        out->pad[2]         = 0u;
    }
    const uint32_t h     = sched.h_rows;
    const uint32_t f     = sched.f_cols;
    const uint32_t m     = sched.core_dim;
    const uint32_t nrec  = sched.num_rec;
    const uint32_t h_blk = (h + 7u) / 8u;
    const uint32_t f_blk = (f + 7u) / 8u;
    const uint32_t m_blk = (m + 7u) / 8u;

    out->h_blk = static_cast<uint8_t>(h_blk);
    out->f_blk = static_cast<uint8_t>(f_blk);
    out->m_blk = static_cast<uint8_t>(m_blk);

    for (uint32_t bi = 0u; bi < m_blk; ++bi) {
        for (uint32_t bj = 0u; bj < h_blk; ++bj) {
            out->L_core_gfni[bi * h_blk + bj] =
                pack_8x8_gfni_block_aligned(sched.row_map + nrec, 1u, m, h, bi, bj, 0u);
        }
    }

    uint64_t W_rows[Wh3PencilSchedule::kMaxH]{};
    for (uint32_t j = 0u; j < m; ++j) {
        W_rows[sched.core_col_map[j]] = sched.col_map[nrec + j];
    }
    for (uint32_t bi = 0u; bi < f_blk; ++bi) {
        for (uint32_t bj = 0u; bj < m_blk; ++bj) {
            out->W_core_gfni[bi * m_blk + bj] =
                pack_8x8_gfni_block_aligned(W_rows, 1u, f, m, bi, bj, 0u);
        }
    }

    if (!(m + nrec == h && f == h)) {
        for (uint32_t bi = 0u; bi < h_blk; ++bi) {
            for (uint32_t bj = 0u; bj < f_blk; ++bj) {
                out->orig_A_gfni[bi * f_blk + bj] =
                    pack_8x8_gfni_block_aligned(orig_A, 1u, h, f, bi, bj, 0u);
                out->orig_B_gfni[bi * f_blk + bj] =
                    pack_8x8_gfni_block_aligned(orig_B, 1u, h, f, bi, bj, 0u);
            }
        }
    }

    // OPT-01: Precompute 64x64 GF(2)-linear GFNI maps for secondary Krylov chains ci = 1..num_chain_maps
    // ONLY when running on GFNI ISAs (AVX2_GFNI = 4, AVX512_GFNI = 6).
    const bool want_gfni_maps = (isa_id == 4u || isa_id == 6u);
    const uint32_t extra_chains = (want_gfni_maps && sched.num_chains > 1u)
        ? (static_cast<uint32_t>(sched.num_chains) - 1u)
        : 0u;
    const uint32_t n_maps = (extra_chains <= Wh3PencilGfniPanels::kMaxChainMaps)
        ? extra_chains
        : Wh3PencilGfniPanels::kMaxChainMaps;
    out->num_chain_maps = static_cast<uint8_t>(n_maps);
    for (uint32_t mi = 0u; mi < n_maps; ++mi) {
        uint64_t cur = sched.chains[mi + 1u].p_theta_inv;
        if (cur == kGf64Inv2) {
            std::memcpy(out->chain_mul_gfni[mi], kGfniMapInv2.m, sizeof(kGfniMapInv2.m));
            continue;
        }
        if (cur == kGf64Inv3) {
            std::memcpy(out->chain_mul_gfni[mi], kGfniMapInv3.m, sizeof(kGfniMapInv3.m));
            continue;
        }
        for (uint32_t in_b = 0u; in_b < 8u; ++in_b) {
            uint64_t col_bytes[8];
            for (uint32_t j = 0u; j < 8u; ++j) {
                col_bytes[j] = cur;
                cur = gf64_xt_scalar(cur);
            }
            transpose_8x8_bytes_u64(col_bytes);
            for (uint32_t out_b = 0u; out_b < 8u; ++out_b) {
                out->chain_mul_gfni[mi][out_b * 8u + in_b] = pack_8x8_gfni_from_col_bytes(col_bytes[out_b]);
            }
        }
    }
    out->valid = 1u;
}

// ============================================================================
// Templated Flat-CSR + DSU Inactivation Peeler (4 B/row rs_hot, 0 rs_touch!)
// ============================================================================

template <typename ColIdx>
struct PeelTraits;

template <>
struct PeelTraits<uint16_t> {
    using SignedIdx = int32_t; // n <= 65,488 > INT16_MAX (32,767) in Pc16 (K > 29,700)
    static constexpr uint32_t kDegShift = 16u;
    static constexpr uint32_t kXorMask  = 0xFFFFu;
    static constexpr uint32_t kOneDeg   = 0x10000u;
    static constexpr uint32_t kDeadDeg  = 0xFFFEu;
    static constexpr uint32_t kDeadHot  = 0xFFFF0000u;
};

template <>
struct PeelTraits<uint32_t> {
    using SignedIdx = int32_t;
    // n <= 290,000 < 2^19 < 2^20; max row degree <= 1024 < 2^12 -> fits in 32-bit rs_hot!
    static constexpr uint32_t kDegShift = 20u;
    static constexpr uint32_t kXorMask  = 0xFFFFFu;
    static constexpr uint32_t kOneDeg   = uint32_t{1u} << 20u;
    static constexpr uint32_t kDeadDeg  = 0xFFEu;
    static constexpr uint32_t kDeadHot  = 0xFFF00000u;
};

template <typename ColIdx>
struct PeelInputT {
    const Wh3PcParams* pm;
    const ColIdx*      rx_supp;
    uint32_t           pkt_count;
    const uint32_t*    pre_offsets;
    const ColIdx*      pre_cols;
};

template <typename ColIdx>
inline void get_peel_row_cols(const PeelInputT<ColIdx>& in,
                              uint32_t row,
                              const ColIdx** out_ptr,
                              uint32_t* out_len) noexcept {
    if (row < in.pkt_count) {
        const uint32_t stride = in.pm->rule.max_supp_deg;
        const ColIdx* p = in.rx_supp + static_cast<size_t>(row) * stride;
        *out_ptr = p;
        if (stride == 5u) {
            *out_len = 5u;
        } else {
            *out_len = (p[5] == col_sentinel<ColIdx>()) ? 5u : 6u;
        }
    } else {
        const uint32_t pr  = row - in.pkt_count;
        const uint32_t beg = in.pre_offsets[pr];
        const uint32_t end = in.pre_offsets[pr + 1u];
        *out_ptr = in.pre_cols + beg;
        *out_len = end - beg;
    }
}

inline bool has_exact_deg6_rule(const Wh3PcParams& pm) noexcept {
    return (pm.rule.max_supp_deg == 6u) &&
           (static_cast<uint32_t>(pm.rule.d0_a) + pm.rule.d0_p == 6u) &&
           (static_cast<uint32_t>(pm.rule.d1_a) + pm.rule.d1_p == 6u) &&
           (pm.rule.d2_a == 6u);
}

template <typename ColIdx>
struct PeelCtxT {
    using SignedIdx = typename PeelTraits<ColIdx>::SignedIdx;

    const PeelInputT<ColIdx>* in;
    const uint32_t*           col_head;
    const ColIdx*             col_rows;
    uint32_t*                 rs_hot;
    ColIdx*                   deg1_stack;
    SignedIdx*                dsu_parent;
    uint8_t*                  col_active;
    SignedIdx*                dsu_next;
    ColIdx*                   dsu_val;
    SignedIdx*                bucket_head;
    const ColIdx*             rx_supp;
    uint32_t                  pkt_cnt;
    uint32_t                  M_rows;
    uint32_t                  deg1_pkt_head;
    uint32_t                  deg1_pkt_tail;
    uint32_t                  deg1_pre_top;
    uint32_t                  dsu_pool_top;
    uint32_t                  peak;
    bool                      fixed_deg5;
    bool                      fixed_deg6;
};

template <typename ColIdx>
inline void peel_kill_col(PeelCtxT<ColIdx>* ctx, uint32_t v) noexcept {
    using Tr        = PeelTraits<ColIdx>;
    using SignedIdx = typename Tr::SignedIdx;

    uint8_t* const       col_active = ctx->col_active;
    const ColIdx* const  col_rows   = ctx->col_rows;
    uint32_t* const      rs_hot     = ctx->rs_hot;
    ColIdx* const        deg1_stack = ctx->deg1_stack;
    SignedIdx* const     dsu_p      = ctx->dsu_parent;
    const ColIdx* const  rx_supp    = ctx->rx_supp;
    const uint32_t       pkt_cnt    = ctx->pkt_cnt;
    const uint32_t       M_rows     = ctx->M_rows;
    const bool           fixed_deg5 = ctx->fixed_deg5;
    const bool           fixed_deg6 = ctx->fixed_deg6;

    uint32_t deg1_pkt_tail = ctx->deg1_pkt_tail;
    uint32_t deg1_pre_top  = ctx->deg1_pre_top;
    col_active[v] = 0u;

    const uint32_t beg = ctx->col_head[v];
    const uint32_t end = ctx->col_head[v + 1u];
    for (uint32_t idx = beg; idx < end; ++idx) {
        const ColIdx r     = col_rows[idx];
        const uint32_t st0 = rs_hot[r];
        const uint32_t d   = st0 >> Tr::kDegShift;
        if (d == 0u || d >= Tr::kDeadDeg) continue;
        const uint32_t nd  = d - 1u;
        const uint32_t st1 = (st0 - Tr::kOneDeg) ^ v;
        rs_hot[r] = st1;

        if (nd == 1u) {
            if (static_cast<uint32_t>(r) < pkt_cnt) {
                deg1_stack[deg1_pkt_tail++] = r;
            } else {
                deg1_stack[M_rows - 1u - deg1_pre_top++] = r;
            }
        } else if (nd == 2u) {
            uint32_t a = 0u;
            if (fixed_deg5 && static_cast<uint32_t>(r) < pkt_cnt) {
                const ColIdx* p = rx_supp + static_cast<size_t>(r) * 5u;
                a = static_cast<uint32_t>(p[3]);
                a = (col_active[p[2]] != 0u) ? static_cast<uint32_t>(p[2]) : a;
                a = (col_active[p[1]] != 0u) ? static_cast<uint32_t>(p[1]) : a;
                a = (col_active[p[0]] != 0u) ? static_cast<uint32_t>(p[0]) : a;
            } else if (fixed_deg6 && static_cast<uint32_t>(r) < pkt_cnt) {
                const ColIdx* p = rx_supp + static_cast<size_t>(r) * 6u;
                a = static_cast<uint32_t>(p[4]);
                a = (col_active[p[3]] != 0u) ? static_cast<uint32_t>(p[3]) : a;
                a = (col_active[p[2]] != 0u) ? static_cast<uint32_t>(p[2]) : a;
                a = (col_active[p[1]] != 0u) ? static_cast<uint32_t>(p[1]) : a;
                a = (col_active[p[0]] != 0u) ? static_cast<uint32_t>(p[0]) : a;
            } else {
                const ColIdx* rcols = nullptr;
                uint32_t rlen = 0u;
                get_peel_row_cols(*ctx->in, static_cast<uint32_t>(r), &rcols, &rlen);
                for (uint32_t t = 0u; t < rlen; ++t) {
                    if (col_active[rcols[t]] != 0u) {
                        a = static_cast<uint32_t>(rcols[t]);
                        break;
                    }
                }
            }
            const uint32_t b = (st1 & Tr::kXorMask) ^ a;
            uint32_t ra = a;
            while (dsu_p[ra] >= 0) {
                const SignedIdx pr = dsu_p[ra];
                if (dsu_p[pr] >= 0) dsu_p[ra] = dsu_p[pr];
                ra = static_cast<uint32_t>(dsu_p[ra]);
            }
            uint32_t rb = b;
            while (dsu_p[rb] >= 0) {
                const SignedIdx pr = dsu_p[rb];
                if (dsu_p[pr] >= 0) dsu_p[rb] = dsu_p[pr];
                rb = static_cast<uint32_t>(dsu_p[rb]);
            }
            if (ra != rb) {
                if (dsu_p[ra] > dsu_p[rb]) {
                    const uint32_t tmp = ra; ra = rb; rb = tmp;
                }
                dsu_p[ra] = static_cast<SignedIdx>(dsu_p[ra] + dsu_p[rb]);
                dsu_p[rb] = static_cast<SignedIdx>(ra);
                const uint32_t comp_sz = static_cast<uint32_t>(-static_cast<int32_t>(dsu_p[ra]));
                const uint32_t raw_bh  = (comp_sz < 48u) ? comp_sz : (42u + wh3_bit_length64(comp_sz));
                const uint32_t bh      = (raw_bh < 64u) ? raw_bh : 63u;
                const uint32_t node    = ctx->dsu_pool_top++;
                ctx->dsu_val[node]     = static_cast<ColIdx>(ra);
                ctx->dsu_next[node]    = ctx->bucket_head[bh];
                ctx->bucket_head[bh]   = static_cast<SignedIdx>(node);
                if (bh > ctx->peak) ctx->peak = bh;
            }
        }
    }
    ctx->deg1_pkt_tail = deg1_pkt_tail;
    ctx->deg1_pre_top  = deg1_pre_top;
}

template <typename ColIdx>
bool run_inactivation_peel(const PeelInputT<ColIdx>& in,
                           ColIdx* C_out,
                           ColIdx* O_out,
                           uint32_t* out_u,
                           Wh3BumpArena* arena) noexcept {
    using Tr        = PeelTraits<ColIdx>;
    using SignedIdx = typename Tr::SignedIdx;

    const Wh3PcParams& pm = *in.pm;
    const uint32_t n       = pm.n;
    const uint32_t M       = in.pkt_count + pm.s;
    const uint32_t pre_nnz = in.pre_offsets[pm.s];
    const uint32_t stride  = pm.rule.max_supp_deg;

    const bool fixed_deg5 = (stride == 5u);
    const bool fixed_deg6 = !fixed_deg5 && has_exact_deg6_rule(pm);

    size_t total_edges = pre_nnz;
    total_edges += static_cast<size_t>(in.pkt_count) * (fixed_deg5 ? 5u : 6u);
    const size_t eff_edges = (total_edges > 0u) ? total_edges : 1u;

    // Single contiguous 16B-subaligned arena allocation for peeler arrays (0-touch tail `live_rows`, 0 `col_cur` in CSR!)
    auto align16 = [](size_t x) noexcept -> size_t { return (x + 15u) & ~size_t{15u}; };
    // BUG-17 + Ruling 1: Count initial column degrees directly in `col_head[0..n)` (uint32_t, 0 overflow!)
    // and recover initial degree as `col_head[v + 1] - col_head[v]` after prefix-sum + CSR scatter (-1.16 MB at 262K!).
    const size_t b_col_head = align16((static_cast<size_t>(n) + 1u) * sizeof(uint32_t));
    const size_t b_rs_hot   = align16(static_cast<size_t>(M) * sizeof(uint32_t));
    const size_t b_dsu_p    = align16(static_cast<size_t>(n) * sizeof(SignedIdx));
    const size_t b_dsu_next = align16(static_cast<size_t>(n) * sizeof(SignedIdx));
    const size_t b_deg1     = align16(static_cast<size_t>(M) * sizeof(ColIdx));
    const size_t b_dsu_val  = align16(static_cast<size_t>(n) * sizeof(ColIdx));
    const size_t b_col_rows = align16(eff_edges * sizeof(ColIdx));
    const size_t b_active   = align16(static_cast<size_t>(n) * sizeof(uint8_t));
    const size_t b_live     = align16(static_cast<size_t>(M > n ? M : n) * sizeof(ColIdx));
    const size_t tot_peel_b = b_col_head + b_rs_hot + b_dsu_p + b_dsu_next +
                              b_deg1 + b_dsu_val + b_col_rows + b_active + b_live;

    const size_t mark = arena->mark();
    uint8_t* pbuf = static_cast<uint8_t*>(arena->alloc_bytes(tot_peel_b));
    if (pbuf == nullptr) {
        arena->rewind(mark);
        return false;
    }
    size_t poff = 0u;
    uint32_t*  col_head     = start_trivial_array<uint32_t>(pbuf + poff, static_cast<size_t>(n) + 1u); poff += b_col_head;
    uint32_t*  rs_hot       = start_trivial_array<uint32_t>(pbuf + poff, M);                           poff += b_rs_hot;
    SignedIdx* dsu_parent   = start_trivial_array<SignedIdx>(pbuf + poff, n);                          poff += b_dsu_p;
    SignedIdx* dsu_next     = start_trivial_array<SignedIdx>(pbuf + poff, n);                          poff += b_dsu_next;
    ColIdx*    deg1_stack   = start_trivial_array<ColIdx>(pbuf + poff, M);                             poff += b_deg1;
    ColIdx*    dsu_val      = start_trivial_array<ColIdx>(pbuf + poff, n);                             poff += b_dsu_val;
    ColIdx*    col_rows     = start_trivial_array<ColIdx>(pbuf + poff, eff_edges);                     poff += b_col_rows;
    uint8_t*   col_active   = start_trivial_array<uint8_t>(pbuf + poff, n);                            poff += b_active;
    ColIdx*    live_rows    = start_trivial_array<ColIdx>(pbuf + poff, M > n ? M : n);

    std::memset(col_head, 0, (static_cast<size_t>(n) + 1u) * sizeof(uint32_t));

    uint32_t deg1_pkt_tail = 0u;
    uint32_t deg1_pre_top  = 0u;

    if (fixed_deg5) {
        const ColIdx* rx = in.rx_supp;
        for (uint32_t r = 0u; r < in.pkt_count; ++r) {
#if defined(__GNUC__) || defined(__clang__)
            if (n >= 8192u && ((r & 3u) == 0u) && r + 8u < in.pkt_count) {
                __builtin_prefetch(rx + static_cast<size_t>(r + 8u) * 5u, 0, 1);
            }
#endif
            const ColIdx* p = rx + static_cast<size_t>(r) * 5u;
            const ColIdx c0 = p[0], c1 = p[1], c2 = p[2], c3 = p[3], c4 = p[4];
            ++col_head[c0];
            ++col_head[c1];
            ++col_head[c2];
            ++col_head[c3];
            ++col_head[c4];
            const uint32_t xr = static_cast<uint32_t>(c0 ^ c1 ^ c2 ^ c3 ^ c4);
            rs_hot[r] = (uint32_t{5u} << Tr::kDegShift) | xr;
        }
        for (uint32_t r = in.pkt_count; r < M; ++r) {
            const uint32_t pr  = r - in.pkt_count;
            const uint32_t beg = in.pre_offsets[pr];
            const uint32_t end = in.pre_offsets[pr + 1u];
            const uint32_t len = end - beg;
            if (len >= Tr::kDeadDeg) {
                arena->rewind(mark);
                return false;
            }
            uint32_t xr = 0u;
            for (uint32_t idx = beg; idx < end; ++idx) {
                const ColIdx v = in.pre_cols[idx];
                ++col_head[v];
                xr ^= static_cast<uint32_t>(v);
            }
            rs_hot[r] = (len << Tr::kDegShift) | xr;
            if (len == 1u) {
                deg1_stack[M - 1u - deg1_pre_top++] = static_cast<ColIdx>(r);
            }
        }
    } else {
        const ColIdx* rx = in.rx_supp;
        for (uint32_t r = 0u; r < in.pkt_count; ++r) {
            const ColIdx* p = rx + static_cast<size_t>(r) * 6u;
            const ColIdx c0 = p[0], c1 = p[1], c2 = p[2], c3 = p[3], c4 = p[4], c5 = p[5];
            ++col_head[c0];
            ++col_head[c1];
            ++col_head[c2];
            ++col_head[c3];
            ++col_head[c4];
            ++col_head[c5];
            const uint32_t xr = static_cast<uint32_t>(c0 ^ c1 ^ c2 ^ c3 ^ c4 ^ c5);
            rs_hot[r] = (uint32_t{6u} << Tr::kDegShift) | xr;
        }
        for (uint32_t r = in.pkt_count; r < M; ++r) {
            const uint32_t pr  = r - in.pkt_count;
            const uint32_t beg = in.pre_offsets[pr];
            const uint32_t end = in.pre_offsets[pr + 1u];
            const uint32_t len = end - beg;
            if (len >= Tr::kDeadDeg) {
                arena->rewind(mark);
                return false;
            }
            uint32_t xr = 0u;
            for (uint32_t idx = beg; idx < end; ++idx) {
                const ColIdx v = in.pre_cols[idx];
                ++col_head[v];
                xr ^= static_cast<uint32_t>(v);
            }
            rs_hot[r] = (len << Tr::kDegShift) | xr;
            if (len == 1u) {
                deg1_stack[M - 1u - deg1_pre_top++] = static_cast<ColIdx>(r);
            }
        }
    }

    uint32_t offset = 0u;
    for (uint32_t v = 0u; v < n; ++v) {
        const uint32_t deg_v = col_head[v];
        col_head[v]   = offset;
        offset       += deg_v;
        dsu_parent[v] = -1;
        col_active[v] = 1u;
    }
    col_head[n] = offset;

    if (fixed_deg5) {
        const ColIdx* rx = in.rx_supp;
        for (uint32_t r = 0u; r < in.pkt_count; ++r) {
            const ColIdx* p = rx + static_cast<size_t>(r) * 5u;
            const ColIdx rr = static_cast<ColIdx>(r);
            col_rows[col_head[p[0]]++] = rr;
            col_rows[col_head[p[1]]++] = rr;
            col_rows[col_head[p[2]]++] = rr;
            col_rows[col_head[p[3]]++] = rr;
            col_rows[col_head[p[4]]++] = rr;
        }
        for (uint32_t r = in.pkt_count; r < M; ++r) {
            const uint32_t pr  = r - in.pkt_count;
            const uint32_t beg = in.pre_offsets[pr];
            const uint32_t end = in.pre_offsets[pr + 1u];
            const ColIdx rr    = static_cast<ColIdx>(r);
            for (uint32_t idx = beg; idx < end; ++idx) {
                col_rows[col_head[in.pre_cols[idx]]++] = rr;
            }
        }
    } else {
        const ColIdx* rx = in.rx_supp;
        for (uint32_t r = 0u; r < in.pkt_count; ++r) {
            const ColIdx* p = rx + static_cast<size_t>(r) * 6u;
            const ColIdx rr = static_cast<ColIdx>(r);
            col_rows[col_head[p[0]]++] = rr;
            col_rows[col_head[p[1]]++] = rr;
            col_rows[col_head[p[2]]++] = rr;
            col_rows[col_head[p[3]]++] = rr;
            col_rows[col_head[p[4]]++] = rr;
            col_rows[col_head[p[5]]++] = rr;
        }
        for (uint32_t r = in.pkt_count; r < M; ++r) {
            const uint32_t pr  = r - in.pkt_count;
            const uint32_t beg = in.pre_offsets[pr];
            const uint32_t end = in.pre_offsets[pr + 1u];
            const ColIdx rr    = static_cast<ColIdx>(r);
            for (uint32_t idx = beg; idx < end; ++idx) {
                col_rows[col_head[in.pre_cols[idx]]++] = rr;
            }
        }
    }
    if (n > 0u) {
        std::memmove(col_head + 1u, col_head, static_cast<size_t>(n) * sizeof(uint32_t));
    }
    col_head[0] = 0u;

    SignedIdx bucket_head[64];
    for (uint32_t bh = 0u; bh < 64u; ++bh) bucket_head[bh] = -1;

    PeelCtxT<ColIdx> ctx{
        &in, col_head, col_rows, rs_hot, deg1_stack,
        dsu_parent, col_active, dsu_next, dsu_val, bucket_head,
        in.rx_supp, in.pkt_count, M, 0u, deg1_pkt_tail, deg1_pre_top, 0u, 0u, fixed_deg5, fixed_deg6
    };

    uint32_t piv_cnt    = 0u;
    uint32_t inact_cnt  = 0u;
    bool     live_ready = false;
    uint32_t live_cnt   = 0u;

    for (uint32_t v = n - pm.p; v < n; ++v) {
        peel_kill_col(&ctx, v);
        C_out[n - 1u - inact_cnt] = static_cast<ColIdx>(v);
        ++inact_cnt;
    }

    for (;;) {
        ColIdx deg1_row = col_sentinel<ColIdx>();
        while (ctx.deg1_pkt_head < ctx.deg1_pkt_tail) {
            const ColIdx r = deg1_stack[ctx.deg1_pkt_head++];
            if ((rs_hot[r] >> Tr::kDegShift) == 1u) {
                deg1_row = r;
                break;
            }
        }
        if (deg1_row == col_sentinel<ColIdx>()) {
            while (ctx.deg1_pre_top > 0u) {
                const ColIdx r = deg1_stack[M - 1u - (--ctx.deg1_pre_top)];
                if ((rs_hot[r] >> Tr::kDegShift) == 1u) {
                    deg1_row = r;
                    break;
                }
            }
        }
        if (deg1_row != col_sentinel<ColIdx>()) {
            const ColIdx piv_col = static_cast<ColIdx>(rs_hot[deg1_row] & Tr::kXorMask);
            rs_hot[deg1_row] = Tr::kDeadHot;
            peel_kill_col(&ctx, static_cast<uint32_t>(piv_col));
            C_out[piv_cnt] = piv_col;
            O_out[piv_cnt] = deg1_row;
            ++piv_cnt;
            continue;
        }

        bool did_dsu = false;
        while (ctx.peak > 0u) {
            const SignedIdx node = bucket_head[ctx.peak];
            if (node < 0) {
                --ctx.peak;
                continue;
            }
            bucket_head[ctx.peak] = dsu_next[node];
            const ColIdx v = dsu_val[node];
            if (col_active[v] == 0u || dsu_parent[v] >= 0) continue;
            C_out[n - 1u - inact_cnt] = v;
            ++inact_cnt;
            peel_kill_col(&ctx, static_cast<uint32_t>(v));
            did_dsu = true;
            break;
        }
        if (did_dsu) continue;

        uint32_t best_row = M;
        uint32_t best_deg = Tr::kDeadDeg;
        // Stable compaction keeps the first minimum-degree row, including
        // surplus equations when M > n. Degrees only decrease.
        const uint32_t scan = live_ready ? live_cnt : M;
        uint32_t w = 0u;
        for (uint32_t i = 0; i < scan; ++i) {
            const uint32_t r = live_ready ? static_cast<uint32_t>(live_rows[i]) : i;
            const uint32_t d = rs_hot[r] >> Tr::kDegShift;
            if (d < 2u || d >= Tr::kDeadDeg) continue;
            live_rows[w++] = static_cast<ColIdx>(r);
            if (d < best_deg) {
                best_deg = d;
                best_row = r;
            }
        }
        live_ready = true;
        live_cnt = w;
        if (best_row == M) break;

        const ColIdx* rcols = nullptr;
        uint32_t rlen = 0u;
        get_peel_row_cols(in, best_row, &rcols, &rlen);
        ColIdx U_small[64];
        ColIdx* U = U_small;
        if (rlen > 64u) {
            live_ready = false;
            U = live_rows;
        }
        uint32_t u_len = 0u;
        for (uint32_t t = 0u; t < rlen; ++t) {
            const ColIdx v = rcols[t];
            if (col_active[v] != 0u) {
                U[u_len++] = v;
            }
        }
        for (uint32_t a = 1u; a < u_len; ++a) {
            const ColIdx   key     = U[a];
            const uint32_t key_deg = col_head[static_cast<uint32_t>(key) + 1u] - col_head[key];
            uint32_t b = a;
            while (b > 0u) {
                const uint32_t prev = static_cast<uint32_t>(U[b - 1u]);
                if ((col_head[prev + 1u] - col_head[prev]) <= key_deg) break;
                U[b] = U[b - 1u];
                --b;
            }
            U[b] = key;
        }
        rs_hot[best_row] = Tr::kDeadHot;
        for (uint32_t t = 1u; t < u_len; ++t) {
            peel_kill_col(&ctx, static_cast<uint32_t>(U[t]));
        }
        peel_kill_col(&ctx, static_cast<uint32_t>(U[0]));
        for (uint32_t t = 1u; t < u_len; ++t) {
            C_out[n - 1u - inact_cnt] = static_cast<ColIdx>(U[t]);
            ++inact_cnt;
        }
        C_out[piv_cnt] = static_cast<ColIdx>(U[0]);
        O_out[piv_cnt] = static_cast<ColIdx>(best_row);
        ++piv_cnt;
    }

    for (uint32_t v = 0u; v < n; ++v) {
        if (col_active[v] != 0u) {
            C_out[n - 1u - inact_cnt] = static_cast<ColIdx>(v);
            ++inact_cnt;
        }
    }

    for (uint32_t i = 0u; i < inact_cnt / 2u; ++i) {
        const ColIdx tmp      = C_out[piv_cnt + i];
        C_out[piv_cnt + i]    = C_out[n - 1u - i];
        C_out[n - 1u - i]     = tmp;
    }

    uint32_t e_pos = piv_cnt;
    for (uint32_t r = 0u; r < M; ++r) {
        if ((rs_hot[r] >> Tr::kDegShift) == 0u) {
            O_out[e_pos++] = static_cast<ColIdx>(r);
        }
    }

    *out_u = inact_cnt;
    arena->rewind(mark);
    return (piv_cnt + inact_cnt == n) && (e_pos == M);
}

// ============================================================================
// Compiled Symbolic System & Strip Plan Builder
// ============================================================================

template <typename ColIdx>
struct CompiledSystemT {
    uint32_t p0;
    uint32_t u;
    uint32_t q;
    uint32_t rank_r;
    uint32_t free_f;
    uint32_t q_chk;
    uint32_t q_blk;
    uint32_t r_blk;
    uint32_t f_blk;
    uint32_t chk_blk;
    uint32_t m3_blk;
    uint32_t pkt_count;
    uint32_t num_piv_runs;
    uint8_t  reindexed_d_stripe;
    uint8_t  pad0[3];

    size_t   compact_dst_off;
    size_t   panels_beg_off;
    size_t   panels_end_off;
    size_t   sys_end_off;

    uint32_t*            precode_offsets;
    ColIdx*              precode_cols;
    ColIdx*              rx_supp;
    ColIdx*              piv4_cols;
    uint16_t*            piv4_lo16;
    uint8_t*             piv4_hi4;
    uint32_t*            piv_run_lens;
    ColIdx*              res5_cols;
    uint8_t*             tag_coords_3;
    ColIdx*              C;           // overwritten with col_to_slot[0..n-1] when reindexed
    ColIdx*              O;
    ColIdx*              pkt_row_perm;
    uint16_t*            piv_cols;
    uint16_t*            free_cols;
    uint64_t*            Q_bot_panels;
    uint64_t*            Q_top_panels;
    uint64_t*            Y_panels;
    uint64_t*            U_p_panels;
    uint64_t*            R_panels;
    Wh3PencilSchedule*   pencil;
    Wh3PencilGfniPanels* pencil_panels;
    uint64_t*            orig_A;
    uint64_t*            orig_B;
    ColIdx*              piv5_cols;
    ColIdx*              res6_cols;
    uint64_t*            composed_W_panels;
    uint64_t*            composed_Z_panels;
    uint8_t*             R_lut32;
    uint8_t*             Y_lut32;
    uint8_t*             pencil_lut32;
    ColIdx*              sys_supp;

    constexpr bool has_piv4_tape() const noexcept {
        if constexpr (sizeof(ColIdx) == 4u) {
            return piv4_cols != nullptr || piv4_lo16 != nullptr;
        } else {
            return piv4_cols != nullptr;
        }
    }
};

template <typename ColIdx>
inline Wh3SparseStripPlanT<ColIdx> make_strip_plan(const Wh3PcParams& pm,
                                                   const CompiledSystemT<ColIdx>& sys) noexcept {
    const Wh3PencilGfniPanels* pen_ptr =
        (sys.pencil_panels != nullptr && sys.pencil_panels->valid != 0u) ? sys.pencil_panels : nullptr;
    const uint16_t h2_blk = static_cast<uint16_t>(2u * ((pm.h + 7u) / 8u));
    return Wh3SparseStripPlanT<ColIdx>{
        pm.n, pm.s, pm.h, sys.p0, sys.u, sys.q, pm.tag_m,
        sys.pkt_count, pm.rule.max_supp_deg,
        sys.rank_r, sys.free_f, sys.q_chk,
        sys.q_blk, sys.r_blk, sys.f_blk, sys.chk_blk, sys.m3_blk, h2_blk,
        sys.num_piv_runs, sys.reindexed_d_stripe, 0u, 0u, sys.pad0[0],
        sys.precode_offsets, sys.precode_cols, sys.rx_supp,
        sys.piv4_cols, sys.piv4_lo16, sys.piv4_hi4, sys.piv_run_lens, sys.res5_cols,
        sys.tag_coords_3, sys.C, sys.O, sys.piv_cols, sys.free_cols,
        sys.Q_bot_panels, sys.Q_top_panels, sys.Y_panels, sys.U_p_panels, sys.R_panels,
        sys.pencil, pen_ptr, sys.orig_A, sys.orig_B,
        sys.piv5_cols, sys.res6_cols, sys.composed_W_panels, sys.composed_Z_panels,
        sys.R_lut32, sys.Y_lut32, sys.pencil_lut32, nullptr, nullptr
    };
}

inline uint32_t choose_symbolic_slab_words(uint32_t /*n*/, uint32_t u_words) noexcept {
    // OPT-03: 8-word (512-bit) F_slab across all n (single sweep for u <= 512, 2x fewer sweeps at 262K!).
    const uint32_t cap = 8u;
    const uint32_t lim = (u_words < cap) ? u_words : cap;
    if (lim >= 8u) return 8u;
    if (lim >= 4u) return 4u;
    if (lim >= 2u) return 2u;
    return 1u;
}

inline size_t isqrt_sz(size_t x) noexcept {
    if (x <= 1u) return x;
    size_t r = size_t{1u} << ((wh3_bit_length64(static_cast<uint64_t>(x)) + 1u) >> 1u);
    for (;;) {
        const size_t nr = (r + x / r) >> 1u;
        if (nr >= r) return r;
        r = nr;
    }
}

inline size_t max_compacted_pre_nnz(const Wh3PcParams& pm) noexcept {
    const size_t n       = pm.n;
    const size_t raw_max = static_cast<size_t>(pm.c0 + pm.c1) * n;
    if (pm.c1 == 0u || n < 512u) return raw_max;
    const size_t ten_sigma = 5u * isqrt_sz(n * static_cast<size_t>(pm.c1)) + 128u;
    const size_t stat_cap  = ((static_cast<size_t>(2u * pm.c0 + pm.c1) * n) / 2u) + ten_sigma;
    return (stat_cap < raw_max) ? stat_cap : raw_max;
}

inline constexpr uint32_t kStackInputPtrsCap = 1056u;

inline constexpr uint32_t choose_composed_log2_nw_swar(uint32_t pkt_count, bool use_par_mt = false) noexcept {
    return (pkt_count <= 64u) ? 0u : ((pkt_count <= 128u) ? 1u : ((pkt_count <= 256u) ? 2u : (use_par_mt ? 1u : 3u)));
}

inline constexpr uint32_t choose_composed_nw_swar(uint32_t pkt_count, bool use_par_mt = false) noexcept {
    return 1u << choose_composed_log2_nw_swar(pkt_count, use_par_mt);
}

template <typename ColIdx>
size_t composed_swar_slab_scratch_bytes_nw(const Wh3PcParams& pm,
                                           const CompiledSystemT<ColIdx>& sys,
                                           uint32_t nw_swar) noexcept {
    const size_t swar_elems = (static_cast<size_t>(pm.n) +
                               static_cast<size_t>(sys.q_blk + 1u) * 8u +
                               static_cast<size_t>(sys.m3_blk + 1u) * 8u + 128u + 96u + 32u) * nw_swar;
    return wh3_align_up_64(swar_elems * sizeof(uint64_t)) + 384u;
}

template <typename ColIdx, uint32_t Nw>
WH3_NOINLINE bool build_composed_rhs_slab_nw(const Wh3PcParams& pm,
                                             const CompiledSystemT<ColIdx>& sys,
                                             uint32_t pkt_base,
                                             uint64_t* comp_W,
                                             uint64_t* comp_Z,
                                             uint8_t* slab_scratch,
                                             size_t slab_scratch_bytes) noexcept {
    struct alignas((Nw >= 8u) ? 64u : ((Nw >= 4u) ? 32u : ((Nw >= 2u) ? 16u : 8u))) Vec {
        uint64_t w[Nw];
    };
    auto v_zero = []() noexcept -> Vec {
        Vec z{};
        return z;
    };
    auto v_xor = [](const Vec& a, const Vec& b) noexcept -> Vec {
        Vec r;
        for (uint32_t k = 0u; k < Nw; ++k) r.w[k] = a.w[k] ^ b.w[k];
        return r;
    };
    auto v_xor_eq = [](Vec& a, const Vec& b) noexcept {
        for (uint32_t k = 0u; k < Nw; ++k) a.w[k] ^= b.w[k];
    };
    auto v_any = [](const Vec& a) noexcept -> uint64_t {
        uint64_t o = 0ULL;
        for (uint32_t k = 0u; k < Nw; ++k) o |= a.w[k];
        return o;
    };

    const uint32_t n         = pm.n;
    const uint32_t p0        = sys.p0;
    const uint32_t q         = sys.q;
    const uint32_t pkt_count = sys.pkt_count;
    const uint32_t q_blk     = sys.q_blk;
    const uint32_t m3_blk    = sys.m3_blk;
    const uint32_t h2_blk    = 2u * ((pm.h + 7u) / 8u);
    const uint32_t k_blk     = (pkt_count + 7u) / 8u;
    constexpr uint32_t kSpan = Nw * 64u;
    const uint32_t eff_span  = (pkt_base < pkt_count)
        ? ((pkt_count - pkt_base < kSpan) ? (pkt_count - pkt_base) : kSpan)
        : 0u;

    Wh3BumpArena sarena;
    sarena.init(slab_scratch, slab_scratch_bytes);
    Vec* d_vec  = sarena.alloc<Vec>(n);
    Vec* e_vec  = sarena.alloc<Vec>(static_cast<size_t>(q_blk + 1u) * 8u);
    Vec* b_vec  = sarena.alloc<Vec>(static_cast<size_t>(m3_blk + 1u) * 8u);
    Vec* w_tmp  = sarena.alloc<Vec>(128u);
    Vec* z_tmp  = sarena.alloc<Vec>(96u);
    Vec* lut_lo = sarena.alloc<Vec>(16u);
    Vec* lut_hi = sarena.alloc<Vec>(16u);
    if (d_vec == nullptr || e_vec == nullptr || b_vec == nullptr ||
        w_tmp == nullptr || z_tmp == nullptr || lut_lo == nullptr || lut_hi == nullptr) {
        return false;
    }

    std::memset(w_tmp, 0, static_cast<size_t>(sys.r_blk) * 8u * sizeof(Vec));
    std::memset(z_tmp, 0, static_cast<size_t>(h2_blk) * 8u * sizeof(Vec));
    std::memset(d_vec + p0, 0, static_cast<size_t>(n - p0) * sizeof(Vec));
    if (q > 0u) {
        std::memset(e_vec + q, 0, (static_cast<size_t>(q_blk) * 8u - q) * sizeof(Vec));
    }
    std::memset(b_vec, 0, static_cast<size_t>(m3_blk) * 8u * sizeof(Vec));

    Vec* b0 = b_vec;
    Vec* b1 = b_vec + pm.tag_m;
    Vec* b2 = b_vec + 2u * pm.tag_m;
    const uint8_t* tc_ptr = sys.tag_coords_3;

    if (sys.piv5_cols != nullptr) {
        const ColIdx* p5 = sys.piv5_cols;
        uint32_t step = 0u;
        for (uint32_t run = 0u; run < sys.num_piv_runs; ++run) {
            const uint32_t end_step = step + sys.piv_run_lens[run];
            for (; step < end_step; ++step) {
                Vec acc = v_xor(v_xor(d_vec[p5[0]], d_vec[p5[1]]),
                                v_xor(v_xor(d_vec[p5[2]], d_vec[p5[3]]), d_vec[p5[4]]));
                const uint32_t rel = static_cast<uint32_t>(sys.O[step]) - pkt_base;
                if (rel < eff_span) {
                    if constexpr (Nw == 1u) {
                        acc.w[0] ^= (uint64_t{1u} << rel);
                    } else {
                        acc.w[rel >> 6u] ^= (uint64_t{1u} << (rel & 63u));
                    }
                }
                d_vec[step] = acc;
                v_xor_eq(b0[tc_ptr[0]], acc);
                v_xor_eq(b1[tc_ptr[1]], acc);
                v_xor_eq(b2[tc_ptr[2]], acc);
                tc_ptr += 3u;
                p5 += 5u;
            }
            if (step < p0) {
                const uint32_t pr  = static_cast<uint32_t>(sys.O[step]) - pkt_count;
                const uint32_t beg = sys.precode_offsets[pr];
                const uint32_t end = sys.precode_offsets[pr + 1u];
                Vec acc = v_zero();
                if (end > beg) {
                    for (uint32_t idx = beg; idx + 1u < end; ++idx) {
                        v_xor_eq(acc, d_vec[sys.precode_cols[idx]]);
                    }
                }
                d_vec[step] = acc;
                v_xor_eq(b0[tc_ptr[0]], acc);
                v_xor_eq(b1[tc_ptr[1]], acc);
                v_xor_eq(b2[tc_ptr[2]], acc);
                tc_ptr += 3u;
                ++step;
            }
        }
    } else if (sys.has_piv4_tape()) {
        Wh3Piv4Cursor<ColIdx> p4(sys.piv4_cols, sys.piv4_lo16, sys.piv4_hi4);
        uint32_t step = 0u;
        for (uint32_t run = 0u; run < sys.num_piv_runs; ++run) {
            const uint32_t end_step = step + sys.piv_run_lens[run];
            for (; step < end_step; ++step) {
                uint32_t c0, c1, c2, c3;
                p4.next4(c0, c1, c2, c3);
                Vec acc = v_xor(v_xor(d_vec[c0], d_vec[c1]),
                                v_xor(d_vec[c2], d_vec[c3]));
                const uint32_t rel = static_cast<uint32_t>(sys.O[step]) - pkt_base;
                if (rel < eff_span) {
                    if constexpr (Nw == 1u) {
                        acc.w[0] ^= (uint64_t{1u} << rel);
                    } else {
                        acc.w[rel >> 6u] ^= (uint64_t{1u} << (rel & 63u));
                    }
                }
                d_vec[step] = acc;
                v_xor_eq(b0[tc_ptr[0]], acc);
                v_xor_eq(b1[tc_ptr[1]], acc);
                v_xor_eq(b2[tc_ptr[2]], acc);
                tc_ptr += 3u;
            }
            if (step < p0) {
                const uint32_t pr  = static_cast<uint32_t>(sys.O[step]) - pkt_count;
                const uint32_t beg = sys.precode_offsets[pr];
                const uint32_t end = sys.precode_offsets[pr + 1u];
                Vec acc = v_zero();
                if (end > beg) {
                    for (uint32_t idx = beg; idx + 1u < end; ++idx) {
                        v_xor_eq(acc, d_vec[sys.precode_cols[idx]]);
                    }
                }
                d_vec[step] = acc;
                v_xor_eq(b0[tc_ptr[0]], acc);
                v_xor_eq(b1[tc_ptr[1]], acc);
                v_xor_eq(b2[tc_ptr[2]], acc);
                tc_ptr += 3u;
                ++step;
            }
        }
    }

    auto swar_panel_mul = [&](Vec* dst, const Vec* src, const uint64_t* panels,
                              uint32_t out_blk, uint32_t in_blk) noexcept {
        for (uint32_t bj = 0u; bj < in_blk; ++bj) {
            const Vec* s8 = src + static_cast<size_t>(bj) * 8u;
            uint64_t any = 0ULL;
            for (uint32_t i = 0u; i < 8u; ++i) any |= v_any(s8[i]);
            if (any == 0ULL) continue;
            lut_lo[0] = v_zero();
            lut_lo[1] = s8[0];
            lut_lo[2] = s8[1];
            lut_lo[3] = v_xor(s8[0], s8[1]);
            lut_lo[4] = s8[2];
            lut_lo[5] = v_xor(s8[0], s8[2]);
            lut_lo[6] = v_xor(s8[1], s8[2]);
            lut_lo[7] = v_xor(lut_lo[3], s8[2]);
            for (uint32_t m = 0u; m < 8u; ++m) lut_lo[8u + m] = v_xor(lut_lo[m], s8[3]);
            lut_hi[0] = v_zero();
            lut_hi[1] = s8[4];
            lut_hi[2] = s8[5];
            lut_hi[3] = v_xor(s8[4], s8[5]);
            lut_hi[4] = s8[6];
            lut_hi[5] = v_xor(s8[4], s8[6]);
            lut_hi[6] = v_xor(s8[5], s8[6]);
            lut_hi[7] = v_xor(lut_hi[3], s8[6]);
            for (uint32_t m = 0u; m < 8u; ++m) lut_hi[8u + m] = v_xor(lut_hi[m], s8[7]);
            for (uint32_t bi = 0u; bi < out_blk; ++bi) {
                const uint64_t mat = panels[static_cast<size_t>(bi) * in_blk + bj];
                if (mat == 0ULL) continue;
                Vec* d8 = dst + static_cast<size_t>(bi) * 8u;
                for (uint32_t ri = 0u; ri < 8u; ++ri) {
                    const uint32_t mb = static_cast<uint32_t>((mat >> ((7u - ri) * 8u)) & 0xFFu);
                    v_xor_eq(d8[ri], v_xor(lut_lo[mb & 0xFu], lut_hi[mb >> 4u]));
                }
            }
        }
    };

    if (q > 0u) {
        const ColIdx* r6 = sys.res6_cols;
        const ColIdx* r5 = sys.res5_cols;
        for (uint32_t m_idx = 0u; m_idx < q; ++m_idx) {
            const uint32_t row = static_cast<uint32_t>(sys.O[p0 + m_idx]);
            Vec acc = v_zero();
            const uint32_t rel = row - pkt_base;
            if (rel < eff_span) {
                if constexpr (Nw == 1u) {
                    acc.w[0] = uint64_t{1u} << rel;
                } else {
                    acc.w[rel >> 6u] = uint64_t{1u} << (rel & 63u);
                }
            }
            if (r6 != nullptr && row < pkt_count) {
                v_xor_eq(acc, d_vec[r6[0]]); v_xor_eq(acc, d_vec[r6[1]]);
                v_xor_eq(acc, d_vec[r6[2]]); v_xor_eq(acc, d_vec[r6[3]]);
                v_xor_eq(acc, d_vec[r6[4]]); v_xor_eq(acc, d_vec[r6[5]]);
                r6 += 6u;
            } else if (r5 != nullptr && row < pkt_count) {
                v_xor_eq(acc, d_vec[r5[0]]); v_xor_eq(acc, d_vec[r5[1]]);
                v_xor_eq(acc, d_vec[r5[2]]); v_xor_eq(acc, d_vec[r5[3]]);
                v_xor_eq(acc, d_vec[r5[4]]);
                r5 += 5u;
            } else if (row >= pkt_count) {
                const uint32_t pr  = row - pkt_count;
                const uint32_t beg = sys.precode_offsets[pr];
                const uint32_t end = sys.precode_offsets[pr + 1u];
                for (uint32_t idx = beg; idx < end; ++idx) v_xor_eq(acc, d_vec[sys.precode_cols[idx]]);
            }
            e_vec[m_idx] = acc;
        }
        swar_panel_mul(w_tmp, e_vec, sys.Q_top_panels, sys.r_blk, q_blk);
    }

    swar_panel_mul(z_tmp, b_vec, sys.R_panels, h2_blk, m3_blk);
    if (sys.r_blk > 0u) {
        swar_panel_mul(z_tmp, w_tmp, sys.U_p_panels, h2_blk, sys.r_blk);
    }

    const uint32_t base_blk = pkt_base / 8u;
    for (uint32_t wi = 0u; wi < Nw && base_blk + wi * 8u < k_blk; ++wi) {
        const uint32_t pkt_off  = pkt_base + wi * 64u;
        const uint32_t rem_pkts = (pkt_count > pkt_off) ? (pkt_count - pkt_off) : 0u;
        const uint64_t word_mask = (rem_pkts >= 64u)
            ? ~uint64_t{0u}
            : ((rem_pkts == 0u) ? 0ULL : ((uint64_t{1u} << rem_pkts) - 1ULL));
        const uint32_t blk_off = base_blk + wi * 8u;
        const uint32_t sub_lim = (blk_off + 8u <= k_blk) ? 8u : (k_blk - blk_off);
        for (uint32_t bi = 0u; bi < sys.r_blk; ++bi) {
            const uint32_t r_base = bi * 8u;
            const uint32_t r_lim  = (r_base + 8u <= sys.rank_r) ? 8u : (sys.rank_r - r_base);
            uint64_t blk[8];
            for (uint32_t ri = 0u; ri < 8u; ++ri) {
                blk[7u - ri] = (ri < r_lim) ? (w_tmp[r_base + ri].w[wi] & word_mask) : 0ULL;
            }
            transpose_8x8_bytes_u64(blk);
            for (uint32_t bj = 0u; bj < sub_lim; ++bj) {
                comp_W[static_cast<size_t>(bi) * k_blk + blk_off + bj] = blk[bj];
            }
        }
        for (uint32_t bi = 0u; bi < h2_blk; ++bi) {
            const uint32_t r_base = bi * 8u;
            uint64_t blk[8];
            for (uint32_t ri = 0u; ri < 8u; ++ri) {
                blk[7u - ri] = z_tmp[r_base + ri].w[wi] & word_mask;
            }
            transpose_8x8_bytes_u64(blk);
            for (uint32_t bj = 0u; bj < sub_lim; ++bj) {
                comp_Z[static_cast<size_t>(bi) * k_blk + blk_off + bj] = blk[bj];
            }
        }
    }
    return true;
}

template <typename ColIdx>
bool build_composed_rhs_slab(const Wh3PcParams& pm,
                             const CompiledSystemT<ColIdx>& sys,
                             uint32_t nw,
                             uint32_t pkt_base,
                             uint64_t* comp_W,
                             uint64_t* comp_Z,
                             uint8_t* slab_scratch,
                             size_t slab_scratch_bytes) noexcept {
    if (nw == 1u) {
        return build_composed_rhs_slab_nw<ColIdx, 1u>(
            pm, sys, pkt_base, comp_W, comp_Z, slab_scratch, slab_scratch_bytes);
    }
    if (nw == 2u) {
        return build_composed_rhs_slab_nw<ColIdx, 2u>(
            pm, sys, pkt_base, comp_W, comp_Z, slab_scratch, slab_scratch_bytes);
    }
    if (nw == 4u) {
        return build_composed_rhs_slab_nw<ColIdx, 4u>(
            pm, sys, pkt_base, comp_W, comp_Z, slab_scratch, slab_scratch_bytes);
    }
    return build_composed_rhs_slab_nw<ColIdx, 8u>(
        pm, sys, pkt_base, comp_W, comp_Z, slab_scratch, slab_scratch_bytes);
}

template <typename ColIdx>
struct ComposedSlabParCtx {
    const Wh3PcParams*             pm;
    const CompiledSystemT<ColIdx>* sys;
    uint64_t*                      comp_W;
    uint64_t*                      comp_Z;
    uint8_t*                       scr_base;
    size_t                         scr_stride;
    uint32_t                       nw_swar;
    uint32_t                       slab_span;
    uint8_t*                       ok_flags;
};

template <typename ColIdx>
WH3_NOINLINE void composed_slab_par_worker(void* raw_ctx, uint32_t idx) noexcept {
    auto* c = static_cast<ComposedSlabParCtx<ColIdx>*>(raw_ctx);
    c->ok_flags[idx] = build_composed_rhs_slab<ColIdx>(
        *c->pm, *c->sys, c->nw_swar, idx * c->slab_span, c->comp_W, c->comp_Z,
        c->scr_base + static_cast<size_t>(idx) * c->scr_stride, c->scr_stride) ? 1u : 0u;
}

template <typename ColIdx>
WirehairV3Result compile_pc_system(const Wh3PcParams& pm,
                                   const Wh3PrfKeys& keys,
                                   const Wh3KernelTable& kt,
                                   const WirehairV3Exec* opt_exec,
                                   uint32_t eff_u_cap,
                                   const uint32_t* pkt_ids,
                                   uint32_t pkt_count,
                                   bool allow_lut32,
                                   uint32_t comp_k_lim,
                                   Wh3BumpArena* arena,
                                   CompiledSystemT<ColIdx>** out_sys,
                                   bool partition_schur_y = false) noexcept {
    if (out_sys != nullptr) *out_sys = nullptr;
    const size_t entry_mark      = arena->mark();
    const size_t entry_arena_cap = arena->cap;
    auto fail_compile = [&](WirehairV3Result rc) noexcept -> WirehairV3Result {
        arena->cap = entry_arena_cap;
        arena->rewind(entry_mark);
        return rc;
    };

    const bool is_encoder = (pkt_ids == nullptr);
    auto* sys = arena->alloc<CompiledSystemT<ColIdx>>(1u);
    if (sys == nullptr) return fail_compile(WirehairV3_BufferTooSmall);
    std::memset(sys, 0, sizeof(*sys));
    sys->pkt_count = pkt_count;

    const size_t n      = pm.n;
    const size_t s      = pm.s;
    const size_t M      = static_cast<size_t>(pkt_count) + s;
    const size_t stride = pm.rule.max_supp_deg;
    const size_t max_precode_nnz = static_cast<size_t>(pm.c0 + pm.c1) * n;
    const uint32_t m3     = 3u * pm.tag_m;
    const uint32_t m3_blk = (m3 + 7u) / 8u;

    sys->precode_offsets = arena->alloc<uint32_t>(s + 1u);
    const size_t pre_cols_mark = arena->mark();
    sys->precode_cols    = arena->alloc<ColIdx>(max_precode_nnz);
    if (sys->precode_offsets == nullptr || sys->precode_cols == nullptr) {
        return fail_compile(WirehairV3_BufferTooSmall);
    }

    // OPT-14b + OBJLIFE-08: Pin tag_R_tail directly at the 64B-aligned top of arena before
    // building precode & tags (eliminating tr_tmp + extra memmove!) and forward opt_exec (OPT-06d!).
    const size_t tag_r_tail_bytes = wh3_align_up_64(static_cast<size_t>(m3) * sizeof(Wh3Tag96));
    if (arena->remaining() < tag_r_tail_bytes) return fail_compile(WirehairV3_BufferTooSmall);
    Wh3Tag96* tag_R_tail = start_trivial_array<Wh3Tag96>(arena->base + (arena->cap - tag_r_tail_bytes), m3);
    const size_t saved_arena_cap = arena->cap;
    arena->cap -= tag_r_tail_bytes;
    arena->note_peak();

    uint32_t pre_nnz = 0u;
    {
        const bool use_u32 = (sizeof(ColIdx) == 4u);
        const size_t scr_need    = wh3_build_precode_scratch_bytes(pm, use_u32);
        const size_t hist_stride = wh3_align_up_64(s * sizeof(uint32_t));
        uint8_t* tc_tmp          = arena->alloc<uint8_t>(3u * n);
        if (tc_tmp == nullptr || arena->remaining() < scr_need) {
            return fail_compile(WirehairV3_BufferTooSmall);
        }
        const size_t want_par_scr = scr_need + 7u * hist_stride;
        const size_t scr_alloc    = (arena->remaining() >= want_par_scr) ? want_par_scr : arena->remaining();
        void* scr                 = arena->alloc_bytes(scr_alloc);
        if (scr == nullptr) {
            return fail_compile(WirehairV3_BufferTooSmall);
        }
        bool ok = false;
        if constexpr (sizeof(ColIdx) == 2u) {
            ok = wh3_build_precode_and_tags_u16(
                pm, keys, kt, sys->precode_offsets,
                reinterpret_cast<uint16_t*>(sys->precode_cols), &pre_nnz,
                tc_tmp, tag_R_tail, scr, scr_alloc, opt_exec);
        } else {
            ok = wh3_build_precode_and_tags_u32(
                pm, keys, kt, sys->precode_offsets,
                reinterpret_cast<uint32_t*>(sys->precode_cols), &pre_nnz,
                tc_tmp, tag_R_tail, scr, scr_alloc, opt_exec);
        }
        if (!ok) {
            return fail_compile(WirehairV3_BufferTooSmall);
        }

        const size_t pre_cnt = (pre_nnz > 0u) ? static_cast<size_t>(pre_nnz) : size_t{1u};
        if (pre_cnt > max_compacted_pre_nnz(pm)) {
            return fail_compile(WirehairV3_BadSeed);
        }
        arena->rewind(pre_cols_mark + wh3_align_up_64(pre_cnt * sizeof(ColIdx)));

        sys->tag_coords_3 = arena->alloc<uint8_t>(3u * n);
        if (sys->tag_coords_3 == nullptr) {
            return fail_compile(WirehairV3_BufferTooSmall);
        }
        std::memmove(sys->tag_coords_3, tc_tmp, 3u * n);
    }

    sys->O               = arena->alloc<ColIdx>(M);
    sys->rx_supp         = arena->alloc<ColIdx>(static_cast<size_t>(pkt_count) * stride);
    sys->compact_dst_off = arena->mark();
    sys->C               = arena->alloc<ColIdx>(n);
    sys->piv_cols        = arena->alloc<uint16_t>(eff_u_cap);
    sys->free_cols       = arena->alloc<uint16_t>(pm.h);
    if (sys->O == nullptr || sys->rx_supp == nullptr || sys->C == nullptr ||
        sys->piv_cols == nullptr || sys->free_cols == nullptr) {
        return fail_compile(WirehairV3_BufferTooSmall);
    }

    // Sample packet supports (SIMD batch + optional 63T fan-out)
    {
        bool ok = false;
        if constexpr (sizeof(ColIdx) == 2u) {
            ok = wh3_sample_pc_support_batch_u16(
                pm, keys, kt, opt_exec, pkt_ids, 0u, pkt_count,
                reinterpret_cast<uint16_t*>(sys->rx_supp));
        } else {
            ok = wh3_sample_pc_support_batch_u32(
                pm, keys, kt, opt_exec, pkt_ids, 0u, pkt_count,
                reinterpret_cast<uint32_t*>(sys->rx_supp));
        }
        if (!ok) {
            return fail_compile(WirehairV3_BadSeed);
        }
    }

    // Phase 1: Flat-CSR + DSU Inactivation Peeling
    const PeelInputT<ColIdx> pin{&pm, sys->rx_supp, pkt_count, sys->precode_offsets, sys->precode_cols};
    uint32_t u = 0u;
    if (!run_inactivation_peel<ColIdx>(pin, sys->C, sys->O, &u, arena)) {
        return fail_compile(WirehairV3_BufferTooSmall);
    }

    sys->u = u;
    if (u > eff_u_cap) {
        return fail_compile(WirehairV3_NeedMore);
    }

    const uint32_t p0 = pm.n - u;
    const uint32_t q  = static_cast<uint32_t>(M) - p0;
    sys->p0     = p0;
    sys->q      = q;
    sys->q_blk  = (q + 7u) / 8u;
    sys->m3_blk = m3_blk;

    // Pre-swap piv_col to the LAST slot of each pivot row
    if (stride == 5u) {
        for (uint32_t step = 0u; step < p0; ++step) {
            const ColIdx piv_col = sys->C[step];
            const uint32_t row   = static_cast<uint32_t>(sys->O[step]);
            if (row < pkt_count) {
                ColIdx* cs = sys->rx_supp + static_cast<size_t>(row) * 5u;
                const ColIdx last_v = cs[4];
                if (last_v != piv_col) {
                    if (cs[0] == piv_col)      { cs[0] = last_v; cs[4] = piv_col; }
                    else if (cs[1] == piv_col) { cs[1] = last_v; cs[4] = piv_col; }
                    else if (cs[2] == piv_col) { cs[2] = last_v; cs[4] = piv_col; }
                    else                       { cs[3] = last_v; cs[4] = piv_col; }
                }
            } else {
                const uint32_t pr  = row - pkt_count;
                const uint32_t beg = sys->precode_offsets[pr];
                const uint32_t end = sys->precode_offsets[pr + 1u];
                if (end > beg) {
                    const uint32_t last = end - 1u;
                    if (sys->precode_cols[last] != piv_col) {
                        for (uint32_t idx = beg; idx < last; ++idx) {
                            if (sys->precode_cols[idx] == piv_col) {
                                sys->precode_cols[idx]  = sys->precode_cols[last];
                                sys->precode_cols[last] = piv_col;
                                break;
                            }
                        }
                    }
                }
            }
        }
    } else {
        for (uint32_t step = 0u; step < p0; ++step) {
            const ColIdx piv_col = sys->C[step];
            const uint32_t row   = static_cast<uint32_t>(sys->O[step]);
            if (row < pkt_count) {
                ColIdx* cs = sys->rx_supp + static_cast<size_t>(row) * 6u;
                const ColIdx last_v = cs[5];
                if (last_v != piv_col) {
                    if (cs[0] == piv_col)      { cs[0] = last_v; cs[5] = piv_col; }
                    else if (cs[1] == piv_col) { cs[1] = last_v; cs[5] = piv_col; }
                    else if (cs[2] == piv_col) { cs[2] = last_v; cs[5] = piv_col; }
                    else if (cs[3] == piv_col) { cs[3] = last_v; cs[5] = piv_col; }
                    else                       { cs[4] = last_v; cs[5] = piv_col; }
                }
            } else {
                const uint32_t pr  = row - pkt_count;
                const uint32_t beg = sys->precode_offsets[pr];
                const uint32_t end = sys->precode_offsets[pr + 1u];
                if (end > beg) {
                    const uint32_t last = end - 1u;
                    if (sys->precode_cols[last] != piv_col) {
                        for (uint32_t idx = beg; idx < last; ++idx) {
                            if (sys->precode_cols[idx] == piv_col) {
                                sys->precode_cols[idx]  = sys->precode_cols[last];
                                sys->precode_cols[last] = piv_col;
                                break;
                            }
                        }
                    }
                }
            }
        }
    }

    // Phase 2: Slabbed Symbolic F & H -> M4RI RREF -> Deferred 8x8 GFNI Panels
    const size_t after_prefix_mark = arena->mark();
    sys->panels_beg_off = after_prefix_mark;
    const uint32_t q_blk = sys->q_blk;
    const size_t q_panel_words =
        (static_cast<size_t>(q_blk + 1u) * q_blk > 0u) ? (static_cast<size_t>(q_blk + 1u) * q_blk) : 1u;

    uint32_t rank_r = 0u;
    uint32_t free_f = u;
    uint64_t* Q_all_panels = nullptr;

    if (q > 0u && u > 0u && u <= 64u && q <= 64u) {
        // Fast 1-word register RREF + SWAR 8x8 panel packer for small-K (u <= 64 && q <= 64, 0 M4RI table overhead!)
        uint64_t* f64 = arena->alloc<uint64_t>(n);
        if (f64 == nullptr) {
            return fail_compile(WirehairV3_BufferTooSmall);
        }
        const ColIdx* C_inact = sys->C + p0;
        for (uint32_t i = 0u; i < u; ++i) {
            f64[C_inact[i]] = uint64_t{1u} << i;
        }
        if (stride == 5u) {
            for (uint32_t step = 0u; step < p0; ++step) {
                const uint32_t row = static_cast<uint32_t>(sys->O[step]);
                uint64_t acc = 0ULL;
                if (row < pkt_count) {
                    const ColIdx* cs = sys->rx_supp + static_cast<size_t>(row) * 5u;
                    acc = f64[cs[0]] ^ f64[cs[1]] ^ f64[cs[2]] ^ f64[cs[3]];
                } else {
                    const uint32_t pr  = row - pkt_count;
                    const uint32_t beg = sys->precode_offsets[pr];
                    const uint32_t end = sys->precode_offsets[pr + 1u];
                    for (uint32_t idx = beg; idx + 1u < end; ++idx) acc ^= f64[sys->precode_cols[idx]];
                }
                f64[sys->C[step]] = acc;
            }
        } else {
            for (uint32_t step = 0u; step < p0; ++step) {
                const uint32_t row = static_cast<uint32_t>(sys->O[step]);
                uint64_t acc = 0ULL;
                if (row < pkt_count) {
                    const ColIdx* cs = sys->rx_supp + static_cast<size_t>(row) * 6u;
                    acc = f64[cs[0]] ^ f64[cs[1]] ^ f64[cs[2]] ^ f64[cs[3]] ^ f64[cs[4]];
                } else {
                    const uint32_t pr  = row - pkt_count;
                    const uint32_t beg = sys->precode_offsets[pr];
                    const uint32_t end = sys->precode_offsets[pr + 1u];
                    for (uint32_t idx = beg; idx + 1u < end; ++idx) acc ^= f64[sys->precode_cols[idx]];
                }
                f64[sys->C[step]] = acc;
            }
        }

        uint64_t h_col[64];
        uint64_t h_id[64];
        for (uint32_t m_idx = 0u; m_idx < q; ++m_idx) {
            const uint32_t row = static_cast<uint32_t>(sys->O[p0 + m_idx]);
            uint64_t acc = 0ULL;
            if (row < pkt_count) {
                const ColIdx* cs = sys->rx_supp + static_cast<size_t>(row) * stride;
                if (stride == 5u) {
                    acc = f64[cs[0]] ^ f64[cs[1]] ^ f64[cs[2]] ^ f64[cs[3]] ^ f64[cs[4]];
                } else {
                    acc = f64[cs[0]] ^ f64[cs[1]] ^ f64[cs[2]] ^ f64[cs[3]] ^ f64[cs[4]] ^ f64[cs[5]];
                }
            } else {
                const uint32_t pr  = row - pkt_count;
                const uint32_t beg = sys->precode_offsets[pr];
                const uint32_t end = sys->precode_offsets[pr + 1u];
                for (uint32_t idx = beg; idx < end; ++idx) acc ^= f64[sys->precode_cols[idx]];
            }
            h_col[m_idx] = acc;
            h_id[m_idx]  = uint64_t{1u} << m_idx;
        }
        arena->rewind(after_prefix_mark);

        uint64_t piv_mask_u = 0ULL;
        rank_r = 0u;
        for (uint32_t c = 0u; c < u && rank_r < q; ++c) {
            const uint64_t cbit = uint64_t{1u} << c;
            uint32_t piv = q;
            for (uint32_t r = rank_r; r < q; ++r) {
                if ((h_col[r] & cbit) != 0ULL) {
                    piv = r;
                    break;
                }
            }
            if (piv == q) continue;
            if (piv != rank_r) {
                const uint64_t tc = h_col[rank_r]; h_col[rank_r] = h_col[piv]; h_col[piv] = tc;
                const uint64_t ti = h_id[rank_r];  h_id[rank_r]  = h_id[piv];  h_id[piv]  = ti;
            }
            const uint64_t pc = h_col[rank_r];
            const uint64_t pi = h_id[rank_r];
            for (uint32_t r = 0u; r < q; ++r) {
                if (r != rank_r) {
                    const uint64_t mx = 0ULL - ((h_col[r] >> c) & 1ULL);
                    h_col[r] ^= (pc & mx);
                    h_id[r]  ^= (pi & mx);
                }
            }
            sys->piv_cols[rank_r++] = static_cast<uint16_t>(c);
            piv_mask_u |= cbit;
        }

        free_f = u - rank_r;
        if (free_f > pm.h) {
            return fail_compile(WirehairV3_NeedMore);
        }
        {
            uint32_t fi = 0u;
            uint64_t fmask = ((u >= 64u) ? ~uint64_t{0u} : ((uint64_t{1u} << u) - 1ULL)) & ~piv_mask_u;
            while (fmask != 0ULL) {
                const uint32_t c = wh3_ctz64(fmask);
                fmask &= (fmask - 1ULL);
                sys->free_cols[fi++] = static_cast<uint16_t>(c);
            }
        }

        const uint32_t r_blk   = (rank_r + 7u) / 8u;
        const uint32_t q_chk   = q - rank_r;
        const uint32_t chk_blk = (q_chk + 7u) / 8u;
        const uint32_t f_blk   = (free_f + 7u) / 8u;
        sys->rank_r  = rank_r;
        sys->free_f  = free_f;
        sys->q_chk   = q_chk;
        sys->r_blk   = r_blk;
        sys->chk_blk = chk_blk;
        sys->f_blk   = f_blk;

        const size_t y_panel_words =
            (static_cast<size_t>(r_blk) * f_blk > 0u) ? (static_cast<size_t>(r_blk) * f_blk) : 1u;
        Q_all_panels  = arena->alloc<uint64_t>(q_panel_words);
        sys->Y_panels = arena->alloc<uint64_t>(y_panel_words);
        if (Q_all_panels == nullptr || sys->Y_panels == nullptr) {
            return fail_compile(WirehairV3_BufferTooSmall);
        }
        Q_all_panels[0]   = 0ULL;
        sys->Q_top_panels = Q_all_panels;
        sys->Q_bot_panels = Q_all_panels + static_cast<size_t>(r_blk) * q_blk;
        sys->Y_panels[0]  = 0ULL;

        const uint64_t q_mask = (q >= 64u) ? ~uint64_t{0u} : ((uint64_t{1u} << q) - 1ULL);
        for (uint32_t bi = 0u; bi < r_blk; ++bi) {
            const uint32_t r_base = bi * 8u;
            const uint32_t r_lim  = (r_base + 8u <= rank_r) ? 8u : (rank_r - r_base);
            uint64_t blk[8];
            for (uint32_t ri = 0u; ri < 8u; ++ri) {
                blk[7u - ri] = (ri < r_lim) ? (h_id[r_base + ri] & q_mask) : 0ULL;
            }
            transpose_8x8_bytes_u64(blk);
            for (uint32_t bj = 0u; bj < q_blk; ++bj) {
                sys->Q_top_panels[static_cast<size_t>(bi) * q_blk + bj] = blk[bj];
            }
        }
        for (uint32_t bi = 0u; bi < chk_blk; ++bi) {
            const uint32_t r_base = bi * 8u;
            const uint32_t r_lim  = (r_base + 8u <= q_chk) ? 8u : (q_chk - r_base);
            uint64_t blk[8];
            for (uint32_t ri = 0u; ri < 8u; ++ri) {
                blk[7u - ri] = (ri < r_lim) ? (h_id[rank_r + r_base + ri] & q_mask) : 0ULL;
            }
            transpose_8x8_bytes_u64(blk);
            for (uint32_t bj = 0u; bj < q_blk; ++bj) {
                sys->Q_bot_panels[static_cast<size_t>(bi) * q_blk + bj] = blk[bj];
            }
        }

        // Gather free-column bits once per row < rank_r and pack Y_panels via SWAR 8x8 byte transpose!
        uint64_t y_rows[64];
        for (uint32_t row = 0u; row < rank_r; ++row) {
            const uint64_t hc = h_col[row];
            uint64_t yr = 0ULL;
            for (uint32_t fc = 0u; fc < free_f; ++fc) {
                yr |= ((hc >> sys->free_cols[fc]) & 1ULL) << fc;
            }
            y_rows[row] = yr;
        }
        for (uint32_t bi = 0u; bi < r_blk; ++bi) {
            const uint32_t r_base = bi * 8u;
            const uint32_t r_lim  = (r_base + 8u <= rank_r) ? 8u : (rank_r - r_base);
            uint64_t blk[8];
            for (uint32_t ri = 0u; ri < 8u; ++ri) {
                blk[7u - ri] = (ri < r_lim) ? y_rows[r_base + ri] : 0ULL;
            }
            transpose_8x8_bytes_u64(blk);
            for (uint32_t bj = 0u; bj < f_blk; ++bj) {
                sys->Y_panels[static_cast<size_t>(bi) * f_blk + bj] = blk[bj];
            }
        }
    } else if (q > 0u && u > 0u && u <= 128u && q <= 128u) {
        // Fast 2-word (128-bit) register RREF + SWAR 8x8 panel packer (+0 B stack, 0 M4RI table overhead!)
        struct F128 { uint64_t lo, hi; };
        F128* f128 = arena->alloc<F128>(n);
        const size_t after_f_mark = arena->mark();
        F128* h_col = arena->alloc<F128>(q);
        F128* h_id  = arena->alloc<F128>(q);
        if (f128 == nullptr || h_col == nullptr || h_id == nullptr) {
            return fail_compile(WirehairV3_BufferTooSmall);
        }
        const ColIdx* C_inact = sys->C + p0;
        for (uint32_t i = 0u; i < u; ++i) {
            f128[C_inact[i]] = (i < 64u) ? F128{uint64_t{1u} << i, 0ULL}
                                         : F128{0ULL, uint64_t{1u} << (i - 64u)};
        }
        const bool ed6 = has_exact_deg6_rule(pm);
        if (stride == 5u) {
            for (uint32_t step = 0u; step < p0; ++step) {
                const uint32_t row = static_cast<uint32_t>(sys->O[step]);
                F128 acc{0ULL, 0ULL};
                if (row < pkt_count) {
                    const ColIdx* cs = sys->rx_supp + static_cast<size_t>(row) * 5u;
                    const F128 a0 = f128[cs[0]], a1 = f128[cs[1]], a2 = f128[cs[2]], a3 = f128[cs[3]];
                    acc = F128{a0.lo ^ a1.lo ^ a2.lo ^ a3.lo, a0.hi ^ a1.hi ^ a2.hi ^ a3.hi};
                } else {
                    const uint32_t pr  = row - pkt_count;
                    const uint32_t beg = sys->precode_offsets[pr];
                    const uint32_t end = sys->precode_offsets[pr + 1u];
                    for (uint32_t idx = beg; idx + 1u < end; ++idx) {
                        const F128 v = f128[sys->precode_cols[idx]];
                        acc.lo ^= v.lo; acc.hi ^= v.hi;
                    }
                }
                f128[sys->C[step]] = acc;
            }
        } else {
            for (uint32_t step = 0u; step < p0; ++step) {
                const uint32_t row = static_cast<uint32_t>(sys->O[step]);
                F128 acc{0ULL, 0ULL};
                if (row < pkt_count) {
                    const ColIdx* cs = sys->rx_supp + static_cast<size_t>(row) * 6u;
                    const uint32_t last = (ed6 || cs[5] != col_sentinel<ColIdx>()) ? 5u : 4u;
                    for (uint32_t j = 0u; j < last; ++j) {
                        const F128 v = f128[cs[j]];
                        acc.lo ^= v.lo; acc.hi ^= v.hi;
                    }
                } else {
                    const uint32_t pr  = row - pkt_count;
                    const uint32_t beg = sys->precode_offsets[pr];
                    const uint32_t end = sys->precode_offsets[pr + 1u];
                    for (uint32_t idx = beg; idx + 1u < end; ++idx) {
                        const F128 v = f128[sys->precode_cols[idx]];
                        acc.lo ^= v.lo; acc.hi ^= v.hi;
                    }
                }
                f128[sys->C[step]] = acc;
            }
        }

        for (uint32_t m_idx = 0u; m_idx < q; ++m_idx) {
            const uint32_t row = static_cast<uint32_t>(sys->O[p0 + m_idx]);
            F128 acc{0ULL, 0ULL};
            if (row < pkt_count) {
                const ColIdx* cs = sys->rx_supp + static_cast<size_t>(row) * stride;
                if (stride == 5u) {
                    const F128 a0 = f128[cs[0]], a1 = f128[cs[1]], a2 = f128[cs[2]], a3 = f128[cs[3]], a4 = f128[cs[4]];
                    acc = F128{a0.lo ^ a1.lo ^ a2.lo ^ a3.lo ^ a4.lo,
                               a0.hi ^ a1.hi ^ a2.hi ^ a3.hi ^ a4.hi};
                } else {
                    const uint32_t cnt = (ed6 || cs[5] != col_sentinel<ColIdx>()) ? 6u : 5u;
                    for (uint32_t j = 0u; j < cnt; ++j) {
                        const F128 v = f128[cs[j]];
                        acc.lo ^= v.lo; acc.hi ^= v.hi;
                    }
                }
            } else {
                const uint32_t pr  = row - pkt_count;
                const uint32_t beg = sys->precode_offsets[pr];
                const uint32_t end = sys->precode_offsets[pr + 1u];
                for (uint32_t idx = beg; idx < end; ++idx) {
                    const F128 v = f128[sys->precode_cols[idx]];
                    acc.lo ^= v.lo; acc.hi ^= v.hi;
                }
            }
            h_col[m_idx] = acc;
            h_id[m_idx]  = (m_idx < 64u) ? F128{uint64_t{1u} << m_idx, 0ULL}
                                         : F128{0ULL, uint64_t{1u} << (m_idx - 64u)};
        }

        uint64_t piv_lo = 0ULL, piv_hi = 0ULL;
        rank_r = 0u;
        const bool q_le_64 = (q <= 64u);
        for (uint32_t c = 0u; c < u && rank_r < q; ++c) {
            const bool hi_c     = (c >= 64u);
            const uint32_t sh   = c & 63u;
            const uint64_t cbit = uint64_t{1u} << sh;
            uint32_t piv = q;
            for (uint32_t r = rank_r; r < q; ++r) {
                const uint64_t w = hi_c ? h_col[r].hi : h_col[r].lo;
                if ((w & cbit) != 0ULL) {
                    piv = r;
                    break;
                }
            }
            if (piv == q) continue;
            if (piv != rank_r) {
                const F128 tc = h_col[rank_r]; h_col[rank_r] = h_col[piv]; h_col[piv] = tc;
                const F128 ti = h_id[rank_r];  h_id[rank_r]  = h_id[piv];  h_id[piv]  = ti;
            }
            const F128 pc = h_col[rank_r];
            const F128 pi = h_id[rank_r];
            const bool has_lo = (pc.lo != 0ULL);
            if (q_le_64) {
                if (has_lo) {
                    for (uint32_t r = 0u; r < q; ++r) {
                        if (r != rank_r) {
                            const uint64_t w  = hi_c ? h_col[r].hi : h_col[r].lo;
                            const uint64_t mx = 0ULL - ((w >> sh) & 1ULL);
                            h_col[r].lo ^= (pc.lo & mx);
                            h_col[r].hi ^= (pc.hi & mx);
                            h_id[r].lo  ^= (pi.lo & mx);
                        }
                    }
                } else {
                    for (uint32_t r = 0u; r < q; ++r) {
                        if (r != rank_r) {
                            const uint64_t mx = 0ULL - ((h_col[r].hi >> sh) & 1ULL);
                            h_col[r].hi ^= (pc.hi & mx);
                            h_id[r].lo  ^= (pi.lo & mx);
                        }
                    }
                }
            } else if (has_lo) {
                for (uint32_t r = 0u; r < q; ++r) {
                    if (r != rank_r) {
                        const uint64_t w  = hi_c ? h_col[r].hi : h_col[r].lo;
                        const uint64_t mx = 0ULL - ((w >> sh) & 1ULL);
                        h_col[r].lo ^= (pc.lo & mx);
                        h_col[r].hi ^= (pc.hi & mx);
                        h_id[r].lo  ^= (pi.lo & mx);
                        h_id[r].hi  ^= (pi.hi & mx);
                    }
                }
            } else {
                for (uint32_t r = 0u; r < q; ++r) {
                    if (r != rank_r) {
                        const uint64_t mx = 0ULL - ((h_col[r].hi >> sh) & 1ULL);
                        h_col[r].hi ^= (pc.hi & mx);
                        h_id[r].lo  ^= (pi.lo & mx);
                        h_id[r].hi  ^= (pi.hi & mx);
                    }
                }
            }
            sys->piv_cols[rank_r++] = static_cast<uint16_t>(c);
            if (hi_c) piv_hi |= cbit; else piv_lo |= cbit;
        }

        free_f = u - rank_r;
        if (free_f > pm.h) {
            return fail_compile(WirehairV3_NeedMore);
        }
        {
            uint32_t fi = 0u;
            const uint64_t u_lo_mask = (u >= 64u) ? ~uint64_t{0u} : ((uint64_t{1u} << u) - 1ULL);
            uint64_t f_lo = u_lo_mask & ~piv_lo;
            while (f_lo != 0ULL) {
                const uint32_t c = wh3_ctz64(f_lo);
                f_lo &= (f_lo - 1ULL);
                sys->free_cols[fi++] = static_cast<uint16_t>(c);
            }
            if (u > 64u) {
                const uint32_t u_hi = u - 64u;
                const uint64_t u_hi_mask = (u_hi >= 64u) ? ~uint64_t{0u} : ((uint64_t{1u} << u_hi) - 1ULL);
                uint64_t f_hi = u_hi_mask & ~piv_hi;
                while (f_hi != 0ULL) {
                    const uint32_t c = wh3_ctz64(f_hi);
                    f_hi &= (f_hi - 1ULL);
                    sys->free_cols[fi++] = static_cast<uint16_t>(64u + c);
                }
            }
        }

        const uint32_t r_blk   = (rank_r + 7u) / 8u;
        const uint32_t q_chk   = q - rank_r;
        const uint32_t chk_blk = (q_chk + 7u) / 8u;
        const uint32_t f_blk   = (free_f + 7u) / 8u;
        sys->rank_r  = rank_r;
        sys->free_f  = free_f;
        sys->q_chk   = q_chk;
        sys->r_blk   = r_blk;
        sys->chk_blk = chk_blk;
        sys->f_blk   = f_blk;

        const size_t y_panel_words =
            (static_cast<size_t>(r_blk) * f_blk > 0u) ? (static_cast<size_t>(r_blk) * f_blk) : 1u;
        // S4-OPT-04: Pack directly in-place over dead `f128` at `after_prefix_mark` whenever `[after_prefix_mark, after_f_mark)` fits!
        const size_t qy_aligned_b = wh3_align_up_64(q_panel_words * sizeof(uint64_t)) +
                                    wh3_align_up_64(y_panel_words * sizeof(uint64_t));
        const bool direct_qy = (after_f_mark >= after_prefix_mark) && ((after_f_mark - after_prefix_mark) >= qy_aligned_b);
        if (direct_qy) {
            arena->rewind(after_prefix_mark);
        }
        uint64_t* Q_tmp = arena->alloc<uint64_t>(q_panel_words);
        uint64_t* Y_tmp = arena->alloc<uint64_t>(y_panel_words);
        if (Q_tmp == nullptr || Y_tmp == nullptr) {
            return fail_compile(WirehairV3_BufferTooSmall);
        }
        Q_tmp[0] = 0ULL;
        Y_tmp[0] = 0ULL;
        const uint64_t q_lo_mask = (q >= 64u) ? ~uint64_t{0u} : ((uint64_t{1u} << q) - 1ULL);
        const uint64_t q_hi_mask = (q <= 64u) ? 0ULL : (((q - 64u) >= 64u) ? ~uint64_t{0u} : ((uint64_t{1u} << (q - 64u)) - 1ULL));
        const uint32_t q_blk_lo  = (q_blk < 8u) ? q_blk : 8u;
        const uint32_t q_blk_hi  = (q_blk > 8u) ? (q_blk - 8u) : 0u;

        uint64_t* Q_top_tmp = Q_tmp;
        uint64_t* Q_bot_tmp = Q_tmp + static_cast<size_t>(r_blk) * q_blk;
        for (uint32_t bi = 0u; bi < r_blk; ++bi) {
            const uint32_t r_base = bi * 8u;
            const uint32_t r_lim  = (r_base + 8u <= rank_r) ? 8u : (rank_r - r_base);
            uint64_t blk[8];
            for (uint32_t ri = 0u; ri < 8u; ++ri) {
                blk[7u - ri] = (ri < r_lim) ? (h_id[r_base + ri].lo & q_lo_mask) : 0ULL;
            }
            transpose_8x8_bytes_u64(blk);
            for (uint32_t bj = 0u; bj < q_blk_lo; ++bj) {
                Q_top_tmp[static_cast<size_t>(bi) * q_blk + bj] = blk[bj];
            }
            if (q_blk_hi > 0u) {
                for (uint32_t ri = 0u; ri < 8u; ++ri) {
                    blk[7u - ri] = (ri < r_lim) ? (h_id[r_base + ri].hi & q_hi_mask) : 0ULL;
                }
                transpose_8x8_bytes_u64(blk);
                for (uint32_t bj = 0u; bj < q_blk_hi; ++bj) {
                    Q_top_tmp[static_cast<size_t>(bi) * q_blk + 8u + bj] = blk[bj];
                }
            }
        }
        for (uint32_t bi = 0u; bi < chk_blk; ++bi) {
            const uint32_t r_base = bi * 8u;
            const uint32_t r_lim  = (r_base + 8u <= q_chk) ? 8u : (q_chk - r_base);
            uint64_t blk[8];
            for (uint32_t ri = 0u; ri < 8u; ++ri) {
                blk[7u - ri] = (ri < r_lim) ? (h_id[rank_r + r_base + ri].lo & q_lo_mask) : 0ULL;
            }
            transpose_8x8_bytes_u64(blk);
            for (uint32_t bj = 0u; bj < q_blk_lo; ++bj) {
                Q_bot_tmp[static_cast<size_t>(bi) * q_blk + bj] = blk[bj];
            }
            if (q_blk_hi > 0u) {
                for (uint32_t ri = 0u; ri < 8u; ++ri) {
                    blk[7u - ri] = (ri < r_lim) ? (h_id[rank_r + r_base + ri].hi & q_hi_mask) : 0ULL;
                }
                transpose_8x8_bytes_u64(blk);
                for (uint32_t bj = 0u; bj < q_blk_hi; ++bj) {
                    Q_bot_tmp[static_cast<size_t>(bi) * q_blk + 8u + bj] = blk[bj];
                }
            }
        }
        for (uint32_t bi = 0u; bi < r_blk; ++bi) {
            const uint32_t r_base = bi * 8u;
            const uint32_t r_lim  = (r_base + 8u <= rank_r) ? 8u : (rank_r - r_base);
            uint64_t blk[8];
            for (uint32_t ri = 0u; ri < 8u; ++ri) {
                uint64_t yr = 0ULL;
                if (ri < r_lim) {
                    const F128 hc = h_col[r_base + ri];
                    for (uint32_t fc = 0u; fc < free_f; ++fc) {
                        const uint32_t col_c = sys->free_cols[fc];
                        const uint64_t bit = (col_c < 64u) ? ((hc.lo >> col_c) & 1ULL)
                                                           : ((hc.hi >> (col_c - 64u)) & 1ULL);
                        yr |= (bit << fc);
                    }
                }
                blk[7u - ri] = yr;
            }
            transpose_8x8_bytes_u64(blk);
            for (uint32_t bj = 0u; bj < f_blk; ++bj) {
                Y_tmp[static_cast<size_t>(bi) * f_blk + bj] = blk[bj];
            }
        }

        if (direct_qy) {
            Q_all_panels  = Q_tmp;
            sys->Y_panels = Y_tmp;
        } else {
            arena->rewind(after_prefix_mark);
            Q_all_panels = arena->alloc<uint64_t>(q_panel_words);
            if (Q_all_panels == nullptr) {
                return fail_compile(WirehairV3_BufferTooSmall);
            }
            std::memmove(Q_all_panels, Q_tmp, q_panel_words * sizeof(uint64_t));
            sys->Y_panels = arena->alloc<uint64_t>(y_panel_words);
            if (sys->Y_panels == nullptr) {
                return fail_compile(WirehairV3_BufferTooSmall);
            }
            std::memmove(sys->Y_panels, Y_tmp, y_panel_words * sizeof(uint64_t));
        }
        sys->Q_top_panels = Q_all_panels;
        sys->Q_bot_panels = Q_all_panels + static_cast<size_t>(r_blk) * q_blk;
    } else if (q > 0u && u > 0u && u <= 192u && q <= 192u) {
        // C-BUG-01 + P2-OPT-08: Fast 3-word (192-bit) SWAR RREF + 8x8 panel packer for K <= 1,024 (+0 B stack, 0 M4RI table overhead!)
        struct alignas(32) F192 {
            uint64_t w0, w1, w2, pad;
            void operator^=(const F192& rhs) noexcept {
                w0 ^= rhs.w0; w1 ^= rhs.w1; w2 ^= rhs.w2; pad ^= rhs.pad;
            }
        };
        static_assert(sizeof(F192) == 32u);
        F192* f192 = arena->alloc<F192>(n);
        const size_t after_f_mark = arena->mark();
        F192* h_col = arena->alloc<F192>(q);
        F192* h_id  = arena->alloc<F192>(q);
        if (f192 == nullptr || h_col == nullptr || h_id == nullptr) {
            return fail_compile(WirehairV3_BufferTooSmall);
        }
        const ColIdx* C_inact = sys->C + p0;
        for (uint32_t i = 0u; i < u; ++i) {
            f192[C_inact[i]] = (i < 64u)
                ? F192{uint64_t{1u} << i, 0ULL, 0ULL, 0ULL}
                : ((i < 128u)
                    ? F192{0ULL, uint64_t{1u} << (i - 64u), 0ULL, 0ULL}
                    : F192{0ULL, 0ULL, uint64_t{1u} << (i - 128u), 0ULL});
        }
        const bool ed6 = has_exact_deg6_rule(pm);
        if (stride == 5u) {
            for (uint32_t step = 0u; step < p0; ++step) {
                const uint32_t row = static_cast<uint32_t>(sys->O[step]);
                F192 acc{0ULL, 0ULL, 0ULL, 0ULL};
                if (row < pkt_count) {
                    const ColIdx* cs = sys->rx_supp + static_cast<size_t>(row) * 5u;
                    const F192 a0 = f192[cs[0]], a1 = f192[cs[1]], a2 = f192[cs[2]], a3 = f192[cs[3]];
                    acc = F192{a0.w0 ^ a1.w0 ^ a2.w0 ^ a3.w0,
                               a0.w1 ^ a1.w1 ^ a2.w1 ^ a3.w1,
                               a0.w2 ^ a1.w2 ^ a2.w2 ^ a3.w2, 0ULL};
                } else {
                    const uint32_t pr  = row - pkt_count;
                    const uint32_t beg = sys->precode_offsets[pr];
                    const uint32_t end = sys->precode_offsets[pr + 1u];
                    for (uint32_t idx = beg; idx + 1u < end; ++idx) {
                        const F192 v = f192[sys->precode_cols[idx]];
                        acc.w0 ^= v.w0; acc.w1 ^= v.w1; acc.w2 ^= v.w2;
                    }
                }
                f192[sys->C[step]] = acc;
            }
        } else {
            for (uint32_t step = 0u; step < p0; ++step) {
                const uint32_t row = static_cast<uint32_t>(sys->O[step]);
                F192 acc{0ULL, 0ULL, 0ULL, 0ULL};
                if (row < pkt_count) {
                    const ColIdx* cs = sys->rx_supp + static_cast<size_t>(row) * 6u;
                    const uint32_t last = (ed6 || cs[5] != col_sentinel<ColIdx>()) ? 5u : 4u;
                    for (uint32_t j = 0u; j < last; ++j) {
                        const F192 v = f192[cs[j]];
                        acc.w0 ^= v.w0; acc.w1 ^= v.w1; acc.w2 ^= v.w2;
                    }
                } else {
                    const uint32_t pr  = row - pkt_count;
                    const uint32_t beg = sys->precode_offsets[pr];
                    const uint32_t end = sys->precode_offsets[pr + 1u];
                    for (uint32_t idx = beg; idx + 1u < end; ++idx) {
                        const F192 v = f192[sys->precode_cols[idx]];
                        acc.w0 ^= v.w0; acc.w1 ^= v.w1; acc.w2 ^= v.w2;
                    }
                }
                f192[sys->C[step]] = acc;
            }
        }

        for (uint32_t m_idx = 0u; m_idx < q; ++m_idx) {
            const uint32_t row = static_cast<uint32_t>(sys->O[p0 + m_idx]);
            F192 acc{0ULL, 0ULL, 0ULL, 0ULL};
            if (row < pkt_count) {
                const ColIdx* cs = sys->rx_supp + static_cast<size_t>(row) * stride;
                if (stride == 5u) {
                    const F192 a0 = f192[cs[0]], a1 = f192[cs[1]], a2 = f192[cs[2]], a3 = f192[cs[3]], a4 = f192[cs[4]];
                    acc = F192{a0.w0 ^ a1.w0 ^ a2.w0 ^ a3.w0 ^ a4.w0,
                               a0.w1 ^ a1.w1 ^ a2.w1 ^ a3.w1 ^ a4.w1,
                               a0.w2 ^ a1.w2 ^ a2.w2 ^ a3.w2 ^ a4.w2, 0ULL};
                } else {
                    const uint32_t cnt = (ed6 || cs[5] != col_sentinel<ColIdx>()) ? 6u : 5u;
                    for (uint32_t j = 0u; j < cnt; ++j) {
                        const F192 v = f192[cs[j]];
                        acc.w0 ^= v.w0; acc.w1 ^= v.w1; acc.w2 ^= v.w2;
                    }
                }
            } else {
                const uint32_t pr  = row - pkt_count;
                const uint32_t beg = sys->precode_offsets[pr];
                const uint32_t end = sys->precode_offsets[pr + 1u];
                for (uint32_t idx = beg; idx < end; ++idx) {
                    const F192 v = f192[sys->precode_cols[idx]];
                    acc.w0 ^= v.w0; acc.w1 ^= v.w1; acc.w2 ^= v.w2;
                }
            }
            h_col[m_idx] = acc;
            h_id[m_idx]  = (m_idx < 64u)
                ? F192{uint64_t{1u} << m_idx, 0ULL, 0ULL, 0ULL}
                : ((m_idx < 128u)
                    ? F192{0ULL, uint64_t{1u} << (m_idx - 64u), 0ULL, 0ULL}
                    : F192{0ULL, 0ULL, uint64_t{1u} << (m_idx - 128u), 0ULL});
        }

        uint64_t piv_w0 = 0ULL, piv_w1 = 0ULL, piv_w2 = 0ULL;
        rank_r = 0u;
        auto get_word3 = [](const F192& v, uint32_t wi) noexcept -> uint64_t {
            return (wi == 0u) ? v.w0 : ((wi == 1u) ? v.w1 : v.w2);
        };
        for (uint32_t c = 0u; c < u && rank_r < q; ++c) {
            const uint32_t cw   = c >> 6u;
            const uint32_t sh   = c & 63u;
            const uint64_t cbit = uint64_t{1u} << sh;
            uint32_t piv = q;
            for (uint32_t r = rank_r; r < q; ++r) {
                if ((get_word3(h_col[r], cw) & cbit) != 0ULL) {
                    piv = r;
                    break;
                }
            }
            if (piv == q) continue;
            if (piv != rank_r) {
                const F192 tc = h_col[rank_r]; h_col[rank_r] = h_col[piv]; h_col[piv] = tc;
                const F192 ti = h_id[rank_r];  h_id[rank_r]  = h_id[piv];  h_id[piv]  = ti;
            }
            const F192 pc = h_col[rank_r];
            const F192 pi = h_id[rank_r];
            for (uint32_t r = 0u; r < q; ++r) {
                if (r != rank_r && (get_word3(h_col[r], cw) & cbit)) {
                    h_col[r] ^= pc;
                    h_id[r] ^= pi;
                }
            }
            sys->piv_cols[rank_r++] = static_cast<uint16_t>(c);
            if (cw == 0u) piv_w0 |= cbit;
            else if (cw == 1u) piv_w1 |= cbit;
            else piv_w2 |= cbit;
        }

        free_f = u - rank_r;
        if (free_f > pm.h) {
            return fail_compile(WirehairV3_NeedMore);
        }
        {
            uint32_t fi = 0u;
            const uint64_t m0 = (u >= 64u) ? ~uint64_t{0u} : ((uint64_t{1u} << u) - 1ULL);
            uint64_t f0 = m0 & ~piv_w0;
            while (f0 != 0ULL) {
                const uint32_t c = wh3_ctz64(f0);
                f0 &= (f0 - 1ULL);
                sys->free_cols[fi++] = static_cast<uint16_t>(c);
            }
            if (u > 64u) {
                const uint32_t rem1 = u - 64u;
                const uint64_t m1 = (rem1 >= 64u) ? ~uint64_t{0u} : ((uint64_t{1u} << rem1) - 1ULL);
                uint64_t f1 = m1 & ~piv_w1;
                while (f1 != 0ULL) {
                    const uint32_t c = wh3_ctz64(f1);
                    f1 &= (f1 - 1ULL);
                    sys->free_cols[fi++] = static_cast<uint16_t>(64u + c);
                }
            }
            if (u > 128u) {
                const uint32_t rem2 = u - 128u;
                const uint64_t m2 = (rem2 >= 64u) ? ~uint64_t{0u} : ((uint64_t{1u} << rem2) - 1ULL);
                uint64_t f2 = m2 & ~piv_w2;
                while (f2 != 0ULL) {
                    const uint32_t c = wh3_ctz64(f2);
                    f2 &= (f2 - 1ULL);
                    sys->free_cols[fi++] = static_cast<uint16_t>(128u + c);
                }
            }
        }

        const uint32_t r_blk   = (rank_r + 7u) / 8u;
        const uint32_t q_chk   = q - rank_r;
        const uint32_t chk_blk = (q_chk + 7u) / 8u;
        const uint32_t f_blk   = (free_f + 7u) / 8u;
        sys->rank_r  = rank_r;
        sys->free_f  = free_f;
        sys->q_chk   = q_chk;
        sys->r_blk   = r_blk;
        sys->chk_blk = chk_blk;
        sys->f_blk   = f_blk;

        const size_t y_panel_words =
            (static_cast<size_t>(r_blk) * f_blk > 0u) ? (static_cast<size_t>(r_blk) * f_blk) : 1u;
        const size_t qy_aligned_b = wh3_align_up_64(q_panel_words * sizeof(uint64_t)) +
                                    wh3_align_up_64(y_panel_words * sizeof(uint64_t));
        const bool direct_qy = (after_f_mark >= after_prefix_mark) && ((after_f_mark - after_prefix_mark) >= qy_aligned_b);
        if (direct_qy) {
            arena->rewind(after_prefix_mark);
        }
        uint64_t* Q_tmp = arena->alloc<uint64_t>(q_panel_words);
        uint64_t* Y_tmp = arena->alloc<uint64_t>(y_panel_words);
        if (Q_tmp == nullptr || Y_tmp == nullptr) {
            return fail_compile(WirehairV3_BufferTooSmall);
        }
        Q_tmp[0] = 0ULL;
        Y_tmp[0] = 0ULL;

        const uint64_t q_m0 = (q >= 64u) ? ~uint64_t{0u} : ((uint64_t{1u} << q) - 1ULL);
        const uint64_t q_m1 = (q <= 64u) ? 0ULL : (((q - 64u) >= 64u) ? ~uint64_t{0u} : ((uint64_t{1u} << (q - 64u)) - 1ULL));
        const uint64_t q_m2 = (q <= 128u) ? 0ULL : (((q - 128u) >= 64u) ? ~uint64_t{0u} : ((uint64_t{1u} << (q - 128u)) - 1ULL));
        const uint32_t q_b0 = (q_blk < 8u) ? q_blk : 8u;
        const uint32_t q_b1 = (q_blk > 8u) ? ((q_blk - 8u < 8u) ? (q_blk - 8u) : 8u) : 0u;
        const uint32_t q_b2 = (q_blk > 16u) ? (q_blk - 16u) : 0u;

        auto pack_q_rows_192 = [&](uint64_t* dst_panel, uint32_t row_off, uint32_t row_cnt, uint32_t n_row_blk) noexcept {
            for (uint32_t bi = 0u; bi < n_row_blk; ++bi) {
                const uint32_t r_base = bi * 8u;
                const uint32_t r_lim  = (r_base + 8u <= row_cnt) ? 8u : (row_cnt - r_base);
                uint64_t blk[8];
                for (uint32_t ri = 0u; ri < 8u; ++ri) {
                    blk[7u - ri] = (ri < r_lim) ? (h_id[row_off + r_base + ri].w0 & q_m0) : 0ULL;
                }
                transpose_8x8_bytes_u64(blk);
                for (uint32_t bj = 0u; bj < q_b0; ++bj) {
                    dst_panel[static_cast<size_t>(bi) * q_blk + bj] = blk[bj];
                }
                if (q_b1 > 0u) {
                    for (uint32_t ri = 0u; ri < 8u; ++ri) {
                        blk[7u - ri] = (ri < r_lim) ? (h_id[row_off + r_base + ri].w1 & q_m1) : 0ULL;
                    }
                    transpose_8x8_bytes_u64(blk);
                    for (uint32_t bj = 0u; bj < q_b1; ++bj) {
                        dst_panel[static_cast<size_t>(bi) * q_blk + 8u + bj] = blk[bj];
                    }
                }
                if (q_b2 > 0u) {
                    for (uint32_t ri = 0u; ri < 8u; ++ri) {
                        blk[7u - ri] = (ri < r_lim) ? (h_id[row_off + r_base + ri].w2 & q_m2) : 0ULL;
                    }
                    transpose_8x8_bytes_u64(blk);
                    for (uint32_t bj = 0u; bj < q_b2; ++bj) {
                        dst_panel[static_cast<size_t>(bi) * q_blk + 16u + bj] = blk[bj];
                    }
                }
            }
        };
        pack_q_rows_192(Q_tmp, 0u, rank_r, r_blk);
        pack_q_rows_192(Q_tmp + static_cast<size_t>(r_blk) * q_blk, rank_r, q_chk, chk_blk);

        for (uint32_t bi = 0u; bi < r_blk; ++bi) {
            const uint32_t r_base = bi * 8u;
            const uint32_t r_lim  = (r_base + 8u <= rank_r) ? 8u : (rank_r - r_base);
            uint64_t blk[8];
            for (uint32_t ri = 0u; ri < 8u; ++ri) {
                uint64_t yr = 0ULL;
                if (ri < r_lim) {
                    const F192 hc = h_col[r_base + ri];
                    for (uint32_t fc = 0u; fc < free_f; ++fc) {
                        const uint32_t col_c = sys->free_cols[fc];
                        const uint64_t bit = (col_c < 64u)
                            ? ((hc.w0 >> col_c) & 1ULL)
                            : ((col_c < 128u)
                                ? ((hc.w1 >> (col_c - 64u)) & 1ULL)
                                : ((hc.w2 >> (col_c - 128u)) & 1ULL));
                        yr |= (bit << fc);
                    }
                }
                blk[7u - ri] = yr;
            }
            transpose_8x8_bytes_u64(blk);
            for (uint32_t bj = 0u; bj < f_blk; ++bj) {
                Y_tmp[static_cast<size_t>(bi) * f_blk + bj] = blk[bj];
            }
        }

        if (direct_qy) {
            Q_all_panels  = Q_tmp;
            sys->Y_panels = Y_tmp;
        } else {
            arena->rewind(after_prefix_mark);
            Q_all_panels = arena->alloc<uint64_t>(q_panel_words);
            if (Q_all_panels == nullptr) {
                return fail_compile(WirehairV3_BufferTooSmall);
            }
            std::memmove(Q_all_panels, Q_tmp, q_panel_words * sizeof(uint64_t));
            sys->Y_panels = arena->alloc<uint64_t>(y_panel_words);
            if (sys->Y_panels == nullptr) {
                return fail_compile(WirehairV3_BufferTooSmall);
            }
            std::memmove(sys->Y_panels, Y_tmp, y_panel_words * sizeof(uint64_t));
        }
        sys->Q_top_panels = Q_all_panels;
        sys->Q_bot_panels = Q_all_panels + static_cast<size_t>(r_blk) * q_blk;
    } else if (q > 0u && u > 0u) {
        const uint32_t u_words   = (u + 63u) / 64u;
        const uint32_t q_words   = (q + 63u) / 64u;
        const uint32_t row_words = u_words + q_words;
        uint32_t max_sw          = choose_symbolic_slab_words(pm.n, u_words);

        uint64_t* H_aug = arena->alloc<uint64_t>(static_cast<size_t>(q) * row_words);
        const size_t after_h_mark = arena->mark();
        uint64_t* F_slab = nullptr;
        if (H_aug != nullptr) {
            // P2A-P1-10: Fall back `8 -> 4 -> 2 -> 1` slab words cleanly on low slack!
            while (max_sw >= 1u) {
                F_slab = arena->alloc<uint64_t>(static_cast<size_t>(n) * max_sw);
                if (F_slab != nullptr) break;
                arena->rewind(after_h_mark);
                if (max_sw == 1u) break;
                max_sw >>= 1u;
            }
        }
        if (H_aug == nullptr || F_slab == nullptr) {
            return fail_compile(WirehairV3_BufferTooSmall);
        }

        std::memset(H_aug, 0, static_cast<size_t>(q) * row_words * sizeof(uint64_t));
        const Wh3SparseStripPlanT<ColIdx> sym_plan = make_strip_plan<ColIdx>(pm, *sys);

        for (uint32_t w0 = 0u; w0 < u_words;) {
            const uint32_t rem = u_words - w0;
            const uint32_t lim = (rem < max_sw) ? rem : max_sw;
            const uint32_t sw  = (lim >= 8u) ? 8u : ((lim >= 4u) ? 4u : ((lim >= 2u) ? 2u : 1u));
            const ColIdx* C_inact = sys->C + p0;
            for (uint32_t i = 0u; i < u; ++i) {
                uint64_t* dst = F_slab + static_cast<size_t>(C_inact[i]) * sw;
                for (uint32_t w = 0u; w < sw; ++w) dst[w] = 0u;
            }
            const uint32_t bit_lo = w0 * 64u;
            const uint32_t bit_hi = ((w0 + sw) * 64u < u) ? ((w0 + sw) * 64u) : u;
            for (uint32_t i = bit_lo; i < bit_hi; ++i) {
                const uint32_t col = static_cast<uint32_t>(C_inact[i]);
                F_slab[static_cast<size_t>(col) * sw + ((i >> 6u) - w0)] = uint64_t{1u} << (i & 63u);
            }
            if constexpr (sizeof(ColIdx) == 2u) {
                kt.symbolic_f_and_h_u16(
                    reinterpret_cast<const Wh3SparseStripPlanU16*>(&sym_plan),
                    F_slab, H_aug, w0, sw, u_words, row_words);
            } else {
                kt.symbolic_f_and_h_u32(
                    reinterpret_cast<const Wh3SparseStripPlanU32*>(&sym_plan),
                    F_slab, H_aug, w0, sw, u_words, row_words);
            }
            w0 += sw;
        }

        arena->rewind(after_h_mark);

        const size_t need_piv = wh3_align_up_64(u);
        const size_t need_256 = wh3_align_up_64(size_t{256u} * row_words * sizeof(uint64_t)) + need_piv;
        const size_t need_128 = wh3_align_up_64(size_t{128u} * row_words * sizeof(uint64_t)) + need_piv;
        const size_t need_64  = wh3_align_up_64(size_t{64u}  * row_words * sizeof(uint64_t)) + need_piv;
        // P2-OPT-06a: Dimension-aware M4RI Gray-table cap (`64` when `q <= 256`, `128` when `q <= 512`, `256` above)!
        const uint32_t max_tbl_dim = (q <= 256u) ? 64u : ((q <= 512u) ? 128u : 256u);
        uint32_t tbl_entries = 16u;
        if (max_tbl_dim >= 256u && arena->remaining() >= need_256) {
            tbl_entries = 256u;
        } else if (max_tbl_dim >= 128u && arena->remaining() >= need_128) {
            tbl_entries = 128u;
        } else if (max_tbl_dim >= 64u && arena->remaining() >= need_64) {
            tbl_entries = 64u;
        }
        uint64_t* m4ri_tbl = arena->alloc<uint64_t>(static_cast<size_t>(tbl_entries) * row_words);
        uint8_t*  is_piv   = arena->alloc<uint8_t>(u);
        if (m4ri_tbl == nullptr || is_piv == nullptr) {
            return fail_compile(WirehairV3_BufferTooSmall);
        }
        std::memset(is_piv, 0, u);
        rank_r = kt.m4ri_rref(H_aug, m4ri_tbl, tbl_entries, is_piv, sys->piv_cols, q, u, row_words);

        free_f = u - rank_r;
        if (free_f > pm.h) {
            return fail_compile(WirehairV3_NeedMore);
        }

        uint32_t fi = 0u;
        for (uint32_t c = 0u; c < u; ++c) {
            if (is_piv[c] == 0u) {
                sys->free_cols[fi++] = static_cast<uint16_t>(c);
            }
        }

        arena->rewind(after_h_mark);

        const uint32_t r_blk   = (rank_r + 7u) / 8u;
        const uint32_t q_chk   = q - rank_r;
        const uint32_t chk_blk = (q_chk + 7u) / 8u;
        const uint32_t f_blk   = (free_f + 7u) / 8u;
        sys->rank_r  = rank_r;
        sys->free_f  = free_f;
        sys->q_chk   = q_chk;
        sys->r_blk   = r_blk;
        sys->chk_blk = chk_blk;
        sys->f_blk   = f_blk;

        const size_t y_panel_words =
            (static_cast<size_t>(r_blk) * f_blk > 0u) ? (static_cast<size_t>(r_blk) * f_blk) : 1u;
        uint64_t* Q_tmp = arena->alloc<uint64_t>(q_panel_words);
        uint64_t* Y_tmp = arena->alloc<uint64_t>(y_panel_words);
        if (Q_tmp == nullptr || Y_tmp == nullptr) {
            return fail_compile(WirehairV3_BufferTooSmall);
        }
        Q_tmp[0] = 0ULL;
        Y_tmp[0] = 0ULL;

        uint64_t* Q_top_tmp = Q_tmp;
        uint64_t* Q_bot_tmp = Q_tmp + static_cast<size_t>(r_blk) * q_blk;
        for (uint32_t bi = 0u; bi < r_blk; ++bi) {
            for (uint32_t bj = 0u; bj < q_blk; ++bj) {
                Q_top_tmp[static_cast<size_t>(bi) * q_blk + bj] =
                    pack_8x8_gfni_block_aligned(H_aug, row_words, rank_r, q, bi, bj, u_words);
            }
        }
        for (uint32_t bi = 0u; bi < chk_blk; ++bi) {
            for (uint32_t bj = 0u; bj < q_blk; ++bj) {
                Q_bot_tmp[static_cast<size_t>(bi) * q_blk + bj] =
                    pack_8x8_gfni_block_aligned(H_aug + static_cast<size_t>(rank_r) * row_words,
                                                row_words, q_chk, q, bi, bj, u_words);
            }
        }
        for (uint32_t bi = 0u; bi < r_blk; ++bi) {
            for (uint32_t bj = 0u; bj < f_blk; ++bj) {
                uint64_t mat = 0ULL;
                for (uint32_t ri = 0u; ri < 8u; ++ri) {
                    const uint32_t row = bi * 8u + ri;
                    if (row >= rank_r) break;
                    const uint64_t* hr = H_aug + static_cast<size_t>(row) * row_words;
                    uint8_t mask = 0u;
                    for (uint32_t cj = 0u; cj < 8u; ++cj) {
                        const uint32_t fc = bj * 8u + cj;
                        if (fc >= free_f) break;
                        const uint32_t orig_c = sys->free_cols[fc];
                        if (((hr[orig_c >> 6u] >> (orig_c & 63u)) & 1ULL) != 0ULL) {
                            mask = static_cast<uint8_t>(mask | (uint8_t{1u} << cj));
                        }
                    }
                    mat |= static_cast<uint64_t>(mask) << ((7u - ri) * 8u);
                }
                Y_tmp[static_cast<size_t>(bi) * f_blk + bj] = mat;
            }
        }

        arena->rewind(after_prefix_mark);
        Q_all_panels = arena->alloc<uint64_t>(q_panel_words);
        if (Q_all_panels == nullptr) {
            return fail_compile(WirehairV3_BufferTooSmall);
        }
        std::memmove(Q_all_panels, Q_tmp, q_panel_words * sizeof(uint64_t));

        sys->Y_panels = arena->alloc<uint64_t>(y_panel_words);
        if (sys->Y_panels == nullptr) {
            return fail_compile(WirehairV3_BufferTooSmall);
        }
        std::memmove(sys->Y_panels, Y_tmp, y_panel_words * sizeof(uint64_t));

        sys->Q_top_panels = Q_all_panels;
        sys->Q_bot_panels = Q_all_panels + static_cast<size_t>(r_blk) * q_blk;
    } else {
        if (u > pm.h) {
            return fail_compile(WirehairV3_NeedMore);
        }
        sys->rank_r  = 0u;
        sys->free_f  = u;
        sys->q_chk   = q;
        sys->r_blk   = 0u;
        sys->chk_blk = (q + 7u) / 8u;
        sys->f_blk   = (u + 7u) / 8u;

        Q_all_panels  = arena->alloc<uint64_t>(q_panel_words);
        sys->Y_panels = arena->alloc<uint64_t>(1u);
        if (Q_all_panels == nullptr || sys->Y_panels == nullptr) {
            return fail_compile(WirehairV3_BufferTooSmall);
        }
        Q_all_panels[0]   = 0ULL;
        sys->Y_panels[0]  = 0ULL;
        sys->Q_top_panels = Q_all_panels;
        sys->Q_bot_panels = Q_all_panels;
        for (uint32_t bi = 0u; bi < sys->chk_blk; ++bi) {
            for (uint32_t bj = 0u; bj < q_blk; ++bj) {
                uint64_t mat = 0ULL;
                if (bi == bj) {
                    for (uint32_t ri = 0u; ri < 8u; ++ri) {
                        if (bi * 8u + ri < q) {
                            mat |= static_cast<uint64_t>(uint8_t{1u} << ri) << ((7u - ri) * 8u);
                        }
                    }
                }
                sys->Q_bot_panels[static_cast<size_t>(bi) * q_blk + bj] = mat;
            }
        }
        for (uint32_t c = 0u; c < u; ++c) {
            sys->free_cols[c] = static_cast<uint16_t>(c);
        }
    }

    // Phase 3: Persistent Panels + Reverse 2*h-Bit Tag Prop + h-Row Krylov Pencil Schedule
    const uint32_t h_blk  = (pm.h + 7u) / 8u;
    const uint32_t h2_blk = 2u * h_blk;
    sys->pencil        = arena->alloc<Wh3PencilSchedule>(1u);
    sys->pencil_panels = arena->alloc<Wh3PencilGfniPanels>(1u);
    sys->orig_A        = arena->alloc<uint64_t>(pm.h);
    sys->orig_B        = arena->alloc<uint64_t>(pm.h);
    sys->U_p_panels    = arena->alloc<uint64_t>((sys->r_blk > 0u) ? (static_cast<size_t>(h2_blk) * sys->r_blk) : 1u);
    sys->R_panels      = arena->alloc<uint64_t>(static_cast<size_t>(h2_blk) * m3_blk);
    if (sys->pencil == nullptr || sys->pencil_panels == nullptr ||
        sys->orig_A == nullptr || sys->orig_B == nullptr ||
        sys->U_p_panels == nullptr || sys->R_panels == nullptr) {
        return fail_compile(WirehairV3_BufferTooSmall);
    }
    // BUG-02: Zero-init `valid` immediately before `make_strip_plan` reads `sys->pencil_panels->valid`!
    sys->pencil->valid        = 0u;
    sys->pencil_panels->valid = 0u;

    for (uint32_t bj = 0u; bj < m3_blk; ++bj) {
        const uint32_t b_base = bj * 8u;
        const uint32_t b_lim  = (b_base + 8u <= m3) ? 8u : (m3 - b_base);
        uint64_t col_a[8];
        uint64_t col_b[8];
        for (uint32_t cj = 0u; cj < 8u; ++cj) {
            col_a[cj] = (cj < b_lim) ? tag_R_tail[b_base + cj].a : 0ULL;
            col_b[cj] = (cj < b_lim) ? tag_R_tail[b_base + cj].b : 0ULL;
        }
        transpose_8x8_bytes_u64(col_a);
        transpose_8x8_bytes_u64(col_b);
        for (uint32_t bi = 0u; bi < h_blk; ++bi) {
            sys->R_panels[static_cast<size_t>(bi) * m3_blk + bj]         = pack_8x8_gfni_from_col_bytes(col_a[bi]);
            sys->R_panels[static_cast<size_t>(bi + h_blk) * m3_blk + bj] = pack_8x8_gfni_from_col_bytes(col_b[bi]);
        }
    }

    {
        const size_t mark_tt = arena->mark();
        Wh3Tag96* TT     = arena->alloc<Wh3Tag96>(n);
        Wh3Tag96* TT_piv = (sys->rank_r > 0u) ? arena->alloc<Wh3Tag96>(sys->rank_r) : nullptr;
        if (TT == nullptr || (sys->rank_r > 0u && TT_piv == nullptr)) {
            return fail_compile(WirehairV3_BufferTooSmall);
        }
        const Wh3SparseStripPlanT<ColIdx> tag_plan = make_strip_plan<ColIdx>(pm, *sys);
        if constexpr (sizeof(ColIdx) == 2u) {
            kt.reverse_tag_prop_96_u16(
                reinterpret_cast<const Wh3SparseStripPlanU16*>(&tag_plan), tag_R_tail, TT);
        } else {
            kt.reverse_tag_prop_96_u32(
                reinterpret_cast<const Wh3SparseStripPlanU32*>(&tag_plan), tag_R_tail, TT);
        }

        for (uint32_t i = 0u; i < sys->rank_r; ++i) {
            TT_piv[i] = TT[sys->C[p0 + sys->piv_cols[i]]];
        }

        for (uint32_t bj = 0u; bj < sys->r_blk; ++bj) {
            const uint32_t p_base = bj * 8u;
            const uint32_t p_lim  = (p_base + 8u <= sys->rank_r) ? 8u : (sys->rank_r - p_base);
            uint64_t col_a[8];
            uint64_t col_b[8];
            for (uint32_t cj = 0u; cj < 8u; ++cj) {
                col_a[cj] = (cj < p_lim) ? TT_piv[p_base + cj].a : 0ULL;
                col_b[cj] = (cj < p_lim) ? TT_piv[p_base + cj].b : 0ULL;
            }
            transpose_8x8_bytes_u64(col_a);
            transpose_8x8_bytes_u64(col_b);
            for (uint32_t bi = 0u; bi < h_blk; ++bi) {
                sys->U_p_panels[static_cast<size_t>(bi) * sys->r_blk + bj] =
                    pack_8x8_gfni_from_col_bytes(col_a[bi]);
                sys->U_p_panels[static_cast<size_t>(bi + h_blk) * sys->r_blk + bj] =
                    pack_8x8_gfni_from_col_bytes(col_b[bi]);
            }
        }

        uint64_t pen_a[64]{};
        uint64_t pen_b[64]{};
        for (uint32_t c = 0u; c < sys->free_f; ++c) {
            const Wh3Tag96& t = TT[sys->C[p0 + sys->free_cols[c]]];
            pen_a[c] = t.a;
            pen_b[c] = t.b;
        }
        // WH3-OPT-1: Branchless 4-bit nibble LUT (512 B on stack) for `pen ^= TT_piv * Y_panels`
        // when `rank_r >= 32 && free_f >= 16` (eliminates ~67,000 coin-flip ctz branches at 262K!).
        const uint32_t f_blk = sys->f_blk;
        if (sys->rank_r >= 32u && sys->free_f >= 16u) {
            Wh3Tag96 lut_lo[16];
            Wh3Tag96 lut_hi[16];
            for (uint32_t bi = 0u; bi < sys->r_blk; ++bi) {
                const uint32_t r_base = bi * 8u;
                const uint32_t r_lim  = (r_base + 8u <= sys->rank_r) ? 8u : (sys->rank_r - r_base);
                const uint64_t* y_row = sys->Y_panels + static_cast<size_t>(bi) * f_blk;
                lut_lo[0] = {0ULL, 0ULL};
                lut_hi[0] = {0ULL, 0ULL};
                const uint32_t lim_lo = (r_lim < 4u) ? r_lim : 4u;
                for (uint32_t b = 0u; b < lim_lo; ++b) {
                    const uint32_t base = 1u << b;
                    const Wh3Tag96 tv   = TT_piv[r_base + b];
                    for (uint32_t m = 0u; m < base; ++m) {
                        lut_lo[base | m] = {lut_lo[m].a ^ tv.a, lut_lo[m].b ^ tv.b};
                    }
                }
                for (uint32_t m = (1u << lim_lo); m < 16u; ++m) lut_lo[m] = lut_lo[m & ((1u << lim_lo) - 1u)];
                const uint32_t lim_hi = (r_lim > 4u) ? (r_lim - 4u) : 0u;
                for (uint32_t b = 0u; b < lim_hi; ++b) {
                    const uint32_t base = 1u << b;
                    const Wh3Tag96 tv   = TT_piv[r_base + 4u + b];
                    for (uint32_t m = 0u; m < base; ++m) {
                        lut_hi[base | m] = {lut_hi[m].a ^ tv.a, lut_hi[m].b ^ tv.b};
                    }
                }
                for (uint32_t m = (1u << lim_hi); m < 16u; ++m) lut_hi[m] = lut_hi[m & ((1u << lim_hi) - 1u)];

                for (uint32_t bj = 0u; bj < f_blk; ++bj) {
                    const uint64_t mat = y_row[bj];
                    if (mat == 0ULL) continue;
                    const uint64_t col_masks = unpack_8x8_col_bytes_from_gfni(mat);
                    const uint32_t c_base    = bj * 8u;
                    for (uint32_t cj = 0u; cj < 8u; ++cj) {
                        const uint32_t cmask = static_cast<uint32_t>((col_masks >> (cj * 8u)) & 0xFFu);
                        const Wh3Tag96& lo   = lut_lo[cmask & 0xFu];
                        const Wh3Tag96& hi   = lut_hi[cmask >> 4u];
                        pen_a[c_base + cj] ^= (lo.a ^ hi.a);
                        pen_b[c_base + cj] ^= (lo.b ^ hi.b);
                    }
                }
            }
        } else {
            for (uint32_t bi = 0u; bi < sys->r_blk; ++bi) {
                const uint32_t r_base  = bi * 8u;
                const uint32_t r_lim   = (r_base + 8u <= sys->rank_r) ? 8u : (sys->rank_r - r_base);
                const uint64_t* y_row  = sys->Y_panels + static_cast<size_t>(bi) * f_blk;
                for (uint32_t bj = 0u; bj < f_blk; ++bj) {
                    const uint64_t mat = y_row[bj];
                    if (mat == 0ULL) continue;
                    const uint32_t c_base = bj * 8u;
                    for (uint32_t ri = 0u; ri < r_lim; ++ri) {
                        uint32_t rmask = static_cast<uint32_t>((mat >> ((7u - ri) * 8u)) & 0xFFu);
                        if (rmask == 0u) continue;
                        const uint64_t ta = TT_piv[r_base + ri].a;
                        const uint64_t tb = TT_piv[r_base + ri].b;
                        while (rmask != 0u) {
                            const uint32_t cj = wh3_ctz64(rmask);
                            rmask &= (rmask - 1u);
                            pen_a[c_base + cj] ^= ta;
                            pen_b[c_base + cj] ^= tb;
                        }
                    }
                }
            }
        }
        arena->rewind(mark_tt);

        uint64_t pen_a_rows[64];
        uint64_t pen_b_rows[64];
        if (pm.h <= 32u) {
            for (uint32_t i = 0u; i < 32u; ++i) {
                pen_a_rows[i] = pen_a[i];
                pen_b_rows[i] = pen_b[i];
            }
            wh3_transpose_32x32_u64(pen_a_rows);
            wh3_transpose_32x32_u64(pen_b_rows);
        } else {
            for (uint32_t i = 0u; i < 64u; ++i) {
                pen_a_rows[i] = pen_a[i];
                pen_b_rows[i] = pen_b[i];
            }
            wh3_transpose_64x64_local(pen_a_rows);
            wh3_transpose_64x64_local(pen_b_rows);
        }
        for (uint32_t r = 0u; r < pm.h; ++r) {
            sys->orig_A[r] = pen_a_rows[r];
            sys->orig_B[r] = pen_b_rows[r];
        }

        // tag_R_tail is no longer needed — restore full arena->cap!
        arena->cap = saved_arena_cap;

        if (!compile_pencil_schedule(sys->orig_A, sys->orig_B, pm.h, sys->free_f, kt, sys->pencil, pen_a, pen_b)) {
            return fail_compile(WirehairV3_NeedMore);
        }
    }
    pack_pencil_gfni_panels(*sys->pencil, sys->orig_A, sys->orig_B, kt.isa_id, sys->pencil_panels);

    // Step 9: Reindex d_stripe into sequential pivot order [0..p0-1] + build deg-5 or exact-deg-6 pivot tape
    const bool exact_deg6 = has_exact_deg6_rule(pm);
    if (pkt_count > 0u) {
        uint32_t* piv_runs_persist = nullptr;
        uint32_t n_piv_pkt = 0u;
        if (stride == 5u || exact_deg6) {
            for (uint32_t step = 0u; step < p0; ++step) {
                if (static_cast<uint32_t>(sys->O[step]) < pkt_count) ++n_piv_pkt;
            }
            const uint32_t num_runs = (p0 - n_piv_pkt) + 1u;
            piv_runs_persist = arena->alloc<uint32_t>(num_runs);
            if (piv_runs_persist == nullptr) return fail_compile(WirehairV3_BufferTooSmall);
        }

        const size_t mark_ord = arena->mark();
        ColIdx*  col_to_slot  = arena->alloc<ColIdx>(n);
        uint8_t* tmp_tc       = arena->alloc<uint8_t>(static_cast<size_t>(p0) * 3u);
        if (col_to_slot == nullptr || tmp_tc == nullptr) {
            return fail_compile(WirehairV3_BufferTooSmall);
        }

        for (uint32_t step = 0u; step < p0; ++step) {
            const size_t c = static_cast<size_t>(sys->C[step]);
            col_to_slot[c] = static_cast<ColIdx>(step);
            tmp_tc[static_cast<size_t>(step) * 3u + 0u] = sys->tag_coords_3[c * 3u + 0u];
            tmp_tc[static_cast<size_t>(step) * 3u + 1u] = sys->tag_coords_3[c * 3u + 1u];
            tmp_tc[static_cast<size_t>(step) * 3u + 2u] = sys->tag_coords_3[c * 3u + 2u];
        }
        for (uint32_t i = 0u; i < sys->rank_r; ++i) {
            col_to_slot[sys->C[p0 + sys->piv_cols[i]]] = static_cast<ColIdx>(p0 + i);
        }
        for (uint32_t c = 0u; c < sys->free_f; ++c) {
            col_to_slot[sys->C[p0 + sys->free_cols[c]]] = static_cast<ColIdx>(p0 + sys->rank_r + c);
        }
        std::memcpy(sys->tag_coords_3, tmp_tc, static_cast<size_t>(p0) * 3u);

        const uint32_t pre_nnz_all = sys->precode_offsets[pm.s];
        for (uint32_t idx = 0u; idx < pre_nnz_all; ++idx) {
            sys->precode_cols[idx] = col_to_slot[sys->precode_cols[idx]];
        }

        const size_t rx_supp_base_off = static_cast<size_t>(
            reinterpret_cast<uint8_t*>(sys->rx_supp) - arena->base);
        if (stride == 5u) {
            const size_t cap_elems   = static_cast<size_t>(pkt_count) * 5u;
            ColIdx* tmp_rx           = arena->alloc<ColIdx>(cap_elems);
            if (tmp_rx != nullptr) {
                std::memcpy(tmp_rx, sys->rx_supp, cap_elems * sizeof(ColIdx));
                bool built_packed_lo = false;
                if constexpr (sizeof(ColIdx) == 4u) {
                    if (pm.n <= 65536u || (!is_encoder && pm.k <= 60000u)) {
                        // P0-10: Place 4B-aligned res5_cols first, followed by 2B-aligned piv4_lo16
                        // (exact 16-bit 8 B/pivot when pm.n <= 65536; +1B piv4_hi4 9 B/pivot when 65536 < pm.n <= 131072,
                        // keeping K <= 60,000 1T RAM <= 1.0896x!).
                        ColIdx* r5 = sys->rx_supp;
                        for (uint32_t m_idx = 0u; m_idx < q; ++m_idx) {
                            const uint32_t row = static_cast<uint32_t>(sys->O[p0 + m_idx]);
                            if (row < pkt_count) {
                                const ColIdx* src = tmp_rx + static_cast<size_t>(row) * 5u;
                                r5[0] = col_to_slot[src[0]];
                                r5[1] = col_to_slot[src[1]];
                                r5[2] = col_to_slot[src[2]];
                                r5[3] = col_to_slot[src[3]];
                                r5[4] = col_to_slot[src[4]];
                                r5 += 5u;
                            }
                        }
                        uint16_t* p4_lo_base = start_trivial_array<uint16_t>(
                            reinterpret_cast<uint8_t*>(r5), static_cast<size_t>(n_piv_pkt) * 4u);
                        const bool need_hi = (pm.n > 65536u);
                        uint8_t* p4_hi_base = need_hi
                            ? start_trivial_array<uint8_t>(
                                reinterpret_cast<uint8_t*>(p4_lo_base + static_cast<size_t>(n_piv_pkt) * 4u),
                                static_cast<size_t>(n_piv_pkt))
                            : nullptr;
                        uint16_t* p4_lo   = p4_lo_base;
                        uint8_t*  p4_hi   = p4_hi_base;
                        uint32_t  run_idx = 0u;
                        uint32_t  cur_run = 0u;
                        for (uint32_t step = 0u; step < p0; ++step) {
                            const uint32_t row = static_cast<uint32_t>(sys->O[step]);
                            if (row < pkt_count) {
                                const ColIdx* src = tmp_rx + static_cast<size_t>(row) * 5u;
                                const uint32_t s0 = col_to_slot[src[0]];
                                const uint32_t s1 = col_to_slot[src[1]];
                                const uint32_t s2 = col_to_slot[src[2]];
                                const uint32_t s3 = col_to_slot[src[3]];
                                p4_lo[0] = static_cast<uint16_t>(s0);
                                p4_lo[1] = static_cast<uint16_t>(s1);
                                p4_lo[2] = static_cast<uint16_t>(s2);
                                p4_lo[3] = static_cast<uint16_t>(s3);
                                p4_lo += 4u;
                                if (need_hi) {
                                    *p4_hi++ = static_cast<uint8_t>(
                                        ((s0 >> 16u) & 1u) |
                                        (((s1 >> 16u) & 1u) << 1u) |
                                        (((s2 >> 16u) & 1u) << 2u) |
                                        (((s3 >> 16u) & 1u) << 3u));
                                }
                                ++cur_run;
                            } else {
                                piv_runs_persist[run_idx++] = cur_run;
                                cur_run = 0u;
                            }
                        }
                        piv_runs_persist[run_idx++] = cur_run;
                        sys->piv4_cols    = nullptr;
                        sys->piv4_lo16    = p4_lo_base;
                        sys->piv4_hi4     = p4_hi_base;
                        sys->res5_cols    = sys->rx_supp;
                        sys->piv_run_lens = piv_runs_persist;
                        sys->num_piv_runs = run_idx;
                        const uint8_t* end_ptr = need_hi
                            ? p4_hi
                            : reinterpret_cast<const uint8_t*>(p4_lo);
                        const size_t used_bytes = static_cast<size_t>(
                            end_ptr - reinterpret_cast<const uint8_t*>(sys->rx_supp));
                        sys->compact_dst_off = wh3_align_up_64(rx_supp_base_off + used_bytes);
                        built_packed_lo = true;
                    }
                }
                if (!built_packed_lo) {
                    ColIdx* piv4_base = sys->rx_supp;
                    ColIdx* res5_base = piv4_base + static_cast<size_t>(n_piv_pkt) * 4u;
                    ColIdx* p4        = piv4_base;
                    uint32_t run_idx  = 0u;
                    uint32_t cur_run  = 0u;
                    if (sizeof(ColIdx) == 2u && partition_schur_y) [[unlikely]] {
                        for (uint32_t step = 0u; step < p0; ++step) {
                            const uint32_t row = static_cast<uint32_t>(sys->O[step]);
                            if (row < pkt_count) {
                                const ColIdx* src = tmp_rx + static_cast<size_t>(row) * 5u;
                                const ColIdx raw4[4] = {
                                    col_to_slot[src[0]], col_to_slot[src[1]],
                                    col_to_slot[src[2]], col_to_slot[src[3]]
                                };
                                uint32_t pos = 0u;
                                for (uint32_t k = 0u; k < 4u; ++k) {
                                    if (static_cast<uint32_t>(raw4[k]) < p0) p4[pos++] = raw4[k];
                                }
                                for (uint32_t k = 0u; k < 4u; ++k) {
                                    if (static_cast<uint32_t>(raw4[k]) >= p0) p4[pos++] = raw4[k];
                                }
                                p4 += 4u;
                                ++cur_run;
                            } else {
                                piv_runs_persist[run_idx++] = cur_run;
                                cur_run = 0u;
                            }
                        }
                    } else {
                        for (uint32_t step = 0u; step < p0; ++step) {
                            const uint32_t row = static_cast<uint32_t>(sys->O[step]);
                            if (row < pkt_count) {
                                const ColIdx* src = tmp_rx + static_cast<size_t>(row) * 5u;
                                p4[0] = col_to_slot[src[0]];
                                p4[1] = col_to_slot[src[1]];
                                p4[2] = col_to_slot[src[2]];
                                p4[3] = col_to_slot[src[3]];
                                p4 += 4u;
                                ++cur_run;
                            } else {
                                piv_runs_persist[run_idx++] = cur_run;
                                cur_run = 0u;
                            }
                        }
                    }
                    piv_runs_persist[run_idx++] = cur_run;

                    ColIdx* r5 = res5_base;
                    for (uint32_t m_idx = 0u; m_idx < q; ++m_idx) {
                        const uint32_t row = static_cast<uint32_t>(sys->O[p0 + m_idx]);
                        if (row < pkt_count) {
                            const ColIdx* src = tmp_rx + static_cast<size_t>(row) * 5u;
                            r5[0] = col_to_slot[src[0]];
                            r5[1] = col_to_slot[src[1]];
                            r5[2] = col_to_slot[src[2]];
                            r5[3] = col_to_slot[src[3]];
                            r5[4] = col_to_slot[src[4]];
                            r5 += 5u;
                        }
                    }
                    sys->piv4_cols       = piv4_base;
                    sys->res5_cols       = res5_base;
                    sys->piv_run_lens    = piv_runs_persist;
                    sys->num_piv_runs    = run_idx;
                    const size_t used_elems = static_cast<size_t>(r5 - piv4_base);
                    sys->compact_dst_off = wh3_align_up_64(rx_supp_base_off + used_elems * sizeof(ColIdx));
                }
            } else {
                for (size_t i = 0u; i < cap_elems; ++i) {
                    sys->rx_supp[i] = col_to_slot[sys->rx_supp[i]];
                }
            }
        } else {
            // WH3-OPT-DEG6: Pack sequential piv5_cols + res6_cols tape across all K <= 1024!
            const size_t cap_elems = static_cast<size_t>(pkt_count) * 6u;
            ColIdx* tmp_rx         = arena->alloc<ColIdx>(cap_elems);
            if (tmp_rx != nullptr) {
                std::memcpy(tmp_rx, sys->rx_supp, cap_elems * sizeof(ColIdx));
                ColIdx* piv5_base = sys->rx_supp;
                ColIdx* res6_base = piv5_base + static_cast<size_t>(n_piv_pkt) * 5u;
                ColIdx* p5        = piv5_base;
                uint32_t run_idx  = 0u;
                uint32_t cur_run  = 0u;
                if (sizeof(ColIdx) == 2u && partition_schur_y) [[unlikely]] {
                    for (uint32_t step = 0u; step < p0; ++step) {
                        const uint32_t row = static_cast<uint32_t>(sys->O[step]);
                        if (row < pkt_count) {
                            const ColIdx* src = tmp_rx + static_cast<size_t>(row) * 6u;
                            const ColIdx raw5[5] = {
                                col_to_slot[src[0]], col_to_slot[src[1]], col_to_slot[src[2]],
                                col_to_slot[src[3]], col_to_slot[src[4]]
                            };
                            uint32_t pos = 0u;
                            for (uint32_t k = 0u; k < 5u; ++k) {
                                if (static_cast<uint32_t>(raw5[k]) < p0) p5[pos++] = raw5[k];
                            }
                            for (uint32_t k = 0u; k < 5u; ++k) {
                                if (static_cast<uint32_t>(raw5[k]) >= p0) p5[pos++] = raw5[k];
                            }
                            p5 += 5u;
                            ++cur_run;
                        } else {
                            piv_runs_persist[run_idx++] = cur_run;
                            cur_run = 0u;
                        }
                    }
                } else {
                    for (uint32_t step = 0u; step < p0; ++step) {
                        const uint32_t row = static_cast<uint32_t>(sys->O[step]);
                        if (row < pkt_count) {
                            const ColIdx* src = tmp_rx + static_cast<size_t>(row) * 6u;
                            p5[0] = col_to_slot[src[0]];
                            p5[1] = col_to_slot[src[1]];
                            p5[2] = col_to_slot[src[2]];
                            p5[3] = col_to_slot[src[3]];
                            p5[4] = col_to_slot[src[4]];
                            p5 += 5u;
                            ++cur_run;
                        } else {
                            piv_runs_persist[run_idx++] = cur_run;
                            cur_run = 0u;
                        }
                    }
                }
                piv_runs_persist[run_idx++] = cur_run;

                ColIdx* r6 = res6_base;
                for (uint32_t m_idx = 0u; m_idx < q; ++m_idx) {
                    const uint32_t row = static_cast<uint32_t>(sys->O[p0 + m_idx]);
                    if (row < pkt_count) {
                        const ColIdx* src = tmp_rx + static_cast<size_t>(row) * 6u;
                        r6[0] = col_to_slot[src[0]];
                        r6[1] = col_to_slot[src[1]];
                        r6[2] = col_to_slot[src[2]];
                        r6[3] = col_to_slot[src[3]];
                        r6[4] = col_to_slot[src[4]];
                        r6[5] = col_to_slot[src[5]];
                        r6 += 6u;
                    }
                }
                sys->piv5_cols       = piv5_base;
                sys->res6_cols       = res6_base;
                sys->piv_run_lens    = piv_runs_persist;
                sys->num_piv_runs    = run_idx;
                const size_t used_elems = static_cast<size_t>(r6 - piv5_base);
                sys->compact_dst_off = wh3_align_up_64(rx_supp_base_off + used_elems * sizeof(ColIdx));
            } else {
                for (size_t i = 0u; i < cap_elems; ++i) {
                    sys->rx_supp[i] = col_to_slot[sys->rx_supp[i]];
                }
            }
        }

        std::memcpy(sys->C, col_to_slot, n * sizeof(ColIdx));
        sys->reindexed_d_stripe = 1u;
        arena->rewind(mark_ord);
    }
    if (is_encoder && (sys->has_piv4_tape() || sys->piv5_cols != nullptr) && pkt_count > 0u) {
        ColIdx* pkt_perm = arena->alloc<ColIdx>(pkt_count);
        if (pkt_perm != nullptr) {
            uint32_t seq_pkt = 0u;
            const uint32_t total_rows = p0 + q;
            for (uint32_t idx = 0u; idx < total_rows; ++idx) {
                const uint32_t row = static_cast<uint32_t>(sys->O[idx]);
                if (row < pkt_count) {
                    pkt_perm[seq_pkt] = static_cast<ColIdx>(row);
                    sys->O[idx]       = static_cast<ColIdx>(seq_pkt);
                    ++seq_pkt;
                }
            }
            sys->pkt_row_perm = pkt_perm;
        }
    }

#if defined(WH3_COMPILED_WASM_SIMD128)
    if (kt.isa_id == WirehairV3Isa_WASM_SIMD128) {
        const uint32_t wasm_lim = is_encoder ? 256u : 128u;
        if (comp_k_lim > wasm_lim) comp_k_lim = wasm_lim;
    }
#endif
    // OPT-02: Whenever `K <= comp_k_lim` (encoder: up to 1,024 on cached plans or wide S; decoder: 256 or 64 by strip/ISA),
    // precompute 64b/256b SWAR composed RHS GFNI panels `(composed_W_panels, composed_Z_panels)` before `panels_end_off`!
    // P2A-P1-09: Require `(sys->piv5_cols != nullptr || sys->piv4_cols != nullptr)` so packet pivots are always folded!
    if (pm.k <= comp_k_lim && pkt_count <= comp_k_lim && sys->q_chk == 0u && sys->reindexed_d_stripe != 0u &&
        (sys->piv5_cols != nullptr || sys->has_piv4_tape()) &&
        sys->r_blk <= 16u && h2_blk <= 12u) {
        const bool want_par_mt = (pkt_count > 256u && opt_exec != nullptr &&
                                  opt_exec->parallel_for != nullptr && opt_exec->max_workers > 1u);
        const uint32_t k_blk   = (pkt_count + 7u) / 8u;
        const size_t   w_words = (sys->r_blk > 0u) ? (static_cast<size_t>(sys->r_blk) * k_blk) : 1u;
        const size_t   z_words = static_cast<size_t>(h2_blk) * k_blk;
        const size_t   tail_reserve = is_encoder
            ? (wh3_align_up_64(static_cast<size_t>(pm.k) * sizeof(const uint8_t*)) + 128u)
            : 128u;
        const size_t   panels_b   = wh3_align_up_64(w_words * sizeof(uint64_t)) +
                                    wh3_align_up_64(z_words * sizeof(uint64_t));
        const size_t   comp_need  = panels_b + tail_reserve;
        const uint32_t nw_seq     = choose_composed_nw_swar(pkt_count, false);
        const size_t   seq_scr    = composed_swar_slab_scratch_bytes_nw<ColIdx>(pm, *sys, nw_seq);
        const uint32_t par_l2     = choose_composed_log2_nw_swar(pkt_count, true);
        const uint32_t nw_par     = 1u << par_l2;
        const size_t   par_scr_1  = composed_swar_slab_scratch_bytes_nw<ColIdx>(pm, *sys, nw_par);
        const uint32_t par_shift  = 6u + par_l2;
        const uint32_t par_span   = 1u << par_shift;
        const uint32_t par_slabs  = (pkt_count + par_span - 1u) >> par_shift;
        const bool     can_par_mt = want_par_mt && par_slabs > 1u && par_slabs <= 16u &&
                                    arena->remaining() >= panels_b + static_cast<size_t>(par_slabs) * par_scr_1;
        if (arena->remaining() >= comp_need && (can_par_mt || arena->remaining() >= panels_b + seq_scr)) {
            const size_t mark_comp = arena->mark();
            uint64_t* comp_W = arena->alloc<uint64_t>(w_words);
            uint64_t* comp_Z = arena->alloc<uint64_t>(z_words);
            if (comp_W != nullptr && comp_Z != nullptr) {
                comp_W[0] = 0ULL;
                const size_t mark_swar = arena->mark();
                bool built = false;
                if (can_par_mt) {
                    uint8_t* pscr = arena->alloc<uint8_t>(static_cast<size_t>(par_slabs) * par_scr_1);
                    if (pscr != nullptr) {
                        uint8_t ok_flags[16]{};
                        ComposedSlabParCtx<ColIdx> pctx{
                            &pm, sys, comp_W, comp_Z, pscr, par_scr_1, nw_par, par_span, ok_flags
                        };
                        opt_exec->parallel_for(opt_exec->exec_ctx, par_slabs, &composed_slab_par_worker<ColIdx>, &pctx);
                        built = true;
                        for (uint32_t si = 0u; si < par_slabs; ++si) {
                            if (ok_flags[si] == 0u) built = false;
                        }
                    }
                } else {
                    uint8_t* slab_scr = arena->alloc<uint8_t>(seq_scr);
                    built = (slab_scr != nullptr);
                    const uint32_t slab_span = nw_seq * 64u;
                    for (uint32_t pkt_base = 0u; built && pkt_base < pkt_count; pkt_base += slab_span) {
                        built = build_composed_rhs_slab<ColIdx>(
                            pm, *sys, nw_seq, pkt_base, comp_W, comp_Z, slab_scr, seq_scr);
                    }
                }
                arena->rewind(mark_swar);
                if (built) {
                    sys->composed_W_panels = comp_W;
                    sys->composed_Z_panels = comp_Z;
                } else {
                    arena->rewind(mark_comp);
                }
            } else {
                arena->rewind(mark_comp);
            }
        }
    }
    sys->panels_end_off = arena->mark();

    // OPT-05 + C-M2: Precompute compact `{composed_ZW or R, Y, pencil}_lut32` for non-GFNI SIMD ISAs (+0 B RAM!).
    if (is_encoder && allow_lut32 && isa_wants_panel_lut32(kt.isa_id)) {
        const bool use_comp_lut = (sys->composed_Z_panels != nullptr);
        const size_t k_blk_lut  = (static_cast<size_t>(sys->pkt_count) + 7u) / 8u;
        const size_t cz_cells   = use_comp_lut ? (static_cast<size_t>(h2_blk) * k_blk_lut) : 0u;
        const size_t cw_cells   = use_comp_lut ? (static_cast<size_t>(sys->r_blk) * k_blk_lut) : 0u;
        const size_t r_cells    = use_comp_lut ? (cz_cells + cw_cells) : (static_cast<size_t>(h2_blk) * m3_blk);
        const size_t y_cells    = static_cast<size_t>(sys->r_blk) * sys->f_blk;
        const bool sq_bij       = (sys->pencil != nullptr) &&
                                  (static_cast<uint32_t>(sys->pencil->core_dim) + sys->pencil->num_rec == pm.h) &&
                                  (sys->pencil->f_cols == pm.h);
        const size_t p_cells    = (sys->pencil_panels != nullptr && sys->pencil_panels->valid != 0u)
            ? (sq_bij ? (2u * size_t{36u}) : (4u * size_t{36u}))
            : 0u;
        const size_t tot_lut    = wh3_align_up_64(r_cells * 32u) +
                                  ((y_cells > 0u) ? wh3_align_up_64(y_cells * 32u) : 0u) +
                                  ((p_cells > 0u) ? wh3_align_up_64(p_cells * 32u) : 0u);
        const size_t enc_tail   = wh3_align_up_64(static_cast<size_t>(pm.k) * sizeof(const uint8_t*)) + 128u;
        if (tot_lut <= 65536u && arena->remaining() >= tot_lut + enc_tail) {
            uint8_t* r_lut = arena->alloc<uint8_t>(r_cells * 32u);
            uint8_t* y_lut = (y_cells > 0u) ? arena->alloc<uint8_t>(y_cells * 32u) : nullptr;
            uint8_t* p_lut = (p_cells > 0u) ? arena->alloc<uint8_t>(p_cells * 32u) : nullptr;
            if (r_lut != nullptr && (y_cells == 0u || y_lut != nullptr) && (p_cells == 0u || p_lut != nullptr)) {
                if (use_comp_lut) {
                    pack_gfni_panel_to_lut32(sys->composed_Z_panels, cz_cells, r_lut);
                    if (cw_cells > 0u) {
                        pack_gfni_panel_to_lut32(sys->composed_W_panels, cw_cells, r_lut + cz_cells * 32u);
                    }
                } else {
                    pack_gfni_panel_to_lut32(sys->R_panels, r_cells, r_lut);
                }
                sys->R_lut32 = r_lut;
                if (y_lut != nullptr) {
                    pack_gfni_panel_to_lut32(sys->Y_panels, y_cells, y_lut);
                    sys->Y_lut32 = y_lut;
                }
                if (p_lut != nullptr) {
                    const size_t l_act = static_cast<size_t>(sys->pencil_panels->m_blk) * sys->pencil_panels->h_blk;
                    const size_t w_act = static_cast<size_t>(sys->pencil_panels->f_blk) * sys->pencil_panels->m_blk;
                    pack_gfni_panel_to_lut32(sys->pencil_panels->L_core_gfni, l_act, p_lut +    0u);
                    pack_gfni_panel_to_lut32(sys->pencil_panels->W_core_gfni, w_act, p_lut + 1152u);
                    if (!sq_bij) {
                        const size_t ab_act = static_cast<size_t>(sys->pencil_panels->h_blk) * sys->pencil_panels->f_blk;
                        pack_gfni_panel_to_lut32(sys->pencil_panels->orig_A_gfni, ab_act, p_lut + 2304u);
                        pack_gfni_panel_to_lut32(sys->pencil_panels->orig_B_gfni, ab_act, p_lut + 3456u);
                    }
                    sys->pencil_lut32 = p_lut;
                }
            }
        }
    }
    sys->pad0[0] = (sizeof(ColIdx) == 2u && partition_schur_y && sys->reindexed_d_stripe != 0u)
        ? WH3_STRIP_FLAG_PART_P0
        : 0u;
    sys->sys_end_off = arena->mark();

    *out_sys = sys;
    return WirehairV3_Success;
}

template <typename ColIdx>
void compact_decoder_sys_after_c2s(CompiledSystemT<ColIdx>* sys, Wh3BumpArena* arena) noexcept {
    if (sys->reindexed_d_stripe == 0u) return;
    if (sys->panels_beg_off <= sys->compact_dst_off || sys->panels_end_off <= sys->panels_beg_off) return;
    const size_t delta        = sys->panels_beg_off - sys->compact_dst_off;
    const size_t panels_bytes = sys->panels_end_off - sys->panels_beg_off;
    uint8_t* old_beg = arena->base + sys->panels_beg_off;
    uint8_t* old_end = arena->base + sys->panels_end_off;
    std::memmove(arena->base + sys->compact_dst_off, old_beg, panels_bytes);

    auto rebase = [&](auto*& p) noexcept {
        if (p == nullptr) return;
        uint8_t* raw = reinterpret_cast<uint8_t*>(p);
        if (raw >= old_beg && raw < old_end) {
            using PtrT = std::remove_reference_t<decltype(p)>;
            p = reinterpret_cast<PtrT>(raw - delta);
        }
    };
    rebase(sys->Q_bot_panels);
    rebase(sys->Q_top_panels);
    rebase(sys->Y_panels);
    rebase(sys->U_p_panels);
    rebase(sys->R_panels);
    rebase(sys->pencil);
    rebase(sys->pencil_panels);
    rebase(sys->orig_A);
    rebase(sys->orig_B);
    rebase(sys->piv_run_lens);
    rebase(sys->pkt_row_perm);
    rebase(sys->composed_W_panels);
    rebase(sys->composed_Z_panels);
    rebase(sys->R_lut32);
    rebase(sys->Y_lut32);
    rebase(sys->pencil_lut32);
    rebase(sys->sys_supp);

    sys->C              = nullptr;
    sys->piv_cols       = nullptr;
    sys->free_cols      = nullptr;
    sys->panels_beg_off = sys->compact_dst_off;
    sys->panels_end_off = sys->compact_dst_off + panels_bytes;
    arena->rewind(sys->panels_end_off);
}

// OPT-01: Zero-SipHash O(K) systematic row support cache for K <= 1,024 (+0 B arena growth!).
// Reconstructs c2s-remapped systematic supports [0..K-1] directly from the already-compacted
// pivot/residual tapes inside existing post-compile `plan_ws` slack.
template <typename ColIdx>
void populate_encoder_sys_supp_cache(const Wh3PcParams& pm,
                                     CompiledSystemT<ColIdx>* sys,
                                     Wh3BumpArena* arena,
                                     size_t min_post_reserve) noexcept {
    if constexpr (sizeof(ColIdx) != 2u) {
        (void)pm; (void)sys; (void)arena; (void)min_post_reserve;
        return;
    } else {
    if (sys == nullptr || sys->sys_supp != nullptr) return;
    const uint32_t K = sys->pkt_count;
    if (K == 0u || K > 1024u || K != pm.k) return;
    const uint32_t deg = pm.rule.max_supp_deg;
    if (deg != 6u) return;

    // If Step 9 left `sys->rx_supp` uncompacted (already c2s-remapped in place), alias it at +0 B!
    if (sys->piv5_cols == nullptr && !sys->has_piv4_tape() && sys->rx_supp != nullptr) {
        sys->sys_supp = sys->rx_supp;
        return;
    }
    if (sys->reindexed_d_stripe == 0u) return;

    const size_t elems  = static_cast<size_t>(K) * deg;
    const size_t need_b = wh3_align_up_64(elems * sizeof(ColIdx));
    const size_t sys_end64 = wh3_align_up_64(sys->sys_end_off);
    if (sys_end64 > arena->cap || arena->cap - sys_end64 < need_b + min_post_reserve) {
        return;
    }
    arena->rewind(sys_end64);
    ColIdx* dst = arena->alloc<ColIdx>(elems);
    if (dst == nullptr) return;

    const ColIdx* perm = sys->pkt_row_perm;
    const uint32_t p0  = sys->p0;
    const uint32_t q   = sys->q;
    if (deg == 6u && sys->piv5_cols != nullptr && sys->res6_cols != nullptr) {
        const ColIdx* p5 = sys->piv5_cols;
        for (uint32_t step = 0u; step < p0; ++step) {
            const uint32_t raw_r = static_cast<uint32_t>(sys->O[step]);
            if (raw_r < K) {
                const uint32_t orig_r = (perm != nullptr) ? static_cast<uint32_t>(perm[raw_r]) : raw_r;
                ColIdx* row_dst       = dst + static_cast<size_t>(orig_r) * 6u;
                row_dst[0] = p5[0];
                row_dst[1] = p5[1];
                row_dst[2] = p5[2];
                row_dst[3] = p5[3];
                row_dst[4] = p5[4];
                row_dst[5] = static_cast<ColIdx>(step);
                p5 += 5u;
            }
        }
        const ColIdx* r6 = sys->res6_cols;
        for (uint32_t m_idx = 0u; m_idx < q; ++m_idx) {
            const uint32_t raw_r = static_cast<uint32_t>(sys->O[p0 + m_idx]);
            if (raw_r < K) {
                const uint32_t orig_r = (perm != nullptr) ? static_cast<uint32_t>(perm[raw_r]) : raw_r;
                ColIdx* row_dst       = dst + static_cast<size_t>(orig_r) * 6u;
                row_dst[0] = r6[0];
                row_dst[1] = r6[1];
                row_dst[2] = r6[2];
                row_dst[3] = r6[3];
                row_dst[4] = r6[4];
                row_dst[5] = r6[5];
                r6 += 6u;
            }
        }
        sys->sys_supp    = dst;
        sys->sys_end_off = arena->mark();
    } else {
        arena->rewind(sys_end64);
    }
    }
}

// ============================================================================
// Pure-Binary Wh3U128 S-TAIL Krylov Companion-Chain Lane Solver (t in {7, 9..14})
// ============================================================================

void tail_panel_matvec(Wh3U128* dst,
                       const Wh3U128* src,
                       const uint64_t* gfni_blocks,
                       uint32_t out_blocks,
                       uint32_t in_blocks,
                       bool accumulate) noexcept {
    if (out_blocks == 0u) return;
    if (!accumulate) {
        const size_t total_rows = static_cast<size_t>(out_blocks) * 8u;
        for (size_t r = 0u; r < total_rows; ++r) dst[r] = Wh3U128::zero();
    }
    auto build_nib_lut = [](const Wh3U128* s4, Wh3U128 lut[16]) noexcept {
        lut[0]  = Wh3U128::zero();
        lut[1]  = s4[0];
        lut[2]  = s4[1];
        lut[3]  = s4[0] ^ s4[1];
        lut[4]  = s4[2];
        lut[5]  = lut[1] ^ s4[2];
        lut[6]  = lut[2] ^ s4[2];
        lut[7]  = lut[3] ^ s4[2];
        lut[8]  = s4[3];
        lut[9]  = lut[1] ^ s4[3];
        lut[10] = lut[2] ^ s4[3];
        lut[11] = lut[3] ^ s4[3];
        lut[12] = lut[4] ^ s4[3];
        lut[13] = lut[5] ^ s4[3];
        lut[14] = lut[6] ^ s4[3];
        lut[15] = lut[7] ^ s4[3];
    };
    Wh3U128 lo_lut[16], hi_lut[16];
    for (uint32_t bj = 0u; bj < in_blocks; ++bj) {
        bool any_nonzero = false;
        for (uint32_t bi = 0u; bi < out_blocks; ++bi) {
            if (gfni_blocks[static_cast<size_t>(bi) * in_blocks + bj] != 0ULL) {
                any_nonzero = true;
                break;
            }
        }
        if (!any_nonzero) continue;
        const Wh3U128* sblk = src + static_cast<size_t>(bj) * 8u;
        build_nib_lut(sblk,      lo_lut);
        build_nib_lut(sblk + 4u, hi_lut);
        for (uint32_t bi = 0u; bi < out_blocks; ++bi) {
            const uint64_t mat = gfni_blocks[static_cast<size_t>(bi) * in_blocks + bj];
            if (mat == 0ULL) continue;
            Wh3U128* dblk = dst + static_cast<size_t>(bi) * 8u;
            for (uint32_t ri = 0u; ri < 8u; ++ri) {
                const uint32_t rmask = static_cast<uint32_t>((mat >> ((7u - ri) * 8u)) & 0xFFu);
                dblk[ri] ^= lo_lut[rmask & 0xFu] ^ hi_lut[rmask >> 4u];
            }
        }
    }
}

bool tail_execute_pencil(const Wh3PencilSchedule* sched,
                         const uint64_t* orig_A,
                         const uint64_t* orig_B,
                         const Wh3U128* rhs_h,
                         Wh3U128* out_x_f,
                         Wh3U128* scratch,
                         uint32_t tail_bytes) noexcept {
    if (sched->valid == 0u) return false;
    const uint32_t h       = sched->h_rows;
    const uint32_t f       = sched->f_cols;
    const uint32_t num_rec = sched->num_rec;
    const uint32_t m       = sched->core_dim;
    const uint32_t deg     = tail_bytes * 8u;
    const uint64_t poly    = wh3_tail_low_poly(tail_bytes);

    if (f == 0u) {
        for (uint32_t r = 0u; r < h; ++r) {
            if (!rhs_h[r].is_zero()) return false;
        }
        return true;
    }

    Wh3U128* r_cur = scratch;
    Wh3U128* y_buf = scratch + h;
    std::memcpy(r_cur, rhs_h, static_cast<size_t>(h) * sizeof(Wh3U128));
    std::memset(out_x_f, 0, static_cast<size_t>(f) * sizeof(Wh3U128));

    for (uint32_t k = 0u; k < num_rec; ++k) {
        const Wh3U128 piv_r = r_cur[sched->rec_piv_row[k]];
        uint64_t em = sched->row_map[k];
        while (em != 0ULL) {
            const uint32_t r = wh3_ctz64(em);
            em &= (em - 1ULL);
            r_cur[r] ^= piv_r;
        }
    }

    if (m > 0u) {
        for (uint32_t j = 0u; j < m; ++j) {
            Wh3U128 acc = Wh3U128::zero();
            uint64_t lm = sched->row_map[num_rec + j];
            while (lm != 0ULL) {
                const uint32_t r = wh3_ctz64(lm);
                lm &= (lm - 1ULL);
                acc ^= r_cur[r];
            }
            y_buf[j] = acc;
        }

        uint64_t prev_poly_bits = 0ULL;
        Wh3U128  prev_p_inv     = Wh3U128::zero();
        for (uint32_t ci = sched->num_chains; ci > 0u; --ci) {
            const Wh3KrylovChain& ch = sched->chains[ci - 1u];
            const uint64_t dep_mask  = ch.desc & kMask48;
            const uint32_t start     = static_cast<uint32_t>((ch.desc >> 48u) & 0x3Fu);
            const uint32_t len       = static_cast<uint32_t>((ch.desc >> 54u) & 0x3Fu);

            // Pure-Binary S-TAIL Krylov Theorem:
            // Characteristic polynomial p(X) in GF(2)[X] has degree len <= 48 < 56 <= D,
            // so p(theta_D) == poly_bits != 0 in every irreducible GF(2^D) (D >= 56)!
            const uint64_t low_mask  = (uint64_t{1u} << len) - 1ULL;
            const uint64_t poly_bits = (uint64_t{1u} << len) | ((dep_mask >> start) & low_mask);
            Wh3U128 p_inv = prev_p_inv;
            if (poly_bits != prev_poly_bits) {
                p_inv          = wh3_tail_inv(Wh3U128::from_u64(poly_bits), tail_bytes);
                prev_poly_bits = poly_bits;
                prev_p_inv     = p_inv;
            }

            Wh3U128 tmp0 = y_buf[start + len - 1u];
            for (uint32_t j = len - 1u; j > 0u; --j) {
                tmp0 = wh3_tail_xtime(tmp0, deg, poly) ^ y_buf[start + j - 1u];
            }
            const Wh3U128 tmp1 = wh3_tail_mul(tmp0, p_inv, tail_bytes);

            uint64_t earlier = dep_mask & ((uint64_t{1u} << start) - 1ULL);
            while (earlier != 0ULL) {
                const uint32_t i = wh3_ctz64(earlier);
                earlier &= (earlier - 1ULL);
                y_buf[i] ^= tmp1;
            }

            tmp0 = tmp1;
            for (uint32_t j = len - 1u; j > 0u; --j) {
                Wh3U128 slot_j = y_buf[start + j] ^ wh3_tail_xtime(tmp0, deg, poly);
                if (((dep_mask >> (start + j)) & 1ULL) != 0ULL) {
                    slot_j ^= tmp1;
                }
                y_buf[start + j] = tmp0;
                tmp0 = slot_j;
            }
            y_buf[start] = tmp0;
        }

        for (uint32_t j = 0u; j < m; ++j) {
            Wh3U128& dst = out_x_f[sched->core_col_map[j]];
            uint64_t wm  = sched->col_map[num_rec + j];
            while (wm != 0ULL) {
                const uint32_t c = wh3_ctz64(wm);
                wm &= (wm - 1ULL);
                dst ^= y_buf[c];
            }
        }
    }

    for (uint32_t k = num_rec; k > 0u; --k) {
        const uint32_t step = k - 1u;
        Wh3U128 tmp0 = r_cur[sched->rec_piv_row[step]];
        uint64_t am  = sched->upper_A[step];
        while (am != 0ULL) {
            const uint32_t c = wh3_ctz64(am);
            am &= (am - 1ULL);
            tmp0 ^= out_x_f[c];
        }
        uint64_t bm = sched->upper_B[step];
        if (bm != 0ULL) {
            Wh3U128 tmp1 = Wh3U128::zero();
            while (bm != 0ULL) {
                const uint32_t c = wh3_ctz64(bm);
                bm &= (bm - 1ULL);
                tmp1 ^= out_x_f[c];
            }
            tmp0 ^= wh3_tail_xtime(tmp1, deg, poly);
        }
        uint64_t vm = sched->col_map[step];
        while (vm != 0ULL) {
            const uint32_t c = wh3_ctz64(vm);
            vm &= (vm - 1ULL);
            out_x_f[c] ^= tmp0;
        }
    }

    if (m + num_rec == h && f == h) {
        return true;
    }
    for (uint32_t r = 0u; r < h; ++r) {
        Wh3U128 tmp0 = rhs_h[r];
        uint64_t am  = orig_A[r];
        while (am != 0ULL) {
            const uint32_t c = wh3_ctz64(am);
            am &= (am - 1ULL);
            tmp0 ^= out_x_f[c];
        }
        uint64_t bm = orig_B[r];
        if (bm != 0ULL) {
            Wh3U128 tmp1 = Wh3U128::zero();
            while (bm != 0ULL) {
                const uint32_t c = wh3_ctz64(bm);
                bm &= (bm - 1ULL);
                tmp1 ^= out_x_f[c];
            }
            tmp0 ^= wh3_tail_xtime(tmp1, deg, poly);
        }
        if (!tmp0.is_zero()) return false;
    }
    return true;
}

template <typename ColIdx>
inline void get_strip_plan_row(const Wh3SparseStripPlanT<ColIdx>& plan,
                               uint32_t row,
                               const ColIdx** out_ptr,
                               uint32_t* out_len) noexcept {
    if (row < plan.pkt_count) {
        const ColIdx* p = plan.rx_supp + static_cast<size_t>(row) * plan.max_supp_deg;
        *out_ptr = p;
        if (plan.max_supp_deg == 5u) {
            *out_len = 5u;
        } else {
            *out_len = (p[5] == col_sentinel<ColIdx>()) ? 5u : 6u;
        }
    } else {
        const uint32_t pr  = row - plan.pkt_count;
        const uint32_t beg = plan.pre_offsets[pr];
        const uint32_t end = plan.pre_offsets[pr + 1u];
        *out_ptr = plan.pre_cols + beg;
        *out_len = end - beg;
    }
}

template <typename ColIdx, typename Inputs>
bool solve_tail_lane_impl(const Wh3SparseStripPlanT<ColIdx>* plan,
                          Inputs input_ptrs,
                          size_t tail_off,
                          uint32_t tail_bytes,
                          Wh3U128* d_tail,
                          Wh3U128* w_tail,
                          Wh3U128* stage_tail,
                          Wh3U128* ab_tail) noexcept {
    const uint32_t p0     = plan->p0;
    const uint32_t u      = plan->u;
    const uint32_t q      = plan->q;
    const uint32_t m      = plan->m;
    const uint32_t h      = plan->h;
    const uint32_t h2_blk = plan->h2_blk;
    const uint32_t deg    = tail_bytes * 8u;
    const uint64_t poly   = wh3_tail_low_poly(tail_bytes);
    const bool reidx      = (plan->reindexed_d_stripe != 0u);

    auto load_rhs = [&](uint32_t row) noexcept -> Wh3U128 {
        if (row < plan->pkt_count && input_ptrs[row] != nullptr) {
            return wh3_tail_load(input_ptrs[row] + tail_off, tail_bytes);
        }
        return Wh3U128::zero();
    };

    if (reidx) {
        std::memset(d_tail + p0, 0, static_cast<size_t>(u) * sizeof(Wh3U128));
    } else {
        for (uint32_t i = 0u; i < u; ++i) d_tail[plan->C[p0 + i]] = Wh3U128::zero();
    }

    auto run_pivots = [&]() noexcept {
        if (plan->piv5_cols != nullptr) {
            const ColIdx* p5 = plan->piv5_cols;
            uint32_t step = 0u;
            for (uint32_t run = 0u; run < plan->num_piv_runs; ++run) {
                const uint32_t end_step = step + plan->piv_run_lens[run];
                for (; step < end_step; ++step) {
                    const uint32_t dst_slot = reidx ? step : static_cast<uint32_t>(plan->C[step]);
                    const uint32_t row      = static_cast<uint32_t>(plan->O[step]);
                    d_tail[dst_slot] = load_rhs(row) ^ d_tail[p5[0]] ^ d_tail[p5[1]] ^
                                       d_tail[p5[2]] ^ d_tail[p5[3]] ^ d_tail[p5[4]];
                    p5 += 5u;
                }
                if (step < p0) {
                    const uint32_t dst_slot = reidx ? step : static_cast<uint32_t>(plan->C[step]);
                    const uint32_t pr       = static_cast<uint32_t>(plan->O[step]) - plan->pkt_count;
                    Wh3U128 acc = Wh3U128::zero();
                    const uint32_t beg = plan->pre_offsets[pr];
                    const uint32_t end = plan->pre_offsets[pr + 1u];
                    if (end > beg) {
                        const uint32_t last = end - 1u;
                        for (uint32_t idx = beg; idx < last; ++idx) {
                            acc ^= d_tail[plan->pre_cols[idx]];
                        }
                    }
                    d_tail[dst_slot] = acc;
                    ++step;
                }
            }
            return;
        }
        if (plan->has_piv4_tape()) {
            Wh3Piv4Cursor<ColIdx> p4(*plan);
            uint32_t step = 0u;
            for (uint32_t run = 0u; run < plan->num_piv_runs; ++run) {
                const uint32_t end_step = step + plan->piv_run_lens[run];
                for (; step < end_step; ++step) {
                    uint32_t c0, c1, c2, c3;
                    p4.next4(c0, c1, c2, c3);
                    const uint32_t dst_slot = reidx ? step : static_cast<uint32_t>(plan->C[step]);
                    const uint32_t row      = static_cast<uint32_t>(plan->O[step]);
                    d_tail[dst_slot] = load_rhs(row) ^ d_tail[c0] ^ d_tail[c1] ^
                                       d_tail[c2] ^ d_tail[c3];
                }
                if (step < p0) {
                    const uint32_t dst_slot = reidx ? step : static_cast<uint32_t>(plan->C[step]);
                    const uint32_t pr       = static_cast<uint32_t>(plan->O[step]) - plan->pkt_count;
                    Wh3U128 acc = Wh3U128::zero();
                    const uint32_t beg = plan->pre_offsets[pr];
                    const uint32_t end = plan->pre_offsets[pr + 1u];
                    if (end > beg) {
                        const uint32_t last = end - 1u;
                        for (uint32_t idx = beg; idx < last; ++idx) {
                            acc ^= d_tail[plan->pre_cols[idx]];
                        }
                    }
                    d_tail[dst_slot] = acc;
                    ++step;
                }
            }
            return;
        }
        for (uint32_t step = 0u; step < p0; ++step) {
            const uint32_t dst_slot = reidx ? step : static_cast<uint32_t>(plan->C[step]);
            const uint32_t row      = static_cast<uint32_t>(plan->O[step]);
            Wh3U128 acc             = load_rhs(row);
            const ColIdx* rcols     = nullptr;
            uint32_t rlen           = 0u;
            get_strip_plan_row(*plan, row, &rcols, &rlen);
            const uint32_t non_piv = (rlen > 0u) ? (rlen - 1u) : 0u;
            for (uint32_t t = 0u; t < non_piv; ++t) acc ^= d_tail[rcols[t]];
            d_tail[dst_slot] = acc;
        }
    };
    run_pivots();

    if (q > 0u) {
        const size_t e_padded = static_cast<size_t>(plan->q_blk) * 8u;
        const ColIdx* r6 = plan->res6_cols;
        const ColIdx* r5 = plan->res5_cols;
        for (uint32_t m_idx = 0u; m_idx < q; ++m_idx) {
            const uint32_t row = static_cast<uint32_t>(plan->O[p0 + m_idx]);
            Wh3U128 acc = load_rhs(row);
            if (r6 != nullptr && row < plan->pkt_count) {
                acc ^= d_tail[r6[0]] ^ d_tail[r6[1]] ^ d_tail[r6[2]] ^
                       d_tail[r6[3]] ^ d_tail[r6[4]] ^ d_tail[r6[5]];
                r6 += 6u;
            } else if (r5 != nullptr && row < plan->pkt_count) {
                acc ^= d_tail[r5[0]] ^ d_tail[r5[1]] ^ d_tail[r5[2]] ^ d_tail[r5[3]] ^ d_tail[r5[4]];
                r5 += 5u;
            } else {
                const ColIdx* rcols = nullptr;
                uint32_t rlen = 0u;
                get_strip_plan_row(*plan, row, &rcols, &rlen);
                for (uint32_t t = 0u; t < rlen; ++t) acc ^= d_tail[rcols[t]];
            }
            stage_tail[m_idx] = acc;
        }
        for (size_t z = q; z < e_padded; ++z) stage_tail[z] = Wh3U128::zero();

        if (plan->q_chk > 0u) {
            // Ruling 1 + BUG-01: Check Q_bot_panels 8 rows at a time in 128 B stack scratch (`0` w_tail q_blk dependency!)
            Wh3U128 chk_blk8[8];
            for (uint32_t bi = 0u; bi < plan->chk_blk; ++bi) {
                tail_panel_matvec(chk_blk8, stage_tail,
                                  plan->Q_bot_panels + static_cast<size_t>(bi) * plan->q_blk,
                                  1u, plan->q_blk, false);
                for (uint32_t ri = 0u; ri < 8u; ++ri) {
                    if (!chk_blk8[ri].is_zero()) return false;
                }
            }
        }
        if (plan->r_blk > 0u) {
            tail_panel_matvec(w_tail, stage_tail, plan->Q_top_panels, plan->r_blk, plan->q_blk, false);
        }
    }

    const size_t m3_padded = static_cast<size_t>(plan->m3_blk) * 8u;
    std::memset(stage_tail, 0, m3_padded * sizeof(Wh3U128));
    Wh3U128* b0 = stage_tail;
    Wh3U128* b1 = stage_tail + m;
    Wh3U128* b2 = stage_tail + 2u * m;
    const uint8_t* tc_base = plan->tag_coords_3;
    if (reidx) {
        for (uint32_t step = 0u; step < p0; ++step) {
            const Wh3U128 v    = d_tail[step];
            const uint8_t* tc  = tc_base + static_cast<size_t>(step) * 3u;
            b0[tc[0]] ^= v;
            b1[tc[1]] ^= v;
            b2[tc[2]] ^= v;
        }
    } else {
        for (uint32_t step = 0u; step < p0; ++step) {
            const uint32_t c  = static_cast<uint32_t>(plan->C[step]);
            const Wh3U128 v   = d_tail[c];
            const uint8_t* tc = tc_base + static_cast<size_t>(c) * 3u;
            b0[tc[0]] ^= v;
            b1[tc[1]] ^= v;
            b2[tc[2]] ^= v;
        }
    }

    tail_panel_matvec(ab_tail, stage_tail, plan->R_panels, h2_blk, plan->m3_blk, false);
    if (plan->r_blk > 0u) {
        tail_panel_matvec(ab_tail, w_tail, plan->U_p_panels, h2_blk, plan->r_blk, true);
    }

    Wh3U128* rh_buf = ab_tail;
    Wh3U128* if_buf = ab_tail + h;
    for (uint32_t r = 0u; r < h; ++r) {
        rh_buf[r] ^= wh3_tail_xtime(if_buf[r], deg, poly);
    }

    if (!tail_execute_pencil(plan->pencil, plan->orig_A, plan->orig_B, rh_buf, if_buf, stage_tail, tail_bytes)) {
        return false;
    }
    if (plan->checks_only != 0u) [[unlikely]] return true;
    if (const Wh3OutputProjPlan* proj = plan->out_proj; proj != nullptr) {
        const size_t f_padded = static_cast<size_t>(plan->f_blk) * 8u;
        for (size_t z = plan->free_f; z < f_padded; ++z) if_buf[z] = Wh3U128::zero();
        if (!proj->folded && plan->rank_r > 0u && plan->free_f > 0u) {
            tail_panel_matvec(w_tail, if_buf, plan->Y_panels, plan->r_blk, plan->f_blk, true);
        }
        Wh3U128* proj_tail = ab_tail + 96u;
        if (plan->r_blk > 0u) {
            tail_panel_matvec(proj_tail, w_tail, proj->M_p_panels, proj->m_blk, plan->r_blk, false);
            if (plan->f_blk > 0u) {
                tail_panel_matvec(proj_tail, if_buf, proj->M_f_panels, proj->m_blk, plan->f_blk, true);
            }
        } else if (plan->f_blk > 0u) {
            tail_panel_matvec(proj_tail, if_buf, proj->M_f_panels, proj->m_blk, plan->f_blk, false);
        } else {
            for (uint32_t zi = 0u; zi < proj->m_rows; ++zi) proj_tail[zi] = Wh3U128::zero();
        }
        std::memcpy(d_tail + p0, proj_tail, static_cast<size_t>(proj->m_rows) * sizeof(Wh3U128));
        d_tail[p0 + proj->m_rows] = Wh3U128::zero();
        return true;
    }

    if (plan->rank_r > 0u && plan->free_f > 0u) {
        const size_t f_padded = static_cast<size_t>(plan->f_blk) * 8u;
        for (size_t z = plan->free_f; z < f_padded; ++z) if_buf[z] = Wh3U128::zero();
        tail_panel_matvec(w_tail, if_buf, plan->Y_panels, plan->r_blk, plan->f_blk, true);
    }

    if (reidx) {
        std::memcpy(d_tail + p0, w_tail, static_cast<size_t>(plan->rank_r) * sizeof(Wh3U128));
        std::memcpy(d_tail + p0 + plan->rank_r, if_buf, static_cast<size_t>(plan->free_f) * sizeof(Wh3U128));
    } else {
        for (uint32_t i = 0u; i < plan->rank_r; ++i) {
            d_tail[plan->C[p0 + plan->piv_cols[i]]] = w_tail[i];
        }
        for (uint32_t c = 0u; c < plan->free_f; ++c) {
            d_tail[plan->C[p0 + plan->free_cols[c]]] = if_buf[c];
        }
    }
    run_pivots();
    return true;
}

template <typename ColIdx>
void emit_tail_lane_impl(const Wh3U128* d_tail,
                         const ColIdx* emit_cols,
                         const uint32_t* dst_indices,
                         size_t count,
                         uint32_t max_supp_deg,
                         void* const* dst_ptrs,
                         uint8_t* dst_base,
                         size_t dst_stride,
                         size_t tail_off,
                         uint32_t tail_bytes) noexcept {
    for (size_t i = 0u; i < count; ++i) {
        const ColIdx* cs = emit_cols + i * max_supp_deg;
        Wh3U128 acc = d_tail[cs[0]] ^ d_tail[cs[1]] ^ d_tail[cs[2]] ^ d_tail[cs[3]] ^ d_tail[cs[4]];
        if (max_supp_deg == 6u && cs[5] != col_sentinel<ColIdx>()) {
            acc ^= d_tail[cs[5]];
        }
        const size_t slot = (dst_indices != nullptr) ? static_cast<size_t>(dst_indices[i]) : i;
        uint8_t* dst = (dst_ptrs != nullptr)
            ? static_cast<uint8_t*>(dst_ptrs[slot])
            : (dst_base + slot * dst_stride);
        wh3_tail_store(dst + tail_off, acc, tail_bytes);
    }
}

// ============================================================================
// Exact Arena Budget & CCD-Aware Multi-Worker Scratch Sizing
// ============================================================================

inline uint32_t effective_strip_workers(uint32_t k,
                                        uint32_t num_strips_64,
                                        uint32_t max_workers,
                                        bool is_encoder) noexcept {
    if (max_workers <= 1u || num_strips_64 <= 1u) return 1u;
    uint32_t w = (max_workers < num_strips_64) ? max_workers : num_strips_64;
    // Amortize the barrier on short messages. When there are enough
    // strips for four per worker, even small K can use the whole pool.
    if (k <= (is_encoder ? 1024u : 4096u)) {
        const uint32_t limit = num_strips_64 <= 32u ? 8u : (num_strips_64 + 3u) / 4u;
        if (w > limit) w = limit;
    }
    if (!is_encoder && k > 65536u && num_strips_64 <= 32u) {
        // At the largest N each concurrent stripe costs up to 18 MiB.
        const uint32_t limit = (num_strips_64 + 1u) / 2u;
        if (w > limit) w = limit;
    }
    // Drop workers only when it costs no extra wave.
    const uint32_t waves = (num_strips_64 + w - 1u) / w;
    w = (num_strips_64 + waves - 1u) / waves;
    return w;
}

struct SolverBudget {
    size_t compile_bytes;             // Phases 0..3 peak (safe during NeedMore)
    size_t persistent_sys_bytes;      // CompiledSystemT + prefix + panels (Encoder keeps sys->C)
    size_t compacted_sys_bytes;       // Decoder Phase 4 after compact_decoder_sys_after_c2s
    size_t w_buf_bytes;               // Encoder per-worker w_buf (r_blk_max * 512)
    size_t shared_bytes;              // max(q_blk * 512, m3_blk * 512, pen_scr_b)
    size_t ab_buf_bytes;              // h2_blk * 512
    size_t worker_stage_bytes;        // Encoder: w_buf + shared_stage + ab_buf (no d_stripe)
    size_t worker_full_bytes;         // Encoder: d_stripe + w_buf + shared_stage + ab_buf
    size_t decoder_d_stripe_bytes;    // Decoder: (n + 8) * 64 (holds in-place W at d_stripe + 64 * p0!)
    size_t decoder_w_buf_bytes;       // Decoder: 0 when max_pkt_count > 0 (in-place W inside d_stripe!)
    size_t decoder_worker_full_bytes; // Decoder: decoder_d_stripe + decoder_w_buf + shared_stage + ab_buf
};

bool compute_solver_budget(const Wh3PcParams& pm,
                           uint32_t max_pkt_count,
                           uint32_t eff_u_cap,
                           bool use_u32,
                           uint32_t comp_k_lim,
                           SolverBudget* out,
                           bool allow_par_comp = false) noexcept {
    if (eff_u_cap > pm.n) eff_u_cap = pm.n;
    const size_t idx_sz  = use_u32 ? sizeof(uint32_t) : sizeof(uint16_t);
    const size_t sidx_sz = sizeof(int32_t);
    const size_t n       = pm.n;
    const size_t s       = pm.s;
    if (max_pkt_count > (~size_t{0u}) - s) return false;
    const size_t M       = static_cast<size_t>(max_pkt_count) + s;
    const size_t stride  = pm.rule.max_supp_deg;
    size_t max_pre_nnz = 0u, max_pre_b = 0u, rx_supp_elems = 0u, rx_supp_raw = 0u, d_str_raw = 0u, dec_d_str_raw = 0u;
    if (!wh3_checked_mul_sz(static_cast<size_t>(pm.c0 + pm.c1), n, &max_pre_nnz) ||
        !wh3_checked_mul_sz(max_pre_nnz, idx_sz, &max_pre_b) ||
        !wh3_checked_mul_sz(static_cast<size_t>(max_pkt_count), stride, &rx_supp_elems) ||
        !wh3_checked_mul_sz(rx_supp_elems, idx_sz, &rx_supp_raw) ||
        !wh3_checked_mul_sz(n, size_t{64u}, &d_str_raw) ||
        !wh3_checked_mul_sz(n + 8u, size_t{64u}, &dec_d_str_raw)) {
        return false;
    }
    const size_t comp_pre_nnz = max_compacted_pre_nnz(pm);
    size_t e_max = 0u, e_max_b = 0u;
    if (!wh3_checked_add_sz(rx_supp_elems, comp_pre_nnz, &e_max) ||
        !wh3_checked_mul_sz((e_max > 0u ? e_max : 1u), idx_sz, &e_max_b)) {
        return false;
    }
    const uint32_t m3         = 3u * pm.tag_m;
    const size_t m3_blk       = (m3 + 7u) / 8u;
    const size_t h_blk        = (pm.h + 7u) / 8u;
    const size_t h2_blk       = 2u * h_blk;
    const size_t tag_r_tail   = wh3_align_up_64(static_cast<size_t>(m3) * sizeof(Wh3Tag96));

    const size_t sys_hdr = use_u32
        ? wh3_align_up_64(sizeof(CompiledSystemT<uint32_t>))
        : wh3_align_up_64(sizeof(CompiledSystemT<uint16_t>));

    const size_t max_extra = (max_pkt_count > pm.k) ? (max_pkt_count - pm.k) : 0u;
    const size_t q_max     = (eff_u_cap + max_extra > pm.h) ? (eff_u_cap + max_extra - pm.h) : 1u;

    size_t prefix_head = sys_hdr;
    prefix_head += wh3_align_up_64((s + 1u) * sizeof(uint32_t));                  // pre_offsets
    prefix_head += wh3_align_up_64(comp_pre_nnz * idx_sz);                        // pre_cols (compacted)
    prefix_head += wh3_align_up_64(3u * n * sizeof(uint8_t));                     // tag_coords_3
    prefix_head += wh3_align_up_64(M * idx_sz);                                   // O[M]

    size_t rx_supp_full_b = 0u, max_pre_aligned = 0u, e_max_aligned = 0u, d_str_b = 0u, dec_d_str_b = 0u;
    if (!wh3_checked_align_up_64(rx_supp_raw, &rx_supp_full_b) ||
        !wh3_checked_align_up_64(max_pre_b, &max_pre_aligned) ||
        !wh3_checked_align_up_64(e_max_b, &e_max_aligned) ||
        !wh3_checked_align_up_64(d_str_raw, &d_str_b) ||
        !wh3_checked_align_up_64(dec_d_str_raw, &dec_d_str_b)) {
        return false;
    }
    const bool pack_piv4_u16 = (idx_sz == 4u && pm.n <= 65536u);
    const bool pack_piv4_u17 = (idx_sz == 4u && pm.n > 65536u && pm.k <= 60000u);
    const size_t rx_supp_comp_b = (stride == 5u)
        ? (pack_piv4_u16
            ? wh3_align_up_64(8u * static_cast<size_t>(max_pkt_count) + 12u * q_max)
            : (pack_piv4_u17
                ? wh3_align_up_64(9u * static_cast<size_t>(max_pkt_count) + 11u * q_max)
                : wh3_align_up_64((4u * static_cast<size_t>(max_pkt_count) + q_max) * idx_sz)))
        : (has_exact_deg6_rule(pm)
            ? wh3_align_up_64((5u * static_cast<size_t>(max_pkt_count) + q_max) * idx_sz)
            : rx_supp_full_b);
    const size_t c_piv_b = wh3_align_up_64(n * idx_sz) +
                           wh3_align_up_64(static_cast<size_t>(eff_u_cap) * sizeof(uint16_t)) +
                           wh3_align_up_64(static_cast<size_t>(pm.h) * sizeof(uint16_t));

    const size_t prefix         = prefix_head + rx_supp_full_b + c_piv_b;
    const size_t prefix_compact = prefix_head + rx_supp_comp_b;

    // Phase 0 peak (before O/rx_supp/C are allocated):
    const size_t phase0 = sys_hdr +
                          wh3_align_up_64((s + 1u) * sizeof(uint32_t)) +
                          max_pre_aligned +
                          wh3_build_precode_scratch_bytes(pm, use_u32) +
                          wh3_align_up_64(3u * n * sizeof(uint8_t)) +
                          tag_r_tail + 256u;

    // Phase 1 peak (peeling + tag_r_tail; BUG-17 degrees counted in uint32_t col_head, tail live_rows uses idx_sz!):
    size_t peel_scr = 0u;
    peel_scr += wh3_align_up_64((n + 1u) * sizeof(uint32_t)); // col_head (also counts degrees in Pass 1!)
    peel_scr += wh3_align_up_64((M > n ? M : n) * idx_sz);    // live_rows (ColIdx, 0-touch tail!)
    peel_scr += wh3_align_up_64(M * sizeof(uint32_t));        // rs_hot
    peel_scr += wh3_align_up_64(M * idx_sz);                  // deg1_stack
    peel_scr += wh3_align_up_64(n * sidx_sz);                 // dsu_parent
    peel_scr += wh3_align_up_64(n * sizeof(uint8_t));         // col_active
    peel_scr += wh3_align_up_64(n * sidx_sz);                 // dsu_next
    peel_scr += wh3_align_up_64(n * idx_sz);                  // dsu_val
    peel_scr += e_max_aligned;                                // col_rows
    const size_t phase1 = prefix + peel_scr + tag_r_tail;

    // Panels upper bound (rank_r <= min(u, q) -> r_blk <= min(u_blk, q_blk)):
    const size_t u_blk     = (eff_u_cap + 7u) / 8u;
    const size_t q_blk     = (q_max + 7u) / 8u;
    const size_t r_blk_max = (u_blk < q_blk) ? u_blk : q_blk;
    const size_t q_pan_b   = wh3_align_up_64(((q_blk + 1u) * q_blk > 0u ? ((q_blk + 1u) * q_blk) : 1u) * sizeof(uint64_t));
    const size_t y_pan_b   = wh3_align_up_64(((r_blk_max * h_blk) > 0u ? (r_blk_max * h_blk) : 1u) * sizeof(uint64_t));

    size_t panels = q_pan_b + y_pan_b;
    panels += wh3_align_up_64(sizeof(Wh3PencilSchedule));
    panels += wh3_align_up_64(sizeof(Wh3PencilGfniPanels));
    panels += wh3_align_up_64(static_cast<size_t>(pm.h) * sizeof(uint64_t)) * 2u;
    panels += wh3_align_up_64(((r_blk_max > 0u ? (h2_blk * r_blk_max) : 1u)) * sizeof(uint64_t));
    panels += wh3_align_up_64(h2_blk * m3_blk * sizeof(uint64_t));
    const bool has_composed_budget = (pm.k <= comp_k_lim && (comp_k_lim > 64u || max_pkt_count <= 128u));
    const size_t eff_comp_pkts = (max_pkt_count < comp_k_lim) ? max_pkt_count : comp_k_lim;
    const size_t comp_k_blk_max = (eff_comp_pkts + 7u) / 8u;
    if (has_composed_budget) {
        panels += wh3_align_up_64(((r_blk_max > 0u ? (r_blk_max * comp_k_blk_max) : 1u)) * sizeof(uint64_t));
        panels += wh3_align_up_64(h2_blk * comp_k_blk_max * sizeof(uint64_t));
    }

    // Phase 2 peak (slabbed F_slab + H_aug + M4RI + tag_r_tail):
    const uint32_t u_words = (eff_u_cap + 63u) / 64u;
    const uint32_t q_words = (static_cast<uint32_t>(q_max) + 63u) / 64u;
    const size_t row_words = static_cast<size_t>(u_words) + q_words;
    // Ruling 1 + P2A-P1-10: Budget 4-word F_slab on Pc32 (`use_u32`) for worst-case `(u_cap, q_max)`;
    // runtime `compile_pc_system` still opportunistically uses 8-word F_slab whenever `phase1` slack permits
    // (100% of normal `u <= 512` solves!) and falls back `8 -> 4 -> 2 -> 1` cleanly under extreme `u ~ u_cap`.
    const uint32_t raw_sw  = choose_symbolic_slab_words(pm.n, u_words);
    const uint32_t max_sw  = (use_u32 && raw_sw > 4u) ? 4u : raw_sw;
    size_t h_aug_raw = 0u, h_aug_b = 0u, f_slab_raw = 0u, f_slab_b = 0u;
    if (!wh3_checked_mul_sz(q_max, row_words * sizeof(uint64_t), &h_aug_raw) ||
        !wh3_checked_align_up_64(h_aug_raw, &h_aug_b) ||
        !wh3_checked_mul_sz(n, static_cast<size_t>(max_sw) * sizeof(uint64_t), &f_slab_raw) ||
        !wh3_checked_align_up_64(f_slab_raw, &f_slab_b)) {
        return false;
    }
    const size_t m4ri_b = wh3_align_up_64(16u * row_words * sizeof(uint64_t)) + wh3_align_up_64(eff_u_cap);
    size_t ph2_sub = f_slab_b;
    if (m4ri_b > ph2_sub) ph2_sub = m4ri_b;
    if (q_pan_b + y_pan_b > ph2_sub) ph2_sub = q_pan_b + y_pan_b;
    size_t phase2 = prefix + h_aug_b + ph2_sub + tag_r_tail;
    // C-BUG-03: Unconditionally budget SWAR Phase-2 fastpaths (`F64`, `F128`, `F192`) whenever runtime `(u, q)` can hit them!
    {
        const size_t ph2_1w = prefix + wh3_align_up_64(n * 8u) + tag_r_tail;
        if (ph2_1w > phase2) phase2 = ph2_1w;
        const size_t q128   = (q_max < 128u) ? q_max : 128u;
        const size_t qb128  = (q128 + 7u) / 8u;
        const size_t qy128  = wh3_align_up_64(((qb128 + 1u) * qb128 > 0u ? ((qb128 + 1u) * qb128) : 1u) * sizeof(uint64_t)) +
                              wh3_align_up_64(((qb128 * h_blk) > 0u ? (qb128 * h_blk) : 1u) * sizeof(uint64_t));
        const size_t f128_b = wh3_align_up_64(n * 16u);
        const size_t ph2_2w = prefix + f128_b + wh3_align_up_64(q128 * 16u) * 2u +
                              ((f128_b >= qy128) ? 0u : qy128) + tag_r_tail;
        if (ph2_2w > phase2) phase2 = ph2_2w;
        if (eff_u_cap > 128u || q_max > 128u) {
            const size_t q192   = (q_max < 192u) ? q_max : 192u;
            const size_t qb192  = (q192 + 7u) / 8u;
            const size_t qy192  = wh3_align_up_64(((qb192 + 1u) * qb192 > 0u ? ((qb192 + 1u) * qb192) : 1u) * sizeof(uint64_t)) +
                                  wh3_align_up_64(((qb192 * h_blk) > 0u ? (qb192 * h_blk) : 1u) * sizeof(uint64_t));
            const size_t f192_b = wh3_align_up_64(n * 32u);
            const size_t ph2_3w = prefix + f192_b + wh3_align_up_64(q192 * 32u) * 2u +
                                  ((f192_b >= qy192) ? 0u : qy192) + tag_r_tail;
            if (ph2_3w > phase2) phase2 = ph2_3w;
        }
    }

    // Phase 3 peak (panels + TT[n] + TT_piv[u_cap] + tag_r_tail) & Step 9:
    const size_t tt_b   = wh3_align_up_64(n * sizeof(Wh3Tag96)) +
                          wh3_align_up_64(static_cast<size_t>(eff_u_cap) * sizeof(Wh3Tag96));
    const size_t phase3 = prefix + panels + tt_b + tag_r_tail;

    const size_t piv_runs_b = wh3_align_up_64((s + 2u) * sizeof(uint32_t));
    const size_t step9_scr  = wh3_align_up_64(n * idx_sz) +
                              wh3_align_up_64(n * 3u) +
                              rx_supp_full_b;
    const size_t step9_peak = prefix + panels + piv_runs_b + step9_scr;

    size_t comp_peak = phase0;
    if (phase1 > comp_peak) comp_peak = phase1;
    if (phase2 > comp_peak) comp_peak = phase2;
    if (phase3 > comp_peak) comp_peak = phase3;
    if (step9_peak > comp_peak) comp_peak = step9_peak;
    if (has_composed_budget) {
        const size_t nw_swar_seq = choose_composed_nw_swar(static_cast<uint32_t>(eff_comp_pkts), false);
        const size_t par_tot_nw  = (allow_par_comp && eff_comp_pkts > 256u)
            ? (((eff_comp_pkts + 127u) / 128u) * 2u) : nw_swar_seq;
        const size_t nw_swar_max = (par_tot_nw > nw_swar_seq) ? par_tot_nw : nw_swar_seq;
        const size_t swar_elems_max =
            (n + (q_blk + 1u) * 8u + (m3_blk + 1u) * 8u + 128u + 96u + 32u) * nw_swar_max +
            ((allow_par_comp && eff_comp_pkts > 256u) ? 1024u : 0u);
        const size_t opt02_peak =
            prefix + panels + piv_runs_b +
            wh3_align_up_64(static_cast<size_t>(max_pkt_count) * idx_sz) +
            wh3_align_up_64(swar_elems_max * sizeof(uint64_t)) +
            wh3_align_up_64(static_cast<size_t>(pm.k) * sizeof(const uint8_t*)) + 512u;
        if (opt02_peak > comp_peak) comp_peak = opt02_peak;
    }

    // Worker strip buffers (`solve_tail_lane_impl` checks `Q_bot_panels` in 128 B stack `chk_blk8[8]`,
    // and decoder aliases `w_buf = d_stripe + 64 * p0` inside `(n + 8) * 64` `dec_d_str_b` -> Ruling 1 + P2-OPT-03!)
    const size_t w_64_b      = (r_blk_max > 0u ? r_blk_max : 1u) * 512u;
    const size_t w_buf_b     = wh3_align_up_64(w_64_b);
    const size_t dec_w_buf_b = (max_pkt_count > 0u) ? 0u : w_buf_b;
    const size_t e_buf_b     = wh3_align_up_64((q_blk > 1u ? q_blk : 1u) * 512u);
    const size_t bkt_b       = wh3_align_up_64(m3_blk * 512u);
    const size_t pen_scr_1   = wh3_align_up_64((2u * static_cast<size_t>(pm.h) + 2u) * 64u);
    const size_t pen_scr_2   = wh3_align_up_64(h2_blk * 512u);
    const size_t pen_scr_b   = (pen_scr_1 > pen_scr_2) ? pen_scr_1 : pen_scr_2;
    const size_t comp_scr_b  = has_composed_budget
        ? wh3_align_up_64(comp_k_blk_max * 512u)
        : 0u;
    size_t shared_b = e_buf_b;
    if (bkt_b > shared_b)      shared_b = bkt_b;
    if (pen_scr_b > shared_b)  shared_b = pen_scr_b;
    if (comp_scr_b > shared_b) shared_b = comp_scr_b;
    const size_t ab_buf_b   = wh3_align_up_64(h2_blk * 512u);

    out->compile_bytes           = comp_peak + 512u;
    out->persistent_sys_bytes    = prefix + panels + piv_runs_b + 128u;
    out->compacted_sys_bytes     = prefix_compact + panels + piv_runs_b + 128u;
    out->w_buf_bytes             = w_buf_b;
    out->shared_bytes            = shared_b;
    out->ab_buf_bytes            = ab_buf_b;
    out->worker_stage_bytes      = w_buf_b + shared_b + ab_buf_b;
    out->decoder_d_stripe_bytes  = dec_d_str_b;
    out->decoder_w_buf_bytes     = dec_w_buf_b;
    if (!wh3_checked_add_sz(d_str_b, out->worker_stage_bytes, &out->worker_full_bytes) ||
        !wh3_checked_add_sz(dec_d_str_b, dec_w_buf_b + shared_b + ab_buf_b, &out->decoder_worker_full_bytes)) {
        return false;
    }
    return true;
}

// ============================================================================
// Packed Missing-Source Support Formats:
//   - PackedEmit5_13 (Pc16, n <= 8,192, deg == 5): 64b lo + 1b hi = 8.125 B/pkt
//   - PackedEmit5_14 (Pc16, n <= 16,384, deg == 5): 64b lo + 8b hi = 9.000 B/pkt
//   - PackedEmit5    (Pc32, n <= 290,000, deg == 5): 3 x 32b       = 12.00 B/pkt
// ============================================================================

// The two 1T layouts share a 22,528-byte arena tail. The low words leave
// 1,024 bytes for high bits and either 6,144 or 4,096 bytes for A/B.
inline constexpr uint32_t kStackMiss13LoCap48  = 1920u;
inline constexpr uint32_t kStackMiss13LoCap32  = 2176u;
inline constexpr uint32_t kStackMiss13HiWords  = 128u;
inline constexpr uint32_t kStackMiss14LoCap    = 2048u;
inline constexpr uint32_t kStackMissU16Elems1T = 6144u;

inline void pack_emit5_13(uint16_t c0, uint16_t c1, uint16_t c2, uint16_t c3, uint16_t c4,
                          uint64_t* out_lo, uint64_t* hi1_bits, uint32_t idx) noexcept {
    *out_lo = (static_cast<uint64_t>(c0) & 0x1FFFu) |
              ((static_cast<uint64_t>(c1) & 0x1FFFu) << 13u) |
              ((static_cast<uint64_t>(c2) & 0x1FFFu) << 26u) |
              ((static_cast<uint64_t>(c3) & 0x1FFFu) << 39u) |
              ((static_cast<uint64_t>(c4) & 0x0FFFu) << 52u);
    if ((c4 & 0x1000u) != 0u) {
        hi1_bits[idx >> 6u] |= (uint64_t{1u} << (idx & 63u));
    }
}

inline void unpack_emit5_13(uint64_t lo, uint32_t hi1, uint16_t out_cols[5]) noexcept {
    out_cols[0] = static_cast<uint16_t>(lo & 0x1FFFu);
    out_cols[1] = static_cast<uint16_t>((lo >> 13u) & 0x1FFFu);
    out_cols[2] = static_cast<uint16_t>((lo >> 26u) & 0x1FFFu);
    out_cols[3] = static_cast<uint16_t>((lo >> 39u) & 0x1FFFu);
    out_cols[4] = static_cast<uint16_t>(((lo >> 52u) & 0x0FFFu) | (hi1 << 12u));
}

inline void pack_emit5_14(uint16_t c0, uint16_t c1, uint16_t c2, uint16_t c3, uint16_t c4,
                          uint64_t* out_lo, uint8_t* out_hi6) noexcept {
    *out_lo  = (static_cast<uint64_t>(c0) & 0x3FFFu) |
               ((static_cast<uint64_t>(c1) & 0x3FFFu) << 14u) |
               ((static_cast<uint64_t>(c2) & 0x3FFFu) << 28u) |
               ((static_cast<uint64_t>(c3) & 0x3FFFu) << 42u) |
               ((static_cast<uint64_t>(c4) & 0x00FFu) << 56u);
    *out_hi6 = static_cast<uint8_t>((c4 >> 8u) & 0x3Fu);
}

inline void unpack_emit5_14(uint64_t lo, uint8_t hi6, uint16_t out_cols[5]) noexcept {
    out_cols[0] = static_cast<uint16_t>(lo & 0x3FFFu);
    out_cols[1] = static_cast<uint16_t>((lo >> 14u) & 0x3FFFu);
    out_cols[2] = static_cast<uint16_t>((lo >> 28u) & 0x3FFFu);
    out_cols[3] = static_cast<uint16_t>((lo >> 42u) & 0x3FFFu);
    out_cols[4] = static_cast<uint16_t>(((lo >> 56u) & 0x00FFu) | (static_cast<uint32_t>(hi6) << 8u));
}

struct PackedEmit5 {
    uint32_t w0;
    uint32_t w1;
    uint32_t w2;
};

inline void pack_emit5(uint32_t c0, uint32_t c1, uint32_t c2, uint32_t c3, uint32_t c4, PackedEmit5* out) noexcept {
    // w0: c0[0..18] (19b) | c1[0..12] << 19 (13b)
    // w1: c1[13..18] (6b) | c2[0..18] << 6 (19b) | c3[0..6] << 25 (7b)
    // w2: c3[7..18] (12b) | c4[0..18] << 12 (19b)
    out->w0 = (c0 & 0x7FFFFu) | ((c1 & 0x1FFFu) << 19u);
    out->w1 = ((c1 >> 13u) & 0x3Fu) | ((c2 & 0x7FFFFu) << 6u) | ((c3 & 0x7Fu) << 25u);
    out->w2 = ((c3 >> 7u) & 0xFFFu) | ((c4 & 0x7FFFFu) << 12u);
}

inline void unpack_emit5(const PackedEmit5& p, uint32_t out_cols[5]) noexcept {
    out_cols[0] = p.w0 & 0x7FFFFu;
    out_cols[1] = (p.w0 >> 19u) | ((p.w1 & 0x3Fu) << 13u);
    out_cols[2] = (p.w1 >> 6u) & 0x7FFFFu;
    out_cols[3] = (p.w1 >> 25u) | ((p.w2 & 0xFFFu) << 7u);
    out_cols[4] = (p.w2 >> 12u) & 0x7FFFFu;
}

// ============================================================================
// Worker Strip Contexts
// ============================================================================

// The scalar tail costs several ordinary strips. Give it the last
// partition and distribute the remaining work over all other workers.
inline uint32_t strip_boundary(uint32_t strips, uint32_t index, uint32_t workers,
                               bool has_tail) noexcept {
    const uint64_t weight = strips + (has_tail && workers > 1u ? 4u : 0u);
    const uint64_t end = weight * index / workers;
    return end < strips ? static_cast<uint32_t>(end) : strips;
}

template <typename ColIdx>
struct EncodeStripWorkerCtx {
    const Wh3KernelTable*               kt;
    const Wh3SparseStripPlanT<ColIdx>*  plan;
    const uint8_t* const*               src_ptrs;
    uint8_t*                            d_table_64;
    uint8_t*                            worker_scratch;
    size_t                              scratch_per_worker;
    size_t                              w_buf_bytes;
    size_t                              shared_bytes;
    uint32_t                            n;
    uint32_t                            num_strips_64;
    uint32_t                            total_u64_bytes;
    uint32_t                            block_bytes;
    uint32_t                            num_workers;
    uint8_t*                            worker_ok;
    const uint8_t* const*               staged_ptrs;
    Wh3U128*                            d_tail = nullptr;
    uint8_t                             group_four = 0u;
};

template <typename ColIdx>
WH3_NOINLINE void encode_strip_worker(void* raw_ctx, uint32_t worker_idx) noexcept {
    auto* ctx = static_cast<EncodeStripWorkerCtx<ColIdx>*>(raw_ctx);
    uint8_t* w_base   = ctx->worker_scratch + static_cast<size_t>(worker_idx) * ctx->scratch_per_worker;
    uint8_t* w_buf    = w_base;
    uint8_t* shared   = w_buf + ctx->w_buf_bytes;
    const size_t grp_extra = ctx->group_four ? group_bucket_bytes(4u, ctx->plan->m3_blk) : 0u;
    uint8_t* ab_buf   = shared + ctx->shared_bytes + grp_extra;
    const size_t d_stride = static_cast<size_t>(ctx->n) * 64u;
    const bool has_tail = ctx->d_tail != nullptr;
    if (has_tail && worker_idx + 1u == ctx->num_workers) {
        auto* wt = start_trivial_array<Wh3U128>(w_buf, ctx->w_buf_bytes / sizeof(Wh3U128));
        auto* st = start_trivial_array<Wh3U128>(shared, ctx->shared_bytes / sizeof(Wh3U128));
        auto* ab = start_trivial_array<Wh3U128>(ab_buf, ctx->plan->h2_blk * 32u);
        if (!solve_tail_lane_impl(ctx->plan, ctx->src_ptrs, ctx->total_u64_bytes,
                                  ctx->block_bytes - ctx->total_u64_bytes, ctx->d_tail, wt, st, ab)) {
            ctx->worker_ok[worker_idx] = 0u;
            return;
        }
    }
    const uint32_t s_beg = strip_boundary(ctx->num_strips_64, worker_idx, ctx->num_workers, has_tail);
    const uint32_t s_end = strip_boundary(ctx->num_strips_64, worker_idx + 1u, ctx->num_workers, has_tail);
    const uint32_t s_step = 1u;

    // Per-worker L1D/L2 G-strip staging for MT wide-S (`K <= 1,024, S >= 8192, 64B-aligned`):
    // Stages G <= 8 (K <= 256) or G <= 4 (K <= 1,024) strips into `[s_end - G .. s_end)` of THIS worker's
    // disjoint `d_table_64` slice (+0 B RAM, 100% TSan-disjoint), eliminating 64 KiB stride set-conflict thrashing!
    const uint32_t k_pkts = ctx->plan->pkt_count;
    if (ctx->staged_ptrs != nullptr && s_step == 1u && (s_end > s_beg + 3u)) {
        const uint8_t* const* staged_ptrs = ctx->staged_ptrs;
        const uint32_t g_cap = (k_pkts <= 256u) ? 8u : 4u;
        uint32_t s = s_beg;
        while (s + 1u < s_end) {
            const uint32_t rem_s = s_end - s;
            uint32_t G = rem_s / 2u;
            if (G == 0u) G = 1u;
            if (G > g_cap) G = g_cap;
            const size_t stage_s0 = static_cast<size_t>(s_end - G);
            uint8_t* stage_base   = ctx->d_table_64 + stage_s0 * d_stride;
            const size_t src_off0 = static_cast<size_t>(s) * 64u;
            for (uint32_t i = 0u; i < k_pkts; ++i) {
#if defined(__GNUC__) || defined(__clang__)
                if (i + 8u < k_pkts) {
                    const uint8_t* pfp = ctx->src_ptrs[i + 8u] + src_off0;
                    __builtin_prefetch(pfp, 0, 3);
                    if (G > 4u) __builtin_prefetch(pfp + 256u, 0, 3);
                }
#endif
                const uint8_t* sp_src = ctx->src_ptrs[i] + src_off0;
                uint8_t* dst0         = stage_base + static_cast<size_t>(i) * 64u;
                for (uint32_t g = 0u; g < G; ++g) {
                    std::memcpy(dst0 + static_cast<size_t>(g) * d_stride,
                                sp_src + static_cast<size_t>(g) * 64u, 64u);
                }
            }
            for (uint32_t g = 0u; g < G; ++g) {
                const size_t st_off = (stage_s0 + g) * d_stride;
                uint8_t* d_stripe   = ctx->d_table_64 + static_cast<size_t>(s + g) * d_stride;
                bool ok = false;
                if constexpr (sizeof(ColIdx) == 2u) {
                    ok = ctx->kt->solve_strip_64_u16(
                        reinterpret_cast<const Wh3SparseStripPlanU16*>(ctx->plan),
                        staged_ptrs, st_off, 64u, d_stripe, w_buf, shared, ab_buf);
                } else {
                    ok = ctx->kt->solve_strip_64_u32(
                        reinterpret_cast<const Wh3SparseStripPlanU32*>(ctx->plan),
                        staged_ptrs, st_off, 64u, d_stripe, w_buf, shared, ab_buf);
                }
                if (!ok) {
                    ctx->worker_ok[worker_idx] = 0u;
                    return;
                }
            }
            s += G;
        }
        const uint32_t slast  = s_end - 1u;
        const size_t last_off = static_cast<size_t>(slast) * 64u;
        uint8_t* d_last       = ctx->d_table_64 + static_cast<size_t>(slast) * d_stride;
        bool ok = false;
        if constexpr (sizeof(ColIdx) == 2u) {
            ok = ctx->kt->solve_strip_64_u16(
                reinterpret_cast<const Wh3SparseStripPlanU16*>(ctx->plan),
                ctx->src_ptrs, last_off, 64u, d_last, w_buf, shared, ab_buf);
        } else {
            ok = ctx->kt->solve_strip_64_u32(
                reinterpret_cast<const Wh3SparseStripPlanU32*>(ctx->plan),
                ctx->src_ptrs, last_off, 64u, d_last, w_buf, shared, ab_buf);
        }
        ctx->worker_ok[worker_idx] = ok ? 1u : 0u;
        return;
    }

    uint32_t s = s_beg;
    if constexpr (sizeof(ColIdx) == 2u) {
        if (ctx->group_four && s_step == 1u) {
            Wh3SparseStripPlanU16 four = *reinterpret_cast<const Wh3SparseStripPlanU16*>(ctx->plan);
            four.group_four = 2u;
            for (; s + 3u < s_end; s += 4u) {
                const size_t off = static_cast<size_t>(s) * 64u;
                uint8_t* d_base = ctx->d_table_64 + static_cast<size_t>(s) * d_stride;
                if (!ctx->kt->solve_strip_64_u16(&four, ctx->src_ptrs, off, 64u, d_base, w_buf, shared, ab_buf)) {
                    ctx->worker_ok[worker_idx] = 0u;
                    return;
                }
            }
        }
    }
    for (; s < s_end; s += s_step) {
        const size_t off = static_cast<size_t>(s) * 64u;
        const size_t rem = static_cast<size_t>(ctx->total_u64_bytes) - off;
        const size_t strip_len = (rem < 64u) ? rem : 64u;
        uint8_t* d_stripe = ctx->d_table_64 + static_cast<size_t>(s) * d_stride;
        bool ok = false;
        if constexpr (sizeof(ColIdx) == 2u) {
            ok = ctx->kt->solve_strip_64_u16(
                reinterpret_cast<const Wh3SparseStripPlanU16*>(ctx->plan),
                ctx->src_ptrs, off, strip_len, d_stripe, w_buf, shared, ab_buf);
        } else {
            ok = ctx->kt->solve_strip_64_u32(
                reinterpret_cast<const Wh3SparseStripPlanU32*>(ctx->plan),
                ctx->src_ptrs, off, strip_len, d_stripe, w_buf, shared, ab_buf);
        }
        if (!ok) {
            ctx->worker_ok[worker_idx] = 0u;
            return;
        }
    }
    ctx->worker_ok[worker_idx] = 1u;
}

template <typename ColIdx>
struct EmitBatchWorkerCtx {
    const Wh3EncoderBase* enc;
    const ColIdx*         c2s;
    RepairIds repair_ids;
    RepairOutput repairs_out;
    uint32_t              count;
    uint32_t              num_tasks;
    uint8_t*              task_ok;
};

inline uint32_t repair_emit_flags(uint32_t k) noexcept {
    return k > (1u << 20) / 64u ? WH3_EMIT_FLAG_PREFETCH : 0u;
}

template <typename ColIdx>
WH3_NOINLINE void emit_batch_range(const Wh3EncoderBase* enc,
                                   const ColIdx* c2s,
                                   RepairIds repair_ids,
                                   RepairOutput repairs_out,
                                   uint32_t beg,
                                   uint32_t end,
                                   bool* out_ok) noexcept {
    // 100% const-pure on `enc` (TSan-safe concurrent calls!) with <= 1.6 KiB local stack (<< 12 KiB 63T cap).
    // Serpentine (boustrophedon) strip traversal (`21..0`, `0..21`, ...) prevents 32 MiB L3 LRU cyclical-scan
    // thrashing at K = 16,384 (where d_table_64 = 25.5 MiB + batch_buf = 5.8 MiB sits right at the 32 MiB L3 cliff!).
    constexpr uint32_t kMaxSub = 72u; // >= ceil(4096/63)=65 & ceil(8192/63)/2=65 -> 1-2 sweeps instead of 2-3!
    ColIdx local_cols[kMaxSub * 6u]; // <= 1,536 B
    uint32_t rej[kMaxSub];           // 256 B

    const Wh3PcParams& pm    = enc->pm;
    const Wh3PrfKeys& keys   = enc->keys;
    const Wh3KernelTable& kt = *enc->kernels;
    const uint32_t deg       = pm.rule.max_supp_deg;
    const size_t d_stride    = static_cast<size_t>(pm.n) * 64u;
    const uint32_t u64_bytes = enc->num_u64_lanes * 8u;
    const bool page_aliased  = ((enc->block_bytes & 4095u) == 0u) && (enc->block_bytes < 32768u) && (enc->num_strips_64 >= 16u);
    const uint32_t sub_step  = page_aliased ? 8u : ((pm.n <= 4608u) ? kMaxSub : 36u);
    bool rev_strips          = (enc->num_strips_64 > 1u); // start at s = num_strips_64-1 (MRU-hot from encoder init!)

    uint32_t cnt = 0u;
    for (uint32_t p = beg; p < end; p += cnt) {
        cnt = (end - p < sub_step) ? (end - p) : sub_step;
        size_t rej_cnt = 0u;
        if constexpr (sizeof(ColIdx) == 2u) {
            kt.sample_pc_support_retry0_u16(
                keys.sup_k0, keys.sup_k1, &pm.rule,
                repair_ids.at(p), repair_ids.first + p, cnt,
                reinterpret_cast<uint16_t*>(local_cols), rej, &rej_cnt);
        } else {
            kt.sample_pc_support_retry0_u32(
                keys.sup_k0, keys.sup_k1, &pm.rule,
                repair_ids.at(p), repair_ids.first + p, cnt,
                reinterpret_cast<uint32_t*>(local_cols), rej, &rej_cnt);
        }
        for (size_t r = 0u; r < rej_cnt; ++r) {
            const uint32_t b = rej[r];
            ColIdx tmp[6]{};
            uint8_t actual_deg = 0u;
            bool ok = false;
            if constexpr (sizeof(ColIdx) == 2u) {
                ok = wh3_sample_pc_support_u16(
                    pm, keys, repair_ids[p + b], reinterpret_cast<uint16_t*>(tmp), &actual_deg);
            } else {
                ok = wh3_sample_pc_support_u32(
                    pm, keys, repair_ids[p + b], reinterpret_cast<uint32_t*>(tmp), &actual_deg);
            }
            if (!ok) {
                *out_ok = false;
                return;
            }
            ColIdx* dst = local_cols + static_cast<size_t>(b) * deg;
            for (uint32_t j = 0u; j < actual_deg; ++j) dst[j] = tmp[j];
            if (deg == 6u && actual_deg == 5u) dst[5] = col_sentinel<ColIdx>();
        }

        if (c2s != nullptr) {
            const size_t total_elems = static_cast<size_t>(cnt) * deg;
            if (deg == 5u) {
                for (size_t i = 0u; i < total_elems; ++i) local_cols[i] = c2s[local_cols[i]];
            } else {
                for (size_t i = 0u; i < total_elems; ++i) {
                    const ColIdx c = local_cols[i];
                    if (c != col_sentinel<ColIdx>()) local_cols[i] = c2s[c];
                }
            }
        }

        for (uint32_t si = 0u; si < enc->num_strips_64; ++si) {
            const uint32_t s = rev_strips ? (enc->num_strips_64 - 1u - si) : si;
            const size_t off = static_cast<size_t>(s) * 64u;
            const size_t rem = static_cast<size_t>(u64_bytes) - off;
            const size_t sl  = (rem < 64u) ? rem : 64u;
            const uint8_t* d_stripe = enc->d_table_64 + static_cast<size_t>(s) * d_stride;
            if constexpr (sizeof(ColIdx) == 2u) {
                kt.emit_sparse_64_u16(
                    d_stripe, reinterpret_cast<const uint16_t*>(local_cols),
                    nullptr, cnt, deg | repair_emit_flags(pm.k), nullptr, repairs_out[p], repairs_out.stride, off, sl);
            } else {
                kt.emit_sparse_64_u32(
                    d_stripe, reinterpret_cast<const uint32_t*>(local_cols),
                    nullptr, cnt, deg | repair_emit_flags(pm.k), nullptr, repairs_out[p], repairs_out.stride, off, sl);
            }
        }
        rev_strips = !rev_strips;
        if (enc->tail_bytes > 0u) {
            emit_tail_lane_impl<ColIdx>(
                enc->d_tail, local_cols, nullptr, cnt, deg,
                nullptr, repairs_out[p], repairs_out.stride, u64_bytes, enc->tail_bytes);
        }
    }
    *out_ok = true;
}

struct RepairSuppPrefixHdr {
    uint32_t              magic;
    std::atomic<uint32_t> cached_count;
    uint8_t               pad[56];
};
static_assert(sizeof(RepairSuppPrefixHdr) == 64u, "64B cache-line header");
inline constexpr uint32_t kRepairSuppPrefixMagic = 0x57335253u; // "W3RS"

template <typename ColIdx>
bool sample_and_remap_repair_span_raw(const Wh3PcParams& pm,
                                      const Wh3PrfKeys& keys,
                                      const Wh3KernelTable& kt,
                                      const ColIdx* c2s,
                                      const uint32_t* opt_repair_ids,
                                      uint32_t seq_id_base,
                                      uint32_t count,
                                      ColIdx* dst_cols) noexcept {
    constexpr uint32_t kSamp = 128u;
    uint32_t rej[kSamp];
    const uint32_t deg = pm.rule.max_supp_deg;

    uint32_t scnt = 0u;
    for (uint32_t sp = 0u; sp < count; sp += scnt) {
        scnt                     = (count - sp < kSamp) ? (count - sp) : kSamp;
        const uint32_t* ids_arg  = (opt_repair_ids != nullptr) ? (opt_repair_ids + sp) : nullptr;
        const uint32_t  base_arg = (opt_repair_ids != nullptr) ? 0u : (seq_id_base + sp);
        ColIdx* dst_base         = dst_cols + static_cast<size_t>(sp) * deg;
        size_t rej_cnt           = 0u;
        if constexpr (sizeof(ColIdx) == 2u) {
            kt.sample_pc_support_retry0_u16(
                keys.sup_k0, keys.sup_k1, &pm.rule,
                ids_arg, base_arg, scnt,
                reinterpret_cast<uint16_t*>(dst_base), rej, &rej_cnt);
        } else {
            kt.sample_pc_support_retry0_u32(
                keys.sup_k0, keys.sup_k1, &pm.rule,
                ids_arg, base_arg, scnt,
                reinterpret_cast<uint32_t*>(dst_base), rej, &rej_cnt);
        }
        for (size_t r = 0u; r < rej_cnt; ++r) {
            const uint32_t b   = rej[r];
            const uint32_t pid = (opt_repair_ids != nullptr) ? opt_repair_ids[sp + b] : (seq_id_base + sp + b);
            ColIdx tmp[6]{};
            uint8_t actual_deg = 0u;
            bool ok = false;
            if constexpr (sizeof(ColIdx) == 2u) {
                ok = wh3_sample_pc_support_u16(pm, keys, pid, reinterpret_cast<uint16_t*>(tmp), &actual_deg);
            } else {
                ok = wh3_sample_pc_support_u32(pm, keys, pid, reinterpret_cast<uint32_t*>(tmp), &actual_deg);
            }
            if (!ok) return false;
            ColIdx* dst = dst_base + static_cast<size_t>(b) * deg;
            for (uint32_t j = 0u; j < actual_deg; ++j) dst[j] = tmp[j];
            if (deg == 6u && actual_deg == 5u) dst[5] = col_sentinel<ColIdx>();
        }
        if (c2s != nullptr) {
            const size_t sub_elems = static_cast<size_t>(scnt) * deg;
            if (deg == 5u) {
                for (size_t i = 0u; i < sub_elems; ++i) dst_base[i] = c2s[dst_base[i]];
            } else {
                for (size_t i = 0u; i < sub_elems; ++i) {
                    const ColIdx c = dst_base[i];
                    if (c != col_sentinel<ColIdx>()) dst_base[i] = c2s[c];
                }
            }
        }
    }
    return true;
}

template <typename ColIdx>
inline bool sample_and_remap_repair_span(const Wh3EncoderBase* enc,
                                         const ColIdx* c2s,
                                         const uint32_t* opt_repair_ids,
                                         uint32_t seq_id_base,
                                         uint32_t count,
                                         ColIdx* dst_cols) noexcept {
    return sample_and_remap_repair_span_raw<ColIdx>(
        enc->pm, enc->keys, *enc->kernels, c2s, opt_repair_ids, seq_id_base, count, dst_cols);
}

template <typename ColIdx>
WH3_NOINLINE void emit_from_precomputed_cols_1t_wide(const Wh3EncoderBase* enc,
                                                     const ColIdx* pre_cols,
                                                     uint32_t outer_cap,
                                                     uint32_t rel_id0,
                                                     RepairOutput repairs_out,
                                                     uint32_t count) noexcept {
    const Wh3PcParams& pm    = enc->pm;
    const Wh3KernelTable& kt = *enc->kernels;
    const uint32_t deg       = pm.rule.max_supp_deg;
    const bool stream_nt_1t  = (enc->block_bytes <= 4096u) &&
                               ((enc->block_bytes & 63u) == 0u) &&
                               (enc->num_strips_64 > 1u) &&
                               (static_cast<uint64_t>(count) * enc->block_bytes >= (4ULL << 20));
    const size_t d_stride    = static_cast<size_t>(pm.n) * 64u;
    const uint32_t u64_bytes = enc->num_u64_lanes * 8u;
    const auto multi_fn = [&]() noexcept {
        if constexpr (sizeof(ColIdx) == 2u) return select_wh3_multi_stripes_u16(kt.isa_id);
        else                                return select_wh3_multi_stripes_u32(kt.isa_id);
    }();
    if constexpr (sizeof(ColIdx) == 2u) {
        if (multi_fn != nullptr && pm.k <= 128u && count >= 8u &&
            enc->block_bytes >= 8192u && (enc->block_bytes & 255u) == 0u && deg == 6u) {
            const bool want_nt_small = (static_cast<uint64_t>(count) * enc->block_bytes >= (32ULL << 20));
            multi_fn(enc->d_table_64, d_stride, pre_cols,
                     count, 6u, repairs_out.base, repairs_out.stride, 0u,
                     static_cast<uint32_t>(enc->block_bytes / 64u),
                     want_nt_small, want_nt_small);
            return;
        }
    }
    // Drain a stripe before evicting it when the table exceeds L3.
    // AVX-512 streaming stores can also keep an entire smaller source
    // stripe in L2 without allocating any destination lines there.
    const bool fits_l2 = d_stride <= (1u << 20);
    const bool tile_l2 = fits_l2 && stream_nt_1t &&
        (kt.isa_id == WirehairV3Isa_AVX512 || kt.isa_id == WirehairV3Isa_AVX512_GFNI);
    const bool tile_l3 = !fits_l2 && d_stride <= (24u << 20) &&
        static_cast<uint64_t>(enc->num_strips_64) * d_stride > (32ULL << 20);
    if (tile_l3 && count >= 256u && (deg == 5u || deg == 6u) && multi_fn != nullptr) {
        const uint32_t full_strips = u64_bytes / 64u;
        const uint32_t grp_s = (d_stride <= (5u << 20)) ? 4u : ((d_stride <= (10u << 20)) ? 2u : 1u);
        const bool want_nt_l3 = ((enc->block_bytes & 63u) == 0u) &&
                                (static_cast<uint64_t>(count) * enc->block_bytes >= (4ULL << 20));
        if (grp_s >= 2u && full_strips >= grp_s) {
            constexpr uint32_t kPktTile = 2048u;
            uint32_t s = 0u;
            for (; s + grp_s <= full_strips; s += grp_s) {
                const size_t off = static_cast<size_t>(s) * 64u;
                const uint8_t* d_base = enc->d_table_64 + static_cast<size_t>(s) * d_stride;
                for (uint32_t p0 = 0u; p0 < count; p0 += kPktTile) {
                    const uint32_t ocnt = (count - p0 < kPktTile) ? (count - p0) : kPktTile;
                    const bool is_last = (s + grp_s >= enc->num_strips_64) && (p0 + ocnt >= count);
                    const ColIdx* tile_cols = pre_cols + static_cast<size_t>(p0) * deg;
                    multi_fn(d_base, d_stride, tile_cols, ocnt, deg,
                             repairs_out[p0], repairs_out.stride, off, grp_s, want_nt_l3, is_last);
                }
            }
            for (; s < enc->num_strips_64; ++s) {
                const size_t off = static_cast<size_t>(s) * 64u;
                const size_t rem = static_cast<size_t>(u64_bytes) - off;
                const size_t sl  = (rem < 64u) ? rem : 64u;
                const uint8_t* d_stripe = enc->d_table_64 + static_cast<size_t>(s) * d_stride;
                for (uint32_t p0 = 0u; p0 < count; p0 += kPktTile) {
                    const uint32_t ocnt = (count - p0 < kPktTile) ? (count - p0) : kPktTile;
                    const bool is_final_nt = (s + 1u == enc->num_strips_64) && (p0 + ocnt >= count);
                    const uint32_t deg_arg = (sl == 64u && want_nt_l3)
                        ? (is_final_nt ? (deg | WH3_EMIT_FLAG_STREAM_NT)
                                       : (deg | WH3_EMIT_FLAG_STREAM_NT | WH3_EMIT_FLAG_STREAM_NT_NOFENCE))
                        : deg;
                    const ColIdx* tile_cols = pre_cols + static_cast<size_t>(p0) * deg;
                    if constexpr (sizeof(ColIdx) == 2u) {
                        kt.emit_sparse_64_u16(
                            d_stripe, reinterpret_cast<const uint16_t*>(tile_cols),
                            nullptr, ocnt, deg_arg | repair_emit_flags(pm.k), nullptr, repairs_out[p0], repairs_out.stride, off, sl);
                    } else {
                        kt.emit_sparse_64_u32(
                            d_stripe, reinterpret_cast<const uint32_t*>(tile_cols),
                            nullptr, ocnt, deg_arg | repair_emit_flags(pm.k), nullptr, repairs_out[p0], repairs_out.stride, off, sl);
                    }
                }
            }
            if (enc->tail_bytes > 0u) {
                emit_tail_lane_impl<ColIdx>(
                    enc->d_tail, pre_cols, nullptr, count, deg,
                    nullptr, repairs_out.base, repairs_out.stride, u64_bytes, enc->tail_bytes);
            }
            return;
        }
    }
    if (count >= 512u && (tile_l2 || tile_l3)) {
        constexpr uint32_t kL3Tile = 512u;
        for (uint32_t s = 0u; s < enc->num_strips_64; ++s) {
            const size_t off        = static_cast<size_t>(s) * 64u;
            const size_t rem        = static_cast<size_t>(u64_bytes) - off;
            const size_t sl         = (rem < 64u) ? rem : 64u;
            const uint8_t* d_stripe = enc->d_table_64 + static_cast<size_t>(s) * d_stride;
            uint32_t ocnt = 0u;
            for (uint32_t p0 = 0u; p0 < count; p0 += ocnt) {
                ocnt = (count - p0 < kL3Tile) ? (count - p0) : kL3Tile;
                const bool is_final_nt = (s + 1u == enc->num_strips_64) && (p0 + ocnt >= count);
                const uint32_t deg_arg = (sl == 64u && (stream_nt_1t ||
                    ((enc->block_bytes & 63u) == 0u && enc->block_bytes >= 32768u)))
                    ? (is_final_nt
                        ? (deg | WH3_EMIT_FLAG_STREAM_NT)
                        : (deg | WH3_EMIT_FLAG_STREAM_NT | WH3_EMIT_FLAG_STREAM_NT_NOFENCE))
                    : deg;
                const ColIdx* tile_cols = pre_cols + static_cast<size_t>(p0) * deg;
                if constexpr (sizeof(ColIdx) == 2u) {
                    kt.emit_sparse_64_u16(
                        d_stripe, reinterpret_cast<const uint16_t*>(tile_cols),
                        nullptr, ocnt, deg_arg | repair_emit_flags(pm.k), nullptr, repairs_out[p0], repairs_out.stride, off, sl);
                } else {
                    kt.emit_sparse_64_u32(
                        d_stripe, reinterpret_cast<const uint32_t*>(tile_cols),
                        nullptr, ocnt, deg_arg | repair_emit_flags(pm.k), nullptr, repairs_out[p0], repairs_out.stride, off, sl);
                }
            }
        }
        if (enc->tail_bytes > 0u) {
            emit_tail_lane_impl<ColIdx>(
                enc->d_tail, pre_cols, nullptr, count, deg,
                nullptr, repairs_out.base, repairs_out.stride, u64_bytes, enc->tail_bytes);
        }
        return;
    }
    bool rev_strips          = (enc->num_strips_64 > 1u) && (((rel_id0 / outer_cap) & 1u) == 0u);

    uint32_t ocnt = 0u;
    for (uint32_t p0 = 0u; p0 < count; p0 += ocnt) {
        ocnt                        = (count - p0 < outer_cap) ? (count - p0) : outer_cap;
        const bool     is_last_tile = (p0 + ocnt >= count);
        const ColIdx*  tile_cols    = pre_cols + static_cast<size_t>(p0) * deg;
        for (uint32_t si = 0u; si < enc->num_strips_64; ++si) {
            const bool is_final_nt = is_last_tile && (si + 1u == enc->num_strips_64);
            const uint32_t deg_arg = stream_nt_1t
                ? (is_final_nt
                    ? (deg | WH3_EMIT_FLAG_STREAM_NT)
                    : (deg | WH3_EMIT_FLAG_STREAM_NT | WH3_EMIT_FLAG_STREAM_NT_NOFENCE))
                : deg;
            const uint32_t s = rev_strips ? (enc->num_strips_64 - 1u - si) : si;
            const size_t off = static_cast<size_t>(s) * 64u;
            const size_t rem = static_cast<size_t>(u64_bytes) - off;
            const size_t sl  = (rem < 64u) ? rem : 64u;
            const uint8_t* d_stripe = enc->d_table_64 + static_cast<size_t>(s) * d_stride;
            if constexpr (sizeof(ColIdx) == 2u) {
                kt.emit_sparse_64_u16(
                    d_stripe, reinterpret_cast<const uint16_t*>(tile_cols),
                    nullptr, ocnt, deg_arg | repair_emit_flags(pm.k), nullptr, repairs_out[p0], repairs_out.stride, off, sl);
            } else {
                kt.emit_sparse_64_u32(
                    d_stripe, reinterpret_cast<const uint32_t*>(tile_cols),
                    nullptr, ocnt, deg_arg | repair_emit_flags(pm.k), nullptr, repairs_out[p0], repairs_out.stride, off, sl);
            }
        }
        rev_strips = !rev_strips;
        if (enc->tail_bytes > 0u) {
            emit_tail_lane_impl<ColIdx>(
                enc->d_tail, tile_cols, nullptr, ocnt, deg,
                nullptr, repairs_out[p0], repairs_out.stride, u64_bytes, enc->tail_bytes);
        }
    }
}

template <typename ColIdx>
WH3_NOINLINE void emit_batch_range_1t_wide(const Wh3EncoderBase* enc,
                                           const ColIdx* c2s,
                                           ColIdx* outer_cols,
                                           uint32_t outer_cap,
                                           RepairIds repair_ids,
                                           RepairOutput repairs_out,
                                           uint32_t count,
                                           bool* out_ok) noexcept {
    const uint32_t rel_id0 = (repair_ids[0] >= enc->K) ? (repair_ids[0] - enc->K) : repair_ids[0];
    uint32_t ocnt = 0u;
    for (uint32_t p0 = 0u; p0 < count; p0 += ocnt) {
        ocnt                    = (count - p0 < outer_cap) ? (count - p0) : outer_cap;
        const uint32_t* sub_ids = repair_ids.at(p0);
        const uint32_t base_id  = repair_ids[p0];
        bool is_seq = true;
        for (uint32_t i = 1u; sub_ids && i < ocnt; ++i) {
            if (sub_ids[i] != sub_ids[i - 1u] + 1u || sub_ids[i] <= sub_ids[i - 1u]) {
                is_seq = false;
                break;
            }
        }
        if (!sample_and_remap_repair_span<ColIdx>(
                enc, c2s, is_seq ? nullptr : sub_ids, base_id, ocnt, outer_cols)) {
            *out_ok = false;
            return;
        }
        // P2A-P2-18: Pass fixed `outer_cap` so `(rel_id0 + p0) / outer_cap` preserves serpentine parity on final partial tile!
        emit_from_precomputed_cols_1t_wide<ColIdx>(
            enc, outer_cols, outer_cap, rel_id0 + p0, repairs_out.slice(p0), ocnt);
    }
    *out_ok = true;
}

template <typename ColIdx>
struct ParallelPrefixSampleCtx {
    const Wh3EncoderBase* enc;
    const ColIdx*         c2s;
    ColIdx*               dst_base;
    uint32_t              seq_id_base;
    uint32_t              total_count;
    uint32_t              num_tasks;
    uint8_t*              task_ok;
};

template <typename ColIdx>
WH3_NOINLINE void parallel_prefix_sample_worker(void* raw_ctx, uint32_t task_idx) noexcept {
    auto* ctx = static_cast<ParallelPrefixSampleCtx<ColIdx>*>(raw_ctx);
    const uint32_t beg = static_cast<uint32_t>((static_cast<uint64_t>(ctx->total_count) * task_idx) / ctx->num_tasks);
    const uint32_t end = static_cast<uint32_t>((static_cast<uint64_t>(ctx->total_count) * (task_idx + 1u)) / ctx->num_tasks);
    bool ok = true;
    if (end > beg) {
        const size_t deg = ctx->enc->pm.rule.max_supp_deg;
        ok = sample_and_remap_repair_span<ColIdx>(
            ctx->enc, ctx->c2s, nullptr, ctx->seq_id_base + beg, end - beg,
            ctx->dst_base + static_cast<size_t>(beg) * deg);
    }
    ctx->task_ok[task_idx] = ok ? 1u : 0u;
}

template <typename ColIdx>
bool sample_parallel_range(const Wh3EncoderBase* enc, const ColIdx* c2s,
                           uint32_t first, uint32_t count, ColIdx* cols, uint32_t nt) noexcept {
    uint8_t task_ok[64]{};
    ParallelPrefixSampleCtx<ColIdx> ctx{enc, c2s, cols, first, count, nt, task_ok};
    enc->exec.parallel_for(enc->exec.exec_ctx, nt, &parallel_prefix_sample_worker<ColIdx>, &ctx);
    for (uint32_t t = 0; t < nt; ++t) {
        if (!task_ok[t]) return false;
    }
    return true;
}

template <typename ColIdx>
struct EmitStripOwnedWorkerCtx {
    const Wh3EncoderBase* enc;
    const ColIdx*         pre_cols;
    RepairOutput repairs_out;
    uint32_t              count;
    uint32_t              num_tasks;
};

template <typename ColIdx>
WH3_NOINLINE void emit_strip_owned_worker(void* raw_ctx, uint32_t task_idx) noexcept {
    auto* ctx = static_cast<EmitStripOwnedWorkerCtx<ColIdx>*>(raw_ctx);
    const Wh3EncoderBase* enc = ctx->enc;
    const Wh3PcParams& pm     = enc->pm;
    const Wh3KernelTable& kt  = *enc->kernels;
    const uint32_t deg        = pm.rule.max_supp_deg;
    const uint32_t n_strips   = enc->num_strips_64;
    const uint32_t s_beg      = static_cast<uint32_t>((static_cast<uint64_t>(n_strips) * task_idx) / ctx->num_tasks);
    const uint32_t s_end      = static_cast<uint32_t>((static_cast<uint64_t>(n_strips) * (task_idx + 1u)) / ctx->num_tasks);
    const size_t   d_stride   = static_cast<size_t>(pm.n) * 64u;
    const uint32_t u64_bytes  = enc->num_u64_lanes * 8u;
    const uint32_t count      = ctx->count;
    const bool allow_nt       = (enc->block_bytes >= 32768u) &&
                                ((enc->block_bytes & 63u) == 0u) &&
                                (static_cast<uint64_t>(count) * enc->block_bytes >= (8ULL << 20));
    constexpr uint32_t kTile  = 512u;

    for (uint32_t s = s_beg; s < s_end; ++s) {
        const size_t off = static_cast<size_t>(s) * 64u;
        const size_t rem = static_cast<size_t>(u64_bytes) - off;
        const size_t sl  = (rem < 64u) ? rem : 64u;
        const uint32_t deg_flags = (allow_nt && sl == 64u) ? (deg | WH3_EMIT_FLAG_STREAM_NT) : deg;
        const uint8_t* d_stripe  = enc->d_table_64 + static_cast<size_t>(s) * d_stride;
        uint32_t ocnt = 0u;
        for (uint32_t p0 = 0u; p0 < count; p0 += ocnt) {
            ocnt                    = (count - p0 < kTile) ? (count - p0) : kTile;
            const ColIdx* tile_cols = ctx->pre_cols + static_cast<size_t>(p0) * deg;
            if constexpr (sizeof(ColIdx) == 2u) {
                kt.emit_sparse_64_u16(
                    d_stripe, reinterpret_cast<const uint16_t*>(tile_cols),
                    nullptr, ocnt, deg_flags | repair_emit_flags(pm.k), nullptr, ctx->repairs_out[p0], ctx->repairs_out.stride, off, sl);
            } else {
                kt.emit_sparse_64_u32(
                    d_stripe, reinterpret_cast<const uint32_t*>(tile_cols),
                    nullptr, ocnt, deg_flags | repair_emit_flags(pm.k), nullptr, ctx->repairs_out[p0], ctx->repairs_out.stride, off, sl);
            }
        }
    }
    if (task_idx + 1u == ctx->num_tasks && enc->tail_bytes > 0u) {
        emit_tail_lane_impl<ColIdx>(
            enc->d_tail, ctx->pre_cols, nullptr, count, deg,
            nullptr, ctx->repairs_out.base, ctx->repairs_out.stride, u64_bytes, enc->tail_bytes);
    }
}

template <typename ColIdx>
struct EmitWaveSharedL3Ctx {
    const Wh3EncoderBase* enc;
    const ColIdx*         pre_cols;
    RepairOutput          repairs_out;
    uint32_t              count;
    uint32_t              num_tasks;
    uint32_t              s_beg;
    uint32_t              s_cnt;
    bool                  want_nt;
    bool                  is_last_wave;
};

template <typename ColIdx>
WH3_NOINLINE void emit_wave_shared_l3_worker(void* raw_ctx, uint32_t task_idx) noexcept {
    auto* ctx = static_cast<EmitWaveSharedL3Ctx<ColIdx>*>(raw_ctx);
    const Wh3EncoderBase* enc = ctx->enc;
    const Wh3PcParams& pm     = enc->pm;
    const Wh3KernelTable& kt  = *enc->kernels;
    const uint32_t deg        = pm.rule.max_supp_deg;
    const uint32_t p_beg      = static_cast<uint32_t>((static_cast<uint64_t>(ctx->count) * task_idx) / ctx->num_tasks);
    const uint32_t p_end      = static_cast<uint32_t>((static_cast<uint64_t>(ctx->count) * (task_idx + 1u)) / ctx->num_tasks);
    if (p_end <= p_beg) return;
    const uint32_t p_cnt      = p_end - p_beg;
    const size_t   d_stride   = static_cast<size_t>(pm.n) * 64u;
    const uint32_t u64_bytes  = enc->num_u64_lanes * 8u;
    const ColIdx*  sub_cols   = ctx->pre_cols + static_cast<size_t>(p_beg) * deg;

    const auto multi_fn = [&]() noexcept {
        if constexpr (sizeof(ColIdx) == 2u) return select_wh3_multi_stripes_u16(kt.isa_id);
        else                                return select_wh3_multi_stripes_u32(kt.isa_id);
    }();
    if ((deg == 5u || (deg == 6u && p_cnt >= 8u)) && multi_fn != nullptr &&
        (static_cast<size_t>(ctx->s_beg + ctx->s_cnt) * 64u <= u64_bytes)) {
        const size_t off = static_cast<size_t>(ctx->s_beg) * 64u;
        const uint8_t* d_base = enc->d_table_64 + static_cast<size_t>(ctx->s_beg) * d_stride;
        multi_fn(d_base, d_stride, sub_cols, p_cnt, deg,
                 ctx->repairs_out[p_beg], ctx->repairs_out.stride, off, ctx->s_cnt,
                 ctx->want_nt, /*fence_nt=*/true);
        if (ctx->is_last_wave && enc->tail_bytes > 0u) {
            emit_tail_lane_impl<ColIdx>(
                enc->d_tail, sub_cols, nullptr, p_cnt, deg,
                nullptr, ctx->repairs_out[p_beg], ctx->repairs_out.stride, u64_bytes, enc->tail_bytes);
        }
        return;
    }
    for (uint32_t g = 0u; g < ctx->s_cnt; ++g) {
        const uint32_t s = ctx->s_beg + g;
        const size_t off = static_cast<size_t>(s) * 64u;
        const size_t rem = static_cast<size_t>(u64_bytes) - off;
        const size_t sl  = (rem < 64u) ? rem : 64u;
        const bool is_final = (g + 1u == ctx->s_cnt);
        const uint32_t deg_flags = (ctx->want_nt && sl == 64u)
            ? (is_final ? (deg | WH3_EMIT_FLAG_STREAM_NT)
                        : (deg | WH3_EMIT_FLAG_STREAM_NT | WH3_EMIT_FLAG_STREAM_NT_NOFENCE))
            : deg;
        const uint8_t* d_stripe = enc->d_table_64 + static_cast<size_t>(s) * d_stride;
        if constexpr (sizeof(ColIdx) == 2u) {
            kt.emit_sparse_64_u16(
                d_stripe, reinterpret_cast<const uint16_t*>(sub_cols),
                nullptr, p_cnt, deg_flags | repair_emit_flags(pm.k), nullptr, ctx->repairs_out[p_beg], ctx->repairs_out.stride, off, sl);
        } else {
            kt.emit_sparse_64_u32(
                d_stripe, reinterpret_cast<const uint32_t*>(sub_cols),
                nullptr, p_cnt, deg_flags | repair_emit_flags(pm.k), nullptr, ctx->repairs_out[p_beg], ctx->repairs_out.stride, off, sl);
        }
    }
    if (ctx->is_last_wave && enc->tail_bytes > 0u) {
        emit_tail_lane_impl<ColIdx>(
            enc->d_tail, sub_cols, nullptr, p_cnt, deg,
            nullptr, ctx->repairs_out[p_beg], ctx->repairs_out.stride, u64_bytes, enc->tail_bytes);
    }
}

template <typename ColIdx>
struct EmitPrecomputedPacketWorkerCtx {
    const Wh3EncoderBase* enc;
    const ColIdx*         pre_cols;
    RepairOutput repairs_out;
    uint32_t              rel_id0;
    uint32_t              count;
    uint32_t              num_tasks;
};

template <typename ColIdx>
WH3_NOINLINE void emit_precomputed_packet_worker(void* raw_ctx, uint32_t task_idx) noexcept {
    auto* ctx = static_cast<EmitPrecomputedPacketWorkerCtx<ColIdx>*>(raw_ctx);
    const uint32_t beg = static_cast<uint32_t>((static_cast<uint64_t>(ctx->count) * task_idx) / ctx->num_tasks);
    const uint32_t end = static_cast<uint32_t>((static_cast<uint64_t>(ctx->count) * (task_idx + 1u)) / ctx->num_tasks);
    if (end > beg) {
        const size_t deg = ctx->enc->pm.rule.max_supp_deg;
        const uint32_t tile_cap = (ctx->enc->K <= 4096u) ? 2048u : 4096u;
        emit_from_precomputed_cols_1t_wide<ColIdx>(
            ctx->enc, ctx->pre_cols + static_cast<size_t>(beg) * deg,
            tile_cap, ctx->rel_id0 + beg, ctx->repairs_out.slice(beg), end - beg);
    }
}

template <typename ColIdx>
WH3_NOINLINE void emit_batch_worker(void* raw_ctx, uint32_t task_idx) noexcept {
    auto* ctx = static_cast<EmitBatchWorkerCtx<ColIdx>*>(raw_ctx);
    const uint32_t beg = static_cast<uint32_t>((static_cast<uint64_t>(ctx->count) * task_idx) / ctx->num_tasks);
    const uint32_t end = static_cast<uint32_t>((static_cast<uint64_t>(ctx->count) * (task_idx + 1u)) / ctx->num_tasks);
    bool ok = true;
    if (end > beg) {
        emit_batch_range<ColIdx>(ctx->enc, ctx->c2s, ctx->repair_ids, ctx->repairs_out, beg, end, &ok);
    }
    ctx->task_ok[task_idx] = ok ? 1u : 0u;
}

enum class MissCacheMode : uint8_t {
    kFlatCols    = 0u, // flat u16 (lo+hi) or flat u32 (hi, Tier A)
    kPacked13    = 1u, // PackedEmit5_13 (64b lo + 1b hi bitmap)
    kPacked14    = 2u, // PackedEmit5_14 (64b lo + 8b hi6)
    kPacked19U32 = 3u  // PackedEmit5    (3 x 32b, Tier B/C)
};

struct Wh3ProjExtraRow {
    uint32_t orig_id;
    uint16_t miss_idx;
    uint16_t pad;
};

struct MissCacheView {
    MissCacheMode          mode             = MissCacheMode::kFlatCols;
    uint32_t               lo_cnt           = 0u;
    const uint16_t*        u16_lo           = nullptr;
    const uint16_t*        u16_hi           = nullptr;
    const uint32_t*        u32_flat         = nullptr;
    const uint64_t*        pack_lo64_lo     = nullptr;
    const uint64_t*        pack_lo64_hi     = nullptr;
    const uint64_t*        pack_hi1_bits    = nullptr;
    const uint8_t*         pack_hi6         = nullptr;
    const PackedEmit5*     pack_u32         = nullptr;
    const uint16_t*        miss_ids_u16     = nullptr;
    const uint32_t*        miss_ids_u32     = nullptr;
    const Wh3ProjExtraRow* proj_extra_rows  = nullptr;
    uint32_t               proj_extra_count = 0u;
    uint32_t               proj_p0          = 0u;
};

inline void apply_proj_extra_for_lane(const Wh3KernelTable& kt,
                                      const MissCacheView& mv,
                                      const uint8_t* d_stripe,
                                      const Wh3U128* d_tail,
                                      uint8_t* output_blocks,
                                      size_t block_bytes,
                                      size_t off,
                                      size_t sl_or_tail,
                                      bool is_tail) noexcept {
    if (mv.proj_extra_count == 0u) return;
    const uint32_t p0 = mv.proj_p0;
    if (is_tail) {
        const auto tb = static_cast<uint32_t>(sl_or_tail);
        for (uint32_t e = 0u; e < mv.proj_extra_count; ++e) {
            const Wh3ProjExtraRow ex = mv.proj_extra_rows[e];
            uint8_t* dst = output_blocks + static_cast<size_t>(ex.orig_id) * block_bytes + off;
            const Wh3U128 cur = wh3_tail_load(dst, tb);
            wh3_tail_store(dst, cur ^ d_tail[p0 + ex.miss_idx], tb);
        }
        return;
    }
    for (uint32_t e = 0u; e < mv.proj_extra_count; ++e) {
        const Wh3ProjExtraRow ex = mv.proj_extra_rows[e];
        kt.xor_row(output_blocks + static_cast<size_t>(ex.orig_id) * block_bytes + off,
                   d_stripe + static_cast<size_t>(p0 + ex.miss_idx) * 64u,
                   sl_or_tail);
    }
}

template <typename ColIdx>
struct DecodeStripWorkerCtx {
    const Wh3PcParams*                  pm;
    const Wh3PrfKeys*                   keys;
    const Wh3KernelTable*               kt;
    const Wh3SparseStripPlanT<ColIdx>*  plan;
    const ColIdx*                       c2s;
    const uint8_t* const*               input_ptrs;
    uint8_t*                            worker_full_base;
    size_t                              worker_full_stride;
    size_t                              d_stripe_bytes;
    size_t                              w_buf_bytes;
    size_t                              shared_bytes;
    uint8_t*                            opt_ab_buf;
    const MissCacheView*                miss_view;
    const uint64_t*                     sys_received_bits;
    uint32_t                            k;
    uint32_t                            miss_cnt;
    uint32_t                            cached_miss;
    uint32_t                            max_supp_deg;
    uint8_t*                            output_blocks;
    size_t                              block_bytes;
    uint32_t                            num_strips_64;
    uint32_t                            total_u64_bytes;
    uint32_t                            num_workers;
    uint32_t                            strip_group;
    uint8_t*                            worker_ok;
    const uint8_t* const*               staged_ptrs;
};

template <typename ColIdx>
bool emit_missing_blocks_for_lane_core(const Wh3PcParams& pm,
                                  const Wh3PrfKeys& keys,
                                  const Wh3KernelTable& kt,
                                  const ColIdx* c2s,
                                  const uint64_t* sys_received_bits,
                                  uint32_t k,
                                  uint32_t cached_miss,
                                  const MissCacheView& mv,
                                  const uint8_t* d_stripe,
                                  const Wh3U128* d_tail,
                                  uint8_t* output_blocks,
                                  size_t block_bytes,
                                  size_t off,
                                  size_t sl_or_tail,
                                  bool is_tail,
                                  bool allow_nt = true) noexcept {
    const uint32_t deg = pm.rule.max_supp_deg;
    // Stream via aligned non-temporal stores ONLY when allowed (not intra-CCD 8T wide-S K <= 4096 where
    // 8 cores saturating WC buffers contend on single-CCD memory controller!) AND total output exceeds 32 MiB L3!
    const uint64_t total_out_b = static_cast<uint64_t>(k) * block_bytes;
    const uint64_t miss_out_b  = static_cast<uint64_t>(cached_miss) * block_bytes;
    const size_t   d_str_b_est = static_cast<size_t>(pm.n) * 64u;
    const bool want_nt = allow_nt &&
                         !is_tail &&
                         (sl_or_tail == 64u) &&
                         ((block_bytes & 63u) == 0u) &&
                         (total_out_b > (32ULL << 20)) &&
                         ((block_bytes >= 32768u && miss_out_b >= (16ULL << 20)) ||
                          (d_str_b_est >= (4ULL << 20) && miss_out_b >= (32ULL << 20)));
    const uint32_t deg_flags = want_nt ? (deg | WH3_EMIT_FLAG_STREAM_NT) : deg;
    const bool direct_idx_isa =
        isa_direct_indices(kt.isa_id) || want_nt;

    // P2-OPT-01 + C-OPT-01: 256-record L1D-tiled 32-bit `miss_ids_u32` + flat column array path
    // (-50% metadata traffic vs 64-bit `miss_ptrs`, + aligned NT streaming stores for cold >= 8 MiB wide-S!):
    if (mv.mode == MissCacheMode::kFlatCols && mv.miss_ids_u32 != nullptr && mv.lo_cnt == 0u) {
        const ColIdx* flat_cols = (sizeof(ColIdx) == 2u)
            ? reinterpret_cast<const ColIdx*>(mv.u16_hi)
            : reinterpret_cast<const ColIdx*>(mv.u32_flat);
        if (is_tail) {
            emit_tail_lane_impl<ColIdx>(
                d_tail, flat_cols, mv.miss_ids_u32, cached_miss, deg,
                nullptr, output_blocks, block_bytes, off, static_cast<uint32_t>(sl_or_tail));
            return true;
        }
        if (direct_idx_isa) {
            constexpr uint32_t kWideTile = 256u;
            for (uint32_t base_m = 0u; base_m < cached_miss; base_m += kWideTile) {
                const uint32_t cnt = (cached_miss - base_m < kWideTile) ? (cached_miss - base_m) : kWideTile;
                const ColIdx* sub_c = flat_cols + static_cast<size_t>(base_m) * deg;
                if constexpr (sizeof(ColIdx) == 2u) {
                    kt.emit_sparse_64_u16(
                        d_stripe, reinterpret_cast<const uint16_t*>(sub_c), mv.miss_ids_u32 + base_m,
                        cnt, deg_flags, nullptr, output_blocks, block_bytes, off, sl_or_tail);
                } else {
                    kt.emit_sparse_64_u32(
                        d_stripe, reinterpret_cast<const uint32_t*>(sub_c), mv.miss_ids_u32 + base_m,
                        cnt, deg_flags, nullptr, output_blocks, block_bytes, off, sl_or_tail);
                }
            }
            return true;
        }
    }

    constexpr uint32_t kEmitChunk = 128u;
    void* chunk_ptrs[kEmitChunk];
    if (mv.mode == MissCacheMode::kFlatCols && mv.miss_ids_u32 != nullptr && mv.lo_cnt == 0u) {
        const ColIdx* flat_cols = (sizeof(ColIdx) == 2u)
            ? reinterpret_cast<const ColIdx*>(mv.u16_hi)
            : reinterpret_cast<const ColIdx*>(mv.u32_flat);
        for (uint32_t base_m = 0u; base_m < cached_miss; base_m += kEmitChunk) {
            const uint32_t cnt = (cached_miss - base_m < kEmitChunk) ? (cached_miss - base_m) : kEmitChunk;
            const uint32_t* sub_ids = mv.miss_ids_u32 + base_m;
            for (uint32_t j = 0u; j < cnt; ++j) {
                chunk_ptrs[j] = output_blocks + static_cast<size_t>(sub_ids[j]) * block_bytes;
            }
            const ColIdx* sub_c = flat_cols + static_cast<size_t>(base_m) * deg;
            if constexpr (sizeof(ColIdx) == 2u) {
                kt.emit_sparse_64_u16(
                    d_stripe, reinterpret_cast<const uint16_t*>(sub_c), nullptr,
                    cnt, deg_flags, chunk_ptrs, nullptr, 0u, off, sl_or_tail);
            } else {
                kt.emit_sparse_64_u32(
                    d_stripe, reinterpret_cast<const uint32_t*>(sub_c), nullptr,
                    cnt, deg_flags, chunk_ptrs, nullptr, 0u, off, sl_or_tail);
            }
        }
        return true;
    }

    ColIdx   chunk_cols[kEmitChunk * 6u];
    uint32_t chunk_dst[kEmitChunk + 32u];

    auto flush_emit_at = [&](const ColIdx* cols_ptr, const uint32_t* dst_ptr, uint32_t cnt) noexcept {
        if (is_tail) {
            emit_tail_lane_impl<ColIdx>(
                d_tail, cols_ptr, dst_ptr, cnt, deg,
                nullptr, output_blocks, block_bytes, off, static_cast<uint32_t>(sl_or_tail));
            return;
        }
        if (direct_idx_isa) {
            if constexpr (sizeof(ColIdx) == 2u) {
                kt.emit_sparse_64_u16(
                    d_stripe, reinterpret_cast<const uint16_t*>(cols_ptr), dst_ptr, cnt, deg_flags,
                    nullptr, output_blocks, block_bytes, off, sl_or_tail);
            } else {
                kt.emit_sparse_64_u32(
                    d_stripe, reinterpret_cast<const uint32_t*>(cols_ptr), dst_ptr, cnt, deg_flags,
                    nullptr, output_blocks, block_bytes, off, sl_or_tail);
            }
            return;
        }
        for (uint32_t j = 0u; j < cnt; ++j) {
            chunk_ptrs[j] = output_blocks + static_cast<size_t>(dst_ptr[j]) * block_bytes;
        }
        if constexpr (sizeof(ColIdx) == 2u) {
            kt.emit_sparse_64_u16(
                d_stripe, reinterpret_cast<const uint16_t*>(cols_ptr), nullptr, cnt, deg_flags,
                chunk_ptrs, nullptr, 0u, off, sl_or_tail);
        } else {
            kt.emit_sparse_64_u32(
                d_stripe, reinterpret_cast<const uint32_t*>(cols_ptr), nullptr, cnt, deg_flags,
                chunk_ptrs, nullptr, 0u, off, sl_or_tail);
        }
    };

    auto unpack_chunk_cols = [&](uint32_t base_m, uint32_t cnt) noexcept -> const ColIdx* {
        if constexpr (sizeof(ColIdx) == 2u) {
            uint16_t* dst16 = reinterpret_cast<uint16_t*>(chunk_cols);
            if (mv.mode == MissCacheMode::kPacked13) {
                for (uint32_t i = 0u; i < cnt; ++i) {
                    const uint32_t idx = base_m + i;
                    const uint64_t lo  = (idx < mv.lo_cnt)
                        ? mv.pack_lo64_lo[idx]
                        : mv.pack_lo64_hi[idx - mv.lo_cnt];
                    const uint32_t hi1 = static_cast<uint32_t>((mv.pack_hi1_bits[idx >> 6u] >> (idx & 63u)) & 1ULL);
                    unpack_emit5_13(lo, hi1, dst16 + i * 5u);
                }
                return chunk_cols;
            }
            if (mv.mode == MissCacheMode::kPacked14) {
                for (uint32_t i = 0u; i < cnt; ++i) {
                    const uint32_t idx = base_m + i;
                    const uint64_t lo  = (idx < mv.lo_cnt)
                        ? mv.pack_lo64_lo[idx]
                        : mv.pack_lo64_hi[idx - mv.lo_cnt];
                    unpack_emit5_14(lo, mv.pack_hi6[idx], dst16 + i * 5u);
                }
                return chunk_cols;
            }
        } else {
            if (mv.mode == MissCacheMode::kPacked19U32) {
                uint32_t* dst32 = reinterpret_cast<uint32_t*>(chunk_cols);
                for (uint32_t i = 0u; i < cnt; ++i) {
                    unpack_emit5(mv.pack_u32[base_m + i], dst32 + i * 5u);
                }
                return chunk_cols;
            }
        }
        return nullptr;
    };

    // OPT-08a Tier B (Pc32 PackedEmit5 + precomputed 32-bit `miss_ids_u32` -> 0 bitset scan, up to L<=75%!)
    if (mv.miss_ids_u32 != nullptr && mv.mode == MissCacheMode::kPacked19U32) {
        for (uint32_t base_m = 0u; base_m < cached_miss; base_m += kEmitChunk) {
            const uint32_t cnt = (cached_miss - base_m < kEmitChunk) ? (cached_miss - base_m) : kEmitChunk;
            const ColIdx* cols_ptr = unpack_chunk_cols(base_m, cnt);
            flush_emit_at(cols_ptr, mv.miss_ids_u32 + base_m, cnt);
        }
        return true;
    }

    auto flush_cached_span = [&](uint32_t base_m, const uint32_t* dst_ptr, uint32_t cnt) noexcept {
        if (cnt == 0u) return;
        if (mv.mode != MissCacheMode::kFlatCols) {
            const ColIdx* cols_ptr = unpack_chunk_cols(base_m, cnt);
            flush_emit_at(cols_ptr, dst_ptr, cnt);
            return;
        }
        if constexpr (sizeof(ColIdx) == 2u) {
            if (base_m < mv.lo_cnt) {
                if (base_m + cnt <= mv.lo_cnt) {
                    flush_emit_at(
                        reinterpret_cast<const ColIdx*>(mv.u16_lo + static_cast<size_t>(base_m) * deg),
                        dst_ptr, cnt);
                } else {
                    const uint32_t lo_take = mv.lo_cnt - base_m;
                    flush_emit_at(
                        reinterpret_cast<const ColIdx*>(mv.u16_lo + static_cast<size_t>(base_m) * deg),
                        dst_ptr, lo_take);
                    flush_emit_at(
                        reinterpret_cast<const ColIdx*>(mv.u16_hi),
                        dst_ptr + lo_take, cnt - lo_take);
                }
            } else {
                flush_emit_at(
                    reinterpret_cast<const ColIdx*>(mv.u16_hi + static_cast<size_t>(base_m - mv.lo_cnt) * deg),
                    dst_ptr, cnt);
            }
        }
    };

    if constexpr (sizeof(ColIdx) == 2u) {
        if (mv.miss_ids_u16 != nullptr) {
            for (uint32_t base_m = 0u; base_m < cached_miss; base_m += kEmitChunk) {
                const uint32_t cnt = (cached_miss - base_m < kEmitChunk) ? (cached_miss - base_m) : kEmitChunk;
                for (uint32_t i = 0u; i < cnt; ++i) chunk_dst[i] = mv.miss_ids_u16[base_m + i];
                flush_cached_span(base_m, chunk_dst, cnt);
            }
            return true;
        }
    }

    // Fast ctz64/blsr missing-ID scan (O(missing) bit extractions instead of 64 serial iterations/word!),
    // with arena-backed 16-bit `miss_ids_u16` + `kPacked19U32` bypass for Pc32 K <= 65,535:
    if constexpr (sizeof(ColIdx) == 4u) {
        if (mv.miss_ids_u16 != nullptr) {
            for (uint32_t base_m = 0u; base_m < cached_miss; base_m += kEmitChunk) {
                const uint32_t cnt = (cached_miss - base_m < kEmitChunk) ? (cached_miss - base_m) : kEmitChunk;
                for (uint32_t i = 0u; i < cnt; ++i) chunk_dst[i] = mv.miss_ids_u16[base_m + i];
                flush_cached_span(base_m, chunk_dst, cnt);
            }
            return true;
        }
    }
    uint32_t sub_n       = 0u;
    uint32_t cached_base = 0u;
    const uint32_t full_words = k >> 6u;
    for (uint32_t w = 0u; w < full_words; ++w) {
        uint64_t miss_mask = ~sys_received_bits[w];
        if (miss_mask == 0ULL) continue;
        const uint32_t base_id = w * 64u;
        while (miss_mask != 0ULL) {
            chunk_dst[sub_n++] = base_id + wh3_ctz64(miss_mask);
            miss_mask &= (miss_mask - 1ULL);
            if (sub_n == kEmitChunk) {
                if (cached_base + kEmitChunk > cached_miss) {
                    (void)keys; (void)c2s;
                    return false;
                }
                flush_cached_span(cached_base, chunk_dst, kEmitChunk);
                cached_base += kEmitChunk;
                sub_n = 0u;
            }
        }
    }
    for (uint32_t sys_id = full_words * 64u; sys_id < k; ++sys_id) {
        if (((sys_received_bits[sys_id >> 6u] >> (sys_id & 63u)) & 1ULL) == 0ULL) {
            chunk_dst[sub_n++] = sys_id;
            if (sub_n == kEmitChunk) {
                if (cached_base + kEmitChunk > cached_miss) return false;
                flush_cached_span(cached_base, chunk_dst, kEmitChunk);
                cached_base += kEmitChunk;
                sub_n = 0u;
            }
        }
    }
    if (sub_n > 0u) {
        if (cached_base + sub_n > cached_miss) return false;
        flush_cached_span(cached_base, chunk_dst, sub_n);
    }
    return true;
}

template <typename ColIdx>
bool emit_missing_blocks_for_lane(const Wh3PcParams& pm,
                                  const Wh3PrfKeys& keys,
                                  const Wh3KernelTable& kt,
                                  const ColIdx* c2s,
                                  const uint64_t* sys_received_bits,
                                  uint32_t k,
                                  uint32_t cached_miss,
                                  const MissCacheView& mv,
                                  const uint8_t* d_stripe,
                                  const Wh3U128* d_tail,
                                  uint8_t* output_blocks,
                                  size_t block_bytes,
                                  size_t off,
                                  size_t sl_or_tail,
                                  bool is_tail,
                                  bool allow_nt = true) noexcept {
    if (!emit_missing_blocks_for_lane_core<ColIdx>(
            pm, keys, kt, c2s, sys_received_bits, k, cached_miss, mv,
            d_stripe, d_tail, output_blocks, block_bytes, off, sl_or_tail, is_tail, allow_nt)) {
        return false;
    }
    apply_proj_extra_for_lane(kt, mv, d_stripe, d_tail, output_blocks, block_bytes, off, sl_or_tail, is_tail);
    return true;
}

template <typename ColIdx>
WH3_NOINLINE bool decode_worker_tail(const DecodeStripWorkerCtx<ColIdx>& ctx,
                                     uint8_t* base, uint32_t bytes) noexcept {
    const size_t db = ctx.d_stripe_bytes, wb = ctx.w_buf_bytes, sb = ctx.shared_bytes;
    auto* d = start_trivial_array<Wh3U128>(base, db / sizeof(Wh3U128));
    auto* w = wb ? start_trivial_array<Wh3U128>(base + db, wb / sizeof(Wh3U128)) : d + ctx.pm->n;
    auto* stage = start_trivial_array<Wh3U128>(base + db + wb, sb / sizeof(Wh3U128));
    auto* ab = start_trivial_array<Wh3U128>(
        ctx.opt_ab_buf ? ctx.opt_ab_buf : base + db + wb + sb, ctx.plan->h2_blk * 32u);
    auto solve = [&](auto src) {
        return solve_tail_lane_impl(ctx.plan, src, ctx.total_u64_bytes, bytes, d, w, stage, ab);
    };
    if (!(ctx.plan->slot_inputs ? solve(Wh3InputView{ctx.plan->slot_inputs}) : solve(ctx.input_ptrs)))
        return false;
    return ctx.miss_cnt == 0u || emit_missing_blocks_for_lane<ColIdx>(
        *ctx.pm, *ctx.keys, *ctx.kt, nullptr, ctx.sys_received_bits, ctx.k, ctx.cached_miss,
        *ctx.miss_view, nullptr, d, ctx.output_blocks, ctx.block_bytes, ctx.total_u64_bytes, bytes, true);
}

template <typename ColIdx>
WH3_NOINLINE void decode_strip_worker(void* raw_ctx, uint32_t worker_idx) noexcept {
    auto* ctx = static_cast<DecodeStripWorkerCtx<ColIdx>*>(raw_ctx);
    uint8_t* base = ctx->worker_full_base + static_cast<size_t>(worker_idx) * ctx->worker_full_stride;
    const auto tail = static_cast<uint32_t>(ctx->block_bytes - ctx->total_u64_bytes);
    if (tail && worker_idx + 1u == ctx->num_workers && !decode_worker_tail(*ctx, base, tail)) {
        ctx->worker_ok[worker_idx] = 0u;
        return;
    }
    const uint32_t s_beg = strip_boundary(ctx->num_strips_64, worker_idx, ctx->num_workers, tail != 0u);
    const uint32_t s_end = strip_boundary(ctx->num_strips_64, worker_idx + 1u, ctx->num_workers, tail != 0u);

    // Use the same store policy for grouped and single-stripe recovery.
    // Disable NT streaming when post-compaction output projection is active (`m <= 96` fits in L3
    // and `proj_extra_rows` may perform an in-cache XOR pass over pure-peeled missing blocks).
    const bool allow_nt = (ctx->plan->out_proj == nullptr) &&
#if defined(__aarch64__) || defined(_M_ARM64)
        // Keep single-worker NEON recovery in cache on every ARM64 platform.
        (ctx->num_workers > 1u || !isa_is_arm_neon(ctx->kt->isa_id)) &&
#endif
        !(ctx->num_workers > 1u && ctx->block_bytes >= 32768u && ctx->k <= 4096u);

    // 8-strip L2-grouped solve + 32-packet L1-DTLB tiled emission for small-K wide-S (defeating 64 KiB L2 set aliasing!):
    if (ctx->strip_group > 1u && ctx->w_buf_bytes == 0u) {
        uint8_t* shared = base + static_cast<size_t>(ctx->strip_group) * ctx->d_stripe_bytes;
        uint8_t* ab_buf = (ctx->opt_ab_buf != nullptr) ? ctx->opt_ab_buf : (shared + ctx->shared_bytes +
            group_bucket_bytes(ctx->strip_group, ctx->plan->m3_blk));
        const bool fast_flat = (ctx->miss_cnt > 0u) &&
                               (ctx->miss_view->mode == MissCacheMode::kFlatCols) &&
                               (ctx->miss_view->miss_ids_u32 != nullptr) &&
                               (ctx->miss_view->lo_cnt == 0u);
        const bool direct_idx =
            isa_direct_indices(ctx->kt->isa_id);
        const uint64_t total_out_b = static_cast<uint64_t>(ctx->k) * ctx->block_bytes;
        const uint64_t miss_out_b  = static_cast<uint64_t>(ctx->cached_miss) * ctx->block_bytes;
        const bool x86_mt_l3_spill = !isa_is_arm_neon(ctx->kt->isa_id) &&
                                     ctx->num_workers > 1u &&
                                     ctx->block_bytes >= 32768u &&
                                     miss_out_b >= (160ULL << 20);
        const bool want_nt_grp = ((isa_is_arm_neon(ctx->kt->isa_id) && allow_nt) || x86_mt_l3_spill) &&
                                 ((ctx->block_bytes & 63u) == 0u) &&
                                 (total_out_b > (32ULL << 20)) &&
                                 ((ctx->block_bytes >= 32768u && miss_out_b >= (16ULL << 20)) ||
                                  (ctx->d_stripe_bytes >= (4ULL << 20) && miss_out_b >= (32ULL << 20)));
        void* tile_ptrs[32];

        // K <= 512 fits eight independent stripes in L2. Preserve that loop
        // for short tapes where four simultaneous bucket updates cost more.
        const bool grouped = ctx->strip_group == 4u && sizeof(ColIdx) == 2u &&
            (direct_idx || isa_is_arm_neon(ctx->kt->isa_id)) && !ctx->plan->slot_inputs &&
            ctx->plan->reindexed_d_stripe && (ctx->plan->piv4_cols || ctx->plan->piv5_cols);
        auto four = *ctx->plan;
        four.group_four = 1u;
        const uint32_t eff_grp  = (ctx->staged_ptrs != nullptr && ctx->strip_group == 4u) ? 2u : ctx->strip_group;
        const size_t w_off_base = static_cast<size_t>(worker_idx) * ctx->worker_full_stride;
        for (uint32_t s = s_beg; s < s_end; s += eff_grp) {
            const uint32_t gc = (s_end - s < eff_grp) ? (s_end - s) : eff_grp;
            if (ctx->staged_ptrs != nullptr && eff_grp == 2u) {
                const uint32_t n_pkts = ctx->plan->pkt_count;
                const size_t src_off0 = static_cast<size_t>(s) * 64u;
                uint8_t* stage0       = base + 2u * ctx->d_stripe_bytes;
                const bool full_pair  = (src_off0 + static_cast<size_t>(gc) * 64u <= ctx->total_u64_bytes);
                for (uint32_t i = 0u; i < n_pkts; ++i) {
#if defined(__GNUC__) || defined(__clang__)
                    if (i + 8u < n_pkts) {
                        __builtin_prefetch(ctx->input_ptrs[i + 8u] + src_off0, 0, 3);
                    }
#endif
                    const uint8_t* sp_src = ctx->input_ptrs[i] + src_off0;
                    uint8_t* dst0         = stage0 + static_cast<size_t>(i) * 64u;
                    if (full_pair) {
                        std::memcpy(dst0, sp_src, 64u);
                        if (gc > 1u) std::memcpy(dst0 + ctx->d_stripe_bytes, sp_src + 64u, 64u);
                    } else {
                        for (uint32_t g = 0u; g < gc; ++g) {
                            const size_t off_g = static_cast<size_t>(s + g) * 64u;
                            const size_t rem_g = static_cast<size_t>(ctx->total_u64_bytes) - off_g;
                            const size_t sl_g  = (rem_g < 64u) ? rem_g : 64u;
                            std::memcpy(dst0 + static_cast<size_t>(g) * ctx->d_stripe_bytes,
                                        ctx->input_ptrs[i] + off_g, sl_g);
                        }
                    }
                }
                for (uint32_t g = 0u; g < gc; ++g) {
                    const size_t off   = static_cast<size_t>(s + g) * 64u;
                    const size_t rem   = static_cast<size_t>(ctx->total_u64_bytes) - off;
                    const size_t sl    = (rem < 64u) ? rem : 64u;
                    const size_t st_o  = w_off_base + static_cast<size_t>(2u + g) * ctx->d_stripe_bytes;
                    uint8_t* dg        = base + static_cast<size_t>(g) * ctx->d_stripe_bytes;
                    uint8_t* wg        = dg + static_cast<size_t>(ctx->plan->p0) * 64u;
                    bool ok = false;
                    if constexpr (sizeof(ColIdx) == 2u) {
                        ok = ctx->kt->solve_strip_64_u16(
                            reinterpret_cast<const Wh3SparseStripPlanU16*>(ctx->plan),
                            ctx->staged_ptrs, st_o, sl, dg, wg, shared, ab_buf);
                    } else {
                        ok = ctx->kt->solve_strip_64_u32(
                            reinterpret_cast<const Wh3SparseStripPlanU32*>(ctx->plan),
                            ctx->staged_ptrs, st_o, sl, dg, wg, shared, ab_buf);
                    }
                    if (!ok) {
                        ctx->worker_ok[worker_idx] = 0u;
                        return;
                    }
                }
            } else {
                for (uint32_t g = 0u; g < gc; ++g) {
                    if constexpr (sizeof(ColIdx) == 2u) {
                        if (grouped && g + 4u <= gc && size_t(s + g + 4u) * 64u <= ctx->total_u64_bytes) {
                            auto* dg = base + size_t(g) * ctx->d_stripe_bytes;
                            if (!ctx->kt->solve_strip_64_u16(&four, ctx->input_ptrs, size_t(s + g) * 64u,
                                    64u, dg, dg + four.p0 * 64u, shared, ab_buf)) {
                                ctx->worker_ok[worker_idx] = 0u;
                                return;
                            }
                            g += 3u;
                            continue;
                        }
                    }
                    const size_t off = static_cast<size_t>(s + g) * 64u;
                    const size_t rem = static_cast<size_t>(ctx->total_u64_bytes) - off;
                    const size_t sl  = (rem < 64u) ? rem : 64u;
                    uint8_t* dg = base + static_cast<size_t>(g) * ctx->d_stripe_bytes;
                    uint8_t* wg = dg + static_cast<size_t>(ctx->plan->p0) * 64u;
                    bool ok = false;
                    if constexpr (sizeof(ColIdx) == 2u) {
                        ok = ctx->kt->solve_strip_64_u16(
                            reinterpret_cast<const Wh3SparseStripPlanU16*>(ctx->plan),
                            ctx->input_ptrs, off, sl, dg, wg, shared, ab_buf);
                    } else {
                        ok = ctx->kt->solve_strip_64_u32(
                            reinterpret_cast<const Wh3SparseStripPlanU32*>(ctx->plan),
                            ctx->input_ptrs, off, sl, dg, wg, shared, ab_buf);
                    }
                    if (!ok) {
                        ctx->worker_ok[worker_idx] = 0u;
                        return;
                    }
                }
            }
            if (ctx->miss_cnt > 0u) {
                if (fast_flat) {
                    const ColIdx* flat_cols = (sizeof(ColIdx) == 2u)
                        ? reinterpret_cast<const ColIdx*>(ctx->miss_view->u16_hi)
                        : reinterpret_cast<const ColIdx*>(ctx->miss_view->u32_flat);
                    const uint32_t pkt_tile = (want_nt_grp && x86_mt_l3_spill) ? 4u : 32u;
                    for (uint32_t bm = 0u; bm < ctx->cached_miss; bm += pkt_tile) {
                        const uint32_t cnt = (ctx->cached_miss - bm < pkt_tile) ? (ctx->cached_miss - bm) : pkt_tile;
                        const bool is_last_pkt_tile = (bm + cnt >= ctx->cached_miss) && (s + gc >= s_end);
                        const uint32_t* sub_ids = ctx->miss_view->miss_ids_u32 + bm;
                        const ColIdx*   sub_c   = flat_cols + static_cast<size_t>(bm) * ctx->max_supp_deg;
                        if (!direct_idx) {
                            for (uint32_t j = 0u; j < cnt; ++j) {
                                tile_ptrs[j] = ctx->output_blocks + static_cast<size_t>(sub_ids[j]) * ctx->block_bytes;
                            }
                        }
                        for (uint32_t g = 0u; g < gc; ++g) {
                            const size_t off = static_cast<size_t>(s + g) * 64u;
                            const size_t rem = static_cast<size_t>(ctx->total_u64_bytes) - off;
                            const size_t sl  = (rem < 64u) ? rem : 64u;
                            const bool is_final_nt = is_last_pkt_tile && (g + 1u == gc);
                            const uint32_t deg_arg = (want_nt_grp && sl == 64u)
                                ? (is_final_nt
                                    ? (ctx->max_supp_deg | WH3_EMIT_FLAG_STREAM_NT)
                                    : (ctx->max_supp_deg | WH3_EMIT_FLAG_STREAM_NT | WH3_EMIT_FLAG_STREAM_NT_NOFENCE))
                                : ctx->max_supp_deg;
                            const uint8_t* dg = base + static_cast<size_t>(g) * ctx->d_stripe_bytes;
                            if (direct_idx) {
                                if constexpr (sizeof(ColIdx) == 2u) {
                                    ctx->kt->emit_sparse_64_u16(
                                        dg, reinterpret_cast<const uint16_t*>(sub_c), sub_ids,
                                        cnt, deg_arg, nullptr, ctx->output_blocks, ctx->block_bytes, off, sl);
                                } else {
                                    ctx->kt->emit_sparse_64_u32(
                                        dg, reinterpret_cast<const uint32_t*>(sub_c), sub_ids,
                                        cnt, deg_arg, nullptr, ctx->output_blocks, ctx->block_bytes, off, sl);
                                }
                            } else {
                                if constexpr (sizeof(ColIdx) == 2u) {
                                    ctx->kt->emit_sparse_64_u16(
                                        dg, reinterpret_cast<const uint16_t*>(sub_c), nullptr,
                                        cnt, deg_arg, tile_ptrs, nullptr, 0u, off, sl);
                                } else {
                                    ctx->kt->emit_sparse_64_u32(
                                        dg, reinterpret_cast<const uint32_t*>(sub_c), nullptr,
                                        cnt, deg_arg, tile_ptrs, nullptr, 0u, off, sl);
                                }
                            }
                        }
                    }
                    if (ctx->miss_view->proj_extra_count > 0u) {
                        for (uint32_t g = 0u; g < gc; ++g) {
                            const size_t off = static_cast<size_t>(s + g) * 64u;
                            const size_t rem = static_cast<size_t>(ctx->total_u64_bytes) - off;
                            const size_t sl  = (rem < 64u) ? rem : 64u;
                            const uint8_t* dg = base + static_cast<size_t>(g) * ctx->d_stripe_bytes;
                            apply_proj_extra_for_lane(*ctx->kt, *ctx->miss_view, dg, nullptr,
                                                      ctx->output_blocks, ctx->block_bytes, off, sl, false);
                        }
                    }
                } else {
                    for (uint32_t g = 0u; g < gc; ++g) {
                        const size_t off = static_cast<size_t>(s + g) * 64u;
                        const size_t rem = static_cast<size_t>(ctx->total_u64_bytes) - off;
                        const size_t sl  = (rem < 64u) ? rem : 64u;
                        const uint8_t* dg = base + static_cast<size_t>(g) * ctx->d_stripe_bytes;
                        if (!emit_missing_blocks_for_lane<ColIdx>(
                                *ctx->pm, *ctx->keys, *ctx->kt, ctx->c2s,
                                ctx->sys_received_bits, ctx->k, ctx->cached_miss,
                                *ctx->miss_view,
                                dg, nullptr, ctx->output_blocks, ctx->block_bytes,
                                off, sl, false, allow_nt)) {
                            ctx->worker_ok[worker_idx] = 0u;
                            return;
                        }
                    }
                }
            }
        }
        ctx->worker_ok[worker_idx] = 1u;
        return;
    }

    uint8_t* d_stripe = base;
    uint8_t* w_buf    = (ctx->w_buf_bytes == 0u)
        ? (d_stripe + static_cast<size_t>(ctx->plan->p0) * 64u)
        : (d_stripe + ctx->d_stripe_bytes);
    uint8_t* shared   = d_stripe + ctx->d_stripe_bytes + ctx->w_buf_bytes;
    uint8_t* ab_buf   = (ctx->opt_ab_buf != nullptr) ? ctx->opt_ab_buf : (shared + ctx->shared_bytes);

    for (uint32_t s = s_beg; s < s_end; ++s) {
        const size_t off = static_cast<size_t>(s) * 64u;
        const size_t rem = static_cast<size_t>(ctx->total_u64_bytes) - off;
        const size_t sl  = (rem < 64u) ? rem : 64u;

        bool ok = false;
        if constexpr (sizeof(ColIdx) == 2u) {
            ok = ctx->kt->solve_strip_64_u16(
                reinterpret_cast<const Wh3SparseStripPlanU16*>(ctx->plan),
                ctx->input_ptrs, off, sl, d_stripe, w_buf, shared, ab_buf);
        } else {
            ok = ctx->kt->solve_strip_64_u32(
                reinterpret_cast<const Wh3SparseStripPlanU32*>(ctx->plan),
                ctx->input_ptrs, off, sl, d_stripe, w_buf, shared, ab_buf);
        }
        if (!ok) {
            ctx->worker_ok[worker_idx] = 0u;
            return;
        }

        if (ctx->miss_cnt > 0u) {
            if (!emit_missing_blocks_for_lane<ColIdx>(
                    *ctx->pm, *ctx->keys, *ctx->kt, ctx->c2s,
                    ctx->sys_received_bits, ctx->k, ctx->cached_miss,
                    *ctx->miss_view,
                    d_stripe, nullptr, ctx->output_blocks, ctx->block_bytes,
                    off, sl, false, allow_nt)) {
                ctx->worker_ok[worker_idx] = 0u;
                return;
            }
        }
    }
    ctx->worker_ok[worker_idx] = 1u;
}

// ============================================================================
// Templated Encoder & Decoder Solve Pipelines
// ============================================================================

inline void compute_strip_resident_enc_params(const Wh3PcParams& pm,
                                              uint32_t num_u64_lanes,
                                              uint32_t num_strips_64,
                                              uint32_t max_workers,
                                              uint8_t& out_g_wave,
                                              uint32_t& out_nw_wave,
                                              uint32_t& out_supp_cap) noexcept {
    const uint32_t full_strips = num_u64_lanes / 8u;
    uint32_t g = 2u;
    if (pm.k <= 1024u) {
        g = 8u;
    } else if (pm.k <= 8192u) {
        g = 4u;
    } else {
        g = 2u;
    }
    if (full_strips == 0u) {
        g = (num_strips_64 > 0u) ? 1u : 0u;
    } else if (g > full_strips) {
        g = full_strips;
    }
    uint32_t nw = 1u;
    if (max_workers > 1u && full_strips >= g * 2u && g > 0u) {
        nw = effective_strip_workers(pm.k, num_strips_64, max_workers, true);
        const uint32_t max_by_waves = full_strips / g;
        if (nw > max_by_waves) nw = max_by_waves;
        const uint32_t max_by_mem = (pm.k > 65536u) ? 4u : ((pm.k > 16384u) ? 8u : 16u);
        if (nw > max_by_mem) nw = max_by_mem;
        while (nw > 1u && nw * (g + 1u) >= num_strips_64) {
            --nw;
        }
        if (nw == 0u) nw = 1u;
    }
    uint32_t supp_cap = (pm.k > 4096u) ? pm.k : 4096u;
    if (supp_cap > 65536u) supp_cap = 65536u;
    out_g_wave   = static_cast<uint8_t>(g);
    out_nw_wave  = nw;
    out_supp_cap = supp_cap;
}

template <typename ColIdx>
WirehairV3Result pc_encoder_compile_plan_impl(Wh3EncoderBase* enc) noexcept {
    Wh3BumpArena arena;
    arena.init(enc->plan_ws, enc->plan_ws_bytes);
    CompiledSystemT<ColIdx>* sys = nullptr;
    const uint32_t enc_comp_lim = isa_is_arm_neon(enc->kernels->isa_id)
        ? 64u
        : ((enc->num_strips_64 >= 64u ||
            (enc->num_strips_64 >= 16u && (enc->max_strip_workers == 1u || enc->K > 256u)))
               ? 1024u : 64u);
    const bool enc_part_schur_y = (sizeof(ColIdx) == 2u) && (enc->strip_resident != 0u);
    const WirehairV3Result rc = compile_pc_system<ColIdx>(
        enc->pm, enc->keys, *enc->kernels, &enc->exec,
        enc->pm.default_ucap, nullptr, enc->K, (enc->num_strips_64 >= 2u),
        enc_comp_lim, &arena, &sys, enc_part_schur_y);
    if (rc != WirehairV3_Success) {
        return (rc == WirehairV3_NeedMore) ? WirehairV3_BadSeed : rc;
    }
    if (enc->strip_resident) {
        const size_t sys_end64 = wh3_align_up_64(sys->sys_end_off);
        const auto* base_ws    = enc->plan_ws;
        if (enc->supp_scratch != nullptr &&
            base_ws + sys_end64 > static_cast<const uint8_t*>(enc->supp_scratch)) {
            return WirehairV3_BufferTooSmall;
        }
        enc->compiled_plan = sys;
        return WirehairV3_Success;
    }
    const size_t ptrs_bytes = wh3_align_up_64(static_cast<size_t>(enc->K) * sizeof(const uint8_t*));
    if (enc->K <= 1024u) {
        populate_encoder_sys_supp_cache<ColIdx>(
            enc->pm, sys, &arena, ptrs_bytes + sizeof(RepairSuppPrefixHdr) + 256u);
    }
    enc->compiled_plan = sys;
    // C-BUG-02 + P2-OPT-04: Permanently construct `RepairSuppPrefixHdr` (`64 B`) at `enc->plan_ws + sys_end64`!
    const size_t sys_end64  = wh3_align_up_64(sys->sys_end_off);
    const size_t plan_cap64 = enc->plan_ws_bytes & ~size_t{63u};
    if (plan_cap64 > ptrs_bytes && sys_end64 + sizeof(RepairSuppPrefixHdr) <= plan_cap64 - ptrs_bytes) {
        auto* hdr  = ::new (enc->plan_ws + sys_end64) RepairSuppPrefixHdr{};
        hdr->magic = kRepairSuppPrefixMagic;
        const size_t post_bytes = (plan_cap64 - ptrs_bytes) - (sys_end64 + sizeof(RepairSuppPrefixHdr));
        const size_t post_elems = post_bytes / sizeof(ColIdx);
        if (post_elems > 0u) {
            (void)start_trivial_array<ColIdx>(
                enc->plan_ws + sys_end64 + sizeof(RepairSuppPrefixHdr), post_elems);
        }
        hdr->cached_count.store(0u, std::memory_order_release);
    }
    return WirehairV3_Success;
}

template <typename ColIdx>
WirehairV3Result pc_encoder_encode_impl(Wh3EncoderBase* enc, const uint8_t* message) noexcept {
    enc->encoded_ready = false;
    if (enc->compiled_plan == nullptr || message == nullptr) return WirehairV3_NotReady;
    const auto* sys = static_cast<const CompiledSystemT<ColIdx>*>(enc->compiled_plan);
    const Wh3PcParams& pm = enc->pm;

    // WH-ALG-R4-01: Strip-Resident Schur encoder initialization (borrows caller `message`,
    // solves optional 16B `d_tail` once, and defers 64B strip solves to L3 waves during `emit_*`!).
    if (enc->strip_resident && !enc->use_direct_w) {
        if (enc->src_ptrs == nullptr) return WirehairV3_BufferTooSmall;
        enc->borrowed_msg = message;
        const uint32_t S = enc->block_bytes;
        if (enc->final_block_bytes < S) {
            const uint8_t* last_src = message + static_cast<size_t>(enc->K - 1u) * S;
            std::memcpy(enc->padded_last_blk, last_src, enc->final_block_bytes);
            std::memset(enc->padded_last_blk + enc->final_block_bytes, 0, S - enc->final_block_bytes);
        }
        const uint8_t* last_blk_ptr = (enc->final_block_bytes < S)
            ? enc->padded_last_blk
            : (message + static_cast<size_t>(enc->K - 1u) * S);
        if (sys->pkt_row_perm != nullptr) {
            const ColIdx* perm = sys->pkt_row_perm;
            const uint32_t km1 = enc->K - 1u;
            for (uint32_t i = 0u; i < enc->K; ++i) {
                const uint32_t orig_r = static_cast<uint32_t>(perm[i]);
                enc->src_ptrs[i] = (orig_r == km1) ? last_blk_ptr : (message + static_cast<size_t>(orig_r) * S);
            }
        } else {
            for (uint32_t i = 0u; i + 1u < enc->K; ++i) {
                enc->src_ptrs[i] = message + static_cast<size_t>(i) * S;
            }
            enc->src_ptrs[enc->K - 1u] = last_blk_ptr;
        }
        if (enc->tail_bytes > 0u) {
            const Wh3SparseStripPlanT<ColIdx> sp_t = make_strip_plan<ColIdx>(pm, *sys);
            const size_t h2_blk  = 2u * ((static_cast<size_t>(pm.h) + 7u) / 8u);
            const size_t q_blk   = (sys->q_blk > 1u) ? sys->q_blk : 1u;
            const size_t r_blk   = (sys->r_blk > 1u) ? sys->r_blk : 1u;
            const size_t w_buf_b = wh3_align_up_64(r_blk * 512u);
            const size_t e_buf_b = wh3_align_up_64(q_blk * 512u);
            const size_t bkt_b   = wh3_align_up_64(static_cast<size_t>(sys->m3_blk) * 512u);
            const size_t pen_1   = wh3_align_up_64((2u * static_cast<size_t>(pm.h) + 2u) * 64u);
            const size_t pen_2   = wh3_align_up_64(h2_blk * 512u);
            const size_t pen_b   = (pen_1 > pen_2) ? pen_1 : pen_2;
            const size_t comp_b  = (sp_t.composed_Z_panels != nullptr)
                ? wh3_align_up_64(((static_cast<size_t>(sys->pkt_count) + 7u) / 8u) * 512u)
                : 0u;
            size_t shared_b = e_buf_b;
            if (bkt_b > shared_b)  shared_b = bkt_b;
            if (pen_b > shared_b)  shared_b = pen_b;
            if (comp_b > shared_b) shared_b = comp_b;
            const size_t ab_b = wh3_align_up_64(h2_blk * 512u);
            auto* w_tail     = start_trivial_array<Wh3U128>(enc->exec_scratch, w_buf_b / sizeof(Wh3U128));
            auto* stage_tail = start_trivial_array<Wh3U128>(enc->exec_scratch + w_buf_b, shared_b / sizeof(Wh3U128));
            auto* ab_tail    = start_trivial_array<Wh3U128>(enc->exec_scratch + w_buf_b + shared_b, ab_b / sizeof(Wh3U128));
            if (!solve_tail_lane_impl<ColIdx>(&sp_t, enc->src_ptrs,
                                              static_cast<size_t>(enc->num_u64_lanes) * 8u,
                                              enc->tail_bytes, enc->d_tail,
                                              w_tail, stage_tail, ab_tail)) {
                return WirehairV3_BadSeed;
            }
        }
        enc->encoded_ready = true;
        return WirehairV3_Success;
    }

    // P-02 + B-12: Sub-microsecond Direct-Form W fastpath (`K <= 32`, arena-owned or borrowed source):
    // Skips solving `d_table_64` completely (0 B D-table!); solves only optional 16 B `d_tail[n]` when `S % 8 != 0`.
    if (enc->use_direct_w) {
        if (enc->src_ptrs == nullptr || enc->ext_plan == nullptr || enc->ext_plan->direct_w == nullptr) {
            return WirehairV3_NotReady;
        }
        const uint32_t S = enc->block_bytes;
        const size_t msg_b = static_cast<size_t>(enc->desc.message_bytes);
        if (enc->strip_resident) {
            enc->borrowed_msg = message;
            if (enc->final_block_bytes < S) {
                const uint8_t* last_src = message + static_cast<size_t>(enc->K - 1u) * S;
                std::memcpy(enc->padded_last_blk, last_src, enc->final_block_bytes);
                std::memset(enc->padded_last_blk + enc->final_block_bytes, 0, S - enc->final_block_bytes);
            }
            for (uint32_t j = 0u; j + 1u < enc->K; ++j) {
                enc->src_ptrs[j] = message + static_cast<size_t>(j) * S;
            }
            enc->src_ptrs[enc->K - 1u] = (enc->final_block_bytes < S)
                ? enc->padded_last_blk
                : (message + static_cast<size_t>(enc->K - 1u) * S);
        } else {
            std::memcpy(enc->owned_msg, message, msg_b);
            if (enc->final_block_bytes < S) {
                std::memset(enc->owned_msg + msg_b, 0, S - enc->final_block_bytes);
            }
            for (uint32_t j = 0u; j < enc->K; ++j) {
                enc->src_ptrs[j] = enc->owned_msg + static_cast<size_t>(j) * S;
            }
        }
        if (enc->tail_bytes > 0u) {
            const uint8_t* perm_ptrs[WH3_DIRECT_W_MAX_K];
            for (uint32_t i = 0u; i < enc->K; ++i) {
                const uint32_t orig_r = (sys->pkt_row_perm != nullptr)
                    ? static_cast<uint32_t>(sys->pkt_row_perm[i])
                    : i;
                perm_ptrs[i] = enc->src_ptrs[orig_r];
            }
            const Wh3SparseStripPlanT<ColIdx> sp_dw = make_strip_plan<ColIdx>(pm, *sys);
            const size_t h2_blk     = 2u * ((static_cast<size_t>(pm.h) + 7u) / 8u);
            const size_t q_blk      = (sys->q_blk > 1u) ? sys->q_blk : 1u;
            const size_t r_blk      = (sys->r_blk > 1u) ? sys->r_blk : 1u;
            const size_t w_64_b     = r_blk * 512u;
            const size_t w_buf_b    = wh3_align_up_64(w_64_b);
            const size_t e_buf_b    = wh3_align_up_64(q_blk * 512u);
            const size_t bkt_b      = wh3_align_up_64(static_cast<size_t>(sys->m3_blk) * 512u);
            const size_t pen_1      = wh3_align_up_64((2u * static_cast<size_t>(pm.h) + 2u) * 64u);
            const size_t pen_2      = wh3_align_up_64(h2_blk * 512u);
            const size_t pen_b      = (pen_1 > pen_2) ? pen_1 : pen_2;
            const size_t comp_b     = (sp_dw.composed_Z_panels != nullptr)
                ? wh3_align_up_64(((static_cast<size_t>(sys->pkt_count) + 7u) / 8u) * 512u)
                : 0u;
            size_t shared_b = e_buf_b;
            if (bkt_b > shared_b)  shared_b = bkt_b;
            if (pen_b > shared_b)  shared_b = pen_b;
            if (comp_b > shared_b) shared_b = comp_b;
            const size_t ab_b = wh3_align_up_64(h2_blk * 512u);
            auto* w_tail     = start_trivial_array<Wh3U128>(enc->exec_scratch, w_buf_b / sizeof(Wh3U128));
            auto* stage_tail = start_trivial_array<Wh3U128>(enc->exec_scratch + w_buf_b, shared_b / sizeof(Wh3U128));
            auto* ab_tail    = start_trivial_array<Wh3U128>(enc->exec_scratch + w_buf_b + shared_b, ab_b / sizeof(Wh3U128));
            if (!solve_tail_lane_impl<ColIdx>(&sp_dw, perm_ptrs,
                                              static_cast<size_t>(enc->num_u64_lanes) * 8u,
                                              enc->tail_bytes, enc->d_tail,
                                              w_tail, stage_tail, ab_tail)) {
                return WirehairV3_BadSeed;
            }
        }
        enc->encoded_ready = true;
        return WirehairV3_Success;
    }

    if (enc->final_block_bytes < enc->block_bytes) {
        const uint8_t* last_src = message +
                                  static_cast<size_t>(enc->K - 1u) * enc->block_bytes;
        std::memcpy(enc->padded_last_blk, last_src, enc->final_block_bytes);
        std::memset(enc->padded_last_blk + enc->final_block_bytes, 0,
                    enc->block_bytes - enc->final_block_bytes);
    }

    // Use dedicated `enc->src_ptrs` on plan-backed encoders (0 B `plan_ws`!), or top end of `plan_ws` on standalone.
    const uint8_t** src_ptrs = enc->src_ptrs;
    if (src_ptrs == nullptr) {
        const size_t ptrs_bytes = wh3_align_up_64(static_cast<size_t>(enc->K) * sizeof(const uint8_t*));
        if (enc->plan_ws == nullptr || ptrs_bytes > enc->plan_ws_bytes) {
            return WirehairV3_BufferTooSmall;
        }
        src_ptrs = start_trivial_array<const uint8_t*>(
            enc->plan_ws + ((enc->plan_ws_bytes & ~size_t{63u}) - ptrs_bytes), enc->K);
    }
    const uint8_t* last_blk_ptr = (enc->final_block_bytes < enc->block_bytes)
        ? enc->padded_last_blk
        : (message + static_cast<size_t>(enc->K - 1u) * enc->block_bytes);
    {
        const uint32_t nw = (enc->exec.parallel_for != nullptr && enc->max_strip_workers > 1u)
            ? enc->max_strip_workers
            : 1u;
        const bool use_staged_1t =
            (nw == 1u) && (sys->pkt_row_perm != nullptr) && (enc->num_strips_64 >= 4u) &&
            (enc->K >= 2048u || (enc->block_bytes >= 8192u && (enc->block_bytes & 63u) == 0u));
        if (!use_staged_1t) {
            if (sys->pkt_row_perm != nullptr) {
                const ColIdx* perm = sys->pkt_row_perm;
                const size_t blk_b = enc->block_bytes;
                const uint32_t k_cnt = enc->K;
                if (enc->final_block_bytes == enc->block_bytes) {
                    for (uint32_t i = 0u; i < k_cnt; ++i) {
                        src_ptrs[i] = message + static_cast<size_t>(perm[i]) * blk_b;
                    }
                } else {
                    const uint32_t km1 = k_cnt - 1u;
                    for (uint32_t i = 0u; i < k_cnt; ++i) {
                        const uint32_t orig_r = static_cast<uint32_t>(perm[i]);
                        src_ptrs[i] = (orig_r == km1)
                            ? last_blk_ptr
                            : (message + static_cast<size_t>(orig_r) * blk_b);
                    }
                }
            } else {
                for (uint32_t i = 0u; i + 1u < enc->K; ++i) {
                    src_ptrs[i] = message + static_cast<size_t>(i) * enc->block_bytes;
                }
                src_ptrs[enc->K - 1u] = last_blk_ptr;
            }
        }
    }

    const Wh3SparseStripPlanT<ColIdx> sp = make_strip_plan<ColIdx>(pm, *sys);
    const size_t h2_blk     = 2u * ((static_cast<size_t>(pm.h) + 7u) / 8u);
    const size_t q_blk      = (sys->q_blk > 1u) ? sys->q_blk : 1u;
    const size_t r_blk      = (sys->r_blk > 1u) ? sys->r_blk : 1u;
    const size_t w_64_b     = r_blk * 512u;
    const size_t w_buf_b    = wh3_align_up_64(w_64_b);
    const size_t e_buf_b    = wh3_align_up_64(q_blk * 512u);
    const size_t bkt_b      = wh3_align_up_64(static_cast<size_t>(sys->m3_blk) * 512u);
    const size_t pen_1      = wh3_align_up_64((2u * static_cast<size_t>(pm.h) + 2u) * 64u);
    const size_t pen_2      = wh3_align_up_64(h2_blk * 512u);
    const size_t pen_b      = (pen_1 > pen_2) ? pen_1 : pen_2;
    const size_t comp_b = (sp.composed_Z_panels != nullptr)
        ? wh3_align_up_64(((static_cast<size_t>(sys->pkt_count) + 7u) / 8u) * 512u)
        : 0u;
    size_t shared_b = e_buf_b;
    if (bkt_b > shared_b)  shared_b = bkt_b;
    if (pen_b > shared_b)  shared_b = pen_b;
    if (comp_b > shared_b) shared_b = comp_b;

    if (enc->num_strips_64 > 0u) {
        const uint32_t nw = enc->max_strip_workers;
        if (nw > 1u && enc->exec.parallel_for != nullptr) {
            const uint8_t* staged_ptrs_buf[1024];
            const uint8_t* const* staged_ptrs_mt = nullptr;
            if (enc->block_bytes >= 8192u && (enc->block_bytes & 63u) == 0u &&
                sp.pkt_count > 0u && sp.pkt_count <= 1024u) {
                for (uint32_t i = 0u; i < sp.pkt_count; ++i) {
                    staged_ptrs_buf[i] = enc->d_table_64 + static_cast<size_t>(i) * 64u;
                }
                staged_ptrs_mt = staged_ptrs_buf;
            }
            uint8_t worker_ok[64]{};
            const size_t grp_extra = encoder_group_four_extra(pm, enc->block_bytes, enc->num_strips_64, nw);
            const bool use_grp4 = (sizeof(ColIdx) == 2u) && grp_extra > 0u &&
                (isa_direct_indices(enc->kernels->isa_id) || isa_is_arm_neon(enc->kernels->isa_id)) &&
                sp.composed_Z_panels == nullptr && sp.reindexed_d_stripe != 0u &&
                (sp.piv4_cols != nullptr || sp.piv5_cols != nullptr) &&
                (w_buf_b + shared_b + grp_extra + wh3_align_up_64(h2_blk * 512u) <= enc->exec_scratch_per_worker);
            EncodeStripWorkerCtx<ColIdx> ctx{
                enc->kernels, &sp, src_ptrs, enc->d_table_64,
                enc->exec_scratch, enc->exec_scratch_per_worker,
                w_buf_b, shared_b, pm.n, enc->num_strips_64,
                enc->num_u64_lanes * 8u, enc->block_bytes, nw, worker_ok,
                staged_ptrs_mt, enc->tail_bytes ? enc->d_tail : nullptr,
                use_grp4 ? uint8_t{1u} : uint8_t{0u}
            };
            enc->exec.parallel_for(enc->exec.exec_ctx, nw, &encode_strip_worker<ColIdx>, &ctx);
            for (uint32_t w = 0u; w < nw; ++w) {
                if (worker_ok[w] == 0u) return WirehairV3_BadSeed;
            }
        } else if (sys->pkt_row_perm != nullptr && enc->num_strips_64 >= 4u &&
                   (enc->K >= 2048u || (enc->block_bytes >= 8192u && (enc->block_bytes & 63u) == 0u))) {
            enc->encoded_ready = false;
            const ColIdx*  perm      = sys->pkt_row_perm;
            const uint32_t K         = enc->K;
            const uint32_t km1       = K - 1u;
            const size_t   S         = enc->block_bytes;
            const uint8_t* msg       = message;
            const uint32_t n_strips  = enc->num_strips_64;
            const size_t   d_stride  = static_cast<size_t>(pm.n) * 64u;
            const bool     cold_dram = (static_cast<uint64_t>(K) * S > (16ULL << 20));
            uint8_t* w_buf           = enc->exec_scratch;
            uint8_t* shared          = w_buf + w_buf_b;
            uint8_t* ab_buf          = shared + shared_b;

            auto run_one_strip = [&](uint32_t s_idx, size_t off_arg, size_t sl_arg) noexcept -> bool {
                uint8_t* d_stripe = enc->d_table_64 + static_cast<size_t>(s_idx) * d_stride;
                if constexpr (sizeof(ColIdx) == 2u) {
                    return enc->kernels->solve_strip_64_u16(
                        reinterpret_cast<const Wh3SparseStripPlanU16*>(&sp),
                        src_ptrs, off_arg, sl_arg, d_stripe, w_buf, shared, ab_buf);
                } else {
                    return enc->kernels->solve_strip_64_u32(
                        reinterpret_cast<const Wh3SparseStripPlanU32*>(&sp),
                        src_ptrs, off_arg, sl_arg, d_stripe, w_buf, shared, ab_buf);
                }
            };

            const uint32_t hi_g  = (d_stride > (512u << 10)) ? 8u : 11u;
            const uint32_t g_cap = (n_strips >= 16u) ? hi_g : ((n_strips >= 8u) ? 4u : 2u);
            for (uint32_t i = 0u; i < K; ++i) {
                src_ptrs[i] = enc->d_table_64 + static_cast<size_t>(i) * 64u;
            }

            uint32_t s = 0u;
            while (s + 1u < n_strips) {
                const uint32_t rem_s = n_strips - s;
                uint32_t G = rem_s / 2u;
                if (G == 0u) G = 1u;
                if (G > g_cap) G = g_cap;
                const size_t stage_strip0 = static_cast<size_t>(n_strips - G);
                uint8_t* stage_base       = enc->d_table_64 + stage_strip0 * d_stride;
                const size_t src_off0     = static_cast<size_t>(s) * 64u;
                for (uint32_t i = 0u; i < K; ++i) {
#if defined(__GNUC__) || defined(__clang__)
                    if (cold_dram) {
                        if (i + 12u < K) {
                            const uint32_t pfr = static_cast<uint32_t>(perm[i + 12u]);
                            const uint8_t* pfp = ((pfr == km1) ? last_blk_ptr : (msg + static_cast<size_t>(pfr) * S)) + src_off0;
                            __builtin_prefetch(pfp, 0, 0);
                            if (G > 4u) __builtin_prefetch(pfp + 256u, 0, 0);
                        }
                    } else if (i + 16u < K) {
                        const uint32_t pfr = static_cast<uint32_t>(perm[i + 16u]);
                        const uint8_t* pfp = ((pfr == km1) ? last_blk_ptr : (msg + static_cast<size_t>(pfr) * S)) + src_off0;
                        for (uint32_t pg = 0u; pg < G; pg += 2u) {
                            __builtin_prefetch(pfp + static_cast<size_t>(pg) * 64u, 0, 3);
                        }
                    }
#endif
                    const uint32_t r  = static_cast<uint32_t>(perm[i]);
                    const uint8_t* sp_src = (r == km1) ? (last_blk_ptr + src_off0) : (msg + static_cast<size_t>(r) * S + src_off0);
                    uint8_t* dst0 = stage_base + static_cast<size_t>(i) * 64u;
                    for (uint32_t g = 0u; g < G; ++g) {
                        std::memcpy(dst0 + static_cast<size_t>(g) * d_stride, sp_src + static_cast<size_t>(g) * 64u, 64u);
                    }
                }
                for (uint32_t g = 0u; g < G; ++g) {
                    if (!run_one_strip(s + g, (stage_strip0 + g) * d_stride, 64u)) {
                        return WirehairV3_BadSeed;
                    }
                }
                s += G;
            }

            // Final strip `n_strips - 1` (and restores src_ptrs for optional tail_bytes > 0!)
            for (uint32_t i = 0u; i < K; ++i) {
                const uint32_t orig_r = static_cast<uint32_t>(perm[i]);
                src_ptrs[i] = (orig_r == km1)
                    ? last_blk_ptr
                    : (msg + static_cast<size_t>(orig_r) * S);
            }
            const size_t last_off = static_cast<size_t>(n_strips - 1u) * 64u;
            const size_t rem_b    = static_cast<size_t>(enc->num_u64_lanes) * 8u - last_off;
            const size_t last_sl  = (rem_b < 64u) ? rem_b : 64u;
            if (!run_one_strip(n_strips - 1u, last_off, last_sl)) {
                return WirehairV3_BadSeed;
            }
        } else {
            uint8_t worker_ok[64]{};
            EncodeStripWorkerCtx<ColIdx> ctx{
                enc->kernels, &sp, src_ptrs, enc->d_table_64,
                enc->exec_scratch, enc->exec_scratch_per_worker,
                w_buf_b, shared_b, pm.n, enc->num_strips_64,
                enc->num_u64_lanes * 8u, enc->block_bytes, 1u, worker_ok,
                nullptr
            };
            encode_strip_worker<ColIdx>(&ctx, 0u);
            if (worker_ok[0] == 0u) return WirehairV3_BadSeed;
        }
    }

    if (enc->tail_bytes > 0u && (enc->num_strips_64 == 0u ||
        enc->max_strip_workers <= 1u || enc->exec.parallel_for == nullptr)) {
        const size_t ab_b = wh3_align_up_64(h2_blk * 512u);
        auto* w_tail     = start_trivial_array<Wh3U128>(enc->exec_scratch, w_buf_b / sizeof(Wh3U128));
        auto* stage_tail = start_trivial_array<Wh3U128>(enc->exec_scratch + w_buf_b, shared_b / sizeof(Wh3U128));
        auto* ab_tail    = start_trivial_array<Wh3U128>(enc->exec_scratch + w_buf_b + shared_b, ab_b / sizeof(Wh3U128));
        if (!solve_tail_lane_impl<ColIdx>(&sp, src_ptrs,
                                          static_cast<size_t>(enc->num_u64_lanes) * 8u,
                                          enc->tail_bytes, enc->d_tail,
                                          w_tail, stage_tail, ab_tail)) {
            return WirehairV3_BadSeed;
        }
    }

    enc->encoded_ready = true;
    return WirehairV3_Success;
}

// Form the packet row once, before iterating payload lanes. The sentinel
// for a five-tap row must never be used as a W table index.
template <typename ColIdx>
inline void direct_coefficients(const uint64_t* W, uint32_t k, const ColIdx* cs,
                                uint32_t deg, uint64_t* row) noexcept {
    const uint64_t* a = W + size_t(cs[0]) * k;
    const uint64_t* b = W + size_t(cs[1]) * k;
    const uint64_t* c = W + size_t(cs[2]) * k;
    const uint64_t* d = W + size_t(cs[3]) * k;
    const uint64_t* e = W + size_t(cs[4]) * k;
    for (uint32_t j = 0; j < k; ++j) row[j] = a[j] ^ b[j] ^ c[j] ^ d[j] ^ e[j];
    if (deg == 6u && cs[5] != col_sentinel<ColIdx>()) {
        const uint64_t* f = W + size_t(cs[5]) * k;
        for (uint32_t j = 0; j < k; ++j) row[j] ^= f[j];
    }
}

// Low bits select the packed non-unit products in source order. High
// bits identify the unit terms that only need XOR. A dense row retains
// its original stride for the four-output kernels.
inline uint64_t compact_direct_row(uint64_t* row, uint32_t k) noexcept {
    static_assert(WH3_DIRECT_W_MAX_K <= 32u);
    uint64_t mask = 0;
    uint32_t n = 0;
    for (uint32_t j = 0; j < k; ++j) {
        const uint64_t c = row[j];
        if (c > 1) {
            mask |= uint64_t{1} << j;
            row[n++] = c;
        } else if (c == 1) {
            mask |= uint64_t{1} << (32u + j);
        }
    }
    return mask;
}

WH3_NOINLINE void emit_direct_row(const Wh3EncoderBase* enc, const uint64_t* row, uint64_t mask,
                                  const uint8_t* const* src, size_t lanes, uint8_t* out) noexcept {
    if (mask == (uint64_t{1} << enc->K) - 1u) {
        enc->direct_w_fn(row, src, enc->K, lanes, out);
        return;
    }
    const uint8_t* ptr[WH3_DIRECT_W_MAX_K];
    uint32_t n = 0;
    for (uint32_t bits = static_cast<uint32_t>(mask); bits; bits &= bits - 1u)
        ptr[n++] = src[wh3_ctz64(bits)];
    uint64_t units = mask >> 32u;
    if (n == 1u && (lanes & 7u) == 0u) {
        for (size_t off = 0; off < lanes * 8u; off += 64u)
            enc->kernels->gf64_mul_64(out + off, ptr[0] + off, row[0]);
    } else if (n) {
        enc->direct_w_fn(row, ptr, n, lanes, out);
    } else if (units) {
        std::memcpy(out, src[wh3_ctz64(units)], lanes * 8u);
        units &= units - 1u;
    } else std::memset(out, 0, lanes * 8u);
    for (; units; units &= units - 1u)
        enc->kernels->xor_row(out, src[wh3_ctz64(units)], lanes * 8u);
}

template <typename ColIdx>
WirehairV3Result pc_encoder_emit_batch_impl(const Wh3EncoderBase* enc,
                                            RepairIds repair_ids,
                                            RepairOutput repairs_out,
                                            uint32_t count) noexcept;

template <typename ColIdx>
WirehairV3Result pc_encoder_emit_single_impl(const Wh3EncoderBase* enc,
                                             uint32_t packet_id,
                                             uint8_t* out,
                                             uint32_t out_bytes) noexcept {
    if (out_bytes > enc->block_bytes) out_bytes = enc->block_bytes; // P2A-P1-19: clamp to block_bytes!
    if (enc->use_direct_w && packet_id < enc->K) {
        std::memcpy(out, enc->src_ptrs[packet_id], out_bytes);
        return WirehairV3_Success;
    }
    if (enc->strip_resident && !enc->use_direct_w) {
        if (enc->borrowed_msg == nullptr) return WirehairV3_NotReady;
        if (packet_id < enc->K) {
            const uint32_t max_b = (packet_id + 1u == enc->K) ? enc->final_block_bytes : enc->block_bytes;
            const uint32_t cpy_b = (out_bytes < max_b) ? out_bytes : max_b;
            std::memcpy(out, enc->borrowed_msg + static_cast<size_t>(packet_id) * enc->block_bytes, cpy_b);
            return WirehairV3_Success;
        }
        return pc_encoder_emit_batch_impl<ColIdx>(
            enc, RepairIds{nullptr, packet_id}, RepairOutput{out, enc->block_bytes}, 1u);
    }
    const auto* sys = static_cast<const CompiledSystemT<ColIdx>*>(enc->compiled_plan);
    const Wh3PcParams& pm    = enc->pm;
    const Wh3KernelTable& kt = *enc->kernels;
    const uint32_t deg       = pm.rule.max_supp_deg;

    ColIdx cols[6]{};
    bool have_cached_cols = false;
    // OPT-01 + P-08: Consult cached systematic row support (`K <= 1,024`) or repair prefix cache first!
    if (packet_id < enc->K) {
        if (sys->sys_supp != nullptr) {
            const ColIdx* scols = sys->sys_supp + static_cast<size_t>(packet_id) * deg;
            for (uint32_t j = 0u; j < deg; ++j) cols[j] = scols[j];
            have_cached_cols = true;
        }
    } else {
        const uint32_t rel = packet_id - enc->K;
        if (enc->ext_plan != nullptr && enc->ext_plan->prefix_supp != nullptr &&
            rel < enc->ext_plan->prefix_supp_count) {
            const auto* pcols = static_cast<const ColIdx*>(enc->ext_plan->prefix_supp) +
                                static_cast<size_t>(rel) * deg;
            for (uint32_t j = 0u; j < deg; ++j) cols[j] = pcols[j];
            have_cached_cols = true;
        } else if (enc->plan_ws != nullptr) {
            const size_t plan_cap64 = enc->plan_ws_bytes & ~size_t{63u};
            const size_t sys_end64  = wh3_align_up_64(sys->sys_end_off);
            const size_t ptrs_bytes = wh3_align_up_64(static_cast<size_t>(enc->K) * sizeof(const uint8_t*));
            const size_t mid_end64  = (plan_cap64 > ptrs_bytes) ? (plan_cap64 - ptrs_bytes) : 0u;
            const size_t avail_mid  = (sys_end64 <= mid_end64) ? (mid_end64 - sys_end64) : 0u;
            if (avail_mid > sizeof(RepairSuppPrefixHdr)) {
                const auto* hdr = reinterpret_cast<const RepairSuppPrefixHdr*>(enc->plan_ws + sys_end64);
                if (hdr->magic == kRepairSuppPrefixMagic &&
                    rel < hdr->cached_count.load(std::memory_order_acquire)) {
                    const auto* pcols = reinterpret_cast<const ColIdx*>(
                        enc->plan_ws + sys_end64 + sizeof(RepairSuppPrefixHdr)) +
                        static_cast<size_t>(rel) * deg;
                    for (uint32_t j = 0u; j < deg; ++j) cols[j] = pcols[j];
                    have_cached_cols = true;
                }
            }
        }
    }
    if (!have_cached_cols) {
        uint8_t actual_deg = 0u;
        bool ok = false;
        if constexpr (sizeof(ColIdx) == 2u) {
            ok = wh3_sample_pc_support_u16(
                pm, enc->keys, packet_id, reinterpret_cast<uint16_t*>(cols), &actual_deg);
        } else {
            ok = wh3_sample_pc_support_u32(
                pm, enc->keys, packet_id, reinterpret_cast<uint32_t*>(cols), &actual_deg);
        }
        if (!ok) return WirehairV3_BadSeed;
        if (deg == 6u && actual_deg == 5u) cols[5] = col_sentinel<ColIdx>();
        if (sys->reindexed_d_stripe != 0u) {
            const ColIdx* c2s = sys->C;
            for (uint32_t j = 0u; j < actual_deg; ++j) cols[j] = c2s[cols[j]];
        }
    }

    const size_t d_stride    = static_cast<size_t>(pm.n) * 64u;
    const uint32_t u64_bytes = enc->num_u64_lanes * 8u;

    // P-02: Direct-Form W lazy-reduction carryless multiply emission (`0 B` D-table!)
    if (enc->use_direct_w) {
        if (u64_bytes > 0u && out_bytes > 0u) {
            const uint32_t K = enc->K;
            const uint64_t* W = enc->ext_plan->direct_w;
            uint64_t tmp[WH3_DIRECT_W_MAX_K];
            const uint64_t* w_pkt = tmp;
            const auto& plan = *enc->ext_plan;
            const uint32_t rel = packet_id - K;
            uint64_t mask;
            if (rel < plan.direct_count) {
                mask = plan.direct_prefix[rel];
                w_pkt = plan.direct_prefix + plan.direct_count + rel * K;
            } else {
                direct_coefficients(W, K, cols, deg, tmp);
                mask = compact_direct_row(tmp, K);
            }
            if (out_bytes >= u64_bytes) {
                emit_direct_row(enc, w_pkt, mask, enc->src_ptrs, enc->num_u64_lanes, out);
            } else {
                const size_t full_lanes_b = static_cast<size_t>(out_bytes) & ~size_t{7u};
                if (full_lanes_b > 0u) {
                    emit_direct_row(enc, w_pkt, mask, enc->src_ptrs, full_lanes_b / 8u, out);
                }
                if (out_bytes > full_lanes_b) {
                    alignas(16) uint8_t tmp8[8]{};
                    const uint8_t* tail_ptrs[WH3_DIRECT_W_MAX_K];
                    for (uint32_t j = 0u; j < K; ++j) tail_ptrs[j] = enc->src_ptrs[j] + full_lanes_b;
                    emit_direct_row(enc, w_pkt, mask, tail_ptrs, 1u, tmp8);
                    std::memcpy(out + full_lanes_b, tmp8, out_bytes - full_lanes_b);
                }
            }
        }
        if (enc->tail_bytes > 0u && out_bytes > u64_bytes) {
            const uint32_t want_tail = out_bytes - u64_bytes;
            if (want_tail == enc->tail_bytes) {
                void* dst_ptr = out;
                emit_tail_lane_impl<ColIdx>(
                    enc->d_tail, cols, nullptr, 1u, deg, &dst_ptr, nullptr, 0u, u64_bytes, enc->tail_bytes);
            } else {
                uint8_t tmp_tail[16]{};
                void* dst_ptr = tmp_tail;
                emit_tail_lane_impl<ColIdx>(
                    enc->d_tail, cols, nullptr, 1u, deg, &dst_ptr, nullptr, 0u, 0u, enc->tail_bytes);
                std::memcpy(out + u64_bytes, tmp_tail, want_tail);
            }
        }
        return WirehairV3_Success;
    }

    // OPT-13a: For full 64B single-strip blocks (`num_strips_64 == 1 && sl == 64`), collapse 5 indirect
    // `xor_row` calls into 1 fused `emit_sparse_64` call; keep `xor_row_copy`/`xor_row` for `< 64 B` sub-strips!
    if (enc->num_strips_64 == 1u && (u64_bytes < 64u || out_bytes < 64u)) {
        size_t sl = u64_bytes;
        if (sl > out_bytes) sl = out_bytes;
        const uint8_t* d0 = enc->d_table_64;
        kt.xor_row_copy(out,
                        d0 + static_cast<size_t>(cols[0]) * 64u,
                        d0 + static_cast<size_t>(cols[1]) * 64u,
                        sl);
        kt.xor_row(out, d0 + static_cast<size_t>(cols[2]) * 64u, sl);
        kt.xor_row(out, d0 + static_cast<size_t>(cols[3]) * 64u, sl);
        kt.xor_row(out, d0 + static_cast<size_t>(cols[4]) * 64u, sl);
        if (deg == 6u && cols[5] != col_sentinel<ColIdx>()) {
            kt.xor_row(out, d0 + static_cast<size_t>(cols[5]) * 64u, sl);
        }
    } else {
        for (uint32_t s = 0u; s < enc->num_strips_64; ++s) {
            const size_t off = static_cast<size_t>(s) * 64u;
            if (off >= out_bytes) break;
            const size_t rem_u64 = static_cast<size_t>(u64_bytes) - off;
            size_t sl = (rem_u64 < 64u) ? rem_u64 : 64u;
            if (off + sl > out_bytes) sl = static_cast<size_t>(out_bytes) - off;
            const uint8_t* d_stripe = enc->d_table_64 + static_cast<size_t>(s) * d_stride;
            void* dst_ptr = out;
            if constexpr (sizeof(ColIdx) == 2u) {
                kt.emit_sparse_64_u16(
                    d_stripe, reinterpret_cast<const uint16_t*>(cols),
                    nullptr, 1u, deg, &dst_ptr, nullptr, 0u, off, sl);
            } else {
                kt.emit_sparse_64_u32(
                    d_stripe, reinterpret_cast<const uint32_t*>(cols),
                    nullptr, 1u, deg, &dst_ptr, nullptr, 0u, off, sl);
            }
        }
    }
    if (enc->tail_bytes > 0u && out_bytes > u64_bytes) {
        const uint32_t want_tail = out_bytes - u64_bytes;
        if (want_tail == enc->tail_bytes) {
            void* dst_ptr = out;
            emit_tail_lane_impl<ColIdx>(
                enc->d_tail, cols, nullptr, 1u, deg, &dst_ptr, nullptr, 0u, u64_bytes, enc->tail_bytes);
        } else {
            uint8_t tmp_tail[16]{};
            void* dst_ptr = tmp_tail;
            emit_tail_lane_impl<ColIdx>(
                enc->d_tail, cols, nullptr, 1u, deg, &dst_ptr, nullptr, 0u, 0u, enc->tail_bytes);
            std::memcpy(out + u64_bytes, tmp_tail, want_tail);
        }
    }
    return WirehairV3_Success;
}

template <typename ColIdx>
struct DirectWEmitBatchCtx {
    const Wh3EncoderBase* enc;
    const ColIdx*         c2s;
    const ColIdx*         ready_pre_cols;
    RepairIds repair_ids;
    RepairOutput repairs_out;
    uint32_t              count;
    uint32_t              num_tasks;
    uint8_t*              task_ok;
};

template <typename ColIdx>
WH3_NOINLINE bool emit_direct_w_range(const Wh3EncoderBase* enc,
                                      const ColIdx* c2s,
                                      const ColIdx* ready_pre_cols,
                                      RepairIds repair_ids,
                                      RepairOutput repairs_out,
                                      uint32_t p_beg,
                                      uint32_t p_end) noexcept {
    const uint32_t K         = enc->K;
    const uint32_t deg       = enc->pm.rule.max_supp_deg;
    const uint32_t u64_bytes = enc->num_u64_lanes * 8u;
    const uint64_t* W        = enc->ext_plan->direct_w;
    const auto four = (u64_bytes && u64_bytes % 64u == 0u && p_end - p_beg >= 4u)
        ? select_wh3_four_emitter(enc->kernels->isa_id) : nullptr;
    constexpr uint32_t kChunk = 64u;
    ColIdx stack_cols[kChunk * 6u];

    for (uint32_t base = p_beg; base < p_end; ) {
        const uint32_t sub = (p_end - base < kChunk) ? (p_end - base) : kChunk;
        const ColIdx* cols_src = nullptr;
        if (ready_pre_cols != nullptr) {
            cols_src = ready_pre_cols + static_cast<size_t>(base) * deg;
        } else {
            if (!sample_and_remap_repair_span<ColIdx>(
                    enc, c2s, repair_ids.at(base), repair_ids.first + base, sub, stack_cols)) {
                return false;
            }
            cols_src = stack_cols;
        }
        for (uint32_t b = 0; b < sub; ) {
            const uint32_t rows = four && sub - b >= 4u ? 4u : 1u;
            const ColIdx* cs = cols_src + size_t(b) * deg;
            if (u64_bytes) {
                const auto& plan = *enc->ext_plan;
                const uint32_t rel = repair_ids[base + b] - K;
                uint64_t tmp[4 * WH3_DIRECT_W_MAX_K], masks[4];
                const uint64_t* coeff = tmp;
                const uint64_t* support = masks;
                if (ready_pre_cols && rel < plan.direct_count && rows <= plan.direct_count - rel) {
                    support = plan.direct_prefix + rel;
                    coeff = plan.direct_prefix + plan.direct_count + rel * K;
                } else {
                    for (uint32_t t = 0; t < rows; ++t) {
                        direct_coefficients(W, K, cs + t * deg, deg, tmp + t * K);
                        masks[t] = compact_direct_row(tmp + t * K, K);
                    }
                }
                const uint64_t all = (uint64_t{1} << K) - 1u;
                const bool dense = rows == 4u &&
                    (support[0] & support[1] & support[2] & support[3]) == all;
                if (dense) {
                    four(coeff, enc->src_ptrs, K, enc->num_u64_lanes,
                         repairs_out[base + b], repairs_out.stride);
                } else {
                    for (uint32_t t = 0; t < rows; ++t)
                        emit_direct_row(enc, coeff + t * K, support[t], enc->src_ptrs,
                                        enc->num_u64_lanes, repairs_out[base + b + t]);
                }
            }
            if (enc->tail_bytes)
                emit_tail_lane_impl<ColIdx>(enc->d_tail, cs, nullptr, rows, deg, nullptr,
                    repairs_out[base + b], repairs_out.stride, u64_bytes, enc->tail_bytes);
            b += rows;
        }
        base += sub;
    }
    return true;
}

template <typename ColIdx>
WH3_NOINLINE void emit_direct_w_batch_worker(void* raw_ctx, uint32_t task_idx) noexcept {
    auto* ctx = static_cast<DirectWEmitBatchCtx<ColIdx>*>(raw_ctx);
    const uint32_t p_beg = static_cast<uint32_t>((static_cast<uint64_t>(ctx->count) * task_idx) / ctx->num_tasks);
    const uint32_t p_end = static_cast<uint32_t>((static_cast<uint64_t>(ctx->count) * (task_idx + 1u)) / ctx->num_tasks);
    if (p_beg >= p_end) {
        ctx->task_ok[task_idx] = 1u;
        return;
    }
    ctx->task_ok[task_idx] = emit_direct_w_range<ColIdx>(
        ctx->enc, ctx->c2s, ctx->ready_pre_cols, ctx->repair_ids, ctx->repairs_out, p_beg, p_end) ? 1u : 0u;
}

template <typename ColIdx>
struct StripResidentWaveWorkerCtx {
    const Wh3EncoderBase*              enc;
    const Wh3SparseStripPlanT<ColIdx>* sp;
    const ColIdx*                      cols;
    RepairOutput                       repairs_out;
    uint32_t                           count;
    uint32_t                           full_strips;
    uint32_t                           g_wave;
    uint32_t                           nw;
    size_t                             d_str_b;
    size_t                             w_buf_b;
    size_t                             shared_b;
    bool                               use_composed;
    bool                               cold_dram;
    bool                               want_nt;
    uint8_t*                           worker_ok;
};

template <typename ColIdx>
WH3_NOINLINE void strip_resident_wave_worker(void* raw_ctx, uint32_t widx) noexcept {
    auto* ctx = static_cast<StripResidentWaveWorkerCtx<ColIdx>*>(raw_ctx);
    const Wh3EncoderBase* enc = ctx->enc;
    const Wh3KernelTable& kt  = *enc->kernels;
    const auto& sp            = *ctx->sp;
    const uint32_t deg        = enc->pm.rule.max_supp_deg;
    const uint32_t G          = ctx->g_wave;
    const uint32_t total_waves = (G > 0u) ? ((ctx->full_strips + G - 1u) / G) : 0u;
    const uint32_t w_beg      = static_cast<uint32_t>((static_cast<uint64_t>(total_waves) * widx) / ctx->nw);
    const uint32_t w_end      = static_cast<uint32_t>((static_cast<uint64_t>(total_waves) * (widx + 1u)) / ctx->nw);

    const size_t waves_per_w_b = static_cast<size_t>(G + 1u) * ctx->d_str_b;
    uint8_t* wave_base = enc->d_table_64 + static_cast<size_t>(widx) * waves_per_w_b;
    uint8_t* y_tmp     = wave_base + static_cast<size_t>(G) * ctx->d_str_b;
    uint8_t* scr_base  = enc->exec_scratch + static_cast<size_t>(widx) * enc->exec_scratch_per_worker;
    uint8_t* w_buf     = scr_base;
    uint8_t* shared    = scr_base + ctx->w_buf_b;
    uint8_t* ab_buf    = shared + ctx->shared_b;

    const auto multi_fn = [&]() noexcept {
        if constexpr (sizeof(ColIdx) == 2u) return select_wh3_multi_stripes_u16(kt.isa_id);
        else                                return select_wh3_multi_stripes_u32(kt.isa_id);
    }();

    Wh3SparseStripPlanT<ColIdx> sp_schur = sp;
    if (!ctx->use_composed && sp.reindexed_d_stripe != 0u) {
        sp_schur.pad_reidx |= static_cast<uint8_t>(WH3_STRIP_FLAG_PREGATHERED | WH3_STRIP_FLAG_SCHUR_Y);
    }
    const bool do_schur_pregather = ((sp_schur.pad_reidx & WH3_STRIP_FLAG_SCHUR_Y) != 0u);
    const uint8_t* const* src_ptrs = enc->src_ptrs;
    const uint32_t p0 = sp.p0;
    const uint32_t pkt_count = sp.pkt_count;

    bool used_nt = false;
    for (uint32_t wv = w_beg; wv < w_end; ++wv) {
        const uint32_t s0 = wv * G;
        const uint32_t gc = (ctx->full_strips - s0 < G) ? (ctx->full_strips - s0) : G;
        const size_t src_off0 = static_cast<size_t>(s0) * 64u;

        if (do_schur_pregather) {
            if (sp.has_piv4_tape() || sp.piv5_cols != nullptr) {
                const uint32_t* runs = sp.piv_run_lens;
                const uint32_t num_runs = sp.num_piv_runs;
                uint32_t step = 0u;
                for (uint32_t r = 0u; r < num_runs; ++r) {
                    const uint32_t end_step = step + runs[r];
                    for (; step < end_step; ++step) {
#if defined(__GNUC__) || defined(__clang__)
                        if (step + 12u < end_step) {
                            const uint8_t* pfp = src_ptrs[sp.O[step + 12u]] + src_off0;
                            if (ctx->cold_dram) {
                                __builtin_prefetch(pfp, 0, 0);
                                if (gc > 2u) __builtin_prefetch(pfp + 128u, 0, 0);
                            } else {
                                __builtin_prefetch(pfp, 0, 3);
                            }
                        }
#endif
                        const uint8_t* sp_src = src_ptrs[sp.O[step]] + src_off0;
                        uint8_t* dst0 = wave_base + static_cast<size_t>(step) * 64u;
                        for (uint32_t g = 0u; g < gc; ++g) {
                            std::memcpy(dst0 + static_cast<size_t>(g) * ctx->d_str_b,
                                        sp_src + static_cast<size_t>(g) * 64u, 64u);
                        }
                    }
                    if (step < p0) {
                        uint8_t* dst0 = wave_base + static_cast<size_t>(step) * 64u;
                        for (uint32_t g = 0u; g < gc; ++g) {
                            std::memset(dst0 + static_cast<size_t>(g) * ctx->d_str_b, 0, 64u);
                        }
                        ++step;
                    }
                }
            } else {
                for (uint32_t step = 0u; step < p0; ++step) {
                    const uint32_t row = static_cast<uint32_t>(sp.O[step]);
                    uint8_t* dst0 = wave_base + static_cast<size_t>(step) * 64u;
                    if (row < pkt_count) {
                        const uint8_t* sp_src = src_ptrs[row] + src_off0;
                        for (uint32_t g = 0u; g < gc; ++g) {
                            std::memcpy(dst0 + static_cast<size_t>(g) * ctx->d_str_b,
                                        sp_src + static_cast<size_t>(g) * 64u, 64u);
                        }
                    } else {
                        for (uint32_t g = 0u; g < gc; ++g) {
                            std::memset(dst0 + static_cast<size_t>(g) * ctx->d_str_b, 0, 64u);
                        }
                    }
                }
            }
        }

        for (uint32_t g = 0u; g < gc; ++g) {
            uint8_t* dg = wave_base + static_cast<size_t>(g) * ctx->d_str_b;
            uint8_t* wg = do_schur_pregather ? y_tmp : ((sp.reindexed_d_stripe != 0u) ? (dg + static_cast<size_t>(p0) * 64u) : w_buf);
            const size_t off = static_cast<size_t>(s0 + g) * 64u;
            bool ok = false;
            if constexpr (sizeof(ColIdx) == 2u) {
                ok = kt.solve_strip_64_u16(
                    reinterpret_cast<const Wh3SparseStripPlanU16*>(&sp_schur),
                    src_ptrs, off, 64u, dg, wg, shared, ab_buf);
            } else {
                ok = kt.solve_strip_64_u32(
                    reinterpret_cast<const Wh3SparseStripPlanU32*>(&sp_schur),
                    src_ptrs, off, 64u, dg, wg, shared, ab_buf);
            }
            if (!ok) {
                ctx->worker_ok[widx] = 0u;
                return;
            }
        }

        const bool is_last_wave = (wv + 1u == w_end);
        if (multi_fn != nullptr && (deg == 5u || (deg == 6u && ctx->count >= 8u))) {
            multi_fn(wave_base, ctx->d_str_b, ctx->cols, ctx->count, deg,
                     ctx->repairs_out.base, ctx->repairs_out.stride, src_off0, gc,
                     ctx->want_nt, /*fence_nt=*/is_last_wave);
            used_nt = used_nt || ctx->want_nt;
        } else {
            for (uint32_t g = 0u; g < gc; ++g) {
                const uint8_t* dg = wave_base + static_cast<size_t>(g) * ctx->d_str_b;
                const size_t off = static_cast<size_t>(s0 + g) * 64u;
                const bool is_final = is_last_wave && (g + 1u == gc);
                const uint32_t deg_arg = ctx->want_nt
                    ? (is_final ? (deg | WH3_EMIT_FLAG_STREAM_NT)
                                : (deg | WH3_EMIT_FLAG_STREAM_NT | WH3_EMIT_FLAG_STREAM_NT_NOFENCE))
                    : deg;
                if constexpr (sizeof(ColIdx) == 2u) {
                    kt.emit_sparse_64_u16(
                        dg, reinterpret_cast<const uint16_t*>(ctx->cols),
                        nullptr, ctx->count, deg_arg | repair_emit_flags(enc->pm.k),
                        nullptr, ctx->repairs_out.base, ctx->repairs_out.stride, off, 64u);
                } else {
                    kt.emit_sparse_64_u32(
                        dg, reinterpret_cast<const uint32_t*>(ctx->cols),
                        nullptr, ctx->count, deg_arg | repair_emit_flags(enc->pm.k),
                        nullptr, ctx->repairs_out.base, ctx->repairs_out.stride, off, 64u);
                }
            }
            used_nt = used_nt || ctx->want_nt;
        }
    }

    // Worker 0 also handles any single trailing partial (< 64 B) u64 strip and pre-solved S-TAIL lane.
    if (widx == 0u) {
        const uint32_t u64_bytes = enc->num_u64_lanes * 8u;
        if (ctx->full_strips < enc->num_strips_64) {
            const size_t off = static_cast<size_t>(ctx->full_strips) * 64u;
            const size_t sl  = static_cast<size_t>(u64_bytes) - off;
            uint8_t* dg = wave_base;
            uint8_t* wg = (sp.reindexed_d_stripe != 0u) ? (dg + static_cast<size_t>(p0) * 64u) : w_buf;
            bool ok = false;
            if constexpr (sizeof(ColIdx) == 2u) {
                ok = kt.solve_strip_64_u16(
                    reinterpret_cast<const Wh3SparseStripPlanU16*>(&sp),
                    src_ptrs, off, sl, dg, wg, shared, ab_buf);
            } else {
                ok = kt.solve_strip_64_u32(
                    reinterpret_cast<const Wh3SparseStripPlanU32*>(&sp),
                    src_ptrs, off, sl, dg, wg, shared, ab_buf);
            }
            if (!ok) {
                ctx->worker_ok[widx] = 0u;
                return;
            }
            if constexpr (sizeof(ColIdx) == 2u) {
                kt.emit_sparse_64_u16(
                    dg, reinterpret_cast<const uint16_t*>(ctx->cols),
                    nullptr, ctx->count, deg, nullptr,
                    ctx->repairs_out.base, ctx->repairs_out.stride, off, sl);
            } else {
                kt.emit_sparse_64_u32(
                    dg, reinterpret_cast<const uint32_t*>(ctx->cols),
                    nullptr, ctx->count, deg, nullptr,
                    ctx->repairs_out.base, ctx->repairs_out.stride, off, sl);
            }
        }
        if (enc->tail_bytes > 0u) {
            emit_tail_lane_impl<ColIdx>(
                enc->d_tail, ctx->cols, nullptr, ctx->count, deg,
                nullptr, ctx->repairs_out.base, ctx->repairs_out.stride, u64_bytes, enc->tail_bytes);
        }
    }
    (void)used_nt;
    ctx->worker_ok[widx] = 1u;
}

template <typename ColIdx>
WH3_NOINLINE WirehairV3Result pc_encoder_emit_strip_resident_impl(
    const Wh3EncoderBase* enc,
    RepairIds repair_ids,
    RepairOutput repairs_out,
    uint32_t count) noexcept {
    if (enc->borrowed_msg == nullptr || enc->compiled_plan == nullptr) {
        return WirehairV3_NotReady;
    }
    uint32_t expected = 0u;
    if (!enc->emit_scratch_claim.compare_exchange_strong(
            expected, 1u, std::memory_order_acquire, std::memory_order_relaxed)) {
        return WirehairV3_NotReady;
    }
    auto release_claim = [&]() noexcept {
        enc->emit_scratch_claim.store(0u, std::memory_order_release);
    };

    const auto* sys          = static_cast<const CompiledSystemT<ColIdx>*>(enc->compiled_plan);
    const ColIdx* c2s        = (sys->reindexed_d_stripe != 0u) ? sys->C : nullptr;
    const Wh3PcParams& pm    = enc->pm;
    const uint32_t deg       = pm.rule.max_supp_deg;
    const size_t   deg_sz    = static_cast<size_t>(deg);
    const Wh3SparseStripPlanT<ColIdx> sp = make_strip_plan<ColIdx>(pm, *sys);
    const bool use_composed  =
        (sp.composed_Z_panels != nullptr && sp.q_chk == 0u &&
         (sp.r_blk == 0u || sp.composed_W_panels != nullptr));

    const size_t h2_blk   = 2u * ((static_cast<size_t>(pm.h) + 7u) / 8u);
    const size_t q_blk    = (sys->q_blk > 1u) ? sys->q_blk : 1u;
    const size_t r_blk    = (sys->r_blk > 1u) ? sys->r_blk : 1u;
    const size_t w_buf_b  = wh3_align_up_64(r_blk * 512u);
    const size_t e_buf_b  = wh3_align_up_64(q_blk * 512u);
    const size_t bkt_b    = wh3_align_up_64(static_cast<size_t>(sys->m3_blk) * 512u);
    const size_t pen_1    = wh3_align_up_64((2u * static_cast<size_t>(pm.h) + 2u) * 64u);
    const size_t pen_2    = wh3_align_up_64(h2_blk * 512u);
    const size_t pen_b    = (pen_1 > pen_2) ? pen_1 : pen_2;
    const size_t comp_b   = (sp.composed_Z_panels != nullptr)
        ? wh3_align_up_64(((static_cast<size_t>(sys->pkt_count) + 7u) / 8u) * 512u)
        : 0u;
    size_t shared_b = e_buf_b;
    if (bkt_b > shared_b)  shared_b = bkt_b;
    if (pen_b > shared_b)  shared_b = pen_b;
    if (comp_b > shared_b) shared_b = comp_b;

    const size_t   d_str_b     = wh3_align_up_64(static_cast<size_t>(pm.n + 8u) * 64u);
    const uint32_t full_strips = enc->num_u64_lanes / 8u;
    const uint32_t g_wave      = enc->wave_strips;
    const bool     is_mt       = (enc->exec.parallel_for != nullptr && enc->max_strip_workers > 1u &&
                                  g_wave > 0u && full_strips >= g_wave * 2u);
    uint32_t       nw          = is_mt ? enc->max_strip_workers : 1u;
    if (g_wave > 0u && full_strips > 0u) {
        const uint32_t total_waves = (full_strips + g_wave - 1u) / g_wave;
        if (nw > total_waves) nw = total_waves;
    } else {
        nw = 1u;
    }
    const bool cold_dram = (static_cast<uint64_t>(enc->K) * enc->block_bytes > (16ULL << 20));
    const uint32_t chunk_cap = (enc->supp_cap_pkts > 0u) ? enc->supp_cap_pkts : 1u;
    auto* supp_buf = static_cast<ColIdx*>(enc->supp_scratch);

    for (uint32_t done = 0u; done < count;) {
        const uint32_t chunk_cnt = (count - done < chunk_cap) ? (count - done) : chunk_cap;
        const RepairIds sub_ids  = repair_ids.ids
            ? RepairIds{repair_ids.ids + done, 0u}
            : RepairIds{nullptr, repair_ids.first + done};
        const RepairOutput sub_out = repairs_out.slice(done);

        // Fast-path: use or prefix-copy `ext_plan->prefix_supp` when sequential!
        const ColIdx* active_cols = nullptr;
        bool is_seq = (sub_ids.ids == nullptr);
        if (!is_seq) {
            is_seq = true;
            for (uint32_t i = 1u; i < chunk_cnt; ++i) {
                if (sub_ids[i] != sub_ids[i - 1u] + 1u || sub_ids[i] <= sub_ids[i - 1u]) {
                    is_seq = false;
                    break;
                }
            }
        }
        uint32_t copied_pref = 0u;
        if (is_seq && enc->ext_plan != nullptr && enc->ext_plan->prefix_supp != nullptr && sub_ids[0] >= enc->K) {
            const uint32_t rel0    = sub_ids[0] - enc->K;
            const uint32_t cap_pkt = enc->ext_plan->prefix_supp_count;
            if (chunk_cnt <= cap_pkt && rel0 <= cap_pkt - chunk_cnt) {
                active_cols = static_cast<const ColIdx*>(enc->ext_plan->prefix_supp) +
                              static_cast<size_t>(rel0) * deg_sz;
            } else if (rel0 < cap_pkt && supp_buf != nullptr) {
                copied_pref = cap_pkt - rel0;
                if (copied_pref > chunk_cnt) copied_pref = chunk_cnt;
                std::memcpy(supp_buf,
                            static_cast<const ColIdx*>(enc->ext_plan->prefix_supp) + static_cast<size_t>(rel0) * deg_sz,
                            static_cast<size_t>(copied_pref) * deg_sz * sizeof(ColIdx));
            }
        }
        if (active_cols == nullptr) {
            if (supp_buf == nullptr) {
                release_claim();
                return WirehairV3_BufferTooSmall;
            }
            const uint32_t rem_cnt = chunk_cnt - copied_pref;
            if (rem_cnt > 0u) {
                ColIdx* dst_rem = supp_buf + static_cast<size_t>(copied_pref) * deg_sz;
                bool sampled = false;
                if (is_seq) {
                    const uint32_t first_id = sub_ids[0] + copied_pref;
                    if (enc->exec.parallel_for != nullptr && enc->exec.max_workers > 1u && rem_cnt >= 128u) {
                        uint32_t s_nt = static_cast<uint32_t>(enc->exec.max_workers);
                        if (s_nt > 16u) s_nt = 16u;
                        const uint32_t s_cap = rem_cnt / 64u;
                        if (s_nt > s_cap) s_nt = s_cap;
                        sampled = (s_nt >= 2u)
                            ? sample_parallel_range<ColIdx>(enc, c2s, first_id, rem_cnt, dst_rem, s_nt)
                            : sample_and_remap_repair_span<ColIdx>(enc, c2s, nullptr, first_id, rem_cnt, dst_rem);
                    } else {
                        sampled = sample_and_remap_repair_span<ColIdx>(enc, c2s, nullptr, first_id, rem_cnt, dst_rem);
                    }
                } else {
                    sampled = sample_and_remap_repair_span<ColIdx>(
                        enc, c2s, sub_ids.ids + copied_pref, 0u, rem_cnt, dst_rem);
                }
                if (!sampled) {
                    release_claim();
                    return WirehairV3_BadSeed;
                }
            }
            active_cols = supp_buf;
        }

        const bool want_nt = ((enc->block_bytes & 63u) == 0u) &&
                             ((sub_out.stride & 63u) == 0u) &&
                             ((reinterpret_cast<uintptr_t>(sub_out.base) & 63u) == 0u) &&
                             (static_cast<uint64_t>(chunk_cnt) * enc->block_bytes >= (4ULL << 20));

        if (enc->num_strips_64 == 0u) {
            if (enc->tail_bytes > 0u) {
                emit_tail_lane_impl<ColIdx>(
                    enc->d_tail, active_cols, nullptr, chunk_cnt, deg,
                    nullptr, sub_out.base, sub_out.stride, 0u, enc->tail_bytes);
            }
        } else {
            uint8_t worker_ok[64]{};
            StripResidentWaveWorkerCtx<ColIdx> wctx{
                enc, &sp, active_cols, sub_out, chunk_cnt,
                full_strips, g_wave, nw, d_str_b, w_buf_b, shared_b,
                use_composed, cold_dram, want_nt, worker_ok
            };
            if (nw > 1u && enc->exec.parallel_for != nullptr) {
                enc->exec.parallel_for(enc->exec.exec_ctx, nw, &strip_resident_wave_worker<ColIdx>, &wctx);
                for (uint32_t w = 0u; w < nw; ++w) {
                    if (worker_ok[w] == 0u) {
                        release_claim();
                        return WirehairV3_BadSeed;
                    }
                }
            } else {
                wctx.nw = 1u;
                strip_resident_wave_worker<ColIdx>(&wctx, 0u);
                if (worker_ok[0] == 0u) {
                    release_claim();
                    return WirehairV3_BadSeed;
                }
            }
        }
        done += chunk_cnt;
    }

    release_claim();
    return WirehairV3_Success;
}

template <typename ColIdx>
WirehairV3Result pc_encoder_emit_batch_impl(const Wh3EncoderBase* enc,
                                            RepairIds repair_ids,
                                            RepairOutput repairs_out,
                                            uint32_t count) noexcept {
    if (count == 0u) return WirehairV3_Success;
    if (enc->strip_resident && !enc->use_direct_w) {
        return pc_encoder_emit_strip_resident_impl<ColIdx>(enc, repair_ids, repairs_out, count);
    }
    const auto* sys   = static_cast<const CompiledSystemT<ColIdx>*>(enc->compiled_plan);
    const ColIdx* c2s = (sys->reindexed_d_stripe != 0u) ? sys->C : nullptr;

    const uint32_t deg        = enc->pm.rule.max_supp_deg;
    const size_t   deg_sz     = static_cast<size_t>(deg);
    const size_t   plan_cap64 = (enc->plan_ws != nullptr) ? (enc->plan_ws_bytes & ~size_t{63u}) : 0u;
    const size_t   sys_end64  = wh3_align_up_64(sys->sys_end_off);
    const size_t   ptrs_bytes = wh3_align_up_64(static_cast<size_t>(enc->K) * sizeof(const uint8_t*));
    const size_t   mid_end64  = (plan_cap64 > ptrs_bytes) ? (plan_cap64 - ptrs_bytes) : 0u;
    const size_t   avail_mid  = (enc->plan_ws != nullptr && sys_end64 <= mid_end64) ? (mid_end64 - sys_end64) : 0u;
    const uint32_t max_tile   = (enc->K <= 4096u) ? 2048u : 4096u;

    auto try_claim_scratch = [&]() noexcept -> bool {
        uint32_t expected = 0u;
        return enc->emit_scratch_claim.compare_exchange_strong(
            expected, 1u, std::memory_order_acquire, std::memory_order_relaxed);
    };
    auto release_scratch = [&]() noexcept {
        enc->emit_scratch_claim.store(0u, std::memory_order_release);
    };
    auto load_cached_count = [](const RepairSuppPrefixHdr* hdr) noexcept -> uint32_t {
        return hdr->cached_count.load(std::memory_order_acquire);
    };
    auto store_cached_count = [](RepairSuppPrefixHdr* hdr, uint32_t val) noexcept {
        hdr->cached_count.store(val, std::memory_order_release);
    };

    const bool is_mt_cand = (enc->exec.parallel_for != nullptr && enc->exec.max_workers > 1u);
    const bool small_k_narrow = (enc->K <= 512u && enc->block_bytes < 4096u);
    const uint32_t min_prefix_cnt = is_mt_cand ? ((enc->num_strips_64 >= 64u) ? 4u : (small_k_narrow ? 16u : 32u)) : 16u;
    const ColIdx* ready_pre_cols = nullptr;
    uint32_t      ready_rel0     = 0u;

    // P-01: Immutable pre-sampled `ext_plan->prefix_supp` lookup (0 writes to plan arena, hits even for count == 1!)
    if (enc->ext_plan != nullptr && enc->ext_plan->prefix_supp != nullptr &&
        (deg == 5u || deg == 6u) && repair_ids[0] >= enc->K) {
        const uint32_t rel0    = repair_ids[0] - enc->K;
        const uint32_t cap_pkt = enc->ext_plan->prefix_supp_count;
        if (count <= cap_pkt && rel0 <= cap_pkt - count) {
            bool is_seq = true;
            for (uint32_t i = 1u; repair_ids.ids && i < count; ++i) {
                if (repair_ids[i] != repair_ids[i - 1u] + 1u || repair_ids[i] <= repair_ids[i - 1u]) {
                    is_seq = false;
                    break;
                }
            }
            if (is_seq) {
                ready_pre_cols = static_cast<const ColIdx*>(enc->ext_plan->prefix_supp) +
                                 static_cast<size_t>(rel0) * deg_sz;
                ready_rel0     = rel0;
            }
        }
    }

    // P-02: Direct-Form W batch emission (`1T` & `MT`)
    if (enc->use_direct_w) {
        if (is_mt_cand && count >= 16u) {
            uint32_t nt = static_cast<uint32_t>(enc->exec.max_workers);
            if (nt > 64u) nt = 64u;
            const uint32_t max_t = (count - 1u) / 8u + 1u;
            if (nt > max_t) nt = max_t;
            if (nt > 1u) {
                uint8_t task_ok[64]{};
                DirectWEmitBatchCtx<ColIdx> dctx{
                    enc, c2s, ready_pre_cols, repair_ids, repairs_out, count, nt, task_ok
                };
                enc->exec.parallel_for(enc->exec.exec_ctx, nt, &emit_direct_w_batch_worker<ColIdx>, &dctx);
                for (uint32_t t = 0u; t < nt; ++t) {
                    if (task_ok[t] == 0u) return WirehairV3_BadSeed;
                }
                return WirehairV3_Success;
            }
        }
        return emit_direct_w_range<ColIdx>(enc, c2s, ready_pre_cols, repair_ids, repairs_out, 0u, count)
            ? WirehairV3_Success
            : WirehairV3_BadSeed;
    }

    // P2-OPT-04 + C-OPT-02 + C-BUG-02: Thread-safe write-once monotonic `RepairSuppPrefixHdr`
    // shared across both `1T` and `MT` on standalone encoders!
    if (ready_pre_cols == nullptr && enc->plan_ws != nullptr &&
        count >= min_prefix_cnt && (deg == 5u || deg == 6u) &&
        avail_mid > sizeof(RepairSuppPrefixHdr) && repair_ids[0] >= enc->K) {
        const uint32_t id0     = repair_ids[0];
        const uint32_t rel0    = id0 - enc->K;
        const size_t   cap_pkt = (avail_mid - sizeof(RepairSuppPrefixHdr)) / (deg_sz * sizeof(ColIdx));
        // P2A-P1-18: Overflow-safe `rel0 + count <= cap_pkt` and `repair_ids[i] > repair_ids[i-1]` check!
        if (count <= cap_pkt && rel0 <= cap_pkt - count) {
            bool is_seq = true;
            for (uint32_t i = 1u; repair_ids.ids && i < count; ++i) {
                if (repair_ids[i] != repair_ids[i - 1u] + 1u || repair_ids[i] <= repair_ids[i - 1u]) {
                    is_seq = false;
                    break;
                }
            }
            if (is_seq) {
                auto* hdr = reinterpret_cast<RepairSuppPrefixHdr*>(enc->plan_ws + sys_end64);
                if (hdr->magic == kRepairSuppPrefixMagic) {
                    ColIdx* pcols         = reinterpret_cast<ColIdx*>(enc->plan_ws + sys_end64 + sizeof(RepairSuppPrefixHdr));
                    const uint32_t need   = rel0 + count;
                    uint32_t avail_cached = load_cached_count(hdr);
                    if (avail_cached < need && try_claim_scratch()) {
                        const uint32_t cur = load_cached_count(hdr);
                        bool sample_ok = true;
                        if (cur < need) {
                            const uint32_t span = need - cur;
                            ColIdx* span_dst    = pcols + static_cast<size_t>(cur) * deg_sz;
                            if (is_mt_cand && span >= 128u) {
                                uint32_t s_nt = static_cast<uint32_t>(enc->exec.max_workers);
                                if (s_nt > 16u) s_nt = 16u;
                                const uint32_t s_cap = span / ((enc->K <= 512u) ? 64u : 128u);
                                if (s_nt > s_cap) s_nt = s_cap;
                                if (s_nt >= 2u) {
                                    sample_ok = sample_parallel_range(enc, c2s, enc->K + cur, span, span_dst, s_nt);
                                } else {
                                    sample_ok = sample_and_remap_repair_span<ColIdx>(
                                        enc, c2s, nullptr, enc->K + cur, span, span_dst);
                                }
                            } else {
                                sample_ok = sample_and_remap_repair_span<ColIdx>(
                                    enc, c2s, nullptr, enc->K + cur, span, span_dst);
                            }
                            if (sample_ok) {
                                store_cached_count(hdr, need);
                                avail_cached = need;
                            }
                        } else {
                            avail_cached = cur;
                        }
                        release_scratch();
                        if (!sample_ok) return WirehairV3_BadSeed;
                    }
                    if (avail_cached >= need) {
                        ready_pre_cols = pcols + static_cast<size_t>(rel0) * deg_sz;
                        ready_rel0     = rel0;
                    }
                }
            }
        }
    }

    const size_t exec_scr_cap = enc->exec_scratch != nullptr
        ? (enc->exec_scratch_per_worker * static_cast<size_t>(enc->max_strip_workers))
        : 0u;
    const uint32_t min_mt_cnt = (enc->num_strips_64 >= 64u) ? 4u : (small_k_narrow ? 16u : 32u);
    if (is_mt_cand && count >= min_mt_cnt) {
        uint32_t nt = static_cast<uint32_t>(enc->exec.max_workers);
        if (nt > 64u) nt = 64u;
        if (enc->K <= 4096u && enc->num_strips_64 <= 32u && count <= 4096u && enc->max_strip_workers > 1u) {
            // Keep K <= 4,096 emission on the exact `max_strip_workers` (22 workers = CCDs 0..2) whose L3
            // caches already hold `d_table_64` warm from `encoder init()`, avoiding cold-CCD 3..7 snoop storms!
            if (nt > enc->max_strip_workers) nt = enc->max_strip_workers;
            if (enc->K <= 1024u && count <= 256u && nt > 8u) {
                nt = 8u;
            }
        }
        const uint32_t eff_min_per_t = (enc->num_strips_64 >= 64u) ? 2u : (small_k_narrow ? 4u : 16u);
        if (nt > 1u && enc->num_strips_64 >= nt && enc->K >= 1024u) {
            // Beyond the immutable prefix, share one temporary support table
            // so each worker still reads only its own D stripes. Concurrent
            // emitters that lose the claim fall back to packet ownership.
            const bool transient = ready_pre_cols == nullptr;
            if (transient && (deg == 5u || deg == 6u) && try_claim_scratch()) {
                ColIdx* cols = nullptr;
                if (enc->exec_scratch != nullptr && count <= exec_scr_cap / (deg_sz * sizeof(ColIdx))) {
                    cols = start_trivial_array<ColIdx>(enc->exec_scratch, count * deg_sz);
                } else if (enc->plan_ws != nullptr && avail_mid > sizeof(RepairSuppPrefixHdr)) {
                    const auto* hdr = reinterpret_cast<const RepairSuppPrefixHdr*>(enc->plan_ws + sys_end64);
                    if (hdr->magic == kRepairSuppPrefixMagic) {
                        auto* post_arr          = reinterpret_cast<ColIdx*>(enc->plan_ws + sys_end64 + sizeof(RepairSuppPrefixHdr));
                        const size_t post_elems = (avail_mid - sizeof(RepairSuppPrefixHdr)) / sizeof(ColIdx);
                        const size_t pref_elems = static_cast<size_t>(load_cached_count(hdr)) * deg_sz;
                        const size_t avail_el   = (post_elems > pref_elems) ? (post_elems - pref_elems) : 0u;
                        if (static_cast<size_t>(count) * deg_sz <= avail_el) {
                            cols = post_arr + (post_elems - static_cast<size_t>(count) * deg_sz);
                        }
                    }
                }
                if (cols != nullptr) {
                    const bool sampled = !repair_ids.ids && count >= 128u
                        ? sample_parallel_range(enc, c2s, repair_ids.first, count, cols, nt)
                        : sample_and_remap_repair_span(enc, c2s, repair_ids.ids, repair_ids.first, count, cols);
                    if (!sampled) {
                        release_scratch();
                        return WirehairV3_BadSeed;
                    }
                    ready_pre_cols = cols;
                } else {
                    release_scratch();
                }
            }
            if (ready_pre_cols != nullptr) {
                const size_t d_stride_mt = static_cast<size_t>(enc->pm.n) * 64u;
                const uint32_t ws = (d_stride_mt <= (5u << 20)) ? 4u : ((d_stride_mt <= (10u << 20)) ? 2u : 1u);
                if (ws >= 2u && enc->block_bytes > 2048u && static_cast<uint64_t>(nt) * d_stride_mt > (24ULL << 20) && count >= nt * 32u) {
                    const bool want_nt_w = ((enc->block_bytes & 63u) == 0u) &&
                                           ((repairs_out.stride & 63u) == 0u) &&
                                           (static_cast<uint64_t>(count) * enc->block_bytes >= (8ULL << 20));
                    for (uint32_t s0 = 0u; s0 < enc->num_strips_64; s0 += ws) {
                        const uint32_t sc = (enc->num_strips_64 - s0 < ws) ? (enc->num_strips_64 - s0) : ws;
                        const bool is_last = (s0 + sc >= enc->num_strips_64);
                        EmitWaveSharedL3Ctx<ColIdx> wctx{
                            enc, ready_pre_cols, repairs_out, count, nt, s0, sc, want_nt_w, is_last
                        };
                        enc->exec.parallel_for(enc->exec.exec_ctx, nt, &emit_wave_shared_l3_worker<ColIdx>, &wctx);
                    }
                    if (transient) release_scratch();
                    return WirehairV3_Success;
                }
                EmitStripOwnedWorkerCtx<ColIdx> sctx{enc, ready_pre_cols, repairs_out, count, nt};
                enc->exec.parallel_for(enc->exec.exec_ctx, nt, &emit_strip_owned_worker<ColIdx>, &sctx);
                if (transient) release_scratch();
                return WirehairV3_Success;
            }
        }
        if (ready_pre_cols != nullptr && nt > 1u) {
            const uint32_t max_t = (count - 1u) / eff_min_per_t + 1u;
            if (nt > max_t) nt = max_t;
            if (nt > 1u) {
                EmitPrecomputedPacketWorkerCtx<ColIdx> pctx{
                    enc, ready_pre_cols, repairs_out, ready_rel0, count, nt
                };
                enc->exec.parallel_for(enc->exec.exec_ctx, nt, &emit_precomputed_packet_worker<ColIdx>, &pctx);
                return WirehairV3_Success;
            }
        }
        const uint32_t min_per_t = eff_min_per_t;
        const uint32_t max_t = (count - 1u) / min_per_t + 1u;
        if (nt > max_t) nt = max_t;
        if (nt > 1u) {
            uint8_t task_ok[64]{};
            EmitBatchWorkerCtx<ColIdx> ctx{enc, c2s, repair_ids, repairs_out, count, nt, task_ok};
            enc->exec.parallel_for(enc->exec.exec_ctx, nt, &emit_batch_worker<ColIdx>, &ctx);
            for (uint32_t t = 0u; t < nt; ++t) {
                if (task_ok[t] == 0u) return WirehairV3_BadSeed;
            }
            return WirehairV3_Success;
        }
    }

    if (ready_pre_cols != nullptr) {
        // Keep 128 temporal MTU destinations in L2 across all strips.
        // Strip-outer streaming uses its own 512-packet destination tile.
        const uint32_t l2_tile = (enc->block_bytes <= 2048u && enc->num_strips_64 > 1u) ? 128u : max_tile;
        const uint32_t tile_cap = (count < l2_tile) ? count : l2_tile;
        emit_from_precomputed_cols_1t_wide<ColIdx>(
            enc, ready_pre_cols, tile_cap, ready_rel0, repairs_out, count);
        return WirehairV3_Success;
    }

    bool ok = true;
    // C-BUG-02 / P2A-P1-13: Permanently protect `RepairSuppPrefixHdr` (`64 B`) AND any already-published
    // `cur_cached * deg_sz * sizeof(ColIdx)` prefix before placing transient `wide_cols` at `[mid_end64 - wide_bytes, mid_end64)`!
    if (count > 32u && (deg == 5u || deg == 6u) && avail_mid >= 2048u && try_claim_scratch()) {
        if (avail_mid > sizeof(RepairSuppPrefixHdr)) {
            const auto* hdr = reinterpret_cast<const RepairSuppPrefixHdr*>(enc->plan_ws + sys_end64);
            if (hdr->magic == kRepairSuppPrefixMagic) {
                // P2-01: Sub-slice the single persistent post-header ColIdx[] array from its disjoint suffix!
                auto* post_arr          = reinterpret_cast<ColIdx*>(enc->plan_ws + sys_end64 + sizeof(RepairSuppPrefixHdr));
                const size_t post_elems = (avail_mid - sizeof(RepairSuppPrefixHdr)) / sizeof(ColIdx);
                const size_t pref_elems = static_cast<size_t>(load_cached_count(hdr)) * deg_sz;
                const size_t avail_el   = (post_elems > pref_elems) ? (post_elems - pref_elems) : 0u;
                const size_t max_fit    = avail_el / deg_sz;
                const size_t d_str_1t   = static_cast<size_t>(enc->pm.n) * 64u;
                const bool want_full_l3 = (d_str_1t > (1u << 20)) &&
                                          (static_cast<uint64_t>(enc->num_strips_64) * d_str_1t > (32ULL << 20));
                uint32_t wide_cap       = want_full_l3 ? count : ((count < max_tile) ? count : max_tile);
                if (static_cast<size_t>(wide_cap) > max_fit) wide_cap = static_cast<uint32_t>(max_fit);
                if (wide_cap >= 64u) {
                    const size_t wide_elems = static_cast<size_t>(wide_cap) * deg_sz;
                    ColIdx* wide_cols       = post_arr + (post_elems - wide_elems);
                    emit_batch_range_1t_wide<ColIdx>(
                        enc, c2s, wide_cols, wide_cap, repair_ids, repairs_out, count, &ok);
                } else {
                    emit_batch_range<ColIdx>(enc, c2s, repair_ids, repairs_out, 0u, count, &ok);
                }
            } else {
                emit_batch_range<ColIdx>(enc, c2s, repair_ids, repairs_out, 0u, count, &ok);
            }
        } else {
            emit_batch_range<ColIdx>(enc, c2s, repair_ids, repairs_out, 0u, count, &ok);
        }
        release_scratch();
        return ok ? WirehairV3_Success : WirehairV3_BadSeed;
    }
    if (enc->plan_ws == nullptr && count > 32u && (deg == 5u || deg == 6u) &&
        exec_scr_cap >= 2048u && try_claim_scratch()) {
        const size_t max_fit  = exec_scr_cap / (deg_sz * sizeof(ColIdx));
        uint32_t     wide_cap = (count < max_tile) ? count : max_tile;
        if (static_cast<size_t>(wide_cap) > max_fit) wide_cap = static_cast<uint32_t>(max_fit);
        if (wide_cap >= 64u) {
            const size_t wide_elems = static_cast<size_t>(wide_cap) * deg_sz;
            const size_t wide_bytes = wh3_align_up_64(wide_elems * sizeof(ColIdx));
            if (wide_bytes <= exec_scr_cap) {
                auto* wide_cols = start_trivial_array<ColIdx>(enc->exec_scratch, wide_elems);
                emit_batch_range_1t_wide<ColIdx>(
                    enc, c2s, wide_cols, wide_cap, repair_ids, repairs_out, count, &ok);
                release_scratch();
                return ok ? WirehairV3_Success : WirehairV3_BadSeed;
            }
        }
        release_scratch();
    }
    emit_batch_range<ColIdx>(enc, c2s, repair_ids, repairs_out, 0u, count, &ok);
    return ok ? WirehairV3_Success : WirehairV3_BadSeed;
}

// OPT-06c + P2-OPT-01/02 + P2A-P1-17: Rank-balanced parallel missing-support samplers with 32-bit `out_ids32`!
struct ParallelMissU32Ctx {
    const Wh3PcParams*    pm;
    const Wh3PrfKeys*     keys;
    const Wh3KernelTable* kt;
    const uint64_t*       sys_bits;
    const uint32_t*       c2s32;
    const uint32_t*       blk_off;
    const uint32_t*       part_blk;
    uint32_t              k;
    uint32_t              num_blks;
    uint32_t              cached_miss;
    uint32_t*             out_u32_flat;
    PackedEmit5*          out_packed;
    uint32_t*             out_ids32;
    uint16_t*             out_ids16;
    uint32_t              num_tasks;
    uint8_t*              task_ok;
};

inline uint32_t popcnt64_swar(uint64_t x) noexcept {
    x -= (x >> 1u) & UINT64_C(0x5555555555555555);
    x  = (x & UINT64_C(0x3333333333333333)) + ((x >> 2u) & UINT64_C(0x3333333333333333));
    x  = (x + (x >> 4u)) & UINT64_C(0x0F0F0F0F0F0F0F0F);
    return static_cast<uint32_t>((x * UINT64_C(0x0101010101010101)) >> 56u);
}

inline void build_rank_balanced_partitions(const uint32_t* blk_off,
                                           uint32_t num_blks,
                                           uint32_t nt,
                                           uint32_t* out_part) noexcept {
    const uint32_t total = blk_off[num_blks];
    out_part[0]  = 0u;
    out_part[nt] = num_blks;
    uint32_t cur_b = 0u;
    for (uint32_t t = 1u; t < nt; ++t) {
        const uint32_t target = static_cast<uint32_t>((static_cast<uint64_t>(total) * t) / nt);
        while (cur_b < num_blks && blk_off[cur_b] < target) ++cur_b;
        out_part[t] = cur_b;
    }
}

struct ParallelMissU16Ctx {
    const Wh3PcParams*    pm;
    const Wh3PrfKeys*     keys;
    const Wh3KernelTable* kt;
    const uint64_t*       sys_bits;
    const uint16_t*       c2s16;
    const uint32_t*       blk_off;
    const uint32_t*       part_blk;
    uint32_t              k;
    uint32_t              blk_ids;
    uint32_t              num_blks;
    uint32_t              cached_miss;
    uint32_t              deg;
    uint16_t*             out_u16_hi;
    uint32_t*             out_ids32;
    uint32_t              num_tasks;
    uint8_t*              task_ok;
};

WH3_NOINLINE void parallel_miss_u16_worker(void* raw_ctx, uint32_t task_idx) noexcept {
    auto* ctx = static_cast<ParallelMissU16Ctx*>(raw_ctx);
    const uint32_t b_beg = ctx->part_blk[task_idx];
    const uint32_t b_end = ctx->part_blk[task_idx + 1u];
    if (b_end <= b_beg) {
        ctx->task_ok[task_idx] = 1u;
        return;
    }

    uint32_t id_chunk[160];
    uint16_t supp_chunk[128u * 6u];
    const uint16_t* c2s16 = ctx->c2s16;
    const uint32_t  deg   = ctx->deg;
    uint32_t out_pos = ctx->blk_off[b_beg];
    const uint32_t out_lim = (ctx->blk_off[b_end] < ctx->cached_miss) ? ctx->blk_off[b_end] : ctx->cached_miss;
    uint32_t c_len = 0u;

    auto flush_n = [&](uint32_t n_ids) noexcept -> bool {
        if (!wh3_sample_pc_support_batch_u16(
                *ctx->pm, *ctx->keys, *ctx->kt, nullptr, id_chunk, 0u, n_ids, supp_chunk)) {
            return false;
        }
        uint16_t* dst_base = ctx->out_u16_hi + static_cast<size_t>(out_pos) * deg;
        const size_t tot   = static_cast<size_t>(n_ids) * deg;
        if (c2s16 != nullptr) {
            if (deg == 5u) {
                for (size_t i = 0u; i < tot; ++i) dst_base[i] = c2s16[supp_chunk[i]];
            } else {
                for (size_t i = 0u; i < tot; ++i) {
                    const uint16_t v = supp_chunk[i];
                    dst_base[i] = (v != 0xFFFFu) ? c2s16[v] : 0xFFFFu;
                }
            }
        } else {
            std::memcpy(dst_base, supp_chunk, tot * sizeof(uint16_t));
        }
        std::memcpy(ctx->out_ids32 + out_pos, id_chunk, static_cast<size_t>(n_ids) * sizeof(uint32_t));
        out_pos += n_ids;
        return true;
    };

    const uint32_t id_beg = b_beg * ctx->blk_ids;
    uint32_t id_end       = b_end * ctx->blk_ids;
    if (id_end > ctx->k) id_end = ctx->k;
    const uint32_t hw_beg = id_beg >> 5u;
    const uint32_t hw_end = id_end >> 5u;

    for (uint32_t hw = hw_beg; hw < hw_end && out_pos + c_len < out_lim; ++hw) {
        const uint64_t w64 = ctx->sys_bits[hw >> 1u];
        const uint32_t m32 = ~static_cast<uint32_t>(w64 >> ((hw & 1u) * 32u));
        if (m32 == 0u) continue;
        const uint32_t base_id = hw * 32u;
        for (uint32_t bits = m32; bits; bits &= bits - 1u)
            id_chunk[c_len++] = base_id + wh3_ctz64(bits);
        if (c_len >= 128u) {
            const uint32_t rem_allow = (out_pos < out_lim) ? (out_lim - out_pos) : 0u;
            const uint32_t take128   = (rem_allow < 128u) ? rem_allow : 128u;
            if (take128 > 0u && !flush_n(take128)) {
                ctx->task_ok[task_idx] = 0u;
                return;
            }
            if (take128 < 128u) {
                c_len = 0u;
                break;
            }
            const uint32_t rem = c_len - 128u;
            for (uint32_t i = 0u; i < rem; ++i) id_chunk[i] = id_chunk[128u + i];
            c_len = rem;
        }
    }
    for (uint32_t id = hw_end * 32u; id < id_end && out_pos + c_len < out_lim; ++id) {
        if (((ctx->sys_bits[id >> 6u] >> (id & 63u)) & 1ULL) == 0ULL) {
            id_chunk[c_len++] = id;
            if (c_len == 128u) {
                if (!flush_n(128u)) {
                    ctx->task_ok[task_idx] = 0u;
                    return;
                }
                c_len = 0u;
            }
        }
    }
    if (c_len > 0u) {
        const uint32_t take = (out_pos + c_len > out_lim) ? (out_lim - out_pos) : c_len;
        if (take > 0u && !flush_n(take)) {
            ctx->task_ok[task_idx] = 0u;
            return;
        }
    }
    ctx->task_ok[task_idx] = 1u;
}

WH3_NOINLINE void parallel_miss_u32_worker(void* raw_ctx, uint32_t task_idx) noexcept {
    auto* ctx = static_cast<ParallelMissU32Ctx*>(raw_ctx);
    const uint32_t b_beg = ctx->part_blk[task_idx];
    const uint32_t b_end = ctx->part_blk[task_idx + 1u];
    if (b_end <= b_beg) {
        ctx->task_ok[task_idx] = 1u;
        return;
    }

    uint32_t id_chunk[160];
    uint32_t supp_chunk[128u * 5u];
    const uint32_t* c2s32 = ctx->c2s32;
    uint32_t out_pos = ctx->blk_off[b_beg];
    const uint32_t out_lim = (ctx->blk_off[b_end] < ctx->cached_miss) ? ctx->blk_off[b_end] : ctx->cached_miss;
    uint32_t c_len = 0u;

    auto flush_n = [&](uint32_t n_ids) noexcept -> bool {
        if (!wh3_sample_pc_support_batch_u32(
                *ctx->pm, *ctx->keys, *ctx->kt, nullptr, id_chunk, 0u, n_ids, supp_chunk)) {
            return false;
        }
        if (ctx->out_ids32 != nullptr) {
            std::memcpy(ctx->out_ids32 + out_pos, id_chunk, static_cast<size_t>(n_ids) * sizeof(uint32_t));
        } else if (ctx->out_ids16 != nullptr) {
            for (uint32_t i = 0u; i < n_ids; ++i) {
                ctx->out_ids16[out_pos + i] = static_cast<uint16_t>(id_chunk[i]);
            }
        }
        for (uint32_t j = 0u; j < n_ids; ++j) {
            const uint32_t pos = out_pos + j;
            const uint32_t* s5 = supp_chunk + j * 5u;
            const uint32_t v0 = (c2s32 != nullptr) ? c2s32[s5[0]] : s5[0];
            const uint32_t v1 = (c2s32 != nullptr) ? c2s32[s5[1]] : s5[1];
            const uint32_t v2 = (c2s32 != nullptr) ? c2s32[s5[2]] : s5[2];
            const uint32_t v3 = (c2s32 != nullptr) ? c2s32[s5[3]] : s5[3];
            const uint32_t v4 = (c2s32 != nullptr) ? c2s32[s5[4]] : s5[4];
            if (ctx->out_u32_flat != nullptr) {
                uint32_t* dst5 = ctx->out_u32_flat + static_cast<size_t>(pos) * 5u;
                dst5[0] = v0; dst5[1] = v1; dst5[2] = v2; dst5[3] = v3; dst5[4] = v4;
            } else {
                pack_emit5(v0, v1, v2, v3, v4, &ctx->out_packed[pos]);
            }
        }
        out_pos += n_ids;
        return true;
    };

    const uint32_t id_beg = b_beg * 4096u;
    uint32_t id_end       = b_end * 4096u;
    if (id_end > ctx->k) id_end = ctx->k;
    const uint32_t hw_beg = id_beg >> 5u;
    const uint32_t hw_end = id_end >> 5u;

    for (uint32_t hw = hw_beg; hw < hw_end && out_pos + c_len < out_lim; ++hw) {
        const uint64_t w64 = ctx->sys_bits[hw >> 1u];
        const uint32_t m32 = ~static_cast<uint32_t>(w64 >> ((hw & 1u) * 32u));
        if (m32 == 0u) continue;
        const uint32_t base_id = hw * 32u;
        for (uint32_t bits = m32; bits; bits &= bits - 1u)
            id_chunk[c_len++] = base_id + wh3_ctz64(bits);
        if (c_len >= 128u) {
            const uint32_t rem_allow = (out_pos < out_lim) ? (out_lim - out_pos) : 0u;
            const uint32_t take128   = (rem_allow < 128u) ? rem_allow : 128u;
            if (take128 > 0u && !flush_n(take128)) {
                ctx->task_ok[task_idx] = 0u;
                return;
            }
            if (take128 < 128u) {
                c_len = 0u;
                break;
            }
            const uint32_t rem = c_len - 128u;
            for (uint32_t i = 0u; i < rem; ++i) id_chunk[i] = id_chunk[128u + i];
            c_len = rem;
        }
    }
    for (uint32_t id = hw_end * 32u; id < id_end && out_pos + c_len < out_lim; ++id) {
        if (((ctx->sys_bits[id >> 6u] >> (id & 63u)) & 1ULL) == 0ULL) {
            id_chunk[c_len++] = id;
            if (c_len == 128u) {
                if (!flush_n(128u)) {
                    ctx->task_ok[task_idx] = 0u;
                    return;
                }
                c_len = 0u;
            }
        }
    }
    if (c_len > 0u) {
        const uint32_t take = (out_pos + c_len > out_lim) ? (out_lim - out_pos) : c_len;
        if (take > 0u && !flush_n(take)) {
            ctx->task_ok[task_idx] = 0u;
            return;
        }
    }
    ctx->task_ok[task_idx] = 1u;
}

// The 1T Pc16 arena is tight near the first 1.09x RAM boundary. Use
// physical slot numbers where the pointer table would crowd out scratch.
inline bool use_slot_inputs(uint32_t k, uint32_t bytes, bool serial) noexcept {
    return serial && k >= 4096u && k <= 6144u && bytes < 8192u;
}

template <typename ColIdx>
Wh3SlotInputs build_slot_inputs(const Wh3DecoderBase* dec, const CompiledSystemT<ColIdx>* sys,
                                uint16_t* slots) noexcept {
    for (uint32_t i = 0; i < dec->committed_count; ++i) {
        const uint32_t r = sys->pkt_row_perm ? sys->pkt_row_perm[i] : i;
        slots[i] = (dec->check_repair && r == dec->K) ? UINT16_MAX : dec->rx_slots16[r];
    }
    return {slots, dec->output_blocks, dec->extra_blocks, dec->check_repair, dec->K, dec->block_bytes};
}

template <typename ColIdx>
inline void build_decoder_input_ptrs(const Wh3DecoderBase* dec,
                                     CompiledSystemT<ColIdx>* sys,
                                     const uint8_t** input_ptrs,
                                     bool is_prevalidate) noexcept {
    const uint32_t pkt_count = dec->committed_count;
    auto slot_to_ptr = [&](uint32_t slot) noexcept -> const uint8_t* {
        return (slot < dec->K)
            ? (dec->output_blocks + static_cast<size_t>(slot) * dec->block_bytes)
            : (dec->extra_blocks  + static_cast<size_t>(slot - dec->K) * dec->block_bytes);
    };
    if (is_prevalidate && dec->check_repair) {
        // The final equation comes from the caller and may itself occupy a
        // reserved systematic slot. Use the backup for the decoded equation.
        for (uint32_t r = 0; r < pkt_count; ++r) {
            const uint32_t id = sys->pkt_row_perm ? sys->pkt_row_perm[r] : r;
            input_ptrs[r] = id == dec->K ? dec->check_repair : slot_to_ptr(dec->get_rx_slot(id));
        }
        return;
    }
    if (is_prevalidate) {
        // P2A-P1-15: Respect `pkt_row_perm` in `prevalidate` without mutating `sys->O` or `pkt_row_perm`!
        if (sys->pkt_row_perm != nullptr) {
            const ColIdx* perm = sys->pkt_row_perm;
            for (uint32_t r = 0u; r < pkt_count; ++r) {
                input_ptrs[r] = slot_to_ptr(dec->get_rx_slot(static_cast<uint32_t>(perm[r])));
            }
        } else {
            for (uint32_t r = 0u; r < pkt_count; ++r) {
                input_ptrs[r] = slot_to_ptr(dec->get_rx_slot(r));
            }
        }
        return;
    }
    // OPT-08b: Final Phase-4 `execute` builds sequential `input_ptrs` and renumbers `sys->O` in ONE pass!
    if ((sys->has_piv4_tape() || sys->piv5_cols != nullptr) && sys->composed_Z_panels == nullptr) {
        if (sys->pkt_row_perm != nullptr) {
            const ColIdx* perm = sys->pkt_row_perm;
            for (uint32_t r = 0u; r < pkt_count; ++r) {
                input_ptrs[r] = slot_to_ptr(dec->get_rx_slot(static_cast<uint32_t>(perm[r])));
            }
            sys->pkt_row_perm = nullptr;
        } else {
            uint32_t seq_pkt = 0u;
            const uint32_t total_rows = sys->p0 + sys->q;
            for (uint32_t idx = 0u; idx < total_rows; ++idx) {
                const uint32_t row = static_cast<uint32_t>(sys->O[idx]);
                if (row < pkt_count) {
                    input_ptrs[seq_pkt] = slot_to_ptr(dec->get_rx_slot(row));
                    sys->O[idx] = static_cast<ColIdx>(seq_pkt);
                    ++seq_pkt;
                }
            }
        }
    } else {
        for (uint32_t r = 0u; r < pkt_count; ++r) {
            input_ptrs[r] = slot_to_ptr(dec->get_rx_slot(r));
        }
    }
}

// ============================================================================
// Post-Compaction Unified Adaptive Last-Pass Output Projection
// ============================================================================
//
// 3-Space Coordinate Map & Zero-Scratch `direct_w` Invariant:
//
//   (1) Wire Source IDs : orig_id in [0 .. K - 1]
//              |  support sampler + post-Step-9 `c2s` map (`col_to_slot`)
//              v
//   (2) Compacted Slots : [0 ............ p0 - 1] | [p0 .... p0 + r - 1] | [p0 + r .. p0 + r + f - 1]
//                         |<--- Peeled Pivots -->| |<-- Dense Pivots -->| |<--- Dense Free Vars --->|
//   (3) Dense `u`-Space :      (eliminated)           piv_cols[0..r-1]         free_cols[0..f-1]
//                                                  (already compacted to     (already compacted to
//                                                   [0..r-1] in Step 9!)      [r..r+f-1] in Step 9!)
//
//   Pass 1 (`f = 0`):
//     - Materializes homogeneous `D^0[0 .. p0 - 1]` along the forward peeling tape (incl. `GroupFour`).
//     - Leaves `D^0[p0 .. p0 + u - 1] == 0`, so `W` stays aliased in-place at `d_stripe + p0 * 64`
//       (`direct_w == true`, `+0 B` `decoder_workspace_bytes()` and `+0 B` per-worker `W4` scratch!).
//
//   Post-Compaction Reverse-Adjoint Projection (`m = miss_cnt <= h2_blk * 8 <= 96`):
//     - Because Step 9 has ALREADY compacted `piv4`/`piv5`/`precode_cols` and `mv` supports into
//       contiguous `[0..p0-1 | p0..p0+r-1 | p0+r..p0+r+f-1]` slot coordinates, a single `p0`-step
//       backward adjoint walk `adj[0..n-1]` (staged inside idle `worker_full_base`, `+0 B` arena)
//       extracts `[M_p | M_f]` directly at `adj[p0 .. p0 + r + f - 1]` with ZERO `_pext_u64` or
//       non-monotone pivot-ordering permutations across all 10 ISAs.
//     - Universal Ordinary Spine (`m > 64` or `m >= 2 * L`):
//         per strip: `W ^= Y * f`, then `P_inact = M_p * W ^ M_f * f` (inside `ab_buf`),
//         `Missing[0..m-1] = S_peeled * D^0[0..p0-1] ^ P_inact[0..m-1]`.
//     - Conditional 1-Word Compile-Time Fold (`f <= 64 && m <= 64 && m < 2 * L`):
//         at compile time: `M_fold = M_f ^ M_p * Y` (via 16-entry nibble LUT, `0` `Y_panels` touch),
//         per strip: skip `pivot_backsub`, `P_inact = M_p * W ^ M_fold * f`.
template <typename ColIdx>
WH3_NOINLINE bool build_post_compaction_output_proj(const Wh3PcParams& pm,
                                                    const Wh3KernelTable& kt,
                                                    const CompiledSystemT<ColIdx>& sys,
                                                    const uint64_t* sys_received_bits,
                                                    uint32_t k_blocks,
                                                    uint32_t m_miss,
                                                    uint32_t num_strips_64,
                                                    uint32_t block_bytes,
                                                    size_t h2_blk,
                                                    size_t workers_total_b,
                                                    uint8_t* worker_full_base,
                                                    MissCacheView* mv,
                                                    Wh3BumpArena* arena,
                                                    Wh3OutputProjPlan* out_plan) noexcept {
    if (m_miss == 0u || block_bytes < 256u || num_strips_64 < 4u) return false;
    if (sys.reindexed_d_stripe == 0u || sys.composed_Z_panels != nullptr) return false;
    if (!sys.has_piv4_tape() && sys.piv5_cols == nullptr) return false;
    if (mv->mode != MissCacheMode::kFlatCols) return false;

    const uint32_t m_blk = (m_miss + 7u) / 8u;
    if (m_blk > h2_blk || m_miss > 96u) return false;
    if (m_miss + 1u > sys.u + 8u) return false;
    if constexpr (sizeof(ColIdx) == 2u) {
        if (sys.p0 + m_miss >= 0xFFFFu) return false; // preserve 0xFFFF deg-6 sentinel
    }
    const size_t adj_elem_b = (m_miss <= 64u) ? sizeof(uint64_t) : sizeof(Wh3Tag96);
    if (static_cast<size_t>(pm.n) * adj_elem_b > workers_total_b) return false;

    uint32_t total_pkt_pivs = 0u;
    for (uint32_t r_idx = 0u; r_idx < sys.num_piv_runs; ++r_idx) {
        total_pkt_pivs += sys.piv_run_lens[r_idx];
    }
    const uint32_t pre_pivs = (sys.num_piv_runs > 0u) ? (sys.num_piv_runs - 1u) : 0u;
    if (total_pkt_pivs + pre_pivs != sys.p0) return false;

    const size_t mp_cells    = static_cast<size_t>(m_blk) * sys.r_blk;
    const size_t mf_cells    = static_cast<size_t>(m_blk) * sys.f_blk;
    const size_t mp_pan_b    = (mp_cells > 0u) ? wh3_align_up_64(mp_cells * sizeof(uint64_t)) : 0u;
    const size_t mf_pan_b    = (mf_cells > 0u) ? wh3_align_up_64(mf_cells * sizeof(uint64_t)) : 0u;
    const size_t extra_max_b = wh3_align_up_64(static_cast<size_t>(m_miss) * sizeof(Wh3ProjExtraRow));
    const size_t base_need_b = mp_pan_b + mf_pan_b + extra_max_b;
    if (arena->remaining() < base_need_b) return false;

    const bool has_gfni = (kt.isa_id == WirehairV3Isa_AVX2_GFNI) ||
                          (kt.isa_id == WirehairV3Isa_AVX512_GFNI);
    const bool want_lut = isa_wants_panel_lut32(kt.isa_id);
    const size_t mp_lut_b = (want_lut && mp_cells > 0u) ? wh3_align_up_64(mp_cells * 32u) : 0u;
    const size_t mf_lut_b = (want_lut && mf_cells > 0u) ? wh3_align_up_64(mf_cells * 32u) : 0u;
    const size_t lut_b    = mp_lut_b + mf_lut_b;
    const bool have_lut   = want_lut && (lut_b <= 65536u) && (arena->remaining() >= base_need_b + lut_b);

    const uint64_t blk_cost = has_gfni ? 16ULL : (have_lut ? 24ULL : 36ULL);
    const uint64_t proj_ops = blk_cost * (mp_cells + mf_cells) + (sys.p0 / num_strips_64);
    if (proj_ops >= 4ULL * sys.p0) return false;

    const size_t mark_before = arena->mark();
    uint64_t* mp_pan = (mp_cells > 0u) ? arena->alloc<uint64_t>(mp_cells) : nullptr;
    uint64_t* mf_pan = (mf_cells > 0u) ? arena->alloc<uint64_t>(mf_cells) : nullptr;
    auto* extra_rows = arena->alloc<Wh3ProjExtraRow>(m_miss);
    uint8_t* mp_lut  = (have_lut && mp_cells > 0u) ? arena->alloc<uint8_t>(mp_cells * 32u) : nullptr;
    uint8_t* mf_lut  = (have_lut && mf_cells > 0u) ? arena->alloc<uint8_t>(mf_cells * 32u) : nullptr;
    if ((mp_cells > 0u && mp_pan == nullptr) ||
        (mf_cells > 0u && mf_pan == nullptr) ||
        extra_rows == nullptr ||
        (have_lut && mp_cells > 0u && mp_lut == nullptr) ||
        (have_lut && mf_cells > 0u && mf_lut == nullptr)) {
        arena->rewind(mark_before);
        return false;
    }

    const uint32_t deg = pm.rule.max_supp_deg;
    const uint32_t p0  = sys.p0;
    const ColIdx zero_slot = static_cast<ColIdx>(p0 + m_miss);

    auto get_mut_row = [&](uint32_t idx) noexcept -> ColIdx* {
        if constexpr (sizeof(ColIdx) == 4u) {
            return const_cast<ColIdx*>(mv->u32_flat) + static_cast<size_t>(idx) * deg;
        } else {
            if (idx < mv->lo_cnt) {
                return const_cast<ColIdx*>(mv->u16_lo) + static_cast<size_t>(idx) * deg;
            }
            return const_cast<ColIdx*>(mv->u16_hi) + static_cast<size_t>(idx - mv->lo_cnt) * deg;
        }
    };

    uint32_t bit_w = 0u;
    uint64_t bit_cur = (k_blocks > 0u) ? ~sys_received_bits[0] : 0ULL;
    auto next_orig_id = [&](uint32_t idx) noexcept -> uint32_t {
        if (mv->miss_ids_u32 != nullptr) return mv->miss_ids_u32[idx];
        if (mv->miss_ids_u16 != nullptr) return mv->miss_ids_u16[idx];
        while (bit_cur == 0ULL) {
            ++bit_w;
            bit_cur = ~sys_received_bits[bit_w];
        }
        const uint32_t id = bit_w * 64u + wh3_ctz64(bit_cur);
        bit_cur &= (bit_cur - 1ULL);
        return id;
    };

    uint32_t n_extra = 0u;
    const bool do_fold = (m_miss <= 64u) && (sys.free_f <= 64u) && (m_miss < 2u * num_strips_64);

    if (m_miss <= 64u) {
        uint64_t* adj = start_trivial_array<uint64_t>(worker_full_base, pm.n);
        std::memset(adj, 0, static_cast<size_t>(pm.n) * sizeof(uint64_t));

        for (uint32_t i = 0u; i < m_miss; ++i) {
            const uint32_t orig_id = next_orig_id(i);
            ColIdx* row            = get_mut_row(i);
            const uint64_t bit     = uint64_t{1u} << i;
            ColIdx peeled[6];
            uint32_t kp = 0u;
            for (uint32_t t = 0u; t < deg; ++t) {
                const ColIdx slot = row[t];
                if (deg == 6u && slot == col_sentinel<ColIdx>()) break;
                adj[slot] ^= bit;
                if (slot < p0) peeled[kp++] = slot;
            }
            if (kp < deg) {
                for (uint32_t t = 0u; t < kp; ++t) row[t] = peeled[t];
                row[kp] = static_cast<ColIdx>(p0 + i);
                for (uint32_t t = kp + 1u; t < deg; ++t) row[t] = zero_slot;
            } else {
                extra_rows[n_extra++] = Wh3ProjExtraRow{orig_id, static_cast<uint16_t>(i), 0u};
            }
        }

        uint32_t step    = p0;
        uint32_t pkt_idx = total_pkt_pivs;
        for (uint32_t r_rem = sys.num_piv_runs; r_rem > 0u; --r_rem) {
            const uint32_t r_idx = r_rem - 1u;
            const uint32_t rlen  = sys.piv_run_lens[r_idx];
            if (sys.piv5_cols != nullptr) {
                for (uint32_t k = 0u; k < rlen; ++k) {
                    --step; --pkt_idx;
                    const uint64_t a = adj[step];
                    if (a == 0ULL) continue;
                    const ColIdx* c = sys.piv5_cols + static_cast<size_t>(pkt_idx) * 5u;
                    adj[c[0]] ^= a; adj[c[1]] ^= a; adj[c[2]] ^= a; adj[c[3]] ^= a; adj[c[4]] ^= a;
                }
            } else if (sys.piv4_cols != nullptr) {
                for (uint32_t k = 0u; k < rlen; ++k) {
                    --step; --pkt_idx;
                    const uint64_t a = adj[step];
                    if (a == 0ULL) continue;
                    const ColIdx* c = sys.piv4_cols + static_cast<size_t>(pkt_idx) * 4u;
                    adj[c[0]] ^= a; adj[c[1]] ^= a; adj[c[2]] ^= a; adj[c[3]] ^= a;
                }
            } else if constexpr (sizeof(ColIdx) == 4u) {
                for (uint32_t k = 0u; k < rlen; ++k) {
                    --step; --pkt_idx;
                    const uint64_t a = adj[step];
                    if (a == 0ULL) continue;
                    const uint16_t* lo = sys.piv4_lo16 + static_cast<size_t>(pkt_idx) * 4u;
                    uint32_t c0 = lo[0], c1 = lo[1], c2 = lo[2], c3 = lo[3];
                    if (sys.piv4_hi4 != nullptr) {
                        const uint32_t h = sys.piv4_hi4[pkt_idx];
                        if (h != 0u) [[unlikely]] {
                            c0 |= (h & 1u) << 16u;
                            c1 |= (h & 2u) << 15u;
                            c2 |= (h & 4u) << 14u;
                            c3 |= (h & 8u) << 13u;
                        }
                    }
                    adj[c0] ^= a; adj[c1] ^= a; adj[c2] ^= a; adj[c3] ^= a;
                }
            }
            if (r_idx > 0u) {
                --step;
                const uint64_t a = adj[step];
                if (a != 0ULL) {
                    const uint32_t pr  = static_cast<uint32_t>(sys.O[step]) - sys.pkt_count;
                    const uint32_t beg = sys.precode_offsets[pr];
                    const uint32_t end = sys.precode_offsets[pr + 1u];
                    for (uint32_t j = beg; j + 1u < end; ++j) {
                        adj[sys.precode_cols[j]] ^= a;
                    }
                }
            }
        }

        // 1-word compile-time fold M_fold = M_f ^ M_p * Y (f <= 64, m <= 64, m < 2 * L):
        if (do_fold && sys.rank_r > 0u && sys.free_f > 0u) {
            uint64_t mf_pad[64]{};
            for (uint32_t c = 0u; c < sys.free_f; ++c) mf_pad[c] = adj[p0 + sys.rank_r + c];
            uint64_t lut_lo[16];
            uint64_t lut_hi[16];
            for (uint32_t bi = 0u; bi < sys.r_blk; ++bi) {
                const uint32_t r_base = bi * 8u;
                const uint32_t r_lim  = (r_base + 8u <= sys.rank_r) ? 8u : (sys.rank_r - r_base);
                lut_lo[0] = 0ULL;
                lut_hi[0] = 0ULL;
                const uint32_t lim_lo = (r_lim < 4u) ? r_lim : 4u;
                for (uint32_t b = 0u; b < lim_lo; ++b) {
                    const uint32_t base = 1u << b;
                    const uint64_t mv_col = adj[p0 + r_base + b];
                    for (uint32_t m = 0u; m < base; ++m) lut_lo[base | m] = lut_lo[m] ^ mv_col;
                }
                for (uint32_t m = (1u << lim_lo); m < 16u; ++m) lut_lo[m] = lut_lo[m & ((1u << lim_lo) - 1u)];
                const uint32_t lim_hi = (r_lim > 4u) ? (r_lim - 4u) : 0u;
                for (uint32_t b = 0u; b < lim_hi; ++b) {
                    const uint32_t base = 1u << b;
                    const uint64_t mv_col = adj[p0 + r_base + 4u + b];
                    for (uint32_t m = 0u; m < base; ++m) lut_hi[base | m] = lut_hi[m] ^ mv_col;
                }
                for (uint32_t m = (1u << lim_hi); m < 16u; ++m) lut_hi[m] = lut_hi[m & ((1u << lim_hi) - 1u)];

                const uint64_t* y_row = sys.Y_panels + static_cast<size_t>(bi) * sys.f_blk;
                for (uint32_t bj = 0u; bj < sys.f_blk; ++bj) {
                    const uint64_t mat = y_row[bj];
                    if (mat == 0ULL) continue;
                    const uint64_t col_masks = unpack_8x8_col_bytes_from_gfni(mat);
                    const uint32_t c_base    = bj * 8u;
                    for (uint32_t cj = 0u; cj < 8u; ++cj) {
                        const uint32_t cmask = static_cast<uint32_t>((col_masks >> (cj * 8u)) & 0xFFu);
                        mf_pad[c_base + cj] ^= (lut_lo[cmask & 0xFu] ^ lut_hi[cmask >> 4u]);
                    }
                }
            }
            for (uint32_t c = 0u; c < sys.free_f; ++c) adj[p0 + sys.rank_r + c] = mf_pad[c];
        }

        auto pack_cols_64 = [&](const uint64_t* src_cols, uint32_t n_cols, uint32_t n_cblk, uint64_t* dst_pan) noexcept {
            for (uint32_t bj = 0u; bj < n_cblk; ++bj) {
                const uint32_t c_base = bj * 8u;
                const uint32_t c_lim  = (c_base + 8u <= n_cols) ? 8u : (n_cols - c_base);
                uint64_t col_w[8];
                for (uint32_t cj = 0u; cj < 8u; ++cj) {
                    col_w[cj] = (cj < c_lim) ? src_cols[c_base + cj] : 0ULL;
                }
                transpose_8x8_bytes_u64(col_w);
                for (uint32_t bi = 0u; bi < m_blk; ++bi) {
                    dst_pan[static_cast<size_t>(bi) * n_cblk + bj] = pack_8x8_gfni_from_col_bytes(col_w[bi]);
                }
            }
        };
        if (mp_cells > 0u) pack_cols_64(adj + p0, sys.rank_r, sys.r_blk, mp_pan);
        if (mf_cells > 0u) pack_cols_64(adj + p0 + sys.rank_r, sys.free_f, sys.f_blk, mf_pan);
    } else {
        // 64 < m_miss <= 96 (Ordinary Projection spine: 2-word reverse adjoint, per-strip W ^= Y * f)
        Wh3Tag96* adj = start_trivial_array<Wh3Tag96>(worker_full_base, pm.n);
        std::memset(adj, 0, static_cast<size_t>(pm.n) * sizeof(Wh3Tag96));

        for (uint32_t i = 0u; i < m_miss; ++i) {
            const uint32_t orig_id = next_orig_id(i);
            ColIdx* row            = get_mut_row(i);
            const uint64_t b_lo    = (i < 64u) ? (uint64_t{1u} << i) : 0ULL;
            const uint64_t b_hi    = (i >= 64u) ? (uint64_t{1u} << (i - 64u)) : 0ULL;
            ColIdx peeled[6];
            uint32_t kp = 0u;
            for (uint32_t t = 0u; t < deg; ++t) {
                const ColIdx slot = row[t];
                if (deg == 6u && slot == col_sentinel<ColIdx>()) break;
                adj[slot].a ^= b_lo;
                adj[slot].b ^= b_hi;
                if (slot < p0) peeled[kp++] = slot;
            }
            if (kp < deg) {
                for (uint32_t t = 0u; t < kp; ++t) row[t] = peeled[t];
                row[kp] = static_cast<ColIdx>(p0 + i);
                for (uint32_t t = kp + 1u; t < deg; ++t) row[t] = zero_slot;
            } else {
                extra_rows[n_extra++] = Wh3ProjExtraRow{orig_id, static_cast<uint16_t>(i), 0u};
            }
        }

        uint32_t step    = p0;
        uint32_t pkt_idx = total_pkt_pivs;
        for (uint32_t r_rem = sys.num_piv_runs; r_rem > 0u; --r_rem) {
            const uint32_t r_idx = r_rem - 1u;
            const uint32_t rlen  = sys.piv_run_lens[r_idx];
            if (sys.piv5_cols != nullptr) {
                for (uint32_t k = 0u; k < rlen; ++k) {
                    --step; --pkt_idx;
                    const Wh3Tag96 a = adj[step];
                    if ((a.a | a.b) == 0ULL) continue;
                    const ColIdx* c = sys.piv5_cols + static_cast<size_t>(pkt_idx) * 5u;
                    for (uint32_t t = 0u; t < 5u; ++t) { adj[c[t]].a ^= a.a; adj[c[t]].b ^= a.b; }
                }
            } else if (sys.piv4_cols != nullptr) {
                for (uint32_t k = 0u; k < rlen; ++k) {
                    --step; --pkt_idx;
                    const Wh3Tag96 a = adj[step];
                    if ((a.a | a.b) == 0ULL) continue;
                    const ColIdx* c = sys.piv4_cols + static_cast<size_t>(pkt_idx) * 4u;
                    for (uint32_t t = 0u; t < 4u; ++t) { adj[c[t]].a ^= a.a; adj[c[t]].b ^= a.b; }
                }
            } else if constexpr (sizeof(ColIdx) == 4u) {
                for (uint32_t k = 0u; k < rlen; ++k) {
                    --step; --pkt_idx;
                    const Wh3Tag96 a = adj[step];
                    if ((a.a | a.b) == 0ULL) continue;
                    const uint16_t* lo = sys.piv4_lo16 + static_cast<size_t>(pkt_idx) * 4u;
                    uint32_t cs[4] = {lo[0], lo[1], lo[2], lo[3]};
                    if (sys.piv4_hi4 != nullptr) {
                        const uint32_t h = sys.piv4_hi4[pkt_idx];
                        if (h != 0u) [[unlikely]] {
                            cs[0] |= (h & 1u) << 16u;
                            cs[1] |= (h & 2u) << 15u;
                            cs[2] |= (h & 4u) << 14u;
                            cs[3] |= (h & 8u) << 13u;
                        }
                    }
                    for (uint32_t t = 0u; t < 4u; ++t) { adj[cs[t]].a ^= a.a; adj[cs[t]].b ^= a.b; }
                }
            }
            if (r_idx > 0u) {
                --step;
                const Wh3Tag96 a = adj[step];
                if ((a.a | a.b) != 0ULL) {
                    const uint32_t pr  = static_cast<uint32_t>(sys.O[step]) - sys.pkt_count;
                    const uint32_t beg = sys.precode_offsets[pr];
                    const uint32_t end = sys.precode_offsets[pr + 1u];
                    for (uint32_t j = beg; j + 1u < end; ++j) {
                        const ColIdx dst = sys.precode_cols[j];
                        adj[dst].a ^= a.a;
                        adj[dst].b ^= a.b;
                    }
                }
            }
        }

        auto pack_cols_96 = [&](const Wh3Tag96* src_cols, uint32_t n_cols, uint32_t n_cblk, uint64_t* dst_pan) noexcept {
            for (uint32_t bj = 0u; bj < n_cblk; ++bj) {
                const uint32_t c_base = bj * 8u;
                const uint32_t c_lim  = (c_base + 8u <= n_cols) ? 8u : (n_cols - c_base);
                uint64_t col_lo[8];
                uint64_t col_hi[8];
                for (uint32_t cj = 0u; cj < 8u; ++cj) {
                    col_lo[cj] = (cj < c_lim) ? src_cols[c_base + cj].a : 0ULL;
                    col_hi[cj] = (cj < c_lim) ? src_cols[c_base + cj].b : 0ULL;
                }
                transpose_8x8_bytes_u64(col_lo);
                transpose_8x8_bytes_u64(col_hi);
                for (uint32_t bi = 0u; bi < 8u; ++bi) {
                    dst_pan[static_cast<size_t>(bi) * n_cblk + bj] = pack_8x8_gfni_from_col_bytes(col_lo[bi]);
                }
                for (uint32_t bi = 8u; bi < m_blk; ++bi) {
                    dst_pan[static_cast<size_t>(bi) * n_cblk + bj] = pack_8x8_gfni_from_col_bytes(col_hi[bi - 8u]);
                }
            }
        };
        if (mp_cells > 0u) pack_cols_96(adj + p0, sys.rank_r, sys.r_blk, mp_pan);
        if (mf_cells > 0u) pack_cols_96(adj + p0 + sys.rank_r, sys.free_f, sys.f_blk, mf_pan);
    }

    if (have_lut) {
        if (mp_cells > 0u) pack_gfni_panel_to_lut32(mp_pan, mp_cells, mp_lut);
        if (mf_cells > 0u) pack_gfni_panel_to_lut32(mf_pan, mf_cells, mf_lut);
    }

    out_plan->M_p_panels = mp_pan;
    out_plan->M_f_panels = mf_pan;
    out_plan->M_p_lut32  = mp_lut;
    out_plan->M_f_lut32  = mf_lut;
    out_plan->m_rows     = m_miss;
    out_plan->m_blk      = m_blk;
    out_plan->folded     = static_cast<uint8_t>(do_fold ? 1u : 0u);
    mv->proj_extra_rows  = extra_rows;
    mv->proj_extra_count = n_extra;
    mv->proj_p0          = p0;
    return true;
}

template <typename ColIdx>
WH3_NOINLINE WirehairV3Result run_decoder_phase4_core(Wh3DecoderBase* dec,
                                                      CompiledSystemT<ColIdx>* sys,
                                                      const uint8_t** opt_stack_ptrs,
                                                      uint64_t* opt_stack_miss_raw64,
                                                      size_t stack_miss_bytes,
                                                      uint8_t* opt_stack_ab,
                                                      Wh3BumpArena* arena) noexcept {
    const Wh3PcParams& pm    = dec->pm;
    const Wh3KernelTable& kt = *dec->kernels;
    const uint32_t pkt_count = dec->committed_count;
    const uint32_t miss_cnt  = dec->K - dec->sys_received_count;
    const uint32_t deg       = pm.rule.max_supp_deg;

    // BUG-23: Pc32 PackedEmit5 requires exact degree-5 rule!
    if constexpr (sizeof(ColIdx) == 4u) {
        if (deg != 5u) return WirehairV3_InvalidInput;
    }

    uint32_t num_u64_lanes = 0u, tail_bytes = 0u;
    wh3_split_sparse_lanes(dec->block_bytes, num_u64_lanes, tail_bytes);
    const uint32_t num_strips_64 = (num_u64_lanes + 7u) / 8u;
    const uint32_t u64_bytes     = num_u64_lanes * 8u;

    // Ruling 1 + P2-OPT-03: In-place `W` workspace inside `(n + 8) * 64` `d_stripe` + optional 1T stack `ab_buf`!
    const size_t h2_blk     = 2u * ((static_cast<size_t>(pm.h) + 7u) / 8u);
    const size_t d_str_b    = wh3_align_up_64(static_cast<size_t>(pm.n + 8u) * 64u);
    const size_t q_blk      = (sys->q_blk > 1u) ? sys->q_blk : 1u;
    const size_t r_blk      = (sys->r_blk > 1u) ? sys->r_blk : 1u;
    const size_t w_buf_b    = (sys->reindexed_d_stripe != 0u) ? 0u : wh3_align_up_64(r_blk * 512u);
    const size_t e_buf_b    = wh3_align_up_64(q_blk * 512u);
    const size_t bkt_b      = wh3_align_up_64(static_cast<size_t>(sys->m3_blk) * 512u);
    const size_t pen_1      = wh3_align_up_64((2u * static_cast<size_t>(pm.h) + 2u) * 64u);
    const size_t pen_2      = wh3_align_up_64(h2_blk * 512u);
    const size_t pen_b      = (pen_1 > pen_2) ? pen_1 : pen_2;
    const size_t comp_b = (sys->composed_Z_panels != nullptr)
        ? wh3_align_up_64(((static_cast<size_t>(sys->pkt_count) + 7u) / 8u) * 512u)
        : 0u;
    size_t shared_b = e_buf_b;
    if (bkt_b > shared_b)  shared_b = bkt_b;
    if (pen_b > shared_b)  shared_b = pen_b;
    if (comp_b > shared_b) shared_b = comp_b;

    const uint32_t nw = (num_strips_64 > 0u)
        ? ((dec->max_strip_workers < num_strips_64) ? dec->max_strip_workers : num_strips_64)
        : 1u;
    const uint32_t dec_strip_grp = choose_decoder_strip_group(
        pm.k, num_strips_64, nw, (w_buf_b == 0u));
    uint8_t* const stack_ab_1t = (nw == 1u) ? opt_stack_ab : nullptr;
    const size_t ab_buf_b      = (stack_ab_1t != nullptr) ? 0u : wh3_align_up_64(h2_blk * 512u);
    const size_t worker_full_stride = static_cast<size_t>(dec_strip_grp) * d_str_b + w_buf_b + shared_b +
                                      group_bucket_bytes(dec_strip_grp, sys->m3_blk) + ab_buf_b;
    const size_t dec_stage_ptrs_b   = (dec_strip_grp == 4u)
        ? wh3_align_up_64(static_cast<size_t>(pkt_count) * sizeof(const uint8_t*))
        : 0u;
    const size_t workers_only_b     = static_cast<size_t>(nw) * worker_full_stride;
    const uint32_t p4_max_workers   = (dec->exec.parallel_for != nullptr && dec->exec.max_workers > 1u)
        ? static_cast<uint32_t>(dec->exec.max_workers)
        : 1u;
    L3DecoderSlabParams l3_slab{};
    if (!compute_l3_slab_params(
            pm, dec->block_bytes, num_strips_64, p4_max_workers, kt.isa_id, dec_strip_grp,
            d_str_b, w_buf_b, shared_b, ab_buf_b, &l3_slab)) {
        return WirehairV3_BufferTooSmall;
    }
    const size_t base_workers_tot_b = workers_only_b + dec_stage_ptrs_b;
    size_t workers_total_b          = (l3_slab.slab_strips >= 2u && l3_slab.total_bytes > base_workers_tot_b)
        ? l3_slab.total_bytes
        : base_workers_tot_b;

    // 1. P2-OPT-07: Place `c2s_low` directly at its final post-compaction offset above `input_ptrs` whenever safe,
    //    avoiding the redundant 2nd `memmove` (`-36 KiB` copy at 16K), NEVER touching `rx_ids` / `rx_slots`!
    bool compact = use_slot_inputs(pm.k, dec->block_bytes, dec->exec.max_workers == 1);
    if (compact) {
        // Actual panel and missing-packet counts are often below the budget.
        // Prefer direct pointers whenever they fit alongside the complete cache;
        // if L3-slab padding alone would force `compact = true` (which disables L3 slab anyway),
        // drop back to `base_workers_tot_b` first so 1T keeps direct pointers!
        size_t end = sys->panels_end_off;
        if (sys->reindexed_d_stripe && sys->C && sys->panels_beg_off > sys->compact_dst_off &&
            end > sys->panels_beg_off) end -= sys->panels_beg_off - sys->compact_dst_off;
        const size_t direct = wh3_align_up_64(end) +
                              wh3_align_up_64(static_cast<size_t>(pkt_count) * sizeof(const uint8_t*));
        const size_t miss_bytes = static_cast<size_t>(miss_cnt) * deg * sizeof(uint16_t);
        const size_t extra = miss_bytes > stack_miss_bytes
            ? wh3_align_up_64(miss_bytes - stack_miss_bytes + deg * sizeof(uint16_t)) : 0u;
        if (l3_slab.slab_strips >= 2u && direct + workers_total_b + extra > arena->cap) {
            l3_slab         = {};
            workers_total_b = base_workers_tot_b;
        }
        compact = direct + workers_total_b + extra > arena->cap;
    }
    dec->last_solve_compact = compact ? 1u : 0u;
    const size_t in_ptrs_arena_b = (opt_stack_ptrs != nullptr)
        ? 0u
        : wh3_align_up_64(static_cast<size_t>(pkt_count) * (compact ? sizeof(uint16_t) : sizeof(const uint8_t*)));
    const size_t c2s_bytes = static_cast<size_t>(pm.n) * sizeof(ColIdx);
    ColIdx* c2s_low = nullptr;
    if (sys->reindexed_d_stripe != 0u && sys->C != nullptr) {
        if (sys->panels_beg_off > sys->compact_dst_off && sys->panels_end_off > sys->panels_beg_off) {
            const size_t new_panels_end = sys->compact_dst_off + (sys->panels_end_off - sys->panels_beg_off);
            const size_t final_c2s_off  = wh3_align_up_64(new_panels_end) + in_ptrs_arena_b;
            const size_t old_end64      = wh3_align_up_64(sys->panels_end_off);
            const size_t stage_off      = (final_c2s_off >= old_end64) ? final_c2s_off : old_end64;
            if (stage_off + wh3_align_up_64(c2s_bytes) > arena->cap) return WirehairV3_BufferTooSmall;
            ColIdx* c2s_save = start_trivial_array<ColIdx>(arena->base + stage_off, pm.n);
            std::memmove(c2s_save, sys->C, c2s_bytes);
            compact_decoder_sys_after_c2s<ColIdx>(sys, arena);
            c2s_low = c2s_save;
        } else {
            c2s_low = sys->C;
        }
    }
    arena->rewind(sys->panels_end_off);

    if (c2s_low != nullptr && in_ptrs_arena_b > 0u) {
        const size_t safe_off = wh3_align_up_64(sys->panels_end_off) + in_ptrs_arena_b;
        if (safe_off + wh3_align_up_64(c2s_bytes) > arena->cap) return WirehairV3_BufferTooSmall;
        uint8_t* safe_c2s_dst = arena->base + safe_off;
        if (safe_c2s_dst != reinterpret_cast<uint8_t*>(c2s_low)) {
            std::memmove(safe_c2s_dst, c2s_low, c2s_bytes);
            c2s_low = start_trivial_array<ColIdx>(safe_c2s_dst, pm.n);
        }
    }

    const uint8_t** input_ptrs = opt_stack_ptrs;
    Wh3SlotInputs inputs{};
    if (compact) {
        auto* slots = arena->alloc<uint16_t>(pkt_count);
        if (!slots) return WirehairV3_BufferTooSmall;
        inputs = build_slot_inputs(dec, sys, slots);
    } else {
        if (!input_ptrs) input_ptrs = arena->alloc<const uint8_t*>(pkt_count);
        if (!input_ptrs) return WirehairV3_BufferTooSmall;
        build_decoder_input_ptrs<ColIdx>(dec, sys, input_ptrs, false);
    }
    const size_t after_input_ptrs_mark = arena->mark();

    // 2. Now `input_ptrs` is 100% built (no further reads of `rx_ids` / `rx_slots`!).
    //    Sample & remap 100% of missing systematic supports, pinning arena slices at top of `exec_ws`!
    const uint32_t miss_cap    = dec->K;
    const uint32_t cached_miss = (miss_cnt < miss_cap) ? miss_cnt : miss_cap;
    if (cached_miss != miss_cnt) return WirehairV3_BufferTooSmall; // P2A-P1-17: 100% cache invariant!
    MissCacheView mv{};
    const size_t c2s_end_off = (c2s_low != nullptr)
        ? wh3_align_up_64(static_cast<size_t>(reinterpret_cast<uint8_t*>(c2s_low) - arena->base) + c2s_bytes)
        : after_input_ptrs_mark;

    auto alloc_top_bytes = [&](size_t bytes) noexcept -> uint8_t* {
        const size_t aligned = wh3_align_up_64(bytes);
        if (arena->cap < aligned) return nullptr;
        const size_t new_cap = arena->cap - aligned;
        if (new_cap < c2s_end_off || new_cap < after_input_ptrs_mark + workers_total_b) return nullptr;
        arena->cap = new_cap;
        arena->note_peak();
        return arena->base + new_cap;
    };

    const size_t avail_for_miss = (arena->cap > after_input_ptrs_mark + workers_total_b &&
                                   arena->cap > c2s_end_off)
        ? ((arena->cap - (after_input_ptrs_mark + workers_total_b)) < (arena->cap - c2s_end_off)
            ? (arena->cap - (after_input_ptrs_mark + workers_total_b))
            : (arena->cap - c2s_end_off))
        : 0u;

    if (cached_miss > 0u) {
        uint32_t id_chunk[160];
        if constexpr (sizeof(ColIdx) == 2u) {
            const uint16_t* c2s16 = reinterpret_cast<const uint16_t*>(c2s_low);
            const size_t flat_hi_b   = wh3_align_up_64(static_cast<size_t>(cached_miss) * deg * sizeof(uint16_t));
            const size_t ids32_all_b = wh3_align_up_64(static_cast<size_t>(cached_miss) * sizeof(uint32_t));
            const bool use_pack14    = (deg == 5u && pm.n > 8192u && pm.n <= 16384u);

            // P2-OPT-01 + P2A-P1-16: Fast 1-shot 32-bit `miss_ids_u32` + flat `u16_hi` whenever `avail_for_miss` fits
            // (reusing 1T `opt_stack_miss_raw64` for `m_ids32` when `stack_miss_bytes >= cached_miss * 4`, 0 `void*` aliasing!):
            const bool ids32_on_stack = (opt_stack_miss_raw64 != nullptr) &&
                                        (stack_miss_bytes >= static_cast<size_t>(cached_miss) * sizeof(uint32_t));
            const size_t arena_need_1shot = flat_hi_b + (ids32_on_stack ? 0u : ids32_all_b);
            // The arena tail can hold flat columns even when the full table
            // plus 32-bit IDs would not fit. Count whole rows in each region
            // separately so a split row never consumes the next alignment unit.
            const size_t row_bytes = deg * sizeof(uint16_t);
            const size_t flat_capacity = (opt_stack_miss_raw64 ? stack_miss_bytes / row_bytes : 0u)
                                       + (avail_for_miss & ~size_t{63u}) / row_bytes;
            if (avail_for_miss >= arena_need_1shot) {
                uint8_t* raw_cols = alloc_top_bytes(flat_hi_b);
                uint8_t* raw_ids  = ids32_on_stack
                    ? reinterpret_cast<uint8_t*>(opt_stack_miss_raw64)
                    : alloc_top_bytes(ids32_all_b);
                if (raw_cols == nullptr || raw_ids == nullptr) return WirehairV3_BufferTooSmall;
                uint16_t* hi_cols = start_trivial_array<uint16_t>(raw_cols, static_cast<size_t>(cached_miss) * deg);
                uint32_t* m_ids32 = start_trivial_array<uint32_t>(raw_ids, cached_miss);

                bool sampled_u16 = false;
                // P2-OPT-02: Threshold `cached_miss >= 3072u` eliminates 2..4-task fork-join barrier + remote-L2M snoops at K<=4096 L50!
                if (dec->exec.parallel_for != nullptr && dec->exec.max_workers > 1u && cached_miss >= 3072u) {
                    uint32_t blk_ids = ((dec->K + 63u) / 64u + 63u) & ~63u;
                    if (blk_ids < 128u) blk_ids = 128u;
                    const uint32_t num_blks = (dec->K + blk_ids - 1u) / blk_ids;
                    if (num_blks <= 65u) {
                        uint32_t blk_off[66]{};
                        uint32_t running = 0u;
                        for (uint32_t b = 0u; b < num_blks; ++b) {
                            blk_off[b] = running;
                            const uint32_t id0 = b * blk_ids;
                            uint32_t id1       = id0 + blk_ids;
                            if (id1 > dec->K) id1 = dec->K;
                            const uint32_t w0 = id0 >> 6u;
                            const uint32_t w1 = id1 >> 6u;
                            for (uint32_t ww = w0; ww < w1; ++ww) {
                                running += 64u - popcnt64_swar(dec->sys_received_bits[ww]);
                            }
                            for (uint32_t id = w1 * 64u; id < id1; ++id) {
                                if (((dec->sys_received_bits[id >> 6u] >> (id & 63u)) & 1ULL) == 0ULL) ++running;
                            }
                        }
                        blk_off[num_blks] = running;
                        uint32_t nt = static_cast<uint32_t>(dec->exec.max_workers);
                        const uint32_t ccd_cap  = (dec->K <= 4096u) ? 8u : 16u;
                        const uint32_t work_cap = cached_miss / 512u;
                        if (nt > num_blks) nt = num_blks;
                        if (nt > ccd_cap)  nt = ccd_cap;
                        if (nt > work_cap) nt = work_cap;
                        if (nt >= 2u) {
                            uint32_t part_blk[65]{};
                            build_rank_balanced_partitions(blk_off, num_blks, nt, part_blk);
                            uint8_t task_ok[64]{};
                            ParallelMissU16Ctx pctx{
                                &pm, &dec->keys, &kt, dec->sys_received_bits, c2s16, blk_off, part_blk,
                                dec->K, blk_ids, num_blks, cached_miss, deg,
                                hi_cols, m_ids32, nt, task_ok
                            };
                            dec->exec.parallel_for(dec->exec.exec_ctx, nt, &parallel_miss_u16_worker, &pctx);
                            for (uint32_t t = 0u; t < nt; ++t) {
                                if (task_ok[t] == 0u) return WirehairV3_BadSeed;
                            }
                            sampled_u16 = true;
                        }
                    }
                }
                if (!sampled_u16) {
                    uint32_t w = 0u;
                    for (uint32_t base = 0; base < dec->K && w < cached_miss; base += 64u) {
                        uint64_t missing = ~dec->sys_received_bits[base / 64u];
                        if (dec->K - base < 64u) missing &= (uint64_t{1} << (dec->K - base)) - 1u;
                        while (missing && w < cached_miss) {
                            m_ids32[w++] = base + wh3_ctz64(missing);
                            missing &= missing - 1u;
                        }
                    }
                    constexpr uint32_t kTile = 256u;
                    for (uint32_t base = 0u; base < cached_miss; base += kTile) {
                        const uint32_t cnt = (cached_miss - base < kTile) ? (cached_miss - base) : kTile;
                        uint16_t* tile_dst = hi_cols + static_cast<size_t>(base) * deg;
                        if (!wh3_sample_pc_support_batch_u16(
                                pm, dec->keys, kt, nullptr, m_ids32 + base, 0u, cnt, tile_dst)) {
                            return WirehairV3_BadSeed;
                        }
                        if (c2s16 != nullptr) {
                            const size_t tot = static_cast<size_t>(cnt) * deg;
                            if (deg == 5u) {
                                for (size_t i = 0u; i < tot; ++i) tile_dst[i] = c2s16[tile_dst[i]];
                            } else {
                                for (size_t i = 0u; i < tot; ++i) {
                                    if (tile_dst[i] != 0xFFFFu) tile_dst[i] = c2s16[tile_dst[i]];
                                }
                            }
                        }
                    }
                }
                mv.mode         = MissCacheMode::kFlatCols;
                mv.lo_cnt       = 0u;
                mv.u16_hi       = hi_cols;
                mv.miss_ids_u32 = m_ids32;
            } else if (deg == 5u && pm.n <= 8192u && cached_miss > flat_capacity) {
                // P2A-P1-12: Enable PackedEmit5_13 (8.125 B/pkt) across ALL `deg == 5u && pm.n <= 8192u`!
                uint64_t* lo_stack = opt_stack_miss_raw64;
                uint64_t* hi1_bits = nullptr;
                uint32_t  lo_cap   = 0u;
                if (lo_stack != nullptr && stack_miss_bytes >= 8704u) {
                    if (stack_miss_bytes >= 18432u) {
                        lo_cap   = kStackMiss13LoCap32;
                        hi1_bits = lo_stack + kStackMiss13LoCap32;
                        std::memset(hi1_bits, 0, kStackMiss13HiWords * sizeof(uint64_t));
                    } else if (stack_miss_bytes >= 16384u) {
                        lo_cap   = kStackMiss13LoCap48;
                        hi1_bits = lo_stack + kStackMiss13LoCap48;
                        std::memset(hi1_bits, 0, kStackMiss13HiWords * sizeof(uint64_t));
                    } else {
                        // K <= 1056 stack (`8,704 B` = `1056 * 8 = 8,448 B` lo64 + `32 * 8 = 256 B` hi1_bits!)
                        lo_cap   = 1056u;
                        hi1_bits = lo_stack + 1056u;
                        std::memset(hi1_bits, 0, 32u * sizeof(uint64_t));
                    }
                } else {
                    const size_t hi1_words = (cached_miss + 63u) / 64u;
                    uint8_t* raw_hi1 = alloc_top_bytes(hi1_words * sizeof(uint64_t));
                    if (raw_hi1 == nullptr) return WirehairV3_BufferTooSmall;
                    hi1_bits = start_trivial_array<uint64_t>(raw_hi1, hi1_words);
                    std::memset(hi1_bits, 0, hi1_words * sizeof(uint64_t));
                }
                const uint32_t lo_cnt = (cached_miss < lo_cap) ? cached_miss : lo_cap;
                const uint32_t hi_cnt = cached_miss - lo_cnt;
                uint64_t* lo_hi = nullptr;
                if (hi_cnt > 0u) {
                    uint8_t* raw_hi = alloc_top_bytes(static_cast<size_t>(hi_cnt) * sizeof(uint64_t));
                    if (raw_hi == nullptr) return WirehairV3_BufferTooSmall;
                    lo_hi = start_trivial_array<uint64_t>(raw_hi, hi_cnt);
                }

                uint16_t supp_chunk[128u * 5u];
                uint32_t m_written = 0u, c_len = 0u;
                auto flush_p13 = [&](uint32_t n_ids) noexcept -> bool {
                    if (!wh3_sample_pc_support_batch_u16(
                            pm, dec->keys, kt, nullptr, id_chunk, 0u, n_ids, supp_chunk)) {
                        return false;
                    }
                    for (uint32_t j = 0u; j < n_ids; ++j) {
                        const uint32_t idx = m_written + j;
                        const uint16_t* s5 = supp_chunk + j * 5u;
                        uint64_t* dst_lo   = (idx < lo_cnt) ? &lo_stack[idx] : &lo_hi[idx - lo_cnt];
                        if (c2s16 != nullptr) {
                            pack_emit5_13(c2s16[s5[0]], c2s16[s5[1]], c2s16[s5[2]], c2s16[s5[3]], c2s16[s5[4]],
                                          dst_lo, hi1_bits, idx);
                        } else {
                            pack_emit5_13(s5[0], s5[1], s5[2], s5[3], s5[4], dst_lo, hi1_bits, idx);
                        }
                    }
                    m_written += n_ids;
                    return true;
                };
                const uint32_t full_hw = dec->K >> 5u;
                for (uint32_t hw = 0u; hw < full_hw && m_written + c_len < cached_miss; ++hw) {
                    const uint64_t w64 = dec->sys_received_bits[hw >> 1u];
                    const uint32_t m32 = ~static_cast<uint32_t>(w64 >> ((hw & 1u) * 32u));
                    if (m32 == 0u) continue;
                    const uint32_t base_id = hw * 32u;
                    for (uint32_t bits = m32; bits; bits &= bits - 1u)
                        id_chunk[c_len++] = base_id + wh3_ctz64(bits);
                    if (c_len >= 128u) {
                        const uint32_t rem_allow = (m_written < cached_miss) ? (cached_miss - m_written) : 0u;
                        const uint32_t take128   = (rem_allow < 128u) ? rem_allow : 128u;
                        if (take128 > 0u && !flush_p13(take128)) return WirehairV3_BadSeed;
                        if (take128 < 128u) { c_len = 0u; break; }
                        const uint32_t rem = c_len - 128u;
                        for (uint32_t i = 0u; i < rem; ++i) id_chunk[i] = id_chunk[128u + i];
                        c_len = rem;
                    }
                }
                for (uint32_t id = full_hw * 32u; id < dec->K && m_written + c_len < cached_miss; ++id) {
                    if (((dec->sys_received_bits[id >> 6u] >> (id & 63u)) & 1ULL) == 0ULL) {
                        id_chunk[c_len++] = id;
                        if (c_len == 128u) {
                            if (!flush_p13(128u)) return WirehairV3_BadSeed;
                            c_len = 0u;
                        }
                    }
                }
                if (c_len > 0u) {
                    const uint32_t take = (m_written + c_len > cached_miss) ? (cached_miss - m_written) : c_len;
                    if (!flush_p13(take)) return WirehairV3_BadSeed;
                }
                mv.mode          = MissCacheMode::kPacked13;
                mv.lo_cnt        = lo_cnt;
                mv.pack_lo64_lo  = lo_stack;
                mv.pack_lo64_hi  = lo_hi;
                mv.pack_hi1_bits = hi1_bits;
            } else if (use_pack14) {
                // PackedEmit5_14 (9 B/pkt): 1T kHiMissAndAb stack slab holds 2,304 (h<=32) / 2,048 (h=48) lo64 words (kStackMiss14LoCap=2,048 budget floor)!
                uint64_t* lo_stack = opt_stack_miss_raw64;
                const uint32_t lo_cap = (lo_stack != nullptr) ? static_cast<uint32_t>(stack_miss_bytes / sizeof(uint64_t)) : 0u;
                const uint32_t lo_cnt = (cached_miss < lo_cap) ? cached_miss : lo_cap;
                const uint32_t hi_cnt = cached_miss - lo_cnt;
                uint64_t* lo_hi = nullptr;
                if (hi_cnt > 0u) {
                    uint8_t* raw_hi = alloc_top_bytes(static_cast<size_t>(hi_cnt) * sizeof(uint64_t));
                    if (raw_hi == nullptr) return WirehairV3_BufferTooSmall;
                    lo_hi = start_trivial_array<uint64_t>(raw_hi, hi_cnt);
                }
                uint8_t* raw_hi6 = alloc_top_bytes(cached_miss);
                if (raw_hi6 == nullptr) return WirehairV3_BufferTooSmall;
                uint8_t* hi6 = start_trivial_array<uint8_t>(raw_hi6, cached_miss);

                uint16_t supp_chunk[128u * 5u];
                uint32_t m_written = 0u, c_len = 0u;
                auto flush_p14 = [&](uint32_t n_ids) noexcept -> bool {
                    if (!wh3_sample_pc_support_batch_u16(
                            pm, dec->keys, kt, nullptr, id_chunk, 0u, n_ids, supp_chunk)) {
                        return false;
                    }
                    for (uint32_t j = 0u; j < n_ids; ++j) {
                        const uint32_t idx = m_written + j;
                        const uint16_t* s5 = supp_chunk + j * 5u;
                        uint64_t* dst_lo   = (idx < lo_cnt) ? &lo_stack[idx] : &lo_hi[idx - lo_cnt];
                        if (c2s16 != nullptr) {
                            pack_emit5_14(c2s16[s5[0]], c2s16[s5[1]], c2s16[s5[2]], c2s16[s5[3]], c2s16[s5[4]],
                                          dst_lo, &hi6[idx]);
                        } else {
                            pack_emit5_14(s5[0], s5[1], s5[2], s5[3], s5[4], dst_lo, &hi6[idx]);
                        }
                    }
                    m_written += n_ids;
                    return true;
                };
                const uint32_t full_hw = dec->K >> 5u;
                for (uint32_t hw = 0u; hw < full_hw && m_written + c_len < cached_miss; ++hw) {
                    const uint64_t w64 = dec->sys_received_bits[hw >> 1u];
                    const uint32_t m32 = ~static_cast<uint32_t>(w64 >> ((hw & 1u) * 32u));
                    if (m32 == 0u) continue;
                    const uint32_t base_id = hw * 32u;
                    for (uint32_t bits = m32; bits; bits &= bits - 1u)
                        id_chunk[c_len++] = base_id + wh3_ctz64(bits);
                    if (c_len >= 128u) {
                        const uint32_t rem_allow = (m_written < cached_miss) ? (cached_miss - m_written) : 0u;
                        const uint32_t take128   = (rem_allow < 128u) ? rem_allow : 128u;
                        if (take128 > 0u && !flush_p14(take128)) return WirehairV3_BadSeed;
                        if (take128 < 128u) { c_len = 0u; break; }
                        const uint32_t rem = c_len - 128u;
                        for (uint32_t i = 0u; i < rem; ++i) id_chunk[i] = id_chunk[128u + i];
                        c_len = rem;
                    }
                }
                for (uint32_t id = full_hw * 32u; id < dec->K && m_written + c_len < cached_miss; ++id) {
                    if (((dec->sys_received_bits[id >> 6u] >> (id & 63u)) & 1ULL) == 0ULL) {
                        id_chunk[c_len++] = id;
                        if (c_len == 128u) {
                            if (!flush_p14(128u)) return WirehairV3_BadSeed;
                            c_len = 0u;
                        }
                    }
                }
                if (c_len > 0u) {
                    const uint32_t take = (m_written + c_len > cached_miss) ? (cached_miss - m_written) : c_len;
                    if (!flush_p14(take)) return WirehairV3_BadSeed;
                }
                mv.mode         = MissCacheMode::kPacked14;
                mv.lo_cnt       = lo_cnt;
                mv.pack_lo64_lo = lo_stack;
                mv.pack_lo64_hi = lo_hi;
                mv.pack_hi6     = hi6;
            } else {
                // Split flat supports across the 1T tail and the remaining arena.
                uint16_t* u16_lo = opt_stack_miss_raw64
                    ? start_trivial_array<uint16_t>(opt_stack_miss_raw64, stack_miss_bytes / sizeof(uint16_t))
                    : nullptr;
                const uint32_t lo_cap = (u16_lo != nullptr)
                    ? static_cast<uint32_t>((stack_miss_bytes / sizeof(uint16_t)) / deg)
                    : 0u;
                const uint32_t lo_cnt = (cached_miss < lo_cap) ? cached_miss : lo_cap;
                const uint32_t hi_cnt = cached_miss - lo_cnt;
                uint16_t* u16_hi = nullptr;
                if (hi_cnt > 0u) {
                    uint8_t* raw_hi = alloc_top_bytes(static_cast<size_t>(hi_cnt) * deg * sizeof(uint16_t));
                    if (raw_hi == nullptr) return WirehairV3_BufferTooSmall;
                    u16_hi = start_trivial_array<uint16_t>(raw_hi, static_cast<size_t>(hi_cnt) * deg);
                }
                uint16_t* ids_u16 = nullptr;
                if (dec->K <= 65535u) { // C-BUG-05: Enable `ids_u16` across all `dec->K <= 65,535`!
                    uint8_t* raw_ids = alloc_top_bytes(static_cast<size_t>(cached_miss) * sizeof(uint16_t));
                    if (raw_ids != nullptr) {
                        ids_u16 = start_trivial_array<uint16_t>(raw_ids, cached_miss);
                    }
                }

                uint32_t m_written = 0u, c_len = 0u;
                auto flush_u16_ids = [&](uint32_t n_ids) noexcept -> bool {
                    if (ids_u16 != nullptr) {
                        for (uint32_t i = 0u; i < n_ids; ++i) ids_u16[m_written + i] = static_cast<uint16_t>(id_chunk[i]);
                    }
                    uint32_t pos = 0u;
                    while (pos < n_ids) {
                        const uint32_t cur = m_written + pos;
                        if (cur < lo_cnt) {
                            const uint32_t take = (n_ids - pos < lo_cnt - cur) ? (n_ids - pos) : (lo_cnt - cur);
                            if (!wh3_sample_pc_support_batch_u16(
                                    pm, dec->keys, kt, nullptr, id_chunk + pos, 0u, take,
                                    u16_lo + static_cast<size_t>(cur) * deg)) {
                                return false;
                            }
                            pos += take;
                        } else {
                            const uint32_t take = n_ids - pos;
                            if (!wh3_sample_pc_support_batch_u16(
                                    pm, dec->keys, kt, nullptr, id_chunk + pos, 0u, take,
                                    u16_hi + static_cast<size_t>(cur - lo_cnt) * deg)) {
                                return false;
                            }
                            pos += take;
                        }
                    }
                    m_written += n_ids;
                    return true;
                };
                const uint32_t full_hw = dec->K >> 5u;
                for (uint32_t hw = 0u; hw < full_hw && m_written + c_len < cached_miss; ++hw) {
                    const uint64_t w64 = dec->sys_received_bits[hw >> 1u];
                    const uint32_t m32 = ~static_cast<uint32_t>(w64 >> ((hw & 1u) * 32u));
                    if (m32 == 0u) continue;
                    const uint32_t base_id = hw * 32u;
                    for (uint32_t bits = m32; bits; bits &= bits - 1u)
                        id_chunk[c_len++] = base_id + wh3_ctz64(bits);
                    if (c_len >= 128u) {
                        const uint32_t rem_allow = (m_written < cached_miss) ? (cached_miss - m_written) : 0u;
                        const uint32_t take128   = (rem_allow < 128u) ? rem_allow : 128u;
                        if (take128 > 0u && !flush_u16_ids(take128)) return WirehairV3_BadSeed;
                        if (take128 < 128u) { c_len = 0u; break; }
                        const uint32_t rem = c_len - 128u;
                        for (uint32_t i = 0u; i < rem; ++i) id_chunk[i] = id_chunk[128u + i];
                        c_len = rem;
                    }
                }
                for (uint32_t id = full_hw * 32u; id < dec->K && m_written + c_len < cached_miss; ++id) {
                    if (((dec->sys_received_bits[id >> 6u] >> (id & 63u)) & 1ULL) == 0ULL) {
                        id_chunk[c_len++] = id;
                        if (c_len == 128u) {
                            if (!flush_u16_ids(128u)) return WirehairV3_BadSeed;
                            c_len = 0u;
                        }
                    }
                }
                if (c_len > 0u) {
                    const uint32_t take = (m_written + c_len > cached_miss) ? (cached_miss - m_written) : c_len;
                    if (!flush_u16_ids(take)) return WirehairV3_BadSeed;
                }
                if (c2s16 != nullptr) {
                    auto remap_span = [&](uint16_t* p, uint32_t cnt) noexcept {
                        const size_t tot = static_cast<size_t>(cnt) * deg;
                        if (deg == 5u) {
                            for (size_t i = 0u; i < tot; ++i) p[i] = c2s16[p[i]];
                        } else {
                            for (size_t i = 0u; i < tot; ++i) {
                                if (p[i] != 0xFFFFu) p[i] = c2s16[p[i]];
                            }
                        }
                    };
                    if (lo_cnt > 0u) remap_span(u16_lo, lo_cnt);
                    if (hi_cnt > 0u) remap_span(u16_hi, hi_cnt);
                }
                mv.mode         = MissCacheMode::kFlatCols;
                mv.lo_cnt       = lo_cnt;
                mv.u16_lo       = u16_lo;
                mv.u16_hi       = u16_hi;
                mv.miss_ids_u16 = ids_u16;
            }
        } else {
            // OPT-08a + P2-OPT-01 Adaptive 3-Tier Pc32 Missing-Support Cache within <= 12*K budget:
            //   Tier A (L <= 50.0%): flat u32[5*m] (20m B) + miss_ids_u32[m] (4m B) -> 256-tiled emit_sparse_64_u32!
            //   Tier B (L <= 75.0%): PackedEmit5[m] (12m B) + miss_ids_u32[m] (4m B) -> 0 bitset scan!
            //   Tier C (L >  75.0%): PackedEmit5[m] (12m B) -> 100% L99 caching!
            const size_t flat32_b = wh3_align_up_64(static_cast<size_t>(cached_miss) * 5u * sizeof(uint32_t));
            const size_t pk_b     = wh3_align_up_64(static_cast<size_t>(cached_miss) * sizeof(PackedEmit5));
            const size_t ids32_b  = wh3_align_up_64(static_cast<size_t>(cached_miss) * sizeof(uint32_t));
            const size_t ids16_b  = wh3_align_up_64(static_cast<size_t>(cached_miss) * sizeof(uint16_t));

            uint32_t*    out_u32_flat = nullptr;
            PackedEmit5* out_packed   = nullptr;
            uint32_t*    out_ids32    = nullptr;
            uint16_t*    out_ids16    = nullptr;

            if (avail_for_miss >= flat32_b + ids32_b) {
                uint8_t* raw_c = alloc_top_bytes(flat32_b);
                uint8_t* raw_i = alloc_top_bytes(ids32_b);
                if (raw_c == nullptr || raw_i == nullptr) return WirehairV3_BufferTooSmall;
                out_u32_flat    = start_trivial_array<uint32_t>(raw_c, static_cast<size_t>(cached_miss) * 5u);
                out_ids32       = start_trivial_array<uint32_t>(raw_i, cached_miss);
                mv.mode         = MissCacheMode::kFlatCols;
                mv.u32_flat     = out_u32_flat;
                mv.miss_ids_u32 = out_ids32;
            } else if (avail_for_miss >= pk_b + ids32_b) {
                uint8_t* raw_c = alloc_top_bytes(pk_b);
                uint8_t* raw_i = alloc_top_bytes(ids32_b);
                if (raw_c == nullptr || raw_i == nullptr) return WirehairV3_BufferTooSmall;
                out_packed      = start_trivial_array<PackedEmit5>(raw_c, cached_miss);
                out_ids32       = start_trivial_array<uint32_t>(raw_i, cached_miss);
                mv.mode         = MissCacheMode::kPacked19U32;
                mv.pack_u32     = out_packed;
                mv.miss_ids_u32 = out_ids32;
            } else if (dec->K <= 65535u && avail_for_miss >= pk_b + ids16_b) {
                uint8_t* raw_c = alloc_top_bytes(pk_b);
                uint8_t* raw_i = alloc_top_bytes(ids16_b);
                if (raw_c == nullptr || raw_i == nullptr) return WirehairV3_BufferTooSmall;
                out_packed      = start_trivial_array<PackedEmit5>(raw_c, cached_miss);
                out_ids16       = start_trivial_array<uint16_t>(raw_i, cached_miss);
                mv.mode         = MissCacheMode::kPacked19U32;
                mv.pack_u32     = out_packed;
                mv.miss_ids_u16 = out_ids16;
            } else {
                uint8_t* raw_c = alloc_top_bytes(pk_b);
                if (raw_c == nullptr) return WirehairV3_BufferTooSmall;
                out_packed  = start_trivial_array<PackedEmit5>(raw_c, cached_miss);
                mv.mode     = MissCacheMode::kPacked19U32;
                mv.pack_u32 = out_packed;
            }

            const uint32_t* c2s32 = reinterpret_cast<const uint32_t*>(c2s_low);
            bool sampled = false;
            if (dec->exec.parallel_for != nullptr && dec->exec.max_workers > 1u && cached_miss >= 1024u) {
                const uint32_t num_blks = (dec->K + 4095u) / 4096u; // <= 65
                if (num_blks <= 65u) {
                    uint32_t blk_off[66]{};
                    uint32_t running = 0u;
                    for (uint32_t b = 0u; b < num_blks; ++b) {
                        blk_off[b] = running;
                        const uint32_t id0 = b * 4096u;
                        uint32_t id1       = id0 + 4096u;
                        if (id1 > dec->K) id1 = dec->K;
                        const uint32_t w0 = id0 >> 6u;
                        const uint32_t w1 = id1 >> 6u;
                        for (uint32_t w = w0; w < w1; ++w) {
                            running += 64u - popcnt64_swar(dec->sys_received_bits[w]);
                        }
                        for (uint32_t id = w1 * 64u; id < id1; ++id) {
                            if (((dec->sys_received_bits[id >> 6u] >> (id & 63u)) & 1ULL) == 0ULL) ++running;
                        }
                    }
                    blk_off[num_blks] = running;
                    uint32_t nt = static_cast<uint32_t>(dec->exec.max_workers);
                    const uint32_t work_cap = cached_miss / 512u;
                    if (nt > num_blks) nt = num_blks;
                    if (nt > 16u) nt = 16u;
                    if (nt > work_cap) nt = work_cap;
                    if (nt >= 2u) {
                        uint32_t part_blk[65]{};
                        build_rank_balanced_partitions(blk_off, num_blks, nt, part_blk);
                        uint8_t task_ok[64]{};
                        ParallelMissU32Ctx pctx{
                            &pm, &dec->keys, &kt, dec->sys_received_bits, c2s32, blk_off, part_blk,
                            dec->K, num_blks, cached_miss,
                            out_u32_flat, out_packed, out_ids32, out_ids16, nt, task_ok
                        };
                        dec->exec.parallel_for(dec->exec.exec_ctx, nt, &parallel_miss_u32_worker, &pctx);
                        for (uint32_t t = 0u; t < nt; ++t) {
                            if (task_ok[t] == 0u) return WirehairV3_BadSeed;
                        }
                        sampled = true;
                    }
                }
            }

            if (!sampled) {
                uint32_t supp_chunk[128u * 5u];
                uint32_t m_written = 0u, c_len = 0u;
                auto flush_u32_1t = [&](uint32_t n_ids) noexcept -> bool {
                    if (!wh3_sample_pc_support_batch_u32(
                            pm, dec->keys, kt, nullptr, id_chunk, 0u, n_ids, supp_chunk)) {
                        return false;
                    }
                    if (out_ids32 != nullptr) {
                        std::memcpy(out_ids32 + m_written, id_chunk, static_cast<size_t>(n_ids) * sizeof(uint32_t));
                    } else if (out_ids16 != nullptr) {
                        for (uint32_t i = 0u; i < n_ids; ++i) {
                            out_ids16[m_written + i] = static_cast<uint16_t>(id_chunk[i]);
                        }
                    }
                    for (uint32_t j = 0u; j < n_ids; ++j) {
                        const uint32_t pos = m_written + j;
                        const uint32_t* s5 = supp_chunk + j * 5u;
                        const uint32_t v0 = (c2s32 != nullptr) ? c2s32[s5[0]] : s5[0];
                        const uint32_t v1 = (c2s32 != nullptr) ? c2s32[s5[1]] : s5[1];
                        const uint32_t v2 = (c2s32 != nullptr) ? c2s32[s5[2]] : s5[2];
                        const uint32_t v3 = (c2s32 != nullptr) ? c2s32[s5[3]] : s5[3];
                        const uint32_t v4 = (c2s32 != nullptr) ? c2s32[s5[4]] : s5[4];
                        if (out_u32_flat != nullptr) {
                            uint32_t* dst5 = out_u32_flat + static_cast<size_t>(pos) * 5u;
                            dst5[0] = v0; dst5[1] = v1; dst5[2] = v2; dst5[3] = v3; dst5[4] = v4;
                        } else {
                            pack_emit5(v0, v1, v2, v3, v4, &out_packed[pos]);
                        }
                    }
                    m_written += n_ids;
                    return true;
                };
                const uint32_t full_hw = dec->K >> 5u;
                for (uint32_t hw = 0u; hw < full_hw && m_written + c_len < cached_miss; ++hw) {
                    const uint64_t w64 = dec->sys_received_bits[hw >> 1u];
                    const uint32_t m32 = ~static_cast<uint32_t>(w64 >> ((hw & 1u) * 32u));
                    if (m32 == 0u) continue;
                    const uint32_t base_id = hw * 32u;
                    for (uint32_t bits = m32; bits; bits &= bits - 1u)
                        id_chunk[c_len++] = base_id + wh3_ctz64(bits);
                    if (c_len >= 128u) {
                        const uint32_t rem_allow = (m_written < cached_miss) ? (cached_miss - m_written) : 0u;
                        const uint32_t take128   = (rem_allow < 128u) ? rem_allow : 128u;
                        if (take128 > 0u && !flush_u32_1t(take128)) return WirehairV3_BadSeed;
                        if (take128 < 128u) { c_len = 0u; break; }
                        const uint32_t rem = c_len - 128u;
                        for (uint32_t i = 0u; i < rem; ++i) id_chunk[i] = id_chunk[128u + i];
                        c_len = rem;
                    }
                }
                for (uint32_t id = full_hw * 32u; id < dec->K && m_written + c_len < cached_miss; ++id) {
                    if (((dec->sys_received_bits[id >> 6u] >> (id & 63u)) & 1ULL) != 0ULL) continue;
                    id_chunk[c_len++] = id;
                    if (c_len == 128u) {
                        if (!flush_u32_1t(128u)) return WirehairV3_BadSeed;
                        c_len = 0u;
                    }
                }
                if (c_len > 0u) {
                    const uint32_t take = (m_written + c_len > cached_miss) ? (cached_miss - m_written) : c_len;
                    if (!flush_u32_1t(take)) return WirehairV3_BadSeed;
                }
            }
        }
    }

    // P2A-P1-14: Clear `sys->C` only when `reindexed_d_stripe != 0u` (non-reindexed fallback reads `plan->C`!)
    if (sys->reindexed_d_stripe != 0u) {
        sys->C = nullptr;
    }
    arena->rewind(after_input_ptrs_mark);

    uint8_t* worker_full_base = arena->alloc<uint8_t>(workers_total_b);
    if (worker_full_base == nullptr) return WirehairV3_BufferTooSmall;

    // OPT-05 + C-M2: Opportunistically build compact `{composed_ZW or R, Y, pencil}_lut32` for non-GFNI SIMD ISAs
    // from any leftover `arena->remaining()` slack (+0 B decoder arena requirement!).
    if (num_strips_64 >= 2u && isa_wants_panel_lut32(kt.isa_id) && sys->R_lut32 == nullptr) {
        const bool use_comp_lut = (sys->composed_Z_panels != nullptr);
        const size_t k_blk_lut  = (static_cast<size_t>(sys->pkt_count) + 7u) / 8u;
        const size_t cz_cells   = use_comp_lut ? (static_cast<size_t>(h2_blk) * k_blk_lut) : 0u;
        const size_t cw_cells   = use_comp_lut ? (static_cast<size_t>(sys->r_blk) * k_blk_lut) : 0u;
        const size_t r_cells    = use_comp_lut ? (cz_cells + cw_cells) : (static_cast<size_t>(h2_blk) * sys->m3_blk);
        const size_t y_cells    = static_cast<size_t>(sys->r_blk) * sys->f_blk;
        const bool sq_bij       = (sys->pencil != nullptr) &&
                                  (static_cast<uint32_t>(sys->pencil->core_dim) + sys->pencil->num_rec == pm.h) &&
                                  (sys->pencil->f_cols == pm.h);
        const size_t p_cells    = (sys->pencil_panels != nullptr && sys->pencil_panels->valid != 0u)
            ? (sq_bij ? (2u * size_t{36u}) : (4u * size_t{36u}))
            : 0u;
        const size_t tot_lut    = wh3_align_up_64(r_cells * 32u) +
                                  ((y_cells > 0u) ? wh3_align_up_64(y_cells * 32u) : 0u) +
                                  ((p_cells > 0u) ? wh3_align_up_64(p_cells * 32u) : 0u);
        if (tot_lut <= 65536u && arena->remaining() >= tot_lut) {
            uint8_t* r_lut = arena->alloc<uint8_t>(r_cells * 32u);
            uint8_t* y_lut = (y_cells > 0u) ? arena->alloc<uint8_t>(y_cells * 32u) : nullptr;
            uint8_t* p_lut = (p_cells > 0u) ? arena->alloc<uint8_t>(p_cells * 32u) : nullptr;
            if (r_lut != nullptr && (y_cells == 0u || y_lut != nullptr) && (p_cells == 0u || p_lut != nullptr)) {
                if (use_comp_lut) {
                    pack_gfni_panel_to_lut32(sys->composed_Z_panels, cz_cells, r_lut);
                    if (cw_cells > 0u) {
                        pack_gfni_panel_to_lut32(sys->composed_W_panels, cw_cells, r_lut + cz_cells * 32u);
                    }
                } else {
                    pack_gfni_panel_to_lut32(sys->R_panels, r_cells, r_lut);
                }
                sys->R_lut32 = r_lut;
                if (y_lut != nullptr) {
                    pack_gfni_panel_to_lut32(sys->Y_panels, y_cells, y_lut);
                    sys->Y_lut32 = y_lut;
                }
                if (p_lut != nullptr) {
                    const size_t l_act = static_cast<size_t>(sys->pencil_panels->m_blk) * sys->pencil_panels->h_blk;
                    const size_t w_act = static_cast<size_t>(sys->pencil_panels->f_blk) * sys->pencil_panels->m_blk;
                    pack_gfni_panel_to_lut32(sys->pencil_panels->L_core_gfni, l_act, p_lut +    0u);
                    pack_gfni_panel_to_lut32(sys->pencil_panels->W_core_gfni, w_act, p_lut + 1152u);
                    if (!sq_bij) {
                        const size_t ab_act = static_cast<size_t>(sys->pencil_panels->h_blk) * sys->pencil_panels->f_blk;
                        pack_gfni_panel_to_lut32(sys->pencil_panels->orig_A_gfni, ab_act, p_lut + 2304u);
                        pack_gfni_panel_to_lut32(sys->pencil_panels->orig_B_gfni, ab_act, p_lut + 3456u);
                    }
                    sys->pencil_lut32 = p_lut;
                }
            }
        }
    }

    auto sp = make_strip_plan<ColIdx>(pm, *sys);
    if (dec->K >= 4096u && sp.composed_Z_panels == nullptr && workers_total_b <= (16ULL << 20) && !(p4_max_workers > 1u && dec->block_bytes >= 32768u) && static_cast<uint64_t>(dec->K) * static_cast<uint64_t>(dec->block_bytes) >= (12ULL << 20)) {
        sp.pad_reidx |= WH3_STRIP_FLAG_WANT_UNPEEL;
    }
    if (compact) sp.slot_inputs = &inputs;

    Wh3OutputProjPlan out_proj_plan{};
    if (build_post_compaction_output_proj<ColIdx>(
            pm, kt, *sys, dec->sys_received_bits, dec->K, cached_miss,
            num_strips_64, dec->block_bytes, h2_blk, workers_total_b,
            worker_full_base, &mv, arena, &out_proj_plan)) {
        sp.out_proj = &out_proj_plan;
    }

    const uint8_t** staged_dec_ptrs = nullptr;
    if (!compact && !isa_direct_indices(kt.isa_id) && dec_strip_grp == 4u && (sys->has_piv4_tape() || sys->piv5_cols != nullptr) &&
        sys->composed_Z_panels == nullptr && sys->pkt_row_perm == nullptr &&
        pkt_count > 0u && pkt_count <= pm.n + 8u) {
        staged_dec_ptrs = start_trivial_array<const uint8_t*>(worker_full_base + workers_only_b, pkt_count);
        for (uint32_t i = 0u; i < pkt_count; ++i) {
            staged_dec_ptrs[i] = worker_full_base + static_cast<size_t>(i) * 64u;
        }
    }

    if (l3_slab.slab_strips >= 2u && wh3_isa_supports_l3_slab(kt.isa_id) &&
        !compact && sp.checks_only == 0u && sp.out_proj == nullptr && sp.composed_Z_panels == nullptr &&
        sp.reindexed_d_stripe != 0u && (sp.has_piv4_tape() || sp.piv5_cols != nullptr)) {
        const uint32_t G          = l3_slab.slab_strips;
        const uint32_t sw_max     = l3_slab.solve_workers;
        const uint32_t y_strips   = l3_slab.y_strips;
        const uint32_t eff_mw     = (p4_max_workers < 64u) ? p4_max_workers : 64u;
        const size_t   g_slabs_b  = static_cast<size_t>(G) * d_str_b;
        const size_t   y_slabs_b  = static_cast<size_t>(y_strips) * d_str_b;
        const size_t   per_sw_b   = shared_b + ab_buf_b;
        const size_t   stage23_b  = (G == 4u && d_str_b >= (2u << 20)) ? (static_cast<size_t>(eff_mw) * 34816u) : 0u;
        const size_t   sw_reg_b   = (static_cast<size_t>(sw_max) * per_sw_b > stage23_b)
            ? (static_cast<size_t>(sw_max) * per_sw_b)
            : stage23_b;
        const size_t   slot_map_b  = wh3_align_up_64(static_cast<size_t>(pm.k) * sizeof(uint32_t));
        const size_t   zero_step_b = wh3_align_up_64(static_cast<size_t>(pm.n + 64u) * sizeof(uint32_t));
        const size_t   extra_cap   = static_cast<size_t>(pm.n - pm.k) + 4096u;

        uint8_t*  slab_base  = worker_full_base;
        uint8_t*  y_base     = (y_strips > 0u) ? (slab_base + g_slabs_b) : nullptr;
        uint8_t*  sw_base    = slab_base + g_slabs_b + y_slabs_b;
        uint32_t* slot_map   = start_trivial_array<uint32_t>(sw_base + sw_reg_b, pm.k);
        uint32_t* zero_steps = start_trivial_array<uint32_t>(sw_base + sw_reg_b + slot_map_b, pm.n + 64u);
        auto*     extra_pivs = start_trivial_array<L3DecoderExtraPiv>(sw_base + sw_reg_b + slot_map_b + zero_step_b, extra_cap);

        std::memset(slot_map, 0xFF, static_cast<size_t>(dec->K) * sizeof(uint32_t));
        const uintptr_t out_addr  = reinterpret_cast<uintptr_t>(dec->output_blocks);
        const size_t    blk_b     = dec->block_bytes;
        const size_t    out_span  = static_cast<size_t>(dec->K) * blk_b;
        uint32_t        n_zero    = 0u;
        size_t          n_extra   = 0u;
        bool            map_ok    = true;

        for (uint32_t step = 0u; step < sp.p0; ++step) {
            const uint32_t row = static_cast<uint32_t>(sp.O[step]);
            if (row >= sp.pkt_count || input_ptrs[row] == nullptr) {
                zero_steps[n_zero++] = step;
                continue;
            }
            const uint8_t* ptr  = input_ptrs[row];
            const uintptr_t dif = reinterpret_cast<uintptr_t>(ptr) - out_addr;
            if (dif < out_span && (dif % blk_b) == 0u) {
                const uint32_t slot = static_cast<uint32_t>(dif / blk_b);
                if (slot < dec->K && slot_map[slot] == UINT32_MAX) {
                    slot_map[slot] = step;
                    continue;
                }
            }
            if (n_extra >= extra_cap) {
                map_ok = false;
                break;
            }
            extra_pivs[n_extra++] = L3DecoderExtraPiv{ptr, step, 0u};
        }

        if (map_ok) {
            const uint32_t full_strips = u64_bytes / 64u;
            const uint32_t max_g_tasks = dec->K / 256u;
            const uint32_t gather_nt   = (eff_mw > 1u && max_g_tasks > 1u)
                ? ((eff_mw < max_g_tasks) ? eff_mw : max_g_tasks)
                : 1u;
            const bool     can_mt_scat = (eff_mw > 1u) &&
                                         ((blk_b & 63u) == 0u) &&
                                         (cached_miss >= eff_mw * 64u) &&
                                         (mv.miss_ids_u32 != nullptr || mv.miss_ids_u16 != nullptr);
            const uint32_t scatter_nt  = can_mt_scat ? eff_mw : 1u;
            const uint64_t total_out_b = static_cast<uint64_t>(dec->K) * blk_b;
            const uint64_t miss_out_b  = static_cast<uint64_t>(cached_miss) * blk_b;
            const bool     want_nt_l3  = ((blk_b & 63u) == 0u) &&
                                         (total_out_b > (32ULL << 20)) &&
                                         (miss_out_b >= (16ULL << 20)) &&
                                         !(eff_mw > 1u && blk_b >= 32768u && dec->K <= 4096u);

            struct GatherCtx {
                const uint8_t*           output_blocks;
                size_t                   block_bytes;
                const uint32_t*          slot_map;
                uint32_t                 k;
                const L3DecoderExtraPiv* extra_pivs;
                size_t                   n_extra;
                uint8_t*                 slab_base;
                uint8_t*                 stage_base;
                size_t                   d_str_b;
                size_t                   src_off0;
                uint32_t                 gc;
                uint32_t                 nt;
                bool                     two_pass_stlb;
            };
            auto gather_worker = +[](void* raw, uint32_t tidx) noexcept {
                auto* gctx = static_cast<GatherCtx*>(raw);
                const uint32_t sbeg = static_cast<uint32_t>((static_cast<uint64_t>(gctx->k) * tidx) / gctx->nt);
                const uint32_t send = static_cast<uint32_t>((static_cast<uint64_t>(gctx->k) * (tidx + 1u)) / gctx->nt);
                const size_t   ebeg = (gctx->n_extra * tidx) / gctx->nt;
                const size_t   eend = (gctx->n_extra * (tidx + 1u)) / gctx->nt;
                const uint8_t* out_b = gctx->output_blocks;
                const size_t   bb    = gctx->block_bytes;
                const size_t   off0  = gctx->src_off0;
                const size_t   ds_b  = gctx->d_str_b;
                const uint32_t gc    = gctx->gc;
                uint8_t*       slabs = gctx->slab_base;

                if (gctx->two_pass_stlb && gc == 4u) {
                    uint8_t*  st_mem = gctx->stage_base + static_cast<size_t>(tidx) * 34816u;
                    uint8_t*  st23   = st_mem;
                    uint32_t* st_stp = start_trivial_array<uint32_t>(st_mem + 32768u, 256u);
                    uint8_t* d0 = slabs;
                    uint8_t* d1 = slabs + ds_b;
                    uint8_t* d2 = slabs + 2u * ds_b;
                    uint8_t* d3 = slabs + 3u * ds_b;
                    for (uint32_t c0 = sbeg; c0 < send; c0 += 256u) {
                        const uint32_t lim = (send - c0 < 256u) ? send : (c0 + 256u);
                        uint32_t n_st = 0u;
                        for (uint32_t slot = c0; slot < lim; ++slot) {
#if defined(__GNUC__) || defined(__clang__)
                            if (slot + 12u < lim) {
                                const uint8_t* pfp = out_b + static_cast<size_t>(slot + 12u) * bb + off0;
                                __builtin_prefetch(pfp, 0, 0);
                                __builtin_prefetch(pfp + 128u, 0, 0);
                            }
#endif
                            const uint32_t step = gctx->slot_map[slot];
                            if (step == UINT32_MAX) continue;
                            const uint8_t* src = out_b + static_cast<size_t>(slot) * bb + off0;
                            const size_t   doff = static_cast<size_t>(step) * 64u;
                            std::memcpy(d0 + doff, src,       64u);
                            std::memcpy(d1 + doff, src + 64u, 64u);
                            std::memcpy(st23 + static_cast<size_t>(n_st) * 128u, src + 128u, 128u);
                            st_stp[n_st++] = step;
                        }
                        for (uint32_t i = 0u; i < n_st; ++i) {
                            const size_t   doff = static_cast<size_t>(st_stp[i]) * 64u;
                            const uint8_t* s23  = st23 + static_cast<size_t>(i) * 128u;
                            std::memcpy(d2 + doff, s23,       64u);
                            std::memcpy(d3 + doff, s23 + 64u, 64u);
                        }
                    }
                    for (size_t e0 = ebeg; e0 < eend; e0 += 256u) {
                        const size_t elim = (eend - e0 < 256u) ? eend : (e0 + 256u);
                        uint32_t n_st = 0u;
                        for (size_t e = e0; e < elim; ++e) {
#if defined(__GNUC__) || defined(__clang__)
                            if (e + 12u < elim) {
                                const uint8_t* pfp = gctx->extra_pivs[e + 12u].ptr + off0;
                                __builtin_prefetch(pfp, 0, 0);
                                __builtin_prefetch(pfp + 128u, 0, 0);
                            }
#endif
                            const uint8_t* src  = gctx->extra_pivs[e].ptr + off0;
                            const uint32_t step = gctx->extra_pivs[e].step;
                            const size_t   doff = static_cast<size_t>(step) * 64u;
                            std::memcpy(d0 + doff, src,       64u);
                            std::memcpy(d1 + doff, src + 64u, 64u);
                            std::memcpy(st23 + static_cast<size_t>(n_st) * 128u, src + 128u, 128u);
                            st_stp[n_st++] = step;
                        }
                        for (uint32_t i = 0u; i < n_st; ++i) {
                            const size_t   doff = static_cast<size_t>(st_stp[i]) * 64u;
                            const uint8_t* s23  = st23 + static_cast<size_t>(i) * 128u;
                            std::memcpy(d2 + doff, s23,       64u);
                            std::memcpy(d3 + doff, s23 + 64u, 64u);
                        }
                    }
                    return;
                }

                for (uint32_t slot = sbeg; slot < send; ++slot) {
#if defined(__GNUC__) || defined(__clang__)
                    if (slot + 12u < send) {
                        const uint8_t* pfp = out_b + static_cast<size_t>(slot + 12u) * bb + off0;
                        __builtin_prefetch(pfp, 0, 0);
                        if (gc > 2u) __builtin_prefetch(pfp + 128u, 0, 0);
                    }
#endif
                    const uint32_t step = gctx->slot_map[slot];
                    if (step == UINT32_MAX) continue;
                    const uint8_t* src  = out_b + static_cast<size_t>(slot) * bb + off0;
                    uint8_t*       dst0 = slabs + static_cast<size_t>(step) * 64u;
                    for (uint32_t g = 0u; g < gc; ++g) {
                        std::memcpy(dst0 + static_cast<size_t>(g) * ds_b, src + static_cast<size_t>(g) * 64u, 64u);
                    }
                }
                for (size_t e = ebeg; e < eend; ++e) {
#if defined(__GNUC__) || defined(__clang__)
                    if (e + 12u < eend) {
                        const uint8_t* pfp = gctx->extra_pivs[e + 12u].ptr + off0;
                        __builtin_prefetch(pfp, 0, 0);
                        if (gc > 2u) __builtin_prefetch(pfp + 128u, 0, 0);
                    }
#endif
                    const uint8_t* src  = gctx->extra_pivs[e].ptr + off0;
                    uint8_t*       dst0 = slabs + static_cast<size_t>(gctx->extra_pivs[e].step) * 64u;
                    for (uint32_t g = 0u; g < gc; ++g) {
                        std::memcpy(dst0 + static_cast<size_t>(g) * ds_b, src + static_cast<size_t>(g) * 64u, 64u);
                    }
                }
            };

            struct SolveWaveCtx {
                const Wh3KernelTable*              kt;
                const Wh3SparseStripPlanT<ColIdx>* base_plan;
                const uint8_t* const*              input_ptrs;
                uint8_t*                           slab_base;
                uint8_t*                           y_base;
                uint8_t*                           sw_base;
                uint8_t*                           stack_ab_1t;
                size_t                             d_str_b;
                size_t                             shared_b;
                size_t                             ab_buf_b;
                uint32_t                           s0;
                uint32_t                           g0;
                uint8_t*                           ok_flags;
            };
            auto solve_wave_worker = +[](void* raw, uint32_t widx) noexcept {
                auto* sctx = static_cast<SolveWaveCtx*>(raw);
                const uint32_t g = sctx->g0 + widx;
                const size_t off = static_cast<size_t>(sctx->s0 + g) * 64u;
                uint8_t* dg      = sctx->slab_base + static_cast<size_t>(g) * sctx->d_str_b;
                uint8_t* wg      = (sctx->y_base != nullptr)
                    ? (sctx->y_base + static_cast<size_t>(widx) * sctx->d_str_b)
                    : (dg + static_cast<size_t>(sctx->base_plan->p0) * 64u);
                uint8_t* sh      = sctx->sw_base + static_cast<size_t>(widx) * (sctx->shared_b + sctx->ab_buf_b);
                uint8_t* ab      = (sctx->stack_ab_1t != nullptr && widx == 0u) ? sctx->stack_ab_1t : (sh + sctx->shared_b);
                Wh3SparseStripPlanT<ColIdx> sp_local = *sctx->base_plan;
                sp_local.pad_reidx |= static_cast<uint8_t>(
                    WH3_STRIP_FLAG_PREGATHERED | ((sctx->y_base != nullptr) ? WH3_STRIP_FLAG_SCHUR_Y : 0u));
                bool ok = false;
                if constexpr (sizeof(ColIdx) == 2u) {
                    ok = sctx->kt->solve_strip_64_u16(
                        reinterpret_cast<const Wh3SparseStripPlanU16*>(&sp_local),
                        sctx->input_ptrs, off, 64u, dg, wg, sh, ab);
                } else {
                    ok = sctx->kt->solve_strip_64_u32(
                        reinterpret_cast<const Wh3SparseStripPlanU32*>(&sp_local),
                        sctx->input_ptrs, off, 64u, dg, wg, sh, ab);
                }
                sctx->ok_flags[widx] = ok ? 1u : 0u;
            };

            struct ScatterCtx {
                const Wh3KernelTable* kt;
                const MissCacheView*  mv;
                const uint64_t*       sys_bits;
                uint32_t              k;
                uint32_t              cached_miss;
                uint32_t              deg;
                const uint8_t*        slab_base;
                size_t                d_str_b;
                uint8_t*              output_blocks;
                size_t                block_bytes;
                uint32_t              s0;
                uint32_t              gc;
                uint32_t              nt;
                bool                  want_nt;
            };
            auto scatter_worker = +[](void* raw, uint32_t tidx) noexcept {
                auto* cctx = static_cast<ScatterCtx*>(raw);
                const MissCacheView& mv = *cctx->mv;
                const uint32_t deg      = cctx->deg;
                const uint32_t gc       = cctx->gc;
                const size_t   ds_b     = cctx->d_str_b;

                uint32_t m_beg = 0u, m_end = cctx->cached_miss;
                if (cctx->nt > 1u) {
                    const uint32_t n_tiles = (cctx->cached_miss + 63u) / 64u;
                    const uint32_t t_beg   = static_cast<uint32_t>((static_cast<uint64_t>(n_tiles) * tidx) / cctx->nt);
                    const uint32_t t_end   = static_cast<uint32_t>((static_cast<uint64_t>(n_tiles) * (tidx + 1u)) / cctx->nt);
                    m_beg = t_beg * 64u;
                    m_end = (t_end * 64u < cctx->cached_miss) ? (t_end * 64u) : cctx->cached_miss;
                }
                if (m_beg >= m_end) return;

                ColIdx   cols_32[32u * 6u];
                uint32_t ids_32[32u];

                auto unpack_cols_32 = [&](uint32_t base_m, uint32_t cnt) noexcept -> const ColIdx* {
                    if (mv.mode == MissCacheMode::kFlatCols) {
                        if constexpr (sizeof(ColIdx) == 4u) {
                            return reinterpret_cast<const ColIdx*>(mv.u32_flat + static_cast<size_t>(base_m) * deg);
                        } else {
                            if (base_m >= mv.lo_cnt) {
                                return reinterpret_cast<const ColIdx*>(mv.u16_hi + static_cast<size_t>(base_m - mv.lo_cnt) * deg);
                            }
                            if (base_m + cnt <= mv.lo_cnt) {
                                return reinterpret_cast<const ColIdx*>(mv.u16_lo + static_cast<size_t>(base_m) * deg);
                            }
                            uint16_t* d16 = reinterpret_cast<uint16_t*>(cols_32);
                            const uint32_t lo_take = mv.lo_cnt - base_m;
                            std::memcpy(d16, mv.u16_lo + static_cast<size_t>(base_m) * deg, static_cast<size_t>(lo_take) * deg * sizeof(uint16_t));
                            std::memcpy(d16 + static_cast<size_t>(lo_take) * deg, mv.u16_hi, static_cast<size_t>(cnt - lo_take) * deg * sizeof(uint16_t));
                            return cols_32;
                        }
                    }
                    if constexpr (sizeof(ColIdx) == 2u) {
                        uint16_t* d16 = reinterpret_cast<uint16_t*>(cols_32);
                        if (mv.mode == MissCacheMode::kPacked13) {
                            for (uint32_t i = 0u; i < cnt; ++i) {
                                const uint32_t idx = base_m + i;
                                const uint64_t lo  = (idx < mv.lo_cnt) ? mv.pack_lo64_lo[idx] : mv.pack_lo64_hi[idx - mv.lo_cnt];
                                const uint32_t hi1 = static_cast<uint32_t>((mv.pack_hi1_bits[idx >> 6u] >> (idx & 63u)) & 1ULL);
                                unpack_emit5_13(lo, hi1, d16 + i * 5u);
                            }
                            return cols_32;
                        }
                        if (mv.mode == MissCacheMode::kPacked14) {
                            for (uint32_t i = 0u; i < cnt; ++i) {
                                const uint32_t idx = base_m + i;
                                const uint64_t lo  = (idx < mv.lo_cnt) ? mv.pack_lo64_lo[idx] : mv.pack_lo64_hi[idx - mv.lo_cnt];
                                unpack_emit5_14(lo, mv.pack_hi6[idx], d16 + i * 5u);
                            }
                            return cols_32;
                        }
                    } else {
                        uint32_t* d32 = reinterpret_cast<uint32_t*>(cols_32);
                        for (uint32_t i = 0u; i < cnt; ++i) {
                            unpack_emit5(mv.pack_u32[base_m + i], d32 + i * 5u);
                        }
                        return cols_32;
                    }
                    return cols_32;
                };

                auto emit_tile_across_gc = [&](uint32_t base_m, const uint32_t* sub_ids, uint32_t cnt) noexcept {
                    const ColIdx* sub_c = unpack_cols_32(base_m, cnt);
                    const bool is_last_tile = (base_m + cnt >= m_end);
                    for (uint32_t g = 0u; g < gc; ++g) {
                        const size_t off = static_cast<size_t>(cctx->s0 + g) * 64u;
                        const bool is_final_nt = is_last_tile && (g + 1u == gc);
                        const uint32_t deg_arg = cctx->want_nt
                            ? (is_final_nt ? (deg | WH3_EMIT_FLAG_STREAM_NT)
                                           : (deg | WH3_EMIT_FLAG_STREAM_NT | WH3_EMIT_FLAG_STREAM_NT_NOFENCE))
                            : deg;
                        const uint8_t* dg = cctx->slab_base + static_cast<size_t>(g) * ds_b;
                        if constexpr (sizeof(ColIdx) == 2u) {
                            cctx->kt->emit_sparse_64_u16(
                                dg, reinterpret_cast<const uint16_t*>(sub_c), sub_ids,
                                cnt, deg_arg, nullptr, cctx->output_blocks, cctx->block_bytes, off, 64u);
                        } else {
                            cctx->kt->emit_sparse_64_u32(
                                dg, reinterpret_cast<const uint32_t*>(sub_c), sub_ids,
                                cnt, deg_arg, nullptr, cctx->output_blocks, cctx->block_bytes, off, 64u);
                        }
                    }
                };

                if (mv.miss_ids_u32 != nullptr) {
                    for (uint32_t bm = m_beg; bm < m_end; bm += 32u) {
                        const uint32_t cnt = (m_end - bm < 32u) ? (m_end - bm) : 32u;
                        emit_tile_across_gc(bm, mv.miss_ids_u32 + bm, cnt);
                    }
                    return;
                }
                if (mv.miss_ids_u16 != nullptr) {
                    for (uint32_t bm = m_beg; bm < m_end; bm += 32u) {
                        const uint32_t cnt = (m_end - bm < 32u) ? (m_end - bm) : 32u;
                        for (uint32_t i = 0u; i < cnt; ++i) ids_32[i] = mv.miss_ids_u16[bm + i];
                        emit_tile_across_gc(bm, ids_32, cnt);
                    }
                    return;
                }
                uint32_t sub_n = 0u, bm = 0u;
                const uint32_t full_words = cctx->k >> 6u;
                for (uint32_t w = 0u; w < full_words && bm < m_end; ++w) {
                    uint64_t mm = ~cctx->sys_bits[w];
                    while (mm != 0ULL) {
                        ids_32[sub_n++] = w * 64u + wh3_ctz64(mm);
                        mm &= (mm - 1ULL);
                        if (sub_n == 32u) {
                            emit_tile_across_gc(bm, ids_32, 32u);
                            bm += 32u;
                            sub_n = 0u;
                            if (bm >= m_end) break;
                        }
                    }
                }
                for (uint32_t id = full_words * 64u; id < cctx->k && bm < m_end; ++id) {
                    if (((cctx->sys_bits[id >> 6u] >> (id & 63u)) & 1ULL) == 0ULL) {
                        ids_32[sub_n++] = id;
                        if (sub_n == 32u) {
                            emit_tile_across_gc(bm, ids_32, 32u);
                            bm += 32u;
                            sub_n = 0u;
                        }
                    }
                }
                if (sub_n > 0u && bm < m_end) {
                    const uint32_t take = (m_end - bm < sub_n) ? (m_end - bm) : sub_n;
                    emit_tile_across_gc(bm, ids_32, take);
                }
            };

            for (uint32_t s0 = 0u; s0 < full_strips; s0 += G) {
                const uint32_t gc = (full_strips - s0 < G) ? (full_strips - s0) : G;
                const size_t src_off0 = static_cast<size_t>(s0) * 64u;

                for (uint32_t z = 0u; z < n_zero; ++z) {
                    const size_t doff = static_cast<size_t>(zero_steps[z]) * 64u;
                    for (uint32_t g = 0u; g < gc; ++g) {
                        std::memset(slab_base + static_cast<size_t>(g) * d_str_b + doff, 0, 64u);
                    }
                }
                GatherCtx gctx{
                    dec->output_blocks, blk_b, slot_map, dec->K, extra_pivs, n_extra,
                    slab_base, sw_base, d_str_b, src_off0, gc, gather_nt,
                    (gc == 4u && d_str_b >= (2u << 20))
                };
                if (gather_nt > 1u) {
                    dec->exec.parallel_for(dec->exec.exec_ctx, gather_nt, gather_worker, &gctx);
                } else {
                    gather_worker(&gctx, 0u);
                }

                for (uint32_t g0 = 0u; g0 < gc; g0 += sw_max) {
                    const uint32_t wcnt = (gc - g0 < sw_max) ? (gc - g0) : sw_max;
                    uint8_t ok_flags[64]{};
                    SolveWaveCtx sctx{
                        &kt, &sp, input_ptrs, slab_base, y_base, sw_base,
                        (wcnt == 1u) ? stack_ab_1t : nullptr,
                        d_str_b, shared_b, ab_buf_b, s0, g0, ok_flags
                    };
                    if (wcnt > 1u && dec->exec.parallel_for != nullptr) {
                        dec->exec.parallel_for(dec->exec.exec_ctx, wcnt, solve_wave_worker, &sctx);
                        for (uint32_t w = 0u; w < wcnt; ++w) {
                            if (ok_flags[w] == 0u) return WirehairV3_InvalidInput;
                        }
                    } else {
                        for (uint32_t w = 0u; w < wcnt; ++w) {
                            solve_wave_worker(&sctx, w);
                            if (ok_flags[w] == 0u) return WirehairV3_InvalidInput;
                        }
                    }
                }

                if (miss_cnt > 0u) {
                    ScatterCtx cctx{
                        &kt, &mv, dec->sys_received_bits, dec->K, cached_miss, deg,
                        slab_base, d_str_b, dec->output_blocks, blk_b,
                        s0, gc, scatter_nt, want_nt_l3
                    };
                    if (scatter_nt > 1u) {
                        dec->exec.parallel_for(dec->exec.exec_ctx, scatter_nt, scatter_worker, &cctx);
                    } else {
                        scatter_worker(&cctx, 0u);
                    }
                }
            }

            if (full_strips < num_strips_64) {
                const size_t off = static_cast<size_t>(full_strips) * 64u;
                const size_t sl  = static_cast<size_t>(u64_bytes) - off;
                uint8_t* dg = slab_base;
                uint8_t* wg = dg + static_cast<size_t>(sp.p0) * 64u;
                uint8_t* sh = sw_base;
                uint8_t* ab = (stack_ab_1t != nullptr) ? stack_ab_1t : (sh + shared_b);
                bool ok = false;
                if constexpr (sizeof(ColIdx) == 2u) {
                    ok = kt.solve_strip_64_u16(
                        reinterpret_cast<const Wh3SparseStripPlanU16*>(&sp),
                        input_ptrs, off, sl, dg, wg, sh, ab);
                } else {
                    ok = kt.solve_strip_64_u32(
                        reinterpret_cast<const Wh3SparseStripPlanU32*>(&sp),
                        input_ptrs, off, sl, dg, wg, sh, ab);
                }
                if (!ok) return WirehairV3_InvalidInput;
                if (miss_cnt > 0u) {
                    if (!emit_missing_blocks_for_lane<ColIdx>(
                            pm, dec->keys, kt, nullptr, dec->sys_received_bits, dec->K, cached_miss, mv,
                            dg, nullptr, dec->output_blocks, blk_b, off, sl, false, false)) {
                        return WirehairV3_InvalidInput;
                    }
                }
            }

            if (tail_bytes > 0u) {
                uint8_t dummy_ok = 1u;
                DecodeStripWorkerCtx<ColIdx> tctx{
                    &pm, &dec->keys, &kt, &sp, nullptr, input_ptrs,
                    slab_base, d_str_b + w_buf_b + shared_b + ab_buf_b,
                    d_str_b, w_buf_b, shared_b, stack_ab_1t,
                    &mv, dec->sys_received_bits,
                    dec->K, miss_cnt, cached_miss, deg,
                    dec->output_blocks, blk_b,
                    num_strips_64, u64_bytes, 1u, 1u, &dummy_ok, nullptr
                };
                if (!decode_worker_tail<ColIdx>(tctx, slab_base, tail_bytes)) {
                    return WirehairV3_InvalidInput;
                }
            }
            return WirehairV3_Success;
        }
    }

    {
        uint8_t worker_ok[64]{};
        DecodeStripWorkerCtx<ColIdx> ctx{
            &pm, &dec->keys, &kt, &sp, nullptr, input_ptrs,
            worker_full_base, worker_full_stride,
            d_str_b, w_buf_b, shared_b, stack_ab_1t,
            &mv, dec->sys_received_bits,
            dec->K, miss_cnt, cached_miss, deg,
            dec->output_blocks, dec->block_bytes,
            num_strips_64, u64_bytes, nw, dec_strip_grp, worker_ok,
            staged_dec_ptrs
        };
        if (nw > 1u && dec->exec.parallel_for != nullptr) {
            dec->exec.parallel_for(dec->exec.exec_ctx, nw, &decode_strip_worker<ColIdx>, &ctx);
            for (uint32_t w = 0u; w < nw; ++w) {
                if (worker_ok[w] == 0u) return WirehairV3_InvalidInput;
            }
        } else {
            ctx.num_workers = 1u;
            decode_strip_worker<ColIdx>(&ctx, 0u);
            if (worker_ok[0] == 0u) return WirehairV3_InvalidInput;
        }
    }

    return WirehairV3_Success;
}

enum class Phase4StackMode1T : uint8_t {
    kPtrsAndLoMiss = 0u,
    kHiMissAndAb   = 1u,
    kAbOnly        = 2u
};

template <typename ColIdx, Phase4StackMode1T kMode>
WH3_NOINLINE WirehairV3Result run_decoder_phase4_stack(Wh3DecoderBase* dec,
                                                       CompiledSystemT<ColIdx>* sys,
                                                       Wh3BumpArena* arena) noexcept {
    // The arena tail is disjoint from the bump allocator.
    uint8_t* base = dec->exec_ws + dec->exec_ws_bytes;
    if constexpr (kMode == Phase4StackMode1T::kPtrsAndLoMiss) {
        const uint8_t** stack_ptrs = start_trivial_array<const uint8_t*>(dec->small_inputs, kStackInputPtrsCap);
        uint64_t* stack_miss       = start_trivial_array<uint64_t>(base, 544u);
        return run_decoder_phase4_core<ColIdx>(
            dec, sys, stack_ptrs,
            stack_miss, 544u * sizeof(uint64_t),
            nullptr, arena);
    } else if constexpr (kMode == Phase4StackMode1T::kHiMissAndAb) {
        const uint32_t miss_words = (dec->pm.h <= 32u) ? 2304u : 2048u;
        uint64_t* stack_miss      = start_trivial_array<uint64_t>(base, miss_words);
        uint8_t*  stack_ab        = base + static_cast<size_t>(miss_words) * sizeof(uint64_t);
        return run_decoder_phase4_core<ColIdx>(
            dec, sys, nullptr,
            stack_miss, static_cast<size_t>(miss_words) * sizeof(uint64_t),
            stack_ab, arena);
    } else {
        return run_decoder_phase4_core<ColIdx>(
            dec, sys, nullptr, nullptr, 0u, base, arena);
    }
}

template <typename ColIdx>
WirehairV3Result pc_decoder_compile_impl(Wh3DecoderBase* dec,
                                         void** out_compiled_sys,
                                         size_t* out_arena_used,
                                         bool* out_requires_prevalidate) noexcept {
    Wh3BumpArena arena;
    arena.init(dec->comp_ws, dec->comp_ws_bytes);
    CompiledSystemT<ColIdx>* sys = nullptr;
    uint32_t dec_u64_lanes = 0u, dec_tail = 0u;
    wh3_split_sparse_lanes(dec->block_bytes, dec_u64_lanes, dec_tail);
    const uint32_t dec_strips_64 = (dec_u64_lanes + 7u) / 8u;
    const uint32_t isa_id = dec->kernels->isa_id;
    const bool fast_composed_isa =
        (isa_id == WirehairV3Isa_AVX2_GFNI) ||
        (isa_id == WirehairV3Isa_AVX512) ||
        (isa_id == WirehairV3Isa_AVX512_GFNI);
    const uint32_t min_wide_strips = fast_composed_isa ? 6u : 64u;
    const uint32_t dec_comp_lim = isa_is_arm_neon(isa_id)
        ? 64u
        : ((dec_strips_64 >= min_wide_strips) ? 256u : 64u);
    const size_t dec_d_str_b = static_cast<size_t>(dec->pm.n + 8u) * 64u;
    const uint32_t dec_mw = (dec->exec.parallel_for != nullptr && dec->exec.max_workers > 1u)
        ? static_cast<uint32_t>(dec->exec.max_workers)
        : 1u;
    L3DecoderSlabParams dec_l3{};
    compute_l3_slab_params(dec->pm, dec->block_bytes, dec_strips_64, dec_mw, isa_id, 1u,
                           dec_d_str_b, 0u, 0u, 0u, &dec_l3);
    const bool dec_part_schur_y = (sizeof(ColIdx) == 2u) && (dec_l3.y_strips > 0u);
    const WirehairV3Result crc = compile_pc_system<ColIdx>(
        dec->pm, dec->keys, *dec->kernels, &dec->exec,
        dec->pm.default_ucap, dec->rx_ids, dec->committed_count, false,
        dec_comp_lim, &arena, &sys, dec_part_schur_y);
    if (crc != WirehairV3_Success) {
        return crc;
    }
    *out_compiled_sys = sys;
    *out_arena_used   = arena.mark();
    // BUG-03 + ROLLBACK-04: Prevalidate read-only before any physical slot relocations whenever
    // overdetermined (`q_chk > 0 || free_f < pm.h`), `free_f == 0`, or any systematic slot is reserved!
    *out_requires_prevalidate =
        (sys->q_chk > 0u) || (sys->free_f < dec->pm.h) || (dec->reserved_sys_count > 0u);
    return WirehairV3_Success;
}

template <typename ColIdx>
WH3_NOINLINE WirehairV3Result pc_decoder_prevalidate_core(Wh3DecoderBase* dec,
                                                          CompiledSystemT<ColIdx>* sys,
                                                          uint8_t* ab_buf,
                                                          uint8_t* opt_stack_shared,
                                                          size_t stack_shared_bytes,
                                                          uint16_t* opt_stack_c2s,
                                                          uint32_t stack_c2s_cap,
                                                          const uint8_t** opt_stack_ptrs) noexcept {
    const Wh3PcParams& pm    = dec->pm;
    const Wh3KernelTable& kt = *dec->kernels;
    const uint32_t pkt_count = dec->committed_count;

    Wh3BumpArena arena;
    arena.init(dec->preval_ws, dec->preval_ws_bytes);
    arena.rewind(sys->sys_end_off);

    const bool early_persist_c2s = (sizeof(ColIdx) == 2u && opt_stack_shared != nullptr &&
                                    static_cast<size_t>(pm.n) * sizeof(uint16_t) <= stack_shared_bytes);
    const bool c2s_on_stack      = (!early_persist_c2s && sizeof(ColIdx) == 2u &&
                                    opt_stack_c2s != nullptr && pm.n <= stack_c2s_cap);
    ColIdx* c2s_top     = nullptr;
    size_t  rewind_mark = sys->panels_end_off;
    if (sys->reindexed_d_stripe != 0u && sys->C != nullptr) {
        if (early_persist_c2s) {
            std::memcpy(opt_stack_shared, sys->C, static_cast<size_t>(pm.n) * sizeof(uint16_t));
            compact_decoder_sys_after_c2s<ColIdx>(sys, &arena);
            arena.rewind(sys->panels_end_off);
            ColIdx* c2s_dst = arena.alloc<ColIdx>(pm.n);
            if (c2s_dst == nullptr) return WirehairV3_BufferTooSmall;
            std::memcpy(c2s_dst, opt_stack_shared, static_cast<size_t>(pm.n) * sizeof(uint16_t));
            sys->C      = c2s_dst;
            rewind_mark = arena.mark();
        } else {
            if (c2s_on_stack) {
                std::memcpy(opt_stack_c2s, sys->C, static_cast<size_t>(pm.n) * sizeof(uint16_t));
            } else {
                const size_t c2s_b = wh3_align_up_64(static_cast<size_t>(pm.n) * sizeof(ColIdx));
                if (arena.remaining() < c2s_b) return WirehairV3_BufferTooSmall;
                arena.cap -= c2s_b;
                arena.note_peak();
                c2s_top = start_trivial_array<ColIdx>(arena.base + arena.cap, pm.n);
                std::memmove(c2s_top, sys->C, static_cast<size_t>(pm.n) * sizeof(ColIdx));
            }
            compact_decoder_sys_after_c2s<ColIdx>(sys, &arena);
            rewind_mark = sys->panels_end_off;
        }
    }

    const uint8_t** input_ptrs = opt_stack_ptrs;
    Wh3SlotInputs inputs{};
    const bool compact = use_slot_inputs(pm.k, dec->block_bytes, dec->exec.max_workers == 1);
    if (compact) {
        auto* slots = arena.alloc<uint16_t>(pkt_count);
        if (!slots) return WirehairV3_BufferTooSmall;
        inputs = build_slot_inputs(dec, sys, slots);
    } else {
        if (!input_ptrs) input_ptrs = arena.alloc<const uint8_t*>(pkt_count);
        if (!input_ptrs) return WirehairV3_BufferTooSmall;
        build_decoder_input_ptrs<ColIdx>(dec, sys, input_ptrs, true);
    }

    uint32_t num_u64_lanes = 0u, tail_bytes = 0u;
    wh3_split_sparse_lanes(dec->block_bytes, num_u64_lanes, tail_bytes);
    const uint32_t num_strips_64 = (num_u64_lanes + 7u) / 8u;
    const uint32_t u64_bytes     = num_u64_lanes * 8u;

    const size_t h2_blk     = 2u * ((static_cast<size_t>(pm.h) + 7u) / 8u);
    const size_t d_str_b    = wh3_align_up_64(static_cast<size_t>(pm.n + 8u) * 64u);
    const size_t q_blk      = (sys->q_blk > 1u) ? sys->q_blk : 1u;
    const size_t r_blk      = (sys->r_blk > 1u) ? sys->r_blk : 1u;
    const size_t w_buf_b    = (sys->reindexed_d_stripe != 0u) ? 0u : wh3_align_up_64(r_blk * 512u);
    const size_t e_buf_b    = wh3_align_up_64(q_blk * 512u);
    const size_t bkt_b      = wh3_align_up_64(static_cast<size_t>(sys->m3_blk) * 512u);
    const size_t pen_1      = wh3_align_up_64((2u * static_cast<size_t>(pm.h) + 2u) * 64u);
    const size_t pen_2      = wh3_align_up_64(h2_blk * 512u);
    const size_t pen_b      = (pen_1 > pen_2) ? pen_1 : pen_2;
    const size_t comp_b = (sys->composed_Z_panels != nullptr)
        ? wh3_align_up_64(((static_cast<size_t>(sys->pkt_count) + 7u) / 8u) * 512u)
        : 0u;
    size_t shared_b = e_buf_b;
    if (bkt_b > shared_b)  shared_b = bkt_b;
    if (pen_b > shared_b)  shared_b = pen_b;
    if (comp_b > shared_b) shared_b = comp_b;

    const bool use_stack_shared = (opt_stack_shared != nullptr && shared_b <= stack_shared_bytes);
    uint8_t* scr_base = arena.alloc<uint8_t>(d_str_b + w_buf_b + (use_stack_shared ? 0u : shared_b));
    if (scr_base == nullptr) return WirehairV3_BufferTooSmall;
    uint8_t* d_stripe = scr_base;
    uint8_t* w_buf    = (w_buf_b == 0u)
        ? (d_stripe + static_cast<size_t>(sys->p0) * 64u)
        : (d_stripe + d_str_b);
    uint8_t* shared   = use_stack_shared ? opt_stack_shared : (d_stripe + d_str_b + w_buf_b);

    Wh3SparseStripPlanT<ColIdx> sp = make_strip_plan<ColIdx>(pm, *sys);
    if (compact) sp.slot_inputs = &inputs;
    sp.checks_only = 1u;
    for (uint32_t s = 0u; s < num_strips_64; ++s) {
        const size_t off = static_cast<size_t>(s) * 64u;
        const size_t rem = static_cast<size_t>(u64_bytes) - off;
        const size_t sl  = (rem < 64u) ? rem : 64u;
        bool ok = false;
        if constexpr (sizeof(ColIdx) == 2u) {
            ok = kt.solve_strip_64_u16(
                reinterpret_cast<const Wh3SparseStripPlanU16*>(&sp),
                input_ptrs, off, sl, d_stripe, w_buf, shared, ab_buf);
        } else {
            ok = kt.solve_strip_64_u32(
                reinterpret_cast<const Wh3SparseStripPlanU32*>(&sp),
                input_ptrs, off, sl, d_stripe, w_buf, shared, ab_buf);
        }
        if (!ok) return WirehairV3_CorruptPayload;
    }
    if (tail_bytes > 0u) {
        Wh3U128* d_tail = nullptr;
        Wh3U128* w_tail = nullptr;
        if (w_buf_b == 0u) {
            d_tail = start_trivial_array<Wh3U128>(d_stripe, d_str_b / sizeof(Wh3U128));
            w_tail = d_tail + pm.n;
        } else {
            d_tail = start_trivial_array<Wh3U128>(d_stripe, pm.n);
            w_tail = start_trivial_array<Wh3U128>(d_stripe + d_str_b, w_buf_b / sizeof(Wh3U128));
        }
        const size_t ab_b_tail = wh3_align_up_64(h2_blk * 512u);
        auto* stage_tail = start_trivial_array<Wh3U128>(shared, shared_b / sizeof(Wh3U128));
        auto* ab_tail    = start_trivial_array<Wh3U128>(ab_buf, ab_b_tail / sizeof(Wh3U128));
        auto solve = [&](auto src) {
            return solve_tail_lane_impl<ColIdx>(&sp, src, u64_bytes, tail_bytes, d_tail, w_tail, stage_tail, ab_tail);
        };
        if (!(compact ? solve(inputs) : solve(input_ptrs))) {
            return WirehairV3_CorruptPayload;
        }
    }

    // Restore `sys->C` right above `sys->panels_end_off` for `wh3_pc_decoder_execute`!
    arena.rewind(rewind_mark);
    if (!early_persist_c2s && sys->reindexed_d_stripe != 0u) {
        ColIdx* c2s_dst = arena.alloc<ColIdx>(pm.n);
        if (c2s_dst == nullptr) return WirehairV3_BufferTooSmall;
        if (c2s_on_stack) {
            std::memcpy(c2s_dst, opt_stack_c2s, static_cast<size_t>(pm.n) * sizeof(uint16_t));
        } else if (c2s_top != nullptr) {
            std::memmove(c2s_dst, c2s_top, static_cast<size_t>(pm.n) * sizeof(ColIdx));
        }
        sys->C = c2s_dst;
    }
    sys->sys_end_off = arena.mark();
    return WirehairV3_Success;
}

template <typename ColIdx>
WH3_NOINLINE WirehairV3Result run_decoder_phase4_stack(Wh3DecoderBase* dec,
                                                       CompiledSystemT<ColIdx>* sys) noexcept {
    uint8_t* base = dec->preval_ws + dec->preval_ws_bytes;
    // P0-01: Dispatch strictly on the exact Wh3PrevalStackMode computed once in wh3_pc_decoder_layout!
    switch (static_cast<Wh3PrevalStackMode>(dec->preval_stack_mode)) {
        case Wh3Preval_SmallPtrs:
            if (dec->committed_count <= kStackInputPtrsCap) {
                auto** s_ptrs  = start_trivial_array<const uint8_t*>(base + 6144u, kStackInputPtrsCap);
                uint16_t* sc2s = (sizeof(ColIdx) == 2u && dec->pm.n <= 1280u)
                    ? start_trivial_array<uint16_t>(base + 14592u, 1280u)
                    : nullptr;
                return pc_decoder_prevalidate_core<ColIdx>(
                    dec, sys, base, nullptr, 0u, sc2s, 1280u, s_ptrs);
            }
            break;
        case Wh3Preval_Shared:
            if constexpr (sizeof(ColIdx) == 2u) {
                const size_t ab_off = (dec->pm.h <= 32u) ? 4096u : 6144u;
                return pc_decoder_prevalidate_core<ColIdx>(
                    dec, sys, base, base + ab_off, 18432u, nullptr, 0u, nullptr);
            }
            break;
        case Wh3Preval_C2S:
            if constexpr (sizeof(ColIdx) == 2u) {
                uint16_t* sc2s = start_trivial_array<uint16_t>(base + 6144u, 8192u);
                return pc_decoder_prevalidate_core<ColIdx>(
                    dec, sys, base, nullptr, 0u, sc2s, 8192u, nullptr);
            }
            break;
        case Wh3Preval_Arena:
        default:
            break;
    }
    return pc_decoder_prevalidate_core<ColIdx>(
        dec, sys, base, nullptr, 0u, nullptr, 0u, nullptr);
}

template <typename ColIdx>
WirehairV3Result pc_decoder_prevalidate_impl(Wh3DecoderBase* dec,
                                             CompiledSystemT<ColIdx>* sys,
                                             size_t /*arena_used*/) noexcept {
    return run_decoder_phase4_stack<ColIdx>(dec, sys);
}

template <typename ColIdx>
WirehairV3Result pc_decoder_execute_impl(Wh3DecoderBase* dec,
                                         CompiledSystemT<ColIdx>* sys,
                                         size_t /*arena_used*/) noexcept {
    Wh3BumpArena arena;
    arena.init(dec->exec_ws, dec->exec_ws_bytes);
    arena.rewind(sys->sys_end_off);

    const bool is_1t = (dec->exec.parallel_for == nullptr || dec->exec.max_workers <= 1u);
    const uint32_t max_pkts  = dec->K + dec->max_extra_repairs;
    const uint32_t pkt_count = dec->committed_count;
    if (is_1t) {
        if (max_pkts <= kStackInputPtrsCap && pkt_count <= kStackInputPtrsCap) {
            return run_decoder_phase4_stack<ColIdx, Phase4StackMode1T::kPtrsAndLoMiss>(dec, sys, &arena);
        }
        if constexpr (sizeof(ColIdx) == 2u) {
            return run_decoder_phase4_stack<ColIdx, Phase4StackMode1T::kHiMissAndAb>(dec, sys, &arena);
        } else {
            return run_decoder_phase4_stack<ColIdx, Phase4StackMode1T::kAbOnly>(dec, sys, &arena);
        }
    }
    return run_decoder_phase4_core<ColIdx>(dec, sys, nullptr, nullptr, 0u, nullptr, &arena);
}

}  // namespace

// ============================================================================
// Public Internal Layout & Execution Entry Points
// ============================================================================

namespace {


struct AdjVec4 {
    uint64_t w[4];
};

inline AdjVec4 adj4_zero() noexcept { return AdjVec4{{0ULL, 0ULL, 0ULL, 0ULL}}; }

inline bool adj4_is_zero(const AdjVec4& a) noexcept {
    return ((a.w[0] | a.w[1] | a.w[2] | a.w[3]) == 0ULL);
}

inline void adj4_xor_into(AdjVec4& dst, const AdjVec4& src) noexcept {
    dst.w[0] ^= src.w[0];
    dst.w[1] ^= src.w[1];
    dst.w[2] ^= src.w[2];
    dst.w[3] ^= src.w[3];
}

inline AdjVec4 adj4_xor(const AdjVec4& a, const AdjVec4& b) noexcept {
    return AdjVec4{{a.w[0] ^ b.w[0], a.w[1] ^ b.w[1], a.w[2] ^ b.w[2], a.w[3] ^ b.w[3]}};
}

inline AdjVec4 adj4_xt(const AdjVec4& a) noexcept {
    return AdjVec4{{gf64_xt_scalar(a.w[0]), gf64_xt_scalar(a.w[1]),
                    gf64_xt_scalar(a.w[2]), gf64_xt_scalar(a.w[3])}};
}

inline AdjVec4 adj4_mul(const AdjVec4& a, uint64_t c) noexcept {
    return AdjVec4{{gf64_mul_reg(a.w[0], c), gf64_mul_reg(a.w[1], c),
                    gf64_mul_reg(a.w[2], c), gf64_mul_reg(a.w[3], c)}};
}

template <typename ColIdx>
inline void adj4_get_plan_row(const Wh3SparseStripPlanT<ColIdx>& plan,
                              uint32_t row,
                              const ColIdx** out_ptr,
                              uint32_t* out_len) noexcept {
    if (row < plan.pkt_count) {
        const ColIdx* p = plan.rx_supp + static_cast<size_t>(row) * plan.max_supp_deg;
        *out_ptr = p;
        *out_len = (plan.max_supp_deg == 5u) ? 5u : ((p[5] == col_sentinel<ColIdx>()) ? 5u : 6u);
    } else {
        const uint32_t pr  = row - plan.pkt_count;
        const uint32_t beg = plan.pre_offsets[pr];
        const uint32_t end = plan.pre_offsets[pr + 1u];
        *out_ptr = plan.pre_cols + beg;
        *out_len = end - beg;
    }
}

inline void adj4_panel_matvec_T(AdjVec4* u_src,
                                const AdjVec4* u_dst,
                                const uint64_t* gfni_blocks,
                                uint32_t out_blocks,
                                uint32_t in_blocks,
                                bool accumulate_src) noexcept {
    if (!accumulate_src) {
        for (uint32_t idx = 0u; idx < in_blocks * 8u; ++idx) u_src[idx] = adj4_zero();
    }
    if (gfni_blocks == nullptr || out_blocks == 0u || in_blocks == 0u) return;
    for (uint32_t bi = 0u; bi < out_blocks; ++bi) {
        const uint64_t* row_mats = gfni_blocks + static_cast<size_t>(bi) * in_blocks;
        const AdjVec4* dblk      = u_dst + static_cast<size_t>(bi) * 8u;
        for (uint32_t bj = 0u; bj < in_blocks; ++bj) {
            const uint64_t mat = row_mats[bj];
            if (mat == 0ULL) continue;
            AdjVec4* sblk = u_src + static_cast<size_t>(bj) * 8u;
            for (uint32_t i = 0u; i < 8u; ++i) {
                const uint32_t row_byte = static_cast<uint32_t>((mat >> ((7u - i) * 8u)) & 0xFFu);
                if (row_byte == 0u) continue;
                const AdjVec4 dv = dblk[i];
                if (adj4_is_zero(dv)) continue;
                uint32_t m = row_byte;
                while (m != 0u) {
                    const uint32_t j = wh3_ctz64(m);
                    m &= (m - 1u);
                    adj4_xor_into(sblk[j], dv);
                }
            }
        }
    }
}

inline void adj4_execute_pencil_64_T(const Wh3PencilSchedule* sched,
                                     const AdjVec4* u_xf_in,
                                     AdjVec4* u_rh_out,
                                     AdjVec4* pencil_scratch_256) noexcept {
    const uint32_t h       = sched->h_rows;
    const uint32_t f       = sched->f_cols;
    const uint32_t num_rec = sched->num_rec;
    const uint32_t m       = sched->core_dim;

    for (uint32_t r = 0u; r < h; ++r) u_rh_out[r] = adj4_zero();
    if (f == 0u) return;

    AdjVec4* u_xf   = pencil_scratch_256;
    AdjVec4* u_rcur = u_xf + 64u;
    AdjVec4* u_y    = u_rcur + 64u;
    AdjVec4* u_yin  = u_y + 64u;
    for (uint32_t i = 0u; i < 64u; ++i) {
        u_xf[i]   = (i < f) ? u_xf_in[i] : adj4_zero();
        u_rcur[i] = adj4_zero();
        u_y[i]    = adj4_zero();
    }

    for (uint32_t step = 0u; step < num_rec; ++step) {
        AdjVec4 utmp0 = adj4_zero();
        uint64_t vm = sched->col_map[step];
        while (vm != 0u) {
            const uint32_t c = wh3_ctz64(vm);
            vm &= (vm - 1u);
            adj4_xor_into(utmp0, u_xf[c]);
        }
        if (adj4_is_zero(utmp0)) continue;
        adj4_xor_into(u_rcur[sched->rec_piv_row[step]], utmp0);
        uint64_t am = sched->upper_A[step];
        while (am != 0u) {
            const uint32_t c = wh3_ctz64(am);
            am &= (am - 1u);
            adj4_xor_into(u_xf[c], utmp0);
        }
        uint64_t bm = sched->upper_B[step];
        if (bm != 0u) {
            const AdjVec4 x_utmp0 = adj4_xt(utmp0);
            while (bm != 0u) {
                const uint32_t c = wh3_ctz64(bm);
                bm &= (bm - 1u);
                adj4_xor_into(u_xf[c], x_utmp0);
            }
        }
    }

    if (m > 0u) {
        for (uint32_t j = 0u; j < m; ++j) {
            const AdjVec4 val = u_xf[sched->core_col_map[j]];
            if (adj4_is_zero(val)) continue;
            uint64_t wm = sched->col_map[num_rec + j];
            while (wm != 0u) {
                const uint32_t c = wh3_ctz64(wm);
                wm &= (wm - 1u);
                adj4_xor_into(u_y[c], val);
            }
        }

        for (uint32_t ci = 0u; ci < sched->num_chains; ++ci) {
            const Wh3KrylovChain& ch = sched->chains[ci];
            const uint64_t dep_mask  = ch.desc & kMask48;
            const uint32_t start     = static_cast<uint32_t>((ch.desc >> 48u) & 0x3Fu);
            const uint32_t len       = static_cast<uint32_t>((ch.desc >> 54u) & 0x3Fu);

            AdjVec4 u_tmp0 = u_y[start];
            AdjVec4 u_t1   = adj4_zero();
            u_yin[0]       = adj4_zero();

            for (uint32_t j = 1u; j < len; ++j) {
                const AdjVec4 old_utmp0  = u_y[start + j];
                const AdjVec4 new_slot_u = u_tmp0;
                u_yin[j] = new_slot_u;
                if (((dep_mask >> (start + j)) & 1ULL) != 0ULL) {
                    adj4_xor_into(u_t1, new_slot_u);
                }
                u_tmp0 = adj4_xor(old_utmp0, adj4_xt(new_slot_u));
            }
            adj4_xor_into(u_t1, u_tmp0);

            uint64_t earlier = dep_mask & ((uint64_t{1u} << start) - 1ULL);
            while (earlier != 0u) {
                const uint32_t i = wh3_ctz64(earlier);
                earlier &= (earlier - 1u);
                adj4_xor_into(u_t1, u_y[i]);
            }

            AdjVec4 cur = adj4_mul(u_t1, ch.p_theta_inv);
            for (uint32_t j = 0u; j < len; ++j) {
                u_y[start + j] = adj4_xor(u_yin[j], cur);
                if (j + 1u < len) cur = adj4_xt(cur);
            }
        }

        for (uint32_t j = 0u; j < m; ++j) {
            const AdjVec4 val = u_y[j];
            if (adj4_is_zero(val)) continue;
            uint64_t lm = sched->row_map[num_rec + j];
            while (lm != 0u) {
                const uint32_t r = wh3_ctz64(lm);
                lm &= (lm - 1u);
                adj4_xor_into(u_rcur[r], val);
            }
        }
    }

    for (uint32_t k = num_rec; k > 0u; --k) {
        const uint32_t step = k - 1u;
        const uint32_t piv  = sched->rec_piv_row[step];
        uint64_t em = sched->row_map[step];
        while (em != 0u) {
            const uint32_t r = wh3_ctz64(em);
            em &= (em - 1u);
            adj4_xor_into(u_rcur[piv], u_rcur[r]);
        }
    }

    for (uint32_t r = 0u; r < h; ++r) u_rh_out[r] = u_rcur[r];
}

inline size_t compute_adj4_scratch_bytes(const Wh3PcParams& pm) noexcept {
    const size_t h_blk  = (static_cast<size_t>(pm.h) + 7u) / 8u;
    const size_t h2_blk = 2u * h_blk;
    const size_t k_blk  = (static_cast<size_t>(pm.k) + 7u) / 8u;
    const size_t m3_blk = (static_cast<size_t>(pm.tag_m) * 3u + 7u) / 8u;
    const size_t q_est  = (pm.default_ucap > (pm.n - pm.k)) ? pm.default_ucap : (pm.n - pm.k);
    const size_t q_blk  = (q_est + 7u) / 8u;
    const size_t sh_blk = ((k_blk > m3_blk) ? k_blk : m3_blk) + q_blk + 4u;
    const size_t total_v =
        (static_cast<size_t>(pm.n) + 8u) +
        static_cast<size_t>(pm.k) +
        (h_blk + 2u) * 8u +
        (static_cast<size_t>(pm.h) + 4u) * 8u +
        (h2_blk + 2u) * 8u +
        sh_blk * 8u +
        (h_blk + 2u) * 8u +
        (q_blk + 2u) * 8u +
        320u; // includes 256-vec pencil scratch + 64-vec u_rh (0 large stack frames!)
    return wh3_align_up_64(total_v * sizeof(AdjVec4)) + 256u;
}

template <typename ColIdx>
WH3_NOINLINE WirehairV3Result extract_plan_r4_adjoint_impl(const Wh3EncoderPlanBase* plan,
                                                           const CompiledSystemT<ColIdx>* sys,
                                                           uint32_t row_count,
                                                           Wh3BumpArena& arena,
                                                           uint64_t* out_rows) noexcept {
    if (row_count == 0u || row_count > 4u) return WirehairV3_Success;

    const Wh3PcParams& pm = plan->pm;
    const uint32_t K      = plan->K;
    const uint32_t n      = pm.n;
    const uint32_t p0     = sys->p0;
    const uint32_t q      = sys->q;
    const uint32_t m      = pm.tag_m;
    const uint32_t h      = pm.h;
    const uint32_t deg    = pm.rule.max_supp_deg;
    const uint32_t h2_blk = 2u * ((h + 7u) / 8u);
    const bool reidx      = (sys->reindexed_d_stripe != 0u);
    const uint32_t k_blk  = (sys->pkt_count + 7u) / 8u;

    const size_t n_ud     = static_cast<size_t>(n) + 8u;
    const size_t n_uin    = static_cast<size_t>(K);
    const size_t n_uw     = static_cast<size_t>(sys->r_blk + 1u) * 8u;
    const size_t n_uif    = static_cast<size_t>((sys->f_blk > h ? sys->f_blk : h) + 2u) * 8u;
    const size_t n_uab    = static_cast<size_t>(h2_blk + 1u) * 8u;
    const size_t n_ush    = static_cast<size_t>((k_blk > sys->m3_blk ? k_blk : sys->m3_blk) + sys->q_blk + 2u) * 8u;
    const size_t n_uifadd = static_cast<size_t>(sys->f_blk + 1u) * 8u;
    const size_t n_uq     = static_cast<size_t>(sys->q_blk + 1u) * 8u;
    const size_t n_upen   = 320u;
    const size_t total_v  = n_ud + n_uin + n_uw + n_uif + n_uab + n_ush + n_uifadd + n_uq + n_upen;

    AdjVec4* slab = arena.alloc<AdjVec4>(total_v);
    if (slab == nullptr) {
        // Rare escalated-inactivation witness (`q > default_ucap`): disable optional R4 cache & succeed cleanly.
        const_cast<Wh3EncoderPlanBase*>(plan)->direct_r4_count = 0u;
        return WirehairV3_Success;
    }
    std::memset(slab, 0, total_v * sizeof(AdjVec4));

    AdjVec4* u_d      = slab;
    AdjVec4* u_in     = u_d + n_ud;
    AdjVec4* u_w      = u_in + n_uin;
    AdjVec4* u_if     = u_w + n_uw;
    AdjVec4* u_ab     = u_if + n_uif;
    AdjVec4* u_shared = u_ab + n_uab;
    AdjVec4* u_if_add = u_shared + n_ush;
    AdjVec4* u_q      = u_if_add + n_uifadd;
    AdjVec4* u_rh     = u_q + n_uq;
    AdjVec4* u_pen256 = u_rh + 64u;

    auto orig_pkt_idx = [&](uint32_t row) noexcept -> uint32_t {
        return (sys->pkt_row_perm != nullptr) ? static_cast<uint32_t>(sys->pkt_row_perm[row]) : row;
    };

    uint32_t total_pkt_pivs = 0u;
    for (uint32_t r = 0u; r < sys->num_piv_runs; ++r) total_pkt_pivs += sys->piv_run_lens[r];

    auto reverse_pivots = [&](const AdjVec4* u_buckets_opt) noexcept {
        const AdjVec4* ub0 = u_buckets_opt;
        const AdjVec4* ub1 = (u_buckets_opt != nullptr) ? (u_buckets_opt + m) : nullptr;
        const AdjVec4* ub2 = (u_buckets_opt != nullptr) ? (u_buckets_opt + 2u * m) : nullptr;
        const uint8_t* tc3 = sys->tag_coords_3;

        if (sys->has_piv4_tape() || sys->piv5_cols != nullptr) {
            uint32_t step    = p0;
            uint32_t pkt_idx = total_pkt_pivs;
            const uint32_t internal_ldpc = (sys->num_piv_runs > 0u) ? (sys->num_piv_runs - 1u) : 0u;
            const bool trailing_ldpc     = (total_pkt_pivs + internal_ldpc < p0);

            for (uint32_t r_rem = sys->num_piv_runs; r_rem > 0u; --r_rem) {
                const uint32_t r_idx = r_rem - 1u;
                if (r_idx == sys->num_piv_runs - 1u && trailing_ldpc) {
                    --step;
                    const uint32_t dst_slot = reidx ? step : static_cast<uint32_t>(sys->C[step]);
                    AdjVec4 val = u_d[dst_slot];
                    u_d[dst_slot] = adj4_zero();
                    if (u_buckets_opt != nullptr) {
                        const uint8_t* tc = tc3 + static_cast<size_t>(dst_slot) * 3u;
                        adj4_xor_into(val, ub0[tc[0]]);
                        adj4_xor_into(val, ub1[tc[1]]);
                        adj4_xor_into(val, ub2[tc[2]]);
                    }
                    if (!adj4_is_zero(val)) {
                        const uint32_t pr  = static_cast<uint32_t>(sys->O[step]) - sys->pkt_count;
                        const uint32_t beg = sys->precode_offsets[pr];
                        const uint32_t end = sys->precode_offsets[pr + 1u];
                        if (end > beg) {
                            const uint32_t last = end - 1u;
                            for (uint32_t idx = beg; idx < last; ++idx) {
                                adj4_xor_into(u_d[sys->precode_cols[idx]], val);
                            }
                        }
                    }
                }

                const uint32_t rlen = sys->piv_run_lens[r_idx];
                for (uint32_t k_it = 0u; k_it < rlen; ++k_it) {
                    --step;
                    --pkt_idx;
                    const uint32_t dst_slot = reidx ? step : static_cast<uint32_t>(sys->C[step]);
                    AdjVec4 val = u_d[dst_slot];
                    u_d[dst_slot] = adj4_zero();
                    if (u_buckets_opt != nullptr) {
                        const uint8_t* tc = tc3 + static_cast<size_t>(dst_slot) * 3u;
                        adj4_xor_into(val, ub0[tc[0]]);
                        adj4_xor_into(val, ub1[tc[1]]);
                        adj4_xor_into(val, ub2[tc[2]]);
                    }
                    if (adj4_is_zero(val)) continue;
                    const uint32_t row = static_cast<uint32_t>(sys->O[step]);
                    if (row < K) adj4_xor_into(u_in[orig_pkt_idx(row)], val);
                    if (sys->piv5_cols != nullptr) {
                        const ColIdx* p5 = sys->piv5_cols + static_cast<size_t>(pkt_idx) * 5u;
                        for (uint32_t t = 0u; t < 5u; ++t) adj4_xor_into(u_d[p5[t]], val);
                    } else if (sys->piv4_cols != nullptr) {
                        const ColIdx* p4 = sys->piv4_cols + static_cast<size_t>(pkt_idx) * 4u;
                        for (uint32_t t = 0u; t < 4u; ++t) adj4_xor_into(u_d[p4[t]], val);
                    } else if constexpr (sizeof(ColIdx) == 4u) {
                        const uint16_t* lo = sys->piv4_lo16 + static_cast<size_t>(pkt_idx) * 4u;
                        uint32_t cs[4] = {lo[0], lo[1], lo[2], lo[3]};
                        if (sys->piv4_hi4 != nullptr) {
                            const uint32_t hb = sys->piv4_hi4[pkt_idx];
                            if (hb != 0u) {
                                cs[0] |= (hb & 1u) << 16u;
                                cs[1] |= (hb & 2u) << 15u;
                                cs[2] |= (hb & 4u) << 14u;
                                cs[3] |= (hb & 8u) << 13u;
                            }
                        }
                        for (uint32_t t = 0u; t < 4u; ++t) adj4_xor_into(u_d[cs[t]], val);
                    }
                }

                if (r_idx > 0u) {
                    --step;
                    const uint32_t dst_slot = reidx ? step : static_cast<uint32_t>(sys->C[step]);
                    AdjVec4 val = u_d[dst_slot];
                    u_d[dst_slot] = adj4_zero();
                    if (u_buckets_opt != nullptr) {
                        const uint8_t* tc = tc3 + static_cast<size_t>(dst_slot) * 3u;
                        adj4_xor_into(val, ub0[tc[0]]);
                        adj4_xor_into(val, ub1[tc[1]]);
                        adj4_xor_into(val, ub2[tc[2]]);
                    }
                    if (!adj4_is_zero(val)) {
                        const uint32_t pr  = static_cast<uint32_t>(sys->O[step]) - sys->pkt_count;
                        const uint32_t beg = sys->precode_offsets[pr];
                        const uint32_t end = sys->precode_offsets[pr + 1u];
                        if (end > beg) {
                            const uint32_t last = end - 1u;
                            for (uint32_t idx = beg; idx < last; ++idx) {
                                adj4_xor_into(u_d[sys->precode_cols[idx]], val);
                            }
                        }
                    }
                }
            }
            return;
        }

        const Wh3SparseStripPlanT<ColIdx> sp = make_strip_plan<ColIdx>(pm, *sys);
        for (uint32_t s_rem = p0; s_rem > 0u; --s_rem) {
            const uint32_t step     = s_rem - 1u;
            const uint32_t dst_slot = reidx ? step : static_cast<uint32_t>(sys->C[step]);
            AdjVec4 val = u_d[dst_slot];
            u_d[dst_slot] = adj4_zero();
            if (u_buckets_opt != nullptr) {
                const uint8_t* tc = tc3 + static_cast<size_t>(dst_slot) * 3u;
                adj4_xor_into(val, ub0[tc[0]]);
                adj4_xor_into(val, ub1[tc[1]]);
                adj4_xor_into(val, ub2[tc[2]]);
            }
            if (adj4_is_zero(val)) continue;
            const uint32_t row = static_cast<uint32_t>(sys->O[step]);
            if (row < K) adj4_xor_into(u_in[orig_pkt_idx(row)], val);
            const ColIdx* rcols = nullptr;
            uint32_t rlen = 0u;
            adj4_get_plan_row(sp, row, &rcols, &rlen);
            const uint32_t non_piv = (rlen > 0u) ? (rlen - 1u) : 0u;
            for (uint32_t t = 0u; t < non_piv; ++t) adj4_xor_into(u_d[rcols[t]], val);
        }
    };

    const auto* pcols = static_cast<const ColIdx*>(plan->prefix_supp);
    for (uint32_t l = 0u; l < row_count; ++l) {
        const ColIdx* cs = pcols + static_cast<size_t>(l) * deg;
        for (uint32_t t = 0u; t < deg; ++t) {
            if (deg == 6u && cs[t] == col_sentinel<ColIdx>()) break;
            u_d[cs[t]].w[l] ^= 1ULL;
        }
    }

    reverse_pivots(nullptr);

    if (reidx) {
        for (uint32_t i = 0u; i < sys->rank_r; ++i) {
            u_w[i] = u_d[p0 + i];
            u_d[p0 + i] = adj4_zero();
        }
        for (uint32_t c = 0u; c < sys->free_f; ++c) {
            u_if[c] = u_d[p0 + sys->rank_r + c];
            u_d[p0 + sys->rank_r + c] = adj4_zero();
        }
    } else {
        for (uint32_t i = 0u; i < sys->rank_r; ++i) {
            const uint32_t sl = sys->C[p0 + sys->piv_cols[i]];
            u_w[i] = u_d[sl];
            u_d[sl] = adj4_zero();
        }
        for (uint32_t c = 0u; c < sys->free_f; ++c) {
            const uint32_t sl = sys->C[p0 + sys->free_cols[c]];
            u_if[c] = u_d[sl];
            u_d[sl] = adj4_zero();
        }
    }

    if (sys->rank_r > 0u && sys->free_f > 0u) {
        adj4_panel_matvec_T(u_if_add, u_w, sys->Y_panels, sys->r_blk, sys->f_blk, false);
        for (uint32_t c = 0u; c < sys->free_f; ++c) adj4_xor_into(u_if[c], u_if_add[c]);
    }

    adj4_execute_pencil_64_T(sys->pencil, u_if, u_rh, u_pen256);

    for (uint32_t r = 0u; r < h; ++r) {
        u_ab[r]     = u_rh[r];
        u_ab[h + r] = adj4_xt(u_rh[r]);
    }

    const bool use_composed_rhs =
        (sys->composed_Z_panels != nullptr && sys->q_chk == 0u &&
         (sys->r_blk == 0u || sys->composed_W_panels != nullptr));
    if (use_composed_rhs) {
        adj4_panel_matvec_T(u_shared, u_ab, sys->composed_Z_panels, h2_blk, k_blk, false);
        if (sys->r_blk > 0u) {
            adj4_panel_matvec_T(u_shared, u_w, sys->composed_W_panels, sys->r_blk, k_blk, true);
        }
        for (uint32_t row = 0u; row < sys->pkt_count; ++row) {
            if (row < K) adj4_xor_into(u_in[orig_pkt_idx(row)], u_shared[row]);
        }
    } else {
        if (sys->r_blk > 0u) {
            adj4_panel_matvec_T(u_w, u_ab, sys->U_p_panels, h2_blk, sys->r_blk, true);
        }
        if (q > 0u) {
            if (sys->r_blk > 0u) {
                adj4_panel_matvec_T(u_q, u_w, sys->Q_top_panels, sys->r_blk, sys->q_blk, false);
            }
            const ColIdx* r5 = sys->res5_cols;
            const ColIdx* r6 = sys->res6_cols;
            const Wh3SparseStripPlanT<ColIdx> sp = make_strip_plan<ColIdx>(pm, *sys);
            for (uint32_t m_idx = 0u; m_idx < q; ++m_idx) {
                const uint32_t row = static_cast<uint32_t>(sys->O[p0 + m_idx]);
                const AdjVec4 val  = u_q[m_idx];
                if (row < K && !adj4_is_zero(val)) {
                    adj4_xor_into(u_in[orig_pkt_idx(row)], val);
                }
                if (r5 != nullptr && row < sys->pkt_count) {
                    if (!adj4_is_zero(val)) {
                        for (uint32_t t = 0u; t < 5u; ++t) adj4_xor_into(u_d[r5[t]], val);
                    }
                    r5 += 5u;
                } else if (r6 != nullptr && row < sys->pkt_count) {
                    if (!adj4_is_zero(val)) {
                        for (uint32_t t = 0u; t < 6u; ++t) adj4_xor_into(u_d[r6[t]], val);
                    }
                    r6 += 6u;
                } else {
                    if (!adj4_is_zero(val)) {
                        const ColIdx* rcols = nullptr;
                        uint32_t rlen = 0u;
                        adj4_get_plan_row(sp, row, &rcols, &rlen);
                        for (uint32_t t = 0u; t < rlen; ++t) adj4_xor_into(u_d[rcols[t]], val);
                    }
                }
            }
        }

        adj4_panel_matvec_T(u_shared, u_ab, sys->R_panels, h2_blk, sys->m3_blk, false);
        reverse_pivots(u_shared);
    }

    for (uint32_t l = 0u; l < row_count; ++l) {
        uint64_t* dst_row = out_rows + static_cast<size_t>(l) * K;
        for (uint32_t j = 0u; j < K; ++j) {
            dst_row[j] = u_in[j].w[l];
        }
    }
    return WirehairV3_Success;
}

template <typename ColIdx>
WirehairV3Result pc_plan_compile_impl(Wh3EncoderPlanBase* plan,
                                      const WirehairV3Exec* opt_exec) noexcept {
    Wh3BumpArena arena;
    arena.init(plan->plan_ws, plan->plan_ws_bytes);
    CompiledSystemT<ColIdx>* sys = nullptr;
    // Compile with `comp_k_lim = 1024u` (64u on non-GFNI ARM64 NEON where sparse peeling + small R_lut32 wins for K > 64)
    // & `allow_lut32 = true` so a single cached plan works across all block sizes S in [7 B .. 64 MiB]!
    const uint32_t plan_comp_lim = isa_is_arm_neon(plan->kernels->isa_id) ? 64u : 1024u;
    const bool plan_part_schur_y = (sizeof(ColIdx) == 2u) && (plan->K >= 8192u);
    const WirehairV3Result rc = compile_pc_system<ColIdx>(
        plan->pm, plan->keys, *plan->kernels, opt_exec,
        plan->pm.default_ucap, nullptr, plan->K, true,
        plan_comp_lim, &arena, &sys, plan_part_schur_y);
    if (rc != WirehairV3_Success) {
        return (rc == WirehairV3_NeedMore) ? WirehairV3_BadSeed : rc;
    }
    plan->compiled_plan       = sys;
    plan->has_composed_panels = (sys->composed_Z_panels != nullptr);

    // Pre-sample & c2s-remap `prefix_supp_count` sequential repair supports [K .. K + count - 1]
    // once at `plan_init` time so `plan` remains 100% read-only (`PROT_READ`-safe) forever!
    if (plan->prefix_supp != nullptr && plan->prefix_supp_count > 0u) {
        const ColIdx* c2s = (sys->reindexed_d_stripe != 0u) ? sys->C : nullptr;
        auto* pcols_mut = const_cast<ColIdx*>(static_cast<const ColIdx*>(plan->prefix_supp));
        const uint32_t span = plan->prefix_supp_count;
        const uint32_t deg  = plan->pm.rule.max_supp_deg;
        bool sample_ok = true;
        if (opt_exec != nullptr && opt_exec->parallel_for != nullptr &&
            opt_exec->max_workers > 1u && span >= 256u) {
            uint32_t s_nt = (opt_exec->max_workers < 16u) ? opt_exec->max_workers : 16u;
            const uint32_t s_cap = span / 128u;
            if (s_nt > s_cap) s_nt = s_cap;
            if (s_nt >= 2u) {
                struct PlanPrefixCtx {
                    const Wh3PcParams*    pm;
                    const Wh3PrfKeys*     keys;
                    const Wh3KernelTable* kt;
                    const ColIdx*         c2s;
                    ColIdx*               dst;
                    uint32_t              id_base;
                    uint32_t              total;
                    uint32_t              deg;
                    uint32_t              nt;
                    uint8_t*              ok;
                };
                auto worker = [](void* raw, uint32_t tidx) noexcept {
                    auto* c = static_cast<PlanPrefixCtx*>(raw);
                    const uint32_t b = static_cast<uint32_t>((static_cast<uint64_t>(c->total) * tidx) / c->nt);
                    const uint32_t e = static_cast<uint32_t>((static_cast<uint64_t>(c->total) * (tidx + 1u)) / c->nt);
                    if (b >= e) { c->ok[tidx] = 1u; return; }
                    c->ok[tidx] = sample_and_remap_repair_span_raw<ColIdx>(
                        *c->pm, *c->keys, *c->kt, c->c2s, nullptr,
                        c->id_base + b, e - b, c->dst + static_cast<size_t>(b) * c->deg) ? 1u : 0u;
                };
                uint8_t s_ok[16]{};
                PlanPrefixCtx pctx{
                    &plan->pm, &plan->keys, plan->kernels, c2s,
                    pcols_mut, plan->K, span, deg, s_nt, s_ok
                };
                opt_exec->parallel_for(opt_exec->exec_ctx, s_nt, +worker, &pctx);
                for (uint32_t t = 0u; t < s_nt; ++t) {
                    if (s_ok[t] == 0u) sample_ok = false;
                }
            } else {
                sample_ok = sample_and_remap_repair_span_raw<ColIdx>(
                    plan->pm, plan->keys, *plan->kernels, c2s, nullptr, plan->K, span, pcols_mut);
            }
        } else {
            sample_ok = sample_and_remap_repair_span_raw<ColIdx>(
                plan->pm, plan->keys, *plan->kernels, c2s, nullptr, plan->K, span, pcols_mut);
        }
        if (!sample_ok) return WirehairV3_BadSeed;
    }

    // P-02: For `K <= 32`, extract exact `W in GF(2^64)^{n x K}` by solving `ceil(K / 8)` (`1..4`)
    // 64-byte identity strips inside `arena` slack above `sys->sys_end_off` (`0 B` heap, < 512 B stack!).
    if constexpr (sizeof(ColIdx) == 2u) {
        if (plan->has_direct_w && plan->direct_w != nullptr && plan->K <= WH3_DIRECT_W_MAX_K) {
            const uint32_t K = plan->K;
            const Wh3PcParams& pm = plan->pm;
            const size_t sys_end64 = wh3_align_up_64(sys->sys_end_off);
            arena.rewind(sys_end64);

            SolverBudget bud{};
            if (!compute_solver_budget(pm, K, pm.default_ucap, false, plan_comp_lim, &bud, false)) {
                return WirehairV3_InvalidSize;
            }
            uint8_t* id_blocks    = arena.alloc<uint8_t>(static_cast<size_t>(K) * 64u);
            uint8_t* d_stripe     = arena.alloc<uint8_t>(static_cast<size_t>(pm.n) * 64u);
            uint8_t* w_buf        = arena.alloc<uint8_t>(bud.w_buf_bytes);
            uint8_t* shared_stage = arena.alloc<uint8_t>(bud.shared_bytes);
            uint8_t* ab_buf       = arena.alloc<uint8_t>(bud.ab_buf_bytes);
            if (id_blocks == nullptr || d_stripe == nullptr || w_buf == nullptr ||
                shared_stage == nullptr || ab_buf == nullptr) {
                return WirehairV3_BufferTooSmall;
            }

            const uint8_t* id_ptrs[WH3_DIRECT_W_MAX_K];
            for (uint32_t i = 0u; i < K; ++i) {
                const uint32_t orig_j = (sys->pkt_row_perm != nullptr)
                    ? static_cast<uint32_t>(sys->pkt_row_perm[i])
                    : i;
                id_ptrs[i] = id_blocks + static_cast<size_t>(orig_j) * 64u;
            }

            const Wh3SparseStripPlanU16 sp = make_strip_plan<uint16_t>(pm, *sys);
            uint64_t* w_mut = const_cast<uint64_t*>(plan->direct_w);
            const uint32_t num_id_strips = (K + 7u) / 8u;
            for (uint32_t st = 0u; st < num_id_strips; ++st) {
                std::memset(id_blocks, 0, static_cast<size_t>(K) * 64u);
                const uint32_t j_beg = st * 8u;
                const uint32_t lanes = (K - j_beg < 8u) ? (K - j_beg) : 8u;
                for (uint32_t l = 0u; l < lanes; ++l) {
                    wh3_store_le64(id_blocks + static_cast<size_t>(j_beg + l) * 64u +
                                   static_cast<size_t>(l) * 8u, 1ULL);
                }
                if (!plan->kernels->solve_strip_64_u16(
                        &sp, id_ptrs, 0u, 64u, d_stripe, w_buf, shared_stage, ab_buf)) {
                    return WirehairV3_BadSeed;
                }
                for (uint32_t s_idx = 0u; s_idx < pm.n; ++s_idx) {
                    const uint8_t* drow = d_stripe + static_cast<size_t>(s_idx) * 64u;
                    uint64_t* wrow      = w_mut + static_cast<size_t>(s_idx) * K + j_beg;
                    for (uint32_t l = 0u; l < lanes; ++l) {
                        wrow[l] = wh3_load_le64(drow + static_cast<size_t>(l) * 8u);
                    }
                }
            }
            arena.rewind(sys_end64);
        }
    }
    if (plan->direct_r4_rows != nullptr && plan->direct_r4_count > 0u && plan->prefix_supp != nullptr) {
        const size_t sys_end64 = wh3_align_up_64(sys->sys_end_off);
        arena.rewind(sys_end64);
        uint64_t* r4_mut = const_cast<uint64_t*>(plan->direct_r4_rows);
        if (plan->has_direct_w && plan->direct_w != nullptr) {
            const uint32_t k   = plan->K;
            const uint32_t deg = plan->pm.rule.max_supp_deg;
            const auto* cols   = static_cast<const ColIdx*>(plan->prefix_supp);
            for (uint32_t l = 0u; l < plan->direct_r4_count; ++l) {
                direct_coefficients(plan->direct_w, k, cols + static_cast<size_t>(l) * deg, deg,
                                    r4_mut + static_cast<size_t>(l) * k);
            }
        } else {
            const WirehairV3Result ares = extract_plan_r4_adjoint_impl<ColIdx>(
                plan, sys, plan->direct_r4_count, arena, r4_mut);
            arena.rewind(sys_end64);
            if (ares != WirehairV3_Success) return ares;
        }
    }
    if (plan->K <= 1024u) {
        populate_encoder_sys_supp_cache<ColIdx>(plan->pm, sys, &arena, 64u);
    }
    // Reuse the identity solve's scratch for the hot prefix. The plan
    // remains immutable after init and the requirements do not grow with
    // the user-specified prefix length beyond its normal support cache.
    if (plan->has_direct_w && plan->prefix_supp_count) {
        const uint32_t k = plan->K, deg = plan->pm.rule.max_supp_deg;
        const auto* cols = static_cast<const ColIdx*>(plan->prefix_supp);
        arena.rewind(wh3_align_up_64(sys->sys_end_off));
        const size_t fit = (arena.remaining() & ~size_t{63u}) / ((k + 1u) * sizeof(uint64_t));
        uint32_t count = plan->prefix_supp_count < 64u ? plan->prefix_supp_count : 64u;
        if (count > fit) count = static_cast<uint32_t>(fit);
        if (count) {
            auto* packed = arena.alloc<uint64_t>(count * (k + 1u));
            if (!packed) return WirehairV3_BufferTooSmall;
            for (uint32_t i = 0; i < count; ++i) {
                auto* row = packed + count + i * k;
                direct_coefficients(plan->direct_w, k, cols + i * deg, deg, row);
                packed[i] = compact_direct_row(row, k);
            }
            plan->direct_count = static_cast<uint8_t>(count);
            plan->direct_prefix = packed;
        }
    }
    return WirehairV3_Success;
}

}  // namespace

bool wh3_pc_plan_layout(const Wh3PcParams& pm,
                        uint32_t max_workers,
                        uint32_t prefix_repair_cache,
                        Wh3LayoutPlanner& layout,
                        Wh3EncoderPlanBase* plan) noexcept {
    const bool use_u32 = wh3_use_u32_indices(pm, 0u);
    SolverBudget bud{};
    if (!compute_solver_budget(pm, pm.k, pm.default_ucap, use_u32, 1024u, &bud, (max_workers > 1u))) {
        return false;
    }

    const size_t idx_sz = use_u32 ? sizeof(uint32_t) : sizeof(uint16_t);
    uint32_t pref_cnt = 0u;
    if (prefix_repair_cache == UINT32_MAX) {
        pref_cnt = 0u;
    } else if (prefix_repair_cache == 0u) {
        pref_cnt = (pm.k < 64u) ? 64u : ((pm.k < 4096u) ? pm.k : 4096u);
    } else {
        pref_cnt = prefix_repair_cache;
    }
    if (pref_cnt > UINT32_MAX - pm.k) {
        return false;
    }
    size_t pref_elems        = 0u;
    if (!wh3_checked_mul_sz(static_cast<size_t>(pref_cnt), pm.rule.max_supp_deg, &pref_elems)) {
        return false;
    }
    void* pref_raw = nullptr;
    if (!layout.alloc_raw(plan ? &pref_raw : nullptr, pref_elems, idx_sz, WH3_PH_ALL)) {
        return false;
    }

    const uint32_t r4_cnt = (pref_cnt < 4u) ? pref_cnt : 4u;
    uint64_t* direct_r4_ptr = nullptr;
    if (r4_cnt > 0u) {
        size_t r4_elems = 0u;
        if (!wh3_checked_mul_sz(static_cast<size_t>(r4_cnt), static_cast<size_t>(pm.k), &r4_elems)) {
            return false;
        }
        if (!layout.alloc(plan ? &direct_r4_ptr : nullptr, r4_elems, WH3_PH_ALL)) {
            return false;
        }
    }

    const bool has_direct_w = (!use_u32 && pm.k <= WH3_DIRECT_W_MAX_K);
    uint64_t* direct_w_ptr  = nullptr;
    if (has_direct_w) {
        size_t w_elems = 0u;
        if (!wh3_checked_mul_sz(static_cast<size_t>(pm.n), static_cast<size_t>(pm.k), &w_elems)) {
            return false;
        }
        if (!layout.alloc(plan ? &direct_w_ptr : nullptr, w_elems, WH3_PH_ALL)) {
            return false;
        }
    }

    const size_t perm_bytes = wh3_align_up_64(static_cast<size_t>(pm.k) * idx_sz);
    size_t plan_ws_bytes    = bud.compile_bytes;
    const size_t persist_min = bud.persistent_sys_bytes + perm_bytes + 512u;
    if (persist_min > plan_ws_bytes) plan_ws_bytes = persist_min;
    if (has_direct_w) {
        const size_t id_solve_need =
            bud.persistent_sys_bytes + perm_bytes +
            wh3_align_up_64(static_cast<size_t>(pm.k) * 64u) +
            wh3_align_up_64(static_cast<size_t>(pm.n) * 64u) +
            bud.worker_stage_bytes + 6144u; // includes <= 4 KiB lut32 slack at K <= 32
        if (id_solve_need > plan_ws_bytes) plan_ws_bytes = id_solve_need;
    } else if (r4_cnt > 0u) {
        const size_t sys_bound = (bud.compacted_sys_bytes > bud.persistent_sys_bytes)
            ? bud.compacted_sys_bytes
            : bud.persistent_sys_bytes;
        size_t adj4_need = 0u;
        if (!wh3_checked_add_sz(sys_bound + perm_bytes + 8192u,
                                compute_adj4_scratch_bytes(pm), &adj4_need)) {
            return false;
        }
        if (adj4_need > plan_ws_bytes) plan_ws_bytes = adj4_need;
    }
    if (!layout.alloc(plan ? &plan->plan_ws : nullptr, plan_ws_bytes, WH3_PH_ALL)) {
        return false;
    }

    if (plan != nullptr) {
        plan->use_u32             = use_u32;
        plan->has_composed_panels = false;
        plan->has_direct_w        = has_direct_w;
        plan->direct_r4_count     = static_cast<uint8_t>(r4_cnt);
        plan->prefix_supp_count   = pref_cnt;
        plan->prefix_supp         = pref_raw;
        plan->direct_w            = direct_w_ptr;
        plan->direct_r4_rows      = direct_r4_ptr;
        plan->plan_ws_bytes       = plan_ws_bytes;
    }
    return true;
}

WirehairV3Result wh3_pc_plan_compile(Wh3EncoderPlanBase* plan,
                                     const WirehairV3Exec* opt_exec) noexcept {
    return plan->use_u32 ? pc_plan_compile_impl<uint32_t>(plan, opt_exec)
                         : pc_plan_compile_impl<uint16_t>(plan, opt_exec);
}

bool wh3_pc_encoder_layout_with_plan(const Wh3EncoderPlanBase& ext_plan,
                                     uint32_t block_bytes,
                                     uint32_t final_block_bytes,
                                     uint32_t max_workers,
                                     Wh3LayoutPlanner& layout,
                                     Wh3EncoderBase* enc,
                                     bool strip_resident) noexcept {
    const Wh3PcParams& pm = ext_plan.pm;
    uint32_t num_u64_lanes = 0u, tail_bytes = 0u;
    wh3_split_sparse_lanes(block_bytes, num_u64_lanes, tail_bytes);
    const uint32_t num_strips_64 = (num_u64_lanes + 7u) / 8u;
    const bool use_direct_w = ext_plan.has_direct_w &&
        (strip_resident || max_workers > 1u || pm.k < 12u || block_bytes < 1024u || ext_plan.prefix_supp_count < pm.k);

    SolverBudget bud{};
    const uint32_t plan_comp_lim = ext_plan.has_composed_panels ? 1024u : 0u;
    if (!compute_solver_budget(pm, pm.k, pm.default_ucap, ext_plan.use_u32, plan_comp_lim, &bud, false)) {
        return false;
    }

    uint8_t  g_wave    = 0u;
    uint32_t nw        = 1u;
    uint32_t supp_cap  = 0u;
    const size_t idx_sz = ext_plan.use_u32 ? sizeof(uint32_t) : sizeof(uint16_t);
    if (strip_resident && !use_direct_w) {
        compute_strip_resident_enc_params(pm, num_u64_lanes, num_strips_64, max_workers, g_wave, nw, supp_cap);
        if (num_strips_64 > 0u) {
            const size_t d_str_b = wh3_align_up_64(static_cast<size_t>(pm.n + 8u) * 64u);
            size_t wave_b = 0u;
            if (!wh3_checked_mul_sz(static_cast<size_t>(nw) * static_cast<size_t>(g_wave + 1u), d_str_b, &wave_b)) {
                return false;
            }
            if (!layout.alloc(enc ? &enc->d_table_64 : nullptr, wave_b, WH3_PH_ALL)) return false;
        } else if (enc != nullptr) {
            enc->d_table_64 = nullptr;
        }
        size_t supp_b = 0u;
        if (!wh3_checked_mul_sz(static_cast<size_t>(supp_cap) * pm.rule.max_supp_deg, idx_sz, &supp_b)) {
            return false;
        }
        if (!layout.alloc_raw(enc ? &enc->supp_scratch : nullptr, supp_b, 1u, WH3_PH_ALL)) return false;
    } else {
        if (enc != nullptr) enc->supp_scratch = nullptr;
        if (!use_direct_w && num_strips_64 > 0u) {
            size_t d_table_bytes = 0u;
            if (!wh3_checked_mul_sz(static_cast<size_t>(num_strips_64),
                                    static_cast<size_t>(pm.n) * 64u, &d_table_bytes)) {
                return false;
            }
            if (!layout.alloc(enc ? &enc->d_table_64 : nullptr, d_table_bytes, WH3_PH_ALL)) return false;
        } else if (enc != nullptr) {
            enc->d_table_64 = nullptr;
        }
    }

    if (tail_bytes > 0u) {
        if (!layout.alloc(enc ? &enc->d_tail : nullptr, pm.n, WH3_PH_ALL)) return false;
    } else if (enc != nullptr) {
        enc->d_tail = nullptr;
    }

    if (use_direct_w && !strip_resident) {
        size_t owned_bytes = 0u;
        if (!wh3_checked_mul_sz(static_cast<size_t>(pm.k), static_cast<size_t>(block_bytes), &owned_bytes)) {
            return false;
        }
        if (!layout.alloc(enc ? &enc->owned_msg : nullptr, owned_bytes, WH3_PH_ALL)) return false;
    } else if (enc != nullptr) {
        enc->owned_msg = nullptr;
    }

    if ((!use_direct_w || strip_resident) && final_block_bytes < block_bytes) {
        if (!layout.alloc(enc ? &enc->padded_last_blk : nullptr, block_bytes, WH3_PH_ALL)) return false;
    } else if (enc != nullptr) {
        enc->padded_last_blk = nullptr;
    }

    if (!layout.alloc(enc ? &enc->src_ptrs : nullptr, pm.k, WH3_PH_ALL)) return false;

    size_t exec_scr_total = 0u;
    size_t per_worker_scr = bud.worker_stage_bytes;
    if (use_direct_w) {
        if (tail_bytes > 0u) {
            exec_scr_total = per_worker_scr;
        }
    } else if (strip_resident) {
        if (num_strips_64 > 0u || tail_bytes > 0u) {
            if (!wh3_checked_mul_sz(static_cast<size_t>(nw), per_worker_scr, &exec_scr_total)) {
                return false;
            }
        }
    } else {
        nw = effective_strip_workers(pm.k, num_strips_64, max_workers, true);
        per_worker_scr += encoder_group_four_extra(pm, block_bytes, num_strips_64, nw);
        if (!wh3_checked_mul_sz(static_cast<size_t>(nw), per_worker_scr, &exec_scr_total)) {
            return false;
        }
    }
    if (exec_scr_total > 0u) {
        if (!layout.alloc(enc ? &enc->exec_scratch : nullptr, exec_scr_total, WH3_PH_ALL)) return false;
    } else if (enc != nullptr) {
        enc->exec_scratch = nullptr;
    }

    if (enc != nullptr) {
        enc->num_u64_lanes           = num_u64_lanes;
        enc->num_strips_64           = num_strips_64;
        enc->tail_bytes              = tail_bytes;
        enc->use_u32                 = ext_plan.use_u32;
        enc->use_direct_w            = use_direct_w;
        enc->strip_resident          = strip_resident;
        enc->wave_strips             = g_wave;
        enc->supp_cap_pkts           = supp_cap;
        enc->borrowed_msg            = nullptr;
        enc->plan_ws                 = nullptr;
        enc->plan_ws_bytes           = 0u;
        enc->exec_scratch_per_worker = (exec_scr_total > 0u) ? per_worker_scr : 0u;
        enc->max_strip_workers       = nw;
        ::new (&enc->emit_scratch_claim) std::atomic<uint32_t>(0u);
    }
    return true;
}

bool wh3_pc_encoder_layout(const Wh3PcParams& pm,
                           uint32_t block_bytes,
                           uint32_t final_block_bytes,
                           uint32_t max_workers,
                           Wh3LayoutPlanner& plan,
                           Wh3EncoderBase* enc,
                           bool strip_resident) noexcept {
    uint32_t num_u64_lanes = 0u, tail_bytes = 0u;
    wh3_split_sparse_lanes(block_bytes, num_u64_lanes, tail_bytes);
    const uint32_t num_strips_64 = (num_u64_lanes + 7u) / 8u;
    const bool use_u32 = wh3_use_u32_indices(pm, 0u);
    const size_t idx_sz_enc = use_u32 ? sizeof(uint32_t) : sizeof(uint16_t);

    if (strip_resident) {
        uint8_t  g_wave   = 0u;
        uint32_t nw_wave  = 1u;
        uint32_t supp_cap = 0u;
        compute_strip_resident_enc_params(pm, num_u64_lanes, num_strips_64, max_workers, g_wave, nw_wave, supp_cap);

        SolverBudget bud{};
        const uint32_t enc_comp_lim =
            (num_strips_64 >= 64u ||
             (num_strips_64 >= 16u && (nw_wave == 1u || pm.k > 256u)))
                ? 1024u : 64u;
        if (!compute_solver_budget(pm, pm.k, pm.default_ucap, use_u32, enc_comp_lim, &bud, (max_workers > 1u))) {
            return false;
        }

        if (tail_bytes > 0u) {
            if (!plan.alloc(enc ? &enc->d_tail : nullptr, pm.n, WH3_PH_ALL)) return false;
        } else if (enc != nullptr) {
            enc->d_tail = nullptr;
        }
        if (final_block_bytes < block_bytes) {
            if (!plan.alloc(enc ? &enc->padded_last_blk : nullptr, block_bytes, WH3_PH_ALL)) return false;
        } else if (enc != nullptr) {
            enc->padded_last_blk = nullptr;
        }
        if (!plan.alloc(enc ? &enc->src_ptrs : nullptr, pm.k, WH3_PH_ALL)) return false;

        // Lifespan-multiplex compile scratch (`WH3_PH_SOLVE_COMP`: `bud.compile_bytes`) against
        // post-compile persistent system + repair support cache + `(G + 1) * nw` Schur strip waves (`WH3_PH_SOLVE_EXEC`)!
        const size_t perm_bytes    = wh3_align_up_64(static_cast<size_t>(pm.k) * idx_sz_enc);
        const size_t persist_sys_b = wh3_align_up_64(bud.persistent_sys_bytes + perm_bytes + 65536u + 256u);
        size_t supp_b = 0u, wave_b = 0u, exec_scr_total = 0u;
        if (!wh3_checked_mul_sz(static_cast<size_t>(supp_cap) * pm.rule.max_supp_deg, idx_sz_enc, &supp_b) ||
            !wh3_checked_align_up_64(supp_b, &supp_b)) {
            return false;
        }
        if (num_strips_64 > 0u) {
            const size_t d_str_b = wh3_align_up_64(static_cast<size_t>(pm.n + 8u) * 64u);
            if (!wh3_checked_mul_sz(static_cast<size_t>(nw_wave) * static_cast<size_t>(g_wave + 1u), d_str_b, &wave_b)) {
                return false;
            }
        }
        const size_t per_worker_scr = bud.worker_stage_bytes;
        if (num_strips_64 > 0u || tail_bytes > 0u) {
            if (!wh3_checked_mul_sz(static_cast<size_t>(nw_wave), per_worker_scr, &exec_scr_total)) {
                return false;
            }
        }

        size_t exec_union_b = persist_sys_b;
        if (!wh3_checked_add_sz(exec_union_b, supp_b, &exec_union_b) ||
            !wh3_checked_add_sz(exec_union_b, wave_b, &exec_union_b) ||
            !wh3_checked_add_sz(exec_union_b, exec_scr_total, &exec_union_b)) {
            return false;
        }
        const size_t union_b = (bud.compile_bytes > exec_union_b) ? bud.compile_bytes : exec_union_b;
        uint8_t* union_base = nullptr;
        if (!plan.alloc(enc ? &union_base : nullptr, union_b, WH3_PH_SOLVE_COMP | WH3_PH_SOLVE_EXEC)) return false;

        if (enc != nullptr) {
            enc->plan_ws                 = union_base;
            enc->plan_ws_bytes           = union_b;
            enc->supp_scratch            = union_base + persist_sys_b;
            enc->d_table_64              = (wave_b > 0u) ? (union_base + persist_sys_b + supp_b) : nullptr;
            enc->exec_scratch            = (exec_scr_total > 0u) ? (union_base + persist_sys_b + supp_b + wave_b) : nullptr;
            enc->exec_scratch_per_worker = (exec_scr_total > 0u) ? per_worker_scr : 0u;
            enc->max_strip_workers       = nw_wave;
            enc->num_u64_lanes           = num_u64_lanes;
            enc->num_strips_64           = num_strips_64;
            enc->tail_bytes              = tail_bytes;
            enc->use_u32                 = use_u32;
            enc->use_direct_w            = false;
            enc->strip_resident          = true;
            enc->wave_strips             = g_wave;
            enc->supp_cap_pkts           = supp_cap;
            enc->direct_w_fn             = nullptr;
            enc->ext_plan                = nullptr;
            enc->owned_msg               = nullptr;
            enc->borrowed_msg            = nullptr;
            ::new (&enc->emit_scratch_claim) std::atomic<uint32_t>(0u);
        }
        return true;
    }

    const uint32_t nw = effective_strip_workers(pm.k, num_strips_64, max_workers, true);

    SolverBudget bud{};
    const uint32_t enc_comp_lim =
        (num_strips_64 >= 64u ||
         (num_strips_64 >= 16u && (nw == 1u || pm.k > 256u)))
            ? 1024u : 64u;
    if (!compute_solver_budget(pm, pm.k, pm.default_ucap, use_u32, enc_comp_lim, &bud, (nw > 1u))) return false;

    size_t d_table_bytes = 0u;
    if (!wh3_checked_mul_sz(static_cast<size_t>(num_strips_64),
                            static_cast<size_t>(pm.n) * 64u, &d_table_bytes)) {
        return false;
    }

    if (num_strips_64 > 0u) {
        if (!plan.alloc(enc ? &enc->d_table_64 : nullptr, d_table_bytes, WH3_PH_ALL)) return false;
    } else if (enc != nullptr) {
        enc->d_table_64 = nullptr;
    }

    if (tail_bytes > 0u) {
        if (!plan.alloc(enc ? &enc->d_tail : nullptr, pm.n, WH3_PH_ALL)) return false;
    } else if (enc != nullptr) {
        enc->d_tail = nullptr;
    }

    if (final_block_bytes < block_bytes) {
        if (!plan.alloc(enc ? &enc->padded_last_blk : nullptr, block_bytes, WH3_PH_ALL)) return false;
    } else if (enc != nullptr) {
        enc->padded_last_blk = nullptr;
    }

    // plan_ws holds compile_bytes during encoder_init, and persistent_sys_bytes + pkt_row_perm + src_ptrs[K] during encoder init!
    const size_t perm_bytes = wh3_align_up_64(static_cast<size_t>(pm.k) * idx_sz_enc);
    const size_t ptrs_b_enc = wh3_align_up_64(static_cast<size_t>(pm.k) * sizeof(const uint8_t*));
    const size_t encode_sys_need = bud.persistent_sys_bytes + perm_bytes + ptrs_b_enc;
    const uint32_t prefix_pkts = (pm.k < 4096u) ? pm.k : 4096u;
    const size_t prefix_cache_need =
        bud.persistent_sys_bytes + ptrs_b_enc +
        wh3_align_up_64(sizeof(RepairSuppPrefixHdr) +
                        static_cast<size_t>(prefix_pkts) * pm.rule.max_supp_deg * idx_sz_enc) + 256u;
    size_t plan_ws_bytes = (bud.compile_bytes > encode_sys_need) ? bud.compile_bytes : encode_sys_need;
    if (prefix_cache_need > plan_ws_bytes) plan_ws_bytes = prefix_cache_need;
    if (!plan.alloc(enc ? &enc->plan_ws : nullptr, plan_ws_bytes, WH3_PH_ALL)) return false;

    const size_t per_worker_scr = bud.worker_stage_bytes + encoder_group_four_extra(pm, block_bytes, num_strips_64, nw);
    size_t exec_scr_total = 0u;
    if (!wh3_checked_mul_sz(static_cast<size_t>(nw), per_worker_scr, &exec_scr_total)) return false;
    if (!plan.alloc(enc ? &enc->exec_scratch : nullptr, exec_scr_total, WH3_PH_ALL)) return false;

    if (enc != nullptr) {
        enc->num_u64_lanes           = num_u64_lanes;
        enc->num_strips_64           = num_strips_64;
        enc->tail_bytes              = tail_bytes;
        enc->use_u32                 = use_u32;
        enc->use_direct_w            = false;
        enc->strip_resident          = false;
        enc->wave_strips             = 0u;
        enc->supp_cap_pkts           = 0u;
        enc->direct_w_fn             = nullptr;
        enc->ext_plan                = nullptr;
        enc->owned_msg               = nullptr;
        enc->borrowed_msg            = nullptr;
        enc->src_ptrs                = nullptr;
        enc->supp_scratch            = nullptr;
        enc->plan_ws_bytes           = plan_ws_bytes;
        enc->exec_scratch_per_worker = per_worker_scr;
        enc->max_strip_workers       = nw;
        ::new (&enc->emit_scratch_claim) std::atomic<uint32_t>(0u);
    }
    return true;
}

WirehairV3Result wh3_pc_encoder_compile_plan(Wh3EncoderBase* enc) noexcept {
    return enc->use_u32 ? pc_encoder_compile_plan_impl<uint32_t>(enc)
                        : pc_encoder_compile_plan_impl<uint16_t>(enc);
}

WirehairV3Result wh3_pc_encoder_encode(Wh3EncoderBase* enc, const uint8_t* message) noexcept {
    return enc->use_u32 ? pc_encoder_encode_impl<uint32_t>(enc, message)
                        : pc_encoder_encode_impl<uint16_t>(enc, message);
}

void wh3_pc_encoder_scrub_temp_ptrs(Wh3EncoderBase* enc) noexcept {
    if (enc == nullptr) return;
    enc->borrowed_msg = nullptr;
    if (enc->src_ptrs != nullptr) {
        std::memset(enc->src_ptrs, 0, static_cast<size_t>(enc->K) * sizeof(const uint8_t*));
    } else if (enc->plan_ws != nullptr && enc->K > 0u) {
        const size_t ptrs_bytes = wh3_align_up_64(static_cast<size_t>(enc->K) * sizeof(const uint8_t*));
        const size_t plan_cap64 = enc->plan_ws_bytes & ~size_t{63u};
        if (plan_cap64 >= ptrs_bytes) {
            std::memset(enc->plan_ws + (plan_cap64 - ptrs_bytes), 0, ptrs_bytes);
        }
    }
}

WirehairV3Result wh3_pc_encoder_emit_single(const Wh3EncoderBase* enc,
                                            uint32_t packet_id,
                                            uint8_t* out,
                                            uint32_t out_bytes) noexcept {
    return enc->use_u32 ? pc_encoder_emit_single_impl<uint32_t>(enc, packet_id, out, out_bytes)
                        : pc_encoder_emit_single_impl<uint16_t>(enc, packet_id, out, out_bytes);
}

WirehairV3Result wh3_pc_encoder_emit(const Wh3EncoderBase* enc,
                                                  RepairIds repair_ids,
                                                  RepairOutput repairs_out,
                                                  uint32_t count) noexcept {
    return enc->use_u32 ? pc_encoder_emit_batch_impl<uint32_t>(enc, repair_ids, repairs_out, count)
                        : pc_encoder_emit_batch_impl<uint16_t>(enc, repair_ids, repairs_out, count);
}

bool wh3_pc_decoder_layout(const Wh3PcParams& pm,
                           uint32_t block_bytes,
                           uint32_t max_extra_repairs,
                           uint32_t max_workers,
                           uint32_t isa_id,
                           Wh3LayoutPlanner& plan,
                           Wh3DecoderBase* dec) noexcept {
    uint32_t num_u64_lanes = 0u, tail_bytes = 0u;
    wh3_split_sparse_lanes(block_bytes, num_u64_lanes, tail_bytes);
    const uint32_t num_strips_64 = (num_u64_lanes + 7u) / 8u;
    const bool use_u32           = wh3_use_u32_indices(pm, max_extra_repairs);
    const uint32_t max_pkts      = pm.k + max_extra_repairs;
    const uint32_t nw            = effective_strip_workers(pm.k, num_strips_64, max_workers, false);
    const bool is_1t             = (max_workers <= 1u);

    SolverBudget bud{};
    if (!compute_solver_budget(pm, max_pkts, pm.default_ucap, use_u32, ((num_strips_64 >= 6u) ? 256u : 64u), &bud)) return false;

    const size_t input_size = use_slot_inputs(pm.k, block_bytes, is_1t) ? sizeof(uint16_t) : sizeof(const uint8_t*);
    const size_t input_ptrs_b = (is_1t && max_pkts <= kStackInputPtrsCap)
        ? 0u
        : wh3_align_up_64(static_cast<size_t>(max_pkts) * input_size);
    const uint32_t miss_cap = pm.k;
    size_t miss_cache_b = 0u;
    if (miss_cap > 0u) {
        if (use_u32) {
            miss_cache_b = wh3_align_up_64(static_cast<size_t>(miss_cap) * sizeof(PackedEmit5));
        } else if (!is_1t || block_bytes >= 8192u) {
            const size_t stack_miss_b = is_1t
                ? ((max_pkts <= kStackInputPtrsCap) ? 4352u : 12288u)
                : 0u;
            const bool ids_on_stack = (stack_miss_b >= static_cast<size_t>(miss_cap) * sizeof(uint32_t));
            miss_cache_b = wh3_align_up_64(static_cast<size_t>(miss_cap) * pm.rule.max_supp_deg * sizeof(uint16_t)) +
                           (ids_on_stack ? 0u : wh3_align_up_64(static_cast<size_t>(miss_cap) * sizeof(uint32_t)));
        } else if (max_pkts <= kStackInputPtrsCap) {
            // 1T `K <= 1,024` (`miss_cap * 4 <= 4,224 B <= 8,704 B` `ids32_on_stack`): budget 1-shot flat `u16_hi`!
            miss_cache_b = wh3_align_up_64(static_cast<size_t>(miss_cap) * pm.rule.max_supp_deg * sizeof(uint16_t));
        } else if (pm.rule.max_supp_deg == 5u && pm.n <= 8192u) {
            // P2A-P1-12: Enable `PackedEmit5_13` across all `deg == 5u && pm.n <= 8,192`!
            const uint32_t lo13_cap = (pm.h <= 32u) ? kStackMiss13LoCap32 : kStackMiss13LoCap48;
            miss_cache_b = (miss_cap > lo13_cap)
                ? wh3_align_up_64(static_cast<size_t>(miss_cap - lo13_cap) * sizeof(uint64_t))
                : 0u;
        } else if (pm.rule.max_supp_deg == 5u && pm.n <= 16384u) {
            miss_cache_b = ((miss_cap > kStackMiss14LoCap)
                                ? wh3_align_up_64(static_cast<size_t>(miss_cap - kStackMiss14LoCap) * sizeof(uint64_t))
                                : 0u) +
                           wh3_align_up_64(static_cast<size_t>(miss_cap));
        } else {
            const uint32_t stack_pkts = kStackMissU16Elems1T / pm.rule.max_supp_deg;
            const size_t arena_pkts = (miss_cap > stack_pkts) ? (static_cast<size_t>(miss_cap) - stack_pkts) : 0u;
            miss_cache_b = (arena_pkts > 0u)
                ? wh3_align_up_64(arena_pkts * pm.rule.max_supp_deg * sizeof(uint16_t))
                : 0u;
            if (pm.k > 8192u) {
                miss_cache_b += wh3_align_up_64(static_cast<size_t>(miss_cap) * sizeof(uint16_t));
            }
        }
    }

    const uint32_t dec_strip_grp = choose_decoder_strip_group(
        pm.k, num_strips_64, nw, (bud.decoder_w_buf_bytes == 0u));
    const size_t stage_ptrs_b    = (dec_strip_grp == 4u)
        ? wh3_align_up_64(static_cast<size_t>(max_pkts) * sizeof(const uint8_t*))
        : 0u;
    const size_t grp_extra_b     = static_cast<size_t>(dec_strip_grp - 1u) * bud.decoder_d_stripe_bytes +
                                   group_bucket_bytes(dec_strip_grp, (pm.tag_m * 3u + 7u) / 8u);
    const size_t dec_worker_1t_b = ((is_1t && max_pkts > kStackInputPtrsCap)
        ? (bud.decoder_worker_full_bytes - bud.ab_buf_bytes)
        : bud.decoder_worker_full_bytes) + grp_extra_b;
    size_t workers_b = 0u;
    if (is_1t) {
        workers_b = dec_worker_1t_b;
    } else if (!wh3_checked_mul_sz(static_cast<size_t>(nw), bud.decoder_worker_full_bytes + grp_extra_b, &workers_b)) {
        return false;
    }
    if (!wh3_checked_add_sz(workers_b, stage_ptrs_b, &workers_b)) {
        return false;
    }
    {
        L3DecoderSlabParams l3p{};
        if (!compute_l3_slab_params(
                pm, block_bytes, num_strips_64, max_workers, isa_id, dec_strip_grp,
                bud.decoder_d_stripe_bytes, bud.decoder_w_buf_bytes,
                bud.shared_bytes, bud.ab_buf_bytes, &l3p)) {
            return false;
        }
        if (l3p.slab_strips >= 2u && l3p.total_bytes > workers_b) {
            workers_b = l3p.total_bytes;
        }
    }

    const size_t idx_sz = use_u32 ? sizeof(uint32_t) : sizeof(uint16_t);
    const size_t c2s_b  = wh3_align_up_64(static_cast<size_t>(pm.n) * idx_sz);

    // Prevalidate workspace (`WH3_PH_SOLVE_PREVAL`, disjoint from `rx_ids` / `rx_slots`):
    const bool preval_small_ptrs      = (is_1t && max_pkts <= kStackInputPtrsCap);
    const bool preval_shared_on_stack = (!use_u32) && !preval_small_ptrs &&
                                        (pm.h <= 48u && pm.n <= 9216u && bud.shared_bytes <= 18432u);
    const bool preval_c2s_on_stack    = (!use_u32) && !preval_shared_on_stack &&
                                        (preval_small_ptrs ? (pm.n <= 1280u) : (pm.n <= 8192u));
    const Wh3PrevalStackMode preval_mode = preval_small_ptrs
        ? Wh3Preval_SmallPtrs
        : (preval_shared_on_stack
            ? Wh3Preval_Shared
            : (preval_c2s_on_stack ? Wh3Preval_C2S : Wh3Preval_Arena));
    const size_t preval_c2s_arena     = preval_shared_on_stack ? c2s_b : (preval_c2s_on_stack ? 0u : c2s_b);
    const size_t preval_worker_b      = bud.decoder_worker_full_bytes - bud.ab_buf_bytes -
                                        (preval_shared_on_stack ? bud.shared_bytes : 0u);
    size_t preval_ws_bytes = bud.compacted_sys_bytes;
    if (!wh3_checked_add_sz(preval_ws_bytes, preval_c2s_arena, &preval_ws_bytes) ||
        !wh3_checked_add_sz(preval_ws_bytes, input_ptrs_b, &preval_ws_bytes) ||
        !wh3_checked_add_sz(preval_ws_bytes, preval_worker_b, &preval_ws_bytes) ||
        !wh3_checked_add_sz(preval_ws_bytes, 256u, &preval_ws_bytes)) {
        return false;
    }
    // Also ensure `preval_ws_bytes` holds `persistent_sys_bytes + pre-compaction c2s` (0 when staged in `stack_shared` or `stack_c2s`)!
    const size_t preval_pre_c2s = (preval_shared_on_stack || preval_c2s_on_stack) ? 0u : c2s_b;
    size_t preval_pre_compact = bud.persistent_sys_bytes;
    if (!wh3_checked_add_sz(preval_pre_compact, preval_pre_c2s, &preval_pre_compact) ||
        !wh3_checked_add_sz(preval_pre_compact, 256u, &preval_pre_compact)) {
        return false;
    }
    if (preval_pre_compact > preval_ws_bytes) preval_ws_bytes = preval_pre_compact;

    // Phase-4 execution workspace (`WH3_PH_SOLVE_EXEC`):
    // Also ensure `c2s_low` save (`persistent_sys_bytes + c2s_b` and `compacted_sys_bytes + input_ptrs_b + c2s_b + miss_cache_b`) fits!
    size_t c2s_remap_peak = bud.compacted_sys_bytes;
    if (!wh3_checked_add_sz(c2s_remap_peak, input_ptrs_b, &c2s_remap_peak) ||
        !wh3_checked_add_sz(c2s_remap_peak, c2s_b, &c2s_remap_peak) ||
        !wh3_checked_add_sz(c2s_remap_peak, miss_cache_b, &c2s_remap_peak) ||
        !wh3_checked_add_sz(c2s_remap_peak, 256u, &c2s_remap_peak)) {
        return false;
    }
    size_t pre_compact_need = bud.persistent_sys_bytes;
    if (!wh3_checked_add_sz(pre_compact_need, c2s_b, &pre_compact_need) ||
        !wh3_checked_add_sz(pre_compact_need, 256u, &pre_compact_need)) {
        return false;
    }

    size_t phase4_need = bud.compacted_sys_bytes;
    if (!wh3_checked_add_sz(phase4_need, input_ptrs_b, &phase4_need) ||
        !wh3_checked_add_sz(phase4_need, miss_cache_b, &phase4_need) ||
        !wh3_checked_add_sz(phase4_need, workers_b, &phase4_need) ||
        !wh3_checked_add_sz(phase4_need, 256u, &phase4_need)) {
        return false;
    }

    const size_t comp_ws_bytes = bud.compile_bytes;
    size_t exec_ws_bytes = (phase4_need > comp_ws_bytes) ? phase4_need : comp_ws_bytes;
    if (preval_ws_bytes > exec_ws_bytes)  exec_ws_bytes = preval_ws_bytes;
    if (c2s_remap_peak > exec_ws_bytes)   exec_ws_bytes = c2s_remap_peak;
    if (pre_compact_need > exec_ws_bytes) exec_ws_bytes = pre_compact_need;

    // These aligned tails replace the two large automatic arrays. The same
    // memory can be used by compilation, prevalidation and execution in turn.
    const size_t pre_scratch = preval_small_ptrs ? 17152u :
        (preval_shared_on_stack ? ((pm.h <= 32u ? 4096u : 6144u) + 18432u)
                                : (preval_c2s_on_stack ? 22528u : 6144u));
    const size_t exec_scratch = !is_1t ? 0u :
        (preval_small_ptrs ? 4352u : (use_u32 ? 6144u : 22528u));

    // The small solve builds its pointer array before execution can reclaim
    // rx_slots. Keep it outside the phase union on both 32- and 64-bit hosts.
    if (preval_small_ptrs &&
        !plan.alloc(dec ? &dec->small_inputs : nullptr, 8448u, WH3_PH_ALL)) return false;
    if (!plan.alloc(dec ? &dec->comp_ws : nullptr, comp_ws_bytes, WH3_PH_SOLVE_COMP)) return false;
    if (!plan.alloc(dec ? &dec->preval_ws : nullptr, preval_ws_bytes + pre_scratch, WH3_PH_SOLVE_PREVAL)) return false;
    if (!plan.alloc(dec ? &dec->exec_ws : nullptr, exec_ws_bytes + exec_scratch, WH3_PH_SOLVE_EXEC)) return false;

    if (dec != nullptr) {
        if (dec->comp_ws != dec->exec_ws || dec->comp_ws != dec->preval_ws) return false;
        dec->use_u32           = use_u32;
        dec->preval_stack_mode = static_cast<uint8_t>(preval_mode);
        dec->comp_ws_bytes     = comp_ws_bytes;
        dec->preval_ws_bytes   = preval_ws_bytes;
        dec->exec_ws_bytes     = exec_ws_bytes;
        dec->max_strip_workers = nw;
    }
    return true;
}

WirehairV3Result wh3_pc_decoder_compile(Wh3DecoderBase* dec,
                                        void** out_compiled_sys,
                                        size_t* out_arena_used,
                                        bool* out_requires_prevalidate) noexcept {
    return dec->use_u32
        ? pc_decoder_compile_impl<uint32_t>(dec, out_compiled_sys, out_arena_used, out_requires_prevalidate)
        : pc_decoder_compile_impl<uint16_t>(dec, out_compiled_sys, out_arena_used, out_requires_prevalidate);
}

WirehairV3Result wh3_pc_decoder_prevalidate(Wh3DecoderBase* dec,
                                            void* compiled_sys,
                                            size_t arena_used) noexcept {
    return dec->use_u32
        ? pc_decoder_prevalidate_impl<uint32_t>(dec, static_cast<CompiledSystemT<uint32_t>*>(compiled_sys), arena_used)
        : pc_decoder_prevalidate_impl<uint16_t>(dec, static_cast<CompiledSystemT<uint16_t>*>(compiled_sys), arena_used);
}

WirehairV3Result wh3_pc_decoder_execute(Wh3DecoderBase* dec,
                                        void* compiled_sys,
                                        size_t arena_used) noexcept {
    return dec->use_u32
        ? pc_decoder_execute_impl<uint32_t>(dec, static_cast<CompiledSystemT<uint32_t>*>(compiled_sys), arena_used)
        : pc_decoder_execute_impl<uint16_t>(dec, static_cast<CompiledSystemT<uint16_t>*>(compiled_sys), arena_used);
}


namespace {

inline bool invert_r4_gf64(uint32_t m, const uint64_t* A, uint64_t* A_inv) noexcept {
    if (m == 1u) {
        if (A[0] == 0ULL) return false;
        A_inv[0] = gf64_inv_egcd_scalar(A[0]);
        return true;
    }
    uint64_t aug[4][8]{};
    for (uint32_t r = 0u; r < m; ++r) {
        for (uint32_t c = 0u; c < m; ++c) aug[r][c] = A[r * m + c];
        aug[r][m + r] = 1ULL;
    }
    for (uint32_t col = 0u; col < m; ++col) {
        uint32_t piv = col;
        while (piv < m && aug[piv][col] == 0ULL) ++piv;
        if (piv == m) return false;
        if (piv != col) {
            for (uint32_t c = 0u; c < 2u * m; ++c) {
                const uint64_t tmp = aug[col][c];
                aug[col][c]        = aug[piv][c];
                aug[piv][c]        = tmp;
            }
        }
        const uint64_t inv_p = gf64_inv_egcd_scalar(aug[col][col]);
        for (uint32_t c = col; c < 2u * m; ++c) {
            aug[col][c] = gf64_mul_reg(aug[col][c], inv_p);
        }
        for (uint32_t r = 0u; r < m; ++r) {
            if (r == col || aug[r][col] == 0ULL) continue;
            const uint64_t f = aug[r][col];
            for (uint32_t c = col; c < 2u * m; ++c) {
                aug[r][c] ^= gf64_mul_reg(f, aug[col][c]);
            }
        }
    }
    for (uint32_t r = 0u; r < m; ++r) {
        for (uint32_t c = 0u; c < m; ++c) {
            A_inv[r * m + c] = aug[r][m + c];
        }
    }
    return true;
}

inline void compute_r4_row_slice_generic(const Wh3DecoderBase* dec,
                                         Wh3EmitDirectWFn direct_w_fn,
                                         const uint64_t* comp_coeffs,
                                         const uint32_t* comp_mul_idx,
                                         uint32_t n_mul,
                                         const uint32_t* comp_unit_idx,
                                         uint32_t n_unit,
                                         const uint8_t* const* base_in_ptrs,
                                         const uint8_t** work_ptrs,
                                         size_t lane_beg,
                                         size_t lane_end,
                                         uint8_t* dst_base,
                                         size_t dst_lane_origin = 0u) noexcept {
    if (lane_beg >= lane_end) return;
    constexpr size_t kTileLanes = 256u; // 2 KiB per tile -> sequential L1D/sTLB streaming
    const Wh3KernelTable& kt    = *dec->kernels;
    for (size_t lb = lane_beg; lb < lane_end; lb += kTileLanes) {
        const size_t cnt  = (lane_end - lb < kTileLanes) ? (lane_end - lb) : kTileLanes;
        const size_t boff = lb * 8u;
        const size_t doff = (lb - dst_lane_origin) * 8u;
        const size_t blen = cnt * 8u;
        uint8_t* out      = dst_base + doff;
        if (n_mul > 0u) {
            for (uint32_t t = 0u; t < n_mul; ++t) {
                work_ptrs[t] = base_in_ptrs[comp_mul_idx[t]] + boff;
            }
            if (n_mul == 1u && (cnt & 7u) == 0u) {
                for (size_t s = 0u; s < blen; s += 64u) {
                    kt.gf64_mul_64(out + s, work_ptrs[0] + s, comp_coeffs[0]);
                }
            } else {
                direct_w_fn(comp_coeffs, work_ptrs, n_mul, cnt, out);
            }
            for (uint32_t u = 0u; u < n_unit; ++u) {
                kt.xor_row(out, base_in_ptrs[comp_unit_idx[u]] + boff, blen);
            }
        } else if (n_unit > 0u) {
            std::memcpy(out, base_in_ptrs[comp_unit_idx[0]] + boff, blen);
            for (uint32_t u = 1u; u < n_unit; ++u) {
                kt.xor_row(out, base_in_ptrs[comp_unit_idx[u]] + boff, blen);
            }
        } else {
            std::memset(out, 0, blen);
        }
    }
}

} // namespace

WirehairV3Result wh3_pc_try_direct_r4_decode(Wh3DecoderBase* dec, bool* out_handled) noexcept {
    *out_handled = false;
    const Wh3EncoderPlanBase* plan = dec->ext_plan;
    if (plan == nullptr || plan->direct_r4_rows == nullptr || plan->direct_r4_count == 0u) {
        return WirehairV3_NeedMore;
    }

    const uint32_t K  = dec->K;
    const uint32_t S  = dec->block_bytes;
    const uint32_t m  = K - dec->sys_received_count;
    const uint32_t nw = (dec->exec.parallel_for != nullptr && dec->exec.max_workers > 1u)
        ? static_cast<uint32_t>(dec->exec.max_workers)
        : 1u;
    const uint32_t m_cap = (S <= 16384u || nw >= 4u || K <= 256u || K >= 8192u) ? 4u : 2u;
    const Wh3EmitDirectWFn direct_w_fn       = select_wh3_direct_w_emitter(dec->kernels->isa_id);
    const Wh3DirectR4DotFn direct_r4_dot_fn  = select_wh3_direct_r4_dot(dec->kernels->isa_id);

    if (m == 0u || m > m_cap || m > plan->direct_r4_count ||
        dec->committed_count != K || (S & 7u) != 0u ||
        dec->displaced_count != 0u || dec->reserved_sys_count != 0u ||
        direct_w_fn == nullptr) {
        return WirehairV3_NeedMore;
    }

    // 1. Extract the m received repair offsets & extra-slot pointers (read rx_ids/rx_slots BEFORE using exec_ws!)
    uint32_t       rep_offs[4];
    const uint8_t* rep_ptrs[4];
    uint32_t n_rep = 0u;
    for (uint32_t r = 0u; r < K; ++r) {
        const uint32_t pid = dec->rx_ids[r];
        if (pid >= K) {
            const uint32_t roff = pid - K;
            if (roff >= plan->direct_r4_count || n_rep >= m) {
                return WirehairV3_NeedMore;
            }
            const uint32_t sl = dec->get_rx_slot(r);
            if (sl < K) return WirehairV3_NeedMore;
            rep_offs[n_rep] = roff;
            rep_ptrs[n_rep] = dec->extra_blocks + static_cast<size_t>(sl - K) * S;
            ++n_rep;
        }
    }
    if (n_rep != m) return WirehairV3_NeedMore;

    // 2. Scan sys_received_bits to extract the m missing source indices miss[0..m-1]
    uint32_t miss[4];
    uint32_t n_miss = 0u;
    const uint32_t sys_words = (K + 63u) / 64u;
    for (uint32_t w = 0u; w < sys_words && n_miss < m; ++w) {
        const uint64_t valid_mask = (w + 1u == sys_words && (K & 63u) != 0u)
            ? ((uint64_t{1u} << (K & 63u)) - 1ULL)
            : ~uint64_t{0u};
        uint64_t inv_bits = (~dec->sys_received_bits[w]) & valid_mask;
        while (inv_bits != 0ULL) {
            const uint32_t bit = wh3_ctz64(inv_bits);
            inv_bits &= (inv_bits - 1ULL);
            if (n_miss < 4u) miss[n_miss++] = (w << 6u) + bit;
        }
    }
    if (n_miss != m) return WirehairV3_NeedMore;

    // 3. Invert m x m (1 <= m <= 4) submatrix M over GF(2^64) BEFORE touching any scratch or output memory!
    uint64_t M[16], M_inv[16];
    for (uint32_t a = 0u; a < m; ++a) {
        const uint64_t* arow = plan->direct_r4_rows + static_cast<size_t>(rep_offs[a]) * K;
        for (uint32_t b = 0u; b < m; ++b) {
            M[a * m + b] = arow[miss[b]];
        }
    }
    if (!invert_r4_gf64(m, M, M_inv)) {
        return WirehairV3_NeedMore; // Singular submatrix -> seamless fallback!
    }

    // 4. Carve scratch strictly from preval_ws (disjoint from rx_ids/rx_slots!) or exec_ws (0 heap allocs!)
    const bool has_fast_dot = (direct_r4_dot_fn != nullptr);
    const size_t ptrs_b     = wh3_align_up_64(static_cast<size_t>(K) * sizeof(const uint8_t*));
    const size_t beta_b     = wh3_align_up_64(static_cast<size_t>(m) * K * sizeof(uint64_t));
    const size_t tail_chk_b = (dec->final_block_bytes < S && miss[m - 1u] + 1u == K) ? 2048u : 0u;
    const size_t gen_meta_b = has_fast_dot
        ? ((tail_chk_b > 0u) ? (wh3_align_up_64(static_cast<size_t>(K) * sizeof(uint64_t)) +
                                2u * wh3_align_up_64(static_cast<size_t>(K) * sizeof(uint32_t)) + ptrs_b)
                             : 0u)
        : (wh3_align_up_64(static_cast<size_t>(K) * sizeof(uint64_t)) +
           2u * wh3_align_up_64(static_cast<size_t>(K) * sizeof(uint32_t)) + ptrs_b);
    const size_t base_need  = ptrs_b + beta_b + tail_chk_b + gen_meta_b;

    // Prefer whichever of preval_ws / exec_ws is larger (rx_ids/rx_slots are no longer read once we commit to handle!).
    // Note: if preval_ws holds base_need + 32 KiB * nw, use preval_ws; otherwise use exec_ws when larger!
    const bool use_exec_ws = (dec->exec_ws_bytes > dec->preval_ws_bytes);
    uint8_t* scr_base      = use_exec_ws ? dec->exec_ws : dec->preval_ws;
    const size_t scr_cap   = use_exec_ws ? dec->exec_ws_bytes : dec->preval_ws_bytes;
    if (scr_base == nullptr || scr_cap < base_need) {
        return WirehairV3_NeedMore;
    }

    auto* in_ptrs     = reinterpret_cast<const uint8_t**>(scr_base);
    auto* beta        = reinterpret_cast<uint64_t*>(scr_base + ptrs_b);
    uint8_t* tail_buf = scr_base + ptrs_b + beta_b;
    uint8_t* meta_ptr = tail_buf + tail_chk_b;
    uint8_t* rem_base = scr_base + base_need;
    size_t   rem_cap  = scr_cap - base_need;

    // 5. Compute m x K beta = M_inv * alpha across all 10 ISAs, then place M_inv at miss[0..m-1]!
#if !WH3_IS_BIG_ENDIAN
    for (uint32_t a = 0u; a < m; ++a) {
        uint64_t* brow = beta + static_cast<size_t>(a) * K;
        uint64_t gt1_c[4];
        const uint8_t* gt1_p[4];
        const uint8_t* eq1_p[4];
        uint32_t n_gt1 = 0u, n_eq1 = 0u;
        for (uint32_t c = 0u; c < m; ++c) {
            const uint64_t v = M_inv[a * m + c];
            if (v == 0ULL) continue;
            const auto* rbytes = reinterpret_cast<const uint8_t*>(
                plan->direct_r4_rows + static_cast<size_t>(rep_offs[c]) * K);
            if (v == 1ULL) {
                eq1_p[n_eq1++] = rbytes;
            } else {
                gt1_c[n_gt1] = v;
                gt1_p[n_gt1] = rbytes;
                ++n_gt1;
            }
        }
        const size_t row_bytes = static_cast<size_t>(K) * sizeof(uint64_t);
        if (n_gt1 > 0u) {
            direct_w_fn(gt1_c, gt1_p, n_gt1, K, reinterpret_cast<uint8_t*>(brow));
            for (uint32_t u = 0u; u < n_eq1; ++u) {
                dec->kernels->xor_row(reinterpret_cast<uint8_t*>(brow), eq1_p[u], row_bytes);
            }
        } else if (n_eq1 > 0u) {
            std::memcpy(brow, eq1_p[0], row_bytes);
            for (uint32_t u = 1u; u < n_eq1; ++u) {
                dec->kernels->xor_row(reinterpret_cast<uint8_t*>(brow), eq1_p[u], row_bytes);
            }
        } else {
            std::memset(brow, 0, row_bytes);
        }
    }
#else
    for (uint32_t a = 0u; a < m; ++a) {
        uint64_t* brow = beta + static_cast<size_t>(a) * K;
        for (uint32_t j = 0u; j < K; ++j) {
            uint64_t acc = 0ULL;
            for (uint32_t c = 0u; c < m; ++c) {
                acc ^= gf64_mul_reg(M_inv[a * m + c],
                                    plan->direct_r4_rows[static_cast<size_t>(rep_offs[c]) * K + j]);
            }
            brow[j] = acc;
        }
    }
#endif

    for (uint32_t a = 0u; a < m; ++a) {
        for (uint32_t b = 0u; b < m; ++b) {
            beta[static_cast<size_t>(a) * K + miss[b]] = M_inv[a * m + b];
        }
    }

    for (uint32_t j = 0u; j < K; ++j) {
        in_ptrs[j] = dec->output_blocks + static_cast<size_t>(j) * S;
    }
    for (uint32_t b = 0u; b < m; ++b) {
        in_ptrs[miss[b]] = rep_ptrs[b];
    }

    // 6. Atomic zero-tail integrity preflight BEFORE mutating 1 byte of dec->output_blocks!
    if (tail_chk_b > 0u) {
        const uint64_t* last_beta = beta + static_cast<size_t>(m - 1u) * K;
        auto* comp_c   = reinterpret_cast<uint64_t*>(meta_ptr);
        auto* comp_mi  = reinterpret_cast<uint32_t*>(meta_ptr + wh3_align_up_64(static_cast<size_t>(K) * sizeof(uint64_t)));
        auto* comp_ui  = reinterpret_cast<uint32_t*>(reinterpret_cast<uint8_t*>(comp_mi) + wh3_align_up_64(static_cast<size_t>(K) * sizeof(uint32_t)));
        auto* work_p   = reinterpret_cast<const uint8_t**>(reinterpret_cast<uint8_t*>(comp_ui) + wh3_align_up_64(static_cast<size_t>(K) * sizeof(uint32_t)));
        uint32_t n_mul = 0u, n_unit = 0u;
        for (uint32_t j = 0u; j < K; ++j) {
            const uint64_t c = last_beta[j];
            if (c > 1ULL) {
                comp_c[n_mul]    = c;
                comp_mi[n_mul++] = j;
            } else if (c == 1ULL) {
                comp_ui[n_unit++] = j;
            }
        }
        const size_t total_lanes   = S / 8u;
        const size_t tail_lane_beg = dec->final_block_bytes / 8u;
        for (size_t lb = tail_lane_beg; lb < total_lanes; lb += 256u) {
            const size_t cnt = (total_lanes - lb < 256u) ? (total_lanes - lb) : 256u;
            // Reconstruct into tail_buf [0 .. cnt*8) with dst_lane_origin = lb (0 out-of-bounds pointer arithmetic!)
            compute_r4_row_slice_generic(dec, direct_w_fn, comp_c, comp_mi, n_mul, comp_ui, n_unit,
                                         in_ptrs, work_p, lb, lb + cnt, tail_buf, lb);
            const size_t chk_beg = (lb == tail_lane_beg) ? (dec->final_block_bytes & 7u) : 0u;
            const size_t chk_end = cnt * 8u;
            uint8_t any_nz = 0u;
            for (size_t b = chk_beg; b < chk_end; ++b) {
                any_nz |= tail_buf[b];
            }
            if (any_nz != 0u) {
                if (use_exec_ws) {
                    // Nothing in output_blocks was touched; if exec_ws overlapped rx_ids/rx_slots?
                    // Note: CorruptPayload latches until decoder_init, so rx_ids/rx_slots are dead!
                }
                dec->corrupt = true;
                *out_handled = true;
                return WirehairV3_CorruptPayload;
            }
        }
    }

    // 7. Reconstruct missing source blocks directly into dec->output_blocks!
    uint8_t* out_ptrs[4];
    for (uint32_t a = 0u; a < m; ++a) {
        out_ptrs[a] = dec->output_blocks + static_cast<size_t>(miss[a]) * S;
    }

    if (has_fast_dot) {
        const size_t num_vecs     = S / 64u;
        const uint32_t tail_lanes = (S / 8u) & 7u;
        if (nw > 1u && num_vecs >= 4u) {
            uint32_t nt = (nw < num_vecs) ? nw : static_cast<uint32_t>(num_vecs);
            const size_t per_w_tile = (rem_cap / nt) & ~size_t{63u};
            struct FastR4MtCtx {
                Wh3DirectR4DotFn      fn;
                const uint64_t*       beta;
                const uint8_t* const* in_ptrs;
                uint32_t              K;
                uint32_t              m;
                uint8_t* const*       out_ptrs;
                size_t                num_vecs;
                uint32_t              nt;
                uint32_t              tail_lanes;
                uint8_t*              tile_base;
                size_t                per_w_tile;
            } ctx{direct_r4_dot_fn, beta, in_ptrs, K, m, out_ptrs,
                  num_vecs, nt, tail_lanes, rem_base, per_w_tile};
            auto worker = [](void* raw, uint32_t tid) noexcept {
                const auto* c    = static_cast<const FastR4MtCtx*>(raw);
                const size_t b   = (c->num_vecs * tid) / c->nt;
                const size_t e   = (c->num_vecs * (tid + 1u)) / c->nt;
                const uint32_t t = (tid + 1u == c->nt) ? c->tail_lanes : 0u;
                if (b < e || t > 0u) {
                    uint8_t* wtile = (c->per_w_tile > 0u) ? (c->tile_base + tid * c->per_w_tile) : nullptr;
                    c->fn(c->beta, c->in_ptrs, c->K, c->m, c->out_ptrs, b, e, t, wtile, c->per_w_tile);
                }
            };
            dec->exec.parallel_for(dec->exec.exec_ctx, nt, +worker, &ctx);
        } else {
            direct_r4_dot_fn(beta, in_ptrs, K, m, out_ptrs, 0u, num_vecs, tail_lanes,
                             rem_base, rem_cap & ~size_t{63u});
        }
    } else {
        // Portable 9-ISA SIMD path (Scalar, SSSE3, AVX2, AVX2_GFNI, AVX512, NEON, NEON_PMULL, NEON_SHA3, WASM_SIMD128)
        const size_t total_lanes = S / 8u;
        auto* comp_c  = reinterpret_cast<uint64_t*>(meta_ptr);
        auto* comp_mi = reinterpret_cast<uint32_t*>(meta_ptr + wh3_align_up_64(static_cast<size_t>(K) * sizeof(uint64_t)));
        auto* comp_ui = reinterpret_cast<uint32_t*>(reinterpret_cast<uint8_t*>(comp_mi) + wh3_align_up_64(static_cast<size_t>(K) * sizeof(uint32_t)));
        auto* work_p0 = reinterpret_cast<const uint8_t**>(reinterpret_cast<uint8_t*>(comp_ui) + wh3_align_up_64(static_cast<size_t>(K) * sizeof(uint32_t)));

        const size_t extra_w_fit = 1u + (rem_cap / ptrs_b);
        for (uint32_t a = 0u; a < m; ++a) {
            const uint64_t* brow = beta + static_cast<size_t>(a) * K;
            uint32_t n_mul = 0u, n_unit = 0u;
            for (uint32_t j = 0u; j < K; ++j) {
                const uint64_t c = brow[j];
                if (c > 1ULL) {
                    comp_c[n_mul]    = c;
                    comp_mi[n_mul++] = j;
                } else if (c == 1ULL) {
                    comp_ui[n_unit++] = j;
                }
            }
            if (nw > 1u && total_lanes >= 32u && extra_w_fit > 1u) {
                uint32_t nt = nw;
                if (nt > extra_w_fit) nt = static_cast<uint32_t>(extra_w_fit);
                if (nt > total_lanes / 8u) nt = static_cast<uint32_t>(total_lanes / 8u);
                if (nt <= 1u) {
                    compute_r4_row_slice_generic(dec, direct_w_fn, comp_c, comp_mi, n_mul, comp_ui, n_unit,
                                                 in_ptrs, work_p0, 0u, total_lanes, out_ptrs[a]);
                    continue;
                }
                struct GenR4MtCtx {
                    const Wh3DecoderBase* dec;
                    Wh3EmitDirectWFn      direct_w_fn;
                    const uint64_t*       comp_c;
                    const uint32_t*       comp_mi;
                    uint32_t              n_mul;
                    const uint32_t*       comp_ui;
                    uint32_t              n_unit;
                    const uint8_t* const* in_ptrs;
                    const uint8_t**       work_p0;
                    uint8_t*              rem_base;
                    size_t                ptrs_b;
                    size_t                total_lanes;
                    uint32_t              nt;
                    uint8_t*              dst;
                } ctx{dec, direct_w_fn, comp_c, comp_mi, n_mul, comp_ui, n_unit, in_ptrs,
                      work_p0, rem_base, ptrs_b, total_lanes, nt, out_ptrs[a]};
                auto worker = [](void* raw, uint32_t tid) noexcept {
                    const auto* c   = static_cast<const GenR4MtCtx*>(raw);
                    const size_t lb = ((c->total_lanes * tid) / c->nt) & ~size_t{7u};
                    const size_t le = (tid + 1u == c->nt)
                        ? c->total_lanes
                        : (((c->total_lanes * (tid + 1u)) / c->nt) & ~size_t{7u});
                    if (lb < le) {
                        auto* wp = (tid == 0u)
                            ? c->work_p0
                            : reinterpret_cast<const uint8_t**>(c->rem_base + (tid - 1u) * c->ptrs_b);
                        compute_r4_row_slice_generic(c->dec, c->direct_w_fn, c->comp_c, c->comp_mi, c->n_mul,
                                                     c->comp_ui, c->n_unit, c->in_ptrs, wp, lb, le, c->dst);
                    }
                };
                dec->exec.parallel_for(dec->exec.exec_ctx, nt, +worker, &ctx);
            } else {
                compute_r4_row_slice_generic(dec, direct_w_fn, comp_c, comp_mi, n_mul, comp_ui, n_unit,
                                             in_ptrs, work_p0, 0u, total_lanes, out_ptrs[a]);
            }
        }
    }

    *out_handled = true;
    return WirehairV3_Success;
}

}  // namespace v3
}  // namespace wirehair
