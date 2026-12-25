// Copyright (c) 2026 Christopher A. Taylor.  All rights reserved.
// BSD-3-Clause License.
//
// Per-TU SIMD-Isolated Pure-Binary + GF(2^64) (0x1B) Kernel Table for Wirehair V3.
//
// Contract:
//   - Standard-layout POD types only (<cstddef>, <cstdint> — zero STL headers).
//   - ZERO GF(2^8) / GF(2^16) / GF(2^32) tables or Cauchy matrices anywhere.
//   - Zero inline function definitions in this header (zero weak/COMDAT leaks).
//   - Per-ISA TUs export ONLY `get_wh3_kernels_<isa>()` and `get_wh3_test_hooks_<isa>()`
//     returning pointers to compile-time `const` tables in `.rodata`
//     (zero `.init_array` / `__cxa_guard`).

#ifndef WIREHAIR_V3_KERNELS_HPP
#define WIREHAIR_V3_KERNELS_HPP

#include <cstddef>
#include <cstdint>
#include <type_traits>

#if defined(WH3_SWIFTPM_BUILD)
# if (defined(__x86_64__) || defined(_M_X64)) && !defined(_M_ARM64EC) && !defined(__arm64ec__)
#  ifndef WH3_COMPILED_SSSE3
#   define WH3_COMPILED_SSSE3 1
#  endif
#  ifndef WH3_COMPILED_AVX2
#   define WH3_COMPILED_AVX2 1
#  endif
#  ifndef WH3_COMPILED_AVX2_GFNI
#   define WH3_COMPILED_AVX2_GFNI 1
#  endif
#  ifndef WH3_COMPILED_AVX512
#   define WH3_COMPILED_AVX512 1
#  endif
#  ifndef WH3_COMPILED_AVX512_GFNI
#   define WH3_COMPILED_AVX512_GFNI 1
#  endif
# elif defined(__aarch64__) || defined(_M_ARM64)
#  ifndef WH3_COMPILED_NEON
#   define WH3_COMPILED_NEON 1
#  endif
#  ifndef WH3_COMPILED_NEON_PMULL
#   define WH3_COMPILED_NEON_PMULL 1
#  endif
#  ifndef WH3_COMPILED_NEON_SHA3
#   define WH3_COMPILED_NEON_SHA3 1
#  endif
# endif
#endif

#if defined(_MSC_VER)
#define WH3_RESTRICT __restrict
#elif defined(__GNUC__) || defined(__clang__)
#define WH3_RESTRICT __restrict__
#else
#define WH3_RESTRICT
#endif

namespace wirehair {
namespace v3 {

struct Wh3Tag96 {
    uint64_t a;  // 48-bit column mask in A
    uint64_t b;  // 48-bit column mask in B
};

struct Wh3KrylovChain {
    // Packed 64-bit descriptor:
    //   bits [0..47]  : dep_mask (48-bit column mask in W basis)
    //   bits [48..53] : start (0..47)
    //   bits [54..59] : len   (1..48)
    uint64_t desc;
    // p(theta)^{-1} in GF(2^64) (x^64 + x^4 + x^3 + x + 1, 0x1B, theta = 2)
    uint64_t p_theta_inv;
};

struct Wh3PencilSchedule {
    static constexpr uint32_t kMaxH = 48u;

    uint8_t  valid;
    uint8_t  h_rows;        // <= 48
    uint8_t  f_cols;        // <= 48
    uint8_t  num_rec;       // <= f_cols
    uint8_t  core_dim;      // m = f_cols - num_rec
    uint8_t  num_chains;    // <= m
    uint16_t total_shifts;  // diagnostic count of 1-bit theta shifts (<= 94)

    uint8_t  rec_piv_row[kMaxH];
    uint8_t  core_col_map[kMaxH];
    uint64_t row_map[kMaxH];
    uint64_t col_map[kMaxH];
    uint64_t upper_A[kMaxH];
    uint64_t upper_B[kMaxH];
    Wh3KrylovChain chains[kMaxH];
};

struct Wh3PencilGfniPanels {
    static constexpr uint32_t kMaxBlk = 6u;  // 48 / 8
    static constexpr uint32_t kMaxChainMaps = 4u;

    uint8_t  valid;
    uint8_t  h_blk;           // ceil(h_rows / 8) <= 6
    uint8_t  f_blk;           // ceil(f_cols / 8) <= 6
    uint8_t  m_blk;           // ceil(core_dim / 8) <= 6
    uint8_t  num_chain_maps;  // count of populated chain_mul_gfni[0..num_chain_maps-1] (<= 4, for chains ci = 1..num_chain_maps)
    uint8_t  pad[3];

    uint64_t L_core_gfni[kMaxBlk * kMaxBlk];  // m_blk x h_blk
    uint64_t W_core_gfni[kMaxBlk * kMaxBlk];  // f_blk x m_blk
    uint64_t orig_A_gfni[kMaxBlk * kMaxBlk];  // h_blk x f_blk
    uint64_t orig_B_gfni[kMaxBlk * kMaxBlk];  // h_blk x f_blk
    // Precomputed 64x64 GF(2)-linear maps for Krylov chains ci in 1..num_chain_maps (OPT-01):
    //   chain_mul_gfni[ci - 1][out_byte * 8 + in_byte] packs the 8x8 GFNI matrix block
    //   (same convention as L_core_gfni / panel_matvec_64: vgf2p8affineqb(in_vec, mat, 0))
    //   mapping input byte `in_byte` (0..7) of a 64-bit GF(2^64) lane x to output byte
    //   `out_byte` (0..7) of (x * chains[ci].p_theta_inv) mod (x^64 + x^4 + x^3 + x + 1).
    uint64_t chain_mul_gfni[kMaxChainMaps][64];
};

// Parameterized support rule so SIMD retry-0 samplers support ALL K in 2..262,144
// with zero hardcoded `if (k == 1024)` branches.
// Note: d0_p <= 5 and d1_p <= 5 (e.g. Regime B-lo uses 2a + 4p).
struct Wh3SupportRule {
    uint32_t a;             // active column count [0 .. a-1] (a >= 6)
    uint32_t p;             // permanent-inactive hub count [a .. a+p-1] (p >= 4)
    uint32_t draw_w;        // 20 (for max_supp_deg==6) or 24 (for max_supp_deg==5)
    uint32_t max_supp_deg;  // 5 or 6
    uint8_t  sel_t0;        // sel < sel_t0 -> (d0_a, d0_p), where d0_p <= 5
    uint8_t  sel_t1;        // sel < sel_t1 -> (d1_a, d1_p), where d1_p <= 5; else (d2_a, 0)
    uint8_t  d0_a;
    uint8_t  d0_p;          // <= 5
    uint8_t  d1_a;
    uint8_t  d1_p;          // <= 5
    uint8_t  d2_a;
    uint8_t  pad0;
};

// For memory-constrained Pc16 solves, retain two-byte physical slot
// numbers instead of a full pointer per packet. The choice is made once
// per strip so ordinary solves keep their direct pointer loads.
struct Wh3SlotInputs {
    const uint16_t* slots;
    const uint8_t* output;
    const uint8_t* extra;
    const uint8_t* check;
    uint32_t k;
    uint32_t stride;

    const uint8_t* operator[](size_t row) const noexcept {
        const uint32_t s = slots[row];
        if (s == UINT16_MAX) return check;
        return s < k ? output + size_t(s) * stride : extra + size_t(s - k) * stride;
    }
};

// Post-compaction adaptive last-pass output projection descriptor (nullptr when inactive).
// Projects inactive variables [W ; f] directly onto the m = m_rows <= 96 missing systematic
// rows inside `ab_buf` (`<= h2_blk * 512 B`, +0 B worker scratch) and stores the untransposed
// m_rows 64-byte projected rows into `d_stripe[p0 .. p0 + m_rows - 1]` (with zero sentinel at
// `d_stripe[p0 + m_rows]`), eliminating the p0-step Pass-2 sparse pivot replay completely.
struct Wh3OutputProjPlan {
    const uint64_t* M_p_panels;  // m_blk x r_blk canonical 8x8 GFNI blocks
    const uint64_t* M_f_panels;  // m_blk x f_blk canonical 8x8 GFNI blocks (M_f ^ M_p*Y when folded!=0)
    const uint8_t*  M_p_lut32;   // optional 32 B/block nibble LUTs for non-GFNI SIMD ISAs
    const uint8_t*  M_f_lut32;   // optional 32 B/block nibble LUTs for non-GFNI SIMD ISAs
    uint32_t        m_rows;      // exact missing source block count m (1 <= m <= h2_blk * 8)
    uint32_t        m_blk;       // (m_rows + 7) / 8 <= h2_blk
    uint8_t         folded;      // 1 if M_f_panels already folded M_p * Y; 0 if W ^= Y * f runs per strip
    uint8_t         pad[7];
};

// Pass a single pointer through the strip kernels, just like the direct table.
// Copying all six fields across every pivot call forces vector spills on GCC.
struct Wh3InputView {
    const Wh3SlotInputs* inputs;
    const uint8_t* operator[](size_t row) const noexcept { return (*inputs)[row]; }
};

template <typename ColIdx>
struct Wh3SparseStripPlanT {
    uint32_t n;
    uint32_t s;
    uint32_t h;              // 32 or 48 pencil rows, independent of tag_m
    uint32_t p0;             // n - u
    uint32_t u;
    uint32_t q;              // M - p0
    uint32_t m;              // tag_m (<= 87, so 3*m <= 261)
    uint32_t pkt_count;
    uint32_t max_supp_deg;   // 5 or 6
    uint32_t rank_r;
    uint32_t free_f;
    uint32_t q_chk;          // q - rank_r
    uint32_t q_blk;          // (q + 7) / 8
    uint32_t r_blk;          // (rank_r + 7) / 8
    uint32_t f_blk;          // (free_f + 7) / 8
    uint32_t chk_blk;        // (q_chk + 7) / 8
    uint32_t m3_blk;         // (3 * m + 7) / 8
    uint32_t h2_blk;         // (2 * h) / 8 (8 or 12)
    uint32_t num_piv_runs;
    uint8_t  reindexed_d_stripe;
    uint8_t  checks_only;
    uint8_t  group_four; // four full reindexed u16 stripes, distinct RHS and bucket slices
    uint8_t  pad_reidx;

    const uint32_t* pre_offsets;
    const ColIdx*   pre_cols;
    const ColIdx*   rx_supp;
    const ColIdx*   piv4_cols;
    const uint16_t* piv4_lo16;   // P0-10: low-16 pivot cols when sizeof(ColIdx)==4 && (n<=65536 || (!enc && K<=60000))
    const uint8_t*  piv4_hi4;    // P0-10: nullptr when n<=65536; bit-16 nibble when !enc && K<=60000 && n>65536
    const uint32_t* piv_run_lens;
    const ColIdx*   res5_cols;
    const uint8_t*  tag_coords_3;
    const ColIdx*   C;
    const ColIdx*   O;
    const uint16_t* piv_cols;   // indices in [0 .. u-1], always fits in uint16_t
    const uint16_t* free_cols;  // indices in [0 .. u-1], always fits in uint16_t

    const uint64_t* Q_bot_panels;
    const uint64_t* Q_top_panels;
    const uint64_t* Y_panels;
    const uint64_t* U_p_panels;
    const uint64_t* R_panels;

    const Wh3PencilSchedule*   pencil;
    const Wh3PencilGfniPanels* pencil_panels;
    const uint64_t*            orig_A;
    const uint64_t*            orig_B;

    // Pass #1 optional fastpath pointers (nullptr when inactive):
    // 1. WH3-OPT-DEG6: packed 5-neighbor pivot tape & 6-column residual tape when all
    //    support rows have exact degree 6 (no 0xFFFF sentinels; uses same piv_run_lens).
    const ColIdx*   piv5_cols;
    const ColIdx*   res6_cols;
    // 2. OPT-02 (K <= comp_k_lim when q_chk == 0): precomputed composed RHS GFNI panels mapping
    //    bit-transposed input packets b[0..pkt_count-1] (k_blk = (pkt_count + 7) / 8):
    //      - composed_W_panels: r_blk x k_blk (nullptr if r_blk == 0), produces transposed w_buf
    //      - composed_Z_panels: h2_blk x k_blk, produces transposed [rhs_A; rhs_B] (transpose out to ab_buf)
    const uint64_t* composed_W_panels;
    const uint64_t* composed_Z_panels;
    // 3. OPT-05 (<= 64 KiB precomputed pshufb/vtbl nibble LUTs for non-GFNI SIMD ISAs, S >= 128 B):
    //    Each 8x8 block cell (bi * in_blocks + bj) occupies 32 B:
    //      bytes [0..15]  = lo16 LUT for (byte & 0x0F),
    //      bytes [16..31] = hi16 LUT for ((byte >> 4) & 0x0F)
    //    (identical to lo128/hi128 in avx2_affine_luts(gfni_mat)).
    //      - R_lut32      : (h2_blk + r_blk) * k_blk * 32 B composed_{Z,W} LUTs when composed_Z_panels != nullptr,
    //                       else (h2_blk * m3_blk) * 32 B R_panels LUT
    //      - Y_lut32      : (r_blk * f_blk) * 32 B
    //      - pencil_lut32 : 2 * 36 * 32 B (when m + num_rec == h && f == h) or 4 * 36 * 32 B at 1,152 B sub-panel offsets:
    //                         +0    : L_core (m_blk x h_blk, row stride h_blk)
    //                         +1152 : W_core (f_blk x m_blk, row stride m_blk)
    //                         +2304 : orig_A (h_blk x f_blk, row stride f_blk)
    //                         +3456 : orig_B (h_blk x f_blk, row stride f_blk)
    const uint8_t*  R_lut32;
    const uint8_t*  Y_lut32;
    const uint8_t*  pencil_lut32;
    const Wh3SlotInputs*     slot_inputs;
    const Wh3OutputProjPlan* out_proj;

    constexpr bool has_piv4_tape() const noexcept {
        if constexpr (sizeof(ColIdx) == 4u) {
            return piv4_cols != nullptr || piv4_lo16 != nullptr;
        } else {
            return piv4_cols != nullptr;
        }
    }
};

template <typename ColIdx>
struct Wh3Piv4Cursor {
    const ColIdx* raw;
    explicit constexpr Wh3Piv4Cursor(const Wh3SparseStripPlanT<ColIdx>& plan) noexcept
        : raw(plan.piv4_cols) {}
    constexpr Wh3Piv4Cursor(const ColIdx* r, const uint16_t* /*lo*/, const uint8_t* /*hi*/) noexcept
        : raw(r) {}
    inline void next4(uint32_t& c0, uint32_t& c1, uint32_t& c2, uint32_t& c3) noexcept {
        c0 = raw[0];
        c1 = raw[1];
        c2 = raw[2];
        c3 = raw[3];
        raw += 4u;
    }
};

template <>
struct Wh3Piv4Cursor<uint32_t> {
    const uint32_t* raw;
    const uint16_t* lo;
    const uint8_t*  hi;
    const uint8_t   mode;  // 0 = u32 raw, 1 = u16 lo, 2 = u17 lo+hi
    explicit constexpr Wh3Piv4Cursor(const Wh3SparseStripPlanT<uint32_t>& plan) noexcept
        : raw(plan.piv4_cols), lo(plan.piv4_lo16), hi(plan.piv4_hi4),
          mode(plan.piv4_lo16 == nullptr ? 0u : (plan.piv4_hi4 == nullptr ? 1u : 2u)) {}
    constexpr Wh3Piv4Cursor(const uint32_t* r, const uint16_t* l, const uint8_t* h) noexcept
        : raw(r), lo(l), hi(h),
          mode(l == nullptr ? 0u : (h == nullptr ? 1u : 2u)) {}
    inline void next4(uint32_t& c0, uint32_t& c1, uint32_t& c2, uint32_t& c3) noexcept {
#if defined(__aarch64__) && (defined(__GNUC__) || defined(__clang__))
#define WH3_AARCH64_CURSOR_FENCE(v) __asm__("" : "+r"(v))
#else
#define WH3_AARCH64_CURSOR_FENCE(v) ((void)0)
#endif
        if (mode == 1u) {
            c0 = lo[0];
            WH3_AARCH64_CURSOR_FENCE(c0);
            c1 = lo[1];
            c2 = lo[2];
            WH3_AARCH64_CURSOR_FENCE(c2);
            c3 = lo[3];
            lo += 4u;
        } else if (mode == 2u) {
            const uint32_t h = *hi++;
            c0 = lo[0];
            WH3_AARCH64_CURSOR_FENCE(c0);
            c1 = lo[1];
            c2 = lo[2];
            WH3_AARCH64_CURSOR_FENCE(c2);
            c3 = lo[3];
            lo += 4u;
            if (h != 0u) [[unlikely]] {
                c0 |= (h & 1u) << 16u;
                c1 |= (h & 2u) << 15u;
                c2 |= (h & 4u) << 14u;
                c3 |= (h & 8u) << 13u;
            }
        } else {
            c0 = raw[0];
            WH3_AARCH64_CURSOR_FENCE(c0);
            c1 = raw[1];
            c2 = raw[2];
            WH3_AARCH64_CURSOR_FENCE(c2);
            c3 = raw[3];
            raw += 4u;
        }
#undef WH3_AARCH64_CURSOR_FENCE
    }
};

using Wh3SparseStripPlanU16 = Wh3SparseStripPlanT<uint16_t>;
using Wh3SparseStripPlanU32 = Wh3SparseStripPlanT<uint32_t>;
static constexpr size_t kExpectedWh3StripPlanBytes =
    (sizeof(void*) == 8u) ? 328u : (84u + 30u * sizeof(void*));
static_assert(sizeof(Wh3SparseStripPlanU16) == kExpectedWh3StripPlanBytes &&
              sizeof(Wh3SparseStripPlanU32) == kExpectedWh3StripPlanBytes,
              "Wh3SparseStripPlanT must remain fixed size (328 B on 64-bit, 204 B on 32-bit)");
static_assert(std::is_trivial_v<Wh3SparseStripPlanU16> && std::is_trivial_v<Wh3SparseStripPlanU32>,
              "Wh3SparseStripPlanT must remain trivial POD");

// ----------------------------------------------------------------------------
// Wh3SparseStripPlanT::pad_reidx control bitflags (preserves exact 336 B POD):
//
// +--------------------------------------------------------------------------+
// | Zero-Allocation In-L3 Backward-Unpeel & Forward-Repeel (b = L * y)       |
// +--------------------------------------------------------------------------+
// | Peeling permutes active rows [0..p0-1] and columns [0..n-1] into:        |
// |                                                                          |
// |     [  L     U_top ] [ d_peel ]   [ b ]    0 .. p0-1  (peeled pivots)    |
// |     [ R_bot  M_bot ] [   w    ] = [ e ]   p0 .. M-1   (dense pencil)     |
// |       0..p0  p0..n                                                       |
// |                                                                          |
// | where L is unit lower-triangular over GF(2): every non-pivot tap c of    |
// | peeled row t satisfies c < t (already peeled) or c >= p0 (inactivated),  |
// | and precode rows (O[t] >= pkt_count) have homogeneous RHS b[t] = 0.      |
// |                                                                          |
// | Timeline inside L3-resident d_stripe[0 .. n-1] (+0 B extra workspace):   |
// |  1. Entry:       ds[p0 .. n-1] <- 0                                      |
// |  2. Pass 1:      ds[0 .. p0-1] <- y = L^{-1} b   (forward: 0 -> p0-1)    |
// |  3. Residual:    e <- e_raw ^ R_bot * y          (reads ds[0 .. p0-1])   |
// |  4. Unpeel:      for t = p0 - 1 down to 0:       (while ds[p0..n] == 0!) |
// |                    if O[t] >= pkt_count: ds[t] <- 0                      |
// |                    else: ds[t] ^= XOR_{c in Supp(t)\{t}} ds[c]           |
// |                  Because c < t still holds y[c] and c >= p0 holds 0,     |
// |                  backward induction restores ds[t] = y[t] ^ (L_t y) = b_t|
// |                  ==> ds[0 .. p0-1] == L * y == b  (exact in-place!)      |
// |  5. Dense solve: ds[p0 .. n-1] <- w              (Q_top + GF(2) pencil)  |
// |  6. In-L3 Pass2: for t = 0 to p0 - 1:            (0 DRAM/STLB reads!)    |
// |                    ds[t] = b[t] ^ XOR_{c in Supp(t)\{t}} ds[c]           |
// |                  ==> ds[0 .. p0-1] == L^{-1}(b ^ U_top w) == d_peel      |
// +--------------------------------------------------------------------------+
inline constexpr uint8_t WH3_STRIP_FLAG_PREGATHERED  = 0x01u; // ds[0..p0-1] pre-gathered to b in Sub-phase A
inline constexpr uint8_t WH3_STRIP_FLAG_SCHUR_Y      = 0x02u; // WH-ALG-R4-01: w_buf passes disjoint y_stripe (0 backward unpeel!)
inline constexpr uint8_t WH3_STRIP_FLAG_WANT_UNPEEL  = 0x04u; // large-K (+0 B) backward-unpeel + far prefetch
inline constexpr uint8_t WH3_STRIP_FLAG_PART_P0      = 0x08u; // WH-ALG-R4-01: Pc16 piv4/piv5 cols partitioned [< p0 | >= p0]
inline constexpr uint8_t WH3_STRIP_FLAG_UNPEEL_MASK  =
    static_cast<uint8_t>(WH3_STRIP_FLAG_PREGATHERED | WH3_STRIP_FLAG_WANT_UNPEEL);

// High-bit flag OR'd into `max_supp_deg` of `emit_sparse_64_u{16,32}` ONLY on cold,
// write-once aligned batch output buffers (full 64-byte strips and large batches).
// Kernels strip `max_supp_deg & 0xFFu` and use aligned 64B streaming stores + sfence
// ONLY when `(max_supp_deg & WH3_EMIT_FLAG_STREAM_NT) != 0 && strip_len == 64 && ((uintptr_t)(dst + off) & 63u) == 0u`.
inline constexpr uint32_t WH3_EMIT_FLAG_STREAM_NT = 0x80000000u;
// Optional companion flag OR'd with WH3_EMIT_FLAG_STREAM_NT on intermediate strips of a multi-strip
// tiled emission loop to defer the trailing `_mm_sfence()` until the final strip omits this flag.
inline constexpr uint32_t WH3_EMIT_FLAG_STREAM_NT_NOFENCE = 0x40000000u;

// Prefetch only batched repair sources whose K full rows exceed 1 MiB of L2.
inline constexpr uint32_t WH3_EMIT_FLAG_PREFETCH = 0x20000000u;

// Production kernel dispatch table: strictly 17 slots, EVERY slot indirectly called
// via `kt->slot(...)` / `kt.slot(...)` in non-test production `codec/v3/` code.
struct Wh3KernelTable {
    const char* name;
    uint32_t    isa_id;
    uint32_t    pad0;

    // 1. Row Payload Primitives
    void (*xor_row)(uint8_t* dst, const uint8_t* src, size_t bytes) noexcept;
    void (*xor_row_copy)(uint8_t* dst, const uint8_t* a, const uint8_t* b, size_t bytes) noexcept;

    // 2. GF(2^64) (0x1B, theta = 2) Companion Primitives
    void (*gf64_mul_64)(uint8_t* dst64, const uint8_t* src64, uint64_t scalar) noexcept;
    void (*gf64_xt_64)(uint8_t* dst64, const uint8_t* src64) noexcept;

    // 3. Batched SipHash-2-4 & Retry-0 Support Samplers (u16 for Pc16 K<=58368, u32 for Pc32)
    // Contract for sample_pc_support_retry0_u{16,32} (P2A-P1-03):
    //   Kernel MUST validate `d_a <= a`, `d_p <= p`, `d_a + d_p <= max_supp_deg <= 6`,
    //   `0 < draw_w <= 24`, and `5u + max_deg * draw_w <= 128u` once before the batch loop;
    //   on invalid rule, emit `0..count-1` into `out_reject_indices`, set `*out_reject_count = count`,
    //   and return without unsigned `m_pop - t_cnt` underflow.
    void (*siphash24_batch)(uint64_t k0,
                            uint64_t k1,
                            const uint64_t* msgs,
                            uint64_t* outs,
                            size_t count) noexcept;
    void (*siphash24_counter_batch)(uint64_t k0,
                                    uint64_t k1,
                                    uint64_t ctr_start,
                                    uint64_t* outs,
                                    size_t count) noexcept;
    void (*sample_pc_support_retry0_u16)(uint64_t sup_k0,
                                         uint64_t sup_k1,
                                         const Wh3SupportRule* rule,
                                         const uint32_t* pkt_ids,
                                         uint32_t id_base,
                                         size_t count,
                                         uint16_t* out_supp,
                                         uint32_t* out_reject_indices,
                                         size_t* out_reject_count) noexcept;
    void (*sample_pc_support_retry0_u32)(uint64_t sup_k0,
                                         uint64_t sup_k1,
                                         const Wh3SupportRule* rule,
                                         const uint32_t* pkt_ids,
                                         uint32_t id_base,
                                         size_t count,
                                         uint32_t* out_supp,
                                         uint32_t* out_reject_indices,
                                         size_t* out_reject_count) noexcept;

    // 4. Slabbed Symbolic F & H, M4RI RREF, and Reverse Tag Propagation
    // Contract for symbolic_f_and_h_u{16,32} (OPT-03, P2A-P1-02, P2A-P2-01):
    //   Caller pre-zeros ONLY the `u` inactive identity rows `F_slab[C[p0..n-1] * sw + 0..sw-1]`
    //   and seeds their `[64*w0, 64*(w0+sw))` identity bits, plus pre-zeros `H_aug`'s `[w0..w0+sw)`
    //   word slice. When `w0 == 0`, kernel MUST zero all augmentation words `[u_words .. row_words)`
    //   of every residual row `m in [0..q)` before setting `H_aug[m * row_words + u_words + (m >> 6)] = 1ULL << (m & 63)`.
    //   The kernel MUST overwrite every active pivot row `F_slab[piv * sw + 0..sw-1]` directly
    //   with the XOR sum of its non-pivot neighbors (never reading prior `F_slab[piv]`!).
    void (*symbolic_f_and_h_u16)(const Wh3SparseStripPlanU16* plan,
                                 uint64_t* F_slab,
                                 uint64_t* H_aug,
                                 uint32_t w0,
                                 uint32_t sw,
                                 uint32_t u_words,
                                 uint32_t row_words) noexcept;
    void (*symbolic_f_and_h_u32)(const Wh3SparseStripPlanU32* plan,
                                 uint64_t* F_slab,
                                 uint64_t* H_aug,
                                 uint32_t w0,
                                 uint32_t sw,
                                 uint32_t u_words,
                                 uint32_t row_words) noexcept;

    // Contract for m4ri_rref (P2A-P2-20):
    //   Kernel MUST `std::memset(is_piv, 0, u)` at entry (including when `q == 0 || u == 0`).
    uint32_t (*m4ri_rref)(uint64_t* H_aug,
                          uint64_t* m4ri_tbl,
                          uint32_t tbl_max_entries,
                          uint8_t* is_piv,
                          uint16_t* piv_cols,
                          uint32_t q,
                          uint32_t u,
                          uint32_t row_words) noexcept;

    void (*reverse_tag_prop_96_u16)(const Wh3SparseStripPlanU16* plan,
                                    const Wh3Tag96* tag_R,
                                    Wh3Tag96* TT) noexcept;
    void (*reverse_tag_prop_96_u32)(const Wh3SparseStripPlanU32* plan,
                                    const Wh3Tag96* tag_R,
                                    Wh3Tag96* TT) noexcept;

    // 5. Whole-Strip 64B Payload Solver & Batched 5/6-Way Emitter (u16 & u32)
    // Note (BUG-11): `dst_ptrs` is `void* const*` (each entry points to an output buffer
    // base cast to `uint8_t*` inside the kernel) so callers may pass `void* const*`
    // directly without strict-aliasing-violating pointer-array casts.
    // Contract for solve_strip_64_u{16,32} (P2A-P1-04, P2-OPT-03):
    //   - Kernel MUST reject `strip_len > 64u || (strip_len & 7u) != 0u` (`return false`);
    //     non-multiple-of-8 tail bytes strictly use `S-TAIL`.
    //   - `w_buf` MAY alias `d_stripe + 64u * plan->p0` when `plan->reindexed_d_stripe != 0u`
    //     and `d_stripe` is sized for `(n + 8) * 64` bytes; kernels write transposed `W`
    //     directly into `d_stripe + 64u * plan->p0` whenever
    //     `plan->reindexed_d_stripe != 0u && (w_buf == d_stripe + 64u * plan->p0 || (plan->rank_r & 7u) == 0u)`.
    bool (*solve_strip_64_u16)(const Wh3SparseStripPlanU16* plan,
                               const uint8_t* const* input_ptrs,
                               size_t off,
                               size_t strip_len,
                               uint8_t* d_stripe,
                               uint8_t* w_buf,
                               uint8_t* shared_stage,
                               uint8_t* ab_buf) noexcept;
    bool (*solve_strip_64_u32)(const Wh3SparseStripPlanU32* plan,
                               const uint8_t* const* input_ptrs,
                               size_t off,
                               size_t strip_len,
                               uint8_t* d_stripe,
                               uint8_t* w_buf,
                               uint8_t* shared_stage,
                               uint8_t* ab_buf) noexcept;

    void (*emit_sparse_64_u16)(const uint8_t* d_stripe,
                               const uint16_t* emit_cols,
                               const uint32_t* dst_indices,
                               size_t count,
                               uint32_t max_supp_deg,
                               void* const* dst_ptrs,
                               uint8_t* dst_base,
                               size_t dst_stride,
                               size_t off,
                               size_t strip_len) noexcept;
    void (*emit_sparse_64_u32)(const uint8_t* d_stripe,
                               const uint32_t* emit_cols,
                               const uint32_t* dst_indices,
                               size_t count,
                               uint32_t max_supp_deg,
                               void* const* dst_ptrs,
                               uint8_t* dst_base,
                               size_t dst_stride,
                               size_t off,
                               size_t strip_len) noexcept;
};

// Intra-TU leaf helper hooks exposed strictly for cross-ISA differential unit testing
// (`test/Wh3Test.cpp`) so `Wh3KernelTable` contains zero dead/uncalled production slots.
struct Wh3IsaTestHooks {
    const char* name;
    uint32_t    isa_id;
    uint32_t    pad0;

    void (*xor_64)(uint8_t* dst64, const uint8_t* src64) noexcept;
    uint64_t (*or_reduce_64)(const uint8_t* src64) noexcept;

    void (*transpose_8x64)(uint8_t* rows_8x64) noexcept;
    void (*panel_matvec_64)(uint8_t* dst_transposed,
                            const uint8_t* src_transposed,
                            const uint64_t* gfni_blocks,
                            uint32_t out_blocks,
                            uint32_t in_blocks) noexcept;
    void (*panel_matvec_xor_64)(uint8_t* dst_transposed,
                                const uint8_t* src_transposed,
                                const uint64_t* gfni_blocks,
                                uint32_t out_blocks,
                                uint32_t in_blocks) noexcept;

    void (*gf64_xt_xor_64)(uint8_t* dst64, const uint8_t* src64) noexcept;
    void (*gf64_xor_xt_64)(uint8_t* dst64, const uint8_t* src64) noexcept;

    bool (*execute_pencil_64)(const Wh3PencilSchedule* sched,
                              const uint64_t* orig_A,
                              const uint64_t* orig_B,
                              const uint8_t* rhs_h_x64,
                              uint8_t* out_x_f_x64,
                              uint8_t* scratch64) noexcept;

    bool (*execute_pencil_64_panels)(const Wh3PencilSchedule* sched,
                                     const Wh3PencilGfniPanels* panels,
                                     const uint64_t* orig_A,
                                     const uint64_t* orig_B,
                                     const uint8_t* rhs_h_x64,
                                     uint8_t* out_x_f_x64,
                                     uint8_t* scratch64) noexcept;
};

// Runtime ISA selector:
//   - `isa_override == 0` -> Auto best compiled & host-supported ISA.
//   - Explicit `WirehairV3IsaOverride` -> that table, or `nullptr` when it is not compiled in
//     or not supported on the current CPU (no silent fallback).
//   - Unknown enum value -> `nullptr`.
const Wh3KernelTable* select_wh3_kernels(uint32_t isa_override) noexcept;
const Wh3IsaTestHooks* select_wh3_test_hooks(uint32_t isa_override) noexcept;

const Wh3KernelTable* get_wh3_kernels_scalar() noexcept;
const Wh3KernelTable* get_wh3_kernels_ssse3() noexcept;
const Wh3KernelTable* get_wh3_kernels_avx2() noexcept;
const Wh3KernelTable* get_wh3_kernels_avx2_gfni() noexcept;
const Wh3KernelTable* get_wh3_kernels_avx512() noexcept;
const Wh3KernelTable* get_wh3_kernels_avx512_gfni() noexcept;
const Wh3KernelTable* get_wh3_kernels_neon() noexcept;
const Wh3KernelTable* get_wh3_kernels_neon_pmull() noexcept;
const Wh3KernelTable* get_wh3_kernels_neon_sha3() noexcept;
const Wh3KernelTable* get_wh3_kernels_wasm_simd128() noexcept;

const Wh3IsaTestHooks* get_wh3_test_hooks_scalar() noexcept;
const Wh3IsaTestHooks* get_wh3_test_hooks_ssse3() noexcept;
const Wh3IsaTestHooks* get_wh3_test_hooks_avx2() noexcept;
const Wh3IsaTestHooks* get_wh3_test_hooks_avx2_gfni() noexcept;
const Wh3IsaTestHooks* get_wh3_test_hooks_avx512() noexcept;
const Wh3IsaTestHooks* get_wh3_test_hooks_avx512_gfni() noexcept;
const Wh3IsaTestHooks* get_wh3_test_hooks_neon() noexcept;
const Wh3IsaTestHooks* get_wh3_test_hooks_neon_pmull() noexcept;
const Wh3IsaTestHooks* get_wh3_test_hooks_neon_sha3() noexcept;
const Wh3IsaTestHooks* get_wh3_test_hooks_wasm_simd128() noexcept;

// Per-ISA Direct-Form GF(2^64) (0x1B) lazy-reduction emitter for tiny-K reusable plans (P-02):
// Computes `dst[8*l .. 8*l+7] = sum_{j=0}^{k-1} (w_coeffs[j] * src_ptrs[j][8*l .. 8*l+7])`
// across `0 <= l < num_u64_lanes` in GF(2^64) = GF(2)[x]/(x^64 + x^4 + x^3 + x + 1).
using Wh3EmitDirectWFn = void (*)(const uint64_t* w_coeffs,
                                  const uint8_t* const* src_ptrs,
                                  uint32_t k,
                                  size_t num_u64_lanes,
                                  uint8_t* dst) noexcept;

Wh3EmitDirectWFn select_wh3_direct_w_emitter(uint32_t isa_id) noexcept;

// Arena-tiled single-read multi-row (1 <= m_out <= 4) GF(2^64) (0x1B) lazy-reduction
// direct decoder kernel (0 stack %zmm arrays, 0 %zmm spills, <= 256 B stack frame).
using Wh3DirectR4DotFn = void (*)(const uint64_t* beta_m_by_k,
                                  const uint8_t* const* in_ptrs,
                                  uint32_t k_total,
                                  uint32_t m_out,
                                  uint8_t* const* out_ptrs,
                                  size_t vec_beg,
                                  size_t vec_end,
                                  uint32_t tail_lanes,
                                  uint8_t* tile_scratch,
                                  size_t tile_scratch_bytes) noexcept;

Wh3DirectR4DotFn select_wh3_direct_r4_dot(uint32_t isa_id) noexcept;
void wh3_direct_r4_dot_avx512_gfni(const uint64_t* beta_m_by_k,
                                   const uint8_t* const* in_ptrs,
                                   uint32_t k_total,
                                   uint32_t m_out,
                                   uint8_t* const* out_ptrs,
                                   size_t vec_beg,
                                   size_t vec_end,
                                   uint32_t tail_lanes,
                                   uint8_t* tile_scratch,
                                   size_t tile_scratch_bytes) noexcept;

// Four dense coefficient rows in row-major order. The caller separates
// zero and unit coefficients and handles short strips separately.
using Wh3EmitFourFn = void (*)(const uint64_t* w, const uint8_t* const* src, uint32_t k,
                              size_t lanes, uint8_t* dst, size_t stride) noexcept;
Wh3EmitFourFn select_wh3_four_emitter(uint32_t isa_id) noexcept;
void wh3_emit_four_avx2(const uint64_t* w, const uint8_t* const* src, uint32_t k,
                              size_t lanes, uint8_t* dst, size_t stride) noexcept;
void wh3_emit_four_avx2_gfni(const uint64_t* w, const uint8_t* const* src, uint32_t k,
                              size_t lanes, uint8_t* dst, size_t stride) noexcept;
void wh3_emit_four_avx512(const uint64_t* w, const uint8_t* const* src, uint32_t k,
                              size_t lanes, uint8_t* dst, size_t stride) noexcept;
void wh3_emit_four_avx512_gfni(const uint64_t* w, const uint8_t* const* src, uint32_t k,
                              size_t lanes, uint8_t* dst, size_t stride) noexcept;
void wh3_emit_four_neon(const uint64_t* w, const uint8_t* const* src, uint32_t k,
                              size_t lanes, uint8_t* dst, size_t stride) noexcept;
void wh3_emit_four_neon_pmull(const uint64_t* w, const uint8_t* const* src, uint32_t k,
                              size_t lanes, uint8_t* dst, size_t stride) noexcept;
void wh3_emit_four_neon_sha3(const uint64_t* w, const uint8_t* const* src, uint32_t k,
                              size_t lanes, uint8_t* dst, size_t stride) noexcept;
void wh3_emit_four_wasm_simd128(const uint64_t* w, const uint8_t* const* src, uint32_t k,
                                size_t lanes, uint8_t* dst, size_t stride) noexcept;

// Multi-stripe 0-GFNI sparse degree-5/6 bulk repair emission across 2..4 full 64 B stripes.
using Wh3EmitMultiStripesU16Fn = void (*)(const uint8_t* table, size_t ds, const uint16_t* cols,
                                          uint32_t count, uint32_t deg, uint8_t* out, size_t stride,
                                          size_t off, uint32_t num_s, bool stream_nt, bool fence_nt) noexcept;
using Wh3EmitMultiStripesU32Fn = void (*)(const uint8_t* table, size_t ds, const uint32_t* cols,
                                          uint32_t count, uint32_t deg, uint8_t* out, size_t stride,
                                          size_t off, uint32_t num_s, bool stream_nt, bool fence_nt) noexcept;
Wh3EmitMultiStripesU16Fn select_wh3_multi_stripes_u16(uint32_t isa_id) noexcept;
Wh3EmitMultiStripesU32Fn select_wh3_multi_stripes_u32(uint32_t isa_id) noexcept;

void wh3_emit_multi_stripes_u16_avx2(const uint8_t* table, size_t ds, const uint16_t* cols,
                                     uint32_t count, uint32_t deg, uint8_t* out, size_t stride,
                                     size_t off, uint32_t num_s, bool stream_nt, bool fence_nt) noexcept;
void wh3_emit_multi_stripes_u32_avx2(const uint8_t* table, size_t ds, const uint32_t* cols,
                                     uint32_t count, uint32_t deg, uint8_t* out, size_t stride,
                                     size_t off, uint32_t num_s, bool stream_nt, bool fence_nt) noexcept;
void wh3_emit_multi_stripes_u16_avx2_gfni(const uint8_t* table, size_t ds, const uint16_t* cols,
                                          uint32_t count, uint32_t deg, uint8_t* out, size_t stride,
                                          size_t off, uint32_t num_s, bool stream_nt, bool fence_nt) noexcept;
void wh3_emit_multi_stripes_u32_avx2_gfni(const uint8_t* table, size_t ds, const uint32_t* cols,
                                          uint32_t count, uint32_t deg, uint8_t* out, size_t stride,
                                          size_t off, uint32_t num_s, bool stream_nt, bool fence_nt) noexcept;
void wh3_emit_multi_stripes_u16_avx512(const uint8_t* table, size_t ds, const uint16_t* cols,
                                       uint32_t count, uint32_t deg, uint8_t* out, size_t stride,
                                       size_t off, uint32_t num_s, bool stream_nt, bool fence_nt) noexcept;
void wh3_emit_multi_stripes_u32_avx512(const uint8_t* table, size_t ds, const uint32_t* cols,
                                       uint32_t count, uint32_t deg, uint8_t* out, size_t stride,
                                       size_t off, uint32_t num_s, bool stream_nt, bool fence_nt) noexcept;
void wh3_emit_multi_stripes_u16_avx512_gfni(const uint8_t* table, size_t ds, const uint16_t* cols,
                                            uint32_t count, uint32_t deg, uint8_t* out, size_t stride,
                                            size_t off, uint32_t num_s, bool stream_nt, bool fence_nt) noexcept;
void wh3_emit_multi_stripes_u32_avx512_gfni(const uint8_t* table, size_t ds, const uint32_t* cols,
                                            uint32_t count, uint32_t deg, uint8_t* out, size_t stride,
                                            size_t off, uint32_t num_s, bool stream_nt, bool fence_nt) noexcept;
void wh3_emit_multi_stripes_u16_neon(const uint8_t* table, size_t ds, const uint16_t* cols,
                                     uint32_t count, uint32_t deg, uint8_t* out, size_t stride,
                                     size_t off, uint32_t num_s, bool stream_nt, bool fence_nt) noexcept;
void wh3_emit_multi_stripes_u32_neon(const uint8_t* table, size_t ds, const uint32_t* cols,
                                     uint32_t count, uint32_t deg, uint8_t* out, size_t stride,
                                     size_t off, uint32_t num_s, bool stream_nt, bool fence_nt) noexcept;
void wh3_emit_multi_stripes_u16_neon_pmull(const uint8_t* table, size_t ds, const uint16_t* cols,
                                           uint32_t count, uint32_t deg, uint8_t* out, size_t stride,
                                           size_t off, uint32_t num_s, bool stream_nt, bool fence_nt) noexcept;
void wh3_emit_multi_stripes_u32_neon_pmull(const uint8_t* table, size_t ds, const uint32_t* cols,
                                           uint32_t count, uint32_t deg, uint8_t* out, size_t stride,
                                           size_t off, uint32_t num_s, bool stream_nt, bool fence_nt) noexcept;
void wh3_emit_multi_stripes_u16_neon_sha3(const uint8_t* table, size_t ds, const uint16_t* cols,
                                          uint32_t count, uint32_t deg, uint8_t* out, size_t stride,
                                          size_t off, uint32_t num_s, bool stream_nt, bool fence_nt) noexcept;
void wh3_emit_multi_stripes_u32_neon_sha3(const uint8_t* table, size_t ds, const uint32_t* cols,
                                          uint32_t count, uint32_t deg, uint8_t* out, size_t stride,
                                          size_t off, uint32_t num_s, bool stream_nt, bool fence_nt) noexcept;

void wh3_emit_direct_w_scalar(const uint64_t* w_coeffs, const uint8_t* const* src_ptrs, uint32_t k, size_t num_u64_lanes, uint8_t* dst) noexcept;
void wh3_emit_direct_w_ssse3(const uint64_t* w_coeffs, const uint8_t* const* src_ptrs, uint32_t k, size_t num_u64_lanes, uint8_t* dst) noexcept;
void wh3_emit_direct_w_avx2(const uint64_t* w_coeffs, const uint8_t* const* src_ptrs, uint32_t k, size_t num_u64_lanes, uint8_t* dst) noexcept;
void wh3_emit_direct_w_avx2_gfni(const uint64_t* w_coeffs, const uint8_t* const* src_ptrs, uint32_t k, size_t num_u64_lanes, uint8_t* dst) noexcept;
void wh3_emit_direct_w_avx512(const uint64_t* w_coeffs, const uint8_t* const* src_ptrs, uint32_t k, size_t num_u64_lanes, uint8_t* dst) noexcept;
void wh3_emit_direct_w_avx512_gfni(const uint64_t* w_coeffs, const uint8_t* const* src_ptrs, uint32_t k, size_t num_u64_lanes, uint8_t* dst) noexcept;
void wh3_emit_direct_w_neon(const uint64_t* w_coeffs, const uint8_t* const* src_ptrs, uint32_t k, size_t num_u64_lanes, uint8_t* dst) noexcept;
void wh3_emit_direct_w_neon_sha3(const uint64_t* w_coeffs, const uint8_t* const* src_ptrs, uint32_t k, size_t num_u64_lanes, uint8_t* dst) noexcept;
void wh3_emit_direct_w_neon_pmull(const uint64_t* w_coeffs, const uint8_t* const* src_ptrs, uint32_t k, size_t num_u64_lanes, uint8_t* dst) noexcept;
void wh3_emit_direct_w_wasm_simd128(const uint64_t* w_coeffs, const uint8_t* const* src_ptrs, uint32_t k, size_t num_u64_lanes, uint8_t* dst) noexcept;

}  // namespace v3
}  // namespace wirehair

#endif  // WIREHAIR_V3_KERNELS_HPP
