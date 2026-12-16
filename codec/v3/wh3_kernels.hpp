// Copyright (c) 2026 Christopher A. Taylor.  All rights reserved.
// BSD-3-Clause License.
//
// Per-TU SIMD-Isolated Pure-Binary + GF(2^64) (0x1B) Kernel Table for Wirehair V3.
//
// Contract:
//   - Standard-layout POD types only (<cstddef>, <cstdint> — zero STL headers).
//   - ZERO GF(2^8) / GF(2^16) / GF(2^32) tables or Cauchy matrices anywhere.
//   - Zero inline function definitions in this header (zero weak/COMDAT leaks).
//   - Per-ISA TUs export ONLY `get_wh3_kernels_<isa>()` returning a pointer to a
//     compile-time `const Wh3KernelTable` in `.rodata` (zero `.init_array` / `__cxa_guard`).

#ifndef WIREHAIR_V3_KERNELS_HPP
#define WIREHAIR_V3_KERNELS_HPP

#include <cstddef>
#include <cstdint>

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

    uint8_t  valid;
    uint8_t  h_blk;  // ceil(h_rows / 8) <= 6
    uint8_t  f_blk;  // ceil(f_cols / 8) <= 6
    uint8_t  m_blk;  // ceil(core_dim / 8) <= 6
    uint8_t  pad[4];

    uint64_t L_core_gfni[kMaxBlk * kMaxBlk];  // m_blk x h_blk
    uint64_t W_core_gfni[kMaxBlk * kMaxBlk];  // f_blk x m_blk
    uint64_t orig_A_gfni[kMaxBlk * kMaxBlk];  // h_blk x f_blk
    uint64_t orig_B_gfni[kMaxBlk * kMaxBlk];  // h_blk x f_blk
};

// Parameterized support rule so SIMD retry-0 samplers support ALL K in 2..262,144
// with zero hardcoded `if (k == 1024)` branches.
struct Wh3SupportRule {
    uint32_t a;             // active column count [0 .. a-1] (a >= 6)
    uint32_t p;             // permanent-inactive hub count [a .. a+p-1] (p >= 4)
    uint32_t draw_w;        // 20 (for max_supp_deg==6) or 24 (for max_supp_deg==5)
    uint32_t max_supp_deg;  // 5 or 6
    uint8_t  sel_t0;        // sel < sel_t0 -> (d0_a, d0_p)
    uint8_t  sel_t1;        // sel < sel_t1 -> (d1_a, d1_p), else (d2_a, 0)
    uint8_t  d0_a;
    uint8_t  d0_p;
    uint8_t  d1_a;
    uint8_t  d1_p;
    uint8_t  d2_a;
    uint8_t  pad0;
};

template <typename ColIdx>
struct Wh3SparseStripPlanT {
    uint32_t n;
    uint32_t s;
    uint32_t h;              // 48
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
    uint32_t h2_blk;         // (2 * h) / 8 == 12
    uint32_t num_piv_runs;
    uint8_t  reindexed_d_stripe;
    uint8_t  pad_reidx[3];

    const uint32_t* pre_offsets;
    const ColIdx*   pre_cols;
    const ColIdx*   rx_supp;
    const uint32_t* rx_offsets;
    const ColIdx*   piv4_cols;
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
};

using Wh3SparseStripPlanU16 = Wh3SparseStripPlanT<uint16_t>;
using Wh3SparseStripPlanU32 = Wh3SparseStripPlanT<uint32_t>;

struct Wh3KernelTable {
    const char* name;
    uint32_t    isa_id;
    uint32_t    pad0;

    // 1. Row & 64B Payload Primitives
    void (*xor_row)(uint8_t* dst, const uint8_t* src, size_t bytes) noexcept;
    void (*xor_row_copy)(uint8_t* dst, const uint8_t* a, const uint8_t* b, size_t bytes) noexcept;
    void (*xor_64)(uint8_t* dst64, const uint8_t* src64) noexcept;
    uint64_t (*or_reduce_64)(const uint8_t* src64) noexcept;

    // 2. 8x64 Bit-Transpose & 8x8 Binary Panel Matvecs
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

    // 3. GF(2^64) (0x1B, theta = 2) Companion Primitives
    void (*gf64_mul_64)(uint8_t* dst64, const uint8_t* src64, uint64_t scalar) noexcept;
    void (*gf64_xt_64)(uint8_t* dst64, const uint8_t* src64) noexcept;
    void (*gf64_xt_xor_64)(uint8_t* dst64, const uint8_t* src64) noexcept;
    void (*gf64_xor_xt_64)(uint8_t* dst64, const uint8_t* src64) noexcept;

    // 4. Batched SipHash-2-4 & Retry-0 Support Samplers (u16 for K<=60000, u32 for K>60000)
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

    // 5. Slabbed Symbolic F & H, M4RI RREF, Reverse Tag Prop & 48-Row Krylov Pencil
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

    // 6. Whole-Strip 64B Payload Solver & Batched 5/6-Way Emitter (u16 & u32)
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
                               uint8_t* const* dst_ptrs,
                               uint8_t* dst_base,
                               size_t dst_stride,
                               size_t off,
                               size_t strip_len) noexcept;
    void (*emit_sparse_64_u32)(const uint8_t* d_stripe,
                               const uint32_t* emit_cols,
                               const uint32_t* dst_indices,
                               size_t count,
                               uint32_t max_supp_deg,
                               uint8_t* const* dst_ptrs,
                               uint8_t* dst_base,
                               size_t dst_stride,
                               size_t off,
                               size_t strip_len) noexcept;
};

// Runtime ISA selector (`isa_override == 0` -> Auto best compiled & supported ISA;
// `1..7` -> explicit WirehairV3IsaOverride; returns nullptr if unavailable on host).
const Wh3KernelTable* select_wh3_kernels(uint32_t isa_override) noexcept;

const Wh3KernelTable* get_wh3_kernels_scalar() noexcept;
const Wh3KernelTable* get_wh3_kernels_ssse3() noexcept;
const Wh3KernelTable* get_wh3_kernels_avx2() noexcept;
const Wh3KernelTable* get_wh3_kernels_avx2_gfni() noexcept;
const Wh3KernelTable* get_wh3_kernels_avx512() noexcept;
const Wh3KernelTable* get_wh3_kernels_avx512_gfni() noexcept;
const Wh3KernelTable* get_wh3_kernels_neon() noexcept;

}  // namespace v3
}  // namespace wirehair

#endif  // WIREHAIR_V3_KERNELS_HPP
