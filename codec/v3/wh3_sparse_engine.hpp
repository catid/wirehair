#pragma once

#include "wh3_internal.hpp"
#include <algorithm>
#include <cmath>
#include <cstring>

namespace wirehair_v3 {

// ============================================================================
// Unified R1 (uint16_t Flat) & R2 (uint32_t Tail-Biting Circular Ring) Engine
//   - Homogeneous D_i = W_i Y across all packet IDs [0, 2^32) (L0 O(1) bypass)
//   - Direct 52+12 uint64_t single-register closure (h = 52, b_0 = 12)
//   - Keyed 36-Bit 6x64 Feistel Bijection (384-bucket heavy sketch)
//   - 6-to-5 Masked Dummy Tapering (b in {40, 32, 16} for K < 4,096)
//   - Deduped Harm2 + Matched-Fold (p_pool = 64 for K <= 16K, 128 for K > 16K)
//   - 0B-Deg2 Zero-DSU Peeler (24b XOR + 8b deg) + 512-bit 1-ZMM Slabbed Prop
//   - Bordered-Band Row-Echelon LU (O(K) linear time up to 4M+, u_seam <= 400)
//   - Fused miss_tag WH3-1PASS Vacant-Slot Disjoint-Strip Payload Execution
//   - Exact S-TAIL Unpadded Tails for all S >= 7 (8*l > 52)
// ============================================================================

inline constexpr uint32_t WH3_CLOSURE_B0    = 12u;
inline constexpr uint32_t WH3_CLOSURE_H     = 52u;
inline constexpr uint32_t WH3_CLOSURE_AUX   = 64u; // 12 + 52
inline constexpr uint32_t WH3_MAX_DEFIC     = 52u;
inline constexpr uint32_t WH3_MAX_CLOSE_VAR = WH3_CLOSURE_AUX + WH3_MAX_DEFIC; // 116
inline constexpr uint32_t WH3_SKETCH_BANKS  = 8u;
inline constexpr uint32_t WH3_SKETCH_BKTS   = 512u; // 8 x 64 (32 KiB L1D, provable d_min >= 6!)
inline constexpr uint32_t WH3_MAX_LEFT_ROWS = 256u;

struct Wh3SparseParams {
    uint32_t K;
    uint32_t L_slots;
    uint32_t w_slots;
    uint32_t s_checks;
    uint32_t n_b;
    uint32_t b_ceil;
    uint32_t c_per_slot;
    uint32_t V_per_slot;
    uint32_t p_pool;
    uint32_t b_dummy;
    uint32_t fold_D0;
    uint32_t u_cap;
    uint32_t max_rx;
    uint32_t max_rows;
    uint32_t max_edges;
    uint32_t max_lu_ops;
    uint32_t max_left_rows;
};

inline Wh3SparseParams wh3_compute_sparse_params(
    uint32_t K,
    bool is_ring,
    uint32_t max_extra_repairs) noexcept
{
    Wh3SparseParams p{};
    p.K = K;
    if (is_ring) {
        const uint32_t min_slots = (K + 8191u) / 8192u;
        const uint32_t ceil_pow2 = wh3_bit_ceil32(min_slots < 8u ? 8u : min_slots);
        p.L_slots = ceil_pow2;
        p.w_slots = 4u;
    } else {
        p.L_slots = 1u;
        p.w_slots = 1u;
    }

    // P1-3: Enforce s >= 32 and C(s, 2) >= 2 * K so deduplicated 2-socket check pairs never exhaust!
    uint32_t s = (K + 15u) / 16u;
    if (s < 32u) s = 32u;
    while ((static_cast<uint64_t>(s) * static_cast<uint64_t>(s - 1u)) / 2ULL < 2ULL * static_cast<uint64_t>(K)) {
        ++s;
    }
    if (is_ring && (s % p.L_slots) != 0u) {
        s = ((s + p.L_slots - 1u) / p.L_slots) * p.L_slots;
    }
    p.s_checks   = s;
    p.n_b        = K + s;
    p.b_ceil     = (K + p.L_slots - 1u) / p.L_slots;
    p.c_per_slot = s / p.L_slots;
    p.V_per_slot = p.b_ceil + p.c_per_slot;

    // Permanent pool & Matched-Fold cap certified by E1f Table 4.2:
    if (K < 1024u) {
        p.p_pool = 32u;
    } else if (K <= 16384u) {
        p.p_pool = 64u;
    } else {
        p.p_pool = 128u;
    }
    if (p.p_pool > K / 4u) p.p_pool = K / 4u;

    // P1-1: Dedicated collision-free dummy pool (b_dummy = 64, e_dummy = 2) on small R1 (K < 4096)
    p.b_dummy = (!is_ring && K < 4096u) ? 64u : 0u;
    p.fold_D0 = (K <= 4096u) ? 64u : ((K <= 60000u) ? 256u : 512u);

    if (!is_ring) {
        p.u_cap = (K / 8u) + 384u;
    } else {
        p.u_cap = p.L_slots * 184u + p.p_pool + 512u;
    }
    if (p.u_cap > p.n_b) p.u_cap = p.n_b;

    p.max_rx    = K + max_extra_repairs;
    p.max_rows  = p.max_rx + p.s_checks;
    const uint32_t deg_mult = (K >= 16384u) ? 9u : 12u;
    // P1-4: Generous +32768 edge headroom for high-degree small-K subsets (e.g. 75-repair K=288 12,648-edge witness)
    p.max_edges = deg_mult * p.max_rx + 3u * p.n_b + 32768u;

    const uint64_t lu_mult = is_ring ? 360ULL : 180ULL;
    const uint64_t lu_est  = static_cast<uint64_t>(p.u_cap) * lu_mult + 16384ULL;
    p.max_lu_ops = (lu_est > 38000000ULL) ? 38000000u : static_cast<uint32_t>(lu_est);

    const uint32_t avail_left = max_extra_repairs + WH3_MAX_DEFIC;
    p.max_left_rows = (avail_left < WH3_MAX_LEFT_ROWS) ? avail_left : WH3_MAX_LEFT_ROWS;
    return p;
}

// Fixed-capacity Matched-Fold degree table (D0 <= 512 => <= 516 entries, 0 heap!)
struct Wh3DegreeTable {
    uint16_t degs[520];
    uint64_t cdf_u64[520]; // Scaled to [0, 2^53) for exact integer comparison
    uint8_t  top8_lut[256]; // Exact O(1) direct index when top 8 bits uniquely determine degree (>96% hit!)
    uint32_t count;

    void init(uint32_t D0, double alpha0) noexcept {
        const double J_target = 0.5 * (1.0 - alpha0);
        double lo = 0.002, hi = 0.020;
        for (int it = 0; it < 70; ++it) {
            const double mid = 0.5 * (lo + hi);
            const double b0  = 1.0 - mid;
            if (mid * (-std::log(mid) - b0) / (b0 * b0) > J_target) {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        const double c    = 0.5 * (lo + hi);
        const double lam  = (1.0 - c) / (1.0 + c);
        const double lam2 = lam * lam;
        const double target_mean = std::log(1.0 / c) / alpha0;

        double A_prev = 1.0;
        double A_cur  = 0.5 * (1.0 + lam2);
        double s      = 0.0;
        double m_part = 0.0;
        count = 0u;

        constexpr double kScale53 = 9007199254740992.0; // 2^53
        for (uint32_t d = 2u; d <= D0; ++d) {
            const double aval = (d == 2u) ? 1.0 : A_cur;
            if (d >= 3u) {
                const double j = static_cast<double>(d - 2u);
                const double A_next = ((j + 0.5) * (1.0 + lam2) * A_cur - j * lam2 * A_prev) / (j + 1.0);
                A_prev = A_cur;
                A_cur  = A_next;
            }
            const double prob = (lam * aval) / (alpha0 * static_cast<double>(d) * static_cast<double>(d - 1u));
            s += prob;
            m_part += static_cast<double>(d) * prob;
            degs[count] = static_cast<uint16_t>(d);
            const double clamped = (s >= 1.0) ? 1.0 : s;
            cdf_u64[count] = static_cast<uint64_t>(clamped * kScale53);
            ++count;
        }

        const double p_rem = (1.0 - s > 1e-12) ? (1.0 - s) : 0.0;
        if (p_rem > 0.0) {
            const double exact_fold = (target_mean - m_part) / p_rem;
            const int f_floor = static_cast<int>(std::floor(exact_fold));
            const uint32_t d_lo = (f_floor > static_cast<int>(D0 + 1u))
                ? static_cast<uint32_t>(f_floor)
                : (D0 + 1u);
            double frac_hi = exact_fold - static_cast<double>(d_lo);
            if (frac_hi < 0.0) frac_hi = 0.0;
            if (frac_hi > 1.0) frac_hi = 1.0;
            if (frac_hi > 1e-9) {
                const double c1 = s + p_rem * (1.0 - frac_hi);
                degs[count]     = static_cast<uint16_t>(d_lo);
                cdf_u64[count]  = static_cast<uint64_t>((c1 >= 1.0 ? 1.0 : c1) * kScale53);
                ++count;
                degs[count]     = static_cast<uint16_t>(d_lo + 1u);
                cdf_u64[count]  = static_cast<uint64_t>(kScale53);
                ++count;
            } else {
                degs[count]     = static_cast<uint16_t>(d_lo);
                cdf_u64[count]  = static_cast<uint64_t>(kScale53);
                ++count;
            }
        }
        if (count > 0u) {
            cdf_u64[count - 1u] = (1ULL << 53);
        }
        auto lower_idx = [&](uint64_t v) noexcept -> uint32_t {
            uint32_t l = 0u, h = count - 1u;
            while (l < h) {
                const uint32_t m = (l + h) >> 1;
                if (v <= cdf_u64[m]) h = m; else l = m + 1u;
            }
            return l;
        };
        for (uint32_t b = 0u; b < 256u; ++b) {
            const uint32_t i_lo = lower_idx(static_cast<uint64_t>(b) << 45);
            const uint32_t i_hi = lower_idx((static_cast<uint64_t>(b + 1u) << 45) - 1ULL);
            top8_lut[b] = (i_lo == i_hi && i_lo < 255u) ? static_cast<uint8_t>(i_lo) : 0xFFu;
        }
    }

    inline uint32_t sample_deg(Wh3SplitMix64& rng) const noexcept {
        const uint64_t u53  = rng.next() >> 11;
        const uint8_t  fast = top8_lut[static_cast<uint32_t>(u53 >> 45)];
        if (fast != 0xFFu) return degs[fast];
        uint32_t lo = 0u, hi = count - 1u;
        while (lo < hi) {
            const uint32_t mid = (lo + hi) >> 1;
            if (u53 <= cdf_u64[mid]) {
                hi = mid;
            } else {
                lo = mid + 1u;
            }
        }
        return degs[lo];
    }
};

// Seed-fixed shared code parameters (identical on Encoder and Decoder for a given (K, seed))
template <typename ColIdx, bool IsRing>
struct Wh3CodeStatic {
    Wh3SparseParams p;
    uint64_t        rotor_key;
    uint64_t        sketch_key;
    uint64_t        mask_key;
    uint64_t        chk_seed;
    Wh3DegreeTable  dtbl;

    // 52+12 Closure matrices:
    //   R0_mat[12][6]  : 12 x 384 binary global projection
    //   RH_mat[52][6]  : 52 x 384 heavy binary projection
    //   T_mat[52]      : 52 x 52 binary constant matrix (low 52 bits)
    uint64_t        R0_mat[WH3_CLOSURE_B0][WH3_SKETCH_BANKS];
    uint64_t        RH_mat[WH3_CLOSURE_H][WH3_SKETCH_BANKS];
    uint64_t        T_mat[WH3_CLOSURE_H];

    uint8_t*        is_perm;        // [n_b]
    ColIdx*         perm_cols;      // [p_pool]

    // Active pool indexing (strictly real non-permanent columns < n_b; 0 dummy sentinels!):
    //   - Flat (!IsRing): flat_act_cols[0 .. n_b - p_pool - 1]
    //   - Ring (IsRing) : slot_act_off[0 .. L_slots], slot_act_cols[0 .. n_b - p_pool - 1]
    uint32_t        flat_pool_len;
    ColIdx*         flat_act_cols;
    uint32_t*       slot_act_off;   // [L_slots + 1]
    ColIdx*         slot_act_cols;  // [n_b - p_pool]

    // Prebuilt s_checks LDPC check rows CSR (generated once at init!)
    uint32_t*       chk_row_off;    // [s_checks + 1]
    ColIdx*         chk_edges;      // [<= 3 * n_b + 1024]
};

template <typename ColIdx, bool IsRing>
struct Wh3SolveWorkspace {
    uint32_t  max_workers;
    uint32_t  strip_cap;       // 64B (1 ZMM) normally, or 16B (1 XMM L3-resident) on multi-worker R2 Ring!
    uint32_t  q_cap;

    // Dynamic combined CSR (N_rx packet rows + s_checks LDPC rows)
    uint32_t* row_edge_off;    // [max_rows + 1]
    ColIdx*   edge_list_col;   // [max_edges]
    uint64_t* row_init_tag;    // [max_rows]

    // Peel & Inactivation output
    uint32_t  p0_count;
    uint32_t  u_count;
    uint32_t  q_count;
    uint32_t  d_defic;
    uint32_t* piv_row;         // [n_b]
    ColIdx*   piv_col;         // [n_b]
    ColIdx*   inact_cols;      // [u_cap]
    uint32_t* res_rows;        // [q_cap]

    // Bordered-band LU output
    uint32_t  lu_op_count;
    uint32_t* lu_src;          // [max_lu_ops]
    uint32_t* lu_dst;          // [max_lu_ops]
    uint32_t  bres_words;
    uint64_t* bres_echelon;    // [q_cap * ceil(u_cap / 64)] kept in row-echelon form for fast back-sub!
    int32_t*  inact_piv_row;   // [u_cap] (-1 if free inactive, else echelon row index in [0..q_count))
    uint32_t  free_inact_cols[WH3_MAX_DEFIC];
    uint32_t  left_row_count;
    uint32_t  left_res_rows[WH3_MAX_LEFT_ROWS];

    // Column affine maps: X_all[c] = X_part[c] ^ (total_free[c] * X_free) ^ (total_tag[c] * A)
    uint64_t* total_tag;       // [n_b]
    uint64_t* total_free;      // [n_b]

    // Precompiled (64 + d_defic) closure inverse over GF(2^64) and unconditional portable Wh3U128 S-TAIL GF(2^D)
    uint32_t  n_close_vars;    // 64 + d_defic
    uint32_t  n_close_rows;    // 12 + left_row_count + 52
    uint32_t  close_piv_rows64[WH3_MAX_CLOSE_VAR];
    uint64_t  M64_inv[WH3_MAX_CLOSE_VAR * WH3_MAX_CLOSE_VAR];
    uint32_t  close_piv_rows_tail[WH3_MAX_CLOSE_VAR];
    Wh3U128   Mtail_inv[WH3_MAX_CLOSE_VAR * WH3_MAX_CLOSE_VAR];

    // Decoder missing-systematic target rows (e_missing <= K)
    uint32_t  e_missing;
    uint32_t* miss_sys_ids;    // [K]
    uint32_t* miss_tap_off;    // [K + 1]
    ColIdx*   miss_tap_cols;   // [<= 10 * K + 1024]
    uint64_t* miss_fused_tag;  // [K]
    uint64_t* miss_fused_free; // [K]

    // Shared multi-stage transient scratch slab (Stage 1.0 -> Stage 1.1 -> Stage 1.2 -> Stage 2 workers!)
    uint8_t*  work_slab;
    size_t    work_slab_bytes;
    size_t    worker_slice_bytes;
};

template <typename ColIdx, bool IsRing>
struct Wh3SparseEncoder {
    Wh3CodeStatic<ColIdx, IsRing>     code;
    Wh3SolveWorkspace<ColIdx, IsRing> ws;
    uint8_t*                          prepared_Y;   // [(n_b + b_dummy) * block_bytes]
    uint8_t*                          pad_last_blk; // [block_bytes]
};

template <typename ColIdx, bool IsRing>
struct Wh3SparseDecoder {
    Wh3CodeStatic<ColIdx, IsRing>     code;
    Wh3SolveWorkspace<ColIdx, IsRing> ws;
};

// Compute adaptive Stage 2 strip width & capped active workers so multi-thread R2 stays L3-hot and <= ~1.20x RAM!
inline void wh3_plan_strip_workers(
    bool is_ring,
    uint32_t S,
    uint32_t req_workers,
    uint32_t& out_strip_cap,
    uint32_t& out_eff_workers) noexcept
{
    uint32_t nl = 0u, tb = 0u;
    wh3_split_sparse_lanes(S, nl, tb);
    const uint32_t std_bytes = nl * 8u;
    if (is_ring && req_workers > 1u && std_bytes >= 32u) {
        out_strip_cap = 16u; // 2 x uint64_t (128-bit XMM): 4x smaller per-worker strip_X, L3-resident!
        const uint32_t tot_strips = ((std_bytes + 15u) / 16u) + ((tb > 0u) ? 1u : 0u);
        uint32_t cap_w = (req_workers < 16u) ? req_workers : 16u;
        if (tot_strips < cap_w) cap_w = tot_strips;
        out_eff_workers = (cap_w > 0u) ? cap_w : 1u;
    } else {
        out_strip_cap = 64u;
        const uint32_t tot_strips = ((std_bytes + 63u) / 64u) + ((tb > 0u) ? 1u : 0u);
        out_eff_workers = (req_workers > 1u) ? ((tot_strips < req_workers) ? tot_strips : req_workers) : 1u;
        if (out_eff_workers == 0u) out_eff_workers = 1u;
    }
}

// Compute exact Stage 1.0 / 1.1 / 1.2 / 2 transient work_slab requirement
template <typename ColIdx>
inline bool wh3_compute_work_slab_bytes(
    const Wh3SparseParams& p,
    uint32_t q_cap,
    uint32_t max_workers,
    uint32_t strip_cap,
    bool has_tail,
    size_t& out_work_slab_bytes,
    size_t& out_worker_slice_bytes) noexcept
{
    // Stage 1.0: precode pair dedup hash table + rem_deg + chk_cnt + chk_par + slot_pools + col_c1 + col_c2 + hcdf/slot offsets
    size_t s10 = 0u;
    const uint32_t h_pair = wh3_bit_ceil32(2u * p.K + 64u);
    if (!Wh3Arena::add_bytes_checked(s10, h_pair, sizeof(uint64_t))) return false;
    if (!Wh3Arena::add_bytes_checked(s10, p.n_b + p.b_dummy + 16u, sizeof(uint32_t))) return false;
    if (!Wh3Arena::add_bytes_checked(s10, 3u * static_cast<size_t>(p.s_checks), sizeof(uint32_t))) return false;
    if (!Wh3Arena::add_bytes_checked(s10, 2u * static_cast<size_t>(p.n_b) + static_cast<size_t>(p.L_slots) * (2u * p.b_ceil + 64u), sizeof(uint32_t))) return false;
    if (!Wh3Arena::add_bytes_checked(s10, 2u * static_cast<size_t>(p.K), sizeof(uint32_t))) return false;
    if (!Wh3Arena::add_bytes_checked(s10, 1032u, sizeof(double))) return false;
    if (!Wh3Arena::add_bytes_checked(s10, 3u * static_cast<size_t>(p.L_slots + 8u), sizeof(uint32_t))) return false;

    // Stage 1.1: 0B-Deg2 reverse CSR & O(K) deg1 + deg2 queues
    size_t s11 = 0u;
    if (!Wh3Arena::add_bytes_checked(s11, p.n_b + 1u, sizeof(uint32_t))) return false; // col_start
    if (!Wh3Arena::add_bytes_checked(s11, p.n_b, sizeof(uint32_t))) return false;      // col_deg
    if (!Wh3Arena::add_bytes_checked(s11, p.max_edges + 4u, sizeof(uint32_t))) return false; // col_edges
    if (!Wh3Arena::add_bytes_checked(s11, p.max_rows, sizeof(uint32_t))) return false; // row_state
    if (!Wh3Arena::add_bytes_checked(s11, p.n_b, sizeof(uint8_t))) return false;       // col_state
    if (!Wh3Arena::add_bytes_checked(s11, p.max_rows, sizeof(uint8_t))) return false;  // row_pivoted
    if (!Wh3Arena::add_bytes_checked(s11, 2u * static_cast<size_t>(p.max_rows) + 16u, sizeof(uint32_t))) return false; // fifo + deg2_q
    if (!Wh3Arena::add_bytes_checked(s11, p.n_b, sizeof(ColIdx))) return false;        // prio_order

    // Stage 1.2: 512-bit (64 B) slabbed symbolic propagation + nz_flag[n_b]
    size_t s12 = 0u;
    if (!Wh3Arena::add_bytes_checked(s12, p.n_b, 64u)) return false;
    if (!Wh3Arena::add_bytes_checked(s12, p.n_b + 64u, sizeof(uint8_t))) return false;

    const size_t max_c_rows   = WH3_CLOSURE_B0 + static_cast<size_t>(p.max_left_rows) + WH3_CLOSURE_H + 8u;
    size_t s12b = 0u;
    if (!Wh3Arena::add_bytes_checked(s12b, q_cap + 16u, sizeof(uint64_t))) return false; // r_tag
    if (!Wh3Arena::add_bytes_checked(s12b, q_cap + 16u, sizeof(uint32_t))) return false; // first_word
    if (!Wh3Arena::add_bytes_checked(s12b, q_cap + 16u, sizeof(uint32_t))) return false; // last_word
    if (!Wh3Arena::add_bytes_checked(s12b, 2u * static_cast<size_t>(p.u_cap) + 16u, sizeof(uint64_t))) return false; // inact_tag + inact_free
    if (!Wh3Arena::add_bytes_checked(s12b, 2u * WH3_SKETCH_BKTS + 16u, sizeof(uint64_t))) return false; // bkt_tag + bkt_free
    if (!Wh3Arena::add_bytes_checked(s12b, 3u * max_c_rows + 16u, sizeof(uint64_t))) return false; // tmp C0_lo/C0_hi/C1_lo

    // Stage 1.3: Closure Gauss-Jordan augmented matrix (n_rows <= 64 + p.max_left_rows <= 320, n_var <= 116)
    const size_t max_c_stride = WH3_MAX_CLOSE_VAR + max_c_rows + 8u;
    const size_t elem_sz      = has_tail ? sizeof(Wh3U128) : sizeof(uint64_t);
    const size_t s13          = max_c_rows * max_c_stride * elem_sz +
                                max_c_rows * max_c_stride * sizeof(uint64_t) +
                                8u * max_c_rows * sizeof(uint64_t) + 4096u;

    // Stage 2: per-worker `strip_cap`-byte strip workspace
    const size_t close_rhs_rows = WH3_CLOSURE_B0 + static_cast<size_t>(p.max_left_rows) + WH3_CLOSURE_H + 8u;
    size_t w_slice = 0u;
    if (!Wh3Arena::add_bytes_checked(w_slice, p.n_b, strip_cap)) return false;
    if (!Wh3Arena::add_bytes_checked(w_slice, q_cap, strip_cap)) return false;
    if (!Wh3Arena::add_bytes_checked(w_slice, WH3_SKETCH_BKTS, strip_cap)) return false;
    if (!Wh3Arena::add_bytes_checked(w_slice, 8u * 256u, strip_cap)) return false;
    if (!Wh3Arena::add_bytes_checked(w_slice, close_rhs_rows + 256u, strip_cap)) return false;
    w_slice = Wh3Arena::align_up(w_slice, 64u);
    out_worker_slice_bytes = w_slice;

    if (max_workers > (~size_t(0)) / w_slice) return false;
    const size_t s2 = static_cast<size_t>(max_workers) * w_slice;

    size_t mx = s10;
    if (s11  > mx) mx = s11;
    if (s12  > mx) mx = s12;
    if (s12b > mx) mx = s12b;
    if (s13  > mx) mx = s13;
    if (s2   > mx) mx = s2;
    out_work_slab_bytes = Wh3Arena::align_up(mx, 64u);
    return true;
}

template <typename ColIdx, bool IsRing>
bool wh3_layout_sparse_common(
    const Wh3SparseParams& p,
    uint32_t max_workers,
    uint32_t strip_cap,
    bool has_tail,
    bool is_decoder,
    Wh3Arena* arena,
    Wh3CodeStatic<ColIdx, IsRing>* code,
    Wh3SolveWorkspace<ColIdx, IsRing>* ws,
    size_t& total_bytes) noexcept
{
    const uint32_t chk_edge_cap = 3u * p.n_b + 1024u;
    const uint32_t q_cap = p.u_cap + (p.max_rx - p.K) + 16u;
    const uint32_t bres_words = (p.u_cap + 63u) / 64u;

    auto take = [&](auto** ptr_out, size_t count) -> bool {
        using ElemT = std::remove_pointer_t<std::remove_pointer_t<decltype(ptr_out)>>;
        if (!Wh3Arena::add_bytes_checked(total_bytes, count, sizeof(ElemT))) return false;
        if (arena != nullptr) {
            *ptr_out = arena->alloc_array<ElemT>(count);
            if (count > 0u && *ptr_out == nullptr) return false;
        }
        return true;
    };

    ColIdx* dummy_c = nullptr;
    uint32_t* dummy_u32 = nullptr;
    int32_t* dummy_i32 = nullptr;
    uint64_t* dummy_u64 = nullptr;
    uint8_t* dummy_u8 = nullptr;

    if (!take(code ? &code->is_perm : &dummy_u8, p.n_b)) return false;
    if (!take(code ? &code->perm_cols : &dummy_c, p.p_pool)) return false;
    if constexpr (!IsRing) {
        if (!take(code ? &code->flat_act_cols : &dummy_c, p.n_b - p.p_pool)) return false;
    } else {
        if (!take(code ? &code->slot_act_off : &dummy_u32, p.L_slots + 1u)) return false;
        if (!take(code ? &code->slot_act_cols : &dummy_c, p.n_b - p.p_pool)) return false;
    }
    if (!take(code ? &code->chk_row_off : &dummy_u32, p.s_checks + 1u)) return false;
    if (!take(code ? &code->chk_edges : &dummy_c, chk_edge_cap)) return false;

    if (!take(ws ? &ws->row_edge_off : &dummy_u32, p.max_rows + 1u)) return false;
    if (!take(ws ? &ws->edge_list_col : &dummy_c, p.max_edges)) return false;
    if (!take(ws ? &ws->row_init_tag : &dummy_u64, p.max_rows)) return false;

    if (!take(ws ? &ws->piv_row : &dummy_u32, p.n_b)) return false;
    if (!take(ws ? &ws->piv_col : &dummy_c, p.n_b)) return false;
    if (!take(ws ? &ws->inact_cols : &dummy_c, p.u_cap)) return false;
    if (!take(ws ? &ws->res_rows : &dummy_u32, q_cap)) return false;

    if (!take(ws ? &ws->lu_src : &dummy_u32, p.max_lu_ops)) return false;
    if (!take(ws ? &ws->lu_dst : &dummy_u32, p.max_lu_ops)) return false;
    if (!take(ws ? &ws->bres_echelon : &dummy_u64, static_cast<size_t>(q_cap) * bres_words)) return false;
    if (!take(ws ? &ws->inact_piv_row : &dummy_i32, p.u_cap)) return false;

    if (!take(ws ? &ws->total_tag : &dummy_u64, p.n_b)) return false;
    if (!take(ws ? &ws->total_free : &dummy_u64, p.n_b)) return false;

    if (is_decoder) {
        const uint32_t miss_mult = (p.K >= 16384u) ? 9u : 12u;
        if (!take(ws ? &ws->miss_sys_ids : &dummy_u32, p.K)) return false;
        if (!take(ws ? &ws->miss_tap_off : &dummy_u32, p.K + 1u)) return false;
        if (!take(ws ? &ws->miss_tap_cols : &dummy_c, miss_mult * static_cast<size_t>(p.K) + 16384u)) return false;
        if (!take(ws ? &ws->miss_fused_tag : &dummy_u64, p.K)) return false;
        if (!take(ws ? &ws->miss_fused_free : &dummy_u64, p.K)) return false;
    }

    size_t slab_bytes = 0u, w_slice = 0u;
    if (!wh3_compute_work_slab_bytes<ColIdx>(p, q_cap, max_workers, strip_cap, has_tail, slab_bytes, w_slice)) return false;
    if (!take(ws ? &ws->work_slab : &dummy_u8, slab_bytes)) return false;

    if (ws != nullptr) {
        ws->max_workers        = max_workers;
        ws->strip_cap          = strip_cap;
        ws->q_cap              = q_cap;
        ws->bres_words         = bres_words;
        ws->work_slab_bytes    = slab_bytes;
        ws->worker_slice_bytes = w_slice;
    }
    return true;
}

// Initialize seed-fixed static code structure (R_0, R_H, T, perm_cols, active pools, Deduped Harm2 LDPC checks)
template <typename ColIdx, bool IsRing>
bool wh3_init_code_static(
    Wh3CodeStatic<ColIdx, IsRing>& code,
    const Wh3SparseParams& p,
    uint32_t seed32,
    uint8_t* work_slab,
    size_t work_slab_bytes) noexcept
{
    code.p = p;
    const uint64_t root_seed = (static_cast<uint64_t>(seed32) * 0x9E3779B97F4A7C15ULL) ^
                               (static_cast<uint64_t>(p.K) * 0xBF58476D1CE4E5B9ULL) ^
                               0x5748563332303236ULL;
    Wh3SplitMix64 srng(root_seed);
    code.rotor_key  = srng.next();
    code.sketch_key = srng.next();
    code.mask_key   = srng.next();
    code.chk_seed   = srng.next();

    for (uint32_t b = 0; b < WH3_CLOSURE_B0; ++b) {
        for (uint32_t bk = 0; bk < WH3_SKETCH_BANKS; ++bk) {
            code.R0_mat[b][bk] = srng.next();
        }
    }

    // P1-2: Embed exact 49-row parity-augmented 2-error-correcting BCH `(1, v_c, v_c^3)` linear functionals
    // directly into `RH_mat[0..48]` across the 8x64 one-hot GF(2^24)^* cube banks (provable d_min >= 6 over F_2!),
    // plus 3 seeded random full-sketch projections in `RH_mat[49..51]`:
    static constexpr uint64_t kBitPosMask6[6] = {
        0xAAAAAAAAAAAAAAAAULL,
        0xCCCCCCCCCCCCCCCCULL,
        0xF0F0F0F0F0F0F0F0ULL,
        0xFF00FF00FF00FF00ULL,
        0xFFFF0000FFFF0000ULL,
        0xFFFFFFFF00000000ULL
    };
    std::memset(code.RH_mat, 0, sizeof(code.RH_mat));
    code.RH_mat[0][0] = ~0ULL; // Bank-0 total parity = |T| mod 2 (excludes odd weights 1, 3, 5!)
    for (uint32_t bit_i = 0; bit_i < 24u; ++bit_i) {
        code.RH_mat[1u + bit_i][bit_i / 6u]        = kBitPosMask6[bit_i % 6u]; // 24 bits of v_c
        code.RH_mat[25u + bit_i][4u + (bit_i / 6u)] = kBitPosMask6[bit_i % 6u]; // 24 bits of v_c^3
    }
    for (uint32_t k = 49u; k < WH3_CLOSURE_H; ++k) {
        for (uint32_t bk = 0; bk < WH3_SKETCH_BANKS; ++bk) {
            code.RH_mat[k][bk] = srng.next();
        }
    }
    for (uint32_t k = 0; k < WH3_CLOSURE_H; ++k) {
        code.T_mat[k] = srng.next() & ((1ULL << WH3_CLOSURE_H) - 1ULL);
    }

    code.dtbl.init(p.fold_D0, static_cast<double>(p.K) / static_cast<double>(p.n_b));

    std::memset(code.is_perm, 0, p.n_b);
    for (uint32_t j = 0; j < p.p_pool; ++j) {
        uint32_t pc = static_cast<uint32_t>((static_cast<uint64_t>(j) * p.K) / p.p_pool);
        while (code.is_perm[pc] != 0u) {
            pc = (pc + 1u) % p.K;
        }
        code.is_perm[pc]  = 1u;
        code.perm_cols[j] = static_cast<ColIdx>(pc);
    }

    auto src_slot = [&](uint32_t c) noexcept -> uint32_t {
        if constexpr (!IsRing) {
            (void)c;
            return 0u;
        } else {
            return ((p.K % p.L_slots) == 0u)
                ? (c / (p.K / p.L_slots))
                : static_cast<uint32_t>((static_cast<uint64_t>(c) * p.L_slots) / p.K);
        }
    };

    // P1-7: Enforce true `work_slab_bytes` capacity (never unbounded (~size_t(0)) >> 1)!
    Wh3Arena tmp{work_slab, work_slab_bytes, 0u};

    if constexpr (!IsRing) {
        // P1-1: Strictly real non-permanent columns `c < p.n_b` (0 dummy sentinels inside flat_act_cols!)
        uint32_t idx = 0u;
        for (uint32_t c = 0; c < p.n_b; ++c) {
            if (!code.is_perm[c]) {
                code.flat_act_cols[idx++] = static_cast<ColIdx>(c);
            }
        }
        code.flat_pool_len = idx;
    } else {
        for (uint32_t sl = 0; sl <= p.L_slots; ++sl) code.slot_act_off[sl] = 0u;
        for (uint32_t c = 0; c < p.K; ++c) {
            if (!code.is_perm[c]) ++code.slot_act_off[src_slot(c) + 1u];
        }
        for (uint32_t sl = 0; sl < p.L_slots; ++sl) {
            code.slot_act_off[sl + 1u] += p.c_per_slot;
            code.slot_act_off[sl + 1u] += code.slot_act_off[sl];
        }
        uint32_t* cur_off = tmp.alloc_array<uint32_t>(p.L_slots + 2u);
        if (!cur_off) return false;
        for (uint32_t sl = 0; sl < p.L_slots; ++sl) cur_off[sl] = code.slot_act_off[sl];
        for (uint32_t c = 0; c < p.K; ++c) {
            if (!code.is_perm[c]) {
                const uint32_t sl = src_slot(c);
                code.slot_act_cols[cur_off[sl]++] = static_cast<ColIdx>(c);
            }
        }
        for (uint32_t sl = 0; sl < p.L_slots; ++sl) {
            for (uint32_t loc = 0; loc < p.c_per_slot; ++loc) {
                code.slot_act_cols[cur_off[sl]++] = static_cast<ColIdx>(p.K + sl * p.c_per_slot + loc);
            }
        }
    }

    // Build Deduped Harm2 LDPC Check CSR in O(n_b) zero-heap time using work_slab!
    const uint32_t h_pair = wh3_bit_ceil32(2u * p.K + 64u);
    uint64_t* pair_ht     = tmp.alloc_array<uint64_t>(h_pair);
    uint32_t* rem_deg     = tmp.alloc_array<uint32_t>(p.s_checks);
    uint32_t* chk_cnt     = tmp.alloc_array<uint32_t>(p.s_checks);
    double*   hcdf        = tmp.alloc_array<double>(1025u);
    uint32_t* pool_off    = tmp.alloc_array<uint32_t>(p.L_slots + 2u);
    uint32_t* fill_ptr    = tmp.alloc_array<uint32_t>(p.L_slots + 2u);
    if (!pair_ht || !rem_deg || !chk_cnt || !hcdf || !pool_off || !fill_ptr) return false;
    std::memset(pair_ht, 0xFF, static_cast<size_t>(h_pair) * sizeof(uint64_t));
    std::memset(chk_cnt, 0, static_cast<size_t>(p.s_checks) * sizeof(uint32_t));

    hcdf[0] = hcdf[1] = 0.0;
    {
        constexpr double c_h = 0.007406;
        constexpr double b0  = 1.0 - c_h;
        double hsum = 0.0, pw = 1.0;
        for (int d = 2; d <= 1024; ++d) {
            hsum += pw / static_cast<double>(d);
            hcdf[d] = hsum;
            pw *= b0;
        }
        for (int d = 2; d <= 1024; ++d) hcdf[d] /= hsum;
    }

    Wh3SplitMix64 crng(code.chk_seed);
    uint64_t raw_sum = 0ULL;
    for (uint32_t r = 0; r < p.s_checks; ++r) {
        const double u = static_cast<double>(crng.next() >> 11) * (1.0 / 9007199254740992.0);
        uint32_t lo = 2u, hi = 1024u;
        while (lo < hi) {
            const uint32_t mid = (lo + hi) >> 1;
            if (u <= hcdf[mid]) hi = mid; else lo = mid + 1u;
        }
        rem_deg[r] = lo;
        raw_sum += lo;
    }
    const uint64_t target_sockets = 2ULL * static_cast<uint64_t>(p.n_b);
    uint64_t cur_sum = 0ULL;
    for (uint32_t r = 0; r < p.s_checks; ++r) {
        const uint32_t scaled = static_cast<uint32_t>((static_cast<uint64_t>(rem_deg[r]) * target_sockets) / raw_sum);
        rem_deg[r] = (scaled >= 2u) ? scaled : 2u;
        cur_sum += rem_deg[r];
    }
    while (cur_sum < target_sockets) {
        ++rem_deg[crng.bound(p.s_checks)];
        ++cur_sum;
    }

    uint32_t* chk_par = tmp.alloc_array<uint32_t>(p.s_checks);
    if (!chk_par) return false;
    for (uint32_t r = 0; r < p.s_checks; ++r) {
        ++chk_cnt[r]; // diagonal X[K + r]
        if (rem_deg[r] > 0u) --rem_deg[r];
        chk_par[r] = UINT32_MAX;
        if (r > 0u && (r % 64u) != 0u) {
            uint32_t par = 0u;
            if constexpr (IsRing) {
                const uint32_t sl  = r / p.c_per_slot;
                const uint32_t lim = (sl + 1u < p.w_slots) ? (sl + 1u) : p.w_slots;
                const uint32_t back = (sl == 0u) ? 0u : crng.bound(lim);
                const uint32_t psl  = sl - back;
                const uint32_t max_loc = (psl == sl) ? (r % p.c_per_slot) : p.c_per_slot;
                par = (max_loc > 0u) ? (psl * p.c_per_slot + crng.bound(max_loc)) : (r - 1u);
            } else {
                par = crng.bound(r);
            }
            chk_par[r] = par;
            ++chk_cnt[par];
            if (rem_deg[par] > 0u) --rem_deg[par];
        }
    }

    for (uint32_t sl = 0; sl <= p.L_slots; ++sl) pool_off[sl] = 0u;
    for (uint32_t r = 0; r < p.s_checks; ++r) {
        const uint32_t csl = IsRing ? (r / p.c_per_slot) : 0u;
        for (uint32_t k = 0; k < rem_deg[r]; ++k) {
            const uint32_t ssl = IsRing ? ((csl + p.L_slots - (k % p.w_slots)) & (p.L_slots - 1u)) : 0u;
            ++pool_off[ssl + 1u];
        }
    }
    const uint32_t min_per_slot = 2u * p.b_ceil + 32u;
    for (uint32_t sl = 0; sl < p.L_slots; ++sl) {
        if (pool_off[sl + 1u] < min_per_slot) pool_off[sl + 1u] = min_per_slot;
        pool_off[sl + 1u] += pool_off[sl];
    }
    uint32_t* slot_pools = tmp.alloc_array<uint32_t>(pool_off[p.L_slots]);
    if (!slot_pools) return false;
    for (uint32_t sl = 0; sl < p.L_slots; ++sl) fill_ptr[sl] = pool_off[sl];
    for (uint32_t r = 0; r < p.s_checks; ++r) {
        const uint32_t csl = IsRing ? (r / p.c_per_slot) : 0u;
        for (uint32_t k = 0; k < rem_deg[r]; ++k) {
            const uint32_t ssl = IsRing ? ((csl + p.L_slots - (k % p.w_slots)) & (p.L_slots - 1u)) : 0u;
            slot_pools[fill_ptr[ssl]++] = r;
        }
    }
    for (uint32_t sl = 0; sl < p.L_slots; ++sl) {
        while (fill_ptr[sl] < pool_off[sl + 1u]) {
            // P0-2: Strictly sequenced RNG draws (slot draw first, local draw second!)
            uint32_t r = 0u;
            if constexpr (IsRing) {
                const uint32_t d_sl = crng.bound(p.w_slots);
                const uint32_t loc  = crng.bound(p.c_per_slot);
                r = ((sl + d_sl) & (p.L_slots - 1u)) * p.c_per_slot + loc;
            } else {
                r = crng.bound(p.s_checks);
            }
            slot_pools[fill_ptr[sl]++] = r;
        }
        const uint32_t beg = pool_off[sl];
        const uint32_t len = pool_off[sl + 1u] - beg;
        for (uint32_t i = len - 1u; i > 0u; --i) {
            const uint32_t j = crng.bound(i + 1u);
            const uint32_t tv = slot_pools[beg + i];
            slot_pools[beg + i] = slot_pools[beg + j];
            slot_pools[beg + j] = tv;
        }
        fill_ptr[sl] = beg;
    }

    // Assign deduplicated 2-socket check pair {c1, c2} to each primary column col in [0, K)
    uint32_t* col_c1 = tmp.alloc_array<uint32_t>(p.K);
    uint32_t* col_c2 = tmp.alloc_array<uint32_t>(p.K);
    if (!col_c1 || !col_c2) return false;
    const uint32_t ht_mask = h_pair - 1u;
    auto try_insert_pair = [&](uint32_t a, uint32_t b) noexcept -> bool {
        const uint32_t lo = (a < b) ? a : b;
        const uint32_t hi = (a < b) ? b : a;
        const uint64_t key = (static_cast<uint64_t>(lo) << 32) | static_cast<uint64_t>(hi);
        uint32_t idx = static_cast<uint32_t>((key * 0x9E3779B97F4A7C15ULL) >> 32) & ht_mask;
        for (;;) {
            if (pair_ht[idx] == ~0ULL) {
                pair_ht[idx] = key;
                return true;
            }
            if (pair_ht[idx] == key) return false;
            idx = (idx + 1u) & ht_mask;
        }
    };

    const uint32_t win_chk_dom = IsRing ? (p.w_slots * p.c_per_slot) : p.s_checks;
    auto map_win_chk = [&](uint32_t sl, uint32_t idx) noexcept -> uint32_t {
        if constexpr (!IsRing) {
            (void)sl;
            return idx;
        } else {
            const uint32_t d_sl = idx / p.c_per_slot;
            const uint32_t loc  = idx % p.c_per_slot;
            return ((sl + d_sl) & (p.L_slots - 1u)) * p.c_per_slot + loc;
        }
    };

    for (uint32_t col = 0; col < p.K; ++col) {
        const uint32_t sl  = src_slot(col);
        const uint32_t beg = pool_off[sl];
        const uint32_t len = pool_off[sl + 1u] - beg;
        uint32_t& pt = fill_ptr[sl];
        uint32_t c1 = slot_pools[beg + ((pt++ - beg) % len)];
        uint32_t c2 = slot_pools[beg + ((pt++ - beg) % len)];
        bool inserted = false;
        for (int tries = 0; tries < 32; ++tries) {
            if (c1 != c2 && try_insert_pair(c1, c2)) {
                inserted = true;
                break;
            }
            // P0-2: Sequenced RNG draws strictly within the column's valid check window!
            if constexpr (IsRing) {
                const uint32_t d_sl = crng.bound(p.w_slots);
                const uint32_t loc  = crng.bound(p.c_per_slot);
                c2 = ((sl + d_sl) & (p.L_slots - 1u)) * p.c_per_slot + loc;
            } else {
                c2 = crng.bound(p.s_checks);
            }
        }
        // P1-3: Guaranteed window-bounded collision-free deterministic fallback (0 self-pairs, 0 duplicates!)
        if (!inserted) {
            const uint32_t base_a = col % win_chk_dom;
            for (uint32_t da = 0u; da < win_chk_dom && !inserted; ++da) {
                const uint32_t a = map_win_chk(sl, (base_a + da) % win_chk_dom);
                for (uint32_t db = 1u; db < win_chk_dom; ++db) {
                    const uint32_t b = map_win_chk(sl, (base_a + da + db) % win_chk_dom);
                    if (a != b && try_insert_pair(a, b)) {
                        c1 = a;
                        c2 = b;
                        inserted = true;
                        break;
                    }
                }
            }
        }
        col_c1[col] = c1;
        col_c2[col] = c2;
        ++chk_cnt[c1];
        ++chk_cnt[c2];
    }

    code.chk_row_off[0] = 0u;
    for (uint32_t r = 0; r < p.s_checks; ++r) {
        code.chk_row_off[r + 1u] = code.chk_row_off[r] + chk_cnt[r];
        chk_cnt[r] = code.chk_row_off[r];
    }
    for (uint32_t col = 0; col < p.K; ++col) {
        code.chk_edges[chk_cnt[col_c1[col]]++] = static_cast<ColIdx>(col);
        code.chk_edges[chk_cnt[col_c2[col]]++] = static_cast<ColIdx>(col);
    }
    for (uint32_t r = 0; r < p.s_checks; ++r) {
        const ColIdx ccol = static_cast<ColIdx>(p.K + r);
        code.chk_edges[chk_cnt[r]++] = ccol;
        if (chk_par[r] != UINT32_MAX) {
            code.chk_edges[chk_cnt[chk_par[r]]++] = ccol;
        }
    }
    for (uint32_t r = 0; r < p.s_checks; ++r) {
        ColIdx* beg = code.chk_edges + code.chk_row_off[r];
        ColIdx* end = code.chk_edges + code.chk_row_off[r + 1u];
        std::sort(beg, end);
    }
    return true;
}

// Certified WH3-Merged-Bijection sparse packet row generator across packet_id in [0, 2^32):
//   - Unclipped 1536 active ceiling (`raw_taps[1600]`, 0 clipped Matched-Fold tails across K in [288, 4,194,304])
//   - Exact active non-permanent count == target_act (0 dummy contamination inside flat_act_cols)
//   - Keyed 38-bit Feistel + colexicographic combinatorial unranking for `d_act <= 4` (provably 1-to-1 over 2^32!)
//   - Cycle-walked balanced Feistel bijection for `d_act >= 5` (0 O(d^2) has_dup scan, 0 seen_stamp!)
template <typename ColIdx, bool IsRing>
uint32_t wh3_generate_packet_row(
    const Wh3CodeStatic<ColIdx, IsRing>& code,
    uint32_t packet_id,
    ColIdx* out_sparse_cols,   // optional (nullptr when only out_all_taps needed), capacity >= 1600
    uint32_t* out_all_taps,    // optional (for Prepared Y emit, includes dummy taps >= n_b!), capacity >= 1600
    uint32_t* out_all_cnt,
    uint64_t& out_tag64) noexcept
{
    const Wh3SparseParams& p = code.p;
    Wh3SplitMix64 prng(code.rotor_key ^
                       (static_cast<uint64_t>(packet_id) * 0x9E3779B97F4A7C15ULL + 0xD1B54A32D192ED03ULL));
    const uint32_t d_act = code.dtbl.sample_deg(prng);
    const uint32_t e_perm = (p.p_pool > 0u && d_act < 5u)
        ? (((5u - d_act) < p.p_pool) ? (5u - d_act) : p.p_pool)
        : 0u;

    uint32_t raw_taps[1600];
    uint32_t cnt = 0u;

    if (d_act <= 4u) {
        // Canonical low-degree FPE bijection (`L4` canonical_row_injective: 100% uniform AND strictly 1-to-1 over [0, 2^32)!):
        const uint64_t fkey = code.sketch_key ^ (static_cast<uint64_t>(d_act) * 0x9E3779B97F4A7C15ULL);
        constexpr uint64_t kMaxFpeDom = (1ULL << 62);

        if constexpr (!IsRing) {
            const uint32_t act_sz = code.flat_pool_len;
            const uint64_t n_act  = wh3_binom_small(act_sz, d_act);
            const uint64_t n_perm = (e_perm > 0u) ? wh3_binom_small(p.p_pool, e_perm) : 1ULL;
            const uint64_t n_dum  = (p.b_dummy > 0u) ? wh3_binom_small(p.b_dummy, 2u) : 1ULL;
            const uint64_t np_nd  = n_perm * n_dum;

            uint64_t r_act = 0ULL, r_perm = 0ULL, r_dum = 0ULL;
            if (n_act <= kMaxFpeDom / np_nd) {
                const uint64_t n_tot = n_act * np_nd;
                uint64_t q = wh3_fpe_bijection_u64(static_cast<uint64_t>(packet_id), n_tot, fkey);
                if (n_dum > 1ULL)  { r_dum  = q % n_dum;  q /= n_dum;  }
                if (n_perm > 1ULL) { r_perm = q % n_perm; q /= n_perm; }
                r_act = q;
            } else {
                // n_act > 2^54 >> 2^32 (only d_act == 4 at K > 25,000, where b_dummy == 0):
                r_act  = wh3_fpe_bijection_u64(static_cast<uint64_t>(packet_id), n_act, fkey);
                r_perm = (e_perm > 0u) ? prng.bound(static_cast<uint32_t>(n_perm)) : 0ULL;
            }

            if (p.b_dummy > 0u) {
                uint32_t didx[4];
                wh3_unrank_small(r_dum, p.b_dummy, 2u, didx);
                raw_taps[cnt++] = p.n_b + didx[0];
                raw_taps[cnt++] = p.n_b + didx[1];
            }
            if (e_perm > 0u) {
                uint32_t pidx[4];
                wh3_unrank_small(r_perm, p.p_pool, e_perm, pidx);
                for (uint32_t i = 0; i < e_perm; ++i) {
                    raw_taps[cnt++] = code.perm_cols[pidx[i]];
                }
            }
            uint32_t aidx[4];
            wh3_unrank_small(r_act, act_sz, d_act, aidx);
            for (uint32_t i = 0; i < d_act; ++i) {
                raw_taps[cnt++] = code.flat_act_cols[aidx[i]];
            }
        } else {
            const uint32_t sl     = wh3_keyed_latin_rotor(packet_id, p.L_slots, code.rotor_key);
            const uint64_t n_perm = (e_perm > 0u) ? wh3_binom_small(p.p_pool, e_perm) : 1ULL;

            if (d_act == 2u) {
                const uint32_t b1    = code.slot_act_off[sl], len1 = code.slot_act_off[sl + 1u] - b1;
                const uint32_t sl_h1 = (sl + 1u) & (p.L_slots - 1u);
                const uint32_t sl_h3 = (sl + 3u) & (p.L_slots - 1u);
                const uint32_t b2_1  = code.slot_act_off[sl_h1], len2_1 = code.slot_act_off[sl_h1 + 1u] - b2_1;
                const uint32_t b2_3  = code.slot_act_off[sl_h3], len2_3 = code.slot_act_off[sl_h3 + 1u] - b2_3;
                const uint64_t n_pair1 = static_cast<uint64_t>(len1) * len2_1;
                const uint64_t n_pair3 = static_cast<uint64_t>(len1) * len2_3;
                const uint64_t n_act   = n_pair1 + n_pair3;
                const uint64_t n_tot   = n_act * n_perm;
                uint64_t q = wh3_fpe_bijection_u64(static_cast<uint64_t>(packet_id), n_tot, fkey);
                const uint64_t r_perm = (n_perm > 1ULL) ? (q % n_perm) : 0ULL;
                if (n_perm > 1ULL) q /= n_perm;

                if (e_perm > 0u) {
                    uint32_t pidx[4];
                    wh3_unrank_small(r_perm, p.p_pool, e_perm, pidx);
                    for (uint32_t i = 0; i < e_perm; ++i) {
                        raw_taps[cnt++] = code.perm_cols[pidx[i]];
                    }
                }
                if (q < n_pair1) {
                    raw_taps[cnt++] = code.slot_act_cols[b1   + static_cast<uint32_t>(q % len1)];
                    raw_taps[cnt++] = code.slot_act_cols[b2_1 + static_cast<uint32_t>(q / len1)];
                } else {
                    const uint64_t q3 = q - n_pair1;
                    raw_taps[cnt++] = code.slot_act_cols[b1   + static_cast<uint32_t>(q3 % len1)];
                    raw_taps[cnt++] = code.slot_act_cols[b2_3 + static_cast<uint32_t>(q3 / len1)];
                }
            } else {
                uint32_t win_len[4];
                uint32_t win_beg[4];
                uint32_t win_tot = 0u;
                for (uint32_t w = 0; w < p.w_slots; ++w) {
                    const uint32_t sw = (sl + w) & (p.L_slots - 1u);
                    win_beg[w] = code.slot_act_off[sw];
                    win_len[w] = code.slot_act_off[sw + 1u] - win_beg[w];
                    win_tot += win_len[w];
                }
                const uint64_t n_act = wh3_binom_small(win_tot, d_act);
                uint64_t r_act = 0ULL, r_perm = 0ULL;
                if (n_act <= kMaxFpeDom / n_perm) {
                    uint64_t q = wh3_fpe_bijection_u64(static_cast<uint64_t>(packet_id), n_act * n_perm, fkey);
                    if (n_perm > 1ULL) { r_perm = q % n_perm; q /= n_perm; }
                    r_act = q;
                } else {
                    r_act  = wh3_fpe_bijection_u64(static_cast<uint64_t>(packet_id), n_act, fkey);
                    r_perm = (e_perm > 0u) ? prng.bound(static_cast<uint32_t>(n_perm)) : 0ULL;
                }
                if (e_perm > 0u) {
                    uint32_t pidx[4];
                    wh3_unrank_small(r_perm, p.p_pool, e_perm, pidx);
                    for (uint32_t i = 0; i < e_perm; ++i) {
                        raw_taps[cnt++] = code.perm_cols[pidx[i]];
                    }
                }
                uint32_t widx[4];
                wh3_unrank_small(r_act, win_tot, d_act, widx);
                for (uint32_t i = 0; i < d_act; ++i) {
                    uint32_t off = widx[i];
                    for (uint32_t w = 0; w < p.w_slots; ++w) {
                        if (off < win_len[w]) {
                            raw_taps[cnt++] = code.slot_act_cols[win_beg[w] + off];
                            break;
                        }
                        off -= win_len[w];
                    }
                }
            }
        }
    } else {
        // Cycle-walked balanced Feistel bijection for `d_act >= 5` (unclipped up to 1536, 0 duplicates!)
        const uint64_t fkey = prng.next();
        if constexpr (IsRing) {
            const uint32_t sl = wh3_keyed_latin_rotor(packet_id, p.L_slots, code.rotor_key);
            uint32_t win_len[4];
            uint32_t win_beg[4];
            uint32_t win_tot = 0u;
            for (uint32_t w = 0; w < p.w_slots; ++w) {
                const uint32_t sw = (sl + w) & (p.L_slots - 1u);
                win_beg[w] = code.slot_act_off[sw];
                win_len[w] = code.slot_act_off[sw + 1u] - win_beg[w];
                win_tot += win_len[w];
            }
            const uint32_t max_act    = (win_tot < 1536u) ? win_tot : 1536u;
            const uint32_t target_act = (d_act < max_act) ? d_act : max_act;
            const uint32_t bits       = (win_tot <= 4u) ? 2u : wh3_ceil_log2_u32(win_tot);
            const uint32_t dom_mask   = (1u << bits) - 1u;
            uint32_t cur = prng.bound(1u << bits);
            while (cnt < target_act) {
                const uint32_t off_cand = wh3_feistel_bits(cur, bits, fkey);
                cur = (cur + 1u) & dom_mask;
                if (off_cand < win_tot) {
                    uint32_t off = off_cand;
                    for (uint32_t w = 0; w < p.w_slots; ++w) {
                        if (off < win_len[w]) {
                            raw_taps[cnt++] = code.slot_act_cols[win_beg[w] + off];
                            break;
                        }
                        off -= win_len[w];
                    }
                }
            }
        } else {
            const uint32_t act_sz     = code.flat_pool_len;
            const uint32_t max_act    = (act_sz < 1536u) ? act_sz : 1536u;
            const uint32_t target_act = (d_act < max_act) ? d_act : max_act;
            const uint32_t bits       = (act_sz <= 4u) ? 2u : wh3_ceil_log2_u32(act_sz);
            const uint32_t dom_mask   = (1u << bits) - 1u;
            uint32_t cur = prng.bound(1u << bits);
            while (cnt < target_act) {
                const uint32_t idx_cand = wh3_feistel_bits(cur, bits, fkey);
                cur = (cur + 1u) & dom_mask;
                if (idx_cand < act_sz) {
                    raw_taps[cnt++] = code.flat_act_cols[idx_cand];
                }
            }
            if (p.b_dummy > 0u) {
                const uint32_t n_dum = static_cast<uint32_t>(wh3_binom_small(p.b_dummy, 2u));
                const uint32_t r_dum = prng.bound(n_dum);
                uint32_t didx[4];
                wh3_unrank_small(r_dum, p.b_dummy, 2u, didx);
                raw_taps[cnt++] = p.n_b + didx[0];
                raw_taps[cnt++] = p.n_b + didx[1];
            }
        }
    }

    // Fast insertion sort for typical degree <= 16, std::sort for higher degrees
    if (cnt <= 16u) {
        for (uint32_t i = 1u; i < cnt; ++i) {
            const uint32_t v = raw_taps[i];
            uint32_t j = i;
            while (j > 0u && raw_taps[j - 1u] > v) {
                raw_taps[j] = raw_taps[j - 1u];
                --j;
            }
            raw_taps[j] = v;
        }
    } else {
        std::sort(raw_taps, raw_taps + cnt);
    }

    uint64_t tag = 0ULL;
    uint32_t sp_cnt = 0u;
    uint32_t all_cnt = 0u;
    for (uint32_t i = 0; i < cnt; ++i) {
        const uint32_t col = raw_taps[i];
        tag ^= wh3_col_aux_mask64(code.mask_key, col);
        if (out_all_taps != nullptr) out_all_taps[all_cnt++] = col;
        if (col < p.n_b && out_sparse_cols != nullptr) {
            out_sparse_cols[sp_cnt++] = static_cast<ColIdx>(col);
        }
    }
    if (out_all_cnt != nullptr) *out_all_cnt = all_cnt;
    out_tag64 = tag;
    return sp_cnt;
}

// Chunked arbitrary-degree 64B strip gather-XOR (explicit constructor avoids 2 KiB ptrs[256] stack zeroing!)
struct Wh3ChunkedXor64 {
    const Wh3KernelTable& ker;
    uint8_t*              dst;
    size_t                len;
    const uint8_t*        ptrs[256];
    uint32_t              m;
    bool                  wrote;

    Wh3ChunkedXor64(const Wh3KernelTable& k, uint8_t* d, size_t l) noexcept
        : ker(k), dst(d), len(l), m(0u), wrote(false) {}

    inline void push(const uint8_t* p) noexcept {
        ptrs[m++] = p;
        if (m == 256u) flush();
    }

    inline void flush() noexcept {
        if (m == 0u) return;
        if (!wrote) {
            ker.xor_assign_multi(dst, ptrs, m, len);
            wrote = true;
        } else {
            alignas(64) uint8_t tmp[64];
            ker.xor_assign_multi(tmp, ptrs, m, len);
            ker.xor_buf(dst, tmp, len);
        }
        m = 0u;
    }

    inline void finish() noexcept {
        flush();
        if (!wrote) {
            std::memset(dst, 0, len);
        }
    }
};

// ============================================================================
// Stage 1: Symbolic Compiler (0B-Deg2 Peeling + 1-ZMM Slabbed Prop + Banded LU + 52+12 Closure)
// ============================================================================

template <typename ColIdx, bool IsRing>
WirehairV3Result wh3_compile_sparse_plan(
    const Wh3CodeStatic<ColIdx, IsRing>& code,
    Wh3SolveWorkspace<ColIdx, IsRing>& ws,
    const uint32_t* rx_ids,
    uint32_t n_rx,
    uint32_t block_bytes,
    const Wh3KernelTable& ker) noexcept
{
    const Wh3SparseParams& p = code.p;
    if (n_rx < p.K || n_rx > p.max_rx) return WirehairV3_NeedMore;
    const uint32_t M_rows = n_rx + p.s_checks;

    // 1. Build combined row CSR (n_rx packet rows + s_checks prebuilt LDPC check rows; 0 seen_stamp needed!)
    {
        uint32_t edge_cur = 0u;
        ColIdx row_buf[1600];
        for (uint32_t r = 0; r < n_rx; ++r) {
            ws.row_edge_off[r] = edge_cur;
            uint64_t tag = 0ULL;
            const uint32_t sp_cnt = wh3_generate_packet_row<ColIdx, IsRing>(
                code, rx_ids[r], row_buf, nullptr, nullptr, tag);
            if (edge_cur + sp_cnt > p.max_edges) return WirehairV3_BufferTooSmall;
            std::memcpy(ws.edge_list_col + edge_cur, row_buf, static_cast<size_t>(sp_cnt) * sizeof(ColIdx));
            edge_cur += sp_cnt;
            ws.row_init_tag[r] = tag;
        }
        for (uint32_t r = 0; r < p.s_checks; ++r) {
            const uint32_t mr  = n_rx + r;
            const uint32_t beg = code.chk_row_off[r];
            const uint32_t cnt = code.chk_row_off[r + 1u] - beg;
            ws.row_edge_off[mr] = edge_cur;
            if (edge_cur + cnt > p.max_edges) return WirehairV3_BufferTooSmall;
            std::memcpy(ws.edge_list_col + edge_cur, code.chk_edges + beg, static_cast<size_t>(cnt) * sizeof(ColIdx));
            edge_cur += cnt;
            ws.row_init_tag[mr] = 0ULL;
        }
        ws.row_edge_off[M_rows] = edge_cur;
    }

    // 2. Stage 1.1: 0B-Deg2 Zero-DSU Dynamic Inactivation Peeling (reusing work_slab!)
    {
        Wh3Arena tmp{ws.work_slab, ws.work_slab_bytes, 0u};
        uint32_t* col_start   = tmp.alloc_array<uint32_t>(p.n_b + 1u);
        uint32_t* col_deg     = tmp.alloc_array<uint32_t>(p.n_b);
        const uint32_t tot_e  = ws.row_edge_off[M_rows];
        uint32_t* col_edges   = tmp.alloc_array<uint32_t>(tot_e + 1u);
        uint32_t* row_state   = tmp.alloc_array<uint32_t>(M_rows);
        uint8_t*  col_state   = tmp.alloc_array<uint8_t>(p.n_b);
        uint8_t*  row_pivoted = tmp.alloc_array<uint8_t>(M_rows);
        uint32_t* fifo        = tmp.alloc_array<uint32_t>(M_rows);
        uint32_t* deg2_q      = tmp.alloc_array<uint32_t>(M_rows + 8u);
        ColIdx*   prio_order  = tmp.alloc_array<ColIdx>(p.n_b);

        std::memset(col_start, 0, static_cast<size_t>(p.n_b + 1u) * sizeof(uint32_t));
        for (uint32_t r = 0; r < M_rows; ++r) {
            const uint32_t beg = ws.row_edge_off[r];
            const uint32_t end = ws.row_edge_off[r + 1u];
            const uint32_t deg = ((end - beg) < 254u) ? (end - beg) : 254u;
            uint32_t x24 = 0u;
            for (uint32_t e = beg; e < end; ++e) {
                const uint32_t c = ws.edge_list_col[e];
                ++col_start[c];
                x24 ^= c;
            }
            row_state[r] = (deg << 24) | (x24 & 0xFFFFFFu);
        }

        uint32_t run_e = 0u;
        for (uint32_t c = 0; c < p.n_b; ++c) {
            col_deg[c]   = col_start[c];
            run_e       += col_start[c];
            col_start[c] = run_e;
        }
        col_start[p.n_b] = run_e;
        for (uint32_t r = 0; r < M_rows; ++r) {
            for (uint32_t e = ws.row_edge_off[r]; e < ws.row_edge_off[r + 1u]; ++e) {
                col_edges[--col_start[ws.edge_list_col[e]]] = r;
            }
        }

        std::memset(col_state, 0, p.n_b);
        std::memset(row_pivoted, 0, M_rows);
        uint32_t fhead = 0u, ftail = 0u;
        uint32_t d2len = 0u, d2cur = 0u;

        auto remove_col = [&](uint32_t col) noexcept {
            for (uint32_t e = col_start[col]; e < col_start[col + 1u]; ++e) {
                const uint32_t r = col_edges[e];
                if (row_pivoted[r]) continue;
                uint32_t st  = row_state[r];
                const uint32_t prev_deg = st >> 24;
                uint32_t deg = prev_deg;
                if (deg == 0u) continue;
                if (deg < 254u) {
                    --deg;
                    st = (deg << 24) | ((st ^ col) & 0xFFFFFFu);
                } else {
                    uint32_t ldeg = 0u, lxor = 0u;
                    for (uint32_t k = ws.row_edge_off[r]; k < ws.row_edge_off[r + 1u]; ++k) {
                        const uint32_t cc = ws.edge_list_col[k];
                        if (col_state[cc] == 0u) {
                            ++ldeg;
                            lxor ^= cc;
                        }
                    }
                    deg = (ldeg < 254u) ? ldeg : 254u;
                    st  = (deg << 24) | (lxor & 0xFFFFFFu);
                }
                row_state[r] = st;
                if (deg == 1u) {
                    fifo[ftail++] = r;
                } else if (deg == 2u && prev_deg != 2u) {
                    deg2_q[d2len++] = r;
                }
            }
        };

        for (uint32_t r = 0; r < M_rows; ++r) {
            const uint32_t deg = row_state[r] >> 24;
            if (deg == 1u) {
                fifo[ftail++] = r;
            } else if (deg == 2u) {
                deg2_q[d2len++] = r;
            }
        }

        uint32_t resolved = 0u, p0 = 0u, inact_cnt = 0u;
        for (uint32_t j = 0; j < p.p_pool; ++j) {
            const uint32_t pc = code.perm_cols[j];
            if (col_state[pc] == 0u) {
                col_state[pc] = 2u;
                ++inact_cnt;
                ++resolved;
                remove_col(pc);
            }
        }

        Wh3SplitMix64 prng(code.rotor_key ^ 0xA5A55A5AF0F00F0FULL);
        for (uint32_t i = 0; i < p.n_b; ++i) prio_order[i] = static_cast<ColIdx>(i);
        for (uint32_t i = p.n_b - 1u; i > 0u; --i) {
            const uint32_t j = prng.bound(i + 1u);
            const ColIdx tv  = prio_order[i];
            prio_order[i]    = prio_order[j];
            prio_order[j]    = tv;
        }

        uint32_t pcur = 0u;
        while (resolved < p.n_b) {
            while (fhead < ftail) {
                const uint32_t r  = fifo[fhead++];
                const uint32_t st = row_state[r];
                if ((st >> 24) != 1u) continue;
                const uint32_t col = st & 0xFFFFFFu;
                if (col >= p.n_b || col_state[col] != 0u) continue;
                col_state[col]   = 1u;
                row_pivoted[r]   = 1u;
                ws.piv_row[p0]   = r;
                ws.piv_col[p0]   = static_cast<ColIdx>(col);
                ++p0;
                ++resolved;
                remove_col(col);
            }
            if (resolved >= p.n_b) break;

            // O(1) amortized active degree-2 set with swap-with-last dead-entry compaction!
            uint32_t best_col = UINT32_MAX, best_inc = 0u;
            int found_d2 = 0;
            uint32_t visited = 0u;
            while (d2len > 0u && visited < d2len && found_d2 < 32) {
                if (d2cur >= d2len) d2cur = 0u;
                const uint32_t r = deg2_q[d2cur];
                if (row_pivoted[r] || (row_state[r] >> 24) != 2u) {
                    deg2_q[d2cur] = deg2_q[--d2len];
                    continue;
                }
                ++d2cur;
                ++visited;
                ++found_d2;
                for (uint32_t e = ws.row_edge_off[r]; e < ws.row_edge_off[r + 1u]; ++e) {
                    const uint32_t cc = ws.edge_list_col[e];
                    if (col_state[cc] == 0u && (best_col == UINT32_MAX || col_deg[cc] > best_inc)) {
                        best_col = cc;
                        best_inc = col_deg[cc];
                    }
                }
            }
            if (best_col == UINT32_MAX) {
                while (pcur < p.n_b && col_state[prio_order[pcur]] != 0u) ++pcur;
                best_col = prio_order[pcur++];
            }
            if (inact_cnt >= p.u_cap) return WirehairV3_NeedMore;
            col_state[best_col] = 2u;
            ++inact_cnt;
            ++resolved;
            remove_col(best_col);
        }

        ws.p0_count = p0;
        ws.u_count  = inact_cnt;

        // Order `inact_cols` and `res_rows` into Bordered-Band Arrowhead Order:
        //   - For Ring: interior slots [w-1 .. L-1] first, wrap slots [0 .. w-2] + perm_cols at right border!
        //               rows in slots [0 .. L-w] first, wrap rows [L-w+1 .. L-1] at bottom border!
        auto col_slot_key = [&](uint32_t c) noexcept -> uint32_t {
            if (code.is_perm[c]) return p.L_slots + 2u;
            if constexpr (!IsRing) {
                return 0u;
            } else {
                const uint32_t sl = (c < p.K)
                    ? (((p.K % p.L_slots) == 0u) ? (c / (p.K / p.L_slots))
                                                 : static_cast<uint32_t>((static_cast<uint64_t>(c) * p.L_slots) / p.K))
                    : ((c - p.K) / p.c_per_slot);
                // Put wrap slots [0 .. w_slots - 2] just before perm_cols at the right border!
                return (sl >= p.w_slots - 1u) ? (sl - (p.w_slots - 1u)) : (p.L_slots + sl);
            }
        };

        auto row_slot_key = [&](uint32_t r) noexcept -> uint32_t {
            if constexpr (!IsRing) {
                (void)r;
                return 0u;
            } else {
                const uint32_t sl = (r < n_rx)
                    ? wh3_keyed_latin_rotor(rx_ids[r], p.L_slots, code.rotor_key)
                    : ((r - n_rx) / p.c_per_slot);
                return sl;
            }
        };

        uint32_t uid = 0u;
        for (uint32_t c = 0; c < p.n_b; ++c) {
            if (col_state[c] == 2u) ws.inact_cols[uid++] = static_cast<ColIdx>(c);
        }
        if constexpr (IsRing) {
            std::sort(ws.inact_cols, ws.inact_cols + uid, [&](ColIdx a, ColIdx b) {
                const uint32_t ka = col_slot_key(a), kb = col_slot_key(b);
                return (ka != kb) ? (ka < kb) : (a < b);
            });
        }

        uint32_t qid = 0u;
        for (uint32_t r = 0; r < M_rows; ++r) {
            if (!row_pivoted[r]) {
                if (qid >= ws.q_cap) return WirehairV3_NeedMore;
                ws.res_rows[qid++] = r;
            }
        }
        if constexpr (IsRing) {
            std::sort(ws.res_rows, ws.res_rows + qid, [&](uint32_t a, uint32_t b) {
                const uint32_t ka = row_slot_key(a), kb = row_slot_key(b);
                return (ka != kb) ? (ka < kb) : (a < b);
            });
        }
        ws.q_count = qid;
    }

    // 3. Stage 1.2: Propagate scalar 64-bit auxiliary tags AND 512-bit (64 B) inactive column slabs!
    const uint32_t u_cnt = ws.u_count;
    const uint32_t q_cnt = ws.q_count;
    const uint32_t bwords = (u_cnt + 63u) / 64u;
    ws.bres_words = bwords;
    std::memset(ws.bres_echelon, 0, static_cast<size_t>(q_cnt) * bwords * sizeof(uint64_t));

    {
        uint8_t* slab_buf = ws.work_slab; // [n_b * 64 B], 64B aligned!
        uint8_t* nz_flag  = ws.work_slab + static_cast<size_t>(p.n_b) * 64u;

        // 3a. Sparse-Skipped 512-bit (64 B = 8 x uint64_t) slabbed symbolic propagation into bres_echelon!
        //     Skips >93% of all-zero pivots in R2 Ring without touching DRAM!
        for (uint32_t sb = 0u; sb < u_cnt; sb += 512u) {
            const uint32_t se = (sb + 512u < u_cnt) ? (sb + 512u) : u_cnt;
            const uint32_t w_off = sb >> 6;
            const uint32_t w_cnt = ((se - sb) + 63u) >> 6;
            const size_t   b_len = static_cast<size_t>(w_cnt) * 8u;

            std::memset(nz_flag, 0, p.n_b);
            for (uint32_t j = sb; j < se; ++j) {
                const uint32_t ic = ws.inact_cols[j];
                uint8_t* dst = slab_buf + static_cast<size_t>(ic) * 64u;
                std::memset(dst, 0, b_len);
                const uint32_t bit = j - sb;
                dst[bit >> 3] = static_cast<uint8_t>(1u << (bit & 7u));
                nz_flag[ic] = 1u;
            }

            for (uint32_t t = 0; t < ws.p0_count; ++t) {
                const uint32_t r    = ws.piv_row[t];
                const uint32_t pcol = ws.piv_col[t];
                uint8_t* dst = slab_buf + static_cast<size_t>(pcol) * 64u;
                Wh3ChunkedXor64 acc(ker, dst, b_len);
                for (uint32_t e = ws.row_edge_off[r]; e < ws.row_edge_off[r + 1u]; ++e) {
                    const uint32_t c = ws.edge_list_col[e];
                    if (c != pcol && nz_flag[c] != 0u) {
                        acc.push(slab_buf + static_cast<size_t>(c) * 64u);
                    }
                }
                if (!acc.wrote && acc.m == 0u) {
                    nz_flag[pcol] = 0u;
                } else {
                    acc.finish();
                    nz_flag[pcol] = 1u;
                }
            }

            // Gather into residual rows k = 0 .. q_cnt - 1 (bres_echelon already zeroed!)
            for (uint32_t k = 0; k < q_cnt; ++k) {
                const uint32_t r = ws.res_rows[k];
                alignas(64) uint8_t acc_buf[64];
                Wh3ChunkedXor64 acc(ker, acc_buf, b_len);
                for (uint32_t e = ws.row_edge_off[r]; e < ws.row_edge_off[r + 1u]; ++e) {
                    const uint32_t c = ws.edge_list_col[e];
                    if (nz_flag[c] != 0u) {
                        acc.push(slab_buf + static_cast<size_t>(c) * 64u);
                    }
                }
                if (acc.wrote || acc.m > 0u) {
                    acc.finish();
                    uint64_t* row_out = ws.bres_echelon + static_cast<size_t>(k) * bwords + w_off;
                    std::memcpy(row_out, acc_buf, b_len);
                }
            }
        }
    }

    // 3b. Scalar tag propagation + Exact First/Last-Word Filtered Bordered-Band Forward LU on bres_echelon
    Wh3Arena tmp3{ws.work_slab, ws.work_slab_bytes, 0u};
    uint64_t* r_tag      = tmp3.alloc_array<uint64_t>(q_cnt + 8u);
    uint32_t* first_word = tmp3.alloc_array<uint32_t>(q_cnt + 8u);
    uint32_t* last_word  = tmp3.alloc_array<uint32_t>(q_cnt + 8u);
    uint64_t* inact_tag  = tmp3.alloc_array<uint64_t>(u_cnt + 8u);
    uint64_t* inact_free = tmp3.alloc_array<uint64_t>(u_cnt + 8u);
    uint64_t* bkt_tag    = tmp3.alloc_array<uint64_t>(WH3_SKETCH_BKTS);
    uint64_t* bkt_free   = tmp3.alloc_array<uint64_t>(WH3_SKETCH_BKTS);
    if (!r_tag || !first_word || !last_word || !inact_tag || !inact_free || !bkt_tag || !bkt_free) {
        return WirehairV3_BufferTooSmall;
    }

    std::memset(ws.total_tag, 0, static_cast<size_t>(p.n_b) * sizeof(uint64_t));
    for (uint32_t t = 0; t < ws.p0_count; ++t) {
        const uint32_t r    = ws.piv_row[t];
        const uint32_t pcol = ws.piv_col[t];
        uint64_t acc = ws.row_init_tag[r];
        for (uint32_t e = ws.row_edge_off[r]; e < ws.row_edge_off[r + 1u]; ++e) {
            const uint32_t c = ws.edge_list_col[e];
            if (c != pcol) acc ^= ws.total_tag[c];
        }
        ws.total_tag[pcol] = acc;
    }
    for (uint32_t k = 0; k < q_cnt; ++k) {
        const uint32_t r = ws.res_rows[k];
        uint64_t acc = ws.row_init_tag[r];
        for (uint32_t e = ws.row_edge_off[r]; e < ws.row_edge_off[r + 1u]; ++e) {
            acc ^= ws.total_tag[ws.edge_list_col[e]];
        }
        r_tag[k] = acc;

        const uint64_t* rw = ws.bres_echelon + static_cast<size_t>(k) * bwords;
        uint32_t fw = bwords, lw = 0u;
        for (uint32_t w = 0u; w < bwords; ++w) {
            if (rw[w] != 0ULL) { fw = w; break; }
        }
        for (uint32_t w = bwords; w > fw; --w) {
            if (rw[w - 1u] != 0ULL) { lw = w; break; }
        }
        first_word[k] = fw;
        last_word[k]  = lw;
    }

    // Forward Row-Echelon LU (records homogeneous (src, dst) XOR ops; swaps encoded as 3 XORs!)
    uint32_t rank  = 0u;
    uint32_t lu_op = 0u;
    uint32_t d_def = 0u;
    for (uint32_t j = 0; j < u_cnt; ++j) ws.inact_piv_row[j] = -1;

    auto record_xor = [&](uint32_t src, uint32_t dst) noexcept -> bool {
        if (lu_op >= p.max_lu_ops) return false;
        ws.lu_src[lu_op] = src;
        ws.lu_dst[lu_op] = dst;
        ++lu_op;
        return true;
    };

    for (uint32_t col = 0; col < u_cnt && rank < q_cnt; ++col) {
        const uint32_t w   = col >> 6;
        const uint64_t bit = 1ULL << (col & 63u);

        int32_t piv = -1;
        for (uint32_t r = rank; r < q_cnt; ++r) {
            if (w >= first_word[r] && w < last_word[r] &&
                (ws.bres_echelon[static_cast<size_t>(r) * bwords + w] & bit) != 0ULL) {
                piv = static_cast<int32_t>(r);
                break;
            }
        }

        if (piv < 0) {
            if (d_def >= WH3_MAX_DEFIC) return WirehairV3_NeedMore;
            ws.free_inact_cols[d_def++] = col;
            continue;
        }

        const uint32_t upiv = static_cast<uint32_t>(piv);
        if (upiv != rank) {
            if (!record_xor(upiv, rank) || !record_xor(rank, upiv) || !record_xor(upiv, rank)) {
                return WirehairV3_NeedMore;
            }
            uint64_t* r_a = ws.bres_echelon + static_cast<size_t>(rank) * bwords;
            uint64_t* r_b = ws.bres_echelon + static_cast<size_t>(upiv) * bwords;
            const uint32_t fw_min = (first_word[rank] < first_word[upiv]) ? first_word[rank] : first_word[upiv];
            const uint32_t lw_max = (last_word[rank]  > last_word[upiv])  ? last_word[rank]  : last_word[upiv];
            for (uint32_t k = fw_min; k < lw_max; ++k) {
                const uint64_t tv = r_a[k];
                r_a[k] = r_b[k];
                r_b[k] = tv;
            }
            const uint64_t tt = r_tag[rank];      r_tag[rank]      = r_tag[upiv];      r_tag[upiv]      = tt;
            const uint32_t tf = first_word[rank]; first_word[rank] = first_word[upiv]; first_word[upiv] = tf;
            const uint32_t tl = last_word[rank];  last_word[rank]  = last_word[upiv];  last_word[upiv]  = tl;
        }

        const uint64_t* prow = ws.bres_echelon + static_cast<size_t>(rank) * bwords;
        const uint32_t  p_lw = last_word[rank];

        for (uint32_t r = rank + 1u; r < q_cnt; ++r) {
            if (w < first_word[r] || w >= last_word[r]) continue;
            uint64_t* rrow = ws.bres_echelon + static_cast<size_t>(r) * bwords;
            if ((rrow[w] & bit) != 0ULL) {
                if (!record_xor(rank, r)) return WirehairV3_NeedMore;
                r_tag[r] ^= r_tag[rank];
                ker.xor_buf(reinterpret_cast<uint8_t*>(rrow + w),
                            reinterpret_cast<const uint8_t*>(prow + w),
                            static_cast<size_t>(p_lw - w) * 8u);
                if (p_lw > last_word[r]) last_word[r] = p_lw;
                while (first_word[r] < last_word[r] && rrow[first_word[r]] == 0ULL) {
                    ++first_word[r];
                }
            }
        }

        ws.inact_piv_row[col] = static_cast<int32_t>(rank);
        ++rank;
    }
    for (uint32_t col = 0; col < u_cnt; ++col) {
        // Any trailing columns past q_cnt rows
        if (ws.inact_piv_row[col] < 0) {
            bool already = false;
            for (uint32_t a = 0; a < d_def; ++a) {
                if (ws.free_inact_cols[a] == col) { already = true; break; }
            }
            if (!already) {
                if (d_def >= WH3_MAX_DEFIC) return WirehairV3_NeedMore;
                ws.free_inact_cols[d_def++] = col;
            }
        }
    }

    ws.lu_op_count    = lu_op;
    ws.d_defic        = d_def;
    ws.left_row_count = q_cnt - rank;
    if (ws.left_row_count > p.max_left_rows) ws.left_row_count = p.max_left_rows;
    for (uint32_t m = 0; m < ws.left_row_count; ++m) {
        ws.left_res_rows[m] = rank + m;
    }

    // 3c. Bottom-Up Back-Substitution on Row-Echelon bres_echelon to get (inact_tag, inact_free)
    std::memset(inact_tag,  0, static_cast<size_t>(u_cnt) * sizeof(uint64_t));
    std::memset(inact_free, 0, static_cast<size_t>(u_cnt) * sizeof(uint64_t));

    for (uint32_t a = 0; a < d_def; ++a) {
        inact_free[ws.free_inact_cols[a]] = (1ULL << a);
    }
    for (int32_t j = static_cast<int32_t>(u_cnt) - 1; j >= 0; --j) {
        const int32_t er = ws.inact_piv_row[j];
        if (er < 0) continue;
        uint64_t tg = r_tag[er];
        uint64_t fr = 0ULL;
        const uint64_t* rw = ws.bres_echelon + static_cast<size_t>(er) * bwords;
        const uint32_t  lw = last_word[er];
        const uint32_t  uj = static_cast<uint32_t>(j);
        uint32_t w0 = uj >> 6;
        uint64_t mask = ((uj & 63u) == 63u) ? 0ULL : (rw[w0] & (~0ULL << ((uj & 63u) + 1u)));
        for (uint32_t w = w0; w < lw; ++w) {
            uint64_t word = (w == w0) ? mask : rw[w];
            while (word != 0ULL) {
                const uint32_t bit = wh3_ctz32(static_cast<uint32_t>(word)) < 32u
                    ? wh3_ctz32(static_cast<uint32_t>(word))
                    : (32u + wh3_ctz32(static_cast<uint32_t>(word >> 32)));
                const uint32_t col2 = (w << 6) + bit;
                if (col2 < u_cnt) {
                    tg ^= inact_tag[col2];
                    fr ^= inact_free[col2];
                }
                word &= (word - 1ULL);
            }
        }
        inact_tag[uj]  = tg;
        inact_free[uj] = fr;
    }

    // Propagate (inact_tag, inact_free) forward across all n_b columns!
    std::memset(ws.total_free, 0, static_cast<size_t>(p.n_b) * sizeof(uint64_t));
    for (uint32_t j = 0; j < u_cnt; ++j) {
        const uint32_t c = ws.inact_cols[j];
        ws.total_tag[c]  = inact_tag[j];
        ws.total_free[c] = inact_free[j];
    }
    for (uint32_t t = 0; t < ws.p0_count; ++t) {
        const uint32_t r    = ws.piv_row[t];
        const uint32_t pcol = ws.piv_col[t];
        uint64_t tg = ws.row_init_tag[r];
        uint64_t fr = 0ULL;
        for (uint32_t e = ws.row_edge_off[r]; e < ws.row_edge_off[r + 1u]; ++e) {
            const uint32_t c = ws.edge_list_col[e];
            if (c != pcol) {
                tg ^= ws.total_tag[c];
                if (d_def > 0u) fr ^= ws.total_free[c];
            }
        }
        ws.total_tag[pcol]  = tg;
        ws.total_free[pcol] = fr;
    }

    // 4. Form & Certified-Invert the (64 + d_def) Closure Pencil (C_0 + theta * C_1) V = RHS!
    //    V[0..11] = L_0, V[12..63] = Z, V[64..63+d_def] = X_free
    std::memset(bkt_tag,  0, WH3_SKETCH_BKTS * sizeof(uint64_t));
    std::memset(bkt_free, 0, WH3_SKETCH_BKTS * sizeof(uint64_t));
    for (uint32_t c = 0; c < p.n_b; ++c) {
        const uint64_t h48 = wh3_cube8_sketch48(c, code.sketch_key);
        const uint64_t tg  = ws.total_tag[c];
        const uint64_t fr  = ws.total_free[c];
        for (uint32_t bk = 0; bk < WH3_SKETCH_BANKS; ++bk) {
            const uint32_t idx = bk * 64u + static_cast<uint32_t>((h48 >> (6u * bk)) & 63ULL);
            bkt_tag[idx]  ^= tg;
            bkt_free[idx] ^= fr;
        }
    }

    auto dot_proj = [](const uint64_t proj_row[WH3_SKETCH_BANKS], const uint64_t bkts[WH3_SKETCH_BKTS]) noexcept -> uint64_t {
        uint64_t acc = 0ULL;
        for (uint32_t bk = 0; bk < WH3_SKETCH_BANKS; ++bk) {
            uint64_t mask = proj_row[bk];
            while (mask != 0ULL) {
                const uint32_t bit = wh3_ctz64(mask);
                acc ^= bkts[bk * 64u + bit];
                mask &= (mask - 1ULL);
            }
        }
        return acc;
    };

    const uint32_t n_var  = WH3_CLOSURE_AUX + d_def;
    const uint32_t n_rows = WH3_CLOSURE_B0 + ws.left_row_count + WH3_CLOSURE_H;
    ws.n_close_vars = n_var;
    ws.n_close_rows = n_rows;
    if (n_rows < n_var) return WirehairV3_NeedMore;

    uint64_t* tmp_C0_lo = tmp3.alloc_array<uint64_t>(n_rows);
    uint64_t* tmp_C0_hi = tmp3.alloc_array<uint64_t>(n_rows);
    uint64_t* tmp_C1_lo = tmp3.alloc_array<uint64_t>(n_rows);
    if (!tmp_C0_lo || !tmp_C0_hi || !tmp_C1_lo) return WirehairV3_BufferTooSmall;

    for (uint32_t b = 0; b < WH3_CLOSURE_B0; ++b) {
        tmp_C0_lo[b] = (1ULL << b) ^ dot_proj(code.R0_mat[b], bkt_tag);
        tmp_C0_hi[b] = dot_proj(code.R0_mat[b], bkt_free);
        tmp_C1_lo[b] = 0ULL;
    }
    for (uint32_t m = 0; m < ws.left_row_count; ++m) {
        const uint32_t rr = 12u + m;
        tmp_C0_lo[rr] = r_tag[ws.left_res_rows[m]];
        tmp_C0_hi[rr] = 0ULL;
        tmp_C1_lo[rr] = 0ULL;
    }
    for (uint32_t k = 0; k < WH3_CLOSURE_H; ++k) {
        const uint32_t rr = 12u + ws.left_row_count + k;
        tmp_C0_lo[rr] = (code.T_mat[k] << 12) ^ dot_proj(code.RH_mat[k], bkt_tag);
        tmp_C0_hi[rr] = dot_proj(code.RH_mat[k], bkt_free);
        tmp_C1_lo[rr] = (1ULL << (12u + k));
    }

    // Relocate C0_lo/C0_hi/C1_lo cleanly to the front of work_slab (`r_tag..bkt_free` are now dead!)
    Wh3Arena tmp4{ws.work_slab, ws.work_slab_bytes, 0u};
    uint64_t* C0_lo    = tmp4.alloc_array<uint64_t>(n_rows);
    uint64_t* C0_hi    = tmp4.alloc_array<uint64_t>(n_rows);
    uint64_t* C1_lo    = tmp4.alloc_array<uint64_t>(n_rows);
    uint32_t* row_perm = tmp4.alloc_array<uint32_t>(n_rows);
    uint32_t* act_rows = tmp4.alloc_array<uint32_t>(n_rows);
    uint64_t* act_f    = tmp4.alloc_array<uint64_t>(n_rows);
    if (!C0_lo || !C0_hi || !C1_lo || !row_perm || !act_rows || !act_f) return WirehairV3_BufferTooSmall;
    std::memmove(C0_lo, tmp_C0_lo, static_cast<size_t>(n_rows) * sizeof(uint64_t));
    std::memmove(C0_hi, tmp_C0_hi, static_cast<size_t>(n_rows) * sizeof(uint64_t));
    std::memmove(C1_lo, tmp_C1_lo, static_cast<size_t>(n_rows) * sizeof(uint64_t));
    const size_t tmp4_mat_base = tmp4.used;

    uint32_t num_u64_lanes = 0u, tail_bytes = 0u;
    wh3_split_sparse_lanes(block_bytes, num_u64_lanes, tail_bytes);

    // 4a. Certified Vectorized Gauss-Jordan left-inverse over GF(2^64) (uses PCLMUL/VPCLMUL via ker.gf64_matvec_lanes!)
    {
        tmp4.used = tmp4_mat_base;
        const uint32_t stride = n_var + n_rows;
        uint64_t* mat          = tmp4.alloc_array<uint64_t>(static_cast<size_t>(n_rows) * stride);
        uint64_t* elim_scratch = tmp4.alloc_array<uint64_t>(static_cast<size_t>(n_rows) * stride);
        if (!mat || !elim_scratch) return WirehairV3_BufferTooSmall;
        std::memset(mat, 0, static_cast<size_t>(n_rows) * stride * sizeof(uint64_t));
        for (uint32_t r = 0; r < n_rows; ++r) {
            uint64_t* mr = mat + static_cast<size_t>(r) * stride;
            for (uint32_t c = 0; c < 64u; ++c) {
                uint64_t v = ((C0_lo[r] >> c) & 1ULL);
                if ((C1_lo[r] >> c) & 1ULL) v ^= 2ULL; // theta = x = 2
                mr[c] = v;
            }
            for (uint32_t a = 0; a < d_def; ++a) {
                mr[64u + a] = ((C0_hi[r] >> a) & 1ULL);
            }
            mr[n_var + r] = 1ULL;
        }

        uint32_t r_piv = 0u;
        for (uint32_t r = 0; r < n_rows; ++r) row_perm[r] = r;

        for (uint32_t col = 0; col < n_var; ++col) {
            int32_t piv = -1;
            for (uint32_t r = r_piv; r < n_rows; ++r) {
                if (mat[static_cast<size_t>(r) * stride + col] != 0ULL) {
                    piv = static_cast<int32_t>(r);
                    break;
                }
            }
            if (piv < 0) return WirehairV3_NeedMore;
            const uint32_t upiv = static_cast<uint32_t>(piv);
            if (upiv != r_piv) {
                uint64_t* ra = mat + static_cast<size_t>(r_piv) * stride;
                uint64_t* rb = mat + static_cast<size_t>(upiv)  * stride;
                for (uint32_t j = col; j < stride; ++j) {
                    const uint64_t tv = ra[j]; ra[j] = rb[j]; rb[j] = tv;
                }
                const uint32_t tp = row_perm[r_piv]; row_perm[r_piv] = row_perm[upiv]; row_perm[upiv] = tp;
            }
            uint64_t* prow = mat + static_cast<size_t>(r_piv) * stride;
            const uint32_t rem_lanes = stride - col;
            const size_t   rem_bytes = static_cast<size_t>(rem_lanes) * sizeof(uint64_t);
            const uint64_t inv_p = gf64_inv_ref(prow[col]);
            if (inv_p != 1ULL) {
                ker.gf64_matvec_lanes(reinterpret_cast<uint8_t*>(elim_scratch), &inv_p,
                                      reinterpret_cast<const uint8_t*>(prow + col),
                                      1u, 1u, rem_bytes, rem_lanes);
                std::memcpy(prow + col, elim_scratch, rem_bytes);
            }
            uint32_t m_act = 0u;
            for (uint32_t r = 0; r < n_rows; ++r) {
                if (r == r_piv) continue;
                const uint64_t f = mat[static_cast<size_t>(r) * stride + col];
                if (f != 0ULL) {
                    act_rows[m_act] = r;
                    act_f[m_act]    = f;
                    ++m_act;
                }
            }
            if (m_act > 0u) {
                ker.gf64_matvec_lanes(reinterpret_cast<uint8_t*>(elim_scratch), act_f,
                                      reinterpret_cast<const uint8_t*>(prow + col),
                                      m_act, 1u, rem_bytes, rem_lanes);
                for (uint32_t m = 0; m < m_act; ++m) {
                    uint64_t* rrow = mat + static_cast<size_t>(act_rows[m]) * stride + col;
                    ker.xor_buf(reinterpret_cast<uint8_t*>(rrow),
                                reinterpret_cast<const uint8_t*>(elim_scratch) + static_cast<size_t>(m) * rem_bytes,
                                rem_bytes);
                }
            }
            ++r_piv;
        }

        for (uint32_t i = 0; i < n_var; ++i) {
            ws.close_piv_rows64[i] = row_perm[i];
        }
        for (uint32_t v = 0; v < n_var; ++v) {
            const uint64_t* mr = mat + static_cast<size_t>(v) * stride;
            for (uint32_t j = 0; j < n_var; ++j) {
                ws.M64_inv[v * n_var + j] = mr[n_var + row_perm[j]];
            }
        }
    }

    // 4b. Unconditional Portable Wh3U128 S-TAIL inversion over GF(2^D) (tail_bytes in {7, 9..14}, D = 8*tail_bytes > 52)!
    if (tail_bytes > 0u) {
        tmp4.used = tmp4_mat_base;
        const uint32_t stride = n_var + n_rows;
        Wh3U128* mat = tmp4.alloc_array<Wh3U128>(static_cast<size_t>(n_rows) * stride);
        if (!mat) return WirehairV3_BufferTooSmall;
        std::memset(mat, 0, static_cast<size_t>(n_rows) * stride * sizeof(Wh3U128));
        for (uint32_t r = 0; r < n_rows; ++r) {
            Wh3U128* mr = mat + static_cast<size_t>(r) * stride;
            for (uint32_t c = 0; c < 64u; ++c) {
                uint64_t v = ((C0_lo[r] >> c) & 1ULL);
                if ((C1_lo[r] >> c) & 1ULL) v ^= 2ULL;
                mr[c] = Wh3U128::from_u64(v);
            }
            for (uint32_t a = 0; a < d_def; ++a) {
                mr[64u + a] = Wh3U128::from_u64((C0_hi[r] >> a) & 1ULL);
            }
            mr[n_var + r] = Wh3U128::from_u64(1ULL);
        }

        uint32_t r_piv = 0u;
        for (uint32_t r = 0; r < n_rows; ++r) row_perm[r] = r;

        for (uint32_t col = 0; col < n_var; ++col) {
            int32_t piv = -1;
            for (uint32_t r = r_piv; r < n_rows; ++r) {
                if (!mat[static_cast<size_t>(r) * stride + col].is_zero()) {
                    piv = static_cast<int32_t>(r);
                    break;
                }
            }
            if (piv < 0) return WirehairV3_NeedMore;
            const uint32_t upiv = static_cast<uint32_t>(piv);
            if (upiv != r_piv) {
                Wh3U128* ra = mat + static_cast<size_t>(r_piv) * stride;
                Wh3U128* rb = mat + static_cast<size_t>(upiv)  * stride;
                for (uint32_t j = col; j < stride; ++j) {
                    const Wh3U128 tv = ra[j]; ra[j] = rb[j]; rb[j] = tv;
                }
                const uint32_t tp = row_perm[r_piv]; row_perm[r_piv] = row_perm[upiv]; row_perm[upiv] = tp;
            }
            Wh3U128* prow = mat + static_cast<size_t>(r_piv) * stride;
            const Wh3U128 inv_p = wh3_tail_inv(prow[col], tail_bytes);
            for (uint32_t j = col; j < stride; ++j) {
                prow[j] = wh3_tail_mul(prow[j], inv_p, tail_bytes);
            }
            for (uint32_t r = 0; r < n_rows; ++r) {
                if (r == r_piv) continue;
                Wh3U128* rrow = mat + static_cast<size_t>(r) * stride;
                const Wh3U128 f = rrow[col];
                if (f.is_zero()) continue;
                for (uint32_t j = col; j < stride; ++j) {
                    if (!prow[j].is_zero()) rrow[j] ^= wh3_tail_mul(f, prow[j], tail_bytes);
                }
            }
            ++r_piv;
        }

        for (uint32_t i = 0; i < n_var; ++i) {
            ws.close_piv_rows_tail[i] = row_perm[i];
        }
        for (uint32_t v = 0; v < n_var; ++v) {
            const Wh3U128* mr = mat + static_cast<size_t>(v) * stride;
            for (uint32_t j = 0; j < n_var; ++j) {
                ws.Mtail_inv[v * n_var + j] = mr[n_var + row_perm[j]];
            }
        }
    }

    return WirehairV3_Success;
}

// ============================================================================
// Stage 2: Disjoint-Strip Payload Execution (Shared by Encoder & Decoder, MT-safe!)
// ============================================================================

template <typename ColIdx, bool IsRing>
struct Wh3StripExecCtx {
    const Wh3CodeStatic<ColIdx, IsRing>* code;
    Wh3SolveWorkspace<ColIdx, IsRing>*   ws;
    const Wh3KernelTable*                kernels;
    bool                                 is_decoder;
    uint32_t                             n_rx;
    uint32_t                             block_bytes;
    uint32_t                             num_u64_lanes;
    uint32_t                             tail_bytes;
    uint32_t                             num_std_strips;
    uint32_t                             total_strips;
    uint32_t                             active_workers;

    // Encoder pointers:
    const Wh3EncoderBase*                enc_base;
    uint8_t*                             enc_pad_last;
    uint8_t*                             enc_prepared_Y;

    // Decoder pointers:
    Wh3DecoderBase*                      dec_base;
};

template <typename ColIdx, bool IsRing>
void wh3_execute_one_strip(
    const Wh3StripExecCtx<ColIdx, IsRing>& ctx,
    uint8_t* worker_mem,
    size_t byte_off,
    size_t strip_len,
    bool is_tail_strip) noexcept
{
    const auto& code = *ctx.code;
    const auto& ws   = *ctx.ws;
    const auto& ker  = *ctx.kernels;
    const Wh3SparseParams& p = code.p;
    const size_t sc  = ws.strip_cap;

    // Carve worker's 64B-aligned private buffers (exact match to wh3_compute_work_slab_bytes!)
    const size_t close_rhs_rows = WH3_CLOSURE_B0 + static_cast<size_t>(p.max_left_rows) + WH3_CLOSURE_H + 8u;
    Wh3Arena warena{worker_mem, ws.worker_slice_bytes, 0u};
    uint8_t* strip_X       = warena.alloc_array<uint8_t>(static_cast<size_t>(p.n_b) * sc);
    uint8_t* strip_res     = warena.alloc_array<uint8_t>(static_cast<size_t>(ws.q_cap) * sc);
    uint8_t* strip_buckets = warena.alloc_array<uint8_t>(static_cast<size_t>(WH3_SKETCH_BKTS) * sc);
    uint8_t* tag64_table   = warena.alloc_array<uint8_t>(8u * 256u * sc);
    uint8_t* close_rhs_all = warena.alloc_array<uint8_t>((close_rhs_rows + 256u) * sc);
    uint8_t* close_piv_rhs = close_rhs_all + close_rhs_rows * sc;
    uint8_t* close_vars    = close_piv_rhs + 128u * sc;

    auto get_rx_strip_ptr = [&](uint32_t r) noexcept -> const uint8_t* {
        if (!ctx.is_decoder) {
            const uint8_t* blk = wh3_encoder_source_block_ptr(ctx.enc_base, r, ctx.enc_pad_last);
            return blk + byte_off;
        } else {
            const uint32_t slot = ctx.dec_base->rx_slots[r];
            const uint8_t* blk = (slot < p.K)
                ? (ctx.dec_base->output_blocks + static_cast<size_t>(slot) * ctx.block_bytes)
                : (ctx.dec_base->extra_blocks  + static_cast<size_t>(slot - p.K) * ctx.block_bytes);
            return blk + byte_off;
        }
    };

    // 1. Forward Peel #1 (with inactivated columns set to 0) -> strip_X holds X_0
    for (uint32_t j = 0; j < ws.u_count; ++j) {
        std::memset(strip_X + static_cast<size_t>(ws.inact_cols[j]) * sc, 0, strip_len);
    }

    for (uint32_t t = 0; t < ws.p0_count; ++t) {
        const uint32_t r    = ws.piv_row[t];
        const uint32_t pcol = ws.piv_col[t];
        uint8_t* dst = strip_X + static_cast<size_t>(pcol) * sc;
        Wh3ChunkedXor64 acc(ker, dst, strip_len);
        if (r < ctx.n_rx) acc.push(get_rx_strip_ptr(r));
        for (uint32_t e = ws.row_edge_off[r]; e < ws.row_edge_off[r + 1u]; ++e) {
            const uint32_t c = ws.edge_list_col[e];
            if (c != pcol) acc.push(strip_X + static_cast<size_t>(c) * sc);
        }
        acc.finish();
    }

    // 2. Form residual RHS strips k = 0 .. q_count - 1 and replay recorded forward LU XOR ops!
    for (uint32_t k = 0; k < ws.q_count; ++k) {
        const uint32_t r = ws.res_rows[k];
        uint8_t* dst = strip_res + static_cast<size_t>(k) * sc;
        Wh3ChunkedXor64 acc(ker, dst, strip_len);
        if (r < ctx.n_rx) acc.push(get_rx_strip_ptr(r));
        for (uint32_t e = ws.row_edge_off[r]; e < ws.row_edge_off[r + 1u]; ++e) {
            acc.push(strip_X + static_cast<size_t>(ws.edge_list_col[e]) * sc);
        }
        acc.finish();
    }

    for (uint32_t op = 0; op < ws.lu_op_count; ++op) {
        ker.xor_buf(strip_res + static_cast<size_t>(ws.lu_dst[op]) * sc,
                    strip_res + static_cast<size_t>(ws.lu_src[op]) * sc,
                    strip_len);
    }

    // 3. Bottom-up back-substitution on Row-Echelon bres_echelon to get particular U_X (with X_free = 0)!
    const uint32_t bwords = ws.bres_words;
    for (int32_t j = static_cast<int32_t>(ws.u_count) - 1; j >= 0; --j) {
        const uint32_t uj  = static_cast<uint32_t>(j);
        uint8_t* dst_inact = strip_X + static_cast<size_t>(ws.inact_cols[uj]) * sc;
        const int32_t er   = ws.inact_piv_row[uj];
        if (er < 0) {
            std::memset(dst_inact, 0, strip_len);
            continue;
        }
        std::memcpy(dst_inact, strip_res + static_cast<size_t>(er) * sc, strip_len);

        const uint64_t* rw = ws.bres_echelon + static_cast<size_t>(er) * bwords;
        const uint32_t  w0 = uj >> 6;
        uint64_t mask = ((uj & 63u) == 63u) ? 0ULL : (rw[w0] & (~0ULL << ((uj & 63u) + 1u)));
        for (uint32_t w = w0; w < bwords; ++w) {
            uint64_t word = (w == w0) ? mask : rw[w];
            while (word != 0ULL) {
                const uint32_t bit = wh3_ctz32(static_cast<uint32_t>(word)) < 32u
                    ? wh3_ctz32(static_cast<uint32_t>(word))
                    : (32u + wh3_ctz32(static_cast<uint32_t>(word >> 32)));
                const uint32_t col2 = (w << 6) + bit;
                if (col2 < ws.u_count) {
                    ker.xor_buf(dst_inact, strip_X + static_cast<size_t>(ws.inact_cols[col2]) * sc, strip_len);
                }
                word &= (word - 1ULL);
            }
        }
    }

    // 4. Forward Peel #2 to complete particular solution X_part[0 .. n_b - 1]!
    for (uint32_t t = 0; t < ws.p0_count; ++t) {
        const uint32_t r    = ws.piv_row[t];
        const uint32_t pcol = ws.piv_col[t];
        uint8_t* dst = strip_X + static_cast<size_t>(pcol) * sc;
        Wh3ChunkedXor64 acc(ker, dst, strip_len);
        if (r < ctx.n_rx) acc.push(get_rx_strip_ptr(r));
        for (uint32_t e = ws.row_edge_off[r]; e < ws.row_edge_off[r + 1u]; ++e) {
            const uint32_t c = ws.edge_list_col[e];
            if (c != pcol) acc.push(strip_X + static_cast<size_t>(c) * sc);
        }
        acc.finish();
    }

    // 5. Accumulate 512-bucket 8x64 One-Hot GF(2^24)^* Cube Sketch Gamma * X_part (<= 32 KiB L1D-resident!)
    std::memset(strip_buckets, 0, static_cast<size_t>(WH3_SKETCH_BKTS) * sc);
    for (uint32_t c = 0; c < p.n_b; ++c) {
        const uint64_t h48 = wh3_cube8_sketch48(c, code.sketch_key);
        const uint8_t* sp  = strip_X + static_cast<size_t>(c) * sc;
        for (uint32_t bk = 0; bk < WH3_SKETCH_BANKS; ++bk) {
            const uint32_t idx = bk * 64u + static_cast<uint32_t>((h48 >> (6u * bk)) & 63ULL);
            ker.xor_buf(strip_buckets + static_cast<size_t>(idx) * sc, sp, strip_len);
        }
    }

    // Project 512 buckets through R_0 (12 rows), copy leftover rows, and project R_H (52 rows) -> close_rhs_all
    auto project_sketch_row = [&](const uint64_t proj_row[WH3_SKETCH_BANKS], uint8_t* out_row) noexcept {
        std::memset(out_row, 0, strip_len);
        const uint8_t* bptrs[WH3_SKETCH_BKTS];
        uint32_t m = 0u;
        for (uint32_t bk = 0; bk < WH3_SKETCH_BANKS; ++bk) {
            uint64_t mask = proj_row[bk];
            while (mask != 0ULL) {
                const uint32_t bit = wh3_ctz64(mask);
                bptrs[m++] = strip_buckets + static_cast<size_t>(bk * 64u + bit) * sc;
                mask &= (mask - 1ULL);
            }
        }
        if (m > 0u) ker.xor_assign_multi(out_row, bptrs, m, strip_len);
    };

    for (uint32_t b = 0; b < WH3_CLOSURE_B0; ++b) {
        project_sketch_row(code.R0_mat[b], close_rhs_all + static_cast<size_t>(b) * sc);
    }
    for (uint32_t m = 0; m < ws.left_row_count; ++m) {
        std::memcpy(close_rhs_all + static_cast<size_t>(12u + m) * sc,
                    strip_res + static_cast<size_t>(ws.left_res_rows[m]) * sc,
                    strip_len);
    }
    for (uint32_t k = 0; k < WH3_CLOSURE_H; ++k) {
        project_sketch_row(code.RH_mat[k], close_rhs_all + static_cast<size_t>(12u + ws.left_row_count + k) * sc);
    }

    // 6. Solve V = (L_0[0..11], Z[0..51], X_free[0..d-1]) in 1 vectorized matvec (unconditional portable Wh3U128 S-TAIL!)
    const uint32_t n_var = ws.n_close_vars;
    if (!is_tail_strip) {
        for (uint32_t j = 0; j < n_var; ++j) {
            std::memcpy(close_piv_rhs + static_cast<size_t>(j) * sc,
                        close_rhs_all + static_cast<size_t>(ws.close_piv_rows64[j]) * sc,
                        strip_len);
        }
        ker.gf64_matvec_lanes(close_vars, ws.M64_inv, close_piv_rhs, n_var, n_var, sc, strip_len >> 3);
    } else {
        Wh3U128 piv_rhs[WH3_MAX_CLOSE_VAR];
        for (uint32_t j = 0; j < n_var; ++j) {
            piv_rhs[j] = wh3_tail_load(
                close_rhs_all + static_cast<size_t>(ws.close_piv_rows_tail[j]) * sc,
                static_cast<uint32_t>(strip_len));
        }
        for (uint32_t v = 0; v < n_var; ++v) {
            Wh3U128 acc{};
            const Wh3U128* mrow = ws.Mtail_inv + static_cast<size_t>(v) * n_var;
            for (uint32_t j = 0; j < n_var; ++j) {
                if (!piv_rhs[j].is_zero() && !mrow[j].is_zero()) {
                    acc ^= wh3_tail_mul(mrow[j], piv_rhs[j], static_cast<uint32_t>(strip_len));
                }
            }
            wh3_tail_store(close_vars + static_cast<size_t>(v) * sc, acc, static_cast<uint32_t>(strip_len));
        }
    }

    // 7. Build 8 x 256 subset table on A[0..63] = close_vars[0..63] (<= 128 KiB L2-hot!)
    ker.build_tag64_table(tag64_table, close_vars, sc, strip_len);

    // 8. Final Output Write (SAFE AFTER ALL PHASE-1 READS FOR THIS STRIP ARE COMPLETE!):
    const uint8_t* x_free_base = close_vars + 64u * sc;
    if (!ctx.is_decoder) {
        for (uint32_t c = 0; c < p.n_b; ++c) {
            uint8_t* y_dst = ctx.enc_prepared_Y + static_cast<size_t>(c) * ctx.block_bytes + byte_off;
            std::memcpy(y_dst, strip_X + static_cast<size_t>(c) * sc, strip_len);
            uint64_t fr = ws.total_free[c];
            while (fr != 0ULL) {
                const uint32_t a = wh3_ctz32(static_cast<uint32_t>(fr)) < 32u
                    ? wh3_ctz32(static_cast<uint32_t>(fr))
                    : (32u + wh3_ctz32(static_cast<uint32_t>(fr >> 32)));
                ker.xor_buf(y_dst, x_free_base + static_cast<size_t>(a) * sc, strip_len);
                fr &= (fr - 1ULL);
            }
            const uint64_t fused_mask = ws.total_tag[c] ^ wh3_col_aux_mask64(code.mask_key, c);
            ker.apply_tag64_table(y_dst, fused_mask, tag64_table, sc, strip_len);
        }
        for (uint32_t d = 0; d < p.b_dummy; ++d) {
            const uint32_t dcol = p.n_b + d;
            uint8_t* y_dst = ctx.enc_prepared_Y + static_cast<size_t>(dcol) * ctx.block_bytes + byte_off;
            std::memset(y_dst, 0, strip_len);
            ker.apply_tag64_table(y_dst, wh3_col_aux_mask64(code.mask_key, dcol), tag64_table, sc, strip_len);
        }
    } else {
        for (uint32_t idx = 0; idx < ws.e_missing; ++idx) {
            const uint32_t sys_id = ws.miss_sys_ids[idx];
            uint8_t* out_dst = ctx.dec_base->output_blocks + static_cast<size_t>(sys_id) * ctx.block_bytes + byte_off;
            const uint32_t tbeg = ws.miss_tap_off[idx];
            const uint32_t tend = ws.miss_tap_off[idx + 1u];
            Wh3ChunkedXor64 acc(ker, out_dst, strip_len);
            for (uint32_t e = tbeg; e < tend; ++e) {
                acc.push(strip_X + static_cast<size_t>(ws.miss_tap_cols[e]) * sc);
            }
            acc.finish();
            uint64_t fr = ws.miss_fused_free[idx];
            while (fr != 0ULL) {
                const uint32_t a = wh3_ctz32(static_cast<uint32_t>(fr)) < 32u
                    ? wh3_ctz32(static_cast<uint32_t>(fr))
                    : (32u + wh3_ctz32(static_cast<uint32_t>(fr >> 32)));
                ker.xor_buf(out_dst, x_free_base + static_cast<size_t>(a) * sc, strip_len);
                fr &= (fr - 1ULL);
            }
            ker.apply_tag64_table(out_dst, ws.miss_fused_tag[idx], tag64_table, sc, strip_len);
        }
    }
}

template <typename ColIdx, bool IsRing>
void wh3_strip_worker_entry(void* vctx, uint32_t worker_id) noexcept {
    auto* ctx = static_cast<Wh3StripExecCtx<ColIdx, IsRing>*>(vctx);
    uint8_t* wmem = ctx->ws->work_slab + static_cast<size_t>(worker_id) * ctx->ws->worker_slice_bytes;
    const size_t std_total_bytes = static_cast<size_t>(ctx->num_u64_lanes) * 8u;
    const size_t sc = ctx->ws->strip_cap;

    for (uint32_t s_idx = worker_id; s_idx < ctx->total_strips; s_idx += ctx->active_workers) {
        if (s_idx < ctx->num_std_strips) {
            const size_t off = static_cast<size_t>(s_idx) * sc;
            const size_t len = (std_total_bytes - off > sc) ? sc : (std_total_bytes - off);
            wh3_execute_one_strip(*ctx, wmem, off, len, false);
        } else {
            wh3_execute_one_strip(*ctx, wmem, std_total_bytes, ctx->tail_bytes, true);
        }
    }
}

template <typename ColIdx, bool IsRing>
void wh3_dispatch_strips(
    Wh3StripExecCtx<ColIdx, IsRing>& ctx,
    const WirehairV3Exec& exec) noexcept
{
    wh3_split_sparse_lanes(ctx.block_bytes, ctx.num_u64_lanes, ctx.tail_bytes);
    const size_t std_bytes = static_cast<size_t>(ctx.num_u64_lanes) * 8u;
    const size_t sc = ctx.ws->strip_cap;
    ctx.num_std_strips = static_cast<uint32_t>((std_bytes + sc - 1u) / sc);
    ctx.total_strips   = ctx.num_std_strips + ((ctx.tail_bytes > 0u) ? 1u : 0u);

    const uint32_t mw = ctx.ws->max_workers;
    const uint32_t W  = (exec.parallel_for != nullptr && mw > 1u)
        ? ((ctx.total_strips < mw) ? ctx.total_strips : mw)
        : 1u;
    ctx.active_workers = (W > 0u) ? W : 1u;
    if (ctx.active_workers > 1u) {
        exec.parallel_for(exec.exec_ctx, ctx.active_workers, wh3_strip_worker_entry<ColIdx, IsRing>, &ctx);
    } else {
        wh3_strip_worker_entry<ColIdx, IsRing>(&ctx, 0u);
    }
}

// ============================================================================
// High-Level Template Wrappers for R1 and R2 Encoder / Decoder
// ============================================================================

template <typename ColIdx, bool IsRing>
bool wh3_sparse_encoder_layout_impl(
    uint32_t K,
    uint32_t S,
    uint32_t max_workers,
    Wh3Arena* arena,
    Wh3EncoderBase* enc,
    size_t& total_bytes) noexcept
{
    const Wh3SparseParams p = wh3_compute_sparse_params(K, IsRing, 0u);
    uint32_t nl = 0u, tb = 0u;
    wh3_split_sparse_lanes(S, nl, tb);
    uint32_t sc = 64u, eff_w = 1u;
    wh3_plan_strip_workers(IsRing, S, max_workers, sc, eff_w);

    Wh3SparseEncoder<ColIdx, IsRing>* st = nullptr;
    if (!Wh3Arena::add_bytes_checked(total_bytes, 1u, sizeof(Wh3SparseEncoder<ColIdx, IsRing>))) return false;
    if (arena != nullptr) {
        st = arena->alloc_array<Wh3SparseEncoder<ColIdx, IsRing>>(1u);
        if (!st) return false;
    }

    if (!wh3_layout_sparse_common<ColIdx, IsRing>(
            p, eff_w, sc, tb > 0u, false, arena,
            st ? &st->code : nullptr,
            st ? &st->ws   : nullptr,
            total_bytes)) {
        return false;
    }

    const size_t prep_bytes = static_cast<size_t>(p.n_b + p.b_dummy) * S;
    if (!Wh3Arena::add_bytes_checked(total_bytes, p.n_b + p.b_dummy, S)) return false;
    if (arena != nullptr) {
        st->prepared_Y = arena->alloc_array<uint8_t>(prep_bytes);
        if (!st->prepared_Y) return false;
    }

    if (!Wh3Arena::add_bytes_checked(total_bytes, 1u, S)) return false; // pad_last_blk only (`emit_scratch` deleted!)
    if (arena != nullptr) {
        st->pad_last_blk = arena->alloc_array<uint8_t>(S);
        if (!st->pad_last_blk) return false;
        if (enc != nullptr) enc->regime_state = st;
    }
    return true;
}

template <typename ColIdx, bool IsRing>
bool wh3_sparse_encoder_post_init(Wh3EncoderBase* enc) noexcept {
    auto* st = static_cast<Wh3SparseEncoder<ColIdx, IsRing>*>(enc->regime_state);
    const Wh3SparseParams p = wh3_compute_sparse_params(enc->K, IsRing, 0u);
    return wh3_init_code_static<ColIdx, IsRing>(st->code, p, enc->desc.seed, st->ws.work_slab, st->ws.work_slab_bytes);
}

template <typename ColIdx, bool IsRing>
WirehairV3Result wh3_sparse_encoder_encode_impl(Wh3EncoderBase* enc) noexcept {
    auto* st = static_cast<Wh3SparseEncoder<ColIdx, IsRing>*>(enc->regime_state);
    // P0-5: Materialize immutable `pad_last_blk` once sequentially before dispatching parallel strip workers!
    wh3_prepare_encoder_last_block(enc, st->pad_last_blk);

    uint32_t* l0_ids = reinterpret_cast<uint32_t*>(st->ws.total_free);
    for (uint32_t i = 0; i < enc->K; ++i) l0_ids[i] = i;

    const WirehairV3Result cres = wh3_compile_sparse_plan<ColIdx, IsRing>(
        st->code, st->ws, l0_ids, enc->K, enc->block_bytes, *enc->kernels);
    if (cres != WirehairV3_Success) return WirehairV3_BadSeed;

    Wh3StripExecCtx<ColIdx, IsRing> ctx{};
    ctx.code           = &st->code;
    ctx.ws             = &st->ws;
    ctx.kernels        = enc->kernels;
    ctx.is_decoder     = false;
    ctx.n_rx           = enc->K;
    ctx.block_bytes    = enc->block_bytes;
    ctx.enc_base       = enc;
    ctx.enc_pad_last   = st->pad_last_blk;
    ctx.enc_prepared_Y = st->prepared_Y;

    wh3_dispatch_strips<ColIdx, IsRing>(ctx, enc->exec);
    enc->encoded_ready = true;
    return WirehairV3_Success;
}

template <typename ColIdx, bool IsRing>
WirehairV3Result wh3_sparse_encoder_emit_repair_impl(
    const Wh3EncoderBase* enc,
    uint32_t repair_id,
    uint8_t* out,
    uint32_t out_bytes) noexcept
{
    const auto* st = static_cast<const Wh3SparseEncoder<ColIdx, IsRing>*>(enc->regime_state);
    uint32_t all_taps[1600];
    uint32_t all_cnt = 0u;
    uint64_t tag_unused = 0ULL;
    wh3_generate_packet_row<ColIdx, IsRing>(
        st->code, repair_id, nullptr, all_taps, &all_cnt, tag_unused);

    const size_t S = enc->block_bytes;
    const uint8_t* ptrs[64];
    if (all_cnt == 0u) {
        std::memset(out, 0, out_bytes);
        return WirehairV3_Success;
    }
    const uint32_t m0 = (all_cnt < 64u) ? all_cnt : 64u;
    for (uint32_t i = 0; i < m0; ++i) {
        ptrs[i] = st->prepared_Y + static_cast<size_t>(all_taps[i]) * S;
    }
    enc->kernels->xor_assign_multi(out, ptrs, m0, out_bytes);
    for (uint32_t off = 64u; off < all_cnt; off += 64u) {
        const uint32_t m = (all_cnt - off < 64u) ? (all_cnt - off) : 64u;
        for (uint32_t i = 0; i < m; ++i) {
            ptrs[i] = st->prepared_Y + static_cast<size_t>(all_taps[off + i]) * S;
        }
        enc->kernels->xor_accum_multi(out, ptrs, m, out_bytes);
    }
    return WirehairV3_Success;
}

template <typename ColIdx, bool IsRing>
bool wh3_sparse_decoder_layout_impl(
    uint32_t K,
    uint32_t S,
    uint32_t max_extra,
    uint32_t max_workers,
    Wh3Arena* arena,
    Wh3DecoderBase* dec,
    size_t& total_bytes) noexcept
{
    const Wh3SparseParams p = wh3_compute_sparse_params(K, IsRing, max_extra);
    uint32_t nl = 0u, tb = 0u;
    wh3_split_sparse_lanes(S, nl, tb);
    uint32_t sc = 64u, eff_w = 1u;
    wh3_plan_strip_workers(IsRing, S, max_workers, sc, eff_w);

    Wh3SparseDecoder<ColIdx, IsRing>* st = nullptr;
    if (!Wh3Arena::add_bytes_checked(total_bytes, 1u, sizeof(Wh3SparseDecoder<ColIdx, IsRing>))) return false;
    if (arena != nullptr) {
        st = arena->alloc_array<Wh3SparseDecoder<ColIdx, IsRing>>(1u);
        if (!st) return false;
    }

    if (!wh3_layout_sparse_common<ColIdx, IsRing>(
            p, eff_w, sc, tb > 0u, true, arena,
            st ? &st->code : nullptr,
            st ? &st->ws   : nullptr,
            total_bytes)) {
        return false;
    }
    if (arena != nullptr && dec != nullptr) {
        dec->regime_state = st;
    }
    return true;
}

template <typename ColIdx, bool IsRing>
bool wh3_sparse_decoder_post_init(Wh3DecoderBase* dec) noexcept {
    auto* st = static_cast<Wh3SparseDecoder<ColIdx, IsRing>*>(dec->regime_state);
    const Wh3SparseParams p = wh3_compute_sparse_params(dec->K, IsRing, dec->max_extra_repairs);
    return wh3_init_code_static<ColIdx, IsRing>(st->code, p, dec->desc.seed, st->ws.work_slab, st->ws.work_slab_bytes);
}

template <typename ColIdx, bool IsRing>
WirehairV3Result wh3_sparse_decoder_solve_impl(Wh3DecoderBase* dec) noexcept {
    if (dec->committed_count < dec->K) return WirehairV3_NeedMore;
    if (dec->sys_received_count == dec->K) {
        dec->decoded_ready = true;
        return WirehairV3_Success;
    }

    auto* st = static_cast<Wh3SparseDecoder<ColIdx, IsRing>*>(dec->regime_state);
    const WirehairV3Result cres = wh3_compile_sparse_plan<ColIdx, IsRing>(
        st->code, st->ws, dec->rx_ids, dec->committed_count, dec->block_bytes, *dec->kernels);
    if (cres != WirehairV3_Success) return cres;

    // Precompile fused missing-systematic equations ONLY for missing sys_id < K!
    uint32_t e_miss = 0u;
    uint32_t tap_cur = 0u;
    const uint32_t miss_mult = (dec->K >= 16384u) ? 9u : 12u;
    const uint32_t tap_cap = miss_mult * dec->K + 16384u;
    ColIdx row_buf[1600];
    for (uint32_t sys_id = 0; sys_id < dec->K; ++sys_id) {
        if ((dec->sys_received_bits[sys_id >> 6] >> (sys_id & 63u)) & 1ULL) continue;
        st->ws.miss_sys_ids[e_miss] = sys_id;
        st->ws.miss_tap_off[e_miss] = tap_cur;

        uint64_t tau_i = 0ULL;
        const uint32_t sp_cnt = wh3_generate_packet_row<ColIdx, IsRing>(
            st->code, sys_id, row_buf, nullptr, nullptr, tau_i);
        if (tap_cur + sp_cnt > tap_cap) return WirehairV3_BufferTooSmall;
        std::memcpy(st->ws.miss_tap_cols + tap_cur, row_buf, static_cast<size_t>(sp_cnt) * sizeof(ColIdx));
        tap_cur += sp_cnt;

        uint64_t fused_tg = tau_i;
        uint64_t fused_fr = 0ULL;
        for (uint32_t j = 0; j < sp_cnt; ++j) {
            const uint32_t c = row_buf[j];
            fused_tg ^= st->ws.total_tag[c];
            fused_fr ^= st->ws.total_free[c];
        }
        st->ws.miss_fused_tag[e_miss]  = fused_tg;
        st->ws.miss_fused_free[e_miss] = fused_fr;
        ++e_miss;
    }
    st->ws.miss_tap_off[e_miss] = tap_cur;
    st->ws.e_missing = e_miss;

    Wh3StripExecCtx<ColIdx, IsRing> ctx{};
    ctx.code        = &st->code;
    ctx.ws          = &st->ws;
    ctx.kernels     = dec->kernels;
    ctx.is_decoder  = true;
    ctx.n_rx        = dec->committed_count;
    ctx.block_bytes = dec->block_bytes;
    ctx.dec_base    = dec;

    wh3_dispatch_strips<ColIdx, IsRing>(ctx, dec->exec);
    dec->decoded_ready = true;
    return WirehairV3_Success;
}

} // namespace wirehair_v3
