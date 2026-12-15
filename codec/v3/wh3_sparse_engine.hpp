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
        p.u_cap = (K / 32u) + 512u;
    } else {
        p.u_cap = p.L_slots * 44u + p.p_pool + 384u;
    }
    if (p.u_cap > p.n_b) p.u_cap = p.n_b;

    p.max_rx    = K + max_extra_repairs;
    p.max_rows  = p.max_rx + p.s_checks;
    const uint32_t deg_mult = (K >= 16384u) ? 9u : 12u;
    // Holds packet CSR during S1.0..S1.1, then packed [peel_edges | 64 zero pad | res_edges] from S1.2..Stage 2!
    p.max_edges = deg_mult * p.max_rx + p.n_b + 32768u;

    const uint32_t q_est     = p.u_cap + max_extra_repairs + 16u;
    const uint64_t dense_cap = (static_cast<uint64_t>(p.u_cap) * q_est) / 8ULL +
                               72ULL * ((p.u_cap / 6u) + 64u) + 4096ULL;
    const uint64_t ring_cap  = static_cast<uint64_t>(p.u_cap) * 780ULL + 32768ULL;
    const uint64_t lu_est    = (!is_ring || dense_cap < ring_cap) ? dense_cap : ring_cap;
    p.max_lu_ops = (lu_est > 16000000ULL) ? 16000000u : static_cast<uint32_t>(lu_est);

    const uint32_t avail_left = max_extra_repairs + WH3_MAX_DEFIC;
    p.max_left_rows = (avail_left < WH3_MAX_LEFT_ROWS) ? avail_left : WH3_MAX_LEFT_ROWS;
    return p;
}

struct Wh3HcdfTable {
    double val[1025];
};

consteval Wh3HcdfTable wh3_make_hcdf_table() noexcept {
    Wh3HcdfTable t{};
    t.val[0] = 0.0;
    t.val[1] = 0.0;
    constexpr double c_h = 0.007406;
    constexpr double b0  = 1.0 - c_h;
    double hsum = 0.0, pw = 1.0;
    for (int d = 2; d <= 1024; ++d) {
        hsum += pw / static_cast<double>(d);
        t.val[d] = hsum;
        pw *= b0;
    }
    for (int d = 2; d <= 1024; ++d) t.val[d] /= hsum;
    return t;
}

inline constexpr Wh3HcdfTable WH3_HCDF = wh3_make_hcdf_table();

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

    // Prebuilt s_checks LDPC check rows CSR (generated once at init, strictly sorted, <= 2 * n_b edges!)
    uint32_t*       chk_row_off;    // [s_checks + 1]
    ColIdx*         chk_edges;      // [2 * n_b]
};

inline void wh3_cpu_relax() noexcept {
#if defined(__x86_64__) || defined(_M_X64) || defined(__i386__)
    __asm__ volatile("pause" ::: "memory");
#elif defined(__aarch64__) || defined(_M_ARM64)
    __asm__ volatile("yield" ::: "memory");
#endif
}

inline void wh3_wave_caps_for_k(uint32_t K, bool is_ring, uint32_t& out_max_waves, uint32_t& out_max_tasks) noexcept {
    if (is_ring) {
        out_max_waves = 1024u;
        out_max_tasks = 8192u;
    } else if (K >= 16384u) {
        out_max_waves = 2048u;
        out_max_tasks = 16384u;
    } else {
        out_max_waves = 256u;
        out_max_tasks = 1024u;
    }
}

template <typename ColIdx, bool IsRing>
struct Wh3SolveWorkspace {
    uint32_t  max_workers;
    uint32_t  strip_cap;
    uint32_t  q_cap;

    // Dynamic packet CSR (N_rx packet rows ONLY; s_checks LDPC rows borrow code.chk_edges directly!)
    uint32_t* row_edge_off;    // [max_rx + 1]
    ColIdx*   edge_list_col;   // [max_edges]
    uint64_t* row_init_tag;    // [max_rx]

    // Peel & Inactivation output + packed linear off-diagonal peel & residual tapes (aliased in edge_list_col!)
    uint32_t  p0_count;
    uint32_t  u_count;
    uint32_t  q_count;
    uint32_t  d_defic;
    uint32_t* piv_row;         // [n_b]
    ColIdx*   piv_col;         // [n_b]
    ColIdx*   inact_cols;      // [u_cap]
    uint32_t* res_rows;        // [q_cap]
    uint16_t* peel_deg;        // [n_b]
    uint16_t* res_deg;         // [q_cap]
    uint32_t  peel_edges_len;
    uint32_t  res_edges_off;
    uint32_t  res_edges_len;
    uint32_t  num_s12_slabs;

    // Topological wave-task schedule for single-strip_X 8-CCD parallel peeling (0 strip_X replication!):
    uint32_t  max_peel_waves;
    uint32_t  max_peel_tasks;
    uint32_t  num_peel_waves;
    uint32_t  num_peel_tasks;
    uint16_t* wave_task_base;  // [max_peel_waves + 1]
    uint32_t* task_t_beg;      // [max_peel_tasks + 1]
    uint32_t* task_pe_off;     // [max_peel_tasks + 1]
    uint8_t*  task_ccd;        // [max_peel_tasks] (0..7 CCD affinity, 0xFF = dynamic)
    uint64_t* has_dep_bits;    // [(n_b + 63) / 64] 1-bit transitive inactive dependence per pivot t

    // M4RI (k = 6) panel forward LU + sparse back-substitution tape + packed upper-triangular bres_echelon
    uint32_t  rank_count;
    uint32_t  lu_tape_len;
    uint32_t  bsub_tape_end;
    uint32_t* lu_tape;          // [max_lu_ops]
    uint32_t  bres_words;
    uint32_t  bres_cap_words;
    uint64_t* bres_echelon;     // [bres_cap_words] packed upper-triangular suffix words
    uint32_t* bres_row_off;     // [u_cap]
    uint16_t* bres_row_w0;      // [u_cap]
    uint16_t* bres_row_wlen;    // [u_cap]
    uint32_t* echelon_phys_row; // [u_cap]
    uint32_t* echelon_piv_col;  // [u_cap]
    int32_t*  inact_piv_row;    // [u_cap] (-1 if free inactive, else echelon row index in [0..rank_count))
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
    bool                              l0_plan_cached;
};

template <typename ColIdx, bool IsRing>
struct Wh3SparseDecoder {
    Wh3CodeStatic<ColIdx, IsRing>     code;
    Wh3SolveWorkspace<ColIdx, IsRing> ws;
};

// Compute Stage 2 strip width & capped active workers (full ZMM width >= 64B, 16B XMM narrowing deleted!):
//   - Encoder 1T (when prepared_Y <= 26 MiB): 256B 4-ZMM super-strips in-place inside prepared_Y (6 passes at S=1408!)
//   - Encoder 63T                           : 64B 1-ZMM parallel strips in-place inside prepared_Y (0B strip_X!)
//   - Decoder 1T & 63T                      : 64B 1-ZMM shared strip_X workspace (1T == 63T RAM, 0 strip_X replication!)
inline void wh3_plan_strip_workers(
    const Wh3SparseParams& p,
    bool is_decoder,
    uint32_t S,
    uint32_t req_workers,
    uint32_t& out_strip_cap,
    uint32_t& out_eff_workers) noexcept
{
    uint32_t nl = 0u, tb = 0u;
    wh3_split_sparse_lanes(S, nl, tb);
    const uint32_t std_bytes = nl * 8u;
    if (!is_decoder) {
        if (req_workers <= 1u && p.L_slots <= 1u && std_bytes >= 128u) {
            // 1T R1-Flat: 256B 4-ZMM super-strips for K<=16K (<=4.46MB < L2 DTLB), 128B 2-ZMM for 60K (8.16MB < 12MB L2 DTLB!)
            out_strip_cap   = (p.K <= 16384u && std_bytes >= 256u) ? 256u : 128u;
            out_eff_workers = 1u;
            return;
        }
        out_strip_cap = 64u;
        const uint32_t tot_strips = ((std_bytes + 63u) / 64u) + ((tb > 0u) ? 1u : 0u);
        uint32_t cap_w = (req_workers > 1u) ? ((tot_strips < req_workers) ? tot_strips : req_workers) : 1u;
        out_eff_workers = (cap_w > 0u) ? cap_w : 1u;
    } else {
        if (req_workers <= 1u && p.L_slots <= 1u && std_bytes >= 128u && p.K >= 2048u && p.K <= 4096u) {
            out_strip_cap   = 256u;
            out_eff_workers = 1u;
            return;
        }
        out_strip_cap   = 64u;
        out_eff_workers = (req_workers > 1u) ? ((req_workers < 64u) ? req_workers : 64u) : 1u;
    }
}

// Compute exact Stage 1.0 / 1.1 / 1.2 / 2 transient work_slab requirement
template <typename ColIdx>
inline bool wh3_compute_work_slab_bytes(
    const Wh3SparseParams& p,
    bool is_ring,
    bool is_decoder,
    uint32_t S,
    uint32_t q_cap,
    uint32_t max_workers,
    uint32_t strip_cap,
    bool has_tail,
    size_t& out_work_slab_bytes,
    size_t& out_worker_slice_bytes) noexcept
{
    uint32_t max_pw = 0u, max_pt = 0u;
    wh3_wave_caps_for_k(p.K, is_ring, max_pw, max_pt);
    const size_t max_gph = static_cast<size_t>(24u) * (3u * static_cast<size_t>(max_pw) + 12u);

    // Stage 1.0: precode pair dedup hash table + rem_deg + chk_cnt + chk_par + slot_pools + col_c1 + col_c2 + slot offsets
    size_t s10 = 0u;
    const uint32_t h_pair = wh3_bit_ceil32(2u * p.K + 64u);
    if (!Wh3Arena::add_bytes_checked(s10, h_pair, sizeof(uint64_t))) return false;
    if (!Wh3Arena::add_bytes_checked(s10, p.n_b + p.b_dummy + 16u, sizeof(uint32_t))) return false;
    if (!Wh3Arena::add_bytes_checked(s10, 3u * static_cast<size_t>(p.s_checks), sizeof(uint32_t))) return false;
    if (!Wh3Arena::add_bytes_checked(s10, 2u * static_cast<size_t>(p.n_b) + static_cast<size_t>(p.L_slots) * (2u * p.b_ceil + 64u), sizeof(uint32_t))) return false;
    if (!Wh3Arena::add_bytes_checked(s10, 2u * static_cast<size_t>(p.K), sizeof(uint32_t))) return false;
    if (!Wh3Arena::add_bytes_checked(s10, 3u * static_cast<size_t>(p.L_slots + 8u), sizeof(uint32_t))) return false;

    // Stage 1.1: Zero-rescan exact-degree reverse CSR (fused uint64_t row_state, 0 row_pivoted, 0 prio_order!)
    size_t s11 = 0u;
    if (!Wh3Arena::add_bytes_checked(s11, p.n_b + 1u, sizeof(uint32_t))) return false; // col_start
    if (!Wh3Arena::add_bytes_checked(s11, p.n_b, sizeof(uint32_t))) return false;      // col_deg
    if (!Wh3Arena::add_bytes_checked(s11, static_cast<size_t>(p.max_edges) + static_cast<size_t>(p.n_b) + 8u, sizeof(uint32_t))) return false; // col_edges
    if (!Wh3Arena::add_bytes_checked(s11, p.max_rows, sizeof(uint64_t))) return false; // row_state
    if (!Wh3Arena::add_bytes_checked(s11, p.n_b, sizeof(uint8_t))) return false;       // col_state
    if (!Wh3Arena::add_bytes_checked(s11, 2u * static_cast<size_t>(p.max_rows) + 8u * static_cast<size_t>(p.L_slots) + 128u, sizeof(uint32_t))) return false; // fifo + deg2_q + bkt_off + q_head/d2_head/sl_cur

    // Stage 1.1b: transient peel_edges + res_edges packing buffer
    size_t s_pack = 0u;
    if (!Wh3Arena::add_bytes_checked(s_pack, p.max_edges, sizeof(ColIdx))) return false;

    // Stage 1.2a: transient rectangular work_bres[q_cap * bwords_max] + 64B slab_buf + lock-free wave phase words
    const uint32_t bwords_max = (p.u_cap + 63u) / 64u;
    size_t s12_base = 0u;
    if (!Wh3Arena::add_bytes_checked(s12_base, static_cast<size_t>(q_cap) * bwords_max + 8u, sizeof(uint64_t))) return false;
    size_t s12 = s12_base;
    if (!Wh3Arena::add_bytes_checked(s12, p.n_b, 64u)) return false;
    if (!Wh3Arena::add_bytes_checked(s12, max_gph, sizeof(uint64_t))) return false;

    const size_t max_c_rows = WH3_CLOSURE_B0 + static_cast<size_t>(p.max_left_rows) + WH3_CLOSURE_H + 8u;
    size_t s12b = s12_base;
    if (!Wh3Arena::add_bytes_checked(s12b, q_cap + 16u, sizeof(uint64_t))) return false; // r_tag
    if (!Wh3Arena::add_bytes_checked(s12b, 4u * (static_cast<size_t>(q_cap) + 16u), sizeof(uint32_t))) return false; // first_word + last_word + row_perm + m4ri_ops
    if (!Wh3Arena::add_bytes_checked(s12b, 64u * static_cast<size_t>(bwords_max + 2u), sizeof(uint64_t))) return false; // M4RI T_bres + T_tag + T_lw
    if (!Wh3Arena::add_bytes_checked(s12b, 2u * static_cast<size_t>(p.u_cap) + 16u, sizeof(uint64_t))) return false; // inact_tag + inact_free
    if (!Wh3Arena::add_bytes_checked(s12b, 34u * WH3_SKETCH_BKTS + 16u, sizeof(uint64_t))) return false; // bkt_tag + bkt_free (+ 16-way MT slices!)
    if (!Wh3Arena::add_bytes_checked(s12b, p.n_b + 8u, sizeof(uint64_t))) return false; // delta_tag
    if (!Wh3Arena::add_bytes_checked(s12b, 3u * max_c_rows + 16u, sizeof(uint64_t))) return false; // tmp C0_lo/C0_hi/C1_lo

    // Stage 1.3: Closure Gauss-Jordan augmented matrix (n_rows <= 64 + p.max_left_rows <= 320, n_var <= 116)
    const size_t max_c_stride = WH3_MAX_CLOSE_VAR + max_c_rows + 8u;
    const size_t elem_sz      = has_tail ? sizeof(Wh3U128) : sizeof(uint64_t);
    const size_t s13          = max_c_rows * max_c_stride * elem_sz +
                                max_c_rows * max_c_stride * sizeof(uint64_t) +
                                8u * max_c_rows * sizeof(uint64_t) + 4096u;

    // Stage 2:
    //   - Encoder: in-place inside prepared_Y (0B strip_X per worker! 16x16 Nibble TagTable = 256*sc!)
    //              (+ optional 1T L3-staged 64B strip_X when prepared_Y > 26 MiB)
    //   - Decoder: worker-count-independent single shared 64B strip_X + <=16 L1D sketch banks (1T == 63T RAM!)
    const size_t close_rhs_rows = WH3_CLOSURE_B0 + static_cast<size_t>(p.max_left_rows) + WH3_CLOSURE_H + 8u;
    size_t s2 = 0u;
    if (!is_decoder) {
        size_t w_no_x = 0u;
        if (!Wh3Arena::add_bytes_checked(w_no_x, q_cap, strip_cap)) return false;
        if (!Wh3Arena::add_bytes_checked(w_no_x, WH3_SKETCH_BKTS, strip_cap)) return false;
        if (!Wh3Arena::add_bytes_checked(w_no_x, 16u * 16u, strip_cap)) return false;
        if (!Wh3Arena::add_bytes_checked(w_no_x, close_rhs_rows + 256u + 64u, strip_cap)) return false;
        w_no_x = Wh3Arena::align_up(w_no_x, 64u);
        out_worker_slice_bytes = w_no_x;

        if (max_workers > (~size_t(0)) / w_no_x) return false;
        s2 = static_cast<size_t>(max_workers) * w_no_x;

        const size_t prep_bytes = static_cast<size_t>(p.n_b + p.b_dummy) * S;
        if (p.L_slots <= 1u) {
            if (max_workers <= 1u) {
                // 1T R1-Flat (K <= 60,000): 1 * n_b * strip_cap (<= 8.16 MiB < 12 MiB L2 DTLB & 32 MiB L3!)
                size_t s2_r1 = 0u;
                if (!Wh3Arena::add_bytes_checked(s2_r1, p.n_b, strip_cap)) return false;
                if (!Wh3Arena::add_bytes_checked(s2_r1, 1u, w_no_x)) return false;
                if (s2_r1 > s2) s2 = s2_r1;
            } else if (prep_bytes > (8u << 20)) {
                // 63T R1-Flat (K = 16K..60K): 22 strip workers each with private L3-resident 64B strip_X!
                size_t w_with_x = w_no_x;
                if (!Wh3Arena::add_bytes_checked(w_with_x, p.n_b, strip_cap)) return false;
                w_with_x = Wh3Arena::align_up(w_with_x, 64u);
                out_worker_slice_bytes = w_with_x;
                if (max_workers > (~size_t(0)) / w_with_x) return false;
                const size_t s2_mt = static_cast<size_t>(max_workers) * w_with_x;
                if (s2_mt > s2) s2 = s2_mt;
            }
        } else if (max_workers <= 1u && prep_bytes > (8u << 20)) {
            size_t s2_staged = 0u;
            if (!Wh3Arena::add_bytes_checked(s2_staged, p.n_b, strip_cap)) return false;
            if (!Wh3Arena::add_bytes_checked(s2_staged, 1u, w_no_x)) return false;
            if (s2_staged > s2) s2 = s2_staged;
        }
    } else {
        const uint32_t n_sk = (p.K >= 4096u) ? 16u : 1u;
        if (!Wh3Arena::add_bytes_checked(s2, p.n_b, strip_cap)) return false;
        if (!Wh3Arena::add_bytes_checked(s2, q_cap, strip_cap)) return false;
        if (!Wh3Arena::add_bytes_checked(s2, static_cast<size_t>(n_sk) * WH3_SKETCH_BKTS, strip_cap)) return false;
        if (!Wh3Arena::add_bytes_checked(s2, 16u * 16u, strip_cap)) return false;
        if (!Wh3Arena::add_bytes_checked(s2, close_rhs_rows + 256u + 64u, strip_cap)) return false;
        if (!Wh3Arena::add_bytes_checked(s2, max_gph, sizeof(uint64_t))) return false;
        s2 = Wh3Arena::align_up(s2, 64u);
        out_worker_slice_bytes = s2;
    }

    size_t mx = s10;
    if (s11    > mx) mx = s11;
    if (s_pack > mx) mx = s_pack;
    if (s12    > mx) mx = s12;
    if (s12b   > mx) mx = s12b;
    if (s13    > mx) mx = s13;
    if (s2     > mx) mx = s2;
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
    size_t& total_bytes,
    uint32_t S = 64u) noexcept
{
    const uint32_t chk_edge_cap   = 2u * p.n_b;
    const uint32_t q_cap          = p.u_cap + (p.max_rx - p.K) + 16u;
    const uint32_t bres_words     = (p.u_cap + 63u) / 64u;
    const uint32_t bres_cap_words = 32u * bres_words * (bres_words + 1u);
    uint32_t max_pw = 0u, max_pt = 0u;
    wh3_wave_caps_for_k(p.K, IsRing, max_pw, max_pt);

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
    uint16_t* dummy_u16 = nullptr;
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

    if (!take(ws ? &ws->row_edge_off : &dummy_u32, p.max_rx + 1u)) return false;
    if (!take(ws ? &ws->edge_list_col : &dummy_c, p.max_edges)) return false;
    if (!take(ws ? &ws->row_init_tag : &dummy_u64, p.max_rx)) return false;

    if (!take(ws ? &ws->piv_row : &dummy_u32, p.n_b)) return false;
    if (!take(ws ? &ws->piv_col : &dummy_c, p.n_b)) return false;
    if (!take(ws ? &ws->inact_cols : &dummy_c, p.u_cap)) return false;
    if (!take(ws ? &ws->res_rows : &dummy_u32, q_cap)) return false;
    if (!take(ws ? &ws->peel_deg : &dummy_u16, p.n_b)) return false;
    if (!take(ws ? &ws->res_deg : &dummy_u16, q_cap)) return false;
    if (!take(ws ? &ws->wave_task_base : &dummy_u16, max_pw + 1u)) return false;
    if (!take(ws ? &ws->task_t_beg : &dummy_u32, max_pt + 1u)) return false;
    if (!take(ws ? &ws->task_pe_off : &dummy_u32, max_pt + 1u)) return false;
    if (!take(ws ? &ws->task_ccd : &dummy_u8, max_pt)) return false;
    if (!take(ws ? &ws->has_dep_bits : &dummy_u64, (p.n_b + 63u) / 64u)) return false;

    if (!take(ws ? &ws->lu_tape : &dummy_u32, p.max_lu_ops)) return false;
    if (!take(ws ? &ws->bres_echelon : &dummy_u64, bres_cap_words)) return false;
    if (!take(ws ? &ws->bres_row_off : &dummy_u32, p.u_cap)) return false;
    if (!take(ws ? &ws->bres_row_w0 : &dummy_u16, p.u_cap)) return false;
    if (!take(ws ? &ws->bres_row_wlen : &dummy_u16, p.u_cap)) return false;
    if (!take(ws ? &ws->echelon_phys_row : &dummy_u32, p.u_cap)) return false;
    if (!take(ws ? &ws->echelon_piv_col : &dummy_u32, p.u_cap)) return false;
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
    if (!wh3_compute_work_slab_bytes<ColIdx>(p, IsRing, is_decoder, S, q_cap, max_workers, strip_cap, has_tail, slab_bytes, w_slice)) return false;
    if (!take(ws ? &ws->work_slab : &dummy_u8, slab_bytes)) return false;

    if (ws != nullptr) {
        ws->max_workers        = max_workers;
        ws->strip_cap          = strip_cap;
        ws->q_cap              = q_cap;
        ws->max_peel_waves     = max_pw;
        ws->max_peel_tasks     = max_pt;
        ws->num_peel_waves     = 0u;
        ws->num_peel_tasks     = 0u;
        ws->bres_words         = bres_words;
        ws->bres_cap_words     = bres_cap_words;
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
    uint32_t* pool_off    = tmp.alloc_array<uint32_t>(p.L_slots + 2u);
    uint32_t* fill_ptr    = tmp.alloc_array<uint32_t>(p.L_slots + 2u);
    if (!pair_ht || !rem_deg || !chk_cnt || !pool_off || !fill_ptr) return false;
    std::memset(pair_ht, 0xFF, static_cast<size_t>(h_pair) * sizeof(uint64_t));
    std::memset(chk_cnt, 0, static_cast<size_t>(p.s_checks) * sizeof(uint32_t));

    Wh3SplitMix64 crng(code.chk_seed);
    uint64_t raw_sum = 0ULL;
    for (uint32_t r = 0; r < p.s_checks; ++r) {
        const double u = static_cast<double>(crng.next() >> 11) * (1.0 / 9007199254740992.0);
        uint32_t lo = 2u, hi = 1024u;
        while (lo < hi) {
            const uint32_t mid = (lo + hi) >> 1;
            if (u <= WH3_HCDF.val[mid]) hi = mid; else lo = mid + 1u;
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
    if (code.chk_row_off[p.s_checks] > 2u * p.n_b) return false;
    // Loop 1 inserts primary columns 0..K-1 in strictly ascending order (`col_c1 != col_c2`);
    // Loop 2 appends K+r in strictly ascending order (`chk_par[r] < r`) => every check row is ALREADY strictly sorted!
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
    return true;
}

// Exact O(1) sparse non-dummy column count (`col < n_b`) for `packet_id` without generating taps!
template <typename ColIdx, bool IsRing>
inline uint32_t wh3_packet_row_sparse_deg(
    const Wh3CodeStatic<ColIdx, IsRing>& code,
    uint32_t packet_id) noexcept
{
    const Wh3SparseParams& p = code.p;
    Wh3SplitMix64 prng(code.rotor_key ^
                       (static_cast<uint64_t>(packet_id) * 0x9E3779B97F4A7C15ULL + 0xD1B54A32D192ED03ULL));
    const uint32_t d_act = code.dtbl.sample_deg(prng);
    if (d_act <= 4u) {
        const uint32_t e_perm = (p.p_pool > 0u)
            ? (((5u - d_act) < p.p_pool) ? (5u - d_act) : p.p_pool)
            : 0u;
        return d_act + e_perm;
    }
    if constexpr (!IsRing) {
        const uint32_t max_act = (code.flat_pool_len < 1536u) ? code.flat_pool_len : 1536u;
        return (d_act < max_act) ? d_act : max_act;
    } else {
        if (d_act <= 1536u && p.V_per_slot >= 512u) return d_act;
        const uint32_t sl = wh3_keyed_latin_rotor(packet_id, p.L_slots, code.rotor_key);
        uint32_t win_tot = 0u;
        if (sl + p.w_slots <= p.L_slots) {
            win_tot = code.slot_act_off[sl + p.w_slots] - code.slot_act_off[sl];
        } else {
            for (uint32_t w = 0; w < p.w_slots; ++w) {
                const uint32_t sw = (sl + w) & (p.L_slots - 1u);
                win_tot += code.slot_act_off[sw + 1u] - code.slot_act_off[sw];
            }
        }
        const uint32_t max_act = (win_tot < 1536u) ? win_tot : 1536u;
        return (d_act < max_act) ? d_act : max_act;
    }
}

// Certified WH3-Merged-Bijection sparse packet row generator across packet_id in [0, 2^32):
//   - Unclipped 1536 active ceiling (`raw_taps[1600]`, 0 clipped Matched-Fold tails across K in [288, 4,194,304])
//   - Exact active non-permanent count == target_act (0 dummy contamination inside flat_act_cols)
//   - Keyed 38-bit Feistel + colexicographic combinatorial unranking for `d_act <= 4` (provably 1-to-1 over 2^32!)
//   - Cycle-walked balanced Feistel bijection for `d_act >= 5` (0 O(d^2) has_dup scan, 0 seen_stamp!)
template <typename ColIdx, bool IsRing, bool SortTaps = true, bool NeedTag = true>
uint32_t wh3_generate_packet_row(
    const Wh3CodeStatic<ColIdx, IsRing>& code,
    const Wh3KernelTable* ker,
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
    raw_taps[0] = 0u;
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
                const bool contig = (sl + p.w_slots <= p.L_slots);
                uint32_t win_len[4];
                uint32_t win_beg[4];
                uint32_t win_tot = 0u;
                if (contig) {
                    win_beg[0] = code.slot_act_off[sl];
                    win_tot    = code.slot_act_off[sl + p.w_slots] - win_beg[0];
                } else {
                    for (uint32_t w = 0; w < p.w_slots; ++w) {
                        const uint32_t sw = (sl + w) & (p.L_slots - 1u);
                        win_beg[w] = code.slot_act_off[sw];
                        win_len[w] = code.slot_act_off[sw + 1u] - win_beg[w];
                        win_tot += win_len[w];
                    }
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
                if (contig) {
                    const ColIdx* base_cols = code.slot_act_cols + win_beg[0];
                    for (uint32_t i = 0; i < d_act; ++i) {
                        raw_taps[cnt++] = base_cols[widx[i]];
                    }
                } else {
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
        }
    } else {
        // Cycle-walked balanced Feistel bijection for `d_act >= 5` (unclipped up to 1536, 0 duplicates!)
        const uint64_t fkey = prng.next();
        if constexpr (IsRing) {
            const uint32_t sl     = wh3_keyed_latin_rotor(packet_id, p.L_slots, code.rotor_key);
            const bool     contig = (sl + p.w_slots <= p.L_slots);
            uint32_t win_len[4];
            uint32_t win_beg[4];
            uint32_t win_tot = 0u;
            if (contig) {
                win_beg[0] = code.slot_act_off[sl];
                win_tot    = code.slot_act_off[sl + p.w_slots] - win_beg[0];
            } else {
                for (uint32_t w = 0; w < p.w_slots; ++w) {
                    const uint32_t sw = (sl + w) & (p.L_slots - 1u);
                    win_beg[w] = code.slot_act_off[sw];
                    win_len[w] = code.slot_act_off[sw + 1u] - win_beg[w];
                    win_tot += win_len[w];
                }
            }
            const uint32_t max_act    = (win_tot < 1536u) ? win_tot : 1536u;
            const uint32_t target_act = (d_act < max_act) ? d_act : max_act;
            const uint32_t bits       = (win_tot <= 4u) ? 2u : wh3_ceil_log2_u32(win_tot);
            const uint32_t cur        = prng.bound(1u << bits);
            uint32_t cand_buf[1536u + 16u];
            if (ker != nullptr) {
                ker->sample_feistel_cands(cand_buf, target_act, cur, bits, win_tot, fkey);
            } else {
                const uint32_t dom_mask = (1u << bits) - 1u;
                uint32_t ccur = cur, ccnt = 0u;
                while (ccnt < target_act) {
                    const uint32_t cand = wh3_feistel_bits(ccur, bits, fkey);
                    ccur = (ccur + 1u) & dom_mask;
                    if (cand < win_tot) cand_buf[ccnt++] = cand;
                }
            }
            if (contig) {
                const ColIdx* base_cols = code.slot_act_cols + win_beg[0];
                for (uint32_t k = 0u; k < target_act; ++k) {
                    raw_taps[cnt++] = base_cols[cand_buf[k]];
                }
            } else {
                for (uint32_t k = 0u; k < target_act; ++k) {
                    uint32_t off = cand_buf[k];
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
            const uint32_t cur        = prng.bound(1u << bits);
            uint32_t cand_buf[1536u + 16u];
            if (ker != nullptr) {
                ker->sample_feistel_cands(cand_buf, target_act, cur, bits, act_sz, fkey);
            } else {
                const uint32_t dom_mask = (1u << bits) - 1u;
                uint32_t ccur = cur, ccnt = 0u;
                while (ccnt < target_act) {
                    const uint32_t cand = wh3_feistel_bits(ccur, bits, fkey);
                    ccur = (ccur + 1u) & dom_mask;
                    if (cand < act_sz) cand_buf[ccnt++] = cand;
                }
            }
            for (uint32_t k = 0u; k < target_act; ++k) {
                raw_taps[cnt++] = code.flat_act_cols[cand_buf[k]];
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

    if constexpr (SortTaps) {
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
    }

    if constexpr (NeedTag) {
        if (cnt == 0u) {
            out_tag64 = 0ULL;
        } else if (ker != nullptr) {
            out_tag64 = ker->xor_aux_masks_u32(raw_taps, cnt, code.mask_key);
        } else {
            uint64_t t0 = 0ULL;
            for (uint32_t i = 0u; i < cnt; ++i) t0 ^= wh3_col_aux_mask64(code.mask_key, raw_taps[i]);
            out_tag64 = t0;
        }
    } else {
        out_tag64 = 0ULL;
    }
    if (p.b_dummy == 0u && out_all_taps == nullptr && out_sparse_cols != nullptr) {
        if constexpr (sizeof(ColIdx) == sizeof(uint32_t)) {
            std::memcpy(out_sparse_cols, raw_taps, static_cast<size_t>(cnt) * sizeof(uint32_t));
        } else {
            for (uint32_t i = 0u; i < cnt; ++i) out_sparse_cols[i] = static_cast<ColIdx>(raw_taps[i]);
        }
        if (out_all_cnt != nullptr) *out_all_cnt = cnt;
        return cnt;
    }

    uint32_t sp_cnt = 0u;
    uint32_t all_cnt = 0u;
    for (uint32_t i = 0u; i < cnt; ++i) {
        const uint32_t col = raw_taps[i];
        if (out_all_taps != nullptr) out_all_taps[all_cnt++] = col;
        if (col < p.n_b && out_sparse_cols != nullptr) {
            out_sparse_cols[sp_cnt++] = static_cast<ColIdx>(col);
        }
    }
    if (out_all_cnt != nullptr) *out_all_cnt = all_cnt;
    return sp_cnt;
}

template <typename ColIdx, bool IsRing>
inline uint32_t wh3_generate_packet_row(
    const Wh3CodeStatic<ColIdx, IsRing>& code,
    uint32_t packet_id,
    ColIdx* out_sparse_cols,
    uint32_t* out_all_taps,
    uint32_t* out_all_cnt,
    uint64_t& out_tag64) noexcept
{
    return wh3_generate_packet_row<ColIdx, IsRing, true, true>(
        code, nullptr, packet_id,
        out_sparse_cols, out_all_taps, out_all_cnt, out_tag64);
}

// Batched 0-sort, 0-IDIV, SIMD-vectorized Stage-1.0 packet CSR builder (`[r_beg, r_end)`):
template <typename ColIdx, bool IsRing>
#if defined(__GNUC__) || defined(__clang__)
__attribute__((noinline))
#endif
bool wh3_generate_packet_rows_csr(
    const Wh3CodeStatic<ColIdx, IsRing>& code,
    const Wh3KernelTable& ker,
    const uint32_t* rx_ids,
    uint32_t r_beg,
    uint32_t r_end,
    uint32_t start_cur,
    Wh3SolveWorkspace<ColIdx, IsRing>& ws) noexcept
{
    const Wh3SparseParams& p = code.p;
    uint32_t cur = start_cur;

    if constexpr (!IsRing) {
        ColIdx tail_buf[1600];
        for (uint32_t r = r_beg; r < r_end; ++r) {
            ws.row_edge_off[r] = cur;
            const uint32_t pid = (rx_ids != nullptr) ? rx_ids[r] : r;
            uint64_t tag = 0ULL;
            if (cur + 1600u <= p.max_edges) {
                const uint32_t sp_cnt = wh3_generate_packet_row<ColIdx, false, false>(
                    code, &ker, pid, ws.edge_list_col + cur, nullptr, nullptr, tag);
                cur += sp_cnt;
            } else {
                const uint32_t sp_cnt = wh3_generate_packet_row<ColIdx, false, false>(
                    code, &ker, pid, tail_buf, nullptr, nullptr, tag);
                if (cur + sp_cnt > p.max_edges) return false;
                std::memcpy(ws.edge_list_col + cur, tail_buf, static_cast<size_t>(sp_cnt) * sizeof(ColIdx));
                cur += sp_cnt;
            }
            ws.row_init_tag[r] = tag;
        }
        return true;
    } else {
        constexpr uint64_t kMaxFpeDom = (1ULL << 62);
        uint32_t cand_buf[1536u + 16u];
        uint64_t fpe_x[16], fpe_y[16], fpe_dom[16], fpe_key[16], ld_rperm_pre[16], ld_nperm[16];
        uint32_t fpe_bits[16], ld_r[16], ld_off[16], ld_sl[16];
        uint8_t  ld_dact[16], ld_eperm[16], ld_comb[16];
        uint32_t n_ld = 0u;

        auto flush_ld = [&]() noexcept {
            if (n_ld == 0u) return;
            ker.fpe_bijection_batch(fpe_y, fpe_x, fpe_dom, fpe_bits, fpe_key, n_ld);
            for (uint32_t k = 0u; k < n_ld; ++k) {
                const uint32_t r      = ld_r[k];
                const uint32_t sl     = ld_sl[k];
                const uint32_t d_act  = ld_dact[k];
                const uint32_t e_perm = ld_eperm[k];
                const uint64_t n_perm = ld_nperm[k];
                ColIdx* out_c         = ws.edge_list_col + ld_off[k];
                uint32_t cnt          = 0u;
                uint64_t q            = fpe_y[k];

                if (d_act == 2u) {
                    const uint32_t b1    = code.slot_act_off[sl], len1 = code.slot_act_off[sl + 1u] - b1;
                    const uint32_t sl_h1 = (sl + 1u) & (p.L_slots - 1u);
                    const uint32_t sl_h3 = (sl + 3u) & (p.L_slots - 1u);
                    const uint32_t b2_1  = code.slot_act_off[sl_h1], len2_1 = code.slot_act_off[sl_h1 + 1u] - b2_1;
                    const uint32_t b2_3  = code.slot_act_off[sl_h3];
                    const uint64_t n_pair1 = static_cast<uint64_t>(len1) * len2_1;
                    const uint64_t r_perm  = (n_perm > 1ULL) ? (q % n_perm) : 0ULL;
                    if (n_perm > 1ULL) q /= n_perm;
                    if (e_perm > 0u) {
                        uint32_t pidx[4];
                        wh3_unrank_small(r_perm, p.p_pool, e_perm, pidx);
                        for (uint32_t i = 0u; i < e_perm; ++i) out_c[cnt++] = code.perm_cols[pidx[i]];
                    }
                    if (q < n_pair1) {
                        out_c[cnt++] = code.slot_act_cols[b1   + static_cast<uint32_t>(q % len1)];
                        out_c[cnt++] = code.slot_act_cols[b2_1 + static_cast<uint32_t>(q / len1)];
                    } else {
                        const uint64_t q3 = q - n_pair1;
                        out_c[cnt++] = code.slot_act_cols[b1   + static_cast<uint32_t>(q3 % len1)];
                        out_c[cnt++] = code.slot_act_cols[b2_3 + static_cast<uint32_t>(q3 / len1)];
                    }
                } else {
                    const bool contig = (sl + p.w_slots <= p.L_slots);
                    uint32_t win_len[4], win_beg[4], win_tot = 0u;
                    if (contig) {
                        win_beg[0] = code.slot_act_off[sl];
                        win_tot    = code.slot_act_off[sl + p.w_slots] - win_beg[0];
                    } else {
                        for (uint32_t w = 0u; w < p.w_slots; ++w) {
                            const uint32_t sw = (sl + w) & (p.L_slots - 1u);
                            win_beg[w] = code.slot_act_off[sw];
                            win_len[w] = code.slot_act_off[sw + 1u] - win_beg[w];
                            win_tot += win_len[w];
                        }
                    }
                    uint64_t r_act = 0ULL, r_perm = 0ULL;
                    if (ld_comb[k]) {
                        if (n_perm > 1ULL) { r_perm = q % n_perm; q /= n_perm; }
                        r_act = q;
                    } else {
                        r_act  = q;
                        r_perm = ld_rperm_pre[k];
                    }
                    if (e_perm > 0u) {
                        uint32_t pidx[4];
                        wh3_unrank_small(r_perm, p.p_pool, e_perm, pidx);
                        for (uint32_t i = 0u; i < e_perm; ++i) out_c[cnt++] = code.perm_cols[pidx[i]];
                    }
                    uint32_t widx[4];
                    wh3_unrank_small(r_act, win_tot, d_act, widx);
                    if (contig) {
                        const ColIdx* base_cols = code.slot_act_cols + win_beg[0];
                        for (uint32_t i = 0u; i < d_act; ++i) out_c[cnt++] = base_cols[widx[i]];
                    } else {
                        for (uint32_t i = 0u; i < d_act; ++i) {
                            uint32_t off = widx[i];
                            for (uint32_t w = 0u; w < p.w_slots; ++w) {
                                if (off < win_len[w]) {
                                    out_c[cnt++] = code.slot_act_cols[win_beg[w] + off];
                                    break;
                                }
                                off -= win_len[w];
                            }
                        }
                    }
                }
                if constexpr (sizeof(ColIdx) == 2u) {
                    ws.row_init_tag[r] = ker.xor_aux_masks_u16(reinterpret_cast<const uint16_t*>(out_c), cnt, code.mask_key);
                } else {
                    ws.row_init_tag[r] = ker.xor_aux_masks_u32(reinterpret_cast<const uint32_t*>(out_c), cnt, code.mask_key);
                }
            }
            n_ld = 0u;
        };

        for (uint32_t r = r_beg; r < r_end; ++r) {
            ws.row_edge_off[r] = cur;
            const uint32_t pid = (rx_ids != nullptr) ? rx_ids[r] : r;
            Wh3SplitMix64 prng(code.rotor_key ^
                               (static_cast<uint64_t>(pid) * 0x9E3779B97F4A7C15ULL + 0xD1B54A32D192ED03ULL));
            const uint32_t d_act = code.dtbl.sample_deg(prng);
            const uint32_t sl    = wh3_keyed_latin_rotor(pid, p.L_slots, code.rotor_key);

            if (d_act <= 4u) {
                const uint32_t e_perm = (p.p_pool > 0u)
                    ? (((5u - d_act) < p.p_pool) ? (5u - d_act) : p.p_pool)
                    : 0u;
                const uint32_t sp_cnt = d_act + e_perm;
                if (cur + sp_cnt > p.max_edges) return false;

                const uint64_t fkey   = code.sketch_key ^ (static_cast<uint64_t>(d_act) * 0x9E3779B97F4A7C15ULL);
                const uint64_t n_perm = (e_perm > 0u) ? wh3_binom_small(p.p_pool, e_perm) : 1ULL;
                uint64_t dom = 0ULL;
                uint64_t rperm_pre = 0ULL;
                uint8_t  comb = 1u;
                if (d_act == 2u) {
                    const uint32_t len1   = code.slot_act_off[sl + 1u] - code.slot_act_off[sl];
                    const uint32_t sl_h1  = (sl + 1u) & (p.L_slots - 1u);
                    const uint32_t sl_h3  = (sl + 3u) & (p.L_slots - 1u);
                    const uint32_t len2_1 = code.slot_act_off[sl_h1 + 1u] - code.slot_act_off[sl_h1];
                    const uint32_t len2_3 = code.slot_act_off[sl_h3 + 1u] - code.slot_act_off[sl_h3];
                    dom = (static_cast<uint64_t>(len1) * len2_1 + static_cast<uint64_t>(len1) * len2_3) * n_perm;
                } else {
                    uint32_t win_tot = 0u;
                    if (sl + p.w_slots <= p.L_slots) {
                        win_tot = code.slot_act_off[sl + p.w_slots] - code.slot_act_off[sl];
                    } else {
                        for (uint32_t w = 0u; w < p.w_slots; ++w) {
                            const uint32_t sw = (sl + w) & (p.L_slots - 1u);
                            win_tot += code.slot_act_off[sw + 1u] - code.slot_act_off[sw];
                        }
                    }
                    const uint64_t n_act = wh3_binom_small(win_tot, d_act);
                    if (n_act <= kMaxFpeDom / n_perm) {
                        dom  = n_act * n_perm;
                        comb = 1u;
                    } else {
                        dom       = n_act;
                        comb      = 0u;
                        rperm_pre = (e_perm > 0u) ? prng.bound(static_cast<uint32_t>(n_perm)) : 0ULL;
                    }
                }
                fpe_x[n_ld]        = static_cast<uint64_t>(pid);
                fpe_dom[n_ld]      = dom;
                fpe_bits[n_ld]     = (dom <= 4ULL) ? 2u : wh3_ceil_log2_u64(dom);
                fpe_key[n_ld]      = fkey;
                ld_rperm_pre[n_ld] = rperm_pre;
                ld_nperm[n_ld]     = n_perm;
                ld_r[n_ld]         = r;
                ld_off[n_ld]       = cur;
                ld_sl[n_ld]        = sl;
                ld_dact[n_ld]      = static_cast<uint8_t>(d_act);
                ld_eperm[n_ld]     = static_cast<uint8_t>(e_perm);
                ld_comb[n_ld]      = comb;
                ++n_ld;
                cur += sp_cnt;
                if (n_ld == 16u) flush_ld();
            } else {
                const uint64_t fkey   = prng.next();
                const bool     contig = (sl + p.w_slots <= p.L_slots);
                uint32_t win_len[4], win_beg[4], win_tot = 0u;
                if (contig) {
                    win_beg[0] = code.slot_act_off[sl];
                    win_tot    = code.slot_act_off[sl + p.w_slots] - win_beg[0];
                } else {
                    for (uint32_t w = 0u; w < p.w_slots; ++w) {
                        const uint32_t sw = (sl + w) & (p.L_slots - 1u);
                        win_beg[w] = code.slot_act_off[sw];
                        win_len[w] = code.slot_act_off[sw + 1u] - win_beg[w];
                        win_tot += win_len[w];
                    }
                }
                const uint32_t max_act    = (win_tot < 1536u) ? win_tot : 1536u;
                const uint32_t target_act = (d_act < max_act) ? d_act : max_act;
                if (cur + target_act > p.max_edges) return false;
                const uint32_t bits   = (win_tot <= 4u) ? 2u : wh3_ceil_log2_u32(win_tot);
                const uint32_t st_cur = prng.bound(1u << bits);
                ker.sample_feistel_cands(cand_buf, target_act, st_cur, bits, win_tot, fkey);
                ColIdx* out_c = ws.edge_list_col + cur;
                if (contig) {
                    const ColIdx* base_cols = code.slot_act_cols + win_beg[0];
                    for (uint32_t k = 0u; k < target_act; ++k) out_c[k] = base_cols[cand_buf[k]];
                } else {
                    for (uint32_t k = 0u; k < target_act; ++k) {
                        uint32_t off = cand_buf[k];
                        for (uint32_t w = 0u; w < p.w_slots; ++w) {
                            if (off < win_len[w]) {
                                out_c[k] = code.slot_act_cols[win_beg[w] + off];
                                break;
                            }
                            off -= win_len[w];
                        }
                    }
                }
                if constexpr (sizeof(ColIdx) == 2u) {
                    ws.row_init_tag[r] = ker.xor_aux_masks_u16(reinterpret_cast<const uint16_t*>(out_c), target_act, code.mask_key);
                } else {
                    ws.row_init_tag[r] = ker.xor_aux_masks_u32(reinterpret_cast<const uint32_t*>(out_c), target_act, code.mask_key);
                }
                cur += target_act;
            }
        }
        flush_ld();
        return true;
    }
}

// ============================================================================
// Stage 1: Symbolic Compiler (Parallel S1.0 + Zero-Rescan S1.1 + Wave-Parallel S1.2a + k=6 M4RI LU + Closure)
// ============================================================================

template <typename ColIdx, bool IsRing>
inline void wh3_get_row_edges(
    const Wh3CodeStatic<ColIdx, IsRing>& code,
    const Wh3SolveWorkspace<ColIdx, IsRing>& ws,
    uint32_t n_rx,
    uint32_t r,
    const ColIdx*& out_beg,
    const ColIdx*& out_end) noexcept
{
    if (r < n_rx) {
        out_beg = ws.edge_list_col + ws.row_edge_off[r];
        out_end = ws.edge_list_col + ws.row_edge_off[r + 1u];
    } else {
        const uint32_t cr = r - n_rx;
        out_beg = code.chk_edges + code.chk_row_off[cr];
        out_end = code.chk_edges + code.chk_row_off[cr + 1u];
    }
}

template <typename ColIdx, bool IsRing>
struct Wh3S10ParCtx {
    const Wh3CodeStatic<ColIdx, IsRing>* code;
    const Wh3KernelTable*                ker;
    Wh3SolveWorkspace<ColIdx, IsRing>*   ws;
    const uint32_t*                      rx_ids;
    uint32_t                             n_rx;
    uint32_t                             n_workers;
    uint32_t*                            chunk_offs;
};

template <typename ColIdx, bool IsRing>
void wh3_s10_count_worker(void* vctx, uint32_t wid) noexcept {
    auto* c = static_cast<Wh3S10ParCtx<ColIdx, IsRing>*>(vctx);
    const uint32_t r_beg = static_cast<uint32_t>((static_cast<uint64_t>(wid) * c->n_rx) / c->n_workers);
    const uint32_t r_end = static_cast<uint32_t>((static_cast<uint64_t>(wid + 1u) * c->n_rx) / c->n_workers);
    uint32_t sum = 0u;
    for (uint32_t r = r_beg; r < r_end; ++r) {
        const uint32_t pid = (c->rx_ids != nullptr) ? c->rx_ids[r] : r;
        const uint32_t deg = wh3_packet_row_sparse_deg<ColIdx, IsRing>(*c->code, pid);
        c->ws->row_edge_off[r] = deg;
        sum += deg;
    }
    c->chunk_offs[wid] = sum;
}

template <typename ColIdx, bool IsRing>
void wh3_s10_gen_worker(void* vctx, uint32_t wid) noexcept {
    auto* c = static_cast<Wh3S10ParCtx<ColIdx, IsRing>*>(vctx);
    const uint32_t r_beg = static_cast<uint32_t>((static_cast<uint64_t>(wid) * c->n_rx) / c->n_workers);
    const uint32_t r_end = static_cast<uint32_t>((static_cast<uint64_t>(wid + 1u) * c->n_rx) / c->n_workers);
    wh3_generate_packet_rows_csr<ColIdx, IsRing>(
        *c->code, *c->ker, c->rx_ids, r_beg, r_end, c->chunk_offs[wid], *c->ws);
}

template <typename ColIdx, bool IsRing>
struct Wh3S11ParCtx {
    const Wh3CodeStatic<ColIdx, IsRing>*     code;
    const Wh3SolveWorkspace<ColIdx, IsRing>* ws;
    uint32_t                                 n_rx;
    uint32_t                                 M_rows;
    uint32_t                                 n_workers;
    uint32_t*                                col_start;
    uint32_t*                                col_edges;
    uint64_t*                                row_state;
};

template <typename ColIdx, bool IsRing>
void wh3_s11_hist_worker(void* vctx, uint32_t wid) noexcept {
    auto* c = static_cast<Wh3S11ParCtx<ColIdx, IsRing>*>(vctx);
    const uint8_t* is_perm = c->code->is_perm;
    const uint32_t r_beg = static_cast<uint32_t>((static_cast<uint64_t>(wid) * c->M_rows) / c->n_workers);
    const uint32_t r_end = static_cast<uint32_t>((static_cast<uint64_t>(wid + 1u) * c->M_rows) / c->n_workers);
    for (uint32_t r = r_beg; r < r_end; ++r) {
        const ColIdx *eb = nullptr, *ee = nullptr;
        wh3_get_row_edges(*c->code, *c->ws, c->n_rx, r, eb, ee);
        uint32_t x32 = 0u, d_np = 0u;
        for (const ColIdx* ep = eb; ep != ee; ++ep) {
            const uint32_t col = *ep;
            if (is_perm[col]) continue;
            __atomic_fetch_add(c->col_start + col, 1u, __ATOMIC_RELAXED);
            x32 ^= col;
            ++d_np;
        }
        c->row_state[r] = (static_cast<uint64_t>(x32) << 16) | static_cast<uint64_t>(d_np);
    }
}

template <typename ColIdx, bool IsRing>
void wh3_s11_scatter_worker(void* vctx, uint32_t wid) noexcept {
    auto* c = static_cast<Wh3S11ParCtx<ColIdx, IsRing>*>(vctx);
    const uint8_t* is_perm = c->code->is_perm;
    const uint32_t r_beg = static_cast<uint32_t>((static_cast<uint64_t>(wid) * c->M_rows) / c->n_workers);
    const uint32_t r_end = static_cast<uint32_t>((static_cast<uint64_t>(wid + 1u) * c->M_rows) / c->n_workers);
    for (uint32_t r = r_beg; r < r_end; ++r) {
        const ColIdx *eb = nullptr, *ee = nullptr;
        wh3_get_row_edges(*c->code, *c->ws, c->n_rx, r, eb, ee);
        for (const ColIdx* ep = eb; ep != ee; ++ep) {
            const uint32_t col = *ep;
            if (is_perm[col]) continue;
            const uint32_t pos = __atomic_fetch_sub(c->col_start + col, 1u, __ATOMIC_RELAXED) - 1u;
            c->col_edges[pos] = r;
        }
    }
}

template <typename ColIdx, bool IsRing>
struct Wh3PackParCtx {
    const Wh3CodeStatic<ColIdx, IsRing>* code;
    Wh3SolveWorkspace<ColIdx, IsRing>*   ws;
    uint32_t                             n_rx;
    uint32_t                             n_workers;
    uint32_t*                            chunk_offs;
    ColIdx*                              tmp_packed;
};

template <typename ColIdx, bool IsRing>
void wh3_pack_count_worker(void* vctx, uint32_t wid) noexcept {
    auto* c = static_cast<Wh3PackParCtx<ColIdx, IsRing>*>(vctx);
    const uint32_t p0    = c->ws->p0_count;
    const uint32_t t_beg = static_cast<uint32_t>((static_cast<uint64_t>(wid) * p0) / c->n_workers);
    const uint32_t t_end = static_cast<uint32_t>((static_cast<uint64_t>(wid + 1u) * p0) / c->n_workers);
    uint32_t sum = 0u;
    for (uint32_t t = t_beg; t < t_end; ++t) {
        if (t + 24u < t_end) {
            const uint32_t r_pf = c->ws->piv_row[t + 24u];
            if (r_pf < c->n_rx) __builtin_prefetch(c->ws->row_edge_off + r_pf, 0, 1);
            else                __builtin_prefetch(c->code->chk_row_off + (r_pf - c->n_rx), 0, 1);
        }
        const uint32_t r = c->ws->piv_row[t];
        const uint32_t full_d = (r < c->n_rx)
            ? (c->ws->row_edge_off[r + 1u] - c->ws->row_edge_off[r])
            : (c->code->chk_row_off[r - c->n_rx + 1u] - c->code->chk_row_off[r - c->n_rx]);
        const uint32_t d = (full_d > 0u) ? (full_d - 1u) : 0u;
        c->ws->peel_deg[t] = static_cast<uint16_t>(d);
        sum += d;
    }
    c->chunk_offs[wid] = sum;
}

template <typename ColIdx, bool IsRing>
void wh3_pack_copy_worker(void* vctx, uint32_t wid) noexcept {
    auto* c = static_cast<Wh3PackParCtx<ColIdx, IsRing>*>(vctx);
    const uint32_t p0    = c->ws->p0_count;
    const uint32_t t_beg = static_cast<uint32_t>((static_cast<uint64_t>(wid) * p0) / c->n_workers);
    const uint32_t t_end = static_cast<uint32_t>((static_cast<uint64_t>(wid + 1u) * p0) / c->n_workers);
    uint32_t cur = c->chunk_offs[wid];
    for (uint32_t t = t_beg; t < t_end; ++t) {
        if (t + 32u < t_end) {
            const uint32_t r32 = c->ws->piv_row[t + 32u];
            if (r32 < c->n_rx) __builtin_prefetch(c->ws->row_edge_off + r32, 0, 1);
            else               __builtin_prefetch(c->code->chk_row_off + (r32 - c->n_rx), 0, 1);
        }
        if (t + 16u < t_end) {
            const uint32_t r16 = c->ws->piv_row[t + 16u];
            if (r16 < c->n_rx) __builtin_prefetch(c->ws->edge_list_col + c->ws->row_edge_off[r16], 0, 1);
            else               __builtin_prefetch(c->code->chk_edges + c->code->chk_row_off[r16 - c->n_rx], 0, 1);
        }
        const uint32_t r    = c->ws->piv_row[t];
        const uint32_t pcol = c->ws->piv_col[t];
        const ColIdx *eb = nullptr, *ee = nullptr;
        wh3_get_row_edges(*c->code, *c->ws, c->n_rx, r, eb, ee);
        for (const ColIdx* ep = eb; ep != ee; ++ep) {
            const uint32_t col = *ep;
            if (col != pcol) c->tmp_packed[cur++] = static_cast<ColIdx>(col);
        }
    }
}

template <typename ColIdx, bool IsRing>
struct Wh3S12WordMtCtx {
    const Wh3SolveWorkspace<ColIdx, IsRing>* ws;
    uint64_t*                                slab_u64_base;
    size_t                                   col_u64_stride;
    uint64_t*                                work_bres;
    uint32_t                                 n_b;
    uint32_t                                 u_cnt;
    uint32_t                                 q_cnt;
    uint32_t                                 bwords;
    uint32_t                                 n_workers;
};

template <typename ColIdx, bool IsRing>
void wh3_s12_word_mt_worker(void* vctx, uint32_t wid) noexcept {
    auto* c = static_cast<Wh3S12WordMtCtx<ColIdx, IsRing>*>(vctx);
    const auto& ws = *c->ws;
    uint64_t* my_col = c->slab_u64_base + static_cast<size_t>(wid) * c->col_u64_stride;
    const ColIdx* pe_base = ws.edge_list_col;
    const ColIdx* re_base = ws.edge_list_col + ws.res_edges_off;

    for (uint32_t w = wid; w < c->bwords; w += c->n_workers) {
        std::memset(my_col, 0, static_cast<size_t>(c->n_b) * sizeof(uint64_t));
        const uint32_t j_beg = w * 64u;
        const uint32_t j_end = (j_beg + 64u <= c->u_cnt) ? (j_beg + 64u) : c->u_cnt;
        for (uint32_t j = j_beg; j < j_end; ++j) {
            my_col[ws.inact_cols[j]] = (1ULL << (j - j_beg));
        }
        const ColIdx* ep = pe_base;
        for (uint32_t t = 0u; t < ws.p0_count; ++t) {
            const uint32_t d = ws.peel_deg[t];
            if (((ws.has_dep_bits[t >> 6] >> (t & 63u)) & 1ULL) == 0ULL) {
                ep += d;
                continue;
            }
            if (t + 24u < ws.p0_count) __builtin_prefetch(my_col + ws.piv_col[t + 24u], 1, 1);
            uint64_t acc = 0ULL;
            for (uint32_t i = 0u; i < d; ++i) {
                __builtin_prefetch(my_col + ep[i + 32u], 0, 1);
                acc ^= my_col[ep[i]];
            }
            ep += d;
            my_col[ws.piv_col[t]] = acc;
        }
        const ColIdx* rp = re_base;
        for (uint32_t k = 0u; k < c->q_cnt; ++k) {
            const uint32_t d = ws.res_deg[k];
            uint64_t acc = 0ULL;
            for (uint32_t i = 0u; i < d; ++i) acc ^= my_col[rp[i]];
            rp += d;
            c->work_bres[static_cast<size_t>(k) * c->bwords + w] = acc;
        }
    }
}

struct Wh3S1SketchTagsMtCtx {
    const Wh3KernelTable* ker;
    uint64_t*             bkt_slices;
    const uint64_t*       total_tag;
    const uint64_t*       total_free;
    uint32_t              n_b;
    uint64_t              sketch_key;
    bool                  has_free;
    uint32_t              n_workers;
};

inline void wh3_s1_sketch_tags_worker(void* vctx, uint32_t wid) noexcept {
    auto* c = static_cast<Wh3S1SketchTagsMtCtx*>(vctx);
    uint64_t* my_tag  = c->bkt_slices + static_cast<size_t>(wid) * 2u * WH3_SKETCH_BKTS;
    uint64_t* my_free = my_tag + WH3_SKETCH_BKTS;
    std::memset(my_tag,  0, WH3_SKETCH_BKTS * sizeof(uint64_t));
    std::memset(my_free, 0, WH3_SKETCH_BKTS * sizeof(uint64_t));
    const uint32_t cb = static_cast<uint32_t>((static_cast<uint64_t>(wid) * c->n_b) / c->n_workers);
    const uint32_t ce = static_cast<uint32_t>((static_cast<uint64_t>(wid + 1u) * c->n_b) / c->n_workers);
    if (ce > cb) {
        c->ker->accum_sketch8_tags(my_tag, my_free, c->total_tag, c->total_free, cb, ce, c->sketch_key, c->has_free);
    }
}

template <typename ColIdx, bool IsRing>
WirehairV3Result wh3_compile_sparse_plan(
    const Wh3CodeStatic<ColIdx, IsRing>& code,
    Wh3SolveWorkspace<ColIdx, IsRing>& ws,
    const uint32_t* rx_ids, // nullptr => identity L0 [0 .. n_rx - 1]
    uint32_t n_rx,
    uint32_t block_bytes,
    const Wh3KernelTable& ker,
    const WirehairV3Exec& exec) noexcept
{
    const Wh3SparseParams& p = code.p;
    if (n_rx < p.K || n_rx > p.max_rx) return WirehairV3_NeedMore;
    const uint32_t M_rows = n_rx + p.s_checks;

    // 1. Stage 1.0: Build packet-only CSR (0-sort, 0-IDIV, SIMD-vectorized across up to 64 threads!)
    const uint32_t req_w = (exec.max_workers > ws.max_workers) ? exec.max_workers : ws.max_workers;
    if (exec.parallel_for != nullptr && req_w > 1u && n_rx >= 1024u) {
        const uint32_t W = (req_w < 64u) ? req_w : 64u;
        uint32_t chunk_offs[65];
        Wh3S10ParCtx<ColIdx, IsRing> s10_ctx{&code, &ker, &ws, rx_ids, n_rx, W, chunk_offs};
        exec.parallel_for(exec.exec_ctx, W, wh3_s10_count_worker<ColIdx, IsRing>, &s10_ctx);
        uint32_t edge_cur = 0u;
        for (uint32_t w = 0u; w < W; ++w) {
            const uint32_t csum = chunk_offs[w];
            chunk_offs[w] = edge_cur;
            if (csum > p.max_edges - edge_cur) return WirehairV3_BufferTooSmall;
            edge_cur += csum;
        }
        ws.row_edge_off[n_rx] = edge_cur;
        exec.parallel_for(exec.exec_ctx, W, wh3_s10_gen_worker<ColIdx, IsRing>, &s10_ctx);
    } else {
        if (!wh3_generate_packet_rows_csr<ColIdx, IsRing>(code, ker, rx_ids, 0u, n_rx, 0u, ws)) {
            return WirehairV3_BufferTooSmall;
        }
        const uint32_t last_pid = (rx_ids != nullptr) ? rx_ids[n_rx - 1u] : (n_rx - 1u);
        ws.row_edge_off[n_rx] = ws.row_edge_off[n_rx - 1u] + wh3_packet_row_sparse_deg<ColIdx, IsRing>(code, last_pid);
    }

    // 2. Stage 1.1: Zero-Rescan Exact-Degree Peeler (fused uint64_t row_state, 0 row_pivoted, 0 prio_order shuffle!)
    {
        Wh3Arena tmp{ws.work_slab, ws.work_slab_bytes, 0u};
        uint32_t* col_start = tmp.alloc_array<uint32_t>(p.n_b + 1u);
        uint32_t* col_deg   = tmp.alloc_array<uint32_t>(p.n_b);
        const uint32_t tot_e = ws.row_edge_off[n_rx] + code.chk_row_off[p.s_checks];
        uint32_t* col_edges = tmp.alloc_array<uint32_t>(tot_e + 1u);
        uint64_t* row_state = tmp.alloc_array<uint64_t>(M_rows);
        uint8_t*  col_state = tmp.alloc_array<uint8_t>(p.n_b);
        uint32_t* fifo      = tmp.alloc_array<uint32_t>(M_rows);
        uint32_t* deg2_q    = tmp.alloc_array<uint32_t>(M_rows + 8u);
        uint32_t* bkt_off   = tmp.alloc_array<uint32_t>(2u * p.L_slots + 16u);
        uint32_t* q_head_sl = tmp.alloc_array<uint32_t>(p.L_slots + 4u);
        uint32_t* d2_head_sl= tmp.alloc_array<uint32_t>(p.L_slots + 4u);
        uint32_t* sl_cur    = tmp.alloc_array<uint32_t>(p.L_slots + 4u);
        if (!col_start || !col_deg || !col_edges || !row_state ||
            !col_state || !fifo || !deg2_q || !bkt_off || !q_head_sl || !d2_head_sl || !sl_cur) {
            return WirehairV3_BufferTooSmall;
        }

        const uint8_t* is_perm = code.is_perm;
        std::memset(col_start, 0, static_cast<size_t>(p.n_b + 1u) * sizeof(uint32_t));
        if (exec.parallel_for != nullptr && req_w > 1u && M_rows >= 4096u) {
            const uint32_t W = (req_w < 64u) ? req_w : 64u;
            Wh3S11ParCtx<ColIdx, IsRing> s11_ctx{&code, &ws, n_rx, M_rows, W, col_start, col_edges, row_state};
            exec.parallel_for(exec.exec_ctx, W, wh3_s11_hist_worker<ColIdx, IsRing>, &s11_ctx);
            uint32_t run_e = 0u;
            for (uint32_t c = 0; c < p.n_b; ++c) {
                col_deg[c]   = col_start[c];
                run_e       += col_start[c];
                col_start[c] = run_e;
            }
            col_start[p.n_b] = run_e;
            exec.parallel_for(exec.exec_ctx, W, wh3_s11_scatter_worker<ColIdx, IsRing>, &s11_ctx);
        } else {
            for (uint32_t r = 0; r < n_rx; ++r) {
                const uint32_t beg = ws.row_edge_off[r];
                const uint32_t end = ws.row_edge_off[r + 1u];
                uint32_t x32 = 0u, d_np = 0u;
                for (uint32_t e = beg; e < end; ++e) {
                    const uint32_t c = ws.edge_list_col[e];
                    if (is_perm[c]) continue;
                    ++col_start[c];
                    x32 ^= c;
                    ++d_np;
                }
                row_state[r] = (static_cast<uint64_t>(x32) << 16) | static_cast<uint64_t>(d_np);
            }
            for (uint32_t cr = 0; cr < p.s_checks; ++cr) {
                const uint32_t r   = n_rx + cr;
                const uint32_t beg = code.chk_row_off[cr];
                const uint32_t end = code.chk_row_off[cr + 1u];
                uint32_t x32 = 0u, d_np = 0u;
                for (uint32_t e = beg; e < end; ++e) {
                    const uint32_t c = code.chk_edges[e];
                    if (is_perm[c]) continue;
                    ++col_start[c];
                    x32 ^= c;
                    ++d_np;
                }
                row_state[r] = (static_cast<uint64_t>(x32) << 16) | static_cast<uint64_t>(d_np);
            }
            uint32_t run_e = 0u;
            for (uint32_t c = 0; c < p.n_b; ++c) {
                col_deg[c]   = col_start[c];
                run_e       += col_start[c];
                col_start[c] = run_e;
            }
            col_start[p.n_b] = run_e;
            const uint32_t pkt_tot = ws.row_edge_off[n_rx];
            for (uint32_t r = 0; r < n_rx; ++r) {
                const uint32_t beg = ws.row_edge_off[r];
                const uint32_t end = ws.row_edge_off[r + 1u];
                for (uint32_t e = beg; e < end; ++e) {
                    if (e + 16u < pkt_tot) __builtin_prefetch(col_start + ws.edge_list_col[e + 16u], 1, 1);
                    const uint32_t c = ws.edge_list_col[e];
                    if (!is_perm[c]) col_edges[--col_start[c]] = r;
                }
            }
            const uint32_t chk_tot = code.chk_row_off[p.s_checks];
            for (uint32_t cr = 0; cr < p.s_checks; ++cr) {
                const uint32_t r   = n_rx + cr;
                const uint32_t beg = code.chk_row_off[cr];
                const uint32_t end = code.chk_row_off[cr + 1u];
                for (uint32_t e = beg; e < end; ++e) {
                    if (e + 16u < chk_tot) __builtin_prefetch(col_start + code.chk_edges[e + 16u], 1, 1);
                    const uint32_t c = code.chk_edges[e];
                    if (!is_perm[c]) col_edges[--col_start[c]] = r;
                }
            }
        }

        std::memset(col_state, 0, p.n_b);
        uint32_t resolved = 0u, p0 = 0u, inact_cnt = 0u;
        for (uint32_t j = 0; j < p.p_pool; ++j) {
            const uint32_t pc = code.perm_cols[j];
            if (col_state[pc] == 0u) {
                col_state[pc] = 2u;
                ++inact_cnt;
                ++resolved;
            }
        }

        auto col_slot_fn = [&](uint32_t c) noexcept -> uint32_t {
            if constexpr (!IsRing) {
                (void)c;
                return 0u;
            } else {
                return (c < p.K)
                    ? (((p.K % p.L_slots) == 0u) ? (c / (p.K / p.L_slots))
                                                 : static_cast<uint32_t>((static_cast<uint64_t>(c) * p.L_slots) / p.K))
                    : ((c - p.K) / p.c_per_slot);
            }
        };

        const bool want_mt_waves     = (exec.parallel_for != nullptr && req_w > 1u && p.K >= 4096u);
        const bool want_dec_mt_waves = (rx_ids != nullptr && want_mt_waves);
        const uint32_t n_sec = IsRing
            ? ((p.L_slots >= 16u) ? (((p.L_slots / 8u) <= 16u) ? (p.L_slots / 8u) : 16u) : 2u)
            : 1u;
        const uint32_t slots_per_sec = IsRing ? (p.L_slots / n_sec) : 1u;
        const uint32_t n_clr = (IsRing && want_dec_mt_waves)
            ? ((slots_per_sec >= 8u) ? 2u : 4u)
            : 1u;
        const uint32_t num_q_bkts = (!IsRing)
            ? 1u
            : (want_dec_mt_waves ? n_clr : ((p.L_slots <= 128u) ? p.L_slots : 128u));

        // Confluent Multi-Queue FIFO + Global Max-col_deg Deg-2 Peeler (`0` extra arena bytes, `100%` minimal `u_count`!):
        //   - R1: 1 global FIFO
        //   - R2 1T / Encoder: up to 128 per-slot FIFOs (`0.53 MiB`/slot -> `3.72 MiB` 7-slot sliding window < L2 DTLB & L3!)
        //   - R2 MT Decoder (`slots_per_sec >= 4`): 2-color Even/Odd 4-slot sector FIFOs (16 parallel tasks/wave across 8 CCDs!)
        uint32_t q_head_b[128];
        uint32_t q_tail_b[128];
        for (uint32_t qb = 0u; qb < num_q_bkts; ++qb) {
            q_head_b[qb] = UINT32_MAX;
            q_tail_b[qb] = UINT32_MAX;
        }
        uint64_t q_mask[2] = {0ULL, 0ULL};
        uint32_t* q_next   = fifo;
        uint32_t d2len = 0u, d2cur = 0u;

        auto deg1_queue_idx = [&](uint32_t rem_col) noexcept -> uint32_t {
            if constexpr (!IsRing) {
                (void)rem_col;
                return 0u;
            } else {
                if (num_q_bkts <= 1u || rem_col >= p.n_b) return 0u;
                const uint32_t sl = col_slot_fn(rem_col);
                if (want_dec_mt_waves) {
                    return (sl / slots_per_sec) & (n_clr - 1u);
                }
                return (sl * num_q_bkts) / p.L_slots;
            }
        };
        auto push_deg1_q = [&](uint32_t r, uint32_t rem_col) noexcept {
            const uint32_t qb = deg1_queue_idx(rem_col);
            q_next[r] = UINT32_MAX;
            if (q_tail_b[qb] != UINT32_MAX) {
                q_next[q_tail_b[qb]] = r;
            } else {
                q_head_b[qb] = r;
                q_mask[qb >> 6] |= (1ULL << (qb & 63u));
            }
            q_tail_b[qb] = r;
        };
        auto remove_col = [&](uint32_t col) noexcept {
            const uint64_t col_hi = static_cast<uint64_t>(col) << 16;
            const uint32_t e_beg  = col_start[col];
            const uint32_t e_end  = col_start[col + 1u];
            for (uint32_t e = e_beg; e < e_end; ++e) {
                if (e + 8u < e_end) __builtin_prefetch(row_state + col_edges[e + 8u], 1, 1);
                const uint32_t r  = col_edges[e];
                const uint64_t rs = row_state[r];
                if ((rs & 0x7FFFu) == 0ULL) continue;
                const uint64_t ns  = (rs - 1ULL) ^ col_hi;
                row_state[r]       = ns;
                const uint32_t deg = static_cast<uint32_t>(ns & 0x7FFFu);
                if (deg == 1u) {
                    push_deg1_q(r, static_cast<uint32_t>(ns >> 16));
                } else if (deg == 2u) {
                    deg2_q[d2len++] = r;
                }
            }
        };
        for (uint32_t r = 0u; r < M_rows; ++r) {
            const uint64_t rs  = row_state[r];
            const uint32_t deg = static_cast<uint32_t>(rs & 0x7FFFu);
            if (deg == 1u) push_deg1_q(r, static_cast<uint32_t>(rs >> 16));
            else if (deg == 2u) deg2_q[d2len++] = r;
        }
        auto gcd_u32 = [](uint32_t a, uint32_t b) noexcept -> uint32_t {
            while (b != 0u) { const uint32_t t = a % b; a = b; b = t; }
            return a;
        };
        uint32_t pstep = 0x9E3779B1u % p.n_b;
        if (pstep == 0u) pstep = 1u;
        while (gcd_u32(pstep, p.n_b) != 1u) {
            ++pstep;
            if (pstep >= p.n_b) pstep = 1u;
        }
        uint32_t pcur = static_cast<uint32_t>((code.rotor_key ^ 0xA5A55A5AF0F00F0FULL) % p.n_b);
        uint32_t cur_qb = 0u;

        auto next_nonempty_qb = [&](uint32_t start) noexcept -> uint32_t {
            const uint32_t w0 = start >> 6;
            const uint32_t b0 = start & 63u;
            const uint64_t m0 = q_mask[w0] & (~0ULL << b0);
            if (m0 != 0ULL) return (w0 << 6) + wh3_ctz64(m0);
            const uint32_t w1 = w0 ^ 1u;
            if (q_mask[w1] != 0ULL) return (w1 << 6) + wh3_ctz64(q_mask[w1]);
            if (q_mask[w0] != 0ULL) return (w0 << 6) + wh3_ctz64(q_mask[w0]);
            return UINT32_MAX;
        };

        while (resolved < p.n_b) {
            for (;;) {
                const uint32_t qb_found = next_nonempty_qb(cur_qb);
                if (qb_found == UINT32_MAX) break;
                cur_qb = qb_found;
                while (q_head_b[cur_qb] != UINT32_MAX) {
                    const uint32_t r  = q_head_b[cur_qb];
                    const uint32_t nx = q_next[r];
                    q_head_b[cur_qb]  = nx;
                    if (nx != UINT32_MAX) {
                        __builtin_prefetch(row_state + nx, 0, 1);
                    } else {
                        q_tail_b[cur_qb] = UINT32_MAX;
                        q_mask[cur_qb >> 6] &= ~(1ULL << (cur_qb & 63u));
                    }
                    const uint64_t rs = row_state[r];
                    if ((rs & 0x7FFFu) != 1ULL) continue;
                    const uint32_t col = static_cast<uint32_t>(rs >> 16);
                    if (col >= p.n_b || col_state[col] != 0u) continue;
                    col_state[col] = 1u;
                    row_state[r]   = 0x8000ULL;
                    ws.piv_row[p0] = r;
                    ws.piv_col[p0] = static_cast<ColIdx>(col);
                    ++p0;
                    ++resolved;
                    remove_col(col);
                }
            }
            if (resolved >= p.n_b) break;

            uint32_t best_col = UINT32_MAX, best_inc = 0u;
            int found_d2 = 0;
            uint32_t visited = 0u;
            while (d2len > 0u && visited < d2len && found_d2 < 32) {
                if (d2cur >= d2len) d2cur = 0u;
                const uint32_t r  = deg2_q[d2cur];
                const uint64_t rs = row_state[r];
                if ((rs & 0x7FFFu) != 2ULL) {
                    deg2_q[d2cur] = deg2_q[--d2len];
                    continue;
                }
                ++d2cur;
                ++visited;
                ++found_d2;
                const uint32_t rxor = static_cast<uint32_t>(rs >> 16);
                const ColIdx *eb = nullptr, *ee = nullptr;
                wh3_get_row_edges(code, ws, n_rx, r, eb, ee);
                for (const ColIdx* ep = eb; ep != ee; ++ep) {
                    const uint32_t ca = *ep;
                    if (col_state[ca] == 0u) {
                        if (best_col == UINT32_MAX || col_deg[ca] > best_inc) {
                            best_col = ca;
                            best_inc = col_deg[ca];
                        }
                        const uint32_t cb = rxor ^ ca;
                        if (cb < p.n_b && col_state[cb] == 0u && col_deg[cb] > best_inc) {
                            best_col = cb;
                            best_inc = col_deg[cb];
                        }
                        break;
                    }
                }
            }
            if (best_col == UINT32_MAX) {
                for (;;) {
                    if (col_state[pcur] == 0u) {
                        best_col = pcur;
                        pcur += pstep;
                        if (pcur >= p.n_b) pcur -= p.n_b;
                        break;
                    }
                    pcur += pstep;
                    if (pcur >= p.n_b) pcur -= p.n_b;
                }
            }
            if (inact_cnt >= p.u_cap) return WirehairV3_NeedMore;
            col_state[best_col] = 2u;
            ++inact_cnt;
            ++resolved;
            remove_col(best_col);
        }

        ws.p0_count = p0;
        ws.u_count  = inact_cnt;

        // O(u + L_slots) 2-pass counting sort into Bordered-Band Arrowhead Order (0 std::sort!):
        if constexpr (!IsRing) {
            uint32_t uid = 0u;
            for (uint32_t c = 0; c < p.n_b; ++c) {
                if (col_state[c] == 2u) ws.inact_cols[uid++] = static_cast<ColIdx>(c);
            }
            uint32_t qid = 0u;
            for (uint32_t r = 0; r < M_rows; ++r) {
                if ((row_state[r] & 0x8000ULL) == 0ULL) {
                    if (qid >= ws.q_cap) return WirehairV3_NeedMore;
                    ws.res_rows[qid++] = r;
                }
            }
            ws.q_count = qid;
        } else {
            auto col_slot_key = [&](uint32_t c) noexcept -> uint32_t {
                if (code.is_perm[c]) return p.L_slots + 2u;
                const uint32_t sl = (c < p.K)
                    ? (((p.K % p.L_slots) == 0u) ? (c / (p.K / p.L_slots))
                                                 : static_cast<uint32_t>((static_cast<uint64_t>(c) * p.L_slots) / p.K))
                    : ((c - p.K) / p.c_per_slot);
                return (sl >= p.w_slots - 1u) ? (sl - (p.w_slots - 1u)) : (p.L_slots + sl);
            };
            const uint32_t n_cbkts = p.L_slots + 4u;
            std::memset(bkt_off, 0, static_cast<size_t>(n_cbkts) * sizeof(uint32_t));
            for (uint32_t c = 0; c < p.n_b; ++c) {
                if (col_state[c] == 2u) ++bkt_off[col_slot_key(c)];
            }
            uint32_t run = 0u;
            for (uint32_t b = 0; b < n_cbkts; ++b) {
                const uint32_t cnt = bkt_off[b];
                bkt_off[b] = run;
                run += cnt;
            }
            for (uint32_t c = 0; c < p.n_b; ++c) {
                if (col_state[c] == 2u) {
                    ws.inact_cols[bkt_off[col_slot_key(c)]++] = static_cast<ColIdx>(c);
                }
            }

            uint32_t qid = 0u;
            for (uint32_t r = 0; r < M_rows; ++r) {
                if ((row_state[r] & 0x8000ULL) == 0ULL) {
                    if (qid >= ws.q_cap) return WirehairV3_NeedMore;
                    fifo[qid++] = r; // reuse dead fifo[0..qid-1] as scratch!
                }
            }
            ws.q_count = qid;
            std::memset(bkt_off, 0, static_cast<size_t>(p.L_slots + 1u) * sizeof(uint32_t));
            for (uint32_t i = 0; i < qid; ++i) {
                const uint32_t r   = fifo[i];
                const uint32_t pid = (r < n_rx) ? ((rx_ids != nullptr) ? rx_ids[r] : r) : 0u;
                const uint32_t sl  = (r < n_rx)
                    ? wh3_keyed_latin_rotor(pid, p.L_slots, code.rotor_key)
                    : ((r - n_rx) / p.c_per_slot);
                col_edges[i] = sl;
                ++bkt_off[sl];
            }
            run = 0u;
            for (uint32_t b = 0; b < p.L_slots; ++b) {
                const uint32_t cnt = bkt_off[b];
                bkt_off[b] = run;
                run += cnt;
            }
            for (uint32_t i = 0; i < qid; ++i) {
                ws.res_rows[bkt_off[col_edges[i]]++] = fifo[i];
            }
        }

        // 2a-wave:
        //   - On 1T or Encoder (strip-parallel Stage 2): 0 post-S1.1 reordering (4-macro-arc S1.1 drain already gave 17.8 MB L3 locality!)
        //   - On MT Decoder (`want_dec_mt_waves`): 2-color (`slots_per_sec >= 8`) / 4-color Sector DAG waves (`IsRing`) or coarsened CCD-0 waves (`!IsRing`).
        ws.num_peel_waves = 0u;
        ws.num_peel_tasks = 0u;
        if (p0 > 0u) {
            bool built = false;
            if (want_dec_mt_waves) {
                Wh3Arena wtmp{ws.work_slab, ws.work_slab_bytes, 0u};
                uint32_t* col_wave = wtmp.alloc_array<uint32_t>(p.n_b);
                uint32_t* piv_key  = wtmp.alloc_array<uint32_t>(p0);
                uint32_t* tmp_pr   = wtmp.alloc_array<uint32_t>(p0);
                ColIdx*   tmp_pc   = wtmp.alloc_array<ColIdx>(p0);

                if (col_wave && piv_key && tmp_pr && tmp_pc) {
                    if constexpr (IsRing) {
                        if (n_sec >= 4u) {
                            const uint32_t clr_mask = n_clr - 1u;
                            std::memset(col_wave, 0xFF, static_cast<size_t>(p.n_b) * sizeof(uint32_t));
                            uint32_t max_w = 0u;
                            for (uint32_t t = 0u; t < p0; ++t) {
                                const uint32_t r    = ws.piv_row[t];
                                const uint32_t pcol = ws.piv_col[t];
                                const uint32_t s    = col_slot_fn(pcol) / slots_per_sec;
                                const uint32_t clr  = s & clr_mask;
                                const ColIdx *eb = nullptr, *ee = nullptr;
                                wh3_get_row_edges(code, ws, n_rx, r, eb, ee);
                                uint32_t min_w = 0u;
                                for (const ColIdx* ep = eb; ep != ee; ++ep) {
                                    const uint32_t c = *ep;
                                    if (c == pcol) continue;
                                    const uint32_t cw = col_wave[c];
                                    if (cw == UINT32_MAX) continue;
                                    const uint32_t cs  = col_slot_fn(c) / slots_per_sec;
                                    const uint32_t req = (cs == s) ? cw : (cw + 1u);
                                    if (req > min_w) min_w = req;
                                }
                                const uint32_t w = min_w + ((clr - (min_w & clr_mask)) & clr_mask);
                                col_wave[pcol]   = w;
                                piv_key[t]       = (w << 5) | s;
                                if (w > max_w) max_w = w;
                            }
                            const uint32_t num_bkts = (max_w + 1u) << 5;
                            uint32_t* wbkt_off = wtmp.alloc_array<uint32_t>(num_bkts + 1u);
                            if (wbkt_off != nullptr) {
                                std::memset(wbkt_off, 0, static_cast<size_t>(num_bkts + 1u) * sizeof(uint32_t));
                                for (uint32_t t = 0u; t < p0; ++t) ++wbkt_off[piv_key[t] + 1u];
                                for (uint32_t b = 1u; b <= num_bkts; ++b) wbkt_off[b] += wbkt_off[b - 1u];
                                for (uint32_t t = 0u; t < p0; ++t) {
                                    const uint32_t pos = wbkt_off[piv_key[t]]++;
                                    tmp_pr[pos] = ws.piv_row[t];
                                    tmp_pc[pos] = ws.piv_col[t];
                                }
                                std::memcpy(ws.piv_row, tmp_pr, static_cast<size_t>(p0) * sizeof(uint32_t));
                                std::memcpy(ws.piv_col, tmp_pc, static_cast<size_t>(p0) * sizeof(ColIdx));
                                for (uint32_t b = num_bkts; b > 0u; --b) wbkt_off[b] = wbkt_off[b - 1u];
                                wbkt_off[0] = 0u;

                                uint32_t nw_out = 0u, nt_out = 0u;
                                uint32_t pend_beg = UINT32_MAX;
                                auto flush_pend = [&]() noexcept {
                                    if (pend_beg != UINT32_MAX) {
                                        ws.wave_task_base[nw_out++] = static_cast<uint16_t>(nt_out);
                                        ws.task_ccd[nt_out]         = 0xFFu;
                                        ws.task_t_beg[nt_out++]     = pend_beg;
                                        pend_beg = UINT32_MAX;
                                    }
                                };
                                for (uint32_t w = 0u; w <= max_w; ++w) {
                                    const uint32_t w_first = wbkt_off[w << 5];
                                    const uint32_t w_last  = wbkt_off[(w + 1u) << 5];
                                    if (w_last == w_first) continue;
                                    uint32_t n_hit = 0u;
                                    for (uint32_t s = (w & clr_mask); s < n_sec; s += n_clr) {
                                        if (wbkt_off[(w << 5) + s + 1u] > wbkt_off[(w << 5) + s]) ++n_hit;
                                    }
                                    if (n_hit <= 1u ||
                                        (w_last - w_first) < 384u ||
                                        nw_out + 2u >= ws.max_peel_waves ||
                                        nt_out + n_hit + 2u >= ws.max_peel_tasks) {
                                        if (pend_beg == UINT32_MAX) pend_beg = w_first;
                                        continue;
                                    }
                                    flush_pend();
                                    ws.wave_task_base[nw_out++] = static_cast<uint16_t>(nt_out);
                                    for (uint32_t s = (w & clr_mask); s < n_sec; s += n_clr) {
                                        const uint32_t sb = wbkt_off[(w << 5) + s];
                                        const uint32_t se = wbkt_off[(w << 5) + s + 1u];
                                        if (se > sb) {
                                            ws.task_ccd[nt_out]     = static_cast<uint8_t>((s * 8u) / n_sec);
                                            ws.task_t_beg[nt_out++] = sb;
                                        }
                                    }
                                }
                                flush_pend();
                                ws.wave_task_base[nw_out] = static_cast<uint16_t>(nt_out);
                                ws.task_t_beg[nt_out]     = p0;
                                ws.num_peel_waves         = nw_out;
                                ws.num_peel_tasks         = nt_out;
                                built = (nw_out > 0u);
                            }
                        }
                    } else {
                        std::memset(col_wave, 0, static_cast<size_t>(p.n_b) * sizeof(uint32_t));
                        uint32_t max_w = 0u;
                        for (uint32_t t = 0u; t < p0; ++t) {
                            const uint32_t r    = ws.piv_row[t];
                            const uint32_t pcol = ws.piv_col[t];
                            const ColIdx *eb = nullptr, *ee = nullptr;
                            wh3_get_row_edges(code, ws, n_rx, r, eb, ee);
                            uint32_t w = 0u;
                            for (const ColIdx* ep = eb; ep != ee; ++ep) {
                                const uint32_t c = *ep;
                                if (c == pcol) continue;
                                const uint32_t cw = col_wave[c];
                                if (cw > w) w = cw;
                            }
                            col_wave[pcol] = w + 1u;
                            piv_key[t]     = w;
                            if (w > max_w) max_w = w;
                        }
                        const uint32_t num_bkts = max_w + 1u;
                        uint32_t* wbkt_off = wtmp.alloc_array<uint32_t>(num_bkts + 1u);
                        if (wbkt_off != nullptr) {
                            std::memset(wbkt_off, 0, static_cast<size_t>(num_bkts + 1u) * sizeof(uint32_t));
                            for (uint32_t t = 0u; t < p0; ++t) ++wbkt_off[piv_key[t] + 1u];
                            for (uint32_t b = 1u; b <= num_bkts; ++b) wbkt_off[b] += wbkt_off[b - 1u];
                            for (uint32_t t = 0u; t < p0; ++t) {
                                const uint32_t pos = wbkt_off[piv_key[t]]++;
                                tmp_pr[pos] = ws.piv_row[t];
                                tmp_pc[pos] = ws.piv_col[t];
                            }
                            std::memcpy(ws.piv_row, tmp_pr, static_cast<size_t>(p0) * sizeof(uint32_t));
                            std::memcpy(ws.piv_col, tmp_pc, static_cast<size_t>(p0) * sizeof(ColIdx));
                            for (uint32_t b = num_bkts; b > 0u; --b) wbkt_off[b] = wbkt_off[b - 1u];
                            wbkt_off[0] = 0u;

                            uint32_t nw_out = 0u, nt_out = 0u;
                            uint32_t pend_beg = UINT32_MAX;
                            auto flush_pend = [&]() noexcept {
                                if (pend_beg != UINT32_MAX) {
                                    ws.wave_task_base[nw_out++] = static_cast<uint16_t>(nt_out);
                                    ws.task_ccd[nt_out]         = 0xFFu;
                                    ws.task_t_beg[nt_out++]     = pend_beg;
                                    pend_beg = UINT32_MAX;
                                }
                            };
                            for (uint32_t w = 0u; w <= max_w; ++w) {
                                const uint32_t w_b   = wbkt_off[w];
                                const uint32_t w_e   = wbkt_off[w + 1u];
                                const uint32_t w_cnt = w_e - w_b;
                                if (w_cnt == 0u) continue;
                                if (w_cnt < 64u ||
                                    nw_out + 2u >= ws.max_peel_waves ||
                                    nt_out + 10u >= ws.max_peel_tasks) {
                                    if (pend_beg == UINT32_MAX) pend_beg = w_b;
                                    continue;
                                }
                                flush_pend();
                                ws.wave_task_base[nw_out++] = static_cast<uint16_t>(nt_out);
                                uint32_t chunks = (w_cnt + 15u) / 16u;
                                if (chunks > 7u) chunks = 7u; // Keep all R1 peel workers inside CCD 0's shared 32 MiB L3!
                                for (uint32_t c = 0u; c < chunks; ++c) {
                                    const uint32_t cb = w_b + static_cast<uint32_t>((static_cast<uint64_t>(c) * w_cnt) / chunks);
                                    const uint32_t ce = w_b + static_cast<uint32_t>((static_cast<uint64_t>(c + 1u) * w_cnt) / chunks);
                                    if (ce > cb) {
                                        ws.task_ccd[nt_out]     = static_cast<uint8_t>(c);
                                        ws.task_t_beg[nt_out++] = cb;
                                    }
                                }
                            }
                            flush_pend();
                            ws.wave_task_base[nw_out] = static_cast<uint16_t>(nt_out);
                            ws.task_t_beg[nt_out]     = p0;
                            ws.num_peel_waves         = nw_out;
                            ws.num_peel_tasks         = nt_out;
                            built = (nw_out > 0u);
                        }
                    }
                }
            }
            if (!built) {
                ws.wave_task_base[0] = 0u;
                ws.wave_task_base[1] = 1u;
                ws.task_ccd[0]       = 0xFFu;
                ws.task_t_beg[0]     = 0u;
                ws.task_t_beg[1]     = p0;
                ws.num_peel_waves    = 1u;
                ws.num_peel_tasks    = 1u;
            }
        }
    }

    // 2b. Pack linear off-diagonal peel_edges (+64 zero pad) + res_edges in-place into ws.edge_list_col
    //     (2-stage pipeline-prefetched on 1T, 63-way parallel prefix-sum scatter on 63T!)
    const uint32_t u_cnt     = ws.u_count;
    const uint32_t q_cnt     = ws.q_count;
    const uint32_t bwords    = (u_cnt + 63u) / 64u;
    const uint32_t num_slabs = (bwords + 7u) / 8u;
    ws.bres_words    = bwords;
    ws.num_s12_slabs = num_slabs;
    {
        Wh3Arena pack_arena{ws.work_slab, ws.work_slab_bytes, 0u};
        ColIdx* tmp_packed = pack_arena.alloc_array<ColIdx>(p.max_edges);
        if (!tmp_packed) return WirehairV3_BufferTooSmall;

        uint32_t pe_len = 0u;
        if (exec.parallel_for != nullptr && req_w > 1u && ws.p0_count >= 4096u) {
            const uint32_t W = (req_w < 64u) ? req_w : 64u;
            uint32_t chunk_offs[65];
            Wh3PackParCtx<ColIdx, IsRing> p_ctx{&code, &ws, n_rx, W, chunk_offs, tmp_packed};
            exec.parallel_for(exec.exec_ctx, W, wh3_pack_count_worker<ColIdx, IsRing>, &p_ctx);
            for (uint32_t w = 0u; w < W; ++w) {
                const uint32_t csum = chunk_offs[w];
                chunk_offs[w] = pe_len;
                if (csum > p.max_edges - pe_len) return WirehairV3_BufferTooSmall;
                pe_len += csum;
            }
            exec.parallel_for(exec.exec_ctx, W, wh3_pack_copy_worker<ColIdx, IsRing>, &p_ctx);
        } else {
            for (uint32_t t = 0u; t < ws.p0_count; ++t) {
                if (t + 32u < ws.p0_count) {
                    const uint32_t r32 = ws.piv_row[t + 32u];
                    if (r32 < n_rx) __builtin_prefetch(ws.row_edge_off + r32, 0, 1);
                    else            __builtin_prefetch(code.chk_row_off + (r32 - n_rx), 0, 1);
                }
                if (t + 16u < ws.p0_count) {
                    const uint32_t r16 = ws.piv_row[t + 16u];
                    if (r16 < n_rx) __builtin_prefetch(ws.edge_list_col + ws.row_edge_off[r16], 0, 1);
                    else            __builtin_prefetch(code.chk_edges + code.chk_row_off[r16 - n_rx], 0, 1);
                }
                const uint32_t r    = ws.piv_row[t];
                const uint32_t pcol = ws.piv_col[t];
                const ColIdx *eb = nullptr, *ee = nullptr;
                wh3_get_row_edges(code, ws, n_rx, r, eb, ee);
                uint32_t d = 0u;
                for (const ColIdx* ep = eb; ep != ee; ++ep) {
                    const uint32_t c = *ep;
                    if (c == pcol) continue;
                    if (pe_len >= p.max_edges) return WirehairV3_BufferTooSmall;
                    tmp_packed[pe_len++] = static_cast<ColIdx>(c);
                    ++d;
                }
                ws.peel_deg[t] = static_cast<uint16_t>(d);
            }
        }
        if (pe_len + 64u > p.max_edges) return WirehairV3_BufferTooSmall;
        std::memset(tmp_packed + pe_len, 0, 64u * sizeof(ColIdx));
        const uint32_t re_off = pe_len + 64u;
        uint32_t cur_pack = re_off;
        for (uint32_t k = 0u; k < q_cnt; ++k) {
            const uint32_t r = ws.res_rows[k];
            const ColIdx *eb = nullptr, *ee = nullptr;
            wh3_get_row_edges(code, ws, n_rx, r, eb, ee);
            const uint32_t d = static_cast<uint32_t>(ee - eb);
            if (cur_pack + d > p.max_edges) return WirehairV3_BufferTooSmall;
            if (d > 0u) std::memcpy(tmp_packed + cur_pack, eb, static_cast<size_t>(d) * sizeof(ColIdx));
            cur_pack += d;
            ws.res_deg[k] = static_cast<uint16_t>(d);
        }
        std::memcpy(ws.edge_list_col, tmp_packed, static_cast<size_t>(cur_pack) * sizeof(ColIdx));
        ws.peel_edges_len = pe_len;
        ws.res_edges_off  = re_off;
        ws.res_edges_len  = cur_pack - re_off;

        // Record exact contiguous `peel_edges` start/end offsets for each wave task `0 .. num_peel_tasks`:
        if (ws.num_peel_tasks > 0u) {
            uint32_t run_pe = 0u;
            uint32_t tk = 0u;
            for (uint32_t t = 0u; t < ws.p0_count; ++t) {
                while (tk < ws.num_peel_tasks && ws.task_t_beg[tk] == t) {
                    ws.task_pe_off[tk++] = run_pe;
                }
                run_pe += ws.peel_deg[t];
            }
            while (tk <= ws.num_peel_tasks) {
                ws.task_pe_off[tk++] = run_pe;
            }
        } else {
            ws.task_pe_off[0] = 0u;
        }

        // Compute 1-bit transitive inactive dependence bitmap `ws.has_dep_bits[t]` (`0` => X_part[p_t] == X_0[p_t]!):
        const uint32_t dep_words = (ws.p0_count + 63u) / 64u;
        if (dep_words > 0u) {
            std::memset(ws.has_dep_bits, 0, static_cast<size_t>(dep_words) * sizeof(uint64_t));
        }
        if (u_cnt > 0u && ws.p0_count > 0u) {
            Wh3Arena dep_arena{ws.work_slab, ws.work_slab_bytes, 0u};
            uint8_t* col_dep = dep_arena.alloc_array<uint8_t>(p.n_b);
            if (!col_dep) return WirehairV3_BufferTooSmall;
            std::memset(col_dep, 0, p.n_b);
            for (uint32_t j = 0u; j < u_cnt; ++j) col_dep[ws.inact_cols[j]] = 1u;
            const ColIdx* ep = ws.edge_list_col;
            for (uint32_t t = 0u; t < ws.p0_count; ++t) {
                const uint32_t d = ws.peel_deg[t];
                uint8_t dep = 0u;
                for (uint32_t i = 0u; i < d; ++i) dep |= col_dep[ep[i]];
                ep += d;
                col_dep[ws.piv_col[t]] = dep;
                if (dep != 0u) ws.has_dep_bits[t >> 6] |= (1ULL << (t & 63u));
            }
        }
    }

    // 3a. Stage 1.2a: Packed-Tape Prefetched Forward Symbolic Propagation into transient work_bres!
    //     - 63T: Lock-free wave-parallel 64B (512-bit) AVX-512 propagation on 1 shared slab_buf (0 extra RAM, 16x less work/core!)
    //     - 1T : 64B (512-bit) AVX-512 vpternlogq + sector-ordered L2/L3 locality + has_dep_bits dead-subtree skip!
    const uint32_t bwords_max = (p.u_cap + 63u) / 64u;
    Wh3Arena s12_arena{ws.work_slab, ws.work_slab_bytes, 0u};
    uint64_t* work_bres = s12_arena.alloc_array<uint64_t>(static_cast<size_t>(ws.q_cap) * bwords_max + 8u);
    if (!work_bres) return WirehairV3_BufferTooSmall;
    const size_t after_work_bres = s12_arena.used;

    if (u_cnt > 0u && q_cnt > 0u) {
        const size_t col_u64_stride = static_cast<size_t>((p.n_b + 7u) & ~7u);
        const size_t avail_after    = (ws.work_slab_bytes > after_work_bres) ? (ws.work_slab_bytes - after_work_bres) : 0u;
        const size_t max_u64_slabs  = avail_after / (col_u64_stride * sizeof(uint64_t));

        if (exec.parallel_for != nullptr && req_w > 1u && bwords > 1u && max_u64_slabs >= 2u && ws.p0_count >= 4096u) {
            uint32_t W_s12 = (req_w < 64u) ? req_w : 64u;
            if (W_s12 > bwords) W_s12 = bwords;
            if (W_s12 > static_cast<uint32_t>(max_u64_slabs)) W_s12 = static_cast<uint32_t>(max_u64_slabs);
            uint64_t* slab_u64_base = s12_arena.alloc_array<uint64_t>(static_cast<size_t>(W_s12) * col_u64_stride);
            if (slab_u64_base != nullptr) {
                Wh3S12WordMtCtx<ColIdx, IsRing> wctx{
                    &ws, slab_u64_base, col_u64_stride, work_bres,
                    p.n_b, u_cnt, q_cnt, bwords, W_s12
                };
                exec.parallel_for(exec.exec_ctx, W_s12, wh3_s12_word_mt_worker<ColIdx, IsRing>, &wctx);
            }
        } else {
            uint8_t* slab_buf = s12_arena.alloc_array<uint8_t>(static_cast<size_t>(p.n_b) * 64u);
            if (!slab_buf) return WirehairV3_BufferTooSmall;
            for (uint32_t s = 0u; s < num_slabs; ++s) {
                std::memset(slab_buf, 0, static_cast<size_t>(p.n_b) * 64u);
                const uint32_t w_off = s * 8u;
                const uint32_t w_cnt = (w_off + 8u <= bwords) ? 8u : (bwords - w_off);
                const uint32_t j_beg = s * 512u;
                const uint32_t j_end = (j_beg + 512u <= u_cnt) ? (j_beg + 512u) : u_cnt;
                for (uint32_t j = j_beg; j < j_end; ++j) {
                    const uint32_t loc = j - j_beg;
                    reinterpret_cast<uint64_t*>(slab_buf + static_cast<size_t>(ws.inact_cols[j]) * 64u)[loc >> 6] =
                        (1ULL << (loc & 63u));
                }
                const ColIdx* pe_ptr = ws.edge_list_col;
                const ColIdx* re_ptr = ws.edge_list_col + ws.res_edges_off;
                if constexpr (sizeof(ColIdx) == 2u) {
                    ker.propagate_peel_64b_u16(
                        slab_buf,
                        reinterpret_cast<const uint16_t*>(ws.piv_col),
                        ws.peel_deg,
                        reinterpret_cast<const uint16_t*>(pe_ptr),
                        ws.has_dep_bits,
                        0u, ws.p0_count,
                        ws.res_deg,
                        reinterpret_cast<const uint16_t*>(re_ptr),
                        q_cnt, work_bres, bwords, w_off, w_cnt);
                } else {
                    ker.propagate_peel_64b_u32(
                        slab_buf,
                        reinterpret_cast<const uint32_t*>(ws.piv_col),
                        ws.peel_deg,
                        reinterpret_cast<const uint32_t*>(pe_ptr),
                        ws.has_dep_bits,
                        0u, ws.p0_count,
                        ws.res_deg,
                        reinterpret_cast<const uint32_t*>(re_ptr),
                        q_cnt, work_bres, bwords, w_off, w_cnt);
                }
            }
        }
    }

    // 3b. Linear-tape scalar tag propagation + k = 6 M4RI Panel Elimination + Packed Upper-Triangular bres_echelon!
    Wh3Arena tmp3{ws.work_slab, ws.work_slab_bytes, after_work_bres};
    uint64_t* r_tag      = tmp3.alloc_array<uint64_t>(q_cnt + 8u);
    uint32_t* first_word = tmp3.alloc_array<uint32_t>(q_cnt + 8u);
    uint32_t* last_word  = tmp3.alloc_array<uint32_t>(q_cnt + 8u);
    uint32_t* lu_perm    = tmp3.alloc_array<uint32_t>(q_cnt + 8u);
    uint32_t* m4ri_ops   = tmp3.alloc_array<uint32_t>(q_cnt + 8u);
    uint64_t* T_bres     = tmp3.alloc_array<uint64_t>(64u * static_cast<size_t>(bwords_max + 1u));
    uint64_t* T_tag      = tmp3.alloc_array<uint64_t>(64u);
    uint32_t* T_lw       = tmp3.alloc_array<uint32_t>(64u);
    uint64_t* inact_tag  = tmp3.alloc_array<uint64_t>(u_cnt + 8u);
    uint64_t* inact_free = tmp3.alloc_array<uint64_t>(u_cnt + 8u);
    uint64_t* bkt_tag    = tmp3.alloc_array<uint64_t>(WH3_SKETCH_BKTS);
    uint64_t* bkt_free   = tmp3.alloc_array<uint64_t>(WH3_SKETCH_BKTS);
    if (!r_tag || !first_word || !last_word || !lu_perm || !m4ri_ops || !T_bres || !T_tag || !T_lw ||
        !inact_tag || !inact_free || !bkt_tag || !bkt_free) {
        return WirehairV3_BufferTooSmall;
    }

    std::memset(ws.total_tag, 0, static_cast<size_t>(p.n_b) * sizeof(uint64_t));
    {
        const ColIdx* ep = ws.edge_list_col;
        for (uint32_t t = 0; t < ws.p0_count; ++t) {
            if (t + 24u < ws.p0_count) {
                __builtin_prefetch(ws.total_tag + ws.piv_col[t + 24u], 1, 1);
                const uint32_t r24 = ws.piv_row[t + 24u];
                if (r24 < n_rx) __builtin_prefetch(ws.row_init_tag + r24, 0, 1);
            }
            const uint32_t r = ws.piv_row[t];
            const uint32_t d = ws.peel_deg[t];
            uint64_t acc = (r < n_rx) ? ws.row_init_tag[r] : 0ULL;
            for (uint32_t i = 0u; i < d; ++i) {
                __builtin_prefetch(ws.total_tag + ep[i + 36u], 0, 1);
                acc ^= ws.total_tag[ep[i]];
            }
            ep += d;
            ws.total_tag[ws.piv_col[t]] = acc;
        }
        const ColIdx* rp = ws.edge_list_col + ws.res_edges_off;
        for (uint32_t k = 0; k < q_cnt; ++k) {
            const uint32_t r = ws.res_rows[k];
            const uint32_t d = ws.res_deg[k];
            uint64_t acc = (r < n_rx) ? ws.row_init_tag[r] : 0ULL;
            for (uint32_t i = 0u; i < d; ++i) {
                acc ^= ws.total_tag[rp[i]];
            }
            rp += d;
            r_tag[k]   = acc;
            lu_perm[k] = k;

            const uint64_t* rw = work_bres + static_cast<size_t>(k) * bwords;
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
    }

    uint32_t rank      = 0u;
    uint32_t tape_pos  = 0u;
    uint32_t bres_used = 0u;
    uint32_t d_def     = 0u;
    for (uint32_t j = 0; j < u_cnt; ++j) ws.inact_piv_row[j] = -1;

    uint32_t col = 0u;
    while (col < u_cnt && rank < q_cnt) {
        const uint32_t w     = col >> 6;
        const uint32_t w_end = ((w + 1u) << 6) < u_cnt ? ((w + 1u) << 6) : u_cnt;

        uint32_t bk = 0u;
        uint32_t pcols[6];
        uint32_t pbits[6];
        uint32_t piv_phys[6];
        uint32_t intra_src[36];
        uint32_t intra_dst[36];
        uint32_t n_ip = 0u;

        while (bk < 6u && col < w_end && (rank + bk) < q_cnt) {
            const uint32_t c_bit = col & 63u;
            int32_t  best_idx  = -1;
            uint32_t best_span = UINT32_MAX;
            uint32_t found_cnt = 0u;

            for (uint32_t idx = rank + bk; idx < q_cnt; ++idx) {
                const uint32_t r = lu_perm[idx];
                if (w < first_word[r] || w >= last_word[r]) continue;
                const uint64_t rw_w = work_bres[static_cast<size_t>(r) * bwords + w];
                uint64_t mod_w = rw_w;
                for (uint32_t a = 0u; a < bk; ++a) {
                    if ((rw_w >> pbits[a]) & 1ULL) {
                        mod_w ^= work_bres[static_cast<size_t>(piv_phys[a]) * bwords + w];
                    }
                }
                if ((mod_w >> c_bit) & 1ULL) {
                    const uint32_t sp = last_word[r] - w;
                    if (sp < best_span) {
                        best_span = sp;
                        best_idx  = static_cast<int32_t>(idx);
                        if (sp <= 1u) break;
                    }
                    if (++found_cnt >= 8u) break;
                }
            }

            if (best_idx < 0) {
                if (d_def >= WH3_MAX_DEFIC) return WirehairV3_NeedMore;
                ws.free_inact_cols[d_def++] = col;
                ++col;
                continue;
            }

            const uint32_t uidx = static_cast<uint32_t>(best_idx);
            if (uidx != rank + bk) {
                const uint32_t tpr   = lu_perm[rank + bk];
                lu_perm[rank + bk]   = lu_perm[uidx];
                lu_perm[uidx]        = tpr;
            }
            const uint32_t pr_new = lu_perm[rank + bk];
            uint64_t* new_row = work_bres + static_cast<size_t>(pr_new) * bwords;
            const uint64_t orig_new_w = new_row[w];

            // Step A: Eliminate pbits[0..bk-1] from pr_new
            for (uint32_t a = 0u; a < bk; ++a) {
                if ((orig_new_w >> pbits[a]) & 1ULL) {
                    const uint32_t pa    = piv_phys[a];
                    const uint32_t pa_lw = last_word[pa];
                    intra_src[n_ip] = pa;
                    intra_dst[n_ip] = pr_new;
                    ++n_ip;
                    r_tag[pr_new] ^= r_tag[pa];
                    if (pa_lw > w) {
                        ker.xor_buf(reinterpret_cast<uint8_t*>(new_row + w),
                                    reinterpret_cast<const uint8_t*>(work_bres + static_cast<size_t>(pa) * bwords + w),
                                    static_cast<size_t>(pa_lw - w) * sizeof(uint64_t));
                        if (pa_lw > last_word[pr_new]) last_word[pr_new] = pa_lw;
                    }
                }
            }
            while (last_word[pr_new] > w + 1u && new_row[last_word[pr_new] - 1u] == 0ULL) {
                --last_word[pr_new];
            }
            first_word[pr_new] = w;

            // Step B: Eliminate c_bit from earlier panel pivots piv_phys[0..bk-1] so panel forms I_{bk+1}!
            const uint32_t new_lw = last_word[pr_new];
            for (uint32_t a = 0u; a < bk; ++a) {
                const uint32_t pa = piv_phys[a];
                uint64_t* pa_row  = work_bres + static_cast<size_t>(pa) * bwords;
                if ((pa_row[w] >> c_bit) & 1ULL) {
                    intra_src[n_ip] = pr_new;
                    intra_dst[n_ip] = pa;
                    ++n_ip;
                    r_tag[pa] ^= r_tag[pr_new];
                    ker.xor_buf(reinterpret_cast<uint8_t*>(pa_row + w),
                                reinterpret_cast<const uint8_t*>(new_row + w),
                                static_cast<size_t>(new_lw - w) * sizeof(uint64_t));
                    if (new_lw > last_word[pa]) last_word[pa] = new_lw;
                    while (last_word[pa] > w + 1u && pa_row[last_word[pa] - 1u] == 0ULL) {
                        --last_word[pa];
                    }
                }
            }

            pcols[bk]    = col;
            pbits[bk]    = c_bit;
            piv_phys[bk] = pr_new;
            ws.inact_piv_row[col] = static_cast<int32_t>(rank + bk);
            ++bk;
            ++col;
        }

        if (bk == 0u) continue;

        // Pack the `bk` finalized echelon rows into compact upper-triangular `ws.bres_echelon`!
        uint32_t max_panel_lw = w + 1u;
        for (uint32_t a = 0u; a < bk; ++a) {
            const uint32_t er = rank + a;
            const uint32_t pa = piv_phys[a];
            const uint32_t lw = last_word[pa];
            if (lw > max_panel_lw) max_panel_lw = lw;
            const uint32_t wlen = lw - w;
            if (bres_used + wlen > ws.bres_cap_words) return WirehairV3_BufferTooSmall;
            ws.bres_row_off[er]     = bres_used;
            ws.bres_row_w0[er]      = static_cast<uint16_t>(w);
            ws.bres_row_wlen[er]    = static_cast<uint16_t>(wlen);
            ws.echelon_phys_row[er] = pa;
            ws.echelon_piv_col[er]  = pcols[a];
            std::memcpy(ws.bres_echelon + bres_used,
                        work_bres + static_cast<size_t>(pa) * bwords + w,
                        static_cast<size_t>(wlen) * sizeof(uint64_t));
            bres_used += wlen;
        }

        // Emit panel header + intra-panel ops + pivot physical indices into compact `ws.lu_tape`
        if (tape_pos + 2u + 2u * n_ip + bk > p.max_lu_ops) return WirehairV3_NeedMore;
        ws.lu_tape[tape_pos++] = (bk & 0xFFu) | (n_ip << 8);
        const uint32_t tp_ntgt = tape_pos++;
        for (uint32_t i = 0u; i < n_ip; ++i) {
            ws.lu_tape[tape_pos++] = intra_src[i];
            ws.lu_tape[tape_pos++] = intra_dst[i];
        }
        for (uint32_t a = 0u; a < bk; ++a) {
            ws.lu_tape[tape_pos++] = piv_phys[a];
        }

        uint32_t n_tgt = 0u;
        if (rank + bk < q_cnt) {
            const uint32_t p_stride = max_panel_lw - w;
            if (bk == 1u) {
                const uint32_t p0_r  = piv_phys[0];
                const uint64_t* p0_w = work_bres + static_cast<size_t>(p0_r) * bwords + w;
                const uint64_t p0_tg = r_tag[p0_r];
                const uint32_t p0_lw = last_word[p0_r];
                const uint64_t bit0  = 1ULL << pbits[0];
                for (uint32_t idx = rank + 1u; idx < q_cnt; ++idx) {
                    const uint32_t r = lu_perm[idx];
                    if (w < first_word[r] || w >= last_word[r]) continue;
                    const uint64_t* rrow = work_bres + static_cast<size_t>(r) * bwords;
                    if ((rrow[w] & bit0) != 0ULL) {
                        if (tape_pos >= p.max_lu_ops) return WirehairV3_NeedMore;
                        const uint32_t op = (r << 6) | 1u;
                        ws.lu_tape[tape_pos++] = op;
                        m4ri_ops[n_tgt++]      = op;
                        r_tag[r] ^= p0_tg;
                        if (p0_lw > last_word[r]) last_word[r] = p0_lw;
                    }
                }
                if (n_tgt > 0u) {
                    ker.exec_m4ri_targets(
                        reinterpret_cast<uint8_t*>(work_bres + w),
                        static_cast<size_t>(bwords) * sizeof(uint64_t),
                        reinterpret_cast<const uint8_t*>(p0_w),
                        0u, m4ri_ops, n_tgt,
                        static_cast<size_t>(p0_lw - w) * sizeof(uint64_t), true);
                    for (uint32_t i = 0u; i < n_tgt; ++i) {
                        const uint32_t r = m4ri_ops[i] >> 6;
                        const uint64_t* rrow = work_bres + static_cast<size_t>(r) * bwords;
                        while (first_word[r] < last_word[r] && rrow[first_word[r]] == 0ULL) {
                            ++first_word[r];
                        }
                    }
                }
            } else {
                // Build 2^bk <= 64 Gray-code table in L1D!
                const uint32_t tsz = 1u << bk;
                uint32_t prev_mask = 0u;
                for (uint32_t g = 1u; g < tsz; ++g) {
                    const uint32_t mask = g ^ (g >> 1);
                    const uint32_t bit  = wh3_ctz32(mask ^ prev_mask);
                    const uint32_t pa   = piv_phys[bit];
                    const uint64_t* pa_w = work_bres + static_cast<size_t>(pa) * bwords + w;
                    uint64_t* td = T_bres + static_cast<size_t>(mask) * p_stride;
                    if (prev_mask == 0u) {
                        std::memset(td, 0, static_cast<size_t>(p_stride) * sizeof(uint64_t));
                        std::memcpy(td, pa_w, static_cast<size_t>(last_word[pa] - w) * sizeof(uint64_t));
                        T_tag[mask] = r_tag[pa];
                    } else {
                        const uint64_t* ts = T_bres + static_cast<size_t>(prev_mask) * p_stride;
                        std::memcpy(td, ts, static_cast<size_t>(p_stride) * sizeof(uint64_t));
                        ker.xor_buf(reinterpret_cast<uint8_t*>(td),
                                    reinterpret_cast<const uint8_t*>(pa_w),
                                    static_cast<size_t>(last_word[pa] - w) * sizeof(uint64_t));
                        T_tag[mask] = T_tag[prev_mask] ^ r_tag[pa];
                    }
                    uint32_t mlw = max_panel_lw;
                    while (mlw > w && td[mlw - 1u - w] == 0ULL) --mlw;
                    T_lw[mask] = mlw;
                    prev_mask  = mask;
                }

                const bool contig_bits = ((pbits[bk - 1u] - pbits[0]) == (bk - 1u));
                const uint32_t shift0  = pbits[0];
                const uint64_t bmask   = (1ULL << bk) - 1ULL;

                for (uint32_t idx = rank + bk; idx < q_cnt; ++idx) {
                    const uint32_t r = lu_perm[idx];
                    if (w < first_word[r] || w >= last_word[r]) continue;
                    const uint64_t* rrow = work_bres + static_cast<size_t>(r) * bwords;
                    const uint64_t rw_w = rrow[w];
                    uint32_t mask = 0u;
                    if (contig_bits) {
                        mask = static_cast<uint32_t>((rw_w >> shift0) & bmask);
                    } else {
                        for (uint32_t a = 0u; a < bk; ++a) {
                            mask |= static_cast<uint32_t>((rw_w >> pbits[a]) & 1ULL) << a;
                        }
                    }
                    if (mask == 0u) continue;
                    if (tape_pos >= p.max_lu_ops) return WirehairV3_NeedMore;
                    const uint32_t op = (r << 6) | mask;
                    ws.lu_tape[tape_pos++] = op;
                    m4ri_ops[n_tgt++]      = op;
                    r_tag[r] ^= T_tag[mask];
                    const uint32_t tlw = T_lw[mask];
                    if (tlw > last_word[r]) last_word[r] = tlw;
                }
                if (n_tgt > 0u && p_stride > 0u) {
                    ker.exec_m4ri_targets(
                        reinterpret_cast<uint8_t*>(work_bres + w),
                        static_cast<size_t>(bwords) * sizeof(uint64_t),
                        reinterpret_cast<const uint8_t*>(T_bres),
                        static_cast<size_t>(p_stride) * sizeof(uint64_t),
                        m4ri_ops, n_tgt,
                        static_cast<size_t>(p_stride) * sizeof(uint64_t), false);
                    for (uint32_t i = 0u; i < n_tgt; ++i) {
                        const uint32_t r = m4ri_ops[i] >> 6;
                        const uint64_t* rrow = work_bres + static_cast<size_t>(r) * bwords;
                        while (first_word[r] < last_word[r] && rrow[first_word[r]] == 0ULL) {
                            ++first_word[r];
                        }
                    }
                }
            }
        }
        ws.lu_tape[tp_ntgt] = n_tgt;
        rank += bk;
    }

    for (uint32_t c_rem = col; c_rem < u_cnt; ++c_rem) {
        if (ws.inact_piv_row[c_rem] < 0) {
            if (d_def >= WH3_MAX_DEFIC) return WirehairV3_NeedMore;
            ws.free_inact_cols[d_def++] = c_rem;
        }
    }

    ws.rank_count     = rank;
    ws.lu_tape_len    = tape_pos;
    ws.d_defic        = d_def;
    ws.left_row_count = q_cnt - rank;
    if (ws.left_row_count > p.max_left_rows) ws.left_row_count = p.max_left_rows;
    for (uint32_t m = 0; m < ws.left_row_count; ++m) {
        ws.left_res_rows[m] = lu_perm[rank + m];
    }

    // 3c. Bottom-Up Back-Substitution on Packed Upper-Triangular `ws.bres_echelon` to get (inact_tag, inact_free)
    std::memset(inact_tag,  0, static_cast<size_t>(u_cnt) * sizeof(uint64_t));
    std::memset(inact_free, 0, static_cast<size_t>(u_cnt) * sizeof(uint64_t));

    for (uint32_t a = 0; a < d_def; ++a) {
        inact_free[ws.free_inact_cols[a]] = (1ULL << a);
    }
    for (int32_t j = static_cast<int32_t>(u_cnt) - 1; j >= 0; --j) {
        const int32_t er = ws.inact_piv_row[j];
        if (er < 0) continue;
        uint64_t tg = r_tag[ws.echelon_phys_row[er]];
        uint64_t fr = 0ULL;
        const uint64_t* rw   = ws.bres_echelon + ws.bres_row_off[er];
        const uint32_t  w0   = ws.bres_row_w0[er];
        const uint32_t  wlen = ws.bres_row_wlen[er];
        const uint32_t  uj   = static_cast<uint32_t>(j);
        const uint64_t  mask = ((uj & 63u) == 63u) ? 0ULL : (rw[0] & (~0ULL << ((uj & 63u) + 1u)));
        for (uint32_t kw = 0u; kw < wlen; ++kw) {
            uint64_t word = (kw == 0u) ? mask : rw[kw];
            const uint32_t base_c = (w0 + kw) << 6;
            while (word != 0ULL) {
                const uint32_t col2 = base_c + wh3_ctz64(word);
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

    // 3d. Pre-compile sparse M4RI Back-Substitution tape onto `ws.lu_tape[ws.lu_tape_len .. ws.bsub_tape_end]`
    //     so Stage 2 never rescans `u_count x bres_words` across 22 strips (-105 ms at 1M on 1T & 63T!)
    ws.bsub_tape_end = 0u;
    if (u_cnt > 0u) {
        uint32_t btp    = ws.lu_tape_len;
        uint32_t er_lim = ws.rank_count;
        bool     b_ok   = true;
        for (uint32_t w_idx = ws.bres_words; w_idx > 0u && b_ok; --w_idx) {
            const uint32_t w     = w_idx - 1u;
            const uint32_t w_beg = w << 6;
            const uint32_t w_end = (w_beg + 64u < u_cnt) ? (w_beg + 64u) : u_cnt;
            uint32_t c_hi = w_end;
            while (c_hi > w_beg) {
                const uint32_t c_lo  = (c_hi - w_beg > 6u) ? (c_hi - 6u) : w_beg;
                const uint32_t width = c_hi - c_lo;
                if (btp + 2u + width > p.max_lu_ops) { b_ok = false; break; }
                ws.lu_tape[btp++] = c_lo | (width << 24);
                const uint32_t tp_nb = btp++;
                for (uint32_t j_rem = c_hi; j_rem > c_lo; --j_rem) {
                    const uint32_t uj = j_rem - 1u;
                    const int32_t  er = ws.inact_piv_row[uj];
                    if (er < 0) {
                        ws.lu_tape[btp++] = UINT32_MAX;
                    } else {
                        const uint64_t rw0 = ws.bres_echelon[ws.bres_row_off[er]];
                        uint32_t imask = 0u;
                        for (uint32_t col2 = uj + 1u; col2 < c_hi; ++col2) {
                            if ((rw0 >> (col2 & 63u)) & 1ULL) imask |= (1u << (col2 - c_lo));
                        }
                        ws.lu_tape[btp++] = (ws.echelon_phys_row[er] << 6) | imask;
                    }
                }
                while (er_lim > 0u && ws.echelon_piv_col[er_lim - 1u] >= c_lo) --er_lim;
                uint32_t nb = 0u;
                if (er_lim > 0u) {
                    const uint32_t shift0 = c_lo & 63u;
                    const uint64_t bmask  = (1ULL << width) - 1ULL;
                    for (uint32_t er = 0u; er < er_lim; ++er) {
                        const uint32_t rw_w0 = ws.bres_row_w0[er];
                        if (w < rw_w0 || w >= rw_w0 + ws.bres_row_wlen[er]) continue;
                        const uint64_t rw_w = ws.bres_echelon[ws.bres_row_off[er] + (w - rw_w0)];
                        const uint32_t mask = static_cast<uint32_t>((rw_w >> shift0) & bmask);
                        if (mask != 0u) {
                            if (btp >= p.max_lu_ops) { b_ok = false; break; }
                            ws.lu_tape[btp++] = (ws.echelon_phys_row[er] << 6) | mask;
                            ++nb;
                        }
                    }
                }
                if (!b_ok) break;
                ws.lu_tape[tp_nb] = nb;
                c_hi = c_lo;
            }
        }
        if (b_ok) ws.bsub_tape_end = btp;
    }

    // Propagate homogeneous (delta_tag, inact_free) forward via linear packed peel_edges (0 piv_row/row_init_tag reads!)
    std::memset(ws.total_free, 0, static_cast<size_t>(p.n_b) * sizeof(uint64_t));
    {
        const size_t before_delta = tmp3.used;
        uint64_t* delta_tag = tmp3.alloc_array<uint64_t>(p.n_b);
        if (!delta_tag) return WirehairV3_BufferTooSmall;
        std::memset(delta_tag, 0, static_cast<size_t>(p.n_b) * sizeof(uint64_t));
        for (uint32_t j = 0; j < u_cnt; ++j) {
            const uint32_t c = ws.inact_cols[j];
            delta_tag[c]     = inact_tag[j];
            ws.total_free[c] = inact_free[j];
        }
        const ColIdx* ep = ws.edge_list_col;
        if (d_def == 0u) {
            for (uint32_t t = 0; t < ws.p0_count; ++t) {
                const uint32_t d = ws.peel_deg[t];
                if (((ws.has_dep_bits[t >> 6] >> (t & 63u)) & 1ULL) == 0ULL) {
                    ep += d;
                    continue;
                }
                if (t + 24u < ws.p0_count) __builtin_prefetch(delta_tag + ws.piv_col[t + 24u], 1, 1);
                uint64_t dt = 0ULL;
                for (uint32_t i = 0u; i < d; ++i) {
                    __builtin_prefetch(delta_tag + ep[i + 36u], 0, 1);
                    dt ^= delta_tag[ep[i]];
                }
                ep += d;
                delta_tag[ws.piv_col[t]] = dt;
            }
        } else {
            for (uint32_t t = 0; t < ws.p0_count; ++t) {
                const uint32_t d = ws.peel_deg[t];
                if (((ws.has_dep_bits[t >> 6] >> (t & 63u)) & 1ULL) == 0ULL) {
                    ep += d;
                    continue;
                }
                if (t + 24u < ws.p0_count) __builtin_prefetch(delta_tag + ws.piv_col[t + 24u], 1, 1);
                uint64_t dt = 0ULL, fr = 0ULL;
                for (uint32_t i = 0u; i < d; ++i) {
                    __builtin_prefetch(delta_tag + ep[i + 36u], 0, 1);
                    __builtin_prefetch(ws.total_free + ep[i + 36u], 0, 1);
                    const uint32_t c = ep[i];
                    dt ^= delta_tag[c];
                    fr ^= ws.total_free[c];
                }
                ep += d;
                const uint32_t pcol = ws.piv_col[t];
                delta_tag[pcol]     = dt;
                ws.total_free[pcol] = fr;
            }
        }
        ker.xor_buf(reinterpret_cast<uint8_t*>(ws.total_tag),
                    reinterpret_cast<const uint8_t*>(delta_tag),
                    static_cast<size_t>(p.n_b) * sizeof(uint64_t));
        tmp3.used = before_delta;
    }

    // 4. Form & Certified-Invert the (64 + d_def) Closure Pencil (C_0 + theta * C_1) V = RHS!
    //    V[0..11] = L_0, V[12..63] = Z, V[64..63+d_def] = X_free
    std::memset(bkt_tag,  0, WH3_SKETCH_BKTS * sizeof(uint64_t));
    std::memset(bkt_free, 0, WH3_SKETCH_BKTS * sizeof(uint64_t));
    if (exec.parallel_for != nullptr && req_w > 1u && p.n_b >= 16384u) {
        const uint32_t W_sk = (req_w < 16u) ? req_w : 16u;
        const size_t before_sk = tmp3.used;
        uint64_t* bkt_slices = tmp3.alloc_array<uint64_t>(static_cast<size_t>(W_sk) * 2u * WH3_SKETCH_BKTS);
        if (bkt_slices != nullptr) {
            Wh3S1SketchTagsMtCtx sk_ctx{&ker, bkt_slices, ws.total_tag, ws.total_free, p.n_b, code.sketch_key, d_def > 0u, W_sk};
            exec.parallel_for(exec.exec_ctx, W_sk, wh3_s1_sketch_tags_worker, &sk_ctx);
            for (uint32_t w = 0u; w < W_sk; ++w) {
                const uint64_t* stg = bkt_slices + static_cast<size_t>(w) * 2u * WH3_SKETCH_BKTS;
                const uint64_t* sfr = stg + WH3_SKETCH_BKTS;
                ker.xor_buf(reinterpret_cast<uint8_t*>(bkt_tag), reinterpret_cast<const uint8_t*>(stg), WH3_SKETCH_BKTS * sizeof(uint64_t));
                if (d_def > 0u) {
                    ker.xor_buf(reinterpret_cast<uint8_t*>(bkt_free), reinterpret_cast<const uint8_t*>(sfr), WH3_SKETCH_BKTS * sizeof(uint64_t));
                }
            }
            tmp3.used = before_sk;
        } else {
            ker.accum_sketch8_tags(bkt_tag, bkt_free, ws.total_tag, ws.total_free, 0u, p.n_b, code.sketch_key, d_def > 0u);
        }
    } else {
        ker.accum_sketch8_tags(bkt_tag, bkt_free, ws.total_tag, ws.total_free, 0u, p.n_b, code.sketch_key, d_def > 0u);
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
// Stage 2: Compiled Super-Strip Payload Execution (In-Place Encoder & Shared-Strip 63T Decoder!)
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
inline Wh3RxStripView wh3_make_rx_strip_view(
    const Wh3StripExecCtx<ColIdx, IsRing>& ctx,
    size_t byte_off) noexcept
{
    Wh3RxStripView v{};
    v.block_stride = ctx.block_bytes;
    v.n_rx         = ctx.n_rx;
    if (!ctx.is_decoder) {
        const Wh3EncoderBase* enc = ctx.enc_base;
        const uint8_t* base = (enc->owned_msg != nullptr) ? enc->owned_msg : enc->borrowed_msg;
        v.rx_slots  = nullptr;
        v.main_base = base + byte_off;
        if (enc->final_block_bytes < enc->block_bytes && enc->owned_msg == nullptr) {
            v.alt_base = ctx.enc_pad_last + byte_off;
            v.k_split  = enc->K - 1u;
        } else {
            v.alt_base = base + static_cast<size_t>(enc->K - 1u) * ctx.block_bytes + byte_off;
            v.k_split  = enc->K;
        }
    } else {
        const Wh3DecoderBase* dec = ctx.dec_base;
        v.rx_slots  = dec->rx_slots;
        v.main_base = dec->output_blocks + byte_off;
        v.alt_base  = (dec->extra_blocks != nullptr) ? (dec->extra_blocks + byte_off) : nullptr;
        v.k_split   = dec->K;
    }
    return v;
}

template <typename ColIdx, bool IsRing>
inline void wh3_stage2_lu_and_bsub(
    const Wh3SolveWorkspace<ColIdx, IsRing>& ws,
    const Wh3KernelTable& ker,
    uint8_t* col_base,
    size_t col_stride,
    uint8_t* strip_res,
    uint8_t* gray_tab,
    size_t sc,
    size_t strip_len) noexcept
{
    uint32_t tp = 0u;
    while (tp < ws.lu_tape_len) {
        const uint32_t hdr   = ws.lu_tape[tp++];
        const uint32_t bk    = hdr & 0xFFu;
        const uint32_t n_ip  = hdr >> 8;
        const uint32_t n_tgt = ws.lu_tape[tp++];
        for (uint32_t i = 0u; i < n_ip; ++i) {
            const uint32_t src = ws.lu_tape[tp++];
            const uint32_t dst = ws.lu_tape[tp++];
            ker.xor_buf(strip_res + static_cast<size_t>(dst) * sc,
                        strip_res + static_cast<size_t>(src) * sc,
                        strip_len);
        }
        const uint32_t* pivs = ws.lu_tape + tp;
        tp += bk;
        if (n_tgt == 0u) continue;
        if (bk == 1u) {
            const uint8_t* p0_ptr = strip_res + static_cast<size_t>(pivs[0]) * sc;
            ker.exec_m4ri_targets(strip_res, sc, p0_ptr, sc, ws.lu_tape + tp, n_tgt, strip_len, true);
            tp += n_tgt;
        } else {
            const uint32_t tsz = 1u << bk;
            uint32_t prev_mask = 0u;
            for (uint32_t g = 1u; g < tsz; ++g) {
                const uint32_t mask  = g ^ (g >> 1);
                const uint32_t bit   = wh3_ctz32(mask ^ prev_mask);
                uint8_t*       g_dst = gray_tab + static_cast<size_t>(mask) * sc;
                const uint8_t* p_src = strip_res + static_cast<size_t>(pivs[bit]) * sc;
                if (prev_mask == 0u) {
                    std::memcpy(g_dst, p_src, strip_len);
                } else {
                    const uint8_t* pair[2] = {gray_tab + static_cast<size_t>(prev_mask) * sc, p_src};
                    ker.xor_assign_multi(g_dst, pair, 2u, strip_len);
                }
                prev_mask = mask;
            }
            ker.exec_m4ri_targets(strip_res, sc, gray_tab, sc, ws.lu_tape + tp, n_tgt, strip_len, false);
            tp += n_tgt;
        }
    }

    if (ws.bsub_tape_end > ws.lu_tape_len) {
        uint32_t btp = ws.lu_tape_len;
        while (btp < ws.bsub_tape_end) {
            const uint32_t hdr   = ws.lu_tape[btp++];
            const uint32_t c_lo  = hdr & 0x00FFFFFFu;
            const uint32_t width = hdr >> 24;
            const uint32_t nb    = ws.lu_tape[btp++];
            for (uint32_t k = 0u; k < width; ++k) {
                const uint32_t uj  = c_lo + width - 1u - k;
                const uint32_t iw  = ws.lu_tape[btp++];
                uint8_t* dst_inact = col_base + static_cast<size_t>(ws.inact_cols[uj]) * col_stride;
                if (iw == UINT32_MAX) {
                    std::memset(dst_inact, 0, strip_len);
                } else {
                    uint8_t* pr_buf = strip_res + static_cast<size_t>(iw >> 6) * sc;
                    uint32_t imask  = iw & 63u;
                    while (imask != 0u) {
                        const uint32_t b = wh3_ctz32(imask);
                        ker.xor_buf(pr_buf, col_base + static_cast<size_t>(ws.inact_cols[c_lo + b]) * col_stride, strip_len);
                        imask &= (imask - 1u);
                    }
                    std::memcpy(dst_inact, pr_buf, strip_len);
                }
            }
            if (nb > 0u) {
                if (width == 1u) {
                    const uint8_t* p0_ptr = col_base + static_cast<size_t>(ws.inact_cols[c_lo]) * col_stride;
                    ker.exec_m4ri_targets(strip_res, sc, p0_ptr, sc, ws.lu_tape + btp, nb, strip_len, true);
                } else {
                    const uint32_t tsz = 1u << width;
                    uint32_t prev_mask = 0u;
                    for (uint32_t g = 1u; g < tsz; ++g) {
                        const uint32_t mask  = g ^ (g >> 1);
                        const uint32_t bit   = wh3_ctz32(mask ^ prev_mask);
                        uint8_t*       g_dst = gray_tab + static_cast<size_t>(mask) * sc;
                        const uint8_t* p_src = col_base + static_cast<size_t>(ws.inact_cols[c_lo + bit]) * col_stride;
                        if (prev_mask == 0u) {
                            std::memcpy(g_dst, p_src, strip_len);
                        } else {
                            const uint8_t* pair[2] = {gray_tab + static_cast<size_t>(prev_mask) * sc, p_src};
                            ker.xor_assign_multi(g_dst, pair, 2u, strip_len);
                        }
                        prev_mask = mask;
                    }
                    ker.exec_m4ri_targets(strip_res, sc, gray_tab, sc, ws.lu_tape + btp, nb, strip_len, false);
                }
                btp += nb;
            }
        }
        return;
    }

    uint32_t bsub_ops[256];
    uint32_t er_lim = ws.rank_count;
    for (uint32_t w_idx = ws.bres_words; w_idx > 0u; --w_idx) {
        const uint32_t w     = w_idx - 1u;
        const uint32_t w_beg = w << 6;
        const uint32_t w_end = (w_beg + 64u < ws.u_count) ? (w_beg + 64u) : ws.u_count;
        uint32_t c_hi = w_end;
        while (c_hi > w_beg) {
            const uint32_t c_lo  = (c_hi - w_beg > 6u) ? (c_hi - 6u) : w_beg;
            const uint32_t width = c_hi - c_lo;
            for (uint32_t j_rem = c_hi; j_rem > c_lo; --j_rem) {
                const uint32_t uj  = j_rem - 1u;
                uint8_t* dst_inact = col_base + static_cast<size_t>(ws.inact_cols[uj]) * col_stride;
                const int32_t er   = ws.inact_piv_row[uj];
                if (er < 0) {
                    std::memset(dst_inact, 0, strip_len);
                } else {
                    uint8_t* pr_buf    = strip_res + static_cast<size_t>(ws.echelon_phys_row[er]) * sc;
                    const uint64_t rw0 = ws.bres_echelon[ws.bres_row_off[er]];
                    for (uint32_t col2 = uj + 1u; col2 < c_hi; ++col2) {
                        if ((rw0 >> (col2 & 63u)) & 1ULL) {
                            ker.xor_buf(pr_buf, col_base + static_cast<size_t>(ws.inact_cols[col2]) * col_stride, strip_len);
                        }
                    }
                    std::memcpy(dst_inact, pr_buf, strip_len);
                }
            }
            while (er_lim > 0u && ws.echelon_piv_col[er_lim - 1u] >= c_lo) --er_lim;
            if (er_lim > 0u) {
                const uint32_t shift0 = c_lo & 63u;
                if (width == 1u) {
                    const uint8_t* p0_ptr = col_base + static_cast<size_t>(ws.inact_cols[c_lo]) * col_stride;
                    uint32_t nb = 0u;
                    for (uint32_t er = 0u; er < er_lim; ++er) {
                        const uint32_t rw_w0 = ws.bres_row_w0[er];
                        if (w < rw_w0 || w >= rw_w0 + ws.bres_row_wlen[er]) continue;
                        const uint64_t rw_w = ws.bres_echelon[ws.bres_row_off[er] + (w - rw_w0)];
                        if ((rw_w >> shift0) & 1ULL) {
                            bsub_ops[nb++] = (ws.echelon_phys_row[er] << 6) | 1u;
                            if (nb == 256u) {
                                ker.exec_m4ri_targets(strip_res, sc, p0_ptr, sc, bsub_ops, nb, strip_len, true);
                                nb = 0u;
                            }
                        }
                    }
                    if (nb > 0u) ker.exec_m4ri_targets(strip_res, sc, p0_ptr, sc, bsub_ops, nb, strip_len, true);
                } else {
                    const uint32_t tsz = 1u << width;
                    uint32_t prev_mask = 0u;
                    for (uint32_t g = 1u; g < tsz; ++g) {
                        const uint32_t mask  = g ^ (g >> 1);
                        const uint32_t bit   = wh3_ctz32(mask ^ prev_mask);
                        uint8_t*       g_dst = gray_tab + static_cast<size_t>(mask) * sc;
                        const uint8_t* p_src = col_base + static_cast<size_t>(ws.inact_cols[c_lo + bit]) * col_stride;
                        if (prev_mask == 0u) {
                            std::memcpy(g_dst, p_src, strip_len);
                        } else {
                            const uint8_t* pair[2] = {gray_tab + static_cast<size_t>(prev_mask) * sc, p_src};
                            ker.xor_assign_multi(g_dst, pair, 2u, strip_len);
                        }
                        prev_mask = mask;
                    }
                    const uint64_t bmask = (1ULL << width) - 1ULL;
                    uint32_t nb = 0u;
                    for (uint32_t er = 0u; er < er_lim; ++er) {
                        const uint32_t rw_w0 = ws.bres_row_w0[er];
                        if (w < rw_w0 || w >= rw_w0 + ws.bres_row_wlen[er]) continue;
                        const uint64_t rw_w = ws.bres_echelon[ws.bres_row_off[er] + (w - rw_w0)];
                        const uint32_t mask = static_cast<uint32_t>((rw_w >> shift0) & bmask);
                        if (mask != 0u) {
                            bsub_ops[nb++] = (ws.echelon_phys_row[er] << 6) | mask;
                            if (nb == 256u) {
                                ker.exec_m4ri_targets(strip_res, sc, gray_tab, sc, bsub_ops, nb, strip_len, false);
                                nb = 0u;
                            }
                        }
                    }
                    if (nb > 0u) ker.exec_m4ri_targets(strip_res, sc, gray_tab, sc, bsub_ops, nb, strip_len, false);
                }
            }
            c_hi = c_lo;
        }
    }
}

template <typename ColIdx, bool IsRing>
inline void wh3_stage2_close_and_tag16k(
    const Wh3CodeStatic<ColIdx, IsRing>& code,
    const Wh3SolveWorkspace<ColIdx, IsRing>& ws,
    const Wh3KernelTable& ker,
    const uint8_t* strip_buckets,
    const uint8_t* strip_res,
    uint8_t* close_rhs_all,
    uint8_t* close_piv_rhs,
    uint8_t* close_vars,
    uint8_t* tag16x16,
    size_t sc,
    size_t strip_len,
    bool is_tail_strip) noexcept
{
    auto project_sketch_row = [&](const uint64_t proj_row[WH3_SKETCH_BANKS], uint8_t* out_row) noexcept {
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
        ker.xor_assign_multi(out_row, bptrs, m, strip_len);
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

    // Build 16 x 16 Nibble TagTable (16 KiB at 64B = 33% of 48 KiB L1D!)
    ker.build_tag64_table(tag16x16, close_vars, sc, strip_len);
}

template <typename ColIdx, bool IsRing>
void wh3_execute_one_strip(
    const Wh3StripExecCtx<ColIdx, IsRing>& ctx,
    uint8_t* worker_mem,
    size_t worker_mem_cap,
    bool use_in_place_enc,
    size_t byte_off,
    size_t strip_len,
    bool is_tail_strip) noexcept
{
    const auto& code = *ctx.code;
    const auto& ws   = *ctx.ws;
    const auto& ker  = *ctx.kernels;
    const Wh3SparseParams& p = code.p;
    const size_t sc  = ws.strip_cap;

    const size_t close_rhs_rows = WH3_CLOSURE_B0 + static_cast<size_t>(p.max_left_rows) + WH3_CLOSURE_H + 8u;
    Wh3Arena warena{worker_mem, worker_mem_cap, 0u};
    uint8_t* col_base   = nullptr;
    size_t   col_stride = 0u;
    if (!ctx.is_decoder && use_in_place_enc) {
        col_base   = ctx.enc_prepared_Y + byte_off;
        col_stride = ctx.block_bytes;
    } else {
        col_base   = warena.alloc_array<uint8_t>(static_cast<size_t>(p.n_b) * sc);
        col_stride = sc;
    }
    uint8_t* strip_res     = warena.alloc_array<uint8_t>(static_cast<size_t>(ws.q_cap) * sc);
    uint8_t* strip_buckets = warena.alloc_array<uint8_t>(static_cast<size_t>(WH3_SKETCH_BKTS) * sc);
    uint8_t* tag16x16      = warena.alloc_array<uint8_t>(16u * 16u * sc);
    uint8_t* close_rhs_all = warena.alloc_array<uint8_t>((close_rhs_rows + 256u + 64u) * sc);
    uint8_t* close_piv_rhs = close_rhs_all + close_rhs_rows * sc;
    uint8_t* close_vars    = close_piv_rhs + 128u * sc;
    uint8_t* gray_tab      = close_vars    + 128u * sc;

    const Wh3RxStripView rx_view = wh3_make_rx_strip_view(ctx, byte_off);
    const ColIdx* pe_ptr = ws.edge_list_col;
    const ColIdx* re_ptr = ws.edge_list_col + ws.res_edges_off;

    // 1. Forward Peel #1 -> col_base holds X_0
    for (uint32_t j = 0; j < ws.u_count; ++j) {
        std::memset(col_base + static_cast<size_t>(ws.inact_cols[j]) * col_stride, 0, strip_len);
    }
    if constexpr (sizeof(ColIdx) == 2u) {
        ker.exec_peel_stage2_u16(col_base, col_stride, rx_view, ws.piv_row,
            reinterpret_cast<const uint16_t*>(ws.piv_col), ws.peel_deg,
            reinterpret_cast<const uint16_t*>(pe_ptr), 0u, ws.p0_count, strip_len);
    } else {
        ker.exec_peel_stage2_u32(col_base, col_stride, rx_view, ws.piv_row,
            reinterpret_cast<const uint32_t*>(ws.piv_col), ws.peel_deg,
            reinterpret_cast<const uint32_t*>(pe_ptr), 0u, ws.p0_count, strip_len);
    }

    // 2. Form residual RHS strips, replay M4RI panel LU, and back-substitute inactive columns:
    if (ws.q_count > 0u) {
        if constexpr (sizeof(ColIdx) == 2u) {
            ker.exec_res_rhs_u16(strip_res, sc, col_base, col_stride, rx_view,
                ws.res_rows, ws.res_deg, reinterpret_cast<const uint16_t*>(re_ptr), ws.q_count, strip_len);
        } else {
            ker.exec_res_rhs_u32(strip_res, sc, col_base, col_stride, rx_view,
                ws.res_rows, ws.res_deg, reinterpret_cast<const uint32_t*>(re_ptr), ws.q_count, strip_len);
        }
    }
    if (ws.u_count > 0u) {
        // Zero-extra-RAM in-place Backward Homogeneous Undo + LU/BSub + Forward Homogeneous Redo (100% L3/DTLB-resident!):
        if constexpr (sizeof(ColIdx) == 2u) {
            ker.exec_peel_homog_u16(col_base, col_stride,
                reinterpret_cast<const uint16_t*>(ws.piv_col), ws.peel_deg,
                reinterpret_cast<const uint16_t*>(pe_ptr + ws.peel_edges_len), ws.has_dep_bits,
                0u, ws.p0_count, strip_len, true);
        } else {
            ker.exec_peel_homog_u32(col_base, col_stride,
                reinterpret_cast<const uint32_t*>(ws.piv_col), ws.peel_deg,
                reinterpret_cast<const uint32_t*>(pe_ptr + ws.peel_edges_len), ws.has_dep_bits,
                0u, ws.p0_count, strip_len, true);
        }
        wh3_stage2_lu_and_bsub(ws, ker, col_base, col_stride, strip_res, gray_tab, sc, strip_len);
        if constexpr (sizeof(ColIdx) == 2u) {
            ker.exec_peel_homog_u16(col_base, col_stride,
                reinterpret_cast<const uint16_t*>(ws.piv_col), ws.peel_deg,
                reinterpret_cast<const uint16_t*>(pe_ptr), ws.has_dep_bits,
                0u, ws.p0_count, strip_len, false);
        } else {
            ker.exec_peel_homog_u32(col_base, col_stride,
                reinterpret_cast<const uint32_t*>(ws.piv_col), ws.peel_deg,
                reinterpret_cast<const uint32_t*>(pe_ptr), ws.has_dep_bits,
                0u, ws.p0_count, strip_len, false);
        }
    }

    // 4 & 5. Hardware VPCLMUL Sketch8 + Closure + 16x16 Nibble TagTable + Finalize (4-ZMM unrolled at sc=256B!):
    const bool has_free = (ws.d_defic > 0u);
    std::memset(strip_buckets, 0, static_cast<size_t>(WH3_SKETCH_BKTS) * sc);
    ker.accum_sketch8_strip(strip_buckets, sc, col_base, col_stride, 0u, p.n_b, code.sketch_key, strip_len);
    wh3_stage2_close_and_tag16k(
        code, ws, ker, strip_buckets, strip_res, close_rhs_all, close_piv_rhs, close_vars, tag16x16,
        sc, strip_len, is_tail_strip);

    const uint8_t* x_free_base = close_vars + 64u * sc;
    if (!ctx.is_decoder) {
        uint8_t* enc_base_off = ctx.enc_prepared_Y + byte_off;
        ker.finalize_enc_cols(
            enc_base_off, ctx.block_bytes, col_base, col_stride,
            ws.total_tag, ws.total_free, 0u, p.n_b, code.mask_key,
            x_free_base, tag16x16, sc, strip_len, has_free);
        if (p.b_dummy > 0u) {
            ker.finalize_enc_cols(
                enc_base_off, ctx.block_bytes, nullptr, 0u,
                nullptr, nullptr, p.n_b, p.n_b + p.b_dummy, code.mask_key,
                x_free_base, tag16x16, sc, strip_len, false);
        }
    } else if (ws.e_missing > 0u) {
        uint8_t* out_base_off = ctx.dec_base->output_blocks + byte_off;
        if constexpr (sizeof(ColIdx) == 2u) {
            ker.finalize_dec_out_u16(
                out_base_off, ctx.block_bytes, col_base, col_stride,
                ws.miss_sys_ids, ws.miss_tap_off, reinterpret_cast<const uint16_t*>(ws.miss_tap_cols),
                ws.miss_fused_tag, ws.miss_fused_free, 0u, ws.e_missing,
                x_free_base, tag16x16, sc, strip_len, has_free);
        } else {
            ker.finalize_dec_out_u32(
                out_base_off, ctx.block_bytes, col_base, col_stride,
                ws.miss_sys_ids, ws.miss_tap_off, reinterpret_cast<const uint32_t*>(ws.miss_tap_cols),
                ws.miss_fused_tag, ws.miss_fused_free, 0u, ws.e_missing,
                x_free_base, tag16x16, sc, strip_len, has_free);
        }
    }
}

template <typename ColIdx, bool IsRing>
void wh3_enc_strip_worker_entry(void* vctx, uint32_t worker_id) noexcept {
    auto* ctx = static_cast<Wh3StripExecCtx<ColIdx, IsRing>*>(vctx);
    const auto& p  = ctx->code->p;
    const auto& ws = *ctx->ws;
    const size_t sc = ws.strip_cap;
    const size_t std_total_bytes = static_cast<size_t>(ctx->num_u64_lanes) * 8u;

    const size_t prep_bytes  = static_cast<size_t>(p.n_b + p.b_dummy) * ctx->block_bytes;
    const size_t x_bytes     = Wh3Arena::align_up(static_cast<size_t>(p.n_b) * sc, 64u);
    const size_t close_rows  = WH3_CLOSURE_B0 + static_cast<size_t>(p.max_left_rows) + WH3_CLOSURE_H + 8u;
    const size_t base_no_x   = Wh3Arena::align_up(
        (static_cast<size_t>(ws.q_cap) + WH3_SKETCH_BKTS + 256u + close_rows + 320u) * sc, 64u);
    const size_t staged_need = x_bytes + base_no_x;

    bool use_in_place = true;
    uint8_t* wmem     = nullptr;
    size_t   wcap     = 0u;
    if (ctx->active_workers > 1u) {
        const bool slice_has_x = (ws.worker_slice_bytes >= staged_need) &&
                                 (static_cast<size_t>(ctx->active_workers) * ws.worker_slice_bytes <= ws.work_slab_bytes);
        use_in_place = !slice_has_x;
        wmem = ws.work_slab + static_cast<size_t>(worker_id) * ws.worker_slice_bytes;
        wcap = ws.worker_slice_bytes;
    } else {
        use_in_place = (prep_bytes <= (2u << 20)) || (ws.work_slab_bytes < staged_need);
        wmem = ws.work_slab;
        wcap = ws.work_slab_bytes;
    }

    for (uint32_t s_idx = worker_id; s_idx < ctx->total_strips; s_idx += ctx->active_workers) {
        if (s_idx < ctx->num_std_strips) {
            const size_t off = static_cast<size_t>(s_idx) * sc;
            const size_t len = (std_total_bytes - off > sc) ? sc : (std_total_bytes - off);
            wh3_execute_one_strip(*ctx, wmem, wcap, use_in_place, off, len, false);
        } else {
            wh3_execute_one_strip(*ctx, wmem, wcap, use_in_place, std_total_bytes, ctx->tail_bytes, true);
        }
    }
}

// Lock-Free Dynamic-Team Single-strip_X 63T Decoder Engine (1 parallel_for wakeup, 0 strip_X replication, 100% deadlock-free!)
template <typename ColIdx, bool IsRing>
struct Wh3DecSharedMtCtx {
    const Wh3StripExecCtx<ColIdx, IsRing>* base;
    uint8_t*                               strip_X;
    uint8_t*                               strip_res;
    uint8_t*                               w_buckets;
    uint8_t*                               tag16x16;
    uint8_t*                               close_rhs_all;
    uint8_t*                               close_piv_rhs;
    uint8_t*                               close_vars;
    uint8_t*                               gray_tab;
    uint64_t*                              ph_words;
    uint32_t                               n_res_tasks;
    uint32_t                               n_sk_tasks;
    uint32_t                               n_fin_tasks;
    uint32_t                               phases_per_strip;
    uint32_t                               total_gph;
    uint32_t                               cur_phase;
};

template <typename ColIdx, bool IsRing>
void wh3_dec_shared_mt_worker(void* vctx, uint32_t wid) noexcept {
    auto* m = static_cast<Wh3DecSharedMtCtx<ColIdx, IsRing>*>(vctx);
    const auto& ctx  = *m->base;
    const auto& code = *ctx.code;
    const auto& ws   = *ctx.ws;
    const auto& ker  = *ctx.kernels;
    const Wh3SparseParams& p = code.p;
    const size_t sc  = ws.strip_cap;
    const size_t std_total_bytes = static_cast<size_t>(ctx.num_u64_lanes) * 8u;
    const uint32_t nw = ws.num_peel_waves;
    const bool has_u  = (ws.u_count > 0u);
    const uint32_t lph_res     = 1u + nw;
    const uint32_t lph_undo    = 2u + nw;
    const uint32_t lph_lu_bsub = 2u + 2u * nw;
    const uint32_t lph_redo    = 3u + 2u * nw;
    const uint32_t lph_sketch  = has_u ? (3u + 3u * nw) : (2u + nw);
    const uint32_t lph_close   = lph_sketch + 1u;
    const uint32_t lph_dec_out = lph_sketch + 2u;
    const ColIdx* pe_base = ws.edge_list_col;
    const ColIdx* re_base = ws.edge_list_col + ws.res_edges_off;
    const uint32_t W_act  = ctx.active_workers;
    const uint32_t r1_team = (W_act < 7u) ? W_act : 7u;

    for (;;) {
        const uint32_t gph = __atomic_load_n(&m->cur_phase, __ATOMIC_ACQUIRE);
        if (gph >= m->total_gph) break;

        const uint32_t s_idx = gph / m->phases_per_strip;
        const uint32_t lph   = gph - s_idx * m->phases_per_strip;
        const bool   is_tail   = (s_idx >= ctx.num_std_strips);
        const size_t byte_off  = is_tail ? std_total_bytes : (static_cast<size_t>(s_idx) * sc);
        const size_t strip_len = is_tail ? static_cast<size_t>(ctx.tail_bytes)
                                         : ((std_total_bytes - byte_off > sc) ? sc : (std_total_bytes - byte_off));

        const bool is_peel_fwd  = (lph >= 1u && lph < 1u + nw);
        const bool is_peel_undo = (has_u && lph >= lph_undo && lph < lph_undo + nw);
        const bool is_peel_redo = (has_u && lph >= lph_redo && lph < lph_redo + nw);
        if (is_peel_fwd || is_peel_undo || is_peel_redo) {
            const uint32_t w  = is_peel_fwd ? (lph - 1u)
                              : (is_peel_undo ? ((nw - 1u) - (lph - lph_undo)) : (lph - lph_redo));
            const uint32_t k0 = static_cast<uint32_t>(ws.wave_task_base[w]);
            const uint32_t n_tasks = static_cast<uint32_t>(ws.wave_task_base[w + 1u] - ws.wave_task_base[w]);
            if (n_tasks > 1u && n_tasks <= 32u && ws.task_ccd[k0] != 0xFFu) {
                const uint32_t all_mask = (n_tasks == 32u) ? ~0u : ((1u << n_tasks) - 1u);
                Wh3RxStripView rx_view{};
                if (is_peel_fwd) rx_view = wh3_make_rx_strip_view(ctx, byte_off);

                auto run_peel_ti = [&](uint32_t ti) noexcept {
                    const uint32_t k  = k0 + ti;
                    const uint32_t tb = ws.task_t_beg[k];
                    const uint32_t te = ws.task_t_beg[k + 1u];
                    if (is_peel_fwd) {
                        const ColIdx* pe_k = pe_base + ws.task_pe_off[k];
                        if constexpr (sizeof(ColIdx) == 2u) {
                            ker.exec_peel_stage2_u16(m->strip_X, sc, rx_view, ws.piv_row,
                                reinterpret_cast<const uint16_t*>(ws.piv_col), ws.peel_deg,
                                reinterpret_cast<const uint16_t*>(pe_k), tb, te, strip_len);
                        } else {
                            ker.exec_peel_stage2_u32(m->strip_X, sc, rx_view, ws.piv_row,
                                reinterpret_cast<const uint32_t*>(ws.piv_col), ws.peel_deg,
                                reinterpret_cast<const uint32_t*>(pe_k), tb, te, strip_len);
                        }
                    } else if (is_peel_undo) {
                        const ColIdx* pe_end = pe_base + ws.task_pe_off[k + 1u];
                        if constexpr (sizeof(ColIdx) == 2u) {
                            ker.exec_peel_homog_u16(m->strip_X, sc, reinterpret_cast<const uint16_t*>(ws.piv_col),
                                ws.peel_deg, reinterpret_cast<const uint16_t*>(pe_end), ws.has_dep_bits, tb, te, strip_len, true);
                        } else {
                            ker.exec_peel_homog_u32(m->strip_X, sc, reinterpret_cast<const uint32_t*>(ws.piv_col),
                                ws.peel_deg, reinterpret_cast<const uint32_t*>(pe_end), ws.has_dep_bits, tb, te, strip_len, true);
                        }
                    } else {
                        const ColIdx* pe_k = pe_base + ws.task_pe_off[k];
                        if constexpr (sizeof(ColIdx) == 2u) {
                            ker.exec_peel_homog_u16(m->strip_X, sc, reinterpret_cast<const uint16_t*>(ws.piv_col),
                                ws.peel_deg, reinterpret_cast<const uint16_t*>(pe_k), ws.has_dep_bits, tb, te, strip_len, false);
                        } else {
                            ker.exec_peel_homog_u32(m->strip_X, sc, reinterpret_cast<const uint32_t*>(ws.piv_col),
                                ws.peel_deg, reinterpret_cast<const uint32_t*>(pe_k), ws.has_dep_bits, tb, te, strip_len, false);
                        }
                    }
                };

                // 1. Immediate deterministic home-CCD claim (0 cross-CCD cache line bouncing!):
                uint32_t done_cnt = 0u;
                for (uint32_t ti = 0u; ti < n_tasks; ++ti) {
                    const uint32_t ccd   = ws.task_ccd[k0 + ti];
                    const uint32_t owner = IsRing ? (ccd % W_act) : (ccd % r1_team);
                    if (owner != wid) continue;
                    const uint64_t bit = (1ULL << ti);
                    const uint64_t old = __atomic_fetch_or(&m->ph_words[gph], bit, __ATOMIC_RELAXED);
                    if ((old & bit) == 0ULL) {
                        run_peel_ti(ti);
                        ++done_cnt;
                    }
                }
                if (done_cnt > 0u) {
                    const uint64_t prev_done = __atomic_fetch_add(
                        &m->ph_words[gph], static_cast<uint64_t>(done_cnt) << 32, __ATOMIC_ACQ_REL);
                    if (static_cast<uint32_t>(prev_done >> 32) + done_cnt == n_tasks) {
                        __atomic_store_n(&m->cur_phase, gph + 1u, __ATOMIC_RELEASE);
                        continue;
                    }
                }

                // 2. Spin briefly for home-CCD peers; steal unclaimed tasks after 256 pauses so `< W` pools never deadlock!
                uint32_t spins = 0u;
                while (__atomic_load_n(&m->cur_phase, __ATOMIC_ACQUIRE) == gph) {
                    if (spins < 256u) {
                        wh3_cpu_relax();
                        ++spins;
                        continue;
                    }
                    const uint32_t claimed = static_cast<uint32_t>(__atomic_load_n(&m->ph_words[gph], __ATOMIC_RELAXED));
                    const uint32_t rem     = (~claimed) & all_mask;
                    if (rem == 0u) {
                        wh3_cpu_relax();
                        continue;
                    }
                    const uint32_t ti  = wh3_ctz32(rem);
                    const uint64_t bit = (1ULL << ti);
                    const uint64_t old = __atomic_fetch_or(&m->ph_words[gph], bit, __ATOMIC_RELAXED);
                    if ((old & bit) == 0ULL) {
                        run_peel_ti(ti);
                        const uint64_t prev_done = __atomic_fetch_add(&m->ph_words[gph], (1ULL << 32), __ATOMIC_ACQ_REL);
                        if (static_cast<uint32_t>(prev_done >> 32) + 1u == n_tasks) {
                            __atomic_store_n(&m->cur_phase, gph + 1u, __ATOMIC_RELEASE);
                            break;
                        }
                    }
                }
                continue;
            }
        }

        uint32_t n_tasks = 1u;
        if (lph >= 1u && lph < 1u + nw) {
            const uint32_t w = lph - 1u;
            n_tasks = static_cast<uint32_t>(ws.wave_task_base[w + 1u] - ws.wave_task_base[w]);
        } else if (lph == lph_res) {
            n_tasks = m->n_res_tasks;
        } else if (has_u && lph >= lph_undo && lph < lph_undo + nw) {
            const uint32_t w = (nw - 1u) - (lph - lph_undo);
            n_tasks = static_cast<uint32_t>(ws.wave_task_base[w + 1u] - ws.wave_task_base[w]);
        } else if (has_u && lph >= lph_redo && lph < lph_redo + nw) {
            const uint32_t w = lph - lph_redo;
            n_tasks = static_cast<uint32_t>(ws.wave_task_base[w + 1u] - ws.wave_task_base[w]);
        } else if (lph == lph_sketch) {
            n_tasks = m->n_sk_tasks;
        } else if (lph == lph_dec_out) {
            n_tasks = m->n_fin_tasks;
        }

        const uint64_t prev_next = __atomic_fetch_add(&m->ph_words[gph], 1ULL, __ATOMIC_RELAXED);
        const uint32_t idx = static_cast<uint32_t>(prev_next & 0xFFFFFFFFULL);
        if (idx < n_tasks) {
            const Wh3RxStripView rx_view = wh3_make_rx_strip_view(ctx, byte_off);

            if (lph == 0u) {
                for (uint32_t j = 0u; j < ws.u_count; ++j) {
                    std::memset(m->strip_X + static_cast<size_t>(ws.inact_cols[j]) * sc, 0, strip_len);
                }
            } else if (lph >= 1u && lph < 1u + nw) {
                const uint32_t w  = lph - 1u;
                const uint32_t k  = static_cast<uint32_t>(ws.wave_task_base[w]) + idx;
                const uint32_t tb = ws.task_t_beg[k];
                const uint32_t te = ws.task_t_beg[k + 1u];
                const ColIdx* pe_k = pe_base + ws.task_pe_off[k];
                if constexpr (sizeof(ColIdx) == 2u) {
                    ker.exec_peel_stage2_u16(
                        m->strip_X, sc, rx_view, ws.piv_row,
                        reinterpret_cast<const uint16_t*>(ws.piv_col), ws.peel_deg,
                        reinterpret_cast<const uint16_t*>(pe_k), tb, te, strip_len);
                } else {
                    ker.exec_peel_stage2_u32(
                        m->strip_X, sc, rx_view, ws.piv_row,
                        reinterpret_cast<const uint32_t*>(ws.piv_col), ws.peel_deg,
                        reinterpret_cast<const uint32_t*>(pe_k), tb, te, strip_len);
                }
            } else if (lph == lph_res) {
                if (ws.q_count > 0u) {
                    const uint32_t kb = static_cast<uint32_t>((static_cast<uint64_t>(idx) * ws.q_count) / n_tasks);
                    const uint32_t ke = static_cast<uint32_t>((static_cast<uint64_t>(idx + 1u) * ws.q_count) / n_tasks);
                    if (ke > kb) {
                        uint32_t re_skip = 0u;
                        for (uint32_t q = 0u; q < kb; ++q) re_skip += ws.res_deg[q];
                        if constexpr (sizeof(ColIdx) == 2u) {
                            ker.exec_res_rhs_u16(m->strip_res + static_cast<size_t>(kb) * sc, sc, m->strip_X, sc, rx_view,
                                ws.res_rows + kb, ws.res_deg + kb, reinterpret_cast<const uint16_t*>(re_base + re_skip), ke - kb, strip_len);
                        } else {
                            ker.exec_res_rhs_u32(m->strip_res + static_cast<size_t>(kb) * sc, sc, m->strip_X, sc, rx_view,
                                ws.res_rows + kb, ws.res_deg + kb, reinterpret_cast<const uint32_t*>(re_base + re_skip), ke - kb, strip_len);
                        }
                    }
                }
            } else if (has_u && lph >= lph_undo && lph < lph_undo + nw) {
                const uint32_t w  = (nw - 1u) - (lph - lph_undo);
                const uint32_t k  = static_cast<uint32_t>(ws.wave_task_base[w]) + idx;
                const uint32_t tb = ws.task_t_beg[k];
                const uint32_t te = ws.task_t_beg[k + 1u];
                const ColIdx* pe_end = pe_base + ws.task_pe_off[k + 1u];
                if constexpr (sizeof(ColIdx) == 2u) {
                    ker.exec_peel_homog_u16(
                        m->strip_X, sc, reinterpret_cast<const uint16_t*>(ws.piv_col), ws.peel_deg,
                        reinterpret_cast<const uint16_t*>(pe_end), ws.has_dep_bits, tb, te, strip_len, true);
                } else {
                    ker.exec_peel_homog_u32(
                        m->strip_X, sc, reinterpret_cast<const uint32_t*>(ws.piv_col), ws.peel_deg,
                        reinterpret_cast<const uint32_t*>(pe_end), ws.has_dep_bits, tb, te, strip_len, true);
                }
            } else if (has_u && lph == lph_lu_bsub) {
                wh3_stage2_lu_and_bsub(ws, ker, m->strip_X, sc, m->strip_res, m->gray_tab, sc, strip_len);
            } else if (has_u && lph >= lph_redo && lph < lph_redo + nw) {
                const uint32_t w  = lph - lph_redo;
                const uint32_t k  = static_cast<uint32_t>(ws.wave_task_base[w]) + idx;
                const uint32_t tb = ws.task_t_beg[k];
                const uint32_t te = ws.task_t_beg[k + 1u];
                const ColIdx* pe_k = pe_base + ws.task_pe_off[k];
                if constexpr (sizeof(ColIdx) == 2u) {
                    ker.exec_peel_homog_u16(
                        m->strip_X, sc, reinterpret_cast<const uint16_t*>(ws.piv_col), ws.peel_deg,
                        reinterpret_cast<const uint16_t*>(pe_k), ws.has_dep_bits, tb, te, strip_len, false);
                } else {
                    ker.exec_peel_homog_u32(
                        m->strip_X, sc, reinterpret_cast<const uint32_t*>(ws.piv_col), ws.peel_deg,
                        reinterpret_cast<const uint32_t*>(pe_k), ws.has_dep_bits, tb, te, strip_len, false);
                }
            } else if (lph == lph_sketch) {
                uint8_t* my_bkts = m->w_buckets + static_cast<size_t>(idx) * WH3_SKETCH_BKTS * sc;
                std::memset(my_bkts, 0, static_cast<size_t>(WH3_SKETCH_BKTS) * sc);
                const uint32_t c_beg = static_cast<uint32_t>((static_cast<uint64_t>(idx) * p.n_b) / n_tasks);
                const uint32_t c_end = static_cast<uint32_t>((static_cast<uint64_t>(idx + 1u) * p.n_b) / n_tasks);
                ker.accum_sketch8_strip(my_bkts, sc, m->strip_X, sc, c_beg, c_end, code.sketch_key, strip_len);
            } else if (lph == lph_close) {
                const size_t bkt_bytes = static_cast<size_t>(WH3_SKETCH_BKTS) * sc;
                for (uint32_t w = 1u; w < m->n_sk_tasks; ++w) {
                    ker.xor_buf(m->w_buckets, m->w_buckets + static_cast<size_t>(w) * bkt_bytes, bkt_bytes);
                }
                wh3_stage2_close_and_tag16k(
                    code, ws, ker, m->w_buckets, m->strip_res,
                    m->close_rhs_all, m->close_piv_rhs, m->close_vars, m->tag16x16,
                    sc, strip_len, is_tail);
            } else if (ws.e_missing > 0u) {
                const uint32_t ib = static_cast<uint32_t>((static_cast<uint64_t>(idx) * ws.e_missing) / n_tasks);
                const uint32_t ie = static_cast<uint32_t>((static_cast<uint64_t>(idx + 1u) * ws.e_missing) / n_tasks);
                if (ie > ib) {
                    uint8_t* out_base_off = ctx.dec_base->output_blocks + byte_off;
                    const uint8_t* x_free_base = m->close_vars + 64u * sc;
                    const bool has_free = (ws.d_defic > 0u);
                    if constexpr (sizeof(ColIdx) == 2u) {
                        ker.finalize_dec_out_u16(
                            out_base_off, ctx.block_bytes, m->strip_X, sc,
                            ws.miss_sys_ids, ws.miss_tap_off, reinterpret_cast<const uint16_t*>(ws.miss_tap_cols),
                            ws.miss_fused_tag, ws.miss_fused_free, ib, ie,
                            x_free_base, m->tag16x16, sc, strip_len, has_free);
                    } else {
                        ker.finalize_dec_out_u32(
                            out_base_off, ctx.block_bytes, m->strip_X, sc,
                            ws.miss_sys_ids, ws.miss_tap_off, reinterpret_cast<const uint32_t*>(ws.miss_tap_cols),
                            ws.miss_fused_tag, ws.miss_fused_free, ib, ie,
                            x_free_base, m->tag16x16, sc, strip_len, has_free);
                    }
                }
            }

            const uint64_t prev_done = __atomic_fetch_add(&m->ph_words[gph], (1ULL << 32), __ATOMIC_ACQ_REL);
            if (static_cast<uint32_t>(prev_done >> 32) + 1u == n_tasks) {
                __atomic_store_n(&m->cur_phase, gph + 1u, __ATOMIC_RELEASE);
                continue;
            }
        }
        while (__atomic_load_n(&m->cur_phase, __ATOMIC_ACQUIRE) == gph) {
            wh3_cpu_relax();
        }
    }
}

template <typename ColIdx, bool IsRing>
struct Wh3DecIndepStripCtx {
    const Wh3StripExecCtx<ColIdx, IsRing>* base;
    size_t                                 per_worker_bytes;
};

template <typename ColIdx, bool IsRing>
void wh3_dec_indep_strip_worker_entry(void* vctx, uint32_t worker_id) noexcept {
    const auto* d = static_cast<const Wh3DecIndepStripCtx<ColIdx, IsRing>*>(vctx);
    const auto& ctx = *d->base;
    const auto& ws  = *ctx.ws;
    const size_t sc = ws.strip_cap;
    const size_t std_total_bytes = static_cast<size_t>(ctx.num_u64_lanes) * 8u;
    uint8_t* wmem = ws.work_slab + static_cast<size_t>(worker_id) * d->per_worker_bytes;

    for (uint32_t s_idx = worker_id; s_idx < ctx.total_strips; s_idx += ctx.active_workers) {
        if (s_idx < ctx.num_std_strips) {
            const size_t off = static_cast<size_t>(s_idx) * sc;
            const size_t len = (std_total_bytes - off > sc) ? sc : (std_total_bytes - off);
            wh3_execute_one_strip(ctx, wmem, d->per_worker_bytes, false, off, len, false);
        } else {
            wh3_execute_one_strip(ctx, wmem, d->per_worker_bytes, false, std_total_bytes, ctx.tail_bytes, true);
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
    const auto& p  = ctx.code->p;
    auto&       ws = *ctx.ws;
    const size_t sc = ws.strip_cap;
    ctx.num_std_strips = static_cast<uint32_t>((std_bytes + sc - 1u) / sc);
    ctx.total_strips   = ctx.num_std_strips + ((ctx.tail_bytes > 0u) ? 1u : 0u);
    if (ctx.total_strips == 0u) return;

    if (!ctx.is_decoder) {
        const uint32_t mw = ws.max_workers;
        const uint32_t W  = (exec.parallel_for != nullptr && mw > 1u)
            ? ((ctx.total_strips < mw) ? ctx.total_strips : mw)
            : 1u;
        ctx.active_workers = (W > 0u) ? W : 1u;
        if (ctx.active_workers > 1u) {
            exec.parallel_for(exec.exec_ctx, ctx.active_workers, wh3_enc_strip_worker_entry<ColIdx, IsRing>, &ctx);
        } else {
            wh3_enc_strip_worker_entry<ColIdx, IsRing>(&ctx, 0u);
        }
        return;
    }

    // Decoder Stage 2:
    const uint32_t req_w = (exec.max_workers > ws.max_workers) ? exec.max_workers : ws.max_workers;
    const size_t close_rhs_rows = WH3_CLOSURE_B0 + static_cast<size_t>(p.max_left_rows) + WH3_CLOSURE_H + 8u;
    if (exec.parallel_for != nullptr && req_w > 1u) {
        // 1. Zero-barrier L2-local independent 64B ZMM strips whenever Stage-1 work_slab already fits >= 2 strips (`0` extra RAM!):
        const size_t one_strip_ws =
            Wh3Arena::align_up(static_cast<size_t>(p.n_b) * sc, 64u) +
            Wh3Arena::align_up(static_cast<size_t>(ws.q_cap) * sc, 64u) +
            Wh3Arena::align_up(static_cast<size_t>(WH3_SKETCH_BKTS) * sc, 64u) +
            Wh3Arena::align_up(256u * sc, 64u) +
            Wh3Arena::align_up((close_rhs_rows + 320u) * sc, 64u);
        const size_t max_indep = (one_strip_ws > 0u) ? (ws.work_slab_bytes / one_strip_ws) : 0u;
        if (max_indep >= 2u && ctx.total_strips >= 2u) {
            uint32_t W_ind = static_cast<uint32_t>((max_indep < req_w) ? max_indep : req_w);
            if (W_ind > ctx.total_strips) W_ind = ctx.total_strips;
            ctx.active_workers = W_ind;
            Wh3DecIndepStripCtx<ColIdx, IsRing> ictx{&ctx, one_strip_ws};
            exec.parallel_for(exec.exec_ctx, W_ind, wh3_dec_indep_strip_worker_entry<ColIdx, IsRing>, &ictx);
            return;
        }
    }

    if (exec.parallel_for != nullptr && req_w > 1u && p.K >= 4096u) {
        // Cap wave-team workers to `8` on R1 (1 CCD = 32 MiB L3!) and `16` on R2 (2/CCD = 16 disjoint 4-slot sectors!)
        const uint32_t team_cap = IsRing ? 16u : 8u;
        const uint32_t W = (req_w < team_cap) ? req_w : team_cap;
        const uint32_t nw = ws.num_peel_waves;
        const uint32_t phases_per_strip = (ws.u_count > 0u) ? (6u + 3u * nw) : (5u + nw);
        const uint32_t total_gph = ctx.total_strips * phases_per_strip;
        const uint32_t max_sk = 16u;

        Wh3Arena darena{ws.work_slab, ws.work_slab_bytes, 0u};
        uint8_t*  strip_X       = darena.alloc_array<uint8_t>(static_cast<size_t>(p.n_b) * sc);
        uint8_t*  strip_res     = darena.alloc_array<uint8_t>(static_cast<size_t>(ws.q_cap) * sc);
        uint8_t*  w_buckets     = darena.alloc_array<uint8_t>(static_cast<size_t>(max_sk) * WH3_SKETCH_BKTS * sc);
        uint8_t*  tag16x16      = darena.alloc_array<uint8_t>(16u * 16u * sc);
        uint8_t*  close_rhs_all = darena.alloc_array<uint8_t>((close_rhs_rows + 256u + 64u) * sc);
        uint64_t* ph_words      = darena.alloc_array<uint64_t>(total_gph);

        if (strip_X && strip_res && w_buckets && tag16x16 && close_rhs_all && ph_words) {
            std::memset(ph_words, 0, static_cast<size_t>(total_gph) * sizeof(uint64_t));
            const uint32_t n_res = (ws.q_count >= 256u) ? ((W < 16u) ? W : 16u) : 1u;
            const uint32_t n_sk  = (W < max_sk) ? W : max_sk;
            uint32_t n_fin = (ws.e_missing > 0u) ? ((ws.e_missing + 63u) / 64u) : 1u;
            if (n_fin > W)  n_fin = W;
            if (n_fin == 0u) n_fin = 1u;

            Wh3DecSharedMtCtx<ColIdx, IsRing> mctx{
                &ctx, strip_X, strip_res, w_buckets, tag16x16,
                close_rhs_all,
                close_rhs_all + close_rhs_rows * sc,
                close_rhs_all + (close_rhs_rows + 128u) * sc,
                close_rhs_all + (close_rhs_rows + 256u) * sc,
                ph_words, n_res, n_sk, n_fin, phases_per_strip, total_gph, 0u
            };
            ctx.active_workers = W;
            exec.parallel_for(exec.exec_ctx, W, wh3_dec_shared_mt_worker<ColIdx, IsRing>, &mctx);
            return;
        }
    }

    // Sequential 1T Decoder Stage 2:
    ctx.active_workers = 1u;
    for (uint32_t s_idx = 0u; s_idx < ctx.total_strips; ++s_idx) {
        if (s_idx < ctx.num_std_strips) {
            const size_t off = static_cast<size_t>(s_idx) * sc;
            const size_t len = (std_bytes - off > sc) ? sc : (std_bytes - off);
            wh3_execute_one_strip(ctx, ws.work_slab, ws.work_slab_bytes, false, off, len, false);
        } else {
            wh3_execute_one_strip(ctx, ws.work_slab, ws.work_slab_bytes, false, std_bytes, ctx.tail_bytes, true);
        }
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
    wh3_plan_strip_workers(p, false, S, max_workers, sc, eff_w);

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
            total_bytes, S)) {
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
    st->l0_plan_cached = false;
    const Wh3SparseParams p = wh3_compute_sparse_params(enc->K, IsRing, 0u);
    return wh3_init_code_static<ColIdx, IsRing>(st->code, p, enc->desc.seed, st->ws.work_slab, st->ws.work_slab_bytes);
}

template <typename ColIdx, bool IsRing>
WirehairV3Result wh3_sparse_encoder_encode_impl(Wh3EncoderBase* enc) noexcept {
    auto* st = static_cast<Wh3SparseEncoder<ColIdx, IsRing>*>(enc->regime_state);
    // P0-5: Materialize immutable `pad_last_blk` once sequentially before dispatching parallel strip workers!
    wh3_prepare_encoder_last_block(enc, st->pad_last_blk);

    // P2-5: Compile seed-fixed L0 symbolic plan ONCE per encoder instance (0.00 us warm Stage-1 on encode_block reuse!)
    if (!st->l0_plan_cached) {
        const WirehairV3Result cres = wh3_compile_sparse_plan<ColIdx, IsRing>(
            st->code, st->ws, nullptr, enc->K, enc->block_bytes, *enc->kernels, enc->exec);
        if (cres != WirehairV3_Success) return WirehairV3_BadSeed;
        st->l0_plan_cached = true;
    }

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
inline void wh3_emit_from_taps(
    const Wh3EncoderBase* enc,
    const uint8_t* prepared_Y,
    const uint32_t* all_taps,
    uint32_t all_cnt,
    uint8_t* out,
    uint32_t out_bytes) noexcept
{
    if (all_cnt == 0u) {
        std::memset(out, 0, out_bytes);
        return;
    }
    const size_t S = enc->block_bytes;
    const uint8_t* ptrs[256];
    const uint32_t m0 = (all_cnt < 256u) ? all_cnt : 256u;
    for (uint32_t i = 0; i < m0; ++i) {
        ptrs[i] = prepared_Y + static_cast<size_t>(all_taps[i]) * S;
    }
    enc->kernels->xor_assign_multi(out, ptrs, m0, out_bytes);
    for (uint32_t off = 256u; off < all_cnt; off += 256u) {
        const uint32_t m = (all_cnt - off < 256u) ? (all_cnt - off) : 256u;
        for (uint32_t i = 0; i < m; ++i) {
            ptrs[i] = prepared_Y + static_cast<size_t>(all_taps[off + i]) * S;
        }
        enc->kernels->xor_accum_multi(out, ptrs, m, out_bytes);
    }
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
    wh3_generate_packet_row<ColIdx, IsRing, false, false>(
        st->code, enc->kernels, repair_id, nullptr, all_taps, &all_cnt, tag_unused);
    wh3_emit_from_taps<ColIdx, IsRing>(enc, st->prepared_Y, all_taps, all_cnt, out, out_bytes);
    return WirehairV3_Success;
}

template <typename ColIdx, bool IsRing>
struct Wh3EmitBatchParCtx {
    const Wh3EncoderBase*                 enc;
    const Wh3SparseEncoder<ColIdx, IsRing>* st;
    const uint32_t*                       repair_ids;
    void* const*                          repairs_out;
    uint32_t                              count;
    uint32_t                              n_workers;
};

template <typename ColIdx, bool IsRing>
void wh3_emit_repair_range(
    const Wh3EncoderBase* enc,
    const Wh3SparseEncoder<ColIdx, IsRing>* st,
    const uint32_t* repair_ids,
    void* const* repairs_out,
    uint32_t i_beg,
    uint32_t i_end) noexcept
{
    if (i_beg >= i_end) return;
    const uint32_t S = enc->block_bytes;
    const uint8_t* prep_Y = st->prepared_Y;

    uint32_t taps_a[1600];
    uint32_t taps_b[1600];
    uint32_t cnt_cur = 0u, cnt_nxt = 0u;
    uint64_t tag_unused = 0ULL;

    uint32_t* cur_t = taps_a;
    uint32_t* nxt_t = taps_b;
    wh3_generate_packet_row<ColIdx, IsRing, false, false>(
        st->code, enc->kernels, repair_ids[i_beg], nullptr, cur_t, &cnt_cur, tag_unused);

    for (uint32_t i = i_beg; i < i_end; ++i) {
        if (i + 1u < i_end) {
            wh3_generate_packet_row<ColIdx, IsRing, false, false>(
                st->code, enc->kernels, repair_ids[i + 1u], nullptr, nxt_t, &cnt_nxt, tag_unused);
            const uint32_t pf_n = (cnt_nxt < 16u) ? cnt_nxt : 16u;
            for (uint32_t k = 0u; k < pf_n; ++k) {
                __builtin_prefetch(prep_Y + static_cast<size_t>(nxt_t[k]) * S, 0, 1);
            }
        }
        wh3_emit_from_taps<ColIdx, IsRing>(
            enc, prep_Y, cur_t, cnt_cur, static_cast<uint8_t*>(repairs_out[i]), S);
        uint32_t* tmp_p = cur_t; cur_t = nxt_t; nxt_t = tmp_p;
        cnt_cur = cnt_nxt;
    }
}

template <typename ColIdx, bool IsRing>
void wh3_emit_batch_worker(void* vctx, uint32_t wid) noexcept {
    auto* c = static_cast<Wh3EmitBatchParCtx<ColIdx, IsRing>*>(vctx);
    if constexpr (IsRing) {
        // CCD-local slot-bucketed emission: worker `wid` emits ONLY repairs whose rotor slot falls in its
        // assigned ring arc, keeping `prepared_Y` reads 100% inside each CCD's 32 MiB L3 cache!
        const uint32_t L = c->st->code.p.L_slots;
        if (c->count >= 64u && c->n_workers >= 4u && L >= 8u) {
            const uint64_t rkey = c->st->code.rotor_key;
            const uint32_t S = c->enc->block_bytes;
            const uint8_t* prep_Y = c->st->prepared_Y;
            uint32_t taps_a[1600];
            uint32_t taps_b[1600];
            uint32_t* cur_t = taps_a;
            uint32_t* nxt_t = taps_b;
            uint32_t cnt_cur = 0u, cnt_nxt = 0u;
            uint64_t tag_unused = 0ULL;

            uint32_t cur_i = UINT32_MAX;
            for (uint32_t i = 0u; i < c->count; ++i) {
                const uint32_t sl = wh3_keyed_latin_rotor(c->repair_ids[i], L, rkey);
                const uint32_t owner = (sl * c->n_workers) / L;
                if (owner != wid) continue;

                if (cur_i == UINT32_MAX) {
                    cur_i = i;
                    wh3_generate_packet_row<ColIdx, IsRing, false, false>(
                        c->st->code, c->enc->kernels, c->repair_ids[cur_i], nullptr, cur_t, &cnt_cur, tag_unused);
                } else {
                    wh3_generate_packet_row<ColIdx, IsRing, false, false>(
                        c->st->code, c->enc->kernels, c->repair_ids[i], nullptr, nxt_t, &cnt_nxt, tag_unused);
                    const uint32_t pf_n = (cnt_nxt < 16u) ? cnt_nxt : 16u;
                    for (uint32_t k = 0u; k < pf_n; ++k) {
                        __builtin_prefetch(prep_Y + static_cast<size_t>(nxt_t[k]) * S, 0, 1);
                    }
                    wh3_emit_from_taps<ColIdx, IsRing>(
                        c->enc, prep_Y, cur_t, cnt_cur, static_cast<uint8_t*>(c->repairs_out[cur_i]), S);
                    uint32_t* tmp_p = cur_t; cur_t = nxt_t; nxt_t = tmp_p;
                    cnt_cur = cnt_nxt;
                    cur_i   = i;
                }
            }
            if (cur_i != UINT32_MAX) {
                wh3_emit_from_taps<ColIdx, IsRing>(
                    c->enc, prep_Y, cur_t, cnt_cur, static_cast<uint8_t*>(c->repairs_out[cur_i]), S);
            }
            return;
        }
    }
    const uint32_t i_beg = static_cast<uint32_t>((static_cast<uint64_t>(wid) * c->count) / c->n_workers);
    const uint32_t i_end = static_cast<uint32_t>((static_cast<uint64_t>(wid + 1u) * c->count) / c->n_workers);
    wh3_emit_repair_range<ColIdx, IsRing>(c->enc, c->st, c->repair_ids, c->repairs_out, i_beg, i_end);
}

template <typename ColIdx, bool IsRing>
WirehairV3Result wh3_sparse_encoder_emit_repair_batch_impl(
    const Wh3EncoderBase* enc,
    const uint32_t* repair_ids,
    void* const* repairs_out,
    uint32_t count) noexcept
{
    const auto* st = static_cast<const Wh3SparseEncoder<ColIdx, IsRing>*>(enc->regime_state);
    if (enc->exec.parallel_for != nullptr && enc->exec.max_workers > 1u && count >= 4u) {
        uint32_t W = enc->exec.max_workers;
        if (W > 64u)   W = 64u;
        if (W > count) W = count;
        Wh3EmitBatchParCtx<ColIdx, IsRing> bctx{enc, st, repair_ids, repairs_out, count, W};
        enc->exec.parallel_for(enc->exec.exec_ctx, W, wh3_emit_batch_worker<ColIdx, IsRing>, &bctx);
    } else {
        wh3_emit_repair_range<ColIdx, IsRing>(enc, st, repair_ids, repairs_out, 0u, count);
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
    wh3_plan_strip_workers(p, true, S, max_workers, sc, eff_w);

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
            total_bytes, S)) {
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
struct Wh3MissParCtx {
    const Wh3CodeStatic<ColIdx, IsRing>* code;
    const Wh3KernelTable*                ker;
    Wh3SolveWorkspace<ColIdx, IsRing>*   ws;
    uint32_t                             e_miss;
    uint32_t                             n_workers;
    uint32_t*                            chunk_offs;
};

template <typename ColIdx, bool IsRing>
void wh3_miss_count_worker(void* vctx, uint32_t wid) noexcept {
    auto* c = static_cast<Wh3MissParCtx<ColIdx, IsRing>*>(vctx);
    const uint32_t ib = static_cast<uint32_t>((static_cast<uint64_t>(wid) * c->e_miss) / c->n_workers);
    const uint32_t ie = static_cast<uint32_t>((static_cast<uint64_t>(wid + 1u) * c->e_miss) / c->n_workers);
    uint32_t sum = 0u;
    for (uint32_t idx = ib; idx < ie; ++idx) {
        const uint32_t deg = wh3_packet_row_sparse_deg<ColIdx, IsRing>(*c->code, c->ws->miss_sys_ids[idx]);
        c->ws->miss_tap_off[idx] = deg;
        sum += deg;
    }
    c->chunk_offs[wid] = sum;
}

template <typename ColIdx, bool IsRing>
void wh3_miss_gen_worker(void* vctx, uint32_t wid) noexcept {
    auto* c = static_cast<Wh3MissParCtx<ColIdx, IsRing>*>(vctx);
    auto& ws = *c->ws;
    const uint32_t ib = static_cast<uint32_t>((static_cast<uint64_t>(wid) * c->e_miss) / c->n_workers);
    const uint32_t ie = static_cast<uint32_t>((static_cast<uint64_t>(wid + 1u) * c->e_miss) / c->n_workers);
    uint32_t cur = c->chunk_offs[wid];
    const bool has_free = (ws.d_defic > 0u);

    for (uint32_t idx = ib; idx < ie; ++idx) {
        const uint32_t sys_id = ws.miss_sys_ids[idx];
        ws.miss_tap_off[idx]  = cur;
        uint64_t tau_i = 0ULL;
        ColIdx* tp_row = ws.miss_tap_cols + cur;
        const uint32_t sp_cnt = wh3_generate_packet_row<ColIdx, IsRing, false>(
            *c->code, c->ker, sys_id, tp_row, nullptr, nullptr, tau_i);
        cur += sp_cnt;

        uint64_t fused_tg = tau_i;
        uint64_t fused_fr = 0ULL;
        if (!has_free) {
            for (uint32_t j = 0u; j < sp_cnt; ++j) fused_tg ^= ws.total_tag[tp_row[j]];
        } else {
            for (uint32_t j = 0u; j < sp_cnt; ++j) {
                const uint32_t col = tp_row[j];
                fused_tg ^= ws.total_tag[col];
                fused_fr ^= ws.total_free[col];
            }
        }
        ws.miss_fused_tag[idx]  = fused_tg;
        ws.miss_fused_free[idx] = fused_fr;
    }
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
        st->code, st->ws, dec->rx_ids, dec->committed_count, dec->block_bytes, *dec->kernels, dec->exec);
    if (cres != WirehairV3_Success) return cres;

    // Precompile fused missing-systematic equations ONLY for missing sys_id < K (parallelized across 63T!):
    uint32_t e_miss = 0u;
    const uint32_t miss_mult  = (dec->K >= 16384u) ? 9u : 12u;
    const uint32_t tap_cap    = miss_mult * dec->K + 16384u;
    const uint32_t sys_bwords = (dec->K + 63u) >> 6;
    for (uint32_t bw = 0u; bw < sys_bwords; ++bw) {
        const uint32_t base_id = bw << 6;
        const uint32_t valid   = (base_id + 64u <= dec->K) ? 64u : (dec->K - base_id);
        const uint64_t vmask   = (valid == 64u) ? ~0ULL : ((1ULL << valid) - 1ULL);
        uint64_t miss_mask     = (~dec->sys_received_bits[bw]) & vmask;
        while (miss_mask != 0ULL) {
            st->ws.miss_sys_ids[e_miss++] = base_id + wh3_ctz64(miss_mask);
            miss_mask &= (miss_mask - 1ULL);
        }
    }
    st->ws.e_missing = e_miss;
    if constexpr (IsRing) {
        if (e_miss >= 64u && st->code.p.L_slots >= 2u) {
            // Bucket-sort `miss_sys_ids` by keyed Latin rotor slot in O(e_miss) so `DecOut` gathers 100% L2/L3-locally!
            const uint32_t L = st->code.p.L_slots;
            Wh3Arena mtmp{st->ws.work_slab, st->ws.work_slab_bytes, 0u};
            uint32_t* mbkt = mtmp.alloc_array<uint32_t>(L + 1u);
            uint32_t* mtmp_ids = mtmp.alloc_array<uint32_t>(e_miss);
            if (mbkt && mtmp_ids) {
                std::memset(mbkt, 0, static_cast<size_t>(L + 1u) * sizeof(uint32_t));
                for (uint32_t i = 0u; i < e_miss; ++i) {
                    ++mbkt[wh3_keyed_latin_rotor(st->ws.miss_sys_ids[i], L, st->code.rotor_key) + 1u];
                }
                for (uint32_t b = 1u; b <= L; ++b) mbkt[b] += mbkt[b - 1u];
                for (uint32_t i = 0u; i < e_miss; ++i) {
                    const uint32_t sl = wh3_keyed_latin_rotor(st->ws.miss_sys_ids[i], L, st->code.rotor_key);
                    mtmp_ids[mbkt[sl]++] = st->ws.miss_sys_ids[i];
                }
                std::memcpy(st->ws.miss_sys_ids, mtmp_ids, static_cast<size_t>(e_miss) * sizeof(uint32_t));
            }
        }
    }

    const uint32_t req_w = (dec->exec.max_workers > st->ws.max_workers) ? dec->exec.max_workers : st->ws.max_workers;
    if (dec->exec.parallel_for != nullptr && req_w > 1u && e_miss >= 1024u) {
        const uint32_t W = (req_w < 64u) ? req_w : 64u;
        uint32_t chunk_offs[65];
        Wh3MissParCtx<ColIdx, IsRing> mctx{&st->code, dec->kernels, &st->ws, e_miss, W, chunk_offs};
        dec->exec.parallel_for(dec->exec.exec_ctx, W, wh3_miss_count_worker<ColIdx, IsRing>, &mctx);
        uint32_t tap_cur = 0u;
        for (uint32_t w = 0u; w < W; ++w) {
            const uint32_t csum = chunk_offs[w];
            chunk_offs[w] = tap_cur;
            if (csum > tap_cap - tap_cur) return WirehairV3_BufferTooSmall;
            tap_cur += csum;
        }
        st->ws.miss_tap_off[e_miss] = tap_cur;
        dec->exec.parallel_for(dec->exec.exec_ctx, W, wh3_miss_gen_worker<ColIdx, IsRing>, &mctx);
    } else {
        uint32_t tap_cur = 0u;
        ColIdx row_buf[1600];
        for (uint32_t idx = 0u; idx < e_miss; ++idx) {
            const uint32_t sys_id = st->ws.miss_sys_ids[idx];
            st->ws.miss_tap_off[idx] = tap_cur;

            uint64_t tau_i = 0ULL;
            ColIdx* out_taps = (tap_cur + 1600u <= tap_cap) ? (st->ws.miss_tap_cols + tap_cur) : row_buf;
            const uint32_t sp_cnt = wh3_generate_packet_row<ColIdx, IsRing, false>(
                st->code, dec->kernels, sys_id, out_taps, nullptr, nullptr, tau_i);
            if (tap_cur + sp_cnt > tap_cap) return WirehairV3_BufferTooSmall;
            if (out_taps == row_buf) {
                std::memcpy(st->ws.miss_tap_cols + tap_cur, row_buf, static_cast<size_t>(sp_cnt) * sizeof(ColIdx));
            }
            tap_cur += sp_cnt;

            uint64_t fused_tg = tau_i;
            uint64_t fused_fr = 0ULL;
            const ColIdx* tp_row = st->ws.miss_tap_cols + st->ws.miss_tap_off[idx];
            if (st->ws.d_defic == 0u) {
                for (uint32_t j = 0u; j < sp_cnt; ++j) {
                    fused_tg ^= st->ws.total_tag[tp_row[j]];
                }
            } else {
                for (uint32_t j = 0u; j < sp_cnt; ++j) {
                    const uint32_t c = tp_row[j];
                    fused_tg ^= st->ws.total_tag[c];
                    fused_fr ^= st->ws.total_free[c];
                }
            }
            st->ws.miss_fused_tag[idx]  = fused_tg;
            st->ws.miss_fused_free[idx] = fused_fr;
        }
        st->ws.miss_tap_off[e_miss] = tap_cur;
    }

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
