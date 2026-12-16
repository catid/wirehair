#pragma once

#include "wh3_internal.hpp"
#include <algorithm>
#include <atomic>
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
    uint32_t s2_edge_cap;
    uint32_t max_lu_ops;
    uint32_t max_left_rows;
    uint32_t max_defic;
    uint32_t max_close_vars;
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
        p.u_cap = (K < 4096u) ? 288u : ((K <= 16384u) ? 384u : 544u);
    } else {
        p.u_cap = p.L_slots * 44u + p.p_pool + 384u;
    }
    if (p.u_cap > p.n_b) p.u_cap = p.n_b;

    p.max_rx   = K + max_extra_repairs;
    p.max_rows = p.max_rx + p.s_checks;
    if (K >= 16384u) {
        p.max_edges   = 8u * p.max_rx + (p.max_rx >> 1) + 32768u;
        p.s2_edge_cap = is_ring
            ? (8u * p.max_rx + (p.max_rx >> 2) + p.n_b + 32768u)
            : (8u * p.max_rx + (p.max_rx >> 1) + p.n_b + 32768u);
    } else {
        const uint32_t epad = (K < 1024u) ? 24576u : ((K < 4096u) ? 4096u : 24576u);
        p.max_edges   = 12u * p.max_rx + p.n_b + epad;
        p.s2_edge_cap = 11u * p.max_rx + p.n_b + epad;
    }

    const uint32_t q_est = p.u_cap + max_extra_repairs + 16u;
    uint64_t lu_est = 0ULL;
    if (!is_ring) {
        lu_est = (K < 4096u)
            ? ((static_cast<uint64_t>(p.u_cap) * q_est) / 4ULL + 16ULL * p.u_cap + 1024ULL)
            : ((K <= 16384u)
                ? ((static_cast<uint64_t>(p.u_cap) * q_est) / 4ULL + 24ULL * p.u_cap + 2048ULL)
                : ((static_cast<uint64_t>(p.u_cap) * q_est) / 3ULL + 48ULL * p.u_cap + 4096ULL));
    } else {
        const uint64_t lu_mult = (p.u_cap <= 2400u) ? 400ULL : 780ULL;
        lu_est = static_cast<uint64_t>(p.u_cap) * lu_mult + 32768ULL;
    }
    p.max_lu_ops = (lu_est > 16000000ULL) ? 16000000u : static_cast<uint32_t>(lu_est);

    p.max_defic      = (K < 4096u) ? 16u : 32u;
    const uint32_t avail_left = max_extra_repairs + p.max_defic;
    p.max_left_rows  = (avail_left < WH3_MAX_LEFT_ROWS) ? avail_left : WH3_MAX_LEFT_ROWS;
    p.max_close_vars = WH3_CLOSURE_AUX + p.max_defic;
    return p;
}

// ============================================================================
// Pure-Integer Deterministic Q60 Fixed-Point Math (`0` double/float/libm/FMA!)
// Guarantees 100% bit-identical degree CDFs across x86, ARM64, GCC, Clang, MSVC
// ============================================================================

inline constexpr uint64_t WH3_Q60_ONE = (1ULL << 60);
inline constexpr uint64_t WH3_LN2_Q60 = 0x0B17217F7D1CF79BULL; // round(ln(2) * 2^60), exact 16-digit Q60

inline constexpr uint64_t wh3_q60_mul(uint64_t a, uint64_t b) noexcept {
    uint64_t hi = 0ULL;
    const uint64_t lo = wh3_umul128_portable(a, b, hi);
    return (lo >> 60) | (hi << 4);
}

// Portable exact 128-by-64 unsigned division for `hi < den` in O(1) operations (<20k constexpr steps for
// all 1,024 WH3_HCDF entries — 5x below MSVC's default 100k constexpr step cap, D-P1-3!).
inline constexpr uint64_t wh3_u128_div64(uint64_t hi, uint64_t lo, uint64_t den) noexcept {
    if (den == 0ULL) return 0ULL;
    if (hi == 0ULL) return lo / den;
    const uint32_t s = 63u - wh3_msb64(den);
    const uint64_t d = den << s;
    uint64_t nhi = (s > 0u) ? ((hi << s) | (lo >> (64u - s))) : hi;
    uint64_t nlo = lo << s;
    const uint64_t d_top = d >> 32;
    const uint64_t d_hi  = d_top + 1ULL;

    auto sub128 = [](uint64_t& ah, uint64_t& al, uint64_t bh, uint64_t bl) constexpr noexcept {
        const uint64_t borrow = (al < bl) ? 1ULL : 0ULL;
        al -= bl;
        ah -= bh + borrow;
    };

    const uint64_t q1 = (d_hi <= 0xFFFFFFFFULL) ? (nhi / d_hi) : (nhi >> 32);
    uint64_t q1_sh = q1 << 32;
    uint64_t ph = 0ULL;
    uint64_t pl = wh3_umul128_portable(q1_sh, d, ph);
    sub128(nhi, nlo, ph, pl);
    while (nhi > d_top || (nhi == d_top && (nlo >> 32) >= (d & 0xFFFFFFFFULL))) {
        sub128(nhi, nlo, d_top, d << 32);
        q1_sh += (1ULL << 32);
    }

    const uint64_t rem_top = (nhi << 32) | (nlo >> 32);
    const uint64_t q0 = (d_hi <= 0xFFFFFFFFULL) ? (rem_top / d_hi) : (rem_top >> 32);
    pl = wh3_umul128_portable(q0, d, ph);
    sub128(nhi, nlo, ph, pl);
    uint64_t q = q1_sh + q0;
    while (nhi > 0ULL || nlo >= d) {
        sub128(nhi, nlo, 0ULL, d);
        ++q;
    }
    return q;
}

inline constexpr uint64_t wh3_q60_div(uint64_t num_q60, uint64_t den_q60) noexcept {
    return wh3_u128_div64(num_q60 >> 4, num_q60 << 60, den_q60);
}

// Exact deterministic Q60 `-ln(x)` for `x_q60 in (0, 2^60]` via `2 * atanh((1-u)/(1+u))` (`u in [0.5, 1.0]`)
inline constexpr uint64_t wh3_neg_ln_q60(uint64_t x_q60) noexcept {
    if (x_q60 == 0ULL || x_q60 >= WH3_Q60_ONE) return 0ULL;
    uint32_t k = 0u;
    uint64_t m = x_q60;
    while (m < (WH3_Q60_ONE >> 1)) {
        m <<= 1;
        ++k;
    }
    const uint64_t z  = wh3_q60_div(WH3_Q60_ONE - m, WH3_Q60_ONE + m);
    const uint64_t z2 = wh3_q60_mul(z, z);
    uint64_t pw  = z;
    uint64_t acc = 0ULL;
    for (uint32_t i = 0u; i < 19u; ++i) {
        acc += pw / (2ULL * i + 1ULL);
        pw   = wh3_q60_mul(pw, z2);
    }
    return static_cast<uint64_t>(k) * WH3_LN2_Q60 + 2ULL * acc;
}

struct Wh3HcdfTable {
    uint64_t val_u53[1025];
};

consteval Wh3HcdfTable wh3_make_hcdf_table() noexcept {
    Wh3HcdfTable t{};
    uint64_t raw_q60[1025]{};
    // b0 = 1 - 0.007406 = 992594 / 1000000 in exact Q60:
    const uint64_t b0_q60 = wh3_u128_div64(992594ULL >> 4, 992594ULL << 60, 1000000ULL);
    uint64_t hsum = 0ULL;
    uint64_t pw   = WH3_Q60_ONE;
    for (uint32_t d = 2u; d <= 1024u; ++d) {
        hsum += pw / d;
        raw_q60[d] = hsum;
        pw = wh3_q60_mul(pw, b0_q60);
    }
    for (uint32_t d = 2u; d < 1024u; ++d) {
        t.val_u53[d] = wh3_q60_div(raw_q60[d], hsum) >> 7;
    }
    t.val_u53[1024] = (1ULL << 53);
    return t;
}

inline constexpr Wh3HcdfTable WH3_HCDF = wh3_make_hcdf_table();

// Fixed-capacity Matched-Fold degree table (D0 <= 512 => <= 516 entries, 0 heap, 0 float/double!)
struct Wh3DegreeTable {
    uint16_t degs[520];
    uint64_t cdf_u64[520]; // Scaled to [0, 2^53] for exact integer comparison
    uint8_t  top8_lut[256]; // Exact O(1) direct index when top 8 bits uniquely determine degree (>96% hit!)
    uint32_t count;

    void init(uint32_t D0, uint32_t K, uint32_t n_b) noexcept {
        const uint64_t alpha0_q60 = wh3_u128_div64(
            static_cast<uint64_t>(K) >> 4,
            static_cast<uint64_t>(K) << 60,
            static_cast<uint64_t>(n_b));
        const uint64_t J_target_q60 = (WH3_Q60_ONE - alpha0_q60) >> 1;

        uint64_t lo = WH3_Q60_ONE / 500ULL; // exact 0.002 in Q60 (0 overflow!)
        uint64_t hi = WH3_Q60_ONE / 50ULL;  // exact 0.020 in Q60 (0 overflow!)
        for (int it = 0; it < 60; ++it) {
            const uint64_t mid = (lo + hi) >> 1;
            const uint64_t b0  = WH3_Q60_ONE - mid;
            const uint64_t nln = wh3_neg_ln_q60(mid);
            const uint64_t num = (nln > b0) ? wh3_q60_mul(mid, nln - b0) : 0ULL;
            const uint64_t den = wh3_q60_mul(b0, b0);
            if (wh3_q60_div(num, den) > J_target_q60) {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        const uint64_t c_q60    = (lo + hi) >> 1;
        const uint64_t lam_q60  = wh3_q60_div(WH3_Q60_ONE - c_q60, WH3_Q60_ONE + c_q60);
        const uint64_t lam2_q60 = wh3_q60_mul(lam_q60, lam_q60);
        const uint64_t target_mean_q60 = wh3_q60_div(wh3_neg_ln_q60(c_q60), alpha0_q60);

        uint64_t A_prev = WH3_Q60_ONE;
        uint64_t A_cur  = (WH3_Q60_ONE + lam2_q60) >> 1;
        uint64_t s_q60  = 0ULL;
        uint64_t m_part_q60 = 0ULL;
        count = 0u;

        for (uint32_t d = 2u; d <= D0; ++d) {
            const uint64_t aval = (d == 2u) ? WH3_Q60_ONE : A_cur;
            if (d >= 3u) {
                const uint64_t j  = static_cast<uint64_t>(d - 2u);
                const uint64_t t1 = wh3_q60_mul(WH3_Q60_ONE + lam2_q60, A_cur);
                const uint64_t t2 = wh3_q60_mul(lam2_q60, A_prev);
                uint64_t h1 = 0ULL, h2 = 0ULL;
                const uint64_t l1 = wh3_umul128_portable(t1, 2ULL * j + 1ULL, h1);
                const uint64_t l2 = wh3_umul128_portable(t2, 2ULL * j,        h2);
                const uint64_t dl = l1 - l2;
                const uint64_t dh = h1 - h2 - ((l1 < l2) ? 1ULL : 0ULL);
                const uint64_t A_next = wh3_u128_div64(dh, dl, 2ULL * (j + 1ULL));
                A_prev = A_cur;
                A_cur  = A_next;
            }
            const uint64_t dd       = static_cast<uint64_t>(d) * static_cast<uint64_t>(d - 1u);
            const uint64_t prob_q60 = wh3_q60_div(wh3_q60_mul(lam_q60, aval), alpha0_q60) / dd;
            s_q60      += prob_q60;
            m_part_q60 += prob_q60 * static_cast<uint64_t>(d);
            degs[count] = static_cast<uint16_t>(d);
            const uint64_t clamped = (s_q60 >= WH3_Q60_ONE) ? WH3_Q60_ONE : s_q60;
            cdf_u64[count] = clamped >> 7;
            ++count;
        }

        const uint64_t p_rem_q60 = (WH3_Q60_ONE > s_q60 + (WH3_Q60_ONE >> 40))
            ? (WH3_Q60_ONE - s_q60)
            : 0ULL;
        if (p_rem_q60 > 0ULL && target_mean_q60 > m_part_q60) {
            const uint64_t diff_q60 = target_mean_q60 - m_part_q60;
            // Scale quotient to Q48 so fold degrees up to 65,535 fit in uint64_t without overflow:
            const uint64_t exact_fold_q48 = wh3_u128_div64(diff_q60 >> 16, diff_q60 << 48, p_rem_q60);
            const uint32_t f_floor = static_cast<uint32_t>(exact_fold_q48 >> 48);
            const uint32_t d_lo    = (f_floor > D0 + 1u) ? f_floor : (D0 + 1u);
            const uint64_t d_lo_q48 = static_cast<uint64_t>(d_lo) << 48;
            uint64_t frac_hi_q48 = (exact_fold_q48 > d_lo_q48) ? (exact_fold_q48 - d_lo_q48) : 0ULL;
            if (frac_hi_q48 > (1ULL << 48)) frac_hi_q48 = (1ULL << 48);
            if (frac_hi_q48 > (1ULL << 18)) {
                const uint64_t one_minus_q60 = ((1ULL << 48) - frac_hi_q48) << 12;
                const uint64_t c1_q60 = s_q60 + wh3_q60_mul(p_rem_q60, one_minus_q60);
                degs[count]    = static_cast<uint16_t>(d_lo);
                cdf_u64[count] = ((c1_q60 >= WH3_Q60_ONE) ? WH3_Q60_ONE : c1_q60) >> 7;
                ++count;
                degs[count]    = static_cast<uint16_t>(d_lo + 1u);
                cdf_u64[count] = (1ULL << 53);
                ++count;
            } else {
                degs[count]    = static_cast<uint16_t>(d_lo);
                cdf_u64[count] = (1ULL << 53);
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
    uint64_t        R0_mat[WH3_CLOSURE_B0][WH3_SKETCH_BANKS];
    uint64_t        RH_mat[WH3_CLOSURE_H][WH3_SKETCH_BANKS];
    uint64_t        T_mat[WH3_CLOSURE_H];

    struct PermBitView {
        const uint64_t* bits = nullptr;
        inline bool operator[](uint32_t c) const noexcept {
            return ((bits[c >> 6] >> (c & 63u)) & 1ULL) != 0ULL;
        }
    };
    struct ChkEdgeView {
        const Wh3CodeStatic* self = nullptr;
        inline uint32_t operator[](uint32_t idx) const noexcept {
            if constexpr (!IsRing) {
                return self->chk_edges_u16[idx];
            } else {
                uint32_t lo = 0u, hi = self->p.s_checks;
                while (lo + 1u < hi) {
                    const uint32_t mid = (lo + hi) >> 1;
                    if (self->chk_row_off[mid] <= idx) lo = mid;
                    else hi = mid;
                }
                const uint16_t rsl = static_cast<uint16_t>(0x8000u | (lo / self->p.c_per_slot));
                return self->decode_rsl_edge16(rsl, self->chk_edges_u16[idx]);
            }
        }
    };

    uint64_t*       is_perm_bits;   // [(n_b + 63) / 64] 1-bit permanent bitmap
    PermBitView     is_perm;        // Read-only bit-index view for white-box witness tests (`0 B` array!)
    ColIdx*         perm_cols;      // [p_pool]
    ColIdx          sorted_perm[128];

    // Active pool indexing:
    //   - Flat (!IsRing): O(1) branchless word-prefix + popcnt unranking over `is_perm_bits` (`0 B` flat_act_cols!)
    //   - Ring (IsRing) : slot_k_off[0..L_slots], slot_act_off[0..L_slots], slot_act_cols[0..n_b-p_pool-1]
    uint32_t        flat_pool_len;
    uint8_t         perm_prefix[1025];
    uint32_t*       slot_k_off;     // [L_slots + 1]
    uint32_t*       slot_act_off;   // [L_slots + 1]
    ColIdx*         slot_act_cols;  // [n_b - p_pool]

    // Prebuilt s_checks LDPC check rows CSR (uint16_t direct col on R1, uint16_t window-relative on R2; WH3_PH_PRE_S2 on Decoder!)
    uint32_t*       chk_row_off;    // [s_checks + 1]
    uint16_t*       chk_edges_u16;  // [2 * n_b]
    ChkEdgeView     chk_edges;      // Read-only decoded column view for white-box KAT tests (`0 B` array!)

    inline bool is_col_perm(uint32_t c) const noexcept {
        return ((is_perm_bits[c >> 6] >> (c & 63u)) & 1ULL) != 0ULL;
    }

    inline uint32_t src_slot(uint32_t c) const noexcept {
        if constexpr (!IsRing) {
            (void)c;
            return 0u;
        } else {
            return ((p.K % p.L_slots) == 0u)
                ? (c / (p.K / p.L_slots))
                : static_cast<uint32_t>((static_cast<uint64_t>(c) * p.L_slots) / p.K);
        }
    }

    inline ColIdx map_flat_act_col(uint32_t idx) const noexcept {
        const uint32_t w0  = idx >> 6;
        const uint32_t a1  = ((w0 + 1u) << 6) - static_cast<uint32_t>(perm_prefix[w0 + 1u]);
        const uint32_t a2  = ((w0 + 2u) << 6) - static_cast<uint32_t>(perm_prefix[w0 + 2u]);
        const uint32_t w   = w0 + static_cast<uint32_t>(a1 <= idx) + static_cast<uint32_t>(a2 <= idx);
        const uint32_t rem = idx - ((w << 6) - static_cast<uint32_t>(perm_prefix[w]));
        const uint64_t m   = is_perm_bits[w];
        if (m == 0ULL) return static_cast<ColIdx>((w << 6) + rem);
        if ((m & (m - 1ULL)) == 0ULL) {
            const uint32_t b = wh3_ctz64(m);
            return static_cast<ColIdx>((w << 6) + rem + static_cast<uint32_t>(rem >= b));
        }
        uint32_t bit = rem;
        for (;;) {
            const uint32_t p_before = wh3_popcnt64(m & ((1ULL << bit) - 1ULL));
            const uint32_t next_bit = rem + p_before;
            if (next_bit == bit && ((m >> bit) & 1ULL) == 0ULL) break;
            bit = (next_bit > bit) ? next_bit : (bit + 1u);
        }
        return static_cast<ColIdx>((w << 6) + bit);
    }

    inline uint16_t encode_edge16(uint32_t sys_base_sl, uint32_t chk_base_sl, uint32_t col) const noexcept {
        if constexpr (!IsRing) {
            (void)sys_base_sl; (void)chk_base_sl;
            return static_cast<uint16_t>(col);
        } else {
            const uint32_t mask = p.L_slots - 1u;
            if (col < p.K) {
                for (uint32_t d_sl = 0u; d_sl < 4u; ++d_sl) {
                    const uint32_t sl  = (sys_base_sl + d_sl) & mask;
                    const uint32_t beg = slot_k_off[sl];
                    const uint32_t off = col - beg;
                    if (off < slot_k_off[sl + 1u] - beg) {
                        return static_cast<uint16_t>((d_sl << 13) | off);
                    }
                }
                for (uint32_t j = 0u; j < p.p_pool; ++j) {
                    if (static_cast<uint32_t>(perm_cols[j]) == col) return static_cast<uint16_t>(0xFF80u | j);
                }
                return 0xFF80u;
            }
            const uint32_t rem = col - p.K;
            for (uint32_t d_sl = 0u; d_sl < 4u; ++d_sl) {
                const uint32_t sl  = (chk_base_sl + d_sl) & mask;
                const uint32_t loc = rem - sl * p.c_per_slot;
                if (loc < p.c_per_slot) {
                    return static_cast<uint16_t>(0x8000u | (d_sl << 13) | loc);
                }
            }
            return 0x8000u;
        }
    }

    inline uint32_t decode_edge16(uint32_t sys_base_sl, uint32_t chk_base_sl, uint16_t e16) const noexcept {
        if constexpr (!IsRing) {
            (void)sys_base_sl; (void)chk_base_sl;
            return static_cast<uint32_t>(e16);
        } else {
            if (e16 >= 0xFF80u) {
                return static_cast<uint32_t>(perm_cols[e16 & 0x7Fu]);
            }
            const uint32_t mask = p.L_slots - 1u;
            if ((e16 & 0x8000u) == 0u) {
                const uint32_t sl = (sys_base_sl + (e16 >> 13)) & mask;
                return slot_k_off[sl] + (e16 & 0x1FFFu);
            }
            const uint32_t sl = (chk_base_sl + ((e16 >> 13) & 3u)) & mask;
            return p.K + sl * p.c_per_slot + (e16 & 0x1FFFu);
        }
    }

    inline void fill_rsl_bases(uint16_t rsl16, uint32_t b8[8]) const noexcept {
        if constexpr (IsRing) {
            const uint32_t mask   = p.L_slots - 1u;
            const uint32_t chk_sl = static_cast<uint32_t>(rsl16 & 0x7FFFu);
            const uint32_t sys_sl = ((rsl16 & 0x8000u) == 0u) ? chk_sl : ((chk_sl + p.L_slots - 3u) & mask);
            b8[0] = slot_k_off[(sys_sl + 0u) & mask];
            b8[1] = slot_k_off[(sys_sl + 1u) & mask];
            b8[2] = slot_k_off[(sys_sl + 2u) & mask];
            b8[3] = slot_k_off[(sys_sl + 3u) & mask];
            b8[4] = p.K + ((chk_sl + 0u) & mask) * p.c_per_slot;
            b8[5] = p.K + ((chk_sl + 1u) & mask) * p.c_per_slot;
            b8[6] = p.K + ((chk_sl + 2u) & mask) * p.c_per_slot;
            b8[7] = p.K + ((chk_sl + 3u) & mask) * p.c_per_slot;
        } else {
            (void)rsl16;
            for (int i = 0; i < 8; ++i) b8[i] = 0u;
        }
    }

    inline uint32_t decode_b8_edge16(const uint32_t b8[8], uint16_t e16) const noexcept {
        if constexpr (!IsRing) {
            (void)b8;
            return static_cast<uint32_t>(e16);
        } else {
            return (e16 < 0xFF80u)
                ? (b8[e16 >> 13] + (e16 & 0x1FFFu))
                : static_cast<uint32_t>(perm_cols[e16 & 0x7Fu]);
        }
    }

    inline uint16_t encode_rsl_edge16(uint16_t rsl16, uint32_t col) const noexcept {
        if constexpr (!IsRing) {
            (void)rsl16;
            return static_cast<uint16_t>(col);
        } else {
            const uint32_t chk_sl = static_cast<uint32_t>(rsl16 & 0x7FFFu);
            const uint32_t sys_sl = ((rsl16 & 0x8000u) == 0u)
                ? chk_sl
                : ((chk_sl + p.L_slots - 3u) & (p.L_slots - 1u));
            return encode_edge16(sys_sl, chk_sl, col);
        }
    }

    inline uint32_t decode_rsl_edge16(uint16_t rsl16, uint16_t e16) const noexcept {
        if constexpr (!IsRing) {
            (void)rsl16;
            return static_cast<uint32_t>(e16);
        } else {
            const uint32_t chk_sl = static_cast<uint32_t>(rsl16 & 0x7FFFu);
            const uint32_t sys_sl = ((rsl16 & 0x8000u) == 0u)
                ? chk_sl
                : ((chk_sl + p.L_slots - 3u) & (p.L_slots - 1u));
            return decode_edge16(sys_sl, chk_sl, e16);
        }
    }
};

inline void wh3_cpu_relax() noexcept {
#if defined(_MSC_VER)
# if defined(_M_X64) || defined(_M_IX86)
    _mm_pause();
# elif defined(_M_ARM64)
    __yield();
# endif
#elif defined(__x86_64__) || defined(__i386__)
    __asm__ volatile("pause" ::: "memory");
#elif defined(__aarch64__)
    __asm__ volatile("yield" ::: "memory");
#endif
}

inline void wh3_prefetch_r(const void* p) noexcept {
#if defined(__GNUC__) || defined(__clang__)
    __builtin_prefetch(p, 0, 1);
#elif defined(_MSC_VER) && (defined(_M_X64) || defined(_M_IX86))
    _mm_prefetch(static_cast<const char*>(p), _MM_HINT_T2);
#else
    (void)p;
#endif
}

inline void wh3_prefetch_w(const void* p) noexcept {
#if defined(__GNUC__) || defined(__clang__)
    __builtin_prefetch(p, 1, 1);
#elif defined(_MSC_VER) && (defined(_M_X64) || defined(_M_IX86))
    _mm_prefetch(static_cast<const char*>(p), _MM_HINT_T2);
#else
    (void)p;
#endif
}

inline uint32_t wh3_atomic_load_u32(uint32_t* p, std::memory_order ord) noexcept {
    return std::atomic_ref<uint32_t>(*p).load(ord);
}
inline void wh3_atomic_store_u32(uint32_t* p, uint32_t v, std::memory_order ord) noexcept {
    std::atomic_ref<uint32_t>(*p).store(v, ord);
}
inline uint32_t wh3_atomic_fetch_add_u32(uint32_t* p, uint32_t v, std::memory_order ord) noexcept {
    return std::atomic_ref<uint32_t>(*p).fetch_add(v, ord);
}
inline uint32_t wh3_atomic_fetch_sub_u32(uint32_t* p, uint32_t v, std::memory_order ord) noexcept {
    return std::atomic_ref<uint32_t>(*p).fetch_sub(v, ord);
}
inline uint32_t wh3_atomic_fetch_or_u32(uint32_t* p, uint32_t v, std::memory_order ord) noexcept {
    return std::atomic_ref<uint32_t>(*p).fetch_or(v, ord);
}

inline void wh3_wave_caps_for_k(uint32_t K, bool is_ring, uint32_t& out_max_waves, uint32_t& out_max_tasks) noexcept {
    if (is_ring) {
        out_max_waves = 1024u;
        out_max_tasks = 8192u;
    } else if (K < 4096u) {
        out_max_waves = 16u;
        out_max_tasks = 128u;
    } else {
        out_max_waves = 64u;
        out_max_tasks = 512u;
    }
}

inline void wh3_r1_miss_cache_caps(
    uint32_t K,
    bool is_ring,
    bool is_decoder,
    uint32_t& out_rows,
    uint32_t& out_edges) noexcept
{
    if (is_ring || !is_decoder) {
        out_rows  = 0u;
        out_edges = 0u;
        return;
    }
    if (K < 1024u) {
        out_rows  = K;
        out_edges = 11u * K + 256u;
    } else if (K < 4096u) {
        out_rows  = (K * 52u) / 100u + 16u;
        out_edges = 9u * out_rows + 256u;
    } else if (K <= 16384u) {
        out_rows  = K / 5u;
        out_edges = 9u * out_rows + 512u;
    } else {
        out_rows  = (K * 55u) / 100u + 32u;
        out_edges = 9u * out_rows + 1024u;
    }
}

inline size_t wh3_r1_miss_cache_bytes(uint32_t row_cap, uint32_t edge_cap) noexcept {
    if (row_cap == 0u) return 0u;
    return Wh3Arena::align_up(
        static_cast<size_t>(row_cap) * sizeof(uint64_t) +
        static_cast<size_t>(row_cap) * sizeof(uint32_t) +
        static_cast<size_t>(row_cap + 1u) * sizeof(uint32_t) +
        static_cast<size_t>(edge_cap) * sizeof(uint16_t), 64u);
}

template <typename ColIdx, bool IsRing>
struct Wh3SolveWorkspace {
    uint32_t  max_workers;
    uint32_t  strip_cap;
    uint32_t  q_cap;
    bool      small_rows;      // true when p.max_rows <= 65535 (uint16_t row indices!)

    // Dynamic packet CSR (WH3_PH_S10 | WH3_PH_S11A | WH3_PH_S11B; 0 B in S12/S13/S2!)
    uint32_t* row_edge_off;    // [max_rx + 1]
    uint16_t* pkt_csr_u16;     // [max_edges]
    uint64_t* row_init_tag;    // [max_rx] ONLY when b_dummy > 0 (`nullptr` = 0 B for all K >= 4,096!)

    // Peel & Inactivation output + packed linear off-diagonal peel & residual tapes (WH3_PH_S11B..WH3_PH_S2)
    uint32_t  p0_count;
    uint32_t  u_count;
    uint32_t  q_count;
    uint32_t  d_defic;
    uint32_t* piv_row32;       // [n_b] when !small_rows
    uint16_t* piv_row16;       // [n_b] when small_rows
    uint16_t* piv_rsl;         // [n_b] on IsRing (row chk_base_sl in 0..L_slots-1)
    ColIdx*   piv_col;         // [n_b]
    ColIdx*   inact_cols;      // [u_cap]
    uint32_t* res_rows;        // [q_cap]
    uint16_t* res_rsl;         // [q_cap] on IsRing
    uint16_t* peel_deg;        // [n_b]
    uint16_t* res_deg;         // [q_cap]
    uint16_t* packed_edges_u16;// [s2_edge_cap]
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

    // Compact uint16_t M4RI (k = 6) panel forward LU + sparse back-sub tape (bank-switch escape `(w16 & 63) == 0`!)
    uint32_t  rank_count;
    uint32_t  lu_tape_len;
    uint32_t  bsub_tape_end;
    uint16_t* lu_tape;          // [max_lu_ops]
    uint32_t  bres_words;
    uint32_t  bres_cap_words;
    // Stage-1.2-only echelon workspace (WH3_PH_S12 ONLY -> 0 B in Stage 2!):
    uint64_t* bres_echelon;     // [bres_cap_words]
    uint32_t* bres_row_off;     // [u_cap]
    uint16_t* bres_row_w0;      // [u_cap]
    uint16_t* bres_row_wlen;    // [u_cap]
    uint32_t* echelon_phys_row; // [u_cap]
    uint32_t* echelon_piv_col;  // [u_cap]
    int32_t*  inact_piv_row;    // [u_cap]
    uint32_t  free_inact_cols[WH3_MAX_DEFIC];
    uint32_t  left_row_count;
    uint32_t  left_res_rows[WH3_MAX_LEFT_ROWS];

    // Column affine maps: `total_tag[n_b]` + compact `inact_free[u_cap]` (`total_free[n_b]` = 0 B in Stage 2!)
    uint64_t* total_tag;        // [n_b]
    uint64_t* inact_free;       // [u_cap]

    // Externalized sized closure inverses (WH3_PH_S13 | WH3_PH_S2; `Mtail_inv == nullptr` = 0 B when tail_bytes == 0!)
    uint32_t  n_close_vars;
    uint32_t  n_close_rows;
    uint64_t* close_c_buf;      // [3 * max_c_rows] (WH3_PH_S12 | WH3_PH_S13)
    uint32_t  close_piv_rows64[WH3_MAX_CLOSE_VAR];
    uint64_t* M64_inv;          // [max_close_vars * max_close_vars]
    uint32_t  close_piv_rows_tail[WH3_MAX_CLOSE_VAR];
    Wh3U128*  Mtail_inv;        // [max_close_vars * max_close_vars] ONLY when has_tail

    // Explicit audited phase-disjoint transient scratch slabs (overlaid automatically by Wh3LayoutPlanner!):
    uint8_t*  s10_slab;
    size_t    s10_slab_bytes;
    uint8_t*  work_slab;        // Alias to s10_slab for white-box `wh3_init_code_static` witness tests
    size_t    work_slab_bytes;  // Alias to s10_slab_bytes
    uint8_t*  s11_slab;
    size_t    s11_slab_bytes;
    uint8_t*  s12_slab;
    size_t    s12_slab_bytes;
    uint8_t*  s13_slab;
    size_t    s13_slab_bytes;
    uint8_t*  s2_slab;
    size_t    s2_slab_bytes;
    size_t    worker_slice_bytes;
    uint32_t  s2_n_peel_w;
    uint32_t  s2_n_sk_w;
    uint32_t  s2_n_fin_w;
    uint32_t  s2_max_gph;
    uint32_t  s2_cache_row_cap;
    uint32_t  s2_cache_edge_cap;

    inline uint32_t get_piv_row(uint32_t t) const noexcept {
        return small_rows ? static_cast<uint32_t>(piv_row16[t]) : piv_row32[t];
    }
    inline void set_piv_row(uint32_t t, uint32_t r) noexcept {
        if (small_rows) piv_row16[t] = static_cast<uint16_t>(r);
        else            piv_row32[t] = r;
    }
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
            out_strip_cap   = (p.K <= 16384u && std_bytes >= 256u) ? 256u : 128u;
            out_eff_workers = 1u;
            return;
        }
        out_strip_cap = 64u;
        const uint32_t tot_strips = ((std_bytes + 63u) / 64u) + ((tb > 0u) ? 1u : 0u);
        uint32_t cap_w = (req_workers > 1u) ? ((tot_strips < req_workers) ? tot_strips : req_workers) : 1u;
        out_eff_workers = (cap_w > 0u) ? cap_w : 1u;
    } else {
        // Budget Decoder `strip_cap` strictly from `remaining_budget(K, S)` (1T == 63T arena size!):
        //   - R1 (`L_slots == 1`, `K <= 60,000`): 32B YMM strip (`<= 1.18x` 1K, `<= 1.072x` 16K, `<= 1.059x` 60K!)
        //   - R2 (`L_slots > 1`, `262K, 1M`): full 64B ZMM strip (`<= 1.092x` 262K, `<= 1.093x` 1M!)
        if (p.L_slots <= 1u && std_bytes >= 32u) {
            out_strip_cap = 32u;
        } else {
            out_strip_cap = 64u;
        }
        out_eff_workers = (req_workers > 1u) ? ((req_workers < 64u) ? req_workers : 64u) : 1u;
    }
}

inline constexpr size_t WH3_MISS_TILE_ROWS  = 256u;
inline constexpr size_t WH3_MISS_TILE_EDGES = 8192u;
inline constexpr size_t WH3_R2_PEEL_TILE_E  = 16384u + 64u;

template <typename ColIdx>
inline size_t wh3_miss_tile_scratch_bytes() noexcept {
    return Wh3Arena::align_up(
        WH3_MISS_TILE_ROWS * sizeof(uint32_t) +
        (WH3_MISS_TILE_ROWS + 1u) * sizeof(uint32_t) +
        WH3_MISS_TILE_EDGES * sizeof(ColIdx) +
        WH3_MISS_TILE_ROWS * sizeof(uint64_t), 64u);
}

template <typename ColIdx, bool IsRing>
bool wh3_layout_sparse_common(
    const Wh3SparseParams& p,
    uint32_t max_workers,
    uint32_t strip_cap,
    bool has_tail,
    bool is_decoder,
    Wh3LayoutPlanner& plan,
    Wh3CodeStatic<ColIdx, IsRing>* code,
    Wh3SolveWorkspace<ColIdx, IsRing>* ws,
    uint32_t S = 64u) noexcept
{
    const uint32_t chk_edge_cap   = 2u * p.n_b;
    const uint32_t q_cap          = p.u_cap + (p.max_rx - p.K) + 16u;
    const uint32_t bres_words     = (p.u_cap + 63u) / 64u;
    const uint32_t bres_cap_words = 32u * bres_words * (bres_words + 1u);
    const bool     small_rows     = (!IsRing && p.max_rows <= 65535u);
    uint32_t max_pw = 0u, max_pt = 0u;
    wh3_wave_caps_for_k(p.K, IsRing, max_pw, max_pt);

    // 1. Decreasing lifetime-span Bridge-First layout (`WH3_PH_ALL` -> `ph_piv..ph_s13s2` -> `PRE_S2`/transients):
    //    Packs all Stage-2-surviving arrays at `[0 .. BridgeEnd)` so `[BridgeEnd .. Peak)` overlays 100% hole-free!
    if (!plan.alloc(code ? &code->is_perm_bits : nullptr, (p.n_b + 63u) / 64u, WH3_PH_ALL)) return false;
    if (!plan.alloc(code ? &code->perm_cols : nullptr, p.p_pool, WH3_PH_ALL)) return false;
    if constexpr (IsRing) {
        if (!plan.alloc(code ? &code->slot_k_off : nullptr, p.L_slots + 1u, WH3_PH_ALL)) return false;
        if (!plan.alloc(code ? &code->slot_act_off : nullptr, p.L_slots + 1u, WH3_PH_ALL)) return false;
        if (!plan.alloc(code ? &code->slot_act_cols : nullptr, p.n_b - p.p_pool, WH3_PH_ALL)) return false;
    } else if (code != nullptr) {
        code->slot_k_off    = nullptr;
        code->slot_act_off  = nullptr;
        code->slot_act_cols = nullptr;
    }

    // 2. Compiled solve plan arrays (live across S11A..S2 on Decoder; cached across warm encode_block on Encoder!):
    const uint32_t ph_piv   = is_decoder ? (WH3_PH_S11A | WH3_PH_S11B | WH3_PH_S12 | WH3_PH_S13 | WH3_PH_S2) : WH3_PH_ALL;
    const uint32_t ph_pack  = is_decoder ? (WH3_PH_S11B | WH3_PH_S12  | WH3_PH_S13 | WH3_PH_S2) : WH3_PH_ALL;
    const uint32_t ph_s12s2 = is_decoder ? (WH3_PH_S12  | WH3_PH_S13  | WH3_PH_S2) : WH3_PH_ALL;
    const uint32_t ph_s13s2 = is_decoder ? (WH3_PH_S13  | WH3_PH_S2) : WH3_PH_ALL;

    if (small_rows) {
        if (!plan.alloc(ws ? &ws->piv_row16 : nullptr, p.n_b, ph_piv)) return false;
        if (ws != nullptr) ws->piv_row32 = nullptr;
    } else {
        if (!plan.alloc(ws ? &ws->piv_row32 : nullptr, p.n_b, ph_piv)) return false;
        if (ws != nullptr) ws->piv_row16 = nullptr;
    }
    if constexpr (IsRing) {
        if (!plan.alloc(ws ? &ws->piv_rsl : nullptr, p.n_b, ph_piv)) return false;
        if (!plan.alloc(ws ? &ws->res_rsl : nullptr, q_cap, ph_piv)) return false;
    } else if (ws != nullptr) {
        ws->piv_rsl = nullptr;
        ws->res_rsl = nullptr;
    }
    if (!plan.alloc(ws ? &ws->piv_col : nullptr, p.n_b, ph_piv)) return false;
    if (!plan.alloc(ws ? &ws->inact_cols : nullptr, p.u_cap, ph_piv)) return false;
    if (!plan.alloc(ws ? &ws->res_rows : nullptr, q_cap, ph_piv)) return false;
    if (!plan.alloc(ws ? &ws->wave_task_base : nullptr, max_pw + 1u, ph_piv)) return false;
    if (!plan.alloc(ws ? &ws->task_t_beg : nullptr, max_pt + 1u, ph_piv)) return false;
    if (!plan.alloc(ws ? &ws->task_pe_off : nullptr, max_pt + 1u, ph_piv)) return false;
    if (!plan.alloc(ws ? &ws->task_ccd : nullptr, max_pt, ph_piv)) return false;

    if (!plan.alloc(ws ? &ws->peel_deg : nullptr, p.n_b, ph_pack)) return false;
    if (!plan.alloc(ws ? &ws->res_deg : nullptr, q_cap, ph_pack)) return false;
    if (!plan.alloc(ws ? &ws->packed_edges_u16 : nullptr, p.s2_edge_cap, ph_pack)) return false;

    if (!plan.alloc(ws ? &ws->has_dep_bits : nullptr, (p.n_b + 63u) / 64u, ph_s12s2)) return false;
    if (!plan.alloc(ws ? &ws->lu_tape : nullptr, p.max_lu_ops, ph_s12s2)) return false;
    if (!plan.alloc(ws ? &ws->total_tag : nullptr, p.n_b, ph_s12s2)) return false;
    if (!plan.alloc(ws ? &ws->inact_free : nullptr, p.u_cap, ph_s12s2)) return false;

    const size_t max_c_rows      = WH3_CLOSURE_B0 + static_cast<size_t>(p.max_left_rows) + WH3_CLOSURE_H + 8u;
    const size_t close_mat_elems = static_cast<size_t>(p.max_close_vars) * p.max_close_vars;
    if (!plan.alloc(ws ? &ws->M64_inv : nullptr, close_mat_elems, ph_s13s2)) return false;
    if (has_tail) {
        if (!plan.alloc(ws ? &ws->Mtail_inv : nullptr, close_mat_elems, ph_s13s2)) return false;
    } else if (ws != nullptr) {
        ws->Mtail_inv = nullptr;
    }

    // 3. Compute all transient scratch slab sizes (`s10`, `s11`, `s12`, `s13`, `s2`), then allocate in exact
    //    zero-fragmentation interval order (`s2_slab` -> `s11_slab` -> `ph_pkt_csr` -> `S12` -> `S13` -> `S10` -> `PRE_S2`)!
    size_t s10 = 0u;
    const uint32_t h_pair = wh3_bit_ceil32(2u * p.K + 64u);
    if (!Wh3Arena::add_bytes_checked(s10, h_pair, sizeof(uint64_t))) return false;
    if (!Wh3Arena::add_bytes_checked(s10, 3u * static_cast<size_t>(p.s_checks), sizeof(uint32_t))) return false;
    if (!Wh3Arena::add_bytes_checked(s10, 3u * static_cast<size_t>(p.L_slots + 8u), sizeof(uint32_t))) return false;
    if (!Wh3Arena::add_bytes_checked(s10, 2u * static_cast<size_t>(p.n_b) + static_cast<size_t>(p.L_slots) * (2u * p.b_ceil + 64u), sizeof(uint32_t))) return false;
    if (!Wh3Arena::add_bytes_checked(s10, 2u * static_cast<size_t>(p.K), sizeof(uint32_t))) return false;
    s10 = Wh3Arena::align_up(s10 + 1024u, 64u);

    size_t s11 = 0u;
    const size_t row_idx_sz = small_rows ? sizeof(uint16_t) : sizeof(uint32_t);
    if (!Wh3Arena::add_bytes_checked(s11, p.n_b + 1u, sizeof(uint32_t))) return false; // col_start
    if (!Wh3Arena::add_bytes_checked(s11, static_cast<size_t>(p.max_edges) + 2u * static_cast<size_t>(p.n_b) + 8u, row_idx_sz)) return false; // col_edges
    if (!Wh3Arena::add_bytes_checked(s11, p.max_rows, sizeof(uint64_t))) return false; // row_state
    if (!Wh3Arena::add_bytes_checked(s11, p.n_b, sizeof(uint8_t))) return false;       // col_state
    if (!Wh3Arena::add_bytes_checked(s11, 2u * static_cast<size_t>(p.max_rows) + 16u, row_idx_sz)) return false; // fifo + deg2_q
    if (!Wh3Arena::add_bytes_checked(s11, 4u * static_cast<size_t>(p.L_slots) + 64u, sizeof(uint32_t))) return false; // bkt_off

    size_t s11_wave = 0u;
    if (!Wh3Arena::add_bytes_checked(s11_wave, 2u * static_cast<size_t>(p.n_b), sizeof(uint32_t))) return false; // col_wave + piv_key
    if (!Wh3Arena::add_bytes_checked(s11_wave, p.n_b, row_idx_sz)) return false; // tmp_pr
    if (!Wh3Arena::add_bytes_checked(s11_wave, p.n_b, sizeof(ColIdx))) return false; // tmp_pc
    if constexpr (IsRing) {
        if (!Wh3Arena::add_bytes_checked(s11_wave, p.n_b, sizeof(uint16_t))) return false; // tmp_rsl
    }
    const size_t wbkt_cap = IsRing ? 32768u : 4096u;
    if (!Wh3Arena::add_bytes_checked(s11_wave, wbkt_cap, sizeof(uint32_t))) return false; // wbkt_off
    if (s11_wave > s11) s11 = s11_wave;
    s11 = Wh3Arena::align_up(s11 + 1024u, 64u);

    const uint32_t bwords_max = (p.u_cap + 63u) / 64u;
    size_t s12_base = 0u;
    if (!Wh3Arena::add_bytes_checked(s12_base, static_cast<size_t>(q_cap) * bwords_max + 8u, sizeof(uint64_t))) return false;
    size_t s12a = s12_base;
    const size_t col_u64_stride = static_cast<size_t>((p.n_b + 7u) & ~7u);
    const size_t s12_col_bytes  = is_decoder ? (IsRing ? (4u * sizeof(uint64_t)) : sizeof(uint64_t)) : 64u;
    if (!Wh3Arena::add_bytes_checked(s12a, col_u64_stride, s12_col_bytes)) return false;
    if constexpr (IsRing) {
        if (!is_decoder) {
            if (!Wh3Arena::add_bytes_checked(s12a, WH3_R2_PEEL_TILE_E, sizeof(uint32_t))) return false;
        }
    }
    size_t s12b = s12_base;
    if (!Wh3Arena::add_bytes_checked(s12b, q_cap + 16u, sizeof(uint64_t))) return false;
    if (!Wh3Arena::add_bytes_checked(s12b, 4u * (static_cast<size_t>(q_cap) + 16u), sizeof(uint32_t))) return false;
    if (!Wh3Arena::add_bytes_checked(s12b, 64u * static_cast<size_t>(bwords_max + 2u), sizeof(uint64_t))) return false;
    if (!Wh3Arena::add_bytes_checked(s12b, p.u_cap + 16u, sizeof(uint64_t))) return false;
    const uint32_t max_sk_slices = (p.n_b >= 16384u) ? 16u : 0u;
    if (!Wh3Arena::add_bytes_checked(s12b, (2u + 2u * max_sk_slices) * WH3_SKETCH_BKTS + 16u, sizeof(uint64_t))) return false;
    if (!Wh3Arena::add_bytes_checked(s12b, 2u * static_cast<size_t>(p.n_b) + 16u, sizeof(uint64_t))) return false;
    const size_t s12 = Wh3Arena::align_up(((s12a > s12b) ? s12a : s12b) + 1024u, 64u);

    const size_t max_c_stride = static_cast<size_t>(p.max_close_vars) + 8u;
    const size_t elem_sz      = has_tail ? sizeof(Wh3U128) : sizeof(uint64_t);
    const size_t s13          = Wh3Arena::align_up(
        max_c_rows * max_c_stride * elem_sz +
        16u * max_c_stride * sizeof(uint64_t) +
        4u * max_c_rows * sizeof(uint64_t) + 2048u, 64u);

    uint32_t nl_s = 0u, tb_s = 0u;
    wh3_split_sparse_lanes(S, nl_s, tb_s);
    const uint32_t num_strips   = static_cast<uint32_t>(((nl_s * 8u + strip_cap - 1u) / strip_cap) + ((tb_s > 0u) ? 1u : 0u));
    const size_t close_rhs_rows = max_c_rows;
    const size_t close_tot_rows = close_rhs_rows + 2u * static_cast<size_t>(p.max_close_vars) + 64u;
    const size_t r2_tile_bytes  = IsRing ? Wh3Arena::align_up(WH3_R2_PEEL_TILE_E * sizeof(uint32_t), 64u)
                                         : (small_rows ? Wh3Arena::align_up(512u * sizeof(uint32_t), 64u) : 0u);
    const size_t lu_ops_bytes   = Wh3Arena::align_up(static_cast<size_t>(q_cap + 16u) * sizeof(uint32_t), 64u);
    uint32_t n_peel_w = 1u, n_sk = 1u, n_fin_w = 1u, max_gph = 0u;
    uint32_t cache_r_cap = 0u, cache_e_cap = 0u;
    wh3_r1_miss_cache_caps(p.K, IsRing, is_decoder, cache_r_cap, cache_e_cap);
    const size_t cache_bytes = wh3_r1_miss_cache_bytes(cache_r_cap, cache_e_cap);
    size_t s2 = 0u, w_slice = 0u;
    if (!is_decoder) {
        size_t w_no_x = 0u;
        if (!Wh3Arena::add_bytes_checked(w_no_x, q_cap, strip_cap)) return false;
        if (!Wh3Arena::add_bytes_checked(w_no_x, WH3_SKETCH_BKTS, strip_cap)) return false;
        if (!Wh3Arena::add_bytes_checked(w_no_x, 16u * 16u, strip_cap)) return false;
        if (!Wh3Arena::add_bytes_checked(w_no_x, close_tot_rows, strip_cap)) return false;
        w_no_x = Wh3Arena::align_up(w_no_x + r2_tile_bytes + lu_ops_bytes + 512u, 64u);
        w_slice = w_no_x;

        if (max_workers > (~size_t(0)) / w_no_x) return false;
        s2 = static_cast<size_t>(max_workers) * w_no_x;

        const size_t prep_bytes = static_cast<size_t>(p.n_b + p.b_dummy) * S;
        if (p.L_slots <= 1u) {
            if (max_workers <= 1u) {
                size_t s2_r1 = 0u;
                if (!Wh3Arena::add_bytes_checked(s2_r1, p.n_b, strip_cap)) return false;
                if (!Wh3Arena::add_bytes_checked(s2_r1, 1u, w_no_x)) return false;
                if (s2_r1 > s2) s2 = s2_r1;
            } else if (prep_bytes > (8u << 20)) {
                size_t w_with_x = w_no_x;
                if (!Wh3Arena::add_bytes_checked(w_with_x, p.n_b, strip_cap)) return false;
                w_with_x = Wh3Arena::align_up(w_with_x, 64u);
                w_slice = w_with_x;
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
        // Worker-count-independent Decoder Stage 2 (`1T == 63T` arena bytes!):
        const uint32_t r2_sec = ((p.L_slots / 8u) < 16u) ? (((p.L_slots / 8u) >= 4u) ? (p.L_slots / 8u) : 4u) : 16u;
        n_peel_w = IsRing ? r2_sec : ((p.K >= 4096u) ? 8u : 1u);
        n_sk     = IsRing ? ((r2_sec < 8u) ? r2_sec : 8u) : ((p.K > 16384u) ? 4u : ((p.K >= 4096u) ? 2u : 1u));
        n_fin_w  = IsRing ? ((p.K > 524288u) ? 28u : 12u) : ((p.K > 16384u) ? 8u : ((p.K >= 4096u) ? 4u : 1u));
        max_gph  = (p.K >= 4096u) ? (num_strips * (7u + 3u * max_pw)) : 0u;
        if (!Wh3Arena::add_bytes_checked(s2, p.n_b, strip_cap)) return false;          // strip_X
        if (!Wh3Arena::add_bytes_checked(s2, q_cap, strip_cap)) return false;          // strip_res
        if (!Wh3Arena::add_bytes_checked(s2, 16u * 16u, strip_cap)) return false;      // tag16x16
        if (!Wh3Arena::add_bytes_checked(s2, close_tot_rows, strip_cap)) return false; // close + gray_tab
        if (max_gph > 0u) {
            if (!Wh3Arena::add_bytes_checked(s2, max_gph, sizeof(uint32_t))) return false; // TSan-clean ph_words!
        }
        s2 += lu_ops_bytes;
        const size_t sub_peel = static_cast<size_t>(n_peel_w) * r2_tile_bytes;
        const size_t sub_sk   = Wh3Arena::align_up(static_cast<size_t>(n_sk) * WH3_SKETCH_BKTS * strip_cap, 64u);
        const size_t sub_fin  = static_cast<size_t>(n_fin_w) * wh3_miss_tile_scratch_bytes<ColIdx>();
        size_t sub_mx = sub_peel;
        if (sub_sk  > sub_mx) sub_mx = sub_sk;
        if (sub_fin > sub_mx) sub_mx = sub_fin;
        s2 = Wh3Arena::align_up(s2 + sub_mx + cache_bytes + 512u, 64u);
        w_slice = s2;
    }

    // Place in non-fragmenting phase order (`S2` -> `S10` -> `S11A` -> `S10|S11A|S11B` -> `S12` -> `S13` -> `PRE_S2`):
    if (!plan.alloc(ws ? &ws->s2_slab : nullptr, s2, WH3_PH_S2)) return false;
    if (!plan.alloc(ws ? &ws->s10_slab : nullptr, s10, WH3_PH_S10)) return false;
    if (!plan.alloc(ws ? &ws->s11_slab : nullptr, s11, WH3_PH_S11A)) return false;

    const uint32_t ph_pkt_csr = WH3_PH_S10 | WH3_PH_S11A | WH3_PH_S11B;
    if (!plan.alloc(ws ? &ws->row_edge_off : nullptr, p.max_rx + 1u, ph_pkt_csr)) return false;
    if (!plan.alloc(ws ? &ws->pkt_csr_u16 : nullptr, p.max_edges, ph_pkt_csr)) return false;

    if (!plan.alloc(ws ? &ws->bres_echelon : nullptr, bres_cap_words, WH3_PH_S12)) return false;
    if (!plan.alloc(ws ? &ws->bres_row_off : nullptr, p.u_cap, WH3_PH_S12)) return false;
    if (!plan.alloc(ws ? &ws->bres_row_w0 : nullptr, p.u_cap, WH3_PH_S12)) return false;
    if (!plan.alloc(ws ? &ws->bres_row_wlen : nullptr, p.u_cap, WH3_PH_S12)) return false;
    if (!plan.alloc(ws ? &ws->echelon_phys_row : nullptr, p.u_cap, WH3_PH_S12)) return false;
    if (!plan.alloc(ws ? &ws->echelon_piv_col : nullptr, p.u_cap, WH3_PH_S12)) return false;
    if (!plan.alloc(ws ? &ws->inact_piv_row : nullptr, p.u_cap, WH3_PH_S12)) return false;
    if (!plan.alloc(ws ? &ws->s12_slab : nullptr, s12, WH3_PH_S12)) return false;
    if (p.b_dummy > 0u) {
        if (!plan.alloc(ws ? &ws->row_init_tag : nullptr, p.max_rx, ph_pkt_csr | WH3_PH_S12)) return false;
    } else if (ws != nullptr) {
        ws->row_init_tag = nullptr;
    }

    if (!plan.alloc(ws ? &ws->s13_slab : nullptr, s13, WH3_PH_S13)) return false;
    if (!plan.alloc(ws ? &ws->close_c_buf : nullptr, 3u * max_c_rows, WH3_PH_S12 | WH3_PH_S13)) return false;

    const uint32_t ph_chk = is_decoder ? WH3_PH_PRE_S2 : WH3_PH_ALL;
    if (!plan.alloc(code ? &code->chk_row_off : nullptr, p.s_checks + 1u, ph_chk)) return false;
    if (!plan.alloc(code ? &code->chk_edges_u16 : nullptr, chk_edge_cap, ph_chk)) return false;
    if (code != nullptr) {
        code->is_perm.bits   = code->is_perm_bits;
        code->chk_edges.self = code;
    }

    if (ws != nullptr) {
        ws->max_workers        = max_workers;
        ws->strip_cap          = strip_cap;
        ws->q_cap              = q_cap;
        ws->small_rows         = small_rows;
        ws->max_peel_waves     = max_pw;
        ws->max_peel_tasks     = max_pt;
        ws->num_peel_waves     = 0u;
        ws->num_peel_tasks     = 0u;
        ws->bres_words         = bres_words;
        ws->bres_cap_words     = bres_cap_words;
        ws->s10_slab_bytes     = s10;
        ws->work_slab          = ws->s10_slab;
        ws->work_slab_bytes    = s10;
        ws->s11_slab_bytes     = s11;
        ws->s12_slab_bytes     = s12;
        ws->s13_slab_bytes     = s13;
        ws->s2_slab_bytes      = s2;
        ws->worker_slice_bytes = w_slice;
        ws->s2_n_peel_w        = n_peel_w;
        ws->s2_n_sk_w          = n_sk;
        ws->s2_n_fin_w         = n_fin_w;
        ws->s2_max_gph         = max_gph;
        ws->s2_cache_row_cap   = cache_r_cap;
        ws->s2_cache_edge_cap  = cache_e_cap;
    }
    return true;
}

template <typename ColIdx, bool IsRing>
inline bool wh3_layout_sparse_common(
    const Wh3SparseParams& p,
    uint32_t max_workers,
    uint32_t strip_cap,
    bool has_tail,
    bool is_decoder,
    Wh3Arena* arena,
    Wh3CodeStatic<ColIdx, IsRing>* code,
    Wh3SolveWorkspace<ColIdx, IsRing>* ws,
    size_t& out_bytes,
    uint32_t S = 64u) noexcept
{
    const size_t base_off = (arena != nullptr) ? Wh3Arena::align_up(arena->used, 64u) : 0u;
    if (arena != nullptr && base_off > arena->cap) return false;
    Wh3LayoutPlanner plan(
        (arena != nullptr) ? (arena->base + base_off) : nullptr,
        (arena != nullptr) ? (arena->cap - base_off) : 0u);
    if (!wh3_layout_sparse_common<ColIdx, IsRing>(p, max_workers, strip_cap, has_tail, is_decoder, plan, code, ws, S)) {
        return false;
    }
    size_t need = 0u;
    if (!plan.finalize(need)) return false;
    if (arena != nullptr) {
        if (need > arena->cap - base_off) return false;
        arena->used = base_off + need;
    }
    out_bytes += need;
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

    code.dtbl.init(p.fold_D0, p.K, p.n_b);

    const uint32_t perm_words = (p.n_b + 63u) / 64u;
    code.is_perm.bits   = code.is_perm_bits;
    code.chk_edges.self = &code;
    std::memset(code.is_perm_bits, 0, static_cast<size_t>(perm_words) * sizeof(uint64_t));
    for (uint32_t j = 0; j < p.p_pool; ++j) {
        uint32_t pc = static_cast<uint32_t>((static_cast<uint64_t>(j) * p.K) / p.p_pool);
        while (code.is_col_perm(pc)) {
            pc = (pc + 1u) % p.K;
        }
        code.is_perm_bits[pc >> 6] |= (1ULL << (pc & 63u));
        code.perm_cols[j]   = static_cast<ColIdx>(pc);
        code.sorted_perm[j] = static_cast<ColIdx>(pc);
    }
    if (p.p_pool > 1u) {
        std::sort(code.sorted_perm, code.sorted_perm + p.p_pool);
    }

    auto src_slot = [&](uint32_t c) noexcept -> uint32_t {
        return code.src_slot(c);
    };

    // P1-7: Enforce true `s10_slab_bytes` capacity (never unbounded (~size_t(0)) >> 1)!
    Wh3Arena tmp{work_slab, work_slab_bytes, 0u};

    if constexpr (!IsRing) {
        code.flat_pool_len = p.n_b - p.p_pool;
        uint32_t p_acc = 0u;
        for (uint32_t w = 0u; w <= 1024u; ++w) {
            code.perm_prefix[w] = static_cast<uint8_t>(p_acc);
            if (w < perm_words) {
                p_acc += wh3_popcnt64(code.is_perm_bits[w]);
            }
        }
    } else {
        for (uint32_t sl = 0; sl <= p.L_slots; ++sl) {
            code.slot_k_off[sl]   = 0u;
            code.slot_act_off[sl] = 0u;
        }
        for (uint32_t c = 0; c < p.K; ++c) {
            const uint32_t sl = src_slot(c);
            ++code.slot_k_off[sl + 1u];
            if (!code.is_col_perm(c)) ++code.slot_act_off[sl + 1u];
        }
        for (uint32_t sl = 0; sl < p.L_slots; ++sl) {
            code.slot_k_off[sl + 1u]   += code.slot_k_off[sl];
            code.slot_act_off[sl + 1u] += p.c_per_slot;
            code.slot_act_off[sl + 1u] += code.slot_act_off[sl];
        }
        uint32_t* cur_off = tmp.alloc_array<uint32_t>(p.L_slots + 2u);
        if (!cur_off) return false;
        for (uint32_t sl = 0; sl < p.L_slots; ++sl) cur_off[sl] = code.slot_act_off[sl];
        for (uint32_t c = 0; c < p.K; ++c) {
            if (!code.is_col_perm(c)) {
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
        const uint64_t u53 = crng.next() >> 11;
        uint32_t lo = 2u, hi = 1024u;
        while (lo < hi) {
            const uint32_t mid = (lo + hi) >> 1;
            if (u53 <= WH3_HCDF.val_u53[mid]) hi = mid; else lo = mid + 1u;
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
    auto encode_chk_col = [&](uint32_t chk_r, uint32_t col) noexcept -> uint16_t {
        if constexpr (!IsRing) {
            (void)chk_r;
            return static_cast<uint16_t>(col);
        } else {
            const uint32_t csl    = chk_r / p.c_per_slot;
            const uint32_t sys_sl = (csl + p.L_slots - 3u) & (p.L_slots - 1u);
            return code.encode_edge16(sys_sl, csl, col);
        }
    };
    for (uint32_t col = 0; col < p.K; ++col) {
        const uint32_t r1 = col_c1[col];
        const uint32_t r2 = col_c2[col];
        code.chk_edges_u16[chk_cnt[r1]++] = encode_chk_col(r1, col);
        code.chk_edges_u16[chk_cnt[r2]++] = encode_chk_col(r2, col);
    }
    for (uint32_t r = 0; r < p.s_checks; ++r) {
        const uint32_t ccol = p.K + r;
        code.chk_edges_u16[chk_cnt[r]++] = encode_chk_col(r, ccol);
        if (chk_par[r] != UINT32_MAX) {
            const uint32_t pr = chk_par[r];
            code.chk_edges_u16[chk_cnt[pr]++] = encode_chk_col(pr, ccol);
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

// Zero-recursion in-place heapsort (`0 B` recursive stack vs introsort's 2*log2(N) frames!)
inline void wh3_heapsort_u32(uint32_t* a, uint32_t n) noexcept {
    if (n <= 1u) return;
    auto sift_down = [a](uint32_t root, uint32_t end) noexcept {
        for (;;) {
            uint32_t child = (root << 1) + 1u;
            if (child >= end) break;
            if (child + 1u < end && a[child] < a[child + 1u]) ++child;
            if (a[root] >= a[child]) break;
            const uint32_t tmp = a[root];
            a[root]  = a[child];
            a[child] = tmp;
            root     = child;
        }
    };
    for (uint32_t i = n >> 1; i > 0u; --i) {
        sift_down(i - 1u, n);
    }
    for (uint32_t end = n - 1u; end > 0u; --end) {
        const uint32_t tmp = a[0];
        a[0]   = a[end];
        a[end] = tmp;
        sift_down(0u, end);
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

    uint32_t local_raw_taps[SortTaps ? 1600u : 1u];
    if constexpr (!SortTaps) {
        if (out_all_taps == nullptr) {
            if (out_all_cnt != nullptr) *out_all_cnt = 0u;
            out_tag64 = 0ULL;
            return 0u;
        }
    }
    uint32_t* const raw_taps = SortTaps ? local_raw_taps : out_all_taps;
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
                raw_taps[cnt++] = code.map_flat_act_col(aidx[i]);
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
            // Sample directly into raw_taps (capacity >= 1600 >= 1536+16) and map in-place (-6,208 B stack!)
            if (ker != nullptr) {
                ker->sample_feistel_cands(raw_taps, target_act, cur, bits, win_tot, fkey);
            } else {
                const uint32_t dom_mask = (1u << bits) - 1u;
                uint32_t ccur = cur, ccnt = 0u;
                while (ccnt < target_act) {
                    const uint32_t cand = wh3_feistel_bits(ccur, bits, fkey);
                    ccur = (ccur + 1u) & dom_mask;
                    if (cand < win_tot) raw_taps[ccnt++] = cand;
                }
            }
            if (contig) {
                const ColIdx* base_cols = code.slot_act_cols + win_beg[0];
                for (uint32_t k = 0u; k < target_act; ++k) {
                    raw_taps[k] = base_cols[raw_taps[k]];
                }
            } else {
                for (uint32_t k = 0u; k < target_act; ++k) {
                    uint32_t off = raw_taps[k];
                    for (uint32_t w = 0; w < p.w_slots; ++w) {
                        if (off < win_len[w]) {
                            raw_taps[k] = code.slot_act_cols[win_beg[w] + off];
                            break;
                        }
                        off -= win_len[w];
                    }
                }
            }
            cnt = target_act;
        } else {
            const uint32_t act_sz     = code.flat_pool_len;
            const uint32_t max_act    = (act_sz < 1536u) ? act_sz : 1536u;
            const uint32_t target_act = (d_act < max_act) ? d_act : max_act;
            const uint32_t bits       = (act_sz <= 4u) ? 2u : wh3_ceil_log2_u32(act_sz);
            const uint32_t cur        = prng.bound(1u << bits);
            // Sample directly into raw_taps (capacity >= 1600 >= 1536+16) and map in-place (-6,208 B stack!)
            if (ker != nullptr) {
                ker->sample_feistel_cands(raw_taps, target_act, cur, bits, act_sz, fkey);
            } else {
                const uint32_t dom_mask = (1u << bits) - 1u;
                uint32_t ccur = cur, ccnt = 0u;
                while (ccnt < target_act) {
                    const uint32_t cand = wh3_feistel_bits(ccur, bits, fkey);
                    ccur = (ccur + 1u) & dom_mask;
                    if (cand < act_sz) raw_taps[ccnt++] = cand;
                }
            }
            for (uint32_t k = 0u; k < target_act; ++k) {
                raw_taps[k] = code.map_flat_act_col(raw_taps[k]);
            }
            cnt = target_act;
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
            wh3_heapsort_u32(raw_taps, cnt);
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
    if (raw_taps == out_all_taps) {
        if (out_all_cnt != nullptr) *out_all_cnt = cnt;
        return cnt;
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
        constexpr uint64_t kMaxFpeDom = (1ULL << 62);
        const uint32_t act_sz = code.flat_pool_len;
        const uint64_t n_dum  = (p.b_dummy > 0u) ? wh3_binom_small(p.b_dummy, 2u) : 1ULL;
        const bool need_tag   = (ws.row_init_tag != nullptr);
        uint32_t cand_buf[1536u + 16u];
        uint64_t fpe_x[16], fpe_y[16], fpe_dom[16], fpe_key[16], ld_rperm_pre[16], ld_nperm[16];
        uint32_t fpe_bits[16], ld_r[16], ld_off[16];
        uint8_t  ld_dact[16], ld_eperm[16], ld_comb[16];
        uint32_t n_ld = 0u;

        auto flush_ld = [&]() noexcept {
            if (n_ld == 0u) return;
            ker.fpe_bijection_batch(fpe_y, fpe_x, fpe_dom, fpe_bits, fpe_key, n_ld);
            for (uint32_t k = 0u; k < n_ld; ++k) {
                const uint32_t r      = ld_r[k];
                const uint32_t d_act  = ld_dact[k];
                const uint32_t e_perm = ld_eperm[k];
                const uint64_t n_perm = ld_nperm[k];
                uint16_t* out_e       = ws.pkt_csr_u16 + ld_off[k];
                uint32_t raw_c[12];
                uint32_t sp_cnt = 0u, all_cnt = 0u;
                uint64_t q = fpe_y[k], r_act = 0ULL, r_perm = 0ULL, r_dum = 0ULL;
                if (ld_comb[k]) {
                    if (n_dum > 1ULL)  { r_dum  = q % n_dum;  q /= n_dum;  }
                    if (n_perm > 1ULL) { r_perm = q % n_perm; q /= n_perm; }
                    r_act = q;
                } else {
                    r_act  = q;
                    r_perm = ld_rperm_pre[k];
                }
                if (p.b_dummy > 0u) {
                    uint32_t didx[4];
                    wh3_unrank_small(r_dum, p.b_dummy, 2u, didx);
                    raw_c[all_cnt++] = p.n_b + didx[0];
                    raw_c[all_cnt++] = p.n_b + didx[1];
                }
                if (e_perm > 0u) {
                    uint32_t pidx[4];
                    wh3_unrank_small(r_perm, p.p_pool, e_perm, pidx);
                    for (uint32_t i = 0u; i < e_perm; ++i) {
                        const uint32_t col = code.perm_cols[pidx[i]];
                        out_e[sp_cnt++]  = static_cast<uint16_t>(col);
                        raw_c[all_cnt++] = col;
                    }
                }
                uint32_t aidx[4];
                wh3_unrank_small(r_act, act_sz, d_act, aidx);
                for (uint32_t i = 0u; i < d_act; ++i) {
                    const uint32_t col = code.map_flat_act_col(aidx[i]);
                    out_e[sp_cnt++]  = static_cast<uint16_t>(col);
                    raw_c[all_cnt++] = col;
                }
                if (need_tag) {
                    ws.row_init_tag[r] = ker.xor_aux_masks_u32(raw_c, all_cnt, code.mask_key);
                }
            }
            n_ld = 0u;
        };

        const uint32_t max_act = (act_sz < 1536u) ? act_sz : 1536u;
        const uint32_t bits    = (act_sz <= 4u) ? 2u : wh3_ceil_log2_u32(act_sz);
        for (uint32_t r = r_beg; r < r_end; ++r) {
            ws.row_edge_off[r] = cur;
            const uint32_t pid = (rx_ids != nullptr) ? rx_ids[r] : r;
            Wh3SplitMix64 prng(code.rotor_key ^
                               (static_cast<uint64_t>(pid) * 0x9E3779B97F4A7C15ULL + 0xD1B54A32D192ED03ULL));
            const uint32_t d_act = code.dtbl.sample_deg(prng);
            if (d_act <= 4u) {
                const uint32_t e_perm = (p.p_pool > 0u)
                    ? (((5u - d_act) < p.p_pool) ? (5u - d_act) : p.p_pool)
                    : 0u;
                const uint32_t sp_cnt = d_act + e_perm;
                if (cur + sp_cnt > p.max_edges) return false;
                const uint64_t fkey   = code.sketch_key ^ (static_cast<uint64_t>(d_act) * 0x9E3779B97F4A7C15ULL);
                const uint64_t n_act  = wh3_binom_small(act_sz, d_act);
                const uint64_t n_perm = (e_perm > 0u) ? wh3_binom_small(p.p_pool, e_perm) : 1ULL;
                const uint64_t np_nd  = n_perm * n_dum;
                uint64_t dom = 0ULL, rperm_pre = 0ULL;
                uint8_t  comb = 1u;
                if (n_act <= kMaxFpeDom / np_nd) {
                    dom = n_act * np_nd;
                } else {
                    dom       = n_act;
                    comb      = 0u;
                    rperm_pre = (e_perm > 0u) ? prng.bound(static_cast<uint32_t>(n_perm)) : 0ULL;
                }
                fpe_x[n_ld]        = static_cast<uint64_t>(pid);
                fpe_dom[n_ld]      = dom;
                fpe_bits[n_ld]     = (dom <= 4ULL) ? 2u : wh3_ceil_log2_u64(dom);
                fpe_key[n_ld]      = fkey;
                ld_rperm_pre[n_ld] = rperm_pre;
                ld_nperm[n_ld]     = n_perm;
                ld_r[n_ld]         = r;
                ld_off[n_ld]       = cur;
                ld_dact[n_ld]      = static_cast<uint8_t>(d_act);
                ld_eperm[n_ld]     = static_cast<uint8_t>(e_perm);
                ld_comb[n_ld]      = comb;
                ++n_ld;
                cur += sp_cnt;
                if (n_ld == 16u) flush_ld();
            } else {
                const uint64_t fkey       = prng.next();
                const uint32_t target_act = (d_act < max_act) ? d_act : max_act;
                if (cur + target_act > p.max_edges) return false;
                const uint32_t st_cur = prng.bound(1u << bits);
                ker.sample_feistel_cands(cand_buf, target_act, st_cur, bits, act_sz, fkey);
                uint16_t* out_e = ws.pkt_csr_u16 + cur;
                if (!need_tag) {
                    for (uint32_t k = 0u; k < target_act; ++k) {
                        out_e[k] = static_cast<uint16_t>(code.map_flat_act_col(cand_buf[k]));
                    }
                } else {
                    uint64_t tag_acc = 0ULL;
                    for (uint32_t k = 0u; k < target_act; ++k) {
                        const uint32_t col = code.map_flat_act_col(cand_buf[k]);
                        out_e[k] = static_cast<uint16_t>(col);
                        tag_acc ^= wh3_col_aux_mask64(code.mask_key, col);
                    }
                    if (p.b_dummy > 0u) {
                        const uint32_t r_dum = prng.bound(static_cast<uint32_t>(n_dum));
                        uint32_t didx[4];
                        wh3_unrank_small(r_dum, p.b_dummy, 2u, didx);
                        tag_acc ^= wh3_col_aux_mask64(code.mask_key, p.n_b + didx[0]) ^
                                   wh3_col_aux_mask64(code.mask_key, p.n_b + didx[1]);
                    }
                    ws.row_init_tag[r] = tag_acc;
                }
                cur += target_act;
            }
        }
        flush_ld();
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
                uint16_t* out_e       = ws.pkt_csr_u16 + ld_off[k];
                uint32_t raw_c[8];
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
                        for (uint32_t i = 0u; i < e_perm; ++i) raw_c[cnt++] = code.perm_cols[pidx[i]];
                    }
                    if (q < n_pair1) {
                        raw_c[cnt++] = code.slot_act_cols[b1   + static_cast<uint32_t>(q % len1)];
                        raw_c[cnt++] = code.slot_act_cols[b2_1 + static_cast<uint32_t>(q / len1)];
                    } else {
                        const uint64_t q3 = q - n_pair1;
                        raw_c[cnt++] = code.slot_act_cols[b1   + static_cast<uint32_t>(q3 % len1)];
                        raw_c[cnt++] = code.slot_act_cols[b2_3 + static_cast<uint32_t>(q3 / len1)];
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
                        for (uint32_t i = 0u; i < e_perm; ++i) raw_c[cnt++] = code.perm_cols[pidx[i]];
                    }
                    uint32_t widx[4];
                    wh3_unrank_small(r_act, win_tot, d_act, widx);
                    if (contig) {
                        const ColIdx* base_cols = code.slot_act_cols + win_beg[0];
                        for (uint32_t i = 0u; i < d_act; ++i) raw_c[cnt++] = base_cols[widx[i]];
                    } else {
                        for (uint32_t i = 0u; i < d_act; ++i) {
                            uint32_t off = widx[i];
                            for (uint32_t w = 0u; w < p.w_slots; ++w) {
                                if (off < win_len[w]) {
                                    raw_c[cnt++] = code.slot_act_cols[win_beg[w] + off];
                                    break;
                                }
                                off -= win_len[w];
                            }
                        }
                    }
                }
                for (uint32_t i = 0u; i < cnt; ++i) {
                    out_e[i] = code.encode_edge16(sl, sl, raw_c[i]);
                }
                if (ws.row_init_tag != nullptr) {
                    ws.row_init_tag[r] = ker.xor_aux_masks_u32(raw_c, cnt, code.mask_key);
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
                uint16_t* out_e = ws.pkt_csr_u16 + cur;
                uint64_t tag_acc = 0ULL;
                if (contig) {
                    const ColIdx* base_cols = code.slot_act_cols + win_beg[0];
                    for (uint32_t k = 0u; k < target_act; ++k) {
                        const uint32_t col = base_cols[cand_buf[k]];
                        out_e[k] = code.encode_edge16(sl, sl, col);
                        if (ws.row_init_tag != nullptr) tag_acc ^= wh3_col_aux_mask64(code.mask_key, col);
                    }
                } else {
                    for (uint32_t k = 0u; k < target_act; ++k) {
                        uint32_t off = cand_buf[k];
                        uint32_t col = 0u;
                        for (uint32_t w = 0u; w < p.w_slots; ++w) {
                            if (off < win_len[w]) {
                                col = code.slot_act_cols[win_beg[w] + off];
                                break;
                            }
                            off -= win_len[w];
                        }
                        out_e[k] = code.encode_edge16(sl, sl, col);
                        if (ws.row_init_tag != nullptr) tag_acc ^= wh3_col_aux_mask64(code.mask_key, col);
                    }
                }
                if (ws.row_init_tag != nullptr) ws.row_init_tag[r] = tag_acc;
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
inline uint16_t wh3_rsl16_for_row(
    const Wh3CodeStatic<ColIdx, IsRing>& code,
    const uint32_t* rx_ids,
    uint32_t n_rx,
    uint32_t r) noexcept
{
    if constexpr (!IsRing) {
        (void)code; (void)rx_ids; (void)n_rx; (void)r;
        return 0u;
    } else {
        if (r < n_rx) {
            const uint32_t pid = (rx_ids != nullptr) ? rx_ids[r] : r;
            return static_cast<uint16_t>(wh3_keyed_latin_rotor(pid, code.p.L_slots, code.rotor_key));
        }
        return static_cast<uint16_t>(0x8000u | ((r - n_rx) / code.p.c_per_slot));
    }
}

template <typename ColIdx, bool IsRing>
inline void wh3_get_row_edges_u16(
    const Wh3CodeStatic<ColIdx, IsRing>& code,
    const Wh3SolveWorkspace<ColIdx, IsRing>& ws,
    uint32_t n_rx,
    uint32_t r,
    const uint16_t*& out_beg,
    const uint16_t*& out_end) noexcept
{
    if (r < n_rx) {
        out_beg = ws.pkt_csr_u16 + ws.row_edge_off[r];
        out_end = ws.pkt_csr_u16 + ws.row_edge_off[r + 1u];
    } else {
        const uint32_t cr = r - n_rx;
        out_beg = code.chk_edges_u16 + code.chk_row_off[cr];
        out_end = code.chk_edges_u16 + code.chk_row_off[cr + 1u];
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

template <typename ColIdx, bool IsRing, typename RowIdx>
struct Wh3S11ParCtx {
    const Wh3CodeStatic<ColIdx, IsRing>*     code;
    const Wh3SolveWorkspace<ColIdx, IsRing>* ws;
    const uint32_t*                          rx_ids;
    uint32_t                                 n_rx;
    uint32_t                                 M_rows;
    uint32_t                                 n_workers;
    uint32_t*                                col_start;
    RowIdx*                                  col_edges;
    uint64_t*                                row_state;
};

template <typename ColIdx, bool IsRing, typename RowIdx>
void wh3_s11_hist_worker(void* vctx, uint32_t wid) noexcept {
    auto* c = static_cast<Wh3S11ParCtx<ColIdx, IsRing, RowIdx>*>(vctx);
    const uint32_t r_beg = static_cast<uint32_t>((static_cast<uint64_t>(wid) * c->M_rows) / c->n_workers);
    const uint32_t r_end = static_cast<uint32_t>((static_cast<uint64_t>(wid + 1u) * c->M_rows) / c->n_workers);
    for (uint32_t r = r_beg; r < r_end; ++r) {
        const uint16_t *eb = nullptr, *ee = nullptr;
        wh3_get_row_edges_u16(*c->code, *c->ws, c->n_rx, r, eb, ee);
        const uint16_t rsl = wh3_rsl16_for_row(*c->code, c->rx_ids, c->n_rx, r);
        uint32_t x32 = 0u, d_np = 0u;
        for (const uint16_t* ep = eb; ep != ee; ++ep) {
            const uint32_t col = c->code->decode_rsl_edge16(rsl, *ep);
            if (c->code->is_col_perm(col)) continue;
            wh3_atomic_fetch_add_u32(c->col_start + col, 1u, std::memory_order_relaxed);
            x32 ^= col;
            ++d_np;
        }
        c->row_state[r] = (static_cast<uint64_t>(x32) << 16) | static_cast<uint64_t>(d_np);
    }
}

template <typename ColIdx, bool IsRing, typename RowIdx>
void wh3_s11_scatter_worker(void* vctx, uint32_t wid) noexcept {
    auto* c = static_cast<Wh3S11ParCtx<ColIdx, IsRing, RowIdx>*>(vctx);
    const uint32_t r_beg = static_cast<uint32_t>((static_cast<uint64_t>(wid) * c->M_rows) / c->n_workers);
    const uint32_t r_end = static_cast<uint32_t>((static_cast<uint64_t>(wid + 1u) * c->M_rows) / c->n_workers);
    for (uint32_t r = r_beg; r < r_end; ++r) {
        const uint16_t *eb = nullptr, *ee = nullptr;
        wh3_get_row_edges_u16(*c->code, *c->ws, c->n_rx, r, eb, ee);
        const uint16_t rsl = wh3_rsl16_for_row(*c->code, c->rx_ids, c->n_rx, r);
        for (const uint16_t* ep = eb; ep != ee; ++ep) {
            const uint32_t col = c->code->decode_rsl_edge16(rsl, *ep);
            if (c->code->is_col_perm(col)) continue;
            const uint32_t pos = wh3_atomic_fetch_sub_u32(c->col_start + col, 1u, std::memory_order_relaxed) - 1u;
            c->col_edges[pos] = static_cast<RowIdx>(r);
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
            const uint32_t r_pf = c->ws->get_piv_row(t + 24u);
            if (r_pf < c->n_rx) wh3_prefetch_r(c->ws->row_edge_off + r_pf);
            else                wh3_prefetch_r(c->code->chk_row_off + (r_pf - c->n_rx));
        }
        const uint32_t r = c->ws->get_piv_row(t);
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
            const uint32_t r32 = c->ws->get_piv_row(t + 32u);
            if (r32 < c->n_rx) wh3_prefetch_r(c->ws->row_edge_off + r32);
            else               wh3_prefetch_r(c->code->chk_row_off + (r32 - c->n_rx));
        }
        if (t + 16u < t_end) {
            const uint32_t r16 = c->ws->get_piv_row(t + 16u);
            if (r16 < c->n_rx) wh3_prefetch_r(c->ws->pkt_csr_u16 + c->ws->row_edge_off[r16]);
            else               wh3_prefetch_r(c->code->chk_edges_u16 + c->code->chk_row_off[r16 - c->n_rx]);
        }
        const uint32_t r      = c->ws->get_piv_row(t);
        const uint32_t pcol   = c->ws->piv_col[t];
        const uint16_t rsl    = IsRing ? c->ws->piv_rsl[t] : 0u;
        const uint16_t pc_e16 = c->code->encode_rsl_edge16(rsl, pcol);
        const uint16_t *eb = nullptr, *ee = nullptr;
        wh3_get_row_edges_u16(*c->code, *c->ws, c->n_rx, r, eb, ee);
        for (const uint16_t* ep = eb; ep != ee; ++ep) {
            const uint16_t e16 = *ep;
            if (e16 != pc_e16) c->ws->packed_edges_u16[cur++] = e16;
        }
    }
}

template <typename ColIdx, bool IsRing>
struct Wh3S12WordMtCtx {
    const Wh3CodeStatic<ColIdx, IsRing>*     code;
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
    auto* c        = static_cast<Wh3S12WordMtCtx<ColIdx, IsRing>*>(vctx);
    const auto& cd = *c->code;
    const auto& ws = *c->ws;
    uint64_t* my_col        = c->slab_u64_base + static_cast<size_t>(wid) * c->col_u64_stride;
    const uint16_t* pe_base = ws.packed_edges_u16;
    const uint16_t* re_base = ws.packed_edges_u16 + ws.res_edges_off;

    for (uint32_t w = wid; w < c->bwords; w += c->n_workers) {
        std::memset(my_col, 0, static_cast<size_t>(c->n_b) * sizeof(uint64_t));
        const uint32_t j_beg = w * 64u;
        const uint32_t j_end = (j_beg + 64u <= c->u_cnt) ? (j_beg + 64u) : c->u_cnt;
        for (uint32_t j = j_beg; j < j_end; ++j) {
            my_col[ws.inact_cols[j]] = (1ULL << (j - j_beg));
        }
        const uint16_t* ep = pe_base;
        for (uint32_t t = 0u; t < ws.p0_count; ++t) {
            const uint32_t d = ws.peel_deg[t];
            if (((ws.has_dep_bits[t >> 6] >> (t & 63u)) & 1ULL) == 0ULL) {
                ep += d;
                continue;
            }
            if (t + 24u < ws.p0_count) wh3_prefetch_w(my_col + ws.piv_col[t + 24u]);
            const uint16_t rsl = IsRing ? ws.piv_rsl[t] : 0u;
            uint64_t acc = 0ULL;
            if constexpr (!IsRing) {
                for (uint32_t i = 0u; i < d; ++i) {
                    wh3_prefetch_r(my_col + ep[i + 32u]);
                    acc ^= my_col[ep[i]];
                }
            } else {
                uint32_t b8[8];
                cd.fill_rsl_bases(rsl, b8);
                for (uint32_t i = 0u; i < d; ++i) {
                    acc ^= my_col[cd.decode_b8_edge16(b8, ep[i])];
                }
            }
            ep += d;
            my_col[ws.piv_col[t]] = acc;
        }
        const uint16_t* rp = re_base;
        for (uint32_t k = 0u; k < c->q_cnt; ++k) {
            const uint32_t d   = ws.res_deg[k];
            uint64_t acc = 0ULL;
            if constexpr (!IsRing) {
                for (uint32_t i = 0u; i < d; ++i) acc ^= my_col[rp[i]];
            } else {
                uint32_t b8[8];
                cd.fill_rsl_bases(ws.res_rsl[k], b8);
                for (uint32_t i = 0u; i < d; ++i) acc ^= my_col[cd.decode_b8_edge16(b8, rp[i])];
            }
            rp += d;
            c->work_bres[static_cast<size_t>(k) * c->bwords + w] = acc;
        }
    }
}

// 4-word (32B/col) L3-resident symbolic propagation for 1T R2 Decoder (`35.6 MB` at 1M, 4x fewer passes than 1-word!):
template <typename ColIdx, bool IsRing>
void wh3_s12_prop_4word(
    const Wh3CodeStatic<ColIdx, IsRing>& code,
    const Wh3SolveWorkspace<ColIdx, IsRing>& ws,
    uint64_t* slab4,
    uint64_t* work_bres,
    uint32_t n_b,
    uint32_t u_cnt,
    uint32_t q_cnt,
    uint32_t bwords) noexcept
{
    const uint16_t* pe_base = ws.packed_edges_u16;
    const uint16_t* re_base = ws.packed_edges_u16 + ws.res_edges_off;
    for (uint32_t w_off = 0u; w_off < bwords; w_off += 4u) {
        std::memset(slab4, 0, static_cast<size_t>(n_b) * 4u * sizeof(uint64_t));
        const uint32_t w_cnt = (w_off + 4u <= bwords) ? 4u : (bwords - w_off);
        const uint32_t j_beg = w_off * 64u;
        const uint32_t j_end = (j_beg + 256u <= u_cnt) ? (j_beg + 256u) : u_cnt;
        for (uint32_t j = j_beg; j < j_end; ++j) {
            const uint32_t loc = j - j_beg;
            slab4[static_cast<size_t>(ws.inact_cols[j]) * 4u + (loc >> 6)] = (1ULL << (loc & 63u));
        }
        const uint16_t* ep = pe_base;
        for (uint32_t t = 0u; t < ws.p0_count; ++t) {
            const uint32_t d = ws.peel_deg[t];
            if (((ws.has_dep_bits[t >> 6] >> (t & 63u)) & 1ULL) == 0ULL) {
                ep += d;
                continue;
            }
            if (t + 20u < ws.p0_count) wh3_prefetch_w(slab4 + static_cast<size_t>(ws.piv_col[t + 20u]) * 4u);
            const uint16_t rsl = IsRing ? ws.piv_rsl[t] : 0u;
            uint32_t b8[8];
            code.fill_rsl_bases(rsl, b8);
            uint64_t a0 = 0ULL, a1 = 0ULL, a2 = 0ULL, a3 = 0ULL;
            for (uint32_t i = 0u; i < d; ++i) {
                const uint64_t* sp = slab4 + static_cast<size_t>(code.decode_b8_edge16(b8, ep[i])) * 4u;
                a0 ^= sp[0]; a1 ^= sp[1]; a2 ^= sp[2]; a3 ^= sp[3];
            }
            ep += d;
            uint64_t* dp = slab4 + static_cast<size_t>(ws.piv_col[t]) * 4u;
            dp[0] = a0; dp[1] = a1; dp[2] = a2; dp[3] = a3;
        }
        const uint16_t* rp = re_base;
        for (uint32_t k = 0u; k < q_cnt; ++k) {
            const uint32_t d   = ws.res_deg[k];
            const uint16_t rsl = IsRing ? ws.res_rsl[k] : 0u;
            uint64_t a0 = 0ULL, a1 = 0ULL, a2 = 0ULL, a3 = 0ULL;
            for (uint32_t i = 0u; i < d; ++i) {
                const uint64_t* sp = slab4 + static_cast<size_t>(code.decode_rsl_edge16(rsl, rp[i])) * 4u;
                a0 ^= sp[0]; a1 ^= sp[1]; a2 ^= sp[2]; a3 ^= sp[3];
            }
            rp += d;
            uint64_t* dst = work_bres + static_cast<size_t>(k) * bwords + w_off;
            dst[0] = a0;
            if (w_cnt > 1u) dst[1] = a1;
            if (w_cnt > 2u) dst[2] = a2;
            if (w_cnt > 3u) dst[3] = a3;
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

inline bool wh3_tape_put_u32(uint16_t* tape, uint32_t& pos, uint32_t cap, uint32_t val) noexcept {
    if (pos + 2u > cap) return false;
    tape[pos++] = static_cast<uint16_t>(val & 0xFFFFu);
    tape[pos++] = static_cast<uint16_t>(val >> 16);
    return true;
}

inline uint32_t wh3_tape_get_u32(const uint16_t* tape, uint32_t& pos) noexcept {
    const uint32_t lo = tape[pos++];
    const uint32_t hi = tape[pos++];
    return lo | (hi << 16);
}

inline bool wh3_tape_emit_target(uint16_t* tape, uint32_t& pos, uint32_t cap, uint32_t& cur_bank, uint32_t r, uint32_t mask6) noexcept {
    const uint32_t bank = r >> 10;
    if (bank != cur_bank) {
        if (pos >= cap) return false;
        tape[pos++] = static_cast<uint16_t>(bank << 6); // (w16 & 63) == 0u bank-switch escape!
        cur_bank    = bank;
    }
    if (pos >= cap) return false;
    tape[pos++] = static_cast<uint16_t>(((r & 1023u) << 6) | mask6);
    return true;
}

template <typename ColIdx, bool IsRing, typename RowIdx>
WirehairV3Result wh3_run_s11_peeler_and_waves(
    const Wh3CodeStatic<ColIdx, IsRing>& code,
    Wh3SolveWorkspace<ColIdx, IsRing>& ws,
    const uint32_t* rx_ids,
    uint32_t n_rx,
    uint32_t M_rows,
    uint32_t req_w,
    const WirehairV3Exec& exec) noexcept
{
    const Wh3SparseParams& p = code.p;
    constexpr RowIdx kRowNil = static_cast<RowIdx>(~RowIdx(0));

    Wh3Arena tmp{ws.s11_slab, ws.s11_slab_bytes, 0u};
    uint32_t* col_start = tmp.alloc_array<uint32_t>(p.n_b + 1u);
    const uint32_t tot_e = ws.row_edge_off[n_rx] + code.chk_row_off[p.s_checks];
    RowIdx*   col_edges = tmp.alloc_array<RowIdx>(tot_e + 1u);
    uint64_t* row_state = tmp.alloc_array<uint64_t>(M_rows);
    uint8_t*  col_state = tmp.alloc_array<uint8_t>(p.n_b);
    RowIdx*   fifo      = tmp.alloc_array<RowIdx>(M_rows);
    RowIdx*   deg2_q    = tmp.alloc_array<RowIdx>(M_rows + 8u);
    uint32_t* bkt_off   = tmp.alloc_array<uint32_t>(2u * p.L_slots + 16u);
    if (!col_start || !col_edges || !row_state || !col_state || !fifo || !deg2_q || !bkt_off) {
        return WirehairV3_BufferTooSmall;
    }

    std::memset(col_start, 0, static_cast<size_t>(p.n_b + 1u) * sizeof(uint32_t));
    if (exec.parallel_for != nullptr && req_w > 1u && M_rows >= 4096u) {
        const uint32_t W = (req_w < 64u) ? req_w : 64u;
        Wh3S11ParCtx<ColIdx, IsRing, RowIdx> s11_ctx{&code, &ws, rx_ids, n_rx, M_rows, W, col_start, col_edges, row_state};
        exec.parallel_for(exec.exec_ctx, W, wh3_s11_hist_worker<ColIdx, IsRing, RowIdx>, &s11_ctx);
        uint32_t run_e = 0u;
        for (uint32_t c = 0; c < p.n_b; ++c) {
            run_e       += col_start[c];
            col_start[c] = run_e;
        }
        col_start[p.n_b] = run_e;
        exec.parallel_for(exec.exec_ctx, W, wh3_s11_scatter_worker<ColIdx, IsRing, RowIdx>, &s11_ctx);
    } else {
        for (uint32_t r = 0; r < n_rx; ++r) {
            const uint16_t rsl = wh3_rsl16_for_row(code, rx_ids, n_rx, r);
            const uint32_t beg = ws.row_edge_off[r];
            const uint32_t end = ws.row_edge_off[r + 1u];
            uint32_t x32 = 0u, d_np = 0u;
            for (uint32_t e = beg; e < end; ++e) {
                const uint32_t c = code.decode_rsl_edge16(rsl, ws.pkt_csr_u16[e]);
                if (code.is_col_perm(c)) continue;
                ++col_start[c];
                x32 ^= c;
                ++d_np;
            }
            row_state[r] = (static_cast<uint64_t>(x32) << 16) | static_cast<uint64_t>(d_np);
        }
        for (uint32_t cr = 0; cr < p.s_checks; ++cr) {
            const uint32_t r   = n_rx + cr;
            const uint16_t rsl = IsRing ? static_cast<uint16_t>(0x8000u | (cr / p.c_per_slot)) : 0u;
            const uint32_t beg = code.chk_row_off[cr];
            const uint32_t end = code.chk_row_off[cr + 1u];
            uint32_t x32 = 0u, d_np = 0u;
            for (uint32_t e = beg; e < end; ++e) {
                const uint32_t c = code.decode_rsl_edge16(rsl, code.chk_edges_u16[e]);
                if (code.is_col_perm(c)) continue;
                ++col_start[c];
                x32 ^= c;
                ++d_np;
            }
            row_state[r] = (static_cast<uint64_t>(x32) << 16) | static_cast<uint64_t>(d_np);
        }
        uint32_t run_e = 0u;
        for (uint32_t c = 0; c < p.n_b; ++c) {
            run_e       += col_start[c];
            col_start[c] = run_e;
        }
        col_start[p.n_b] = run_e;
        const uint32_t pkt_tot = ws.row_edge_off[n_rx];
        (void)pkt_tot;
        for (uint32_t r = 0; r < n_rx; ++r) {
            const uint16_t rsl = wh3_rsl16_for_row(code, rx_ids, n_rx, r);
            const uint32_t beg = ws.row_edge_off[r];
            const uint32_t end = ws.row_edge_off[r + 1u];
            for (uint32_t e = beg; e < end; ++e) {
                if constexpr (!IsRing) {
                    if (e + 16u < pkt_tot) wh3_prefetch_w(col_start + ws.pkt_csr_u16[e + 16u]);
                }
                const uint32_t c = code.decode_rsl_edge16(rsl, ws.pkt_csr_u16[e]);
                if (!code.is_col_perm(c)) col_edges[--col_start[c]] = static_cast<RowIdx>(r);
            }
        }
        const uint32_t chk_tot = code.chk_row_off[p.s_checks];
        (void)chk_tot;
        for (uint32_t cr = 0; cr < p.s_checks; ++cr) {
            const uint32_t r   = n_rx + cr;
            const uint16_t rsl = IsRing ? static_cast<uint16_t>(0x8000u | (cr / p.c_per_slot)) : 0u;
            const uint32_t beg = code.chk_row_off[cr];
            const uint32_t end = code.chk_row_off[cr + 1u];
            for (uint32_t e = beg; e < end; ++e) {
                if constexpr (!IsRing) {
                    if (e + 16u < chk_tot) wh3_prefetch_w(col_start + code.chk_edges_u16[e + 16u]);
                }
                const uint32_t c = code.decode_rsl_edge16(rsl, code.chk_edges_u16[e]);
                if (!code.is_col_perm(c)) col_edges[--col_start[c]] = static_cast<RowIdx>(r);
            }
        }
    }

    auto col_deg_fn = [&](uint32_t c) noexcept -> uint32_t {
        return col_start[c + 1u] - col_start[c];
    };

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
            return (c < p.K) ? code.src_slot(c) : ((c - p.K) / p.c_per_slot);
        }
    };

    const bool want_mt_waves     = (exec.parallel_for != nullptr && req_w > 1u && p.K >= 4096u);
    const bool want_dec_mt_waves = (rx_ids != nullptr && want_mt_waves);
    const uint32_t n_sec = IsRing
        ? ((p.L_slots >= 16u) ? (((p.L_slots / 8u) <= 16u) ? (((p.L_slots / 8u) >= 4u) ? (p.L_slots / 8u) : 4u) : 16u) : 2u)
        : 1u;
    const uint32_t slots_per_sec = IsRing ? (p.L_slots / n_sec) : 1u;
    const uint32_t n_clr = (IsRing && want_dec_mt_waves)
        ? ((slots_per_sec >= 8u) ? 2u : 4u)
        : 1u;
    const uint32_t num_q_bkts = (!IsRing)
        ? 1u
        : (want_dec_mt_waves ? n_clr : ((p.L_slots <= 128u) ? p.L_slots : 128u));

    RowIdx q_head_b[128];
    RowIdx q_tail_b[128];
    for (uint32_t qb = 0u; qb < num_q_bkts; ++qb) {
        q_head_b[qb] = kRowNil;
        q_tail_b[qb] = kRowNil;
    }
    uint64_t q_mask[2] = {0ULL, 0ULL};
    RowIdx*  q_next    = fifo;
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
        const RowIdx   rr = static_cast<RowIdx>(r);
        q_next[r] = kRowNil;
        if (q_tail_b[qb] != kRowNil) {
            q_next[q_tail_b[qb]] = rr;
        } else {
            q_head_b[qb] = rr;
            q_mask[qb >> 6] |= (1ULL << (qb & 63u));
        }
        q_tail_b[qb] = rr;
    };
    auto remove_col = [&](uint32_t col) noexcept {
        const uint64_t col_hi = static_cast<uint64_t>(col) << 16;
        const uint32_t e_beg  = col_start[col];
        const uint32_t e_end  = col_start[col + 1u];
        for (uint32_t e = e_beg; e < e_end; ++e) {
            if (e + 8u < e_end) wh3_prefetch_w(row_state + col_edges[e + 8u]);
            const uint32_t r  = col_edges[e];
            const uint64_t rs = row_state[r];
            if ((rs & 0x7FFFu) == 0ULL) continue;
            const uint64_t ns  = (rs - 1ULL) ^ col_hi;
            row_state[r]       = ns;
            const uint32_t deg = static_cast<uint32_t>(ns & 0x7FFFu);
            if (deg == 1u) {
                push_deg1_q(r, static_cast<uint32_t>(ns >> 16));
            } else if (deg == 2u) {
                deg2_q[d2len++] = static_cast<RowIdx>(r);
            }
        }
    };
    for (uint32_t r = 0u; r < M_rows; ++r) {
        const uint64_t rs  = row_state[r];
        const uint32_t deg = static_cast<uint32_t>(rs & 0x7FFFu);
        if (deg == 1u) push_deg1_q(r, static_cast<uint32_t>(rs >> 16));
        else if (deg == 2u) deg2_q[d2len++] = static_cast<RowIdx>(r);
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
            while (q_head_b[cur_qb] != kRowNil) {
                const uint32_t r  = q_head_b[cur_qb];
                const RowIdx   nx = q_next[r];
                q_head_b[cur_qb]  = nx;
                if (nx != kRowNil) {
                    wh3_prefetch_r(row_state + nx);
                } else {
                    q_tail_b[cur_qb] = kRowNil;
                    q_mask[cur_qb >> 6] &= ~(1ULL << (cur_qb & 63u));
                }
                const uint64_t rs = row_state[r];
                if ((rs & 0x7FFFu) != 1ULL) continue;
                const uint32_t col = static_cast<uint32_t>(rs >> 16);
                if (col >= p.n_b || col_state[col] != 0u) continue;
                col_state[col] = 1u;
                row_state[r]   = 0x8000ULL;
                ws.set_piv_row(p0, r);
                ws.piv_col[p0] = static_cast<ColIdx>(col);
                if constexpr (IsRing) {
                    ws.piv_rsl[p0] = wh3_rsl16_for_row(code, rx_ids, n_rx, r);
                }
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
            const uint16_t rsl  = wh3_rsl16_for_row(code, rx_ids, n_rx, r);
            const uint16_t *eb = nullptr, *ee = nullptr;
            wh3_get_row_edges_u16(code, ws, n_rx, r, eb, ee);
            for (const uint16_t* ep = eb; ep != ee; ++ep) {
                const uint32_t ca = code.decode_rsl_edge16(rsl, *ep);
                if (col_state[ca] == 0u) {
                    const uint32_t d_ca = col_deg_fn(ca);
                    if (best_col == UINT32_MAX || d_ca > best_inc) {
                        best_col = ca;
                        best_inc = d_ca;
                    }
                    const uint32_t cb = rxor ^ ca;
                    if (cb < p.n_b && col_state[cb] == 0u && col_deg_fn(cb) > best_inc) {
                        best_col = cb;
                        best_inc = col_deg_fn(cb);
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
            if (code.is_col_perm(c)) return p.L_slots + 2u;
            const uint32_t sl = col_slot_fn(c);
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
                fifo[qid++] = static_cast<RowIdx>(r);
            }
        }
        ws.q_count = qid;
        std::memset(bkt_off, 0, static_cast<size_t>(p.L_slots + 1u) * sizeof(uint32_t));
        for (uint32_t i = 0; i < qid; ++i) {
            const uint32_t r   = fifo[i];
            const uint16_t rsl = wh3_rsl16_for_row(code, rx_ids, n_rx, r);
            col_edges[i] = static_cast<RowIdx>(rsl);
            ++bkt_off[rsl & 0x7FFFu];
        }
        run = 0u;
        for (uint32_t b = 0; b < p.L_slots; ++b) {
            const uint32_t cnt = bkt_off[b];
            bkt_off[b] = run;
            run += cnt;
        }
        for (uint32_t i = 0; i < qid; ++i) {
            const uint16_t rsl = static_cast<uint16_t>(col_edges[i]);
            const uint32_t pos = bkt_off[rsl & 0x7FFFu]++;
            ws.res_rows[pos]   = fifo[i];
            ws.res_rsl[pos]    = rsl;
        }
    }

    // 2a-wave: Build MT wave schedule inside `ws.s11_slab` (100% disjoint from `ph_piv`!):
    ws.num_peel_waves = 0u;
    ws.num_peel_tasks = 0u;
    if (p0 > 0u) {
        bool built = false;
        if (want_dec_mt_waves) {
            Wh3Arena wtmp{ws.s11_slab, ws.s11_slab_bytes, 0u};
            uint32_t* col_wave = wtmp.alloc_array<uint32_t>(p.n_b);
            uint32_t* piv_key  = wtmp.alloc_array<uint32_t>(p0);
            RowIdx*   tmp_pr   = wtmp.alloc_array<RowIdx>(p0);
            ColIdx*   tmp_pc   = wtmp.alloc_array<ColIdx>(p0);
            uint16_t* tmp_rsl  = IsRing ? wtmp.alloc_array<uint16_t>(p0) : nullptr;

            if (col_wave && piv_key && tmp_pr && tmp_pc && (!IsRing || tmp_rsl != nullptr)) {
                if constexpr (IsRing) {
                    if (n_sec >= 4u) {
                        const uint32_t clr_mask = n_clr - 1u;
                        std::memset(col_wave, 0xFF, static_cast<size_t>(p.n_b) * sizeof(uint32_t));
                        uint32_t max_w = 0u;
                        for (uint32_t t = 0u; t < p0; ++t) {
                            const uint32_t r    = ws.get_piv_row(t);
                            const uint32_t pcol = ws.piv_col[t];
                            const uint16_t rsl  = ws.piv_rsl[t];
                            const uint32_t s    = col_slot_fn(pcol) / slots_per_sec;
                            const uint32_t clr  = s & clr_mask;
                            const uint16_t *eb = nullptr, *ee = nullptr;
                            wh3_get_row_edges_u16(code, ws, n_rx, r, eb, ee);
                            uint32_t min_w = 0u;
                            for (const uint16_t* ep = eb; ep != ee; ++ep) {
                                const uint32_t c = code.decode_rsl_edge16(rsl, *ep);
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
                        uint32_t* wbkt_off = (num_bkts + 1u <= 32768u) ? wtmp.alloc_array<uint32_t>(num_bkts + 1u) : nullptr;
                        if (wbkt_off != nullptr) {
                            std::memset(wbkt_off, 0, static_cast<size_t>(num_bkts + 1u) * sizeof(uint32_t));
                            for (uint32_t t = 0u; t < p0; ++t) ++wbkt_off[piv_key[t] + 1u];
                            for (uint32_t b = 1u; b <= num_bkts; ++b) wbkt_off[b] += wbkt_off[b - 1u];
                            for (uint32_t t = 0u; t < p0; ++t) {
                                const uint32_t pos = wbkt_off[piv_key[t]]++;
                                tmp_pr[pos]  = static_cast<RowIdx>(ws.get_piv_row(t));
                                tmp_pc[pos]  = ws.piv_col[t];
                                tmp_rsl[pos] = ws.piv_rsl[t];
                            }
                            if constexpr (sizeof(RowIdx) == sizeof(uint16_t)) {
                                std::memcpy(ws.piv_row16, tmp_pr, static_cast<size_t>(p0) * sizeof(uint16_t));
                            } else {
                                std::memcpy(ws.piv_row32, tmp_pr, static_cast<size_t>(p0) * sizeof(uint32_t));
                            }
                            std::memcpy(ws.piv_col, tmp_pc, static_cast<size_t>(p0) * sizeof(ColIdx));
                            std::memcpy(ws.piv_rsl, tmp_rsl, static_cast<size_t>(p0) * sizeof(uint16_t));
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
                                    n_hit > ws.s2_n_peel_w ||
                                    (w_last - w_first) < 192u ||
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
                        const uint32_t r    = ws.get_piv_row(t);
                        const uint32_t pcol = ws.piv_col[t];
                        const uint16_t *eb = nullptr, *ee = nullptr;
                        wh3_get_row_edges_u16(code, ws, n_rx, r, eb, ee);
                        uint32_t w = 0u;
                        for (const uint16_t* ep = eb; ep != ee; ++ep) {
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
                    uint32_t* wbkt_off = (num_bkts + 1u <= 32768u) ? wtmp.alloc_array<uint32_t>(num_bkts + 1u) : nullptr;
                    if (wbkt_off != nullptr) {
                        std::memset(wbkt_off, 0, static_cast<size_t>(num_bkts + 1u) * sizeof(uint32_t));
                        for (uint32_t t = 0u; t < p0; ++t) ++wbkt_off[piv_key[t] + 1u];
                        for (uint32_t b = 1u; b <= num_bkts; ++b) wbkt_off[b] += wbkt_off[b - 1u];
                        for (uint32_t t = 0u; t < p0; ++t) {
                            const uint32_t pos = wbkt_off[piv_key[t]]++;
                            tmp_pr[pos] = static_cast<RowIdx>(ws.get_piv_row(t));
                            tmp_pc[pos] = ws.piv_col[t];
                        }
                        if constexpr (sizeof(RowIdx) == sizeof(uint16_t)) {
                            std::memcpy(ws.piv_row16, tmp_pr, static_cast<size_t>(p0) * sizeof(uint16_t));
                        } else {
                            std::memcpy(ws.piv_row32, tmp_pr, static_cast<size_t>(p0) * sizeof(uint32_t));
                        }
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
                        const uint32_t max_r1_chunks = (ws.s2_n_peel_w < 7u) ? ws.s2_n_peel_w : 7u;
                        for (uint32_t w = 0u; w <= max_w; ++w) {
                            const uint32_t w_b   = wbkt_off[w];
                            const uint32_t w_e   = wbkt_off[w + 1u];
                            const uint32_t w_cnt = w_e - w_b;
                            if (w_cnt == 0u) continue;
                            if (w_cnt < 512u ||
                                max_r1_chunks <= 1u ||
                                nw_out + 2u >= ws.max_peel_waves ||
                                nt_out + max_r1_chunks + 3u >= ws.max_peel_tasks) {
                                if (pend_beg == UINT32_MAX) pend_beg = w_b;
                                continue;
                            }
                            flush_pend();
                            ws.wave_task_base[nw_out++] = static_cast<uint16_t>(nt_out);
                            uint32_t chunks = w_cnt / 256u;
                            if (chunks > max_r1_chunks) chunks = max_r1_chunks;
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
    return WirehairV3_Success;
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

    // 1. Stage 1.0 (WH3_PH_S10): Build packet-only CSR into `ws.pkt_csr_u16`!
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

    // 2a. Stage 1.1 (WH3_PH_S11A): Zero-Rescan Exact-Degree Peeler (`uint16_t` RowIdx when `small_rows`!)
    {
        const WirehairV3Result s11_res = ws.small_rows
            ? wh3_run_s11_peeler_and_waves<ColIdx, IsRing, uint16_t>(code, ws, rx_ids, n_rx, M_rows, req_w, exec)
            : wh3_run_s11_peeler_and_waves<ColIdx, IsRing, uint32_t>(code, ws, rx_ids, n_rx, M_rows, req_w, exec);
        if (s11_res != WirehairV3_Success) return s11_res;
    }

    // 2b. Stage 1.1b (WH3_PH_S11B): Pack `[peel_edges | 64 zero pad | res_edges]` DIRECTLY into `ws.packed_edges_u16` (`0` tmp_packed!)
    const uint32_t u_cnt     = ws.u_count;
    const uint32_t q_cnt     = ws.q_count;
    const uint32_t bwords    = (u_cnt + 63u) / 64u;
    const uint32_t num_slabs = (bwords + 7u) / 8u;
    ws.bres_words    = bwords;
    ws.num_s12_slabs = num_slabs;
    {
        uint32_t pe_len = 0u;
        if (exec.parallel_for != nullptr && req_w > 1u && ws.p0_count >= 4096u) {
            const uint32_t W = (req_w < 64u) ? req_w : 64u;
            uint32_t chunk_offs[65];
            Wh3PackParCtx<ColIdx, IsRing> p_ctx{&code, &ws, n_rx, W, chunk_offs};
            exec.parallel_for(exec.exec_ctx, W, wh3_pack_count_worker<ColIdx, IsRing>, &p_ctx);
            for (uint32_t w = 0u; w < W; ++w) {
                const uint32_t csum = chunk_offs[w];
                chunk_offs[w] = pe_len;
                if (csum > p.s2_edge_cap - pe_len) return WirehairV3_BufferTooSmall;
                pe_len += csum;
            }
            exec.parallel_for(exec.exec_ctx, W, wh3_pack_copy_worker<ColIdx, IsRing>, &p_ctx);
        } else {
            for (uint32_t t = 0u; t < ws.p0_count; ++t) {
                if (t + 32u < ws.p0_count) {
                    const uint32_t r32 = ws.get_piv_row(t + 32u);
                    if (r32 < n_rx) wh3_prefetch_r(ws.row_edge_off + r32);
                    else            wh3_prefetch_r(code.chk_row_off + (r32 - n_rx));
                }
                if (t + 16u < ws.p0_count) {
                    const uint32_t r16 = ws.get_piv_row(t + 16u);
                    if (r16 < n_rx) wh3_prefetch_r(ws.pkt_csr_u16 + ws.row_edge_off[r16]);
                    else            wh3_prefetch_r(code.chk_edges_u16 + code.chk_row_off[r16 - n_rx]);
                }
                const uint32_t r      = ws.get_piv_row(t);
                const uint32_t pcol   = ws.piv_col[t];
                const uint16_t rsl    = IsRing ? ws.piv_rsl[t] : 0u;
                const uint16_t pc_e16 = code.encode_rsl_edge16(rsl, pcol);
                const uint16_t *eb = nullptr, *ee = nullptr;
                wh3_get_row_edges_u16(code, ws, n_rx, r, eb, ee);
                uint32_t d = 0u;
                for (const uint16_t* ep = eb; ep != ee; ++ep) {
                    const uint16_t e16 = *ep;
                    if (e16 == pc_e16) continue;
                    if (pe_len >= p.s2_edge_cap) return WirehairV3_BufferTooSmall;
                    ws.packed_edges_u16[pe_len++] = e16;
                    ++d;
                }
                ws.peel_deg[t] = static_cast<uint16_t>(d);
            }
        }
        if (pe_len + 64u > p.s2_edge_cap) return WirehairV3_BufferTooSmall;
        std::memset(ws.packed_edges_u16 + pe_len, 0, 64u * sizeof(uint16_t));
        const uint32_t re_off = pe_len + 64u;
        uint32_t cur_pack = re_off;
        for (uint32_t k = 0u; k < q_cnt; ++k) {
            const uint32_t r = ws.res_rows[k];
            const uint16_t *eb = nullptr, *ee = nullptr;
            wh3_get_row_edges_u16(code, ws, n_rx, r, eb, ee);
            const uint32_t d = static_cast<uint32_t>(ee - eb);
            if (cur_pack + d > p.s2_edge_cap) return WirehairV3_BufferTooSmall;
            if (d > 0u) std::memcpy(ws.packed_edges_u16 + cur_pack, eb, static_cast<size_t>(d) * sizeof(uint16_t));
            cur_pack += d;
            ws.res_deg[k] = static_cast<uint16_t>(d);
        }
        ws.peel_edges_len = pe_len;
        ws.res_edges_off  = re_off;
        ws.res_edges_len  = cur_pack - re_off;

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
    }

    // 3a. Stage 1.2 (WH3_PH_S12): Compute `has_dep_bits` + Symbolic Propagation into `work_bres` inside `ws.s12_slab`!
    {
        const uint32_t dep_words = (ws.p0_count + 63u) / 64u;
        if (dep_words > 0u) {
            std::memset(ws.has_dep_bits, 0, static_cast<size_t>(dep_words) * sizeof(uint64_t));
        }
        if (u_cnt > 0u && ws.p0_count > 0u) {
            Wh3Arena dep_arena{ws.s12_slab, ws.s12_slab_bytes, 0u};
            uint8_t* col_dep = dep_arena.alloc_array<uint8_t>(p.n_b);
            if (!col_dep) return WirehairV3_BufferTooSmall;
            std::memset(col_dep, 0, p.n_b);
            for (uint32_t j = 0u; j < u_cnt; ++j) col_dep[ws.inact_cols[j]] = 1u;
            const uint16_t* ep = ws.packed_edges_u16;
            for (uint32_t t = 0u; t < ws.p0_count; ++t) {
                const uint32_t d   = ws.peel_deg[t];
                const uint16_t rsl = IsRing ? ws.piv_rsl[t] : 0u;
                uint8_t dep = 0u;
                for (uint32_t i = 0u; i < d; ++i) dep |= col_dep[code.decode_rsl_edge16(rsl, ep[i])];
                ep += d;
                col_dep[ws.piv_col[t]] = dep;
                if (dep != 0u) ws.has_dep_bits[t >> 6] |= (1ULL << (t & 63u));
            }
        }
    }

    const uint32_t bwords_max = (p.u_cap + 63u) / 64u;
    Wh3Arena s12_arena{ws.s12_slab, ws.s12_slab_bytes, 0u};
    uint64_t* work_bres = s12_arena.alloc_array<uint64_t>(static_cast<size_t>(ws.q_cap) * bwords_max + 8u);
    if (!work_bres) return WirehairV3_BufferTooSmall;
    const size_t after_work_bres = s12_arena.used;

    if (u_cnt > 0u && q_cnt > 0u) {
        const size_t col_u64_stride = static_cast<size_t>((p.n_b + 7u) & ~7u);
        const size_t avail_after    = (ws.s12_slab_bytes > after_work_bres) ? (ws.s12_slab_bytes - after_work_bres) : 0u;
        const size_t max_u64_slabs  = avail_after / (col_u64_stride * sizeof(uint64_t));
        const size_t need_64b       = Wh3Arena::align_up(static_cast<size_t>(p.n_b) * 64u, 64u) +
                                      (IsRing ? Wh3Arena::align_up(WH3_R2_PEEL_TILE_E * sizeof(uint32_t), 64u) : 0u) + 128u;

        if (exec.parallel_for != nullptr && req_w > 1u && bwords > 1u && max_u64_slabs >= 2u && ws.p0_count >= 4096u) {
            uint32_t W_s12 = (req_w < 64u) ? req_w : 64u;
            if (W_s12 > bwords) W_s12 = bwords;
            if (W_s12 > static_cast<uint32_t>(max_u64_slabs)) W_s12 = static_cast<uint32_t>(max_u64_slabs);
            uint64_t* slab_u64_base = s12_arena.alloc_array<uint64_t>(static_cast<size_t>(W_s12) * col_u64_stride);
            if (!slab_u64_base) return WirehairV3_BufferTooSmall;
            Wh3S12WordMtCtx<ColIdx, IsRing> wctx{
                &code, &ws, slab_u64_base, col_u64_stride, work_bres,
                p.n_b, u_cnt, q_cnt, bwords, W_s12
            };
            exec.parallel_for(exec.exec_ctx, W_s12, wh3_s12_word_mt_worker<ColIdx, IsRing>, &wctx);
        } else if (avail_after >= need_64b) {
            uint8_t*  slab_buf = s12_arena.alloc_array<uint8_t>(static_cast<size_t>(p.n_b) * 64u);
            uint32_t* tile_e32 = IsRing ? s12_arena.alloc_array<uint32_t>(WH3_R2_PEEL_TILE_E) : nullptr;
            if (!slab_buf || (IsRing && !tile_e32)) return WirehairV3_BufferTooSmall;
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
                if constexpr (!IsRing) {
                    ker.propagate_peel_64b_u16(
                        slab_buf, reinterpret_cast<const uint16_t*>(ws.piv_col), ws.peel_deg,
                        ws.packed_edges_u16, ws.has_dep_bits, 0u, ws.p0_count,
                        ws.res_deg, ws.packed_edges_u16 + ws.res_edges_off,
                        q_cnt, work_bres, bwords, w_off, w_cnt);
                } else {
                    uint32_t t1 = 0u, pe_cur = 0u;
                    while (t1 < ws.p0_count) {
                        uint32_t t2 = t1, tile_pe = 0u;
                        while (t2 < ws.p0_count) {
                            const uint32_t d = ws.peel_deg[t2];
                            if (t2 > t1 && tile_pe + d > 16384u) break;
                            tile_pe += d;
                            ++t2;
                        }
                        uint32_t dst_e = 0u;
                        const uint16_t* src_e = ws.packed_edges_u16 + pe_cur;
                        for (uint32_t t = t1; t < t2; ++t) {
                            const uint32_t d = ws.peel_deg[t];
                            if (((ws.has_dep_bits[t >> 6] >> (t & 63u)) & 1ULL) == 0ULL) {
                                std::memset(tile_e32 + dst_e, 0, static_cast<size_t>(d) * sizeof(uint32_t));
                            } else {
                                uint32_t b8[8];
                                code.fill_rsl_bases(ws.piv_rsl[t], b8);
                                for (uint32_t i = 0u; i < d; ++i) tile_e32[dst_e + i] = code.decode_b8_edge16(b8, src_e[i]);
                            }
                            src_e += d;
                            dst_e += d;
                        }
                        std::memset(tile_e32 + tile_pe, 0, 48u * sizeof(uint32_t));
                        ker.propagate_peel_64b_u32(
                            slab_buf, reinterpret_cast<const uint32_t*>(ws.piv_col), ws.peel_deg,
                            tile_e32, ws.has_dep_bits, t1, t2,
                            nullptr, nullptr, 0u, work_bres, bwords, w_off, w_cnt);
                        pe_cur += tile_pe;
                        t1      = t2;
                    }
                    uint32_t k1 = 0u, re_cur = ws.res_edges_off;
                    while (k1 < q_cnt) {
                        uint32_t k2 = k1, tile_re = 0u;
                        while (k2 < q_cnt) {
                            const uint32_t d = ws.res_deg[k2];
                            if (k2 > k1 && tile_re + d > 16384u) break;
                            tile_re += d;
                            ++k2;
                        }
                        uint32_t dst_e = 0u;
                        const uint16_t* src_e = ws.packed_edges_u16 + re_cur;
                        for (uint32_t k = k1; k < k2; ++k) {
                            const uint32_t d = ws.res_deg[k];
                            uint32_t b8[8];
                            code.fill_rsl_bases(ws.res_rsl[k], b8);
                            for (uint32_t i = 0u; i < d; ++i) tile_e32[dst_e + i] = code.decode_b8_edge16(b8, src_e[i]);
                            src_e += d;
                            dst_e += d;
                        }
                        std::memset(tile_e32 + tile_re, 0, 48u * sizeof(uint32_t));
                        ker.propagate_peel_64b_u32(
                            slab_buf, nullptr, nullptr, nullptr, nullptr, 0u, 0u,
                            ws.res_deg + k1, tile_e32, k2 - k1,
                            work_bres + static_cast<size_t>(k1) * bwords, bwords, w_off, w_cnt);
                        re_cur += tile_re;
                        k1      = k2;
                    }
                }
            }
        } else if (IsRing && max_u64_slabs >= 4u) {
            uint64_t* slab4 = s12_arena.alloc_array<uint64_t>(static_cast<size_t>(p.n_b) * 4u);
            if (!slab4) return WirehairV3_BufferTooSmall;
            wh3_s12_prop_4word<ColIdx, IsRing>(code, ws, slab4, work_bres, p.n_b, u_cnt, q_cnt, bwords);
        } else {
            uint64_t* slab1 = s12_arena.alloc_array<uint64_t>(col_u64_stride);
            if (!slab1) return WirehairV3_BufferTooSmall;
            Wh3S12WordMtCtx<ColIdx, IsRing> wctx{
                &code, &ws, slab1, col_u64_stride, work_bres,
                p.n_b, u_cnt, q_cnt, bwords, 1u
            };
            wh3_s12_word_mt_worker<ColIdx, IsRing>(&wctx, 0u);
        }
    }

    // 3b. Linear-tape scalar tag propagation (0B `row_init_tag` when `b_dummy == 0`!) + compact uint16_t M4RI Panel LU!
    Wh3Arena tmp3{ws.s12_slab, ws.s12_slab_bytes, after_work_bres};
    uint64_t* r_tag      = tmp3.alloc_array<uint64_t>(q_cnt + 8u);
    uint32_t* first_word = tmp3.alloc_array<uint32_t>(q_cnt + 8u);
    uint32_t* last_word  = tmp3.alloc_array<uint32_t>(q_cnt + 8u);
    uint32_t* lu_perm    = tmp3.alloc_array<uint32_t>(q_cnt + 8u);
    uint32_t* m4ri_ops   = tmp3.alloc_array<uint32_t>(q_cnt + 8u);
    uint64_t* T_bres     = tmp3.alloc_array<uint64_t>(64u * static_cast<size_t>(bwords_max + 1u));
    uint64_t* T_tag      = tmp3.alloc_array<uint64_t>(64u);
    uint32_t* T_lw       = tmp3.alloc_array<uint32_t>(64u);
    uint64_t* inact_tag  = tmp3.alloc_array<uint64_t>(u_cnt + 8u);
    uint64_t* bkt_tag    = tmp3.alloc_array<uint64_t>(WH3_SKETCH_BKTS);
    uint64_t* bkt_free   = tmp3.alloc_array<uint64_t>(WH3_SKETCH_BKTS);
    if (!r_tag || !first_word || !last_word || !lu_perm || !m4ri_ops || !T_bres || !T_tag || !T_lw ||
        !inact_tag || !bkt_tag || !bkt_free) {
        return WirehairV3_BufferTooSmall;
    }

    std::memset(ws.total_tag, 0, static_cast<size_t>(p.n_b) * sizeof(uint64_t));
    {
        const uint16_t* ep = ws.packed_edges_u16;
        for (uint32_t t = 0; t < ws.p0_count; ++t) {
            if (t + 24u < ws.p0_count) {
                wh3_prefetch_w(ws.total_tag + ws.piv_col[t + 24u]);
                if (ws.row_init_tag != nullptr) {
                    const uint32_t r24 = ws.get_piv_row(t + 24u);
                    if (r24 < n_rx) wh3_prefetch_r(ws.row_init_tag + r24);
                }
            }
            const uint32_t r    = ws.get_piv_row(t);
            const uint32_t pcol = ws.piv_col[t];
            const uint32_t d    = ws.peel_deg[t];
            const uint16_t rsl  = IsRing ? ws.piv_rsl[t] : 0u;
            uint64_t acc = 0ULL;
            if (r < n_rx) {
                if (ws.row_init_tag != nullptr) {
                    acc = ws.row_init_tag[r];
                    for (uint32_t i = 0u; i < d; ++i) {
                        acc ^= ws.total_tag[code.decode_rsl_edge16(rsl, ep[i])];
                    }
                } else if constexpr (!IsRing) {
                    acc = wh3_col_aux_mask64(code.mask_key, pcol) ^
                          ((d > 0u) ? ker.xor_aux_masks_u16(ep, d, code.mask_key) : 0ULL);
                    for (uint32_t i = 0u; i < d; ++i) {
                        wh3_prefetch_r(ws.total_tag + ep[i + 36u]);
                        acc ^= ws.total_tag[ep[i]];
                    }
                } else {
                    acc = wh3_col_aux_mask64(code.mask_key, pcol);
                    for (uint32_t i = 0u; i < d; ++i) {
                        const uint32_t ci = code.decode_rsl_edge16(rsl, ep[i]);
                        acc ^= ws.total_tag[ci] ^ wh3_col_aux_mask64(code.mask_key, ci);
                    }
                }
            } else {
                for (uint32_t i = 0u; i < d; ++i) {
                    if constexpr (!IsRing) wh3_prefetch_r(ws.total_tag + ep[i + 36u]);
                    acc ^= ws.total_tag[code.decode_rsl_edge16(rsl, ep[i])];
                }
            }
            ep += d;
            ws.total_tag[pcol] = acc;
        }
        const uint16_t* rp = ws.packed_edges_u16 + ws.res_edges_off;
        for (uint32_t k = 0; k < q_cnt; ++k) {
            const uint32_t r   = ws.res_rows[k];
            const uint32_t d   = ws.res_deg[k];
            const uint16_t rsl = IsRing ? ws.res_rsl[k] : 0u;
            uint64_t acc = 0ULL;
            if (r < n_rx) {
                if (ws.row_init_tag != nullptr) {
                    acc = ws.row_init_tag[r];
                    for (uint32_t i = 0u; i < d; ++i) acc ^= ws.total_tag[code.decode_rsl_edge16(rsl, rp[i])];
                } else if constexpr (!IsRing) {
                    acc = (d > 0u) ? ker.xor_aux_masks_u16(rp, d, code.mask_key) : 0ULL;
                    for (uint32_t i = 0u; i < d; ++i) acc ^= ws.total_tag[rp[i]];
                } else {
                    for (uint32_t i = 0u; i < d; ++i) {
                        const uint32_t ci = code.decode_rsl_edge16(rsl, rp[i]);
                        acc ^= ws.total_tag[ci] ^ wh3_col_aux_mask64(code.mask_key, ci);
                    }
                }
            } else {
                for (uint32_t i = 0u; i < d; ++i) {
                    acc ^= ws.total_tag[code.decode_rsl_edge16(rsl, rp[i])];
                }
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
                if (d_def >= p.max_defic) return WirehairV3_NeedMore;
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

        // Emit compact uint16_t panel header + intra-panel ops + pivot physical indices (`q_cap < 65,535` up to K=4M!)
        if (tape_pos + 3u + 4u * n_ip + 2u * bk > p.max_lu_ops) return WirehairV3_NeedMore;
        ws.lu_tape[tape_pos++] = static_cast<uint16_t>((bk & 0xFFu) | (n_ip << 8));
        const uint32_t tp_ntgt = tape_pos;
        tape_pos += 2u;
        for (uint32_t i = 0u; i < n_ip; ++i) {
            if (!wh3_tape_put_u32(ws.lu_tape, tape_pos, p.max_lu_ops, intra_src[i])) return WirehairV3_NeedMore;
            if (!wh3_tape_put_u32(ws.lu_tape, tape_pos, p.max_lu_ops, intra_dst[i])) return WirehairV3_NeedMore;
        }
        for (uint32_t a = 0u; a < bk; ++a) {
            if (!wh3_tape_put_u32(ws.lu_tape, tape_pos, p.max_lu_ops, piv_phys[a])) return WirehairV3_NeedMore;
        }

        uint32_t n_tgt    = 0u;
        uint32_t cur_bank = 0u;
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
                        m4ri_ops[n_tgt++] = (r << 6) | 1u;
                        r_tag[r] ^= p0_tg;
                        if (p0_lw > last_word[r]) last_word[r] = p0_lw;
                    }
                }
                if (n_tgt > 0u) {
                    if (n_tgt > 1u) std::sort(m4ri_ops, m4ri_ops + n_tgt);
                    for (uint32_t i = 0u; i < n_tgt; ++i) {
                        if (!wh3_tape_emit_target(ws.lu_tape, tape_pos, p.max_lu_ops, cur_bank, m4ri_ops[i] >> 6, 1u)) {
                            return WirehairV3_NeedMore;
                        }
                    }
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
                    m4ri_ops[n_tgt++] = (r << 6) | mask;
                    r_tag[r] ^= T_tag[mask];
                    const uint32_t tlw = T_lw[mask];
                    if (tlw > last_word[r]) last_word[r] = tlw;
                }
                if (n_tgt > 0u) {
                    if (n_tgt > 1u) std::sort(m4ri_ops, m4ri_ops + n_tgt);
                    for (uint32_t i = 0u; i < n_tgt; ++i) {
                        if (!wh3_tape_emit_target(ws.lu_tape, tape_pos, p.max_lu_ops, cur_bank, m4ri_ops[i] >> 6, m4ri_ops[i] & 63u)) {
                            return WirehairV3_NeedMore;
                        }
                    }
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
        uint32_t patch_nt = tp_ntgt;
        wh3_tape_put_u32(ws.lu_tape, patch_nt, p.max_lu_ops, n_tgt);
        rank += bk;
    }

    for (uint32_t c_rem = col; c_rem < u_cnt; ++c_rem) {
        if (ws.inact_piv_row[c_rem] < 0) {
            if (d_def >= p.max_defic) return WirehairV3_NeedMore;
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

    // 3c. Bottom-Up Back-Substitution on Packed Upper-Triangular `ws.bres_echelon` -> `(inact_tag, ws.inact_free)`!
    std::memset(inact_tag,     0, static_cast<size_t>(u_cnt) * sizeof(uint64_t));
    std::memset(ws.inact_free, 0, static_cast<size_t>(u_cnt) * sizeof(uint64_t));

    for (uint32_t a = 0; a < d_def; ++a) {
        ws.inact_free[ws.free_inact_cols[a]] = (1ULL << a);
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
                    fr ^= ws.inact_free[col2];
                }
                word &= (word - 1ULL);
            }
        }
        inact_tag[uj]     = tg;
        ws.inact_free[uj] = fr;
    }

    // 3d. Pre-compile compact uint16_t sparse M4RI Back-Substitution tape onto `ws.lu_tape` (`0` Stage-2 bres_echelon reads!)
    ws.bsub_tape_end = ws.lu_tape_len;
    if (u_cnt > 0u) {
        uint32_t btp    = ws.lu_tape_len;
        uint32_t er_lim = ws.rank_count;
        for (uint32_t w_idx = ws.bres_words; w_idx > 0u; --w_idx) {
            const uint32_t w     = w_idx - 1u;
            const uint32_t w_beg = w << 6;
            const uint32_t w_end = (w_beg + 64u < u_cnt) ? (w_beg + 64u) : u_cnt;
            uint32_t c_hi = w_end;
            while (c_hi > w_beg) {
                const uint32_t c_lo  = (c_hi - w_beg > 6u) ? (c_hi - 6u) : w_beg;
                const uint32_t width = c_hi - c_lo;
                if (!wh3_tape_put_u32(ws.lu_tape, btp, p.max_lu_ops, c_lo | (width << 24))) return WirehairV3_NeedMore;
                const uint32_t tp_nb = btp;
                if (btp + 2u > p.max_lu_ops) return WirehairV3_NeedMore;
                btp += 2u;
                for (uint32_t j_rem = c_hi; j_rem > c_lo; --j_rem) {
                    const uint32_t uj = j_rem - 1u;
                    const int32_t  er = ws.inact_piv_row[uj];
                    if (er < 0) {
                        if (!wh3_tape_put_u32(ws.lu_tape, btp, p.max_lu_ops, UINT32_MAX)) return WirehairV3_NeedMore;
                    } else {
                        const uint64_t rw0 = ws.bres_echelon[ws.bres_row_off[er]];
                        uint32_t imask = 0u;
                        for (uint32_t col2 = uj + 1u; col2 < c_hi; ++col2) {
                            if ((rw0 >> (col2 & 63u)) & 1ULL) imask |= (1u << (col2 - c_lo));
                        }
                        if (!wh3_tape_put_u32(ws.lu_tape, btp, p.max_lu_ops, (ws.echelon_phys_row[er] << 6) | imask)) {
                            return WirehairV3_NeedMore;
                        }
                    }
                }
                while (er_lim > 0u && ws.echelon_piv_col[er_lim - 1u] >= c_lo) --er_lim;
                uint32_t nb       = 0u;
                uint32_t cur_bank = 0u;
                if (er_lim > 0u) {
                    const uint32_t shift0 = c_lo & 63u;
                    const uint64_t bmask  = (1ULL << width) - 1ULL;
                    for (uint32_t er = 0u; er < er_lim; ++er) {
                        const uint32_t rw_w0 = ws.bres_row_w0[er];
                        if (w < rw_w0 || w >= rw_w0 + ws.bres_row_wlen[er]) continue;
                        const uint64_t rw_w = ws.bres_echelon[ws.bres_row_off[er] + (w - rw_w0)];
                        const uint32_t mask = static_cast<uint32_t>((rw_w >> shift0) & bmask);
                        if (mask != 0u) {
                            m4ri_ops[nb++] = (ws.echelon_phys_row[er] << 6) | mask;
                        }
                    }
                    if (nb > 1u) std::sort(m4ri_ops, m4ri_ops + nb);
                    for (uint32_t i = 0u; i < nb; ++i) {
                        if (!wh3_tape_emit_target(ws.lu_tape, btp, p.max_lu_ops, cur_bank, m4ri_ops[i] >> 6, m4ri_ops[i] & 63u)) {
                            return WirehairV3_NeedMore;
                        }
                    }
                }
                uint32_t patch_nb = tp_nb;
                wh3_tape_put_u32(ws.lu_tape, patch_nb, p.max_lu_ops, nb);
                c_hi = c_lo;
            }
        }
        ws.bsub_tape_end = btp;
    }

    // 3e. Propagate homogeneous (delta_tag, transient total_free) & sketch tags inside `ws.s12_slab` (`0 B` persistent total_free!)
    {
        const size_t before_delta = tmp3.used;
        uint64_t* delta_tag  = tmp3.alloc_array<uint64_t>(p.n_b);
        uint64_t* total_free = (d_def > 0u) ? tmp3.alloc_array<uint64_t>(p.n_b) : nullptr;
        if (!delta_tag || (d_def > 0u && !total_free)) return WirehairV3_BufferTooSmall;
        std::memset(delta_tag, 0, static_cast<size_t>(p.n_b) * sizeof(uint64_t));
        if (d_def > 0u) std::memset(total_free, 0, static_cast<size_t>(p.n_b) * sizeof(uint64_t));
        for (uint32_t j = 0; j < u_cnt; ++j) {
            const uint32_t c = ws.inact_cols[j];
            delta_tag[c] = inact_tag[j];
            if (d_def > 0u) total_free[c] = ws.inact_free[j];
        }
        const uint16_t* ep = ws.packed_edges_u16;
        if (d_def == 0u) {
            for (uint32_t t = 0; t < ws.p0_count; ++t) {
                const uint32_t d = ws.peel_deg[t];
                if (((ws.has_dep_bits[t >> 6] >> (t & 63u)) & 1ULL) == 0ULL) {
                    ep += d;
                    continue;
                }
                if (t + 24u < ws.p0_count) wh3_prefetch_w(delta_tag + ws.piv_col[t + 24u]);
                const uint16_t rsl = IsRing ? ws.piv_rsl[t] : 0u;
                uint64_t dt = 0ULL;
                for (uint32_t i = 0u; i < d; ++i) {
                    if constexpr (!IsRing) wh3_prefetch_r(delta_tag + ep[i + 36u]);
                    dt ^= delta_tag[code.decode_rsl_edge16(rsl, ep[i])];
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
                if (t + 24u < ws.p0_count) wh3_prefetch_w(delta_tag + ws.piv_col[t + 24u]);
                const uint16_t rsl = IsRing ? ws.piv_rsl[t] : 0u;
                uint64_t dt = 0ULL, fr = 0ULL;
                for (uint32_t i = 0u; i < d; ++i) {
                    const uint32_t c = code.decode_rsl_edge16(rsl, ep[i]);
                    dt ^= delta_tag[c];
                    fr ^= total_free[c];
                }
                ep += d;
                const uint32_t pcol = ws.piv_col[t];
                delta_tag[pcol]  = dt;
                total_free[pcol] = fr;
            }
        }
        ker.xor_buf(reinterpret_cast<uint8_t*>(ws.total_tag),
                    reinterpret_cast<const uint8_t*>(delta_tag),
                    static_cast<size_t>(p.n_b) * sizeof(uint64_t));

        std::memset(bkt_tag,  0, WH3_SKETCH_BKTS * sizeof(uint64_t));
        std::memset(bkt_free, 0, WH3_SKETCH_BKTS * sizeof(uint64_t));
        if (exec.parallel_for != nullptr && req_w > 1u && p.n_b >= 16384u) {
            const uint32_t W_sk = (req_w < 16u) ? req_w : 16u;
            uint64_t* bkt_slices = tmp3.alloc_array<uint64_t>(static_cast<size_t>(W_sk) * 2u * WH3_SKETCH_BKTS);
            if (bkt_slices != nullptr) {
                Wh3S1SketchTagsMtCtx sk_ctx{&ker, bkt_slices, ws.total_tag, total_free, p.n_b, code.sketch_key, d_def > 0u, W_sk};
                exec.parallel_for(exec.exec_ctx, W_sk, wh3_s1_sketch_tags_worker, &sk_ctx);
                for (uint32_t w = 0u; w < W_sk; ++w) {
                    const uint64_t* stg = bkt_slices + static_cast<size_t>(w) * 2u * WH3_SKETCH_BKTS;
                    const uint64_t* sfr = stg + WH3_SKETCH_BKTS;
                    ker.xor_buf(reinterpret_cast<uint8_t*>(bkt_tag), reinterpret_cast<const uint8_t*>(stg), WH3_SKETCH_BKTS * sizeof(uint64_t));
                    if (d_def > 0u) {
                        ker.xor_buf(reinterpret_cast<uint8_t*>(bkt_free), reinterpret_cast<const uint8_t*>(sfr), WH3_SKETCH_BKTS * sizeof(uint64_t));
                    }
                }
            } else {
                ker.accum_sketch8_tags(bkt_tag, bkt_free, ws.total_tag, total_free, 0u, p.n_b, code.sketch_key, d_def > 0u);
            }
        } else {
            ker.accum_sketch8_tags(bkt_tag, bkt_free, ws.total_tag, total_free, 0u, p.n_b, code.sketch_key, d_def > 0u);
        }
        tmp3.used = before_delta;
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

    // Write C0_lo / C0_hi / C1_lo into `ws.close_c_buf` (WH3_PH_S12 | WH3_PH_S13 -> 0 phase-disjoint copy!):
    uint64_t* C0_lo = ws.close_c_buf;
    uint64_t* C0_hi = C0_lo + n_rows;
    uint64_t* C1_lo = C0_hi + n_rows;
    for (uint32_t b = 0; b < WH3_CLOSURE_B0; ++b) {
        C0_lo[b] = (1ULL << b) ^ dot_proj(code.R0_mat[b], bkt_tag);
        C0_hi[b] = dot_proj(code.R0_mat[b], bkt_free);
        C1_lo[b] = 0ULL;
    }
    for (uint32_t m = 0; m < ws.left_row_count; ++m) {
        const uint32_t rr = 12u + m;
        C0_lo[rr] = r_tag[ws.left_res_rows[m]];
        C0_hi[rr] = 0ULL;
        C1_lo[rr] = 0ULL;
    }
    for (uint32_t k = 0; k < WH3_CLOSURE_H; ++k) {
        const uint32_t rr = 12u + ws.left_row_count + k;
        C0_lo[rr] = (code.T_mat[k] << 12) ^ dot_proj(code.RH_mat[k], bkt_tag);
        C0_hi[rr] = dot_proj(code.RH_mat[k], bkt_free);
        C1_lo[rr] = (1ULL << (12u + k));
    }

    // 4. Stage 1.3 (WH3_PH_S13): Certified Closure Gauss-Jordan in `ws.s13_slab` (16-row L1D-tiled `elim_scratch`!)
    Wh3Arena tmp4{ws.s13_slab, ws.s13_slab_bytes, 0u};
    uint32_t* row_perm = tmp4.alloc_array<uint32_t>(n_rows);
    uint32_t* act_rows = tmp4.alloc_array<uint32_t>(n_rows);
    uint64_t* act_f    = tmp4.alloc_array<uint64_t>(n_rows);
    if (!row_perm || !act_rows || !act_f) return WirehairV3_BufferTooSmall;
    const size_t tmp4_mat_base = tmp4.used;

    uint32_t num_u64_lanes = 0u, tail_bytes = 0u;
    wh3_split_sparse_lanes(block_bytes, num_u64_lanes, tail_bytes);

    // 4a. Certified 2-Step Compact `[n_rows x n_var]` Gauss-Jordan left-inverse over GF(2^64) into `ws.M64_inv`
    {
        tmp4.used = tmp4_mat_base;
        const uint32_t stride = n_var;
        uint64_t* mat          = tmp4.alloc_array<uint64_t>(static_cast<size_t>(n_rows) * stride);
        uint64_t* elim_scratch = tmp4.alloc_array<uint64_t>(16u * static_cast<size_t>(stride));
        if (!mat || !elim_scratch) return WirehairV3_BufferTooSmall;
        auto fill_gf64_row = [&](uint64_t* mr, uint32_t src_r) noexcept {
            for (uint32_t c = 0; c < 64u; ++c) {
                uint64_t v = ((C0_lo[src_r] >> c) & 1ULL);
                if ((C1_lo[src_r] >> c) & 1ULL) v ^= 2ULL; // theta = x = 2
                mr[c] = v;
            }
            for (uint32_t a = 0; a < d_def; ++a) {
                mr[64u + a] = ((C0_hi[src_r] >> a) & 1ULL);
            }
        };

        // Pass 1: select exact `n_var` independent pivot rows `row_perm[0..n_var-1]`
        for (uint32_t r = 0; r < n_rows; ++r) {
            fill_gf64_row(mat + static_cast<size_t>(r) * stride, r);
            row_perm[r] = r;
        }
        uint32_t r_piv = 0u;
        for (uint32_t col_i = 0; col_i < n_var; ++col_i) {
            int32_t piv = -1;
            for (uint32_t r = r_piv; r < n_rows; ++r) {
                if (mat[static_cast<size_t>(r) * stride + col_i] != 0ULL) {
                    piv = static_cast<int32_t>(r);
                    break;
                }
            }
            if (piv < 0) return WirehairV3_NeedMore;
            const uint32_t upiv = static_cast<uint32_t>(piv);
            if (upiv != r_piv) {
                uint64_t* ra = mat + static_cast<size_t>(r_piv) * stride;
                uint64_t* rb = mat + static_cast<size_t>(upiv)  * stride;
                for (uint32_t j = col_i; j < stride; ++j) {
                    const uint64_t tv = ra[j]; ra[j] = rb[j]; rb[j] = tv;
                }
                const uint32_t tp = row_perm[r_piv]; row_perm[r_piv] = row_perm[upiv]; row_perm[upiv] = tp;
            }
            uint64_t* prow = mat + static_cast<size_t>(r_piv) * stride;
            const uint32_t rem_lanes = stride - col_i;
            const size_t   rem_bytes = static_cast<size_t>(rem_lanes) * sizeof(uint64_t);
            const uint64_t inv_p = gf64_inv_ref(prow[col_i]);
            if (inv_p != 1ULL) {
                ker.gf64_matvec_lanes(reinterpret_cast<uint8_t*>(elim_scratch), &inv_p,
                                      reinterpret_cast<const uint8_t*>(prow + col_i),
                                      1u, 1u, rem_bytes, rem_lanes);
                std::memcpy(prow + col_i, elim_scratch, rem_bytes);
            }
            uint32_t m_act = 0u;
            for (uint32_t r = r_piv + 1u; r < n_rows; ++r) {
                const uint64_t f = mat[static_cast<size_t>(r) * stride + col_i];
                if (f != 0ULL) {
                    act_rows[m_act] = r;
                    act_f[m_act]    = f;
                    ++m_act;
                }
            }
            for (uint32_t mb = 0u; mb < m_act; mb += 16u) {
                const uint32_t mc = (m_act - mb < 16u) ? (m_act - mb) : 16u;
                ker.gf64_matvec_lanes(reinterpret_cast<uint8_t*>(elim_scratch), act_f + mb,
                                      reinterpret_cast<const uint8_t*>(prow + col_i),
                                      mc, 1u, rem_bytes, rem_lanes);
                for (uint32_t m = 0u; m < mc; ++m) {
                    uint64_t* rrow = mat + static_cast<size_t>(act_rows[mb + m]) * stride + col_i;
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

        // Pass 2: invert square `[n_var x n_var]` submatrix directly into `ws.M64_inv` (`0 B` augmented identity!)
        const size_t inv_bytes = static_cast<size_t>(n_var) * sizeof(uint64_t);
        std::memset(ws.M64_inv, 0, static_cast<size_t>(n_var) * inv_bytes);
        for (uint32_t i = 0; i < n_var; ++i) {
            fill_gf64_row(mat + static_cast<size_t>(i) * stride, ws.close_piv_rows64[i]);
            ws.M64_inv[static_cast<size_t>(i) * n_var + i] = 1ULL;
        }
        for (uint32_t col_i = 0; col_i < n_var; ++col_i) {
            uint64_t* prow = mat        + static_cast<size_t>(col_i) * stride;
            uint64_t* irow = ws.M64_inv + static_cast<size_t>(col_i) * n_var;
            const uint32_t rem_lanes = stride - col_i;
            const size_t   rem_bytes = static_cast<size_t>(rem_lanes) * sizeof(uint64_t);
            const uint64_t inv_p = gf64_inv_ref(prow[col_i]);
            if (inv_p != 1ULL) {
                ker.gf64_matvec_lanes(reinterpret_cast<uint8_t*>(elim_scratch), &inv_p,
                                      reinterpret_cast<const uint8_t*>(prow + col_i),
                                      1u, 1u, rem_bytes, rem_lanes);
                std::memcpy(prow + col_i, elim_scratch, rem_bytes);
                ker.gf64_matvec_lanes(reinterpret_cast<uint8_t*>(elim_scratch), &inv_p,
                                      reinterpret_cast<const uint8_t*>(irow),
                                      1u, 1u, inv_bytes, n_var);
                std::memcpy(irow, elim_scratch, inv_bytes);
            }
            uint32_t m_act = 0u;
            for (uint32_t r = 0; r < n_var; ++r) {
                if (r == col_i) continue;
                const uint64_t f = mat[static_cast<size_t>(r) * stride + col_i];
                if (f != 0ULL) {
                    act_rows[m_act] = r;
                    act_f[m_act]    = f;
                    ++m_act;
                }
            }
            for (uint32_t mb = 0u; mb < m_act; mb += 16u) {
                const uint32_t mc = (m_act - mb < 16u) ? (m_act - mb) : 16u;
                ker.gf64_matvec_lanes(reinterpret_cast<uint8_t*>(elim_scratch), act_f + mb,
                                      reinterpret_cast<const uint8_t*>(prow + col_i),
                                      mc, 1u, rem_bytes, rem_lanes);
                for (uint32_t m = 0u; m < mc; ++m) {
                    uint64_t* rrow = mat + static_cast<size_t>(act_rows[mb + m]) * stride + col_i;
                    ker.xor_buf(reinterpret_cast<uint8_t*>(rrow),
                                reinterpret_cast<const uint8_t*>(elim_scratch) + static_cast<size_t>(m) * rem_bytes,
                                rem_bytes);
                }
                ker.gf64_matvec_lanes(reinterpret_cast<uint8_t*>(elim_scratch), act_f + mb,
                                      reinterpret_cast<const uint8_t*>(irow),
                                      mc, 1u, inv_bytes, n_var);
                for (uint32_t m = 0u; m < mc; ++m) {
                    uint64_t* ir = ws.M64_inv + static_cast<size_t>(act_rows[mb + m]) * n_var;
                    ker.xor_buf(reinterpret_cast<uint8_t*>(ir),
                                reinterpret_cast<const uint8_t*>(elim_scratch) + static_cast<size_t>(m) * inv_bytes,
                                inv_bytes);
                }
            }
        }
    }

    // 4b. Unconditional Portable 2-Step Wh3U128 S-TAIL inversion over GF(2^D) into `ws.Mtail_inv`
    if (tail_bytes > 0u) {
        tmp4.used = tmp4_mat_base;
        const uint32_t stride = n_var;
        Wh3U128* mat = tmp4.alloc_array<Wh3U128>(static_cast<size_t>(n_rows) * stride);
        if (!mat || !ws.Mtail_inv) return WirehairV3_BufferTooSmall;
        auto fill_tail_row = [&](Wh3U128* mr, uint32_t src_r) noexcept {
            for (uint32_t c = 0; c < 64u; ++c) {
                uint64_t v = ((C0_lo[src_r] >> c) & 1ULL);
                if ((C1_lo[src_r] >> c) & 1ULL) v ^= 2ULL;
                mr[c] = Wh3U128::from_u64(v);
            }
            for (uint32_t a = 0; a < d_def; ++a) {
                mr[64u + a] = Wh3U128::from_u64((C0_hi[src_r] >> a) & 1ULL);
            }
        };

        for (uint32_t r = 0; r < n_rows; ++r) {
            fill_tail_row(mat + static_cast<size_t>(r) * stride, r);
            row_perm[r] = r;
        }
        uint32_t r_piv = 0u;
        for (uint32_t col_i = 0; col_i < n_var; ++col_i) {
            int32_t piv = -1;
            for (uint32_t r = r_piv; r < n_rows; ++r) {
                if (!mat[static_cast<size_t>(r) * stride + col_i].is_zero()) {
                    piv = static_cast<int32_t>(r);
                    break;
                }
            }
            if (piv < 0) return WirehairV3_NeedMore;
            const uint32_t upiv = static_cast<uint32_t>(piv);
            if (upiv != r_piv) {
                Wh3U128* ra = mat + static_cast<size_t>(r_piv) * stride;
                Wh3U128* rb = mat + static_cast<size_t>(upiv)  * stride;
                for (uint32_t j = col_i; j < stride; ++j) {
                    const Wh3U128 tv = ra[j]; ra[j] = rb[j]; rb[j] = tv;
                }
                const uint32_t tp = row_perm[r_piv]; row_perm[r_piv] = row_perm[upiv]; row_perm[upiv] = tp;
            }
            Wh3U128* prow = mat + static_cast<size_t>(r_piv) * stride;
            const Wh3U128 inv_p = wh3_tail_inv(prow[col_i], tail_bytes);
            for (uint32_t j = col_i; j < stride; ++j) {
                prow[j] = wh3_tail_mul(prow[j], inv_p, tail_bytes);
            }
            for (uint32_t r = r_piv + 1u; r < n_rows; ++r) {
                Wh3U128* rrow = mat + static_cast<size_t>(r) * stride;
                const Wh3U128 f = rrow[col_i];
                if (f.is_zero()) continue;
                for (uint32_t j = col_i; j < stride; ++j) {
                    if (!prow[j].is_zero()) rrow[j] ^= wh3_tail_mul(f, prow[j], tail_bytes);
                }
            }
            ++r_piv;
        }
        for (uint32_t i = 0; i < n_var; ++i) {
            ws.close_piv_rows_tail[i] = row_perm[i];
        }

        std::memset(ws.Mtail_inv, 0, static_cast<size_t>(n_var) * n_var * sizeof(Wh3U128));
        for (uint32_t i = 0; i < n_var; ++i) {
            fill_tail_row(mat + static_cast<size_t>(i) * stride, ws.close_piv_rows_tail[i]);
            ws.Mtail_inv[static_cast<size_t>(i) * n_var + i] = Wh3U128::from_u64(1ULL);
        }
        for (uint32_t col_i = 0; col_i < n_var; ++col_i) {
            Wh3U128* prow = mat          + static_cast<size_t>(col_i) * stride;
            Wh3U128* irow = ws.Mtail_inv + static_cast<size_t>(col_i) * n_var;
            const Wh3U128 inv_p = wh3_tail_inv(prow[col_i], tail_bytes);
            for (uint32_t j = col_i; j < stride; ++j) {
                prow[j] = wh3_tail_mul(prow[j], inv_p, tail_bytes);
            }
            for (uint32_t j = 0; j < n_var; ++j) {
                irow[j] = wh3_tail_mul(irow[j], inv_p, tail_bytes);
            }
            for (uint32_t r = 0; r < n_var; ++r) {
                if (r == col_i) continue;
                Wh3U128* rrow = mat + static_cast<size_t>(r) * stride;
                const Wh3U128 f = rrow[col_i];
                if (f.is_zero()) continue;
                for (uint32_t j = col_i; j < stride; ++j) {
                    if (!prow[j].is_zero()) rrow[j] ^= wh3_tail_mul(f, prow[j], tail_bytes);
                }
                Wh3U128* ir = ws.Mtail_inv + static_cast<size_t>(r) * n_var;
                for (uint32_t j = 0; j < n_var; ++j) {
                    if (!irow[j].is_zero()) ir[j] ^= wh3_tail_mul(f, irow[j], tail_bytes);
                }
            }
        }
    }

    // On Decoder (`rx_ids != nullptr`) when `b_dummy == 0`: fuse `wh3_col_aux_mask64` directly into `ws.total_tag[c]`
    // once after all NeedMore checks succeed so streamed DecOut runs with `NeedTag = false` (`0` xor_aux_masks)!
    if (rx_ids != nullptr && p.b_dummy == 0u) {
        for (uint32_t c = 0u; c < p.n_b; ++c) {
            ws.total_tag[c] ^= wh3_col_aux_mask64(code.mask_key, c);
        }
    }

    return WirehairV3_Success;
}

// ============================================================================
// Stage 2: Compiled Super-Strip Payload Execution (In-Place Encoder & Shared-Strip 63T Decoder!)
// ============================================================================

struct Wh3R1MissCacheView {
    uint64_t* fused_tag     = nullptr;
    uint32_t* sys_ids       = nullptr;
    uint32_t* tap_off       = nullptr;
    uint16_t* tap_cols      = nullptr;
    uint32_t  cached_rows   = 0u;
    uint32_t  resume_sys_id = 0u;
};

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
    const Wh3R1MissCacheView*            r1_miss_cache;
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
        v.rx_slots   = nullptr;
        v.rx_slots16 = nullptr;
        v.main_base  = base + byte_off;
        if (enc->final_block_bytes < enc->block_bytes && enc->owned_msg == nullptr) {
            v.alt_base = ctx.enc_pad_last + byte_off;
            v.k_split  = enc->K - 1u;
        } else {
            v.alt_base = base + static_cast<size_t>(enc->K - 1u) * ctx.block_bytes + byte_off;
            v.k_split  = enc->K;
        }
    } else {
        const Wh3DecoderBase* dec = ctx.dec_base;
        v.rx_slots16 = dec->small_pool ? dec->rx_slots16 : nullptr;
        v.rx_slots   = dec->small_pool ? nullptr : dec->rx_slots32;
        v.main_base  = dec->output_blocks + byte_off;
        v.alt_base   = (dec->extra_blocks != nullptr) ? (dec->extra_blocks + byte_off) : nullptr;
        v.k_split    = dec->K;
    }
    return v;
}

template <typename ColIdx, bool IsRing>
inline void wh3_exec_peel_fwd_range(
    const Wh3CodeStatic<ColIdx, IsRing>& code,
    const Wh3SolveWorkspace<ColIdx, IsRing>& ws,
    const Wh3KernelTable& ker,
    uint8_t* col_base,
    size_t col_stride,
    const Wh3RxStripView& rx_view,
    uint32_t* tile_u32,
    uint32_t tb,
    uint32_t te,
    uint32_t pe_off,
    size_t strip_len) noexcept
{
    if (tb >= te) return;
    if constexpr (!IsRing) {
        if (!ws.small_rows) {
            ker.exec_peel_stage2_u16(
                col_base, col_stride, rx_view, ws.piv_row32,
                reinterpret_cast<const uint16_t*>(ws.piv_col), ws.peel_deg,
                ws.packed_edges_u16 + pe_off, tb, te, strip_len);
        } else {
            uint32_t pe_cur = pe_off;
            for (uint32_t t1 = tb; t1 < te; t1 += 512u) {
                const uint32_t cnt = (te - t1 < 512u) ? (te - t1) : 512u;
                uint32_t pe_step = 0u;
                for (uint32_t i = 0u; i < cnt; ++i) {
                    tile_u32[i] = ws.piv_row16[t1 + i];
                    pe_step    += ws.peel_deg[t1 + i];
                }
                ker.exec_peel_stage2_u16(
                    col_base, col_stride, rx_view, tile_u32,
                    reinterpret_cast<const uint16_t*>(ws.piv_col) + t1,
                    ws.peel_deg + t1, ws.packed_edges_u16 + pe_cur,
                    0u, cnt, strip_len);
                pe_cur += pe_step;
            }
        }
    } else {
        uint32_t t1 = tb, pe_cur = pe_off;
        while (t1 < te) {
            uint32_t t2 = t1, tile_pe = 0u;
            while (t2 < te) {
                const uint32_t d = ws.peel_deg[t2];
                if (t2 > t1 && tile_pe + d > 16384u) break;
                tile_pe += d;
                ++t2;
            }
            uint32_t dst_e = 0u;
            const uint16_t* src_e = ws.packed_edges_u16 + pe_cur;
            for (uint32_t t = t1; t < t2; ++t) {
                const uint32_t d = ws.peel_deg[t];
                uint32_t b8[8];
                code.fill_rsl_bases(ws.piv_rsl[t], b8);
                for (uint32_t i = 0u; i < d; ++i) tile_u32[dst_e + i] = code.decode_b8_edge16(b8, src_e[i]);
                src_e += d;
                dst_e += d;
            }
            std::memset(tile_u32 + tile_pe, 0, 48u * sizeof(uint32_t));
            ker.exec_peel_stage2_u32(
                col_base, col_stride, rx_view, ws.piv_row32,
                reinterpret_cast<const uint32_t*>(ws.piv_col), ws.peel_deg,
                tile_u32, t1, t2, strip_len);
            pe_cur += tile_pe;
            t1      = t2;
        }
    }
}

template <typename ColIdx, bool IsRing>
inline void wh3_exec_res_rhs_range(
    const Wh3CodeStatic<ColIdx, IsRing>& code,
    const Wh3SolveWorkspace<ColIdx, IsRing>& ws,
    const Wh3KernelTable& ker,
    uint8_t* strip_res,
    size_t sc,
    const uint8_t* col_base,
    size_t col_stride,
    const Wh3RxStripView& rx_view,
    uint32_t* tile_u32,
    uint32_t kb,
    uint32_t ke,
    uint32_t re_off_start,
    size_t strip_len) noexcept
{
    if (kb >= ke) return;
    if constexpr (!IsRing) {
        (void)code; (void)tile_u32;
        ker.exec_res_rhs_u16(
            strip_res + static_cast<size_t>(kb) * sc, sc, col_base, col_stride, rx_view,
            ws.res_rows + kb, ws.res_deg + kb, ws.packed_edges_u16 + re_off_start,
            ke - kb, strip_len);
    } else {
        uint32_t k1 = kb, re_cur = re_off_start;
        while (k1 < ke) {
            uint32_t k2 = k1, tile_re = 0u;
            while (k2 < ke) {
                const uint32_t d = ws.res_deg[k2];
                if (k2 > k1 && tile_re + d > 16384u) break;
                tile_re += d;
                ++k2;
            }
            uint32_t dst_e = 0u;
            const uint16_t* src_e = ws.packed_edges_u16 + re_cur;
            for (uint32_t k = k1; k < k2; ++k) {
                const uint32_t d = ws.res_deg[k];
                uint32_t b8[8];
                code.fill_rsl_bases(ws.res_rsl[k], b8);
                for (uint32_t i = 0u; i < d; ++i) tile_u32[dst_e + i] = code.decode_b8_edge16(b8, src_e[i]);
                src_e += d;
                dst_e += d;
            }
            std::memset(tile_u32 + tile_re, 0, 48u * sizeof(uint32_t));
            ker.exec_res_rhs_u32(
                strip_res + static_cast<size_t>(k1) * sc, sc, col_base, col_stride, rx_view,
                ws.res_rows + k1, ws.res_deg + k1, tile_u32, k2 - k1, strip_len);
            re_cur += tile_re;
            k1      = k2;
        }
    }
}

template <typename ColIdx, bool IsRing>
inline void wh3_exec_peel_homog_range(
    const Wh3CodeStatic<ColIdx, IsRing>& code,
    const Wh3SolveWorkspace<ColIdx, IsRing>& ws,
    const Wh3KernelTable& ker,
    uint8_t* col_base,
    size_t col_stride,
    uint32_t* tile_u32,
    uint32_t tb,
    uint32_t te,
    uint32_t pe_beg_off,
    uint32_t pe_end_off,
    size_t strip_len,
    bool reverse) noexcept
{
    if (tb >= te) return;
    if constexpr (!IsRing) {
        (void)code; (void)tile_u32;
        ker.exec_peel_homog_u16(
            col_base, col_stride, reinterpret_cast<const uint16_t*>(ws.piv_col), ws.peel_deg,
            ws.packed_edges_u16 + (reverse ? pe_end_off : pe_beg_off),
            ws.has_dep_bits, tb, te, strip_len, reverse);
    } else if (!reverse) {
        uint32_t t1 = tb, pe_cur = pe_beg_off;
        while (t1 < te) {
            uint32_t t2 = t1, tile_pe = 0u;
            while (t2 < te) {
                const uint32_t d = ws.peel_deg[t2];
                if (t2 > t1 && tile_pe + d > 16384u) break;
                tile_pe += d;
                ++t2;
            }
            uint32_t dst_e = 0u;
            const uint16_t* src_e = ws.packed_edges_u16 + pe_cur;
            for (uint32_t t = t1; t < t2; ++t) {
                const uint32_t d = ws.peel_deg[t];
                if (((ws.has_dep_bits[t >> 6] >> (t & 63u)) & 1ULL) == 0ULL) {
                    std::memset(tile_u32 + dst_e, 0, static_cast<size_t>(d) * sizeof(uint32_t));
                } else {
                    uint32_t b8[8];
                    code.fill_rsl_bases(ws.piv_rsl[t], b8);
                    for (uint32_t i = 0u; i < d; ++i) tile_u32[dst_e + i] = code.decode_b8_edge16(b8, src_e[i]);
                }
                src_e += d;
                dst_e += d;
            }
            std::memset(tile_u32 + tile_pe, 0, 48u * sizeof(uint32_t));
            ker.exec_peel_homog_u32(
                col_base, col_stride, reinterpret_cast<const uint32_t*>(ws.piv_col), ws.peel_deg,
                tile_u32, ws.has_dep_bits, t1, t2, strip_len, false);
            pe_cur += tile_pe;
            t1      = t2;
        }
    } else {
        uint32_t t2 = te, pe_cur_end = pe_end_off;
        while (t2 > tb) {
            uint32_t t1 = t2, tile_pe = 0u;
            while (t1 > tb) {
                const uint32_t d = ws.peel_deg[t1 - 1u];
                if (t1 < t2 && tile_pe + d > 16384u) break;
                tile_pe += d;
                --t1;
            }
            const uint32_t pe_cur_beg = pe_cur_end - tile_pe;
            uint32_t dst_e = 0u;
            const uint16_t* src_e = ws.packed_edges_u16 + pe_cur_beg;
            for (uint32_t t = t1; t < t2; ++t) {
                const uint32_t d = ws.peel_deg[t];
                if (((ws.has_dep_bits[t >> 6] >> (t & 63u)) & 1ULL) == 0ULL) {
                    std::memset(tile_u32 + dst_e, 0, static_cast<size_t>(d) * sizeof(uint32_t));
                } else {
                    uint32_t b8[8];
                    code.fill_rsl_bases(ws.piv_rsl[t], b8);
                    for (uint32_t i = 0u; i < d; ++i) tile_u32[dst_e + i] = code.decode_b8_edge16(b8, src_e[i]);
                }
                src_e += d;
                dst_e += d;
            }
            std::memset(tile_u32 + tile_pe, 0, 48u * sizeof(uint32_t));
            ker.exec_peel_homog_u32(
                col_base, col_stride, reinterpret_cast<const uint32_t*>(ws.piv_col), ws.peel_deg,
                tile_u32 + tile_pe, ws.has_dep_bits, t1, t2, strip_len, true);
            pe_cur_end = pe_cur_beg;
            t2         = t1;
        }
    }
}

template <typename ColIdx, bool IsRing>
inline void wh3_stage2_lu_and_bsub(
    const Wh3SolveWorkspace<ColIdx, IsRing>& ws,
    const Wh3KernelTable& ker,
    uint8_t* col_base,
    size_t col_stride,
    uint8_t* strip_res,
    uint8_t* gray_tab,
    uint32_t* ops32,
    size_t sc,
    size_t strip_len) noexcept
{
    auto decode_targets = [&](uint32_t& pos, uint32_t count) noexcept {
        uint32_t cur_bank = 0u;
        for (uint32_t i = 0u; i < count; ) {
            const uint16_t w16 = ws.lu_tape[pos++];
            if ((w16 & 63u) == 0u) {
                cur_bank = static_cast<uint32_t>(w16 >> 6);
            } else {
                ops32[i++] = (cur_bank << 16) | static_cast<uint32_t>(w16);
            }
        }
    };

    uint32_t tp = 0u;
    while (tp < ws.lu_tape_len) {
        const uint32_t hdr   = ws.lu_tape[tp++];
        const uint32_t bk    = hdr & 0xFFu;
        const uint32_t n_ip  = hdr >> 8;
        const uint32_t n_tgt = wh3_tape_get_u32(ws.lu_tape, tp);
        for (uint32_t i = 0u; i < n_ip; ++i) {
            const uint32_t src = wh3_tape_get_u32(ws.lu_tape, tp);
            const uint32_t dst = wh3_tape_get_u32(ws.lu_tape, tp);
            ker.xor_buf(strip_res + static_cast<size_t>(dst) * sc,
                        strip_res + static_cast<size_t>(src) * sc,
                        strip_len);
        }
        uint32_t pivs[6];
        for (uint32_t a = 0u; a < bk; ++a) {
            pivs[a] = wh3_tape_get_u32(ws.lu_tape, tp);
        }
        if (n_tgt == 0u) continue;
        decode_targets(tp, n_tgt);
        if (bk == 1u) {
            const uint8_t* p0_ptr = strip_res + static_cast<size_t>(pivs[0]) * sc;
            ker.exec_m4ri_targets(strip_res, sc, p0_ptr, sc, ops32, n_tgt, strip_len, true);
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
            ker.exec_m4ri_targets(strip_res, sc, gray_tab, sc, ops32, n_tgt, strip_len, false);
        }
    }

    uint32_t btp = ws.lu_tape_len;
    while (btp < ws.bsub_tape_end) {
        const uint32_t hdr   = wh3_tape_get_u32(ws.lu_tape, btp);
        const uint32_t c_lo  = hdr & 0x00FFFFFFu;
        const uint32_t width = hdr >> 24;
        const uint32_t nb    = wh3_tape_get_u32(ws.lu_tape, btp);
        for (uint32_t k = 0u; k < width; ++k) {
            const uint32_t uj  = c_lo + width - 1u - k;
            const uint32_t iw  = wh3_tape_get_u32(ws.lu_tape, btp);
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
            decode_targets(btp, nb);
            if (width == 1u) {
                const uint8_t* p0_ptr = col_base + static_cast<size_t>(ws.inact_cols[c_lo]) * col_stride;
                ker.exec_m4ri_targets(strip_res, sc, p0_ptr, sc, ops32, nb, strip_len, true);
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
                ker.exec_m4ri_targets(strip_res, sc, gray_tab, sc, ops32, nb, strip_len, false);
            }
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

// Pre-populate R1 missing-row prefix cache once before the 44-strip loop (`100%` hit for Loss <= 54%, `0` regeneration!):
template <typename ColIdx, bool IsRing>
void wh3_populate_r1_miss_cache(
    const Wh3StripExecCtx<ColIdx, IsRing>& ctx,
    uint8_t* cache_mem,
    Wh3R1MissCacheView& out_view) noexcept
{
    out_view = {};
    if constexpr (IsRing) {
        (void)ctx; (void)cache_mem;
        return;
    } else {
        const auto& code = *ctx.code;
        const auto& ws   = *ctx.ws;
        const auto& ker  = *ctx.kernels;
        const Wh3DecoderBase* dec = ctx.dec_base;
        const uint32_t row_cap  = ws.s2_cache_row_cap;
        const uint32_t edge_cap = ws.s2_cache_edge_cap;
        if (row_cap == 0u || dec->sys_received_count >= dec->K) {
            out_view.resume_sys_id = dec->K;
            return;
        }

        out_view.fused_tag = reinterpret_cast<uint64_t*>(cache_mem);
        out_view.sys_ids   = reinterpret_cast<uint32_t*>(out_view.fused_tag + row_cap);
        out_view.tap_off   = out_view.sys_ids + row_cap;
        out_view.tap_cols  = reinterpret_cast<uint16_t*>(out_view.tap_off + row_cap + 1u);

        const Wh3SparseParams& p = code.p;
        constexpr uint64_t kMaxFpeDom = (1ULL << 62);
        const uint32_t act_sz  = code.flat_pool_len;
        const uint64_t n_dum   = (p.b_dummy > 0u) ? wh3_binom_small(p.b_dummy, 2u) : 1ULL;
        const uint32_t max_act = (act_sz < 1536u) ? act_sz : 1536u;
        const uint32_t bits    = (act_sz <= 4u) ? 2u : wh3_ceil_log2_u32(act_sz);
        uint32_t cand_buf[1536u + 16u];
        uint64_t fpe_x[16], fpe_y[16], fpe_dom[16], fpe_key[16], ld_rperm_pre[16], ld_nperm[16];
        uint32_t fpe_bits[16], ld_trow[16], ld_off[16];
        uint8_t  ld_dact[16], ld_eperm[16], ld_comb[16];
        uint32_t n_ld = 0u, c_rows = 0u, c_edges = 0u;

        auto flush_ld = [&]() noexcept {
            if (n_ld == 0u) return;
            ker.fpe_bijection_batch(fpe_y, fpe_x, fpe_dom, fpe_bits, fpe_key, n_ld);
            for (uint32_t k = 0u; k < n_ld; ++k) {
                const uint32_t tr     = ld_trow[k];
                const uint32_t d_act  = ld_dact[k];
                const uint32_t e_perm = ld_eperm[k];
                const uint64_t n_perm = ld_nperm[k];
                uint16_t* out_c       = out_view.tap_cols + ld_off[k];
                uint32_t cnt          = 0u;
                uint64_t q            = fpe_y[k], r_act = 0ULL, r_perm = 0ULL, r_dum = 0ULL;
                if (ld_comb[k]) {
                    if (n_dum > 1ULL)  { r_dum  = q % n_dum;  q /= n_dum;  }
                    if (n_perm > 1ULL) { r_perm = q % n_perm; q /= n_perm; }
                    r_act = q;
                } else {
                    r_act  = q;
                    r_perm = ld_rperm_pre[k];
                }
                uint64_t tg = 0ULL;
                if (p.b_dummy > 0u) {
                    uint32_t didx[4];
                    wh3_unrank_small(r_dum, p.b_dummy, 2u, didx);
                    tg ^= wh3_col_aux_mask64(code.mask_key, p.n_b + didx[0]) ^
                          wh3_col_aux_mask64(code.mask_key, p.n_b + didx[1]);
                }
                if (e_perm > 0u) {
                    uint32_t pidx[4];
                    wh3_unrank_small(r_perm, p.p_pool, e_perm, pidx);
                    for (uint32_t i = 0u; i < e_perm; ++i) {
                        const uint16_t col = static_cast<uint16_t>(code.perm_cols[pidx[i]]);
                        out_c[cnt++] = col;
                        tg          ^= ws.total_tag[col];
                        if (p.b_dummy > 0u) tg ^= wh3_col_aux_mask64(code.mask_key, col);
                    }
                }
                uint32_t aidx[4];
                wh3_unrank_small(r_act, act_sz, d_act, aidx);
                for (uint32_t i = 0u; i < d_act; ++i) {
                    const uint16_t col = static_cast<uint16_t>(code.map_flat_act_col(aidx[i]));
                    out_c[cnt++] = col;
                    tg          ^= ws.total_tag[col];
                    if (p.b_dummy > 0u) tg ^= wh3_col_aux_mask64(code.mask_key, col);
                }
                out_view.fused_tag[tr] = tg;
            }
            n_ld = 0u;
        };

        const uint32_t sys_bwords = (dec->K + 63u) >> 6;
        for (uint32_t bw = 0u; bw < sys_bwords; ++bw) {
            const uint32_t base_id = bw << 6;
            const uint32_t valid   = (base_id + 64u <= dec->K) ? 64u : (dec->K - base_id);
            const uint64_t vmask   = (valid == 64u) ? ~0ULL : ((1ULL << valid) - 1ULL);
            uint64_t miss_mask     = (~dec->sys_received_bits[bw]) & vmask;
            while (miss_mask != 0ULL) {
                const uint32_t sys_id = base_id + wh3_ctz64(miss_mask);
                miss_mask &= (miss_mask - 1ULL);

                Wh3SplitMix64 prng(code.rotor_key ^
                                   (static_cast<uint64_t>(sys_id) * 0x9E3779B97F4A7C15ULL + 0xD1B54A32D192ED03ULL));
                const uint32_t d_act = code.dtbl.sample_deg(prng);
                if (d_act <= 4u) {
                    const uint32_t e_perm = (p.p_pool > 0u)
                        ? (((5u - d_act) < p.p_pool) ? (5u - d_act) : p.p_pool)
                        : 0u;
                    const uint32_t sp_cnt = d_act + e_perm;
                    if (c_rows + 1u > row_cap || c_edges + sp_cnt > edge_cap) {
                        flush_ld();
                        out_view.tap_off[c_rows] = c_edges;
                        out_view.cached_rows     = c_rows;
                        out_view.resume_sys_id   = sys_id;
                        return;
                    }
                    const uint64_t fkey   = code.sketch_key ^ (static_cast<uint64_t>(d_act) * 0x9E3779B97F4A7C15ULL);
                    const uint64_t n_act  = wh3_binom_small(act_sz, d_act);
                    const uint64_t n_perm = (e_perm > 0u) ? wh3_binom_small(p.p_pool, e_perm) : 1ULL;
                    const uint64_t np_nd  = n_perm * n_dum;
                    uint64_t dom = 0ULL, rperm_pre = 0ULL;
                    uint8_t  comb = 1u;
                    if (n_act <= kMaxFpeDom / np_nd) {
                        dom = n_act * np_nd;
                    } else {
                        dom       = n_act;
                        comb      = 0u;
                        rperm_pre = (e_perm > 0u) ? prng.bound(static_cast<uint32_t>(n_perm)) : 0ULL;
                    }
                    out_view.sys_ids[c_rows] = sys_id;
                    out_view.tap_off[c_rows] = c_edges;
                    fpe_x[n_ld]              = static_cast<uint64_t>(sys_id);
                    fpe_dom[n_ld]            = dom;
                    fpe_bits[n_ld]           = (dom <= 4ULL) ? 2u : wh3_ceil_log2_u64(dom);
                    fpe_key[n_ld]            = fkey;
                    ld_rperm_pre[n_ld]       = rperm_pre;
                    ld_nperm[n_ld]           = n_perm;
                    ld_trow[n_ld]            = c_rows;
                    ld_off[n_ld]             = c_edges;
                    ld_dact[n_ld]            = static_cast<uint8_t>(d_act);
                    ld_eperm[n_ld]           = static_cast<uint8_t>(e_perm);
                    ld_comb[n_ld]            = comb;
                    ++n_ld;
                    ++c_rows;
                    c_edges += sp_cnt;
                    if (n_ld == 16u) flush_ld();
                } else {
                    const uint32_t target_act = (d_act < max_act) ? d_act : max_act;
                    if (c_rows + 1u > row_cap || c_edges + target_act > edge_cap) {
                        flush_ld();
                        out_view.tap_off[c_rows] = c_edges;
                        out_view.cached_rows     = c_rows;
                        out_view.resume_sys_id   = sys_id;
                        return;
                    }
                    const uint64_t fkey   = prng.next();
                    const uint32_t st_cur = prng.bound(1u << bits);
                    ker.sample_feistel_cands(cand_buf, target_act, st_cur, bits, act_sz, fkey);
                    out_view.sys_ids[c_rows] = sys_id;
                    out_view.tap_off[c_rows] = c_edges;
                    uint16_t* out_c          = out_view.tap_cols + c_edges;
                    uint64_t  tg             = 0ULL;
                    if (p.b_dummy == 0u) {
                        for (uint32_t k = 0u; k < target_act; ++k) {
                            const uint16_t col = static_cast<uint16_t>(code.map_flat_act_col(cand_buf[k]));
                            out_c[k] = col;
                            tg      ^= ws.total_tag[col];
                        }
                    } else {
                        for (uint32_t k = 0u; k < target_act; ++k) {
                            const uint16_t col = static_cast<uint16_t>(code.map_flat_act_col(cand_buf[k]));
                            out_c[k] = col;
                            tg      ^= ws.total_tag[col] ^ wh3_col_aux_mask64(code.mask_key, col);
                        }
                        const uint32_t r_dum = prng.bound(static_cast<uint32_t>(n_dum));
                        uint32_t didx[4];
                        wh3_unrank_small(r_dum, p.b_dummy, 2u, didx);
                        tg ^= wh3_col_aux_mask64(code.mask_key, p.n_b + didx[0]) ^
                              wh3_col_aux_mask64(code.mask_key, p.n_b + didx[1]);
                    }
                    out_view.fused_tag[c_rows] = tg;
                    ++c_rows;
                    c_edges += target_act;
                }
            }
        }
        flush_ld();
        out_view.tap_off[c_rows] = c_edges;
        out_view.cached_rows     = c_rows;
        out_view.resume_sys_id   = dec->K;
    }
}

// Streamed L2-resident 256-row DecOut finalizer (`R1` prefix cache + page-monotonic `R2` scan):
template <typename ColIdx, bool IsRing>
void wh3_stream_dec_out_task(
    const Wh3StripExecCtx<ColIdx, IsRing>& ctx,
    const uint8_t* col_base,
    size_t col_stride,
    const uint8_t* tag16x16,
    uint8_t* tile_mem,
    size_t byte_off,
    size_t strip_len,
    uint32_t task_idx,
    uint32_t n_tasks) noexcept
{
    const auto& code = *ctx.code;
    const auto& ws   = *ctx.ws;
    const auto& ker  = *ctx.kernels;
    const Wh3DecoderBase* dec = ctx.dec_base;
    if (dec->sys_received_count >= dec->K) return;

    const Wh3SparseParams& p = code.p;
    const size_t sc = ws.strip_cap;
    uint8_t* out_base_off = dec->output_blocks + byte_off;

    // 64B-aligned packed layout matching `wh3_miss_tile_scratch_bytes<ColIdx>()` byte-for-byte:
    uint64_t* fused_tag = reinterpret_cast<uint64_t*>(tile_mem);
    uint32_t* sys_ids   = reinterpret_cast<uint32_t*>(fused_tag + WH3_MISS_TILE_ROWS);
    uint32_t* tap_off   = sys_ids + WH3_MISS_TILE_ROWS;
    ColIdx*   tap_cols  = reinterpret_cast<ColIdx*>(tap_off + WH3_MISS_TILE_ROWS + 1u);

    uint32_t t_rows  = 0u;
    uint32_t t_edges = 0u;

    auto flush_tile = [&]() noexcept {
        if (t_rows == 0u) return;
        tap_off[t_rows] = t_edges;
        if constexpr (sizeof(ColIdx) == 2u) {
            ker.finalize_dec_out_u16(
                out_base_off, ctx.block_bytes, col_base, col_stride,
                sys_ids, tap_off, reinterpret_cast<const uint16_t*>(tap_cols),
                fused_tag, nullptr, 0u, t_rows,
                nullptr, tag16x16, sc, strip_len, false);
        } else {
            ker.finalize_dec_out_u32(
                out_base_off, ctx.block_bytes, col_base, col_stride,
                sys_ids, tap_off, reinterpret_cast<const uint32_t*>(tap_cols),
                fused_tag, nullptr, 0u, t_rows,
                nullptr, tag16x16, sc, strip_len, false);
        }
        t_rows  = 0u;
        t_edges = 0u;
    };

    const uint32_t sys_bwords = (dec->K + 63u) >> 6;
    if constexpr (!IsRing) {
        const Wh3R1MissCacheView* mc = ctx.r1_miss_cache;
        uint32_t start_sys = 0u;
        if (mc != nullptr) {
            if (mc->cached_rows > 0u) {
                const uint32_t ib = static_cast<uint32_t>((static_cast<uint64_t>(task_idx) * mc->cached_rows) / n_tasks);
                const uint32_t ie = static_cast<uint32_t>((static_cast<uint64_t>(task_idx + 1u) * mc->cached_rows) / n_tasks);
                if (ie > ib) {
                    ker.finalize_dec_out_u16(
                        out_base_off, ctx.block_bytes, col_base, col_stride,
                        mc->sys_ids, mc->tap_off, mc->tap_cols,
                        mc->fused_tag, nullptr, ib, ie,
                        nullptr, tag16x16, sc, strip_len, false);
                }
            }
            start_sys = mc->resume_sys_id;
            if (start_sys >= dec->K) return;
        }

        constexpr uint64_t kMaxFpeDom = (1ULL << 62);
        const uint32_t act_sz  = code.flat_pool_len;
        const uint64_t n_dum   = (p.b_dummy > 0u) ? wh3_binom_small(p.b_dummy, 2u) : 1ULL;
        const uint32_t max_act = (act_sz < 1536u) ? act_sz : 1536u;
        const uint32_t bits    = (act_sz <= 4u) ? 2u : wh3_ceil_log2_u32(act_sz);
        uint32_t cand_buf[1536u + 16u];
        uint64_t fpe_x[16], fpe_y[16], fpe_dom[16], fpe_key[16], ld_rperm_pre[16], ld_nperm[16];
        uint32_t fpe_bits[16], ld_trow[16], ld_off[16];
        uint8_t  ld_dact[16], ld_eperm[16], ld_comb[16];
        uint32_t n_ld = 0u;

        auto flush_ld = [&]() noexcept {
            if (n_ld == 0u) return;
            ker.fpe_bijection_batch(fpe_y, fpe_x, fpe_dom, fpe_bits, fpe_key, n_ld);
            for (uint32_t k = 0u; k < n_ld; ++k) {
                const uint32_t tr     = ld_trow[k];
                const uint32_t d_act  = ld_dact[k];
                const uint32_t e_perm = ld_eperm[k];
                const uint64_t n_perm = ld_nperm[k];
                ColIdx* out_c         = tap_cols + ld_off[k];
                uint32_t cnt          = 0u;
                uint64_t q            = fpe_y[k], r_act = 0ULL, r_perm = 0ULL, r_dum = 0ULL;
                if (ld_comb[k]) {
                    if (n_dum > 1ULL)  { r_dum  = q % n_dum;  q /= n_dum;  }
                    if (n_perm > 1ULL) { r_perm = q % n_perm; q /= n_perm; }
                    r_act = q;
                } else {
                    r_act  = q;
                    r_perm = ld_rperm_pre[k];
                }
                uint64_t tg = 0ULL;
                if (p.b_dummy > 0u) {
                    uint32_t didx[4];
                    wh3_unrank_small(r_dum, p.b_dummy, 2u, didx);
                    tg ^= wh3_col_aux_mask64(code.mask_key, p.n_b + didx[0]) ^
                          wh3_col_aux_mask64(code.mask_key, p.n_b + didx[1]);
                }
                if (e_perm > 0u) {
                    uint32_t pidx[4];
                    wh3_unrank_small(r_perm, p.p_pool, e_perm, pidx);
                    for (uint32_t i = 0u; i < e_perm; ++i) {
                        const ColIdx col = code.perm_cols[pidx[i]];
                        out_c[cnt++] = col;
                        tg          ^= ws.total_tag[col];
                        if (p.b_dummy > 0u) tg ^= wh3_col_aux_mask64(code.mask_key, col);
                    }
                }
                uint32_t aidx[4];
                wh3_unrank_small(r_act, act_sz, d_act, aidx);
                for (uint32_t i = 0u; i < d_act; ++i) {
                    const ColIdx col = code.map_flat_act_col(aidx[i]);
                    out_c[cnt++] = col;
                    tg          ^= ws.total_tag[col];
                    if (p.b_dummy > 0u) tg ^= wh3_col_aux_mask64(code.mask_key, col);
                }
                fused_tag[tr] = tg;
            }
            n_ld = 0u;
        };

        const uint32_t start_bw = start_sys >> 6;
        const uint32_t rem_bw   = (start_bw < sys_bwords) ? (sys_bwords - start_bw) : 0u;
        const uint32_t bw_beg   = start_bw + static_cast<uint32_t>((static_cast<uint64_t>(task_idx) * rem_bw) / n_tasks);
        const uint32_t bw_end   = start_bw + static_cast<uint32_t>((static_cast<uint64_t>(task_idx + 1u) * rem_bw) / n_tasks);
        for (uint32_t bw = bw_beg; bw < bw_end; ++bw) {
            const uint32_t base_id = bw << 6;
            const uint32_t valid   = (base_id + 64u <= dec->K) ? 64u : (dec->K - base_id);
            const uint64_t vmask   = (valid == 64u) ? ~0ULL : ((1ULL << valid) - 1ULL);
            uint64_t miss_mask     = (~dec->sys_received_bits[bw]) & vmask;
            if (bw == start_bw && (start_sys & 63u) != 0u) {
                miss_mask &= (~0ULL << (start_sys & 63u));
            }
            while (miss_mask != 0ULL) {
                const uint32_t sys_id = base_id + wh3_ctz64(miss_mask);
                miss_mask &= (miss_mask - 1ULL);
                if (t_rows == WH3_MISS_TILE_ROWS || t_edges + 1600u > WH3_MISS_TILE_EDGES) {
                    flush_ld();
                    flush_tile();
                }
                Wh3SplitMix64 prng(code.rotor_key ^
                                   (static_cast<uint64_t>(sys_id) * 0x9E3779B97F4A7C15ULL + 0xD1B54A32D192ED03ULL));
                const uint32_t d_act = code.dtbl.sample_deg(prng);
                if (d_act <= 4u) {
                    const uint32_t e_perm = (p.p_pool > 0u)
                        ? (((5u - d_act) < p.p_pool) ? (5u - d_act) : p.p_pool)
                        : 0u;
                    const uint32_t sp_cnt = d_act + e_perm;
                    const uint64_t fkey   = code.sketch_key ^ (static_cast<uint64_t>(d_act) * 0x9E3779B97F4A7C15ULL);
                    const uint64_t n_act  = wh3_binom_small(act_sz, d_act);
                    const uint64_t n_perm = (e_perm > 0u) ? wh3_binom_small(p.p_pool, e_perm) : 1ULL;
                    const uint64_t np_nd  = n_perm * n_dum;
                    uint64_t dom = 0ULL, rperm_pre = 0ULL;
                    uint8_t  comb = 1u;
                    if (n_act <= kMaxFpeDom / np_nd) {
                        dom = n_act * np_nd;
                    } else {
                        dom       = n_act;
                        comb      = 0u;
                        rperm_pre = (e_perm > 0u) ? prng.bound(static_cast<uint32_t>(n_perm)) : 0ULL;
                    }
                    sys_ids[t_rows]    = sys_id;
                    tap_off[t_rows]    = t_edges;
                    fpe_x[n_ld]        = static_cast<uint64_t>(sys_id);
                    fpe_dom[n_ld]      = dom;
                    fpe_bits[n_ld]     = (dom <= 4ULL) ? 2u : wh3_ceil_log2_u64(dom);
                    fpe_key[n_ld]      = fkey;
                    ld_rperm_pre[n_ld] = rperm_pre;
                    ld_nperm[n_ld]     = n_perm;
                    ld_trow[n_ld]      = t_rows;
                    ld_off[n_ld]       = t_edges;
                    ld_dact[n_ld]      = static_cast<uint8_t>(d_act);
                    ld_eperm[n_ld]     = static_cast<uint8_t>(e_perm);
                    ld_comb[n_ld]      = comb;
                    ++n_ld;
                    ++t_rows;
                    t_edges += sp_cnt;
                    if (n_ld == 16u) flush_ld();
                } else {
                    const uint64_t fkey       = prng.next();
                    const uint32_t target_act = (d_act < max_act) ? d_act : max_act;
                    const uint32_t st_cur     = prng.bound(1u << bits);
                    ker.sample_feistel_cands(cand_buf, target_act, st_cur, bits, act_sz, fkey);
                    sys_ids[t_rows] = sys_id;
                    tap_off[t_rows] = t_edges;
                    ColIdx* out_c   = tap_cols + t_edges;
                    uint64_t tg     = 0ULL;
                    if (p.b_dummy == 0u) {
                        for (uint32_t k = 0u; k < target_act; ++k) {
                            const ColIdx col = code.map_flat_act_col(cand_buf[k]);
                            out_c[k] = col;
                            tg      ^= ws.total_tag[col];
                        }
                    } else {
                        for (uint32_t k = 0u; k < target_act; ++k) {
                            const ColIdx col = code.map_flat_act_col(cand_buf[k]);
                            out_c[k] = col;
                            tg      ^= ws.total_tag[col] ^ wh3_col_aux_mask64(code.mask_key, col);
                        }
                        const uint32_t r_dum = prng.bound(static_cast<uint32_t>(n_dum));
                        uint32_t didx[4];
                        wh3_unrank_small(r_dum, p.b_dummy, 2u, didx);
                        tg ^= wh3_col_aux_mask64(code.mask_key, p.n_b + didx[0]) ^
                              wh3_col_aux_mask64(code.mask_key, p.n_b + didx[1]);
                    }
                    fused_tag[t_rows] = tg;
                    ++t_rows;
                    t_edges += target_act;
                }
            }
        }
        flush_ld();
        flush_tile();
    } else {
        // Page-monotonic partition of `sys_received_bits`: 1x scan (`0` 28x rotor rescan) + sequential `output_blocks` pages (`0` L2 DTLB thrashing!)
        constexpr uint64_t kMaxFpeDom = (1ULL << 62);
        uint32_t cand_buf[1536u + 16u];
        uint64_t fpe_x[16], fpe_y[16], fpe_dom[16], fpe_key[16], ld_rperm_pre[16], ld_nperm[16];
        uint32_t fpe_bits[16], ld_trow[16], ld_off[16], ld_sl[16];
        uint8_t  ld_dact[16], ld_eperm[16], ld_comb[16];
        uint32_t n_ld = 0u;

        auto flush_ld = [&]() noexcept {
            if (n_ld == 0u) return;
            ker.fpe_bijection_batch(fpe_y, fpe_x, fpe_dom, fpe_bits, fpe_key, n_ld);
            for (uint32_t k = 0u; k < n_ld; ++k) {
                const uint32_t tr     = ld_trow[k];
                const uint32_t sl     = ld_sl[k];
                const uint32_t d_act  = ld_dact[k];
                const uint32_t e_perm = ld_eperm[k];
                const uint64_t n_perm = ld_nperm[k];
                ColIdx* out_c         = tap_cols + ld_off[k];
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
                uint64_t tg = 0ULL;
                for (uint32_t i = 0u; i < cnt; ++i) tg ^= ws.total_tag[out_c[i]];
                fused_tag[tr] = tg;
            }
            n_ld = 0u;
        };

        const uint32_t bw_beg = static_cast<uint32_t>((static_cast<uint64_t>(task_idx) * sys_bwords) / n_tasks);
        const uint32_t bw_end = static_cast<uint32_t>((static_cast<uint64_t>(task_idx + 1u) * sys_bwords) / n_tasks);
        {
            for (uint32_t bw = bw_beg; bw < bw_end; ++bw) {
                const uint32_t base_id = bw << 6;
                const uint32_t valid   = (base_id + 64u <= dec->K) ? 64u : (dec->K - base_id);
                const uint64_t vmask   = (valid == 64u) ? ~0ULL : ((1ULL << valid) - 1ULL);
                uint64_t miss_mask     = (~dec->sys_received_bits[bw]) & vmask;
                while (miss_mask != 0ULL) {
                    const uint32_t sys_id = base_id + wh3_ctz64(miss_mask);
                    miss_mask &= (miss_mask - 1ULL);
                    const uint32_t sl = wh3_keyed_latin_rotor(sys_id, p.L_slots, code.rotor_key);

                    if (t_rows == WH3_MISS_TILE_ROWS || t_edges + 1600u > WH3_MISS_TILE_EDGES) {
                        flush_ld();
                        flush_tile();
                    }
                    Wh3SplitMix64 prng(code.rotor_key ^
                                       (static_cast<uint64_t>(sys_id) * 0x9E3779B97F4A7C15ULL + 0xD1B54A32D192ED03ULL));
                    const uint32_t d_act = code.dtbl.sample_deg(prng);
                    if (d_act <= 4u) {
                        const uint32_t e_perm = (p.p_pool > 0u)
                            ? (((5u - d_act) < p.p_pool) ? (5u - d_act) : p.p_pool)
                            : 0u;
                        const uint32_t sp_cnt = d_act + e_perm;
                        const uint64_t fkey   = code.sketch_key ^ (static_cast<uint64_t>(d_act) * 0x9E3779B97F4A7C15ULL);
                        const uint64_t n_perm = (e_perm > 0u) ? wh3_binom_small(p.p_pool, e_perm) : 1ULL;
                        uint64_t dom = 0ULL, rperm_pre = 0ULL;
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
                                dom = n_act * n_perm;
                            } else {
                                dom       = n_act;
                                comb      = 0u;
                                rperm_pre = (e_perm > 0u) ? prng.bound(static_cast<uint32_t>(n_perm)) : 0ULL;
                            }
                        }
                        sys_ids[t_rows]    = sys_id;
                        tap_off[t_rows]    = t_edges;
                        fpe_x[n_ld]        = static_cast<uint64_t>(sys_id);
                        fpe_dom[n_ld]      = dom;
                        fpe_bits[n_ld]     = (dom <= 4ULL) ? 2u : wh3_ceil_log2_u64(dom);
                        fpe_key[n_ld]      = fkey;
                        ld_rperm_pre[n_ld] = rperm_pre;
                        ld_nperm[n_ld]     = n_perm;
                        ld_trow[n_ld]      = t_rows;
                        ld_off[n_ld]       = t_edges;
                        ld_sl[n_ld]        = sl;
                        ld_dact[n_ld]      = static_cast<uint8_t>(d_act);
                        ld_eperm[n_ld]     = static_cast<uint8_t>(e_perm);
                        ld_comb[n_ld]      = comb;
                        ++n_ld;
                        ++t_rows;
                        t_edges += sp_cnt;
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
                        const uint32_t bits       = (win_tot <= 4u) ? 2u : wh3_ceil_log2_u32(win_tot);
                        const uint32_t st_cur     = prng.bound(1u << bits);
                        ker.sample_feistel_cands(cand_buf, target_act, st_cur, bits, win_tot, fkey);
                        sys_ids[t_rows] = sys_id;
                        tap_off[t_rows] = t_edges;
                        ColIdx* out_c   = tap_cols + t_edges;
                        uint64_t tg     = 0ULL;
                        if (contig) {
                            const ColIdx* base_cols = code.slot_act_cols + win_beg[0];
                            for (uint32_t k = 0u; k < target_act; ++k) {
                                const ColIdx col = base_cols[cand_buf[k]];
                                out_c[k] = col;
                                tg      ^= ws.total_tag[col];
                            }
                        } else {
                            for (uint32_t k = 0u; k < target_act; ++k) {
                                uint32_t off = cand_buf[k];
                                ColIdx col   = 0u;
                                for (uint32_t w = 0u; w < p.w_slots; ++w) {
                                    if (off < win_len[w]) {
                                        col = code.slot_act_cols[win_beg[w] + off];
                                        break;
                                    }
                                    off -= win_len[w];
                                }
                                out_c[k] = col;
                                tg      ^= ws.total_tag[col];
                            }
                        }
                        fused_tag[t_rows] = tg;
                        ++t_rows;
                        t_edges += target_act;
                    }
                }
            }
        }
        flush_ld();
        flush_tile();
    }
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
    const size_t close_tot_rows = close_rhs_rows + 2u * static_cast<size_t>(p.max_close_vars) + 64u;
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
    uint8_t*  strip_res     = warena.alloc_array<uint8_t>(static_cast<size_t>(ws.q_cap) * sc);
    uint8_t*  tag16x16      = warena.alloc_array<uint8_t>(16u * 16u * sc);
    uint8_t*  close_rhs_all = warena.alloc_array<uint8_t>(close_tot_rows * sc);
    uint8_t*  close_piv_rhs = close_rhs_all + close_rhs_rows * sc;
    uint8_t*  close_vars    = close_piv_rhs + static_cast<size_t>(p.max_close_vars) * sc;
    uint8_t*  gray_tab      = close_vars    + static_cast<size_t>(p.max_close_vars) * sc;
    uint32_t* lu_ops32      = warena.alloc_array<uint32_t>(ws.q_cap + 16u);
    const size_t sub_base   = warena.used;

    uint32_t* tile_u32 = nullptr;
    if constexpr (IsRing) {
        tile_u32 = warena.alloc_array<uint32_t>(WH3_R2_PEEL_TILE_E);
    } else if (ws.small_rows) {
        tile_u32 = warena.alloc_array<uint32_t>(512u);
    }

    const Wh3RxStripView rx_view = wh3_make_rx_strip_view(ctx, byte_off);

    // 1. Forward Peel #1 -> col_base holds X_0
    for (uint32_t j = 0; j < ws.u_count; ++j) {
        std::memset(col_base + static_cast<size_t>(ws.inact_cols[j]) * col_stride, 0, strip_len);
    }
    wh3_exec_peel_fwd_range<ColIdx, IsRing>(
        code, ws, ker, col_base, col_stride, rx_view, tile_u32, 0u, ws.p0_count, 0u, strip_len);

    // 2. Form residual RHS strips, replay M4RI panel LU, and back-substitute inactive columns:
    if (ws.q_count > 0u) {
        wh3_exec_res_rhs_range<ColIdx, IsRing>(
            code, ws, ker, strip_res, sc, col_base, col_stride, rx_view, tile_u32,
            0u, ws.q_count, ws.res_edges_off, strip_len);
    }
    if (ws.u_count > 0u) {
        wh3_exec_peel_homog_range<ColIdx, IsRing>(
            code, ws, ker, col_base, col_stride, tile_u32, 0u, ws.p0_count, 0u, ws.peel_edges_len, strip_len, true);
        wh3_stage2_lu_and_bsub(ws, ker, col_base, col_stride, strip_res, gray_tab, lu_ops32, sc, strip_len);
        wh3_exec_peel_homog_range<ColIdx, IsRing>(
            code, ws, ker, col_base, col_stride, tile_u32, 0u, ws.p0_count, 0u, ws.peel_edges_len, strip_len, false);
    }

    // 3. Hardware VPCLMUL Sketch8 + Closure + 16x16 Nibble TagTable (`strip_buckets` reuses `sub_base` on Decoder!):
    if (ctx.is_decoder) warena.used = sub_base;
    uint8_t* strip_buckets = warena.alloc_array<uint8_t>(static_cast<size_t>(WH3_SKETCH_BKTS) * sc);
    std::memset(strip_buckets, 0, static_cast<size_t>(WH3_SKETCH_BKTS) * sc);
    ker.accum_sketch8_strip(strip_buckets, sc, col_base, col_stride, 0u, p.n_b, code.sketch_key, strip_len);
    wh3_stage2_close_and_tag16k(
        code, ws, ker, strip_buckets, strip_res, close_rhs_all, close_piv_rhs, close_vars, tag16x16,
        sc, strip_len, is_tail_strip);

    // 4. Zero-RAM `d_defic > 0` free-variable fold (`Undo -> inact_free * X_free -> Redo` => `has_free = false` everywhere!):
    const uint8_t* x_free_base = close_vars + 64u * sc;
    if (ws.d_defic > 0u && ws.u_count > 0u) {
        if (ctx.is_decoder) {
            warena.used = sub_base;
            if constexpr (IsRing) tile_u32 = warena.alloc_array<uint32_t>(WH3_R2_PEEL_TILE_E);
        }
        wh3_exec_peel_homog_range<ColIdx, IsRing>(
            code, ws, ker, col_base, col_stride, tile_u32, 0u, ws.p0_count, 0u, ws.peel_edges_len, strip_len, true);
        for (uint32_t j = 0u; j < ws.u_count; ++j) {
            uint64_t fr = ws.inact_free[j];
            if (fr == 0ULL) continue;
            uint8_t* dst_c = col_base + static_cast<size_t>(ws.inact_cols[j]) * col_stride;
            while (fr != 0ULL) {
                ker.xor_buf(dst_c, x_free_base + static_cast<size_t>(wh3_ctz64(fr)) * sc, strip_len);
                fr &= (fr - 1ULL);
            }
        }
        wh3_exec_peel_homog_range<ColIdx, IsRing>(
            code, ws, ker, col_base, col_stride, tile_u32, 0u, ws.p0_count, 0u, ws.peel_edges_len, strip_len, false);
    }

    // 5. Finalize Encoder columns OR streamed L2-tiled Decoder systematic outputs:
    if (!ctx.is_decoder) {
        uint8_t* enc_base_off = ctx.enc_prepared_Y + byte_off;
        ker.finalize_enc_cols(
            enc_base_off, ctx.block_bytes, col_base, col_stride,
            ws.total_tag, nullptr, 0u, p.n_b, code.mask_key,
            nullptr, tag16x16, sc, strip_len, false);
        if (p.b_dummy > 0u) {
            ker.finalize_enc_cols(
                enc_base_off, ctx.block_bytes, nullptr, 0u,
                nullptr, nullptr, p.n_b, p.n_b + p.b_dummy, code.mask_key,
                nullptr, tag16x16, sc, strip_len, false);
        }
    } else {
        warena.used = sub_base;
        uint8_t* miss_tile = warena.alloc_array<uint8_t>(wh3_miss_tile_scratch_bytes<ColIdx>());
        wh3_stream_dec_out_task<ColIdx, IsRing>(
            ctx, col_base, col_stride, tag16x16, miss_tile, byte_off, strip_len, 0u, 1u);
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
    const size_t close_tot   = close_rows + 2u * static_cast<size_t>(p.max_close_vars) + 64u;
    const size_t r2_tile_b   = IsRing ? Wh3Arena::align_up(WH3_R2_PEEL_TILE_E * sizeof(uint32_t), 64u)
                                      : (ws.small_rows ? Wh3Arena::align_up(512u * sizeof(uint32_t), 64u) : 0u);
    const size_t lu_ops_b    = Wh3Arena::align_up(static_cast<size_t>(ws.q_cap + 16u) * sizeof(uint32_t), 64u);
    const size_t base_no_x   = Wh3Arena::align_up(
        (static_cast<size_t>(ws.q_cap) + WH3_SKETCH_BKTS + 256u + close_tot) * sc + r2_tile_b + lu_ops_b + 512u, 64u);
    const size_t staged_need = x_bytes + base_no_x;

    bool use_in_place = true;
    uint8_t* wmem     = nullptr;
    size_t   wcap     = 0u;
    if (ctx->active_workers > 1u) {
        const bool slice_has_x = (ws.worker_slice_bytes >= staged_need) &&
                                 (static_cast<size_t>(ctx->active_workers) * ws.worker_slice_bytes <= ws.s2_slab_bytes);
        use_in_place = !slice_has_x;
        wmem = ws.s2_slab + static_cast<size_t>(worker_id) * ws.worker_slice_bytes;
        wcap = ws.worker_slice_bytes;
    } else {
        use_in_place = (prep_bytes <= (2u << 20)) || (ws.s2_slab_bytes < staged_need);
        wmem = ws.s2_slab;
        wcap = ws.s2_slab_bytes;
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

// Lock-Free Dynamic-Team Single-strip_X 8-CCD Decoder Engine (`1T == 63T` arena, `0` strip_X replication, TSan-clean!)
template <typename ColIdx, bool IsRing>
struct Wh3DecSharedMtCtx {
    const Wh3StripExecCtx<ColIdx, IsRing>* base;
    uint8_t*                               strip_X;
    uint8_t*                               strip_res;
    uint8_t*                               tag16x16;
    uint8_t*                               close_rhs_all;
    uint8_t*                               close_piv_rhs;
    uint8_t*                               close_vars;
    uint8_t*                               gray_tab;
    uint32_t*                              ph_words;
    uint32_t*                              lu_ops32;
    uint8_t*                               sub_tail;
    size_t                                 r2_tile_bytes;
    size_t                                 miss_tile_bytes;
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
    const uint32_t W_act       = ctx.active_workers;
    const uint32_t r1_team     = (W_act < 7u) ? W_act : 7u;

    auto peel_tile_ptr = [&](uint32_t ti) noexcept -> uint32_t* {
        return (m->r2_tile_bytes > 0u)
            ? reinterpret_cast<uint32_t*>(m->sub_tail + static_cast<size_t>(ti) * m->r2_tile_bytes)
            : nullptr;
    };

    for (;;) {
        const uint32_t gph = wh3_atomic_load_u32(&m->cur_phase, std::memory_order_acquire);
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
            if (n_tasks > 1u && n_tasks <= 16u && ws.task_ccd[k0] != 0xFFu) {
                const uint32_t all_mask = (1u << n_tasks) - 1u;
                Wh3RxStripView rx_view{};
                if (is_peel_fwd) rx_view = wh3_make_rx_strip_view(ctx, byte_off);

                auto run_peel_ti = [&](uint32_t ti) noexcept {
                    const uint32_t k   = k0 + ti;
                    const uint32_t tb  = ws.task_t_beg[k];
                    const uint32_t te  = ws.task_t_beg[k + 1u];
                    uint32_t* my_tile  = peel_tile_ptr(ti);
                    if (is_peel_fwd) {
                        wh3_exec_peel_fwd_range<ColIdx, IsRing>(
                            code, ws, ker, m->strip_X, sc, rx_view, my_tile, tb, te, ws.task_pe_off[k], strip_len);
                    } else if (is_peel_undo) {
                        wh3_exec_peel_homog_range<ColIdx, IsRing>(
                            code, ws, ker, m->strip_X, sc, my_tile, tb, te, ws.task_pe_off[k], ws.task_pe_off[k + 1u], strip_len, true);
                    } else {
                        wh3_exec_peel_homog_range<ColIdx, IsRing>(
                            code, ws, ker, m->strip_X, sc, my_tile, tb, te, ws.task_pe_off[k], ws.task_pe_off[k + 1u], strip_len, false);
                    }
                };

                uint32_t done_cnt = 0u;
                uint8_t ccd_seen[8]{};
                for (uint32_t ti = 0u; ti < n_tasks; ++ti) {
                    const uint32_t ccd = ws.task_ccd[k0 + ti] & 7u;
                    const uint32_t ord = ccd_seen[ccd]++;
                    uint32_t owner     = 0u;
                    if constexpr (!IsRing) {
                        owner = ccd % r1_team;
                    } else {
                        owner = (W_act >= 57u) ? ((ccd * 8u + ord) % W_act)
                                               : ((W_act >= 8u) ? (((ccd * W_act) >> 3) + ord) % W_act : (ti % W_act));
                    }
                    if (owner != wid) continue;
                    const uint32_t bit = (1u << ti);
                    const uint32_t old = wh3_atomic_fetch_or_u32(&m->ph_words[gph], bit, std::memory_order_relaxed);
                    if ((old & bit) == 0u) {
                        run_peel_ti(ti);
                        ++done_cnt;
                    }
                }
                if (done_cnt > 0u) {
                    const uint32_t prev_done = wh3_atomic_fetch_add_u32(&m->ph_words[gph], done_cnt << 16, std::memory_order_acq_rel);
                    if ((prev_done >> 16) + done_cnt == n_tasks) {
                        wh3_atomic_store_u32(&m->cur_phase, gph + 1u, std::memory_order_release);
                        continue;
                    }
                }

                uint32_t spins = 0u;
                while (wh3_atomic_load_u32(&m->cur_phase, std::memory_order_acquire) == gph) {
                    if (spins < 256u) {
                        wh3_cpu_relax();
                        ++spins;
                        continue;
                    }
                    const uint32_t claimed = wh3_atomic_load_u32(&m->ph_words[gph], std::memory_order_relaxed) & 0xFFFFu;
                    const uint32_t rem     = (~claimed) & all_mask;
                    if (rem == 0u) {
                        wh3_cpu_relax();
                        continue;
                    }
                    const uint32_t ti  = wh3_ctz32(rem);
                    const uint32_t bit = (1u << ti);
                    const uint32_t old = wh3_atomic_fetch_or_u32(&m->ph_words[gph], bit, std::memory_order_relaxed);
                    if ((old & bit) == 0u) {
                        run_peel_ti(ti);
                        const uint32_t prev_done = wh3_atomic_fetch_add_u32(&m->ph_words[gph], (1u << 16), std::memory_order_acq_rel);
                        if ((prev_done >> 16) + 1u == n_tasks) {
                            wh3_atomic_store_u32(&m->cur_phase, gph + 1u, std::memory_order_release);
                            break;
                        }
                    }
                }
                continue;
            }
        }

        uint32_t n_tasks = 1u;
        if (is_peel_fwd) {
            const uint32_t w = lph - 1u;
            n_tasks = static_cast<uint32_t>(ws.wave_task_base[w + 1u] - ws.wave_task_base[w]);
        } else if (lph == lph_res) {
            n_tasks = m->n_res_tasks;
        } else if (is_peel_undo) {
            const uint32_t w = (nw - 1u) - (lph - lph_undo);
            n_tasks = static_cast<uint32_t>(ws.wave_task_base[w + 1u] - ws.wave_task_base[w]);
        } else if (is_peel_redo) {
            const uint32_t w = lph - lph_redo;
            n_tasks = static_cast<uint32_t>(ws.wave_task_base[w + 1u] - ws.wave_task_base[w]);
        } else if (lph == lph_sketch) {
            n_tasks = m->n_sk_tasks;
        } else if (lph == lph_dec_out) {
            n_tasks = m->n_fin_tasks;
        }

        // On R2 8-CCD pools, let Core 0/1 of each physical CCD claim arc tasks first so each CCD keeps its own 9 MB L3 slice!
        if constexpr (IsRing) {
            if (n_tasks > 1u && W_act >= 57u && (wid & 7u) >= 2u) {
                for (uint32_t sp = 0u; sp < 64u; ++sp) {
                    if (wh3_atomic_load_u32(&m->cur_phase, std::memory_order_acquire) != gph) break;
                    wh3_cpu_relax();
                }
                if (wh3_atomic_load_u32(&m->cur_phase, std::memory_order_acquire) != gph) continue;
            }
        }

        // Drain all available tasks in this phase before spinning so sequential or concurrency-limited
        // `parallel_for` executors NEVER deadlock waiting for unscheduled sibling callbacks (P1-3)!
        bool advanced = false;
        for (;;) {
            if ((wh3_atomic_load_u32(&m->ph_words[gph], std::memory_order_relaxed) & 0xFFFFu) >= n_tasks) break;
            const uint32_t prev_next = wh3_atomic_fetch_add_u32(&m->ph_words[gph], 1u, std::memory_order_relaxed);
            const uint32_t idx = prev_next & 0xFFFFu;
            if (idx >= n_tasks) break;

            const Wh3RxStripView rx_view = wh3_make_rx_strip_view(ctx, byte_off);

            if (lph == 0u) {
                for (uint32_t j = 0u; j < ws.u_count; ++j) {
                    std::memset(m->strip_X + static_cast<size_t>(ws.inact_cols[j]) * sc, 0, strip_len);
                }
            } else if (is_peel_fwd) {
                const uint32_t w = lph - 1u;
                const uint32_t k = static_cast<uint32_t>(ws.wave_task_base[w]) + idx;
                wh3_exec_peel_fwd_range<ColIdx, IsRing>(
                    code, ws, ker, m->strip_X, sc, rx_view, peel_tile_ptr(idx),
                    ws.task_t_beg[k], ws.task_t_beg[k + 1u], ws.task_pe_off[k], strip_len);
            } else if (lph == lph_res) {
                if (ws.q_count > 0u) {
                    const uint32_t kb = static_cast<uint32_t>((static_cast<uint64_t>(idx) * ws.q_count) / n_tasks);
                    const uint32_t ke = static_cast<uint32_t>((static_cast<uint64_t>(idx + 1u) * ws.q_count) / n_tasks);
                    if (ke > kb) {
                        uint32_t re_skip = 0u;
                        for (uint32_t q = 0u; q < kb; ++q) re_skip += ws.res_deg[q];
                        wh3_exec_res_rhs_range<ColIdx, IsRing>(
                            code, ws, ker, m->strip_res, sc, m->strip_X, sc, rx_view, peel_tile_ptr(idx),
                            kb, ke, ws.res_edges_off + re_skip, strip_len);
                    }
                }
            } else if (is_peel_undo) {
                const uint32_t w = (nw - 1u) - (lph - lph_undo);
                const uint32_t k = static_cast<uint32_t>(ws.wave_task_base[w]) + idx;
                wh3_exec_peel_homog_range<ColIdx, IsRing>(
                    code, ws, ker, m->strip_X, sc, peel_tile_ptr(idx),
                    ws.task_t_beg[k], ws.task_t_beg[k + 1u], ws.task_pe_off[k], ws.task_pe_off[k + 1u], strip_len, true);
            } else if (has_u && lph == lph_lu_bsub) {
                wh3_stage2_lu_and_bsub(ws, ker, m->strip_X, sc, m->strip_res, m->gray_tab, m->lu_ops32, sc, strip_len);
            } else if (is_peel_redo) {
                const uint32_t w = lph - lph_redo;
                const uint32_t k = static_cast<uint32_t>(ws.wave_task_base[w]) + idx;
                wh3_exec_peel_homog_range<ColIdx, IsRing>(
                    code, ws, ker, m->strip_X, sc, peel_tile_ptr(idx),
                    ws.task_t_beg[k], ws.task_t_beg[k + 1u], ws.task_pe_off[k], ws.task_pe_off[k + 1u], strip_len, false);
            } else if (lph == lph_sketch) {
                uint8_t* my_bkts = m->sub_tail + static_cast<size_t>(idx) * WH3_SKETCH_BKTS * sc;
                std::memset(my_bkts, 0, static_cast<size_t>(WH3_SKETCH_BKTS) * sc);
                const uint32_t c_beg = static_cast<uint32_t>((static_cast<uint64_t>(idx) * p.n_b) / n_tasks);
                const uint32_t c_end = static_cast<uint32_t>((static_cast<uint64_t>(idx + 1u) * p.n_b) / n_tasks);
                ker.accum_sketch8_strip(my_bkts, sc, m->strip_X, sc, c_beg, c_end, code.sketch_key, strip_len);
            } else if (lph == lph_close) {
                const size_t bkt_bytes = static_cast<size_t>(WH3_SKETCH_BKTS) * sc;
                for (uint32_t w = 1u; w < m->n_sk_tasks; ++w) {
                    ker.xor_buf(m->sub_tail, m->sub_tail + static_cast<size_t>(w) * bkt_bytes, bkt_bytes);
                }
                wh3_stage2_close_and_tag16k(
                    code, ws, ker, m->sub_tail, m->strip_res,
                    m->close_rhs_all, m->close_piv_rhs, m->close_vars, m->tag16x16,
                    sc, strip_len, is_tail);
                if (ws.d_defic > 0u && ws.u_count > 0u) {
                    const uint8_t* x_free_base = m->close_vars + 64u * sc;
                    uint32_t* t0 = peel_tile_ptr(0u);
                    wh3_exec_peel_homog_range<ColIdx, IsRing>(
                        code, ws, ker, m->strip_X, sc, t0, 0u, ws.p0_count, 0u, ws.peel_edges_len, strip_len, true);
                    for (uint32_t j = 0u; j < ws.u_count; ++j) {
                        uint64_t fr = ws.inact_free[j];
                        if (fr == 0ULL) continue;
                        uint8_t* dst_c = m->strip_X + static_cast<size_t>(ws.inact_cols[j]) * sc;
                        while (fr != 0ULL) {
                            ker.xor_buf(dst_c, x_free_base + static_cast<size_t>(wh3_ctz64(fr)) * sc, strip_len);
                            fr &= (fr - 1ULL);
                        }
                    }
                    wh3_exec_peel_homog_range<ColIdx, IsRing>(
                        code, ws, ker, m->strip_X, sc, t0, 0u, ws.p0_count, 0u, ws.peel_edges_len, strip_len, false);
                }
            } else {
                uint8_t* my_miss = m->sub_tail + static_cast<size_t>(idx) * m->miss_tile_bytes;
                wh3_stream_dec_out_task<ColIdx, IsRing>(
                    ctx, m->strip_X, sc, m->tag16x16, my_miss, byte_off, strip_len, idx, n_tasks);
            }

            const uint32_t prev_done = wh3_atomic_fetch_add_u32(&m->ph_words[gph], (1u << 16), std::memory_order_acq_rel);
            if ((prev_done >> 16) + 1u == n_tasks) {
                wh3_atomic_store_u32(&m->cur_phase, gph + 1u, std::memory_order_release);
                advanced = true;
                break;
            }
        }
        if (advanced) continue;
        while (wh3_atomic_load_u32(&m->cur_phase, std::memory_order_acquire) == gph) {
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
    uint8_t* wmem = ws.s2_slab + static_cast<size_t>(worker_id) * d->per_worker_bytes;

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
    const uint32_t req_w        = (exec.max_workers > ws.max_workers) ? exec.max_workers : ws.max_workers;
    const size_t close_rhs_rows = WH3_CLOSURE_B0 + static_cast<size_t>(p.max_left_rows) + WH3_CLOSURE_H + 8u;
    const size_t close_tot_rows = close_rhs_rows + 2u * static_cast<size_t>(p.max_close_vars) + 64u;
    const size_t r2_tile_bytes  = IsRing ? Wh3Arena::align_up(WH3_R2_PEEL_TILE_E * sizeof(uint32_t), 64u)
                                         : (ws.small_rows ? Wh3Arena::align_up(512u * sizeof(uint32_t), 64u) : 0u);
    const size_t miss_tile_b    = wh3_miss_tile_scratch_bytes<ColIdx>();
    const size_t cache_bytes    = wh3_r1_miss_cache_bytes(ws.s2_cache_row_cap, ws.s2_cache_edge_cap);
    const size_t s2_work_bytes  = (ws.s2_slab_bytes > cache_bytes) ? (ws.s2_slab_bytes - cache_bytes) : 0u;

    Wh3R1MissCacheView r1_cache{};
    if constexpr (!IsRing) {
        if (cache_bytes > 0u && s2_work_bytes > 0u) {
            wh3_populate_r1_miss_cache<ColIdx, IsRing>(ctx, ws.s2_slab + s2_work_bytes, r1_cache);
            ctx.r1_miss_cache = &r1_cache;
        }
    }

    if (exec.parallel_for != nullptr && req_w > 1u) {
        size_t one_sub = Wh3Arena::align_up(static_cast<size_t>(WH3_SKETCH_BKTS) * sc, 64u);
        if (r2_tile_bytes > one_sub) one_sub = r2_tile_bytes;
        if (miss_tile_b   > one_sub) one_sub = miss_tile_b;
        const size_t one_strip_ws =
            Wh3Arena::align_up(static_cast<size_t>(p.n_b) * sc, 64u) +
            Wh3Arena::align_up(static_cast<size_t>(ws.q_cap) * sc, 64u) +
            Wh3Arena::align_up(256u * sc, 64u) +
            Wh3Arena::align_up(close_tot_rows * sc, 64u) +
            Wh3Arena::align_up(static_cast<size_t>(ws.q_cap + 16u) * sizeof(uint32_t), 64u) +
            one_sub + 256u;
        const size_t max_indep = (one_strip_ws > 0u) ? (s2_work_bytes / one_strip_ws) : 0u;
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
        uint32_t team_cap = ws.s2_n_peel_w;
        if (ws.s2_n_sk_w  > team_cap) team_cap = ws.s2_n_sk_w;
        if (ws.s2_n_fin_w > team_cap) team_cap = ws.s2_n_fin_w;
        if (team_cap == 0u) team_cap = 1u;
        const uint32_t W = (req_w < team_cap) ? req_w : team_cap;
        const uint32_t nw = ws.num_peel_waves;
        const uint32_t phases_per_strip = (ws.u_count > 0u) ? (6u + 3u * nw) : (5u + nw);
        const uint32_t total_gph = ctx.total_strips * phases_per_strip;

        if (total_gph > 0u && total_gph <= ws.s2_max_gph) {
            const size_t sub_peel = static_cast<size_t>(ws.s2_n_peel_w) * r2_tile_bytes;
            const size_t sub_sk   = Wh3Arena::align_up(static_cast<size_t>(ws.s2_n_sk_w) * WH3_SKETCH_BKTS * sc, 64u);
            const size_t sub_fin  = static_cast<size_t>(ws.s2_n_fin_w) * miss_tile_b;
            size_t sub_mx = sub_peel;
            if (sub_sk  > sub_mx) sub_mx = sub_sk;
            if (sub_fin > sub_mx) sub_mx = sub_fin;

            Wh3Arena darena{ws.s2_slab, s2_work_bytes, 0u};
            uint8_t*  strip_X       = darena.alloc_array<uint8_t>(static_cast<size_t>(p.n_b) * sc);
            uint8_t*  strip_res     = darena.alloc_array<uint8_t>(static_cast<size_t>(ws.q_cap) * sc);
            uint8_t*  tag16x16      = darena.alloc_array<uint8_t>(16u * 16u * sc);
            uint8_t*  close_rhs_all = darena.alloc_array<uint8_t>(close_tot_rows * sc);
            uint32_t* ph_words      = darena.alloc_array<uint32_t>(total_gph);
            uint32_t* lu_ops32      = darena.alloc_array<uint32_t>(ws.q_cap + 16u);
            uint8_t*  sub_tail      = (sub_mx > 0u) ? darena.alloc_array<uint8_t>(sub_mx) : nullptr;

            if (strip_X && strip_res && tag16x16 && close_rhs_all && ph_words && lu_ops32 && (sub_mx == 0u || sub_tail)) {
                std::memset(ph_words, 0, static_cast<size_t>(total_gph) * sizeof(uint32_t));
                const uint32_t max_res = ws.s2_n_peel_w;
                const uint32_t n_res   = (ws.q_count >= 256u && max_res > 1u) ? ((W < max_res) ? W : max_res) : 1u;
                const uint32_t n_sk    = (W < ws.s2_n_sk_w) ? W : ws.s2_n_sk_w;
                const uint32_t e_miss  = ctx.dec_base->K - ctx.dec_base->sys_received_count;
                uint32_t n_fin = (e_miss > 0u) ? ((e_miss + 255u) / 256u) : 1u;
                if (n_fin > W)            n_fin = W;
                if (n_fin > ws.s2_n_fin_w) n_fin = ws.s2_n_fin_w;
                if (n_fin == 0u)          n_fin = 1u;

                Wh3DecSharedMtCtx<ColIdx, IsRing> mctx{
                    &ctx, strip_X, strip_res, tag16x16,
                    close_rhs_all,
                    close_rhs_all + close_rhs_rows * sc,
                    close_rhs_all + (close_rhs_rows + p.max_close_vars) * sc,
                    close_rhs_all + (close_rhs_rows + 2u * p.max_close_vars) * sc,
                    ph_words, lu_ops32, sub_tail, r2_tile_bytes, miss_tile_b,
                    n_res, n_sk, n_fin, phases_per_strip, total_gph, 0u
                };
                ctx.active_workers = W;
                exec.parallel_for(exec.exec_ctx, W, wh3_dec_shared_mt_worker<ColIdx, IsRing>, &mctx);
                return;
            }
        }
    }

    // Sequential 1T Decoder Stage 2:
    ctx.active_workers = 1u;
    for (uint32_t s_idx = 0u; s_idx < ctx.total_strips; ++s_idx) {
        if (s_idx < ctx.num_std_strips) {
            const size_t off = static_cast<size_t>(s_idx) * sc;
            const size_t len = (std_bytes - off > sc) ? sc : (std_bytes - off);
            wh3_execute_one_strip(ctx, ws.s2_slab, s2_work_bytes, false, off, len, false);
        } else {
            wh3_execute_one_strip(ctx, ws.s2_slab, s2_work_bytes, false, std_bytes, ctx.tail_bytes, true);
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
    Wh3LayoutPlanner& plan,
    Wh3EncoderBase* enc) noexcept
{
    const Wh3SparseParams p = wh3_compute_sparse_params(K, IsRing, 0u);
    uint32_t nl = 0u, tb = 0u;
    wh3_split_sparse_lanes(S, nl, tb);
    uint32_t sc = 64u, eff_w = 1u;
    wh3_plan_strip_workers(p, false, S, max_workers, sc, eff_w);

    Wh3SparseEncoder<ColIdx, IsRing>* st = nullptr;
    if (!plan.alloc(&st, 1u, WH3_PH_ALL)) return false;

    if (!wh3_layout_sparse_common<ColIdx, IsRing>(
            p, eff_w, sc, tb > 0u, false, plan,
            st ? &st->code : nullptr,
            st ? &st->ws   : nullptr,
            S)) {
        return false;
    }

    if ((p.n_b + p.b_dummy) > (~size_t(0)) / S) return false;
    const size_t prep_bytes = static_cast<size_t>(p.n_b + p.b_dummy) * S;
    if (!plan.alloc(st ? &st->prepared_Y : nullptr, prep_bytes, WH3_PH_ALL)) return false;
    if (!plan.alloc(st ? &st->pad_last_blk : nullptr, S, WH3_PH_ALL)) return false;

    if (st != nullptr && enc != nullptr) {
        enc->regime_state = st;
    }
    return true;
}

template <typename ColIdx, bool IsRing>
bool wh3_sparse_encoder_post_init(Wh3EncoderBase* enc) noexcept {
    auto* st = static_cast<Wh3SparseEncoder<ColIdx, IsRing>*>(enc->regime_state);
    st->l0_plan_cached = false;
    const Wh3SparseParams p = wh3_compute_sparse_params(enc->K, IsRing, 0u);
    return wh3_init_code_static<ColIdx, IsRing>(st->code, p, enc->desc.seed, st->ws.s10_slab, st->ws.s10_slab_bytes);
}

template <typename ColIdx, bool IsRing>
WirehairV3Result wh3_sparse_encoder_encode_impl(Wh3EncoderBase* enc) noexcept {
    auto* st = static_cast<Wh3SparseEncoder<ColIdx, IsRing>*>(enc->regime_state);
    wh3_prepare_encoder_last_block(enc, st->pad_last_blk);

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
    const uint8_t* ptrs[64];
    const uint32_t m0 = (all_cnt < 64u) ? all_cnt : 64u;
    for (uint32_t i = 0; i < m0; ++i) {
        const uint8_t* p = prepared_Y + static_cast<size_t>(all_taps[i]) * S;
        wh3_prefetch_r(p);
        ptrs[i] = p;
    }
    enc->kernels->xor_assign_multi(out, ptrs, m0, out_bytes);
    for (uint32_t off = 64u; off < all_cnt; off += 64u) {
        const uint32_t m = (all_cnt - off < 64u) ? (all_cnt - off) : 64u;
        for (uint32_t i = 0; i < m; ++i) {
            const uint8_t* p = prepared_Y + static_cast<size_t>(all_taps[off + i]) * S;
            wh3_prefetch_r(p);
            ptrs[i] = p;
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
    const Wh3EncoderBase*                   enc;
    const Wh3SparseEncoder<ColIdx, IsRing>* st;
    const uint32_t*                         repair_ids;
    void* const*                            repairs_out;
    uint32_t                                count;
    uint32_t                                n_workers;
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

    uint32_t taps[1600];
    uint32_t cnt = 0u;
    uint64_t tag_unused = 0ULL;

    for (uint32_t i = i_beg; i < i_end; ++i) {
        wh3_generate_packet_row<ColIdx, IsRing, false, false>(
            st->code, enc->kernels, repair_ids[i], nullptr, taps, &cnt, tag_unused);
        wh3_emit_from_taps<ColIdx, IsRing>(
            enc, prep_Y, taps, cnt, static_cast<uint8_t*>(repairs_out[i]), S);
    }
}

template <typename ColIdx, bool IsRing>
void wh3_emit_batch_worker(void* vctx, uint32_t wid) noexcept {
    auto* c = static_cast<Wh3EmitBatchParCtx<ColIdx, IsRing>*>(vctx);
    if constexpr (IsRing) {
        const uint32_t L = c->st->code.p.L_slots;
        if (c->count >= 64u && c->n_workers >= 4u && L >= 8u) {
            const uint64_t rkey = c->st->code.rotor_key;
            const uint32_t S = c->enc->block_bytes;
            const uint8_t* prep_Y = c->st->prepared_Y;
            uint32_t taps[1600];
            uint32_t cnt = 0u;
            uint64_t tag_unused = 0ULL;

            for (uint32_t i = 0u; i < c->count; ++i) {
                const uint32_t sl = wh3_keyed_latin_rotor(c->repair_ids[i], L, rkey);
                const uint32_t owner = (sl * c->n_workers) / L;
                if (owner != wid) continue;

                wh3_generate_packet_row<ColIdx, IsRing, false, false>(
                    c->st->code, c->enc->kernels, c->repair_ids[i], nullptr, taps, &cnt, tag_unused);
                wh3_emit_from_taps<ColIdx, IsRing>(
                    c->enc, prep_Y, taps, cnt, static_cast<uint8_t*>(c->repairs_out[i]), S);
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
    Wh3LayoutPlanner& plan,
    Wh3DecoderBase* dec) noexcept
{
    const Wh3SparseParams p = wh3_compute_sparse_params(K, IsRing, max_extra);
    uint32_t nl = 0u, tb = 0u;
    wh3_split_sparse_lanes(S, nl, tb);
    uint32_t sc = 64u, eff_w = 1u;
    wh3_plan_strip_workers(p, true, S, max_workers, sc, eff_w);

    Wh3SparseDecoder<ColIdx, IsRing>* st = nullptr;
    if (!plan.alloc(&st, 1u, WH3_PH_ALL)) return false;

    if (!wh3_layout_sparse_common<ColIdx, IsRing>(
            p, eff_w, sc, tb > 0u, true, plan,
            st ? &st->code : nullptr,
            st ? &st->ws   : nullptr,
            S)) {
        return false;
    }
    if (st != nullptr && dec != nullptr) {
        dec->regime_state = st;
    }
    return true;
}

template <typename ColIdx, bool IsRing>
bool wh3_sparse_decoder_post_init(Wh3DecoderBase* dec) noexcept {
    auto* st = static_cast<Wh3SparseDecoder<ColIdx, IsRing>*>(dec->regime_state);
    const Wh3SparseParams p = wh3_compute_sparse_params(dec->K, IsRing, dec->max_extra_repairs);
    return wh3_init_code_static<ColIdx, IsRing>(st->code, p, dec->desc.seed, st->ws.s10_slab, st->ws.s10_slab_bytes);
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
