// Copyright (c) 2026 Christopher A. Taylor.  All rights reserved.
// BSD-3-Clause License.
//
// Wirehair V3 Pure-Binary + 48-Row GF(2^64) (0x1B) Krylov Matrix-Pencil Solver
// (Direct Port of Serval v2 BLOCK_PC, Extended Continuously Across K = 2 .. 262,144).
//
// Architecture:
//   - Dual-width internal template `<typename ColIdx>` (`uint16_t` for Pc16 K <= 60,000;
//     `uint32_t` for Pc32 60,001 <= K <= 262,144) in anonymous namespace (0 weak/COMDAT leaks).
//   - Flat-CSR + DSU sparse inactivation peeling (4 B/row packed `rs_hot`, 0 `rs_touch` writes).
//   - Slabbed `symbolic_f_and_h` (`sw <= 8` u16, `sw <= 4` u32) bounding `F_slab` in L3 cache.
//   - M4RI 4..6-bit Gray-code RREF -> deferred 8x8 GFNI bit-panel compilation.
//   - Reverse 96-bit heavy-tag propagation -> recursive singular-B' + cyclic Krylov
//     companion-chain `Wh3PencilSchedule` (<= 94 1-bit shifts + 1..3 GF(2^64) muls/strip).
//   - Pure-binary `Wh3U128` S-TAIL Krylov companion solver for odd `block_bytes >= 7`
//     (0 GF(2^8) tables, 0 wire padding, 0 extra failure probability).
//   - Stateful 2-stage encoder (`SymbolicEncoderPlan` + Strip-Major `D_table[strip][n][64 B]`)
//     with 100% const-pure lock-free `1T` & `63T` `emit_repair_batch` and `< 2 KiB` worker stacks.
//   - 100% L99 missing-source support caching (`PackedEmit5` 12 B on Pc32, flat u16 on Pc16)
//     achieving flat L10/L50/L99 decode throughput within <= 1.09x `1T` zero-copy live RAM.

#include "wh3_internal.hpp"

namespace wirehair {
namespace v3 {

namespace {

inline constexpr uint64_t kMask48   = (uint64_t{1u} << 48u) - 1ULL;
inline constexpr uint64_t kGf64Poly = 0x1Bu;

struct Wh3BumpArena {
    uint8_t* base = nullptr;
    size_t   cap  = 0u;
    size_t   pos  = 0u;
    size_t   peak = 0u;

    void init(void* ws, size_t ws_bytes) noexcept {
        base = static_cast<uint8_t*>(ws);
        cap  = ws_bytes;
        pos  = 0u;
        peak = 0u;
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
        if (pos > peak) peak = pos;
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

inline uint64_t gf64_spread32_scalar(uint32_t v) noexcept {
    uint64_t x = v;
    x = (x | (x << 16u)) & UINT64_C(0x0000FFFF0000FFFF);
    x = (x | (x <<  8u)) & UINT64_C(0x00FF00FF00FF00FF);
    x = (x | (x <<  4u)) & UINT64_C(0x0F0F0F0F0F0F0F0F);
    x = (x | (x <<  2u)) & UINT64_C(0x3333333333333333);
    x = (x | (x <<  1u)) & UINT64_C(0x5555555555555555);
    return x;
}

inline uint64_t gf64_sq_scalar(uint64_t a) noexcept {
    const uint64_t lo  = gf64_spread32_scalar(static_cast<uint32_t>(a));
    const uint64_t hi  = gf64_spread32_scalar(static_cast<uint32_t>(a >> 32u));
    const uint64_t mlo = hi ^ (hi << 1u) ^ (hi << 3u) ^ (hi << 4u);
    const uint64_t ov  = ((hi >> 63u) ^ (hi >> 61u) ^ (hi >> 60u)) & 0xFULL;
    const uint64_t red = ov ^ (ov << 1u) ^ (ov << 3u) ^ (ov << 4u);
    return lo ^ mlo ^ red;
}

inline uint64_t gf64_sq_n_scalar(uint64_t a, uint32_t n) noexcept {
    for (uint32_t i = 0u; i < n; ++i) {
        a = gf64_sq_scalar(a);
    }
    return a;
}

inline uint64_t gf64_mul_kt(uint64_t a,
                            uint64_t b,
                            const Wh3KernelTable& kt,
                            uint8_t lane64[64]) noexcept {
    wh3_store_le64(lane64, a);
    kt.gf64_mul_64(lane64, lane64, b);
    return wh3_load_le64(lane64);
}

inline uint64_t gf64_inv_kt(uint64_t a, const Wh3KernelTable& kt) noexcept {
    if (a == 0ULL) return 0ULL;
    alignas(64) uint8_t lane64[64]{};
    // Itoh-Tsujii chain for a^(2^64 - 2): 63 O(1) bit-interleave squarings + 9 SIMD multiplies!
    const uint64_t e1  = a;
    const uint64_t e2  = gf64_mul_kt(gf64_sq_scalar(e1), e1, kt, lane64);
    const uint64_t e3  = gf64_mul_kt(gf64_sq_scalar(e2), e1, kt, lane64);
    const uint64_t e6  = gf64_mul_kt(gf64_sq_n_scalar(e3, 3u), e3, kt, lane64);
    const uint64_t e12 = gf64_mul_kt(gf64_sq_n_scalar(e6, 6u), e6, kt, lane64);
    const uint64_t e15 = gf64_mul_kt(gf64_sq_n_scalar(e12, 3u), e3, kt, lane64);
    const uint64_t e30 = gf64_mul_kt(gf64_sq_n_scalar(e15, 15u), e15, kt, lane64);
    const uint64_t e31 = gf64_mul_kt(gf64_sq_scalar(e30), e1, kt, lane64);
    const uint64_t e62 = gf64_mul_kt(gf64_sq_n_scalar(e31, 31u), e31, kt, lane64);
    const uint64_t e63 = gf64_mul_kt(gf64_sq_scalar(e62), e1, kt, lane64);
    return gf64_sq_scalar(e63);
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

// ============================================================================
// 48-Row Recursive Singular-B' + Cyclic Krylov Companion-Chain Compiler
// ============================================================================

bool compile_pencil_schedule(const uint64_t* A_rows,
                             const uint64_t* B_rows,
                             uint32_t h_rows,
                             uint32_t f_cols,
                             const Wh3KernelTable& kt,
                             Wh3PencilSchedule* out) noexcept {
    if (out == nullptr || h_rows == 0u || h_rows > Wh3PencilSchedule::kMaxH || f_cols > h_rows) {
        return false;
    }
    std::memset(out, 0, sizeof(*out));
    out->h_rows = static_cast<uint8_t>(h_rows);
    out->f_cols = static_cast<uint8_t>(f_cols);

    if (f_cols == 0u) {
        out->valid = 1u;
        return true;
    }

    uint64_t cur_A[64]{};
    uint64_t cur_B[64]{};
    uint64_t A_cols[64]{};
    uint64_t B_cols[64]{};
    for (uint32_t r = 0u; r < h_rows; ++r) {
        cur_A[r]  = A_rows[r];
        cur_B[r]  = B_rows[r];
        A_cols[r] = A_rows[r];
        B_cols[r] = B_rows[r];
    }
    wh3_transpose_64x64(A_cols);
    wh3_transpose_64x64(B_cols);

    uint64_t active_rows  = (uint64_t{1u} << h_rows) - 1ULL;
    uint64_t active_cols  = (uint64_t{1u} << f_cols) - 1ULL;
    uint32_t num_rec      = 0u;
    uint32_t total_shifts = 0u;

    for (;;) {
        if (active_cols == 0ULL) break;

        uint64_t piv_am[Wh3PencilSchedule::kMaxH];
        uint64_t piv_bm[Wh3PencilSchedule::kMaxH];
        uint64_t piv_vm[Wh3PencilSchedule::kMaxH];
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

    uint64_t A_pack[64]{};
    uint64_t B_pack[64]{};
    {
        uint32_t ci = 0u;
        uint64_t tmp = active_cols;
        while (tmp != 0ULL) {
            const uint32_t c = wh3_ctz64(tmp);
            tmp &= (tmp - 1ULL);
            out->core_col_map[ci] = static_cast<uint8_t>(c);
            A_pack[ci] = A_cols[c];
            B_pack[ci] = B_cols[c];
            ++ci;
        }
    }
    wh3_transpose_64x64(A_pack);
    wh3_transpose_64x64(B_pack);

    uint32_t R_act = 0u;
    uint64_t B_copy[Wh3PencilSchedule::kMaxH];
    uint64_t inv_L_orig[Wh3PencilSchedule::kMaxH];
    {
        uint64_t tmp = active_rows;
        while (tmp != 0ULL) {
            const uint32_t r = wh3_ctz64(tmp);
            tmp &= (tmp - 1ULL);
            B_copy[R_act]     = B_pack[r];
            inv_L_orig[R_act] = uint64_t{1u} << r;
            ++R_act;
        }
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

    uint64_t T_cols[64]{};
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
    wh3_transpose_64x64(T_cols);

    auto mat_vec_f2 = [&](uint64_t v) noexcept -> uint64_t {
        uint64_t res = 0ULL;
        while (v != 0ULL) {
            const uint32_t c = wh3_ctz64(v);
            v &= (v - 1ULL);
            res ^= T_cols[c];
        }
        return res;
    };

    uint64_t basis[64]{};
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

    uint64_t theta_pow[Wh3PencilSchedule::kMaxH + 1u]{};
    {
        theta_pow[0] = 1ULL;
        if (m >= 1u) {
            alignas(64) uint8_t lane64[64]{};
            wh3_store_le64(lane64, 1ULL);
            kt.gf64_xt_64(lane64, lane64);
            theta_pow[1] = wh3_load_le64(lane64);
            for (uint32_t p = 2u; p <= m; ++p) {
                theta_pow[p] = gf64_xt_scalar(theta_pow[p - 1u]);
            }
        }
    }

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
                const uint32_t len = basis_len - start;
                uint64_t p_val = theta_pow[len];
                uint64_t coeffs = (cm >> start) & ((uint64_t{1u} << len) - 1ULL);
                while (coeffs != 0ULL) {
                    const uint32_t bit = wh3_ctz64(coeffs);
                    coeffs &= (coeffs - 1ULL);
                    p_val ^= theta_pow[bit];
                }
                const uint64_t p_inv = gf64_inv_kt(p_val, kt);
                out->chains[num_chains].desc =
                    (cm & kMask48) |
                    (static_cast<uint64_t>(start) << 48u) |
                    (static_cast<uint64_t>(len) << 54u);
                out->chains[num_chains].p_theta_inv = p_inv;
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

    wh3_transpose_64x64(basis);
    uint64_t W_copy[Wh3PencilSchedule::kMaxH];
    uint64_t W_inv[Wh3PencilSchedule::kMaxH];
    for (uint32_t r = 0u; r < m; ++r) {
        W_copy[r] = basis[r];
        W_inv[r]  = uint64_t{1u} << r;
    }

    for (uint32_t col = 0u; col < m; ++col) {
        const uint64_t cbit = uint64_t{1u} << col;
        uint32_t piv = m;
        for (uint32_t r = col; r < m; ++r) {
            if ((W_copy[r] & cbit) != 0ULL) {
                piv = r;
                break;
            }
        }
        if (piv == m) return false;
        if (piv != col) {
            const uint64_t tw = W_copy[col]; W_copy[col] = W_copy[piv]; W_copy[piv] = tw;
            const uint64_t ti = W_inv[col];  W_inv[col]  = W_inv[piv];  W_inv[piv]  = ti;
        }
        const uint64_t pw = W_copy[col];
        const uint64_t pi = W_inv[col];
        for (uint32_t r = 0u; r < col; ++r) {
            const uint64_t mx = 0ULL - ((W_copy[r] >> col) & 1ULL);
            W_copy[r] ^= (pw & mx);
            W_inv[r]  ^= (pi & mx);
        }
        for (uint32_t r = col + 1u; r < m; ++r) {
            const uint64_t mx = 0ULL - ((W_copy[r] >> col) & 1ULL);
            W_copy[r] ^= (pw & mx);
            W_inv[r]  ^= (pi & mx);
        }
    }

    for (uint32_t j = 0u; j < m; ++j) {
        uint64_t fused_L = 0ULL;
        uint64_t wm = W_inv[j];
        while (wm != 0ULL) {
            const uint32_t i = wh3_ctz64(wm);
            wm &= (wm - 1ULL);
            fused_L ^= inv_L_orig[i];
        }
        out->row_map[num_rec + j] = fused_L;
        out->col_map[num_rec + j] = basis[j];
    }

    out->num_chains   = static_cast<uint8_t>(num_chains);
    out->total_shifts = static_cast<uint16_t>(total_shifts);
    out->valid        = 1u;
    return true;
}

void pack_pencil_gfni_panels(const Wh3PencilSchedule& sched,
                             const uint64_t* orig_A,
                             const uint64_t* orig_B,
                             Wh3PencilGfniPanels* out) noexcept {
    if (out == nullptr) return;
    std::memset(out, 0, sizeof(*out));
    if (sched.valid == 0u || sched.f_cols == 0u || sched.h_rows > Wh3PencilSchedule::kMaxH) {
        out->valid = 0u;
        return;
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

    for (uint32_t bi = 0u; bi < h_blk; ++bi) {
        for (uint32_t bj = 0u; bj < f_blk; ++bj) {
            out->orig_A_gfni[bi * f_blk + bj] =
                pack_8x8_gfni_block_aligned(orig_A, 1u, h, f, bi, bj, 0u);
            out->orig_B_gfni[bi * f_blk + bj] =
                pack_8x8_gfni_block_aligned(orig_B, 1u, h, f, bi, bj, 0u);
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
                const uint32_t bh      = wh3_bit_length64(comp_sz);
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

    const size_t mark = arena->mark();
    uint32_t*  col_head     = arena->alloc<uint32_t>(static_cast<size_t>(n) + 1u);
    uint16_t*  orig_col_deg = arena->alloc<uint16_t>(n);
    uint32_t*  col_cur      = arena->alloc<uint32_t>(n);
    uint32_t*  rs_hot       = arena->alloc<uint32_t>(M);
    ColIdx*    deg1_stack   = arena->alloc<ColIdx>(M);
    SignedIdx* dsu_parent   = arena->alloc<SignedIdx>(n);
    uint8_t*   col_active   = arena->alloc<uint8_t>(n);
    SignedIdx* dsu_next     = arena->alloc<SignedIdx>(n);
    ColIdx*    dsu_val      = arena->alloc<ColIdx>(n);

    size_t total_edges = pre_nnz;
    if (stride == 5u) {
        total_edges += static_cast<size_t>(in.pkt_count) * 5u;
    } else {
        for (uint32_t r = 0u; r < in.pkt_count; ++r) {
            const ColIdx* p = in.rx_supp + static_cast<size_t>(r) * 6u;
            total_edges += (p[5] == col_sentinel<ColIdx>()) ? 5u : 6u;
        }
    }
    ColIdx* col_rows = arena->alloc<ColIdx>((total_edges > 0u) ? total_edges : 1u);
    if (col_head == nullptr || orig_col_deg == nullptr || col_cur == nullptr ||
        rs_hot == nullptr || deg1_stack == nullptr || dsu_parent == nullptr ||
        col_active == nullptr || dsu_next == nullptr || dsu_val == nullptr ||
        col_rows == nullptr) {
        arena->rewind(mark);
        return false;
    }

    std::memset(orig_col_deg, 0, static_cast<size_t>(n) * sizeof(uint16_t));

    uint32_t deg1_pkt_tail = 0u;
    uint32_t deg1_pre_top  = 0u;
    const bool fixed_deg5 = (stride == 5u);

    if (fixed_deg5) {
        const ColIdx* rx = in.rx_supp;
        for (uint32_t r = 0u; r < in.pkt_count; ++r) {
            const ColIdx* p = rx + static_cast<size_t>(r) * 5u;
            const ColIdx c0 = p[0], c1 = p[1], c2 = p[2], c3 = p[3], c4 = p[4];
            orig_col_deg[c0] = static_cast<uint16_t>(orig_col_deg[c0] + 1u);
            orig_col_deg[c1] = static_cast<uint16_t>(orig_col_deg[c1] + 1u);
            orig_col_deg[c2] = static_cast<uint16_t>(orig_col_deg[c2] + 1u);
            orig_col_deg[c3] = static_cast<uint16_t>(orig_col_deg[c3] + 1u);
            orig_col_deg[c4] = static_cast<uint16_t>(orig_col_deg[c4] + 1u);
            const uint32_t xr = static_cast<uint32_t>(c0 ^ c1 ^ c2 ^ c3 ^ c4);
            rs_hot[r] = (uint32_t{5u} << Tr::kDegShift) | xr;
        }
        for (uint32_t r = in.pkt_count; r < M; ++r) {
            const uint32_t pr  = r - in.pkt_count;
            const uint32_t beg = in.pre_offsets[pr];
            const uint32_t end = in.pre_offsets[pr + 1u];
            const uint32_t len = end - beg;
            uint32_t xr = 0u;
            for (uint32_t idx = beg; idx < end; ++idx) {
                const ColIdx v = in.pre_cols[idx];
                orig_col_deg[v] = static_cast<uint16_t>(orig_col_deg[v] + 1u);
                xr ^= static_cast<uint32_t>(v);
            }
            rs_hot[r] = (len << Tr::kDegShift) | xr;
            if (len == 1u) {
                deg1_stack[M - 1u - deg1_pre_top++] = static_cast<ColIdx>(r);
            }
        }
    } else {
        for (uint32_t r = 0u; r < M; ++r) {
            const ColIdx* cols = nullptr;
            uint32_t len = 0u;
            get_peel_row_cols(in, r, &cols, &len);
            uint32_t xr = 0u;
            for (uint32_t j = 0u; j < len; ++j) {
                const ColIdx v = cols[j];
                orig_col_deg[v] = static_cast<uint16_t>(orig_col_deg[v] + 1u);
                xr ^= static_cast<uint32_t>(v);
            }
            rs_hot[r] = (len << Tr::kDegShift) | xr;
            if (len == 1u) {
                if (r < in.pkt_count) {
                    deg1_stack[deg1_pkt_tail++] = static_cast<ColIdx>(r);
                } else {
                    deg1_stack[M - 1u - deg1_pre_top++] = static_cast<ColIdx>(r);
                }
            }
        }
    }

    uint32_t offset = 0u;
    for (uint32_t v = 0u; v < n; ++v) {
        col_head[v]   = offset;
        col_cur[v]    = offset;
        offset       += orig_col_deg[v];
        dsu_parent[v] = -1;
        col_active[v] = 1u;
    }
    col_head[n] = offset;

    if (fixed_deg5) {
        const ColIdx* rx = in.rx_supp;
        for (uint32_t r = 0u; r < in.pkt_count; ++r) {
            const ColIdx* p = rx + static_cast<size_t>(r) * 5u;
            const ColIdx rr = static_cast<ColIdx>(r);
            col_rows[col_cur[p[0]]++] = rr;
            col_rows[col_cur[p[1]]++] = rr;
            col_rows[col_cur[p[2]]++] = rr;
            col_rows[col_cur[p[3]]++] = rr;
            col_rows[col_cur[p[4]]++] = rr;
        }
        for (uint32_t r = in.pkt_count; r < M; ++r) {
            const uint32_t pr  = r - in.pkt_count;
            const uint32_t beg = in.pre_offsets[pr];
            const uint32_t end = in.pre_offsets[pr + 1u];
            const ColIdx rr    = static_cast<ColIdx>(r);
            for (uint32_t idx = beg; idx < end; ++idx) {
                col_rows[col_cur[in.pre_cols[idx]]++] = rr;
            }
        }
    } else {
        for (uint32_t r = 0u; r < M; ++r) {
            const ColIdx* cols = nullptr;
            uint32_t len = 0u;
            get_peel_row_cols(in, r, &cols, &len);
            const ColIdx rr = static_cast<ColIdx>(r);
            for (uint32_t j = 0u; j < len; ++j) {
                col_rows[col_cur[cols[j]]++] = rr;
            }
        }
    }

    SignedIdx bucket_head[24];
    for (uint32_t bh = 0u; bh < 24u; ++bh) bucket_head[bh] = -1;

    PeelCtxT<ColIdx> ctx{
        &in, col_head, col_rows, rs_hot, deg1_stack,
        dsu_parent, col_active, dsu_next, dsu_val, bucket_head,
        in.rx_supp, in.pkt_count, M, 0u, deg1_pkt_tail, deg1_pre_top, 0u, 0u, fixed_deg5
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
        if (!live_ready) {
            uint32_t cnt = 0u;
            for (uint32_t r = 0u; r < M; ++r) {
                const uint32_t d = rs_hot[r] >> Tr::kDegShift;
                if (d >= 2u && d < Tr::kDeadDeg) {
                    if (cnt < n) col_cur[cnt] = r;
                    ++cnt;
                    if (d < best_deg) {
                        best_deg = d;
                        best_row = r;
                    }
                }
            }
            if (cnt <= n) {
                live_ready = true;
                live_cnt   = cnt;
            }
        } else {
            uint32_t w = 0u;
            for (uint32_t i = 0u; i < live_cnt; ++i) {
                const uint32_t r = col_cur[i];
                const uint32_t d = rs_hot[r] >> Tr::kDegShift;
                if (d >= 2u && d < Tr::kDeadDeg) {
                    col_cur[w++] = r;
                    if (d < best_deg) {
                        best_deg = d;
                        best_row = r;
                    }
                }
            }
            live_cnt = w;
        }
        if (best_row == M) break;

        const ColIdx* rcols = nullptr;
        uint32_t rlen = 0u;
        get_peel_row_cols(in, best_row, &rcols, &rlen);
        uint32_t U_small[64];
        uint32_t* U = U_small;
        if (rlen > 64u) {
            live_ready = false;
            U = col_cur;
        }
        uint32_t u_len = 0u;
        for (uint32_t t = 0u; t < rlen; ++t) {
            const ColIdx v = rcols[t];
            if (col_active[v] != 0u) {
                U[u_len++] = static_cast<uint32_t>(v);
            }
        }
        for (uint32_t a = 1u; a < u_len; ++a) {
            const uint32_t key     = U[a];
            const uint16_t key_deg = orig_col_deg[key];
            uint32_t b = a;
            while (b > 0u && orig_col_deg[U[b - 1u]] > key_deg) {
                U[b] = U[b - 1u];
                --b;
            }
            U[b] = key;
        }
        rs_hot[best_row] = Tr::kDeadHot;
        for (uint32_t t = 1u; t < u_len; ++t) {
            peel_kill_col(&ctx, U[t]);
        }
        peel_kill_col(&ctx, U[0]);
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
        sys.num_piv_runs, sys.reindexed_d_stripe, {0u, 0u, 0u},
        sys.precode_offsets, sys.precode_cols, sys.rx_supp, nullptr,
        sys.piv4_cols, sys.piv_run_lens, sys.res5_cols,
        sys.tag_coords_3, sys.C, sys.O, sys.piv_cols, sys.free_cols,
        sys.Q_bot_panels, sys.Q_top_panels, sys.Y_panels, sys.U_p_panels, sys.R_panels,
        sys.pencil, pen_ptr, sys.orig_A, sys.orig_B
    };
}

inline uint32_t choose_symbolic_slab_words(uint32_t n, uint32_t u_words) noexcept {
    const uint32_t cap = (n <= 8192u) ? 8u : 4u;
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
inline constexpr uint32_t kStackMissElemsCap = 3200u; // 6,400 B on 1T caller stack (keeps caller < 19 KiB << 24 KiB!)

inline uint32_t compute_miss_cache_cap(uint32_t k, bool /*use_u32*/) noexcept {
    return k; // 100% missing-source support caching across ALL K in 2..262,144 (0 extra SipHashes, 0% L99 cliff!)
}

template <typename ColIdx>
WirehairV3Result compile_pc_system(const Wh3PcParams& pm,
                                   const Wh3PrfKeys& keys,
                                   const Wh3KernelTable& kt,
                                   const WirehairV3Exec* opt_exec,
                                   uint32_t eff_u_cap,
                                   const uint32_t* pkt_ids,
                                   uint32_t pkt_count,
                                   Wh3BumpArena* arena,
                                   CompiledSystemT<ColIdx>** out_sys) noexcept {
    auto* sys = arena->alloc<CompiledSystemT<ColIdx>>(1u);
    if (sys == nullptr) return WirehairV3_BufferTooSmall;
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
        return WirehairV3_BufferTooSmall;
    }

    // Allocate tag_coords_3 and R_panels right after compacted precode_cols;
    // keep tag_R in arena (not on stack!) so 1T caller stack stays < 6 KiB << 24 KiB!
    Wh3Tag96* tag_R_tmp = nullptr;
    uint32_t pre_nnz = 0u;
    {
        const size_t mark0 = arena->mark();
        const bool use_u32 = (sizeof(ColIdx) == 4u);
        const size_t scr_need = wh3_build_precode_scratch_bytes(pm, use_u32);
        void* scr          = arena->alloc_bytes(scr_need);
        uint8_t* tc_tmp    = arena->alloc<uint8_t>(3u * n);
        Wh3Tag96* tr_tmp   = arena->alloc<Wh3Tag96>(m3);
        if (scr == nullptr || tc_tmp == nullptr || tr_tmp == nullptr) {
            return WirehairV3_BufferTooSmall;
        }
        bool ok = false;
        if constexpr (sizeof(ColIdx) == 2u) {
            ok = wh3_build_precode_and_tags_u16(
                pm, keys, kt, sys->precode_offsets,
                reinterpret_cast<uint16_t*>(sys->precode_cols), &pre_nnz,
                tc_tmp, tr_tmp, scr, scr_need);
        } else {
            ok = wh3_build_precode_and_tags_u32(
                pm, keys, kt, sys->precode_offsets,
                reinterpret_cast<uint32_t*>(sys->precode_cols), &pre_nnz,
                tc_tmp, tr_tmp, scr, scr_need);
        }
        if (!ok) {
            arena->rewind(mark0);
            return WirehairV3_BufferTooSmall;
        }

        const size_t pre_cnt = (pre_nnz > 0u) ? static_cast<size_t>(pre_nnz) : size_t{1u};
        if (pre_cnt > max_compacted_pre_nnz(pm)) {
            arena->rewind(mark0);
            return WirehairV3_BadSeed;
        }
        sys->precode_cols = static_cast<ColIdx*>(
            std::memmove(sys->precode_cols, sys->precode_cols, pre_cnt * sizeof(ColIdx)));
        arena->rewind(pre_cols_mark + wh3_align_up_64(pre_cnt * sizeof(ColIdx)));

        sys->tag_coords_3 = arena->alloc<uint8_t>(3u * n);
        if (sys->tag_coords_3 == nullptr) return WirehairV3_BufferTooSmall;
        std::memmove(sys->tag_coords_3, tc_tmp, 3u * n);

        // Save tag_R in a compact 64B-aligned temporary slot right above persistent prefix
        // Wait: allocate persistent prefix arrays FIRST, moving tr_tmp cleanly via stack-tiny chunks!
        // Since m3 <= 264 -> m3 * 16 B <= 4,224 B, move tr_tmp after prefix arrays via memmove!
        tag_R_tmp = tr_tmp;
    }

    // Reserve persistent prefix arrays; ensure tag_R_tmp isn't clobbered before copying it past prefix!
    // Check if allocating prefix would overlap tag_R_tmp: copy tag_R_tmp to the END of arena temporarily!
    Wh3Tag96* tag_R_tail = nullptr;
    {
        const size_t tail_bytes = wh3_align_up_64(static_cast<size_t>(m3) * sizeof(Wh3Tag96));
        if (arena->remaining() < tail_bytes) return WirehairV3_BufferTooSmall;
        tag_R_tail = reinterpret_cast<Wh3Tag96*>(arena->base + (arena->cap - tail_bytes));
        std::memmove(tag_R_tail, tag_R_tmp, static_cast<size_t>(m3) * sizeof(Wh3Tag96));
    }

    sys->O               = arena->alloc<ColIdx>(M);
    sys->rx_supp         = arena->alloc<ColIdx>(static_cast<size_t>(pkt_count) * stride);
    sys->compact_dst_off = arena->mark();
    sys->C               = arena->alloc<ColIdx>(n);
    sys->piv_cols        = arena->alloc<uint16_t>(eff_u_cap);
    sys->free_cols       = arena->alloc<uint16_t>(pm.h);
    if (sys->O == nullptr || sys->rx_supp == nullptr || sys->C == nullptr ||
        sys->piv_cols == nullptr || sys->free_cols == nullptr) {
        return WirehairV3_BufferTooSmall;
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
        if (!ok) return WirehairV3_BadSeed;
    }

    // Copy tag_R from arena tail into a clean Phase 1..3 allocation above prefix?
    // Wait: Phase 1 (peeling) rewinds to after_prefix_mark, so keep tag_R at tag_R_tail
    // (temporarily shrinking arena->cap by `tail_bytes` through Phase 3, then restoring arena->cap)!
    const size_t saved_arena_cap = arena->cap;
    const size_t tag_r_tail_bytes = wh3_align_up_64(static_cast<size_t>(m3) * sizeof(Wh3Tag96));
    if (wh3_align_up_64(arena->pos) + tag_r_tail_bytes > arena->cap) {
        return WirehairV3_BufferTooSmall;
    }
    arena->cap -= tag_r_tail_bytes;

    // Phase 1: Flat-CSR + DSU Inactivation Peeling
    const PeelInputT<ColIdx> pin{&pm, sys->rx_supp, pkt_count, sys->precode_offsets, sys->precode_cols};
    uint32_t u = 0u;
    if (!run_inactivation_peel<ColIdx>(pin, sys->C, sys->O, &u, arena)) {
        arena->cap = saved_arena_cap;
        return WirehairV3_BufferTooSmall;
    }

    sys->u = u;
    if (u > eff_u_cap) {
        arena->cap = saved_arena_cap;
        return WirehairV3_NeedMore;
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
            ColIdx* cols_mut     = nullptr;
            uint32_t rlen        = 0u;
            if (row < pkt_count) {
                cols_mut = sys->rx_supp + static_cast<size_t>(row) * stride;
                rlen     = (cols_mut[5] == col_sentinel<ColIdx>()) ? 5u : 6u;
            } else {
                const uint32_t pr  = row - pkt_count;
                const uint32_t beg = sys->precode_offsets[pr];
                const uint32_t end = sys->precode_offsets[pr + 1u];
                cols_mut = sys->precode_cols + beg;
                rlen     = end - beg;
            }
            if (rlen > 0u) {
                const uint32_t last = rlen - 1u;
                for (uint32_t t = 0u; t < last; ++t) {
                    if (cols_mut[t] == piv_col) {
                        const ColIdx tmp = cols_mut[last];
                        cols_mut[last]   = piv_col;
                        cols_mut[t]      = tmp;
                        break;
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

    if (q > 0u && u > 0u) {
        const uint32_t u_words   = (u + 63u) / 64u;
        const uint32_t q_words   = (q + 63u) / 64u;
        const uint32_t row_words = u_words + q_words;
        const uint32_t max_sw    = choose_symbolic_slab_words(pm.n, u_words);

        uint64_t* H_aug = arena->alloc<uint64_t>(static_cast<size_t>(q) * row_words);
        const size_t after_h_mark = arena->mark();
        uint64_t* F_slab = arena->alloc<uint64_t>(static_cast<size_t>(n) * max_sw);
        if (H_aug == nullptr || F_slab == nullptr) {
            arena->rewind(after_prefix_mark);
            arena->cap = saved_arena_cap;
            return WirehairV3_BufferTooSmall;
        }

        std::memset(H_aug, 0, static_cast<size_t>(q) * row_words * sizeof(uint64_t));
        const Wh3SparseStripPlanT<ColIdx> sym_plan = make_strip_plan<ColIdx>(pm, *sys);

        for (uint32_t w0 = 0u; w0 < u_words;) {
            const uint32_t rem = u_words - w0;
            const uint32_t lim = (rem < max_sw) ? rem : max_sw;
            const uint32_t sw  = (lim >= 8u) ? 8u : ((lim >= 4u) ? 4u : ((lim >= 2u) ? 2u : 1u));
            std::memset(F_slab, 0, static_cast<size_t>(n) * sw * sizeof(uint64_t));
            const uint32_t bit_lo = w0 * 64u;
            const uint32_t bit_hi = ((w0 + sw) * 64u < u) ? ((w0 + sw) * 64u) : u;
            for (uint32_t i = bit_lo; i < bit_hi; ++i) {
                const uint32_t col = static_cast<uint32_t>(sys->C[p0 + i]);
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

        const size_t need_64 = wh3_align_up_64(size_t{64u} * row_words * sizeof(uint64_t)) + wh3_align_up_64(u);
        const uint32_t tbl_entries = (arena->remaining() >= need_64) ? 64u : 16u;
        uint64_t* m4ri_tbl = arena->alloc<uint64_t>(static_cast<size_t>(tbl_entries) * row_words);
        uint8_t*  is_piv   = arena->alloc<uint8_t>(u);
        if (m4ri_tbl == nullptr || is_piv == nullptr) {
            arena->rewind(after_prefix_mark);
            arena->cap = saved_arena_cap;
            return WirehairV3_BufferTooSmall;
        }
        std::memset(is_piv, 0, u);
        rank_r = kt.m4ri_rref(H_aug, m4ri_tbl, tbl_entries, is_piv, sys->piv_cols, q, u, row_words);

        free_f = u - rank_r;
        if (free_f > pm.h) {
            arena->rewind(after_prefix_mark);
            arena->cap = saved_arena_cap;
            return WirehairV3_NeedMore;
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
            arena->rewind(after_prefix_mark);
            arena->cap = saved_arena_cap;
            return WirehairV3_BufferTooSmall;
        }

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
            arena->cap = saved_arena_cap;
            return WirehairV3_BufferTooSmall;
        }
        std::memmove(Q_all_panels, Q_tmp, q_panel_words * sizeof(uint64_t));

        sys->Y_panels = arena->alloc<uint64_t>(y_panel_words);
        if (sys->Y_panels == nullptr) {
            arena->cap = saved_arena_cap;
            return WirehairV3_BufferTooSmall;
        }
        std::memmove(sys->Y_panels, Y_tmp, y_panel_words * sizeof(uint64_t));

        sys->Q_top_panels = Q_all_panels;
        sys->Q_bot_panels = Q_all_panels + static_cast<size_t>(r_blk) * q_blk;
    } else {
        if (u > pm.h) {
            arena->cap = saved_arena_cap;
            return WirehairV3_NeedMore;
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
            arena->cap = saved_arena_cap;
            return WirehairV3_BufferTooSmall;
        }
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
        arena->cap = saved_arena_cap;
        return WirehairV3_BufferTooSmall;
    }

    for (uint32_t bj = 0u; bj < m3_blk; ++bj) {
        const uint32_t b_base = bj * 8u;
        const uint32_t b_lim  = (b_base + 8u <= m3) ? 8u : (m3 - b_base);
        uint64_t col_a[6]{};
        uint64_t col_b[6]{};
        for (uint32_t cj = 0u; cj < b_lim; ++cj) {
            const uint64_t wa = tag_R_tail[b_base + cj].a;
            const uint64_t wb = tag_R_tail[b_base + cj].b;
            const uint32_t sh = cj * 8u;
            for (uint32_t b = 0u; b < h_blk; ++b) {
                col_a[b] |= ((wa >> (8u * b)) & 0xFFULL) << sh;
                col_b[b] |= ((wb >> (8u * b)) & 0xFFULL) << sh;
            }
        }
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
            arena->rewind(mark_tt);
            arena->cap = saved_arena_cap;
            return WirehairV3_BufferTooSmall;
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
            uint64_t col_a[6]{};
            uint64_t col_b[6]{};
            for (uint32_t cj = 0u; cj < p_lim; ++cj) {
                const uint64_t wa = TT_piv[p_base + cj].a;
                const uint64_t wb = TT_piv[p_base + cj].b;
                const uint32_t sh = cj * 8u;
                for (uint32_t b = 0u; b < h_blk; ++b) {
                    col_a[b] |= ((wa >> (8u * b)) & 0xFFULL) << sh;
                    col_b[b] |= ((wb >> (8u * b)) & 0xFFULL) << sh;
                }
            }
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
        const uint32_t f_blk = sys->f_blk;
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
        arena->rewind(mark_tt);

        wh3_transpose_64x64(pen_a);
        wh3_transpose_64x64(pen_b);
        for (uint32_t r = 0u; r < pm.h; ++r) {
            sys->orig_A[r] = pen_a[r];
            sys->orig_B[r] = pen_b[r];
        }
    }

    // tag_R_tail is no longer needed — restore full arena->cap!
    arena->cap = saved_arena_cap;

    if (!compile_pencil_schedule(sys->orig_A, sys->orig_B, pm.h, sys->free_f, kt, sys->pencil)) {
        return WirehairV3_NeedMore;
    }
    pack_pencil_gfni_panels(*sys->pencil, sys->orig_A, sys->orig_B, sys->pencil_panels);

    // Step 9: Reindex d_stripe into sequential pivot order [0..p0-1] + build deg-5 pivot tape
    if (pkt_count > 0u) {
        uint32_t* piv_runs_persist = nullptr;
        uint32_t n_piv_pkt = 0u;
        if (stride == 5u) {
            for (uint32_t step = 0u; step < p0; ++step) {
                if (static_cast<uint32_t>(sys->O[step]) < pkt_count) ++n_piv_pkt;
            }
            const uint32_t num_runs = (p0 - n_piv_pkt) + 1u;
            piv_runs_persist = arena->alloc<uint32_t>(num_runs);
            if (piv_runs_persist == nullptr) return WirehairV3_BufferTooSmall;
        }

        const size_t mark_ord = arena->mark();
        ColIdx*  col_to_slot  = arena->alloc<ColIdx>(n);
        uint8_t* tmp_tc       = arena->alloc<uint8_t>(static_cast<size_t>(p0) * 3u);
        if (col_to_slot == nullptr || tmp_tc == nullptr) {
            arena->rewind(mark_ord);
            return WirehairV3_BufferTooSmall;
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

        if (stride == 5u) {
            const size_t cap_elems   = static_cast<size_t>(pkt_count) * 5u;
            ColIdx* tmp_rx           = arena->alloc<ColIdx>(cap_elems);
            if (tmp_rx != nullptr) {
                std::memcpy(tmp_rx, sys->rx_supp, cap_elems * sizeof(ColIdx));
                ColIdx* piv4_base = sys->rx_supp;
                ColIdx* res5_base = piv4_base + static_cast<size_t>(n_piv_pkt) * 4u;
                ColIdx* p4        = piv4_base;
                uint32_t run_idx  = 0u;
                uint32_t cur_run  = 0u;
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
                sys->compact_dst_off = wh3_align_up_64(
                    static_cast<size_t>(reinterpret_cast<uint8_t*>(r5) - arena->base));
            } else {
                for (size_t i = 0u; i < cap_elems; ++i) {
                    sys->rx_supp[i] = col_to_slot[sys->rx_supp[i]];
                }
            }
        } else {
            const size_t cap_elems = static_cast<size_t>(pkt_count) * stride;
            for (size_t i = 0u; i < cap_elems; ++i) {
                const ColIdx c = sys->rx_supp[i];
                if (c != col_sentinel<ColIdx>()) {
                    sys->rx_supp[i] = col_to_slot[c];
                }
            }
        }

        std::memcpy(sys->C, col_to_slot, n * sizeof(ColIdx));
        sys->reindexed_d_stripe = 1u;
        arena->rewind(mark_ord);
    }
    sys->panels_end_off = arena->mark();
    if (sys->piv4_cols != nullptr && pkt_count > 0u) {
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

    sys->C              = nullptr;
    sys->piv_cols       = nullptr;
    sys->free_cols      = nullptr;
    sys->panels_beg_off = sys->compact_dst_off;
    sys->panels_end_off = sys->compact_dst_off + panels_bytes;
    arena->rewind(sys->panels_end_off);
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
    for (uint32_t bi = 0u; bi < out_blocks; ++bi) {
        Wh3U128* dblk = dst + static_cast<size_t>(bi) * 8u;
        if (!accumulate) {
            for (uint32_t ri = 0u; ri < 8u; ++ri) dblk[ri] = Wh3U128::zero();
        }
        const uint64_t* row_mats = gfni_blocks + static_cast<size_t>(bi) * in_blocks;
        for (uint32_t bj = 0u; bj < in_blocks; ++bj) {
            const uint64_t mat = row_mats[bj];
            if (mat == 0ULL) continue;
            const Wh3U128* sblk = src + static_cast<size_t>(bj) * 8u;
            for (uint32_t ri = 0u; ri < 8u; ++ri) {
                uint32_t rmask = static_cast<uint32_t>((mat >> ((7u - ri) * 8u)) & 0xFFu);
                while (rmask != 0u) {
                    const uint32_t cj = wh3_ctz64(rmask);
                    rmask &= (rmask - 1u);
                    dblk[ri] ^= sblk[cj];
                }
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
            const Wh3U128  p_inv     = wh3_tail_inv(Wh3U128::from_u64(poly_bits), tail_bytes);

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

template <typename ColIdx>
bool solve_tail_lane_impl(const Wh3SparseStripPlanT<ColIdx>* plan,
                          const uint8_t* const* input_ptrs,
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
        if (plan->piv4_cols != nullptr) {
            const ColIdx* p4 = plan->piv4_cols;
            uint32_t step = 0u;
            for (uint32_t run = 0u; run < plan->num_piv_runs; ++run) {
                const uint32_t end_step = step + plan->piv_run_lens[run];
                for (; step < end_step; ++step) {
                    const uint32_t dst_slot = reidx ? step : static_cast<uint32_t>(plan->C[step]);
                    const uint32_t row      = static_cast<uint32_t>(plan->O[step]);
                    d_tail[dst_slot] = load_rhs(row) ^ d_tail[p4[0]] ^ d_tail[p4[1]] ^
                                       d_tail[p4[2]] ^ d_tail[p4[3]];
                    p4 += 4u;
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
        const ColIdx* r5 = plan->res5_cols;
        for (uint32_t m_idx = 0u; m_idx < q; ++m_idx) {
            const uint32_t row = static_cast<uint32_t>(plan->O[p0 + m_idx]);
            Wh3U128 acc = load_rhs(row);
            if (r5 != nullptr && row < plan->pkt_count) {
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
            tail_panel_matvec(ab_tail, stage_tail, plan->Q_bot_panels, plan->chk_blk, plan->q_blk, false);
            const size_t chk_rows = static_cast<size_t>(plan->chk_blk) * 8u;
            for (size_t i = 0u; i < chk_rows; ++i) {
                if (!ab_tail[i].is_zero()) return false;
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
                         uint8_t* const* dst_ptrs,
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
        uint8_t* dst = (dst_ptrs != nullptr) ? dst_ptrs[slot] : (dst_base + slot * dst_stride);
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
    if (!is_encoder) {
        // Cap concurrent decoder d_stripe slots at huge K so per-CCD working set fits in 32 MiB L3!
        const uint32_t ccd_cap = (k <= 4096u) ? 64u : ((k <= 32768u) ? 24u : ((k <= 65536u) ? 16u : 8u));
        if (w > ccd_cap) w = ccd_cap;
    } else if (w > 64u) {
        w = 64u;
    }
    return w;
}

struct SolverBudget {
    size_t compile_bytes;        // Phases 0..3 peak (safe during NeedMore)
    size_t persistent_sys_bytes; // CompiledSystemT + prefix + panels (Encoder keeps sys->C)
    size_t compacted_sys_bytes;  // Decoder Phase 4 after compact_decoder_sys_after_c2s
    size_t worker_stage_bytes;   // w_buf + shared_stage + ab_buf (no d_stripe)
    size_t worker_full_bytes;    // d_stripe + w_buf + shared_stage + ab_buf
};

bool compute_solver_budget(const Wh3PcParams& pm,
                           uint32_t max_pkt_count,
                           uint32_t eff_u_cap,
                           bool use_u32,
                           SolverBudget* out) noexcept {
    const size_t idx_sz  = use_u32 ? sizeof(uint32_t) : sizeof(uint16_t);
    const size_t sidx_sz = sizeof(int32_t);
    const size_t n       = pm.n;
    const size_t s       = pm.s;
    const size_t M       = static_cast<size_t>(max_pkt_count) + s;
    const size_t stride  = pm.rule.max_supp_deg;
    const size_t max_pre_nnz  = static_cast<size_t>(pm.c0 + pm.c1) * n;
    const size_t comp_pre_nnz = max_compacted_pre_nnz(pm);
    const size_t e_max        = stride * static_cast<size_t>(max_pkt_count) + comp_pre_nnz;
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

    const size_t rx_supp_full_b = wh3_align_up_64(static_cast<size_t>(max_pkt_count) * stride * idx_sz);
    const size_t rx_supp_comp_b = (stride == 5u)
        ? wh3_align_up_64((4u * static_cast<size_t>(max_pkt_count) + q_max) * idx_sz)
        : rx_supp_full_b;
    const size_t c_piv_b = wh3_align_up_64(n * idx_sz) +
                           wh3_align_up_64(static_cast<size_t>(eff_u_cap) * sizeof(uint16_t)) +
                           wh3_align_up_64(static_cast<size_t>(pm.h) * sizeof(uint16_t));

    const size_t prefix         = prefix_head + rx_supp_full_b + c_piv_b;
    const size_t prefix_compact = prefix_head + rx_supp_comp_b;

    // Phase 0 peak (before O/rx_supp/C are allocated):
    const size_t phase0 = sys_hdr +
                          wh3_align_up_64((s + 1u) * sizeof(uint32_t)) +
                          wh3_align_up_64(max_pre_nnz * idx_sz) +
                          wh3_build_precode_scratch_bytes(pm, use_u32) +
                          wh3_align_up_64(3u * n * sizeof(uint8_t)) +
                          tag_r_tail + 256u;

    // Phase 1 peak (peeling + tag_r_tail):
    size_t peel_scr = 0u;
    peel_scr += wh3_align_up_64((n + 1u) * sizeof(uint32_t)); // col_head
    peel_scr += wh3_align_up_64(n * sizeof(uint16_t));        // orig_col_deg
    peel_scr += wh3_align_up_64(n * sizeof(uint32_t));        // col_cur
    peel_scr += wh3_align_up_64(M * sizeof(uint32_t));        // rs_hot
    peel_scr += wh3_align_up_64(M * idx_sz);                  // deg1_stack
    peel_scr += wh3_align_up_64(n * sidx_sz);                 // dsu_parent
    peel_scr += wh3_align_up_64(n * sizeof(uint8_t));         // col_active
    peel_scr += wh3_align_up_64(n * sidx_sz);                 // dsu_next
    peel_scr += wh3_align_up_64(n * idx_sz);                  // dsu_val
    peel_scr += wh3_align_up_64((e_max > 0u ? e_max : 1u) * idx_sz); // col_rows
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

    // Phase 2 peak (slabbed F_slab + H_aug + M4RI + tag_r_tail):
    const uint32_t u_words = (eff_u_cap + 63u) / 64u;
    const uint32_t q_words = (static_cast<uint32_t>(q_max) + 63u) / 64u;
    const size_t row_words = static_cast<size_t>(u_words) + q_words;
    const uint32_t max_sw  = choose_symbolic_slab_words(pm.n, u_words);
    const size_t h_aug_b   = wh3_align_up_64(q_max * row_words * sizeof(uint64_t));
    const size_t f_slab_b  = wh3_align_up_64(n * max_sw * sizeof(uint64_t));
    const size_t m4ri_b    = wh3_align_up_64(16u * row_words * sizeof(uint64_t)) + wh3_align_up_64(eff_u_cap);
    size_t ph2_sub = f_slab_b;
    if (m4ri_b > ph2_sub) ph2_sub = m4ri_b;
    if (q_pan_b + y_pan_b > ph2_sub) ph2_sub = q_pan_b + y_pan_b;
    const size_t phase2 = prefix + h_aug_b + ph2_sub + tag_r_tail;

    // Phase 3 peak (panels + TT[n] + TT_piv[u_cap] + tag_r_tail) & Step 9 (piv_run_lens + col_to_slot + tmp_tc + tmp_rx):
    const size_t tt_b   = wh3_align_up_64(n * sizeof(Wh3Tag96)) +
                          wh3_align_up_64(static_cast<size_t>(eff_u_cap) * sizeof(Wh3Tag96));
    const size_t phase3 = prefix + panels + tt_b + tag_r_tail;

    const size_t piv_runs_b = wh3_align_up_64((s + 2u) * sizeof(uint32_t));
    const size_t step9_scr  = wh3_align_up_64(n * idx_sz) +
                              wh3_align_up_64(n * 3u) +
                              wh3_align_up_64(static_cast<size_t>(max_pkt_count) * stride * idx_sz);
    const size_t step9_peak = prefix + panels + piv_runs_b + step9_scr;

    size_t comp_peak = phase0;
    if (phase1 > comp_peak) comp_peak = phase1;
    if (phase2 > comp_peak) comp_peak = phase2;
    if (phase3 > comp_peak) comp_peak = phase3;
    if (step9_peak > comp_peak) comp_peak = step9_peak;

    // Worker strip buffers (all 7 kernel TUs use <= (2*pm.h+2)*64 in scratch64!)
    const size_t w_buf_b   = wh3_align_up_64(((q_blk > 1u ? q_blk : 1u)) * 512u);
    const size_t e_buf_b   = w_buf_b;
    const size_t bkt_b     = wh3_align_up_64(m3_blk * 512u);
    const size_t pen_scr_b = wh3_align_up_64((2u * static_cast<size_t>(pm.h) + 2u) * 64u);
    size_t shared_b = e_buf_b;
    if (bkt_b > shared_b)     shared_b = bkt_b;
    if (pen_scr_b > shared_b) shared_b = pen_scr_b;
    const size_t ab_buf_b  = wh3_align_up_64(h2_blk * 512u);
    const size_t d_str_b   = wh3_align_up_64(n * 64u);

    out->compile_bytes        = comp_peak + 512u;
    out->persistent_sys_bytes = prefix + panels + piv_runs_b + 128u;
    out->compacted_sys_bytes  = prefix_compact + panels + piv_runs_b + 128u;
    out->worker_stage_bytes   = w_buf_b + shared_b + ab_buf_b;
    out->worker_full_bytes    = d_str_b + out->worker_stage_bytes;
    return true;
}

// ============================================================================
// Packed 12-Byte Missing-Source Support Cache for Pc32 (100% L99 Caching!)
//   - 5 x 19-bit reindexed column indices (n <= 290,000 < 524,288 = 2^19) = 95 bits <= 96 bits!
// ============================================================================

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
// Worker Strip Contexts (< 1.8 KiB Worker Stack Frames on All 63 Threads!)
// ============================================================================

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
    uint32_t                            num_workers;
    uint8_t*                            worker_ok;
};

template <typename ColIdx>
WH3_NOINLINE void encode_strip_worker(void* raw_ctx, uint32_t worker_idx) noexcept {
    auto* ctx = static_cast<EncodeStripWorkerCtx<ColIdx>*>(raw_ctx);
    const uint32_t s_beg = (ctx->num_strips_64 * worker_idx) / ctx->num_workers;
    const uint32_t s_end = (ctx->num_strips_64 * (worker_idx + 1u)) / ctx->num_workers;
    uint8_t* w_base   = ctx->worker_scratch + static_cast<size_t>(worker_idx) * ctx->scratch_per_worker;
    uint8_t* w_buf    = w_base;
    uint8_t* shared   = w_buf + ctx->w_buf_bytes;
    uint8_t* ab_buf   = shared + ctx->shared_bytes;
    const size_t d_stride = static_cast<size_t>(ctx->n) * 64u;

    for (uint32_t s = s_beg; s < s_end; ++s) {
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
    const uint32_t*       repair_ids;
    uint8_t* const*       repairs_out;
    uint32_t              count;
    uint32_t              num_tasks;
    uint8_t*              task_ok;
};

template <typename ColIdx>
WH3_NOINLINE void emit_batch_range(const Wh3EncoderBase* enc,
                                   const ColIdx* c2s,
                                   const uint32_t* repair_ids,
                                   uint8_t* const* repairs_out,
                                   uint32_t beg,
                                   uint32_t end,
                                   bool* out_ok) noexcept {
    // 100% const-pure on `enc` (TSan-safe concurrent calls!) with <= 1.6 KiB local stack (<< 12 KiB 63T cap).
    // Serpentine (boustrophedon) strip traversal (`21..0`, `0..21`, ...) prevents 32 MiB L3 LRU cyclical-scan
    // thrashing at K = 16,384 (where d_table_64 = 25.5 MiB + batch_buf = 5.8 MiB sits right at the 32 MiB L3 cliff!).
    constexpr uint32_t kMaxSub = 64u;
    ColIdx local_cols[kMaxSub * 6u]; // <= 1,536 B
    uint32_t rej[kMaxSub];           // 256 B

    const Wh3PcParams& pm    = enc->pm;
    const Wh3PrfKeys& keys   = enc->keys;
    const Wh3KernelTable& kt = *enc->kernels;
    const uint32_t deg       = pm.rule.max_supp_deg;
    const size_t d_stride    = static_cast<size_t>(pm.n) * 64u;
    const uint32_t u64_bytes = enc->num_u64_lanes * 8u;
    const uint32_t sub_step  = (pm.n <= 4608u) ? 64u : 32u;
    bool rev_strips          = (enc->num_strips_64 > 1u); // start at s = num_strips_64-1 (MRU-hot from encode_block!)

    for (uint32_t p = beg; p < end; p += sub_step) {
        const uint32_t cnt = (end - p < sub_step) ? (end - p) : sub_step;
        size_t rej_cnt = 0u;
        if constexpr (sizeof(ColIdx) == 2u) {
            kt.sample_pc_support_retry0_u16(
                keys.sup_k0, keys.sup_k1, &pm.rule,
                repair_ids + p, 0u, cnt,
                reinterpret_cast<uint16_t*>(local_cols), rej, &rej_cnt);
        } else {
            kt.sample_pc_support_retry0_u32(
                keys.sup_k0, keys.sup_k1, &pm.rule,
                repair_ids + p, 0u, cnt,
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
                    nullptr, cnt, deg, repairs_out + p, nullptr, 0u, off, sl);
            } else {
                kt.emit_sparse_64_u32(
                    d_stripe, reinterpret_cast<const uint32_t*>(local_cols),
                    nullptr, cnt, deg, repairs_out + p, nullptr, 0u, off, sl);
            }
        }
        rev_strips = !rev_strips;
        if (enc->tail_bytes > 0u) {
            emit_tail_lane_impl<ColIdx>(
                enc->d_tail, local_cols, nullptr, cnt, deg,
                repairs_out + p, nullptr, 0u, u64_bytes, enc->tail_bytes);
        }
    }
    *out_ok = true;
}

template <typename ColIdx>
WH3_NOINLINE void emit_batch_range_1t_wide(const Wh3EncoderBase* enc,
                                           const ColIdx* c2s,
                                           ColIdx* outer_cols,
                                           const uint32_t* repair_ids,
                                           uint8_t* const* repairs_out,
                                           uint32_t count,
                                           bool* out_ok) noexcept {
    // 1T caller-only wide 4,096-packet strip-outer tile using idle top of enc->plan_ws
    // (0 B on caller stack << 24 KiB, +0 B arena RAM, lock-free atomic TSan-safe guard!):
    // Sweeps all 4,096 packets in ONE pass per strip (`99.6%` RFO `_mm_prefetch`), alternating
    // unbroken serpentine strip direction (`21..0`, `0..21`, `21..0`, `0..21`) across chunks!
    constexpr uint32_t kOuter = 4096u;
    constexpr uint32_t kSamp  = 128u;
    uint32_t rej[kSamp];

    const Wh3PcParams& pm    = enc->pm;
    const Wh3PrfKeys& keys   = enc->keys;
    const Wh3KernelTable& kt = *enc->kernels;
    const uint32_t deg       = pm.rule.max_supp_deg;
    const size_t d_stride    = static_cast<size_t>(pm.n) * 64u;
    const uint32_t u64_bytes = enc->num_u64_lanes * 8u;
    const uint32_t rel_id0   = (repair_ids[0] >= enc->K) ? (repair_ids[0] - enc->K) : repair_ids[0];
    bool rev_strips          = (enc->num_strips_64 > 1u) && (((rel_id0 / kOuter) & 1u) == 0u);

    for (uint32_t p0 = 0u; p0 < count; p0 += kOuter) {
        const uint32_t ocnt = (count - p0 < kOuter) ? (count - p0) : kOuter;
        for (uint32_t sp = 0u; sp < ocnt; sp += kSamp) {
            const uint32_t scnt = (ocnt - sp < kSamp) ? (ocnt - sp) : kSamp;
            ColIdx* dst_base = outer_cols + static_cast<size_t>(sp) * deg;
            size_t rej_cnt = 0u;
            if constexpr (sizeof(ColIdx) == 2u) {
                kt.sample_pc_support_retry0_u16(
                    keys.sup_k0, keys.sup_k1, &pm.rule,
                    repair_ids + p0 + sp, 0u, scnt,
                    reinterpret_cast<uint16_t*>(dst_base), rej, &rej_cnt);
            } else {
                kt.sample_pc_support_retry0_u32(
                    keys.sup_k0, keys.sup_k1, &pm.rule,
                    repair_ids + p0 + sp, 0u, scnt,
                    reinterpret_cast<uint32_t*>(dst_base), rej, &rej_cnt);
            }
            for (size_t r = 0u; r < rej_cnt; ++r) {
                const uint32_t b = rej[r];
                ColIdx tmp[6]{};
                uint8_t actual_deg = 0u;
                bool ok = false;
                if constexpr (sizeof(ColIdx) == 2u) {
                    ok = wh3_sample_pc_support_u16(
                        pm, keys, repair_ids[p0 + sp + b], reinterpret_cast<uint16_t*>(tmp), &actual_deg);
                } else {
                    ok = wh3_sample_pc_support_u32(
                        pm, keys, repair_ids[p0 + sp + b], reinterpret_cast<uint32_t*>(tmp), &actual_deg);
                }
                if (!ok) {
                    *out_ok = false;
                    return;
                }
                ColIdx* dst = dst_base + static_cast<size_t>(b) * deg;
                for (uint32_t j = 0u; j < actual_deg; ++j) dst[j] = tmp[j];
                if (deg == 6u && actual_deg == 5u) dst[5] = col_sentinel<ColIdx>();
            }
        }

        if (c2s != nullptr) {
            const size_t total_elems = static_cast<size_t>(ocnt) * deg;
            for (size_t i = 0u; i < total_elems; ++i) outer_cols[i] = c2s[outer_cols[i]];
        }

        for (uint32_t si = 0u; si < enc->num_strips_64; ++si) {
            const uint32_t s = rev_strips ? (enc->num_strips_64 - 1u - si) : si;
            const size_t off = static_cast<size_t>(s) * 64u;
            const size_t rem = static_cast<size_t>(u64_bytes) - off;
            const size_t sl  = (rem < 64u) ? rem : 64u;
            const uint8_t* d_stripe = enc->d_table_64 + static_cast<size_t>(s) * d_stride;
            if constexpr (sizeof(ColIdx) == 2u) {
                kt.emit_sparse_64_u16(
                    d_stripe, reinterpret_cast<const uint16_t*>(outer_cols),
                    nullptr, ocnt, deg, repairs_out + p0, nullptr, 0u, off, sl);
            } else {
                kt.emit_sparse_64_u32(
                    d_stripe, reinterpret_cast<const uint32_t*>(outer_cols),
                    nullptr, ocnt, deg, repairs_out + p0, nullptr, 0u, off, sl);
            }
        }
        rev_strips = !rev_strips;
        if (enc->tail_bytes > 0u) {
            emit_tail_lane_impl<ColIdx>(
                enc->d_tail, outer_cols, nullptr, ocnt, deg,
                repairs_out + p0, nullptr, 0u, u64_bytes, enc->tail_bytes);
        }
    }
    *out_ok = true;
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
    const uint16_t*                     miss_cols_u16_lo;
    const uint16_t*                     miss_cols_u16_hi;
    uint8_t* const*                     miss_ptrs;
    uint32_t                            miss_u16_lo_cnt;
    const PackedEmit5*                  miss_packed_u32;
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
    uint8_t*                            worker_ok;
};

template <typename ColIdx>
bool emit_missing_blocks_for_lane(const Wh3PcParams& pm,
                                  const Wh3PrfKeys& keys,
                                  const Wh3KernelTable& kt,
                                  const ColIdx* c2s,
                                  const uint64_t* sys_received_bits,
                                  uint32_t k,
                                  uint32_t cached_miss,
                                  const uint16_t* miss_cols_u16_lo,
                                  const uint16_t* miss_cols_u16_hi,
                                  uint8_t* const* miss_ptrs,
                                  uint32_t miss_u16_lo_cnt,
                                  const PackedEmit5* miss_packed_u32,
                                  const uint8_t* d_stripe,
                                  const Wh3U128* d_tail,
                                  uint8_t* output_blocks,
                                  size_t block_bytes,
                                  size_t off,
                                  size_t sl_or_tail,
                                  bool is_tail) noexcept {
    const uint32_t deg = pm.rule.max_supp_deg;
    if constexpr (sizeof(ColIdx) == 2u) {
        if (miss_ptrs != nullptr && miss_u16_lo_cnt == 0u) {
            if (is_tail) {
                emit_tail_lane_impl<ColIdx>(
                    d_tail, reinterpret_cast<const ColIdx*>(miss_cols_u16_hi),
                    nullptr, cached_miss, deg, miss_ptrs, nullptr, 0u,
                    off, static_cast<uint32_t>(sl_or_tail));
            } else {
                kt.emit_sparse_64_u16(
                    d_stripe, miss_cols_u16_hi, nullptr, cached_miss, deg,
                    miss_ptrs, nullptr, 0u, off, sl_or_tail);
            }
            return true;
        }
    }

    constexpr uint32_t kEmitChunk = 128u;
    ColIdx   chunk_cols[kEmitChunk * 6u];
    uint32_t chunk_dst[kEmitChunk + 32u];
    uint8_t* chunk_ptrs[kEmitChunk];

    auto flush_emit_at = [&](const ColIdx* cols_ptr, const uint32_t* dst_ptr, uint32_t cnt) noexcept {
        if (is_tail) {
            emit_tail_lane_impl<ColIdx>(
                d_tail, cols_ptr, dst_ptr, cnt, deg,
                nullptr, output_blocks, block_bytes, off, static_cast<uint32_t>(sl_or_tail));
            return;
        }
        for (uint32_t j = 0u; j < cnt; ++j) {
            chunk_ptrs[j] = output_blocks + static_cast<size_t>(dst_ptr[j]) * block_bytes;
        }
        if constexpr (sizeof(ColIdx) == 2u) {
            kt.emit_sparse_64_u16(
                d_stripe, reinterpret_cast<const uint16_t*>(cols_ptr), nullptr, cnt, deg,
                chunk_ptrs, nullptr, 0u, off, sl_or_tail);
        } else {
            kt.emit_sparse_64_u32(
                d_stripe, reinterpret_cast<const uint32_t*>(cols_ptr), nullptr, cnt, deg,
                chunk_ptrs, nullptr, 0u, off, sl_or_tail);
        }
    };

    auto flush_cached_span = [&](uint32_t base_m, const uint32_t* dst_ptr, uint32_t cnt) noexcept {
        if (cnt == 0u) return;
        if constexpr (sizeof(ColIdx) == 2u) {
            if (base_m < miss_u16_lo_cnt) {
                if (base_m + cnt <= miss_u16_lo_cnt) {
                    flush_emit_at(
                        reinterpret_cast<const ColIdx*>(miss_cols_u16_lo + static_cast<size_t>(base_m) * deg),
                        dst_ptr, cnt);
                } else {
                    const uint32_t lo_take = miss_u16_lo_cnt - base_m;
                    flush_emit_at(
                        reinterpret_cast<const ColIdx*>(miss_cols_u16_lo + static_cast<size_t>(base_m) * deg),
                        dst_ptr, lo_take);
                    flush_emit_at(
                        reinterpret_cast<const ColIdx*>(miss_cols_u16_hi),
                        dst_ptr + lo_take, cnt - lo_take);
                }
            } else {
                flush_emit_at(
                    reinterpret_cast<const ColIdx*>(miss_cols_u16_hi + static_cast<size_t>(base_m - miss_u16_lo_cnt) * deg),
                    dst_ptr, cnt);
            }
        } else {
            for (uint32_t i = 0u; i < cnt; ++i) {
                unpack_emit5(miss_packed_u32[base_m + i], reinterpret_cast<uint32_t*>(chunk_cols) + i * 5u);
            }
            flush_emit_at(chunk_cols, dst_ptr, cnt);
        }
    };

    // Fast branchless 32-bit predicated missing-ID scan when 100% of missing blocks are cached
    // (eliminates ~180,000+ coin-flip branch mispredictions across 22 strips at L50!):
    uint32_t sub_n       = 0u;
    uint32_t cached_base = 0u;
    const uint32_t full_hwords = k >> 5u;
    for (uint32_t hw = 0u; hw < full_hwords; ++hw) {
        const uint64_t w64 = sys_received_bits[hw >> 1u];
        const uint32_t m32 = ~static_cast<uint32_t>(w64 >> ((hw & 1u) * 32u));
        if (m32 == 0u) continue;
        const uint32_t base_id = hw * 32u;
        for (uint32_t b = 0u; b < 32u; ++b) {
            chunk_dst[sub_n] = base_id + b;
            sub_n += (m32 >> b) & 1u;
        }
        if (sub_n >= kEmitChunk) {
            if (cached_base + kEmitChunk <= cached_miss) {
                flush_cached_span(cached_base, chunk_dst, kEmitChunk);
            } else {
                // Defensive uncached fallback (never reached since miss_cap == k)
                (void)keys; (void)c2s;
                return false;
            }
            const uint32_t rem = sub_n - kEmitChunk;
            for (uint32_t i = 0u; i < rem; ++i) chunk_dst[i] = chunk_dst[kEmitChunk + i];
            cached_base += kEmitChunk;
            sub_n = rem;
        }
    }
    for (uint32_t sys_id = full_hwords * 32u; sys_id < k; ++sys_id) {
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
WH3_NOINLINE void decode_strip_worker(void* raw_ctx, uint32_t worker_idx) noexcept {
    auto* ctx = static_cast<DecodeStripWorkerCtx<ColIdx>*>(raw_ctx);
    const uint32_t s_beg = (ctx->num_strips_64 * worker_idx) / ctx->num_workers;
    const uint32_t s_end = (ctx->num_strips_64 * (worker_idx + 1u)) / ctx->num_workers;

    uint8_t* base     = ctx->worker_full_base + static_cast<size_t>(worker_idx) * ctx->worker_full_stride;
    uint8_t* d_stripe = base;
    uint8_t* w_buf    = d_stripe + ctx->d_stripe_bytes;
    uint8_t* shared   = w_buf + ctx->w_buf_bytes;
    uint8_t* ab_buf   = shared + ctx->shared_bytes;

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
                    ctx->miss_cols_u16_lo, ctx->miss_cols_u16_hi, ctx->miss_ptrs, ctx->miss_u16_lo_cnt,
                    ctx->miss_packed_u32,
                    d_stripe, nullptr, ctx->output_blocks, ctx->block_bytes,
                    off, sl, false)) {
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

template <typename ColIdx>
WirehairV3Result pc_encoder_compile_plan_impl(Wh3EncoderBase* enc) noexcept {
    Wh3BumpArena arena;
    arena.init(enc->plan_ws, enc->plan_ws_bytes);
    CompiledSystemT<ColIdx>* sys = nullptr;
    const WirehairV3Result rc = compile_pc_system<ColIdx>(
        enc->pm, enc->keys, *enc->kernels, &enc->exec,
        enc->pm.default_ucap, nullptr, enc->K, &arena, &sys);
    if (rc != WirehairV3_Success) {
        return (rc == WirehairV3_NeedMore) ? WirehairV3_BadSeed : rc;
    }
    enc->compiled_plan = sys;
    return WirehairV3_Success;
}

template <typename ColIdx>
WirehairV3Result pc_encoder_encode_impl(Wh3EncoderBase* enc) noexcept {
    if (enc->compiled_plan == nullptr) return WirehairV3_NotReady;
    const auto* sys = static_cast<const CompiledSystemT<ColIdx>*>(enc->compiled_plan);
    const Wh3PcParams& pm = enc->pm;

    if (enc->final_block_bytes < enc->block_bytes) {
        const uint8_t* last_src = enc->borrowed_msg +
                                  static_cast<size_t>(enc->K - 1u) * enc->block_bytes;
        std::memcpy(enc->padded_last_blk, last_src, enc->final_block_bytes);
        std::memset(enc->padded_last_blk + enc->final_block_bytes, 0,
                    enc->block_bytes - enc->final_block_bytes);
    }

    // Build transient src_ptrs[K] at the top end of plan_ws (in sequential peeling order when pkt_row_perm != nullptr!)
    const size_t ptrs_bytes = wh3_align_up_64(static_cast<size_t>(enc->K) * sizeof(const uint8_t*));
    if (ptrs_bytes > enc->plan_ws_bytes) {
        return WirehairV3_BufferTooSmall;
    }
    auto** src_ptrs = reinterpret_cast<const uint8_t**>(enc->plan_ws + (enc->plan_ws_bytes - ptrs_bytes));
    const uint8_t* last_blk_ptr = (enc->final_block_bytes < enc->block_bytes)
        ? enc->padded_last_blk
        : (enc->borrowed_msg + static_cast<size_t>(enc->K - 1u) * enc->block_bytes);
    {
        const uint32_t nw = (enc->exec.parallel_for != nullptr && enc->max_strip_workers > 1u)
            ? enc->max_strip_workers
            : 1u;
        const bool use_staged_1t =
            (nw == 1u) && (sys->pkt_row_perm != nullptr) && (enc->num_strips_64 >= 4u) && (enc->K >= 2048u);
        if (!use_staged_1t) {
            if (sys->pkt_row_perm != nullptr) {
                const ColIdx* perm = sys->pkt_row_perm;
                const uint32_t km1 = enc->K - 1u;
                for (uint32_t i = 0u; i < enc->K; ++i) {
                    const uint32_t orig_r = static_cast<uint32_t>(perm[i]);
                    src_ptrs[i] = (orig_r == km1)
                        ? last_blk_ptr
                        : (enc->borrowed_msg + static_cast<size_t>(orig_r) * enc->block_bytes);
                }
            } else {
                for (uint32_t i = 0u; i + 1u < enc->K; ++i) {
                    src_ptrs[i] = enc->borrowed_msg + static_cast<size_t>(i) * enc->block_bytes;
                }
                src_ptrs[enc->K - 1u] = last_blk_ptr;
            }
        }
    }

    const Wh3SparseStripPlanT<ColIdx> sp = make_strip_plan<ColIdx>(pm, *sys);
    const size_t q_blk    = (sys->q_blk > 1u) ? sys->q_blk : 1u;
    const size_t w_buf_b  = wh3_align_up_64(q_blk * 512u);
    const size_t bkt_b    = wh3_align_up_64(static_cast<size_t>(sys->m3_blk) * 512u);
    const size_t pen_b    = wh3_align_up_64((2u * static_cast<size_t>(pm.h) + 2u) * 64u);
    size_t shared_b = w_buf_b;
    if (bkt_b > shared_b) shared_b = bkt_b;
    if (pen_b > shared_b) shared_b = pen_b;

    if (enc->num_strips_64 > 0u) {
        const uint32_t nw = enc->max_strip_workers;
        if (nw > 1u && enc->exec.parallel_for != nullptr) {
            uint8_t worker_ok[64]{};
            EncodeStripWorkerCtx<ColIdx> ctx{
                enc->kernels, &sp, src_ptrs, enc->d_table_64,
                enc->exec_scratch, enc->exec_scratch_per_worker,
                w_buf_b, shared_b, pm.n, enc->num_strips_64,
                enc->num_u64_lanes * 8u, nw, worker_ok
            };
            enc->exec.parallel_for(enc->exec.exec_ctx, nw, &encode_strip_worker<ColIdx>, &ctx);
            for (uint32_t w = 0u; w < nw; ++w) {
                if (worker_ok[w] == 0u) return WirehairV3_BadSeed;
            }
        } else if (sys->pkt_row_perm != nullptr && enc->num_strips_64 >= 4u && enc->K >= 2048u) {
            // 1T Multi-Strip Contiguous Staging inside unwritten tail strips of d_table_64 (+0 B RAM!):
            // Collapses 44 random 5,632-page DTLB passes over borrowed_msg into 5 sequential-burst
            // non-temporal gathers, while feeding solve_strip_64 a 1.0 MiB contiguous unit-stride L2 stream!
            const ColIdx*  perm     = sys->pkt_row_perm;
            const uint32_t K        = enc->K;
            const uint32_t km1      = K - 1u;
            const size_t   S        = enc->block_bytes;
            const uint8_t* msg      = enc->borrowed_msg;
            const uint32_t n_strips = enc->num_strips_64;
            const size_t   d_stride = static_cast<size_t>(pm.n) * 64u;
            uint8_t* w_buf          = enc->exec_scratch;
            uint8_t* shared         = w_buf + w_buf_b;
            uint8_t* ab_buf         = shared + shared_b;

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

            uint32_t s = 0u;
            while (s + 1u < n_strips) {
                const uint32_t rem_s = n_strips - s;
                const uint32_t G = (rem_s >= 16u) ? 8u : ((rem_s >= 8u) ? 4u : ((rem_s >= 4u) ? 2u : 1u));
                uint8_t* stage_base = enc->d_table_64 + static_cast<size_t>(n_strips - G) * d_stride;
                const size_t src_off0 = static_cast<size_t>(s) * 64u;
                for (uint32_t i = 0u; i < K; ++i) {
                    src_ptrs[i] = stage_base + static_cast<size_t>(i) * 64u;
                }
                for (uint32_t i = 0u; i < K; ++i) {
#if defined(__GNUC__) || defined(__clang__)
                    if (i + 12u < K) {
                        const uint32_t pfr = static_cast<uint32_t>(perm[i + 12u]);
                        const uint8_t* pfp = (pfr == km1) ? last_blk_ptr : (msg + static_cast<size_t>(pfr) * S);
                        __builtin_prefetch(pfp + src_off0, 0, 0);
                        if (G > 4u) __builtin_prefetch(pfp + src_off0 + 256u, 0, 0);
                    }
#endif
                    const uint32_t r  = static_cast<uint32_t>(perm[i]);
                    const uint8_t* sp_src = (r == km1) ? last_blk_ptr : (msg + static_cast<size_t>(r) * S + src_off0);
                    if (r == km1) sp_src += src_off0;
                    uint8_t* dst0 = stage_base + static_cast<size_t>(i) * 64u;
                    for (uint32_t g = 0u; g < G; ++g) {
                        std::memcpy(dst0 + static_cast<size_t>(g) * d_stride, sp_src + static_cast<size_t>(g) * 64u, 64u);
                    }
                }
                for (uint32_t g = 0u; g < G; ++g) {
                    if (!run_one_strip(s + g, static_cast<size_t>(g) * d_stride, 64u)) {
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
                enc->num_u64_lanes * 8u, 1u, worker_ok
            };
            encode_strip_worker<ColIdx>(&ctx, 0u);
            if (worker_ok[0] == 0u) return WirehairV3_BadSeed;
        }
    }

    if (enc->tail_bytes > 0u) {
        auto* w_tail     = reinterpret_cast<Wh3U128*>(enc->exec_scratch);
        auto* stage_tail = reinterpret_cast<Wh3U128*>(enc->exec_scratch + w_buf_b);
        auto* ab_tail    = reinterpret_cast<Wh3U128*>(enc->exec_scratch + w_buf_b + shared_b);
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

template <typename ColIdx>
WirehairV3Result pc_encoder_emit_single_impl(const Wh3EncoderBase* enc,
                                             uint32_t packet_id,
                                             uint8_t* out,
                                             uint32_t out_bytes) noexcept {
    const auto* sys = static_cast<const CompiledSystemT<ColIdx>*>(enc->compiled_plan);
    const Wh3PcParams& pm    = enc->pm;
    const Wh3KernelTable& kt = *enc->kernels;
    const uint32_t deg       = pm.rule.max_supp_deg;

    ColIdx cols[6]{};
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

    const size_t d_stride    = static_cast<size_t>(pm.n) * 64u;
    const uint32_t u64_bytes = enc->num_u64_lanes * 8u;

    // Fast direct row XOR when num_strips_64 == 1; full strip emitter otherwise!
    if (enc->num_strips_64 == 1u) {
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
            uint8_t* dst_ptr = out;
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
            uint8_t* dst_ptr = out;
            emit_tail_lane_impl<ColIdx>(
                enc->d_tail, cols, nullptr, 1u, deg, &dst_ptr, nullptr, 0u, u64_bytes, enc->tail_bytes);
        } else {
            uint8_t tmp_tail[16]{};
            uint8_t* dst_ptr = tmp_tail;
            emit_tail_lane_impl<ColIdx>(
                enc->d_tail, cols, nullptr, 1u, deg, &dst_ptr, nullptr, 0u, 0u, enc->tail_bytes);
            std::memcpy(out + u64_bytes, tmp_tail, want_tail);
        }
    }
    return WirehairV3_Success;
}

template <typename ColIdx>
WirehairV3Result pc_encoder_emit_batch_impl(const Wh3EncoderBase* enc,
                                            const uint32_t* repair_ids,
                                            void* const* repairs_out,
                                            uint32_t count) noexcept {
    if (count == 0u) return WirehairV3_Success;
    const auto* sys   = static_cast<const CompiledSystemT<ColIdx>*>(enc->compiled_plan);
    const ColIdx* c2s = (sys->reindexed_d_stripe != 0u) ? sys->C : nullptr;
    auto* const* out_ptrs = reinterpret_cast<uint8_t* const*>(repairs_out);

    if (enc->exec.parallel_for != nullptr && enc->exec.max_workers > 1u && count >= 32u) {
        uint32_t nt = enc->exec.max_workers;
        if (nt > 64u) nt = 64u;
        const uint32_t max_t = (count + 15u) / 16u;
        if (nt > max_t) nt = max_t;
        if (nt > 1u) {
            uint8_t task_ok[64]{};
            EmitBatchWorkerCtx<ColIdx> ctx{enc, c2s, repair_ids, out_ptrs, count, nt, task_ok};
            enc->exec.parallel_for(enc->exec.exec_ctx, nt, &emit_batch_worker<ColIdx>, &ctx);
            for (uint32_t t = 0u; t < nt; ++t) {
                if (task_ok[t] == 0u) return WirehairV3_BadSeed;
            }
            return WirehairV3_Success;
        }
    }

    bool ok = true;
    constexpr size_t kWideBytes = wh3_align_up_64(size_t{4096u} * 5u * sizeof(ColIdx));
    if (count > 64u && enc->pm.n > 4608u && enc->pm.rule.max_supp_deg == 5u &&
        sys->sys_end_off <= enc->plan_ws_bytes && (enc->plan_ws_bytes - sys->sys_end_off) >= kWideBytes) {
        bool claimed = false;
#if (defined(__GNUC__) || defined(__clang__)) && !defined(__ARM_FEATURE_ATOMICS)
        uint32_t expected = 0u;
        claimed = __atomic_compare_exchange_n(
            &enc->emit_scratch_claim, &expected, 1u, false, __ATOMIC_ACQUIRE, __ATOMIC_RELAXED);
#endif
        if (claimed) {
            auto* wide_cols = reinterpret_cast<ColIdx*>(enc->plan_ws + (enc->plan_ws_bytes - kWideBytes));
            emit_batch_range_1t_wide<ColIdx>(enc, c2s, wide_cols, repair_ids, out_ptrs, count, &ok);
#if (defined(__GNUC__) || defined(__clang__)) && !defined(__ARM_FEATURE_ATOMICS)
            __atomic_store_n(&enc->emit_scratch_claim, 0u, __ATOMIC_RELEASE);
#endif
            return ok ? WirehairV3_Success : WirehairV3_BadSeed;
        }
    }
    emit_batch_range<ColIdx>(enc, c2s, repair_ids, out_ptrs, 0u, count, &ok);
    return ok ? WirehairV3_Success : WirehairV3_BadSeed;
}

template <typename ColIdx>
WH3_NOINLINE WirehairV3Result run_decoder_phase4_core(Wh3DecoderBase* dec,
                                                      CompiledSystemT<ColIdx>* sys,
                                                      const uint8_t** opt_stack_ptrs,
                                                      uint16_t* opt_stack_miss_u16,
                                                      uint32_t stack_miss_pkts_cap,
                                                      Wh3BumpArena* arena) noexcept {
    const Wh3PcParams& pm    = dec->pm;
    const Wh3KernelTable& kt = *dec->kernels;
    const uint32_t miss_cnt  = dec->K - dec->sys_received_count;
    const uint32_t deg       = pm.rule.max_supp_deg;
    const ColIdx*  c2s       = (sys->reindexed_d_stripe != 0u) ? sys->C : nullptr;

    const uint32_t miss_cap    = compute_miss_cache_cap(dec->K, sizeof(ColIdx) == 4u);
    const uint32_t cached_miss = (miss_cnt < miss_cap) ? miss_cnt : miss_cap;
    uint16_t*      miss_cols_u16_lo = opt_stack_miss_u16;
    uint16_t*      miss_cols_u16_hi = nullptr;
    uint8_t**      miss_ptrs        = nullptr;
    uint32_t       miss_u16_lo_cnt  = 0u;
    PackedEmit5*   miss_packed_u32  = nullptr;

    // 1. Sample & remap 100% of missing systematic supports (pinning arena portion at top of exec_ws!)
    if (cached_miss > 0u) {
        uint32_t id_chunk[160]; // 128 + 32 headroom for branchless 32-bit predicated extraction!
        if constexpr (sizeof(ColIdx) == 2u) {
            miss_u16_lo_cnt = (opt_stack_miss_u16 != nullptr && cached_miss > stack_miss_pkts_cap)
                ? stack_miss_pkts_cap
                : ((opt_stack_miss_u16 != nullptr) ? cached_miss : 0u);
            const uint32_t hi_cnt = cached_miss - miss_u16_lo_cnt;
            if (hi_cnt > 0u) {
                const size_t hi_bytes = wh3_align_up_64(static_cast<size_t>(hi_cnt) * deg * sizeof(uint16_t));
                if (arena->remaining() < hi_bytes) return WirehairV3_BufferTooSmall;
                arena->cap -= hi_bytes;
                miss_cols_u16_hi = reinterpret_cast<uint16_t*>(arena->base + arena->cap);
            }
            if (dec->K > 4096u && miss_u16_lo_cnt == 0u) {
                const size_t ptrs_bytes = wh3_align_up_64(static_cast<size_t>(cached_miss) * sizeof(uint8_t*));
                if (arena->remaining() < ptrs_bytes) return WirehairV3_BufferTooSmall;
                arena->cap -= ptrs_bytes;
                miss_ptrs = reinterpret_cast<uint8_t**>(arena->base + arena->cap);
            }

            auto remap_u16_span = [&](uint16_t* ptr, uint32_t cnt) noexcept {
                if (c2s == nullptr || cnt == 0u) return;
                const uint16_t* c2s16 = reinterpret_cast<const uint16_t*>(c2s);
                const size_t total = static_cast<size_t>(cnt) * deg;
                if (deg == 5u) {
                    for (size_t i = 0u; i < total; ++i) ptr[i] = c2s16[ptr[i]];
                } else {
                    for (size_t i = 0u; i < total; ++i) {
                        const uint16_t c = ptr[i];
                        if (c != 0xFFFFu) ptr[i] = c2s16[c];
                    }
                }
            };

            // Fast 1-shot precomputed miss_ptrs path for 4,097 <= K <= 60,000 (forward ascending page order
            // for hardware L2 stream prefetcher + 12-packet-ahead RFO _mm_prefetch + L1D-tiled c2s remap!)
            bool sampled = false;
            bool already_remapped_hi = false;
            if (miss_ptrs != nullptr) {
                auto* tmp_ids = reinterpret_cast<uint32_t*>(miss_ptrs);
                uint32_t w = 0u;
                const uint32_t full_hw = dec->K >> 5u;
                for (uint32_t hw = 0u; hw < full_hw; ++hw) {
                    const uint64_t w64 = dec->sys_received_bits[hw >> 1u];
                    const uint32_t m32 = ~static_cast<uint32_t>(w64 >> ((hw & 1u) * 32u));
                    if (m32 == 0u) continue;
                    const uint32_t base_id = hw * 32u;
                    if (w + 32u <= cached_miss) {
                        for (uint32_t b = 0u; b < 32u; ++b) {
                            tmp_ids[w] = base_id + b;
                            w += (m32 >> b) & 1u;
                        }
                    } else {
                        for (uint32_t b = 0u; b < 32u && w < cached_miss; ++b) {
                            if (((m32 >> b) & 1u) != 0u) tmp_ids[w++] = base_id + b;
                        }
                    }
                }
                for (uint32_t id = full_hw * 32u; id < dec->K && w < cached_miss; ++id) {
                    if (((dec->sys_received_bits[id >> 6u] >> (id & 63u)) & 1ULL) == 0ULL) {
                        tmp_ids[w++] = id;
                    }
                }
                if (dec->exec.parallel_for != nullptr && dec->exec.max_workers > 1u && hi_cnt >= 512u) {
                    if (!wh3_sample_pc_support_batch_u16(
                            pm, dec->keys, kt, &dec->exec, tmp_ids, 0u, hi_cnt, miss_cols_u16_hi)) {
                        return WirehairV3_BadSeed;
                    }
                } else {
                    constexpr uint32_t kTile = 256u;
                    for (uint32_t base = 0u; base < hi_cnt; base += kTile) {
                        const uint32_t cnt = (hi_cnt - base < kTile) ? (hi_cnt - base) : kTile;
                        uint16_t* tile_dst = miss_cols_u16_hi + static_cast<size_t>(base) * deg;
                        if (!wh3_sample_pc_support_batch_u16(
                                pm, dec->keys, kt, nullptr, tmp_ids + base, 0u, cnt, tile_dst)) {
                            return WirehairV3_BadSeed;
                        }
                        remap_u16_span(tile_dst, cnt);
                    }
                    already_remapped_hi = true;
                }
                for (uint32_t j = hi_cnt; j-- > 0u;) {
                    uint32_t mid = 0u;
                    std::memcpy(&mid,
                                reinterpret_cast<const uint8_t*>(tmp_ids) + static_cast<size_t>(j) * sizeof(uint32_t),
                                sizeof(uint32_t));
                    uint8_t* p = dec->output_blocks + static_cast<size_t>(mid) * dec->block_bytes;
                    std::memcpy(reinterpret_cast<uint8_t*>(miss_ptrs) + static_cast<size_t>(j) * sizeof(uint8_t*),
                                &p,
                                sizeof(uint8_t*));
                }
                sampled = true;
            }

            if (!sampled) {
                uint32_t m_written = 0u;
                uint32_t c_len     = 0u;
                auto flush_u16_ids = [&](uint32_t n_ids) noexcept -> bool {
                    uint32_t pos = 0u;
                    while (pos < n_ids) {
                        const uint32_t cur = m_written + pos;
                        if (cur < miss_u16_lo_cnt) {
                            const uint32_t take = (n_ids - pos < miss_u16_lo_cnt - cur)
                                ? (n_ids - pos)
                                : (miss_u16_lo_cnt - cur);
                            if (!wh3_sample_pc_support_batch_u16(
                                    pm, dec->keys, kt, nullptr, id_chunk + pos, 0u, take,
                                    miss_cols_u16_lo + static_cast<size_t>(cur) * deg)) {
                                return false;
                            }
                            pos += take;
                        } else {
                            const uint32_t take = n_ids - pos;
                            if (!wh3_sample_pc_support_batch_u16(
                                    pm, dec->keys, kt, nullptr, id_chunk + pos, 0u, take,
                                    miss_cols_u16_hi + static_cast<size_t>(cur - miss_u16_lo_cnt) * deg)) {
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
                    for (uint32_t b = 0u; b < 32u; ++b) {
                        id_chunk[c_len] = base_id + b;
                        c_len += (m32 >> b) & 1u;
                    }
                    if (c_len >= 128u) {
                        if (!flush_u16_ids(128u)) return WirehairV3_BadSeed;
                        const uint32_t rem = c_len - 128u;
                        for (uint32_t i = 0u; i < rem; ++i) id_chunk[i] = id_chunk[128u + i];
                        c_len = rem;
                    }
                }
                for (uint32_t id = full_hw * 32u; id < dec->K && m_written + c_len < cached_miss; ++id) {
                    if (((dec->sys_received_bits[id >> 6u] >> (id & 63u)) & 1ULL) != 0ULL) continue;
                    id_chunk[c_len++] = id;
                    if (c_len == 128u) {
                        if (!flush_u16_ids(128u)) return WirehairV3_BadSeed;
                        c_len = 0u;
                    }
                }
                if (c_len > 0u) {
                    const uint32_t take = (m_written + c_len > cached_miss) ? (cached_miss - m_written) : c_len;
                    if (!flush_u16_ids(take)) return WirehairV3_BadSeed;
                }
            }
            remap_u16_span(miss_cols_u16_lo, miss_u16_lo_cnt);
            if (!already_remapped_hi) {
                remap_u16_span(miss_cols_u16_hi, hi_cnt);
            }
        } else {
            const size_t pk_bytes = wh3_align_up_64(static_cast<size_t>(cached_miss) * sizeof(PackedEmit5));
            if (arena->remaining() < pk_bytes) return WirehairV3_BufferTooSmall;
            arena->cap -= pk_bytes;
            miss_packed_u32 = reinterpret_cast<PackedEmit5*>(arena->base + arena->cap);

            const uint32_t* c2s32 = reinterpret_cast<const uint32_t*>(c2s);
            bool sampled = false;
            if (dec->exec.parallel_for != nullptr && dec->exec.max_workers > 1u && cached_miss >= 512u) {
                const size_t tmp_mark = arena->mark();
                uint32_t* tmp_ids  = arena->alloc<uint32_t>(cached_miss);
                uint32_t* tmp_supp = arena->alloc<uint32_t>(static_cast<size_t>(cached_miss) * 5u);
                if (tmp_ids != nullptr && tmp_supp != nullptr) {
                    uint32_t w = 0u;
                    for (uint32_t id = 0u; id < dec->K && w < cached_miss; ++id) {
                        if (((dec->sys_received_bits[id >> 6u] >> (id & 63u)) & 1ULL) == 0ULL) {
                            tmp_ids[w++] = id;
                        }
                    }
                    const bool ok = wh3_sample_pc_support_batch_u32(
                        pm, dec->keys, kt, &dec->exec, tmp_ids, 0u, cached_miss, tmp_supp);
                    if (ok) {
                        for (uint32_t j = 0u; j < cached_miss; ++j) {
                            const uint32_t* s5 = tmp_supp + static_cast<size_t>(j) * 5u;
                            if (c2s32 != nullptr) {
                                pack_emit5(c2s32[s5[0]], c2s32[s5[1]], c2s32[s5[2]], c2s32[s5[3]], c2s32[s5[4]],
                                           &miss_packed_u32[j]);
                            } else {
                                pack_emit5(s5[0], s5[1], s5[2], s5[3], s5[4], &miss_packed_u32[j]);
                            }
                        }
                    }
                    arena->rewind(tmp_mark);
                    if (!ok) return WirehairV3_BadSeed;
                    sampled = true;
                } else {
                    arena->rewind(tmp_mark);
                }
            }

            if (!sampled) {
                uint32_t supp_chunk[128u * 5u];
                uint32_t m_written = 0u;
                uint32_t c_len     = 0u;
                const uint32_t full_hw = dec->K >> 5u;
                for (uint32_t hw = 0u; hw < full_hw && m_written + c_len < cached_miss; ++hw) {
                    const uint64_t w64 = dec->sys_received_bits[hw >> 1u];
                    const uint32_t m32 = ~static_cast<uint32_t>(w64 >> ((hw & 1u) * 32u));
                    if (m32 == 0u) continue;
                    const uint32_t base_id = hw * 32u;
                    for (uint32_t b = 0u; b < 32u; ++b) {
                        id_chunk[c_len] = base_id + b;
                        c_len += (m32 >> b) & 1u;
                    }
                    if (c_len >= 128u) {
                        if (!wh3_sample_pc_support_batch_u32(
                                pm, dec->keys, kt, nullptr, id_chunk, 0u, 128u, supp_chunk)) {
                            return WirehairV3_BadSeed;
                        }
                        for (uint32_t j = 0u; j < 128u; ++j) {
                            const uint32_t* s5 = supp_chunk + j * 5u;
                            if (c2s32 != nullptr) {
                                pack_emit5(c2s32[s5[0]], c2s32[s5[1]], c2s32[s5[2]], c2s32[s5[3]], c2s32[s5[4]],
                                           &miss_packed_u32[m_written++]);
                            } else {
                                pack_emit5(s5[0], s5[1], s5[2], s5[3], s5[4], &miss_packed_u32[m_written++]);
                            }
                        }
                        const uint32_t rem = c_len - 128u;
                        for (uint32_t i = 0u; i < rem; ++i) id_chunk[i] = id_chunk[128u + i];
                        c_len = rem;
                    }
                }
                for (uint32_t id = full_hw * 32u; id < dec->K && m_written + c_len < cached_miss; ++id) {
                    if (((dec->sys_received_bits[id >> 6u] >> (id & 63u)) & 1ULL) != 0ULL) continue;
                    id_chunk[c_len++] = id;
                    if (c_len == 128u) {
                        if (!wh3_sample_pc_support_batch_u32(
                                pm, dec->keys, kt, nullptr, id_chunk, 0u, 128u, supp_chunk)) {
                            return WirehairV3_BadSeed;
                        }
                        for (uint32_t j = 0u; j < 128u; ++j) {
                            const uint32_t* s5 = supp_chunk + j * 5u;
                            if (c2s32 != nullptr) {
                                pack_emit5(c2s32[s5[0]], c2s32[s5[1]], c2s32[s5[2]], c2s32[s5[3]], c2s32[s5[4]],
                                           &miss_packed_u32[m_written++]);
                            } else {
                                pack_emit5(s5[0], s5[1], s5[2], s5[3], s5[4], &miss_packed_u32[m_written++]);
                            }
                        }
                        c_len = 0u;
                    }
                }
                if (c_len > 0u) {
                    const uint32_t take = (m_written + c_len > cached_miss) ? (cached_miss - m_written) : c_len;
                    if (!wh3_sample_pc_support_batch_u32(
                            pm, dec->keys, kt, nullptr, id_chunk, 0u, take, supp_chunk)) {
                        return WirehairV3_BadSeed;
                    }
                    for (uint32_t j = 0u; j < take; ++j) {
                        const uint32_t* s5 = supp_chunk + j * 5u;
                        if (c2s32 != nullptr) {
                            pack_emit5(c2s32[s5[0]], c2s32[s5[1]], c2s32[s5[2]], c2s32[s5[3]], c2s32[s5[4]],
                                       &miss_packed_u32[m_written++]);
                        } else {
                            pack_emit5(s5[0], s5[1], s5[2], s5[3], s5[4], &miss_packed_u32[m_written++]);
                        }
                    }
                }
            }
        }
    }

    // 2. Reclaim dead sys->C, piv_cols, free_cols, and unused Step-9 rx_supp tail (~2.21 MiB at 262K!)
    const uint32_t pkt_count = dec->committed_count;
    if (sys->pkt_row_perm != nullptr && pkt_count > 0u) {
        const size_t perm_bytes = pkt_count * sizeof(ColIdx);
        const size_t perm_align = wh3_align_up_64(perm_bytes);
        if (arena->remaining() >= perm_align) {
            auto* hi_perm = reinterpret_cast<ColIdx*>(
                arena->base + ((arena->cap - perm_align) & ~size_t{63u}));
            std::memmove(hi_perm, sys->pkt_row_perm, perm_bytes);
            sys->pkt_row_perm = hi_perm;
        } else {
            return WirehairV3_BufferTooSmall;
        }
    }
    if (cached_miss == miss_cnt && sys->reindexed_d_stripe != 0u) {
        compact_decoder_sys_after_c2s<ColIdx>(sys, arena);
        c2s = nullptr;
    }

    // 3. Build input_ptrs (in sequential peeling order when pkt_row_perm != nullptr!)
    const uint8_t** input_ptrs = opt_stack_ptrs;
    if (input_ptrs == nullptr) {
        input_ptrs = arena->alloc<const uint8_t*>(pkt_count);
        if (input_ptrs == nullptr) return WirehairV3_BufferTooSmall;
    }
    if (sys->pkt_row_perm != nullptr) {
        const ColIdx* perm = sys->pkt_row_perm;
        for (uint32_t r = 0u; r < pkt_count; ++r) {
            const uint32_t slot = dec->get_rx_slot(static_cast<uint32_t>(perm[r]));
            input_ptrs[r] = (slot < dec->K)
                ? (dec->output_blocks + static_cast<size_t>(slot) * dec->block_bytes)
                : (dec->extra_blocks  + static_cast<size_t>(slot - dec->K) * dec->block_bytes);
        }
        sys->pkt_row_perm = nullptr;
    } else {
        for (uint32_t r = 0u; r < pkt_count; ++r) {
            const uint32_t slot = dec->get_rx_slot(r);
            input_ptrs[r] = (slot < dec->K)
                ? (dec->output_blocks + static_cast<size_t>(slot) * dec->block_bytes)
                : (dec->extra_blocks  + static_cast<size_t>(slot - dec->K) * dec->block_bytes);
        }
    }

    uint32_t num_u64_lanes = 0u, tail_bytes = 0u;
    wh3_split_sparse_lanes(dec->block_bytes, num_u64_lanes, tail_bytes);
    const uint32_t num_strips_64 = (num_u64_lanes + 7u) / 8u;
    const uint32_t u64_bytes     = num_u64_lanes * 8u;

    const Wh3SparseStripPlanT<ColIdx> sp = make_strip_plan<ColIdx>(pm, *sys);
    const size_t h2_blk   = 2u * ((static_cast<size_t>(pm.h) + 7u) / 8u);
    const size_t d_str_b  = wh3_align_up_64(static_cast<size_t>(pm.n) * 64u);
    const size_t q_blk    = (sys->q_blk > 1u) ? sys->q_blk : 1u;
    const size_t w_buf_b  = wh3_align_up_64(q_blk * 512u);
    const size_t bkt_b    = wh3_align_up_64(static_cast<size_t>(sys->m3_blk) * 512u);
    const size_t pen_b    = wh3_align_up_64((2u * static_cast<size_t>(pm.h) + 2u) * 64u);
    size_t shared_b = w_buf_b;
    if (bkt_b > shared_b) shared_b = bkt_b;
    if (pen_b > shared_b) shared_b = pen_b;
    const size_t ab_buf_b = wh3_align_up_64(h2_blk * 512u);
    const size_t worker_full_stride = d_str_b + w_buf_b + shared_b + ab_buf_b;

    const uint32_t nw = (num_strips_64 > 0u)
        ? ((dec->max_strip_workers < num_strips_64) ? dec->max_strip_workers : num_strips_64)
        : 1u;
    uint8_t* worker_full_base = arena->alloc<uint8_t>(static_cast<size_t>(nw) * worker_full_stride);
    if (worker_full_base == nullptr) return WirehairV3_BufferTooSmall;

    if (num_strips_64 > 0u) {
        uint8_t worker_ok[64]{};
        DecodeStripWorkerCtx<ColIdx> ctx{
            &pm, &dec->keys, &kt, &sp, c2s, input_ptrs,
            worker_full_base, worker_full_stride,
            d_str_b, w_buf_b, shared_b,
            miss_cols_u16_lo, miss_cols_u16_hi, miss_ptrs, miss_u16_lo_cnt,
            miss_packed_u32, dec->sys_received_bits,
            dec->K, miss_cnt, cached_miss, deg,
            dec->output_blocks, dec->block_bytes,
            num_strips_64, u64_bytes, nw, worker_ok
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

    if (tail_bytes > 0u) {
        auto* d_tail     = reinterpret_cast<Wh3U128*>(worker_full_base);
        auto* w_tail     = reinterpret_cast<Wh3U128*>(worker_full_base + d_str_b);
        auto* stage_tail = reinterpret_cast<Wh3U128*>(worker_full_base + d_str_b + w_buf_b);
        auto* ab_tail    = reinterpret_cast<Wh3U128*>(worker_full_base + d_str_b + w_buf_b + shared_b);
        if (!solve_tail_lane_impl<ColIdx>(&sp, input_ptrs, u64_bytes, tail_bytes,
                                          d_tail, w_tail, stage_tail, ab_tail)) {
            return WirehairV3_InvalidInput;
        }
        if (miss_cnt > 0u) {
            if (!emit_missing_blocks_for_lane<ColIdx>(
                    pm, dec->keys, kt, c2s,
                    dec->sys_received_bits, dec->K, cached_miss,
                    miss_cols_u16_lo, miss_cols_u16_hi, miss_ptrs, miss_u16_lo_cnt,
                    miss_packed_u32,
                    nullptr, d_tail, dec->output_blocks, dec->block_bytes,
                    u64_bytes, tail_bytes, true)) {
                return WirehairV3_BadSeed;
            }
        }
    }

    return WirehairV3_Success;
}

template <typename ColIdx>
WH3_NOINLINE WirehairV3Result run_decoder_phase4_stack_ptrs(Wh3DecoderBase* dec,
                                                            CompiledSystemT<ColIdx>* sys,
                                                            Wh3BumpArena* arena) noexcept {
    const uint8_t* stack_ptrs[kStackInputPtrsCap];
    uint16_t stack_miss_cols[kStackMissElemsCap];
    const uint32_t stack_miss_pkts_cap = (sizeof(ColIdx) == 2u)
        ? (kStackMissElemsCap / dec->pm.rule.max_supp_deg)
        : 0u;
    return run_decoder_phase4_core<ColIdx>(
        dec, sys, stack_ptrs,
        (sizeof(ColIdx) == 2u) ? stack_miss_cols : nullptr,
        stack_miss_pkts_cap, arena);
}

template <typename ColIdx>
WirehairV3Result pc_decoder_solve_impl(Wh3DecoderBase* dec) noexcept {
    const Wh3PcParams& pm    = dec->pm;
    const Wh3KernelTable& kt = *dec->kernels;
    const uint32_t pkt_count = dec->committed_count;

    // 1. Phases 0..3 inside `comp_ws` (strictly disjoint from hash_rx_pos / slot_rx_pos so any
    //    NeedMore return leaves the Receive FSM hash tables 100% intact for +1/+2 extra repairs!)
    Wh3BumpArena arena;
    arena.init(dec->comp_ws, dec->comp_ws_bytes);

    CompiledSystemT<ColIdx>* sys = nullptr;
    const WirehairV3Result crc = compile_pc_system<ColIdx>(
        pm, dec->keys, kt, &dec->exec,
        pm.default_ucap, dec->rx_ids, pkt_count, &arena, &sys);
    if (crc != WirehairV3_Success) {
        return crc;
    }

    // 2. Phases 0..3 & Krylov Pencil succeeded! Expand arena to full `exec_ws_bytes`
    //    (reclaiming WH3_PH_FSM_HASH for Phase-4 strip buffers!).
    arena.cap = dec->exec_ws_bytes;

    const uint32_t max_pkts = dec->K + dec->max_extra_repairs;
    if (max_pkts <= kStackInputPtrsCap && pkt_count <= kStackInputPtrsCap) {
        return run_decoder_phase4_stack_ptrs<ColIdx>(dec, sys, &arena);
    }
    return run_decoder_phase4_core<ColIdx>(dec, sys, nullptr, nullptr, 0u, &arena);
}

}  // namespace

// ============================================================================
// Public Internal Layout & Execution Entry Points
// ============================================================================

bool wh3_pc_encoder_layout(const Wh3PcParams& pm,
                           uint32_t block_bytes,
                           uint32_t final_block_bytes,
                           uint32_t max_workers,
                           Wh3LayoutPlanner& plan,
                           Wh3EncoderBase* enc) noexcept {
    uint32_t num_u64_lanes = 0u, tail_bytes = 0u;
    wh3_split_sparse_lanes(block_bytes, num_u64_lanes, tail_bytes);
    const uint32_t num_strips_64 = (num_u64_lanes + 7u) / 8u;
    const bool use_u32 = wh3_use_u32_indices(pm, 0u);
    const uint32_t nw  = effective_strip_workers(pm.k, num_strips_64, max_workers, true);

    SolverBudget bud{};
    if (!compute_solver_budget(pm, pm.k, pm.default_ucap, use_u32, &bud)) return false;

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

    // plan_ws holds compile_bytes during encoder_init, and persistent_sys_bytes + pkt_row_perm + src_ptrs[K] during encode_block!
    const size_t perm_bytes = wh3_align_up_64(static_cast<size_t>(pm.k) * (use_u32 ? sizeof(uint32_t) : sizeof(uint16_t)));
    const size_t encode_sys_need =
        bud.persistent_sys_bytes + perm_bytes + wh3_align_up_64(static_cast<size_t>(pm.k) * sizeof(const uint8_t*));
    const size_t plan_ws_bytes = (bud.compile_bytes > encode_sys_need) ? bud.compile_bytes : encode_sys_need;
    if (!plan.alloc(enc ? &enc->plan_ws : nullptr, plan_ws_bytes, WH3_PH_ALL)) return false;

    size_t exec_scr_total = 0u;
    if (!wh3_checked_mul_sz(static_cast<size_t>(nw), bud.worker_stage_bytes, &exec_scr_total)) return false;
    if (!plan.alloc(enc ? &enc->exec_scratch : nullptr, exec_scr_total, WH3_PH_ALL)) return false;

    if (enc != nullptr) {
        enc->num_u64_lanes           = num_u64_lanes;
        enc->num_strips_64           = num_strips_64;
        enc->tail_bytes              = tail_bytes;
        enc->use_u32                 = use_u32;
        enc->plan_ws_bytes           = plan_ws_bytes;
        enc->exec_scratch_per_worker = bud.worker_stage_bytes;
        enc->max_strip_workers       = nw;
        enc->emit_scratch_claim      = 0u;
    }
    return true;
}

WirehairV3Result wh3_pc_encoder_compile_plan(Wh3EncoderBase* enc) noexcept {
    return enc->use_u32 ? pc_encoder_compile_plan_impl<uint32_t>(enc)
                        : pc_encoder_compile_plan_impl<uint16_t>(enc);
}

WirehairV3Result wh3_pc_encoder_encode(Wh3EncoderBase* enc) noexcept {
    return enc->use_u32 ? pc_encoder_encode_impl<uint32_t>(enc)
                        : pc_encoder_encode_impl<uint16_t>(enc);
}

WirehairV3Result wh3_pc_encoder_emit_single(const Wh3EncoderBase* enc,
                                            uint32_t packet_id,
                                            uint8_t* out,
                                            uint32_t out_bytes) noexcept {
    return enc->use_u32 ? pc_encoder_emit_single_impl<uint32_t>(enc, packet_id, out, out_bytes)
                        : pc_encoder_emit_single_impl<uint16_t>(enc, packet_id, out, out_bytes);
}

WirehairV3Result wh3_pc_encoder_emit_repair_batch(const Wh3EncoderBase* enc,
                                                  const uint32_t* repair_ids,
                                                  void* const* repairs_out,
                                                  uint32_t count) noexcept {
    return enc->use_u32 ? pc_encoder_emit_batch_impl<uint32_t>(enc, repair_ids, repairs_out, count)
                        : pc_encoder_emit_batch_impl<uint16_t>(enc, repair_ids, repairs_out, count);
}

bool wh3_pc_decoder_layout(const Wh3PcParams& pm,
                           uint32_t block_bytes,
                           uint32_t max_extra_repairs,
                           uint32_t max_workers,
                           Wh3LayoutPlanner& plan,
                           Wh3DecoderBase* dec) noexcept {
    uint32_t num_u64_lanes = 0u, tail_bytes = 0u;
    wh3_split_sparse_lanes(block_bytes, num_u64_lanes, tail_bytes);
    const uint32_t num_strips_64 = (num_u64_lanes + 7u) / 8u;
    const bool use_u32           = wh3_use_u32_indices(pm, max_extra_repairs);
    const uint32_t max_pkts      = pm.k + max_extra_repairs;
    const uint32_t nw            = effective_strip_workers(pm.k, num_strips_64, max_workers, false);

    SolverBudget bud{};
    if (!compute_solver_budget(pm, max_pkts, pm.default_ucap, use_u32, &bud)) return false;

    const size_t input_ptrs_b = (max_pkts <= kStackInputPtrsCap)
        ? 0u
        : wh3_align_up_64(static_cast<size_t>(max_pkts) * sizeof(const uint8_t*));
    const uint32_t miss_cap = compute_miss_cache_cap(pm.k, use_u32);
    size_t miss_cache_b = 0u;
    if (miss_cap > 0u) {
        if (use_u32) {
            miss_cache_b = wh3_align_up_64(static_cast<size_t>(miss_cap) * sizeof(PackedEmit5));
        } else {
            const size_t stack_pkts = (max_pkts <= kStackInputPtrsCap)
                ? (kStackMissElemsCap / pm.rule.max_supp_deg)
                : 0u;
            const size_t arena_pkts = (miss_cap > stack_pkts) ? (static_cast<size_t>(miss_cap) - stack_pkts) : 0u;
            miss_cache_b = (arena_pkts > 0u)
                ? wh3_align_up_64(arena_pkts * pm.rule.max_supp_deg * sizeof(uint16_t))
                : 0u;
            if (pm.k > 4096u) {
                miss_cache_b += wh3_align_up_64(static_cast<size_t>(miss_cap) * sizeof(uint8_t*));
            }
        }
    }

    size_t workers_b = 0u;
    if (!wh3_checked_mul_sz(static_cast<size_t>(nw), bud.worker_full_bytes, &workers_b)) return false;

    const size_t perm_temp_b = wh3_align_up_64(
        static_cast<size_t>(max_pkts) * (use_u32 ? sizeof(uint32_t) : sizeof(uint16_t)));
    size_t pre_compact_need = bud.persistent_sys_bytes;
    if (!wh3_checked_add_sz(pre_compact_need, perm_temp_b, &pre_compact_need) ||
        !wh3_checked_add_sz(pre_compact_need, miss_cache_b, &pre_compact_need) ||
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
    if (pre_compact_need > exec_ws_bytes) exec_ws_bytes = pre_compact_need;

    // Allocate `comp_ws` with WH3_PH_SOLVE_COMP (disjoint from hash_rx_pos/slot_rx_pos!)
    // and `exec_ws` with WH3_PH_SOLVE_EXEC (starts at exact same offset as `comp_ws`,
    // overlaying hash_rx_pos/slot_rx_pos once compile_pc_system succeeds!).
    if (!plan.alloc(dec ? &dec->comp_ws : nullptr, comp_ws_bytes, WH3_PH_SOLVE_COMP)) return false;
    if (!plan.alloc(dec ? &dec->exec_ws : nullptr, exec_ws_bytes, WH3_PH_SOLVE_EXEC)) return false;

    if (dec != nullptr) {
        if (dec->comp_ws != dec->exec_ws) return false;
        dec->use_u32           = use_u32;
        dec->comp_ws_bytes     = comp_ws_bytes;
        dec->exec_ws_bytes     = exec_ws_bytes;
        dec->max_strip_workers = nw;
    }
    return true;
}

WirehairV3Result wh3_pc_decoder_solve(Wh3DecoderBase* dec) noexcept {
    return dec->use_u32 ? pc_decoder_solve_impl<uint32_t>(dec)
                        : pc_decoder_solve_impl<uint16_t>(dec);
}

}  // namespace v3
}  // namespace wirehair
