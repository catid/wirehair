#include "wh3_kernels.hpp"
#include <atomic>
#include <cstring>

namespace wirehair_v3 {
namespace {

// Strict baseline-clean unaligned 64-bit load/store via memcpy (0 UB, 0 SIMD leaks)
inline uint64_t load_u64(const void* p) noexcept {
    uint64_t v = 0;
    std::memcpy(&v, p, sizeof(v));
    return v;
}

inline void store_u64(void* p, uint64_t v) noexcept {
    std::memcpy(p, &v, sizeof(v));
}

inline uint64_t rol64_8(uint64_t x) noexcept {
    return (x << 8) | (x >> 56);
}

void scalar_xor_buf(uint8_t* dst, const uint8_t* src, size_t len) noexcept {
    size_t i = 0;
    for (; i + 32 <= len; i += 32) {
        store_u64(dst + i +  0, load_u64(dst + i +  0) ^ load_u64(src + i +  0));
        store_u64(dst + i +  8, load_u64(dst + i +  8) ^ load_u64(src + i +  8));
        store_u64(dst + i + 16, load_u64(dst + i + 16) ^ load_u64(src + i + 16));
        store_u64(dst + i + 24, load_u64(dst + i + 24) ^ load_u64(src + i + 24));
    }
    for (; i + 8 <= len; i += 8) {
        store_u64(dst + i, load_u64(dst + i) ^ load_u64(src + i));
    }
    for (; i < len; ++i) {
        dst[i] ^= src[i];
    }
}

void scalar_xor_assign_multi(
    uint8_t* dst,
    const uint8_t* const* srcs,
    uint32_t count,
    size_t len) noexcept
{
    if (count == 0u) {
        std::memset(dst, 0, len);
        return;
    }
    if (count == 1u) {
        std::memcpy(dst, srcs[0], len);
        return;
    }
    const uint8_t* s0 = srcs[0];
    const uint8_t* s1 = srcs[1];
    size_t i = 0;
    if (count == 5u) {
        const uint8_t* s2 = srcs[2];
        const uint8_t* s3 = srcs[3];
        const uint8_t* s4 = srcs[4];
        for (; i + 8 <= len; i += 8) {
            uint64_t v = (load_u64(s0 + i) ^ load_u64(s1 + i)) ^
                         (load_u64(s2 + i) ^ load_u64(s3 + i)) ^ load_u64(s4 + i);
            store_u64(dst + i, v);
        }
        for (; i < len; ++i) {
            dst[i] = static_cast<uint8_t>((s0[i] ^ s1[i]) ^ (s2[i] ^ s3[i]) ^ s4[i]);
        }
        return;
    }
    for (; i + 8 <= len; i += 8) {
        store_u64(dst + i, load_u64(s0 + i) ^ load_u64(s1 + i));
    }
    for (; i < len; ++i) {
        dst[i] = static_cast<uint8_t>(s0[i] ^ s1[i]);
    }
    for (uint32_t k = 2u; k < count; ++k) {
        scalar_xor_buf(dst, srcs[k], len);
    }
}

void scalar_xor_accum_multi(
    uint8_t* dst,
    const uint8_t* const* srcs,
    uint32_t count,
    size_t len) noexcept
{
    for (uint32_t k = 0u; k < count; ++k) {
        scalar_xor_buf(dst, srcs[k], len);
    }
}

void scalar_build_tag64_table(
    uint8_t* table_8x256,
    const uint8_t* aux64,
    size_t strip_stride,
    size_t strip_len) noexcept
{
    for (uint32_t b = 0; b < 8u; ++b) {
        uint8_t* bank = table_8x256 + (static_cast<size_t>(b) * 256u * strip_stride);
        std::memset(bank, 0, strip_len);
        for (uint32_t bit = 0; bit < 8u; ++bit) {
            const uint8_t* src = aux64 + (static_cast<size_t>(b * 8u + bit) * strip_stride);
            const uint32_t step = 1u << bit;
            std::memcpy(bank + step * strip_stride, src, strip_len);
            for (uint32_t m = 1u; m < step; ++m) {
                uint8_t* out = bank + (step + m) * strip_stride;
                const uint8_t* prev = bank + m * strip_stride;
                size_t i = 0;
                for (; i + 8 <= strip_len; i += 8) {
                    store_u64(out + i, load_u64(prev + i) ^ load_u64(src + i));
                }
                for (; i < strip_len; ++i) {
                    out[i] = static_cast<uint8_t>(prev[i] ^ src[i]);
                }
            }
        }
    }
}

void scalar_apply_tag64_table(
    uint8_t* dst,
    uint64_t mask64,
    const uint8_t* table_8x256,
    size_t strip_stride,
    size_t strip_len) noexcept
{
    if (mask64 == 0ULL) return;
    for (uint32_t b = 0; b < 8u; ++b) {
        const uint32_t idx = static_cast<uint32_t>((mask64 >> (8u * b)) & 0xFFULL);
        if (idx != 0u) {
            const uint8_t* row = table_8x256 + (static_cast<size_t>(b * 256u + idx) * strip_stride);
            scalar_xor_buf(dst, row, strip_len);
        }
    }
}

void scalar_plane_0transpose_tail_impl(
    uint8_t* R,
    const uint8_t* A,
    const uint8_t* B,
    size_t strip_bytes,
    size_t start_off) noexcept
{
    for (size_t off = start_off; off + 8 <= strip_bytes; off += 8) {
        const uint64_t a0 = load_u64(A + 0 * strip_bytes + off);
        const uint64_t a1 = load_u64(A + 1 * strip_bytes + off);
        const uint64_t a2 = load_u64(A + 2 * strip_bytes + off);
        const uint64_t a3 = load_u64(A + 3 * strip_bytes + off);
        const uint64_t a4 = load_u64(A + 4 * strip_bytes + off);
        const uint64_t a5 = load_u64(A + 5 * strip_bytes + off);
        const uint64_t a6 = load_u64(A + 6 * strip_bytes + off);
        const uint64_t a7 = load_u64(A + 7 * strip_bytes + off);

        const uint64_t b0 = load_u64(B + 0 * strip_bytes + off);
        const uint64_t b1 = load_u64(B + 1 * strip_bytes + off);
        const uint64_t b2 = load_u64(B + 2 * strip_bytes + off);
        const uint64_t b3 = load_u64(B + 3 * strip_bytes + off);
        const uint64_t b4 = load_u64(B + 4 * strip_bytes + off);
        const uint64_t b5 = load_u64(B + 5 * strip_bytes + off);
        const uint64_t b6 = load_u64(B + 6 * strip_bytes + off);
        const uint64_t b7 = load_u64(B + 7 * strip_bytes + off);

        const uint64_t hi = b7 >> 56;
        store_u64(R + 0 * strip_bytes + off, a0 ^ rol64_8(b7));
        store_u64(R + 1 * strip_bytes + off, a1 ^ b0 ^ hi);
        store_u64(R + 2 * strip_bytes + off, a2 ^ b1);
        store_u64(R + 3 * strip_bytes + off, a3 ^ b2 ^ hi);
        store_u64(R + 4 * strip_bytes + off, a4 ^ b3 ^ hi);
        store_u64(R + 5 * strip_bytes + off, a5 ^ b4);
        store_u64(R + 6 * strip_bytes + off, a6 ^ b5);
        store_u64(R + 7 * strip_bytes + off, a7 ^ b6);
    }
}

void scalar_plane_0transpose_mul_theta(
    uint8_t* R_planes,
    const uint8_t* A_planes,
    const uint8_t* B_planes,
    uint32_t num_blocks8,
    size_t strip_bytes) noexcept
{
    for (uint32_t blk = 0; blk < num_blocks8; ++blk) {
        const size_t base = static_cast<size_t>(blk) * 8u * strip_bytes;
        scalar_plane_0transpose_tail_impl(
            R_planes + base, A_planes + base, B_planes + base, strip_bytes, 0u);
    }
}

void scalar_gf64_matvec_lanes(
    uint8_t* out_strips,
    const uint64_t* M_fxh,
    const uint8_t* rhs_strips,
    uint32_t f_rows,
    uint32_t h_cols,
    size_t lane_stride,
    size_t num_u64_lanes) noexcept
{
    for (uint32_t r = 0; r < f_rows; ++r) {
        uint8_t* dst = out_strips + static_cast<size_t>(r) * lane_stride;
        std::memset(dst, 0, num_u64_lanes * 8u);
        const uint64_t* mrow = M_fxh + static_cast<size_t>(r) * h_cols;
        for (uint32_t c = 0; c < h_cols; ++c) {
            const uint64_t coeff = mrow[c];
            if (coeff == 0ULL) continue;
            const uint8_t* src = rhs_strips + static_cast<size_t>(c) * lane_stride;
            if (coeff == 1ULL) {
                scalar_xor_buf(dst, src, num_u64_lanes * 8u);
                continue;
            }
            for (size_t ln = 0; ln < num_u64_lanes; ++ln) {
                const uint64_t sv = load_u64(src + ln * 8u);
                if (sv != 0ULL) {
                    store_u64(dst + ln * 8u, load_u64(dst + ln * 8u) ^ gf64_mul_ref(coeff, sv));
                }
            }
        }
    }
}

void scalar_r0_gf8_mul_add(uint8_t* dst, const uint8_t* src, uint8_t coeff, size_t len) noexcept {
    if (coeff == 0u) return;
    if (coeff == 1u) {
        scalar_xor_buf(dst, src, len);
        return;
    }
    uint8_t lut_lo[16], lut_hi[16];
    gf8_build_nibble_luts(coeff, lut_lo, lut_hi);
    for (size_t i = 0; i < len; ++i) {
        const uint8_t v = src[i];
        dst[i] ^= static_cast<uint8_t>(lut_lo[v & 0x0Fu] ^ lut_hi[v >> 4]);
    }
}

void scalar_r0_gf16_mul_add(uint8_t* dst, const uint8_t* src, uint16_t coeff, size_t even_len) noexcept {
    if (coeff == 0u) return;
    if (coeff == 1u) {
        scalar_xor_buf(dst, src, even_len);
        return;
    }
    const uint8_t a  = static_cast<uint8_t>(coeff & 0xFFu);
    const uint8_t b  = static_cast<uint8_t>((coeff >> 8) & 0xFFu);
    const uint8_t kb = gf8_mul_ref(WH3_GF16_KAPPA, b);
    const uint8_t ab = static_cast<uint8_t>(a ^ b);
    uint8_t a_lo[16], a_hi[16], kb_lo[16], kb_hi[16], b_lo[16], b_hi[16], ab_lo[16], ab_hi[16];
    gf8_build_nibble_luts(a,  a_lo,  a_hi);
    gf8_build_nibble_luts(kb, kb_lo, kb_hi);
    gf8_build_nibble_luts(b,  b_lo,  b_hi);
    gf8_build_nibble_luts(ab, ab_lo, ab_hi);
    for (size_t i = 0; i + 2 <= even_len; i += 2) {
        const uint8_t x = src[i];
        const uint8_t y = src[i + 1];
        const uint8_t ax  = static_cast<uint8_t>(a_lo[x & 0x0Fu]  ^ a_hi[x >> 4]);
        const uint8_t kby = static_cast<uint8_t>(kb_lo[y & 0x0Fu] ^ kb_hi[y >> 4]);
        const uint8_t bx  = static_cast<uint8_t>(b_lo[x & 0x0Fu]  ^ b_hi[x >> 4]);
        const uint8_t aby = static_cast<uint8_t>(ab_lo[y & 0x0Fu] ^ ab_hi[y >> 4]);
        dst[i]     ^= static_cast<uint8_t>(ax ^ kby);
        dst[i + 1] ^= static_cast<uint8_t>(bx ^ aby);
    }
}

void scalar_r0_gf32_mul_add(uint8_t* dst, const uint8_t* src, uint32_t coeff, size_t mult4_len) noexcept {
    if (coeff == 0u) return;
    if (coeff == 1u) {
        scalar_xor_buf(dst, src, mult4_len);
        return;
    }
    uint8_t M[4][4];
    gf32_expand_byte_matrix(coeff, M);
    uint8_t lo[4][4][16], hi[4][4][16];
    for (int r = 0; r < 4; ++r) {
        for (int c = 0; c < 4; ++c) {
            gf8_build_nibble_luts(M[r][c], lo[r][c], hi[r][c]);
        }
    }
    for (size_t i = 0; i + 4 <= mult4_len; i += 4) {
        const uint8_t b0 = src[i + 0];
        const uint8_t b1 = src[i + 1];
        const uint8_t b2 = src[i + 2];
        const uint8_t b3 = src[i + 3];
        for (int r = 0; r < 4; ++r) {
            const uint8_t v = static_cast<uint8_t>(
                lo[r][0][b0 & 0x0Fu] ^ hi[r][0][b0 >> 4] ^
                lo[r][1][b1 & 0x0Fu] ^ hi[r][1][b1 >> 4] ^
                lo[r][2][b2 & 0x0Fu] ^ hi[r][2][b2 >> 4] ^
                lo[r][3][b3 & 0x0Fu] ^ hi[r][3][b3 >> 4]);
            dst[i + static_cast<size_t>(r)] ^= v;
        }
    }
}

void scalar_r0_gf8_matmul(
    uint8_t* const* dst_ptrs,
    size_t dst_off,
    const uint8_t* const* src_ptrs,
    size_t src_off,
    const uint8_t* coeffs_rxc,
    uint32_t n_rows,
    uint32_t n_cols,
    size_t len) noexcept
{
    if (len == 0u || n_rows == 0u) return;
    for (uint32_t r = 0; r < n_rows; ++r) {
        uint8_t* dst = dst_ptrs[r] + dst_off;
        std::memset(dst, 0, len);
        const uint8_t* crow = coeffs_rxc + static_cast<size_t>(r) * n_cols;
        for (uint32_t c = 0; c < n_cols; ++c) {
            if (crow[c] != 0u) scalar_r0_gf8_mul_add(dst, src_ptrs[c] + src_off, crow[c], len);
        }
    }
}

void scalar_r0_gf16_matmul(
    uint8_t* const* dst_ptrs,
    size_t dst_off,
    const uint8_t* const* src_ptrs,
    size_t src_off,
    const uint16_t* coeffs_rxc,
    uint32_t n_rows,
    uint32_t n_cols,
    size_t even_len) noexcept
{
    if (even_len == 0u || n_rows == 0u) return;
    for (uint32_t r = 0; r < n_rows; ++r) {
        uint8_t* dst = dst_ptrs[r] + dst_off;
        std::memset(dst, 0, even_len);
        const uint16_t* crow = coeffs_rxc + static_cast<size_t>(r) * n_cols;
        for (uint32_t c = 0; c < n_cols; ++c) {
            if (crow[c] != 0u) scalar_r0_gf16_mul_add(dst, src_ptrs[c] + src_off, crow[c], even_len);
        }
    }
}

void scalar_r0_gf32_matmul(
    uint8_t* const* dst_ptrs,
    size_t dst_off,
    const uint8_t* const* src_ptrs,
    size_t src_off,
    const uint32_t* coeffs_rxc,
    uint32_t n_rows,
    uint32_t n_cols,
    size_t mult4_len) noexcept
{
    if (mult4_len == 0u || n_rows == 0u) return;
    for (uint32_t r = 0; r < n_rows; ++r) {
        uint8_t* dst = dst_ptrs[r] + dst_off;
        std::memset(dst, 0, mult4_len);
        const uint32_t* crow = coeffs_rxc + static_cast<size_t>(r) * n_cols;
        for (uint32_t c = 0; c < n_cols; ++c) {
            if (crow[c] != 0u) scalar_r0_gf32_mul_add(dst, src_ptrs[c] + src_off, crow[c], mult4_len);
        }
    }
}

void scalar_sample_feistel_cands(
    uint32_t* out_cands,
    uint32_t target_cnt,
    uint32_t start_cur,
    uint32_t bits,
    uint32_t win_tot,
    uint64_t fkey) noexcept
{
    const uint32_t dom_mask = (1u << bits) - 1u;
    uint32_t cur = start_cur;
    uint32_t cnt = 0u;
    while (cnt < target_cnt) {
        const uint32_t c0 = wh3_feistel_bits((cur + 0u) & dom_mask, bits, fkey);
        const uint32_t c1 = wh3_feistel_bits((cur + 1u) & dom_mask, bits, fkey);
        const uint32_t c2 = wh3_feistel_bits((cur + 2u) & dom_mask, bits, fkey);
        const uint32_t c3 = wh3_feistel_bits((cur + 3u) & dom_mask, bits, fkey);
        cur = (cur + 4u) & dom_mask;
        if (c0 < win_tot) out_cands[cnt++] = c0;
        if (c1 < win_tot) out_cands[cnt++] = c1;
        if (c2 < win_tot) out_cands[cnt++] = c2;
        if (c3 < win_tot) out_cands[cnt++] = c3;
    }
}

void scalar_fpe_bijection_batch(
    uint64_t* out_y,
    const uint64_t* in_x,
    const uint64_t* domain,
    const uint32_t* bits,
    const uint64_t* key,
    uint32_t count) noexcept
{
    for (uint32_t i = 0u; i < count; ++i) {
        const uint32_t b = bits[i];
        const uint64_t dom = domain[i];
        const uint64_t k = key[i];
        uint64_t y = wh3_feistel_u64(in_x[i], b, k);
        while (y >= dom) {
            y = wh3_feistel_u64(y, b, k);
        }
        out_y[i] = y;
    }
}

template <typename ColIdx>
uint64_t scalar_xor_aux_masks_tmpl(const ColIdx* cols, uint32_t cnt, uint64_t mask_key) noexcept {
    uint64_t t0 = 0ULL, t1 = 0ULL, t2 = 0ULL, t3 = 0ULL;
    uint32_t i = 0u;
    for (; i + 4u <= cnt; i += 4u) {
        t0 ^= wh3_col_aux_mask64(mask_key, cols[i + 0u]);
        t1 ^= wh3_col_aux_mask64(mask_key, cols[i + 1u]);
        t2 ^= wh3_col_aux_mask64(mask_key, cols[i + 2u]);
        t3 ^= wh3_col_aux_mask64(mask_key, cols[i + 3u]);
    }
    for (; i < cnt; ++i) t0 ^= wh3_col_aux_mask64(mask_key, cols[i]);
    return (t0 ^ t1) ^ (t2 ^ t3);
}

uint64_t scalar_xor_aux_masks_u16(const uint16_t* cols, uint32_t cnt, uint64_t mk) noexcept { return scalar_xor_aux_masks_tmpl(cols, cnt, mk); }
uint64_t scalar_xor_aux_masks_u32(const uint32_t* cols, uint32_t cnt, uint64_t mk) noexcept { return scalar_xor_aux_masks_tmpl(cols, cnt, mk); }

void scalar_accum_sketch8_tags(
    uint64_t* bkt_tag,
    uint64_t* bkt_free,
    const uint64_t* total_tag,
    const uint64_t* total_free,
    uint32_t c_beg,
    uint32_t c_end,
    uint64_t sketch_key,
    bool has_free) noexcept
{
    for (uint32_t c = c_beg; c < c_end; ++c) {
        const uint64_t h48 = wh3_cube8_sketch48(c, sketch_key);
        const uint64_t tg  = total_tag[c];
        if (!has_free) {
            for (uint32_t bk = 0u; bk < 8u; ++bk) {
                bkt_tag[bk * 64u + static_cast<uint32_t>((h48 >> (6u * bk)) & 63ULL)] ^= tg;
            }
        } else {
            const uint64_t fr = total_free[c];
            for (uint32_t bk = 0u; bk < 8u; ++bk) {
                const uint32_t idx = bk * 64u + static_cast<uint32_t>((h48 >> (6u * bk)) & 63ULL);
                bkt_tag[idx]  ^= tg;
                bkt_free[idx] ^= fr;
            }
        }
    }
}

template <typename ColIdx>
void scalar_propagate_peel_64b_tmpl(
    uint8_t* slab_buf,
    const ColIdx* piv_col,
    const uint16_t* peel_deg,
    const ColIdx* peel_edges,
    uint32_t t_start,
    uint32_t p0_count,
    const uint16_t* res_deg,
    const ColIdx* res_edges,
    uint32_t q_count,
    uint64_t* work_bres,
    uint32_t bwords,
    uint32_t w_off,
    uint32_t w_cnt) noexcept
{
    auto* s64 = reinterpret_cast<uint64_t*>(slab_buf);
    const ColIdx* ep = peel_edges;
    for (uint32_t t = t_start; t < p0_count; ++t) {
        const uint32_t d = peel_deg[t];
        uint64_t a0=0, a1=0, a2=0, a3=0, a4=0, a5=0, a6=0, a7=0;
        for (uint32_t i = 0; i < d; ++i) {
            const uint64_t* sp = s64 + static_cast<size_t>(ep[i]) * 8u;
            a0 ^= sp[0]; a1 ^= sp[1]; a2 ^= sp[2]; a3 ^= sp[3];
            a4 ^= sp[4]; a5 ^= sp[5]; a6 ^= sp[6]; a7 ^= sp[7];
        }
        ep += d;
        uint64_t* dp = s64 + static_cast<size_t>(piv_col[t]) * 8u;
        dp[0] = a0; dp[1] = a1; dp[2] = a2; dp[3] = a3;
        dp[4] = a4; dp[5] = a5; dp[6] = a6; dp[7] = a7;
    }
    const ColIdx* rp = res_edges;
    for (uint32_t k = 0; k < q_count; ++k) {
        const uint32_t d = res_deg[k];
        uint64_t a[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        for (uint32_t i = 0; i < d; ++i) {
            const uint64_t* sp = s64 + static_cast<size_t>(rp[i]) * 8u;
            for (uint32_t w = 0; w < w_cnt; ++w) a[w] ^= sp[w];
        }
        rp += d;
        uint64_t* out = work_bres + static_cast<size_t>(k) * bwords + w_off;
        for (uint32_t w = 0; w < w_cnt; ++w) out[w] = a[w];
    }
}

void scalar_propagate_peel_64b_u16(uint8_t* sb, const uint16_t* pc, const uint16_t* pd, const uint16_t* pe, uint32_t ts, uint32_t p0, const uint16_t* rd, const uint16_t* re, uint32_t qc, uint64_t* wb, uint32_t bw, uint32_t wo, uint32_t wc) noexcept {
    scalar_propagate_peel_64b_tmpl<uint16_t>(sb, pc, pd, pe, ts, p0, rd, re, qc, wb, bw, wo, wc);
}
void scalar_propagate_peel_64b_u32(uint8_t* sb, const uint32_t* pc, const uint16_t* pd, const uint32_t* pe, uint32_t ts, uint32_t p0, const uint16_t* rd, const uint32_t* re, uint32_t qc, uint64_t* wb, uint32_t bw, uint32_t wo, uint32_t wc) noexcept {
    scalar_propagate_peel_64b_tmpl<uint32_t>(sb, pc, pd, pe, ts, p0, rd, re, qc, wb, bw, wo, wc);
}

constexpr Wh3KernelTable kScalarTable = {
    "SCALAR",
    WirehairV3Isa_Scalar,
    scalar_xor_buf,
    scalar_xor_assign_multi,
    scalar_xor_accum_multi,
    scalar_build_tag64_table,
    scalar_apply_tag64_table,
    scalar_plane_0transpose_mul_theta,
    scalar_gf64_matvec_lanes,
    scalar_r0_gf8_mul_add,
    scalar_r0_gf16_mul_add,
    scalar_r0_gf32_mul_add,
    scalar_r0_gf8_matmul,
    scalar_r0_gf16_matmul,
    scalar_r0_gf32_matmul,
    nullptr,
    scalar_sample_feistel_cands,
    scalar_fpe_bijection_batch,
    scalar_xor_aux_masks_u16,
    scalar_xor_aux_masks_u32,
    scalar_accum_sketch8_tags,
    scalar_propagate_peel_64b_u16,
    scalar_propagate_peel_64b_u32
};

#if defined(__x86_64__) || defined(_M_X64)
enum X86CapBits : uint32_t {
    CAP_INIT        = (1u << 0),
    CAP_SSSE3       = (1u << 1),
    CAP_SSE41       = (1u << 2),
    CAP_PCLMUL      = (1u << 3),
    CAP_AVX2        = (1u << 4),
    CAP_GFNI        = (1u << 5),
    CAP_VPCLMUL     = (1u << 6),
    CAP_AVX512_CORE = (1u << 7)
};

inline void cpuid_ex(uint32_t leaf, uint32_t subleaf, uint32_t out[4]) noexcept {
    __asm__ volatile(
        "cpuid"
        : "=a"(out[0]), "=b"(out[1]), "=c"(out[2]), "=d"(out[3])
        : "a"(leaf), "c"(subleaf));
}

inline uint64_t xgetbv_0() noexcept {
    uint32_t eax = 0, edx = 0;
    __asm__ volatile(".byte 0x0f, 0x01, 0xd0" : "=a"(eax), "=d"(edx) : "c"(0));
    return (static_cast<uint64_t>(edx) << 32) | eax;
}

uint32_t detect_x86_caps_bits() noexcept {
    uint32_t bits = CAP_INIT;
    uint32_t r0[4] = {};
    cpuid_ex(0u, 0u, r0);
    const uint32_t max_leaf = r0[0];
    if (max_leaf < 1u) return bits;

    uint32_t r1[4] = {};
    cpuid_ex(1u, 0u, r1);
    if ((r1[2] >> 1) & 1u)  bits |= CAP_PCLMUL;
    if ((r1[2] >> 9) & 1u)  bits |= CAP_SSSE3;
    if ((r1[2] >> 19) & 1u) bits |= CAP_SSE41;
    const bool osxsave = ((r1[2] >> 27) & 1u) != 0u;
    const bool avx     = ((r1[2] >> 28) & 1u) != 0u;

    if (!osxsave || !avx || max_leaf < 7u) return bits;

    const uint64_t xcr0 = xgetbv_0();
    const bool os_avx    = (xcr0 & 0x6ULL) == 0x6ULL;
    const bool os_avx512 = (xcr0 & 0xE6ULL) == 0xE6ULL;
    if (!os_avx) return bits;

    uint32_t r7[4] = {};
    cpuid_ex(7u, 0u, r7);
    if ((r7[1] >> 5) & 1u)  bits |= CAP_AVX2;
    if ((r7[2] >> 8) & 1u)  bits |= CAP_GFNI;
    if ((r7[2] >> 10) & 1u) bits |= CAP_VPCLMUL;

    const bool f512  = ((r7[1] >> 16) & 1u) != 0u;
    const bool dq512 = ((r7[1] >> 17) & 1u) != 0u;
    const bool bw512 = ((r7[1] >> 30) & 1u) != 0u;
    const bool vl512 = ((r7[1] >> 31) & 1u) != 0u;
    if (os_avx512 && f512 && dq512 && bw512 && vl512) bits |= CAP_AVX512_CORE;
    return bits;
}

std::atomic<uint32_t> g_x86_caps{0u};

inline uint32_t get_x86_caps_bits() noexcept {
    uint32_t b = g_x86_caps.load(std::memory_order_relaxed);
    if ((b & CAP_INIT) == 0u) {
        b = detect_x86_caps_bits();
        g_x86_caps.store(b, std::memory_order_relaxed);
    }
    return b;
}
#endif

} // namespace

void wh3_scalar_plane_0transpose_tail(
    uint8_t* R,
    const uint8_t* A,
    const uint8_t* B,
    size_t strip_bytes,
    size_t start_off) noexcept
{
    scalar_plane_0transpose_tail_impl(R, A, B, strip_bytes, start_off);
}
void wh3_scalar_build_tag64_table(uint8_t* t, const uint8_t* a, size_t s, size_t l) noexcept { scalar_build_tag64_table(t, a, s, l); }
void wh3_scalar_apply_tag64_table(uint8_t* d, uint64_t m, const uint8_t* t, size_t s, size_t l) noexcept { scalar_apply_tag64_table(d, m, t, s, l); }
void wh3_scalar_gf64_matvec_lanes(uint8_t* o, const uint64_t* M, const uint8_t* r, uint32_t fr, uint32_t hc, size_t ls, size_t nl) noexcept { scalar_gf64_matvec_lanes(o, M, r, fr, hc, ls, nl); }
void wh3_scalar_r0_gf16_mul_add(uint8_t* d, const uint8_t* s, uint16_t c, size_t l) noexcept { scalar_r0_gf16_mul_add(d, s, c, l); }
void wh3_scalar_r0_gf32_mul_add(uint8_t* d, const uint8_t* s, uint32_t c, size_t l) noexcept { scalar_r0_gf32_mul_add(d, s, c, l); }
void wh3_scalar_r0_gf8_matmul(uint8_t* const* dp, size_t doff, const uint8_t* const* sp, size_t soff, const uint8_t* cf, uint32_t nr, uint32_t nc, size_t l) noexcept { scalar_r0_gf8_matmul(dp, doff, sp, soff, cf, nr, nc, l); }
void wh3_scalar_r0_gf16_matmul(uint8_t* const* dp, size_t doff, const uint8_t* const* sp, size_t soff, const uint16_t* cf, uint32_t nr, uint32_t nc, size_t l) noexcept { scalar_r0_gf16_matmul(dp, doff, sp, soff, cf, nr, nc, l); }
void wh3_scalar_r0_gf32_matmul(uint8_t* const* dp, size_t doff, const uint8_t* const* sp, size_t soff, const uint32_t* cf, uint32_t nr, uint32_t nc, size_t l) noexcept { scalar_r0_gf32_matmul(dp, doff, sp, soff, cf, nr, nc, l); }
void wh3_scalar_sample_feistel_cands(uint32_t* o, uint32_t tc, uint32_t sc, uint32_t b, uint32_t wt, uint64_t fk) noexcept { scalar_sample_feistel_cands(o, tc, sc, b, wt, fk); }
void wh3_scalar_fpe_bijection_batch(uint64_t* oy, const uint64_t* ix, const uint64_t* dom, const uint32_t* b, const uint64_t* k, uint32_t cnt) noexcept { scalar_fpe_bijection_batch(oy, ix, dom, b, k, cnt); }
uint64_t wh3_scalar_xor_aux_masks_u16(const uint16_t* c, uint32_t n, uint64_t mk) noexcept { return scalar_xor_aux_masks_u16(c, n, mk); }
uint64_t wh3_scalar_xor_aux_masks_u32(const uint32_t* c, uint32_t n, uint64_t mk) noexcept { return scalar_xor_aux_masks_u32(c, n, mk); }
void wh3_scalar_accum_sketch8_tags(uint64_t* bt, uint64_t* bf, const uint64_t* tt, const uint64_t* tf, uint32_t cb, uint32_t ce, uint64_t sk, bool hf) noexcept { scalar_accum_sketch8_tags(bt, bf, tt, tf, cb, ce, sk, hf); }
void wh3_scalar_propagate_peel_64b_u16(uint8_t* sb, const uint16_t* pc, const uint16_t* pd, const uint16_t* pe, uint32_t ts, uint32_t p0, const uint16_t* rd, const uint16_t* re, uint32_t qc, uint64_t* wb, uint32_t bw, uint32_t wo, uint32_t wc) noexcept { scalar_propagate_peel_64b_u16(sb, pc, pd, pe, ts, p0, rd, re, qc, wb, bw, wo, wc); }
void wh3_scalar_propagate_peel_64b_u32(uint8_t* sb, const uint32_t* pc, const uint16_t* pd, const uint32_t* pe, uint32_t ts, uint32_t p0, const uint16_t* rd, const uint32_t* re, uint32_t qc, uint64_t* wb, uint32_t bw, uint32_t wo, uint32_t wc) noexcept { scalar_propagate_peel_64b_u32(sb, pc, pd, pe, ts, p0, rd, re, qc, wb, bw, wo, wc); }

const Wh3KernelTable& wh3_kernels_scalar() noexcept {
    return kScalarTable;
}

const Wh3KernelTable& wh3_select_kernels(WirehairV3IsaOverride override_isa) noexcept {
#if defined(__x86_64__) || defined(_M_X64)
    const uint32_t caps = get_x86_caps_bits();
    constexpr uint32_t kNeedSsse3      = CAP_SSSE3 | CAP_SSE41 | CAP_PCLMUL;
    constexpr uint32_t kNeedAvx2       = CAP_AVX2 | CAP_PCLMUL;
    constexpr uint32_t kNeedAvx2Gfni   = CAP_AVX2 | CAP_GFNI | CAP_PCLMUL;
    constexpr uint32_t kNeedAvx512     = CAP_AVX512_CORE | CAP_PCLMUL;
    constexpr uint32_t kNeedAvx512Gfni = CAP_AVX512_CORE | CAP_GFNI | CAP_PCLMUL | CAP_VPCLMUL;

    switch (override_isa) {
        case WirehairV3Isa_Scalar:
            return wh3_kernels_scalar();
        case WirehairV3Isa_SSSE3:
#if defined(WH3_COMPILED_SSSE3)
            if ((caps & kNeedSsse3) == kNeedSsse3) return wh3_kernels_ssse3();
#endif
            return wh3_kernels_scalar();
        case WirehairV3Isa_AVX2:
#if defined(WH3_COMPILED_AVX2)
            if ((caps & kNeedAvx2) == kNeedAvx2) return wh3_kernels_avx2();
#endif
            return wh3_kernels_scalar();
        case WirehairV3Isa_AVX2_GFNI:
#if defined(WH3_COMPILED_AVX2_GFNI)
            if ((caps & kNeedAvx2Gfni) == kNeedAvx2Gfni) return wh3_kernels_avx2_gfni();
#endif
            return wh3_kernels_scalar();
        case WirehairV3Isa_AVX512:
#if defined(WH3_COMPILED_AVX512)
            if ((caps & kNeedAvx512) == kNeedAvx512) return wh3_kernels_avx512();
#endif
            return wh3_kernels_scalar();
        case WirehairV3Isa_AVX512_GFNI:
#if defined(WH3_COMPILED_AVX512_GFNI)
            if ((caps & kNeedAvx512Gfni) == kNeedAvx512Gfni) return wh3_kernels_avx512_gfni();
#endif
            return wh3_kernels_scalar();
        case WirehairV3Isa_NEON:
            return wh3_kernels_scalar();
        case WirehairV3Isa_Auto:
        case WirehairV3Isa_Padding:
        default:
#if defined(WH3_COMPILED_AVX512_GFNI)
            if ((caps & kNeedAvx512Gfni) == kNeedAvx512Gfni) return wh3_kernels_avx512_gfni();
#endif
#if defined(WH3_COMPILED_AVX512)
            if ((caps & kNeedAvx512) == kNeedAvx512) return wh3_kernels_avx512();
#endif
#if defined(WH3_COMPILED_AVX2_GFNI)
            if ((caps & kNeedAvx2Gfni) == kNeedAvx2Gfni) return wh3_kernels_avx2_gfni();
#endif
#if defined(WH3_COMPILED_AVX2)
            if ((caps & kNeedAvx2) == kNeedAvx2) return wh3_kernels_avx2();
#endif
#if defined(WH3_COMPILED_SSSE3)
            if ((caps & kNeedSsse3) == kNeedSsse3) return wh3_kernels_ssse3();
#endif
            return wh3_kernels_scalar();
    }
#elif defined(__aarch64__) || defined(_M_ARM64)
#if defined(WH3_COMPILED_NEON)
    if (override_isa == WirehairV3Isa_Auto || override_isa == WirehairV3Isa_NEON) {
        return wh3_kernels_neon();
    }
#endif
    (void)override_isa;
    return wh3_kernels_scalar();
#else
    (void)override_isa;
    return wh3_kernels_scalar();
#endif
}

} // namespace wirehair_v3
