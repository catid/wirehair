#include "wh3_kernels.hpp"
#include <atomic>
#include <cstring>
#if defined(_MSC_VER) && (defined(_M_X64) || defined(_M_IX86))
#include <intrin.h>
#endif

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
    if (len == 0u) return;
    if (count == 0u) {
        std::memset(dst, 0, len);
        return;
    }
    if (count == 1u) {
        if (dst != srcs[0]) std::memcpy(dst, srcs[0], len);
        return;
    }
    size_t i = 0;
    for (; i + 32 <= len; i += 32) {
        uint64_t a0 = load_u64(srcs[0] + i +  0);
        uint64_t a1 = load_u64(srcs[0] + i +  8);
        uint64_t a2 = load_u64(srcs[0] + i + 16);
        uint64_t a3 = load_u64(srcs[0] + i + 24);
        for (uint32_t k = 1u; k < count; ++k) {
            const uint8_t* sk = srcs[k] + i;
            a0 ^= load_u64(sk +  0);
            a1 ^= load_u64(sk +  8);
            a2 ^= load_u64(sk + 16);
            a3 ^= load_u64(sk + 24);
        }
        store_u64(dst + i +  0, a0);
        store_u64(dst + i +  8, a1);
        store_u64(dst + i + 16, a2);
        store_u64(dst + i + 24, a3);
    }
    for (; i + 8 <= len; i += 8) {
        uint64_t a0 = load_u64(srcs[0] + i);
        for (uint32_t k = 1u; k < count; ++k) {
            a0 ^= load_u64(srcs[k] + i);
        }
        store_u64(dst + i, a0);
    }
    for (; i < len; ++i) {
        uint8_t a0 = srcs[0][i];
        for (uint32_t k = 1u; k < count; ++k) {
            a0 ^= srcs[k][i];
        }
        dst[i] = a0;
    }
}

void scalar_xor_accum_multi(
    uint8_t* dst,
    const uint8_t* const* srcs,
    uint32_t count,
    size_t len) noexcept
{
    if (count == 0u) return;
    size_t i = 0;
    for (; i + 32 <= len; i += 32) {
        uint64_t a0 = load_u64(dst + i +  0);
        uint64_t a1 = load_u64(dst + i +  8);
        uint64_t a2 = load_u64(dst + i + 16);
        uint64_t a3 = load_u64(dst + i + 24);
        for (uint32_t k = 0u; k < count; ++k) {
            const uint8_t* sk = srcs[k] + i;
            a0 ^= load_u64(sk +  0);
            a1 ^= load_u64(sk +  8);
            a2 ^= load_u64(sk + 16);
            a3 ^= load_u64(sk + 24);
        }
        store_u64(dst + i +  0, a0);
        store_u64(dst + i +  8, a1);
        store_u64(dst + i + 16, a2);
        store_u64(dst + i + 24, a3);
    }
    for (; i + 8 <= len; i += 8) {
        uint64_t a0 = load_u64(dst + i);
        for (uint32_t k = 0u; k < count; ++k) {
            a0 ^= load_u64(srcs[k] + i);
        }
        store_u64(dst + i, a0);
    }
    for (; i < len; ++i) {
        uint8_t a0 = dst[i];
        for (uint32_t k = 0u; k < count; ++k) {
            a0 ^= srcs[k][i];
        }
        dst[i] = a0;
    }
}

void scalar_build_tag64_table(
    uint8_t* table_16x16,
    const uint8_t* aux64,
    size_t strip_stride,
    size_t strip_len) noexcept
{
    for (uint32_t nb = 0; nb < 16u; ++nb) {
        uint8_t* bank = table_16x16 + (static_cast<size_t>(nb) * 16u * strip_stride);
        std::memset(bank, 0, strip_len);
        for (uint32_t bit = 0; bit < 4u; ++bit) {
            const uint8_t* src = aux64 + (static_cast<size_t>(nb * 4u + bit) * strip_stride);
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
    const uint8_t* table_16x16,
    size_t strip_stride,
    size_t strip_len) noexcept
{
    if (mask64 == 0ULL) return;
    for (uint32_t nb = 0; nb < 16u; ++nb) {
        const uint32_t idx = static_cast<uint32_t>((mask64 >> (4u * nb)) & 0xFULL);
        if (idx != 0u) {
            const uint8_t* row = table_16x16 + (static_cast<size_t>(nb * 16u + idx) * strip_stride);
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
    const uint64_t* has_dep_bits,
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
        if (has_dep_bits != nullptr && ((has_dep_bits[t >> 6] >> (t & 63u)) & 1ULL) == 0ULL) {
            ep += d;
            continue;
        }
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

void scalar_propagate_peel_64b_u16(uint8_t* sb, const uint16_t* pc, const uint16_t* pd, const uint16_t* pe, const uint64_t* hd, uint32_t ts, uint32_t p0, const uint16_t* rd, const uint16_t* re, uint32_t qc, uint64_t* wb, uint32_t bw, uint32_t wo, uint32_t wc) noexcept {
    scalar_propagate_peel_64b_tmpl<uint16_t>(sb, pc, pd, pe, hd, ts, p0, rd, re, qc, wb, bw, wo, wc);
}
void scalar_propagate_peel_64b_u32(uint8_t* sb, const uint32_t* pc, const uint16_t* pd, const uint32_t* pe, const uint64_t* hd, uint32_t ts, uint32_t p0, const uint16_t* rd, const uint32_t* re, uint32_t qc, uint64_t* wb, uint32_t bw, uint32_t wo, uint32_t wc) noexcept {
    scalar_propagate_peel_64b_tmpl<uint32_t>(sb, pc, pd, pe, hd, ts, p0, rd, re, qc, wb, bw, wo, wc);
}

inline uint32_t scalar_ctz64_nz(uint64_t x) noexcept {
    uint32_t n = 0u;
    if ((x & 0xFFFFFFFFULL) == 0ULL) { n += 32u; x >>= 32; }
    if ((x & 0x0000FFFFULL) == 0ULL) { n += 16u; x >>= 16; }
    if ((x & 0x000000FFULL) == 0ULL) { n +=  8u; x >>=  8; }
    if ((x & 0x0000000FULL) == 0ULL) { n +=  4u; x >>=  4; }
    if ((x & 0x00000003ULL) == 0ULL) { n +=  2u; x >>=  2; }
    if ((x & 0x00000001ULL) == 0ULL) { n +=  1u; }
    return n;
}

template <typename ColIdx>
void scalar_exec_peel_stage2_tmpl(
    uint8_t* col_base,
    size_t col_stride,
    const Wh3RxStripView& rx_view,
    const uint32_t* piv_row,
    const ColIdx* piv_col,
    const uint16_t* peel_deg,
    const ColIdx* peel_edges,
    uint32_t t_start,
    uint32_t t_end,
    size_t strip_len) noexcept
{
    const ColIdx* ep = peel_edges;
    for (uint32_t t = t_start; t < t_end; ++t) {
        const uint32_t r = piv_row[t];
        const uint32_t d = peel_deg[t];
        uint8_t* dst = col_base + static_cast<size_t>(piv_col[t]) * col_stride;
        if (r < rx_view.n_rx) {
            std::memcpy(dst, rx_view.ptr(r), strip_len);
        } else {
            std::memset(dst, 0, strip_len);
        }
        for (uint32_t k = 0u; k < d; ++k) {
            scalar_xor_buf(dst, col_base + static_cast<size_t>(ep[k]) * col_stride, strip_len);
        }
        ep += d;
    }
}

void scalar_exec_peel_stage2_u16(uint8_t* cb, size_t cs, const Wh3RxStripView& rv, const uint32_t* pr, const uint16_t* pc, const uint16_t* pd, const uint16_t* pe, uint32_t ts, uint32_t te, size_t sl) noexcept {
    scalar_exec_peel_stage2_tmpl<uint16_t>(cb, cs, rv, pr, pc, pd, pe, ts, te, sl);
}
void scalar_exec_peel_stage2_u32(uint8_t* cb, size_t cs, const Wh3RxStripView& rv, const uint32_t* pr, const uint32_t* pc, const uint16_t* pd, const uint32_t* pe, uint32_t ts, uint32_t te, size_t sl) noexcept {
    scalar_exec_peel_stage2_tmpl<uint32_t>(cb, cs, rv, pr, pc, pd, pe, ts, te, sl);
}

template <typename ColIdx>
void scalar_exec_res_rhs_tmpl(
    uint8_t* strip_res,
    size_t res_stride,
    const uint8_t* col_base,
    size_t col_stride,
    const Wh3RxStripView& rx_view,
    const uint32_t* res_rows,
    const uint16_t* res_deg,
    const ColIdx* res_edges,
    uint32_t q_count,
    size_t strip_len) noexcept
{
    const ColIdx* rp = res_edges;
    for (uint32_t k = 0u; k < q_count; ++k) {
        const uint32_t r = res_rows[k];
        const uint32_t d = res_deg[k];
        uint8_t* dst = strip_res + static_cast<size_t>(k) * res_stride;
        if (r < rx_view.n_rx) {
            std::memcpy(dst, rx_view.ptr(r), strip_len);
        } else {
            std::memset(dst, 0, strip_len);
        }
        for (uint32_t j = 0u; j < d; ++j) {
            scalar_xor_buf(dst, col_base + static_cast<size_t>(rp[j]) * col_stride, strip_len);
        }
        rp += d;
    }
}

void scalar_exec_res_rhs_u16(uint8_t* sr, size_t rs, const uint8_t* cb, size_t cs, const Wh3RxStripView& rv, const uint32_t* rr, const uint16_t* rd, const uint16_t* re, uint32_t qc, size_t sl) noexcept {
    scalar_exec_res_rhs_tmpl<uint16_t>(sr, rs, cb, cs, rv, rr, rd, re, qc, sl);
}
void scalar_exec_res_rhs_u32(uint8_t* sr, size_t rs, const uint8_t* cb, size_t cs, const Wh3RxStripView& rv, const uint32_t* rr, const uint16_t* rd, const uint32_t* re, uint32_t qc, size_t sl) noexcept {
    scalar_exec_res_rhs_tmpl<uint32_t>(sr, rs, cb, cs, rv, rr, rd, re, qc, sl);
}

void scalar_accum_sketch8_strip(
    uint8_t* strip_buckets,
    size_t bkt_stride,
    const uint8_t* col_base,
    size_t col_stride,
    uint32_t c_beg,
    uint32_t c_end,
    uint64_t sketch_key,
    size_t strip_len) noexcept
{
    for (uint32_t c = c_beg; c < c_end; ++c) {
        const uint64_t h48 = wh3_cube8_sketch48(c, sketch_key);
        const uint8_t* sp  = col_base + static_cast<size_t>(c) * col_stride;
        for (uint32_t bk = 0u; bk < 8u; ++bk) {
            const uint32_t idx = bk * 64u + static_cast<uint32_t>((h48 >> (6u * bk)) & 63ULL);
            scalar_xor_buf(strip_buckets + static_cast<size_t>(idx) * bkt_stride, sp, strip_len);
        }
    }
}

void scalar_finalize_enc_cols(
    uint8_t* enc_col_base,
    size_t block_bytes,
    const uint8_t* src_col_base,
    size_t src_col_stride,
    const uint64_t* total_tag,
    const uint64_t* total_free,
    uint32_t c_beg,
    uint32_t c_end,
    uint64_t mask_key,
    const uint8_t* x_free_base,
    const uint8_t* tag_table_16x16,
    size_t sc,
    size_t strip_len,
    bool has_free) noexcept
{
    for (uint32_t c = c_beg; c < c_end; ++c) {
        uint8_t* dst = enc_col_base + static_cast<size_t>(c) * block_bytes;
        if (total_tag == nullptr) {
            std::memset(dst, 0, strip_len);
            scalar_apply_tag64_table(dst, wh3_col_aux_mask64(mask_key, c), tag_table_16x16, sc, strip_len);
            continue;
        }
        const uint8_t* src = src_col_base + static_cast<size_t>(c) * src_col_stride;
        if (dst != src) {
            std::memcpy(dst, src, strip_len);
        }
        if (has_free) {
            uint64_t fr = total_free[c];
            while (fr != 0ULL) {
                const uint32_t a = scalar_ctz64_nz(fr);
                scalar_xor_buf(dst, x_free_base + static_cast<size_t>(a) * sc, strip_len);
                fr &= (fr - 1ULL);
            }
        }
        const uint64_t fused = total_tag[c] ^ wh3_col_aux_mask64(mask_key, c);
        scalar_apply_tag64_table(dst, fused, tag_table_16x16, sc, strip_len);
    }
}

template <typename ColIdx>
void scalar_finalize_dec_out_tmpl(
    uint8_t* out_blocks_base,
    size_t block_bytes,
    const uint8_t* col_base,
    size_t col_stride,
    const uint32_t* miss_sys_ids,
    const uint32_t* miss_tap_off,
    const ColIdx* miss_tap_cols,
    const uint64_t* miss_fused_tag,
    const uint64_t* miss_fused_free,
    uint32_t idx_beg,
    uint32_t idx_end,
    const uint8_t* x_free_base,
    const uint8_t* tag_table_16x16,
    size_t sc,
    size_t strip_len,
    bool has_free) noexcept
{
    for (uint32_t idx = idx_beg; idx < idx_end; ++idx) {
        uint8_t* dst = out_blocks_base + static_cast<size_t>(miss_sys_ids[idx]) * block_bytes;
        const uint32_t tbeg = miss_tap_off[idx];
        const uint32_t tend = miss_tap_off[idx + 1u];
        if (tbeg < tend) {
            std::memcpy(dst, col_base + static_cast<size_t>(miss_tap_cols[tbeg]) * col_stride, strip_len);
            for (uint32_t e = tbeg + 1u; e < tend; ++e) {
                scalar_xor_buf(dst, col_base + static_cast<size_t>(miss_tap_cols[e]) * col_stride, strip_len);
            }
        } else {
            std::memset(dst, 0, strip_len);
        }
        if (has_free) {
            uint64_t fr = miss_fused_free[idx];
            while (fr != 0ULL) {
                const uint32_t a = scalar_ctz64_nz(fr);
                scalar_xor_buf(dst, x_free_base + static_cast<size_t>(a) * sc, strip_len);
                fr &= (fr - 1ULL);
            }
        }
        scalar_apply_tag64_table(dst, miss_fused_tag[idx], tag_table_16x16, sc, strip_len);
    }
}

void scalar_finalize_dec_out_u16(uint8_t* ob, size_t bb, const uint8_t* cb, size_t cs, const uint32_t* msi, const uint32_t* mto, const uint16_t* mtc, const uint64_t* mft, const uint64_t* mff, uint32_t ib, uint32_t ie, const uint8_t* xfb, const uint8_t* tt, size_t sc, size_t sl, bool hf) noexcept {
    scalar_finalize_dec_out_tmpl<uint16_t>(ob, bb, cb, cs, msi, mto, mtc, mft, mff, ib, ie, xfb, tt, sc, sl, hf);
}
void scalar_finalize_dec_out_u32(uint8_t* ob, size_t bb, const uint8_t* cb, size_t cs, const uint32_t* msi, const uint32_t* mto, const uint32_t* mtc, const uint64_t* mft, const uint64_t* mff, uint32_t ib, uint32_t ie, const uint8_t* xfb, const uint8_t* tt, size_t sc, size_t sl, bool hf) noexcept {
    scalar_finalize_dec_out_tmpl<uint32_t>(ob, bb, cb, cs, msi, mto, mtc, mft, mff, ib, ie, xfb, tt, sc, sl, hf);
}

template <typename ColIdx>
void scalar_exec_peel_homog_tmpl(
    uint8_t* col_base,
    size_t col_stride,
    const ColIdx* piv_col,
    const uint16_t* peel_deg,
    const ColIdx* peel_edges_anchor,
    const uint64_t* has_dep_bits,
    uint32_t t_start,
    uint32_t t_end,
    size_t strip_len,
    bool reverse) noexcept
{
    const ColIdx* ep = peel_edges_anchor;
    if (reverse) {
        for (uint32_t t = t_end; t > t_start; ) {
            --t;
            const uint32_t d = peel_deg[t];
            ep -= d;
            if (has_dep_bits != nullptr && ((has_dep_bits[t >> 6] >> (t & 63u)) & 1ULL) == 0ULL) continue;
            uint8_t* dst = col_base + static_cast<size_t>(piv_col[t]) * col_stride;
            for (uint32_t k = 0u; k < d; ++k) {
                scalar_xor_buf(dst, col_base + static_cast<size_t>(ep[k]) * col_stride, strip_len);
            }
        }
    } else {
        for (uint32_t t = t_start; t < t_end; ++t) {
            const uint32_t d = peel_deg[t];
            if (has_dep_bits == nullptr || ((has_dep_bits[t >> 6] >> (t & 63u)) & 1ULL) != 0ULL) {
                uint8_t* dst = col_base + static_cast<size_t>(piv_col[t]) * col_stride;
                for (uint32_t k = 0u; k < d; ++k) {
                    scalar_xor_buf(dst, col_base + static_cast<size_t>(ep[k]) * col_stride, strip_len);
                }
            }
            ep += d;
        }
    }
}

void scalar_exec_peel_homog_u16(uint8_t* cb, size_t cs, const uint16_t* pc, const uint16_t* pd, const uint16_t* pa, const uint64_t* hd, uint32_t ts, uint32_t te, size_t sl, bool rev) noexcept {
    scalar_exec_peel_homog_tmpl<uint16_t>(cb, cs, pc, pd, pa, hd, ts, te, sl, rev);
}
void scalar_exec_peel_homog_u32(uint8_t* cb, size_t cs, const uint32_t* pc, const uint16_t* pd, const uint32_t* pa, const uint64_t* hd, uint32_t ts, uint32_t te, size_t sl, bool rev) noexcept {
    scalar_exec_peel_homog_tmpl<uint32_t>(cb, cs, pc, pd, pa, hd, ts, te, sl, rev);
}

void scalar_exec_m4ri_targets(
    uint8_t* dst_rows,
    size_t dst_stride,
    const uint8_t* src_base,
    size_t src_stride,
    const uint32_t* ops,
    uint32_t n_ops,
    size_t strip_len,
    bool single_src) noexcept
{
    if (single_src) {
        for (uint32_t i = 0u; i < n_ops; ++i) {
            scalar_xor_buf(dst_rows + static_cast<size_t>(ops[i] >> 6) * dst_stride, src_base, strip_len);
        }
    } else {
        for (uint32_t i = 0u; i < n_ops; ++i) {
            const uint32_t op = ops[i];
            scalar_xor_buf(dst_rows + static_cast<size_t>(op >> 6) * dst_stride,
                           src_base + static_cast<size_t>(op & 63u) * src_stride,
                           strip_len);
        }
    }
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
    scalar_propagate_peel_64b_u32,
    scalar_exec_peel_stage2_u16,
    scalar_exec_peel_stage2_u32,
    scalar_exec_res_rhs_u16,
    scalar_exec_res_rhs_u32,
    scalar_accum_sketch8_strip,
    scalar_finalize_enc_cols,
    scalar_finalize_dec_out_u16,
    scalar_finalize_dec_out_u32,
    scalar_exec_peel_homog_u16,
    scalar_exec_peel_homog_u32,
    scalar_exec_m4ri_targets
};

#if defined(__x86_64__) || defined(_M_X64)
inline void cpuid_ex(uint32_t leaf, uint32_t subleaf, uint32_t out[4]) noexcept {
#if defined(_MSC_VER)
    int cpu_info[4] = {0, 0, 0, 0};
    __cpuidex(cpu_info, static_cast<int>(leaf), static_cast<int>(subleaf));
    for (int i = 0; i < 4; ++i) out[i] = static_cast<uint32_t>(cpu_info[i]);
#else
    __asm__ volatile(
        "cpuid"
        : "=a"(out[0]), "=b"(out[1]), "=c"(out[2]), "=d"(out[3])
        : "a"(leaf), "c"(subleaf));
#endif
}

inline uint64_t xgetbv_0() noexcept {
#if defined(_MSC_VER)
    return _xgetbv(0u);
#else
    uint32_t eax = 0, edx = 0;
    __asm__ volatile(".byte 0x0f, 0x01, 0xd0" : "=a"(eax), "=d"(edx) : "c"(0));
    return (static_cast<uint64_t>(edx) << 32) | eax;
#endif
}

uint32_t detect_x86_caps_bits() noexcept {
    uint32_t bits = WH3_X86_CAP_INIT;
    uint32_t r0[4] = {};
    cpuid_ex(0u, 0u, r0);
    const uint32_t max_leaf = r0[0];
    if (max_leaf < 1u) return bits;

    uint32_t r1[4] = {};
    cpuid_ex(1u, 0u, r1);
    if ((r1[2] >> 1) & 1u)  bits |= WH3_X86_CAP_PCLMUL;
    if ((r1[2] >> 9) & 1u)  bits |= WH3_X86_CAP_SSSE3;
    if ((r1[2] >> 19) & 1u) bits |= WH3_X86_CAP_SSE41;
    if ((r1[2] >> 23) & 1u) bits |= WH3_X86_CAP_POPCNT;
    const bool osxsave = ((r1[2] >> 27) & 1u) != 0u;
    const bool avx     = ((r1[2] >> 28) & 1u) != 0u;

    if (!osxsave || !avx || max_leaf < 7u) return bits;

    const uint64_t xcr0 = xgetbv_0();
    const bool os_avx    = (xcr0 & 0x6ULL) == 0x6ULL;
    const bool os_avx512 = (xcr0 & 0xE6ULL) == 0xE6ULL;
    if (!os_avx) return bits;

    uint32_t r7[4] = {};
    cpuid_ex(7u, 0u, r7);
    if ((r7[1] >> 5) & 1u)  bits |= WH3_X86_CAP_AVX2;
    if ((r7[2] >> 8) & 1u)  bits |= WH3_X86_CAP_GFNI;
    if ((r7[2] >> 10) & 1u) bits |= WH3_X86_CAP_VPCLMUL;

    const bool f512  = ((r7[1] >> 16) & 1u) != 0u;
    const bool dq512 = ((r7[1] >> 17) & 1u) != 0u;
    const bool bw512 = ((r7[1] >> 30) & 1u) != 0u;
    const bool vl512 = ((r7[1] >> 31) & 1u) != 0u;
    if (os_avx512 && f512 && dq512 && bw512 && vl512) bits |= WH3_X86_CAP_AVX512_CORE;
    return bits;
}

std::atomic<uint32_t> g_x86_caps{0u};

inline uint32_t get_x86_caps_bits() noexcept {
    uint32_t b = g_x86_caps.load(std::memory_order_relaxed);
    if ((b & WH3_X86_CAP_INIT) == 0u) {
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
void wh3_scalar_propagate_peel_64b_u16(uint8_t* sb, const uint16_t* pc, const uint16_t* pd, const uint16_t* pe, const uint64_t* hd, uint32_t ts, uint32_t p0, const uint16_t* rd, const uint16_t* re, uint32_t qc, uint64_t* wb, uint32_t bw, uint32_t wo, uint32_t wc) noexcept { scalar_propagate_peel_64b_u16(sb, pc, pd, pe, hd, ts, p0, rd, re, qc, wb, bw, wo, wc); }
void wh3_scalar_propagate_peel_64b_u32(uint8_t* sb, const uint32_t* pc, const uint16_t* pd, const uint32_t* pe, const uint64_t* hd, uint32_t ts, uint32_t p0, const uint16_t* rd, const uint32_t* re, uint32_t qc, uint64_t* wb, uint32_t bw, uint32_t wo, uint32_t wc) noexcept { scalar_propagate_peel_64b_u32(sb, pc, pd, pe, hd, ts, p0, rd, re, qc, wb, bw, wo, wc); }
void wh3_scalar_exec_peel_stage2_u16(uint8_t* cb, size_t cs, const Wh3RxStripView& rv, const uint32_t* pr, const uint16_t* pc, const uint16_t* pd, const uint16_t* pe, uint32_t ts, uint32_t te, size_t sl) noexcept { scalar_exec_peel_stage2_u16(cb, cs, rv, pr, pc, pd, pe, ts, te, sl); }
void wh3_scalar_exec_peel_stage2_u32(uint8_t* cb, size_t cs, const Wh3RxStripView& rv, const uint32_t* pr, const uint32_t* pc, const uint16_t* pd, const uint32_t* pe, uint32_t ts, uint32_t te, size_t sl) noexcept { scalar_exec_peel_stage2_u32(cb, cs, rv, pr, pc, pd, pe, ts, te, sl); }
void wh3_scalar_exec_res_rhs_u16(uint8_t* sr, size_t rs, const uint8_t* cb, size_t cs, const Wh3RxStripView& rv, const uint32_t* rr, const uint16_t* rd, const uint16_t* re, uint32_t qc, size_t sl) noexcept { scalar_exec_res_rhs_u16(sr, rs, cb, cs, rv, rr, rd, re, qc, sl); }
void wh3_scalar_exec_res_rhs_u32(uint8_t* sr, size_t rs, const uint8_t* cb, size_t cs, const Wh3RxStripView& rv, const uint32_t* rr, const uint16_t* rd, const uint32_t* re, uint32_t qc, size_t sl) noexcept { scalar_exec_res_rhs_u32(sr, rs, cb, cs, rv, rr, rd, re, qc, sl); }
void wh3_scalar_accum_sketch8_strip(uint8_t* sb, size_t bs, const uint8_t* cb, size_t cs, uint32_t c0, uint32_t c1, uint64_t sk, size_t sl) noexcept { scalar_accum_sketch8_strip(sb, bs, cb, cs, c0, c1, sk, sl); }
void wh3_scalar_finalize_enc_cols(uint8_t* eb, size_t bb, const uint8_t* sb, size_t ss, const uint64_t* tt, const uint64_t* tf, uint32_t c0, uint32_t c1, uint64_t mk, const uint8_t* xf, const uint8_t* tab, size_t sc, size_t sl, bool hf) noexcept { scalar_finalize_enc_cols(eb, bb, sb, ss, tt, tf, c0, c1, mk, xf, tab, sc, sl, hf); }
void wh3_scalar_finalize_dec_out_u16(uint8_t* ob, size_t bb, const uint8_t* cb, size_t cs, const uint32_t* msi, const uint32_t* mto, const uint16_t* mtc, const uint64_t* mft, const uint64_t* mff, uint32_t ib, uint32_t ie, const uint8_t* xfb, const uint8_t* tt, size_t sc, size_t sl, bool hf) noexcept { scalar_finalize_dec_out_u16(ob, bb, cb, cs, msi, mto, mtc, mft, mff, ib, ie, xfb, tt, sc, sl, hf); }
void wh3_scalar_finalize_dec_out_u32(uint8_t* ob, size_t bb, const uint8_t* cb, size_t cs, const uint32_t* msi, const uint32_t* mto, const uint32_t* mtc, const uint64_t* mft, const uint64_t* mff, uint32_t ib, uint32_t ie, const uint8_t* xfb, const uint8_t* tt, size_t sc, size_t sl, bool hf) noexcept { scalar_finalize_dec_out_u32(ob, bb, cb, cs, msi, mto, mtc, mft, mff, ib, ie, xfb, tt, sc, sl, hf); }
void wh3_scalar_exec_peel_homog_u16(uint8_t* cb, size_t cs, const uint16_t* pc, const uint16_t* pd, const uint16_t* pa, const uint64_t* hd, uint32_t ts, uint32_t te, size_t sl, bool rev) noexcept { scalar_exec_peel_homog_u16(cb, cs, pc, pd, pa, hd, ts, te, sl, rev); }
void wh3_scalar_exec_peel_homog_u32(uint8_t* cb, size_t cs, const uint32_t* pc, const uint16_t* pd, const uint32_t* pa, const uint64_t* hd, uint32_t ts, uint32_t te, size_t sl, bool rev) noexcept { scalar_exec_peel_homog_u32(cb, cs, pc, pd, pa, hd, ts, te, sl, rev); }
void wh3_scalar_exec_m4ri_targets(uint8_t* dr, size_t ds, const uint8_t* sb, size_t ss, const uint32_t* ops, uint32_t n, size_t sl, bool s1) noexcept { scalar_exec_m4ri_targets(dr, ds, sb, ss, ops, n, sl, s1); }

const Wh3KernelTable& wh3_kernels_scalar() noexcept {
    return kScalarTable;
}

const Wh3KernelTable& wh3_select_kernels_for_x86_caps(WirehairV3IsaOverride override_isa, uint32_t caps) noexcept {
#if defined(__x86_64__) || defined(_M_X64)
    constexpr uint32_t kNeedSsse3      = WH3_X86_CAP_SSSE3 | WH3_X86_CAP_SSE41 | WH3_X86_CAP_PCLMUL;
    constexpr uint32_t kNeedAvx2       = WH3_X86_CAP_AVX2 | WH3_X86_CAP_PCLMUL;
    constexpr uint32_t kNeedAvx2Gfni   = WH3_X86_CAP_AVX2 | WH3_X86_CAP_GFNI | WH3_X86_CAP_PCLMUL;
    constexpr uint32_t kNeedAvx512     = WH3_X86_CAP_AVX512_CORE | WH3_X86_CAP_AVX2 | WH3_X86_CAP_POPCNT | WH3_X86_CAP_PCLMUL;
    constexpr uint32_t kNeedAvx512Gfni = WH3_X86_CAP_AVX512_CORE | WH3_X86_CAP_AVX2 | WH3_X86_CAP_POPCNT | WH3_X86_CAP_GFNI | WH3_X86_CAP_PCLMUL | WH3_X86_CAP_VPCLMUL;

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
#else
    (void)override_isa;
    (void)caps;
    return wh3_kernels_scalar();
#endif
}

const Wh3KernelTable& wh3_select_kernels(WirehairV3IsaOverride override_isa) noexcept {
#if defined(__x86_64__) || defined(_M_X64)
    return wh3_select_kernels_for_x86_caps(override_isa, get_x86_caps_bits());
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
