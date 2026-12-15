#include "../wh3_kernels.hpp"
#if defined(__aarch64__) || defined(_M_ARM64)
#include <arm_neon.h>
#endif
#include <cstring>

namespace wirehair_v3 {
#if defined(__aarch64__) || defined(_M_ARM64)
namespace {

// Strictly ARMv8.0-A clean NEON (balanced 2-input veorq_u8 across 4 SIMD pipes; ZERO EOR3/SHA3!)
void neon_xor_buf(uint8_t* dst, const uint8_t* src, size_t len) noexcept {
    size_t i = 0;
    for (; i + 64 <= len; i += 64) {
        vst1q_u8(dst + i +  0, veorq_u8(vld1q_u8(dst + i +  0), vld1q_u8(src + i +  0)));
        vst1q_u8(dst + i + 16, veorq_u8(vld1q_u8(dst + i + 16), vld1q_u8(src + i + 16)));
        vst1q_u8(dst + i + 32, veorq_u8(vld1q_u8(dst + i + 32), vld1q_u8(src + i + 32)));
        vst1q_u8(dst + i + 48, veorq_u8(vld1q_u8(dst + i + 48), vld1q_u8(src + i + 48)));
    }
    for (; i + 16 <= len; i += 16) {
        vst1q_u8(dst + i, veorq_u8(vld1q_u8(dst + i), vld1q_u8(src + i)));
    }
    for (; i < len; ++i) dst[i] ^= src[i];
}

void neon_xor_assign_multi(uint8_t* dst, const uint8_t* const* srcs, uint32_t count, size_t len) noexcept {
    if (count == 0u) { std::memset(dst, 0, len); return; }
    if (count == 1u) { std::memcpy(dst, srcs[0], len); return; }
    size_t i = 0;
    for (; i + 64 <= len; i += 64) {
        uint8x16_t a0 = vld1q_u8(srcs[0] + i +  0);
        uint8x16_t a1 = vld1q_u8(srcs[0] + i + 16);
        uint8x16_t a2 = vld1q_u8(srcs[0] + i + 32);
        uint8x16_t a3 = vld1q_u8(srcs[0] + i + 48);
        for (uint32_t k = 1u; k < count; ++k) {
            const uint8_t* sk = srcs[k] + i;
            a0 = veorq_u8(a0, vld1q_u8(sk +  0));
            a1 = veorq_u8(a1, vld1q_u8(sk + 16));
            a2 = veorq_u8(a2, vld1q_u8(sk + 32));
            a3 = veorq_u8(a3, vld1q_u8(sk + 48));
        }
        vst1q_u8(dst + i +  0, a0);
        vst1q_u8(dst + i + 16, a1);
        vst1q_u8(dst + i + 32, a2);
        vst1q_u8(dst + i + 48, a3);
    }
    for (; i + 16 <= len; i += 16) {
        uint8x16_t a0 = vld1q_u8(srcs[0] + i);
        for (uint32_t k = 1u; k < count; ++k) a0 = veorq_u8(a0, vld1q_u8(srcs[k] + i));
        vst1q_u8(dst + i, a0);
    }
    for (; i < len; ++i) {
        uint8_t a0 = srcs[0][i];
        for (uint32_t k = 1u; k < count; ++k) a0 ^= srcs[k][i];
        dst[i] = a0;
    }
}

void neon_xor_accum_multi(uint8_t* dst, const uint8_t* const* srcs, uint32_t count, size_t len) noexcept {
    if (count == 0u) return;
    size_t i = 0;
    for (; i + 64 <= len; i += 64) {
        uint8x16_t a0 = vld1q_u8(dst + i +  0);
        uint8x16_t a1 = vld1q_u8(dst + i + 16);
        uint8x16_t a2 = vld1q_u8(dst + i + 32);
        uint8x16_t a3 = vld1q_u8(dst + i + 48);
        for (uint32_t k = 0u; k < count; ++k) {
            const uint8_t* sk = srcs[k] + i;
            a0 = veorq_u8(a0, vld1q_u8(sk +  0));
            a1 = veorq_u8(a1, vld1q_u8(sk + 16));
            a2 = veorq_u8(a2, vld1q_u8(sk + 32));
            a3 = veorq_u8(a3, vld1q_u8(sk + 48));
        }
        vst1q_u8(dst + i +  0, a0);
        vst1q_u8(dst + i + 16, a1);
        vst1q_u8(dst + i + 32, a2);
        vst1q_u8(dst + i + 48, a3);
    }
    for (; i + 16 <= len; i += 16) {
        uint8x16_t a0 = vld1q_u8(dst + i);
        for (uint32_t k = 0u; k < count; ++k) a0 = veorq_u8(a0, vld1q_u8(srcs[k] + i));
        vst1q_u8(dst + i, a0);
    }
    for (; i < len; ++i) {
        uint8_t a0 = dst[i];
        for (uint32_t k = 0u; k < count; ++k) a0 ^= srcs[k][i];
        dst[i] = a0;
    }
}

void neon_build_tag64_table(uint8_t* table_16x16, const uint8_t* aux64, size_t strip_stride, size_t strip_len) noexcept {
    for (uint32_t nb = 0; nb < 16u; ++nb) {
        uint8_t* bank = table_16x16 + static_cast<size_t>(nb) * 16u * strip_stride;
        std::memset(bank, 0, strip_len);
        for (uint32_t bit = 0; bit < 4u; ++bit) {
            const uint8_t* src = aux64 + static_cast<size_t>(nb * 4u + bit) * strip_stride;
            const uint32_t step = 1u << bit;
            std::memcpy(bank + step * strip_stride, src, strip_len);
            for (uint32_t m = 1u; m < step; ++m) {
                uint8_t* out = bank + (step + m) * strip_stride;
                const uint8_t* prev = bank + m * strip_stride;
                size_t i = 0;
                for (; i + 16 <= strip_len; i += 16) {
                    vst1q_u8(out + i, veorq_u8(vld1q_u8(prev + i), vld1q_u8(src + i)));
                }
                for (; i < strip_len; ++i) out[i] = static_cast<uint8_t>(prev[i] ^ src[i]);
            }
        }
    }
}

void neon_apply_tag64_table(uint8_t* dst, uint64_t mask64, const uint8_t* table_16x16, size_t strip_stride, size_t strip_len) noexcept {
    if (mask64 == 0ULL) return;
    for (uint32_t nb = 0; nb < 16u; ++nb) {
        const uint32_t idx = static_cast<uint32_t>((mask64 >> (4u * nb)) & 0xFULL);
        if (idx != 0u) neon_xor_buf(dst, table_16x16 + static_cast<size_t>(nb * 16u + idx) * strip_stride, strip_len);
    }
}

void neon_plane_0transpose_mul_theta(
    uint8_t* R_planes,
    const uint8_t* A_planes,
    const uint8_t* B_planes,
    uint32_t num_blocks8,
    size_t strip_bytes) noexcept
{
    static constexpr uint8_t kRol8[16] = {7,0,1,2,3,4,5,6, 15,8,9,10,11,12,13,14};
    const uint8x16_t idx_rol8 = vld1q_u8(kRol8);
    for (uint32_t blk = 0; blk < num_blocks8; ++blk) {
        const size_t base = static_cast<size_t>(blk) * 8u * strip_bytes;
        const uint8_t* A = A_planes + base;
        const uint8_t* B = B_planes + base;
        uint8_t* R       = R_planes + base;
        size_t off = 0;
        for (; off + 16 <= strip_bytes; off += 16) {
            const uint8x16_t b7 = vld1q_u8(B + 7 * strip_bytes + off);
            const uint8x16_t hi = vreinterpretq_u8_u64(vshrq_n_u64(vreinterpretq_u64_u8(b7), 56));
            // Reverse plane order 7..0 guarantees R == A and R == B in-place safety!
            vst1q_u8(R + 7 * strip_bytes + off, veorq_u8(vld1q_u8(A + 7 * strip_bytes + off), vld1q_u8(B + 6 * strip_bytes + off)));
            vst1q_u8(R + 6 * strip_bytes + off, veorq_u8(vld1q_u8(A + 6 * strip_bytes + off), vld1q_u8(B + 5 * strip_bytes + off)));
            vst1q_u8(R + 5 * strip_bytes + off, veorq_u8(vld1q_u8(A + 5 * strip_bytes + off), vld1q_u8(B + 4 * strip_bytes + off)));
            vst1q_u8(R + 4 * strip_bytes + off, veorq_u8(veorq_u8(vld1q_u8(A + 4 * strip_bytes + off), vld1q_u8(B + 3 * strip_bytes + off)), hi));
            vst1q_u8(R + 3 * strip_bytes + off, veorq_u8(veorq_u8(vld1q_u8(A + 3 * strip_bytes + off), vld1q_u8(B + 2 * strip_bytes + off)), hi));
            vst1q_u8(R + 2 * strip_bytes + off, veorq_u8(vld1q_u8(A + 2 * strip_bytes + off), vld1q_u8(B + 1 * strip_bytes + off)));
            vst1q_u8(R + 1 * strip_bytes + off, veorq_u8(veorq_u8(vld1q_u8(A + 1 * strip_bytes + off), vld1q_u8(B + 0 * strip_bytes + off)), hi));
            vst1q_u8(R + 0 * strip_bytes + off, veorq_u8(vld1q_u8(A + 0 * strip_bytes + off), vqtbl1q_u8(b7, idx_rol8)));
        }
        if (off < strip_bytes) {
            wh3_scalar_plane_0transpose_tail(R, A, B, strip_bytes, off);
        }
    }
}

void neon_r0_gf8_mul_add(uint8_t* dst, const uint8_t* src, uint8_t coeff, size_t len) noexcept {
    if (coeff == 0u) return;
    if (coeff == 1u) { neon_xor_buf(dst, src, len); return; }
    uint8_t lut_lo[16], lut_hi[16];
    gf8_build_nibble_luts(coeff, lut_lo, lut_hi);
    const uint8x16_t t_lo   = vld1q_u8(lut_lo);
    const uint8x16_t t_hi   = vld1q_u8(lut_hi);
    const uint8x16_t mask0f = vdupq_n_u8(0x0Fu);
    size_t i = 0;
    for (; i + 16 <= len; i += 16) {
        const uint8x16_t v  = vld1q_u8(src + i);
        const uint8x16_t lo = vandq_u8(v, mask0f);
        const uint8x16_t hi = vshrq_n_u8(v, 4);
        const uint8x16_t p  = veorq_u8(vqtbl1q_u8(t_lo, lo), vqtbl1q_u8(t_hi, hi));
        vst1q_u8(dst + i, veorq_u8(vld1q_u8(dst + i), p));
    }
    for (; i < len; ++i) {
        const uint8_t v = src[i];
        dst[i] ^= static_cast<uint8_t>(lut_lo[v & 0x0Fu] ^ lut_hi[v >> 4]);
    }
}

// Shared-nibble 4-row x 32B (2-vec) ARMv8.0-A NEON GF(2^8) GEMM (21 <= 32 NEON registers, 0 EOR3!)
void neon_r0_gf8_matmul(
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
    if (n_cols == 0u) {
        for (uint32_t r = 0; r < n_rows; ++r) std::memset(dst_ptrs[r] + dst_off, 0, len);
        return;
    }
    const uint8x16_t mask0f = vdupq_n_u8(0x0Fu);
    uint32_t r = 0u;
    for (; r + 4u <= n_rows; r += 4u) {
        uint8_t* d0 = dst_ptrs[r + 0u] + dst_off;
        uint8_t* d1 = dst_ptrs[r + 1u] + dst_off;
        uint8_t* d2 = dst_ptrs[r + 2u] + dst_off;
        uint8_t* d3 = dst_ptrs[r + 3u] + dst_off;
        const uint8_t* cr0 = coeffs_rxc + static_cast<size_t>(r + 0u) * n_cols;
        const uint8_t* cr1 = coeffs_rxc + static_cast<size_t>(r + 1u) * n_cols;
        const uint8_t* cr2 = coeffs_rxc + static_cast<size_t>(r + 2u) * n_cols;
        const uint8_t* cr3 = coeffs_rxc + static_cast<size_t>(r + 3u) * n_cols;
        size_t off = 0u;
        for (; off + 32u <= len; off += 32u) {
            uint8x16_t a0_0 = vdupq_n_u8(0), a0_1 = vdupq_n_u8(0);
            uint8x16_t a1_0 = vdupq_n_u8(0), a1_1 = vdupq_n_u8(0);
            uint8x16_t a2_0 = vdupq_n_u8(0), a2_1 = vdupq_n_u8(0);
            uint8x16_t a3_0 = vdupq_n_u8(0), a3_1 = vdupq_n_u8(0);
            for (uint32_t c = 0; c < n_cols; ++c) {
                const uint8_t c0 = cr0[c], c1 = cr1[c], c2 = cr2[c], c3 = cr3[c];
                if ((c0 | c1 | c2 | c3) == 0u) continue;
                uint8_t l0_lo[16], l0_hi[16], l1_lo[16], l1_hi[16];
                uint8_t l2_lo[16], l2_hi[16], l3_lo[16], l3_hi[16];
                gf8_build_nibble_luts(c0, l0_lo, l0_hi);
                gf8_build_nibble_luts(c1, l1_lo, l1_hi);
                gf8_build_nibble_luts(c2, l2_lo, l2_hi);
                gf8_build_nibble_luts(c3, l3_lo, l3_hi);
                const uint8x16_t t0_lo = vld1q_u8(l0_lo), t0_hi = vld1q_u8(l0_hi);
                const uint8x16_t t1_lo = vld1q_u8(l1_lo), t1_hi = vld1q_u8(l1_hi);
                const uint8x16_t t2_lo = vld1q_u8(l2_lo), t2_hi = vld1q_u8(l2_hi);
                const uint8x16_t t3_lo = vld1q_u8(l3_lo), t3_hi = vld1q_u8(l3_hi);
                const uint8_t* sp = src_ptrs[c] + src_off + off;
                const uint8x16_t v0 = vld1q_u8(sp +  0), v1 = vld1q_u8(sp + 16);
                const uint8x16_t lo0 = vandq_u8(v0, mask0f), hi0 = vshrq_n_u8(v0, 4);
                const uint8x16_t lo1 = vandq_u8(v1, mask0f), hi1 = vshrq_n_u8(v1, 4);
                a0_0 = veorq_u8(a0_0, veorq_u8(vqtbl1q_u8(t0_lo, lo0), vqtbl1q_u8(t0_hi, hi0)));
                a0_1 = veorq_u8(a0_1, veorq_u8(vqtbl1q_u8(t0_lo, lo1), vqtbl1q_u8(t0_hi, hi1)));
                a1_0 = veorq_u8(a1_0, veorq_u8(vqtbl1q_u8(t1_lo, lo0), vqtbl1q_u8(t1_hi, hi0)));
                a1_1 = veorq_u8(a1_1, veorq_u8(vqtbl1q_u8(t1_lo, lo1), vqtbl1q_u8(t1_hi, hi1)));
                a2_0 = veorq_u8(a2_0, veorq_u8(vqtbl1q_u8(t2_lo, lo0), vqtbl1q_u8(t2_hi, hi0)));
                a2_1 = veorq_u8(a2_1, veorq_u8(vqtbl1q_u8(t2_lo, lo1), vqtbl1q_u8(t2_hi, hi1)));
                a3_0 = veorq_u8(a3_0, veorq_u8(vqtbl1q_u8(t3_lo, lo0), vqtbl1q_u8(t3_hi, hi0)));
                a3_1 = veorq_u8(a3_1, veorq_u8(vqtbl1q_u8(t3_lo, lo1), vqtbl1q_u8(t3_hi, hi1)));
            }
            vst1q_u8(d0 + off +  0, a0_0); vst1q_u8(d0 + off + 16, a0_1);
            vst1q_u8(d1 + off +  0, a1_0); vst1q_u8(d1 + off + 16, a1_1);
            vst1q_u8(d2 + off +  0, a2_0); vst1q_u8(d2 + off + 16, a2_1);
            vst1q_u8(d3 + off +  0, a3_0); vst1q_u8(d3 + off + 16, a3_1);
        }
        if (off < len) {
            std::memset(d0 + off, 0, len - off); std::memset(d1 + off, 0, len - off);
            std::memset(d2 + off, 0, len - off); std::memset(d3 + off, 0, len - off);
            for (uint32_t c = 0; c < n_cols; ++c) {
                if (cr0[c]) neon_r0_gf8_mul_add(d0 + off, src_ptrs[c] + src_off + off, cr0[c], len - off);
                if (cr1[c]) neon_r0_gf8_mul_add(d1 + off, src_ptrs[c] + src_off + off, cr1[c], len - off);
                if (cr2[c]) neon_r0_gf8_mul_add(d2 + off, src_ptrs[c] + src_off + off, cr2[c], len - off);
                if (cr3[c]) neon_r0_gf8_mul_add(d3 + off, src_ptrs[c] + src_off + off, cr3[c], len - off);
            }
        }
    }
    for (; r < n_rows; ++r) {
        uint8_t* dst = dst_ptrs[r] + dst_off;
        std::memset(dst, 0, len);
        const uint8_t* cr = coeffs_rxc + static_cast<size_t>(r) * n_cols;
        for (uint32_t c = 0; c < n_cols; ++c) {
            if (cr[c]) neon_r0_gf8_mul_add(dst, src_ptrs[c] + src_off, cr[c], len);
        }
    }
}

template <typename ColIdx>
void neon_propagate_peel_64b_tmpl(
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
    const ColIdx* ep = peel_edges;
    for (uint32_t t = t_start; t < p0_count; ++t) {
        const uint32_t d = peel_deg[t];
        if (has_dep_bits != nullptr && ((has_dep_bits[t >> 6] >> (t & 63u)) & 1ULL) == 0ULL) {
            ep += d;
            continue;
        }
        uint64x2_t a0 = vdupq_n_u64(0), a1 = a0, a2 = a0, a3 = a0;
        for (uint32_t i = 0; i < d; ++i) {
            const uint64_t* sp = reinterpret_cast<const uint64_t*>(slab_buf + static_cast<size_t>(ep[i]) * 64u);
            a0 = veorq_u64(a0, vld1q_u64(sp + 0));
            a1 = veorq_u64(a1, vld1q_u64(sp + 2));
            a2 = veorq_u64(a2, vld1q_u64(sp + 4));
            a3 = veorq_u64(a3, vld1q_u64(sp + 6));
        }
        ep += d;
        uint64_t* dp = reinterpret_cast<uint64_t*>(slab_buf + static_cast<size_t>(piv_col[t]) * 64u);
        vst1q_u64(dp + 0, a0);
        vst1q_u64(dp + 2, a1);
        vst1q_u64(dp + 4, a2);
        vst1q_u64(dp + 6, a3);
    }
    alignas(16) uint64_t tmp[8];
    const ColIdx* rp = res_edges;
    for (uint32_t k = 0u; k < q_count; ++k) {
        const uint32_t d = res_deg[k];
        uint64x2_t a0 = vdupq_n_u64(0), a1 = a0, a2 = a0, a3 = a0;
        for (uint32_t i = 0; i < d; ++i) {
            const uint64_t* sp = reinterpret_cast<const uint64_t*>(slab_buf + static_cast<size_t>(rp[i]) * 64u);
            a0 = veorq_u64(a0, vld1q_u64(sp + 0));
            a1 = veorq_u64(a1, vld1q_u64(sp + 2));
            a2 = veorq_u64(a2, vld1q_u64(sp + 4));
            a3 = veorq_u64(a3, vld1q_u64(sp + 6));
        }
        rp += d;
        vst1q_u64(tmp + 0, a0);
        vst1q_u64(tmp + 2, a1);
        vst1q_u64(tmp + 4, a2);
        vst1q_u64(tmp + 6, a3);
        uint64_t* out = work_bres + static_cast<size_t>(k) * bwords + w_off;
        for (uint32_t w = 0u; w < w_cnt; ++w) out[w] = tmp[w];
    }
}

void neon_propagate_peel_64b_u16(uint8_t* sb, const uint16_t* pc, const uint16_t* pd, const uint16_t* pe, const uint64_t* hd, uint32_t ts, uint32_t p0, const uint16_t* rd, const uint16_t* re, uint32_t qc, uint64_t* wb, uint32_t bw, uint32_t wo, uint32_t wc) noexcept {
    neon_propagate_peel_64b_tmpl<uint16_t>(sb, pc, pd, pe, hd, ts, p0, rd, re, qc, wb, bw, wo, wc);
}
void neon_propagate_peel_64b_u32(uint8_t* sb, const uint32_t* pc, const uint16_t* pd, const uint32_t* pe, const uint64_t* hd, uint32_t ts, uint32_t p0, const uint16_t* rd, const uint32_t* re, uint32_t qc, uint64_t* wb, uint32_t bw, uint32_t wo, uint32_t wc) noexcept {
    neon_propagate_peel_64b_tmpl<uint32_t>(sb, pc, pd, pe, hd, ts, p0, rd, re, qc, wb, bw, wo, wc);
}

template <typename ColIdx>
void neon_exec_peel_stage2_tmpl(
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
    if (strip_len == 64u) {
        const ColIdx* ep = peel_edges;
        for (uint32_t t = t_start; t < t_end; ++t) {
            const uint32_t r = piv_row[t];
            const uint32_t d = peel_deg[t];
            uint8x16_t a0, a1, a2, a3;
            if (r < rx_view.n_rx) {
                const uint8_t* rp = rx_view.ptr(r);
                a0 = vld1q_u8(rp +  0); a1 = vld1q_u8(rp + 16);
                a2 = vld1q_u8(rp + 32); a3 = vld1q_u8(rp + 48);
            } else {
                a0 = a1 = a2 = a3 = vdupq_n_u8(0);
            }
            for (uint32_t i = 0u; i < d; ++i) {
                const uint8_t* sp = col_base + static_cast<size_t>(ep[i]) * col_stride;
                a0 = veorq_u8(a0, vld1q_u8(sp +  0));
                a1 = veorq_u8(a1, vld1q_u8(sp + 16));
                a2 = veorq_u8(a2, vld1q_u8(sp + 32));
                a3 = veorq_u8(a3, vld1q_u8(sp + 48));
            }
            ep += d;
            uint8_t* dp = col_base + static_cast<size_t>(piv_col[t]) * col_stride;
            vst1q_u8(dp +  0, a0); vst1q_u8(dp + 16, a1);
            vst1q_u8(dp + 32, a2); vst1q_u8(dp + 48, a3);
        }
        return;
    }
    const ColIdx* ep = peel_edges;
    for (uint32_t t = t_start; t < t_end; ++t) {
        const uint32_t r = piv_row[t];
        const uint32_t d = peel_deg[t];
        uint8_t* dp = col_base + static_cast<size_t>(piv_col[t]) * col_stride;
        if (r < rx_view.n_rx) std::memcpy(dp, rx_view.ptr(r), strip_len);
        else                  std::memset(dp, 0, strip_len);
        for (uint32_t i = 0u; i < d; ++i) {
            neon_xor_buf(dp, col_base + static_cast<size_t>(ep[i]) * col_stride, strip_len);
        }
        ep += d;
    }
}

void neon_exec_peel_stage2_u16(uint8_t* cb, size_t cs, const Wh3RxStripView& rv, const uint32_t* pr, const uint16_t* pc, const uint16_t* pd, const uint16_t* pe, uint32_t ts, uint32_t te, size_t sl) noexcept {
    neon_exec_peel_stage2_tmpl<uint16_t>(cb, cs, rv, pr, pc, pd, pe, ts, te, sl);
}
void neon_exec_peel_stage2_u32(uint8_t* cb, size_t cs, const Wh3RxStripView& rv, const uint32_t* pr, const uint32_t* pc, const uint16_t* pd, const uint32_t* pe, uint32_t ts, uint32_t te, size_t sl) noexcept {
    neon_exec_peel_stage2_tmpl<uint32_t>(cb, cs, rv, pr, pc, pd, pe, ts, te, sl);
}

constexpr Wh3KernelTable kNeonTable = {
    "NEON",
    WirehairV3Isa_NEON,
    neon_xor_buf,
    neon_xor_assign_multi,
    neon_xor_accum_multi,
    neon_build_tag64_table,
    neon_apply_tag64_table,
    neon_plane_0transpose_mul_theta,
    wh3_scalar_gf64_matvec_lanes,
    neon_r0_gf8_mul_add,
    wh3_scalar_r0_gf16_mul_add,
    wh3_scalar_r0_gf32_mul_add,
    neon_r0_gf8_matmul,
    wh3_scalar_r0_gf16_matmul,
    wh3_scalar_r0_gf32_matmul,
    nullptr,
    wh3_scalar_sample_feistel_cands,
    wh3_scalar_fpe_bijection_batch,
    wh3_scalar_xor_aux_masks_u16,
    wh3_scalar_xor_aux_masks_u32,
    wh3_scalar_accum_sketch8_tags,
    neon_propagate_peel_64b_u16,
    neon_propagate_peel_64b_u32,
    neon_exec_peel_stage2_u16,
    neon_exec_peel_stage2_u32,
    wh3_scalar_exec_res_rhs_u16,
    wh3_scalar_exec_res_rhs_u32,
    wh3_scalar_accum_sketch8_strip,
    wh3_scalar_finalize_enc_cols,
    wh3_scalar_finalize_dec_out_u16,
    wh3_scalar_finalize_dec_out_u32,
    wh3_scalar_exec_peel_homog_u16,
    wh3_scalar_exec_peel_homog_u32,
    wh3_scalar_exec_m4ri_targets
};

} // namespace

const Wh3KernelTable& wh3_kernels_neon() noexcept {
    return kNeonTable;
}
#endif

} // namespace wirehair_v3
