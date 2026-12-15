#include "../wh3_kernels.hpp"
#include <immintrin.h>
#include <cstring>

namespace wirehair_v3 {
namespace {

void avx2_gfni_r0_gf8_mul_add(uint8_t* dst, const uint8_t* src, uint8_t coeff, size_t len) noexcept {
    if (coeff == 0u) return;
    if (coeff == 1u) { wh3_avx2_xor_buf(dst, src, len); return; }
    const __m256i vc = _mm256_set1_epi64x(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[coeff]));
    size_t i = 0;
    for (; i + 32 <= len; i += 32) {
        const __m256i v = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(src + i));
        const __m256i d = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst + i));
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i),
            _mm256_xor_si256(d, _mm256_gf2p8affine_epi64_epi8(v, vc, 0)));
    }
    for (; i < len; ++i) {
        dst[i] ^= gf8_mul_fast(src[i], coeff);
    }
}

void avx2_gfni_r0_gf16_mul_add(uint8_t* dst, const uint8_t* src, uint16_t coeff, size_t even_len) noexcept {
    if (coeff == 0u) return;
    if (coeff == 1u) { wh3_avx2_xor_buf(dst, src, even_len); return; }
    const uint8_t a   = static_cast<uint8_t>(coeff & 0xFFu);
    const uint8_t b   = static_cast<uint8_t>((coeff >> 8) & 0xFFu);
    const uint8_t kb  = gf8_mul_fast(WH3_GF16_KAPPA, b);
    const uint8_t ab  = static_cast<uint8_t>(a ^ b);
    const uint8_t ta  = wh3_iso_11d_11b_byte(a);
    const uint8_t tab = wh3_iso_11d_11b_byte(ab);
    const uint8_t tkb = wh3_iso_11d_11b_byte(kb);
    const uint8_t tb  = wh3_iso_11d_11b_byte(b);
    const uint16_t w_diag  = static_cast<uint16_t>(ta)  | (static_cast<uint16_t>(tab) << 8);
    const uint16_t w_cross = static_cast<uint16_t>(tkb) | (static_cast<uint16_t>(tb)  << 8);
    const __m256i c_diag   = _mm256_set1_epi16(static_cast<short>(w_diag));
    const __m256i c_cross  = _mm256_set1_epi16(static_cast<short>(w_cross));
    const __m256i v_iso    = _mm256_set1_epi64x(static_cast<long long>(WH3_GFNI_ISO_11D_11B));
    const __m256i swap_adj = _mm256_setr_epi8(
        1,0,3,2,5,4,7,6,9,8,11,10,13,12,15,14,
        1,0,3,2,5,4,7,6,9,8,11,10,13,12,15,14);

    size_t i = 0;
    for (; i + 32 <= even_len; i += 32) {
        const __m256i vt = _mm256_gf2p8affine_epi64_epi8(
            _mm256_loadu_si256(reinterpret_cast<const __m256i*>(src + i)), v_iso, 0);
        const __m256i vs = _mm256_shuffle_epi8(vt, swap_adj);
        const __m256i d  = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst + i));
        const __m256i p  = _mm256_xor_si256(_mm256_gf2p8mul_epi8(vt, c_diag),
                                            _mm256_gf2p8mul_epi8(vs, c_cross));
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i),
            _mm256_xor_si256(d, _mm256_gf2p8affine_epi64_epi8(p, v_iso, 0)));
    }
    if (i < even_len) {
        wh3_scalar_r0_gf16_mul_add(dst + i, src + i, coeff, even_len - i);
    }
}

void avx2_gfni_r0_gf32_mul_add(uint8_t* dst, const uint8_t* src, uint32_t coeff, size_t mult4_len) noexcept {
    if (coeff == 0u) return;
    if (coeff == 1u) { wh3_avx2_xor_buf(dst, src, mult4_len); return; }
    uint8_t M[4][4];
    gf32_expand_byte_matrix(coeff, M);
    auto pack4_iso = [](uint8_t b0, uint8_t b1, uint8_t b2, uint8_t b3) -> int {
        return static_cast<int>(
            static_cast<uint32_t>(wh3_iso_11d_11b_byte(b0)) |
            (static_cast<uint32_t>(wh3_iso_11d_11b_byte(b1)) << 8) |
            (static_cast<uint32_t>(wh3_iso_11d_11b_byte(b2)) << 16) |
            (static_cast<uint32_t>(wh3_iso_11d_11b_byte(b3)) << 24));
    };
    const __m256i k0    = _mm256_set1_epi32(pack4_iso(M[0][0], M[1][1], M[2][2], M[3][3]));
    const __m256i k1    = _mm256_set1_epi32(pack4_iso(M[0][1], M[1][2], M[2][3], M[3][0]));
    const __m256i k2    = _mm256_set1_epi32(pack4_iso(M[0][2], M[1][3], M[2][0], M[3][1]));
    const __m256i k3    = _mm256_set1_epi32(pack4_iso(M[0][3], M[1][0], M[2][1], M[3][2]));
    const __m256i v_iso = _mm256_set1_epi64x(static_cast<long long>(WH3_GFNI_ISO_11D_11B));
    const __m256i r1 = _mm256_setr_epi8(1,2,3,0, 5,6,7,4, 9,10,11,8, 13,14,15,12, 1,2,3,0, 5,6,7,4, 9,10,11,8, 13,14,15,12);
    const __m256i r2 = _mm256_setr_epi8(2,3,0,1, 6,7,4,5, 10,11,8,9, 14,15,12,13, 2,3,0,1, 6,7,4,5, 10,11,8,9, 14,15,12,13);
    const __m256i r3 = _mm256_setr_epi8(3,0,1,2, 7,4,5,6, 11,8,9,10, 15,12,13,14, 3,0,1,2, 7,4,5,6, 11,8,9,10, 15,12,13,14);

    size_t i = 0;
    for (; i + 32 <= mult4_len; i += 32) {
        const __m256i v0  = _mm256_gf2p8affine_epi64_epi8(
            _mm256_loadu_si256(reinterpret_cast<const __m256i*>(src + i)), v_iso, 0);
        const __m256i v1  = _mm256_shuffle_epi8(v0, r1);
        const __m256i v2  = _mm256_shuffle_epi8(v0, r2);
        const __m256i v3  = _mm256_shuffle_epi8(v0, r3);
        const __m256i d   = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst + i));
        const __m256i p01 = _mm256_xor_si256(_mm256_gf2p8mul_epi8(v0, k0), _mm256_gf2p8mul_epi8(v1, k1));
        const __m256i p23 = _mm256_xor_si256(_mm256_gf2p8mul_epi8(v2, k2), _mm256_gf2p8mul_epi8(v3, k3));
        const __m256i p   = _mm256_gf2p8affine_epi64_epi8(_mm256_xor_si256(p01, p23), v_iso, 0);
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i), _mm256_xor_si256(d, p));
    }
    if (i < mult4_len) {
        wh3_scalar_r0_gf32_mul_add(dst + i, src + i, coeff, mult4_len - i);
    }
}

// 4-row x 64B (2-YMM = 8 accumulators + 2 src + 4 coeff = 14 <= 16 YMMs, 0 spills!) AVX2+GFNI GF(2^8)/0x11D GEMM
void avx2_gfni_r0_gf8_matmul(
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
        for (; off + 64u <= len; off += 64u) {
            __m256i a0_0 = _mm256_setzero_si256(), a0_1 = _mm256_setzero_si256();
            __m256i a1_0 = _mm256_setzero_si256(), a1_1 = _mm256_setzero_si256();
            __m256i a2_0 = _mm256_setzero_si256(), a2_1 = _mm256_setzero_si256();
            __m256i a3_0 = _mm256_setzero_si256(), a3_1 = _mm256_setzero_si256();
            for (uint32_t c = 0; c < n_cols; ++c) {
                const uint8_t c0 = cr0[c], c1 = cr1[c], c2 = cr2[c], c3 = cr3[c];
                if ((c0 | c1 | c2 | c3) == 0u) continue;
                const uint8_t* sp = src_ptrs[c] + src_off + off;
                const __m256i s0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sp +  0));
                const __m256i s1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sp + 32));
                const __m256i v0 = _mm256_set1_epi64x(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[c0]));
                const __m256i v1 = _mm256_set1_epi64x(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[c1]));
                const __m256i v2 = _mm256_set1_epi64x(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[c2]));
                const __m256i v3 = _mm256_set1_epi64x(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[c3]));
                a0_0 = _mm256_xor_si256(a0_0, _mm256_gf2p8affine_epi64_epi8(s0, v0, 0));
                a0_1 = _mm256_xor_si256(a0_1, _mm256_gf2p8affine_epi64_epi8(s1, v0, 0));
                a1_0 = _mm256_xor_si256(a1_0, _mm256_gf2p8affine_epi64_epi8(s0, v1, 0));
                a1_1 = _mm256_xor_si256(a1_1, _mm256_gf2p8affine_epi64_epi8(s1, v1, 0));
                a2_0 = _mm256_xor_si256(a2_0, _mm256_gf2p8affine_epi64_epi8(s0, v2, 0));
                a2_1 = _mm256_xor_si256(a2_1, _mm256_gf2p8affine_epi64_epi8(s1, v2, 0));
                a3_0 = _mm256_xor_si256(a3_0, _mm256_gf2p8affine_epi64_epi8(s0, v3, 0));
                a3_1 = _mm256_xor_si256(a3_1, _mm256_gf2p8affine_epi64_epi8(s1, v3, 0));
            }
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(d0 + off +  0), a0_0);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(d0 + off + 32), a0_1);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(d1 + off +  0), a1_0);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(d1 + off + 32), a1_1);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(d2 + off +  0), a2_0);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(d2 + off + 32), a2_1);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(d3 + off +  0), a3_0);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(d3 + off + 32), a3_1);
        }
        if (off < len) {
            std::memset(d0 + off, 0, len - off); std::memset(d1 + off, 0, len - off);
            std::memset(d2 + off, 0, len - off); std::memset(d3 + off, 0, len - off);
            for (uint32_t c = 0; c < n_cols; ++c) {
                if (cr0[c]) avx2_gfni_r0_gf8_mul_add(d0 + off, src_ptrs[c] + src_off + off, cr0[c], len - off);
                if (cr1[c]) avx2_gfni_r0_gf8_mul_add(d1 + off, src_ptrs[c] + src_off + off, cr1[c], len - off);
                if (cr2[c]) avx2_gfni_r0_gf8_mul_add(d2 + off, src_ptrs[c] + src_off + off, cr2[c], len - off);
                if (cr3[c]) avx2_gfni_r0_gf8_mul_add(d3 + off, src_ptrs[c] + src_off + off, cr3[c], len - off);
            }
        }
    }
    for (; r < n_rows; ++r) {
        uint8_t* dst = dst_ptrs[r] + dst_off;
        const uint8_t* cr = coeffs_rxc + static_cast<size_t>(r) * n_cols;
        size_t off = 0u;
        for (; off + 128u <= len; off += 128u) {
            __m256i a0 = _mm256_setzero_si256(), a1 = _mm256_setzero_si256();
            __m256i a2 = _mm256_setzero_si256(), a3 = _mm256_setzero_si256();
            for (uint32_t c = 0; c < n_cols; ++c) {
                if (cr[c] == 0u) continue;
                const uint8_t* sp = src_ptrs[c] + src_off + off;
                const __m256i vc = _mm256_set1_epi64x(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[cr[c]]));
                a0 = _mm256_xor_si256(a0, _mm256_gf2p8affine_epi64_epi8(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(sp +  0)), vc, 0));
                a1 = _mm256_xor_si256(a1, _mm256_gf2p8affine_epi64_epi8(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(sp + 32)), vc, 0));
                a2 = _mm256_xor_si256(a2, _mm256_gf2p8affine_epi64_epi8(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(sp + 64)), vc, 0));
                a3 = _mm256_xor_si256(a3, _mm256_gf2p8affine_epi64_epi8(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(sp + 96)), vc, 0));
            }
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + off +  0), a0);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + off + 32), a1);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + off + 64), a2);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + off + 96), a3);
        }
        if (off < len) {
            std::memset(dst + off, 0, len - off);
            for (uint32_t c = 0; c < n_cols; ++c) {
                if (cr[c]) avx2_gfni_r0_gf8_mul_add(dst + off, src_ptrs[c] + src_off + off, cr[c], len - off);
            }
        }
    }
}

void avx2_gfni_r0_gf16_matmul(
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
        const uint16_t* cr = coeffs_rxc + static_cast<size_t>(r) * n_cols;
        for (uint32_t c = 0; c < n_cols; ++c) {
            if (cr[c]) avx2_gfni_r0_gf16_mul_add(dst, src_ptrs[c] + src_off, cr[c], even_len);
        }
    }
}

void avx2_gfni_r0_gf32_matmul(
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
        const uint32_t* cr = coeffs_rxc + static_cast<size_t>(r) * n_cols;
        for (uint32_t c = 0; c < n_cols; ++c) {
            if (cr[c]) avx2_gfni_r0_gf32_mul_add(dst, src_ptrs[c] + src_off, cr[c], mult4_len);
        }
    }
}

// Decoupled from VPCLMULQDQ so Tremont / Alder Lake-N (AVX2 + GFNI without VPCLMULQDQ) runs full GFNI!
constexpr Wh3KernelTable kAvx2GfniTable = {
    "AVX2_GFNI",
    WirehairV3Isa_AVX2_GFNI,
    wh3_avx2_xor_buf,
    wh3_avx2_xor_assign_multi,
    wh3_avx2_xor_accum_multi,
    wh3_avx2_build_tag64_table,
    wh3_avx2_apply_tag64_table,
    wh3_avx2_plane_0transpose_mul_theta,
    wh3_avx2_gf64_matvec_lanes,
    avx2_gfni_r0_gf8_mul_add,
    avx2_gfni_r0_gf16_mul_add,
    avx2_gfni_r0_gf32_mul_add,
    avx2_gfni_r0_gf8_matmul,
    avx2_gfni_r0_gf16_matmul,
    avx2_gfni_r0_gf32_matmul,
    nullptr,
    wh3_scalar_sample_feistel_cands,
    wh3_scalar_fpe_bijection_batch,
    wh3_scalar_xor_aux_masks_u16,
    wh3_scalar_xor_aux_masks_u32,
    wh3_scalar_accum_sketch8_tags,
    wh3_avx2_propagate_peel_64b_u16,
    wh3_avx2_propagate_peel_64b_u32,
    wh3_avx2_exec_peel_stage2_u16,
    wh3_avx2_exec_peel_stage2_u32,
    wh3_avx2_exec_res_rhs_u16,
    wh3_avx2_exec_res_rhs_u32,
    wh3_avx2_accum_sketch8_strip,
    wh3_avx2_finalize_enc_cols,
    wh3_avx2_finalize_dec_out_u16,
    wh3_avx2_finalize_dec_out_u32,
    wh3_avx2_exec_peel_homog_u16,
    wh3_avx2_exec_peel_homog_u32,
    wh3_avx2_exec_m4ri_targets
};

} // namespace

const Wh3KernelTable& wh3_kernels_avx2_gfni() noexcept {
    return kAvx2GfniTable;
}

} // namespace wirehair_v3
