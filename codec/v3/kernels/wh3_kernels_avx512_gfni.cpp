#include "../wh3_kernels.hpp"
#include <immintrin.h>
#include <cstring>

namespace wirehair_v3 {
namespace {

inline __m512i vpclmul512_gf64(__m512i v, __m512i v_coeff, __m512i v_poly) noexcept {
    const __m512i p_ev  = _mm512_clmulepi64_epi128(v, v_coeff, 0x00);
    const __m512i r1_ev = _mm512_clmulepi64_epi128(p_ev, v_poly, 0x01);
    const __m512i r2_ev = _mm512_clmulepi64_epi128(r1_ev, v_poly, 0x01);
    const __m512i ev    = _mm512_ternarylogic_epi64(p_ev, r1_ev, r2_ev, 0x96);

    const __m512i p_od  = _mm512_clmulepi64_epi128(v, v_coeff, 0x11);
    const __m512i r1_od = _mm512_clmulepi64_epi128(p_od, v_poly, 0x01);
    const __m512i r2_od = _mm512_clmulepi64_epi128(r1_od, v_poly, 0x01);
    const __m512i od_hi = _mm512_bslli_epi128(_mm512_ternarylogic_epi64(p_od, r1_od, r2_od, 0x96), 8);

    return _mm512_mask_blend_epi64(0xAAu, ev, od_hi);
}

void avx512_gfni_gf64_matvec_lanes(
    uint8_t* out_strips,
    const uint64_t* M_fxh,
    const uint8_t* rhs_strips,
    uint32_t f_rows,
    uint32_t h_cols,
    size_t lane_stride,
    size_t num_u64_lanes) noexcept
{
    if (num_u64_lanes == 0u || f_rows == 0u) return;
    if (h_cols == 0u) {
        for (uint32_t r = 0; r < f_rows; ++r) {
            std::memset(out_strips + static_cast<size_t>(r) * lane_stride, 0, num_u64_lanes * 8u);
        }
        return;
    }
    const __m512i v_poly = _mm512_set1_epi64(static_cast<long long>(WH3_GF64_POLY));
    for (uint32_t r = 0; r < f_rows; ++r) {
        uint8_t* dst = out_strips + static_cast<size_t>(r) * lane_stride;
        const uint64_t* mrow = M_fxh + static_cast<size_t>(r) * h_cols;
        size_t ln = 0;
        for (; ln + 8u <= num_u64_lanes; ln += 8u) {
            __m512i acc = _mm512_setzero_si512();
            const size_t off = ln * 8u;
            for (uint32_t c = 0; c < h_cols; ++c) {
                const uint64_t coeff = mrow[c];
                if (coeff == 0ULL) continue;
                const __m512i sv = _mm512_loadu_si512(rhs_strips + static_cast<size_t>(c) * lane_stride + off);
                if (coeff == 1ULL) {
                    acc = _mm512_xor_si512(acc, sv);
                } else {
                    const __m512i vc = _mm512_set1_epi64(static_cast<long long>(coeff));
                    acc = _mm512_xor_si512(acc, vpclmul512_gf64(sv, vc, v_poly));
                }
            }
            _mm512_storeu_si512(dst + off, acc);
        }
        if (ln < num_u64_lanes) {
            const __mmask8 km = static_cast<__mmask8>((1u << (num_u64_lanes - ln)) - 1u);
            __m512i acc = _mm512_setzero_si512();
            const size_t off = ln * 8u;
            for (uint32_t c = 0; c < h_cols; ++c) {
                const uint64_t coeff = mrow[c];
                if (coeff == 0ULL) continue;
                const __m512i sv = _mm512_maskz_loadu_epi64(km, rhs_strips + static_cast<size_t>(c) * lane_stride + off);
                if (coeff == 1ULL) {
                    acc = _mm512_xor_si512(acc, sv);
                } else {
                    const __m512i vc = _mm512_set1_epi64(static_cast<long long>(coeff));
                    acc = _mm512_xor_si512(acc, vpclmul512_gf64(sv, vc, v_poly));
                }
            }
            _mm512_mask_storeu_epi64(dst + off, km, acc);
        }
    }
}

void avx512_gfni_r0_gf8_mul_add(uint8_t* dst, const uint8_t* src, uint8_t coeff, size_t len) noexcept {
    if (coeff == 0u) return;
    if (coeff == 1u) { wh3_avx512_xor_buf(dst, src, len); return; }
    const __m512i vc = _mm512_set1_epi8(static_cast<char>(coeff));
    size_t i = 0;
    for (; i + 64 <= len; i += 64) {
        const __m512i v = _mm512_loadu_si512(src + i);
        const __m512i d = _mm512_loadu_si512(dst + i);
        _mm512_storeu_si512(dst + i, _mm512_xor_si512(d, _mm512_gf2p8mul_epi8(v, vc)));
    }
    if (i < len) {
        const __mmask64 m = (1ULL << (len - i)) - 1ULL;
        const __m512i v = _mm512_maskz_loadu_epi8(m, src + i);
        const __m512i d = _mm512_maskz_loadu_epi8(m, dst + i);
        _mm512_mask_storeu_epi8(dst + i, m, _mm512_xor_si512(d, _mm512_gf2p8mul_epi8(v, vc)));
    }
}

void avx512_gfni_r0_gf16_mul_add(uint8_t* dst, const uint8_t* src, uint16_t coeff, size_t even_len) noexcept {
    if (coeff == 0u) return;
    if (coeff == 1u) { wh3_avx512_xor_buf(dst, src, even_len); return; }
    const uint8_t a  = static_cast<uint8_t>(coeff & 0xFFu);
    const uint8_t b  = static_cast<uint8_t>((coeff >> 8) & 0xFFu);
    const uint8_t kb = gf8_mul_fast(WH3_GF16_KAPPA, b);
    const uint8_t ab = static_cast<uint8_t>(a ^ b);
    const uint16_t w_diag  = static_cast<uint16_t>(a)  | (static_cast<uint16_t>(ab) << 8);
    const uint16_t w_cross = static_cast<uint16_t>(kb) | (static_cast<uint16_t>(b)  << 8);
    const __m512i c_diag  = _mm512_set1_epi16(static_cast<short>(w_diag));
    const __m512i c_cross = _mm512_set1_epi16(static_cast<short>(w_cross));
    alignas(16) static constexpr uint8_t kSwap16[16] = {1,0,3,2,5,4,7,6,9,8,11,10,13,12,15,14};
    const __m512i swap_adj = _mm512_broadcast_i32x4(_mm_load_si128(reinterpret_cast<const __m128i*>(kSwap16)));

    size_t i = 0;
    for (; i + 64 <= even_len; i += 64) {
        const __m512i v  = _mm512_loadu_si512(src + i);
        const __m512i vs = _mm512_shuffle_epi8(v, swap_adj);
        const __m512i d  = _mm512_loadu_si512(dst + i);
        _mm512_storeu_si512(dst + i, _mm512_ternarylogic_epi64(
            d,
            _mm512_gf2p8mul_epi8(v, c_diag),
            _mm512_gf2p8mul_epi8(vs, c_cross),
            0x96));
    }
    if (i < even_len) {
        const __mmask64 m = (1ULL << (even_len - i)) - 1ULL;
        const __m512i v  = _mm512_maskz_loadu_epi8(m, src + i);
        const __m512i vs = _mm512_shuffle_epi8(v, swap_adj);
        const __m512i d  = _mm512_maskz_loadu_epi8(m, dst + i);
        _mm512_mask_storeu_epi8(dst + i, m, _mm512_ternarylogic_epi64(
            d,
            _mm512_gf2p8mul_epi8(v, c_diag),
            _mm512_gf2p8mul_epi8(vs, c_cross),
            0x96));
    }
}

void avx512_gfni_r0_gf32_mul_add(uint8_t* dst, const uint8_t* src, uint32_t coeff, size_t mult4_len) noexcept {
    if (coeff == 0u) return;
    if (coeff == 1u) { wh3_avx512_xor_buf(dst, src, mult4_len); return; }
    uint8_t M[4][4];
    gf32_expand_byte_matrix(coeff, M);
    auto pack4 = [](uint8_t b0, uint8_t b1, uint8_t b2, uint8_t b3) -> int {
        return static_cast<int>(
            static_cast<uint32_t>(b0) |
            (static_cast<uint32_t>(b1) << 8) |
            (static_cast<uint32_t>(b2) << 16) |
            (static_cast<uint32_t>(b3) << 24));
    };
    const __m512i k0 = _mm512_set1_epi32(pack4(M[0][0], M[1][1], M[2][2], M[3][3]));
    const __m512i k1 = _mm512_set1_epi32(pack4(M[0][1], M[1][2], M[2][3], M[3][0]));
    const __m512i k2 = _mm512_set1_epi32(pack4(M[0][2], M[1][3], M[2][0], M[3][1]));
    const __m512i k3 = _mm512_set1_epi32(pack4(M[0][3], M[1][0], M[2][1], M[3][2]));
    alignas(16) static constexpr uint8_t kR1[16] = {1,2,3,0, 5,6,7,4, 9,10,11,8, 13,14,15,12};
    alignas(16) static constexpr uint8_t kR2[16] = {2,3,0,1, 6,7,4,5, 10,11,8,9, 14,15,12,13};
    alignas(16) static constexpr uint8_t kR3[16] = {3,0,1,2, 7,4,5,6, 11,8,9,10, 15,12,13,14};
    const __m512i r1 = _mm512_broadcast_i32x4(_mm_load_si128(reinterpret_cast<const __m128i*>(kR1)));
    const __m512i r2 = _mm512_broadcast_i32x4(_mm_load_si128(reinterpret_cast<const __m128i*>(kR2)));
    const __m512i r3 = _mm512_broadcast_i32x4(_mm_load_si128(reinterpret_cast<const __m128i*>(kR3)));

    size_t i = 0;
    for (; i + 64 <= mult4_len; i += 64) {
        const __m512i v0 = _mm512_loadu_si512(src + i);
        const __m512i v1 = _mm512_shuffle_epi8(v0, r1);
        const __m512i v2 = _mm512_shuffle_epi8(v0, r2);
        const __m512i v3 = _mm512_shuffle_epi8(v0, r3);
        const __m512i d  = _mm512_loadu_si512(dst + i);
        const __m512i a  = _mm512_ternarylogic_epi64(d, _mm512_gf2p8mul_epi8(v0, k0), _mm512_gf2p8mul_epi8(v1, k1), 0x96);
        const __m512i b  = _mm512_ternarylogic_epi64(a, _mm512_gf2p8mul_epi8(v2, k2), _mm512_gf2p8mul_epi8(v3, k3), 0x96);
        _mm512_storeu_si512(dst + i, b);
    }
    if (i < mult4_len) {
        const __mmask64 m = (1ULL << (mult4_len - i)) - 1ULL;
        const __m512i v0 = _mm512_maskz_loadu_epi8(m, src + i);
        const __m512i v1 = _mm512_shuffle_epi8(v0, r1);
        const __m512i v2 = _mm512_shuffle_epi8(v0, r2);
        const __m512i v3 = _mm512_shuffle_epi8(v0, r3);
        const __m512i d  = _mm512_maskz_loadu_epi8(m, dst + i);
        const __m512i a  = _mm512_ternarylogic_epi64(d, _mm512_gf2p8mul_epi8(v0, k0), _mm512_gf2p8mul_epi8(v1, k1), 0x96);
        const __m512i b  = _mm512_ternarylogic_epi64(a, _mm512_gf2p8mul_epi8(v2, k2), _mm512_gf2p8mul_epi8(v3, k3), 0x96);
        _mm512_mask_storeu_epi8(dst + i, m, b);
    }
}

// Spill-free AVX512+GFNI Multi-Row R0 GF(2^8) GEMM:
//   - 1-row S=1408 fastpath: 22-ZMM register-resident dot product (24 <= 32 ZMMs, 0 spills, 1 pass!)
//   - 4-row x 256B (4-ZMM) main tile: 16 ZMM accumulators + 4 src + 4 coeff = 24 <= 32 ZMMs (0 spills!)
//   - 128B (2-ZMM) epilogue for 1408 = 5*256 + 128 + 64B + masked <64B tail (0 calls, 0 spills!)
#if defined(__GNUC__) || defined(__clang__)
__attribute__((noinline))
#endif
void avx512_gfni_r0_gf8_matmul(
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

    // 22-ZMM single-row S=1408 fastpath (`r0_dot_1408`) with 2-column `vpternlogq` 3-way XOR fusion (`28 <= 32` ZMMs, 0 spills!)
    if (n_rows == 1u && len == 1408u) {
        uint8_t* dst = dst_ptrs[0] + dst_off;
        __m512i a0  = _mm512_setzero_si512(), a1  = _mm512_setzero_si512(), a2  = _mm512_setzero_si512(), a3  = _mm512_setzero_si512();
        __m512i a4  = _mm512_setzero_si512(), a5  = _mm512_setzero_si512(), a6  = _mm512_setzero_si512(), a7  = _mm512_setzero_si512();
        __m512i a8  = _mm512_setzero_si512(), a9  = _mm512_setzero_si512(), a10 = _mm512_setzero_si512(), a11 = _mm512_setzero_si512();
        __m512i a12 = _mm512_setzero_si512(), a13 = _mm512_setzero_si512(), a14 = _mm512_setzero_si512(), a15 = _mm512_setzero_si512();
        __m512i a16 = _mm512_setzero_si512(), a17 = _mm512_setzero_si512(), a18 = _mm512_setzero_si512(), a19 = _mm512_setzero_si512();
        __m512i a20 = _mm512_setzero_si512(), a21 = _mm512_setzero_si512();
        uint32_t c = 0u;
        for (; c + 2u <= n_cols; c += 2u) {
            const uint8_t* spa = src_ptrs[c + 0u] + src_off;
            const uint8_t* spb = src_ptrs[c + 1u] + src_off;
            const __m512i va = _mm512_set1_epi8(static_cast<char>(coeffs_rxc[c + 0u]));
            const __m512i vb = _mm512_set1_epi8(static_cast<char>(coeffs_rxc[c + 1u]));
            #define WH3_DOT2_STEP(acc, off_b) \
                acc = _mm512_ternarylogic_epi64(acc, \
                    _mm512_gf2p8mul_epi8(_mm512_loadu_si512(spa + (off_b)), va), \
                    _mm512_gf2p8mul_epi8(_mm512_loadu_si512(spb + (off_b)), vb), 0x96)
            WH3_DOT2_STEP(a0,    0); WH3_DOT2_STEP(a1,   64); WH3_DOT2_STEP(a2,  128); WH3_DOT2_STEP(a3,  192);
            WH3_DOT2_STEP(a4,  256); WH3_DOT2_STEP(a5,  320); WH3_DOT2_STEP(a6,  384); WH3_DOT2_STEP(a7,  448);
            WH3_DOT2_STEP(a8,  512); WH3_DOT2_STEP(a9,  576); WH3_DOT2_STEP(a10, 640); WH3_DOT2_STEP(a11, 704);
            WH3_DOT2_STEP(a12, 768); WH3_DOT2_STEP(a13, 832); WH3_DOT2_STEP(a14, 896); WH3_DOT2_STEP(a15, 960);
            WH3_DOT2_STEP(a16,1024); WH3_DOT2_STEP(a17,1088); WH3_DOT2_STEP(a18,1152); WH3_DOT2_STEP(a19,1216);
            WH3_DOT2_STEP(a20,1280); WH3_DOT2_STEP(a21,1344);
            #undef WH3_DOT2_STEP
        }
        for (; c < n_cols; ++c) {
            const uint8_t cf = coeffs_rxc[c];
            if (cf == 0u) continue;
            const uint8_t* sp = src_ptrs[c] + src_off;
            const __m512i vc = _mm512_set1_epi8(static_cast<char>(cf));
            a0  = _mm512_xor_si512(a0,  _mm512_gf2p8mul_epi8(_mm512_loadu_si512(sp +    0), vc));
            a1  = _mm512_xor_si512(a1,  _mm512_gf2p8mul_epi8(_mm512_loadu_si512(sp +   64), vc));
            a2  = _mm512_xor_si512(a2,  _mm512_gf2p8mul_epi8(_mm512_loadu_si512(sp +  128), vc));
            a3  = _mm512_xor_si512(a3,  _mm512_gf2p8mul_epi8(_mm512_loadu_si512(sp +  192), vc));
            a4  = _mm512_xor_si512(a4,  _mm512_gf2p8mul_epi8(_mm512_loadu_si512(sp +  256), vc));
            a5  = _mm512_xor_si512(a5,  _mm512_gf2p8mul_epi8(_mm512_loadu_si512(sp +  320), vc));
            a6  = _mm512_xor_si512(a6,  _mm512_gf2p8mul_epi8(_mm512_loadu_si512(sp +  384), vc));
            a7  = _mm512_xor_si512(a7,  _mm512_gf2p8mul_epi8(_mm512_loadu_si512(sp +  448), vc));
            a8  = _mm512_xor_si512(a8,  _mm512_gf2p8mul_epi8(_mm512_loadu_si512(sp +  512), vc));
            a9  = _mm512_xor_si512(a9,  _mm512_gf2p8mul_epi8(_mm512_loadu_si512(sp +  576), vc));
            a10 = _mm512_xor_si512(a10, _mm512_gf2p8mul_epi8(_mm512_loadu_si512(sp +  640), vc));
            a11 = _mm512_xor_si512(a11, _mm512_gf2p8mul_epi8(_mm512_loadu_si512(sp +  704), vc));
            a12 = _mm512_xor_si512(a12, _mm512_gf2p8mul_epi8(_mm512_loadu_si512(sp +  768), vc));
            a13 = _mm512_xor_si512(a13, _mm512_gf2p8mul_epi8(_mm512_loadu_si512(sp +  832), vc));
            a14 = _mm512_xor_si512(a14, _mm512_gf2p8mul_epi8(_mm512_loadu_si512(sp +  896), vc));
            a15 = _mm512_xor_si512(a15, _mm512_gf2p8mul_epi8(_mm512_loadu_si512(sp +  960), vc));
            a16 = _mm512_xor_si512(a16, _mm512_gf2p8mul_epi8(_mm512_loadu_si512(sp + 1024), vc));
            a17 = _mm512_xor_si512(a17, _mm512_gf2p8mul_epi8(_mm512_loadu_si512(sp + 1088), vc));
            a18 = _mm512_xor_si512(a18, _mm512_gf2p8mul_epi8(_mm512_loadu_si512(sp + 1152), vc));
            a19 = _mm512_xor_si512(a19, _mm512_gf2p8mul_epi8(_mm512_loadu_si512(sp + 1216), vc));
            a20 = _mm512_xor_si512(a20, _mm512_gf2p8mul_epi8(_mm512_loadu_si512(sp + 1280), vc));
            a21 = _mm512_xor_si512(a21, _mm512_gf2p8mul_epi8(_mm512_loadu_si512(sp + 1344), vc));
        }
        _mm512_storeu_si512(dst +    0, a0);  _mm512_storeu_si512(dst +   64, a1);
        _mm512_storeu_si512(dst +  128, a2);  _mm512_storeu_si512(dst +  192, a3);
        _mm512_storeu_si512(dst +  256, a4);  _mm512_storeu_si512(dst +  320, a5);
        _mm512_storeu_si512(dst +  384, a6);  _mm512_storeu_si512(dst +  448, a7);
        _mm512_storeu_si512(dst +  512, a8);  _mm512_storeu_si512(dst +  576, a9);
        _mm512_storeu_si512(dst +  640, a10); _mm512_storeu_si512(dst +  704, a11);
        _mm512_storeu_si512(dst +  768, a12); _mm512_storeu_si512(dst +  832, a13);
        _mm512_storeu_si512(dst +  896, a14); _mm512_storeu_si512(dst +  960, a15);
        _mm512_storeu_si512(dst + 1024, a16); _mm512_storeu_si512(dst + 1088, a17);
        _mm512_storeu_si512(dst + 1152, a18); _mm512_storeu_si512(dst + 1216, a19);
        _mm512_storeu_si512(dst + 1280, a20); _mm512_storeu_si512(dst + 1344, a21);
        return;
    }

    // Strip-outer (`256 B` = 4-ZMM, `64 * 256 B = 16 KiB` 100% L1D-resident!) + 4-row x 4-ZMM inner GEMM
    // with 2-column `vpternlogq` 3-way XOR fusion (`28 <= 32` ZMMs, 0 spills, 2x fewer XORs!)
    size_t off = 0u;
    for (; off + 256u <= len; off += 256u) {
        uint32_t r = 0u;
        for (; r + 4u <= n_rows; r += 4u) {
            const uint8_t* cr0 = coeffs_rxc + static_cast<size_t>(r + 0u) * n_cols;
            const uint8_t* cr1 = coeffs_rxc + static_cast<size_t>(r + 1u) * n_cols;
            const uint8_t* cr2 = coeffs_rxc + static_cast<size_t>(r + 2u) * n_cols;
            const uint8_t* cr3 = coeffs_rxc + static_cast<size_t>(r + 3u) * n_cols;
            __m512i a0_0 = _mm512_setzero_si512(), a0_1 = _mm512_setzero_si512(), a0_2 = _mm512_setzero_si512(), a0_3 = _mm512_setzero_si512();
            __m512i a1_0 = _mm512_setzero_si512(), a1_1 = _mm512_setzero_si512(), a1_2 = _mm512_setzero_si512(), a1_3 = _mm512_setzero_si512();
            __m512i a2_0 = _mm512_setzero_si512(), a2_1 = _mm512_setzero_si512(), a2_2 = _mm512_setzero_si512(), a2_3 = _mm512_setzero_si512();
            __m512i a3_0 = _mm512_setzero_si512(), a3_1 = _mm512_setzero_si512(), a3_2 = _mm512_setzero_si512(), a3_3 = _mm512_setzero_si512();
            uint32_t c = 0u;
            for (; c + 2u <= n_cols; c += 2u) {
                const uint8_t* spa = src_ptrs[c + 0u] + src_off + off;
                const uint8_t* spb = src_ptrs[c + 1u] + src_off + off;
                const __m512i v0a = _mm512_set1_epi8(static_cast<char>(cr0[c + 0u]));
                const __m512i v1a = _mm512_set1_epi8(static_cast<char>(cr1[c + 0u]));
                const __m512i v2a = _mm512_set1_epi8(static_cast<char>(cr2[c + 0u]));
                const __m512i v3a = _mm512_set1_epi8(static_cast<char>(cr3[c + 0u]));
                const __m512i v0b = _mm512_set1_epi8(static_cast<char>(cr0[c + 1u]));
                const __m512i v1b = _mm512_set1_epi8(static_cast<char>(cr1[c + 1u]));
                const __m512i v2b = _mm512_set1_epi8(static_cast<char>(cr2[c + 1u]));
                const __m512i v3b = _mm512_set1_epi8(static_cast<char>(cr3[c + 1u]));

                #define WH3_TILE4_VEC(s_off, z_idx) \
                    do { \
                        const __m512i sa = _mm512_loadu_si512(spa + (s_off)); \
                        const __m512i sb = _mm512_loadu_si512(spb + (s_off)); \
                        a0_##z_idx = _mm512_ternarylogic_epi64(a0_##z_idx, _mm512_gf2p8mul_epi8(sa, v0a), _mm512_gf2p8mul_epi8(sb, v0b), 0x96); \
                        a1_##z_idx = _mm512_ternarylogic_epi64(a1_##z_idx, _mm512_gf2p8mul_epi8(sa, v1a), _mm512_gf2p8mul_epi8(sb, v1b), 0x96); \
                        a2_##z_idx = _mm512_ternarylogic_epi64(a2_##z_idx, _mm512_gf2p8mul_epi8(sa, v2a), _mm512_gf2p8mul_epi8(sb, v2b), 0x96); \
                        a3_##z_idx = _mm512_ternarylogic_epi64(a3_##z_idx, _mm512_gf2p8mul_epi8(sa, v3a), _mm512_gf2p8mul_epi8(sb, v3b), 0x96); \
                    } while (0)
                WH3_TILE4_VEC(  0, 0);
                WH3_TILE4_VEC( 64, 1);
                WH3_TILE4_VEC(128, 2);
                WH3_TILE4_VEC(192, 3);
                #undef WH3_TILE4_VEC
            }
            for (; c < n_cols; ++c) {
                const uint8_t* sp = src_ptrs[c] + src_off + off;
                const __m512i s0 = _mm512_loadu_si512(sp +   0);
                const __m512i s1 = _mm512_loadu_si512(sp +  64);
                const __m512i s2 = _mm512_loadu_si512(sp + 128);
                const __m512i s3 = _mm512_loadu_si512(sp + 192);
                const __m512i v0 = _mm512_set1_epi8(static_cast<char>(cr0[c]));
                const __m512i v1 = _mm512_set1_epi8(static_cast<char>(cr1[c]));
                const __m512i v2 = _mm512_set1_epi8(static_cast<char>(cr2[c]));
                const __m512i v3 = _mm512_set1_epi8(static_cast<char>(cr3[c]));
                a0_0 = _mm512_xor_si512(a0_0, _mm512_gf2p8mul_epi8(s0, v0));
                a0_1 = _mm512_xor_si512(a0_1, _mm512_gf2p8mul_epi8(s1, v0));
                a0_2 = _mm512_xor_si512(a0_2, _mm512_gf2p8mul_epi8(s2, v0));
                a0_3 = _mm512_xor_si512(a0_3, _mm512_gf2p8mul_epi8(s3, v0));
                a1_0 = _mm512_xor_si512(a1_0, _mm512_gf2p8mul_epi8(s0, v1));
                a1_1 = _mm512_xor_si512(a1_1, _mm512_gf2p8mul_epi8(s1, v1));
                a1_2 = _mm512_xor_si512(a1_2, _mm512_gf2p8mul_epi8(s2, v1));
                a1_3 = _mm512_xor_si512(a1_3, _mm512_gf2p8mul_epi8(s3, v1));
                a2_0 = _mm512_xor_si512(a2_0, _mm512_gf2p8mul_epi8(s0, v2));
                a2_1 = _mm512_xor_si512(a2_1, _mm512_gf2p8mul_epi8(s1, v2));
                a2_2 = _mm512_xor_si512(a2_2, _mm512_gf2p8mul_epi8(s2, v2));
                a2_3 = _mm512_xor_si512(a2_3, _mm512_gf2p8mul_epi8(s3, v2));
                a3_0 = _mm512_xor_si512(a3_0, _mm512_gf2p8mul_epi8(s0, v3));
                a3_1 = _mm512_xor_si512(a3_1, _mm512_gf2p8mul_epi8(s1, v3));
                a3_2 = _mm512_xor_si512(a3_2, _mm512_gf2p8mul_epi8(s2, v3));
                a3_3 = _mm512_xor_si512(a3_3, _mm512_gf2p8mul_epi8(s3, v3));
            }
            uint8_t* d0 = dst_ptrs[r + 0u] + dst_off + off;
            uint8_t* d1 = dst_ptrs[r + 1u] + dst_off + off;
            uint8_t* d2 = dst_ptrs[r + 2u] + dst_off + off;
            uint8_t* d3 = dst_ptrs[r + 3u] + dst_off + off;
            _mm512_storeu_si512(d0 +   0, a0_0); _mm512_storeu_si512(d0 +  64, a0_1); _mm512_storeu_si512(d0 + 128, a0_2); _mm512_storeu_si512(d0 + 192, a0_3);
            _mm512_storeu_si512(d1 +   0, a1_0); _mm512_storeu_si512(d1 +  64, a1_1); _mm512_storeu_si512(d1 + 128, a1_2); _mm512_storeu_si512(d1 + 192, a1_3);
            _mm512_storeu_si512(d2 +   0, a2_0); _mm512_storeu_si512(d2 +  64, a2_1); _mm512_storeu_si512(d2 + 128, a2_2); _mm512_storeu_si512(d2 + 192, a2_3);
            _mm512_storeu_si512(d3 +   0, a3_0); _mm512_storeu_si512(d3 +  64, a3_1); _mm512_storeu_si512(d3 + 128, a3_2); _mm512_storeu_si512(d3 + 192, a3_3);
        }
        for (; r < n_rows; ++r) {
            uint8_t* dst = dst_ptrs[r] + dst_off + off;
            const uint8_t* cr = coeffs_rxc + static_cast<size_t>(r) * n_cols;
            __m512i a0 = _mm512_setzero_si512(), a1 = _mm512_setzero_si512();
            __m512i a2 = _mm512_setzero_si512(), a3 = _mm512_setzero_si512();
            for (uint32_t c = 0; c < n_cols; ++c) {
                if (cr[c] == 0u) continue;
                const uint8_t* sp = src_ptrs[c] + src_off + off;
                const __m512i vc = _mm512_set1_epi8(static_cast<char>(cr[c]));
                a0 = _mm512_xor_si512(a0, _mm512_gf2p8mul_epi8(_mm512_loadu_si512(sp +   0), vc));
                a1 = _mm512_xor_si512(a1, _mm512_gf2p8mul_epi8(_mm512_loadu_si512(sp +  64), vc));
                a2 = _mm512_xor_si512(a2, _mm512_gf2p8mul_epi8(_mm512_loadu_si512(sp + 128), vc));
                a3 = _mm512_xor_si512(a3, _mm512_gf2p8mul_epi8(_mm512_loadu_si512(sp + 192), vc));
            }
            _mm512_storeu_si512(dst +   0, a0); _mm512_storeu_si512(dst +  64, a1);
            _mm512_storeu_si512(dst + 128, a2); _mm512_storeu_si512(dst + 192, a3);
        }
    }

    if (off + 128u <= len) {
        uint32_t r = 0u;
        for (; r + 4u <= n_rows; r += 4u) {
            const uint8_t* cr0 = coeffs_rxc + static_cast<size_t>(r + 0u) * n_cols;
            const uint8_t* cr1 = coeffs_rxc + static_cast<size_t>(r + 1u) * n_cols;
            const uint8_t* cr2 = coeffs_rxc + static_cast<size_t>(r + 2u) * n_cols;
            const uint8_t* cr3 = coeffs_rxc + static_cast<size_t>(r + 3u) * n_cols;
            __m512i a0_0 = _mm512_setzero_si512(), a0_1 = _mm512_setzero_si512();
            __m512i a1_0 = _mm512_setzero_si512(), a1_1 = _mm512_setzero_si512();
            __m512i a2_0 = _mm512_setzero_si512(), a2_1 = _mm512_setzero_si512();
            __m512i a3_0 = _mm512_setzero_si512(), a3_1 = _mm512_setzero_si512();
            uint32_t c = 0u;
            for (; c + 2u <= n_cols; c += 2u) {
                const uint8_t* spa = src_ptrs[c + 0u] + src_off + off;
                const uint8_t* spb = src_ptrs[c + 1u] + src_off + off;
                const __m512i v0a = _mm512_set1_epi8(static_cast<char>(cr0[c + 0u]));
                const __m512i v1a = _mm512_set1_epi8(static_cast<char>(cr1[c + 0u]));
                const __m512i v2a = _mm512_set1_epi8(static_cast<char>(cr2[c + 0u]));
                const __m512i v3a = _mm512_set1_epi8(static_cast<char>(cr3[c + 0u]));
                const __m512i v0b = _mm512_set1_epi8(static_cast<char>(cr0[c + 1u]));
                const __m512i v1b = _mm512_set1_epi8(static_cast<char>(cr1[c + 1u]));
                const __m512i v2b = _mm512_set1_epi8(static_cast<char>(cr2[c + 1u]));
                const __m512i v3b = _mm512_set1_epi8(static_cast<char>(cr3[c + 1u]));
                const __m512i sa0 = _mm512_loadu_si512(spa +  0), sb0 = _mm512_loadu_si512(spb +  0);
                const __m512i sa1 = _mm512_loadu_si512(spa + 64), sb1 = _mm512_loadu_si512(spb + 64);
                a0_0 = _mm512_ternarylogic_epi64(a0_0, _mm512_gf2p8mul_epi8(sa0, v0a), _mm512_gf2p8mul_epi8(sb0, v0b), 0x96);
                a0_1 = _mm512_ternarylogic_epi64(a0_1, _mm512_gf2p8mul_epi8(sa1, v0a), _mm512_gf2p8mul_epi8(sb1, v0b), 0x96);
                a1_0 = _mm512_ternarylogic_epi64(a1_0, _mm512_gf2p8mul_epi8(sa0, v1a), _mm512_gf2p8mul_epi8(sb0, v1b), 0x96);
                a1_1 = _mm512_ternarylogic_epi64(a1_1, _mm512_gf2p8mul_epi8(sa1, v1a), _mm512_gf2p8mul_epi8(sb1, v1b), 0x96);
                a2_0 = _mm512_ternarylogic_epi64(a2_0, _mm512_gf2p8mul_epi8(sa0, v2a), _mm512_gf2p8mul_epi8(sb0, v2b), 0x96);
                a2_1 = _mm512_ternarylogic_epi64(a2_1, _mm512_gf2p8mul_epi8(sa1, v2a), _mm512_gf2p8mul_epi8(sb1, v2b), 0x96);
                a3_0 = _mm512_ternarylogic_epi64(a3_0, _mm512_gf2p8mul_epi8(sa0, v3a), _mm512_gf2p8mul_epi8(sb0, v3b), 0x96);
                a3_1 = _mm512_ternarylogic_epi64(a3_1, _mm512_gf2p8mul_epi8(sa1, v3a), _mm512_gf2p8mul_epi8(sb1, v3b), 0x96);
            }
            for (; c < n_cols; ++c) {
                const uint8_t* sp = src_ptrs[c] + src_off + off;
                const __m512i s0 = _mm512_loadu_si512(sp +  0);
                const __m512i s1 = _mm512_loadu_si512(sp + 64);
                const __m512i v0 = _mm512_set1_epi8(static_cast<char>(cr0[c]));
                const __m512i v1 = _mm512_set1_epi8(static_cast<char>(cr1[c]));
                const __m512i v2 = _mm512_set1_epi8(static_cast<char>(cr2[c]));
                const __m512i v3 = _mm512_set1_epi8(static_cast<char>(cr3[c]));
                a0_0 = _mm512_xor_si512(a0_0, _mm512_gf2p8mul_epi8(s0, v0));
                a0_1 = _mm512_xor_si512(a0_1, _mm512_gf2p8mul_epi8(s1, v0));
                a1_0 = _mm512_xor_si512(a1_0, _mm512_gf2p8mul_epi8(s0, v1));
                a1_1 = _mm512_xor_si512(a1_1, _mm512_gf2p8mul_epi8(s1, v1));
                a2_0 = _mm512_xor_si512(a2_0, _mm512_gf2p8mul_epi8(s0, v2));
                a2_1 = _mm512_xor_si512(a2_1, _mm512_gf2p8mul_epi8(s1, v2));
                a3_0 = _mm512_xor_si512(a3_0, _mm512_gf2p8mul_epi8(s0, v3));
                a3_1 = _mm512_xor_si512(a3_1, _mm512_gf2p8mul_epi8(s1, v3));
            }
            uint8_t* d0 = dst_ptrs[r + 0u] + dst_off + off; _mm512_storeu_si512(d0, a0_0); _mm512_storeu_si512(d0 + 64, a0_1);
            uint8_t* d1 = dst_ptrs[r + 1u] + dst_off + off; _mm512_storeu_si512(d1, a1_0); _mm512_storeu_si512(d1 + 64, a1_1);
            uint8_t* d2 = dst_ptrs[r + 2u] + dst_off + off; _mm512_storeu_si512(d2, a2_0); _mm512_storeu_si512(d2 + 64, a2_1);
            uint8_t* d3 = dst_ptrs[r + 3u] + dst_off + off; _mm512_storeu_si512(d3, a3_0); _mm512_storeu_si512(d3 + 64, a3_1);
        }
        for (; r < n_rows; ++r) {
            uint8_t* dst = dst_ptrs[r] + dst_off + off;
            const uint8_t* cr = coeffs_rxc + static_cast<size_t>(r) * n_cols;
            __m512i a0 = _mm512_setzero_si512(), a1 = _mm512_setzero_si512();
            for (uint32_t c = 0; c < n_cols; ++c) {
                if (cr[c] == 0u) continue;
                const uint8_t* sp = src_ptrs[c] + src_off + off;
                const __m512i vc = _mm512_set1_epi8(static_cast<char>(cr[c]));
                a0 = _mm512_xor_si512(a0, _mm512_gf2p8mul_epi8(_mm512_loadu_si512(sp +  0), vc));
                a1 = _mm512_xor_si512(a1, _mm512_gf2p8mul_epi8(_mm512_loadu_si512(sp + 64), vc));
            }
            _mm512_storeu_si512(dst + 0, a0); _mm512_storeu_si512(dst + 64, a1);
        }
        off += 128u;
    }

    for (; off < len; off += 64u) {
        const size_t rem = len - off;
        const __mmask64 km = (rem >= 64u) ? ~0ULL : ((1ULL << rem) - 1ULL);
        uint32_t r = 0u;
        for (; r + 4u <= n_rows; r += 4u) {
            const uint8_t* cr0 = coeffs_rxc + static_cast<size_t>(r + 0u) * n_cols;
            const uint8_t* cr1 = coeffs_rxc + static_cast<size_t>(r + 1u) * n_cols;
            const uint8_t* cr2 = coeffs_rxc + static_cast<size_t>(r + 2u) * n_cols;
            const uint8_t* cr3 = coeffs_rxc + static_cast<size_t>(r + 3u) * n_cols;
            __m512i a0 = _mm512_setzero_si512(), a1 = _mm512_setzero_si512();
            __m512i a2 = _mm512_setzero_si512(), a3 = _mm512_setzero_si512();
            for (uint32_t c = 0; c < n_cols; ++c) {
                const uint8_t c0 = cr0[c], c1 = cr1[c], c2 = cr2[c], c3 = cr3[c];
                if ((c0 | c1 | c2 | c3) == 0u) continue;
                const __m512i s0 = _mm512_maskz_loadu_epi8(km, src_ptrs[c] + src_off + off);
                a0 = _mm512_xor_si512(a0, _mm512_gf2p8mul_epi8(s0, _mm512_set1_epi8(static_cast<char>(c0))));
                a1 = _mm512_xor_si512(a1, _mm512_gf2p8mul_epi8(s0, _mm512_set1_epi8(static_cast<char>(c1))));
                a2 = _mm512_xor_si512(a2, _mm512_gf2p8mul_epi8(s0, _mm512_set1_epi8(static_cast<char>(c2))));
                a3 = _mm512_xor_si512(a3, _mm512_gf2p8mul_epi8(s0, _mm512_set1_epi8(static_cast<char>(c3))));
            }
            _mm512_mask_storeu_epi8(dst_ptrs[r + 0u] + dst_off + off, km, a0);
            _mm512_mask_storeu_epi8(dst_ptrs[r + 1u] + dst_off + off, km, a1);
            _mm512_mask_storeu_epi8(dst_ptrs[r + 2u] + dst_off + off, km, a2);
            _mm512_mask_storeu_epi8(dst_ptrs[r + 3u] + dst_off + off, km, a3);
        }
        for (; r < n_rows; ++r) {
            const uint8_t* cr = coeffs_rxc + static_cast<size_t>(r) * n_cols;
            __m512i acc = _mm512_setzero_si512();
            for (uint32_t c = 0; c < n_cols; ++c) {
                if (cr[c] == 0u) continue;
                const __m512i sv = _mm512_maskz_loadu_epi8(km, src_ptrs[c] + src_off + off);
                acc = _mm512_xor_si512(acc, _mm512_gf2p8mul_epi8(sv, _mm512_set1_epi8(static_cast<char>(cr[c]))));
            }
            _mm512_mask_storeu_epi8(dst_ptrs[r] + dst_off + off, km, acc);
        }
    }
}

// Karatsuba-GFNI 4-row x 128B (2-ZMM = 8 accumulators + 1 swap + 4 src + 2 coeff = 15 <= 32 ZMMs, 0 spills!) GF(2^16) GEMM
void avx512_gfni_r0_gf16_matmul(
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
    if (n_cols == 0u) {
        for (uint32_t r = 0; r < n_rows; ++r) std::memset(dst_ptrs[r] + dst_off, 0, even_len);
        return;
    }
    alignas(16) static constexpr uint8_t kSwap16[16] = {1,0,3,2,5,4,7,6,9,8,11,10,13,12,15,14};
    const __m512i swap_adj = _mm512_broadcast_i32x4(_mm_load_si128(reinterpret_cast<const __m128i*>(kSwap16)));
    auto prep_gf16 = [](uint16_t coeff, __m512i& cd, __m512i& cc) noexcept {
        const uint8_t a  = static_cast<uint8_t>(coeff & 0xFFu);
        const uint8_t b  = static_cast<uint8_t>((coeff >> 8) & 0xFFu);
        const uint8_t kb = WH3_GF8_TAB.exp[static_cast<uint32_t>(WH3_GF8_TAB.log[WH3_GF16_KAPPA]) + WH3_GF8_TAB.log[b]];
        const uint8_t kbz = (b == 0u) ? 0u : kb;
        const uint8_t ab = static_cast<uint8_t>(a ^ b);
        cd = _mm512_set1_epi16(static_cast<short>(static_cast<uint16_t>(a)   | (static_cast<uint16_t>(ab) << 8)));
        cc = _mm512_set1_epi16(static_cast<short>(static_cast<uint16_t>(kbz) | (static_cast<uint16_t>(b)  << 8)));
    };

    uint32_t r = 0u;
    for (; r + 4u <= n_rows; r += 4u) {
        uint8_t* d0 = dst_ptrs[r + 0u] + dst_off;
        uint8_t* d1 = dst_ptrs[r + 1u] + dst_off;
        uint8_t* d2 = dst_ptrs[r + 2u] + dst_off;
        uint8_t* d3 = dst_ptrs[r + 3u] + dst_off;
        const uint16_t* cr0 = coeffs_rxc + static_cast<size_t>(r + 0u) * n_cols;
        const uint16_t* cr1 = coeffs_rxc + static_cast<size_t>(r + 1u) * n_cols;
        const uint16_t* cr2 = coeffs_rxc + static_cast<size_t>(r + 2u) * n_cols;
        const uint16_t* cr3 = coeffs_rxc + static_cast<size_t>(r + 3u) * n_cols;

        size_t off = 0u;
        for (; off + 128u <= even_len; off += 128u) {
            __m512i a0_0 = _mm512_setzero_si512(), a0_1 = _mm512_setzero_si512();
            __m512i a1_0 = _mm512_setzero_si512(), a1_1 = _mm512_setzero_si512();
            __m512i a2_0 = _mm512_setzero_si512(), a2_1 = _mm512_setzero_si512();
            __m512i a3_0 = _mm512_setzero_si512(), a3_1 = _mm512_setzero_si512();
            for (uint32_t c = 0; c < n_cols; ++c) {
                const uint16_t c0 = cr0[c], c1 = cr1[c], c2 = cr2[c], c3 = cr3[c];
                if ((c0 | c1 | c2 | c3) == 0u) continue;
                const uint8_t* sp = src_ptrs[c] + src_off + off;
                const __m512i v0  = _mm512_loadu_si512(sp +  0), v1  = _mm512_loadu_si512(sp + 64);
                const __m512i vs0 = _mm512_shuffle_epi8(v0, swap_adj), vs1 = _mm512_shuffle_epi8(v1, swap_adj);
                __m512i cd, cc;
                if (c0) {
                    prep_gf16(c0, cd, cc);
                    a0_0 = _mm512_ternarylogic_epi64(a0_0, _mm512_gf2p8mul_epi8(v0, cd), _mm512_gf2p8mul_epi8(vs0, cc), 0x96);
                    a0_1 = _mm512_ternarylogic_epi64(a0_1, _mm512_gf2p8mul_epi8(v1, cd), _mm512_gf2p8mul_epi8(vs1, cc), 0x96);
                }
                if (c1) {
                    prep_gf16(c1, cd, cc);
                    a1_0 = _mm512_ternarylogic_epi64(a1_0, _mm512_gf2p8mul_epi8(v0, cd), _mm512_gf2p8mul_epi8(vs0, cc), 0x96);
                    a1_1 = _mm512_ternarylogic_epi64(a1_1, _mm512_gf2p8mul_epi8(v1, cd), _mm512_gf2p8mul_epi8(vs1, cc), 0x96);
                }
                if (c2) {
                    prep_gf16(c2, cd, cc);
                    a2_0 = _mm512_ternarylogic_epi64(a2_0, _mm512_gf2p8mul_epi8(v0, cd), _mm512_gf2p8mul_epi8(vs0, cc), 0x96);
                    a2_1 = _mm512_ternarylogic_epi64(a2_1, _mm512_gf2p8mul_epi8(v1, cd), _mm512_gf2p8mul_epi8(vs1, cc), 0x96);
                }
                if (c3) {
                    prep_gf16(c3, cd, cc);
                    a3_0 = _mm512_ternarylogic_epi64(a3_0, _mm512_gf2p8mul_epi8(v0, cd), _mm512_gf2p8mul_epi8(vs0, cc), 0x96);
                    a3_1 = _mm512_ternarylogic_epi64(a3_1, _mm512_gf2p8mul_epi8(v1, cd), _mm512_gf2p8mul_epi8(vs1, cc), 0x96);
                }
            }
            _mm512_storeu_si512(d0 + off + 0, a0_0); _mm512_storeu_si512(d0 + off + 64, a0_1);
            _mm512_storeu_si512(d1 + off + 0, a1_0); _mm512_storeu_si512(d1 + off + 64, a1_1);
            _mm512_storeu_si512(d2 + off + 0, a2_0); _mm512_storeu_si512(d2 + off + 64, a2_1);
            _mm512_storeu_si512(d3 + off + 0, a3_0); _mm512_storeu_si512(d3 + off + 64, a3_1);
        }
        for (; off < even_len; off += 64u) {
            const size_t rem = even_len - off;
            const __mmask64 km = (rem >= 64u) ? ~0ULL : ((1ULL << rem) - 1ULL);
            __m512i a0 = _mm512_setzero_si512(), a1 = _mm512_setzero_si512();
            __m512i a2 = _mm512_setzero_si512(), a3 = _mm512_setzero_si512();
            for (uint32_t c = 0; c < n_cols; ++c) {
                const uint16_t c0 = cr0[c], c1 = cr1[c], c2 = cr2[c], c3 = cr3[c];
                if ((c0 | c1 | c2 | c3) == 0u) continue;
                const __m512i v  = _mm512_maskz_loadu_epi8(km, src_ptrs[c] + src_off + off);
                const __m512i vs = _mm512_shuffle_epi8(v, swap_adj);
                __m512i cd, cc;
                if (c0) { prep_gf16(c0, cd, cc); a0 = _mm512_ternarylogic_epi64(a0, _mm512_gf2p8mul_epi8(v, cd), _mm512_gf2p8mul_epi8(vs, cc), 0x96); }
                if (c1) { prep_gf16(c1, cd, cc); a1 = _mm512_ternarylogic_epi64(a1, _mm512_gf2p8mul_epi8(v, cd), _mm512_gf2p8mul_epi8(vs, cc), 0x96); }
                if (c2) { prep_gf16(c2, cd, cc); a2 = _mm512_ternarylogic_epi64(a2, _mm512_gf2p8mul_epi8(v, cd), _mm512_gf2p8mul_epi8(vs, cc), 0x96); }
                if (c3) { prep_gf16(c3, cd, cc); a3 = _mm512_ternarylogic_epi64(a3, _mm512_gf2p8mul_epi8(v, cd), _mm512_gf2p8mul_epi8(vs, cc), 0x96); }
            }
            _mm512_mask_storeu_epi8(d0 + off, km, a0);
            _mm512_mask_storeu_epi8(d1 + off, km, a1);
            _mm512_mask_storeu_epi8(d2 + off, km, a2);
            _mm512_mask_storeu_epi8(d3 + off, km, a3);
        }
    }

    for (; r < n_rows; ++r) {
        uint8_t* dst = dst_ptrs[r] + dst_off;
        const uint16_t* cr = coeffs_rxc + static_cast<size_t>(r) * n_cols;
        for (size_t off = 0u; off < even_len; off += 64u) {
            const size_t rem = even_len - off;
            const __mmask64 km = (rem >= 64u) ? ~0ULL : ((1ULL << rem) - 1ULL);
            __m512i acc = _mm512_setzero_si512();
            for (uint32_t c = 0; c < n_cols; ++c) {
                if (cr[c] == 0u) continue;
                const __m512i v  = _mm512_maskz_loadu_epi8(km, src_ptrs[c] + src_off + off);
                const __m512i vs = _mm512_shuffle_epi8(v, swap_adj);
                __m512i cd, cc;
                prep_gf16(cr[c], cd, cc);
                acc = _mm512_ternarylogic_epi64(acc, _mm512_gf2p8mul_epi8(v, cd), _mm512_gf2p8mul_epi8(vs, cc), 0x96);
            }
            _mm512_mask_storeu_epi8(dst + off, km, acc);
        }
    }
}

// 4-row x 64B (1-ZMM = 4 accumulators + 3 shuffles + 4 src + 4 coeff = 15 <= 32 ZMMs, 0 calls, 0 spills!) GF(2^32) GEMM
void avx512_gfni_r0_gf32_matmul(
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
    if (n_cols == 0u) {
        for (uint32_t r = 0; r < n_rows; ++r) std::memset(dst_ptrs[r] + dst_off, 0, mult4_len);
        return;
    }
    alignas(16) static constexpr uint8_t kR1[16] = {1,2,3,0, 5,6,7,4, 9,10,11,8, 13,14,15,12};
    alignas(16) static constexpr uint8_t kR2[16] = {2,3,0,1, 6,7,4,5, 10,11,8,9, 14,15,12,13};
    alignas(16) static constexpr uint8_t kR3[16] = {3,0,1,2, 7,4,5,6, 11,8,9,10, 15,12,13,14};

    auto pack_coeff_words = [](uint32_t coeff, int out_w[4]) noexcept {
        if (coeff <= 1u) {
            out_w[0] = out_w[1] = out_w[2] = out_w[3] = 0;
            return;
        }
        uint8_t M[4][4];
        gf32_expand_byte_matrix(coeff, M);
        auto pack4 = [](uint8_t b0, uint8_t b1, uint8_t b2, uint8_t b3) noexcept -> int {
            return static_cast<int>(
                static_cast<uint32_t>(b0) | (static_cast<uint32_t>(b1) << 8) |
                (static_cast<uint32_t>(b2) << 16) | (static_cast<uint32_t>(b3) << 24));
        };
        out_w[0] = pack4(M[0][0], M[1][1], M[2][2], M[3][3]);
        out_w[1] = pack4(M[0][1], M[1][2], M[2][3], M[3][0]);
        out_w[2] = pack4(M[0][2], M[1][3], M[2][0], M[3][1]);
        out_w[3] = pack4(M[0][3], M[1][0], M[2][1], M[3][2]);
    };

    int pk[64][4][4];
    uint32_t r = 0u;
    for (; r + 4u <= n_rows; r += 4u) {
        uint8_t* d0 = dst_ptrs[r + 0u] + dst_off;
        uint8_t* d1 = dst_ptrs[r + 1u] + dst_off;
        uint8_t* d2 = dst_ptrs[r + 2u] + dst_off;
        uint8_t* d3 = dst_ptrs[r + 3u] + dst_off;
        const uint32_t* cr0 = coeffs_rxc + static_cast<size_t>(r + 0u) * n_cols;
        const uint32_t* cr1 = coeffs_rxc + static_cast<size_t>(r + 1u) * n_cols;
        const uint32_t* cr2 = coeffs_rxc + static_cast<size_t>(r + 2u) * n_cols;
        const uint32_t* cr3 = coeffs_rxc + static_cast<size_t>(r + 3u) * n_cols;

        for (uint32_t c_base = 0u; c_base < n_cols; c_base += 64u) {
            const uint32_t blk_cols = (n_cols - c_base > 64u) ? 64u : (n_cols - c_base);
            for (uint32_t cb = 0u; cb < blk_cols; ++cb) {
                const uint32_t c = c_base + cb;
                pack_coeff_words(cr0[c], pk[cb][0]);
                pack_coeff_words(cr1[c], pk[cb][1]);
                pack_coeff_words(cr2[c], pk[cb][2]);
                pack_coeff_words(cr3[c], pk[cb][3]);
            }

            const __m512i r1 = _mm512_broadcast_i32x4(_mm_load_si128(reinterpret_cast<const __m128i*>(kR1)));
            const __m512i r2 = _mm512_broadcast_i32x4(_mm_load_si128(reinterpret_cast<const __m128i*>(kR2)));
            const __m512i r3 = _mm512_broadcast_i32x4(_mm_load_si128(reinterpret_cast<const __m128i*>(kR3)));

            for (size_t off = 0u; off < mult4_len; off += 64u) {
                const size_t rem = mult4_len - off;
                const __mmask64 km = (rem >= 64u) ? ~0ULL : ((1ULL << rem) - 1ULL);
                __m512i a0 = (c_base == 0u) ? _mm512_setzero_si512() : _mm512_maskz_loadu_epi8(km, d0 + off);
                __m512i a1 = (c_base == 0u) ? _mm512_setzero_si512() : _mm512_maskz_loadu_epi8(km, d1 + off);
                __m512i a2 = (c_base == 0u) ? _mm512_setzero_si512() : _mm512_maskz_loadu_epi8(km, d2 + off);
                __m512i a3 = (c_base == 0u) ? _mm512_setzero_si512() : _mm512_maskz_loadu_epi8(km, d3 + off);
                for (uint32_t cb = 0u; cb < blk_cols; ++cb) {
                    const uint32_t c  = c_base + cb;
                    const uint32_t c0 = cr0[c], c1 = cr1[c], c2 = cr2[c], c3 = cr3[c];
                    if ((c0 | c1 | c2 | c3) == 0u) continue;
                    const __m512i v0 = _mm512_maskz_loadu_epi8(km, src_ptrs[c] + src_off + off);
                    const __m512i v1 = _mm512_shuffle_epi8(v0, r1);
                    const __m512i v2 = _mm512_shuffle_epi8(v0, r2);
                    const __m512i v3 = _mm512_shuffle_epi8(v0, r3);
                    auto mul_acc = [&](uint32_t cf, const int kw[4], __m512i& acc) noexcept {
                        if (cf == 0u) return;
                        if (cf == 1u) { acc = _mm512_xor_si512(acc, v0); return; }
                        const __m512i k0 = _mm512_set1_epi32(kw[0]);
                        const __m512i k1 = _mm512_set1_epi32(kw[1]);
                        const __m512i k2 = _mm512_set1_epi32(kw[2]);
                        const __m512i k3 = _mm512_set1_epi32(kw[3]);
                        const __m512i t  = _mm512_ternarylogic_epi64(acc, _mm512_gf2p8mul_epi8(v0, k0), _mm512_gf2p8mul_epi8(v1, k1), 0x96);
                        acc              = _mm512_ternarylogic_epi64(t,   _mm512_gf2p8mul_epi8(v2, k2), _mm512_gf2p8mul_epi8(v3, k3), 0x96);
                    };
                    mul_acc(c0, pk[cb][0], a0);
                    mul_acc(c1, pk[cb][1], a1);
                    mul_acc(c2, pk[cb][2], a2);
                    mul_acc(c3, pk[cb][3], a3);
                }
                _mm512_mask_storeu_epi8(d0 + off, km, a0);
                _mm512_mask_storeu_epi8(d1 + off, km, a1);
                _mm512_mask_storeu_epi8(d2 + off, km, a2);
                _mm512_mask_storeu_epi8(d3 + off, km, a3);
            }
        }
    }
    for (; r < n_rows; ++r) {
        uint8_t* dst = dst_ptrs[r] + dst_off;
        const uint32_t* cr = coeffs_rxc + static_cast<size_t>(r) * n_cols;
        for (uint32_t c_base = 0u; c_base < n_cols; c_base += 64u) {
            const uint32_t blk_cols = (n_cols - c_base > 64u) ? 64u : (n_cols - c_base);
            for (uint32_t cb = 0u; cb < blk_cols; ++cb) {
                pack_coeff_words(cr[c_base + cb], pk[cb][0]);
            }
            const __m512i r1 = _mm512_broadcast_i32x4(_mm_load_si128(reinterpret_cast<const __m128i*>(kR1)));
            const __m512i r2 = _mm512_broadcast_i32x4(_mm_load_si128(reinterpret_cast<const __m128i*>(kR2)));
            const __m512i r3 = _mm512_broadcast_i32x4(_mm_load_si128(reinterpret_cast<const __m128i*>(kR3)));
            for (size_t off = 0u; off < mult4_len; off += 64u) {
                const size_t rem = mult4_len - off;
                const __mmask64 km = (rem >= 64u) ? ~0ULL : ((1ULL << rem) - 1ULL);
                __m512i acc = (c_base == 0u) ? _mm512_setzero_si512() : _mm512_maskz_loadu_epi8(km, dst + off);
                for (uint32_t cb = 0u; cb < blk_cols; ++cb) {
                    const uint32_t c  = c_base + cb;
                    const uint32_t cf = cr[c];
                    if (cf == 0u) continue;
                    const __m512i v0 = _mm512_maskz_loadu_epi8(km, src_ptrs[c] + src_off + off);
                    if (cf == 1u) { acc = _mm512_xor_si512(acc, v0); continue; }
                    const __m512i v1 = _mm512_shuffle_epi8(v0, r1);
                    const __m512i v2 = _mm512_shuffle_epi8(v0, r2);
                    const __m512i v3 = _mm512_shuffle_epi8(v0, r3);
                    const __m512i k0 = _mm512_set1_epi32(pk[cb][0][0]);
                    const __m512i k1 = _mm512_set1_epi32(pk[cb][0][1]);
                    const __m512i k2 = _mm512_set1_epi32(pk[cb][0][2]);
                    const __m512i k3 = _mm512_set1_epi32(pk[cb][0][3]);
                    const __m512i t  = _mm512_ternarylogic_epi64(acc, _mm512_gf2p8mul_epi8(v0, k0), _mm512_gf2p8mul_epi8(v1, k1), 0x96);
                    acc              = _mm512_ternarylogic_epi64(t,   _mm512_gf2p8mul_epi8(v2, k2), _mm512_gf2p8mul_epi8(v3, k3), 0x96);
                }
                _mm512_mask_storeu_epi8(dst + off, km, acc);
            }
        }
    }
}

// Hardware AVX-512+GFNI (`VGF2P8AFFINEINVQB` + `VGF2P8MULB`) merged e x K GF(2^8) Cauchy matrix builder!
// Cuts O(e^2) scalar table-lookup setup from ~2.1 us -> ~0.3 us with 0 ZMM spills!
void avx512_gfni_r0_gf8_build_merged_cauchy(
    uint8_t* M_merged,
    uint8_t* C_surv,
    uint8_t* scratch_3584b,
    const uint32_t* x_rep,
    const uint16_t* y_miss,
    const uint16_t* y_surv,
    uint32_t e,
    uint32_t n_surv) noexcept
{
    if (e == 0u) return;
    const uint32_t K = e + n_surv;
    uint8_t* rep8  = scratch_3584b +    0u;
    uint8_t* miss8 = scratch_3584b +  256u;
    uint8_t* surv8 = scratch_3584b +  512u;
    uint8_t* xf8   = scratch_3584b +  768u;
    uint8_t* yf8   = scratch_3584b + 1024u;
    uint8_t* cinv8 = scratch_3584b + 1280u; // [8 * 256 = 2048 B] -> total 3328 <= 3584 B!

    for (uint32_t i = 0; i < e; ++i) {
        rep8[i]  = static_cast<uint8_t>(x_rep[i]);
        miss8[i] = static_cast<uint8_t>(y_miss[i]);
    }
    for (uint32_t s = 0; s < n_surv; ++s) {
        surv8[s] = static_cast<uint8_t>(y_surv[s]);
    }

    // 1. Vectorized rank-1 Cauchy factors `xf8[0..e-1]` and `yf8[0..e-1]`
    {
        const __m512i kId8   = _mm512_set1_epi64(static_cast<long long>(0x0102040810204080ULL));
        const __m512i v_zero = _mm512_setzero_si512();
        const __m512i v_one  = _mm512_set1_epi8(1);
        for (uint32_t z = 0u; z < e; z += 64u) {
            const uint32_t rem = e - z;
            const __mmask64 km = (rem >= 64u) ? ~0ULL : ((1ULL << rem) - 1ULL);
            const __m512i vx = _mm512_maskz_loadu_epi8(km, rep8 + z);
            const __m512i vy = _mm512_maskz_loadu_epi8(km, miss8 + z);
            __m512i nx = v_one, dx = v_one, ny = v_one, dy = v_one;
            for (uint32_t k = 0; k < e; ++k) {
                const __m512i b_mk = _mm512_set1_epi8(static_cast<char>(miss8[k]));
                const __m512i b_rk = _mm512_set1_epi8(static_cast<char>(rep8[k]));
                nx = _mm512_gf2p8mul_epi8(nx, _mm512_xor_si512(vx, b_mk));
                ny = _mm512_gf2p8mul_epi8(ny, _mm512_xor_si512(b_rk, vy));
                const __m512i diff_x = _mm512_xor_si512(vx, b_rk);
                const __m512i diff_y = _mm512_xor_si512(vy, b_mk);
                const __mmask64 nzx  = _mm512_cmpneq_epi8_mask(diff_x, v_zero);
                const __mmask64 nzy  = _mm512_cmpneq_epi8_mask(diff_y, v_zero);
                dx = _mm512_mask_gf2p8mul_epi8(dx, nzx, dx, diff_x);
                dy = _mm512_mask_gf2p8mul_epi8(dy, nzy, dy, diff_y);
            }
            const __m512i v_xf = _mm512_gf2p8mul_epi8(nx, _mm512_gf2p8affineinv_epi64_epi8(dx, kId8, 0));
            const __m512i v_yf = _mm512_gf2p8mul_epi8(ny, _mm512_gf2p8affineinv_epi64_epi8(dy, kId8, 0));
            _mm512_mask_storeu_epi8(xf8 + z, km, v_xf);
            _mm512_mask_storeu_epi8(yf8 + z, km, v_yf);
        }
    }

    // 2. Vectorized `C_surv[e * n_surv]` via hardware `VGF2P8AFFINEINVQB`
    const uint8_t* csurv_ptrs[256];
    {
        const __m512i kId8 = _mm512_set1_epi64(static_cast<long long>(0x0102040810204080ULL));
        for (uint32_t i = 0; i < e; ++i) {
            uint8_t* srow = C_surv + static_cast<size_t>(i) * n_surv;
            csurv_ptrs[i] = srow;
            const __m512i v_xr = _mm512_set1_epi8(static_cast<char>(rep8[i]));
            for (uint32_t s = 0u; s < n_surv; s += 64u) {
                const uint32_t rem = n_surv - s;
                const __mmask64 km = (rem >= 64u) ? ~0ULL : ((1ULL << rem) - 1ULL);
                const __m512i vs   = _mm512_maskz_loadu_epi8(km, surv8 + s);
                const __m512i invs = _mm512_gf2p8affineinv_epi64_epi8(_mm512_xor_si512(v_xr, vs), kId8, 0);
                _mm512_mask_storeu_epi8(srow + s, km, invs);
            }
        }
    }

    // 3. Vectorized `C_inv` + `C_inv * C_surv` into `M_merged[e * K]`
    uint8_t* g_dst8[8];
    for (uint32_t j0 = 0u; j0 < e; j0 += 8u) {
        const uint32_t blk_r = (e - j0 > 8u) ? 8u : (e - j0);
        {
            const __m512i kId8 = _mm512_set1_epi64(static_cast<long long>(0x0102040810204080ULL));
            for (uint32_t r = 0; r < blk_r; ++r) {
                const uint32_t j  = j0 + r;
                uint8_t* mrow     = M_merged + static_cast<size_t>(j) * K;
                uint8_t* crow     = cinv8 + static_cast<size_t>(r) * e;
                const __m512i vyf = _mm512_set1_epi8(static_cast<char>(yf8[j]));
                const __m512i vyj = _mm512_set1_epi8(static_cast<char>(miss8[j]));
                for (uint32_t i = 0u; i < e; i += 64u) {
                    const uint32_t rem = e - i;
                    const __mmask64 km = (rem >= 64u) ? ~0ULL : ((1ULL << rem) - 1ULL);
                    const __m512i vrep = _mm512_maskz_loadu_epi8(km, rep8 + i);
                    const __m512i vxf  = _mm512_maskz_loadu_epi8(km, xf8 + i);
                    const __m512i inv  = _mm512_gf2p8affineinv_epi64_epi8(_mm512_xor_si512(vrep, vyj), kId8, 0);
                    const __m512i cij  = _mm512_gf2p8mul_epi8(_mm512_gf2p8mul_epi8(inv, vxf), vyf);
                    _mm512_mask_storeu_epi8(mrow + i, km, cij);
                    _mm512_mask_storeu_epi8(crow + i, km, cij);
                }
                g_dst8[r] = mrow + e;
            }
        }
        if (n_surv > 0u) {
            avx512_gfni_r0_gf8_matmul(g_dst8, 0u, csurv_ptrs, 0u, cinv8, blk_r, e, n_surv);
        }
    }
}

constexpr Wh3KernelTable kAvx512GfniTable = {
    "AVX512_GFNI",
    WirehairV3Isa_AVX512_GFNI,
    wh3_avx512_xor_buf,
    wh3_avx512_xor_assign_multi,
    wh3_avx512_xor_accum_multi,
    wh3_avx512_build_tag64_table,
    wh3_avx512_apply_tag64_table,
    wh3_avx512_plane_0transpose_mul_theta,
    avx512_gfni_gf64_matvec_lanes,
    avx512_gfni_r0_gf8_mul_add,
    avx512_gfni_r0_gf16_mul_add,
    avx512_gfni_r0_gf32_mul_add,
    avx512_gfni_r0_gf8_matmul,
    avx512_gfni_r0_gf16_matmul,
    avx512_gfni_r0_gf32_matmul,
    avx512_gfni_r0_gf8_build_merged_cauchy,
    wh3_avx512_sample_feistel_cands,
    wh3_avx512_fpe_bijection_batch,
    wh3_avx512_xor_aux_masks_u16,
    wh3_avx512_xor_aux_masks_u32,
    wh3_avx512_accum_sketch8_tags,
    wh3_avx512_propagate_peel_64b_u16,
    wh3_avx512_propagate_peel_64b_u32
};

} // namespace

const Wh3KernelTable& wh3_kernels_avx512_gfni() noexcept {
    return kAvx512GfniTable;
}

} // namespace wirehair_v3
