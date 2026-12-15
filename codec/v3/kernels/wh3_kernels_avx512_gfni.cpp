#include "../wh3_kernels.hpp"
#include <immintrin.h>
#include <cstring>

namespace wirehair_v3 {
namespace {

inline __m512i vpclmul512_gf64_reduce(__m512i acc_ev, __m512i acc_od, __m512i v_poly) noexcept {
    const __m512i r1_ev = _mm512_clmulepi64_epi128(acc_ev, v_poly, 0x01);
    const __m512i r2_ev = _mm512_clmulepi64_epi128(r1_ev,  v_poly, 0x01);
    const __m512i ev    = _mm512_ternarylogic_epi64(acc_ev, r1_ev, r2_ev, 0x96);

    const __m512i r1_od = _mm512_clmulepi64_epi128(acc_od, v_poly, 0x01);
    const __m512i r2_od = _mm512_clmulepi64_epi128(r1_od,  v_poly, 0x01);
    const __m512i od_hi = _mm512_bslli_epi128(_mm512_ternarylogic_epi64(acc_od, r1_od, r2_od, 0x96), 8);

    return _mm512_mask_blend_epi64(0xAAu, ev, od_hi);
}

// 4-row x 1-ZMM deferred-reduction GF(2^64) matrix-vector multiply (2 vpclmulqdq/col instead of 6, 4x fewer rhs loads, <= 16 ZMMs, 0 spills!)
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
    size_t ln = 0u;
    for (; ln + 8u <= num_u64_lanes; ln += 8u) {
        const size_t off = ln * 8u;
        uint32_t r = 0u;
        for (; r + 4u <= f_rows; r += 4u) {
            const uint64_t* mr0 = M_fxh + static_cast<size_t>(r + 0u) * h_cols;
            const uint64_t* mr1 = M_fxh + static_cast<size_t>(r + 1u) * h_cols;
            const uint64_t* mr2 = M_fxh + static_cast<size_t>(r + 2u) * h_cols;
            const uint64_t* mr3 = M_fxh + static_cast<size_t>(r + 3u) * h_cols;
            __m512i ev0 = _mm512_setzero_si512(), od0 = _mm512_setzero_si512();
            __m512i ev1 = _mm512_setzero_si512(), od1 = _mm512_setzero_si512();
            __m512i ev2 = _mm512_setzero_si512(), od2 = _mm512_setzero_si512();
            __m512i ev3 = _mm512_setzero_si512(), od3 = _mm512_setzero_si512();
            for (uint32_t c = 0u; c < h_cols; ++c) {
                const uint64_t c0 = mr0[c], c1 = mr1[c], c2 = mr2[c], c3 = mr3[c];
                if ((c0 | c1 | c2 | c3) == 0ULL) continue;
                const __m512i sv = _mm512_loadu_si512(rhs_strips + static_cast<size_t>(c) * lane_stride + off);
                if (c0 != 0ULL) {
                    const __m512i vc = _mm512_set1_epi64(static_cast<long long>(c0));
                    ev0 = _mm512_xor_si512(ev0, _mm512_clmulepi64_epi128(sv, vc, 0x00));
                    od0 = _mm512_xor_si512(od0, _mm512_clmulepi64_epi128(sv, vc, 0x11));
                }
                if (c1 != 0ULL) {
                    const __m512i vc = _mm512_set1_epi64(static_cast<long long>(c1));
                    ev1 = _mm512_xor_si512(ev1, _mm512_clmulepi64_epi128(sv, vc, 0x00));
                    od1 = _mm512_xor_si512(od1, _mm512_clmulepi64_epi128(sv, vc, 0x11));
                }
                if (c2 != 0ULL) {
                    const __m512i vc = _mm512_set1_epi64(static_cast<long long>(c2));
                    ev2 = _mm512_xor_si512(ev2, _mm512_clmulepi64_epi128(sv, vc, 0x00));
                    od2 = _mm512_xor_si512(od2, _mm512_clmulepi64_epi128(sv, vc, 0x11));
                }
                if (c3 != 0ULL) {
                    const __m512i vc = _mm512_set1_epi64(static_cast<long long>(c3));
                    ev3 = _mm512_xor_si512(ev3, _mm512_clmulepi64_epi128(sv, vc, 0x00));
                    od3 = _mm512_xor_si512(od3, _mm512_clmulepi64_epi128(sv, vc, 0x11));
                }
            }
            _mm512_storeu_si512(out_strips + static_cast<size_t>(r + 0u) * lane_stride + off, vpclmul512_gf64_reduce(ev0, od0, v_poly));
            _mm512_storeu_si512(out_strips + static_cast<size_t>(r + 1u) * lane_stride + off, vpclmul512_gf64_reduce(ev1, od1, v_poly));
            _mm512_storeu_si512(out_strips + static_cast<size_t>(r + 2u) * lane_stride + off, vpclmul512_gf64_reduce(ev2, od2, v_poly));
            _mm512_storeu_si512(out_strips + static_cast<size_t>(r + 3u) * lane_stride + off, vpclmul512_gf64_reduce(ev3, od3, v_poly));
        }
        for (; r < f_rows; ++r) {
            const uint64_t* mrow = M_fxh + static_cast<size_t>(r) * h_cols;
            __m512i ev = _mm512_setzero_si512(), od = _mm512_setzero_si512();
            for (uint32_t c = 0u; c < h_cols; ++c) {
                const uint64_t coeff = mrow[c];
                if (coeff == 0ULL) continue;
                const __m512i sv = _mm512_loadu_si512(rhs_strips + static_cast<size_t>(c) * lane_stride + off);
                const __m512i vc = _mm512_set1_epi64(static_cast<long long>(coeff));
                ev = _mm512_xor_si512(ev, _mm512_clmulepi64_epi128(sv, vc, 0x00));
                od = _mm512_xor_si512(od, _mm512_clmulepi64_epi128(sv, vc, 0x11));
            }
            _mm512_storeu_si512(out_strips + static_cast<size_t>(r) * lane_stride + off, vpclmul512_gf64_reduce(ev, od, v_poly));
        }
    }
    if (ln < num_u64_lanes) {
        const __mmask8 km = static_cast<__mmask8>((1u << (num_u64_lanes - ln)) - 1u);
        const size_t off  = ln * 8u;
        for (uint32_t r = 0u; r < f_rows; ++r) {
            const uint64_t* mrow = M_fxh + static_cast<size_t>(r) * h_cols;
            __m512i ev = _mm512_setzero_si512(), od = _mm512_setzero_si512();
            for (uint32_t c = 0u; c < h_cols; ++c) {
                const uint64_t coeff = mrow[c];
                if (coeff == 0ULL) continue;
                const __m512i sv = _mm512_maskz_loadu_epi64(km, rhs_strips + static_cast<size_t>(c) * lane_stride + off);
                const __m512i vc = _mm512_set1_epi64(static_cast<long long>(coeff));
                ev = _mm512_xor_si512(ev, _mm512_clmulepi64_epi128(sv, vc, 0x00));
                od = _mm512_xor_si512(od, _mm512_clmulepi64_epi128(sv, vc, 0x11));
            }
            _mm512_mask_storeu_epi64(out_strips + static_cast<size_t>(r) * lane_stride + off, km, vpclmul512_gf64_reduce(ev, od, v_poly));
        }
    }
}

void avx512_gfni_r0_gf8_mul_add(uint8_t* dst, const uint8_t* src, uint8_t coeff, size_t len) noexcept {
    if (coeff == 0u) return;
    if (coeff == 1u) { wh3_avx512_xor_buf(dst, src, len); return; }
    const __m512i vc = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[coeff]));
    size_t i = 0;
    for (; i + 64 <= len; i += 64) {
        const __m512i v = _mm512_loadu_si512(src + i);
        const __m512i d = _mm512_loadu_si512(dst + i);
        _mm512_storeu_si512(dst + i, _mm512_xor_si512(d, _mm512_gf2p8affine_epi64_epi8(v, vc, 0)));
    }
    if (i < len) {
        const __mmask64 m = (1ULL << (len - i)) - 1ULL;
        const __m512i v = _mm512_maskz_loadu_epi8(m, src + i);
        const __m512i d = _mm512_maskz_loadu_epi8(m, dst + i);
        _mm512_mask_storeu_epi8(dst + i, m, _mm512_xor_si512(d, _mm512_gf2p8affine_epi64_epi8(v, vc, 0)));
    }
}

void avx512_gfni_r0_gf16_mul_add(uint8_t* dst, const uint8_t* src, uint16_t coeff, size_t even_len) noexcept {
    if (coeff == 0u) return;
    if (coeff == 1u) { wh3_avx512_xor_buf(dst, src, even_len); return; }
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
    const __m512i c_diag  = _mm512_set1_epi16(static_cast<short>(w_diag));
    const __m512i c_cross = _mm512_set1_epi16(static_cast<short>(w_cross));
    const __m512i v_iso   = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_ISO_11D_11B));
    alignas(16) static constexpr uint8_t kSwap16[16] = {1,0,3,2,5,4,7,6,9,8,11,10,13,12,15,14};
    const __m512i swap_adj = _mm512_broadcast_i32x4(_mm_load_si128(reinterpret_cast<const __m128i*>(kSwap16)));

    size_t i = 0;
    for (; i + 64 <= even_len; i += 64) {
        const __m512i vt = _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(src + i), v_iso, 0);
        const __m512i vs = _mm512_shuffle_epi8(vt, swap_adj);
        const __m512i d  = _mm512_loadu_si512(dst + i);
        const __m512i p  = _mm512_xor_si512(_mm512_gf2p8mul_epi8(vt, c_diag), _mm512_gf2p8mul_epi8(vs, c_cross));
        _mm512_storeu_si512(dst + i, _mm512_xor_si512(d, _mm512_gf2p8affine_epi64_epi8(p, v_iso, 0)));
    }
    if (i < even_len) {
        const __mmask64 m = (1ULL << (even_len - i)) - 1ULL;
        const __m512i vt = _mm512_gf2p8affine_epi64_epi8(_mm512_maskz_loadu_epi8(m, src + i), v_iso, 0);
        const __m512i vs = _mm512_shuffle_epi8(vt, swap_adj);
        const __m512i d  = _mm512_maskz_loadu_epi8(m, dst + i);
        const __m512i p  = _mm512_xor_si512(_mm512_gf2p8mul_epi8(vt, c_diag), _mm512_gf2p8mul_epi8(vs, c_cross));
        _mm512_mask_storeu_epi8(dst + i, m, _mm512_xor_si512(d, _mm512_gf2p8affine_epi64_epi8(p, v_iso, 0)));
    }
}

void avx512_gfni_r0_gf32_mul_add(uint8_t* dst, const uint8_t* src, uint32_t coeff, size_t mult4_len) noexcept {
    if (coeff == 0u) return;
    if (coeff == 1u) { wh3_avx512_xor_buf(dst, src, mult4_len); return; }
    uint8_t M[4][4];
    gf32_expand_byte_matrix(coeff, M);
    auto pack4_iso = [](uint8_t b0, uint8_t b1, uint8_t b2, uint8_t b3) -> int {
        return static_cast<int>(
            static_cast<uint32_t>(wh3_iso_11d_11b_byte(b0)) |
            (static_cast<uint32_t>(wh3_iso_11d_11b_byte(b1)) << 8) |
            (static_cast<uint32_t>(wh3_iso_11d_11b_byte(b2)) << 16) |
            (static_cast<uint32_t>(wh3_iso_11d_11b_byte(b3)) << 24));
    };
    const __m512i k0    = _mm512_set1_epi32(pack4_iso(M[0][0], M[1][1], M[2][2], M[3][3]));
    const __m512i k1    = _mm512_set1_epi32(pack4_iso(M[0][1], M[1][2], M[2][3], M[3][0]));
    const __m512i k2    = _mm512_set1_epi32(pack4_iso(M[0][2], M[1][3], M[2][0], M[3][1]));
    const __m512i k3    = _mm512_set1_epi32(pack4_iso(M[0][3], M[1][0], M[2][1], M[3][2]));
    const __m512i v_iso = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_ISO_11D_11B));
    alignas(16) static constexpr uint8_t kR1[16] = {1,2,3,0, 5,6,7,4, 9,10,11,8, 13,14,15,12};
    alignas(16) static constexpr uint8_t kR2[16] = {2,3,0,1, 6,7,4,5, 10,11,8,9, 14,15,12,13};
    alignas(16) static constexpr uint8_t kR3[16] = {3,0,1,2, 7,4,5,6, 11,8,9,10, 15,12,13,14};
    const __m512i r1 = _mm512_broadcast_i32x4(_mm_load_si128(reinterpret_cast<const __m128i*>(kR1)));
    const __m512i r2 = _mm512_broadcast_i32x4(_mm_load_si128(reinterpret_cast<const __m128i*>(kR2)));
    const __m512i r3 = _mm512_broadcast_i32x4(_mm_load_si128(reinterpret_cast<const __m128i*>(kR3)));

    size_t i = 0;
    for (; i + 64 <= mult4_len; i += 64) {
        const __m512i v0  = _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(src + i), v_iso, 0);
        const __m512i v1  = _mm512_shuffle_epi8(v0, r1);
        const __m512i v2  = _mm512_shuffle_epi8(v0, r2);
        const __m512i v3  = _mm512_shuffle_epi8(v0, r3);
        const __m512i d   = _mm512_loadu_si512(dst + i);
        const __m512i p01 = _mm512_xor_si512(_mm512_gf2p8mul_epi8(v0, k0), _mm512_gf2p8mul_epi8(v1, k1));
        const __m512i p1b = _mm512_ternarylogic_epi64(p01, _mm512_gf2p8mul_epi8(v2, k2), _mm512_gf2p8mul_epi8(v3, k3), 0x96);
        _mm512_storeu_si512(dst + i, _mm512_xor_si512(d, _mm512_gf2p8affine_epi64_epi8(p1b, v_iso, 0)));
    }
    if (i < mult4_len) {
        const __mmask64 m = (1ULL << (mult4_len - i)) - 1ULL;
        const __m512i v0  = _mm512_gf2p8affine_epi64_epi8(_mm512_maskz_loadu_epi8(m, src + i), v_iso, 0);
        const __m512i v1  = _mm512_shuffle_epi8(v0, r1);
        const __m512i v2  = _mm512_shuffle_epi8(v0, r2);
        const __m512i v3  = _mm512_shuffle_epi8(v0, r3);
        const __m512i d   = _mm512_maskz_loadu_epi8(m, dst + i);
        const __m512i p01 = _mm512_xor_si512(_mm512_gf2p8mul_epi8(v0, k0), _mm512_gf2p8mul_epi8(v1, k1));
        const __m512i p1b = _mm512_ternarylogic_epi64(p01, _mm512_gf2p8mul_epi8(v2, k2), _mm512_gf2p8mul_epi8(v3, k3), 0x96);
        _mm512_mask_storeu_epi8(dst + i, m, _mm512_xor_si512(d, _mm512_gf2p8affine_epi64_epi8(p1b, v_iso, 0)));
    }
}

// Spill-free AVX512+GFNI Multi-Row R0 GF(2^8)/0x11D GEMM via VGF2P8AFFINEQB (`0` vgf2p8mulb, `0` spills!):
//   - 1-row S=1408 fastpath: 22-ZMM register-resident dot product (26 <= 32 ZMMs, 0 spills, 1 pass!)
//   - 4-row x 256B (4-ZMM) main tile: 16 ZMM accumulators + 4 src + 8 coeff = 28 <= 32 ZMMs (0 spills!)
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

    // 22-ZMM single-row S=1408 fastpath (`r0_dot_1408`) with 2-column `vpternlogq` 3-way XOR fusion (`26 <= 32` ZMMs, 0 spills!)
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
            const __m512i va = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[coeffs_rxc[c + 0u]]));
            const __m512i vb = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[coeffs_rxc[c + 1u]]));
            #define WH3_DOT2_STEP(acc, off_b) \
                acc = _mm512_ternarylogic_epi64(acc, \
                    _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(spa + (off_b)), va, 0), \
                    _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(spb + (off_b)), vb, 0), 0x96)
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
            const __m512i vc = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[cf]));
            a0  = _mm512_xor_si512(a0,  _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sp +    0), vc, 0));
            a1  = _mm512_xor_si512(a1,  _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sp +   64), vc, 0));
            a2  = _mm512_xor_si512(a2,  _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sp +  128), vc, 0));
            a3  = _mm512_xor_si512(a3,  _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sp +  192), vc, 0));
            a4  = _mm512_xor_si512(a4,  _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sp +  256), vc, 0));
            a5  = _mm512_xor_si512(a5,  _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sp +  320), vc, 0));
            a6  = _mm512_xor_si512(a6,  _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sp +  384), vc, 0));
            a7  = _mm512_xor_si512(a7,  _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sp +  448), vc, 0));
            a8  = _mm512_xor_si512(a8,  _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sp +  512), vc, 0));
            a9  = _mm512_xor_si512(a9,  _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sp +  576), vc, 0));
            a10 = _mm512_xor_si512(a10, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sp +  640), vc, 0));
            a11 = _mm512_xor_si512(a11, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sp +  704), vc, 0));
            a12 = _mm512_xor_si512(a12, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sp +  768), vc, 0));
            a13 = _mm512_xor_si512(a13, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sp +  832), vc, 0));
            a14 = _mm512_xor_si512(a14, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sp +  896), vc, 0));
            a15 = _mm512_xor_si512(a15, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sp +  960), vc, 0));
            a16 = _mm512_xor_si512(a16, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sp + 1024), vc, 0));
            a17 = _mm512_xor_si512(a17, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sp + 1088), vc, 0));
            a18 = _mm512_xor_si512(a18, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sp + 1152), vc, 0));
            a19 = _mm512_xor_si512(a19, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sp + 1216), vc, 0));
            a20 = _mm512_xor_si512(a20, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sp + 1280), vc, 0));
            a21 = _mm512_xor_si512(a21, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sp + 1344), vc, 0));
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
                const __m512i v0a = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[cr0[c + 0u]]));
                const __m512i v1a = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[cr1[c + 0u]]));
                const __m512i v2a = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[cr2[c + 0u]]));
                const __m512i v3a = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[cr3[c + 0u]]));
                const __m512i v0b = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[cr0[c + 1u]]));
                const __m512i v1b = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[cr1[c + 1u]]));
                const __m512i v2b = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[cr2[c + 1u]]));
                const __m512i v3b = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[cr3[c + 1u]]));

                #define WH3_TILE4_VEC(s_off, z_idx) \
                    do { \
                        const __m512i sa = _mm512_loadu_si512(spa + (s_off)); \
                        const __m512i sb = _mm512_loadu_si512(spb + (s_off)); \
                        a0_##z_idx = _mm512_ternarylogic_epi64(a0_##z_idx, _mm512_gf2p8affine_epi64_epi8(sa, v0a, 0), _mm512_gf2p8affine_epi64_epi8(sb, v0b, 0), 0x96); \
                        a1_##z_idx = _mm512_ternarylogic_epi64(a1_##z_idx, _mm512_gf2p8affine_epi64_epi8(sa, v1a, 0), _mm512_gf2p8affine_epi64_epi8(sb, v1b, 0), 0x96); \
                        a2_##z_idx = _mm512_ternarylogic_epi64(a2_##z_idx, _mm512_gf2p8affine_epi64_epi8(sa, v2a, 0), _mm512_gf2p8affine_epi64_epi8(sb, v2b, 0), 0x96); \
                        a3_##z_idx = _mm512_ternarylogic_epi64(a3_##z_idx, _mm512_gf2p8affine_epi64_epi8(sa, v3a, 0), _mm512_gf2p8affine_epi64_epi8(sb, v3b, 0), 0x96); \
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
                const __m512i v0 = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[cr0[c]]));
                const __m512i v1 = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[cr1[c]]));
                const __m512i v2 = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[cr2[c]]));
                const __m512i v3 = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[cr3[c]]));
                a0_0 = _mm512_xor_si512(a0_0, _mm512_gf2p8affine_epi64_epi8(s0, v0, 0));
                a0_1 = _mm512_xor_si512(a0_1, _mm512_gf2p8affine_epi64_epi8(s1, v0, 0));
                a0_2 = _mm512_xor_si512(a0_2, _mm512_gf2p8affine_epi64_epi8(s2, v0, 0));
                a0_3 = _mm512_xor_si512(a0_3, _mm512_gf2p8affine_epi64_epi8(s3, v0, 0));
                a1_0 = _mm512_xor_si512(a1_0, _mm512_gf2p8affine_epi64_epi8(s0, v1, 0));
                a1_1 = _mm512_xor_si512(a1_1, _mm512_gf2p8affine_epi64_epi8(s1, v1, 0));
                a1_2 = _mm512_xor_si512(a1_2, _mm512_gf2p8affine_epi64_epi8(s2, v1, 0));
                a1_3 = _mm512_xor_si512(a1_3, _mm512_gf2p8affine_epi64_epi8(s3, v1, 0));
                a2_0 = _mm512_xor_si512(a2_0, _mm512_gf2p8affine_epi64_epi8(s0, v2, 0));
                a2_1 = _mm512_xor_si512(a2_1, _mm512_gf2p8affine_epi64_epi8(s1, v2, 0));
                a2_2 = _mm512_xor_si512(a2_2, _mm512_gf2p8affine_epi64_epi8(s2, v2, 0));
                a2_3 = _mm512_xor_si512(a2_3, _mm512_gf2p8affine_epi64_epi8(s3, v2, 0));
                a3_0 = _mm512_xor_si512(a3_0, _mm512_gf2p8affine_epi64_epi8(s0, v3, 0));
                a3_1 = _mm512_xor_si512(a3_1, _mm512_gf2p8affine_epi64_epi8(s1, v3, 0));
                a3_2 = _mm512_xor_si512(a3_2, _mm512_gf2p8affine_epi64_epi8(s2, v3, 0));
                a3_3 = _mm512_xor_si512(a3_3, _mm512_gf2p8affine_epi64_epi8(s3, v3, 0));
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
                const __m512i vc = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[cr[c]]));
                a0 = _mm512_xor_si512(a0, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sp +   0), vc, 0));
                a1 = _mm512_xor_si512(a1, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sp +  64), vc, 0));
                a2 = _mm512_xor_si512(a2, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sp + 128), vc, 0));
                a3 = _mm512_xor_si512(a3, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sp + 192), vc, 0));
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
                const __m512i v0a = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[cr0[c + 0u]]));
                const __m512i v1a = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[cr1[c + 0u]]));
                const __m512i v2a = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[cr2[c + 0u]]));
                const __m512i v3a = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[cr3[c + 0u]]));
                const __m512i v0b = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[cr0[c + 1u]]));
                const __m512i v1b = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[cr1[c + 1u]]));
                const __m512i v2b = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[cr2[c + 1u]]));
                const __m512i v3b = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[cr3[c + 1u]]));
                const __m512i sa0 = _mm512_loadu_si512(spa +  0), sb0 = _mm512_loadu_si512(spb +  0);
                const __m512i sa1 = _mm512_loadu_si512(spa + 64), sb1 = _mm512_loadu_si512(spb + 64);
                a0_0 = _mm512_ternarylogic_epi64(a0_0, _mm512_gf2p8affine_epi64_epi8(sa0, v0a, 0), _mm512_gf2p8affine_epi64_epi8(sb0, v0b, 0), 0x96);
                a0_1 = _mm512_ternarylogic_epi64(a0_1, _mm512_gf2p8affine_epi64_epi8(sa1, v0a, 0), _mm512_gf2p8affine_epi64_epi8(sb1, v0b, 0), 0x96);
                a1_0 = _mm512_ternarylogic_epi64(a1_0, _mm512_gf2p8affine_epi64_epi8(sa0, v1a, 0), _mm512_gf2p8affine_epi64_epi8(sb0, v1b, 0), 0x96);
                a1_1 = _mm512_ternarylogic_epi64(a1_1, _mm512_gf2p8affine_epi64_epi8(sa1, v1a, 0), _mm512_gf2p8affine_epi64_epi8(sb1, v1b, 0), 0x96);
                a2_0 = _mm512_ternarylogic_epi64(a2_0, _mm512_gf2p8affine_epi64_epi8(sa0, v2a, 0), _mm512_gf2p8affine_epi64_epi8(sb0, v2b, 0), 0x96);
                a2_1 = _mm512_ternarylogic_epi64(a2_1, _mm512_gf2p8affine_epi64_epi8(sa1, v2a, 0), _mm512_gf2p8affine_epi64_epi8(sb1, v2b, 0), 0x96);
                a3_0 = _mm512_ternarylogic_epi64(a3_0, _mm512_gf2p8affine_epi64_epi8(sa0, v3a, 0), _mm512_gf2p8affine_epi64_epi8(sb0, v3b, 0), 0x96);
                a3_1 = _mm512_ternarylogic_epi64(a3_1, _mm512_gf2p8affine_epi64_epi8(sa1, v3a, 0), _mm512_gf2p8affine_epi64_epi8(sb1, v3b, 0), 0x96);
            }
            for (; c < n_cols; ++c) {
                const uint8_t* sp = src_ptrs[c] + src_off + off;
                const __m512i s0 = _mm512_loadu_si512(sp +  0);
                const __m512i s1 = _mm512_loadu_si512(sp + 64);
                const __m512i v0 = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[cr0[c]]));
                const __m512i v1 = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[cr1[c]]));
                const __m512i v2 = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[cr2[c]]));
                const __m512i v3 = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[cr3[c]]));
                a0_0 = _mm512_xor_si512(a0_0, _mm512_gf2p8affine_epi64_epi8(s0, v0, 0));
                a0_1 = _mm512_xor_si512(a0_1, _mm512_gf2p8affine_epi64_epi8(s1, v0, 0));
                a1_0 = _mm512_xor_si512(a1_0, _mm512_gf2p8affine_epi64_epi8(s0, v1, 0));
                a1_1 = _mm512_xor_si512(a1_1, _mm512_gf2p8affine_epi64_epi8(s1, v1, 0));
                a2_0 = _mm512_xor_si512(a2_0, _mm512_gf2p8affine_epi64_epi8(s0, v2, 0));
                a2_1 = _mm512_xor_si512(a2_1, _mm512_gf2p8affine_epi64_epi8(s1, v2, 0));
                a3_0 = _mm512_xor_si512(a3_0, _mm512_gf2p8affine_epi64_epi8(s0, v3, 0));
                a3_1 = _mm512_xor_si512(a3_1, _mm512_gf2p8affine_epi64_epi8(s1, v3, 0));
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
                const __m512i vc = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[cr[c]]));
                a0 = _mm512_xor_si512(a0, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sp +  0), vc, 0));
                a1 = _mm512_xor_si512(a1, _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sp + 64), vc, 0));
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
                a0 = _mm512_xor_si512(a0, _mm512_gf2p8affine_epi64_epi8(s0, _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[c0])), 0));
                a1 = _mm512_xor_si512(a1, _mm512_gf2p8affine_epi64_epi8(s0, _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[c1])), 0));
                a2 = _mm512_xor_si512(a2, _mm512_gf2p8affine_epi64_epi8(s0, _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[c2])), 0));
                a3 = _mm512_xor_si512(a3, _mm512_gf2p8affine_epi64_epi8(s0, _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[c3])), 0));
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
                acc = _mm512_xor_si512(acc, _mm512_gf2p8affine_epi64_epi8(sv, _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_MUL_MAT_11D.mat[cr[c]])), 0));
            }
            _mm512_mask_storeu_epi8(dst_ptrs[r] + dst_off + off, km, acc);
        }
    }
}

// Karatsuba-GFNI 4-row x 128B (2-ZMM = 8 accumulators + 1 swap + 1 iso + 4 src + 2 coeff = 16 <= 32 ZMMs, 0 spills!) GF(2^16) GEMM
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
    const __m512i v_iso    = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_ISO_11D_11B));
    auto prep_gf16 = [](uint16_t coeff, __m512i& cd, __m512i& cc) noexcept {
        const uint8_t a   = static_cast<uint8_t>(coeff & 0xFFu);
        const uint8_t b   = static_cast<uint8_t>((coeff >> 8) & 0xFFu);
        const uint8_t kb  = WH3_GF8_TAB.exp[static_cast<uint32_t>(WH3_GF8_TAB.log[WH3_GF16_KAPPA]) + WH3_GF8_TAB.log[b]];
        const uint8_t kbz = (b == 0u) ? 0u : kb;
        const uint8_t ab  = static_cast<uint8_t>(a ^ b);
        const uint8_t ta  = wh3_iso_11d_11b_byte(a);
        const uint8_t tab = wh3_iso_11d_11b_byte(ab);
        const uint8_t tkb = wh3_iso_11d_11b_byte(kbz);
        const uint8_t tb  = wh3_iso_11d_11b_byte(b);
        cd = _mm512_set1_epi16(static_cast<short>(static_cast<uint16_t>(ta)  | (static_cast<uint16_t>(tab) << 8)));
        cc = _mm512_set1_epi16(static_cast<short>(static_cast<uint16_t>(tkb) | (static_cast<uint16_t>(tb)  << 8)));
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
                const __m512i v0  = _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sp +  0), v_iso, 0);
                const __m512i v1  = _mm512_gf2p8affine_epi64_epi8(_mm512_loadu_si512(sp + 64), v_iso, 0);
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
            _mm512_storeu_si512(d0 + off + 0, _mm512_gf2p8affine_epi64_epi8(a0_0, v_iso, 0));
            _mm512_storeu_si512(d0 + off + 64, _mm512_gf2p8affine_epi64_epi8(a0_1, v_iso, 0));
            _mm512_storeu_si512(d1 + off + 0, _mm512_gf2p8affine_epi64_epi8(a1_0, v_iso, 0));
            _mm512_storeu_si512(d1 + off + 64, _mm512_gf2p8affine_epi64_epi8(a1_1, v_iso, 0));
            _mm512_storeu_si512(d2 + off + 0, _mm512_gf2p8affine_epi64_epi8(a2_0, v_iso, 0));
            _mm512_storeu_si512(d2 + off + 64, _mm512_gf2p8affine_epi64_epi8(a2_1, v_iso, 0));
            _mm512_storeu_si512(d3 + off + 0, _mm512_gf2p8affine_epi64_epi8(a3_0, v_iso, 0));
            _mm512_storeu_si512(d3 + off + 64, _mm512_gf2p8affine_epi64_epi8(a3_1, v_iso, 0));
        }
        for (; off < even_len; off += 64u) {
            const size_t rem = even_len - off;
            const __mmask64 km = (rem >= 64u) ? ~0ULL : ((1ULL << rem) - 1ULL);
            __m512i a0 = _mm512_setzero_si512(), a1 = _mm512_setzero_si512();
            __m512i a2 = _mm512_setzero_si512(), a3 = _mm512_setzero_si512();
            for (uint32_t c = 0; c < n_cols; ++c) {
                const uint16_t c0 = cr0[c], c1 = cr1[c], c2 = cr2[c], c3 = cr3[c];
                if ((c0 | c1 | c2 | c3) == 0u) continue;
                const __m512i v  = _mm512_gf2p8affine_epi64_epi8(_mm512_maskz_loadu_epi8(km, src_ptrs[c] + src_off + off), v_iso, 0);
                const __m512i vs = _mm512_shuffle_epi8(v, swap_adj);
                __m512i cd, cc;
                if (c0) { prep_gf16(c0, cd, cc); a0 = _mm512_ternarylogic_epi64(a0, _mm512_gf2p8mul_epi8(v, cd), _mm512_gf2p8mul_epi8(vs, cc), 0x96); }
                if (c1) { prep_gf16(c1, cd, cc); a1 = _mm512_ternarylogic_epi64(a1, _mm512_gf2p8mul_epi8(v, cd), _mm512_gf2p8mul_epi8(vs, cc), 0x96); }
                if (c2) { prep_gf16(c2, cd, cc); a2 = _mm512_ternarylogic_epi64(a2, _mm512_gf2p8mul_epi8(v, cd), _mm512_gf2p8mul_epi8(vs, cc), 0x96); }
                if (c3) { prep_gf16(c3, cd, cc); a3 = _mm512_ternarylogic_epi64(a3, _mm512_gf2p8mul_epi8(v, cd), _mm512_gf2p8mul_epi8(vs, cc), 0x96); }
            }
            _mm512_mask_storeu_epi8(d0 + off, km, _mm512_gf2p8affine_epi64_epi8(a0, v_iso, 0));
            _mm512_mask_storeu_epi8(d1 + off, km, _mm512_gf2p8affine_epi64_epi8(a1, v_iso, 0));
            _mm512_mask_storeu_epi8(d2 + off, km, _mm512_gf2p8affine_epi64_epi8(a2, v_iso, 0));
            _mm512_mask_storeu_epi8(d3 + off, km, _mm512_gf2p8affine_epi64_epi8(a3, v_iso, 0));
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
                const __m512i v  = _mm512_gf2p8affine_epi64_epi8(_mm512_maskz_loadu_epi8(km, src_ptrs[c] + src_off + off), v_iso, 0);
                const __m512i vs = _mm512_shuffle_epi8(v, swap_adj);
                __m512i cd, cc;
                prep_gf16(cr[c], cd, cc);
                acc = _mm512_ternarylogic_epi64(acc, _mm512_gf2p8mul_epi8(v, cd), _mm512_gf2p8mul_epi8(vs, cc), 0x96);
            }
            _mm512_mask_storeu_epi8(dst + off, km, _mm512_gf2p8affine_epi64_epi8(acc, v_iso, 0));
        }
    }
}

#if defined(__GNUC__) || defined(__clang__)
__attribute__((noinline))
#endif
void avx512_gfni_r0_gf32_tile4(
    uint8_t* d0, uint8_t* d1, uint8_t* d2, uint8_t* d3,
    const uint8_t* const* src_ptrs, size_t src_off,
    const uint32_t* cr0, const uint32_t* cr1, const uint32_t* cr2, const uint32_t* cr3,
    const int (*pk)[4][4],
    uint32_t c_base, uint32_t blk_cols, size_t mult4_len) noexcept
{
    alignas(16) static constexpr uint8_t kR1[16] = {1,2,3,0, 5,6,7,4, 9,10,11,8, 13,14,15,12};
    alignas(16) static constexpr uint8_t kR2[16] = {2,3,0,1, 6,7,4,5, 10,11,8,9, 14,15,12,13};
    alignas(16) static constexpr uint8_t kR3[16] = {3,0,1,2, 7,4,5,6, 11,8,9,10, 15,12,13,14};
    const __m512i r1    = _mm512_broadcast_i32x4(_mm_load_si128(reinterpret_cast<const __m128i*>(kR1)));
    const __m512i r2    = _mm512_broadcast_i32x4(_mm_load_si128(reinterpret_cast<const __m128i*>(kR2)));
    const __m512i r3    = _mm512_broadcast_i32x4(_mm_load_si128(reinterpret_cast<const __m128i*>(kR3)));
    const __m512i v_iso = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_ISO_11D_11B));

    for (size_t off = 0u; off < mult4_len; off += 64u) {
        const size_t rem = mult4_len - off;
        const __mmask64 km = (rem >= 64u) ? ~0ULL : ((1ULL << rem) - 1ULL);
        __m512i a0 = (c_base == 0u) ? _mm512_setzero_si512() : _mm512_gf2p8affine_epi64_epi8(_mm512_maskz_loadu_epi8(km, d0 + off), v_iso, 0);
        __m512i a1 = (c_base == 0u) ? _mm512_setzero_si512() : _mm512_gf2p8affine_epi64_epi8(_mm512_maskz_loadu_epi8(km, d1 + off), v_iso, 0);
        __m512i a2 = (c_base == 0u) ? _mm512_setzero_si512() : _mm512_gf2p8affine_epi64_epi8(_mm512_maskz_loadu_epi8(km, d2 + off), v_iso, 0);
        __m512i a3 = (c_base == 0u) ? _mm512_setzero_si512() : _mm512_gf2p8affine_epi64_epi8(_mm512_maskz_loadu_epi8(km, d3 + off), v_iso, 0);
        for (uint32_t cb = 0u; cb < blk_cols; ++cb) {
            const uint32_t c  = c_base + cb;
            const uint32_t c0 = cr0[c], c1 = cr1[c], c2 = cr2[c], c3 = cr3[c];
            if ((c0 | c1 | c2 | c3) == 0u) continue;
            const __m512i v0 = _mm512_gf2p8affine_epi64_epi8(_mm512_maskz_loadu_epi8(km, src_ptrs[c] + src_off + off), v_iso, 0);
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
        _mm512_mask_storeu_epi8(d0 + off, km, _mm512_gf2p8affine_epi64_epi8(a0, v_iso, 0));
        _mm512_mask_storeu_epi8(d1 + off, km, _mm512_gf2p8affine_epi64_epi8(a1, v_iso, 0));
        _mm512_mask_storeu_epi8(d2 + off, km, _mm512_gf2p8affine_epi64_epi8(a2, v_iso, 0));
        _mm512_mask_storeu_epi8(d3 + off, km, _mm512_gf2p8affine_epi64_epi8(a3, v_iso, 0));
    }
}

#if defined(__GNUC__) || defined(__clang__)
__attribute__((noinline))
#endif
void avx512_gfni_r0_gf32_tile1(
    uint8_t* dst,
    const uint8_t* const* src_ptrs, size_t src_off,
    const uint32_t* cr,
    const int (*pk)[4][4],
    uint32_t c_base, uint32_t blk_cols, size_t mult4_len) noexcept
{
    alignas(16) static constexpr uint8_t kR1[16] = {1,2,3,0, 5,6,7,4, 9,10,11,8, 13,14,15,12};
    alignas(16) static constexpr uint8_t kR2[16] = {2,3,0,1, 6,7,4,5, 10,11,8,9, 14,15,12,13};
    alignas(16) static constexpr uint8_t kR3[16] = {3,0,1,2, 7,4,5,6, 11,8,9,10, 15,12,13,14};
    const __m512i r1    = _mm512_broadcast_i32x4(_mm_load_si128(reinterpret_cast<const __m128i*>(kR1)));
    const __m512i r2    = _mm512_broadcast_i32x4(_mm_load_si128(reinterpret_cast<const __m128i*>(kR2)));
    const __m512i r3    = _mm512_broadcast_i32x4(_mm_load_si128(reinterpret_cast<const __m128i*>(kR3)));
    const __m512i v_iso = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_ISO_11D_11B));

    for (size_t off = 0u; off < mult4_len; off += 64u) {
        const size_t rem = mult4_len - off;
        const __mmask64 km = (rem >= 64u) ? ~0ULL : ((1ULL << rem) - 1ULL);
        __m512i acc = (c_base == 0u) ? _mm512_setzero_si512() : _mm512_gf2p8affine_epi64_epi8(_mm512_maskz_loadu_epi8(km, dst + off), v_iso, 0);
        for (uint32_t cb = 0u; cb < blk_cols; ++cb) {
            const uint32_t c  = c_base + cb;
            const uint32_t cf = cr[c];
            if (cf == 0u) continue;
            const __m512i v0 = _mm512_gf2p8affine_epi64_epi8(_mm512_maskz_loadu_epi8(km, src_ptrs[c] + src_off + off), v_iso, 0);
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
        _mm512_mask_storeu_epi8(dst + off, km, _mm512_gf2p8affine_epi64_epi8(acc, v_iso, 0));
    }
}

// 4-row x 64B (1-ZMM = 4 accumulators + 3 shuffles + 1 iso + 4 src + 4 coeff = 16 <= 32 ZMMs, 0 spills!) GF(2^32) GEMM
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

    auto pack_coeff_words = [](uint32_t coeff, int out_w[4]) noexcept {
        if (coeff <= 1u) {
            out_w[0] = out_w[1] = out_w[2] = out_w[3] = 0;
            return;
        }
        uint8_t M[4][4];
        gf32_expand_byte_matrix(coeff, M);
        auto pack4_iso = [](uint8_t b0, uint8_t b1, uint8_t b2, uint8_t b3) noexcept -> int {
            return static_cast<int>(
                static_cast<uint32_t>(wh3_iso_11d_11b_byte(b0)) |
                (static_cast<uint32_t>(wh3_iso_11d_11b_byte(b1)) << 8) |
                (static_cast<uint32_t>(wh3_iso_11d_11b_byte(b2)) << 16) |
                (static_cast<uint32_t>(wh3_iso_11d_11b_byte(b3)) << 24));
        };
        out_w[0] = pack4_iso(M[0][0], M[1][1], M[2][2], M[3][3]);
        out_w[1] = pack4_iso(M[0][1], M[1][2], M[2][3], M[3][0]);
        out_w[2] = pack4_iso(M[0][2], M[1][3], M[2][0], M[3][1]);
        out_w[3] = pack4_iso(M[0][3], M[1][0], M[2][1], M[3][2]);
    };

    int pk[16][4][4];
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

        for (uint32_t c_base = 0u; c_base < n_cols; c_base += 16u) {
            const uint32_t blk_cols = (n_cols - c_base > 16u) ? 16u : (n_cols - c_base);
            for (uint32_t cb = 0u; cb < blk_cols; ++cb) {
                const uint32_t c = c_base + cb;
                pack_coeff_words(cr0[c], pk[cb][0]);
                pack_coeff_words(cr1[c], pk[cb][1]);
                pack_coeff_words(cr2[c], pk[cb][2]);
                pack_coeff_words(cr3[c], pk[cb][3]);
            }
            avx512_gfni_r0_gf32_tile4(d0, d1, d2, d3, src_ptrs, src_off, cr0, cr1, cr2, cr3, pk, c_base, blk_cols, mult4_len);
        }
    }
    for (; r < n_rows; ++r) {
        uint8_t* dst = dst_ptrs[r] + dst_off;
        const uint32_t* cr = coeffs_rxc + static_cast<size_t>(r) * n_cols;
        for (uint32_t c_base = 0u; c_base < n_cols; c_base += 16u) {
            const uint32_t blk_cols = (n_cols - c_base > 16u) ? 16u : (n_cols - c_base);
            for (uint32_t cb = 0u; cb < blk_cols; ++cb) {
                pack_coeff_words(cr[c_base + cb], pk[cb][0]);
            }
            avx512_gfni_r0_gf32_tile1(dst, src_ptrs, src_off, cr, pk, c_base, blk_cols, mult4_len);
        }
    }
}

// Hardware AVX-512+GFNI (`VGF2P8AFFINEINVQB` + `VGF2P8MULB` conjugated via self-inverse `WH3_GFNI_ISO_11D_11B`)
// merged e x K GF(2^8)/0x11D Cauchy matrix builder! Cuts O(e^2) setup from ~2.1 us -> ~0.3 us with 0 ZMM spills!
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

    // Pre-map x_rep, y_miss, y_surv into 0x11B domain via T = WH3_GFNI_ISO_11D_11B (T(0)=0, T(1)=1, F_2-linear!):
    for (uint32_t i = 0; i < e; ++i) {
        rep8[i]  = wh3_iso_11d_11b_byte(static_cast<uint8_t>(x_rep[i]));
        miss8[i] = wh3_iso_11d_11b_byte(static_cast<uint8_t>(y_miss[i]));
    }
    for (uint32_t s = 0; s < n_surv; ++s) {
        surv8[s] = wh3_iso_11d_11b_byte(static_cast<uint8_t>(y_surv[s]));
    }

    const __m512i v_iso = _mm512_set1_epi64(static_cast<long long>(WH3_GFNI_ISO_11D_11B));
    const __m512i kId8  = _mm512_set1_epi64(static_cast<long long>(0x0102040810204080ULL));

    // 1. Vectorized rank-1 Cauchy factors `xf8[0..e-1]` and `yf8[0..e-1]` in 0x11B domain
    {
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

    // 2. Vectorized `C_surv[e * n_surv]` in 0x11D via folded `VGF2P8AFFINEINVQB(u_11b, v_iso, 0)` (T(inv_11B(u)) == inv_11D!)
    const uint8_t* csurv_ptrs[256];
    {
        for (uint32_t i = 0; i < e; ++i) {
            uint8_t* srow = C_surv + static_cast<size_t>(i) * n_surv;
            csurv_ptrs[i] = srow;
            const __m512i v_xr = _mm512_set1_epi8(static_cast<char>(rep8[i]));
            for (uint32_t s = 0u; s < n_surv; s += 64u) {
                const uint32_t rem = n_surv - s;
                const __mmask64 km = (rem >= 64u) ? ~0ULL : ((1ULL << rem) - 1ULL);
                const __m512i vs   = _mm512_maskz_loadu_epi8(km, surv8 + s);
                const __m512i invs = _mm512_gf2p8affineinv_epi64_epi8(_mm512_xor_si512(v_xr, vs), v_iso, 0);
                _mm512_mask_storeu_epi8(srow + s, km, invs);
            }
        }
    }

    // 3. Vectorized `C_inv` (mapped back to 0x11D via v_iso) + `C_inv * C_surv` into `M_merged[e * K]`
    uint8_t* g_dst8[8];
    for (uint32_t j0 = 0u; j0 < e; j0 += 8u) {
        const uint32_t blk_r = (e - j0 > 8u) ? 8u : (e - j0);
        {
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
                    const __m512i cij  = _mm512_gf2p8affine_epi64_epi8(
                        _mm512_gf2p8mul_epi8(_mm512_gf2p8mul_epi8(inv, vxf), vyf), v_iso, 0);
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

inline __m512i avx512_gfni_gf24_red48_x8(__m512i vp, __m512i vm24) noexcept {
    const __m512i hi1 = _mm512_srli_epi64(vp, 24);
    const __m512i r1a = _mm512_ternarylogic_epi64(_mm512_and_si512(vp, vm24), hi1, _mm512_slli_epi64(hi1, 1), 0x96);
    const __m512i p1  = _mm512_ternarylogic_epi64(r1a, _mm512_slli_epi64(hi1, 3), _mm512_slli_epi64(hi1, 4), 0x96);
    const __m512i hi2 = _mm512_srli_epi64(p1, 24);
    const __m512i r2a = _mm512_ternarylogic_epi64(_mm512_and_si512(p1, vm24), hi2, _mm512_slli_epi64(hi2, 1), 0x96);
    return _mm512_ternarylogic_epi64(r2a, _mm512_slli_epi64(hi2, 3), _mm512_slli_epi64(hi2, 4), 0x96);
}

// Hardware VPCLMULQDQ 8-lane GF(2^24)* cube sketch hash (4 single-uop vpclmulqdq instructions vs 18 vpmullq!):
#if defined(__GNUC__) || defined(__clang__)
__attribute__((noinline))
#endif
__m512i avx512_gfni_cube8_sketch48_x8(uint32_t col_base, uint64_t sketch_key, uint32_t f0_val) noexcept {
    const __m512i vm12 = _mm512_set1_epi64(0xFFFLL);
    const __m512i vm24 = _mm512_set1_epi64(0xFFFFFFLL);
    const __m512i vc1  = _mm512_set1_epi64(static_cast<long long>(0x9E3779B97F4A7C15ULL));
    const __m512i vc2  = _mm512_set1_epi64(static_cast<long long>(0xBF58476D1CE4E5B9ULL));
    const __m512i vx24 = _mm512_and_si512(
        _mm512_add_epi64(_mm512_set1_epi64(static_cast<long long>(col_base)), _mm512_setr_epi64(1, 2, 3, 4, 5, 6, 7, 8)),
        vm24);

    __m512i vl = _mm512_and_si512(vx24, vm12);
    __m512i vr = _mm512_and_si512(_mm512_srli_epi64(vx24, 12), vm12);
    __m512i vad = vc1;
    uint64_t kr = sketch_key;
    for (int rnd = 0; rnd < 4; ++rnd) {
        __m512i vz = _mm512_add_epi64(_mm512_xor_si512(vr, _mm512_set1_epi64(static_cast<long long>(kr))), vad);
        vz = _mm512_mullo_epi64(_mm512_xor_si512(vz, _mm512_srli_epi64(vz, 30)), vc2);
        const __m512i nr = _mm512_xor_si512(vl, _mm512_and_si512(_mm512_srli_epi64(vz, 32), vm12));
        vl  = vr;
        vr  = nr;
        kr >>= 13;
        vad = _mm512_add_epi64(vad, vc1);
    }
    __m512i vv = _mm512_or_si512(vl, _mm512_slli_epi64(vr, 12));
    const __mmask8 zmask = _mm512_cmpeq_epi64_mask(vv, _mm512_setzero_si512());
    if (zmask != 0u) {
        vv = _mm512_mask_mov_epi64(vv, zmask, _mm512_set1_epi64(static_cast<long long>(f0_val)));
    }

    const __m512i p2 = _mm512_unpacklo_epi64(
        _mm512_clmulepi64_epi128(vv, vv, 0x00),
        _mm512_clmulepi64_epi128(vv, vv, 0x11));
    const __m512i vv2 = avx512_gfni_gf24_red48_x8(p2, vm24);

    const __m512i p3 = _mm512_unpacklo_epi64(
        _mm512_clmulepi64_epi128(vv2, vv, 0x00),
        _mm512_clmulepi64_epi128(vv2, vv, 0x11));
    const __m512i vv3 = avx512_gfni_gf24_red48_x8(p3, vm24);
    return _mm512_or_si512(vv, _mm512_slli_epi64(vv3, 24));
}

void avx512_gfni_accum_sketch8_tags(
    uint64_t* bkt_tag,
    uint64_t* bkt_free,
    const uint64_t* total_tag,
    const uint64_t* total_free,
    uint32_t c_beg,
    uint32_t c_end,
    uint64_t sketch_key,
    bool has_free) noexcept
{
    const uint32_t f0_val = wh3_feistel24(0u, sketch_key);
    uint32_t c = c_beg;
    for (; c + 8u <= c_end; c += 8u) {
        const __m512i vh = avx512_gfni_cube8_sketch48_x8(c, sketch_key, f0_val);
        const __m128i x0 = _mm512_castsi512_si128(vh);
        const __m128i x1 = _mm512_extracti32x4_epi32(vh, 1);
        const __m128i x2 = _mm512_extracti32x4_epi32(vh, 2);
        const __m128i x3 = _mm512_extracti32x4_epi32(vh, 3);
        const uint64_t h0 = static_cast<uint64_t>(_mm_cvtsi128_si64(x0));
        const uint64_t h1 = static_cast<uint64_t>(_mm_extract_epi64(x0, 1));
        const uint64_t h2 = static_cast<uint64_t>(_mm_cvtsi128_si64(x1));
        const uint64_t h3 = static_cast<uint64_t>(_mm_extract_epi64(x1, 1));
        const uint64_t h4 = static_cast<uint64_t>(_mm_cvtsi128_si64(x2));
        const uint64_t h5 = static_cast<uint64_t>(_mm_extract_epi64(x2, 1));
        const uint64_t h6 = static_cast<uint64_t>(_mm_cvtsi128_si64(x3));
        const uint64_t h7 = static_cast<uint64_t>(_mm_extract_epi64(x3, 1));
        if (!has_free) {
            auto scatter_tag = [&](uint32_t d, uint64_t h48) noexcept {
                const uint64_t tg = total_tag[c + d];
                if (tg == 0ULL) return;
                bkt_tag[  0u + static_cast<uint32_t>((h48 >>  0) & 63ULL)] ^= tg;
                bkt_tag[ 64u + static_cast<uint32_t>((h48 >>  6) & 63ULL)] ^= tg;
                bkt_tag[128u + static_cast<uint32_t>((h48 >> 12) & 63ULL)] ^= tg;
                bkt_tag[192u + static_cast<uint32_t>((h48 >> 18) & 63ULL)] ^= tg;
                bkt_tag[256u + static_cast<uint32_t>((h48 >> 24) & 63ULL)] ^= tg;
                bkt_tag[320u + static_cast<uint32_t>((h48 >> 30) & 63ULL)] ^= tg;
                bkt_tag[384u + static_cast<uint32_t>((h48 >> 36) & 63ULL)] ^= tg;
                bkt_tag[448u + static_cast<uint32_t>((h48 >> 42) & 63ULL)] ^= tg;
            };
            scatter_tag(0u, h0); scatter_tag(1u, h1); scatter_tag(2u, h2); scatter_tag(3u, h3);
            scatter_tag(4u, h4); scatter_tag(5u, h5); scatter_tag(6u, h6); scatter_tag(7u, h7);
        } else {
            auto scatter_both = [&](uint32_t d, uint64_t h48) noexcept {
                const uint64_t tg = total_tag[c + d];
                const uint64_t fr = total_free[c + d];
                if ((tg | fr) == 0ULL) return;
                for (uint32_t bk = 0u; bk < 8u; ++bk) {
                    const uint32_t idx = bk * 64u + static_cast<uint32_t>((h48 >> (6u * bk)) & 63ULL);
                    bkt_tag[idx]  ^= tg;
                    bkt_free[idx] ^= fr;
                }
            };
            scatter_both(0u, h0); scatter_both(1u, h1); scatter_both(2u, h2); scatter_both(3u, h3);
            scatter_both(4u, h4); scatter_both(5u, h5); scatter_both(6u, h6); scatter_both(7u, h7);
        }
    }
    if (c < c_end) {
        wh3_scalar_accum_sketch8_tags(bkt_tag, bkt_free, total_tag, total_free, c, c_end, sketch_key, has_free);
    }
}

#if defined(__GNUC__) || defined(__clang__)
__attribute__((always_inline))
#endif
inline void avx512_gfni_scatter_sk32(uint8_t* strip_buckets, size_t bkt_stride, const uint8_t* sp, uint64_t h48) noexcept {
    const __m256i vs = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sp));
    #define WH3_GFNI_SK32(bk) do { \
        uint8_t* bp = strip_buckets + static_cast<size_t>((bk) * 64u + static_cast<uint32_t>((h48 >> (6u * (bk))) & 63ULL)) * bkt_stride; \
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(bp), _mm256_xor_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(bp)), vs)); \
    } while (0)
    WH3_GFNI_SK32(0); WH3_GFNI_SK32(1); WH3_GFNI_SK32(2); WH3_GFNI_SK32(3);
    WH3_GFNI_SK32(4); WH3_GFNI_SK32(5); WH3_GFNI_SK32(6); WH3_GFNI_SK32(7);
    #undef WH3_GFNI_SK32
}

#if defined(__GNUC__) || defined(__clang__)
__attribute__((always_inline))
#endif
inline void avx512_gfni_scatter_sk64(uint8_t* strip_buckets, size_t bkt_stride, const uint8_t* sp, uint64_t h48) noexcept {
    const __m512i vs = _mm512_loadu_si512(sp);
    #define WH3_GFNI_SK64(bk) do { \
        uint8_t* bp = strip_buckets + static_cast<size_t>((bk) * 64u + static_cast<uint32_t>((h48 >> (6u * (bk))) & 63ULL)) * bkt_stride; \
        _mm512_storeu_si512(bp, _mm512_xor_si512(_mm512_loadu_si512(bp), vs)); \
    } while (0)
    WH3_GFNI_SK64(0); WH3_GFNI_SK64(1); WH3_GFNI_SK64(2); WH3_GFNI_SK64(3);
    WH3_GFNI_SK64(4); WH3_GFNI_SK64(5); WH3_GFNI_SK64(6); WH3_GFNI_SK64(7);
    #undef WH3_GFNI_SK64
}

#if defined(__GNUC__) || defined(__clang__)
__attribute__((always_inline))
#endif
inline void avx512_gfni_scatter_sk256(uint8_t* strip_buckets, size_t bkt_stride, const uint8_t* sp, uint64_t h48) noexcept {
    const __m512i v0 = _mm512_loadu_si512(sp +   0), v1 = _mm512_loadu_si512(sp +  64);
    const __m512i v2 = _mm512_loadu_si512(sp + 128), v3 = _mm512_loadu_si512(sp + 192);
    for (uint32_t bk = 0u; bk < 8u; ++bk) {
        uint8_t* bp = strip_buckets + static_cast<size_t>(bk * 64u + static_cast<uint32_t>((h48 >> (6u * bk)) & 63ULL)) * bkt_stride;
        _mm512_storeu_si512(bp +   0, _mm512_xor_si512(_mm512_loadu_si512(bp +   0), v0));
        _mm512_storeu_si512(bp +  64, _mm512_xor_si512(_mm512_loadu_si512(bp +  64), v1));
        _mm512_storeu_si512(bp + 128, _mm512_xor_si512(_mm512_loadu_si512(bp + 128), v2));
        _mm512_storeu_si512(bp + 192, _mm512_xor_si512(_mm512_loadu_si512(bp + 192), v3));
    }
}

void avx512_gfni_accum_sketch8_strip(
    uint8_t* strip_buckets,
    size_t bkt_stride,
    const uint8_t* col_base,
    size_t col_stride,
    uint32_t c_beg,
    uint32_t c_end,
    uint64_t sketch_key,
    size_t strip_len) noexcept
{
    if (strip_len == 256u || strip_len == 128u) {
        const uint32_t f0_val = wh3_feistel24(0u, sketch_key);
        uint64_t h_tile[64];
        uint32_t c = c_beg;
        while (c + 8u <= c_end) {
            uint32_t tn = c_end - c;
            if (tn > 64u) tn = 64u;
            tn &= ~7u;
            for (uint32_t i = 0u; i < tn; i += 8u) {
                const __m512i vh = avx512_gfni_cube8_sketch48_x8(c + i, sketch_key, f0_val);
                _mm512_storeu_si512(h_tile + i, vh);
            }
            for (size_t sub = 0u; sub < strip_len; sub += 64u) {
                uint8_t* bkt_sub = strip_buckets + sub;
                for (uint32_t i = 0u; i < tn; ++i) {
                    avx512_gfni_scatter_sk64(bkt_sub, bkt_stride, col_base + static_cast<size_t>(c + i) * col_stride + sub, h_tile[i]);
                }
            }
            c += tn;
        }
        if (c < c_end) {
            wh3_avx512_accum_sketch8_strip(strip_buckets, bkt_stride, col_base, col_stride, c, c_end, sketch_key, strip_len);
        }
        return;
    }
    if (strip_len == 32u) {
        const uint32_t f0_val = wh3_feistel24(0u, sketch_key);
        uint32_t c = c_beg;
        for (; c + 8u <= c_end; c += 8u) {
            if (c + 24u < c_end) {
                _mm_prefetch(reinterpret_cast<const char*>(col_base + static_cast<size_t>(c + 24u) * col_stride), _MM_HINT_T0);
            }
            const __m512i vh = avx512_gfni_cube8_sketch48_x8(c, sketch_key, f0_val);
            const __m128i x0 = _mm512_castsi512_si128(vh);
            const __m128i x1 = _mm512_extracti32x4_epi32(vh, 1);
            const __m128i x2 = _mm512_extracti32x4_epi32(vh, 2);
            const __m128i x3 = _mm512_extracti32x4_epi32(vh, 3);
            avx512_gfni_scatter_sk32(strip_buckets, bkt_stride, col_base + static_cast<size_t>(c + 0u) * col_stride, static_cast<uint64_t>(_mm_cvtsi128_si64(x0)));
            avx512_gfni_scatter_sk32(strip_buckets, bkt_stride, col_base + static_cast<size_t>(c + 1u) * col_stride, static_cast<uint64_t>(_mm_extract_epi64(x0, 1)));
            avx512_gfni_scatter_sk32(strip_buckets, bkt_stride, col_base + static_cast<size_t>(c + 2u) * col_stride, static_cast<uint64_t>(_mm_cvtsi128_si64(x1)));
            avx512_gfni_scatter_sk32(strip_buckets, bkt_stride, col_base + static_cast<size_t>(c + 3u) * col_stride, static_cast<uint64_t>(_mm_extract_epi64(x1, 1)));
            avx512_gfni_scatter_sk32(strip_buckets, bkt_stride, col_base + static_cast<size_t>(c + 4u) * col_stride, static_cast<uint64_t>(_mm_cvtsi128_si64(x2)));
            avx512_gfni_scatter_sk32(strip_buckets, bkt_stride, col_base + static_cast<size_t>(c + 5u) * col_stride, static_cast<uint64_t>(_mm_extract_epi64(x2, 1)));
            avx512_gfni_scatter_sk32(strip_buckets, bkt_stride, col_base + static_cast<size_t>(c + 6u) * col_stride, static_cast<uint64_t>(_mm_cvtsi128_si64(x3)));
            avx512_gfni_scatter_sk32(strip_buckets, bkt_stride, col_base + static_cast<size_t>(c + 7u) * col_stride, static_cast<uint64_t>(_mm_extract_epi64(x3, 1)));
        }
        if (c < c_end) {
            wh3_avx512_accum_sketch8_strip(strip_buckets, bkt_stride, col_base, col_stride, c, c_end, sketch_key, strip_len);
        }
        return;
    }
    if (strip_len != 64u) {
        wh3_avx512_accum_sketch8_strip(strip_buckets, bkt_stride, col_base, col_stride, c_beg, c_end, sketch_key, strip_len);
        return;
    }
    const uint32_t f0_val = wh3_feistel24(0u, sketch_key);
    uint32_t c = c_beg;
    for (; c + 8u <= c_end; c += 8u) {
        if (c + 24u < c_end) {
            _mm_prefetch(reinterpret_cast<const char*>(col_base + static_cast<size_t>(c + 24u) * col_stride), _MM_HINT_T0);
        }
        const __m512i vh = avx512_gfni_cube8_sketch48_x8(c, sketch_key, f0_val);
        const __m128i x0 = _mm512_castsi512_si128(vh);
        const __m128i x1 = _mm512_extracti32x4_epi32(vh, 1);
        const __m128i x2 = _mm512_extracti32x4_epi32(vh, 2);
        const __m128i x3 = _mm512_extracti32x4_epi32(vh, 3);
        const uint64_t h0 = static_cast<uint64_t>(_mm_cvtsi128_si64(x0)), h1 = static_cast<uint64_t>(_mm_extract_epi64(x0, 1));
        const uint64_t h2 = static_cast<uint64_t>(_mm_cvtsi128_si64(x1)), h3 = static_cast<uint64_t>(_mm_extract_epi64(x1, 1));
        const uint64_t h4 = static_cast<uint64_t>(_mm_cvtsi128_si64(x2)), h5 = static_cast<uint64_t>(_mm_extract_epi64(x2, 1));
        const uint64_t h6 = static_cast<uint64_t>(_mm_cvtsi128_si64(x3)), h7 = static_cast<uint64_t>(_mm_extract_epi64(x3, 1));
        if (strip_len == 64u) {
            avx512_gfni_scatter_sk64(strip_buckets, bkt_stride, col_base + static_cast<size_t>(c + 0u) * col_stride, h0);
            avx512_gfni_scatter_sk64(strip_buckets, bkt_stride, col_base + static_cast<size_t>(c + 1u) * col_stride, h1);
            avx512_gfni_scatter_sk64(strip_buckets, bkt_stride, col_base + static_cast<size_t>(c + 2u) * col_stride, h2);
            avx512_gfni_scatter_sk64(strip_buckets, bkt_stride, col_base + static_cast<size_t>(c + 3u) * col_stride, h3);
            avx512_gfni_scatter_sk64(strip_buckets, bkt_stride, col_base + static_cast<size_t>(c + 4u) * col_stride, h4);
            avx512_gfni_scatter_sk64(strip_buckets, bkt_stride, col_base + static_cast<size_t>(c + 5u) * col_stride, h5);
            avx512_gfni_scatter_sk64(strip_buckets, bkt_stride, col_base + static_cast<size_t>(c + 6u) * col_stride, h6);
            avx512_gfni_scatter_sk64(strip_buckets, bkt_stride, col_base + static_cast<size_t>(c + 7u) * col_stride, h7);
        } else {
            avx512_gfni_scatter_sk256(strip_buckets, bkt_stride, col_base + static_cast<size_t>(c + 0u) * col_stride, h0);
            avx512_gfni_scatter_sk256(strip_buckets, bkt_stride, col_base + static_cast<size_t>(c + 1u) * col_stride, h1);
            avx512_gfni_scatter_sk256(strip_buckets, bkt_stride, col_base + static_cast<size_t>(c + 2u) * col_stride, h2);
            avx512_gfni_scatter_sk256(strip_buckets, bkt_stride, col_base + static_cast<size_t>(c + 3u) * col_stride, h3);
            avx512_gfni_scatter_sk256(strip_buckets, bkt_stride, col_base + static_cast<size_t>(c + 4u) * col_stride, h4);
            avx512_gfni_scatter_sk256(strip_buckets, bkt_stride, col_base + static_cast<size_t>(c + 5u) * col_stride, h5);
            avx512_gfni_scatter_sk256(strip_buckets, bkt_stride, col_base + static_cast<size_t>(c + 6u) * col_stride, h6);
            avx512_gfni_scatter_sk256(strip_buckets, bkt_stride, col_base + static_cast<size_t>(c + 7u) * col_stride, h7);
        }
    }
    if (c < c_end) {
        wh3_avx512_accum_sketch8_strip(strip_buckets, bkt_stride, col_base, col_stride, c, c_end, sketch_key, strip_len);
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
    avx512_gfni_accum_sketch8_tags,
    wh3_avx512_propagate_peel_64b_u16,
    wh3_avx512_propagate_peel_64b_u32,
    wh3_avx512_exec_peel_stage2_u16,
    wh3_avx512_exec_peel_stage2_u32,
    wh3_avx512_exec_res_rhs_u16,
    wh3_avx512_exec_res_rhs_u32,
    avx512_gfni_accum_sketch8_strip,
    wh3_avx512_finalize_enc_cols,
    wh3_avx512_finalize_dec_out_u16,
    wh3_avx512_finalize_dec_out_u32,
    wh3_avx512_exec_peel_homog_u16,
    wh3_avx512_exec_peel_homog_u32,
    wh3_avx512_exec_m4ri_targets
};

} // namespace

const Wh3KernelTable& wh3_kernels_avx512_gfni() noexcept {
    return kAvx512GfniTable;
}

} // namespace wirehair_v3
