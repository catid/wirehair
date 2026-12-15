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
    avx512_gfni_r0_gf32_mul_add
};

} // namespace

const Wh3KernelTable& wh3_kernels_avx512_gfni() noexcept {
    return kAvx512GfniTable;
}

} // namespace wirehair_v3
