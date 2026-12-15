#include "../wh3_kernels.hpp"
#include <immintrin.h>
#include <cstring>

namespace wirehair_v3 {
namespace {

inline __m256i vpclmul256_gf64(__m256i v, __m256i v_coeff, __m256i v_poly) noexcept {
    const __m256i p_ev  = _mm256_clmulepi64_epi128(v, v_coeff, 0x00);
    const __m256i r1_ev = _mm256_clmulepi64_epi128(p_ev, v_poly, 0x01);
    const __m256i r2_ev = _mm256_clmulepi64_epi128(r1_ev, v_poly, 0x01);
    const __m256i ev    = _mm256_xor_si256(_mm256_xor_si256(p_ev, r1_ev), r2_ev);

    const __m256i p_od  = _mm256_clmulepi64_epi128(v, v_coeff, 0x11);
    const __m256i r1_od = _mm256_clmulepi64_epi128(p_od, v_poly, 0x01);
    const __m256i r2_od = _mm256_clmulepi64_epi128(r1_od, v_poly, 0x01);
    const __m256i od_hi = _mm256_bslli_epi128(_mm256_xor_si256(_mm256_xor_si256(p_od, r1_od), r2_od), 8);

    return _mm256_blend_epi32(ev, od_hi, 0xCC);
}

void avx2_gfni_gf64_matvec_lanes(
    uint8_t* out_strips,
    const uint64_t* M_fxh,
    const uint8_t* rhs_strips,
    uint32_t f_rows,
    uint32_t h_cols,
    size_t lane_stride,
    size_t num_u64_lanes) noexcept
{
    const auto& base = wh3_kernels_avx2();
    const __m256i v_poly = _mm256_set1_epi64x(static_cast<long long>(WH3_GF64_POLY));
    for (uint32_t r = 0; r < f_rows; ++r) {
        uint8_t* dst = out_strips + static_cast<size_t>(r) * lane_stride;
        std::memset(dst, 0, num_u64_lanes * 8u);
        const uint64_t* mrow = M_fxh + static_cast<size_t>(r) * h_cols;
        for (uint32_t c = 0; c < h_cols; ++c) {
            const uint64_t coeff = mrow[c];
            if (coeff == 0ULL) continue;
            const uint8_t* src = rhs_strips + static_cast<size_t>(c) * lane_stride;
            if (coeff == 1ULL) {
                base.xor_buf(dst, src, num_u64_lanes * 8u);
                continue;
            }
            const __m256i vc = _mm256_set1_epi64x(static_cast<long long>(coeff));
            size_t ln = 0;
            for (; ln + 4 <= num_u64_lanes; ln += 4) {
                const __m256i sv = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(src + ln * 8u));
                const __m256i dv = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst + ln * 8u));
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + ln * 8u),
                    _mm256_xor_si256(dv, vpclmul256_gf64(sv, vc, v_poly)));
            }
            for (; ln < num_u64_lanes; ++ln) {
                uint64_t sv = 0, dv = 0;
                std::memcpy(&sv, src + ln * 8u, 8);
                if (sv != 0ULL) {
                    std::memcpy(&dv, dst + ln * 8u, 8);
                    dv ^= gf64_mul_ref(coeff, sv);
                    std::memcpy(dst + ln * 8u, &dv, 8);
                }
            }
        }
    }
}

void avx2_gfni_r0_gf8_mul_add(uint8_t* dst, const uint8_t* src, uint8_t coeff, size_t len) noexcept {
    if (coeff == 0u) return;
    if (coeff == 1u) { wh3_kernels_avx2().xor_buf(dst, src, len); return; }
    const __m256i vc = _mm256_set1_epi8(static_cast<char>(coeff));
    size_t i = 0;
    for (; i + 32 <= len; i += 32) {
        const __m256i v = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(src + i));
        const __m256i d = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst + i));
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i),
            _mm256_xor_si256(d, _mm256_gf2p8mul_epi8(v, vc)));
    }
    for (; i < len; ++i) dst[i] ^= gf8_mul_ref(coeff, src[i]);
}

void avx2_gfni_r0_gf16_mul_add(uint8_t* dst, const uint8_t* src, uint16_t coeff, size_t even_len) noexcept {
    if (coeff == 0u) return;
    if (coeff == 1u) { wh3_kernels_avx2().xor_buf(dst, src, even_len); return; }
    const uint8_t a  = static_cast<uint8_t>(coeff & 0xFFu);
    const uint8_t b  = static_cast<uint8_t>((coeff >> 8) & 0xFFu);
    const uint8_t kb = gf8_mul_ref(WH3_GF16_KAPPA, b);
    const uint8_t ab = static_cast<uint8_t>(a ^ b);
    const uint16_t w_diag  = static_cast<uint16_t>(a)  | (static_cast<uint16_t>(ab) << 8);
    const uint16_t w_cross = static_cast<uint16_t>(kb) | (static_cast<uint16_t>(b)  << 8);
    const __m256i c_diag  = _mm256_set1_epi16(static_cast<short>(w_diag));
    const __m256i c_cross = _mm256_set1_epi16(static_cast<short>(w_cross));
    const __m256i swap_adj = _mm256_setr_epi8(
        1, 0, 3, 2, 5, 4, 7, 6, 9, 8, 11, 10, 13, 12, 15, 14,
        1, 0, 3, 2, 5, 4, 7, 6, 9, 8, 11, 10, 13, 12, 15, 14);
    size_t i = 0;
    for (; i + 32 <= even_len; i += 32) {
        const __m256i v  = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(src + i));
        const __m256i vs = _mm256_shuffle_epi8(v, swap_adj);
        const __m256i p  = _mm256_xor_si256(_mm256_gf2p8mul_epi8(v, c_diag),
                                            _mm256_gf2p8mul_epi8(vs, c_cross));
        const __m256i d  = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst + i));
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i), _mm256_xor_si256(d, p));
    }
    if (i < even_len) {
        wh3_kernels_scalar().r0_gf16_mul_add(dst + i, src + i, coeff, even_len - i);
    }
}

void avx2_gfni_r0_gf32_mul_add(uint8_t* dst, const uint8_t* src, uint32_t coeff, size_t mult4_len) noexcept {
    if (coeff == 0u) return;
    if (coeff == 1u) { wh3_kernels_avx2().xor_buf(dst, src, mult4_len); return; }
    uint8_t M[4][4];
    gf32_expand_byte_matrix(coeff, M);
    auto pack4 = [](uint8_t b0, uint8_t b1, uint8_t b2, uint8_t b3) -> int {
        return static_cast<int>(
            static_cast<uint32_t>(b0) |
            (static_cast<uint32_t>(b1) << 8) |
            (static_cast<uint32_t>(b2) << 16) |
            (static_cast<uint32_t>(b3) << 24));
    };
    const __m256i k0 = _mm256_set1_epi32(pack4(M[0][0], M[1][1], M[2][2], M[3][3]));
    const __m256i k1 = _mm256_set1_epi32(pack4(M[0][1], M[1][2], M[2][3], M[3][0]));
    const __m256i k2 = _mm256_set1_epi32(pack4(M[0][2], M[1][3], M[2][0], M[3][1]));
    const __m256i k3 = _mm256_set1_epi32(pack4(M[0][3], M[1][0], M[2][1], M[3][2]));
    const __m256i r1 = _mm256_setr_epi8(1,2,3,0, 5,6,7,4, 9,10,11,8, 13,14,15,12, 1,2,3,0, 5,6,7,4, 9,10,11,8, 13,14,15,12);
    const __m256i r2 = _mm256_setr_epi8(2,3,0,1, 6,7,4,5, 10,11,8,9, 14,15,12,13, 2,3,0,1, 6,7,4,5, 10,11,8,9, 14,15,12,13);
    const __m256i r3 = _mm256_setr_epi8(3,0,1,2, 7,4,5,6, 11,8,9,10, 15,12,13,14, 3,0,1,2, 7,4,5,6, 11,8,9,10, 15,12,13,14);

    size_t i = 0;
    for (; i + 32 <= mult4_len; i += 32) {
        const __m256i v0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(src + i));
        const __m256i v1 = _mm256_shuffle_epi8(v0, r1);
        const __m256i v2 = _mm256_shuffle_epi8(v0, r2);
        const __m256i v3 = _mm256_shuffle_epi8(v0, r3);
        const __m256i p01 = _mm256_xor_si256(_mm256_gf2p8mul_epi8(v0, k0), _mm256_gf2p8mul_epi8(v1, k1));
        const __m256i p23 = _mm256_xor_si256(_mm256_gf2p8mul_epi8(v2, k2), _mm256_gf2p8mul_epi8(v3, k3));
        const __m256i d   = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst + i));
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i), _mm256_xor_si256(d, _mm256_xor_si256(p01, p23)));
    }
    if (i < mult4_len) {
        wh3_kernels_scalar().r0_gf32_mul_add(dst + i, src + i, coeff, mult4_len - i);
    }
}

} // namespace

const Wh3KernelTable& wh3_kernels_avx2_gfni() noexcept {
    static const Wh3KernelTable tbl = []() {
        Wh3KernelTable t = wh3_kernels_avx2();
        t.name                = "AVX2_GFNI";
        t.isa_id              = WirehairV3Isa_AVX2_GFNI;
        t.gf64_matvec_lanes   = avx2_gfni_gf64_matvec_lanes;
        t.r0_gf8_mul_add      = avx2_gfni_r0_gf8_mul_add;
        t.r0_gf16_mul_add     = avx2_gfni_r0_gf16_mul_add;
        t.r0_gf32_mul_add     = avx2_gfni_r0_gf32_mul_add;
        return t;
    }();
    return tbl;
}

} // namespace wirehair_v3
