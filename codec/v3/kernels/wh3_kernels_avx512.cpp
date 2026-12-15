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

void avx512_xor_buf(uint8_t* dst, const uint8_t* src, size_t len) noexcept {
    size_t i = 0;
    for (; i + 256 <= len; i += 256) {
        _mm512_storeu_si512(dst + i +   0, _mm512_xor_si512(_mm512_loadu_si512(dst + i +   0), _mm512_loadu_si512(src + i +   0)));
        _mm512_storeu_si512(dst + i +  64, _mm512_xor_si512(_mm512_loadu_si512(dst + i +  64), _mm512_loadu_si512(src + i +  64)));
        _mm512_storeu_si512(dst + i + 128, _mm512_xor_si512(_mm512_loadu_si512(dst + i + 128), _mm512_loadu_si512(src + i + 128)));
        _mm512_storeu_si512(dst + i + 192, _mm512_xor_si512(_mm512_loadu_si512(dst + i + 192), _mm512_loadu_si512(src + i + 192)));
    }
    for (; i + 64 <= len; i += 64) {
        _mm512_storeu_si512(dst + i, _mm512_xor_si512(_mm512_loadu_si512(dst + i), _mm512_loadu_si512(src + i)));
    }
    if (i < len) {
        const __mmask64 m = (1ULL << (len - i)) - 1ULL;
        const __m512i d = _mm512_maskz_loadu_epi8(m, dst + i);
        const __m512i s = _mm512_maskz_loadu_epi8(m, src + i);
        _mm512_mask_storeu_epi8(dst + i, m, _mm512_xor_si512(d, s));
    }
}

void avx512_xor_assign_multi(uint8_t* dst, const uint8_t* const* srcs, uint32_t count, size_t len) noexcept {
    if (count == 0u) { std::memset(dst, 0, len); return; }
    if (count == 1u) { std::memcpy(dst, srcs[0], len); return; }
    if (count == 5u) {
        const uint8_t* s0 = srcs[0]; const uint8_t* s1 = srcs[1];
        const uint8_t* s2 = srcs[2]; const uint8_t* s3 = srcs[3];
        const uint8_t* s4 = srcs[4];
        size_t i = 0;
        for (; i + 64 <= len; i += 64) {
            // Fuses 5-span XOR into 2 vpternlogq ops!
            __m512i t = _mm512_ternarylogic_epi64(
                _mm512_loadu_si512(s0 + i),
                _mm512_loadu_si512(s1 + i),
                _mm512_loadu_si512(s2 + i), 0x96);
            t = _mm512_ternarylogic_epi64(
                t,
                _mm512_loadu_si512(s3 + i),
                _mm512_loadu_si512(s4 + i), 0x96);
            _mm512_storeu_si512(dst + i, t);
        }
        if (i < len) {
            const __mmask64 m = (1ULL << (len - i)) - 1ULL;
            __m512i t = _mm512_ternarylogic_epi64(
                _mm512_maskz_loadu_epi8(m, s0 + i),
                _mm512_maskz_loadu_epi8(m, s1 + i),
                _mm512_maskz_loadu_epi8(m, s2 + i), 0x96);
            t = _mm512_ternarylogic_epi64(
                t,
                _mm512_maskz_loadu_epi8(m, s3 + i),
                _mm512_maskz_loadu_epi8(m, s4 + i), 0x96);
            _mm512_mask_storeu_epi8(dst + i, m, t);
        }
        return;
    }
    if (count == 3u) {
        size_t i = 0;
        for (; i + 64 <= len; i += 64) {
            _mm512_storeu_si512(dst + i, _mm512_ternarylogic_epi64(
                _mm512_loadu_si512(srcs[0] + i),
                _mm512_loadu_si512(srcs[1] + i),
                _mm512_loadu_si512(srcs[2] + i), 0x96));
        }
        if (i < len) {
            const __mmask64 m = (1ULL << (len - i)) - 1ULL;
            _mm512_mask_storeu_epi8(dst + i, m, _mm512_ternarylogic_epi64(
                _mm512_maskz_loadu_epi8(m, srcs[0] + i),
                _mm512_maskz_loadu_epi8(m, srcs[1] + i),
                _mm512_maskz_loadu_epi8(m, srcs[2] + i), 0x96));
        }
        return;
    }
    std::memcpy(dst, srcs[0], len);
    uint32_t k = 1u;
    for (; k + 1u < count; k += 2u) {
        const uint8_t* sa = srcs[k];
        const uint8_t* sb = srcs[k + 1u];
        size_t i = 0;
        for (; i + 64 <= len; i += 64) {
            _mm512_storeu_si512(dst + i, _mm512_ternarylogic_epi64(
                _mm512_loadu_si512(dst + i),
                _mm512_loadu_si512(sa + i),
                _mm512_loadu_si512(sb + i), 0x96));
        }
        if (i < len) {
            const __mmask64 m = (1ULL << (len - i)) - 1ULL;
            _mm512_mask_storeu_epi8(dst + i, m, _mm512_ternarylogic_epi64(
                _mm512_maskz_loadu_epi8(m, dst + i),
                _mm512_maskz_loadu_epi8(m, sa + i),
                _mm512_maskz_loadu_epi8(m, sb + i), 0x96));
        }
    }
    if (k < count) avx512_xor_buf(dst, srcs[k], len);
}

void avx512_xor_accum_multi(uint8_t* dst, const uint8_t* const* srcs, uint32_t count, size_t len) noexcept {
    uint32_t k = 0u;
    for (; k + 1u < count; k += 2u) {
        const uint8_t* sa = srcs[k];
        const uint8_t* sb = srcs[k + 1u];
        size_t i = 0;
        for (; i + 64 <= len; i += 64) {
            _mm512_storeu_si512(dst + i, _mm512_ternarylogic_epi64(
                _mm512_loadu_si512(dst + i),
                _mm512_loadu_si512(sa + i),
                _mm512_loadu_si512(sb + i), 0x96));
        }
        if (i < len) {
            const __mmask64 m = (1ULL << (len - i)) - 1ULL;
            _mm512_mask_storeu_epi8(dst + i, m, _mm512_ternarylogic_epi64(
                _mm512_maskz_loadu_epi8(m, dst + i),
                _mm512_maskz_loadu_epi8(m, sa + i),
                _mm512_maskz_loadu_epi8(m, sb + i), 0x96));
        }
    }
    if (k < count) avx512_xor_buf(dst, srcs[k], len);
}

void avx512_build_tag64_table(uint8_t* table_8x256, const uint8_t* aux64, size_t strip_stride, size_t strip_len) noexcept {
    for (uint32_t b = 0; b < 8u; ++b) {
        uint8_t* bank = table_8x256 + static_cast<size_t>(b) * 256u * strip_stride;
        std::memset(bank, 0, strip_len);
        for (uint32_t bit = 0; bit < 8u; ++bit) {
            const uint8_t* src = aux64 + static_cast<size_t>(b * 8u + bit) * strip_stride;
            const uint32_t step = 1u << bit;
            std::memcpy(bank + step * strip_stride, src, strip_len);
            if (strip_len == 64u) {
                const __m512i vs = _mm512_loadu_si512(src);
                for (uint32_t m = 1u; m < step; ++m) {
                    const __m512i vp = _mm512_loadu_si512(bank + m * strip_stride);
                    _mm512_storeu_si512(bank + (step + m) * strip_stride, _mm512_xor_si512(vp, vs));
                }
            } else {
                for (uint32_t m = 1u; m < step; ++m) {
                    uint8_t* out = bank + (step + m) * strip_stride;
                    std::memcpy(out, bank + m * strip_stride, strip_len);
                    avx512_xor_buf(out, src, strip_len);
                }
            }
        }
    }
}

void avx512_apply_tag64_table(uint8_t* dst, uint64_t mask64, const uint8_t* table_8x256, size_t strip_stride, size_t strip_len) noexcept {
    if (mask64 == 0ULL) return;
    if (strip_len == 64u) {
        const uint8_t* r0 = table_8x256 + static_cast<size_t>(0 * 256u + ((mask64 >>  0) & 0xFFULL)) * strip_stride;
        const uint8_t* r1 = table_8x256 + static_cast<size_t>(1 * 256u + ((mask64 >>  8) & 0xFFULL)) * strip_stride;
        const uint8_t* r2 = table_8x256 + static_cast<size_t>(2 * 256u + ((mask64 >> 16) & 0xFFULL)) * strip_stride;
        const uint8_t* r3 = table_8x256 + static_cast<size_t>(3 * 256u + ((mask64 >> 24) & 0xFFULL)) * strip_stride;
        const uint8_t* r4 = table_8x256 + static_cast<size_t>(4 * 256u + ((mask64 >> 32) & 0xFFULL)) * strip_stride;
        const uint8_t* r5 = table_8x256 + static_cast<size_t>(5 * 256u + ((mask64 >> 40) & 0xFFULL)) * strip_stride;
        const uint8_t* r6 = table_8x256 + static_cast<size_t>(6 * 256u + ((mask64 >> 48) & 0xFFULL)) * strip_stride;
        const uint8_t* r7 = table_8x256 + static_cast<size_t>(7 * 256u + ((mask64 >> 56) & 0xFFULL)) * strip_stride;
        __m512i a = _mm512_ternarylogic_epi64(_mm512_loadu_si512(dst), _mm512_loadu_si512(r0), _mm512_loadu_si512(r1), 0x96);
        __m512i b = _mm512_ternarylogic_epi64(_mm512_loadu_si512(r2),  _mm512_loadu_si512(r3), _mm512_loadu_si512(r4), 0x96);
        __m512i c = _mm512_ternarylogic_epi64(_mm512_loadu_si512(r5),  _mm512_loadu_si512(r6), _mm512_loadu_si512(r7), 0x96);
        _mm512_storeu_si512(dst, _mm512_ternarylogic_epi64(a, b, c, 0x96));
        return;
    }
    for (uint32_t b = 0; b < 8u; ++b) {
        const uint32_t idx = static_cast<uint32_t>((mask64 >> (8u * b)) & 0xFFULL);
        if (idx != 0u) avx512_xor_buf(dst, table_8x256 + static_cast<size_t>(b * 256u + idx) * strip_stride, strip_len);
    }
}

// Astra #2 Zero-Transpose Plane Multiply in 10 ZMM ops per 8-row block!
void avx512_plane_0transpose_mul_theta(
    uint8_t* R_planes,
    const uint8_t* A_planes,
    const uint8_t* B_planes,
    uint32_t num_blocks8,
    size_t strip_bytes) noexcept
{
    const __m512i shuf_rol8 = _mm512_set_epi8(
        62,61,60,59,58,57,56,63, 54,53,52,51,50,49,48,55,
        46,45,44,43,42,41,40,47, 38,37,36,35,34,33,32,39,
        30,29,28,27,26,25,24,31, 22,21,20,19,18,17,16,23,
        14,13,12,11,10, 9, 8,15,  6, 5, 4, 3, 2, 1, 0, 7);
    for (uint32_t blk = 0; blk < num_blocks8; ++blk) {
        const size_t base = static_cast<size_t>(blk) * 8u * strip_bytes;
        const uint8_t* A = A_planes + base;
        const uint8_t* B = B_planes + base;
        uint8_t* R       = R_planes + base;
        size_t off = 0;
        for (; off + 64 <= strip_bytes; off += 64) {
            const __m512i b7 = _mm512_loadu_si512(B + 7 * strip_bytes + off);
            const __m512i hi = _mm512_srli_epi64(b7, 56);
            _mm512_storeu_si512(R + 0 * strip_bytes + off,
                _mm512_xor_si512(_mm512_loadu_si512(A + 0 * strip_bytes + off), _mm512_shuffle_epi8(b7, shuf_rol8)));
            _mm512_storeu_si512(R + 1 * strip_bytes + off,
                _mm512_ternarylogic_epi64(_mm512_loadu_si512(A + 1 * strip_bytes + off),
                                          _mm512_loadu_si512(B + 0 * strip_bytes + off), hi, 0x96));
            _mm512_storeu_si512(R + 2 * strip_bytes + off,
                _mm512_xor_si512(_mm512_loadu_si512(A + 2 * strip_bytes + off),
                                 _mm512_loadu_si512(B + 1 * strip_bytes + off)));
            _mm512_storeu_si512(R + 3 * strip_bytes + off,
                _mm512_ternarylogic_epi64(_mm512_loadu_si512(A + 3 * strip_bytes + off),
                                          _mm512_loadu_si512(B + 2 * strip_bytes + off), hi, 0x96));
            _mm512_storeu_si512(R + 4 * strip_bytes + off,
                _mm512_ternarylogic_epi64(_mm512_loadu_si512(A + 4 * strip_bytes + off),
                                          _mm512_loadu_si512(B + 3 * strip_bytes + off), hi, 0x96));
            _mm512_storeu_si512(R + 5 * strip_bytes + off,
                _mm512_xor_si512(_mm512_loadu_si512(A + 5 * strip_bytes + off),
                                 _mm512_loadu_si512(B + 4 * strip_bytes + off)));
            _mm512_storeu_si512(R + 6 * strip_bytes + off,
                _mm512_xor_si512(_mm512_loadu_si512(A + 6 * strip_bytes + off),
                                 _mm512_loadu_si512(B + 5 * strip_bytes + off)));
            _mm512_storeu_si512(R + 7 * strip_bytes + off,
                _mm512_xor_si512(_mm512_loadu_si512(A + 7 * strip_bytes + off),
                                 _mm512_loadu_si512(B + 6 * strip_bytes + off)));
        }
        if (off < strip_bytes) {
            wh3_kernels_scalar().plane_0transpose_mul_theta(R_planes, A_planes, B_planes, num_blocks8, strip_bytes);
            return;
        }
    }
}

void avx512_gf64_matvec_lanes(
    uint8_t* out_strips,
    const uint64_t* M_fxh,
    const uint8_t* rhs_strips,
    uint32_t f_rows,
    uint32_t h_cols,
    size_t lane_stride,
    size_t num_u64_lanes) noexcept
{
    const __m512i v_poly = _mm512_set1_epi64(static_cast<long long>(WH3_GF64_POLY));
    if (num_u64_lanes == 8u) {
        for (uint32_t r = 0; r < f_rows; ++r) {
            uint8_t* dst = out_strips + static_cast<size_t>(r) * lane_stride;
            __m512i acc = _mm512_setzero_si512();
            const uint64_t* mrow = M_fxh + static_cast<size_t>(r) * h_cols;
            for (uint32_t c = 0; c < h_cols; ++c) {
                const uint64_t coeff = mrow[c];
                if (coeff == 0ULL) continue;
                const __m512i sv = _mm512_loadu_si512(rhs_strips + static_cast<size_t>(c) * lane_stride);
                if (coeff == 1ULL) {
                    acc = _mm512_xor_si512(acc, sv);
                } else {
                    const __m512i vc = _mm512_set1_epi64(static_cast<long long>(coeff));
                    acc = _mm512_xor_si512(acc, vpclmul512_gf64(sv, vc, v_poly));
                }
            }
            _mm512_storeu_si512(dst, acc);
        }
        return;
    }
    for (uint32_t r = 0; r < f_rows; ++r) {
        uint8_t* dst = out_strips + static_cast<size_t>(r) * lane_stride;
        std::memset(dst, 0, num_u64_lanes * 8u);
        const uint64_t* mrow = M_fxh + static_cast<size_t>(r) * h_cols;
        for (uint32_t c = 0; c < h_cols; ++c) {
            const uint64_t coeff = mrow[c];
            if (coeff == 0ULL) continue;
            const uint8_t* src = rhs_strips + static_cast<size_t>(c) * lane_stride;
            if (coeff == 1ULL) {
                avx512_xor_buf(dst, src, num_u64_lanes * 8u);
                continue;
            }
            const __m512i vc = _mm512_set1_epi64(static_cast<long long>(coeff));
            size_t ln = 0;
            for (; ln + 8 <= num_u64_lanes; ln += 8) {
                const __m512i sv = _mm512_loadu_si512(src + ln * 8u);
                const __m512i dv = _mm512_loadu_si512(dst + ln * 8u);
                _mm512_storeu_si512(dst + ln * 8u, _mm512_xor_si512(dv, vpclmul512_gf64(sv, vc, v_poly)));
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

inline __m512i avx512_bcast128(const uint8_t lut16[16]) noexcept {
    return _mm512_broadcast_i32x4(_mm_loadu_si128(reinterpret_cast<const __m128i*>(lut16)));
}

inline __m512i avx512_gf8_mul_vec(__m512i v, __m512i t_lo, __m512i t_hi, __m512i mask0f) noexcept {
    const __m512i lo = _mm512_and_si512(v, mask0f);
    const __m512i hi = _mm512_and_si512(_mm512_srli_epi16(v, 4), mask0f);
    return _mm512_xor_si512(_mm512_shuffle_epi8(t_lo, lo), _mm512_shuffle_epi8(t_hi, hi));
}

void avx512_r0_gf8_mul_add(uint8_t* dst, const uint8_t* src, uint8_t coeff, size_t len) noexcept {
    if (coeff == 0u) return;
    if (coeff == 1u) { avx512_xor_buf(dst, src, len); return; }
    uint8_t lut_lo[16], lut_hi[16];
    gf8_build_nibble_luts(coeff, lut_lo, lut_hi);
    const __m512i t_lo   = avx512_bcast128(lut_lo);
    const __m512i t_hi   = avx512_bcast128(lut_hi);
    const __m512i mask0f = _mm512_set1_epi8(0x0F);
    size_t i = 0;
    for (; i + 64 <= len; i += 64) {
        const __m512i v = _mm512_loadu_si512(src + i);
        const __m512i d = _mm512_loadu_si512(dst + i);
        _mm512_storeu_si512(dst + i, _mm512_xor_si512(d, avx512_gf8_mul_vec(v, t_lo, t_hi, mask0f)));
    }
    if (i < len) {
        const __mmask64 m = (1ULL << (len - i)) - 1ULL;
        const __m512i v = _mm512_maskz_loadu_epi8(m, src + i);
        const __m512i d = _mm512_maskz_loadu_epi8(m, dst + i);
        _mm512_mask_storeu_epi8(dst + i, m, _mm512_xor_si512(d, avx512_gf8_mul_vec(v, t_lo, t_hi, mask0f)));
    }
}

void avx512_r0_gf16_mul_add(uint8_t* dst, const uint8_t* src, uint16_t coeff, size_t even_len) noexcept {
    if (coeff == 0u) return;
    if (coeff == 1u) { avx512_xor_buf(dst, src, even_len); return; }
    const uint8_t a  = static_cast<uint8_t>(coeff & 0xFFu);
    const uint8_t b  = static_cast<uint8_t>((coeff >> 8) & 0xFFu);
    const uint8_t kb = gf8_mul_ref(WH3_GF16_KAPPA, b);
    const uint8_t ab = static_cast<uint8_t>(a ^ b);
    uint8_t a_lo[16], a_hi[16], kb_lo[16], kb_hi[16], b_lo[16], b_hi[16], ab_lo[16], ab_hi[16];
    gf8_build_nibble_luts(a,  a_lo,  a_hi);
    gf8_build_nibble_luts(kb, kb_lo, kb_hi);
    gf8_build_nibble_luts(b,  b_lo,  b_hi);
    gf8_build_nibble_luts(ab, ab_lo, ab_hi);
    const __m512i ta_lo  = avx512_bcast128(a_lo),  ta_hi  = avx512_bcast128(a_hi);
    const __m512i tkb_lo = avx512_bcast128(kb_lo), tkb_hi = avx512_bcast128(kb_hi);
    const __m512i tb_lo  = avx512_bcast128(b_lo),  tb_hi  = avx512_bcast128(b_hi);
    const __m512i tab_lo = avx512_bcast128(ab_lo), tab_hi = avx512_bcast128(ab_hi);
    const __m512i mask0f = _mm512_set1_epi8(0x0F);
    alignas(16) static constexpr uint8_t kSwap16[16] = {1,0,3,2,5,4,7,6,9,8,11,10,13,12,15,14};
    const __m512i swap_adj = avx512_bcast128(kSwap16);
    constexpr __mmask64 kOddBytes = 0xAAAAAAAAAAAAAAAAULL;

    size_t i = 0;
    for (; i + 64 <= even_len; i += 64) {
        const __m512i v  = _mm512_loadu_si512(src + i);
        const __m512i vs = _mm512_shuffle_epi8(v, swap_adj);
        const __m512i diag = _mm512_mask_blend_epi8(kOddBytes,
            avx512_gf8_mul_vec(v, ta_lo, ta_hi, mask0f),
            avx512_gf8_mul_vec(v, tab_lo, tab_hi, mask0f));
        const __m512i crs = _mm512_mask_blend_epi8(kOddBytes,
            avx512_gf8_mul_vec(vs, tkb_lo, tkb_hi, mask0f),
            avx512_gf8_mul_vec(vs, tb_lo, tb_hi, mask0f));
        const __m512i d = _mm512_loadu_si512(dst + i);
        _mm512_storeu_si512(dst + i, _mm512_ternarylogic_epi64(d, diag, crs, 0x96));
    }
    if (i < even_len) {
        wh3_kernels_avx2().r0_gf16_mul_add(dst + i, src + i, coeff, even_len - i);
    }
}

void avx512_r0_gf32_mul_add(uint8_t* dst, const uint8_t* src, uint32_t coeff, size_t mult4_len) noexcept {
    wh3_kernels_avx2().r0_gf32_mul_add(dst, src, coeff, mult4_len);
}

const Wh3KernelTable kAvx512Table = {
    "AVX512",
    WirehairV3Isa_AVX512,
    avx512_xor_buf,
    avx512_xor_assign_multi,
    avx512_xor_accum_multi,
    avx512_build_tag64_table,
    avx512_apply_tag64_table,
    avx512_plane_0transpose_mul_theta,
    avx512_gf64_matvec_lanes,
    avx512_r0_gf8_mul_add,
    avx512_r0_gf16_mul_add,
    avx512_r0_gf32_mul_add
};

} // namespace

const Wh3KernelTable& wh3_kernels_avx512() noexcept {
    return kAvx512Table;
}

} // namespace wirehair_v3
