#include "../wh3_kernels.hpp"
#include <immintrin.h>
#include <wmmintrin.h>
#include <cstring>

namespace wirehair_v3 {
namespace {

inline uint64_t clmul_gf64_avx2(uint64_t a, uint64_t b) noexcept {
    const __m128i va = _mm_cvtsi64_si128(static_cast<long long>(a));
    const __m128i vb = _mm_cvtsi64_si128(static_cast<long long>(b));
    const __m128i prod = _mm_clmulepi64_si128(va, vb, 0x00);
    const uint64_t lo = static_cast<uint64_t>(_mm_cvtsi128_si64(prod));
    const uint64_t hi = static_cast<uint64_t>(_mm_extract_epi64(prod, 1));
    const __m128i vhi = _mm_cvtsi64_si128(static_cast<long long>(hi));
    const __m128i vp  = _mm_cvtsi64_si128(static_cast<long long>(WH3_GF64_POLY));
    const __m128i r1  = _mm_clmulepi64_si128(vhi, vp, 0x00);
    const uint64_t r1_lo = static_cast<uint64_t>(_mm_cvtsi128_si64(r1));
    const uint64_t r1_hi = static_cast<uint64_t>(_mm_extract_epi64(r1, 1));
    const uint64_t r2 = (r1_hi << 4) ^ (r1_hi << 3) ^ (r1_hi << 1) ^ r1_hi;
    return lo ^ r1_lo ^ r2;
}

void avx2_xor_buf(uint8_t* dst, const uint8_t* src, size_t len) noexcept {
    size_t i = 0;
    for (; i + 128 <= len; i += 128) {
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i +  0), _mm256_xor_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst + i +  0)), _mm256_loadu_si256(reinterpret_cast<const __m256i*>(src + i +  0))));
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i + 32), _mm256_xor_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst + i + 32)), _mm256_loadu_si256(reinterpret_cast<const __m256i*>(src + i + 32))));
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i + 64), _mm256_xor_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst + i + 64)), _mm256_loadu_si256(reinterpret_cast<const __m256i*>(src + i + 64))));
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i + 96), _mm256_xor_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst + i + 96)), _mm256_loadu_si256(reinterpret_cast<const __m256i*>(src + i + 96))));
    }
    for (; i + 32 <= len; i += 32) {
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i), _mm256_xor_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst + i)), _mm256_loadu_si256(reinterpret_cast<const __m256i*>(src + i))));
    }
    for (; i < len; ++i) dst[i] ^= src[i];
}

void avx2_xor_assign_multi(uint8_t* dst, const uint8_t* const* srcs, uint32_t count, size_t len) noexcept {
    if (len == 0u) return;
    if (count == 0u) { std::memset(dst, 0, len); return; }
    if (count == 1u) { if (dst != srcs[0]) std::memcpy(dst, srcs[0], len); return; }
    if (count == 2u) {
        const uint8_t* s0 = srcs[0]; const uint8_t* s1 = srcs[1];
        size_t i = 0;
        for (; i + 64 <= len; i += 64) {
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i +  0), _mm256_xor_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(s0 + i +  0)), _mm256_loadu_si256(reinterpret_cast<const __m256i*>(s1 + i +  0))));
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i + 32), _mm256_xor_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(s0 + i + 32)), _mm256_loadu_si256(reinterpret_cast<const __m256i*>(s1 + i + 32))));
        }
        for (; i + 32 <= len; i += 32) {
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i), _mm256_xor_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(s0 + i)), _mm256_loadu_si256(reinterpret_cast<const __m256i*>(s1 + i))));
        }
        for (; i < len; ++i) dst[i] = static_cast<uint8_t>(s0[i] ^ s1[i]);
        return;
    }
    if (count == 5u) {
        const uint8_t* s0 = srcs[0]; const uint8_t* s1 = srcs[1];
        const uint8_t* s2 = srcs[2]; const uint8_t* s3 = srcs[3];
        const uint8_t* s4 = srcs[4];
        size_t i = 0;
        for (; i + 32 <= len; i += 32) {
            __m256i a = _mm256_xor_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(s0 + i)),
                                         _mm256_loadu_si256(reinterpret_cast<const __m256i*>(s1 + i)));
            __m256i b = _mm256_xor_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(s2 + i)),
                                         _mm256_loadu_si256(reinterpret_cast<const __m256i*>(s3 + i)));
            __m256i c = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(s4 + i));
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i), _mm256_xor_si256(_mm256_xor_si256(a, b), c));
        }
        for (; i < len; ++i) dst[i] = static_cast<uint8_t>((s0[i] ^ s1[i]) ^ (s2[i] ^ s3[i]) ^ s4[i]);
        return;
    }
    if (count == 6u) {
        const uint8_t* s0 = srcs[0]; const uint8_t* s1 = srcs[1];
        const uint8_t* s2 = srcs[2]; const uint8_t* s3 = srcs[3];
        const uint8_t* s4 = srcs[4]; const uint8_t* s5 = srcs[5];
        size_t i = 0;
        for (; i + 32 <= len; i += 32) {
            __m256i a = _mm256_xor_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(s0 + i)),
                                         _mm256_loadu_si256(reinterpret_cast<const __m256i*>(s1 + i)));
            __m256i b = _mm256_xor_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(s2 + i)),
                                         _mm256_loadu_si256(reinterpret_cast<const __m256i*>(s3 + i)));
            __m256i c = _mm256_xor_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(s4 + i)),
                                         _mm256_loadu_si256(reinterpret_cast<const __m256i*>(s5 + i)));
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i), _mm256_xor_si256(_mm256_xor_si256(a, b), c));
        }
        for (; i < len; ++i) dst[i] = static_cast<uint8_t>((s0[i] ^ s1[i]) ^ (s2[i] ^ s3[i]) ^ (s4[i] ^ s5[i]));
        return;
    }
    size_t i = 0;
    for (; i + 128 <= len; i += 128) {
        __m256i a0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(srcs[0] + i +  0));
        __m256i a1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(srcs[0] + i + 32));
        __m256i a2 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(srcs[0] + i + 64));
        __m256i a3 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(srcs[0] + i + 96));
        for (uint32_t k = 1u; k < count; ++k) {
            if (k + 4u < count) _mm_prefetch(reinterpret_cast<const char*>(srcs[k + 4u] + i), _MM_HINT_T0);
            const uint8_t* sk = srcs[k] + i;
            a0 = _mm256_xor_si256(a0, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sk +  0)));
            a1 = _mm256_xor_si256(a1, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sk + 32)));
            a2 = _mm256_xor_si256(a2, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sk + 64)));
            a3 = _mm256_xor_si256(a3, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sk + 96)));
        }
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i +  0), a0);
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i + 32), a1);
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i + 64), a2);
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i + 96), a3);
    }
    for (; i + 32 <= len; i += 32) {
        __m256i a0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(srcs[0] + i));
        for (uint32_t k = 1u; k < count; ++k) {
            a0 = _mm256_xor_si256(a0, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(srcs[k] + i)));
        }
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i), a0);
    }
    for (; i < len; ++i) {
        uint8_t a0 = srcs[0][i];
        for (uint32_t k = 1u; k < count; ++k) a0 ^= srcs[k][i];
        dst[i] = a0;
    }
}

void avx2_xor_accum_multi(uint8_t* dst, const uint8_t* const* srcs, uint32_t count, size_t len) noexcept {
    if (count == 0u) return;
    size_t i = 0;
    for (; i + 128 <= len; i += 128) {
        __m256i a0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst + i +  0));
        __m256i a1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst + i + 32));
        __m256i a2 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst + i + 64));
        __m256i a3 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst + i + 96));
        for (uint32_t k = 0u; k < count; ++k) {
            const uint8_t* sk = srcs[k] + i;
            a0 = _mm256_xor_si256(a0, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sk +  0)));
            a1 = _mm256_xor_si256(a1, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sk + 32)));
            a2 = _mm256_xor_si256(a2, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sk + 64)));
            a3 = _mm256_xor_si256(a3, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sk + 96)));
        }
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i +  0), a0);
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i + 32), a1);
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i + 64), a2);
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i + 96), a3);
    }
    for (; i + 32 <= len; i += 32) {
        __m256i a0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst + i));
        for (uint32_t k = 0u; k < count; ++k) {
            a0 = _mm256_xor_si256(a0, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(srcs[k] + i)));
        }
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i), a0);
    }
    for (; i < len; ++i) {
        uint8_t a0 = dst[i];
        for (uint32_t k = 0u; k < count; ++k) a0 ^= srcs[k][i];
        dst[i] = a0;
    }
}

void avx2_build_tag64_table(uint8_t* table_16x16, const uint8_t* aux64, size_t strip_stride, size_t strip_len) noexcept {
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
                for (; i + 32 <= strip_len; i += 32) {
                    _mm256_storeu_si256(reinterpret_cast<__m256i*>(out + i),
                        _mm256_xor_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(prev + i)),
                                         _mm256_loadu_si256(reinterpret_cast<const __m256i*>(src + i))));
                }
                for (; i < strip_len; ++i) out[i] = static_cast<uint8_t>(prev[i] ^ src[i]);
            }
        }
    }
}

void avx2_apply_tag64_table(uint8_t* dst, uint64_t mask64, const uint8_t* table_16x16, size_t strip_stride, size_t strip_len) noexcept {
    if (mask64 == 0ULL) return;
    if (strip_len == 64u) {
        __m256i e0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst +  0));
        __m256i e1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst + 32));
        __m256i o0 = _mm256_setzero_si256();
        __m256i o1 = _mm256_setzero_si256();
        for (uint32_t nb = 0; nb < 16u; nb += 2u) {
            const uint8_t* re = table_16x16 + static_cast<size_t>((nb + 0u) * 16u + ((mask64 >> (4u * (nb + 0u))) & 0xFULL)) * strip_stride;
            const uint8_t* ro = table_16x16 + static_cast<size_t>((nb + 1u) * 16u + ((mask64 >> (4u * (nb + 1u))) & 0xFULL)) * strip_stride;
            e0 = _mm256_xor_si256(e0, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(re +  0)));
            e1 = _mm256_xor_si256(e1, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(re + 32)));
            o0 = _mm256_xor_si256(o0, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(ro +  0)));
            o1 = _mm256_xor_si256(o1, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(ro + 32)));
        }
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst +  0), _mm256_xor_si256(e0, o0));
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + 32), _mm256_xor_si256(e1, o1));
        return;
    }
    for (uint32_t nb = 0; nb < 16u; ++nb) {
        const uint32_t idx = static_cast<uint32_t>((mask64 >> (4u * nb)) & 0xFULL);
        if (idx != 0u) avx2_xor_buf(dst, table_16x16 + static_cast<size_t>(nb * 16u + idx) * strip_stride, strip_len);
    }
}

void avx2_plane_0transpose_mul_theta(
    uint8_t* R_planes,
    const uint8_t* A_planes,
    const uint8_t* B_planes,
    uint32_t num_blocks8,
    size_t strip_bytes) noexcept
{
    const __m256i shuf_rol8 = _mm256_setr_epi8(
        7, 0, 1, 2, 3, 4, 5, 6, 15, 8, 9, 10, 11, 12, 13, 14,
        7, 0, 1, 2, 3, 4, 5, 6, 15, 8, 9, 10, 11, 12, 13, 14);
    for (uint32_t blk = 0; blk < num_blocks8; ++blk) {
        const size_t base = static_cast<size_t>(blk) * 8u * strip_bytes;
        const uint8_t* A = A_planes + base;
        const uint8_t* B = B_planes + base;
        uint8_t* R       = R_planes + base;
        size_t off = 0;
        for (; off + 32 <= strip_bytes; off += 32) {
            const __m256i b7 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(B + 7 * strip_bytes + off));
            const __m256i hi = _mm256_srli_epi64(b7, 56);
            // Reverse plane order 7..0 guarantees R == A and R == B in-place safety!
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(R + 7 * strip_bytes + off),
                _mm256_xor_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(A + 7 * strip_bytes + off)),
                                 _mm256_loadu_si256(reinterpret_cast<const __m256i*>(B + 6 * strip_bytes + off))));
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(R + 6 * strip_bytes + off),
                _mm256_xor_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(A + 6 * strip_bytes + off)),
                                 _mm256_loadu_si256(reinterpret_cast<const __m256i*>(B + 5 * strip_bytes + off))));
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(R + 5 * strip_bytes + off),
                _mm256_xor_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(A + 5 * strip_bytes + off)),
                                 _mm256_loadu_si256(reinterpret_cast<const __m256i*>(B + 4 * strip_bytes + off))));
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(R + 4 * strip_bytes + off),
                _mm256_xor_si256(_mm256_xor_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(A + 4 * strip_bytes + off)),
                                                  _mm256_loadu_si256(reinterpret_cast<const __m256i*>(B + 3 * strip_bytes + off))), hi));
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(R + 3 * strip_bytes + off),
                _mm256_xor_si256(_mm256_xor_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(A + 3 * strip_bytes + off)),
                                                  _mm256_loadu_si256(reinterpret_cast<const __m256i*>(B + 2 * strip_bytes + off))), hi));
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(R + 2 * strip_bytes + off),
                _mm256_xor_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(A + 2 * strip_bytes + off)),
                                 _mm256_loadu_si256(reinterpret_cast<const __m256i*>(B + 1 * strip_bytes + off))));
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(R + 1 * strip_bytes + off),
                _mm256_xor_si256(_mm256_xor_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(A + 1 * strip_bytes + off)),
                                                  _mm256_loadu_si256(reinterpret_cast<const __m256i*>(B + 0 * strip_bytes + off))), hi));
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(R + 0 * strip_bytes + off),
                _mm256_xor_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(A + 0 * strip_bytes + off)), _mm256_shuffle_epi8(b7, shuf_rol8)));
        }
        if (off < strip_bytes) {
            wh3_scalar_plane_0transpose_tail(R, A, B, strip_bytes, off);
        }
    }
}

void avx2_gf64_matvec_lanes(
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
                avx2_xor_buf(dst, src, num_u64_lanes * 8u);
                continue;
            }
            for (size_t ln = 0; ln < num_u64_lanes; ++ln) {
                uint64_t sv = 0, dv = 0;
                std::memcpy(&sv, src + ln * 8u, 8);
                if (sv != 0ULL) {
                    std::memcpy(&dv, dst + ln * 8u, 8);
                    dv ^= clmul_gf64_avx2(coeff, sv);
                    std::memcpy(dst + ln * 8u, &dv, 8);
                }
            }
        }
    }
}

inline __m256i avx2_bcast128(const uint8_t lut16[16]) noexcept {
    const __m128i x = _mm_loadu_si128(reinterpret_cast<const __m128i*>(lut16));
    return _mm256_broadcastsi128_si256(x);
}

inline __m256i avx2_gf8_mul_vec(__m256i v, __m256i t_lo, __m256i t_hi, __m256i mask0f) noexcept {
    const __m256i lo = _mm256_and_si256(v, mask0f);
    const __m256i hi = _mm256_and_si256(_mm256_srli_epi16(v, 4), mask0f);
    return _mm256_xor_si256(_mm256_shuffle_epi8(t_lo, lo), _mm256_shuffle_epi8(t_hi, hi));
}

void avx2_r0_gf8_mul_add(uint8_t* dst, const uint8_t* src, uint8_t coeff, size_t len) noexcept {
    if (coeff == 0u) return;
    if (coeff == 1u) { avx2_xor_buf(dst, src, len); return; }
    uint8_t lut_lo[16], lut_hi[16];
    gf8_build_nibble_luts(coeff, lut_lo, lut_hi);
    const __m256i t_lo   = avx2_bcast128(lut_lo);
    const __m256i t_hi   = avx2_bcast128(lut_hi);
    const __m256i mask0f = _mm256_set1_epi8(0x0F);
    size_t i = 0;
    for (; i + 32 <= len; i += 32) {
        const __m256i v = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(src + i));
        const __m256i d = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst + i));
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i),
            _mm256_xor_si256(d, avx2_gf8_mul_vec(v, t_lo, t_hi, mask0f)));
    }
    for (; i < len; ++i) {
        const uint8_t v = src[i];
        dst[i] ^= static_cast<uint8_t>(lut_lo[v & 0x0Fu] ^ lut_hi[v >> 4]);
    }
}

void avx2_r0_gf16_mul_add(uint8_t* dst, const uint8_t* src, uint16_t coeff, size_t even_len) noexcept {
    if (coeff == 0u) return;
    if (coeff == 1u) { avx2_xor_buf(dst, src, even_len); return; }
    const uint8_t a  = static_cast<uint8_t>(coeff & 0xFFu);
    const uint8_t b  = static_cast<uint8_t>((coeff >> 8) & 0xFFu);
    const uint8_t kb = gf8_mul_ref(WH3_GF16_KAPPA, b);
    const uint8_t ab = static_cast<uint8_t>(a ^ b);
    uint8_t a_lo[16], a_hi[16], kb_lo[16], kb_hi[16], b_lo[16], b_hi[16], ab_lo[16], ab_hi[16];
    gf8_build_nibble_luts(a,  a_lo,  a_hi);
    gf8_build_nibble_luts(kb, kb_lo, kb_hi);
    gf8_build_nibble_luts(b,  b_lo,  b_hi);
    gf8_build_nibble_luts(ab, ab_lo, ab_hi);
    const __m256i ta_lo  = avx2_bcast128(a_lo),  ta_hi  = avx2_bcast128(a_hi);
    const __m256i tkb_lo = avx2_bcast128(kb_lo), tkb_hi = avx2_bcast128(kb_hi);
    const __m256i tb_lo  = avx2_bcast128(b_lo),  tb_hi  = avx2_bcast128(b_hi);
    const __m256i tab_lo = avx2_bcast128(ab_lo), tab_hi = avx2_bcast128(ab_hi);
    const __m256i mask0f = _mm256_set1_epi8(0x0F);
    const __m256i swap_adj = _mm256_setr_epi8(
        1, 0, 3, 2, 5, 4, 7, 6, 9, 8, 11, 10, 13, 12, 15, 14,
        1, 0, 3, 2, 5, 4, 7, 6, 9, 8, 11, 10, 13, 12, 15, 14);
    const __m256i odd_mask = _mm256_setr_epi8(
        0, -1, 0, -1, 0, -1, 0, -1, 0, -1, 0, -1, 0, -1, 0, -1,
        0, -1, 0, -1, 0, -1, 0, -1, 0, -1, 0, -1, 0, -1, 0, -1);

    size_t i = 0;
    for (; i + 32 <= even_len; i += 32) {
        const __m256i v  = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(src + i));
        const __m256i vs = _mm256_shuffle_epi8(v, swap_adj);
        const __m256i diag = _mm256_blendv_epi8(
            avx2_gf8_mul_vec(v, ta_lo, ta_hi, mask0f),
            avx2_gf8_mul_vec(v, tab_lo, tab_hi, mask0f),
            odd_mask);
        const __m256i crs = _mm256_blendv_epi8(
            avx2_gf8_mul_vec(vs, tkb_lo, tkb_hi, mask0f),
            avx2_gf8_mul_vec(vs, tb_lo, tb_hi, mask0f),
            odd_mask);
        const __m256i d = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst + i));
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i), _mm256_xor_si256(d, _mm256_xor_si256(diag, crs)));
    }
    if (i < even_len) {
        wh3_kernels_scalar().r0_gf16_mul_add(dst + i, src + i, coeff, even_len - i);
    }
}

void avx2_r0_gf32_mul_add(uint8_t* dst, const uint8_t* src, uint32_t coeff, size_t mult4_len) noexcept {
    if (coeff == 0u) return;
    if (coeff == 1u) { avx2_xor_buf(dst, src, mult4_len); return; }
    uint8_t M[4][4];
    gf32_expand_byte_matrix(coeff, M);
    __m256i tlo[4][4], thi[4][4];
    for (int r = 0; r < 4; ++r) {
        for (int c = 0; c < 4; ++c) {
            uint8_t lo[16], hi[16];
            gf8_build_nibble_luts(M[r][c], lo, hi);
            tlo[r][c] = avx2_bcast128(lo);
            thi[r][c] = avx2_bcast128(hi);
        }
    }
    const __m256i mask0f = _mm256_set1_epi8(0x0F);
    const __m256i bcast0 = _mm256_setr_epi8(0,0,0,0, 4,4,4,4, 8,8,8,8, 12,12,12,12, 0,0,0,0, 4,4,4,4, 8,8,8,8, 12,12,12,12);
    const __m256i bcast1 = _mm256_setr_epi8(1,1,1,1, 5,5,5,5, 9,9,9,9, 13,13,13,13, 1,1,1,1, 5,5,5,5, 9,9,9,9, 13,13,13,13);
    const __m256i bcast2 = _mm256_setr_epi8(2,2,2,2, 6,6,6,6, 10,10,10,10, 14,14,14,14, 2,2,2,2, 6,6,6,6, 10,10,10,10, 14,14,14,14);
    const __m256i bcast3 = _mm256_setr_epi8(3,3,3,3, 7,7,7,7, 11,11,11,11, 15,15,15,15, 3,3,3,3, 7,7,7,7, 11,11,11,11, 15,15,15,15);
    const __m256i bcasts[4] = {bcast0, bcast1, bcast2, bcast3};
    const __m256i m_r1 = _mm256_set1_epi32(static_cast<int>(0x0000FF00u));
    const __m256i m_r2 = _mm256_set1_epi32(static_cast<int>(0x00FF0000u));
    const __m256i m_r3 = _mm256_set1_epi32(static_cast<int>(0xFF000000u));

    size_t i = 0;
    for (; i + 32 <= mult4_len; i += 32) {
        const __m256i v = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(src + i));
        __m256i acc = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dst + i));
        for (int c = 0; c < 4; ++c) {
            const __m256i vc = _mm256_shuffle_epi8(v, bcasts[c]);
            __m256i p = avx2_gf8_mul_vec(vc, tlo[0][c], thi[0][c], mask0f);
            p = _mm256_blendv_epi8(p, avx2_gf8_mul_vec(vc, tlo[1][c], thi[1][c], mask0f), m_r1);
            p = _mm256_blendv_epi8(p, avx2_gf8_mul_vec(vc, tlo[2][c], thi[2][c], mask0f), m_r2);
            p = _mm256_blendv_epi8(p, avx2_gf8_mul_vec(vc, tlo[3][c], thi[3][c], mask0f), m_r3);
            acc = _mm256_xor_si256(acc, p);
        }
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i), acc);
    }
    if (i < mult4_len) {
        wh3_kernels_scalar().r0_gf32_mul_add(dst + i, src + i, coeff, mult4_len - i);
    }
}

// Shared-nibble 2-row x 128B (4-YMM) register-tiled AVX2 GF(2^8) GEMM (15 <= 16 YMMs, 0 spills!)
void avx2_r0_gf8_matmul(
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
    const __m256i mask0f = _mm256_set1_epi8(0x0F);
    uint32_t r = 0u;
    for (; r + 2u <= n_rows; r += 2u) {
        uint8_t* d0 = dst_ptrs[r + 0u] + dst_off;
        uint8_t* d1 = dst_ptrs[r + 1u] + dst_off;
        const uint8_t* cr0 = coeffs_rxc + static_cast<size_t>(r + 0u) * n_cols;
        const uint8_t* cr1 = coeffs_rxc + static_cast<size_t>(r + 1u) * n_cols;
        size_t off = 0u;
        for (; off + 128u <= len; off += 128u) {
            __m256i a0_0 = _mm256_setzero_si256(), a0_1 = _mm256_setzero_si256();
            __m256i a0_2 = _mm256_setzero_si256(), a0_3 = _mm256_setzero_si256();
            __m256i a1_0 = _mm256_setzero_si256(), a1_1 = _mm256_setzero_si256();
            __m256i a1_2 = _mm256_setzero_si256(), a1_3 = _mm256_setzero_si256();
            for (uint32_t c = 0; c < n_cols; ++c) {
                const uint8_t c0 = cr0[c], c1 = cr1[c];
                if ((c0 | c1) == 0u) continue;
                uint8_t l0_lo[16], l0_hi[16], l1_lo[16], l1_hi[16];
                gf8_build_nibble_luts(c0, l0_lo, l0_hi);
                gf8_build_nibble_luts(c1, l1_lo, l1_hi);
                const __m256i t0_lo = avx2_bcast128(l0_lo), t0_hi = avx2_bcast128(l0_hi);
                const __m256i t1_lo = avx2_bcast128(l1_lo), t1_hi = avx2_bcast128(l1_hi);
                const uint8_t* sp = src_ptrs[c] + src_off + off;
                auto step = [&](int k, __m256i& r0a, __m256i& r1a) {
                    const __m256i v  = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sp + k * 32));
                    const __m256i lo = _mm256_and_si256(v, mask0f);
                    const __m256i hi = _mm256_and_si256(_mm256_srli_epi16(v, 4), mask0f);
                    r0a = _mm256_xor_si256(r0a, _mm256_xor_si256(_mm256_shuffle_epi8(t0_lo, lo), _mm256_shuffle_epi8(t0_hi, hi)));
                    r1a = _mm256_xor_si256(r1a, _mm256_xor_si256(_mm256_shuffle_epi8(t1_lo, lo), _mm256_shuffle_epi8(t1_hi, hi)));
                };
                step(0, a0_0, a1_0);
                step(1, a0_1, a1_1);
                step(2, a0_2, a1_2);
                step(3, a0_3, a1_3);
            }
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(d0 + off +  0), a0_0);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(d0 + off + 32), a0_1);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(d0 + off + 64), a0_2);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(d0 + off + 96), a0_3);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(d1 + off +  0), a1_0);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(d1 + off + 32), a1_1);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(d1 + off + 64), a1_2);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(d1 + off + 96), a1_3);
        }
        for (; off + 32u <= len; off += 32u) {
            __m256i a0 = _mm256_setzero_si256(), a1 = _mm256_setzero_si256();
            for (uint32_t c = 0; c < n_cols; ++c) {
                const uint8_t c0 = cr0[c], c1 = cr1[c];
                if ((c0 | c1) == 0u) continue;
                uint8_t l0_lo[16], l0_hi[16], l1_lo[16], l1_hi[16];
                gf8_build_nibble_luts(c0, l0_lo, l0_hi);
                gf8_build_nibble_luts(c1, l1_lo, l1_hi);
                const __m256i v  = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(src_ptrs[c] + src_off + off));
                const __m256i lo = _mm256_and_si256(v, mask0f);
                const __m256i hi = _mm256_and_si256(_mm256_srli_epi16(v, 4), mask0f);
                a0 = _mm256_xor_si256(a0, _mm256_xor_si256(_mm256_shuffle_epi8(avx2_bcast128(l0_lo), lo), _mm256_shuffle_epi8(avx2_bcast128(l0_hi), hi)));
                a1 = _mm256_xor_si256(a1, _mm256_xor_si256(_mm256_shuffle_epi8(avx2_bcast128(l1_lo), lo), _mm256_shuffle_epi8(avx2_bcast128(l1_hi), hi)));
            }
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(d0 + off), a0);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(d1 + off), a1);
        }
        if (off < len) {
            std::memset(d0 + off, 0, len - off);
            std::memset(d1 + off, 0, len - off);
            for (uint32_t c = 0; c < n_cols; ++c) {
                if (cr0[c]) avx2_r0_gf8_mul_add(d0 + off, src_ptrs[c] + src_off + off, cr0[c], len - off);
                if (cr1[c]) avx2_r0_gf8_mul_add(d1 + off, src_ptrs[c] + src_off + off, cr1[c], len - off);
            }
        }
    }
    for (; r < n_rows; ++r) {
        uint8_t* dst = dst_ptrs[r] + dst_off;
        std::memset(dst, 0, len);
        const uint8_t* cr = coeffs_rxc + static_cast<size_t>(r) * n_cols;
        for (uint32_t c = 0; c < n_cols; ++c) {
            if (cr[c]) avx2_r0_gf8_mul_add(dst, src_ptrs[c] + src_off, cr[c], len);
        }
    }
}

void avx2_r0_gf16_matmul(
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
            if (cr[c]) avx2_r0_gf16_mul_add(dst, src_ptrs[c] + src_off, cr[c], even_len);
        }
    }
}

void avx2_r0_gf32_matmul(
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
            if (cr[c]) avx2_r0_gf32_mul_add(dst, src_ptrs[c] + src_off, cr[c], mult4_len);
        }
    }
}

template <typename ColIdx>
void avx2_propagate_peel_64b_tmpl(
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
        if (t + 24u < p0_count) _mm_prefetch(reinterpret_cast<const char*>(slab_buf + static_cast<size_t>(piv_col[t + 24u]) * 64u), _MM_HINT_T0);
        const uint32_t d = peel_deg[t];
        if (has_dep_bits != nullptr && ((has_dep_bits[t >> 6] >> (t & 63u)) & 1ULL) == 0ULL) {
            ep += d;
            continue;
        }
        __m256i a0 = _mm256_setzero_si256(), a1 = a0;
        for (uint32_t i = 0; i < d; ++i) {
            _mm_prefetch(reinterpret_cast<const char*>(slab_buf + static_cast<size_t>(ep[i + 36u]) * 64u), _MM_HINT_T0);
            const uint8_t* sp = slab_buf + static_cast<size_t>(ep[i]) * 64u;
            a0 = _mm256_xor_si256(a0, _mm256_load_si256(reinterpret_cast<const __m256i*>(sp +  0)));
            a1 = _mm256_xor_si256(a1, _mm256_load_si256(reinterpret_cast<const __m256i*>(sp + 32)));
        }
        ep += d;
        uint8_t* dp = slab_buf + static_cast<size_t>(piv_col[t]) * 64u;
        _mm256_store_si256(reinterpret_cast<__m256i*>(dp +  0), a0);
        _mm256_store_si256(reinterpret_cast<__m256i*>(dp + 32), a1);
    }
    alignas(32) uint64_t tmp[8];
    const ColIdx* rp = res_edges;
    for (uint32_t k = 0; k < q_count; ++k) {
        const uint32_t d = res_deg[k];
        __m256i a0 = _mm256_setzero_si256(), a1 = a0;
        for (uint32_t i = 0; i < d; ++i) {
            const uint8_t* sp = slab_buf + static_cast<size_t>(rp[i]) * 64u;
            a0 = _mm256_xor_si256(a0, _mm256_load_si256(reinterpret_cast<const __m256i*>(sp +  0)));
            a1 = _mm256_xor_si256(a1, _mm256_load_si256(reinterpret_cast<const __m256i*>(sp + 32)));
        }
        rp += d;
        _mm256_store_si256(reinterpret_cast<__m256i*>(tmp + 0), a0);
        _mm256_store_si256(reinterpret_cast<__m256i*>(tmp + 4), a1);
        uint64_t* out = work_bres + static_cast<size_t>(k) * bwords + w_off;
        for (uint32_t w = 0; w < w_cnt; ++w) out[w] = tmp[w];
    }
}

void avx2_propagate_peel_64b_u16(uint8_t* sb, const uint16_t* pc, const uint16_t* pd, const uint16_t* pe, const uint64_t* hd, uint32_t ts, uint32_t p0, const uint16_t* rd, const uint16_t* re, uint32_t qc, uint64_t* wb, uint32_t bw, uint32_t wo, uint32_t wc) noexcept {
    avx2_propagate_peel_64b_tmpl<uint16_t>(sb, pc, pd, pe, hd, ts, p0, rd, re, qc, wb, bw, wo, wc);
}
void avx2_propagate_peel_64b_u32(uint8_t* sb, const uint32_t* pc, const uint16_t* pd, const uint32_t* pe, const uint64_t* hd, uint32_t ts, uint32_t p0, const uint16_t* rd, const uint32_t* re, uint32_t qc, uint64_t* wb, uint32_t bw, uint32_t wo, uint32_t wc) noexcept {
    avx2_propagate_peel_64b_tmpl<uint32_t>(sb, pc, pd, pe, hd, ts, p0, rd, re, qc, wb, bw, wo, wc);
}

inline uint32_t avx2_ctz64_nz(uint64_t x) noexcept {
    return static_cast<uint32_t>(__builtin_ctzll(x));
}

template <typename ColIdx>
void avx2_exec_peel_stage2_tmpl(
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
            if (t + 24u < t_end) {
                _mm_prefetch(reinterpret_cast<const char*>(col_base + static_cast<size_t>(piv_col[t + 24u]) * col_stride), _MM_HINT_T0);
                const uint32_t r24 = piv_row[t + 24u];
                if (r24 < rx_view.n_rx) _mm_prefetch(reinterpret_cast<const char*>(rx_view.ptr(r24)), _MM_HINT_T0);
            }
            const uint32_t r = piv_row[t];
            const uint32_t d = peel_deg[t];
            __m256i a0, a1;
            if (r < rx_view.n_rx) {
                const uint8_t* rp = rx_view.ptr(r);
                a0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(rp +  0));
                a1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(rp + 32));
            } else {
                a0 = a1 = _mm256_setzero_si256();
            }
            for (uint32_t i = 0u; i < d; ++i) {
                _mm_prefetch(reinterpret_cast<const char*>(col_base + static_cast<size_t>(ep[i + 24u]) * col_stride), _MM_HINT_T1);
                const uint8_t* sp = col_base + static_cast<size_t>(ep[i]) * col_stride;
                a0 = _mm256_xor_si256(a0, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sp +  0)));
                a1 = _mm256_xor_si256(a1, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sp + 32)));
            }
            ep += d;
            uint8_t* dp = col_base + static_cast<size_t>(piv_col[t]) * col_stride;
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(dp +  0), a0);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(dp + 32), a1);
        }
        return;
    }
    if (strip_len == 256u) {
        const ColIdx* ep = peel_edges;
        for (uint32_t t = t_start; t < t_end; ++t) {
            const uint32_t r = piv_row[t];
            const uint32_t d = peel_deg[t];
            __m256i a0, a1, a2, a3, a4, a5, a6, a7;
            if (r < rx_view.n_rx) {
                const uint8_t* rp = rx_view.ptr(r);
                a0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(rp +   0));
                a1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(rp +  32));
                a2 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(rp +  64));
                a3 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(rp +  96));
                a4 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(rp + 128));
                a5 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(rp + 160));
                a6 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(rp + 192));
                a7 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(rp + 224));
            } else {
                a0 = a1 = a2 = a3 = a4 = a5 = a6 = a7 = _mm256_setzero_si256();
            }
            for (uint32_t i = 0u; i < d; ++i) {
                _mm_prefetch(reinterpret_cast<const char*>(col_base + static_cast<size_t>(ep[i + 20u]) * col_stride), _MM_HINT_T1);
                const uint8_t* sp = col_base + static_cast<size_t>(ep[i]) * col_stride;
                a0 = _mm256_xor_si256(a0, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sp +   0)));
                a1 = _mm256_xor_si256(a1, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sp +  32)));
                a2 = _mm256_xor_si256(a2, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sp +  64)));
                a3 = _mm256_xor_si256(a3, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sp +  96)));
                a4 = _mm256_xor_si256(a4, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sp + 128)));
                a5 = _mm256_xor_si256(a5, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sp + 160)));
                a6 = _mm256_xor_si256(a6, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sp + 192)));
                a7 = _mm256_xor_si256(a7, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sp + 224)));
            }
            ep += d;
            uint8_t* dp = col_base + static_cast<size_t>(piv_col[t]) * col_stride;
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(dp +   0), a0);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(dp +  32), a1);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(dp +  64), a2);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(dp +  96), a3);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(dp + 128), a4);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(dp + 160), a5);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(dp + 192), a6);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(dp + 224), a7);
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
            avx2_xor_buf(dp, col_base + static_cast<size_t>(ep[i]) * col_stride, strip_len);
        }
        ep += d;
    }
}

void avx2_exec_peel_stage2_u16(uint8_t* cb, size_t cs, const Wh3RxStripView& rv, const uint32_t* pr, const uint16_t* pc, const uint16_t* pd, const uint16_t* pe, uint32_t ts, uint32_t te, size_t sl) noexcept {
    avx2_exec_peel_stage2_tmpl<uint16_t>(cb, cs, rv, pr, pc, pd, pe, ts, te, sl);
}
void avx2_exec_peel_stage2_u32(uint8_t* cb, size_t cs, const Wh3RxStripView& rv, const uint32_t* pr, const uint32_t* pc, const uint16_t* pd, const uint32_t* pe, uint32_t ts, uint32_t te, size_t sl) noexcept {
    avx2_exec_peel_stage2_tmpl<uint32_t>(cb, cs, rv, pr, pc, pd, pe, ts, te, sl);
}

template <typename ColIdx>
void avx2_exec_res_rhs_tmpl(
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
    if (strip_len == 64u) {
        for (uint32_t k = 0u; k < q_count; ++k) {
            const uint32_t r = res_rows[k];
            const uint32_t d = res_deg[k];
            __m256i a0, a1;
            if (r < rx_view.n_rx) {
                const uint8_t* rxp = rx_view.ptr(r);
                a0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(rxp +  0));
                a1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(rxp + 32));
            } else {
                a0 = a1 = _mm256_setzero_si256();
            }
            for (uint32_t j = 0u; j < d; ++j) {
                const uint8_t* sp = col_base + static_cast<size_t>(rp[j]) * col_stride;
                a0 = _mm256_xor_si256(a0, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sp +  0)));
                a1 = _mm256_xor_si256(a1, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sp + 32)));
            }
            rp += d;
            uint8_t* dp = strip_res + static_cast<size_t>(k) * res_stride;
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(dp +  0), a0);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(dp + 32), a1);
        }
        return;
    }
    for (uint32_t k = 0u; k < q_count; ++k) {
        const uint32_t r = res_rows[k];
        const uint32_t d = res_deg[k];
        uint8_t* dp = strip_res + static_cast<size_t>(k) * res_stride;
        if (r < rx_view.n_rx) std::memcpy(dp, rx_view.ptr(r), strip_len);
        else                  std::memset(dp, 0, strip_len);
        for (uint32_t j = 0u; j < d; ++j) {
            avx2_xor_buf(dp, col_base + static_cast<size_t>(rp[j]) * col_stride, strip_len);
        }
        rp += d;
    }
}

void avx2_exec_res_rhs_u16(uint8_t* sr, size_t rs, const uint8_t* cb, size_t cs, const Wh3RxStripView& rv, const uint32_t* rr, const uint16_t* rd, const uint16_t* re, uint32_t qc, size_t sl) noexcept {
    avx2_exec_res_rhs_tmpl<uint16_t>(sr, rs, cb, cs, rv, rr, rd, re, qc, sl);
}
void avx2_exec_res_rhs_u32(uint8_t* sr, size_t rs, const uint8_t* cb, size_t cs, const Wh3RxStripView& rv, const uint32_t* rr, const uint16_t* rd, const uint32_t* re, uint32_t qc, size_t sl) noexcept {
    avx2_exec_res_rhs_tmpl<uint32_t>(sr, rs, cb, cs, rv, rr, rd, re, qc, sl);
}

void avx2_accum_sketch8_strip(
    uint8_t* strip_buckets,
    size_t bkt_stride,
    const uint8_t* col_base,
    size_t col_stride,
    uint32_t c_beg,
    uint32_t c_end,
    uint64_t sketch_key,
    size_t strip_len) noexcept
{
    if (strip_len == 64u) {
        for (uint32_t c = c_beg; c < c_end; ++c) {
            const uint64_t h48 = wh3_cube8_sketch48(c, sketch_key);
            const uint8_t* sp  = col_base + static_cast<size_t>(c) * col_stride;
            const __m256i s0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sp +  0));
            const __m256i s1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sp + 32));
            for (uint32_t bk = 0u; bk < 8u; ++bk) {
                uint8_t* bp = strip_buckets + static_cast<size_t>(bk * 64u + static_cast<uint32_t>((h48 >> (6u * bk)) & 63ULL)) * bkt_stride;
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(bp +  0), _mm256_xor_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(bp +  0)), s0));
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(bp + 32), _mm256_xor_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(bp + 32)), s1));
            }
        }
        return;
    }
    for (uint32_t c = c_beg; c < c_end; ++c) {
        const uint64_t h48 = wh3_cube8_sketch48(c, sketch_key);
        const uint8_t* sp  = col_base + static_cast<size_t>(c) * col_stride;
        for (uint32_t bk = 0u; bk < 8u; ++bk) {
            const uint32_t idx = bk * 64u + static_cast<uint32_t>((h48 >> (6u * bk)) & 63ULL);
            avx2_xor_buf(strip_buckets + static_cast<size_t>(idx) * bkt_stride, sp, strip_len);
        }
    }
}

void avx2_finalize_enc_cols(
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
            avx2_apply_tag64_table(dst, wh3_col_aux_mask64(mask_key, c), tag_table_16x16, sc, strip_len);
            continue;
        }
        const uint8_t* src = src_col_base + static_cast<size_t>(c) * src_col_stride;
        if (dst != src) std::memcpy(dst, src, strip_len);
        if (has_free) {
            uint64_t fr = total_free[c];
            while (fr != 0ULL) {
                const uint32_t a = avx2_ctz64_nz(fr);
                avx2_xor_buf(dst, x_free_base + static_cast<size_t>(a) * sc, strip_len);
                fr &= (fr - 1ULL);
            }
        }
        avx2_apply_tag64_table(dst, total_tag[c] ^ wh3_col_aux_mask64(mask_key, c), tag_table_16x16, sc, strip_len);
    }
}

template <typename ColIdx>
void avx2_finalize_dec_out_tmpl(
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
    if (strip_len == 64u) {
        for (uint32_t idx = idx_beg; idx < idx_end; ++idx) {
            uint8_t* dst = out_blocks_base + static_cast<size_t>(miss_sys_ids[idx]) * block_bytes;
            const uint32_t tbeg = miss_tap_off[idx];
            const uint32_t tend = miss_tap_off[idx + 1u];
            __m256i a0 = _mm256_setzero_si256(), a1 = _mm256_setzero_si256();
            for (uint32_t e = tbeg; e < tend; ++e) {
                const uint8_t* sp = col_base + static_cast<size_t>(miss_tap_cols[e]) * col_stride;
                a0 = _mm256_xor_si256(a0, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sp +  0)));
                a1 = _mm256_xor_si256(a1, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sp + 32)));
            }
            if (has_free) {
                uint64_t fr = miss_fused_free[idx];
                while (fr != 0ULL) {
                    const uint8_t* fp = x_free_base + static_cast<size_t>(avx2_ctz64_nz(fr)) * sc;
                    a0 = _mm256_xor_si256(a0, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(fp +  0)));
                    a1 = _mm256_xor_si256(a1, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(fp + 32)));
                    fr &= (fr - 1ULL);
                }
            }
            const uint64_t m64 = miss_fused_tag[idx];
            if (m64 != 0ULL) {
                __m256i o0 = _mm256_setzero_si256(), o1 = _mm256_setzero_si256();
                for (uint32_t nb = 0; nb < 16u; nb += 2u) {
                    const uint8_t* re = tag_table_16x16 + static_cast<size_t>((nb + 0u) * 16u + ((m64 >> (4u * (nb + 0u))) & 0xFULL)) * sc;
                    const uint8_t* ro = tag_table_16x16 + static_cast<size_t>((nb + 1u) * 16u + ((m64 >> (4u * (nb + 1u))) & 0xFULL)) * sc;
                    a0 = _mm256_xor_si256(a0, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(re +  0)));
                    a1 = _mm256_xor_si256(a1, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(re + 32)));
                    o0 = _mm256_xor_si256(o0, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(ro +  0)));
                    o1 = _mm256_xor_si256(o1, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(ro + 32)));
                }
                a0 = _mm256_xor_si256(a0, o0);
                a1 = _mm256_xor_si256(a1, o1);
            }
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst +  0), a0);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + 32), a1);
        }
        return;
    }
    for (uint32_t idx = idx_beg; idx < idx_end; ++idx) {
        uint8_t* dst = out_blocks_base + static_cast<size_t>(miss_sys_ids[idx]) * block_bytes;
        const uint32_t tbeg = miss_tap_off[idx];
        const uint32_t tend = miss_tap_off[idx + 1u];
        if (tbeg < tend) {
            std::memcpy(dst, col_base + static_cast<size_t>(miss_tap_cols[tbeg]) * col_stride, strip_len);
            for (uint32_t e = tbeg + 1u; e < tend; ++e) {
                avx2_xor_buf(dst, col_base + static_cast<size_t>(miss_tap_cols[e]) * col_stride, strip_len);
            }
        } else {
            std::memset(dst, 0, strip_len);
        }
        if (has_free) {
            uint64_t fr = miss_fused_free[idx];
            while (fr != 0ULL) {
                avx2_xor_buf(dst, x_free_base + static_cast<size_t>(avx2_ctz64_nz(fr)) * sc, strip_len);
                fr &= (fr - 1ULL);
            }
        }
        avx2_apply_tag64_table(dst, miss_fused_tag[idx], tag_table_16x16, sc, strip_len);
    }
}

void avx2_finalize_dec_out_u16(uint8_t* ob, size_t bb, const uint8_t* cb, size_t cs, const uint32_t* msi, const uint32_t* mto, const uint16_t* mtc, const uint64_t* mft, const uint64_t* mff, uint32_t ib, uint32_t ie, const uint8_t* xfb, const uint8_t* tt, size_t sc, size_t sl, bool hf) noexcept {
    avx2_finalize_dec_out_tmpl<uint16_t>(ob, bb, cb, cs, msi, mto, mtc, mft, mff, ib, ie, xfb, tt, sc, sl, hf);
}
void avx2_finalize_dec_out_u32(uint8_t* ob, size_t bb, const uint8_t* cb, size_t cs, const uint32_t* msi, const uint32_t* mto, const uint32_t* mtc, const uint64_t* mft, const uint64_t* mff, uint32_t ib, uint32_t ie, const uint8_t* xfb, const uint8_t* tt, size_t sc, size_t sl, bool hf) noexcept {
    avx2_finalize_dec_out_tmpl<uint32_t>(ob, bb, cb, cs, msi, mto, mtc, mft, mff, ib, ie, xfb, tt, sc, sl, hf);
}

template <typename ColIdx>
void avx2_exec_peel_homog_tmpl(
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
    if (strip_len == 64u) {
        if (reverse) {
            for (uint32_t t = t_end; t > t_start; ) {
                --t;
                const uint32_t d = peel_deg[t];
                ep -= d;
                if (has_dep_bits != nullptr && ((has_dep_bits[t >> 6] >> (t & 63u)) & 1ULL) == 0ULL) continue;
                uint8_t* dp = col_base + static_cast<size_t>(piv_col[t]) * col_stride;
                __m256i a0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dp +  0));
                __m256i a1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dp + 32));
                for (uint32_t i = 0u; i < d; ++i) {
                    const uint8_t* sp = col_base + static_cast<size_t>(ep[i]) * col_stride;
                    a0 = _mm256_xor_si256(a0, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sp +  0)));
                    a1 = _mm256_xor_si256(a1, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sp + 32)));
                }
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(dp +  0), a0);
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(dp + 32), a1);
            }
        } else {
            for (uint32_t t = t_start; t < t_end; ++t) {
                const uint32_t d = peel_deg[t];
                if (has_dep_bits == nullptr || ((has_dep_bits[t >> 6] >> (t & 63u)) & 1ULL) != 0ULL) {
                    uint8_t* dp = col_base + static_cast<size_t>(piv_col[t]) * col_stride;
                    __m256i a0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dp +  0));
                    __m256i a1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dp + 32));
                    for (uint32_t i = 0u; i < d; ++i) {
                        _mm_prefetch(reinterpret_cast<const char*>(col_base + static_cast<size_t>(ep[i + 24u]) * col_stride), _MM_HINT_T1);
                        const uint8_t* sp = col_base + static_cast<size_t>(ep[i]) * col_stride;
                        a0 = _mm256_xor_si256(a0, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sp +  0)));
                        a1 = _mm256_xor_si256(a1, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sp + 32)));
                    }
                    _mm256_storeu_si256(reinterpret_cast<__m256i*>(dp +  0), a0);
                    _mm256_storeu_si256(reinterpret_cast<__m256i*>(dp + 32), a1);
                }
                ep += d;
            }
        }
        return;
    }
    if (reverse) {
        for (uint32_t t = t_end; t > t_start; ) {
            --t;
            const uint32_t d = peel_deg[t];
            ep -= d;
            if (has_dep_bits != nullptr && ((has_dep_bits[t >> 6] >> (t & 63u)) & 1ULL) == 0ULL) continue;
            uint8_t* dp = col_base + static_cast<size_t>(piv_col[t]) * col_stride;
            for (uint32_t i = 0u; i < d; ++i) avx2_xor_buf(dp, col_base + static_cast<size_t>(ep[i]) * col_stride, strip_len);
        }
    } else {
        for (uint32_t t = t_start; t < t_end; ++t) {
            const uint32_t d = peel_deg[t];
            if (has_dep_bits == nullptr || ((has_dep_bits[t >> 6] >> (t & 63u)) & 1ULL) != 0ULL) {
                uint8_t* dp = col_base + static_cast<size_t>(piv_col[t]) * col_stride;
                for (uint32_t i = 0u; i < d; ++i) avx2_xor_buf(dp, col_base + static_cast<size_t>(ep[i]) * col_stride, strip_len);
            }
            ep += d;
        }
    }
}

void avx2_exec_peel_homog_u16(uint8_t* cb, size_t cs, const uint16_t* pc, const uint16_t* pd, const uint16_t* pa, const uint64_t* hd, uint32_t ts, uint32_t te, size_t sl, bool rev) noexcept {
    avx2_exec_peel_homog_tmpl<uint16_t>(cb, cs, pc, pd, pa, hd, ts, te, sl, rev);
}
void avx2_exec_peel_homog_u32(uint8_t* cb, size_t cs, const uint32_t* pc, const uint16_t* pd, const uint32_t* pa, const uint64_t* hd, uint32_t ts, uint32_t te, size_t sl, bool rev) noexcept {
    avx2_exec_peel_homog_tmpl<uint32_t>(cb, cs, pc, pd, pa, hd, ts, te, sl, rev);
}

void avx2_exec_m4ri_targets(
    uint8_t* dst_rows,
    size_t dst_stride,
    const uint8_t* src_base,
    size_t src_stride,
    const uint32_t* ops,
    uint32_t n_ops,
    size_t strip_len,
    bool single_src) noexcept
{
    if (strip_len == 64u) {
        if (single_src) {
            const __m256i s0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(src_base +  0));
            const __m256i s1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(src_base + 32));
            for (uint32_t i = 0u; i < n_ops; ++i) {
                uint8_t* dp = dst_rows + static_cast<size_t>(ops[i] >> 6) * dst_stride;
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(dp +  0), _mm256_xor_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(dp +  0)), s0));
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(dp + 32), _mm256_xor_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(dp + 32)), s1));
            }
        } else {
            for (uint32_t i = 0u; i < n_ops; ++i) {
                const uint32_t op = ops[i];
                uint8_t* dp = dst_rows + static_cast<size_t>(op >> 6) * dst_stride;
                const uint8_t* sp = src_base + static_cast<size_t>(op & 63u) * src_stride;
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(dp +  0), _mm256_xor_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(dp +  0)), _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sp +  0))));
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(dp + 32), _mm256_xor_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(dp + 32)), _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sp + 32))));
            }
        }
        return;
    }
    for (uint32_t i = 0u; i < n_ops; ++i) {
        const uint32_t op = ops[i];
        avx2_xor_buf(dst_rows + static_cast<size_t>(op >> 6) * dst_stride,
                     single_src ? src_base : (src_base + static_cast<size_t>(op & 63u) * src_stride),
                     strip_len);
    }
}

constexpr Wh3KernelTable kAvx2Table = {
    "AVX2",
    WirehairV3Isa_AVX2,
    avx2_xor_buf,
    avx2_xor_assign_multi,
    avx2_xor_accum_multi,
    avx2_build_tag64_table,
    avx2_apply_tag64_table,
    avx2_plane_0transpose_mul_theta,
    avx2_gf64_matvec_lanes,
    avx2_r0_gf8_mul_add,
    avx2_r0_gf16_mul_add,
    avx2_r0_gf32_mul_add,
    avx2_r0_gf8_matmul,
    avx2_r0_gf16_matmul,
    avx2_r0_gf32_matmul,
    nullptr,
    wh3_scalar_sample_feistel_cands,
    wh3_scalar_fpe_bijection_batch,
    wh3_scalar_xor_aux_masks_u16,
    wh3_scalar_xor_aux_masks_u32,
    wh3_scalar_accum_sketch8_tags,
    avx2_propagate_peel_64b_u16,
    avx2_propagate_peel_64b_u32,
    avx2_exec_peel_stage2_u16,
    avx2_exec_peel_stage2_u32,
    avx2_exec_res_rhs_u16,
    avx2_exec_res_rhs_u32,
    avx2_accum_sketch8_strip,
    avx2_finalize_enc_cols,
    avx2_finalize_dec_out_u16,
    avx2_finalize_dec_out_u32,
    avx2_exec_peel_homog_u16,
    avx2_exec_peel_homog_u32,
    avx2_exec_m4ri_targets
};

} // namespace

void wh3_avx2_xor_buf(uint8_t* d, const uint8_t* s, size_t l) noexcept { avx2_xor_buf(d, s, l); }
void wh3_avx2_xor_assign_multi(uint8_t* d, const uint8_t* const* s, uint32_t c, size_t l) noexcept { avx2_xor_assign_multi(d, s, c, l); }
void wh3_avx2_xor_accum_multi(uint8_t* d, const uint8_t* const* s, uint32_t c, size_t l) noexcept { avx2_xor_accum_multi(d, s, c, l); }
void wh3_avx2_build_tag64_table(uint8_t* t, const uint8_t* a, size_t s, size_t l) noexcept { avx2_build_tag64_table(t, a, s, l); }
void wh3_avx2_apply_tag64_table(uint8_t* d, uint64_t m, const uint8_t* t, size_t s, size_t l) noexcept { avx2_apply_tag64_table(d, m, t, s, l); }
void wh3_avx2_plane_0transpose_mul_theta(uint8_t* R, const uint8_t* A, const uint8_t* B, uint32_t nb, size_t sb) noexcept { avx2_plane_0transpose_mul_theta(R, A, B, nb, sb); }
void wh3_avx2_gf64_matvec_lanes(uint8_t* o, const uint64_t* M, const uint8_t* r, uint32_t fr, uint32_t hc, size_t ls, size_t nl) noexcept { avx2_gf64_matvec_lanes(o, M, r, fr, hc, ls, nl); }
void wh3_avx2_r0_gf16_matmul(uint8_t* const* dp, size_t doff, const uint8_t* const* sp, size_t soff, const uint16_t* cf, uint32_t nr, uint32_t nc, size_t l) noexcept { avx2_r0_gf16_matmul(dp, doff, sp, soff, cf, nr, nc, l); }
void wh3_avx2_r0_gf32_matmul(uint8_t* const* dp, size_t doff, const uint8_t* const* sp, size_t soff, const uint32_t* cf, uint32_t nr, uint32_t nc, size_t l) noexcept { avx2_r0_gf32_matmul(dp, doff, sp, soff, cf, nr, nc, l); }
void wh3_avx2_propagate_peel_64b_u16(uint8_t* sb, const uint16_t* pc, const uint16_t* pd, const uint16_t* pe, const uint64_t* hd, uint32_t ts, uint32_t p0, const uint16_t* rd, const uint16_t* re, uint32_t qc, uint64_t* wb, uint32_t bw, uint32_t wo, uint32_t wc) noexcept { avx2_propagate_peel_64b_u16(sb, pc, pd, pe, hd, ts, p0, rd, re, qc, wb, bw, wo, wc); }
void wh3_avx2_propagate_peel_64b_u32(uint8_t* sb, const uint32_t* pc, const uint16_t* pd, const uint32_t* pe, const uint64_t* hd, uint32_t ts, uint32_t p0, const uint16_t* rd, const uint32_t* re, uint32_t qc, uint64_t* wb, uint32_t bw, uint32_t wo, uint32_t wc) noexcept { avx2_propagate_peel_64b_u32(sb, pc, pd, pe, hd, ts, p0, rd, re, qc, wb, bw, wo, wc); }
void wh3_avx2_exec_peel_stage2_u16(uint8_t* cb, size_t cs, const Wh3RxStripView& rv, const uint32_t* pr, const uint16_t* pc, const uint16_t* pd, const uint16_t* pe, uint32_t ts, uint32_t te, size_t sl) noexcept { avx2_exec_peel_stage2_u16(cb, cs, rv, pr, pc, pd, pe, ts, te, sl); }
void wh3_avx2_exec_peel_stage2_u32(uint8_t* cb, size_t cs, const Wh3RxStripView& rv, const uint32_t* pr, const uint32_t* pc, const uint16_t* pd, const uint32_t* pe, uint32_t ts, uint32_t te, size_t sl) noexcept { avx2_exec_peel_stage2_u32(cb, cs, rv, pr, pc, pd, pe, ts, te, sl); }
void wh3_avx2_exec_res_rhs_u16(uint8_t* sr, size_t rs, const uint8_t* cb, size_t cs, const Wh3RxStripView& rv, const uint32_t* rr, const uint16_t* rd, const uint16_t* re, uint32_t qc, size_t sl) noexcept { avx2_exec_res_rhs_u16(sr, rs, cb, cs, rv, rr, rd, re, qc, sl); }
void wh3_avx2_exec_res_rhs_u32(uint8_t* sr, size_t rs, const uint8_t* cb, size_t cs, const Wh3RxStripView& rv, const uint32_t* rr, const uint16_t* rd, const uint32_t* re, uint32_t qc, size_t sl) noexcept { avx2_exec_res_rhs_u32(sr, rs, cb, cs, rv, rr, rd, re, qc, sl); }
void wh3_avx2_accum_sketch8_strip(uint8_t* sb, size_t bs, const uint8_t* cb, size_t cs, uint32_t c0, uint32_t c1, uint64_t sk, size_t sl) noexcept { avx2_accum_sketch8_strip(sb, bs, cb, cs, c0, c1, sk, sl); }
void wh3_avx2_finalize_enc_cols(uint8_t* eb, size_t bb, const uint8_t* sb, size_t ss, const uint64_t* tt, const uint64_t* tf, uint32_t c0, uint32_t c1, uint64_t mk, const uint8_t* xf, const uint8_t* tab, size_t sc, size_t sl, bool hf) noexcept { avx2_finalize_enc_cols(eb, bb, sb, ss, tt, tf, c0, c1, mk, xf, tab, sc, sl, hf); }
void wh3_avx2_finalize_dec_out_u16(uint8_t* ob, size_t bb, const uint8_t* cb, size_t cs, const uint32_t* msi, const uint32_t* mto, const uint16_t* mtc, const uint64_t* mft, const uint64_t* mff, uint32_t ib, uint32_t ie, const uint8_t* xfb, const uint8_t* tt, size_t sc, size_t sl, bool hf) noexcept { avx2_finalize_dec_out_u16(ob, bb, cb, cs, msi, mto, mtc, mft, mff, ib, ie, xfb, tt, sc, sl, hf); }
void wh3_avx2_finalize_dec_out_u32(uint8_t* ob, size_t bb, const uint8_t* cb, size_t cs, const uint32_t* msi, const uint32_t* mto, const uint32_t* mtc, const uint64_t* mft, const uint64_t* mff, uint32_t ib, uint32_t ie, const uint8_t* xfb, const uint8_t* tt, size_t sc, size_t sl, bool hf) noexcept { avx2_finalize_dec_out_u32(ob, bb, cb, cs, msi, mto, mtc, mft, mff, ib, ie, xfb, tt, sc, sl, hf); }
void wh3_avx2_exec_peel_homog_u16(uint8_t* cb, size_t cs, const uint16_t* pc, const uint16_t* pd, const uint16_t* pa, const uint64_t* hd, uint32_t ts, uint32_t te, size_t sl, bool rev) noexcept { avx2_exec_peel_homog_u16(cb, cs, pc, pd, pa, hd, ts, te, sl, rev); }
void wh3_avx2_exec_peel_homog_u32(uint8_t* cb, size_t cs, const uint32_t* pc, const uint16_t* pd, const uint32_t* pa, const uint64_t* hd, uint32_t ts, uint32_t te, size_t sl, bool rev) noexcept { avx2_exec_peel_homog_u32(cb, cs, pc, pd, pa, hd, ts, te, sl, rev); }
void wh3_avx2_exec_m4ri_targets(uint8_t* dr, size_t ds, const uint8_t* sb, size_t ss, const uint32_t* ops, uint32_t n, size_t sl, bool s1) noexcept { avx2_exec_m4ri_targets(dr, ds, sb, ss, ops, n, sl, s1); }

const Wh3KernelTable& wh3_kernels_avx2() noexcept {
    return kAvx2Table;
}

} // namespace wirehair_v3
