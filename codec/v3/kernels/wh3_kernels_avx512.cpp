#include "../wh3_kernels.hpp"
#include <immintrin.h>
#include <cstring>

namespace wirehair_v3 {
namespace {

inline uint64_t clmul128_gf64_avx512(uint64_t a, uint64_t b) noexcept {
    const __m128i va   = _mm_cvtsi64_si128(static_cast<long long>(a));
    const __m128i vb   = _mm_cvtsi64_si128(static_cast<long long>(b));
    const __m128i poly = _mm_cvtsi64_si128(static_cast<long long>(WH3_GF64_POLY));
    const __m128i p    = _mm_clmulepi64_si128(va, vb, 0x00);
    const __m128i r1   = _mm_clmulepi64_si128(p, poly, 0x01);
    const __m128i r2   = _mm_clmulepi64_si128(r1, poly, 0x01);
    return static_cast<uint64_t>(_mm_cvtsi128_si64(_mm_xor_si128(_mm_xor_si128(p, r1), r2)));
}

#if defined(__GNUC__) || defined(__clang__)
__attribute__((noinline))
#endif
void avx512_xor_buf(uint8_t* dst, const uint8_t* src, size_t len) noexcept {
    if (len == 64u) {
        _mm512_storeu_si512(dst, _mm512_xor_si512(_mm512_loadu_si512(dst), _mm512_loadu_si512(src)));
        return;
    }
    if (len == 256u) {
        _mm512_storeu_si512(dst +   0, _mm512_xor_si512(_mm512_loadu_si512(dst +   0), _mm512_loadu_si512(src +   0)));
        _mm512_storeu_si512(dst +  64, _mm512_xor_si512(_mm512_loadu_si512(dst +  64), _mm512_loadu_si512(src +  64)));
        _mm512_storeu_si512(dst + 128, _mm512_xor_si512(_mm512_loadu_si512(dst + 128), _mm512_loadu_si512(src + 128)));
        _mm512_storeu_si512(dst + 192, _mm512_xor_si512(_mm512_loadu_si512(dst + 192), _mm512_loadu_si512(src + 192)));
        return;
    }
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
    if (len == 0u) return;
    if (count == 0u) { std::memset(dst, 0, len); return; }
    if (count == 1u) { if (dst != srcs[0]) std::memcpy(dst, srcs[0], len); return; }
    if (count == 2u) {
        const uint8_t* s0 = srcs[0]; const uint8_t* s1 = srcs[1];
        if (len == 64u) {
            _mm512_storeu_si512(dst, _mm512_xor_si512(_mm512_loadu_si512(s0), _mm512_loadu_si512(s1)));
            return;
        }
        size_t i = 0;
        for (; i + 256 <= len; i += 256) {
            _mm512_storeu_si512(dst + i +   0, _mm512_xor_si512(_mm512_loadu_si512(s0 + i +   0), _mm512_loadu_si512(s1 + i +   0)));
            _mm512_storeu_si512(dst + i +  64, _mm512_xor_si512(_mm512_loadu_si512(s0 + i +  64), _mm512_loadu_si512(s1 + i +  64)));
            _mm512_storeu_si512(dst + i + 128, _mm512_xor_si512(_mm512_loadu_si512(s0 + i + 128), _mm512_loadu_si512(s1 + i + 128)));
            _mm512_storeu_si512(dst + i + 192, _mm512_xor_si512(_mm512_loadu_si512(s0 + i + 192), _mm512_loadu_si512(s1 + i + 192)));
        }
        for (; i + 64 <= len; i += 64) {
            _mm512_storeu_si512(dst + i, _mm512_xor_si512(_mm512_loadu_si512(s0 + i), _mm512_loadu_si512(s1 + i)));
        }
        if (i < len) {
            const __mmask64 m = (1ULL << (len - i)) - 1ULL;
            _mm512_mask_storeu_epi8(dst + i, m, _mm512_xor_si512(_mm512_maskz_loadu_epi8(m, s0 + i), _mm512_maskz_loadu_epi8(m, s1 + i)));
        }
        return;
    }
    if (count == 3u) {
        const uint8_t* s0 = srcs[0]; const uint8_t* s1 = srcs[1]; const uint8_t* s2 = srcs[2];
        size_t i = 0;
        for (; i + 64 <= len; i += 64) {
            _mm512_storeu_si512(dst + i, _mm512_ternarylogic_epi64(
                _mm512_loadu_si512(s0 + i), _mm512_loadu_si512(s1 + i), _mm512_loadu_si512(s2 + i), 0x96));
        }
        if (i < len) {
            const __mmask64 m = (1ULL << (len - i)) - 1ULL;
            _mm512_mask_storeu_epi8(dst + i, m, _mm512_ternarylogic_epi64(
                _mm512_maskz_loadu_epi8(m, s0 + i), _mm512_maskz_loadu_epi8(m, s1 + i), _mm512_maskz_loadu_epi8(m, s2 + i), 0x96));
        }
        return;
    }
    if (count == 4u) {
        const uint8_t* s0 = srcs[0]; const uint8_t* s1 = srcs[1];
        const uint8_t* s2 = srcs[2]; const uint8_t* s3 = srcs[3];
        size_t i = 0;
        for (; i + 64 <= len; i += 64) {
            __m512i t = _mm512_ternarylogic_epi64(_mm512_loadu_si512(s0 + i), _mm512_loadu_si512(s1 + i), _mm512_loadu_si512(s2 + i), 0x96);
            _mm512_storeu_si512(dst + i, _mm512_xor_si512(t, _mm512_loadu_si512(s3 + i)));
        }
        if (i < len) {
            const __mmask64 m = (1ULL << (len - i)) - 1ULL;
            __m512i t = _mm512_ternarylogic_epi64(_mm512_maskz_loadu_epi8(m, s0 + i), _mm512_maskz_loadu_epi8(m, s1 + i), _mm512_maskz_loadu_epi8(m, s2 + i), 0x96);
            _mm512_mask_storeu_epi8(dst + i, m, _mm512_xor_si512(t, _mm512_maskz_loadu_epi8(m, s3 + i)));
        }
        return;
    }
    if (count == 5u) {
        const uint8_t* s0 = srcs[0]; const uint8_t* s1 = srcs[1];
        const uint8_t* s2 = srcs[2]; const uint8_t* s3 = srcs[3];
        const uint8_t* s4 = srcs[4];
        size_t i = 0;
        for (; i + 64 <= len; i += 64) {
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
    if (count == 6u) {
        const uint8_t* s0 = srcs[0]; const uint8_t* s1 = srcs[1];
        const uint8_t* s2 = srcs[2]; const uint8_t* s3 = srcs[3];
        const uint8_t* s4 = srcs[4]; const uint8_t* s5 = srcs[5];
        size_t i = 0;
        for (; i + 64 <= len; i += 64) {
            __m512i a = _mm512_ternarylogic_epi64(_mm512_loadu_si512(s0 + i), _mm512_loadu_si512(s1 + i), _mm512_loadu_si512(s2 + i), 0x96);
            __m512i b = _mm512_ternarylogic_epi64(_mm512_loadu_si512(s3 + i), _mm512_loadu_si512(s4 + i), _mm512_loadu_si512(s5 + i), 0x96);
            _mm512_storeu_si512(dst + i, _mm512_xor_si512(a, b));
        }
        if (i < len) {
            const __mmask64 m = (1ULL << (len - i)) - 1ULL;
            __m512i a = _mm512_ternarylogic_epi64(_mm512_maskz_loadu_epi8(m, s0 + i), _mm512_maskz_loadu_epi8(m, s1 + i), _mm512_maskz_loadu_epi8(m, s2 + i), 0x96);
            __m512i b = _mm512_ternarylogic_epi64(_mm512_maskz_loadu_epi8(m, s3 + i), _mm512_maskz_loadu_epi8(m, s4 + i), _mm512_maskz_loadu_epi8(m, s5 + i), 0x96);
            _mm512_mask_storeu_epi8(dst + i, m, _mm512_xor_si512(a, b));
        }
        return;
    }

    // Outer-i 256B (4-ZMM) register-resident reduction across arbitrary count (0 dst RMW passes!):
    size_t i = 0;
    for (; i + 256 <= len; i += 256) {
        __m512i a0 = _mm512_loadu_si512(srcs[0] + i +   0);
        __m512i a1 = _mm512_loadu_si512(srcs[0] + i +  64);
        __m512i a2 = _mm512_loadu_si512(srcs[0] + i + 128);
        __m512i a3 = _mm512_loadu_si512(srcs[0] + i + 192);
        uint32_t k = 1u;
        for (; k + 1u < count; k += 2u) {
            if (k + 5u < count) {
                _mm_prefetch(reinterpret_cast<const char*>(srcs[k + 4u] + i), _MM_HINT_T0);
                _mm_prefetch(reinterpret_cast<const char*>(srcs[k + 5u] + i), _MM_HINT_T0);
            }
            const uint8_t* sa = srcs[k] + i;
            const uint8_t* sb = srcs[k + 1u] + i;
            a0 = _mm512_ternarylogic_epi64(a0, _mm512_loadu_si512(sa +   0), _mm512_loadu_si512(sb +   0), 0x96);
            a1 = _mm512_ternarylogic_epi64(a1, _mm512_loadu_si512(sa +  64), _mm512_loadu_si512(sb +  64), 0x96);
            a2 = _mm512_ternarylogic_epi64(a2, _mm512_loadu_si512(sa + 128), _mm512_loadu_si512(sb + 128), 0x96);
            a3 = _mm512_ternarylogic_epi64(a3, _mm512_loadu_si512(sa + 192), _mm512_loadu_si512(sb + 192), 0x96);
        }
        if (k < count) {
            const uint8_t* sk = srcs[k] + i;
            a0 = _mm512_xor_si512(a0, _mm512_loadu_si512(sk +   0));
            a1 = _mm512_xor_si512(a1, _mm512_loadu_si512(sk +  64));
            a2 = _mm512_xor_si512(a2, _mm512_loadu_si512(sk + 128));
            a3 = _mm512_xor_si512(a3, _mm512_loadu_si512(sk + 192));
        }
        _mm512_storeu_si512(dst + i +   0, a0);
        _mm512_storeu_si512(dst + i +  64, a1);
        _mm512_storeu_si512(dst + i + 128, a2);
        _mm512_storeu_si512(dst + i + 192, a3);
    }
    for (; i + 64 <= len; i += 64) {
        __m512i a0 = _mm512_loadu_si512(srcs[0] + i);
        uint32_t k = 1u;
        for (; k + 1u < count; k += 2u) {
            a0 = _mm512_ternarylogic_epi64(a0, _mm512_loadu_si512(srcs[k] + i), _mm512_loadu_si512(srcs[k + 1u] + i), 0x96);
        }
        if (k < count) a0 = _mm512_xor_si512(a0, _mm512_loadu_si512(srcs[k] + i));
        _mm512_storeu_si512(dst + i, a0);
    }
    if (i < len) {
        const __mmask64 m = (1ULL << (len - i)) - 1ULL;
        __m512i a0 = _mm512_maskz_loadu_epi8(m, srcs[0] + i);
        uint32_t k = 1u;
        for (; k + 1u < count; k += 2u) {
            a0 = _mm512_ternarylogic_epi64(a0, _mm512_maskz_loadu_epi8(m, srcs[k] + i), _mm512_maskz_loadu_epi8(m, srcs[k + 1u] + i), 0x96);
        }
        if (k < count) a0 = _mm512_xor_si512(a0, _mm512_maskz_loadu_epi8(m, srcs[k] + i));
        _mm512_mask_storeu_epi8(dst + i, m, a0);
    }
}

void avx512_xor_accum_multi(uint8_t* dst, const uint8_t* const* srcs, uint32_t count, size_t len) noexcept {
    if (count == 0u) return;
    size_t i = 0;
    for (; i + 256 <= len; i += 256) {
        __m512i a0 = _mm512_loadu_si512(dst + i +   0);
        __m512i a1 = _mm512_loadu_si512(dst + i +  64);
        __m512i a2 = _mm512_loadu_si512(dst + i + 128);
        __m512i a3 = _mm512_loadu_si512(dst + i + 192);
        uint32_t k = 0u;
        for (; k + 1u < count; k += 2u) {
            const uint8_t* sa = srcs[k] + i;
            const uint8_t* sb = srcs[k + 1u] + i;
            a0 = _mm512_ternarylogic_epi64(a0, _mm512_loadu_si512(sa +   0), _mm512_loadu_si512(sb +   0), 0x96);
            a1 = _mm512_ternarylogic_epi64(a1, _mm512_loadu_si512(sa +  64), _mm512_loadu_si512(sb +  64), 0x96);
            a2 = _mm512_ternarylogic_epi64(a2, _mm512_loadu_si512(sa + 128), _mm512_loadu_si512(sb + 128), 0x96);
            a3 = _mm512_ternarylogic_epi64(a3, _mm512_loadu_si512(sa + 192), _mm512_loadu_si512(sb + 192), 0x96);
        }
        if (k < count) {
            const uint8_t* sk = srcs[k] + i;
            a0 = _mm512_xor_si512(a0, _mm512_loadu_si512(sk +   0));
            a1 = _mm512_xor_si512(a1, _mm512_loadu_si512(sk +  64));
            a2 = _mm512_xor_si512(a2, _mm512_loadu_si512(sk + 128));
            a3 = _mm512_xor_si512(a3, _mm512_loadu_si512(sk + 192));
        }
        _mm512_storeu_si512(dst + i +   0, a0);
        _mm512_storeu_si512(dst + i +  64, a1);
        _mm512_storeu_si512(dst + i + 128, a2);
        _mm512_storeu_si512(dst + i + 192, a3);
    }
    for (; i + 64 <= len; i += 64) {
        __m512i a0 = _mm512_loadu_si512(dst + i);
        uint32_t k = 0u;
        for (; k + 1u < count; k += 2u) {
            a0 = _mm512_ternarylogic_epi64(a0, _mm512_loadu_si512(srcs[k] + i), _mm512_loadu_si512(srcs[k + 1u] + i), 0x96);
        }
        if (k < count) a0 = _mm512_xor_si512(a0, _mm512_loadu_si512(srcs[k] + i));
        _mm512_storeu_si512(dst + i, a0);
    }
    if (i < len) {
        const __mmask64 m = (1ULL << (len - i)) - 1ULL;
        __m512i a0 = _mm512_maskz_loadu_epi8(m, dst + i);
        uint32_t k = 0u;
        for (; k + 1u < count; k += 2u) {
            a0 = _mm512_ternarylogic_epi64(a0, _mm512_maskz_loadu_epi8(m, srcs[k] + i), _mm512_maskz_loadu_epi8(m, srcs[k + 1u] + i), 0x96);
        }
        if (k < count) a0 = _mm512_xor_si512(a0, _mm512_maskz_loadu_epi8(m, srcs[k] + i));
        _mm512_mask_storeu_epi8(dst + i, m, a0);
    }
}

void avx512_build_tag64_table(uint8_t* table_16x16, const uint8_t* aux64, size_t strip_stride, size_t strip_len) noexcept {
    for (uint32_t nb = 0; nb < 16u; ++nb) {
        uint8_t* bank = table_16x16 + static_cast<size_t>(nb) * 16u * strip_stride;
        std::memset(bank, 0, strip_len);
        for (uint32_t bit = 0; bit < 4u; ++bit) {
            const uint8_t* src = aux64 + static_cast<size_t>(nb * 4u + bit) * strip_stride;
            const uint32_t step = 1u << bit;
            std::memcpy(bank + step * strip_stride, src, strip_len);
            if (strip_len == 64u) {
                const __m512i vs = _mm512_loadu_si512(src);
                for (uint32_t m = 1u; m < step; ++m) {
                    const __m512i vp = _mm512_loadu_si512(bank + m * strip_stride);
                    _mm512_storeu_si512(bank + (step + m) * strip_stride, _mm512_xor_si512(vp, vs));
                }
            } else if (strip_len == 32u) {
                const __m256i vs = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(src));
                for (uint32_t m = 1u; m < step; ++m) {
                    const __m256i vp = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(bank + m * strip_stride));
                    _mm256_storeu_si256(reinterpret_cast<__m256i*>(bank + (step + m) * strip_stride), _mm256_xor_si256(vp, vs));
                }
            } else if (strip_len == 256u) {
                const __m512i vs0 = _mm512_loadu_si512(src +   0);
                const __m512i vs1 = _mm512_loadu_si512(src +  64);
                const __m512i vs2 = _mm512_loadu_si512(src + 128);
                const __m512i vs3 = _mm512_loadu_si512(src + 192);
                for (uint32_t m = 1u; m < step; ++m) {
                    const uint8_t* pv = bank + m * strip_stride;
                    uint8_t*       ot = bank + (step + m) * strip_stride;
                    _mm512_storeu_si512(ot +   0, _mm512_xor_si512(_mm512_loadu_si512(pv +   0), vs0));
                    _mm512_storeu_si512(ot +  64, _mm512_xor_si512(_mm512_loadu_si512(pv +  64), vs1));
                    _mm512_storeu_si512(ot + 128, _mm512_xor_si512(_mm512_loadu_si512(pv + 128), vs2));
                    _mm512_storeu_si512(ot + 192, _mm512_xor_si512(_mm512_loadu_si512(pv + 192), vs3));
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

// Fold 16 nibble banks (16 KiB L1D) onto 1 ZMM accumulator in 8 vpternlogq ops (depth 3, <= 6 live ZMMs, 0 spills!)
inline __m512i avx512_fold_tag16x16_zmm(
    __m512i acc,
    uint64_t mask64,
    const uint8_t* table_16x16,
    size_t strip_stride,
    size_t off) noexcept
{
    if (mask64 == 0ULL) return acc;
    #define WH3_TAG_ROW(nb) (table_16x16 + static_cast<size_t>((nb) * 16u + ((mask64 >> (4u * (nb))) & 0xFULL)) * strip_stride + off)
    const __m512i t0 = _mm512_ternarylogic_epi64(acc, _mm512_loadu_si512(WH3_TAG_ROW( 0)), _mm512_loadu_si512(WH3_TAG_ROW( 1)), 0x96);
    const __m512i t1 = _mm512_ternarylogic_epi64(_mm512_loadu_si512(WH3_TAG_ROW( 2)), _mm512_loadu_si512(WH3_TAG_ROW( 3)), _mm512_loadu_si512(WH3_TAG_ROW( 4)), 0x96);
    const __m512i t2 = _mm512_ternarylogic_epi64(_mm512_loadu_si512(WH3_TAG_ROW( 5)), _mm512_loadu_si512(WH3_TAG_ROW( 6)), _mm512_loadu_si512(WH3_TAG_ROW( 7)), 0x96);
    const __m512i t3 = _mm512_ternarylogic_epi64(_mm512_loadu_si512(WH3_TAG_ROW( 8)), _mm512_loadu_si512(WH3_TAG_ROW( 9)), _mm512_loadu_si512(WH3_TAG_ROW(10)), 0x96);
    const __m512i t4 = _mm512_ternarylogic_epi64(_mm512_loadu_si512(WH3_TAG_ROW(11)), _mm512_loadu_si512(WH3_TAG_ROW(12)), _mm512_loadu_si512(WH3_TAG_ROW(13)), 0x96);
    const __m512i a  = _mm512_ternarylogic_epi64(t0, _mm512_loadu_si512(WH3_TAG_ROW(14)), _mm512_loadu_si512(WH3_TAG_ROW(15)), 0x96);
    const __m512i b  = _mm512_ternarylogic_epi64(a, t1, t2, 0x96);
    #undef WH3_TAG_ROW
    return _mm512_ternarylogic_epi64(b, t3, t4, 0x96);
}

inline __m256i avx512_fold_tag16x16_ymm(
    __m256i acc,
    uint64_t mask64,
    const uint8_t* table_16x16,
    size_t strip_stride) noexcept
{
    if (mask64 == 0ULL) return acc;
    #define WH3_YTAG_ROW(nb) _mm256_loadu_si256(reinterpret_cast<const __m256i*>(table_16x16 + static_cast<size_t>((nb) * 16u + ((mask64 >> (4u * (nb))) & 0xFULL)) * strip_stride))
    const __m256i t0 = _mm256_ternarylogic_epi64(acc, WH3_YTAG_ROW( 0), WH3_YTAG_ROW( 1), 0x96);
    const __m256i t1 = _mm256_ternarylogic_epi64(WH3_YTAG_ROW( 2), WH3_YTAG_ROW( 3), WH3_YTAG_ROW( 4), 0x96);
    const __m256i t2 = _mm256_ternarylogic_epi64(WH3_YTAG_ROW( 5), WH3_YTAG_ROW( 6), WH3_YTAG_ROW( 7), 0x96);
    const __m256i t3 = _mm256_ternarylogic_epi64(WH3_YTAG_ROW( 8), WH3_YTAG_ROW( 9), WH3_YTAG_ROW(10), 0x96);
    const __m256i t4 = _mm256_ternarylogic_epi64(WH3_YTAG_ROW(11), WH3_YTAG_ROW(12), WH3_YTAG_ROW(13), 0x96);
    const __m256i a  = _mm256_ternarylogic_epi64(t0, WH3_YTAG_ROW(14), WH3_YTAG_ROW(15), 0x96);
    const __m256i b  = _mm256_ternarylogic_epi64(a, t1, t2, 0x96);
    #undef WH3_YTAG_ROW
    return _mm256_ternarylogic_epi64(b, t3, t4, 0x96);
}

inline __m512i avx512_fold_tag16x16_maskz(
    __m512i acc,
    __mmask64 km,
    uint64_t mask64,
    const uint8_t* table_16x16,
    size_t strip_stride,
    size_t off) noexcept
{
    if (mask64 == 0ULL) return acc;
    #define WH3_MTAG_ROW(nb) _mm512_maskz_loadu_epi8(km, table_16x16 + static_cast<size_t>((nb) * 16u + ((mask64 >> (4u * (nb))) & 0xFULL)) * strip_stride + off)
    const __m512i t0 = _mm512_ternarylogic_epi64(acc, WH3_MTAG_ROW( 0), WH3_MTAG_ROW( 1), 0x96);
    const __m512i t1 = _mm512_ternarylogic_epi64(WH3_MTAG_ROW( 2), WH3_MTAG_ROW( 3), WH3_MTAG_ROW( 4), 0x96);
    const __m512i t2 = _mm512_ternarylogic_epi64(WH3_MTAG_ROW( 5), WH3_MTAG_ROW( 6), WH3_MTAG_ROW( 7), 0x96);
    const __m512i t3 = _mm512_ternarylogic_epi64(WH3_MTAG_ROW( 8), WH3_MTAG_ROW( 9), WH3_MTAG_ROW(10), 0x96);
    const __m512i t4 = _mm512_ternarylogic_epi64(WH3_MTAG_ROW(11), WH3_MTAG_ROW(12), WH3_MTAG_ROW(13), 0x96);
    const __m512i a  = _mm512_ternarylogic_epi64(t0, WH3_MTAG_ROW(14), WH3_MTAG_ROW(15), 0x96);
    const __m512i b  = _mm512_ternarylogic_epi64(a, t1, t2, 0x96);
    #undef WH3_MTAG_ROW
    return _mm512_ternarylogic_epi64(b, t3, t4, 0x96);
}

void avx512_apply_tag64_table(uint8_t* dst, uint64_t mask64, const uint8_t* table_16x16, size_t strip_stride, size_t strip_len) noexcept {
    if (mask64 == 0ULL) return;
    size_t off = 0u;
    for (; off + 64u <= strip_len; off += 64u) {
        _mm512_storeu_si512(dst + off, avx512_fold_tag16x16_zmm(_mm512_loadu_si512(dst + off), mask64, table_16x16, strip_stride, off));
    }
    if (off < strip_len) {
        const __mmask64 km = (1ULL << (strip_len - off)) - 1ULL;
        _mm512_mask_storeu_epi8(dst + off, km,
            avx512_fold_tag16x16_maskz(_mm512_maskz_loadu_epi8(km, dst + off), km, mask64, table_16x16, strip_stride, off));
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
            // Reverse plane order 7..0 guarantees R == A and R == B in-place safety!
            _mm512_storeu_si512(R + 7 * strip_bytes + off,
                _mm512_xor_si512(_mm512_loadu_si512(A + 7 * strip_bytes + off),
                                 _mm512_loadu_si512(B + 6 * strip_bytes + off)));
            _mm512_storeu_si512(R + 6 * strip_bytes + off,
                _mm512_xor_si512(_mm512_loadu_si512(A + 6 * strip_bytes + off),
                                 _mm512_loadu_si512(B + 5 * strip_bytes + off)));
            _mm512_storeu_si512(R + 5 * strip_bytes + off,
                _mm512_xor_si512(_mm512_loadu_si512(A + 5 * strip_bytes + off),
                                 _mm512_loadu_si512(B + 4 * strip_bytes + off)));
            _mm512_storeu_si512(R + 4 * strip_bytes + off,
                _mm512_ternarylogic_epi64(_mm512_loadu_si512(A + 4 * strip_bytes + off),
                                          _mm512_loadu_si512(B + 3 * strip_bytes + off), hi, 0x96));
            _mm512_storeu_si512(R + 3 * strip_bytes + off,
                _mm512_ternarylogic_epi64(_mm512_loadu_si512(A + 3 * strip_bytes + off),
                                          _mm512_loadu_si512(B + 2 * strip_bytes + off), hi, 0x96));
            _mm512_storeu_si512(R + 2 * strip_bytes + off,
                _mm512_xor_si512(_mm512_loadu_si512(A + 2 * strip_bytes + off),
                                 _mm512_loadu_si512(B + 1 * strip_bytes + off)));
            _mm512_storeu_si512(R + 1 * strip_bytes + off,
                _mm512_ternarylogic_epi64(_mm512_loadu_si512(A + 1 * strip_bytes + off),
                                          _mm512_loadu_si512(B + 0 * strip_bytes + off), hi, 0x96));
            _mm512_storeu_si512(R + 0 * strip_bytes + off,
                _mm512_xor_si512(_mm512_loadu_si512(A + 0 * strip_bytes + off), _mm512_shuffle_epi8(b7, shuf_rol8)));
        }
        if (off < strip_bytes) {
            wh3_scalar_plane_0transpose_tail(R, A, B, strip_bytes, off);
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
    // Skylake-X / Cascade Lake compatible 128-bit PCLMULQDQ path (0 VPCLMULQDQ instructions!)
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
            for (size_t ln = 0; ln < num_u64_lanes; ++ln) {
                uint64_t sv = 0, dv = 0;
                std::memcpy(&sv, src + ln * 8u, 8);
                if (sv != 0ULL) {
                    std::memcpy(&dv, dst + ln * 8u, 8);
                    dv ^= clmul128_gf64_avx512(coeff, sv);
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

// Shared-nibble 4-row x 128B (2-ZMM = 8 accumulators + 8 LUTs + 1 mask + 4 lo/hi = 21 <= 32 ZMMs, 0 calls, 0 spills!)
void avx512_r0_gf8_matmul(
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
    const __m512i mask0f = _mm512_set1_epi8(0x0F);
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
        for (; off + 128u <= len; off += 128u) {
            __m512i a0_0 = _mm512_setzero_si512(), a0_1 = _mm512_setzero_si512();
            __m512i a1_0 = _mm512_setzero_si512(), a1_1 = _mm512_setzero_si512();
            __m512i a2_0 = _mm512_setzero_si512(), a2_1 = _mm512_setzero_si512();
            __m512i a3_0 = _mm512_setzero_si512(), a3_1 = _mm512_setzero_si512();
            for (uint32_t c = 0; c < n_cols; ++c) {
                const uint8_t c0 = cr0[c], c1 = cr1[c], c2 = cr2[c], c3 = cr3[c];
                if ((c0 | c1 | c2 | c3) == 0u) continue;
                uint8_t l0_lo[16], l0_hi[16], l1_lo[16], l1_hi[16];
                uint8_t l2_lo[16], l2_hi[16], l3_lo[16], l3_hi[16];
                gf8_build_nibble_luts(c0, l0_lo, l0_hi);
                gf8_build_nibble_luts(c1, l1_lo, l1_hi);
                gf8_build_nibble_luts(c2, l2_lo, l2_hi);
                gf8_build_nibble_luts(c3, l3_lo, l3_hi);
                const __m512i t0_lo = avx512_bcast128(l0_lo), t0_hi = avx512_bcast128(l0_hi);
                const __m512i t1_lo = avx512_bcast128(l1_lo), t1_hi = avx512_bcast128(l1_hi);
                const __m512i t2_lo = avx512_bcast128(l2_lo), t2_hi = avx512_bcast128(l2_hi);
                const __m512i t3_lo = avx512_bcast128(l3_lo), t3_hi = avx512_bcast128(l3_hi);
                const uint8_t* sp = src_ptrs[c] + src_off + off;
                const __m512i v0  = _mm512_loadu_si512(sp +  0), v1 = _mm512_loadu_si512(sp + 64);
                const __m512i lo0 = _mm512_and_si512(v0, mask0f), hi0 = _mm512_and_si512(_mm512_srli_epi16(v0, 4), mask0f);
                const __m512i lo1 = _mm512_and_si512(v1, mask0f), hi1 = _mm512_and_si512(_mm512_srli_epi16(v1, 4), mask0f);
                a0_0 = _mm512_ternarylogic_epi64(a0_0, _mm512_shuffle_epi8(t0_lo, lo0), _mm512_shuffle_epi8(t0_hi, hi0), 0x96);
                a0_1 = _mm512_ternarylogic_epi64(a0_1, _mm512_shuffle_epi8(t0_lo, lo1), _mm512_shuffle_epi8(t0_hi, hi1), 0x96);
                a1_0 = _mm512_ternarylogic_epi64(a1_0, _mm512_shuffle_epi8(t1_lo, lo0), _mm512_shuffle_epi8(t1_hi, hi0), 0x96);
                a1_1 = _mm512_ternarylogic_epi64(a1_1, _mm512_shuffle_epi8(t1_lo, lo1), _mm512_shuffle_epi8(t1_hi, hi1), 0x96);
                a2_0 = _mm512_ternarylogic_epi64(a2_0, _mm512_shuffle_epi8(t2_lo, lo0), _mm512_shuffle_epi8(t2_hi, hi0), 0x96);
                a2_1 = _mm512_ternarylogic_epi64(a2_1, _mm512_shuffle_epi8(t2_lo, lo1), _mm512_shuffle_epi8(t2_hi, hi1), 0x96);
                a3_0 = _mm512_ternarylogic_epi64(a3_0, _mm512_shuffle_epi8(t3_lo, lo0), _mm512_shuffle_epi8(t3_hi, hi0), 0x96);
                a3_1 = _mm512_ternarylogic_epi64(a3_1, _mm512_shuffle_epi8(t3_lo, lo1), _mm512_shuffle_epi8(t3_hi, hi1), 0x96);
            }
            _mm512_storeu_si512(d0 + off + 0, a0_0); _mm512_storeu_si512(d0 + off + 64, a0_1);
            _mm512_storeu_si512(d1 + off + 0, a1_0); _mm512_storeu_si512(d1 + off + 64, a1_1);
            _mm512_storeu_si512(d2 + off + 0, a2_0); _mm512_storeu_si512(d2 + off + 64, a2_1);
            _mm512_storeu_si512(d3 + off + 0, a3_0); _mm512_storeu_si512(d3 + off + 64, a3_1);
        }
        for (; off < len; off += 64u) {
            const size_t rem = len - off;
            const __mmask64 km = (rem >= 64u) ? ~0ULL : ((1ULL << rem) - 1ULL);
            __m512i a0 = _mm512_setzero_si512(), a1 = _mm512_setzero_si512();
            __m512i a2 = _mm512_setzero_si512(), a3 = _mm512_setzero_si512();
            for (uint32_t c = 0; c < n_cols; ++c) {
                const uint8_t c0 = cr0[c], c1 = cr1[c], c2 = cr2[c], c3 = cr3[c];
                if ((c0 | c1 | c2 | c3) == 0u) continue;
                uint8_t l0_lo[16], l0_hi[16], l1_lo[16], l1_hi[16];
                uint8_t l2_lo[16], l2_hi[16], l3_lo[16], l3_hi[16];
                gf8_build_nibble_luts(c0, l0_lo, l0_hi);
                gf8_build_nibble_luts(c1, l1_lo, l1_hi);
                gf8_build_nibble_luts(c2, l2_lo, l2_hi);
                gf8_build_nibble_luts(c3, l3_lo, l3_hi);
                const __m512i v  = _mm512_maskz_loadu_epi8(km, src_ptrs[c] + src_off + off);
                const __m512i lo = _mm512_and_si512(v, mask0f), hi = _mm512_and_si512(_mm512_srli_epi16(v, 4), mask0f);
                a0 = _mm512_ternarylogic_epi64(a0, _mm512_shuffle_epi8(avx512_bcast128(l0_lo), lo), _mm512_shuffle_epi8(avx512_bcast128(l0_hi), hi), 0x96);
                a1 = _mm512_ternarylogic_epi64(a1, _mm512_shuffle_epi8(avx512_bcast128(l1_lo), lo), _mm512_shuffle_epi8(avx512_bcast128(l1_hi), hi), 0x96);
                a2 = _mm512_ternarylogic_epi64(a2, _mm512_shuffle_epi8(avx512_bcast128(l2_lo), lo), _mm512_shuffle_epi8(avx512_bcast128(l2_hi), hi), 0x96);
                a3 = _mm512_ternarylogic_epi64(a3, _mm512_shuffle_epi8(avx512_bcast128(l3_lo), lo), _mm512_shuffle_epi8(avx512_bcast128(l3_hi), hi), 0x96);
            }
            _mm512_mask_storeu_epi8(d0 + off, km, a0);
            _mm512_mask_storeu_epi8(d1 + off, km, a1);
            _mm512_mask_storeu_epi8(d2 + off, km, a2);
            _mm512_mask_storeu_epi8(d3 + off, km, a3);
        }
    }
    for (; r < n_rows; ++r) {
        uint8_t* dst = dst_ptrs[r] + dst_off;
        const uint8_t* cr = coeffs_rxc + static_cast<size_t>(r) * n_cols;
        for (size_t off = 0u; off < len; off += 64u) {
            const size_t rem = len - off;
            const __mmask64 km = (rem >= 64u) ? ~0ULL : ((1ULL << rem) - 1ULL);
            __m512i acc = _mm512_setzero_si512();
            for (uint32_t c = 0; c < n_cols; ++c) {
                if (cr[c] == 0u) continue;
                uint8_t l_lo[16], l_hi[16];
                gf8_build_nibble_luts(cr[c], l_lo, l_hi);
                const __m512i v  = _mm512_maskz_loadu_epi8(km, src_ptrs[c] + src_off + off);
                const __m512i lo = _mm512_and_si512(v, mask0f), hi = _mm512_and_si512(_mm512_srli_epi16(v, 4), mask0f);
                acc = _mm512_ternarylogic_epi64(acc, _mm512_shuffle_epi8(avx512_bcast128(l_lo), lo), _mm512_shuffle_epi8(avx512_bcast128(l_hi), hi), 0x96);
            }
            _mm512_mask_storeu_epi8(dst + off, km, acc);
        }
    }
}

void avx512_sample_feistel_cands(
    uint32_t* out_cands,
    uint32_t target_cnt,
    uint32_t start_cur,
    uint32_t bits,
    uint32_t win_tot,
    uint64_t fkey) noexcept
{
    const uint32_t dom_mask = (1u << bits) - 1u;
    const uint32_t a_bits   = bits >> 1;
    const uint32_t b_bits   = bits - a_bits;
    const __m512i va_mask   = _mm512_set1_epi64(static_cast<long long>((1ULL << a_bits) - 1ULL));
    const __m512i vb_mask   = _mm512_set1_epi64(static_cast<long long>((1ULL << b_bits) - 1ULL));
    const __m512i vdom_mask = _mm512_set1_epi64(static_cast<long long>(dom_mask));
    const __m512i vkey0     = _mm512_set1_epi64(static_cast<long long>(fkey));
    const __m512i vkey1     = _mm512_set1_epi64(static_cast<long long>(fkey >> 17));
    const __m512i vc2       = _mm512_set1_epi64(static_cast<long long>(0xBF58476D1CE4E5B9ULL));
    const __m512i vc3       = _mm512_set1_epi64(static_cast<long long>(0x94D049BB133111EBULL));
    const __m512i vlane     = _mm512_setr_epi64(0, 1, 2, 3, 4, 5, 6, 7);
    const __m256i vwin      = _mm256_set1_epi32(static_cast<int>(win_tot));

    uint32_t cur = start_cur;
    uint32_t cnt = 0u;
    while (cnt < target_cnt) {
        const __m512i vx = _mm512_and_si512(
            _mm512_add_epi64(_mm512_set1_epi64(static_cast<long long>(cur)), vlane),
            vdom_mask);
        cur = (cur + 8u) & dom_mask;

        __m512i vl = _mm512_and_si512(vx, va_mask);
        __m512i vr = _mm512_and_si512(_mm512_srli_epi64(vx, a_bits), vb_mask);
        for (int rnd = 0; rnd < 4; ++rnd) {
            __m512i z1 = _mm512_add_epi64(
                _mm512_xor_si512(vr, vkey0),
                _mm512_set1_epi64(static_cast<long long>(0x9E3779B97F4A7C15ULL * static_cast<uint64_t>(2 * rnd + 1))));
            z1 = _mm512_mullo_epi64(_mm512_xor_si512(z1, _mm512_srli_epi64(z1, 30)), vc2);
            vl = _mm512_xor_si512(vl, _mm512_and_si512(_mm512_srli_epi64(z1, 32), va_mask));

            __m512i z2 = _mm512_add_epi64(
                _mm512_xor_si512(vl, vkey1),
                _mm512_set1_epi64(static_cast<long long>(0x94D049BB133111EBULL * static_cast<uint64_t>(2 * rnd + 2))));
            z2 = _mm512_mullo_epi64(_mm512_xor_si512(z2, _mm512_srli_epi64(z2, 27)), vc3);
            vr = _mm512_xor_si512(vr, _mm512_and_si512(_mm512_srli_epi64(z2, 32), vb_mask));
        }
        const __m256i vcands = _mm512_cvtepi64_epi32(_mm512_or_si512(vl, _mm512_slli_epi64(vr, a_bits)));
        const __mmask8 m     = _mm256_cmplt_epu32_mask(vcands, vwin);
        _mm256_mask_compressstoreu_epi32(out_cands + cnt, m, vcands);
        cnt += static_cast<uint32_t>(__builtin_popcount(static_cast<unsigned>(m)));
    }
}

inline __m512i avx512_feistel_u64_x8(
    __m512i vx,
    __m512i va_bits,
    __m512i va_mask,
    __m512i vb_mask,
    __m512i vkey,
    __m512i vrkey) noexcept
{
    __m512i vl = _mm512_and_si512(vx, va_mask);
    __m512i vr = _mm512_and_si512(_mm512_srlv_epi64(vx, va_bits), vb_mask);
    const __m512i vc2 = _mm512_set1_epi64(static_cast<long long>(0xBF58476D1CE4E5B9ULL));
    const __m512i vc3 = _mm512_set1_epi64(static_cast<long long>(0x94D049BB133111EBULL));
    for (int rnd = 0; rnd < 4; ++rnd) {
        __m512i z1 = _mm512_add_epi64(
            _mm512_xor_si512(vr, vkey),
            _mm512_set1_epi64(static_cast<long long>(0x9E3779B97F4A7C15ULL * static_cast<uint64_t>(2 * rnd + 1))));
        z1 = _mm512_mullo_epi64(_mm512_xor_si512(z1, _mm512_srli_epi64(z1, 30)), vc2);
        z1 = _mm512_mullo_epi64(_mm512_xor_si512(z1, _mm512_srli_epi64(z1, 27)), vc3);
        vl = _mm512_xor_si512(vl, _mm512_and_si512(_mm512_srli_epi64(z1, 32), va_mask));

        __m512i z2 = _mm512_add_epi64(
            _mm512_xor_si512(vl, vrkey),
            _mm512_set1_epi64(static_cast<long long>(0x94D049BB133111EBULL * static_cast<uint64_t>(2 * rnd + 2))));
        z2 = _mm512_mullo_epi64(_mm512_xor_si512(z2, _mm512_srli_epi64(z2, 30)), vc2);
        z2 = _mm512_mullo_epi64(_mm512_xor_si512(z2, _mm512_srli_epi64(z2, 27)), vc3);
        vr = _mm512_xor_si512(vr, _mm512_and_si512(_mm512_srli_epi64(z2, 32), vb_mask));
    }
    return _mm512_or_si512(vl, _mm512_sllv_epi64(vr, va_bits));
}

void avx512_fpe_bijection_batch(
    uint64_t* out_y,
    const uint64_t* in_x,
    const uint64_t* domain,
    const uint32_t* bits,
    const uint64_t* key,
    uint32_t count) noexcept
{
    const __m512i vone = _mm512_set1_epi64(1LL);
    for (uint32_t i = 0u; i < count; i += 8u) {
        const uint32_t rem = count - i;
        const __mmask8 km  = (rem >= 8u) ? 0xFFu : static_cast<__mmask8>((1u << rem) - 1u);
        const __m512i vx    = _mm512_maskz_loadu_epi64(km, in_x + i);
        const __m512i vdom  = _mm512_maskz_loadu_epi64(km, domain + i);
        const __m512i vbits = _mm512_cvtepu32_epi64(_mm256_maskz_loadu_epi32(km, bits + i));
        const __m512i vkey  = _mm512_maskz_loadu_epi64(km, key + i);
        const __m512i vrkey = _mm512_or_si512(_mm512_srli_epi64(vkey, 17), _mm512_slli_epi64(vkey, 47));
        const __m512i va_b  = _mm512_srli_epi64(vbits, 1);
        const __m512i vb_b  = _mm512_sub_epi64(vbits, va_b);
        const __m512i va_m  = _mm512_sub_epi64(_mm512_sllv_epi64(vone, va_b), vone);
        const __m512i vb_m  = _mm512_sub_epi64(_mm512_sllv_epi64(vone, vb_b), vone);

        __m512i vy = avx512_feistel_u64_x8(vx, va_b, va_m, vb_m, vkey, vrkey);
        for (;;) {
            const __mmask8 ge = _mm512_mask_cmpge_epu64_mask(km, vy, vdom);
            if (ge == 0u) break;
            vy = _mm512_mask_mov_epi64(vy, ge, avx512_feistel_u64_x8(vy, va_b, va_m, vb_m, vkey, vrkey));
        }
        _mm512_mask_storeu_epi64(out_y + i, km, vy);
    }
}

inline __m512i avx512_col_aux_hash_x8(__m512i vcol, __m512i vmk) noexcept {
    const __m512i vc0 = _mm512_set1_epi64(static_cast<long long>(0x9E3779B97F4A7C15ULL));
    const __m512i vc1 = _mm512_set1_epi64(static_cast<long long>(0xBF58476D1CE4E5B9ULL));
    const __m512i vc2 = _mm512_set1_epi64(static_cast<long long>(0x94D049BB133111EBULL));
    __m512i z = _mm512_xor_si512(vmk, _mm512_add_epi64(_mm512_mullo_epi64(vcol, vc0), vc1));
    z = _mm512_mullo_epi64(_mm512_xor_si512(z, _mm512_srli_epi64(z, 30)), vc1);
    z = _mm512_mullo_epi64(_mm512_xor_si512(z, _mm512_srli_epi64(z, 27)), vc2);
    return _mm512_xor_si512(z, _mm512_srli_epi64(z, 31));
}

inline uint64_t avx512_hxor_epi64(__m512i v) noexcept {
    const __m256i h256 = _mm256_xor_si256(_mm512_castsi512_si256(v), _mm512_extracti64x4_epi64(v, 1));
    const __m128i h128 = _mm_xor_si128(_mm256_castsi256_si128(h256), _mm256_extracti128_si256(h256, 1));
    const __m128i h64  = _mm_xor_si128(h128, _mm_srli_si128(h128, 8));
    return static_cast<uint64_t>(_mm_cvtsi128_si64(h64));
}

uint64_t avx512_xor_aux_masks_u16(const uint16_t* cols, uint32_t cnt, uint64_t mask_key) noexcept {
    const __m512i vmk = _mm512_set1_epi64(static_cast<long long>(mask_key));
    __m512i vacc      = _mm512_setzero_si512();
    uint32_t i = 0u;
    for (; i + 8u <= cnt; i += 8u) {
        const __m512i vc = _mm512_cvtepu16_epi64(_mm_loadu_si128(reinterpret_cast<const __m128i*>(cols + i)));
        vacc = _mm512_xor_si512(vacc, avx512_col_aux_hash_x8(vc, vmk));
    }
    if (i < cnt) {
        const __mmask8 km = static_cast<__mmask8>((1u << (cnt - i)) - 1u);
        const __m512i vc  = _mm512_cvtepu16_epi64(_mm_maskz_loadu_epi16(km, cols + i));
        vacc = _mm512_mask_xor_epi64(vacc, km, vacc, avx512_col_aux_hash_x8(vc, vmk));
    }
    return avx512_hxor_epi64(vacc);
}

uint64_t avx512_xor_aux_masks_u32(const uint32_t* cols, uint32_t cnt, uint64_t mask_key) noexcept {
    const __m512i vmk = _mm512_set1_epi64(static_cast<long long>(mask_key));
    __m512i vacc      = _mm512_setzero_si512();
    uint32_t i = 0u;
    for (; i + 8u <= cnt; i += 8u) {
        const __m512i vc = _mm512_cvtepu32_epi64(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(cols + i)));
        vacc = _mm512_xor_si512(vacc, avx512_col_aux_hash_x8(vc, vmk));
    }
    if (i < cnt) {
        const __mmask8 km = static_cast<__mmask8>((1u << (cnt - i)) - 1u);
        const __m512i vc  = _mm512_cvtepu32_epi64(_mm256_maskz_loadu_epi32(km, cols + i));
        vacc = _mm512_mask_xor_epi64(vacc, km, vacc, avx512_col_aux_hash_x8(vc, vmk));
    }
    return avx512_hxor_epi64(vacc);
}

inline __m512i avx512_gf24_red48_x8(__m512i vp, __m512i vm24) noexcept {
    const __m512i hi1 = _mm512_srli_epi64(vp, 24);
    const __m512i r1a = _mm512_ternarylogic_epi64(_mm512_and_si512(vp, vm24), hi1, _mm512_slli_epi64(hi1, 1), 0x96);
    const __m512i p1  = _mm512_ternarylogic_epi64(r1a, _mm512_slli_epi64(hi1, 3), _mm512_slli_epi64(hi1, 4), 0x96);
    const __m512i hi2 = _mm512_srli_epi64(p1, 24);
    const __m512i r2a = _mm512_ternarylogic_epi64(_mm512_and_si512(p1, vm24), hi2, _mm512_slli_epi64(hi2, 1), 0x96);
    return _mm512_ternarylogic_epi64(r2a, _mm512_slli_epi64(hi2, 3), _mm512_slli_epi64(hi2, 4), 0x96);
}

#if defined(__GNUC__) || defined(__clang__)
__attribute__((noinline))
#endif
__m512i avx512_cube8_sketch48_x8(uint32_t col_base, uint64_t sketch_key, uint32_t f0_val) noexcept {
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

    // Exact Frobenius squaring v2 = v^2 mod 0x100001B (low register pressure!)
    __m512i vs = vv;
    vs = _mm512_and_si512(_mm512_or_si512(vs, _mm512_slli_epi64(vs, 16)), _mm512_set1_epi64(0x0000FFFF0000FFFFLL));
    vs = _mm512_and_si512(_mm512_or_si512(vs, _mm512_slli_epi64(vs,  8)), _mm512_set1_epi64(0x00FF00FF00FF00FFLL));
    vs = _mm512_and_si512(_mm512_or_si512(vs, _mm512_slli_epi64(vs,  4)), _mm512_set1_epi64(0x0F0F0F0F0F0F0F0FLL));
    vs = _mm512_and_si512(_mm512_or_si512(vs, _mm512_slli_epi64(vs,  2)), _mm512_set1_epi64(0x3333333333333333LL));
    vs = _mm512_and_si512(_mm512_or_si512(vs, _mm512_slli_epi64(vs,  1)), _mm512_set1_epi64(0x5555555555555555LL));
    const __m512i vv2 = avx512_gf24_red48_x8(vs, vm24);

    // Streamed 4-bit-spaced carryless product v3 = v2 * v mod 0x100001B (<= 14 live ZMMs, 0 spills!)
    const __m512i vm4  = _mm512_set1_epi64(0x111111LL);
    const __m512i vml4 = _mm512_set1_epi64(0x11111111111LL);
    const __m512i a0 = _mm512_and_si512(vv2, vm4),                  b0 = _mm512_and_si512(vv, vm4);
    const __m512i a1 = _mm512_and_si512(_mm512_srli_epi64(vv2, 1), vm4), b1 = _mm512_and_si512(_mm512_srli_epi64(vv, 1), vm4);
    const __m512i a2 = _mm512_and_si512(_mm512_srli_epi64(vv2, 2), vm4), b2 = _mm512_and_si512(_mm512_srli_epi64(vv, 2), vm4);
    const __m512i a3 = _mm512_and_si512(_mm512_srli_epi64(vv2, 3), vm4), b3 = _mm512_and_si512(_mm512_srli_epi64(vv, 3), vm4);

    __m512i p48 = _mm512_and_si512(_mm512_mullo_epi64(a0, b0), vml4);
    p48 = _mm512_xor_si512(p48, _mm512_slli_epi64(_mm512_and_si512(_mm512_add_epi64(_mm512_mullo_epi64(a0, b1), _mm512_mullo_epi64(a1, b0)), vml4), 1));
    p48 = _mm512_ternarylogic_epi64(p48,
        _mm512_slli_epi64(_mm512_and_si512(_mm512_add_epi64(_mm512_mullo_epi64(a0, b2), _mm512_mullo_epi64(a1, b1)), vml4), 2),
        _mm512_slli_epi64(_mm512_and_si512(_mm512_mullo_epi64(a2, b0), vml4), 2), 0x96);
    p48 = _mm512_ternarylogic_epi64(p48,
        _mm512_slli_epi64(_mm512_and_si512(_mm512_add_epi64(_mm512_mullo_epi64(a0, b3), _mm512_mullo_epi64(a1, b2)), vml4), 3),
        _mm512_slli_epi64(_mm512_and_si512(_mm512_add_epi64(_mm512_mullo_epi64(a2, b1), _mm512_mullo_epi64(a3, b0)), vml4), 3), 0x96);
    p48 = _mm512_ternarylogic_epi64(p48,
        _mm512_slli_epi64(_mm512_and_si512(_mm512_add_epi64(_mm512_mullo_epi64(a1, b3), _mm512_mullo_epi64(a2, b2)), vml4), 4),
        _mm512_slli_epi64(_mm512_and_si512(_mm512_mullo_epi64(a3, b1), vml4), 4), 0x96);
    p48 = _mm512_ternarylogic_epi64(p48,
        _mm512_slli_epi64(_mm512_and_si512(_mm512_add_epi64(_mm512_mullo_epi64(a2, b3), _mm512_mullo_epi64(a3, b2)), vml4), 5),
        _mm512_slli_epi64(_mm512_and_si512(_mm512_mullo_epi64(a3, b3), vml4), 6), 0x96);

    const __m512i vv3 = avx512_gf24_red48_x8(p48, vm24);
    return _mm512_or_si512(vv, _mm512_slli_epi64(vv3, 24));
}

void avx512_accum_sketch8_tags(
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
    auto scatter_no_free = [&](uint64_t h48, uint32_t col) noexcept {
        const uint64_t tg = total_tag[col];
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
    auto scatter_with_free = [&](uint64_t h48, uint32_t col) noexcept {
        const uint64_t tg = total_tag[col];
        const uint64_t fr = total_free[col];
        if ((tg | fr) == 0ULL) return;
        for (uint32_t bk = 0u; bk < 8u; ++bk) {
            const uint32_t idx = bk * 64u + static_cast<uint32_t>((h48 >> (6u * bk)) & 63ULL);
            bkt_tag[idx]  ^= tg;
            bkt_free[idx] ^= fr;
        }
    };

    uint32_t c = c_beg;
    for (; c + 8u <= c_end; c += 8u) {
        const __m512i vh = avx512_cube8_sketch48_x8(c, sketch_key, f0_val);
        const __m128i x0 = _mm512_castsi512_si128(vh);
        const __m128i x1 = _mm512_extracti32x4_epi32(vh, 1);
        const __m128i x2 = _mm512_extracti32x4_epi32(vh, 2);
        const __m128i x3 = _mm512_extracti32x4_epi32(vh, 3);
        const uint64_t h0 = static_cast<uint64_t>(_mm_cvtsi128_si64(x0)), h1 = static_cast<uint64_t>(_mm_extract_epi64(x0, 1));
        const uint64_t h2 = static_cast<uint64_t>(_mm_cvtsi128_si64(x1)), h3 = static_cast<uint64_t>(_mm_extract_epi64(x1, 1));
        const uint64_t h4 = static_cast<uint64_t>(_mm_cvtsi128_si64(x2)), h5 = static_cast<uint64_t>(_mm_extract_epi64(x2, 1));
        const uint64_t h6 = static_cast<uint64_t>(_mm_cvtsi128_si64(x3)), h7 = static_cast<uint64_t>(_mm_extract_epi64(x3, 1));
        if (!has_free) {
            scatter_no_free(h0, c + 0u); scatter_no_free(h1, c + 1u);
            scatter_no_free(h2, c + 2u); scatter_no_free(h3, c + 3u);
            scatter_no_free(h4, c + 4u); scatter_no_free(h5, c + 5u);
            scatter_no_free(h6, c + 6u); scatter_no_free(h7, c + 7u);
        } else {
            scatter_with_free(h0, c + 0u); scatter_with_free(h1, c + 1u);
            scatter_with_free(h2, c + 2u); scatter_with_free(h3, c + 3u);
            scatter_with_free(h4, c + 4u); scatter_with_free(h5, c + 5u);
            scatter_with_free(h6, c + 6u); scatter_with_free(h7, c + 7u);
        }
    }
    if (c < c_end) {
        wh3_scalar_accum_sketch8_tags(bkt_tag, bkt_free, total_tag, total_free, c, c_end, sketch_key, has_free);
    }
}

template <typename ColIdx>
void avx512_propagate_peel_64b_tmpl(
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
        if (t + 24u < p0_count) {
            __builtin_prefetch(slab_buf + static_cast<size_t>(piv_col[t + 24u]) * 64u, 1, 1);
        }
        const uint32_t d = peel_deg[t];
        if (has_dep_bits != nullptr && ((has_dep_bits[t >> 6] >> (t & 63u)) & 1ULL) == 0ULL) {
            ep += d;
            continue;
        }
        __m512i acc = _mm512_setzero_si512();
        uint32_t i = 0u;
        for (; i + 2u <= d; i += 2u) {
            _mm_prefetch(reinterpret_cast<const char*>(slab_buf + static_cast<size_t>(ep[i + 36u]) * 64u), _MM_HINT_T1);
            _mm_prefetch(reinterpret_cast<const char*>(slab_buf + static_cast<size_t>(ep[i + 37u]) * 64u), _MM_HINT_T1);
            const __m512i s0 = _mm512_load_si512(slab_buf + static_cast<size_t>(ep[i + 0u]) * 64u);
            const __m512i s1 = _mm512_load_si512(slab_buf + static_cast<size_t>(ep[i + 1u]) * 64u);
            acc = _mm512_ternarylogic_epi64(acc, s0, s1, 0x96);
        }
        if (i < d) {
            _mm_prefetch(reinterpret_cast<const char*>(slab_buf + static_cast<size_t>(ep[i + 36u]) * 64u), _MM_HINT_T1);
            acc = _mm512_xor_si512(acc, _mm512_load_si512(slab_buf + static_cast<size_t>(ep[i]) * 64u));
        }
        ep += d;
        _mm512_store_si512(slab_buf + static_cast<size_t>(piv_col[t]) * 64u, acc);
    }
    const __mmask8 km = (w_cnt >= 8u) ? 0xFFu : static_cast<__mmask8>((1u << w_cnt) - 1u);
    const ColIdx* rp = res_edges;
    for (uint32_t k = 0u; k < q_count; ++k) {
        const uint32_t d = res_deg[k];
        __m512i acc = _mm512_setzero_si512();
        uint32_t i = 0u;
        for (; i + 2u <= d; i += 2u) {
            const __m512i s0 = _mm512_load_si512(slab_buf + static_cast<size_t>(rp[i + 0u]) * 64u);
            const __m512i s1 = _mm512_load_si512(slab_buf + static_cast<size_t>(rp[i + 1u]) * 64u);
            acc = _mm512_ternarylogic_epi64(acc, s0, s1, 0x96);
        }
        if (i < d) {
            acc = _mm512_xor_si512(acc, _mm512_load_si512(slab_buf + static_cast<size_t>(rp[i]) * 64u));
        }
        rp += d;
        _mm512_mask_storeu_epi64(work_bres + static_cast<size_t>(k) * bwords + w_off, km, acc);
    }
}

void avx512_propagate_peel_64b_u16(uint8_t* sb, const uint16_t* pc, const uint16_t* pd, const uint16_t* pe, const uint64_t* hd, uint32_t ts, uint32_t p0, const uint16_t* rd, const uint16_t* re, uint32_t qc, uint64_t* wb, uint32_t bw, uint32_t wo, uint32_t wc) noexcept {
    avx512_propagate_peel_64b_tmpl<uint16_t>(sb, pc, pd, pe, hd, ts, p0, rd, re, qc, wb, bw, wo, wc);
}
void avx512_propagate_peel_64b_u32(uint8_t* sb, const uint32_t* pc, const uint16_t* pd, const uint32_t* pe, const uint64_t* hd, uint32_t ts, uint32_t p0, const uint16_t* rd, const uint32_t* re, uint32_t qc, uint64_t* wb, uint32_t bw, uint32_t wo, uint32_t wc) noexcept {
    avx512_propagate_peel_64b_tmpl<uint32_t>(sb, pc, pd, pe, hd, ts, p0, rd, re, qc, wb, bw, wo, wc);
}

inline uint32_t avx512_ctz64_nz(uint64_t x) noexcept {
    return static_cast<uint32_t>(__builtin_ctzll(x));
}

template <typename ColIdx>
void avx512_exec_peel_stage2_tmpl(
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
    if (strip_len == 64u) {
        for (uint32_t t = t_start; t < t_end; ++t) {
            if (t + 48u < t_end) {
                __builtin_prefetch(col_base + static_cast<size_t>(piv_col[t + 20u]) * col_stride, 1, 1);
                const uint32_t r48 = piv_row[t + 48u];
                if (r48 < rx_view.n_rx) {
                    _mm_prefetch(reinterpret_cast<const char*>(rx_view.ptr(r48)), _MM_HINT_T1);
                }
            }
            const uint32_t r = piv_row[t];
            const uint32_t d = peel_deg[t];
            __m512i a0 = (r < rx_view.n_rx) ? _mm512_loadu_si512(rx_view.ptr(r)) : _mm512_setzero_si512();
            uint32_t i = 0u;
            for (; i + 2u <= d; i += 2u) {
                _mm_prefetch(reinterpret_cast<const char*>(col_base + static_cast<size_t>(ep[i + 28u]) * col_stride), _MM_HINT_T1);
                _mm_prefetch(reinterpret_cast<const char*>(col_base + static_cast<size_t>(ep[i + 29u]) * col_stride), _MM_HINT_T1);
                const __m512i s0 = _mm512_loadu_si512(col_base + static_cast<size_t>(ep[i + 0u]) * col_stride);
                const __m512i s1 = _mm512_loadu_si512(col_base + static_cast<size_t>(ep[i + 1u]) * col_stride);
                a0 = _mm512_ternarylogic_epi64(a0, s0, s1, 0x96);
            }
            if (i < d) {
                _mm_prefetch(reinterpret_cast<const char*>(col_base + static_cast<size_t>(ep[i + 28u]) * col_stride), _MM_HINT_T1);
                a0 = _mm512_xor_si512(a0, _mm512_loadu_si512(col_base + static_cast<size_t>(ep[i]) * col_stride));
            }
            ep += d;
            _mm512_storeu_si512(col_base + static_cast<size_t>(piv_col[t]) * col_stride, a0);
        }
        return;
    }
    if (strip_len == 256u) {
        for (uint32_t t = t_start; t < t_end; ++t) {
            if (t + 36u < t_end) {
                __builtin_prefetch(col_base + static_cast<size_t>(piv_col[t + 16u]) * col_stride, 1, 1);
                const uint32_t r36 = piv_row[t + 36u];
                if (r36 < rx_view.n_rx) {
                    const char* pfp = reinterpret_cast<const char*>(rx_view.ptr(r36));
                    _mm_prefetch(pfp +   0, _MM_HINT_T1);
                    _mm_prefetch(pfp +  64, _MM_HINT_T1);
                    _mm_prefetch(pfp + 128, _MM_HINT_T1);
                    _mm_prefetch(pfp + 192, _MM_HINT_T1);
                }
            }
            const uint32_t r = piv_row[t];
            const uint32_t d = peel_deg[t];
            __m512i a0, a1, a2, a3;
            if (r < rx_view.n_rx) {
                const uint8_t* rp = rx_view.ptr(r);
                a0 = _mm512_loadu_si512(rp +   0);
                a1 = _mm512_loadu_si512(rp +  64);
                a2 = _mm512_loadu_si512(rp + 128);
                a3 = _mm512_loadu_si512(rp + 192);
            } else {
                a0 = a1 = a2 = a3 = _mm512_setzero_si512();
            }
            uint32_t i = 0u;
            for (; i + 2u <= d; i += 2u) {
                _mm_prefetch(reinterpret_cast<const char*>(col_base + static_cast<size_t>(ep[i + 20u]) * col_stride), _MM_HINT_T1);
                _mm_prefetch(reinterpret_cast<const char*>(col_base + static_cast<size_t>(ep[i + 21u]) * col_stride), _MM_HINT_T1);
                const uint8_t* s0 = col_base + static_cast<size_t>(ep[i + 0u]) * col_stride;
                const uint8_t* s1 = col_base + static_cast<size_t>(ep[i + 1u]) * col_stride;
                a0 = _mm512_ternarylogic_epi64(a0, _mm512_loadu_si512(s0 +   0), _mm512_loadu_si512(s1 +   0), 0x96);
                a1 = _mm512_ternarylogic_epi64(a1, _mm512_loadu_si512(s0 +  64), _mm512_loadu_si512(s1 +  64), 0x96);
                a2 = _mm512_ternarylogic_epi64(a2, _mm512_loadu_si512(s0 + 128), _mm512_loadu_si512(s1 + 128), 0x96);
                a3 = _mm512_ternarylogic_epi64(a3, _mm512_loadu_si512(s0 + 192), _mm512_loadu_si512(s1 + 192), 0x96);
            }
            if (i < d) {
                const uint8_t* sp = col_base + static_cast<size_t>(ep[i]) * col_stride;
                a0 = _mm512_xor_si512(a0, _mm512_loadu_si512(sp +   0));
                a1 = _mm512_xor_si512(a1, _mm512_loadu_si512(sp +  64));
                a2 = _mm512_xor_si512(a2, _mm512_loadu_si512(sp + 128));
                a3 = _mm512_xor_si512(a3, _mm512_loadu_si512(sp + 192));
            }
            ep += d;
            uint8_t* dp = col_base + static_cast<size_t>(piv_col[t]) * col_stride;
            _mm512_storeu_si512(dp +   0, a0);
            _mm512_storeu_si512(dp +  64, a1);
            _mm512_storeu_si512(dp + 128, a2);
            _mm512_storeu_si512(dp + 192, a3);
        }
        return;
    }
    if (strip_len == 128u) {
        for (uint32_t t = t_start; t < t_end; ++t) {
            if (t + 36u < t_end) {
                __builtin_prefetch(col_base + static_cast<size_t>(piv_col[t + 18u]) * col_stride, 1, 1);
                const uint32_t r36 = piv_row[t + 36u];
                if (r36 < rx_view.n_rx) {
                    const char* pfp = reinterpret_cast<const char*>(rx_view.ptr(r36));
                    _mm_prefetch(pfp +  0, _MM_HINT_T1);
                    _mm_prefetch(pfp + 64, _MM_HINT_T1);
                }
            }
            const uint32_t r = piv_row[t];
            const uint32_t d = peel_deg[t];
            __m512i a0, a1;
            if (r < rx_view.n_rx) {
                const uint8_t* rp = rx_view.ptr(r);
                a0 = _mm512_loadu_si512(rp +  0);
                a1 = _mm512_loadu_si512(rp + 64);
            } else {
                a0 = a1 = _mm512_setzero_si512();
            }
            uint32_t i = 0u;
            for (; i + 2u <= d; i += 2u) {
                _mm_prefetch(reinterpret_cast<const char*>(col_base + static_cast<size_t>(ep[i + 24u]) * col_stride), _MM_HINT_T1);
                _mm_prefetch(reinterpret_cast<const char*>(col_base + static_cast<size_t>(ep[i + 25u]) * col_stride), _MM_HINT_T1);
                const uint8_t* s0 = col_base + static_cast<size_t>(ep[i + 0u]) * col_stride;
                const uint8_t* s1 = col_base + static_cast<size_t>(ep[i + 1u]) * col_stride;
                a0 = _mm512_ternarylogic_epi64(a0, _mm512_loadu_si512(s0 +  0), _mm512_loadu_si512(s1 +  0), 0x96);
                a1 = _mm512_ternarylogic_epi64(a1, _mm512_loadu_si512(s0 + 64), _mm512_loadu_si512(s1 + 64), 0x96);
            }
            if (i < d) {
                const uint8_t* sp = col_base + static_cast<size_t>(ep[i]) * col_stride;
                a0 = _mm512_xor_si512(a0, _mm512_loadu_si512(sp +  0));
                a1 = _mm512_xor_si512(a1, _mm512_loadu_si512(sp + 64));
            }
            ep += d;
            uint8_t* dp = col_base + static_cast<size_t>(piv_col[t]) * col_stride;
            _mm512_storeu_si512(dp +  0, a0);
            _mm512_storeu_si512(dp + 64, a1);
        }
        return;
    }
    if (strip_len == 32u) {
        for (uint32_t t = t_start; t < t_end; ++t) {
            if (t + 44u < t_end) {
                __builtin_prefetch(col_base + static_cast<size_t>(piv_col[t + 18u]) * col_stride, 1, 1);
                const uint32_t r44 = piv_row[t + 44u];
                if (r44 < rx_view.n_rx) {
                    _mm_prefetch(reinterpret_cast<const char*>(rx_view.ptr(r44)), _MM_HINT_T1);
                }
            }
            const uint32_t r = piv_row[t];
            const uint32_t d = peel_deg[t];
            __m256i a0 = (r < rx_view.n_rx)
                ? _mm256_loadu_si256(reinterpret_cast<const __m256i*>(rx_view.ptr(r)))
                : _mm256_setzero_si256();
            uint32_t i = 0u;
            for (; i + 2u <= d; i += 2u) {
                _mm_prefetch(reinterpret_cast<const char*>(col_base + static_cast<size_t>(ep[i + 28u]) * col_stride), _MM_HINT_T1);
                _mm_prefetch(reinterpret_cast<const char*>(col_base + static_cast<size_t>(ep[i + 29u]) * col_stride), _MM_HINT_T1);
                const __m256i s0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(col_base + static_cast<size_t>(ep[i + 0u]) * col_stride));
                const __m256i s1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(col_base + static_cast<size_t>(ep[i + 1u]) * col_stride));
                a0 = _mm256_ternarylogic_epi64(a0, s0, s1, 0x96);
            }
            if (i < d) {
                _mm_prefetch(reinterpret_cast<const char*>(col_base + static_cast<size_t>(ep[i + 28u]) * col_stride), _MM_HINT_T1);
                a0 = _mm256_xor_si256(a0, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(col_base + static_cast<size_t>(ep[i]) * col_stride)));
            }
            ep += d;
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(col_base + static_cast<size_t>(piv_col[t]) * col_stride), a0);
        }
        return;
    }
    if (strip_len < 64u) {
        const __mmask64 km = (strip_len == 0u) ? 0ULL : ((1ULL << strip_len) - 1ULL);
        for (uint32_t t = t_start; t < t_end; ++t) {
            const uint32_t r = piv_row[t];
            const uint32_t d = peel_deg[t];
            __m512i a0 = (r < rx_view.n_rx) ? _mm512_maskz_loadu_epi8(km, rx_view.ptr(r)) : _mm512_setzero_si512();
            uint32_t i = 0u;
            for (; i + 2u <= d; i += 2u) {
                const __m512i s0 = _mm512_maskz_loadu_epi8(km, col_base + static_cast<size_t>(ep[i + 0u]) * col_stride);
                const __m512i s1 = _mm512_maskz_loadu_epi8(km, col_base + static_cast<size_t>(ep[i + 1u]) * col_stride);
                a0 = _mm512_ternarylogic_epi64(a0, s0, s1, 0x96);
            }
            if (i < d) {
                a0 = _mm512_xor_si512(a0, _mm512_maskz_loadu_epi8(km, col_base + static_cast<size_t>(ep[i]) * col_stride));
            }
            ep += d;
            _mm512_mask_storeu_epi8(col_base + static_cast<size_t>(piv_col[t]) * col_stride, km, a0);
        }
        return;
    }
    for (uint32_t t = t_start; t < t_end; ++t) {
        const uint32_t r = piv_row[t];
        const uint32_t d = peel_deg[t];
        uint8_t* dp = col_base + static_cast<size_t>(piv_col[t]) * col_stride;
        if (r < rx_view.n_rx) std::memcpy(dp, rx_view.ptr(r), strip_len);
        else                  std::memset(dp, 0, strip_len);
        for (uint32_t i = 0u; i < d; ++i) {
            avx512_xor_buf(dp, col_base + static_cast<size_t>(ep[i]) * col_stride, strip_len);
        }
        ep += d;
    }
}

void avx512_exec_peel_stage2_u16(uint8_t* cb, size_t cs, const Wh3RxStripView& rv, const uint32_t* pr, const uint16_t* pc, const uint16_t* pd, const uint16_t* pe, uint32_t ts, uint32_t te, size_t sl) noexcept {
    avx512_exec_peel_stage2_tmpl<uint16_t>(cb, cs, rv, pr, pc, pd, pe, ts, te, sl);
}
void avx512_exec_peel_stage2_u32(uint8_t* cb, size_t cs, const Wh3RxStripView& rv, const uint32_t* pr, const uint32_t* pc, const uint16_t* pd, const uint32_t* pe, uint32_t ts, uint32_t te, size_t sl) noexcept {
    avx512_exec_peel_stage2_tmpl<uint32_t>(cb, cs, rv, pr, pc, pd, pe, ts, te, sl);
}

template <typename ColIdx>
void avx512_exec_res_rhs_tmpl(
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
            __m512i a0 = (r < rx_view.n_rx) ? _mm512_loadu_si512(rx_view.ptr(r)) : _mm512_setzero_si512();
            uint32_t j = 0u;
            for (; j + 2u <= d; j += 2u) {
                const __m512i s0 = _mm512_loadu_si512(col_base + static_cast<size_t>(rp[j + 0u]) * col_stride);
                const __m512i s1 = _mm512_loadu_si512(col_base + static_cast<size_t>(rp[j + 1u]) * col_stride);
                a0 = _mm512_ternarylogic_epi64(a0, s0, s1, 0x96);
            }
            if (j < d) a0 = _mm512_xor_si512(a0, _mm512_loadu_si512(col_base + static_cast<size_t>(rp[j]) * col_stride));
            rp += d;
            _mm512_storeu_si512(strip_res + static_cast<size_t>(k) * res_stride, a0);
        }
        return;
    }
    if (strip_len == 256u) {
        for (uint32_t k = 0u; k < q_count; ++k) {
            const uint32_t r = res_rows[k];
            const uint32_t d = res_deg[k];
            __m512i a0, a1, a2, a3;
            if (r < rx_view.n_rx) {
                const uint8_t* rxp = rx_view.ptr(r);
                a0 = _mm512_loadu_si512(rxp +   0);
                a1 = _mm512_loadu_si512(rxp +  64);
                a2 = _mm512_loadu_si512(rxp + 128);
                a3 = _mm512_loadu_si512(rxp + 192);
            } else {
                a0 = a1 = a2 = a3 = _mm512_setzero_si512();
            }
            uint32_t j = 0u;
            for (; j + 2u <= d; j += 2u) {
                const uint8_t* s0 = col_base + static_cast<size_t>(rp[j + 0u]) * col_stride;
                const uint8_t* s1 = col_base + static_cast<size_t>(rp[j + 1u]) * col_stride;
                a0 = _mm512_ternarylogic_epi64(a0, _mm512_loadu_si512(s0 +   0), _mm512_loadu_si512(s1 +   0), 0x96);
                a1 = _mm512_ternarylogic_epi64(a1, _mm512_loadu_si512(s0 +  64), _mm512_loadu_si512(s1 +  64), 0x96);
                a2 = _mm512_ternarylogic_epi64(a2, _mm512_loadu_si512(s0 + 128), _mm512_loadu_si512(s1 + 128), 0x96);
                a3 = _mm512_ternarylogic_epi64(a3, _mm512_loadu_si512(s0 + 192), _mm512_loadu_si512(s1 + 192), 0x96);
            }
            if (j < d) {
                const uint8_t* sp = col_base + static_cast<size_t>(rp[j]) * col_stride;
                a0 = _mm512_xor_si512(a0, _mm512_loadu_si512(sp +   0));
                a1 = _mm512_xor_si512(a1, _mm512_loadu_si512(sp +  64));
                a2 = _mm512_xor_si512(a2, _mm512_loadu_si512(sp + 128));
                a3 = _mm512_xor_si512(a3, _mm512_loadu_si512(sp + 192));
            }
            rp += d;
            uint8_t* dp = strip_res + static_cast<size_t>(k) * res_stride;
            _mm512_storeu_si512(dp +   0, a0);
            _mm512_storeu_si512(dp +  64, a1);
            _mm512_storeu_si512(dp + 128, a2);
            _mm512_storeu_si512(dp + 192, a3);
        }
        return;
    }
    if (strip_len == 128u) {
        for (uint32_t k = 0u; k < q_count; ++k) {
            const uint32_t r = res_rows[k];
            const uint32_t d = res_deg[k];
            __m512i a0, a1;
            if (r < rx_view.n_rx) {
                const uint8_t* rxp = rx_view.ptr(r);
                a0 = _mm512_loadu_si512(rxp +  0);
                a1 = _mm512_loadu_si512(rxp + 64);
            } else {
                a0 = a1 = _mm512_setzero_si512();
            }
            uint32_t j = 0u;
            for (; j + 2u <= d; j += 2u) {
                const uint8_t* s0 = col_base + static_cast<size_t>(rp[j + 0u]) * col_stride;
                const uint8_t* s1 = col_base + static_cast<size_t>(rp[j + 1u]) * col_stride;
                a0 = _mm512_ternarylogic_epi64(a0, _mm512_loadu_si512(s0 +  0), _mm512_loadu_si512(s1 +  0), 0x96);
                a1 = _mm512_ternarylogic_epi64(a1, _mm512_loadu_si512(s0 + 64), _mm512_loadu_si512(s1 + 64), 0x96);
            }
            if (j < d) {
                const uint8_t* sp = col_base + static_cast<size_t>(rp[j]) * col_stride;
                a0 = _mm512_xor_si512(a0, _mm512_loadu_si512(sp +  0));
                a1 = _mm512_xor_si512(a1, _mm512_loadu_si512(sp + 64));
            }
            rp += d;
            uint8_t* dp = strip_res + static_cast<size_t>(k) * res_stride;
            _mm512_storeu_si512(dp +  0, a0);
            _mm512_storeu_si512(dp + 64, a1);
        }
        return;
    }
    if (strip_len == 32u) {
        for (uint32_t k = 0u; k < q_count; ++k) {
            const uint32_t r = res_rows[k];
            const uint32_t d = res_deg[k];
            __m256i a0 = (r < rx_view.n_rx)
                ? _mm256_loadu_si256(reinterpret_cast<const __m256i*>(rx_view.ptr(r)))
                : _mm256_setzero_si256();
            uint32_t j = 0u;
            for (; j + 2u <= d; j += 2u) {
                const __m256i s0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(col_base + static_cast<size_t>(rp[j + 0u]) * col_stride));
                const __m256i s1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(col_base + static_cast<size_t>(rp[j + 1u]) * col_stride));
                a0 = _mm256_ternarylogic_epi64(a0, s0, s1, 0x96);
            }
            if (j < d) a0 = _mm256_xor_si256(a0, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(col_base + static_cast<size_t>(rp[j]) * col_stride)));
            rp += d;
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(strip_res + static_cast<size_t>(k) * res_stride), a0);
        }
        return;
    }
    if (strip_len < 64u) {
        const __mmask64 km = (strip_len == 0u) ? 0ULL : ((1ULL << strip_len) - 1ULL);
        for (uint32_t k = 0u; k < q_count; ++k) {
            const uint32_t r = res_rows[k];
            const uint32_t d = res_deg[k];
            __m512i a0 = (r < rx_view.n_rx) ? _mm512_maskz_loadu_epi8(km, rx_view.ptr(r)) : _mm512_setzero_si512();
            uint32_t j = 0u;
            for (; j + 2u <= d; j += 2u) {
                const __m512i s0 = _mm512_maskz_loadu_epi8(km, col_base + static_cast<size_t>(rp[j + 0u]) * col_stride);
                const __m512i s1 = _mm512_maskz_loadu_epi8(km, col_base + static_cast<size_t>(rp[j + 1u]) * col_stride);
                a0 = _mm512_ternarylogic_epi64(a0, s0, s1, 0x96);
            }
            if (j < d) a0 = _mm512_xor_si512(a0, _mm512_maskz_loadu_epi8(km, col_base + static_cast<size_t>(rp[j]) * col_stride));
            rp += d;
            _mm512_mask_storeu_epi8(strip_res + static_cast<size_t>(k) * res_stride, km, a0);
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
            avx512_xor_buf(dp, col_base + static_cast<size_t>(rp[j]) * col_stride, strip_len);
        }
        rp += d;
    }
}

void avx512_exec_res_rhs_u16(uint8_t* sr, size_t rs, const uint8_t* cb, size_t cs, const Wh3RxStripView& rv, const uint32_t* rr, const uint16_t* rd, const uint16_t* re, uint32_t qc, size_t sl) noexcept {
    avx512_exec_res_rhs_tmpl<uint16_t>(sr, rs, cb, cs, rv, rr, rd, re, qc, sl);
}
void avx512_exec_res_rhs_u32(uint8_t* sr, size_t rs, const uint8_t* cb, size_t cs, const Wh3RxStripView& rv, const uint32_t* rr, const uint16_t* rd, const uint32_t* re, uint32_t qc, size_t sl) noexcept {
    avx512_exec_res_rhs_tmpl<uint32_t>(sr, rs, cb, cs, rv, rr, rd, re, qc, sl);
}

void avx512_accum_sketch8_strip(
    uint8_t* strip_buckets,
    size_t bkt_stride,
    const uint8_t* col_base,
    size_t col_stride,
    uint32_t c_beg,
    uint32_t c_end,
    uint64_t sketch_key,
    size_t strip_len) noexcept
{
    const uint32_t f0_val = wh3_feistel24(0u, sketch_key);
    auto scatter_one = [&](uint64_t h48, uint32_t col) noexcept {
        const uint8_t* sp = col_base + static_cast<size_t>(col) * col_stride;
        if (strip_len == 64u) {
            const __m512i vs = _mm512_loadu_si512(sp);
            #define WH3_SK_BKT64(bk) do { \
                uint8_t* bp = strip_buckets + static_cast<size_t>((bk) * 64u + static_cast<uint32_t>((h48 >> (6u * (bk))) & 63ULL)) * bkt_stride; \
                _mm512_storeu_si512(bp, _mm512_xor_si512(_mm512_loadu_si512(bp), vs)); \
            } while (0)
            WH3_SK_BKT64(0); WH3_SK_BKT64(1); WH3_SK_BKT64(2); WH3_SK_BKT64(3);
            WH3_SK_BKT64(4); WH3_SK_BKT64(5); WH3_SK_BKT64(6); WH3_SK_BKT64(7);
            #undef WH3_SK_BKT64
            return;
        }
        if (strip_len == 256u) {
            const __m512i v0 = _mm512_loadu_si512(sp +   0);
            const __m512i v1 = _mm512_loadu_si512(sp +  64);
            const __m512i v2 = _mm512_loadu_si512(sp + 128);
            const __m512i v3 = _mm512_loadu_si512(sp + 192);
            for (uint32_t bk = 0u; bk < 8u; ++bk) {
                uint8_t* bp = strip_buckets + static_cast<size_t>(bk * 64u + static_cast<uint32_t>((h48 >> (6u * bk)) & 63ULL)) * bkt_stride;
                _mm512_storeu_si512(bp +   0, _mm512_xor_si512(_mm512_loadu_si512(bp +   0), v0));
                _mm512_storeu_si512(bp +  64, _mm512_xor_si512(_mm512_loadu_si512(bp +  64), v1));
                _mm512_storeu_si512(bp + 128, _mm512_xor_si512(_mm512_loadu_si512(bp + 128), v2));
                _mm512_storeu_si512(bp + 192, _mm512_xor_si512(_mm512_loadu_si512(bp + 192), v3));
            }
            return;
        }
        if (strip_len == 128u) {
            const __m512i v0 = _mm512_loadu_si512(sp +  0);
            const __m512i v1 = _mm512_loadu_si512(sp + 64);
            for (uint32_t bk = 0u; bk < 8u; ++bk) {
                uint8_t* bp = strip_buckets + static_cast<size_t>(bk * 64u + static_cast<uint32_t>((h48 >> (6u * bk)) & 63ULL)) * bkt_stride;
                _mm512_storeu_si512(bp +  0, _mm512_xor_si512(_mm512_loadu_si512(bp +  0), v0));
                _mm512_storeu_si512(bp + 64, _mm512_xor_si512(_mm512_loadu_si512(bp + 64), v1));
            }
            return;
        }
        for (uint32_t bk = 0u; bk < 8u; ++bk) {
            uint8_t* bp = strip_buckets + static_cast<size_t>(bk * 64u + static_cast<uint32_t>((h48 >> (6u * bk)) & 63ULL)) * bkt_stride;
            avx512_xor_buf(bp, sp, strip_len);
        }
    };

    uint32_t c = c_beg;
    for (; c + 8u <= c_end; c += 8u) {
        const __m512i vh = avx512_cube8_sketch48_x8(c, sketch_key, f0_val);
        const __m128i x0 = _mm512_castsi512_si128(vh);
        const __m128i x1 = _mm512_extracti32x4_epi32(vh, 1);
        const __m128i x2 = _mm512_extracti32x4_epi32(vh, 2);
        const __m128i x3 = _mm512_extracti32x4_epi32(vh, 3);
        const uint64_t h0 = static_cast<uint64_t>(_mm_cvtsi128_si64(x0)), h1 = static_cast<uint64_t>(_mm_extract_epi64(x0, 1));
        const uint64_t h2 = static_cast<uint64_t>(_mm_cvtsi128_si64(x1)), h3 = static_cast<uint64_t>(_mm_extract_epi64(x1, 1));
        const uint64_t h4 = static_cast<uint64_t>(_mm_cvtsi128_si64(x2)), h5 = static_cast<uint64_t>(_mm_extract_epi64(x2, 1));
        const uint64_t h6 = static_cast<uint64_t>(_mm_cvtsi128_si64(x3)), h7 = static_cast<uint64_t>(_mm_extract_epi64(x3, 1));
        scatter_one(h0, c + 0u); scatter_one(h1, c + 1u);
        scatter_one(h2, c + 2u); scatter_one(h3, c + 3u);
        scatter_one(h4, c + 4u); scatter_one(h5, c + 5u);
        scatter_one(h6, c + 6u); scatter_one(h7, c + 7u);
    }
    for (; c < c_end; ++c) {
        scatter_one(wh3_cube8_sketch48(c, sketch_key), c);
    }
}

#if defined(__GNUC__) || defined(__clang__)
__attribute__((noinline))
#endif
__m512i avx512_col_aux_hash_batch8(uint32_t col_base, uint64_t mask_key, const uint64_t* total_tag) noexcept {
    const __m512i vmk  = _mm512_set1_epi64(static_cast<long long>(mask_key));
    const __m512i vcol = _mm512_add_epi64(_mm512_set1_epi64(static_cast<long long>(col_base)), _mm512_setr_epi64(0, 1, 2, 3, 4, 5, 6, 7));
    const __m512i vh   = avx512_col_aux_hash_x8(vcol, vmk);
    return (total_tag != nullptr) ? _mm512_xor_si512(vh, _mm512_loadu_si512(total_tag + col_base)) : vh;
}

#if defined(__GNUC__) || defined(__clang__)
__attribute__((always_inline))
#endif
inline void avx512_fin_enc_col64(
    uint8_t* dst,
    const uint8_t* src_or_null,
    uint64_t fr_mask,
    const uint8_t* x_free_base,
    const uint8_t* tag_table_16x16,
    size_t sc,
    uint64_t fused_mask,
    bool nt_store = false) noexcept
{
    __m512i a0 = (src_or_null != nullptr) ? _mm512_loadu_si512(src_or_null) : _mm512_setzero_si512();
    while (fr_mask != 0ULL) {
        a0 = _mm512_xor_si512(a0, _mm512_loadu_si512(x_free_base + static_cast<size_t>(avx512_ctz64_nz(fr_mask)) * sc));
        fr_mask &= (fr_mask - 1ULL);
    }
    a0 = avx512_fold_tag16x16_zmm(a0, fused_mask, tag_table_16x16, sc, 0u);
    if (nt_store) _mm512_stream_si512(reinterpret_cast<__m512i*>(dst), a0);
    else          _mm512_storeu_si512(dst, a0);
}

#if defined(__GNUC__) || defined(__clang__)
__attribute__((always_inline))
#endif
inline void avx512_fin_enc_col256(
    uint8_t* dst,
    const uint8_t* src_or_null,
    uint64_t fr_mask,
    const uint8_t* x_free_base,
    const uint8_t* tag_table_16x16,
    size_t sc,
    uint64_t fused_mask,
    bool nt_store = false) noexcept
{
    __m512i a0, a1, a2, a3;
    if (src_or_null != nullptr) {
        a0 = _mm512_loadu_si512(src_or_null +   0);
        a1 = _mm512_loadu_si512(src_or_null +  64);
        a2 = _mm512_loadu_si512(src_or_null + 128);
        a3 = _mm512_loadu_si512(src_or_null + 192);
    } else {
        a0 = a1 = a2 = a3 = _mm512_setzero_si512();
    }
    while (fr_mask != 0ULL) {
        const uint8_t* fp = x_free_base + static_cast<size_t>(avx512_ctz64_nz(fr_mask)) * sc;
        a0 = _mm512_xor_si512(a0, _mm512_loadu_si512(fp +   0));
        a1 = _mm512_xor_si512(a1, _mm512_loadu_si512(fp +  64));
        a2 = _mm512_xor_si512(a2, _mm512_loadu_si512(fp + 128));
        a3 = _mm512_xor_si512(a3, _mm512_loadu_si512(fp + 192));
        fr_mask &= (fr_mask - 1ULL);
    }
    a0 = avx512_fold_tag16x16_zmm(a0, fused_mask, tag_table_16x16, sc,   0u);
    a1 = avx512_fold_tag16x16_zmm(a1, fused_mask, tag_table_16x16, sc,  64u);
    a2 = avx512_fold_tag16x16_zmm(a2, fused_mask, tag_table_16x16, sc, 128u);
    a3 = avx512_fold_tag16x16_zmm(a3, fused_mask, tag_table_16x16, sc, 192u);
    if (nt_store) {
        _mm512_stream_si512(reinterpret_cast<__m512i*>(dst +   0), a0);
        _mm512_stream_si512(reinterpret_cast<__m512i*>(dst +  64), a1);
        _mm512_stream_si512(reinterpret_cast<__m512i*>(dst + 128), a2);
        _mm512_stream_si512(reinterpret_cast<__m512i*>(dst + 192), a3);
    } else {
        _mm512_storeu_si512(dst +   0, a0);
        _mm512_storeu_si512(dst +  64, a1);
        _mm512_storeu_si512(dst + 128, a2);
        _mm512_storeu_si512(dst + 192, a3);
    }
}

#if defined(__GNUC__) || defined(__clang__)
__attribute__((always_inline))
#endif
inline void avx512_fin_enc_col128(
    uint8_t* dst,
    const uint8_t* src_or_null,
    uint64_t fr_mask,
    const uint8_t* x_free_base,
    const uint8_t* tag_table_16x16,
    size_t sc,
    uint64_t fused_mask,
    bool nt_store = false) noexcept
{
    __m512i a0, a1;
    if (src_or_null != nullptr) {
        a0 = _mm512_loadu_si512(src_or_null +  0);
        a1 = _mm512_loadu_si512(src_or_null + 64);
    } else {
        a0 = a1 = _mm512_setzero_si512();
    }
    while (fr_mask != 0ULL) {
        const uint8_t* fp = x_free_base + static_cast<size_t>(avx512_ctz64_nz(fr_mask)) * sc;
        a0 = _mm512_xor_si512(a0, _mm512_loadu_si512(fp +  0));
        a1 = _mm512_xor_si512(a1, _mm512_loadu_si512(fp + 64));
        fr_mask &= (fr_mask - 1ULL);
    }
    a0 = avx512_fold_tag16x16_zmm(a0, fused_mask, tag_table_16x16, sc,  0u);
    a1 = avx512_fold_tag16x16_zmm(a1, fused_mask, tag_table_16x16, sc, 64u);
    if (nt_store) {
        _mm512_stream_si512(reinterpret_cast<__m512i*>(dst +  0), a0);
        _mm512_stream_si512(reinterpret_cast<__m512i*>(dst + 64), a1);
    } else {
        _mm512_storeu_si512(dst +  0, a0);
        _mm512_storeu_si512(dst + 64, a1);
    }
}

void avx512_finalize_enc_cols(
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
    const bool use_nt = ((c_end - c_beg) >= 8192u) &&
                        (((reinterpret_cast<uintptr_t>(enc_col_base) | block_bytes) & 63u) == 0u) &&
                        (enc_col_base != src_col_base);
    if (strip_len == 64u) {
        uint32_t c = c_beg;
        for (; c + 8u <= c_end; c += 8u) {
            const __m512i vm = avx512_col_aux_hash_batch8(c, mask_key, total_tag);
            const __m128i x0 = _mm512_castsi512_si128(vm);
            const __m128i x1 = _mm512_extracti32x4_epi32(vm, 1);
            const __m128i x2 = _mm512_extracti32x4_epi32(vm, 2);
            const __m128i x3 = _mm512_extracti32x4_epi32(vm, 3);
            const uint64_t m0 = static_cast<uint64_t>(_mm_cvtsi128_si64(x0)), m1 = static_cast<uint64_t>(_mm_extract_epi64(x0, 1));
            const uint64_t m2 = static_cast<uint64_t>(_mm_cvtsi128_si64(x1)), m3 = static_cast<uint64_t>(_mm_extract_epi64(x1, 1));
            const uint64_t m4 = static_cast<uint64_t>(_mm_cvtsi128_si64(x2)), m5 = static_cast<uint64_t>(_mm_extract_epi64(x2, 1));
            const uint64_t m6 = static_cast<uint64_t>(_mm_cvtsi128_si64(x3)), m7 = static_cast<uint64_t>(_mm_extract_epi64(x3, 1));
            #define WH3_FIN64_LANE(d, mv) avx512_fin_enc_col64( \
                enc_col_base + static_cast<size_t>(c + (d)) * block_bytes, \
                (total_tag != nullptr) ? (src_col_base + static_cast<size_t>(c + (d)) * src_col_stride) : nullptr, \
                (has_free && total_tag != nullptr) ? total_free[c + (d)] : 0ULL, \
                x_free_base, tag_table_16x16, sc, (mv), use_nt)
            WH3_FIN64_LANE(0u, m0); WH3_FIN64_LANE(1u, m1);
            WH3_FIN64_LANE(2u, m2); WH3_FIN64_LANE(3u, m3);
            WH3_FIN64_LANE(4u, m4); WH3_FIN64_LANE(5u, m5);
            WH3_FIN64_LANE(6u, m6); WH3_FIN64_LANE(7u, m7);
            #undef WH3_FIN64_LANE
        }
        for (; c < c_end; ++c) {
            const uint64_t mv = ((total_tag != nullptr) ? total_tag[c] : 0ULL) ^ wh3_col_aux_mask64(mask_key, c);
            avx512_fin_enc_col64(
                enc_col_base + static_cast<size_t>(c) * block_bytes,
                (total_tag != nullptr) ? (src_col_base + static_cast<size_t>(c) * src_col_stride) : nullptr,
                (has_free && total_tag != nullptr) ? total_free[c] : 0ULL,
                x_free_base, tag_table_16x16, sc, mv, use_nt);
        }
        if (use_nt) _mm_sfence();
        return;
    }
    if (strip_len == 256u) {
        uint32_t c = c_beg;
        for (; c + 8u <= c_end; c += 8u) {
            const __m512i vm = avx512_col_aux_hash_batch8(c, mask_key, total_tag);
            const __m128i x0 = _mm512_castsi512_si128(vm);
            const __m128i x1 = _mm512_extracti32x4_epi32(vm, 1);
            const __m128i x2 = _mm512_extracti32x4_epi32(vm, 2);
            const __m128i x3 = _mm512_extracti32x4_epi32(vm, 3);
            const uint64_t m0 = static_cast<uint64_t>(_mm_cvtsi128_si64(x0)), m1 = static_cast<uint64_t>(_mm_extract_epi64(x0, 1));
            const uint64_t m2 = static_cast<uint64_t>(_mm_cvtsi128_si64(x1)), m3 = static_cast<uint64_t>(_mm_extract_epi64(x1, 1));
            const uint64_t m4 = static_cast<uint64_t>(_mm_cvtsi128_si64(x2)), m5 = static_cast<uint64_t>(_mm_extract_epi64(x2, 1));
            const uint64_t m6 = static_cast<uint64_t>(_mm_cvtsi128_si64(x3)), m7 = static_cast<uint64_t>(_mm_extract_epi64(x3, 1));
            #define WH3_FIN256_LANE(d, mv) avx512_fin_enc_col256( \
                enc_col_base + static_cast<size_t>(c + (d)) * block_bytes, \
                (total_tag != nullptr) ? (src_col_base + static_cast<size_t>(c + (d)) * src_col_stride) : nullptr, \
                (has_free && total_tag != nullptr) ? total_free[c + (d)] : 0ULL, \
                x_free_base, tag_table_16x16, sc, (mv), use_nt)
            WH3_FIN256_LANE(0u, m0); WH3_FIN256_LANE(1u, m1);
            WH3_FIN256_LANE(2u, m2); WH3_FIN256_LANE(3u, m3);
            WH3_FIN256_LANE(4u, m4); WH3_FIN256_LANE(5u, m5);
            WH3_FIN256_LANE(6u, m6); WH3_FIN256_LANE(7u, m7);
            #undef WH3_FIN256_LANE
        }
        for (; c < c_end; ++c) {
            const uint64_t mv = ((total_tag != nullptr) ? total_tag[c] : 0ULL) ^ wh3_col_aux_mask64(mask_key, c);
            avx512_fin_enc_col256(
                enc_col_base + static_cast<size_t>(c) * block_bytes,
                (total_tag != nullptr) ? (src_col_base + static_cast<size_t>(c) * src_col_stride) : nullptr,
                (has_free && total_tag != nullptr) ? total_free[c] : 0ULL,
                x_free_base, tag_table_16x16, sc, mv, use_nt);
        }
        if (use_nt) _mm_sfence();
        return;
    }
    if (strip_len == 128u) {
        uint32_t c = c_beg;
        for (; c + 8u <= c_end; c += 8u) {
            const __m512i vm = avx512_col_aux_hash_batch8(c, mask_key, total_tag);
            const __m128i x0 = _mm512_castsi512_si128(vm);
            const __m128i x1 = _mm512_extracti32x4_epi32(vm, 1);
            const __m128i x2 = _mm512_extracti32x4_epi32(vm, 2);
            const __m128i x3 = _mm512_extracti32x4_epi32(vm, 3);
            const uint64_t m0 = static_cast<uint64_t>(_mm_cvtsi128_si64(x0)), m1 = static_cast<uint64_t>(_mm_extract_epi64(x0, 1));
            const uint64_t m2 = static_cast<uint64_t>(_mm_cvtsi128_si64(x1)), m3 = static_cast<uint64_t>(_mm_extract_epi64(x1, 1));
            const uint64_t m4 = static_cast<uint64_t>(_mm_cvtsi128_si64(x2)), m5 = static_cast<uint64_t>(_mm_extract_epi64(x2, 1));
            const uint64_t m6 = static_cast<uint64_t>(_mm_cvtsi128_si64(x3)), m7 = static_cast<uint64_t>(_mm_extract_epi64(x3, 1));
            #define WH3_FIN128_LANE(d, mv) avx512_fin_enc_col128( \
                enc_col_base + static_cast<size_t>(c + (d)) * block_bytes, \
                (total_tag != nullptr) ? (src_col_base + static_cast<size_t>(c + (d)) * src_col_stride) : nullptr, \
                (has_free && total_tag != nullptr) ? total_free[c + (d)] : 0ULL, \
                x_free_base, tag_table_16x16, sc, (mv), use_nt)
            WH3_FIN128_LANE(0u, m0); WH3_FIN128_LANE(1u, m1);
            WH3_FIN128_LANE(2u, m2); WH3_FIN128_LANE(3u, m3);
            WH3_FIN128_LANE(4u, m4); WH3_FIN128_LANE(5u, m5);
            WH3_FIN128_LANE(6u, m6); WH3_FIN128_LANE(7u, m7);
            #undef WH3_FIN128_LANE
        }
        for (; c < c_end; ++c) {
            const uint64_t mv = ((total_tag != nullptr) ? total_tag[c] : 0ULL) ^ wh3_col_aux_mask64(mask_key, c);
            avx512_fin_enc_col128(
                enc_col_base + static_cast<size_t>(c) * block_bytes,
                (total_tag != nullptr) ? (src_col_base + static_cast<size_t>(c) * src_col_stride) : nullptr,
                (has_free && total_tag != nullptr) ? total_free[c] : 0ULL,
                x_free_base, tag_table_16x16, sc, mv, use_nt);
        }
        if (use_nt) _mm_sfence();
        return;
    }

    for (uint32_t c = c_beg; c < c_end; ++c) {
        const uint64_t mv = ((total_tag != nullptr) ? total_tag[c] : 0ULL) ^ wh3_col_aux_mask64(mask_key, c);
        uint8_t* dst = enc_col_base + static_cast<size_t>(c) * block_bytes;
        if (strip_len < 64u) {
            const __mmask64 km = (strip_len == 0u) ? 0ULL : ((1ULL << strip_len) - 1ULL);
            __m512i a0 = (total_tag != nullptr)
                ? _mm512_maskz_loadu_epi8(km, src_col_base + static_cast<size_t>(c) * src_col_stride)
                : _mm512_setzero_si512();
            if (has_free && total_tag != nullptr) {
                uint64_t fr = total_free[c];
                while (fr != 0ULL) {
                    a0 = _mm512_xor_si512(a0, _mm512_maskz_loadu_epi8(km, x_free_base + static_cast<size_t>(avx512_ctz64_nz(fr)) * sc));
                    fr &= (fr - 1ULL);
                }
            }
            a0 = avx512_fold_tag16x16_maskz(a0, km, mv, tag_table_16x16, sc, 0u);
            _mm512_mask_storeu_epi8(dst, km, a0);
            continue;
        }
        if (total_tag == nullptr) {
            std::memset(dst, 0, strip_len);
        } else {
            const uint8_t* src = src_col_base + static_cast<size_t>(c) * src_col_stride;
            if (dst != src) std::memcpy(dst, src, strip_len);
            if (has_free) {
                uint64_t fr = total_free[c];
                while (fr != 0ULL) {
                    avx512_xor_buf(dst, x_free_base + static_cast<size_t>(avx512_ctz64_nz(fr)) * sc, strip_len);
                    fr &= (fr - 1ULL);
                }
            }
        }
        avx512_apply_tag64_table(dst, mv, tag_table_16x16, sc, strip_len);
    }
}

template <typename ColIdx>
void avx512_finalize_dec_out_tmpl(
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
    const bool use_nt = ((idx_end - idx_beg) >= 2048u) &&
                        (((reinterpret_cast<uintptr_t>(out_blocks_base) | block_bytes) & 63u) == 0u);
    if (strip_len == 64u) {
        for (uint32_t idx = idx_beg; idx < idx_end; ++idx) {
            if (!use_nt && idx + 4u < idx_end) {
                __builtin_prefetch(out_blocks_base + static_cast<size_t>(miss_sys_ids[idx + 4u]) * block_bytes, 1, 1);
            }
            if (idx + 3u < idx_end) {
                const uint32_t pfb = miss_tap_off[idx + 3u];
                const uint32_t pfe = miss_tap_off[idx + 4u];
                for (uint32_t pe = pfb; pe < pfe; ++pe) {
                    _mm_prefetch(reinterpret_cast<const char*>(col_base + static_cast<size_t>(miss_tap_cols[pe]) * col_stride), _MM_HINT_T1);
                }
            }
            uint8_t* dst = out_blocks_base + static_cast<size_t>(miss_sys_ids[idx]) * block_bytes;
            const uint32_t tbeg = miss_tap_off[idx];
            const uint32_t tend = miss_tap_off[idx + 1u];
            __m512i a0 = _mm512_setzero_si512();
            uint32_t e = tbeg;
            for (; e + 2u <= tend; e += 2u) {
                const __m512i s0 = _mm512_loadu_si512(col_base + static_cast<size_t>(miss_tap_cols[e + 0u]) * col_stride);
                const __m512i s1 = _mm512_loadu_si512(col_base + static_cast<size_t>(miss_tap_cols[e + 1u]) * col_stride);
                a0 = _mm512_ternarylogic_epi64(a0, s0, s1, 0x96);
            }
            if (e < tend) {
                a0 = _mm512_xor_si512(a0, _mm512_loadu_si512(col_base + static_cast<size_t>(miss_tap_cols[e]) * col_stride));
            }
            if (has_free) {
                uint64_t fr = miss_fused_free[idx];
                while (fr != 0ULL) {
                    a0 = _mm512_xor_si512(a0, _mm512_loadu_si512(x_free_base + static_cast<size_t>(avx512_ctz64_nz(fr)) * sc));
                    fr &= (fr - 1ULL);
                }
            }
            a0 = avx512_fold_tag16x16_zmm(a0, miss_fused_tag[idx], tag_table_16x16, sc, 0u);
            if (use_nt) _mm512_stream_si512(reinterpret_cast<__m512i*>(dst), a0);
            else        _mm512_storeu_si512(dst, a0);
        }
        if (use_nt) _mm_sfence();
        return;
    }
    if (strip_len == 128u) {
        for (uint32_t idx = idx_beg; idx < idx_end; ++idx) {
            if (!use_nt && idx + 4u < idx_end) {
                __builtin_prefetch(out_blocks_base + static_cast<size_t>(miss_sys_ids[idx + 4u]) * block_bytes, 1, 1);
            }
            if (idx + 2u < idx_end) {
                const uint32_t pfb = miss_tap_off[idx + 2u];
                const uint32_t pfe = miss_tap_off[idx + 3u];
                for (uint32_t pe = pfb; pe < pfe; ++pe) {
                    _mm_prefetch(reinterpret_cast<const char*>(col_base + static_cast<size_t>(miss_tap_cols[pe]) * col_stride), _MM_HINT_T1);
                }
            }
            uint8_t* dst = out_blocks_base + static_cast<size_t>(miss_sys_ids[idx]) * block_bytes;
            const uint32_t tbeg = miss_tap_off[idx];
            const uint32_t tend = miss_tap_off[idx + 1u];
            __m512i a0 = _mm512_setzero_si512(), a1 = _mm512_setzero_si512();
            uint32_t e = tbeg;
            for (; e + 2u <= tend; e += 2u) {
                const uint8_t* s0 = col_base + static_cast<size_t>(miss_tap_cols[e + 0u]) * col_stride;
                const uint8_t* s1 = col_base + static_cast<size_t>(miss_tap_cols[e + 1u]) * col_stride;
                a0 = _mm512_ternarylogic_epi64(a0, _mm512_loadu_si512(s0 +  0), _mm512_loadu_si512(s1 +  0), 0x96);
                a1 = _mm512_ternarylogic_epi64(a1, _mm512_loadu_si512(s0 + 64), _mm512_loadu_si512(s1 + 64), 0x96);
            }
            if (e < tend) {
                const uint8_t* sp = col_base + static_cast<size_t>(miss_tap_cols[e]) * col_stride;
                a0 = _mm512_xor_si512(a0, _mm512_loadu_si512(sp +  0));
                a1 = _mm512_xor_si512(a1, _mm512_loadu_si512(sp + 64));
            }
            if (has_free) {
                uint64_t fr = miss_fused_free[idx];
                while (fr != 0ULL) {
                    const uint8_t* fp = x_free_base + static_cast<size_t>(avx512_ctz64_nz(fr)) * sc;
                    a0 = _mm512_xor_si512(a0, _mm512_loadu_si512(fp +  0));
                    a1 = _mm512_xor_si512(a1, _mm512_loadu_si512(fp + 64));
                    fr &= (fr - 1ULL);
                }
            }
            const uint64_t mv = miss_fused_tag[idx];
            a0 = avx512_fold_tag16x16_zmm(a0, mv, tag_table_16x16, sc,  0u);
            a1 = avx512_fold_tag16x16_zmm(a1, mv, tag_table_16x16, sc, 64u);
            if (use_nt) {
                _mm512_stream_si512(reinterpret_cast<__m512i*>(dst +  0), a0);
                _mm512_stream_si512(reinterpret_cast<__m512i*>(dst + 64), a1);
            } else {
                _mm512_storeu_si512(dst +  0, a0);
                _mm512_storeu_si512(dst + 64, a1);
            }
        }
        if (use_nt) _mm_sfence();
        return;
    }
    if (strip_len == 256u) {
        for (uint32_t idx = idx_beg; idx < idx_end; ++idx) {
            if (!use_nt && idx + 4u < idx_end) {
                __builtin_prefetch(out_blocks_base + static_cast<size_t>(miss_sys_ids[idx + 4u]) * block_bytes, 1, 1);
            }
            if (idx + 2u < idx_end) {
                const uint32_t pfb = miss_tap_off[idx + 2u];
                const uint32_t pfe = miss_tap_off[idx + 3u];
                for (uint32_t pe = pfb; pe < pfe; ++pe) {
                    _mm_prefetch(reinterpret_cast<const char*>(col_base + static_cast<size_t>(miss_tap_cols[pe]) * col_stride), _MM_HINT_T1);
                }
            }
            uint8_t* dst = out_blocks_base + static_cast<size_t>(miss_sys_ids[idx]) * block_bytes;
            const uint32_t tbeg = miss_tap_off[idx];
            const uint32_t tend = miss_tap_off[idx + 1u];
            __m512i a0 = _mm512_setzero_si512(), a1 = _mm512_setzero_si512();
            __m512i a2 = _mm512_setzero_si512(), a3 = _mm512_setzero_si512();
            uint32_t e = tbeg;
            for (; e + 2u <= tend; e += 2u) {
                const uint8_t* s0 = col_base + static_cast<size_t>(miss_tap_cols[e + 0u]) * col_stride;
                const uint8_t* s1 = col_base + static_cast<size_t>(miss_tap_cols[e + 1u]) * col_stride;
                a0 = _mm512_ternarylogic_epi64(a0, _mm512_loadu_si512(s0 +   0), _mm512_loadu_si512(s1 +   0), 0x96);
                a1 = _mm512_ternarylogic_epi64(a1, _mm512_loadu_si512(s0 +  64), _mm512_loadu_si512(s1 +  64), 0x96);
                a2 = _mm512_ternarylogic_epi64(a2, _mm512_loadu_si512(s0 + 128), _mm512_loadu_si512(s1 + 128), 0x96);
                a3 = _mm512_ternarylogic_epi64(a3, _mm512_loadu_si512(s0 + 192), _mm512_loadu_si512(s1 + 192), 0x96);
            }
            if (e < tend) {
                const uint8_t* sp = col_base + static_cast<size_t>(miss_tap_cols[e]) * col_stride;
                a0 = _mm512_xor_si512(a0, _mm512_loadu_si512(sp +   0));
                a1 = _mm512_xor_si512(a1, _mm512_loadu_si512(sp +  64));
                a2 = _mm512_xor_si512(a2, _mm512_loadu_si512(sp + 128));
                a3 = _mm512_xor_si512(a3, _mm512_loadu_si512(sp + 192));
            }
            if (has_free) {
                uint64_t fr = miss_fused_free[idx];
                while (fr != 0ULL) {
                    const uint8_t* fp = x_free_base + static_cast<size_t>(avx512_ctz64_nz(fr)) * sc;
                    a0 = _mm512_xor_si512(a0, _mm512_loadu_si512(fp +   0));
                    a1 = _mm512_xor_si512(a1, _mm512_loadu_si512(fp +  64));
                    a2 = _mm512_xor_si512(a2, _mm512_loadu_si512(fp + 128));
                    a3 = _mm512_xor_si512(a3, _mm512_loadu_si512(fp + 192));
                    fr &= (fr - 1ULL);
                }
            }
            const uint64_t mv = miss_fused_tag[idx];
            a0 = avx512_fold_tag16x16_zmm(a0, mv, tag_table_16x16, sc,   0u);
            a1 = avx512_fold_tag16x16_zmm(a1, mv, tag_table_16x16, sc,  64u);
            a2 = avx512_fold_tag16x16_zmm(a2, mv, tag_table_16x16, sc, 128u);
            a3 = avx512_fold_tag16x16_zmm(a3, mv, tag_table_16x16, sc, 192u);
            if (use_nt) {
                _mm512_stream_si512(reinterpret_cast<__m512i*>(dst +   0), a0);
                _mm512_stream_si512(reinterpret_cast<__m512i*>(dst +  64), a1);
                _mm512_stream_si512(reinterpret_cast<__m512i*>(dst + 128), a2);
                _mm512_stream_si512(reinterpret_cast<__m512i*>(dst + 192), a3);
            } else {
                _mm512_storeu_si512(dst +   0, a0);
                _mm512_storeu_si512(dst +  64, a1);
                _mm512_storeu_si512(dst + 128, a2);
                _mm512_storeu_si512(dst + 192, a3);
            }
        }
        if (use_nt) _mm_sfence();
        return;
    }
    if (strip_len == 32u) {
        for (uint32_t idx = idx_beg; idx < idx_end; ++idx) {
            if (idx + 3u < idx_end) {
                const uint32_t pfb = miss_tap_off[idx + 3u];
                const uint32_t pfe = miss_tap_off[idx + 4u];
                for (uint32_t pe = pfb; pe < pfe; ++pe) {
                    _mm_prefetch(reinterpret_cast<const char*>(col_base + static_cast<size_t>(miss_tap_cols[pe]) * col_stride), _MM_HINT_T1);
                }
            }
            uint8_t* dst = out_blocks_base + static_cast<size_t>(miss_sys_ids[idx]) * block_bytes;
            const uint32_t tbeg = miss_tap_off[idx];
            const uint32_t tend = miss_tap_off[idx + 1u];
            __m256i a0 = _mm256_setzero_si256();
            uint32_t e = tbeg;
            for (; e + 2u <= tend; e += 2u) {
                const __m256i s0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(col_base + static_cast<size_t>(miss_tap_cols[e + 0u]) * col_stride));
                const __m256i s1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(col_base + static_cast<size_t>(miss_tap_cols[e + 1u]) * col_stride));
                a0 = _mm256_ternarylogic_epi64(a0, s0, s1, 0x96);
            }
            if (e < tend) {
                a0 = _mm256_xor_si256(a0, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(col_base + static_cast<size_t>(miss_tap_cols[e]) * col_stride)));
            }
            if (has_free) {
                uint64_t fr = miss_fused_free[idx];
                while (fr != 0ULL) {
                    a0 = _mm256_xor_si256(a0, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(x_free_base + static_cast<size_t>(avx512_ctz64_nz(fr)) * sc)));
                    fr &= (fr - 1ULL);
                }
            }
            a0 = avx512_fold_tag16x16_ymm(a0, miss_fused_tag[idx], tag_table_16x16, sc);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst), a0);
        }
        return;
    }
    if (strip_len < 64u) {
        const __mmask64 km = (strip_len == 0u) ? 0ULL : ((1ULL << strip_len) - 1ULL);
        for (uint32_t idx = idx_beg; idx < idx_end; ++idx) {
            uint8_t* dst = out_blocks_base + static_cast<size_t>(miss_sys_ids[idx]) * block_bytes;
            const uint32_t tbeg = miss_tap_off[idx];
            const uint32_t tend = miss_tap_off[idx + 1u];
            __m512i a0 = _mm512_setzero_si512();
            uint32_t e = tbeg;
            for (; e + 2u <= tend; e += 2u) {
                const __m512i s0 = _mm512_maskz_loadu_epi8(km, col_base + static_cast<size_t>(miss_tap_cols[e + 0u]) * col_stride);
                const __m512i s1 = _mm512_maskz_loadu_epi8(km, col_base + static_cast<size_t>(miss_tap_cols[e + 1u]) * col_stride);
                a0 = _mm512_ternarylogic_epi64(a0, s0, s1, 0x96);
            }
            if (e < tend) {
                a0 = _mm512_xor_si512(a0, _mm512_maskz_loadu_epi8(km, col_base + static_cast<size_t>(miss_tap_cols[e]) * col_stride));
            }
            if (has_free) {
                uint64_t fr = miss_fused_free[idx];
                while (fr != 0ULL) {
                    a0 = _mm512_xor_si512(a0, _mm512_maskz_loadu_epi8(km, x_free_base + static_cast<size_t>(avx512_ctz64_nz(fr)) * sc));
                    fr &= (fr - 1ULL);
                }
            }
            a0 = avx512_fold_tag16x16_maskz(a0, km, miss_fused_tag[idx], tag_table_16x16, sc, 0u);
            _mm512_mask_storeu_epi8(dst, km, a0);
        }
        return;
    }
    for (uint32_t idx = idx_beg; idx < idx_end; ++idx) {
        uint8_t* dst = out_blocks_base + static_cast<size_t>(miss_sys_ids[idx]) * block_bytes;
        const uint32_t tbeg = miss_tap_off[idx];
        const uint32_t tend = miss_tap_off[idx + 1u];
        for (size_t off = 0u; off < strip_len; off += 64u) {
            const size_t rem = strip_len - off;
            const __mmask64 km = (rem >= 64u) ? ~0ULL : ((1ULL << rem) - 1ULL);
            __m512i a0 = _mm512_setzero_si512();
            uint32_t e = tbeg;
            for (; e + 2u <= tend; e += 2u) {
                const __m512i s0 = _mm512_maskz_loadu_epi8(km, col_base + static_cast<size_t>(miss_tap_cols[e + 0u]) * col_stride + off);
                const __m512i s1 = _mm512_maskz_loadu_epi8(km, col_base + static_cast<size_t>(miss_tap_cols[e + 1u]) * col_stride + off);
                a0 = _mm512_ternarylogic_epi64(a0, s0, s1, 0x96);
            }
            if (e < tend) {
                a0 = _mm512_xor_si512(a0, _mm512_maskz_loadu_epi8(km, col_base + static_cast<size_t>(miss_tap_cols[e]) * col_stride + off));
            }
            if (has_free) {
                uint64_t fr = miss_fused_free[idx];
                while (fr != 0ULL) {
                    a0 = _mm512_xor_si512(a0, _mm512_maskz_loadu_epi8(km, x_free_base + static_cast<size_t>(avx512_ctz64_nz(fr)) * sc + off));
                    fr &= (fr - 1ULL);
                }
            }
            a0 = (rem >= 64u)
                ? avx512_fold_tag16x16_zmm(a0, miss_fused_tag[idx], tag_table_16x16, sc, off)
                : avx512_fold_tag16x16_maskz(a0, km, miss_fused_tag[idx], tag_table_16x16, sc, off);
            _mm512_mask_storeu_epi8(dst + off, km, a0);
        }
    }
}

void avx512_finalize_dec_out_u16(uint8_t* ob, size_t bb, const uint8_t* cb, size_t cs, const uint32_t* msi, const uint32_t* mto, const uint16_t* mtc, const uint64_t* mft, const uint64_t* mff, uint32_t ib, uint32_t ie, const uint8_t* xfb, const uint8_t* tt, size_t sc, size_t sl, bool hf) noexcept {
    avx512_finalize_dec_out_tmpl<uint16_t>(ob, bb, cb, cs, msi, mto, mtc, mft, mff, ib, ie, xfb, tt, sc, sl, hf);
}
void avx512_finalize_dec_out_u32(uint8_t* ob, size_t bb, const uint8_t* cb, size_t cs, const uint32_t* msi, const uint32_t* mto, const uint32_t* mtc, const uint64_t* mft, const uint64_t* mff, uint32_t ib, uint32_t ie, const uint8_t* xfb, const uint8_t* tt, size_t sc, size_t sl, bool hf) noexcept {
    avx512_finalize_dec_out_tmpl<uint32_t>(ob, bb, cb, cs, msi, mto, mtc, mft, mff, ib, ie, xfb, tt, sc, sl, hf);
}

template <typename ColIdx>
#if defined(__GNUC__) || defined(__clang__)
__attribute__((noinline))
#endif
void avx512_exec_peel_homog_tmpl(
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
                if (t >= t_start + 20u) {
                    __builtin_prefetch(col_base + static_cast<size_t>(piv_col[t - 20u]) * col_stride, 1, 1);
                }
                uint8_t* dp = col_base + static_cast<size_t>(piv_col[t]) * col_stride;
                __m512i a0 = _mm512_loadu_si512(dp);
                uint32_t i = 0u;
                for (; i + 2u <= d; i += 2u) {
                    const __m512i s0 = _mm512_loadu_si512(col_base + static_cast<size_t>(ep[i + 0u]) * col_stride);
                    const __m512i s1 = _mm512_loadu_si512(col_base + static_cast<size_t>(ep[i + 1u]) * col_stride);
                    a0 = _mm512_ternarylogic_epi64(a0, s0, s1, 0x96);
                }
                if (i < d) {
                    a0 = _mm512_xor_si512(a0, _mm512_loadu_si512(col_base + static_cast<size_t>(ep[i]) * col_stride));
                }
                _mm512_storeu_si512(dp, a0);
            }
        } else {
            for (uint32_t t = t_start; t < t_end; ++t) {
                const uint32_t d = peel_deg[t];
                if (has_dep_bits == nullptr || ((has_dep_bits[t >> 6] >> (t & 63u)) & 1ULL) != 0ULL) {
                    if (t + 20u < t_end) {
                        __builtin_prefetch(col_base + static_cast<size_t>(piv_col[t + 20u]) * col_stride, 1, 1);
                    }
                    uint8_t* dp = col_base + static_cast<size_t>(piv_col[t]) * col_stride;
                    __m512i a0 = _mm512_loadu_si512(dp);
                    uint32_t i = 0u;
                    for (; i + 2u <= d; i += 2u) {
                        _mm_prefetch(reinterpret_cast<const char*>(col_base + static_cast<size_t>(ep[i + 28u]) * col_stride), _MM_HINT_T1);
                        _mm_prefetch(reinterpret_cast<const char*>(col_base + static_cast<size_t>(ep[i + 29u]) * col_stride), _MM_HINT_T1);
                        const __m512i s0 = _mm512_loadu_si512(col_base + static_cast<size_t>(ep[i + 0u]) * col_stride);
                        const __m512i s1 = _mm512_loadu_si512(col_base + static_cast<size_t>(ep[i + 1u]) * col_stride);
                        a0 = _mm512_ternarylogic_epi64(a0, s0, s1, 0x96);
                    }
                    if (i < d) {
                        _mm_prefetch(reinterpret_cast<const char*>(col_base + static_cast<size_t>(ep[i + 28u]) * col_stride), _MM_HINT_T1);
                        a0 = _mm512_xor_si512(a0, _mm512_loadu_si512(col_base + static_cast<size_t>(ep[i]) * col_stride));
                    }
                    _mm512_storeu_si512(dp, a0);
                }
                ep += d;
            }
        }
        return;
    }
    if (strip_len == 256u) {
        if (reverse) {
            for (uint32_t t = t_end; t > t_start; ) {
                --t;
                const uint32_t d = peel_deg[t];
                ep -= d;
                if (has_dep_bits != nullptr && ((has_dep_bits[t >> 6] >> (t & 63u)) & 1ULL) == 0ULL) continue;
                uint8_t* dp = col_base + static_cast<size_t>(piv_col[t]) * col_stride;
                __m512i a0 = _mm512_loadu_si512(dp +   0), a1 = _mm512_loadu_si512(dp +  64);
                __m512i a2 = _mm512_loadu_si512(dp + 128), a3 = _mm512_loadu_si512(dp + 192);
                uint32_t i = 0u;
                for (; i + 2u <= d; i += 2u) {
                    const uint8_t* s0 = col_base + static_cast<size_t>(ep[i + 0u]) * col_stride;
                    const uint8_t* s1 = col_base + static_cast<size_t>(ep[i + 1u]) * col_stride;
                    a0 = _mm512_ternarylogic_epi64(a0, _mm512_loadu_si512(s0 +   0), _mm512_loadu_si512(s1 +   0), 0x96);
                    a1 = _mm512_ternarylogic_epi64(a1, _mm512_loadu_si512(s0 +  64), _mm512_loadu_si512(s1 +  64), 0x96);
                    a2 = _mm512_ternarylogic_epi64(a2, _mm512_loadu_si512(s0 + 128), _mm512_loadu_si512(s1 + 128), 0x96);
                    a3 = _mm512_ternarylogic_epi64(a3, _mm512_loadu_si512(s0 + 192), _mm512_loadu_si512(s1 + 192), 0x96);
                }
                if (i < d) {
                    const uint8_t* sp = col_base + static_cast<size_t>(ep[i]) * col_stride;
                    a0 = _mm512_xor_si512(a0, _mm512_loadu_si512(sp +   0));
                    a1 = _mm512_xor_si512(a1, _mm512_loadu_si512(sp +  64));
                    a2 = _mm512_xor_si512(a2, _mm512_loadu_si512(sp + 128));
                    a3 = _mm512_xor_si512(a3, _mm512_loadu_si512(sp + 192));
                }
                _mm512_storeu_si512(dp +   0, a0); _mm512_storeu_si512(dp +  64, a1);
                _mm512_storeu_si512(dp + 128, a2); _mm512_storeu_si512(dp + 192, a3);
            }
        } else {
            for (uint32_t t = t_start; t < t_end; ++t) {
                const uint32_t d = peel_deg[t];
                if (has_dep_bits == nullptr || ((has_dep_bits[t >> 6] >> (t & 63u)) & 1ULL) != 0ULL) {
                    uint8_t* dp = col_base + static_cast<size_t>(piv_col[t]) * col_stride;
                    __m512i a0 = _mm512_loadu_si512(dp +   0), a1 = _mm512_loadu_si512(dp +  64);
                    __m512i a2 = _mm512_loadu_si512(dp + 128), a3 = _mm512_loadu_si512(dp + 192);
                    uint32_t i = 0u;
                    for (; i + 2u <= d; i += 2u) {
                        _mm_prefetch(reinterpret_cast<const char*>(col_base + static_cast<size_t>(ep[i + 20u]) * col_stride), _MM_HINT_T1);
                        _mm_prefetch(reinterpret_cast<const char*>(col_base + static_cast<size_t>(ep[i + 21u]) * col_stride), _MM_HINT_T1);
                        const uint8_t* s0 = col_base + static_cast<size_t>(ep[i + 0u]) * col_stride;
                        const uint8_t* s1 = col_base + static_cast<size_t>(ep[i + 1u]) * col_stride;
                        a0 = _mm512_ternarylogic_epi64(a0, _mm512_loadu_si512(s0 +   0), _mm512_loadu_si512(s1 +   0), 0x96);
                        a1 = _mm512_ternarylogic_epi64(a1, _mm512_loadu_si512(s0 +  64), _mm512_loadu_si512(s1 +  64), 0x96);
                        a2 = _mm512_ternarylogic_epi64(a2, _mm512_loadu_si512(s0 + 128), _mm512_loadu_si512(s1 + 128), 0x96);
                        a3 = _mm512_ternarylogic_epi64(a3, _mm512_loadu_si512(s0 + 192), _mm512_loadu_si512(s1 + 192), 0x96);
                    }
                    if (i < d) {
                        const uint8_t* sp = col_base + static_cast<size_t>(ep[i]) * col_stride;
                        a0 = _mm512_xor_si512(a0, _mm512_loadu_si512(sp +   0));
                        a1 = _mm512_xor_si512(a1, _mm512_loadu_si512(sp +  64));
                        a2 = _mm512_xor_si512(a2, _mm512_loadu_si512(sp + 128));
                        a3 = _mm512_xor_si512(a3, _mm512_loadu_si512(sp + 192));
                    }
                    _mm512_storeu_si512(dp +   0, a0); _mm512_storeu_si512(dp +  64, a1);
                    _mm512_storeu_si512(dp + 128, a2); _mm512_storeu_si512(dp + 192, a3);
                }
                ep += d;
            }
        }
        return;
    }
    if (strip_len == 128u) {
        if (reverse) {
            for (uint32_t t = t_end; t > t_start; ) {
                --t;
                const uint32_t d = peel_deg[t];
                ep -= d;
                if (has_dep_bits != nullptr && ((has_dep_bits[t >> 6] >> (t & 63u)) & 1ULL) == 0ULL) continue;
                uint8_t* dp = col_base + static_cast<size_t>(piv_col[t]) * col_stride;
                __m512i a0 = _mm512_loadu_si512(dp +  0), a1 = _mm512_loadu_si512(dp + 64);
                uint32_t i = 0u;
                for (; i + 2u <= d; i += 2u) {
                    const uint8_t* s0 = col_base + static_cast<size_t>(ep[i + 0u]) * col_stride;
                    const uint8_t* s1 = col_base + static_cast<size_t>(ep[i + 1u]) * col_stride;
                    a0 = _mm512_ternarylogic_epi64(a0, _mm512_loadu_si512(s0 +  0), _mm512_loadu_si512(s1 +  0), 0x96);
                    a1 = _mm512_ternarylogic_epi64(a1, _mm512_loadu_si512(s0 + 64), _mm512_loadu_si512(s1 + 64), 0x96);
                }
                if (i < d) {
                    const uint8_t* sp = col_base + static_cast<size_t>(ep[i]) * col_stride;
                    a0 = _mm512_xor_si512(a0, _mm512_loadu_si512(sp +  0));
                    a1 = _mm512_xor_si512(a1, _mm512_loadu_si512(sp + 64));
                }
                _mm512_storeu_si512(dp +  0, a0);
                _mm512_storeu_si512(dp + 64, a1);
            }
        } else {
            for (uint32_t t = t_start; t < t_end; ++t) {
                const uint32_t d = peel_deg[t];
                if (has_dep_bits == nullptr || ((has_dep_bits[t >> 6] >> (t & 63u)) & 1ULL) != 0ULL) {
                    uint8_t* dp = col_base + static_cast<size_t>(piv_col[t]) * col_stride;
                    __m512i a0 = _mm512_loadu_si512(dp +  0), a1 = _mm512_loadu_si512(dp + 64);
                    uint32_t i = 0u;
                    for (; i + 2u <= d; i += 2u) {
                        _mm_prefetch(reinterpret_cast<const char*>(col_base + static_cast<size_t>(ep[i + 24u]) * col_stride), _MM_HINT_T1);
                        _mm_prefetch(reinterpret_cast<const char*>(col_base + static_cast<size_t>(ep[i + 25u]) * col_stride), _MM_HINT_T1);
                        const uint8_t* s0 = col_base + static_cast<size_t>(ep[i + 0u]) * col_stride;
                        const uint8_t* s1 = col_base + static_cast<size_t>(ep[i + 1u]) * col_stride;
                        a0 = _mm512_ternarylogic_epi64(a0, _mm512_loadu_si512(s0 +  0), _mm512_loadu_si512(s1 +  0), 0x96);
                        a1 = _mm512_ternarylogic_epi64(a1, _mm512_loadu_si512(s0 + 64), _mm512_loadu_si512(s1 + 64), 0x96);
                    }
                    if (i < d) {
                        const uint8_t* sp = col_base + static_cast<size_t>(ep[i]) * col_stride;
                        a0 = _mm512_xor_si512(a0, _mm512_loadu_si512(sp +  0));
                        a1 = _mm512_xor_si512(a1, _mm512_loadu_si512(sp + 64));
                    }
                    _mm512_storeu_si512(dp +  0, a0);
                    _mm512_storeu_si512(dp + 64, a1);
                }
                ep += d;
            }
        }
        return;
    }
    if (strip_len == 32u) {
        if (reverse) {
            for (uint32_t t = t_end; t > t_start; ) {
                --t;
                const uint32_t d = peel_deg[t];
                ep -= d;
                if (has_dep_bits != nullptr && ((has_dep_bits[t >> 6] >> (t & 63u)) & 1ULL) == 0ULL) continue;
                uint8_t* dp = col_base + static_cast<size_t>(piv_col[t]) * col_stride;
                __m256i a0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dp));
                uint32_t i = 0u;
                for (; i + 2u <= d; i += 2u) {
                    const __m256i s0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(col_base + static_cast<size_t>(ep[i + 0u]) * col_stride));
                    const __m256i s1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(col_base + static_cast<size_t>(ep[i + 1u]) * col_stride));
                    a0 = _mm256_ternarylogic_epi64(a0, s0, s1, 0x96);
                }
                if (i < d) {
                    a0 = _mm256_xor_si256(a0, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(col_base + static_cast<size_t>(ep[i]) * col_stride)));
                }
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(dp), a0);
            }
        } else {
            for (uint32_t t = t_start; t < t_end; ++t) {
                const uint32_t d = peel_deg[t];
                if (has_dep_bits == nullptr || ((has_dep_bits[t >> 6] >> (t & 63u)) & 1ULL) != 0ULL) {
                    if (t + 20u < t_end) {
                        __builtin_prefetch(col_base + static_cast<size_t>(piv_col[t + 20u]) * col_stride, 1, 1);
                    }
                    uint8_t* dp = col_base + static_cast<size_t>(piv_col[t]) * col_stride;
                    __m256i a0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dp));
                    uint32_t i = 0u;
                    for (; i + 2u <= d; i += 2u) {
                        _mm_prefetch(reinterpret_cast<const char*>(col_base + static_cast<size_t>(ep[i + 28u]) * col_stride), _MM_HINT_T1);
                        _mm_prefetch(reinterpret_cast<const char*>(col_base + static_cast<size_t>(ep[i + 29u]) * col_stride), _MM_HINT_T1);
                        const __m256i s0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(col_base + static_cast<size_t>(ep[i + 0u]) * col_stride));
                        const __m256i s1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(col_base + static_cast<size_t>(ep[i + 1u]) * col_stride));
                        a0 = _mm256_ternarylogic_epi64(a0, s0, s1, 0x96);
                    }
                    if (i < d) {
                        _mm_prefetch(reinterpret_cast<const char*>(col_base + static_cast<size_t>(ep[i + 28u]) * col_stride), _MM_HINT_T1);
                        a0 = _mm256_xor_si256(a0, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(col_base + static_cast<size_t>(ep[i]) * col_stride)));
                    }
                    _mm256_storeu_si256(reinterpret_cast<__m256i*>(dp), a0);
                }
                ep += d;
            }
        }
        return;
    }
    if (strip_len < 64u) {
        const __mmask64 km = (strip_len == 0u) ? 0ULL : ((1ULL << strip_len) - 1ULL);
        if (reverse) {
            for (uint32_t t = t_end; t > t_start; ) {
                --t;
                const uint32_t d = peel_deg[t];
                ep -= d;
                if (has_dep_bits != nullptr && ((has_dep_bits[t >> 6] >> (t & 63u)) & 1ULL) == 0ULL) continue;
                uint8_t* dp = col_base + static_cast<size_t>(piv_col[t]) * col_stride;
                __m512i a0 = _mm512_maskz_loadu_epi8(km, dp);
                for (uint32_t i = 0u; i < d; ++i) {
                    a0 = _mm512_xor_si512(a0, _mm512_maskz_loadu_epi8(km, col_base + static_cast<size_t>(ep[i]) * col_stride));
                }
                _mm512_mask_storeu_epi8(dp, km, a0);
            }
        } else {
            for (uint32_t t = t_start; t < t_end; ++t) {
                const uint32_t d = peel_deg[t];
                if (has_dep_bits == nullptr || ((has_dep_bits[t >> 6] >> (t & 63u)) & 1ULL) != 0ULL) {
                    uint8_t* dp = col_base + static_cast<size_t>(piv_col[t]) * col_stride;
                    __m512i a0 = _mm512_maskz_loadu_epi8(km, dp);
                    for (uint32_t i = 0u; i < d; ++i) {
                        a0 = _mm512_xor_si512(a0, _mm512_maskz_loadu_epi8(km, col_base + static_cast<size_t>(ep[i]) * col_stride));
                    }
                    _mm512_mask_storeu_epi8(dp, km, a0);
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
            for (uint32_t i = 0u; i < d; ++i) avx512_xor_buf(dp, col_base + static_cast<size_t>(ep[i]) * col_stride, strip_len);
        }
    } else {
        for (uint32_t t = t_start; t < t_end; ++t) {
            const uint32_t d = peel_deg[t];
            if (has_dep_bits == nullptr || ((has_dep_bits[t >> 6] >> (t & 63u)) & 1ULL) != 0ULL) {
                uint8_t* dp = col_base + static_cast<size_t>(piv_col[t]) * col_stride;
                for (uint32_t i = 0u; i < d; ++i) avx512_xor_buf(dp, col_base + static_cast<size_t>(ep[i]) * col_stride, strip_len);
            }
            ep += d;
        }
    }
}

void avx512_exec_peel_homog_u16(uint8_t* cb, size_t cs, const uint16_t* pc, const uint16_t* pd, const uint16_t* pa, const uint64_t* hd, uint32_t ts, uint32_t te, size_t sl, bool rev) noexcept {
    avx512_exec_peel_homog_tmpl<uint16_t>(cb, cs, pc, pd, pa, hd, ts, te, sl, rev);
}
void avx512_exec_peel_homog_u32(uint8_t* cb, size_t cs, const uint32_t* pc, const uint16_t* pd, const uint32_t* pa, const uint64_t* hd, uint32_t ts, uint32_t te, size_t sl, bool rev) noexcept {
    avx512_exec_peel_homog_tmpl<uint32_t>(cb, cs, pc, pd, pa, hd, ts, te, sl, rev);
}

#if defined(__GNUC__) || defined(__clang__)
__attribute__((noinline))
#endif
void avx512_exec_m4ri_targets(
    uint8_t* dst_rows,
    size_t dst_stride,
    const uint8_t* src_base,
    size_t src_stride,
    const uint32_t* ops,
    uint32_t n_ops,
    size_t strip_len,
    bool single_src) noexcept
{
    if (n_ops == 0u || strip_len == 0u) return;
    if (strip_len == 64u) {
        if (single_src) {
            const __m512i vs = _mm512_loadu_si512(src_base);
            for (uint32_t i = 0u; i < n_ops; ++i) {
                uint8_t* dp = dst_rows + static_cast<size_t>(ops[i] >> 6) * dst_stride;
                _mm512_storeu_si512(dp, _mm512_xor_si512(_mm512_loadu_si512(dp), vs));
            }
        } else {
            for (uint32_t i = 0u; i < n_ops; ++i) {
                const uint32_t op = ops[i];
                uint8_t* dp = dst_rows + static_cast<size_t>(op >> 6) * dst_stride;
                const uint8_t* sp = src_base + static_cast<size_t>(op & 63u) * src_stride;
                _mm512_storeu_si512(dp, _mm512_xor_si512(_mm512_loadu_si512(dp), _mm512_loadu_si512(sp)));
            }
        }
        return;
    }
    if (strip_len == 256u) {
        if (single_src) {
            const __m512i s0 = _mm512_loadu_si512(src_base +   0), s1 = _mm512_loadu_si512(src_base +  64);
            const __m512i s2 = _mm512_loadu_si512(src_base + 128), s3 = _mm512_loadu_si512(src_base + 192);
            for (uint32_t i = 0u; i < n_ops; ++i) {
                uint8_t* dp = dst_rows + static_cast<size_t>(ops[i] >> 6) * dst_stride;
                _mm512_storeu_si512(dp +   0, _mm512_xor_si512(_mm512_loadu_si512(dp +   0), s0));
                _mm512_storeu_si512(dp +  64, _mm512_xor_si512(_mm512_loadu_si512(dp +  64), s1));
                _mm512_storeu_si512(dp + 128, _mm512_xor_si512(_mm512_loadu_si512(dp + 128), s2));
                _mm512_storeu_si512(dp + 192, _mm512_xor_si512(_mm512_loadu_si512(dp + 192), s3));
            }
        } else {
            for (uint32_t i = 0u; i < n_ops; ++i) {
                const uint32_t op = ops[i];
                uint8_t* dp = dst_rows + static_cast<size_t>(op >> 6) * dst_stride;
                const uint8_t* sp = src_base + static_cast<size_t>(op & 63u) * src_stride;
                _mm512_storeu_si512(dp +   0, _mm512_xor_si512(_mm512_loadu_si512(dp +   0), _mm512_loadu_si512(sp +   0)));
                _mm512_storeu_si512(dp +  64, _mm512_xor_si512(_mm512_loadu_si512(dp +  64), _mm512_loadu_si512(sp +  64)));
                _mm512_storeu_si512(dp + 128, _mm512_xor_si512(_mm512_loadu_si512(dp + 128), _mm512_loadu_si512(sp + 128)));
                _mm512_storeu_si512(dp + 192, _mm512_xor_si512(_mm512_loadu_si512(dp + 192), _mm512_loadu_si512(sp + 192)));
            }
        }
        return;
    }
    if (strip_len == 128u) {
        if (single_src) {
            const __m512i s0 = _mm512_loadu_si512(src_base +  0), s1 = _mm512_loadu_si512(src_base + 64);
            for (uint32_t i = 0u; i < n_ops; ++i) {
                uint8_t* dp = dst_rows + static_cast<size_t>(ops[i] >> 6) * dst_stride;
                _mm512_storeu_si512(dp +  0, _mm512_xor_si512(_mm512_loadu_si512(dp +  0), s0));
                _mm512_storeu_si512(dp + 64, _mm512_xor_si512(_mm512_loadu_si512(dp + 64), s1));
            }
        } else {
            for (uint32_t i = 0u; i < n_ops; ++i) {
                const uint32_t op = ops[i];
                uint8_t* dp = dst_rows + static_cast<size_t>(op >> 6) * dst_stride;
                const uint8_t* sp = src_base + static_cast<size_t>(op & 63u) * src_stride;
                _mm512_storeu_si512(dp +  0, _mm512_xor_si512(_mm512_loadu_si512(dp +  0), _mm512_loadu_si512(sp +  0)));
                _mm512_storeu_si512(dp + 64, _mm512_xor_si512(_mm512_loadu_si512(dp + 64), _mm512_loadu_si512(sp + 64)));
            }
        }
        return;
    }
    if (strip_len == 32u) {
        if (single_src) {
            const __m256i vs = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(src_base));
            for (uint32_t i = 0u; i < n_ops; ++i) {
                uint8_t* dp = dst_rows + static_cast<size_t>(ops[i] >> 6) * dst_stride;
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(dp), _mm256_xor_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(dp)), vs));
            }
        } else {
            for (uint32_t i = 0u; i < n_ops; ++i) {
                const uint32_t op = ops[i];
                uint8_t* dp = dst_rows + static_cast<size_t>(op >> 6) * dst_stride;
                const uint8_t* sp = src_base + static_cast<size_t>(op & 63u) * src_stride;
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(dp),
                    _mm256_xor_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(dp)),
                                     _mm256_loadu_si256(reinterpret_cast<const __m256i*>(sp))));
            }
        }
        return;
    }
    const size_t full64 = strip_len & ~size_t(63u);
    const size_t tail   = strip_len & size_t(63u);
    const __mmask64 km  = (tail == 0u) ? 0ULL : ((1ULL << tail) - 1ULL);
    for (uint32_t i = 0u; i < n_ops; ++i) {
        const uint32_t op = ops[i];
        uint8_t* dp = dst_rows + static_cast<size_t>(op >> 6) * dst_stride;
        const uint8_t* sp = single_src ? src_base : (src_base + static_cast<size_t>(op & 63u) * src_stride);
        for (size_t off = 0u; off < full64; off += 64u) {
            _mm512_storeu_si512(dp + off, _mm512_xor_si512(_mm512_loadu_si512(dp + off), _mm512_loadu_si512(sp + off)));
        }
        if (tail > 0u) {
            _mm512_mask_storeu_epi8(dp + full64, km,
                _mm512_xor_si512(_mm512_maskz_loadu_epi8(km, dp + full64), _mm512_maskz_loadu_epi8(km, sp + full64)));
        }
    }
}

constexpr Wh3KernelTable kAvx512Table = {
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
    avx512_r0_gf32_mul_add,
    avx512_r0_gf8_matmul,
    wh3_avx2_r0_gf16_matmul,
    wh3_avx2_r0_gf32_matmul,
    nullptr,
    avx512_sample_feistel_cands,
    avx512_fpe_bijection_batch,
    avx512_xor_aux_masks_u16,
    avx512_xor_aux_masks_u32,
    avx512_accum_sketch8_tags,
    avx512_propagate_peel_64b_u16,
    avx512_propagate_peel_64b_u32,
    avx512_exec_peel_stage2_u16,
    avx512_exec_peel_stage2_u32,
    avx512_exec_res_rhs_u16,
    avx512_exec_res_rhs_u32,
    avx512_accum_sketch8_strip,
    avx512_finalize_enc_cols,
    avx512_finalize_dec_out_u16,
    avx512_finalize_dec_out_u32,
    avx512_exec_peel_homog_u16,
    avx512_exec_peel_homog_u32,
    avx512_exec_m4ri_targets
};

} // namespace

void wh3_avx512_xor_buf(uint8_t* d, const uint8_t* s, size_t l) noexcept { avx512_xor_buf(d, s, l); }
void wh3_avx512_xor_assign_multi(uint8_t* d, const uint8_t* const* s, uint32_t c, size_t l) noexcept { avx512_xor_assign_multi(d, s, c, l); }
void wh3_avx512_xor_accum_multi(uint8_t* d, const uint8_t* const* s, uint32_t c, size_t l) noexcept { avx512_xor_accum_multi(d, s, c, l); }
void wh3_avx512_build_tag64_table(uint8_t* t, const uint8_t* a, size_t s, size_t l) noexcept { avx512_build_tag64_table(t, a, s, l); }
void wh3_avx512_apply_tag64_table(uint8_t* d, uint64_t m, const uint8_t* t, size_t s, size_t l) noexcept { avx512_apply_tag64_table(d, m, t, s, l); }
void wh3_avx512_plane_0transpose_mul_theta(uint8_t* R, const uint8_t* A, const uint8_t* B, uint32_t nb, size_t sb) noexcept { avx512_plane_0transpose_mul_theta(R, A, B, nb, sb); }
void wh3_avx512_sample_feistel_cands(uint32_t* o, uint32_t tc, uint32_t sc, uint32_t b, uint32_t wt, uint64_t fk) noexcept { avx512_sample_feistel_cands(o, tc, sc, b, wt, fk); }
void wh3_avx512_fpe_bijection_batch(uint64_t* oy, const uint64_t* ix, const uint64_t* dom, const uint32_t* b, const uint64_t* k, uint32_t cnt) noexcept { avx512_fpe_bijection_batch(oy, ix, dom, b, k, cnt); }
uint64_t wh3_avx512_xor_aux_masks_u16(const uint16_t* c, uint32_t n, uint64_t mk) noexcept { return avx512_xor_aux_masks_u16(c, n, mk); }
uint64_t wh3_avx512_xor_aux_masks_u32(const uint32_t* c, uint32_t n, uint64_t mk) noexcept { return avx512_xor_aux_masks_u32(c, n, mk); }
void wh3_avx512_accum_sketch8_tags(uint64_t* bt, uint64_t* bf, const uint64_t* tt, const uint64_t* tf, uint32_t cb, uint32_t ce, uint64_t sk, bool hf) noexcept { avx512_accum_sketch8_tags(bt, bf, tt, tf, cb, ce, sk, hf); }
void wh3_avx512_propagate_peel_64b_u16(uint8_t* sb, const uint16_t* pc, const uint16_t* pd, const uint16_t* pe, const uint64_t* hd, uint32_t ts, uint32_t p0, const uint16_t* rd, const uint16_t* re, uint32_t qc, uint64_t* wb, uint32_t bw, uint32_t wo, uint32_t wc) noexcept { avx512_propagate_peel_64b_u16(sb, pc, pd, pe, hd, ts, p0, rd, re, qc, wb, bw, wo, wc); }
void wh3_avx512_propagate_peel_64b_u32(uint8_t* sb, const uint32_t* pc, const uint16_t* pd, const uint32_t* pe, const uint64_t* hd, uint32_t ts, uint32_t p0, const uint16_t* rd, const uint32_t* re, uint32_t qc, uint64_t* wb, uint32_t bw, uint32_t wo, uint32_t wc) noexcept { avx512_propagate_peel_64b_u32(sb, pc, pd, pe, hd, ts, p0, rd, re, qc, wb, bw, wo, wc); }
void wh3_avx512_exec_peel_stage2_u16(uint8_t* cb, size_t cs, const Wh3RxStripView& rv, const uint32_t* pr, const uint16_t* pc, const uint16_t* pd, const uint16_t* pe, uint32_t ts, uint32_t te, size_t sl) noexcept { avx512_exec_peel_stage2_u16(cb, cs, rv, pr, pc, pd, pe, ts, te, sl); }
void wh3_avx512_exec_peel_stage2_u32(uint8_t* cb, size_t cs, const Wh3RxStripView& rv, const uint32_t* pr, const uint32_t* pc, const uint16_t* pd, const uint32_t* pe, uint32_t ts, uint32_t te, size_t sl) noexcept { avx512_exec_peel_stage2_u32(cb, cs, rv, pr, pc, pd, pe, ts, te, sl); }
void wh3_avx512_exec_res_rhs_u16(uint8_t* sr, size_t rs, const uint8_t* cb, size_t cs, const Wh3RxStripView& rv, const uint32_t* rr, const uint16_t* rd, const uint16_t* re, uint32_t qc, size_t sl) noexcept { avx512_exec_res_rhs_u16(sr, rs, cb, cs, rv, rr, rd, re, qc, sl); }
void wh3_avx512_exec_res_rhs_u32(uint8_t* sr, size_t rs, const uint8_t* cb, size_t cs, const Wh3RxStripView& rv, const uint32_t* rr, const uint16_t* rd, const uint32_t* re, uint32_t qc, size_t sl) noexcept { avx512_exec_res_rhs_u32(sr, rs, cb, cs, rv, rr, rd, re, qc, sl); }
void wh3_avx512_accum_sketch8_strip(uint8_t* sb, size_t bs, const uint8_t* cb, size_t cs, uint32_t c0, uint32_t c1, uint64_t sk, size_t sl) noexcept { avx512_accum_sketch8_strip(sb, bs, cb, cs, c0, c1, sk, sl); }
void wh3_avx512_finalize_enc_cols(uint8_t* eb, size_t bb, const uint8_t* sb, size_t ss, const uint64_t* tt, const uint64_t* tf, uint32_t c0, uint32_t c1, uint64_t mk, const uint8_t* xf, const uint8_t* tab, size_t sc, size_t sl, bool hf) noexcept { avx512_finalize_enc_cols(eb, bb, sb, ss, tt, tf, c0, c1, mk, xf, tab, sc, sl, hf); }
void wh3_avx512_finalize_dec_out_u16(uint8_t* ob, size_t bb, const uint8_t* cb, size_t cs, const uint32_t* msi, const uint32_t* mto, const uint16_t* mtc, const uint64_t* mft, const uint64_t* mff, uint32_t ib, uint32_t ie, const uint8_t* xfb, const uint8_t* tt, size_t sc, size_t sl, bool hf) noexcept { avx512_finalize_dec_out_u16(ob, bb, cb, cs, msi, mto, mtc, mft, mff, ib, ie, xfb, tt, sc, sl, hf); }
void wh3_avx512_finalize_dec_out_u32(uint8_t* ob, size_t bb, const uint8_t* cb, size_t cs, const uint32_t* msi, const uint32_t* mto, const uint32_t* mtc, const uint64_t* mft, const uint64_t* mff, uint32_t ib, uint32_t ie, const uint8_t* xfb, const uint8_t* tt, size_t sc, size_t sl, bool hf) noexcept { avx512_finalize_dec_out_u32(ob, bb, cb, cs, msi, mto, mtc, mft, mff, ib, ie, xfb, tt, sc, sl, hf); }
void wh3_avx512_exec_peel_homog_u16(uint8_t* cb, size_t cs, const uint16_t* pc, const uint16_t* pd, const uint16_t* pa, const uint64_t* hd, uint32_t ts, uint32_t te, size_t sl, bool rev) noexcept { avx512_exec_peel_homog_u16(cb, cs, pc, pd, pa, hd, ts, te, sl, rev); }
void wh3_avx512_exec_peel_homog_u32(uint8_t* cb, size_t cs, const uint32_t* pc, const uint16_t* pd, const uint32_t* pa, const uint64_t* hd, uint32_t ts, uint32_t te, size_t sl, bool rev) noexcept { avx512_exec_peel_homog_u32(cb, cs, pc, pd, pa, hd, ts, te, sl, rev); }
void wh3_avx512_exec_m4ri_targets(uint8_t* dr, size_t ds, const uint8_t* sb, size_t ss, const uint32_t* ops, uint32_t n, size_t sl, bool s1) noexcept { avx512_exec_m4ri_targets(dr, ds, sb, ss, ops, n, sl, s1); }

const Wh3KernelTable& wh3_kernels_avx512() noexcept {
    return kAvx512Table;
}

} // namespace wirehair_v3
