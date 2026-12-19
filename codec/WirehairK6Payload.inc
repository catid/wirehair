// Included only by gf256.cpp: use its initialized capability gates and tables.
#include "WirehairK6Payload.h"

namespace wirehair_k6_payload {

void Scalar(void* output, const void* const* sources, const std::uint8_t* scales)
{
    uint8_t first = 0, second = 0;
    for (unsigned source = 0; source < 6; ++source) {
        const uint8_t* input = static_cast<const uint8_t*>(sources[source]);
        first ^= gf256_mul(input[0], scales[source]);
        second ^= gf256_mul(input[1], scales[source]);
    }
    uint8_t* destination = static_cast<uint8_t*>(output);
    destination[0] = first;
    destination[1] = second;
}

namespace {
#if (defined(GF256_TARGET_MOBILE) && defined(GF256_TRY_NEON) && defined(__aarch64__) && !defined(GF256_IS_BIG_ENDIAN)) || \
    (!defined(GF256_TARGET_MOBILE) && defined(GF256_TRY_TARGET_GFNI))
inline std::uint16_t ReadWord(const void* source)
{
    std::uint16_t word;
    std::memcpy(&word, source, sizeof(word));
    return word;
}
#endif

#if defined(GF256_TARGET_MOBILE) && defined(GF256_TRY_NEON) && defined(__aarch64__) && !defined(GF256_IS_BIG_ENDIAN)

// Carryless 12-lane vmull_p8 + 16-byte register vqtbl1q_u8 reduction mod 0x14D
// (0 B of 64 KiB GF256_MUL_TABLE touched, exact 2-byte per-source guard-page safe!).
static void ApplyNeon64(
    void* output, const void* const* sources, const std::uint8_t* scales)
{
    static const GF256_ALIGNED std::uint8_t kRedLo[16] = {
        0x00, 0x4d, 0x9a, 0xd7, 0x79, 0x34, 0xe3, 0xae,
        0xf2, 0xbf, 0x68, 0x25, 0x8b, 0xc6, 0x11, 0x5c
    };
    static const GF256_ALIGNED std::uint8_t kRedHi[16] = {
        0x00, 0xa9, 0x1f, 0xb6, 0x3e, 0x97, 0x21, 0x88,
        0x7c, 0xd5, 0x63, 0xca, 0x42, 0xeb, 0x5d, 0xf4
    };

    uint16x8_t d16 = vdupq_n_u16(0u);
    d16 = vsetq_lane_u16(ReadWord(sources[0]), d16, 0);
    d16 = vsetq_lane_u16(ReadWord(sources[1]), d16, 1);
    d16 = vsetq_lane_u16(ReadWord(sources[2]), d16, 2);
    d16 = vsetq_lane_u16(ReadWord(sources[3]), d16, 3);
    d16 = vsetq_lane_u16(ReadWord(sources[4]), d16, 4);
    d16 = vsetq_lane_u16(ReadWord(sources[5]), d16, 5);

    std::uint32_t sc03 = 0u;
    std::memcpy(&sc03, scales, sizeof(sc03));
    const std::uint64_t sc64 = static_cast<std::uint64_t>(sc03) |
                               (static_cast<std::uint64_t>(ReadWord(scales + 4)) << 32);
    const uint8x8_t sc8 = vreinterpret_u8_u64(vcreate_u64(sc64));
    const uint8x16_t coeff = vcombine_u8(vzip1_u8(sc8, sc8), vzip2_u8(sc8, sc8));
    const uint8x16_t data = vreinterpretq_u8_u16(d16);

    const uint16x8_t prod = veorq_u16(
        vreinterpretq_u16_p16(vmull_p8(
            vreinterpret_p8_u8(vget_low_u8(data)),
            vreinterpret_p8_u8(vget_low_u8(coeff)))),
        vreinterpretq_u16_p16(vmull_p8(
            vreinterpret_p8_u8(vget_high_u8(data)),
            vreinterpret_p8_u8(vget_high_u8(coeff)))));

    const uint32x2_t p32 = vreinterpret_u32_u16(
        veor_u16(vget_low_u16(prod), vget_high_u16(prod)));
    const uint16x4_t red_pair = vreinterpret_u16_u32(
        veor_u32(p32, vext_u32(p32, p32, 1)));
    const uint8x16_t pbytes = vcombine_u8(
        vreinterpret_u8_u16(red_pair), vdup_n_u8(0u));
    const uint8x16_t hi_idx = vuzp2q_u8(pbytes, pbytes);
    const uint8x16_t lo_bytes = vuzp1q_u8(pbytes, pbytes);
    const uint8x16_t m0f = vdupq_n_u8(0x0fu);
    const uint8x16_t out_v = veorq_u8(
        lo_bytes,
        veorq_u8(
            vqtbl1q_u8(vld1q_u8(kRedLo), vandq_u8(hi_idx, m0f)),
            vqtbl1q_u8(vld1q_u8(kRedHi), vshrq_n_u8(hi_idx, 4))));
    const std::uint16_t result = vgetq_lane_u16(vreinterpretq_u16_u8(out_v), 0);
    std::memcpy(output, &result, sizeof(result));
}

#endif

#if !defined(GF256_TARGET_MOBILE) && defined(GF256_TRY_TARGET_GFNI)

static GF256_GFNI_TARGET void ApplyTarget(
    void* output, const void* const* sources, const std::uint8_t* scales)
{
    // Each source occupies one word. No wide read crosses its two-byte span.
    __m128i data = _mm_cvtsi32_si128(ReadWord(sources[0]));
    data = _mm_insert_epi16(data, ReadWord(sources[1]), 1);
    data = _mm_insert_epi16(data, ReadWord(sources[2]), 2);
    data = _mm_insert_epi16(data, ReadWord(sources[3]), 3);
    data = _mm_insert_epi16(data, ReadWord(sources[4]), 4);
    data = _mm_insert_epi16(data, ReadWord(sources[5]), 5);

    std::int32_t first_scales;
    std::memcpy(&first_scales, scales, sizeof(first_scales));
    __m128i coefficients = _mm_cvtsi32_si128(first_scales);
    coefficients = _mm_insert_epi16(coefficients, ReadWord(scales + 4), 2);
    coefficients = _mm_unpacklo_epi8(coefficients, coefficients);

    const __m128i forward = _mm_set1_epi64x(kToHardware);
    data = _mm_gf2p8affine_epi64_epi8(data, forward, 0);
    coefficients = _mm_gf2p8affine_epi64_epi8(coefficients, forward, 0);
    __m128i product = _mm_gf2p8mul_epi8(data, coefficients);

    // Add all eight word lanes (last two are zero). The inverse basis map is
    // linear, so convert only after reducing the products by XOR.
    product = _mm_xor_si128(product, _mm_srli_si128(product, 8));
    product = _mm_xor_si128(product, _mm_srli_si128(product, 4));
    product = _mm_xor_si128(product, _mm_srli_si128(product, 2));
    product = _mm_gf2p8affine_epi64_epi8(
        product, _mm_set1_epi64x(kFromHardware), 0);
    const std::uint16_t result = static_cast<std::uint16_t>(_mm_cvtsi128_si32(product));
    std::memcpy(output, &result, sizeof(result));
}

#endif
} // namespace

Backend ActiveBackend()
{
#if defined(GF256_TARGET_MOBILE) && defined(GF256_TRY_NEON) && defined(__aarch64__) && !defined(GF256_IS_BIG_ENDIAN)
    if (CpuHasNeon) {
        return Backend::Neon;
    }
#endif
#if !defined(GF256_TARGET_MOBILE) && defined(GF256_TRY_TARGET_GFNI)
    if (CpuHasTargetGFNI && CpuHasAVX2) {
        return Backend::Gfni;
    }
#endif
    return Backend::Scalar;
}

bool Available()
{
    return ActiveBackend() == Backend::Gfni;
}

void Apply(void* output, const void* const* sources, const std::uint8_t* scales)
{
    switch (ActiveBackend()) {
#if defined(GF256_TARGET_MOBILE) && defined(GF256_TRY_NEON) && defined(__aarch64__) && !defined(GF256_IS_BIG_ENDIAN)
    case Backend::Neon:
        ApplyNeon64(output, sources, scales);
        return;
#endif
#if !defined(GF256_TARGET_MOBILE) && defined(GF256_TRY_TARGET_GFNI)
    case Backend::Gfni:
        ApplyTarget(output, sources, scales);
        return;
#endif
    case Backend::Scalar:
    default:
        Scalar(output, sources, scales);
        return;
    }
}

} // namespace wirehair_k6_payload
