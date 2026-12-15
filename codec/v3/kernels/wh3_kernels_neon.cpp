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
    if (count == 5u) {
        const uint8_t* s0 = srcs[0]; const uint8_t* s1 = srcs[1];
        const uint8_t* s2 = srcs[2]; const uint8_t* s3 = srcs[3];
        const uint8_t* s4 = srcs[4];
        size_t i = 0;
        for (; i + 16 <= len; i += 16) {
            uint8x16_t a = veorq_u8(vld1q_u8(s0 + i), vld1q_u8(s1 + i));
            uint8x16_t b = veorq_u8(vld1q_u8(s2 + i), vld1q_u8(s3 + i));
            vst1q_u8(dst + i, veorq_u8(veorq_u8(a, b), vld1q_u8(s4 + i)));
        }
        for (; i < len; ++i) dst[i] = static_cast<uint8_t>((s0[i] ^ s1[i]) ^ (s2[i] ^ s3[i]) ^ s4[i]);
        return;
    }
    std::memcpy(dst, srcs[0], len);
    for (uint32_t k = 1u; k < count; ++k) neon_xor_buf(dst, srcs[k], len);
}

void neon_xor_accum_multi(uint8_t* dst, const uint8_t* const* srcs, uint32_t count, size_t len) noexcept {
    for (uint32_t k = 0; k < count; ++k) neon_xor_buf(dst, srcs[k], len);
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
            vst1q_u8(R + 0 * strip_bytes + off, veorq_u8(vld1q_u8(A + 0 * strip_bytes + off), vqtbl1q_u8(b7, idx_rol8)));
            vst1q_u8(R + 1 * strip_bytes + off, veorq_u8(veorq_u8(vld1q_u8(A + 1 * strip_bytes + off), vld1q_u8(B + 0 * strip_bytes + off)), hi));
            vst1q_u8(R + 2 * strip_bytes + off, veorq_u8(vld1q_u8(A + 2 * strip_bytes + off), vld1q_u8(B + 1 * strip_bytes + off)));
            vst1q_u8(R + 3 * strip_bytes + off, veorq_u8(veorq_u8(vld1q_u8(A + 3 * strip_bytes + off), vld1q_u8(B + 2 * strip_bytes + off)), hi));
            vst1q_u8(R + 4 * strip_bytes + off, veorq_u8(veorq_u8(vld1q_u8(A + 4 * strip_bytes + off), vld1q_u8(B + 3 * strip_bytes + off)), hi));
            vst1q_u8(R + 5 * strip_bytes + off, veorq_u8(vld1q_u8(A + 5 * strip_bytes + off), vld1q_u8(B + 4 * strip_bytes + off)));
            vst1q_u8(R + 6 * strip_bytes + off, veorq_u8(vld1q_u8(A + 6 * strip_bytes + off), vld1q_u8(B + 5 * strip_bytes + off)));
            vst1q_u8(R + 7 * strip_bytes + off, veorq_u8(vld1q_u8(A + 7 * strip_bytes + off), vld1q_u8(B + 6 * strip_bytes + off)));
        }
        if (off < strip_bytes) {
            wh3_kernels_scalar().plane_0transpose_mul_theta(R_planes, A_planes, B_planes, num_blocks8, strip_bytes);
            return;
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

} // namespace

const Wh3KernelTable& wh3_kernels_neon() noexcept {
    static const Wh3KernelTable tbl = []() {
        Wh3KernelTable t = wh3_kernels_scalar();
        t.name                       = "NEON";
        t.isa_id                     = WirehairV3Isa_NEON;
        t.xor_buf                    = neon_xor_buf;
        t.xor_assign_multi           = neon_xor_assign_multi;
        t.xor_accum_multi            = neon_xor_accum_multi;
        t.plane_0transpose_mul_theta = neon_plane_0transpose_mul_theta;
        t.r0_gf8_mul_add             = neon_r0_gf8_mul_add;
        return t;
    }();
    return tbl;
}
#endif

} // namespace wirehair_v3
