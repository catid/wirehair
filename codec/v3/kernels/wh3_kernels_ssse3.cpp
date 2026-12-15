#include "../wh3_kernels.hpp"
#include <emmintrin.h>
#include <smmintrin.h>
#include <tmmintrin.h>
#include <wmmintrin.h>
#include <cstring>

namespace wirehair_v3 {
namespace {

inline uint64_t clmul_gf64(uint64_t a, uint64_t b) noexcept {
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

void ssse3_xor_buf(uint8_t* dst, const uint8_t* src, size_t len) noexcept {
    size_t i = 0;
    for (; i + 64 <= len; i += 64) {
        _mm_storeu_si128(reinterpret_cast<__m128i*>(dst + i +  0), _mm_xor_si128(_mm_loadu_si128(reinterpret_cast<const __m128i*>(dst + i +  0)), _mm_loadu_si128(reinterpret_cast<const __m128i*>(src + i +  0))));
        _mm_storeu_si128(reinterpret_cast<__m128i*>(dst + i + 16), _mm_xor_si128(_mm_loadu_si128(reinterpret_cast<const __m128i*>(dst + i + 16)), _mm_loadu_si128(reinterpret_cast<const __m128i*>(src + i + 16))));
        _mm_storeu_si128(reinterpret_cast<__m128i*>(dst + i + 32), _mm_xor_si128(_mm_loadu_si128(reinterpret_cast<const __m128i*>(dst + i + 32)), _mm_loadu_si128(reinterpret_cast<const __m128i*>(src + i + 32))));
        _mm_storeu_si128(reinterpret_cast<__m128i*>(dst + i + 48), _mm_xor_si128(_mm_loadu_si128(reinterpret_cast<const __m128i*>(dst + i + 48)), _mm_loadu_si128(reinterpret_cast<const __m128i*>(src + i + 48))));
    }
    for (; i + 16 <= len; i += 16) {
        _mm_storeu_si128(reinterpret_cast<__m128i*>(dst + i), _mm_xor_si128(_mm_loadu_si128(reinterpret_cast<const __m128i*>(dst + i)), _mm_loadu_si128(reinterpret_cast<const __m128i*>(src + i))));
    }
    for (; i < len; ++i) dst[i] ^= src[i];
}

void ssse3_xor_assign_multi(
    uint8_t* dst,
    const uint8_t* const* srcs,
    uint32_t count,
    size_t len) noexcept
{
    if (len == 0u) return;
    if (count == 0u) { std::memset(dst, 0, len); return; }
    if (count == 1u) { if (dst != srcs[0]) std::memcpy(dst, srcs[0], len); return; }
    size_t i = 0;
    for (; i + 64 <= len; i += 64) {
        __m128i a0 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(srcs[0] + i +  0));
        __m128i a1 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(srcs[0] + i + 16));
        __m128i a2 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(srcs[0] + i + 32));
        __m128i a3 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(srcs[0] + i + 48));
        for (uint32_t k = 1u; k < count; ++k) {
            const uint8_t* sk = srcs[k] + i;
            a0 = _mm_xor_si128(a0, _mm_loadu_si128(reinterpret_cast<const __m128i*>(sk +  0)));
            a1 = _mm_xor_si128(a1, _mm_loadu_si128(reinterpret_cast<const __m128i*>(sk + 16)));
            a2 = _mm_xor_si128(a2, _mm_loadu_si128(reinterpret_cast<const __m128i*>(sk + 32)));
            a3 = _mm_xor_si128(a3, _mm_loadu_si128(reinterpret_cast<const __m128i*>(sk + 48)));
        }
        _mm_storeu_si128(reinterpret_cast<__m128i*>(dst + i +  0), a0);
        _mm_storeu_si128(reinterpret_cast<__m128i*>(dst + i + 16), a1);
        _mm_storeu_si128(reinterpret_cast<__m128i*>(dst + i + 32), a2);
        _mm_storeu_si128(reinterpret_cast<__m128i*>(dst + i + 48), a3);
    }
    for (; i + 16 <= len; i += 16) {
        __m128i a0 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(srcs[0] + i));
        for (uint32_t k = 1u; k < count; ++k) {
            a0 = _mm_xor_si128(a0, _mm_loadu_si128(reinterpret_cast<const __m128i*>(srcs[k] + i)));
        }
        _mm_storeu_si128(reinterpret_cast<__m128i*>(dst + i), a0);
    }
    for (; i < len; ++i) {
        uint8_t a0 = srcs[0][i];
        for (uint32_t k = 1u; k < count; ++k) a0 ^= srcs[k][i];
        dst[i] = a0;
    }
}

void ssse3_xor_accum_multi(uint8_t* dst, const uint8_t* const* srcs, uint32_t count, size_t len) noexcept {
    if (count == 0u) return;
    size_t i = 0;
    for (; i + 64 <= len; i += 64) {
        __m128i a0 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(dst + i +  0));
        __m128i a1 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(dst + i + 16));
        __m128i a2 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(dst + i + 32));
        __m128i a3 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(dst + i + 48));
        for (uint32_t k = 0u; k < count; ++k) {
            const uint8_t* sk = srcs[k] + i;
            a0 = _mm_xor_si128(a0, _mm_loadu_si128(reinterpret_cast<const __m128i*>(sk +  0)));
            a1 = _mm_xor_si128(a1, _mm_loadu_si128(reinterpret_cast<const __m128i*>(sk + 16)));
            a2 = _mm_xor_si128(a2, _mm_loadu_si128(reinterpret_cast<const __m128i*>(sk + 32)));
            a3 = _mm_xor_si128(a3, _mm_loadu_si128(reinterpret_cast<const __m128i*>(sk + 48)));
        }
        _mm_storeu_si128(reinterpret_cast<__m128i*>(dst + i +  0), a0);
        _mm_storeu_si128(reinterpret_cast<__m128i*>(dst + i + 16), a1);
        _mm_storeu_si128(reinterpret_cast<__m128i*>(dst + i + 32), a2);
        _mm_storeu_si128(reinterpret_cast<__m128i*>(dst + i + 48), a3);
    }
    for (; i + 16 <= len; i += 16) {
        __m128i a0 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(dst + i));
        for (uint32_t k = 0u; k < count; ++k) {
            a0 = _mm_xor_si128(a0, _mm_loadu_si128(reinterpret_cast<const __m128i*>(srcs[k] + i)));
        }
        _mm_storeu_si128(reinterpret_cast<__m128i*>(dst + i), a0);
    }
    for (; i < len; ++i) {
        uint8_t a0 = dst[i];
        for (uint32_t k = 0u; k < count; ++k) a0 ^= srcs[k][i];
        dst[i] = a0;
    }
}

void ssse3_build_tag64_table(uint8_t* table_16x16, const uint8_t* aux64, size_t strip_stride, size_t strip_len) noexcept {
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
                for (; i + 16 <= strip_len; i += 16) {
                    _mm_storeu_si128(reinterpret_cast<__m128i*>(out + i),
                        _mm_xor_si128(_mm_loadu_si128(reinterpret_cast<const __m128i*>(prev + i)),
                                      _mm_loadu_si128(reinterpret_cast<const __m128i*>(src + i))));
                }
                for (; i < strip_len; ++i) out[i] = static_cast<uint8_t>(prev[i] ^ src[i]);
            }
        }
    }
}

void ssse3_apply_tag64_table(uint8_t* dst, uint64_t mask64, const uint8_t* table_16x16, size_t strip_stride, size_t strip_len) noexcept {
    if (mask64 == 0ULL) return;
    for (uint32_t nb = 0; nb < 16u; ++nb) {
        const uint32_t idx = static_cast<uint32_t>((mask64 >> (4u * nb)) & 0xFULL);
        if (idx != 0u) {
            ssse3_xor_buf(dst, table_16x16 + static_cast<size_t>(nb * 16u + idx) * strip_stride, strip_len);
        }
    }
}

void ssse3_plane_0transpose_mul_theta(
    uint8_t* R_planes,
    const uint8_t* A_planes,
    const uint8_t* B_planes,
    uint32_t num_blocks8,
    size_t strip_bytes) noexcept
{
    const __m128i shuf_rol8 = _mm_setr_epi8(7, 0, 1, 2, 3, 4, 5, 6, 15, 8, 9, 10, 11, 12, 13, 14);
    for (uint32_t blk = 0; blk < num_blocks8; ++blk) {
        const size_t base = static_cast<size_t>(blk) * 8u * strip_bytes;
        const uint8_t* A = A_planes + base;
        const uint8_t* B = B_planes + base;
        uint8_t* R       = R_planes + base;
        size_t off = 0;
        for (; off + 16 <= strip_bytes; off += 16) {
            const __m128i b7 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(B + 7 * strip_bytes + off));
            const __m128i hi = _mm_srli_epi64(b7, 56);
            // Reverse plane order 7..0 guarantees R == A and R == B in-place safety!
            _mm_storeu_si128(reinterpret_cast<__m128i*>(R + 7 * strip_bytes + off),
                _mm_xor_si128(_mm_loadu_si128(reinterpret_cast<const __m128i*>(A + 7 * strip_bytes + off)),
                              _mm_loadu_si128(reinterpret_cast<const __m128i*>(B + 6 * strip_bytes + off))));
            _mm_storeu_si128(reinterpret_cast<__m128i*>(R + 6 * strip_bytes + off),
                _mm_xor_si128(_mm_loadu_si128(reinterpret_cast<const __m128i*>(A + 6 * strip_bytes + off)),
                              _mm_loadu_si128(reinterpret_cast<const __m128i*>(B + 5 * strip_bytes + off))));
            _mm_storeu_si128(reinterpret_cast<__m128i*>(R + 5 * strip_bytes + off),
                _mm_xor_si128(_mm_loadu_si128(reinterpret_cast<const __m128i*>(A + 5 * strip_bytes + off)),
                              _mm_loadu_si128(reinterpret_cast<const __m128i*>(B + 4 * strip_bytes + off))));
            _mm_storeu_si128(reinterpret_cast<__m128i*>(R + 4 * strip_bytes + off),
                _mm_xor_si128(_mm_xor_si128(_mm_loadu_si128(reinterpret_cast<const __m128i*>(A + 4 * strip_bytes + off)),
                                            _mm_loadu_si128(reinterpret_cast<const __m128i*>(B + 3 * strip_bytes + off))), hi));
            _mm_storeu_si128(reinterpret_cast<__m128i*>(R + 3 * strip_bytes + off),
                _mm_xor_si128(_mm_xor_si128(_mm_loadu_si128(reinterpret_cast<const __m128i*>(A + 3 * strip_bytes + off)),
                                            _mm_loadu_si128(reinterpret_cast<const __m128i*>(B + 2 * strip_bytes + off))), hi));
            _mm_storeu_si128(reinterpret_cast<__m128i*>(R + 2 * strip_bytes + off),
                _mm_xor_si128(_mm_loadu_si128(reinterpret_cast<const __m128i*>(A + 2 * strip_bytes + off)),
                              _mm_loadu_si128(reinterpret_cast<const __m128i*>(B + 1 * strip_bytes + off))));
            _mm_storeu_si128(reinterpret_cast<__m128i*>(R + 1 * strip_bytes + off),
                _mm_xor_si128(_mm_xor_si128(_mm_loadu_si128(reinterpret_cast<const __m128i*>(A + 1 * strip_bytes + off)),
                                            _mm_loadu_si128(reinterpret_cast<const __m128i*>(B + 0 * strip_bytes + off))), hi));
            _mm_storeu_si128(reinterpret_cast<__m128i*>(R + 0 * strip_bytes + off),
                _mm_xor_si128(_mm_loadu_si128(reinterpret_cast<const __m128i*>(A + 0 * strip_bytes + off)), _mm_shuffle_epi8(b7, shuf_rol8)));
        }
        if (off < strip_bytes) {
            wh3_scalar_plane_0transpose_tail(R, A, B, strip_bytes, off);
        }
    }
}

void ssse3_gf64_matvec_lanes(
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
                ssse3_xor_buf(dst, src, num_u64_lanes * 8u);
                continue;
            }
            for (size_t ln = 0; ln < num_u64_lanes; ++ln) {
                uint64_t sv = 0, dv = 0;
                std::memcpy(&sv, src + ln * 8u, 8);
                if (sv != 0ULL) {
                    std::memcpy(&dv, dst + ln * 8u, 8);
                    dv ^= clmul_gf64(coeff, sv);
                    std::memcpy(dst + ln * 8u, &dv, 8);
                }
            }
        }
    }
}

inline __m128i ssse3_gf8_mul_vec(__m128i v, __m128i t_lo, __m128i t_hi, __m128i mask0f) noexcept {
    const __m128i lo = _mm_and_si128(v, mask0f);
    const __m128i hi = _mm_and_si128(_mm_srli_epi16(v, 4), mask0f);
    return _mm_xor_si128(_mm_shuffle_epi8(t_lo, lo), _mm_shuffle_epi8(t_hi, hi));
}

void ssse3_r0_gf8_mul_add(uint8_t* dst, const uint8_t* src, uint8_t coeff, size_t len) noexcept {
    if (coeff == 0u) return;
    if (coeff == 1u) { ssse3_xor_buf(dst, src, len); return; }
    alignas(16) uint8_t lut_lo[16], lut_hi[16];
    gf8_build_nibble_luts(coeff, lut_lo, lut_hi);
    const __m128i t_lo   = _mm_load_si128(reinterpret_cast<const __m128i*>(lut_lo));
    const __m128i t_hi   = _mm_load_si128(reinterpret_cast<const __m128i*>(lut_hi));
    const __m128i mask0f = _mm_set1_epi8(0x0F);
    size_t i = 0;
    for (; i + 16 <= len; i += 16) {
        const __m128i v = _mm_loadu_si128(reinterpret_cast<const __m128i*>(src + i));
        const __m128i d = _mm_loadu_si128(reinterpret_cast<const __m128i*>(dst + i));
        _mm_storeu_si128(reinterpret_cast<__m128i*>(dst + i),
            _mm_xor_si128(d, ssse3_gf8_mul_vec(v, t_lo, t_hi, mask0f)));
    }
    for (; i < len; ++i) {
        const uint8_t v = src[i];
        dst[i] ^= static_cast<uint8_t>(lut_lo[v & 0x0Fu] ^ lut_hi[v >> 4]);
    }
}

void ssse3_r0_gf16_mul_add(uint8_t* dst, const uint8_t* src, uint16_t coeff, size_t even_len) noexcept {
    if (coeff == 0u) return;
    if (coeff == 1u) { ssse3_xor_buf(dst, src, even_len); return; }
    const uint8_t a  = static_cast<uint8_t>(coeff & 0xFFu);
    const uint8_t b  = static_cast<uint8_t>((coeff >> 8) & 0xFFu);
    const uint8_t kb = gf8_mul_ref(WH3_GF16_KAPPA, b);
    const uint8_t ab = static_cast<uint8_t>(a ^ b);
    alignas(16) uint8_t a_lo[16], a_hi[16], kb_lo[16], kb_hi[16], b_lo[16], b_hi[16], ab_lo[16], ab_hi[16];
    gf8_build_nibble_luts(a,  a_lo,  a_hi);
    gf8_build_nibble_luts(kb, kb_lo, kb_hi);
    gf8_build_nibble_luts(b,  b_lo,  b_hi);
    gf8_build_nibble_luts(ab, ab_lo, ab_hi);
    const __m128i ta_lo  = _mm_load_si128(reinterpret_cast<const __m128i*>(a_lo));
    const __m128i ta_hi  = _mm_load_si128(reinterpret_cast<const __m128i*>(a_hi));
    const __m128i tkb_lo = _mm_load_si128(reinterpret_cast<const __m128i*>(kb_lo));
    const __m128i tkb_hi = _mm_load_si128(reinterpret_cast<const __m128i*>(kb_hi));
    const __m128i tb_lo  = _mm_load_si128(reinterpret_cast<const __m128i*>(b_lo));
    const __m128i tb_hi  = _mm_load_si128(reinterpret_cast<const __m128i*>(b_hi));
    const __m128i tab_lo = _mm_load_si128(reinterpret_cast<const __m128i*>(ab_lo));
    const __m128i tab_hi = _mm_load_si128(reinterpret_cast<const __m128i*>(ab_hi));
    const __m128i mask0f = _mm_set1_epi8(0x0F);
    const __m128i swap_adj = _mm_setr_epi8(1, 0, 3, 2, 5, 4, 7, 6, 9, 8, 11, 10, 13, 12, 15, 14);
    const __m128i odd_mask = _mm_setr_epi8(0, -1, 0, -1, 0, -1, 0, -1, 0, -1, 0, -1, 0, -1, 0, -1);

    size_t i = 0;
    for (; i + 16 <= even_len; i += 16) {
        const __m128i v  = _mm_loadu_si128(reinterpret_cast<const __m128i*>(src + i));
        const __m128i vs = _mm_shuffle_epi8(v, swap_adj);
        const __m128i diag_ev = ssse3_gf8_mul_vec(v,  ta_lo,  ta_hi,  mask0f);
        const __m128i diag_od = ssse3_gf8_mul_vec(v,  tab_lo, tab_hi, mask0f);
        const __m128i crs_ev  = ssse3_gf8_mul_vec(vs, tkb_lo, tkb_hi, mask0f);
        const __m128i crs_od  = ssse3_gf8_mul_vec(vs, tb_lo,  tb_hi,  mask0f);
        const __m128i diag = _mm_blendv_epi8(diag_ev, diag_od, odd_mask);
        const __m128i crs  = _mm_blendv_epi8(crs_ev,  crs_od,  odd_mask);
        const __m128i d    = _mm_loadu_si128(reinterpret_cast<const __m128i*>(dst + i));
        _mm_storeu_si128(reinterpret_cast<__m128i*>(dst + i), _mm_xor_si128(d, _mm_xor_si128(diag, crs)));
    }
    if (i < even_len) {
        wh3_kernels_scalar().r0_gf16_mul_add(dst + i, src + i, coeff, even_len - i);
    }
}

// Shared-nibble 2-row x 64B (4-XMM) register-tiled SSSE3 GF(2^8) GEMM
void ssse3_r0_gf8_matmul(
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
    const __m128i mask0f = _mm_set1_epi8(0x0F);
    uint32_t r = 0u;
    for (; r + 2u <= n_rows; r += 2u) {
        uint8_t* d0 = dst_ptrs[r + 0u] + dst_off;
        uint8_t* d1 = dst_ptrs[r + 1u] + dst_off;
        const uint8_t* cr0 = coeffs_rxc + static_cast<size_t>(r + 0u) * n_cols;
        const uint8_t* cr1 = coeffs_rxc + static_cast<size_t>(r + 1u) * n_cols;
        size_t off = 0u;
        for (; off + 64u <= len; off += 64u) {
            __m128i a0_0 = _mm_setzero_si128(), a0_1 = _mm_setzero_si128(), a0_2 = _mm_setzero_si128(), a0_3 = _mm_setzero_si128();
            __m128i a1_0 = _mm_setzero_si128(), a1_1 = _mm_setzero_si128(), a1_2 = _mm_setzero_si128(), a1_3 = _mm_setzero_si128();
            for (uint32_t c = 0; c < n_cols; ++c) {
                const uint8_t c0 = cr0[c], c1 = cr1[c];
                if ((c0 | c1) == 0u) continue;
                alignas(16) uint8_t l0_lo[16], l0_hi[16], l1_lo[16], l1_hi[16];
                gf8_build_nibble_luts(c0, l0_lo, l0_hi);
                gf8_build_nibble_luts(c1, l1_lo, l1_hi);
                const __m128i t0_lo = _mm_load_si128(reinterpret_cast<const __m128i*>(l0_lo));
                const __m128i t0_hi = _mm_load_si128(reinterpret_cast<const __m128i*>(l0_hi));
                const __m128i t1_lo = _mm_load_si128(reinterpret_cast<const __m128i*>(l1_lo));
                const __m128i t1_hi = _mm_load_si128(reinterpret_cast<const __m128i*>(l1_hi));
                const uint8_t* sp = src_ptrs[c] + src_off + off;
                auto step = [&](int k, __m128i& r0a, __m128i& r1a) {
                    const __m128i v  = _mm_loadu_si128(reinterpret_cast<const __m128i*>(sp + k * 16));
                    const __m128i lo = _mm_and_si128(v, mask0f);
                    const __m128i hi = _mm_and_si128(_mm_srli_epi16(v, 4), mask0f);
                    r0a = _mm_xor_si128(r0a, _mm_xor_si128(_mm_shuffle_epi8(t0_lo, lo), _mm_shuffle_epi8(t0_hi, hi)));
                    r1a = _mm_xor_si128(r1a, _mm_xor_si128(_mm_shuffle_epi8(t1_lo, lo), _mm_shuffle_epi8(t1_hi, hi)));
                };
                step(0, a0_0, a1_0);
                step(1, a0_1, a1_1);
                step(2, a0_2, a1_2);
                step(3, a0_3, a1_3);
            }
            _mm_storeu_si128(reinterpret_cast<__m128i*>(d0 + off +  0), a0_0);
            _mm_storeu_si128(reinterpret_cast<__m128i*>(d0 + off + 16), a0_1);
            _mm_storeu_si128(reinterpret_cast<__m128i*>(d0 + off + 32), a0_2);
            _mm_storeu_si128(reinterpret_cast<__m128i*>(d0 + off + 48), a0_3);
            _mm_storeu_si128(reinterpret_cast<__m128i*>(d1 + off +  0), a1_0);
            _mm_storeu_si128(reinterpret_cast<__m128i*>(d1 + off + 16), a1_1);
            _mm_storeu_si128(reinterpret_cast<__m128i*>(d1 + off + 32), a1_2);
            _mm_storeu_si128(reinterpret_cast<__m128i*>(d1 + off + 48), a1_3);
        }
        if (off < len) {
            std::memset(d0 + off, 0, len - off);
            std::memset(d1 + off, 0, len - off);
            for (uint32_t c = 0; c < n_cols; ++c) {
                if (cr0[c]) ssse3_r0_gf8_mul_add(d0 + off, src_ptrs[c] + src_off + off, cr0[c], len - off);
                if (cr1[c]) ssse3_r0_gf8_mul_add(d1 + off, src_ptrs[c] + src_off + off, cr1[c], len - off);
            }
        }
    }
    for (; r < n_rows; ++r) {
        uint8_t* dst = dst_ptrs[r] + dst_off;
        std::memset(dst, 0, len);
        const uint8_t* cr = coeffs_rxc + static_cast<size_t>(r) * n_cols;
        for (uint32_t c = 0; c < n_cols; ++c) {
            if (cr[c]) ssse3_r0_gf8_mul_add(dst, src_ptrs[c] + src_off, cr[c], len);
        }
    }
}

void ssse3_r0_gf16_matmul(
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
            if (cr[c]) ssse3_r0_gf16_mul_add(dst, src_ptrs[c] + src_off, cr[c], even_len);
        }
    }
}

template <typename ColIdx>
void ssse3_propagate_peel_64b_tmpl(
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
        __m128i a0 = _mm_setzero_si128(), a1 = a0, a2 = a0, a3 = a0;
        for (uint32_t i = 0; i < d; ++i) {
            _mm_prefetch(reinterpret_cast<const char*>(slab_buf + static_cast<size_t>(ep[i + 36u]) * 64u), _MM_HINT_T0);
            const uint8_t* sp = slab_buf + static_cast<size_t>(ep[i]) * 64u;
            a0 = _mm_xor_si128(a0, _mm_load_si128(reinterpret_cast<const __m128i*>(sp +  0)));
            a1 = _mm_xor_si128(a1, _mm_load_si128(reinterpret_cast<const __m128i*>(sp + 16)));
            a2 = _mm_xor_si128(a2, _mm_load_si128(reinterpret_cast<const __m128i*>(sp + 32)));
            a3 = _mm_xor_si128(a3, _mm_load_si128(reinterpret_cast<const __m128i*>(sp + 48)));
        }
        ep += d;
        uint8_t* dp = slab_buf + static_cast<size_t>(piv_col[t]) * 64u;
        _mm_store_si128(reinterpret_cast<__m128i*>(dp +  0), a0);
        _mm_store_si128(reinterpret_cast<__m128i*>(dp + 16), a1);
        _mm_store_si128(reinterpret_cast<__m128i*>(dp + 32), a2);
        _mm_store_si128(reinterpret_cast<__m128i*>(dp + 48), a3);
    }
    alignas(16) uint64_t tmp[8];
    const ColIdx* rp = res_edges;
    for (uint32_t k = 0; k < q_count; ++k) {
        const uint32_t d = res_deg[k];
        __m128i a0 = _mm_setzero_si128(), a1 = a0, a2 = a0, a3 = a0;
        for (uint32_t i = 0; i < d; ++i) {
            const uint8_t* sp = slab_buf + static_cast<size_t>(rp[i]) * 64u;
            a0 = _mm_xor_si128(a0, _mm_load_si128(reinterpret_cast<const __m128i*>(sp +  0)));
            a1 = _mm_xor_si128(a1, _mm_load_si128(reinterpret_cast<const __m128i*>(sp + 16)));
            a2 = _mm_xor_si128(a2, _mm_load_si128(reinterpret_cast<const __m128i*>(sp + 32)));
            a3 = _mm_xor_si128(a3, _mm_load_si128(reinterpret_cast<const __m128i*>(sp + 48)));
        }
        rp += d;
        _mm_store_si128(reinterpret_cast<__m128i*>(tmp + 0), a0);
        _mm_store_si128(reinterpret_cast<__m128i*>(tmp + 2), a1);
        _mm_store_si128(reinterpret_cast<__m128i*>(tmp + 4), a2);
        _mm_store_si128(reinterpret_cast<__m128i*>(tmp + 6), a3);
        uint64_t* out = work_bres + static_cast<size_t>(k) * bwords + w_off;
        for (uint32_t w = 0; w < w_cnt; ++w) out[w] = tmp[w];
    }
}

void ssse3_propagate_peel_64b_u16(uint8_t* sb, const uint16_t* pc, const uint16_t* pd, const uint16_t* pe, const uint64_t* hd, uint32_t ts, uint32_t p0, const uint16_t* rd, const uint16_t* re, uint32_t qc, uint64_t* wb, uint32_t bw, uint32_t wo, uint32_t wc) noexcept {
    ssse3_propagate_peel_64b_tmpl<uint16_t>(sb, pc, pd, pe, hd, ts, p0, rd, re, qc, wb, bw, wo, wc);
}
void ssse3_propagate_peel_64b_u32(uint8_t* sb, const uint32_t* pc, const uint16_t* pd, const uint32_t* pe, const uint64_t* hd, uint32_t ts, uint32_t p0, const uint16_t* rd, const uint32_t* re, uint32_t qc, uint64_t* wb, uint32_t bw, uint32_t wo, uint32_t wc) noexcept {
    ssse3_propagate_peel_64b_tmpl<uint32_t>(sb, pc, pd, pe, hd, ts, p0, rd, re, qc, wb, bw, wo, wc);
}

template <typename ColIdx>
void ssse3_exec_peel_stage2_tmpl(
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
            const uint32_t r = piv_row[t];
            const uint32_t d = peel_deg[t];
            __m128i a0, a1, a2, a3;
            if (r < rx_view.n_rx) {
                const uint8_t* rp = rx_view.ptr(r);
                a0 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(rp +  0));
                a1 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(rp + 16));
                a2 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(rp + 32));
                a3 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(rp + 48));
            } else {
                a0 = a1 = a2 = a3 = _mm_setzero_si128();
            }
            for (uint32_t i = 0u; i < d; ++i) {
                const uint8_t* sp = col_base + static_cast<size_t>(ep[i]) * col_stride;
                a0 = _mm_xor_si128(a0, _mm_loadu_si128(reinterpret_cast<const __m128i*>(sp +  0)));
                a1 = _mm_xor_si128(a1, _mm_loadu_si128(reinterpret_cast<const __m128i*>(sp + 16)));
                a2 = _mm_xor_si128(a2, _mm_loadu_si128(reinterpret_cast<const __m128i*>(sp + 32)));
                a3 = _mm_xor_si128(a3, _mm_loadu_si128(reinterpret_cast<const __m128i*>(sp + 48)));
            }
            ep += d;
            uint8_t* dp = col_base + static_cast<size_t>(piv_col[t]) * col_stride;
            _mm_storeu_si128(reinterpret_cast<__m128i*>(dp +  0), a0);
            _mm_storeu_si128(reinterpret_cast<__m128i*>(dp + 16), a1);
            _mm_storeu_si128(reinterpret_cast<__m128i*>(dp + 32), a2);
            _mm_storeu_si128(reinterpret_cast<__m128i*>(dp + 48), a3);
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
            ssse3_xor_buf(dp, col_base + static_cast<size_t>(ep[i]) * col_stride, strip_len);
        }
        ep += d;
    }
}

void ssse3_exec_peel_stage2_u16(uint8_t* cb, size_t cs, const Wh3RxStripView& rv, const uint32_t* pr, const uint16_t* pc, const uint16_t* pd, const uint16_t* pe, uint32_t ts, uint32_t te, size_t sl) noexcept {
    ssse3_exec_peel_stage2_tmpl<uint16_t>(cb, cs, rv, pr, pc, pd, pe, ts, te, sl);
}
void ssse3_exec_peel_stage2_u32(uint8_t* cb, size_t cs, const Wh3RxStripView& rv, const uint32_t* pr, const uint32_t* pc, const uint16_t* pd, const uint32_t* pe, uint32_t ts, uint32_t te, size_t sl) noexcept {
    ssse3_exec_peel_stage2_tmpl<uint32_t>(cb, cs, rv, pr, pc, pd, pe, ts, te, sl);
}

constexpr Wh3KernelTable kSsse3Table = {
    "SSSE3",
    WirehairV3Isa_SSSE3,
    ssse3_xor_buf,
    ssse3_xor_assign_multi,
    ssse3_xor_accum_multi,
    ssse3_build_tag64_table,
    ssse3_apply_tag64_table,
    ssse3_plane_0transpose_mul_theta,
    ssse3_gf64_matvec_lanes,
    ssse3_r0_gf8_mul_add,
    ssse3_r0_gf16_mul_add,
    wh3_scalar_r0_gf32_mul_add,
    ssse3_r0_gf8_matmul,
    ssse3_r0_gf16_matmul,
    wh3_scalar_r0_gf32_matmul,
    nullptr,
    wh3_scalar_sample_feistel_cands,
    wh3_scalar_fpe_bijection_batch,
    wh3_scalar_xor_aux_masks_u16,
    wh3_scalar_xor_aux_masks_u32,
    wh3_scalar_accum_sketch8_tags,
    ssse3_propagate_peel_64b_u16,
    ssse3_propagate_peel_64b_u32,
    ssse3_exec_peel_stage2_u16,
    ssse3_exec_peel_stage2_u32,
    wh3_scalar_exec_res_rhs_u16,
    wh3_scalar_exec_res_rhs_u32,
    wh3_scalar_accum_sketch8_strip,
    wh3_scalar_finalize_enc_cols,
    wh3_scalar_finalize_dec_out_u16,
    wh3_scalar_finalize_dec_out_u32,
    wh3_scalar_exec_peel_homog_u16,
    wh3_scalar_exec_peel_homog_u32,
    wh3_scalar_exec_m4ri_targets
};

} // namespace

const Wh3KernelTable& wh3_kernels_ssse3() noexcept {
    return kSsse3Table;
}

} // namespace wirehair_v3
