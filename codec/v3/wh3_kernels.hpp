#pragma once

#include <wirehair/wirehair_v3.h>
#include <cstddef>
#include <cstdint>
#include <cstring>

namespace wirehair_v3 {

#if defined(__SIZEOF_INT128__)
__extension__ using wh3_u128 = unsigned __int128;
#endif

// ============================================================================
// Portable Field Constants & Exact Reference Helpers
//   - GF(2^8)  : F_2[z] / (z^8 + z^4 + z^3 + z + 1), 0x11B (AES / GFNI native)
//   - GF(2^16) : GF(2^8)[u] / (u^2 + u + 0x20), Tr(0x20) = 1
//   - GF(2^32) : GF(2^16)[v] / (v^2 + v + 0x20*u), Tr(0x20*u) = 1
//   - GF(2^64) : F_2[x] / (x^64 + x^4 + x^3 + x + 1), 0x1B
// ============================================================================

inline constexpr uint8_t  WH3_GF8_POLY   = 0x1Bu;
inline constexpr uint8_t  WH3_GF16_KAPPA = 0x20u;
inline constexpr uint64_t WH3_GF64_POLY  = 0x1BULL;

inline constexpr uint8_t gf8_mul_ref(uint8_t a, uint8_t b) noexcept {
    uint8_t p = 0;
    for (int i = 0; i < 8; ++i) {
        if ((b >> i) & 1u) {
            p ^= a;
        }
        const uint8_t hi = static_cast<uint8_t>(a >> 7);
        a = static_cast<uint8_t>(a << 1);
        if (hi) {
            a ^= WH3_GF8_POLY;
        }
    }
    return p;
}

struct Wh3Gf8Tables {
    uint8_t exp[512];
    uint8_t log[256];
    uint8_t inv[256];
};

consteval Wh3Gf8Tables wh3_make_gf8_tables() noexcept {
    Wh3Gf8Tables t{};
    uint8_t cur = 1u;
    for (uint32_t i = 0; i < 255u; ++i) {
        t.exp[i]        = cur;
        t.exp[i + 255u] = cur;
        t.log[cur]      = static_cast<uint8_t>(i);
        cur = gf8_mul_ref(cur, 0x03u); // 0x03 = (z + 1) is primitive mod 0x11B
    }
    t.exp[510] = 1u;
    t.exp[511] = 0u;
    t.log[0]   = 0u;
    t.inv[0]   = 0u;
    for (uint32_t a = 1u; a < 256u; ++a) {
        t.inv[a] = t.exp[255u - t.log[a]];
    }
    return t;
}

inline constexpr Wh3Gf8Tables WH3_GF8_TAB = wh3_make_gf8_tables();
static_assert(WH3_GF8_TAB.exp[255] == 1u && WH3_GF8_TAB.inv[0x53] == 0xCAu,
              "GF(2^8) 0x11B table sanity check (AES S-box 0x53^-1 == 0xCA)");

inline uint8_t gf8_mul_fast(uint8_t a, uint8_t b) noexcept {
    if (a == 0u || b == 0u) return 0u;
    return WH3_GF8_TAB.exp[static_cast<uint32_t>(WH3_GF8_TAB.log[a]) + WH3_GF8_TAB.log[b]];
}

inline uint8_t gf8_inv_ref(uint8_t a) noexcept {
    return WH3_GF8_TAB.inv[a];
}

inline uint16_t gf16_mul_ref(uint16_t x, uint16_t y) noexcept {
    const uint8_t a = static_cast<uint8_t>(x & 0xFFu);
    const uint8_t b = static_cast<uint8_t>((x >> 8) & 0xFFu);
    const uint8_t c = static_cast<uint8_t>(y & 0xFFu);
    const uint8_t d = static_cast<uint8_t>((y >> 8) & 0xFFu);
    const uint8_t ac = gf8_mul_fast(a, c);
    const uint8_t bd = gf8_mul_fast(b, d);
    const uint8_t ad_bc = static_cast<uint8_t>(
        gf8_mul_fast(static_cast<uint8_t>(a ^ b), static_cast<uint8_t>(c ^ d)) ^ ac);
    const uint8_t lo = static_cast<uint8_t>(ac ^ gf8_mul_fast(WH3_GF16_KAPPA, bd));
    const uint8_t hi = ad_bc;
    return static_cast<uint16_t>(lo) | (static_cast<uint16_t>(hi) << 8);
}

inline uint16_t gf16_inv_ref(uint16_t x) noexcept {
    if (x == 0u) return 0u;
    const uint8_t a = static_cast<uint8_t>(x & 0xFFu);
    const uint8_t b = static_cast<uint8_t>((x >> 8) & 0xFFu);
    const uint8_t conj_a = static_cast<uint8_t>(a ^ b);
    const uint8_t norm = static_cast<uint8_t>(
        gf8_mul_fast(a, conj_a) ^ gf8_mul_fast(WH3_GF16_KAPPA, gf8_mul_fast(b, b)));
    const uint8_t inv_n = WH3_GF8_TAB.inv[norm];
    return static_cast<uint16_t>(gf8_mul_fast(conj_a, inv_n)) |
           (static_cast<uint16_t>(gf8_mul_fast(b, inv_n)) << 8);
}

inline uint16_t gf16_mul_kappa_u(uint16_t y) noexcept {
    const uint8_t c = static_cast<uint8_t>(y & 0xFFu);
    const uint8_t d = static_cast<uint8_t>((y >> 8) & 0xFFu);
    constexpr uint8_t k2 = gf8_mul_ref(WH3_GF16_KAPPA, WH3_GF16_KAPPA);
    const uint8_t lo = gf8_mul_fast(k2, d);
    const uint8_t hi = gf8_mul_fast(WH3_GF16_KAPPA, static_cast<uint8_t>(c ^ d));
    return static_cast<uint16_t>(lo) | (static_cast<uint16_t>(hi) << 8);
}

inline uint32_t gf32_mul_ref(uint32_t x, uint32_t y) noexcept {
    const uint16_t a = static_cast<uint16_t>(x & 0xFFFFu);
    const uint16_t b = static_cast<uint16_t>((x >> 16) & 0xFFFFu);
    const uint16_t c = static_cast<uint16_t>(y & 0xFFFFu);
    const uint16_t d = static_cast<uint16_t>((y >> 16) & 0xFFFFu);
    const uint16_t ac = gf16_mul_ref(a, c);
    const uint16_t bd = gf16_mul_ref(b, d);
    const uint16_t hi = static_cast<uint16_t>(
        gf16_mul_ref(static_cast<uint16_t>(a ^ b), static_cast<uint16_t>(c ^ d)) ^ ac);
    const uint16_t lo = static_cast<uint16_t>(ac ^ gf16_mul_kappa_u(bd));
    return static_cast<uint32_t>(lo) | (static_cast<uint32_t>(hi) << 16);
}

inline uint32_t gf32_inv_ref(uint32_t x) noexcept {
    if (x == 0u) return 0u;
    const uint16_t a = static_cast<uint16_t>(x & 0xFFFFu);
    const uint16_t b = static_cast<uint16_t>((x >> 16) & 0xFFFFu);
    const uint16_t conj_a = static_cast<uint16_t>(a ^ b);
    const uint16_t norm = static_cast<uint16_t>(
        gf16_mul_ref(a, conj_a) ^ gf16_mul_kappa_u(gf16_mul_ref(b, b)));
    const uint16_t inv_n = gf16_inv_ref(norm);
    return static_cast<uint32_t>(gf16_mul_ref(conj_a, inv_n)) |
           (static_cast<uint32_t>(gf16_mul_ref(b, inv_n)) << 16);
}

// Compute the 4x4 GF(2^8)-linear action matrix M[out_byte][in_byte] of multiplying by `coeff` in GF(2^32)
inline void gf32_expand_byte_matrix(uint32_t coeff, uint8_t M[4][4]) noexcept {
    for (int col = 0; col < 4; ++col) {
        const uint32_t basis = 1u << (8 * col);
        const uint32_t prod  = gf32_mul_ref(coeff, basis);
        M[0][col] = static_cast<uint8_t>(prod & 0xFFu);
        M[1][col] = static_cast<uint8_t>((prod >> 8) & 0xFFu);
        M[2][col] = static_cast<uint8_t>((prod >> 16) & 0xFFu);
        M[3][col] = static_cast<uint8_t>((prod >> 24) & 0xFFu);
    }
}

// Portable branchless 4-bit Comb GF(2^64) multiply modulo x^64 + x^4 + x^3 + x + 1 (0x1B)
inline uint64_t gf64_mul_theta(uint64_t x) noexcept {
    const uint64_t hi = x >> 63;
    return (x << 1) ^ ((0ULL - hi) & WH3_GF64_POLY);
}

inline uint64_t gf64_mul_ref(uint64_t a, uint64_t b) noexcept {
    uint64_t tab[16];
    tab[0] = 0ULL;
    tab[1] = a;
    tab[2] = gf64_mul_theta(tab[1]);
    tab[4] = gf64_mul_theta(tab[2]);
    tab[8] = gf64_mul_theta(tab[4]);
    for (uint32_t m = 3; m < 16; ++m) {
        if ((m & (m - 1u)) != 0u) {
            const uint32_t lsb = m & (0u - m);
            tab[m] = tab[m ^ lsb] ^ tab[lsb];
        }
    }
    uint64_t res = 0ULL;
    for (int nib = 15; nib >= 0; --nib) {
        if (nib != 15) {
            res = gf64_mul_theta(gf64_mul_theta(gf64_mul_theta(gf64_mul_theta(res))));
        }
        res ^= tab[(b >> (4 * nib)) & 0xFULL];
    }
    return res;
}

inline uint64_t gf64_inv_ref(uint64_t a) noexcept {
    if (a == 0ULL) return 0ULL;
    // Itoh-Tsujii addition chain for a^(2^64 - 2): 63 squarings + 11 multiplies!
    auto sq_n = [](uint64_t x, int n) noexcept -> uint64_t {
        for (int i = 0; i < n; ++i) x = gf64_mul_ref(x, x);
        return x;
    };
    const uint64_t x1  = a;                                 // 2^1 - 1
    const uint64_t x2  = gf64_mul_ref(sq_n(x1,  1), x1);    // 2^2 - 1
    const uint64_t x4  = gf64_mul_ref(sq_n(x2,  2), x2);    // 2^4 - 1
    const uint64_t x8  = gf64_mul_ref(sq_n(x4,  4), x4);    // 2^8 - 1
    const uint64_t x16 = gf64_mul_ref(sq_n(x8,  8), x8);    // 2^16 - 1
    const uint64_t x32 = gf64_mul_ref(sq_n(x16, 16), x16);  // 2^32 - 1
    const uint64_t x48 = gf64_mul_ref(sq_n(x32, 16), x16);  // 2^48 - 1
    const uint64_t x56 = gf64_mul_ref(sq_n(x48,  8), x8);   // 2^56 - 1
    const uint64_t x60 = gf64_mul_ref(sq_n(x56,  4), x4);   // 2^60 - 1
    const uint64_t x62 = gf64_mul_ref(sq_n(x60,  2), x2);   // 2^62 - 1
    const uint64_t x63 = gf64_mul_ref(sq_n(x62,  1), x1);   // 2^63 - 1
    return gf64_mul_ref(x63, x63);                          // 2^64 - 2
}

// Build low/high 16-byte nibble multiplication LUTs for GF(2^8) mod 0x11B
inline void gf8_build_nibble_luts(uint8_t coeff, uint8_t lut_lo[16], uint8_t lut_hi[16]) noexcept {
    lut_lo[0] = 0u;
    lut_hi[0] = 0u;
    uint8_t p1 = coeff;
    uint8_t p2 = gf8_mul_ref(p1, 0x02u);
    uint8_t p4 = gf8_mul_ref(p2, 0x02u);
    uint8_t p8 = gf8_mul_ref(p4, 0x02u);
    uint8_t q1 = gf8_mul_ref(p8, 0x02u);
    uint8_t q2 = gf8_mul_ref(q1, 0x02u);
    uint8_t q4 = gf8_mul_ref(q2, 0x02u);
    uint8_t q8 = gf8_mul_ref(q4, 0x02u);
    for (uint32_t m = 1; m < 16; ++m) {
        lut_lo[m] = static_cast<uint8_t>(
            ((m & 1u) ? p1 : 0u) ^ ((m & 2u) ? p2 : 0u) ^
            ((m & 4u) ? p4 : 0u) ^ ((m & 8u) ? p8 : 0u));
        lut_hi[m] = static_cast<uint8_t>(
            ((m & 1u) ? q1 : 0u) ^ ((m & 2u) ? q2 : 0u) ^
            ((m & 4u) ? q4 : 0u) ^ ((m & 8u) ? q8 : 0u));
    }
}

// ============================================================================
// Multi-ISA Dispatch Table (Isolated Per-TU Implementations)
// ============================================================================

struct Wh3KernelTable {
    const char*           name;
    WirehairV3IsaOverride isa_id;

    // dst[0..len-1] ^= src[0..len-1]
    void (*xor_buf)(uint8_t* dst, const uint8_t* src, size_t len) noexcept;

    // dst[0..len-1] = srcs[0] ^ srcs[1] ^ ... ^ srcs[count-1]  (count >= 1)
    void (*xor_assign_multi)(
        uint8_t* dst,
        const uint8_t* const* srcs,
        uint32_t count,
        size_t len) noexcept;

    // dst[0..len-1] ^= srcs[0] ^ srcs[1] ^ ... ^ srcs[count-1] (count >= 1)
    void (*xor_accum_multi)(
        uint8_t* dst,
        const uint8_t* const* srcs,
        uint32_t count,
        size_t len) noexcept;

    // Prebuild 8 x 256 subset XOR table from 64 auxiliary strips of stride `strip_stride`
    void (*build_tag64_table)(
        uint8_t* table_8x256,
        const uint8_t* aux64,
        size_t strip_stride,
        size_t strip_len) noexcept;

    // dst[0..strip_len-1] ^= sum_{b=0..7} table_8x256[(b*256 + byte_b(mask64)) * strip_stride]
    void (*apply_tag64_table)(
        uint8_t* dst,
        uint64_t mask64,
        const uint8_t* table_8x256,
        size_t strip_stride,
        size_t strip_len) noexcept;

    // Astra #2 Zero-Transpose Plane Multiply: R = A + theta * B across `num_blocks8` x 8 transposed byte-planes
    void (*plane_0transpose_mul_theta)(
        uint8_t* R_planes,
        const uint8_t* A_planes,
        const uint8_t* B_planes,
        uint32_t num_blocks8,
        size_t strip_bytes) noexcept;

    // GF(2^64) matrix-vector multiply across `num_u64_lanes` 8-byte lanes:
    // out_strips[r * lane_stride] = sum_{c=0..h_cols-1} M[r * h_cols + c] * rhs_strips[c * lane_stride]
    void (*gf64_matvec_lanes)(
        uint8_t* out_strips,
        const uint64_t* M_fxh,
        const uint8_t* rhs_strips,
        uint32_t f_rows,
        uint32_t h_cols,
        size_t lane_stride,
        size_t num_u64_lanes) noexcept;

    // R0 Nested-Tower Cauchy row kernels:
    void (*r0_gf8_mul_add)(uint8_t* dst, const uint8_t* src, uint8_t coeff, size_t len) noexcept;
    void (*r0_gf16_mul_add)(uint8_t* dst, const uint8_t* src, uint16_t coeff, size_t even_len) noexcept;
    void (*r0_gf32_mul_add)(uint8_t* dst, const uint8_t* src, uint32_t coeff, size_t mult4_len) noexcept;

    // R0 Multi-Row Register-Tiled GEMM Kernels (overwrites dst_ptrs[r][dst_off .. +len-1] directly from registers, 0 memset!):
    void (*r0_gf8_matmul)(
        uint8_t* const* dst_ptrs,
        size_t dst_off,
        const uint8_t* const* src_ptrs,
        size_t src_off,
        const uint8_t* coeffs_rxc,
        uint32_t n_rows,
        uint32_t n_cols,
        size_t len) noexcept;

    void (*r0_gf16_matmul)(
        uint8_t* const* dst_ptrs,
        size_t dst_off,
        const uint8_t* const* src_ptrs,
        size_t src_off,
        const uint16_t* coeffs_rxc,
        uint32_t n_rows,
        uint32_t n_cols,
        size_t even_len) noexcept;

    void (*r0_gf32_matmul)(
        uint8_t* const* dst_ptrs,
        size_t dst_off,
        const uint8_t* const* src_ptrs,
        size_t src_off,
        const uint32_t* coeffs_rxc,
        uint32_t n_rows,
        uint32_t n_cols,
        size_t mult4_len) noexcept;

    // Optional hardware GFNI merged e x K GF(2^8) Cauchy matrix builder (nullptr uses portable log-sum path):
    void (*r0_gf8_build_merged_cauchy)(
        uint8_t* M_merged,
        uint8_t* C_surv,
        uint8_t* scratch_3584b,
        const uint32_t* x_rep,
        const uint16_t* y_miss,
        const uint16_t* y_surv,
        uint32_t e,
        uint32_t n_surv) noexcept;
};

const Wh3KernelTable& wh3_select_kernels(WirehairV3IsaOverride override_isa) noexcept;

const Wh3KernelTable& wh3_kernels_scalar() noexcept;
const Wh3KernelTable& wh3_kernels_ssse3() noexcept;
const Wh3KernelTable& wh3_kernels_avx2() noexcept;
const Wh3KernelTable& wh3_kernels_avx2_gfni() noexcept;
const Wh3KernelTable& wh3_kernels_avx512() noexcept;
const Wh3KernelTable& wh3_kernels_avx512_gfni() noexcept;
const Wh3KernelTable& wh3_kernels_neon() noexcept;

// Shared leaf building blocks for zero-__cxa_guard constexpr kernel tables & tail cleanups:
void wh3_scalar_plane_0transpose_tail(
    uint8_t* R,
    const uint8_t* A,
    const uint8_t* B,
    size_t strip_bytes,
    size_t start_off) noexcept;
void wh3_scalar_build_tag64_table(uint8_t* table_8x256, const uint8_t* aux64, size_t strip_stride, size_t strip_len) noexcept;
void wh3_scalar_apply_tag64_table(uint8_t* dst, uint64_t mask64, const uint8_t* table_8x256, size_t strip_stride, size_t strip_len) noexcept;
void wh3_scalar_gf64_matvec_lanes(uint8_t* out_strips, const uint64_t* M_fxh, const uint8_t* rhs_strips, uint32_t f_rows, uint32_t h_cols, size_t lane_stride, size_t num_u64_lanes) noexcept;
void wh3_scalar_r0_gf16_mul_add(uint8_t* dst, const uint8_t* src, uint16_t coeff, size_t even_len) noexcept;
void wh3_scalar_r0_gf32_mul_add(uint8_t* dst, const uint8_t* src, uint32_t coeff, size_t mult4_len) noexcept;
void wh3_scalar_r0_gf8_matmul(uint8_t* const* dst_ptrs, size_t dst_off, const uint8_t* const* src_ptrs, size_t src_off, const uint8_t* coeffs_rxc, uint32_t n_rows, uint32_t n_cols, size_t len) noexcept;
void wh3_scalar_r0_gf16_matmul(uint8_t* const* dst_ptrs, size_t dst_off, const uint8_t* const* src_ptrs, size_t src_off, const uint16_t* coeffs_rxc, uint32_t n_rows, uint32_t n_cols, size_t even_len) noexcept;
void wh3_scalar_r0_gf32_matmul(uint8_t* const* dst_ptrs, size_t dst_off, const uint8_t* const* src_ptrs, size_t src_off, const uint32_t* coeffs_rxc, uint32_t n_rows, uint32_t n_cols, size_t mult4_len) noexcept;

#if defined(__x86_64__) || defined(_M_X64)
void wh3_avx2_xor_buf(uint8_t* dst, const uint8_t* src, size_t len) noexcept;
void wh3_avx2_xor_assign_multi(uint8_t* dst, const uint8_t* const* srcs, uint32_t count, size_t len) noexcept;
void wh3_avx2_xor_accum_multi(uint8_t* dst, const uint8_t* const* srcs, uint32_t count, size_t len) noexcept;
void wh3_avx2_build_tag64_table(uint8_t* table_8x256, const uint8_t* aux64, size_t strip_stride, size_t strip_len) noexcept;
void wh3_avx2_apply_tag64_table(uint8_t* dst, uint64_t mask64, const uint8_t* table_8x256, size_t strip_stride, size_t strip_len) noexcept;
void wh3_avx2_plane_0transpose_mul_theta(uint8_t* R_planes, const uint8_t* A_planes, const uint8_t* B_planes, uint32_t num_blocks8, size_t strip_bytes) noexcept;
void wh3_avx2_gf64_matvec_lanes(uint8_t* out_strips, const uint64_t* M_fxh, const uint8_t* rhs_strips, uint32_t f_rows, uint32_t h_cols, size_t lane_stride, size_t num_u64_lanes) noexcept;
void wh3_avx2_r0_gf16_matmul(uint8_t* const* dst_ptrs, size_t dst_off, const uint8_t* const* src_ptrs, size_t src_off, const uint16_t* coeffs_rxc, uint32_t n_rows, uint32_t n_cols, size_t even_len) noexcept;
void wh3_avx2_r0_gf32_matmul(uint8_t* const* dst_ptrs, size_t dst_off, const uint8_t* const* src_ptrs, size_t src_off, const uint32_t* coeffs_rxc, uint32_t n_rows, uint32_t n_cols, size_t mult4_len) noexcept;

void wh3_avx512_xor_buf(uint8_t* dst, const uint8_t* src, size_t len) noexcept;
void wh3_avx512_xor_assign_multi(uint8_t* dst, const uint8_t* const* srcs, uint32_t count, size_t len) noexcept;
void wh3_avx512_xor_accum_multi(uint8_t* dst, const uint8_t* const* srcs, uint32_t count, size_t len) noexcept;
void wh3_avx512_build_tag64_table(uint8_t* table_8x256, const uint8_t* aux64, size_t strip_stride, size_t strip_len) noexcept;
void wh3_avx512_apply_tag64_table(uint8_t* dst, uint64_t mask64, const uint8_t* table_8x256, size_t strip_stride, size_t strip_len) noexcept;
void wh3_avx512_plane_0transpose_mul_theta(uint8_t* R_planes, const uint8_t* A_planes, const uint8_t* B_planes, uint32_t num_blocks8, size_t strip_bytes) noexcept;
#endif

} // namespace wirehair_v3
