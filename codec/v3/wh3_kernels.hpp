#pragma once

#include <wirehair/wirehair_v3.h>
#include <stddef.h>
#include <stdint.h>

namespace wirehair_v3 {

#if defined(__SIZEOF_INT128__)
__extension__ using wh3_u128 = unsigned __int128;
#endif

// ============================================================================
// Portable Field Constants & Exact Reference Helpers
//   - GF(2^8)  : F_2[z] / (z^8 + z^4 + z^3 + z^2 + 1), 0x11D (standard primitive RS, ord(0x02) = 255)
//   - GF(2^16) : GF(2^8)[u] / (u^2 + u + 0x20), Tr_{0x11D}(0x20) = 1
//   - GF(2^32) : GF(2^16)[v] / (v^2 + v + 0x20*u), Tr_{GF16}(0x20*u) = 1
//   - GF(2^64) : F_2[x] / (x^64 + x^4 + x^3 + x + 1), 0x1B
// ============================================================================

inline constexpr uint8_t  WH3_GF8_POLY   = 0x1Du;
inline constexpr uint8_t  WH3_GF8_GEN    = 0x02u;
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
        cur = gf8_mul_ref(cur, WH3_GF8_GEN); // 0x02 = z is primitive mod 0x11D (ord = 255)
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
static_assert(WH3_GF8_TAB.exp[255] == 1u && WH3_GF8_TAB.exp[1] == 0x02u && WH3_GF8_TAB.inv[0x53] == 0x8Cu,
              "GF(2^8) 0x11D table sanity check (ord(0x02) == 255, 0x53^-1 == 0x8C)");

inline constexpr uint8_t wh3_gf8_trace_ref(uint8_t a) noexcept {
    uint8_t t = 0u, cur = a;
    for (int i = 0; i < 8; ++i) {
        t ^= cur;
        cur = gf8_mul_ref(cur, cur);
    }
    return t;
}
static_assert(wh3_gf8_trace_ref(WH3_GF16_KAPPA) == 1u,
              "Tr_{0x11D}(0x20) must equal 1 so u^2 + u + 0x20 is irreducible over GF(2^8)/0x11D");

// ============================================================================
// Hardware GFNI 0x11D Multiplication Matrices & Self-Inverse 0x11D<->0x11B Iso
// ============================================================================

inline constexpr uint64_t wh3_build_affine_qword_from_cols(const uint8_t col_map[8]) noexcept {
    uint64_t mat = 0ULL;
    for (int out_bit = 0; out_bit < 8; ++out_bit) {
        uint64_t row = 0ULL;
        for (int in_bit = 0; in_bit < 8; ++in_bit) {
            if (((col_map[in_bit] >> out_bit) & 1u) != 0u) {
                row |= (1ULL << in_bit);
            }
        }
        mat |= (row << (8 * (7 - out_bit)));
    }
    return mat;
}

inline constexpr uint8_t wh3_eval_affine_qword(uint8_t x, uint64_t mat, uint8_t imm = 0u) noexcept {
    uint8_t out = 0u;
    for (int k = 0; k < 8; ++k) {
        uint8_t v = static_cast<uint8_t>(((mat >> (8 * k)) & 0xFFULL) & x);
        v ^= static_cast<uint8_t>(v >> 4);
        v ^= static_cast<uint8_t>(v >> 2);
        v ^= static_cast<uint8_t>(v >> 1);
        out |= static_cast<uint8_t>((v & 1u) << (7 - k));
    }
    return static_cast<uint8_t>(out ^ imm);
}

struct Wh3GfniMulMat11D {
    uint64_t mat[256];
};

consteval Wh3GfniMulMat11D wh3_make_gfni_mul_mat_11d() noexcept {
    Wh3GfniMulMat11D t{};
    for (uint32_t c = 0u; c < 256u; ++c) {
        uint8_t cols[8]{};
        for (int b = 0; b < 8; ++b) {
            cols[b] = gf8_mul_ref(static_cast<uint8_t>(c), static_cast<uint8_t>(1u << b));
        }
        t.mat[c] = wh3_build_affine_qword_from_cols(cols);
    }
    return t;
}

// 2 KiB .rodata VGF2P8AFFINEQB table for planar constant-multiplier GF(2^8)/0x11D (0 .init_array!)
inline constexpr Wh3GfniMulMat11D WH3_GFNI_MUL_MAT_11D = wh3_make_gfni_mul_mat_11d();

// Exact self-inverse Pascal shift isomorphism T = T^-1 : GF(2^8)/0x11D <-> GF(2^8)/0x11B (z |-> z + 1)
inline constexpr uint64_t WH3_GFNI_ISO_11D_11B = 0xFFAACC88F0A0C080ULL;

struct Wh3Iso11D11BTab {
    uint8_t b[256];
};

consteval Wh3Iso11D11BTab wh3_make_iso_11d_11b_tab() noexcept {
    Wh3Iso11D11BTab t{};
    for (uint32_t x = 0u; x < 256u; ++x) {
        t.b[x] = wh3_eval_affine_qword(static_cast<uint8_t>(x), WH3_GFNI_ISO_11D_11B, 0u);
    }
    return t;
}

inline constexpr Wh3Iso11D11BTab WH3_ISO_11D_11B_TAB = wh3_make_iso_11d_11b_tab();

inline constexpr uint8_t wh3_iso_11d_11b_byte(uint8_t x) noexcept {
    return WH3_ISO_11D_11B_TAB.b[x];
}

// Exact integer emulation of 2-step ARMv8.0-A NEON `vmull_p8` + `vmulq_p8(..., 0x1D)` carryless reduction:
inline constexpr uint16_t wh3_clmul8_ref(uint8_t a, uint8_t b) noexcept {
    uint16_t r = 0u;
    for (int i = 0; i < 8; ++i) {
        if ((b >> i) & 1u) {
            r ^= static_cast<uint16_t>(static_cast<uint16_t>(a) << i);
        }
    }
    return r;
}

inline constexpr uint8_t wh3_gf8_pmull2step_11d_ref(uint8_t a, uint8_t b) noexcept {
    const uint16_t prod = wh3_clmul8_ref(a, b);
    const uint8_t  lo1  = static_cast<uint8_t>(prod & 0xFFu);
    const uint8_t  hi1  = static_cast<uint8_t>(prod >> 8);
    const uint16_t red1 = wh3_clmul8_ref(hi1, WH3_GF8_POLY);
    const uint8_t  lo2  = static_cast<uint8_t>(red1 & 0xFFu);
    const uint8_t  hi2  = static_cast<uint8_t>(red1 >> 8); // deg <= 2 (hi2 <= 7)
    const uint16_t red2 = wh3_clmul8_ref(hi2, WH3_GF8_POLY); // deg <= 6 (< 256, fits in 8-bit vmulq_p8!)
    return static_cast<uint8_t>(lo1 ^ lo2 ^ static_cast<uint8_t>(red2));
}

static_assert(WH3_GFNI_MUL_MAT_11D.mat[0x01] == 0x0102040810204080ULL &&
              WH3_GFNI_MUL_MAT_11D.mat[0x02] == 0x8001828488102040ULL &&
              WH3_GFNI_MUL_MAT_11D.mat[0x20] == 0x8810A8D83871E2C4ULL &&
              WH3_GFNI_MUL_MAT_11D.mat[0x53] == 0x55AB0250F5EAD5AAULL &&
              wh3_iso_11d_11b_byte(0x02u) == 0x03u &&
              wh3_iso_11d_11b_byte(wh3_iso_11d_11b_byte(0x53u)) == 0x53u &&
              wh3_gf8_pmull2step_11d_ref(0xFFu, 0xFFu) == gf8_mul_ref(0xFFu, 0xFFu) &&
              wh3_gf8_pmull2step_11d_ref(0x53u, 0x8Cu) == 0x01u,
              "0x11D GFNI matrix, self-inverse 0x11D<->0x11B isomorphism & 2-step PMULL sanity check");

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

// Build low/high 16-byte nibble multiplication LUTs for GF(2^8) mod 0x11D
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
// Portable Feistel Bijections & Auxiliary Tag Hash (Shared With SIMD Kernels)
// ============================================================================

inline constexpr uint32_t wh3_ceil_log2_u64(uint64_t x) noexcept {
    if (x <= 1ULL) return 1u;
    uint32_t r = 0u;
    uint64_t v = x - 1ULL;
    while (v > 0ULL) {
        v >>= 1;
        ++r;
    }
    return r;
}

// 64-bit generalized balanced Feistel permutation on [0, 2^bits) (2 <= bits <= 62)
inline constexpr uint64_t wh3_feistel_u64(uint64_t x, uint32_t bits, uint64_t key) noexcept {
    const uint32_t a_bits = bits >> 1;
    const uint32_t b_bits = bits - a_bits;
    const uint64_t a_mask = (1ULL << a_bits) - 1ULL;
    const uint64_t b_mask = (1ULL << b_bits) - 1ULL;
    uint64_t l = x & a_mask;
    uint64_t r = (x >> a_bits) & b_mask;
    for (int rnd = 0; rnd < 4; ++rnd) {
        uint64_t z1 = (r ^ key) + 0x9E3779B97F4A7C15ULL * static_cast<uint64_t>(2 * rnd + 1);
        z1 = (z1 ^ (z1 >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z1 = (z1 ^ (z1 >> 27)) * 0x94D049BB133111EBULL;
        l ^= (z1 >> 32) & a_mask;

        uint64_t z2 = (l ^ ((key >> 17) | (key << 47))) + 0x94D049BB133111EBULL * static_cast<uint64_t>(2 * rnd + 2);
        z2 = (z2 ^ (z2 >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z2 = (z2 ^ (z2 >> 27)) * 0x94D049BB133111EBULL;
        r ^= (z2 >> 32) & b_mask;
    }
    return l | (r << a_bits);
}

// Exact Black-Rogaway cycle-walked Format-Preserving Bijection on [0, domain) (4 <= domain <= 2^62)
inline constexpr uint64_t wh3_fpe_bijection_u64(uint64_t x, uint64_t domain, uint64_t key) noexcept {
    const uint32_t bits = (domain <= 4ULL) ? 2u : wh3_ceil_log2_u64(domain);
    uint64_t y = wh3_feistel_u64(x, bits, key);
    while (y >= domain) {
        y = wh3_feistel_u64(y, bits, key);
    }
    return y;
}

// Generalized balanced Feistel permutation on [0, 2^bits) (2 <= bits <= 20) for cycle-walked active sampling!
inline constexpr uint32_t wh3_feistel_bits(uint32_t x, uint32_t bits, uint64_t key) noexcept {
    const uint32_t a_bits = bits >> 1;
    const uint32_t b_bits = bits - a_bits;
    const uint32_t a_mask = (1u << a_bits) - 1u;
    const uint32_t b_mask = (1u << b_bits) - 1u;
    uint32_t l = x & a_mask;
    uint32_t r = (x >> a_bits) & b_mask;
    for (int rnd = 0; rnd < 4; ++rnd) {
        uint64_t z1 = (static_cast<uint64_t>(r) ^ key) + 0x9E3779B97F4A7C15ULL * static_cast<uint64_t>(2 * rnd + 1);
        z1 = (z1 ^ (z1 >> 30)) * 0xBF58476D1CE4E5B9ULL;
        l ^= static_cast<uint32_t>(z1 >> 32) & a_mask;

        uint64_t z2 = (static_cast<uint64_t>(l) ^ (key >> 17)) + 0x94D049BB133111EBULL * static_cast<uint64_t>(2 * rnd + 2);
        z2 = (z2 ^ (z2 >> 27)) * 0x94D049BB133111EBULL;
        r ^= static_cast<uint32_t>(z2 >> 32) & b_mask;
    }
    return l | (r << a_bits);
}

// Deterministic 64-bit auxiliary mask [bits 0..11 = H_0 (L_0), bits 12..63 = U (Z)] for column c
inline constexpr uint64_t wh3_col_aux_mask64(uint64_t mask_key, uint32_t col_or_dummy) noexcept {
    uint64_t z = mask_key ^ (static_cast<uint64_t>(col_or_dummy) * 0x9E3779B97F4A7C15ULL + 0xBF58476D1CE4E5B9ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

// 24-bit (12+12) 4-round balanced Feistel permutation on [0, 2^24)
inline constexpr uint32_t wh3_feistel24(uint32_t x24, uint64_t key) noexcept {
    uint32_t l = x24 & 0xFFFu;
    uint32_t r = (x24 >> 12) & 0xFFFu;
    for (int rnd = 0; rnd < 4; ++rnd) {
        uint64_t z = ((static_cast<uint64_t>(r) ^ (key >> (rnd * 13))) +
                      0x9E3779B97F4A7C15ULL * static_cast<uint64_t>(rnd + 1));
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        const uint32_t f  = static_cast<uint32_t>(z >> 32) & 0xFFFu;
        const uint32_t nl = r;
        const uint32_t nr = l ^ f;
        l = nl;
        r = nr;
    }
    return l | (r << 12);
}

inline constexpr uint32_t wh3_feistel24_nz(uint32_t col, uint64_t key) noexcept {
    uint32_t y = wh3_feistel24((col + 1u) & 0xFFFFFFu, key);
    if (y == 0u) y = wh3_feistel24(0u, key);
    return y;
}

inline constexpr uint32_t wh3_gf24_mul_ref(uint32_t a, uint32_t b) noexcept {
    a &= 0xFFFFFFu;
    b &= 0xFFFFFFu;
    uint32_t res = 0u;
    for (int i = 0; i < 24; ++i) {
        if ((b >> i) & 1u) res ^= a;
        const uint32_t hi = (a >> 23) & 1u;
        a = (a << 1) & 0xFFFFFFu;
        if (hi) a ^= 0x1Bu;
    }
    return res;
}

inline constexpr uint32_t wh3_gf24_red48(uint64_t p) noexcept {
    const uint64_t hi1 = p >> 24;
    const uint64_t p1  = (p & 0xFFFFFFULL) ^ hi1 ^ (hi1 << 1) ^ (hi1 << 3) ^ (hi1 << 4);
    const uint64_t hi2 = p1 >> 24;
    return static_cast<uint32_t>((p1 & 0xFFFFFFULL) ^ hi2 ^ (hi2 << 1) ^ (hi2 << 3) ^ (hi2 << 4));
}

inline constexpr uint32_t wh3_gf24_sqr(uint32_t v) noexcept {
    uint64_t s = static_cast<uint64_t>(v & 0xFFFFFFu);
    s = (s | (s << 16)) & 0x0000FFFF0000FFFFULL;
    s = (s | (s <<  8)) & 0x00FF00FF00FF00FFULL;
    s = (s | (s <<  4)) & 0x0F0F0F0F0F0F0F0FULL;
    s = (s | (s <<  2)) & 0x3333333333333333ULL;
    s = (s | (s <<  1)) & 0x5555555555555555ULL;
    return wh3_gf24_red48(s);
}

inline constexpr uint32_t wh3_gf24_mul(uint32_t a, uint32_t b) noexcept {
    constexpr uint64_t kLane4 = 0x11111111111ULL;
    const uint64_t a0 = (a >> 0) & 0x111111ULL, a1 = (a >> 1) & 0x111111ULL;
    const uint64_t a2 = (a >> 2) & 0x111111ULL, a3 = (a >> 3) & 0x111111ULL;
    const uint64_t b0 = (b >> 0) & 0x111111ULL, b1 = (b >> 1) & 0x111111ULL;
    const uint64_t b2 = (b >> 2) & 0x111111ULL, b3 = (b >> 3) & 0x111111ULL;

    const uint64_t s0 =  (a0 * b0)               & kLane4;
    const uint64_t s1 = ((a0 * b1 + a1 * b0)     & kLane4) << 1;
    const uint64_t s2 = (((a0 * b2 + a1 * b1)    & kLane4) ^ ((a2 * b0)             & kLane4)) << 2;
    const uint64_t s3 = (((a0 * b3 + a1 * b2)    & kLane4) ^ ((a2 * b1 + a3 * b0)   & kLane4)) << 3;
    const uint64_t s4 = (((a1 * b3 + a2 * b2)    & kLane4) ^ ((a3 * b1)             & kLane4)) << 4;
    const uint64_t s5 = ((a2 * b3 + a3 * b2)     & kLane4) << 5;
    const uint64_t s6 = ((a3 * b3)               & kLane4) << 6;
    return wh3_gf24_red48(s0 ^ s1 ^ s2 ^ s3 ^ s4 ^ s5 ^ s6);
}

static_assert(wh3_gf24_sqr(0xFFFFFFu) == wh3_gf24_mul_ref(0xFFFFFFu, 0xFFFFFFu) &&
              wh3_gf24_mul(0xFFFFFFu, 0xFFFFFFu) == wh3_gf24_mul_ref(0xFFFFFFu, 0xFFFFFFu) &&
              wh3_gf24_mul(0xABCDEFu, 0xFEDCBAu) == wh3_gf24_mul_ref(0xABCDEFu, 0xFEDCBAu) &&
              wh3_gf24_mul(0x800001u, 0x400003u) == wh3_gf24_mul_ref(0x800001u, 0x400003u),
              "O(1) GF(2^24) mul/sqr must match reference bit-exact");

inline constexpr uint64_t wh3_cube8_sketch48(uint32_t col, uint64_t sketch_key) noexcept {
    const uint32_t v  = wh3_feistel24_nz(col, sketch_key);
    const uint32_t v2 = wh3_gf24_sqr(v);
    const uint32_t v3 = wh3_gf24_mul(v2, v);
    return static_cast<uint64_t>(v) | (static_cast<uint64_t>(v3) << 24);
}

// ============================================================================
// Multi-ISA Dispatch Table (Isolated Per-TU Implementations)
// ============================================================================

// Zero-allocation strided received-packet strip view (unified across Encoder & Decoder, 0 B scratch!)
struct Wh3RxStripView {
    const uint32_t* rx_slots;     // nullptr on Encoder or 16-bit pool, dec->rx_slots32 on R2 Decoder
    const uint16_t* rx_slots16;   // non-null when pool_cap < 65535 (R0 & R1 Decoder)
    const uint8_t*  main_base;    // already offset by +byte_off
    const uint8_t*  alt_base;     // already offset by +byte_off (last block on Encoder, extra_blocks on Decoder)
    size_t          block_stride; // block_bytes (S)
    uint32_t        k_split;      // K - 1 on Encoder, K on Decoder
    uint32_t        n_rx;

    inline const uint8_t* ptr(uint32_t r) const noexcept {
        if (rx_slots16 != nullptr) {
            const uint32_t slot = rx_slots16[r];
            return (slot < k_split)
                ? (main_base + static_cast<size_t>(slot) * block_stride)
                : (alt_base  + static_cast<size_t>(slot - k_split) * block_stride);
        }
        if (rx_slots == nullptr) {
            return (r < k_split) ? (main_base + static_cast<size_t>(r) * block_stride) : alt_base;
        }
        const uint32_t slot = rx_slots[r];
        return (slot < k_split)
            ? (main_base + static_cast<size_t>(slot) * block_stride)
            : (alt_base  + static_cast<size_t>(slot - k_split) * block_stride);
    }
};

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

    // Prebuild 16 x 16 (4-bit nibble, 16 KiB L1D at 64B!) subset XOR table from 64 auxiliary strips of stride `strip_stride`
    void (*build_tag64_table)(
        uint8_t* table_16x16,
        const uint8_t* aux64,
        size_t strip_stride,
        size_t strip_len) noexcept;

    // dst[0..strip_len-1] ^= sum_{nb=0..15} table_16x16[(nb*16 + nibble_nb(mask64)) * strip_stride]
    void (*apply_tag64_table)(
        uint8_t* dst,
        uint64_t mask64,
        const uint8_t* table_16x16,
        size_t strip_stride,
        size_t strip_len) noexcept;

    // Astra #2 Zero-Transpose Plane Multiply: R = A + theta * B across `num_blocks8` x 8 transposed byte-planes
    // Precondition: `strip_bytes % 8 == 0` (operates on complete 8-byte lanes).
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

    // R0 Multi-Row Register-Tiled GEMM Kernels (overwrites dst_ptrs[r][dst_off .. +len-1] directly from registers, 0 memset!;
    // Precondition: dst_ptrs[0..n_rows-1] must be pairwise disjoint and disjoint from src_ptrs[0..n_cols-1]):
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

    // Stage-1.0 vectorized cycle-walked Feistel candidate generator (`out_cands` capacity >= target_cnt + 8):
    void (*sample_feistel_cands)(
        uint32_t* out_cands,
        uint32_t target_cnt,
        uint32_t start_cur,
        uint32_t bits,
        uint32_t win_tot,
        uint64_t fkey) noexcept;

    // Stage-1.0 batched 64-bit Black-Rogaway FPE bijection for `d_act <= 4` rows:
    void (*fpe_bijection_batch)(
        uint64_t* out_y,
        const uint64_t* in_x,
        const uint64_t* domain,
        const uint32_t* bits,
        const uint64_t* key,
        uint32_t count) noexcept;

    // Stage-1.0 vectorized 64-bit auxiliary tag XOR reduction across row columns:
    uint64_t (*xor_aux_masks_u16)(const uint16_t* cols, uint32_t cnt, uint64_t mask_key) noexcept;
    uint64_t (*xor_aux_masks_u32)(const uint32_t* cols, uint32_t cnt, uint64_t mask_key) noexcept;

    // Stage-1.3 vectorized 8x64 GF(2^24)* cube sketch accumulation over `[c_beg, c_end)`:
    void (*accum_sketch8_tags)(
        uint64_t* bkt_tag,
        uint64_t* bkt_free,
        const uint64_t* total_tag,
        const uint64_t* total_free,
        uint32_t c_beg,
        uint32_t c_end,
        uint64_t sketch_key,
        bool has_free) noexcept;

    // Whole-pass 512-bit (64 B = 1-ZMM) Stage-1.2a forward packed-tape peel propagation + residual accumulation:
    // (`peel_edges` has >= 64 trailing zero elements so +36 software prefetch is 100% branchless & ASan-clean!)
    void (*propagate_peel_64b_u16)(
        uint8_t* slab_buf,
        const uint16_t* piv_col,
        const uint16_t* peel_deg,
        const uint16_t* peel_edges,
        const uint64_t* has_dep_bits,
        uint32_t t_start,
        uint32_t p0_count,
        const uint16_t* res_deg,
        const uint16_t* res_edges,
        uint32_t q_count,
        uint64_t* work_bres,
        uint32_t bwords,
        uint32_t w_off,
        uint32_t w_cnt) noexcept;

    void (*propagate_peel_64b_u32)(
        uint8_t* slab_buf,
        const uint32_t* piv_col,
        const uint16_t* peel_deg,
        const uint32_t* peel_edges,
        const uint64_t* has_dep_bits,
        uint32_t t_start,
        uint32_t p0_count,
        const uint16_t* res_deg,
        const uint32_t* res_edges,
        uint32_t q_count,
        uint64_t* work_bres,
        uint32_t bwords,
        uint32_t w_off,
        uint32_t w_cnt) noexcept;

    // Stage-2 whole-pass compiled super-strip executors (supports 256B, 128B, 64B, and arbitrary S-TAIL; 0 indirect calls!):
    void (*exec_peel_stage2_u16)(
        uint8_t* col_base,
        size_t col_stride,
        const Wh3RxStripView& rx_view,
        const uint32_t* piv_row,
        const uint16_t* piv_col,
        const uint16_t* peel_deg,
        const uint16_t* peel_edges,
        uint32_t t_start,
        uint32_t t_end,
        size_t strip_len) noexcept;

    void (*exec_peel_stage2_u32)(
        uint8_t* col_base,
        size_t col_stride,
        const Wh3RxStripView& rx_view,
        const uint32_t* piv_row,
        const uint32_t* piv_col,
        const uint16_t* peel_deg,
        const uint32_t* peel_edges,
        uint32_t t_start,
        uint32_t t_end,
        size_t strip_len) noexcept;

    void (*exec_res_rhs_u16)(
        uint8_t* strip_res,
        size_t res_stride,
        const uint8_t* col_base,
        size_t col_stride,
        const Wh3RxStripView& rx_view,
        const uint32_t* res_rows,
        const uint16_t* res_deg,
        const uint16_t* res_edges,
        uint32_t q_count,
        size_t strip_len) noexcept;

    void (*exec_res_rhs_u32)(
        uint8_t* strip_res,
        size_t res_stride,
        const uint8_t* col_base,
        size_t col_stride,
        const Wh3RxStripView& rx_view,
        const uint32_t* res_rows,
        const uint16_t* res_deg,
        const uint32_t* res_edges,
        uint32_t q_count,
        size_t strip_len) noexcept;

    void (*accum_sketch8_strip)(
        uint8_t* strip_buckets,
        size_t bkt_stride,
        const uint8_t* col_base,
        size_t col_stride,
        uint32_t c_beg,
        uint32_t c_end,
        uint64_t sketch_key,
        size_t strip_len) noexcept;

    void (*finalize_enc_cols)(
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
        bool has_free) noexcept;

    void (*finalize_dec_out_u16)(
        uint8_t* out_blocks_base,
        size_t block_bytes,
        const uint8_t* col_base,
        size_t col_stride,
        const uint32_t* miss_sys_ids,
        const uint32_t* miss_tap_off,
        const uint16_t* miss_tap_cols,
        const uint64_t* miss_fused_tag,
        const uint64_t* miss_fused_free,
        uint32_t idx_beg,
        uint32_t idx_end,
        const uint8_t* x_free_base,
        const uint8_t* tag_table_16x16,
        size_t sc,
        size_t strip_len,
        bool has_free) noexcept;

    void (*finalize_dec_out_u32)(
        uint8_t* out_blocks_base,
        size_t block_bytes,
        const uint8_t* col_base,
        size_t col_stride,
        const uint32_t* miss_sys_ids,
        const uint32_t* miss_tap_off,
        const uint32_t* miss_tap_cols,
        const uint64_t* miss_fused_tag,
        const uint64_t* miss_fused_free,
        uint32_t idx_beg,
        uint32_t idx_end,
        const uint8_t* x_free_base,
        const uint8_t* tag_table_16x16,
        size_t sc,
        size_t strip_len,
        bool has_free) noexcept;

    // In-place homogeneous peel undo (reverse=true) & redo (reverse=false) skipping has_dep_bits==0 (0 rx_view reads!):
    void (*exec_peel_homog_u16)(
        uint8_t* col_base,
        size_t col_stride,
        const uint16_t* piv_col,
        const uint16_t* peel_deg,
        const uint16_t* peel_edges_anchor,
        const uint64_t* has_dep_bits,
        uint32_t t_start,
        uint32_t t_end,
        size_t strip_len,
        bool reverse) noexcept;

    void (*exec_peel_homog_u32)(
        uint8_t* col_base,
        size_t col_stride,
        const uint32_t* piv_col,
        const uint16_t* peel_deg,
        const uint32_t* peel_edges_anchor,
        const uint64_t* has_dep_bits,
        uint32_t t_start,
        uint32_t t_end,
        size_t strip_len,
        bool reverse) noexcept;

    // Compiled M4RI panel target-row XOR applicator (`ops[i] = (dst_row << 6) | mask`, 0 indirect calls!):
    void (*exec_m4ri_targets)(
        uint8_t* dst_rows,
        size_t dst_stride,
        const uint8_t* src_base,
        size_t src_stride,
        const uint32_t* ops,
        uint32_t n_ops,
        size_t strip_len,
        bool single_src) noexcept;
};

enum Wh3X86CapBits : uint32_t {
    WH3_X86_CAP_INIT        = (1u << 0),
    WH3_X86_CAP_SSSE3       = (1u << 1),
    WH3_X86_CAP_SSE41       = (1u << 2),
    WH3_X86_CAP_PCLMUL      = (1u << 3),
    WH3_X86_CAP_AVX2        = (1u << 4),
    WH3_X86_CAP_GFNI        = (1u << 5),
    WH3_X86_CAP_VPCLMUL     = (1u << 6),
    WH3_X86_CAP_AVX512_CORE = (1u << 7),
    WH3_X86_CAP_POPCNT      = (1u << 8)
};

const Wh3KernelTable& wh3_select_kernels(WirehairV3IsaOverride override_isa) noexcept;
const Wh3KernelTable& wh3_select_kernels_for_x86_caps(WirehairV3IsaOverride override_isa, uint32_t x86_caps) noexcept;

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
void wh3_scalar_build_tag64_table(uint8_t* table_16x16, const uint8_t* aux64, size_t strip_stride, size_t strip_len) noexcept;
void wh3_scalar_apply_tag64_table(uint8_t* dst, uint64_t mask64, const uint8_t* table_16x16, size_t strip_stride, size_t strip_len) noexcept;
void wh3_scalar_gf64_matvec_lanes(uint8_t* out_strips, const uint64_t* M_fxh, const uint8_t* rhs_strips, uint32_t f_rows, uint32_t h_cols, size_t lane_stride, size_t num_u64_lanes) noexcept;
void wh3_scalar_r0_gf16_mul_add(uint8_t* dst, const uint8_t* src, uint16_t coeff, size_t even_len) noexcept;
void wh3_scalar_r0_gf32_mul_add(uint8_t* dst, const uint8_t* src, uint32_t coeff, size_t mult4_len) noexcept;
void wh3_scalar_r0_gf8_matmul(uint8_t* const* dst_ptrs, size_t dst_off, const uint8_t* const* src_ptrs, size_t src_off, const uint8_t* coeffs_rxc, uint32_t n_rows, uint32_t n_cols, size_t len) noexcept;
void wh3_scalar_r0_gf16_matmul(uint8_t* const* dst_ptrs, size_t dst_off, const uint8_t* const* src_ptrs, size_t src_off, const uint16_t* coeffs_rxc, uint32_t n_rows, uint32_t n_cols, size_t even_len) noexcept;
void wh3_scalar_r0_gf32_matmul(uint8_t* const* dst_ptrs, size_t dst_off, const uint8_t* const* src_ptrs, size_t src_off, const uint32_t* coeffs_rxc, uint32_t n_rows, uint32_t n_cols, size_t mult4_len) noexcept;
void wh3_scalar_sample_feistel_cands(uint32_t* out_cands, uint32_t target_cnt, uint32_t start_cur, uint32_t bits, uint32_t win_tot, uint64_t fkey) noexcept;
void wh3_scalar_fpe_bijection_batch(uint64_t* out_y, const uint64_t* in_x, const uint64_t* domain, const uint32_t* bits, const uint64_t* key, uint32_t count) noexcept;
uint64_t wh3_scalar_xor_aux_masks_u16(const uint16_t* cols, uint32_t cnt, uint64_t mask_key) noexcept;
uint64_t wh3_scalar_xor_aux_masks_u32(const uint32_t* cols, uint32_t cnt, uint64_t mask_key) noexcept;
void wh3_scalar_accum_sketch8_tags(uint64_t* bkt_tag, uint64_t* bkt_free, const uint64_t* total_tag, const uint64_t* total_free, uint32_t c_beg, uint32_t c_end, uint64_t sketch_key, bool has_free) noexcept;
void wh3_scalar_propagate_peel_64b_u16(uint8_t* slab_buf, const uint16_t* piv_col, const uint16_t* peel_deg, const uint16_t* peel_edges, const uint64_t* has_dep_bits, uint32_t t_start, uint32_t p0_count, const uint16_t* res_deg, const uint16_t* res_edges, uint32_t q_count, uint64_t* work_bres, uint32_t bwords, uint32_t w_off, uint32_t w_cnt) noexcept;
void wh3_scalar_propagate_peel_64b_u32(uint8_t* slab_buf, const uint32_t* piv_col, const uint16_t* peel_deg, const uint32_t* peel_edges, const uint64_t* has_dep_bits, uint32_t t_start, uint32_t p0_count, const uint16_t* res_deg, const uint32_t* res_edges, uint32_t q_count, uint64_t* work_bres, uint32_t bwords, uint32_t w_off, uint32_t w_cnt) noexcept;
void wh3_scalar_exec_peel_stage2_u16(uint8_t* col_base, size_t col_stride, const Wh3RxStripView& rx_view, const uint32_t* piv_row, const uint16_t* piv_col, const uint16_t* peel_deg, const uint16_t* peel_edges, uint32_t t_start, uint32_t t_end, size_t strip_len) noexcept;
void wh3_scalar_exec_peel_stage2_u32(uint8_t* col_base, size_t col_stride, const Wh3RxStripView& rx_view, const uint32_t* piv_row, const uint32_t* piv_col, const uint16_t* peel_deg, const uint32_t* peel_edges, uint32_t t_start, uint32_t t_end, size_t strip_len) noexcept;
void wh3_scalar_exec_res_rhs_u16(uint8_t* strip_res, size_t res_stride, const uint8_t* col_base, size_t col_stride, const Wh3RxStripView& rx_view, const uint32_t* res_rows, const uint16_t* res_deg, const uint16_t* res_edges, uint32_t q_count, size_t strip_len) noexcept;
void wh3_scalar_exec_res_rhs_u32(uint8_t* strip_res, size_t res_stride, const uint8_t* col_base, size_t col_stride, const Wh3RxStripView& rx_view, const uint32_t* res_rows, const uint16_t* res_deg, const uint32_t* res_edges, uint32_t q_count, size_t strip_len) noexcept;
void wh3_scalar_accum_sketch8_strip(uint8_t* strip_buckets, size_t bkt_stride, const uint8_t* col_base, size_t col_stride, uint32_t c_beg, uint32_t c_end, uint64_t sketch_key, size_t strip_len) noexcept;
void wh3_scalar_finalize_enc_cols(uint8_t* enc_col_base, size_t block_bytes, const uint8_t* src_col_base, size_t src_col_stride, const uint64_t* total_tag, const uint64_t* total_free, uint32_t c_beg, uint32_t c_end, uint64_t mask_key, const uint8_t* x_free_base, const uint8_t* tag_table_16x16, size_t sc, size_t strip_len, bool has_free) noexcept;
void wh3_scalar_finalize_dec_out_u16(uint8_t* out_blocks_base, size_t block_bytes, const uint8_t* col_base, size_t col_stride, const uint32_t* miss_sys_ids, const uint32_t* miss_tap_off, const uint16_t* miss_tap_cols, const uint64_t* miss_fused_tag, const uint64_t* miss_fused_free, uint32_t idx_beg, uint32_t idx_end, const uint8_t* x_free_base, const uint8_t* tag_table_16x16, size_t sc, size_t strip_len, bool has_free) noexcept;
void wh3_scalar_finalize_dec_out_u32(uint8_t* out_blocks_base, size_t block_bytes, const uint8_t* col_base, size_t col_stride, const uint32_t* miss_sys_ids, const uint32_t* miss_tap_off, const uint32_t* miss_tap_cols, const uint64_t* miss_fused_tag, const uint64_t* miss_fused_free, uint32_t idx_beg, uint32_t idx_end, const uint8_t* x_free_base, const uint8_t* tag_table_16x16, size_t sc, size_t strip_len, bool has_free) noexcept;
void wh3_scalar_exec_peel_homog_u16(uint8_t* col_base, size_t col_stride, const uint16_t* piv_col, const uint16_t* peel_deg, const uint16_t* peel_edges_anchor, const uint64_t* has_dep_bits, uint32_t t_start, uint32_t t_end, size_t strip_len, bool reverse) noexcept;
void wh3_scalar_exec_peel_homog_u32(uint8_t* col_base, size_t col_stride, const uint32_t* piv_col, const uint16_t* peel_deg, const uint32_t* peel_edges_anchor, const uint64_t* has_dep_bits, uint32_t t_start, uint32_t t_end, size_t strip_len, bool reverse) noexcept;
void wh3_scalar_exec_m4ri_targets(uint8_t* dst_rows, size_t dst_stride, const uint8_t* src_base, size_t src_stride, const uint32_t* ops, uint32_t n_ops, size_t strip_len, bool single_src) noexcept;

#if defined(__x86_64__) || defined(_M_X64)
void wh3_avx2_xor_buf(uint8_t* dst, const uint8_t* src, size_t len) noexcept;
void wh3_avx2_xor_assign_multi(uint8_t* dst, const uint8_t* const* srcs, uint32_t count, size_t len) noexcept;
void wh3_avx2_xor_accum_multi(uint8_t* dst, const uint8_t* const* srcs, uint32_t count, size_t len) noexcept;
void wh3_avx2_build_tag64_table(uint8_t* table_16x16, const uint8_t* aux64, size_t strip_stride, size_t strip_len) noexcept;
void wh3_avx2_apply_tag64_table(uint8_t* dst, uint64_t mask64, const uint8_t* table_16x16, size_t strip_stride, size_t strip_len) noexcept;
void wh3_avx2_plane_0transpose_mul_theta(uint8_t* R_planes, const uint8_t* A_planes, const uint8_t* B_planes, uint32_t num_blocks8, size_t strip_bytes) noexcept;
void wh3_avx2_gf64_matvec_lanes(uint8_t* out_strips, const uint64_t* M_fxh, const uint8_t* rhs_strips, uint32_t f_rows, uint32_t h_cols, size_t lane_stride, size_t num_u64_lanes) noexcept;
void wh3_avx2_r0_gf16_matmul(uint8_t* const* dst_ptrs, size_t dst_off, const uint8_t* const* src_ptrs, size_t src_off, const uint16_t* coeffs_rxc, uint32_t n_rows, uint32_t n_cols, size_t even_len) noexcept;
void wh3_avx2_r0_gf32_matmul(uint8_t* const* dst_ptrs, size_t dst_off, const uint8_t* const* src_ptrs, size_t src_off, const uint32_t* coeffs_rxc, uint32_t n_rows, uint32_t n_cols, size_t mult4_len) noexcept;
void wh3_avx2_propagate_peel_64b_u16(uint8_t* slab_buf, const uint16_t* piv_col, const uint16_t* peel_deg, const uint16_t* peel_edges, const uint64_t* has_dep_bits, uint32_t t_start, uint32_t p0_count, const uint16_t* res_deg, const uint16_t* res_edges, uint32_t q_count, uint64_t* work_bres, uint32_t bwords, uint32_t w_off, uint32_t w_cnt) noexcept;
void wh3_avx2_propagate_peel_64b_u32(uint8_t* slab_buf, const uint32_t* piv_col, const uint16_t* peel_deg, const uint32_t* peel_edges, const uint64_t* has_dep_bits, uint32_t t_start, uint32_t p0_count, const uint16_t* res_deg, const uint32_t* res_edges, uint32_t q_count, uint64_t* work_bres, uint32_t bwords, uint32_t w_off, uint32_t w_cnt) noexcept;
void wh3_avx2_exec_peel_stage2_u16(uint8_t* col_base, size_t col_stride, const Wh3RxStripView& rx_view, const uint32_t* piv_row, const uint16_t* piv_col, const uint16_t* peel_deg, const uint16_t* peel_edges, uint32_t t_start, uint32_t t_end, size_t strip_len) noexcept;
void wh3_avx2_exec_peel_stage2_u32(uint8_t* col_base, size_t col_stride, const Wh3RxStripView& rx_view, const uint32_t* piv_row, const uint32_t* piv_col, const uint16_t* peel_deg, const uint32_t* peel_edges, uint32_t t_start, uint32_t t_end, size_t strip_len) noexcept;
void wh3_avx2_exec_res_rhs_u16(uint8_t* strip_res, size_t res_stride, const uint8_t* col_base, size_t col_stride, const Wh3RxStripView& rx_view, const uint32_t* res_rows, const uint16_t* res_deg, const uint16_t* res_edges, uint32_t q_count, size_t strip_len) noexcept;
void wh3_avx2_exec_res_rhs_u32(uint8_t* strip_res, size_t res_stride, const uint8_t* col_base, size_t col_stride, const Wh3RxStripView& rx_view, const uint32_t* res_rows, const uint16_t* res_deg, const uint32_t* res_edges, uint32_t q_count, size_t strip_len) noexcept;
void wh3_avx2_accum_sketch8_strip(uint8_t* strip_buckets, size_t bkt_stride, const uint8_t* col_base, size_t col_stride, uint32_t c_beg, uint32_t c_end, uint64_t sketch_key, size_t strip_len) noexcept;
void wh3_avx2_finalize_enc_cols(uint8_t* enc_col_base, size_t block_bytes, const uint8_t* src_col_base, size_t src_col_stride, const uint64_t* total_tag, const uint64_t* total_free, uint32_t c_beg, uint32_t c_end, uint64_t mask_key, const uint8_t* x_free_base, const uint8_t* tag_table_16x16, size_t sc, size_t strip_len, bool has_free) noexcept;
void wh3_avx2_finalize_dec_out_u16(uint8_t* out_blocks_base, size_t block_bytes, const uint8_t* col_base, size_t col_stride, const uint32_t* miss_sys_ids, const uint32_t* miss_tap_off, const uint16_t* miss_tap_cols, const uint64_t* miss_fused_tag, const uint64_t* miss_fused_free, uint32_t idx_beg, uint32_t idx_end, const uint8_t* x_free_base, const uint8_t* tag_table_16x16, size_t sc, size_t strip_len, bool has_free) noexcept;
void wh3_avx2_finalize_dec_out_u32(uint8_t* out_blocks_base, size_t block_bytes, const uint8_t* col_base, size_t col_stride, const uint32_t* miss_sys_ids, const uint32_t* miss_tap_off, const uint32_t* miss_tap_cols, const uint64_t* miss_fused_tag, const uint64_t* miss_fused_free, uint32_t idx_beg, uint32_t idx_end, const uint8_t* x_free_base, const uint8_t* tag_table_16x16, size_t sc, size_t strip_len, bool has_free) noexcept;
void wh3_avx2_exec_peel_homog_u16(uint8_t* col_base, size_t col_stride, const uint16_t* piv_col, const uint16_t* peel_deg, const uint16_t* peel_edges_anchor, const uint64_t* has_dep_bits, uint32_t t_start, uint32_t t_end, size_t strip_len, bool reverse) noexcept;
void wh3_avx2_exec_peel_homog_u32(uint8_t* col_base, size_t col_stride, const uint32_t* piv_col, const uint16_t* peel_deg, const uint32_t* peel_edges_anchor, const uint64_t* has_dep_bits, uint32_t t_start, uint32_t t_end, size_t strip_len, bool reverse) noexcept;
void wh3_avx2_exec_m4ri_targets(uint8_t* dst_rows, size_t dst_stride, const uint8_t* src_base, size_t src_stride, const uint32_t* ops, uint32_t n_ops, size_t strip_len, bool single_src) noexcept;

void wh3_avx512_xor_buf(uint8_t* dst, const uint8_t* src, size_t len) noexcept;
void wh3_avx512_xor_assign_multi(uint8_t* dst, const uint8_t* const* srcs, uint32_t count, size_t len) noexcept;
void wh3_avx512_xor_accum_multi(uint8_t* dst, const uint8_t* const* srcs, uint32_t count, size_t len) noexcept;
void wh3_avx512_build_tag64_table(uint8_t* table_16x16, const uint8_t* aux64, size_t strip_stride, size_t strip_len) noexcept;
void wh3_avx512_apply_tag64_table(uint8_t* dst, uint64_t mask64, const uint8_t* table_16x16, size_t strip_stride, size_t strip_len) noexcept;
void wh3_avx512_plane_0transpose_mul_theta(uint8_t* R_planes, const uint8_t* A_planes, const uint8_t* B_planes, uint32_t num_blocks8, size_t strip_bytes) noexcept;
void wh3_avx512_sample_feistel_cands(uint32_t* out_cands, uint32_t target_cnt, uint32_t start_cur, uint32_t bits, uint32_t win_tot, uint64_t fkey) noexcept;
void wh3_avx512_fpe_bijection_batch(uint64_t* out_y, const uint64_t* in_x, const uint64_t* domain, const uint32_t* bits, const uint64_t* key, uint32_t count) noexcept;
uint64_t wh3_avx512_xor_aux_masks_u16(const uint16_t* cols, uint32_t cnt, uint64_t mask_key) noexcept;
uint64_t wh3_avx512_xor_aux_masks_u32(const uint32_t* cols, uint32_t cnt, uint64_t mask_key) noexcept;
void wh3_avx512_accum_sketch8_tags(uint64_t* bkt_tag, uint64_t* bkt_free, const uint64_t* total_tag, const uint64_t* total_free, uint32_t c_beg, uint32_t c_end, uint64_t sketch_key, bool has_free) noexcept;
void wh3_avx512_propagate_peel_64b_u16(uint8_t* slab_buf, const uint16_t* piv_col, const uint16_t* peel_deg, const uint16_t* peel_edges, const uint64_t* has_dep_bits, uint32_t t_start, uint32_t p0_count, const uint16_t* res_deg, const uint16_t* res_edges, uint32_t q_count, uint64_t* work_bres, uint32_t bwords, uint32_t w_off, uint32_t w_cnt) noexcept;
void wh3_avx512_propagate_peel_64b_u32(uint8_t* slab_buf, const uint32_t* piv_col, const uint16_t* peel_deg, const uint32_t* peel_edges, const uint64_t* has_dep_bits, uint32_t t_start, uint32_t p0_count, const uint16_t* res_deg, const uint32_t* res_edges, uint32_t q_count, uint64_t* work_bres, uint32_t bwords, uint32_t w_off, uint32_t w_cnt) noexcept;
void wh3_avx512_exec_peel_stage2_u16(uint8_t* col_base, size_t col_stride, const Wh3RxStripView& rx_view, const uint32_t* piv_row, const uint16_t* piv_col, const uint16_t* peel_deg, const uint16_t* peel_edges, uint32_t t_start, uint32_t t_end, size_t strip_len) noexcept;
void wh3_avx512_exec_peel_stage2_u32(uint8_t* col_base, size_t col_stride, const Wh3RxStripView& rx_view, const uint32_t* piv_row, const uint32_t* piv_col, const uint16_t* peel_deg, const uint32_t* peel_edges, uint32_t t_start, uint32_t t_end, size_t strip_len) noexcept;
void wh3_avx512_exec_res_rhs_u16(uint8_t* strip_res, size_t res_stride, const uint8_t* col_base, size_t col_stride, const Wh3RxStripView& rx_view, const uint32_t* res_rows, const uint16_t* res_deg, const uint16_t* res_edges, uint32_t q_count, size_t strip_len) noexcept;
void wh3_avx512_exec_res_rhs_u32(uint8_t* strip_res, size_t res_stride, const uint8_t* col_base, size_t col_stride, const Wh3RxStripView& rx_view, const uint32_t* res_rows, const uint16_t* res_deg, const uint32_t* res_edges, uint32_t q_count, size_t strip_len) noexcept;
void wh3_avx512_accum_sketch8_strip(uint8_t* strip_buckets, size_t bkt_stride, const uint8_t* col_base, size_t col_stride, uint32_t c_beg, uint32_t c_end, uint64_t sketch_key, size_t strip_len) noexcept;
void wh3_avx512_finalize_enc_cols(uint8_t* enc_col_base, size_t block_bytes, const uint8_t* src_col_base, size_t src_col_stride, const uint64_t* total_tag, const uint64_t* total_free, uint32_t c_beg, uint32_t c_end, uint64_t mask_key, const uint8_t* x_free_base, const uint8_t* tag_table_16x16, size_t sc, size_t strip_len, bool has_free) noexcept;
void wh3_avx512_finalize_dec_out_u16(uint8_t* out_blocks_base, size_t block_bytes, const uint8_t* col_base, size_t col_stride, const uint32_t* miss_sys_ids, const uint32_t* miss_tap_off, const uint16_t* miss_tap_cols, const uint64_t* miss_fused_tag, const uint64_t* miss_fused_free, uint32_t idx_beg, uint32_t idx_end, const uint8_t* x_free_base, const uint8_t* tag_table_16x16, size_t sc, size_t strip_len, bool has_free) noexcept;
void wh3_avx512_finalize_dec_out_u32(uint8_t* out_blocks_base, size_t block_bytes, const uint8_t* col_base, size_t col_stride, const uint32_t* miss_sys_ids, const uint32_t* miss_tap_off, const uint32_t* miss_tap_cols, const uint64_t* miss_fused_tag, const uint64_t* miss_fused_free, uint32_t idx_beg, uint32_t idx_end, const uint8_t* x_free_base, const uint8_t* tag_table_16x16, size_t sc, size_t strip_len, bool has_free) noexcept;
void wh3_avx512_exec_peel_homog_u16(uint8_t* col_base, size_t col_stride, const uint16_t* piv_col, const uint16_t* peel_deg, const uint16_t* peel_edges_anchor, const uint64_t* has_dep_bits, uint32_t t_start, uint32_t t_end, size_t strip_len, bool reverse) noexcept;
void wh3_avx512_exec_peel_homog_u32(uint8_t* col_base, size_t col_stride, const uint32_t* piv_col, const uint16_t* peel_deg, const uint32_t* peel_edges_anchor, const uint64_t* has_dep_bits, uint32_t t_start, uint32_t t_end, size_t strip_len, bool reverse) noexcept;
void wh3_avx512_exec_m4ri_targets(uint8_t* dst_rows, size_t dst_stride, const uint8_t* src_base, size_t src_stride, const uint32_t* ops, uint32_t n_ops, size_t strip_len, bool single_src) noexcept;
#endif

} // namespace wirehair_v3
