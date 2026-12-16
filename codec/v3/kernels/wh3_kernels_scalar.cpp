// Copyright (c) 2026 Christopher A. Taylor.  All rights reserved.
// BSD-3-Clause License.
//
// Pure-baseline scalar compute kernels & cross-ISA runtime dispatcher for
// Wirehair V3 Pure-Binary + 48-Row GF(2^64) Matrix-Pencil Codec.
//
// Invariants:
//   - ZERO GF(2^8) / GF(2^16) / GF(2^32) tables or Cauchy math anywhere.
//   - ZERO SIMD, ZERO tzcnt/lzcnt/popcnt, ZERO .init_array / __cxa_guard.
//   - Scalar tail loops disable Clang auto-vectorization so ARM64 -mcpu=neoverse-v1
//     never emits SVE whilelo/ptrue/eor3 in baseline TUs.

#include "wh3_kernels.hpp"
#include "wirehair/wirehair_v3.h"

#include <atomic>
#include <cstring>

#if defined(_MSC_VER) && (defined(_M_X64) || defined(_M_IX86)) && !defined(_M_ARM64EC)
#include <intrin.h>
#endif

#if defined(__clang__)
#define WH3_DISABLE_AUTOVEC _Pragma("clang loop vectorize(disable) interleave(disable)")

#else
#define WH3_DISABLE_AUTOVEC
#endif

namespace wirehair {
namespace v3 {

namespace {

inline constexpr uint64_t kMask55 = 0x5555555555555555ULL;
inline constexpr uint64_t kMask33 = 0x3333333333333333ULL;
inline constexpr uint64_t kMask0F = 0x0F0F0F0F0F0F0F0FULL;
inline constexpr uint64_t kMask48 = (uint64_t{1u} << 48u) - 1u;
inline constexpr uint64_t kGf64PolyLocal = 0x1Bu;

inline uint32_t scalar_ctz64(uint64_t x) noexcept {
    if (x == 0u) return 64u;
#if !defined(_M_ARM64EC) && !defined(__arm64ec__) && \
    (defined(__x86_64__) || defined(_M_X64)) && (defined(__GNUC__) || defined(__clang__))
    uint64_t r = 0u;
    __asm__("{bsfq %1, %0|bsf %0, %1}" : "=r"(r) : "rm"(x));
    return static_cast<uint32_t>(r);
#else
    static constexpr uint8_t kDeBruijn64[64] = {
         0u,  1u, 48u,  2u, 57u, 49u, 28u,  3u,
        61u, 58u, 50u, 42u, 38u, 29u, 17u,  4u,
        62u, 55u, 59u, 36u, 53u, 51u, 43u, 22u,
        45u, 39u, 33u, 30u, 24u, 18u, 12u,  5u,
        63u, 47u, 56u, 27u, 60u, 41u, 37u, 16u,
        54u, 35u, 52u, 21u, 44u, 32u, 23u, 11u,
        46u, 26u, 40u, 15u, 34u, 20u, 31u, 10u,
        25u, 14u, 19u,  9u, 13u,  8u,  7u,  6u
    };
    const uint64_t lsb = x & (0u - x);
    return static_cast<uint32_t>(kDeBruijn64[(lsb * 0x03F79D71B4CB0A89ULL) >> 58u]);
#endif
}

inline uint64_t rotl64_local(uint64_t x, uint32_t b) noexcept {
    return (x << b) | (x >> (64u - b));
}

inline void sipround_local(uint64_t& v0, uint64_t& v1, uint64_t& v2, uint64_t& v3) noexcept {
    v0 += v1;
    v1 = rotl64_local(v1, 13u) ^ v0;
    v0 = rotl64_local(v0, 32u);
    v2 += v3;
    v3 = rotl64_local(v3, 16u) ^ v2;
    v0 += v3;
    v3 = rotl64_local(v3, 21u) ^ v0;
    v2 += v1;
    v1 = rotl64_local(v1, 17u) ^ v2;
    v2 = rotl64_local(v2, 32u);
}

inline uint64_t load_le64(const uint8_t* p) noexcept {
    return static_cast<uint64_t>(p[0]) |
           (static_cast<uint64_t>(p[1]) << 8u) |
           (static_cast<uint64_t>(p[2]) << 16u) |
           (static_cast<uint64_t>(p[3]) << 24u) |
           (static_cast<uint64_t>(p[4]) << 32u) |
           (static_cast<uint64_t>(p[5]) << 40u) |
           (static_cast<uint64_t>(p[6]) << 48u) |
           (static_cast<uint64_t>(p[7]) << 56u);
}

inline void store_le64(uint8_t* p, uint64_t v) noexcept {
    WH3_DISABLE_AUTOVEC
    for (uint32_t i = 0u; i < 8u; ++i) {
        p[i] = static_cast<uint8_t>((v >> (8u * i)) & 0xFFu);
    }
}

void scalar_xor_row(uint8_t* dst, const uint8_t* src, size_t bytes) noexcept {
    size_t i = 0u;
    WH3_DISABLE_AUTOVEC
    for (; i + 8u <= bytes; i += 8u) {
        store_le64(dst + i, load_le64(dst + i) ^ load_le64(src + i));
    }
    WH3_DISABLE_AUTOVEC
    for (; i < bytes; ++i) {
        dst[i] ^= src[i];
    }
}

void scalar_xor_row_copy(uint8_t* dst, const uint8_t* a, const uint8_t* b, size_t bytes) noexcept {
    size_t i = 0u;
    WH3_DISABLE_AUTOVEC
    for (; i + 8u <= bytes; i += 8u) {
        store_le64(dst + i, load_le64(a + i) ^ load_le64(b + i));
    }
    WH3_DISABLE_AUTOVEC
    for (; i < bytes; ++i) {
        dst[i] = static_cast<uint8_t>(a[i] ^ b[i]);
    }
}

void scalar_xor_64(uint8_t* dst64, const uint8_t* src64) noexcept {
    WH3_DISABLE_AUTOVEC
    for (size_t i = 0u; i < 64u; i += 8u) {
        store_le64(dst64 + i, load_le64(dst64 + i) ^ load_le64(src64 + i));
    }
}

uint64_t scalar_or_reduce_64(const uint8_t* src64) noexcept {
    uint64_t acc = 0u;
    WH3_DISABLE_AUTOVEC
    for (size_t i = 0u; i < 64u; i += 8u) {
        acc |= load_le64(src64 + i);
    }
    return (acc != 0u) ? 1u : 0u;
}

void scalar_transpose_8x64(uint8_t* rows_8x64) noexcept {
    for (size_t w = 0u; w < 8u; ++w) {
        uint64_t r[8];
        WH3_DISABLE_AUTOVEC
        for (size_t j = 0u; j < 8u; ++j) {
            r[j] = load_le64(rows_8x64 + j * 64u + w * 8u);
        }
        WH3_DISABLE_AUTOVEC
        for (size_t p = 0u; p < 8u; p += 2u) {
            const uint64_t t = ((r[p] >> 1u) ^ r[p + 1u]) & kMask55;
            r[p + 1u] ^= t;
            r[p] ^= (t << 1u);
        }
        for (size_t base = 0u; base < 8u; base += 4u) {
            WH3_DISABLE_AUTOVEC
            for (size_t k = 0u; k < 2u; ++k) {
                const uint64_t t = ((r[base + k] >> 2u) ^ r[base + k + 2u]) & kMask33;
                r[base + k + 2u] ^= t;
                r[base + k] ^= (t << 2u);
            }
        }
        WH3_DISABLE_AUTOVEC
        for (size_t k = 0u; k < 4u; ++k) {
            const uint64_t t = ((r[k] >> 4u) ^ r[k + 4u]) & kMask0F;
            r[k + 4u] ^= t;
            r[k] ^= (t << 4u);
        }
        WH3_DISABLE_AUTOVEC
        for (size_t j = 0u; j < 8u; ++j) {
            store_le64(rows_8x64 + j * 64u + w * 8u, r[j]);
        }
    }
}

inline uint8_t scalar_gf2p8_affine_byte(uint8_t b, uint64_t gfni_mat) noexcept {
    uint8_t out = 0u;
    WH3_DISABLE_AUTOVEC
    for (uint32_t i = 0u; i < 8u; ++i) {
        const uint8_t row_mask = static_cast<uint8_t>((gfni_mat >> ((7u - i) * 8u)) & 0xFFu);
        uint8_t p = static_cast<uint8_t>(b & row_mask);
        p ^= static_cast<uint8_t>(p >> 4u);
        p ^= static_cast<uint8_t>(p >> 2u);
        p ^= static_cast<uint8_t>(p >> 1u);
        out |= static_cast<uint8_t>((p & 1u) << i);
    }
    return out;
}

void scalar_panel_matvec_impl(uint8_t* dst_transposed,
                              const uint8_t* src_transposed,
                              const uint64_t* gfni_blocks,
                              uint32_t out_blocks,
                              uint32_t in_blocks,
                              bool accumulate_dst) noexcept {
    for (uint32_t bi = 0u; bi < out_blocks; ++bi) {
        uint8_t* dst_blk = dst_transposed + static_cast<size_t>(bi) * 512u;
        if (!accumulate_dst) {
            std::memset(dst_blk, 0, 512u);
        }
        const uint64_t* row_mats = gfni_blocks + static_cast<size_t>(bi) * in_blocks;
        for (uint32_t bj = 0u; bj < in_blocks; ++bj) {
            const uint64_t mat = row_mats[bj];
            if (mat == 0u) continue;
            const uint8_t* src_blk = src_transposed + static_cast<size_t>(bj) * 512u;
            uint8_t lo_lut[16];
            uint8_t hi_lut[16];
            WH3_DISABLE_AUTOVEC
            for (uint32_t v = 0u; v < 16u; ++v) {
                lo_lut[v] = scalar_gf2p8_affine_byte(static_cast<uint8_t>(v), mat);
                hi_lut[v] = scalar_gf2p8_affine_byte(static_cast<uint8_t>(v << 4u), mat);
            }
            WH3_DISABLE_AUTOVEC
            for (size_t i = 0u; i < 512u; ++i) {
                const uint8_t b = src_blk[i];
                dst_blk[i] ^= static_cast<uint8_t>(lo_lut[b & 0x0Fu] ^ hi_lut[b >> 4u]);
            }
        }
    }
}

void scalar_panel_matvec_64(uint8_t* dst_transposed,
                            const uint8_t* src_transposed,
                            const uint64_t* gfni_blocks,
                            uint32_t out_blocks,
                            uint32_t in_blocks) noexcept {
    scalar_panel_matvec_impl(dst_transposed, src_transposed, gfni_blocks, out_blocks, in_blocks, false);
}

void scalar_panel_matvec_xor_64(uint8_t* dst_transposed,
                                const uint8_t* src_transposed,
                                const uint64_t* gfni_blocks,
                                uint32_t out_blocks,
                                uint32_t in_blocks) noexcept {
    scalar_panel_matvec_impl(dst_transposed, src_transposed, gfni_blocks, out_blocks, in_blocks, true);
}

inline uint64_t gf64_xt_u64(uint64_t a) noexcept {
    const uint64_t hi_mask = 0u - (a >> 63u);
    return (a << 1u) ^ (hi_mask & kGf64PolyLocal);
}

inline uint64_t gf64_mul_u64(uint64_t a, uint64_t b) noexcept {
    uint64_t acc = 0u;
    WH3_DISABLE_AUTOVEC
    for (uint32_t bit = 0u; bit < 64u; ++bit) {
        const uint64_t m = 0u - (b & 1u);
        acc ^= (a & m);
        a = gf64_xt_u64(a);
        b >>= 1u;
    }
    return acc;
}

void scalar_gf64_mul_64(uint8_t* dst64, const uint8_t* src64, uint64_t scalar) noexcept {
    WH3_DISABLE_AUTOVEC
    for (size_t i = 0u; i < 64u; i += 8u) {
        store_le64(dst64 + i, gf64_mul_u64(load_le64(src64 + i), scalar));
    }
}

void scalar_gf64_xt_64(uint8_t* dst64, const uint8_t* src64) noexcept {
    WH3_DISABLE_AUTOVEC
    for (size_t i = 0u; i < 64u; i += 8u) {
        store_le64(dst64 + i, gf64_xt_u64(load_le64(src64 + i)));
    }
}

void scalar_gf64_xt_xor_64(uint8_t* dst64, const uint8_t* src64) noexcept {
    WH3_DISABLE_AUTOVEC
    for (size_t i = 0u; i < 64u; i += 8u) {
        const uint64_t d = load_le64(dst64 + i);
        const uint64_t s = load_le64(src64 + i);
        store_le64(dst64 + i, gf64_xt_u64(d) ^ s);
    }
}

void scalar_gf64_xor_xt_64(uint8_t* dst64, const uint8_t* src64) noexcept {
    WH3_DISABLE_AUTOVEC
    for (size_t i = 0u; i < 64u; i += 8u) {
        const uint64_t d = load_le64(dst64 + i);
        const uint64_t s = load_le64(src64 + i);
        store_le64(dst64 + i, d ^ gf64_xt_u64(s));
    }
}

void scalar_siphash24_batch(uint64_t k0,
                            uint64_t k1,
                            const uint64_t* msgs,
                            uint64_t* outs,
                            size_t count) noexcept {
    const uint64_t iv0 = 0x736f6d6570736575ULL ^ k0;
    const uint64_t iv1 = 0x646f72616e646f6dULL ^ k1;
    const uint64_t iv2 = 0x6c7967656e657261ULL ^ k0;
    const uint64_t iv3 = 0x7465646279746573ULL ^ k1;
    const uint64_t b = uint64_t{8u} << 56u;

    for (size_t i = 0u; i < count; ++i) {
        const uint64_t m = msgs[i];
        uint64_t v0 = iv0, v1 = iv1, v2 = iv2, v3 = iv3 ^ m;
        sipround_local(v0, v1, v2, v3);
        sipround_local(v0, v1, v2, v3);
        v0 ^= m;
        v3 ^= b;
        sipround_local(v0, v1, v2, v3);
        sipround_local(v0, v1, v2, v3);
        v0 ^= b;
        v2 ^= 0xFFULL;
        sipround_local(v0, v1, v2, v3);
        sipround_local(v0, v1, v2, v3);
        sipround_local(v0, v1, v2, v3);
        sipround_local(v0, v1, v2, v3);
        outs[i] = v0 ^ v1 ^ v2 ^ v3;
    }
}

void scalar_siphash24_counter_batch(uint64_t k0,
                                    uint64_t k1,
                                    uint64_t ctr_start,
                                    uint64_t* outs,
                                    size_t count) noexcept {
    const uint64_t iv0 = 0x736f6d6570736575ULL ^ k0;
    const uint64_t iv1 = 0x646f72616e646f6dULL ^ k1;
    const uint64_t iv2 = 0x6c7967656e657261ULL ^ k0;
    const uint64_t iv3 = 0x7465646279746573ULL ^ k1;
    const uint64_t b = uint64_t{8u} << 56u;

    for (size_t i = 0u; i < count; ++i) {
        const uint64_t m = ctr_start + i;
        uint64_t v0 = iv0, v1 = iv1, v2 = iv2, v3 = iv3 ^ m;
        sipround_local(v0, v1, v2, v3);
        sipround_local(v0, v1, v2, v3);
        v0 ^= m;
        v3 ^= b;
        sipround_local(v0, v1, v2, v3);
        sipround_local(v0, v1, v2, v3);
        v0 ^= b;
        v2 ^= 0xFFULL;
        sipround_local(v0, v1, v2, v3);
        sipround_local(v0, v1, v2, v3);
        sipround_local(v0, v1, v2, v3);
        sipround_local(v0, v1, v2, v3);
        outs[i] = v0 ^ v1 ^ v2 ^ v3;
    }
}

template <typename ColIdx>
inline constexpr ColIdx col_sentinel() noexcept {
    return static_cast<ColIdx>(~ColIdx{0u});
}

template <typename ColIdx>
void scalar_sample_pc_support_retry0_impl(uint64_t sup_k0,
                                          uint64_t sup_k1,
                                          const Wh3SupportRule* rule,
                                          const uint32_t* pkt_ids,
                                          uint32_t id_base,
                                          size_t count,
                                          ColIdx* out_supp,
                                          uint32_t* out_reject_indices,
                                          size_t* out_reject_count) noexcept {
    const uint64_t iv0 = 0x736f6d6570736575ULL ^ sup_k0;
    const uint64_t iv1 = 0x646f72616e646f6dULL ^ sup_k1;
    const uint64_t iv2 = 0x6c7967656e657261ULL ^ sup_k0;
    const uint64_t iv3 = 0x7465646279746573ULL ^ sup_k1;
    const uint64_t b = uint64_t{8u} << 56u;

    const uint32_t a = rule->a;
    const uint32_t p = rule->p;
    const uint32_t draw_w = rule->draw_w;
    const uint32_t max_supp_deg = rule->max_supp_deg;
    const uint64_t w_pow = uint64_t{1u} << draw_w;
    const uint64_t w_mask = w_pow - 1u;
    const uint32_t bases[2] = {0u, a};
    const uint32_t pops[2]  = {a, p};
    uint64_t th_a[6], th_p[5];
    for (uint32_t d = 0u; d < 6u; ++d) th_a[d] = w_pow % static_cast<uint64_t>(a - d);
    for (uint32_t d = 0u; d < 5u; ++d) th_p[d] = (p > d) ? (w_pow % static_cast<uint64_t>(p - d)) : 0u;

    auto sip1 = [&](uint64_t m) noexcept -> uint64_t {
        uint64_t v0 = iv0, v1 = iv1, v2 = iv2, v3 = iv3 ^ m;
        sipround_local(v0, v1, v2, v3); sipround_local(v0, v1, v2, v3); v0 ^= m;
        v3 ^= b; sipround_local(v0, v1, v2, v3); sipround_local(v0, v1, v2, v3); v0 ^= b;
        v2 ^= 0xFFULL;
        sipround_local(v0, v1, v2, v3); sipround_local(v0, v1, v2, v3);
        sipround_local(v0, v1, v2, v3); sipround_local(v0, v1, v2, v3);
        return v0 ^ v1 ^ v2 ^ v3;
    };

    size_t rej_cnt = 0u;
    for (size_t i = 0u; i < count; ++i) {
        const uint32_t id = (pkt_ids != nullptr) ? pkt_ids[i] : (id_base + static_cast<uint32_t>(i));
        const uint64_t lo = sip1(static_cast<uint64_t>(id));
        const uint64_t hi = sip1(static_cast<uint64_t>(id) | (uint64_t{1u} << 32u));
        const uint32_t sel = static_cast<uint32_t>(lo & 0x1Fu);
        uint32_t d = 0u, hp = 0u;
        if (sel < rule->sel_t0)      { d = rule->d0_a; hp = rule->d0_p; }
        else if (sel < rule->sel_t1) { d = rule->d1_a; hp = rule->d1_p; }
        else                         { d = rule->d2_a; hp = 0u; }

        ColIdx* dst = out_supp + i * max_supp_deg;
        const uint32_t take[2] = {d, hp};
        uint32_t cnt = 0u;
        bool ok = true;
        for (uint32_t seg = 0u; seg < 2u; ++seg) {
            const uint32_t base = bases[seg];
            const uint32_t m_pop = pops[seg];
            const uint32_t t_cnt = take[seg];
            for (uint32_t j = m_pop - t_cnt; j < m_pop; ++j) {
                const uint32_t bit_off = 5u + cnt * draw_w;
                uint64_t x_t = (bit_off < 64u)
                    ? ((lo >> bit_off) | ((bit_off + draw_w > 64u) ? (hi << (64u - bit_off)) : 0u))
                    : (hi >> (bit_off - 64u));
                x_t &= w_mask;
                const uint64_t R_t = static_cast<uint64_t>(j + 1u);
                const uint64_t prod = x_t * R_t;
                const uint64_t r_mod = prod & w_mask;
                const uint64_t th = (seg == 0u) ? th_a[a - 1u - j] : th_p[p - 1u - j];
                if (r_mod < th) { ok = false; break; }
                const ColIdx pos = static_cast<ColIdx>(base + static_cast<uint32_t>(prod >> draw_w));
                bool exists = false;
                for (uint32_t prev = 0u; prev < cnt; ++prev) {
                    if (dst[prev] == pos) { exists = true; break; }
                }
                dst[cnt++] = exists ? static_cast<ColIdx>(base + j) : pos;
            }
            if (!ok) break;
        }
        if (ok) {
            if (max_supp_deg == 6u && cnt == 5u) dst[5] = col_sentinel<ColIdx>();
        } else {
            out_reject_indices[rej_cnt++] = static_cast<uint32_t>(i);
        }
    }
    *out_reject_count = rej_cnt;
}

void scalar_sample_pc_support_retry0_u16(uint64_t sup_k0, uint64_t sup_k1, const Wh3SupportRule* rule,
                                         const uint32_t* pkt_ids, uint32_t id_base, size_t count,
                                         uint16_t* out_supp, uint32_t* out_reject_indices,
                                         size_t* out_reject_count) noexcept {
    scalar_sample_pc_support_retry0_impl<uint16_t>(
        sup_k0, sup_k1, rule, pkt_ids, id_base, count, out_supp, out_reject_indices, out_reject_count);
}

void scalar_sample_pc_support_retry0_u32(uint64_t sup_k0, uint64_t sup_k1, const Wh3SupportRule* rule,
                                         const uint32_t* pkt_ids, uint32_t id_base, size_t count,
                                         uint32_t* out_supp, uint32_t* out_reject_indices,
                                         size_t* out_reject_count) noexcept {
    scalar_sample_pc_support_retry0_impl<uint32_t>(
        sup_k0, sup_k1, rule, pkt_ids, id_base, count, out_supp, out_reject_indices, out_reject_count);
}

template <typename ColIdx>
inline void get_plan_row(const Wh3SparseStripPlanT<ColIdx>& plan,
                         uint32_t row,
                         const ColIdx** out_ptr,
                         uint32_t* out_len) noexcept {
    if (row < plan.pkt_count) {
        if (plan.rx_offsets == nullptr) {
            const ColIdx* p = plan.rx_supp + static_cast<size_t>(row) * plan.max_supp_deg;
            *out_ptr = p;
            if (plan.max_supp_deg == 5u) {
                *out_len = 5u;
            } else {
                *out_len = (p[5] == col_sentinel<ColIdx>()) ? 5u : 6u;
            }
        } else {
            const uint32_t beg = plan.rx_offsets[row];
            const uint32_t end = plan.rx_offsets[row + 1u];
            *out_ptr = plan.rx_supp + beg;
            *out_len = end - beg;
        }
    } else {
        const uint32_t pr = row - plan.pkt_count;
        const uint32_t beg = plan.pre_offsets[pr];
        const uint32_t end = plan.pre_offsets[pr + 1u];
        *out_ptr = plan.pre_cols + beg;
        *out_len = end - beg;
    }
}

template <typename ColIdx>
void scalar_symbolic_f_and_h_impl(const Wh3SparseStripPlanT<ColIdx>* plan,
                                  uint64_t* F_slab,
                                  uint64_t* H_aug,
                                  uint32_t w0,
                                  uint32_t sw,
                                  uint32_t u_words,
                                  uint32_t row_words) noexcept {
    const uint32_t p0 = plan->p0;
    const uint32_t q  = plan->q;
    for (uint32_t step = 0u; step < p0; ++step) {
        const ColIdx piv_col = plan->C[step];
        const uint32_t row = static_cast<uint32_t>(plan->O[step]);
        const ColIdx* rcols = nullptr;
        uint32_t rlen = 0u;
        get_plan_row(*plan, row, &rcols, &rlen);
        uint64_t* dst = F_slab + static_cast<size_t>(piv_col) * sw;
        const uint32_t non_piv = (rlen > 0u) ? (rlen - 1u) : 0u;
        for (uint32_t t = 0u; t < non_piv; ++t) {
            const uint64_t* src = F_slab + static_cast<size_t>(rcols[t]) * sw;
            WH3_DISABLE_AUTOVEC
            for (uint32_t w = 0u; w < sw; ++w) {
                dst[w] ^= src[w];
            }
        }
    }
    for (uint32_t m_idx = 0u; m_idx < q; ++m_idx) {
        const uint32_t row = static_cast<uint32_t>(plan->O[p0 + m_idx]);
        const ColIdx* rcols = nullptr;
        uint32_t rlen = 0u;
        get_plan_row(*plan, row, &rcols, &rlen);
        uint64_t* hrow = H_aug + static_cast<size_t>(m_idx) * row_words;
        uint64_t* hdst = hrow + w0;
        for (uint32_t t = 0u; t < rlen; ++t) {
            const uint64_t* src = F_slab + static_cast<size_t>(rcols[t]) * sw;
            WH3_DISABLE_AUTOVEC
            for (uint32_t w = 0u; w < sw; ++w) {
                hdst[w] ^= src[w];
            }
        }
        if (w0 == 0u) {
            hrow[u_words + (m_idx >> 6u)] = uint64_t{1u} << (m_idx & 63u);
        }
    }
}

void scalar_symbolic_f_and_h_u16(const Wh3SparseStripPlanU16* plan, uint64_t* F_slab, uint64_t* H_aug,
                                 uint32_t w0, uint32_t sw, uint32_t u_words, uint32_t row_words) noexcept {
    scalar_symbolic_f_and_h_impl<uint16_t>(plan, F_slab, H_aug, w0, sw, u_words, row_words);
}

void scalar_symbolic_f_and_h_u32(const Wh3SparseStripPlanU32* plan, uint64_t* F_slab, uint64_t* H_aug,
                                 uint32_t w0, uint32_t sw, uint32_t u_words, uint32_t row_words) noexcept {
    scalar_symbolic_f_and_h_impl<uint32_t>(plan, F_slab, H_aug, w0, sw, u_words, row_words);
}

uint32_t scalar_m4ri_rref(uint64_t* H_aug,
                          uint64_t* m4ri_tbl,
                          uint32_t tbl_max_entries,
                          uint8_t* is_piv,
                          uint16_t* piv_cols,
                          uint32_t q,
                          uint32_t u,
                          uint32_t row_words) noexcept {
    if (q == 0u || u == 0u || tbl_max_entries < 2u || m4ri_tbl == nullptr) return 0u;
    uint32_t max_k = 1u;
    if (tbl_max_entries >= 64u && q >= 48u) max_k = 6u;
    else if (tbl_max_entries >= 32u && q >= 32u) max_k = 5u;
    else if (tbl_max_entries >= 16u) max_k = 4u;
    else if (tbl_max_entries >= 8u)  max_k = 3u;
    else if (tbl_max_entries >= 4u)  max_k = 2u;
    uint32_t rank_r = 0u;
    uint32_t col = 0u;
    uint32_t first_free_word = (u + 63u) / 64u;

    while (col < u && rank_r < q) {
        uint32_t blk_cols[6] = {};
        uint32_t blk_cnt = 0u;
        const uint32_t blk_row_start = rank_r;
        uint32_t w_start = (first_free_word < (col >> 6u)) ? first_free_word : (col >> 6u);

        while (col < u && rank_r < q && blk_cnt < max_k) {
            const uint32_t cw = col >> 6u;
            const uint32_t cs = col & 63u;
            const uint64_t cb = uint64_t{1u} << cs;
            uint32_t piv_col_bits = 0u;
            for (uint32_t p = 0u; p < blk_cnt; ++p) {
                if ((H_aug[static_cast<size_t>(blk_row_start + p) * row_words + cw] & cb) != 0u) {
                    piv_col_bits |= (uint32_t{1u} << p);
                }
            }
            uint32_t piv = q;
            for (uint32_t r = rank_r; r < q; ++r) {
                const uint64_t* rr = H_aug + static_cast<size_t>(r) * row_words;
                uint64_t bit_val = (rr[cw] >> cs) & 1u;
                uint32_t pm = piv_col_bits;
                while (pm != 0u) {
                    const uint32_t p = scalar_ctz64(pm);
                    pm &= (pm - 1u);
                    const uint32_t pc = blk_cols[p];
                    bit_val ^= ((rr[pc >> 6u] >> (pc & 63u)) & 1u);
                }
                if (bit_val != 0u) { piv = r; break; }
            }
            if (piv == q) {
                if (cw < first_free_word) {
                    first_free_word = cw;
                    if (first_free_word < w_start) w_start = first_free_word;
                }
                ++col;
                continue;
            }
            if (piv != rank_r) {
                uint64_t* ra = H_aug + static_cast<size_t>(rank_r) * row_words;
                uint64_t* rb = H_aug + static_cast<size_t>(piv) * row_words;
                WH3_DISABLE_AUTOVEC
                for (uint32_t w = w_start; w < row_words; ++w) {
                    const uint64_t t = ra[w]; ra[w] = rb[w]; rb[w] = t;
                }
            }
            uint64_t* cur = H_aug + static_cast<size_t>(rank_r) * row_words;
            for (uint32_t p = 0u; p < blk_cnt; ++p) {
                const uint32_t pc = blk_cols[p];
                if ((cur[pc >> 6u] & (uint64_t{1u} << (pc & 63u))) != 0u) {
                    const uint64_t* pr = H_aug + static_cast<size_t>(blk_row_start + p) * row_words;
                    WH3_DISABLE_AUTOVEC
                    for (uint32_t w = w_start; w < row_words; ++w) cur[w] ^= pr[w];
                }
            }
            for (uint32_t p = 0u; p < blk_cnt; ++p) {
                uint64_t* pr = H_aug + static_cast<size_t>(blk_row_start + p) * row_words;
                if ((pr[cw] & cb) != 0u) {
                    WH3_DISABLE_AUTOVEC
                    for (uint32_t w = w_start; w < row_words; ++w) pr[w] ^= cur[w];
                }
            }
            blk_cols[blk_cnt] = col;
            piv_cols[rank_r] = static_cast<uint16_t>(col);
            is_piv[col] = 1u;
            ++blk_cnt;
            ++rank_r;
            ++col;
        }
        if (blk_cnt == 0u) break;

        const uint32_t rem_w = row_words - w_start;
        const uint32_t tbl_sz = uint32_t{1u} << blk_cnt;
        std::memset(m4ri_tbl, 0, static_cast<size_t>(rem_w) * sizeof(uint64_t));
        uint32_t prev_g = 0u;
        for (uint32_t idx = 1u; idx < tbl_sz; ++idx) {
            const uint32_t cur_g = idx ^ (idx >> 1u);
            const uint32_t bit = scalar_ctz64(idx);
            const uint64_t* pr = H_aug + static_cast<size_t>(blk_row_start + bit) * row_words + w_start;
            const uint64_t* pt = m4ri_tbl + static_cast<size_t>(prev_g) * rem_w;
            uint64_t* dt = m4ri_tbl + static_cast<size_t>(cur_g) * rem_w;
            WH3_DISABLE_AUTOVEC
            for (uint32_t w = 0u; w < rem_w; ++w) dt[w] = pt[w] ^ pr[w];
            prev_g = cur_g;
        }

        const uint32_t blk_row_end = blk_row_start + blk_cnt;
        const bool contig = (blk_cols[blk_cnt - 1u] == blk_cols[0] + blk_cnt - 1u) &&
                            ((blk_cols[0] >> 6u) == (blk_cols[blk_cnt - 1u] >> 6u));
        const uint32_t cw0 = blk_cols[0] >> 6u;
        const uint32_t cs0 = blk_cols[0] & 63u;
        const uint32_t kmask = tbl_sz - 1u;
        auto sweep_range = [&](uint32_t r_beg, uint32_t r_end) noexcept {
            for (uint32_t r = r_beg; r < r_end; ++r) {
                uint64_t* rr = H_aug + static_cast<size_t>(r) * row_words;
                uint32_t nib = 0u;
                if (contig) {
                    nib = static_cast<uint32_t>((rr[cw0] >> cs0) & kmask);
                } else {
                    for (uint32_t b = 0u; b < blk_cnt; ++b) {
                        nib |= static_cast<uint32_t>((rr[blk_cols[b] >> 6u] >> (blk_cols[b] & 63u)) & 1u) << b;
                    }
                }
                if (nib != 0u) {
                    const uint64_t* add_r = m4ri_tbl + static_cast<size_t>(nib) * rem_w;
                    uint64_t* dst = rr + w_start;
                    WH3_DISABLE_AUTOVEC
                    for (uint32_t w = 0u; w < rem_w; ++w) dst[w] ^= add_r[w];
                }
            }
        };
        sweep_range(0u, blk_row_start);
        sweep_range(blk_row_end, q);
    }
    return rank_r;
}

template <typename ColIdx>
void scalar_reverse_tag_prop_96_impl(const Wh3SparseStripPlanT<ColIdx>* plan,
                                     const Wh3Tag96* tag_R,
                                     Wh3Tag96* TT) noexcept {
    const uint32_t n = plan->n;
    const uint32_t m = plan->m;
    const uint32_t p0 = plan->p0;
    const uint8_t* tc = plan->tag_coords_3;
    const Wh3Tag96* r0_tbl = tag_R;
    const Wh3Tag96* r1_tbl = tag_R + m;
    const Wh3Tag96* r2_tbl = tag_R + static_cast<size_t>(2u * m);
    for (uint32_t c = 0u; c < n; ++c) {
        const Wh3Tag96& t0 = r0_tbl[tc[0]];
        const Wh3Tag96& t1 = r1_tbl[tc[1]];
        const Wh3Tag96& t2 = r2_tbl[tc[2]];
        TT[c].a = t0.a ^ t1.a ^ t2.a;
        TT[c].b = t0.b ^ t1.b ^ t2.b;
        tc += 3u;
    }
    for (uint32_t step = p0; step > 0u; --step) {
        const uint32_t k_idx = step - 1u;
        const ColIdx piv_col = plan->C[k_idx];
        const uint32_t row = static_cast<uint32_t>(plan->O[k_idx]);
        const uint64_t ta = TT[piv_col].a;
        const uint64_t tb = TT[piv_col].b;
        const ColIdx* rcols = nullptr;
        uint32_t rlen = 0u;
        get_plan_row(*plan, row, &rcols, &rlen);
        const uint32_t non_piv = (rlen > 0u) ? (rlen - 1u) : 0u;
        for (uint32_t t = 0u; t < non_piv; ++t) {
            const ColIdx col = rcols[t];
            TT[col].a ^= ta;
            TT[col].b ^= tb;
        }
    }
}

void scalar_reverse_tag_prop_96_u16(const Wh3SparseStripPlanU16* plan, const Wh3Tag96* tag_R, Wh3Tag96* TT) noexcept {
    scalar_reverse_tag_prop_96_impl<uint16_t>(plan, tag_R, TT);
}

void scalar_reverse_tag_prop_96_u32(const Wh3SparseStripPlanU32* plan, const Wh3Tag96* tag_R, Wh3Tag96* TT) noexcept {
    scalar_reverse_tag_prop_96_impl<uint32_t>(plan, tag_R, TT);
}

bool scalar_execute_pencil_64(const Wh3PencilSchedule* sched,
                              const uint64_t* orig_A,
                              const uint64_t* orig_B,
                              const uint8_t* rhs_h_x64,
                              uint8_t* out_x_f_x64,
                              uint8_t* scratch64) noexcept {
    if (sched->valid == 0u) return false;
    const uint32_t h = sched->h_rows;
    const uint32_t f = sched->f_cols;
    const uint32_t num_rec = sched->num_rec;
    const uint32_t m = sched->core_dim;

    uint8_t* r_cur = scratch64;
    uint8_t* y_buf = scratch64 + static_cast<size_t>(h) * 64u;
    uint8_t* tmp0  = scratch64 + static_cast<size_t>(2u * h) * 64u;
    uint8_t* tmp1  = tmp0 + 64u;

    if (f == 0u) {
        for (uint32_t r = 0u; r < h; ++r) {
            if (scalar_or_reduce_64(rhs_h_x64 + static_cast<size_t>(r) * 64u) != 0u) {
                return false;
            }
        }
        return true;
    }

    std::memcpy(r_cur, rhs_h_x64, static_cast<size_t>(h) * 64u);
    std::memset(out_x_f_x64, 0, static_cast<size_t>(f) * 64u);

    for (uint32_t k = 0u; k < num_rec; ++k) {
        const uint8_t* piv_r = r_cur + static_cast<size_t>(sched->rec_piv_row[k]) * 64u;
        uint64_t em = sched->row_map[k];
        while (em != 0u) {
            const uint32_t r = scalar_ctz64(em);
            em &= (em - 1u);
            scalar_xor_64(r_cur + static_cast<size_t>(r) * 64u, piv_r);
        }
    }

    if (m > 0u) {
        for (uint32_t j = 0u; j < m; ++j) {
            uint8_t* dst = y_buf + static_cast<size_t>(j) * 64u;
            std::memset(dst, 0, 64u);
            uint64_t lm = sched->row_map[num_rec + j];
            while (lm != 0u) {
                const uint32_t r = scalar_ctz64(lm);
                lm &= (lm - 1u);
                scalar_xor_64(dst, r_cur + static_cast<size_t>(r) * 64u);
            }
        }

        for (uint32_t ci = sched->num_chains; ci > 0u; --ci) {
            const Wh3KrylovChain& ch = sched->chains[ci - 1u];
            const uint64_t dep_mask = ch.desc & kMask48;
            const uint32_t start = static_cast<uint32_t>((ch.desc >> 48u) & 0x3Fu);
            const uint32_t len   = static_cast<uint32_t>((ch.desc >> 54u) & 0x3Fu);

            std::memcpy(tmp0, y_buf + static_cast<size_t>(start + len - 1u) * 64u, 64u);
            for (uint32_t j = len - 1u; j > 0u; --j) {
                scalar_gf64_xt_xor_64(tmp0, y_buf + static_cast<size_t>(start + j - 1u) * 64u);
            }
            scalar_gf64_mul_64(tmp1, tmp0, ch.p_theta_inv);

            uint64_t earlier = dep_mask & ((uint64_t{1u} << start) - 1u);
            while (earlier != 0u) {
                const uint32_t i = scalar_ctz64(earlier);
                earlier &= (earlier - 1u);
                scalar_xor_64(y_buf + static_cast<size_t>(i) * 64u, tmp1);
            }

            std::memcpy(tmp0, tmp1, 64u);
            for (uint32_t j = len - 1u; j > 0u; --j) {
                uint8_t* slot_j = y_buf + static_cast<size_t>(start + j) * 64u;
                scalar_gf64_xor_xt_64(slot_j, tmp0);
                if (((dep_mask >> (start + j)) & 1u) != 0u) {
                    scalar_xor_64(slot_j, tmp1);
                }
                WH3_DISABLE_AUTOVEC
                for (size_t b = 0u; b < 64u; b += 8u) {
                    const uint64_t va = load_le64(slot_j + b);
                    const uint64_t vb = load_le64(tmp0 + b);
                    store_le64(slot_j + b, vb);
                    store_le64(tmp0 + b, va);
                }
            }
            std::memcpy(y_buf + static_cast<size_t>(start) * 64u, tmp0, 64u);
        }

        for (uint32_t j = 0u; j < m; ++j) {
            uint8_t* dst = out_x_f_x64 + static_cast<size_t>(sched->core_col_map[j]) * 64u;
            uint64_t wm = sched->col_map[num_rec + j];
            while (wm != 0u) {
                const uint32_t c = scalar_ctz64(wm);
                wm &= (wm - 1u);
                scalar_xor_64(dst, y_buf + static_cast<size_t>(c) * 64u);
            }
        }
    }

    for (uint32_t k = num_rec; k > 0u; --k) {
        const uint32_t step = k - 1u;
        std::memcpy(tmp0, r_cur + static_cast<size_t>(sched->rec_piv_row[step]) * 64u, 64u);
        uint64_t am = sched->upper_A[step];
        while (am != 0u) {
            const uint32_t c = scalar_ctz64(am);
            am &= (am - 1u);
            scalar_xor_64(tmp0, out_x_f_x64 + static_cast<size_t>(c) * 64u);
        }
        uint64_t bm = sched->upper_B[step];
        if (bm != 0u) {
            std::memset(tmp1, 0, 64u);
            while (bm != 0u) {
                const uint32_t c = scalar_ctz64(bm);
                bm &= (bm - 1u);
                scalar_xor_64(tmp1, out_x_f_x64 + static_cast<size_t>(c) * 64u);
            }
            scalar_gf64_xor_xt_64(tmp0, tmp1);
        }
        uint64_t vm = sched->col_map[step];
        while (vm != 0u) {
            const uint32_t c = scalar_ctz64(vm);
            vm &= (vm - 1u);
            scalar_xor_64(out_x_f_x64 + static_cast<size_t>(c) * 64u, tmp0);
        }
    }

    for (uint32_t r = 0u; r < h; ++r) {
        std::memcpy(tmp0, rhs_h_x64 + static_cast<size_t>(r) * 64u, 64u);
        uint64_t am = orig_A[r];
        while (am != 0u) {
            const uint32_t c = scalar_ctz64(am);
            am &= (am - 1u);
            scalar_xor_64(tmp0, out_x_f_x64 + static_cast<size_t>(c) * 64u);
        }
        uint64_t bm = orig_B[r];
        if (bm != 0u) {
            std::memset(tmp1, 0, 64u);
            while (bm != 0u) {
                const uint32_t c = scalar_ctz64(bm);
                bm &= (bm - 1u);
                scalar_xor_64(tmp1, out_x_f_x64 + static_cast<size_t>(c) * 64u);
            }
            scalar_gf64_xor_xt_64(tmp0, tmp1);
        }
        if (scalar_or_reduce_64(tmp0) != 0u) {
            return false;
        }
    }
    return true;
}

bool scalar_execute_pencil_64_panels(const Wh3PencilSchedule* sched,
                                     const Wh3PencilGfniPanels* /*panels*/,
                                     const uint64_t* orig_A,
                                     const uint64_t* orig_B,
                                     const uint8_t* rhs_h_x64,
                                     uint8_t* out_x_f_x64,
                                     uint8_t* scratch64) noexcept {
    return scalar_execute_pencil_64(sched, orig_A, orig_B, rhs_h_x64, out_x_f_x64, scratch64);
}

inline void scalar_load_rhs_64(const uint8_t* const* input_ptrs,
                               uint32_t pkt_count,
                               uint32_t row,
                               size_t off,
                               size_t strip_len,
                               uint8_t* dst64) noexcept {
    if (row < pkt_count) {
        const uint8_t* src = input_ptrs[row];
        if (src == nullptr) {
            std::memset(dst64, 0, 64u);
        } else if (strip_len == 64u) {
            std::memcpy(dst64, src + off, 64u);
        } else {
            std::memcpy(dst64, src + off, strip_len);
            std::memset(dst64 + strip_len, 0, 64u - strip_len);
        }
    } else {
        std::memset(dst64, 0, 64u);
    }
}

template <typename ColIdx>
bool scalar_solve_strip_64_impl(const Wh3SparseStripPlanT<ColIdx>* plan,
                                const uint8_t* const* input_ptrs,
                                size_t off,
                                size_t strip_len,
                                uint8_t* d_stripe,
                                uint8_t* w_buf,
                                uint8_t* shared_stage,
                                uint8_t* ab_buf) noexcept {
    const uint32_t p0 = plan->p0;
    const uint32_t u  = plan->u;
    const uint32_t q  = plan->q;
    const uint32_t m  = plan->m;
    const uint32_t h  = plan->h;
    const uint32_t h2_blk = plan->h2_blk;
    const bool reidx = (plan->reindexed_d_stripe != 0u);

    if (reidx) {
        std::memset(d_stripe + static_cast<size_t>(p0) * 64u, 0, static_cast<size_t>(u) * 64u);
    } else {
        for (uint32_t i = 0u; i < u; ++i) {
            std::memset(d_stripe + static_cast<size_t>(plan->C[p0 + i]) * 64u, 0, 64u);
        }
    }

    auto run_pivots_scalar = [&]() noexcept {
        if (plan->piv4_cols != nullptr) {
            const ColIdx* p4 = plan->piv4_cols;
            uint32_t step = 0u;
            for (uint32_t run = 0u; run < plan->num_piv_runs; ++run) {
                const uint32_t end_step = step + plan->piv_run_lens[run];
                for (; step < end_step; ++step) {
                    const uint32_t dst_slot = reidx ? step : static_cast<uint32_t>(plan->C[step]);
                    const uint32_t row = static_cast<uint32_t>(plan->O[step]);
                    uint8_t* dst = d_stripe + static_cast<size_t>(dst_slot) * 64u;
                    scalar_load_rhs_64(input_ptrs, plan->pkt_count, row, off, strip_len, dst);
                    scalar_xor_64(dst, d_stripe + static_cast<size_t>(p4[0]) * 64u);
                    scalar_xor_64(dst, d_stripe + static_cast<size_t>(p4[1]) * 64u);
                    scalar_xor_64(dst, d_stripe + static_cast<size_t>(p4[2]) * 64u);
                    scalar_xor_64(dst, d_stripe + static_cast<size_t>(p4[3]) * 64u);
                    p4 += 4u;
                }
                if (step < p0) {
                    const uint32_t dst_slot = reidx ? step : static_cast<uint32_t>(plan->C[step]);
                    const uint32_t pr = static_cast<uint32_t>(plan->O[step]) - plan->pkt_count;
                    uint8_t* dst = d_stripe + static_cast<size_t>(dst_slot) * 64u;
                    std::memset(dst, 0, 64u);
                    const uint32_t beg = plan->pre_offsets[pr];
                    const uint32_t end = plan->pre_offsets[pr + 1u];
                    if (end > beg) {
                        const uint32_t last = end - 1u;
                        for (uint32_t idx = beg; idx < last; ++idx) {
                            scalar_xor_64(dst, d_stripe + static_cast<size_t>(plan->pre_cols[idx]) * 64u);
                        }
                    }
                    ++step;
                }
            }
            return;
        }
        for (uint32_t step = 0u; step < p0; ++step) {
            const uint32_t dst_slot = reidx ? step : static_cast<uint32_t>(plan->C[step]);
            const uint32_t row = static_cast<uint32_t>(plan->O[step]);
            uint8_t* dst = d_stripe + static_cast<size_t>(dst_slot) * 64u;
            scalar_load_rhs_64(input_ptrs, plan->pkt_count, row, off, strip_len, dst);
            const ColIdx* rcols = nullptr;
            uint32_t rlen = 0u;
            get_plan_row(*plan, row, &rcols, &rlen);
            const uint32_t non_piv = (rlen > 0u) ? (rlen - 1u) : 0u;
            for (uint32_t t = 0u; t < non_piv; ++t) {
                scalar_xor_64(dst, d_stripe + static_cast<size_t>(rcols[t]) * 64u);
            }
        }
    };
    run_pivots_scalar();

    if (q > 0u) {
        const size_t e_padded = static_cast<size_t>(plan->q_blk) * 8u;
        const ColIdx* r5 = plan->res5_cols;
        for (uint32_t m_idx = 0u; m_idx < q; ++m_idx) {
            const uint32_t row = static_cast<uint32_t>(plan->O[p0 + m_idx]);
            uint8_t* dst = shared_stage + static_cast<size_t>(m_idx) * 64u;
            if (r5 != nullptr && row < plan->pkt_count) {
                scalar_load_rhs_64(input_ptrs, plan->pkt_count, row, off, strip_len, dst);
                scalar_xor_64(dst, d_stripe + static_cast<size_t>(r5[0]) * 64u);
                scalar_xor_64(dst, d_stripe + static_cast<size_t>(r5[1]) * 64u);
                scalar_xor_64(dst, d_stripe + static_cast<size_t>(r5[2]) * 64u);
                scalar_xor_64(dst, d_stripe + static_cast<size_t>(r5[3]) * 64u);
                scalar_xor_64(dst, d_stripe + static_cast<size_t>(r5[4]) * 64u);
                r5 += 5u;
            } else {
                scalar_load_rhs_64(input_ptrs, plan->pkt_count, row, off, strip_len, dst);
                const ColIdx* rcols = nullptr;
                uint32_t rlen = 0u;
                get_plan_row(*plan, row, &rcols, &rlen);
                for (uint32_t t = 0u; t < rlen; ++t) {
                    scalar_xor_64(dst, d_stripe + static_cast<size_t>(rcols[t]) * 64u);
                }
            }
        }
        for (size_t z = q; z < e_padded; ++z) {
            std::memset(shared_stage + z * 64u, 0, 64u);
        }
        for (uint32_t bj = 0u; bj < plan->q_blk; ++bj) {
            scalar_transpose_8x64(shared_stage + static_cast<size_t>(bj) * 512u);
        }
        if (plan->q_chk > 0u) {
            alignas(64) uint8_t chk_blk_buf[512];
            for (uint32_t bi = 0u; bi < plan->chk_blk; ++bi) {
                scalar_panel_matvec_64(
                    chk_blk_buf, shared_stage,
                    plan->Q_bot_panels + static_cast<size_t>(bi) * plan->q_blk,
                    1u, plan->q_blk);
                for (size_t r = 0u; r < 8u; ++r) {
                    if (scalar_or_reduce_64(chk_blk_buf + r * 64u) != 0u) {
                        return false;
                    }
                }
            }
        }
        if (plan->r_blk > 0u) {
            scalar_panel_matvec_64(w_buf, shared_stage, plan->Q_top_panels, plan->r_blk, plan->q_blk);
        }
    }

    const size_t m3_padded = static_cast<size_t>(plan->m3_blk) * 8u;
    std::memset(shared_stage, 0, m3_padded * 64u);
    uint8_t* b0 = shared_stage;
    uint8_t* b1 = shared_stage + static_cast<size_t>(m) * 64u;
    uint8_t* b2 = shared_stage + static_cast<size_t>(2u * m) * 64u;
    const uint8_t* tag_coords_3 = plan->tag_coords_3;
    if (reidx) {
        for (uint32_t step = 0u; step < p0; ++step) {
            const uint8_t* src = d_stripe + static_cast<size_t>(step) * 64u;
            const uint8_t* tc = tag_coords_3 + static_cast<size_t>(step) * 3u;
            scalar_xor_64(b0 + static_cast<size_t>(tc[0]) * 64u, src);
            scalar_xor_64(b1 + static_cast<size_t>(tc[1]) * 64u, src);
            scalar_xor_64(b2 + static_cast<size_t>(tc[2]) * 64u, src);
        }
    } else {
        for (uint32_t step = 0u; step < p0; ++step) {
            const uint32_t c = static_cast<uint32_t>(plan->C[step]);
            const uint8_t* src = d_stripe + static_cast<size_t>(c) * 64u;
            const uint8_t* tc = tag_coords_3 + static_cast<size_t>(c) * 3u;
            scalar_xor_64(b0 + static_cast<size_t>(tc[0]) * 64u, src);
            scalar_xor_64(b1 + static_cast<size_t>(tc[1]) * 64u, src);
            scalar_xor_64(b2 + static_cast<size_t>(tc[2]) * 64u, src);
        }
    }
    for (uint32_t bj = 0u; bj < plan->m3_blk; ++bj) {
        scalar_transpose_8x64(shared_stage + static_cast<size_t>(bj) * 512u);
    }

    scalar_panel_matvec_64(ab_buf, shared_stage, plan->R_panels, h2_blk, plan->m3_blk);
    if (plan->r_blk > 0u) {
        scalar_panel_matvec_xor_64(ab_buf, w_buf, plan->U_p_panels, h2_blk, plan->r_blk);
    }
    for (uint32_t bi = 0u; bi < h2_blk; ++bi) {
        scalar_transpose_8x64(ab_buf + static_cast<size_t>(bi) * 512u);
    }

    uint8_t* rh_buf = ab_buf;
    uint8_t* if_buf = ab_buf + static_cast<size_t>(h) * 64u;
    for (uint32_t r = 0u; r < h; ++r) {
        scalar_gf64_xor_xt_64(rh_buf + static_cast<size_t>(r) * 64u,
                              if_buf + static_cast<size_t>(r) * 64u);
    }

    if (!scalar_execute_pencil_64(plan->pencil, plan->orig_A, plan->orig_B, rh_buf, if_buf, shared_stage)) {
        return false;
    }

    if (plan->rank_r > 0u) {
        if (plan->free_f > 0u) {
            const size_t f_padded = static_cast<size_t>(plan->f_blk) * 8u;
            for (size_t z = plan->free_f; z < f_padded; ++z) {
                std::memset(if_buf + z * 64u, 0, 64u);
            }
            for (uint32_t bj = 0u; bj < plan->f_blk; ++bj) {
                scalar_transpose_8x64(if_buf + static_cast<size_t>(bj) * 512u);
            }
            scalar_panel_matvec_xor_64(w_buf, if_buf, plan->Y_panels, plan->r_blk, plan->f_blk);
            for (uint32_t bj = 0u; bj < plan->f_blk; ++bj) {
                scalar_transpose_8x64(if_buf + static_cast<size_t>(bj) * 512u);
            }
        }
        for (uint32_t bi = 0u; bi < plan->r_blk; ++bi) {
            scalar_transpose_8x64(w_buf + static_cast<size_t>(bi) * 512u);
        }
    }

    if (reidx) {
        std::memcpy(d_stripe + static_cast<size_t>(p0) * 64u, w_buf, static_cast<size_t>(plan->rank_r) * 64u);
        std::memcpy(d_stripe + static_cast<size_t>(p0 + plan->rank_r) * 64u,
                    if_buf, static_cast<size_t>(plan->free_f) * 64u);
    } else {
        for (uint32_t i = 0u; i < plan->rank_r; ++i) {
            std::memcpy(d_stripe + static_cast<size_t>(plan->C[p0 + plan->piv_cols[i]]) * 64u,
                        w_buf + static_cast<size_t>(i) * 64u, 64u);
        }
        for (uint32_t c = 0u; c < plan->free_f; ++c) {
            std::memcpy(d_stripe + static_cast<size_t>(plan->C[p0 + plan->free_cols[c]]) * 64u,
                        if_buf + static_cast<size_t>(c) * 64u, 64u);
        }
    }
    run_pivots_scalar();
    return true;
}

bool scalar_solve_strip_64_u16(const Wh3SparseStripPlanU16* plan, const uint8_t* const* input_ptrs,
                               size_t off, size_t strip_len, uint8_t* d_stripe, uint8_t* w_buf,
                               uint8_t* shared_stage, uint8_t* ab_buf) noexcept {
    return scalar_solve_strip_64_impl<uint16_t>(
        plan, input_ptrs, off, strip_len, d_stripe, w_buf, shared_stage, ab_buf);
}

bool scalar_solve_strip_64_u32(const Wh3SparseStripPlanU32* plan, const uint8_t* const* input_ptrs,
                               size_t off, size_t strip_len, uint8_t* d_stripe, uint8_t* w_buf,
                               uint8_t* shared_stage, uint8_t* ab_buf) noexcept {
    return scalar_solve_strip_64_impl<uint32_t>(
        plan, input_ptrs, off, strip_len, d_stripe, w_buf, shared_stage, ab_buf);
}

template <typename ColIdx>
void scalar_emit_sparse_64_impl(const uint8_t* d_stripe,
                                const ColIdx* emit_cols,
                                const uint32_t* dst_indices,
                                size_t count,
                                uint32_t max_supp_deg,
                                uint8_t* const* dst_ptrs,
                                uint8_t* dst_base,
                                size_t dst_stride,
                                size_t off,
                                size_t strip_len) noexcept {
    alignas(64) uint8_t acc64[64];
    for (size_t i = 0u; i < count; ++i) {
        const ColIdx* cs = emit_cols + i * max_supp_deg;
        std::memcpy(acc64, d_stripe + static_cast<size_t>(cs[0]) * 64u, 64u);
        scalar_xor_64(acc64, d_stripe + static_cast<size_t>(cs[1]) * 64u);
        scalar_xor_64(acc64, d_stripe + static_cast<size_t>(cs[2]) * 64u);
        scalar_xor_64(acc64, d_stripe + static_cast<size_t>(cs[3]) * 64u);
        scalar_xor_64(acc64, d_stripe + static_cast<size_t>(cs[4]) * 64u);
        if (max_supp_deg == 6u && cs[5] != col_sentinel<ColIdx>()) {
            scalar_xor_64(acc64, d_stripe + static_cast<size_t>(cs[5]) * 64u);
        }
        const size_t slot = (dst_indices != nullptr) ? static_cast<size_t>(dst_indices[i]) : i;
        uint8_t* dst = (dst_ptrs != nullptr) ? dst_ptrs[slot] : (dst_base + slot * dst_stride);
        std::memcpy(dst + off, acc64, strip_len);
    }
}

void scalar_emit_sparse_64_u16(const uint8_t* d_stripe, const uint16_t* emit_cols, const uint32_t* dst_indices,
                               size_t count, uint32_t max_supp_deg, uint8_t* const* dst_ptrs,
                               uint8_t* dst_base, size_t dst_stride, size_t off, size_t strip_len) noexcept {
    scalar_emit_sparse_64_impl<uint16_t>(
        d_stripe, emit_cols, dst_indices, count, max_supp_deg, dst_ptrs, dst_base, dst_stride, off, strip_len);
}

void scalar_emit_sparse_64_u32(const uint8_t* d_stripe, const uint32_t* emit_cols, const uint32_t* dst_indices,
                               size_t count, uint32_t max_supp_deg, uint8_t* const* dst_ptrs,
                               uint8_t* dst_base, size_t dst_stride, size_t off, size_t strip_len) noexcept {
    scalar_emit_sparse_64_impl<uint32_t>(
        d_stripe, emit_cols, dst_indices, count, max_supp_deg, dst_ptrs, dst_base, dst_stride, off, strip_len);
}

const Wh3KernelTable kScalarTable = {
    "Scalar",
    static_cast<uint32_t>(WirehairV3Isa_Scalar),
    0u,
    &scalar_xor_row,
    &scalar_xor_row_copy,
    &scalar_xor_64,
    &scalar_or_reduce_64,
    &scalar_transpose_8x64,
    &scalar_panel_matvec_64,
    &scalar_panel_matvec_xor_64,
    &scalar_gf64_mul_64,
    &scalar_gf64_xt_64,
    &scalar_gf64_xt_xor_64,
    &scalar_gf64_xor_xt_64,
    &scalar_siphash24_batch,
    &scalar_siphash24_counter_batch,
    &scalar_sample_pc_support_retry0_u16,
    &scalar_sample_pc_support_retry0_u32,
    &scalar_symbolic_f_and_h_u16,
    &scalar_symbolic_f_and_h_u32,
    &scalar_m4ri_rref,
    &scalar_reverse_tag_prop_96_u16,
    &scalar_reverse_tag_prop_96_u32,
    &scalar_execute_pencil_64,
    &scalar_execute_pencil_64_panels,
    &scalar_solve_strip_64_u16,
    &scalar_solve_strip_64_u32,
    &scalar_emit_sparse_64_u16,
    &scalar_emit_sparse_64_u32
};

// ============================================================================
// Lock-Free Zero-.init_array Runtime CPUID / XGETBV / NEON Dispatcher
// ============================================================================

#if !defined(_M_ARM64EC) && !defined(__arm64ec__) && (defined(__x86_64__) || defined(_M_X64))
inline constexpr uint32_t kCapInit       = 1u << 0u;
inline constexpr uint32_t kCapSsse3      = 1u << 1u;
inline constexpr uint32_t kCapSse41      = 1u << 2u;
inline constexpr uint32_t kCapPclmul     = 1u << 3u;
inline constexpr uint32_t kCapPopcnt     = 1u << 4u;
inline constexpr uint32_t kCapAvx2       = 1u << 5u;
inline constexpr uint32_t kCapGfni       = 1u << 6u;
inline constexpr uint32_t kCapVpclmul    = 1u << 7u;
inline constexpr uint32_t kCapAvx512Core = 1u << 8u;

inline void cpuid_ex(uint32_t leaf, uint32_t subleaf, uint32_t out[4]) noexcept {
#if defined(_MSC_VER)
    int cpu_info[4] = {0, 0, 0, 0};
    __cpuidex(cpu_info, static_cast<int>(leaf), static_cast<int>(subleaf));
    for (int i = 0; i < 4; ++i) out[i] = static_cast<uint32_t>(cpu_info[i]);
#else
    __asm__ volatile(
        "cpuid"
        : "=a"(out[0]), "=b"(out[1]), "=c"(out[2]), "=d"(out[3])
        : "a"(leaf), "c"(subleaf));
#endif
}

inline uint64_t xgetbv_0() noexcept {
#if defined(_MSC_VER)
    return _xgetbv(0u);
#else
    uint32_t eax = 0u, edx = 0u;
    __asm__ volatile(".byte 0x0f, 0x01, 0xd0" : "=a"(eax), "=d"(edx) : "c"(0));
    return (static_cast<uint64_t>(edx) << 32u) | eax;
#endif
}

uint32_t detect_x86_caps_bits() noexcept {
    uint32_t bits = kCapInit;
    uint32_t r0[4] = {};
    cpuid_ex(0u, 0u, r0);
    const uint32_t max_leaf = r0[0];
    if (max_leaf < 1u) return bits;

    uint32_t r1[4] = {};
    cpuid_ex(1u, 0u, r1);
    if ((r1[2] >> 1u) & 1u)  bits |= kCapPclmul;
    if ((r1[2] >> 9u) & 1u)  bits |= kCapSsse3;
    if ((r1[2] >> 19u) & 1u) bits |= kCapSse41;
    if ((r1[2] >> 23u) & 1u) bits |= kCapPopcnt;
    const bool osxsave = ((r1[2] >> 27u) & 1u) != 0u;
    const bool avx     = ((r1[2] >> 28u) & 1u) != 0u;

    if (!osxsave || !avx || max_leaf < 7u) return bits;

    const uint64_t xcr0 = xgetbv_0();
    const bool os_avx    = (xcr0 & 0x6ULL) == 0x6ULL;
    const bool os_avx512 = (xcr0 & 0xE6ULL) == 0xE6ULL;
    if (!os_avx) return bits;

    uint32_t r7[4] = {};
    cpuid_ex(7u, 0u, r7);
    if ((r7[1] >> 5u) & 1u)  bits |= kCapAvx2;
    if ((r7[2] >> 8u) & 1u)  bits |= kCapGfni;
    if ((r7[2] >> 10u) & 1u) bits |= kCapVpclmul;

    const bool f512  = ((r7[1] >> 16u) & 1u) != 0u;
    const bool dq512 = ((r7[1] >> 17u) & 1u) != 0u;
    const bool bw512 = ((r7[1] >> 30u) & 1u) != 0u;
    const bool vl512 = ((r7[1] >> 31u) & 1u) != 0u;
    if (os_avx512 && f512 && dq512 && bw512 && vl512) bits |= kCapAvx512Core;
    return bits;
}

std::atomic<uint32_t> g_x86_caps{0u};

inline uint32_t get_x86_caps_bits() noexcept {
    uint32_t b = g_x86_caps.load(std::memory_order_relaxed);
    if ((b & kCapInit) == 0u) {
        b = detect_x86_caps_bits();
        g_x86_caps.store(b, std::memory_order_relaxed);
    }
    return b;
}
#endif

}  // namespace

const Wh3KernelTable* get_wh3_kernels_scalar() noexcept {
    return &kScalarTable;
}

#if !defined(WH3_COMPILED_SSSE3)
const Wh3KernelTable* get_wh3_kernels_ssse3() noexcept { return nullptr; }
#endif
#if !defined(WH3_COMPILED_AVX2)
const Wh3KernelTable* get_wh3_kernels_avx2() noexcept { return nullptr; }
#endif
#if !defined(WH3_COMPILED_AVX2_GFNI)
const Wh3KernelTable* get_wh3_kernels_avx2_gfni() noexcept { return nullptr; }
#endif
#if !defined(WH3_COMPILED_AVX512)
const Wh3KernelTable* get_wh3_kernels_avx512() noexcept { return nullptr; }
#endif
#if !defined(WH3_COMPILED_AVX512_GFNI)
const Wh3KernelTable* get_wh3_kernels_avx512_gfni() noexcept { return nullptr; }
#endif
#if !defined(WH3_COMPILED_NEON)
const Wh3KernelTable* get_wh3_kernels_neon() noexcept { return nullptr; }
#endif

const Wh3KernelTable* select_wh3_kernels(uint32_t isa_override) noexcept {
    if (isa_override == static_cast<uint32_t>(WirehairV3Isa_Scalar)) {
        return &kScalarTable;
    }
#if !defined(_M_ARM64EC) && !defined(__arm64ec__) && (defined(__x86_64__) || defined(_M_X64))
    const uint32_t caps = get_x86_caps_bits();
    constexpr uint32_t kNeedSsse3      = kCapSsse3 | kCapSse41 | kCapPclmul;
    constexpr uint32_t kNeedAvx2       = kCapAvx2 | kCapPclmul;
    constexpr uint32_t kNeedAvx2Gfni   = kCapAvx2 | kCapGfni | kCapPclmul;
    constexpr uint32_t kNeedAvx512     = kCapAvx512Core | kCapAvx2 | kCapPopcnt | kCapPclmul;
    constexpr uint32_t kNeedAvx512Gfni = kCapAvx512Core | kCapAvx2 | kCapPopcnt | kCapGfni | kCapPclmul | kCapVpclmul;
    (void)caps;
    (void)kNeedSsse3;
    (void)kNeedAvx2;
    (void)kNeedAvx2Gfni;
    (void)kNeedAvx512;
    (void)kNeedAvx512Gfni;

    if (isa_override == static_cast<uint32_t>(WirehairV3Isa_Auto)) {
#if defined(WH3_COMPILED_AVX512_GFNI)
        if ((caps & kNeedAvx512Gfni) == kNeedAvx512Gfni) return get_wh3_kernels_avx512_gfni();
#endif
#if defined(WH3_COMPILED_AVX512)
        if ((caps & kNeedAvx512) == kNeedAvx512) return get_wh3_kernels_avx512();
#endif
#if defined(WH3_COMPILED_AVX2_GFNI)
        if ((caps & kNeedAvx2Gfni) == kNeedAvx2Gfni) return get_wh3_kernels_avx2_gfni();
#endif
#if defined(WH3_COMPILED_AVX2)
        if ((caps & kNeedAvx2) == kNeedAvx2) return get_wh3_kernels_avx2();
#endif
#if defined(WH3_COMPILED_SSSE3)
        if ((caps & kNeedSsse3) == kNeedSsse3) return get_wh3_kernels_ssse3();
#endif
        return &kScalarTable;
    }

    switch (isa_override) {
        case static_cast<uint32_t>(WirehairV3Isa_SSSE3):
#if defined(WH3_COMPILED_SSSE3)
            return ((caps & kNeedSsse3) == kNeedSsse3) ? get_wh3_kernels_ssse3() : &kScalarTable;
#else
            return &kScalarTable;
#endif
        case static_cast<uint32_t>(WirehairV3Isa_AVX2):
#if defined(WH3_COMPILED_AVX2)
            return ((caps & kNeedAvx2) == kNeedAvx2) ? get_wh3_kernels_avx2() : &kScalarTable;
#else
            return &kScalarTable;
#endif
        case static_cast<uint32_t>(WirehairV3Isa_AVX2_GFNI):
#if defined(WH3_COMPILED_AVX2_GFNI)
            return ((caps & kNeedAvx2Gfni) == kNeedAvx2Gfni) ? get_wh3_kernels_avx2_gfni() : &kScalarTable;
#else
            return &kScalarTable;
#endif
        case static_cast<uint32_t>(WirehairV3Isa_AVX512):
#if defined(WH3_COMPILED_AVX512)
            return ((caps & kNeedAvx512) == kNeedAvx512) ? get_wh3_kernels_avx512() : &kScalarTable;
#else
            return &kScalarTable;
#endif
        case static_cast<uint32_t>(WirehairV3Isa_AVX512_GFNI):
#if defined(WH3_COMPILED_AVX512_GFNI)
            return ((caps & kNeedAvx512Gfni) == kNeedAvx512Gfni) ? get_wh3_kernels_avx512_gfni() : &kScalarTable;
#else
            return &kScalarTable;
#endif
        case static_cast<uint32_t>(WirehairV3Isa_NEON):
            return &kScalarTable;
        default:
            return nullptr;
    }
#elif defined(__aarch64__) || defined(_M_ARM64)
    if (isa_override == static_cast<uint32_t>(WirehairV3Isa_Auto) ||
        isa_override == static_cast<uint32_t>(WirehairV3Isa_NEON)) {
#if defined(WH3_COMPILED_NEON)
        return get_wh3_kernels_neon();
#else
        return &kScalarTable;
#endif
    }
    if (isa_override <= static_cast<uint32_t>(WirehairV3Isa_NEON)) {
        return &kScalarTable;
    }
    return nullptr;
#else
    if (isa_override <= static_cast<uint32_t>(WirehairV3Isa_NEON)) {
        return &kScalarTable;
    }
    return nullptr;
#endif
}

}  // namespace v3
}  // namespace wirehair
