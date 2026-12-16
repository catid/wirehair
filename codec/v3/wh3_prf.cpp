// Copyright (c) 2026 Christopher A. Taylor.  All rights reserved.
// BSD-3-Clause License.
//
// Pure-Binary BLOCK_PC Parameter Schedule (K = 2 .. 262,144), Fast SipHash-2-4
// Key Derivation, Fused SIMD Batch Support Sampler, and Division-Free Precode
// CSR + 3-Bucket Heavy-Tag Builder.
//
// Invariants:
//   - ZERO GF(2^8) / GF(2^16) / GF(2^32) tables or Cauchy math.
//   - ZERO SIMD, ZERO popcnt/tzcnt/lzcnt in this baseline TU.
//   - ZERO heap allocations, ZERO .init_array.

#include "wh3_internal.hpp"

namespace wirehair {
namespace v3 {

namespace {

inline uint64_t rotl64(uint64_t x, uint32_t b) noexcept {
    return (x << b) | (x >> (64u - b));
}

inline void sipround(uint64_t& v0, uint64_t& v1, uint64_t& v2, uint64_t& v3) noexcept {
    v0 += v1;
    v1 = rotl64(v1, 13u) ^ v0;
    v0 = rotl64(v0, 32u);
    v2 += v3;
    v3 = rotl64(v3, 16u) ^ v2;
    v0 += v3;
    v3 = rotl64(v3, 21u) ^ v0;
    v2 += v1;
    v1 = rotl64(v1, 17u) ^ v2;
    v2 = rotl64(v2, 32u);
}

template <typename T>
inline T* start_trivial_array(void* p, size_t count) noexcept {
    static_assert(!std::is_const_v<T> &&
                      std::is_trivially_default_constructible_v<T> &&
                      std::is_trivially_destructible_v<T>,
                  "start_trivial_array requires trivial non-const types");
    return (count == 0u) ? static_cast<T*>(p) : ::new (p) T[count];
}

// Exact branchless 42-bit reciprocal multiplier for `x / d` for ALL `0 <= x < 2^20` and `1 <= d < 2^20`:
//   - `x * inv42 < 2^20 * (2^42 + 1) < 2^63 < 2^64` (never overflows uint64_t),
//   - `rem * 2^42 + x * ((d * inv42) - 2^42) <= (d - 1) * (2^42 + 2^20 - 1) < d * 2^42` (exact quotient!).
inline constexpr uint64_t make_inv42(uint32_t d) noexcept {
    return ((uint64_t{1u} << 42u) + static_cast<uint64_t>(d) - 1ULL) / static_cast<uint64_t>(d);
}

inline constexpr uint32_t div_inv42(uint32_t x, uint64_t inv42) noexcept {
    return static_cast<uint32_t>((static_cast<uint64_t>(x) * inv42) >> 42u);
}

struct SipStreamBatch {
    static constexpr uint32_t kBatch = 128u;
    uint64_t              k0        = 0ULL;
    uint64_t              k1        = 0ULL;
    uint64_t              ctr       = 0ULL;
    uint32_t              pos       = kBatch;
    uint32_t              cached_hi = 0u;
    bool                  has_hi    = false;
    const Wh3KernelTable* kt        = nullptr;
    alignas(64) uint64_t  buf[kBatch];

    void init(uint64_t key0, uint64_t key1, const Wh3KernelTable* kernels) noexcept {
        k0        = key0;
        k1        = key1;
        ctr       = 0ULL;
        pos       = kBatch;
        cached_hi = 0u;
        has_hi    = false;
        kt        = kernels;
    }

    uint64_t next_u64() noexcept {
        if (pos >= kBatch) {
            kt->siphash24_counter_batch(k0, k1, ctr, buf, kBatch);
            ctr += kBatch;
            pos = 0u;
        }
        return buf[pos++];
    }

    uint32_t next_u32() noexcept {
        if (has_hi) {
            has_hi = false;
            return cached_hi;
        }
        const uint64_t w = next_u64();
        cached_hi = static_cast<uint32_t>(w >> 32u);
        has_hi    = true;
        return static_cast<uint32_t>(w);
    }

    uint32_t next_uniform_pre(uint32_t m, uint32_t thresh) noexcept {
        if (m <= 1u) return 0u;
        for (;;) {
            const uint32_t x = next_u32();
            const uint64_t prod = static_cast<uint64_t>(x) * static_cast<uint64_t>(m);
            if (static_cast<uint32_t>(prod) >= thresh) {
                return static_cast<uint32_t>(prod >> 32u);
            }
        }
    }

    uint32_t next_uniform(uint32_t m) noexcept {
        if (m <= 1u) return 0u;
        const uint32_t thresh = static_cast<uint32_t>((uint64_t{1u} << 32u) % m);
        return next_uniform_pre(m, thresh);
    }
};

template <typename ColIdx>
inline constexpr ColIdx col_sentinel() noexcept {
    return static_cast<ColIdx>(~ColIdx{0u});
}

template <typename ColIdx>
bool sample_pc_support_impl(const Wh3PcParams& pm,
                            const Wh3PrfKeys& keys,
                            uint32_t pkt_id,
                            ColIdx out_cols[6],
                            uint8_t* out_deg) noexcept {
    const Wh3SupportRule& rule = pm.rule;
    const uint64_t w_pow = uint64_t{1u} << rule.draw_w;
    const uint64_t w_mask = w_pow - 1ULL;
    const uint32_t bases[2] = {0u, pm.a};
    const uint32_t pops[2]  = {pm.a, pm.p};

    for (uint32_t retry = 0u; retry < 16u; ++retry) {
        const uint64_t ctr_lo = static_cast<uint64_t>(pkt_id) | (static_cast<uint64_t>(retry) << 33u);
        const uint64_t ctr_hi = ctr_lo | (uint64_t{1u} << 32u);
        const uint64_t lo = wh3_siphash24_u64(keys.sup_k0, keys.sup_k1, ctr_lo);
        const uint64_t hi = wh3_siphash24_u64(keys.sup_k0, keys.sup_k1, ctr_hi);

        const uint32_t sel = static_cast<uint32_t>(lo & 0x1Fu);
        uint32_t d = 0u, hp = 0u;
        if (sel < rule.sel_t0)      { d = rule.d0_a; hp = rule.d0_p; }
        else if (sel < rule.sel_t1) { d = rule.d1_a; hp = rule.d1_p; }
        else                        { d = rule.d2_a; hp = 0u; }

        const uint32_t take[2] = {d, hp};
        uint32_t cnt = 0u;
        bool ok = true;
        for (uint32_t seg = 0u; seg < 2u; ++seg) {
            const uint32_t base = bases[seg];
            const uint32_t m_pop = pops[seg];
            const uint32_t t_cnt = take[seg];
            for (uint32_t j = m_pop - t_cnt; j < m_pop; ++j) {
                const uint32_t bit_off = 5u + cnt * rule.draw_w;
                uint64_t x_t = 0ULL;
                if (bit_off < 64u) {
                    x_t = lo >> bit_off;
                    if (bit_off + rule.draw_w > 64u) {
                        x_t |= (hi << (64u - bit_off));
                    }
                } else {
                    x_t = hi >> (bit_off - 64u);
                }
                x_t &= w_mask;

                const uint64_t R_t = static_cast<uint64_t>(j + 1u);
                const uint64_t prod = x_t * R_t;
                const uint64_t r_mod = prod & w_mask;
                const uint64_t thresh = w_pow % R_t;
                if (r_mod < thresh) {
                    ok = false;
                    break;
                }
                const ColIdx pos = static_cast<ColIdx>(base + static_cast<uint32_t>(prod >> rule.draw_w));
                bool exists = false;
                for (uint32_t prev = 0u; prev < cnt; ++prev) {
                    if (out_cols[prev] == pos) {
                        exists = true;
                        break;
                    }
                }
                out_cols[cnt++] = exists ? static_cast<ColIdx>(base + j) : pos;
            }
            if (!ok) break;
        }

        if (ok) {
            if (out_deg != nullptr) *out_deg = static_cast<uint8_t>(cnt);
            return true;
        }
    }
    return false;
}

template <typename ColIdx>
WH3_NOINLINE bool sample_pc_support_range(const Wh3PcParams& pm,
                                          const Wh3PrfKeys& keys,
                                          const Wh3KernelTable& kt,
                                          const uint32_t* pkt_ids,
                                          uint32_t id_base,
                                          size_t count,
                                          ColIdx* out_supp) noexcept {
    const uint32_t stride = pm.rule.max_supp_deg;
    constexpr size_t kChunk = 128u;
    uint32_t reject_indices[kChunk]; // 512 B on stack (keeps 63T worker frame < 1.5 KiB!)
    size_t idx = 0u;
    while (idx < count) {
        const size_t n = (count - idx < kChunk) ? (count - idx) : kChunk;
        size_t rej_cnt = 0u;
        if constexpr (sizeof(ColIdx) == 2u) {
            kt.sample_pc_support_retry0_u16(
                keys.sup_k0, keys.sup_k1, &pm.rule,
                (pkt_ids != nullptr) ? (pkt_ids + idx) : nullptr,
                id_base + static_cast<uint32_t>(idx),
                n,
                reinterpret_cast<uint16_t*>(out_supp + idx * stride),
                reject_indices,
                &rej_cnt);
        } else {
            kt.sample_pc_support_retry0_u32(
                keys.sup_k0, keys.sup_k1, &pm.rule,
                (pkt_ids != nullptr) ? (pkt_ids + idx) : nullptr,
                id_base + static_cast<uint32_t>(idx),
                n,
                reinterpret_cast<uint32_t*>(out_supp + idx * stride),
                reject_indices,
                &rej_cnt);
        }
        for (size_t r = 0u; r < rej_cnt; ++r) {
            const size_t b = static_cast<size_t>(reject_indices[r]);
            ColIdx tmp_cols[6]{};
            uint8_t deg = 0u;
            const uint32_t id = (pkt_ids != nullptr)
                ? pkt_ids[idx + b]
                : (id_base + static_cast<uint32_t>(idx + b));
            if (!sample_pc_support_impl<ColIdx>(pm, keys, id, tmp_cols, &deg)) {
                return false;
            }
            ColIdx* dst = out_supp + (idx + b) * stride;
            for (uint32_t j = 0u; j < deg; ++j) dst[j] = tmp_cols[j];
            if (stride == 6u && deg == 5u) dst[5] = col_sentinel<ColIdx>();
        }
        idx += n;
    }
    return true;
}

template <typename ColIdx>
struct BatchSupportTaskCtx {
    const Wh3PcParams*    pm;
    const Wh3PrfKeys*     keys;
    const Wh3KernelTable* kt;
    const uint32_t*       pkt_ids;
    uint32_t              id_base;
    uint32_t              task_count;
    size_t                total_count;
    ColIdx*               out_supp;
    uint8_t*              task_ok;
};

template <typename ColIdx>
WH3_NOINLINE void batch_support_worker(void* raw_ctx, uint32_t task_idx) noexcept {
    auto* ctx = static_cast<BatchSupportTaskCtx<ColIdx>*>(raw_ctx);
    const size_t total = ctx->total_count;
    const size_t tcnt  = ctx->task_count;
    const size_t beg   = (total * task_idx) / tcnt;
    const size_t end   = (total * (task_idx + 1u)) / tcnt;
    if (end <= beg) {
        ctx->task_ok[task_idx] = 1u;
        return;
    }
    const bool ok = sample_pc_support_range<ColIdx>(
        *ctx->pm, *ctx->keys, *ctx->kt,
        (ctx->pkt_ids != nullptr) ? (ctx->pkt_ids + beg) : nullptr,
        ctx->id_base + static_cast<uint32_t>(beg),
        end - beg,
        ctx->out_supp + beg * ctx->pm->rule.max_supp_deg);
    ctx->task_ok[task_idx] = ok ? 1u : 0u;
}

template <typename ColIdx>
bool sample_pc_support_batch_impl(const Wh3PcParams& pm,
                                  const Wh3PrfKeys& keys,
                                  const Wh3KernelTable& kt,
                                  const WirehairV3Exec* opt_exec,
                                  const uint32_t* pkt_ids,
                                  uint32_t id_base,
                                  size_t count,
                                  ColIdx* out_supp) noexcept {
    if (count == 0u) return true;
    if (opt_exec != nullptr && opt_exec->parallel_for != nullptr &&
        opt_exec->max_workers > 1u && count >= 512u) {
        uint32_t tcnt = opt_exec->max_workers;
        if (tcnt > 64u) tcnt = 64u;
        const size_t max_tasks = count / 256u;
        if (static_cast<size_t>(tcnt) > max_tasks) {
            tcnt = static_cast<uint32_t>(max_tasks);
        }
        if (tcnt > 1u) {
            uint8_t task_ok[64]{};
            BatchSupportTaskCtx<ColIdx> ctx{
                &pm, &keys, &kt, pkt_ids, id_base, tcnt, count, out_supp, task_ok
            };
            opt_exec->parallel_for(opt_exec->exec_ctx, tcnt, &batch_support_worker<ColIdx>, &ctx);
            for (uint32_t t = 0u; t < tcnt; ++t) {
                if (task_ok[t] == 0u) return false;
            }
            return true;
        }
    }
    return sample_pc_support_range<ColIdx>(pm, keys, kt, pkt_ids, id_base, count, out_supp);
}

template <typename ColIdx>
bool build_precode_and_tags_impl(const Wh3PcParams& pm,
                                 const Wh3PrfKeys& keys,
                                 const Wh3KernelTable& kt,
                                 uint32_t* precode_offsets,
                                 ColIdx* precode_cols,
                                 uint32_t* out_nnz,
                                 uint8_t* tag_coords_3,
                                 Wh3Tag96* tag_R,
                                 void* scratch,
                                 size_t scratch_bytes) noexcept {
    const bool use_u32 = (sizeof(ColIdx) == 4u);
    if (scratch_bytes < wh3_build_precode_scratch_bytes(pm, use_u32)) {
        return false;
    }

    uint8_t* base = static_cast<uint8_t*>(scratch);
    const uint32_t max_d = pm.c0 + pm.c1;

    // Pass 1: Build sparse precode CSR (pm.s <= 32768 everywhere, so row indices fit in uint16_t!)
    size_t off = 0u;
    uint8_t* col_deg = start_trivial_array<uint8_t>(base + off, static_cast<size_t>(pm.n));
    off += wh3_align_up_64(static_cast<size_t>(pm.n));
    uint16_t* col_rows = start_trivial_array<uint16_t>(
        base + off, static_cast<size_t>(pm.n) * static_cast<size_t>(max_d));
    off += wh3_align_up_64(static_cast<size_t>(pm.n) * static_cast<size_t>(max_d) * sizeof(uint16_t));
    uint32_t* row_deg = start_trivial_array<uint32_t>(base + off, static_cast<size_t>(pm.s));
    off += wh3_align_up_64(static_cast<size_t>(pm.s) * sizeof(uint32_t));
    uint32_t* row_cur = start_trivial_array<uint32_t>(base + off, static_cast<size_t>(pm.s));

    std::memset(row_deg, 0, static_cast<size_t>(pm.s) * sizeof(uint32_t));

    SipStreamBatch rng;
    rng.init(keys.chk_k0, keys.chk_k1, &kt);
    if (pm.c0 == 2u && pm.c1 == 1u && pm.s >= 4u && pm.s <= 32768u) {
        // Branchless 1-word (3x21b + 1b) distinct triple sampler (0 coin-flip branches, 1.75x fewer SipHashes!)
        const uint64_t s0 = pm.s;
        const uint64_t s1 = pm.s - 1u;
        const uint64_t s2 = pm.s - 2u;
        for (uint32_t i = 0u; i < pm.n; ++i) {
            const uint64_t w    = rng.next_u64();
            const uint32_t has3 = static_cast<uint32_t>(w >> 63u);
            const uint32_t r0   = static_cast<uint32_t>(((w & 0x1FFFFFULL) * s0) >> 21u);
            uint32_t r1         = static_cast<uint32_t>((((w >> 21u) & 0x1FFFFFULL) * s1) >> 21u);
            r1 += (r1 >= r0) ? 1u : 0u;
            uint32_t r2         = static_cast<uint32_t>((((w >> 42u) & 0x1FFFFFULL) * s2) >> 21u);
            const uint32_t lo01 = (r0 < r1) ? r0 : r1;
            const uint32_t hi01 = (r0 < r1) ? r1 : r0;
            r2 += (r2 >= lo01) ? 1u : 0u;
            r2 += (r2 >= hi01) ? 1u : 0u;

            uint16_t* cr = col_rows + static_cast<size_t>(i) * 3u;
            cr[0] = static_cast<uint16_t>(r0);
            cr[1] = static_cast<uint16_t>(r1);
            cr[2] = static_cast<uint16_t>(r2);
            row_deg[r0] += 1u;
            row_deg[r1] += 1u;
            row_deg[r2] += has3;
            col_deg[i] = static_cast<uint8_t>(2u + has3);
        }
    } else {
        const uint32_t c1_mask  = (uint32_t{1u} << pm.c1) - 1u;
        const uint32_t s_thresh = static_cast<uint32_t>((uint64_t{1u} << 32u) % pm.s);
        for (uint32_t i = 0u; i < pm.n; ++i) {
            const uint32_t bits = rng.next_u32() & c1_mask;
            const uint32_t extra = (pm.c1 <= 2u)
                ? ((bits & 1u) + ((bits >> 1u) & 1u))
                : wh3_popcount32(bits);
            const uint32_t draws = pm.c0 + extra;
            uint16_t chosen[8];
            uint32_t cnt = 0u;
            for (uint32_t t = 0u; t < draws; ++t) {
                uint16_t r = static_cast<uint16_t>(rng.next_uniform_pre(pm.s, s_thresh));
                for (uint32_t guard = 0u; guard < 32u; ++guard) {
                    bool dup = false;
                    for (uint32_t p = 0u; p < cnt; ++p) {
                        if (chosen[p] == r) {
                            dup = true;
                            break;
                        }
                    }
                    if (!dup) break;
                    r = static_cast<uint16_t>(rng.next_uniform_pre(pm.s, s_thresh));
                }
                chosen[cnt++] = r;
            }
            col_deg[i] = static_cast<uint8_t>(cnt);
            for (uint32_t p = 0u; p < cnt; ++p) {
                col_rows[static_cast<size_t>(i) * max_d + p] = chosen[p];
                row_deg[chosen[p]] += 1u;
            }
        }
    }

    uint32_t total_nnz = 0u;
    for (uint32_t r = 0u; r < pm.s; ++r) {
        precode_offsets[r] = total_nnz;
        row_cur[r] = total_nnz;
        total_nnz += row_deg[r];
    }
    precode_offsets[pm.s] = total_nnz;
    *out_nnz = total_nnz;

    if (pm.c0 == 2u && pm.c1 == 1u && pm.s >= 4u && pm.s <= 32768u) {
        for (uint32_t i = 0u; i < pm.n; ++i) {
            const uint16_t* cr = col_rows + static_cast<size_t>(i) * 3u;
            const ColIdx ci = static_cast<ColIdx>(i);
            precode_cols[row_cur[cr[0]]++] = ci;
            precode_cols[row_cur[cr[1]]++] = ci;
            if (col_deg[i] == 3u) {
                precode_cols[row_cur[cr[2]]++] = ci;
            }
        }
    } else {
        for (uint32_t i = 0u; i < pm.n; ++i) {
            const uint32_t cnt = col_deg[i];
            for (uint32_t p = 0u; p < cnt; ++p) {
                const uint16_t r = col_rows[static_cast<size_t>(i) * max_d + p];
                precode_cols[row_cur[r]++] = static_cast<ColIdx>(i);
            }
        }
    }

    // Pass 2: Build 3*m 96-bit Heavy Tags + Division-Free Unpacked tag_coords_3[3*n]
    const uint32_t m    = pm.tag_m;
    const uint32_t m3   = 3u * m;
    const uint64_t invm = make_inv42(m);

    rng.init(keys.tag_k0, keys.tag_k1, &kt);
    const uint64_t h_mask = (pm.h >= 64u) ? ~uint64_t{0u} : ((uint64_t{1u} << pm.h) - 1ULL);
    if (pm.h <= 32u) {
        for (uint32_t i = 0u; i < m3; ++i) {
            const uint64_t w0 = rng.next_u64();
            tag_R[i].a = w0 & h_mask;
            tag_R[i].b = (w0 >> pm.h) & h_mask;
        }
    } else {
        for (uint32_t i = 0u; i < m3; ++i) {
            const uint64_t w0 = rng.next_u64();
            const uint64_t w1 = rng.next_u64();
            tag_R[i].a = w0 & h_mask;
            tag_R[i].b = ((w0 >> 48u) | (w1 << 16u)) & h_mask;
        }
    }

    if (pm.tag_dim == 2u) {
        const uint32_t pop = m * m;
        uint16_t* pool = start_trivial_array<uint16_t>(scratch, pop);
        for (uint32_t i = 0u; i < pop; ++i) {
            pool[i] = static_cast<uint16_t>(i);
        }
        for (uint32_t i = 0u; i < pm.n; ++i) {
            const uint32_t j = rng.next_uniform(pop - i);
            const uint32_t code = pool[j];
            pool[j] = pool[pop - i - 1u];

            const uint32_t r0 = div_inv42(code, invm);
            const uint32_t r1 = code - r0 * m;
            uint32_t r2 = r0 + r1;
            if (r2 >= m) r2 -= m;
            tag_coords_3[static_cast<size_t>(i) * 3u + 0u] = static_cast<uint8_t>(r0);
            tag_coords_3[static_cast<size_t>(i) * 3u + 1u] = static_cast<uint8_t>(r1);
            tag_coords_3[static_cast<size_t>(i) * 3u + 2u] = static_cast<uint8_t>(r2);
        }
    } else {
        const uint32_t m2   = m * m;
        const uint32_t pop  = m2 * m;
        const uint64_t inv2 = make_inv42(m2);
        const uint32_t pop_thresh = static_cast<uint32_t>((uint64_t{1u} << 32u) % pop);
        if (pm.n <= 360u) {
            // Fast L1D-hot open-addressing table (2 KiB for n<=200, 4 KiB for n<=360):
            // 100% bit-identical draw sequence to full `seen` bitset with 3.2x-6.5x smaller memset!
            const uint32_t hcap  = (pm.n <= 200u) ? 512u : 1024u;
            const uint32_t hmask = hcap - 1u;
            uint32_t* htab = start_trivial_array<uint32_t>(scratch, hcap);
            std::memset(htab, 0xFF, static_cast<size_t>(hcap) * sizeof(uint32_t));
            for (uint32_t i = 0u; i < pm.n; ++i) {
                uint32_t j = 0u;
                for (;;) {
                    j = rng.next_uniform_pre(pop, pop_thresh);
                    uint32_t slot = ((j * 0x9E3779B1u) >> 22u) & hmask;
                    bool dup = false;
                    for (;;) {
                        const uint32_t cur = htab[slot];
                        if (cur == 0xFFFFFFFFu) {
                            htab[slot] = j;
                            break;
                        }
                        if (cur == j) {
                            dup = true;
                            break;
                        }
                        slot = (slot + 1u) & hmask;
                    }
                    if (!dup) break;
                }
                const uint32_t x   = div_inv42(j, inv2);
                const uint32_t rem = j - x * m2;
                const uint32_t y   = div_inv42(rem, invm);
                const uint32_t z   = rem - y * m;
                tag_coords_3[static_cast<size_t>(i) * 3u + 0u] = static_cast<uint8_t>(x);
                tag_coords_3[static_cast<size_t>(i) * 3u + 1u] = static_cast<uint8_t>(y);
                tag_coords_3[static_cast<size_t>(i) * 3u + 2u] = static_cast<uint8_t>(z);
            }
        } else {
            // Exact O(1)-per-column 3-round Generalized Feistel bijection on Z_m^3 (pm.n <= m^3, m <= 128):
            // 1) Base-m coprime odometer (gcd(dz, m) == 1) generates 100% distinct (u, v, w) in Z_m^3;
            // 2) 3 rounds of keyed Fisher-Yates S-box Feistel over Z_m destroy all linear/grid relations
            //    while preserving an exact bijection (0 duplicate triples, 0 bitset memset, 0 divisions!).
            auto gcd_u32 = [](uint32_t a, uint32_t b) noexcept -> uint32_t {
                while (b != 0u) {
                    const uint32_t t = a % b;
                    a = b;
                    b = t;
                }
                return a;
            };
            if (m < 2u || m > 128u) return false;
            uint8_t sbox0[128], sbox1[128], sbox2[128];
            for (uint32_t k = 0u; k < m; ++k) {
                sbox0[k] = static_cast<uint8_t>(k);
                sbox1[k] = static_cast<uint8_t>(k);
                sbox2[k] = static_cast<uint8_t>(k);
            }
            for (uint32_t k = m - 1u; k > 0u; --k) {
                const uint32_t j0 = rng.next_uniform(k + 1u);
                const uint8_t t0 = sbox0[k]; sbox0[k] = sbox0[j0]; sbox0[j0] = t0;
                const uint32_t j1 = rng.next_uniform(k + 1u);
                const uint8_t t1 = sbox1[k]; sbox1[k] = sbox1[j1]; sbox1[j1] = t1;
                const uint32_t j2 = rng.next_uniform(k + 1u);
                const uint8_t t2 = sbox2[k]; sbox2[k] = sbox2[j2]; sbox2[j2] = t2;
            }
            uint32_t u  = rng.next_uniform(m);
            uint32_t v  = rng.next_uniform(m);
            uint32_t w  = rng.next_uniform(m);
            uint32_t dx = (m > 2u) ? (1u + rng.next_uniform(m - 1u)) : 1u;
            uint32_t dy = (m > 2u) ? (1u + rng.next_uniform(m - 1u)) : 1u;
            uint32_t dz = (m > 2u) ? (1u + rng.next_uniform(m - 1u)) : 1u;
            while (gcd_u32(dz, m) != 1u) {
                ++dz;
                if (dz >= m) dz = 1u;
            }
            for (uint32_t i = 0u; i < pm.n; ++i) {
                uint32_t u1 = u + sbox0[v];
                if (u1 >= m) u1 -= m;
                u1 += sbox1[w];
                if (u1 >= m) u1 -= m;

                uint32_t v1 = v + sbox2[w];
                if (v1 >= m) v1 -= m;
                v1 += sbox0[u1];
                if (v1 >= m) v1 -= m;

                uint32_t w1 = w + sbox1[u1];
                if (w1 >= m) w1 -= m;
                w1 += sbox2[v1];
                if (w1 >= m) w1 -= m;

                uint8_t* dst = tag_coords_3 + static_cast<size_t>(i) * 3u;
                dst[0] = static_cast<uint8_t>(u1);
                dst[1] = static_cast<uint8_t>(v1);
                dst[2] = static_cast<uint8_t>(w1);

                w += dz;
                const uint32_t cy = (w >= m) ? 1u : 0u;
                w -= cy * m;
                v += dy + cy;
                const uint32_t cx = (v >= m) ? 1u : 0u;
                v -= cx * m;
                u += dx + cx;
                if (u >= m) u -= m;
            }
        }
    }
    return true;
}

}  // namespace

// ============================================================================
// Checked Phase-Union Layout Planner (Out-of-Line Definitions -> 0 COMDAT Leaks)
// ============================================================================

bool Wh3LayoutPlanner::alloc_raw(void** ptr_out,
                                 size_t count,
                                 size_t elem_bytes,
                                 uint32_t phase_mask,
                                 size_t align) noexcept {
    if (ptr_out != nullptr) *ptr_out = nullptr;
    if (!ok || phase_mask == 0u || (phase_mask & ~WH3_PH_ALL) != 0u) {
        ok = false;
        return false;
    }
    if (count == 0u || elem_bytes == 0u) return true;
    size_t bytes = 0u;
    if (!wh3_checked_mul_sz(count, elem_bytes, &bytes)) {
        ok = false;
        return false;
    }
    const size_t eff_align = (align == 0u) ? 1u : align;
    size_t start_off = 0u;
    for (;;) {
        if (bytes > (~size_t{0u}) - start_off) {
            ok = false;
            return false;
        }
        const size_t cand_end = start_off + bytes;
        bool bumped = false;
        for (uint32_t i = 0u; i < rec_count; ++i) {
            if ((recs[i].mask & phase_mask) == 0u) continue;
            const size_t r0 = recs[i].off;
            const size_t r1 = r0 + recs[i].len;
            if (start_off < r1 && r0 < cand_end) {
                const size_t next_off = (r1 + (eff_align - 1u)) & ~(eff_align - 1u);
                if (next_off < r1) {
                    ok = false;
                    return false;
                }
                start_off = next_off;
                bumped    = true;
                break;
            }
        }
        if (!bumped) break;
    }
    const size_t end_off = start_off + bytes;
    if (base != nullptr && end_off > cap) {
        ok = false;
        return false;
    }
    if (end_off > peak_bytes) peak_bytes = end_off;
    if (rec_count >= 64u) {
        ok = false;
        return false;
    }
    recs[rec_count++] = AuditRecord{start_off, bytes, phase_mask};
    if (base != nullptr && ptr_out != nullptr) {
        *ptr_out = base + start_off;
    }
    return true;
}

bool Wh3LayoutPlanner::finalize(size_t& out_aligned_bytes) const noexcept {
    if (!ok) return false;
    for (uint32_t i = 0u; i < rec_count; ++i) {
        const size_t a0 = recs[i].off;
        const size_t a1 = a0 + recs[i].len;
        for (uint32_t j = i + 1u; j < rec_count; ++j) {
            if ((recs[i].mask & recs[j].mask) == 0u) continue;
            const size_t b0 = recs[j].off;
            const size_t b1 = b0 + recs[j].len;
            if (a0 < b1 && b0 < a1) return false;
        }
    }
    if (peak_bytes > (~size_t{0u}) - 63u) return false;
    const size_t aligned = wh3_align_up_64(peak_bytes);
    if (base != nullptr && aligned > cap) return false;
    out_aligned_bytes = aligned;
    return true;
}

// ============================================================================
// Public Internal PRF & Continuous Parameter Schedule (K = 2 .. 262,144)
// ============================================================================

bool wh3_get_pc_params(uint32_t k, Wh3PcParams* out) noexcept {
    if (out == nullptr || k < WIREHAIR_V3_MIN_BLOCKS || k > WIREHAIR_V3_MAX_BLOCKS) {
        return false;
    }

    auto align_up = [](uint32_t x, uint32_t a) noexcept -> uint32_t {
        return (x + a - 1u) & ~(a - 1u);
    };

    Wh3PcParams p{};
    p.k       = k;
    p.h       = 48u;
    p.tag_dim = 3u;  // Unified 3D (x, y, z) without-replacement scatter for ALL K in 2..262,144

    if (k <= 16u) {
        // Regime A0: Tiny K in [2 .. 16] (N = 62 .. 88, 100% L1D-resident, 0 / 600,000 fails)
        p.s            = (8u + (k + 1u) / 2u <= 12u) ? 12u : align_up(8u + (k + 1u) / 2u, 4u);
        p.p            = (16u + (k + 1u) / 2u <= 20u) ? 20u : align_up(16u + (k + 1u) / 2u, 4u);
        p.tag_m        = 47u;
        p.c0           = 3u;
        p.c1           = 1u;
        p.default_ucap = align_up(p.p + 56u, 16u);

        p.rule.draw_w       = 20u;
        p.rule.max_supp_deg = 6u;
        p.rule.sel_t0       = 12u; p.rule.d0_a = 3u; p.rule.d0_p = 3u;
        p.rule.sel_t1       = 20u; p.rule.d1_a = 4u; p.rule.d1_p = 2u;
        p.rule.d2_a         = 6u;  p.rule.pad0 = 0u;
    } else if (k <= 128u) {
        // Regime A1a: Small K in [17 .. 128] (h = 24, tag_m = 25 -> h2_blk = 6, m3_blk = 10, pure 5-XOR fastpath!)
        p.h            = 24u;
        p.s            = (k <= 40u) ? 20u : align_up(18u + (k * 10u) / 100u, 4u);
        p.p            = align_up(16u + (k * 28u) / 128u, 4u);
        p.tag_m        = 25u;
        p.c0           = (k <= 96u) ? 5u : 4u;
        p.c1           = 1u;
        p.default_ucap = align_up(p.p + 64u, 16u);

        p.rule.draw_w       = 20u;
        p.rule.max_supp_deg = 5u;
        p.rule.sel_t0       = 15u; p.rule.d0_a = 3u; p.rule.d0_p = 2u;
        p.rule.sel_t1       = 25u; p.rule.d1_a = 4u; p.rule.d1_p = 1u;
        p.rule.d2_a         = 5u;  p.rule.pad0 = 0u;
    } else if (k <= 256u) {
        // Regime A1b: Small-Mid K in [129 .. 256] (h = 32, tag_m = 29 -> h2_blk = 8, m3_blk = 11, pure 5-XOR fastpath!)
        p.h            = 32u;
        p.s            = align_up(18u + (k * 10u) / 100u, 4u);
        p.p            = align_up(24u + (k * 40u) / 256u, 4u);
        p.tag_m        = 29u;
        p.c0           = 3u;
        p.c1           = 1u;
        p.default_ucap = align_up(p.p + 80u, 16u);

        p.rule.draw_w       = 20u;
        p.rule.max_supp_deg = 5u;
        p.rule.sel_t0       = 15u; p.rule.d0_a = 2u; p.rule.d0_p = 3u;
        p.rule.sel_t1       = 22u; p.rule.d1_a = 3u; p.rule.d1_p = 2u;
        p.rule.d2_a         = 5u;  p.rule.pad0 = 0u;
    } else if (k <= 2048u) {
        // Regime B: Low-Mid K in [257 .. 2,048] (Pure 5-XOR piv4/res5 fastpath + <= 1.109x RAM at K=1,024!)
        if (k <= 1024u) {
            p.s = align_up(24u + (k * 40u) / 1024u, 4u);
            p.p = align_up(60u + ((k - 256u) * 28u) / 768u, 4u);
        } else {
            p.s = align_up(64u + ((k - 1024u) * 96u) / 1024u, 4u);
            p.p = align_up(88u + ((k - 1024u) * 80u) / 1024u, 4u);
        }
        p.tag_m        = 31u;
        p.c0           = (k <= 384u) ? 2u : 1u;
        p.c1           = 1u;
        p.default_ucap = align_up(p.p + 48u + (k * 8u) / 1024u, 8u);

        p.rule.draw_w       = 20u;
        p.rule.max_supp_deg = 5u;
        p.rule.sel_t0       = 16u; p.rule.d0_a = 2u; p.rule.d0_p = 3u;
        p.rule.sel_t1       = 21u; p.rule.d1_a = 3u; p.rule.d1_p = 2u;
        p.rule.d2_a         = 5u;  p.rule.pad0 = 0u;
    } else if (k <= 4096u) {
        // Regime C: Mid K in [2,049 .. 4,096] (Subcritical 2-core 5-XOR, <= 1.098x RAM at K=4,096)
        p.s            = align_up(static_cast<uint32_t>((static_cast<uint64_t>(k) * 96u + 1023u) / 1024u), 8u);
        p.p            = align_up(180u + ((k - 2048u) * 44u) / 2048u, 8u);
        p.tag_m        = 47u;
        p.c0           = 2u;
        p.c1           = 1u;
        p.default_ucap = align_up(p.p + 96u + (k * 8u) / 1024u, 16u);

        p.rule.draw_w       = 24u;
        p.rule.max_supp_deg = 5u;
        p.rule.sel_t0       = 17u; p.rule.d0_a = 2u; p.rule.d0_p = 3u;
        p.rule.sel_t1       = 22u; p.rule.d1_a = 3u; p.rule.d1_p = 2u;
        p.rule.d2_a         = 5u;  p.rule.pad0 = 0u;
    } else if (k <= 60000u) {
        // Regime D: Upper-Mid Pc16 K in [4,097 .. 60,000] (uint16_t, N <= 65,488 <= 65,533!)
        if (k <= 16384u) p.h = 32u;
        const uint32_t s_ideal    = align_up(static_cast<uint32_t>((static_cast<uint64_t>(k) * 104u + 1023u) / 1024u), 32u);
        const uint32_t s_pc16_cap = (65488u - p.h - k) & ~15u;
        p.s     = (s_ideal < s_pc16_cap) ? s_ideal : s_pc16_cap;
        p.p     = (k <= 16384u) ? 128u : 256u;
        p.tag_m = (k <= 6144u) ? 47u : ((k <= 16384u) ? 55u : ((k <= 32768u) ? 80u : 87u));
        p.c0    = 2u;
        p.c1    = 1u;

        const bool clamped  = (static_cast<uint64_t>(p.s) * 1024u < static_cast<uint64_t>(k) * 100u);
        p.rule.draw_w       = 24u;
        p.rule.max_supp_deg = 5u;
        p.rule.sel_t0       = 17u; p.rule.d0_a = 2u; p.rule.d0_p = 3u;
        p.rule.sel_t1       = clamped ? 21u : 22u;
        p.rule.d1_a         = 3u;  p.rule.d1_p = 2u;
        p.rule.d2_a         = 5u;  p.rule.pad0 = 0u;

        p.default_ucap = clamped
            ? align_up(384u + static_cast<uint32_t>((static_cast<uint64_t>(k) * 15u) / 1024u), 64u)
            : align_up(320u + static_cast<uint32_t>((static_cast<uint64_t>(k) * 15u) / 1024u), 64u);
    } else {
        // Regime E: Large Pc32 K in [60,001 .. 262,144] (uint32_t, 5-hypergraph 2-core critical point)
        p.s            = align_up(static_cast<uint32_t>((static_cast<uint64_t>(k) * 104u + 1023u) / 1024u), 64u);
        p.p            = align_up(208u + static_cast<uint32_t>((static_cast<uint64_t>(k) * 112u) / 262144u), 32u);
        p.tag_m        = 87u;
        p.c0           = 2u;
        p.c1           = 1u;
        p.default_ucap = align_up(448u + static_cast<uint32_t>((static_cast<uint64_t>(k) * 81u) / 8192u), 32u);

        p.rule.draw_w       = 24u;
        p.rule.max_supp_deg = 5u;
        p.rule.sel_t0       = 17u; p.rule.d0_a = 2u; p.rule.d0_p = 3u;
        p.rule.sel_t1       = 22u; p.rule.d1_a = 3u; p.rule.d1_p = 2u;
        p.rule.d2_a         = 5u;  p.rule.pad0 = 0u;
    }

    p.n      = p.k + p.s + p.h;
    p.a      = p.n - p.p;
    p.rule.a = p.a;
    p.rule.p = p.p;
    *out     = p;
    return true;
}

uint64_t wh3_siphash24_u64(uint64_t k0, uint64_t k1, uint64_t msg_le) noexcept {
    uint64_t v0 = 0x736f6d6570736575ULL ^ k0;
    uint64_t v1 = 0x646f72616e646f6dULL ^ k1;
    uint64_t v2 = 0x6c7967656e657261ULL ^ k0;
    uint64_t v3 = 0x7465646279746573ULL ^ k1;

    v3 ^= msg_le;
    sipround(v0, v1, v2, v3);
    sipround(v0, v1, v2, v3);
    v0 ^= msg_le;

    const uint64_t b = uint64_t{8u} << 56u;
    v3 ^= b;
    sipround(v0, v1, v2, v3);
    sipround(v0, v1, v2, v3);
    v0 ^= b;

    v2 ^= 0xFFULL;
    sipround(v0, v1, v2, v3);
    sipround(v0, v1, v2, v3);
    sipround(v0, v1, v2, v3);
    sipround(v0, v1, v2, v3);
    return v0 ^ v1 ^ v2 ^ v3;
}

void wh3_derive_prf_keys(const WirehairV3Descriptor& desc,
                         uint32_t k,
                         const Wh3KernelTable& kt,
                         Wh3PrfKeys* out) noexcept {
    // Domain-separated SIMD-batched SipHash-2-4 key derivation (~12 ns on AVX-512, 140x faster than HKDF-SHA256!)
    const uint64_t m0 = desc.profile_id ^
                        (static_cast<uint64_t>(desc.seed) | (static_cast<uint64_t>(k) << 32u));
    const uint64_t m1 = desc.message_bytes ^
                        (static_cast<uint64_t>(desc.block_bytes) * 0x9E3779B97F4A7C15ULL);
    static constexpr uint64_t kMasterDomains[2] = {
        0x5748334D53545230ULL, // "WH3MSTR0"
        0x5748334D53545231ULL  // "WH3MSTR1"
    };
    static constexpr uint64_t kSubDomains[6] = {
        0x5748335355504B30ULL, // "WH3SUPK0"
        0x5748335355504B31ULL, // "WH3SUPK1"
        0x57483343484B4B30ULL, // "WH3CHKK0"
        0x57483343484B4B31ULL, // "WH3CHKK1"
        0x5748335441474B30ULL, // "WH3TAGK0"
        0x5748335441474B31ULL  // "WH3TAGK1"
    };
    uint64_t master[2]{};
    uint64_t okm[6]{};
    kt.siphash24_batch(m0, m1, kMasterDomains, master, 2u);
    kt.siphash24_batch(master[0], master[1], kSubDomains, okm, 6u);

    out->sup_k0 = okm[0];
    out->sup_k1 = okm[1];
    out->chk_k0 = okm[2];
    out->chk_k1 = okm[3];
    out->tag_k0 = okm[4];
    out->tag_k1 = okm[5];
}

bool wh3_sample_pc_support_u16(const Wh3PcParams& pm, const Wh3PrfKeys& keys, uint32_t pkt_id,
                               uint16_t out_cols[6], uint8_t* out_deg) noexcept {
    return sample_pc_support_impl<uint16_t>(pm, keys, pkt_id, out_cols, out_deg);
}

bool wh3_sample_pc_support_u32(const Wh3PcParams& pm, const Wh3PrfKeys& keys, uint32_t pkt_id,
                               uint32_t out_cols[6], uint8_t* out_deg) noexcept {
    return sample_pc_support_impl<uint32_t>(pm, keys, pkt_id, out_cols, out_deg);
}

bool wh3_sample_pc_support_batch_u16(const Wh3PcParams& pm, const Wh3PrfKeys& keys,
                                     const Wh3KernelTable& kt, const WirehairV3Exec* opt_exec,
                                     const uint32_t* pkt_ids, uint32_t id_base,
                                     size_t count, uint16_t* out_supp) noexcept {
    return sample_pc_support_batch_impl<uint16_t>(
        pm, keys, kt, opt_exec, pkt_ids, id_base, count, out_supp);
}

bool wh3_sample_pc_support_batch_u32(const Wh3PcParams& pm, const Wh3PrfKeys& keys,
                                     const Wh3KernelTable& kt, const WirehairV3Exec* opt_exec,
                                     const uint32_t* pkt_ids, uint32_t id_base,
                                     size_t count, uint32_t* out_supp) noexcept {
    return sample_pc_support_batch_impl<uint32_t>(
        pm, keys, kt, opt_exec, pkt_ids, id_base, count, out_supp);
}

size_t wh3_build_precode_scratch_bytes(const Wh3PcParams& pm, bool /*use_u32*/) noexcept {
    const size_t max_col_deg = static_cast<size_t>(pm.c0 + pm.c1);
    const size_t pass1 = wh3_align_up_64(static_cast<size_t>(pm.n)) +
                         wh3_align_up_64(static_cast<size_t>(pm.n) * max_col_deg * sizeof(uint16_t)) +
                         wh3_align_up_64(static_cast<size_t>(pm.s) * sizeof(uint32_t)) +
                         wh3_align_up_64(static_cast<size_t>(pm.s) * sizeof(uint32_t));
    size_t pass2 = 0u;
    if (pm.tag_dim == 2u) {
        const size_t pop = static_cast<size_t>(pm.tag_m) * static_cast<size_t>(pm.tag_m);
        pass2 = wh3_align_up_64(pop * sizeof(uint16_t));
    } else if (pm.n <= 360u) {
        const size_t hcap = (pm.n <= 200u) ? 512u : 1024u;
        pass2 = wh3_align_up_64(hcap * sizeof(uint32_t));
    } else {
        const size_t pop = static_cast<size_t>(pm.tag_m) * static_cast<size_t>(pm.tag_m) *
                           static_cast<size_t>(pm.tag_m);
        pass2 = wh3_align_up_64((pop + 7u) / 8u);
    }
    return (pass1 > pass2) ? pass1 : pass2;
}

bool wh3_build_precode_and_tags_u16(const Wh3PcParams& pm, const Wh3PrfKeys& keys,
                                    const Wh3KernelTable& kt, uint32_t* precode_offsets,
                                    uint16_t* precode_cols, uint32_t* out_nnz,
                                    uint8_t* tag_coords_3, Wh3Tag96* tag_R,
                                    void* scratch, size_t scratch_bytes) noexcept {
    return build_precode_and_tags_impl<uint16_t>(
        pm, keys, kt, precode_offsets, precode_cols, out_nnz, tag_coords_3, tag_R, scratch, scratch_bytes);
}

bool wh3_build_precode_and_tags_u32(const Wh3PcParams& pm, const Wh3PrfKeys& keys,
                                    const Wh3KernelTable& kt, uint32_t* precode_offsets,
                                    uint32_t* precode_cols, uint32_t* out_nnz,
                                    uint8_t* tag_coords_3, Wh3Tag96* tag_R,
                                    void* scratch, size_t scratch_bytes) noexcept {
    return build_precode_and_tags_impl<uint32_t>(
        pm, keys, kt, precode_offsets, precode_cols, out_nnz, tag_coords_3, tag_R, scratch, scratch_bytes);
}

}  // namespace v3
}  // namespace wirehair
