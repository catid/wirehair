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
#include "wh3k002_seed_table.hpp"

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
    uint32_t              pos       = 0u;
    uint32_t              fill      = 0u;
    uint32_t              rem_hint  = ~0u;
    uint32_t              cached_hi = 0u;
    bool                  has_hi    = false;
    const Wh3KernelTable* kt        = nullptr;
    alignas(64) uint64_t  buf[kBatch];

    void init(uint64_t key0, uint64_t key1, const Wh3KernelTable* kernels, uint32_t words_hint = ~0u) noexcept {
        k0        = key0;
        k1        = key1;
        ctr       = 0ULL;
        pos       = 0u;
        fill      = 0u;
        rem_hint  = words_hint;
        cached_hi = 0u;
        has_hi    = false;
        kt        = kernels;
    }

    uint64_t next_u64() noexcept {
        if (pos >= fill) {
            uint32_t batch = kBatch;
            if (rem_hint < kBatch) {
                batch = (rem_hint <= 16u) ? 16u : ((rem_hint + 15u) & ~15u);
                if (batch > kBatch) batch = kBatch;
            }
            kt->siphash24_counter_batch(k0, k1, ctr, buf, batch);
            ctr  += batch;
            fill  = batch;
            pos   = 0u;
            if (rem_hint != ~0u) {
                rem_hint = (rem_hint > batch) ? (rem_hint - batch) : 16u;
            }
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

// Preserves attempt-0 degree class `fixed_sel` across all retries (BUG-07), and skips
// attempt-0 `ctr_hi` + Floyd loop when `start_retry == 1u` after SIMD retry-0 rejection (S2-OPT-02).
template <typename ColIdx>
bool sample_pc_support_impl(const Wh3PcParams& pm,
                            const Wh3PrfKeys& keys,
                            uint32_t pkt_id,
                            ColIdx out_cols[6],
                            uint8_t* out_deg,
                            uint32_t start_retry = 0u) noexcept {
    const Wh3SupportRule& rule = pm.rule;
    if (rule.draw_w == 0u || rule.draw_w > 24u || rule.max_supp_deg == 0u || rule.max_supp_deg > 6u ||
        5u + rule.max_supp_deg * rule.draw_w > 128u) {
        return false;
    }
    const uint32_t w_pow32 = 1u << rule.draw_w;
    const uint64_t w_mask  = static_cast<uint64_t>(w_pow32) - 1ULL;
    const uint32_t bases[2] = {0u, pm.a};
    const uint32_t pops[2]  = {pm.a, pm.p};

    const uint64_t lo_0 = wh3_siphash24_u64(keys.sup_k0, keys.sup_k1, static_cast<uint64_t>(pkt_id));
    const uint32_t fixed_sel = static_cast<uint32_t>(lo_0 & 0x1Fu);
    uint32_t d = 0u, hp = 0u;
    if (fixed_sel < rule.sel_t0)      { d = rule.d0_a; hp = rule.d0_p; }
    else if (fixed_sel < rule.sel_t1) { d = rule.d1_a; hp = rule.d1_p; }
    else                              { d = rule.d2_a; hp = 0u; }
    if (d > pm.a || hp > pm.p || d + hp > rule.max_supp_deg) {
        return false;
    }
    const uint32_t take[2] = {d, hp};

    // P2-OPT-13: Precompute 32-bit rejection thresholds once across retries, and restrict Floyd
    // duplicate scan strictly to the current disjoint segment (`[0..a)` vs `[a..a+p)`).
    uint32_t pre_thresh[6];
    {
        uint32_t ti = 0u;
        for (uint32_t seg = 0u; seg < 2u; ++seg) {
            const uint32_t m_pop = pops[seg];
            const uint32_t t_cnt = take[seg];
            for (uint32_t j = m_pop - t_cnt; j < m_pop; ++j) {
                pre_thresh[ti++] = w_pow32 % (j + 1u);
            }
        }
    }

    for (uint32_t retry = start_retry; retry < 16u; ++retry) {
        const uint64_t ctr_lo = static_cast<uint64_t>(pkt_id) | (static_cast<uint64_t>(retry) << 33u);
        const uint64_t ctr_hi = ctr_lo | (uint64_t{1u} << 32u);
        const uint64_t lo = (retry == 0u) ? lo_0 : wh3_siphash24_u64(keys.sup_k0, keys.sup_k1, ctr_lo);
        const uint64_t hi = wh3_siphash24_u64(keys.sup_k0, keys.sup_k1, ctr_hi);

        uint32_t cnt = 0u;
        bool ok = true;
        for (uint32_t seg = 0u; seg < 2u; ++seg) {
            const uint32_t base      = bases[seg];
            const uint32_t m_pop     = pops[seg];
            const uint32_t t_cnt     = take[seg];
            const uint32_t seg_start = cnt;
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

                const uint64_t R_t    = static_cast<uint64_t>(j + 1u);
                const uint64_t prod   = x_t * R_t;
                const uint32_t r_mod  = static_cast<uint32_t>(prod & w_mask);
                if (r_mod < pre_thresh[cnt]) {
                    ok = false;
                    break;
                }
                const ColIdx pos = static_cast<ColIdx>(base + static_cast<uint32_t>(prod >> rule.draw_w));
                bool exists = false;
                for (uint32_t prev = seg_start; prev < cnt; ++prev) {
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
            // P2A-P2-05: Canonicalize unused stride-6 tail slots with sentinel matching batched sampler.
            for (uint32_t pad = cnt; pad < 6u; ++pad) {
                out_cols[pad] = col_sentinel<ColIdx>();
            }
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
            if (!sample_pc_support_impl<ColIdx>(pm, keys, id, tmp_cols, &deg, 1u)) {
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
    // P2A-P2-06: Overflow-free range partition on both LP64 and ILP32.
    const size_t q_div = total / tcnt;
    const size_t r_mod = total % tcnt;
    const size_t beg   = q_div * task_idx + (r_mod * task_idx) / tcnt;
    const size_t end   = q_div * (task_idx + 1u) + (r_mod * (task_idx + 1u)) / tcnt;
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
        uint32_t tcnt = static_cast<uint32_t>(opt_exec->max_workers);
        const uint32_t ccd_tcap = (pm.k <= 4096u) ? 8u : 16u;
        if (tcnt > ccd_tcap) tcnt = ccd_tcap;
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

// ============================================================================
// Parallel Precode + 3-Round Feistel Worker Context (OPT-06d, n >= 16,384)
// ============================================================================

template <typename ColIdx>
struct ParallelPrfCtx {
    const Wh3PcParams*    pm;
    const Wh3PrfKeys*     keys;
    const Wh3KernelTable* kt;
    uint16_t*             col_rows;
    uint8_t*              hist_base;
    size_t                hist_stride;
    ColIdx*               precode_cols;
    uint8_t*              tag_coords_3;
    const uint8_t*        sbox0;
    const uint8_t*        sbox1;
    const uint8_t*        sbox2;
    uint32_t              c0_state;
    uint32_t              delta_state;
    uint32_t              dx;
    uint32_t              dy;
    uint32_t              dz;
    uint32_t              chunk_cols;
    uint32_t              num_tasks;
};

template <typename ColIdx>
WH3_NOINLINE void parallel_prf_pass1_worker(void* raw_ctx, uint32_t task_idx) noexcept {
    auto* ctx = static_cast<ParallelPrfCtx<ColIdx>*>(raw_ctx);
    const Wh3PcParams& pm = *ctx->pm;
    const uint32_t i_beg = task_idx * ctx->chunk_cols;
    if (i_beg >= pm.n) {
        uint32_t* hist = start_trivial_array<uint32_t>(
            ctx->hist_base + static_cast<size_t>(task_idx) * ctx->hist_stride, pm.s);
        std::memset(hist, 0, static_cast<size_t>(pm.s) * sizeof(uint32_t));
        return;
    }
    const uint32_t i_end = (i_beg + ctx->chunk_cols < pm.n) ? (i_beg + ctx->chunk_cols) : pm.n;

    uint32_t* hist = start_trivial_array<uint32_t>(
        ctx->hist_base + static_cast<size_t>(task_idx) * ctx->hist_stride, pm.s);
    std::memset(hist, 0, static_cast<size_t>(pm.s) * sizeof(uint32_t));

    // 1a. Counter-partitioned SipHash-2-4 precode row triples (bit-identical to 1T!)
    alignas(64) uint64_t sip_buf[128];
    const bool bias_225 = (pm.k >= 769u && pm.k <= 2048u);
    const uint64_t s0 = pm.s;
    const uint64_t s1 = pm.s - 1u;
    const uint64_t s2 = pm.s - 2u;
    for (uint32_t base_i = i_beg; base_i < i_end; base_i += 128u) {
        const uint32_t batch = (i_end - base_i < 128u) ? (i_end - base_i) : 128u;
        ctx->kt->siphash24_counter_batch(ctx->keys->chk_k0, ctx->keys->chk_k1, base_i, sip_buf, batch);
        for (uint32_t b = 0u; b < batch; ++b) {
            const uint32_t i    = base_i + b;
            const uint64_t w    = sip_buf[b];
            const uint32_t has3 = bias_225
                ? static_cast<uint32_t>((w >> 62u) == 3ULL)
                : static_cast<uint32_t>(w >> 63u);
            const uint32_t r0   = bias_225
                ? static_cast<uint32_t>(((w & 0xFFFFFULL) * s0) >> 20u)
                : static_cast<uint32_t>(((w & 0x1FFFFFULL) * s0) >> 21u);
            uint32_t r1         = bias_225
                ? static_cast<uint32_t>((((w >> 20u) & 0x1FFFFFULL) * s1) >> 21u)
                : static_cast<uint32_t>((((w >> 21u) & 0x1FFFFFULL) * s1) >> 21u);
            r1 += (r1 >= r0) ? 1u : 0u;
            uint32_t r2         = bias_225
                ? static_cast<uint32_t>((((w >> 41u) & 0x1FFFFFULL) * s2) >> 21u)
                : static_cast<uint32_t>((((w >> 42u) & 0x1FFFFFULL) * s2) >> 21u);
            const uint32_t lo01 = (r0 < r1) ? r0 : r1;
            const uint32_t hi01 = (r0 < r1) ? r1 : r0;
            r2 += (r2 >= lo01) ? 1u : 0u;
            r2 += (r2 >= hi01) ? 1u : 0u;

            uint16_t* cr = ctx->col_rows + static_cast<size_t>(i) * 3u;
            cr[0] = static_cast<uint16_t>(r0);
            cr[1] = static_cast<uint16_t>(r1);
            cr[2] = has3 ? static_cast<uint16_t>(r2) : 0xFFFFu;
            hist[r0] += 1u;
            hist[r1] += 1u;
            if (has3 != 0u) hist[r2] += 1u;
        }
    }

    // 1b. Closed-form odometer jump `C_beg = (C_0 + i_beg * Delta) mod m^3` + 3-round Feistel tags
    const uint32_t m   = pm.tag_m;
    const uint32_t m2  = m * m;
    const uint32_t pop = m2 * m;
    const uint32_t c_beg = static_cast<uint32_t>(
        (static_cast<uint64_t>(ctx->c0_state) +
         static_cast<uint64_t>(i_beg) * static_cast<uint64_t>(ctx->delta_state)) %
        static_cast<uint64_t>(pop));
    uint32_t u = c_beg / m2;
    const uint32_t rem0 = c_beg - u * m2;
    uint32_t v = rem0 / m;
    uint32_t w = rem0 - v * m;
    const uint32_t dx = ctx->dx;
    const uint32_t dy = ctx->dy;
    const uint32_t dz = ctx->dz;
    const uint8_t* sb0 = ctx->sbox0;
    const uint8_t* sb1 = ctx->sbox1;
    const uint8_t* sb2 = ctx->sbox2;

    for (uint32_t i = i_beg; i < i_end; ++i) {
        uint32_t u1 = u + sb0[v];
        if (u1 >= m) u1 -= m;
        u1 += sb1[w];
        if (u1 >= m) u1 -= m;

        uint32_t v1 = v + sb2[w];
        if (v1 >= m) v1 -= m;
        v1 += sb0[u1];
        if (v1 >= m) v1 -= m;

        uint32_t w1 = w + sb1[u1];
        if (w1 >= m) w1 -= m;
        w1 += sb2[v1];
        if (w1 >= m) w1 -= m;

        uint8_t* dst = ctx->tag_coords_3 + static_cast<size_t>(i) * 3u;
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

template <typename ColIdx>
WH3_NOINLINE void parallel_prf_scatter_worker(void* raw_ctx, uint32_t task_idx) noexcept {
    auto* ctx = static_cast<ParallelPrfCtx<ColIdx>*>(raw_ctx);
    const Wh3PcParams& pm = *ctx->pm;
    const uint32_t i_beg = task_idx * ctx->chunk_cols;
    if (i_beg >= pm.n) return;
    const uint32_t i_end = (i_beg + ctx->chunk_cols < pm.n) ? (i_beg + ctx->chunk_cols) : pm.n;

    uint32_t* cur = reinterpret_cast<uint32_t*>(
        ctx->hist_base + static_cast<size_t>(task_idx) * ctx->hist_stride);
    ColIdx* precode_cols = ctx->precode_cols;
    for (uint32_t i = i_beg; i < i_end; ++i) {
        const uint16_t* cr = ctx->col_rows + static_cast<size_t>(i) * 3u;
        const ColIdx ci = static_cast<ColIdx>(i);
        precode_cols[cur[cr[0]]++] = ci;
        precode_cols[cur[cr[1]]++] = ci;
        if (cr[2] != 0xFFFFu) {
            precode_cols[cur[cr[2]]++] = ci;
        }
    }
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
                                 size_t scratch_bytes,
                                 const WirehairV3Exec* opt_exec) noexcept {
    const bool use_u32 = (sizeof(ColIdx) == 4u);
    if (scratch_bytes < wh3_build_precode_scratch_bytes(pm, use_u32)) {
        return false;
    }

    uint8_t* base = static_cast<uint8_t*>(scratch);
    const uint32_t max_d = pm.c0 + pm.c1;
    const uint32_t m     = pm.tag_m;
    const uint32_t m3    = 3u * m;

    // Fast parallel path for large-K regimes (n >= 16,384, c0 == 2, c1 == 1, Feistel tags):
    const size_t col_rows_b  = wh3_align_up_64(static_cast<size_t>(pm.n) * static_cast<size_t>(max_d) * sizeof(uint16_t));
    const size_t hist_stride = wh3_align_up_64(static_cast<size_t>(pm.s) * sizeof(uint32_t));
    if (opt_exec != nullptr && opt_exec->parallel_for != nullptr && opt_exec->max_workers > 1u &&
        pm.n >= 16384u && pm.c0 == 2u && pm.c1 == 1u && pm.s >= 4u && pm.s <= 32768u &&
        pm.tag_dim == 3u && m >= 2u && m <= 128u && scratch_bytes >= col_rows_b + 2u * hist_stride) {
        const size_t max_hist_tasks = (scratch_bytes - col_rows_b) / hist_stride;
        uint32_t tcnt = (opt_exec->max_workers < 8u) ? opt_exec->max_workers : 8u;
        if (static_cast<size_t>(tcnt) > max_hist_tasks) {
            tcnt = static_cast<uint32_t>(max_hist_tasks);
        }
        const uint32_t max_col_tasks = pm.n / 2048u;
        if (tcnt > max_col_tasks) tcnt = max_col_tasks;
        if (tcnt >= 2u) {
            SipStreamBatch tag_rng;
            const uint32_t par_tag_hint = ((pm.h <= 32u) ? m3 : (2u * m3)) + (m3 + 4u) / 2u + 8u;
            tag_rng.init(keys.tag_k0, keys.tag_k1, &kt, par_tag_hint);
            const uint64_t h_mask = (pm.h >= 64u) ? ~uint64_t{0u} : ((uint64_t{1u} << pm.h) - 1ULL);
            if (pm.h <= 32u) {
                for (uint32_t i = 0u; i < m3; ++i) {
                    const uint64_t w0 = tag_rng.next_u64();
                    tag_R[i].a = w0 & h_mask;
                    tag_R[i].b = (w0 >> pm.h) & h_mask;
                }
            } else {
                for (uint32_t i = 0u; i < m3; ++i) {
                    const uint64_t w0 = tag_rng.next_u64();
                    const uint64_t w1 = tag_rng.next_u64();
                    tag_R[i].a = w0 & h_mask;
                    tag_R[i].b = ((w0 >> 48u) | (w1 << 16u)) & h_mask;
                }
            }

            auto gcd_u32 = [](uint32_t a, uint32_t b) noexcept -> uint32_t {
                while (b != 0u) {
                    const uint32_t t = a % b;
                    a = b;
                    b = t;
                }
                return a;
            };
            uint8_t sbox0[128], sbox1[128], sbox2[128];
            for (uint32_t k = 0u; k < m; ++k) {
                sbox0[k] = static_cast<uint8_t>(k);
                sbox1[k] = static_cast<uint8_t>(k);
                sbox2[k] = static_cast<uint8_t>(k);
            }
            for (uint32_t k = m - 1u; k > 0u; --k) {
                const uint32_t j0 = tag_rng.next_uniform(k + 1u);
                const uint8_t t0 = sbox0[k]; sbox0[k] = sbox0[j0]; sbox0[j0] = t0;
                const uint32_t j1 = tag_rng.next_uniform(k + 1u);
                const uint8_t t1 = sbox1[k]; sbox1[k] = sbox1[j1]; sbox1[j1] = t1;
                const uint32_t j2 = tag_rng.next_uniform(k + 1u);
                const uint8_t t2 = sbox2[k]; sbox2[k] = sbox2[j2]; sbox2[j2] = t2;
            }
            const uint32_t u0 = tag_rng.next_uniform(m);
            const uint32_t v0 = tag_rng.next_uniform(m);
            const uint32_t w0 = tag_rng.next_uniform(m);
            const uint32_t dx = (m > 2u) ? (1u + tag_rng.next_uniform(m - 1u)) : 1u;
            const uint32_t dy = (m > 2u) ? (1u + tag_rng.next_uniform(m - 1u)) : 1u;
            uint32_t dz       = (m > 2u) ? (1u + tag_rng.next_uniform(m - 1u)) : 1u;
            while (gcd_u32(dz, m) != 1u) {
                ++dz;
                if (dz >= m) dz = 1u;
            }
            const uint32_t m2          = m * m;
            const uint32_t c0_state    = u0 * m2 + v0 * m + w0;
            const uint32_t delta_state = dx * m2 + dy * m + dz;
            const uint32_t chunk_cols  = (((pm.n + tcnt - 1u) / tcnt) + 127u) & ~127u;

            uint16_t* col_rows = start_trivial_array<uint16_t>(
                base, static_cast<size_t>(pm.n) * 3u);
            uint8_t* hist_base = base + col_rows_b;

            ParallelPrfCtx<ColIdx> ctx{
                &pm, &keys, &kt, col_rows, hist_base, hist_stride,
                precode_cols, tag_coords_3, sbox0, sbox1, sbox2,
                c0_state, delta_state, dx, dy, dz, chunk_cols, tcnt
            };
            opt_exec->parallel_for(opt_exec->exec_ctx, tcnt, &parallel_prf_pass1_worker<ColIdx>, &ctx);

            uint32_t total_nnz = 0u;
            for (uint32_t r = 0u; r < pm.s; ++r) {
                precode_offsets[r] = total_nnz;
                for (uint32_t t = 0u; t < tcnt; ++t) {
                    uint32_t* ht = reinterpret_cast<uint32_t*>(hist_base + static_cast<size_t>(t) * hist_stride);
                    const uint32_t c = ht[r];
                    ht[r] = total_nnz;
                    total_nnz += c;
                }
            }
            precode_offsets[pm.s] = total_nnz;
            *out_nnz = total_nnz;

            opt_exec->parallel_for(opt_exec->exec_ctx, tcnt, &parallel_prf_scatter_worker<ColIdx>, &ctx);
            return true;
        }
    }

    // Serial Pass 1: Build sparse precode CSR (pm.s <= 32768 everywhere -> 0xFFFF sentinel eliminates col_deg[n]!)
    size_t off = 0u;
    uint16_t* col_rows = start_trivial_array<uint16_t>(
        base + off, static_cast<size_t>(pm.n) * static_cast<size_t>(max_d));
    off += col_rows_b;
    // S2B-OPT-01: Reuse `row_deg` in-place as the CSR scatter cursor `row_cur` (-106 KiB scratch at 262K!).
    uint32_t* row_deg = start_trivial_array<uint32_t>(base + off, static_cast<size_t>(pm.s));

    std::memset(row_deg, 0, static_cast<size_t>(pm.s) * sizeof(uint32_t));

    SipStreamBatch rng;
    const uint32_t chk_hint = ((pm.c0 <= 5u) && pm.c1 == 1u && pm.s <= 32768u && (pm.c0 == 2u || pm.s <= 128u))
        ? pm.n
        : ((pm.c0 >= 6u && pm.c0 <= 11u && pm.c1 == 1u && pm.s >= 16u && pm.s <= 64u) ? (2u * pm.n) : ~0u);
    rng.init(keys.chk_k0, keys.chk_k1, &kt, chk_hint);
    if (pm.c0 == 2u && pm.c1 == 1u && pm.s >= 4u && pm.s <= 32768u) {
        // Branchless 1-word distinct triple sampler; Regime B-hi (K in [769..2048]) uses 25% deg-3 / 75% deg-2
        // (mean sparse degree 2.25, S2B-OPT-04) via top 2 bits == 3, while other regimes use 50% deg-3 (w >> 63).
        const bool bias_225 = (pm.k >= 769u && pm.k <= 2048u);
        const uint64_t s0 = pm.s;
        const uint64_t s1 = pm.s - 1u;
        const uint64_t s2 = pm.s - 2u;
        for (uint32_t i = 0u; i < pm.n; ++i) {
            const uint64_t w    = rng.next_u64();
            const uint32_t has3 = bias_225
                ? static_cast<uint32_t>((w >> 62u) == 3ULL)
                : static_cast<uint32_t>(w >> 63u);
            const uint32_t r0   = bias_225
                ? static_cast<uint32_t>(((w & 0xFFFFFULL) * s0) >> 20u)
                : static_cast<uint32_t>(((w & 0x1FFFFFULL) * s0) >> 21u);
            uint32_t r1         = bias_225
                ? static_cast<uint32_t>((((w >> 20u) & 0x1FFFFFULL) * s1) >> 21u)
                : static_cast<uint32_t>((((w >> 21u) & 0x1FFFFFULL) * s1) >> 21u);
            r1 += (r1 >= r0) ? 1u : 0u;
            uint32_t r2         = bias_225
                ? static_cast<uint32_t>((((w >> 41u) & 0x1FFFFFULL) * s2) >> 21u)
                : static_cast<uint32_t>((((w >> 42u) & 0x1FFFFFULL) * s2) >> 21u);
            const uint32_t lo01 = (r0 < r1) ? r0 : r1;
            const uint32_t hi01 = (r0 < r1) ? r1 : r0;
            r2 += (r2 >= lo01) ? 1u : 0u;
            r2 += (r2 >= hi01) ? 1u : 0u;

            uint16_t* cr = col_rows + static_cast<size_t>(i) * 3u;
            cr[0] = static_cast<uint16_t>(r0);
            cr[1] = static_cast<uint16_t>(r1);
            cr[2] = has3 ? static_cast<uint16_t>(r2) : 0xFFFFu;
            row_deg[r0] += 1u;
            row_deg[r1] += 1u;
            row_deg[r2] += has3;
        }
    } else if ((pm.c0 == 3u || pm.c0 == 4u) && pm.c1 == 1u && pm.s >= 8u && pm.s <= 128u) {
        // Branchless 1-word (5x12b + 1b) Lehmer unranking sampler (100% distinct BUG-24, 3x fewer SipHashes!)
        const uint32_t s0 = pm.s;
        const uint32_t s1 = pm.s - 1u;
        const uint32_t s2 = pm.s - 2u;
        const uint32_t s3 = pm.s - 3u;
        const uint32_t s4 = pm.s - 4u;
        for (uint32_t i = 0u; i < pm.n; ++i) {
            const uint64_t w     = rng.next_u64();
            const uint32_t extra = static_cast<uint32_t>(w >> 63u);
            const uint32_t draws = pm.c0 + extra;

            const uint32_t r0   = static_cast<uint32_t>(((w & 0xFFFULL) * s0) >> 12u);
            uint32_t r1         = static_cast<uint32_t>((((w >> 12u) & 0xFFFULL) * s1) >> 12u);
            r1 += (r1 >= r0) ? 1u : 0u;
            uint32_t a0 = (r0 < r1) ? r0 : r1;
            uint32_t a1 = (r0 < r1) ? r1 : r0;

            uint32_t r2 = static_cast<uint32_t>((((w >> 24u) & 0xFFFULL) * s2) >> 12u);
            r2 += (r2 >= a0) ? 1u : 0u;
            r2 += (r2 >= a1) ? 1u : 0u;
            uint32_t b0 = a0, b1 = a1, b2 = r2;
            if (b2 < b1) { uint32_t t = b1; b1 = b2; b2 = t; if (b1 < b0) { t = b0; b0 = b1; b1 = t; } }

            uint32_t r3 = static_cast<uint32_t>((((w >> 36u) & 0xFFFULL) * s3) >> 12u);
            r3 += (r3 >= b0) ? 1u : 0u;
            r3 += (r3 >= b1) ? 1u : 0u;
            r3 += (r3 >= b2) ? 1u : 0u;

            uint16_t* cr = col_rows + static_cast<size_t>(i) * max_d;
            cr[0] = static_cast<uint16_t>(r0);
            cr[1] = static_cast<uint16_t>(r1);
            cr[2] = static_cast<uint16_t>(r2);
            row_deg[r0] += 1u;
            row_deg[r1] += 1u;
            row_deg[r2] += 1u;
            if (draws >= 4u) {
                cr[3] = static_cast<uint16_t>(r3);
                row_deg[r3] += 1u;
            } else {
                cr[3] = 0xFFFFu;
            }
            if (max_d >= 5u) {
                if (draws >= 5u) {
                    uint32_t c0s = b0, c1s = b1, c2s = b2, c3s = r3;
                    if (c3s < c2s) {
                        uint32_t t = c2s; c2s = c3s; c3s = t;
                        if (c2s < c1s) {
                            t = c1s; c1s = c2s; c2s = t;
                            if (c1s < c0s) { t = c0s; c0s = c1s; c1s = t; }
                        }
                    }
                    uint32_t r4 = static_cast<uint32_t>((((w >> 48u) & 0xFFFULL) * s4) >> 12u);
                    r4 += (r4 >= c0s) ? 1u : 0u;
                    r4 += (r4 >= c1s) ? 1u : 0u;
                    r4 += (r4 >= c2s) ? 1u : 0u;
                    r4 += (r4 >= c3s) ? 1u : 0u;
                    cr[4] = static_cast<uint16_t>(r4);
                    row_deg[r4] += 1u;
                } else {
                    cr[4] = 0xFFFFu;
                }
            }
        }
    } else if (pm.c0 == 5u && pm.c1 == 1u && pm.s >= 8u && pm.s <= 128u) {
        // Branchless 1-word (6x10b + 1b) Lehmer unranking sampler (100% distinct rows in [0..s-1], 3.5x fewer SipHashes!)
        const uint32_t s0 = pm.s;
        const uint32_t s1 = pm.s - 1u;
        const uint32_t s2 = pm.s - 2u;
        const uint32_t s3 = pm.s - 3u;
        const uint32_t s4 = pm.s - 4u;
        const uint32_t s5 = pm.s - 5u;
        for (uint32_t i = 0u; i < pm.n; ++i) {
            const uint64_t w     = rng.next_u64();
            const uint32_t extra = static_cast<uint32_t>(w >> 63u);
            const uint32_t draws = 5u + extra;

            const uint32_t r0 = static_cast<uint32_t>(((w & 0x3FFULL) * s0) >> 10u);
            uint32_t r1       = static_cast<uint32_t>((((w >> 10u) & 0x3FFULL) * s1) >> 10u);
            r1 += (r1 >= r0) ? 1u : 0u;
            uint32_t a0 = (r0 < r1) ? r0 : r1;
            uint32_t a1 = (r0 < r1) ? r1 : r0;

            uint32_t r2 = static_cast<uint32_t>((((w >> 20u) & 0x3FFULL) * s2) >> 10u);
            r2 += (r2 >= a0) ? 1u : 0u;
            r2 += (r2 >= a1) ? 1u : 0u;
            uint32_t b0 = a0, b1 = a1, b2 = r2;
            if (b2 < b1) { uint32_t t = b1; b1 = b2; b2 = t; if (b1 < b0) { t = b0; b0 = b1; b1 = t; } }

            uint32_t r3 = static_cast<uint32_t>((((w >> 30u) & 0x3FFULL) * s3) >> 10u);
            r3 += (r3 >= b0) ? 1u : 0u;
            r3 += (r3 >= b1) ? 1u : 0u;
            r3 += (r3 >= b2) ? 1u : 0u;
            uint32_t c0s = b0, c1s = b1, c2s = b2, c3s = r3;
            if (c3s < c2s) {
                uint32_t t = c2s; c2s = c3s; c3s = t;
                if (c2s < c1s) {
                    t = c1s; c1s = c2s; c2s = t;
                    if (c1s < c0s) { t = c0s; c0s = c1s; c1s = t; }
                }
            }

            uint32_t r4 = static_cast<uint32_t>((((w >> 40u) & 0x3FFULL) * s4) >> 10u);
            r4 += (r4 >= c0s) ? 1u : 0u;
            r4 += (r4 >= c1s) ? 1u : 0u;
            r4 += (r4 >= c2s) ? 1u : 0u;
            r4 += (r4 >= c3s) ? 1u : 0u;

            uint16_t* cr = col_rows + static_cast<size_t>(i) * max_d;
            cr[0] = static_cast<uint16_t>(r0);
            cr[1] = static_cast<uint16_t>(r1);
            cr[2] = static_cast<uint16_t>(r2);
            cr[3] = static_cast<uint16_t>(r3);
            cr[4] = static_cast<uint16_t>(r4);
            row_deg[r0] += 1u;
            row_deg[r1] += 1u;
            row_deg[r2] += 1u;
            row_deg[r3] += 1u;
            row_deg[r4] += 1u;
            if (max_d >= 6u) {
                if (draws >= 6u) {
                    uint32_t d0s = c0s, d1s = c1s, d2s = c2s, d3s = c3s, d4s = r4;
                    if (d4s < d3s) {
                        uint32_t t = d3s; d3s = d4s; d4s = t;
                        if (d3s < d2s) {
                            t = d2s; d2s = d3s; d3s = t;
                            if (d2s < d1s) {
                                t = d1s; d1s = d2s; d2s = t;
                                if (d1s < d0s) { t = d0s; d0s = d1s; d1s = t; }
                            }
                        }
                    }
                    uint32_t r5 = static_cast<uint32_t>((((w >> 50u) & 0x3FFULL) * s5) >> 10u);
                    r5 += (r5 >= d0s) ? 1u : 0u;
                    r5 += (r5 >= d1s) ? 1u : 0u;
                    r5 += (r5 >= d2s) ? 1u : 0u;
                    r5 += (r5 >= d3s) ? 1u : 0u;
                    r5 += (r5 >= d4s) ? 1u : 0u;
                    cr[5] = static_cast<uint16_t>(r5);
                    row_deg[r5] += 1u;
                } else {
                    cr[5] = 0xFFFFu;
                }
            }
        }
    } else if (pm.c0 >= 6u && pm.c0 <= 11u && pm.c1 == 1u && pm.s >= 16u && pm.s <= 64u) {
        // Fast 2-word (12x10b + 1b <= 121b) branchless Lehmer unranking sampler for tiny-K dense-LDPC regimes:
        // 100% distinct rows in [0..s-1], 0 rejection loops, <= 2 SipHash batches across all K in [2..63].
        for (uint32_t i = 0u; i < pm.n; ++i) {
            const uint64_t w0    = rng.next_u64();
            const uint64_t w1    = rng.next_u64();
            const uint32_t extra = static_cast<uint32_t>(w1 >> 63u);
            const uint32_t draws = pm.c0 + extra;
            uint16_t* cr = col_rows + static_cast<size_t>(i) * max_d;
            uint32_t sorted[12];
            for (uint32_t d = 0u; d < draws; ++d) {
                const uint32_t chunk10 = (d < 6u)
                    ? static_cast<uint32_t>((w0 >> (d * 10u)) & 0x3FFULL)
                    : static_cast<uint32_t>((w1 >> ((d - 6u) * 10u)) & 0x3FFULL);
                uint32_t r = static_cast<uint32_t>((static_cast<uint64_t>(chunk10) * (pm.s - d)) >> 10u);
                for (uint32_t p = 0u; p < d; ++p) {
                    r += (r >= sorted[p]) ? 1u : 0u;
                }
                cr[d] = static_cast<uint16_t>(r);
                row_deg[r] += 1u;
                uint32_t pos = d;
                while (pos > 0u && sorted[pos - 1u] > r) {
                    sorted[pos] = sorted[pos - 1u];
                    --pos;
                }
                sorted[pos] = r;
            }
            if (extra == 0u) {
                cr[pm.c0] = 0xFFFFu;
            }
        }
    } else {
        // Exact O(draws) Floyd without-replacement precode row sampler (BUG-24: 100% distinct, 0 retry loops!)
        const uint32_t c1_mask = (uint32_t{1u} << pm.c1) - 1u;
        for (uint32_t i = 0u; i < pm.n; ++i) {
            const uint32_t bits = rng.next_u32() & c1_mask;
            const uint32_t extra = (pm.c1 <= 2u)
                ? ((bits & 1u) + ((bits >> 1u) & 1u))
                : wh3_popcount32(bits);
            const uint32_t draws = (pm.c0 + extra <= pm.s) ? (pm.c0 + extra) : pm.s;
            uint16_t* cr = col_rows + static_cast<size_t>(i) * max_d;
            uint32_t cnt = 0u;
            for (uint32_t j = pm.s - draws; j < pm.s; ++j) {
                const uint16_t pos = static_cast<uint16_t>(rng.next_uniform(j + 1u));
                bool dup = false;
                for (uint32_t p = 0u; p < cnt; ++p) {
                    if (cr[p] == pos) {
                        dup = true;
                        break;
                    }
                }
                const uint16_t r = dup ? static_cast<uint16_t>(j) : pos;
                cr[cnt++] = r;
                row_deg[r] += 1u;
            }
            for (uint32_t p = cnt; p < max_d; ++p) {
                cr[p] = 0xFFFFu;
            }
        }
    }

    uint32_t total_nnz = 0u;
    uint32_t* row_cur  = row_deg;
    for (uint32_t r = 0u; r < pm.s; ++r) {
        const uint32_t d   = row_deg[r];
        precode_offsets[r] = total_nnz;
        row_cur[r]         = total_nnz;
        total_nnz         += d;
    }
    precode_offsets[pm.s] = total_nnz;
    *out_nnz = total_nnz;

    if (pm.c0 == 2u && pm.c1 == 1u && pm.s >= 4u && pm.s <= 32768u) {
        for (uint32_t i = 0u; i < pm.n; ++i) {
            const uint16_t* cr = col_rows + static_cast<size_t>(i) * 3u;
            const ColIdx ci = static_cast<ColIdx>(i);
            precode_cols[row_cur[cr[0]]++] = ci;
            precode_cols[row_cur[cr[1]]++] = ci;
            if (cr[2] != 0xFFFFu) {
                precode_cols[row_cur[cr[2]]++] = ci;
            }
        }
    } else {
        for (uint32_t i = 0u; i < pm.n; ++i) {
            const uint16_t* cr = col_rows + static_cast<size_t>(i) * max_d;
            const ColIdx ci = static_cast<ColIdx>(i);
            for (uint32_t p = 0u; p < max_d; ++p) {
                const uint16_t r = cr[p];
                if (r == 0xFFFFu) break;
                precode_cols[row_cur[r]++] = ci;
            }
        }
    }

    // Pass 2: Build 3*m 96-bit Heavy Tags + Division-Free Unpacked tag_coords_3[3*n]
    const uint64_t invm = make_inv42(m);

    const uint32_t tag_hint = ((pm.h <= 32u) ? m3 : (2u * m3)) +
        ((pm.n <= 200u) ? ((pm.n + 1u) / 2u + 8u) : ((m3 + 4u) / 2u + 8u));
    rng.init(keys.tag_k0, keys.tag_k1, &kt, tag_hint);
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

    if (pm.tag_dim != 3u) {
        return false;
    }
    {
        const uint32_t m2   = m * m;
        const uint32_t pop  = m2 * m;
        const uint64_t inv2 = make_inv42(m2);
        const uint32_t pop_thresh = static_cast<uint32_t>((uint64_t{1u} << 32u) % pop);
        if (pm.n <= 200u) {
            // True uniform without-replacement 3D tag triples for pm.n <= 200:
            // K <= 128 (N <= 192, m = 21, pop = 9,261 <= 9,280) uses a 1,160 B (145-word) stack bitmap
            // (0 hash probes, 0 arena memset); K = 129..132 (N = 197..200, m = 29, pop = 24,389) falls
            // through to the 512-entry open-addressed hash table, preserving bit-identical draw order.
            if (pop <= 145u * 64u) {
                uint64_t bmap[145]{};
                for (uint32_t i = 0u; i < pm.n; ++i) {
                    uint32_t j = 0u;
                    for (;;) {
                        j = rng.next_uniform_pre(pop, pop_thresh);
                        const uint64_t bit = uint64_t{1u} << (j & 63u);
                        uint64_t& w = bmap[j >> 6u];
                        if ((w & bit) == 0ULL) {
                            w |= bit;
                            break;
                        }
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
                const uint32_t hcap = (pm.n <= 128u) ? 256u : 512u;
                const uint32_t hmask = hcap - 1u;
                uint32_t* htab = start_trivial_array<uint32_t>(scratch, hcap);
                std::memset(htab, 0xFF, static_cast<size_t>(hcap) * sizeof(uint32_t));
                for (uint32_t i = 0u; i < pm.n; ++i) {
                    uint32_t j = 0u;
                    for (;;) {
                        j = rng.next_uniform_pre(pop, pop_thresh);
                        uint32_t slot = static_cast<uint32_t>(
                            (static_cast<uint64_t>(j * 0x9E3779B1u) * hcap) >> 32u) & hmask;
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
            }
        } else {
            // Exact O(1)-per-column Generalized Feistel bijection on Z_m^3 (pm.n > 200, 0 B scratch):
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
            // Exact O(1)-per-column Generalized Feistel bijection on Z_m^3 (5 rounds for 200 < pm.n <= 8,192;
            // 3 rounds for pm.n > 8,192): proven bijective (unique 3D tag triple per column when pm.n <= m^3),
            // decorrelating linear-odometer steps jointly with the sparse LDPC precode (P2A-P1-20):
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
                if (pm.n <= 8192u) {
                    uint32_t u2 = u1 + sbox2[v1];
                    if (u2 >= m) u2 -= m;
                    u2 += sbox0[w1];
                    if (u2 >= m) u2 -= m;

                    uint32_t v2 = v1 + sbox1[w1];
                    if (v2 >= m) v2 -= m;
                    v2 += sbox2[u2];
                    if (v2 >= m) v2 -= m;

                    dst[0] = static_cast<uint8_t>(u2);
                    dst[1] = static_cast<uint8_t>(v2);
                } else {
                    dst[0] = static_cast<uint8_t>(u1);
                    dst[1] = static_cast<uint8_t>(v1);
                }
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
        overflow = true;
        ok       = false;
        return false;
    }
    // P2A-P2-07: Enforce power-of-two alignment <= WIREHAIR_V3_ARENA_ALIGNMENT (64 B).
    const size_t eff_align = (align == 0u) ? 1u : align;
    if (eff_align > WIREHAIR_V3_ARENA_ALIGNMENT || (eff_align & (eff_align - 1u)) != 0u) {
        ok = false;
        return false;
    }
    size_t max_end = 0u;
    for (uint32_t ph = 0u; ph < WH3_PH_COUNT; ++ph) {
        if (((phase_mask >> ph) & 1u) != 0u && phase_end[ph] > max_end) {
            max_end = phase_end[ph];
        }
    }
    if (max_end > (~size_t{0u}) - (eff_align - 1u)) {
        overflow = true;
        ok       = false;
        return false;
    }
    const size_t start_off = (max_end + (eff_align - 1u)) & ~(eff_align - 1u);
    if (bytes > (~size_t{0u}) - start_off) {
        overflow = true;
        ok       = false;
        return false;
    }
    const size_t end_off = start_off + bytes;
    if (end_off > peak_bytes) peak_bytes = end_off;
    for (uint32_t ph = 0u; ph < WH3_PH_COUNT; ++ph) {
        if (((phase_mask >> ph) & 1u) != 0u) {
            phase_end[ph] = end_off;
        }
    }
    if (base != nullptr) {
        if (end_off > cap) {
            too_small = true;
            ok        = false;
            return false;
        }
        if (ptr_out != nullptr) {
            *ptr_out = base + start_off;
        }
    }
    return true;
}

bool Wh3LayoutPlanner::finalize(size_t& out_aligned_bytes) noexcept {
    if (!ok) return false;
    if (peak_bytes > (~size_t{0u}) - 63u) {
        overflow = true;
        ok       = false;
        return false;
    }
    const size_t aligned = wh3_align_up_64(peak_bytes);
    if (base != nullptr && aligned > cap) {
        too_small = true;
        ok        = false;
        return false;
    }
    out_aligned_bytes = aligned;
    return true;
}

// ============================================================================
// Public Internal PRF & Continuous `< 10^-6` Parameter Schedule (K = 2 .. 262,144)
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
        // Regime A0 (Option A + M-04): Tiny K in [2 .. 16] (h = 32 4x4 GFNI pencil -> P_sing = 6.9e-9,
        // tag_m = 21 -> m3_blk = 8, s = 26..38 -> n = 60..86.
        // At K=2 some buckets can be unhit. Scatter rank is at most n - 1 = 59,
        // p = 20..24, 2-word Lehmer c0 = 9, P_tot <= 3.34e-7)
        p.h            = 32u;
        p.s            = (k <= 8u) ? (26u + 2u * (k - 2u)) : 38u;
        p.p            = (k <= 8u) ? 20u : 24u;
        p.tag_m        = 21u;
        p.c0           = 9u;
        p.c1           = 1u;
        p.default_ucap = (k <= 3u) ? 64u : 80u;

        p.rule.draw_w       = 20u;
        p.rule.max_supp_deg = 6u;
        p.rule.sel_t0       = (k <= 8u) ? 16u : 13u; p.rule.d0_a = 4u; p.rule.d0_p = 2u;
        p.rule.sel_t1       = (k <= 8u) ? 29u : 27u; p.rule.d1_a = 5u; p.rule.d1_p = 1u;
        p.rule.d2_a         = 6u;                    p.rule.pad0 = 0u;
    } else if (k <= 63u) {
        // Regime A1a-lo (Option A + M-04): Small K in [17 .. 63] (h = 32, tag_m = 21 -> m3_blk = 8,
        // s = 38..32 -> monotonic n(63) = 127 <= n(64) = 128, p = 24, 2-word Lehmer c0 = 9..6, P_tot <= 4.40e-7)
        p.h            = 32u;
        p.s            = (k <= 57u) ? 38u : (95u - k);
        p.p            = 24u;
        p.tag_m        = 21u;
        p.c0           = (k <= 32u) ? 9u : ((k <= 48u) ? 7u : 6u);
        p.c1           = 1u;
        p.default_ucap = 80u;

        p.rule.draw_w       = 20u;
        p.rule.max_supp_deg = 6u;
        p.rule.sel_t0       = 10u; p.rule.d0_a = 4u; p.rule.d0_p = 2u;
        p.rule.sel_t1       = 24u; p.rule.d1_a = 5u; p.rule.d1_p = 1u;
        p.rule.d2_a         = 6u;  p.rule.pad0 = 0u;
    } else if (k <= 128u) {
        // Regime A1a-hi (Option A + M-01): Small K in [64 .. 128] (h = 32, h2_blk = 8,
        // s = 32 -> n = 128..192 preserved, p = 24..32, tag_m = 21 -> m3_blk = 8, c0 = 5 1-word Lehmer, P_tot <= 4.26e-7)
        p.h            = 32u;
        p.s            = 32u;
        p.p            = (k <= 68u) ? 24u : ((k <= 96u) ? 28u : 32u);
        p.tag_m        = 21u;
        p.c0           = 5u;
        p.c1           = 1u;
        p.default_ucap = 96u;

        p.rule.draw_w       = 20u;
        p.rule.max_supp_deg = 6u;
        p.rule.sel_t0       = 9u;  p.rule.d0_a = 4u; p.rule.d0_p = 2u;
        p.rule.sel_t1       = 23u; p.rule.d1_a = 5u; p.rule.d1_p = 1u;
        p.rule.d2_a         = 6u;  p.rule.pad0 = 0u;
    } else if (k <= 256u) {
        // Regime A1b: Small-Mid K in [129 .. 256] (h = 32, s = 36..40 -> n(129)=197 >= 192, p = 48 -> 1-word F64 RREF, c0 = 4 1-word Lehmer, P_lb <= 7.75e-7)
        p.h            = 32u;
        p.s            = (k <= 192u) ? 36u : 40u;
        p.p            = 48u;
        p.tag_m        = 29u;
        p.c0           = 4u;
        p.c1           = 1u;
        p.default_ucap = 112u;

        p.rule.draw_w       = 20u;
        p.rule.max_supp_deg = 6u;
        p.rule.sel_t0       = 13u; p.rule.d0_a = 2u; p.rule.d0_p = 4u;
        p.rule.sel_t1       = 23u; p.rule.d1_a = 3u; p.rule.d1_p = 3u;
        p.rule.d2_a         = 6u;  p.rule.pad0 = 0u;
    } else if (k <= 512u) {
        // Regime B-lo: Low-Mid K in [257 .. 512] (h = 48, s = 36..48, p = 60..88, exact deg-6, P_lb <= 4.48e-7)
        p.h            = 48u;
        p.s            = align_up(36u + ((k - 256u) * 12u) / 256u, 4u);
        p.p            = align_up(60u + ((k - 256u) * 28u) / 256u, 4u);
        p.tag_m        = 31u;
        p.c0           = 2u;
        p.c1           = 1u;
        p.default_ucap = align_up(p.p + 52u, 8u);

        p.rule.draw_w       = 20u;
        p.rule.max_supp_deg = 6u;
        p.rule.sel_t0       = 16u; p.rule.d0_a = 2u; p.rule.d0_p = 4u;
        p.rule.sel_t1       = 24u; p.rule.d1_a = 3u; p.rule.d1_p = 3u;
        p.rule.d2_a         = 6u;  p.rule.pad0 = 0u;
    } else if (k <= 1024u) {
        // Regime B-hi-lo: Low-Mid K in [513 .. 1,024] (h = 32, s = 64..72 -> n(513)=609 >= 608, p = 80..88,
        // exact deg-6 2a+4p/3a+3p/6a -> 2-word F128 RREF (u ~ 88, q ~ 56, r_blk = 7!), default_ucap = 144, P_lb <= 1.53e-7!)
        p.h            = 32u;
        p.s            = (k == 513u) ? 64u : align_up(64u + ((k - 512u) * 8u) / 512u, 4u);
        p.p            = align_up(80u + ((k - 512u) * 8u) / 512u, 4u);
        p.default_ucap = 144u;
        p.tag_m        = 31u;
        p.c0           = 2u;
        p.c1           = 1u;

        p.rule.draw_w       = 20u;
        p.rule.max_supp_deg = 6u;
        p.rule.sel_t0       = 16u; p.rule.d0_a = 2u; p.rule.d0_p = 4u;
        p.rule.sel_t1       = 22u; p.rule.d1_a = 3u; p.rule.d1_p = 3u;
        p.rule.d2_a         = 6u;  p.rule.pad0 = 0u;
    } else if (k <= 2048u) {
        // Regime B-hi-hi: Low-Mid K in [1,025 .. 2,048] (h = 32, s = 72..168 -> n(1025)=1129 >= 1128, p = 128..176, 3-word F192 SWAR RREF, P_lb <= 7.25e-7)
        p.h            = 32u;
        p.s            = align_up(72u + ((k - 1024u) * 96u) / 1024u, 4u);
        p.p            = align_up(128u + ((k - 1024u) * 48u) / 1024u, 4u);
        p.default_ucap = align_up(p.p + 48u, 8u);
        p.tag_m        = 31u;
        p.c0           = 2u;
        p.c1           = 1u;

        p.rule.draw_w       = 24u;
        p.rule.max_supp_deg = 5u;
        p.rule.sel_t0       = 14u; p.rule.d0_a = 2u; p.rule.d0_p = 3u;
        p.rule.sel_t1       = 21u; p.rule.d1_a = 3u; p.rule.d1_p = 2u;
        p.rule.d2_a         = 5u;  p.rule.pad0 = 0u;
    } else if (k <= 4096u) {
        // Regime C: Mid K in [2,049 .. 4,096] (h = 48, p = 184..224, <= 1.090x RAM at K=4,096 E=32, P_lb <= 2.62e-7)
        p.s = align_up(static_cast<uint32_t>((static_cast<uint64_t>(k) * 96u + 1023u) / 1024u), 8u);
        if (k > 3840u) p.s += 8u;
        p.p            = align_up(180u + ((k - 2048u) * 44u) / 2048u, 8u);
        p.tag_m        = 47u;
        p.c0           = 2u;
        p.c1           = 1u;
        p.default_ucap = align_up(p.p + 48u, 16u);

        p.rule.draw_w       = 24u;
        p.rule.max_supp_deg = 5u;
        p.rule.sel_t0       = 17u; p.rule.d0_a = 2u; p.rule.d0_p = 3u;
        p.rule.sel_t1       = 22u; p.rule.d1_a = 3u; p.rule.d1_p = 2u;
        p.rule.d2_a         = 5u;  p.rule.pad0 = 0u;
    } else if (k <= 16384u) {
        // Regime D-lo (WHV3K002): Mid-Large Pc16 K in [4,097 .. 16,384] with h = 48.
        // Why h = 48 instead of 32: over GF(2^64) = GF(2)[theta]/(p(theta)), every entry of the
        // h x h binary pencil M(theta) = A + theta*B has degree <= 1 in theta, so det M(theta)
        // has degree <= h < 64 in GF(2)[theta] (zero reduction mod theta^64 + ...). Consequently,
        // 0-overhead 2-loss birthday collisions across C(K, 2) source pairs scale as C(K, 2) * 2^{-h}
        // (not 2^{-64}): raising h from 32 -> 48 (+16 default_ucap, still <= 1.0900x 1T RAM at E=32)
        // collapses all 2,054 Regime D-lo 0-overhead 1/2-loss exceptions to 0!
        p.h            = 48u;
        p.s            = align_up(408u + static_cast<uint32_t>((static_cast<uint64_t>(k - 4096u) * 1256u) / 12288u), 8u);
        p.p            = align_up(192u + ((k - 4096u) * 64u) / 12288u, 8u);
        p.tag_m        = (k <= 6144u) ? 47u : 55u;
        p.c0           = 2u;
        p.c1           = 1u;
        p.default_ucap = 16u + ((k <= 4352u)
            ? 272u
            : align_up(272u + static_cast<uint32_t>((static_cast<uint64_t>(k - 4352u) * 304u) / 12032u), 16u));

        p.rule.draw_w       = 24u;
        p.rule.max_supp_deg = 5u;
        p.rule.sel_t0       = 17u; p.rule.d0_a = 2u; p.rule.d0_p = 3u;
        p.rule.sel_t1       = 22u; p.rule.d1_a = 3u; p.rule.d1_p = 2u;
        p.rule.d2_a         = 5u;  p.rule.pad0 = 0u;
    } else if (k <= 58368u) {
        // Regime D-hi (M-08 + B-04): Unclamped Upper-Mid Pc16 K in [16,385 .. 58,368]
        // (h = 48, s = 5,952 at K = 58,368 -> K + 1024 + s = 65,344 <= 65,533 for ALL max_extra_repairs <= 1024!)
        p.h     = 48u;
        p.s     = align_up(static_cast<uint32_t>((static_cast<uint64_t>(k) * 104u + 1023u) / 1024u), 32u);
        p.p     = 256u;
        p.tag_m = (k <= 32768u) ? 80u : 87u;
        p.c0    = 2u;
        p.c1    = 1u;

        p.rule.draw_w       = 24u;
        p.rule.max_supp_deg = 5u;
        p.rule.sel_t0       = 17u; p.rule.d0_a = 2u; p.rule.d0_p = 3u;
        p.rule.sel_t1       = 22u; p.rule.d1_a = 3u; p.rule.d1_p = 2u;
        p.rule.d2_a         = 5u;  p.rule.pad0 = 0u;

        p.default_ucap = align_up(320u + static_cast<uint32_t>((static_cast<uint64_t>(k) * 15u) / 1024u), 64u);
    } else {
        // Regime E: Large Pc32 K in [58,369 .. 262,144] (uint32_t, <= 1.098x RAM at E=32, P_lb <= 8.47e-8;
        // C-M10 fix: +256 base & 88/8192 slope for K > 131,072 where p jumps 256 -> 320, eliminating 0.115% ucap cliff!)
        p.s            = align_up(static_cast<uint32_t>((static_cast<uint64_t>(k) * 104u + 1023u) / 1024u), 64u);
        p.p            = (k <= 131072u) ? 256u : 320u;
        p.tag_m        = 87u;
        p.c0           = 2u;
        p.c1           = 1u;
        const uint32_t ucap_base = (k <= 131072u) ? 384u : 640u;
        const uint32_t ucap_e = align_up(ucap_base + static_cast<uint32_t>((static_cast<uint64_t>(k) * 88u) / 8192u), 32u);
        p.default_ucap = (ucap_e < 1280u) ? 1280u : ucap_e;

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

// WHV3K002 Bijective Seed-Offset Key Derivation:
//
//   Caller (profile_id, seed, K)
//         |
//         v  involution on uint32_t: seed |-> seed ^ wh3_default_seed_offset(K)
//   +-----------------------------------------------------------------------+
//   | m0 = profile_id ("WHV3K002" = 0x574856334B303032)                     |
//   | m1 = (uint64_t)(seed ^ offset(K)) | ((uint64_t)K << 32)               |
//   +-----------------------------------------------------------------------+
//         |  SipHash-2-4("WH3MSTR0/1") -> SipHash-2-4("WH3{SUP,CHK,TAG}K0/1")
//         v
//   {sup_k0, sup_k1, chk_k0, chk_k1, tag_k0, tag_k1}
//
// Applying the per-K offset via XOR (rather than replacement) ensures:
//   1. Default `seed == 0` maps deterministically to the certified `offset(K)`
//      with 100% worst-case 0-overhead multi-loss solvability across K = 2..262,144
//      (C_all MDS on 2..27, C8..C3 on 28..1,024 & 2,049..8,192, C2 on 1,025..2,048 & 8,193..262,144; 980 B .rodata).
//   2. Distinct caller `seed` values remain 1-to-1 (zero entropy loss or seed aliasing).
void wh3_derive_prf_keys_konly(uint64_t profile_id,
                               uint32_t seed,
                               uint32_t k,
                               const Wh3KernelTable& kt,
                               Wh3PrfKeys* out) noexcept {
    const uint32_t effective_seed = seed ^ wh3_default_seed_offset(k);
    const uint64_t m0 = profile_id;
    const uint64_t m1 = static_cast<uint64_t>(effective_seed) | (static_cast<uint64_t>(k) << 32u);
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

void wh3_derive_prf_keys(const WirehairV3Descriptor& desc,
                         uint32_t k,
                         const Wh3KernelTable& kt,
                         Wh3PrfKeys* out) noexcept {
    wh3_derive_prf_keys_konly(desc.profile_id, desc.seed, k, kt, out);
}

bool wh3_sample_pc_support_u16(const Wh3PcParams& pm, const Wh3PrfKeys& keys, uint32_t pkt_id,
                               uint16_t out_cols[6], uint8_t* out_deg) noexcept {
    return sample_pc_support_impl<uint16_t>(pm, keys, pkt_id, out_cols, out_deg, 0u);
}

bool wh3_sample_pc_support_u32(const Wh3PcParams& pm, const Wh3PrfKeys& keys, uint32_t pkt_id,
                               uint32_t out_cols[6], uint8_t* out_deg) noexcept {
    return sample_pc_support_impl<uint32_t>(pm, keys, pkt_id, out_cols, out_deg, 0u);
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
    // S2B-OPT-01: `row_deg` is reused in-place as `row_cur`, needing only 1 histogram array!
    const size_t pass1 = wh3_align_up_64(static_cast<size_t>(pm.n) * max_col_deg * sizeof(uint16_t)) +
                         wh3_align_up_64(static_cast<size_t>(pm.s) * sizeof(uint32_t));
    size_t pass2 = 0u;
    if (pm.n <= 200u) {
        const size_t hcap = (pm.n <= 128u) ? 256u : 512u;
        pass2 = wh3_align_up_64(hcap * sizeof(uint32_t));
    }
    return (pass1 > pass2) ? pass1 : pass2;
}

bool wh3_build_precode_and_tags_u16(const Wh3PcParams& pm, const Wh3PrfKeys& keys,
                                    const Wh3KernelTable& kt, uint32_t* precode_offsets,
                                    uint16_t* precode_cols, uint32_t* out_nnz,
                                    uint8_t* tag_coords_3, Wh3Tag96* tag_R,
                                    void* scratch, size_t scratch_bytes,
                                    const WirehairV3Exec* opt_exec) noexcept {
    return build_precode_and_tags_impl<uint16_t>(
        pm, keys, kt, precode_offsets, precode_cols, out_nnz,
        tag_coords_3, tag_R, scratch, scratch_bytes, opt_exec);
}

bool wh3_build_precode_and_tags_u32(const Wh3PcParams& pm, const Wh3PrfKeys& keys,
                                    const Wh3KernelTable& kt, uint32_t* precode_offsets,
                                    uint32_t* precode_cols, uint32_t* out_nnz,
                                    uint8_t* tag_coords_3, Wh3Tag96* tag_R,
                                    void* scratch, size_t scratch_bytes,
                                    const WirehairV3Exec* opt_exec) noexcept {
    return build_precode_and_tags_impl<uint32_t>(
        pm, keys, kt, precode_offsets, precode_cols, out_nnz,
        tag_coords_3, tag_R, scratch, scratch_bytes, opt_exec);
}

}  // namespace v3
}  // namespace wirehair
