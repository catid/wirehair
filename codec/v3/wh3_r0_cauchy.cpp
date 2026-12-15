#include "wh3_internal.hpp"
#include <cstring>
#include <type_traits>

namespace wirehair_v3 {
namespace {

inline void r0_split_bytes(uint32_t S, uint32_t& tower_bytes, uint32_t& tail_bytes) noexcept {
    const uint32_t rem = S & 3u;
    if (rem == 0u) {
        tower_bytes = S;
        tail_bytes  = 0u;
    } else {
        tower_bytes = ((S >> 2) - 1u) << 2;
        tail_bytes  = 4u + rem; // 5, 6, or 7 bytes -> D in {40, 48, 56} > 32
    }
}

struct R0EncoderState {
    uint8_t* pad_last;
};

struct R0DecoderState {
    const uint8_t** all_src_ptrs;      // [K]
    uint8_t**       miss_dst_ptrs;     // [K]
    uint32_t*       rep_ids;           // [K]
    uint32_t*       xf_u32;            // [K]
    uint32_t*       yf_u32;            // [K]
    uint16_t*       miss_ids;          // [K]
    uint16_t*       surv_ids;          // [K]
    uint16_t*       surv_slots;        // [K]
    uint16_t*       rep_slots;         // [K]
    uint8_t*        mat_scratch;       // [mat_scratch_bytes] — field-sized merged matrix & S-TAIL scratch!
    size_t          mat_scratch_bytes;
};

inline const uint8_t* r0_dec_slot_ptr(const Wh3DecoderBase* dec, uint32_t slot) noexcept {
    if (slot < dec->K) {
        return dec->output_blocks + static_cast<size_t>(slot) * dec->block_bytes;
    }
    return dec->extra_blocks + static_cast<size_t>(slot - dec->K) * dec->block_bytes;
}

// Compute Rank-1 Diagonal Cauchy Inverse Factors (O(e^2) scalar setup, 2*e outputs!):
//   (C_miss^-1)_{j, i} = yf[j] * xf[i] * (x_rep[i] ^ y_miss[j])^-1
void compute_cauchy_factors_tower(
    const uint32_t* x_rep,
    const uint16_t* y_miss,
    uint32_t e,
    uint32_t max_lbl,
    uint32_t* xf_out,
    uint32_t* yf_out) noexcept
{
    if (max_lbl < 256u) {
        // Branchless discrete-log product over GF(2^8)^* (`WH3_GF8_TAB.log[0] == 0u` makes k==i/k==j identity-free!):
        for (uint32_t i = 0; i < e; ++i) {
            uint32_t sum_n = 0u, sum_d = 0u;
            const uint8_t xi = static_cast<uint8_t>(x_rep[i]);
            for (uint32_t k = 0; k < e; ++k) {
                sum_n += WH3_GF8_TAB.log[static_cast<uint8_t>(xi ^ static_cast<uint8_t>(y_miss[k]))];
                sum_d += WH3_GF8_TAB.log[static_cast<uint8_t>(xi ^ static_cast<uint8_t>(x_rep[k]))];
            }
            const uint32_t lg = (sum_n + 255u * e - sum_d) % 255u;
            xf_out[i] = static_cast<uint32_t>(WH3_GF8_TAB.exp[lg]) | (lg << 8); // low 8b = val, bits 8..15 = discrete log!
        }
        for (uint32_t j = 0; j < e; ++j) {
            uint32_t sum_n = 0u, sum_d = 0u;
            const uint8_t yj = static_cast<uint8_t>(y_miss[j]);
            for (uint32_t k = 0; k < e; ++k) {
                sum_n += WH3_GF8_TAB.log[static_cast<uint8_t>(static_cast<uint8_t>(x_rep[k]) ^ yj)];
                sum_d += WH3_GF8_TAB.log[static_cast<uint8_t>(yj ^ static_cast<uint8_t>(y_miss[k]))];
            }
            const uint32_t lg = (sum_n + 255u * e - sum_d) % 255u;
            yf_out[j] = static_cast<uint32_t>(WH3_GF8_TAB.exp[lg]) | (lg << 8); // low 8b = val, bits 8..15 = discrete log!
        }
        return;
    }

    if (max_lbl < 65536u) {
        for (uint32_t i = 0; i < e; ++i) {
            uint16_t nx = 1u, dx = 1u;
            const uint16_t xi = static_cast<uint16_t>(x_rep[i]);
            for (uint32_t k = 0; k < e; ++k) {
                nx = gf16_mul_ref(nx, static_cast<uint16_t>(xi ^ y_miss[k]));
                if (k != i) dx = gf16_mul_ref(dx, static_cast<uint16_t>(xi ^ static_cast<uint16_t>(x_rep[k])));
            }
            xf_out[i] = gf16_mul_ref(nx, gf16_inv_ref(dx));
        }
        for (uint32_t j = 0; j < e; ++j) {
            uint16_t ny = 1u, dy = 1u;
            const uint16_t yj = y_miss[j];
            for (uint32_t k = 0; k < e; ++k) {
                ny = gf16_mul_ref(ny, static_cast<uint16_t>(static_cast<uint16_t>(x_rep[k]) ^ yj));
                if (k != j) dy = gf16_mul_ref(dy, static_cast<uint16_t>(yj ^ y_miss[k]));
            }
            yf_out[j] = gf16_mul_ref(ny, gf16_inv_ref(dy));
        }
        return;
    }

    for (uint32_t i = 0; i < e; ++i) {
        uint32_t nx = 1u, dx = 1u;
        const uint32_t xi = x_rep[i];
        for (uint32_t k = 0; k < e; ++k) {
            nx = gf32_mul_ref(nx, xi ^ y_miss[k]);
            if (k != i) dx = gf32_mul_ref(dx, xi ^ x_rep[k]);
        }
        xf_out[i] = gf32_mul_ref(nx, gf32_inv_ref(dx));
    }
    for (uint32_t j = 0; j < e; ++j) {
        uint32_t ny = 1u, dy = 1u;
        const uint32_t yj = y_miss[j];
        for (uint32_t k = 0; k < e; ++k) {
            ny = gf32_mul_ref(ny, x_rep[k] ^ yj);
            if (k != j) dy = gf32_mul_ref(dy, yj ^ y_miss[k]);
        }
        yf_out[j] = gf32_mul_ref(ny, gf32_inv_ref(dy));
    }
}

void compute_cauchy_factors_tail(
    const uint32_t* x_rep,
    const uint16_t* y_miss,
    uint32_t e,
    uint32_t tail_bytes,
    Wh3U128* xf_out,
    Wh3U128* yf_out) noexcept
{
    for (uint32_t i = 0; i < e; ++i) {
        Wh3U128 nx = Wh3U128::from_u64(1ULL);
        Wh3U128 dx = Wh3U128::from_u64(1ULL);
        const Wh3U128 xi = Wh3U128::from_u64(x_rep[i]);
        for (uint32_t k = 0; k < e; ++k) {
            nx = wh3_tail_mul(nx, xi ^ Wh3U128::from_u64(y_miss[k]), tail_bytes);
            if (k != i) dx = wh3_tail_mul(dx, xi ^ Wh3U128::from_u64(x_rep[k]), tail_bytes);
        }
        xf_out[i] = wh3_tail_mul(nx, wh3_tail_inv(dx, tail_bytes), tail_bytes);
    }
    for (uint32_t j = 0; j < e; ++j) {
        Wh3U128 ny = Wh3U128::from_u64(1ULL);
        Wh3U128 dy = Wh3U128::from_u64(1ULL);
        const Wh3U128 yj = Wh3U128::from_u64(y_miss[j]);
        for (uint32_t k = 0; k < e; ++k) {
            ny = wh3_tail_mul(ny, Wh3U128::from_u64(x_rep[k]) ^ yj, tail_bytes);
            if (k != j) dy = wh3_tail_mul(dy, yj ^ Wh3U128::from_u64(y_miss[k]), tail_bytes);
        }
        yf_out[j] = wh3_tail_mul(ny, wh3_tail_inv(dy, tail_bytes), tail_bytes);
    }
}

// 2D `(row_blk4, strip256)` parallel GEMM dispatcher (saturates 63T on both Decode and emit_repair_batch!)
struct R0Matmul2DCtx {
    const Wh3KernelTable* ker;
    uint8_t* const*       dst_ptrs;
    const uint8_t* const* src_ptrs;
    const void*           coeffs;      // uint8_t*, uint16_t*, or uint32_t* [n_rows * n_cols]
    uint32_t              n_rows;
    uint32_t              n_cols;
    uint32_t              elem_bytes;  // 1, 2, or 4
    uint32_t              tower_bytes;
    uint32_t              num_row_blks;
    uint32_t              num_strips;
    uint32_t              total_tasks;
    uint32_t              active_workers;
};

void r0_matmul_2d_worker(void* vctx, uint32_t worker_id) noexcept {
    const auto* ctx = static_cast<const R0Matmul2DCtx*>(vctx);
    for (uint32_t tid = worker_id; tid < ctx->total_tasks; tid += ctx->active_workers) {
        const uint32_t rb    = tid / ctx->num_strips;
        const uint32_t sidx  = tid % ctx->num_strips;
        const uint32_t r0    = rb * 4u;
        const uint32_t blk_r = (ctx->n_rows - r0 > 4u) ? 4u : (ctx->n_rows - r0);
        const size_t   off   = static_cast<size_t>(sidx) * 256u;
        const size_t   len   = (ctx->tower_bytes - off > 256u) ? 256u : (ctx->tower_bytes - off);
        uint8_t* const* dp   = ctx->dst_ptrs + r0;

        if (ctx->elem_bytes == 1u) {
            const auto* cf = static_cast<const uint8_t*>(ctx->coeffs) + static_cast<size_t>(r0) * ctx->n_cols;
            ctx->ker->r0_gf8_matmul(dp, off, ctx->src_ptrs, off, cf, blk_r, ctx->n_cols, len);
        } else if (ctx->elem_bytes == 2u) {
            const auto* cf = static_cast<const uint16_t*>(ctx->coeffs) + static_cast<size_t>(r0) * ctx->n_cols;
            ctx->ker->r0_gf16_matmul(dp, off, ctx->src_ptrs, off, cf, blk_r, ctx->n_cols, len);
        } else {
            const auto* cf = static_cast<const uint32_t*>(ctx->coeffs) + static_cast<size_t>(r0) * ctx->n_cols;
            ctx->ker->r0_gf32_matmul(dp, off, ctx->src_ptrs, off, cf, blk_r, ctx->n_cols, len);
        }
    }
}

void dispatch_r0_matmul(
    const Wh3KernelTable& ker,
    const WirehairV3Exec& exec,
    uint8_t* const* dst_ptrs,
    const uint8_t* const* src_ptrs,
    const void* coeffs,
    uint32_t n_rows,
    uint32_t n_cols,
    uint32_t elem_bytes,
    uint32_t tower_bytes) noexcept
{
    if (n_rows == 0u || tower_bytes == 0u) return;
    const uint32_t num_row_blks = (n_rows + 3u) / 4u;
    const uint32_t num_strips   = (tower_bytes + 255u) / 256u;
    const uint32_t total_tasks  = num_row_blks * num_strips;

    if (exec.parallel_for != nullptr && exec.max_workers > 1u && total_tasks > 1u) {
        const uint32_t W = (total_tasks < exec.max_workers) ? total_tasks : exec.max_workers;
        R0Matmul2DCtx ctx{
            &ker, dst_ptrs, src_ptrs, coeffs, n_rows, n_cols,
            elem_bytes, tower_bytes, num_row_blks, num_strips, total_tasks, W
        };
        exec.parallel_for(exec.exec_ctx, W, r0_matmul_2d_worker, &ctx);
        return;
    }

    if (elem_bytes == 1u) {
        ker.r0_gf8_matmul(dst_ptrs, 0u, src_ptrs, 0u, static_cast<const uint8_t*>(coeffs), n_rows, n_cols, tower_bytes);
    } else if (elem_bytes == 2u) {
        ker.r0_gf16_matmul(dst_ptrs, 0u, src_ptrs, 0u, static_cast<const uint16_t*>(coeffs), n_rows, n_cols, tower_bytes);
    } else {
        ker.r0_gf32_matmul(dst_ptrs, 0u, src_ptrs, 0u, static_cast<const uint32_t*>(coeffs), n_rows, n_cols, tower_bytes);
    }
}

// Strip-parallel merged-matrix worker when `n_alias > 0` repairs are parked in `output_blocks` (`slot < K`):
// Snapshots only the aliased repair bytes for `[off, off + len)` into a `4.5 KiB` L1D stack buffer before writing `miss_dst_ptrs`!
struct R0AliasedStripCtx {
    const Wh3KernelTable* ker;
    const R0DecoderState* st;
    const void*           M_merged;
    uint32_t              K;
    uint32_t              e;
    uint32_t              elem_bytes;
    uint32_t              tower_bytes;
    uint32_t              strip_cap;
    uint32_t              num_strips;
    uint32_t              active_workers;
};

#if defined(__GNUC__) || defined(__clang__)
__attribute__((noinline))
#endif
void r0_aliased_strip_worker(void* vctx, uint32_t worker_id) noexcept {
    const auto* ctx = static_cast<const R0AliasedStripCtx*>(vctx);
    const R0DecoderState* st = ctx->st;
    const uint32_t K = ctx->K;
    const uint32_t e = ctx->e;

    alignas(64) uint8_t alias_buf[8192]; // 8.0 KiB L1D stack!
    const uint8_t* local_src_ptrs[288];  // 2.25 KiB stack!
    uint16_t alias_cols[288];
    uint32_t n_al = 0u;
    for (uint32_t c = 0; c < K; ++c) {
        const bool is_aliased = (c < e)
            ? (st->rep_slots[c] < K)
            : (st->surv_slots[c - e] < K && st->surv_slots[c - e] != st->surv_ids[c - e]);
        if (is_aliased) {
            local_src_ptrs[c] = alias_buf + static_cast<size_t>(n_al) * ctx->strip_cap;
            alias_cols[n_al++] = static_cast<uint16_t>(c);
        }
    }

    for (uint32_t sidx = worker_id; sidx < ctx->num_strips; sidx += ctx->active_workers) {
        const size_t off = static_cast<size_t>(sidx) * ctx->strip_cap;
        const size_t len = (ctx->tower_bytes - off > ctx->strip_cap) ? ctx->strip_cap : (ctx->tower_bytes - off);

        for (uint32_t c = 0; c < K; ++c) {
            local_src_ptrs[c] = st->all_src_ptrs[c] + off;
        }
        for (uint32_t a = 0; a < n_al; ++a) {
            const uint32_t c  = alias_cols[a];
            uint8_t* dst_save = alias_buf + static_cast<size_t>(a) * ctx->strip_cap;
            std::memcpy(dst_save, st->all_src_ptrs[c] + off, len);
            local_src_ptrs[c] = dst_save;
        }

        if (ctx->elem_bytes == 1u) {
            ctx->ker->r0_gf8_matmul(st->miss_dst_ptrs, off, local_src_ptrs, 0u, static_cast<const uint8_t*>(ctx->M_merged), e, K, len);
        } else if (ctx->elem_bytes == 2u) {
            ctx->ker->r0_gf16_matmul(st->miss_dst_ptrs, off, local_src_ptrs, 0u, static_cast<const uint16_t*>(ctx->M_merged), e, K, len);
        } else {
            ctx->ker->r0_gf32_matmul(st->miss_dst_ptrs, off, local_src_ptrs, 0u, static_cast<const uint32_t*>(ctx->M_merged), e, K, len);
        }
    }
}

inline uint32_t r0_choose_alias_strip_cap(uint32_t n_alias) noexcept {
    if (n_alias <= 16u)  return 512u; // 16 * 512 = 8,192 B (covers K=64 L50 max_extra=16 where n_alias=16 -> only 3 calls!)
    if (n_alias <= 32u)  return 256u; // 32 * 256 = 8,192 B
    if (n_alias <= 64u)  return 128u; // 64 * 128 = 8,192 B
    if (n_alias <= 128u) return 64u;  // 128 * 64 = 8,192 B
    return 28u;                       // 288 * 28 = 8,064 B <= 8,192 B (multiple of 4B for GF32!)
}

void dispatch_r0_merged_solve(
    const Wh3KernelTable& ker,
    const WirehairV3Exec& exec,
    const R0DecoderState* st,
    const void* M_merged,
    uint32_t K,
    uint32_t e,
    uint32_t n_alias,
    uint32_t elem_bytes,
    uint32_t tower_bytes) noexcept
{
    if (n_alias == 0u) {
        dispatch_r0_matmul(ker, exec, st->miss_dst_ptrs, st->all_src_ptrs, M_merged, e, K, elem_bytes, tower_bytes);
        return;
    }
    const uint32_t strip_cap  = r0_choose_alias_strip_cap(n_alias);
    const uint32_t num_strips = (tower_bytes + strip_cap - 1u) / strip_cap;
    const uint32_t W = (exec.parallel_for != nullptr && exec.max_workers > 1u && num_strips > 1u)
        ? ((num_strips < exec.max_workers) ? num_strips : exec.max_workers)
        : 1u;
    R0AliasedStripCtx actx{&ker, st, M_merged, K, e, elem_bytes, tower_bytes, strip_cap, num_strips, W};
    if (W > 1u) {
        exec.parallel_for(exec.exec_ctx, W, r0_aliased_strip_worker, &actx);
    } else {
        r0_aliased_strip_worker(&actx, 0u);
    }
}

// 2D parallel `emit_repair_batch` worker (computes Cauchy coefficients on stack per 4-row block, 0 arena memory!)
struct R0EmitBatch2DCtx {
    const Wh3EncoderBase* enc;
    const uint8_t* const* src_ptrs;
    const uint32_t*       repair_ids;
    void* const*          repairs_out;
    uint32_t              count;
    uint32_t              tower_bytes;
    uint32_t              tail_bytes;
    uint32_t              num_row_blks;
    uint32_t              num_strips;
    uint32_t              total_tasks;
    uint32_t              active_workers;
};

void r0_emit_batch_rows_strip(
    const Wh3EncoderBase* enc,
    const uint8_t* const* src_ptrs,
    const uint32_t* repair_ids,
    void* const* repairs_out,
    uint32_t r0,
    uint32_t blk_r,
    size_t off,
    size_t len) noexcept
{
    const uint32_t K = enc->K;
    const Wh3KernelTable& ker = *enc->kernels;
    uint8_t* dst_blk[32];
    uint32_t max_lbl = K - 1u;
    for (uint32_t r = 0; r < blk_r; ++r) {
        dst_blk[r] = static_cast<uint8_t*>(repairs_out[r0 + r]);
        if (repair_ids[r0 + r] > max_lbl) max_lbl = repair_ids[r0 + r];
    }

    uint32_t coeffs_buf[8u * 288u]; // 9.2 KiB stack (holds 32 rows GF8, 16 rows GF16, or 8 rows GF32!)
    if (max_lbl < 256u) {
        auto* cf = reinterpret_cast<uint8_t*>(coeffs_buf);
        for (uint32_t r = 0; r < blk_r; ++r) {
            const uint8_t xr = static_cast<uint8_t>(repair_ids[r0 + r]);
            uint8_t* crow = cf + static_cast<size_t>(r) * K;
            for (uint32_t c = 0; c < K; ++c) {
                crow[c] = WH3_GF8_TAB.inv[static_cast<uint8_t>(xr ^ static_cast<uint8_t>(c))];
            }
        }
        ker.r0_gf8_matmul(dst_blk, off, src_ptrs, off, cf, blk_r, K, len);
    } else if (max_lbl < 65536u) {
        auto* cf = reinterpret_cast<uint16_t*>(coeffs_buf);
        for (uint32_t sub = 0; sub < blk_r; sub += 16u) {
            const uint32_t sr = (blk_r - sub > 16u) ? 16u : (blk_r - sub);
            for (uint32_t r = 0; r < sr; ++r) {
                const uint16_t xr = static_cast<uint16_t>(repair_ids[r0 + sub + r]);
                uint16_t* crow = cf + static_cast<size_t>(r) * K;
                for (uint32_t c = 0; c < K; ++c) {
                    crow[c] = gf16_inv_ref(static_cast<uint16_t>(xr ^ static_cast<uint16_t>(c)));
                }
            }
            ker.r0_gf16_matmul(dst_blk + sub, off, src_ptrs, off, cf, sr, K, len);
        }
    } else {
        uint32_t* cf = coeffs_buf;
        for (uint32_t sub = 0; sub < blk_r; sub += 8u) {
            const uint32_t sr = (blk_r - sub > 8u) ? 8u : (blk_r - sub);
            for (uint32_t r = 0; r < sr; ++r) {
                const uint32_t xr = repair_ids[r0 + sub + r];
                uint32_t* crow = cf + static_cast<size_t>(r) * K;
                for (uint32_t c = 0; c < K; ++c) {
                    crow[c] = gf32_inv_ref(xr ^ c);
                }
            }
            ker.r0_gf32_matmul(dst_blk + sub, off, src_ptrs, off, cf, sr, K, len);
        }
    }
}

void r0_emit_batch_2d_worker(void* vctx, uint32_t worker_id) noexcept {
    const auto* ctx = static_cast<const R0EmitBatch2DCtx*>(vctx);
    for (uint32_t tid = worker_id; tid < ctx->total_tasks; tid += ctx->active_workers) {
        const uint32_t rb    = tid / ctx->num_strips;
        const uint32_t sidx  = tid % ctx->num_strips;
        const uint32_t r0    = rb * 4u;
        const uint32_t blk_r = (ctx->count - r0 > 4u) ? 4u : (ctx->count - r0);
        const size_t   off   = static_cast<size_t>(sidx) * 256u;
        const size_t   len   = (ctx->tower_bytes - off > 256u) ? 256u : (ctx->tower_bytes - off);
        r0_emit_batch_rows_strip(ctx->enc, ctx->src_ptrs, ctx->repair_ids, ctx->repairs_out, r0, blk_r, off, len);
    }
}

// L1D-resident 2-step strip worker (`e <= 32, S <= 4096`): uses 8 KiB L1D stack syndrome buffer (0 O(e^2 * n_surv) matrix multiply, 0 output_blocks aliasing!)
struct R0SmallEStripCtx {
    Wh3DecoderBase* dec;
    R0DecoderState* st;
    const void*     c_inv;
    const void*     c_surv;
    uint32_t        e;
    uint32_t        n_surv;
    uint32_t        elem_bytes;
    uint32_t        tower_bytes;
    uint32_t        num_strips;
    uint32_t        active_workers;
};

#if defined(__GNUC__) || defined(__clang__)
__attribute__((noinline))
#endif
void r0_small_e_strip_worker(void* vctx, uint32_t worker_id) noexcept {
    const auto* ctx = static_cast<const R0SmallEStripCtx*>(vctx);
    const Wh3KernelTable& ker = *ctx->dec->kernels;
    const uint32_t e      = ctx->e;
    const uint32_t n_surv = ctx->n_surv;

    alignas(64) uint8_t syn_local[5u * 256u]; // 1,280 B L1D stack!
    uint8_t*       syn_dst_ptrs[5];
    const uint8_t* syn_src_ptrs[5];
    for (uint32_t i = 0; i < e; ++i) {
        syn_dst_ptrs[i] = syn_local + i * 256u;
        syn_src_ptrs[i] = syn_local + i * 256u;
    }
    const uint8_t* const* rep_ptrs  = ctx->st->all_src_ptrs;
    const uint8_t* const* surv_ptrs = ctx->st->all_src_ptrs + e;

    for (uint32_t sidx = worker_id; sidx < ctx->num_strips; sidx += ctx->active_workers) {
        const size_t off = static_cast<size_t>(sidx) * 256u;
        const size_t len = (ctx->tower_bytes - off > 256u) ? 256u : (ctx->tower_bytes - off);

        if (n_surv > 0u) {
            if (ctx->elem_bytes == 1u) {
                ker.r0_gf8_matmul(syn_dst_ptrs, 0u, surv_ptrs, off, static_cast<const uint8_t*>(ctx->c_surv), e, n_surv, len);
            } else if (ctx->elem_bytes == 2u) {
                ker.r0_gf16_matmul(syn_dst_ptrs, 0u, surv_ptrs, off, static_cast<const uint16_t*>(ctx->c_surv), e, n_surv, len);
            } else {
                ker.r0_gf32_matmul(syn_dst_ptrs, 0u, surv_ptrs, off, static_cast<const uint32_t*>(ctx->c_surv), e, n_surv, len);
            }
            for (uint32_t i = 0; i < e; ++i) {
                ker.xor_buf(syn_dst_ptrs[i], rep_ptrs[i] + off, len);
            }
        } else {
            for (uint32_t i = 0; i < e; ++i) {
                std::memcpy(syn_dst_ptrs[i], rep_ptrs[i] + off, len);
            }
        }

        if (ctx->elem_bytes == 1u) {
            ker.r0_gf8_matmul(ctx->st->miss_dst_ptrs, off, syn_src_ptrs, 0u, static_cast<const uint8_t*>(ctx->c_inv), e, e, len);
        } else if (ctx->elem_bytes == 2u) {
            ker.r0_gf16_matmul(ctx->st->miss_dst_ptrs, off, syn_src_ptrs, 0u, static_cast<const uint16_t*>(ctx->c_inv), e, e, len);
        } else {
            ker.r0_gf32_matmul(ctx->st->miss_dst_ptrs, off, syn_src_ptrs, 0u, static_cast<const uint32_t*>(ctx->c_inv), e, e, len);
        }
    }
}

} // namespace

bool wh3_r0_encoder_layout(
    uint32_t /*K*/,
    uint32_t S,
    Wh3Arena* arena,
    Wh3EncoderBase* enc,
    size_t& total_bytes) noexcept
{
    R0EncoderState* st = nullptr;
    if (!Wh3Arena::add_bytes_checked(total_bytes, 1u, sizeof(R0EncoderState))) return false;
    if (arena != nullptr) {
        st = arena->alloc_array<R0EncoderState>(1u);
        if (!st) return false;
    }
    if (!Wh3Arena::add_bytes_checked(total_bytes, S, 1u)) return false;
    if (arena != nullptr) {
        st->pad_last = arena->alloc_array<uint8_t>(S);
        if (!st->pad_last) return false;
        enc->regime_state = st;
    }
    return true;
}

WirehairV3Result wh3_r0_encoder_encode(Wh3EncoderBase* enc) noexcept {
    auto* st = static_cast<R0EncoderState*>(enc->regime_state);
    wh3_prepare_encoder_last_block(enc, st->pad_last);
    enc->encoded_ready = true;
    return WirehairV3_Success;
}

WirehairV3Result wh3_r0_encoder_emit_repair(const Wh3EncoderBase* enc, uint32_t repair_id, uint8_t* out) noexcept {
    const auto* st = static_cast<const R0EncoderState*>(enc->regime_state);
    const Wh3KernelTable& ker = *enc->kernels;
    const uint32_t K = enc->K;
    const uint32_t S = enc->block_bytes;
    uint32_t tower_bytes = 0u, tail_bytes = 0u;
    r0_split_bytes(S, tower_bytes, tail_bytes);

    const uint8_t* pad_last = st->pad_last;
    const uint8_t* src_ptrs[288];
    for (uint32_t c = 0; c < K; ++c) {
        src_ptrs[c] = wh3_encoder_source_block_ptr(enc, c, pad_last);
    }

    const uint32_t max_lbl = (repair_id > (K - 1u)) ? repair_id : (K - 1u);
    if (tower_bytes > 0u) {
        uint8_t* dst1[1] = {out};
        uint32_t coeffs_buf[288];
        if (max_lbl < 256u) {
            auto* cf = reinterpret_cast<uint8_t*>(coeffs_buf);
            const uint8_t xr = static_cast<uint8_t>(repair_id);
            for (uint32_t c = 0; c < K; ++c) {
                cf[c] = WH3_GF8_TAB.inv[static_cast<uint8_t>(xr ^ static_cast<uint8_t>(c))];
            }
            ker.r0_gf8_matmul(dst1, 0u, src_ptrs, 0u, cf, 1u, K, tower_bytes);
        } else if (max_lbl < 65536u) {
            auto* cf = reinterpret_cast<uint16_t*>(coeffs_buf);
            const uint16_t xr = static_cast<uint16_t>(repair_id);
            for (uint32_t c = 0; c < K; ++c) {
                cf[c] = gf16_inv_ref(static_cast<uint16_t>(xr ^ static_cast<uint16_t>(c)));
            }
            ker.r0_gf16_matmul(dst1, 0u, src_ptrs, 0u, cf, 1u, K, tower_bytes);
        } else {
            uint32_t* cf = coeffs_buf;
            for (uint32_t c = 0; c < K; ++c) {
                cf[c] = gf32_inv_ref(repair_id ^ c);
            }
            ker.r0_gf32_matmul(dst1, 0u, src_ptrs, 0u, cf, 1u, K, tower_bytes);
        }
    }

    if (tail_bytes > 0u) {
        Wh3U128 acc{};
        for (uint32_t c = 0; c < K; ++c) {
            const Wh3U128 sv = wh3_tail_load(src_ptrs[c] + tower_bytes, tail_bytes);
            if (!sv.is_zero()) {
                const Wh3U128 coeff = wh3_tail_inv(Wh3U128::from_u64(repair_id ^ c), tail_bytes);
                acc ^= wh3_tail_mul(coeff, sv, tail_bytes);
            }
        }
        wh3_tail_store(out + tower_bytes, acc, tail_bytes);
    }
    return WirehairV3_Success;
}

WirehairV3Result wh3_r0_encoder_emit_repair_batch(
    const Wh3EncoderBase* enc,
    const uint32_t* repair_ids,
    void* const* repairs_out,
    uint32_t count) noexcept
{
    if (count == 1u) {
        return wh3_r0_encoder_emit_repair(enc, repair_ids[0], static_cast<uint8_t*>(repairs_out[0]));
    }
    const auto* st = static_cast<const R0EncoderState*>(enc->regime_state);
    const uint32_t K = enc->K;
    const uint32_t S = enc->block_bytes;
    uint32_t tower_bytes = 0u, tail_bytes = 0u;
    r0_split_bytes(S, tower_bytes, tail_bytes);

    const uint8_t* src_ptrs[288];
    for (uint32_t c = 0; c < K; ++c) {
        src_ptrs[c] = wh3_encoder_source_block_ptr(enc, c, st->pad_last);
    }

    if (tower_bytes > 0u) {
        const uint32_t num_row_blks = (count + 3u) / 4u;
        const uint32_t num_strips   = (tower_bytes + 255u) / 256u;
        const uint32_t total_tasks  = num_row_blks * num_strips;

        if (enc->exec.parallel_for != nullptr && enc->exec.max_workers > 1u && total_tasks > 1u) {
            const uint32_t W = (total_tasks < enc->exec.max_workers) ? total_tasks : enc->exec.max_workers;
            R0EmitBatch2DCtx ctx{
                enc, src_ptrs, repair_ids, repairs_out, count,
                tower_bytes, tail_bytes, num_row_blks, num_strips, total_tasks, W
            };
            enc->exec.parallel_for(enc->exec.exec_ctx, W, r0_emit_batch_2d_worker, &ctx);
        } else {
            for (uint32_t r0 = 0; r0 < count; r0 += 32u) {
                const uint32_t blk_r = (count - r0 > 32u) ? 32u : (count - r0);
                r0_emit_batch_rows_strip(enc, src_ptrs, repair_ids, repairs_out, r0, blk_r, 0u, tower_bytes);
            }
        }
    }

    if (tail_bytes > 0u) {
        Wh3U128 src_tails[288];
        for (uint32_t c = 0; c < K; ++c) {
            src_tails[c] = wh3_tail_load(src_ptrs[c] + tower_bytes, tail_bytes);
        }
        for (uint32_t i = 0; i < count; ++i) {
            const uint32_t rid = repair_ids[i];
            Wh3U128 acc{};
            for (uint32_t c = 0; c < K; ++c) {
                if (!src_tails[c].is_zero()) {
                    const Wh3U128 coeff = wh3_tail_inv(Wh3U128::from_u64(rid ^ c), tail_bytes);
                    acc ^= wh3_tail_mul(coeff, src_tails[c], tail_bytes);
                }
            }
            wh3_tail_store(static_cast<uint8_t*>(repairs_out[i]) + tower_bytes, acc, tail_bytes);
        }
    }
    return WirehairV3_Success;
}

bool wh3_r0_decoder_layout(
    uint32_t K,
    uint32_t /*S*/,
    uint32_t /*max_extra*/,
    uint32_t /*max_workers*/,
    Wh3Arena* arena,
    Wh3DecoderBase* dec,
    size_t& total_bytes) noexcept
{
    // Worker-count-independent field-sized R0 arena (`1T == 63T`, <= 33.2 KiB / 1.369x at K=64, S=1408!):
    R0DecoderState* st = nullptr;
    if (!Wh3Arena::add_bytes_checked(total_bytes, 1u, sizeof(R0DecoderState))) return false;
    if (arena != nullptr) {
        st = arena->alloc_array<R0DecoderState>(1u);
        if (!st) return false;
    }

    // Pack all 9 per-column metadata arrays contiguously in decreasing alignment order (8B -> 4B -> 2B):
    const size_t meta_bytes = Wh3Arena::align_up(
        2u * static_cast<size_t>(K) * sizeof(void*) +
        3u * static_cast<size_t>(K) * sizeof(uint32_t) +
        4u * static_cast<size_t>(K) * sizeof(uint16_t), 64u);
    if (!Wh3Arena::add_bytes_checked(total_bytes, meta_bytes, 1u)) return false;
    if (arena != nullptr) {
        auto* mp = arena->alloc_array<uint8_t>(meta_bytes);
        if (!mp) return false;
        size_t cur = 0u;
        st->all_src_ptrs  = reinterpret_cast<const uint8_t**>(mp + cur); cur += static_cast<size_t>(K) * sizeof(void*);
        st->miss_dst_ptrs = reinterpret_cast<uint8_t**>(mp + cur);       cur += static_cast<size_t>(K) * sizeof(void*);
        st->rep_ids       = reinterpret_cast<uint32_t*>(mp + cur);       cur += static_cast<size_t>(K) * sizeof(uint32_t);
        st->xf_u32        = reinterpret_cast<uint32_t*>(mp + cur);       cur += static_cast<size_t>(K) * sizeof(uint32_t);
        st->yf_u32        = reinterpret_cast<uint32_t*>(mp + cur);       cur += static_cast<size_t>(K) * sizeof(uint32_t);
        st->miss_ids      = reinterpret_cast<uint16_t*>(mp + cur);       cur += static_cast<size_t>(K) * sizeof(uint16_t);
        st->surv_ids      = reinterpret_cast<uint16_t*>(mp + cur);       cur += static_cast<size_t>(K) * sizeof(uint16_t);
        st->surv_slots    = reinterpret_cast<uint16_t*>(mp + cur);       cur += static_cast<size_t>(K) * sizeof(uint16_t);
        st->rep_slots     = reinterpret_cast<uint16_t*>(mp + cur);
    }

    // Compact merged Cauchy matrix & S-TAIL scratch:
    //   - Holds full untiled GF8 `M_merged[e*K] + C_surv[e*n_surv]` (5,120 B at K=64 -> 6,144 B cap!)
    //   - Also >= `3 * K * sizeof(Wh3U128)` (3,072 B at K=64; 13,776 B at K=287) for rank-1 S-TAIL!
    const size_t kk = static_cast<size_t>(K) * K;
    size_t mat_bytes = kk + (kk >> 2) + 1024u;
    const size_t min_tail_bytes = 3u * static_cast<size_t>(K) * sizeof(Wh3U128);
    if (mat_bytes < min_tail_bytes) mat_bytes = min_tail_bytes;
    mat_bytes = Wh3Arena::align_up(mat_bytes, 64u);

    if (!Wh3Arena::add_bytes_checked(total_bytes, mat_bytes, 1u)) return false;
    if (arena != nullptr) {
        st->mat_scratch       = arena->alloc_array<uint8_t>(mat_bytes);
        st->mat_scratch_bytes = mat_bytes;
        if (!st->mat_scratch) return false;
        if (dec != nullptr) dec->regime_state = st;
    }
    return true;
}

WirehairV3Result wh3_r0_decoder_solve(Wh3DecoderBase* dec) noexcept {
    if (dec->committed_count < dec->K) return WirehairV3_NeedMore;
    auto* st = static_cast<R0DecoderState*>(dec->regime_state);
    const Wh3KernelTable& ker = *dec->kernels;
    const uint32_t K = dec->K;
    const uint32_t S = dec->block_bytes;

    uint32_t e = 0u, n_surv = 0u;
    for (uint32_t c = 0; c < K; ++c) {
        if ((dec->sys_received_bits[c >> 6] >> (c & 63u)) & 1ULL) {
            st->surv_ids[n_surv]   = static_cast<uint16_t>(c);
            st->surv_slots[n_surv] = static_cast<uint16_t>(c);
            ++n_surv;
        } else {
            st->miss_ids[e++] = static_cast<uint16_t>(c);
        }
    }
    if (e == 0u) {
        dec->decoded_ready = true;
        return WirehairV3_Success;
    }
    if (dec->displaced_count > 0u) {
        for (uint32_t r = 0; r < dec->committed_count; ++r) {
            const uint32_t pid = dec->rx_ids[r];
            if (pid < K && dec->rx_slots[r] != pid) {
                for (uint32_t s = 0; s < n_surv; ++s) {
                    if (st->surv_ids[s] == pid) {
                        st->surv_slots[s] = static_cast<uint16_t>(dec->rx_slots[r]);
                        break;
                    }
                }
            }
        }
    }

    uint32_t n_rep = 0u;
    uint32_t max_lbl = K - 1u;
    for (uint32_t r = 0; r < dec->committed_count && n_rep < e; ++r) {
        const uint32_t pid = dec->rx_ids[r];
        if (pid >= K) {
            st->rep_ids[n_rep]   = pid;
            st->rep_slots[n_rep] = static_cast<uint16_t>(dec->rx_slots[r]);
            if (pid > max_lbl) max_lbl = pid;
            ++n_rep;
        }
    }
    if (n_rep < e) return WirehairV3_NeedMore;

    uint32_t n_alias = 0u;
    for (uint32_t i = 0; i < e; ++i) {
        st->all_src_ptrs[i]  = r0_dec_slot_ptr(dec, st->rep_slots[i]);
        st->miss_dst_ptrs[i] = dec->output_blocks + static_cast<size_t>(st->miss_ids[i]) * S;
        if (st->rep_slots[i] < K) ++n_alias;
    }
    for (uint32_t s = 0; s < n_surv; ++s) {
        st->all_src_ptrs[e + s] = r0_dec_slot_ptr(dec, st->surv_slots[s]);
        if (st->surv_slots[s] < K && st->surv_slots[s] != st->surv_ids[s]) ++n_alias;
    }

    uint32_t tower_bytes = 0u, tail_bytes = 0u;
    r0_split_bytes(S, tower_bytes, tail_bytes);

    if (tower_bytes > 0u) {
        const uint32_t elem_bytes = (max_lbl < 256u) ? 1u : ((max_lbl < 65536u) ? 2u : 4u);
        const bool use_hw_gf8_merged = (e >= 6u && elem_bytes == 1u && ker.r0_gf8_build_merged_cauchy != nullptr);
        if (!use_hw_gf8_merged) {
            compute_cauchy_factors_tower(st->rep_ids, st->miss_ids, e, max_lbl, st->xf_u32, st->yf_u32);
        }

        // Fastpath A (e <= 5): 2-step strip evaluation with 1.25 KiB L1D stack syndrome buffer (0 O(e^2 K) setup!)
        if (e <= 5u) {
            uint8_t* c_inv_buf  = st->mat_scratch;
            uint8_t* c_surv_buf = st->mat_scratch + Wh3Arena::align_up(static_cast<size_t>(e) * e * elem_bytes, 16u);
            if (elem_bytes == 1u) {
                for (uint32_t j = 0; j < e; ++j) {
                    const uint32_t lg_yf = st->yf_u32[j] >> 8;
                    const uint8_t  yj    = static_cast<uint8_t>(st->miss_ids[j]);
                    for (uint32_t i = 0; i < e; ++i) {
                        const uint32_t lg_xf = st->xf_u32[i] >> 8;
                        uint32_t s = lg_yf + lg_xf + (255u - WH3_GF8_TAB.log[static_cast<uint8_t>(st->rep_ids[i]) ^ yj]);
                        if (s >= 510u) s -= 510u;
                        c_inv_buf[j * e + i] = WH3_GF8_TAB.exp[s];
                    }
                }
                for (uint32_t i = 0; i < e; ++i) {
                    const uint8_t xr = static_cast<uint8_t>(st->rep_ids[i]);
                    for (uint32_t s = 0; s < n_surv; ++s) {
                        c_surv_buf[i * n_surv + s] = WH3_GF8_TAB.inv[xr ^ static_cast<uint8_t>(st->surv_ids[s])];
                    }
                }
            } else if (elem_bytes == 2u) {
                auto* ci = reinterpret_cast<uint16_t*>(c_inv_buf);
                auto* cs = reinterpret_cast<uint16_t*>(c_surv_buf);
                for (uint32_t j = 0; j < e; ++j) {
                    const uint16_t yf = static_cast<uint16_t>(st->yf_u32[j]);
                    const uint16_t yj = st->miss_ids[j];
                    for (uint32_t i = 0; i < e; ++i) {
                        const uint16_t xf = static_cast<uint16_t>(st->xf_u32[i]);
                        ci[j * e + i] = gf16_mul_ref(gf16_mul_ref(yf, xf), gf16_inv_ref(static_cast<uint16_t>(st->rep_ids[i]) ^ yj));
                    }
                }
                for (uint32_t i = 0; i < e; ++i) {
                    const uint16_t xr = static_cast<uint16_t>(st->rep_ids[i]);
                    for (uint32_t s = 0; s < n_surv; ++s) {
                        cs[i * n_surv + s] = gf16_inv_ref(xr ^ st->surv_ids[s]);
                    }
                }
            } else {
                auto* ci = reinterpret_cast<uint32_t*>(c_inv_buf);
                auto* cs = reinterpret_cast<uint32_t*>(c_surv_buf);
                for (uint32_t j = 0; j < e; ++j) {
                    const uint32_t yf = st->yf_u32[j];
                    const uint32_t yj = st->miss_ids[j];
                    for (uint32_t i = 0; i < e; ++i) {
                        const uint32_t xf = st->xf_u32[i];
                        ci[j * e + i] = gf32_mul_ref(gf32_mul_ref(yf, xf), gf32_inv_ref(st->rep_ids[i] ^ yj));
                    }
                }
                for (uint32_t i = 0; i < e; ++i) {
                    const uint32_t xr = st->rep_ids[i];
                    for (uint32_t s = 0; s < n_surv; ++s) {
                        cs[i * n_surv + s] = gf32_inv_ref(xr ^ st->surv_ids[s]);
                    }
                }
            }

            const uint32_t num_strips = (tower_bytes + 255u) / 256u;
            const uint32_t W = (dec->exec.parallel_for != nullptr && dec->exec.max_workers > 1u && num_strips > 1u)
                ? ((num_strips < dec->exec.max_workers) ? num_strips : dec->exec.max_workers)
                : 1u;
            R0SmallEStripCtx sctx{dec, st, c_inv_buf, c_surv_buf, e, n_surv, elem_bytes, tower_bytes, num_strips, W};
            if (W > 1u) {
                dec->exec.parallel_for(dec->exec.exec_ctx, W, r0_small_e_strip_worker, &sctx);
            } else {
                r0_small_e_strip_worker(&sctx, 0u);
            }
        }
        // Fastpath B (e >= 6, GF(2^8)): Full SIMD-built `e x K` Merged Cauchy Matrix `M_merged = [C_inv | C_inv * C_surv]`!
        else if (elem_bytes == 1u) {
            uint8_t* M_merged = st->mat_scratch;                              // [e * K]
            uint8_t* C_surv   = st->mat_scratch + static_cast<size_t>(e) * K; // [e * n_surv]
            if (use_hw_gf8_merged) {
                alignas(64) uint8_t scratch_3584b[3584];
                ker.r0_gf8_build_merged_cauchy(M_merged, C_surv, scratch_3584b, st->rep_ids, st->miss_ids, st->surv_ids, e, n_surv);
            } else {
                const uint8_t* csurv_ptrs[288];
                for (uint32_t i = 0; i < e; ++i) {
                    const uint8_t xr = static_cast<uint8_t>(st->rep_ids[i]);
                    uint8_t* srow    = C_surv + static_cast<size_t>(i) * n_surv;
                    csurv_ptrs[i]    = srow;
                    for (uint32_t s = 0; s < n_surv; ++s) {
                        srow[s] = WH3_GF8_TAB.inv[static_cast<uint8_t>(xr ^ static_cast<uint8_t>(st->surv_ids[s]))];
                    }
                }

                uint8_t cinv8[8u * 288u];
                uint8_t* g_dst8[8];
                for (uint32_t j0 = 0; j0 < e; j0 += 8u) {
                    const uint32_t blk_r = (e - j0 > 8u) ? 8u : (e - j0);
                    for (uint32_t r = 0; r < blk_r; ++r) {
                        const uint32_t j     = j0 + r;
                        const uint32_t lg_yf = st->yf_u32[j] >> 8;
                        const uint8_t  yj    = static_cast<uint8_t>(st->miss_ids[j]);
                        uint8_t* mrow        = M_merged + static_cast<size_t>(j) * K;
                        uint8_t* crow8       = cinv8 + static_cast<size_t>(r) * e;
                        for (uint32_t i = 0; i < e; ++i) {
                            const uint32_t lg_xf = st->xf_u32[i] >> 8;
                            uint32_t s = lg_yf + lg_xf + (255u - WH3_GF8_TAB.log[static_cast<uint8_t>(st->rep_ids[i]) ^ yj]);
                            if (s >= 510u) s -= 510u;
                            const uint8_t val = WH3_GF8_TAB.exp[s];
                            mrow[i]  = val;
                            crow8[i] = val;
                        }
                        g_dst8[r] = mrow + e;
                    }
                    if (n_surv > 0u) {
                        ker.r0_gf8_matmul(g_dst8, 0u, csurv_ptrs, 0u, cinv8, blk_r, e, n_surv);
                    }
                }
            }

            dispatch_r0_merged_solve(ker, dec->exec, st, M_merged, K, e, n_alias, 1u, tower_bytes);
        }
        // Fastpath C (e >= 6, GF(2^16) or GF(2^32)): Merged Cauchy Matrix inside `mat_scratch`!
        else {
            const size_t row_bytes = static_cast<size_t>(K) * elem_bytes;
            uint32_t batch_cap = static_cast<uint32_t>((st->mat_scratch_bytes / row_bytes) & ~size_t(3u));
            if (batch_cap < 4u) batch_cap = 4u;

            uint32_t c_surv_row[288]; // 1.15 KiB stack
            auto build_sub_matrix = [&](uint32_t j0, uint32_t b_rows) noexcept {
                if (elem_bytes == 2u) {
                    auto* M_sub = reinterpret_cast<uint16_t*>(st->mat_scratch);
                    std::memset(M_sub, 0, static_cast<size_t>(b_rows) * K * sizeof(uint16_t));
                    for (uint32_t r = 0; r < b_rows; ++r) {
                        const uint32_t j  = j0 + r;
                        const uint16_t yf = static_cast<uint16_t>(st->yf_u32[j]);
                        const uint16_t yj = st->miss_ids[j];
                        uint16_t* mrow    = M_sub + static_cast<size_t>(r) * K;
                        for (uint32_t i = 0; i < e; ++i) {
                            const uint16_t xf = static_cast<uint16_t>(st->xf_u32[i]);
                            mrow[i] = gf16_mul_ref(gf16_mul_ref(yf, xf), gf16_inv_ref(static_cast<uint16_t>(st->rep_ids[i]) ^ yj));
                        }
                    }
                    if (n_surv > 0u) {
                        for (uint32_t i = 0; i < e; ++i) {
                            const uint16_t xr = static_cast<uint16_t>(st->rep_ids[i]);
                            for (uint32_t s = 0; s < n_surv; ++s) {
                                c_surv_row[s] = gf16_inv_ref(xr ^ st->surv_ids[s]);
                            }
                            for (uint32_t r = 0; r < b_rows; ++r) {
                                uint16_t* mrow = M_sub + static_cast<size_t>(r) * K;
                                const uint16_t cij = mrow[i];
                                if (cij == 0u) continue;
                                for (uint32_t s = 0; s < n_surv; ++s) {
                                    mrow[e + s] ^= gf16_mul_ref(cij, static_cast<uint16_t>(c_surv_row[s]));
                                }
                            }
                        }
                    }
                } else {
                    auto* M_sub = reinterpret_cast<uint32_t*>(st->mat_scratch);
                    std::memset(M_sub, 0, static_cast<size_t>(b_rows) * K * sizeof(uint32_t));
                    for (uint32_t r = 0; r < b_rows; ++r) {
                        const uint32_t j  = j0 + r;
                        const uint32_t yf = st->yf_u32[j];
                        const uint32_t yj = st->miss_ids[j];
                        uint32_t* mrow    = M_sub + static_cast<size_t>(r) * K;
                        for (uint32_t i = 0; i < e; ++i) {
                            const uint32_t xf = st->xf_u32[i];
                            mrow[i] = gf32_mul_ref(gf32_mul_ref(yf, xf), gf32_inv_ref(st->rep_ids[i] ^ yj));
                        }
                    }
                    if (n_surv > 0u) {
                        for (uint32_t i = 0; i < e; ++i) {
                            const uint32_t xr = st->rep_ids[i];
                            for (uint32_t s = 0; s < n_surv; ++s) {
                                c_surv_row[s] = gf32_inv_ref(xr ^ st->surv_ids[s]);
                            }
                            for (uint32_t r = 0; r < b_rows; ++r) {
                                uint32_t* mrow = M_sub + static_cast<size_t>(r) * K;
                                const uint32_t cij = mrow[i];
                                if (cij == 0u) continue;
                                for (uint32_t s = 0; s < n_surv; ++s) {
                                    mrow[e + s] ^= gf32_mul_ref(cij, c_surv_row[s]);
                                }
                            }
                        }
                    }
                }
            };

            if (batch_cap >= e) {
                build_sub_matrix(0u, e);
                dispatch_r0_merged_solve(ker, dec->exec, st, st->mat_scratch, K, e, n_alias, elem_bytes, tower_bytes);
            } else if (n_alias == 0u) {
                for (uint32_t j0 = 0; j0 < e; j0 += batch_cap) {
                    const uint32_t b_rows = (e - j0 > batch_cap) ? batch_cap : (e - j0);
                    build_sub_matrix(j0, b_rows);
                    dispatch_r0_matmul(ker, dec->exec, st->miss_dst_ptrs + j0, st->all_src_ptrs, st->mat_scratch, b_rows, K, elem_bytes, tower_bytes);
                }
            } else {
                // Multi-batch with aliased repairs parked in `output_blocks`: strip-outer loop prevents cross-batch overwrite!
                auto run_multibatch_aliased = [&]()
#if defined(__GNUC__) || defined(__clang__)
                    __attribute__((noinline))
#endif
                {
                    const uint32_t strip_cap = r0_choose_alias_strip_cap(n_alias);
                    alignas(64) uint8_t alias_buf[8192];
                    const uint8_t* local_src_ptrs[288];
                    for (size_t off = 0u; off < tower_bytes; off += strip_cap) {
                        const size_t len = (tower_bytes - off > strip_cap) ? strip_cap : (tower_bytes - off);
                        size_t alias_off = 0u;
                        for (uint32_t c = 0; c < K; ++c) {
                            const bool is_aliased = (c < e)
                                ? (st->rep_slots[c] < K)
                                : (st->surv_slots[c - e] < K && st->surv_slots[c - e] != st->surv_ids[c - e]);
                            if (is_aliased) {
                                uint8_t* dst_save = alias_buf + alias_off;
                                std::memcpy(dst_save, st->all_src_ptrs[c] + off, len);
                                local_src_ptrs[c] = dst_save;
                                alias_off += strip_cap;
                            } else {
                                local_src_ptrs[c] = st->all_src_ptrs[c] + off;
                            }
                        }
                        for (uint32_t j0 = 0; j0 < e; j0 += batch_cap) {
                            const uint32_t b_rows = (e - j0 > batch_cap) ? batch_cap : (e - j0);
                            build_sub_matrix(j0, b_rows);
                            if (elem_bytes == 2u) {
                                ker.r0_gf16_matmul(st->miss_dst_ptrs + j0, off, local_src_ptrs, 0u, reinterpret_cast<const uint16_t*>(st->mat_scratch), b_rows, K, len);
                            } else {
                                ker.r0_gf32_matmul(st->miss_dst_ptrs + j0, off, local_src_ptrs, 0u, reinterpret_cast<const uint32_t*>(st->mat_scratch), b_rows, K, len);
                            }
                        }
                    }
                };
                run_multibatch_aliased();
            }
        }
    }

    if (tail_bytes > 0u) {
        auto* xf_tail    = reinterpret_cast<Wh3U128*>(st->mat_scratch);
        auto* yf_tail    = xf_tail + K;
        auto* scaled_syn = yf_tail + K;
        compute_cauchy_factors_tail(st->rep_ids, st->miss_ids, e, tail_bytes, xf_tail, yf_tail);

        for (uint32_t i = 0; i < e; ++i) {
            Wh3U128 syn = wh3_tail_load(st->all_src_ptrs[i] + tower_bytes, tail_bytes);
            const uint32_t xr = st->rep_ids[i];
            for (uint32_t s = 0; s < n_surv; ++s) {
                const uint32_t yc = st->surv_ids[s];
                const Wh3U128  sv = wh3_tail_load(st->all_src_ptrs[e + s] + tower_bytes, tail_bytes);
                if (!sv.is_zero()) {
                    const Wh3U128 coeff = wh3_tail_inv(Wh3U128::from_u64(xr ^ yc), tail_bytes);
                    syn ^= wh3_tail_mul(coeff, sv, tail_bytes);
                }
            }
            scaled_syn[i] = wh3_tail_mul(xf_tail[i], syn, tail_bytes);
        }
        for (uint32_t j = 0; j < e; ++j) {
            Wh3U128 acc{};
            const uint32_t yj = st->miss_ids[j];
            for (uint32_t i = 0; i < e; ++i) {
                if (!scaled_syn[i].is_zero()) {
                    const Wh3U128 cij_inv = wh3_tail_inv(Wh3U128::from_u64(st->rep_ids[i] ^ yj), tail_bytes);
                    acc ^= wh3_tail_mul(scaled_syn[i], cij_inv, tail_bytes);
                }
            }
            const Wh3U128 out_val = wh3_tail_mul(yf_tail[j], acc, tail_bytes);
            wh3_tail_store(st->miss_dst_ptrs[j] + tower_bytes, out_val, tail_bytes);
        }
    }

    dec->decoded_ready = true;
    return WirehairV3_Success;
}

} // namespace wirehair_v3
