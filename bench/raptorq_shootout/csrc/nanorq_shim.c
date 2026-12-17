#define _DEFAULT_SOURCE
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "nanorq_core.h"
#include "nanorq_ops.h"

extern struct oblas_impl nanorq_oblas;

const char *nrq_active_isa_name(void) {
  nanorq_core_init();
#if defined(__x86_64__) || defined(__i386__)
  __builtin_cpu_init();
  int has_avx512 = __builtin_cpu_supports("avx2") &&
                   __builtin_cpu_supports("avx512f") &&
                   __builtin_cpu_supports("avx512bw") &&
                   __builtin_cpu_supports("avx512dq") &&
                   __builtin_cpu_supports("avx512vl");
  if (has_avx512 && __builtin_cpu_supports("gfni")) {
    return "AVX512_GFNI";
  } else if (has_avx512) {
    return "AVX512";
  } else if (__builtin_cpu_supports("avx2") && __builtin_cpu_supports("gfni")) {
    return "AVX2_GFNI";
  } else if (__builtin_cpu_supports("avx2")) {
    return "AVX2";
  } else if (__builtin_cpu_supports("ssse3") && __builtin_cpu_supports("gfni")) {
    return "SSSE3_GFNI";
  } else if (__builtin_cpu_supports("ssse3")) {
    return "SSSE3";
  }
#elif defined(__aarch64__) || defined(__ARM_NEON)
  return "NEON";
#endif
  return "SCALAR";
}

size_t nrq_oblas_align_size(void) {
  nanorq_core_init();
  return nanorq_oblas.align_size;
}

typedef struct {
  uint32_t K;
  uint32_t T;
  uint32_t stride;
  uint32_t rows;
  uint32_t SH;
  size_t prep_len;
  size_t work_len;
  size_t sched_len;
  size_t matrix_bytes;
  size_t tight_work_bytes;
  nanorq_core rq;
  schedule S_enc;
  uint8_t *prep_mem;
  uint8_t *work_mem;
  uint8_t *sched_mem;
  uint8_t *D;
  uint8_t *tmp_row;
} nrq_enc_ctx;

nrq_enc_ctx *nrq_enc_create(uint32_t K, uint32_t T) {
  nanorq_core_init();
  nrq_enc_ctx *ctx = (nrq_enc_ctx *)calloc(1, sizeof(nrq_enc_ctx));
  if (!ctx)
    return NULL;

  ctx->K = K;
  ctx->T = T;
  if (!nanorq_core_encoder_new(K, 0, &ctx->rq)) {
    free(ctx);
    return NULL;
  }

  ctx->stride = nanorq_core_recommended_stride(T);
  if (ctx->stride == 0) {
    free(ctx);
    return NULL;
  }
  ctx->rows = nanorq_core_get_pc_rows(&ctx->rq);
  ctx->SH = nanorq_core_get_pc_genc_offset(&ctx->rq);
  ctx->prep_len = nanorq_core_calculate_prepare_memory(&ctx->rq);
  ctx->work_len = nanorq_core_calculate_work_memory(&ctx->rq);
  ctx->sched_len = ops_estimate_schedule_bytes(K);
  ctx->matrix_bytes = (size_t)ctx->rows * ctx->stride;

  size_t sched_alloc = ctx->sched_len * 2;
  ctx->prep_mem = (uint8_t *)malloc(ctx->prep_len);
  ctx->work_mem = (uint8_t *)malloc(ctx->work_len);
  ctx->sched_mem = (uint8_t *)malloc(sched_alloc);
  ctx->D = (uint8_t *)obl_alloc(ctx->rows, ctx->stride, nanorq_oblas.align_size);
  ctx->tmp_row = (uint8_t *)obl_alloc(1, ctx->stride, nanorq_oblas.align_size);

  if (!ctx->prep_mem || !ctx->work_mem || !ctx->sched_mem || !ctx->D ||
      !ctx->tmp_row || !schedule_init(&ctx->S_enc, ctx->sched_mem, sched_alloc)) {
    free(ctx->prep_mem);
    free(ctx->work_mem);
    free(ctx->sched_mem);
    obl_free(ctx->D);
    obl_free(ctx->tmp_row);
    free(ctx);
    return NULL;
  }
  ctx->tight_work_bytes = ctx->work_len;
  return ctx;
}

void nrq_enc_destroy(nrq_enc_ctx *ctx) {
  if (!ctx)
    return;
  free(ctx->prep_mem);
  free(ctx->work_mem);
  free(ctx->sched_mem);
  obl_free(ctx->D);
  obl_free(ctx->tmp_row);
  free(ctx);
}

static inline void nrq_emit_repairs_internal(nrq_enc_ctx *ctx,
                                             uint32_t start_repair_idx,
                                             uint32_t count,
                                             uint8_t *rep_out) {
  const uint32_t K = ctx->K;
  const uint32_t T = ctx->T;
  const uint32_t stride = ctx->stride;
  if (stride == T) {
    for (uint32_t r = 0; r < count; r++) {
      ops_mix_pivoted(&ctx->rq, ctx->D, stride, K + start_repair_idx + r,
                      rep_out + (size_t)r * T);
    }
  } else {
    for (uint32_t r = 0; r < count; r++) {
      ops_mix_pivoted(&ctx->rq, ctx->D, stride, K + start_repair_idx + r,
                      ctx->tmp_row);
      memcpy(rep_out + (size_t)r * T, ctx->tmp_row, T);
    }
  }
}

int nrq_enc_cold(nrq_enc_ctx *ctx, const uint8_t *msg, uint32_t n_rep_emit,
                 uint8_t *rep_out) {
  if (!nanorq_core_encoder_new(ctx->K, 0, &ctx->rq))
    return 0;
  if (!nanorq_core_prepare(&ctx->rq, ctx->prep_mem, ctx->prep_len))
    return 0;

  size_t tw = nanorq_core_calculate_prepared_work_memory(&ctx->rq);
  if (tw > 0)
    ctx->tight_work_bytes = tw;

  ctx->S_enc.ops.n = 0;
  ctx->S_enc.cpidx = 0;
  ctx->S_enc.overflowed = false;
  nanorq_core_set_op_callback(&ctx->rq, &ctx->S_enc, ops_push);

  if (!nanorq_core_precalculate(&ctx->rq, ctx->work_mem, ctx->work_len))
    return 0;
  if (ctx->S_enc.overflowed)
    return 0;

  nanorq_core_init_matrix(&ctx->rq, ctx->D, ctx->stride);
  const uint32_t K = ctx->K;
  const uint32_t T = ctx->T;
  const uint32_t stride = ctx->stride;
  uint8_t *base = ctx->D + (size_t)ctx->SH * stride;
  for (uint32_t i = 0; i < K; i++) {
    memcpy(base + (size_t)i * stride, msg + (size_t)i * T, T);
  }

  if (!ops_run_pivoted(ctx->D, stride, &ctx->S_enc))
    return 0;

  if (n_rep_emit > 0 && rep_out) {
    nrq_emit_repairs_internal(ctx, 0, n_rep_emit, rep_out);
  }
  return 1;
}

int nrq_enc_emit_batch(nrq_enc_ctx *ctx, uint32_t start_repair_idx,
                       uint32_t count, uint8_t *rep_out) {
  if (count > 0 && rep_out) {
    nrq_emit_repairs_internal(ctx, start_repair_idx, count, rep_out);
  }
  return 1;
}

uint64_t nrq_enc_ram_bytes(const nrq_enc_ctx *ctx) {
  size_t actual_sched = ctx->S_enc.ops.n * sizeof(sched_op);
  size_t sched_used =
      actual_sched > ctx->sched_len ? actual_sched : ctx->sched_len;
  return (uint64_t)(ctx->prep_len + ctx->tight_work_bytes + ctx->matrix_bytes +
                    sched_used);
}

typedef struct {
  uint32_t K;
  uint32_t T;
  uint32_t max_extra;
  uint32_t stride;
  size_t max_prep_len;
  size_t max_work_len;
  size_t max_sched_alloc;
  uint8_t *prep_mem;
  uint8_t *work_mem;
  uint8_t *sched_mem;
  uint8_t *D;
  uint8_t *tmp_row;
  uint8_t *sys_present;
  uint32_t *sys_rx_pos;
  uint32_t *missing_sys;
  uint32_t *rep_rx_pos;
} nrq_dec_ctx;

nrq_dec_ctx *nrq_dec_create(uint32_t K, uint32_t T, uint32_t max_extra) {
  nanorq_core_init();
  nrq_dec_ctx *ctx = (nrq_dec_ctx *)calloc(1, sizeof(nrq_dec_ctx));
  if (!ctx)
    return NULL;

  ctx->K = K;
  ctx->T = T;
  ctx->max_extra = max_extra;

  nanorq_core probe = {0};
  if (!nanorq_core_encoder_new(K, max_extra, &probe)) {
    free(ctx);
    return NULL;
  }

  ctx->stride = nanorq_core_recommended_stride(T);
  if (ctx->stride == 0) {
    free(ctx);
    return NULL;
  }

  uint32_t max_rows = nanorq_core_get_pc_rows(&probe);
  ctx->max_prep_len = nanorq_core_calculate_prepare_memory(&probe);
  ctx->max_work_len = nanorq_core_calculate_work_memory(&probe);
  size_t est_sched = ops_estimate_schedule_bytes(K + max_extra);
  ctx->max_sched_alloc = est_sched * 2;

  ctx->prep_mem = (uint8_t *)malloc(ctx->max_prep_len);
  ctx->work_mem = (uint8_t *)malloc(ctx->max_work_len);
  ctx->sched_mem = (uint8_t *)malloc(ctx->max_sched_alloc);
  ctx->D = (uint8_t *)obl_alloc(max_rows, ctx->stride, nanorq_oblas.align_size);
  ctx->tmp_row = (uint8_t *)obl_alloc(1, ctx->stride, nanorq_oblas.align_size);
  ctx->sys_present = (uint8_t *)malloc(K);
  ctx->sys_rx_pos = (uint32_t *)malloc((size_t)K * sizeof(uint32_t));
  ctx->missing_sys = (uint32_t *)malloc((size_t)K * sizeof(uint32_t));
  ctx->rep_rx_pos =
      (uint32_t *)malloc((size_t)(K + max_extra) * sizeof(uint32_t));

  if (!ctx->prep_mem || !ctx->work_mem || !ctx->sched_mem || !ctx->D ||
      !ctx->tmp_row || !ctx->sys_present || !ctx->sys_rx_pos ||
      !ctx->missing_sys || !ctx->rep_rx_pos) {
    free(ctx->prep_mem);
    free(ctx->work_mem);
    free(ctx->sched_mem);
    obl_free(ctx->D);
    obl_free(ctx->tmp_row);
    free(ctx->sys_present);
    free(ctx->sys_rx_pos);
    free(ctx->missing_sys);
    free(ctx->rep_rx_pos);
    free(ctx);
    return NULL;
  }
  return ctx;
}

void nrq_dec_destroy(nrq_dec_ctx *ctx) {
  if (!ctx)
    return;
  free(ctx->prep_mem);
  free(ctx->work_mem);
  free(ctx->sched_mem);
  obl_free(ctx->D);
  obl_free(ctx->tmp_row);
  free(ctx->sys_present);
  free(ctx->sys_rx_pos);
  free(ctx->missing_sys);
  free(ctx->rep_rx_pos);
  free(ctx);
}

static int nrq_dec_attempt(nrq_dec_ctx *ctx, const uint32_t *rx_ids,
                           const uint8_t *rx_pkts, uint32_t rx_count,
                           uint32_t oh, uint8_t *out_msg,
                           uint64_t *dec_ram_bytes_out) {
  const uint32_t K = ctx->K;
  const uint32_t T = ctx->T;
  const uint32_t stride = ctx->stride;
  const uint32_t use_n = K + oh;
  if (use_n > rx_count || oh > ctx->max_extra)
    return 0;

  memset(ctx->sys_present, 0, K);
  uint32_t n_rep = 0;
  for (uint32_t i = 0; i < use_n; i++) {
    uint32_t id = rx_ids[i];
    if (id < K) {
      if (!ctx->sys_present[id]) {
        ctx->sys_present[id] = 1;
        ctx->sys_rx_pos[id] = i;
      }
    } else {
      ctx->rep_rx_pos[n_rep++] = i;
    }
  }

  uint32_t n_missing = 0;
  for (uint32_t s = 0; s < K; s++) {
    if (!ctx->sys_present[s]) {
      ctx->missing_sys[n_missing++] = s;
    }
  }

  if (n_missing == 0) {
    for (uint32_t s = 0; s < K; s++) {
      memcpy(out_msg + (size_t)s * T,
             rx_pkts + (size_t)ctx->sys_rx_pos[s] * T, T);
    }
    if (dec_ram_bytes_out)
      *dec_ram_bytes_out = 0;
    return 1;
  }
  if (n_rep < n_missing + oh)
    return 0;

  nanorq_core dec = {0};
  if (!nanorq_core_encoder_new(K, oh, &dec))
    return 0;

  size_t prep_len = nanorq_core_calculate_prepare_memory(&dec);
  size_t work_len = nanorq_core_calculate_work_memory(&dec);
  if (prep_len > ctx->max_prep_len || work_len > ctx->max_work_len)
    return 0;

  if (!nanorq_core_generate(&dec, ctx->prep_mem, prep_len))
    return 0;

  for (uint32_t m = 0; m < n_missing; m++) {
    uint32_t rpos = ctx->rep_rx_pos[m];
    nanorq_core_replace_symbol(&dec, ctx->missing_sys[m], rx_ids[rpos]);
  }
  for (uint32_t j = 0; j < oh; j++) {
    uint32_t rpos = ctx->rep_rx_pos[n_missing + j];
    /* Overhead rows sit strictly after the Kprime source+padding rows (at SH + Kprime + j). */
    nanorq_core_replace_symbol(&dec, dec.P.Kprime + j, rx_ids[rpos]);
  }

  if (!nanorq_core_patch_matrix(&dec))
    return 0;

  size_t tight_work = nanorq_core_calculate_prepared_work_memory(&dec);
  if (tight_work == 0)
    tight_work = work_len;

  schedule S_dec = {0};
  if (!schedule_init(&S_dec, ctx->sched_mem, ctx->max_sched_alloc))
    return 0;
  nanorq_core_set_op_callback(&dec, &S_dec, ops_push);

  if (!nanorq_core_precalculate(&dec, ctx->work_mem, work_len))
    return 0;
  if (S_dec.overflowed)
    return 0;

  nanorq_core_init_matrix(&dec, ctx->D, stride);
  const uint32_t SH = nanorq_core_get_pc_genc_offset(&dec);
  uint8_t *base = ctx->D + (size_t)SH * stride;

  for (uint32_t s = 0; s < K; s++) {
    if (ctx->sys_present[s]) {
      const uint8_t *src = rx_pkts + (size_t)ctx->sys_rx_pos[s] * T;
      memcpy(base + (size_t)s * stride, src, T);
      memcpy(out_msg + (size_t)s * T, src, T);
    }
  }
  for (uint32_t m = 0; m < n_missing; m++) {
    uint32_t rpos = ctx->rep_rx_pos[m];
    memcpy(base + (size_t)ctx->missing_sys[m] * stride,
           rx_pkts + (size_t)rpos * T, T);
  }
  for (uint32_t j = 0; j < oh; j++) {
    uint32_t rpos = ctx->rep_rx_pos[n_missing + j];
    memcpy(base + (size_t)(dec.P.Kprime + j) * stride,
           rx_pkts + (size_t)rpos * T, T);
  }

  if (!ops_run_pivoted(ctx->D, stride, &S_dec))
    return 0;

  if (stride == T) {
    for (uint32_t m = 0; m < n_missing; m++) {
      uint32_t sid = ctx->missing_sys[m];
      ops_mix_pivoted(&dec, ctx->D, stride, sid, out_msg + (size_t)sid * T);
    }
  } else {
    for (uint32_t m = 0; m < n_missing; m++) {
      uint32_t sid = ctx->missing_sys[m];
      ops_mix_pivoted(&dec, ctx->D, stride, sid, ctx->tmp_row);
      memcpy(out_msg + (size_t)sid * T, ctx->tmp_row, T);
    }
  }

  if (dec_ram_bytes_out) {
    uint32_t rows = nanorq_core_get_pc_rows(&dec);
    size_t est_sched = ops_estimate_schedule_bytes(K + oh);
    size_t act_sched = S_dec.ops.n * sizeof(sched_op);
    size_t sched_used = act_sched > est_sched ? act_sched : est_sched;
    *dec_ram_bytes_out = (uint64_t)(prep_len + tight_work +
                                    (size_t)rows * stride + sched_used);
  }
  return 1;
}

int nrq_dec_run(nrq_dec_ctx *ctx, const uint32_t *rx_ids,
                const uint8_t *rx_pkts, uint32_t rx_count, uint8_t *out_msg,
                uint32_t *extra_used_out, uint64_t *dec_ram_bytes_out) {
  for (uint32_t oh = 0; oh <= ctx->max_extra; oh++) {
    if (ctx->K + oh > rx_count)
      break;
    if (nrq_dec_attempt(ctx, rx_ids, rx_pkts, rx_count, oh, out_msg,
                        dec_ram_bytes_out)) {
      if (extra_used_out)
        *extra_used_out = oh;
      return 1;
    }
  }
  return 0;
}

int nrq_dec_try_exact_oh(nrq_dec_ctx *ctx, const uint32_t *rx_ids,
                         const uint8_t *rx_pkts, uint32_t rx_count,
                         uint32_t exact_oh, uint8_t *out_msg) {
  return nrq_dec_attempt(ctx, rx_ids, rx_pkts, rx_count, exact_oh, out_msg,
                         NULL);
}
