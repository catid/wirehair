#include "wh3_internal.hpp"
#include <cstring>

namespace wirehair_v3 {
namespace {

// Compute decomposition of S >= 7 bytes for R0 Nested-Tower Cauchy MDS:
//   - If S % 4 == 0: tower_bytes = S, tail_bytes = 0
//   - If S % 4 != 0: tower_bytes = 4 * (S/4 - 1), tail_bytes = 4 + (S % 4) in {5, 6, 7}
//     (Note: S >= 7 => S/4 >= 1, so tower_bytes >= 0 and tail_bytes in {5, 6, 7} => D in {40, 48, 56} > 32!)
inline void r0_split_bytes(uint32_t S, uint32_t& tower_bytes, uint32_t& tail_bytes) noexcept {
    const uint32_t rem = S & 3u;
    if (rem == 0u) {
        tower_bytes = S;
        tail_bytes  = 0u;
    } else {
        tower_bytes = ((S >> 2) - 1u) << 2;
        tail_bytes  = 4u + rem; // 5, 6, or 7 bytes
    }
}

struct R0EncoderState {
    uint8_t* pad_last;
};

struct R0DecoderState {
    uint32_t  max_workers;
    uint32_t* miss_ids;       // [K]
    uint32_t* surv_ids;       // [K]
    uint32_t* rep_ids;        // [K]
    uint32_t* rep_slots;      // [K]
    uint32_t* cauchy_inv_u32; // [K * K]
#if defined(__SIZEOF_INT128__)
    wh3_u128* cauchy_inv_tail;// [K * K]
#endif
    uint8_t*  syn_strips;     // [max_workers * K * 256]
};

// Exact O(e^2) closed-form Cauchy matrix inversion over GF(2^32) (covers GF(2^8) and GF(2^16) as true subfields!)
// C_{i,j} = (x_i ^ y_j)^{-1}  =>  (C^{-1})_{j,i} = [prod_k (x_i ^ y_k)(x_k ^ y_j)] / [(x_i ^ y_j) * prod_{k!=j}(y_j ^ y_k) * prod_{k!=i}(x_i ^ x_k)]
// Fast specialized O(e^2) Cauchy inverse: dispatches to pure GF(2^8) LUT when max_lbl < 256,
// GF(2^16) when max_lbl < 65536, or GF(2^32) above 65536!
void invert_cauchy_tower(
    const uint32_t* x_rep,
    const uint32_t* y_miss,
    uint32_t e,
    uint32_t max_lbl,
    uint32_t* scratch4e,
    uint32_t* inv_out) noexcept
{
    uint32_t* num_x = scratch4e;
    uint32_t* num_y = scratch4e + e;
    uint32_t* den_x = scratch4e + 2u * e;
    uint32_t* den_y = scratch4e + 3u * e;

    if (max_lbl < 256u) {
        for (uint32_t i = 0; i < e; ++i) {
            uint8_t nx = 1u, dx = 1u;
            const uint8_t xi = static_cast<uint8_t>(x_rep[i]);
            for (uint32_t k = 0; k < e; ++k) {
                nx = gf8_mul_fast(nx, static_cast<uint8_t>(xi ^ static_cast<uint8_t>(y_miss[k])));
                if (k != i) dx = gf8_mul_fast(dx, static_cast<uint8_t>(xi ^ static_cast<uint8_t>(x_rep[k])));
            }
            num_x[i] = gf8_mul_fast(nx, WH3_GF8_TAB.inv[dx]);
        }
        for (uint32_t j = 0; j < e; ++j) {
            uint8_t ny = 1u, dy = 1u;
            const uint8_t yj = static_cast<uint8_t>(y_miss[j]);
            for (uint32_t k = 0; k < e; ++k) {
                ny = gf8_mul_fast(ny, static_cast<uint8_t>(static_cast<uint8_t>(x_rep[k]) ^ yj));
                if (k != j) dy = gf8_mul_fast(dy, static_cast<uint8_t>(yj ^ static_cast<uint8_t>(y_miss[k])));
            }
            num_y[j] = gf8_mul_fast(ny, WH3_GF8_TAB.inv[dy]);
        }
        for (uint32_t j = 0; j < e; ++j) {
            const uint8_t yf = static_cast<uint8_t>(num_y[j]);
            const uint8_t yj = static_cast<uint8_t>(y_miss[j]);
            for (uint32_t i = 0; i < e; ++i) {
                const uint8_t xf = static_cast<uint8_t>(num_x[i]);
                const uint8_t cij_inv = WH3_GF8_TAB.inv[static_cast<uint8_t>(x_rep[i]) ^ yj];
                inv_out[j * e + i] = gf8_mul_fast(gf8_mul_fast(yf, xf), cij_inv);
            }
        }
        return;
    }

    if (max_lbl < 65536u) {
        for (uint32_t i = 0; i < e; ++i) {
            uint16_t nx = 1u, dx = 1u;
            const uint16_t xi = static_cast<uint16_t>(x_rep[i]);
            for (uint32_t k = 0; k < e; ++k) {
                nx = gf16_mul_ref(nx, static_cast<uint16_t>(xi ^ static_cast<uint16_t>(y_miss[k])));
                if (k != i) dx = gf16_mul_ref(dx, static_cast<uint16_t>(xi ^ static_cast<uint16_t>(x_rep[k])));
            }
            num_x[i] = gf16_mul_ref(nx, gf16_inv_ref(dx));
        }
        for (uint32_t j = 0; j < e; ++j) {
            uint16_t ny = 1u, dy = 1u;
            const uint16_t yj = static_cast<uint16_t>(y_miss[j]);
            for (uint32_t k = 0; k < e; ++k) {
                ny = gf16_mul_ref(ny, static_cast<uint16_t>(static_cast<uint16_t>(x_rep[k]) ^ yj));
                if (k != j) dy = gf16_mul_ref(dy, static_cast<uint16_t>(yj ^ static_cast<uint16_t>(y_miss[k])));
            }
            num_y[j] = gf16_mul_ref(ny, gf16_inv_ref(dy));
        }
        for (uint32_t j = 0; j < e; ++j) {
            const uint16_t yf = static_cast<uint16_t>(num_y[j]);
            const uint16_t yj = static_cast<uint16_t>(y_miss[j]);
            for (uint32_t i = 0; i < e; ++i) {
                const uint16_t xf = static_cast<uint16_t>(num_x[i]);
                const uint16_t cij_inv = gf16_inv_ref(static_cast<uint16_t>(static_cast<uint16_t>(x_rep[i]) ^ yj));
                inv_out[j * e + i] = gf16_mul_ref(gf16_mul_ref(yf, xf), cij_inv);
            }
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
        num_x[i] = nx;
        den_x[i] = gf32_inv_ref(dx);
    }

    for (uint32_t j = 0; j < e; ++j) {
        uint32_t ny = 1u, dy = 1u;
        const uint32_t yj = y_miss[j];
        for (uint32_t k = 0; k < e; ++k) {
            ny = gf32_mul_ref(ny, x_rep[k] ^ yj);
            if (k != j) dy = gf32_mul_ref(dy, yj ^ y_miss[k]);
        }
        num_y[j] = ny;
        den_y[j] = gf32_inv_ref(dy);
    }

    for (uint32_t j = 0; j < e; ++j) {
        const uint32_t y_factor = gf32_mul_ref(num_y[j], den_y[j]);
        for (uint32_t i = 0; i < e; ++i) {
            const uint32_t x_factor = gf32_mul_ref(num_x[i], den_x[i]);
            const uint32_t c_ij_inv = gf32_inv_ref(x_rep[i] ^ y_miss[j]);
            inv_out[j * e + i] = gf32_mul_ref(gf32_mul_ref(y_factor, x_factor), c_ij_inv);
        }
    }
}

#if defined(__SIZEOF_INT128__)
void invert_cauchy_tail(
    const uint32_t* x_rep,
    const uint32_t* y_miss,
    uint32_t e,
    uint32_t tail_bytes,
    wh3_u128* scratch4e,
    wh3_u128* inv_out) noexcept
{
    wh3_u128* num_x = scratch4e;
    wh3_u128* num_y = scratch4e + e;
    wh3_u128* den_x = scratch4e + 2u * e;
    wh3_u128* den_y = scratch4e + 3u * e;

    for (uint32_t i = 0; i < e; ++i) {
        wh3_u128 nx = 1u, dx = 1u;
        const wh3_u128 xi = x_rep[i];
        for (uint32_t k = 0; k < e; ++k) {
            nx = wh3_tail_mul(nx, xi ^ static_cast<wh3_u128>(y_miss[k]), tail_bytes);
            if (k != i) dx = wh3_tail_mul(dx, xi ^ static_cast<wh3_u128>(x_rep[k]), tail_bytes);
        }
        num_x[i] = nx;
        den_x[i] = wh3_tail_inv(dx, tail_bytes);
    }

    for (uint32_t j = 0; j < e; ++j) {
        wh3_u128 ny = 1u, dy = 1u;
        const wh3_u128 yj = y_miss[j];
        for (uint32_t k = 0; k < e; ++k) {
            ny = wh3_tail_mul(ny, static_cast<wh3_u128>(x_rep[k]) ^ yj, tail_bytes);
            if (k != j) dy = wh3_tail_mul(dy, yj ^ static_cast<wh3_u128>(y_miss[k]), tail_bytes);
        }
        num_y[j] = ny;
        den_y[j] = wh3_tail_inv(dy, tail_bytes);
    }

    for (uint32_t j = 0; j < e; ++j) {
        const wh3_u128 y_factor = wh3_tail_mul(num_y[j], den_y[j], tail_bytes);
        for (uint32_t i = 0; i < e; ++i) {
            const wh3_u128 x_factor = wh3_tail_mul(num_x[i], den_x[i], tail_bytes);
            const wh3_u128 c_ij_inv = wh3_tail_inv(static_cast<wh3_u128>(x_rep[i] ^ y_miss[j]), tail_bytes);
            inv_out[j * e + i] = wh3_tail_mul(wh3_tail_mul(y_factor, x_factor, tail_bytes), c_ij_inv, tail_bytes);
        }
    }
}
#endif

inline const uint8_t* r0_dec_slot_ptr(const Wh3DecoderBase* dec, uint32_t slot) noexcept {
    if (slot < dec->K) {
        return dec->output_blocks + static_cast<size_t>(slot) * dec->block_bytes;
    }
    return dec->extra_blocks + static_cast<size_t>(slot - dec->K) * dec->block_bytes;
}

struct R0DecodeStripCtx {
    Wh3DecoderBase*   dec;
    R0DecoderState*   st;
    uint32_t          e;
    uint32_t          n_surv;
    uint32_t          max_lbl;
    uint32_t          tower_bytes;
    uint32_t          num_strips;
    uint32_t          active_workers;
};

void r0_decode_strip_worker(void* vctx, uint32_t worker_id) noexcept {
    auto* ctx = static_cast<R0DecodeStripCtx*>(vctx);
    Wh3DecoderBase* dec = ctx->dec;
    R0DecoderState* st  = ctx->st;
    const Wh3KernelTable& ker = *dec->kernels;
    const uint32_t e      = ctx->e;
    const uint32_t n_surv = ctx->n_surv;
    const uint32_t S      = dec->block_bytes;
    uint8_t* syn_base     = st->syn_strips + static_cast<size_t>(worker_id) * dec->K * 256u;
    const uint32_t* syn_coeffs_all = st->cauchy_inv_u32 + static_cast<size_t>(e) * e;

    for (uint32_t strip_idx = worker_id; strip_idx < ctx->num_strips; strip_idx += ctx->active_workers) {
        const size_t off = static_cast<size_t>(strip_idx) * 256u;
        const size_t len = (ctx->tower_bytes - off > 256u) ? 256u : (ctx->tower_bytes - off);

        for (uint32_t i = 0; i < e; ++i) {
            uint8_t* syn_i = syn_base + static_cast<size_t>(i) * 256u;
            const uint8_t* rep_ptr = r0_dec_slot_ptr(dec, st->rep_slots[i]);
            std::memcpy(syn_i, rep_ptr + off, len);

            const uint32_t* srow = syn_coeffs_all + static_cast<size_t>(i) * n_surv;
            if (ctx->max_lbl < 256u) {
                for (uint32_t s = 0; s < n_surv; ++s) {
                    ker.r0_gf8_mul_add(syn_i, dec->output_blocks + static_cast<size_t>(st->surv_ids[s]) * S + off,
                                       static_cast<uint8_t>(srow[s]), len);
                }
            } else if (ctx->max_lbl < 65536u) {
                for (uint32_t s = 0; s < n_surv; ++s) {
                    ker.r0_gf16_mul_add(syn_i, dec->output_blocks + static_cast<size_t>(st->surv_ids[s]) * S + off,
                                        static_cast<uint16_t>(srow[s]), len);
                }
            } else {
                for (uint32_t s = 0; s < n_surv; ++s) {
                    ker.r0_gf32_mul_add(syn_i, dec->output_blocks + static_cast<size_t>(st->surv_ids[s]) * S + off,
                                        srow[s], len);
                }
            }
        }

        for (uint32_t j = 0; j < e; ++j) {
            uint8_t* out_j = dec->output_blocks + static_cast<size_t>(st->miss_ids[j]) * S + off;
            std::memset(out_j, 0, len);
            const uint32_t* inv_row = st->cauchy_inv_u32 + static_cast<size_t>(j) * e;
            if (ctx->max_lbl < 256u) {
                for (uint32_t i = 0; i < e; ++i) {
                    ker.r0_gf8_mul_add(out_j, syn_base + static_cast<size_t>(i) * 256u,
                                       static_cast<uint8_t>(inv_row[i]), len);
                }
            } else if (ctx->max_lbl < 65536u) {
                for (uint32_t i = 0; i < e; ++i) {
                    ker.r0_gf16_mul_add(out_j, syn_base + static_cast<size_t>(i) * 256u,
                                        static_cast<uint16_t>(inv_row[i]), len);
                }
            } else {
                for (uint32_t i = 0; i < e; ++i) {
                    ker.r0_gf32_mul_add(out_j, syn_base + static_cast<size_t>(i) * 256u,
                                        inv_row[i], len);
                }
            }
        }
    }
}

} // namespace

bool wh3_r0_encoder_size(uint32_t /*K*/, uint32_t S, WirehairV3SourcePolicy /*pol*/, size_t& out_bytes) noexcept {
    if (!Wh3Arena::add_bytes_checked(out_bytes, 1u, sizeof(R0EncoderState))) return false;
    if (!Wh3Arena::add_bytes_checked(out_bytes, S, 1u)) return false;
    return true;
}

WirehairV3Result wh3_r0_encoder_init(Wh3EncoderBase* enc, Wh3Arena& arena) noexcept {
    auto* st = arena.alloc_array<R0EncoderState>(1u);
    if (!st) return WirehairV3_BufferTooSmall;
    st->pad_last = arena.alloc_array<uint8_t>(enc->block_bytes);
    if (!st->pad_last) return WirehairV3_BufferTooSmall;
    enc->regime_state = st;
    return WirehairV3_Success;
}

WirehairV3Result wh3_r0_encoder_encode(Wh3EncoderBase* enc) noexcept {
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

    std::memset(out, 0, S);

    // Crucial Astra #1 / E2 catch: field selection MUST include max source label (K - 1),
    // so K in [256, 287] uses at least GF(2^16) even if repair_id were < 256!
    const uint32_t max_lbl = (repair_id > (K - 1u)) ? repair_id : (K - 1u);

    uint8_t* pad_last = st->pad_last;
    if (tower_bytes > 0u) {
        if (max_lbl < 256u) {
            for (uint32_t c = 0; c < K; ++c) {
                const uint8_t* src = wh3_encoder_source_block_ptr(enc, c, pad_last);
                const uint8_t coeff = gf8_inv_ref(static_cast<uint8_t>(repair_id ^ c));
                ker.r0_gf8_mul_add(out, src, coeff, tower_bytes);
            }
        } else if (max_lbl < 65536u) {
            for (uint32_t c = 0; c < K; ++c) {
                const uint8_t* src = wh3_encoder_source_block_ptr(enc, c, pad_last);
                const uint16_t coeff = gf16_inv_ref(static_cast<uint16_t>(repair_id ^ c));
                ker.r0_gf16_mul_add(out, src, coeff, tower_bytes);
            }
        } else {
            for (uint32_t c = 0; c < K; ++c) {
                const uint8_t* src = wh3_encoder_source_block_ptr(enc, c, pad_last);
                const uint32_t coeff = gf32_inv_ref(repair_id ^ c);
                ker.r0_gf32_mul_add(out, src, coeff, tower_bytes);
            }
        }
    }

#if defined(__SIZEOF_INT128__)
    if (tail_bytes > 0u) {
        wh3_u128 acc = 0;
        for (uint32_t c = 0; c < K; ++c) {
            const uint8_t* src = wh3_encoder_source_block_ptr(enc, c, pad_last);
            const wh3_u128 sv  = wh3_tail_load(src + tower_bytes, tail_bytes);
            if (sv != 0) {
                const wh3_u128 coeff = wh3_tail_inv(static_cast<wh3_u128>(repair_id ^ c), tail_bytes);
                acc ^= wh3_tail_mul(coeff, sv, tail_bytes);
            }
        }
        wh3_tail_store(out + tower_bytes, acc, tail_bytes);
    }
#endif
    return WirehairV3_Success;
}

bool wh3_r0_decoder_size(
    uint32_t K,
    uint32_t S,
    uint32_t /*max_extra*/,
    uint32_t max_workers,
    size_t& out_bytes) noexcept
{
    uint32_t tower_bytes = 0u, tail_bytes = 0u;
    r0_split_bytes(S, tower_bytes, tail_bytes);
    const uint32_t num_strips = (tower_bytes + 255u) / 256u;
    const uint32_t eff_workers = (max_workers > 1u)
        ? ((num_strips > 0u && num_strips < max_workers) ? num_strips : max_workers)
        : 1u;
    if (!Wh3Arena::add_bytes_checked(out_bytes, 1u, sizeof(R0DecoderState))) return false;
    if (!Wh3Arena::add_bytes_checked(out_bytes, 4u * static_cast<size_t>(K), sizeof(uint32_t))) return false;
    if (!Wh3Arena::add_bytes_checked(out_bytes, static_cast<size_t>(K) * K, sizeof(uint32_t))) return false;
#if defined(__SIZEOF_INT128__)
    if (tail_bytes > 0u) {
        if (!Wh3Arena::add_bytes_checked(out_bytes, static_cast<size_t>(K) * K, sizeof(wh3_u128))) return false;
    }
#endif
    if (!Wh3Arena::add_bytes_checked(out_bytes, static_cast<size_t>(eff_workers) * K * 256u, 1u)) return false;
    return true;
}

WirehairV3Result wh3_r0_decoder_init(Wh3DecoderBase* dec, Wh3Arena& arena) noexcept {
    uint32_t tower_bytes = 0u, tail_bytes = 0u;
    r0_split_bytes(dec->block_bytes, tower_bytes, tail_bytes);
    const uint32_t num_strips = (tower_bytes + 255u) / 256u;
    const uint32_t mw = (dec->exec.parallel_for != nullptr && dec->exec.max_workers > 1u)
        ? ((num_strips > 0u && num_strips < dec->exec.max_workers) ? num_strips : dec->exec.max_workers)
        : 1u;

    auto* st = arena.alloc_array<R0DecoderState>(1u);
    if (!st) return WirehairV3_BufferTooSmall;
    st->max_workers    = mw;
    st->miss_ids       = arena.alloc_array<uint32_t>(dec->K);
    st->surv_ids       = arena.alloc_array<uint32_t>(dec->K);
    st->rep_ids        = arena.alloc_array<uint32_t>(dec->K);
    st->rep_slots      = arena.alloc_array<uint32_t>(dec->K);
    st->cauchy_inv_u32 = arena.alloc_array<uint32_t>(static_cast<size_t>(dec->K) * dec->K);
#if defined(__SIZEOF_INT128__)
    st->cauchy_inv_tail = (tail_bytes > 0u)
        ? arena.alloc_array<wh3_u128>(static_cast<size_t>(dec->K) * dec->K)
        : nullptr;
#endif
    st->syn_strips     = arena.alloc_array<uint8_t>(static_cast<size_t>(mw) * dec->K * 256u);

    if (!st->miss_ids || !st->surv_ids || !st->rep_ids || !st->rep_slots ||
        !st->cauchy_inv_u32 || (tail_bytes > 0u && !st->cauchy_inv_tail) || !st->syn_strips) {
        return WirehairV3_BufferTooSmall;
    }
    dec->regime_state = st;
    return WirehairV3_Success;
}

WirehairV3Result wh3_r0_decoder_solve(Wh3DecoderBase* dec) noexcept {
    if (dec->committed_count < dec->K) return WirehairV3_NeedMore;
    auto* st = static_cast<R0DecoderState*>(dec->regime_state);
    const uint32_t K = dec->K;
    const uint32_t S = dec->block_bytes;

    uint32_t e = 0u, n_surv = 0u;
    for (uint32_t c = 0; c < K; ++c) {
        if ((dec->sys_received_bits[c >> 6] >> (c & 63u)) & 1ULL) {
            st->surv_ids[n_surv++] = c;
        } else {
            st->miss_ids[e++] = c;
        }
    }
    if (e == 0u) {
        dec->decoded_ready = true;
        return WirehairV3_Success;
    }

    uint32_t n_rep = 0u;
    uint32_t max_lbl = K - 1u;
    for (uint32_t r = 0; r < dec->committed_count && n_rep < e; ++r) {
        const uint32_t pid = dec->rx_ids[r];
        if (pid >= K) {
            st->rep_ids[n_rep]   = pid;
            st->rep_slots[n_rep] = dec->rx_slots[r];
            if (pid > max_lbl) max_lbl = pid;
            ++n_rep;
        }
    }
    if (n_rep < e) return WirehairV3_NeedMore;

    uint32_t tower_bytes = 0u, tail_bytes = 0u;
    r0_split_bytes(S, tower_bytes, tail_bytes);

    if (tower_bytes > 0u) {
        invert_cauchy_tower(st->rep_ids, st->miss_ids, e, max_lbl,
                            reinterpret_cast<uint32_t*>(st->syn_strips), st->cauchy_inv_u32);
        // Precompute e * n_surv syndrome Cauchy coefficients once into st->cauchy_inv_u32[e*e .. e*K - 1] (+0 B arena!)
        uint32_t* syn_coeffs = st->cauchy_inv_u32 + static_cast<size_t>(e) * e;
        if (max_lbl < 256u) {
            for (uint32_t i = 0; i < e; ++i) {
                const uint8_t xr = static_cast<uint8_t>(st->rep_ids[i]);
                uint32_t* row = syn_coeffs + static_cast<size_t>(i) * n_surv;
                for (uint32_t s = 0; s < n_surv; ++s) {
                    row[s] = WH3_GF8_TAB.inv[xr ^ static_cast<uint8_t>(st->surv_ids[s])];
                }
            }
        } else if (max_lbl < 65536u) {
            for (uint32_t i = 0; i < e; ++i) {
                const uint16_t xr = static_cast<uint16_t>(st->rep_ids[i]);
                uint32_t* row = syn_coeffs + static_cast<size_t>(i) * n_surv;
                for (uint32_t s = 0; s < n_surv; ++s) {
                    row[s] = gf16_inv_ref(static_cast<uint16_t>(xr ^ static_cast<uint16_t>(st->surv_ids[s])));
                }
            }
        } else {
            for (uint32_t i = 0; i < e; ++i) {
                const uint32_t xr = st->rep_ids[i];
                uint32_t* row = syn_coeffs + static_cast<size_t>(i) * n_surv;
                for (uint32_t s = 0; s < n_surv; ++s) {
                    row[s] = gf32_inv_ref(xr ^ st->surv_ids[s]);
                }
            }
        }
        const uint32_t num_strips = (tower_bytes + 255u) / 256u;
        const uint32_t W = (dec->exec.parallel_for != nullptr && st->max_workers > 1u)
            ? ((num_strips < st->max_workers) ? num_strips : st->max_workers)
            : 1u;
        R0DecodeStripCtx ctx{dec, st, e, n_surv, max_lbl, tower_bytes, num_strips, W};
        if (W > 1u) {
            dec->exec.parallel_for(dec->exec.exec_ctx, W, r0_decode_strip_worker, &ctx);
        } else {
            r0_decode_strip_worker(&ctx, 0u);
        }
    }

#if defined(__SIZEOF_INT128__)
    if (tail_bytes > 0u) {
        // st->syn_strips is 64B-aligned with size >= K * 256 >= 16 * K * sizeof(wh3_u128) (idle here!)
        wh3_u128* tail_scratch = reinterpret_cast<wh3_u128*>(st->syn_strips);
        invert_cauchy_tail(st->rep_ids, st->miss_ids, e, tail_bytes, tail_scratch, st->cauchy_inv_tail);
        wh3_u128* syn_tail = tail_scratch;
        for (uint32_t i = 0; i < e; ++i) {
            const uint8_t* rep_ptr = r0_dec_slot_ptr(dec, st->rep_slots[i]);
            wh3_u128 syn = wh3_tail_load(rep_ptr + tower_bytes, tail_bytes);
            const uint32_t xr = st->rep_ids[i];
            for (uint32_t s = 0; s < n_surv; ++s) {
                const uint32_t yc = st->surv_ids[s];
                const wh3_u128 sv = wh3_tail_load(dec->output_blocks + static_cast<size_t>(yc) * S + tower_bytes, tail_bytes);
                if (sv != 0) {
                    const wh3_u128 coeff = wh3_tail_inv(static_cast<wh3_u128>(xr ^ yc), tail_bytes);
                    syn ^= wh3_tail_mul(coeff, sv, tail_bytes);
                }
            }
            syn_tail[i] = syn;
        }
        for (uint32_t j = 0; j < e; ++j) {
            wh3_u128 acc = 0;
            const wh3_u128* inv_row = st->cauchy_inv_tail + static_cast<size_t>(j) * e;
            for (uint32_t i = 0; i < e; ++i) {
                if (syn_tail[i] != 0) {
                    acc ^= wh3_tail_mul(inv_row[i], syn_tail[i], tail_bytes);
                }
            }
            wh3_tail_store(dec->output_blocks + static_cast<size_t>(st->miss_ids[j]) * S + tower_bytes, acc, tail_bytes);
        }
    }
#endif

    dec->decoded_ready = true;
    return WirehairV3_Success;
}

} // namespace wirehair_v3
