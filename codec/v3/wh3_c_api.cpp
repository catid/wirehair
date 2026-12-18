// Copyright (c) 2026 Christopher A. Taylor.  All rights reserved.
// BSD-3-Clause License.
//
// Wirehair V3 Public Strict-C99 Arena-Allocated Codec API (WIREHAIR_3.0, 24 Exports)
//   - Stateful 2-Stage Encoder (`SymbolicEncoderPlan` + Strip-Major `D_table`, `+0 B` detach_input)
//   - Zero-Copy Pigeonhole Receive FSM (`external_output_buf`, L0 fast-path, transactional try_decode)
//   - Zero dynamic heap allocations (`hot_alloc == 0`), `-fno-exceptions -fno-rtti -fno-lto`.

#include "wh3_internal.hpp"

namespace wirehair {
namespace v3 {

static_assert(sizeof(WirehairV3Descriptor) == 32u, "WirehairV3Descriptor ABI size mismatch");
static_assert(offsetof(WirehairV3Descriptor, encoding_version) == 4u, "Descriptor offset mismatch");
static_assert(offsetof(WirehairV3Descriptor, profile_id) == 8u, "Descriptor offset mismatch");
static_assert(offsetof(WirehairV3Descriptor, message_bytes) == 16u, "Descriptor offset mismatch");
static_assert(offsetof(WirehairV3Descriptor, block_bytes) == 24u, "Descriptor offset mismatch");
static_assert(offsetof(WirehairV3Descriptor, seed) == 28u, "Descriptor offset mismatch");
static_assert(sizeof(WirehairV3Requirements) == 40u, "WirehairV3Requirements ABI size mismatch");
static_assert(sizeof(WirehairV3Exec) == 2u * sizeof(void*) + 8u, "WirehairV3Exec ABI size mismatch");
static_assert(sizeof(WirehairV3PlanOptions) == 24u + sizeof(WirehairV3Exec), "PlanOptions ABI size mismatch");
static_assert(sizeof(WirehairV3PlanRequirements) == 32u, "PlanRequirements ABI size mismatch");
static_assert(sizeof(WirehairV3EncoderOptions) == 24u + sizeof(WirehairV3Exec), "EncoderOptions ABI size mismatch");
static_assert(sizeof(WirehairV3DecoderOptions) == 40u + sizeof(WirehairV3Exec), "DecoderOptions ABI size mismatch");
static_assert(offsetof(WirehairV3DecoderOptions, external_output_bytes) == 24u, "DecoderOptions offset mismatch");

namespace {

inline uint8_t* get_decoder_slot_ptr(const Wh3DecoderBase* dec, uint32_t slot) noexcept {
    return (slot < dec->K)
        ? (dec->output_blocks + static_cast<size_t>(slot) * dec->block_bytes)
        : (dec->extra_blocks  + static_cast<size_t>(slot - dec->K) * dec->block_bytes);
}

inline void release_decoder_slot(Wh3DecoderBase* dec, uint32_t slot) noexcept {
    dec->set_slot_state(slot, 0u);
    dec->mark_slot_free_bit(slot);
}

inline void swap_slot_bytes(uint8_t* a, uint8_t* b, size_t len) noexcept {
    alignas(64) uint8_t tmp[64];
    for (size_t off = 0u; off < len; off += 64u) {
        const size_t chunk = (len - off > 64u) ? 64u : (len - off);
        std::memcpy(tmp, a + off, chunk);
        std::memcpy(a + off, b + off, chunk);
        std::memcpy(b + off, tmp, chunk);
    }
}

// O(1) displaced systematic lookup via reserved home slot's unused `slot_rx_pos[sys_id]`
// (OPT-13b, +0 B RAM), with defensive linear-scan fallback.
inline uint32_t find_displaced_sys_rx_pos(const Wh3DecoderBase* dec, uint32_t sys_id) noexcept {
    if (sys_id < dec->K && dec->get_slot_state(sys_id) == 1u) {
        const uint32_t hint = dec->get_slot_rx_pos(sys_id);
        if (hint < dec->committed_count && dec->rx_ids[hint] == sys_id &&
            dec->get_rx_slot(hint) != sys_id) {
            return hint;
        }
    }
    for (uint32_t r = 0u; r < dec->committed_count; ++r) {
        if (dec->rx_ids[r] == sys_id && dec->get_rx_slot(r) != sys_id) {
            return r;
        }
    }
    return UINT32_MAX;
}

inline const uint8_t* get_decoded_sys_block_ptr(const Wh3DecoderBase* dec, uint32_t sys_id) noexcept {
    if (dec->get_slot_state(sys_id) == 1u) {
        const uint32_t hint = dec->get_slot_rx_pos(sys_id);
        if (hint < dec->committed_count && dec->rx_ids[hint] == sys_id) {
            const uint32_t slot = dec->get_rx_slot(hint);
            if (slot >= dec->K && slot < dec->K + dec->max_extra_repairs) {
                const uint32_t e = slot - dec->K;
                if (dec->extra_pkt_ids[e] == sys_id && dec->get_slot_state(slot) == 2u) {
                    return dec->extra_blocks + static_cast<size_t>(e) * dec->block_bytes;
                }
            }
        }
        for (uint32_t e = 0u; e < dec->max_extra_repairs; ++e) {
            if (dec->extra_pkt_ids[e] == sys_id && dec->get_slot_state(dec->K + e) == 2u) {
                return dec->extra_blocks + static_cast<size_t>(e) * dec->block_bytes;
            }
        }
    }
    return dec->output_blocks + static_cast<size_t>(sys_id) * dec->block_bytes;
}

inline const uint8_t* get_authoritative_sys_ptr(const Wh3DecoderBase* dec, uint32_t sys_id) noexcept {
    if (dec->decoded_ready) {
        return get_decoded_sys_block_ptr(dec, sys_id);
    }
    if (dec->displaced_count == 0u || dec->get_slot_state(sys_id) == 2u) {
        return dec->output_blocks + static_cast<size_t>(sys_id) * dec->block_bytes;
    }
    const uint32_t r = find_displaced_sys_rx_pos(dec, sys_id);
    if (r != UINT32_MAX) {
        return get_decoder_slot_ptr(dec, dec->get_rx_slot(r));
    }
    return dec->output_blocks + static_cast<size_t>(sys_id) * dec->block_bytes;
}

inline void ensure_repair_hash_initialized(Wh3DecoderBase* dec) noexcept {
    if (dec->repair_hash_initialized) return;
    if (dec->small_pool) {
        std::memset(dec->hash_rx_pos16, 0xFF, static_cast<size_t>(dec->hash_cap) * sizeof(uint16_t));
    } else {
        std::memset(dec->hash_rx_pos32, 0xFF, static_cast<size_t>(dec->hash_cap) * sizeof(uint32_t));
    }
    dec->repair_hash_initialized = true;
}

inline void finalize_post_decode_slots(Wh3DecoderBase* dec) noexcept {
    // BUG-28: Keep extra_pkt_ids[e] strictly for `< K` displaced/reserved systematic backups
    // so post-decode repair duplicate semantics are 100% uniform across extra and sys slots!
    for (uint32_t e = 0u; e < dec->max_extra_repairs; ++e) {
        if (dec->extra_pkt_ids[e] >= dec->K) {
            dec->extra_pkt_ids[e] = UINT32_MAX;
        }
        // P2A-P2-09: Release occupied non-backup extra slots so post-decode reserve_slot() never hits PoolFull on K=2, E=1!
        if (dec->extra_pkt_ids[e] == UINT32_MAX && dec->get_slot_state(dec->K + e) == 2u) {
            release_decoder_slot(dec, dec->K + e);
        }
    }
    // OPT-13b: Word-at-a-time finalization when no systematic slots are reserved (32x-64x faster at 262K!)
    if (dec->reserved_sys_count == 0u) {
        const uint32_t full_free_w = dec->K >> 6u;
        for (uint32_t w = 0u; w < full_free_w; ++w) {
            dec->free_slot_bits[w] = 0ULL;
        }
        if ((dec->K & 63u) != 0u) {
            dec->free_slot_bits[full_free_w] &= (~uint64_t{0u} << (dec->K & 63u));
        }
        const uint32_t full_st_w = dec->K >> 5u;
        for (uint32_t w = 0u; w < full_st_w; ++w) {
            dec->slot_state_2b[w] = 0xAAAAAAAAAAAAAAAAULL;
        }
        if ((dec->K & 31u) != 0u) {
            const uint32_t rem_bits = (dec->K & 31u) * 2u;
            const uint64_t mask     = (uint64_t{1u} << rem_bits) - 1ULL;
            dec->slot_state_2b[full_st_w] =
                (dec->slot_state_2b[full_st_w] & ~mask) | (0xAAAAAAAAAAAAAAAAULL & mask);
        }
    } else {
        for (uint32_t s = 0u; s < dec->K; ++s) {
            if (dec->get_slot_state(s) == 0u) {
                dec->clear_slot_free_bit(s);
                dec->set_slot_state(s, 2u);
            }
        }
    }
    dec->free_sys_hi   = 0u;
    dec->decoded_ready = true;
}

// BUG-29: Settle all displaced systematic blocks and transition immediately to decoded_ready
// whenever sys_received_count == K (even if displaced_count > 0 because caller still holds
// uncommitted reserved systematic slots; pigeonhole guarantees sufficient extra slots!).
inline WirehairV3Result finalize_l0_systematic_complete(Wh3DecoderBase* dec) noexcept {
    const uint32_t S = dec->block_bytes;
    for (uint32_t e = 0u; e < dec->max_extra_repairs; ++e) {
        dec->extra_pkt_ids[e] = UINT32_MAX;
    }
    if (dec->displaced_count > 0u) {
        // First settle chains into any free home systematic slots (`slot_state(pid) == 0u`),
        // then park remaining `slot_state(pid) == 1u` displaced systematic blocks in extra slots.
        bool progress = true;
        while (progress && dec->displaced_count > 0u) {
            progress = false;
            for (uint32_t r = 0u; r < dec->committed_count && dec->displaced_count > 0u; ++r) {
                const uint32_t pid   = dec->rx_ids[r];
                const uint32_t dslot = dec->get_rx_slot(r);
                if (pid < dec->K && dslot != pid) {
                    const uint8_t home_st = dec->get_slot_state(pid);
                    if (home_st == 0u) {
                        std::memcpy(dec->output_blocks + static_cast<size_t>(pid) * S,
                                    get_decoder_slot_ptr(dec, dslot), S);
                        dec->clear_slot_free_bit(pid);
                        dec->set_slot_state(pid, 2u);
                        dec->set_slot_rx_pos(pid, r);
                        dec->set_rx_slot(r, pid);
                        --dec->displaced_count;
                        release_decoder_slot(dec, dslot);
                        progress = true;
                    } else if (home_st == 2u) {
                        // Home slot holds a redundant repair packet; overwrite/release repair directly!
                        std::memcpy(dec->output_blocks + static_cast<size_t>(pid) * S,
                                    get_decoder_slot_ptr(dec, dslot), S);
                        dec->set_slot_state(pid, 2u);
                        dec->set_slot_rx_pos(pid, r);
                        dec->set_rx_slot(r, pid);
                        --dec->displaced_count;
                        release_decoder_slot(dec, dslot);
                        progress = true;
                    }
                }
            }
        }
        // Any remaining displaced systematic packet has `home_st == 1u` (reserved by caller) or cycles in `< K`.
        for (uint32_t r = 0u; r < dec->committed_count && dec->displaced_count > 0u; ++r) {
            const uint32_t pid   = dec->rx_ids[r];
            const uint32_t dslot = dec->get_rx_slot(r);
            if (pid < dec->K && dslot != pid) {
                if (dslot >= dec->K && dec->get_slot_state(pid) == 1u) {
                    dec->clear_slot_free_bit(dslot);
                    dec->set_slot_state(dslot, 2u);
                    dec->extra_pkt_ids[dslot - dec->K] = pid;
                    dec->set_rx_slot(r, pid);
                    --dec->displaced_count;
                } else if (dslot < dec->K && dec->get_slot_state(pid) == 1u) {
                    uint32_t chosen_e = UINT32_MAX;
                    for (uint32_t e = 0u; e < dec->max_extra_repairs; ++e) {
                        if (dec->extra_pkt_ids[e] == UINT32_MAX &&
                            dec->get_slot_state(dec->K + e) != 1u) {
                            // Prefer free or repair-holding extra slots over displaced-sys extra slots
                            if (dec->get_slot_state(dec->K + e) == 0u ||
                                (dec->get_slot_state(dec->K + e) == 2u &&
                                 dec->rx_ids[dec->get_slot_rx_pos(dec->K + e)] >= dec->K)) {
                                chosen_e = e;
                                break;
                            }
                        }
                    }
                    if (chosen_e == UINT32_MAX) return WirehairV3_PoolFull;
                    const uint32_t eslot = dec->K + chosen_e;
                    std::memcpy(dec->extra_blocks + static_cast<size_t>(chosen_e) * S,
                                dec->output_blocks + static_cast<size_t>(dslot) * S, S);
                    dec->clear_slot_free_bit(eslot);
                    dec->set_slot_state(eslot, 2u);
                    dec->extra_pkt_ids[chosen_e] = pid;
                    dec->set_rx_slot(r, pid);
                    --dec->displaced_count;
                    release_decoder_slot(dec, dslot);
                    // Settle any packet whose home slot was `dslot`!
                    for (uint32_t r2 = 0u; r2 < dec->committed_count && dec->displaced_count > 0u; ++r2) {
                        if (dec->rx_ids[r2] == dslot && dec->get_rx_slot(r2) != dslot) {
                            const uint32_t ds2 = dec->get_rx_slot(r2);
                            std::memcpy(dec->output_blocks + static_cast<size_t>(dslot) * S,
                                        get_decoder_slot_ptr(dec, ds2), S);
                            dec->clear_slot_free_bit(dslot);
                            dec->set_slot_state(dslot, 2u);
                            dec->set_slot_rx_pos(dslot, r2);
                            dec->set_rx_slot(r2, dslot);
                            --dec->displaced_count;
                            release_decoder_slot(dec, ds2);
                            break;
                        }
                    }
                } else if (dslot < dec->K && dec->get_slot_state(pid) == 3u) {
                    // Cycle among displaced systematic blocks `< K`: untangle by pairwise swapping `r` home!
                    const uint32_t r_other = dec->get_slot_rx_pos(pid);
                    swap_slot_bytes(dec->output_blocks + static_cast<size_t>(pid) * S,
                                    dec->output_blocks + static_cast<size_t>(dslot) * S, S);
                    dec->set_slot_state(pid, 2u);
                    dec->set_slot_rx_pos(pid, r);
                    dec->set_rx_slot(r, pid);
                    --dec->displaced_count;
                    if (dec->rx_ids[r_other] == dslot) {
                        dec->set_slot_state(dslot, 2u);
                        dec->set_slot_rx_pos(dslot, r_other);
                        dec->set_rx_slot(r_other, dslot);
                        --dec->displaced_count;
                    } else {
                        dec->set_slot_state(dslot, 3u);
                        dec->set_slot_rx_pos(dslot, r_other);
                        dec->set_rx_slot(r_other, dslot);
                    }
                }
            }
        }
    }
    finalize_post_decode_slots(dec);
    return WirehairV3_Success;
}

inline bool lookup_repair_hash(Wh3DecoderBase* dec,
                               uint32_t repair_id,
                               uint32_t& out_hidx,
                               uint32_t& out_rx_pos) noexcept {
    ensure_repair_hash_initialized(dec);
    const uint32_t hcap = dec->hash_cap;
    const uint32_t h32  = static_cast<uint32_t>(
        (static_cast<uint64_t>(repair_id) * 0x9E3779B97F4A7C15ULL) >> 32u);
    uint32_t hidx = static_cast<uint32_t>((static_cast<uint64_t>(h32) * hcap) >> 32u);
    // Monotonic/fresh repair ID fastpath: strictly larger than every committed repair ID so far
    // cannot exist in the table, avoiding random L2/L3 loads into `rx_ids[pos]` on linear probes!
    if (repair_id > dec->max_repair_id) {
        if (dec->small_pool) {
            const uint16_t* tbl = dec->hash_rx_pos16;
            while (tbl[hidx] != 0xFFFFu) {
                if (++hidx == hcap) hidx = 0u;
            }
        } else {
            const uint32_t* tbl = dec->hash_rx_pos32;
            while (tbl[hidx] != UINT32_MAX) {
                if (++hidx == hcap) hidx = 0u;
            }
        }
        out_hidx   = hidx;
        out_rx_pos = UINT32_MAX;
        return false;
    }
    for (;;) {
        const uint32_t pos = dec->get_hash_pos(hidx);
        if (pos == UINT32_MAX) {
            out_hidx   = hidx;
            out_rx_pos = UINT32_MAX;
            return false;
        }
        if (dec->rx_ids[pos] == repair_id) {
            out_hidx   = hidx;
            out_rx_pos = pos;
            return true;
        }
        if (++hidx == hcap) hidx = 0u;
    }
}

inline void rebuild_fsm_hash_and_slot_pos(Wh3DecoderBase* dec) noexcept {
    dec->repair_hash_initialized = false;
    dec->max_repair_id           = 0u;
    ensure_repair_hash_initialized(dec);
    for (uint32_t r = 0u; r < dec->committed_count; ++r) {
        const uint32_t slot = dec->get_rx_slot(r);
        const uint32_t pid  = dec->rx_ids[r];
        dec->set_slot_rx_pos(slot, r);
        if (pid < dec->K && slot != pid && dec->get_slot_state(pid) == 1u) {
            dec->set_slot_rx_pos(pid, r);
        }
        if (pid >= dec->K) {
            uint32_t hidx = 0u, dummy = UINT32_MAX;
            if (!lookup_repair_hash(dec, pid, hidx, dummy)) {
                dec->set_hash_pos(hidx, r);
                if (pid > dec->max_repair_id) dec->max_repair_id = pid;
            }
        }
    }
}

// BUG-15: Shared executor validator & normalizer
WirehairV3Result validate_and_normalize_exec(const WirehairV3Exec& in,
                                             WirehairV3Exec& out) noexcept {
    if (in.reserved != 0u) return WirehairV3_ReservedNonzero;
    if (in.parallel_for == nullptr) {
        if (in.max_workers > 1u) return WirehairV3_InvalidInput;
        out.parallel_for = nullptr;
        out.exec_ctx     = nullptr;
        out.max_workers  = 1u;
        out.reserved     = 0u;
        return WirehairV3_Success;
    }
    if (in.max_workers == 0u || in.max_workers > WIREHAIR_V3_MAX_WORKERS) {
        return WirehairV3_InvalidInput;
    }
    if (in.max_workers == 1u) {
        out.parallel_for = nullptr;
        out.exec_ctx     = nullptr;
        out.max_workers  = 1u;
        out.reserved     = 0u;
        return WirehairV3_Success;
    }
    out = in;
    return WirehairV3_Success;
}

WirehairV3Result validate_descriptor_struct(const WirehairV3Descriptor* desc,
                                            uint32_t& out_K,
                                            uint32_t& out_final_bytes) noexcept {
    if (desc == nullptr) return WirehairV3_InvalidInput;
    if (desc->magic[0] != 'W' || desc->magic[1] != 'H' ||
        desc->magic[2] != 'V' || desc->magic[3] != '3') {
        return WirehairV3_InvalidInput;
    }
    if (desc->encoding_version != WIREHAIR_V3_ENCODING_VERSION) {
        return WirehairV3_UnsupportedVersion;
    }
    if (desc->profile_id != WIREHAIR_V3_PROFILE_STANDARD_2026_12) {
        return WirehairV3_UnsupportedProfile;
    }
    if (desc->block_bytes < WIREHAIR_V3_MIN_BLOCK_BYTES ||
        desc->block_bytes > WIREHAIR_V3_MAX_BLOCK_BYTES ||
        desc->message_bytes == 0ULL ||
        desc->message_bytes > static_cast<uint64_t>(~size_t{0u})) {
        return WirehairV3_InvalidSize;
    }

    const uint64_t bb  = desc->block_bytes;
    const uint64_t q   = desc->message_bytes / bb;
    const uint64_t rem = desc->message_bytes % bb;
    const uint64_t k64 = q + ((rem != 0ULL) ? 1ULL : 0ULL);
    if (k64 < WIREHAIR_V3_MIN_BLOCKS || k64 > WIREHAIR_V3_MAX_BLOCKS ||
        k64 > static_cast<uint64_t>(~size_t{0u}) / bb) {
        return WirehairV3_InvalidSize;
    }

    out_K           = static_cast<uint32_t>(k64);
    out_final_bytes = (rem != 0ULL) ? static_cast<uint32_t>(rem) : desc->block_bytes;
    return WirehairV3_Success;
}

WirehairV3Result validate_encoder_options(const WirehairV3EncoderOptions* options,
                                          WirehairV3EncoderOptions& norm_out) noexcept {
    norm_out = {};
    norm_out.struct_bytes     = sizeof(WirehairV3EncoderOptions);
    norm_out.options_version  = WIREHAIR_V3_API_VERSION;
    norm_out.source_policy    = WirehairV3Source_PreparedFast;
    norm_out.isa_override     = WirehairV3Isa_Auto;
    norm_out.exec.max_workers = 1u;

    if (options == nullptr) return WirehairV3_Success;
    if (options->struct_bytes != sizeof(WirehairV3EncoderOptions)) return WirehairV3_InvalidSize;
    if (options->options_version != WIREHAIR_V3_API_VERSION) return WirehairV3_UnsupportedVersion;
    if (options->reserved != 0ULL) return WirehairV3_ReservedNonzero;

    WirehairV3Exec norm_exec{};
    const WirehairV3Result eres = validate_and_normalize_exec(options->exec, norm_exec);
    if (eres != WirehairV3_Success) return eres;

    if (options->source_policy != WirehairV3Source_BorrowedImmutable &&
        options->source_policy != WirehairV3Source_OwnedCopy &&
        options->source_policy != WirehairV3Source_PreparedFast) {
        return WirehairV3_InvalidInput;
    }
    if (static_cast<uint32_t>(options->isa_override) > static_cast<uint32_t>(WirehairV3Isa_NEON_PMULL)) {
        return WirehairV3_InvalidInput;
    }
    if (select_wh3_kernels(static_cast<uint32_t>(options->isa_override)) == nullptr) {
        return WirehairV3_InvalidInput;
    }
    norm_out      = *options;
    norm_out.exec = norm_exec;
    return WirehairV3_Success;
}

WirehairV3Result validate_decoder_options(const WirehairV3DecoderOptions* options,
                                          uint32_t K,
                                          uint32_t block_bytes,
                                          WirehairV3DecoderOptions& norm_out) noexcept {
    norm_out = {};
    norm_out.struct_bytes      = sizeof(WirehairV3DecoderOptions);
    norm_out.options_version   = WIREHAIR_V3_API_VERSION;
    norm_out.max_extra_repairs = 16u;
    norm_out.isa_override      = WirehairV3Isa_Auto;
    norm_out.exec.max_workers  = 1u;

    if (options == nullptr) return WirehairV3_Success;
    if (options->struct_bytes != sizeof(WirehairV3DecoderOptions)) return WirehairV3_InvalidSize;
    if (options->options_version != WIREHAIR_V3_API_VERSION) return WirehairV3_UnsupportedVersion;
    if (options->reserved != 0ULL) return WirehairV3_ReservedNonzero;
#if (defined(UINTPTR_MAX) && (UINTPTR_MAX <= 0xFFFFFFFFu)) || \
    (!defined(UINTPTR_MAX) && (defined(__ILP32__) || defined(_ILP32) || \
     defined(_M_IX86) || defined(__i386__) || defined(__arm__)))
    if (options->external_ptr_pad != 0u) return WirehairV3_ReservedNonzero;
#endif
    WirehairV3Exec norm_exec{};
    const WirehairV3Result eres = validate_and_normalize_exec(options->exec, norm_exec);
    if (eres != WirehairV3_Success) return eres;

    if (static_cast<uint32_t>(options->isa_override) > static_cast<uint32_t>(WirehairV3Isa_NEON_PMULL)) {
        return WirehairV3_InvalidInput;
    }
    if (select_wh3_kernels(static_cast<uint32_t>(options->isa_override)) == nullptr) {
        return WirehairV3_InvalidInput;
    }
    if (options->max_extra_repairs > 1024u) return WirehairV3_InvalidSize;
    if (options->external_output_buf != nullptr) {
        if (options->external_output_bytes > static_cast<uint64_t>(~size_t{0u})) {
            return WirehairV3_InvalidSize;
        }
        size_t min_ext = 0u;
        if (!wh3_checked_mul_sz(static_cast<size_t>(K), static_cast<size_t>(block_bytes), &min_ext)) {
            return WirehairV3_InvalidSize;
        }
        if (static_cast<size_t>(options->external_output_bytes) < min_ext) {
            return WirehairV3_BufferTooSmall;
        }
    } else if (options->external_output_bytes != 0ULL) {
        return WirehairV3_InvalidInput;
    }
    norm_out      = *options;
    norm_out.exec = norm_exec;
    if (norm_out.max_extra_repairs == 0u) norm_out.max_extra_repairs = 16u;
    return WirehairV3_Success;
}

WirehairV3Result validate_plan_options(const WirehairV3PlanOptions* options,
                                       uint32_t K,
                                       WirehairV3PlanOptions& norm_out) noexcept {
    norm_out = {};
    norm_out.struct_bytes        = sizeof(WirehairV3PlanOptions);
    norm_out.options_version     = WIREHAIR_V3_API_VERSION;
    norm_out.isa_override        = WirehairV3Isa_Auto;
    norm_out.prefix_repair_cache = 0u;
    norm_out.exec.max_workers    = 1u;

    if (options == nullptr) return WirehairV3_Success;
    if (options->struct_bytes != sizeof(WirehairV3PlanOptions)) return WirehairV3_InvalidSize;
    if (options->options_version != WIREHAIR_V3_API_VERSION) return WirehairV3_UnsupportedVersion;
    if (options->reserved != 0ULL) return WirehairV3_ReservedNonzero;

    WirehairV3Exec norm_exec{};
    const WirehairV3Result eres = validate_and_normalize_exec(options->exec, norm_exec);
    if (eres != WirehairV3_Success) return eres;

    if (static_cast<uint32_t>(options->isa_override) > static_cast<uint32_t>(WirehairV3Isa_NEON_PMULL)) {
        return WirehairV3_InvalidInput;
    }
    if (select_wh3_kernels(static_cast<uint32_t>(options->isa_override)) == nullptr) {
        return WirehairV3_InvalidInput;
    }
    if (options->prefix_repair_cache != UINT32_MAX &&
        options->prefix_repair_cache > UINT32_MAX - K) {
        return WirehairV3_InvalidSize;
    }
    norm_out      = *options;
    norm_out.exec = norm_exec;
    return WirehairV3_Success;
}

inline void copy_encoder_layout_fields(Wh3EncoderBase* dst, const Wh3EncoderBase& src) noexcept {
    dst->pm                      = src.pm;
    dst->d_table_64              = src.d_table_64;
    dst->d_tail                  = src.d_tail;
    dst->owned_msg               = src.owned_msg;
    dst->padded_last_blk         = src.padded_last_blk;
    dst->src_ptrs                = src.src_ptrs;
    dst->plan_ws                 = src.plan_ws;
    dst->plan_ws_bytes           = src.plan_ws_bytes;
    dst->exec_scratch            = src.exec_scratch;
    dst->exec_scratch_per_worker = src.exec_scratch_per_worker;
    dst->max_strip_workers       = src.max_strip_workers;
    dst->num_u64_lanes           = src.num_u64_lanes;
    dst->num_strips_64           = src.num_strips_64;
    dst->tail_bytes              = src.tail_bytes;
    dst->use_u32                 = src.use_u32;
    dst->use_direct_w            = src.use_direct_w;
    dst->direct_w_fn             = src.direct_w_fn;
    dst->ext_plan                = src.ext_plan;
    dst->emit_scratch_claim.store(0u, std::memory_order_relaxed);
}

// B-02 + P1-06: Exact 0-heap non-monotone output pointer overlap check across arbitrary `count`
// (`<= 4 KiB` stack: 512-entry in-place heapsort tiles + binary-search suffix sweep).
WH3_NOINLINE bool has_nonmonotone_batch_overlap(void* const* repairs_out,
                                                uint32_t count,
                                                uint32_t S) noexcept {
    if (count <= 1u || S == 0u) return false;
    if (count <= 64u) {
        for (uint32_t i = 1u; i < count; ++i) {
            for (uint32_t j = 0u; j < i; ++j) {
                if (wh3_ranges_overlap(repairs_out[i], S, repairs_out[j], S)) {
                    return true;
                }
            }
        }
        return false;
    }
    for (uint32_t i = 0u; i < count; ++i) {
        const uintptr_t a = reinterpret_cast<uintptr_t>(repairs_out[i]);
        if (a > (~uintptr_t{0u}) - S) return true;
    }
    constexpr uint32_t kTileCap = 512u;
    uintptr_t addrs[kTileCap];
    auto sift_down = [&](uint32_t start, uint32_t end) noexcept {
        uint32_t root = start;
        for (;;) {
            const uint32_t left = 2u * root + 1u;
            if (left >= end) break;
            uint32_t swap_i = root;
            if (addrs[swap_i] < addrs[left]) swap_i = left;
            if (left + 1u < end && addrs[swap_i] < addrs[left + 1u]) swap_i = left + 1u;
            if (swap_i == root) break;
            const uintptr_t tmp = addrs[root];
            addrs[root]   = addrs[swap_i];
            addrs[swap_i] = tmp;
            root          = swap_i;
        }
    };
    for (uint64_t t_beg = 0u; t_beg < static_cast<uint64_t>(count); ) {
        const uint64_t rem   = static_cast<uint64_t>(count) - t_beg;
        const uint32_t t_len = (rem < kTileCap) ? static_cast<uint32_t>(rem) : kTileCap;
        for (uint32_t k = 0u; k < t_len; ++k) {
            addrs[k] = reinterpret_cast<uintptr_t>(repairs_out[static_cast<size_t>(t_beg) + k]);
        }
        for (uint32_t k = t_len / 2u; k > 0u; --k) {
            sift_down(k - 1u, t_len);
        }
        for (uint32_t end = t_len - 1u; end > 0u; --end) {
            const uintptr_t tmp = addrs[0];
            addrs[0]   = addrs[end];
            addrs[end] = tmp;
            sift_down(0u, end);
        }
        for (uint32_t k = 1u; k < t_len; ++k) {
            if (addrs[k] < addrs[k - 1u] + S) {
                return true;
            }
        }
        for (uint64_t j = t_beg + t_len; j < static_cast<uint64_t>(count); ++j) {
            const uintptr_t x = reinterpret_cast<uintptr_t>(repairs_out[static_cast<size_t>(j)]);
            uint32_t lo = 0u, hi = t_len;
            while (lo < hi) {
                const uint32_t mid = lo + ((hi - lo) >> 1u);
                if (addrs[mid] < x) {
                    lo = mid + 1u;
                } else {
                    hi = mid;
                }
            }
            if (lo < t_len && addrs[lo] < x + S) return true;
            if (lo > 0u && x < addrs[lo - 1u] + S) return true;
        }
        t_beg += t_len;
    }
    return false;
}

bool compute_encoder_arena_layout(uint32_t K,
                                  uint32_t S,
                                  uint32_t final_bytes,
                                  const WirehairV3EncoderOptions& opts,
                                  uint8_t* arena_base,
                                  size_t arena_cap,
                                  Wh3EncoderBase** enc_out,
                                  size_t& total_bytes) noexcept {
    total_bytes = 0u;
    Wh3PcParams pm{};
    if (!wh3_get_pc_params(K, &pm)) return false;

    Wh3LayoutPlanner plan(arena_base, arena_cap);
    const uint32_t mw = (opts.exec.parallel_for != nullptr && opts.exec.max_workers > 1u)
        ? opts.exec.max_workers
        : 1u;

    Wh3EncoderBase* enc = nullptr;
    if (!plan.alloc(&enc, 1u, WH3_PH_ALL)) return false;
    if (!wh3_pc_encoder_layout(pm, S, final_bytes, mw, plan, enc)) return false;
    if (!plan.finalize(total_bytes)) return false;

    if (enc != nullptr) {
        enc->pm = pm;
    }
    if (enc_out != nullptr) *enc_out = enc;
    return true;
}

bool compute_decoder_arena_layout(uint32_t K,
                                  uint32_t S,
                                  const WirehairV3DecoderOptions& opts,
                                  uint8_t* arena_base,
                                  size_t arena_cap,
                                  Wh3DecoderBase** dec_out,
                                  size_t& total_bytes) noexcept {
    total_bytes = 0u;
    Wh3PcParams pm{};
    if (!wh3_get_pc_params(K, &pm)) return false;

    Wh3LayoutPlanner plan(arena_base, arena_cap);
    const uint32_t extra = opts.max_extra_repairs;
    if (K > UINT32_MAX - extra) return false;
    size_t k_storage = 0u, extra_storage = 0u;
    if (!wh3_checked_mul_sz(static_cast<size_t>(K), static_cast<size_t>(S), &k_storage) ||
        !wh3_checked_mul_sz(static_cast<size_t>(extra), static_cast<size_t>(S), &extra_storage)) {
        return false;
    }
    const uint32_t pool_cap = K + extra;
    if (pool_cap > UINT32_MAX - (pool_cap >> 2u) - 32u) return false;

    const bool     small_pool = (pool_cap < 65535u);
    const uint32_t sys_words  = (K + 63u) / 64u;
    const uint32_t free_words = (pool_cap + 63u) / 64u;
    const uint32_t st_words   = (pool_cap + 31u) / 32u;
    const uint32_t hash_cap   = pool_cap + (pool_cap >> 2u) + 32u;

    Wh3DecoderBase* dec = nullptr;
    if (!plan.alloc(&dec, 1u, WH3_PH_ALL)) return false;

    if (opts.external_output_buf == nullptr) {
        if (!plan.alloc(dec ? &dec->output_blocks : nullptr, k_storage, WH3_PH_ALL)) return false;
    }
    if (!plan.alloc(dec ? &dec->extra_blocks : nullptr, extra_storage, WH3_PH_ALL)) return false;
    if (!plan.alloc(dec ? &dec->extra_pkt_ids : nullptr, extra, WH3_PH_ALL)) return false;
    if (!plan.alloc(dec ? &dec->sys_received_bits : nullptr, sys_words, WH3_PH_ALL)) return false;
    if (!plan.alloc(dec ? &dec->free_slot_bits : nullptr, free_words, WH3_PH_ALL)) return false;
    if (!plan.alloc(dec ? &dec->slot_state_2b : nullptr, st_words, WH3_PH_ALL)) return false;

    const uint32_t mw = (opts.exec.parallel_for != nullptr && opts.exec.max_workers > 1u)
        ? opts.exec.max_workers
        : 1u;
    if (!wh3_pc_decoder_layout(pm, S, extra, mw, plan, dec)) return false;

    constexpr uint32_t kHashMask   = WH3_PH_FSM_HASH | WH3_PH_SOLVE_COMP;
    constexpr uint32_t kRxMetaMask = WH3_PH_FSM_HASH | WH3_PH_SOLVE_COMP | WH3_PH_SOLVE_PREVAL;
    if (small_pool) {
        if (!plan.alloc(dec ? &dec->hash_rx_pos16 : nullptr, hash_cap, kHashMask)) return false;
        if (!plan.alloc(dec ? &dec->slot_rx_pos16 : nullptr, pool_cap, kHashMask)) return false;
        if (!plan.alloc(dec ? &dec->rx_ids : nullptr, pool_cap, kRxMetaMask)) return false;
        if (!plan.alloc(dec ? &dec->rx_slots16 : nullptr, pool_cap, kRxMetaMask)) return false;
        if (dec != nullptr) {
            dec->rx_slots32    = nullptr;
            dec->hash_rx_pos32 = nullptr;
            dec->slot_rx_pos32 = nullptr;
        }
    } else {
        if (!plan.alloc(dec ? &dec->hash_rx_pos32 : nullptr, hash_cap, kHashMask)) return false;
        if (!plan.alloc(dec ? &dec->slot_rx_pos32 : nullptr, pool_cap, kHashMask)) return false;
        if (!plan.alloc(dec ? &dec->rx_ids : nullptr, pool_cap, kRxMetaMask)) return false;
        if (!plan.alloc(dec ? &dec->rx_slots32 : nullptr, pool_cap, kRxMetaMask)) return false;
        if (dec != nullptr) {
            dec->rx_slots16    = nullptr;
            dec->hash_rx_pos16 = nullptr;
            dec->slot_rx_pos16 = nullptr;
        }
    }

    if (!plan.finalize(total_bytes)) return false;
    // BUG-19: Ensure joint external_output_bytes + arena_bytes does not wrap size_t on ILP32
    if (opts.external_output_buf != nullptr) {
        size_t joint_bytes = 0u;
        if (!wh3_checked_add_sz(total_bytes, static_cast<size_t>(opts.external_output_bytes), &joint_bytes)) {
            return false;
        }
    }
    if (dec != nullptr) {
        if (opts.external_output_buf != nullptr) {
            dec->output_blocks        = static_cast<uint8_t*>(opts.external_output_buf);
            dec->uses_external_output = true;
        } else {
            dec->uses_external_output = false;
        }
        dec->pm            = pm;
        dec->small_pool    = small_pool;
        dec->free_words    = free_words;
        dec->pool_capacity = pool_cap;
        dec->hash_cap      = hash_cap;
    }
    if (dec_out != nullptr) *dec_out = dec;
    return true;
}

// Internal commit helper accepting an optional pre-probed empty repair hash bucket `known_new_hidx`
// (`UINT32_MAX` when unknown) so `push_packet` performs only 1 repair hash probe instead of 2 (OPT-13b).
WirehairV3Result decoder_commit_slot_impl(Wh3DecoderBase* dec,
                                          uint32_t slot,
                                          uint32_t packet_id,
                                          uint32_t data_bytes,
                                          uint32_t known_new_hidx) noexcept {
    if (dec == nullptr || dec->magic != WH3_DECODER_MAGIC) return WirehairV3_InvalidInput;
    if (slot >= dec->pool_capacity || dec->get_slot_state(slot) != 1u) return WirehairV3_InvalidInput;

    uint8_t* slot_ptr = get_decoder_slot_ptr(dec, slot);
    const uint32_t expected_bytes = (packet_id + 1u == dec->K) ? dec->final_block_bytes : dec->block_bytes;

    auto release_or_settle_reserved_slot = [&](uint32_t rel_slot) noexcept {
        while (dec->displaced_count > 0u && rel_slot < dec->K &&
               ((dec->sys_received_bits[rel_slot >> 6u] >> (rel_slot & 63u)) & 1ULL) != 0ULL) {
            const uint32_t r0 = find_displaced_sys_rx_pos(dec, rel_slot);
            if (r0 == UINT32_MAX) break;
            const uint32_t dslot = dec->get_rx_slot(r0);
            std::memcpy(get_decoder_slot_ptr(dec, rel_slot), get_decoder_slot_ptr(dec, dslot), dec->block_bytes);
            dec->set_slot_state(rel_slot, 2u);
            dec->set_slot_rx_pos(rel_slot, r0);
            dec->set_rx_slot(r0, rel_slot);
            --dec->displaced_count;
            rel_slot = dslot;
        }
        release_decoder_slot(dec, rel_slot);
    };

    if (dec->decoded_ready) {
        if (slot < dec->K) {
            uint32_t b_e = UINT32_MAX;
            for (uint32_t e = 0u; e < dec->max_extra_repairs; ++e) {
                if (dec->extra_pkt_ids[e] == slot && dec->get_slot_state(dec->K + e) == 2u) {
                    b_e = e;
                    break;
                }
            }
            const uint8_t* backup_ptr = (b_e != UINT32_MAX)
                ? (dec->extra_blocks + static_cast<size_t>(b_e) * dec->block_bytes)
                : nullptr;
            auto restore_and_seal_sys = [&]() noexcept {
                if (backup_ptr != nullptr) {
                    std::memcpy(slot_ptr, backup_ptr, dec->block_bytes);
                    dec->extra_pkt_ids[b_e] = UINT32_MAX;
                    release_decoder_slot(dec, dec->K + b_e);
                }
                dec->clear_slot_free_bit(slot);
                dec->set_slot_state(slot, 2u);
            };
            if (data_bytes != expected_bytes) {
                restore_and_seal_sys();
                return WirehairV3_InvalidSize;
            }
            bool match = true;
            if (packet_id < dec->K) {
                const uint8_t* auth_ptr = (packet_id == slot && backup_ptr != nullptr)
                    ? backup_ptr
                    : get_decoded_sys_block_ptr(dec, packet_id);
                match = (std::memcmp(slot_ptr, auth_ptr, expected_bytes) == 0);
            }
            restore_and_seal_sys();
            return match ? WirehairV3_Success : WirehairV3_DuplicateConflict;
        }

        if (data_bytes != expected_bytes) {
            release_decoder_slot(dec, slot);
            return WirehairV3_InvalidSize;
        }
        if (packet_id < dec->K) {
            const uint8_t* home_ptr = get_decoded_sys_block_ptr(dec, packet_id);
            const bool match = (std::memcmp(slot_ptr, home_ptr, expected_bytes) == 0);
            release_decoder_slot(dec, slot);
            return match ? WirehairV3_Success : WirehairV3_DuplicateConflict;
        }
        release_decoder_slot(dec, slot);
        return WirehairV3_Success;
    }

    if (data_bytes != expected_bytes) {
        release_or_settle_reserved_slot(slot);
        return WirehairV3_InvalidSize;
    }

    if (packet_id + 1u == dec->K && expected_bytes < dec->block_bytes) {
        std::memset(slot_ptr + expected_bytes, 0, dec->block_bytes - expected_bytes);
    }

    while (dec->displaced_count > 0u && slot < dec->K &&
           ((dec->sys_received_bits[slot >> 6u] >> (slot & 63u)) & 1ULL) != 0ULL) {
        const uint32_t r0 = find_displaced_sys_rx_pos(dec, slot);
        if (r0 == UINT32_MAX) break;
        const uint32_t dslot = dec->get_rx_slot(r0);
        uint8_t* dptr = get_decoder_slot_ptr(dec, dslot);
        if (packet_id == slot) {
            const bool match = (std::memcmp(slot_ptr, dptr, expected_bytes) == 0);
            if (!match) {
                std::memcpy(slot_ptr, dptr, dec->block_bytes);
            }
            dec->set_slot_state(slot, 2u);
            dec->set_slot_rx_pos(slot, r0);
            dec->set_rx_slot(r0, slot);
            --dec->displaced_count;
            release_decoder_slot(dec, dslot);
            if (!match) return WirehairV3_DuplicateConflict;
            if (dec->sys_received_count == dec->K) {
                return finalize_l0_systematic_complete(dec);
            }
            return WirehairV3_NeedMore;
        }
        swap_slot_bytes(slot_ptr, dptr, dec->block_bytes);
        dec->set_slot_state(slot, 2u);
        dec->set_slot_rx_pos(slot, r0);
        dec->set_rx_slot(r0, slot);
        --dec->displaced_count;
        dec->set_slot_state(dslot, 1u);
        slot     = dslot;
        slot_ptr = dptr;
    }

    if (packet_id < dec->K) {
        const bool already_rx =
            ((dec->sys_received_bits[packet_id >> 6u] >> (packet_id & 63u)) & 1ULL) != 0ULL;
        if (already_rx) {
            const uint8_t* auth_ptr = get_authoritative_sys_ptr(dec, packet_id);
            const bool match = (std::memcmp(slot_ptr, auth_ptr, expected_bytes) == 0);
            release_decoder_slot(dec, slot);
            if (!match) return WirehairV3_DuplicateConflict;
            if (dec->sys_received_count == dec->K) {
                return finalize_l0_systematic_complete(dec);
            }
            return WirehairV3_NeedMore;
        }

        uint32_t stored_slot = packet_id;
        if (slot != packet_id) {
            uint8_t* home_ptr = dec->output_blocks + static_cast<size_t>(packet_id) * dec->block_bytes;
            const uint8_t home_st = dec->get_slot_state(packet_id);
            if (home_st == 0u) {
                dec->clear_slot_free_bit(packet_id);
                std::memcpy(home_ptr, slot_ptr, dec->block_bytes);
                release_decoder_slot(dec, slot);
                stored_slot = packet_id;
            } else if (home_st == 2u || home_st == 3u) {
                const uint32_t parked_rx_pos = dec->get_slot_rx_pos(packet_id);
                const uint32_t parked_pid    = dec->rx_ids[parked_rx_pos];
                swap_slot_bytes(home_ptr, slot_ptr, dec->block_bytes);
                dec->set_slot_state(slot, home_st);
                dec->set_slot_rx_pos(slot, parked_rx_pos);
                dec->set_rx_slot(parked_rx_pos, slot);
                if (home_st == 3u && parked_pid < dec->K && dec->get_slot_state(parked_pid) == 1u) {
                    dec->set_slot_rx_pos(parked_pid, parked_rx_pos);
                }
                stored_slot = packet_id;
            } else {
                stored_slot = slot;
                dec->set_slot_state(slot, 3u);
                ++dec->displaced_count;
            }
        }

        const uint32_t rx_pos = dec->committed_count++;
        if (stored_slot == packet_id) {
            dec->set_slot_state(packet_id, 2u);
        } else if (dec->get_slot_state(packet_id) == 1u) {
            dec->set_slot_rx_pos(packet_id, rx_pos);
        }
        dec->set_slot_rx_pos(stored_slot, rx_pos);
        dec->sys_received_bits[packet_id >> 6u] |= (1ULL << (packet_id & 63u));
        ++dec->sys_received_count;
        dec->rx_ids[rx_pos] = packet_id;
        dec->set_rx_slot(rx_pos, stored_slot);

        if (dec->sys_received_count == dec->K) {
            return finalize_l0_systematic_complete(dec);
        }
        return WirehairV3_NeedMore;
    }

    uint32_t hidx = known_new_hidx;
    if (hidx == UINT32_MAX) {
        uint32_t prev_rx_pos = UINT32_MAX;
        if (lookup_repair_hash(dec, packet_id, hidx, prev_rx_pos)) {
            const uint32_t prev_slot = dec->get_rx_slot(prev_rx_pos);
            const uint8_t* prev_ptr  = get_decoder_slot_ptr(dec, prev_slot);
            const bool match = (std::memcmp(slot_ptr, prev_ptr, expected_bytes) == 0);
            release_decoder_slot(dec, slot);
            if (!match) return WirehairV3_DuplicateConflict;
            if (dec->sys_received_count == dec->K) {
                return finalize_l0_systematic_complete(dec);
            }
            return WirehairV3_NeedMore;
        }
    }

    const uint32_t rx_pos = dec->committed_count++;
    dec->set_slot_state(slot, 2u);
    dec->set_slot_rx_pos(slot, rx_pos);
    dec->rx_ids[rx_pos] = packet_id;
    dec->set_rx_slot(rx_pos, slot);
    dec->set_hash_pos(hidx, rx_pos);
    if (packet_id > dec->max_repair_id) dec->max_repair_id = packet_id;

    return WirehairV3_NeedMore;
}

}  // namespace
}  // namespace v3
}  // namespace wirehair

using namespace wirehair::v3;

extern "C" {

const char* wirehair_v3_result_string(WirehairV3Result result) {
    switch (result) {
        case WirehairV3_Success:            return "WirehairV3_Success";
        case WirehairV3_NeedMore:           return "WirehairV3_NeedMore";
        case WirehairV3_InvalidInput:       return "WirehairV3_InvalidInput";
        case WirehairV3_InvalidSize:        return "WirehairV3_InvalidSize";
        case WirehairV3_UnsupportedVersion: return "WirehairV3_UnsupportedVersion";
        case WirehairV3_UnsupportedProfile: return "WirehairV3_UnsupportedProfile";
        case WirehairV3_ReservedNonzero:    return "WirehairV3_ReservedNonzero";
        case WirehairV3_BufferTooSmall:     return "WirehairV3_BufferTooSmall";
        case WirehairV3_UnalignedArena:     return "WirehairV3_UnalignedArena";
        case WirehairV3_PoolFull:           return "WirehairV3_PoolFull";
        case WirehairV3_DuplicateConflict:  return "WirehairV3_DuplicateConflict";
        case WirehairV3_BadSeed:            return "WirehairV3_BadSeed";
        case WirehairV3_NotReady:           return "WirehairV3_NotReady";
        case WirehairV3Result_Padding:
        default:                            return "WirehairV3_Unknown";
    }
}

const char* wirehair_v3_active_isa_name(WirehairV3IsaOverride isa_override) {
    const Wh3KernelTable* kt = select_wh3_kernels(static_cast<uint32_t>(isa_override));
    return (kt != nullptr) ? kt->name : nullptr;
}

WirehairV3Result wirehair_v3_descriptor_init(
    WirehairV3Descriptor* desc_out,
    uint64_t profile_id,
    uint64_t message_bytes,
    uint32_t block_bytes,
    uint32_t seed)
{
    if (desc_out == nullptr) return WirehairV3_InvalidInput;
    WirehairV3Descriptor d{};
    d.magic[0]         = 'W';
    d.magic[1]         = 'H';
    d.magic[2]         = 'V';
    d.magic[3]         = '3';
    d.encoding_version = WIREHAIR_V3_ENCODING_VERSION;
    d.profile_id       = (profile_id == 0ULL) ? WIREHAIR_V3_PROFILE_DEFAULT : profile_id;
    d.message_bytes    = message_bytes;
    d.block_bytes      = block_bytes;
    d.seed             = seed;

    uint32_t K = 0u, fb = 0u;
    const WirehairV3Result vres = validate_descriptor_struct(&d, K, fb);
    if (vres != WirehairV3_Success) return vres;

    *desc_out = d;
    return WirehairV3_Success;
}

WirehairV3Result wirehair_v3_descriptor_serialize(
    const WirehairV3Descriptor* desc,
    void* bytes_out,
    size_t capacity)
{
    if (desc == nullptr || bytes_out == nullptr) return WirehairV3_InvalidInput;
    if (wh3_ranges_overlap(desc, sizeof(*desc), bytes_out, WIREHAIR_V3_DESCRIPTOR_BYTES)) {
        return WirehairV3_InvalidInput;
    }
    uint32_t K = 0u, fb = 0u;
    const WirehairV3Result vres = validate_descriptor_struct(desc, K, fb);
    if (vres != WirehairV3_Success) return vres;
    if (capacity < WIREHAIR_V3_DESCRIPTOR_BYTES) return WirehairV3_BufferTooSmall;

    auto* p = static_cast<uint8_t*>(bytes_out);
    p[0] = 'W'; p[1] = 'H'; p[2] = 'V'; p[3] = '3';
    wh3_store_le32(p +  4u, desc->encoding_version);
    wh3_store_le64(p +  8u, desc->profile_id);
    wh3_store_le64(p + 16u, desc->message_bytes);
    wh3_store_le32(p + 24u, desc->block_bytes);
    wh3_store_le32(p + 28u, desc->seed);
    return WirehairV3_Success;
}

WirehairV3Result wirehair_v3_descriptor_validate(
    const void* bytes,
    size_t byte_len,
    WirehairV3Descriptor* desc_out)
{
    if (bytes == nullptr) return WirehairV3_InvalidInput;
    if (byte_len != WIREHAIR_V3_DESCRIPTOR_BYTES) return WirehairV3_InvalidSize;
    if (desc_out != nullptr &&
        wh3_ranges_overlap(bytes, WIREHAIR_V3_DESCRIPTOR_BYTES, desc_out, sizeof(*desc_out))) {
        return WirehairV3_InvalidInput;
    }

    const auto* p = static_cast<const uint8_t*>(bytes);
    WirehairV3Descriptor d{};
    std::memcpy(d.magic, p, 4u);
    d.encoding_version = wh3_load_le32(p + 4u);
    d.profile_id       = wh3_load_le64(p + 8u);
    d.message_bytes    = wh3_load_le64(p + 16u);
    d.block_bytes      = wh3_load_le32(p + 24u);
    d.seed             = wh3_load_le32(p + 28u);

    uint32_t K = 0u, fb = 0u;
    const WirehairV3Result vres = validate_descriptor_struct(&d, K, fb);
    if (vres != WirehairV3_Success) return vres;

    if (desc_out != nullptr) *desc_out = d;
    return WirehairV3_Success;
}

WirehairV3Result wirehair_v3_plan_requirements(
    uint64_t profile_id,
    uint32_t block_count,
    uint32_t seed,
    const WirehairV3PlanOptions* options,
    WirehairV3PlanRequirements* req_out)
{
    if (req_out == nullptr) return WirehairV3_InvalidInput;
    if (options != nullptr && wh3_ranges_overlap(req_out, sizeof(*req_out), options, sizeof(*options))) {
        return WirehairV3_InvalidInput;
    }
    const uint64_t eff_prof = (profile_id == 0ULL) ? WIREHAIR_V3_PROFILE_DEFAULT : profile_id;
    if (eff_prof != WIREHAIR_V3_PROFILE_STANDARD_2026_12_R2) {
        return WirehairV3_UnsupportedProfile;
    }
    if (block_count < WIREHAIR_V3_MIN_BLOCKS || block_count > WIREHAIR_V3_MAX_BLOCKS) {
        return WirehairV3_InvalidSize;
    }
    Wh3PcParams pm{};
    if (!wh3_get_pc_params(block_count, &pm)) return WirehairV3_InvalidSize;

    WirehairV3PlanOptions norm{};
    const WirehairV3Result ores = validate_plan_options(options, block_count, norm);
    if (ores != WirehairV3_Success) return ores;

    const uint32_t mw = (norm.exec.parallel_for != nullptr && norm.exec.max_workers > 1u)
        ? norm.exec.max_workers : 1u;
    Wh3LayoutPlanner layout(nullptr, 0u);
    Wh3EncoderPlanBase* dummy = nullptr;
    size_t total = 0u;
    if (!layout.alloc(&dummy, 1u, WH3_PH_ALL) ||
        !wh3_pc_plan_layout(pm, mw, norm.prefix_repair_cache, layout, nullptr) ||
        !layout.finalize(total)) {
        return WirehairV3_InvalidSize;
    }

    req_out->arena_bytes     = total;
    req_out->profile_id      = eff_prof;
    req_out->block_count     = block_count;
    req_out->seed            = seed;
    req_out->arena_alignment = WIREHAIR_V3_ARENA_ALIGNMENT;
    req_out->regime          = wh3_use_u32_indices(pm, 0u) ? WirehairV3Regime_Pc32 : WirehairV3Regime_Pc16;
    return WirehairV3_Success;
}

WirehairV3Result wirehair_v3_plan_init(
    uint64_t profile_id,
    uint32_t block_count,
    uint32_t seed,
    const WirehairV3PlanOptions* options,
    void* plan_arena,
    size_t plan_arena_bytes,
    WirehairV3EncoderPlan** plan_out)
{
    if (plan_out == nullptr) return WirehairV3_InvalidInput;
    if ((plan_arena != nullptr && wh3_ranges_overlap(plan_out, sizeof(*plan_out), plan_arena, plan_arena_bytes)) ||
        (options != nullptr && wh3_ranges_overlap(plan_out, sizeof(*plan_out), options, sizeof(*options)))) {
        return WirehairV3_InvalidInput;
    }
    *plan_out = nullptr;
    if (plan_arena == nullptr) return WirehairV3_InvalidInput;
    if ((reinterpret_cast<uintptr_t>(plan_arena) & (WIREHAIR_V3_ARENA_ALIGNMENT - 1u)) != 0u) {
        return WirehairV3_UnalignedArena;
    }

    const uint64_t eff_prof = (profile_id == 0ULL) ? WIREHAIR_V3_PROFILE_DEFAULT : profile_id;
    if (eff_prof != WIREHAIR_V3_PROFILE_STANDARD_2026_12_R2) {
        return WirehairV3_UnsupportedProfile;
    }
    if (block_count < WIREHAIR_V3_MIN_BLOCKS || block_count > WIREHAIR_V3_MAX_BLOCKS) {
        return WirehairV3_InvalidSize;
    }
    Wh3PcParams pm{};
    if (!wh3_get_pc_params(block_count, &pm)) return WirehairV3_InvalidSize;

    WirehairV3PlanOptions norm{};
    WirehairV3Result res = validate_plan_options(options, block_count, norm);
    if (res != WirehairV3_Success) return res;

    // P-07: Single-pass checked layout on `stack_plan` (0 writes to `plan_arena` on undersized buffer!)
    const uint32_t mw = (norm.exec.parallel_for != nullptr && norm.exec.max_workers > 1u)
        ? norm.exec.max_workers : 1u;
    Wh3EncoderPlanBase stack_plan{};
    Wh3EncoderPlanBase* dummy_hdr = nullptr;
    Wh3LayoutPlanner layout(static_cast<uint8_t*>(plan_arena), plan_arena_bytes);
    size_t bound_bytes = 0u;
    if (!layout.alloc(&dummy_hdr, 1u, WH3_PH_ALL) ||
        !wh3_pc_plan_layout(pm, mw, norm.prefix_repair_cache, layout, &stack_plan) ||
        !layout.finalize(bound_bytes)) {
        return layout.too_small ? WirehairV3_BufferTooSmall : WirehairV3_InvalidSize;
    }

    Wh3EncoderPlanBase* p = ::new (plan_arena) Wh3EncoderPlanBase(stack_plan);
    p->magic             = WH3_PLAN_MAGIC;
    p->regime            = wh3_use_u32_indices(pm, 0u) ? WirehairV3Regime_Pc32 : WirehairV3Regime_Pc16;
    p->profile_id        = eff_prof;
    p->K                 = block_count;
    p->seed              = seed;
    p->isa_override      = static_cast<uint32_t>(norm.isa_override);
    p->pad0              = 0u;
    p->kernels           = select_wh3_kernels(static_cast<uint32_t>(norm.isa_override));
    p->direct_w_fn       = select_wh3_direct_w_emitter(p->kernels->isa_id);
    p->arena_base        = static_cast<uint8_t*>(plan_arena);
    p->arena_cap         = plan_arena_bytes;
    p->pm                = pm;
    p->compiled_plan     = nullptr;

    wh3_derive_prf_keys_konly(eff_prof, seed, block_count, *p->kernels, &p->keys);

    res = wh3_pc_plan_compile(p, &norm.exec);
    if (res != WirehairV3_Success) {
        p->magic = 0u;
        return res;
    }

    *plan_out = reinterpret_cast<WirehairV3EncoderPlan*>(p);
    return WirehairV3_Success;
}

WirehairV3Result wirehair_v3_encoder_requirements_with_plan(
    const WirehairV3EncoderPlan* plan,
    const WirehairV3Descriptor* desc,
    const WirehairV3EncoderOptions* options,
    WirehairV3Requirements* req_out)
{
    if (plan == nullptr || req_out == nullptr) return WirehairV3_InvalidInput;
    const auto* p = reinterpret_cast<const Wh3EncoderPlanBase*>(plan);
    if (p->magic != WH3_PLAN_MAGIC || p->compiled_plan == nullptr) return WirehairV3_InvalidInput;
    if (wh3_ranges_overlap(req_out, sizeof(*req_out), p->arena_base, p->arena_cap) ||
        (desc != nullptr && wh3_ranges_overlap(req_out, sizeof(*req_out), desc, sizeof(*desc))) ||
        (options != nullptr && wh3_ranges_overlap(req_out, sizeof(*req_out), options, sizeof(*options)))) {
        return WirehairV3_InvalidInput;
    }

    uint32_t K = 0u, fb = 0u;
    WirehairV3Result res = validate_descriptor_struct(desc, K, fb);
    if (res != WirehairV3_Success) return res;
    if (desc->profile_id != p->profile_id) return WirehairV3_UnsupportedProfile;
    if (K != p->K || desc->seed != p->seed) return WirehairV3_InvalidInput;

    WirehairV3EncoderOptions norm{};
    res = validate_encoder_options(options, norm);
    if (res != WirehairV3_Success) return res;

    const uint32_t mw = (norm.exec.parallel_for != nullptr && norm.exec.max_workers > 1u)
        ? norm.exec.max_workers : 1u;
    Wh3LayoutPlanner layout(nullptr, 0u);
    Wh3EncoderBase* dummy = nullptr;
    size_t total = 0u;
    if (!layout.alloc(&dummy, 1u, WH3_PH_ALL) ||
        !wh3_pc_encoder_layout_with_plan(*p, desc->block_bytes, fb, norm.source_policy, mw, layout, nullptr) ||
        !layout.finalize(total)) {
        return WirehairV3_InvalidSize;
    }

    req_out->arena_bytes       = total;
    req_out->message_bytes     = desc->message_bytes;
    req_out->block_bytes       = desc->block_bytes;
    req_out->final_block_bytes = fb;
    req_out->block_count       = K;
    req_out->arena_alignment   = WIREHAIR_V3_ARENA_ALIGNMENT;
    req_out->regime            = p->regime;
    req_out->reserved          = 0u;
    return WirehairV3_Success;
}

WirehairV3Result wirehair_v3_encoder_init_with_plan(
    const WirehairV3EncoderPlan* plan,
    const WirehairV3Descriptor* desc,
    const void* message,
    const WirehairV3EncoderOptions* options,
    void* arena,
    size_t arena_bytes,
    WirehairV3Encoder** encoder_out)
{
    if (encoder_out == nullptr) return WirehairV3_InvalidInput;
    const auto* p = reinterpret_cast<const Wh3EncoderPlanBase*>(plan);
    if ((arena != nullptr && wh3_ranges_overlap(encoder_out, sizeof(*encoder_out), arena, arena_bytes)) ||
        (desc != nullptr && wh3_ranges_overlap(encoder_out, sizeof(*encoder_out), desc, sizeof(*desc))) ||
        (options != nullptr && wh3_ranges_overlap(encoder_out, sizeof(*encoder_out), options, sizeof(*options)))) {
        return WirehairV3_InvalidInput;
    }
    if (p != nullptr && p->magic == WH3_PLAN_MAGIC &&
        wh3_ranges_overlap(encoder_out, sizeof(*encoder_out), p->arena_base, p->arena_cap)) {
        return WirehairV3_InvalidInput;
    }
    WirehairV3Descriptor desc_snap{};
    uint32_t block_count = 0u, final_block_bytes = 0u;
    WirehairV3Result dres_pre = WirehairV3_InvalidInput;
    if (desc != nullptr) {
        desc_snap = *desc;
        if (message != nullptr && desc_snap.message_bytes > 0u &&
            desc_snap.message_bytes <= static_cast<uint64_t>(static_cast<size_t>(-1)) &&
            wh3_ranges_overlap(encoder_out, sizeof(*encoder_out), message, static_cast<size_t>(desc_snap.message_bytes))) {
            return WirehairV3_InvalidInput;
        }
        dres_pre  = validate_descriptor_struct(&desc_snap, block_count, final_block_bytes);
    }
    *encoder_out = nullptr;
    if (p == nullptr || p->magic != WH3_PLAN_MAGIC || p->compiled_plan == nullptr ||
        desc == nullptr || message == nullptr || arena == nullptr) {
        return WirehairV3_InvalidInput;
    }
    if ((reinterpret_cast<uintptr_t>(arena) & (WIREHAIR_V3_ARENA_ALIGNMENT - 1u)) != 0u) {
        return WirehairV3_UnalignedArena;
    }

    WirehairV3EncoderOptions norm{};
    WirehairV3Result res = validate_encoder_options(options, norm);
    if (res != WirehairV3_Success) return res;
    if (dres_pre != WirehairV3_Success) return dres_pre;
    if (desc_snap.profile_id != p->profile_id) return WirehairV3_UnsupportedProfile;
    if (block_count != p->K || desc_snap.seed != p->seed) return WirehairV3_InvalidInput;

    // P-07: Single-pass checked layout on `stack_enc` (0 writes to `arena` on undersized buffer!)
    const uint32_t mw = (norm.exec.parallel_for != nullptr && norm.exec.max_workers > 1u)
        ? norm.exec.max_workers : 1u;
    Wh3EncoderBase stack_enc{};
    Wh3EncoderBase* dummy_hdr = nullptr;
    Wh3LayoutPlanner layout(static_cast<uint8_t*>(arena), arena_bytes);
    size_t bound_bytes = 0u;
    if (!layout.alloc(&dummy_hdr, 1u, WH3_PH_ALL) ||
        !wh3_pc_encoder_layout_with_plan(
            *p, desc_snap.block_bytes, final_block_bytes, norm.source_policy, mw, layout, &stack_enc) ||
        !layout.finalize(bound_bytes)) {
        return layout.too_small ? WirehairV3_BufferTooSmall : WirehairV3_InvalidSize;
    }
    if (wh3_ranges_overlap(arena, arena_bytes, message, static_cast<size_t>(desc_snap.message_bytes)) ||
        wh3_ranges_overlap(arena, arena_bytes, p->arena_base, p->arena_cap)) {
        return WirehairV3_InvalidInput;
    }

    stack_enc.pm       = p->pm;
    stack_enc.ext_plan = p;
    Wh3EncoderBase* enc = ::new (arena) Wh3EncoderBase{};
    copy_encoder_layout_fields(enc, stack_enc);

    // P1-04: Read normalized stack `norm.isa_override` (never dereference caller `options` post-placement-new!).
    const bool explicit_isa = (norm.isa_override != WirehairV3Isa_Auto);
    enc->magic             = WH3_ENCODER_MAGIC;
    enc->regime            = p->regime;
    enc->desc              = desc_snap;
    enc->K                 = block_count;
    enc->block_bytes       = desc_snap.block_bytes;
    enc->final_block_bytes = final_block_bytes;
    enc->source_policy     = norm.source_policy;
    enc->exec              = norm.exec;
    enc->kernels           = explicit_isa
        ? select_wh3_kernels(static_cast<uint32_t>(norm.isa_override))
        : p->kernels;
    enc->direct_w_fn       = explicit_isa
        ? select_wh3_direct_w_emitter(enc->kernels->isa_id)
        : p->direct_w_fn;
    enc->borrowed_msg      = static_cast<const uint8_t*>(message);
    enc->arena_base        = static_cast<uint8_t*>(arena);
    enc->arena_cap         = arena_bytes;
    enc->keys              = p->keys;
    enc->encoded_ready     = false;
    enc->compiled_plan     = p->compiled_plan;

    res = wh3_pc_encoder_encode(enc);
    if (res != WirehairV3_Success) {
        wh3_pc_encoder_scrub_temp_ptrs(enc);
        enc->borrowed_msg = nullptr;
        enc->magic        = 0u;
        return res;
    }

    if (norm.source_policy == WirehairV3Source_OwnedCopy ||
        norm.source_policy == WirehairV3Source_PreparedFast) {
        if (!enc->use_direct_w || norm.source_policy == WirehairV3Source_PreparedFast) {
            wh3_pc_encoder_scrub_temp_ptrs(enc);
        }
        enc->borrowed_msg = nullptr;
    }

    *encoder_out = reinterpret_cast<WirehairV3Encoder*>(enc);
    return WirehairV3_Success;
}

WirehairV3Result wirehair_v3_encoder_requirements(
    const WirehairV3Descriptor* desc,
    const WirehairV3EncoderOptions* options,
    WirehairV3Requirements* req_out)
{
    if (req_out == nullptr) return WirehairV3_InvalidInput;
    if ((desc != nullptr && wh3_ranges_overlap(req_out, sizeof(*req_out), desc, sizeof(*desc))) ||
        (options != nullptr && wh3_ranges_overlap(req_out, sizeof(*req_out), options, sizeof(*options)))) {
        return WirehairV3_InvalidInput;
    }
    uint32_t K = 0u, fb = 0u;
    WirehairV3Result res = validate_descriptor_struct(desc, K, fb);
    if (res != WirehairV3_Success) return res;

    WirehairV3EncoderOptions norm{};
    res = validate_encoder_options(options, norm);
    if (res != WirehairV3_Success) return res;

    Wh3PcParams pm{};
    if (!wh3_get_pc_params(K, &pm)) return WirehairV3_InvalidSize;

    size_t total = 0u;
    if (!compute_encoder_arena_layout(K, desc->block_bytes, fb, norm, nullptr, 0u, nullptr, total)) {
        return WirehairV3_InvalidSize;
    }

    req_out->arena_bytes       = total;
    req_out->message_bytes     = desc->message_bytes;
    req_out->block_bytes       = desc->block_bytes;
    req_out->final_block_bytes = fb;
    req_out->block_count       = K;
    req_out->arena_alignment   = WIREHAIR_V3_ARENA_ALIGNMENT;
    req_out->regime            = wh3_use_u32_indices(pm, 0u) ? WirehairV3Regime_Pc32 : WirehairV3Regime_Pc16;
    req_out->reserved          = 0u;
    return WirehairV3_Success;
}

WirehairV3Result wirehair_v3_encoder_init(
    const WirehairV3Descriptor* desc,
    const void* message,
    const WirehairV3EncoderOptions* options,
    void* arena,
    size_t arena_bytes,
    WirehairV3Encoder** encoder_out)
{
    if (encoder_out == nullptr) return WirehairV3_InvalidInput;
    // P2A-P1-05: Reject handle-output pointer aliasing live arena, descriptor, options, or message BEFORE mutating *encoder_out!
    if ((arena != nullptr && wh3_ranges_overlap(encoder_out, sizeof(*encoder_out), arena, arena_bytes)) ||
        (desc != nullptr && wh3_ranges_overlap(encoder_out, sizeof(*encoder_out), desc, sizeof(*desc))) ||
        (options != nullptr && wh3_ranges_overlap(encoder_out, sizeof(*encoder_out), options, sizeof(*options)))) {
        return WirehairV3_InvalidInput;
    }
    WirehairV3Descriptor desc_snap{};
    uint32_t block_count = 0u, final_block_bytes = 0u;
    WirehairV3Result dres_pre = WirehairV3_InvalidInput;
    if (desc != nullptr) {
        desc_snap = *desc;
        if (message != nullptr && desc_snap.message_bytes > 0u &&
            desc_snap.message_bytes <= static_cast<uint64_t>(static_cast<size_t>(-1)) &&
            wh3_ranges_overlap(encoder_out, sizeof(*encoder_out), message, static_cast<size_t>(desc_snap.message_bytes))) {
            return WirehairV3_InvalidInput;
        }
        dres_pre  = validate_descriptor_struct(&desc_snap, block_count, final_block_bytes);
    }
    *encoder_out = nullptr;
    if (desc == nullptr || message == nullptr || arena == nullptr) {
        return WirehairV3_InvalidInput;
    }
    if ((reinterpret_cast<uintptr_t>(arena) & (WIREHAIR_V3_ARENA_ALIGNMENT - 1u)) != 0u) {
        return WirehairV3_UnalignedArena;
    }

    WirehairV3EncoderOptions norm{};
    WirehairV3Result res = validate_encoder_options(options, norm);
    if (res != WirehairV3_Success) return res;
    if (dres_pre != WirehairV3_Success) return dres_pre;

    Wh3PcParams pm_init{};
    if (!wh3_get_pc_params(block_count, &pm_init)) return WirehairV3_InvalidSize;

    // P-07: Single-pass checked layout on `stack_enc` (0 out-of-object pointers, 0 writes on undersized arena!)
    const uint32_t mw = (norm.exec.parallel_for != nullptr && norm.exec.max_workers > 1u)
        ? norm.exec.max_workers : 1u;
    Wh3EncoderBase stack_enc{};
    Wh3EncoderBase* dummy_hdr = nullptr;
    Wh3LayoutPlanner plan(static_cast<uint8_t*>(arena), arena_bytes);
    size_t bound_bytes = 0u;
    if (!plan.alloc(&dummy_hdr, 1u, WH3_PH_ALL) ||
        !wh3_pc_encoder_layout(pm_init, desc_snap.block_bytes, final_block_bytes, mw, plan, &stack_enc) ||
        !plan.finalize(bound_bytes)) {
        return plan.too_small ? WirehairV3_BufferTooSmall : WirehairV3_InvalidSize;
    }
    if (wh3_ranges_overlap(arena, arena_bytes, message, static_cast<size_t>(desc_snap.message_bytes))) {
        return WirehairV3_InvalidInput;
    }

    stack_enc.pm = pm_init;
    Wh3EncoderBase* enc = ::new (arena) Wh3EncoderBase{};
    copy_encoder_layout_fields(enc, stack_enc);
    WirehairV3Requirements req{};
    req.block_count       = block_count;
    req.block_bytes       = desc_snap.block_bytes;
    req.final_block_bytes = final_block_bytes;
    req.regime            = wh3_use_u32_indices(pm_init, 0u) ? WirehairV3Regime_Pc32 : WirehairV3Regime_Pc16;

    enc->magic             = WH3_ENCODER_MAGIC;
    enc->regime            = req.regime;
    enc->desc              = desc_snap;
    enc->K                 = req.block_count;
    enc->block_bytes       = req.block_bytes;
    enc->final_block_bytes = req.final_block_bytes;
    enc->source_policy     = norm.source_policy;
    enc->exec              = norm.exec;
    enc->kernels           = select_wh3_kernels(static_cast<uint32_t>(norm.isa_override));
    enc->borrowed_msg      = static_cast<const uint8_t*>(message);
    enc->arena_base        = static_cast<uint8_t*>(arena);
    enc->arena_cap         = arena_bytes;
    enc->encoded_ready     = false;
    enc->compiled_plan     = nullptr;

    wh3_derive_prf_keys(desc_snap, enc->K, *enc->kernels, &enc->keys);

    // Stage E1: Compile payload-independent SymbolicEncoderPlan ONCE
    res = wh3_pc_encoder_compile_plan(enc);
    if (res != WirehairV3_Success) {
        enc->borrowed_msg = nullptr;
        enc->magic        = 0u;
        return res;
    }

    // Stage E2: Solve Strip-Major D_table from attached source message
    res = wh3_pc_encoder_encode(enc);
    if (res != WirehairV3_Success) {
        wh3_pc_encoder_scrub_temp_ptrs(enc);
        enc->borrowed_msg = nullptr;
        enc->magic        = 0u;
        return res;
    }

    // OwnedCopy & PreparedFast immediately release any lifetime obligation on caller's `message` (+0 B RAM!)
    if (norm.source_policy == WirehairV3Source_OwnedCopy ||
        norm.source_policy == WirehairV3Source_PreparedFast) {
        wh3_pc_encoder_scrub_temp_ptrs(enc);
        enc->borrowed_msg = nullptr;
    }

    *encoder_out = reinterpret_cast<WirehairV3Encoder*>(enc);
    return WirehairV3_Success;
}

WirehairV3Result wirehair_v3_encoder_encode_block(WirehairV3Encoder* encoder) {
    auto* enc = reinterpret_cast<Wh3EncoderBase*>(encoder);
    if (enc == nullptr || enc->magic != WH3_ENCODER_MAGIC) return WirehairV3_InvalidInput;
    // BUG-16: Detached encoders cannot re-read source data; return NotReady instead of silent no-op!
    if (enc->borrowed_msg == nullptr) {
        return WirehairV3_NotReady;
    }
    return wh3_pc_encoder_encode(enc);
}

WirehairV3Result wirehair_v3_encoder_detach_input(WirehairV3Encoder* encoder) {
    auto* enc = reinterpret_cast<Wh3EncoderBase*>(encoder);
    if (enc == nullptr || enc->magic != WH3_ENCODER_MAGIC) return WirehairV3_InvalidInput;
    if (!enc->encoded_ready) return WirehairV3_NotReady;
    if (enc->borrowed_msg == nullptr) return WirehairV3_Success;
    if (enc->use_direct_w) {
        if (enc->owned_msg == nullptr || enc->src_ptrs == nullptr) return WirehairV3_NotReady;
        const size_t msg_b = static_cast<size_t>(enc->desc.message_bytes);
        const uint32_t S   = enc->block_bytes;
        std::memcpy(enc->owned_msg, enc->borrowed_msg, msg_b);
        if (enc->final_block_bytes < S) {
            std::memset(enc->owned_msg + msg_b, 0, static_cast<size_t>(S - enc->final_block_bytes));
        }
        for (uint32_t j = 0u; j < enc->K; ++j) {
            enc->src_ptrs[j] = enc->owned_msg + static_cast<size_t>(j) * S;
        }
    } else {
        wh3_pc_encoder_scrub_temp_ptrs(enc);
    }
    enc->borrowed_msg = nullptr;
    return WirehairV3_Success;
}

WirehairV3Result wirehair_v3_encoder_emit_packet(
    const WirehairV3Encoder* encoder,
    uint32_t packet_id,
    void* packet_out,
    uint32_t output_capacity,
    uint32_t* packet_bytes_out)
{
    const auto* enc = reinterpret_cast<const Wh3EncoderBase*>(encoder);
    if (enc == nullptr || enc->magic != WH3_ENCODER_MAGIC) {
        return WirehairV3_InvalidInput;
    }
    if (!enc->encoded_ready) return WirehairV3_NotReady;

    const uint32_t req_bytes = (packet_id + 1u == enc->K) ? enc->final_block_bytes : enc->block_bytes;
    const size_t   chk_bytes = (output_capacity < req_bytes) ? output_capacity : req_bytes;
    if (packet_bytes_out != nullptr) {
        if (wh3_ranges_overlap(packet_bytes_out, sizeof(*packet_bytes_out), enc->arena_base, enc->arena_cap)) {
            return WirehairV3_InvalidInput;
        }
        if (enc->ext_plan != nullptr &&
            wh3_ranges_overlap(packet_bytes_out, sizeof(*packet_bytes_out),
                               enc->ext_plan->arena_base, enc->ext_plan->arena_cap)) {
            return WirehairV3_InvalidInput;
        }
        if (packet_out != nullptr && chk_bytes > 0u &&
            wh3_ranges_overlap(packet_out, chk_bytes, packet_bytes_out, sizeof(*packet_bytes_out))) {
            return WirehairV3_InvalidInput;
        }
        if (enc->borrowed_msg != nullptr &&
            wh3_ranges_overlap(packet_bytes_out, sizeof(*packet_bytes_out),
                               enc->borrowed_msg, static_cast<size_t>(enc->desc.message_bytes))) {
            return WirehairV3_InvalidInput;
        }
    }
    if (packet_out != nullptr && chk_bytes > 0u) {
        if (wh3_ranges_overlap(packet_out, chk_bytes, enc->arena_base, enc->arena_cap)) {
            return WirehairV3_InvalidInput;
        }
        if (enc->ext_plan != nullptr &&
            wh3_ranges_overlap(packet_out, chk_bytes,
                               enc->ext_plan->arena_base, enc->ext_plan->arena_cap)) {
            return WirehairV3_InvalidInput;
        }
        if (enc->borrowed_msg != nullptr &&
            wh3_ranges_overlap(packet_out, chk_bytes,
                               enc->borrowed_msg, static_cast<size_t>(enc->desc.message_bytes))) {
            return WirehairV3_InvalidInput;
        }
    }
    if (packet_bytes_out != nullptr) {
        *packet_bytes_out = req_bytes;
    }
    if (packet_out == nullptr || output_capacity < req_bytes) {
        return WirehairV3_BufferTooSmall;
    }

    if (packet_id < enc->K) {
        if (enc->borrowed_msg != nullptr) {
            std::memcpy(packet_out,
                        enc->borrowed_msg + static_cast<size_t>(packet_id) * enc->block_bytes,
                        req_bytes);
            return WirehairV3_Success;
        }
        return wh3_pc_encoder_emit_single(enc, packet_id, static_cast<uint8_t*>(packet_out), req_bytes);
    }

    return wh3_pc_encoder_emit_single(enc, packet_id, static_cast<uint8_t*>(packet_out), enc->block_bytes);
}

WirehairV3Result wirehair_v3_encoder_emit_repair(
    const WirehairV3Encoder* encoder,
    uint32_t repair_id,
    void* repair_out,
    uint32_t output_capacity,
    uint32_t* repair_bytes_out)
{
    const auto* enc = reinterpret_cast<const Wh3EncoderBase*>(encoder);
    if (enc == nullptr || enc->magic != WH3_ENCODER_MAGIC) return WirehairV3_InvalidInput;
    if (!enc->encoded_ready) return WirehairV3_NotReady;
    if (repair_id < enc->K) return WirehairV3_InvalidInput;

    const uint32_t S         = enc->block_bytes;
    const size_t   chk_bytes = (output_capacity < S) ? output_capacity : S;
    if (repair_bytes_out != nullptr) {
        if (wh3_ranges_overlap(repair_bytes_out, sizeof(*repair_bytes_out), enc->arena_base, enc->arena_cap) ||
            (enc->ext_plan != nullptr &&
             wh3_ranges_overlap(repair_bytes_out, sizeof(*repair_bytes_out),
                                enc->ext_plan->arena_base, enc->ext_plan->arena_cap))) {
            return WirehairV3_InvalidInput;
        }
        if (repair_out != nullptr && chk_bytes > 0u &&
            wh3_ranges_overlap(repair_out, chk_bytes, repair_bytes_out, sizeof(*repair_bytes_out))) {
            return WirehairV3_InvalidInput;
        }
        if (enc->borrowed_msg != nullptr &&
            wh3_ranges_overlap(repair_bytes_out, sizeof(*repair_bytes_out),
                               enc->borrowed_msg, static_cast<size_t>(enc->desc.message_bytes))) {
            return WirehairV3_InvalidInput;
        }
    }
    if (repair_out != nullptr && chk_bytes > 0u) {
        if (wh3_ranges_overlap(repair_out, chk_bytes, enc->arena_base, enc->arena_cap) ||
            (enc->ext_plan != nullptr &&
             wh3_ranges_overlap(repair_out, chk_bytes,
                                enc->ext_plan->arena_base, enc->ext_plan->arena_cap))) {
            return WirehairV3_InvalidInput;
        }
        if (enc->borrowed_msg != nullptr &&
            wh3_ranges_overlap(repair_out, chk_bytes, enc->borrowed_msg, static_cast<size_t>(enc->desc.message_bytes))) {
            return WirehairV3_InvalidInput;
        }
    }
    if (repair_bytes_out != nullptr) {
        *repair_bytes_out = S;
    }
    if (repair_out == nullptr || output_capacity < S) return WirehairV3_BufferTooSmall;

    return wh3_pc_encoder_emit_single(enc, repair_id, static_cast<uint8_t*>(repair_out), S);
}

WirehairV3Result wirehair_v3_encoder_emit_repair_batch(
    const WirehairV3Encoder* encoder,
    const uint32_t* repair_ids,
    void* const* repairs_out,
    uint32_t count,
    uint32_t each_output_capacity)
{
    const auto* enc = reinterpret_cast<const Wh3EncoderBase*>(encoder);
    if (enc == nullptr || enc->magic != WH3_ENCODER_MAGIC) return WirehairV3_InvalidInput;
    if (!enc->encoded_ready) return WirehairV3_NotReady;
    if (count == 0u) return WirehairV3_Success;
    if (repair_ids == nullptr || repairs_out == nullptr) return WirehairV3_InvalidInput;
    const uint32_t S = enc->block_bytes;
    if (each_output_capacity < S) return WirehairV3_BufferTooSmall;

    const size_t count_sz = static_cast<size_t>(count);
    size_t ids_bytes = 0u, ptrs_bytes = 0u;
    if (!wh3_checked_mul_sz(count_sz, sizeof(uint32_t), &ids_bytes) ||
        !wh3_checked_mul_sz(count_sz, sizeof(void*), &ptrs_bytes)) {
        return WirehairV3_InvalidSize;
    }
    if (wh3_ranges_overlap(repair_ids, ids_bytes, enc->arena_base, enc->arena_cap) ||
        wh3_ranges_overlap(repairs_out, ptrs_bytes, enc->arena_base, enc->arena_cap) ||
        (enc->ext_plan != nullptr &&
         (wh3_ranges_overlap(repair_ids, ids_bytes, enc->ext_plan->arena_base, enc->ext_plan->arena_cap) ||
          wh3_ranges_overlap(repairs_out, ptrs_bytes, enc->ext_plan->arena_base, enc->ext_plan->arena_cap)))) {
        return WirehairV3_InvalidInput;
    }
    bool contiguous_valid = false;
    size_t slab_bytes = 0u;
    if (repairs_out[0] != nullptr && S > 0u && wh3_checked_mul_sz(count_sz, S, &slab_bytes)) {
        const uintptr_t base_addr = reinterpret_cast<uintptr_t>(repairs_out[0]);
        if (base_addr <= (~uintptr_t{0u}) - slab_bytes &&
            !wh3_ranges_overlap(repairs_out[0], slab_bytes, repair_ids, ids_bytes) &&
            !wh3_ranges_overlap(repairs_out[0], slab_bytes, repairs_out, ptrs_bytes) &&
            !wh3_ranges_overlap(repairs_out[0], slab_bytes, enc->arena_base, enc->arena_cap) &&
            (enc->ext_plan == nullptr ||
             !wh3_ranges_overlap(repairs_out[0], slab_bytes,
                                 enc->ext_plan->arena_base, enc->ext_plan->arena_cap)) &&
            (enc->borrowed_msg == nullptr ||
             !wh3_ranges_overlap(repairs_out[0], slab_bytes, enc->borrowed_msg,
                                 static_cast<size_t>(enc->desc.message_bytes)))) {
            contiguous_valid = true;
            const uint32_t k_min = enc->K;
            for (uint32_t i = 0u; i < count; ++i) {
                if (repair_ids[i] < k_min ||
                    reinterpret_cast<uintptr_t>(repairs_out[i]) != base_addr + static_cast<size_t>(i) * S) {
                    contiguous_valid = false;
                    break;
                }
            }
        }
    }
    bool mono_inc = true;
    bool mono_dec = true;
    uintptr_t prev_addr = 0u;
    for (uint32_t i = 0u; !contiguous_valid && i < count; ++i) {
        if (repair_ids[i] < enc->K || repairs_out[i] == nullptr) return WirehairV3_InvalidInput;
        if (wh3_ranges_overlap(repairs_out[i], S, repair_ids, ids_bytes) ||
            wh3_ranges_overlap(repairs_out[i], S, repairs_out, ptrs_bytes) ||
            wh3_ranges_overlap(repairs_out[i], S, enc->arena_base, enc->arena_cap) ||
            (enc->ext_plan != nullptr &&
             wh3_ranges_overlap(repairs_out[i], S,
                                enc->ext_plan->arena_base, enc->ext_plan->arena_cap))) {
            return WirehairV3_InvalidInput;
        }
        if (enc->borrowed_msg != nullptr &&
            wh3_ranges_overlap(repairs_out[i], S, enc->borrowed_msg,
                               static_cast<size_t>(enc->desc.message_bytes))) {
            return WirehairV3_InvalidInput;
        }
        const uintptr_t cur_addr = reinterpret_cast<uintptr_t>(repairs_out[i]);
        if (i > 0u) {
            if (cur_addr < prev_addr || prev_addr > (~uintptr_t{0u}) - S || cur_addr < prev_addr + S) {
                mono_inc = false;
            }
            if (cur_addr > (~uintptr_t{0u}) - S || cur_addr + S > prev_addr) {
                mono_dec = false;
            }
        }
        prev_addr = cur_addr;
    }
    if (!contiguous_valid && !mono_inc && !mono_dec &&
        has_nonmonotone_batch_overlap(repairs_out, count, S)) {
        return WirehairV3_InvalidInput;
    }

    return wh3_pc_encoder_emit_repair_batch(enc, repair_ids, repairs_out, count);
}

WirehairV3Result wirehair_v3_decoder_requirements(
    const WirehairV3Descriptor* desc,
    const WirehairV3DecoderOptions* options,
    WirehairV3Requirements* req_out)
{
    if (req_out == nullptr) return WirehairV3_InvalidInput;
    if ((desc != nullptr && wh3_ranges_overlap(req_out, sizeof(*req_out), desc, sizeof(*desc))) ||
        (options != nullptr && wh3_ranges_overlap(req_out, sizeof(*req_out), options, sizeof(*options)))) {
        return WirehairV3_InvalidInput;
    }
    uint32_t K = 0u, fb = 0u;
    WirehairV3Result res = validate_descriptor_struct(desc, K, fb);
    if (res != WirehairV3_Success) return res;

    WirehairV3DecoderOptions norm{};
    res = validate_decoder_options(options, K, desc->block_bytes, norm);
    if (res != WirehairV3_Success) return res;

    Wh3PcParams pm{};
    if (!wh3_get_pc_params(K, &pm)) return WirehairV3_InvalidSize;

    size_t total = 0u;
    if (!compute_decoder_arena_layout(K, desc->block_bytes, norm, nullptr, 0u, nullptr, total)) {
        return WirehairV3_InvalidSize;
    }

    req_out->arena_bytes       = total;
    req_out->message_bytes     = desc->message_bytes;
    req_out->block_bytes       = desc->block_bytes;
    req_out->final_block_bytes = fb;
    req_out->block_count       = K;
    req_out->arena_alignment   = WIREHAIR_V3_ARENA_ALIGNMENT;
    req_out->regime            = wh3_use_u32_indices(pm, norm.max_extra_repairs)
        ? WirehairV3Regime_Pc32
        : WirehairV3Regime_Pc16;
    req_out->reserved          = 0u;
    return WirehairV3_Success;
}

WirehairV3Result wirehair_v3_decoder_init(
    const WirehairV3Descriptor* desc,
    const WirehairV3DecoderOptions* options,
    void* arena,
    size_t arena_bytes,
    WirehairV3Decoder** decoder_out)
{
    if (decoder_out == nullptr) return WirehairV3_InvalidInput;
    // P2A-P1-05: Reject handle-output pointer aliasing arena, descriptor, options, or external_output_buf BEFORE mutating *decoder_out!
    if ((arena != nullptr && wh3_ranges_overlap(decoder_out, sizeof(*decoder_out), arena, arena_bytes)) ||
        (desc != nullptr && wh3_ranges_overlap(decoder_out, sizeof(*decoder_out), desc, sizeof(*desc))) ||
        (options != nullptr && wh3_ranges_overlap(decoder_out, sizeof(*decoder_out), options, sizeof(*options)))) {
        return WirehairV3_InvalidInput;
    }
    // P1-R3-01: Reject malformed `options->struct_bytes` BEFORE clearing `*decoder_out` so an
    // invalid struct_bytes cannot bypass the `external_output_buf` overlap check and zero caller data!
    if (options != nullptr) {
        if (options->struct_bytes != sizeof(*options)) {
            return WirehairV3_InvalidSize;
        }
        if (options->external_output_buf != nullptr) {
            // P1-R4-01: Reject external_output_bytes > SIZE_MAX on ILP32 BEFORE clearing *decoder_out!
            if (options->external_output_bytes > static_cast<uint64_t>(~size_t{0u})) {
                return WirehairV3_InvalidSize;
            }
            if (wh3_ranges_overlap(decoder_out, sizeof(*decoder_out),
                                   options->external_output_buf,
                                   static_cast<size_t>(options->external_output_bytes))) {
                return WirehairV3_InvalidInput;
            }
        }
    }
    *decoder_out = nullptr;
    if (desc == nullptr || arena == nullptr) return WirehairV3_InvalidInput;
    if ((reinterpret_cast<uintptr_t>(arena) & (WIREHAIR_V3_ARENA_ALIGNMENT - 1u)) != 0u) {
        return WirehairV3_UnalignedArena;
    }

    // BUG-13: Snapshot `*desc` and `*options` before mutating arena memory!
    const WirehairV3Descriptor desc_snap = *desc;
    uint32_t K_chk = 0u, fb_chk = 0u;
    WirehairV3Result res = validate_descriptor_struct(&desc_snap, K_chk, fb_chk);
    if (res != WirehairV3_Success) return res;

    WirehairV3DecoderOptions norm{};
    res = validate_decoder_options(options, K_chk, desc_snap.block_bytes, norm);
    if (res != WirehairV3_Success) return res;

    Wh3PcParams pm_init{};
    if (!wh3_get_pc_params(K_chk, &pm_init)) return WirehairV3_InvalidSize;

    // P-07: Single-pass checked layout on `stack_dec` (0 out-of-object pointers, 0 writes on undersized arena!)
    const uint32_t extra = norm.max_extra_repairs;
    size_t k_storage = 0u, extra_storage = 0u;
    if (K_chk > UINT32_MAX - extra ||
        !wh3_checked_mul_sz(static_cast<size_t>(K_chk), static_cast<size_t>(desc_snap.block_bytes), &k_storage) ||
        !wh3_checked_mul_sz(static_cast<size_t>(extra), static_cast<size_t>(desc_snap.block_bytes), &extra_storage)) {
        return WirehairV3_InvalidSize;
    }
    const uint32_t pool_cap = K_chk + extra;
    if (pool_cap > UINT32_MAX - (pool_cap >> 2u) - 32u) return WirehairV3_InvalidSize;
    const bool     small_pool = (pool_cap < 65535u);
    const uint32_t sys_words  = (K_chk + 63u) / 64u;
    const uint32_t free_words = (pool_cap + 63u) / 64u;
    const uint32_t st_words   = (pool_cap + 31u) / 32u;
    const uint32_t hash_cap   = pool_cap + (pool_cap >> 2u) + 32u;
    const uint32_t mw = (norm.exec.parallel_for != nullptr && norm.exec.max_workers > 1u)
        ? norm.exec.max_workers : 1u;

    Wh3DecoderBase stack_dec{};
    Wh3DecoderBase* dummy_hdr = nullptr;
    Wh3LayoutPlanner plan(static_cast<uint8_t*>(arena), arena_bytes);
    size_t layout_bytes = 0u;
    constexpr uint32_t kHashMask   = WH3_PH_FSM_HASH | WH3_PH_SOLVE_COMP;
    constexpr uint32_t kRxMetaMask = WH3_PH_FSM_HASH | WH3_PH_SOLVE_COMP | WH3_PH_SOLVE_PREVAL;
    const bool layout_ok =
        plan.alloc(&dummy_hdr, 1u, WH3_PH_ALL) &&
        (norm.external_output_buf != nullptr ||
         plan.alloc(&stack_dec.output_blocks, k_storage, WH3_PH_ALL)) &&
        plan.alloc(&stack_dec.extra_blocks, extra_storage, WH3_PH_ALL) &&
        plan.alloc(&stack_dec.extra_pkt_ids, extra, WH3_PH_ALL) &&
        plan.alloc(&stack_dec.sys_received_bits, sys_words, WH3_PH_ALL) &&
        plan.alloc(&stack_dec.free_slot_bits, free_words, WH3_PH_ALL) &&
        plan.alloc(&stack_dec.slot_state_2b, st_words, WH3_PH_ALL) &&
        wh3_pc_decoder_layout(pm_init, desc_snap.block_bytes, extra, mw, plan, &stack_dec) &&
        (small_pool
            ? (plan.alloc(&stack_dec.hash_rx_pos16, hash_cap, kHashMask) &&
               plan.alloc(&stack_dec.slot_rx_pos16, pool_cap, kHashMask) &&
               plan.alloc(&stack_dec.rx_ids, pool_cap, kRxMetaMask) &&
               plan.alloc(&stack_dec.rx_slots16, pool_cap, kRxMetaMask))
            : (plan.alloc(&stack_dec.hash_rx_pos32, hash_cap, kHashMask) &&
               plan.alloc(&stack_dec.slot_rx_pos32, pool_cap, kHashMask) &&
               plan.alloc(&stack_dec.rx_ids, pool_cap, kRxMetaMask) &&
               plan.alloc(&stack_dec.rx_slots32, pool_cap, kRxMetaMask))) &&
        plan.finalize(layout_bytes);
    if (!layout_ok) {
        return plan.too_small ? WirehairV3_BufferTooSmall : WirehairV3_InvalidSize;
    }
    if (norm.external_output_buf != nullptr) {
        size_t joint_bytes = 0u;
        if (!wh3_checked_add_sz(layout_bytes, static_cast<size_t>(norm.external_output_bytes), &joint_bytes)) {
            return WirehairV3_InvalidSize;
        }
        if (wh3_ranges_overlap(arena, arena_bytes, norm.external_output_buf,
                               static_cast<size_t>(norm.external_output_bytes))) {
            return WirehairV3_InvalidInput;
        }
        stack_dec.output_blocks        = static_cast<uint8_t*>(norm.external_output_buf);
        stack_dec.uses_external_output = true;
    } else {
        stack_dec.uses_external_output = false;
    }
    stack_dec.pm            = pm_init;
    stack_dec.small_pool    = small_pool;
    stack_dec.free_words    = free_words;
    stack_dec.pool_capacity = pool_cap;
    stack_dec.hash_cap      = hash_cap;

    Wh3DecoderBase* dec = ::new (arena) Wh3DecoderBase(stack_dec);
    WirehairV3Requirements req{};
    req.block_count       = K_chk;
    req.block_bytes       = desc_snap.block_bytes;
    req.final_block_bytes = fb_chk;
    req.regime            = stack_dec.use_u32 ? WirehairV3Regime_Pc32 : WirehairV3Regime_Pc16;

    dec->magic                   = WH3_DECODER_MAGIC;
    dec->regime                  = req.regime;
    dec->desc                    = desc_snap;
    dec->K                       = req.block_count;
    dec->block_bytes             = req.block_bytes;
    dec->final_block_bytes       = req.final_block_bytes;
    dec->max_extra_repairs       = norm.max_extra_repairs;
    dec->exec                    = norm.exec;
    dec->kernels                 = select_wh3_kernels(static_cast<uint32_t>(norm.isa_override));
    dec->arena_base              = static_cast<uint8_t*>(arena);
    dec->arena_cap               = arena_bytes;
    dec->displaced_count         = 0u;
    dec->reserved_sys_count      = 0u;
    dec->committed_count         = 0u;
    dec->sys_received_count      = 0u;
    dec->decoded_ready           = false;
    dec->repair_hash_initialized = false; // OPT-13b: lazy clear on first repair packet!

    wh3_derive_prf_keys(desc_snap, dec->K, *dec->kernels, &dec->keys);


    std::memset(dec->sys_received_bits, 0, static_cast<size_t>(sys_words) * sizeof(uint64_t));
    std::memset(dec->slot_state_2b, 0, static_cast<size_t>(st_words) * sizeof(uint64_t));
    for (uint32_t e = 0u; e < dec->max_extra_repairs; ++e) {
        dec->extra_pkt_ids[e] = UINT32_MAX;
    }

    for (uint32_t w = 0u; w < dec->free_words; ++w) {
        dec->free_slot_bits[w] = ~uint64_t{0u};
    }
    const uint32_t rem_bits = dec->pool_capacity & 63u;
    if (rem_bits != 0u) {
        dec->free_slot_bits[dec->free_words - 1u] = (uint64_t{1u} << rem_bits) - 1ULL;
    }
    dec->free_extra_hi    = (dec->free_words > 0u) ? (dec->free_words - 1u) : 0u;
    dec->free_sys_hi      = (dec->K > 0u) ? ((dec->K - 1u) >> 6u) : 0u;
    dec->free_extra_count = dec->max_extra_repairs;
    dec->max_repair_id    = 0u;
    dec->guard_arena_lo   = reinterpret_cast<uintptr_t>(dec->arena_base);
    dec->guard_arena_hi   = dec->guard_arena_lo + dec->arena_cap;
    if (dec->uses_external_output) {
        dec->guard_ext_lo = reinterpret_cast<uintptr_t>(dec->output_blocks);
        dec->guard_ext_hi = dec->guard_ext_lo + static_cast<size_t>(dec->K) * dec->block_bytes;
    } else {
        dec->guard_ext_lo = 0u;
        dec->guard_ext_hi = 0u;
    }

    *decoder_out = reinterpret_cast<WirehairV3Decoder*>(dec);
    return WirehairV3_Success;
}

WirehairV3Result wirehair_v3_decoder_reserve_slot(
    WirehairV3Decoder* decoder,
    uint32_t* slot_out,
    void** payload_buf_out,
    uint32_t* buf_capacity_out)
{
    auto* dec = reinterpret_cast<Wh3DecoderBase*>(decoder);
    if (dec == nullptr || dec->magic != WH3_DECODER_MAGIC ||
        slot_out == nullptr || payload_buf_out == nullptr || buf_capacity_out == nullptr) {
        return WirehairV3_InvalidInput;
    }
    // BUG-13: Bounding-box fastpath collapses 9 range-overlap checks + 64b multiply to 4 register comparisons!
    const uintptr_t u_s  = reinterpret_cast<uintptr_t>(slot_out);
    const uintptr_t u_p  = reinterpret_cast<uintptr_t>(payload_buf_out);
    const uintptr_t u_c  = reinterpret_cast<uintptr_t>(buf_capacity_out);
    const uintptr_t lo   = (u_s < u_p) ? ((u_s < u_c) ? u_s : u_c) : ((u_p < u_c) ? u_p : u_c);
    const uintptr_t hi_b = (u_s > u_p) ? ((u_s > u_c) ? u_s : u_c) : ((u_p > u_c) ? u_p : u_c);
    if (hi_b <= (~uintptr_t{0u}) - sizeof(void*)) {
        if (u_s == u_c ||
            (u_s < u_p + sizeof(*payload_buf_out) && u_p < u_s + sizeof(*slot_out)) ||
            (u_c < u_p + sizeof(*payload_buf_out) && u_p < u_c + sizeof(*buf_capacity_out))) {
            return WirehairV3_InvalidInput;
        }
        const uintptr_t hi = hi_b + sizeof(void*);
        if (!(hi <= dec->guard_arena_lo || lo >= dec->guard_arena_hi)) {
            if (wh3_ranges_overlap(slot_out, sizeof(*slot_out), dec->arena_base, dec->arena_cap) ||
                wh3_ranges_overlap(payload_buf_out, sizeof(*payload_buf_out), dec->arena_base, dec->arena_cap) ||
                wh3_ranges_overlap(buf_capacity_out, sizeof(*buf_capacity_out), dec->arena_base, dec->arena_cap)) {
                return WirehairV3_InvalidInput;
            }
        }
        if (dec->uses_external_output && !(hi <= dec->guard_ext_lo || lo >= dec->guard_ext_hi)) {
            const size_t ext_len = static_cast<size_t>(dec->K) * dec->block_bytes;
            if (wh3_ranges_overlap(slot_out, sizeof(*slot_out), dec->output_blocks, ext_len) ||
                wh3_ranges_overlap(payload_buf_out, sizeof(*payload_buf_out), dec->output_blocks, ext_len) ||
                wh3_ranges_overlap(buf_capacity_out, sizeof(*buf_capacity_out), dec->output_blocks, ext_len)) {
                return WirehairV3_InvalidInput;
            }
        }
    } else {
        if (slot_out == buf_capacity_out ||
            wh3_ranges_overlap(slot_out, sizeof(*slot_out), payload_buf_out, sizeof(*payload_buf_out)) ||
            wh3_ranges_overlap(buf_capacity_out, sizeof(*buf_capacity_out), payload_buf_out, sizeof(*payload_buf_out)) ||
            wh3_ranges_overlap(slot_out, sizeof(*slot_out), dec->arena_base, dec->arena_cap) ||
            wh3_ranges_overlap(payload_buf_out, sizeof(*payload_buf_out), dec->arena_base, dec->arena_cap) ||
            wh3_ranges_overlap(buf_capacity_out, sizeof(*buf_capacity_out), dec->arena_base, dec->arena_cap)) {
            return WirehairV3_InvalidInput;
        }
        if (dec->uses_external_output) {
            const size_t ext_len = static_cast<size_t>(dec->K) * dec->block_bytes;
            if (wh3_ranges_overlap(slot_out, sizeof(*slot_out), dec->output_blocks, ext_len) ||
                wh3_ranges_overlap(payload_buf_out, sizeof(*payload_buf_out), dec->output_blocks, ext_len) ||
                wh3_ranges_overlap(buf_capacity_out, sizeof(*buf_capacity_out), dec->output_blocks, ext_len)) {
                return WirehairV3_InvalidInput;
            }
        }
    }

    uint32_t chosen = UINT32_MAX;
    if (dec->free_extra_count > 0u) {
        const uint32_t extra_lo_w    = dec->K >> 6u;
        const uint64_t extra_lo_mask = ~uint64_t{0u} << (dec->K & 63u);
        for (uint32_t w = dec->free_extra_hi; ; --w) {
            const uint64_t m = dec->free_slot_bits[w] & ((w == extra_lo_w) ? extra_lo_mask : ~uint64_t{0u});
            if (m != 0ULL) {
                dec->free_extra_hi = ((m & (m - 1ULL)) == 0ULL && w > extra_lo_w) ? (w - 1u) : w;
                chosen = (w << 6u) + wh3_msb64(m);
                break;
            }
            if (w <= extra_lo_w) {
                dec->free_extra_hi = extra_lo_w;
                break;
            }
        }
    }
    if (chosen == UINT32_MAX && !dec->decoded_ready && dec->K > 0u) {
        const uint32_t sys_hi_w    = (dec->K - 1u) >> 6u;
        const uint64_t sys_hi_mask =
            ((dec->K & 63u) == 0u) ? ~uint64_t{0u} : ((uint64_t{1u} << (dec->K & 63u)) - 1ULL);
        for (uint32_t w = dec->free_sys_hi; ; --w) {
            const uint64_t m = dec->free_slot_bits[w] & ((w == sys_hi_w) ? sys_hi_mask : ~uint64_t{0u});
            if (m != 0ULL) {
                dec->free_sys_hi = ((m & (m - 1ULL)) == 0ULL && w > 0u) ? (w - 1u) : w;
                chosen = (w << 6u) + wh3_msb64(m);
                break;
            }
            if (w == 0u) {
                dec->free_sys_hi = 0u;
                break;
            }
        }
    }
    if (chosen == UINT32_MAX) return WirehairV3_PoolFull;

    dec->clear_slot_free_bit(chosen);
    dec->set_slot_state(chosen, 1u);
    *slot_out         = chosen;
    *payload_buf_out  = get_decoder_slot_ptr(dec, chosen);
    *buf_capacity_out = dec->block_bytes;
    return WirehairV3_Success;
}

WirehairV3Result wirehair_v3_decoder_commit_slot(
    WirehairV3Decoder* decoder,
    uint32_t slot,
    uint32_t packet_id,
    uint32_t data_bytes)
{
    return decoder_commit_slot_impl(
        reinterpret_cast<Wh3DecoderBase*>(decoder), slot, packet_id, data_bytes, UINT32_MAX);
}

WirehairV3Result wirehair_v3_decoder_try_decode(WirehairV3Decoder* decoder) {
    auto* dec = reinterpret_cast<Wh3DecoderBase*>(decoder);
    if (dec == nullptr || dec->magic != WH3_DECODER_MAGIC) return WirehairV3_InvalidInput;
    if (dec->decoded_ready) return WirehairV3_Success;
    if (dec->sys_received_count == dec->K) {
        return finalize_l0_systematic_complete(dec);
    }
    if (dec->committed_count < dec->K) return WirehairV3_NeedMore;

    const uint32_t S = dec->block_bytes;

    // Step 1 (BUG-14): Compile binary graph & Krylov schedule strictly inside `comp_ws`
    // BEFORE performing any physical slot relocations! On `NeedMore`, 0 slots are touched!
    void*  compiled_sys         = nullptr;
    size_t compiled_arena_used  = 0u;
    bool   requires_prevalidate = false;
    WirehairV3Result cres = wh3_pc_decoder_compile(
        dec, &compiled_sys, &compiled_arena_used, &requires_prevalidate);
    if (cres != WirehairV3_Success) {
        return cres;
    }

    // Step 2 (BUG-03 + ROLLBACK-04): When overdetermined (`q_chk > 0 || free_f < pm.h`) or
    // when any systematic slot is currently reserved (`reserved_sys_count > 0`), validate all
    // 64 B strips + S-TAIL read-only against the UNTOUCHED physical slots before any relocation!
    if (requires_prevalidate) {
        const WirehairV3Result vres =
            wh3_pc_decoder_prevalidate(dec, compiled_sys, compiled_arena_used);
        if (vres != WirehairV3_Success) {
            rebuild_fsm_hash_and_slot_pos(dec);
            return vres;
        }
    }

    // Step 3 (P2A-P2-10): Preflight exact extra-slot capacity BEFORE any physical slot relocation
    // so Step 3 never runs out of extra slots or truncates `p1_log` even at `max_extra_repairs = 1024`!
    {
        uint32_t need_p1 = 0u;
        if (dec->displaced_count > 0u) {
            for (uint32_t r = 0u; r < dec->committed_count; ++r) {
                const uint32_t pid   = dec->rx_ids[r];
                const uint32_t dslot = dec->get_rx_slot(r);
                if (pid < dec->K && dslot < dec->K && dslot != pid) {
                    ++need_p1;
                }
            }
        }
        uint32_t need_p2 = 0u;
        if (dec->reserved_sys_count > 0u) {
            for (uint32_t s = 0u; s < dec->K; ++s) {
                if (dec->get_slot_state(s) == 1u &&
                    ((dec->sys_received_bits[s >> 6u] >> (s & 63u)) & 1ULL) == 0ULL) {
                    ++need_p2;
                }
            }
        }
        if (need_p1 + need_p2 > 0u) {
            uint32_t avail_e02 = 0u;
            for (uint32_t e = 0u; e < dec->max_extra_repairs; ++e) {
                const uint8_t est = dec->get_slot_state(dec->K + e);
                if (est == 0u || est == 2u) ++avail_e02;
            }
            if (need_p1 + need_p2 > avail_e02) {
                rebuild_fsm_hash_and_slot_pos(dec);
                return WirehairV3_PoolFull;
            }
        }
    }

    // Safely evacuate displaced systematic blocks (< K) and back up reserved missing slots (< K).
    // Step 3 preflight above has already proved `need_p1 + need_p2 <= avail_e02`! (B-05)
    if (dec->displaced_count > 0u) {
        for (uint32_t r = 0u; r < dec->committed_count; ++r) {
            const uint32_t pid   = dec->rx_ids[r];
            const uint32_t dslot = dec->get_rx_slot(r);
            if (pid < dec->K && dslot < dec->K && dslot != pid) {
                uint32_t chosen_e = UINT32_MAX;
                for (uint32_t e = 0u; e < dec->max_extra_repairs; ++e) {
                    if (dec->get_slot_state(dec->K + e) == 0u) {
                        chosen_e = e;
                        break;
                    }
                }
                if (chosen_e == UINT32_MAX) {
                    for (uint32_t e = 0u; e < dec->max_extra_repairs; ++e) {
                        if (dec->get_slot_state(dec->K + e) == 2u) {
                            chosen_e = e;
                            break;
                        }
                    }
                }
                if (chosen_e == UINT32_MAX) {
                    dec->magic = 0u;
                    return WirehairV3_PoolFull;
                }
                const uint32_t eslot = dec->K + chosen_e;
                uint8_t* eptr = dec->extra_blocks + static_cast<size_t>(chosen_e) * S;
                uint8_t* dptr = dec->output_blocks + static_cast<size_t>(dslot) * S;
                if (dec->get_slot_state(eslot) == 0u) {
                    std::memcpy(eptr, dptr, S);
                    dec->clear_slot_free_bit(eslot);
                    dec->set_slot_state(eslot, 3u);
                    dec->set_rx_slot(r, eslot);
                    release_decoder_slot(dec, dslot);
                } else {
                    uint32_t r_rep = UINT32_MAX;
                    for (uint32_t rr = 0u; rr < dec->committed_count; ++rr) {
                        if (dec->get_rx_slot(rr) == eslot) {
                            r_rep = rr;
                            break;
                        }
                    }
                    swap_slot_bytes(dptr, eptr, S);
                    dec->set_slot_state(dslot, 2u);
                    if (r_rep != UINT32_MAX) dec->set_rx_slot(r_rep, dslot);
                    dec->set_slot_state(eslot, 3u);
                    dec->set_rx_slot(r, eslot);
                }
            }
        }
    }

    for (uint32_t e = 0u; e < dec->max_extra_repairs; ++e) {
        dec->extra_pkt_ids[e] = UINT32_MAX;
    }
    bool any_miss_reserved = false;
    if (dec->reserved_sys_count > 0u) {
        for (uint32_t s = 0u; s < dec->K; ++s) {
            if (dec->get_slot_state(s) == 1u &&
                ((dec->sys_received_bits[s >> 6u] >> (s & 63u)) & 1ULL) == 0ULL) {
                uint32_t chosen_e = UINT32_MAX;
                for (uint32_t e = 0u; e < dec->max_extra_repairs; ++e) {
                    if (dec->extra_pkt_ids[e] == UINT32_MAX && dec->get_slot_state(dec->K + e) == 0u) {
                        chosen_e = e;
                        break;
                    }
                }
                if (chosen_e == UINT32_MAX) {
                    for (uint32_t e = 0u; e < dec->max_extra_repairs; ++e) {
                        if (dec->extra_pkt_ids[e] == UINT32_MAX && dec->get_slot_state(dec->K + e) == 2u) {
                            chosen_e = e;
                            break;
                        }
                    }
                }
                if (chosen_e == UINT32_MAX) {
                    dec->magic = 0u;
                    return WirehairV3_PoolFull;
                }
                dec->extra_pkt_ids[chosen_e] = s;
                any_miss_reserved = true;
                swap_slot_bytes(dec->output_blocks + static_cast<size_t>(s) * S,
                                dec->extra_blocks + static_cast<size_t>(chosen_e) * S,
                                S);
                if (dec->get_slot_state(dec->K + chosen_e) == 2u) {
                    for (uint32_t r = 0u; r < dec->committed_count; ++r) {
                        if (dec->get_rx_slot(r) == dec->K + chosen_e) {
                            dec->set_rx_slot(r, s);
                            break;
                        }
                    }
                }
            }
        }
    }

    // Record displaced systematic blocks (`dslot >= K`, `slot_state == 3`, disjoint from backed-up
    // missing-reserved slots `slot_state in {0, 2}`) in `extra_pkt_ids[dslot - K]` (`0x80000000u | pid`)
    // BEFORE `wh3_pc_decoder_execute` reclaims `rx_ids` / `rx_slots` for Phase-4 strip buffers!
    if (dec->displaced_count > 0u) {
        for (uint32_t r = 0u; r < dec->committed_count; ++r) {
            const uint32_t pid   = dec->rx_ids[r];
            const uint32_t dslot = dec->get_rx_slot(r);
            if (pid < dec->K && dslot >= dec->K) {
                dec->extra_pkt_ids[dslot - dec->K] = 0x80000000u | pid;
            }
        }
    }

    const WirehairV3Result eres =
        wh3_pc_decoder_execute(dec, compiled_sys, compiled_arena_used);
    if (eres != WirehairV3_Success) {
        // P2A-P1-06: All fallible checks ran prior to slot relocation; if an impossible post-relocation
        // error ever occurred, poison `dec->magic` so partially relocated state is never exposed.
        dec->magic = 0u;
        return eres;
    }

    if (any_miss_reserved) {
        for (uint32_t e = 0u; e < dec->max_extra_repairs; ++e) {
            const uint32_t tag = dec->extra_pkt_ids[e];
            if (tag < dec->K) {
                swap_slot_bytes(dec->output_blocks + static_cast<size_t>(tag) * S,
                                dec->extra_blocks + static_cast<size_t>(e) * S,
                                S);
                dec->clear_slot_free_bit(dec->K + e);
                dec->set_slot_state(dec->K + e, 2u);
            }
        }
    }

    if (dec->displaced_count > 0u) {
        for (uint32_t e = 0u; e < dec->max_extra_repairs && dec->displaced_count > 0u; ++e) {
            const uint32_t tag = dec->extra_pkt_ids[e];
            if (tag != UINT32_MAX && (tag & 0x80000000u) != 0u) {
                const uint32_t pid   = tag & 0x7FFFFFFFu;
                const uint32_t dslot = dec->K + e;
                if (dec->get_slot_state(pid) == 1u) {
                    dec->clear_slot_free_bit(dslot);
                    dec->set_slot_state(dslot, 2u);
                    dec->extra_pkt_ids[e] = pid;
                    --dec->displaced_count;
                } else {
                    uint8_t* home_ptr = dec->output_blocks + static_cast<size_t>(pid) * S;
                    uint8_t* dptr     = dec->extra_blocks  + static_cast<size_t>(e) * S;
                    std::memcpy(home_ptr, dptr, S);
                    dec->clear_slot_free_bit(pid);
                    dec->set_slot_state(pid, 2u);
                    dec->extra_pkt_ids[e] = UINT32_MAX;
                    --dec->displaced_count;
                    release_decoder_slot(dec, dslot);
                }
            }
        }
    }

    finalize_post_decode_slots(dec);
    return WirehairV3_Success;
}

WirehairV3Result wirehair_v3_decoder_push_packet(
    WirehairV3Decoder* decoder,
    uint32_t packet_id,
    const void* packet_data,
    uint32_t data_bytes)
{
    auto* dec = reinterpret_cast<Wh3DecoderBase*>(decoder);
    if (dec == nullptr || dec->magic != WH3_DECODER_MAGIC || packet_data == nullptr) {
        return WirehairV3_InvalidInput;
    }
    const uint32_t expected_bytes = (packet_id + 1u == dec->K) ? dec->final_block_bytes : dec->block_bytes;
    if (data_bytes != expected_bytes) return WirehairV3_InvalidSize;

    if (dec->decoded_ready) {
        if (packet_id < dec->K) {
            const uint8_t* home_ptr = get_decoded_sys_block_ptr(dec, packet_id);
            return (std::memcmp(packet_data, home_ptr, expected_bytes) == 0)
                ? WirehairV3_Success
                : WirehairV3_DuplicateConflict;
        }
        return WirehairV3_Success;
    }

    uint32_t known_new_repair_hidx = UINT32_MAX;
    if (packet_id < dec->K) {
        if (((dec->sys_received_bits[packet_id >> 6u] >> (packet_id & 63u)) & 1ULL) != 0ULL) {
            const uint8_t* auth_ptr = get_authoritative_sys_ptr(dec, packet_id);
            if (std::memcmp(packet_data, auth_ptr, expected_bytes) != 0) {
                return WirehairV3_DuplicateConflict;
            }
            if (dec->sys_received_count == dec->K) {
                return finalize_l0_systematic_complete(dec);
            }
            return WirehairV3_NeedMore;
        }
        if (dec->get_slot_state(packet_id) == 0u) {
            dec->clear_slot_free_bit(packet_id);
            dec->set_slot_state(packet_id, 1u);
            uint8_t* dst = dec->output_blocks + static_cast<size_t>(packet_id) * dec->block_bytes;
            // BUG-12: Skip copy on exact alias; memmove for safe partial-overlap tolerance!
            if (dst != packet_data) {
                std::memmove(dst, packet_data, expected_bytes);
            }
            const WirehairV3Result cres =
                decoder_commit_slot_impl(dec, packet_id, packet_id, data_bytes, UINT32_MAX);
            if (cres != WirehairV3_NeedMore) return cres;
            if (dec->committed_count >= dec->K) return wirehair_v3_decoder_try_decode(decoder);
            return WirehairV3_NeedMore;
        }
    } else {
        uint32_t prev_pos = UINT32_MAX;
        if (lookup_repair_hash(dec, packet_id, known_new_repair_hidx, prev_pos)) {
            const uint8_t* prev_ptr = get_decoder_slot_ptr(dec, dec->get_rx_slot(prev_pos));
            if (std::memcmp(packet_data, prev_ptr, expected_bytes) != 0) {
                return WirehairV3_DuplicateConflict;
            }
            if (dec->sys_received_count == dec->K) {
                return finalize_l0_systematic_complete(dec);
            }
            return WirehairV3_NeedMore;
        }
    }

    uint32_t slot = 0u, cap = 0u;
    void* buf = nullptr;
    WirehairV3Result res = wirehair_v3_decoder_reserve_slot(decoder, &slot, &buf, &cap);
    if (res != WirehairV3_Success) return res;
    if (buf != packet_data) {
        std::memmove(buf, packet_data, data_bytes);
    }

    res = decoder_commit_slot_impl(dec, slot, packet_id, data_bytes, known_new_repair_hidx);
    if (res != WirehairV3_NeedMore) return res;
    if (dec->committed_count >= dec->K) {
        return wirehair_v3_decoder_try_decode(decoder);
    }
    return WirehairV3_NeedMore;
}

WirehairV3Result wirehair_v3_decoder_recover(
    const WirehairV3Decoder* decoder,
    void* message_out,
    uint64_t output_capacity,
    uint64_t* bytes_out)
{
    const auto* dec = reinterpret_cast<const Wh3DecoderBase*>(decoder);
    if (dec == nullptr || dec->magic != WH3_DECODER_MAGIC) return WirehairV3_InvalidInput;
    if (!dec->decoded_ready) return WirehairV3_NotReady;

    const uint64_t req = dec->desc.message_bytes;
    const size_t full_storage_bytes = static_cast<size_t>(dec->K) * dec->block_bytes;
    const size_t chk_len = (output_capacity < req)
        ? static_cast<size_t>(output_capacity)
        : static_cast<size_t>(req);
    if (bytes_out != nullptr) {
        if (wh3_ranges_overlap(bytes_out, sizeof(*bytes_out), dec->arena_base, dec->arena_cap)) {
            return WirehairV3_InvalidInput;
        }
        if (message_out != nullptr && chk_len > 0u &&
            wh3_ranges_overlap(message_out, chk_len, bytes_out, sizeof(*bytes_out))) {
            return WirehairV3_InvalidInput;
        }
        if (wh3_ranges_overlap(bytes_out, sizeof(*bytes_out), dec->output_blocks, full_storage_bytes)) {
            return WirehairV3_InvalidInput;
        }
    }
    if (message_out != nullptr) {
        if (chk_len > 0u && wh3_ranges_overlap(message_out, chk_len, dec->arena_base, dec->arena_cap)) {
            return WirehairV3_InvalidInput;
        }
        if (message_out == dec->output_blocks) {
            // BUG-04: Reject in-place external-output recovery while any systematic slot is reserved!
            if (dec->reserved_sys_count > 0u) {
                return WirehairV3_NotReady;
            }
        } else if (chk_len > 0u &&
                   wh3_ranges_overlap(message_out, chk_len, dec->output_blocks, full_storage_bytes)) {
            return WirehairV3_InvalidInput;
        }
    }
    if (bytes_out != nullptr) {
        *bytes_out = req;
    }
    if (message_out == nullptr || output_capacity < req) return WirehairV3_BufferTooSmall;
    if (message_out != dec->output_blocks) {
        if (dec->reserved_sys_count == 0u) {
            std::memcpy(message_out, dec->output_blocks, static_cast<size_t>(req));
        } else {
            // P2A-P1-07 + S3-OPT-08: Single-pass block recovery reading backups directly for reserved slots
            // (never reading caller-reserved `< K` slots in `output_blocks`!).
            auto* dst_u8 = static_cast<uint8_t*>(message_out);
            for (uint32_t s = 0u; s < dec->K; ++s) {
                const uint32_t blk_len = (s + 1u == dec->K) ? dec->final_block_bytes : dec->block_bytes;
                const uint8_t* auth_src = get_decoded_sys_block_ptr(dec, s);
                std::memcpy(dst_u8 + static_cast<size_t>(s) * dec->block_bytes, auth_src, blk_len);
            }
        }
    }
    return WirehairV3_Success;
}

WirehairV3Result wirehair_v3_decoder_recover_block(
    const WirehairV3Decoder* decoder,
    uint32_t block_id,
    void* block_out,
    uint32_t output_capacity,
    uint32_t* bytes_out)
{
    const auto* dec = reinterpret_cast<const Wh3DecoderBase*>(decoder);
    if (dec == nullptr || dec->magic != WH3_DECODER_MAGIC) return WirehairV3_InvalidInput;
    // BUG-30: Validate `block_id < dec->K` before `!dec->decoded_ready`!
    if (block_id >= dec->K) return WirehairV3_InvalidInput;
    if (!dec->decoded_ready) return WirehairV3_NotReady;

    const uint32_t req     = (block_id + 1u == dec->K) ? dec->final_block_bytes : dec->block_bytes;
    const size_t   chk_len = (output_capacity < req) ? output_capacity : req;
    const size_t full_storage_bytes = static_cast<size_t>(dec->K) * dec->block_bytes;
    const uint8_t* home_src = dec->output_blocks + static_cast<size_t>(block_id) * dec->block_bytes;
    if (bytes_out != nullptr) {
        if (wh3_ranges_overlap(bytes_out, sizeof(*bytes_out), dec->arena_base, dec->arena_cap)) {
            return WirehairV3_InvalidInput;
        }
        if (block_out != nullptr && chk_len > 0u &&
            wh3_ranges_overlap(block_out, chk_len, bytes_out, sizeof(*bytes_out))) {
            return WirehairV3_InvalidInput;
        }
        if (wh3_ranges_overlap(bytes_out, sizeof(*bytes_out), dec->output_blocks, full_storage_bytes)) {
            return WirehairV3_InvalidInput;
        }
    }
    if (block_out != nullptr) {
        if (chk_len > 0u && wh3_ranges_overlap(block_out, chk_len, dec->arena_base, dec->arena_cap)) {
            return WirehairV3_InvalidInput;
        }
        if (block_out == home_src) {
            // BUG-04: Reject in-place recovery overlapping output_blocks while any systematic slot is reserved!
            if (dec->reserved_sys_count > 0u) {
                return WirehairV3_NotReady;
            }
        } else if (chk_len > 0u &&
                   wh3_ranges_overlap(block_out, chk_len, dec->output_blocks, full_storage_bytes)) {
            return WirehairV3_InvalidInput;
        }
    }
    if (bytes_out != nullptr) {
        *bytes_out = req;
    }
    if (block_out == nullptr || output_capacity < req) return WirehairV3_BufferTooSmall;

    const uint8_t* auth_src = get_decoded_sys_block_ptr(dec, block_id);
    if (block_out != auth_src) {
        std::memcpy(block_out, auth_src, req);
    }
    return WirehairV3_Success;
}

}  // extern "C"
