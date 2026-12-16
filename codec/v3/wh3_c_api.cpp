#include "wh3_internal.hpp"
#include "wh3_sparse_engine.hpp"
#include <cstring>
#include <type_traits>

namespace wirehair_v3 {
namespace {

inline uint32_t read_le32(const uint8_t* p) noexcept {
    return static_cast<uint32_t>(p[0]) |
           (static_cast<uint32_t>(p[1]) << 8) |
           (static_cast<uint32_t>(p[2]) << 16) |
           (static_cast<uint32_t>(p[3]) << 24);
}

inline uint64_t read_le64(const uint8_t* p) noexcept {
    return static_cast<uint64_t>(read_le32(p)) |
           (static_cast<uint64_t>(read_le32(p + 4)) << 32);
}

inline void write_le32(uint8_t* p, uint32_t v) noexcept {
    p[0] = static_cast<uint8_t>(v & 0xFFu);
    p[1] = static_cast<uint8_t>((v >> 8) & 0xFFu);
    p[2] = static_cast<uint8_t>((v >> 16) & 0xFFu);
    p[3] = static_cast<uint8_t>((v >> 24) & 0xFFu);
}

inline void write_le64(uint8_t* p, uint64_t v) noexcept {
    write_le32(p, static_cast<uint32_t>(v & 0xFFFFFFFFULL));
    write_le32(p + 4, static_cast<uint32_t>(v >> 32));
}

inline bool ranges_overlap(const void* a, size_t a_len, const void* b, size_t b_len) noexcept {
    if (a == nullptr || b == nullptr || a_len == 0u || b_len == 0u) return false;
    const uintptr_t ua = reinterpret_cast<uintptr_t>(a);
    const uintptr_t ub = reinterpret_cast<uintptr_t>(b);
    if (ua > (~uintptr_t(0)) - a_len || ub > (~uintptr_t(0)) - b_len) return true;
    return (ua < ub + b_len) && (ub < ua + a_len);
}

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

// Find rx_pos of an already-received systematic packet (< K) when it might currently be displaced (state == 3u)
inline uint32_t find_displaced_sys_rx_pos(const Wh3DecoderBase* dec, uint32_t sys_id) noexcept {
    for (uint32_t r = 0u; r < dec->committed_count; ++r) {
        if (dec->rx_ids[r] == sys_id && dec->get_rx_slot(r) != sys_id) {
            return r;
        }
    }
    return UINT32_MAX;
}

inline const uint8_t* get_decoded_sys_block_ptr(const Wh3DecoderBase* dec, uint32_t sys_id) noexcept {
    if (dec->get_slot_state(sys_id) == 1u) {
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

// Seal solved systematic slots < K and record cached post-decode repair IDs on extra slots not already
// holding a pre-reserved (`state == 1u`) systematic backup (`extra_pkt_ids[e] < K`) (+0 B arena, +0 B stack!).
inline void finalize_post_decode_slots(Wh3DecoderBase* dec) noexcept {
    for (uint32_t r = 0u; r < dec->committed_count; ++r) {
        const uint32_t s   = dec->get_rx_slot(r);
        const uint32_t pid = dec->rx_ids[r];
        if (pid >= dec->K && s >= dec->K && dec->get_slot_state(s) == 2u) {
            const uint32_t e = s - dec->K;
            if (dec->extra_pkt_ids[e] >= dec->K) {
                dec->extra_pkt_ids[e] = pid;
            }
        }
    }
    for (uint32_t s = 0u; s < dec->K; ++s) {
        if (dec->get_slot_state(s) == 0u) {
            dec->clear_slot_free_bit(s);
            dec->set_slot_state(s, 2u);
        }
    }
    dec->free_sys_hi   = 0u;
    dec->decoded_ready = true;
}

// Look up repair_id (>= K) in non-pow2 Lemire-mulhi hash_rx_pos table (UINT32_MAX = empty; supports 0xFFFFFFFFu!)
inline bool lookup_repair_hash(
    const Wh3DecoderBase* dec,
    uint32_t repair_id,
    uint32_t& out_hidx,
    uint32_t& out_rx_pos) noexcept
{
    const uint32_t hcap = dec->hash_cap;
    const uint32_t h32  = static_cast<uint32_t>((static_cast<uint64_t>(repair_id) * 0x9E3779B97F4A7C15ULL) >> 32);
    uint32_t hidx = static_cast<uint32_t>((static_cast<uint64_t>(h32) * hcap) >> 32);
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

WirehairV3Result validate_descriptor_struct(
    const WirehairV3Descriptor* desc,
    uint32_t& out_K,
    uint32_t& out_final_bytes) noexcept
{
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
        desc->message_bytes > static_cast<uint64_t>(~size_t(0))) {
        return WirehairV3_InvalidSize;
    }

    const uint64_t bb  = desc->block_bytes;
    const uint64_t q   = desc->message_bytes / bb;
    const uint64_t rem = desc->message_bytes % bb;
    const uint64_t k64 = q + ((rem != 0ULL) ? 1ULL : 0ULL);
    if (k64 < WIREHAIR_V3_MIN_BLOCKS || k64 > WIREHAIR_V3_MAX_BLOCKS ||
        k64 > static_cast<uint64_t>(~size_t(0)) / bb) {
        return WirehairV3_InvalidSize;
    }

    out_K = static_cast<uint32_t>(k64);
    out_final_bytes = (rem != 0ULL) ? static_cast<uint32_t>(rem) : desc->block_bytes;
    return WirehairV3_Success;
}

WirehairV3Result validate_encoder_options(
    const WirehairV3EncoderOptions* options,
    WirehairV3EncoderOptions& norm_out) noexcept
{
    norm_out = {};
    norm_out.struct_bytes    = sizeof(WirehairV3EncoderOptions);
    norm_out.options_version = WIREHAIR_V3_API_VERSION;
    norm_out.source_policy   = WirehairV3Source_PreparedFast;
    norm_out.isa_override    = WirehairV3Isa_Auto;

    if (options == nullptr) return WirehairV3_Success;
    if (options->struct_bytes != sizeof(WirehairV3EncoderOptions)) return WirehairV3_InvalidSize;
    if (options->options_version != WIREHAIR_V3_API_VERSION) return WirehairV3_UnsupportedVersion;
    if (options->reserved != 0ULL || options->exec.reserved != 0u) return WirehairV3_ReservedNonzero;
#if UINTPTR_MAX == 0xFFFFFFFFu
    if (options->external_ptr_pad != 0u) return WirehairV3_ReservedNonzero;
#endif
    if (options->source_policy != WirehairV3Source_BorrowedImmutable &&
        options->source_policy != WirehairV3Source_OwnedCopy &&
        options->source_policy != WirehairV3Source_PreparedFast) {
        return WirehairV3_InvalidInput;
    }
    if (options->isa_override < WirehairV3Isa_Auto || options->isa_override > WirehairV3Isa_NEON) {
        return WirehairV3_InvalidInput;
    }
    norm_out = *options;
    return WirehairV3_Success;
}

WirehairV3Result validate_decoder_options(
    const WirehairV3DecoderOptions* options,
    uint32_t K,
    uint32_t block_bytes,
    WirehairV3DecoderOptions& norm_out) noexcept
{
    norm_out = {};
    norm_out.struct_bytes      = sizeof(WirehairV3DecoderOptions);
    norm_out.options_version   = WIREHAIR_V3_API_VERSION;
    norm_out.max_extra_repairs = 16u;
    norm_out.isa_override      = WirehairV3Isa_Auto;

    if (options == nullptr) return WirehairV3_Success;
    if (options->struct_bytes != sizeof(WirehairV3DecoderOptions)) return WirehairV3_InvalidSize;
    if (options->options_version != WIREHAIR_V3_API_VERSION) return WirehairV3_UnsupportedVersion;
    if (options->reserved != 0ULL || options->exec.reserved != 0u) return WirehairV3_ReservedNonzero;
#if UINTPTR_MAX == 0xFFFFFFFFu
    if (options->external_ptr_pad != 0u) return WirehairV3_ReservedNonzero;
#endif
    if (options->isa_override < WirehairV3Isa_Auto || options->isa_override > WirehairV3Isa_NEON) {
        return WirehairV3_InvalidInput;
    }
    if (options->max_extra_repairs > 1024u) return WirehairV3_InvalidSize;
    if (options->external_output_buf != nullptr) {
        if (options->external_output_bytes > static_cast<uint64_t>(~size_t(0))) return WirehairV3_InvalidSize;
        const uint64_t min_ext = static_cast<uint64_t>(K) * static_cast<uint64_t>(block_bytes);
        if (options->external_output_bytes < min_ext) return WirehairV3_BufferTooSmall;
    } else if (options->external_output_bytes != 0ULL) {
        return WirehairV3_InvalidInput;
    }
    norm_out = *options;
    if (norm_out.max_extra_repairs == 0u) norm_out.max_extra_repairs = 16u;
    return WirehairV3_Success;
}

// Single shared checked 8-phase encoder layout planner (`arena_base == nullptr` == `arena_base != nullptr` exact!)
bool compute_encoder_arena_layout(
    uint32_t K,
    uint32_t S,
    const WirehairV3EncoderOptions& opts,
    uint8_t* arena_base,
    size_t arena_cap,
    Wh3EncoderBase** enc_out,
    size_t& total_bytes) noexcept
{
    total_bytes = 0u;
    Wh3LayoutPlanner plan(arena_base, arena_cap);
    const WirehairV3Regime reg = wh3_select_regime(K);
    const uint32_t mw = (opts.exec.parallel_for != nullptr && opts.exec.max_workers > 1u)
        ? opts.exec.max_workers
        : 1u;

    Wh3EncoderBase* enc = nullptr;
    if (!plan.alloc(&enc, 1u, WH3_PH_ALL)) return false;

    const bool need_owned_copy =
        (opts.source_policy == WirehairV3Source_OwnedCopy) ||
        (opts.source_policy == WirehairV3Source_PreparedFast && reg == WirehairV3Regime_R0_Cauchy);

    if (need_owned_copy) {
        if (K > (~size_t(0)) / S) return false;
        uint8_t* omsg = nullptr;
        if (!plan.alloc(&omsg, static_cast<size_t>(K) * S, WH3_PH_ALL)) return false;
        if (enc != nullptr) {
            enc->owned_msg  = omsg;
            enc->detach_buf = nullptr;
        }
    } else if (reg == WirehairV3Regime_R0_Cauchy) {
        if (K > (~size_t(0)) / S) return false;
        uint8_t* dbuf = nullptr;
        if (!plan.alloc(&dbuf, static_cast<size_t>(K) * S, WH3_PH_ALL)) return false;
        if (enc != nullptr) {
            enc->owned_msg  = nullptr;
            enc->detach_buf = dbuf;
        }
    } else if (enc != nullptr) {
        enc->owned_msg  = nullptr;
        enc->detach_buf = nullptr;
    }

    if (reg == WirehairV3Regime_R0_Cauchy) {
        if (!wh3_r0_encoder_layout(K, S, plan, enc)) return false;
    } else if (reg == WirehairV3Regime_R1_Flat) {
        if (!wh3_r1_encoder_layout(K, S, mw, plan, enc)) return false;
    } else {
        if (!wh3_r2_encoder_layout(K, S, mw, plan, enc)) return false;
    }

    if (!plan.finalize(total_bytes)) return false;
    if (enc_out != nullptr) *enc_out = enc;
    return true;
}

// Single shared checked 8-phase decoder layout planner (`arena_base == nullptr` == `arena_base != nullptr` exact!)
bool compute_decoder_arena_layout(
    uint32_t K,
    uint32_t S,
    const WirehairV3DecoderOptions& opts,
    uint8_t* arena_base,
    size_t arena_cap,
    Wh3DecoderBase** dec_out,
    size_t& total_bytes) noexcept
{
    total_bytes = 0u;
    Wh3LayoutPlanner plan(arena_base, arena_cap);
    const uint32_t extra      = opts.max_extra_repairs;
    if (K > UINT32_MAX - extra) return false;
    if (K > (~size_t(0)) / S || extra > (~size_t(0)) / S) return false;
    const uint32_t pool_cap   = K + extra;
    if (pool_cap > UINT32_MAX - (pool_cap >> 2) - 32u) return false;
    const bool     small_pool = (pool_cap < 65535u);
    const uint32_t sys_words  = (K + 63u) / 64u;
    const uint32_t free_words = (pool_cap + 63u) / 64u;
    const uint32_t st_words   = (pool_cap + 31u) / 32u;
    const uint32_t hash_cap   = pool_cap + (pool_cap >> 2) + 32u;

    Wh3DecoderBase* dec = nullptr;
    if (!plan.alloc(&dec, 1u, WH3_PH_ALL)) return false;

    if (opts.external_output_buf == nullptr) {
        if (!plan.alloc(dec ? &dec->output_blocks : nullptr, static_cast<size_t>(K) * S, WH3_PH_ALL)) return false;
    }
    if (!plan.alloc(dec ? &dec->extra_blocks : nullptr, static_cast<size_t>(extra) * S, WH3_PH_ALL)) return false;
    if (!plan.alloc(dec ? &dec->extra_pkt_ids : nullptr, extra, WH3_PH_ALL)) return false;
    if (!plan.alloc(dec ? &dec->sys_received_bits : nullptr, sys_words, WH3_PH_ALL)) return false;
    if (!plan.alloc(dec ? &dec->free_slot_bits : nullptr, free_words, WH3_PH_ALL)) return false;
    if (!plan.alloc(dec ? &dec->slot_state_2b : nullptr, st_words, WH3_PH_ALL)) return false;
    if (!plan.alloc(dec ? &dec->rx_ids : nullptr, pool_cap, WH3_PH_ALL)) return false;

    if (small_pool) {
        if (!plan.alloc(dec ? &dec->rx_slots16 : nullptr, pool_cap, WH3_PH_ALL)) return false;
    } else {
        if (!plan.alloc(dec ? &dec->rx_slots32 : nullptr, pool_cap, WH3_PH_ALL)) return false;
    }

    const uint32_t mw = (opts.exec.parallel_for != nullptr && opts.exec.max_workers > 1u)
        ? opts.exec.max_workers
        : 1u;
    const WirehairV3Regime reg = wh3_select_regime(K);
    if (reg == WirehairV3Regime_R0_Cauchy) {
        if (!wh3_r0_decoder_layout(K, S, extra, mw, plan, dec)) return false;
    } else if (reg == WirehairV3Regime_R1_Flat) {
        if (!wh3_r1_decoder_layout(K, S, extra, mw, plan, dec)) return false;
    } else {
        if (!wh3_r2_decoder_layout(K, S, extra, mw, plan, dec)) return false;
    }

    // Place `WH3_PH_PRE_S2` (`hash_rx_pos` & `slot_rx_pos`) AFTER persistent/bridge arrays so `[BridgeEnd .. Peak)`
    // overlays Stage 2 (`WH3_PH_S2`) contiguously with 0 fragmentation holes while surviving all NeedMore retries!
    if (small_pool) {
        if (!plan.alloc(dec ? &dec->hash_rx_pos16 : nullptr, hash_cap, WH3_PH_PRE_S2)) return false;
        if (!plan.alloc(dec ? &dec->slot_rx_pos16 : nullptr, pool_cap, WH3_PH_PRE_S2)) return false;
        if (dec != nullptr) {
            dec->rx_slots32    = nullptr;
            dec->hash_rx_pos32 = nullptr;
            dec->slot_rx_pos32 = nullptr;
        }
    } else {
        if (!plan.alloc(dec ? &dec->hash_rx_pos32 : nullptr, hash_cap, WH3_PH_PRE_S2)) return false;
        if (!plan.alloc(dec ? &dec->slot_rx_pos32 : nullptr, pool_cap, WH3_PH_PRE_S2)) return false;
        if (dec != nullptr) {
            dec->rx_slots16    = nullptr;
            dec->hash_rx_pos16 = nullptr;
            dec->slot_rx_pos16 = nullptr;
        }
    }

    if (!plan.finalize(total_bytes)) return false;
    if (dec != nullptr) {
        if (opts.external_output_buf != nullptr) {
            dec->output_blocks        = static_cast<uint8_t*>(opts.external_output_buf);
            dec->uses_external_output = true;
        } else {
            dec->uses_external_output = false;
        }
        dec->small_pool    = small_pool;
        dec->free_words    = free_words;
        dec->pool_capacity = pool_cap;
        dec->hash_cap      = hash_cap;
    }
    if (dec_out != nullptr) *dec_out = dec;
    return true;
}

} // namespace
} // namespace wirehair_v3

using namespace wirehair_v3;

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
    return wh3_select_kernels(isa_override).name;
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
    if (ranges_overlap(desc, sizeof(*desc), bytes_out, WIREHAIR_V3_DESCRIPTOR_BYTES)) {
        return WirehairV3_InvalidInput;
    }
    uint32_t K = 0u, fb = 0u;
    const WirehairV3Result vres = validate_descriptor_struct(desc, K, fb);
    if (vres != WirehairV3_Success) return vres;
    if (capacity < WIREHAIR_V3_DESCRIPTOR_BYTES) return WirehairV3_BufferTooSmall;

    uint8_t* p = static_cast<uint8_t*>(bytes_out);
    p[0] = 'W'; p[1] = 'H'; p[2] = 'V'; p[3] = '3';
    write_le32(p +  4, desc->encoding_version);
    write_le64(p +  8, desc->profile_id);
    write_le64(p + 16, desc->message_bytes);
    write_le32(p + 24, desc->block_bytes);
    write_le32(p + 28, desc->seed);
    return WirehairV3_Success;
}

WirehairV3Result wirehair_v3_descriptor_validate(
    const void* bytes,
    size_t byte_len,
    WirehairV3Descriptor* desc_out)
{
    if (bytes == nullptr) return WirehairV3_InvalidInput;
    if (byte_len != WIREHAIR_V3_DESCRIPTOR_BYTES) return WirehairV3_InvalidSize;
    if (desc_out != nullptr && ranges_overlap(bytes, WIREHAIR_V3_DESCRIPTOR_BYTES, desc_out, sizeof(*desc_out))) {
        return WirehairV3_InvalidInput;
    }

    const uint8_t* p = static_cast<const uint8_t*>(bytes);
    WirehairV3Descriptor d{};
    std::memcpy(d.magic, p, 4);
    d.encoding_version = read_le32(p + 4);
    d.profile_id       = read_le64(p + 8);
    d.message_bytes    = read_le64(p + 16);
    d.block_bytes      = read_le32(p + 24);
    d.seed             = read_le32(p + 28);

    uint32_t K = 0u, fb = 0u;
    const WirehairV3Result vres = validate_descriptor_struct(&d, K, fb);
    if (vres != WirehairV3_Success) return vres;

    if (desc_out != nullptr) *desc_out = d;
    return WirehairV3_Success;
}

WirehairV3Result wirehair_v3_encoder_requirements(
    const WirehairV3Descriptor* desc,
    const WirehairV3EncoderOptions* options,
    WirehairV3Requirements* req_out)
{
    if (req_out == nullptr) return WirehairV3_InvalidInput;
    uint32_t K = 0u, fb = 0u;
    WirehairV3Result res = validate_descriptor_struct(desc, K, fb);
    if (res != WirehairV3_Success) return res;

    WirehairV3EncoderOptions norm{};
    res = validate_encoder_options(options, norm);
    if (res != WirehairV3_Success) return res;

    size_t total = 0u;
    if (!compute_encoder_arena_layout(K, desc->block_bytes, norm, nullptr, 0u, nullptr, total)) {
        return WirehairV3_InvalidSize;
    }

    req_out->arena_bytes       = total;
    req_out->message_bytes     = desc->message_bytes;
    req_out->block_bytes       = desc->block_bytes;
    req_out->final_block_bytes = fb;
    req_out->block_count       = K;
    req_out->arena_alignment   = WIREHAIR_V3_ARENA_ALIGNMENT;
    req_out->regime            = wh3_select_regime(K);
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
    *encoder_out = nullptr;
    if (message == nullptr || arena == nullptr) return WirehairV3_InvalidInput;
    if ((reinterpret_cast<uintptr_t>(arena) & (WIREHAIR_V3_ARENA_ALIGNMENT - 1u)) != 0u) {
        return WirehairV3_UnalignedArena;
    }

    WirehairV3Requirements req{};
    WirehairV3Result res = wirehair_v3_encoder_requirements(desc, options, &req);
    if (res != WirehairV3_Success) return res;
    if (arena_bytes < req.arena_bytes) return WirehairV3_BufferTooSmall;
    if (ranges_overlap(arena, arena_bytes, message, static_cast<size_t>(desc->message_bytes))) {
        return WirehairV3_InvalidInput;
    }

    WirehairV3EncoderOptions norm{};
    validate_encoder_options(options, norm);

    Wh3EncoderBase* enc = nullptr;
    size_t layout_bytes = 0u;
    if (!compute_encoder_arena_layout(req.block_count, req.block_bytes, norm, static_cast<uint8_t*>(arena), arena_bytes, &enc, layout_bytes) ||
        enc == nullptr || layout_bytes != req.arena_bytes) {
        return WirehairV3_BufferTooSmall;
    }

    enc->magic             = WH3_ENCODER_MAGIC;
    enc->regime            = req.regime;
    enc->desc              = *desc;
    enc->K                 = req.block_count;
    enc->block_bytes       = req.block_bytes;
    enc->final_block_bytes = req.final_block_bytes;
    enc->source_policy     = norm.source_policy;
    enc->exec              = norm.exec;
    enc->kernels           = &wh3_select_kernels(norm.isa_override);
    enc->encoded_ready     = false;

    if (enc->owned_msg == nullptr) {
        enc->borrowed_msg = static_cast<const uint8_t*>(message);
    } else {
        enc->borrowed_msg = nullptr;
        const size_t padded_bytes = static_cast<size_t>(enc->K) * enc->block_bytes;
        std::memcpy(enc->owned_msg, message, static_cast<size_t>(desc->message_bytes));
        if (padded_bytes > desc->message_bytes) {
            std::memset(enc->owned_msg + desc->message_bytes, 0, padded_bytes - static_cast<size_t>(desc->message_bytes));
        }
    }

    // Initialize seed-fixed static code structure for R1/R2 once `enc->desc.seed` is populated!
    if (enc->regime == WirehairV3Regime_R1_Flat) {
        if (!wh3_sparse_encoder_post_init<uint16_t, false>(enc)) return WirehairV3_BufferTooSmall;
    } else if (enc->regime == WirehairV3Regime_R2_Ring) {
        if (!wh3_sparse_encoder_post_init<uint32_t, true>(enc)) return WirehairV3_BufferTooSmall;
    }

    res = wirehair_v3_encoder_encode_block(reinterpret_cast<WirehairV3Encoder*>(enc));
    if (res != WirehairV3_Success) return res;

    if (norm.source_policy == WirehairV3Source_PreparedFast && enc->regime != WirehairV3Regime_R0_Cauchy) {
        enc->borrowed_msg = nullptr;
    }

    *encoder_out = reinterpret_cast<WirehairV3Encoder*>(enc);
    return WirehairV3_Success;
}

WirehairV3Result wirehair_v3_encoder_encode_block(WirehairV3Encoder* encoder) {
    auto* enc = reinterpret_cast<Wh3EncoderBase*>(encoder);
    if (enc == nullptr || enc->magic != WH3_ENCODER_MAGIC) return WirehairV3_InvalidInput;
    if (enc->borrowed_msg == nullptr && enc->owned_msg == nullptr) return WirehairV3_NotReady;

    if (enc->regime == WirehairV3Regime_R0_Cauchy) return wh3_r0_encoder_encode(enc);
    if (enc->regime == WirehairV3Regime_R1_Flat)   return wh3_r1_encoder_encode(enc);
    return wh3_r2_encoder_encode(enc);
}

WirehairV3Result wirehair_v3_encoder_detach_input(WirehairV3Encoder* encoder) {
    auto* enc = reinterpret_cast<Wh3EncoderBase*>(encoder);
    if (enc == nullptr || enc->magic != WH3_ENCODER_MAGIC) return WirehairV3_InvalidInput;
    if (enc->owned_msg != nullptr || enc->borrowed_msg == nullptr) {
        enc->borrowed_msg = nullptr;
        return WirehairV3_Success;
    }
    if (enc->regime == WirehairV3Regime_R0_Cauchy) {
        if (enc->detach_buf == nullptr) return WirehairV3_InvalidInput;
        const size_t msg_bytes    = static_cast<size_t>(enc->desc.message_bytes);
        const size_t padded_bytes = static_cast<size_t>(enc->K) * enc->block_bytes;
        std::memcpy(enc->detach_buf, enc->borrowed_msg, msg_bytes);
        if (padded_bytes > msg_bytes) {
            std::memset(enc->detach_buf + msg_bytes, 0, padded_bytes - msg_bytes);
        }
        enc->owned_msg    = enc->detach_buf;
        enc->borrowed_msg = nullptr;
        return WirehairV3_Success;
    }
    if (enc->encoded_ready) {
        enc->borrowed_msg = nullptr;
        return WirehairV3_Success;
    }
    return WirehairV3_NotReady;
}

WirehairV3Result wirehair_v3_encoder_emit_packet(
    const WirehairV3Encoder* encoder,
    uint32_t packet_id,
    void* packet_out,
    uint32_t output_capacity,
    uint32_t* packet_bytes_out)
{
    const auto* enc = reinterpret_cast<const Wh3EncoderBase*>(encoder);
    if (enc == nullptr || enc->magic != WH3_ENCODER_MAGIC || packet_bytes_out == nullptr) {
        return WirehairV3_InvalidInput;
    }
    if (!enc->encoded_ready) return WirehairV3_NotReady;

    const uint32_t req_bytes = (packet_id + 1u == enc->K) ? enc->final_block_bytes : enc->block_bytes;
    if (packet_out != nullptr && ranges_overlap(packet_out, req_bytes, packet_bytes_out, sizeof(*packet_bytes_out))) {
        return WirehairV3_InvalidInput;
    }
    if (enc->borrowed_msg != nullptr) {
        const size_t msg_len = static_cast<size_t>(enc->desc.message_bytes);
        if (ranges_overlap(packet_bytes_out, sizeof(*packet_bytes_out), enc->borrowed_msg, msg_len)) {
            return WirehairV3_InvalidInput;
        }
        if (packet_out != nullptr && ranges_overlap(packet_out, req_bytes, enc->borrowed_msg, msg_len)) {
            return WirehairV3_InvalidInput;
        }
    }
    *packet_bytes_out = req_bytes;
    if (packet_out == nullptr || output_capacity < req_bytes) {
        return WirehairV3_BufferTooSmall;
    }

    if (packet_id < enc->K) {
        const uint8_t* src = (enc->owned_msg != nullptr) ? enc->owned_msg : enc->borrowed_msg;
        if (src != nullptr) {
            std::memcpy(packet_out, src + static_cast<size_t>(packet_id) * enc->block_bytes, req_bytes);
            return WirehairV3_Success;
        }
        // Detached R1/R2 encoder: regenerate systematic packet directly into `packet_out` (0 mutable scratch, TSan-clean!)
        return (enc->regime == WirehairV3Regime_R1_Flat)
            ? wh3_r1_encoder_emit_repair(enc, packet_id, static_cast<uint8_t*>(packet_out), req_bytes)
            : wh3_r2_encoder_emit_repair(enc, packet_id, static_cast<uint8_t*>(packet_out), req_bytes);
    }

    return wirehair_v3_encoder_emit_repair(encoder, packet_id, packet_out, output_capacity, packet_bytes_out);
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

    const uint32_t S = enc->block_bytes;
    if (repair_bytes_out != nullptr) {
        if (repair_out != nullptr && ranges_overlap(repair_out, S, repair_bytes_out, sizeof(*repair_bytes_out))) {
            return WirehairV3_InvalidInput;
        }
        if (enc->borrowed_msg != nullptr &&
            ranges_overlap(repair_bytes_out, sizeof(*repair_bytes_out), enc->borrowed_msg, static_cast<size_t>(enc->desc.message_bytes))) {
            return WirehairV3_InvalidInput;
        }
    }
    if (enc->borrowed_msg != nullptr && repair_out != nullptr &&
        ranges_overlap(repair_out, S, enc->borrowed_msg, static_cast<size_t>(enc->desc.message_bytes))) {
        return WirehairV3_InvalidInput;
    }
    if (repair_bytes_out != nullptr) {
        *repair_bytes_out = S;
    }
    if (repair_out == nullptr || output_capacity < S) return WirehairV3_BufferTooSmall;

    auto* out = static_cast<uint8_t*>(repair_out);
    if (enc->regime == WirehairV3Regime_R0_Cauchy) return wh3_r0_encoder_emit_repair(enc, repair_id, out);
    if (enc->regime == WirehairV3Regime_R1_Flat)   return wh3_r1_encoder_emit_repair(enc, repair_id, out, S);
    return wh3_r2_encoder_emit_repair(enc, repair_id, out, S);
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
    if (count_sz > (~size_t(0)) / sizeof(void*) || count_sz > (~size_t(0)) / sizeof(uint32_t)) {
        return WirehairV3_InvalidSize;
    }
    const size_t ids_bytes  = count_sz * sizeof(uint32_t);
    const size_t ptrs_bytes = count_sz * sizeof(void*);
    bool mono_inc = true;
    bool mono_dec = true;
    uintptr_t prev_addr = 0u;
    for (uint32_t i = 0; i < count; ++i) {
        if (repair_ids[i] < enc->K || repairs_out[i] == nullptr) return WirehairV3_InvalidInput;
        if (ranges_overlap(repairs_out[i], S, repair_ids, ids_bytes) ||
            ranges_overlap(repairs_out[i], S, repairs_out, ptrs_bytes)) {
            return WirehairV3_InvalidInput;
        }
        if (enc->borrowed_msg != nullptr &&
            ranges_overlap(repairs_out[i], S, enc->borrowed_msg, static_cast<size_t>(enc->desc.message_bytes))) {
            return WirehairV3_InvalidInput;
        }
        const uintptr_t cur_addr = reinterpret_cast<uintptr_t>(repairs_out[i]);
        if (i > 0u) {
            if (cur_addr < prev_addr + S) mono_inc = false;
            if (cur_addr + S > prev_addr) mono_dec = false;
            if (!mono_inc && !mono_dec) {
                for (uint32_t j = 0; j < i; ++j) {
                    if (ranges_overlap(repairs_out[i], S, repairs_out[j], S)) {
                        return WirehairV3_InvalidInput;
                    }
                }
            }
        }
        prev_addr = cur_addr;
    }

    if (enc->regime == WirehairV3Regime_R0_Cauchy) {
        return wh3_r0_encoder_emit_repair_batch(enc, repair_ids, repairs_out, count);
    }
    if (enc->regime == WirehairV3Regime_R1_Flat) {
        return wh3_r1_encoder_emit_repair_batch(enc, repair_ids, repairs_out, count);
    }
    return wh3_r2_encoder_emit_repair_batch(enc, repair_ids, repairs_out, count);
}

WirehairV3Result wirehair_v3_decoder_requirements(
    const WirehairV3Descriptor* desc,
    const WirehairV3DecoderOptions* options,
    WirehairV3Requirements* req_out)
{
    if (req_out == nullptr) return WirehairV3_InvalidInput;
    uint32_t K = 0u, fb = 0u;
    WirehairV3Result res = validate_descriptor_struct(desc, K, fb);
    if (res != WirehairV3_Success) return res;

    WirehairV3DecoderOptions norm{};
    res = validate_decoder_options(options, K, desc->block_bytes, norm);
    if (res != WirehairV3_Success) return res;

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
    req_out->regime            = wh3_select_regime(K);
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
    *decoder_out = nullptr;
    if (arena == nullptr) return WirehairV3_InvalidInput;
    if ((reinterpret_cast<uintptr_t>(arena) & (WIREHAIR_V3_ARENA_ALIGNMENT - 1u)) != 0u) {
        return WirehairV3_UnalignedArena;
    }

    WirehairV3Requirements req{};
    WirehairV3Result res = wirehair_v3_decoder_requirements(desc, options, &req);
    if (res != WirehairV3_Success) return res;
    if (arena_bytes < req.arena_bytes) return WirehairV3_BufferTooSmall;

    WirehairV3DecoderOptions norm{};
    validate_decoder_options(options, req.block_count, req.block_bytes, norm);
    if (norm.external_output_buf != nullptr &&
        ranges_overlap(arena, arena_bytes, norm.external_output_buf, static_cast<size_t>(norm.external_output_bytes))) {
        return WirehairV3_InvalidInput;
    }

    Wh3DecoderBase* dec = nullptr;
    size_t layout_bytes = 0u;
    if (!compute_decoder_arena_layout(req.block_count, req.block_bytes, norm, static_cast<uint8_t*>(arena), arena_bytes, &dec, layout_bytes) ||
        dec == nullptr || layout_bytes != req.arena_bytes) {
        return WirehairV3_BufferTooSmall;
    }

    dec->magic              = WH3_DECODER_MAGIC;
    dec->regime             = req.regime;
    dec->desc               = *desc;
    dec->K                  = req.block_count;
    dec->block_bytes        = req.block_bytes;
    dec->final_block_bytes  = req.final_block_bytes;
    dec->max_extra_repairs  = norm.max_extra_repairs;
    dec->exec               = norm.exec;
    dec->kernels            = &wh3_select_kernels(norm.isa_override);
    dec->displaced_count    = 0u;
    dec->committed_count    = 0u;
    dec->sys_received_count = 0u;
    dec->decoded_ready      = false;

    const uint32_t sys_words = (dec->K + 63u) / 64u;
    const uint32_t st_words  = (dec->pool_capacity + 31u) / 32u;
    std::memset(dec->sys_received_bits, 0, static_cast<size_t>(sys_words) * sizeof(uint64_t));
    std::memset(dec->slot_state_2b, 0, static_cast<size_t>(st_words) * sizeof(uint64_t));
    for (uint32_t e = 0u; e < dec->max_extra_repairs; ++e) {
        dec->extra_pkt_ids[e] = UINT32_MAX;
    }
    if (dec->small_pool) {
        std::memset(dec->hash_rx_pos16, 0xFF, static_cast<size_t>(dec->hash_cap) * sizeof(uint16_t));
    } else {
        std::memset(dec->hash_rx_pos32, 0xFF, static_cast<size_t>(dec->hash_cap) * sizeof(uint32_t));
    }

    // Initialize 1-bit free_slot_bits [0 .. pool_capacity - 1] = 1 (trailing bits >= pool_capacity masked to 0!):
    for (uint32_t w = 0u; w < dec->free_words; ++w) {
        dec->free_slot_bits[w] = ~0ULL;
    }
    const uint32_t rem_bits = dec->pool_capacity & 63u;
    if (rem_bits != 0u) {
        dec->free_slot_bits[dec->free_words - 1u] = (1ULL << rem_bits) - 1ULL;
    }
    dec->free_extra_hi = (dec->free_words > 0u) ? (dec->free_words - 1u) : 0u;
    dec->free_sys_hi   = (dec->K > 0u) ? ((dec->K - 1u) >> 6) : 0u;

    if (dec->regime == WirehairV3Regime_R1_Flat) {
        if (!wh3_sparse_decoder_post_init<uint16_t, false>(dec)) return WirehairV3_BufferTooSmall;
    } else if (dec->regime == WirehairV3Regime_R2_Ring) {
        if (!wh3_sparse_decoder_post_init<uint32_t, true>(dec)) return WirehairV3_BufferTooSmall;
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

    uint32_t chosen = UINT32_MAX;
    // 1. Pop free extra slots [pool_capacity - 1 .. K] first (identical priority to free_slot_stack!):
    if (dec->max_extra_repairs > 0u) {
        const uint32_t extra_lo_w    = dec->K >> 6;
        const uint64_t extra_lo_mask = ~0ULL << (dec->K & 63u);
        for (uint32_t w = dec->free_extra_hi; ; --w) {
            const uint64_t m = dec->free_slot_bits[w] & ((w == extra_lo_w) ? extra_lo_mask : ~0ULL);
            if (m != 0ULL) {
                dec->free_extra_hi = w;
                chosen = (w << 6) + wh3_msb64(m);
                break;
            }
            if (w <= extra_lo_w) {
                dec->free_extra_hi = extra_lo_w;
                break;
            }
        }
    }
    // 2. Pop free systematic slots [K - 1 .. 0] top-down (strictly forbidden once decoded_ready!):
    if (chosen == UINT32_MAX && !dec->decoded_ready && dec->K > 0u) {
        const uint32_t sys_hi_w    = (dec->K - 1u) >> 6;
        const uint64_t sys_hi_mask = ((dec->K & 63u) == 0u) ? ~0ULL : ((1ULL << (dec->K & 63u)) - 1ULL);
        for (uint32_t w = dec->free_sys_hi; ; --w) {
            const uint64_t m = dec->free_slot_bits[w] & ((w == sys_hi_w) ? sys_hi_mask : ~0ULL);
            if (m != 0ULL) {
                dec->free_sys_hi = w;
                chosen = (w << 6) + wh3_msb64(m);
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
    dec->set_slot_state(chosen, 1u); // reserved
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
    auto* dec = reinterpret_cast<Wh3DecoderBase*>(decoder);
    if (dec == nullptr || dec->magic != WH3_DECODER_MAGIC) return WirehairV3_InvalidInput;
    if (slot >= dec->pool_capacity || dec->get_slot_state(slot) != 1u) return WirehairV3_InvalidInput;

    uint8_t* slot_ptr = get_decoder_slot_ptr(dec, slot);
    const uint32_t expected_bytes = (packet_id + 1u == dec->K) ? dec->final_block_bytes : dec->block_bytes;

    auto release_or_settle_reserved_slot = [&](uint32_t rel_slot) noexcept {
        while (dec->displaced_count > 0u && rel_slot < dec->K &&
               ((dec->sys_received_bits[rel_slot >> 6] >> (rel_slot & 63u)) & 1ULL) != 0ULL) {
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

    // Post-decode immutability guard (P0-1 / P1-WH3-SLOT-01): check BEFORE length release so pre-reserved
    // systematic slots < K always restore solved output_blocks from their extra_blocks pigeonhole backup!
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
            } else {
                for (uint32_t e = 0u; e < dec->max_extra_repairs; ++e) {
                    if (dec->extra_pkt_ids[e] == packet_id && dec->get_slot_state(dec->K + e) == 2u) {
                        const uint8_t* prev_ptr = dec->extra_blocks + static_cast<size_t>(e) * dec->block_bytes;
                        match = (std::memcmp(slot_ptr, prev_ptr, expected_bytes) == 0);
                        break;
                    }
                }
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
        for (uint32_t e = 0u; e < dec->max_extra_repairs; ++e) {
            if (dec->extra_pkt_ids[e] == packet_id && dec->get_slot_state(dec->K + e) == 2u) {
                const uint8_t* prev_ptr = dec->extra_blocks + static_cast<size_t>(e) * dec->block_bytes;
                const bool match = (std::memcmp(slot_ptr, prev_ptr, expected_bytes) == 0);
                release_decoder_slot(dec, slot);
                return match ? WirehairV3_Success : WirehairV3_DuplicateConflict;
            }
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
           ((dec->sys_received_bits[slot >> 6] >> (slot & 63u)) & 1ULL) != 0ULL) {
        const uint32_t r0 = find_displaced_sys_rx_pos(dec, slot);
        if (r0 != UINT32_MAX) {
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
                if (dec->sys_received_count == dec->K && dec->displaced_count == 0u) {
                    finalize_post_decode_slots(dec);
                    return WirehairV3_Success;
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
    }

    if (packet_id < dec->K) {
        const bool already_rx = ((dec->sys_received_bits[packet_id >> 6] >> (packet_id & 63u)) & 1ULL) != 0ULL;
        if (already_rx) {
            const uint8_t* auth_ptr = get_authoritative_sys_ptr(dec, packet_id);
            const bool match = (std::memcmp(slot_ptr, auth_ptr, expected_bytes) == 0);
            release_decoder_slot(dec, slot);
            if (!match) return WirehairV3_DuplicateConflict;
            if (dec->sys_received_count == dec->K && dec->displaced_count == 0u) {
                finalize_post_decode_slots(dec);
                return WirehairV3_Success;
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
                // O(1) swap via `slot_rx_pos` for both parked repairs (`2u`) and displaced systematics (`3u`):
                const uint32_t parked_rx_pos = dec->get_slot_rx_pos(packet_id);
                swap_slot_bytes(home_ptr, slot_ptr, dec->block_bytes);
                dec->set_slot_state(slot, home_st);
                dec->set_slot_rx_pos(slot, parked_rx_pos);
                dec->set_rx_slot(parked_rx_pos, slot);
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
        }
        dec->set_slot_rx_pos(stored_slot, rx_pos);
        dec->sys_received_bits[packet_id >> 6] |= (1ULL << (packet_id & 63u));
        ++dec->sys_received_count;
        dec->rx_ids[rx_pos] = packet_id;
        dec->set_rx_slot(rx_pos, stored_slot);

        if (dec->sys_received_count == dec->K && dec->displaced_count == 0u) {
            finalize_post_decode_slots(dec);
            return WirehairV3_Success;
        }
        return WirehairV3_NeedMore;
    }

    uint32_t hidx = 0u, prev_rx_pos = UINT32_MAX;
    if (lookup_repair_hash(dec, packet_id, hidx, prev_rx_pos)) {
        const uint32_t prev_slot = dec->get_rx_slot(prev_rx_pos);
        const uint8_t* prev_ptr  = get_decoder_slot_ptr(dec, prev_slot);
        const bool match = (std::memcmp(slot_ptr, prev_ptr, expected_bytes) == 0);
        release_decoder_slot(dec, slot);
        if (!match) return WirehairV3_DuplicateConflict;
        if (dec->sys_received_count == dec->K && dec->displaced_count == 0u) {
            finalize_post_decode_slots(dec);
            return WirehairV3_Success;
        }
        return WirehairV3_NeedMore;
    }

    const uint32_t rx_pos = dec->committed_count++;
    dec->set_slot_state(slot, 2u);
    dec->set_slot_rx_pos(slot, rx_pos);
    dec->rx_ids[rx_pos] = packet_id;
    dec->set_rx_slot(rx_pos, slot);
    dec->set_hash_pos(hidx, rx_pos);

    return WirehairV3_NeedMore;
}

WirehairV3Result wirehair_v3_decoder_try_decode(WirehairV3Decoder* decoder) {
    auto* dec = reinterpret_cast<Wh3DecoderBase*>(decoder);
    if (dec == nullptr || dec->magic != WH3_DECODER_MAGIC) return WirehairV3_InvalidInput;
    if (dec->decoded_ready) return WirehairV3_Success;
    if (dec->committed_count < dec->K) return WirehairV3_NeedMore;

    const uint32_t S = dec->block_bytes;

    // Step A ([P0-WH3-DISPLACED-01]): Evacuate any displaced systematic block `pid < K` currently parked in a
    // missing systematic slot `dslot < K` (`dslot != pid`) into `[K, K + max_extra_repairs)` BEFORE `decoder_solve`
    // so reconstructing missing block `dslot` never overwrites `pid`'s payload!
    // Pigeonhole guarantee: `|S_disp| + |S_miss| = r_sys <= max_extra_repairs - r_ext`.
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
                if (chosen_e == UINT32_MAX) return WirehairV3_PoolFull;
                const uint32_t eslot = dec->K + chosen_e;
                uint8_t* eptr = dec->extra_blocks + static_cast<size_t>(chosen_e) * S;
                uint8_t* dptr = dec->output_blocks + static_cast<size_t>(dslot) * S;
                if (dec->get_slot_state(eslot) == 0u) {
                    std::memcpy(eptr, dptr, S);
                    dec->clear_slot_free_bit(eslot);
                    dec->set_slot_state(eslot, 3u);
                    dec->set_slot_rx_pos(eslot, r);
                    dec->set_rx_slot(r, eslot);
                    release_decoder_slot(dec, dslot);
                } else {
                    const uint32_t r_rep = dec->get_slot_rx_pos(eslot);
                    swap_slot_bytes(dptr, eptr, S);
                    dec->set_slot_state(dslot, 2u);
                    dec->set_slot_rx_pos(dslot, r_rep);
                    dec->set_rx_slot(r_rep, dslot);
                    dec->set_slot_state(eslot, 3u);
                    dec->set_slot_rx_pos(eslot, r);
                    dec->set_rx_slot(r, eslot);
                }
            }
        }
    }

    // Step B ([P1-WH3-RESERVED-CLOBBER-01] / D-P1-2): Swap-preserve uncommitted caller bytes `U_s` in any
    // pre-reserved missing systematic slot `s < K` (`state(s) == 1u && sys_received_bits[s] == 0`) across
    // `decoder_solve` using `dec->extra_pkt_ids[0..E-1]` (+0 B arena, +0 B stack!).
    for (uint32_t e = 0u; e < dec->max_extra_repairs; ++e) {
        dec->extra_pkt_ids[e] = UINT32_MAX;
    }
    bool any_miss_reserved = false;
    if (dec->sys_received_count < dec->K) {
        for (uint32_t s = 0u; s < dec->K; ++s) {
            if (dec->get_slot_state(s) == 1u &&
                ((dec->sys_received_bits[s >> 6] >> (s & 63u)) & 1ULL) == 0ULL) {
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
                if (chosen_e == UINT32_MAX) return WirehairV3_PoolFull;
                dec->extra_pkt_ids[chosen_e] = s;
                any_miss_reserved = true;
                swap_slot_bytes(dec->output_blocks + static_cast<size_t>(s) * S,
                                dec->extra_blocks + static_cast<size_t>(chosen_e) * S,
                                S);
                if (dec->get_slot_state(dec->K + chosen_e) == 2u) {
                    const uint32_t r_rep = dec->get_slot_rx_pos(dec->K + chosen_e);
                    dec->set_rx_slot(r_rep, s);
                }
            }
        }

        WirehairV3Result res = WirehairV3_Success;
        if (dec->regime == WirehairV3Regime_R0_Cauchy)      res = wh3_r0_decoder_solve(dec);
        else if (dec->regime == WirehairV3Regime_R1_Flat)   res = wh3_r1_decoder_solve(dec);
        else                                                res = wh3_r2_decoder_solve(dec);
        if (res != WirehairV3_Success) {
            if (any_miss_reserved) {
                for (uint32_t e = 0u; e < dec->max_extra_repairs; ++e) {
                    const uint32_t s = dec->extra_pkt_ids[e];
                    if (s < dec->K) {
                        swap_slot_bytes(dec->output_blocks + static_cast<size_t>(s) * S,
                                        dec->extra_blocks + static_cast<size_t>(e) * S,
                                        S);
                        if (dec->get_slot_state(dec->K + e) == 2u) {
                            const uint32_t r_rep = dec->get_slot_rx_pos(dec->K + e);
                            dec->set_rx_slot(r_rep, dec->K + e);
                        }
                        dec->extra_pkt_ids[e] = UINT32_MAX;
                    }
                }
            }
            return res;
        }

        if (any_miss_reserved) {
            for (uint32_t e = 0u; e < dec->max_extra_repairs; ++e) {
                const uint32_t s = dec->extra_pkt_ids[e];
                if (s < dec->K) {
                    swap_slot_bytes(dec->output_blocks + static_cast<size_t>(s) * S,
                                    dec->extra_blocks + static_cast<size_t>(e) * S,
                                    S);
                    dec->clear_slot_free_bit(dec->K + e);
                    dec->set_slot_state(dec->K + e, 2u);
                }
            }
        }
    }

    // Step C: Settle remaining displaced systematic packets (sitting at `dslot >= K` after Step A).
    // For `get_slot_state(pid) == 1u`, keep `output_blocks[pid]` (`U_pid`) untouched and retain `dslot` as backup!
    if (dec->displaced_count > 0u) {
        for (uint32_t r = 0u; r < dec->committed_count && dec->displaced_count > 0u; ++r) {
            const uint32_t pid   = dec->rx_ids[r];
            const uint32_t dslot = dec->get_rx_slot(r);
            if (pid < dec->K && dslot != pid) {
                if (dec->get_slot_state(pid) == 1u) {
                    dec->clear_slot_free_bit(dslot);
                    dec->set_slot_state(dslot, 2u);
                    dec->extra_pkt_ids[dslot - dec->K] = pid;
                    dec->set_rx_slot(r, pid);
                    --dec->displaced_count;
                } else {
                    uint8_t* home_ptr = dec->output_blocks + static_cast<size_t>(pid) * S;
                    uint8_t* dptr     = get_decoder_slot_ptr(dec, dslot);
                    std::memcpy(home_ptr, dptr, S);
                    dec->clear_slot_free_bit(pid);
                    dec->set_slot_state(pid, 2u);
                    dec->set_rx_slot(r, pid);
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
        for (uint32_t e = 0u; e < dec->max_extra_repairs; ++e) {
            if (dec->extra_pkt_ids[e] == packet_id && dec->get_slot_state(dec->K + e) == 2u) {
                const uint8_t* prev_ptr = dec->extra_blocks + static_cast<size_t>(e) * dec->block_bytes;
                return (std::memcmp(packet_data, prev_ptr, expected_bytes) == 0)
                    ? WirehairV3_Success
                    : WirehairV3_DuplicateConflict;
            }
        }
        return WirehairV3_Success;
    }

    if (packet_id < dec->K) {
        if (((dec->sys_received_bits[packet_id >> 6] >> (packet_id & 63u)) & 1ULL) != 0ULL) {
            const uint8_t* auth_ptr = get_authoritative_sys_ptr(dec, packet_id);
            return (std::memcmp(packet_data, auth_ptr, expected_bytes) == 0)
                ? WirehairV3_NeedMore
                : WirehairV3_DuplicateConflict;
        }
        if (dec->get_slot_state(packet_id) == 0u) {
            dec->clear_slot_free_bit(packet_id);
            dec->set_slot_state(packet_id, 1u);
            uint8_t* dst = dec->output_blocks + static_cast<size_t>(packet_id) * dec->block_bytes;
            std::memcpy(dst, packet_data, expected_bytes);
            const WirehairV3Result cres = wirehair_v3_decoder_commit_slot(decoder, packet_id, packet_id, data_bytes);
            if (cres != WirehairV3_NeedMore) return cres;
            if (dec->committed_count >= dec->K) return wirehair_v3_decoder_try_decode(decoder);
            return WirehairV3_NeedMore;
        }
    } else {
        uint32_t hidx = 0u, prev_pos = UINT32_MAX;
        if (lookup_repair_hash(dec, packet_id, hidx, prev_pos)) {
            const uint8_t* prev_ptr = get_decoder_slot_ptr(dec, dec->get_rx_slot(prev_pos));
            return (std::memcmp(packet_data, prev_ptr, expected_bytes) == 0)
                ? WirehairV3_NeedMore
                : WirehairV3_DuplicateConflict;
        }
    }

    uint32_t slot = 0u, cap = 0u;
    void* buf = nullptr;
    WirehairV3Result res = wirehair_v3_decoder_reserve_slot(decoder, &slot, &buf, &cap);
    if (res != WirehairV3_Success) return res;
    std::memcpy(buf, packet_data, data_bytes);

    res = wirehair_v3_decoder_commit_slot(decoder, slot, packet_id, data_bytes);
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
    if (!dec->decoded_ready) return WirehairV3_NeedMore;

    const uint64_t req = dec->desc.message_bytes;
    const size_t full_storage_bytes = static_cast<size_t>(dec->K) * dec->block_bytes;
    if (bytes_out != nullptr) {
        if (message_out != nullptr && ranges_overlap(message_out, static_cast<size_t>(req), bytes_out, sizeof(*bytes_out))) {
            return WirehairV3_InvalidInput;
        }
        if (ranges_overlap(bytes_out, sizeof(*bytes_out), dec->output_blocks, full_storage_bytes)) {
            return WirehairV3_InvalidInput;
        }
    }
    if (message_out != nullptr && message_out != dec->output_blocks &&
        ranges_overlap(message_out, static_cast<size_t>(req), dec->output_blocks, full_storage_bytes)) {
        return WirehairV3_InvalidInput;
    }
    if (bytes_out != nullptr) {
        *bytes_out = req;
    }
    if (message_out == nullptr || output_capacity < req) return WirehairV3_BufferTooSmall;
    if (message_out != dec->output_blocks) {
        std::memcpy(message_out, dec->output_blocks, static_cast<size_t>(req));
    }
    auto* dst_u8 = static_cast<uint8_t*>(message_out);
    for (uint32_t e = 0u; e < dec->max_extra_repairs; ++e) {
        const uint32_t s = dec->extra_pkt_ids[e];
        if (s < dec->K && dec->get_slot_state(s) == 1u && dec->get_slot_state(dec->K + e) == 2u) {
            const uint32_t blk_len = (s + 1u == dec->K) ? dec->final_block_bytes : dec->block_bytes;
            std::memcpy(dst_u8 + static_cast<size_t>(s) * dec->block_bytes,
                        dec->extra_blocks + static_cast<size_t>(e) * dec->block_bytes,
                        blk_len);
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
    if (!dec->decoded_ready) return WirehairV3_NeedMore;
    if (block_id >= dec->K) return WirehairV3_InvalidInput;

    const uint32_t req = (block_id + 1u == dec->K) ? dec->final_block_bytes : dec->block_bytes;
    const size_t full_storage_bytes = static_cast<size_t>(dec->K) * dec->block_bytes;
    const uint8_t* home_src = dec->output_blocks + static_cast<size_t>(block_id) * dec->block_bytes;
    if (bytes_out != nullptr) {
        if (block_out != nullptr && ranges_overlap(block_out, req, bytes_out, sizeof(*bytes_out))) {
            return WirehairV3_InvalidInput;
        }
        if (ranges_overlap(bytes_out, sizeof(*bytes_out), dec->output_blocks, full_storage_bytes)) {
            return WirehairV3_InvalidInput;
        }
    }
    if (block_out != nullptr && block_out != home_src &&
        ranges_overlap(block_out, req, dec->output_blocks, full_storage_bytes)) {
        return WirehairV3_InvalidInput;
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

} // extern "C"
