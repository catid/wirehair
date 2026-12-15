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
    dec->slot_state[slot] = 0u;
    dec->free_slot_stack[dec->free_top++] = slot;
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
        if (dec->rx_ids[r] == sys_id && dec->rx_slots[r] != sys_id) {
            return r;
        }
    }
    return UINT32_MAX;
}

inline const uint8_t* get_authoritative_sys_ptr(const Wh3DecoderBase* dec, uint32_t sys_id) noexcept {
    if (dec->decoded_ready || dec->displaced_count == 0u || dec->slot_state[sys_id] == 2u) {
        return dec->output_blocks + static_cast<size_t>(sys_id) * dec->block_bytes;
    }
    const uint32_t r = find_displaced_sys_rx_pos(dec, sys_id);
    if (r != UINT32_MAX) {
        return get_decoder_slot_ptr(dec, dec->rx_slots[r]);
    }
    return dec->output_blocks + static_cast<size_t>(sys_id) * dec->block_bytes;
}

// Look up repair_id (>= K) in open-addressing hash_rx_pos table (UINT32_MAX = empty; supports 0xFFFFFFFFu!)
inline bool lookup_repair_hash(
    const Wh3DecoderBase* dec,
    uint32_t repair_id,
    uint32_t& out_hidx,
    uint32_t& out_rx_pos) noexcept
{
    const uint32_t hmask = dec->hash_cap - 1u;
    uint32_t hidx = static_cast<uint32_t>((static_cast<uint64_t>(repair_id) * 0x9E3779B97F4A7C15ULL) >> 32) & hmask;
    for (;;) {
        const uint32_t pos = dec->hash_rx_pos[hidx];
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
        hidx = (hidx + 1u) & hmask;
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
        desc->message_bytes == 0ULL) {
        return WirehairV3_InvalidSize;
    }

    const uint64_t bb  = desc->block_bytes;
    const uint64_t q   = desc->message_bytes / bb;
    const uint64_t rem = desc->message_bytes % bb;
    const uint64_t k64 = q + ((rem != 0ULL) ? 1ULL : 0ULL);
    if (k64 < WIREHAIR_V3_MIN_BLOCKS || k64 > WIREHAIR_V3_MAX_BLOCKS) {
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
    if (options->isa_override < WirehairV3Isa_Auto || options->isa_override > WirehairV3Isa_NEON) {
        return WirehairV3_InvalidInput;
    }
    if (options->max_extra_repairs > 1024u) return WirehairV3_InvalidSize;
    if (options->external_output_buf != nullptr) {
        const uint64_t min_ext = static_cast<uint64_t>(K) * static_cast<uint64_t>(block_bytes);
        if (options->external_output_bytes < min_ext) return WirehairV3_BufferTooSmall;
    } else if (options->external_output_bytes != 0ULL) {
        return WirehairV3_InvalidInput;
    }
    norm_out = *options;
    if (norm_out.max_extra_repairs == 0u) norm_out.max_extra_repairs = 16u;
    return WirehairV3_Success;
}

// Single shared alignment-exact encoder layout calculator (`arena == nullptr` == `arena != nullptr` to the byte!)
bool compute_encoder_arena_layout(
    uint32_t K,
    uint32_t S,
    const WirehairV3EncoderOptions& opts,
    Wh3Arena* arena,
    Wh3EncoderBase** enc_out,
    size_t& total_bytes) noexcept
{
    total_bytes = 0u;
    const WirehairV3Regime reg = wh3_select_regime(K);
    const uint32_t mw = (opts.exec.parallel_for != nullptr && opts.exec.max_workers > 1u)
        ? opts.exec.max_workers
        : 1u;

    Wh3EncoderBase* enc = nullptr;
    if (!Wh3Arena::add_bytes_checked(total_bytes, 1u, sizeof(Wh3EncoderBase))) return false;
    if (arena != nullptr) {
        enc = arena->alloc_array<Wh3EncoderBase>(1u);
        if (!enc) return false;
    }

    const bool need_owned_copy =
        (opts.source_policy == WirehairV3Source_OwnedCopy) ||
        (opts.source_policy == WirehairV3Source_PreparedFast && reg == WirehairV3Regime_R0_Cauchy);

    if (need_owned_copy) {
        if (!Wh3Arena::add_bytes_checked(total_bytes, K, S)) return false;
        if (arena != nullptr) {
            enc->owned_msg = arena->alloc_array<uint8_t>(static_cast<size_t>(K) * S);
            if (!enc->owned_msg) return false;
        }
    } else if (arena != nullptr) {
        enc->owned_msg = nullptr;
    }

    if (reg == WirehairV3Regime_R0_Cauchy) {
        if (!wh3_r0_encoder_layout(K, S, arena, enc, total_bytes)) return false;
    } else if (reg == WirehairV3Regime_R1_Flat) {
        if (!wh3_r1_encoder_layout(K, S, mw, arena, enc, total_bytes)) return false;
    } else {
        if (!wh3_r2_encoder_layout(K, S, mw, arena, enc, total_bytes)) return false;
    }

    total_bytes = Wh3Arena::align_up(total_bytes, WIREHAIR_V3_ARENA_ALIGNMENT);
    if (enc_out != nullptr) *enc_out = enc;
    return true;
}

// Single shared alignment-exact decoder layout calculator (`arena == nullptr` == `arena != nullptr` to the byte!)
bool compute_decoder_arena_layout(
    uint32_t K,
    uint32_t S,
    const WirehairV3DecoderOptions& opts,
    Wh3Arena* arena,
    Wh3DecoderBase** dec_out,
    size_t& total_bytes) noexcept
{
    total_bytes = 0u;
    const uint32_t extra     = opts.max_extra_repairs;
    const uint32_t pool_cap  = K + extra;
    const uint32_t sys_words = (K + 63u) / 64u;
    const uint32_t hash_cap  = wh3_bit_ceil32(pool_cap + (pool_cap >> 1));

    Wh3DecoderBase* dec = nullptr;
    if (!Wh3Arena::add_bytes_checked(total_bytes, 1u, sizeof(Wh3DecoderBase))) return false;
    if (arena != nullptr) {
        dec = arena->alloc_array<Wh3DecoderBase>(1u);
        if (!dec) return false;
    }

    auto take = [&](auto** ptr_out, size_t count) -> bool {
        using ElemT = std::remove_pointer_t<std::remove_pointer_t<decltype(ptr_out)>>;
        if (!Wh3Arena::add_bytes_checked(total_bytes, count, sizeof(ElemT))) return false;
        if (arena != nullptr) {
            *ptr_out = arena->alloc_array<ElemT>(count);
            if (count > 0u && *ptr_out == nullptr) return false;
        }
        return true;
    };

    uint8_t*  du8  = nullptr;
    uint32_t* du32 = nullptr;
    uint64_t* du64 = nullptr;

    if (opts.external_output_buf == nullptr) {
        if (!take(dec ? &dec->output_blocks : &du8, static_cast<size_t>(K) * S)) return false;
    }
    if (!take(dec ? &dec->extra_blocks : &du8, static_cast<size_t>(extra) * S)) return false;
    if (!take(dec ? &dec->sys_received_bits : &du64, sys_words)) return false;
    if (!take(dec ? &dec->free_slot_stack : &du32, pool_cap)) return false;
    if (!take(dec ? &dec->slot_state : &du8, pool_cap)) return false;
    if (!take(dec ? &dec->slot_pkt_id : &du32, pool_cap)) return false;
    if (!take(dec ? &dec->hash_rx_pos : &du32, hash_cap)) return false;
    if (!take(dec ? &dec->rx_ids : &du32, pool_cap)) return false;
    if (!take(dec ? &dec->rx_slots : &du32, pool_cap)) return false;

    const uint32_t mw = (opts.exec.parallel_for != nullptr && opts.exec.max_workers > 1u)
        ? opts.exec.max_workers
        : 1u;
    const WirehairV3Regime reg = wh3_select_regime(K);
    if (reg == WirehairV3Regime_R0_Cauchy) {
        if (!wh3_r0_decoder_layout(K, S, extra, mw, arena, dec, total_bytes)) return false;
    } else if (reg == WirehairV3Regime_R1_Flat) {
        if (!wh3_r1_decoder_layout(K, S, extra, mw, arena, dec, total_bytes)) return false;
    } else {
        if (!wh3_r2_decoder_layout(K, S, extra, mw, arena, dec, total_bytes)) return false;
    }

    total_bytes = Wh3Arena::align_up(total_bytes, WIREHAIR_V3_ARENA_ALIGNMENT);
    if (dec != nullptr) {
        if (opts.external_output_buf != nullptr) {
            dec->output_blocks        = static_cast<uint8_t*>(opts.external_output_buf);
            dec->uses_external_output = true;
        } else {
            dec->uses_external_output = false;
        }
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
    if (!compute_encoder_arena_layout(K, desc->block_bytes, norm, nullptr, nullptr, total)) {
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

    Wh3Arena bump{static_cast<uint8_t*>(arena), arena_bytes, 0u};
    Wh3EncoderBase* enc = nullptr;
    size_t layout_bytes = 0u;
    // Pre-populate scalar header fields via temporary local before regime init needs K / block_bytes / desc / exec!
    // Wait: compute_encoder_arena_layout allocates `enc` first and then calls `wh3_r*_encoder_layout`!
    // Let's initialize `enc` fields cleanly inside `wh3_r*_encoder_layout` by passing `(K, S, mw)` AND setting `enc` fields right after layout!
    if (!compute_encoder_arena_layout(req.block_count, req.block_bytes, norm, &bump, &enc, layout_bytes) || enc == nullptr) {
        return WirehairV3_BufferTooSmall;
    }
    if (Wh3Arena::align_up(bump.used, WIREHAIR_V3_ARENA_ALIGNMENT) > req.arena_bytes) {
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
    if (enc->regime != WirehairV3Regime_R0_Cauchy && enc->encoded_ready) {
        enc->borrowed_msg = nullptr;
        return WirehairV3_Success;
    }
    return WirehairV3_InvalidInput;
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
    if (enc->borrowed_msg != nullptr && packet_out != nullptr &&
        ranges_overlap(packet_out, req_bytes, enc->borrowed_msg, static_cast<size_t>(enc->desc.message_bytes))) {
        return WirehairV3_InvalidInput;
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
        *repair_bytes_out = S;
    }
    if (repair_out == nullptr || output_capacity < S) return WirehairV3_BufferTooSmall;
    if (enc->borrowed_msg != nullptr &&
        ranges_overlap(repair_out, S, enc->borrowed_msg, static_cast<size_t>(enc->desc.message_bytes))) {
        return WirehairV3_InvalidInput;
    }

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

    const size_t ids_bytes  = static_cast<size_t>(count) * sizeof(uint32_t);
    const size_t ptrs_bytes = static_cast<size_t>(count) * sizeof(void*);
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

    for (uint32_t i = 0; i < count; ++i) {
        const WirehairV3Result r = wirehair_v3_encoder_emit_repair(
            encoder, repair_ids[i], repairs_out[i], each_output_capacity, nullptr);
        if (r != WirehairV3_Success) return r;
    }
    return WirehairV3_Success;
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
    if (!compute_decoder_arena_layout(K, desc->block_bytes, norm, nullptr, nullptr, total)) {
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

    Wh3Arena bump{static_cast<uint8_t*>(arena), arena_bytes, 0u};
    Wh3DecoderBase* dec = nullptr;
    size_t layout_bytes = 0u;
    if (!compute_decoder_arena_layout(req.block_count, req.block_bytes, norm, &bump, &dec, layout_bytes) || dec == nullptr) {
        return WirehairV3_BufferTooSmall;
    }
    if (Wh3Arena::align_up(bump.used, WIREHAIR_V3_ARENA_ALIGNMENT) > req.arena_bytes) {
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
    std::memset(dec->sys_received_bits, 0, static_cast<size_t>(sys_words) * sizeof(uint64_t));
    std::memset(dec->slot_state, 0, dec->pool_capacity);
    std::memset(dec->hash_rx_pos, 0xFF, static_cast<size_t>(dec->hash_cap) * sizeof(uint32_t));

    // Populate unified free_slot_stack [0 .. pool_capacity - 1]:
    // Systematic slots [K - 1 .. 0] at bottom, extra slots [pool_capacity - 1 .. K] on top so reserve_slot pops extra_blocks first!
    uint32_t top = 0u;
    for (uint32_t i = dec->K; i > 0u; --i) {
        dec->free_slot_stack[top++] = i - 1u;
    }
    for (uint32_t e = dec->max_extra_repairs; e > 0u; --e) {
        dec->free_slot_stack[top++] = dec->K + (e - 1u);
    }
    dec->free_top = top;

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
    while (dec->free_top > 0u) {
        const uint32_t cand = dec->free_slot_stack[--dec->free_top];
        if (dec->slot_state[cand] == 0u) {
            chosen = cand;
            break;
        }
    }
    if (chosen == UINT32_MAX) return WirehairV3_PoolFull;

    dec->slot_state[chosen] = 1u; // reserved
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
    if (slot >= dec->pool_capacity || dec->slot_state[slot] != 1u) return WirehairV3_InvalidInput;

    uint8_t* slot_ptr = get_decoder_slot_ptr(dec, slot);
    const uint32_t expected_bytes = (packet_id + 1u == dec->K) ? dec->final_block_bytes : dec->block_bytes;

    // If `slot < K` had an earlier displaced systematic packet waiting to reclaim home `slot`,
    // and this commit fails size check, settle that displaced packet into home `slot` and release `dslot`!
    auto release_or_settle_reserved_slot = [&](uint32_t rel_slot) noexcept {
        if (dec->displaced_count > 0u && rel_slot < dec->K &&
            ((dec->sys_received_bits[rel_slot >> 6] >> (rel_slot & 63u)) & 1ULL) != 0ULL) {
            const uint32_t r0 = find_displaced_sys_rx_pos(dec, rel_slot);
            if (r0 != UINT32_MAX) {
                const uint32_t dslot = dec->rx_slots[r0];
                std::memcpy(get_decoder_slot_ptr(dec, rel_slot), get_decoder_slot_ptr(dec, dslot), dec->block_bytes);
                dec->slot_state[rel_slot]  = 2u;
                dec->slot_pkt_id[rel_slot] = rel_slot;
                dec->rx_slots[r0]          = rel_slot;
                --dec->displaced_count;
                release_decoder_slot(dec, dslot);
                return;
            }
        }
        release_decoder_slot(dec, rel_slot);
    };

    if (data_bytes != expected_bytes) {
        release_or_settle_reserved_slot(slot);
        return WirehairV3_InvalidSize;
    }

    // Post-decode immutability guard (P0-4): never mutate output_blocks or committed_count after decoded_ready!
    if (dec->decoded_ready) {
        if (slot < dec->K) {
            // `output_blocks[slot]` already holds canonical decoded block `slot`; never overwrite or recycle over it!
            dec->slot_state[slot]  = 2u;
            dec->slot_pkt_id[slot] = slot;
            return WirehairV3_Success;
        }
        if (packet_id < dec->K) {
            const uint8_t* home_ptr = dec->output_blocks + static_cast<size_t>(packet_id) * dec->block_bytes;
            const bool match = (std::memcmp(slot_ptr, home_ptr, expected_bytes) == 0);
            release_decoder_slot(dec, slot);
            return match ? WirehairV3_Success : WirehairV3_DuplicateConflict;
        } else {
            uint32_t hidx = 0u, prev_pos = UINT32_MAX;
            if (lookup_repair_hash(dec, packet_id, hidx, prev_pos)) {
                const uint32_t prev_slot = dec->rx_slots[prev_pos];
                if (prev_slot >= dec->K) {
                    const uint8_t* prev_ptr = get_decoder_slot_ptr(dec, prev_slot);
                    const bool match = (std::memcmp(slot_ptr, prev_ptr, expected_bytes) == 0);
                    release_decoder_slot(dec, slot);
                    return match ? WirehairV3_Success : WirehairV3_DuplicateConflict;
                }
            }
            release_decoder_slot(dec, slot);
            return WirehairV3_Success;
        }
    }

    // Zero-pad partial final systematic block [final_block_bytes .. block_bytes)
    if (packet_id + 1u == dec->K && expected_bytes < dec->block_bytes) {
        std::memset(slot_ptr + expected_bytes, 0, dec->block_bytes - expected_bytes);
    }

    // If `slot < K` has an earlier displaced systematic packet waiting for home `slot`, follow the chain & swap home first!
    while (dec->displaced_count > 0u && slot < dec->K &&
           ((dec->sys_received_bits[slot >> 6] >> (slot & 63u)) & 1ULL) != 0ULL) {
        const uint32_t r0 = find_displaced_sys_rx_pos(dec, slot);
        if (r0 != UINT32_MAX) {
            const uint32_t dslot = dec->rx_slots[r0];
            uint8_t* dptr = get_decoder_slot_ptr(dec, dslot);
            if (packet_id == slot) {
                const bool match = (std::memcmp(slot_ptr, dptr, expected_bytes) == 0);
                if (!match) {
                    std::memcpy(slot_ptr, dptr, dec->block_bytes);
                }
                dec->slot_state[slot]  = 2u;
                dec->slot_pkt_id[slot] = slot;
                dec->rx_slots[r0]      = slot;
                --dec->displaced_count;
                release_decoder_slot(dec, dslot);
                return match ? WirehairV3_NeedMore : WirehairV3_DuplicateConflict;
            }
            swap_slot_bytes(slot_ptr, dptr, dec->block_bytes);
            dec->slot_state[slot]  = 2u;
            dec->slot_pkt_id[slot] = slot;
            dec->rx_slots[r0]      = slot;
            --dec->displaced_count;
            dec->slot_state[dslot] = 1u;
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
            return match ? WirehairV3_NeedMore : WirehairV3_DuplicateConflict;
        }

        uint32_t stored_slot = packet_id;
        if (slot != packet_id) {
            uint8_t* home_ptr = dec->output_blocks + static_cast<size_t>(packet_id) * dec->block_bytes;
            if (dec->slot_state[packet_id] == 0u) {
                std::memcpy(home_ptr, slot_ptr, dec->block_bytes);
                release_decoder_slot(dec, slot);
                stored_slot = packet_id;
            } else if (dec->slot_state[packet_id] == 2u) {
                // A repair packet is parked in `packet_id`! Swap it into `slot` so `packet_id` sits at home!
                const uint32_t parked_rep_id = dec->slot_pkt_id[packet_id];
                swap_slot_bytes(home_ptr, slot_ptr, dec->block_bytes);
                dec->slot_state[slot]  = 2u;
                dec->slot_pkt_id[slot] = parked_rep_id;
                uint32_t hidx = 0u, rx_pos = UINT32_MAX;
                if (lookup_repair_hash(dec, parked_rep_id, hidx, rx_pos)) {
                    dec->rx_slots[rx_pos] = slot;
                }
                stored_slot = packet_id;
            } else {
                // `slot_state[packet_id] == 1u` (reserved by another in-flight recvmmsg/io_uring slot)!
                // Stage as displaced systematic (`slot_state = 3u`) until `packet_id` commits/releases or decode runs!
                stored_slot = slot;
                dec->slot_state[slot]  = 3u;
                dec->slot_pkt_id[slot] = packet_id;
                ++dec->displaced_count;
            }
        }

        if (stored_slot == packet_id) {
            dec->slot_state[packet_id]  = 2u;
            dec->slot_pkt_id[packet_id] = packet_id;
        }
        dec->sys_received_bits[packet_id >> 6] |= (1ULL << (packet_id & 63u));
        ++dec->sys_received_count;

        const uint32_t rx_pos = dec->committed_count++;
        dec->rx_ids[rx_pos]   = packet_id;
        dec->rx_slots[rx_pos] = stored_slot;

        if (dec->sys_received_count == dec->K && dec->displaced_count == 0u) {
            dec->decoded_ready = true;
            return WirehairV3_Success;
        }
        return WirehairV3_NeedMore;
    }

    // Repair packet (`packet_id >= K`, including `0xFFFFFFFFu`!): lazy exact memcmp on duplicate ID hits!
    uint32_t hidx = 0u, prev_rx_pos = UINT32_MAX;
    if (lookup_repair_hash(dec, packet_id, hidx, prev_rx_pos)) {
        const uint32_t prev_slot = dec->rx_slots[prev_rx_pos];
        const uint8_t* prev_ptr  = get_decoder_slot_ptr(dec, prev_slot);
        const bool match = (std::memcmp(slot_ptr, prev_ptr, expected_bytes) == 0);
        release_decoder_slot(dec, slot);
        return match ? WirehairV3_NeedMore : WirehairV3_DuplicateConflict;
    }

    const uint32_t rx_pos  = dec->committed_count++;
    dec->slot_state[slot]  = 2u;
    dec->slot_pkt_id[slot] = packet_id;
    dec->rx_ids[rx_pos]    = packet_id;
    dec->rx_slots[rx_pos]  = slot;
    dec->hash_rx_pos[hidx] = rx_pos;

    return WirehairV3_NeedMore;
}

WirehairV3Result wirehair_v3_decoder_try_decode(WirehairV3Decoder* decoder) {
    auto* dec = reinterpret_cast<Wh3DecoderBase*>(decoder);
    if (dec == nullptr || dec->magic != WH3_DECODER_MAGIC) return WirehairV3_InvalidInput;
    if (dec->decoded_ready) return WirehairV3_Success;
    if (dec->committed_count < dec->K) return WirehairV3_NeedMore;

    WirehairV3Result res = WirehairV3_Success;
    if (dec->sys_received_count < dec->K) {
        if (dec->regime == WirehairV3Regime_R0_Cauchy)      res = wh3_r0_decoder_solve(dec);
        else if (dec->regime == WirehairV3Regime_R1_Flat)   res = wh3_r1_decoder_solve(dec);
        else                                                res = wh3_r2_decoder_solve(dec);
        if (res != WirehairV3_Success) return res;
    }

    // Settle any displaced systematic packets (`slot_state == 3u`) into canonical home `output_blocks[pid]`
    // ONLY AFTER decode succeeds (so a singular `NeedMore` never disturbs in-flight `slot_state == 1u` reservations!)
    if (dec->displaced_count > 0u) {
        for (uint32_t r = 0u; r < dec->committed_count && dec->displaced_count > 0u; ++r) {
            const uint32_t pid   = dec->rx_ids[r];
            const uint32_t dslot = dec->rx_slots[r];
            if (pid < dec->K && dslot != pid) {
                uint8_t* home_ptr = dec->output_blocks + static_cast<size_t>(pid) * dec->block_bytes;
                uint8_t* dptr     = get_decoder_slot_ptr(dec, dslot);
                std::memcpy(home_ptr, dptr, dec->block_bytes);
                if (dec->slot_state[pid] != 1u) {
                    dec->slot_state[pid]  = 2u;
                    dec->slot_pkt_id[pid] = pid;
                }
                dec->rx_slots[r] = pid;
                --dec->displaced_count;
                release_decoder_slot(dec, dslot);
            }
        }
    }

    dec->decoded_ready = true;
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

    // 1. Post-decode immutability fastpath (works even when 0 free slots remain!)
    if (dec->decoded_ready) {
        if (packet_id < dec->K) {
            const uint8_t* home_ptr = dec->output_blocks + static_cast<size_t>(packet_id) * dec->block_bytes;
            return (std::memcmp(packet_data, home_ptr, expected_bytes) == 0)
                ? WirehairV3_Success
                : WirehairV3_DuplicateConflict;
        }
        uint32_t hidx = 0u, prev_pos = UINT32_MAX;
        if (lookup_repair_hash(dec, packet_id, hidx, prev_pos)) {
            const uint32_t prev_slot = dec->rx_slots[prev_pos];
            if (prev_slot >= dec->K) {
                const uint8_t* prev_ptr = get_decoder_slot_ptr(dec, prev_slot);
                return (std::memcmp(packet_data, prev_ptr, expected_bytes) == 0)
                    ? WirehairV3_Success
                    : WirehairV3_DuplicateConflict;
            }
        }
        return WirehairV3_Success;
    }

    // 2. Pre-check BOTH systematic (< K) AND repair (>= K) duplicates BEFORE reserve_slot!
    //    Eliminates permanent WirehairV3_PoolFull deadlock on duplicate UDP repair arrivals!
    if (packet_id < dec->K) {
        if (((dec->sys_received_bits[packet_id >> 6] >> (packet_id & 63u)) & 1ULL) != 0ULL) {
            const uint8_t* auth_ptr = get_authoritative_sys_ptr(dec, packet_id);
            return (std::memcmp(packet_data, auth_ptr, expected_bytes) == 0)
                ? WirehairV3_NeedMore
                : WirehairV3_DuplicateConflict;
        }
        // Direct zero-bounce fastpath when systematic packet's home slot is currently free!
        if (dec->slot_state[packet_id] == 0u) {
            dec->slot_state[packet_id] = 1u;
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
            const uint8_t* prev_ptr = get_decoder_slot_ptr(dec, dec->rx_slots[prev_pos]);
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
    if (bytes_out != nullptr) {
        if (message_out != nullptr && ranges_overlap(message_out, static_cast<size_t>(req), bytes_out, sizeof(*bytes_out))) {
            return WirehairV3_InvalidInput;
        }
        *bytes_out = req;
    }
    if (message_out == nullptr || output_capacity < req) return WirehairV3_BufferTooSmall;
    if (message_out != dec->output_blocks) {
        if (ranges_overlap(message_out, static_cast<size_t>(req), dec->output_blocks, static_cast<size_t>(req))) {
            return WirehairV3_InvalidInput;
        }
        std::memcpy(message_out, dec->output_blocks, static_cast<size_t>(req));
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
    if (bytes_out != nullptr) {
        if (block_out != nullptr && ranges_overlap(block_out, req, bytes_out, sizeof(*bytes_out))) {
            return WirehairV3_InvalidInput;
        }
        *bytes_out = req;
    }
    if (block_out == nullptr || output_capacity < req) return WirehairV3_BufferTooSmall;

    const uint8_t* src = dec->output_blocks + static_cast<size_t>(block_id) * dec->block_bytes;
    if (block_out != src) {
        if (ranges_overlap(block_out, req, src, req)) return WirehairV3_InvalidInput;
        std::memcpy(block_out, src, req);
    }
    return WirehairV3_Success;
}

} // extern "C"
