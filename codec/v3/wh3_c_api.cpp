// Copyright (c) 2026 Christopher A. Taylor.  All rights reserved.
// BSD-3-Clause License.

#include "wh3_internal.hpp"
#include <cstring>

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
        default:                            return "WirehairV3_Unknown";
    }
}

const char* wirehair_v3_active_isa_name(WirehairV3IsaOverride isa_override) {
    const wirehair::v3::Wh3KernelTable* kt =
        wirehair::v3::select_wh3_kernels(static_cast<uint32_t>(isa_override));
    return (kt != nullptr) ? kt->name : nullptr;
}

WirehairV3Result wirehair_v3_descriptor_init(
    WirehairV3Descriptor* desc_out, uint64_t profile_id,
    uint64_t message_bytes, uint32_t block_bytes, uint32_t seed) {
    if (!desc_out) return WirehairV3_InvalidInput;
    std::memset(desc_out, 0, sizeof(*desc_out));
    desc_out->magic[0] = 'W'; desc_out->magic[1] = 'H';
    desc_out->magic[2] = 'V'; desc_out->magic[3] = '3';
    desc_out->encoding_version = WIREHAIR_V3_ENCODING_VERSION;
    desc_out->profile_id = (profile_id == 0ULL) ? WIREHAIR_V3_PROFILE_DEFAULT : profile_id;
    desc_out->message_bytes = message_bytes;
    desc_out->block_bytes = block_bytes;
    desc_out->seed = seed;
    return WirehairV3_Success;
}

WirehairV3Result wirehair_v3_descriptor_serialize(
    const WirehairV3Descriptor* desc, void* bytes_out, size_t capacity) {
    (void)desc; (void)bytes_out; (void)capacity;
    return WirehairV3_NotReady;
}

WirehairV3Result wirehair_v3_descriptor_validate(
    const void* bytes, size_t byte_len, WirehairV3Descriptor* desc_out) {
    (void)bytes; (void)byte_len; (void)desc_out;
    return WirehairV3_NotReady;
}

WirehairV3Result wirehair_v3_encoder_requirements(
    const WirehairV3Descriptor*, const WirehairV3EncoderOptions*, WirehairV3Requirements*) {
    return WirehairV3_NotReady;
}

WirehairV3Result wirehair_v3_encoder_init(
    const WirehairV3Descriptor*, const void*, const WirehairV3EncoderOptions*,
    void*, size_t, WirehairV3Encoder**) {
    return WirehairV3_NotReady;
}

WirehairV3Result wirehair_v3_encoder_encode_block(WirehairV3Encoder*) { return WirehairV3_NotReady; }
WirehairV3Result wirehair_v3_encoder_detach_input(WirehairV3Encoder*) { return WirehairV3_NotReady; }
WirehairV3Result wirehair_v3_encoder_emit_packet(const WirehairV3Encoder*, uint32_t, void*, uint32_t, uint32_t*) { return WirehairV3_NotReady; }
WirehairV3Result wirehair_v3_encoder_emit_repair(const WirehairV3Encoder*, uint32_t, void*, uint32_t, uint32_t*) { return WirehairV3_NotReady; }
WirehairV3Result wirehair_v3_encoder_emit_repair_batch(const WirehairV3Encoder*, const uint32_t*, void* const*, uint32_t, uint32_t) { return WirehairV3_NotReady; }
WirehairV3Result wirehair_v3_decoder_requirements(const WirehairV3Descriptor*, const WirehairV3DecoderOptions*, WirehairV3Requirements*) { return WirehairV3_NotReady; }
WirehairV3Result wirehair_v3_decoder_init(const WirehairV3Descriptor*, const WirehairV3DecoderOptions*, void*, size_t, WirehairV3Decoder**) { return WirehairV3_NotReady; }
WirehairV3Result wirehair_v3_decoder_reserve_slot(WirehairV3Decoder*, uint32_t*, void**, uint32_t*) { return WirehairV3_NotReady; }
WirehairV3Result wirehair_v3_decoder_commit_slot(WirehairV3Decoder*, uint32_t, uint32_t, uint32_t) { return WirehairV3_NotReady; }
WirehairV3Result wirehair_v3_decoder_try_decode(WirehairV3Decoder*) { return WirehairV3_NotReady; }
WirehairV3Result wirehair_v3_decoder_push_packet(WirehairV3Decoder*, uint32_t, const void*, uint32_t) { return WirehairV3_NotReady; }
WirehairV3Result wirehair_v3_decoder_recover(const WirehairV3Decoder*, void*, uint64_t, uint64_t*) { return WirehairV3_NotReady; }
WirehairV3Result wirehair_v3_decoder_recover_block(const WirehairV3Decoder*, uint32_t, void*, uint32_t, uint32_t*) { return WirehairV3_NotReady; }

}  // extern "C"
