#include "roundtrip.h"

#include <wirehair/wirehair_v3.h>

#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

typedef char WirehairV3DescriptorSizeCheck[
    sizeof(WirehairV3Descriptor) == 32u ? 1 : -1];
typedef char WirehairV3RequirementsSizeCheck[
    sizeof(WirehairV3Requirements) == 40u ? 1 : -1];

static void* align64_pkg(size_t n, void** raw) {
    *raw = malloc(n + 64u);
    if (!*raw) return NULL;
    return (void*)(((uintptr_t)(*raw) + 63u) & ~(uintptr_t)63u);
}

int wirehair_package_round_trip(void)
{
    uint8_t message[257];
    uint8_t recovered[257];
    uint8_t wire_desc[WIREHAIR_V3_DESCRIPTOR_BYTES];
    uint8_t pkt[32];
    WirehairV3Descriptor enc_desc, dec_desc;
    WirehairV3Requirements enc_req, dec_req;
    WirehairV3Encoder* enc = NULL;
    WirehairV3Decoder* dec = NULL;
    WirehairV3Result r = WirehairV3_InvalidInput;
    void *enc_raw = NULL, *dec_raw = NULL, *enc_arena = NULL, *dec_arena = NULL;
    uint32_t id = 0u, nbytes = 0u;
    uint64_t got = 0u;
    int rc = 1;

    for (size_t i = 0; i < sizeof(message); ++i) {
        message[i] = (uint8_t)(i * 131u + 17u);
    }
    memset(recovered, 0, sizeof(recovered));

    if (wirehair_v3_active_isa_name(WirehairV3Isa_Auto) == NULL ||
        wirehair_v3_result_string(WirehairV3_Success) == NULL) {
        return 1;
    }
    if (wirehair_v3_descriptor_init(&enc_desc, WIREHAIR_V3_PROFILE_DEFAULT, sizeof(message), 32u, 7u) != WirehairV3_Success ||
        wirehair_v3_descriptor_serialize(&enc_desc, wire_desc, sizeof(wire_desc)) != WirehairV3_Success ||
        wirehair_v3_descriptor_validate(wire_desc, sizeof(wire_desc), &dec_desc) != WirehairV3_Success ||
        wirehair_v3_encoder_requirements(&enc_desc, NULL, &enc_req) != WirehairV3_Success ||
        wirehair_v3_decoder_requirements(&dec_desc, NULL, &dec_req) != WirehairV3_Success) {
        return 2;
    }
    enc_arena = align64_pkg((size_t)enc_req.arena_bytes, &enc_raw);
    dec_arena = align64_pkg((size_t)dec_req.arena_bytes, &dec_raw);
    if (!enc_arena || !dec_arena ||
        wirehair_v3_encoder_init(&enc_desc, message, NULL, enc_arena, (size_t)enc_req.arena_bytes, &enc) != WirehairV3_Success ||
        wirehair_v3_decoder_init(&dec_desc, NULL, dec_arena, (size_t)dec_req.arena_bytes, &dec) != WirehairV3_Success) {
        goto done;
    }
    for (id = 0u; id < 64u; ++id) {
        if (id < enc_req.block_count && (id & 1u) == 0u) continue;
        if (wirehair_v3_encoder_emit_packet(enc, id, pkt, sizeof(pkt), &nbytes) != WirehairV3_Success) {
            goto done;
        }
        r = wirehair_v3_decoder_push_packet(dec, id, pkt, nbytes);
        if (r == WirehairV3_Success) break;
        if (r != WirehairV3_NeedMore) goto done;
    }
    if (r == WirehairV3_Success &&
        wirehair_v3_decoder_recover(dec, recovered, sizeof(recovered), &got) == WirehairV3_Success &&
        got == sizeof(message) &&
        memcmp(message, recovered, sizeof(message)) == 0) {
        rc = 0;
    }
done:
    free(enc_raw);
    free(dec_raw);
    return rc;
}
