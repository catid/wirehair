/*
    Strict C99 ABI Consumer Test for <wirehair/wirehair_v3.h>
    Compiled with -std=c99 -Wall -Wextra -Wpedantic -Wpadded -fshort-enums -Werror
*/

#include <wirehair/wirehair.h>
#include <wirehair/wirehair_v3.h>

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void* alloc_aligned64(size_t bytes, void** raw_out)
{
    void* raw = malloc(bytes + 64u);
    uintptr_t u = 0u;
    if (!raw) {
        *raw_out = NULL;
        return NULL;
    }
    *raw_out = raw;
    u = ((uintptr_t)raw + 63u) & ~(uintptr_t)63u;
    return (void*)u;
}

int main(void)
{
    WirehairV3Descriptor desc;
    WirehairV3Descriptor desc_chk;
    uint8_t wire_desc[WIREHAIR_V3_DESCRIPTOR_BYTES];
    WirehairV3Requirements enc_req;
    WirehairV3Requirements dec_req;
    WirehairV3Encoder* enc = NULL;
    WirehairV3Decoder* dec = NULL;
    void* enc_raw = NULL;
    void* dec_raw = NULL;
    void* enc_arena = NULL;
    void* dec_arena = NULL;
    uint8_t msg[300u * 13u];
    uint8_t out[300u * 13u];
    uint8_t pkt[13u];
    uint32_t pkt_len = 0u;
    uint64_t rec_len = 0u;
    size_t i = 0u;
    uint32_t id = 0u;

    /* Coexistence check: WIREHAIR_VERSION must remain 2 */
    if (WIREHAIR_VERSION != 2) {
        fprintf(stderr, "Unexpected WIREHAIR_VERSION=%d\n", WIREHAIR_VERSION);
        return 1;
    }
    if (sizeof(WirehairV3Result) != 4u || sizeof(WirehairV3Regime) != 4u) {
        fprintf(stderr, "Enum width regression under -fshort-enums\n");
        return 1;
    }

    for (i = 0u; i < sizeof(msg); ++i) {
        msg[i] = (uint8_t)((i * 131u + 17u) & 0xFFu);
    }

    if (wirehair_v3_descriptor_init(&desc, 0ULL, sizeof(msg) - 5u, 13u, 0x12345678u) != WirehairV3_Success) {
        fprintf(stderr, "descriptor_init failed\n");
        return 1;
    }
    if (wirehair_v3_descriptor_serialize(&desc, wire_desc, sizeof(wire_desc)) != WirehairV3_Success) {
        fprintf(stderr, "descriptor_serialize failed\n");
        return 1;
    }
    if (memcmp(wire_desc, "WHV3", 4u) != 0) {
        fprintf(stderr, "WHV3 magic mismatch\n");
        return 1;
    }
    if (wirehair_v3_descriptor_validate(wire_desc, sizeof(wire_desc), &desc_chk) != WirehairV3_Success) {
        fprintf(stderr, "descriptor_validate failed\n");
        return 1;
    }

    if (wirehair_v3_encoder_requirements(&desc_chk, NULL, &enc_req) != WirehairV3_Success ||
        wirehair_v3_decoder_requirements(&desc_chk, NULL, &dec_req) != WirehairV3_Success) {
        fprintf(stderr, "requirements failed\n");
        return 1;
    }

    enc_arena = alloc_aligned64((size_t)enc_req.arena_bytes, &enc_raw);
    dec_arena = alloc_aligned64((size_t)dec_req.arena_bytes, &dec_raw);
    if (!enc_arena || !dec_arena) {
        free(enc_raw);
        free(dec_raw);
        return 1;
    }

    if (wirehair_v3_encoder_init(&desc_chk, msg, NULL, enc_arena, (size_t)enc_req.arena_bytes, &enc) != WirehairV3_Success ||
        wirehair_v3_decoder_init(&desc_chk, NULL, dec_arena, (size_t)dec_req.arena_bytes, &dec) != WirehairV3_Success) {
        fprintf(stderr, "encoder/decoder init failed\n");
        free(enc_raw);
        free(dec_raw);
        return 1;
    }

    /* Drop 50% of systematic packets and heal with repairs at +0 overhead */
    for (id = 0u; id < 900u; ++id) {
        WirehairV3Result r;
        if (id < enc_req.block_count && (id & 1u) == 0u) {
            continue;
        }
        if (wirehair_v3_encoder_emit_packet(enc, id, pkt, sizeof(pkt), &pkt_len) != WirehairV3_Success) {
            fprintf(stderr, "emit_packet failed at id=%u\n", id);
            free(enc_raw);
            free(dec_raw);
            return 1;
        }
        r = wirehair_v3_decoder_push_packet(dec, id, pkt, pkt_len);
        if (r == WirehairV3_Success) {
            break;
        }
        if (r != WirehairV3_NeedMore) {
            fprintf(stderr, "push_packet failed: %s\n", wirehair_v3_result_string(r));
            free(enc_raw);
            free(dec_raw);
            return 1;
        }
    }

    if (wirehair_v3_decoder_recover(dec, out, sizeof(out), &rec_len) != WirehairV3_Success ||
        rec_len != sizeof(msg) - 5u ||
        memcmp(msg, out, (size_t)rec_len) != 0) {
        fprintf(stderr, "C99 roundtrip memcmp mismatch\n");
        free(enc_raw);
        free(dec_raw);
        return 1;
    }

    printf("Wh3CConsumer PASS (ISA=%s, K=%u, regime=%d)\n",
           wirehair_v3_active_isa_name(WirehairV3Isa_Auto),
           enc_req.block_count,
           (int)enc_req.regime);

    free(enc_raw);
    free(dec_raw);
    return 0;
}
