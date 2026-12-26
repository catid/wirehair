/*
    Strict C99 ABI Consumer Test for <wirehair/wirehair_v3.h> (All 26/26 WIREHAIR_3.0 Exports!)
    Compiled with -std=c99 -Wall -Wextra -Wpedantic -Wpadded -fshort-enums -Werror
*/

#include <wirehair/wirehair_v3.h>

#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#if defined(__aarch64__) && (defined(__linux__) || defined(__ANDROID__))
#include <sys/auxv.h>
#elif defined(__aarch64__) && defined(__APPLE__)
#include <errno.h>
#include <sys/sysctl.h>
#endif

/* BUG-34 + Pass #2: Compile-time ABI struct size, alignment & offset guards (LP64 & ILP32, C99 & C11) */
typedef struct { uint32_t v; } wh3_c_abi_u32_wrap_;
typedef struct { uint64_t v; } wh3_c_abi_u64_wrap_;
typedef struct { void*    v; } wh3_c_abi_ptr_wrap_;
#if defined(__STDC_VERSION__) && (__STDC_VERSION__ >= 201112L)
# define WH3_C_STATIC_ASSERT(cond, name) _Static_assert((cond), #name)
# define WH3_C_ALIGNOF(T) _Alignof(T)
# define WH3_C_ABI_ALIGNOF_U32 _Alignof(uint32_t)
# define WH3_C_ABI_ALIGNOF_U64 _Alignof(uint64_t)
# define WH3_C_ABI_ALIGNOF_PTR _Alignof(void*)
#else
# define WH3_C_STATIC_ASSERT(cond, name) typedef char wh3_static_assert_##name[(cond) ? 1 : -1]
# if defined(__GNUC__) || defined(__clang__)
#  define WH3_C_ALIGNOF(T) (__extension__ __alignof__(T))
#  define WH3_C_ABI_ALIGNOF_U32 (__extension__ __alignof__(wh3_c_abi_u32_wrap_))
#  define WH3_C_ABI_ALIGNOF_U64 (__extension__ __alignof__(wh3_c_abi_u64_wrap_))
#  define WH3_C_ABI_ALIGNOF_PTR (__extension__ __alignof__(wh3_c_abi_ptr_wrap_))
# else
#  define WH3_C_ALIGNOF(T) (sizeof(void*))
#  define WH3_C_ABI_ALIGNOF_U32 (sizeof(void*))
#  define WH3_C_ABI_ALIGNOF_U64 (sizeof(void*))
#  define WH3_C_ABI_ALIGNOF_PTR (sizeof(void*))
# endif
#endif

WH3_C_STATIC_ASSERT(sizeof(WirehairV3Result) == 4u,       enum_result_4b);
WH3_C_STATIC_ASSERT(sizeof(WirehairV3Regime) == 4u,       enum_regime_4b);
WH3_C_STATIC_ASSERT(sizeof(WirehairV3IsaOverride) == 4u,  enum_isa_4b);
WH3_C_STATIC_ASSERT(WH3_C_ALIGNOF(WirehairV3Result) == WH3_C_ABI_ALIGNOF_U32,       enum_result_align);
WH3_C_STATIC_ASSERT(WH3_C_ALIGNOF(WirehairV3Regime) == WH3_C_ABI_ALIGNOF_U32,       enum_regime_align);
WH3_C_STATIC_ASSERT(WH3_C_ALIGNOF(WirehairV3IsaOverride) == WH3_C_ABI_ALIGNOF_U32,  enum_isa_align);

WH3_C_STATIC_ASSERT(sizeof(WirehairV3Descriptor) == 32u,                                desc_size_32b);
WH3_C_STATIC_ASSERT(WH3_C_ALIGNOF(WirehairV3Descriptor) == WH3_C_ABI_ALIGNOF_U64,     desc_align);
WH3_C_STATIC_ASSERT(offsetof(WirehairV3Descriptor, encoding_version) == 4u,             desc_off_ver);
WH3_C_STATIC_ASSERT(offsetof(WirehairV3Descriptor, profile_id) == 8u,                   desc_off_prof);
WH3_C_STATIC_ASSERT(offsetof(WirehairV3Descriptor, message_bytes) == 16u,               desc_off_msg);
WH3_C_STATIC_ASSERT(offsetof(WirehairV3Descriptor, block_bytes) == 24u,                 desc_off_blk);
WH3_C_STATIC_ASSERT(offsetof(WirehairV3Descriptor, seed) == 28u,                        desc_off_seed);

WH3_C_STATIC_ASSERT(sizeof(WirehairV3Requirements) == 40u,                              req_size_40b);
WH3_C_STATIC_ASSERT(WH3_C_ALIGNOF(WirehairV3Requirements) == WH3_C_ABI_ALIGNOF_U64,   req_align);
WH3_C_STATIC_ASSERT(offsetof(WirehairV3Requirements, message_bytes) == 8u,              req_off_msg);
WH3_C_STATIC_ASSERT(offsetof(WirehairV3Requirements, block_bytes) == 16u,               req_off_blk);
WH3_C_STATIC_ASSERT(offsetof(WirehairV3Requirements, regime) == 28u,                    req_off_regime);

WH3_C_STATIC_ASSERT(sizeof(WirehairV3Exec) == 3u * sizeof(void*),                  exec_size);
WH3_C_STATIC_ASSERT(WH3_C_ALIGNOF(WirehairV3Exec) == WH3_C_ABI_ALIGNOF_PTR,              exec_align);
WH3_C_STATIC_ASSERT(offsetof(WirehairV3Exec, max_workers) == 2u * sizeof(void*),        exec_off_mw);

WH3_C_STATIC_ASSERT(sizeof(WirehairV3EncoderOptions) == 8u + 3u * sizeof(void*),  eopts_size);
WH3_C_STATIC_ASSERT(WH3_C_ALIGNOF(WirehairV3EncoderOptions) == WH3_C_ABI_ALIGNOF_PTR,    eopts_align);
WH3_C_STATIC_ASSERT(offsetof(WirehairV3EncoderOptions, exec) == 0u,                    eopts_off_exec);
WH3_C_STATIC_ASSERT(offsetof(WirehairV3EncoderOptions, strip_resident) == 4u + 3u * sizeof(void*), eopts_off_sr);

WH3_C_STATIC_ASSERT(sizeof(WirehairV3PlanOptions) == 8u + 3u * sizeof(void*),          popts_size);
WH3_C_STATIC_ASSERT(WH3_C_ALIGNOF(WirehairV3PlanOptions) == WH3_C_ABI_ALIGNOF_PTR,       popts_align);
WH3_C_STATIC_ASSERT(offsetof(WirehairV3PlanOptions, exec) == 8u,                       popts_off_exec);

WH3_C_STATIC_ASSERT(sizeof(WirehairV3PlanRequirements) == 32u,                          preq_size_32b);
WH3_C_STATIC_ASSERT(WH3_C_ALIGNOF(WirehairV3PlanRequirements) == WH3_C_ABI_ALIGNOF_U64, preq_align);
WH3_C_STATIC_ASSERT(offsetof(WirehairV3PlanRequirements, block_count) == 16u,           preq_off_k);
WH3_C_STATIC_ASSERT(offsetof(WirehairV3PlanRequirements, regime) == 28u,                preq_off_reg);

WH3_C_STATIC_ASSERT(sizeof(WirehairV3DecoderOptions) == 16u + 6u * sizeof(void*),       dopts_size);
WH3_C_STATIC_ASSERT(WH3_C_ALIGNOF(WirehairV3DecoderOptions) == WH3_C_ABI_ALIGNOF_U64, dopts_align);
WH3_C_STATIC_ASSERT(offsetof(WirehairV3DecoderOptions, external_output_bytes) == 0u,   dopts_off_bytes);
WH3_C_STATIC_ASSERT(offsetof(WirehairV3DecoderOptions, exec) == 16u,                    dopts_off_exec);
WH3_C_STATIC_ASSERT(offsetof(WirehairV3DecoderOptions, external_output_buf) == 16u + 3u * sizeof(void*), dopts_off_buf);
WH3_C_STATIC_ASSERT(offsetof(WirehairV3DecoderOptions, plan) == 16u + 4u * sizeof(void*), dopts_off_plan);
WH3_C_STATIC_ASSERT(offsetof(WirehairV3DecoderOptions, use_external_output) == 16u + 5u * sizeof(void*), dopts_off_ueo);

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
    WirehairV3Descriptor desc_pc32;
    uint8_t wire_desc[WIREHAIR_V3_DESCRIPTOR_BYTES];
    WirehairV3EncoderOptions enc_opts;
    WirehairV3DecoderOptions dec_opts;
    WirehairV3Requirements enc_req;
    WirehairV3Requirements dec_req;
    WirehairV3Requirements pc32_req;
    WirehairV3Encoder* enc = NULL;
    WirehairV3Decoder* dec = NULL;
    void* enc_raw = NULL;
    void* dec_raw = NULL;
    void* enc_arena = NULL;
    void* dec_arena = NULL;
    uint8_t msg[300u * 13u];
    uint8_t msg_copy[300u * 13u];
    uint8_t out[300u * 13u];
    uint8_t blk_out[13u];
    uint8_t pkt[13u];
    uint8_t rep_single[13u];
    uint8_t rep_batch_buf[4][13u];
    uint32_t rep_batch_ids[4];
    uint32_t pkt_len = 0u;
    uint32_t blk_len = 0u;
    uint64_t rec_len = 0u;
    size_t i = 0u;
    uint32_t id = 0u;
    int rc = 1;

    if (WIREHAIR_V3_MIN_BLOCKS != 2u ||
        WIREHAIR_V3_MAX_BLOCKS != 262144u ||
        WIREHAIR_V3_MIN_BLOCK_BYTES != 7u ||
        WIREHAIR_V3_MAX_BLOCK_BYTES != (64u * 1024u * 1024u) ||
        WIREHAIR_V3_ENCODING_VERSION != 1u) {
        fprintf(stderr, "Unexpected V3 public constants\n");
        return 1;
    }
    if (sizeof(WirehairV3Result) != 4u ||
        sizeof(WirehairV3Regime) != 4u ||
        sizeof(WirehairV3IsaOverride) != 4u) {
        fprintf(stderr, "Enum width regression under -fshort-enums\n");
        return 1;
    }

    for (i = 0u; i < sizeof(msg); ++i) {
        msg[i] = (uint8_t)((i * 131u + 17u) & 0xFFu);
    }
    memcpy(msg_copy, msg, sizeof(msg));

    /* result_string, active_isa_name (including NEON_PMULL), descriptor_init, serialize, validate */
    if (strcmp(wirehair_v3_result_string(WirehairV3_Success), "WirehairV3_Success") != 0 ||
        wirehair_v3_active_isa_name(WirehairV3Isa_Auto) == NULL ||
        wirehair_v3_active_isa_name(WirehairV3Isa_Scalar) == NULL) {
        fprintf(stderr, "diagnostic API check failed\n");
        return 1;
    }
    /* High-bit 32-bit enum pass-through across C99 / C++11+ ABI boundary (0x80000000u, UINT32_MAX). */
    if (strcmp(wirehair_v3_result_string((WirehairV3Result)0x80000000u), "WirehairV3_Unknown") != 0 ||
        strcmp(wirehair_v3_result_string((WirehairV3Result)0xFFFFFFFFu), "WirehairV3_Unknown") != 0 ||
        wirehair_v3_active_isa_name((WirehairV3IsaOverride)0x80000000u) != NULL ||
        wirehair_v3_active_isa_name((WirehairV3IsaOverride)0xFFFFFFFFu) != NULL) {
        fprintf(stderr, "high-bit 32-bit enum pass-through check failed\n");
        return 1;
    }
#ifndef WH3_TEST_COMPILED_NEON_PMULL
# define WH3_TEST_COMPILED_NEON_PMULL 1
#endif
#if defined(__aarch64__) && (defined(__linux__) || defined(__ANDROID__) || defined(__APPLE__))
    {
        int neon = 1;
        int pmull = 0;
        int sha3 = 0;
#if defined(__APPLE__)
        {
            int v = 0;
            size_t sz = sizeof(v);
            int has_hw_pmull = 0;
            if (sysctlbyname("hw.optional.arm.FEAT_PMULL", &v, &sz, NULL, 0) == 0) {
                has_hw_pmull = (sz == sizeof(v) && v != 0) ? 1 : 0;
            } else if (errno == ENOENT) {
                v = 0; sz = sizeof(v);
                if (sysctlbyname("hw.optional.armv8_pmull", &v, &sz, NULL, 0) == 0) {
                    has_hw_pmull = (sz == sizeof(v) && v != 0) ? 1 : 0;
                } else if (errno == ENOENT) {
                    has_hw_pmull = 1;
                }
            }
            pmull = (WH3_TEST_COMPILED_NEON_PMULL && has_hw_pmull) ? 1 : 0;
            if (pmull) {
                int has_hw_sha3 = 0;
                v = 0; sz = sizeof(v);
                if (sysctlbyname("hw.optional.arm.FEAT_SHA3", &v, &sz, NULL, 0) == 0) {
                    has_hw_sha3 = (sz == sizeof(v) && v != 0) ? 1 : 0;
                } else if (errno == ENOENT) {
                    v = 0; sz = sizeof(v);
                    if (sysctlbyname("hw.optional.armv8_2_sha3", &v, &sz, NULL, 0) == 0) {
                        has_hw_sha3 = (sz == sizeof(v) && v != 0) ? 1 : 0;
                    }
                }
#ifdef WH3_TEST_COMPILED_NEON_SHA3
                sha3 = (WH3_TEST_COMPILED_NEON_SHA3 && has_hw_sha3) ? 1 : 0;
#else
                sha3 = (has_hw_sha3 && wirehair_v3_active_isa_name(WirehairV3Isa_NEON_SHA3) != NULL) ? 1 : 0;
#endif
            }
        }
#else
        {
            const unsigned long hwcap = getauxval(16UL);
            neon = ((hwcap & (1UL << 1)) != 0UL) ? 1 : 0;
            pmull = (neon && WH3_TEST_COMPILED_NEON_PMULL && ((hwcap & (1UL << 4)) != 0UL)) ? 1 : 0;
#ifdef WH3_TEST_COMPILED_NEON_SHA3
            sha3 = (pmull && WH3_TEST_COMPILED_NEON_SHA3 && ((hwcap & (1UL << 17)) != 0UL)) ? 1 : 0;
#else
            sha3 = (pmull && ((hwcap & (1UL << 17)) != 0UL) &&
                    wirehair_v3_active_isa_name(WirehairV3Isa_NEON_SHA3) != NULL) ? 1 : 0;
#endif
        }
#endif
        {
            const char* expected = sha3 ? "NEON_SHA3" : pmull ? "NEON_PMULL" : neon ? "NEON" : "Scalar";
            const char* pmull_name = wirehair_v3_active_isa_name(WirehairV3Isa_NEON_PMULL);
            if (strcmp(wirehair_v3_active_isa_name(WirehairV3Isa_Auto), expected) != 0 ||
                (wirehair_v3_active_isa_name(WirehairV3Isa_NEON) != NULL) != neon ||
                (pmull_name != NULL) != pmull || (pmull_name && strcmp(pmull_name, "NEON_PMULL") != 0) ||
                (wirehair_v3_active_isa_name(WirehairV3Isa_NEON_SHA3) != NULL) != sha3) {
                fprintf(stderr, "ARM64 ISA mismatch: expected %s\n", expected);
                return 1;
            }
        }
        if (pmull) {
            WirehairV3Descriptor d_pm;
            WirehairV3PlanOptions pop_pm;
            WirehairV3EncoderOptions eop_pm;
            WirehairV3DecoderOptions dop_pm;
            WirehairV3PlanRequirements pr_pm;
            WirehairV3Requirements er_pm, dr_pm;
            WirehairV3EncoderPlan* pl_pm = NULL;
            WirehairV3Encoder* en_pm = NULL;
            WirehairV3Decoder* de_pm = NULL;
            void *pa_pm = NULL, *ea_pm = NULL, *da_pm = NULL;
            void *pa_raw = NULL, *ea_raw = NULL, *da_raw = NULL;
            unsigned char msg_pm[48 * 64], rec_pm[48 * 64], pkt_pm[64];
            uint32_t i_pm;
            for (i_pm = 0u; i_pm < (uint32_t)sizeof(msg_pm); ++i_pm) {
                msg_pm[i_pm] = (unsigned char)((i_pm * 73u + 19u) & 0xFFu);
            }
            memset(&pop_pm, 0, sizeof(pop_pm));

            pop_pm.isa_override = WirehairV3Isa_NEON_PMULL;
            memset(&eop_pm, 0, sizeof(eop_pm));

            eop_pm.isa_override = WirehairV3Isa_NEON_PMULL;
            memset(&dop_pm, 0, sizeof(dop_pm));

            dop_pm.isa_override = WirehairV3Isa_NEON_PMULL;
            if (wirehair_v3_descriptor_init(&d_pm, 0ULL, sizeof(msg_pm), 64u, 7u) != WirehairV3_Success ||
                wirehair_v3_plan_requirements(0ULL, 48u, 7u, &pop_pm, &pr_pm) != WirehairV3_Success ||
                (pa_pm = alloc_aligned64((size_t)pr_pm.arena_bytes, &pa_raw)) == NULL ||
                wirehair_v3_plan_init(0ULL, 48u, 7u, &pop_pm, pa_pm, (size_t)pr_pm.arena_bytes, &pl_pm) != WirehairV3_Success ||
                wirehair_v3_encoder_requirements_with_plan(pl_pm, &d_pm, &eop_pm, &er_pm) != WirehairV3_Success ||
                wirehair_v3_decoder_requirements(&d_pm, &dop_pm, &dr_pm) != WirehairV3_Success ||
                (ea_pm = alloc_aligned64((size_t)er_pm.arena_bytes, &ea_raw)) == NULL ||
                (da_pm = alloc_aligned64((size_t)dr_pm.arena_bytes, &da_raw)) == NULL ||
                wirehair_v3_encoder_init_with_plan(pl_pm, &d_pm, msg_pm, &eop_pm, ea_pm, (size_t)er_pm.arena_bytes, &en_pm) != WirehairV3_Success ||
                wirehair_v3_decoder_init(&d_pm, &dop_pm, da_pm, (size_t)dr_pm.arena_bytes, &de_pm) != WirehairV3_Success) {
                fprintf(stderr, "explicit NEON_PMULL handle setup failed\n");
                return 1;
            }
            for (i_pm = 16u; i_pm < 64u; ++i_pm) {
                WirehairV3Result rc_pm;
                if (wirehair_v3_encoder_emit_packet(en_pm, i_pm, pkt_pm, 64u, NULL) != WirehairV3_Success) return 1;
                rc_pm = wirehair_v3_decoder_push_packet(de_pm, i_pm, pkt_pm, 64u);
                if (rc_pm == WirehairV3_Success) break;
                if (rc_pm != WirehairV3_NeedMore) return 1;
            }
            if (wirehair_v3_decoder_recover(de_pm, rec_pm, sizeof(rec_pm), NULL) != WirehairV3_Success ||
                memcmp(rec_pm, msg_pm, sizeof(msg_pm)) != 0) {
                fprintf(stderr, "explicit NEON_PMULL roundtrip mismatch\n");
                return 1;
            }
            free(da_raw);
            free(ea_raw);
            free(pa_raw);
        }
    }
#endif
    /* Bounds & regime cutover check: K = 262,145 fails; 58,368 is Pc16; 58,369 / 60,000 / 60,001 / 262,144 are Pc32 */
    if (wirehair_v3_descriptor_init(&desc_pc32, 0ULL, (uint64_t)262145u * 64u, 64u, 1u) != WirehairV3_InvalidSize) {
        fprintf(stderr, "K=262145 should return WirehairV3_InvalidSize\n");
        return 1;
    }
    {
        WirehairV3PlanRequirements preq_cut;
        WirehairV3Requirements ereq_cut;
        WirehairV3DecoderOptions dopts_1024;
        const uint32_t cut_ks[4] = {58368u, 58369u, 60000u, 60001u};
        size_t ck = 0u;
        memset(&dopts_1024, 0, sizeof(dopts_1024));

        dopts_1024.max_extra_repairs = 1024u;
        for (ck = 0u; ck < 4u; ++ck) {
            const uint32_t k_chk = cut_ks[ck];
            const WirehairV3Regime want_reg = (k_chk <= 58368u) ? WirehairV3Regime_Pc16 : WirehairV3Regime_Pc32;
            if (wirehair_v3_plan_requirements(0ULL, k_chk, 7u, NULL, &preq_cut) != WirehairV3_Success ||
                preq_cut.regime != want_reg ||
                wirehair_v3_descriptor_init(&desc_pc32, 0ULL, (uint64_t)k_chk * 64u, 64u, 7u) != WirehairV3_Success ||
                wirehair_v3_encoder_requirements(&desc_pc32, NULL, &ereq_cut) != WirehairV3_Success ||
                ereq_cut.regime != want_reg ||
                wirehair_v3_decoder_requirements(&desc_pc32, NULL, &pc32_req) != WirehairV3_Success ||
                pc32_req.regime != want_reg ||
                wirehair_v3_decoder_requirements(&desc_pc32, &dopts_1024, &pc32_req) != WirehairV3_Success ||
                pc32_req.regime != want_reg) {
                fprintf(stderr, "regime cutover mismatch at K=%u\n", k_chk);
                return 1;
            }
        }
    }
    if (wirehair_v3_descriptor_init(&desc_pc32, 0ULL, (uint64_t)262144u * 64u, 64u, 9u) != WirehairV3_Success ||
        wirehair_v3_decoder_requirements(&desc_pc32, NULL, &pc32_req) != WirehairV3_Success ||
        pc32_req.regime != WirehairV3Regime_Pc32 ||
        pc32_req.block_count != 262144u) {
        fprintf(stderr, "Pc32 K=262144 requirements check failed\n");
        return 1;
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

    memset(&enc_opts, 0, sizeof(enc_opts));

    enc_opts.isa_override    = WirehairV3Isa_Auto;

    memset(&dec_opts, 0, sizeof(dec_opts));

    dec_opts.max_extra_repairs = 16u;
    dec_opts.isa_override      = WirehairV3Isa_Auto;

    /* encoder_requirements, decoder_requirements */
    if (wirehair_v3_encoder_requirements(&desc_chk, &enc_opts, &enc_req) != WirehairV3_Success ||
        wirehair_v3_decoder_requirements(&desc_chk, &dec_opts, &dec_req) != WirehairV3_Success ||
        enc_req.regime != WirehairV3Regime_Pc16 ||
        dec_req.regime != WirehairV3Regime_Pc16) {
        fprintf(stderr, "requirements failed\n");
        return 1;
    }

    enc_arena = alloc_aligned64((size_t)enc_req.arena_bytes, &enc_raw);
    dec_arena = alloc_aligned64((size_t)dec_req.arena_bytes, &dec_raw);
    if (!enc_arena || !dec_arena) {
        goto cleanup;
    }

    if (wirehair_v3_encoder_init(&desc_chk, msg, &enc_opts, enc_arena, (size_t)enc_req.arena_bytes, &enc) != WirehairV3_Success ||
        wirehair_v3_decoder_init(&desc_chk, &dec_opts, dec_arena, (size_t)dec_req.arena_bytes, &dec) != WirehairV3_Success) {
        fprintf(stderr, "encoder/decoder init failed\n");
        goto cleanup;
    }
    memset(msg, 0xFF, sizeof(msg));

    /* emit_repair + emit_repairs FULL 4-element consistency (S8-OPT-12) */
    for (i = 0u; i < 4u; ++i) {
        rep_batch_ids[i]  = enc_req.block_count + (uint32_t)i;
    }
    memset(rep_batch_buf, 0xCC, sizeof(rep_batch_buf));
    if (wirehair_v3_encoder_emit_repairs(enc, rep_batch_ids, 4u, rep_batch_buf, 13u) != WirehairV3_Success) {
        fprintf(stderr, "emit_repairs failed\n");
        goto cleanup;
    }
    for (i = 0u; i < 4u; ++i) {
        memset(rep_single, 0x55, sizeof(rep_single));
        pkt_len = 0u;
        if (wirehair_v3_encoder_emit_repair(enc, rep_batch_ids[i], rep_single, sizeof(rep_single), &pkt_len) != WirehairV3_Success ||
            pkt_len != 13u ||
            memcmp(rep_single, rep_batch_buf[i], 13u) != 0) {
            fprintf(stderr, "emit_repair / emit_repairs mismatch at batch elem %zu\n", i);
            goto cleanup;
        }
    }

    {
        uint8_t contiguous[4][13];
        uint32_t slot, cap;
        void* addr = NULL;
        if (wirehair_v3_encoder_emit_range(enc, enc_req.block_count, 4u, contiguous, 0u) != WirehairV3_Success ||
            memcmp(contiguous, rep_batch_buf, sizeof(contiguous)) != 0 ||
            wirehair_v3_external_output_bytes(desc.message_bytes, 13u) != sizeof(msg_copy) ||
            wirehair_v3_external_output_bytes(UINT64_MAX, 13u) != 0 ||
            wirehair_v3_decoder_reserve_slot(dec, &slot, &addr, &cap) != WirehairV3_Success ||
            wirehair_v3_decoder_abort_slot(dec, slot) != WirehairV3_Success ||
            wirehair_v3_decoder_abort_slot(dec, slot) != WirehairV3_InvalidInput) {
            fprintf(stderr, "range, sizing or cancellation check failed\n");
            goto cleanup;
        }
    }

    /* reserve_slot + commit_slot on the 4 pre-emitted batch repairs */
    for (i = 0u; i < 4u; ++i) {
        uint32_t slot = 0u;
        uint32_t cap  = 0u;
        void*    buf  = NULL;
        if (wirehair_v3_decoder_reserve_slot(dec, &slot, &buf, &cap) != WirehairV3_Success || cap < 13u) {
            fprintf(stderr, "reserve_slot failed\n");
            goto cleanup;
        }
        memcpy(buf, rep_batch_buf[i], 13u);
        if (wirehair_v3_decoder_commit_slot(dec, slot, rep_batch_ids[i], 13u) != WirehairV3_NeedMore) {
            fprintf(stderr, "commit_slot unexpected status\n");
            goto cleanup;
        }
    }

    /* try_decode before K packets must return NeedMore */
    if (wirehair_v3_decoder_try_decode(dec) != WirehairV3_NeedMore) {
        fprintf(stderr, "early try_decode should return NeedMore\n");
        goto cleanup;
    }

    /* emit_packet (including partial final block!) + push_packet */
    for (id = 0u; id < 900u; ++id) {
        WirehairV3Result r;
        if (id < enc_req.block_count && (id & 1u) == 0u) {
            continue;
        }
        if (id >= enc_req.block_count && id < enc_req.block_count + 4u) {
            continue; /* already committed via reserve_slot/commit_slot */
        }
        if (wirehair_v3_encoder_emit_packet(enc, id, pkt, sizeof(pkt), &pkt_len) != WirehairV3_Success) {
            fprintf(stderr, "emit_packet failed at id=%u\n", id);
            goto cleanup;
        }
        r = wirehair_v3_decoder_push_packet(dec, id, pkt, pkt_len);
        if (r == WirehairV3_Success) {
            break;
        }
        if (r != WirehairV3_NeedMore) {
            fprintf(stderr, "push_packet failed: %s\n", wirehair_v3_result_string(r));
            goto cleanup;
        }
    }

    /* recover + recover_block (including final partial block K-1!) */
    if (wirehair_v3_decoder_recover(dec, out, sizeof(out), &rec_len) != WirehairV3_Success ||
        rec_len != sizeof(msg_copy) - 5u ||
        memcmp(msg_copy, out, (size_t)rec_len) != 0) {
        fprintf(stderr, "C99 roundtrip memcmp mismatch\n");
        goto cleanup;
    }
    if (wirehair_v3_decoder_recover_block(dec, 0u, blk_out, sizeof(blk_out), &blk_len) != WirehairV3_Success ||
        blk_len != 13u ||
        memcmp(blk_out, msg_copy, 13u) != 0) {
        fprintf(stderr, "recover_block(0) mismatch\n");
        goto cleanup;
    }
    if (wirehair_v3_decoder_recover_block(dec, enc_req.block_count - 1u, blk_out, sizeof(blk_out), &blk_len) != WirehairV3_Success ||
        blk_len != 8u ||
        memcmp(blk_out, msg_copy + (size_t)(enc_req.block_count - 1u) * 13u, 8u) != 0) {
        fprintf(stderr, "recover_block(K-1) mismatch\n");
        goto cleanup;
    }

    {
        const void* view = NULL;
        if (wirehair_v3_decoder_message_view(dec, &view, &rec_len) != WirehairV3_Success ||
            rec_len != desc_chk.message_bytes || memcmp(view, msg_copy, (size_t)rec_len) != 0) {
            fprintf(stderr, "message view mismatch\n");
            goto cleanup;
        }
    }

    /* plan_requirements, plan_init, encoder_requirements_with_plan, encoder_init_with_plan + NULL packet_bytes_out */
    {
        WirehairV3PlanOptions popts;
        WirehairV3PlanRequirements preq;
        WirehairV3Requirements pe_req;
        WirehairV3Descriptor d16;
        WirehairV3EncoderOptions eo16;
        WirehairV3EncoderPlan* plan16 = NULL;
        WirehairV3Encoder* enc_p = NULL;
        WirehairV3Encoder* enc_u = NULL;
        void* plan_raw = NULL;
        void* pe_raw = NULL;
        void* ue_raw = NULL;
        void* plan_arena = NULL;
        void* pe_arena = NULL;
        void* ue_arena = NULL;
        WirehairV3Requirements ue_req;
        uint8_t msg16[16u * 64u];
        uint8_t rp_plan[64u];
        uint8_t rp_unc[64u];
        uint8_t sys_null_len[64u];
        size_t j = 0u;

        for (j = 0u; j < sizeof(msg16); ++j) {
            msg16[j] = (uint8_t)((j * 73u + 29u) & 0xFFu);
        }
        memset(&popts, 0, sizeof(popts));

        popts.isa_override    = WirehairV3Isa_Auto;

        if (wirehair_v3_plan_requirements(0ULL, 16u, 0xCAFEu, &popts, &preq) != WirehairV3_Success ||
            preq.profile_id != WIREHAIR_V3_PROFILE_DEFAULT ||
            preq.block_count != 16u) {
            fprintf(stderr, "plan_requirements failed\n");
            goto plan_cleanup;
        }
        plan_arena = alloc_aligned64((size_t)preq.arena_bytes, &plan_raw);
        if (!plan_arena ||
            wirehair_v3_plan_init(0ULL, 16u, 0xCAFEu, &popts, plan_arena, (size_t)preq.arena_bytes, &plan16) != WirehairV3_Success) {
            fprintf(stderr, "plan_init failed\n");
            goto plan_cleanup;
        }
        if (wirehair_v3_descriptor_init(&d16, 0ULL, sizeof(msg16), 64u, 0xCAFEu) != WirehairV3_Success) {
            fprintf(stderr, "d16 init failed\n");
            goto plan_cleanup;
        }
        memset(&eo16, 0, sizeof(eo16));

        eo16.isa_override    = WirehairV3Isa_Auto;

        if (wirehair_v3_encoder_requirements_with_plan(plan16, &d16, &eo16, &pe_req) != WirehairV3_Success ||
            wirehair_v3_encoder_requirements(&d16, &eo16, &ue_req) != WirehairV3_Success) {
            fprintf(stderr, "encoder_requirements_with_plan failed\n");
            goto plan_cleanup;
        }
        pe_arena = alloc_aligned64((size_t)pe_req.arena_bytes, &pe_raw);
        ue_arena = alloc_aligned64((size_t)ue_req.arena_bytes, &ue_raw);
        if (!pe_arena || !ue_arena ||
            wirehair_v3_encoder_init_with_plan(plan16, &d16, msg16, &eo16, pe_arena, (size_t)pe_req.arena_bytes, &enc_p) != WirehairV3_Success ||
            wirehair_v3_encoder_init(&d16, msg16, &eo16, ue_arena, (size_t)ue_req.arena_bytes, &enc_u) != WirehairV3_Success) {
            fprintf(stderr, "encoder_init_with_plan failed\n");
            goto plan_cleanup;
        }
        /* B-11: emit_packet with NULL packet_bytes_out */
        if (wirehair_v3_encoder_emit_packet(enc_p, 0u, sys_null_len, sizeof(sys_null_len), NULL) != WirehairV3_Success ||
            memcmp(sys_null_len, msg16, 64u) != 0) {
            fprintf(stderr, "emit_packet(..., NULL) systematic mismatch\n");
            goto plan_cleanup;
        }
        if (wirehair_v3_encoder_emit_packet(enc_p, 16u, rp_plan, sizeof(rp_plan), NULL) != WirehairV3_Success ||
            wirehair_v3_encoder_emit_repair(enc_u, 16u, rp_unc, sizeof(rp_unc), NULL) != WirehairV3_Success ||
            memcmp(rp_plan, rp_unc, 64u) != 0) {
            fprintf(stderr, "Direct-W plan vs uncached repair mismatch\n");
            goto plan_cleanup;
        }
        /* P1-02..P1-05: C99 pointer-aliasing rejections */
        {
            uint8_t saved_msg8[8];
            uint32_t good_rid = 16u;
            void* bad_out_ptrs[1];
            void* good_out_ptrs[1];
            WirehairV3Encoder* enc_bad = (WirehairV3Encoder*)(void*)msg16;
            memcpy(saved_msg8, msg16, 8u);
            good_out_ptrs[0] = rp_plan;

            if (wirehair_v3_plan_requirements(0ULL, 16u, 0xCAFEu, &popts, (WirehairV3PlanRequirements*)(void*)&popts) != WirehairV3_InvalidInput ||
                wirehair_v3_encoder_requirements(&d16, &eo16, (WirehairV3Requirements*)(void*)&d16) != WirehairV3_InvalidInput ||
                wirehair_v3_encoder_requirements_with_plan(plan16, &d16, &eo16, (WirehairV3Requirements*)plan_arena) != WirehairV3_InvalidInput ||
                wirehair_v3_decoder_requirements(&d16, NULL, (WirehairV3Requirements*)(void*)&d16) != WirehairV3_InvalidInput) {
                fprintf(stderr, "P1-03 requirements aliasing check failed\n");
                goto plan_cleanup;
            }
            if (wirehair_v3_encoder_init(&d16, msg16, &eo16, ue_arena, (size_t)ue_req.arena_bytes,
                                         (WirehairV3Encoder**)(void*)msg16) != WirehairV3_InvalidInput ||
                wirehair_v3_encoder_init(&d16, msg16, &eo16, NULL, 0u,
                                         (WirehairV3Encoder**)(void*)msg16) != WirehairV3_InvalidInput ||
                memcmp(saved_msg8, msg16, 8u) != 0) {
                fprintf(stderr, "P1-05 encoder_out aliasing msg16 corrupted input\n");
                goto plan_cleanup;
            }
            /* P1-04: Arena-resident options with Scalar override must be snapshotted before placement-new */
            {
                WirehairV3EncoderOptions eo_sc = eo16;
                uint8_t rp_sc[64u];
                eo_sc.isa_override = WirehairV3Isa_Scalar;
                memcpy(ue_arena, &eo_sc, sizeof(eo_sc));
                enc_bad = NULL;
                if (wirehair_v3_encoder_init(&d16, msg16, (const WirehairV3EncoderOptions*)ue_arena,
                                             ue_arena, (size_t)ue_req.arena_bytes, &enc_bad) != WirehairV3_Success ||
                    enc_bad == NULL ||
                    wirehair_v3_encoder_emit_repair(enc_bad, 16u, rp_sc, sizeof(rp_sc), NULL) != WirehairV3_Success ||
                    memcmp(rp_sc, rp_plan, 64u) != 0) {
                    fprintf(stderr, "P1-04 arena-resident options snapshot check failed\n");
                    goto plan_cleanup;
                }
            }
            bad_out_ptrs[0] = pe_arena;
            if (wirehair_v3_encoder_emit_repairs(enc_p, (const uint32_t*)pe_arena, 1u, good_out_ptrs[0], 64u) != WirehairV3_InvalidInput ||
                wirehair_v3_encoder_emit_repairs(enc_p, (const uint32_t*)plan_arena, 1u, good_out_ptrs[0], 64u) != WirehairV3_InvalidInput ||
                wirehair_v3_encoder_emit_repairs(enc_p, &good_rid, 1u, bad_out_ptrs[0], 64u) != WirehairV3_InvalidInput) {
                fprintf(stderr, "P1-02 emit_repairs arena aliasing check failed\n");
                goto plan_cleanup;
            }
            bad_out_ptrs[0] = plan_arena;
            if (wirehair_v3_encoder_emit_repairs(enc_p, &good_rid, 1u, bad_out_ptrs[0], 64u) != WirehairV3_InvalidInput) {
                fprintf(stderr, "P1-02 emit_repairs plan_arena aliasing check failed\n");
                goto plan_cleanup;
            }
            /* Verify strict C99 WirehairV3DecoderOptions::plan & option bounds */
            {
                WirehairV3DecoderOptions dop_p;
                WirehairV3EncoderOptions eop_bad;
                WirehairV3Requirements dr_p;
                WirehairV3Decoder* dec_p = NULL;
                void* dp_raw = NULL;
                uint8_t* dp_arena = NULL;
                uint8_t ext16[16u * 64u];
                uint8_t r0_16[64u], r1_16[64u];
                const void* dv_ptr = NULL;
                uint64_t dv_len = 0u;
                uint32_t si;

                memset(&eop_bad, 0, sizeof(eop_bad));
                eop_bad.strip_resident = 2u;
                if (wirehair_v3_encoder_requirements(&d16, &eop_bad, &dr_p) != WirehairV3_InvalidInput) {
                    fprintf(stderr, "Invalid strip_resident=2 accepted\n");
                    goto plan_cleanup;
                }

                memset(&dop_p, 0, sizeof(dop_p));
                dop_p.use_external_output = 2u;
                if (wirehair_v3_decoder_requirements(&d16, &dop_p, &dr_p) != WirehairV3_InvalidInput) {
                    fprintf(stderr, "Invalid use_external_output=2 accepted\n");
                    goto plan_cleanup;
                }
                dop_p.use_external_output = 0u;
                dop_p.plan                = plan16;
                if (wirehair_v3_decoder_requirements(&d16, &dop_p, &dr_p) != WirehairV3_Success) {
                    fprintf(stderr, "decoder_requirements with plan failed\n");
                    goto plan_cleanup;
                }
                dp_arena = (uint8_t*)alloc_aligned64((size_t)dr_p.arena_bytes, &dp_raw);
                if (!dp_arena ||
                    wirehair_v3_decoder_init(&d16, &dop_p, dp_arena, (size_t)dr_p.arena_bytes, &dec_p) != WirehairV3_Success ||
                    wirehair_v3_encoder_emit_repair(enc_p, 16u, r0_16, 64u, NULL) != WirehairV3_Success ||
                    wirehair_v3_encoder_emit_repair(enc_p, 17u, r1_16, 64u, NULL) != WirehairV3_Success) {
                    free(dp_raw);
                    fprintf(stderr, "decoder_init with plan failed\n");
                    goto plan_cleanup;
                }
                for (si = 2u; si < 16u; ++si) {
                    if (wirehair_v3_decoder_push_packet(dec_p, si, msg16 + si * 64u, 64u) != WirehairV3_NeedMore) {
                        free(dp_raw);
                        fprintf(stderr, "push_packet sys with plan failed\n");
                        goto plan_cleanup;
                    }
                }
                if (wirehair_v3_decoder_push_packet(dec_p, 16u, r0_16, 64u) != WirehairV3_NeedMore ||
                    wirehair_v3_decoder_push_packet(dec_p, 17u, r1_16, 64u) != WirehairV3_Success ||
                    wirehair_v3_decoder_message_view(dec_p, &dv_ptr, &dv_len) != WirehairV3_Success ||
                    dv_len != sizeof(msg16) || memcmp(dv_ptr, msg16, sizeof(msg16)) != 0) {
                    free(dp_raw);
                    fprintf(stderr, "direct R4 decode with plan mismatch\n");
                    goto plan_cleanup;
                }
                memset(ext16, 0xCC, sizeof(ext16));
                dop_p.use_external_output   = 1u;
                dop_p.plan                  = plan16;
                dop_p.external_output_buf   = ext16;
                dop_p.external_output_bytes = sizeof(ext16);
                if (wirehair_v3_decoder_requirements(&d16, &dop_p, &dr_p) != WirehairV3_Success ||
                    wirehair_v3_decoder_init(&d16, &dop_p, dp_arena, (size_t)dr_p.arena_bytes, &dec_p) != WirehairV3_Success) {
                    free(dp_raw);
                    fprintf(stderr, "decoder_init EXT_WITH_PLAN failed\n");
                    goto plan_cleanup;
                }
                for (si = 1u; si < 16u; ++si) {
                    if (wirehair_v3_decoder_push_packet(dec_p, si, msg16 + si * 64u, 64u) != WirehairV3_NeedMore) {
                        free(dp_raw);
                        goto plan_cleanup;
                    }
                }
                if (wirehair_v3_decoder_push_packet(dec_p, 16u, r0_16, 64u) != WirehairV3_Success ||
                    memcmp(ext16, msg16, sizeof(msg16)) != 0) {
                    free(dp_raw);
                    fprintf(stderr, "direct R4 decode EXT_WITH_PLAN mismatch\n");
                    goto plan_cleanup;
                }
                free(dp_raw);
            }
        }
        free(ue_raw);
        free(pe_raw);
        free(plan_raw);
        goto all_ok;

plan_cleanup:
        free(ue_raw);
        free(pe_raw);
        free(plan_raw);
        goto cleanup;
    }

all_ok:
    printf("Wh3CConsumer PASS (26/26 WIREHAIR_3.0 APIs verified, ISA=%s, K=%u, regime=%d)\n",
           wirehair_v3_active_isa_name(WirehairV3Isa_Auto),
           enc_req.block_count,
           (int)enc_req.regime);
    rc = 0;

cleanup:
    free(enc_raw);
    free(dec_raw);
    return rc;
}
