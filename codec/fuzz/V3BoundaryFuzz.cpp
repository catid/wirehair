// Copyright (c) 2026 Christopher A. Taylor.  All rights reserved.
// BSD-3-Clause License.
//
// Structure-Aware Adversarial Wire, Boundary-Geometry, Option-Abuse & Aliasing
// Fuzz Harness for Wirehair V3 (WIREHAIR_3.0, 26/26 C99 Exports + C++20 Wrapper).

#include "Wh3FuzzDriver.h"

#include <wirehair/wirehair.hpp>

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <string>
#include <vector>

#ifndef WIREHAIR_FUZZ_TARGET_NAME
#define WIREHAIR_FUZZ_TARGET_NAME "wirehair_v3_boundary_fuzz"
#endif

#ifndef WIREHAIR_FUZZ_CORPUS_MANIFEST
#define WIREHAIR_FUZZ_CORPUS_MANIFEST \
    "codec/fuzz/corpus/v3_stateful/manifest.txt"
#endif

namespace {

bool Fail(std::string& failure, const char* msg)
{
    failure = msg;
    return false;
}

struct GuardedSlab
{
    uint8_t* raw = nullptr;
    uint8_t* ptr = nullptr;
    size_t len = 0u;

    explicit GuardedSlab(size_t bytes)
    {
        const size_t total = bytes + 256u;
        raw = static_cast<uint8_t*>(std::malloc(total));
        if (!raw) std::abort();
        std::memset(raw, 0x5Au, total);
        const uintptr_t base = reinterpret_cast<uintptr_t>(raw + 64u);
        ptr = reinterpret_cast<uint8_t*>((base + 63u) & ~uintptr_t{63u});
        len = bytes;
        if (len > 0u) std::memset(ptr, 0xC3u, len);
    }

    ~GuardedSlab()
    {
        std::free(raw);
    }

    GuardedSlab(const GuardedSlab&) = delete;
    GuardedSlab& operator=(const GuardedSlab&) = delete;

    bool intact() const
    {
        const uint8_t* pre = ptr - 64u;
        const uint8_t* post = ptr + len;
        for (size_t i = 0u; i < 64u; ++i) {
            if (pre[i] != 0x5Au || post[i] != 0x5Au) return false;
        }
        return true;
    }
};

void DummyParallelFor(void* /*ctx*/, uint32_t count, WirehairV3TaskFn fn, void* task_ctx)
{
    for (uint32_t i = 0u; i < count; ++i) {
        fn(task_ctx, i);
    }
}

bool FuzzV3BoundaryCase(const uint8_t* data, size_t size, std::string& failure)
{
    if (size > wirehair_v3::fuzz::kMaxFuzzInputBytes) return true;
    wirehair_v3::fuzz::Input input(data, size);

    // 1. Untrusted raw/truncated/oversized wire descriptor parsing & re-serialization
    {
        uint8_t wire_raw[72];
        std::memset(wire_raw, 0, sizeof(wire_raw));
        const size_t copy_n = std::min<size_t>(size, sizeof(wire_raw));
        if (copy_n > 0u) std::memcpy(wire_raw, data, copy_n);
        const size_t test_len = (input.Bool() && size <= 72u)
            ? size
            : static_cast<size_t>(input.U8() % 65u);

        WirehairV3Descriptor parsed{};
        const WirehairV3Result vrc = wirehair_v3_descriptor_validate(
            input.Bool() ? static_cast<const void*>(wire_raw) : nullptr,
            test_len,
            input.Bool() ? &parsed : nullptr);
        if (test_len != WIREHAIR_V3_DESCRIPTOR_BYTES) {
            if (vrc != WirehairV3_InvalidSize) {
                return Fail(failure, "descriptor_validate accepted non-32-byte length");
            }
        } else if (vrc == WirehairV3_Success) {
            // Validated descriptor must satisfy all public bounds!
            if (parsed.block_bytes < WIREHAIR_V3_MIN_BLOCK_BYTES ||
                parsed.block_bytes > WIREHAIR_V3_MAX_BLOCK_BYTES ||
                parsed.message_bytes == 0ULL) {
                return Fail(failure, "descriptor_validate accepted out-of-bounds geometry");
            }
        }

        // Aliasing bytes & desc_out must fail closed with InvalidInput
        if (wirehair_v3_descriptor_validate(&parsed, WIREHAIR_V3_DESCRIPTOR_BYTES, &parsed) != WirehairV3_InvalidInput) {
            return Fail(failure, "descriptor_validate failed to reject self-aliasing");
        }
        WirehairV3Descriptor valid_d{};
        if (wirehair_v3_descriptor_init(&valid_d, 0ULL, 64u, 8u, 1u) != WirehairV3_Success) {
            return Fail(failure, "descriptor_init failed on minimal valid geometry");
        }
        if (wirehair_v3_descriptor_serialize(&valid_d, &valid_d, WIREHAIR_V3_DESCRIPTOR_BYTES) != WirehairV3_InvalidInput) {
            return Fail(failure, "descriptor_serialize failed to reject self-aliasing");
        }
        uint8_t short_out[31]{};
        if (wirehair_v3_descriptor_serialize(&valid_d, short_out, sizeof(short_out)) != WirehairV3_BufferTooSmall) {
            return Fail(failure, "descriptor_serialize failed to reject 31-byte buffer");
        }
    }

    // 2. Hostile boundary table for block_count, block_bytes, message_bytes, profile_id, seed
    static const uint32_t kHostileBlockCounts[16] = {
        0u, 1u, 2u, 3u, 32u, 33u, 1024u, 4096u,
        58368u, 58369u, 64000u, 65533u, 65536u, 262144u, 262145u, UINT32_MAX
    };
    static const uint32_t kHostileBlockBytes[16] = {
        0u, 1u, 6u, 7u, 8u, 13u, 15u, 16u,
        31u, 63u, 64u, 65u, 65535u, 67108864u, 67108865u, UINT32_MAX
    };
    static const uint64_t kHostileMsgBytes[16] = {
        0ULL, 1ULL, 7ULL, 13ULL, 14ULL, 15ULL, 1024ULL, 65535ULL,
        (1ULL << 20), (1ULL << 32) - 1ULL, (1ULL << 32),
        static_cast<uint64_t>(~size_t{0u}) - 7ULL,
        static_cast<uint64_t>(~size_t{0u}),
        UINT64_MAX - 64ULL, UINT64_MAX - 1ULL, UINT64_MAX
    };

    const uint32_t f_k = input.Bool() ? kHostileBlockCounts[input.U8() & 15u] : input.U32();
    const uint32_t f_s = input.Bool() ? kHostileBlockBytes[input.U8() & 15u] : input.U32();
    uint64_t f_msg = input.Bool() ? kHostileMsgBytes[input.U8() & 15u] : input.U64();
    if (input.Bool() && f_k > 0u && f_s > 0u && f_k <= 300000u && f_s <= (64u << 20)) {
        const uint32_t tail = 1u + (input.U32() % f_s);
        f_msg = static_cast<uint64_t>(f_k - 1u) * f_s + tail;
    }
    const uint64_t f_prof = (input.U8() & 7u) == 0u
        ? (input.U64() | 1ULL)
        : (input.Bool() ? 0ULL : WIREHAIR_V3_PROFILE_DEFAULT);
    const uint32_t f_seed = input.U32();

    // Cross-check descriptor_init vs external_output_bytes
    WirehairV3Descriptor f_desc{};
    const WirehairV3Result dinit_rc = wirehair_v3_descriptor_init(&f_desc, f_prof, f_msg, f_s, f_seed);
    const uint64_t ext_b = wirehair_v3_external_output_bytes(f_msg, f_s);
    if (f_prof == 0ULL || f_prof == WIREHAIR_V3_PROFILE_DEFAULT) {
        if (dinit_rc != WirehairV3_Success && ext_b != 0ULL) {
            return Fail(failure, "external_output_bytes returned non-zero for invalid geometry");
        }
    }

    // 3. Hostile plan_requirements / encoder_requirements / decoder_requirements option probing
    auto pick_isa = [&]() -> WirehairV3IsaOverride {
        static const uint32_t kIsas[16] = {
            0u, 1u, 2u, 3u, 4u, 5u, 6u, 7u,
            8u, 9u, 10u, 11u, 99u, 0x10000u, 0x80000000u, UINT32_MAX
        };
        return static_cast<WirehairV3IsaOverride>(kIsas[input.U8() & 15u]);
    };
    auto make_hostile_exec = [&]() -> WirehairV3Exec {
        WirehairV3Exec ex{};
        const uint8_t mode = input.U8() & 7u;
        if (mode == 0u) {
            return ex; // default 0/1T
        } else if (mode == 1u) {
            ex.parallel_for = nullptr;
            ex.max_workers = 2u + (input.U8() & 63u); // invalid null fn with workers > 1
        } else if (mode == 2u) {
            ex.parallel_for = &DummyParallelFor;
            ex.max_workers = 0u; // invalid 0 workers with non-null fn
        } else if (mode == 3u) {
            ex.parallel_for = &DummyParallelFor;
            ex.max_workers = 64u + (input.U8() & 63u); // invalid > 63 workers
        } else {
            ex.parallel_for = &DummyParallelFor;
            ex.max_workers = 1u + (input.U8() % WIREHAIR_V3_MAX_WORKERS);
        }
        return ex;
    };

    {
        WirehairV3PlanOptions pop{};
        pop.isa_override = pick_isa();
        static const uint32_t kCaches[8] = {
            0u, 1u, 4u, 64u, 4096u, UINT32_MAX - 16u, UINT32_MAX - 1u, UINT32_MAX
        };
        pop.prefix_repair_cache = input.Bool() ? kCaches[input.U8() & 7u] : input.U32();
        pop.exec = make_hostile_exec();
        WirehairV3PlanRequirements preq{};
        (void)wirehair_v3_plan_requirements(f_prof, f_k, f_seed, &pop, &preq);
    }

    if (dinit_rc == WirehairV3_Success) {
        WirehairV3EncoderOptions eop{};
        eop.isa_override = pick_isa();
        eop.strip_resident = (input.U8() & 3u); // 0, 1, 2, 3
        eop.exec = make_hostile_exec();
        WirehairV3Requirements ereq{};
        const WirehairV3Result erc = wirehair_v3_encoder_requirements(&f_desc, &eop, &ereq);
        if (eop.strip_resident > 1u && erc != WirehairV3_InvalidInput) {
            return Fail(failure, "encoder_requirements accepted strip_resident > 1");
        }

        static const uint32_t kExtras[8] = {0u, 1u, 16u, 64u, 1023u, 1024u, 1025u, UINT32_MAX};
        WirehairV3DecoderOptions dop{};
        dop.isa_override = pick_isa();
        dop.max_extra_repairs = kExtras[input.U8() & 7u];
        dop.use_external_output = (input.U8() & 3u);
        dop.exec = make_hostile_exec();
        WirehairV3Requirements dreq{};
        const WirehairV3Result drc = wirehair_v3_decoder_requirements(&f_desc, &dop, &dreq);
        if (dop.use_external_output > 1u && drc == WirehairV3_Success) {
            return Fail(failure, "decoder_requirements accepted use_external_output > 1");
        }
        if (dop.max_extra_repairs > 1024u && drc == WirehairV3_Success) {
            return Fail(failure, "decoder_requirements accepted max_extra_repairs > 1024");
        }
    }

    // 4. Compact live-arena boundary, misalignment, undersize, aliasing & packet-ID wrap checks
    const uint32_t K = 2u + (input.U8() % 35u);
    const uint32_t S = 7u + (input.U8() % 59u);
    const uint32_t final_b = 1u + (input.U8() % S);
    const uint64_t msg_b = static_cast<uint64_t>(K - 1u) * S + final_b;
    uint32_t seed = input.U32();

    WirehairV3Descriptor desc{};
    if (wirehair_v3_descriptor_init(&desc, 0ULL, msg_b, S, seed) != WirehairV3_Success) {
        return Fail(failure, "small valid descriptor_init failed");
    }

    WirehairV3PlanRequirements preq{};
    if (wirehair_v3_plan_requirements(0ULL, K, seed, nullptr, &preq) != WirehairV3_Success) {
        return Fail(failure, "small plan_requirements failed");
    }
    GuardedSlab plan_slab(static_cast<size_t>(preq.arena_bytes) + 64u);

    // Misaligned & undersized plan_init
    WirehairV3EncoderPlan* plan = nullptr;
    const uint32_t mis = 1u + (input.U8() % 63u);
    if (wirehair_v3_plan_init(0ULL, K, seed, nullptr, plan_slab.ptr + mis,
                              static_cast<size_t>(preq.arena_bytes), &plan) != WirehairV3_UnalignedArena ||
        plan != nullptr) {
        return Fail(failure, "plan_init failed to reject unaligned arena");
    }
    if (wirehair_v3_plan_init(0ULL, K, seed, nullptr, plan_slab.ptr,
                              static_cast<size_t>(preq.arena_bytes) - 1u, &plan) != WirehairV3_BufferTooSmall ||
        plan != nullptr) {
        return Fail(failure, "plan_init failed to reject undersized arena");
    }

    WirehairV3Result prc = WirehairV3_BadSeed;
    for (uint32_t att = 0u; att < 4u; ++att) {
        if (att > 0u) {
            ++seed;
            if (wirehair_v3_descriptor_init(&desc, 0ULL, msg_b, S, seed) != WirehairV3_Success) {
                return Fail(failure, "descriptor_init retry failed");
            }
        }
        prc = wirehair_v3_plan_init(0ULL, K, seed, nullptr, plan_slab.ptr,
                                    static_cast<size_t>(preq.arena_bytes), &plan);
        if (prc != WirehairV3_BadSeed) break;
    }
    if (prc != WirehairV3_Success || !plan) {
        return plan_slab.intact() ? true : Fail(failure, "plan_slab canary corrupted on BadSeed");
    }

    std::vector<uint8_t> msg(static_cast<size_t>(msg_b));
    for (size_t i = 0u; i < msg.size(); ++i) {
        msg[i] = static_cast<uint8_t>((i * 131u + seed) & 0xFFu);
    }
    const std::vector<uint8_t> msg_orig = msg;

    WirehairV3EncoderOptions eopts{};
    eopts.strip_resident = input.Bool() ? 1u : 0u;
    WirehairV3Requirements ereq{};
    if (wirehair_v3_encoder_requirements_with_plan(plan, &desc, &eopts, &ereq) != WirehairV3_Success) {
        return Fail(failure, "encoder_requirements_with_plan failed");
    }
    GuardedSlab enc_slab(static_cast<size_t>(ereq.arena_bytes) + 64u);
    WirehairV3Encoder* enc = nullptr;

    // Misaligned, undersized, and aliased encoder_init_with_plan
    if (wirehair_v3_encoder_init_with_plan(plan, &desc, msg.data(), &eopts, enc_slab.ptr + mis,
                                           static_cast<size_t>(ereq.arena_bytes), &enc) != WirehairV3_UnalignedArena) {
        return Fail(failure, "encoder_init_with_plan accepted unaligned arena");
    }
    if (wirehair_v3_encoder_init_with_plan(plan, &desc, msg.data(), &eopts, enc_slab.ptr,
                                           static_cast<size_t>(ereq.arena_bytes) - 1u, &enc) != WirehairV3_BufferTooSmall) {
        return Fail(failure, "encoder_init_with_plan accepted undersized arena");
    }
    // encoder_out aliasing msg must be rejected without clobbering msg bytes!
    if (msg.size() >= sizeof(WirehairV3Encoder*)) {
        auto** aliased_enc_out = reinterpret_cast<WirehairV3Encoder**>(msg.data());
        if (wirehair_v3_encoder_init_with_plan(plan, &desc, msg.data(), &eopts, enc_slab.ptr,
                                               static_cast<size_t>(ereq.arena_bytes), aliased_enc_out) != WirehairV3_InvalidInput ||
            msg != msg_orig) {
            return Fail(failure, "encoder_out aliasing message clobbered caller buffer");
        }
    }
    if (wirehair_v3_encoder_init_with_plan(plan, &desc, msg.data(), &eopts, enc_slab.ptr,
                                           static_cast<size_t>(ereq.arena_bytes), &enc) != WirehairV3_Success || !enc) {
        return Fail(failure, "valid encoder_init_with_plan failed");
    }

    // Hostile emit_packet / emit_repair / emit_range / emit_repairs boundary checks
    std::vector<uint8_t> pkt(S * 4u);
    uint32_t plen = 0u;
    if (wirehair_v3_encoder_emit_repair(enc, K - 1u, pkt.data(), S, &plen) != WirehairV3_InvalidInput) {
        return Fail(failure, "emit_repair accepted systematic ID K - 1");
    }
    if (wirehair_v3_encoder_emit_packet(enc, UINT32_MAX, pkt.data(), S, &plen) != WirehairV3_Success || plen != S) {
        return Fail(failure, "emit_packet(UINT32_MAX) failed");
    }
    if (wirehair_v3_encoder_emit_range(enc, K, 0u, nullptr, 0u) != WirehairV3_Success) {
        return Fail(failure, "emit_range(count=0, dst=nullptr) failed");
    }
    if (wirehair_v3_encoder_emit_range(enc, UINT32_MAX, 2u, pkt.data(), S) != WirehairV3_InvalidSize) {
        return Fail(failure, "emit_range failed to reject first + count uint32 overflow");
    }
    if (wirehair_v3_encoder_emit_range(enc, K - 1u, 1u, pkt.data(), S) != WirehairV3_InvalidInput) {
        return Fail(failure, "emit_range failed to reject first < K");
    }
    const uint32_t bad_rids[2] = {K, K - 1u};
    if (wirehair_v3_encoder_emit_repairs(enc, bad_rids, 2u, pkt.data(), S) != WirehairV3_InvalidInput) {
        return Fail(failure, "emit_repairs failed to reject systematic ID in list");
    }
    if (eopts.strip_resident != 0u) {
        // Output aliasing borrowed message must fail closed without mutating msg!
        if (wirehair_v3_encoder_emit_packet(enc, K, msg.data(), S, &plen) != WirehairV3_InvalidInput ||
            msg != msg_orig) {
            return Fail(failure, "emit_packet into borrowed_msg failed to reject aliasing");
        }
    }

    // Decoder boundary, misaligned/forged plan, external_output aliasing, and slot lifecycle abuse
    GuardedSlab ext_slab(static_cast<size_t>(K) * S);
    WirehairV3DecoderOptions dopts{};
    dopts.max_extra_repairs = 4u;
    dopts.plan = input.Bool() ? plan : nullptr;
    dopts.use_external_output = input.Bool() ? 1u : 0u;
    dopts.external_output_buf = dopts.use_external_output ? ext_slab.ptr : nullptr;
    dopts.external_output_bytes = dopts.use_external_output ? ext_slab.len : 0u;

    WirehairV3Requirements dreq{};
    if (wirehair_v3_decoder_requirements(&desc, &dopts, &dreq) != WirehairV3_Success) {
        return Fail(failure, "valid decoder_requirements failed");
    }
    GuardedSlab dec_slab(static_cast<size_t>(dreq.arena_bytes) + 64u);
    WirehairV3Decoder* dec = nullptr;

    if (wirehair_v3_decoder_init(&desc, &dopts, dec_slab.ptr + mis,
                                 static_cast<size_t>(dreq.arena_bytes), &dec) != WirehairV3_UnalignedArena) {
        return Fail(failure, "decoder_init accepted unaligned arena");
    }
    if (wirehair_v3_decoder_init(&desc, &dopts, dec_slab.ptr,
                                 static_cast<size_t>(dreq.arena_bytes) - 1u, &dec) != WirehairV3_BufferTooSmall) {
        return Fail(failure, "decoder_init accepted undersized arena");
    }
    if (dopts.use_external_output) {
        WirehairV3DecoderOptions short_ext = dopts;
        short_ext.external_output_bytes = ext_slab.len - 1u;
        if (wirehair_v3_decoder_init(&desc, &short_ext, dec_slab.ptr,
                                     static_cast<size_t>(dreq.arena_bytes), &dec) != WirehairV3_BufferTooSmall) {
            return Fail(failure, "decoder_init accepted undersized external_output_buf");
        }
    }
    if (wirehair_v3_decoder_init(&desc, &dopts, dec_slab.ptr,
                                 static_cast<size_t>(dreq.arena_bytes), &dec) != WirehairV3_Success || !dec) {
        return Fail(failure, "valid decoder_init failed");
    }

    // Out-of-range slot abort/commit, self-aliasing push_packet, and arena re-init
    if (wirehair_v3_decoder_abort_slot(dec, 0u) != WirehairV3_InvalidInput ||
        wirehair_v3_decoder_abort_slot(dec, UINT32_MAX) != WirehairV3_InvalidInput ||
        wirehair_v3_decoder_commit_slot(dec, 0u, 0u, S) != WirehairV3_InvalidInput) {
        return Fail(failure, "unreserved slot commit/abort was not rejected");
    }

    uint32_t s0 = 0u, cap0 = 0u;
    void* buf0 = nullptr;
    if (wirehair_v3_decoder_reserve_slot(dec, &s0, &buf0, &cap0) != WirehairV3_Success) {
        return Fail(failure, "reserve_slot failed");
    }
    // Pushing a pointer inside the decoder arena (buf0) must be rejected with InvalidInput!
    if (wirehair_v3_decoder_push_packet(dec, 0u, buf0, S) != WirehairV3_InvalidInput) {
        return Fail(failure, "push_packet failed to reject aliased slot buffer");
    }
    if (wirehair_v3_decoder_abort_slot(dec, s0) != WirehairV3_Success ||
        wirehair_v3_decoder_abort_slot(dec, s0) != WirehairV3_InvalidInput) {
        return Fail(failure, "double abort_slot check failed");
    }

    // Re-initialize in the same arena and complete a small-loss recovery (incl. UINT32_MAX repair check)
    if (wirehair_v3_decoder_init(&desc, &dopts, dec_slab.ptr,
                                 static_cast<size_t>(dreq.arena_bytes), &dec) != WirehairV3_Success || !dec) {
        return Fail(failure, "arena re-init decoder_init failed");
    }
    for (uint32_t i = 1u; i < K; ++i) {
        const uint32_t ilen = (i + 1u == K) ? final_b : S;
        if (wirehair_v3_encoder_emit_packet(enc, i, pkt.data(), S, &plen) != WirehairV3_Success ||
            wirehair_v3_decoder_push_packet(dec, i, pkt.data(), ilen) != WirehairV3_NeedMore) {
            return Fail(failure, "systematic ingestion before repair failed");
        }
    }
    const uint32_t rep_id = input.Bool() ? K : UINT32_MAX;
    WirehairV3Result solve_rc = WirehairV3_NeedMore;
    for (uint32_t step = 0u; step < 8u && solve_rc == WirehairV3_NeedMore; ++step) {
        const uint32_t rid = (rep_id == UINT32_MAX && step > 0u) ? (K + step) : (rep_id + step);
        if (wirehair_v3_encoder_emit_repair(enc, rid, pkt.data(), S, &plen) != WirehairV3_Success) {
            return Fail(failure, "emit_repair failed");
        }
        solve_rc = wirehair_v3_decoder_push_packet(dec, rid, pkt.data(), S);
    }
    if (solve_rc == WirehairV3_Success) {
        const void* view = nullptr;
        uint64_t vlen = 0ULL;
        if (wirehair_v3_decoder_message_view(dec, &view, &vlen) != WirehairV3_Success ||
            vlen != msg.size() || std::memcmp(view, msg_orig.data(), msg_orig.size()) != 0) {
            return Fail(failure, "boundary fuzzer decoded message mismatch");
        }
        // Post-decode duplicate vs 1-bit flip check at UINT32_MAX
        if (wirehair_v3_encoder_emit_repair(enc, UINT32_MAX, pkt.data(), S, &plen) != WirehairV3_Success) {
            return Fail(failure, "post-decode emit_repair(UINT32_MAX) failed");
        }
        const WirehairV3Result dup_ok = wirehair_v3_decoder_push_packet(dec, UINT32_MAX, pkt.data(), S);
        if (dup_ok != WirehairV3_Success && dup_ok != WirehairV3_BadSeed) {
            return Fail(failure, "post-decode valid repair returned unexpected error");
        }
        if (dup_ok == WirehairV3_Success) {
            pkt[0] ^= 0x01u;
            if (wirehair_v3_decoder_push_packet(dec, UINT32_MAX, pkt.data(), S) != WirehairV3_DuplicateConflict) {
                return Fail(failure, "post-decode flipped repair failed to return DuplicateConflict");
            }
        }
    }

    if (!plan_slab.intact() || !enc_slab.intact() || !dec_slab.intact() || !ext_slab.intact()) {
        return Fail(failure, "64-byte guard slab canary corrupted");
    }
    return true;
}

} // namespace

#if defined(WIREHAIR_ENABLE_LIBFUZZER)
extern "C" int LLVMFuzzerTestOneInput(const uint8_t* data, size_t size)
{
    wirehair_v3::fuzz::RunCoverageGuidedCaseOrAbort(
        WIREHAIR_FUZZ_TARGET_NAME, FuzzV3BoundaryCase, data, size);
    return 0;
}
#else
int main(int argc, char** argv)
{
    return wirehair_v3::fuzz::RunDeterministicFuzzer(
        argc,
        argv,
        WIREHAIR_FUZZ_TARGET_NAME,
        WIREHAIR_FUZZ_CORPUS_MANIFEST,
        FuzzV3BoundaryCase);
}
#endif
