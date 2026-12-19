// Copyright (c) 2026 Christopher A. Taylor.  All rights reserved.
// BSD-3-Clause License.
//
// Stateful + Untrusted-Descriptor Fuzz Harness for Wirehair V3 (WIREHAIR_3.0, 24/24 C ABI Exports).

#include "Wh3FuzzDriver.h"

#include <wirehair/wirehair_v3.h>

#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#ifndef WIREHAIR_FUZZ_TARGET_NAME
#define WIREHAIR_FUZZ_TARGET_NAME "v3-stateful"
#endif

#ifndef WIREHAIR_FUZZ_CORPUS_MANIFEST
#define WIREHAIR_FUZZ_CORPUS_MANIFEST \
    "codec/fuzz/corpus/v3_stateful/manifest.txt"
#endif

namespace {

bool Fail(std::string& failure, const char* message)
{
    failure = message;
    return false;
}

struct AlignedArena
{
    uint8_t* raw = nullptr;
    uint8_t* ptr = nullptr;
    size_t len = 0u;

    explicit AlignedArena(size_t bytes)
    {
        reset(bytes);
    }

    ~AlignedArena()
    {
        std::free(raw);
    }

    AlignedArena(const AlignedArena&) = delete;
    AlignedArena& operator=(const AlignedArena&) = delete;

    void reset(size_t bytes)
    {
        std::free(raw);
        raw = nullptr;
        ptr = nullptr;
        len = bytes;
        const size_t alloc_sz = bytes + 256u;
        raw = static_cast<uint8_t*>(std::malloc(alloc_sz));
        if (!raw) std::abort();
        std::memset(raw, 0xA5, alloc_sz);
        const uintptr_t base = reinterpret_cast<uintptr_t>(raw + 64u);
        const uintptr_t aligned = (base + 63u) & ~static_cast<uintptr_t>(63u);
        ptr = reinterpret_cast<uint8_t*>(aligned);
        if (len > 0u) std::memset(ptr, 0xCC, len);
    }

    bool canaries_intact() const
    {
        if (!raw || !ptr) return false;
        const uint8_t* pre = ptr - 64u;
        const uint8_t* post = ptr + len;
        for (size_t i = 0u; i < 64u; ++i) {
            if (pre[i] != 0xA5u || post[i] != 0xA5u) return false;
        }
        return true;
    }
};

struct SyncExecCtx
{
    uint32_t calls = 0u;
    uint32_t reverse_order = 0u;
};

void FuzzParallelFor(void* ctx, uint32_t count, WirehairV3TaskFn fn, void* task_ctx)
{
    SyncExecCtx* sc = static_cast<SyncExecCtx*>(ctx);
    if (sc) ++sc->calls;
    if (sc && (sc->reverse_order & 1u) != 0u) {
        for (uint32_t i = count; i > 0u; --i) {
            fn(task_ctx, i - 1u);
        }
    } else {
        for (uint32_t i = 0u; i < count; ++i) {
            fn(task_ctx, i);
        }
    }
}

void FillDeterministicMessage(std::vector<uint8_t>& msg, uint64_t seed)
{
    uint64_t st = seed | 1ULL;
    for (size_t i = 0u; i < msg.size(); ++i) {
        st ^= st >> 12u;
        st ^= st << 25u;
        st ^= st >> 27u;
        msg[i] = static_cast<uint8_t>((st * UINT64_C(2685821657736338717)) >> 56u);
    }
}

bool ExerciseDiagnosticAndDescriptorSurface(
    const uint8_t* raw_data,
    size_t raw_size,
    wirehair_v3::fuzz::Input& input,
    std::string& failure)
{
    // Exports 1-2: wirehair_v3_result_string, wirehair_v3_active_isa_name
    for (int rc = -2; rc <= 16; ++rc) {
        const char* s = wirehair_v3_result_string(static_cast<WirehairV3Result>(rc));
        if (!s || s[0] == '\0') return Fail(failure, "result_string returned null/empty");
    }
    const int fuzz_rc = static_cast<int>(input.U32());
    if (!wirehair_v3_result_string(static_cast<WirehairV3Result>(fuzz_rc))) {
        return Fail(failure, "result_string failed on arbitrary enum value");
    }
    for (int isa = -1; isa <= 12; ++isa) {
        const char* name = wirehair_v3_active_isa_name(static_cast<WirehairV3IsaOverride>(isa));
        if (isa >= 0 && isa <= 8) {
            if (!name || name[0] == '\0') return Fail(failure, "active_isa_name returned null/empty on valid ISA");
        } else {
            if (name != nullptr) return Fail(failure, "active_isa_name failed to return nullptr on invalid ISA");
        }
    }

    // Export 5: wirehair_v3_descriptor_validate on raw untrusted 32-byte wire prefix
    uint8_t wire_buf[WIREHAIR_V3_DESCRIPTOR_BYTES];
    std::memset(wire_buf, 0, sizeof(wire_buf));
    if (raw_size > 0u) {
        const size_t copy_n = std::min<size_t>(raw_size, sizeof(wire_buf));
        std::memcpy(wire_buf, raw_data, copy_n);
    }
    WirehairV3Descriptor parsed{};
    const WirehairV3Result vrc = wirehair_v3_descriptor_validate(
        wire_buf, (raw_size >= 32u) ? sizeof(wire_buf) : raw_size, &parsed);
    if (vrc == WirehairV3_Success) {
        uint8_t rewire[WIREHAIR_V3_DESCRIPTOR_BYTES];
        if (wirehair_v3_descriptor_serialize(&parsed, rewire, sizeof(rewire)) != WirehairV3_Success) {
            return Fail(failure, "validated descriptor failed to re-serialize");
        }
        if (std::memcmp(wire_buf, rewire, sizeof(rewire)) != 0) {
            return Fail(failure, "canonical descriptor validate->serialize mismatch");
        }
    }
    return true;
}

bool VerifyDecodedOutput(
    const WirehairV3Decoder* dec,
    const std::vector<uint8_t>& expected_msg,
    uint32_t K,
    uint32_t S,
    const AlignedArena* ext_out,
    std::string& failure)
{
    std::vector<uint8_t> out(expected_msg.size() + 16u, 0xEEu);
    uint64_t written = 0u;
    if (wirehair_v3_decoder_recover(dec, out.data(), expected_msg.size(), &written) != WirehairV3_Success) {
        return Fail(failure, "decoder_recover failed after decode reported Success");
    }
    if (written != expected_msg.size() ||
        std::memcmp(out.data(), expected_msg.data(), expected_msg.size()) != 0) {
        return Fail(failure, "decoder_recover payload mismatch");
    }
    if (ext_out) {
        if (!ext_out->canaries_intact() ||
            std::memcmp(ext_out->ptr, expected_msg.data(), expected_msg.size()) != 0) {
            return Fail(failure, "external_output_buf mismatch or canary corruption");
        }
    }
    // Check boundary & sampled blocks via wirehair_v3_decoder_recover_block (Export 24)
    std::vector<uint8_t> blk(S, 0xBBu);
    const uint32_t sample_ids[3] = {0u, K / 2u, K - 1u};
    for (uint32_t idx = 0u; idx < 3u; ++idx) {
        const uint32_t bid = sample_ids[idx];
        const size_t off = static_cast<size_t>(bid) * S;
        const uint32_t exp_len = (bid + 1u == K)
            ? static_cast<uint32_t>(expected_msg.size() - off)
            : S;
        uint32_t bwritten = 0u;
        if (wirehair_v3_decoder_recover_block(dec, bid, blk.data(), S, &bwritten) != WirehairV3_Success ||
            bwritten != exp_len ||
            std::memcmp(blk.data(), expected_msg.data() + off, exp_len) != 0) {
            return Fail(failure, "decoder_recover_block mismatch");
        }
    }
    uint32_t dummy_len = 0u;
    if (wirehair_v3_decoder_recover_block(dec, K, blk.data(), S, &dummy_len) != WirehairV3_InvalidInput) {
        return Fail(failure, "decoder_recover_block failed to reject block_id == K");
    }
    return true;
}

bool FuzzV3StatefulCase(
    const uint8_t* data,
    size_t size,
    std::string& failure)
{
    if (size > wirehair_v3::fuzz::kMaxFuzzInputBytes) return true;
    wirehair_v3::fuzz::Input input(data, size);

    if (!ExerciseDiagnosticAndDescriptorSurface(data, size, input, failure)) {
        return false;
    }

    // Choose bounded K across Direct-Form W (2..32) and multi-band Pc16 (33..300)
    static const uint16_t kInterestingKs[16] = {
        2u, 3u, 4u, 8u, 15u, 16u, 17u, 31u,
        32u, 33u, 63u, 64u, 128u, 129u, 192u, 257u
    };
    const uint8_t k_sel = input.U8();
    const uint32_t K = ((k_sel & 1u) != 0u)
        ? static_cast<uint32_t>(kInterestingKs[(k_sel >> 1u) & 15u])
        : (2u + (static_cast<uint32_t>(k_sel >> 1u) % 96u));

    // Exercise all 8 unpadded tail residues (S mod 8 in 0..7, incl. 10..14) plus multi-strip sizes!
    static const uint16_t kInterestingSizes[16] = {
        7u, 8u, 9u, 10u, 11u, 12u, 13u, 14u,
        15u, 16u, 17u, 31u, 63u, 64u, 65u, 195u
    };
    const uint32_t S = kInterestingSizes[input.U8() & 15u];
    const uint32_t final_bytes = 1u + (static_cast<uint32_t>(input.U16()) % S);
    const uint64_t msg_bytes = static_cast<uint64_t>(K - 1u) * S + final_bytes;
    uint32_t seed = input.U32();

    // Exports 3-5: descriptor_init -> serialize -> validate
    WirehairV3Descriptor desc{};
    if (wirehair_v3_descriptor_init(&desc, 0ULL, msg_bytes, S, seed) != WirehairV3_Success) {
        return Fail(failure, "descriptor_init failed on valid geometry");
    }
    uint8_t wire_desc[WIREHAIR_V3_DESCRIPTOR_BYTES];
    if (wirehair_v3_descriptor_serialize(&desc, wire_desc, sizeof(wire_desc)) != WirehairV3_Success) {
        return Fail(failure, "descriptor_serialize failed");
    }
    WirehairV3Descriptor rx_desc{};
    if (wirehair_v3_descriptor_validate(wire_desc, sizeof(wire_desc), &rx_desc) != WirehairV3_Success) {
        return Fail(failure, "descriptor_validate failed on serialized descriptor");
    }

    SyncExecCtx exec_ctx{};
    exec_ctx.reverse_order = input.U8();
    const bool use_mt = input.Bool();
    const bool use_plan = input.Bool();
    const bool use_ext_out = input.Bool();
    const uint8_t pol_pick = input.U8() % 3u;
    const WirehairV3SourcePolicy src_policy = (pol_pick == 0u)
        ? WirehairV3Source_BorrowedImmutable
        : ((pol_pick == 1u) ? WirehairV3Source_OwnedCopy : WirehairV3Source_PreparedFast);
    const WirehairV3IsaOverride isa_ov = input.Bool()
        ? WirehairV3Isa_Auto
        : WirehairV3Isa_Scalar;

    WirehairV3Exec exec_cfg{};
    if (use_mt) {
        exec_cfg.parallel_for = &FuzzParallelFor;
        exec_cfg.exec_ctx = &exec_ctx;
        exec_cfg.max_workers = 1u + (input.U8() % 4u);
    }

    std::vector<uint8_t> msg(static_cast<size_t>(msg_bytes));
    FillDeterministicMessage(msg, (static_cast<uint64_t>(seed) << 16u) ^ msg_bytes);

    // Exports 6-11: plan_requirements, plan_init, encoder_requirements(_with_plan), encoder_init(_with_plan)
    WirehairV3PlanOptions popts{};
    popts.struct_bytes = sizeof(popts);
    popts.options_version = WIREHAIR_V3_API_VERSION;
    popts.isa_override = isa_ov;
    popts.prefix_repair_cache = input.Bool() ? 32u : 0u;
    popts.exec = exec_cfg;

    WirehairV3EncoderOptions eopts{};
    eopts.struct_bytes = sizeof(eopts);
    eopts.options_version = WIREHAIR_V3_API_VERSION;
    eopts.source_policy = src_policy;
    eopts.isa_override = isa_ov;
    eopts.exec = exec_cfg;

    AlignedArena plan_arena(64u);
    AlignedArena enc_arena(64u);
    WirehairV3EncoderPlan* plan = nullptr;
    WirehairV3Encoder* enc = nullptr;

    // Retry up to 3 consecutive seeds if a rare BadSeed is drawn
    for (uint32_t attempt = 0u; attempt < 4u; ++attempt) {
        if (attempt > 0u) {
            ++seed;
            if (wirehair_v3_descriptor_init(&desc, 0ULL, msg_bytes, S, seed) != WirehairV3_Success) {
                return Fail(failure, "descriptor_init retry failed");
            }
            rx_desc = desc;
        }
        if (use_plan) {
            WirehairV3PlanRequirements preq{};
            if (wirehair_v3_plan_requirements(0ULL, K, seed, &popts, &preq) != WirehairV3_Success) {
                return Fail(failure, "plan_requirements failed");
            }
            plan_arena.reset(static_cast<size_t>(preq.arena_bytes));
            const WirehairV3Result prc = wirehair_v3_plan_init(
                0ULL, K, seed, &popts, plan_arena.ptr, plan_arena.len, &plan);
            if (prc == WirehairV3_BadSeed) continue;
            if (prc != WirehairV3_Success || !plan) {
                return Fail(failure, "plan_init unexpected failure");
            }
            WirehairV3Requirements ereq{};
            if (wirehair_v3_encoder_requirements_with_plan(plan, &desc, &eopts, &ereq) != WirehairV3_Success) {
                return Fail(failure, "encoder_requirements_with_plan failed");
            }
            enc_arena.reset(static_cast<size_t>(ereq.arena_bytes));
            const WirehairV3Result erc = wirehair_v3_encoder_init_with_plan(
                plan, &desc, msg.data(), &eopts, enc_arena.ptr, enc_arena.len, &enc);
            if (erc != WirehairV3_Success || !enc) {
                return Fail(failure, "encoder_init_with_plan failed");
            }
            break;
        } else {
            // Also exercise plan_requirements even on non-plan path so every run covers all 24 symbols
            WirehairV3PlanRequirements preq_probe{};
            if (wirehair_v3_plan_requirements(0ULL, K, seed, &popts, &preq_probe) != WirehairV3_Success) {
                return Fail(failure, "plan_requirements probe failed");
            }
            WirehairV3Requirements ereq{};
            if (wirehair_v3_encoder_requirements(&desc, &eopts, &ereq) != WirehairV3_Success) {
                return Fail(failure, "encoder_requirements failed");
            }
            enc_arena.reset(static_cast<size_t>(ereq.arena_bytes));
            const WirehairV3Result erc = wirehair_v3_encoder_init(
                &desc, msg.data(), &eopts, enc_arena.ptr, enc_arena.len, &enc);
            if (erc == WirehairV3_BadSeed) continue;
            if (erc != WirehairV3_Success || !enc) {
                return Fail(failure, "encoder_init unexpected failure");
            }
            break;
        }
    }
    if (!enc) return true; // Extremely improbable 4 consecutive BadSeeds

    // Export 12 & 13: wirehair_v3_encoder_encode_block & wirehair_v3_encoder_detach_input
    std::vector<uint8_t> live_borrowed = msg;
    if (src_policy == WirehairV3Source_BorrowedImmutable && input.Bool()) {
        // Re-init on `live_borrowed` so we can mutate + encode_block() + detach_input() + poison `live_borrowed`!
        if (use_plan) {
            if (wirehair_v3_encoder_init_with_plan(
                    plan, &desc, live_borrowed.data(), &eopts, enc_arena.ptr, enc_arena.len, &enc) != WirehairV3_Success) {
                return Fail(failure, "re-init with plan on live_borrowed failed");
            }
        } else {
            if (wirehair_v3_encoder_init(
                    &desc, live_borrowed.data(), &eopts, enc_arena.ptr, enc_arena.len, &enc) != WirehairV3_Success) {
                return Fail(failure, "re-init on live_borrowed failed");
            }
        }
        live_borrowed[0] ^= 0x3Cu;
        live_borrowed[live_borrowed.size() - 1u] ^= 0xA7u;
        if (wirehair_v3_encoder_encode_block(enc) != WirehairV3_Success) {
            return Fail(failure, "encode_block on BorrowedImmutable failed");
        }
        msg = live_borrowed;
        if (input.Bool()) {
            if (wirehair_v3_encoder_detach_input(enc) != WirehairV3_Success) {
                return Fail(failure, "detach_input failed");
            }
            // Poison detached source buffer to trip ASan/mismatch if any dangling pointer survived!
            std::memset(live_borrowed.data(), 0xDD, live_borrowed.size());
            if (wirehair_v3_encoder_encode_block(enc) != WirehairV3_NotReady) {
                return Fail(failure, "encode_block after detach_input must return NotReady");
            }
        }
    } else if (src_policy != WirehairV3Source_BorrowedImmutable) {
        if (wirehair_v3_encoder_encode_block(enc) != WirehairV3_NotReady) {
            return Fail(failure, "encode_block on detached policy must return NotReady");
        }
        if (wirehair_v3_encoder_detach_input(enc) != WirehairV3_Success) {
            return Fail(failure, "idempotent detach_input failed");
        }
    }

    // Export 16: wirehair_v3_encoder_emit_repair_batch (including >1024 shuffled heapsort & overlap negative test)
    {
        const bool big_batch = (S <= 64u) && ((input.U8() & 7u) == 0u);
        const uint32_t bcnt = big_batch ? 1029u : (1u + (input.U8() % 8u));
        // Allocate +S trailing slack so `rptrs[0] + (S / 2)` stays 100% inside `flat` even when rptrs[0] is slot bcnt-1!
        std::vector<uint8_t> flat((static_cast<size_t>(bcnt) + 1u) * S);
        std::vector<uint32_t> rids(bcnt);
        std::vector<void*> rptrs(bcnt);
        for (uint32_t i = 0u; i < bcnt; ++i) {
            const uint32_t perm = (i * 521u + 17u) % bcnt;
            rids[i] = K + perm;
            rptrs[i] = flat.data() + static_cast<size_t>(perm) * S;
        }
        if (wirehair_v3_encoder_emit_repair_batch(enc, rids.data(), rptrs.data(), bcnt, S) != WirehairV3_Success) {
            return Fail(failure, "disjoint shuffled emit_repair_batch failed");
        }
        std::vector<uint8_t> single(S);
        if (wirehair_v3_encoder_emit_repair(enc, rids[0], single.data(), S, nullptr) != WirehairV3_Success ||
            std::memcmp(single.data(), rptrs[0], S) != 0) {
            return Fail(failure, "emit_repair vs emit_repair_batch mismatch");
        }
        if (bcnt >= 2u) {
            void* saved = rptrs[bcnt - 1u];
            rptrs[bcnt - 1u] = static_cast<uint8_t*>(rptrs[0]) + (S / 2u);
            if (wirehair_v3_encoder_emit_repair_batch(enc, rids.data(), rptrs.data(), bcnt, S) != WirehairV3_InvalidInput) {
                return Fail(failure, "overlapping emit_repair_batch must return InvalidInput");
            }
            rptrs[bcnt - 1u] = saved;
        }
    }

    // Exports 17-24: Decoder stateful op-stream (push_packet, reserve_slot, commit_slot, try_decode, recover, recover_block)
    const uint32_t max_extra = input.U8() % 20u; // 0 -> default 16; 1..19 explicit
    AlignedArena ext_out(static_cast<size_t>(K) * S);

    WirehairV3DecoderOptions dopts{};
    dopts.struct_bytes = sizeof(dopts);
    dopts.options_version = WIREHAIR_V3_API_VERSION;
    dopts.max_extra_repairs = max_extra;
    dopts.isa_override = isa_ov;
    dopts.external_output_buf = use_ext_out ? ext_out.ptr : nullptr;
    dopts.external_output_bytes = use_ext_out ? ext_out.len : 0u;
    dopts.exec = exec_cfg;

    WirehairV3Requirements dreq{};
    if (wirehair_v3_decoder_requirements(&rx_desc, &dopts, &dreq) != WirehairV3_Success) {
        return Fail(failure, "decoder_requirements failed");
    }
    AlignedArena dec_arena(static_cast<size_t>(dreq.arena_bytes));
    WirehairV3Decoder* dec = nullptr;
    if (wirehair_v3_decoder_init(&rx_desc, &dopts, dec_arena.ptr, dec_arena.len, &dec) != WirehairV3_Success || !dec) {
        return Fail(failure, "decoder_init failed");
    }

    struct HeldSlot {
        uint32_t slot;
        void* buf;
        uint32_t cap;
    };
    std::vector<HeldSlot> held_slots;
    std::vector<uint8_t> pkt(S + 8u);
    bool tainted_by_corrupt_packet = false;
    bool solved = false;
    bool decoder_poisoned = false;

    const uint32_t max_ops = std::min<uint32_t>(static_cast<uint32_t>(input.Remaining()) + 8u, K + 48u);
    for (uint32_t step = 0u; step < max_ops; ++step) {
        const uint8_t op = input.U8() % 8u;
        const uint32_t pid = input.Bool()
            ? (static_cast<uint32_t>(input.U16()) % (K + 32u))
            : input.U32();
        const uint32_t exp_pkt_len = (pid + 1u == K) ? final_bytes : S;

        if (op <= 2u) {
            // Honest push_packet (Export 19 & Export 14)
            uint32_t out_len = 0u;
            if (wirehair_v3_encoder_emit_packet(enc, pid, pkt.data(), S, &out_len) != WirehairV3_Success ||
                out_len != exp_pkt_len) {
                return Fail(failure, "encoder_emit_packet failed");
            }
            const WirehairV3Result rc = wirehair_v3_decoder_push_packet(dec, pid, pkt.data(), out_len);
            if (rc == WirehairV3_Success) {
                solved = true;
            } else if (rc == WirehairV3_PoolFull && solved) {
                return Fail(failure, "unexpected PoolFull after solved");
            }
        } else if (op == 3u) {
            // Reserve zero-copy slot (Export 20)
            uint32_t slot_id = 0u, cap = 0u;
            void* buf = nullptr;
            const WirehairV3Result rc = wirehair_v3_decoder_reserve_slot(dec, &slot_id, &buf, &cap);
            if (rc == WirehairV3_Success) {
                if (!buf || cap != S) return Fail(failure, "reserve_slot returned invalid buffer/cap");
                held_slots.push_back({slot_id, buf, cap});
            }
        } else if (op == 4u && !held_slots.empty()) {
            // Commit valid or 0/0 release on a held slot (Export 21)
            const size_t pick = input.U8() % held_slots.size();
            const HeldSlot hs = held_slots[pick];
            held_slots.erase(held_slots.begin() + static_cast<ptrdiff_t>(pick));
            if (input.Bool()) {
                (void)wirehair_v3_decoder_commit_slot(dec, hs.slot, 0u, 0u);
            } else {
                uint32_t out_len = 0u;
                if (wirehair_v3_encoder_emit_packet(enc, pid, hs.buf, hs.cap, &out_len) != WirehairV3_Success) {
                    return Fail(failure, "emit into reserved slot failed");
                }
                const WirehairV3Result rc = wirehair_v3_decoder_commit_slot(dec, hs.slot, pid, out_len);
                if (rc == WirehairV3_Success) solved = true;
            }
        } else if (op == 5u) {
            // Malformed length or conflicting duplicate packet (must never corrupt memory/canaries!)
            uint32_t out_len = 0u;
            if (wirehair_v3_encoder_emit_packet(enc, pid, pkt.data(), S, &out_len) != WirehairV3_Success) {
                return Fail(failure, "emit_packet failed");
            }
            if (input.Bool()) {
                // Wrong length (must be rejected with InvalidSize without tainting honest payloads!)
                const uint32_t bad_len = (out_len > 1u && input.Bool()) ? (out_len - 1u) : (out_len + 1u);
                const WirehairV3Result rc = wirehair_v3_decoder_push_packet(dec, pid, pkt.data(), bad_len);
                if (rc != WirehairV3_InvalidSize && rc != WirehairV3_InvalidInput) {
                    return Fail(failure, "wrong-length push_packet was not rejected");
                }
            } else {
                // P1-R4-02: Capture `was_solved` pre-push; taint iff `!was_solved` and the corrupt
                // packet entered the pool (`Success`, `NeedMore`, or auto-decode preval `InvalidInput`)!
                pkt[0] ^= 0x80u;
                const bool was_solved = solved;
                const WirehairV3Result rc = wirehair_v3_decoder_push_packet(dec, pid, pkt.data(), out_len);
                if (!was_solved &&
                    (rc == WirehairV3_Success || rc == WirehairV3_NeedMore || rc == WirehairV3_InvalidInput)) {
                    tainted_by_corrupt_packet = true;
                }
                if (rc == WirehairV3_Success) solved = true;
            }
        } else if (op == 6u) {
            // Explicit try_decode (Export 22)
            const WirehairV3Result rc = wirehair_v3_decoder_try_decode(dec);
            if (rc == WirehairV3_Success) {
                solved = true;
            } else if (rc == WirehairV3_PoolFull) {
                decoder_poisoned = true;
            }
        } else {
            // Early / post-solve recover probe (Export 23)
            uint64_t dummy = 0u;
            uint8_t tiny[8];
            const WirehairV3Result rc = wirehair_v3_decoder_recover(dec, tiny, sizeof(tiny), &dummy);
            if (!solved && !decoder_poisoned && rc != WirehairV3_NotReady && rc != WirehairV3_BufferTooSmall) {
                return Fail(failure, "recover before decode returned unexpected status");
            }
        }
    }

    // Release any remaining uncommitted reserved slots
    for (size_t i = 0u; i < held_slots.size(); ++i) {
        (void)wirehair_v3_decoder_commit_slot(dec, held_slots[i].slot, 0u, 0u);
    }

    // P1-R3-04: `commit_slot` stages packets without auto-solving when < K+extra or filling the pool,
    // so run `try_decode` after releasing held reservations (and again if `push_packet` hits `PoolFull`)!
    if (!tainted_by_corrupt_packet && !decoder_poisoned) {
        if (!solved) {
            const WirehairV3Result trc = wirehair_v3_decoder_try_decode(dec);
            if (trc == WirehairV3_Success) {
                solved = true;
            } else if (trc != WirehairV3_NeedMore) {
                return Fail(failure, "unexpected try_decode status on honest pre-completion pool");
            }
        }
        uint32_t rid = K + 100u;
        for (uint32_t extra = 0u; !solved && extra < K + 16u; ++extra, ++rid) {
            if (wirehair_v3_encoder_emit_repair(enc, rid, pkt.data(), S, nullptr) != WirehairV3_Success) {
                return Fail(failure, "completion emit_repair failed");
            }
            const WirehairV3Result rc = wirehair_v3_decoder_push_packet(dec, rid, pkt.data(), S);
            if (rc == WirehairV3_Success) {
                solved = true;
            } else if (rc == WirehairV3_PoolFull) {
                const WirehairV3Result trc = wirehair_v3_decoder_try_decode(dec);
                if (trc == WirehairV3_Success) {
                    solved = true;
                }
                break;
            } else if (rc != WirehairV3_NeedMore) {
                return Fail(failure, "unexpected status during honest completion");
            }
        }
        if (solved) {
            if (!VerifyDecodedOutput(dec, msg, K, S, use_ext_out ? &ext_out : nullptr, failure)) {
                return false;
            }
        }
    }

    if (!plan_arena.canaries_intact() || !enc_arena.canaries_intact() ||
        !dec_arena.canaries_intact() || !ext_out.canaries_intact()) {
        return Fail(failure, "64-byte arena guard canary corrupted");
    }
    return true;
}

} // namespace

#if defined(WIREHAIR_ENABLE_LIBFUZZER)
extern "C" int LLVMFuzzerTestOneInput(const uint8_t* data, size_t size)
{
    wirehair_v3::fuzz::RunCoverageGuidedCaseOrAbort(
        WIREHAIR_FUZZ_TARGET_NAME, FuzzV3StatefulCase, data, size);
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
        FuzzV3StatefulCase);
}
#endif
