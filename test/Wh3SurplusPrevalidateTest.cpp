// Wirehair V3 Surplus Prevalidation, Genuine Systematic-Reservation, Same-Decoder Recovery,
// Pc32, Tail, Multi-ISA (x86-64 & ARM64) & Concurrency Regression Suite.
// Compiles cleanly with -fno-exceptions -fno-rtti -Wall -Wextra -Werror.

#include <wirehair/wirehair_v3.h>
#include "../codec/v3/wh3_internal.hpp"
#include "../codec/v3/wh3_kernels.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <thread>
#include <type_traits>
#include <vector>

static_assert(sizeof(wirehair::v3::Wh3SparseStripPlanU16) == wirehair::v3::kExpectedWh3StripPlanBytes);
static_assert(sizeof(wirehair::v3::Wh3SparseStripPlanU32) == wirehair::v3::kExpectedWh3StripPlanBytes);
static_assert(std::is_trivial_v<wirehair::v3::Wh3SparseStripPlanU16>);
static_assert(std::is_trivial_v<wirehair::v3::Wh3SparseStripPlanU32>);

static void require_true(bool cond, const char* msg, int line) noexcept {
    if (!cond) {
        std::fprintf(stderr, "FAIL [Wh3SurplusPrevalidateTest:%d]: %s\n", line, msg);
        std::abort();
    }
}
#define REQ(cond) require_true((cond), #cond, __LINE__)

struct AlignedBuf {
    void*    raw = nullptr;
    uint8_t* ptr = nullptr;
    size_t   len = 0u;

    explicit AlignedBuf(size_t bytes) noexcept : len(bytes) {
        const size_t alloc_bytes = (bytes == 0u) ? 64u : bytes;
        raw = std::malloc(alloc_bytes + 64u);
        REQ(raw != nullptr);
        const uintptr_t u = (reinterpret_cast<uintptr_t>(raw) + 63u) & ~uintptr_t{63u};
        ptr = reinterpret_cast<uint8_t*>(u);
    }
    ~AlignedBuf() noexcept { std::free(raw); }
    AlignedBuf(const AlignedBuf&) = delete;
    AlignedBuf& operator=(const AlignedBuf&) = delete;
};

static void run_case_for_isa(WirehairV3IsaOverride isa, uint32_t K, uint32_t S, uint32_t surplus, uint32_t seed) {
    const uint64_t msg_bytes = static_cast<uint64_t>(K) * S - ((S > 15u && (seed & 1u)) ? 3u : 0u);
    const uint32_t final_S = static_cast<uint32_t>(msg_bytes - static_cast<uint64_t>(K - 1u) * S);

    std::vector<uint8_t> src(static_cast<size_t>(msg_bytes));
    std::mt19937_64 rng(0x9E3779B97F4A7C15ULL ^ (static_cast<uint64_t>(seed) << 16u) ^ (K * 131u) ^ S);
    for (size_t i = 0; i < src.size(); ++i) src[i] = static_cast<uint8_t>(rng());

    WirehairV3Descriptor desc{};
    REQ(wirehair_v3_descriptor_init(&desc, 0, msg_bytes, S, seed) == WirehairV3_Success);

    WirehairV3EncoderOptions eopts{};
    eopts.struct_bytes = sizeof(eopts);
    eopts.options_version = WIREHAIR_V3_API_VERSION;
    eopts.isa_override = isa;

    WirehairV3Requirements ereq{};
    REQ(wirehair_v3_encoder_requirements(&desc, &eopts, &ereq) == WirehairV3_Success);
    AlignedBuf earena(ereq.arena_bytes);
    WirehairV3Encoder* enc = nullptr;
    REQ(wirehair_v3_encoder_init(&desc, src.data(), &eopts, earena.ptr, ereq.arena_bytes, &enc) == WirehairV3_Success);

    const uint32_t total_N = K + surplus;
    std::vector<uint32_t> order(K);
    for (uint32_t i = 0; i < K; ++i) order[i] = i;
    std::shuffle(order.begin(), order.end(), rng);
    const uint32_t n_drop = std::min<uint32_t>(K, 1u + static_cast<uint32_t>(rng() % std::max<uint32_t>(1u, K / 4u)));
    const uint32_t n_sys_keep = K - n_drop;
    std::vector<uint32_t> dropped_sys(order.begin() + n_sys_keep, order.end());
    order.resize(n_sys_keep);
    for (uint32_t r = 0; r < n_drop + surplus; ++r) {
        order.push_back(K + r * 2u + (seed % 5u));
    }
    std::shuffle(order.begin(), order.end(), rng);
    REQ(order.size() == total_N);

    std::vector<uint8_t> pkts(static_cast<size_t>(total_N) * S);
    for (uint32_t i = 0; i < total_N; ++i) {
        const uint32_t id = order[i];
        uint8_t* dst = pkts.data() + static_cast<size_t>(i) * S;
        if (id < K) {
            const uint32_t plen = (id == K - 1u) ? final_S : S;
            std::memcpy(dst, src.data() + static_cast<size_t>(id) * S, plen);
        } else {
            uint32_t out_b = 0u;
            REQ(wirehair_v3_encoder_emit_repair(enc, id, dst, S, &out_b) == WirehairV3_Success);
            REQ(out_b == S);
        }
    }
    auto pkt_len_of = [&](uint32_t id) -> uint32_t {
        return (id == K - 1u) ? final_S : S;
    };

    const std::array<size_t, 3> fault_offsets = {
        size_t{0u},
        std::min<size_t>(64u, S - 1u),
        static_cast<size_t>(S - 1u)
    };

    for (int mode = 0; mode < 4; ++mode) {
        if (mode < 3 && surplus == 0u) continue;

        std::vector<uint8_t> ext_buf(static_cast<size_t>(K) * S, 0x5Au);
        WirehairV3DecoderOptions dopts{};
        dopts.struct_bytes = sizeof(dopts);
        dopts.options_version = WIREHAIR_V3_API_VERSION;
        dopts.max_extra_repairs = std::max<uint32_t>(16u, n_drop + surplus + 4u);
        dopts.isa_override = isa;
        dopts.external_output_buf = ext_buf.data();
        dopts.external_output_bytes = ext_buf.size();

        WirehairV3Requirements dreq{};
        REQ(wirehair_v3_decoder_requirements(&desc, &dopts, &dreq) == WirehairV3_Success);
        AlignedBuf darena(dreq.arena_bytes);
        WirehairV3Decoder* dec = nullptr;
        REQ(wirehair_v3_decoder_init(&desc, &dopts, darena.ptr, dreq.arena_bytes, &dec) == WirehairV3_Success);

        // Genuinely reserve a systematic slot (< K, reserved_sys_count == 1) by exhausting extra slots first,
        // reserving 1 systematic slot, and releasing the extra slots via commit_slot(0, 0)!
        const bool hold_sys_slot = ((seed & 1u) != 0u);
        uint32_t held_slot = K, held_cap = 0u;
        void* held_ptr = nullptr;
        if (hold_sys_slot) {
            std::vector<uint32_t> tmp_extra(dopts.max_extra_repairs);
            for (uint32_t e = 0; e < dopts.max_extra_repairs; ++e) {
                uint32_t c_e = 0u; void* p_e = nullptr;
                REQ(wirehair_v3_decoder_reserve_slot(dec, &tmp_extra[e], &p_e, &c_e) == WirehairV3_Success);
                REQ(tmp_extra[e] >= K);
            }
            REQ(wirehair_v3_decoder_reserve_slot(dec, &held_slot, &held_ptr, &held_cap) == WirehairV3_Success);
            REQ(held_slot < K && held_cap >= S);
            std::memset(held_ptr, 0xA7u, S);
            for (uint32_t e = 0; e < dopts.max_extra_repairs; ++e) {
                REQ(wirehair_v3_decoder_commit_slot(dec, tmp_extra[e], 0u, 0u) == WirehairV3_InvalidSize);
            }
            const auto* d0 = reinterpret_cast<const wirehair::v3::Wh3DecoderBase*>(dec);
            REQ(d0->reserved_sys_count == 1u);
        }

        int corrupt_pos = -1;
        for (int i = static_cast<int>(total_N) - 1; i >= 0; --i) {
            if (order[static_cast<size_t>(i)] >= K) { corrupt_pos = i; break; }
        }
        REQ(corrupt_pos >= 0);

        std::vector<std::vector<uint8_t>> staged_expected(total_N);
        for (uint32_t i = 0; i < total_N; ++i) {
            const uint32_t id = order[i];
            const uint32_t plen = pkt_len_of(id);
            uint32_t slot = 0u, cap = 0u;
            void* dst = nullptr;
            REQ(wirehair_v3_decoder_reserve_slot(dec, &slot, &dst, &cap) == WirehairV3_Success);
            REQ(cap >= plen);
            std::memcpy(dst, pkts.data() + static_cast<size_t>(i) * S, plen);
            if (mode < 3 && static_cast<int>(i) == corrupt_pos) {
                static_cast<uint8_t*>(dst)[fault_offsets[static_cast<size_t>(mode)]] ^= 0x01u;
            }
            staged_expected[i].assign(static_cast<const uint8_t*>(dst), static_cast<const uint8_t*>(dst) + plen);
            REQ(wirehair_v3_decoder_commit_slot(dec, slot, id, plen) == WirehairV3_NeedMore);
        }

        const std::vector<uint8_t> ext_before = ext_buf;
        const WirehairV3Result dres = wirehair_v3_decoder_try_decode(dec);
        if (mode < 3) {
            REQ(dres == WirehairV3_InvalidInput);
            REQ(ext_buf == ext_before);
            if (hold_sys_slot) {
                for (uint32_t b = 0; b < S; ++b) {
                    REQ(static_cast<const uint8_t*>(held_ptr)[b] == 0xA7u);
                }
            }
            const auto* d0 = reinterpret_cast<const wirehair::v3::Wh3DecoderBase*>(dec);
            for (uint32_t i = 0; i < total_N; ++i) {
                const uint32_t sl = d0->get_rx_slot(i);
                const uint8_t* auth = (sl < K)
                    ? (d0->output_blocks + static_cast<size_t>(sl) * S)
                    : (d0->extra_blocks  + static_cast<size_t>(sl - K) * S);
                REQ(std::memcmp(auth, staged_expected[i].data(), staged_expected[i].size()) == 0);
            }

            // Same-decoder recovery after rejection: release any held systematic slot, push the missing
            // systematic packets onto the SAME decoder (testing intact rebuilt FSM hash/slot table!), and verify exact recovery!
            if (hold_sys_slot) {
                REQ(wirehair_v3_decoder_commit_slot(dec, held_slot, 0u, 0u) == WirehairV3_InvalidSize);
            }
            WirehairV3Result last_r = WirehairV3_NeedMore;
            for (uint32_t mid : dropped_sys) {
                const uint32_t mlen = pkt_len_of(mid);
                last_r = wirehair_v3_decoder_push_packet(dec, mid, src.data() + static_cast<size_t>(mid) * S, mlen);
            }
            if (last_r == WirehairV3_NeedMore) {
                last_r = wirehair_v3_decoder_try_decode(dec);
            }
            REQ(last_r == WirehairV3_Success);
            std::vector<uint8_t> out(static_cast<size_t>(msg_bytes));
            uint64_t rec_b = 0ULL;
            REQ(wirehair_v3_decoder_recover(dec, out.data(), out.size(), &rec_b) == WirehairV3_Success);
            REQ(rec_b == msg_bytes && out == src);
        } else {
            REQ(dres == WirehairV3_Success);
            if (hold_sys_slot) {
                for (uint32_t b = 0; b < S; ++b) {
                    REQ(static_cast<const uint8_t*>(held_ptr)[b] == 0xA7u);
                }
            }
            std::vector<uint8_t> out(static_cast<size_t>(msg_bytes));
            uint64_t rec_b = 0ULL;
            REQ(wirehair_v3_decoder_recover(dec, out.data(), out.size(), &rec_b) == WirehairV3_Success);
            REQ(rec_b == msg_bytes && out == src);
        }
    }
}

static void run_pc32_surplus_check() {
    // Representative Pc32 (K = 64,064 > 64,000 -> u32 ColIdx!) surplus +2 clean recovery & corrupted rejection
    constexpr uint32_t K = 64064u, S = 64u, surp = 2u;
    const uint64_t msg_bytes = static_cast<uint64_t>(K) * S;
    std::vector<uint8_t> src(static_cast<size_t>(msg_bytes));
    for (size_t i = 0; i < src.size(); ++i) src[i] = static_cast<uint8_t>((i * 1315423911ULL) >> 16u);

    WirehairV3Descriptor desc{};
    REQ(wirehair_v3_descriptor_init(&desc, 0, msg_bytes, S, 0x32C0DEu) == WirehairV3_Success);
    WirehairV3Requirements ereq{};
    REQ(wirehair_v3_encoder_requirements(&desc, nullptr, &ereq) == WirehairV3_Success);
    AlignedBuf earena(ereq.arena_bytes);
    WirehairV3Encoder* enc = nullptr;
    REQ(wirehair_v3_encoder_init(&desc, src.data(), nullptr, earena.ptr, ereq.arena_bytes, &enc) == WirehairV3_Success);

    constexpr uint32_t drop = 8u;
    std::vector<uint8_t> reps((drop + surp) * S);
    for (uint32_t r = 0; r < drop + surp; ++r) {
        uint32_t ob = 0u;
        REQ(wirehair_v3_encoder_emit_repair(enc, K + r, reps.data() + static_cast<size_t>(r) * S, S, &ob) == WirehairV3_Success);
        REQ(ob == S);
    }
    for (int corrupt = 0; corrupt < 2; ++corrupt) {
        WirehairV3DecoderOptions dopts{};
        dopts.struct_bytes = sizeof(dopts);
        dopts.options_version = WIREHAIR_V3_API_VERSION;
        dopts.max_extra_repairs = 16u;
        WirehairV3Requirements dreq{};
        REQ(wirehair_v3_decoder_requirements(&desc, &dopts, &dreq) == WirehairV3_Success);
        AlignedBuf darena(dreq.arena_bytes);
        WirehairV3Decoder* dec = nullptr;
        REQ(wirehair_v3_decoder_init(&desc, &dopts, darena.ptr, dreq.arena_bytes, &dec) == WirehairV3_Success);

        for (uint32_t id = drop; id < K; ++id) {
            REQ(wirehair_v3_decoder_push_packet(dec, id, src.data() + static_cast<size_t>(id) * S, S) == WirehairV3_NeedMore);
        }
        for (uint32_t r = 0; r < drop + surp; ++r) {
            uint32_t sl = 0u, cap = 0u; void* dst = nullptr;
            REQ(wirehair_v3_decoder_reserve_slot(dec, &sl, &dst, &cap) == WirehairV3_Success);
            std::memcpy(dst, reps.data() + static_cast<size_t>(r) * S, S);
            if (corrupt == 1 && r == drop + surp - 1u) {
                static_cast<uint8_t*>(dst)[S - 1u] ^= 0x40u;
            }
            REQ(wirehair_v3_decoder_commit_slot(dec, sl, K + r, S) == WirehairV3_NeedMore);
        }
        const WirehairV3Result dr = wirehair_v3_decoder_try_decode(dec);
        if (corrupt == 1) {
            REQ(dr == WirehairV3_InvalidInput);
        } else {
            REQ(dr == WirehairV3_Success);
            std::vector<uint8_t> out(static_cast<size_t>(msg_bytes));
            uint64_t rb = 0ULL;
            REQ(wirehair_v3_decoder_recover(dec, out.data(), out.size(), &rb) == WirehairV3_Success);
            REQ(rb == msg_bytes && out == src);
        }
    }
}


static void two_worker_parallel_for(void*, uint32_t task_count, WirehairV3TaskFn task_fn, void* task_ctx) {
    if (task_count == 0u) return;
    if (task_count == 1u) {
        task_fn(task_ctx, 0u);
        return;
    }
    std::atomic<uint32_t> next_idx{0u};
    auto worker = [&]() {
        for (;;) {
            const uint32_t idx = next_idx.fetch_add(1u, std::memory_order_relaxed);
            if (idx >= task_count) break;
            task_fn(task_ctx, idx);
        }
    };
    std::thread helper(worker);
    worker();
    helper.join();
}

static void run_wide_grouped_2worker_surplus_check() {
    // S = 17,000 B (266 strips > 256 ARM grouping threshold, including a partial 36 B final strip)
    // with a real 2-worker parallel executor across surplus rejection + clean recovery.
    constexpr uint32_t K = 64u, S = 17000u, surp = 2u, drop = 6u;
    const uint64_t msg_bytes = static_cast<uint64_t>(K) * S - 19u;
    const uint32_t final_S = static_cast<uint32_t>(msg_bytes - static_cast<uint64_t>(K - 1u) * S);

    std::vector<uint8_t> src(static_cast<size_t>(msg_bytes));
    for (size_t i = 0; i < src.size(); ++i) src[i] = static_cast<uint8_t>((i * 2654435761ULL) >> 16u);

    WirehairV3Descriptor desc{};
    REQ(wirehair_v3_descriptor_init(&desc, 0, msg_bytes, S, 0x266A64u) == WirehairV3_Success);

    WirehairV3EncoderOptions eopts{};
    eopts.struct_bytes = sizeof(eopts);
    eopts.options_version = WIREHAIR_V3_API_VERSION;
    eopts.exec.parallel_for = &two_worker_parallel_for;
    eopts.exec.max_workers = 2u;

    WirehairV3Requirements ereq{};
    REQ(wirehair_v3_encoder_requirements(&desc, &eopts, &ereq) == WirehairV3_Success);
    AlignedBuf earena(ereq.arena_bytes);
    WirehairV3Encoder* enc = nullptr;
    REQ(wirehair_v3_encoder_init(&desc, src.data(), &eopts, earena.ptr, ereq.arena_bytes, &enc) == WirehairV3_Success);

    std::vector<uint8_t> reps(static_cast<size_t>(drop + surp) * S);
    for (uint32_t r = 0; r < drop + surp; ++r) {
        uint32_t ob = 0u;
        REQ(wirehair_v3_encoder_emit_repair(enc, K + r, reps.data() + static_cast<size_t>(r) * S, S, &ob) == WirehairV3_Success);
        REQ(ob == S);
    }

    for (int corrupt = 0; corrupt < 2; ++corrupt) {
        WirehairV3DecoderOptions dopts{};
        dopts.struct_bytes = sizeof(dopts);
        dopts.options_version = WIREHAIR_V3_API_VERSION;
        dopts.max_extra_repairs = 16u;
        dopts.exec.parallel_for = &two_worker_parallel_for;
        dopts.exec.max_workers = 2u;

        WirehairV3Requirements dreq{};
        REQ(wirehair_v3_decoder_requirements(&desc, &dopts, &dreq) == WirehairV3_Success);
        AlignedBuf darena(dreq.arena_bytes);
        WirehairV3Decoder* dec = nullptr;
        REQ(wirehair_v3_decoder_init(&desc, &dopts, darena.ptr, dreq.arena_bytes, &dec) == WirehairV3_Success);

        for (uint32_t id = drop; id < K; ++id) {
            const uint32_t plen = (id == K - 1u) ? final_S : S;
            REQ(wirehair_v3_decoder_push_packet(dec, id, src.data() + static_cast<size_t>(id) * S, plen) == WirehairV3_NeedMore);
        }
        for (uint32_t r = 0; r < drop + surp; ++r) {
            uint32_t sl = 0u, cap = 0u; void* dst = nullptr;
            REQ(wirehair_v3_decoder_reserve_slot(dec, &sl, &dst, &cap) == WirehairV3_Success);
            std::memcpy(dst, reps.data() + static_cast<size_t>(r) * S, S);
            if (corrupt == 1 && r == drop + surp - 1u) {
                static_cast<uint8_t*>(dst)[S - 7u] ^= 0x80u; // corrupt inside partial final strip!
            }
            REQ(wirehair_v3_decoder_commit_slot(dec, sl, K + r, S) == WirehairV3_NeedMore);
        }
        const WirehairV3Result dr = wirehair_v3_decoder_try_decode(dec);
        if (corrupt == 1) {
            REQ(dr == WirehairV3_InvalidInput);
        } else {
            REQ(dr == WirehairV3_Success);
            std::vector<uint8_t> out(static_cast<size_t>(msg_bytes));
            uint64_t rb = 0ULL;
            REQ(wirehair_v3_decoder_recover(dec, out.data(), out.size(), &rb) == WirehairV3_Success);
            REQ(rb == msg_bytes && out == src);
        }
    }
}

int main() {
#if defined(__x86_64__) || defined(_M_X64)
    const std::array<WirehairV3IsaOverride, 7> isas = {{
        WirehairV3Isa_Auto,
        WirehairV3Isa_Scalar,
        WirehairV3Isa_SSSE3,
        WirehairV3Isa_AVX2,
        WirehairV3Isa_AVX2_GFNI,
        WirehairV3Isa_AVX512,
        WirehairV3Isa_AVX512_GFNI,
    }};
#elif defined(__aarch64__) || defined(_M_ARM64)
    const std::array<WirehairV3IsaOverride, 4> isas = {{
        WirehairV3Isa_Auto,
        WirehairV3Isa_Scalar,
        WirehairV3Isa_NEON,
        WirehairV3Isa_NEON_PMULL,
    }};
#else
    const std::array<WirehairV3IsaOverride, 2> isas = {{
        WirehairV3Isa_Auto,
        WirehairV3Isa_Scalar,
    }};
#endif

    uint32_t seed = 7001u;
    for (WirehairV3IsaOverride isa : isas) {
        for (uint32_t S : {7u, 9u, 11u, 13u, 14u, 64u, 512u, 1408u, 1410u, 1500u}) {
            for (uint32_t surp : {0u, 1u, 2u, 4u}) {
                run_case_for_isa(isa, 64u, S, surp, ++seed);
                run_case_for_isa(isa, 256u, S, surp, ++seed);
            }
        }
    }
    for (uint32_t surp : {0u, 1u, 2u, 3u, 4u, 8u}) {
        run_case_for_isa(WirehairV3Isa_Auto, 1024u, 1408u, surp, ++seed);
        run_case_for_isa(WirehairV3Isa_Auto, 256u,  8192u, surp, ++seed);
    }

    run_pc32_surplus_check();
    run_wide_grouped_2worker_surplus_check();

    std::atomic<uint32_t> ok_threads{0u};
    std::vector<std::thread> pool;
    for (uint32_t t = 0; t < 8u; ++t) {
        pool.emplace_back([t, &ok_threads]() {
            for (uint32_t iter = 0; iter < 10u; ++iter) {
                const uint32_t s_len = (iter % 3u == 0u) ? 64u : ((iter % 3u == 1u) ? 1408u : 1500u);
                run_case_for_isa(WirehairV3Isa_Auto, 256u, s_len, 1u + (iter % 4u), 99000u + t * 100u + iter);
            }
            ok_threads.fetch_add(1u, std::memory_order_relaxed);
        });
    }
    for (auto& th : pool) th.join();
    REQ(ok_threads.load() == 8u);

    std::puts("PASS: Wh3SurplusPrevalidateTest (exact-K, K+1..K+8, genuine systematic reservation, same-decoder recovery, Pc32, 7..8192B tails, all ISAs, 8T concurrency)");
    return 0;
}
