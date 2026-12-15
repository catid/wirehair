#include <wirehair/wirehair.h>
#include <wirehair/wirehair_v3.h>

#include <atomic>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <malloc.h>
#include <new>
#include <pthread.h>
#include <thread>
#include <vector>

#if defined(__has_feature)
# if __has_feature(address_sanitizer) || __has_feature(thread_sanitizer)
#  define WH3_TEST_SANITIZED 1
# endif
#endif
#if defined(__SANITIZE_ADDRESS__) || defined(__SANITIZE_THREAD__)
# define WH3_TEST_SANITIZED 1
#endif

#define WH3_REQUIRE(expr)                                                                   \
    do {                                                                                    \
        if (!(expr)) {                                                                      \
            std::fprintf(stderr, "WH3_REQUIRE failed at %s:%d: %s\n", __FILE__, __LINE__, #expr); \
            std::abort();                                                                   \
        }                                                                                   \
    } while (0)

#ifndef WH3_TEST_SANITIZED
static std::atomic<uint64_t> g_cpp_new_count{0};
static thread_local bool     g_track_hot_alloc = false;

void* operator new(std::size_t sz) {
    if (g_track_hot_alloc) g_cpp_new_count.fetch_add(1, std::memory_order_relaxed);
    void* p = std::malloc(sz ? sz : 1u);
    if (!p) throw std::bad_alloc();
    return p;
}
void* operator new[](std::size_t sz) {
    if (g_track_hot_alloc) g_cpp_new_count.fetch_add(1, std::memory_order_relaxed);
    void* p = std::malloc(sz ? sz : 1u);
    if (!p) throw std::bad_alloc();
    return p;
}
void operator delete(void* p) noexcept { std::free(p); }
void operator delete[](void* p) noexcept { std::free(p); }
void operator delete(void* p, std::size_t) noexcept { std::free(p); }
void operator delete[](void* p, std::size_t) noexcept { std::free(p); }
#endif

namespace {

__extension__ using test_u128 = unsigned __int128;

struct AlignedBuf {
    void*    raw = nullptr;
    uint8_t* ptr = nullptr;
    size_t   len = 0;

    explicit AlignedBuf(size_t bytes) : len(bytes) {
        if (bytes > 0) {
            raw = std::malloc(bytes + 64u);
            if (!raw) {
                std::fprintf(stderr, "OOM allocating %zu bytes\n", bytes);
                std::abort();
            }
            const uintptr_t u = (reinterpret_cast<uintptr_t>(raw) + 63u) & ~uintptr_t(63u);
            ptr = reinterpret_cast<uint8_t*>(u);
        }
    }
    ~AlignedBuf() { std::free(raw); }
    AlignedBuf(const AlignedBuf&) = delete;
    AlignedBuf& operator=(const AlignedBuf&) = delete;
};

struct SimpleThreadPool {
    uint32_t n_threads;
    explicit SimpleThreadPool(uint32_t n) : n_threads(n) {}

    static void parallel_for_cb(void* ctx, uint32_t task_count, WirehairV3TaskFn fn, void* task_ctx) {
        auto* self = static_cast<SimpleThreadPool*>(ctx);
        const uint32_t W = (task_count < self->n_threads) ? task_count : self->n_threads;
        if (W <= 1u) {
            for (uint32_t i = 0; i < task_count; ++i) fn(task_ctx, i);
            return;
        }
        std::atomic<uint32_t> next_idx{0u};
        std::vector<std::thread> workers;
        workers.reserve(W - 1u);
        auto run_loop = [&]() {
            for (;;) {
                const uint32_t idx = next_idx.fetch_add(1u, std::memory_order_relaxed);
                if (idx >= task_count) break;
                fn(task_ctx, idx);
            }
        };
        for (uint32_t w = 1u; w < W; ++w) workers.emplace_back(run_loop);
        run_loop();
        for (auto& th : workers) th.join();
    }

    WirehairV3Exec make_exec() {
        WirehairV3Exec ex{};
        ex.parallel_for = parallel_for_cb;
        ex.exec_ctx     = this;
        ex.max_workers  = n_threads;
        ex.reserved     = 0u;
        return ex;
    }
};

void fill_pattern(uint8_t* buf, size_t len, uint64_t seed) {
    uint64_t s = seed ^ 0x9E3779B97F4A7C15ULL;
    size_t i = 0;
    for (; i + 8 <= len; i += 8) {
        s += 0xBF58476D1CE4E5B9ULL;
        uint64_t z = (s ^ (s >> 30)) * 0x94D049BB133111EBULL;
        z ^= (z >> 31);
        std::memcpy(buf + i, &z, 8);
    }
    for (; i < len; ++i) {
        buf[i] = static_cast<uint8_t>((i * 73u + seed) & 0xFFu);
    }
}

enum class DropMode {
    IID_LOSS_PCT,
    CONTIGUOUS_BURST,
    ECMP_STRIDE
};

void run_roundtrip_case(
    uint32_t K,
    uint32_t S,
    uint32_t final_S,
    DropMode mode,
    uint32_t param,
    uint32_t extra_ovh,
    uint32_t seed,
    uint32_t id_offset = 0u,
    WirehairV3IsaOverride enc_isa = WirehairV3Isa_Auto,
    WirehairV3IsaOverride dec_isa = WirehairV3Isa_Auto,
    WirehairV3Exec* opt_exec = nullptr,
    bool use_external_out = true)
{
    const uint64_t msg_bytes = static_cast<uint64_t>(K - 1u) * S + final_S;
    AlignedBuf msg(static_cast<size_t>(msg_bytes));
    AlignedBuf out(static_cast<size_t>(K) * S);
    fill_pattern(msg.ptr, static_cast<size_t>(msg_bytes), (static_cast<uint64_t>(K) << 32) ^ S ^ seed);
    std::memset(out.ptr, 0xCC, static_cast<size_t>(K) * S);

    WirehairV3Descriptor desc{};
    WirehairV3Result r = wirehair_v3_descriptor_init(&desc, 0ULL, msg_bytes, S, seed);
    WH3_REQUIRE(r == WirehairV3_Success);

    uint8_t wire32[32];
    WH3_REQUIRE(wirehair_v3_descriptor_serialize(&desc, wire32, sizeof(wire32)) == WirehairV3_Success);
    WirehairV3Descriptor desc2{};
    WH3_REQUIRE(wirehair_v3_descriptor_validate(wire32, sizeof(wire32), &desc2) == WirehairV3_Success);

    WirehairV3EncoderOptions eopts{};
    eopts.struct_bytes    = sizeof(eopts);
    eopts.options_version = WIREHAIR_V3_API_VERSION;
    eopts.source_policy   = WirehairV3Source_BorrowedImmutable;
    eopts.isa_override    = enc_isa;
    if (opt_exec) eopts.exec = *opt_exec;

    WirehairV3DecoderOptions dopts{};
    dopts.struct_bytes          = sizeof(dopts);
    dopts.options_version       = WIREHAIR_V3_API_VERSION;
    dopts.max_extra_repairs     = 32u;
    dopts.isa_override          = dec_isa;
    if (use_external_out) {
        dopts.external_output_buf   = out.ptr;
        dopts.external_output_bytes = static_cast<uint64_t>(K) * S;
    }
    if (opt_exec) dopts.exec = *opt_exec;

    WirehairV3Requirements ereq{}, dreq{};
    WH3_REQUIRE(wirehair_v3_encoder_requirements(&desc2, &eopts, &ereq) == WirehairV3_Success);
    WH3_REQUIRE(wirehair_v3_decoder_requirements(&desc2, &dopts, &dreq) == WirehairV3_Success);
    WH3_REQUIRE(ereq.block_count == K && dreq.block_count == K);

    AlignedBuf earena(static_cast<size_t>(ereq.arena_bytes));
    AlignedBuf darena(static_cast<size_t>(dreq.arena_bytes));
    AlignedBuf pkt(S);

#ifndef WH3_TEST_SANITIZED
    const uint64_t new_before = g_cpp_new_count.load();
    const struct mallinfo2 mi_before = mallinfo2();
    g_track_hot_alloc = (opt_exec == nullptr);
#endif

    WirehairV3Encoder* enc = nullptr;
    WirehairV3Decoder* dec = nullptr;
    WirehairV3Result ei_res = wirehair_v3_encoder_init(&desc2, msg.ptr, &eopts, earena.ptr, earena.len, &enc);
    if (ei_res != WirehairV3_Success) {
        std::fprintf(stderr, "encoder_init failed: K=%u S=%u seed=0x%x res=%d\n", K, S, seed, static_cast<int>(ei_res));
    }
    WH3_REQUIRE(ei_res == WirehairV3_Success);
    WH3_REQUIRE(wirehair_v3_decoder_init(&desc2, &dopts, darena.ptr, darena.len, &dec) == WirehairV3_Success);

    uint64_t rng = (static_cast<uint64_t>(seed) << 1) | 1ULL;
    auto next_u32 = [&](uint32_t mod) -> uint32_t {
        rng = rng * 6364136223846793005ULL + 1442695040888963407ULL;
        return static_cast<uint32_t>((static_cast<test_u128>(rng) * mod) >> 64);
    };

    const uint32_t burst_start = (K / 5u) + 67u;
    const uint32_t burst_end   = burst_start + param;

    uint32_t accepted = 0u;
    const uint32_t target_before_try = K + extra_ovh;
    bool solved = false;
    uint32_t cur_id = 0u;

    while (!solved) {
        uint32_t pid = cur_id++;
        if (pid >= K && id_offset > 0u) {
            pid += id_offset;
        }
        bool drop = false;
        if (mode == DropMode::IID_LOSS_PCT) {
            if (param == 0u) {
                drop = false;
            } else if (param >= 100u) {
                drop = (pid < K);
            } else if (pid < K) {
                drop = (next_u32(100u) < param);
            } else {
                drop = (next_u32(100u) < (param / 2u));
            }
        } else if (mode == DropMode::CONTIGUOUS_BURST) {
            drop = (pid >= burst_start && pid < burst_end);
        } else {
            const uint32_t st = (param >= 2u) ? param : 2u;
            const uint32_t keep = st / 2u;
            drop = ((pid % st) >= keep);
        }
        if (drop) continue;

        uint32_t plen = 0u;
        WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, pid, pkt.ptr, S, &plen) == WirehairV3_Success);

        uint32_t slot = 0u, cap = 0u;
        void* sbuf = nullptr;
        WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &slot, &sbuf, &cap) == WirehairV3_Success);
        WH3_REQUIRE(cap >= plen);
        std::memcpy(sbuf, pkt.ptr, plen);
        r = wirehair_v3_decoder_commit_slot(dec, slot, pid, plen);
        if (r == WirehairV3_Success) {
            solved = true;
            break;
        }
        WH3_REQUIRE(r == WirehairV3_NeedMore);
        ++accepted;

        if (accepted >= target_before_try) {
            r = wirehair_v3_decoder_try_decode(dec);
            if (r == WirehairV3_Success) {
                solved = true;
                break;
            }
            WH3_REQUIRE(r == WirehairV3_NeedMore);
            WH3_REQUIRE(accepted < K + 12u);
        }
    }

    uint64_t rec_bytes = 0ULL;
    WH3_REQUIRE(wirehair_v3_decoder_recover(dec, out.ptr, static_cast<uint64_t>(K) * S, &rec_bytes) == WirehairV3_Success);
    WH3_REQUIRE(rec_bytes == msg_bytes);

#ifndef WH3_TEST_SANITIZED
    if (opt_exec == nullptr) {
        g_track_hot_alloc = false;
        const uint64_t new_after = g_cpp_new_count.load();
        const struct mallinfo2 mi_after = mallinfo2();
        if (new_after != new_before || mi_after.uordblks != mi_before.uordblks) {
            std::fprintf(stderr, "HOT ALLOC VIOLATION: new_delta=%llu heap_delta=%zd\n",
                         static_cast<unsigned long long>(new_after - new_before),
                         static_cast<ssize_t>(mi_after.uordblks) - static_cast<ssize_t>(mi_before.uordblks));
            std::abort();
        }
    }
#endif

    WH3_REQUIRE(std::memcmp(msg.ptr, out.ptr, static_cast<size_t>(msg_bytes)) == 0);
}

void test_descriptor_and_edge_contracts() {
    std::printf("[1/6] Descriptor, Duplicate/Conflict, Borrowed Detach & Edge Contracts...\n");
    WirehairV3Descriptor d{};
    WH3_REQUIRE(wirehair_v3_descriptor_init(nullptr, 0, 100, 16, 1) == WirehairV3_InvalidInput);
    WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0, 12, 6, 1) == WirehairV3_InvalidSize);
    WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0, 7, 7, 1) == WirehairV3_InvalidSize);
    WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0xDEADULL, 100, 16, 1) == WirehairV3_UnsupportedProfile);
    WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0, 14, 7, 42) == WirehairV3_Success);

    uint8_t b32[32];
    WH3_REQUIRE(wirehair_v3_descriptor_serialize(&d, b32, 31) == WirehairV3_BufferTooSmall);
    WH3_REQUIRE(wirehair_v3_descriptor_serialize(&d, b32, 32) == WirehairV3_Success);
    b32[0] = 'X';
    WH3_REQUIRE(wirehair_v3_descriptor_validate(b32, 32, nullptr) == WirehairV3_InvalidInput);
    b32[0] = 'W';
    WH3_REQUIRE(wirehair_v3_descriptor_validate(b32, 32, nullptr) == WirehairV3_Success);

    WirehairV3Descriptor d300{};
    WH3_REQUIRE(wirehair_v3_descriptor_init(&d300, 0, 300u * 64u, 64u, 777u) == WirehairV3_Success);
    WirehairV3Requirements ereq{}, dreq{};
    WH3_REQUIRE(wirehair_v3_encoder_requirements(&d300, nullptr, &ereq) == WirehairV3_Success);
    WH3_REQUIRE(wirehair_v3_decoder_requirements(&d300, nullptr, &dreq) == WirehairV3_Success);
    AlignedBuf msg(300u * 64u), earena(ereq.arena_bytes), darena(dreq.arena_bytes), pkt(64u), bad_pkt(64u), out(300u * 64u);
    fill_pattern(msg.ptr, 300u * 64u, 999ULL);

    WirehairV3EncoderOptions eopts{};
    eopts.struct_bytes    = sizeof(eopts);
    eopts.options_version = WIREHAIR_V3_API_VERSION;
    eopts.source_policy   = WirehairV3Source_BorrowedImmutable;

    WirehairV3Encoder* enc = nullptr;
    WirehairV3Decoder* dec = nullptr;
    WH3_REQUIRE(wirehair_v3_encoder_init(&d300, msg.ptr, &eopts, earena.ptr, earena.len, &enc) == WirehairV3_Success);
    WH3_REQUIRE(wirehair_v3_decoder_init(&d300, nullptr, darena.ptr, darena.len, &dec) == WirehairV3_Success);

    AlignedBuf msg_saved(300u * 64u);
    std::memcpy(msg_saved.ptr, msg.ptr, 300u * 64u);
    WH3_REQUIRE(wirehair_v3_encoder_detach_input(enc) == WirehairV3_Success);
    std::memset(msg.ptr, 0xFF, 300u * 64u);

    uint32_t plen = 0u;
    WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, 0u, pkt.ptr, 64u, &plen) == WirehairV3_Success);
    WH3_REQUIRE(std::memcmp(pkt.ptr, msg_saved.ptr, 64u) == 0);

    WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, 0u, pkt.ptr, 64u) == WirehairV3_NeedMore);
    WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, 0u, pkt.ptr, 64u) == WirehairV3_NeedMore);
    std::memcpy(bad_pkt.ptr, pkt.ptr, 64u);
    bad_pkt.ptr[0] ^= 0x01u;
    WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, 0u, bad_pkt.ptr, 64u) == WirehairV3_DuplicateConflict);

    WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, 305u, pkt.ptr, 64u, &plen) == WirehairV3_Success);
    WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, 305u, pkt.ptr, 64u) == WirehairV3_NeedMore);
    WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, 305u, pkt.ptr, 64u) == WirehairV3_NeedMore);
    std::memcpy(bad_pkt.ptr, pkt.ptr, 64u);
    bad_pkt.ptr[7] ^= 0x80u;
    WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, 305u, bad_pkt.ptr, 64u) == WirehairV3_DuplicateConflict);

    for (uint32_t id = 1u; id < 600u; ++id) {
        if (id == 5u) continue;
        WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, id, pkt.ptr, 64u, &plen) == WirehairV3_Success);
        WirehairV3Result rr = wirehair_v3_decoder_push_packet(dec, id, pkt.ptr, 64u);
        if (rr == WirehairV3_Success) break;
        WH3_REQUIRE(rr == WirehairV3_NeedMore);
    }
    WH3_REQUIRE(wirehair_v3_decoder_recover_block(dec, 5u, pkt.ptr, 64u, &plen) == WirehairV3_Success);
    WH3_REQUIRE(std::memcmp(pkt.ptr, msg_saved.ptr + 5u * 64u, 64u) == 0);
    uint64_t rec_len = 0ULL;
    WH3_REQUIRE(wirehair_v3_decoder_recover(dec, out.ptr, 300u * 64u, &rec_len) == WirehairV3_Success);
    WH3_REQUIRE(std::memcmp(out.ptr, msg_saved.ptr, 300u * 64u) == 0);
}

void test_unpadded_sizes_and_high_ids() {
    std::printf("[2/6] Arbitrary Unpadded Sizes S in {7,8,9,13,64,1407,1408,1409,65535} & 2^32 Horizon IDs...\n");
    const uint32_t sizes[] = {7u, 8u, 9u, 13u, 64u, 1407u, 1408u, 1409u, 65535u};
    for (uint32_t S : sizes) {
        const uint32_t partial = (S > 7u) ? (S - 3u) : S;
        run_roundtrip_case(17u,  S, partial, DropMode::IID_LOSS_PCT, 50u, 0u, 101u + S, 0u);
        run_roundtrip_case(17u,  S, S,       DropMode::IID_LOSS_PCT, 99u, 0u, 202u + S, 1000000000u);
        if (S <= 1409u) {
            run_roundtrip_case(260u, S, partial, DropMode::IID_LOSS_PCT, 20u, 0u, 303u + S, 0u);
            run_roundtrip_case(288u, S, partial, DropMode::IID_LOSS_PCT, 50u, 0u, 404u + S, 0u);
            run_roundtrip_case(288u, S, S,       DropMode::IID_LOSS_PCT, 99u, 1u, 505u + S, 1000000000u);
        }
        if (S == 65535u) {
            run_roundtrip_case(288u, S, partial, DropMode::IID_LOSS_PCT, 25u, 0u, 606u, 0u);
        }
    }
}

void test_cross_isa_bit_exact_parity() {
    std::printf("[3/6] Cross-ISA Bit-Exact Parity (SCALAR == SSSE3 == AVX2 == AVX2_GFNI == AVX512 == AVX512_GFNI)...\n");
    const WirehairV3IsaOverride isas[] = {
        WirehairV3Isa_Scalar,
        WirehairV3Isa_SSSE3,
        WirehairV3Isa_AVX2,
        WirehairV3Isa_AVX2_GFNI,
        WirehairV3Isa_AVX512,
        WirehairV3Isa_AVX512_GFNI
    };
    const struct { uint32_t K; uint32_t S; uint32_t id_base; } shapes[] = {
        {64u,   1407u, 64u},
        {260u,  1408u, 500u},
        {32u,   1408u, 100000u},
        {288u,     7u, 288u},
        {1024u, 1409u, 1024u}
    };

    for (const auto& sh : shapes) {
        const uint64_t msg_bytes = static_cast<uint64_t>(sh.K) * sh.S;
        AlignedBuf msg(static_cast<size_t>(msg_bytes));
        fill_pattern(msg.ptr, static_cast<size_t>(msg_bytes), (sh.K << 16) ^ sh.S);

        WirehairV3Descriptor desc{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&desc, 0ULL, msg_bytes, sh.S, 0xCAFE1234u) == WirehairV3_Success);

        std::vector<uint8_t> golden(8u * sh.S);
        for (size_t idx = 0; idx < sizeof(isas) / sizeof(isas[0]); ++idx) {
            WirehairV3EncoderOptions eopts{};
            eopts.struct_bytes    = sizeof(eopts);
            eopts.options_version = WIREHAIR_V3_API_VERSION;
            eopts.source_policy   = WirehairV3Source_BorrowedImmutable;
            eopts.isa_override    = isas[idx];

            WirehairV3Requirements req{};
            WH3_REQUIRE(wirehair_v3_encoder_requirements(&desc, &eopts, &req) == WirehairV3_Success);
            AlignedBuf arena(static_cast<size_t>(req.arena_bytes));
            WirehairV3Encoder* enc = nullptr;
            WH3_REQUIRE(wirehair_v3_encoder_init(&desc, msg.ptr, &eopts, arena.ptr, arena.len, &enc) == WirehairV3_Success);

            std::vector<uint8_t> cur(8u * sh.S);
            for (uint32_t r = 0; r < 8u; ++r) {
                uint32_t plen = 0u;
                WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, sh.id_base + r, cur.data() + r * sh.S, sh.S, &plen) == WirehairV3_Success);
            }
            if (idx == 0u) {
                golden = cur;
            } else {
                WH3_REQUIRE(std::memcmp(golden.data(), cur.data(), golden.size()) == 0);
            }

            run_roundtrip_case(sh.K, sh.S, sh.S, DropMode::IID_LOSS_PCT, 50u, 0u, 0xBEEF00u + static_cast<uint32_t>(idx),
                               sh.id_base, WirehairV3Isa_Scalar, isas[idx]);
        }
    }
}

void test_regime_boundaries_and_channels() {
    std::printf("[4/6] Regime Boundaries K in {2,3,64,255,256,287,288,1024,4096,16384,60000,60001,65536,262144}...\n");
    SimpleThreadPool pool(16u);
    WirehairV3Exec ex = pool.make_exec();

    const uint32_t ks_small_med[] = {2u, 3u, 64u, 255u, 256u, 287u, 288u, 1024u, 4096u, 16384u};
    const uint32_t losses[]       = {0u, 5u, 10u, 50u, 99u};
    for (uint32_t K : ks_small_med) {
        const uint32_t S = (K <= 4096u) ? 256u : 128u;
        for (uint32_t loss : losses) {
            for (uint32_t ovh : {0u, 1u, 2u}) {
                if (loss == 0u && ovh > 0u) continue;
                run_roundtrip_case(K, S, S, DropMode::IID_LOSS_PCT, loss, ovh, 0x10000u + K * 13u + loss + ovh, 0u,
                                   WirehairV3Isa_Auto, WirehairV3Isa_Auto, (K >= 4096u) ? &ex : nullptr);
            }
        }
        for (uint32_t st : {2u, 8u, 64u, 128u, 256u}) {
            run_roundtrip_case(K, 64u, 64u, DropMode::ECMP_STRIDE, st, 0u, 0x20000u + K * 7u + st);
        }
    }

    for (uint32_t K : {60000u, 60001u, 65536u, 262144u}) {
        const uint32_t S = (K <= 65536u) ? 256u : 64u;
        for (uint32_t loss : {0u, 10u, 50u, 99u}) {
            run_roundtrip_case(K, S, S, DropMode::IID_LOSS_PCT, loss, 0u, 0x30000u + K + loss, 0u,
                               WirehairV3Isa_Auto, WirehairV3Isa_Auto, &ex);
        }
        for (uint32_t st : {2u, 8u, 64u, 128u, 256u}) {
            run_roundtrip_case(K, 64u, 64u, DropMode::ECMP_STRIDE, st, 0u, 0x40000u + K + st, 0u,
                               WirehairV3Isa_Auto, WirehairV3Isa_Auto, &ex);
        }
    }
}

void test_megascale_1m_burst_and_ecmp() {
    std::printf("[5/6] Mega-Scale K = 1,048,576 (1M) L0/L10/L50/L99, 500K Cross-Boundary Burst & ECMP-128/256...\n");
    SimpleThreadPool pool(16u);
    WirehairV3Exec ex = pool.make_exec();
    constexpr uint32_t K1M = 1048576u;

    run_roundtrip_case(K1M, 64u, 64u, DropMode::IID_LOSS_PCT,     0u,      0u, 0x51001u, 0u, WirehairV3Isa_Auto, WirehairV3Isa_Auto, &ex);
    run_roundtrip_case(K1M, 64u, 64u, DropMode::IID_LOSS_PCT,     10u,     0u, 0x51002u, 0u, WirehairV3Isa_Auto, WirehairV3Isa_Auto, &ex);
    run_roundtrip_case(K1M, 64u, 64u, DropMode::IID_LOSS_PCT,     50u,     0u, 0x51003u, 0u, WirehairV3Isa_Auto, WirehairV3Isa_Auto, &ex);
    run_roundtrip_case(K1M, 64u, 64u, DropMode::IID_LOSS_PCT,     99u,     0u, 0x51004u, 0u, WirehairV3Isa_Auto, WirehairV3Isa_Auto, &ex);
    run_roundtrip_case(K1M, 64u, 64u, DropMode::CONTIGUOUS_BURST, 500000u, 0u, 0x51005u, 0u, WirehairV3Isa_Auto, WirehairV3Isa_Auto, &ex);
    run_roundtrip_case(K1M, 64u, 64u, DropMode::ECMP_STRIDE,      128u,    0u, 0x51006u, 0u, WirehairV3Isa_Auto, WirehairV3Isa_Auto, &ex);
    run_roundtrip_case(K1M, 64u, 64u, DropMode::ECMP_STRIDE,      256u,    0u, 0x51007u, 0u, WirehairV3Isa_Auto, WirehairV3Isa_Auto, &ex);

    run_roundtrip_case(K1M, 1408u, 1408u, DropMode::IID_LOSS_PCT, 50u, 0u, 0x51408u, 0u, WirehairV3Isa_Auto, WirehairV3Isa_Auto, &ex);
}

#ifndef WH3_TEST_SANITIZED
struct StackAuditResult {
    size_t high_water_bytes = 0;
};

__attribute__((noinline))
uintptr_t paint_stack_below(uint8_t canary) {
    volatile uint8_t frame[40 * 1024];
    for (size_t i = 0; i < sizeof(frame); ++i) frame[i] = canary;
    return reinterpret_cast<uintptr_t>(const_cast<const uint8_t*>(&frame[0]));
}

__attribute__((noinline))
size_t inspect_painted_stack(uintptr_t frame_base, size_t len, uint8_t canary) {
    const volatile uint8_t* p = reinterpret_cast<const volatile uint8_t*>(frame_base);
    // Stack grows downward on x86_64/ARM64: p[len-1] is nearest caller SP, p[0] is deepest!
    for (size_t i = 0; i < len; ++i) {
        if (p[i] != canary) {
            return len - i;
        }
    }
    return 0;
}

__attribute__((noinline))
void exercise_codec_on_preallocated_arenas(
    const WirehairV3Descriptor& desc,
    const uint8_t* msg,
    uint8_t* enc_arena,
    size_t enc_arena_len,
    uint8_t* dec_arena,
    size_t dec_arena_len,
    uint8_t* pkt_buf,
    uint8_t* out_buf)
{
    WirehairV3Encoder* enc = nullptr;
    WirehairV3Decoder* dec = nullptr;
    WH3_REQUIRE(wirehair_v3_encoder_init(&desc, msg, nullptr, enc_arena, enc_arena_len, &enc) == WirehairV3_Success);
    WH3_REQUIRE(wirehair_v3_decoder_init(&desc, nullptr, dec_arena, dec_arena_len, &dec) == WirehairV3_Success);
    const uint32_t K = static_cast<uint32_t>((desc.message_bytes + desc.block_bytes - 1ULL) / desc.block_bytes);
    const uint32_t S = desc.block_bytes;
    uint32_t acc = 0u;
    for (uint32_t pid = 0u; pid < K * 3u; ++pid) {
        if ((pid < K) && ((pid & 1u) == 0u)) continue; // 50% drop
        uint32_t plen = 0u;
        WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, pid, pkt_buf, S, &plen) == WirehairV3_Success);
        WirehairV3Result r = wirehair_v3_decoder_push_packet(dec, pid, pkt_buf, plen);
        if (r == WirehairV3_Success) break;
        WH3_REQUIRE(r == WirehairV3_NeedMore);
        ++acc;
        WH3_REQUIRE(acc < K + 12u);
    }
    uint64_t rec_len = 0ULL;
    WH3_REQUIRE(wirehair_v3_decoder_recover(dec, out_buf, desc.message_bytes, &rec_len) == WirehairV3_Success);
}

void* stack_audit_thread(void* arg) {
    auto* res = static_cast<StackAuditResult*>(arg);
    constexpr uint8_t kCanary = 0xA5u;
    constexpr size_t  kDepth  = 40 * 1024;

    // Pre-allocate caller arenas outside the stack probe so we measure pure codec call-chain stack!
    auto probe_shape = [&](uint32_t K, uint32_t S, uint32_t seed) -> size_t {
        WirehairV3Descriptor d{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0ULL, static_cast<uint64_t>(K) * S, S, seed) == WirehairV3_Success);
        WirehairV3Requirements er{}, dr{};
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&d, nullptr, &er) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_requirements(&d, nullptr, &dr) == WirehairV3_Success);
        AlignedBuf msg(static_cast<size_t>(K) * S), ea(er.arena_bytes), da(dr.arena_bytes), pkt(S), out(static_cast<size_t>(K) * S);
        fill_pattern(msg.ptr, static_cast<size_t>(K) * S, seed);

        const uintptr_t base = paint_stack_below(kCanary);
        exercise_codec_on_preallocated_arenas(d, msg.ptr, ea.ptr, ea.len, da.ptr, da.len, pkt.ptr, out.ptr);
        const size_t used = inspect_painted_stack(base, kDepth, kCanary);
        WH3_REQUIRE(std::memcmp(msg.ptr, out.ptr, static_cast<size_t>(K) * S) == 0);
        return used;
    };

    const size_t u0 = probe_shape(260u,   1407u, 0x6666u); // R0 + S-TAIL
    const size_t u1 = probe_shape(1024u,  1408u, 0x7777u); // R1 Flat
    const size_t u2 = probe_shape(60001u,   64u, 0x8888u); // R2 Ring
    size_t mx = (u0 > u1) ? u0 : u1;
    if (u2 > mx) mx = u2;
    res->high_water_bytes = mx;
    return nullptr;
}
#endif

void test_stack_budget() {
#ifndef WH3_TEST_SANITIZED
    std::printf("[6/6] Release Call-Chain Stack Budget Audit (< 24 KiB across R0, R1, R2)...\n");
    pthread_attr_t attr;
    pthread_attr_init(&attr);
    pthread_attr_setstacksize(&attr, 128u * 1024u);
    StackAuditResult sres{};
    pthread_t th;
    const int rc = pthread_create(&th, &attr, stack_audit_thread, &sres);
    pthread_attr_destroy(&attr);
    WH3_REQUIRE(rc == 0);
    pthread_join(th, nullptr);
    std::printf("      Measured codec call-chain stack high-water: %zu B (gate < 24,576 B)\n", sres.high_water_bytes);
    WH3_REQUIRE(sres.high_water_bytes < 24u * 1024u);
#else
    std::printf("[6/6] Sanitizer build active — skipping raw stack canary probe.\n");
#endif
}

} // namespace

int main() {
    std::printf("=== Wirehair V3.0 Comprehensive Verification Suite (Active ISA: %s) ===\n",
                wirehair_v3_active_isa_name(WirehairV3Isa_Auto));
    WH3_REQUIRE(wirehair_init() == Wirehair_Success);

    test_descriptor_and_edge_contracts();
    test_unpadded_sizes_and_high_ids();
    test_cross_isa_bit_exact_parity();
    test_regime_boundaries_and_channels();
    test_megascale_1m_burst_and_ecmp();
    test_stack_budget();

    std::printf("=== ALL WIREHAIR V3.0 VERIFICATION GATES PASSED (hot_alloc == 0, bit-exact) ===\n");
    return 0;
}
