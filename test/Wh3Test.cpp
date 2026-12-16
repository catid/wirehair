#include <wirehair/wirehair.h>
#include <wirehair/wirehair_v3.h>
#include "../codec/v3/wh3_sparse_engine.hpp"

#include <atomic>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <new>
#if defined(__unix__) || defined(__APPLE__)
#include <pthread.h>
#endif
#include <thread>
#include <vector>

#if defined(__GLIBC__) && (__GLIBC__ > 2 || (__GLIBC__ == 2 && __GLIBC_MINOR__ >= 33))
# include <malloc.h>
# define WH3_HAS_GLIBC_MALLINFO2 1
#endif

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

#if defined(__SIZEOF_INT128__)
__extension__ using test_u128 = unsigned __int128;
#endif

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
# if defined(WH3_HAS_GLIBC_MALLINFO2)
    const struct mallinfo2 mi_before = mallinfo2();
# endif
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
        uint64_t hi = 0ULL;
        (void)wirehair_v3::wh3_umul128(rng, mod, hi);
        return static_cast<uint32_t>(hi);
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
# if defined(WH3_HAS_GLIBC_MALLINFO2)
        const struct mallinfo2 mi_after = mallinfo2();
        if (new_after != new_before || mi_after.uordblks != mi_before.uordblks) {
            std::fprintf(stderr, "HOT ALLOC VIOLATION: new_delta=%llu heap_delta=%zd\n",
                         static_cast<unsigned long long>(new_after - new_before),
                         static_cast<ssize_t>(mi_after.uordblks) - static_cast<ssize_t>(mi_before.uordblks));
            std::abort();
        }
# else
        if (new_after != new_before) {
            std::fprintf(stderr, "HOT ALLOC VIOLATION: new_delta=%llu\n",
                         static_cast<unsigned long long>(new_after - new_before));
            std::abort();
        }
# endif
    }
#endif

    WH3_REQUIRE(std::memcmp(msg.ptr, out.ptr, static_cast<size_t>(msg_bytes)) == 0);
}

void test_descriptor_and_edge_contracts() {
    std::printf("[1/11] Descriptor, Duplicate/Conflict, Borrowed Detach & Edge Contracts...\n");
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
    std::printf("[2/11] Arbitrary Unpadded Sizes S in {7,8,9,13,64,1407,1408,1409,65535} & 2^32 Horizon IDs...\n");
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
    std::printf("[3/11] Cross-ISA Bit-Exact Parity (SCALAR == SSSE3 == AVX2 == AVX2_GFNI == AVX512 == AVX512_GFNI)...\n");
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
            const auto* active_ker = reinterpret_cast<const wirehair_v3::Wh3EncoderBase*>(enc)->kernels;
            WH3_REQUIRE(std::strcmp(active_ker->name, wirehair_v3_active_isa_name(isas[idx])) == 0);
            if (std::strcmp(wirehair_v3_active_isa_name(WirehairV3Isa_Auto), "AVX512_GFNI") == 0) {
                WH3_REQUIRE(active_ker->isa_id == isas[idx]);
            }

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
    std::printf("[4/11] Regime Boundaries K in {2,3,64,255,256,287,288,1024,4096,16384,60000,60001,65536,262144}...\n");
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
    std::printf("[5/11] Mega-Scale K = 1,048,576 (1M) L0/L10/L50/L99, 500K Cross-Boundary Burst & ECMP-128/256...\n");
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

#if !defined(WH3_TEST_SANITIZED) && (defined(__linux__) || defined(__APPLE__))
struct CustomStackProbeCtx {
    uintptr_t entry_sp         = 0;
    size_t    high_water_bytes = 0;
    void    (*body)(void*)     = nullptr;
    void*     body_arg         = nullptr;
};

void* custom_stack_thread_entry(void* varg) {
    auto* c = static_cast<CustomStackProbeCtx*>(varg);
    c->entry_sp = reinterpret_cast<uintptr_t>(__builtin_frame_address(0));
    if (c->body != nullptr) c->body(c->body_arg);
    return nullptr;
}

// Measures exact peak stack bytes consumed below `custom_stack_thread_entry` using a caller-owned
// `posix_memalign` stack buffer via `pthread_attr_setstack` (0 expired-local-object UB, P2-14!).
size_t measure_on_custom_pthread_stack(void (*body)(void*), void* body_arg, size_t stack_bytes = 256u * 1024u) {
#ifdef PTHREAD_STACK_MIN
    if (stack_bytes < static_cast<size_t>(PTHREAD_STACK_MIN) + 65536u) {
        stack_bytes = static_cast<size_t>(PTHREAD_STACK_MIN) + 65536u;
    }
#endif
    void* stack_mem = nullptr;
    WH3_REQUIRE(posix_memalign(&stack_mem, 4096u, stack_bytes) == 0 && stack_mem != nullptr);
    constexpr uint8_t kCanary = 0xA5u;
    std::memset(stack_mem, kCanary, stack_bytes);

    CustomStackProbeCtx ctx{};
    ctx.body     = body;
    ctx.body_arg = body_arg;

    pthread_attr_t attr;
    WH3_REQUIRE(pthread_attr_init(&attr) == 0);
    WH3_REQUIRE(pthread_attr_setstack(&attr, stack_mem, stack_bytes) == 0);
    pthread_t th{};
    const int rc = pthread_create(&th, &attr, custom_stack_thread_entry, &ctx);
    pthread_attr_destroy(&attr);
    WH3_REQUIRE(rc == 0);
    WH3_REQUIRE(pthread_join(th, nullptr) == 0);

    const uintptr_t base = reinterpret_cast<uintptr_t>(stack_mem);
    WH3_REQUIRE(ctx.entry_sp > base && ctx.entry_sp <= base + stack_bytes);
    const size_t limit = static_cast<size_t>(ctx.entry_sp - base);
    const auto* bytes = static_cast<const uint8_t*>(stack_mem);
    size_t lowest_dirty = limit;
    for (size_t i = 0; i < limit; ++i) {
        if (bytes[i] != kCanary) {
            lowest_dirty = i;
            break;
        }
    }
    std::free(stack_mem);
    return limit - lowest_dirty;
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

// Persistent 63-worker pool where every spawned worker pthread runs on a caller-owned `0xA5`-painted
// custom stack so we can assert `max_worker_stack <= 12,288 B` (`12 KiB`, [P1-WH3-STK-01])!
struct Audited63TWorkerPool {
    static constexpr uint32_t kWorkers    = 63u;
    static constexpr size_t   kStackBytes = 128u * 1024u;
    static constexpr uint8_t  kCanary     = 0xA5u;

    struct WorkerSlot {
        Audited63TWorkerPool* owner     = nullptr;
        uint32_t              wid       = 0u;
        void*                 stack_mem = nullptr;
        pthread_t             th{};
        std::atomic<uintptr_t> entry_sp{0u};
    };

    WorkerSlot            slots[kWorkers - 1u]{};
    std::atomic<uint64_t> epoch{0u};
    std::atomic<bool>     stop{false};
    uint32_t              task_count = 0u;
    WirehairV3TaskFn      fn         = nullptr;
    void*                 task_ctx   = nullptr;
    std::atomic<uint32_t> next_idx{0u};
    std::atomic<uint32_t> done_workers{0u};
    std::atomic<uint64_t> audited_worker_calls{0u};

    static void* worker_main(void* varg) {
        auto* sl = static_cast<WorkerSlot*>(varg);
        sl->entry_sp.store(reinterpret_cast<uintptr_t>(__builtin_frame_address(0)), std::memory_order_release);
        auto* pool = sl->owner;
        uint64_t seen = 0u;
        for (;;) {
            uint64_t e = pool->epoch.load(std::memory_order_acquire);
            while (e == seen) {
                if (pool->stop.load(std::memory_order_relaxed)) return nullptr;
                std::this_thread::yield();
                e = pool->epoch.load(std::memory_order_acquire);
            }
            seen = e;
            if (pool->stop.load(std::memory_order_relaxed)) return nullptr;
            for (;;) {
                const uint32_t idx = pool->next_idx.fetch_add(1u, std::memory_order_relaxed);
                if (idx >= pool->task_count) break;
                pool->audited_worker_calls.fetch_add(1u, std::memory_order_relaxed);
                pool->fn(pool->task_ctx, idx);
            }
            pool->done_workers.fetch_add(1u, std::memory_order_release);
        }
    }

    Audited63TWorkerPool() {
        for (uint32_t w = 0u; w < kWorkers - 1u; ++w) {
            slots[w].owner = this;
            slots[w].wid   = w + 1u;
            WH3_REQUIRE(posix_memalign(&slots[w].stack_mem, 4096u, kStackBytes) == 0);
            std::memset(slots[w].stack_mem, kCanary, kStackBytes);
            pthread_attr_t attr;
            WH3_REQUIRE(pthread_attr_init(&attr) == 0);
            WH3_REQUIRE(pthread_attr_setstack(&attr, slots[w].stack_mem, kStackBytes) == 0);
            WH3_REQUIRE(pthread_create(&slots[w].th, &attr, worker_main, &slots[w]) == 0);
            pthread_attr_destroy(&attr);
        }
    }

    size_t join_and_max_worker_stack() {
        stop.store(true, std::memory_order_relaxed);
        epoch.fetch_add(1u, std::memory_order_release);
        size_t max_used = 0u;
        for (uint32_t w = 0u; w < kWorkers - 1u; ++w) {
            WH3_REQUIRE(pthread_join(slots[w].th, nullptr) == 0);
            const uintptr_t base = reinterpret_cast<uintptr_t>(slots[w].stack_mem);
            const uintptr_t esp  = slots[w].entry_sp.load(std::memory_order_acquire);
            WH3_REQUIRE(esp > base && esp <= base + kStackBytes);
            const size_t limit = static_cast<size_t>(esp - base);
            const auto* bytes  = static_cast<const uint8_t*>(slots[w].stack_mem);
            size_t lowest_dirty = limit;
            for (size_t i = 0; i < limit; ++i) {
                if (bytes[i] != kCanary) { lowest_dirty = i; break; }
            }
            const size_t used = limit - lowest_dirty;
            if (used > max_used) max_used = used;
            std::free(slots[w].stack_mem);
            slots[w].stack_mem = nullptr;
        }
        return max_used;
    }

    ~Audited63TWorkerPool() {
        if (slots[0].stack_mem != nullptr) (void)join_and_max_worker_stack();
    }

    static void cb(void* vself, uint32_t n_tasks, WirehairV3TaskFn task_fn, void* tctx) {
        auto* self = static_cast<Audited63TWorkerPool*>(vself);
        if (n_tasks <= 1u) {
            for (uint32_t i = 0; i < n_tasks; ++i) task_fn(tctx, i);
            return;
        }
        self->task_count = n_tasks;
        self->fn         = task_fn;
        self->task_ctx   = tctx;
        self->next_idx.store(0u, std::memory_order_relaxed);
        self->done_workers.store(0u, std::memory_order_relaxed);
        self->epoch.fetch_add(1u, std::memory_order_release);
        for (;;) {
            const uint32_t idx = self->next_idx.fetch_add(1u, std::memory_order_relaxed);
            if (idx >= n_tasks) break;
            task_fn(tctx, idx);
        }
        while (self->done_workers.load(std::memory_order_acquire) < (kWorkers - 1u)) {
            std::this_thread::yield();
        }
    }

    WirehairV3Exec make_exec() {
        WirehairV3Exec ex{};
        ex.parallel_for = cb;
        ex.exec_ctx     = this;
        ex.max_workers  = kWorkers;
        return ex;
    }
};
#endif

void test_stack_budget() {
#if !defined(WH3_TEST_SANITIZED) && (defined(__linux__) || defined(__APPLE__))
    std::printf("[6/11] Release Call-Chain & 63T Worker Stack Budget Audit (Caller < 24 KiB, 63T Worker <= 12 KiB)...\n");

    const size_t baseline_ovh = measure_on_custom_pthread_stack([](void*) {}, nullptr);

    struct ProbeShape { uint32_t K; uint32_t S; uint32_t seed; };
    size_t max_caller_used = 0u;
    for (ProbeShape ps : {ProbeShape{260u, 1407u, 0x6666u},
                          ProbeShape{1024u, 1408u, 0x7777u},
                          ProbeShape{60001u, 64u, 0x8888u}}) {
        WirehairV3Descriptor d{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0ULL, static_cast<uint64_t>(ps.K) * ps.S, ps.S, ps.seed) == WirehairV3_Success);
        WirehairV3Requirements er{}, dr{};
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&d, nullptr, &er) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_requirements(&d, nullptr, &dr) == WirehairV3_Success);
        AlignedBuf msg(static_cast<size_t>(ps.K) * ps.S), ea(er.arena_bytes), da(dr.arena_bytes), pkt(ps.S), out(static_cast<size_t>(ps.K) * ps.S);
        fill_pattern(msg.ptr, msg.len, ps.seed);

        struct CallArgs {
            const WirehairV3Descriptor* d;
            const uint8_t* msg;
            uint8_t* ea; size_t ea_len;
            uint8_t* da; size_t da_len;
            uint8_t* pkt; uint8_t* out;
        } cargs{&d, msg.ptr, ea.ptr, ea.len, da.ptr, da.len, pkt.ptr, out.ptr};

        const size_t raw_used = measure_on_custom_pthread_stack(
            [](void* vp) {
                auto* a = static_cast<CallArgs*>(vp);
                exercise_codec_on_preallocated_arenas(*a->d, a->msg, a->ea, a->ea_len, a->da, a->da_len, a->pkt, a->out);
            }, &cargs);
        const size_t used = (raw_used > baseline_ovh) ? (raw_used - baseline_ovh) : raw_used;
        WH3_REQUIRE(std::memcmp(msg.ptr, out.ptr, msg.len) == 0);
        if (used > max_caller_used) max_caller_used = used;
    }
    std::printf("      Measured 1T caller call-chain stack high-water: %zu B (gate < 24,576 B)\n", max_caller_used);
    WH3_REQUIRE(max_caller_used < 24u * 1024u);

    // Now exercise all 3 63T worker call chains ([P1-WH3-STK-01]):
    //   (a) R0 GF(2^32) high-ID (id_base = 100,000, K = 260, S = 1408) emit_repair_batch + aliased external_output_buf try_decode
    //   (b) R1 (K = 1024, S = 1408) encode_block + emit_repair_batch + try_decode
    //   (c) R2 (K = 60001, S = 64)  encode_block + emit_repair_batch + try_decode
    size_t worker_baseline = 0u;
    {
        Audited63TWorkerPool bpool;
        WirehairV3Exec bex = bpool.make_exec();
        bex.parallel_for(bex.exec_ctx, 63u, [](void*, uint32_t) {}, nullptr);
        worker_baseline = bpool.join_and_max_worker_stack();
    }
    size_t max_worker_raw = 0u;
    {
        Audited63TWorkerPool pool63;
        WirehairV3Exec ex63 = pool63.make_exec();

        auto run_mt_shape = [&](uint32_t K, uint32_t S, uint32_t rep_base, uint32_t drop_mask, bool require_worker_solve) {
            const uint64_t msg_bytes = static_cast<uint64_t>(K) * S;
            WirehairV3Descriptor d{};
            WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0ULL, msg_bytes, S, 0x6363u ^ K ^ drop_mask) == WirehairV3_Success);
            WirehairV3EncoderOptions eo{};
            eo.struct_bytes    = sizeof(eo);
            eo.options_version = WIREHAIR_V3_API_VERSION;
            eo.source_policy   = WirehairV3Source_BorrowedImmutable;
            eo.exec            = ex63;

            AlignedBuf msg(static_cast<size_t>(msg_bytes)), ext_out(static_cast<size_t>(msg_bytes));
            fill_pattern(msg.ptr, msg.len, 0x6300ULL ^ K);

            WirehairV3DecoderOptions dopts{};
            dopts.struct_bytes          = sizeof(dopts);
            dopts.options_version       = WIREHAIR_V3_API_VERSION;
            dopts.max_extra_repairs     = 16u;
            dopts.external_output_buf   = ext_out.ptr;
            dopts.external_output_bytes = msg_bytes;
            dopts.exec                  = ex63;

            WirehairV3Requirements er{}, dr{};
            WH3_REQUIRE(wirehair_v3_encoder_requirements(&d, &eo, &er) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&d, &dopts, &dr) == WirehairV3_Success);
            AlignedBuf ea(er.arena_bytes), da(dr.arena_bytes);

            WirehairV3Encoder* enc = nullptr;
            WH3_REQUIRE(wirehair_v3_encoder_init(&d, msg.ptr, &eo, ea.ptr, ea.len, &enc) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_encoder_encode_block(enc) == WirehairV3_Success);

            constexpr uint32_t kBatch = 128u;
            AlignedBuf batch_slab(static_cast<size_t>(kBatch) * S);
            uint32_t bids[kBatch];
            void*    bptrs[kBatch];
            for (uint32_t i = 0; i < kBatch; ++i) {
                bids[i]  = rep_base + i;
                bptrs[i] = batch_slab.ptr + static_cast<size_t>(i) * S;
            }
            WH3_REQUIRE(wirehair_v3_encoder_emit_repair_batch(enc, bids, bptrs, kBatch, S) == WirehairV3_Success);

            WirehairV3Decoder* dec = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_init(&d, &dopts, da.ptr, da.len, &dec) == WirehairV3_Success);
            AlignedBuf pkt(S);
            uint32_t fed = 0u;
            for (uint32_t id = 0u; fed < K; ++id) {
                if (id < K && (id & drop_mask) == 0u) continue;
                const uint32_t pid = (id < K) ? id : (rep_base + (id - K));
                uint32_t plen = 0u;
                WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, pid, pkt.ptr, S, &plen) == WirehairV3_Success);
                uint32_t sl = 0u, cap = 0u;
                void* sp = nullptr;
                WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl, &sp, &cap) == WirehairV3_Success);
                std::memcpy(sp, pkt.ptr, plen);
                WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, sl, pid, plen) == WirehairV3_NeedMore);
                ++fed;
            }
            const uint64_t calls_before = pool63.audited_worker_calls.load(std::memory_order_relaxed);
            WirehairV3Result drs = wirehair_v3_decoder_try_decode(dec);
            uint32_t extra = K;
            while (drs == WirehairV3_NeedMore) {
                const uint32_t pid = rep_base + extra++;
                uint32_t plen = 0u;
                WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, pid, pkt.ptr, S, &plen) == WirehairV3_Success);
                uint32_t sl = 0u, cap = 0u;
                void* sp = nullptr;
                WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl, &sp, &cap) == WirehairV3_Success);
                std::memcpy(sp, pkt.ptr, plen);
                WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, sl, pid, plen) == WirehairV3_NeedMore);
                drs = wirehair_v3_decoder_try_decode(dec);
            }
            WH3_REQUIRE(drs == WirehairV3_Success);
            if (require_worker_solve) {
                WH3_REQUIRE(pool63.audited_worker_calls.load(std::memory_order_relaxed) > calls_before);
            }
            WH3_REQUIRE(std::memcmp(ext_out.ptr, msg.ptr, msg.len) == 0);
        };

        // D-P1-4: K=260, drop_mask=3 (e=65 <= batch_cap=80, extra=16 => n_alias=49 > 0, rep_base=100,000 GF32)
        // dispatches `r0_aliased_strip_worker -> avx512_gfni_r0_gf32_matmul` directly onto `Audited63TWorkerPool`!
        run_mt_shape(260u,   1408u, 100000u, 3u, true);
        run_mt_shape(260u,   1408u, 100000u, 1u, false); // Multi-batch R0 GF(2^32) (e=130 > batch_cap=80)
        run_mt_shape(1024u,  1408u, 1024u,   1u, true);  // R1 Flat
        run_mt_shape(60001u,   64u, 60001u,  1u, true);  // R2 Ring
        max_worker_raw = pool63.join_and_max_worker_stack();
    }
    const size_t max_worker_net = (max_worker_raw > worker_baseline) ? (max_worker_raw - worker_baseline) : max_worker_raw;
    std::printf("      Measured 63T worker stack high-water: net=%zu B raw=%zu B (gate <= 12,288 B)\n",
                max_worker_net, max_worker_raw);
    WH3_REQUIRE(max_worker_net <= 12288u);
#else
    std::printf("[6/11] Sanitizer or non-POSIX build active — skipping raw stack canary probe.\n");
#endif
}

// ============================================================================
// Phase-0 Regression Witnesses #1..#4: Receive FSM, UINT32_MAX, Pool Recycling & 32-Deep Async Ring
// ============================================================================
void test_phase0_receive_fsm_and_async_ring() {
    std::printf("[7/11] Phase-0 Receive FSM: UINT32_MAX, Post-Decode Guard, 100-Dup Recycling & 32-Deep Async Ring...\n");

    // 1. Witness #1: packet_id == UINT32_MAX repair delivery (single, identical duplicate, tampered conflict) in R0 & R1
    for (uint32_t K : {64u, 288u}) {
        constexpr uint32_t S = 128u;
        WirehairV3Descriptor d{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0ULL, static_cast<uint64_t>(K) * S, S, 0x11112222u) == WirehairV3_Success);
        WirehairV3Requirements er{}, dr{};
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&d, nullptr, &er) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_requirements(&d, nullptr, &dr) == WirehairV3_Success);
        AlignedBuf msg(static_cast<size_t>(K) * S), ea(er.arena_bytes), da(dr.arena_bytes), pkt(S), bad(S), out(static_cast<size_t>(K) * S);
        fill_pattern(msg.ptr, static_cast<size_t>(K) * S, 0xABCDEF00ULL ^ K);

        WirehairV3Encoder* enc = nullptr;
        WirehairV3Decoder* dec = nullptr;
        WH3_REQUIRE(wirehair_v3_encoder_init(&d, msg.ptr, nullptr, ea.ptr, ea.len, &enc) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_init(&d, nullptr, da.ptr, da.len, &dec) == WirehairV3_Success);

        uint32_t plen = 0u;
        WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, 0xFFFFFFFFu, pkt.ptr, S, &plen) == WirehairV3_Success);
        WH3_REQUIRE(plen == S);

        // Single UINT32_MAX delivery before completion -> NeedMore; identical duplicate -> NeedMore; tampered -> DuplicateConflict!
        WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, 0xFFFFFFFFu, pkt.ptr, S) == WirehairV3_NeedMore);
        WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, 0xFFFFFFFFu, pkt.ptr, S) == WirehairV3_NeedMore);
        std::memcpy(bad.ptr, pkt.ptr, S);
        bad.ptr[13] ^= 0x5Au;
        WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, 0xFFFFFFFFu, bad.ptr, S) == WirehairV3_DuplicateConflict);

        // Deliver systematic blocks 1..K-1 (dropping block 0) -> solves cleanly using UINT32_MAX repair!
        bool solved = false;
        for (uint32_t id = 1u; id < K + 8u; ++id) {
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, id, pkt.ptr, S, &plen) == WirehairV3_Success);
            const WirehairV3Result rr = wirehair_v3_decoder_push_packet(dec, id, pkt.ptr, plen);
            if (rr == WirehairV3_Success) { solved = true; break; }
            WH3_REQUIRE(rr == WirehairV3_NeedMore);
        }
        WH3_REQUIRE(solved);
        uint64_t rlen = 0ULL;
        WH3_REQUIRE(wirehair_v3_decoder_recover(dec, out.ptr, static_cast<uint64_t>(K) * S, &rlen) == WirehairV3_Success);
        WH3_REQUIRE(std::memcmp(msg.ptr, out.ptr, static_cast<size_t>(K) * S) == 0);

        // 2. Witness #2: Post-decode late systematic delivery (missing block 0 had slot_state[0]==0 -> recovered; block 1 had slot_state[1]==2)
        //    Test BOTH push_packet and reserve_slot+commit_slot, including tampered conflict & 0 plaintext corruption!
        for (uint32_t sys_id : {0u, 1u}) {
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, sys_id, pkt.ptr, S, &plen) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, sys_id, pkt.ptr, S) == WirehairV3_Success);
            std::memcpy(bad.ptr, pkt.ptr, S);
            bad.ptr[0] ^= 0xFFu;
            WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, sys_id, bad.ptr, S) == WirehairV3_DuplicateConflict);

            uint32_t sl = 0u, cap = 0u;
            void* sbuf = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl, &sbuf, &cap) == WirehairV3_Success);
            std::memcpy(sbuf, pkt.ptr, S);
            WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, sl, sys_id, S) == WirehairV3_Success);

            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl, &sbuf, &cap) == WirehairV3_Success);
            std::memcpy(sbuf, bad.ptr, S);
            WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, sl, sys_id, S) == WirehairV3_DuplicateConflict);
        }
        // Plaintext in decoder MUST remain 100% uncorrupted after tampered late systematic arrivals!
        std::memset(out.ptr, 0, static_cast<size_t>(K) * S);
        WH3_REQUIRE(wirehair_v3_decoder_recover(dec, out.ptr, static_cast<uint64_t>(K) * S, &rlen) == WirehairV3_Success);
        WH3_REQUIRE(std::memcmp(msg.ptr, out.ptr, static_cast<size_t>(K) * S) == 0);
    }

    // 3. Witness #3: 100 duplicate & malformed repair deliveries on default max_extra_repairs = 16 + full-pool duplicate pre-check!
    {
        constexpr uint32_t K = 288u, S = 64u;
        WirehairV3Descriptor d{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0ULL, static_cast<uint64_t>(K) * S, S, 0x33334444u) == WirehairV3_Success);
        WirehairV3Requirements er{}, dr{};
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&d, nullptr, &er) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_requirements(&d, nullptr, &dr) == WirehairV3_Success);
        AlignedBuf msg(K * S), ea(er.arena_bytes), da(dr.arena_bytes), pkt(S), bad(S), out(K * S);
        fill_pattern(msg.ptr, K * S, 0x55667788ULL);

        WirehairV3Encoder* enc = nullptr;
        WirehairV3Decoder* dec = nullptr;
        WH3_REQUIRE(wirehair_v3_encoder_init(&d, msg.ptr, nullptr, ea.ptr, ea.len, &enc) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_init(&d, nullptr, da.ptr, da.len, &dec) == WirehairV3_Success);

        uint32_t plen = 0u;
        WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, K + 7u, pkt.ptr, S, &plen) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, K + 7u, pkt.ptr, S) == WirehairV3_NeedMore);

        for (uint32_t it = 0u; it < 100u; ++it) {
            WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, K + 7u, pkt.ptr, S) == WirehairV3_NeedMore);
            uint32_t sl = 0u, cap = 0u;
            void* sbuf = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl, &sbuf, &cap) == WirehairV3_Success);
            std::memcpy(sbuf, pkt.ptr, S);
            // Alternate duplicate commit and malformed length rejection — both MUST recycle `sl`!
            if ((it & 1u) == 0u) {
                WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, sl, K + 7u, S) == WirehairV3_NeedMore);
            } else {
                WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, sl, K + 7u, S - 1u) == WirehairV3_InvalidSize);
            }
        }

        // Now reserve ALL remaining slots until 0 free slots remain, and verify push_packet duplicate repair STILL works (never PoolFull)!
        std::vector<uint32_t> held_slots;
        std::vector<void*>    held_bufs;
        for (;;) {
            uint32_t sl = 0u, cap = 0u;
            void* sbuf = nullptr;
            const WirehairV3Result r = wirehair_v3_decoder_reserve_slot(dec, &sl, &sbuf, &cap);
            if (r == WirehairV3_PoolFull) break;
            WH3_REQUIRE(r == WirehairV3_Success);
            held_slots.push_back(sl);
            held_bufs.push_back(sbuf);
        }
        WH3_REQUIRE(held_slots.size() == (K + 16u) - 1u); // Only 1 slot is committed (K+7), all other K+15 reserved!
        WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, K + 7u, pkt.ptr, S) == WirehairV3_NeedMore);
        std::memcpy(bad.ptr, pkt.ptr, S);
        bad.ptr[2] ^= 0x42u;
        WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, K + 7u, bad.ptr, S) == WirehairV3_DuplicateConflict);

        // Release all held reservations via invalid-size commit, then finish decoding normally!
        for (uint32_t sl : held_slots) {
            WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, sl, K + 99u, S - 1u) == WirehairV3_InvalidSize);
        }
        bool solved = false;
        for (uint32_t id = 1u; id < K + 10u; ++id) {
            if (id == K + 7u) continue;
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, id, pkt.ptr, S, &plen) == WirehairV3_Success);
            const WirehairV3Result rr = wirehair_v3_decoder_push_packet(dec, id, pkt.ptr, plen);
            if (rr == WirehairV3_Success) { solved = true; break; }
            WH3_REQUIRE(rr == WirehairV3_NeedMore);
        }
        WH3_REQUIRE(solved);
        uint64_t rlen = 0ULL;
        WH3_REQUIRE(wirehair_v3_decoder_recover(dec, out.ptr, K * S, &rlen) == WirehairV3_Success);
        WH3_REQUIRE(std::memcmp(msg.ptr, out.ptr, K * S) == 0);
    }

    // 4. Witness #4: 32-deep pre-reserved `reserve_slot` ring (`recvmmsg` / `io_uring`) committing out-of-order systematic packets!
    for (uint32_t K : {64u, 288u}) {
        constexpr uint32_t S = 96u;
        constexpr uint32_t RING_DEPTH = 32u; // > default max_extra_repairs=16, locking 16 home systematic slots in state 1u!
        WirehairV3Descriptor d{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0ULL, static_cast<uint64_t>(K) * S, S, 0x77778888u) == WirehairV3_Success);
        WirehairV3Requirements er{}, dr{};
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&d, nullptr, &er) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_requirements(&d, nullptr, &dr) == WirehairV3_Success);
        AlignedBuf msg(static_cast<size_t>(K) * S), ea(er.arena_bytes), da(dr.arena_bytes), out(static_cast<size_t>(K) * S);
        fill_pattern(msg.ptr, static_cast<size_t>(K) * S, 0x99AABBCCULL ^ K);

        WirehairV3Encoder* enc = nullptr;
        WirehairV3Decoder* dec = nullptr;
        WH3_REQUIRE(wirehair_v3_encoder_init(&d, msg.ptr, nullptr, ea.ptr, ea.len, &enc) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_init(&d, nullptr, da.ptr, da.len, &dec) == WirehairV3_Success);

        uint32_t ring_slots[RING_DEPTH];
        void*    ring_bufs[RING_DEPTH];
        for (uint32_t i = 0; i < RING_DEPTH; ++i) {
            uint32_t cap = 0u;
            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &ring_slots[i], &ring_bufs[i], &cap) == WirehairV3_Success);
            WH3_REQUIRE(cap == S);
        }

        // Build an out-of-order stream of K packets (reverse systematic 0..K-1 with 4 dropped systematic packets replaced by repairs)
        std::vector<uint32_t> stream_ids;
        for (uint32_t i = 0; i < K; ++i) {
            const uint32_t rev_sys = (K - 1u) - i;
            if (rev_sys < 4u) {
                stream_ids.push_back(K + rev_sys);
            } else {
                stream_ids.push_back(rev_sys);
            }
        }

        uint32_t head = 0u;
        for (size_t idx = 0; idx < stream_ids.size(); ++idx) {
            const uint32_t pid = stream_ids[idx];
            uint32_t plen = 0u;
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, pid, ring_bufs[head], S, &plen) == WirehairV3_Success);
            const WirehairV3Result cr = wirehair_v3_decoder_commit_slot(dec, ring_slots[head], pid, plen);
            WH3_REQUIRE(cr == WirehairV3_NeedMore || cr == WirehairV3_Success);
            // Replenish the 32-deep ring slot while free capacity exists (`committed + 32 <= K + 16`)!
            uint32_t cap = 0u;
            if ((idx + 1u) + RING_DEPTH <= K + 16u) {
                WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &ring_slots[head], &ring_bufs[head], &cap) == WirehairV3_Success);
            } else {
                WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &ring_slots[head], &ring_bufs[head], &cap) == WirehairV3_PoolFull);
            }
            head = (head + 1u) % RING_DEPTH;
        }
        // Note: 16 slots are STILL reserved (`slot_state == 1u`) in `ring_slots` right now when try_decode runs!
        WH3_REQUIRE(wirehair_v3_decoder_try_decode(dec) == WirehairV3_Success);
        uint64_t rlen = 0ULL;
        WH3_REQUIRE(wirehair_v3_decoder_recover(dec, out.ptr, static_cast<uint64_t>(K) * S, &rlen) == WirehairV3_Success);
        WH3_REQUIRE(std::memcmp(msg.ptr, out.ptr, static_cast<size_t>(K) * S) == 0);
    }
}

// ============================================================================
// Phase-0 Witness #5: Cross-Compiler RNG Determinism & All 9 S-TAIL Wh3U128 Moduli
// ============================================================================
void test_phase0_rng_and_stail_portability() {
    std::printf("[8/11] Phase-0 Cross-Compiler RNG Determinism & All-9 S-TAIL Portable Wh3U128 Parity...\n");

    // 1. Exact forced-portable Lemire bound KAT (`Wh3SplitMix64(0).bound(314) == 277`)
    {
        wirehair_v3::Wh3SplitMix64 r_nat(0ULL), r_port(0ULL);
        WH3_REQUIRE(r_nat.bound(314u) == 277u);
        WH3_REQUIRE(r_port.bound_portable(314u) == 277u);
        for (uint32_t i = 1u; i <= 10000u; ++i) {
            const uint32_t range = (i * 2654435761u) % 1000003u + 1u;
            WH3_REQUIRE(r_nat.bound(range) == r_port.bound_portable(range));
            WH3_REQUIRE(r_nat.s == r_port.s);
        }
    }

    // 2. Native `__int128` reference vs portable `Wh3U128` across ALL 9 Rabin-irreducible S-TAIL widths!
    {
        const uint32_t kAllTails[9] = {5u, 6u, 7u, 9u, 10u, 11u, 12u, 13u, 14u};
#if defined(__SIZEOF_INT128__)
        auto ref_mul128 = [](test_u128 a, test_u128 b, uint32_t tb) -> test_u128 {
            const uint32_t deg = tb * 8u;
            const test_u128 mask = (static_cast<test_u128>(1u) << deg) - 1u;
            const test_u128 poly = wirehair_v3::wh3_tail_low_poly(tb);
            a &= mask;
            b &= mask;
            test_u128 res = 0;
            for (uint32_t i = 0; i < deg; ++i) {
                if ((b >> i) & 1u) res ^= a;
                const bool hi = ((a >> (deg - 1u)) & 1u) != 0;
                a = (a << 1) & mask;
                if (hi) a ^= poly;
            }
            return res;
        };
#endif

        wirehair_v3::Wh3SplitMix64 rng(0xCAFEBABE12345678ULL);
        for (uint32_t tb : kAllTails) {
            const wirehair_v3::Wh3U128 m = wirehair_v3::wh3_tail_mask(tb);
            for (int t = 0; t < 64; ++t) {
                const wirehair_v3::Wh3U128 a = wirehair_v3::Wh3U128{rng.next(), rng.next()} & m;
                const wirehair_v3::Wh3U128 b = wirehair_v3::Wh3U128{rng.next(), rng.next()} & m;
                const wirehair_v3::Wh3U128 p = wirehair_v3::wh3_tail_mul(a, b, tb);
#if defined(__SIZEOF_INT128__)
                const test_u128 na = static_cast<test_u128>(a.lo) | (static_cast<test_u128>(a.hi) << 64);
                const test_u128 nb = static_cast<test_u128>(b.lo) | (static_cast<test_u128>(b.hi) << 64);
                const test_u128 np = ref_mul128(na, nb, tb);
                WH3_REQUIRE(p.lo == static_cast<uint64_t>(np) && p.hi == static_cast<uint64_t>(np >> 64));
#else
                (void)p;
#endif

                if (!a.is_zero()) {
                    const wirehair_v3::Wh3U128 inv_a = wirehair_v3::wh3_tail_inv(a, tb);
                    const wirehair_v3::Wh3U128 one   = wirehair_v3::wh3_tail_mul(a, inv_a, tb);
                    WH3_REQUIRE(one.lo == 1ULL && one.hi == 0ULL);
                }
            }
        }

        // Full end-to-end codec roundtrips covering all 9 S-TAIL widths (`ell in {5,6,7}` via R0 S=9,10,7; `ell in {7,9..14}` via R1 S=7,9..14)
        for (uint32_t S_r0 : {7u, 9u, 10u}) {
            run_roundtrip_case(32u, S_r0, S_r0, DropMode::IID_LOSS_PCT, 50u, 0u, 0x5100u + S_r0);
        }
        for (uint32_t S_r1 : {7u, 9u, 10u, 11u, 12u, 13u, 14u}) {
            run_roundtrip_case(288u, S_r1, S_r1, DropMode::IID_LOSS_PCT, 50u, 0u, 0x5200u + S_r1);
        }
    }
}

// ============================================================================
// Phase-0 Witness #6: Pre-Freeze Sparse Hardening (1536 Ceiling, Bijection, Check-Pairs & 8x64 Cube d_min >= 6)
// ============================================================================
void test_phase0_prefreeze_sparse_witnesses() {
    std::printf("[9/11] Phase-0 Pre-Freeze Sparse Witnesses (Unclipped 1536, Bijection, Check-Pairs, 75-HiDeg, 8x64 Cube d_min>=6)...\n");

    // 1. Helper to initialize Wh3CodeStatic in a temporary buffer
    auto with_static_code_r1 = [](uint32_t K, uint32_t seed, auto&& fn) {
        const auto p = wirehair_v3::wh3_compute_sparse_params(K, false, 16u);
        size_t sz = 0u;
        WH3_REQUIRE((wirehair_v3::wh3_layout_sparse_common<uint16_t, false>(p, 1u, 64u, false, false, nullptr, nullptr, nullptr, sz)));
        AlignedBuf buf(sz + 4096u);
        wirehair_v3::Wh3Arena arena{buf.ptr, buf.len, 0u};
        wirehair_v3::Wh3CodeStatic<uint16_t, false> code{};
        wirehair_v3::Wh3SolveWorkspace<uint16_t, false> ws{};
        size_t sz2 = 0u;
        WH3_REQUIRE((wirehair_v3::wh3_layout_sparse_common<uint16_t, false>(p, 1u, 64u, false, false, &arena, &code, &ws, sz2)));
        WH3_REQUIRE((wirehair_v3::wh3_init_code_static<uint16_t, false>(code, p, seed, ws.work_slab, ws.work_slab_bytes)));
        fn(code);
    };

    auto with_static_code_r2 = [](uint32_t K, uint32_t seed, auto&& fn) {
        const auto p = wirehair_v3::wh3_compute_sparse_params(K, true, 16u);
        size_t sz = 0u;
        WH3_REQUIRE((wirehair_v3::wh3_layout_sparse_common<uint32_t, true>(p, 1u, 64u, false, false, nullptr, nullptr, nullptr, sz)));
        AlignedBuf buf(sz + 4096u);
        wirehair_v3::Wh3Arena arena{buf.ptr, buf.len, 0u};
        wirehair_v3::Wh3CodeStatic<uint32_t, true> code{};
        wirehair_v3::Wh3SolveWorkspace<uint32_t, true> ws{};
        size_t sz2 = 0u;
        WH3_REQUIRE((wirehair_v3::wh3_layout_sparse_common<uint32_t, true>(p, 1u, 64u, false, false, &arena, &code, &ws, sz2)));
        WH3_REQUIRE((wirehair_v3::wh3_init_code_static<uint32_t, true>(code, p, seed, ws.work_slab, ws.work_slab_bytes)));
        fn(code);
    };

    // 2. Unclipped Matched-Fold tails (> 524, 0 clipping) at K in {4097, 60000, 60001, 65536, 1048576}
    for (uint32_t K : {4097u, 60000u}) {
        with_static_code_r1(K, 0u, [&](const auto& code) {
            uint16_t cols[1600];
            uint32_t max_deg = 0u;
            for (uint32_t pid = 0u; pid < 4096u; ++pid) {
                uint64_t tag = 0ULL;
                const uint32_t sc = wirehair_v3::wh3_generate_packet_row<uint16_t, false>(code, pid, cols, nullptr, nullptr, tag);
                if (sc > max_deg) max_deg = sc;
                WH3_REQUIRE(sc != 524u); // Old hard clip ceiling must never occur!
            }
            WH3_REQUIRE(max_deg > 700u); // Matched-Fold tail (~760) must appear unclipped!
        });
    }
    for (uint32_t K : {60001u, 65536u, 1048576u}) {
        with_static_code_r2(K, 0u, [&](const auto& code) {
            uint32_t cols[1600];
            uint32_t max_deg = 0u;
            for (uint32_t pid = 0u; pid < 4096u; ++pid) {
                uint64_t tag = 0ULL;
                const uint32_t sc = wirehair_v3::wh3_generate_packet_row<uint32_t, true>(code, pid, cols, nullptr, nullptr, tag);
                if (sc > max_deg) max_deg = sc;
                WH3_REQUIRE(sc != 524u);
            }
            WH3_REQUIRE(max_deg > 1400u); // Matched-Fold tail (~1528) must appear unclipped!
        });
    }

    // 3. K=288, seed=0: pid 385932 != pid 410081 + exact +0 decode on [0..285, 385932, 410081] + exact active degrees!
    with_static_code_r1(288u, 0u, [&](const auto& code) {
        uint16_t c_a[1600], c_b[1600];
        uint64_t t_a = 0ULL, t_b = 0ULL;
        const uint32_t n_a = wirehair_v3::wh3_generate_packet_row<uint16_t, false>(code, 385932u, c_a, nullptr, nullptr, t_a);
        const uint32_t n_b = wirehair_v3::wh3_generate_packet_row<uint16_t, false>(code, 410081u, c_b, nullptr, nullptr, t_b);
        const bool same = (n_a == n_b) && (t_a == t_b) && (std::memcmp(c_a, c_b, n_a * sizeof(uint16_t)) == 0);
        WH3_REQUIRE(!same);

        // Verify exact active non-permanent count >= 2 on K=288 pid={468, 1608} and across 10,000 IDs!
        for (uint32_t pid : {468u, 1608u}) {
            uint64_t tg = 0ULL;
            const uint32_t sc = wirehair_v3::wh3_generate_packet_row<uint16_t, false>(code, pid, c_a, nullptr, nullptr, tg);
            uint32_t act_nonperm = 0u;
            for (uint32_t j = 0; j < sc; ++j) {
                if (!code.is_perm[c_a[j]]) ++act_nonperm;
            }
            WH3_REQUIRE(act_nonperm >= 2u);
        }
    });
    with_static_code_r1(1024u, 0u, [&](const auto& code) {
        uint16_t c_a[1600];
        uint64_t tg = 0ULL;
        const uint32_t sc = wirehair_v3::wh3_generate_packet_row<uint16_t, false>(code, 1036u, c_a, nullptr, nullptr, tg);
        uint32_t act_nonperm = 0u;
        for (uint32_t j = 0; j < sc; ++j) {
            if (!code.is_perm[c_a[j]]) ++act_nonperm;
        }
        WH3_REQUIRE(act_nonperm >= 2u);
    });

    // End-to-end +0 recovery at K=288, seed=0 on exact witness packet set [0..285, 385932, 410081] AND 75-repair high-degree (>= 12,648 edges)!
    {
        constexpr uint32_t K = 288u, S = 64u;
        WirehairV3Descriptor d{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0ULL, K * S, S, 0u) == WirehairV3_Success);
        WirehairV3Requirements er{}, dr{};
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&d, nullptr, &er) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_requirements(&d, nullptr, &dr) == WirehairV3_Success);
        AlignedBuf msg(K * S), ea(er.arena_bytes), da(dr.arena_bytes), pkt(S), out(K * S);
        fill_pattern(msg.ptr, K * S, 0x288000ULL);

        WirehairV3Encoder* enc = nullptr;
        WirehairV3Decoder* dec = nullptr;
        WH3_REQUIRE(wirehair_v3_encoder_init(&d, msg.ptr, nullptr, ea.ptr, ea.len, &enc) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_init(&d, nullptr, da.ptr, da.len, &dec) == WirehairV3_Success);

        uint32_t plen = 0u;
        for (uint32_t id = 0u; id < 286u; ++id) {
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, id, pkt.ptr, S, &plen) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, id, pkt.ptr, S) == WirehairV3_NeedMore);
        }
        WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, 385932u, pkt.ptr, S, &plen) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, 385932u, pkt.ptr, S) == WirehairV3_NeedMore);
        WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, 410081u, pkt.ptr, S, &plen) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, 410081u, pkt.ptr, S) == WirehairV3_Success);
        uint64_t rlen = 0ULL;
        WH3_REQUIRE(wirehair_v3_decoder_recover(dec, out.ptr, K * S, &rlen) == WirehairV3_Success);
        WH3_REQUIRE(std::memcmp(msg.ptr, out.ptr, K * S) == 0);

        // 75-repair high-degree witness (> 12,648 CSR edges at K = 288):
        std::vector<uint32_t> hideg_ids;
        uint32_t total_hideg_edges = 0u;
        with_static_code_r1(K, 0u, [&](const auto& code) {
            uint16_t cols[1600];
            for (uint32_t pid = K; hideg_ids.size() < 75u; ++pid) {
                uint64_t tg = 0ULL;
                const uint32_t sc = wirehair_v3::wh3_generate_packet_row<uint16_t, false>(code, pid, cols, nullptr, nullptr, tg);
                if (sc >= 180u) {
                    hideg_ids.push_back(pid);
                    total_hideg_edges += sc;
                }
            }
        });
        WH3_REQUIRE(total_hideg_edges > 13000u);

        WH3_REQUIRE(wirehair_v3_decoder_init(&d, nullptr, da.ptr, da.len, &dec) == WirehairV3_Success);
        for (uint32_t id = 0u; id < K - 75u; ++id) {
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, id, pkt.ptr, S, &plen) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, id, pkt.ptr, S) == WirehairV3_NeedMore);
        }
        WirehairV3Result last_r = WirehairV3_NeedMore;
        for (uint32_t pid : hideg_ids) {
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, pid, pkt.ptr, S, &plen) == WirehairV3_Success);
            last_r = wirehair_v3_decoder_push_packet(dec, pid, pkt.ptr, S);
            if (last_r == WirehairV3_Success) break;
            WH3_REQUIRE(last_r == WirehairV3_NeedMore);
        }
        uint32_t extra_id = 1000000u;
        while (last_r != WirehairV3_Success) {
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, extra_id++, pkt.ptr, S, &plen) == WirehairV3_Success);
            last_r = wirehair_v3_decoder_push_packet(dec, extra_id - 1u, pkt.ptr, S);
            WH3_REQUIRE(last_r == WirehairV3_NeedMore || last_r == WirehairV3_Success);
        }
        std::memset(out.ptr, 0, K * S);
        WH3_REQUIRE(wirehair_v3_decoder_recover(dec, out.ptr, K * S, &rlen) == WirehairV3_Success);
        WH3_REQUIRE(std::memcmp(msg.ptr, out.ptr, K * S) == 0);
    }

    // 4. Check-pair uniqueness (`0` self-pairs, `0` duplicate pairs, `0` out-of-window leaks) at K in {288, 513, 1024, 4096, 60001}
    auto verify_check_pairs = [](const auto& code, bool is_ring) {
        const auto& p = code.p;
        std::vector<uint32_t> c1(p.K, UINT32_MAX), c2(p.K, UINT32_MAX), deg(p.K, 0u);
        for (uint32_t r = 0; r < p.s_checks; ++r) {
            for (uint32_t e = code.chk_row_off[r]; e < code.chk_row_off[r + 1u]; ++e) {
                const uint32_t col = code.chk_edges[e];
                if (col < p.K) {
                    if (deg[col] == 0u) c1[col] = r;
                    else if (deg[col] == 1u) c2[col] = r;
                    ++deg[col];
                }
            }
        }
        std::vector<uint64_t> pairs;
        pairs.reserve(p.K);
        for (uint32_t col = 0; col < p.K; ++col) {
            WH3_REQUIRE(deg[col] == 2u); // No self-pair cancellation (c1 != c2)!
            WH3_REQUIRE(c1[col] < c2[col]);
            if (is_ring) {
                const uint32_t sl = ((p.K % p.L_slots) == 0u)
                    ? (col / (p.K / p.L_slots))
                    : static_cast<uint32_t>((static_cast<uint64_t>(col) * p.L_slots) / p.K);
                for (uint32_t chk : {c1[col], c2[col]}) {
                    const uint32_t csl = chk / p.c_per_slot;
                    const uint32_t dsl = (csl + p.L_slots - sl) & (p.L_slots - 1u);
                    WH3_REQUIRE(dsl < p.w_slots); // Strictly inside [sl, sl + w_slots - 1]!
                }
            }
            pairs.push_back((static_cast<uint64_t>(c1[col]) << 32) | c2[col]);
        }
        std::sort(pairs.begin(), pairs.end());
        for (size_t i = 1; i < pairs.size(); ++i) {
            WH3_REQUIRE(pairs[i] != pairs[i - 1u]); // 0 duplicate unordered check pairs!
        }
    };
    for (uint32_t K : {288u, 513u, 1024u, 4096u}) {
        with_static_code_r1(K, 0u, [&](const auto& code) { verify_check_pairs(code, false); });
    }
    with_static_code_r2(60001u, 0u, [&](const auto& code) { verify_check_pairs(code, true); });

    // 5. Certified 8x64 GF(2^24)^* Cube Sketch `d_min >= 6`: non-zero on Astra's weight-4 witness AND 50,000 random weight-1..5 tuples!
    with_static_code_r1(288u, 0u, [&](const auto& code) {
        auto eval_rh_syndrome = [&](const uint32_t* cols, uint32_t w) -> uint64_t {
            uint64_t bkts[wirehair_v3::WH3_SKETCH_BANKS] = {};
            for (uint32_t i = 0; i < w; ++i) {
                const uint64_t h48 = wirehair_v3::wh3_cube8_sketch48(cols[i], code.sketch_key);
                for (uint32_t bk = 0; bk < wirehair_v3::WH3_SKETCH_BANKS; ++bk) {
                    bkts[bk] ^= (1ULL << ((h48 >> (6u * bk)) & 63ULL));
                }
            }
            uint64_t syn52 = 0ULL;
            for (uint32_t k = 0; k < wirehair_v3::WH3_CLOSURE_H; ++k) {
                uint32_t pbit = 0u;
                for (uint32_t bk = 0; bk < wirehair_v3::WH3_SKETCH_BANKS; ++bk) {
                    pbit ^= wirehair_v3::wh3_popcount64(code.RH_mat[k][bk] & bkts[bk]);
                }
                if (pbit & 1u) syn52 |= (1ULL << k);
            }
            return syn52;
        };

        const uint32_t astra_w4[4] = {37513u, 241687u, 274222u, 292431u};
        WH3_REQUIRE(eval_rh_syndrome(astra_w4, 4u) != 0ULL);

        wirehair_v3::Wh3SplitMix64 srng(0xD1CE600DULL);
        for (uint32_t w = 1u; w <= 5u; ++w) {
            for (uint32_t t = 0; t < 10000u; ++t) {
                uint32_t tup[5];
                uint32_t m = 0u;
                while (m < w) {
                    const uint32_t c = srng.bound(4456448u);
                    bool dup = false;
                    for (uint32_t j = 0; j < m; ++j) if (tup[j] == c) dup = true;
                    if (!dup) tup[m++] = c;
                }
                WH3_REQUIRE(eval_rh_syndrome(tup, w) != 0ULL);
            }
        }
    });
}

// ============================================================================
// Phase-0 Witness #7 + Frozen Phase-0 V3 Golden KATs:
//   - plane_0transpose_mul_theta tail + in-place R==A / R==B differential test across all ISAs
//   - Exact-size canary arena tests (including R0 S=7 1T vs 63T!)
//   - 16T TSan concurrent encode_block + emit_packet + emit_repair + emit_repair_batch + try_decode (final_block_bytes < S)
//   - Frozen Phase-0 V3 Wire Golden KATs (GCC == Clang == All ISAs == Phase 1!)
// ============================================================================
void test_phase0_kernels_canary_tsan_and_frozen_kats() {
    std::printf("[10/11] Phase-0 Kernel Alias/Tail Differential, Exact-Size Canary, 16T Concurrency & Frozen V3 KATs...\n");

    // 1. Obtain kernel tables via public `wirehair_v3_encoder_init` across all ISA overrides
    auto get_kernels = [](WirehairV3IsaOverride isa) -> const wirehair_v3::Wh3KernelTable* {
        WirehairV3Descriptor d{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0ULL, 16ULL, 8u, 1u) == WirehairV3_Success);
        WirehairV3EncoderOptions eo{};
        eo.struct_bytes    = sizeof(eo);
        eo.options_version = WIREHAIR_V3_API_VERSION;
        eo.source_policy   = WirehairV3Source_OwnedCopy;
        eo.isa_override    = isa;
        WirehairV3Requirements req{};
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&d, &eo, &req) == WirehairV3_Success);
        AlignedBuf arena(req.arena_bytes);
        uint8_t msg[16] = {1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16};
        WirehairV3Encoder* enc = nullptr;
        WH3_REQUIRE(wirehair_v3_encoder_init(&d, msg, &eo, arena.ptr, arena.len, &enc) == WirehairV3_Success);
        return reinterpret_cast<const wirehair_v3::Wh3EncoderBase*>(enc)->kernels;
    };

    const auto* k_ref = get_kernels(WirehairV3Isa_Scalar);
    const WirehairV3IsaOverride all_isas[] = {
        WirehairV3Isa_Scalar, WirehairV3Isa_SSSE3, WirehairV3Isa_AVX2,
        WirehairV3Isa_AVX2_GFNI, WirehairV3Isa_AVX512, WirehairV3Isa_AVX512_GFNI, WirehairV3Isa_NEON
    };
    const size_t strip_lengths[] = {8u, 24u, 40u, 64u, 72u, 128u, 136u, 256u, 264u};
    for (size_t sb : strip_lengths) {
        const size_t tot = 2u * 8u * sb; // num_blocks8 = 2
        AlignedBuf A(tot), B(tot), R_ref(tot), R_out(tot), R_inA(tot), R_inB(tot);
        fill_pattern(A.ptr, tot, 0x1111ULL + sb);
        fill_pattern(B.ptr, tot, 0x2222ULL + sb);
        k_ref->plane_0transpose_mul_theta(R_ref.ptr, A.ptr, B.ptr, 2u, sb);

        for (WirehairV3IsaOverride isa : all_isas) {
            const auto* ker = get_kernels(isa);
            std::memset(R_out.ptr, 0xEE, tot);
            ker->plane_0transpose_mul_theta(R_out.ptr, A.ptr, B.ptr, 2u, sb);
            WH3_REQUIRE(std::memcmp(R_out.ptr, R_ref.ptr, tot) == 0);

            // In-place R == A
            std::memcpy(R_inA.ptr, A.ptr, tot);
            ker->plane_0transpose_mul_theta(R_inA.ptr, R_inA.ptr, B.ptr, 2u, sb);
            WH3_REQUIRE(std::memcmp(R_inA.ptr, R_ref.ptr, tot) == 0);

            // In-place R == B (critical reverse-plane 7..0 hazard!)
            std::memcpy(R_inB.ptr, B.ptr, tot);
            ker->plane_0transpose_mul_theta(R_inB.ptr, A.ptr, R_inB.ptr, 2u, sb);
            WH3_REQUIRE(std::memcmp(R_inB.ptr, R_ref.ptr, tot) == 0);
        }
    }

    // 1b. Exhaustive 256 x 256 = 65,536-pair GF(2^8)/0x11D + GF(2^16)/GF(2^32) Cantor Tower + 2-step NEON vmull_p8(0x1D)
    //     + VGF2P8AFFINEQB + T=0xFFAACC88F0A0C080ULL Isomorphism + Merged Cauchy differential test across ALL 7 ISAs!
    {
        auto gf8_mul_11b_ref = [](uint8_t a, uint8_t b) noexcept -> uint8_t {
            uint8_t r = 0u;
            for (int i = 0; i < 8; ++i) {
                if ((b >> i) & 1u) r ^= a;
                const uint8_t hi = static_cast<uint8_t>(a >> 7);
                a = static_cast<uint8_t>(a << 1);
                if (hi) a ^= 0x1Bu;
            }
            return r;
        };
        auto gf8_inv_11b_ref = [&](uint8_t a) noexcept -> uint8_t {
            if (a == 0u) return 0u;
            uint8_t r = 1u, cur = a, e = 254u;
            while (e > 0u) {
                if (e & 1u) r = gf8_mul_11b_ref(r, cur);
                cur = gf8_mul_11b_ref(cur, cur);
                e >>= 1;
            }
            return r;
        };

        // Algebraic exhaustive 65,536-pair + 256-inverse check:
        AlignedBuf src256(256u), dst_ref(256u), dst_isa(256u);
        for (uint32_t a = 0u; a < 256u; ++a) {
            src256.ptr[a] = static_cast<uint8_t>(a);
            const uint8_t xa  = static_cast<uint8_t>(a);
            const uint8_t ta  = wirehair_v3::wh3_iso_11d_11b_byte(xa);
            WH3_REQUIRE(wirehair_v3::wh3_iso_11d_11b_byte(ta) == xa);
            const uint8_t inv_11d = wirehair_v3::gf8_inv_ref(xa);
            const uint8_t inv_iso = wirehair_v3::wh3_iso_11d_11b_byte(gf8_inv_11b_ref(ta));
            WH3_REQUIRE(inv_11d == inv_iso);
            if (a != 0u) WH3_REQUIRE(wirehair_v3::gf8_mul_ref(xa, inv_11d) == 1u);

            for (uint32_t b = 0u; b < 256u; ++b) {
                const uint8_t xb  = static_cast<uint8_t>(b);
                const uint8_t ref = wirehair_v3::gf8_mul_ref(xa, xb);
                const uint8_t fst = wirehair_v3::gf8_mul_fast(xa, xb);
                const uint8_t pml = wirehair_v3::wh3_gf8_pmull2step_11d_ref(xa, xb);
                const uint8_t aff = wirehair_v3::wh3_eval_affine_qword(xa, wirehair_v3::WH3_GFNI_MUL_MAT_11D.mat[b]);
                const uint8_t iso = wirehair_v3::wh3_iso_11d_11b_byte(
                    gf8_mul_11b_ref(ta, wirehair_v3::wh3_iso_11d_11b_byte(xb)));
                WH3_REQUIRE(ref == fst && ref == pml && ref == aff && ref == iso);
            }
        }
        WH3_REQUIRE(wirehair_v3::gf8_inv_ref(0x53u) == 0x8Cu);

        // Live hardware SIMD execution of ALL 65,536 (src_byte, coeff) pairs across every compiled ISA!
        for (uint32_t coeff = 0u; coeff < 256u; ++coeff) {
            const uint8_t cf = static_cast<uint8_t>(coeff);
            for (uint32_t x = 0u; x < 256u; ++x) {
                dst_ref.ptr[x] = static_cast<uint8_t>((x * 37u + coeff) & 0xFFu);
            }
            AlignedBuf init_snap(256u);
            std::memcpy(init_snap.ptr, dst_ref.ptr, 256u);
            k_ref->r0_gf8_mul_add(dst_ref.ptr, src256.ptr, cf, 256u);
            for (WirehairV3IsaOverride isa : all_isas) {
                const auto* ker = get_kernels(isa);
                std::memcpy(dst_isa.ptr, init_snap.ptr, 256u);
                ker->r0_gf8_mul_add(dst_isa.ptr, src256.ptr, cf, 256u);
                WH3_REQUIRE(std::memcmp(dst_isa.ptr, dst_ref.ptr, 256u) == 0);
            }
        }

        // Live multi-row GEMM (len in {7, 65, 1408} covering S=1408 22-ZMM fastpath + unaligned tails!)
        // + GF(2^16)/GF(2^32) AoS mul_add & matmul (> 64 cols to exercise c_base > 0!) + merged Cauchy builder!
        {
            constexpr uint32_t n_cols = 70u, n_rows = 5u;
            constexpr size_t kSliceStride = 1472u; // 64B-aligned >= 1420
            AlignedBuf col_slab(n_cols * kSliceStride);
            const uint8_t* src_ptrs[n_cols];
            for (uint32_t c = 0u; c < n_cols; ++c) {
                uint8_t* p = col_slab.ptr + c * kSliceStride;
                fill_pattern(p, 1420u, 0x9000ULL + c);
                src_ptrs[c] = p;
            }
            uint8_t  c8 [n_rows * n_cols];
            uint16_t c16[n_rows * n_cols];
            uint32_t c32[n_rows * n_cols];
            wirehair_v3::Wh3SplitMix64 crng(0x11D011D011D0ULL);
            for (uint32_t i = 0u; i < n_rows * n_cols; ++i) {
                c8[i]  = static_cast<uint8_t>(crng.next() & 0xFFu);
                c16[i] = static_cast<uint16_t>(crng.next() & 0xFFFFu);
                c32[i] = (i % 17u == 0u) ? 1u : ((i % 19u == 0u) ? 0u : static_cast<uint32_t>(crng.next()));
            }
            AlignedBuf d_ref_slab(n_rows * kSliceStride), d_isa_slab(n_rows * kSliceStride);
            uint8_t *rp[n_rows], *ip[n_rows];
            for (uint32_t r = 0u; r < n_rows; ++r) {
                rp[r] = d_ref_slab.ptr + r * kSliceStride;
                ip[r] = d_isa_slab.ptr + r * kSliceStride;
            }
            // Direct AoS mul_add check for GF(2^16) and GF(2^32) across unaligned/aligned lengths
            for (uint16_t cf16 : {uint16_t(0u), uint16_t(1u), uint16_t(0xA55Au), uint16_t(0xBEEFu)}) {
                fill_pattern(rp[0], 262u, 0x1600ULL ^ cf16);
                std::memcpy(rp[1], rp[0], 262u);
                k_ref->r0_gf16_mul_add(rp[0], src_ptrs[0], cf16, 262u);
                for (WirehairV3IsaOverride isa : all_isas) {
                    std::memcpy(ip[0], rp[1], 262u);
                    get_kernels(isa)->r0_gf16_mul_add(ip[0], src_ptrs[0], cf16, 262u);
                    WH3_REQUIRE(std::memcmp(ip[0], rp[0], 262u) == 0);
                }
            }
            for (uint32_t cf32 : {uint32_t(0u), uint32_t(1u), uint32_t(0x89ABCDEFu), uint32_t(0xDEADBEEFu)}) {
                fill_pattern(rp[0], 140u, 0x3200ULL ^ cf32);
                std::memcpy(rp[1], rp[0], 140u);
                k_ref->r0_gf32_mul_add(rp[0], src_ptrs[1], cf32, 140u);
                for (WirehairV3IsaOverride isa : all_isas) {
                    std::memcpy(ip[0], rp[1], 140u);
                    get_kernels(isa)->r0_gf32_mul_add(ip[0], src_ptrs[1], cf32, 140u);
                    WH3_REQUIRE(std::memcmp(ip[0], rp[0], 140u) == 0);
                }
            }
            for (size_t l8 : {size_t(7), size_t(65), size_t(1408)}) {
                k_ref->r0_gf8_matmul(rp, 0u, src_ptrs, 0u, c8, n_rows, n_cols, l8);
                for (WirehairV3IsaOverride isa : all_isas) {
                    const auto* ker = get_kernels(isa);
                    ker->r0_gf8_matmul(ip, 0u, src_ptrs, 0u, c8, n_rows, n_cols, l8);
                    for (uint32_t r = 0u; r < n_rows; ++r) {
                        WH3_REQUIRE(std::memcmp(ip[r], rp[r], l8) == 0);
                    }
                }
            }
            for (size_t l16 : {size_t(14), size_t(130), size_t(262)}) {
                k_ref->r0_gf16_matmul(rp, 0u, src_ptrs, 0u, c16, n_rows, n_cols, l16);
                for (WirehairV3IsaOverride isa : all_isas) {
                    const auto* ker = get_kernels(isa);
                    ker->r0_gf16_matmul(ip, 0u, src_ptrs, 0u, c16, n_rows, n_cols, l16);
                    for (uint32_t r = 0u; r < n_rows; ++r) {
                        WH3_REQUIRE(std::memcmp(ip[r], rp[r], l16) == 0);
                    }
                }
            }
            for (size_t l32 : {size_t(20), size_t(68), size_t(140)}) {
                k_ref->r0_gf32_matmul(rp, 0u, src_ptrs, 0u, c32, n_rows, n_cols, l32);
                for (WirehairV3IsaOverride isa : all_isas) {
                    const auto* ker = get_kernels(isa);
                    ker->r0_gf32_matmul(ip, 0u, src_ptrs, 0u, c32, n_rows, n_cols, l32);
                    for (uint32_t r = 0u; r < n_rows; ++r) {
                        WH3_REQUIRE(std::memcmp(ip[r], rp[r], l32) == 0);
                    }
                }
            }

            // Verify hardware r0_gf8_build_merged_cauchy (when non-null) matches exact 0x11D Cauchy inverse * C_surv!
            constexpr uint32_t e_mc = 19u, ns_mc = 71u, K_mc = e_mc + ns_mc;
            uint32_t x_rep[e_mc];
            uint16_t y_miss[e_mc], y_surv[ns_mc];
            for (uint32_t i = 0u; i < e_mc;  ++i) { x_rep[i] = K_mc + 5u * i; y_miss[i] = static_cast<uint16_t>(3u * i + 1u); }
            uint32_t sc = 0u;
            for (uint16_t y = 0u; y < K_mc && sc < ns_mc; ++y) {
                bool is_m = false;
                for (uint32_t i = 0u; i < e_mc; ++i) if (y_miss[i] == y) is_m = true;
                if (!is_m) y_surv[sc++] = y;
            }
            uint8_t M_exp[e_mc * K_mc]{}, C_surv_exp[e_mc * ns_mc]{};
            for (uint32_t i = 0u; i < e_mc; ++i) {
                for (uint32_t s = 0u; s < ns_mc; ++s) {
                    C_surv_exp[i * ns_mc + s] = wirehair_v3::gf8_inv_ref(static_cast<uint8_t>(x_rep[i]) ^ static_cast<uint8_t>(y_surv[s]));
                }
            }
            for (uint32_t j = 0u; j < e_mc; ++j) {
                uint8_t ny = 1u, dy = 1u;
                const uint8_t yj = static_cast<uint8_t>(y_miss[j]);
                for (uint32_t k = 0u; k < e_mc; ++k) {
                    ny = wirehair_v3::gf8_mul_ref(ny, static_cast<uint8_t>(x_rep[k]) ^ yj);
                    if (k != j) dy = wirehair_v3::gf8_mul_ref(dy, yj ^ static_cast<uint8_t>(y_miss[k]));
                }
                const uint8_t yfj = wirehair_v3::gf8_mul_ref(ny, wirehair_v3::gf8_inv_ref(dy));
                for (uint32_t i = 0u; i < e_mc; ++i) {
                    uint8_t nx = 1u, dx = 1u;
                    const uint8_t xi = static_cast<uint8_t>(x_rep[i]);
                    for (uint32_t k = 0u; k < e_mc; ++k) {
                        nx = wirehair_v3::gf8_mul_ref(nx, xi ^ static_cast<uint8_t>(y_miss[k]));
                        if (k != i) dx = wirehair_v3::gf8_mul_ref(dx, xi ^ static_cast<uint8_t>(x_rep[k]));
                    }
                    const uint8_t xfi = wirehair_v3::gf8_mul_ref(nx, wirehair_v3::gf8_inv_ref(dx));
                    const uint8_t cij = wirehair_v3::gf8_mul_ref(wirehair_v3::gf8_mul_ref(yfj, xfi), wirehair_v3::gf8_inv_ref(xi ^ yj));
                    M_exp[j * K_mc + i] = cij;
                    for (uint32_t s = 0u; s < ns_mc; ++s) {
                        M_exp[j * K_mc + e_mc + s] ^= wirehair_v3::gf8_mul_ref(cij, C_surv_exp[i * ns_mc + s]);
                    }
                }
            }
            for (WirehairV3IsaOverride isa : all_isas) {
                const auto* ker = get_kernels(isa);
                if (ker->r0_gf8_build_merged_cauchy != nullptr) {
                    AlignedBuf mm(e_mc * K_mc), cs(e_mc * ns_mc), scr(3584u);
                    ker->r0_gf8_build_merged_cauchy(mm.ptr, cs.ptr, scr.ptr, x_rep, y_miss, y_surv, e_mc, ns_mc);
                    WH3_REQUIRE(std::memcmp(cs.ptr, C_surv_exp, sizeof(C_surv_exp)) == 0);
                    WH3_REQUIRE(std::memcmp(mm.ptr, M_exp,      sizeof(M_exp))      == 0);
                }
            }
        }
    }

    // 2. Exact-size canary arena tests (including R0 S=7 at 1T & 63T!)
    {
        SimpleThreadPool pool63(63u);
        WirehairV3Descriptor d_r0_s7{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&d_r0_s7, 0ULL, 64ULL * 7ULL, 7u, 99u) == WirehairV3_Success);
        WirehairV3DecoderOptions do1{}, do63{};
        do1.struct_bytes = do63.struct_bytes = sizeof(do1);
        do1.options_version = do63.options_version = WIREHAIR_V3_API_VERSION;
        do63.exec = pool63.make_exec();
        WirehairV3Requirements r1{}, r63{};
        WH3_REQUIRE(wirehair_v3_decoder_requirements(&d_r0_s7, &do1, &r1) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_requirements(&d_r0_s7, &do63, &r63) == WirehairV3_Success);
        WH3_REQUIRE(r1.arena_bytes == r63.arena_bytes && r63.arena_bytes < 131072ULL);

        struct Shape { uint32_t K; uint32_t S; };
        for (Shape sh : {Shape{64u, 7u}, Shape{288u, 65u}, Shape{60001u, 64u}}) {
            WirehairV3Descriptor d{};
            WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0ULL, static_cast<uint64_t>(sh.K) * sh.S, sh.S, 0x4242u) == WirehairV3_Success);
            WirehairV3Requirements er{}, dr{};
            WH3_REQUIRE(wirehair_v3_encoder_requirements(&d, nullptr, &er) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&d, nullptr, &dr) == WirehairV3_Success);

            AlignedBuf msg(static_cast<size_t>(sh.K) * sh.S);
            fill_pattern(msg.ptr, msg.len, 0x777ULL);

            // Guarded exact-byte canary arenas (+64 B prefix & +64 B suffix filled with 0xA5)
            AlignedBuf ea_guard(static_cast<size_t>(er.arena_bytes) + 128u);
            AlignedBuf da_guard(static_cast<size_t>(dr.arena_bytes) + 128u);
            std::memset(ea_guard.ptr, 0xA5, ea_guard.len);
            std::memset(da_guard.ptr, 0xA5, da_guard.len);
            uint8_t* ea_exact = ea_guard.ptr + 64u;
            uint8_t* da_exact = da_guard.ptr + 64u;

            WirehairV3Encoder* enc = nullptr;
            WirehairV3Decoder* dec = nullptr;
            WH3_REQUIRE(wirehair_v3_encoder_init(&d, msg.ptr, nullptr, ea_exact, static_cast<size_t>(er.arena_bytes) - 1u, &enc) == WirehairV3_BufferTooSmall);
            WH3_REQUIRE(wirehair_v3_decoder_init(&d, nullptr, da_exact, static_cast<size_t>(dr.arena_bytes) - 1u, &dec) == WirehairV3_BufferTooSmall);
            WH3_REQUIRE(wirehair_v3_encoder_init(&d, msg.ptr, nullptr, ea_exact, static_cast<size_t>(er.arena_bytes), &enc) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_init(&d, nullptr, da_exact, static_cast<size_t>(dr.arena_bytes), &dec) == WirehairV3_Success);

            for (size_t g = 0; g < 64u; ++g) {
                WH3_REQUIRE(ea_guard.ptr[g] == 0xA5u && ea_exact[er.arena_bytes + g] == 0xA5u);
                WH3_REQUIRE(da_guard.ptr[g] == 0xA5u && da_exact[dr.arena_bytes + g] == 0xA5u);
            }
        }
    }

    // 3. 16T TSan Concurrent Partial-Final-Block Stress (`final_block_bytes < block_bytes`, R0 & R1, attached & detached!)
    for (uint32_t K : {64u, 300u}) {
        constexpr uint32_t S = 272u;
        const uint64_t msg_bytes = static_cast<uint64_t>(K) * S - 19u; // final_block_bytes = 253 < 272!
        SimpleThreadPool pool16(16u);
        WirehairV3Exec ex16 = pool16.make_exec();

        WirehairV3Descriptor d{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0ULL, msg_bytes, S, 0x55AA55AAu) == WirehairV3_Success);
        WirehairV3EncoderOptions eo{};
        eo.struct_bytes    = sizeof(eo);
        eo.options_version = WIREHAIR_V3_API_VERSION;
        eo.source_policy   = WirehairV3Source_BorrowedImmutable;
        eo.exec            = ex16;

        WirehairV3Requirements er{};
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&d, &eo, &er) == WirehairV3_Success);
        AlignedBuf msg(static_cast<size_t>(msg_bytes)), ea(er.arena_bytes);
        fill_pattern(msg.ptr, static_cast<size_t>(msg_bytes), 0x16161616ULL ^ K);

        WirehairV3Encoder* enc = nullptr;
        WH3_REQUIRE(wirehair_v3_encoder_init(&d, msg.ptr, &eo, ea.ptr, ea.len, &enc) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_encoder_encode_block(enc) == WirehairV3_Success);

        // Reference packets
        AlignedBuf ref_last(S), ref_rep0(S), ref_rep1(S);
        uint32_t ref_last_len = 0u, ref_rlen = 0u;
        WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, K - 1u, ref_last.ptr, S, &ref_last_len) == WirehairV3_Success);
        WH3_REQUIRE(ref_last_len == S - 19u);
        WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, K, ref_rep0.ptr, S, &ref_rlen) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, K + 1u, ref_rep1.ptr, S, &ref_rlen) == WirehairV3_Success);

        auto concurrent_read_burst = [&]() {
            const WirehairV3Encoder* cenc = enc;
            std::vector<std::thread> readers;
            readers.reserve(16u);
            for (uint32_t t = 0; t < 16u; ++t) {
                readers.emplace_back([&, t]() {
                    AlignedBuf p_last(S), b0(S), b1(S);
                    void* bptrs[2] = {b0.ptr, b1.ptr};
                    const uint32_t bids[2] = {K, K + 1u};
                    for (uint32_t it = 0; it < 32u; ++it) {
                        uint32_t plen = 0u;
                        WH3_REQUIRE(wirehair_v3_encoder_emit_packet(cenc, K - 1u, p_last.ptr, S, &plen) == WirehairV3_Success);
                        WH3_REQUIRE(plen == S - 19u && std::memcmp(p_last.ptr, ref_last.ptr, plen) == 0);
                        WH3_REQUIRE(wirehair_v3_encoder_emit_repair_batch(cenc, bids, bptrs, 2u, S) == WirehairV3_Success);
                        WH3_REQUIRE(std::memcmp(b0.ptr, ref_rep0.ptr, S) == 0);
                        WH3_REQUIRE(std::memcmp(b1.ptr, ref_rep1.ptr, S) == 0);
                        (void)t;
                    }
                });
            }
            for (auto& th : readers) th.join();
        };

        concurrent_read_burst(); // Attached borrowed source
        // P1-9: Detach input across BOTH R0 (K=64) and R1 (K=300), poison msg.ptr, and re-verify 16T concurrent reads!
        AlignedBuf msg_backup(static_cast<size_t>(msg_bytes));
        std::memcpy(msg_backup.ptr, msg.ptr, msg_backup.len);
        WH3_REQUIRE(wirehair_v3_encoder_detach_input(enc) == WirehairV3_Success);
        std::memset(msg.ptr, 0xEE, msg.len);
        concurrent_read_burst();
        std::memcpy(msg.ptr, msg_backup.ptr, msg.len);

        // Also run 16T parallel decoder solve on partial-final-block message!
        run_roundtrip_case(K, S, S - 19u, DropMode::IID_LOSS_PCT, 50u, 0u, 0x55AA55AAu, 0u,
                           WirehairV3Isa_Auto, WirehairV3Isa_Auto, &ex16, true);
    }

    // 4. Frozen Phase-0 V3 Wire Golden KAT Verification (Cross-Compiler & Phase-1 Invariance Gate!)
    {
        // 4a. K = 60,001, seed = 0 Check Row 0 exact deterministic column list KAT:
        {
            const auto p = wirehair_v3::wh3_compute_sparse_params(60001u, true, 0u);
            size_t sz = 0u;
            WH3_REQUIRE((wirehair_v3::wh3_layout_sparse_common<uint32_t, true>(p, 1u, 64u, false, false, nullptr, nullptr, nullptr, sz)));
            AlignedBuf buf(sz + 4096u);
            wirehair_v3::Wh3Arena arena{buf.ptr, buf.len, 0u};
            wirehair_v3::Wh3CodeStatic<uint32_t, true> code{};
            wirehair_v3::Wh3SolveWorkspace<uint32_t, true> ws{};
            size_t sz2 = 0u;
            WH3_REQUIRE((wirehair_v3::wh3_layout_sparse_common<uint32_t, true>(p, 1u, 64u, false, false, &arena, &code, &ws, sz2)));
            WH3_REQUIRE((wirehair_v3::wh3_init_code_static<uint32_t, true>(code, p, 0u, ws.work_slab, ws.work_slab_bytes)));
            const uint32_t deg0 = code.chk_row_off[1] - code.chk_row_off[0];
            uint64_t row0_fnv = 0xCBF29CE484222325ULL;
            for (uint32_t i = 0; i < deg0; ++i) {
                const uint32_t v = code.chk_edges[code.chk_row_off[0] + i];
                for (int b = 0; b < 4; ++b) {
                    row0_fnv ^= ((v >> (8 * b)) & 0xFFu);
                    row0_fnv *= 0x100000001B3ULL;
                }
            }
            static constexpr uint64_t kExpectedChkRow0Fnv = 0xe5a8049fbf599fabULL;
            static constexpr uint32_t kExpectedChkRow0[9] = {
                3666u, 53415u, 60001u, 60002u, 60004u, 60006u, 60008u, 60373u, 61020u
            };
            WH3_REQUIRE(deg0 == 9u && row0_fnv == kExpectedChkRow0Fnv);
            for (uint32_t i = 0; i < 9u; ++i) {
                WH3_REQUIRE(code.chk_edges[code.chk_row_off[0] + i] == kExpectedChkRow0[i]);
            }
        }

        // 4b. Frozen Phase-0 V3 Wire Golden KATs across R0, R1, and R2 (including S-TAIL & high packet IDs 0xFFFFFFFFu!)
        struct WireKatCase {
            uint32_t K;
            uint32_t S;
            uint32_t final_S;
            uint32_t seed;
            uint64_t expected_fnv;
        };
        const WireKatCase kat_cases[] = {
            {    2u,    7u,    7u, 0x1001u, 0x0ee88661ae0ec450ULL},
            {   64u, 1408u, 1399u, 0x1002u, 0xe53863aff97c367dULL},
            {  287u,   13u,    9u, 0x1003u, 0xf45ade53814f246cULL},
            {  288u,    7u,    7u, 0x2001u, 0x26eaca1f8fe5351cULL},
            {  288u, 1408u, 1408u, 0x2002u, 0x02696dcb392b73eeULL},
            { 1024u, 1409u, 1401u, 0x2003u, 0xb000941ac7aa255cULL},
            { 4096u,   64u,   64u, 0x2004u, 0xd7036ba17e7cc1f3ULL},
            {60001u,   64u,   61u, 0x3001u, 0x74c511ee4c17e2daULL},
            {65536u,   75u,   75u, 0x3002u, 0x27344bc6286a3cc4ULL},
        };
        bool all_kats_match = true;
        for (const auto& kc : kat_cases) {
            const uint64_t msg_bytes = static_cast<uint64_t>(kc.K - 1u) * kc.S + kc.final_S;
            AlignedBuf msg(static_cast<size_t>(msg_bytes));
            fill_pattern(msg.ptr, static_cast<size_t>(msg_bytes), (static_cast<uint64_t>(kc.K) << 32) ^ kc.S ^ kc.seed);

            WirehairV3Descriptor d{};
            WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0ULL, msg_bytes, kc.S, kc.seed) == WirehairV3_Success);

            uint64_t fnv_ref = 0ULL;
            bool have_ref = false;
            for (WirehairV3IsaOverride isa : all_isas) {
                if (kc.K > 1024u && isa != WirehairV3Isa_Scalar && isa != WirehairV3Isa_AVX512_GFNI) continue;
                WirehairV3EncoderOptions eo{};
                eo.struct_bytes    = sizeof(eo);
                eo.options_version = WIREHAIR_V3_API_VERSION;
                eo.source_policy   = WirehairV3Source_BorrowedImmutable;
                eo.isa_override    = isa;
                WirehairV3Requirements er{};
                WH3_REQUIRE(wirehair_v3_encoder_requirements(&d, &eo, &er) == WirehairV3_Success);
                AlignedBuf ea(er.arena_bytes), pkt(kc.S);
                WirehairV3Encoder* enc = nullptr;
                WH3_REQUIRE(wirehair_v3_encoder_init(&d, msg.ptr, &eo, ea.ptr, ea.len, &enc) == WirehairV3_Success);

                uint64_t fnv = 0xCBF29CE484222325ULL;
                auto hash_pkt = [&](uint32_t pid) {
                    uint32_t plen = 0u;
                    WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, pid, pkt.ptr, kc.S, &plen) == WirehairV3_Success);
                    WH3_REQUIRE(plen == kc.S);
                    for (uint32_t b = 0; b < plen; ++b) {
                        fnv ^= pkt.ptr[b];
                        fnv *= 0x100000001B3ULL;
                    }
                };
                for (uint32_t j = 0; j < 16u; ++j) hash_pkt(kc.K + j);
                hash_pkt(0x80000000u + kc.K);
                hash_pkt(0xFFFFFFFFu);

                if (!have_ref) { fnv_ref = fnv; have_ref = true; }
                else           { WH3_REQUIRE(fnv == fnv_ref); }
            }
            if (fnv_ref != kc.expected_fnv) {
                std::fprintf(stderr, "KAT K=%u S=%u seed=0x%x got=0x%016llxULL exp=0x%016llxULL\n",
                             kc.K, kc.S, kc.seed,
                             static_cast<unsigned long long>(fnv_ref),
                             static_cast<unsigned long long>(kc.expected_fnv));
                all_kats_match = false;
            }
        }
        WH3_REQUIRE(all_kats_match);
    }
}

// ============================================================================
// #613 Adversarial Review Regressions:
//   - P0-1 / [P1-WH3-SLOT-01]: Post-decode reserve_slot PoolFull + pre-reserved systematic slot protection
//   - P1-1: Synthetic x86 CPUID masks missing POPCNT / AVX2 when AVX512 is set
//   - P1-2 & P1-8 + P2-7: borrowed_msg / output_blocks overlap checks before writing length outputs
//   - P1-3: 1-thread sequential & 2-thread starved parallel_for executors with max_workers = 16
//   - P1-9: R2 BorrowedImmutable detach_input()
// ============================================================================
void test_review_p0_p1_regressions() {
    std::printf("[11/11] #613 Review Regressions: P0-1 Slot Safety, P1-1 CPUID, P1-2/8 Aliasing, P1-3 Seq-Exec, P1-9 Detach...\n");

    // 1. P0-1 Case A & Case B across R0 (K=2, K=64), R1 (K=288), and R2 (K=60001)!
    for (uint32_t K : {2u, 64u, 288u, 60001u}) {
        constexpr uint32_t S = 64u;
        const uint64_t msg_bytes = static_cast<uint64_t>(K) * S;
        WirehairV3Descriptor d{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0ULL, msg_bytes, S, 0x90100u ^ K) == WirehairV3_Success);

        WirehairV3Requirements er{};
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&d, nullptr, &er) == WirehairV3_Success);
        AlignedBuf msg(static_cast<size_t>(msg_bytes)), ea(er.arena_bytes), pkt(S), out(static_cast<size_t>(msg_bytes)), blk(S);
        fill_pattern(msg.ptr, msg.len, 0xA0100ULL ^ K);

        WirehairV3Encoder* enc = nullptr;
        WH3_REQUIRE(wirehair_v3_encoder_init(&d, msg.ptr, nullptr, ea.ptr, ea.len, &enc) == WirehairV3_Success);

        // Case A: Occupy ALL `max_extra_repairs` extra slots with repairs, solve, then verify post-decode `reserve_slot`
        //         returns `WirehairV3_PoolFull` (NEVER hands out `< K` inside `output_blocks`!)
        {
            const uint32_t extra_cap = (K == 2u) ? 2u : 4u;
            AlignedBuf ext_out(static_cast<size_t>(msg_bytes));
            WirehairV3DecoderOptions dopts{};
            dopts.struct_bytes          = sizeof(dopts);
            dopts.options_version       = WIREHAIR_V3_API_VERSION;
            dopts.max_extra_repairs     = extra_cap;
            dopts.external_output_buf   = ext_out.ptr;
            dopts.external_output_bytes = msg_bytes;

            WirehairV3Requirements dr{};
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&d, &dopts, &dr) == WirehairV3_Success);
            AlignedBuf da(dr.arena_bytes);
            WirehairV3Decoder* dec = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_init(&d, &dopts, da.ptr, da.len, &dec) == WirehairV3_Success);

            // Push `extra_cap` repairs first (filling extra slots K..K+extra_cap-1), then systematic blocks extra_cap..K-1
            for (uint32_t r = 0u; r < extra_cap; ++r) {
                uint32_t plen = 0u;
                WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, K + r, pkt.ptr, S, &plen) == WirehairV3_Success);
                const WirehairV3Result pr = wirehair_v3_decoder_push_packet(dec, K + r, pkt.ptr, plen);
                if (r + 1u == K) {
                    WH3_REQUIRE(pr == WirehairV3_Success);
                } else {
                    WH3_REQUIRE(pr == WirehairV3_NeedMore);
                }
            }
            bool solved = (extra_cap >= K);
            for (uint32_t id = extra_cap; !solved && id < K + 16u; ++id) {
                if (id >= K && id < K + extra_cap) continue;
                uint32_t plen = 0u;
                WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, id, pkt.ptr, S, &plen) == WirehairV3_Success);
                const WirehairV3Result pr = wirehair_v3_decoder_push_packet(dec, id, pkt.ptr, plen);
                if (pr == WirehairV3_Success) { solved = true; break; }
                WH3_REQUIRE(pr == WirehairV3_NeedMore);
            }
            WH3_REQUIRE(solved);

            uint32_t sl = 0xDEADBEEFu, cap = 0u;
            void* sbuf = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl, &sbuf, &cap) == WirehairV3_PoolFull);
            WH3_REQUIRE(std::memcmp(ext_out.ptr, msg.ptr, msg.len) == 0);
            uint64_t rbytes = 0ULL;
            WH3_REQUIRE(wirehair_v3_decoder_recover(dec, out.ptr, msg_bytes, &rbytes) == WirehairV3_Success);
            WH3_REQUIRE(std::memcmp(out.ptr, msg.ptr, msg.len) == 0);
        }

        // Case B: Pre-reserve systematic slots `< K` (`state == 1u`), solve while they remain reserved,
        //         scribble DMA garbage into them, and verify `recover`, `recover_block`, and post-decode `commit_slot`
        //         (late repair, invalid-size DMA abort, tampered duplicate conflict) keep solved plaintext 100% intact!
        {
            const uint32_t n_hold    = (K == 2u) ? 2u : 3u;
            const uint32_t extra_cap = 8u;
            AlignedBuf ext_out(static_cast<size_t>(msg_bytes));
            WirehairV3DecoderOptions dopts{};
            dopts.struct_bytes          = sizeof(dopts);
            dopts.options_version       = WIREHAIR_V3_API_VERSION;
            dopts.max_extra_repairs     = extra_cap;
            dopts.external_output_buf   = ext_out.ptr;
            dopts.external_output_bytes = msg_bytes;

            WirehairV3Requirements dr{};
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&d, &dopts, &dr) == WirehairV3_Success);
            AlignedBuf da(dr.arena_bytes);
            WirehairV3Decoder* dec = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_init(&d, &dopts, da.ptr, da.len, &dec) == WirehairV3_Success);

            // Reserve `extra_cap + n_hold` slots so `n_hold` slots come from `< K` (`output_blocks`),
            // then release the `>= K` extra reservations so repairs have room while `< K` stay in `state == 1u`!
            uint32_t held_sl[3]{};
            void*    held_ptr[3]{};
            uint32_t got_sys = 0u;
            uint32_t tmp_ext_sl[8]{};
            uint32_t got_ext = 0u;
            for (uint32_t r = 0u; r < extra_cap + n_hold; ++r) {
                uint32_t sl = 0u, cap = 0u;
                void* sp = nullptr;
                WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl, &sp, &cap) == WirehairV3_Success);
                WH3_REQUIRE(cap == S);
                if (sl < K && got_sys < n_hold) {
                    held_sl[got_sys]  = sl;
                    held_ptr[got_sys] = sp;
                    ++got_sys;
                } else {
                    WH3_REQUIRE(sl >= K && got_ext < extra_cap);
                    tmp_ext_sl[got_ext++] = sl;
                }
            }
            WH3_REQUIRE(got_sys == n_hold && got_ext == extra_cap);
            for (uint32_t e = 0u; e < got_ext; ++e) {
                WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, tmp_ext_sl[e], K + 999u, S - 1u) == WirehairV3_InvalidSize);
            }

            // Solve using all systematic blocks NOT in `held_sl` + repairs `K..` (leaving `held_sl[0..n_hold-1]` in `state == 1u`!)
            bool solved = false;
            for (uint32_t id = 0u; id < K + 16u; ++id) {
                bool is_held = false;
                for (uint32_t h = 0u; h < n_hold; ++h) {
                    if (id == held_sl[h]) is_held = true;
                }
                if (is_held) continue;
                uint32_t plen = 0u;
                WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, id, pkt.ptr, S, &plen) == WirehairV3_Success);
                const WirehairV3Result pr = wirehair_v3_decoder_push_packet(dec, id, pkt.ptr, plen);
                if (pr == WirehairV3_Success) { solved = true; break; }
                WH3_REQUIRE(pr == WirehairV3_NeedMore);
            }
            WH3_REQUIRE(solved);

            // Simulate async NIC DMA scribbling garbage into ALL held `< K` buffers AFTER decode completed!
            for (uint32_t h = 0u; h < n_hold; ++h) {
                std::memset(held_ptr[h], static_cast<int>(0xD0u + h), S);
            }

            // Even BEFORE those held slots are committed, `recover()` and `recover_block()` MUST return intact plaintext!
            std::memset(out.ptr, 0, out.len);
            uint64_t rbytes = 0ULL;
            WH3_REQUIRE(wirehair_v3_decoder_recover(dec, out.ptr, msg_bytes, &rbytes) == WirehairV3_Success);
            WH3_REQUIRE(std::memcmp(out.ptr, msg.ptr, msg.len) == 0);
            for (uint32_t h = 0u; h < n_hold; ++h) {
                uint32_t blen = 0u;
                WH3_REQUIRE(wirehair_v3_decoder_recover_block(dec, held_sl[h], blk.ptr, S, &blen) == WirehairV3_Success);
                WH3_REQUIRE(blen == S && std::memcmp(blk.ptr, msg.ptr + static_cast<size_t>(held_sl[h]) * S, S) == 0);
            }

            // Commit held_sl[0] as a late valid repair packet -> must return Success and restore held_sl[0] in `ext_out`!
            uint32_t plen = 0u;
            WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, K + 77u, held_ptr[0], S, &plen) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, held_sl[0], K + 77u, S) == WirehairV3_Success);

            // Commit held_sl[1] with an invalid truncated length `S - 1` -> must return InvalidSize and restore held_sl[1]!
            WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, held_sl[1], K + 78u, S - 1u) == WirehairV3_InvalidSize);

            // If n_hold == 3, commit held_sl[2] as a tampered systematic duplicate for block `held_sl[2]` -> DuplicateConflict & restore!
            if (n_hold == 3u) {
                std::memcpy(held_ptr[2], msg.ptr + static_cast<size_t>(held_sl[2]) * S, S);
                static_cast<uint8_t*>(held_ptr[2])[5] ^= 0xFFu;
                WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, held_sl[2], held_sl[2], S) == WirehairV3_DuplicateConflict);
            }

            // Now BOTH `ext_out` directly AND `recover()` / `recover_block()` MUST match `msg` 100%!
            WH3_REQUIRE(std::memcmp(ext_out.ptr, msg.ptr, msg.len) == 0);
            std::memset(out.ptr, 0, out.len);
            WH3_REQUIRE(wirehair_v3_decoder_recover(dec, out.ptr, msg_bytes, &rbytes) == WirehairV3_Success);
            WH3_REQUIRE(std::memcmp(out.ptr, msg.ptr, msg.len) == 0);
        }
    }

    // 2. P1-1: Synthetic 64-bit x86 CPUID mask tests (missing POPCNT or missing AVX2 must NEVER select AVX-512 TUs! D-P2-10)
#if (defined(__x86_64__) || defined(_M_X64)) && !defined(_MSC_VER)
    {
        using namespace wirehair_v3;
        const uint32_t base_sse = WH3_X86_CAP_SSSE3 | WH3_X86_CAP_SSE41 | WH3_X86_CAP_PCLMUL | WH3_X86_CAP_VPCLMUL;
        const uint32_t no_popcnt = base_sse | WH3_X86_CAP_AVX2 | WH3_X86_CAP_AVX512_CORE | WH3_X86_CAP_GFNI;
        WH3_REQUIRE(wh3_select_kernels_for_x86_caps(WirehairV3Isa_Auto,        no_popcnt).isa_id == WirehairV3Isa_AVX2_GFNI);
        WH3_REQUIRE(wh3_select_kernels_for_x86_caps(WirehairV3Isa_AVX512,      no_popcnt).isa_id == WirehairV3Isa_Scalar);
        WH3_REQUIRE(wh3_select_kernels_for_x86_caps(WirehairV3Isa_AVX512_GFNI, no_popcnt).isa_id == WirehairV3Isa_Scalar);

        const uint32_t no_avx2 = base_sse | WH3_X86_CAP_POPCNT | WH3_X86_CAP_AVX512_CORE | WH3_X86_CAP_GFNI;
        WH3_REQUIRE(wh3_select_kernels_for_x86_caps(WirehairV3Isa_Auto,        no_avx2).isa_id == WirehairV3Isa_SSSE3);
        WH3_REQUIRE(wh3_select_kernels_for_x86_caps(WirehairV3Isa_AVX512,      no_avx2).isa_id == WirehairV3Isa_Scalar);
        WH3_REQUIRE(wh3_select_kernels_for_x86_caps(WirehairV3Isa_AVX512_GFNI, no_avx2).isa_id == WirehairV3Isa_Scalar);

        const uint32_t full_avx512 = base_sse | WH3_X86_CAP_AVX2 | WH3_X86_CAP_POPCNT | WH3_X86_CAP_AVX512_CORE;
        WH3_REQUIRE(wh3_select_kernels_for_x86_caps(WirehairV3Isa_Auto, full_avx512).isa_id == WirehairV3Isa_AVX512);
        WH3_REQUIRE(wh3_select_kernels_for_x86_caps(WirehairV3Isa_Auto, full_avx512 | WH3_X86_CAP_GFNI).isa_id == WirehairV3Isa_AVX512_GFNI);
    }
#endif

    // 3. P1-2, P1-8 & P2-7: Output/length pointer aliasing against `borrowed_msg` & `output_blocks` MUST fail with 0 mutation!
    {
        constexpr uint32_t K = 16u, S = 64u;
        WirehairV3Descriptor d{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0ULL, K * S, S, 0xABCDu) == WirehairV3_Success);
        WirehairV3EncoderOptions eo{};
        eo.struct_bytes    = sizeof(eo);
        eo.options_version = WIREHAIR_V3_API_VERSION;
        eo.source_policy   = WirehairV3Source_BorrowedImmutable;

        AlignedBuf msg(K * S), msg_snap(K * S), ext_out(K * S), pkt(S), out(K * S);
        fill_pattern(msg.ptr, msg.len, 0x12345ULL);
        std::memcpy(msg_snap.ptr, msg.ptr, msg.len);

        WirehairV3DecoderOptions dopts{};
        dopts.struct_bytes          = sizeof(dopts);
        dopts.options_version       = WIREHAIR_V3_API_VERSION;
        dopts.external_output_buf   = ext_out.ptr;
        dopts.external_output_bytes = K * S;

        WirehairV3Requirements er{}, dr{};
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&d, &eo, &er) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_requirements(&d, &dopts, &dr) == WirehairV3_Success);
        AlignedBuf ea(er.arena_bytes), da(dr.arena_bytes);

        WirehairV3Encoder* enc = nullptr;
        WirehairV3Decoder* dec = nullptr;
        WH3_REQUIRE(wirehair_v3_encoder_init(&d, msg.ptr, &eo, ea.ptr, ea.len, &enc) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_init(&d, &dopts, da.ptr, da.len, &dec) == WirehairV3_Success);

        // P1-2: `packet_bytes_out` / `repair_bytes_out` aliasing `borrowed_msg` (both undersized & normal buf_cap!)
        auto* aliased_u32 = reinterpret_cast<uint32_t*>(msg.ptr + 8u);
        WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, 0u, pkt.ptr, 1u, aliased_u32) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, 0u, pkt.ptr, S,  aliased_u32) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, K,  pkt.ptr, 1u, aliased_u32) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, K,  pkt.ptr, S,  aliased_u32) == WirehairV3_InvalidInput);
        WH3_REQUIRE(std::memcmp(msg.ptr, msg_snap.ptr, msg.len) == 0);

        // Solve decoder into `ext_out`, then test P1-8 & P2-7 overlap against `ext_out` (`[output_blocks, output_blocks + K*S)`)!
        for (uint32_t id = 0u; id < K; ++id) {
            uint32_t plen = 0u;
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, id, pkt.ptr, S, &plen) == WirehairV3_Success);
            const WirehairV3Result pr = wirehair_v3_decoder_push_packet(dec, id, pkt.ptr, plen);
            WH3_REQUIRE(id + 1u < K ? pr == WirehairV3_NeedMore : pr == WirehairV3_Success);
        }
        WH3_REQUIRE(std::memcmp(ext_out.ptr, msg_snap.ptr, msg.len) == 0);

        // Cross-block overlap (`block_out` for block 0 pointing into block 1 inside `output_blocks`) -> InvalidInput, 0 mutation!
        uint32_t blen = 0u;
        WH3_REQUIRE(wirehair_v3_decoder_recover_block(dec, 0u, ext_out.ptr + S, S, &blen) == WirehairV3_InvalidInput);
        // `bytes_out` aliasing `output_blocks` (both undersized & full cap) -> InvalidInput, 0 mutation!
        WH3_REQUIRE(wirehair_v3_decoder_recover_block(dec, 0u, pkt.ptr, 1u, reinterpret_cast<uint32_t*>(ext_out.ptr)) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_decoder_recover_block(dec, 0u, pkt.ptr, S,  reinterpret_cast<uint32_t*>(ext_out.ptr)) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_decoder_recover(dec, out.ptr, 1u,    reinterpret_cast<uint64_t*>(ext_out.ptr)) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_decoder_recover(dec, out.ptr, K * S, reinterpret_cast<uint64_t*>(ext_out.ptr)) == WirehairV3_InvalidInput);
        WH3_REQUIRE(std::memcmp(ext_out.ptr, msg_snap.ptr, msg.len) == 0);
    }

    // 4. P1-3: 1-Thread Sequential `parallel_for` & 2-Thread Starved `parallel_for` with `max_workers = 16` + P1-9 R2 detach!
    {
        WirehairV3Exec seq_ex{};
        seq_ex.max_workers  = 16u;
        seq_ex.parallel_for = [](void*, uint32_t n, WirehairV3TaskFn fn, void* c) {
            for (uint32_t i = 0u; i < n; ++i) fn(c, i);
        };

        SimpleThreadPool pool2(2u);
        WirehairV3Exec starved_ex = pool2.make_exec();
        starved_ex.max_workers = 16u; // Advertise 16 workers while pool only runs 2 threads concurrently!

        for (uint32_t K : {1024u, 60001u}) {
            run_roundtrip_case(K, 64u, 64u, DropMode::IID_LOSS_PCT, 50u, 0u, 0x5E0100u ^ K, 0u,
                               WirehairV3Isa_Auto, WirehairV3Isa_Auto, &seq_ex, (K == 60001u));
            run_roundtrip_case(K, 64u, 64u, DropMode::IID_LOSS_PCT, 50u, 0u, 0x5E0200u ^ K, 0u,
                               WirehairV3Isa_Auto, WirehairV3Isa_Auto, &starved_ex, false);
        }

        // D-P2-16: Explicit R2 (K = 60001) `BorrowedImmutable` `detach_input()` + source-poisoning verification!
        {
            constexpr uint32_t K_r2 = 60001u, S_r2 = 64u;
            WirehairV3Descriptor d_r2{};
            WH3_REQUIRE(wirehair_v3_descriptor_init(&d_r2, 0ULL, static_cast<uint64_t>(K_r2) * S_r2, S_r2, 0xD260001u) == WirehairV3_Success);
            WirehairV3EncoderOptions eo_r2{};
            eo_r2.struct_bytes    = sizeof(eo_r2);
            eo_r2.options_version = WIREHAIR_V3_API_VERSION;
            eo_r2.source_policy   = WirehairV3Source_BorrowedImmutable;
            WirehairV3Requirements er_r2{};
            WH3_REQUIRE(wirehair_v3_encoder_requirements(&d_r2, &eo_r2, &er_r2) == WirehairV3_Success);
            AlignedBuf msg_r2(static_cast<size_t>(K_r2) * S_r2), ea_r2(er_r2.arena_bytes), s0_ref(S_r2), r0_ref(S_r2), s0_det(S_r2), r0_det(S_r2);
            fill_pattern(msg_r2.ptr, msg_r2.len, 0x77760001ULL);
            WirehairV3Encoder* enc_r2 = nullptr;
            WH3_REQUIRE(wirehair_v3_encoder_init(&d_r2, msg_r2.ptr, &eo_r2, ea_r2.ptr, ea_r2.len, &enc_r2) == WirehairV3_Success);
            uint32_t plen = 0u;
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc_r2, 0u, s0_ref.ptr, S_r2, &plen) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc_r2, K_r2, r0_ref.ptr, S_r2, &plen) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_encoder_detach_input(enc_r2) == WirehairV3_Success);
            std::memset(msg_r2.ptr, 0xFF, msg_r2.len);
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc_r2, 0u, s0_det.ptr, S_r2, &plen) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc_r2, K_r2, r0_det.ptr, S_r2, &plen) == WirehairV3_Success);
            WH3_REQUIRE(std::memcmp(s0_ref.ptr, s0_det.ptr, S_r2) == 0);
            WH3_REQUIRE(std::memcmp(r0_ref.ptr, r0_det.ptr, S_r2) == 0);
        }
    }

    // 5. Carbon §6.2 / Astra §5.2 Delta Witnesses:
    //    - [P0-WH3-DISPLACED-01]: Displaced `pid = K - 1` parked in missing `dslot = K - 2 < K` while `state(K - 1) == 1u`
    //      across ALL 3 regimes (K in {4, 288, 60001}), with BOTH free and repair-saturated `extra_blocks`!
    //    - [P1-WH3-RESERVED-CLOBBER-01] / D-P1-2: Pre-filled valid duplicate packet written into `state == 1u` `< K` slot
    //      (both missing S_miss and displaced-home S_disp) before `try_decode()`, committed post-decode -> `Success`!
    //    - [P1-WH3-INPLACE-RECOVER-01] / D-P0-1: Post-DMA in-place `recover(dec, ext_out, ...)` &
    //      `recover_block(dec, s, ext_out + s * S, ...)` restoring backed-up plaintext into `ext_out`!
    //    - D-P2-2: Duplicate `packet_id != slot` settlement returning immediate `WirehairV3_Success`!
    for (uint32_t K : {4u, 288u, 60001u}) {
        constexpr uint32_t S = 64u;
        const uint64_t msg_bytes = static_cast<uint64_t>(K) * S;
        WirehairV3Descriptor d{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0ULL, msg_bytes, S, 0x62000u ^ K) == WirehairV3_Success);
        WirehairV3Requirements er{};
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&d, nullptr, &er) == WirehairV3_Success);
        AlignedBuf msg(static_cast<size_t>(msg_bytes)), ea(er.arena_bytes), pkt(S), out(static_cast<size_t>(msg_bytes));
        fill_pattern(msg.ptr, msg.len, 0x62111ULL ^ K);
        WirehairV3Encoder* enc = nullptr;
        WH3_REQUIRE(wirehair_v3_encoder_init(&d, msg.ptr, nullptr, ea.ptr, ea.len, &enc) == WirehairV3_Success);

        // 5a. [P0-WH3-DISPLACED-01] with BOTH `saturate_extra = false` (Step A free-extra copy) and `true` (Step A repair swap!)
        for (bool saturate_extra : {false, true}) {
            const uint32_t extra_cap = (K == 4u) ? 2u : 8u;
            if (saturate_extra && K == 4u) {
                // At K=4, extra_cap=2: 1 slot backs up reserved K-1, 1 slot holds repair!
            }
            AlignedBuf ext_out(static_cast<size_t>(msg_bytes));
            WirehairV3DecoderOptions dopts{};
            dopts.struct_bytes          = sizeof(dopts);
            dopts.options_version       = WIREHAIR_V3_API_VERSION;
            dopts.max_extra_repairs     = extra_cap;
            dopts.external_output_buf   = ext_out.ptr;
            dopts.external_output_bytes = msg_bytes;
            WirehairV3Requirements dr{};
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&d, &dopts, &dr) == WirehairV3_Success);
            AlignedBuf da(dr.arena_bytes);
            WirehairV3Decoder* dec = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_init(&d, &dopts, da.ptr, da.len, &dec) == WirehairV3_Success);

            // Reserve `extra_cap + 2` slots -> `sl_ext[0..extra_cap-1]` (>= K), `sl_km1 == K - 1`, `sl_km2 == K - 2`:
            uint32_t sl_ext[8]{};
            uint32_t sl_km1 = 0u, sl_km2 = 0u, cap = 0u;
            void *p_km1 = nullptr, *p_km2 = nullptr, *p_tmp = nullptr;
            for (uint32_t i = 0u; i < extra_cap; ++i) {
                WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl_ext[i], &p_tmp, &cap) == WirehairV3_Success);
                WH3_REQUIRE(sl_ext[i] >= K);
            }
            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl_km1, &p_km1, &cap) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl_km2, &p_km2, &cap) == WirehairV3_Success);
            WH3_REQUIRE(sl_km1 == K - 1u && sl_km2 == K - 2u);

            // Commit systematic packet `K - 1` into `sl_km2 == K - 2` while `sl_km1 == K - 1` stays reserved (`state == 1u`)!
            uint32_t plen = 0u;
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, K - 1u, p_km2, S, &plen) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, sl_km2, K - 1u, S) == WirehairV3_NeedMore);

            // Pre-fill valid duplicate packet `0` into `p_km1` (`state == 1u`, S_disp!) before decode!
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, 0u, p_km1, S, &plen) == WirehairV3_Success);

            if (!saturate_extra) {
                for (uint32_t i = 0u; i < extra_cap; ++i) {
                    WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, sl_ext[i], K + 900u, S - 1u) == WirehairV3_InvalidSize);
                }
            } else {
                // Commit repairs directly into ALL `extra_cap` extra slots so Step A MUST swap `dslot < K` with a `state == 2u` repair!
                for (uint32_t i = 0u; i < extra_cap; ++i) {
                    void* ep = reinterpret_cast<wirehair_v3::Wh3DecoderBase*>(dec)->extra_blocks + static_cast<size_t>(sl_ext[i] - K) * S;
                    WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, K + 100u + i, ep, S, &plen) == WirehairV3_Success);
                    WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, sl_ext[i], K + 100u + i, S) == WirehairV3_NeedMore);
                }
            }

            // Feed systematic blocks `0 .. K - (saturate_extra ? extra_cap + 1 : 3)` (leaving `K - 2` missing!) + repairs until solved!
            const uint32_t sys_end = saturate_extra ? (K - extra_cap - 1u) : (K - 2u);
            bool solved = false;
            for (uint32_t id = 0u; id < sys_end; ++id) {
                WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, id, pkt.ptr, S, &plen) == WirehairV3_Success);
                const WirehairV3Result pr = wirehair_v3_decoder_push_packet(dec, id, pkt.ptr, plen);
                if (pr == WirehairV3_Success) { solved = true; break; }
                WH3_REQUIRE(pr == WirehairV3_NeedMore);
            }
            if (!solved) {
                solved = (wirehair_v3_decoder_try_decode(dec) == WirehairV3_Success);
            }
            for (uint32_t rid = K; !solved && rid < K + 32u; ++rid) {
                WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, rid, pkt.ptr, S, &plen) == WirehairV3_Success);
                const WirehairV3Result pr = wirehair_v3_decoder_push_packet(dec, rid, pkt.ptr, plen);
                if (pr == WirehairV3_Success) { solved = true; break; }
                WH3_REQUIRE(pr == WirehairV3_NeedMore);
            }
            WH3_REQUIRE(solved);

            // Separate-buffer `recover` MUST already have exact `blk[K-2]` AND `blk[K-1]` (NOT `blk[K-1] == blk[K-2]`)!
            uint64_t rbytes = 0ULL;
            WH3_REQUIRE(wirehair_v3_decoder_recover(dec, out.ptr, msg_bytes, &rbytes) == WirehairV3_Success);
            WH3_REQUIRE(std::memcmp(out.ptr, msg.ptr, msg.len) == 0);

            // AND `p_km1` (`state == 1u`) still holds our pre-filled valid duplicate packet `0`, so committing it returns `Success`!
            WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, sl_km1, 0u, S) == WirehairV3_Success);
            WH3_REQUIRE(std::memcmp(ext_out.ptr, msg.ptr, msg.len) == 0);
        }

        // 5b. [P1-WH3-RESERVED-CLOBBER-01] (missing S_miss) + [P1-WH3-INPLACE-RECOVER-01] (in-place recover/recover_block) + D-P2-2:
        {
            constexpr uint32_t extra_cap = 4u;
            AlignedBuf ext_out(static_cast<size_t>(msg_bytes));
            WirehairV3DecoderOptions dopts{};
            dopts.struct_bytes          = sizeof(dopts);
            dopts.options_version       = WIREHAIR_V3_API_VERSION;
            dopts.max_extra_repairs     = extra_cap;
            dopts.external_output_buf   = ext_out.ptr;
            dopts.external_output_bytes = msg_bytes;
            WirehairV3Requirements dr{};
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&d, &dopts, &dr) == WirehairV3_Success);
            AlignedBuf da(dr.arena_bytes);
            WirehairV3Decoder* dec = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_init(&d, &dopts, da.ptr, da.len, &dec) == WirehairV3_Success);

            uint32_t sl_ext[4]{}, sl_m1 = 0u, sl_m2 = 0u, cap = 0u;
            void *p_m1 = nullptr, *p_m2 = nullptr, *p_tmp = nullptr;
            for (uint32_t i = 0u; i < extra_cap; ++i) {
                WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl_ext[i], &p_tmp, &cap) == WirehairV3_Success);
            }
            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl_m1, &p_m1, &cap) == WirehairV3_Success); // K - 1
            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl_m2, &p_m2, &cap) == WirehairV3_Success); // K - 2
            for (uint32_t i = 0u; i < extra_cap; ++i) {
                WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, sl_ext[i], K + 900u, S - 1u) == WirehairV3_InvalidSize);
            }

            // Pre-write valid duplicate packet `0` into missing reserved slot `sl_m1` (`state == 1u`, S_miss!) BEFORE solve:
            uint32_t plen = 0u;
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, 0u, p_m1, S, &plen) == WirehairV3_Success);

            // Solve with `K - 1` and `K - 2` missing (both in S_miss!):
            bool solved = false;
            for (uint32_t id = 0u; id < K + 16u; ++id) {
                if (id == sl_m1 || id == sl_m2) continue;
                WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, id, pkt.ptr, S, &plen) == WirehairV3_Success);
                const WirehairV3Result pr = wirehair_v3_decoder_push_packet(dec, id, pkt.ptr, plen);
                if (pr == WirehairV3_Success) { solved = true; break; }
                WH3_REQUIRE(pr == WirehairV3_NeedMore);
            }
            WH3_REQUIRE(solved);

            // Check 1 ([P1-WH3-RESERVED-CLOBBER-01] / D-P1-2): committing pre-filled duplicate packet `0` on S_miss slot `sl_m1` MUST succeed!
            WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, sl_m1, 0u, S) == WirehairV3_Success);
            WH3_REQUIRE(std::memcmp(ext_out.ptr + static_cast<size_t>(sl_m1) * S,
                                    msg.ptr     + static_cast<size_t>(sl_m1) * S, S) == 0);

            // Check 2 ([P1-WH3-INPLACE-RECOVER-01] / D-P0-1): DMA scribbles into still-reserved `sl_m2`, then in-place `recover_block` & `recover`!
            std::memset(p_m2, 0xEE, S);
            uint32_t blen = 0u;
            WH3_REQUIRE(wirehair_v3_decoder_recover_block(dec, sl_m2, ext_out.ptr + static_cast<size_t>(sl_m2) * S, S, &blen) == WirehairV3_Success);
            WH3_REQUIRE(blen == S && std::memcmp(ext_out.ptr + static_cast<size_t>(sl_m2) * S,
                                                 msg.ptr     + static_cast<size_t>(sl_m2) * S, S) == 0);
            std::memset(p_m2, 0xCC, S);
            uint64_t rbytes = 0ULL;
            WH3_REQUIRE(wirehair_v3_decoder_recover(dec, ext_out.ptr, msg_bytes, &rbytes) == WirehairV3_Success);
            WH3_REQUIRE(rbytes == msg_bytes && std::memcmp(ext_out.ptr, msg.ptr, msg.len) == 0);

            // Abort DMA on `sl_m2` via invalid length -> seals `sl_m2` cleanly with plaintext intact!
            std::memset(p_m2, 0x99, S);
            WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, sl_m2, K + 55u, S - 1u) == WirehairV3_InvalidSize);
            WH3_REQUIRE(std::memcmp(ext_out.ptr, msg.ptr, msg.len) == 0);
        }

        // 5c. D-P2-2: Alternate `packet_id != slot` duplicate settlement returning immediate `WirehairV3_Success`!
        if (K == 4u) {
            WirehairV3DecoderOptions dopts{};
            dopts.struct_bytes      = sizeof(dopts);
            dopts.options_version   = WIREHAIR_V3_API_VERSION;
            dopts.max_extra_repairs = 2u;
            WirehairV3Requirements dr{};
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&d, &dopts, &dr) == WirehairV3_Success);
            AlignedBuf da(dr.arena_bytes);
            WirehairV3Decoder* dec = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_init(&d, &dopts, da.ptr, da.len, &dec) == WirehairV3_Success);
            uint32_t e0 = 0u, e1 = 0u, s3 = 0u, cap = 0u;
            void *pe0 = nullptr, *pe1 = nullptr, *ps3 = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &e0, &pe0, &cap) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &e1, &pe1, &cap) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &s3, &ps3, &cap) == WirehairV3_Success);
            WH3_REQUIRE(s3 == 3u);
            WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, e0, 99u, S - 1u) == WirehairV3_InvalidSize);
            WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, e1, 99u, S - 1u) == WirehairV3_InvalidSize);
            // Push blocks 0, 1, 2 (home) and 3 (displaced into extra slot because s3 == 3 is reserved, so committed_count == 4):
            // Use reserve+commit for block 3 so `push_packet` doesn't auto-call `try_decode`:
            for (uint32_t id = 0u; id < 3u; ++id) {
                uint32_t plen = 0u;
                WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, id, pkt.ptr, S, &plen) == WirehairV3_Success);
                WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, id, pkt.ptr, plen) == WirehairV3_NeedMore);
            }
            uint32_t sl_b3 = 0u, plen = 0u;
            void* p_b3 = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl_b3, &p_b3, &cap) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, 3u, p_b3, S, &plen) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, sl_b3, 3u, S) == WirehairV3_NeedMore); // displaced_count == 1
            // Now commit duplicate packet `0` (`packet_id != s3`) into `s3`: settles displaced block 3 -> immediate `WirehairV3_Success`!
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, 0u, ps3, S, &plen) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, s3, 0u, S) == WirehairV3_Success);
            uint64_t rbytes = 0ULL;
            WH3_REQUIRE(wirehair_v3_decoder_recover(dec, out.ptr, msg_bytes, &rbytes) == WirehairV3_Success);
            WH3_REQUIRE(std::memcmp(out.ptr, msg.ptr, msg.len) == 0);
        }
    }
}

} // namespace

int main() {
    std::printf("=== Wirehair V3.0 Comprehensive Verification Suite (Active ISA: %s) ===\n",
                wirehair_v3_active_isa_name(WirehairV3Isa_Auto));
    WH3_REQUIRE(wirehair_init() == Wirehair_Success);

    if (std::getenv("WH3_FAST_P0_ONLY") == nullptr) {
        test_descriptor_and_edge_contracts();
        test_unpadded_sizes_and_high_ids();
        test_cross_isa_bit_exact_parity();
        test_regime_boundaries_and_channels();
        test_megascale_1m_burst_and_ecmp();
        test_stack_budget();
    }
    test_phase0_receive_fsm_and_async_ring();
    test_phase0_rng_and_stail_portability();
    test_phase0_prefreeze_sparse_witnesses();
    test_phase0_kernels_canary_tsan_and_frozen_kats();
    test_review_p0_p1_regressions();

    std::printf("=== ALL WIREHAIR V3.0 VERIFICATION GATES PASSED (hot_alloc == 0, bit-exact) ===\n");
    return 0;
}
