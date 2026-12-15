#include <wirehair/wirehair.h>
#include <wirehair/wirehair_v3.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <thread>
#include <vector>

namespace {

struct AlignedBuf {
    void*    raw = nullptr;
    uint8_t* ptr = nullptr;
    size_t   len = 0;

    explicit AlignedBuf(size_t bytes) : len(bytes) {
        if (bytes > 0) {
            raw = std::malloc(bytes + 64u);
            if (!raw) { std::fprintf(stderr, "OOM %zu\n", bytes); std::abort(); }
            ptr = reinterpret_cast<uint8_t*>((reinterpret_cast<uintptr_t>(raw) + 63u) & ~uintptr_t(63u));
        }
    }
    ~AlignedBuf() { std::free(raw); }
    AlignedBuf(const AlignedBuf&) = delete;
    AlignedBuf& operator=(const AlignedBuf&) = delete;
};

struct PersistentPool {
    uint32_t                  n_workers;
    std::vector<std::thread>  threads;
    std::atomic<uint64_t>     epoch{0};
    std::atomic<uint32_t>     next_task{0};
    std::atomic<uint32_t>     done_workers{0};
    std::atomic<bool>         stop{false};
    uint32_t                  cur_tasks = 0;
    WirehairV3TaskFn          cur_fn    = nullptr;
    void*                     cur_ctx   = nullptr;

    explicit PersistentPool(uint32_t nw) : n_workers(nw) {
        if (nw <= 1u) return;
        threads.reserve(nw - 1u);
        for (uint32_t w = 1u; w < nw; ++w) {
            threads.emplace_back([this]() {
                uint64_t seen = 0;
                for (;;) {
                    uint64_t e = epoch.load(std::memory_order_acquire);
                    while (e == seen) {
                        if (stop.load(std::memory_order_relaxed)) return;
                        std::this_thread::yield();
                        e = epoch.load(std::memory_order_acquire);
                    }
                    if (stop.load(std::memory_order_relaxed)) return;
                    seen = e;
                    for (;;) {
                        const uint32_t idx = next_task.fetch_add(1u, std::memory_order_relaxed);
                        if (idx >= cur_tasks) break;
                        cur_fn(cur_ctx, idx);
                    }
                    done_workers.fetch_add(1u, std::memory_order_release);
                }
            });
        }
    }

    ~PersistentPool() {
        stop.store(true, std::memory_order_relaxed);
        epoch.fetch_add(1u, std::memory_order_release);
        for (auto& t : threads) t.join();
    }

    static void cb(void* vself, uint32_t task_count, WirehairV3TaskFn fn, void* tctx) {
        auto* self = static_cast<PersistentPool*>(vself);
        if (self->n_workers <= 1u || task_count <= 1u) {
            for (uint32_t i = 0; i < task_count; ++i) fn(tctx, i);
            return;
        }
        self->cur_tasks = task_count;
        self->cur_fn    = fn;
        self->cur_ctx   = tctx;
        self->next_task.store(0u, std::memory_order_relaxed);
        self->done_workers.store(0u, std::memory_order_relaxed);
        self->epoch.fetch_add(1u, std::memory_order_release);

        for (;;) {
            const uint32_t idx = self->next_task.fetch_add(1u, std::memory_order_relaxed);
            if (idx >= task_count) break;
            fn(tctx, idx);
        }
        const uint32_t need = static_cast<uint32_t>(self->threads.size());
        while (self->done_workers.load(std::memory_order_acquire) < need) {
            std::this_thread::yield();
        }
    }

    WirehairV3Exec exec() {
        WirehairV3Exec ex{};
        ex.parallel_for = (n_workers > 1u) ? cb : nullptr;
        ex.exec_ctx     = (n_workers > 1u) ? this : nullptr;
        ex.max_workers  = n_workers;
        return ex;
    }
};

double median_of(std::vector<double>& v) {
    std::sort(v.begin(), v.end());
    return v[v.size() / 2];
}

void bench_cell(uint32_t K, uint32_t S, uint32_t loss_pct, uint32_t n_threads) {
    const uint64_t msg_bytes = static_cast<uint64_t>(K) * S;
    AlignedBuf msg(static_cast<size_t>(msg_bytes));
    AlignedBuf out(static_cast<size_t>(msg_bytes));
    for (size_t i = 0; i < msg_bytes; ++i) msg.ptr[i] = static_cast<uint8_t>((i * 131u + 7u) & 0xFFu);

    PersistentPool pool(n_threads);
    WirehairV3Exec ex = pool.exec();

    WirehairV3Descriptor desc{};
    wirehair_v3_descriptor_init(&desc, 0ULL, msg_bytes, S, 0x20261215u);

    WirehairV3EncoderOptions eopts{};
    eopts.struct_bytes    = sizeof(eopts);
    eopts.options_version = WIREHAIR_V3_API_VERSION;
    eopts.source_policy   = WirehairV3Source_BorrowedImmutable;
    eopts.exec            = ex;

    WirehairV3DecoderOptions dopts{};
    dopts.struct_bytes          = sizeof(dopts);
    dopts.options_version       = WIREHAIR_V3_API_VERSION;
    dopts.max_extra_repairs     = 16u;
    dopts.external_output_buf   = out.ptr;
    dopts.external_output_bytes = msg_bytes;
    dopts.exec                  = ex;

    WirehairV3Requirements ereq{}, dreq{};
    wirehair_v3_encoder_requirements(&desc, &eopts, &ereq);
    wirehair_v3_decoder_requirements(&desc, &dopts, &dreq);

    AlignedBuf earena(static_cast<size_t>(ereq.arena_bytes));
    AlignedBuf darena(static_cast<size_t>(dreq.arena_bytes));

    // Pre-generate K received packets at `loss_pct`% loss for clean decode timing!
    WirehairV3Encoder* enc = nullptr;
    wirehair_v3_encoder_init(&desc, msg.ptr, &eopts, earena.ptr, earena.len, &enc);

    std::vector<uint32_t> rx_ids;
    rx_ids.reserve(K);
    uint64_t rng = 0x123456789ABCDEFULL;
    for (uint32_t id = 0; rx_ids.size() < K; ++id) {
        rng = rng * 6364136223846793005ULL + 1ULL;
        const uint32_t p = static_cast<uint32_t>((rng >> 32) % 100ULL);
        if (id < K && p < loss_pct) continue;
        rx_ids.push_back(id);
    }

    AlignedBuf rx_pkts(static_cast<size_t>(K) * S);
    for (uint32_t i = 0; i < K; ++i) {
        uint32_t plen = 0u;
        wirehair_v3_encoder_emit_packet(enc, rx_ids[i], rx_pkts.ptr + static_cast<size_t>(i) * S, S, &plen);
    }

    const int reps = (K >= 262144u) ? 5 : ((K >= 16384u) ? 11 : 31);
    std::vector<double> v3_enc_gbs, v3_emit_gbs, v3_dec_gbs;

    // Time V3 Encode (prep + emit K/2 repairs at L50) + Prepared Emit + Decode!
    const uint32_t n_rep_emit = (K * loss_pct) / 100u > 0u ? (K * loss_pct) / 100u : 1u;
    AlignedBuf emit_sink(static_cast<size_t>(S));

    for (int it = 0; it < reps; ++it) {
        auto t0 = std::chrono::steady_clock::now();
        wirehair_v3_encoder_encode_block(enc);
        for (uint32_t r = 0; r < n_rep_emit; ++r) {
            uint32_t plen = 0u;
            wirehair_v3_encoder_emit_repair(enc, K + r, emit_sink.ptr, S, &plen);
        }
        auto t1 = std::chrono::steady_clock::now();
        const double sec_enc = std::chrono::duration<double>(t1 - t0).count();
        v3_enc_gbs.push_back((static_cast<double>(msg_bytes) / 1e9) / sec_enc);

        // Prepared repair emission throughput (emitting min(K, 4096) repairs)
        const uint32_t emit_cnt = (K < 4096u) ? K : 4096u;
        auto te0 = std::chrono::steady_clock::now();
        for (uint32_t r = 0; r < emit_cnt; ++r) {
            uint32_t plen = 0u;
            wirehair_v3_encoder_emit_repair(enc, K + r, emit_sink.ptr, S, &plen);
        }
        auto te1 = std::chrono::steady_clock::now();
        const double sec_emit = std::chrono::duration<double>(te1 - te0).count();
        v3_emit_gbs.push_back((static_cast<double>(emit_cnt) * S / 1e9) / sec_emit);

        // V3 Decode
        auto td0 = std::chrono::steady_clock::now();
        WirehairV3Decoder* dec = nullptr;
        wirehair_v3_decoder_init(&desc, &dopts, darena.ptr, darena.len, &dec);
        for (uint32_t i = 0; i < K; ++i) {
            wirehair_v3_decoder_push_packet(dec, rx_ids[i], rx_pkts.ptr + static_cast<size_t>(i) * S, S);
        }
        auto td1 = std::chrono::steady_clock::now();
        const double sec_dec = std::chrono::duration<double>(td1 - td0).count();
        v3_dec_gbs.push_back((static_cast<double>(msg_bytes) / 1e9) / sec_dec);
        if (it == 0 && std::memcmp(msg.ptr, out.ptr, static_cast<size_t>(msg_bytes)) != 0) {
            std::fprintf(stderr, "Bench decode verification failed K=%u!\n", K);
            std::abort();
        }
    }

    // Compare against Wirehair V2 (1T, valid for K <= 64,000!)
    double v2_enc_med = 0.0, v2_dec_med = 0.0;
    if (n_threads == 1u && K <= 64000u) {
        std::vector<double> v2_enc, v2_dec;
        const int v2_reps = (K >= 16384u) ? 5 : 15;
        uint8_t prof32[64];
        uint32_t prof_bytes = 0u;
        WirehairV2EncoderOptions v2opts{};
        v2opts.struct_bytes    = sizeof(v2opts);
        v2opts.options_version = 1u;
        v2opts.source_policy   = WirehairV2EncoderSource_BorrowedImmutable;

        // Pre-build V2 packets once for V2 decode timing
        WirehairV2Codec v2e_setup = nullptr;
        if (wirehair_v2_encoder_create_with_options(
                msg.ptr, msg_bytes, S, &v2opts, prof32, sizeof(prof32), &prof_bytes, &v2e_setup) == WirehairV2_Success) {
            AlignedBuf v2_rx(static_cast<size_t>(K) * S);
            for (uint32_t i = 0; i < K; ++i) {
                uint32_t b_out = 0u;
                wirehair_v2_encode(v2e_setup, rx_ids[i], v2_rx.ptr + static_cast<size_t>(i) * S, S, &b_out);
            }
            wirehair_v2_free(v2e_setup);

            for (int it = 0; it < v2_reps; ++it) {
                auto t0 = std::chrono::steady_clock::now();
                WirehairV2Codec v2e = nullptr;
                wirehair_v2_encoder_create_with_options(
                    msg.ptr, msg_bytes, S, &v2opts, prof32, sizeof(prof32), &prof_bytes, &v2e);
                for (uint32_t r = 0; r < n_rep_emit; ++r) {
                    uint32_t b_out = 0u;
                    wirehair_v2_encode(v2e, K + r, emit_sink.ptr, S, &b_out);
                }
                wirehair_v2_free(v2e);
                auto t1 = std::chrono::steady_clock::now();
                v2_enc.push_back((static_cast<double>(msg_bytes) / 1e9) / std::chrono::duration<double>(t1 - t0).count());

                auto td0 = std::chrono::steady_clock::now();
                WirehairV2Codec v2d = nullptr;
                wirehair_v2_decoder_create(prof32, prof_bytes, &v2d);
                for (uint32_t i = 0; i < K; ++i) {
                    wirehair_v2_decode(v2d, rx_ids[i], v2_rx.ptr + static_cast<size_t>(i) * S, S);
                }
                uint64_t rbytes = 0ULL;
                wirehair_v2_recover(v2d, out.ptr, msg_bytes, &rbytes);
                wirehair_v2_free(v2d);
                auto td1 = std::chrono::steady_clock::now();
                v2_dec.push_back((static_cast<double>(msg_bytes) / 1e9) / std::chrono::duration<double>(td1 - td0).count());
            }
            v2_enc_med = median_of(v2_enc);
            v2_dec_med = median_of(v2_dec);
        }
    }

    const double dec_live_ram_ratio =
        static_cast<double>(msg_bytes + dreq.arena_bytes) / static_cast<double>(msg_bytes);
    const double enc_live_ram_ratio =
        static_cast<double>(msg_bytes + ereq.arena_bytes) / static_cast<double>(msg_bytes);

    const char* reg_str = (ereq.regime == WirehairV3Regime_R0_Cauchy) ? "R0-Cauchy"
                        : (ereq.regime == WirehairV3Regime_R1_Flat)   ? "R1-Flat"
                                                                      : "R2-Ring";
    if (v2_enc_med > 0.0) {
        std::printf("%-9s | %7u | %2uT | %6.2f GB/s | %6.2f GB/s | %6.2f GB/s | %6.2f / %6.2f GB/s (%5.2fx / %5.2fx) | %6.3fx / %6.3fx\n",
                    reg_str, K, n_threads,
                    median_of(v3_enc_gbs), median_of(v3_emit_gbs), median_of(v3_dec_gbs),
                    v2_enc_med, v2_dec_med,
                    median_of(v3_enc_gbs) / v2_enc_med, median_of(v3_dec_gbs) / v2_dec_med,
                    enc_live_ram_ratio, dec_live_ram_ratio);
    } else {
        std::printf("%-9s | %7u | %2uT | %6.2f GB/s | %6.2f GB/s | %6.2f GB/s | %36s | %6.3fx / %6.3fx\n",
                    reg_str, K, n_threads,
                    median_of(v3_enc_gbs), median_of(v3_emit_gbs), median_of(v3_dec_gbs),
                    (K > 64000u ? "N/A (WH2 hard cap K <= 64,000!)" : "---"),
                    enc_live_ram_ratio, dec_live_ram_ratio);
    }
    std::fflush(stdout);
}

} // namespace

int main(int argc, char** argv) {
    wirehair_init();
    uint32_t threads = 1u;
    uint32_t loss_pct = 50u;
    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
            threads = static_cast<uint32_t>(std::atoi(argv[++i]));
        } else if (std::strcmp(argv[i], "--loss") == 0 && i + 1 < argc) {
            loss_pct = static_cast<uint32_t>(std::atoi(argv[++i]));
        }
    }

    std::printf("=== Wirehair V3.0 vs V2.0 Benchmark (ISA=%s, S=1408 B, Loss=%u%%, Threads=%u) ===\n",
                wirehair_v3_active_isa_name(WirehairV3Isa_Auto), loss_pct, threads);
    std::printf("%-9s | %7s | %3s | %11s | %11s | %11s | %36s | %15s\n",
                "Regime", "K", "Thr", "V3 Enc+Emit", "V3 PrepEmit", "V3 Decode",
                "V2 Enc / Dec (V3 Speedup)", "RAM Enc / Dec");
    std::printf("----------+---------+-----+-------------+-------------+-------------+--------------------------------------+----------------\n");

    const uint32_t ks[] = {64u, 288u, 1024u, 4096u, 16384u, 60000u, 262144u, 1048576u};
    for (uint32_t K : ks) {
        bench_cell(K, 1408u, loss_pct, threads);
    }
    return 0;
}
