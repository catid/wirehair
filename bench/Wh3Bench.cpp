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

#if defined(__linux__)
#include <pthread.h>
#include <sched.h>
#endif

namespace {

inline void bench_cpu_relax() noexcept {
#if defined(__x86_64__) || defined(_M_X64) || defined(__i386__)
    __asm__ volatile("pause" ::: "memory");
#elif defined(__aarch64__) || defined(_M_ARM64)
    __asm__ volatile("yield" ::: "memory");
#endif
}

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
    static constexpr uint32_t kRingSize = 64u;
    static constexpr uint32_t kRingMask = kRingSize - 1u;

    struct alignas(64) CmdSlot {
        uint32_t              task_count     = 0u;
        uint32_t              active_workers = 0u;
        WirehairV3TaskFn      fn             = nullptr;
        void*                 ctx            = nullptr;
        std::atomic<uint32_t> next_task{0u};
        std::atomic<uint32_t> done_tasks{0u};
        std::atomic<uint32_t> done_workers{0u};
    };

    uint32_t                  n_workers;
    std::vector<std::thread>  threads;
    std::atomic<uint64_t>     epoch{0};
    std::atomic<bool>         stop{false};
    uint64_t                  retired_epoch = 0;
    CmdSlot                   ring[kRingSize]{};

    explicit PersistentPool(uint32_t nw) : n_workers(nw) {
        if (nw <= 1u) return;

        std::vector<int> pin_cpus;
#if defined(__linux__)
        cpu_set_t avail;
        CPU_ZERO(&avail);
        if (sched_getaffinity(0, sizeof(avail), &avail) == 0) {
            // Interleave physical cores across 8-core CCDs (0, 8, 16, ..., 56, 1, 9, ...) so 8..22-worker
            // teams get full 8-CCD L3 capacity (8 x 32 MiB = 256 MiB) and full memory-channel bandwidth:
            for (int lane = 0; lane < 8; ++lane) {
                for (int ccd = 0; ccd < 8; ++ccd) {
                    const int c = ccd * 8 + lane;
                    if (c < CPU_SETSIZE && CPU_ISSET(c, &avail)) pin_cpus.push_back(c);
                }
            }
            for (int c = 64; c < CPU_SETSIZE; ++c) {
                if (CPU_ISSET(c, &avail)) pin_cpus.push_back(c);
            }
        }
        if (pin_cpus.size() >= nw) {
            cpu_set_t self_set;
            CPU_ZERO(&self_set);
            CPU_SET(pin_cpus[0], &self_set);
            (void)pthread_setaffinity_np(pthread_self(), sizeof(self_set), &self_set);
        }
#endif

        threads.reserve(nw - 1u);
        for (uint32_t w = 1u; w < nw; ++w) {
            const int target_cpu = (pin_cpus.size() >= nw) ? pin_cpus[w] : -1;
            threads.emplace_back([this, w, target_cpu]() {
#if defined(__linux__)
                if (target_cpu >= 0) {
                    cpu_set_t wset;
                    CPU_ZERO(&wset);
                    CPU_SET(target_cpu, &wset);
                    (void)pthread_setaffinity_np(pthread_self(), sizeof(wset), &wset);
                }
#else
                (void)target_cpu;
#endif
                uint64_t seen = 0;
                for (;;) {
                    uint64_t e = epoch.load(std::memory_order_acquire);
                    uint32_t spins = 0u;
                    while (e == seen) {
                        if (stop.load(std::memory_order_relaxed)) return;
                        if (spins < 16384u) {
                            bench_cpu_relax();
                            ++spins;
                        } else {
                            std::this_thread::yield();
                        }
                        e = epoch.load(std::memory_order_acquire);
                    }
                    while (seen < e) {
                        ++seen;
                        CmdSlot& slot = ring[seen & kRingMask];
                        if (slot.fn != nullptr && w < slot.active_workers) {
                            for (;;) {
                                const uint32_t idx = slot.next_task.fetch_add(1u, std::memory_order_relaxed);
                                if (idx >= slot.task_count) break;
                                slot.fn(slot.ctx, idx);
                                slot.done_tasks.fetch_add(1u, std::memory_order_release);
                            }
                        }
                        slot.done_workers.fetch_add(1u, std::memory_order_release);
                    }
                    if (stop.load(std::memory_order_relaxed)) return;
                }
            });
        }
    }

    ~PersistentPool() {
        if (n_workers > 1u) {
            const uint32_t need_w = static_cast<uint32_t>(threads.size());
            const uint64_t pub = epoch.load(std::memory_order_relaxed);
            while (retired_epoch < pub) {
                ++retired_epoch;
                CmdSlot& old_slot = ring[retired_epoch & kRingMask];
                while (old_slot.done_workers.load(std::memory_order_acquire) < need_w) {
                    bench_cpu_relax();
                }
            }
            stop.store(true, std::memory_order_relaxed);
            epoch.fetch_add(1u, std::memory_order_release);
            for (auto& t : threads) t.join();
        }
    }

    static void cb(void* vself, uint32_t task_count, WirehairV3TaskFn fn, void* tctx) {
        auto* self = static_cast<PersistentPool*>(vself);
        if (self->n_workers <= 1u || task_count <= 1u) {
            for (uint32_t i = 0; i < task_count; ++i) fn(tctx, i);
            return;
        }
        const uint32_t need_w = static_cast<uint32_t>(self->threads.size());
        const uint64_t next_e = self->epoch.load(std::memory_order_relaxed) + 1u;
        if (next_e - self->retired_epoch >= kRingSize) {
            ++self->retired_epoch;
            CmdSlot& old_slot = self->ring[self->retired_epoch & kRingMask];
            uint32_t sp = 0u;
            while (old_slot.done_workers.load(std::memory_order_acquire) < need_w) {
                if (sp < 16384u) { bench_cpu_relax(); ++sp; }
                else { std::this_thread::yield(); }
            }
        }

        CmdSlot& slot = self->ring[next_e & kRingMask];
        slot.task_count     = task_count;
        slot.active_workers = (task_count < self->n_workers) ? task_count : self->n_workers;
        slot.fn             = fn;
        slot.ctx            = tctx;
        slot.next_task.store(0u, std::memory_order_relaxed);
        slot.done_tasks.store(0u, std::memory_order_relaxed);
        slot.done_workers.store(0u, std::memory_order_relaxed);
        self->epoch.store(next_e, std::memory_order_release);

        for (;;) {
            const uint32_t idx = slot.next_task.fetch_add(1u, std::memory_order_relaxed);
            if (idx >= task_count) break;
            fn(tctx, idx);
            slot.done_tasks.fetch_add(1u, std::memory_order_release);
        }
        uint32_t spins = 0u;
        while (slot.done_tasks.load(std::memory_order_acquire) < task_count) {
            if (spins < 16384u) {
                bench_cpu_relax();
                ++spins;
            } else {
                std::this_thread::yield();
            }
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

void warmup_spin_worker(void* /*ctx*/, uint32_t wid) {
    volatile uint64_t acc = 0x9E3779B97F4A7C15ULL ^ wid;
    const auto t0 = std::chrono::steady_clock::now();
    while (std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count() < 25.0) {
        for (int i = 0; i < 4096; ++i) acc = acc * 6364136223846793005ULL + 1ULL;
    }
    (void)acc;
}

double median_of(std::vector<double>& v) {
    std::sort(v.begin(), v.end());
    return v[v.size() / 2];
}

void emit_batch_chunked(
    const WirehairV3Encoder* enc,
    uint32_t start_id,
    uint32_t total_count,
    uint32_t S,
    uint8_t* batch_buf,
    uint32_t batch_cap,
    uint32_t* ids_scratch,
    void** ptrs_scratch)
{
    uint32_t done = 0u;
    while (done < total_count) {
        const uint32_t cnt = (total_count - done < batch_cap) ? (total_count - done) : batch_cap;
        for (uint32_t i = 0u; i < cnt; ++i) {
            ids_scratch[i]  = start_id + done + i;
            ptrs_scratch[i] = batch_buf + static_cast<size_t>(i) * S;
        }
        wirehair_v3_encoder_emit_repair_batch(enc, ids_scratch, ptrs_scratch, cnt, S);
        done += cnt;
    }
}

void bench_cell(PersistentPool& pool, uint32_t K, uint32_t S, uint32_t loss_pct, uint32_t n_threads) {
    const uint64_t msg_bytes = static_cast<uint64_t>(K) * S;
    AlignedBuf msg(static_cast<size_t>(msg_bytes));
    AlignedBuf out(static_cast<size_t>(msg_bytes));
    for (size_t i = 0; i < msg_bytes; ++i) msg.ptr[i] = static_cast<uint8_t>((i * 131u + 7u) & 0xFFu);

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
    if (earena.len > 0) std::memset(earena.ptr, 0, earena.len);
    if (darena.len > 0) std::memset(darena.ptr, 0, darena.len);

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

    const bool is_r0 = (ereq.regime == WirehairV3Regime_R0_Cauchy);
    const uint32_t n_rep_emit = (K * loss_pct) / 100u > 0u ? (K * loss_pct) / 100u : 1u;
    const uint32_t emit_cnt   = (K < 4096u) ? K : 4096u;
    const uint32_t batch_cap  = 4096u;
    AlignedBuf batch_buf(static_cast<size_t>(batch_cap) * S);
    std::vector<uint32_t> batch_ids(batch_cap);
    std::vector<void*>    batch_ptrs(batch_cap);

    const int reps = (K >= 262144u) ? 5 : ((K >= 16384u) ? 9 : 25);
    std::vector<double> v3_cold_enc_gbs, v3_warm_enc_gbs, v3_emit_gbs, v3_try_dec_gbs, v3_full_dec_gbs;

    for (int it = 0; it < reps; ++it) {
        // (a) Cold `encoder_init` (+ `emit_repair_batch(n_rep_emit)` on R0 where encode_block is O(1) zero-copy)
        auto tc0 = std::chrono::steady_clock::now();
        WirehairV3Encoder* c_enc = nullptr;
        wirehair_v3_encoder_init(&desc, msg.ptr, &eopts, earena.ptr, earena.len, &c_enc);
        if (is_r0) {
            emit_batch_chunked(c_enc, K, n_rep_emit, S, batch_buf.ptr, batch_cap, batch_ids.data(), batch_ptrs.data());
        }
        auto tc1 = std::chrono::steady_clock::now();
        v3_cold_enc_gbs.push_back((static_cast<double>(msg_bytes) / 1e9) / std::chrono::duration<double>(tc1 - tc0).count());
        enc = c_enc;

        // (b) Warm reusable-plan `encode_block` (+ `emit_repair_batch(n_rep_emit)` on R0)
        auto tw0 = std::chrono::steady_clock::now();
        wirehair_v3_encoder_encode_block(enc);
        if (is_r0) {
            emit_batch_chunked(enc, K, n_rep_emit, S, batch_buf.ptr, batch_cap, batch_ids.data(), batch_ptrs.data());
        }
        auto tw1 = std::chrono::steady_clock::now();
        v3_warm_enc_gbs.push_back((static_cast<double>(msg_bytes) / 1e9) / std::chrono::duration<double>(tw1 - tw0).count());

        // (c) `PrepEmit` (`emit_repair_batch` across `min(K, 4096)` repairs)
        auto te0 = std::chrono::steady_clock::now();
        emit_batch_chunked(enc, K, emit_cnt, S, batch_buf.ptr, batch_cap, batch_ids.data(), batch_ptrs.data());
        auto te1 = std::chrono::steady_clock::now();
        v3_emit_gbs.push_back((static_cast<double>(emit_cnt) * S / 1e9) / std::chrono::duration<double>(te1 - te0).count());

        // (d) Isolated `try_decode` + Full `init + zero-copy ingest + try_decode`
        auto td0 = std::chrono::steady_clock::now();
        WirehairV3Decoder* dec = nullptr;
        wirehair_v3_decoder_init(&desc, &dopts, darena.ptr, darena.len, &dec);
        for (uint32_t i = 0; i < K; ++i) {
            uint32_t sl = 0u, cap = 0u;
            void* p = nullptr;
            wirehair_v3_decoder_reserve_slot(dec, &sl, &p, &cap);
            std::memcpy(p, rx_pkts.ptr + static_cast<size_t>(i) * S, S);
            wirehair_v3_decoder_commit_slot(dec, sl, rx_ids[i], S);
        }
        auto td_solve0 = std::chrono::steady_clock::now();
        const WirehairV3Result dres = wirehair_v3_decoder_try_decode(dec);
        auto td1 = std::chrono::steady_clock::now();
        if (dres != WirehairV3_Success) {
            std::fprintf(stderr, "Bench try_decode returned %d at K=%u!\n", static_cast<int>(dres), K);
            std::abort();
        }
        const double sec_try  = std::chrono::duration<double>(td1 - td_solve0).count();
        const double sec_full = std::chrono::duration<double>(td1 - td0).count();
        v3_try_dec_gbs.push_back((static_cast<double>(msg_bytes) / 1e9) / (sec_try > 1e-9 ? sec_try : 1e-9));
        v3_full_dec_gbs.push_back((static_cast<double>(msg_bytes) / 1e9) / sec_full);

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
        AlignedBuf emit_sink(static_cast<size_t>(S));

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
        std::printf("%-9s | %7u | %2uT | %6.2f GB/s | %6.2f GB/s | %6.2f GB/s | %6.2f GB/s | %6.2f GB/s | %5.2f / %5.2f GB/s | %6.3fx / %6.3fx\n",
                    reg_str, K, n_threads,
                    median_of(v3_cold_enc_gbs), median_of(v3_warm_enc_gbs), median_of(v3_emit_gbs),
                    median_of(v3_try_dec_gbs), median_of(v3_full_dec_gbs),
                    v2_enc_med, v2_dec_med,
                    enc_live_ram_ratio, dec_live_ram_ratio);
    } else {
        std::printf("%-9s | %7u | %2uT | %6.2f GB/s | %6.2f GB/s | %6.2f GB/s | %6.2f GB/s | %6.2f GB/s | %18s | %6.3fx / %6.3fx\n",
                    reg_str, K, n_threads,
                    median_of(v3_cold_enc_gbs), median_of(v3_warm_enc_gbs), median_of(v3_emit_gbs),
                    median_of(v3_try_dec_gbs), median_of(v3_full_dec_gbs),
                    (K > 64000u ? "N/A (WH2 <= 64K)" : "---"),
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

    PersistentPool pool(threads);
    WirehairV3Exec ex = pool.exec();
    if (ex.parallel_for != nullptr) {
        ex.parallel_for(ex.exec_ctx, threads, warmup_spin_worker, nullptr);
    } else {
        warmup_spin_worker(nullptr, 0u);
    }

    std::printf("=== Wirehair V3.0 vs V2.0 Benchmark (ISA=%s, S=1408 B, Loss=%u%%, Threads=%u) ===\n",
                wirehair_v3_active_isa_name(WirehairV3Isa_Auto), loss_pct, threads);
    std::printf("%-9s | %7s | %3s | %11s | %11s | %11s | %11s | %11s | %18s | %15s\n",
                "Regime", "K", "Thr", "Cold Enc", "Warm Enc", "PrepEmit", "TryDecode", "Full Dec",
                "WH2 Enc / Dec", "RAM Enc / Dec");
    std::printf("----------+---------+-----+-------------+-------------+-------------+-------------+-------------+--------------------+----------------\n");

    const uint32_t ks[] = {64u, 288u, 1024u, 4096u, 16384u, 60000u, 262144u, 1048576u};
    for (uint32_t K : ks) {
        bench_cell(pool, K, 1408u, loss_pct, threads);
    }
    return 0;
}
