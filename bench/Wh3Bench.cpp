#include <wirehair/wirehair.h>
#include <wirehair/wirehair_v3.h>

#include <algorithm>
#include <atomic>
#include <cerrno>
#include <chrono>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <thread>
#include <vector>

#if defined(_MSC_VER) && (defined(_M_X64) || defined(_M_IX86))
#include <immintrin.h>
#elif defined(_MSC_VER) && defined(_M_ARM64)
#include <intrin.h>
#endif

#if defined(__linux__)
#include <pthread.h>
#include <sched.h>
#endif

namespace {

inline void bench_cpu_relax() noexcept {
#if defined(_MSC_VER) && (defined(_M_X64) || defined(_M_IX86))
    _mm_pause();
#elif defined(_MSC_VER) && defined(_M_ARM64)
    __yield();
#elif defined(__x86_64__) || defined(_M_X64) || defined(__i386__)
    __asm__ volatile("pause" ::: "memory");
#elif defined(__aarch64__) || defined(_M_ARM64)
    __asm__ volatile("yield" ::: "memory");
#endif
}

inline void require_v3(WirehairV3Result r, const char* op, uint32_t K) {
    if (r != WirehairV3_Success) {
        std::fprintf(stderr, "FATAL: V3 %s failed with %d (%s) at K=%u\n",
                     op, static_cast<int>(r), wirehair_v3_result_string(r), K);
        std::abort();
    }
}

inline void require_v3_ingest(WirehairV3Result r, const char* op, uint32_t K) {
    if (r != WirehairV3_NeedMore && r != WirehairV3_Success) {
        std::fprintf(stderr, "FATAL: V3 %s failed with %d (%s) at K=%u\n",
                     op, static_cast<int>(r), wirehair_v3_result_string(r), K);
        std::abort();
    }
}

inline void require_v2(WirehairV2Result r, const char* op, uint32_t K) {
    if (r != WirehairV2_Success) {
        std::fprintf(stderr, "FATAL: V2 %s failed with %d (%s) at K=%u\n",
                     op, static_cast<int>(r), wirehair_v2_result_string(r), K);
        std::abort();
    }
}

inline uint64_t bench_splitmix64(uint64_t& state) noexcept {
    uint64_t z = (state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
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
            // Pin physical cores in natural hardware CCD order (0..7 = CCD 0, 8..15 = CCD 1, ...) before SMT:
            for (int c = 0; c < CPU_SETSIZE; ++c) {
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
    uint32_t K,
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
        require_v3(wirehair_v3_encoder_emit_repair_batch(enc, ids_scratch, ptrs_scratch, cnt, S),
                   "encoder_emit_repair_batch", K);
        done += cnt;
    }
}

void bench_cell(PersistentPool& pool, uint32_t K, uint32_t S, uint32_t loss_pct, uint32_t n_threads) {
    static constexpr uint32_t kMaxExtraRepairs = 32u;
    const uint64_t msg_bytes = static_cast<uint64_t>(K) * S;
    AlignedBuf msg(static_cast<size_t>(msg_bytes));
    AlignedBuf out(static_cast<size_t>(msg_bytes));
    // Non-periodic SplitMix64 fill so cross-block swaps (e.g. S=1408 = 5.5 * 256) never alias!
    uint64_t fill_rng = 0xD1B54A32D192ED03ULL ^ (static_cast<uint64_t>(K) << 16) ^ S;
    size_t fill_off = 0u;
    for (; fill_off + 8u <= msg.len; fill_off += 8u) {
        const uint64_t w = bench_splitmix64(fill_rng);
        std::memcpy(msg.ptr + fill_off, &w, 8u);
    }
    for (; fill_off < msg.len; ++fill_off) {
        msg.ptr[fill_off] = static_cast<uint8_t>(bench_splitmix64(fill_rng) & 0xFFu);
    }

    WirehairV3Exec ex = pool.exec();

    WirehairV3Descriptor desc{};
    require_v3(wirehair_v3_descriptor_init(&desc, 0ULL, msg_bytes, S, 0x20261215u),
               "descriptor_init", K);

    WirehairV3EncoderOptions eopts{};
    eopts.struct_bytes    = sizeof(eopts);
    eopts.options_version = WIREHAIR_V3_API_VERSION;
    eopts.source_policy   = WirehairV3Source_BorrowedImmutable;
    eopts.exec            = ex;

    WirehairV3DecoderOptions dopts{};
    dopts.struct_bytes          = sizeof(dopts);
    dopts.options_version       = WIREHAIR_V3_API_VERSION;
    dopts.max_extra_repairs     = kMaxExtraRepairs;
    dopts.external_output_buf   = out.ptr;
    dopts.external_output_bytes = msg_bytes;
    dopts.exec                  = ex;

    WirehairV3Requirements ereq{}, dreq{};
    require_v3(wirehair_v3_encoder_requirements(&desc, &eopts, &ereq), "encoder_requirements", K);
    require_v3(wirehair_v3_decoder_requirements(&desc, &dopts, &dreq), "decoder_requirements", K);

    AlignedBuf earena(static_cast<size_t>(ereq.arena_bytes));
    AlignedBuf darena(static_cast<size_t>(dreq.arena_bytes));
    if (earena.len > 0) std::memset(earena.ptr, 0, earena.len);
    if (darena.len > 0) std::memset(darena.ptr, 0, darena.len);

    // Pre-generate K + kMaxExtraRepairs received packets at `loss_pct`% loss for clean decode timing!
    WirehairV3Encoder* enc = nullptr;
    require_v3(wirehair_v3_encoder_init(&desc, msg.ptr, &eopts, earena.ptr, earena.len, &enc),
               "encoder_init(setup)", K);

    const uint32_t rx_cap = K + kMaxExtraRepairs;
    std::vector<uint32_t> rx_ids;
    rx_ids.reserve(rx_cap);
    uint64_t rng = 0x123456789ABCDEFULL;
    for (uint32_t id = 0; rx_ids.size() < rx_cap; ++id) {
        rng = rng * 6364136223846793005ULL + 1ULL;
        const uint32_t p = static_cast<uint32_t>((rng >> 32) % 100ULL);
        if (id < K && p < loss_pct) continue;
        rx_ids.push_back(id);
    }

    AlignedBuf rx_pkts(static_cast<size_t>(rx_cap) * S);
    for (uint32_t i = 0; i < rx_cap; ++i) {
        uint32_t plen = 0u;
        require_v3(wirehair_v3_encoder_emit_packet(
                       enc, rx_ids[i], rx_pkts.ptr + static_cast<size_t>(i) * S, S, &plen),
                   "encoder_emit_packet", K);
        if (plen != S) {
            std::fprintf(stderr, "FATAL: V3 emit_packet plen=%u != S=%u at K=%u\n", plen, S, K);
            std::abort();
        }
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
        require_v3(wirehair_v3_encoder_init(&desc, msg.ptr, &eopts, earena.ptr, earena.len, &c_enc),
                   "encoder_init(cold)", K);
        if (is_r0) {
            emit_batch_chunked(c_enc, K, K, n_rep_emit, S, batch_buf.ptr, batch_cap, batch_ids.data(), batch_ptrs.data());
        }
        auto tc1 = std::chrono::steady_clock::now();
        v3_cold_enc_gbs.push_back((static_cast<double>(msg_bytes) / 1e9) / std::chrono::duration<double>(tc1 - tc0).count());
        enc = c_enc;

        // (b) Warm reusable-plan `encode_block` (+ `emit_repair_batch(n_rep_emit)` on R0)
        auto tw0 = std::chrono::steady_clock::now();
        require_v3(wirehair_v3_encoder_encode_block(enc), "encoder_encode_block", K);
        if (is_r0) {
            emit_batch_chunked(enc, K, K, n_rep_emit, S, batch_buf.ptr, batch_cap, batch_ids.data(), batch_ptrs.data());
        }
        auto tw1 = std::chrono::steady_clock::now();
        v3_warm_enc_gbs.push_back((static_cast<double>(msg_bytes) / 1e9) / std::chrono::duration<double>(tw1 - tw0).count());

        // (c) `PrepEmit` (`emit_repair_batch` across `min(K, 4096)` repairs)
        auto te0 = std::chrono::steady_clock::now();
        emit_batch_chunked(enc, K, K, emit_cnt, S, batch_buf.ptr, batch_cap, batch_ids.data(), batch_ptrs.data());
        auto te1 = std::chrono::steady_clock::now();
        v3_emit_gbs.push_back((static_cast<double>(emit_cnt) * S / 1e9) / std::chrono::duration<double>(te1 - te0).count());

        // Poison output outside the timed decode window so every iteration proves real recovery:
        if (it == 0) {
            std::memset(out.ptr, 0xA5, out.len);
        } else {
            out.ptr[0]              ^= 0xFFu;
            out.ptr[out.len / 2u]   ^= 0xFFu;
            out.ptr[out.len - 1u]   ^= 0xFFu;
        }

        // (d) Isolated `try_decode` + Full `init + zero-copy ingest + try_decode`
        auto td0 = std::chrono::steady_clock::now();
        WirehairV3Decoder* dec = nullptr;
        require_v3(wirehair_v3_decoder_init(&desc, &dopts, darena.ptr, darena.len, &dec),
                   "decoder_init", K);
        for (uint32_t i = 0; i < K; ++i) {
            uint32_t sl = 0u, cap = 0u;
            void* p = nullptr;
            require_v3(wirehair_v3_decoder_reserve_slot(dec, &sl, &p, &cap), "reserve_slot", K);
            if (p == nullptr || cap < S) {
                std::fprintf(stderr, "FATAL: V3 reserve_slot p=%p cap=%u < S=%u\n", p, cap, S);
                std::abort();
            }
            std::memcpy(p, rx_pkts.ptr + static_cast<size_t>(i) * S, S);
            require_v3_ingest(wirehair_v3_decoder_commit_slot(dec, sl, rx_ids[i], S), "commit_slot", K);
        }
        auto td_solve0 = std::chrono::steady_clock::now();
        WirehairV3Result dres = wirehair_v3_decoder_try_decode(dec);
        uint32_t extra_idx = K;
        while (dres == WirehairV3_NeedMore && extra_idx < rx_cap) {
            uint32_t sl = 0u, cap = 0u;
            void* p = nullptr;
            require_v3(wirehair_v3_decoder_reserve_slot(dec, &sl, &p, &cap), "reserve_slot(extra)", K);
            if (p == nullptr || cap < S) {
                std::fprintf(stderr, "FATAL: V3 reserve_slot(extra) p=%p cap=%u < S=%u\n", p, cap, S);
                std::abort();
            }
            std::memcpy(p, rx_pkts.ptr + static_cast<size_t>(extra_idx) * S, S);
            require_v3_ingest(wirehair_v3_decoder_commit_slot(dec, sl, rx_ids[extra_idx], S), "commit_slot(extra)", K);
            ++extra_idx;
            dres = wirehair_v3_decoder_try_decode(dec);
        }
        auto td1 = std::chrono::steady_clock::now();
        require_v3(dres, "decoder_try_decode", K);

        const double sec_try  = std::chrono::duration<double>(td1 - td_solve0).count();
        const double sec_full = std::chrono::duration<double>(td1 - td0).count();
        v3_try_dec_gbs.push_back((static_cast<double>(msg_bytes) / 1e9) / (sec_try > 1e-9 ? sec_try : 1e-9));
        v3_full_dec_gbs.push_back((static_cast<double>(msg_bytes) / 1e9) / sec_full);

        if (it == 0) {
            if (std::memcmp(msg.ptr, out.ptr, out.len) != 0) {
                std::fprintf(stderr, "FATAL: V3 decode payload mismatch at K=%u!\n", K);
                std::abort();
            }
        } else if (out.ptr[0] != msg.ptr[0] ||
                   out.ptr[out.len / 2u] != msg.ptr[out.len / 2u] ||
                   out.ptr[out.len - 1u] != msg.ptr[out.len - 1u]) {
            std::fprintf(stderr, "FATAL: V3 decode sentinel mismatch at K=%u it=%d!\n", K, it);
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
        require_v2(wirehair_v2_encoder_create_with_options(
                       msg.ptr, msg_bytes, S, &v2opts, prof32, sizeof(prof32), &prof_bytes, &v2e_setup),
                   "encoder_create_with_options(setup)", K);
        AlignedBuf v2_rx(static_cast<size_t>(rx_cap) * S);
        for (uint32_t i = 0; i < rx_cap; ++i) {
            uint32_t b_out = 0u;
            require_v2(wirehair_v2_encode(v2e_setup, rx_ids[i], v2_rx.ptr + static_cast<size_t>(i) * S, S, &b_out),
                       "encode(setup)", K);
            if (b_out != S) {
                std::fprintf(stderr, "FATAL: V2 encode(setup) b_out=%u != S=%u at K=%u\n", b_out, S, K);
                std::abort();
            }
        }
        wirehair_v2_free(v2e_setup);

        for (int it = 0; it < v2_reps; ++it) {
            auto t0 = std::chrono::steady_clock::now();
            WirehairV2Codec v2e = nullptr;
            require_v2(wirehair_v2_encoder_create_with_options(
                           msg.ptr, msg_bytes, S, &v2opts, prof32, sizeof(prof32), &prof_bytes, &v2e),
                       "encoder_create_with_options", K);
            for (uint32_t r = 0; r < n_rep_emit; ++r) {
                uint32_t b_out = 0u;
                require_v2(wirehair_v2_encode(v2e, K + r, emit_sink.ptr, S, &b_out), "encode", K);
                if (b_out != S) {
                    std::fprintf(stderr, "FATAL: V2 encode b_out=%u != S=%u at K=%u\n", b_out, S, K);
                    std::abort();
                }
            }
            wirehair_v2_free(v2e);
            auto t1 = std::chrono::steady_clock::now();
            v2_enc.push_back((static_cast<double>(msg_bytes) / 1e9) / std::chrono::duration<double>(t1 - t0).count());

            // Independently poison `out.ptr` before V2 decode so V3's earlier plaintext cannot mask a V2 failure!
            if (it == 0) {
                std::memset(out.ptr, 0x5A, out.len);
            } else {
                out.ptr[0]            ^= 0xFFu;
                out.ptr[out.len / 2u] ^= 0xFFu;
                out.ptr[out.len - 1u] ^= 0xFFu;
            }

            auto td0 = std::chrono::steady_clock::now();
            WirehairV2Codec v2d = nullptr;
            require_v2(wirehair_v2_decoder_create(prof32, prof_bytes, &v2d), "decoder_create", K);
            WirehairV2Result v2_dres = WirehairV2_NeedMore;
            for (uint32_t i = 0; i < rx_cap; ++i) {
                v2_dres = wirehair_v2_decode(v2d, rx_ids[i], v2_rx.ptr + static_cast<size_t>(i) * S, S);
                if (v2_dres == WirehairV2_Success) break;
                if (v2_dres != WirehairV2_NeedMore) {
                    require_v2(v2_dres, "decode", K);
                }
            }
            require_v2(v2_dres, "decode(converge)", K);
            uint64_t rbytes = 0ULL;
            require_v2(wirehair_v2_recover(v2d, out.ptr, msg_bytes, &rbytes), "recover", K);
            if (rbytes != msg_bytes) {
                std::fprintf(stderr, "FATAL: V2 recover rbytes=%llu != msg_bytes=%llu at K=%u\n",
                             static_cast<unsigned long long>(rbytes),
                             static_cast<unsigned long long>(msg_bytes), K);
                std::abort();
            }
            wirehair_v2_free(v2d);
            auto td1 = std::chrono::steady_clock::now();
            v2_dec.push_back((static_cast<double>(msg_bytes) / 1e9) / std::chrono::duration<double>(td1 - td0).count());

            if (it == 0) {
                if (std::memcmp(msg.ptr, out.ptr, out.len) != 0) {
                    std::fprintf(stderr, "FATAL: V2 decode payload mismatch at K=%u!\n", K);
                    std::abort();
                }
            } else if (out.ptr[0] != msg.ptr[0] ||
                       out.ptr[out.len / 2u] != msg.ptr[out.len / 2u] ||
                       out.ptr[out.len - 1u] != msg.ptr[out.len - 1u]) {
                std::fprintf(stderr, "FATAL: V2 decode sentinel mismatch at K=%u it=%d!\n", K, it);
                std::abort();
            }
        }
        v2_enc_med = median_of(v2_enc);
        v2_dec_med = median_of(v2_dec);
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

bool parse_u32_arg(const char* s, uint32_t lo, uint32_t hi, uint32_t* out) {
    if (!s || *s == '\0') return false;
    errno = 0;
    char* end = nullptr;
    const long v = std::strtol(s, &end, 10);
    if (errno != 0 || end == s || *end != '\0') return false;
    if (v < static_cast<long>(lo) || v > static_cast<long>(hi)) return false;
    *out = static_cast<uint32_t>(v);
    return true;
}

} // namespace

int main(int argc, char** argv) {
    const WirehairResult init_res = wirehair_init();
    if (init_res != Wirehair_Success) {
        std::fprintf(stderr, "FATAL: wirehair_init() failed with %d\n", static_cast<int>(init_res));
        return 1;
    }
    uint32_t threads  = 1u;
    uint32_t loss_pct = 50u;
    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
            if (!parse_u32_arg(argv[++i], 1u, 1024u, &threads)) {
                std::fprintf(stderr, "Invalid --threads '%s' (expected integer in [1, 1024])\n", argv[i]);
                return 1;
            }
        } else if (std::strcmp(argv[i], "--loss") == 0 && i + 1 < argc) {
            if (!parse_u32_arg(argv[++i], 0u, 99u, &loss_pct)) {
                std::fprintf(stderr, "Invalid --loss '%s' (expected integer in [0, 99])\n", argv[i]);
                return 1;
            }
        } else {
            std::fprintf(stderr, "Usage: %s [--threads 1..1024] [--loss 0..99]\n", argv[0]);
            return 1;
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
    if (loss_pct == 0u) {
        std::printf("Note: Loss=0%% exercises the L0 0-loss systematic fast path during commit_slot (Full Dec = full zero-copy ingest; TryDecode = O(1) already-solved check).\n");
    }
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
