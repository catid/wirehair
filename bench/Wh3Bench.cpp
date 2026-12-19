// Public-API Head-to-Head Benchmark: Pure-Binary Wirehair V3 vs Wirehair V2 vs Wirehair V1.
//
// Strictly uses public C99 APIs (<wirehair/wirehair.h>, <wirehair/wirehair_v3.h>),
// matches exact `n_rep_emit` repair emission counts and identical `rx_ids` arrival streams
// across V3, V2, and V1 (with restored apples-to-apples max_extra_repairs = 32), poisons and
// verifies ALL timed cold/warm/batch encoder outputs AND decoded payloads, enforces fail-closed
// 1T/MT CPU affinity pinning, tracks hot_alloc == 0 across caller + worker threads, and supports
// both human-readable table mode and machine-readable CSV mode (`--csv` / `--header`) for
// `scripts/verify_perf_gates.py`.

#include <wirehair/wirehair.h>
#include <wirehair/wirehair_v3.h>

#include <algorithm>
#include <atomic>
#include <cerrno>
#include <chrono>
#include <climits>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <memory>
#include <new>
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

// ============================================================================
// P2A-P1-31: Cross-thread C/C++ hot-path allocation detector (caller + workers)
// Zero overhead when Wirehair V3 hot paths perform 0 allocations!
// ============================================================================
#if defined(__GLIBC__) && !defined(__SANITIZE_ADDRESS__) && !defined(__SANITIZE_THREAD__) && !defined(__SANITIZE_MEMORY__)
# if defined(__has_feature)
#  if !__has_feature(address_sanitizer) && !__has_feature(thread_sanitizer) && !__has_feature(memory_sanitizer)
#   define WH3_BENCH_HAS_ALLOC_HOOK 1
#  endif
# else
#  define WH3_BENCH_HAS_ALLOC_HOOK 1
# endif
#endif

namespace {
std::atomic<bool>     g_hot_alloc_armed{false};
std::atomic<uint64_t> g_hot_alloc_count{0};

struct HotAllocGuard {
    HotAllocGuard() noexcept { g_hot_alloc_armed.store(true, std::memory_order_seq_cst); }
    ~HotAllocGuard() noexcept { g_hot_alloc_armed.store(false, std::memory_order_seq_cst); }
    HotAllocGuard(const HotAllocGuard&) = delete;
    HotAllocGuard& operator=(const HotAllocGuard&) = delete;
};
}  // namespace

#if defined(WH3_BENCH_HAS_ALLOC_HOOK)
extern "C" {
void* __libc_malloc(size_t);
void* __libc_calloc(size_t, size_t);
void* __libc_realloc(void*, size_t);
void* __libc_memalign(size_t, size_t);
void  __libc_free(void*);

void* malloc(size_t sz) noexcept {
    if (g_hot_alloc_armed.load(std::memory_order_relaxed)) {
        g_hot_alloc_count.fetch_add(1ULL, std::memory_order_relaxed);
    }
    return __libc_malloc(sz);
}
void* calloc(size_t n, size_t sz) noexcept {
    if (g_hot_alloc_armed.load(std::memory_order_relaxed)) {
        g_hot_alloc_count.fetch_add(1ULL, std::memory_order_relaxed);
    }
    return __libc_calloc(n, sz);
}
void* realloc(void* p, size_t sz) noexcept {
    if (g_hot_alloc_armed.load(std::memory_order_relaxed)) {
        g_hot_alloc_count.fetch_add(1ULL, std::memory_order_relaxed);
    }
    return __libc_realloc(p, sz);
}
void free(void* p) noexcept {
    __libc_free(p);
}
int posix_memalign(void** memptr, size_t alignment, size_t size) noexcept {
    if (g_hot_alloc_armed.load(std::memory_order_relaxed)) {
        g_hot_alloc_count.fetch_add(1ULL, std::memory_order_relaxed);
    }
    if (alignment == 0u || (alignment % sizeof(void*)) != 0u || (alignment & (alignment - 1u)) != 0u) {
        return EINVAL;
    }
    void* p = __libc_memalign(alignment, size);
    if (!p && size != 0u) return ENOMEM;
    *memptr = p;
    return 0;
}
void* aligned_alloc(size_t alignment, size_t size) noexcept {
    if (g_hot_alloc_armed.load(std::memory_order_relaxed)) {
        g_hot_alloc_count.fetch_add(1ULL, std::memory_order_relaxed);
    }
    return __libc_memalign(alignment, size);
}
void* memalign(size_t alignment, size_t size) noexcept {
    if (g_hot_alloc_armed.load(std::memory_order_relaxed)) {
        g_hot_alloc_count.fetch_add(1ULL, std::memory_order_relaxed);
    }
    return __libc_memalign(alignment, size);
}
}  // extern "C"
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

inline void require_v1(WirehairResult r, const char* op, uint32_t K) {
    if (r != Wirehair_Success) {
        std::fprintf(stderr, "FATAL: V1 %s failed with %d (%s) at K=%u\n",
                     op, static_cast<int>(r), wirehair_result_string(r), K);
        std::abort();
    }
}

inline uint64_t bench_splitmix64(uint64_t& state) noexcept {
    uint64_t z = (state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

struct PktDigest {
    uint64_t h0 = 0ULL;
    uint64_t h1 = 0ULL;
    bool operator==(const PktDigest& o) const noexcept { return h0 == o.h0 && h1 == o.h1; }
    bool operator!=(const PktDigest& o) const noexcept { return !(*this == o); }
};

inline PktDigest digest_packet(const uint8_t* data, size_t len) noexcept {
    uint64_t a = 0x243F6A8885A308D3ULL ^ static_cast<uint64_t>(len);
    uint64_t b = 0x13198A2E03707344ULL ^ (static_cast<uint64_t>(len) * 0x9E3779B97F4A7C15ULL);
    size_t off = 0u;
    for (; off + 8u <= len; off += 8u) {
        uint64_t w = 0ULL;
        std::memcpy(&w, data + off, 8u);
        a ^= w;
        a = (a ^ (a >> 30)) * 0xBF58476D1CE4E5B9ULL;
        b = (b + w + 0x9E3779B97F4A7C15ULL) ^ (a >> 17);
        b = (b ^ (b >> 27)) * 0x94D049BB133111EBULL;
    }
    if (off < len) {
        uint64_t tail = 0ULL;
        std::memcpy(&tail, data + off, len - off);
        a ^= tail ^ (static_cast<uint64_t>(len - off) << 56);
        a = (a ^ (a >> 30)) * 0xBF58476D1CE4E5B9ULL;
        b ^= tail + 0x9E3779B97F4A7C15ULL;
        b = (b ^ (b >> 27)) * 0x94D049BB133111EBULL;
    }
    a ^= (a >> 31);
    b ^= (b >> 31);
    return PktDigest{a, b};
}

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
            ptr = reinterpret_cast<uint8_t*>((reinterpret_cast<uintptr_t>(raw) + 63u) & ~uintptr_t(63u));
        }
    }
    ~AlignedBuf() { std::free(raw); }
    AlignedBuf(const AlignedBuf&) = delete;
    AlignedBuf& operator=(const AlignedBuf&) = delete;
};

enum class PinPolicy : uint8_t {
    Auto           = 0u,
    IntraCcdFirst  = 1u,
    CrossCcdStride = 2u,
};

inline const char* pin_policy_name(PinPolicy p) noexcept {
    switch (p) {
        case PinPolicy::IntraCcdFirst:  return "INTRA_CCD";
        case PinPolicy::CrossCcdStride: return "XCCD";
        default:                        return "AUTO";
    }
}

// C-BUG-06 Ruling: keep effective_pin_policy strictly unchanged vs Stage-1 for apples-to-apples 96-row parity!
inline PinPolicy effective_pin_policy(PinPolicy requested, uint32_t /*n_threads*/, uint32_t K) noexcept {
    if (requested != PinPolicy::Auto) return requested;
    if (K <= 4096u) {
        return PinPolicy::IntraCcdFirst;
    }
    return PinPolicy::CrossCcdStride;
}

#if defined(__linux__)
inline bool read_first_cpu_id_from_sysfs(const char* path, int* out_id) noexcept {
    FILE* fp = std::fopen(path, "r");
    if (!fp) return false;
    int val = -1;
    const int rc = std::fscanf(fp, "%d", &val);
    std::fclose(fp);
    if (rc == 1 && val >= 0) {
        *out_id = val;
        return true;
    }
    return false;
}

inline std::vector<int> build_pinned_cpu_order(const cpu_set_t& avail, PinPolicy policy, uint32_t* out_ccd_count) {
    std::vector<int> allowed;
    for (int c = 0; c < CPU_SETSIZE; ++c) {
        if (CPU_ISSET(c, &avail)) allowed.push_back(c);
    }
    if (allowed.size() <= 1u) {
        if (out_ccd_count) *out_ccd_count = static_cast<uint32_t>(allowed.size());
        return allowed;
    }

    std::map<int, std::vector<int>> ccd_primary;
    std::map<int, std::vector<int>> ccd_smt;
    std::map<int, bool> seen_core;
    int first_ccd = -1;

    for (int c : allowed) {
        int core_id = c;
        char core_path[128];
        std::snprintf(core_path, sizeof(core_path),
                      "/sys/devices/system/cpu/cpu%d/topology/thread_siblings_list", c);
        (void)read_first_cpu_id_from_sysfs(core_path, &core_id);

        int ccd_id = 0;
        char l3_path[128];
        std::snprintf(l3_path, sizeof(l3_path),
                      "/sys/devices/system/cpu/cpu%d/cache/index3/shared_cpu_list", c);
        if (!read_first_cpu_id_from_sysfs(l3_path, &ccd_id)) {
            char pkg_path[128];
            std::snprintf(pkg_path, sizeof(pkg_path),
                          "/sys/devices/system/cpu/cpu%d/topology/physical_package_id", c);
            if (!read_first_cpu_id_from_sysfs(pkg_path, &ccd_id)) {
                ccd_id = 0;
            }
        }
        if (first_ccd < 0) first_ccd = ccd_id;

        if (!seen_core[core_id]) {
            seen_core[core_id] = true;
            ccd_primary[ccd_id].push_back(c);
        } else {
            ccd_smt[ccd_id].push_back(c);
        }
    }

    std::vector<int> ccd_keys;
    if (first_ccd >= 0 && (ccd_primary.count(first_ccd) || ccd_smt.count(first_ccd))) {
        ccd_keys.push_back(first_ccd);
    }
    for (const auto& kv : ccd_primary) {
        if (kv.first != first_ccd) ccd_keys.push_back(kv.first);
    }
    for (const auto& kv : ccd_smt) {
        if (kv.first != first_ccd && !ccd_primary.count(kv.first)) ccd_keys.push_back(kv.first);
    }
    if (out_ccd_count) *out_ccd_count = static_cast<uint32_t>(ccd_keys.size());

    std::vector<int> order;
    order.reserve(allowed.size());
    if (policy == PinPolicy::CrossCcdStride) {
        auto emit_rr = [&](std::map<int, std::vector<int>>& groups) {
            size_t max_len = 0u;
            for (int k : ccd_keys) {
                const auto it = groups.find(k);
                if (it != groups.end() && it->second.size() > max_len) {
                    max_len = it->second.size();
                }
            }
            for (size_t idx = 0u; idx < max_len; ++idx) {
                for (int k : ccd_keys) {
                    const auto it = groups.find(k);
                    if (it != groups.end() && idx < it->second.size()) {
                        order.push_back(it->second[idx]);
                    }
                }
            }
        };
        emit_rr(ccd_primary);
        emit_rr(ccd_smt);
    } else {
        for (int k : ccd_keys) {
            const auto it = ccd_primary.find(k);
            if (it != ccd_primary.end()) {
                order.insert(order.end(), it->second.begin(), it->second.end());
            }
        }
        for (int k : ccd_keys) {
            const auto it = ccd_smt.find(k);
            if (it != ccd_smt.end()) {
                order.insert(order.end(), it->second.begin(), it->second.end());
            }
        }
    }
    return order;
}
#endif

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
    PinPolicy                 policy;
    uint32_t                  ccd_count = 1u;
    std::vector<int>          assigned_cpus;
    std::vector<std::thread>  threads;
    std::atomic<uint64_t>     epoch{0};
    std::atomic<bool>         stop{false};
    std::atomic<uint32_t>     workers_ready{0u};
    std::atomic<uint32_t>     pin_failures{0u};
    uint64_t                  retired_epoch = 0;
    CmdSlot                   ring[kRingSize]{};
#if defined(__linux__)
    cpu_set_t                 saved_affinity{};
    bool                      has_saved_affinity = false;
#endif

    explicit PersistentPool(uint32_t nw, PinPolicy pin_pol = PinPolicy::IntraCcdFirst)
        : n_workers(nw), policy(pin_pol) {
        std::vector<int> pin_cpus;
#if defined(__linux__)
        // P2A-P1-32: Fail-closed explicit CPU affinity pinning for BOTH 1T and MT!
        CPU_ZERO(&saved_affinity);
        if (sched_getaffinity(0, sizeof(saved_affinity), &saved_affinity) != 0) {
            std::fprintf(stderr, "FATAL: sched_getaffinity() failed (errno=%d)\n", errno);
            std::abort();
        }
        has_saved_affinity = true;
        pin_cpus = build_pinned_cpu_order(saved_affinity, pin_pol, &ccd_count);
        if (pin_cpus.size() < nw) {
            std::fprintf(stderr,
                         "FATAL: insufficient allowed CPUs for --threads %u (only %zu CPU(s) in affinity mask)\n",
                         nw, pin_cpus.size());
            std::abort();
        }
        assigned_cpus.assign(pin_cpus.begin(), pin_cpus.begin() + static_cast<ptrdiff_t>(nw));
        {
            cpu_set_t self_set;
            CPU_ZERO(&self_set);
            CPU_SET(assigned_cpus[0], &self_set);
            const int rc = pthread_setaffinity_np(pthread_self(), sizeof(self_set), &self_set);
            if (rc != 0) {
                std::fprintf(stderr, "FATAL: pthread_setaffinity_np(caller -> CPU %d) failed (rc=%d)\n",
                             assigned_cpus[0], rc);
                std::abort();
            }
            const int eff = sched_getcpu();
            if (eff >= 0 && eff != assigned_cpus[0]) {
                std::fprintf(stderr, "FATAL: caller effective CPU=%d != pinned CPU=%d\n", eff, assigned_cpus[0]);
                std::abort();
            }
        }
#endif
        if (nw <= 1u) return;

        threads.reserve(nw - 1u);
        for (uint32_t w = 1u; w < nw; ++w) {
            const int target_cpu = (assigned_cpus.size() >= nw) ? assigned_cpus[w] : -1;
            threads.emplace_back([this, w, target_cpu]() {
#if defined(__linux__)
                if (target_cpu >= 0) {
                    cpu_set_t wset;
                    CPU_ZERO(&wset);
                    CPU_SET(target_cpu, &wset);
                    const int rc = pthread_setaffinity_np(pthread_self(), sizeof(wset), &wset);
                    if (rc != 0) {
                        pin_failures.fetch_add(1u, std::memory_order_relaxed);
                    } else {
                        const int eff = sched_getcpu();
                        if (eff >= 0 && eff != target_cpu) {
                            pin_failures.fetch_add(1u, std::memory_order_relaxed);
                        }
                    }
                } else {
                    pin_failures.fetch_add(1u, std::memory_order_relaxed);
                }
#else
                (void)target_cpu;
#endif
                workers_ready.fetch_add(1u, std::memory_order_release);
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
        while (workers_ready.load(std::memory_order_acquire) < nw - 1u) {
            bench_cpu_relax();
        }
        if (pin_failures.load(std::memory_order_acquire) != 0u) {
            std::fprintf(stderr, "FATAL: %u worker thread(s) failed CPU affinity pinning!\n",
                         pin_failures.load(std::memory_order_relaxed));
            std::abort();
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
#if defined(__linux__)
        if (has_saved_affinity) {
            (void)pthread_setaffinity_np(pthread_self(), sizeof(saved_affinity), &saved_affinity);
        }
#endif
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

    WirehairV3Exec exec() noexcept {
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
    if (v.empty()) return 0.0;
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

void verify_batch_slice_against_digests(
    const uint8_t* batch_buf,
    uint32_t count,
    uint32_t S,
    const std::vector<PktDigest>& ref_digests,
    const char* label,
    uint32_t K,
    int it)
{
    if (ref_digests.size() != count) {
        std::fprintf(stderr, "FATAL: %s digest count mismatch (%zu vs %u) at K=%u it=%d\n",
                     label, ref_digests.size(), count, K, it);
        std::abort();
    }
    for (uint32_t i = 0u; i < count; ++i) {
        const PktDigest got = digest_packet(batch_buf + static_cast<size_t>(i) * S, S);
        if (got != ref_digests[i]) {
            std::fprintf(stderr, "FATAL: %s repair output mismatch at pkt_offset=%u K=%u S=%u it=%d!\n",
                         label, i, K, S, it);
            std::abort();
        }
    }
}

struct CellResult {
    const char* regime_name     = "Pc16";
    const char* isa_name        = "Scalar";
    const char* pin_name        = "1T";
    uint32_t    K               = 0u;
    uint32_t    S               = 0u;
    uint32_t    loss_pct        = 0u;
    uint32_t    threads         = 1u;
    double      cold_enc_gbs    = 0.0;
    double      warm_enc_gbs    = 0.0;
    double      warm_prep_gbs   = 0.0;
    double      emit_batch_gbs  = 0.0;
    double      try_dec_gbs     = 0.0;
    double      full_dec_gbs    = 0.0;
    double      v2_enc_gbs      = 0.0;
    double      v2_dec_gbs      = 0.0;
    double      v1_enc_gbs      = 0.0;
    double      v1_dec_gbs      = 0.0;
    double      cold_init_ms    = 0.0;
    double      warm_prep_ms    = 0.0;
    double      emit_rep_ms     = 0.0;
    double      dec_init_ms     = 0.0;
    double      dec_ingest_ms   = 0.0;
    double      dec_solve_ms    = 0.0;
    uint64_t    enc_arena_bytes = 0ULL;
    uint64_t    dec_arena_bytes = 0ULL;
    double      enc_ram_ratio   = 0.0;
    double      dec_ram_ratio   = 0.0;
    uint32_t    extra_pkts_v3   = 0u;
    uint64_t    hot_alloc       = 0ULL;
    bool        verified        = false;
    bool        beats_incumbent = true;
};

CellResult bench_cell(
    PersistentPool& pool,
    uint32_t K,
    uint32_t S,
    uint32_t loss_pct,
    uint32_t n_threads,
    WirehairV3IsaOverride isa_ov,
    bool with_v12,
    bool stage_prof)
{
    // P2A-P0-03: Restored apples-to-apples Stage-1 repair allowance = 32!
    static constexpr uint32_t kMaxExtraRepairs = 32u;
    const uint64_t msg_bytes = static_cast<uint64_t>(K) * S;
    AlignedBuf msg(static_cast<size_t>(msg_bytes));
    AlignedBuf out(static_cast<size_t>(msg_bytes));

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
    eopts.isa_override    = isa_ov;
    eopts.exec            = ex;

    WirehairV3DecoderOptions dopts{};
    dopts.struct_bytes          = sizeof(dopts);
    dopts.options_version       = WIREHAIR_V3_API_VERSION;
    dopts.max_extra_repairs     = kMaxExtraRepairs;
    dopts.isa_override          = isa_ov;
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

    const uint32_t n_rep_emit = (K * loss_pct) / 100u > 0u ? (K * loss_pct) / 100u : 1u;
    const uint32_t emit_cnt   = (K < 4096u) ? K : 4096u;
    const uint32_t batch_cap  = 4096u;
    AlignedBuf batch_buf(static_cast<size_t>(batch_cap) * S);
    std::vector<uint32_t> batch_ids(batch_cap);
    std::vector<void*>    batch_ptrs(batch_cap);

    // P2A-P0-10: Build independent single-repair reference digests for timed cold, warm, and emit_batch outputs!
    const uint32_t last_chunk_start = ((n_rep_emit - 1u) / batch_cap) * batch_cap;
    const uint32_t last_chunk_cnt   = n_rep_emit - last_chunk_start;
    std::vector<PktDigest> ref_emit_digests(emit_cnt);
    std::vector<PktDigest> ref_last_digests(last_chunk_cnt);
    {
        AlignedBuf ref_single(static_cast<size_t>(S));
        for (uint32_t i = 0u; i < emit_cnt; ++i) {
            uint32_t plen = 0u;
            require_v3(wirehair_v3_encoder_emit_repair(enc, K + i, ref_single.ptr, S, &plen),
                       "encoder_emit_repair(ref_first)", K);
            if (plen != S) {
                std::fprintf(stderr, "FATAL: V3 emit_repair(ref) plen=%u != S=%u at K=%u\n", plen, S, K);
                std::abort();
            }
            ref_emit_digests[i] = digest_packet(ref_single.ptr, S);
        }
        if (last_chunk_start == 0u && last_chunk_cnt <= emit_cnt) {
            for (uint32_t i = 0u; i < last_chunk_cnt; ++i) {
                ref_last_digests[i] = ref_emit_digests[i];
            }
        } else {
            for (uint32_t i = 0u; i < last_chunk_cnt; ++i) {
                uint32_t plen = 0u;
                require_v3(wirehair_v3_encoder_emit_repair(enc, K + last_chunk_start + i, ref_single.ptr, S, &plen),
                           "encoder_emit_repair(ref_last)", K);
                if (plen != S) {
                    std::fprintf(stderr, "FATAL: V3 emit_repair(ref_last) plen=%u != S=%u at K=%u\n", plen, S, K);
                    std::abort();
                }
                ref_last_digests[i] = digest_packet(ref_single.ptr, S);
            }
        }
        // When n_rep_emit spans multiple chunks, also verify every intermediate chunk against single-packet oracle!
        if (n_rep_emit > batch_cap) {
            uint32_t done = 0u;
            while (done < n_rep_emit) {
                const uint32_t cnt = (n_rep_emit - done < batch_cap) ? (n_rep_emit - done) : batch_cap;
                std::memset(batch_buf.ptr, 0xB7, static_cast<size_t>(cnt) * S);
                for (uint32_t i = 0u; i < cnt; ++i) {
                    batch_ids[i]  = K + done + i;
                    batch_ptrs[i] = batch_buf.ptr + static_cast<size_t>(i) * S;
                }
                require_v3(wirehair_v3_encoder_emit_repair_batch(enc, batch_ids.data(), batch_ptrs.data(), cnt, S),
                           "encoder_emit_repair_batch(multichunk_chk)", K);
                const uint32_t probes[3] = {0u, cnt / 2u, cnt - 1u};
                for (uint32_t pi = 0u; pi < 3u; ++pi) {
                    const uint32_t off_i = probes[pi];
                    uint32_t plen = 0u;
                    require_v3(wirehair_v3_encoder_emit_repair(enc, K + done + off_i, ref_single.ptr, S, &plen),
                               "encoder_emit_repair(chunk_probe)", K);
                    if (plen != S ||
                        std::memcmp(batch_buf.ptr + static_cast<size_t>(off_i) * S, ref_single.ptr, S) != 0) {
                        std::fprintf(stderr, "FATAL: V3 multi-chunk batch mismatch at id=%u K=%u\n",
                                     K + done + off_i, K);
                        std::abort();
                    }
                }
                done += cnt;
            }
        }
    }

    const int reps = (msg_bytes >= (256ULL << 20)) ? 3
                   : ((K >= 262144u || msg_bytes >= (64ULL << 20)) ? 5
                   : ((K >= 16384u) ? 9 : 19));

    // P2A-P1-33: Preallocate all timing vectors BEFORE the timed loop!
    std::vector<double> v3_cold_enc, v3_warm_enc, v3_warm_prep, v3_emit, v3_try_dec, v3_full_dec;
    std::vector<double> v3_cold_init_ms, v3_warm_prep_ms, v3_emit_rep_ms, v3_dec_init_ms, v3_dec_ingest_ms, v3_dec_solve_ms;
    v3_cold_enc.reserve(static_cast<size_t>(reps));
    v3_warm_enc.reserve(static_cast<size_t>(reps));
    v3_warm_prep.reserve(static_cast<size_t>(reps));
    v3_emit.reserve(static_cast<size_t>(reps));
    v3_try_dec.reserve(static_cast<size_t>(reps));
    v3_full_dec.reserve(static_cast<size_t>(reps));
    if (stage_prof) {
        v3_cold_init_ms.reserve(static_cast<size_t>(reps));
        v3_warm_prep_ms.reserve(static_cast<size_t>(reps));
        v3_emit_rep_ms.reserve(static_cast<size_t>(reps));
        v3_dec_init_ms.reserve(static_cast<size_t>(reps));
        v3_dec_ingest_ms.reserve(static_cast<size_t>(reps));
        v3_dec_solve_ms.reserve(static_cast<size_t>(reps));
    }

    uint32_t max_extra_v3 = 0u;
    uint32_t cold_checks  = 0u;
    uint32_t warm_checks  = 0u;
    uint32_t batch_checks = 0u;
    uint32_t dec_checks   = 0u;
    g_hot_alloc_count.store(0ULL, std::memory_order_seq_cst);

    // P2A-P1-33: Iteration it = -1 is 1 discarded codec warmup iteration (still verified & alloc-audited!).
    for (int it = -1; it < reps; ++it) {
        const bool record = (it >= 0);

        // (a) Cold `encoder_init + emit_repair_batch(n_rep_emit)` (exact match vs WH1/WH2 Enc+Emit!)
        std::memset(batch_buf.ptr, static_cast<int>(0xC1u ^ static_cast<uint32_t>(it + 1)),
                    static_cast<size_t>(last_chunk_cnt) * S);
        WirehairV3Encoder* c_enc = nullptr;
        std::chrono::steady_clock::time_point tc0, tc_init, tc1;
        {
            HotAllocGuard guard;
            tc0 = std::chrono::steady_clock::now();
            require_v3(wirehair_v3_encoder_init(&desc, msg.ptr, &eopts, earena.ptr, earena.len, &c_enc),
                       "encoder_init(cold)", K);
            if (stage_prof) tc_init = std::chrono::steady_clock::now();
            emit_batch_chunked(c_enc, K, K, n_rep_emit, S, batch_buf.ptr, batch_cap, batch_ids.data(), batch_ptrs.data());
            tc1 = std::chrono::steady_clock::now();
        }
        verify_batch_slice_against_digests(batch_buf.ptr, last_chunk_cnt, S, ref_last_digests, "cold_enc", K, it);
        ++cold_checks;
        if (record) {
            v3_cold_enc.push_back((static_cast<double>(msg_bytes) / 1e9) / std::chrono::duration<double>(tc1 - tc0).count());
            if (stage_prof) {
                v3_cold_init_ms.push_back(std::chrono::duration<double, std::milli>(tc_init - tc0).count());
            }
        }
        enc = c_enc;

        // (b) Warm reusable-plan `encode_block` + `emit_repair_batch(n_rep_emit)`
        std::memset(batch_buf.ptr, static_cast<int>(0xD2u ^ static_cast<uint32_t>(it + 1)),
                    static_cast<size_t>(last_chunk_cnt) * S);
        std::chrono::steady_clock::time_point tw0, tw_prep, tw1;
        {
            HotAllocGuard guard;
            tw0 = std::chrono::steady_clock::now();
            require_v3(wirehair_v3_encoder_encode_block(enc), "encoder_encode_block", K);
            tw_prep = std::chrono::steady_clock::now();
            emit_batch_chunked(enc, K, K, n_rep_emit, S, batch_buf.ptr, batch_cap, batch_ids.data(), batch_ptrs.data());
            tw1 = std::chrono::steady_clock::now();
        }
        verify_batch_slice_against_digests(batch_buf.ptr, last_chunk_cnt, S, ref_last_digests, "warm_enc", K, it);
        ++warm_checks;
        if (record) {
            const double sec_prep = std::chrono::duration<double>(tw_prep - tw0).count();
            v3_warm_prep.push_back((static_cast<double>(msg_bytes) / 1e9) / (sec_prep > 1e-9 ? sec_prep : 1e-9));
            v3_warm_enc.push_back((static_cast<double>(msg_bytes) / 1e9) / std::chrono::duration<double>(tw1 - tw0).count());
            if (stage_prof) {
                v3_warm_prep_ms.push_back(sec_prep * 1e3);
                v3_emit_rep_ms.push_back(std::chrono::duration<double, std::milli>(tw1 - tw_prep).count());
            }
        }

        // (c) `EmitBatch` (`emit_repair_batch` across `min(K, 4096)` repairs)
        std::memset(batch_buf.ptr, static_cast<int>(0xE3u ^ static_cast<uint32_t>(it + 1)),
                    static_cast<size_t>(emit_cnt) * S);
        std::chrono::steady_clock::time_point te0, te1;
        {
            HotAllocGuard guard;
            te0 = std::chrono::steady_clock::now();
            emit_batch_chunked(enc, K, K, emit_cnt, S, batch_buf.ptr, batch_cap, batch_ids.data(), batch_ptrs.data());
            te1 = std::chrono::steady_clock::now();
        }
        verify_batch_slice_against_digests(batch_buf.ptr, emit_cnt, S, ref_emit_digests, "emit_batch", K, it);
        ++batch_checks;
        if (record) {
            v3_emit.push_back((static_cast<double>(emit_cnt) * S / 1e9) / std::chrono::duration<double>(te1 - te0).count());
        }

        // Poison full output outside the timed decode window so every iteration verifies 100% of bytes!
        std::memset(out.ptr, static_cast<int>(0xA5u ^ static_cast<uint32_t>(it + 1)), out.len);

        // (d) Isolated `try_decode` + Full `init + zero-copy ingest + try_decode`
        std::chrono::steady_clock::time_point td0, td_init, td_solve0, td1;
        WirehairV3Result dres = WirehairV3_NeedMore;
        uint32_t extra_idx = K;
        {
            HotAllocGuard guard;
            td0 = std::chrono::steady_clock::now();
            WirehairV3Decoder* dec = nullptr;
            require_v3(wirehair_v3_decoder_init(&desc, &dopts, darena.ptr, darena.len, &dec),
                       "decoder_init", K);
            if (stage_prof) td_init = std::chrono::steady_clock::now();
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
            td_solve0 = std::chrono::steady_clock::now();
            dres = wirehair_v3_decoder_try_decode(dec);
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
            td1 = std::chrono::steady_clock::now();
        }
        require_v3(dres, "decoder_try_decode", K);
        const uint32_t used_extra = extra_idx - K;
        if (record && used_extra > max_extra_v3) {
            max_extra_v3 = used_extra;
        }

        if (record) {
            const double sec_try  = std::chrono::duration<double>(td1 - td_solve0).count();
            const double sec_full = std::chrono::duration<double>(td1 - td0).count();
            v3_try_dec.push_back((static_cast<double>(msg_bytes) / 1e9) / (sec_try > 1e-9 ? sec_try : 1e-9));
            v3_full_dec.push_back((static_cast<double>(msg_bytes) / 1e9) / sec_full);
            if (stage_prof) {
                v3_dec_init_ms.push_back(std::chrono::duration<double, std::milli>(td_init - td0).count());
                v3_dec_ingest_ms.push_back(std::chrono::duration<double, std::milli>(td_solve0 - td_init).count());
                v3_dec_solve_ms.push_back(sec_try * 1e3);
            }
        }

        if (std::memcmp(msg.ptr, out.ptr, out.len) != 0) {
            std::fprintf(stderr, "FATAL: V3 decode payload mismatch at K=%u it=%d!\n", K, it);
            std::abort();
        }
        ++dec_checks;
    }

    const uint64_t total_hot_allocs = g_hot_alloc_count.load(std::memory_order_seq_cst);
    if (total_hot_allocs != 0ULL) {
        std::fprintf(stderr, "FATAL: V3 hot-path heap allocation detected (%llu allocs) at K=%u S=%u %uT!\n",
                     static_cast<unsigned long long>(total_hot_allocs), K, S, n_threads);
        std::abort();
    }

    // Head-to-head vs BOTH Wirehair V2 AND Wirehair V1 (matched `n_rep_emit` and `rx_ids`, K <= 64,000!)
    double v2_enc_med = 0.0, v2_dec_med = 0.0;
    double v1_enc_med = 0.0, v1_dec_med = 0.0;
    if (with_v12 && n_threads == 1u && K <= 64000u) {
        const int inc_reps = (K >= 16384u || msg_bytes >= (32ULL << 20)) ? 5 : 11;
        AlignedBuf emit_sink(static_cast<size_t>(S));
        AlignedBuf inc_ref_last(static_cast<size_t>(S));

        // Wirehair V2
        {
            std::vector<double> v2_enc, v2_dec;
            v2_enc.reserve(static_cast<size_t>(inc_reps));
            v2_dec.reserve(static_cast<size_t>(inc_reps));
            uint8_t prof32[64];
            uint32_t prof_bytes = 0u;
            WirehairV2EncoderOptions v2opts{};
            v2opts.struct_bytes    = sizeof(v2opts);
            v2opts.options_version = 1u;
            v2opts.source_policy   = WirehairV2EncoderSource_BorrowedImmutable;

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
            {
                uint32_t b_ref = 0u;
                require_v2(wirehair_v2_encode(v2e_setup, K + n_rep_emit - 1u, inc_ref_last.ptr, S, &b_ref),
                           "encode(ref_last)", K);
                if (b_ref != S) std::abort();
            }
            wirehair_v2_free(v2e_setup);

            for (int it = -1; it < inc_reps; ++it) {
                std::memset(emit_sink.ptr, 0x77, S);
                auto t0 = std::chrono::steady_clock::now();
                WirehairV2Codec v2e = nullptr;
                require_v2(wirehair_v2_encoder_create_with_options(
                               msg.ptr, msg_bytes, S, &v2opts, prof32, sizeof(prof32), &prof_bytes, &v2e),
                           "encoder_create_with_options", K);
                uint32_t last_b_out = 0u;
                for (uint32_t r = 0; r < n_rep_emit; ++r) {
                    uint32_t b_out = 0u;
                    require_v2(wirehair_v2_encode(v2e, K + r, emit_sink.ptr, S, &b_out), "encode", K);
                    if (b_out != S) {
                        std::fprintf(stderr, "FATAL: V2 encode b_out=%u != S=%u at K=%u\n", b_out, S, K);
                        std::abort();
                    }
                    last_b_out = b_out;
                }
                wirehair_v2_free(v2e);
                auto t1 = std::chrono::steady_clock::now();
                if (last_b_out != S || std::memcmp(emit_sink.ptr, inc_ref_last.ptr, S) != 0) {
                    std::fprintf(stderr, "FATAL: V2 timed encode output mismatch at K=%u it=%d!\n", K, it);
                    std::abort();
                }
                if (it >= 0) {
                    v2_enc.push_back((static_cast<double>(msg_bytes) / 1e9) / std::chrono::duration<double>(t1 - t0).count());
                }

                std::memset(out.ptr, static_cast<int>(0x5Au ^ static_cast<uint32_t>(it + 1)), out.len);
                auto td0 = std::chrono::steady_clock::now();
                WirehairV2Codec v2d = nullptr;
                require_v2(wirehair_v2_decoder_create(prof32, prof_bytes, &v2d), "decoder_create", K);
                WirehairV2Result v2_dres = WirehairV2_NeedMore;
                for (uint32_t i = 0; i < rx_cap; ++i) {
                    v2_dres = wirehair_v2_decode(v2d, rx_ids[i], v2_rx.ptr + static_cast<size_t>(i) * S, S);
                    if (v2_dres == WirehairV2_Success) break;
                    if (v2_dres != WirehairV2_NeedMore) require_v2(v2_dres, "decode", K);
                }
                require_v2(v2_dres, "decode(converge)", K);
                uint64_t rbytes = 0ULL;
                require_v2(wirehair_v2_recover(v2d, out.ptr, msg_bytes, &rbytes), "recover", K);
                wirehair_v2_free(v2d);
                auto td1 = std::chrono::steady_clock::now();
                if (it >= 0) {
                    v2_dec.push_back((static_cast<double>(msg_bytes) / 1e9) / std::chrono::duration<double>(td1 - td0).count());
                }

                if (rbytes != msg_bytes || std::memcmp(msg.ptr, out.ptr, out.len) != 0) {
                    std::fprintf(stderr, "FATAL: V2 decode mismatch at K=%u it=%d!\n", K, it);
                    std::abort();
                }
            }
            v2_enc_med = median_of(v2_enc);
            v2_dec_med = median_of(v2_dec);
        }

        // Wirehair V1
        {
            std::vector<double> v1_enc, v1_dec;
            v1_enc.reserve(static_cast<size_t>(inc_reps));
            v1_dec.reserve(static_cast<size_t>(inc_reps));
            AlignedBuf v1_rx(static_cast<size_t>(rx_cap) * S);
            WirehairCodec v1e_setup = wirehair_encoder_create(nullptr, msg.ptr, msg_bytes, S);
            if (!v1e_setup) {
                std::fprintf(stderr, "FATAL: V1 encoder_create(setup) returned null at K=%u\n", K);
                std::abort();
            }
            for (uint32_t i = 0; i < rx_cap; ++i) {
                uint32_t b_out = 0u;
                require_v1(wirehair_encode(v1e_setup, rx_ids[i], v1_rx.ptr + static_cast<size_t>(i) * S, S, &b_out),
                           "encode(setup)", K);
                if (b_out != S) {
                    std::fprintf(stderr, "FATAL: V1 encode(setup) b_out=%u != S=%u at K=%u\n", b_out, S, K);
                    std::abort();
                }
            }
            {
                uint32_t b_ref = 0u;
                require_v1(wirehair_encode(v1e_setup, K + n_rep_emit - 1u, inc_ref_last.ptr, S, &b_ref),
                           "encode(ref_last)", K);
                if (b_ref != S) std::abort();
            }
            wirehair_free(v1e_setup);

            for (int it = -1; it < inc_reps; ++it) {
                std::memset(emit_sink.ptr, 0x88, S);
                auto t0 = std::chrono::steady_clock::now();
                WirehairCodec v1e = wirehair_encoder_create(nullptr, msg.ptr, msg_bytes, S);
                if (!v1e) std::abort();
                uint32_t last_b_out = 0u;
                for (uint32_t r = 0; r < n_rep_emit; ++r) {
                    uint32_t b_out = 0u;
                    require_v1(wirehair_encode(v1e, K + r, emit_sink.ptr, S, &b_out), "encode", K);
                    if (b_out != S) {
                        std::fprintf(stderr, "FATAL: V1 encode b_out=%u != S=%u at K=%u\n", b_out, S, K);
                        std::abort();
                    }
                    last_b_out = b_out;
                }
                wirehair_free(v1e);
                auto t1 = std::chrono::steady_clock::now();
                if (last_b_out != S || std::memcmp(emit_sink.ptr, inc_ref_last.ptr, S) != 0) {
                    std::fprintf(stderr, "FATAL: V1 timed encode output mismatch at K=%u it=%d!\n", K, it);
                    std::abort();
                }
                if (it >= 0) {
                    v1_enc.push_back((static_cast<double>(msg_bytes) / 1e9) / std::chrono::duration<double>(t1 - t0).count());
                }

                std::memset(out.ptr, static_cast<int>(0x3Cu ^ static_cast<uint32_t>(it + 1)), out.len);
                auto td0 = std::chrono::steady_clock::now();
                WirehairCodec v1d = wirehair_decoder_create(nullptr, msg_bytes, S);
                if (!v1d) std::abort();
                WirehairResult v1_dres = Wirehair_NeedMore;
                for (uint32_t i = 0; i < rx_cap; ++i) {
                    v1_dres = wirehair_decode(v1d, rx_ids[i], v1_rx.ptr + static_cast<size_t>(i) * S, S);
                    if (v1_dres == Wirehair_Success) break;
                    if (v1_dres != Wirehair_NeedMore) require_v1(v1_dres, "decode", K);
                }
                require_v1(v1_dres, "decode(converge)", K);
                require_v1(wirehair_recover(v1d, out.ptr, msg_bytes), "recover", K);
                wirehair_free(v1d);
                auto td1 = std::chrono::steady_clock::now();
                if (it >= 0) {
                    v1_dec.push_back((static_cast<double>(msg_bytes) / 1e9) / std::chrono::duration<double>(td1 - td0).count());
                }

                if (std::memcmp(msg.ptr, out.ptr, out.len) != 0) {
                    std::fprintf(stderr, "FATAL: V1 decode mismatch at K=%u it=%d!\n", K, it);
                    std::abort();
                }
            }
            v1_enc_med = median_of(v1_enc);
            v1_dec_med = median_of(v1_dec);
        }
    }

    CellResult res{};
    res.regime_name     = (ereq.regime == WirehairV3Regime_Pc16) ? "Pc16" : "Pc32";
    const char* iname   = wirehair_v3_active_isa_name(isa_ov);
    res.isa_name        = iname ? iname : "UNKNOWN";
    res.pin_name        = (n_threads <= 1u) ? "1T" : pin_policy_name(pool.policy);
    res.K               = K;
    res.S               = S;
    res.loss_pct        = loss_pct;
    res.threads         = n_threads;
    res.cold_enc_gbs    = median_of(v3_cold_enc);
    res.warm_enc_gbs    = median_of(v3_warm_enc);
    res.warm_prep_gbs   = median_of(v3_warm_prep);
    res.emit_batch_gbs  = median_of(v3_emit);
    res.try_dec_gbs     = median_of(v3_try_dec);
    res.full_dec_gbs    = median_of(v3_full_dec);
    res.v2_enc_gbs      = v2_enc_med;
    res.v2_dec_gbs      = v2_dec_med;
    res.v1_enc_gbs      = v1_enc_med;
    res.v1_dec_gbs      = v1_dec_med;
    if (stage_prof) {
        res.cold_init_ms  = median_of(v3_cold_init_ms);
        res.warm_prep_ms  = median_of(v3_warm_prep_ms);
        res.emit_rep_ms   = median_of(v3_emit_rep_ms);
        res.dec_init_ms   = median_of(v3_dec_init_ms);
        res.dec_ingest_ms = median_of(v3_dec_ingest_ms);
        res.dec_solve_ms  = median_of(v3_dec_solve_ms);
    }
    res.enc_arena_bytes = ereq.arena_bytes;
    res.dec_arena_bytes = dreq.arena_bytes;
    res.enc_ram_ratio   = static_cast<double>(msg_bytes + ereq.arena_bytes) / static_cast<double>(msg_bytes);
    res.dec_ram_ratio   = static_cast<double>(msg_bytes + dreq.arena_bytes) / static_cast<double>(msg_bytes);
    res.extra_pkts_v3   = max_extra_v3;
    res.hot_alloc       = total_hot_allocs;
    const uint32_t expected_checks = static_cast<uint32_t>(reps + 1);
    res.verified        = (cold_checks == expected_checks && warm_checks == expected_checks &&
                           batch_checks == expected_checks && dec_checks == expected_checks &&
                           total_hot_allocs == 0ULL && !v3_cold_enc.empty() && !v3_try_dec.empty());

    if (with_v12 && n_threads == 1u && K <= 60000u &&
        v1_enc_med > 0.0 && v1_dec_med > 0.0 && v2_enc_med > 0.0 && v2_dec_med > 0.0) {
        const double max_inc_enc = std::max(v1_enc_med, v2_enc_med);
        const double max_inc_dec = std::max(v1_dec_med, v2_dec_med);
        res.beats_incumbent =
            (res.warm_enc_gbs >= max_inc_enc) &&
            (res.cold_enc_gbs >= 0.90 * max_inc_enc) &&
            (res.try_dec_gbs  >= max_inc_dec) &&
            (res.full_dec_gbs >= max_inc_dec);
    }
    return res;
}

void print_csv_header() {
    std::printf(
        "regime,isa,K,S,loss_pct,threads,cold_enc_emit_gbs,warm_enc_emit_gbs,warm_prep_gbs,"
        "emit_batch_gbs,try_dec_gbs,full_dec_gbs,v2_enc_emit_gbs,v2_dec_gbs,"
        "v1_enc_emit_gbs,v1_dec_gbs,enc_arena_bytes,dec_arena_bytes,enc_ram_ratio,dec_ram_ratio,"
        "extra_pkts_v3,verified,hot_alloc\n"
    );
}

void print_csv_row(const CellResult& r) {
    // P2A-P2-25: 6-decimal precision + derived `verified` + `hot_alloc`!
    std::printf(
        "%s,%s,%u,%u,%u,%u,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%llu,%llu,%.6f,%.6f,%u,%u,%llu\n",
        r.regime_name, r.isa_name, r.K, r.S, r.loss_pct, r.threads,
        r.cold_enc_gbs, r.warm_enc_gbs, r.warm_prep_gbs, r.emit_batch_gbs,
        r.try_dec_gbs, r.full_dec_gbs,
        r.v2_enc_gbs, r.v2_dec_gbs, r.v1_enc_gbs, r.v1_dec_gbs,
        static_cast<unsigned long long>(r.enc_arena_bytes),
        static_cast<unsigned long long>(r.dec_arena_bytes),
        r.enc_ram_ratio, r.dec_ram_ratio,
        r.extra_pkts_v3,
        r.verified ? 1u : 0u,
        static_cast<unsigned long long>(r.hot_alloc)
    );
    std::fflush(stdout);
}

void print_table_row(const CellResult& r) {
    if (r.v2_enc_gbs > 0.0 || r.v1_enc_gbs > 0.0) {
        const double max_inc_enc = std::max(r.v1_enc_gbs, r.v2_enc_gbs);
        const double max_inc_dec = std::max(r.v1_dec_gbs, r.v2_dec_gbs);
        const char* verdict = (r.K <= 60000u) ? ((r.beats_incumbent && r.verified) ? "WIN " : "FAIL") : "INFO";
        std::printf(
            "%-4s | %6u | %2uT | %6.2f | %6.2f | %6.2f | %6.2f | %6.2f | %6.2f | %5.2f/%5.2f | %5.2f/%5.2f | %5.2fx/%5.2fx | %5.3fx/%5.3fx | %s\n",
            r.regime_name, r.K, r.threads,
            r.cold_enc_gbs, r.warm_enc_gbs, r.warm_prep_gbs, r.emit_batch_gbs,
            r.try_dec_gbs, r.full_dec_gbs,
            r.v2_enc_gbs, r.v2_dec_gbs,
            r.v1_enc_gbs, r.v1_dec_gbs,
            (max_inc_enc > 0.0 ? r.warm_enc_gbs / max_inc_enc : 0.0),
            (max_inc_dec > 0.0 ? r.try_dec_gbs  / max_inc_dec : 0.0),
            r.enc_ram_ratio, r.dec_ram_ratio,
            verdict
        );
    } else {
        std::printf(
            "%-4s | %6u | %2uT | %6.2f | %6.2f | %6.2f | %6.2f | %6.2f | %6.2f | %11s | %11s | %13s | %5.3fx/%5.3fx | %s\n",
            r.regime_name, r.K, r.threads,
            r.cold_enc_gbs, r.warm_enc_gbs, r.warm_prep_gbs, r.emit_batch_gbs,
            r.try_dec_gbs, r.full_dec_gbs,
            (r.K > 64000u ? "N/A (>64K)" : "---"),
            (r.K > 64000u ? "N/A (>64K)" : "---"),
            "---",
            r.enc_ram_ratio, r.dec_ram_ratio,
            r.verified ? "INFO" : "FAIL"
        );
    }
    std::fflush(stdout);
}

bool parse_u32_arg(const char* s, uint32_t lo, uint32_t hi, uint32_t* out) {
    if (!s || *s == '\0') return false;
    errno = 0;
    char* end = nullptr;
    const unsigned long v = std::strtoul(s, &end, 10);
    if (errno != 0 || end == s || *end != '\0') return false;
    if (v < static_cast<unsigned long>(lo) || v > static_cast<unsigned long>(hi)) return false;
    *out = static_cast<uint32_t>(v);
    return true;
}

bool parse_isa_arg(const char* s, WirehairV3IsaOverride* out) {
    if (!s) return false;
    if (std::strcmp(s, "auto") == 0)        { *out = WirehairV3Isa_Auto;        return true; }
    if (std::strcmp(s, "scalar") == 0)      { *out = WirehairV3Isa_Scalar;      return true; }
    if (std::strcmp(s, "ssse3") == 0)       { *out = WirehairV3Isa_SSSE3;       return true; }
    if (std::strcmp(s, "avx2") == 0)        { *out = WirehairV3Isa_AVX2;        return true; }
    if (std::strcmp(s, "avx2_gfni") == 0)   { *out = WirehairV3Isa_AVX2_GFNI;   return true; }
    if (std::strcmp(s, "avx512") == 0)      { *out = WirehairV3Isa_AVX512;      return true; }
    if (std::strcmp(s, "avx512_gfni") == 0) { *out = WirehairV3Isa_AVX512_GFNI; return true; }
    if (std::strcmp(s, "neon") == 0)        { *out = WirehairV3Isa_NEON;        return true; }
    if (std::strcmp(s, "neon_pmull") == 0)  { *out = WirehairV3Isa_NEON_PMULL;  return true; }
    return false;
}

const char* expected_isa_name(WirehairV3IsaOverride ov) noexcept {
    switch (ov) {
        case WirehairV3Isa_Scalar:      return "Scalar";
        case WirehairV3Isa_SSSE3:       return "SSSE3";
        case WirehairV3Isa_AVX2:        return "AVX2";
        case WirehairV3Isa_AVX2_GFNI:   return "AVX2_GFNI";
        case WirehairV3Isa_AVX512:      return "AVX512";
        case WirehairV3Isa_AVX512_GFNI: return "AVX512_GFNI";
        case WirehairV3Isa_NEON:        return "NEON";
        case WirehairV3Isa_NEON_PMULL:  return "NEON_PMULL";
        default:                        return nullptr;
    }
}

bool parse_pin_arg(const char* s, PinPolicy* out) {
    if (!s) return false;
    if (std::strcmp(s, "auto") == 0)  { *out = PinPolicy::Auto;           return true; }
    if (std::strcmp(s, "intra") == 0) { *out = PinPolicy::IntraCcdFirst;  return true; }
    if (std::strcmp(s, "xccd") == 0)  { *out = PinPolicy::CrossCcdStride; return true; }
    return false;
}

void print_stage_prof(const CellResult& r, const PersistentPool& pool) {
    std::printf(
        "  [stage-prof K=%u %uT pin=%s ccds=%u cpu0=%d extra=%u hot_alloc=%llu] "
        "enc_init=%.3fms warm_prep=%.3fms emit_rep=%.3fms | "
        "dec_init=%.3fms dec_ingest=%.3fms try_dec=%.3fms\n",
        r.K, r.threads, r.pin_name, pool.ccd_count,
        pool.assigned_cpus.empty() ? -1 : pool.assigned_cpus[0],
        r.extra_pkts_v3, static_cast<unsigned long long>(r.hot_alloc),
        r.cold_init_ms, r.warm_prep_ms, r.emit_rep_ms,
        r.dec_init_ms, r.dec_ingest_ms, r.dec_solve_ms
    );
    std::fflush(stdout);
}

}  // namespace

int main(int argc, char** argv) {
    const WirehairResult init_res = wirehair_init();
    if (init_res != Wirehair_Success) {
        std::fprintf(stderr, "FATAL: wirehair_init() failed with %d\n", static_cast<int>(init_res));
        return 1;
    }

    uint32_t threads        = 1u;
    uint32_t loss_pct       = 50u;
    uint32_t single_k       = 0u;
    uint32_t block_bytes    = 1408u;
    bool     csv_mode       = false;
    bool     header_only    = false;
    bool     with_v12       = true;
    bool     gate_mode      = false;
    bool     all_threads    = false;
    bool     stage_prof     = false;
    PinPolicy pin_mode      = PinPolicy::Auto;
    WirehairV3IsaOverride isa_ov = WirehairV3Isa_Auto;

    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], "--header") == 0) {
            header_only = true;
        } else if (std::strcmp(argv[i], "--csv") == 0) {
            csv_mode = true;
        } else if (std::strcmp(argv[i], "--gate") == 0) {
            gate_mode = true;
        } else if (std::strcmp(argv[i], "--stage-prof") == 0) {
            stage_prof = true;
        } else if (std::strcmp(argv[i], "--pin") == 0 && i + 1 < argc) {
            if (!parse_pin_arg(argv[++i], &pin_mode)) {
                std::fprintf(stderr, "Invalid --pin '%s' (expected auto|intra|xccd)\n", argv[i]);
                return 1;
            }
        } else if (std::strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
            const char* arg = argv[++i];
            if (std::strcmp(arg, "all") == 0) {
                all_threads = true;
            } else if (!parse_u32_arg(arg, 1u, 63u, &threads)) {
                // P2A-P2-24: enforce public API max worker range 1..63!
                std::fprintf(stderr, "Invalid --threads '%s' (expected 1..63 or 'all')\n", arg);
                return 1;
            }
        } else if (std::strcmp(argv[i], "--loss") == 0 && i + 1 < argc) {
            if (!parse_u32_arg(argv[++i], 0u, 99u, &loss_pct)) {
                std::fprintf(stderr, "Invalid --loss '%s' (expected 0..99)\n", argv[i]);
                return 1;
            }
        } else if (std::strcmp(argv[i], "--k") == 0 && i + 1 < argc) {
            if (!parse_u32_arg(argv[++i], WIREHAIR_V3_MIN_BLOCKS, WIREHAIR_V3_MAX_BLOCKS, &single_k)) {
                std::fprintf(stderr, "Invalid --k '%s' (expected %u..%u)\n",
                             argv[i], WIREHAIR_V3_MIN_BLOCKS, WIREHAIR_V3_MAX_BLOCKS);
                return 1;
            }
        } else if (std::strcmp(argv[i], "--s") == 0 && i + 1 < argc) {
            if (!parse_u32_arg(argv[++i], WIREHAIR_V3_MIN_BLOCK_BYTES, WIREHAIR_V3_MAX_BLOCK_BYTES, &block_bytes)) {
                std::fprintf(stderr, "Invalid --s '%s'\n", argv[i]);
                return 1;
            }
        } else if (std::strcmp(argv[i], "--isa") == 0 && i + 1 < argc) {
            if (!parse_isa_arg(argv[++i], &isa_ov)) {
                std::fprintf(stderr, "Invalid --isa '%s'\n", argv[i]);
                return 1;
            }
        } else if (std::strcmp(argv[i], "--with-v12") == 0 && i + 1 < argc) {
            uint32_t v = 1u;
            if (!parse_u32_arg(argv[++i], 0u, 1u, &v)) {
                std::fprintf(stderr, "Invalid --with-v12 '%s' (expected 0 or 1)\n", argv[i]);
                return 1;
            }
            with_v12 = (v != 0u);
        } else {
            std::fprintf(stderr,
                         "Usage: %s [--threads 1..63|all] [--loss 0..99] [--k K] [--s S] "
                         "[--isa auto|scalar|ssse3|avx2|avx2_gfni|avx512|avx512_gfni|neon|neon_pmull] "
                         "[--pin auto|intra|xccd] [--with-v12 0|1] [--stage-prof] [--csv] [--header] [--gate]\n",
                         argv[0]);
            return 1;
        }
    }

    // P2A-P2-23: reject incompatible --header --gate combination!
    if (header_only) {
        if (gate_mode) {
            std::fprintf(stderr, "FAIL (--gate): --header cannot be combined with --gate (0 cells checked)\n");
            return 1;
        }
        print_csv_header();
        return 0;
    }

    std::vector<uint32_t> thread_list;
    if (all_threads) {
        thread_list = {1u, 8u, 63u};
    } else {
        thread_list = {threads};
    }

    std::vector<uint32_t> k_list;
    if (single_k > 0u) {
        k_list.push_back(single_k);
    } else {
        k_list = {64u, 256u, 1024u, 4096u, 16384u, 60000u, 65536u, 262144u};
    }

    const char* active_isa = wirehair_v3_active_isa_name(isa_ov);
    if (!active_isa) {
        std::fprintf(stderr, "FATAL: requested ISA override %d is unavailable on this host\n", static_cast<int>(isa_ov));
        return 1;
    }
    // BUG-21: Fail closed when an explicit --isa <X> resolves to a fallback ISA name != <X>.
    if (isa_ov != WirehairV3Isa_Auto) {
        const char* expected = expected_isa_name(isa_ov);
        if (!expected || std::strcmp(active_isa, expected) != 0) {
            std::fprintf(stderr,
                         "FATAL: explicit --isa %s resolved to fallback '%s' (ISA unavailable on this host)\n",
                         expected ? expected : "?", active_isa);
            return 1;
        }
    }

    if (!csv_mode) {
        std::printf("=== Wirehair V3.0 Pure-Binary Pencil vs V2.0 vs V1.0 (ISA=%s, S=%u B, Loss=%u%%, Pin=%s, ExtraCap=32) ===\n",
                    active_isa, block_bytes, loss_pct, pin_policy_name(pin_mode));
        std::printf(
            "%-4s | %6s | %3s | %6s | %6s | %6s | %6s | %6s | %6s | %11s | %11s | %13s | %13s | %s\n",
            "Reg", "K", "Thr", "ColdE", "WarmE", "WPrep", "EmitB", "TryDec", "FulDec",
            "WH2 Enc/Dec", "WH1 Enc/Dec", "V3/Max(1,2)", "RAM Enc/Dec", "Gate"
        );
        std::printf(
            "-----+--------+-----+--------+--------+--------+--------+--------+--------+-------------+-------------+---------------+---------------+-----\n"
        );
    }

    uint32_t gate_failures = 0u;
    uint32_t gate_checked  = 0u;
    for (uint32_t t : thread_list) {
        std::unique_ptr<PersistentPool> pool;
        PinPolicy cur_policy = PinPolicy::Auto;

        for (uint32_t K : k_list) {
            const PinPolicy need_policy = effective_pin_policy(pin_mode, t, K);
            if (!pool || (t > 1u && cur_policy != need_policy)) {
                pool.reset();  // Restore caller affinity & join old workers BEFORE spawning new topology!
                pool.reset(new PersistentPool(t, need_policy));
                cur_policy = need_policy;
                WirehairV3Exec ex = pool->exec();
                if (ex.parallel_for != nullptr) {
                    ex.parallel_for(ex.exec_ctx, t, warmup_spin_worker, nullptr);
                } else {
                    warmup_spin_worker(nullptr, 0u);
                }
            }

            const CellResult r = bench_cell(*pool, K, block_bytes, loss_pct, t, isa_ov, with_v12, stage_prof);
            if (csv_mode) {
                print_csv_row(r);
            } else {
                print_table_row(r);
                if (stage_prof) {
                    print_stage_prof(r, *pool);
                }
            }
            if (with_v12 && t == 1u && K <= 60000u &&
                r.v1_enc_gbs > 0.0 && r.v1_dec_gbs > 0.0 && r.v2_enc_gbs > 0.0 && r.v2_dec_gbs > 0.0) {
                ++gate_checked;
                if (!r.beats_incumbent || !r.verified) {
                    ++gate_failures;
                }
            }
        }
    }

    if (!csv_mode && gate_checked > 0u) {
        std::printf("\n1T Incumbent Supremacy Summary (K <= 60,000 vs max(WH1, WH2)): %u/%u WIN (%u FAIL)\n",
                    gate_checked - gate_failures, gate_checked, gate_failures);
    }

    // P2A-P2-23: fail closed on --gate with 0 checked cells!
    if (gate_mode && gate_checked == 0u) {
        std::fprintf(stderr, "FAIL (--gate): 0 incumbent-gated 1T cells were evaluated (refusing empty pass)!\n");
        return 1;
    }
    if (gate_mode && gate_failures > 0u) {
        std::fprintf(stderr, "FAIL (--gate): %u/%u 1T cell(s) regressed below max(WH1, WH2)!\n",
                     gate_failures, gate_checked);
        return 1;
    }
    return 0;
}
