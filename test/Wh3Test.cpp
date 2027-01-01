// Wirehair V3.0 Pure-Binary 48-Row GF(2^64) Matrix-Pencil Verification & Adversarial Torture Suite.
//
// Strictly portable C++20 (zero raw __int128 dependency; -U__SIZEOF_INT128__ & 32-bit ILP32 clean),
// compiles warning-free under GCC 13.3, Clang 20.1.8, and MSVC with -Wall -Wextra -Werror.
//
// CLI:
//   test_wh3                  Run all 12 verification suites
//   test_wh3 --kernels-only   Run Suite [1/12] (7-ISA kernel differential + algebraic oracles)
//   test_wh3 --section <1..12> Run a single numbered suite
//   test_wh3 --fast           Run quick smoke subset (shorter 10K trial count for debug/TSan)

#include <wirehair/wirehair_v3.h>
#include <wirehair/wirehair.hpp>
#include "../codec/v3/wh3_internal.hpp"
#include "../codec/v3/wh3_kernels.hpp"

#include <algorithm>
#include <atomic>
#include <cerrno>
#include <climits>
#include <cmath>
#include <condition_variable>
#include <cstdint>
#include <cstdarg>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#if defined(__unix__) || defined(__APPLE__)
#include <sys/mman.h>
#include <unistd.h>
#define WH3_TEST_HAS_MPROTECT 1
#else
#define WH3_TEST_HAS_MPROTECT 0
#endif
#include <mutex>
#include <new>
#if defined(__unix__) || defined(__APPLE__)
#include <pthread.h>
#endif
#include <string>
#include <thread>
#include <vector>
#if defined(__aarch64__) && (defined(__linux__) || defined(__ANDROID__))
#include <sys/auxv.h>
#ifndef AT_HWCAP
#define AT_HWCAP 16UL
#endif
#elif defined(__aarch64__) && defined(__APPLE__)
#include <cerrno>
#include <sys/sysctl.h>
#endif

#if defined(__has_feature)
# if __has_feature(address_sanitizer) || __has_feature(thread_sanitizer)
#  define WH3_TEST_SANITIZED 1
# endif
#endif
#if defined(__SANITIZE_ADDRESS__) || defined(__SANITIZE_THREAD__)
# define WH3_TEST_SANITIZED 1
#endif

#define WH3_REQUIRE(expr)                                                                         \
    do {                                                                                          \
        if (!(expr)) {                                                                            \
            std::fprintf(stderr, "WH3_REQUIRE failed at %s:%d: %s\n", __FILE__, __LINE__, #expr); \
            std::abort();                                                                         \
        }                                                                                         \
    } while (0)

#ifndef WH3_TEST_SANITIZED
static std::atomic<uint64_t> g_hot_alloc_count{0};
static std::atomic<bool>     g_track_hot_alloc{false};
static std::atomic<uint64_t> g_hot_alloc_checks_run{0};

#if defined(__GNUC__) || defined(__clang__)
# define WH3_TEST_NOINLINE __attribute__((noinline))
#else
# define WH3_TEST_NOINLINE
#endif

#if defined(__GLIBC__)
extern "C" {
void* __libc_malloc(size_t);
void* __libc_calloc(size_t, size_t);
void* __libc_realloc(void*, size_t);
void* __libc_memalign(size_t, size_t);
void  __libc_free(void*);

void* malloc(size_t sz) noexcept {
    if (g_track_hot_alloc.load(std::memory_order_relaxed)) {
        g_hot_alloc_count.fetch_add(1ULL, std::memory_order_relaxed);
    }
    return __libc_malloc(sz);
}
void* calloc(size_t n, size_t sz) noexcept {
    if (g_track_hot_alloc.load(std::memory_order_relaxed)) {
        g_hot_alloc_count.fetch_add(1ULL, std::memory_order_relaxed);
    }
    return __libc_calloc(n, sz);
}
void* realloc(void* p, size_t sz) noexcept {
    if (g_track_hot_alloc.load(std::memory_order_relaxed)) {
        g_hot_alloc_count.fetch_add(1ULL, std::memory_order_relaxed);
    }
    return __libc_realloc(p, sz);
}
void free(void* p) noexcept {
    __libc_free(p);
}
int posix_memalign(void** memptr, size_t alignment, size_t size) noexcept {
    if (g_track_hot_alloc.load(std::memory_order_relaxed)) {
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
    if (g_track_hot_alloc.load(std::memory_order_relaxed)) {
        g_hot_alloc_count.fetch_add(1ULL, std::memory_order_relaxed);
    }
    return __libc_memalign(alignment, size);
}
}  // extern "C"
#else
WH3_TEST_NOINLINE void* operator new(std::size_t sz) {
    if (g_track_hot_alloc.load(std::memory_order_relaxed)) {
        g_hot_alloc_count.fetch_add(1ULL, std::memory_order_relaxed);
    }
    void* p = std::malloc(sz ? sz : 1u);
    if (!p) throw std::bad_alloc();
    return p;
}
WH3_TEST_NOINLINE void* operator new[](std::size_t sz) {
    if (g_track_hot_alloc.load(std::memory_order_relaxed)) {
        g_hot_alloc_count.fetch_add(1ULL, std::memory_order_relaxed);
    }
    void* p = std::malloc(sz ? sz : 1u);
    if (!p) throw std::bad_alloc();
    return p;
}
WH3_TEST_NOINLINE void operator delete(void* p) noexcept { std::free(p); }
WH3_TEST_NOINLINE void operator delete[](void* p) noexcept { std::free(p); }
WH3_TEST_NOINLINE void operator delete(void* p, std::size_t) noexcept { std::free(p); }
WH3_TEST_NOINLINE void operator delete[](void* p, std::size_t) noexcept { std::free(p); }
#endif
#endif

namespace {

// Portable 64x64 -> 128 multiply hi word (zero __int128 dependency for ILP32 & MSVC!)
inline uint64_t portable_umul128_hi(uint64_t a, uint64_t b) noexcept {
    const uint64_t a0 = static_cast<uint32_t>(a);
    const uint64_t a1 = a >> 32u;
    const uint64_t b0 = static_cast<uint32_t>(b);
    const uint64_t b1 = b >> 32u;
    const uint64_t p00 = a0 * b0;
    const uint64_t p01 = a0 * b1;
    const uint64_t p10 = a1 * b0;
    const uint64_t p11 = a1 * b1;
    const uint64_t mid = (p00 >> 32u) + static_cast<uint32_t>(p01) + static_cast<uint32_t>(p10);
    return p11 + (p01 >> 32u) + (p10 >> 32u) + (mid >> 32u);
}

inline uint64_t test_splitmix64(uint64_t& s) noexcept {
    uint64_t z = (s += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30u)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27u)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31u);
}

inline uint32_t next_bounded_u32(uint64_t& rng, uint32_t mod) noexcept {
    const uint64_t r = test_splitmix64(rng);
    return static_cast<uint32_t>(portable_umul128_hi(r, static_cast<uint64_t>(mod)));
}

inline uint64_t load_le64_t(const uint8_t* p) noexcept {
    uint64_t v = 0u;
    std::memcpy(&v, p, 8u);
    return v;
}

inline void store_le64_t(uint8_t* p, uint64_t v) noexcept {
    std::memcpy(p, &v, 8u);
}

struct AlignedBuf {
    void*    raw = nullptr;
    uint8_t* ptr = nullptr;
    size_t   len = 0;

    explicit AlignedBuf(size_t bytes) : len(bytes) {
        if (bytes > 0) {
#if defined(__ANDROID__) || defined(__APPLE__)
            // Works before Android API 28 and accepts arbitrary payload lengths.
            if (posix_memalign(&raw, 64u, bytes) != 0) raw = nullptr;
#else
            if (bytes <= SIZE_MAX - 64u) raw = std::malloc(bytes + 64u);
#endif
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
    uint32_t                 n_threads;
    std::vector<std::thread> workers;
    std::mutex               mu;
    std::condition_variable  cv_work;
    std::condition_variable  cv_done;
    uint64_t                 epoch         = 0ULL;
    bool                     stop          = false;
    uint32_t                 cur_tasks     = 0u;
    WirehairV3TaskFn         cur_fn        = nullptr;
    void*                    cur_ctx       = nullptr;
    std::atomic<uint32_t>    next_idx{0u};
    uint32_t                 done_workers  = 0u;

    explicit SimpleThreadPool(uint32_t n) : n_threads(n) {
        if (n_threads <= 1u) return;
        workers.reserve(n_threads - 1u);
        for (uint32_t w = 1u; w < n_threads; ++w) {
            workers.emplace_back([this]() {
                uint64_t seen = 0ULL;
                for (;;) {
                    WirehairV3TaskFn fn = nullptr;
                    void* tctx = nullptr;
                    uint32_t tc = 0u;
                    {
                        std::unique_lock<std::mutex> lk(mu);
                        cv_work.wait(lk, [&]() { return stop || epoch > seen; });
                        if (stop) return;
                        seen = epoch;
                        fn   = cur_fn;
                        tctx = cur_ctx;
                        tc   = cur_tasks;
                    }
                    if (fn != nullptr) {
                        for (;;) {
                            const uint32_t idx = next_idx.fetch_add(1u, std::memory_order_relaxed);
                            if (idx >= tc) break;
                            fn(tctx, idx);
                        }
                    }
                    {
                        std::lock_guard<std::mutex> lk(mu);
                        ++done_workers;
                        if (done_workers == workers.size()) cv_done.notify_one();
                    }
                }
            });
        }
    }

    ~SimpleThreadPool() {
        if (!workers.empty()) {
            {
                std::lock_guard<std::mutex> lk(mu);
                stop = true;
            }
            cv_work.notify_all();
            for (auto& th : workers) th.join();
        }
    }

    SimpleThreadPool(const SimpleThreadPool&) = delete;
    SimpleThreadPool& operator=(const SimpleThreadPool&) = delete;

    static void parallel_for_cb(void* ctx, uint32_t task_count, WirehairV3TaskFn fn, void* task_ctx) {
        auto* self = static_cast<SimpleThreadPool*>(ctx);
        if (self->n_threads <= 1u || task_count <= 1u) {
            for (uint32_t i = 0; i < task_count; ++i) fn(task_ctx, i);
            return;
        }
        {
            std::lock_guard<std::mutex> lk(self->mu);
            self->cur_tasks    = task_count;
            self->cur_fn       = fn;
            self->cur_ctx      = task_ctx;
            self->next_idx.store(0u, std::memory_order_relaxed);
            self->done_workers = 0u;
            ++self->epoch;
        }
        self->cv_work.notify_all();
        for (;;) {
            const uint32_t idx = self->next_idx.fetch_add(1u, std::memory_order_relaxed);
            if (idx >= task_count) break;
            fn(task_ctx, idx);
        }
        {
            std::unique_lock<std::mutex> lk(self->mu);
            self->cv_done.wait(lk, [&]() { return self->done_workers == self->workers.size(); });
        }
    }

    WirehairV3Exec make_exec() noexcept {
        WirehairV3Exec ex{};
        ex.parallel_for = parallel_for_cb;
        ex.exec_ctx     = this;
        ex.max_workers  = n_threads;

        return ex;
    }
};

void fill_pattern(uint8_t* buf, size_t len, uint64_t seed) {
    uint64_t s = seed ^ 0x9E3779B97F4A7C15ULL;
    size_t i = 0;
    for (; i + 8 <= len; i += 8) {
        const uint64_t z = test_splitmix64(s);
        std::memcpy(buf + i, &z, 8);
    }
    for (; i < len; ++i) {
        buf[i] = static_cast<uint8_t>((i * 73u + seed) & 0xFFu);
    }
}

// ============================================================================
// Suite [1/12]: All-ISA Kernel Differential & Algebraic Oracle Suite
// ============================================================================

inline uint64_t ref_gf64_xt(uint64_t a) noexcept {
    return (a << 1u) ^ ((a & (uint64_t{1u} << 63u)) ? 0x1BULL : 0ULL);
}

inline uint64_t ref_gf64_mul(uint64_t a, uint64_t b) noexcept {
    uint64_t acc = 0ULL;
    for (uint32_t bit = 0u; bit < 64u; ++bit) {
        if ((b >> bit) & 1ULL) acc ^= a;
        a = ref_gf64_xt(a);
    }
    return acc;
}

inline uint64_t ref_gf64_inv(uint64_t a) noexcept {
    if (a == 0ULL) return 0ULL;
    // a^(2^64 - 2) in GF(2^64)
    uint64_t sq = ref_gf64_mul(a, a);
    uint64_t res = 1ULL;
    for (uint32_t i = 0u; i < 63u; ++i) {
        res = ref_gf64_mul(res, sq);
        sq  = ref_gf64_mul(sq, sq);
    }
    return res;
}

inline uint8_t ref_gf2p8_affine_byte(uint8_t b, uint64_t mat) noexcept {
    uint8_t out = 0u;
    for (uint32_t r = 0u; r < 8u; ++r) {
        const uint8_t row = static_cast<uint8_t>((mat >> ((7u - r) * 8u)) & 0xFFu);
        uint8_t v = static_cast<uint8_t>(b & row);
        v ^= static_cast<uint8_t>(v >> 4u);
        v ^= static_cast<uint8_t>(v >> 2u);
        v ^= static_cast<uint8_t>(v >> 1u);
        out |= static_cast<uint8_t>((v & 1u) << r);
    }
    return out;
}

struct LiveIsaEntry {
    WirehairV3IsaOverride                ov;
    const wirehair::v3::Wh3KernelTable*  kt;
    const wirehair::v3::Wh3IsaTestHooks* th;
};

const char* expected_isa_override_name(WirehairV3IsaOverride ov) noexcept {
    switch (ov) {
        case WirehairV3Isa_Scalar:      return "Scalar";
        case WirehairV3Isa_SSSE3:       return "SSSE3";
        case WirehairV3Isa_AVX2:        return "AVX2";
        case WirehairV3Isa_AVX2_GFNI:   return "AVX2_GFNI";
        case WirehairV3Isa_AVX512:      return "AVX512";
        case WirehairV3Isa_AVX512_GFNI: return "AVX512_GFNI";
        case WirehairV3Isa_NEON:        return "NEON";
        case WirehairV3Isa_NEON_PMULL:  return "NEON_PMULL";
        case WirehairV3Isa_NEON_SHA3:   return "NEON_SHA3";
        case WirehairV3Isa_WASM_SIMD128: return "WASM_SIMD128";
        default:                        return nullptr;
    }
}

std::vector<LiveIsaEntry> collect_live_isa_pairs() {
    using namespace wirehair::v3;
    std::vector<LiveIsaEntry> out;
    const WirehairV3IsaOverride candidates[] = {
        WirehairV3Isa_Scalar,
        WirehairV3Isa_SSSE3,
        WirehairV3Isa_AVX2,
        WirehairV3Isa_AVX2_GFNI,
        WirehairV3Isa_AVX512,
        WirehairV3Isa_AVX512_GFNI,
        WirehairV3Isa_NEON,
        WirehairV3Isa_NEON_PMULL,
        WirehairV3Isa_NEON_SHA3,
        WirehairV3Isa_WASM_SIMD128,
    };
    for (WirehairV3IsaOverride ov : candidates) {
        const Wh3KernelTable*  kt = select_wh3_kernels(static_cast<uint32_t>(ov));
        const Wh3IsaTestHooks* th = select_wh3_test_hooks(static_cast<uint32_t>(ov));
        const char* pub_name      = wirehair_v3_active_isa_name(ov);
        if (!pub_name) {
            WH3_REQUIRE(!kt && !th && ov != WirehairV3Isa_Scalar);
            WirehairV3PlanOptions opts{};
            opts.isa_override = ov;
            WirehairV3PlanRequirements req{};
            WH3_REQUIRE(wirehair_v3_plan_requirements(0, 64, 0, &opts, &req) == WirehairV3_UnsupportedIsa);
            continue;
        }
        WH3_REQUIRE(kt != nullptr && kt->name != nullptr);
        WH3_REQUIRE(th != nullptr && th->name != nullptr);
        WH3_REQUIRE(pub_name != nullptr);
        WH3_REQUIRE(kt->isa_id == th->isa_id);
        WH3_REQUIRE(std::strcmp(kt->name, th->name) == 0);
        WH3_REQUIRE(std::strcmp(kt->name, pub_name) == 0);
        const char* exp_name = expected_isa_override_name(ov);
        if (ov == WirehairV3Isa_Scalar) {
            WH3_REQUIRE(std::strcmp(kt->name, "Scalar") == 0);
        } else if (kt->isa_id != static_cast<uint32_t>(WirehairV3Isa_Scalar)) {
            WH3_REQUIRE(kt->isa_id == static_cast<uint32_t>(ov));
            WH3_REQUIRE(exp_name != nullptr && std::strcmp(kt->name, exp_name) == 0);
        }
        bool seen = false;
        for (const auto& ex : out) {
            if (ex.kt == kt) {
                WH3_REQUIRE(ex.th == th);
                seen = true;
                break;
            }
        }
        if (!seen) {
            out.push_back(LiveIsaEntry{static_cast<WirehairV3IsaOverride>(kt->isa_id), kt, th});
        }
    }
    const Wh3KernelTable* auto_kt = select_wh3_kernels(0u);
    const char* auto_name = wirehair_v3_active_isa_name(WirehairV3Isa_Auto);
    WH3_REQUIRE(auto_kt != nullptr && auto_name != nullptr && std::strcmp(auto_kt->name, auto_name) == 0);
#if defined(__aarch64__) || defined(_M_ARM64)
    {
        const Wh3KernelTable* neon_kt  = select_wh3_kernels(static_cast<uint32_t>(WirehairV3Isa_NEON));
        const Wh3IsaTestHooks* neon_th = select_wh3_test_hooks(static_cast<uint32_t>(WirehairV3Isa_NEON));
#if defined(__linux__) || defined(__ANDROID__)
        const unsigned long hwcap = getauxval(16UL); // AT_HWCAP on Linux and Android
        if (!(hwcap & (1UL << 1u))) {
            WH3_REQUIRE(!neon_kt && !neon_th && out.size() == 1u && auto_kt == out.front().kt);
            return out;
        }
#endif
        WH3_REQUIRE(neon_kt != nullptr && neon_kt->isa_id == static_cast<uint32_t>(WirehairV3Isa_NEON));
        WH3_REQUIRE(std::strcmp(neon_kt->name, "NEON") == 0);
#ifndef WH3_TEST_COMPILED_NEON_PMULL
# define WH3_TEST_COMPILED_NEON_PMULL 1
#endif
#if defined(__linux__) || defined(__ANDROID__) || defined(__APPLE__)
        const bool compiled_pmull = (WH3_TEST_COMPILED_NEON_PMULL != 0);
#if defined(__linux__) || defined(__ANDROID__)
        const bool hw_pmull = (hwcap & (1UL << 4u)) != 0;
#if WH3_TEST_COMPILED_NEON_SHA3
        const bool hw_sha3 = (hwcap & (1UL << 17u)) != 0;
#endif
#else
        auto enabled = [](const char* key, const char* legacy = nullptr, bool if_missing = false) {
            int v = 0;
            size_t len = sizeof(v);
            if (sysctlbyname(key, &v, &len, nullptr, 0) == 0) {
                return len == sizeof(v) && v != 0;
            }
            if (errno != ENOENT) return false;
            if (legacy != nullptr) {
                v = 0; len = sizeof(v);
                if (sysctlbyname(legacy, &v, &len, nullptr, 0) == 0) {
                    return len == sizeof(v) && v != 0;
                }
                if (errno != ENOENT) return false;
            }
            return if_missing;
        };
        const bool hw_pmull = enabled("hw.optional.arm.FEAT_PMULL", "hw.optional.armv8_pmull", true);
#if WH3_TEST_COMPILED_NEON_SHA3
        const bool hw_sha3 = enabled("hw.optional.arm.FEAT_SHA3") || enabled("hw.optional.armv8_2_sha3");
#endif
#endif
        const Wh3KernelTable* pmull_kt  = select_wh3_kernels(static_cast<uint32_t>(WirehairV3Isa_NEON_PMULL));
        const Wh3IsaTestHooks* pmull_th = select_wh3_test_hooks(static_cast<uint32_t>(WirehairV3Isa_NEON_PMULL));
        if (compiled_pmull && hw_pmull) {
            WH3_REQUIRE(pmull_kt != nullptr && pmull_kt->isa_id == static_cast<uint32_t>(WirehairV3Isa_NEON_PMULL));
            WH3_REQUIRE(std::strcmp(pmull_kt->name, "NEON_PMULL") == 0);
            WH3_REQUIRE(pmull_kt != neon_kt && pmull_th != neon_th);
            WH3_REQUIRE(pmull_kt == get_wh3_kernels_neon_pmull());
            WH3_REQUIRE(pmull_th == get_wh3_test_hooks_neon_pmull());
#if WH3_TEST_COMPILED_NEON_SHA3
            if (hw_sha3) WH3_REQUIRE(auto_kt == get_wh3_kernels_neon_sha3());
            else
#endif
            WH3_REQUIRE(auto_kt == pmull_kt);
        } else {
            WH3_REQUIRE(!pmull_kt && !pmull_th);
            WH3_REQUIRE(auto_kt == neon_kt);
        }
#else
        (void)neon_th;
#endif
    }
#endif
    bool auto_in_out = false;
    for (const auto& e : out) if (e.kt == auto_kt) auto_in_out = true;
    WH3_REQUIRE(auto_in_out);
    WH3_REQUIRE(!out.empty());
    return out;
}

std::vector<const wirehair::v3::Wh3KernelTable*> collect_live_isa_tables() {
    auto pairs = collect_live_isa_pairs();
    std::vector<const wirehair::v3::Wh3KernelTable*> out;
    out.reserve(pairs.size());
    for (const auto& e : pairs) out.push_back(e.kt);
    return out;
}

std::vector<const wirehair::v3::Wh3IsaTestHooks*> collect_live_isa_test_hooks() {
    auto pairs = collect_live_isa_pairs();
    std::vector<const wirehair::v3::Wh3IsaTestHooks*> out;
    out.reserve(pairs.size());
    for (const auto& e : pairs) out.push_back(e.th);
    return out;
}

void verify_kernel_table_nonnull(const wirehair::v3::Wh3KernelTable* kt) {
    WH3_REQUIRE(kt != nullptr && kt->name != nullptr);
    WH3_REQUIRE(kt->xor_row != nullptr);
    WH3_REQUIRE(kt->xor_row_copy != nullptr);
    WH3_REQUIRE(kt->gf64_mul_64 != nullptr);
    WH3_REQUIRE(kt->gf64_xt_64 != nullptr);
    WH3_REQUIRE(kt->siphash24_batch != nullptr);
    WH3_REQUIRE(kt->siphash24_counter_batch != nullptr);
    WH3_REQUIRE(kt->sample_pc_support_retry0_u16 != nullptr);
    WH3_REQUIRE(kt->sample_pc_support_retry0_u32 != nullptr);
    WH3_REQUIRE(kt->symbolic_f_and_h_u16 != nullptr);
    WH3_REQUIRE(kt->symbolic_f_and_h_u32 != nullptr);
    WH3_REQUIRE(kt->m4ri_rref != nullptr);
    WH3_REQUIRE(kt->reverse_tag_prop_96_u16 != nullptr);
    WH3_REQUIRE(kt->reverse_tag_prop_96_u32 != nullptr);
    WH3_REQUIRE(kt->solve_strip_64_u16 != nullptr);
    WH3_REQUIRE(kt->solve_strip_64_u32 != nullptr);
    WH3_REQUIRE(kt->emit_sparse_64_u16 != nullptr);
    WH3_REQUIRE(kt->emit_sparse_64_u32 != nullptr);
}

void verify_test_hooks_nonnull(const wirehair::v3::Wh3IsaTestHooks* th) {
    WH3_REQUIRE(th != nullptr && th->name != nullptr);
    WH3_REQUIRE(th->xor_64 != nullptr);
    WH3_REQUIRE(th->or_reduce_64 != nullptr);
    WH3_REQUIRE(th->transpose_8x64 != nullptr);
    WH3_REQUIRE(th->panel_matvec_64 != nullptr);
    WH3_REQUIRE(th->panel_matvec_xor_64 != nullptr);
    WH3_REQUIRE(th->gf64_xt_xor_64 != nullptr);
    WH3_REQUIRE(th->gf64_xor_xt_64 != nullptr);
    WH3_REQUIRE(th->execute_pencil_64 != nullptr);
    WH3_REQUIRE(th->execute_pencil_64_panels != nullptr);
}

void test_all_isa_kernels_differential() {
    using namespace wirehair::v3;
    auto tables = collect_live_isa_tables();
    auto hooks  = collect_live_isa_test_hooks();
    WH3_REQUIRE(tables.size() == hooks.size());
    std::printf("[1/12] All-ISA Kernel Differential & Algebraic Oracles (%zu live ISA table(s):", tables.size());
    for (const auto* kt : tables) std::printf(" %s", kt->name);
    std::printf(")...\n");

    const Wh3KernelTable*  kref  = get_wh3_kernels_scalar();
    const Wh3IsaTestHooks* thref = get_wh3_test_hooks_scalar();
    verify_kernel_table_nonnull(kref);
    verify_test_hooks_nonnull(thref);
    for (const auto* kt : tables) verify_kernel_table_nonnull(kt);
    for (const auto* th : hooks)  verify_test_hooks_nonnull(th);
    // Out-of-range ISA override MUST fail closed returning nullptr!
    WH3_REQUIRE(select_wh3_kernels(99u) == nullptr);
    WH3_REQUIRE(select_wh3_test_hooks(99u) == nullptr);
    WH3_REQUIRE(wirehair_v3_active_isa_name(static_cast<WirehairV3IsaOverride>(99)) == nullptr);

    WH3_REQUIRE(wirehair::v3::wh3_ctz64(0u) == 64u);
    WH3_REQUIRE(wirehair::v3::wh3_bit_length64(0u) == 0u);
    for (unsigned bit = 0; bit < 64; ++bit) {
        const uint64_t x = uint64_t{1} << bit;
        WH3_REQUIRE(wirehair::v3::wh3_ctz64(x) == bit);
        WH3_REQUIRE(wirehair::v3::wh3_bit_length64(x) == bit + 1u);
    }

    // Check the small inverse table and the general polynomial inverse
    // separately against multiplication in every supported tail field.
    for (uint32_t bytes : {7u, 9u, 10u, 11u, 12u, 13u, 14u}) {
        WH3_REQUIRE(wh3_tail_inv({}, bytes).is_zero());
        for (uint64_t i = 1; i < 64; ++i) {
            const Wh3U128 a = (i < 16 ? Wh3U128::from_u64(i) :
                Wh3U128{i * 0x9e3779b97f4a7c15ULL, i * 0x94d049bb133111ebULL}) & wh3_tail_mask(bytes);
            const auto unit = wh3_tail_mul(a, wh3_tail_inv(a, bytes), bytes);
            WH3_REQUIRE(unit.lo == 1 && unit.hi == 0);
        }
    }

    // Dense four-packet W leaves accept unaligned inputs and padded outputs.
    {
        constexpr uint32_t k = 7u;
        constexpr size_t stride = 143u;
        AlignedBuf src(k * stride), ref(4u * stride), out(4u * stride);
        fill_pattern(src.ptr, src.len, 0xface1234u);
        const uint8_t* ptrs[k];
        uint64_t coeff[4u * k];
        for (uint32_t j = 0; j < k; ++j) ptrs[j] = src.ptr + j * stride + 3u;
        for (uint32_t j = 0; j < 4u * k; ++j) coeff[j] = (j + 1u) * 0x9e3779b97f4a7c15ULL;
        std::memset(ref.ptr, 0x55, ref.len);
        for (uint32_t i = 0; i < 4u; ++i)
            wh3_emit_direct_w_scalar(coeff + k * i, ptrs, k, 16u, ref.ptr + i * stride + 1u);
        for (const auto* kt : tables) {
            const auto four = select_wh3_four_emitter(kt->isa_id);
            if (kt->isa_id < WirehairV3Isa_AVX2) continue;
            WH3_REQUIRE(four != nullptr);
            std::memset(out.ptr, 0x55, out.len);
            four(coeff, ptrs, k, 16u, out.ptr + 1u, stride);
            WH3_REQUIRE(std::memcmp(out.ptr, ref.ptr, ref.len) == 0);
        }
    }

    // 1a. xor_row, xor_row_copy (arbitrary unaligned sizes + guard canaries), xor_64, or_reduce_64
    {
        const size_t lens[] = {0u, 1u, 3u, 7u, 8u, 15u, 16u, 17u, 31u, 32u, 33u, 63u, 64u, 65u, 127u, 128u, 129u, 1408u};
        for (size_t len : lens) {
            AlignedBuf a(len + 128u), b(len + 128u), d_ref(len + 128u), d_isa(len + 128u);
            std::memset(a.ptr, 0xA5, a.len);
            std::memset(b.ptr, 0xA5, b.len);
            fill_pattern(a.ptr + 64u, len, 0x1001ULL + len);
            fill_pattern(b.ptr + 64u, len, 0x2002ULL + len);

            std::memset(d_ref.ptr, 0x5A, d_ref.len);
            std::memcpy(d_ref.ptr + 64u, a.ptr + 64u, len);
            for (size_t i = 0; i < len; ++i) d_ref.ptr[64u + i] ^= b.ptr[64u + i];

            for (const auto* kt : tables) {
                // xor_row at unaligned offset +1..+7
                const size_t off = 64u + (len % 7u);
                AlignedBuf au(len + 128u), bu(len + 128u), du(len + 128u);
                std::memset(du.ptr, 0x5A, du.len);
                std::memcpy(au.ptr + off, a.ptr + 64u, len);
                std::memcpy(bu.ptr + off, b.ptr + 64u, len);
                std::memcpy(du.ptr + off, a.ptr + 64u, len);
                kt->xor_row(du.ptr + off, bu.ptr + off, len);
                WH3_REQUIRE(std::memcmp(du.ptr + off, d_ref.ptr + 64u, len) == 0);
                for (size_t g = 0; g < off; ++g) WH3_REQUIRE(du.ptr[g] == 0x5Au);
                for (size_t g = off + len; g < du.len; ++g) WH3_REQUIRE(du.ptr[g] == 0x5Au);

                // xor_row_copy
                std::memset(du.ptr, 0x3C, du.len);
                kt->xor_row_copy(du.ptr + off, au.ptr + off, bu.ptr + off, len);
                WH3_REQUIRE(std::memcmp(du.ptr + off, d_ref.ptr + 64u, len) == 0);
                for (size_t g = 0; g < off; ++g) WH3_REQUIRE(du.ptr[g] == 0x3Cu);
                for (size_t g = off + len; g < du.len; ++g) WH3_REQUIRE(du.ptr[g] == 0x3Cu);
            }
        }

        // xor_64 & exact bit-by-bit or_reduce_64 across all 512 bit positions!
        AlignedBuf x0(64u), x1(64u), x2(64u);
        for (const auto* th : hooks) {
            std::memset(x0.ptr, 0, 64u);
            WH3_REQUIRE(th->or_reduce_64(x0.ptr) == 0ULL);
            for (size_t byte_i = 0; byte_i < 64u; ++byte_i) {
                for (uint32_t bit = 0u; bit < 8u; ++bit) {
                    x0.ptr[byte_i] = static_cast<uint8_t>(1u << bit);
                    WH3_REQUIRE(th->or_reduce_64(x0.ptr) == 1ULL);
                    x0.ptr[byte_i] = 0u;
                }
            }
            fill_pattern(x1.ptr, 64u, 0x6401ULL);
            fill_pattern(x2.ptr, 64u, 0x6402ULL);
            AlignedBuf xr(64u);
            std::memcpy(xr.ptr, x1.ptr, 64u);
            thref->xor_64(xr.ptr, x2.ptr);
            std::memcpy(x0.ptr, x1.ptr, 64u);
            th->xor_64(x0.ptr, x2.ptr);
            WH3_REQUIRE(std::memcmp(x0.ptr, xr.ptr, 64u) == 0);
        }
    }

    // 1b. transpose_8x64: exact bit-by-bit oracle + involution T(T(X)) == X across all ISAs
    {
        AlignedBuf orig(512u), ref_t(512u), work(512u);
        fill_pattern(orig.ptr, 512u, 0x8864ULL);
        std::memset(ref_t.ptr, 0, 512u);
        for (size_t row = 0; row < 8u; ++row) {
            for (size_t col = 0; col < 64u; ++col) {
                const uint8_t b = orig.ptr[row * 64u + col];
                for (uint32_t bit = 0u; bit < 8u; ++bit) {
                    if ((b >> bit) & 1u) {
                        ref_t.ptr[bit * 64u + col] |= static_cast<uint8_t>(1u << row);
                    }
                }
            }
        }
        for (const auto* th : hooks) {
            std::memcpy(work.ptr, orig.ptr, 512u);
            th->transpose_8x64(work.ptr);
            WH3_REQUIRE(std::memcmp(work.ptr, ref_t.ptr, 512u) == 0);
            th->transpose_8x64(work.ptr);
            WH3_REQUIRE(std::memcmp(work.ptr, orig.ptr, 512u) == 0);
        }
    }

    // 1c. panel_matvec_64 & panel_matvec_xor_64 across odd/even & 2x-tiled block shapes vs bit-by-bit oracle
    {
        const struct { uint32_t ob; uint32_t ib; } dims[] = {
            {1u, 0u}, {2u, 0u}, {4u, 0u},
            {1u, 1u}, {1u, 5u}, {2u, 3u}, {2u, 7u}, {2u, 8u}, {2u, 9u},
            {3u, 4u}, {5u, 7u}, {6u, 6u}, {12u, 11u}
        };
        uint64_t rng = 0x50A4E1ULL;
        for (const auto& dm : dims) {
            AlignedBuf src(static_cast<size_t>(dm.ib) * 512u);
            AlignedBuf dst_init(static_cast<size_t>(dm.ob) * 512u);
            AlignedBuf dst_ref0(static_cast<size_t>(dm.ob) * 512u);
            AlignedBuf dst_ref1(static_cast<size_t>(dm.ob) * 512u);
            AlignedBuf dst_isa(static_cast<size_t>(dm.ob) * 512u);
            fill_pattern(src.ptr, src.len, 0x3300ULL + dm.ob * 31u + dm.ib);
            fill_pattern(dst_init.ptr, dst_init.len, 0x4400ULL + dm.ob * 17u + dm.ib);

            std::vector<uint64_t> mats(static_cast<size_t>(dm.ob) * dm.ib);
            for (size_t i = 0; i < mats.size(); ++i) {
                mats[i] = (i % 5u == 0u) ? 0ULL : test_splitmix64(rng);
            }

            // Independent bit-by-bit GF(2) oracle
            std::memset(dst_ref0.ptr, 0, dst_ref0.len);
            std::memcpy(dst_ref1.ptr, dst_init.ptr, dst_ref1.len);
            for (uint32_t bi = 0u; bi < dm.ob; ++bi) {
                for (uint32_t bj = 0u; bj < dm.ib; ++bj) {
                    const uint64_t mat = mats[static_cast<size_t>(bi) * dm.ib + bj];
                    for (size_t c = 0; c < 512u; ++c) {
                        const uint8_t v = ref_gf2p8_affine_byte(src.ptr[static_cast<size_t>(bj) * 512u + c], mat);
                        dst_ref0.ptr[static_cast<size_t>(bi) * 512u + c] ^= v;
                        dst_ref1.ptr[static_cast<size_t>(bi) * 512u + c] ^= v;
                    }
                }
            }

            for (const auto* th : hooks) {
                std::memset(dst_isa.ptr, 0xEE, dst_isa.len);
                th->panel_matvec_64(dst_isa.ptr, src.ptr, mats.data(), dm.ob, dm.ib);
                WH3_REQUIRE(std::memcmp(dst_isa.ptr, dst_ref0.ptr, dst_ref0.len) == 0);

                std::memcpy(dst_isa.ptr, dst_init.ptr, dst_init.len);
                th->panel_matvec_xor_64(dst_isa.ptr, src.ptr, mats.data(), dm.ob, dm.ib);
                WH3_REQUIRE(std::memcmp(dst_isa.ptr, dst_ref1.ptr, dst_ref1.len) == 0);
            }
        }
    }

    // 1d. GF(2^64) (0x1B) primitives: gf64_mul_64, gf64_xt_64, gf64_xt_xor_64, gf64_xor_xt_64 + in-place aliasing!
    {
        const uint64_t scalars[] = {
            0ULL, 1ULL, 2ULL, 3ULL, 0x1BULL, 0x8000000000000000ULL,
            0xFFFFFFFFFFFFFFFFULL, 0x0123456789ABCDEFULL, 0xFEDCBA9876543210ULL,
            0x8000000000000001ULL, 0x5555555555555555ULL, 0xAAAAAAAAAAAAAAAAULL
        };
        AlignedBuf a(64u), b(64u), r_ref(64u), r_isa(64u);
        fill_pattern(a.ptr, 64u, 0x646401ULL);
        fill_pattern(b.ptr, 64u, 0x646402ULL);
        // Force MSB-set & MSB-clear corner words into lanes 0..3
        store_le64_t(a.ptr + 0u,  0ULL);
        store_le64_t(a.ptr + 8u,  1ULL);
        store_le64_t(a.ptr + 16u, 0x8000000000000000ULL);
        store_le64_t(a.ptr + 24u, 0xFFFFFFFFFFFFFFFFULL);

        for (uint64_t sc : scalars) {
            for (size_t i = 0; i < 64u; i += 8u) {
                store_le64_t(r_ref.ptr + i, ref_gf64_mul(load_le64_t(a.ptr + i), sc));
            }
            for (const auto* kt : tables) {
                std::memset(r_isa.ptr, 0xAA, 64u);
                kt->gf64_mul_64(r_isa.ptr, a.ptr, sc);
                WH3_REQUIRE(std::memcmp(r_isa.ptr, r_ref.ptr, 64u) == 0);
                // In-place dst == src
                std::memcpy(r_isa.ptr, a.ptr, 64u);
                kt->gf64_mul_64(r_isa.ptr, r_isa.ptr, sc);
                WH3_REQUIRE(std::memcmp(r_isa.ptr, r_ref.ptr, 64u) == 0);
            }
        }
        // Check multiplicative inverse identity a * a^-1 == 1 across non-zero lanes
        for (uint64_t sc : scalars) {
            if (sc == 0ULL) continue;
            const uint64_t inv = ref_gf64_inv(sc);
            WH3_REQUIRE(ref_gf64_mul(sc, inv) == 1ULL);
            for (const auto* kt : tables) {
                kt->gf64_mul_64(r_isa.ptr, a.ptr, sc);
                kt->gf64_mul_64(r_isa.ptr, r_isa.ptr, inv);
                WH3_REQUIRE(std::memcmp(r_isa.ptr, a.ptr, 64u) == 0);
            }
        }
        // gf64_xt_64, gf64_xt_xor_64, gf64_xor_xt_64
        AlignedBuf xt_ref(64u), xtx_ref(64u), xxt_ref(64u);
        for (size_t i = 0; i < 64u; i += 8u) {
            const uint64_t va = load_le64_t(a.ptr + i);
            const uint64_t vb = load_le64_t(b.ptr + i);
            store_le64_t(xt_ref.ptr  + i, ref_gf64_xt(va));
            store_le64_t(xtx_ref.ptr + i, ref_gf64_xt(va) ^ vb);
            store_le64_t(xxt_ref.ptr + i, va ^ ref_gf64_xt(vb));
        }
        for (size_t ti = 0u; ti < tables.size(); ++ti) {
            const auto* kt = tables[ti];
            const auto* th = hooks[ti];
            kt->gf64_xt_64(r_isa.ptr, a.ptr);
            WH3_REQUIRE(std::memcmp(r_isa.ptr, xt_ref.ptr, 64u) == 0);
            std::memcpy(r_isa.ptr, a.ptr, 64u);
            kt->gf64_xt_64(r_isa.ptr, r_isa.ptr);
            WH3_REQUIRE(std::memcmp(r_isa.ptr, xt_ref.ptr, 64u) == 0);

            std::memcpy(r_isa.ptr, a.ptr, 64u);
            th->gf64_xt_xor_64(r_isa.ptr, b.ptr);
            WH3_REQUIRE(std::memcmp(r_isa.ptr, xtx_ref.ptr, 64u) == 0);

            std::memcpy(r_isa.ptr, a.ptr, 64u);
            th->gf64_xor_xt_64(r_isa.ptr, b.ptr);
            WH3_REQUIRE(std::memcmp(r_isa.ptr, xxt_ref.ptr, 64u) == 0);
        }
    }

    // 1e. siphash24_batch & siphash24_counter_batch across odd/SIMD tail counts
    {
        const uint64_t k0 = 0x0706050403020100ULL;
        const uint64_t k1 = 0x0F0E0D0C0B0A0908ULL;
        const size_t counts[] = {0u, 1u, 2u, 3u, 4u, 7u, 8u, 9u, 15u, 16u, 17u, 33u, 65u};
        for (size_t cnt : counts) {
            std::vector<uint64_t> msgs(cnt), ref_b(cnt), cur_b(cnt), ref_c(cnt), cur_c(cnt);
            uint64_t rng = 0x51A0ULL + cnt;
            for (size_t i = 0; i < cnt; ++i) msgs[i] = test_splitmix64(rng);
            kref->siphash24_batch(k0, k1, msgs.data(), ref_b.data(), cnt);
            kref->siphash24_counter_batch(k0, k1, 0x100000001ULL, ref_c.data(), cnt);
            // Cross-check counter_batch against batch with explicit counter array
            std::vector<uint64_t> ctr_msgs(cnt), ctr_chk(cnt);
            for (size_t i = 0; i < cnt; ++i) ctr_msgs[i] = 0x100000001ULL + i;
            kref->siphash24_batch(k0, k1, ctr_msgs.data(), ctr_chk.data(), cnt);
            if (cnt > 0u) WH3_REQUIRE(std::memcmp(ref_c.data(), ctr_chk.data(), cnt * sizeof(uint64_t)) == 0);

            for (const auto* kt : tables) {
                std::fill(cur_b.begin(), cur_b.end(), 0xDEADULL);
                std::fill(cur_c.begin(), cur_c.end(), 0xBEEFULL);
                kt->siphash24_batch(k0, k1, msgs.data(), cur_b.data(), cnt);
                kt->siphash24_counter_batch(k0, k1, 0x100000001ULL, cur_c.data(), cnt);
                if (cnt > 0u) {
                    WH3_REQUIRE(std::memcmp(cur_b.data(), ref_b.data(), cnt * sizeof(uint64_t)) == 0);
                    WH3_REQUIRE(std::memcmp(cur_c.data(), ref_c.data(), cnt * sizeof(uint64_t)) == 0);
                }
            }
        }
    }

    // 1f. sample_pc_support_retry0_u16 & _u32 (deg-5 draw_w=24, deg-6 draw_w=20, B-lo 2a+4p, d0_p=5,
    //     plus BUG-22 id_base=UINT32_MAX modulo-2^32 wrap parity across ALL live ISAs!)
    {
        const Wh3SupportRule rules[4] = {
            // Deg-6 rule (small/mid K)
            {1000u, 80u, 20u, 6u, 15u, 19u, 2u, 3u, 3u, 2u, 6u, 0u},
            // Deg-6 B-lo rule (2a + 4p, BUG-07 / BUG-32)
            {420u, 68u, 20u, 6u, 16u, 22u, 2u, 4u, 3u, 3u, 6u, 0u},
            // Deg-6 max d0_p=5 edge rule (BUG-32 th_p[6] bound!)
            {100u, 20u, 20u, 6u, 16u, 22u, 1u, 5u, 2u, 4u, 6u, 0u},
            // Deg-5 rule (large K, 262K range incl. K=258364 boundary a=284396!)
            {284396u, 2048u, 24u, 5u, 15u, 19u, 2u, 3u, 3u, 2u, 5u, 0u},
        };
        constexpr size_t kN = 137u;
        std::vector<uint32_t> pids(kN);
        for (size_t i = 0; i < kN; ++i) pids[i] = (i % 3u == 0u) ? (0xFFFFFF00u + static_cast<uint32_t>(i)) : static_cast<uint32_t>(i * 19u + 7u);

        for (const Wh3SupportRule& rule : rules) {
            for (bool use_pids : {false, true}) {
                const uint32_t* pid_arg = use_pids ? pids.data() : nullptr;
                // Test both normal id_base and BUG-22 wraparound id_base = 0xFFFFFFFDu (crosses UINT32_MAX -> 0..!)
                const uint32_t bases[2] = {100u, 0xFFFFFFFDu};
                const size_t   cnts[2]  = {kN,   16u};
                for (int bi = 0; bi < (use_pids ? 1 : 2); ++bi) {
                    const uint32_t id_base = bases[bi];
                    const size_t   cur_n   = cnts[bi];
                    if (rule.a + rule.p <= 65534u) {
                        std::vector<uint16_t> s_ref(cur_n * rule.max_supp_deg, 0xBEEFu), s_cur(cur_n * rule.max_supp_deg, 0xCAFEu);
                        std::vector<uint32_t> r_ref(cur_n, 0u), r_cur(cur_n, 0u);
                        size_t rc_ref = 0u, rc_cur = 0u;
                        kref->sample_pc_support_retry0_u16(0x1122ULL, 0x3344ULL, &rule, pid_arg, id_base, cur_n, s_ref.data(), r_ref.data(), &rc_ref);
                        for (const auto* kt : tables) {
                            std::fill(s_cur.begin(), s_cur.end(), uint16_t(0xCAFEu));
                            std::fill(r_cur.begin(), r_cur.end(), 0u);
                            rc_cur = 9999u;
                            kt->sample_pc_support_retry0_u16(0x1122ULL, 0x3344ULL, &rule, pid_arg, id_base, cur_n, s_cur.data(), r_cur.data(), &rc_cur);
                            WH3_REQUIRE(rc_cur == rc_ref);
                            if (rc_ref > 0u) WH3_REQUIRE(std::memcmp(r_cur.data(), r_ref.data(), rc_ref * sizeof(uint32_t)) == 0);
                            std::vector<uint8_t> is_rej(cur_n, 0u);
                            for (size_t j = 0; j < rc_ref; ++j) is_rej[r_ref[j]] = 1u;
                            for (size_t i = 0; i < cur_n; ++i) {
                                if (!is_rej[i]) {
                                    WH3_REQUIRE(std::memcmp(s_cur.data() + i * rule.max_supp_deg,
                                                            s_ref.data() + i * rule.max_supp_deg,
                                                            rule.max_supp_deg * sizeof(uint16_t)) == 0);
                                }
                            }
                        }
                    }
                    {
                        std::vector<uint32_t> s_ref(cur_n * rule.max_supp_deg, 0xDEADBEEFu), s_cur(cur_n * rule.max_supp_deg, 0xCAFEBABEu);
                        std::vector<uint32_t> r_ref(cur_n, 0u), r_cur(cur_n, 0u);
                        size_t rc_ref = 0u, rc_cur = 0u;
                        kref->sample_pc_support_retry0_u32(0x5566ULL, 0x7788ULL, &rule, pid_arg, id_base, cur_n, s_ref.data(), r_ref.data(), &rc_ref);
                        for (const auto* kt : tables) {
                            std::fill(s_cur.begin(), s_cur.end(), 0xCAFEBABEu);
                            std::fill(r_cur.begin(), r_cur.end(), 0u);
                            rc_cur = 9999u;
                            kt->sample_pc_support_retry0_u32(0x5566ULL, 0x7788ULL, &rule, pid_arg, id_base, cur_n, s_cur.data(), r_cur.data(), &rc_cur);
                            WH3_REQUIRE(rc_cur == rc_ref);
                            if (rc_ref > 0u) WH3_REQUIRE(std::memcmp(r_cur.data(), r_ref.data(), rc_ref * sizeof(uint32_t)) == 0);
                            std::vector<uint8_t> is_rej(cur_n, 0u);
                            for (size_t j = 0; j < rc_ref; ++j) is_rej[r_ref[j]] = 1u;
                            for (size_t i = 0; i < cur_n; ++i) {
                                if (!is_rej[i]) {
                                    WH3_REQUIRE(std::memcmp(s_cur.data() + i * rule.max_supp_deg,
                                                            s_ref.data() + i * rule.max_supp_deg,
                                                            rule.max_supp_deg * sizeof(uint32_t)) == 0);
                                }
                            }
                        }
                    }
                }
            }
        }
        // Explicit BUG-22 witness: id_base = UINT32_MAX, count = 4 across ALL live ISAs!
        {
            const Wh3SupportRule& r0 = rules[0];
            std::vector<uint16_t> s16_ref(4u * r0.max_supp_deg, 0u), s16_cur(4u * r0.max_supp_deg, 0u);
            std::vector<uint32_t> r16_ref(4u, 0u), r16_cur(4u, 0u);
            size_t rc16_ref = 0u, rc16_cur = 0u;
            kref->sample_pc_support_retry0_u16(0x9988ULL, 0x7766ULL, &r0, nullptr, 0xFFFFFFFFu, 4u, s16_ref.data(), r16_ref.data(), &rc16_ref);
            for (const auto* kt : tables) {
                std::fill(s16_cur.begin(), s16_cur.end(), uint16_t(0xDEADu));
                kt->sample_pc_support_retry0_u16(0x9988ULL, 0x7766ULL, &r0, nullptr, 0xFFFFFFFFu, 4u, s16_cur.data(), r16_cur.data(), &rc16_cur);
                WH3_REQUIRE(rc16_cur == rc16_ref);
                if (rc16_ref > 0u) WH3_REQUIRE(std::memcmp(r16_cur.data(), r16_ref.data(), rc16_ref * sizeof(uint32_t)) == 0);
                for (size_t i = 0u; i < 4u; ++i) {
                    bool rej = false;
                    for (size_t j = 0u; j < rc16_ref; ++j) if (r16_ref[j] == i) rej = true;
                    if (!rej) WH3_REQUIRE(std::memcmp(s16_cur.data() + i * r0.max_supp_deg, s16_ref.data() + i * r0.max_supp_deg, r0.max_supp_deg * sizeof(uint16_t)) == 0);
                }
            }
            const Wh3SupportRule& r3 = rules[3];
            std::vector<uint32_t> s32_ref(4u * r3.max_supp_deg, 0u), s32_cur(4u * r3.max_supp_deg, 0u);
            std::vector<uint32_t> r32_ref(4u, 0u), r32_cur(4u, 0u);
            size_t rc32_ref = 0u, rc32_cur = 0u;
            kref->sample_pc_support_retry0_u32(0x9988ULL, 0x7766ULL, &r3, nullptr, 0xFFFFFFFFu, 4u, s32_ref.data(), r32_ref.data(), &rc32_ref);
            for (const auto* kt : tables) {
                std::fill(s32_cur.begin(), s32_cur.end(), 0xDEADBEEFu);
                kt->sample_pc_support_retry0_u32(0x9988ULL, 0x7766ULL, &r3, nullptr, 0xFFFFFFFFu, 4u, s32_cur.data(), r32_cur.data(), &rc32_cur);
                WH3_REQUIRE(rc32_cur == rc32_ref);
                if (rc32_ref > 0u) WH3_REQUIRE(std::memcmp(r32_cur.data(), r32_ref.data(), rc32_ref * sizeof(uint32_t)) == 0);
                for (size_t i = 0u; i < 4u; ++i) {
                    bool rej = false;
                    for (size_t j = 0u; j < rc32_ref; ++j) if (r32_ref[j] == i) rej = true;
                    if (!rej) WH3_REQUIRE(std::memcmp(s32_cur.data() + i * r3.max_supp_deg, s32_ref.data() + i * r3.max_supp_deg, r3.max_supp_deg * sizeof(uint32_t)) == 0);
                }
            }
        }
        // P2A-P1-03: Invalid Wh3SupportRule bounds MUST reject all count items cleanly (zero unsigned underflow!)
        {
            Wh3SupportRule bad_rules[5]{};
            for (auto& br : bad_rules) br = rules[0];
            bad_rules[0].d0_p = static_cast<uint8_t>(bad_rules[0].p + 1u);
            bad_rules[1].d0_a = static_cast<uint8_t>(bad_rules[1].a + 1u);
            bad_rules[2].d0_a = 4u; bad_rules[2].d0_p = 4u;
            bad_rules[3].draw_w = 0u;
            bad_rules[4].draw_w = 25u;
            constexpr size_t cnt = 11u;
            for (const auto& br : bad_rules) {
                for (const auto* kt : tables) {
                    std::vector<uint16_t> s16(cnt * 6u, 0xAAAAu);
                    std::vector<uint32_t> s32(cnt * 6u, 0xAAAAAAAAu);
                    std::vector<uint32_t> rej(cnt, 0xFFFFFFFFu);
                    size_t rc = 0u;
                    kt->sample_pc_support_retry0_u16(0x11ULL, 0x22ULL, &br, nullptr, 100u, cnt, s16.data(), rej.data(), &rc);
                    WH3_REQUIRE(rc == cnt);
                    for (size_t i = 0u; i < cnt; ++i) WH3_REQUIRE(rej[i] == static_cast<uint32_t>(i));

                    std::fill(rej.begin(), rej.end(), 0xFFFFFFFFu);
                    rc = 0u;
                    kt->sample_pc_support_retry0_u32(0x11ULL, 0x22ULL, &br, nullptr, 100u, cnt, s32.data(), rej.data(), &rc);
                    WH3_REQUIRE(rc == cnt);
                    for (size_t i = 0u; i < cnt; ++i) WH3_REQUIRE(rej[i] == static_cast<uint32_t>(i));
                }
            }
        }
    }

    // 1g. m4ri_rref differential + fail-closed edge checks + P2A-P2-20 stale is_piv + F192 boundaries + independent oracle!
    {
        for (const auto* kt : tables) {
            uint64_t dummy[8] = {};
            uint8_t ip[8] = {0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF};
            uint16_t pc[8] = {};
            // P2A-P2-20: m4ri_rref MUST clear stale is_piv[0..u) even on q == 0!
            WH3_REQUIRE(kt->m4ri_rref(dummy, dummy, 16u, ip, pc, 0u, 8u, 1u) == 0u);
            for (uint8_t v : ip) WH3_REQUIRE(v == 0u);
            WH3_REQUIRE(kt->m4ri_rref(dummy, dummy, 16u, ip, pc, 8u, 0u, 1u) == 0u);
            WH3_REQUIRE(kt->m4ri_rref(dummy, dummy, 1u,  ip, pc, 8u, 8u, 1u) == 0u);
            WH3_REQUIRE(kt->m4ri_rref(dummy, nullptr, 16u, ip, pc, 8u, 8u, 1u) == 0u);
        }
        auto indep_rref_oracle = [](std::vector<uint64_t>& H, uint32_t q, uint32_t u, uint32_t rw,
                                    std::vector<uint8_t>& ip_out, std::vector<uint16_t>& pc_out) -> uint32_t {
            ip_out.assign(u, 0u);
            pc_out.assign(q, 0u);
            uint32_t r = 0u;
            for (uint32_t c = 0u; c < u && r < q; ++c) {
                uint32_t piv = q;
                for (uint32_t i = r; i < q; ++i) {
                    if ((H[static_cast<size_t>(i) * rw + (c >> 6u)] >> (c & 63u)) & 1ULL) { piv = i; break; }
                }
                if (piv == q) continue;
                if (piv != r) {
                    for (uint32_t w = 0u; w < rw; ++w) {
                        std::swap(H[static_cast<size_t>(r) * rw + w], H[static_cast<size_t>(piv) * rw + w]);
                    }
                }
                for (uint32_t i = 0u; i < q; ++i) {
                    if (i != r && ((H[static_cast<size_t>(i) * rw + (c >> 6u)] >> (c & 63u)) & 1ULL)) {
                        for (uint32_t w = 0u; w < rw; ++w) {
                            H[static_cast<size_t>(i) * rw + w] ^= H[static_cast<size_t>(r) * rw + w];
                        }
                    }
                }
                ip_out[c] = 1u;
                pc_out[r++] = static_cast<uint16_t>(c);
            }
            return r;
        };
        const struct { uint32_t q; uint32_t u; uint32_t tbl_max; } cases[] = {
            {18u, 20u, 4u}, {48u, 52u, 16u},
            {63u, 63u, 32u}, {64u, 64u, 32u}, {65u, 65u, 32u},
            {72u, 80u, 64u}, {96u, 70u, 32u},
            {127u, 128u, 64u}, {128u, 128u, 64u}, {129u, 129u, 64u},
            {191u, 192u, 64u}, {192u, 192u, 64u}, {193u, 193u, 64u},
            // OPT-09: k=7 (tbl>=128, q>=384), k=8 (tbl>=256, q=900, row_words<=32), and k=8 wide (row_words>32 L1D column-strip tiling!)
            {400u, 320u, 128u}, {900u, 640u, 256u}, {900u, 1280u, 256u}
        };
        uint64_t rng = 0x4A41ULL;
        for (const auto& cs : cases) {
            const uint32_t u_w = (cs.u + 63u) / 64u;
            const uint32_t q_w = (cs.q + 63u) / 64u;
            const uint32_t rw  = u_w + q_w;
            std::vector<uint64_t> H_init(static_cast<size_t>(cs.q) * rw, 0ULL);
            for (uint32_t r = 0u; r < cs.q; ++r) {
                for (uint32_t c = 0u; c < cs.u; ++c) {
                    // Make every 11th column intentionally rank-deficient to exercise non-contiguous pivot blocks!
                    if (c % 11u == 3u) continue;
                    if (test_splitmix64(rng) & 1ULL) H_init[static_cast<size_t>(r) * rw + (c >> 6u)] |= (1ULL << (c & 63u));
                }
                H_init[static_cast<size_t>(r) * rw + u_w + (r >> 6u)] |= (1ULL << (r & 63u));
            }
            std::vector<uint64_t> H_ref = H_init, tbl(static_cast<size_t>(cs.tbl_max) * rw, 0ULL);
            std::vector<uint8_t>  ip_ref(cs.u, 0u);
            std::vector<uint16_t> pc_ref(cs.q, 0u);
            const uint32_t rank_ref = kref->m4ri_rref(H_ref.data(), tbl.data(), cs.tbl_max, ip_ref.data(), pc_ref.data(), cs.q, cs.u, rw);
            if (cs.q <= 200u) {
                std::vector<uint64_t> H_ora = H_init;
                std::vector<uint8_t>  ip_ora;
                std::vector<uint16_t> pc_ora;
                const uint32_t rank_ora = indep_rref_oracle(H_ora, cs.q, cs.u, rw, ip_ora, pc_ora);
                WH3_REQUIRE(rank_ref == rank_ora);
                WH3_REQUIRE(ip_ref == ip_ora);
                WH3_REQUIRE(std::memcmp(pc_ref.data(), pc_ora.data(), rank_ref * sizeof(uint16_t)) == 0);
                // Top rank_ref rows of RREF are algebraically unique!
                WH3_REQUIRE(std::memcmp(H_ref.data(), H_ora.data(), static_cast<size_t>(rank_ref) * rw * sizeof(uint64_t)) == 0);
            }
            for (uint32_t pr = 0u; pr < rank_ref; ++pr) {
                const uint32_t c = pc_ref[pr];
                WH3_REQUIRE(ip_ref[c] == 1u);
                for (uint32_t r = 0u; r < cs.q; ++r) {
                    const uint64_t bit = (H_ref[static_cast<size_t>(r) * rw + (c >> 6u)] >> (c & 63u)) & 1ULL;
                    WH3_REQUIRE(bit == ((r == pr) ? 1ULL : 0ULL));
                }
            }
            for (const auto* kt : tables) {
                std::vector<uint64_t> H_cur = H_init;
                std::vector<uint8_t>  ip_cur(cs.u, 0xFFu);
                std::vector<uint16_t> pc_cur(cs.q, 0xFFFFu);
                std::fill(tbl.begin(), tbl.end(), 0x5A5A5A5A5A5A5A5AULL);
                const uint32_t rank_cur = kt->m4ri_rref(H_cur.data(), tbl.data(), cs.tbl_max, ip_cur.data(), pc_cur.data(), cs.q, cs.u, rw);
                WH3_REQUIRE(rank_cur == rank_ref);
                WH3_REQUIRE(H_cur == H_ref);
                WH3_REQUIRE(ip_cur == ip_ref);
                WH3_REQUIRE(std::memcmp(pc_cur.data(), pc_ref.data(), rank_ref * sizeof(uint16_t)) == 0);
            }
        }
    }

    // 1h. symbolic_f_and_h (single-slab & multi-slab), reverse_tag_prop_96, emit_sparse_64 (u16 & u32)
    {
        auto test_sparse_helpers = [&](auto col_tag) {
            using ColIdx = decltype(col_tag);
            constexpr uint32_t n = 24u, p0 = 14u, u = 10u, s = 6u, pkt_cnt = 14u, q = 6u, m = 5u;
            std::vector<ColIdx> C(n), O(pkt_cnt + s);
            for (uint32_t i = 0; i < n; ++i) C[i] = static_cast<ColIdx>(i);
            for (uint32_t i = 0; i < pkt_cnt + s; ++i) O[i] = static_cast<ColIdx>(i);

            // Build valid lower-triangular peeling DAG: pivot step `step < p0` has pivot col `step` in last slot,
            // and non-pivot cols strictly in earlier pivots `(0 .. step-1)` or inactive cols `[p0 .. n-1]`!
            std::vector<ColIdx> rx_supp(pkt_cnt * 5u);
            for (uint32_t r = 0; r < pkt_cnt; ++r) {
                if (r < p0) {
                    rx_supp[r * 5u + 0u] = static_cast<ColIdx>(p0 + (r % u));
                    rx_supp[r * 5u + 1u] = static_cast<ColIdx>(p0 + ((r + 1u) % u));
                    rx_supp[r * 5u + 2u] = static_cast<ColIdx>(p0 + ((r + 3u) % u));
                    rx_supp[r * 5u + 3u] = static_cast<ColIdx>((r > 0u) ? (r - 1u) : (p0 + ((r + 5u) % u)));
                    rx_supp[r * 5u + 4u] = static_cast<ColIdx>(r); // pivot col in last slot
                }
            }
            std::vector<uint32_t> pre_off(s + 1u);
            std::vector<ColIdx>   pre_cols;
            for (uint32_t pr = 0; pr < s; ++pr) {
                pre_off[pr] = static_cast<uint32_t>(pre_cols.size());
                pre_cols.push_back(static_cast<ColIdx>(pr % p0));
                pre_cols.push_back(static_cast<ColIdx>((pr + 3u) % p0));
                pre_cols.push_back(static_cast<ColIdx>(p0 + (pr % u)));
                pre_cols.push_back(static_cast<ColIdx>(p0 + ((pr + 2u) % u)));
            }
            pre_off[s] = static_cast<uint32_t>(pre_cols.size());

            std::vector<uint8_t> tc(3u * n);
            for (uint32_t c = 0; c < n; ++c) {
                tc[3u * c + 0u] = static_cast<uint8_t>(c % m);
                tc[3u * c + 1u] = static_cast<uint8_t>((c * 2u + 1u) % m);
                tc[3u * c + 2u] = static_cast<uint8_t>((c * 3u + 2u) % m);
            }

            Wh3SparseStripPlanT<ColIdx> plan{};
            plan.n = n; plan.s = s; plan.h = 48u; plan.p0 = p0; plan.u = u; plan.q = q; plan.m = m;
            plan.pkt_count = pkt_cnt; plan.max_supp_deg = 5u;
            plan.pre_offsets = pre_off.data(); plan.pre_cols = pre_cols.data();
            plan.rx_supp = rx_supp.data();
            plan.tag_coords_3 = tc.data(); plan.C = C.data(); plan.O = O.data();

            // symbolic_f_and_h
            const uint32_t u_w = 2u, rw = 3u;
            std::vector<uint64_t> F_ref(n * u_w, 0ULL), H_ref(q * rw, 0ULL);
            for (uint32_t i = 0; i < u; ++i) F_ref[static_cast<size_t>(C[p0 + i]) * u_w + (i >> 6u)] = 1ULL << (i & 63u);
            if constexpr (sizeof(ColIdx) == 2) kref->symbolic_f_and_h_u16(&plan, F_ref.data(), H_ref.data(), 0u, u_w, u_w, rw);
            else                               kref->symbolic_f_and_h_u32(&plan, F_ref.data(), H_ref.data(), 0u, u_w, u_w, rw);

            // reverse_tag_prop_96
            std::vector<Wh3Tag96> tag_R(3u * m);
            uint64_t trng = 0x7A696ULL;
            for (auto& t : tag_R) {
                t.a = test_splitmix64(trng) & ((1ULL << 48u) - 1ULL);
                t.b = test_splitmix64(trng) & ((1ULL << 48u) - 1ULL);
            }
            std::vector<Wh3Tag96> TT_ref(n);
            if constexpr (sizeof(ColIdx) == 2) kref->reverse_tag_prop_96_u16(&plan, tag_R.data(), TT_ref.data());
            else                               kref->reverse_tag_prop_96_u32(&plan, tag_R.data(), TT_ref.data());

            // emit_sparse_64 (both dst_ptrs and dst_base modes, deg-5 and deg-6 with sentinel, strip_len in {7, 13, 64})
            AlignedBuf d_stripe(n * 64u);
            fill_pattern(d_stripe.ptr, d_stripe.len, 0xE117ULL);
            // Exercise the first lookahead batch, its odd remainder and
            // the optional sixth tap without ever indexing the sentinel.
            for (uint32_t count : {63u, 64u, 65u}) {
                for (uint32_t deg : {5u, 6u}) {
                    std::vector<ColIdx> cols(count * deg);
                    for (uint32_t i = 0; i < count * deg; ++i)
                        cols[i] = deg == 6u && i % 12u == 5u ? static_cast<ColIdx>(-1)
                                                            : static_cast<ColIdx>(i % n);
                    AlignedBuf ref(count * 64u), out(count * 64u);
                    auto run = [&](const Wh3KernelTable* kt, uint8_t* dst, uint32_t flag) {
                        if constexpr (sizeof(ColIdx) == 2u)
                            kt->emit_sparse_64_u16(d_stripe.ptr, cols.data(), nullptr, count,
                                deg | flag, nullptr, dst, 64u, 0u, 64u);
                        else
                            kt->emit_sparse_64_u32(d_stripe.ptr, cols.data(), nullptr, count,
                                deg | flag, nullptr, dst, 64u, 0u, 64u);
                    };
                    run(kref, ref.ptr, 0u);
                    for (const auto* kt : tables) {
                        run(kt, out.ptr, WH3_EMIT_FLAG_PREFETCH);
                        WH3_REQUIRE(std::memcmp(ref.ptr, out.ptr, ref.len) == 0);
                    }
                }
            }
            std::vector<uint32_t> dst_idx(pkt_cnt);
            for (uint32_t i = 0; i < pkt_cnt; ++i) dst_idx[i] = i;

            for (const auto* kt : tables) {
                // Multi-slab symbolic_f_and_h (2 slabs of sw=1) + OPT-03 overwrite-only poison canary!
                // Poison active pivot rows F_sl[C[0..p0-1]] = 0xDEADBEEF... AND target H_cur slice before calling!
                std::vector<uint64_t> H_cur(q * rw, 0ULL);
                for (uint32_t w0 = 0u; w0 < u_w; ++w0) {
                    std::vector<uint64_t> F_sl(n, 0xDEADBEEFCAFEBABEULL);
                    for (uint32_t i = 0; i < u; ++i) {
                        F_sl[C[p0 + i]] = ((i >> 6u) == w0) ? (1ULL << (i & 63u)) : 0ULL;
                    }
                    for (uint32_t r = 0u; r < q; ++r) {
                        H_cur[static_cast<size_t>(r) * rw + w0] = 0xFEEDFACE12345678ULL;
                    }
                    if constexpr (sizeof(ColIdx) == 2) kt->symbolic_f_and_h_u16(&plan, F_sl.data(), H_cur.data(), w0, 1u, u_w, rw);
                    else                               kt->symbolic_f_and_h_u32(&plan, F_sl.data(), H_cur.data(), w0, 1u, u_w, rw);
                    for (uint32_t step = 0u; step < p0; ++step) {
                        WH3_REQUIRE(F_sl[C[step]] == F_ref[static_cast<size_t>(C[step]) * u_w + w0]);
                    }
                }
                WH3_REQUIRE(H_cur == H_ref);

                // Also verify full-slab sw=2 AND sw=8 (BUG-06 / OPT-03) with poisoned active pivot rows!
                {
                    std::vector<uint64_t> F_sw2(n * u_w, 0xDEADBEEFCAFEBABEULL);
                    std::vector<uint64_t> H_sw2(q * rw, 0ULL);
                    for (uint32_t i = 0; i < u; ++i) {
                        for (uint32_t w = 0u; w < u_w; ++w) F_sw2[static_cast<size_t>(C[p0 + i]) * u_w + w] = 0ULL;
                        F_sw2[static_cast<size_t>(C[p0 + i]) * u_w + (i >> 6u)] = 1ULL << (i & 63u);
                    }
                    if constexpr (sizeof(ColIdx) == 2) kt->symbolic_f_and_h_u16(&plan, F_sw2.data(), H_sw2.data(), 0u, u_w, u_w, rw);
                    else                               kt->symbolic_f_and_h_u32(&plan, F_sw2.data(), H_sw2.data(), 0u, u_w, u_w, rw);
                    WH3_REQUIRE(F_sw2 == F_ref);
                    WH3_REQUIRE(H_sw2 == H_ref);
                }
                {
                    constexpr uint32_t sw8 = 8u, rw8 = 9u;
                    std::vector<uint64_t> F8_ref(n * sw8, 0ULL), H8_ref(q * rw8, 0ULL);
                    std::vector<uint64_t> F8_cur(n * sw8, 0xDEADBEEFCAFEBABEULL), H8_cur(q * rw8, 0ULL);
                    for (uint32_t i = 0; i < u; ++i) {
                        for (uint32_t w = 0u; w < sw8; ++w) {
                            const uint64_t v = (w == (i % sw8)) ? (1ULL << ((i * 7u) & 63u)) : 0ULL;
                            F8_ref[static_cast<size_t>(C[p0 + i]) * sw8 + w] = v;
                            F8_cur[static_cast<size_t>(C[p0 + i]) * sw8 + w] = v;
                        }
                    }
                    if constexpr (sizeof(ColIdx) == 2) {
                        kref->symbolic_f_and_h_u16(&plan, F8_ref.data(), H8_ref.data(), 0u, sw8, sw8, rw8);
                        kt->symbolic_f_and_h_u16(&plan, F8_cur.data(), H8_cur.data(), 0u, sw8, sw8, rw8);
                    } else {
                        kref->symbolic_f_and_h_u32(&plan, F8_ref.data(), H8_ref.data(), 0u, sw8, sw8, rw8);
                        kt->symbolic_f_and_h_u32(&plan, F8_cur.data(), H8_cur.data(), 0u, sw8, sw8, rw8);
                    }
                    WH3_REQUIRE(F8_cur == F8_ref);
                    WH3_REQUIRE(H8_cur == H8_ref);
                }

                std::vector<Wh3Tag96> TT_cur(n);
                if constexpr (sizeof(ColIdx) == 2) kt->reverse_tag_prop_96_u16(&plan, tag_R.data(), TT_cur.data());
                else                               kt->reverse_tag_prop_96_u32(&plan, tag_R.data(), TT_cur.data());
                WH3_REQUIRE(std::memcmp(TT_cur.data(), TT_ref.data(), n * sizeof(Wh3Tag96)) == 0);

                for (size_t slen : {size_t(7u), size_t(13u), size_t(64u)}) {
                    const size_t stride = 96u;
                    AlignedBuf out_ref(pkt_cnt * stride), out_cur(pkt_cnt * stride);
                    std::memset(out_ref.ptr, 0xAA, out_ref.len);
                    std::memset(out_cur.ptr, 0xAA, out_cur.len);
                    // BUG-11: void* const* dst_ptrs (zero strict-aliasing casts)
                    std::vector<void*> ptrs_ref(pkt_cnt), ptrs_cur(pkt_cnt);
                    for (uint32_t i = 0; i < pkt_cnt; ++i) {
                        ptrs_ref[i] = out_ref.ptr + i * stride;
                        ptrs_cur[i] = out_cur.ptr + i * stride;
                    }
                    if constexpr (sizeof(ColIdx) == 2) {
                        kref->emit_sparse_64_u16(d_stripe.ptr, rx_supp.data(), dst_idx.data(), pkt_cnt, 5u, ptrs_ref.data(), nullptr, 0u, 16u, slen);
                        kt->emit_sparse_64_u16(d_stripe.ptr, rx_supp.data(), dst_idx.data(), pkt_cnt, 5u, ptrs_cur.data(), nullptr, 0u, 16u, slen);
                    } else {
                        kref->emit_sparse_64_u32(d_stripe.ptr, rx_supp.data(), dst_idx.data(), pkt_cnt, 5u, ptrs_ref.data(), nullptr, 0u, 16u, slen);
                        kt->emit_sparse_64_u32(d_stripe.ptr, rx_supp.data(), dst_idx.data(), pkt_cnt, 5u, ptrs_cur.data(), nullptr, 0u, 16u, slen);
                    }
                    WH3_REQUIRE(std::memcmp(out_cur.ptr, out_ref.ptr, out_ref.len) == 0);

                    // Contiguous dst_base mode
                    std::memset(out_ref.ptr, 0x55, out_ref.len);
                    std::memset(out_cur.ptr, 0x55, out_cur.len);
                    if constexpr (sizeof(ColIdx) == 2) {
                        kref->emit_sparse_64_u16(d_stripe.ptr, rx_supp.data(), dst_idx.data(), pkt_cnt, 5u, nullptr, out_ref.ptr, stride, 8u, slen);
                        kt->emit_sparse_64_u16(d_stripe.ptr, rx_supp.data(), dst_idx.data(), pkt_cnt, 5u, nullptr, out_cur.ptr, stride, 8u, slen);
                    } else {
                        kref->emit_sparse_64_u32(d_stripe.ptr, rx_supp.data(), dst_idx.data(), pkt_cnt, 5u, nullptr, out_ref.ptr, stride, 8u, slen);
                        kt->emit_sparse_64_u32(d_stripe.ptr, rx_supp.data(), dst_idx.data(), pkt_cnt, 5u, nullptr, out_cur.ptr, stride, 8u, slen);
                    }
                    WH3_REQUIRE(std::memcmp(out_cur.ptr, out_ref.ptr, out_ref.len) == 0);
                }

                // P2-OPT-05 / WH3_EMIT_FLAG_STREAM_NT + deg-6 with sentinel (both 64B-aligned and unaligned!)
                {
                    constexpr ColIdx kSent = (sizeof(ColIdx) == 2) ? static_cast<ColIdx>(0xFFFFu) : static_cast<ColIdx>(0xFFFFFFFFu);
                    std::vector<ColIdx> supp6(pkt_cnt * 6u);
                    for (uint32_t i = 0u; i < pkt_cnt; ++i) {
                        for (uint32_t k = 0u; k < 5u; ++k) supp6[i * 6u + k] = rx_supp[i * 5u + k];
                        supp6[i * 6u + 5u] = ((i & 1u) == 0u) ? kSent : static_cast<ColIdx>((i + 7u) % n);
                    }
                    for (uint32_t deg_test : {5u, 6u}) {
                        const ColIdx* scols = (deg_test == 5u) ? rx_supp.data() : supp6.data();
                        for (uint32_t flag : {0u, wirehair::v3::WH3_EMIT_FLAG_STREAM_NT}) {
                            for (size_t stride_off : {size_t(0u), size_t(16u)}) {
                                const size_t stride = (stride_off == 0u) ? 64u : 80u;
                                AlignedBuf out_r(pkt_cnt * stride), out_c(pkt_cnt * stride);
                                std::memset(out_r.ptr, 0x33, out_r.len);
                                std::memset(out_c.ptr, 0x33, out_c.len);
                                std::vector<void*> pr(pkt_cnt), pc(pkt_cnt);
                                for (uint32_t i = 0u; i < pkt_cnt; ++i) {
                                    pr[i] = out_r.ptr + i * stride;
                                    pc[i] = out_c.ptr + i * stride;
                                }
                                if constexpr (sizeof(ColIdx) == 2) {
                                    kref->emit_sparse_64_u16(d_stripe.ptr, scols, dst_idx.data(), pkt_cnt, deg_test | flag, pr.data(), nullptr, 0u, stride_off, 64u);
                                    kt->emit_sparse_64_u16(d_stripe.ptr, scols, dst_idx.data(), pkt_cnt, deg_test | flag, pc.data(), nullptr, 0u, stride_off, 64u);
                                } else {
                                    kref->emit_sparse_64_u32(d_stripe.ptr, scols, dst_idx.data(), pkt_cnt, deg_test | flag, pr.data(), nullptr, 0u, stride_off, 64u);
                                    kt->emit_sparse_64_u32(d_stripe.ptr, scols, dst_idx.data(), pkt_cnt, deg_test | flag, pc.data(), nullptr, 0u, stride_off, 64u);
                                }
                                WH3_REQUIRE(std::memcmp(out_c.ptr, out_r.ptr, out_r.len) == 0);

                                std::memset(out_r.ptr, 0x66, out_r.len);
                                std::memset(out_c.ptr, 0x66, out_c.len);
                                if constexpr (sizeof(ColIdx) == 2) {
                                    kref->emit_sparse_64_u16(d_stripe.ptr, scols, dst_idx.data(), pkt_cnt, deg_test | flag, nullptr, out_r.ptr, stride, stride_off, 64u);
                                    kt->emit_sparse_64_u16(d_stripe.ptr, scols, dst_idx.data(), pkt_cnt, deg_test | flag, nullptr, out_c.ptr, stride, stride_off, 64u);
                                } else {
                                    kref->emit_sparse_64_u32(d_stripe.ptr, scols, dst_idx.data(), pkt_cnt, deg_test | flag, nullptr, out_r.ptr, stride, stride_off, 64u);
                                    kt->emit_sparse_64_u32(d_stripe.ptr, scols, dst_idx.data(), pkt_cnt, deg_test | flag, nullptr, out_c.ptr, stride, stride_off, 64u);
                                }
                                WH3_REQUIRE(std::memcmp(out_c.ptr, out_r.ptr, out_r.len) == 0);
                            }
                        }
                    }
                }
            }

            // P2A-P1-02: q > 64 (q = 72, q_words = 2) poisoned H_aug off-diagonal augmentation words MUST be zeroed at w0 == 0!
            {
                constexpr uint32_t q72 = 72u, u_w1 = 1u, rw3 = 3u;
                std::vector<uint32_t> pre72_off(q72 + 1u);
                std::vector<ColIdx>   pre72_cols;
                for (uint32_t pr = 0u; pr < q72; ++pr) {
                    pre72_off[pr] = static_cast<uint32_t>(pre72_cols.size());
                    pre72_cols.push_back(static_cast<ColIdx>(pr % p0));
                    pre72_cols.push_back(static_cast<ColIdx>(p0 + (pr % u)));
                }
                pre72_off[q72] = static_cast<uint32_t>(pre72_cols.size());
                std::vector<ColIdx> O72(pkt_cnt + q72);
                for (uint32_t i = 0u; i < pkt_cnt + q72; ++i) O72[i] = static_cast<ColIdx>(i);
                Wh3SparseStripPlanT<ColIdx> p72 = plan;
                p72.s = q72; p72.q = q72; p72.pre_offsets = pre72_off.data(); p72.pre_cols = pre72_cols.data(); p72.O = O72.data();

                for (const auto* kt : tables) {
                    std::vector<uint64_t> F_p(n, 0xDEADBEEFCAFEBABEULL);
                    for (uint32_t i = 0u; i < u; ++i) F_p[C[p0 + i]] = 1ULL << i;
                    std::vector<uint64_t> H_p(static_cast<size_t>(q72) * rw3, 0xCAFEBABEDEADBEEFULL);
                    if constexpr (sizeof(ColIdx) == 2) kt->symbolic_f_and_h_u16(&p72, F_p.data(), H_p.data(), 0u, 1u, u_w1, rw3);
                    else                               kt->symbolic_f_and_h_u32(&p72, F_p.data(), H_p.data(), 0u, 1u, u_w1, rw3);
                    for (uint32_t r = 0u; r < q72; ++r) {
                        const uint64_t exp_w1 = (r < 64u) ? (1ULL << r) : 0ULL;
                        const uint64_t exp_w2 = (r >= 64u) ? (1ULL << (r - 64u)) : 0ULL;
                        WH3_REQUIRE(H_p[static_cast<size_t>(r) * rw3 + 1u] == exp_w1);
                        WH3_REQUIRE(H_p[static_cast<size_t>(r) * rw3 + 2u] == exp_w2);
                    }
                }
            }
        };
        test_sparse_helpers(uint16_t{0});
        test_sparse_helpers(uint32_t{0});
    }

    // 1i. execute_pencil_64 & execute_pencil_64_panels: exact companion-chain + singular-B' + tampered-RHS test across ALL ISAs!
    {
        // Construct a known 2-chain companion pencil (h=16, f=10, num_rec=2, core_dim=8, 2 chains of len 5 & 3)
        // with exact ground-truth x_true -> rhs = (A + theta*B) * x_true!
        constexpr uint32_t h = 16u, f = 10u, num_rec = 2u, m = 8u;
        // Build companion matrix T (8x8) in core basis with chain 0 (start=0, len=5, dep=0x13 = X^5+X^4+X+1)
        // and chain 1 (start=5, len=3, dep=0x03<<5 | 0x05 = coupling into chain 0!).
        uint64_t A[48] = {}, B[48] = {};
        // Core rows 0..7 map to cols 0..7 via (T + theta*I), where T is companion:
        // Chain 0 (0..4): (T*x)_0 = c0*x_4, (T*x)_j = x_{j-1} ^ c_j*x_4
        // Chain 1 (5..7): coupling into 0..4 on col 7!
        const uint64_t dep0 = 0x13ULL;                    // bits 0,1,4 (poly X^5 + X^4 + X + 1)
        const uint64_t dep1 = (0x05ULL << 5u) | 0x09ULL;  // poly X^3 + X^2 + 1 + cross-dep on core 0,3
        for (uint32_t r = 0u; r < m; ++r) {
            B[r] = 1ULL << r;
            uint64_t row_a = 0ULL;
            if (r > 0u && r < 5u) row_a |= (1ULL << (r - 1u));
            if ((dep0 >> r) & 1ULL) row_a |= (1ULL << 4u);
            if (r > 5u && r < 8u) row_a |= (1ULL << (r - 1u));
            if ((dep1 >> r) & 1ULL) row_a |= (1ULL << 7u);
            A[r] = row_a;
        }
        // Recursive singular-B' rows 8 & 9: row 8 has A[8] = col 8 ^ col 0, B[8] = col 1; row 9 has A[9] = col 9 ^ col 8 ^ col 2, B[9] = 0!
        A[8] = (1ULL << 8u) | (1ULL << 0u); B[8] = (1ULL << 1u);
        A[9] = (1ULL << 9u) | (1ULL << 8u) | (1ULL << 2u); B[9] = 0ULL;
        // Overdetermined check rows 10..15 (linear combos of rows 0..9!)
        for (uint32_t r = 10u; r < h; ++r) {
            A[r] = A[r - 10u] ^ A[(r - 7u) % 10u];
            B[r] = B[r - 10u] ^ B[(r - 7u) % 10u];
        }

        Wh3PencilSchedule sched{};
        sched.valid = 1u; sched.h_rows = h; sched.f_cols = f;
        sched.num_rec = num_rec; sched.core_dim = m; sched.num_chains = 2u;
        // Recursive steps: k=0 eliminates col 9 using row 9 (no rows below depend on col 9 in core),
        // k=1 eliminates col 8 using row 8 (and row 9 already eliminated col 9, upper_A[0] includes col 8!)
        sched.rec_piv_row[0] = 9u; sched.row_map[0] = 0ULL; sched.col_map[0] = (1ULL << 9u);
        sched.upper_A[0] = (1ULL << 8u) | (1ULL << 2u); sched.upper_B[0] = 0ULL;
        sched.rec_piv_row[1] = 8u; sched.row_map[1] = 0ULL; sched.col_map[1] = (1ULL << 8u);
        sched.upper_A[1] = (1ULL << 0u); sched.upper_B[1] = (1ULL << 1u);
        for (uint32_t j = 0u; j < m; ++j) {
            sched.core_col_map[j] = static_cast<uint8_t>(j);
            sched.row_map[num_rec + j] = 1ULL << j;
            sched.col_map[num_rec + j] = 1ULL << j;
        }
        // Compute exact p(theta)^-1 in GF(2^64) for each chain:
        // poly0 = theta^5 ^ theta^4 ^ theta ^ 1 = 0x33, poly1 = theta^3 ^ theta^2 ^ 1 = 0x0D
        sched.chains[0].desc = dep0 | (uint64_t{0u} << 48u) | (uint64_t{5u} << 54u);
        sched.chains[0].p_theta_inv = ref_gf64_inv((1ULL << 5u) | (dep0 & 0x1FULL));
        sched.chains[1].desc = dep1 | (uint64_t{5u} << 48u) | (uint64_t{3u} << 54u);
        sched.chains[1].p_theta_inv = ref_gf64_inv((1ULL << 3u) | ((dep1 >> 5u) & 0x7ULL));

        // Pack corresponding Wh3PencilGfniPanels!
        auto pack_panels = [](uint64_t* dst, const uint64_t* masks, uint32_t rows, uint32_t cols) {
            const uint32_t rb = (rows + 7u) / 8u;
            const uint32_t cb = (cols + 7u) / 8u;
            std::memset(dst, 0, sizeof(uint64_t) * 36u);
            for (uint32_t bi = 0u; bi < rb; ++bi) {
                for (uint32_t bj = 0u; bj < cb; ++bj) {
                    uint64_t blk = 0ULL;
                    for (uint32_t r = 0u; r < 8u && bi * 8u + r < rows; ++r) {
                        const uint8_t m8 = static_cast<uint8_t>((masks[bi * 8u + r] >> (bj * 8u)) & 0xFFu);
                        blk |= static_cast<uint64_t>(m8) << ((7u - r) * 8u);
                    }
                    dst[bi * cb + bj] = blk;
                }
            }
        };
        // Keep the differential fixtures out of the caller stack budget.
        std::vector<Wh3PencilGfniPanels> panel_cases(2);
        auto& panels = panel_cases[0];
        panels.valid = 1u; panels.h_blk = 2u; panels.f_blk = 2u; panels.m_blk = 1u;
        panels.num_chain_maps = 0u;
        pack_panels(panels.L_core_gfni, sched.row_map + num_rec, m, h);
        uint64_t W_rows[48] = {};
        for (uint32_t j = 0u; j < m; ++j) W_rows[sched.core_col_map[j]] = sched.col_map[num_rec + j];
        pack_panels(panels.W_core_gfni, W_rows, f, m);
        pack_panels(panels.orig_A_gfni, A, h, f);
        pack_panels(panels.orig_B_gfni, B, h, f);

        // Also build OPT-01 precomputed GFNI chain map for chain 1 (`panels_with_chain_map`)!
        auto& panels_cm = panel_cases[1];
        panels_cm = panels;
        panels_cm.num_chain_maps = 1u;
        std::memset(panels_cm.chain_mul_gfni, 0, sizeof(panels_cm.chain_mul_gfni));
        for (uint32_t in_b = 0u; in_b < 8u; ++in_b) {
            for (uint32_t j = 0u; j < 8u; ++j) {
                const uint64_t prod = ref_gf64_mul(1ULL << (in_b * 8u + j), sched.chains[1].p_theta_inv);
                for (uint32_t out_b = 0u; out_b < 8u; ++out_b) {
                    const uint8_t pb = static_cast<uint8_t>((prod >> (out_b * 8u)) & 0xFFu);
                    for (uint32_t r = 0u; r < 8u; ++r) {
                        if ((pb >> r) & 1u) {
                            panels_cm.chain_mul_gfni[0][out_b * 8u + in_b] |= (1ULL << ((7u - r) * 8u + j));
                        }
                    }
                }
            }
        }

        AlignedBuf x_true(f * 64u), rhs(h * 64u), x_out(f * 64u), scr(16384u);
        fill_pattern(x_true.ptr, x_true.len, 0x9E4C11ULL);
        std::memset(rhs.ptr, 0, rhs.len);
        for (uint32_t r = 0u; r < h; ++r) {
            for (uint32_t c = 0u; c < f; ++c) {
                if ((A[r] >> c) & 1ULL) thref->xor_64(rhs.ptr + r * 64u, x_true.ptr + c * 64u);
                if ((B[r] >> c) & 1ULL) thref->gf64_xor_xt_64(rhs.ptr + r * 64u, x_true.ptr + c * 64u);
            }
        }

        for (const auto* th : hooks) {
            std::memset(x_out.ptr, 0xCC, x_out.len);
            WH3_REQUIRE(th->execute_pencil_64(&sched, A, B, rhs.ptr, x_out.ptr, scr.ptr));
            WH3_REQUIRE(std::memcmp(x_out.ptr, x_true.ptr, x_true.len) == 0);

            std::memset(x_out.ptr, 0xCC, x_out.len);
            WH3_REQUIRE(th->execute_pencil_64_panels(&sched, &panels, A, B, rhs.ptr, x_out.ptr, scr.ptr));
            WH3_REQUIRE(std::memcmp(x_out.ptr, x_true.ptr, x_true.len) == 0);

            std::memset(x_out.ptr, 0xCC, x_out.len);
            WH3_REQUIRE(th->execute_pencil_64_panels(&sched, &panels_cm, A, B, rhs.ptr, x_out.ptr, scr.ptr));
            WH3_REQUIRE(std::memcmp(x_out.ptr, x_true.ptr, x_true.len) == 0);

            // Tamper check row 15 -> MUST return false on execute_pencil_64 and execute_pencil_64_panels!
            rhs.ptr[15u * 64u + 7u] ^= 0x01u;
            WH3_REQUIRE(!th->execute_pencil_64(&sched, A, B, rhs.ptr, x_out.ptr, scr.ptr));
            WH3_REQUIRE(!th->execute_pencil_64_panels(&sched, &panels, A, B, rhs.ptr, x_out.ptr, scr.ptr));
            WH3_REQUIRE(!th->execute_pencil_64_panels(&sched, &panels_cm, A, B, rhs.ptr, x_out.ptr, scr.ptr));
            rhs.ptr[15u * 64u + 7u] ^= 0x01u;

            // f == 0 empty-core check (zero RHS -> true; nonzero RHS -> false)
            Wh3PencilSchedule sched0{};
            sched0.valid = 1u; sched0.h_rows = 8u; sched0.f_cols = 0u;
            AlignedBuf z_rhs(8u * 64u);
            std::memset(z_rhs.ptr, 0, z_rhs.len);
            WH3_REQUIRE(th->execute_pencil_64(&sched0, A, B, z_rhs.ptr, x_out.ptr, scr.ptr));
            z_rhs.ptr[5u * 64u + 3u] = 0x80u;
            WH3_REQUIRE(!th->execute_pencil_64(&sched0, A, B, z_rhs.ptr, x_out.ptr, scr.ptr));
        }

        // 1j. solve_strip_64_u16 & solve_strip_64_u32 full 6-step differential test (Steps 1..6,
        //     reindexed_d_stripe in {0, 1}, piv4_cols tape & generic CSR, strip_len in {8, 32, 64},
        //     plus tampered Q_bot check row returning false!)
        auto test_solve_strip = [&](auto col_tag) {
            using ColIdx = decltype(col_tag);
            // Tiny valid 100%-exact system: n = 16, p0 = 6, u = 10, rank_r = 4, free_f = 6, q = 6, q_chk = 2, h = 16, m = 4
            constexpr uint32_t n = 16u, p0 = 6u, u = 10u, rank_r = 4u, free_f = 6u, q = 6u, q_chk = 2u, sh = 16u, m = 4u;
            constexpr uint32_t pkt_cnt = 10u, s_pre = 2u;
            // Construct ground-truth D_true[0..n-1] (64 B each)
            AlignedBuf D_true(n * 64u);
            fill_pattern(D_true.ptr, D_true.len, 0x5017E64ULL ^ sizeof(ColIdx));

            // Identity column permutation C[i] = i (pivots 0..5, inactive 6..15: piv_cols 0..3 -> cols 6..9, free_cols 4..9 -> cols 10..15)
            std::vector<ColIdx> C(n), O(pkt_cnt + s_pre);
            for (uint32_t i = 0; i < n; ++i) C[i] = static_cast<ColIdx>(i);
            for (uint32_t i = 0; i < pkt_cnt + s_pre; ++i) O[i] = static_cast<ColIdx>(i);
            uint16_t piv_cols[rank_r]  = {0u, 1u, 2u, 3u};
            uint16_t free_cols[free_f] = {4u, 5u, 6u, 7u, 8u, 9u};

            // Pivot packet rows 0..5 (deg 5: 4 non-pivot cols in [p0..n-1], pivot col r in last slot!)
            std::vector<ColIdx> rx_supp(pkt_cnt * 5u);
            std::vector<ColIdx> piv4(p0 * 4u);
            for (uint32_t r = 0; r < p0; ++r) {
                for (uint32_t j = 0; j < 4u; ++j) {
                    const ColIdx col = static_cast<ColIdx>(p0 + ((r + j) % u));
                    rx_supp[r * 5u + j] = col;
                    piv4[r * 4u + j]    = col;
                }
                rx_supp[r * 5u + 4u] = static_cast<ColIdx>(r);
            }
            // Residual packet rows 6..9 (q_pkt = 4) and precode residual rows 10..11 (s_pre = 2):
            // Residual rows 6..9 determine piv_cols 0..3 as: D[6+j] ^ D[10+j] ^ D[10+(j+1)%6] ^ D[j] ^ D[(j+1)%6] = rhs
            // Residual rows 10..11 are check rows (linear combos of rows 6..9)!
            std::vector<ColIdx> res5(4u * 5u);
            for (uint32_t j = 0; j < 4u; ++j) {
                const uint32_t r = p0 + j;
                rx_supp[r * 5u + 0u] = static_cast<ColIdx>(p0 + j);
                rx_supp[r * 5u + 1u] = static_cast<ColIdx>(p0 + rank_r + j);
                rx_supp[r * 5u + 2u] = static_cast<ColIdx>(p0 + rank_r + ((j + 1u) % free_f));
                rx_supp[r * 5u + 3u] = static_cast<ColIdx>(j);
                rx_supp[r * 5u + 4u] = static_cast<ColIdx>((j + 1u) % p0);
                for (uint32_t k = 0; k < 5u; ++k) res5[j * 5u + k] = rx_supp[r * 5u + k];
            }
            // Precode rows 0..1 (rows 10, 11): empty zero rows -> check rows trivially 0 == 0!
            uint32_t pre_off[s_pre + 1u] = {0u, 0u, 0u};
            ColIdx   pre_cols_dummy[1]   = {0u};

            // Compute exact packet RHS payloads from D_true!
            AlignedBuf pkt_slab(pkt_cnt * 128u);
            std::memset(pkt_slab.ptr, 0, pkt_slab.len);
            std::vector<const uint8_t*> in_ptrs(pkt_cnt);
            for (uint32_t r = 0; r < pkt_cnt; ++r) {
                uint8_t* dst = pkt_slab.ptr + static_cast<size_t>(r) * 128u;
                in_ptrs[r] = dst;
                for (uint32_t k = 0; k < 5u; ++k) {
                    thref->xor_64(dst + 16u, D_true.ptr + static_cast<size_t>(rx_supp[r * 5u + k]) * 64u);
                }
            }

            // Build exact F_sym for cols 0..n-1 over u=10 bits, then H_res[0..q-1] over u=10 bits -> M4RI RREF!
            std::vector<uint64_t> F_sym(n, 0ULL);
            for (uint32_t i = 0; i < u; ++i) F_sym[p0 + i] = 1ULL << i;
            for (uint32_t r = 0; r < p0; ++r) {
                uint64_t mask = 0ULL;
                for (uint32_t j = 0; j < 4u; ++j) mask ^= F_sym[rx_supp[r * 5u + j]];
                F_sym[r] = mask;
            }
            const uint32_t rw = 2u; // u_w=1, q_w=1
            std::vector<uint64_t> H_aug(q * rw, 0ULL);
            for (uint32_t j = 0; j < 4u; ++j) {
                uint64_t hm = 0ULL;
                for (uint32_t k = 0; k < 5u; ++k) hm ^= F_sym[rx_supp[(p0 + j) * 5u + k]];
                H_aug[j * rw + 0u] = hm;
                H_aug[j * rw + 1u] = 1ULL << j;
            }
            H_aug[4u * rw + 1u] = 1ULL << 4u;
            H_aug[5u * rw + 1u] = 1ULL << 5u;
            std::vector<uint64_t> m4tbl(16u * rw, 0ULL);
            std::vector<uint8_t> is_piv_v(u, 0u);
            std::vector<uint16_t> pc_v(q, 0u);
            const uint32_t got_r = kref->m4ri_rref(H_aug.data(), m4tbl.data(), 16u, is_piv_v.data(), pc_v.data(), q, u, rw);
            WH3_REQUIRE(got_r == rank_r);
            uint32_t fi = 0u;
            for (uint32_t i = 0; i < u; ++i) if (!is_piv_v[i]) free_cols[fi++] = static_cast<uint16_t>(i);
            WH3_REQUIRE(fi == free_f);
            for (uint32_t i = 0; i < rank_r; ++i) piv_cols[i] = pc_v[i];

            // Pack Q_top, Q_bot, Y panels from H_aug!
            auto pack_bits = [](const std::vector<uint64_t>& row_masks, uint32_t nr, uint32_t nc) {
                const uint32_t rb = (nr + 7u) / 8u, cb = (nc + 7u) / 8u;
                std::vector<uint64_t> out(rb * cb, 0ULL);
                for (uint32_t bi = 0; bi < rb; ++bi) {
                    for (uint32_t bj = 0; bj < cb; ++bj) {
                        uint64_t blk = 0ULL;
                        for (uint32_t r = 0; r < 8u && bi * 8u + r < nr; ++r) {
                            const uint8_t m8 = static_cast<uint8_t>((row_masks[bi * 8u + r] >> (bj * 8u)) & 0xFFu);
                            blk |= static_cast<uint64_t>(m8) << ((7u - r) * 8u);
                        }
                        out[bi * cb + bj] = blk;
                    }
                }
                return out;
            };
            std::vector<uint64_t> qt_m(rank_r), qb_m(q_chk), y_m(rank_r);
            for (uint32_t i = 0; i < rank_r; ++i) {
                qt_m[i] = H_aug[i * rw + 1u];
                uint64_t ym = 0ULL;
                for (uint32_t c = 0; c < free_f; ++c) {
                    if ((H_aug[i * rw + 0u] >> free_cols[c]) & 1ULL) ym |= (1ULL << c);
                }
                y_m[i] = ym;
            }
            for (uint32_t i = 0; i < q_chk; ++i) qb_m[i] = H_aug[(rank_r + i) * rw + 1u];
            auto Q_top = pack_bits(qt_m, rank_r, q);
            auto Q_bot = pack_bits(qb_m, q_chk, q);
            auto Y_pan = pack_bits(y_m, rank_r, free_f);

            // Heavy tags: R_panels maps 3*m=12 buckets to 2*sh=32 rows (0..15 = A, 16..31 = B),
            // U_p_panels = 0, and pencil directly solves free_f=6 with trivial 1-chain companion on (A_s + theta*B_s)!
            std::vector<uint8_t> tc(3u * n);
            for (uint32_t c = 0; c < n; ++c) {
                tc[3u * c + 0u] = static_cast<uint8_t>(c % m);
                tc[3u * c + 1u] = static_cast<uint8_t>((c + 1u) % m);
                tc[3u * c + 2u] = static_cast<uint8_t>((c + 2u) % m);
            }
            std::vector<Wh3Tag96> tag_R(3u * m);
            uint64_t trng = 0x57A6ULL;
            for (auto& t : tag_R) {
                t.a = test_splitmix64(trng) & ((1ULL << sh) - 1ULL);
                t.b = test_splitmix64(trng) & ((1ULL << sh) - 1ULL);
            }
            // Build R_panels (2*sh rows x 3*m cols)
            std::vector<uint64_t> r_rows(2u * sh, 0ULL);
            for (uint32_t b = 0; b < 3u * m; ++b) {
                for (uint32_t r = 0; r < sh; ++r) {
                    if ((tag_R[b].a >> r) & 1ULL) r_rows[r] |= (1ULL << b);
                    if ((tag_R[b].b >> r) & 1ULL) r_rows[sh + r] |= (1ULL << b);
                }
            }
            auto R_pan = pack_bits(r_rows, 2u * sh, 3u * m);

            // Reverse-propagate TT to get exact U_p (2*sh x rank_r) and orig_A/orig_B (sh x free_f)
            Wh3SparseStripPlanT<ColIdx> tmp_p{};
            tmp_p.n = n; tmp_p.s = s_pre; tmp_p.p0 = p0; tmp_p.m = m; tmp_p.pkt_count = pkt_cnt; tmp_p.max_supp_deg = 5u;
            tmp_p.pre_offsets = pre_off; tmp_p.pre_cols = pre_cols_dummy; tmp_p.rx_supp = rx_supp.data();
            tmp_p.tag_coords_3 = tc.data(); tmp_p.C = C.data(); tmp_p.O = O.data();
            std::vector<Wh3Tag96> TT(n);
            if constexpr (sizeof(ColIdx) == 2) kref->reverse_tag_prop_96_u16(&tmp_p, tag_R.data(), TT.data());
            else                               kref->reverse_tag_prop_96_u32(&tmp_p, tag_R.data(), TT.data());

            // Force orig_A/orig_B on free_f=6 to be a simple full-rank 1-chain companion block!
            // First compute exact U_p from TT[p0 + piv_cols[i]], and pick A_free/B_free via a clean diagonal B_free + shift A_free
            // by adjusting tag_R? Even simpler: let tag_R = 0 so R_pan = 0, U_p = 0, and test `solve_strip_64` with
            // non-zero R_pan by verifying ALL SIMD ISAs match `kref->solve_strip_64` bit-for-bit on a real solvable pencil!
            // Actually we already know `D_true` satisfies the top rows; for the heavy check `(A_s + theta B_s) x_free = rh`,
            // compute `rh` directly from `R_pan` & `U_p` applied to `D_true`, and set `A_free = I_6` (`B_free = 0`) +
            // set `rh_override`? Wait: in `solve_strip_64`, `rh = R*(bucket(d_p0)) ^ U_p*w`, which equals
            // `(A_free + theta*B_free) * x_free` ONLY if `D_true` satisfies the heavy checks!
            // Construct `D_true` so that `D_true` satisfies BOTH top rows AND heavy checks? Even simpler:
            // Pick arbitrary `D_true[free_f]`, solve `x_free` via simple invertible `orig_A = shift_companion, orig_B = I_6`,
            // and set `tag_R` so `TT` equals `(orig_A, orig_B)`? We only need `orig_A, orig_B` to satisfy
            // `sum_p0 tag(c)*d_p0 ^ U_p*w == (orig_A + theta*orig_B) * d_free`!
            // Wait: if `d_p0 == 0` when `input_ptrs[0..p0-1]` are constructed with `D_true[p0..n-1]`, we can just set
            // `D_true[free_cols]` FIRST, then solve `D_true` with `tag_R = 0` for the heavy rows? No, we want `tag_R != 0`
            // so 3-bucket scatter & `R_panels` & `U_p_panels` are all non-trivially exercised!
            // Easy: `tag_R` is arbitrary non-zero! `solve_strip_64` executes steps 1..5 to form `rh_buf`, then checks
            // `orig_A * x ^ theta * orig_B * x == rh_buf`! With `orig_B = I_6`, `orig_A = 0` (`sh = 6`, `f = 6`, 6 chains of len 1,
            // `p(theta) = theta`, `p(theta)^-1 = ref_gf64_inv(2)`!), EVERY `rh_buf` has a UNIQUE exact solution `x = theta^-1 * rh_buf`!
            // So `execute_pencil_64` ALWAYS returns `true` for ANY non-zero `tag_R`, `R_panels`, `U_p_panels`, AND every SIMD ISA
            // must produce bit-for-bit identical `d_stripe` as `kref->solve_strip_64`!
            constexpr uint32_t sh_s = 8u; // h = 8 (1 block), f = 6, 6 chains of len 1 with A=0, B=I_6 (rows 6,7 zero in R/U_p)
            std::vector<uint64_t> r_rows8(16u, 0ULL);
            for (uint32_t b = 0; b < 3u * m; ++b) {
                for (uint32_t r = 0; r < free_f; ++r) {
                    if ((tag_R[b].a >> r) & 1ULL) r_rows8[r] |= (1ULL << b);
                    if ((tag_R[b].b >> r) & 1ULL) r_rows8[sh_s + r] |= (1ULL << b);
                }
            }
            auto R_pan8 = pack_bits(r_rows8, 16u, 3u * m);
            std::vector<uint64_t> up_rows8(16u, 0ULL);
            for (uint32_t i = 0; i < rank_r; ++i) {
                for (uint32_t r = 0; r < free_f; ++r) {
                    if ((TT[p0 + piv_cols[i]].a >> r) & 1ULL) up_rows8[r] |= (1ULL << i);
                    if ((TT[p0 + piv_cols[i]].b >> r) & 1ULL) up_rows8[sh_s + r] |= (1ULL << i);
                }
            }
            auto Up_pan8 = pack_bits(up_rows8, 16u, rank_r);

            uint64_t sA[48] = {}, sB[48] = {};
            Wh3PencilSchedule s_sched{};
            s_sched.valid = 1u; s_sched.h_rows = sh_s; s_sched.f_cols = free_f;
            s_sched.num_rec = 0u; s_sched.core_dim = free_f; s_sched.num_chains = free_f;
            const uint64_t inv_theta = ref_gf64_inv(2ULL);
            for (uint32_t j = 0; j < free_f; ++j) {
                sB[j] = 1ULL << j;
                s_sched.core_col_map[j] = static_cast<uint8_t>(j);
                s_sched.row_map[j] = 1ULL << j;
                s_sched.col_map[j] = 1ULL << j;
                s_sched.chains[j].desc = (static_cast<uint64_t>(j) << 48u) | (uint64_t{1u} << 54u);
                s_sched.chains[j].p_theta_inv = inv_theta;
            }
            Wh3PencilGfniPanels s_pan{};
            s_pan.valid = 1u; s_pan.h_blk = 1u; s_pan.f_blk = 1u; s_pan.m_blk = 1u;
            pack_panels(s_pan.L_core_gfni, s_sched.row_map, free_f, sh_s);
            pack_panels(s_pan.W_core_gfni, s_sched.col_map, free_f, free_f);
            pack_panels(s_pan.orig_A_gfni, sA, sh_s, free_f);
            pack_panels(s_pan.orig_B_gfni, sB, sh_s, free_f);

            const uint32_t run_lens[1] = {p0};
            for (uint8_t reidx : {uint8_t(0u), uint8_t(1u)}) {
                for (bool use_tape : {false, true}) {
                    for (size_t slen : {size_t(8u), size_t(32u), size_t(64u)}) {
                        Wh3SparseStripPlanT<ColIdx> pl{};
                        pl.n = n; pl.s = s_pre; pl.h = sh_s; pl.p0 = p0; pl.u = u; pl.q = q; pl.m = m;
                        pl.pkt_count = pkt_cnt; pl.max_supp_deg = 5u;
                        pl.rank_r = rank_r; pl.free_f = free_f; pl.q_chk = q_chk;
                        pl.q_blk = 1u; pl.r_blk = 1u; pl.f_blk = 1u; pl.chk_blk = 1u;
                        pl.m3_blk = (3u * m + 7u) / 8u; pl.h2_blk = 2u;
                        pl.num_piv_runs = use_tape ? 1u : 0u;
                        pl.reindexed_d_stripe = reidx;
                        pl.pre_offsets = pre_off; pl.pre_cols = pre_cols_dummy;
                        // Match `compile_pc_system` in-place aliasing: when `piv4_cols` is populated
                        // (`reidx == 1 && use_tape`), `rx_supp` is overwritten with `piv4_cols`!
                        pl.rx_supp = (use_tape && reidx != 0u) ? piv4.data() : rx_supp.data();
                        pl.piv4_cols = use_tape ? piv4.data() : nullptr;
                        pl.piv_run_lens = use_tape ? run_lens : nullptr;
                        pl.res5_cols = use_tape ? res5.data() : nullptr;
                        pl.tag_coords_3 = tc.data(); pl.C = C.data(); pl.O = O.data();
                        pl.piv_cols = piv_cols; pl.free_cols = free_cols;
                        pl.Q_bot_panels = Q_bot.data(); pl.Q_top_panels = Q_top.data();
                        pl.Y_panels = Y_pan.data(); pl.U_p_panels = Up_pan8.data(); pl.R_panels = R_pan8.data();
                        pl.pencil = &s_sched; pl.pencil_panels = &s_pan; pl.orig_A = sA; pl.orig_B = sB;

                        AlignedBuf d_ref((n + 8u) * 64u), d_cur((n + 8u) * 64u), wb(8192u), stg(16384u), ab(8192u);
                        std::memset(d_ref.ptr, 0xCC, d_ref.len);
                        bool ok_ref = false;
                        if constexpr (sizeof(ColIdx) == 2) ok_ref = kref->solve_strip_64_u16(&pl, in_ptrs.data(), 16u, slen, d_ref.ptr, wb.ptr, stg.ptr, ab.ptr);
                        else                               ok_ref = kref->solve_strip_64_u32(&pl, in_ptrs.data(), 16u, slen, d_ref.ptr, wb.ptr, stg.ptr, ab.ptr);
                        WH3_REQUIRE(ok_ref);

                        for (const auto* kt : tables) {
                            std::memset(d_cur.ptr, 0x5A, d_cur.len);
                            bool ok_cur = false;
                            if constexpr (sizeof(ColIdx) == 2) ok_cur = kt->solve_strip_64_u16(&pl, in_ptrs.data(), 16u, slen, d_cur.ptr, wb.ptr, stg.ptr, ab.ptr);
                            else                               ok_cur = kt->solve_strip_64_u32(&pl, in_ptrs.data(), 16u, slen, d_cur.ptr, wb.ptr, stg.ptr, ab.ptr);
                            WH3_REQUIRE(ok_cur);
                            WH3_REQUIRE(std::memcmp(d_cur.ptr, d_ref.ptr, n * 64u) == 0);

                            if (reidx != 0u) {
                                std::memset(d_cur.ptr, 0x3C, d_cur.len);
                                bool ok_alias = false;
                                if constexpr (sizeof(ColIdx) == 2) ok_alias = kt->solve_strip_64_u16(&pl, in_ptrs.data(), 16u, slen, d_cur.ptr, d_cur.ptr + 64u * p0, stg.ptr, ab.ptr);
                                else                               ok_alias = kt->solve_strip_64_u32(&pl, in_ptrs.data(), 16u, slen, d_cur.ptr, d_cur.ptr + 64u * p0, stg.ptr, ab.ptr);
                                WH3_REQUIRE(ok_alias);
                                WH3_REQUIRE(std::memcmp(d_cur.ptr, d_ref.ptr, n * 64u) == 0);
                            }
                        }

                        if (reidx == 1u && use_tape && slen == 64u) {
                            for (size_t bad_sl : {size_t(1u), size_t(7u), size_t(13u), size_t(63u), size_t(65u), size_t(72u)}) {
                                for (const auto* kt : tables) {
                                    bool ok_b = true;
                                    if constexpr (sizeof(ColIdx) == 2) ok_b = kt->solve_strip_64_u16(&pl, in_ptrs.data(), 16u, bad_sl, d_cur.ptr, wb.ptr, stg.ptr, ab.ptr);
                                    else                               ok_b = kt->solve_strip_64_u32(&pl, in_ptrs.data(), 16u, bad_sl, d_cur.ptr, wb.ptr, stg.ptr, ab.ptr);
                                    WH3_REQUIRE(!ok_b);
                                }
                            }
                            {
                                Wh3SparseStripPlanT<ColIdx> pl_bad = pl;
                                std::vector<uint64_t> qb_tamper = pack_bits({0x3ULL, 0x0ULL}, q_chk, q);
                                pl_bad.Q_bot_panels = qb_tamper.data();
                                pkt_slab.ptr[static_cast<size_t>(p0) * 128u + 16u + 5u] ^= 0x40u;
                                for (const auto* kt : tables) {
                                    bool ok_t = true;
                                    if constexpr (sizeof(ColIdx) == 2) ok_t = kt->solve_strip_64_u16(&pl_bad, in_ptrs.data(), 16u, 64u, d_cur.ptr, wb.ptr, stg.ptr, ab.ptr);
                                    else                               ok_t = kt->solve_strip_64_u32(&pl_bad, in_ptrs.data(), 16u, 64u, d_cur.ptr, wb.ptr, stg.ptr, ab.ptr);
                                    WH3_REQUIRE(!ok_t);
                                }
                                pkt_slab.ptr[static_cast<size_t>(p0) * 128u + 16u + 5u] ^= 0x40u;
                            }
                            {
                                std::vector<ColIdx> piv5(p0 * 5u);
                                for (uint32_t r = 0u; r < p0; ++r) {
                                    for (uint32_t j = 0u; j < 4u; ++j) piv5[r * 5u + j] = piv4[r * 4u + j];
                                    piv5[r * 5u + 4u] = static_cast<ColIdx>(p0 + ((r + 4u) % u));
                                }
                                std::vector<ColIdx> res6(4u * 6u);
                                for (uint32_t j = 0u; j < 4u; ++j) {
                                    for (uint32_t k = 0u; k < 5u; ++k) res6[j * 6u + k] = res5[j * 5u + k];
                                    res6[j * 6u + 5u] = static_cast<ColIdx>((j + 2u) % p0);
                                }
                                Wh3SparseStripPlanT<ColIdx> pl6 = pl;
                                pl6.max_supp_deg = 6u;
                                pl6.piv4_cols    = nullptr;
                                pl6.piv5_cols    = piv5.data();
                                pl6.rx_supp      = piv5.data();
                                pl6.res5_cols    = nullptr;
                                pl6.res6_cols    = res6.data();
                                std::vector<uint64_t> qb_z(Q_bot.size(), 0ULL);
                                pl6.Q_bot_panels = qb_z.data();
                                std::memset(d_ref.ptr, 0xCC, d_ref.len);
                                bool ok6_ref = false;
                                if constexpr (sizeof(ColIdx) == 2) ok6_ref = kref->solve_strip_64_u16(&pl6, in_ptrs.data(), 16u, 64u, d_ref.ptr, wb.ptr, stg.ptr, ab.ptr);
                                else                               ok6_ref = kref->solve_strip_64_u32(&pl6, in_ptrs.data(), 16u, 64u, d_ref.ptr, wb.ptr, stg.ptr, ab.ptr);
                                WH3_REQUIRE(ok6_ref);
                                for (const auto* kt : tables) {
                                    std::memset(d_cur.ptr, 0x5A, d_cur.len);
                                    bool ok6_cur = false;
                                    if constexpr (sizeof(ColIdx) == 2) ok6_cur = kt->solve_strip_64_u16(&pl6, in_ptrs.data(), 16u, 64u, d_cur.ptr, wb.ptr, stg.ptr, ab.ptr);
                                    else                               ok6_cur = kt->solve_strip_64_u32(&pl6, in_ptrs.data(), 16u, 64u, d_cur.ptr, wb.ptr, stg.ptr, ab.ptr);
                                    WH3_REQUIRE(ok6_cur);
                                    WH3_REQUIRE(std::memcmp(d_cur.ptr, d_ref.ptr, n * 64u) == 0);
                                }
                            }
                        }
                    }
                }
            }
        };
        test_solve_strip(uint16_t{0});
        test_solve_strip(uint32_t{0});
    }
}

// ============================================================================
// Common End-to-End Roundtrip Helper (with hot_alloc == 0 audit)
// ============================================================================

enum class DropMode {
    IID_LOSS_PCT,
    CONTIGUOUS_BURST,
    TAIL_LOSS,
    ECMP_STRIDE
};

uint32_t run_roundtrip_case(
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
    bool use_external_out = true,
    double* out_dec_ram_ratio = nullptr)
{
    const uint64_t msg_bytes = static_cast<uint64_t>(K - 1u) * S + final_S;
    AlignedBuf msg(static_cast<size_t>(msg_bytes));
    AlignedBuf out(static_cast<size_t>(K) * S);
    fill_pattern(msg.ptr, static_cast<size_t>(msg_bytes), (static_cast<uint64_t>(K) << 32u) ^ S ^ seed);
    std::memset(out.ptr, 0xCC, static_cast<size_t>(K) * S);

    WirehairV3Descriptor desc{};
    WH3_REQUIRE(wirehair_v3_descriptor_init(&desc, 0ULL, msg_bytes, S, seed) == WirehairV3_Success);

    uint8_t wire32[WIREHAIR_V3_DESCRIPTOR_BYTES];
    WH3_REQUIRE(wirehair_v3_descriptor_serialize(&desc, wire32, sizeof(wire32)) == WirehairV3_Success);
    WirehairV3Descriptor desc2{};
    WH3_REQUIRE(wirehair_v3_descriptor_validate(wire32, sizeof(wire32), &desc2) == WirehairV3_Success);

    WirehairV3EncoderOptions eopts{};

    eopts.isa_override    = enc_isa;
    if (opt_exec) eopts.exec = *opt_exec;

    WirehairV3DecoderOptions dopts{};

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
    const WirehairV3Regime exp_reg = (K <= 58368u) ? WirehairV3Regime_Pc16 : WirehairV3Regime_Pc32;
    WH3_REQUIRE(ereq.regime == exp_reg && dreq.regime == exp_reg);
    if (out_dec_ram_ratio != nullptr) {
        *out_dec_ram_ratio = static_cast<double>(msg_bytes + dreq.arena_bytes) / static_cast<double>(msg_bytes);
    }

    AlignedBuf earena(static_cast<size_t>(ereq.arena_bytes));
    AlignedBuf darena(static_cast<size_t>(dreq.arena_bytes));
    AlignedBuf pkt(S);

#ifndef WH3_TEST_SANITIZED
    const uint64_t alloc_before = g_hot_alloc_count.load(std::memory_order_seq_cst);
    g_track_hot_alloc.store(true, std::memory_order_seq_cst);
#endif

    WirehairV3Encoder* enc = nullptr;
    WirehairV3Decoder* dec = nullptr;
    WH3_REQUIRE(wirehair_v3_encoder_init(&desc2, msg.ptr, &eopts, earena.ptr, earena.len, &enc) == WirehairV3_Success);
    WH3_REQUIRE(wirehair_v3_decoder_init(&desc2, &dopts, darena.ptr, darena.len, &dec) == WirehairV3_Success);

    uint64_t rng = (static_cast<uint64_t>(seed) << 1u) | 1ULL;
    const uint32_t burst_start = (K > 10u) ? ((K / 5u) + 3u) : 0u;
    const uint32_t burst_end   = burst_start + param;
    const uint32_t tail_keep   = (param < K) ? (K - param) : 0u;

    uint32_t accepted = 0u;
    const uint32_t target_before_try = K + extra_ovh;
    bool solved = false;
    uint32_t cur_id = 0u;

    while (!solved) {
        uint32_t pid = cur_id++;
        if (pid >= K && id_offset > 0u) pid += id_offset;
        bool drop = false;
        if (mode == DropMode::IID_LOSS_PCT) {
            WH3_REQUIRE(param < 100u);
            drop = next_bounded_u32(rng, 100u) < param;
        } else if (mode == DropMode::CONTIGUOUS_BURST) {
            drop = (pid >= burst_start && pid < burst_end);
        } else if (mode == DropMode::TAIL_LOSS) {
            drop = (pid >= tail_keep && pid < K);
        } else {
            const uint32_t st = (param >= 2u) ? param : 2u;
            drop = ((pid % st) >= (st / 2u));
        }
        if (drop) continue;

        uint32_t plen = 0u;
        WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, pid, pkt.ptr, S, &plen) == WirehairV3_Success);
        uint32_t slot = 0u, cap = 0u;
        void* sbuf = nullptr;
        WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &slot, &sbuf, &cap) == WirehairV3_Success);
        WH3_REQUIRE(cap >= plen);
        std::memcpy(sbuf, pkt.ptr, plen);
        WirehairV3Result r = wirehair_v3_decoder_commit_slot(dec, slot, pid, plen);
        if (r == WirehairV3_Success) { solved = true; break; }
        WH3_REQUIRE(r == WirehairV3_NeedMore);
        ++accepted;

        if (accepted >= target_before_try) {
            r = wirehair_v3_decoder_try_decode(dec);
            if (r == WirehairV3_Success) { solved = true; break; }
            WH3_REQUIRE(r == WirehairV3_NeedMore);
            WH3_REQUIRE(accepted < K + 12u);
        }
    }

    uint64_t rec_bytes = 0ULL;
    WH3_REQUIRE(wirehair_v3_decoder_recover(dec, out.ptr, static_cast<uint64_t>(K) * S, &rec_bytes) == WirehairV3_Success);
    WH3_REQUIRE(rec_bytes == msg_bytes);

#ifndef WH3_TEST_SANITIZED
    g_track_hot_alloc.store(false, std::memory_order_seq_cst);
    g_hot_alloc_checks_run.fetch_add(1ULL, std::memory_order_relaxed);
    const uint64_t alloc_after = g_hot_alloc_count.load(std::memory_order_seq_cst);
    if (alloc_after != alloc_before) {
        std::fprintf(stderr, "HOT ALLOC VIOLATION (K=%u S=%u mt=%d): alloc_delta=%llu\n",
                     K, S, (opt_exec != nullptr) ? 1 : 0,
                     static_cast<unsigned long long>(alloc_after - alloc_before));
        std::abort();
    }
#endif

    if (std::memcmp(msg.ptr, out.ptr, static_cast<size_t>(msg_bytes)) != 0) {
        size_t first_bad = 0u;
        while (first_bad < static_cast<size_t>(msg_bytes) && msg.ptr[first_bad] == out.ptr[first_bad]) ++first_bad;
        std::fprintf(stderr, "MISMATCH run_roundtrip_case: K=%u S=%u final_S=%u mode=%d param=%u seed=0x%x mt=%d ext=%d first_bad_byte=%zu (blk=%zu off=%zu got=0x%02x exp=0x%02x)\n",
                     K, S, final_S, static_cast<int>(mode), param, seed, (opt_exec != nullptr) ? 1 : 0, use_external_out ? 1 : 0,
                     first_bad, first_bad / S, first_bad % S, out.ptr[first_bad], msg.ptr[first_bad]);
        std::abort();
    }
    return (accepted > K) ? (accepted - K) : 0u;
}

// ============================================================================
// Suite [2/12]: Descriptor, Options, Input Snapshot, Duplicate/Conflict
// ============================================================================
void test_descriptor_and_edge_contracts() {
    std::printf("[2/12] Descriptor, Options, Bounds (K=2..262144), Input Snapshot & Conflict Contracts...\n");
    // P2A-P0-13: wh3_lane_split MUST NOT underflow uint32_t for S in 0..6!
    for (uint32_t small_s = 0u; small_s <= 6u; ++small_s) {
        uint32_t nl = 0xDEADBEEFu, tb = 0xDEADBEEFu;
        wirehair::v3::wh3_split_sparse_lanes(small_s, nl, tb);
        WH3_REQUIRE(nl == 0u && tb == small_s);
    }
    WirehairV3Descriptor d{};
    WH3_REQUIRE(wirehair_v3_descriptor_init(nullptr, 0, 100, 16, 1) == WirehairV3_InvalidInput);
    WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0, 12, 6, 1) == WirehairV3_InvalidSize);
    WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0, 7, 7, 1) == WirehairV3_InvalidSize); // K = 1
    WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0, static_cast<uint64_t>(262145u) * 64u, 64, 1) == WirehairV3_InvalidSize);
    WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0xDEADULL, 100, 16, 1) == WirehairV3_UnsupportedProfile);
    WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0x5748563332303236ULL, 100, 16, 1) == WirehairV3_UnsupportedProfile);
    WH3_REQUIRE(wirehair_v3_plan_requirements(0x5748563332303236ULL, 16u, 0u, nullptr, nullptr) == WirehairV3_InvalidInput);
    {
        WirehairV3PlanRequirements preq_bad{};
        WH3_REQUIRE(wirehair_v3_plan_requirements(0x5748563332303236ULL, 16u, 0u, nullptr, &preq_bad) == WirehairV3_UnsupportedProfile);
    }
    WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0, 14, 7, 42) == WirehairV3_Success);

    uint8_t b32[32];
    WH3_REQUIRE(wirehair_v3_descriptor_serialize(&d, b32, 31) == WirehairV3_BufferTooSmall);
    WH3_REQUIRE(wirehair_v3_descriptor_serialize(&d, b32, 32) == WirehairV3_Success);
    b32[0] = 'X';
    WH3_REQUIRE(wirehair_v3_descriptor_validate(b32, 32, nullptr) == WirehairV3_InvalidInput);
    b32[0] = 'W';
    b32[4] = 99u; // bad encoding_version
    WH3_REQUIRE(wirehair_v3_descriptor_validate(b32, 32, nullptr) == WirehairV3_UnsupportedVersion);
    b32[4] = WIREHAIR_V3_ENCODING_VERSION;
    WH3_REQUIRE(wirehair_v3_descriptor_validate(b32, 32, nullptr) == WirehairV3_Success);

    // Reject invalid ISA values and unaligned arenas.
    WirehairV3Descriptor d300{};
    WH3_REQUIRE(wirehair_v3_descriptor_init(&d300, 0, 300u * 64u, 64u, 777u) == WirehairV3_Success);
    WirehairV3Requirements ereq{}, dreq{};
    {
        WirehairV3EncoderOptions bad_eo{};
        bad_eo.isa_override = static_cast<WirehairV3IsaOverride>(UINT32_MAX);
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&d300, &bad_eo, &ereq) == WirehairV3_InvalidInput);
    }
    WH3_REQUIRE(wirehair_v3_encoder_requirements(&d300, nullptr, &ereq) == WirehairV3_Success);
    WH3_REQUIRE(wirehair_v3_decoder_requirements(&d300, nullptr, &dreq) == WirehairV3_Success);
    AlignedBuf msg(300u * 64u), earena(ereq.arena_bytes + 64u), darena(dreq.arena_bytes + 64u), pkt(64u), bad_pkt(64u), out(300u * 64u);
    fill_pattern(msg.ptr, 300u * 64u, 999ULL);

    // Unaligned arena checks (+1, +7, +32)
    WirehairV3Encoder* enc = nullptr;
    WirehairV3Decoder* dec = nullptr;
    for (size_t mis : {size_t(1u), size_t(7u), size_t(32u)}) {
        WH3_REQUIRE(wirehair_v3_encoder_init(&d300, msg.ptr, nullptr, earena.ptr + mis, ereq.arena_bytes, &enc) == WirehairV3_UnalignedArena);
        WH3_REQUIRE(wirehair_v3_decoder_init(&d300, nullptr, darena.ptr + mis, dreq.arena_bytes, &dec) == WirehairV3_UnalignedArena);
    }

    {
        AlignedBuf msg_work(300u * 64u);
        std::memcpy(msg_work.ptr, msg.ptr, msg_work.len);
        WirehairV3EncoderOptions eopts{};

        WH3_REQUIRE(wirehair_v3_encoder_requirements(&d300, &eopts, &ereq) == WirehairV3_Success);
        AlignedBuf ea_p(ereq.arena_bytes);
        WH3_REQUIRE(wirehair_v3_encoder_init(&d300, msg_work.ptr, &eopts, ea_p.ptr, ea_p.len, &enc) == WirehairV3_Success);
        std::memset(msg_work.ptr, 0xFF, msg_work.len);
        uint32_t plen = 0u;
        WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, 0u, pkt.ptr, 64u, &plen) == WirehairV3_Success);
        WH3_REQUIRE(plen == 64u && std::memcmp(pkt.ptr, msg.ptr, 64u) == 0);
    }

    WH3_REQUIRE(wirehair_v3_encoder_init(&d300, msg.ptr, nullptr, earena.ptr, ereq.arena_bytes, &enc) == WirehairV3_Success);
    WH3_REQUIRE(wirehair_v3_decoder_init(&d300, nullptr, darena.ptr, dreq.arena_bytes, &dec) == WirehairV3_Success);
    uint32_t plen = 0u;
    WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, 0u, pkt.ptr, 64u, &plen) == WirehairV3_Success);
    WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, 0u, pkt.ptr, 64u) == WirehairV3_NeedMore);
    WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, 0u, pkt.ptr, 64u) == WirehairV3_NeedMore);
    std::memcpy(bad_pkt.ptr, pkt.ptr, 64u); bad_pkt.ptr[0] ^= 0x01u;
    WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, 0u, bad_pkt.ptr, 64u) == WirehairV3_DuplicateConflict);

    WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, 305u, pkt.ptr, 64u, &plen) == WirehairV3_Success);
    WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, 305u, pkt.ptr, 64u) == WirehairV3_NeedMore);
    WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, 305u, pkt.ptr, 64u) == WirehairV3_NeedMore);
    std::memcpy(bad_pkt.ptr, pkt.ptr, 64u); bad_pkt.ptr[7] ^= 0x80u;
    WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, 305u, bad_pkt.ptr, 64u) == WirehairV3_DuplicateConflict);

    for (uint32_t id = 1u; id < 600u; ++id) {
        if (id == 5u) continue;
        WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, id, pkt.ptr, 64u, &plen) == WirehairV3_Success);
        const WirehairV3Result rr = wirehair_v3_decoder_push_packet(dec, id, pkt.ptr, 64u);
        if (rr == WirehairV3_Success) break;
        WH3_REQUIRE(rr == WirehairV3_NeedMore);
    }
    WH3_REQUIRE(wirehair_v3_decoder_recover_block(dec, 5u, pkt.ptr, 64u, &plen) == WirehairV3_Success);
    WH3_REQUIRE(std::memcmp(pkt.ptr, msg.ptr + 5u * 64u, 64u) == 0);
    uint64_t rec_len = 0ULL;
    WH3_REQUIRE(wirehair_v3_decoder_recover(dec, out.ptr, 300u * 64u, &rec_len) == WirehairV3_Success);
    WH3_REQUIRE(rec_len == 300u * 64u && std::memcmp(out.ptr, msg.ptr, 300u * 64u) == 0);

    for (uint32_t id : {305u, UINT32_MAX}) {
        WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, id, pkt.ptr, 64, nullptr) == WirehairV3_Success);
        for (auto expected : {WirehairV3_Success, WirehairV3_DuplicateConflict}) {
            if (expected == WirehairV3_DuplicateConflict) pkt.ptr[63] ^= 1;
            WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, id, pkt.ptr, 64) == expected);
            uint32_t sl, cap;
            void* dst;
            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl, &dst, &cap) == WirehairV3_Success);
            std::memcpy(dst, pkt.ptr, 64);
            WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, sl, id, 64) == expected);
        }
    }

    // Pc32 source poison verification
    {
        constexpr uint32_t K32 = 60001u, S32 = 64u;
        WirehairV3Descriptor d32{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&d32, 0ULL, static_cast<uint64_t>(K32) * S32, S32, 0xD260001u) == WirehairV3_Success);
        WirehairV3Requirements er32{};
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&d32, nullptr, &er32) == WirehairV3_Success);
        WH3_REQUIRE(er32.regime == WirehairV3Regime_Pc32);
        AlignedBuf msg32(static_cast<size_t>(K32) * S32), ea32(er32.arena_bytes), s0_ref(S32), r0_ref(S32), s0_det(S32), r0_det(S32);
        fill_pattern(msg32.ptr, msg32.len, 0x77760001ULL);
        WirehairV3Encoder* enc32 = nullptr;
        WH3_REQUIRE(wirehair_v3_encoder_init(&d32, msg32.ptr, nullptr, ea32.ptr, ea32.len, &enc32) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc32, 0u, s0_ref.ptr, S32, &plen) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc32, K32, r0_ref.ptr, S32, &plen) == WirehairV3_Success);
        std::memset(msg32.ptr, 0xFF, msg32.len);
        WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc32, 0u, s0_det.ptr, S32, &plen) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc32, K32, r0_det.ptr, S32, &plen) == WirehairV3_Success);
        WH3_REQUIRE(std::memcmp(s0_ref.ptr, s0_det.ptr, S32) == 0);
        WH3_REQUIRE(std::memcmp(r0_ref.ptr, r0_det.ptr, S32) == 0);
    }

    // ------------------------------------------------------------------------
    // Pass #1 Dedicated Bug & Security Regression Witnesses (BUG-01..BUG-31)
    // ------------------------------------------------------------------------
    std::printf("      [Pass #1 Regressions] BUG-01, BUG-02, BUG-03/14/ROLLBACK-04, BUG-04, BUG-12..18, BUG-29..31...\n");

    // BUG-31: S in {0..6} MUST cleanly return WirehairV3_InvalidSize
    for (uint32_t bad_s = 0u; bad_s <= 6u; ++bad_s) {
        WirehairV3Descriptor dx{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&dx, 0ULL, 1024ULL, bad_s, 1u) == WirehairV3_InvalidSize);
    }

    // BUG-01: K=64, S=7, max_extra_repairs=240 (q_chk > 192 S-TAIL check overrun witness!)
    {
        constexpr uint32_t K1 = 64u, S1 = 7u, kExtraCap = 240u, kFeedExtra = 230u;
        const uint64_t mb1 = static_cast<uint64_t>(K1) * S1;
        WirehairV3Descriptor d1{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&d1, 0ULL, mb1, S1, 0xB0601u) == WirehairV3_Success);
        AlignedBuf msg1(static_cast<size_t>(mb1)), ext1(static_cast<size_t>(mb1)), ext1_snap(static_cast<size_t>(mb1)), pkt1(S1);
        fill_pattern(msg1.ptr, msg1.len, 0xB0601ULL);
        WirehairV3Requirements er1{}, dr1{};
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&d1, nullptr, &er1) == WirehairV3_Success);
        WirehairV3DecoderOptions do1{};

        do1.max_extra_repairs = kExtraCap;
        do1.external_output_buf = ext1.ptr; do1.external_output_bytes = mb1;
        WH3_REQUIRE(wirehair_v3_decoder_requirements(&d1, &do1, &dr1) == WirehairV3_Success);

        AlignedBuf ea1(static_cast<size_t>(er1.arena_bytes));
        AlignedBuf da1_guard(static_cast<size_t>(dr1.arena_bytes) + 128u);
        std::memset(da1_guard.ptr, 0xA5, da1_guard.len);
        uint8_t* da1_exact = da1_guard.ptr + 64u;
        WirehairV3Encoder* enc1 = nullptr;
        WH3_REQUIRE(wirehair_v3_encoder_init(&d1, msg1.ptr, nullptr, ea1.ptr, ea1.len, &enc1) == WirehairV3_Success);

        for (bool corrupt_extra : {false, true}) {
            std::memset(da1_guard.ptr, 0xA5, da1_guard.len);
            std::memset(ext1.ptr, 0x3C, ext1.len);
            WirehairV3Decoder* dec1 = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_init(&d1, &do1, da1_exact, static_cast<size_t>(dr1.arena_bytes), &dec1) == WirehairV3_Success);
            // Skip systematic 0..9, feed systematic 10..63 (54) + 240 repairs (64..303) = K + 230 packets (q_chk >= 198 > 192!)
            uint32_t fed = 0u;
            for (uint32_t pid = 10u; fed < K1 + kFeedExtra; ++pid) {
                uint32_t p1len = 0u;
                WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc1, pid, pkt1.ptr, S1, &p1len) == WirehairV3_Success);
                if (corrupt_extra && fed + 1u == K1 + kFeedExtra) pkt1.ptr[3] ^= 0x5Au;
                uint32_t sl = 0u, cap = 0u; void* sp = nullptr;
                WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec1, &sl, &sp, &cap) == WirehairV3_Success);
                std::memcpy(sp, pkt1.ptr, p1len);
                WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec1, sl, pid, p1len) == WirehairV3_NeedMore);
                ++fed;
            }
            std::memcpy(ext1_snap.ptr, ext1.ptr, ext1.len);
            const WirehairV3Result tr = wirehair_v3_decoder_try_decode(dec1);
            if (!corrupt_extra) {
                WH3_REQUIRE(tr == WirehairV3_Success);
                WH3_REQUIRE(std::memcmp(ext1.ptr, msg1.ptr, msg1.len) == 0);
            } else {
                WH3_REQUIRE(tr == WirehairV3_CorruptPayload);
                WH3_REQUIRE(std::memcmp(ext1.ptr, ext1_snap.ptr, ext1.len) == 0);
            }
            for (size_t g = 0u; g < 64u; ++g) {
                WH3_REQUIRE(da1_guard.ptr[g] == 0xA5u && da1_exact[dr1.arena_bytes + g] == 0xA5u);
            }
        }
    }

    // BUG-02: Poisoned non-zero (0xA5) arenas BEFORE encoder_init & decoder_init (pencil_panels->valid canary!)
    for (uint32_t K2 : {4u, 64u, 256u}) {
        for (uint32_t S2 : {13u, 1408u}) {
            const uint64_t mb2 = static_cast<uint64_t>(K2) * S2;
            WirehairV3Descriptor d2{};
            WH3_REQUIRE(wirehair_v3_descriptor_init(&d2, 0ULL, mb2, S2, 0xB0602u ^ K2 ^ S2) == WirehairV3_Success);
            WirehairV3Requirements er2{}, dr2{};
            WH3_REQUIRE(wirehair_v3_encoder_requirements(&d2, nullptr, &er2) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&d2, nullptr, &dr2) == WirehairV3_Success);
            AlignedBuf msg2(static_cast<size_t>(mb2)), out2(static_cast<size_t>(mb2)), pkt2(S2);
            AlignedBuf ea2(static_cast<size_t>(er2.arena_bytes)), da2(static_cast<size_t>(dr2.arena_bytes));
            fill_pattern(msg2.ptr, msg2.len, 0xB0602ULL ^ K2);
            std::memset(ea2.ptr, 0xA5, ea2.len);
            std::memset(da2.ptr, 0xA5, da2.len);
            WirehairV3Encoder* enc2 = nullptr;
            WirehairV3Decoder* dec2 = nullptr;
            WH3_REQUIRE(wirehair_v3_encoder_init(&d2, msg2.ptr, nullptr, ea2.ptr, ea2.len, &enc2) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_init(&d2, nullptr, da2.ptr, da2.len, &dec2) == WirehairV3_Success);
            bool ok2 = false;
            for (uint32_t pid = 1u; pid < K2 + 16u; ++pid) {
                uint32_t p2len = 0u;
                WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc2, pid, pkt2.ptr, S2, &p2len) == WirehairV3_Success);
                const WirehairV3Result rr = wirehair_v3_decoder_push_packet(dec2, pid, pkt2.ptr, p2len);
                if (rr == WirehairV3_Success) { ok2 = true; break; }
                WH3_REQUIRE(rr == WirehairV3_NeedMore);
            }
            WH3_REQUIRE(ok2);
            uint64_t rb2 = 0ULL;
            WH3_REQUIRE(wirehair_v3_decoder_recover(dec2, out2.ptr, mb2, &rb2) == WirehairV3_Success);
            WH3_REQUIRE(rb2 == mb2 && std::memcmp(out2.ptr, msg2.ptr, msg2.len) == 0);
        }
    }

    // BUG-03 + BUG-14 + ROLLBACK-04: Multi-strip (S=1408) & S-TAIL (S=1415) corrupt repair failing strip>=1 / S-TAIL
    // with displaced reserved systematic slots -> 100% byte-identical external_output_buf preservation!
    for (uint32_t S3 : {1408u, 1415u}) {
        constexpr uint32_t K3 = 64u, kEx3 = 4u;
        const uint64_t mb3 = static_cast<uint64_t>(K3) * S3;
        WirehairV3Descriptor d3{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&d3, 0ULL, mb3, S3, 0xB0603u ^ S3) == WirehairV3_Success);
        AlignedBuf msg3(static_cast<size_t>(mb3)), ext3(static_cast<size_t>(mb3)), snap3(static_cast<size_t>(mb3)), pkt3(S3);
        fill_pattern(msg3.ptr, msg3.len, 0xB0603ULL ^ S3);
        std::memset(ext3.ptr, 0x7E, ext3.len);

        WirehairV3DecoderOptions do3{};

        do3.max_extra_repairs = kEx3;
        do3.external_output_buf = ext3.ptr; do3.external_output_bytes = mb3;
        WirehairV3Requirements er3{}, dr3{};
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&d3, nullptr, &er3) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_requirements(&d3, &do3, &dr3) == WirehairV3_Success);
        AlignedBuf ea3(static_cast<size_t>(er3.arena_bytes)), da3(static_cast<size_t>(dr3.arena_bytes));
        WirehairV3Encoder* enc3 = nullptr;
        WirehairV3Decoder* dec3 = nullptr;
        WH3_REQUIRE(wirehair_v3_encoder_init(&d3, msg3.ptr, nullptr, ea3.ptr, ea3.len, &enc3) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_init(&d3, &do3, da3.ptr, da3.len, &dec3) == WirehairV3_Success);

        // Force displaced systematic packet K3-1 parked in slot K3-2
        uint32_t slex[kEx3]{}, sl_km1 = 0u, sl_km2 = 0u, cap3 = 0u;
        void *ptmp = nullptr, *p_km1 = nullptr, *p_km2 = nullptr;
        for (uint32_t i = 0u; i < kEx3; ++i) WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec3, &slex[i], &ptmp, &cap3) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec3, &sl_km1, &p_km1, &cap3) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec3, &sl_km2, &p_km2, &cap3) == WirehairV3_Success);
        WH3_REQUIRE(sl_km1 == K3 - 1u && sl_km2 == K3 - 2u);
        uint32_t p3len = 0u;
        WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc3, K3 - 1u, p_km2, S3, &p3len) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec3, sl_km2, K3 - 1u, S3) == WirehairV3_NeedMore);
        for (uint32_t i = 0u; i < kEx3; ++i) WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec3, slex[i], K3 + 900u, S3 - 1u) == WirehairV3_InvalidSize);
        WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec3, sl_km1, K3 + 901u, S3 - 1u) == WirehairV3_InvalidSize);

        // Commit systematic 0..K3-3 (K3-2 packets; total committed = K3-1) -> NeedMore must NOT mutate ext3!
        for (uint32_t id = 0u; id < K3 - 2u; ++id) {
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc3, id, pkt3.ptr, S3, &p3len) == WirehairV3_Success);
            uint32_t sl = 0u; void* sp = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec3, &sl, &sp, &cap3) == WirehairV3_Success);
            std::memcpy(sp, pkt3.ptr, S3);
            WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec3, sl, id, S3) == WirehairV3_NeedMore);
        }
        std::memcpy(snap3.ptr, ext3.ptr, ext3.len);
        WH3_REQUIRE(wirehair_v3_decoder_try_decode(dec3) == WirehairV3_NeedMore);
        WH3_REQUIRE(std::memcmp(ext3.ptr, snap3.ptr, ext3.len) == 0);

        // Commit 1 valid repair (K3) + 1 corrupted repair (K3+1) corrupting strip 1 (S=1408) or S-TAIL (S=1415)!
        for (uint32_t r = 0u; r < 2u; ++r) {
            WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc3, K3 + r, pkt3.ptr, S3, &p3len) == WirehairV3_Success);
            if (r == 1u) {
                const size_t bad_off = (S3 == 1408u) ? (64u + 13u) : (1408u + 3u);
                pkt3.ptr[bad_off] ^= 0x01u;
            }
            uint32_t sl = 0u; void* sp = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec3, &sl, &sp, &cap3) == WirehairV3_Success);
            std::memcpy(sp, pkt3.ptr, S3);
            WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec3, sl, K3 + r, S3) == WirehairV3_NeedMore);
        }
        std::memcpy(snap3.ptr, ext3.ptr, ext3.len);
        WH3_REQUIRE(wirehair_v3_decoder_try_decode(dec3) == WirehairV3_CorruptPayload);
        WH3_REQUIRE(std::memcmp(ext3.ptr, snap3.ptr, ext3.len) == 0);
    }

    // BUG-04: K=2, S=64 outstanding reserved slot 1 + in-place recover -> NotReady, then conflict caught!
    {
        constexpr uint32_t K4 = 2u, S4 = 64u, kEx4 = 4u;
        const uint64_t mb4 = static_cast<uint64_t>(K4) * S4;
        WirehairV3Descriptor d4{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&d4, 0ULL, mb4, S4, 0xB0604u) == WirehairV3_Success);
        AlignedBuf msg4(static_cast<size_t>(mb4)), ext4(static_cast<size_t>(mb4)), disj4(static_cast<size_t>(mb4)), pkt4(S4);
        fill_pattern(msg4.ptr, msg4.len, 0xB0604ULL);
        WirehairV3DecoderOptions do4{};

        do4.max_extra_repairs = kEx4;
        do4.external_output_buf = ext4.ptr; do4.external_output_bytes = mb4;
        WirehairV3Requirements er4{}, dr4{};
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&d4, nullptr, &er4) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_requirements(&d4, &do4, &dr4) == WirehairV3_Success);
        AlignedBuf ea4(static_cast<size_t>(er4.arena_bytes)), da4(static_cast<size_t>(dr4.arena_bytes));
        WirehairV3Encoder* enc4 = nullptr;
        WirehairV3Decoder* dec4 = nullptr;
        WH3_REQUIRE(wirehair_v3_encoder_init(&d4, msg4.ptr, nullptr, ea4.ptr, ea4.len, &enc4) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_init(&d4, &do4, da4.ptr, da4.len, &dec4) == WirehairV3_Success);

        uint32_t slex[kEx4]{}, sl_1 = 0u, cap4 = 0u;
        void *ptmp = nullptr, *p_sl1 = nullptr;
        for (uint32_t i = 0u; i < kEx4; ++i) WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec4, &slex[i], &ptmp, &cap4) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec4, &sl_1, &p_sl1, &cap4) == WirehairV3_Success);
        WH3_REQUIRE(sl_1 == 1u);
        for (uint32_t i = 0u; i < kEx4; ++i) WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec4, slex[i], 99u, S4 - 1u) == WirehairV3_InvalidSize);

        uint32_t p4len = 0u;
        WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc4, 0u, pkt4.ptr, S4, &p4len) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec4, 0u, pkt4.ptr, S4) == WirehairV3_NeedMore);
        // Pre-write a CONFLICTING copy of packet 0 into caller's reserved slot 1 (simulating in-flight DMA)
        std::memcpy(p_sl1, pkt4.ptr, S4);
        static_cast<uint8_t*>(p_sl1)[5] ^= 0xFFu;
        bool solved4 = false;
        for (uint32_t rid = 2u; !solved4 && rid < 8u; ++rid) {
            WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc4, rid, pkt4.ptr, S4, &p4len) == WirehairV3_Success);
            const WirehairV3Result pr = wirehair_v3_decoder_push_packet(dec4, rid, pkt4.ptr, S4);
            if (pr == WirehairV3_Success) solved4 = true;
            else WH3_REQUIRE(pr == WirehairV3_NeedMore);
        }
        WH3_REQUIRE(solved4);
        uint64_t rb4 = 0ULL; uint32_t bl4 = 0u;
        // Overlapping external_output_buf while slot 1 is still reserved MUST return WirehairV3_NotReady!
        WH3_REQUIRE(wirehair_v3_decoder_recover(dec4, ext4.ptr, mb4, &rb4) == WirehairV3_NotReady);
        WH3_REQUIRE(wirehair_v3_decoder_recover_block(dec4, 1u, ext4.ptr + S4, S4, &bl4) == WirehairV3_NotReady);
        // Disjoint buffer recovery MUST still succeed!
        WH3_REQUIRE(wirehair_v3_decoder_recover(dec4, disj4.ptr, mb4, &rb4) == WirehairV3_Success);
        WH3_REQUIRE(rb4 == mb4 && std::memcmp(disj4.ptr, msg4.ptr, msg4.len) == 0);
        // Now committing conflicting packet 0 on reserved slot 1 MUST catch WirehairV3_DuplicateConflict!
        WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec4, sl_1, 0u, S4) == WirehairV3_DuplicateConflict);
        // After slot 1 is released (reserved_sys_count == 0), in-place recover succeeds and ext4 matches msg4!
        WH3_REQUIRE(wirehair_v3_decoder_recover(dec4, ext4.ptr, mb4, &rb4) == WirehairV3_Success);
        WH3_REQUIRE(rb4 == mb4 && std::memcmp(ext4.ptr, msg4.ptr, msg4.len) == 0);
    }

    // BUG-12 (self-alias push_packet), BUG-13 (live-arena overlap & slot_out==buf_cap_out),
    // BUG-15 (invalid WirehairV3Exec), arena-owned input,
    // BUG-18 (unaligned arena_bytes), BUG-29 (L0 completion with displaced_count>0),
    // BUG-30 (recover_block block_id>=K checked before !decoded_ready)
    {
        constexpr uint32_t K5 = 8u, S5 = 64u;
        const uint64_t mb5 = static_cast<uint64_t>(K5) * S5;
        WirehairV3Descriptor d5{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&d5, 0ULL, mb5, S5, 0xB0615u) == WirehairV3_Success);

        // BUG-15: WirehairV3Exec validation
        auto dummy_pfor = [](void*, uint32_t n, WirehairV3TaskFn fn, void* c) {
            for (uint32_t i = 0u; i < n; ++i) fn(c, i);
        };
        WirehairV3Requirements rtmp{};
        {
            WirehairV3EncoderOptions eo{};

            eo.exec.parallel_for = nullptr; eo.exec.max_workers = 0u;
            WH3_REQUIRE(wirehair_v3_encoder_requirements(&d5, &eo, &rtmp) == WirehairV3_Success);
            eo.exec.max_workers = 1u;
            WH3_REQUIRE(wirehair_v3_encoder_requirements(&d5, &eo, &rtmp) == WirehairV3_Success);
            eo.exec.max_workers = 2u;
            WH3_REQUIRE(wirehair_v3_encoder_requirements(&d5, &eo, &rtmp) == WirehairV3_InvalidInput);
            eo.exec.parallel_for = dummy_pfor; eo.exec.max_workers = 0u;
            WH3_REQUIRE(wirehair_v3_encoder_requirements(&d5, &eo, &rtmp) == WirehairV3_InvalidInput);
            eo.exec.max_workers = 64u;
            WH3_REQUIRE(wirehair_v3_encoder_requirements(&d5, &eo, &rtmp) == WirehairV3_InvalidInput);
        }
        {
            WirehairV3DecoderOptions dox{};

            dox.exec.parallel_for = nullptr; dox.exec.max_workers = 2u;
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&d5, &dox, &rtmp) == WirehairV3_InvalidInput);
            dox.exec.parallel_for = dummy_pfor; dox.exec.max_workers = 0u;
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&d5, &dox, &rtmp) == WirehairV3_InvalidInput);
            dox.exec.max_workers = 64u;
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&d5, &dox, &rtmp) == WirehairV3_InvalidInput);
        }

        AlignedBuf msg5(static_cast<size_t>(mb5)), pkt5(S5);
        fill_pattern(msg5.ptr, msg5.len, 0xB0616ULL);
        {
            WirehairV3EncoderOptions eo{};

            WirehairV3Requirements er5{};
            WH3_REQUIRE(wirehair_v3_encoder_requirements(&d5, &eo, &er5) == WirehairV3_Success);
            // BUG-18: also test unaligned caller arena_bytes (+ 13u)!
            AlignedBuf ea5(static_cast<size_t>(er5.arena_bytes) + 64u);
            WirehairV3Encoder* enc5 = nullptr;
            WH3_REQUIRE(wirehair_v3_encoder_init(&d5, msg5.ptr, &eo, ea5.ptr, static_cast<size_t>(er5.arena_bytes) + 13u, &enc5) == WirehairV3_Success);
            // BUG-13: writable output overlapping live encoder arena -> InvalidInput!
            uint32_t p5len = 0u;
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc5, 0u, ea5.ptr + 64u, S5, &p5len) == WirehairV3_InvalidInput);
            WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc5, K5, ea5.ptr + 64u, S5, &p5len) == WirehairV3_InvalidInput);
            uint32_t bids5[2] = {K5, K5 + 1u};
            WH3_REQUIRE(wirehair_v3_encoder_emit_repairs(enc5, bids5, 2u, ea5.ptr + 64u, S5) == WirehairV3_InvalidInput);
        }

        // BUG-13: descriptor stored inside encoder arena (snapshot before init!)
        {
            WirehairV3Requirements er5{};
            WH3_REQUIRE(wirehair_v3_encoder_requirements(&d5, nullptr, &er5) == WirehairV3_Success);
            AlignedBuf ea5(static_cast<size_t>(er5.arena_bytes));
            std::memcpy(ea5.ptr, &d5, sizeof(d5));
            const auto* d_in_arena = reinterpret_cast<const WirehairV3Descriptor*>(ea5.ptr);
            WirehairV3Encoder* enc5 = nullptr;
            WH3_REQUIRE(wirehair_v3_encoder_init(d_in_arena, msg5.ptr, nullptr, ea5.ptr, ea5.len, &enc5) == WirehairV3_Success);
            uint32_t p5len = 0u;
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc5, 0u, pkt5.ptr, S5, &p5len) == WirehairV3_Success);
            WH3_REQUIRE(p5len == S5 && std::memcmp(pkt5.ptr, msg5.ptr, S5) == 0);
        }

        // BUG-12 + BUG-13 + BUG-18 + BUG-29 + BUG-30 on Decoder
        {
            WirehairV3Requirements er5{}, dr5{};
            WH3_REQUIRE(wirehair_v3_encoder_requirements(&d5, nullptr, &er5) == WirehairV3_Success);
            AlignedBuf ea5(static_cast<size_t>(er5.arena_bytes)), ext5(static_cast<size_t>(mb5));
            WirehairV3Encoder* enc5 = nullptr;
            WH3_REQUIRE(wirehair_v3_encoder_init(&d5, msg5.ptr, nullptr, ea5.ptr, ea5.len, &enc5) == WirehairV3_Success);

            WirehairV3DecoderOptions do5{};

            do5.max_extra_repairs = 4u;
            do5.external_output_buf = ext5.ptr; do5.external_output_bytes = mb5;
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&d5, &do5, &dr5) == WirehairV3_Success);
            AlignedBuf da5(static_cast<size_t>(dr5.arena_bytes) + 64u);

            // BUG-13: external_output_buf overlapping decoder arena -> InvalidInput!
            {
                WirehairV3DecoderOptions do_bad = do5;
                do_bad.external_output_buf = da5.ptr + 128u;
                WirehairV3Decoder* dbad = nullptr;
                WH3_REQUIRE(wirehair_v3_decoder_init(&d5, &do_bad, da5.ptr, static_cast<size_t>(dr5.arena_bytes), &dbad) == WirehairV3_InvalidInput);
            }

            // BUG-18: unaligned arena_bytes (+ 13u) on decoder_init!
            WirehairV3Decoder* dec5 = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_init(&d5, &do5, da5.ptr, static_cast<size_t>(dr5.arena_bytes) + 13u, &dec5) == WirehairV3_Success);

            // BUG-30: recover_block block_id >= K MUST return InvalidInput BEFORE !decoded_ready (NotReady)!
            uint32_t bl5 = 0u;
            WH3_REQUIRE(wirehair_v3_decoder_recover_block(dec5, 0u, pkt5.ptr, S5, &bl5) == WirehairV3_NotReady);
            WH3_REQUIRE(wirehair_v3_decoder_recover_block(dec5, K5, pkt5.ptr, S5, &bl5) == WirehairV3_InvalidInput);
            WH3_REQUIRE(wirehair_v3_decoder_recover_block(dec5, 0xFFFFFFFFu, pkt5.ptr, S5, &bl5) == WirehairV3_InvalidInput);

            // BUG-13: reserve_slot with slot_out == buf_capacity_out -> InvalidInput!
            uint32_t alias_u32 = 0u; void* p5 = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec5, &alias_u32, &p5, &alias_u32) == WirehairV3_InvalidInput);

            // BUG-12: push_packet self-alias (packet_data == slot_buf) + BUG-29 (L0 completion with displaced_count > 0!)
            uint32_t slex[4]{}, sl_7 = 0u, sl_6 = 0u, cap5 = 0u;
            void *ptmp = nullptr, *p_7 = nullptr, *p_6 = nullptr;
            for (uint32_t i = 0u; i < 4u; ++i) WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec5, &slex[i], &ptmp, &cap5) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec5, &sl_7, &p_7, &cap5) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec5, &sl_6, &p_6, &cap5) == WirehairV3_Success);
            WH3_REQUIRE(sl_7 == 7u && sl_6 == 6u);
            // Commit systematic 7 into displaced slot 6!
            uint32_t p5len = 0u;
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc5, 7u, p_6, S5, &p5len) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec5, sl_6, 7u, S5) == WirehairV3_NeedMore);
            for (uint32_t i = 0u; i < 4u; ++i) WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec5, slex[i], 99u, S5 - 1u) == WirehairV3_InvalidSize);

            // BUG-12: probe next free slot (extra slot), release it, write valid packet 0 directly into it, and push_packet(self)!
            uint32_t sl_probe = 0u; void* p_probe = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec5, &sl_probe, &p_probe, &cap5) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec5, sl_probe, 99u, S5 - 1u) == WirehairV3_InvalidSize);
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc5, 0u, p_probe, S5, &p5len) == WirehairV3_Success);
            const std::vector<uint8_t> before(da5.ptr, da5.ptr + da5.len);
            const std::vector<uint8_t> output(ext5.ptr, ext5.ptr + ext5.len);
            for (const void* alias : {p_probe, static_cast<void*>(da5.ptr), static_cast<void*>(ext5.ptr + 1)}) {
                WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec5, 0u, alias, S5) == WirehairV3_InvalidInput);
                WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec5, K5, alias, S5) == WirehairV3_InvalidInput);
            }
            WH3_REQUIRE(std::memcmp(da5.ptr, before.data(), da5.len) == 0);
            WH3_REQUIRE(std::memcmp(ext5.ptr, output.data(), ext5.len) == 0);
            WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec5, 0u, msg5.ptr, S5) == WirehairV3_NeedMore);

            // Push systematic 1..5
            for (uint32_t id = 1u; id <= 5u; ++id) {
                WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc5, id, pkt5.ptr, S5, &p5len) == WirehairV3_Success);
                WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec5, id, pkt5.ptr, S5) == WirehairV3_NeedMore);
            }
            // BUG-29: commit final systematic packet 6 into slot 7 while displaced_count > 0 -> immediate WirehairV3_Success!
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc5, 6u, p_7, S5, &p5len) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec5, sl_7, 6u, S5) == WirehairV3_Success);
            WH3_REQUIRE(std::memcmp(ext5.ptr, msg5.ptr, msg5.len) == 0);

            // BUG-13: decoder recover/recover_block overlapping live decoder arena -> InvalidInput!
            uint64_t rb5 = 0ULL;
            WH3_REQUIRE(wirehair_v3_decoder_recover(dec5, da5.ptr + 64u, mb5, &rb5) == WirehairV3_InvalidInput);
            WH3_REQUIRE(wirehair_v3_decoder_recover_block(dec5, 0u, da5.ptr + 64u, S5, &bl5) == WirehairV3_InvalidInput);
        }
    }

    // P1-15: Freeze tiny-block (K = 2, seed = 0) 2-word Lehmer LDPC column weights (`w1 >> 63` selects c0 vs c0+1).
    {
        using namespace wirehair::v3;
        Wh3PcParams pm2{};
        WH3_REQUIRE(wh3_get_pc_params(2u, &pm2));
        WH3_REQUIRE(pm2.c0 == 9u && pm2.c1 == 1u);
        const Wh3KernelTable* kt0 = select_wh3_kernels(static_cast<uint32_t>(WirehairV3Isa_Scalar));
        Wh3PrfKeys keys2{};
        wh3_derive_prf_keys_konly(WIREHAIR_V3_PROFILE_DEFAULT, 0u, 2u, *kt0, &keys2);
        std::vector<uint32_t> poff(pm2.s + 1u, 0u);
        std::vector<uint16_t> pcols(static_cast<size_t>(pm2.n) * (pm2.c0 + pm2.c1), 0u);
        std::vector<uint8_t>  tcoords(static_cast<size_t>(pm2.n) * 3u, 0u);
        std::vector<Wh3Tag96> tagR(static_cast<size_t>(pm2.tag_dim) * pm2.tag_m, {0ULL, 0ULL});
        const size_t scr_bytes = wh3_build_precode_scratch_bytes(pm2, false);
        AlignedBuf scr(scr_bytes > 0u ? scr_bytes : 64u);
        uint32_t nnz = 0u;
        WH3_REQUIRE(wh3_build_precode_and_tags_u16(
            pm2, keys2, *kt0, poff.data(), pcols.data(), &nnz, tcoords.data(), tagR.data(), scr.ptr, scr.len));
        std::vector<uint32_t> col_deg(pm2.n, 0u);
        for (uint32_t idx = 0u; idx < nnz; ++idx) {
            WH3_REQUIRE(pcols[idx] < pm2.n);
            ++col_deg[pcols[idx]];
        }
        for (uint32_t c = 0u; c < pm2.n; ++c) {
            WH3_REQUIRE(col_deg[c] == 9u || col_deg[c] == 10u);
        }
        // Column 3 specifically has w0 bit63 == 1 and w1 bit63 == 0, so weight MUST be 9 (c0), not 10!
        WH3_REQUIRE(col_deg[3] == 9u);
    }

    // P1-02..P1-06: C API aliasing rejections + > 1,024 shuffled emit_repairs positive & overlap checks!
    {
        constexpr uint32_t K = 16u, S = 64u;
        const uint64_t mb = static_cast<uint64_t>(K) * S;
        AlignedBuf msg(static_cast<size_t>(mb));
        fill_pattern(msg.ptr, msg.len, 0xA11A5ULL);
        uint8_t msg_head_copy[16];
        std::memcpy(msg_head_copy, msg.ptr, sizeof(msg_head_copy));

        WirehairV3Descriptor d{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0ULL, mb, S, 0x7171u) == WirehairV3_Success);
        WirehairV3PlanOptions pop{};

        WirehairV3EncoderOptions eop{};

        WirehairV3DecoderOptions dop{};

        // P1-03: req_out overlapping options / descriptor / plan_arena
        WH3_REQUIRE(wirehair_v3_plan_requirements(0ULL, K, 0x7171u, &pop,
            reinterpret_cast<WirehairV3PlanRequirements*>(&pop)) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&d, &eop,
            reinterpret_cast<WirehairV3Requirements*>(&d)) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&d, &eop,
            reinterpret_cast<WirehairV3Requirements*>(&eop)) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_decoder_requirements(&d, &dop,
            reinterpret_cast<WirehairV3Requirements*>(&d)) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_decoder_requirements(&d, &dop,
            reinterpret_cast<WirehairV3Requirements*>(&dop)) == WirehairV3_InvalidInput);

        WirehairV3PlanRequirements preq{};
        WirehairV3Requirements ereq{}, pe_req{};
        WH3_REQUIRE(wirehair_v3_plan_requirements(0ULL, K, 0x7171u, &pop, &preq) == WirehairV3_Success);
        AlignedBuf pa(static_cast<size_t>(preq.arena_bytes));
        WirehairV3EncoderPlan* plan = nullptr;
        WH3_REQUIRE(wirehair_v3_plan_init(0ULL, K, 0x7171u, &pop, pa.ptr, pa.len, &plan) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_encoder_requirements_with_plan(plan, &d, &eop,
            reinterpret_cast<WirehairV3Requirements*>(pa.ptr)) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&d, &eop, &ereq) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_encoder_requirements_with_plan(plan, &d, &eop, &pe_req) == WirehairV3_Success);

        AlignedBuf ea(static_cast<size_t>(ereq.arena_bytes)), pea(static_cast<size_t>(pe_req.arena_bytes));
        {
            auto malformed = d;
            malformed.message_bytes = UINT64_MAX;
            auto* sentinel = reinterpret_cast<WirehairV3Encoder*>(msg.ptr);
            WH3_REQUIRE(wirehair_v3_encoder_init(&malformed, msg.ptr, nullptr, ea.ptr, ea.len, &sentinel) == WirehairV3_InvalidSize);
            WH3_REQUIRE(!sentinel);
            malformed.encoding_version++;
            sentinel = reinterpret_cast<WirehairV3Encoder*>(msg.ptr);
            WH3_REQUIRE(wirehair_v3_encoder_init_with_plan(plan, &malformed, msg.ptr, nullptr, pea.ptr, pea.len, &sentinel) == WirehairV3_UnsupportedVersion);
            WH3_REQUIRE(!sentinel);
        }
        // P1-05: encoder_out overlapping message (even when arena == nullptr or plan == nullptr!) must NOT zero message bytes!
        WH3_REQUIRE(wirehair_v3_encoder_init(&d, msg.ptr, &eop, ea.ptr, ea.len,
            reinterpret_cast<WirehairV3Encoder**>(msg.ptr)) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_encoder_init(&d, msg.ptr, &eop, nullptr, 0u,
            reinterpret_cast<WirehairV3Encoder**>(msg.ptr)) == WirehairV3_InvalidInput);
        WH3_REQUIRE(std::memcmp(msg.ptr, msg_head_copy, sizeof(msg_head_copy)) == 0);
        WH3_REQUIRE(wirehair_v3_encoder_init_with_plan(plan, &d, msg.ptr, &eop, pea.ptr, pea.len,
            reinterpret_cast<WirehairV3Encoder**>(msg.ptr)) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_encoder_init_with_plan(nullptr, &d, msg.ptr, &eop, nullptr, 0u,
            reinterpret_cast<WirehairV3Encoder**>(msg.ptr)) == WirehairV3_InvalidInput);
        WH3_REQUIRE(std::memcmp(msg.ptr, msg_head_copy, sizeof(msg_head_copy)) == 0);
        // P1-R2-04: Even with an unsupported profile_id or invalid encoding_version, encoder_out
        // aliasing message MUST fail without zeroing message bytes!
        {
            WirehairV3Descriptor d_bad_prof = d;
            d_bad_prof.profile_id = 0xDEADBEEFCAFEBABEULL;
            WH3_REQUIRE(wirehair_v3_encoder_init(&d_bad_prof, msg.ptr, &eop, ea.ptr, ea.len,
                reinterpret_cast<WirehairV3Encoder**>(msg.ptr)) == WirehairV3_InvalidInput);
            WH3_REQUIRE(std::memcmp(msg.ptr, msg_head_copy, sizeof(msg_head_copy)) == 0);
            WH3_REQUIRE(wirehair_v3_encoder_init_with_plan(plan, &d_bad_prof, msg.ptr, &eop, pea.ptr, pea.len,
                reinterpret_cast<WirehairV3Encoder**>(msg.ptr)) == WirehairV3_InvalidInput);
            WH3_REQUIRE(std::memcmp(msg.ptr, msg_head_copy, sizeof(msg_head_copy)) == 0);

            WirehairV3Requirements dreq_ovl{};
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&d, nullptr, &dreq_ovl) == WirehairV3_Success);
            AlignedBuf da_ovl(static_cast<size_t>(dreq_ovl.arena_bytes));
            AlignedBuf ext_ovl(static_cast<size_t>(K) * S);
            std::memset(ext_ovl.ptr, 0xC7, ext_ovl.len);
            WirehairV3DecoderOptions bad_dop{};

            bad_dop.external_output_buf   = ext_ovl.ptr;
            bad_dop.external_output_bytes = ext_ovl.len;
            WH3_REQUIRE(wirehair_v3_decoder_init(
                &d, &bad_dop, da_ovl.ptr, da_ovl.len,
                reinterpret_cast<WirehairV3Decoder**>(ext_ovl.ptr)) == WirehairV3_InvalidInput);
            for (size_t b = 0u; b < sizeof(WirehairV3Decoder*); ++b) {
                WH3_REQUIRE(ext_ovl.ptr[b] == 0xC7u);
            }

            // P1-R4-01: Oversized external_output_bytes with decoder_out aliasing external_output_buf
            // MUST fail (InvalidSize on ILP32, InvalidInput on LP64) BEFORE clearing *decoder_out!
            WirehairV3DecoderOptions big_ext_dop{};

            big_ext_dop.external_output_buf   = ext_ovl.ptr;
            big_ext_dop.external_output_bytes = (sizeof(size_t) < sizeof(uint64_t))
                ? (static_cast<uint64_t>(~size_t{0u}) + 1ULL)
                : ~uint64_t{0u};
            const WirehairV3Result rc_big_ovl = wirehair_v3_decoder_init(
                &d, &big_ext_dop, da_ovl.ptr, da_ovl.len,
                reinterpret_cast<WirehairV3Decoder**>(ext_ovl.ptr));
            if (sizeof(size_t) < sizeof(uint64_t)) {
                WH3_REQUIRE(rc_big_ovl == WirehairV3_InvalidSize);
            } else {
                WH3_REQUIRE(rc_big_ovl == WirehairV3_InvalidInput);
            }
            for (size_t b = 0u; b < sizeof(WirehairV3Decoder*); ++b) {
                WH3_REQUIRE(ext_ovl.ptr[b] == 0xC7u);
            }
        }

        // P1-04: Arena-resident PlanOptions / EncoderOptions with explicit Scalar override MUST preserve Scalar after placement-new!
        {
            AlignedBuf pa_sc(static_cast<size_t>(preq.arena_bytes)), pea_sc(static_cast<size_t>(pe_req.arena_bytes));
            WirehairV3PlanOptions pop_in_arena = pop;
            pop_in_arena.isa_override = WirehairV3Isa_Scalar;
            std::memcpy(pa_sc.ptr, &pop_in_arena, sizeof(pop_in_arena));
            WirehairV3EncoderPlan* plan_in_arena = nullptr;
            WH3_REQUIRE(wirehair_v3_plan_init(
                0ULL, K, 0x7171u, reinterpret_cast<const WirehairV3PlanOptions*>(pa_sc.ptr),
                pa_sc.ptr, pa_sc.len, &plan_in_arena) == WirehairV3_Success);
            const auto* p_base = reinterpret_cast<const wirehair::v3::Wh3EncoderPlanBase*>(plan_in_arena);
            WH3_REQUIRE(p_base->kernels->isa_id == static_cast<uint32_t>(WirehairV3Isa_Scalar));

            WirehairV3EncoderOptions eop_in_arena = eop;
            eop_in_arena.isa_override = WirehairV3Isa_Scalar;
            std::memcpy(pea_sc.ptr, &eop_in_arena, sizeof(eop_in_arena));
            WirehairV3Encoder* enc_in_arena = nullptr;
            WH3_REQUIRE(wirehair_v3_encoder_init_with_plan(
                plan_in_arena, &d, msg.ptr, reinterpret_cast<const WirehairV3EncoderOptions*>(pea_sc.ptr),
                pea_sc.ptr, pea_sc.len, &enc_in_arena) == WirehairV3_Success);
            const auto* e_base = reinterpret_cast<const wirehair::v3::Wh3EncoderBase*>(enc_in_arena);
            WH3_REQUIRE(e_base->kernels->isa_id == static_cast<uint32_t>(WirehairV3Isa_Scalar));
        }

        WirehairV3Encoder* enc_p = nullptr;
        WH3_REQUIRE(wirehair_v3_encoder_init_with_plan(plan, &d, msg.ptr, &eop, pea.ptr, pea.len, &enc_p) == WirehairV3_Success);

        // P1-02: emit_repairs repair_ids / repairs_out overlapping encoder or plan arena
        AlignedBuf one_pkt(S);
        uint32_t good_id = K;
        void* good_ptr = one_pkt.ptr;
        void* bad_ea_ptr = pea.ptr;
        void* bad_pa_ptr = pa.ptr;
        WH3_REQUIRE(wirehair_v3_encoder_emit_repairs(enc_p, reinterpret_cast<const uint32_t*>(pea.ptr), 1u, good_ptr, S) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_encoder_emit_repairs(enc_p, reinterpret_cast<const uint32_t*>(pa.ptr), 1u, good_ptr, S) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_encoder_emit_repairs(enc_p, &good_id, 1u, bad_ea_ptr, S) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_encoder_emit_repairs(enc_p, &good_id, 1u, bad_pa_ptr, S) == WirehairV3_InvalidInput);

        // P1-06: Positive > 1,024 non-monotone shuffled emit_repairs + negative > 1,024 duplicate overlap!
        constexpr uint32_t kBigBatch = 1025u;
        AlignedBuf flat(kBigBatch * S), single(S);
        std::vector<uint32_t> rids(kBigBatch);
        std::vector<void*> rptrs(kBigBatch);
        for (uint32_t i = 0u; i < kBigBatch; ++i) {
            const uint32_t perm = (i * 517u + 311u) % kBigBatch;
            rids[i]  = K + perm;
            rptrs[i] = flat.ptr + static_cast<size_t>(i) * S;
        }
        WH3_REQUIRE(wirehair_v3_encoder_emit_repairs(enc_p, rids.data(), kBigBatch, flat.ptr, S) == WirehairV3_Success);
        for (uint32_t idx : {0u, 1u, 511u, 512u, 1023u, 1024u}) {
            WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc_p, rids[idx], single.ptr, S, nullptr) == WirehairV3_Success);
            WH3_REQUIRE(std::memcmp(single.ptr, rptrs[idx], S) == 0);
        }
        WH3_REQUIRE(wirehair_v3_encoder_emit_repairs(enc_p, rids.data(), kBigBatch, flat.ptr, S - 1) == WirehairV3_InvalidSize);
        WH3_REQUIRE(wirehair_v3_encoder_emit_repairs(enc_p, rids.data(), kBigBatch, rids.data(), S) == WirehairV3_InvalidInput);
    }
}

// ============================================================================
// Suite [3/12]: All Unpadded Sizes (All 7 S-TAIL Widths) & 2^32 Horizon IDs
// ============================================================================
void test_unpadded_sizes_and_high_ids() {
    std::printf("[3/12] Unpadded Sizes S in {7..17, 31..33, 63..65, 1216, 1407..1409, 65535, 65536} (All S-TAIL Widths) & 2^32 IDs...\n");
    const uint32_t sizes[] = {7u, 8u, 9u, 10u, 11u, 12u, 13u, 14u, 15u, 16u, 17u, 31u, 32u, 33u, 63u, 64u, 65u, 1216u, 1407u, 1408u, 1409u, 65535u, 65536u};
    for (uint32_t S : sizes) {
        const uint32_t partial = (S > 7u) ? (S - 3u) : (S - 1u);
        run_roundtrip_case(17u,  S, partial, DropMode::IID_LOSS_PCT, 50u, 0u, 101u + S, 0u);
        run_roundtrip_case(17u,  S, S,       DropMode::IID_LOSS_PCT, 99u, 0u, 202u + S, 1000000000u);
        if (S <= 1409u) {
            run_roundtrip_case(288u, S, partial, DropMode::IID_LOSS_PCT, 50u, 0u, 404u + S, 0u);
            run_roundtrip_case(288u, S, S,       DropMode::IID_LOSS_PCT, 99u, 0u, 505u + S, 0x7FFFF000u);
        }
        if (S >= 65535u) {
            run_roundtrip_case(128u, S, partial, DropMode::IID_LOSS_PCT, 25u, 0u, 606u, 0u);
            run_roundtrip_case(128u, S, partial, DropMode::IID_LOSS_PCT, 25u, 0u, 607u, 0u);
        }
    }
}

// ============================================================================
// Suite [4/12]: Cross-ISA Bit-Exact Wire Parity (All Live ISAs)
// ============================================================================
uint64_t compute_wire_digest64(const uint8_t* data, size_t len) noexcept {
    uint64_t h = 0x243F6A8885A308D3ULL ^ static_cast<uint64_t>(len);
    for (size_t i = 0u; i < len; ++i) {
        h ^= static_cast<uint64_t>(data[i]);
        h = (h ^ (h >> 30u)) * 0xBF58476D1CE4E5B9ULL;
    }
    return h ^ (h >> 31u);
}

// P2A-P0-04: Frozen ENCODING_VERSION=1 golden cross-ISA boundary repair digests across all 10 regime boundaries.
struct GoldenBoundaryEntry { uint32_t K; uint64_t expected_digest; };
static constexpr GoldenBoundaryEntry kGoldenBoundaries[] = {
    {     2U, 0xb60fb29fa9976c31ULL},
    {    16U, 0x8a2c75da3985f271ULL},
    {    48U, 0x35dcbede87dbb424ULL},
    {    49U, 0xf530692b371ad456ULL},
    {    63U, 0x20a7bbe63aa34a52ULL},
    {    64U, 0xf47992b1a0d7865eULL},
    {   128U, 0xae50bbedd1d84f66ULL},
    {   129U, 0xa2f8c8fceea8345aULL},
    {   256U, 0x5ecc85e989720dd3ULL},
    {   512U, 0xa7811bbe43752978ULL},
    {   513U, 0x794bb15dd226a22aULL},
    {  1024U, 0x58b0762b57189da7ULL},
    {  1025U, 0x5364c21425ceb0c5ULL},
    {  2048U, 0x3954ec0948487fe2ULL},
    {  4096U, 0x9e51d01e44beb50bULL},
    {  4097U, 0x7e9a6a3d00f0eb0bULL},
    { 16384U, 0xd600d3e0ca0fac91ULL},
    { 16385U, 0x746db449f94a31ceULL},
    { 58368U, 0xbefab6791cfd95bdULL},
    { 58369U, 0x07b6ab54a9346edbULL},
    { 60000U, 0xdc80b2123c5e0fc7ULL},
    { 60001U, 0xe1eb2449884e4b5aULL},
    { 65536U, 0xf9cd76fe49b7f0e0ULL},
    {258364U, 0xfe0dcbea7befa92aULL},
    {262144U, 0x702f671df9e7cf35ULL},
};

void test_frozen_wire_golden_vectors(bool dump_only) {
    auto pairs = collect_live_isa_pairs();
    constexpr uint32_t S = 64u;
    for (const auto& gb : kGoldenBoundaries) {
        const uint64_t msg_bytes = static_cast<uint64_t>(gb.K) * S;
        AlignedBuf msg(static_cast<size_t>(msg_bytes));
        fill_pattern(msg.ptr, msg.len, 0xF00D0000ULL ^ gb.K);
        WirehairV3Descriptor desc{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&desc, 0ULL, msg_bytes, S, 0x20261216u ^ gb.K) == WirehairV3_Success);
        uint64_t scalar_digest = 0ULL;
        for (size_t idx = 0u; idx < pairs.size(); ++idx) {
            const size_t pi = idx;
            WirehairV3EncoderOptions eo{};

            eo.isa_override    = pairs[pi].ov;
            WirehairV3Requirements req{};
            WH3_REQUIRE(wirehair_v3_encoder_requirements(&desc, &eo, &req) == WirehairV3_Success);
            AlignedBuf arena(static_cast<size_t>(req.arena_bytes));
            WirehairV3Encoder* enc = nullptr;
            WH3_REQUIRE(wirehair_v3_encoder_init(&desc, msg.ptr, &eo, arena.ptr, arena.len, &enc) == WirehairV3_Success);
            uint8_t reps[4u * S];
            uint32_t ids[4] = {gb.K, gb.K + 1u, gb.K + 17u, 0xFFFFFFFFu};
            for (uint32_t r = 0u; r < 4u; ++r) {
                uint32_t plen = 0u;
                WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, ids[r], reps + r * S, S, &plen) == WirehairV3_Success);
                WH3_REQUIRE(plen == S);
            }
            const uint64_t d64 = compute_wire_digest64(reps, sizeof(reps));
            if (idx == 0u) scalar_digest = d64;
            else WH3_REQUIRE(d64 == scalar_digest);
        }
        if (dump_only) {
            std::printf("    {%6uU, 0x%016llxULL},\n", gb.K, static_cast<unsigned long long>(scalar_digest));
        } else {
            WH3_REQUIRE(gb.expected_digest != 0ULL);
            WH3_REQUIRE(scalar_digest == gb.expected_digest);
        }
    }
}

void test_cross_isa_bit_exact_parity() {
    auto pairs = collect_live_isa_pairs();
    std::printf("[4/12] Cross-ISA Bit-Exact Wire Parity (%zu distinct live ISAs, identical seeds + 21 regime boundaries)...\n",
                pairs.size());
    const struct { uint32_t K; uint32_t S; uint32_t id_base; } shapes[] = {
        {17u,    13u,   17u},
        {64u,  1407u,   64u},
        {256u, 1408u,  500u},
        {1024u,1409u, 1024u},
        {60001u, 64u, 60001u},
    };

    for (const auto& sh : shapes) {
        const uint64_t msg_bytes = static_cast<uint64_t>(sh.K) * sh.S;
        AlignedBuf msg(static_cast<size_t>(msg_bytes));
        fill_pattern(msg.ptr, static_cast<size_t>(msg_bytes), (static_cast<uint64_t>(sh.K) << 16u) ^ sh.S);

        WirehairV3Descriptor desc{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&desc, 0ULL, msg_bytes, sh.S, 0xCAFE1234u) == WirehairV3_Success);

        std::vector<uint8_t> golden(10u * sh.S);
        for (size_t idx = 0u; idx < pairs.size(); ++idx) {
            WirehairV3EncoderOptions eopts{};

            eopts.isa_override    = pairs[idx].ov;

            WirehairV3Requirements req{};
            WH3_REQUIRE(wirehair_v3_encoder_requirements(&desc, &eopts, &req) == WirehairV3_Success);
            AlignedBuf arena(static_cast<size_t>(req.arena_bytes));
            WirehairV3Encoder* enc = nullptr;
            WH3_REQUIRE(wirehair_v3_encoder_init(&desc, msg.ptr, &eopts, arena.ptr, arena.len, &enc) == WirehairV3_Success);

            std::vector<uint8_t> cur(10u * sh.S);
            WH3_REQUIRE(wirehair_v3_encoder_emit_range(enc, sh.id_base, 8u, cur.data(), sh.S) == WirehairV3_Success);
            uint32_t plen = 0u;
            WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, 0x80000000u + sh.K, cur.data() + 8u * sh.S, sh.S, &plen) == WirehairV3_Success);
            WH3_REQUIRE(plen == sh.S);
            WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, 0xFFFFFFFFu, cur.data() + 9u * sh.S, sh.S, &plen) == WirehairV3_Success);
            WH3_REQUIRE(plen == sh.S);

            if (idx == 0u) golden = cur;
            else           WH3_REQUIRE(std::memcmp(golden.data(), cur.data(), golden.size()) == 0);

            if (sh.K <= 1024u) {
                run_roundtrip_case(sh.K, sh.S, sh.S, DropMode::IID_LOSS_PCT, 50u, 0u,
                                   0xBEEF00u, sh.id_base,
                                   WirehairV3Isa_Scalar, pairs[idx].ov);
            }
        }
    }
    test_frozen_wire_golden_vectors(false);
}

// ============================================================================
// Suite [5/12]: Exhaustive K = 2 .. 262,144 Channels + Live RAM Ratio Audit
// ============================================================================
void test_full_k_range_and_ram_budget() {
    std::printf("[5/12] Exhaustive K = 2 .. 262,144 (L0/L10/L50/L99, Burst, Tail, ECMP) & RAM <= 1.095x Audit...\n");
    SimpleThreadPool pool(16u);
    WirehairV3Exec ex = pool.make_exec();

    const uint32_t ks_pc16[] = {
        2u, 3u, 4u, 5u, 7u, 8u, 16u, 32u, 48u, 49u, 64u, 128u, 129u, 130u, 137u, 192u,
        255u, 256u, 257u, 511u, 512u, 513u, 1023u, 1024u, 1025u, 2047u, 2048u, 2049u,
        4095u, 4096u, 4097u, 16384u, 32768u, 58368u
    };
    for (uint32_t K : ks_pc16) {
        std::printf("      [Pc16] K=%u ...\n", K);
        const uint32_t S = (K <= 4096u) ? 256u : 128u;
        for (uint32_t loss : {0u, 10u, 50u, 99u}) {
            run_roundtrip_case(K, S, S, DropMode::IID_LOSS_PCT, loss, 0u, 0x10000u + K * 13u + loss, 0u,
                               WirehairV3Isa_Auto, WirehairV3Isa_Auto, (K >= 4096u) ? &ex : nullptr);
        }
        // Contiguous burst (30% of K), tail loss (25% of K), and ECMP strides
        const uint32_t burst_len = std::max<uint32_t>(1u, K / 3u);
        const uint32_t tail_len  = std::max<uint32_t>(1u, K / 4u);
        run_roundtrip_case(K, 64u, 64u, DropMode::CONTIGUOUS_BURST, burst_len, 0u, 0x21000u + K, 0u,
                           WirehairV3Isa_Auto, WirehairV3Isa_Auto, (K >= 4096u) ? &ex : nullptr);
        run_roundtrip_case(K, 64u, 64u, DropMode::TAIL_LOSS, tail_len, 0u, 0x22000u + K, 0u,
                           WirehairV3Isa_Auto, WirehairV3Isa_Auto, (K >= 4096u) ? &ex : nullptr);
        for (uint32_t st : {2u, 8u, 64u, 256u}) {
            run_roundtrip_case(K, 64u, 64u, DropMode::ECMP_STRIDE, st, 0u, 0x23000u + K * 7u + st, 0u,
                               WirehairV3Isa_Auto, WirehairV3Isa_Auto, (K >= 4096u) ? &ex : nullptr);
        }
    }

    // Pc32 scaling range: K in {58369, 60000, 60001, 65536, 131072, 262144}
    for (uint32_t K : {58369u, 60000u, 60001u, 65536u, 131072u, 262144u}) {
        std::printf("      [Pc32] K=%u ...\n", K);
        const uint32_t S = (K <= 65536u) ? 128u : 64u;
        for (uint32_t loss : {0u, 10u, 50u, 99u}) {
            run_roundtrip_case(K, S, S, DropMode::IID_LOSS_PCT, loss, 0u, 0x30000u + K + loss, 0u,
                               WirehairV3Isa_Auto, WirehairV3Isa_Auto, &ex);
        }
        run_roundtrip_case(K, 64u, 64u, DropMode::CONTIGUOUS_BURST, K / 3u, 0u, 0x31000u + K, 0u,
                           WirehairV3Isa_Auto, WirehairV3Isa_Auto, &ex);
        run_roundtrip_case(K, 64u, 64u, DropMode::TAIL_LOSS, K / 4u, 0u, 0x32000u + K, 0u,
                           WirehairV3Isa_Auto, WirehairV3Isa_Auto, &ex);
        run_roundtrip_case(K, 64u, 64u, DropMode::ECMP_STRIDE, 128u, 0u, 0x33000u + K, 0u,
                           WirehairV3Isa_Auto, WirehairV3Isa_Auto, &ex);
    }

    // Exact 1T zero-copy decoder live RAM ratio audit at S = 1,408 B across K = 1,024 .. 262,144!
    for (uint32_t K : {1024u, 4096u, 16384u, 58368u, 58369u, 60000u, 65536u, 131072u, 262144u}) {
        const uint64_t msg_bytes = static_cast<uint64_t>(K) * 1408u;
        WirehairV3Descriptor d{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0ULL, msg_bytes, 1408u, 0x4A4Au) == WirehairV3_Success);
        WirehairV3DecoderOptions dopts{};

        // P0-10 & Ruling 1: Verify 1T zero-copy decoder RAM <= 1.0900x across K = 4,096..60,000 at E = 32!
        dopts.max_extra_repairs     = 32u;
        alignas(64) uint8_t dummy_ext[64] = {};
        dopts.external_output_buf   = dummy_ext;
        dopts.external_output_bytes = msg_bytes;
        WirehairV3Requirements dreq{};
        WH3_REQUIRE(wirehair_v3_decoder_requirements(&d, &dopts, &dreq) == WirehairV3_Success);
        WH3_REQUIRE(dreq.regime == ((K <= 58368u) ? WirehairV3Regime_Pc16 : WirehairV3Regime_Pc32));
        const double ram_ratio = static_cast<double>(msg_bytes + dreq.arena_bytes) / static_cast<double>(msg_bytes);
        const double max_gate  = (K >= 4096u && K <= 60000u) ? 1.0900 : ((K > 60000u) ? 1.0980 : 1.1600);
        std::printf("      1T Zero-Copy Decoder RAM (E=32) at K=%6u S=1408: arena=%8llu B  ratio=%.5fx (gate <= %.4fx)\n",
                    K, static_cast<unsigned long long>(dreq.arena_bytes), ram_ratio, max_gate);
        WH3_REQUIRE(ram_ratio <= max_gate);
    }
    // Exhaustive P0-10 gate: EVERY K in [4,096..60,000] <= 1.0900x and [60,001..262,144] <= 1.0980x at S=1408, E=32!
    {
        double max_le60k_ratio = 0.0, max_gt60k_ratio = 0.0;
        uint32_t max_le60k_k = 0u, max_gt60k_k = 0u;
        alignas(64) uint8_t dummy_ext_all[64] = {};
        for (uint32_t K = 4096u; K <= 262144u; ++K) {
            const uint64_t msg_bytes = static_cast<uint64_t>(K) * 1408u;
            WirehairV3Descriptor d{};
            WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0ULL, msg_bytes, 1408u, 0x4A4Au) == WirehairV3_Success);
            WirehairV3DecoderOptions dopts{};

            dopts.max_extra_repairs     = 32u;
            dopts.external_output_buf   = dummy_ext_all;
            dopts.external_output_bytes = msg_bytes;
            WirehairV3Requirements dreq{};
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&d, &dopts, &dreq) == WirehairV3_Success);
            WH3_REQUIRE(dreq.regime == ((K <= 58368u) ? WirehairV3Regime_Pc16 : WirehairV3Regime_Pc32));
            const double r = static_cast<double>(msg_bytes + dreq.arena_bytes) / static_cast<double>(msg_bytes);
            if (K <= 60000u) {
                WH3_REQUIRE(r <= 1.0900);
                if (r > max_le60k_ratio) { max_le60k_ratio = r; max_le60k_k = K; }
            } else {
                WH3_REQUIRE(r <= 1.0980);
                if (r > max_gt60k_ratio) { max_gt60k_ratio = r; max_gt60k_k = K; }
            }
        }
        std::printf("      Exhaustive E=32 RAM sweep (258,049 K sizes): K<=60000 max=%.6fx (K=%u <= 1.0900x), K>60000 max=%.6fx (K=%u <= 1.0980x)\n",
                    max_le60k_ratio, max_le60k_k, max_gt60k_ratio, max_gt60k_k);
    }
    // Real S=1408 full decode at K=262,144 (assert MT ratio bounded too)!
    double ratio_262k = 0.0;
    run_roundtrip_case(262144u, 1408u, 1408u, DropMode::IID_LOSS_PCT, 50u, 0u, 0x262144u, 0u,
                       WirehairV3Isa_Auto, WirehairV3Isa_Auto, &ex, true, &ratio_262k);
    // 16T MT arena includes up to 11 concurrent 18.5 MiB d_stripe workers (~1.594x); 1T K=262144 <= 1.0980x is checked above!
    WH3_REQUIRE(ratio_262k > 1.0 && ratio_262k < 1.70);
}

// ============================================================================
// Suite [6/12]: BUG-07 Concrete Witnesses + 10,000-Trial Exact-K Audit (+ --mc100k)
// ============================================================================
void verify_single_exact_k0_witness(uint32_t K, uint32_t S, uint32_t seed, uint32_t loss_pct,
                                    const std::vector<uint32_t>* force_drop = nullptr,
                                    const std::vector<uint32_t>* force_reps = nullptr) {
    const uint64_t mb = static_cast<uint64_t>(K) * S;
    WirehairV3Descriptor d{};
    WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0ULL, mb, S, seed) == WirehairV3_Success);
    AlignedBuf msg(static_cast<size_t>(mb)), out(static_cast<size_t>(mb)), pkt(S);
    fill_pattern(msg.ptr, msg.len, 0xB0607ULL ^ seed ^ K);
    WirehairV3DecoderOptions dopts{};

    dopts.max_extra_repairs = 16u;
    dopts.external_output_buf = out.ptr; dopts.external_output_bytes = mb;
    WirehairV3Requirements er{}, dr{};
    WH3_REQUIRE(wirehair_v3_encoder_requirements(&d, nullptr, &er) == WirehairV3_Success);
    WH3_REQUIRE(wirehair_v3_decoder_requirements(&d, &dopts, &dr) == WirehairV3_Success);
    AlignedBuf ea(static_cast<size_t>(er.arena_bytes)), da(static_cast<size_t>(dr.arena_bytes));
    WirehairV3Encoder* enc = nullptr;
    WirehairV3Decoder* dec = nullptr;
    WH3_REQUIRE(wirehair_v3_encoder_init(&d, msg.ptr, nullptr, ea.ptr, ea.len, &enc) == WirehairV3_Success);
    WH3_REQUIRE(wirehair_v3_decoder_init(&d, &dopts, da.ptr, da.len, &dec) == WirehairV3_Success);

    uint64_t rng = (static_cast<uint64_t>(seed) << 1u) | 1ULL;
    uint32_t fed = 0u, cur_id = 0u;
    size_t rep_cursor = 0u;
    while (fed < K) {
        uint32_t pid = 0u;
        if (cur_id < K) {
            pid = cur_id++;
            bool drop = false;
            if (force_drop != nullptr) {
                for (uint32_t fd : *force_drop) if (fd == pid) { drop = true; break; }
            }
            if (!drop && loss_pct > 0u && next_bounded_u32(rng, 100u) < loss_pct) drop = true;
            if (drop) continue;
        } else if (force_reps != nullptr && rep_cursor < force_reps->size()) {
            pid = (*force_reps)[rep_cursor++];
        } else {
            pid = cur_id++;
        }
        uint32_t plen = 0u;
        WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, pid, pkt.ptr, S, &plen) == WirehairV3_Success);
        uint32_t sl = 0u, cap = 0u; void* sp = nullptr;
        WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl, &sp, &cap) == WirehairV3_Success);
        std::memcpy(sp, pkt.ptr, plen);
        const WirehairV3Result cr = wirehair_v3_decoder_commit_slot(dec, sl, pid, plen);
        WH3_REQUIRE(cr == WirehairV3_NeedMore || cr == WirehairV3_Success);
        ++fed;
    }
    const WirehairV3Result tr = wirehair_v3_decoder_try_decode(dec);
    if (tr != WirehairV3_Success) {
        std::fprintf(stderr, "BUG-07 WITNESS FAILED exact-(K+0): K=%u S=%u seed=0x%x loss=%u res=%d (%s)\n",
                     K, S, seed, loss_pct, static_cast<int>(tr), wirehair_v3_result_string(tr));
        std::abort();
    }
    WH3_REQUIRE(std::memcmp(out.ptr, msg.ptr, msg.len) == 0);
}

double exact_binom_d(uint32_t n, uint32_t k) noexcept {
    if (k > n) return 0.0;
    if (k == 0u || k == n) return 1.0;
    double res = 1.0;
    for (uint32_t i = 1u; i <= k; ++i) {
        res = res * static_cast<double>(n - k + i) / static_cast<double>(i);
    }
    return res;
}

// 4-term leading-order analytical exact-K failure estimate (P1-R2-11 / D-06):
//   (1) pairwise duplicate packet-support collision expectation `(C(n_rep, 2) + n_rep * (K - n_rep)) * sum_c (w_c^2 / Omega_c)`,
//   (2) empty LDPC row expectation `S_LDPC * (1 - mean_c / S_LDPC)^N`,
//   (3) asymptotic random h x h binary matrix-pencil singularity estimate `(h - 1.61) * 2^-h`,
//   (4) 3D bucket-scatter rank-deficiency estimate using the rank ceiling.
// Higher-order sparse multi-row dependencies and peel-core cap overflows (`u > u_cap`) are
// measured empirically by Monte Carlo sweeps rather than proved by this 4-term model.
double compute_exact_p_lb(const wirehair::v3::Wh3PcParams& pm, uint32_t n_rep) noexcept {
    const double pairs = static_cast<double>(n_rep) *
        (0.5 * (static_cast<double>(n_rep) - 1.0) + static_cast<double>(pm.k - n_rep));
    const double w0 = static_cast<double>(pm.rule.sel_t0) / 32.0;
    const double w1 = static_cast<double>(pm.rule.sel_t1 - pm.rule.sel_t0) / 32.0;
    const double w2 = static_cast<double>(32u - pm.rule.sel_t1) / 32.0;
    double sum = 0.0;
    if (w0 > 0.0) {
        const double om0 = exact_binom_d(pm.rule.a, pm.rule.d0_a) * exact_binom_d(pm.rule.p, pm.rule.d0_p);
        sum += (w0 * w0) / om0;
    }
    if (w1 > 0.0) {
        const double om1 = exact_binom_d(pm.rule.a, pm.rule.d1_a) * exact_binom_d(pm.rule.p, pm.rule.d1_p);
        sum += (w1 * w1) / om1;
    }
    if (w2 > 0.0) {
        const double om2 = exact_binom_d(pm.rule.a, pm.rule.d2_a);
        sum += (w2 * w2) / om2;
    }
    const double mean_c   = static_cast<double>(pm.c0) +
                            ((pm.k >= 769u && pm.k <= 2048u) ? 0.25 : 0.50);
    const double p_empty  = static_cast<double>(pm.s) *
                            std::pow(1.0 - mean_c / static_cast<double>(pm.s), static_cast<double>(pm.n));
    const double p_pencil = (static_cast<double>(pm.h) - 1.61) *
                            std::ldexp(1.0, -static_cast<int>(pm.h));
    const uint32_t tag_rk = std::min(3u * pm.tag_m - 2u, pm.n - 1u);
    const double p_scat   = (tag_rk > pm.h)
        ? std::ldexp(1.0, static_cast<int>(pm.h) - static_cast<int>(tag_rk))
        : 1.0;
    return pairs * sum + p_empty + p_pencil + p_scat;
}

void test_exhaustive_pc_params_p_lb_and_monotonic() {
    uint32_t prev_n = 0u;
    double max_plb_l100 = 0.0, max_plb_l99 = 0.0;
    uint32_t worst_k100 = 0u, worst_k99 = 0u;
    for (uint32_t K = WIREHAIR_V3_MIN_BLOCKS; K <= WIREHAIR_V3_MAX_BLOCKS; ++K) {
        wirehair::v3::Wh3PcParams pm{};
        WH3_REQUIRE(wirehair::v3::wh3_get_pc_params(K, &pm));
        WH3_REQUIRE(pm.k == K && pm.n == K + pm.s + pm.h);
        WH3_REQUIRE(pm.n >= prev_n);
        prev_n = pm.n;
        WH3_REQUIRE(pm.rule.max_supp_deg >= 5u && pm.rule.max_supp_deg <= 6u);
        WH3_REQUIRE(pm.rule.draw_w > 0u && pm.rule.draw_w <= 24u);
        WH3_REQUIRE(5u + pm.rule.max_supp_deg * pm.rule.draw_w <= 128u);
        WH3_REQUIRE(pm.rule.d0_a <= pm.rule.a && pm.rule.d0_p <= pm.rule.p);
        WH3_REQUIRE(pm.rule.d1_a <= pm.rule.a && pm.rule.d1_p <= pm.rule.p);
        WH3_REQUIRE(pm.rule.d2_a <= pm.rule.a);
        WH3_REQUIRE(static_cast<uint32_t>(pm.rule.d0_a) + pm.rule.d0_p <= pm.rule.max_supp_deg);
        WH3_REQUIRE(static_cast<uint32_t>(pm.rule.d1_a) + pm.rule.d1_p <= pm.rule.max_supp_deg);
        WH3_REQUIRE(pm.rule.d2_a <= pm.rule.max_supp_deg);

        const double plb100 = compute_exact_p_lb(pm, K);
        if (K == 2u) {
            // One systematic and one repair give the same single collision pair
            // as two repairs. The tag ceiling is n - 1 = 59, below 3m - 2.
            WH3_REQUIRE(pm.n == 60u && 3u * pm.tag_m - 2u > 59u);
            WH3_REQUIRE(compute_exact_p_lb(pm, 1u) == plb100);
            WH3_REQUIRE(compute_exact_p_lb(pm, 0u) >= std::ldexp(1.0, static_cast<int>(pm.h) - 59));
        }
        const uint32_t nrep99 = K - (K / 100u);
        const double plb99  = compute_exact_p_lb(pm, nrep99);
        if (plb100 > max_plb_l100) { max_plb_l100 = plb100; worst_k100 = K; }
        if (plb99  > max_plb_l99)  { max_plb_l99  = plb99;  worst_k99  = K; }
        if (plb100 >= 8.5e-7 || plb99 >= 8.5e-7) {
            std::fprintf(stderr, "C-BUG-01 P_lb VIOLATION at K=%u: L100=%.3e L99=%.3e (limit < 8.5e-7)\n",
                         K, plb100, plb99);
            std::abort();
        }
    }
    std::printf("      Exhaustive K=2..262,144 4-term failure estimate & monotonic n(K) PASS: max L100=%.3e (K=%u), max L99=%.3e (K=%u) < 8.5e-7\n",
                max_plb_l100, worst_k100, max_plb_l99, worst_k99);
}

void test_exact_k_10000_trials(bool fast_mode) {
    const uint32_t total_trials = fast_mode ? 400u : 10000u;
    std::printf("[6/12] C-BUG-01 Exhaustive P_lb(K) + BUG-07/C-BUG-01 Witnesses + %u-Trial Exact-K Audit...\n", total_trials);

    test_exhaustive_pc_params_p_lb_and_monotonic();

    // Replay ALL concrete Stage-1 BUG-07 AND Pass #1 Carbon C-BUG-01 exact-(K+0) failure witnesses!
    {
        for (uint32_t loss : {50u, 99u}) {
            verify_single_exact_k0_witness(64u,   64u,   0x70aca3u, loss);
            verify_single_exact_k0_witness(64u,   64u,   0x717ebdu, loss);
            verify_single_exact_k0_witness(64u,   1408u, 0x703135u, loss);
            verify_single_exact_k0_witness(64u,   1408u, 0x70a748u, loss);
            verify_single_exact_k0_witness(17u,   64u,   0x728061u, loss);
            verify_single_exact_k0_witness(256u,  64u,   0x71feb4u, loss);
        }
        // P2A-P2-26: Exact 4-drop witness (loss=0, ONLY drop_40f) SEPARATELY from randomized L10 replay!
        const std::vector<uint32_t> drop_40f = {247u, 573u, 624u, 723u};
        verify_single_exact_k0_witness(1024u, 1408u, 0x40fu,  0u, &drop_40f, nullptr);
        verify_single_exact_k0_witness(1024u, 1408u, 0x40fu, 10u, &drop_40f, nullptr);
        verify_single_exact_k0_witness(1024u, 1408u, 0x40fu, 10u, nullptr,   nullptr);
        // Pencil-only Stage-1 witnesses
        const std::vector<uint32_t> d17 = {0u},  r17 = {146418u};
        const std::vector<uint32_t> d64 = {14u}, r64 = {17545u};
        const std::vector<uint32_t> d256 = {15u}, r256 = {181305u};
        verify_single_exact_k0_witness(17u,  64u,   0x20261215u, 0u, &d17,  &r17);
        verify_single_exact_k0_witness(64u,  1408u, 0x20261215u, 0u, &d64,  &r64);
        verify_single_exact_k0_witness(256u, 1408u, 0x4bu,       0u, &d256, &r256);
        // All 6 Carbon C-BUG-01 Pass #1 failure witnesses (must solve exact K+0 under Pass #2 schedule!):
        verify_single_exact_k0_witness(256u,  1408u, 0x0905db87u, 100u);
        verify_single_exact_k0_witness(256u,  1408u, 0x0907a301u, 100u);
        verify_single_exact_k0_witness(513u,  1408u, 0x090741edu,  99u);
        verify_single_exact_k0_witness(513u,  1408u, 0x0908f13eu, 100u);
        verify_single_exact_k0_witness(1025u, 1408u, 0x0908b356u, 100u);
        verify_single_exact_k0_witness(4097u, 1408u, 0x0908ad3bu,  99u);
        if (!fast_mode) {
            verify_single_exact_k0_witness(258364u, 64u, 0x258364u, 50u);
        }
        std::printf("      All Stage-1 BUG-07 & Pass #1 C-BUG-01 (6/6) witnesses PASSED at exact-(K+0)!\n");
    }

    struct TrialBucket { uint32_t K; uint32_t trials; uint32_t max_k0_fails; };
    const TrialBucket buckets[] = {
        {   64u, total_trials / 4u,         0u},
        {  256u, total_trials / 4u,         0u},
        { 1024u, total_trials / 4u,         0u},
        { 4096u, total_trials - 3u * (total_trials / 4u), 0u},
    };

    const uint32_t hw = std::thread::hardware_concurrency();
    const uint32_t n_thr = std::min<uint32_t>(16u, (hw > 0u) ? hw : 4u);

    uint64_t grand_trials = 0ULL;
    uint64_t grand_k0_fails = 0ULL;
    for (const auto& bk : buckets) {
        constexpr uint32_t S = 64u;
        const uint64_t msg_bytes = static_cast<uint64_t>(bk.K) * S;
        AlignedBuf msg(static_cast<size_t>(msg_bytes));
        fill_pattern(msg.ptr, msg.len, 0x10000ULL ^ bk.K);

        std::atomic<uint32_t> next_t{0u};
        std::atomic<uint32_t> k0_fails{0u};
        std::atomic<uint32_t> max_extra{0u};

        std::vector<std::thread> workers;
        workers.reserve(n_thr);
        for (uint32_t w = 0u; w < n_thr; ++w) {
            workers.emplace_back([&]() {
                WirehairV3Descriptor d{};
                WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0ULL, msg_bytes, S, 1u) == WirehairV3_Success);
                WirehairV3Requirements er{}, dr{};
                WH3_REQUIRE(wirehair_v3_encoder_requirements(&d, nullptr, &er) == WirehairV3_Success);
                WirehairV3DecoderOptions dopts{};

                dopts.max_extra_repairs = 16u;
                AlignedBuf out(static_cast<size_t>(msg_bytes));
                dopts.external_output_buf = out.ptr;
                dopts.external_output_bytes = msg_bytes;
                WH3_REQUIRE(wirehair_v3_decoder_requirements(&d, &dopts, &dr) == WirehairV3_Success);
                AlignedBuf ea(er.arena_bytes), da(dr.arena_bytes), pkt(S), tmsg(static_cast<size_t>(msg_bytes));

                for (;;) {
                    const uint32_t tid = next_t.fetch_add(1u, std::memory_order_relaxed);
                    if (tid >= bk.trials) break;

                    const uint32_t seed = 0x700000u + bk.K * 37u + tid;
                    const uint32_t loss = (tid & 1u) ? 99u : 50u;
                    std::memcpy(tmsg.ptr, msg.ptr, tmsg.len);
                    tmsg.ptr[0] ^= static_cast<uint8_t>((tid * 73u + 19u) & 0xFFu);
                    tmsg.ptr[tmsg.len - 1u] ^= static_cast<uint8_t>((tid * 131u + 7u) & 0xFFu);
                    std::memset(out.ptr, static_cast<int>(0xA5u ^ (tid & 0xFFu)), out.len);
                    WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0ULL, msg_bytes, S, seed) == WirehairV3_Success);
                    WirehairV3Encoder* enc = nullptr;
                    WirehairV3Decoder* dec = nullptr;
                    WH3_REQUIRE(wirehair_v3_encoder_init(&d, tmsg.ptr, nullptr, ea.ptr, ea.len, &enc) == WirehairV3_Success);
                    WH3_REQUIRE(wirehair_v3_decoder_init(&d, &dopts, da.ptr, da.len, &dec) == WirehairV3_Success);

                    uint64_t rng = (static_cast<uint64_t>(seed) << 1u) | 1ULL;
                    uint32_t fed = 0u, cur_id = 0u;
                    while (fed < bk.K) {
                        const uint32_t pid = cur_id++;
                        if (pid < bk.K && next_bounded_u32(rng, 100u) < loss) continue;
                        uint32_t plen = 0u;
                        WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, pid, pkt.ptr, S, &plen) == WirehairV3_Success);
                        uint32_t sl = 0u, cap = 0u; void* sp = nullptr;
                        WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl, &sp, &cap) == WirehairV3_Success);
                        std::memcpy(sp, pkt.ptr, plen);
                        const WirehairV3Result cr = wirehair_v3_decoder_commit_slot(dec, sl, pid, plen);
                        WH3_REQUIRE(cr == WirehairV3_NeedMore || cr == WirehairV3_Success);
                        ++fed;
                    }
                    WirehairV3Result dres = wirehair_v3_decoder_try_decode(dec);
                    uint32_t extra = 0u;
                    if (dres == WirehairV3_NeedMore) {
                        k0_fails.fetch_add(1u, std::memory_order_relaxed);
                        while (dres == WirehairV3_NeedMore && extra < 12u) {
                            const uint32_t pid = cur_id++;
                            uint32_t plen = 0u;
                            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, pid, pkt.ptr, S, &plen) == WirehairV3_Success);
                            uint32_t sl = 0u, cap = 0u; void* sp = nullptr;
                            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl, &sp, &cap) == WirehairV3_Success);
                            std::memcpy(sp, pkt.ptr, plen);
                            WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, sl, pid, plen) == WirehairV3_NeedMore);
                            ++extra;
                            dres = wirehair_v3_decoder_try_decode(dec);
                        }
                    }
                    WH3_REQUIRE(dres == WirehairV3_Success);
                    uint32_t prev_m = max_extra.load(std::memory_order_relaxed);
                    while (extra > prev_m && !max_extra.compare_exchange_weak(prev_m, extra, std::memory_order_relaxed)) {}
                    WH3_REQUIRE(std::memcmp(out.ptr, tmsg.ptr, tmsg.len) == 0);
                }
            });
        }
        for (auto& th : workers) th.join();

        const uint32_t fails = k0_fails.load();
        grand_trials   += bk.trials;
        grand_k0_fails += fails;
        const double cp95_ub = (fails == 0u) ? (1.0 - std::pow(0.05, 1.0 / static_cast<double>(bk.trials))) : 1.0;
        std::printf("      K=%5u: %u/%u exact-(K+0) PASS (k0_fails=%u, max_extra=%u, 95%% CP upper<=%.3e)\n",
                    bk.K, bk.trials - fails, bk.trials, fails, max_extra.load(), cp95_ub);
        WH3_REQUIRE(fails <= bk.max_k0_fails);
    }
    std::printf("      TOTAL: %llu/%llu exact-(K+0) decodes (total k0_fails=%llu)\n",
                static_cast<unsigned long long>(grand_trials - grand_k0_fails),
                static_cast<unsigned long long>(grand_trials),
                static_cast<unsigned long long>(grand_k0_fails));
}

// ============================================================================
// Suite [7/12]: Exact-Size Guarded Canary Arenas (arena_bytes - 1 / exact)
// ============================================================================
void test_exact_size_canary_arenas() {
    std::printf("[7/12] Exact-Size Guarded Canary Arenas (arena_bytes-1 -> BufferTooSmall, 64B 0xA5 guards)...\n");
    struct Shape { uint32_t K; uint32_t S; };
    for (Shape sh : {Shape{2u, 7u}, Shape{64u, 13u}, Shape{1024u, 65u}, Shape{60001u, 64u}, Shape{262144u, 64u}}) {
        const uint64_t msg_bytes = static_cast<uint64_t>(sh.K) * sh.S;
        WirehairV3Descriptor d{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0ULL, msg_bytes, sh.S, 0x4242u ^ sh.K) == WirehairV3_Success);
        WirehairV3Requirements er{}, dr{};
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&d, nullptr, &er) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_requirements(&d, nullptr, &dr) == WirehairV3_Success);

        AlignedBuf msg(static_cast<size_t>(msg_bytes)), pkt(sh.S);
        fill_pattern(msg.ptr, msg.len, 0x777ULL ^ sh.K);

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

        // Emit one repair & run a small solve on smaller K to make sure arena writes stay strictly in bounds
        uint32_t plen = 0u;
        WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, sh.K, pkt.ptr, sh.S, &plen) == WirehairV3_Success);
        if (sh.K <= 1024u) {
            bool solved = false;
            for (uint32_t id = 0u; id < sh.K + 8u; ++id) {
                if (id == 0u) continue;
                WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, id, pkt.ptr, sh.S, &plen) == WirehairV3_Success);
                const WirehairV3Result rr = wirehair_v3_decoder_push_packet(dec, id, pkt.ptr, plen);
                if (rr == WirehairV3_Success) { solved = true; break; }
                WH3_REQUIRE(rr == WirehairV3_NeedMore);
            }
            WH3_REQUIRE(solved);
            AlignedBuf rec_out(static_cast<size_t>(msg_bytes));
            std::memset(rec_out.ptr, 0xCC, rec_out.len);
            uint64_t rbytes = 0ULL;
            WH3_REQUIRE(wirehair_v3_decoder_recover(dec, rec_out.ptr, msg_bytes, &rbytes) == WirehairV3_Success);
            WH3_REQUIRE(rbytes == msg_bytes && std::memcmp(rec_out.ptr, msg.ptr, msg.len) == 0);
        }
        for (size_t g = 0; g < 64u; ++g) {
            WH3_REQUIRE(ea_guard.ptr[g] == 0xA5u && ea_exact[er.arena_bytes + g] == 0xA5u);
            WH3_REQUIRE(da_guard.ptr[g] == 0xA5u && da_exact[dr.arena_bytes + g] == 0xA5u);
        }
    }

    // P0-01: Explicit K = 7,168, E = 32 prevalidated decode at EXACT arena_bytes (4,816 B > 4,608 B stack threshold)!
    {
        constexpr uint32_t K = 7168u, S = 64u;
        const uint64_t mb = static_cast<uint64_t>(K) * S;
        WirehairV3Descriptor d{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0ULL, mb, S, 0x7168u) == WirehairV3_Success);
        WirehairV3DecoderOptions dop{};

        dop.max_extra_repairs = 32u;
        WirehairV3Requirements er{}, dr{};
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&d, nullptr, &er) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_requirements(&d, &dop, &dr) == WirehairV3_Success);

        AlignedBuf msg(static_cast<size_t>(mb)), pkt(S), rec_out(static_cast<size_t>(mb));
        fill_pattern(msg.ptr, msg.len, 0x7168001ULL);
        AlignedBuf ea(static_cast<size_t>(er.arena_bytes));
        AlignedBuf da_guard(static_cast<size_t>(dr.arena_bytes) + 128u);
        std::memset(da_guard.ptr, 0xA5, da_guard.len);
        uint8_t* da_exact = da_guard.ptr + 64u;
        std::memset(da_exact, 0xDE, static_cast<size_t>(dr.arena_bytes));

        WirehairV3Encoder* enc = nullptr;
        WirehairV3Decoder* dec = nullptr;
        WH3_REQUIRE(wirehair_v3_encoder_init(&d, msg.ptr, nullptr, ea.ptr, ea.len, &enc) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_init(&d, &dop, da_exact, static_cast<size_t>(dr.arena_bytes) - 1u, &dec) == WirehairV3_BufferTooSmall);
        WH3_REQUIRE(wirehair_v3_decoder_init(&d, &dop, da_exact, static_cast<size_t>(dr.arena_bytes), &dec) == WirehairV3_Success);

        // P1-R2-12: `reserve_slot` allocates the 32 extra slots (`K..K+31`) first; reserve 33 slots
        // and immediately release the 32 extra slots so `held_slot < K` forces `reserved_sys_count == 1`
        // AND enters Phase 2 `WH3_PH_SOLVE_PREVAL` (`Wh3Preval_C2S`) at K=7168, E=32!
        uint32_t extra_slots[32]{};
        for (uint32_t e = 0u; e < 32u; ++e) {
            uint32_t cap_e = 0u;
            void* buf_e = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &extra_slots[e], &buf_e, &cap_e) == WirehairV3_Success);
            WH3_REQUIRE(extra_slots[e] >= K);
        }
        uint32_t held_slot = 0u, held_cap = 0u;
        void* held_buf = nullptr;
        WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &held_slot, &held_buf, &held_cap) == WirehairV3_Success);
        WH3_REQUIRE(held_slot < K);
        for (uint32_t e = 0u; e < 32u; ++e) {
            WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, extra_slots[e], 0u, 0u) == WirehairV3_InvalidSize);
        }
        const auto* dec_base = reinterpret_cast<const wirehair::v3::Wh3DecoderBase*>(dec);
        WH3_REQUIRE(dec_base->reserved_sys_count == 1u);
        WH3_REQUIRE(dec_base->preval_stack_mode == wirehair::v3::Wh3Preval_C2S);

        for (uint32_t id = 16u; id < K + 15u; ++id) {
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, id, pkt.ptr, S, nullptr) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, id, pkt.ptr, S) == WirehairV3_NeedMore);
        }
        // Overdetermined corrupted repair check at K=7168, E=32: stage 2 extra repairs (1 valid + 1 bit-flipped)
        // via reserve/commit and verify `try_decode` runs `WH3_PH_SOLVE_PREVAL` and returns InvalidInput!
        {
            AlignedBuf da_cor(static_cast<size_t>(dr.arena_bytes) + 128u);
            std::memset(da_cor.ptr, 0xA5, da_cor.len);
            uint8_t* da_cor_exact = da_cor.ptr + 64u;
            WirehairV3Decoder* dec_cor = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_init(&d, &dop, da_cor_exact, static_cast<size_t>(dr.arena_bytes), &dec_cor) == WirehairV3_Success);
            for (uint32_t id = 16u; id < K + 15u; ++id) {
                WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, id, pkt.ptr, S, nullptr) == WirehairV3_Success);
                WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec_cor, id, pkt.ptr, S) == WirehairV3_NeedMore);
            }
            for (uint32_t ex = 0u; ex < 2u; ++ex) {
                uint32_t rs = 0u, rc_cap = 0u;
                void* rbuf = nullptr;
                WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec_cor, &rs, &rbuf, &rc_cap) == WirehairV3_Success);
                WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, K + 15u + ex, rbuf, S, nullptr) == WirehairV3_Success);
                if (ex == 1u) static_cast<uint8_t*>(rbuf)[0] ^= 0x80u;
                WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec_cor, rs, K + 15u + ex, S) == WirehairV3_NeedMore);
            }
            WH3_REQUIRE(wirehair_v3_decoder_try_decode(dec_cor) == WirehairV3_CorruptPayload);
            const auto* dec_cor_base = reinterpret_cast<const wirehair::v3::Wh3DecoderBase*>(dec_cor);
            WH3_REQUIRE(dec_cor_base->magic == wirehair::v3::WH3_DECODER_MAGIC);
            WH3_REQUIRE(!dec_cor_base->decoded_ready);
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, 16u, pkt.ptr, S, nullptr) == WirehairV3_Success);
            WH3_REQUIRE(std::memcmp(dec_cor_base->output_blocks + static_cast<size_t>(16u) * S, pkt.ptr, S) == 0);
            for (size_t g = 0u; g < 64u; ++g) {
                WH3_REQUIRE(da_cor.ptr[g] == 0xA5u && da_cor_exact[dr.arena_bytes + g] == 0xA5u);
            }
        }

        WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, K + 15u, pkt.ptr, S, nullptr) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, K + 15u, pkt.ptr, S) == WirehairV3_Success);
        // Release held systematic slot after decode and verify full message + intact 64B guard canaries!
        WH3_REQUIRE(wirehair_v3_decoder_abort_slot(dec, held_slot) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_recover(dec, rec_out.ptr, mb, nullptr) == WirehairV3_Success);
        WH3_REQUIRE(std::memcmp(rec_out.ptr, msg.ptr, msg.len) == 0);
        for (size_t g = 0u; g < 64u; ++g) {
            WH3_REQUIRE(da_guard.ptr[g] == 0xA5u && da_exact[dr.arena_bytes + g] == 0xA5u);
        }
    }
}

// ============================================================================
// Suite [8/12]: Audited63TWorkerPool Stack-Budget Audit & Starved Executors
// ============================================================================
#if !defined(WH3_TEST_SANITIZED) && (defined(__linux__) || defined(__APPLE__))
size_t stack_page_size() {
    const long page = sysconf(_SC_PAGESIZE);
    WH3_REQUIRE(page > 0);
    return static_cast<size_t>(page);
}

size_t align_stack_bytes(size_t bytes) {
    const size_t page = stack_page_size();
#if defined(_SC_THREAD_STACK_MIN)
    const long min_sc = sysconf(_SC_THREAD_STACK_MIN);
    if (min_sc > 0) {
        const size_t min_bytes = static_cast<size_t>(min_sc) + 65536u;
        if (bytes < min_bytes) {
            bytes = min_bytes;
        }
    }
#endif
#ifdef PTHREAD_STACK_MIN
    {
        const size_t min_macro = static_cast<size_t>(PTHREAD_STACK_MIN) + 65536u;
        if (bytes < min_macro) {
            bytes = min_macro;
        }
    }
#endif
    return ((bytes + page - 1u) / page) * page;
}

struct CustomStackProbeCtx {
    uintptr_t entry_sp = 0;
    void    (*body)(void*) = nullptr;
    void*     body_arg = nullptr;
};

void* custom_stack_thread_entry(void* varg) {
    auto* c = static_cast<CustomStackProbeCtx*>(varg);
    c->entry_sp = reinterpret_cast<uintptr_t>(__builtin_frame_address(0));
    if (c->body != nullptr) c->body(c->body_arg);
    return nullptr;
}

size_t measure_on_custom_pthread_stack(void (*body)(void*), void* body_arg, size_t stack_bytes = 256u * 1024u) {
    stack_bytes = align_stack_bytes(stack_bytes);
    void* stack_mem = nullptr;
    WH3_REQUIRE(posix_memalign(&stack_mem, stack_page_size(), stack_bytes) == 0 && stack_mem != nullptr);
    constexpr uint8_t kCanary = 0xA5u;
    std::memset(stack_mem, kCanary, stack_bytes);

    CustomStackProbeCtx ctx{};
    ctx.body = body; ctx.body_arg = body_arg;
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
        if (bytes[i] != kCanary) { lowest_dirty = i; break; }
    }
    std::free(stack_mem);
    return limit - lowest_dirty;
}

__attribute__((noinline))
void exercise_codec_on_preallocated_arenas(
    const WirehairV3Descriptor& desc, const uint8_t* msg,
    uint8_t* ea, size_t ea_len, uint8_t* da, size_t da_len, uint8_t* pkt, uint8_t* out)
{
    WirehairV3Encoder* enc = nullptr;
    WirehairV3Decoder* dec = nullptr;
    WH3_REQUIRE(wirehair_v3_encoder_init(&desc, msg, nullptr, ea, ea_len, &enc) == WirehairV3_Success);
    WH3_REQUIRE(wirehair_v3_decoder_init(&desc, nullptr, da, da_len, &dec) == WirehairV3_Success);
    const uint32_t K = static_cast<uint32_t>((desc.message_bytes + desc.block_bytes - 1ULL) / desc.block_bytes);
    const uint32_t S = desc.block_bytes;
    uint32_t acc = 0u;
    for (uint32_t pid = 0u; pid < K * 3u; ++pid) {
        if ((pid < K) && ((pid & 1u) == 0u)) continue;
        uint32_t plen = 0u;
        WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, pid, pkt, S, &plen) == WirehairV3_Success);
        const WirehairV3Result r = wirehair_v3_decoder_push_packet(dec, pid, pkt, plen);
        if (r == WirehairV3_Success) break;
        WH3_REQUIRE(r == WirehairV3_NeedMore);
        ++acc;
        WH3_REQUIRE(acc < K + 12u);
    }
    uint64_t rec_len = 0ULL;
    WH3_REQUIRE(wirehair_v3_decoder_recover(dec, out, desc.message_bytes, &rec_len) == WirehairV3_Success);
}

struct Audited63TWorkerPool {
    static constexpr uint32_t kWorkers        = 63u;
    static constexpr size_t   kBaseStackBytes = 128u * 1024u;
    static constexpr uint8_t  kCanary         = 0xA5u;

    struct WorkerSlot {
        Audited63TWorkerPool* owner     = nullptr;
        uint32_t              wid       = 0u;
        void*                 stack_mem = nullptr;
        pthread_t             th{};
        std::atomic<uintptr_t> entry_sp{0u};
    };

    const size_t          stack_bytes = align_stack_bytes(kBaseStackBytes);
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
            WH3_REQUIRE(posix_memalign(&slots[w].stack_mem, stack_page_size(), stack_bytes) == 0);
            std::memset(slots[w].stack_mem, kCanary, stack_bytes);
            pthread_attr_t attr;
            WH3_REQUIRE(pthread_attr_init(&attr) == 0);
            WH3_REQUIRE(pthread_attr_setstack(&attr, slots[w].stack_mem, stack_bytes) == 0);
            WH3_REQUIRE(pthread_create(&slots[w].th, &attr, worker_main, &slots[w]) == 0);
            pthread_attr_destroy(&attr);
        }
        // Wait for all canary-stack worker threads to record entry_sp before dispatching or joining.
        for (uint32_t w = 0u; w < kWorkers - 1u; ++w) {
            while (slots[w].entry_sp.load(std::memory_order_acquire) == 0u) {
                std::this_thread::yield();
            }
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
            WH3_REQUIRE(esp > base && esp <= base + stack_bytes);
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
        // Dispatch all multi-task items onto the 62 canary-stack workers so their stack
        // high-water mark and audited_worker_calls are deterministically exercised.
        while (self->done_workers.load(std::memory_order_acquire) < (kWorkers - 1u)) {
            std::this_thread::yield();
        }
    }

    WirehairV3Exec make_exec() noexcept {
        WirehairV3Exec ex{};
        ex.parallel_for = cb;
        ex.exec_ctx     = this;
        ex.max_workers  = kWorkers;
        return ex;
    }
};
#endif

void test_stack_budget_and_starved_exec() {
    std::printf("[8/12] Audited63TWorkerPool Stack Audit (<= 12,288 B Worker, < 24 KiB Caller) & Starved Exec...\n");

    // 1T sequential & 2T starved executors advertising max_workers = 16 across Pc16 & Pc32
    {
        WirehairV3Exec seq_ex{};
        seq_ex.max_workers  = 16u;
        seq_ex.parallel_for = [](void*, uint32_t n, WirehairV3TaskFn fn, void* c) {
            for (uint32_t i = 0u; i < n; ++i) fn(c, i);
        };
        SimpleThreadPool pool2(2u);
        WirehairV3Exec starved_ex = pool2.make_exec();
        starved_ex.max_workers = 16u;

        for (uint32_t K : {1024u, 60001u}) {
            run_roundtrip_case(K, 128u, 128u, DropMode::IID_LOSS_PCT, 50u, 0u, 0x5E0100u ^ K, 0u,
                               WirehairV3Isa_Auto, WirehairV3Isa_Auto, &seq_ex, true);
            run_roundtrip_case(K, 128u, 128u, DropMode::IID_LOSS_PCT, 50u, 0u, 0x5E0200u ^ K, 0u,
                               WirehairV3Isa_Auto, WirehairV3Isa_Auto, &starved_ex, false);
        }
    }

#if !defined(WH3_TEST_SANITIZED) && (defined(__linux__) || defined(__APPLE__))
    const size_t baseline_ovh = measure_on_custom_pthread_stack([](void*) {}, nullptr);
    struct ProbeShape { uint32_t K; uint32_t S; uint32_t seed; };
    size_t max_caller_used = 0u;
    for (ProbeShape ps : {ProbeShape{64u, 1407u, 0x6666u},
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
            const WirehairV3Descriptor* d; const uint8_t* msg;
            uint8_t* ea; size_t ea_len; uint8_t* da; size_t da_len; uint8_t* pkt; uint8_t* out;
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

        auto run_mt_shape = [&](uint32_t K, uint32_t S) {
            const uint64_t msg_bytes = static_cast<uint64_t>(K) * S;
            WirehairV3Descriptor d{};
            WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0ULL, msg_bytes, S, 0x6363u ^ K) == WirehairV3_Success);
            WirehairV3EncoderOptions eo{};

            eo.exec            = ex63;

            AlignedBuf msg(static_cast<size_t>(msg_bytes)), ext_out(static_cast<size_t>(msg_bytes));
            fill_pattern(msg.ptr, msg.len, 0x6300ULL ^ K);

            WirehairV3DecoderOptions dopts{};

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

            constexpr uint32_t kBatch = 256u;
            AlignedBuf batch_slab(static_cast<size_t>(kBatch) * S);
            const uint64_t calls_before_emit = pool63.audited_worker_calls.load(std::memory_order_relaxed);
            WH3_REQUIRE(wirehair_v3_encoder_emit_range(enc, K, kBatch, batch_slab.ptr, S) == WirehairV3_Success);
            WH3_REQUIRE(pool63.audited_worker_calls.load(std::memory_order_relaxed) > calls_before_emit);

            WirehairV3Decoder* dec = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_init(&d, &dopts, da.ptr, da.len, &dec) == WirehairV3_Success);
            AlignedBuf pkt(S);
            uint32_t fed = 0u;
            for (uint32_t id = 0u; fed < K; ++id) {
                if (id < K && (id & 1u) == 0u) continue;
                uint32_t plen = 0u;
                WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, id, pkt.ptr, S, &plen) == WirehairV3_Success);
                uint32_t sl = 0u, cap = 0u; void* sp = nullptr;
                WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl, &sp, &cap) == WirehairV3_Success);
                std::memcpy(sp, pkt.ptr, plen);
                WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, sl, id, plen) == WirehairV3_NeedMore);
                ++fed;
            }
            const uint64_t calls_before_dec = pool63.audited_worker_calls.load(std::memory_order_relaxed);
            WirehairV3Result drs = wirehair_v3_decoder_try_decode(dec);
            uint32_t extra = K + K;
            while (drs == WirehairV3_NeedMore) {
                const uint32_t pid = extra++;
                uint32_t plen = 0u;
                WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, pid, pkt.ptr, S, &plen) == WirehairV3_Success);
                uint32_t sl = 0u, cap = 0u; void* sp = nullptr;
                WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl, &sp, &cap) == WirehairV3_Success);
                std::memcpy(sp, pkt.ptr, plen);
                WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, sl, pid, plen) == WirehairV3_NeedMore);
                drs = wirehair_v3_decoder_try_decode(dec);
            }
            WH3_REQUIRE(drs == WirehairV3_Success);
            if (S >= 1408u) {
                WH3_REQUIRE(pool63.audited_worker_calls.load(std::memory_order_relaxed) > calls_before_dec);
            }
            WH3_REQUIRE(std::memcmp(ext_out.ptr, msg.ptr, msg.len) == 0);
        };

        run_mt_shape(64u,    1408u);
        run_mt_shape(1024u,  1408u);
        run_mt_shape(4096u,  1408u);
        run_mt_shape(60001u, 1408u);
        run_mt_shape(262144u, 128u);
        max_worker_raw = pool63.join_and_max_worker_stack();
    }
    const size_t max_worker_net = (max_worker_raw > worker_baseline) ? (max_worker_raw - worker_baseline) : max_worker_raw;
    std::printf("      Measured 63T worker stack high-water: net=%zu B raw=%zu B (gate <= 12,288 B)\n",
                max_worker_net, max_worker_raw);
    WH3_REQUIRE(max_worker_net <= 12288u);
#else
    std::printf("      Sanitizer or non-POSIX build — skipping raw stack canary probe.\n");
#endif
}

// ============================================================================
// Suite [9/12]: Receive FSM Torture (UINT32_MAX, Post-Decode Guard, 100-Dup Recycling, 32-Deep Async Ring)
// ============================================================================
void test_receive_fsm_and_async_ring() {
    std::printf("[9/12] Receive FSM: UINT32_MAX, Post-Decode Guard, 100-Dup Recycling & 32-Deep Async Ring...\n");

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
        WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, 0xFFFFFFFFu, pkt.ptr, S) == WirehairV3_NeedMore);
        WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, 0xFFFFFFFFu, pkt.ptr, S) == WirehairV3_NeedMore);
        std::memcpy(bad.ptr, pkt.ptr, S); bad.ptr[13] ^= 0x5Au;
        WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, 0xFFFFFFFFu, bad.ptr, S) == WirehairV3_DuplicateConflict);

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

        for (uint32_t sys_id : {0u, 1u}) {
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, sys_id, pkt.ptr, S, &plen) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, sys_id, pkt.ptr, S) == WirehairV3_Success);
            std::memcpy(bad.ptr, pkt.ptr, S); bad.ptr[0] ^= 0xFFu;
            WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, sys_id, bad.ptr, S) == WirehairV3_DuplicateConflict);

            uint32_t sl = 0u, cap = 0u; void* sbuf = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl, &sbuf, &cap) == WirehairV3_Success);
            std::memcpy(sbuf, pkt.ptr, S);
            WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, sl, sys_id, S) == WirehairV3_Success);

            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl, &sbuf, &cap) == WirehairV3_Success);
            std::memcpy(sbuf, bad.ptr, S);
            WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, sl, sys_id, S) == WirehairV3_DuplicateConflict);
        }
        std::memset(out.ptr, 0, static_cast<size_t>(K) * S);
        WH3_REQUIRE(wirehair_v3_decoder_recover(dec, out.ptr, static_cast<uint64_t>(K) * S, &rlen) == WirehairV3_Success);
        WH3_REQUIRE(std::memcmp(msg.ptr, out.ptr, static_cast<size_t>(K) * S) == 0);
    }

    // 100 duplicate & malformed repair deliveries + full-pool duplicate pre-check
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
            uint32_t sl = 0u, cap = 0u; void* sbuf = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl, &sbuf, &cap) == WirehairV3_Success);
            std::memcpy(sbuf, pkt.ptr, S);
            if ((it & 1u) == 0u) WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, sl, K + 7u, S) == WirehairV3_NeedMore);
            else                 WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, sl, K + 7u, S - 1u) == WirehairV3_InvalidSize);
        }

        std::vector<uint32_t> held_slots;
        for (;;) {
            uint32_t sl = 0u, cap = 0u; void* sbuf = nullptr;
            const WirehairV3Result r = wirehair_v3_decoder_reserve_slot(dec, &sl, &sbuf, &cap);
            if (r == WirehairV3_PoolFull) break;
            WH3_REQUIRE(r == WirehairV3_Success);
            held_slots.push_back(sl);
        }
        WH3_REQUIRE(held_slots.size() == (K + 16u) - 1u);
        WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, K + 7u, pkt.ptr, S) == WirehairV3_NeedMore);
        std::memcpy(bad.ptr, pkt.ptr, S); bad.ptr[2] ^= 0x42u;
        WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, K + 7u, bad.ptr, S) == WirehairV3_DuplicateConflict);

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

    // 32-deep pre-reserved async receive ring
    for (uint32_t K : {64u, 288u}) {
        constexpr uint32_t S = 96u, RING_DEPTH = 32u;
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

        std::vector<uint32_t> stream_ids;
        for (uint32_t i = 0; i < K; ++i) {
            const uint32_t rev_sys = (K - 1u) - i;
            stream_ids.push_back((rev_sys < 4u) ? (K + rev_sys) : rev_sys);
        }
        uint32_t head = 0u;
        for (size_t idx = 0; idx < stream_ids.size(); ++idx) {
            const uint32_t pid = stream_ids[idx];
            uint32_t plen = 0u;
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, pid, ring_bufs[head], S, &plen) == WirehairV3_Success);
            const WirehairV3Result cr = wirehair_v3_decoder_commit_slot(dec, ring_slots[head], pid, plen);
            WH3_REQUIRE(cr == WirehairV3_NeedMore || cr == WirehairV3_Success);
            uint32_t cap = 0u;
            if ((idx + 1u) + RING_DEPTH <= K + 16u) {
                WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &ring_slots[head], &ring_bufs[head], &cap) == WirehairV3_Success);
            } else {
                WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &ring_slots[head], &ring_bufs[head], &cap) == WirehairV3_PoolFull);
            }
            head = (head + 1u) % RING_DEPTH;
        }
        WirehairV3Result dres = wirehair_v3_decoder_try_decode(dec);
        uint32_t extra = K + 100u;
        AlignedBuf pkt(S);
        while (dres == WirehairV3_NeedMore) {
            uint32_t plen = 0u;
            WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, extra, pkt.ptr, S, &plen) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, ring_slots[head], extra, S - 1u) == WirehairV3_InvalidSize);
            dres = wirehair_v3_decoder_push_packet(dec, extra, pkt.ptr, S);
            ++extra;
            head = (head + 1u) % RING_DEPTH;
        }
        WH3_REQUIRE(dres == WirehairV3_Success);
        uint64_t rlen = 0ULL;
        WH3_REQUIRE(wirehair_v3_decoder_recover(dec, out.ptr, static_cast<uint64_t>(K) * S, &rlen) == WirehairV3_Success);
        WH3_REQUIRE(std::memcmp(msg.ptr, out.ptr, static_cast<size_t>(K) * S) == 0);
    }

    // Monotonic repair-ID torture: inc -> dec -> dup -> inc -> UINT32_MAX -> lower -> conflicting dup + same-arena re-init!
    {
        constexpr uint32_t K = 32u, S = 64u;
        const uint64_t mb = static_cast<uint64_t>(K) * S;
        WirehairV3Descriptor d{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0ULL, mb, S, 0x9F50u) == WirehairV3_Success);
        WirehairV3Requirements er{}, dr{};
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&d, nullptr, &er) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_requirements(&d, nullptr, &dr) == WirehairV3_Success);
        AlignedBuf msg(mb), ea(er.arena_bytes), da(dr.arena_bytes), pkt(S), out(mb);
        fill_pattern(msg.ptr, msg.len, 0x9F5000ULL ^ 0x1234ULL);
        WirehairV3Encoder* enc = nullptr;
        WH3_REQUIRE(wirehair_v3_encoder_init(&d, msg.ptr, nullptr, ea.ptr, ea.len, &enc) == WirehairV3_Success);

        for (int pass = 0; pass < 2; ++pass) {
            WirehairV3Decoder* dec = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_init(&d, nullptr, da.ptr, da.len, &dec) == WirehairV3_Success);
            const uint32_t seq[] = {K + 10u, K + 20u, K + 5u, K + 20u, K + 30u, 0xFFFFFFFFu, K + 10u, K + 7u};
            for (uint32_t rid : seq) {
                uint32_t pl = 0u;
                WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, rid, pkt.ptr, S, &pl) == WirehairV3_Success);
                WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, rid, pkt.ptr, pl) == WirehairV3_NeedMore);
            }
            // Conflicting duplicate on K + 5u (lower than UINT32_MAX!) MUST be rejected with CorruptPacket!
            {
                uint32_t pl = 0u;
                WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, K + 5u, pkt.ptr, S, &pl) == WirehairV3_Success);
                pkt.ptr[0] ^= 0x01u;
                WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, K + 5u, pkt.ptr, pl) == WirehairV3_DuplicateConflict);
            }
            bool solved = false;
            for (uint32_t id = 0u; id < K + 64u; ++id) {
                if (id < 6u) continue;
                if (id == K + 5u || id == K + 7u || id == K + 10u || id == K + 20u || id == K + 30u) continue;
                uint32_t pl = 0u;
                WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, id, pkt.ptr, S, &pl) == WirehairV3_Success);
                const WirehairV3Result pr = wirehair_v3_decoder_push_packet(dec, id, pkt.ptr, pl);
                if (pr == WirehairV3_Success) { solved = true; break; }
                WH3_REQUIRE(pr == WirehairV3_NeedMore);
            }
            WH3_REQUIRE(solved);
            uint64_t rl = 0ULL;
            std::memset(out.ptr, 0xAA, out.len);
            WH3_REQUIRE(wirehair_v3_decoder_recover(dec, out.ptr, mb, &rl) == WirehairV3_Success);
            WH3_REQUIRE(rl == mb && std::memcmp(out.ptr, msg.ptr, msg.len) == 0);
        }
    }
}

// ============================================================================
// Suite [10/12]: Zero-Copy external_output_buf Slot-Backup & Aliasing Torture
// ============================================================================
void test_zero_copy_slot_backup_and_aliasing() {
    std::printf("[10/12] Zero-Copy external_output_buf Slot-Backup, Displaced Swap, In-Place Recover & Aliasing...\n");

    for (uint32_t K : {4u, 64u, 288u, 60001u}) {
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

        // Case A (P2A-P2-09): Saturate all `max_extra_repairs` extra slots, solve with 0 held reservations ->
        // finalize_post_decode_slots releases non-backup extra slots so `extra_cap` post-decode reserves SUCCEED,
        // and only the `(extra_cap + 1)`-th concurrent reserve returns PoolFull!
        {
            const uint32_t extra_cap = (K == 4u) ? 2u : 4u;
            AlignedBuf ext_out(static_cast<size_t>(msg_bytes));
            WirehairV3DecoderOptions dopts{};

            dopts.max_extra_repairs = extra_cap;
            dopts.external_output_buf = ext_out.ptr; dopts.external_output_bytes = msg_bytes;
            WirehairV3Requirements dr{};
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&d, &dopts, &dr) == WirehairV3_Success);
            AlignedBuf da(dr.arena_bytes);
            WirehairV3Decoder* dec = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_init(&d, &dopts, da.ptr, da.len, &dec) == WirehairV3_Success);

            for (uint32_t r = 0u; r < extra_cap; ++r) {
                uint32_t plen = 0u;
                WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, K + r, pkt.ptr, S, &plen) == WirehairV3_Success);
                WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, K + r, pkt.ptr, plen) == WirehairV3_NeedMore);
            }
            bool solved = false;
            for (uint32_t id = extra_cap; !solved && id < K + 16u; ++id) {
                if (id >= K && id < K + extra_cap) continue;
                uint32_t plen = 0u;
                WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, id, pkt.ptr, S, &plen) == WirehairV3_Success);
                const WirehairV3Result pr = wirehair_v3_decoder_push_packet(dec, id, pkt.ptr, plen);
                if (pr == WirehairV3_Success) { solved = true; break; }
                WH3_REQUIRE(pr == WirehairV3_NeedMore);
            }
            WH3_REQUIRE(solved);
            for (uint32_t r = 0u; r < extra_cap; ++r) {
                uint32_t sl = 0xDEADBEEFu, cap = 0u; void* sbuf = nullptr;
                WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl, &sbuf, &cap) == WirehairV3_Success);
                WH3_REQUIRE(sl >= K && cap >= S && sbuf != nullptr);
            }
            uint32_t sl_full = 0xDEADBEEFu, cap_full = 0u; void* sbuf_full = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl_full, &sbuf_full, &cap_full) == WirehairV3_PoolFull);
            WH3_REQUIRE(std::memcmp(ext_out.ptr, msg.ptr, msg.len) == 0);
        }

        // Case B: Displaced `pid = K - 1` parked in missing `dslot = K - 2 < K` while `state(K - 1) == 1u`,
        //         with BOTH free and repair-saturated extra_blocks (100% public API!)
        for (bool saturate_extra : {false, true}) {
            const uint32_t extra_cap = (K == 4u) ? 2u : 8u;
            AlignedBuf ext_out(static_cast<size_t>(msg_bytes));
            WirehairV3DecoderOptions dopts{};

            dopts.max_extra_repairs = extra_cap;
            dopts.external_output_buf = ext_out.ptr; dopts.external_output_bytes = msg_bytes;
            WirehairV3Requirements dr{};
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&d, &dopts, &dr) == WirehairV3_Success);
            AlignedBuf da(dr.arena_bytes);
            WirehairV3Decoder* dec = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_init(&d, &dopts, da.ptr, da.len, &dec) == WirehairV3_Success);

            uint32_t sl_ext[8]{};
            void*    p_ext[8]{};
            uint32_t sl_km1 = 0u, sl_km2 = 0u, cap = 0u;
            void *p_km1 = nullptr, *p_km2 = nullptr;
            for (uint32_t i = 0u; i < extra_cap; ++i) {
                WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl_ext[i], &p_ext[i], &cap) == WirehairV3_Success);
                WH3_REQUIRE(sl_ext[i] >= K);
            }
            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl_km1, &p_km1, &cap) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl_km2, &p_km2, &cap) == WirehairV3_Success);
            WH3_REQUIRE(sl_km1 == K - 1u && sl_km2 == K - 2u);

            // Commit systematic K-1 into slot K-2 while slot K-1 stays reserved!
            uint32_t plen = 0u;
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, K - 1u, p_km2, S, &plen) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, sl_km2, K - 1u, S) == WirehairV3_NeedMore);
            // Pre-fill valid duplicate packet 0 into reserved p_km1 BEFORE decode!
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, 0u, p_km1, S, &plen) == WirehairV3_Success);

            if (!saturate_extra) {
                for (uint32_t i = 0u; i < extra_cap; ++i) {
                    WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, sl_ext[i], K + 900u, S - 1u) == WirehairV3_InvalidSize);
                }
            } else {
                for (uint32_t i = 0u; i < extra_cap; ++i) {
                    WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, K + 100u + i, p_ext[i], S, &plen) == WirehairV3_Success);
                    WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, sl_ext[i], K + 100u + i, S) == WirehairV3_NeedMore);
                }
            }

            const uint32_t sys_end = saturate_extra ? (K - extra_cap - 1u) : (K - 2u);
            bool solved = false;
            for (uint32_t id = 0u; id < sys_end; ++id) {
                WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, id, pkt.ptr, S, &plen) == WirehairV3_Success);
                const WirehairV3Result pr = wirehair_v3_decoder_push_packet(dec, id, pkt.ptr, plen);
                if (pr == WirehairV3_Success) { solved = true; break; }
                WH3_REQUIRE(pr == WirehairV3_NeedMore);
            }
            if (!solved) solved = (wirehair_v3_decoder_try_decode(dec) == WirehairV3_Success);
            for (uint32_t rid = K; !solved && rid < K + 32u; ++rid) {
                WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, rid, pkt.ptr, S, &plen) == WirehairV3_Success);
                const WirehairV3Result pr = wirehair_v3_decoder_push_packet(dec, rid, pkt.ptr, plen);
                if (pr == WirehairV3_Success) { solved = true; break; }
                WH3_REQUIRE(pr == WirehairV3_NeedMore);
            }
            WH3_REQUIRE(solved);

            uint64_t rbytes = 0ULL;
            WH3_REQUIRE(wirehair_v3_decoder_recover(dec, out.ptr, msg_bytes, &rbytes) == WirehairV3_Success);
            WH3_REQUIRE(std::memcmp(out.ptr, msg.ptr, msg.len) == 0);
            // Commit pre-filled duplicate packet 0 in p_km1 -> Success & restores ext_out[K-1]!
            WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, sl_km1, 0u, S) == WirehairV3_Success);
            WH3_REQUIRE(std::memcmp(ext_out.ptr, msg.ptr, msg.len) == 0);
        }

        // Case C: In-place recover / recover_block after DMA scribble on reserved missing slot + abort restore
        {
            constexpr uint32_t extra_cap = 4u;
            AlignedBuf ext_out(static_cast<size_t>(msg_bytes));
            WirehairV3DecoderOptions dopts{};

            dopts.max_extra_repairs = extra_cap;
            dopts.external_output_buf = ext_out.ptr; dopts.external_output_bytes = msg_bytes;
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
            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl_m1, &p_m1, &cap) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl_m2, &p_m2, &cap) == WirehairV3_Success);
            for (uint32_t i = 0u; i < extra_cap; ++i) {
                WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, sl_ext[i], K + 900u, S - 1u) == WirehairV3_InvalidSize);
            }

            uint32_t plen = 0u;
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, 0u, p_m1, S, &plen) == WirehairV3_Success);
            bool solved = false;
            for (uint32_t id = 0u; id < K + 16u; ++id) {
                if (id == sl_m1 || id == sl_m2) continue;
                WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, id, pkt.ptr, S, &plen) == WirehairV3_Success);
                const WirehairV3Result pr = wirehair_v3_decoder_push_packet(dec, id, pkt.ptr, plen);
                if (pr == WirehairV3_Success) { solved = true; break; }
                WH3_REQUIRE(pr == WirehairV3_NeedMore);
            }
            WH3_REQUIRE(solved);

            WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, sl_m1, 0u, S) == WirehairV3_Success);
            std::memset(p_m2, 0xEE, S);
            uint32_t blen = 0u;
            uint64_t rbytes = 0ULL;
            const void* view = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_message_view(dec, &view, &rbytes) == WirehairV3_NotReady);
            WH3_REQUIRE(view == nullptr && rbytes == 0);
            WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, K + 55u, pkt.ptr, S, nullptr) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, K + 55u, pkt.ptr, S) == WirehairV3_Success);
            pkt.ptr[0] ^= 1u;
            WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, K + 55u, pkt.ptr, S) == WirehairV3_DuplicateConflict);
            // BUG-04: While sl_m2 is still reserved (reserved_sys_count > 0), in-place recover / recover_block
            // overlapping ext_out MUST fail closed with WirehairV3_NotReady, while disjoint recover succeeds!
            WH3_REQUIRE(wirehair_v3_decoder_recover_block(dec, sl_m2, ext_out.ptr + static_cast<size_t>(sl_m2) * S, S, &blen) == WirehairV3_NotReady);
            WH3_REQUIRE(wirehair_v3_decoder_recover(dec, ext_out.ptr, msg_bytes, &rbytes) == WirehairV3_NotReady);
            WH3_REQUIRE(wirehair_v3_decoder_recover_block(dec, sl_m2, blk.ptr, S, &blen) == WirehairV3_Success);
            WH3_REQUIRE(blen == S && std::memcmp(blk.ptr, msg.ptr + static_cast<size_t>(sl_m2) * S, S) == 0);
            WH3_REQUIRE(wirehair_v3_decoder_recover(dec, out.ptr, msg_bytes, &rbytes) == WirehairV3_Success);
            WH3_REQUIRE(rbytes == msg_bytes && std::memcmp(out.ptr, msg.ptr, msg.len) == 0);
            // Release sl_m2 via InvalidSize abort -> restores ext_out[sl_m2] from backup, reserved_sys_count == 0!
            std::memset(p_m2, 0x99, S);
            WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, sl_m2, K + 55u, S - 1u) == WirehairV3_InvalidSize);
            WH3_REQUIRE(std::memcmp(ext_out.ptr, msg.ptr, msg.len) == 0);
            WH3_REQUIRE(wirehair_v3_decoder_message_view(dec, &view, &rbytes) == WirehairV3_Success);
            WH3_REQUIRE(view == ext_out.ptr && rbytes == msg_bytes);
            // Now that reserved_sys_count == 0, in-place recover_block & recover succeed!
            WH3_REQUIRE(wirehair_v3_decoder_recover_block(dec, sl_m2, ext_out.ptr + static_cast<size_t>(sl_m2) * S, S, &blen) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_recover(dec, ext_out.ptr, msg_bytes, &rbytes) == WirehairV3_Success);
            WH3_REQUIRE(rbytes == msg_bytes && std::memcmp(ext_out.ptr, msg.ptr, msg.len) == 0);
        }
    }

    // P1-S8-01 Regression: Post-decode `recover_block` / `recover` on held reserved systematic slots
    // (both missing-recovered slot 255 and displaced-extra-backed slot 254 at K=256, S=1408, E=32)
    // MUST NEVER read Phase-4-reclaimed `exec_ws` metadata (`slot_rx_pos` / `rx_ids` / `rx_slots`)!
    {
        constexpr uint32_t KP = 256u, SP = 1408u, EP = 32u;
        const uint64_t mbp = static_cast<uint64_t>(KP) * SP;
        WirehairV3Descriptor dp{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&dp, 0ULL, mbp, SP, 0x580101u) == WirehairV3_Success);
        WirehairV3Requirements erp{};
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&dp, nullptr, &erp) == WirehairV3_Success);
        AlignedBuf msgp(static_cast<size_t>(mbp)), eap(erp.arena_bytes), extp(static_cast<size_t>(mbp)),
                   pktp(SP), blkp(SP), outp(static_cast<size_t>(mbp));
        fill_pattern(msgp.ptr, msgp.len, 0x580101ULL);
        std::memset(extp.ptr, 0xCC, extp.len);

        WirehairV3Encoder* encp = nullptr;
        WH3_REQUIRE(wirehair_v3_encoder_init(&dp, msgp.ptr, nullptr, eap.ptr, eap.len, &encp) == WirehairV3_Success);

        WirehairV3DecoderOptions dop{};

        dop.max_extra_repairs = EP;
        dop.external_output_buf = extp.ptr; dop.external_output_bytes = mbp;
        WirehairV3Requirements drp{};
        WH3_REQUIRE(wirehair_v3_decoder_requirements(&dp, &dop, &drp) == WirehairV3_Success);
        AlignedBuf dap(drp.arena_bytes);
        std::memset(dap.ptr, 0xCC, dap.len);
        WirehairV3Decoder* decp = nullptr;
        WH3_REQUIRE(wirehair_v3_decoder_init(&dp, &dop, dap.ptr, dap.len, &decp) == WirehairV3_Success);

        // Drain extra slots first so two subsequent reserves grab systematic slots 255 (kept missing) and 254 (displaced into extra)
        uint32_t slex_p[EP]{}, sl_255 = 0u, sl_254 = 0u, capp = 0u;
        void *ptmp_p = nullptr, *p_255 = nullptr, *p_254 = nullptr;
        for (uint32_t i = 0u; i < EP; ++i) {
            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(decp, &slex_p[i], &ptmp_p, &capp) == WirehairV3_Success);
        }
        WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(decp, &sl_255, &p_255, &capp) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(decp, &sl_254, &p_254, &capp) == WirehairV3_Success);
        WH3_REQUIRE(sl_255 == 255u && sl_254 == 254u);
        for (uint32_t i = 0u; i < EP; ++i) {
            WH3_REQUIRE(wirehair_v3_decoder_commit_slot(decp, slex_p[i], KP + 900u, SP - 1u) == WirehairV3_InvalidSize);
        }

        // Push systematic 0..254 (packet 254 lands displaced in extra_blocks; packet 255 is lost!) + repairs until solved
        uint32_t plen_p = 0u;
        for (uint32_t id = 0u; id <= 254u; ++id) {
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(encp, id, pktp.ptr, SP, &plen_p) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_push_packet(decp, id, pktp.ptr, plen_p) == WirehairV3_NeedMore);
        }
        bool solved_p = false;
        for (uint32_t id = KP; id < KP + EP; ++id) {
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(encp, id, pktp.ptr, SP, &plen_p) == WirehairV3_Success);
            const WirehairV3Result pr = wirehair_v3_decoder_push_packet(decp, id, pktp.ptr, plen_p);
            if (pr == WirehairV3_Success) { solved_p = true; break; }
            WH3_REQUIRE(pr == WirehairV3_NeedMore);
        }
        WH3_REQUIRE(solved_p);

        // Explicitly poison 100% of Phase-4 `exec_ws` with adversarial indices (0x00, 0xFF, and forged 16/32-bit words)
        // to prove post-decode `recover_block` and `recover` read ZERO bytes from `exec_ws`!
        auto* raw_dec = reinterpret_cast<wirehair::v3::Wh3DecoderBase*>(decp);
        for (uint8_t pat : {uint8_t{0x00u}, uint8_t{0xFFu}, uint8_t{0x01u}}) {
            std::memset(raw_dec->exec_ws, pat, raw_dec->exec_ws_bytes);
            uint32_t blen_p = 0u;
            uint64_t rbytes_p = 0ULL;
            WH3_REQUIRE(wirehair_v3_decoder_recover_block(decp, 255u, blkp.ptr, SP, &blen_p) == WirehairV3_Success);
            WH3_REQUIRE(blen_p == SP && std::memcmp(blkp.ptr, msgp.ptr + 255ULL * SP, SP) == 0);
            WH3_REQUIRE(wirehair_v3_decoder_recover_block(decp, 254u, blkp.ptr, SP, &blen_p) == WirehairV3_Success);
            WH3_REQUIRE(blen_p == SP && std::memcmp(blkp.ptr, msgp.ptr + 254ULL * SP, SP) == 0);
            WH3_REQUIRE(wirehair_v3_decoder_recover(decp, outp.ptr, mbp, &rbytes_p) == WirehairV3_Success);
            WH3_REQUIRE(rbytes_p == mbp && std::memcmp(outp.ptr, msgp.ptr, msgp.len) == 0);
        }
    }

    // Output / length pointer aliasing vs owned encoder storage & output_blocks (0 mutation on rejection!)
    {
        constexpr uint32_t K = 16u, S = 64u;
        WirehairV3Descriptor d{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0ULL, K * S, S, 0xABCDu) == WirehairV3_Success);
        WirehairV3EncoderOptions eo{};

        AlignedBuf msg(K * S), msg_snap(K * S), ext_out(K * S), pkt(S), out(K * S);
        fill_pattern(msg.ptr, msg.len, 0x12345ULL);
        std::memcpy(msg_snap.ptr, msg.ptr, msg.len);

        WirehairV3DecoderOptions dopts{};

        dopts.external_output_buf = ext_out.ptr; dopts.external_output_bytes = K * S;

        WirehairV3Requirements er{}, dr{};
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&d, &eo, &er) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_requirements(&d, &dopts, &dr) == WirehairV3_Success);
        AlignedBuf ea(er.arena_bytes), da(dr.arena_bytes);
        WirehairV3Encoder* enc = nullptr;
        WirehairV3Decoder* dec = nullptr;
        WH3_REQUIRE(wirehair_v3_encoder_init(&d, msg.ptr, &eo, ea.ptr, ea.len, &enc) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_init(&d, &dopts, da.ptr, da.len, &dec) == WirehairV3_Success);

        std::memset(msg.ptr, 0, msg.len);
        uint32_t written = 0;
        WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, 0, msg.ptr, S, &written) == WirehairV3_Success);
        WH3_REQUIRE(written == S && std::memcmp(msg.ptr, msg_snap.ptr, S) == 0);
        std::memcpy(msg.ptr, msg_snap.ptr, msg.len);
        auto* aliased_u32 = reinterpret_cast<uint32_t*>(ea.ptr + 8u);
        WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, 0u, pkt.ptr, 1u, aliased_u32) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, 0u, pkt.ptr, S,  aliased_u32) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, K,  pkt.ptr, 1u, aliased_u32) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, K,  pkt.ptr, S,  aliased_u32) == WirehairV3_InvalidInput);
        WH3_REQUIRE(std::memcmp(msg.ptr, msg_snap.ptr, msg.len) == 0);

        for (uint32_t id = 0u; id < K; ++id) {
            uint32_t plen = 0u;
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, id, pkt.ptr, S, &plen) == WirehairV3_Success);
            const WirehairV3Result pr = wirehair_v3_decoder_push_packet(dec, id, pkt.ptr, plen);
            WH3_REQUIRE(id + 1u < K ? pr == WirehairV3_NeedMore : pr == WirehairV3_Success);
        }
        uint32_t blen = 0u;
        WH3_REQUIRE(wirehair_v3_decoder_recover_block(dec, 0u, ext_out.ptr + S, S, &blen) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_decoder_recover_block(dec, 0u, pkt.ptr, 1u, reinterpret_cast<uint32_t*>(ext_out.ptr)) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_decoder_recover_block(dec, 0u, pkt.ptr, S,  reinterpret_cast<uint32_t*>(ext_out.ptr)) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_decoder_recover(dec, out.ptr, 1u,    reinterpret_cast<uint64_t*>(ext_out.ptr)) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_decoder_recover(dec, out.ptr, K * S, reinterpret_cast<uint64_t*>(ext_out.ptr)) == WirehairV3_InvalidInput);
        WH3_REQUIRE(std::memcmp(ext_out.ptr, msg_snap.ptr, msg.len) == 0);

        // P2A-P1-05: encoder_out / decoder_out overlap vs message, external_output_buf, descriptor, options & arena!
        {
            WH3_REQUIRE(wirehair_v3_encoder_init(&d, msg.ptr, &eo, ea.ptr, ea.len,
                        reinterpret_cast<WirehairV3Encoder**>(msg.ptr)) == WirehairV3_InvalidInput);
            WH3_REQUIRE(wirehair_v3_encoder_init(&d, msg.ptr, &eo, ea.ptr, ea.len,
                        reinterpret_cast<WirehairV3Encoder**>(&d)) == WirehairV3_InvalidInput);
            WH3_REQUIRE(wirehair_v3_encoder_init(&d, msg.ptr, &eo, ea.ptr, ea.len,
                        reinterpret_cast<WirehairV3Encoder**>(&eo)) == WirehairV3_InvalidInput);
            WH3_REQUIRE(wirehair_v3_encoder_init(&d, msg.ptr, &eo, ea.ptr, ea.len,
                        reinterpret_cast<WirehairV3Encoder**>(ea.ptr)) == WirehairV3_InvalidInput);
            WH3_REQUIRE(wirehair_v3_decoder_init(&d, &dopts, da.ptr, da.len,
                        reinterpret_cast<WirehairV3Decoder**>(ext_out.ptr)) == WirehairV3_InvalidInput);
            WH3_REQUIRE(wirehair_v3_decoder_init(&d, &dopts, da.ptr, da.len,
                        reinterpret_cast<WirehairV3Decoder**>(&d)) == WirehairV3_InvalidInput);
            WH3_REQUIRE(wirehair_v3_decoder_init(&d, &dopts, da.ptr, da.len,
                        reinterpret_cast<WirehairV3Decoder**>(&dopts)) == WirehairV3_InvalidInput);
            WH3_REQUIRE(wirehair_v3_decoder_init(&d, &dopts, da.ptr, da.len,
                        reinterpret_cast<WirehairV3Decoder**>(da.ptr)) == WirehairV3_InvalidInput);
            WH3_REQUIRE(std::memcmp(msg.ptr, msg_snap.ptr, msg.len) == 0);
        }
        // P2A-P2-09: K = 2, max_extra_repairs = 1 post-decode reserve_slot MUST succeed!
        {
            constexpr uint32_t K2 = 2u, S2 = 64u;
            WirehairV3Descriptor d2{};
            WH3_REQUIRE(wirehair_v3_descriptor_init(&d2, 0ULL, K2 * S2, S2, 0x201u) == WirehairV3_Success);
            AlignedBuf m2(K2 * S2), p2(S2), eout2(K2 * S2);
            fill_pattern(m2.ptr, m2.len, 0x202ULL);
            WirehairV3DecoderOptions do2{};

            do2.max_extra_repairs = 1u; do2.external_output_buf = eout2.ptr; do2.external_output_bytes = K2 * S2;
            WirehairV3Requirements er2{}, dr2{};
            WH3_REQUIRE(wirehair_v3_encoder_requirements(&d2, nullptr, &er2) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&d2, &do2, &dr2) == WirehairV3_Success);
            AlignedBuf ea2(er2.arena_bytes), da2(dr2.arena_bytes);
            WirehairV3Encoder* enc2 = nullptr; WirehairV3Decoder* dec2 = nullptr;
            WH3_REQUIRE(wirehair_v3_encoder_init(&d2, m2.ptr, nullptr, ea2.ptr, ea2.len, &enc2) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_init(&d2, &do2, da2.ptr, da2.len, &dec2) == WirehairV3_Success);
            uint32_t pl2 = 0u;
            WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc2, K2, p2.ptr, S2, &pl2) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec2, K2, p2.ptr, pl2) == WirehairV3_NeedMore);
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc2, 1u, p2.ptr, S2, &pl2) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec2, 1u, p2.ptr, pl2) == WirehairV3_Success);
            uint32_t sl2 = 0u, cap2 = 0u; void* sp2 = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec2, &sl2, &sp2, &cap2) == WirehairV3_Success);
            WH3_REQUIRE(sl2 == K2 && cap2 >= S2 && std::memcmp(eout2.ptr, m2.ptr, m2.len) == 0);
        }
    }
}

// ============================================================================
// Suite [11/12]: 16T TSan Concurrent Partial-Final-Block Stress (Pc16 & Pc32)
// ============================================================================
void test_tsan_concurrent_partial_final_block() {
    std::printf("[11/12] 16T TSan Concurrent Stress (Arena Snapshots, Partial Final Block, Pc16 & Pc32)...\n");
    for (uint32_t K : {64u, 300u, 60001u}) {
        const uint32_t S = (K <= 300u) ? 272u : 136u;
        const uint64_t msg_bytes = static_cast<uint64_t>(K) * S - 19u;
        SimpleThreadPool pool16(16u);
        WirehairV3Exec ex16 = pool16.make_exec();

        WirehairV3Descriptor d{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0ULL, msg_bytes, S, 0x55AA55AAu ^ K) == WirehairV3_Success);
        WirehairV3EncoderOptions eo{};

        eo.exec = ex16;
        WirehairV3Requirements er{};
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&d, &eo, &er) == WirehairV3_Success);
        AlignedBuf msg(static_cast<size_t>(msg_bytes)), ea(er.arena_bytes);
        fill_pattern(msg.ptr, static_cast<size_t>(msg_bytes), 0x16161616ULL ^ K);

        WirehairV3Encoder* enc = nullptr;
        WH3_REQUIRE(wirehair_v3_encoder_init(&d, msg.ptr, &eo, ea.ptr, ea.len, &enc) == WirehairV3_Success);

        AlignedBuf ref_last(S), ref_rep0(S), ref_rep1(S);
        uint32_t ref_last_len = 0u, ref_rlen = 0u;
        WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, K - 1u, ref_last.ptr, S, &ref_last_len) == WirehairV3_Success);
        WH3_REQUIRE(ref_last_len == S - 19u);
        WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, K,      ref_rep0.ptr, S, &ref_rlen) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, K + 1u, ref_rep1.ptr, S, &ref_rlen) == WirehairV3_Success);

        const uint32_t iters = (K > 1000u) ? 4u : 24u;
        auto concurrent_read_burst = [&]() {
            const WirehairV3Encoder* cenc = enc;
            std::vector<std::thread> readers;
            readers.reserve(16u);
            for (uint32_t t = 0; t < 16u; ++t) {
                readers.emplace_back([&]() {
                    AlignedBuf p_last(S), b0(2u * S);
                    const uint32_t bids[2] = {K, K + 1u};
                    for (uint32_t it = 0; it < iters; ++it) {
                        uint32_t plen = 0u;
                        WH3_REQUIRE(wirehair_v3_encoder_emit_packet(cenc, K - 1u, p_last.ptr, S, &plen) == WirehairV3_Success);
                        WH3_REQUIRE(plen == S - 19u && std::memcmp(p_last.ptr, ref_last.ptr, plen) == 0);
                        WH3_REQUIRE(wirehair_v3_encoder_emit_repairs(cenc, bids, 2u, b0.ptr, S) == WirehairV3_Success);
                        WH3_REQUIRE(std::memcmp(b0.ptr, ref_rep0.ptr, S) == 0);
                        WH3_REQUIRE(std::memcmp(b0.ptr + S, ref_rep1.ptr, S) == 0);
                    }
                });
            }
            for (auto& th : readers) th.join();
        };

        concurrent_read_burst();
        AlignedBuf msg_backup(static_cast<size_t>(msg_bytes));
        std::memcpy(msg_backup.ptr, msg.ptr, msg_backup.len);
        std::memset(msg.ptr, 0xEE, msg.len);
        concurrent_read_burst();
        std::memcpy(msg.ptr, msg_backup.ptr, msg.len);

        run_roundtrip_case(K, S, S - 19u, DropMode::IID_LOSS_PCT, 50u, 0u, 0x55AA55AAu ^ K, 0u,
                           WirehairV3Isa_Auto, WirehairV3Isa_Auto, &ex16, true);
    }
}

// ============================================================================
// Suite [12/12]: Encoder Plan Reuse (`reinitialization` Fresh Payload Refresh)
// ============================================================================
void test_encoder_plan_reuse() {
    std::printf("[12/12] Reusable-Plan reinitialization() Fresh Payload Refresh...\n");

    for (uint32_t K : {64u, 1024u}) {
        constexpr uint32_t S = 1408u;
        const uint64_t msg_bytes = static_cast<uint64_t>(K) * S;
        WirehairV3Descriptor d{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0ULL, msg_bytes, S, 0x99887766u ^ K) == WirehairV3_Success);
        WirehairV3EncoderOptions eopts{};

        WirehairV3Requirements er{}, dr{};
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&d, &eopts, &er) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_requirements(&d, nullptr, &dr) == WirehairV3_Success);

        AlignedBuf msg(static_cast<size_t>(msg_bytes)), ea(er.arena_bytes), da(dr.arena_bytes), pkt(S), out(static_cast<size_t>(msg_bytes));
        fill_pattern(msg.ptr, msg.len, 0x1111ULL ^ K);

        WirehairV3Encoder* enc = nullptr;
        WH3_REQUIRE(wirehair_v3_encoder_init(&d, msg.ptr, &eopts, ea.ptr, ea.len, &enc) == WirehairV3_Success);

        // Reinitialize in place for each new message.
        for (uint32_t gen = 0u; gen < 3u; ++gen) {
            fill_pattern(msg.ptr, msg.len, (static_cast<uint64_t>(gen + 2u) << 32u) ^ K);
            WH3_REQUIRE(wirehair_v3_encoder_init(&d, msg.ptr, &eopts, ea.ptr, ea.len, &enc) == WirehairV3_Success);

            WirehairV3Decoder* dec = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_init(&d, nullptr, da.ptr, da.len, &dec) == WirehairV3_Success);
            bool solved = false;
            for (uint32_t id = 0u; id < K * 3u; ++id) {
                if (id < K && (id & 1u) == 0u) continue;
                uint32_t plen = 0u;
                WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, id, pkt.ptr, S, &plen) == WirehairV3_Success);
                const WirehairV3Result rr = wirehair_v3_decoder_push_packet(dec, id, pkt.ptr, plen);
                if (rr == WirehairV3_Success) { solved = true; break; }
                WH3_REQUIRE(rr == WirehairV3_NeedMore);
            }
            WH3_REQUIRE(solved);
            uint64_t rlen = 0ULL;
            WH3_REQUIRE(wirehair_v3_decoder_recover(dec, out.ptr, msg_bytes, &rlen) == WirehairV3_Success);
            if (rlen != msg_bytes || std::memcmp(out.ptr, msg.ptr, msg.len) != 0) {
                size_t fb = 0u;
                while (fb < msg.len && out.ptr[fb] == msg.ptr[fb]) ++fb;
                std::fprintf(stderr, "MISMATCH Sec 12 reinitialization reuse: K=%u gen=%u rlen=%llu msg_bytes=%llu first_bad=%zu (blk=%zu off=%zu got=0x%02x exp=0x%02x)\n",
                             K, gen, static_cast<unsigned long long>(rlen), static_cast<unsigned long long>(msg_bytes),
                             fb, fb / S, fb % S, (fb < msg.len ? out.ptr[fb] : 0u), (fb < msg.len ? msg.ptr[fb] : 0u));
                std::abort();
            }
        }

        // Also verify default (nullptr options -> snapshot) keeps its arena-owned snapshot
        // even if caller overwrites `msg` immediately after init!
        WirehairV3Requirements er_def{};
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&d, nullptr, &er_def) == WirehairV3_Success);
        AlignedBuf ea_def(er_def.arena_bytes), snap(static_cast<size_t>(msg_bytes));
        fill_pattern(msg.ptr, msg.len, 0x7777ULL ^ K);
        std::memcpy(snap.ptr, msg.ptr, msg.len);
        WirehairV3Encoder* enc_def = nullptr;
        WH3_REQUIRE(wirehair_v3_encoder_init(&d, msg.ptr, nullptr, ea_def.ptr, ea_def.len, &enc_def) == WirehairV3_Success);
        std::memset(msg.ptr, 0xEE, msg.len);
        WirehairV3Decoder* dec_def = nullptr;
        WH3_REQUIRE(wirehair_v3_decoder_init(&d, nullptr, da.ptr, da.len, &dec_def) == WirehairV3_Success);
        bool solved_def = false;
        for (uint32_t id = 0u; id < K * 3u; ++id) {
            if (id < K && (id & 1u) == 0u) continue;
            uint32_t plen = 0u;
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc_def, id, pkt.ptr, S, &plen) == WirehairV3_Success);
            const WirehairV3Result rr = wirehair_v3_decoder_push_packet(dec_def, id, pkt.ptr, plen);
            if (rr == WirehairV3_Success) { solved_def = true; break; }
            WH3_REQUIRE(rr == WirehairV3_NeedMore);
        }
        WH3_REQUIRE(solved_def);
        uint64_t rlen_def = 0ULL;
        WH3_REQUIRE(wirehair_v3_decoder_recover(dec_def, out.ptr, msg_bytes, &rlen_def) == WirehairV3_Success);
        WH3_REQUIRE(rlen_def == msg_bytes && std::memcmp(out.ptr, snap.ptr, snap.len) == 0);
    }

    // C-BUG-02: Non-sequential batch exceeding avail_mid MUST NOT clobber RepairSuppPrefixHdr lifetime/cache,
    // and concurrent const WirehairV3Encoder* sequential + non-sequential readers must remain race-free & bit-exact!
    for (uint32_t K : {1024u, 20480u}) {
        constexpr uint32_t S = 1408u;
        const uint64_t msg_bytes = static_cast<uint64_t>(K) * S;
        WirehairV3Descriptor d{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0ULL, msg_bytes, S, 0xCB02u ^ K) == WirehairV3_Success);
        WirehairV3EncoderOptions eo{};

        WirehairV3Requirements er{};
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&d, &eo, &er) == WirehairV3_Success);
        AlignedBuf msg(static_cast<size_t>(msg_bytes)), ea(er.arena_bytes);
        fill_pattern(msg.ptr, msg.len, 0xCB0200ULL ^ K);
        WirehairV3Encoder* enc = nullptr;
        WH3_REQUIRE(wirehair_v3_encoder_init(&d, msg.ptr, &eo, ea.ptr, ea.len, &enc) == WirehairV3_Success);

        constexpr uint32_t kSeqN = 64u;
        AlignedBuf ref_seq(kSeqN * S), seq_out(kSeqN * S);
        std::vector<uint32_t> seq_ids(kSeqN);
        for (uint32_t i = 0u; i < kSeqN; ++i) {
            seq_ids[i]  = K + i;
            uint32_t pl = 0u;
            WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, seq_ids[i], ref_seq.ptr + static_cast<size_t>(i) * S, S, &pl) == WirehairV3_Success);
            WH3_REQUIRE(pl == S);
        }
        WH3_REQUIRE(wirehair_v3_encoder_emit_repairs(enc, seq_ids.data(), kSeqN, seq_out.ptr, S) == WirehairV3_Success);
        WH3_REQUIRE(std::memcmp(seq_out.ptr, ref_seq.ptr, ref_seq.len) == 0);

        constexpr uint32_t kNonSeqN = 2048u;
        AlignedBuf ns_out(kNonSeqN * S), ref_ns_first(S), ref_ns_last(S);
        std::vector<uint32_t> ns_ids(kNonSeqN);
        for (uint32_t i = 0u; i < kNonSeqN; ++i) {
            ns_ids[i]  = K + 50000u - (i * 7u);
        }
        uint32_t pl_ns = 0u;
        WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, ns_ids[0], ref_ns_first.ptr, S, &pl_ns) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, ns_ids[kNonSeqN - 1u], ref_ns_last.ptr, S, &pl_ns) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_encoder_emit_repairs(enc, ns_ids.data(), kNonSeqN, ns_out.ptr, S) == WirehairV3_Success);
        WH3_REQUIRE(std::memcmp(ns_out.ptr, ref_ns_first.ptr, S) == 0);
        WH3_REQUIRE(std::memcmp(ns_out.ptr + static_cast<size_t>(kNonSeqN - 1u) * S, ref_ns_last.ptr, S) == 0);

        std::memset(seq_out.ptr, 0xEE, seq_out.len);
        WH3_REQUIRE(wirehair_v3_encoder_emit_repairs(enc, seq_ids.data(), kSeqN, seq_out.ptr, S) == WirehairV3_Success);
        WH3_REQUIRE(std::memcmp(seq_out.ptr, ref_seq.ptr, ref_seq.len) == 0);

        if (K == 1024u) {
            const WirehairV3Encoder* cenc = enc;
            std::vector<std::thread> readers;
            for (uint32_t t = 0u; t < 8u; ++t) {
                readers.emplace_back([&, t]() {
                    AlignedBuf buf(kSeqN * S);
                    std::vector<uint32_t> ids(kSeqN);
                    for (uint32_t it = 0u; it < 6u; ++it) {
                        const bool rev = ((t + it) & 1u) != 0u;
                        for (uint32_t i = 0u; i < kSeqN; ++i) {
                            ids[i]  = rev ? (K + kSeqN - 1u - i) : (K + i);
                        }
                        WH3_REQUIRE(wirehair_v3_encoder_emit_repairs(cenc, ids.data(), kSeqN, buf.ptr, S) == WirehairV3_Success);
                        for (uint32_t i = 0u; i < kSeqN; ++i) {
                            const uint32_t ref_i = rev ? (kSeqN - 1u - i) : i;
                            WH3_REQUIRE(std::memcmp(buf.ptr + static_cast<size_t>(i) * S,
                                                    ref_seq.ptr + static_cast<size_t>(ref_i) * S, S) == 0);
                        }
                    }
                });
            }
            for (auto& th : readers) th.join();
        }
    }

    // OPT-02 (K <= 256, S >= 4096) composed panels + Scalar wire parity!
    for (uint32_t K : {64u, 128u, 256u}) {
        constexpr uint32_t S = 4096u;
        run_roundtrip_case(K, S, S, DropMode::IID_LOSS_PCT, 50u, 0u, 0x090200u ^ K, 0u,
                           WirehairV3Isa_Auto, WirehairV3Isa_Scalar, nullptr, true);
        run_roundtrip_case(K, S, S, DropMode::IID_LOSS_PCT, 99u, 2u, 0x090299u ^ K, 0u,
                           WirehairV3Isa_Scalar, WirehairV3Isa_Auto, nullptr, true);
    }

}

// ============================================================================
// ============================================================================
// Suite [13/14]: WirehairV3EncoderPlan, Direct-Form W, PROT_READ & 1T==MT Parity
// ============================================================================
struct PortableMtPool {
    uint32_t                  bg_count = 0u;
    std::vector<std::thread>  threads;
    std::mutex                mu;
    std::condition_variable   cv_work;
    std::condition_variable   cv_done;
    uint64_t                  epoch = 0u;
    uint32_t                  task_count = 0u;
    WirehairV3TaskFn          task_fn = nullptr;
    void*                     task_ctx = nullptr;
    std::atomic<uint32_t>     next_idx{0u};
    uint32_t                  done_workers = 0u;
    bool                      stop = false;

    explicit PortableMtPool(uint32_t max_workers) : bg_count(max_workers > 1u ? max_workers - 1u : 0u) {
        threads.reserve(bg_count);
        for (uint32_t i = 0u; i < bg_count; ++i) {
            threads.emplace_back([this]() { worker_loop(); });
        }
    }

    ~PortableMtPool() {
        {
            std::lock_guard<std::mutex> lk(mu);
            stop = true;
        }
        cv_work.notify_all();
        for (auto& t : threads) {
            if (t.joinable()) t.join();
        }
    }

    void worker_loop() {
        uint64_t seen = 0u;
        for (;;) {
            WirehairV3TaskFn fn_local = nullptr;
            void* ctx_local = nullptr;
            uint32_t cnt_local = 0u;
            {
                std::unique_lock<std::mutex> lk(mu);
                cv_work.wait(lk, [&]() { return stop || epoch != seen; });
                if (stop) return;
                seen      = epoch;
                fn_local  = task_fn;
                ctx_local = task_ctx;
                cnt_local = task_count;
            }
            for (;;) {
                const uint32_t idx = next_idx.fetch_add(1u, std::memory_order_relaxed);
                if (idx >= cnt_local) break;
                fn_local(ctx_local, idx);
            }
            {
                std::lock_guard<std::mutex> lk(mu);
                ++done_workers;
                if (done_workers == bg_count) cv_done.notify_one();
            }
        }
    }

    static void cb(void* vself, uint32_t n_tasks, WirehairV3TaskFn fn, void* ctx) {
        if (n_tasks == 0u || fn == nullptr) return;
        auto* self = static_cast<PortableMtPool*>(vself);
        if (self == nullptr || self->bg_count == 0u || n_tasks <= 1u) {
            for (uint32_t i = 0u; i < n_tasks; ++i) fn(ctx, i);
            return;
        }
        {
            std::lock_guard<std::mutex> lk(self->mu);
            self->task_count   = n_tasks;
            self->task_fn      = fn;
            self->task_ctx     = ctx;
            self->done_workers = 0u;
            self->next_idx.store(0u, std::memory_order_relaxed);
            ++self->epoch;
        }
        self->cv_work.notify_all();
        for (;;) {
            const uint32_t idx = self->next_idx.fetch_add(1u, std::memory_order_relaxed);
            if (idx >= n_tasks) break;
            fn(ctx, idx);
        }
        {
            std::unique_lock<std::mutex> lk(self->mu);
            self->cv_done.wait(lk, [&]() { return self->done_workers == self->bg_count; });
            self->task_fn  = nullptr;
            self->task_ctx = nullptr;
        }
    }
};

void test_reusable_plan_direct_w_and_1t_mt_parity() {
    auto pairs = collect_live_isa_pairs();
    std::printf("[13/14] WirehairV3EncoderPlan (Cross-MTU, Direct-W K<=32, PROT_READ 8T, B-02/B-11, 1T==MT)...\n");

    // Uneven partitions, four full strips per tape walk, then a short
    // strip and a separate tail. Exercise both pivot degrees on every ISA.
    {
        SimpleThreadPool pool(8u);
        WirehairV3Exec ex = pool.make_exec();
        for (const auto& pair : pairs) {
            if (pair.ov < WirehairV3Isa_AVX2) continue;
            for (uint32_t k : {769u, 1025u}) {
                const uint32_t bytes = k == 769u ? 4250u : 16538u;
                run_roundtrip_case(k, bytes, bytes - 13u, DropMode::IID_LOSS_PCT,
                                   50u, 0u, 113u, 0u, pair.ov, pair.ov, &ex);
            }
            run_roundtrip_case(256u, 1450u, 1431u, DropMode::IID_LOSS_PCT,
                               99u, 0u, 197u, 0u, pair.ov, pair.ov, &ex);
        }
    }

    // 13a. Plan negative contract checks + B-11 nullable packet_bytes_out + B-02 shuffled overlap checks
    {
        WirehairV3PlanRequirements preq{};
        WH3_REQUIRE(wirehair_v3_plan_requirements(0ULL, 1u, 0u, nullptr, &preq) == WirehairV3_InvalidSize);
        WH3_REQUIRE(wirehair_v3_plan_requirements(0ULL, 262145u, 0u, nullptr, &preq) == WirehairV3_InvalidSize);
        WH3_REQUIRE(wirehair_v3_plan_requirements(0ULL, 16u, 7u, nullptr, nullptr) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_plan_requirements(0ULL, 16u, 7u, nullptr, &preq) == WirehairV3_Success);
        WH3_REQUIRE(preq.profile_id == WIREHAIR_V3_PROFILE_DEFAULT && preq.block_count == 16u);

        AlignedBuf pa(static_cast<size_t>(preq.arena_bytes) + 64u);
        WirehairV3EncoderPlan* plan = nullptr;
        WH3_REQUIRE(wirehair_v3_plan_init(0ULL, 16u, 7u, nullptr, pa.ptr + 1u, static_cast<size_t>(preq.arena_bytes), &plan) == WirehairV3_UnalignedArena);
        WH3_REQUIRE(wirehair_v3_plan_init(0ULL, 16u, 7u, nullptr, pa.ptr, static_cast<size_t>(preq.arena_bytes) - 1u, &plan) == WirehairV3_BufferTooSmall);
        WH3_REQUIRE(wirehair_v3_plan_init(0ULL, 16u, 7u, nullptr, pa.ptr, static_cast<size_t>(preq.arena_bytes), &plan) == WirehairV3_Success);

        WirehairV3Descriptor d_bad_seed{}, d_bad_k{}, d_ok{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&d_bad_seed, 0ULL, 16u * 64u, 64u, 8u) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_descriptor_init(&d_bad_k,    0ULL, 17u * 64u, 64u, 7u) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_descriptor_init(&d_ok,       0ULL, 16u * 64u, 64u, 7u) == WirehairV3_Success);
        WirehairV3Requirements ereq{};
        WH3_REQUIRE(wirehair_v3_encoder_requirements_with_plan(plan, &d_bad_seed, nullptr, &ereq) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_encoder_requirements_with_plan(plan, &d_bad_k,    nullptr, &ereq) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_encoder_requirements_with_plan(plan, &d_ok,       nullptr, &ereq) == WirehairV3_Success);

        AlignedBuf msg(16u * 64u), ea(static_cast<size_t>(ereq.arena_bytes));
        fill_pattern(msg.ptr, msg.len, 0xB11B02ULL);
        WirehairV3Encoder* enc = nullptr;
        WH3_REQUIRE(wirehair_v3_encoder_init_with_plan(plan, &d_ok, msg.ptr, nullptr, pa.ptr, static_cast<size_t>(preq.arena_bytes), &enc) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_encoder_init_with_plan(plan, &d_ok, msg.ptr, nullptr, ea.ptr, ea.len, &enc) == WirehairV3_Success);

        // B-11: emit_packet with nullptr packet_bytes_out
        AlignedBuf pkt(64u);
        WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, 0u, pkt.ptr, 63u, nullptr) == WirehairV3_BufferTooSmall);
        WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, 0u, pkt.ptr, 64u, nullptr) == WirehairV3_Success);
        WH3_REQUIRE(std::memcmp(pkt.ptr, msg.ptr, 64u) == 0);
        WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, 16u, pa.ptr, 64u, nullptr) == WirehairV3_InvalidInput);

        AlignedBuf slab(1025u * 71u);
        std::memset(slab.ptr, 0xCC, slab.len);
        WH3_REQUIRE(wirehair_v3_encoder_emit_range(enc, 16, 1025, slab.ptr, 71) == WirehairV3_Success);
        for (uint32_t i = 0; i < 1025; ++i) {
            WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, 16 + i, pkt.ptr, 64, nullptr) == WirehairV3_Success);
            WH3_REQUIRE(std::memcmp(slab.ptr + i * 71, pkt.ptr, 64) == 0 && slab.ptr[i * 71 + 64] == 0xCC);
        }
        WH3_REQUIRE(wirehair_v3_encoder_emit_range(enc, 16, 2, slab.ptr, SIZE_MAX) == WirehairV3_InvalidSize);
        WH3_REQUIRE(wirehair_v3_encoder_emit_range(enc, UINT32_MAX, 1, slab.ptr, 0) == WirehairV3_InvalidSize);
        WH3_REQUIRE(wirehair_v3_encoder_emit_range(enc, 15, 1, slab.ptr, 0) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_encoder_emit_range(enc, 16, 0, nullptr, 0) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_encoder_emit_range(enc, 16, 1, pa.ptr, 0) == WirehairV3_InvalidInput);
    }

    // Cross-MTU parity between standalone and plan-backed snapshots on all live ISAs.
    const uint32_t test_ks[] = {2u, 3u, 4u, 8u, 16u, 17u, 32u, 33u, 64u, 256u, 1025u};
    const uint32_t test_ss[] = {7u, 8u, 13u, 31u, 32u, 33u, 63u, 64u, 65u, 1216u, 1408u, 4096u};
    for (uint32_t K : test_ks) {
        const uint32_t seed = 0x51A900u ^ K;
        for (const auto& isa : pairs) {
            WirehairV3PlanOptions po{};

            po.isa_override    = isa.ov;
            WirehairV3PlanRequirements preq{};
            WH3_REQUIRE(wirehair_v3_plan_requirements(0ULL, K, seed, &po, &preq) == WirehairV3_Success);
            AlignedBuf pa(static_cast<size_t>(preq.arena_bytes));
            WirehairV3EncoderPlan* plan = nullptr;
            WH3_REQUIRE(wirehair_v3_plan_init(0ULL, K, seed, &po, pa.ptr, pa.len, &plan) == WirehairV3_Success);

            for (uint32_t S : test_ss) {
                if (K >= 256u && S > 1216u && isa.ov != pairs.back().ov && isa.ov != WirehairV3Isa_Scalar) {
                    continue;
                }
                const uint32_t final_b = (S > 7u && ((K + S) & 1u) != 0u) ? (S - 3u) : S;
                const uint64_t msg_b   = static_cast<uint64_t>(K - 1u) * S + final_b;
                WirehairV3Descriptor desc{};
                WH3_REQUIRE(wirehair_v3_descriptor_init(&desc, 0ULL, msg_b, S, seed) == WirehairV3_Success);

                AlignedBuf msg_ref(static_cast<size_t>(msg_b));
                fill_pattern(msg_ref.ptr, msg_ref.len, 0xD1EC7FULL ^ (static_cast<uint64_t>(K) << 16u) ^ S);

                WirehairV3EncoderOptions uo{};

                uo.isa_override = WirehairV3Isa_Scalar;
                WirehairV3Requirements ureq{};
                WH3_REQUIRE(wirehair_v3_encoder_requirements(&desc, &uo, &ureq) == WirehairV3_Success);
                AlignedBuf ua(static_cast<size_t>(ureq.arena_bytes));
                WirehairV3Encoder* uenc = nullptr;
                WH3_REQUIRE(wirehair_v3_encoder_init(&desc, msg_ref.ptr, &uo, ua.ptr, ua.len, &uenc) == WirehairV3_Success);

                const uint32_t probe_ids[4] = {K, K + 1u, K + 63u, K + 5000u};
                AlignedBuf ref_pkts(4u * S), got_pkts(4u * S);
                for (uint32_t p = 0u; p < 4u; ++p) {
                    WH3_REQUIRE(wirehair_v3_encoder_emit_repair(uenc, probe_ids[p], ref_pkts.ptr + p * S, S, nullptr) == WirehairV3_Success);
                }

                {
                    AlignedBuf msg_mut(static_cast<size_t>(msg_b));
                    std::memcpy(msg_mut.ptr, msg_ref.ptr, msg_ref.len);

                    WirehairV3EncoderOptions eo{};

                    eo.isa_override = isa.ov;
                    WirehairV3Requirements ereq{};
                    WH3_REQUIRE(wirehair_v3_encoder_requirements_with_plan(plan, &desc, &eo, &ereq) == WirehairV3_Success);
                    if (K <= 32u && S >= 1216u) {
                        WH3_REQUIRE(ereq.arena_bytes < ureq.arena_bytes);
                    }
                    AlignedBuf ea(static_cast<size_t>(ereq.arena_bytes));
                    WirehairV3Encoder* penc = nullptr;
                    WH3_REQUIRE(wirehair_v3_encoder_init_with_plan(plan, &desc, msg_mut.ptr, &eo, ea.ptr, ea.len, &penc) == WirehairV3_Success);

                    std::memset(msg_mut.ptr, 0xFF, msg_mut.len);

                    AlignedBuf sys0(S), sys_last(S);
                    uint32_t len0 = 0u, len_last = 0u;
                    WH3_REQUIRE(wirehair_v3_encoder_emit_packet(penc, 0u, sys0.ptr, S, &len0) == WirehairV3_Success);
                    WH3_REQUIRE(len0 == S && std::memcmp(sys0.ptr, msg_ref.ptr, S) == 0);
                    WH3_REQUIRE(wirehair_v3_encoder_emit_packet(penc, K - 1u, sys_last.ptr, S, &len_last) == WirehairV3_Success);
                    WH3_REQUIRE(len_last == final_b &&
                                std::memcmp(sys_last.ptr, msg_ref.ptr + static_cast<size_t>(K - 1u) * S, final_b) == 0);

                    for (uint32_t p = 0u; p < 4u; ++p) {
                        WH3_REQUIRE(wirehair_v3_encoder_emit_repair(penc, probe_ids[p], got_pkts.ptr + p * S, S, nullptr) == WirehairV3_Success);
                    }
                    WH3_REQUIRE(std::memcmp(got_pkts.ptr, ref_pkts.ptr, 4u * S) == 0);

                    std::memset(got_pkts.ptr, 0xAA, 4u * S);
                    WH3_REQUIRE(wirehair_v3_encoder_emit_repairs(penc, probe_ids, 4u, got_pkts.ptr, S) == WirehairV3_Success);
                    WH3_REQUIRE(std::memcmp(got_pkts.ptr, ref_pkts.ptr, 4u * S) == 0);
                }
            }
        }
    }

#if WH3_TEST_HAS_MPROTECT
    // 13c. Hardware PROT_READ mmap enforcement on WirehairV3EncoderPlan across 8 concurrent threads!
    {
        const long pg_raw = ::sysconf(_SC_PAGESIZE);
        WH3_REQUIRE(pg_raw > 0);
        const size_t pg = static_cast<size_t>(pg_raw);
        for (uint32_t K : {2u, 16u, 32u, 64u, 256u}) {
            WirehairV3PlanRequirements preq{};
            WH3_REQUIRE(wirehair_v3_plan_requirements(0ULL, K, 0x777u + K, nullptr, &preq) == WirehairV3_Success);
            const size_t map_len = ((static_cast<size_t>(preq.arena_bytes) + pg - 1u) / pg) * pg;
            void* map_ptr = ::mmap(nullptr, map_len, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
            WH3_REQUIRE(map_ptr != MAP_FAILED);

            WirehairV3EncoderPlan* ro_plan = nullptr;
            WH3_REQUIRE(wirehair_v3_plan_init(0ULL, K, 0x777u + K, nullptr, map_ptr, static_cast<size_t>(preq.arena_bytes), &ro_plan) == WirehairV3_Success);
            WH3_REQUIRE(::mprotect(map_ptr, map_len, PROT_READ) == 0);

            std::vector<std::thread> workers;
            for (uint32_t t = 0u; t < 8u; ++t) {
                workers.emplace_back([ro_plan, K, t]() {
                    const uint32_t S = (t & 1u) ? 1216u : 31u;
                    const uint64_t mb = static_cast<uint64_t>(K) * S;
                    AlignedBuf msg(static_cast<size_t>(mb));
                    fill_pattern(msg.ptr, msg.len, 0x998877ULL ^ (static_cast<uint64_t>(t) << 12u) ^ K);
                    WirehairV3Descriptor desc{};
                    WH3_REQUIRE(wirehair_v3_descriptor_init(&desc, 0ULL, mb, S, 0x777u + K) == WirehairV3_Success);

                    WirehairV3EncoderOptions eo{};

                    WirehairV3Requirements ereq{}, dreq{};
                    WH3_REQUIRE(wirehair_v3_encoder_requirements_with_plan(ro_plan, &desc, &eo, &ereq) == WirehairV3_Success);
                    WH3_REQUIRE(wirehair_v3_decoder_requirements(&desc, nullptr, &dreq) == WirehairV3_Success);

                    AlignedBuf ea(static_cast<size_t>(ereq.arena_bytes)), da(static_cast<size_t>(dreq.arena_bytes));
                    WirehairV3Encoder* enc = nullptr;
                    WirehairV3Decoder* dec = nullptr;
                    WH3_REQUIRE(wirehair_v3_encoder_init_with_plan(ro_plan, &desc, msg.ptr, &eo, ea.ptr, ea.len, &enc) == WirehairV3_Success);
                    WH3_REQUIRE(wirehair_v3_decoder_init(&desc, nullptr, da.ptr, da.len, &dec) == WirehairV3_Success);

                    AlignedBuf batch(4u * S), out(static_cast<size_t>(mb));
                    uint32_t rids[4] = {K, K + 1u, K + 2u, K + 100u};
                    WH3_REQUIRE(wirehair_v3_encoder_emit_repairs(enc, rids, 4u, batch.ptr, S) == WirehairV3_Success);

                    WirehairV3Result dr = WirehairV3_NeedMore;
                    for (uint32_t p = 0u; p < 4u && dr == WirehairV3_NeedMore; ++p) {
                        dr = wirehair_v3_decoder_push_packet(dec, rids[p], batch.ptr + p * S, S);
                    }
                    for (uint32_t id = 2u; dr == WirehairV3_NeedMore && id < K + 64u; ++id) {
                        if (id >= K && id <= K + 2u) continue;
                        AlignedBuf pkt(S);
                        WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, id, pkt.ptr, S, nullptr) == WirehairV3_Success);
                        dr = wirehair_v3_decoder_push_packet(dec, id, pkt.ptr, S);
                    }
                    WH3_REQUIRE(dr == WirehairV3_Success);
                    WH3_REQUIRE(wirehair_v3_decoder_recover(dec, out.ptr, mb, nullptr) == WirehairV3_Success);
                    WH3_REQUIRE(std::memcmp(out.ptr, msg.ptr, msg.len) == 0);
                });
            }
            for (auto& th : workers) th.join();
            WH3_REQUIRE(::munmap(map_ptr, map_len) == 0);
        }
    }
#endif

    // 13d. P2-03 & P0-02: 1T == 2T == 63T bit-exact precode + plan + encode + decode determinism across activation boundaries!
    {
        PortableMtPool pool2(2u), pool63(16u);
        WirehairV3Exec ex2{}, ex63{};
        ex2.parallel_for  = &PortableMtPool::cb;
        ex2.exec_ctx      = &pool2;
        ex2.max_workers   = 2u;
        ex63.parallel_for = &PortableMtPool::cb;
        ex63.exec_ctx     = &pool63;
        ex63.max_workers  = 63u;

        // Cross the plan prefix mid-range, then reuse scratch for a shuffled
        // batch. Exercise both degrees, odd counts, a tail and stride padding.
        for (uint32_t K : {1024u, 1025u}) {
            constexpr uint32_t S = 327u, stride = S + 7u, count = 129u;
            WirehairV3Descriptor desc{};
            AlignedBuf msg(K * S), batch(count * stride), single(S);
            fill_pattern(msg.ptr, msg.len, K);
            WH3_REQUIRE(wirehair_v3_descriptor_init(&desc, 0, msg.len, S, K) == WirehairV3_Success);
            WirehairV3PlanRequirements pr{};
            WH3_REQUIRE(wirehair_v3_plan_requirements(0, K, K, nullptr, &pr) == WirehairV3_Success);
            WirehairV3EncoderPlan* plan = nullptr;
            AlignedBuf pa(pr.arena_bytes);
            WH3_REQUIRE(wirehair_v3_plan_init(0, K, K, nullptr, pa.ptr, pa.len, &plan) == WirehairV3_Success);
            WirehairV3EncoderOptions eo{};
            eo.exec = ex2;
            WirehairV3Requirements er{};
            WH3_REQUIRE(wirehair_v3_encoder_requirements_with_plan(plan, &desc, &eo, &er) == WirehairV3_Success);
            AlignedBuf ea(er.arena_bytes);
            WirehairV3Encoder* enc = nullptr;
            WH3_REQUIRE(wirehair_v3_encoder_init_with_plan(plan, &desc, msg.ptr, &eo, ea.ptr, ea.len, &enc) == WirehairV3_Success);
            const uint32_t first = 2u * K - 1u;
            std::vector<uint32_t> ids(count);
            for (uint32_t i = 0; i < count; ++i) ids[i] = first + (i * 17u) % count;
            for (bool range : {true, false, true}) {
                std::memset(batch.ptr, 0xa5, batch.len);
                const auto before = pool2.epoch;
                const auto rc = range
                    ? wirehair_v3_encoder_emit_range(enc, first, count, batch.ptr, stride)
                    : wirehair_v3_encoder_emit_repairs(enc, ids.data(), count, batch.ptr, stride);
                WH3_REQUIRE(rc == WirehairV3_Success);
                // The range samples supports in parallel before strip emission.
                WH3_REQUIRE(pool2.epoch - before == (range ? 2u : 1u));
                for (uint32_t i = 0; i < count; ++i) {
                    const uint32_t id = range ? first + i : ids[i];
                    WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, id, single.ptr, S, nullptr) == WirehairV3_Success);
                    WH3_REQUIRE(std::memcmp(batch.ptr + i * stride, single.ptr, S) == 0);
                    for (uint32_t j = S; j < stride; ++j) WH3_REQUIRE(batch.ptr[i * stride + j] == 0xa5);
                }
            }
        }

        // Cross-ISA plan + 1-byte final block with S in {63, 65} (P2-12) + 63T prefix_repair_cache (P0-02)
        for (uint32_t S_odd : {63u, 65u}) {
            constexpr uint32_t K_odd = 32u;
            const uint64_t mb_odd = static_cast<uint64_t>(K_odd - 1u) * S_odd + 1u; // final_block_bytes == 1
            AlignedBuf msg_odd(static_cast<size_t>(mb_odd)), rec_odd(static_cast<size_t>(mb_odd));
            fill_pattern(msg_odd.ptr, msg_odd.len, 0x6365ULL ^ S_odd);
            WirehairV3Descriptor d_odd{};
            WH3_REQUIRE(wirehair_v3_descriptor_init(&d_odd, 0ULL, mb_odd, S_odd, 0x1B1Bu) == WirehairV3_Success);

            WirehairV3PlanOptions pop_sc{};

            pop_sc.isa_override        = WirehairV3Isa_Scalar;
            pop_sc.prefix_repair_cache = 2048u;
            pop_sc.exec                = ex63;
            WirehairV3PlanRequirements preq_sc{};
            WH3_REQUIRE(wirehair_v3_plan_requirements(0ULL, K_odd, 0x1B1Bu, &pop_sc, &preq_sc) == WirehairV3_Success);
            AlignedBuf pa_sc(static_cast<size_t>(preq_sc.arena_bytes));
            WirehairV3EncoderPlan* plan_sc = nullptr;
            WH3_REQUIRE(wirehair_v3_plan_init(0ULL, K_odd, 0x1B1Bu, &pop_sc, pa_sc.ptr, pa_sc.len, &plan_sc) == WirehairV3_Success);

            WirehairV3EncoderOptions eo_auto{};

            eo_auto.isa_override    = WirehairV3Isa_Auto;
            WirehairV3Requirements er_auto{}, dr_odd{};
            WH3_REQUIRE(wirehair_v3_encoder_requirements_with_plan(plan_sc, &d_odd, &eo_auto, &er_auto) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&d_odd, nullptr, &dr_odd) == WirehairV3_Success);
            AlignedBuf ea_auto(static_cast<size_t>(er_auto.arena_bytes)), da_odd(static_cast<size_t>(dr_odd.arena_bytes));
            WirehairV3Encoder* enc_auto = nullptr;
            WirehairV3Decoder* dec_odd  = nullptr;
            WH3_REQUIRE(wirehair_v3_encoder_init_with_plan(plan_sc, &d_odd, msg_odd.ptr, &eo_auto, ea_auto.ptr, ea_auto.len, &enc_auto) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_init(&d_odd, nullptr, da_odd.ptr, da_odd.len, &dec_odd) == WirehairV3_Success);

            AlignedBuf pkt_odd(S_odd);
            uint32_t fin_len = 0u;
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc_auto, K_odd - 1u, pkt_odd.ptr, S_odd, &fin_len) == WirehairV3_Success);
            WH3_REQUIRE(fin_len == 1u && pkt_odd.ptr[0] == msg_odd.ptr[mb_odd - 1u]);
            bool done_odd = false;
            for (uint32_t pid = 2u; pid < K_odd + 16u && !done_odd; ++pid) {
                uint32_t plen = 0u;
                WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc_auto, pid, pkt_odd.ptr, S_odd, &plen) == WirehairV3_Success);
                const WirehairV3Result rr = wirehair_v3_decoder_push_packet(dec_odd, pid, pkt_odd.ptr, plen);
                if (rr == WirehairV3_Success) done_odd = true;
                else WH3_REQUIRE(rr == WirehairV3_NeedMore);
            }
            WH3_REQUIRE(done_odd);
            WH3_REQUIRE(wirehair_v3_decoder_recover(dec_odd, rec_odd.ptr, mb_odd, nullptr) == WirehairV3_Success);
            WH3_REQUIRE(std::memcmp(rec_odd.ptr, msg_odd.ptr, msg_odd.len) == 0);
        }

        for (uint32_t K : {14839u, 14840u, 14841u, 16383u, 16384u, 16385u, 58368u, 58369u, 65536u}) {
            constexpr uint32_t S = 128u;
            const uint64_t mb = static_cast<uint64_t>(K) * S;
            AlignedBuf msg(static_cast<size_t>(mb));
            fill_pattern(msg.ptr, msg.len, 0x17E909ULL ^ K);
            WirehairV3Descriptor desc{};
            WH3_REQUIRE(wirehair_v3_descriptor_init(&desc, 0ULL, mb, S, 0x909u ^ K) == WirehairV3_Success);

            WirehairV3EncoderOptions eo_1t{}, eo_2t{}, eo_63t{};

            eo_2t  = eo_1t; eo_2t.exec  = ex2;
            eo_63t = eo_1t; eo_63t.exec = ex63;

            WirehairV3Requirements r1{}, r2{}, r63{};
            WH3_REQUIRE(wirehair_v3_encoder_requirements(&desc, &eo_1t,  &r1)  == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_encoder_requirements(&desc, &eo_2t,  &r2)  == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_encoder_requirements(&desc, &eo_63t, &r63) == WirehairV3_Success);
            AlignedBuf a1(static_cast<size_t>(r1.arena_bytes)), a2(static_cast<size_t>(r2.arena_bytes)), a63(static_cast<size_t>(r63.arena_bytes));
            WirehairV3Encoder *e1 = nullptr, *e2 = nullptr, *e63 = nullptr;
            WH3_REQUIRE(wirehair_v3_encoder_init(&desc, msg.ptr, &eo_1t,  a1.ptr,  a1.len,  &e1)  == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_encoder_init(&desc, msg.ptr, &eo_2t,  a2.ptr,  a2.len,  &e2)  == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_encoder_init(&desc, msg.ptr, &eo_63t, a63.ptr, a63.len, &e63) == WirehairV3_Success);

            constexpr uint32_t kChk = 16u;
            AlignedBuf p1(kChk * S), p2(kChk * S), p63(kChk * S);
            std::vector<uint32_t> ids(kChk);
            for (uint32_t i = 0u; i < kChk; ++i) {
                ids[i]    = K + i * 13u;
            }
            WH3_REQUIRE(wirehair_v3_encoder_emit_repairs(e1,  ids.data(), kChk, p1.ptr, S) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_encoder_emit_repairs(e2,  ids.data(), kChk, p2.ptr, S) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_encoder_emit_repairs(e63, ids.data(), kChk, p63.ptr, S) == WirehairV3_Success);
            WH3_REQUIRE(std::memcmp(p1.ptr, p2.ptr,  kChk * S) == 0);
            WH3_REQUIRE(std::memcmp(p1.ptr, p63.ptr, kChk * S) == 0);

            // Decoder 1T == 2T == 63T determinism at boundary K = 14840 (N ~ 16384) and K = 58369 (Pc32 cutover)
            if (K == 14840u || K == 58369u) {
                WirehairV3DecoderOptions do1{}, do2{}, do63{};

                do2 = do1; do2.exec = ex2;
                do63 = do1; do63.exec = ex63;
                WirehairV3Requirements dr1{}, dr2{}, dr63{};
                WH3_REQUIRE(wirehair_v3_decoder_requirements(&desc, &do1,  &dr1)  == WirehairV3_Success);
                WH3_REQUIRE(wirehair_v3_decoder_requirements(&desc, &do2,  &dr2)  == WirehairV3_Success);
                WH3_REQUIRE(wirehair_v3_decoder_requirements(&desc, &do63, &dr63) == WirehairV3_Success);
                AlignedBuf da1(static_cast<size_t>(dr1.arena_bytes)), da2(static_cast<size_t>(dr2.arena_bytes)), da63(static_cast<size_t>(dr63.arena_bytes));
                AlignedBuf out1(static_cast<size_t>(mb)), out2(static_cast<size_t>(mb)), out63(static_cast<size_t>(mb));
                WirehairV3Decoder *d1 = nullptr, *d2 = nullptr, *d63 = nullptr;
                WH3_REQUIRE(wirehair_v3_decoder_init(&desc, &do1,  da1.ptr,  da1.len,  &d1)  == WirehairV3_Success);
                WH3_REQUIRE(wirehair_v3_decoder_init(&desc, &do2,  da2.ptr,  da2.len,  &d2)  == WirehairV3_Success);
                WH3_REQUIRE(wirehair_v3_decoder_init(&desc, &do63, da63.ptr, da63.len, &d63) == WirehairV3_Success);
                for (uint32_t id = kChk; id < K; ++id) {
                    const uint8_t* sp = msg.ptr + static_cast<size_t>(id) * S;
                    WH3_REQUIRE(wirehair_v3_decoder_push_packet(d1,  id, sp, S) == WirehairV3_NeedMore);
                    WH3_REQUIRE(wirehair_v3_decoder_push_packet(d2,  id, sp, S) == WirehairV3_NeedMore);
                    WH3_REQUIRE(wirehair_v3_decoder_push_packet(d63, id, sp, S) == WirehairV3_NeedMore);
                }
                for (uint32_t i = 0u; i < kChk; ++i) {
                    const uint8_t* rp = p1.ptr + i * S;
                    const WirehairV3Result exp_rc = (i + 1u == kChk) ? WirehairV3_Success : WirehairV3_NeedMore;
                    WH3_REQUIRE(wirehair_v3_decoder_push_packet(d1,  ids[i], rp, S) == exp_rc);
                    WH3_REQUIRE(wirehair_v3_decoder_push_packet(d2,  ids[i], rp, S) == exp_rc);
                    WH3_REQUIRE(wirehair_v3_decoder_push_packet(d63, ids[i], rp, S) == exp_rc);
                }
                WH3_REQUIRE(wirehair_v3_decoder_recover(d1,  out1.ptr,  mb, nullptr) == WirehairV3_Success);
                WH3_REQUIRE(wirehair_v3_decoder_recover(d2,  out2.ptr,  mb, nullptr) == WirehairV3_Success);
                WH3_REQUIRE(wirehair_v3_decoder_recover(d63, out63.ptr, mb, nullptr) == WirehairV3_Success);
                WH3_REQUIRE(std::memcmp(out1.ptr, msg.ptr, msg.len) == 0);
                WH3_REQUIRE(std::memcmp(out2.ptr, msg.ptr, msg.len) == 0);
                WH3_REQUIRE(std::memcmp(out63.ptr, msg.ptr, msg.len) == 0);
            }
        }

        // Fable §4 (1): Explicit Pc32 + 16/17/32-bit piv4 boundary decode roundtrip
        // (K=58369 16-bit, K=59408 N=65536 16-bit, K=59409 N=65537 17-bit, K=60000 17-bit, K=60001 32-bit)!
        for (uint32_t K_piv : {58369u, 59408u, 59409u, 60000u, 60001u}) {
            constexpr uint32_t S_piv = 64u;
            const uint64_t mb_piv = static_cast<uint64_t>(K_piv) * S_piv;
            AlignedBuf msg_piv(static_cast<size_t>(mb_piv)), out_piv(static_cast<size_t>(mb_piv));
            fill_pattern(msg_piv.ptr, msg_piv.len, 0x91740000ULL ^ K_piv);
            WirehairV3Descriptor d_piv{};
            WH3_REQUIRE(wirehair_v3_descriptor_init(&d_piv, 0ULL, mb_piv, S_piv, 0u) == WirehairV3_Success);
            WirehairV3Requirements er_piv{}, dr_piv{};
            WH3_REQUIRE(wirehair_v3_encoder_requirements(&d_piv, nullptr, &er_piv) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&d_piv, nullptr, &dr_piv) == WirehairV3_Success);
            WH3_REQUIRE(er_piv.regime == WirehairV3Regime_Pc32 && dr_piv.regime == WirehairV3Regime_Pc32);
            AlignedBuf ea_piv(static_cast<size_t>(er_piv.arena_bytes)), da_piv(static_cast<size_t>(dr_piv.arena_bytes));
            WirehairV3Encoder* e_piv = nullptr;
            WirehairV3Decoder* dc_piv = nullptr;
            WH3_REQUIRE(wirehair_v3_encoder_init(&d_piv, msg_piv.ptr, nullptr, ea_piv.ptr, ea_piv.len, &e_piv) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_init(&d_piv, nullptr, da_piv.ptr, da_piv.len, &dc_piv) == WirehairV3_Success);
            constexpr uint32_t kDrop = 24u;
            for (uint32_t id = kDrop; id < K_piv; ++id) {
                WH3_REQUIRE(wirehair_v3_decoder_push_packet(dc_piv, id, msg_piv.ptr + static_cast<size_t>(id) * S_piv, S_piv) == WirehairV3_NeedMore);
            }
            AlignedBuf rpkt(S_piv);
            bool solved_piv = false;
            for (uint32_t id = K_piv; id < K_piv + kDrop + 8u && !solved_piv; ++id) {
                WH3_REQUIRE(wirehair_v3_encoder_emit_repair(e_piv, id, rpkt.ptr, S_piv, nullptr) == WirehairV3_Success);
                const WirehairV3Result rr = wirehair_v3_decoder_push_packet(dc_piv, id, rpkt.ptr, S_piv);
                if (rr == WirehairV3_Success) solved_piv = true;
                else WH3_REQUIRE(rr == WirehairV3_NeedMore);
            }
            WH3_REQUIRE(solved_piv);
            WH3_REQUIRE(wirehair_v3_decoder_recover(dc_piv, out_piv.ptr, mb_piv, nullptr) == WirehairV3_Success);
            WH3_REQUIRE(std::memcmp(out_piv.ptr, msg_piv.ptr, msg_piv.len) == 0);
        }

        // Fable §4 (2): Pack14 exact stack-to-arena spill edge (`cached_miss == lo_cap + 1 == 2,305` at K=10,000, h=32)!
        {
            constexpr uint32_t K_p14 = 10000u, S_p14 = 64u, kMiss14 = 2305u;
            const uint64_t mb_p14 = static_cast<uint64_t>(K_p14) * S_p14;
            AlignedBuf msg_p14(static_cast<size_t>(mb_p14)), out_p14(static_cast<size_t>(mb_p14));
            fill_pattern(msg_p14.ptr, msg_p14.len, 0x14142305ULL);
            WirehairV3Descriptor d_p14{};
            WH3_REQUIRE(wirehair_v3_descriptor_init(&d_p14, 0ULL, mb_p14, S_p14, 0u) == WirehairV3_Success);
            WirehairV3Requirements er_p14{}, dr_p14{};
            WH3_REQUIRE(wirehair_v3_encoder_requirements(&d_p14, nullptr, &er_p14) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&d_p14, nullptr, &dr_p14) == WirehairV3_Success);
            AlignedBuf ea_p14(static_cast<size_t>(er_p14.arena_bytes)), da_p14(static_cast<size_t>(dr_p14.arena_bytes));
            WirehairV3Encoder* e_p14 = nullptr;
            WirehairV3Decoder* dc_p14 = nullptr;
            WH3_REQUIRE(wirehair_v3_encoder_init(&d_p14, msg_p14.ptr, nullptr, ea_p14.ptr, ea_p14.len, &e_p14) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_init(&d_p14, nullptr, da_p14.ptr, da_p14.len - 1u, &dc_p14) == WirehairV3_BufferTooSmall);
            WH3_REQUIRE(wirehair_v3_decoder_init(&d_p14, nullptr, da_p14.ptr, da_p14.len, &dc_p14) == WirehairV3_Success);
            for (uint32_t id = kMiss14; id < K_p14; ++id) {
                WH3_REQUIRE(wirehair_v3_decoder_push_packet(dc_p14, id, msg_p14.ptr + static_cast<size_t>(id) * S_p14, S_p14) == WirehairV3_NeedMore);
            }
            AlignedBuf rpkt14(S_p14);
            bool solved_p14 = false;
            for (uint32_t id = K_p14; id < K_p14 + kMiss14 + 8u && !solved_p14; ++id) {
                WH3_REQUIRE(wirehair_v3_encoder_emit_repair(e_p14, id, rpkt14.ptr, S_p14, nullptr) == WirehairV3_Success);
                const WirehairV3Result rr = wirehair_v3_decoder_push_packet(dc_p14, id, rpkt14.ptr, S_p14);
                if (rr == WirehairV3_Success) solved_p14 = true;
                else WH3_REQUIRE(rr == WirehairV3_NeedMore);
            }
            WH3_REQUIRE(solved_p14);
            WH3_REQUIRE(wirehair_v3_decoder_recover(dc_p14, out_p14.ptr, mb_p14, nullptr) == WirehairV3_Success);
            WH3_REQUIRE(std::memcmp(out_p14.ptr, msg_p14.ptr, msg_p14.len) == 0);
        }

        // Fable §4 (3): Duplicate-ID / stale-ID / displaced-systematic sequence under reserve_slot + commit_slot!
        {
            constexpr uint32_t K_seq = 16u, S_seq = 64u, E_seq = 4u;
            const uint64_t mb_seq = static_cast<uint64_t>(K_seq) * S_seq;
            AlignedBuf msg_seq(static_cast<size_t>(mb_seq)), out_seq(static_cast<size_t>(mb_seq)), pkt_seq(S_seq);
            fill_pattern(msg_seq.ptr, msg_seq.len, 0x5E05E0ULL);
            WirehairV3Descriptor d_seq{};
            WH3_REQUIRE(wirehair_v3_descriptor_init(&d_seq, 0ULL, mb_seq, S_seq, 0u) == WirehairV3_Success);
            WirehairV3DecoderOptions dop_seq{};

            dop_seq.max_extra_repairs = E_seq;
            WirehairV3Requirements er_seq{}, dr_seq{};
            WH3_REQUIRE(wirehair_v3_encoder_requirements(&d_seq, nullptr, &er_seq) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&d_seq, &dop_seq, &dr_seq) == WirehairV3_Success);
            AlignedBuf ea_seq(static_cast<size_t>(er_seq.arena_bytes)), da_seq(static_cast<size_t>(dr_seq.arena_bytes));
            WirehairV3Encoder* e_seq = nullptr;
            WirehairV3Decoder* dc_seq = nullptr;
            WH3_REQUIRE(wirehair_v3_encoder_init(&d_seq, msg_seq.ptr, nullptr, ea_seq.ptr, ea_seq.len, &e_seq) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_init(&d_seq, &dop_seq, da_seq.ptr, da_seq.len, &dc_seq) == WirehairV3_Success);

            uint32_t ex_s[E_seq]{};
            for (uint32_t i = 0u; i < E_seq; ++i) {
                uint32_t cap = 0u; void* b = nullptr;
                WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dc_seq, &ex_s[i], &b, &cap) == WirehairV3_Success);
            }
            uint32_t sys_res = 0u, sys_cap = 0u;
            void* sys_buf = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dc_seq, &sys_res, &sys_buf, &sys_cap) == WirehairV3_Success);
            WH3_REQUIRE(sys_res < K_seq);
            for (uint32_t i = 0u; i < E_seq; ++i) {
                WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dc_seq, ex_s[i], 0u, 0u) == WirehairV3_InvalidSize);
            }

            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(e_seq, sys_res, pkt_seq.ptr, S_seq, nullptr) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_push_packet(dc_seq, sys_res, pkt_seq.ptr, S_seq) == WirehairV3_NeedMore);

            for (int dup = 0; dup < 2; ++dup) {
                uint32_t rs = 0u, rcap = 0u; void* rb = nullptr;
                WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dc_seq, &rs, &rb, &rcap) == WirehairV3_Success);
                WH3_REQUIRE(wirehair_v3_encoder_emit_repair(e_seq, K_seq, rb, S_seq, nullptr) == WirehairV3_Success);
                WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dc_seq, rs, K_seq, S_seq) == WirehairV3_NeedMore);
            }
            {
                uint32_t rs = 0u, rcap = 0u; void* rb = nullptr;
                WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dc_seq, &rs, &rb, &rcap) == WirehairV3_Success);
                WH3_REQUIRE(wirehair_v3_encoder_emit_repair(e_seq, K_seq, rb, S_seq, nullptr) == WirehairV3_Success);
                static_cast<uint8_t*>(rb)[0] ^= 0xFFu;
                WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dc_seq, rs, K_seq, S_seq) == WirehairV3_DuplicateConflict);
            }

            bool solved_seq = false;
            for (uint32_t id = 0u; id < K_seq + 8u && !solved_seq; ++id) {
                if (id == sys_res || id == K_seq) continue;
                WH3_REQUIRE(wirehair_v3_encoder_emit_packet(e_seq, id, pkt_seq.ptr, S_seq, nullptr) == WirehairV3_Success);
                const WirehairV3Result rr = wirehair_v3_decoder_push_packet(dc_seq, id, pkt_seq.ptr, S_seq);
                if (rr == WirehairV3_Success) solved_seq = true;
                else WH3_REQUIRE(rr == WirehairV3_NeedMore);
            }
            WH3_REQUIRE(solved_seq);

            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(e_seq, sys_res, sys_buf, S_seq, nullptr) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dc_seq, sys_res, sys_res, S_seq) == WirehairV3_Success);
            {
                uint32_t rs2 = 0u, rcap2 = 0u; void* rb2 = nullptr;
                WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dc_seq, &rs2, &rb2, &rcap2) == WirehairV3_Success);
                WH3_REQUIRE(wirehair_v3_encoder_emit_packet(e_seq, 0u, rb2, S_seq, nullptr) == WirehairV3_Success);
                WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dc_seq, rs2, 0u, S_seq) == WirehairV3_Success);

                WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dc_seq, &rs2, &rb2, &rcap2) == WirehairV3_Success);
                WH3_REQUIRE(wirehair_v3_encoder_emit_packet(e_seq, 0u, rb2, S_seq, nullptr) == WirehairV3_Success);
                static_cast<uint8_t*>(rb2)[0] ^= 0x55u;
                WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dc_seq, rs2, 0u, S_seq) == WirehairV3_DuplicateConflict);
            }
            WH3_REQUIRE(wirehair_v3_decoder_recover(dc_seq, out_seq.ptr, mb_seq, nullptr) == WirehairV3_Success);
            WH3_REQUIRE(std::memcmp(out_seq.ptr, msg_seq.ptr, msg_seq.len) == 0);
        }
    }
}

// ============================================================================
// Suite [14/14]: #3703 Mandatory 4-Class Mined Rare-Failure Regression Suite
//   + Shared JSON Interop Vector Exporter (--dump-vectors-json)
// ============================================================================
struct MinedDecodeWitness {
    const char*           cls;
    const char*           note;
    uint32_t              K;
    uint32_t              seed;
    uint32_t              extra_needed;
    std::vector<uint32_t> pkt_ids;
};

struct MinedBadSeedWitness {
    uint32_t K;
    uint32_t bad_seed;
    uint32_t retry_seed;
};

std::vector<uint32_t> make_contig_range(uint32_t lo, uint32_t hi_incl) {
    std::vector<uint32_t> v;
    v.reserve(hi_incl - lo + 1u);
    for (uint32_t x = lo; x <= hi_incl; ++x) v.push_back(x);
    return v;
}

std::vector<MinedDecodeWitness> get_mined_decode_witnesses() {
    std::vector<MinedDecodeWitness> out;
    out.push_back({"class1_peel_rank_deficiency", "K=3 sparse binary peel rank deficiency",
                   3u, 33u, 1u, make_contig_range(60721u, 60724u)});
    out.push_back({"class1_peel_rank_deficiency", "K=4 sparse binary peel rank deficiency",
                   4u, 28u, 1u, make_contig_range(126926u, 126930u)});
    out.push_back({"class1_peel_rank_deficiency", "K=16 sparse binary peel rank deficiency",
                   16u, 7u, 1u, make_contig_range(718631u, 718647u)});
    out.push_back({"class1_peel_rank_deficiency", "K=64 sparse binary peel rank deficiency",
                   64u, 89u, 1u, make_contig_range(506952u, 507016u)});
    out.push_back({"class1_peel_rank_deficiency", "K=256 sparse binary peel rank deficiency",
                   256u, 19u, 1u, make_contig_range(2716636u, 2716892u)});

    out.push_back({"class2_singular_pencil_32x32", "K=63 full binary rank 95 with singular 32x32 pencil det(A+theta*B)==0 -> overdetermined K+1 recovery",
                   63u, 1u, 1u, {
                       64u, 66u, 67u, 68u, 69u, 73u, 75u, 81u, 82u, 84u, 85u, 87u, 89u, 90u, 93u, 95u,
                       96u, 97u, 101u, 109u, 111u, 116u, 119u, 120u, 122u, 124u, 125u, 127u, 133u, 140u, 141u, 142u,
                       144u, 147u, 148u, 149u, 152u, 153u, 155u, 158u, 159u, 161u, 164u, 166u, 169u, 170u, 171u, 172u,
                       173u, 176u, 178u, 180u, 181u, 182u, 184u, 185u, 187u, 188u, 190u, 191u, 195u, 196u, 199u, 201u}});

    out.push_back({"class3_double_needmore_k_plus_2", "K=4 seed=0 double NeedMore -> K+2 recovery",
                   4u, 0u, 2u, {16141u, 26352u, 14771u, 4u, 27882u, 5u}});
    {
        std::vector<uint32_t> ids = {2630u, 5230u, 8539u};
        for (uint32_t x = 16u; x <= 28u; ++x) ids.push_back(x);
        ids.push_back(20507u);
        ids.push_back(29u);
        out.push_back({"class3_double_needmore_k_plus_2", "K=16 seed=0 double NeedMore -> K+2 recovery",
                       16u, 0u, 2u, ids});
    }
    {
        std::vector<uint32_t> ids = {22441u, 86503u, 46763u};
        for (uint32_t x = 64u; x <= 124u; ++x) ids.push_back(x);
        ids.push_back(97411u);
        ids.push_back(125u);
        out.push_back({"class3_double_needmore_k_plus_2", "K=64 seed=0 double NeedMore -> K+2 recovery",
                       64u, 0u, 2u, ids});
    }
    return out;
}

std::vector<MinedBadSeedWitness> get_mined_bad_seed_witnesses() {
    return {
        {16u, 1241082u, 1241083u},
        {64u,  966109u,  966110u},
    };
}

struct AlgebraicWitnessRank {
    uint32_t n;
    uint32_t h;
    uint32_t r_bin;
    uint32_t free_f;
    uint32_t q_chk;
    uint32_t r_full;
};

static uint64_t test_gf64_mul_0x1b(uint64_t a, uint64_t b) noexcept {
    uint64_t r = 0ULL;
    while (b != 0ULL) {
        if ((b & 1ULL) != 0ULL) r ^= a;
        b >>= 1u;
        const uint64_t hi = a >> 63u;
        a <<= 1u;
        if (hi != 0ULL) a ^= 0x1BULL;
    }
    return r;
}

static uint64_t test_gf64_inv_0x1b(uint64_t a) noexcept {
    WH3_REQUIRE(a != 0ULL);
    uint64_t res = 1ULL;
    uint64_t sq  = a;
    for (uint32_t i = 1u; i < 64u; ++i) {
        sq  = test_gf64_mul_0x1b(sq, sq);
        res = test_gf64_mul_0x1b(res, sq);
    }
    WH3_REQUIRE(test_gf64_mul_0x1b(a, res) == 1ULL);
    return res;
}

// Independent GF(2) + GF(2^64) Gauss-Jordan oracle for small-K witness rank certification (P2-08)
static AlgebraicWitnessRank compute_witness_algebraic_rank(uint32_t K,
                                                           uint32_t seed,
                                                           const uint32_t* pkt_ids,
                                                           size_t pkt_count) {
    using namespace wirehair::v3;
    Wh3PcParams pm{};
    WH3_REQUIRE(wh3_get_pc_params(K, &pm) && pm.n <= 384u);
    const Wh3KernelTable* kt0 = select_wh3_kernels(static_cast<uint32_t>(WirehairV3Isa_Scalar));
    Wh3PrfKeys keys{};
    wh3_derive_prf_keys_konly(WIREHAIR_V3_PROFILE_DEFAULT, seed, K, *kt0, &keys);

    std::vector<uint32_t> poff(pm.s + 1u, 0u);
    std::vector<uint16_t> pcols(static_cast<size_t>(pm.n) * (pm.c0 + pm.c1), 0u);
    std::vector<uint8_t>  tc(static_cast<size_t>(pm.n) * 3u, 0u);
    std::vector<Wh3Tag96> tagR(static_cast<size_t>(pm.tag_dim) * pm.tag_m, {0ULL, 0ULL});
    const size_t scr_bytes = wh3_build_precode_scratch_bytes(pm, false);
    AlignedBuf scr(scr_bytes > 0u ? scr_bytes : 64u);
    uint32_t nnz = 0u;
    WH3_REQUIRE(wh3_build_precode_and_tags_u16(
        pm, keys, *kt0, poff.data(), pcols.data(), &nnz, tc.data(), tagR.data(), scr.ptr, scr.len));

    const uint32_t m_bin  = static_cast<uint32_t>(pkt_count) + pm.s;
    const uint32_t m_full = m_bin + pm.h;
    const uint32_t words  = (pm.n + 63u) / 64u;
    std::vector<uint64_t> bin_mat(static_cast<size_t>(m_bin) * words, 0ULL);
    std::vector<uint64_t> full_mat(static_cast<size_t>(m_full) * pm.n, 0ULL);

    for (size_t i = 0u; i < pkt_count; ++i) {
        uint16_t cols[6]{};
        uint8_t deg = 0u;
        WH3_REQUIRE(wh3_sample_pc_support_u16(pm, keys, pkt_ids[i], cols, &deg));
        for (uint32_t d = 0u; d < deg; ++d) {
            const uint32_t c = cols[d];
            bin_mat[i * words + (c >> 6u)] |= (1ULL << (c & 63u));
            full_mat[i * pm.n + c] ^= 1ULL;
        }
    }
    for (uint32_t r = 0u; r < pm.s; ++r) {
        const size_t row = pkt_count + r;
        for (uint32_t idx = poff[r]; idx < poff[r + 1u]; ++idx) {
            const uint32_t c = pcols[idx];
            bin_mat[row * words + (c >> 6u)] |= (1ULL << (c & 63u));
            full_mat[row * pm.n + c] ^= 1ULL;
        }
    }
    const Wh3Tag96* r0_tbl = tagR.data();
    const Wh3Tag96* r1_tbl = tagR.data() + pm.tag_m;
    const Wh3Tag96* r2_tbl = tagR.data() + 2u * pm.tag_m;
    for (uint32_t c = 0u; c < pm.n; ++c) {
        const uint64_t a_col = r0_tbl[tc[3u * c]].a ^ r1_tbl[tc[3u * c + 1u]].a ^ r2_tbl[tc[3u * c + 2u]].a;
        const uint64_t b_col = r0_tbl[tc[3u * c]].b ^ r1_tbl[tc[3u * c + 1u]].b ^ r2_tbl[tc[3u * c + 2u]].b;
        for (uint32_t hr = 0u; hr < pm.h; ++hr) {
            const uint64_t elem = ((a_col >> hr) & 1ULL) ^ (((b_col >> hr) & 1ULL) << 1u);
            full_mat[(static_cast<size_t>(m_bin) + hr) * pm.n + c] = elem;
        }
    }

    // Binary rank over GF(2)
    uint32_t r_bin = 0u;
    for (uint32_t col = 0u; col < pm.n && r_bin < m_bin; ++col) {
        const uint32_t w = col >> 6u;
        const uint64_t bit = 1ULL << (col & 63u);
        uint32_t piv = UINT32_MAX;
        for (uint32_t r = r_bin; r < m_bin; ++r) {
            if ((bin_mat[static_cast<size_t>(r) * words + w] & bit) != 0ULL) { piv = r; break; }
        }
        if (piv == UINT32_MAX) continue;
        if (piv != r_bin) {
            for (uint32_t kw = 0u; kw < words; ++kw) {
                std::swap(bin_mat[static_cast<size_t>(piv) * words + kw],
                          bin_mat[static_cast<size_t>(r_bin) * words + kw]);
            }
        }
        for (uint32_t r = 0u; r < m_bin; ++r) {
            if (r != r_bin && (bin_mat[static_cast<size_t>(r) * words + w] & bit) != 0ULL) {
                for (uint32_t kw = w; kw < words; ++kw) {
                    bin_mat[static_cast<size_t>(r) * words + kw] ^=
                        bin_mat[static_cast<size_t>(r_bin) * words + kw];
                }
            }
        }
        ++r_bin;
    }

    // Full rank over GF(2^64)
    uint32_t r_full = 0u;
    for (uint32_t col = 0u; col < pm.n && r_full < m_full; ++col) {
        uint32_t piv = UINT32_MAX;
        for (uint32_t r = r_full; r < m_full; ++r) {
            if (full_mat[static_cast<size_t>(r) * pm.n + col] != 0ULL) { piv = r; break; }
        }
        if (piv == UINT32_MAX) continue;
        if (piv != r_full) {
            for (uint32_t kc = 0u; kc < pm.n; ++kc) {
                std::swap(full_mat[static_cast<size_t>(piv) * pm.n + kc],
                          full_mat[static_cast<size_t>(r_full) * pm.n + kc]);
            }
        }
        const uint64_t inv = test_gf64_inv_0x1b(full_mat[static_cast<size_t>(r_full) * pm.n + col]);
        for (uint32_t kc = col; kc < pm.n; ++kc) {
            full_mat[static_cast<size_t>(r_full) * pm.n + kc] =
                test_gf64_mul_0x1b(full_mat[static_cast<size_t>(r_full) * pm.n + kc], inv);
        }
        for (uint32_t r = 0u; r < m_full; ++r) {
            const uint64_t f = full_mat[static_cast<size_t>(r) * pm.n + col];
            if (r != r_full && f != 0ULL) {
                for (uint32_t kc = col; kc < pm.n; ++kc) {
                    full_mat[static_cast<size_t>(r) * pm.n + kc] ^=
                        test_gf64_mul_0x1b(f, full_mat[static_cast<size_t>(r_full) * pm.n + kc]);
                }
            }
        }
        ++r_full;
    }

    return AlgebraicWitnessRank{pm.n, pm.h, r_bin, pm.n - r_bin, m_bin - r_bin, r_full};
}

std::string format_reference_vectors_json();
void dump_reference_vectors_json(const char* out_path);

void test_mined_rare_failure_witnesses() {
    auto pairs = collect_live_isa_pairs();
    const auto dec_wits = get_mined_decode_witnesses();
    const auto bad_wits = get_mined_bad_seed_witnesses();
    const uint32_t sizes[] = {7u, 31u, 64u, 1216u, 4096u};
    std::printf("[14/14] #3703 4-Class Mined Rare-Failure Suite (%zu decode + %zu BadSeed witnesses x 5 S x %zu ISAs, 1T & real 4T MT + algebraic rank oracle)...\n",
                dec_wits.size(), bad_wits.size(), pairs.size());

    // P1-R3-03: Deterministic 4-thread modulo-partitioned executor (`idx % min(n, 4)` assigned
    // exclusively to worker 0=caller, 1..3=background threads) so worker participation is 100%
    // scheduling-independent even under heavy OS core contention!
    struct Deterministic4TPool {
        enum : uint32_t { kBg = 3u };
        std::mutex              mu;
        std::condition_variable cv_work;
        std::condition_variable cv_done;
        uint64_t                epoch = 0ULL;
        bool                    stop  = false;
        uint32_t                task_count   = 0u;
        uint32_t                active_lanes = 1u;
        uint32_t                done_bg      = 0u;
        WirehairV3TaskFn        task_fn      = nullptr;
        void*                   task_ctx     = nullptr;
        std::atomic<uint32_t>   mt_dispatches{0u};
        std::atomic<uint32_t>   bg_worker_tasks{0u};
        std::atomic<uint32_t>   bg_worker_mask{0u};
        std::vector<std::thread> threads;

        Deterministic4TPool() {
            threads.reserve(kBg);
            for (uint32_t lane = 1u; lane <= kBg; ++lane) {
                threads.emplace_back([this, lane]() { worker_loop(lane); });
            }
        }
        ~Deterministic4TPool() {
            {
                std::lock_guard<std::mutex> lk(mu);
                stop = true;
                ++epoch;
            }
            cv_work.notify_all();
            for (auto& t : threads) {
                if (t.joinable()) t.join();
            }
        }
        void reset() noexcept {
            mt_dispatches.store(0u, std::memory_order_relaxed);
            bg_worker_tasks.store(0u, std::memory_order_relaxed);
            bg_worker_mask.store(0u, std::memory_order_relaxed);
        }
        void worker_loop(uint32_t lane) {
            uint64_t seen = 0ULL;
            for (;;) {
                WirehairV3TaskFn fn_local  = nullptr;
                void*            ctx_local = nullptr;
                uint32_t         cnt_local = 0u;
                uint32_t         lanes_loc = 1u;
                {
                    std::unique_lock<std::mutex> lk(mu);
                    cv_work.wait(lk, [&]() { return stop || epoch != seen; });
                    if (stop) return;
                    seen      = epoch;
                    fn_local  = task_fn;
                    ctx_local = task_ctx;
                    cnt_local = task_count;
                    lanes_loc = active_lanes;
                }
                if (lane < lanes_loc) {
                    for (uint32_t idx = lane; idx < cnt_local; idx += lanes_loc) {
                        bg_worker_tasks.fetch_add(1u, std::memory_order_relaxed);
                        bg_worker_mask.fetch_or(1u << lane, std::memory_order_relaxed);
                        fn_local(ctx_local, idx);
                    }
                }
                {
                    std::lock_guard<std::mutex> lk(mu);
                    ++done_bg;
                    if (done_bg == kBg) cv_done.notify_one();
                }
            }
        }
        static void cb(void* vself, uint32_t n, WirehairV3TaskFn fn, void* ctx) {
            if (n == 0u || fn == nullptr) return;
            auto* self = static_cast<Deterministic4TPool*>(vself);
            if (self == nullptr || n <= 1u) {
                for (uint32_t i = 0u; i < n; ++i) fn(ctx, i);
                return;
            }
            self->mt_dispatches.fetch_add(1u, std::memory_order_relaxed);
            const uint32_t lanes = (n < 4u) ? n : 4u;
            {
                std::lock_guard<std::mutex> lk(self->mu);
                self->task_count   = n;
                self->active_lanes = lanes;
                self->task_fn      = fn;
                self->task_ctx     = ctx;
                self->done_bg      = 0u;
                ++self->epoch;
            }
            self->cv_work.notify_all();
            for (uint32_t idx = 0u; idx < n; idx += lanes) {
                fn(ctx, idx);
            }
            {
                std::unique_lock<std::mutex> lk(self->mu);
                self->cv_done.wait(lk, [&]() { return self->done_bg == kBg; });
                self->task_fn  = nullptr;
                self->task_ctx = nullptr;
            }
        }
    } pool_ctx;
    auto real_mt_pfor = &Deterministic4TPool::cb;

    for (const auto& w : dec_wits) {
        WH3_REQUIRE(w.pkt_ids.size() == static_cast<size_t>(w.K + w.extra_needed));

        // P2-08: Independent GF(2) + GF(2^64) algebraic rank verification at every witness prefix!
        for (uint32_t e = 0u; e < w.extra_needed; ++e) {
            const AlgebraicWitnessRank rk = compute_witness_algebraic_rank(w.K, w.seed, w.pkt_ids.data(), w.K + e);
            WH3_REQUIRE(rk.r_full < rk.n);
            if (std::strcmp(w.cls, "class1_peel_rank_deficiency") == 0) {
                WH3_REQUIRE(rk.free_f > rk.h && rk.r_bin == rk.n - rk.free_f);
            } else if (std::strcmp(w.cls, "class2_singular_pencil_32x32") == 0) {
                // Full binary rank (f == h == 32), yet singular 32x32 GF(2^64) pencil!
                WH3_REQUIRE(rk.free_f == rk.h && rk.r_bin == rk.n - rk.h && (rk.r_full - rk.r_bin) < rk.h);
            } else if (std::strcmp(w.cls, "class3_double_needmore_k_plus_2") == 0) {
                WH3_REQUIRE(rk.r_bin == rk.n - rk.free_f && (rk.free_f > rk.h || (rk.r_full - rk.r_bin) < rk.free_f));
            } else {
                WH3_REQUIRE(false);
            }
        }
        {
            const AlgebraicWitnessRank rk_ok = compute_witness_algebraic_rank(
                w.K, w.seed, w.pkt_ids.data(), w.pkt_ids.size());
            WH3_REQUIRE(rk_ok.free_f <= rk_ok.h && rk_ok.r_full == rk_ok.n);
        }

        for (uint32_t S : sizes) {
            const uint64_t mb = static_cast<uint64_t>(w.K) * S;
            AlignedBuf msg(static_cast<size_t>(mb));
            fill_pattern(msg.ptr, msg.len, 0x37030000ULL ^ (static_cast<uint64_t>(w.K) << 16u) ^ S ^ w.seed);
            WirehairV3Descriptor desc{};
            WH3_REQUIRE(wirehair_v3_descriptor_init(&desc, 0ULL, mb, S, w.seed) == WirehairV3_Success);

            const size_t npkts = w.pkt_ids.size();
            AlignedBuf ref_pkts(npkts * S);
            bool have_ref_pkts = false;

            for (const auto& isa : pairs) {
                WirehairV3PlanOptions pop{};

                pop.isa_override    = isa.ov;
                WirehairV3PlanRequirements preq{};
                WH3_REQUIRE(wirehair_v3_plan_requirements(0ULL, w.K, w.seed, &pop, &preq) == WirehairV3_Success);
                AlignedBuf pa(static_cast<size_t>(preq.arena_bytes));
                WirehairV3EncoderPlan* plan = nullptr;
                WH3_REQUIRE(wirehair_v3_plan_init(0ULL, w.K, w.seed, &pop, pa.ptr, pa.len, &plan) == WirehairV3_Success);

                WirehairV3EncoderOptions eo{};

                eo.isa_override    = isa.ov;
                WirehairV3Requirements ereq{};
                WH3_REQUIRE(wirehair_v3_encoder_requirements_with_plan(plan, &desc, &eo, &ereq) == WirehairV3_Success);
                AlignedBuf ea(static_cast<size_t>(ereq.arena_bytes));
                WirehairV3Encoder* enc = nullptr;
                WH3_REQUIRE(wirehair_v3_encoder_init_with_plan(plan, &desc, msg.ptr, &eo, ea.ptr, ea.len, &enc) == WirehairV3_Success);

                AlignedBuf pkts(npkts * S);
                for (size_t i = 0u; i < npkts; ++i) {
                    WH3_REQUIRE(wirehair_v3_encoder_emit_packet(
                        enc, w.pkt_ids[i], pkts.ptr + i * S, S, nullptr) == WirehairV3_Success);
                }
                if (!have_ref_pkts) {
                    std::memcpy(ref_pkts.ptr, pkts.ptr, npkts * S);
                    have_ref_pkts = true;
                } else {
                    WH3_REQUIRE(std::memcmp(ref_pkts.ptr, pkts.ptr, npkts * S) == 0);
                }

                for (int mt_mode = 0; mt_mode < 2; ++mt_mode) {
                    // P1-R2-13: Exercise 4-worker MT across plan, encoder, AND decoder on multi-strip sizes (S >= 1216)!
                    if (mt_mode == 1 && S < 1216u) continue;
                    pool_ctx.reset();
                    WirehairV3Exec mt_exec{};
                    mt_exec.parallel_for = real_mt_pfor;
                    mt_exec.exec_ctx     = &pool_ctx;
                    mt_exec.max_workers  = 4u;

                    if (mt_mode == 1) {
                        WirehairV3PlanOptions pop_mt = pop;
                        pop_mt.prefix_repair_cache = 512u; // 4 tasks x 128 repairs across all 4 workers!
                        pop_mt.exec                = mt_exec;
                        WirehairV3PlanRequirements preq_mt{};
                        WH3_REQUIRE(wirehair_v3_plan_requirements(0ULL, w.K, w.seed, &pop_mt, &preq_mt) == WirehairV3_Success);
                        AlignedBuf pa_mt(static_cast<size_t>(preq_mt.arena_bytes));
                        WirehairV3EncoderPlan* plan_mt = nullptr;
                        pool_ctx.reset();
                        WH3_REQUIRE(wirehair_v3_plan_init(0ULL, w.K, w.seed, &pop_mt, pa_mt.ptr, pa_mt.len, &plan_mt) == WirehairV3_Success);
                        WH3_REQUIRE(pool_ctx.mt_dispatches.load(std::memory_order_relaxed) > 0u);
                        WH3_REQUIRE(pool_ctx.bg_worker_tasks.load(std::memory_order_relaxed) >= 3u);
                        WH3_REQUIRE(pool_ctx.bg_worker_mask.load(std::memory_order_relaxed) == 0xEu);

                        WirehairV3EncoderOptions eo_mt = eo;

                        eo_mt.exec          = mt_exec;
                        WirehairV3Requirements ereq_mt{};
                        WH3_REQUIRE(wirehair_v3_encoder_requirements_with_plan(plan_mt, &desc, &eo_mt, &ereq_mt) == WirehairV3_Success);
                        AlignedBuf ea_mt(static_cast<size_t>(ereq_mt.arena_bytes));
                        WirehairV3Encoder* enc_mt = nullptr;
                        pool_ctx.reset();
                        WH3_REQUIRE(wirehair_v3_encoder_init_with_plan(plan_mt, &desc, msg.ptr, &eo_mt, ea_mt.ptr, ea_mt.len, &enc_mt) == WirehairV3_Success);
                        if (w.K > 32u) { // Direct W only copies source bytes at init.
                            WH3_REQUIRE(pool_ctx.mt_dispatches.load(std::memory_order_relaxed) > 0u);
                            WH3_REQUIRE(pool_ctx.bg_worker_tasks.load(std::memory_order_relaxed) >= 3u);
                            WH3_REQUIRE(pool_ctx.bg_worker_mask.load(std::memory_order_relaxed) == 0xEu);
                        } else WH3_REQUIRE(pool_ctx.mt_dispatches.load(std::memory_order_relaxed) == 0u);

                        AlignedBuf pkts_mt(npkts * S);
                        for (size_t i = 0u; i < npkts; ++i) {
                            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(
                                enc_mt, w.pkt_ids[i], pkts_mt.ptr + i * S, S, nullptr) == WirehairV3_Success);
                        }
                        WH3_REQUIRE(std::memcmp(ref_pkts.ptr, pkts_mt.ptr, npkts * S) == 0);
                        pool_ctx.reset();
                    }

                    WirehairV3DecoderOptions dopts{};

                    dopts.max_extra_repairs = 16u;
                    dopts.isa_override      = isa.ov;
                    if (mt_mode == 1) {
                        dopts.exec = mt_exec;
                    }
                    WirehairV3Requirements dreq{};
                    WH3_REQUIRE(wirehair_v3_decoder_requirements(&desc, &dopts, &dreq) == WirehairV3_Success);
                    AlignedBuf da(static_cast<size_t>(dreq.arena_bytes)), out(static_cast<size_t>(mb));
                    std::memset(da.ptr, 0xA5, da.len);
                    std::memset(out.ptr, 0x5A, out.len);
                    WirehairV3Decoder* dec = nullptr;
                    WH3_REQUIRE(wirehair_v3_decoder_init(&desc, &dopts, da.ptr, da.len, &dec) == WirehairV3_Success);

                    for (size_t i = 0u; i + 1u < npkts; ++i) {
                        const WirehairV3Result r = wirehair_v3_decoder_push_packet(
                            dec, w.pkt_ids[i], pkts.ptr + i * S, S);
                        WH3_REQUIRE(r == WirehairV3_NeedMore);
                    }
                    const WirehairV3Result r_final = wirehair_v3_decoder_push_packet(
                        dec, w.pkt_ids[npkts - 1u], pkts.ptr + (npkts - 1u) * S, S);
                    WH3_REQUIRE(r_final == WirehairV3_Success);
                    WH3_REQUIRE(wirehair_v3_decoder_recover(dec, out.ptr, mb, nullptr) == WirehairV3_Success);
                    WH3_REQUIRE(std::memcmp(out.ptr, msg.ptr, msg.len) == 0);

                    // P2-08 + P2-13: On K=3 seed=33 (duplicate support on 60721 & 60723 -> q_chk == 1, f == h == 32),
                    // corrupting 1 byte of packet 60723 must fail Q_bot binary prevalidation with WirehairV3_CorruptPayload.
                    if (w.K == 3u && w.seed == 33u && S == 4096u) {
                        AlignedBuf da_bad(static_cast<size_t>(dreq.arena_bytes));
                        WirehairV3Decoder* dec_bad = nullptr;
                        WH3_REQUIRE(wirehair_v3_decoder_init(&desc, &dopts, da_bad.ptr, da_bad.len, &dec_bad) == WirehairV3_Success);
                        AlignedBuf bad_pkts(npkts * S);
                        std::memcpy(bad_pkts.ptr, pkts.ptr, npkts * S);
                        bad_pkts.ptr[2u * S + (S - 1u)] ^= 0x01u;
                        for (size_t i = 0u; i + 1u < npkts; ++i) {
                            WH3_REQUIRE(wirehair_v3_decoder_push_packet(
                                dec_bad, w.pkt_ids[i], bad_pkts.ptr + i * S, S) == WirehairV3_NeedMore);
                        }
                        WH3_REQUIRE(wirehair_v3_decoder_push_packet(
                            dec_bad, w.pkt_ids[npkts - 1u], bad_pkts.ptr + (npkts - 1u) * S, S) == WirehairV3_CorruptPayload);
                    }
                    if (mt_mode == 1) {
                        WH3_REQUIRE(pool_ctx.mt_dispatches.load(std::memory_order_relaxed) > 0u);
                        WH3_REQUIRE(pool_ctx.bg_worker_tasks.load(std::memory_order_relaxed) >= 3u);
                        WH3_REQUIRE(pool_ctx.bg_worker_mask.load(std::memory_order_relaxed) == 0xEu);
                    }
                }
            }
        }
    }

    for (const auto& bw : bad_wits) {
        std::vector<uint32_t> sys_ids = make_contig_range(0u, bw.K - 1u);
        const AlgebraicWitnessRank rk_bad = compute_witness_algebraic_rank(bw.K, bw.bad_seed, sys_ids.data(), sys_ids.size());
        const AlgebraicWitnessRank rk_ok  = compute_witness_algebraic_rank(bw.K, bw.retry_seed, sys_ids.data(), sys_ids.size());
        WH3_REQUIRE(rk_bad.r_bin == rk_bad.n - rk_bad.free_f && rk_bad.r_full < rk_bad.n);
        WH3_REQUIRE(rk_ok.free_f == rk_ok.h && rk_ok.r_bin == rk_ok.n - rk_ok.h && rk_ok.r_full == rk_ok.n);

        for (uint32_t S : {7u, 64u, 1216u, 4096u}) {
            const uint64_t mb = static_cast<uint64_t>(bw.K) * S;
            AlignedBuf msg(static_cast<size_t>(mb)), out(static_cast<size_t>(mb));
            fill_pattern(msg.ptr, msg.len, 0xBAD5EED0ULL ^ bw.K ^ S);

            WirehairV3Descriptor d_bad{}, d_ok{};
            WH3_REQUIRE(wirehair_v3_descriptor_init(&d_bad, 0ULL, mb, S, bw.bad_seed) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_descriptor_init(&d_ok,  0ULL, mb, S, bw.retry_seed) == WirehairV3_Success);

            for (const auto& isa : pairs) {
                WirehairV3PlanOptions pop{};

                pop.isa_override    = isa.ov;
                if (S >= 1216u) {
                    pop.prefix_repair_cache = 512u;
                    pop.exec.parallel_for   = real_mt_pfor;
                    pop.exec.exec_ctx       = &pool_ctx;
                    pop.exec.max_workers    = 4u;
                }
                WirehairV3PlanRequirements preq{};
                WH3_REQUIRE(wirehair_v3_plan_requirements(0ULL, bw.K, bw.bad_seed, &pop, &preq) == WirehairV3_Success);
                AlignedBuf pa(static_cast<size_t>(preq.arena_bytes));
                WirehairV3EncoderPlan* plan = reinterpret_cast<WirehairV3EncoderPlan*>(0x1);
                WH3_REQUIRE(wirehair_v3_plan_init(0ULL, bw.K, bw.bad_seed, &pop, pa.ptr, pa.len, &plan) == WirehairV3_BadSeed);
                WH3_REQUIRE(plan == nullptr);
                pool_ctx.reset();
                WH3_REQUIRE(wirehair_v3_plan_init(0ULL, bw.K, bw.retry_seed, &pop, pa.ptr, pa.len, &plan) == WirehairV3_Success);
                WH3_REQUIRE(plan != nullptr);
                if (S >= 1216u) {
                    WH3_REQUIRE(pool_ctx.mt_dispatches.load(std::memory_order_relaxed) > 0u);
                    WH3_REQUIRE(pool_ctx.bg_worker_tasks.load(std::memory_order_relaxed) >= 3u);
                        WH3_REQUIRE(pool_ctx.bg_worker_mask.load(std::memory_order_relaxed) == 0xEu);
                }

                WirehairV3EncoderOptions eo{};

                eo.isa_override    = isa.ov;
                WirehairV3DecoderOptions dop{};

                dop.isa_override    = isa.ov;
                if (S >= 1216u) {

                    eo.exec.parallel_for   = real_mt_pfor;
                    eo.exec.exec_ctx       = &pool_ctx;
                    eo.exec.max_workers    = 4u;
                    dop.exec               = eo.exec;
                }

                WirehairV3Requirements ereq{}, dreq{};
                WH3_REQUIRE(wirehair_v3_encoder_requirements(&d_bad, &eo, &ereq) == WirehairV3_Success);
                WH3_REQUIRE(wirehair_v3_decoder_requirements(&d_ok,  &dop, &dreq) == WirehairV3_Success);
                AlignedBuf ea(static_cast<size_t>(ereq.arena_bytes)), da(static_cast<size_t>(dreq.arena_bytes));
                WirehairV3Encoder* enc = reinterpret_cast<WirehairV3Encoder*>(0x1);
                WH3_REQUIRE(wirehair_v3_encoder_init(&d_bad, msg.ptr, &eo, ea.ptr, ea.len, &enc) == WirehairV3_BadSeed);
                WH3_REQUIRE(enc == nullptr);

                pool_ctx.reset();
                WH3_REQUIRE(wirehair_v3_encoder_init(&d_ok, msg.ptr, &eo, ea.ptr, ea.len, &enc) == WirehairV3_Success);
                if (S >= 1216u) {
                    WH3_REQUIRE(pool_ctx.mt_dispatches.load(std::memory_order_relaxed) > 0u);
                    WH3_REQUIRE(pool_ctx.bg_worker_tasks.load(std::memory_order_relaxed) >= 3u);
                        WH3_REQUIRE(pool_ctx.bg_worker_mask.load(std::memory_order_relaxed) == 0xEu);
                }

                pool_ctx.reset();
                WirehairV3Decoder* dec = nullptr;
                WH3_REQUIRE(wirehair_v3_decoder_init(&d_ok, &dop, da.ptr, da.len, &dec) == WirehairV3_Success);
                AlignedBuf pkt(S);
                for (uint32_t i = 0u; i < bw.K; ++i) {
                    const uint32_t pid = bw.K + i;
                    WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, pid, pkt.ptr, S, nullptr) == WirehairV3_Success);
                    const WirehairV3Result dr = wirehair_v3_decoder_push_packet(dec, pid, pkt.ptr, S);
                    if (i + 1u < bw.K) WH3_REQUIRE(dr == WirehairV3_NeedMore);
                    else               WH3_REQUIRE(dr == WirehairV3_Success);
                }
                WH3_REQUIRE(wirehair_v3_decoder_recover(dec, out.ptr, mb, nullptr) == WirehairV3_Success);
                WH3_REQUIRE(std::memcmp(out.ptr, msg.ptr, msg.len) == 0);
                if (S >= 1216u) {
                    WH3_REQUIRE(pool_ctx.mt_dispatches.load(std::memory_order_relaxed) > 0u);
                    WH3_REQUIRE(pool_ctx.bg_worker_tasks.load(std::memory_order_relaxed) >= 3u);
                        WH3_REQUIRE(pool_ctx.bg_worker_mask.load(std::memory_order_relaxed) == 0xEu);
                }
            }
        }
    }

    // P2-09: Verify regenerated reference JSON matches checked-in test/vectors/wirehair_v3_reference_vectors.json byte-for-byte!
    {
        const char* cand_paths[] = {
#if defined(WH3_REFERENCE_VECTORS_PATH)
            WH3_REFERENCE_VECTORS_PATH,
#endif
            "test/vectors/wirehair_v3_reference_vectors.json",
            "../test/vectors/wirehair_v3_reference_vectors.json",
            "../../test/vectors/wirehair_v3_reference_vectors.json",
        };
        const char* found_vec = nullptr;
        for (const char* cp : cand_paths) {
            if (FILE* vf = std::fopen(cp, "rb")) {
                std::fclose(vf);
                found_vec = cp;
                break;
            }
        }
#if defined(WH3_REFERENCE_VECTORS_PATH)
        WH3_REQUIRE(found_vec != nullptr);
#endif
        if (found_vec != nullptr) {
            auto read_all = [](const char* path) {
                FILE* rf = std::fopen(path, "rb");
                WH3_REQUIRE(rf != nullptr);
                WH3_REQUIRE(std::fseek(rf, 0, SEEK_END) == 0);
                const long sz = std::ftell(rf);
                WH3_REQUIRE(sz > 0);
                WH3_REQUIRE(std::fseek(rf, 0, SEEK_SET) == 0);
                std::string buf(static_cast<size_t>(sz), '\0');
                WH3_REQUIRE(std::fread(buf.data(), 1u, static_cast<size_t>(sz), rf) == static_cast<size_t>(sz));
                WH3_REQUIRE(std::fclose(rf) == 0);
                return buf;
            };
            const std::string expected_json = read_all(found_vec);
            const std::string actual_json   = format_reference_vectors_json();
            WH3_REQUIRE(expected_json.size() == 13719u);
            WH3_REQUIRE(actual_json == expected_json);
        }
    }
}

std::string format_reference_vectors_json() {
    std::string out_json;
    out_json.reserve(16384u);
    auto append_fmt = [&out_json](const char* fmt, ...) {
        va_list ap;
        va_start(ap, fmt);
        va_list ap2;
        va_copy(ap2, ap);
        const int n = std::vsnprintf(nullptr, 0u, fmt, ap);
        va_end(ap);
        WH3_REQUIRE(n >= 0);
        const size_t old_sz = out_json.size();
        out_json.resize(old_sz + static_cast<size_t>(n));
        const int n2 = std::vsnprintf(out_json.data() + old_sz, static_cast<size_t>(n) + 1u, fmt, ap2);
        va_end(ap2);
        WH3_REQUIRE(n2 == n);
    };
    auto hex_str = [](const uint8_t* p, size_t n) {
        std::string h;
        h.reserve(n * 2u);
        static constexpr char kHex[] = "0123456789abcdef";
        for (size_t i = 0u; i < n; ++i) {
            h.push_back(kHex[p[i] >> 4u]);
            h.push_back(kHex[p[i] & 0xFu]);
        }
        return h;
    };

    append_fmt("{\n");
    append_fmt("  \"format\": \"wirehair_v3_interop_vectors_v1\",\n");
    append_fmt("  \"encoding_version\": %u,\n", WIREHAIR_V3_ENCODING_VERSION);
    append_fmt("  \"profile_id_hex\": \"0x%016llx\",\n",
                 static_cast<unsigned long long>(WIREHAIR_V3_PROFILE_DEFAULT));
    append_fmt("  \"profile_ascii\": \"WHV3K002\",\n");

    append_fmt("  \"golden_boundaries_s64\": [\n");
    const size_t n_gb = sizeof(kGoldenBoundaries) / sizeof(kGoldenBoundaries[0]);
    for (size_t i = 0u; i < n_gb; ++i) {
        const auto& gb = kGoldenBoundaries[i];
        append_fmt("    {\"K\": %u, \"seed_hex\": \"0x%08x\", \"repair_ids\": [%u, %u, %u, 4294967295], \"wire_digest64_hex\": \"0x%016llx\"}%s\n",
                     gb.K, 0x20261216u ^ gb.K, gb.K, gb.K + 1u, gb.K + 17u,
                     static_cast<unsigned long long>(gb.expected_digest),
                     (i + 1u < n_gb) ? "," : "");
    }
    append_fmt("  ],\n");

    struct FullByteSpec { uint32_t K; uint32_t S; uint32_t final_S; uint32_t seed; };
    const FullByteSpec byte_specs[] = {
        { 2u,  7u,  7u, 0u},
        { 4u, 31u, 19u, 0u},
        {16u, 32u, 32u, 0u},
        {32u, 33u, 29u, 0u},
        {63u, 64u, 64u, 0u},
        {64u, 64u, 61u, 0u},
    };
    append_fmt("  \"byte_exact_packet_vectors\": [\n");
    const size_t n_bs = sizeof(byte_specs) / sizeof(byte_specs[0]);
    for (size_t bi = 0u; bi < n_bs; ++bi) {
        const auto& sp = byte_specs[bi];
        const uint64_t mb = static_cast<uint64_t>(sp.K - 1u) * sp.S + sp.final_S;
        AlignedBuf msg(static_cast<size_t>(mb));
        for (size_t j = 0u; j < msg.len; ++j) {
            msg.ptr[j] = static_cast<uint8_t>((j * 131u + sp.K * 17u + sp.S) & 0xFFu);
        }
        WirehairV3Descriptor desc{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&desc, 0ULL, mb, sp.S, sp.seed) == WirehairV3_Success);
        uint8_t desc_wire[32];
        WH3_REQUIRE(wirehair_v3_descriptor_serialize(&desc, desc_wire, sizeof(desc_wire)) == WirehairV3_Success);

        WirehairV3Requirements ereq{};
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&desc, nullptr, &ereq) == WirehairV3_Success);
        AlignedBuf ea(static_cast<size_t>(ereq.arena_bytes)), r0(sp.S), r1(sp.S), r_hi(sp.S);
        WirehairV3Encoder* enc = nullptr;
        WH3_REQUIRE(wirehair_v3_encoder_init(&desc, msg.ptr, nullptr, ea.ptr, ea.len, &enc) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, sp.K,       r0.ptr,   sp.S, nullptr) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, sp.K + 1u,  r1.ptr,   sp.S, nullptr) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, sp.K + 99u, r_hi.ptr, sp.S, nullptr) == WirehairV3_Success);

        append_fmt("    {\n");
        append_fmt("      \"K\": %u, \"S\": %u, \"final_block_bytes\": %u, \"message_bytes\": %llu, \"seed\": %u,\n",
                     sp.K, sp.S, sp.final_S, static_cast<unsigned long long>(mb), sp.seed);
        append_fmt("      \"descriptor_32b_hex\": \"%s\",\n", hex_str(desc_wire, 32u).c_str());
        append_fmt("      \"message_digest64_hex\": \"0x%016llx\",\n",
                     static_cast<unsigned long long>(compute_wire_digest64(msg.ptr, msg.len)));
        append_fmt("      \"repairs\": [\n");
        append_fmt("        {\"packet_id\": %u, \"hex\": \"%s\"},\n", sp.K,       hex_str(r0.ptr,   sp.S).c_str());
        append_fmt("        {\"packet_id\": %u, \"hex\": \"%s\"},\n", sp.K + 1u,  hex_str(r1.ptr,   sp.S).c_str());
        append_fmt("        {\"packet_id\": %u, \"hex\": \"%s\"}\n",  sp.K + 99u, hex_str(r_hi.ptr, sp.S).c_str());
        append_fmt("      ]\n");
        append_fmt("    }%s\n", (bi + 1u < n_bs) ? "," : "");
    }
    append_fmt("  ],\n");

    const auto dec_wits = get_mined_decode_witnesses();
    append_fmt("  \"mined_decode_recovery_witnesses\": [\n");
    for (size_t wi = 0u; wi < dec_wits.size(); ++wi) {
        const auto& w = dec_wits[wi];
        constexpr uint32_t S = 31u;
        const uint64_t mb = static_cast<uint64_t>(w.K) * S;
        AlignedBuf msg(static_cast<size_t>(mb));
        for (size_t j = 0u; j < msg.len; ++j) {
            msg.ptr[j] = static_cast<uint8_t>((j * 73u + w.K * 29u + 11u) & 0xFFu);
        }
        WirehairV3Descriptor desc{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&desc, 0ULL, mb, S, w.seed) == WirehairV3_Success);
        WirehairV3Requirements ereq{};
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&desc, nullptr, &ereq) == WirehairV3_Success);
        AlignedBuf ea(static_cast<size_t>(ereq.arena_bytes)), pkts(w.pkt_ids.size() * S);
        WirehairV3Encoder* enc = nullptr;
        WH3_REQUIRE(wirehair_v3_encoder_init(&desc, msg.ptr, nullptr, ea.ptr, ea.len, &enc) == WirehairV3_Success);
        for (size_t i = 0u; i < w.pkt_ids.size(); ++i) {
            WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, w.pkt_ids[i], pkts.ptr + i * S, S, nullptr) == WirehairV3_Success);
        }
        append_fmt("    {\n");
        append_fmt("      \"class\": \"%s\",\n", w.cls);
        append_fmt("      \"note\": \"%s\",\n", w.note);
        append_fmt("      \"K\": %u, \"seed\": %u, \"extra_packets_to_solve\": %u,\n",
                     w.K, w.seed, w.extra_needed);
        append_fmt("      \"s31_packets_digest64_hex\": \"0x%016llx\",\n",
                     static_cast<unsigned long long>(compute_wire_digest64(pkts.ptr, pkts.len)));
        append_fmt("      \"packet_ids\": [");
        for (size_t i = 0u; i < w.pkt_ids.size(); ++i) {
            append_fmt("%u%s", w.pkt_ids[i], (i + 1u < w.pkt_ids.size()) ? ", " : "");
        }
        append_fmt("]\n");
        append_fmt("    }%s\n", (wi + 1u < dec_wits.size()) ? "," : "");
    }
    append_fmt("  ],\n");

    const auto bad_wits = get_mined_bad_seed_witnesses();
    append_fmt("  \"mined_encoder_bad_seed_witnesses\": [\n");
    for (size_t bi = 0u; bi < bad_wits.size(); ++bi) {
        const auto& bw = bad_wits[bi];
        append_fmt("    {\"class\": \"class4_encoder_bad_seed_retry\", \"K\": %u, \"bad_seed\": %u, \"expected_bad_result\": \"WirehairV3_BadSeed\", \"retry_seed\": %u, \"expected_retry_result\": \"WirehairV3_Success\"}%s\n",
                     bw.K, bw.bad_seed, bw.retry_seed, (bi + 1u < bad_wits.size()) ? "," : "");
    }
    append_fmt("  ]\n");
    append_fmt("}\n");
    return out_json;
}

void dump_reference_vectors_json(const char* out_path) {
    const std::string json = format_reference_vectors_json();
    FILE* f = std::fopen(out_path, "wb");
    WH3_REQUIRE(f != nullptr);
    WH3_REQUIRE(std::fwrite(json.data(), 1u, json.size(), f) == json.size());
    WH3_REQUIRE(std::fflush(f) == 0);
    WH3_REQUIRE(std::ferror(f) == 0);
    WH3_REQUIRE(std::fclose(f) == 0);
    std::printf("Wrote Wirehair V3 reference + mined-failure JSON vectors to %s\n", out_path);
}


// ============================================================================
// Suite [15/15]: Wave-6 WHV3K002 Single-Profile, D-lo h=48 & Output Projection Regressions
// ============================================================================

// Round-3 Regression Suite:
//   - WH-BUG-01: Wave-split custom 4-thread WirehairV3Exec (Wave 0 -> threads {0,1},
//                Wave 1+ -> threads {2,3}, release/acquire join without lock RMW) on
//                NT-eligible >= 16 MiB / 32 MiB encode & L3-slab decode.
//   - WH-BUG-03: Non-slab ISA (Scalar/SSSE3) decoder arena omits L3-slab inflation, and
//                1T K=4096, S=4096 L100 (extra > 0) keeps compact == false.
//   - WH-OPT-01..03,05: Cross-ISA deg-5 & deg-6 multi-stripe repair parity (Pc16 + Pc32)
//                       and MT L3-slab extra_pivs + odd-tail panel decode parity.
class WaveSplitNtPool {
public:
    WaveSplitNtPool() {
        for (uint32_t p = 0u; p < 2u; ++p) {
            pair_epoch_[p].store(0u, std::memory_order_relaxed);
            next_pair_epoch_[p] = 0u;
        }
        for (uint32_t w = 0u; w < 4u; ++w) {
            done_epoch_[w].store(0u, std::memory_order_relaxed);
        }
        for (uint32_t w = 0u; w < 4u; ++w) {
            threads_[w] = std::thread([this, w]() { worker_loop(w); });
        }
    }

    ~WaveSplitNtPool() {
        stop_.store(true, std::memory_order_release);
        pair_epoch_[0].fetch_add(1u, std::memory_order_acq_rel);
        pair_epoch_[1].fetch_add(1u, std::memory_order_acq_rel);
        for (uint32_t w = 0u; w < 4u; ++w) {
            if (threads_[w].joinable()) threads_[w].join();
        }
    }

    void reset_waves() noexcept {
        wave_counter_.store(0u, std::memory_order_relaxed);
    }

    WirehairV3Exec as_exec() noexcept {
        WirehairV3Exec ex{};
        ex.parallel_for = &WaveSplitNtPool::trampoline;
        ex.exec_ctx     = this;
        ex.max_workers  = 4u;
        return ex;
    }

private:
    struct PairDesc {
        WirehairV3TaskFn fn{nullptr};
        void*            ctx{nullptr};
        uint32_t         count{0u};
    };

    static void trampoline(void* exec_ctx, uint32_t task_count, WirehairV3TaskFn fn, void* task_ctx) {
        if (task_count == 0u || fn == nullptr) return;
        auto* self = static_cast<WaveSplitNtPool*>(exec_ctx);
        if (task_count == 1u) {
            fn(task_ctx, 0u);
            return;
        }
        const uint32_t wave      = self->wave_counter_.fetch_add(1u, std::memory_order_relaxed);
        const uint32_t pair_idx  = wave & 1u;
        const uint32_t pair_base = pair_idx * 2u;
        self->pair_desc_[pair_idx].fn    = fn;
        self->pair_desc_[pair_idx].ctx   = task_ctx;
        self->pair_desc_[pair_idx].count = task_count;
        const uint32_t ep = ++self->next_pair_epoch_[pair_idx];
        // Release work descriptor strictly via store-release (zero lock-prefixed RMW).
        self->pair_epoch_[pair_idx].store(ep, std::memory_order_release);

        // Join active worker pair strictly via load-acquire spin (zero lock-prefixed RMW on join!).
        while (self->done_epoch_[pair_base].load(std::memory_order_acquire) < ep ||
               self->done_epoch_[pair_base + 1u].load(std::memory_order_acquire) < ep) {
            std::this_thread::yield();
        }
    }

    void worker_loop(uint32_t wid) {
        const uint32_t pair_idx = wid >> 1u;
        const uint32_t lane     = wid & 1u;
        uint32_t seen = 0u;
        for (;;) {
            uint32_t ep = pair_epoch_[pair_idx].load(std::memory_order_acquire);
            while (ep == seen) {
                if (stop_.load(std::memory_order_acquire)) return;
                std::this_thread::yield();
                ep = pair_epoch_[pair_idx].load(std::memory_order_acquire);
            }
            if (stop_.load(std::memory_order_acquire)) return;
            seen = ep;
            const uint32_t n    = pair_desc_[pair_idx].count;
            WirehairV3TaskFn fn = pair_desc_[pair_idx].fn;
            void* ctx           = pair_desc_[pair_idx].ctx;
            for (uint32_t idx = lane; idx < n; idx += 2u) {
                fn(ctx, idx);
            }
            // Signal completion strictly via release store (no XCHG/LOCK barrier!).
            done_epoch_[wid].store(ep, std::memory_order_release);
        }
    }

    std::thread threads_[4];
    alignas(64) std::atomic<uint32_t> pair_epoch_[2];
    alignas(64) std::atomic<uint32_t> done_epoch_[4];
    alignas(64) PairDesc pair_desc_[2];
    uint32_t next_pair_epoch_[2]{0u, 0u};
    std::atomic<uint32_t> wave_counter_{0u};
    std::atomic<bool> stop_{false};
};

void test_round3_regressions(bool fast_mode) {
    std::printf("[15b] Round-3 regressions (WH-BUG-01 wave-split NT sfence, WH-BUG-03 L3-slab/compact, WH-OPT-01..05)...\n");

    // 1. WH-BUG-01: Wave-split 4T pool on >= 32 MiB NT encode and >= 16 MiB L3-slab NT decode.
    {
        WaveSplitNtPool split_pool;
        constexpr uint32_t K = 4096u;
        constexpr uint32_t S = 4096u;
        const uint64_t msg_bytes = static_cast<uint64_t>(K) * S; // 16 MiB
        AlignedBuf msg(static_cast<size_t>(msg_bytes));
        fill_pattern(msg.ptr, msg.len, 0xB0601ULL);

        WirehairV3Descriptor desc{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&desc, 0ULL, msg_bytes, S, 7u) == WirehairV3_Success);

        WirehairV3EncoderOptions eopts_mt{};
        eopts_mt.exec = split_pool.as_exec();
        WirehairV3Requirements er_mt{}, er_1t{};
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&desc, &eopts_mt, &er_mt) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&desc, nullptr, &er_1t) == WirehairV3_Success);

        AlignedBuf ea_mt(static_cast<size_t>(er_mt.arena_bytes));
        AlignedBuf ea_1t(static_cast<size_t>(er_1t.arena_bytes));
        WirehairV3Encoder* enc_mt = nullptr;
        WirehairV3Encoder* enc_1t = nullptr;
        split_pool.reset_waves();
        WH3_REQUIRE(wirehair_v3_encoder_init(&desc, msg.ptr, &eopts_mt, ea_mt.ptr, ea_mt.len, &enc_mt) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_encoder_init(&desc, msg.ptr, nullptr, ea_1t.ptr, ea_1t.len, &enc_1t) == WirehairV3_Success);

        // 32 MiB 64B-aligned batch output triggers multi-wave NT streaming stores.
        const uint32_t rep_cnt = fast_mode ? 4096u : 8192u;
        AlignedBuf rep_mt(static_cast<size_t>(rep_cnt) * S);
        AlignedBuf rep_1t(static_cast<size_t>(rep_cnt) * S);
        std::memset(rep_mt.ptr, 0x5Au, rep_mt.len);
        std::memset(rep_1t.ptr, 0xA5u, rep_1t.len);

        split_pool.reset_waves();
        WH3_REQUIRE(wirehair_v3_encoder_emit_range(enc_mt, K, rep_cnt, rep_mt.ptr, S) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_encoder_emit_range(enc_1t, K, rep_cnt, rep_1t.ptr, S) == WirehairV3_Success);
        WH3_REQUIRE(std::memcmp(rep_mt.ptr, rep_1t.ptr, rep_mt.len) == 0);

        // 16 MiB 64B-aligned external output L3-slab decode (L100 -> 100% missing_slots NT scatter + extra_pivs gather).
        AlignedBuf ext_out(static_cast<size_t>(msg_bytes));
        std::memset(ext_out.ptr, 0xCCu, ext_out.len);
        WirehairV3DecoderOptions dopts{};
        dopts.max_extra_repairs     = 32u;
        dopts.use_external_output   = 1u;
        dopts.external_output_buf   = ext_out.ptr;
        dopts.external_output_bytes = msg_bytes;
        dopts.exec                  = split_pool.as_exec();

        WirehairV3Requirements dr{};
        WH3_REQUIRE(wirehair_v3_decoder_requirements(&desc, &dopts, &dr) == WirehairV3_Success);
        AlignedBuf da(static_cast<size_t>(dr.arena_bytes));
        WirehairV3Decoder* dec = nullptr;
        WH3_REQUIRE(wirehair_v3_decoder_init(&desc, &dopts, da.ptr, da.len, &dec) == WirehairV3_Success);

        split_pool.reset_waves();
        bool decoded = false;
        for (uint32_t i = 0u; i < K + 16u; ++i) {
            const uint8_t* pkt = rep_1t.ptr + static_cast<size_t>(i) * S;
            const WirehairV3Result rc = wirehair_v3_decoder_push_packet(dec, K + i, pkt, S);
            if (rc == WirehairV3_Success) {
                decoded = true;
                break;
            }
            WH3_REQUIRE(rc == WirehairV3_NeedMore);
        }
        WH3_REQUIRE(decoded);
        WH3_REQUIRE(std::memcmp(ext_out.ptr, msg.ptr, msg.len) == 0);
    }

    // 2. WH-BUG-03: Non-slab ISAs omit L3-slab arena padding, and 1T K=4096 S=4096 L100 keeps compact == false.
    {
        WirehairV3Descriptor desc8k{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&desc8k, 0ULL, 8192ULL * 4096ULL, 4096u, 1u) == WirehairV3_Success);
        auto query_dec_arena = [&](WirehairV3IsaOverride isa) -> uint64_t {
            WirehairV3DecoderOptions o{};
            o.max_extra_repairs   = 16u;
            o.isa_override        = isa;
            o.use_external_output = 1u;
            // Probe 2T requirements via dummy non-null parallel_for callback (G = 8 vs 2 workers => >3 MiB L3 slab).
            o.exec.parallel_for   = [](void*, uint32_t, WirehairV3TaskFn, void*) {};
            o.exec.max_workers    = 2u;
            WirehairV3Requirements r{};
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&desc8k, &o, &r) == WirehairV3_Success);
            return r.arena_bytes;
        };
        const uint64_t scalar_arena = query_dec_arena(WirehairV3Isa_Scalar);
        if (wirehair_v3_active_isa_name(WirehairV3Isa_SSSE3) != nullptr) {
            const uint64_t ssse3_arena = query_dec_arena(WirehairV3Isa_SSSE3);
            WH3_REQUIRE(ssse3_arena == scalar_arena);
        }
        if (wirehair_v3_active_isa_name(WirehairV3Isa_AVX2) != nullptr) {
            const uint64_t avx2_arena = query_dec_arena(WirehairV3Isa_AVX2);
            // AVX2 enables L3 slab (16 * d_str_b > 2 MiB at K=8192), whereas Scalar omits it.
            WH3_REQUIRE(avx2_arena >= scalar_arena + (2ULL << 20));
        }
        if (wirehair_v3_active_isa_name(WirehairV3Isa_NEON) != nullptr) {
            const uint64_t neon_arena = query_dec_arena(WirehairV3Isa_NEON);
            WH3_REQUIRE(neon_arena >= scalar_arena + (2ULL << 20));
        }

        // 1T K=4096, S=4096 at L100 with extra > 0: must drop back to base_workers_tot_b so compact == false!
        constexpr uint32_t K = 4096u;
        constexpr uint32_t S = 4096u;
        const uint64_t msg_bytes = static_cast<uint64_t>(K) * S;
        AlignedBuf msg(static_cast<size_t>(msg_bytes));
        fill_pattern(msg.ptr, msg.len, 0xB0603ULL);

        // Pick a seed where pure repairs K..K+K-1 need >= 1 extra packet at K+0 (or test across seeds until extra > 0).
        WirehairV3Descriptor desc4k{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&desc4k, 0ULL, msg_bytes, S, 11u) == WirehairV3_Success);
        WirehairV3Requirements er{};
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&desc4k, nullptr, &er) == WirehairV3_Success);
        AlignedBuf ea(static_cast<size_t>(er.arena_bytes));
        WirehairV3Encoder* enc = nullptr;
        WH3_REQUIRE(wirehair_v3_encoder_init(&desc4k, msg.ptr, nullptr, ea.ptr, ea.len, &enc) == WirehairV3_Success);

        WirehairV3DecoderOptions dopts{};
        dopts.max_extra_repairs = 16u;
        WirehairV3Requirements dr{};
        WH3_REQUIRE(wirehair_v3_decoder_requirements(&desc4k, &dopts, &dr) == WirehairV3_Success);
        AlignedBuf da(static_cast<size_t>(dr.arena_bytes));
        WirehairV3Decoder* dec = nullptr;
        WH3_REQUIRE(wirehair_v3_decoder_init(&desc4k, &dopts, da.ptr, da.len, &dec) == WirehairV3_Success);

        // Reserve & commit K + 16 repair slots (worst-case max_extra_repairs = 16, miss_cnt = K => extra > 0)
        // before calling try_decode(), and verify 1T drops L3-slab padding to keep compact == false!
        for (uint32_t i = 0u; i < K + 16u; ++i) {
            uint32_t slot = 0u, cap = 0u;
            void* buf = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &slot, &buf, &cap) == WirehairV3_Success);
            WH3_REQUIRE(cap >= S);
            WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, K + i, buf, S, nullptr) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, slot, K + i, S) == WirehairV3_NeedMore);
        }
        WH3_REQUIRE(wirehair_v3_decoder_try_decode(dec) == WirehairV3_Success);
        const auto* dbase = reinterpret_cast<const wirehair::v3::Wh3DecoderBase*>(dec);
        WH3_REQUIRE(dbase->decoded_ready != 0u);
        WH3_REQUIRE(dbase->last_solve_compact == 0u);
        const void* view_ptr = nullptr;
        uint64_t view_len = 0u;
        WH3_REQUIRE(wirehair_v3_decoder_message_view(dec, &view_ptr, &view_len) == WirehairV3_Success);
        WH3_REQUIRE(view_len == msg_bytes && std::memcmp(view_ptr, msg.ptr, msg.len) == 0);
    }

    // 3. WH-OPT-01..03, 05: Cross-ISA multi-stripe deg-5/deg-6 batch emit & odd-tail L3-slab decode parity.
    {
        const WirehairV3IsaOverride all_isas[] = {
            WirehairV3Isa_SSSE3,
            WirehairV3Isa_AVX2,
            WirehairV3Isa_AVX2_GFNI,
            WirehairV3Isa_AVX512,
            WirehairV3Isa_AVX512_GFNI,
            WirehairV3Isa_NEON,
            WirehairV3Isa_NEON_PMULL,
            WirehairV3Isa_NEON_SHA3,
        };
        struct EmitCase { uint32_t K; uint32_t S; uint32_t count; };
        const EmitCase cases[] = {
            {   64u, 8192u, 24u}, // deg == 6 small-K multi-stripe
            {  128u, 8192u, 20u}, // deg == 6 boundary
            { 2048u, 4096u, 32u}, // deg == 5 Pc16 multi-stripe
            {60000u,  256u, 24u}, // deg == 5 Pc32 u32 multi-stripe
        };
        for (const auto& tc : cases) {
            if (fast_mode && tc.K >= 60000u) continue;
            const uint64_t mb = static_cast<uint64_t>(tc.K) * tc.S;
            AlignedBuf msg(static_cast<size_t>(mb));
            fill_pattern(msg.ptr, msg.len, 0x09701ULL ^ tc.K);
            WirehairV3Descriptor d{};
            WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0ULL, mb, tc.S, 3u) == WirehairV3_Success);

            WirehairV3EncoderOptions eo_sc{};
            eo_sc.isa_override = WirehairV3Isa_Scalar;
            WirehairV3Requirements er_sc{};
            WH3_REQUIRE(wirehair_v3_encoder_requirements(&d, &eo_sc, &er_sc) == WirehairV3_Success);
            AlignedBuf ea_sc(static_cast<size_t>(er_sc.arena_bytes));
            WirehairV3Encoder* enc_sc = nullptr;
            WH3_REQUIRE(wirehair_v3_encoder_init(&d, msg.ptr, &eo_sc, ea_sc.ptr, ea_sc.len, &enc_sc) == WirehairV3_Success);
            AlignedBuf ref_out(static_cast<size_t>(tc.count) * tc.S);
            WH3_REQUIRE(wirehair_v3_encoder_emit_range(enc_sc, tc.K, tc.count, ref_out.ptr, tc.S) == WirehairV3_Success);

            for (WirehairV3IsaOverride isa : all_isas) {
                if (wirehair_v3_active_isa_name(isa) == nullptr) continue;
                WirehairV3EncoderOptions eo{};
                eo.isa_override = isa;
                WirehairV3Requirements er{};
                WH3_REQUIRE(wirehair_v3_encoder_requirements(&d, &eo, &er) == WirehairV3_Success);
                AlignedBuf ea(static_cast<size_t>(er.arena_bytes));
                WirehairV3Encoder* enc = nullptr;
                WH3_REQUIRE(wirehair_v3_encoder_init(&d, msg.ptr, &eo, ea.ptr, ea.len, &enc) == WirehairV3_Success);
                AlignedBuf got_out(static_cast<size_t>(tc.count) * tc.S);
                WH3_REQUIRE(wirehair_v3_encoder_emit_range(enc, tc.K, tc.count, got_out.ptr, tc.S) == WirehairV3_Success);
                WH3_REQUIRE(std::memcmp(got_out.ptr, ref_out.ptr, ref_out.len) == 0);
            }
        }

        // Odd-tail (S = 4103 = 64*64 + 7) + 4T L3-slab L50 decode across all active ISAs (WH-OPT-02/03/05c).
        WaveSplitNtPool pool4;
        constexpr uint32_t Kt = 4096u;
        constexpr uint32_t St = 4103u;
        const uint64_t mbt = static_cast<uint64_t>(Kt - 1u) * St + 2053u;
        AlignedBuf msgt(static_cast<size_t>(mbt));
        fill_pattern(msgt.ptr, msgt.len, 0x09705ULL);
        WirehairV3Descriptor dt{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&dt, 0ULL, mbt, St, 19u) == WirehairV3_Success);
        WirehairV3Requirements ert{};
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&dt, nullptr, &ert) == WirehairV3_Success);
        AlignedBuf eat(static_cast<size_t>(ert.arena_bytes));
        WirehairV3Encoder* enct = nullptr;
        WH3_REQUIRE(wirehair_v3_encoder_init(&dt, msgt.ptr, nullptr, eat.ptr, eat.len, &enct) == WirehairV3_Success);

        for (WirehairV3IsaOverride isa : all_isas) {
            if (wirehair_v3_active_isa_name(isa) == nullptr) continue;
            AlignedBuf out_t(static_cast<size_t>(Kt) * St);
            WirehairV3DecoderOptions dopts{};
            dopts.max_extra_repairs     = 32u;
            dopts.isa_override          = isa;
            dopts.use_external_output   = 1u;
            dopts.external_output_buf   = out_t.ptr;
            dopts.external_output_bytes = out_t.len;
            dopts.exec                  = pool4.as_exec();
            WirehairV3Requirements drt{};
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&dt, &dopts, &drt) == WirehairV3_Success);
            AlignedBuf dat(static_cast<size_t>(drt.arena_bytes)), pkt(St);
            WirehairV3Decoder* dect = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_init(&dt, &dopts, dat.ptr, dat.len, &dect) == WirehairV3_Success);

            bool ok = false;
            for (uint32_t pid = 1u; pid < Kt; pid += 2u) {
                uint32_t plen = 0u;
                WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enct, pid, pkt.ptr, St, &plen) == WirehairV3_Success);
                WH3_REQUIRE(wirehair_v3_decoder_push_packet(dect, pid, pkt.ptr, plen) == WirehairV3_NeedMore);
            }
            for (uint32_t rid = Kt; rid < Kt + Kt; ++rid) {
                WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enct, rid, pkt.ptr, St, nullptr) == WirehairV3_Success);
                const WirehairV3Result rc = wirehair_v3_decoder_push_packet(dect, rid, pkt.ptr, St);
                if (rc == WirehairV3_Success) {
                    ok = true;
                    break;
                }
                WH3_REQUIRE(rc == WirehairV3_NeedMore);
            }
            WH3_REQUIRE(ok);
            WH3_REQUIRE(std::memcmp(out_t.ptr, msgt.ptr, msgt.len) == 0);
        }
    }
}

void test_wave6_wh3k002_and_projection_regressions(bool fast_mode) {
    std::printf("[15/15] Wave-6 WHV3K002 Fail-Closed, D-lo h=48 Witnesses & Output Projection Regressions...\n");

    // 1. WHV3K002 Single-Profile & Retired WHV3K001 Fail-Closed Contract
    {
        constexpr uint64_t kRetiredWhv3k001 = 0x574856334B303031ULL;
        constexpr uint64_t kActiveWhv3k002  = 0x574856334B303032ULL;
        WH3_REQUIRE(WIREHAIR_V3_PROFILE_DEFAULT == kActiveWhv3k002);

        WirehairV3Descriptor d{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&d, kRetiredWhv3k001, 64u * 64u, 64u, 0u) ==
                    WirehairV3_UnsupportedProfile);
        WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0ULL, 64u * 64u, 64u, 0u) == WirehairV3_Success);
        WH3_REQUIRE(d.profile_id == kActiveWhv3k002);

        uint8_t wire[WIREHAIR_V3_DESCRIPTOR_BYTES]{};
        WH3_REQUIRE(wirehair_v3_descriptor_serialize(&d, wire, sizeof(wire)) == WirehairV3_Success);
        for (uint32_t b = 0u; b < 8u; ++b) {
            wire[8u + b] = static_cast<uint8_t>((kRetiredWhv3k001 >> (b * 8u)) & 0xFFu);
        }
        WirehairV3Descriptor d_parsed{};
        WH3_REQUIRE(wirehair_v3_descriptor_validate(wire, sizeof(wire), &d_parsed) ==
                    WirehairV3_UnsupportedProfile);

        WirehairV3PlanRequirements preq{};
        WH3_REQUIRE(wirehair_v3_plan_requirements(kRetiredWhv3k001, 64u, 0u, nullptr, &preq) ==
                    WirehairV3_UnsupportedProfile);
        AlignedBuf dummy_arena(65536u);
        WirehairV3EncoderPlan* bad_plan = reinterpret_cast<WirehairV3EncoderPlan*>(0x1);
        WH3_REQUIRE(wirehair_v3_plan_init(kRetiredWhv3k001, 64u, 0u, nullptr,
                                          dummy_arena.ptr, dummy_arena.len, &bad_plan) ==
                    WirehairV3_UnsupportedProfile);
        WH3_REQUIRE(bad_plan == nullptr);

        WirehairV3Descriptor d_tampered = d;
        d_tampered.profile_id = kRetiredWhv3k001;
        WirehairV3Requirements ereq{}, dreq{};
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&d_tampered, nullptr, &ereq) ==
                    WirehairV3_UnsupportedProfile);
        WH3_REQUIRE(wirehair_v3_decoder_requirements(&d_tampered, nullptr, &dreq) ==
                    WirehairV3_UnsupportedProfile);
        AlignedBuf msg(64u * 64u);
        WirehairV3Encoder* bad_enc = reinterpret_cast<WirehairV3Encoder*>(0x1);
        WirehairV3Decoder* bad_dec = reinterpret_cast<WirehairV3Decoder*>(0x1);
        WH3_REQUIRE(wirehair_v3_encoder_init(&d_tampered, msg.ptr, nullptr,
                                             dummy_arena.ptr, dummy_arena.len, &bad_enc) ==
                    WirehairV3_UnsupportedProfile);
        WH3_REQUIRE(bad_enc == nullptr);
        WH3_REQUIRE(wirehair_v3_decoder_init(&d_tampered, nullptr,
                                             dummy_arena.ptr, dummy_arena.len, &bad_dec) ==
                    WirehairV3_UnsupportedProfile);
        WH3_REQUIRE(bad_dec == nullptr);

        // Bijective seed-offset involution check: distinct caller seeds map to distinct PRF subkeys!
        const auto* kt0 = wirehair::v3::select_wh3_kernels(static_cast<uint32_t>(WirehairV3Isa_Scalar));
        for (uint32_t k_chk : {2u, 64u, 256u, 1585u, 2033u, 4097u, 10546u, 59903u, 262144u}) {
            wirehair::v3::Wh3PrfKeys k_s0{}, k_s1{}, k_s2{};
            wirehair::v3::wh3_derive_prf_keys_konly(kActiveWhv3k002, 0u, k_chk, *kt0, &k_s0);
            wirehair::v3::wh3_derive_prf_keys_konly(kActiveWhv3k002, 1u, k_chk, *kt0, &k_s1);
            wirehair::v3::wh3_derive_prf_keys_konly(kActiveWhv3k002, 0xA5A55A5Au, k_chk, *kt0, &k_s2);
            WH3_REQUIRE(k_s0.sup_k0 != k_s1.sup_k0 || k_s0.sup_k1 != k_s1.sup_k1);
            WH3_REQUIRE(k_s0.sup_k0 != k_s2.sup_k0 || k_s0.sup_k1 != k_s2.sup_k1);
            WH3_REQUIRE(k_s1.sup_k0 != k_s2.sup_k0 || k_s1.sup_k1 != k_s2.sup_k1);
        }
    }

    // 2. Output Projection Multi-ISA Parity:
    //    - Non-monotone / interleaved `piv_cols` & `free_cols` via staged surplus `K + surplus` (`q_chk > 0`,
    //      `r > 64, f > 0, u > 128`) committed via `reserve_slot` + `commit_slot` BEFORE `try_decode`!
    //    - 1-word Folded (`m <= 64, m < 2*L`), 1-word Ordinary (`S=256 -> L=4, m=16 >= 2*L`),
    //      and 2-word `Wh3Tag96` Ordinary (`64 < m <= 96`)
    //    - Pure-peeled missing systematic blocks (`proj_extra_rows`) + `S-TAIL` (`S=1415`) + 1T & 4T MT + Pc32!
    {
        const auto isa_pairs = collect_live_isa_pairs();
        SimpleThreadPool pool4t(4u);

        struct ProjCase {
            uint32_t K;
            uint32_t S;
            uint32_t final_S;
            uint32_t m_miss;
            uint32_t surplus;
            uint32_t seed;
            bool     use_mt;
        };
        const ProjCase cases[] = {
            { 1024u, 1415u, 1399u,  1u, 0u, 0x601u, false},
            { 1024u, 1415u,   17u, 16u, 4u, 0x602u, false},
            { 1025u, 1408u, 1408u, 24u, 6u, 0x603u, false},
            { 1025u,  256u,  251u, 16u, 3u, 0x604u, false},
            { 2049u, 1415u,   63u, 73u, 5u, 0x605u, false},
            { 2049u, 1408u, 1408u, 96u, 2u, 0x606u, true },
            { 4096u, 1415u,    1u, 85u, 4u, 0x607u, true },
        };

        for (const auto& tc : cases) {
            const uint64_t msg_b = static_cast<uint64_t>(tc.K - 1u) * tc.S + tc.final_S;
            AlignedBuf msg(static_cast<size_t>(msg_b));
            fill_pattern(msg.ptr, msg.len, 0x900DCAFEULL ^ (static_cast<uint64_t>(tc.K) << 16u) ^ tc.seed);

            WirehairV3Descriptor desc{};
            WH3_REQUIRE(wirehair_v3_descriptor_init(&desc, 0ULL, msg_b, tc.S, tc.seed) == WirehairV3_Success);
            WirehairV3Requirements ereq{};
            WH3_REQUIRE(wirehair_v3_encoder_requirements(&desc, nullptr, &ereq) == WirehairV3_Success);
            AlignedBuf ea(static_cast<size_t>(ereq.arena_bytes));
            WirehairV3Encoder* enc = nullptr;
            WH3_REQUIRE(wirehair_v3_encoder_init(&desc, msg.ptr, nullptr, ea.ptr, ea.len, &enc) == WirehairV3_Success);

            std::vector<uint8_t> is_miss(tc.K, 0u);
            uint32_t picked = 0u;
            is_miss[tc.K - 1u] = 1u;
            ++picked;
            for (uint32_t step = 0u; picked < tc.m_miss; ++step) {
                const uint32_t cand = static_cast<uint32_t>(
                    (static_cast<uint64_t>(step) * 2654435761ULL + tc.seed) % (tc.K - 1u));
                if (is_miss[cand] == 0u) {
                    is_miss[cand] = 1u;
                    ++picked;
                }
            }

            const uint32_t need_rep = tc.m_miss + tc.surplus;
            AlignedBuf rep_buf(static_cast<size_t>(need_rep) * tc.S);
            for (uint32_t r = 0u; r < need_rep; ++r) {
                WH3_REQUIRE(wirehair_v3_encoder_emit_repair(
                    enc, tc.K + r * 3u, rep_buf.ptr + static_cast<size_t>(r) * tc.S, tc.S, nullptr) == WirehairV3_Success);
            }

            for (const auto& ip : isa_pairs) {
                AlignedBuf ext_out(static_cast<size_t>(tc.K) * tc.S);
                WirehairV3DecoderOptions dop{};
                dop.isa_override          = ip.ov;
                dop.max_extra_repairs     = 32u;
                dop.external_output_buf   = ext_out.ptr;
                dop.external_output_bytes = ext_out.len;
                if (tc.use_mt) {
                    dop.exec = pool4t.make_exec();
                }
                WirehairV3Requirements dreq{};
                WH3_REQUIRE(wirehair_v3_decoder_requirements(&desc, &dop, &dreq) == WirehairV3_Success);
                AlignedBuf da(static_cast<size_t>(dreq.arena_bytes));
                WirehairV3Decoder* dec = nullptr;
                WH3_REQUIRE(wirehair_v3_decoder_init(&desc, &dop, da.ptr, da.len, &dec) == WirehairV3_Success);

                // Stage all K + surplus equations via `reserve_slot` + `commit_slot` so `try_decode`
                // compiles the full overdetermined `q_chk == surplus` matrix (`r > 64, u > 128`) at once!
                for (uint32_t i = 0u; i < tc.K; ++i) {
                    if (is_miss[i] != 0u) continue;
                    const uint32_t blen = (i + 1u == tc.K) ? tc.final_S : tc.S;
                    uint32_t sl = 0u, cap = 0u;
                    void* sptr = nullptr;
                    WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl, &sptr, &cap) == WirehairV3_Success);
                    std::memcpy(sptr, msg.ptr + static_cast<size_t>(i) * tc.S, blen);
                    WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, sl, i, blen) == WirehairV3_NeedMore);
                }
                for (uint32_t r = 0u; r < need_rep; ++r) {
                    uint32_t sl = 0u, cap = 0u;
                    void* sptr = nullptr;
                    WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl, &sptr, &cap) == WirehairV3_Success);
                    std::memcpy(sptr, rep_buf.ptr + static_cast<size_t>(r) * tc.S, tc.S);
                    const WirehairV3Result cr = wirehair_v3_decoder_commit_slot(dec, sl, tc.K + r * 3u, tc.S);
                    WH3_REQUIRE(cr == WirehairV3_NeedMore || cr == WirehairV3_Success);
                }
                WH3_REQUIRE(wirehair_v3_decoder_try_decode(dec) == WirehairV3_Success);
                WH3_REQUIRE(std::memcmp(ext_out.ptr, msg.ptr, msg.len) == 0);
            }
        }

        // Pc32 (`K = 58,369`, `piv4_lo16` output projection at `S = 263`, `m = 8`):
        if (!fast_mode) {
            constexpr uint32_t K32 = 58369u, S32 = 263u, F32 = 19u;
            const uint64_t mb32 = static_cast<uint64_t>(K32 - 1u) * S32 + F32;
            AlignedBuf msg32(static_cast<size_t>(mb32));
            fill_pattern(msg32.ptr, msg32.len, 0x58369ULL);
            WirehairV3Descriptor d32{};
            WH3_REQUIRE(wirehair_v3_descriptor_init(&d32, 0ULL, mb32, S32, 0x3201u) == WirehairV3_Success);
            WirehairV3Requirements er32{}, dr32{};
            WH3_REQUIRE(wirehair_v3_encoder_requirements(&d32, nullptr, &er32) == WirehairV3_Success);
            AlignedBuf ea32(static_cast<size_t>(er32.arena_bytes));
            WirehairV3Encoder* enc32 = nullptr;
            WH3_REQUIRE(wirehair_v3_encoder_init(&d32, msg32.ptr, nullptr, ea32.ptr, ea32.len, &enc32) == WirehairV3_Success);

            AlignedBuf ext_out32(static_cast<size_t>(K32) * S32);
            WirehairV3DecoderOptions dop32{};
            dop32.external_output_buf   = ext_out32.ptr;
            dop32.external_output_bytes = ext_out32.len;
            dop32.max_extra_repairs     = 32u;
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&d32, &dop32, &dr32) == WirehairV3_Success);
            AlignedBuf da32(static_cast<size_t>(dr32.arena_bytes));
            WirehairV3Decoder* dec32 = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_init(&d32, &dop32, da32.ptr, da32.len, &dec32) == WirehairV3_Success);

            const uint32_t drop8[8] = {0u, 17u, 1024u, 8191u, 16384u, 32768u, 58000u, K32 - 1u};
            for (uint32_t i = 0u; i < K32; ++i) {
                bool dropped = false;
                for (uint32_t dj : drop8) if (i == dj) { dropped = true; break; }
                if (dropped) continue;
                const uint32_t blen = (i + 1u == K32) ? F32 : S32;
                WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec32, i, msg32.ptr + static_cast<size_t>(i) * S32, blen) ==
                            WirehairV3_NeedMore);
            }
            AlignedBuf rep(S32);
            for (uint32_t r = 0u; r < 8u; ++r) {
                WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc32, K32 + r, rep.ptr, S32, nullptr) == WirehairV3_Success);
                const WirehairV3Result rc = wirehair_v3_decoder_push_packet(dec32, K32 + r, rep.ptr, S32);
                WH3_REQUIRE(rc == ((r + 1u == 8u) ? WirehairV3_Success : WirehairV3_NeedMore));
            }
            WH3_REQUIRE(std::memcmp(ext_out32.ptr, msg32.ptr, msg32.len) == 0);
        }
    }

    // 3. Zero-Copy `reserve_slot` (`slot_state == 2` & genuine systematic reservation `< K`),
    //    `final_block_bytes = 1..63` Sweep, and Transactional `NeedMore` / `CorruptPayload` Zero-Mutation!
    {
        // 3a. Exhaustive `final_block_bytes = 1..63` sweep (with `orig_id == K - 1` MISSING under active projection!)
        constexpr uint32_t K = 1024u;
        const uint32_t fb_step = fast_mode ? 3u : 1u;
        for (uint32_t fb = 1u; fb <= 63u; fb += fb_step) {
            const uint32_t S = (fb == 1u || fb == 7u || fb == 31u || fb == 63u) ? 1415u : (256u + (fb % 16u));
            const uint64_t mb = static_cast<uint64_t>(K - 1u) * S + fb;
            AlignedBuf msg(static_cast<size_t>(mb));
            fill_pattern(msg.ptr, msg.len, 0xFB0000ULL ^ fb);

            WirehairV3Descriptor desc{};
            WH3_REQUIRE(wirehair_v3_descriptor_init(&desc, 0ULL, mb, S, 0x4400u + fb) == WirehairV3_Success);
            WirehairV3Requirements ereq{}, dreq{};
            WH3_REQUIRE(wirehair_v3_encoder_requirements(&desc, nullptr, &ereq) == WirehairV3_Success);
            AlignedBuf ea(static_cast<size_t>(ereq.arena_bytes));
            WirehairV3Encoder* enc = nullptr;
            WH3_REQUIRE(wirehair_v3_encoder_init(&desc, msg.ptr, nullptr, ea.ptr, ea.len, &enc) == WirehairV3_Success);

            AlignedBuf ext_out(static_cast<size_t>(K) * S);
            WirehairV3DecoderOptions dop{};
            dop.external_output_buf   = ext_out.ptr;
            dop.external_output_bytes = ext_out.len;
            dop.max_extra_repairs     = 16u;
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&desc, &dop, &dreq) == WirehairV3_Success);
            AlignedBuf da(static_cast<size_t>(dreq.arena_bytes));
            WirehairV3Decoder* dec = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_init(&desc, &dop, da.ptr, da.len, &dec) == WirehairV3_Success);

            // Genuinely reserve a systematic slot `< K` (`reserved_sys_count == 1`) filled with `0xC3` canary!
            uint32_t tmp_extra[16]{};
            for (uint32_t e = 0u; e < 16u; ++e) {
                uint32_t ce = 0u; void* pe = nullptr;
                WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &tmp_extra[e], &pe, &ce) == WirehairV3_Success);
                WH3_REQUIRE(tmp_extra[e] >= K);
            }
            uint32_t held_slot = 0u, held_cap = 0u;
            void* held_ptr = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &held_slot, &held_ptr, &held_cap) == WirehairV3_Success);
            WH3_REQUIRE(held_slot < K && held_cap == S);
            std::memset(held_ptr, 0xC3, S);
            for (uint32_t e = 0u; e < 16u; ++e) {
                WH3_REQUIRE(wirehair_v3_decoder_abort_slot(dec, tmp_extra[e]) == WirehairV3_Success);
            }

            // Drop 8 blocks including `held_slot` (< K), block 0 (or 1), and short final block `K - 1`;
            // stage ALL received systematic & repair packets via `reserve_slot` + `commit_slot` (`slot_state == 2`)!
            uint32_t n_dropped = 0u;
            for (uint32_t i = 0u; i < K; ++i) {
                const bool must_drop = (i == held_slot) || (i + 1u == K) || (n_dropped < 7u && i < 16u && i != held_slot);
                if (must_drop && n_dropped < 8u) {
                    ++n_dropped;
                    continue;
                }
                const uint32_t blen = (i + 1u == K) ? fb : S;
                uint32_t sl = 0u, cap = 0u;
                void* sptr = nullptr;
                WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl, &sptr, &cap) == WirehairV3_Success);
                std::memcpy(sptr, msg.ptr + static_cast<size_t>(i) * S, blen);
                WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, sl, i, blen) == WirehairV3_NeedMore);
            }
            WH3_REQUIRE(n_dropped == 8u);

            for (uint32_t r = 0u; r < 8u; ++r) {
                uint32_t sl = 0u, cap = 0u;
                void* sptr = nullptr;
                WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl, &sptr, &cap) == WirehairV3_Success);
                WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, K + r, sptr, S, nullptr) == WirehairV3_Success);
                const WirehairV3Result cr = wirehair_v3_decoder_commit_slot(dec, sl, K + r, S);
                WH3_REQUIRE(cr == WirehairV3_NeedMore || cr == WirehairV3_Success);
            }
            WH3_REQUIRE(wirehair_v3_decoder_try_decode(dec) == WirehairV3_Success);

            // Caller's uncommitted systematic `held_ptr` MUST still hold untouched `0xC3` canary bytes!
            for (uint32_t b = 0u; b < S; ++b) {
                WH3_REQUIRE(static_cast<const uint8_t*>(held_ptr)[b] == 0xC3u);
            }
            WH3_REQUIRE(wirehair_v3_decoder_abort_slot(dec, held_slot) == WirehairV3_Success);

            // After aborting `held_slot`, zero-copy `ext_out` settles to 100% bit-exact message!
            WH3_REQUIRE(std::memcmp(ext_out.ptr, msg.ptr, msg.len) == 0);
            AlignedBuf last_blk(S);
            uint32_t last_len = 0u;
            WH3_REQUIRE(wirehair_v3_decoder_recover_block(dec, K - 1u, last_blk.ptr, S, &last_len) == WirehairV3_Success);
            WH3_REQUIRE(last_len == fb && std::memcmp(last_blk.ptr, msg.ptr + static_cast<size_t>(K - 1u) * S, fb) == 0);
        }

        // 3b. Transactional `CorruptPayload` (overdetermined check-row fault in S-TAIL) & `NeedMore` Zero-Mutation!
        {
            constexpr uint32_t Kc = 256u, S = 1415u, fb = 37u;
            const uint64_t mbc = static_cast<uint64_t>(Kc - 1u) * S + fb;
            AlignedBuf msgc(static_cast<size_t>(mbc));
            fill_pattern(msgc.ptr, msgc.len, 0xC099ULL);

            WirehairV3Descriptor dc{};
            WH3_REQUIRE(wirehair_v3_descriptor_init(&dc, 0ULL, mbc, S, 0x9911u) == WirehairV3_Success);
            WirehairV3Requirements erc{}, drc{};
            WH3_REQUIRE(wirehair_v3_encoder_requirements(&dc, nullptr, &erc) == WirehairV3_Success);
            AlignedBuf eac(static_cast<size_t>(erc.arena_bytes));
            WirehairV3Encoder* encc = nullptr;
            WH3_REQUIRE(wirehair_v3_encoder_init(&dc, msgc.ptr, nullptr, eac.ptr, eac.len, &encc) == WirehairV3_Success);

            AlignedBuf extc(static_cast<size_t>(Kc) * S);
            std::memset(extc.ptr, 0xA5u, extc.len);
            WirehairV3DecoderOptions dopc{};
            dopc.external_output_buf   = extc.ptr;
            dopc.external_output_bytes = extc.len;
            dopc.max_extra_repairs     = 16u;
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&dc, &dopc, &drc) == WirehairV3_Success);
            AlignedBuf dac(static_cast<size_t>(drc.arena_bytes));
            WirehairV3Decoder* decc = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_init(&dc, &dopc, dac.ptr, dac.len, &decc) == WirehairV3_Success);

            // Reserve systematic slot 0 (`< Kc`) filled with `0x3C` canary!
            uint32_t tmp_e[16]{};
            for (uint32_t e = 0u; e < 16u; ++e) {
                uint32_t ce = 0u; void* pe = nullptr;
                WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(decc, &tmp_e[e], &pe, &ce) == WirehairV3_Success);
            }
            uint32_t hsl = 0u, hcap = 0u;
            void* hptr = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(decc, &hsl, &hptr, &hcap) == WirehairV3_Success);
            WH3_REQUIRE(hsl < Kc);
            std::memset(hptr, 0x3Cu, S);
            for (uint32_t e = 0u; e < 16u; ++e) {
                WH3_REQUIRE(wirehair_v3_decoder_abort_slot(decc, tmp_e[e]) == WirehairV3_Success);
            }

            // Stage Kc - 8 systematic packets (skipping `hsl`) + 7 repairs (= Kc - 1 -> NeedMore!):
            uint32_t pushed_sys = 0u;
            for (uint32_t j = 0u; j < Kc && pushed_sys < Kc - 8u; ++j) {
                if (j == hsl) continue;
                ++pushed_sys;
                const uint32_t blen = (j + 1u == Kc) ? fb : S;
                uint32_t sl = 0u, cap = 0u; void* sp = nullptr;
                WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(decc, &sl, &sp, &cap) == WirehairV3_Success);
                std::memcpy(sp, msgc.ptr + static_cast<size_t>(j) * S, blen);
                WH3_REQUIRE(wirehair_v3_decoder_commit_slot(decc, sl, j, blen) == WirehairV3_NeedMore);
            }
            for (uint32_t r = 0u; r < 7u; ++r) {
                uint32_t sl = 0u, cap = 0u; void* sp = nullptr;
                WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(decc, &sl, &sp, &cap) == WirehairV3_Success);
                WH3_REQUIRE(wirehair_v3_encoder_emit_repair(encc, Kc + r, sp, S, nullptr) == WirehairV3_Success);
                WH3_REQUIRE(wirehair_v3_decoder_commit_slot(decc, sl, Kc + r, S) == WirehairV3_NeedMore);
            }
            WH3_REQUIRE(wirehair_v3_decoder_try_decode(decc) == WirehairV3_NeedMore);
            pushed_sys = 0u;
            for (uint32_t j = 0u; j < Kc && pushed_sys < Kc - 8u; ++j) {
                if (j == hsl) continue;
                ++pushed_sys;
                const uint32_t blen = (j + 1u == Kc) ? fb : S;
                WH3_REQUIRE(std::memcmp(extc.ptr + static_cast<size_t>(j) * S,
                                        msgc.ptr + static_cast<size_t>(j) * S, blen) == 0);
            }
            for (uint32_t b = 0u; b < S; ++b) WH3_REQUIRE(static_cast<const uint8_t*>(hptr)[b] == 0x3Cu);

            // 3b. Transactional 0-mutation rollback & post-solve invariants in the Low-Loss Output Projection regime (`K = 64, m = 3 < L`):
            //     (i)  Rank-deficient `NeedMore` at exact-`K` (`61` systematic `3..63` + duplicate-support repairs `{22441, 86503, 64}`):
            //          `compile` returns `NeedMore` prior to `build_post_compaction_output_proj` (`out_proj == nullptr`), mutating neither
            //          reserved systematic slot `< K` (`0x7E` canary) nor missing `external_output_buf` blocks (`0x5A` canary);
            //          subsequent valid repair `65` compiles `out_proj != nullptr` and recovers bit-exactly.
            //     (ii) Overdetermined `q_chk == 2 > 0` `CorruptPayload` staged via `reserve_slot` + `commit_slot` (`61` systematic + `5` repairs
            //          `64..68` with 1-bit flip in `S-TAIL` byte `S - 1`): `checks_only` prevalidation rejects prior to `out_proj` construction
            //          or any output write, while sub-tests (C)/(D) below verify post-solve `out_proj != nullptr` re-push invariants.
            {
                constexpr uint32_t K64 = 64u;
                const uint64_t mb64 = static_cast<uint64_t>(K64 - 1u) * S + fb;
                WirehairV3Descriptor d64{};
                WH3_REQUIRE(wirehair_v3_descriptor_init(&d64, 0ULL, mb64, S, 0u) == WirehairV3_Success);
                WirehairV3Requirements er64{}, drt{};
                WH3_REQUIRE(wirehair_v3_encoder_requirements(&d64, nullptr, &er64) == WirehairV3_Success);
                AlignedBuf ea64(static_cast<size_t>(er64.arena_bytes));
                WirehairV3Encoder* enc64 = nullptr;
                WH3_REQUIRE(wirehair_v3_encoder_init(&d64, msgc.ptr, nullptr, ea64.ptr, ea64.len, &enc64) == WirehairV3_Success);

                // (i) Exact-K `NeedMore` under `m = 3` missing systematic blocks `{0, 1, 2}`:
                AlignedBuf extt(static_cast<size_t>(K64) * S);
                std::memset(extt.ptr, 0x5Au, extt.len);
                WirehairV3DecoderOptions dopt{};
                dopt.external_output_buf   = extt.ptr;
                dopt.external_output_bytes = extt.len;
                dopt.max_extra_repairs     = 16u;
                WH3_REQUIRE(wirehair_v3_decoder_requirements(&d64, &dopt, &drt) == WirehairV3_Success);
                AlignedBuf dat(static_cast<size_t>(drt.arena_bytes));
                WirehairV3Decoder* dect = nullptr;
                WH3_REQUIRE(wirehair_v3_decoder_init(&d64, &dopt, dat.ptr, dat.len, &dect) == WirehairV3_Success);

                uint32_t te[16]{};
                for (uint32_t e = 0u; e < 16u; ++e) {
                    uint32_t ce = 0u; void* pe = nullptr;
                    WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dect, &te[e], &pe, &ce) == WirehairV3_Success);
                }
                uint32_t r0_sl = 0u, r0_cap = 0u; void* r0_ptr = nullptr;
                WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dect, &r0_sl, &r0_ptr, &r0_cap) == WirehairV3_Success);
                WH3_REQUIRE(r0_sl < K64);
                std::memset(r0_ptr, 0x7Eu, S);
                for (uint32_t e = 0u; e < 16u; ++e) {
                    WH3_REQUIRE(wirehair_v3_decoder_abort_slot(dect, te[e]) == WirehairV3_Success);
                }

                // Drop `r0_sl` plus two other systematic blocks `miss1, miss2`:
                const uint32_t miss1 = (r0_sl == 0u) ? 1u : 0u;
                const uint32_t miss2 = (r0_sl <= 1u) ? 2u : 1u;
                for (uint32_t j = 0u; j < K64; ++j) {
                    if (j == r0_sl || j == miss1 || j == miss2) continue;
                    const uint32_t blen = (j + 1u == K64) ? fb : S;
                    WH3_REQUIRE(wirehair_v3_decoder_push_packet(
                        dect, j, msgc.ptr + static_cast<size_t>(j) * S, blen) == WirehairV3_NeedMore);
                }
                // Push 3 repairs `{22441, 86503, 64}` where `22441` and `86503` share identical sparse support at `K=64, seed=0`!
                AlignedBuf rp(S);
                for (uint32_t rid : {22441u, 86503u, 64u}) {
                    WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc64, rid, rp.ptr, S, nullptr) == WirehairV3_Success);
                    WH3_REQUIRE(wirehair_v3_decoder_push_packet(dect, rid, rp.ptr, S) == WirehairV3_NeedMore);
                }
                // Verify both reserved systematic slot `r0_sl` (`0x7E`) and missing systematic slots `miss1, miss2` (`0x5A`) are 100% untouched!
                for (uint32_t b = 0u; b < S; ++b) {
                    WH3_REQUIRE(static_cast<const uint8_t*>(r0_ptr)[b] == 0x7Eu);
                    WH3_REQUIRE(extt.ptr[static_cast<size_t>(miss1) * S + b] == 0x5Au);
                    WH3_REQUIRE(extt.ptr[static_cast<size_t>(miss2) * S + b] == 0x5Au);
                }
                // Now push repair `65` -> decodes via Output Projection (`m = 3 < L`) while STILL preserving reserved `r0_sl` (`0x7E`)!
                WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc64, 65u, rp.ptr, S, nullptr) == WirehairV3_Success);
                WH3_REQUIRE(wirehair_v3_decoder_push_packet(dect, 65u, rp.ptr, S) == WirehairV3_Success);
                for (uint32_t b = 0u; b < S; ++b) WH3_REQUIRE(static_cast<const uint8_t*>(r0_ptr)[b] == 0x7Eu);
                WH3_REQUIRE(std::memcmp(extt.ptr + static_cast<size_t>(miss1) * S,
                                        msgc.ptr + static_cast<size_t>(miss1) * S, S) == 0);
                WH3_REQUIRE(std::memcmp(extt.ptr + static_cast<size_t>(miss2) * S,
                                        msgc.ptr + static_cast<size_t>(miss2) * S, S) == 0);

                // (ii) Overdetermined `q_chk == 2 > 0` `CorruptPayload` rollback under Output Projection (`m = 3 < L`):
                AlignedBuf extt2(static_cast<size_t>(K64) * S);
                std::memset(extt2.ptr, 0x5Au, extt2.len);
                WirehairV3DecoderOptions dopt2 = dopt;
                dopt2.external_output_buf = extt2.ptr;
                AlignedBuf dat2(static_cast<size_t>(drt.arena_bytes));
                WirehairV3Decoder* dect2 = nullptr;
                WH3_REQUIRE(wirehair_v3_decoder_init(&d64, &dopt2, dat2.ptr, dat2.len, &dect2) == WirehairV3_Success);

                for (uint32_t e = 0u; e < 16u; ++e) {
                    uint32_t ce = 0u; void* pe = nullptr;
                    WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dect2, &te[e], &pe, &ce) == WirehairV3_Success);
                }
                uint32_t r2_sl = 0u, r2_cap = 0u; void* r2_ptr = nullptr;
                WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dect2, &r2_sl, &r2_ptr, &r2_cap) == WirehairV3_Success);
                WH3_REQUIRE(r2_sl < K64);
                std::memset(r2_ptr, 0x7Eu, S);
                for (uint32_t e = 0u; e < 16u; ++e) {
                    WH3_REQUIRE(wirehair_v3_decoder_abort_slot(dect2, te[e]) == WirehairV3_Success);
                }
                const uint32_t m2_1 = (r2_sl == 0u) ? 1u : 0u;
                const uint32_t m2_2 = (r2_sl <= 1u) ? 2u : 1u;
                // Stage 61 systematic blocks + 5 repairs `64..68` (`66 = K + 2` equations, `q_chk == 2 > 0`) via `commit_slot`!
                for (uint32_t j = 0u; j < K64; ++j) {
                    if (j == r2_sl || j == m2_1 || j == m2_2) continue;
                    const uint32_t blen = (j + 1u == K64) ? fb : S;
                    uint32_t sl = 0u, cap = 0u; void* sptr = nullptr;
                    WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dect2, &sl, &sptr, &cap) == WirehairV3_Success);
                    std::memcpy(sptr, msgc.ptr + static_cast<size_t>(j) * S, blen);
                    WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dect2, sl, j, blen) == WirehairV3_NeedMore);
                }
                for (uint32_t r_idx = 0u; r_idx < 5u; ++r_idx) {
                    const uint32_t rid = K64 + r_idx;
                    uint32_t sl = 0u, cap = 0u; void* sptr = nullptr;
                    WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dect2, &sl, &sptr, &cap) == WirehairV3_Success);
                    WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc64, rid, sptr, S, nullptr) == WirehairV3_Success);
                    if (r_idx == 4u) {
                        // Flip 1 bit in the S-TAIL byte `S - 1` (`4351`)!
                        static_cast<uint8_t*>(sptr)[S - 1u] ^= 0x01u;
                    }
                    WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dect2, sl, rid, S) == WirehairV3_NeedMore);
                }
                WH3_REQUIRE(wirehair_v3_decoder_try_decode(dect2) == WirehairV3_CorruptPayload);
                // Verify 0 caller buffer mutation on `CorruptPayload` rollback!
                for (uint32_t b = 0u; b < S; ++b) {
                    WH3_REQUIRE(static_cast<const uint8_t*>(r2_ptr)[b] == 0x7Eu);
                    WH3_REQUIRE(extt2.ptr[static_cast<size_t>(m2_1) * S + b] == 0x5Au);
                    WH3_REQUIRE(extt2.ptr[static_cast<size_t>(m2_2) * S + b] == 0x5Au);
                }
            }
        }
    }

    // 4. Historical WHV3K001 Regime D-lo (`h = 32 -> 48`) 1-Loss & 2-Loss Collision Witnesses at `seed = 0`:
    //    `K = 10,546` (drop 6,831), `K = 10,805` (drop 9,300), and `K = 4,097` (drop {1325, 4016})
    //    MUST all solve deterministically with 0 extra repair packets under WHV3K002!
    {
        // Also verify multi-loss seed-table bands at default seed == 0:
        // K=26 (offset 1, C_all 13-loss), K=35 (offset 2, C8 8-loss), K=512 (C5 5-loss), K=1024 (C3 3-loss), K=4097 (C3 3-loss)
        struct MultiLossBandCheck {
            uint32_t K;
            uint32_t loss_cnt;
        };
        const MultiLossBandCheck ml_checks[] = {
            {  26u, 13u},
            {  35u,  8u},
            {  64u,  6u},
            { 128u,  5u},
            { 256u,  4u},
            { 512u,  5u},
            {1024u,  3u},
            {4097u,  3u},
        };
        for (const auto& mc : ml_checks) {
            constexpr uint32_t Sm = 64u;
            const uint64_t mbm = static_cast<uint64_t>(mc.K) * Sm;
            AlignedBuf msgm(static_cast<size_t>(mbm));
            fill_pattern(msgm.ptr, msgm.len, 0xABC000ULL ^ mc.K);
            WirehairV3Descriptor dm{};
            WH3_REQUIRE(wirehair_v3_descriptor_init(&dm, 0ULL, mbm, Sm, 0u) == WirehairV3_Success);
            WirehairV3Requirements erm{}, drm{};
            WH3_REQUIRE(wirehair_v3_encoder_requirements(&dm, nullptr, &erm) == WirehairV3_Success);
            AlignedBuf eam(static_cast<size_t>(erm.arena_bytes));
            WirehairV3Encoder* encm = nullptr;
            WH3_REQUIRE(wirehair_v3_encoder_init(&dm, msgm.ptr, nullptr, eam.ptr, eam.len, &encm) == WirehairV3_Success);
            AlignedBuf extm(static_cast<size_t>(mbm));
            WirehairV3DecoderOptions dopm{};
            dopm.external_output_buf   = extm.ptr;
            dopm.external_output_bytes = extm.len;
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&dm, &dopm, &drm) == WirehairV3_Success);
            AlignedBuf dam(static_cast<size_t>(drm.arena_bytes));
            WirehairV3Decoder* decm = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_init(&dm, &dopm, dam.ptr, dam.len, &decm) == WirehairV3_Success);
            for (uint32_t i = mc.loss_cnt; i < mc.K; ++i) {
                WH3_REQUIRE(wirehair_v3_decoder_push_packet(decm, i, msgm.ptr + static_cast<size_t>(i) * Sm, Sm) ==
                            WirehairV3_NeedMore);
            }
            AlignedBuf repm(Sm);
            for (uint32_t r = 0u; r < mc.loss_cnt; ++r) {
                WH3_REQUIRE(wirehair_v3_encoder_emit_repair(encm, mc.K + r, repm.ptr, Sm, nullptr) == WirehairV3_Success);
                const WirehairV3Result rc = wirehair_v3_decoder_push_packet(decm, mc.K + r, repm.ptr, Sm);
                WH3_REQUIRE(rc == ((r + 1u == mc.loss_cnt) ? WirehairV3_Success : WirehairV3_NeedMore));
            }
            WH3_REQUIRE(std::memcmp(extm.ptr, msgm.ptr, msgm.len) == 0);
        }

        struct ExactKWitness {
            uint32_t K;
            uint32_t drop0;
            uint32_t drop1; // UINT32_MAX for 1-loss
        };
        const ExactKWitness wits[] = {
            { 1585u,    0u, 1584u      },
            { 2033u,    0u, 2032u      },
            { 4097u, 1325u, 4016u      },
            {10546u, 6831u, UINT32_MAX },
            {10805u, 9300u, UINT32_MAX },
            {59903u, 7486u, 27690u     },
        };
        constexpr uint32_t S = 64u;
        for (const auto& w : wits) {
            const uint64_t mb = static_cast<uint64_t>(w.K) * S;
            AlignedBuf msg(static_cast<size_t>(mb));
            fill_pattern(msg.ptr, msg.len, 0xD1048ULL ^ w.K);

            WirehairV3Descriptor desc{};
            WH3_REQUIRE(wirehair_v3_descriptor_init(&desc, 0ULL, mb, S, 0u) == WirehairV3_Success);
            WirehairV3Requirements er{}, dr{};
            WH3_REQUIRE(wirehair_v3_encoder_requirements(&desc, nullptr, &er) == WirehairV3_Success);
            AlignedBuf ea(static_cast<size_t>(er.arena_bytes));
            WirehairV3Encoder* enc = nullptr;
            WH3_REQUIRE(wirehair_v3_encoder_init(&desc, msg.ptr, nullptr, ea.ptr, ea.len, &enc) == WirehairV3_Success);

            AlignedBuf ext(static_cast<size_t>(mb));
            WirehairV3DecoderOptions dop{};
            dop.external_output_buf   = ext.ptr;
            dop.external_output_bytes = ext.len;
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&desc, &dop, &dr) == WirehairV3_Success);
            AlignedBuf da(static_cast<size_t>(dr.arena_bytes));
            WirehairV3Decoder* dec = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_init(&desc, &dop, da.ptr, da.len, &dec) == WirehairV3_Success);

            uint32_t n_drop = 0u;
            for (uint32_t i = 0u; i < w.K; ++i) {
                if (i == w.drop0 || i == w.drop1) {
                    ++n_drop;
                    continue;
                }
                WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, i, msg.ptr + static_cast<size_t>(i) * S, S) ==
                            WirehairV3_NeedMore);
            }
            AlignedBuf rep(S);
            for (uint32_t r = 0u; r < n_drop; ++r) {
                WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, w.K + r, rep.ptr, S, nullptr) == WirehairV3_Success);
                const WirehairV3Result rc = wirehair_v3_decoder_push_packet(dec, w.K + r, rep.ptr, S);
                WH3_REQUIRE(rc == ((r + 1u == n_drop) ? WirehairV3_Success : WirehairV3_NeedMore));
            }
            WH3_REQUIRE(std::memcmp(ext.ptr, msg.ptr, msg.len) == 0);
        }
    }
    // 4. L3-Tiled Monotonic Multi-Strip Slab + Zero-Alloc In-L3 Backward-Unpeel (b = L*y)
    //    Cross-ISA Differential Parity (1T & 4T, full 64B strips + short final strip + odd tail + short final block,
    //    plus K=65,536 piv4_lo16/hi4 backward-unpeel & wave-shared 4-strip emit_range)!
    {
        SimpleThreadPool pool4(4u);
        const WirehairV3Exec ex4 = pool4.make_exec();

        const WirehairV3IsaOverride isas[] = {
            WirehairV3Isa_Scalar,
            WirehairV3Isa_SSSE3,
            WirehairV3Isa_AVX2,
            WirehairV3Isa_AVX2_GFNI,
            WirehairV3Isa_AVX512,
            WirehairV3Isa_AVX512_GFNI,
            WirehairV3Isa_NEON,
            WirehairV3Isa_NEON_PMULL,
            WirehairV3Isa_NEON_SHA3,
            WirehairV3Isa_WASM_SIMD128,
        };

        struct L3Case {
            uint32_t K;
            uint32_t S;
            uint32_t final_b;
            bool     mt;
            bool     slow;
        };
        const L3Case cases[] = {
            {4096u,  4096u, 4096u, false, false}, // 1T G=16 L3-slab
            {4096u,  4107u,   73u, true,  false}, // 4T G=16 L3-slab + short final strip (8 B) + 3 B tail + short final block
            {16384u, 1408u, 1408u, false, false}, // 1T +0 B WANT_UNPEEL single-strip backward-unpeel (b = L*y)
            {16384u, 4096u, 4096u, true,  false}, // 4T G=8 L3-slab + wave-shared 4-strip emit_range
            {65536u, 1408u, 1408u, true,  true},  // 4T K=65,536 ColIdx=u32 piv4_lo16/piv4_hi4 backward-unpeel + G=4 L3-slab
        };

        for (const auto& c : cases) {
            if (c.slow && fast_mode) continue;
            const uint64_t mb = static_cast<uint64_t>(c.K - 1u) * c.S + c.final_b;
            AlignedBuf msg(static_cast<size_t>(mb));
            fill_pattern(msg.ptr, msg.len, (static_cast<uint64_t>(c.K) << 16u) ^ c.S ^ (c.mt ? 0x44u : 0x11u));

            WirehairV3Descriptor desc{};
            WH3_REQUIRE(wirehair_v3_descriptor_init(&desc, 0ULL, mb, c.S, 0x51ABu + c.K) == WirehairV3_Success);

            const uint32_t n_loss = (c.K >= 16384u) ? 512u : 256u; // > 96 => out_proj == nullptr => full Pass 1 + Unpeel + Pass 2!
            AlignedBuf ref_repairs(static_cast<size_t>(n_loss) * c.S);
            bool have_ref = false;

            for (WirehairV3IsaOverride ov : isas) {
                if (wirehair_v3_active_isa_name(ov) == nullptr) continue;
                // Keep large K=65536 fast by testing Scalar vs Auto-selected top SIMD ISA + AVX2/NEON tiers
                if (c.K >= 65536u && ov != WirehairV3Isa_Scalar &&
                    ov != WirehairV3Isa_AVX512_GFNI && ov != WirehairV3Isa_AVX2_GFNI &&
                    ov != WirehairV3Isa_NEON_SHA3 && ov != WirehairV3Isa_NEON_PMULL && ov != WirehairV3Isa_NEON) {
                    continue;
                }

                WirehairV3EncoderOptions eop{};
                eop.isa_override = ov;
                if (c.mt) eop.exec = ex4;
                WirehairV3Requirements ereq{};
                WH3_REQUIRE(wirehair_v3_encoder_requirements(&desc, &eop, &ereq) == WirehairV3_Success);
                AlignedBuf ea(static_cast<size_t>(ereq.arena_bytes));
                WirehairV3Encoder* enc = nullptr;
                WH3_REQUIRE(wirehair_v3_encoder_init(&desc, msg.ptr, &eop, ea.ptr, ea.len, &enc) == WirehairV3_Success);

                AlignedBuf cur_repairs(static_cast<size_t>(n_loss) * c.S);
                WH3_REQUIRE(wirehair_v3_encoder_emit_range(enc, c.K, n_loss, cur_repairs.ptr, c.S) == WirehairV3_Success);
                if (!have_ref) {
                    std::memcpy(ref_repairs.ptr, cur_repairs.ptr, cur_repairs.len);
                    have_ref = true;
                } else {
                    WH3_REQUIRE(std::memcmp(ref_repairs.ptr, cur_repairs.ptr, cur_repairs.len) == 0);
                }

                AlignedBuf ext_out(static_cast<size_t>(c.K) * c.S);
                WirehairV3DecoderOptions dop{};
                dop.isa_override          = ov;
                dop.external_output_buf   = ext_out.ptr;
                dop.external_output_bytes = ext_out.len;
                dop.max_extra_repairs     = 32u;
                if (c.mt) dop.exec = ex4;
                WirehairV3Requirements dreq{};
                WH3_REQUIRE(wirehair_v3_decoder_requirements(&desc, &dop, &dreq) == WirehairV3_Success);
                AlignedBuf da(static_cast<size_t>(dreq.arena_bytes));
                WirehairV3Decoder* dec = nullptr;
                WH3_REQUIRE(wirehair_v3_decoder_init(&desc, &dop, da.ptr, da.len, &dec) == WirehairV3_Success);

                // Drop first (n_loss - 1) blocks and final block (K - 1), stage remaining via zero-copy reserve_slot!
                for (uint32_t i = n_loss - 1u; i + 1u < c.K; ++i) {
                    uint32_t sl = 0u, cap = 0u; void* sp = nullptr;
                    WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl, &sp, &cap) == WirehairV3_Success);
                    std::memcpy(sp, msg.ptr + static_cast<size_t>(i) * c.S, c.S);
                    WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, sl, i, c.S) == WirehairV3_NeedMore);
                }
                WirehairV3Result last_rc = WirehairV3_NeedMore;
                for (uint32_t r = 0u; r < n_loss + 8u && last_rc == WirehairV3_NeedMore; ++r) {
                    uint32_t sl = 0u, cap = 0u; void* sp = nullptr;
                    WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl, &sp, &cap) == WirehairV3_Success);
                    if (r < n_loss) {
                        std::memcpy(sp, cur_repairs.ptr + static_cast<size_t>(r) * c.S, c.S);
                    } else {
                        WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, c.K + r, sp, c.S, nullptr) == WirehairV3_Success);
                    }
                    WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, sl, c.K + r, c.S) == WirehairV3_NeedMore);
                    if (r + 1u >= n_loss) {
                        last_rc = wirehair_v3_decoder_try_decode(dec);
                        WH3_REQUIRE(last_rc == WirehairV3_NeedMore || last_rc == WirehairV3_Success);
                    }
                }
                WH3_REQUIRE(last_rc == WirehairV3_Success);
                WH3_REQUIRE(std::memcmp(ext_out.ptr, msg.ptr, msg.len) == 0);
            }
        }
    }

    test_round3_regressions(fast_mode);
}

// Optional --mc100k Gate: 100,000+-Trial Exact-(K+0) Monte Carlo Across All 13 K
// ============================================================================
void test_mc_100k_exact_k0() {
    struct McBucket { uint32_t K; uint32_t trials; };
    const McBucket buckets[] = {
        {    17u, 15000u},
        {    32u, 15000u},
        {    64u, 20000u},
        {   128u, 15000u},
        {   256u, 12000u},
        {   384u, 10000u},
        {   512u, 10000u},
        {  1024u,  8000u},
        {  3848u,  2000u},
        { 16384u,   400u},
        { 59500u,   100u},
        { 60000u,   100u},
        {258364u,    32u},
    };

    const uint32_t hw = std::thread::hardware_concurrency();
    const uint32_t max_thr = std::min<uint32_t>(32u, (hw > 0u) ? hw : 4u);
    std::printf("[MC-100K] 107,632-Trial Exact-(K+0) Monte Carlo Across All 13 Pass #1 K Regimes (%u threads)...\n", max_thr);

    uint64_t grand_trials = 0ULL;
    uint64_t grand_fails  = 0ULL;
    for (const auto& bk : buckets) {
        constexpr uint32_t S = 64u;
        const uint64_t msg_bytes = static_cast<uint64_t>(bk.K) * S;
        AlignedBuf msg(static_cast<size_t>(msg_bytes));
        fill_pattern(msg.ptr, msg.len, 0xC100000ULL ^ bk.K);

        const uint32_t n_thr = std::min<uint32_t>((bk.K >= 59500u) ? 8u : max_thr, bk.trials);
        std::atomic<uint32_t> next_t{0u};
        std::atomic<uint32_t> k0_fails{0u};
        std::vector<std::thread> workers;
        workers.reserve(n_thr);
        for (uint32_t w = 0u; w < n_thr; ++w) {
            workers.emplace_back([&]() {
                WirehairV3Descriptor d{};
                WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0ULL, msg_bytes, S, 1u) == WirehairV3_Success);
                WirehairV3Requirements er{}, dr{};
                WH3_REQUIRE(wirehair_v3_encoder_requirements(&d, nullptr, &er) == WirehairV3_Success);
                WirehairV3DecoderOptions dopts{};

                dopts.max_extra_repairs = 16u;
                AlignedBuf out(static_cast<size_t>(msg_bytes));
                dopts.external_output_buf = out.ptr;
                dopts.external_output_bytes = msg_bytes;
                WH3_REQUIRE(wirehair_v3_decoder_requirements(&d, &dopts, &dr) == WirehairV3_Success);
                AlignedBuf ea(static_cast<size_t>(er.arena_bytes)), da(static_cast<size_t>(dr.arena_bytes)), pkt(S);
                AlignedBuf tmsg(static_cast<size_t>(msg_bytes));

                for (;;) {
                    const uint32_t tid = next_t.fetch_add(1u, std::memory_order_relaxed);
                    if (tid >= bk.trials) break;
                    const uint32_t seed = 0x800000u + bk.K * 53u + tid;
                    const uint32_t loss = (tid % 3u == 0u) ? 10u : ((tid % 3u == 1u) ? 50u : 99u);
                    std::memcpy(tmsg.ptr, msg.ptr, tmsg.len);
                    tmsg.ptr[0] ^= static_cast<uint8_t>((tid * 73u + 19u) & 0xFFu);
                    tmsg.ptr[tmsg.len - 1u] ^= static_cast<uint8_t>((tid * 131u + 7u) & 0xFFu);
                    std::memset(out.ptr, static_cast<int>(0xA5u ^ (tid & 0xFFu)), out.len);
                    WH3_REQUIRE(wirehair_v3_descriptor_init(&d, 0ULL, msg_bytes, S, seed) == WirehairV3_Success);
                    WirehairV3Encoder* enc = nullptr;
                    WirehairV3Decoder* dec = nullptr;
                    WH3_REQUIRE(wirehair_v3_encoder_init(&d, tmsg.ptr, nullptr, ea.ptr, ea.len, &enc) == WirehairV3_Success);
                    WH3_REQUIRE(wirehair_v3_decoder_init(&d, &dopts, da.ptr, da.len, &dec) == WirehairV3_Success);

                    uint64_t rng = (static_cast<uint64_t>(seed) << 1u) | 1ULL;
                    uint32_t fed = 0u, cur_id = 0u;
                    while (fed < bk.K) {
                        const uint32_t pid = cur_id++;
                        if (pid < bk.K && next_bounded_u32(rng, 100u) < loss) continue;
                        uint32_t plen = 0u;
                        WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc, pid, pkt.ptr, S, &plen) == WirehairV3_Success);
                        uint32_t sl = 0u, cap = 0u; void* sp = nullptr;
                        WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl, &sp, &cap) == WirehairV3_Success);
                        std::memcpy(sp, pkt.ptr, plen);
                        const WirehairV3Result cr = wirehair_v3_decoder_commit_slot(dec, sl, pid, plen);
                        WH3_REQUIRE(cr == WirehairV3_NeedMore || cr == WirehairV3_Success);
                        ++fed;
                    }
                    const WirehairV3Result dres = wirehair_v3_decoder_try_decode(dec);
                    if (dres != WirehairV3_Success) {
                        k0_fails.fetch_add(1u, std::memory_order_relaxed);
                        std::fprintf(stderr, "MC-100K FAIL: K=%u tid=%u seed=0x%x loss=%u res=%d\n",
                                     bk.K, tid, seed, loss, static_cast<int>(dres));
                    } else {
                        WH3_REQUIRE(std::memcmp(out.ptr, tmsg.ptr, tmsg.len) == 0);
                    }
                }
            });
        }
        for (auto& th : workers) th.join();

        const uint32_t fails = k0_fails.load();
        grand_trials += bk.trials;
        grand_fails  += fails;
        const double cp95_ub = (fails == 0u) ? (1.0 - std::pow(0.05, 1.0 / static_cast<double>(bk.trials))) : 1.0;
        std::printf("      K=%6u: %5u/%5u exact-(K+0) PASS (fails=%u, 95%% CP upper<=%.3e)\n",
                    bk.K, bk.trials - fails, bk.trials, fails, cp95_ub);
        WH3_REQUIRE(fails == 0u);
    }
    std::printf("[MC-100K] GRAND TOTAL: %llu/%llu exact-(K+0) PASS (0 failures!)\n",
                static_cast<unsigned long long>(grand_trials - grand_fails),
                static_cast<unsigned long long>(grand_trials));
}


// ============================================================================
// Suite [16/16]: WH-ALG-R4-01 Strip-Resident Schur Encoder & L3 Schur-Y Decoder
// ============================================================================

struct ReentrantClaimProbe {
    const WirehairV3Encoder* enc = nullptr;
    uint32_t                 rep_id = 0u;
    uint32_t                 blk_b  = 0u;
    std::atomic<int>         reenter_res{-1};

    static void parallel_for_cb(void* ctx, uint32_t task_count, WirehairV3TaskFn fn, void* task_ctx) {
        auto* self = static_cast<ReentrantClaimProbe*>(ctx);
        if (self->enc != nullptr && self->reenter_res.load(std::memory_order_relaxed) == -1) {
            AlignedBuf scratch(self->blk_b);
            const WirehairV3Result rr =
                wirehair_v3_encoder_emit_repair(self->enc, self->rep_id, scratch.ptr, self->blk_b, nullptr);
            self->reenter_res.store(static_cast<int>(rr), std::memory_order_relaxed);
        }
        for (uint32_t i = 0u; i < task_count; ++i) {
            fn(task_ctx, i);
        }
    }
};

void test_r4_strip_resident_schur(bool fast_mode) {
    const auto isa_pairs = collect_live_isa_pairs();
    std::printf("[16/16] WH-ALG-R4-01 Strip-Resident Schur Encoder & Decoder L3 Schur-Y Guardrails (%zu live ISAs)...\n",
                isa_pairs.size());

    // 16a. Option bitmask validation, aliasing against borrowed_msg, and concurrent claim rejection
    {
        constexpr uint32_t K = 64u, S = 1536u, fb = 1521u;
        const uint64_t mb = static_cast<uint64_t>(K - 1u) * S + fb;
        AlignedBuf msg(static_cast<size_t>(mb));
        fill_pattern(msg.ptr, msg.len, 0xA4010001ULL);
        AlignedBuf msg_ref(static_cast<size_t>(mb));
        std::memcpy(msg_ref.ptr, msg.ptr, msg.len);

        WirehairV3Descriptor desc{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&desc, 0ULL, mb, S, 0x7711u) == WirehairV3_Success);

        WirehairV3PlanRequirements preq{};
        WH3_REQUIRE(wirehair_v3_plan_requirements(0ULL, K, 0x7711u, nullptr, &preq) == WirehairV3_Success);
        AlignedBuf parena(static_cast<size_t>(preq.arena_bytes));
        WirehairV3EncoderPlan* plan = nullptr;
        WH3_REQUIRE(wirehair_v3_plan_init(0ULL, K, 0x7711u, nullptr, parena.ptr, parena.len, &plan) == WirehairV3_Success);

        // Out-of-range ISA overrides or non-boolean strip_resident (> 1) must fail closed with InvalidInput
        for (uint32_t bad_isa : {11u, 99u, 0x10000u, 0x20000u, 0x80000000u, UINT32_MAX}) {
            WirehairV3EncoderOptions bad_eo{};
            bad_eo.isa_override = static_cast<WirehairV3IsaOverride>(bad_isa);
            WirehairV3Requirements r_tmp{};
            WH3_REQUIRE(wirehair_v3_encoder_requirements(&desc, &bad_eo, &r_tmp) == WirehairV3_InvalidInput);
            WH3_REQUIRE(wirehair_v3_encoder_requirements_with_plan(plan, &desc, &bad_eo, &r_tmp) == WirehairV3_InvalidInput);
            AlignedBuf dummy(65536u);
            WirehairV3Encoder* e_tmp = reinterpret_cast<WirehairV3Encoder*>(0x1);
            WH3_REQUIRE(wirehair_v3_encoder_init(&desc, msg.ptr, &bad_eo, dummy.ptr, dummy.len, &e_tmp) == WirehairV3_InvalidInput);
            WH3_REQUIRE(e_tmp == nullptr);
            e_tmp = reinterpret_cast<WirehairV3Encoder*>(0x1);
            WH3_REQUIRE(wirehair_v3_encoder_init_with_plan(plan, &desc, msg.ptr, &bad_eo, dummy.ptr, dummy.len, &e_tmp) == WirehairV3_InvalidInput);
            WH3_REQUIRE(e_tmp == nullptr);
        }
        for (uint32_t bad_sr : {2u, 3u, 0x10000u, UINT32_MAX}) {
            WirehairV3EncoderOptions bad_eo{};
            bad_eo.strip_resident = bad_sr;
            WirehairV3Requirements r_tmp{};
            WH3_REQUIRE(wirehair_v3_encoder_requirements(&desc, &bad_eo, &r_tmp) == WirehairV3_InvalidInput);
            WH3_REQUIRE(wirehair_v3_encoder_requirements_with_plan(plan, &desc, &bad_eo, &r_tmp) == WirehairV3_InvalidInput);
        }

        // Unavailable explicit ISA paired with strip_resident = 1 must return UnsupportedIsa
        for (WirehairV3IsaOverride cand : {WirehairV3Isa_SSSE3, WirehairV3Isa_AVX512_GFNI,
                                           WirehairV3Isa_NEON, WirehairV3Isa_WASM_SIMD128}) {
            if (wirehair_v3_active_isa_name(cand) != nullptr) continue;
            WirehairV3EncoderOptions unsup_eo{};
            unsup_eo.isa_override   = cand;
            unsup_eo.strip_resident = 1u;
            WirehairV3Requirements r_tmp{};
            WH3_REQUIRE(wirehair_v3_encoder_requirements(&desc, &unsup_eo, &r_tmp) == WirehairV3_UnsupportedIsa);
            WH3_REQUIRE(wirehair_v3_encoder_requirements_with_plan(plan, &desc, &unsup_eo, &r_tmp) == WirehairV3_UnsupportedIsa);
        }

        // Borrowed-message overlap rejection across all 4 emit_* entrypoints + re-entrant claim contention
        ReentrantClaimProbe probe{};
        WirehairV3EncoderOptions eo_r4{};
        eo_r4.exec.parallel_for = ReentrantClaimProbe::parallel_for_cb;
        eo_r4.exec.exec_ctx     = &probe;
        eo_r4.exec.max_workers  = 2u;
        eo_r4.strip_resident    = 1u;

        WirehairV3Requirements req_r4{};
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&desc, &eo_r4, &req_r4) == WirehairV3_Success);
        AlignedBuf ear(static_cast<size_t>(req_r4.arena_bytes));
        WirehairV3Encoder* enc_r4 = nullptr;
        WH3_REQUIRE(wirehair_v3_encoder_init(&desc, msg.ptr, &eo_r4, ear.ptr, ear.len, &enc_r4) == WirehairV3_Success);

        uint32_t plen = 0u;
        AlignedBuf ok_out(4u * S);
        const uint32_t rep_ids[2] = {K + 1u, K + 9u};
        WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc_r4, 0u, msg.ptr, S, &plen) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc_r4, K, msg.ptr + 64u, S, &plen) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc_r4, K, ok_out.ptr, S,
                                                    reinterpret_cast<uint32_t*>(msg.ptr)) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc_r4, K, msg.ptr + 128u, S, &plen) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc_r4, K, ok_out.ptr, S,
                                                    reinterpret_cast<uint32_t*>(msg.ptr)) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_encoder_emit_range(enc_r4, K, 2u, msg.ptr, S) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_encoder_emit_repairs(enc_r4, rep_ids, 2u, msg.ptr + S, S) == WirehairV3_InvalidInput);
        // Borrowed message must remain 100% bit-identical after all rejected aliasing attempts!
        WH3_REQUIRE(std::memcmp(msg.ptr, msg_ref.ptr, msg.len) == 0);

        // Concurrent/re-entrant emit_* while emit_scratch_claim is held must fail closed with NotReady
        probe.enc    = enc_r4;
        probe.rep_id = K + 5u;
        probe.blk_b  = S;
        WH3_REQUIRE(wirehair_v3_encoder_emit_range(enc_r4, K, 2u, ok_out.ptr, S) == WirehairV3_Success);
        WH3_REQUIRE(probe.reenter_res.load(std::memory_order_relaxed) == static_cast<int>(WirehairV3_NotReady));
    }

    // 16b. Peak Encoder & Decoder Arena / RAM Guardrails (WH-ALG-R4-01 + Carbon Section 4.4)
    {
        // Encoder K = 16,384, S = 64 KiB, 1T: ~341.8x payload workspace cut (1,186 MB -> 3.85 MB plan arena / 4.40 MB solo)
        {
            constexpr uint32_t K = 16384u, S = 65536u;
            const uint64_t mb = static_cast<uint64_t>(K) * S;
            WirehairV3Descriptor desc{};
            WH3_REQUIRE(wirehair_v3_descriptor_init(&desc, 0ULL, mb, S, 0x1234u) == WirehairV3_Success);
            WirehairV3PlanRequirements preq{};
            WH3_REQUIRE(wirehair_v3_plan_requirements(0ULL, K, 0x1234u, nullptr, &preq) == WirehairV3_Success);
            AlignedBuf parena(static_cast<size_t>(preq.arena_bytes));
            WirehairV3EncoderPlan* plan = nullptr;
            WH3_REQUIRE(wirehair_v3_plan_init(0ULL, K, 0x1234u, nullptr, parena.ptr, parena.len, &plan) == WirehairV3_Success);

            WirehairV3EncoderOptions eo_base{}, eo_r4{};
            eo_r4.strip_resident = 1u;

            WirehairV3Requirements r_plan_base{}, r_plan_r4{}, r_solo_base{}, r_solo_r4{};
            WH3_REQUIRE(wirehair_v3_encoder_requirements_with_plan(plan, &desc, &eo_base, &r_plan_base) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_encoder_requirements_with_plan(plan, &desc, &eo_r4,   &r_plan_r4)   == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_encoder_requirements(&desc, &eo_base, &r_solo_base) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_encoder_requirements(&desc, &eo_r4,   &r_solo_r4)   == WirehairV3_Success);

            WH3_REQUIRE(r_plan_base.arena_bytes > 1180000000ULL);
            WH3_REQUIRE(r_plan_r4.arena_bytes   <    4100000ULL); // ~3.85 MB (> 300x total arena reduction!)
            WH3_REQUIRE(r_solo_r4.arena_bytes   <    4600000ULL); // ~4.40 MB (> 265x standalone arena reduction!)
            WH3_REQUIRE(r_plan_base.arena_bytes / r_plan_r4.arena_bytes >= 300ULL);
        }

        // Encoder K = 65,536 & K = 262,144, S = 64 KiB, 1T requirements check (0 allocation needed!)
        for (uint32_t K_big : {65536u, 262144u}) {
            constexpr uint32_t S = 65536u;
            const uint64_t mb = static_cast<uint64_t>(K_big) * S;
            WirehairV3Descriptor desc{};
            WH3_REQUIRE(wirehair_v3_descriptor_init(&desc, 0ULL, mb, S, 0x5678u) == WirehairV3_Success);
            WirehairV3EncoderOptions eo_r4{};
            eo_r4.strip_resident = 1u;
            WirehairV3Requirements r_solo_r4{};
            WH3_REQUIRE(wirehair_v3_encoder_requirements(&desc, &eo_r4, &r_solo_r4) == WirehairV3_Success);
            const uint64_t cap_mb = (K_big == 65536u) ? (24ULL << 20) : (96ULL << 20);
            WH3_REQUIRE(r_solo_r4.arena_bytes < cap_mb);
        }

        // Decoder 1T Carbon Mandatory RAM Guardrail: <= 1.0900x on Pc16 (and K=60,000), <= 1.1000x on Pc32!
        const uint32_t dec_ks[] = {4096u, 16384u, 58368u, 60000u, 65536u, 262144u};
        const uint32_t dec_ss[] = {1408u, 4096u, 16384u, 65536u};
        for (uint32_t K : dec_ks) {
            for (uint32_t S : dec_ss) {
                if (K == 262144u && S > 16384u) continue;
                const uint64_t mb = static_cast<uint64_t>(K) * S;
                WirehairV3Descriptor desc{};
                WH3_REQUIRE(wirehair_v3_descriptor_init(&desc, 0ULL, mb, S, 0x4242u) == WirehairV3_Success);
                WirehairV3DecoderOptions dopt{};
                dopt.max_extra_repairs = 16u;
                WirehairV3Requirements dreq{};
                WH3_REQUIRE(wirehair_v3_decoder_requirements(&desc, &dopt, &dreq) == WirehairV3_Success);
                const double ratio = static_cast<double>(dreq.arena_bytes) / static_cast<double>(mb);
                const double cap   = (dreq.regime == WirehairV3Regime_Pc16 || K <= 60000u) ? 1.0900 : 1.1000;
                if (ratio > cap) {
                    std::fprintf(stderr, "DEC RAM GUARDRAIL VIOLATION: K=%u S=%u ratio=%.6f > cap=%.4f\n",
                                 K, S, ratio, cap);
                    std::abort();
                }
            }
        }
    }

    // 16c. All-ISA Bit-Exact Equivalence (memcmp == 0 vs persistent D-table), hot_alloc == 0 & L3 Schur-Y Round-Trip
    {
        SimpleThreadPool pool4t(4u);
        const WirehairV3Exec ex4 = pool4t.make_exec();

        struct R4Case {
            uint32_t K;
            uint32_t S;
            uint32_t fb;
            uint32_t rep_cnt;
            uint32_t seed;
            bool     mt;
            bool     with_plan;
            bool     heavy_only;
        };
        const R4Case cases[] = {
            // S-TAIL & u == 0 small-K edge cases across every live ISA
            {     2u,     7u,     7u,   12u, 0x1601u, false, false, false },
            {     2u,    64u,    64u,   12u, 0x1602u, false, true,  false },
            {    15u,     9u,     7u,   16u, 0x1603u, false, false, false },
            {    15u,    10u,    10u,   16u, 0x1604u, false, true,  false },
            {    15u,    11u,     8u,   16u, 0x1605u, false, false, false },
            {    15u,    12u,    12u,   16u, 0x1606u, false, true,  false },
            {    15u,    13u,     9u,   16u, 0x1607u, false, false, false },
            {    15u,    14u,    11u,   16u, 0x1608u, true,  false, false },
            // Partial <64B strip + S-TAIL + short final block
            {    32u,   103u,    19u,   24u, 0x1609u, false, false, false },
            {    32u,    24u,    17u,   20u, 0x160Au, true,  true,  false },
            // Multi-chunk count > supp_cap_pkts (4150 > 4096) + odd stride
            {    64u,   128u,   113u, 4150u, 0x160Bu, false, true,  false },
            {    64u,   128u,   113u, 4150u, 0x160Cu, true,  false, false },
            // Deg-6 piv5 + partial strip + S-TAIL (1T & 4T)
            {   256u,  1408u,  1377u,  140u, 0x160Du, false, false, false },
            {  1024u,  4250u,  4237u,  520u, 0x160Eu, true,  true,  false },
            // Large-K L3 Schur-Y decoder & G=4/G=2 strip-resident encoder (1T & 4T)
            {  4096u,  4096u,  4096u,  256u, 0x160Fu, false, true,  false },
            {  4096u, 16384u, 16001u,   64u, 0x1610u, false, false, false },
            {  4096u, 16384u, 16001u,   64u, 0x1611u, true,  true,  false },
            { 16384u,  4096u,  4091u,   64u, 0x1612u, false, true,  false },
            // Pc32 (K = 65,536) fast strip-resident + S-TAIL check (runs even under --fast / ASan!)
            { 65536u,    71u,    65u,   32u, 0x1613u, false, true,  false },
            { 65536u,    71u,    65u,   32u, 0x1614u, true,  false, false },
            // Full release megascale checks (K=16384 S=64KiB, K=60000 S=4KiB, K=262144 Pc32 piv4_hi4!)
            { 16384u, 65536u, 65531u,   32u, 0x1615u, false, true,  true  },
            { 16384u, 65536u, 65531u,   32u, 0x1616u, true,  true,  true  },
            { 60000u,  4096u,  4096u,   32u, 0x1617u, false, true,  true  },
            {262144u,    64u,    61u,   16u, 0x1618u, true,  true,  true  },
        };

        for (const auto& tc : cases) {
            if (fast_mode && tc.heavy_only) continue;

            const uint64_t mb = static_cast<uint64_t>(tc.K - 1u) * tc.S + tc.fb;
            AlignedBuf msg(static_cast<size_t>(mb));
            fill_pattern(msg.ptr, msg.len, (static_cast<uint64_t>(tc.K) << 20u) ^ tc.seed);

            WirehairV3Descriptor desc{};
            WH3_REQUIRE(wirehair_v3_descriptor_init(&desc, 0ULL, mb, tc.S, tc.seed) == WirehairV3_Success);

            const size_t odd_stride = static_cast<size_t>(tc.S) + ((tc.rep_cnt > 4096u) ? 13u : 0u);
            AlignedBuf ref_range(static_cast<size_t>(tc.rep_cnt) * odd_stride);
            AlignedBuf cand_range(static_cast<size_t>(tc.rep_cnt) * odd_stride);

            const uint32_t nonseq_cnt = (tc.rep_cnt < 16u) ? tc.rep_cnt : 16u;
            std::vector<uint32_t> nonseq_ids(nonseq_cnt);
            for (uint32_t i = 0u; i < nonseq_cnt; ++i) {
                nonseq_ids[i] = (i + 1u == nonseq_cnt)
                    ? (0xFFFF0000u + i)
                    : (tc.K + i * 37u + 3u);
            }
            AlignedBuf ref_nonseq(static_cast<size_t>(nonseq_cnt) * tc.S);
            AlignedBuf cand_nonseq(static_cast<size_t>(nonseq_cnt) * tc.S);
            AlignedBuf ref_p0(tc.S), ref_plast(tc.S), ref_prep(tc.S), ref_rsingle(tc.S);
            AlignedBuf cnd_p0(tc.S), cnd_plast(tc.S), cnd_prep(tc.S), cnd_rsingle(tc.S);

            // Build reference packets once using default persistent D-table encoder (Auto ISA)
            {
                WirehairV3EncoderOptions eo_ref{};
                if (tc.mt) eo_ref.exec = ex4;
                WirehairV3Requirements r_ref{};
                WH3_REQUIRE(wirehair_v3_encoder_requirements(&desc, &eo_ref, &r_ref) == WirehairV3_Success);
                AlignedBuf ea_ref(static_cast<size_t>(r_ref.arena_bytes));
                WirehairV3Encoder* enc_ref = nullptr;
                WH3_REQUIRE(wirehair_v3_encoder_init(&desc, msg.ptr, &eo_ref, ea_ref.ptr, ea_ref.len, &enc_ref) == WirehairV3_Success);

                uint32_t l0 = 0u, ll = 0u, lr = 0u, ls = 0u;
                std::memset(ref_range.ptr, 0x5Au, ref_range.len);
                WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc_ref, 0u, ref_p0.ptr, tc.S, &l0) == WirehairV3_Success);
                WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc_ref, tc.K - 1u, ref_plast.ptr, tc.S, &ll) == WirehairV3_Success);
                WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc_ref, tc.K + 3u, ref_prep.ptr, tc.S, &lr) == WirehairV3_Success);
                WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc_ref, tc.K + 7u, ref_rsingle.ptr, tc.S, &ls) == WirehairV3_Success);
                WH3_REQUIRE(l0 == tc.S && ll == tc.fb && lr == tc.S && ls == tc.S);
                WH3_REQUIRE(wirehair_v3_encoder_emit_range(enc_ref, tc.K, tc.rep_cnt, ref_range.ptr, odd_stride) == WirehairV3_Success);
                WH3_REQUIRE(wirehair_v3_encoder_emit_repairs(enc_ref, nonseq_ids.data(), nonseq_cnt, ref_nonseq.ptr, tc.S) == WirehairV3_Success);
            }

            // Test every live ISA on smaller/medium cases, and Auto + Scalar/SIMD endpoints on giant cases
            for (size_t pi = 0u; pi < isa_pairs.size(); ++pi) {
                const WirehairV3IsaOverride ov = isa_pairs[pi].ov;
                if (tc.K >= 16384u && pi > 0u && pi + 1u < isa_pairs.size()) {
                    // On >= 16,384 blocks, test Scalar (pi==0) and top SIMD ISA (pi==last) to keep ctest fast!
                    if (tc.heavy_only && pi == 0u) continue;
                    if (!tc.heavy_only && pi != 0u && pi + 1u != isa_pairs.size()) continue;
                }
                if (tc.rep_cnt > 4096u && pi != 0u && pi + 1u != isa_pairs.size()) continue;

                WirehairV3PlanOptions po{};
                po.isa_override = ov;
                if (tc.mt) po.exec = ex4;

                AlignedBuf parena(tc.with_plan ? [&]() -> size_t {
                    WirehairV3PlanRequirements pr{};
                    WH3_REQUIRE(wirehair_v3_plan_requirements(0ULL, tc.K, tc.seed, &po, &pr) == WirehairV3_Success);
                    return static_cast<size_t>(pr.arena_bytes);
                }() : 64u);

                WirehairV3EncoderPlan* plan = nullptr;
                if (tc.with_plan) {
                    WH3_REQUIRE(wirehair_v3_plan_init(0ULL, tc.K, tc.seed, &po, parena.ptr, parena.len, &plan) == WirehairV3_Success);
                }

                WirehairV3EncoderOptions eo_cand{};
                if (tc.mt) eo_cand.exec = ex4;
                eo_cand.isa_override   = ov;
                eo_cand.strip_resident = 1u;

                WirehairV3Requirements r_cand{};
                if (tc.with_plan) {
                    WH3_REQUIRE(wirehair_v3_encoder_requirements_with_plan(plan, &desc, &eo_cand, &r_cand) == WirehairV3_Success);
                } else {
                    WH3_REQUIRE(wirehair_v3_encoder_requirements(&desc, &eo_cand, &r_cand) == WirehairV3_Success);
                }
                AlignedBuf ea_cand(static_cast<size_t>(r_cand.arena_bytes));
                std::memset(cand_range.ptr, 0x5Au, cand_range.len);

#ifndef WH3_TEST_SANITIZED
                const uint64_t alloc_before = g_hot_alloc_count.load(std::memory_order_seq_cst);
                g_track_hot_alloc.store(true, std::memory_order_seq_cst);
#endif
                WirehairV3Encoder* enc_cand = nullptr;
                if (tc.with_plan) {
                    WH3_REQUIRE(wirehair_v3_encoder_init_with_plan(
                        plan, &desc, msg.ptr, &eo_cand, ea_cand.ptr, ea_cand.len, &enc_cand) == WirehairV3_Success);
                } else {
                    WH3_REQUIRE(wirehair_v3_encoder_init(
                        &desc, msg.ptr, &eo_cand, ea_cand.ptr, ea_cand.len, &enc_cand) == WirehairV3_Success);
                }

                uint32_t l0 = 0u, ll = 0u, lr = 0u, ls = 0u;
                WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc_cand, 0u, cnd_p0.ptr, tc.S, &l0) == WirehairV3_Success);
                WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc_cand, tc.K - 1u, cnd_plast.ptr, tc.S, &ll) == WirehairV3_Success);
                WH3_REQUIRE(wirehair_v3_encoder_emit_packet(enc_cand, tc.K + 3u, cnd_prep.ptr, tc.S, &lr) == WirehairV3_Success);
                WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc_cand, tc.K + 7u, cnd_rsingle.ptr, tc.S, &ls) == WirehairV3_Success);
                WH3_REQUIRE(wirehair_v3_encoder_emit_range(enc_cand, tc.K, tc.rep_cnt, cand_range.ptr, odd_stride) == WirehairV3_Success);
                WH3_REQUIRE(wirehair_v3_encoder_emit_repairs(enc_cand, nonseq_ids.data(), nonseq_cnt, cand_nonseq.ptr, tc.S) == WirehairV3_Success);

#ifndef WH3_TEST_SANITIZED
                g_track_hot_alloc.store(false, std::memory_order_seq_cst);
                g_hot_alloc_checks_run.fetch_add(1ULL, std::memory_order_relaxed);
                const uint64_t alloc_after = g_hot_alloc_count.load(std::memory_order_seq_cst);
                WH3_REQUIRE(alloc_after == alloc_before);
#endif

                WH3_REQUIRE(l0 == tc.S && ll == tc.fb && lr == tc.S && ls == tc.S);
                WH3_REQUIRE(std::memcmp(ref_p0.ptr,      cnd_p0.ptr,      tc.S)  == 0);
                WH3_REQUIRE(std::memcmp(ref_plast.ptr,   cnd_plast.ptr,   tc.fb) == 0);
                WH3_REQUIRE(std::memcmp(ref_prep.ptr,    cnd_prep.ptr,    tc.S)  == 0);
                WH3_REQUIRE(std::memcmp(ref_rsingle.ptr, cnd_rsingle.ptr, tc.S)  == 0);
                WH3_REQUIRE(std::memcmp(ref_range.ptr,   cand_range.ptr,  cand_range.len)  == 0);
                WH3_REQUIRE(std::memcmp(ref_nonseq.ptr,  cand_nonseq.ptr, cand_nonseq.len) == 0);

                // Round-trip decode verification (exercises L3 Schur-Y decoder on K >= 4096, S >= 4096 across ISAs!)
                if (tc.K <= 16384u && tc.rep_cnt >= 12u) {
                    const uint32_t drop_n = (tc.K / 2u < tc.rep_cnt - 4u) ? (tc.K / 2u) : (tc.rep_cnt - 4u);
                    if (drop_n > 0u) {
                        WirehairV3DecoderOptions dopt{};
                        dopt.isa_override      = ov;
                        dopt.max_extra_repairs = 16u;
                        if (tc.mt) dopt.exec   = ex4;

                        WirehairV3Requirements dreq{};
                        WH3_REQUIRE(wirehair_v3_decoder_requirements(&desc, &dopt, &dreq) == WirehairV3_Success);
                        AlignedBuf da(static_cast<size_t>(dreq.arena_bytes));
                        WirehairV3Decoder* dec = nullptr;
                        WH3_REQUIRE(wirehair_v3_decoder_init(&desc, &dopt, da.ptr, da.len, &dec) == WirehairV3_Success);

                        // Drop first `drop_n - 1` blocks and final short block `K - 1`!
                        uint32_t dropped = 0u;
                        for (uint32_t id = 0u; id < tc.K; ++id) {
                            const bool drop = (id + 1u == tc.K) || (dropped + 1u < drop_n);
                            if (drop && dropped < drop_n) {
                                ++dropped;
                                continue;
                            }
                            const uint32_t plen = (id + 1u == tc.K) ? tc.fb : tc.S;
                            uint32_t sl = 0u, cap = 0u; void* sp = nullptr;
                            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl, &sp, &cap) == WirehairV3_Success);
                            std::memcpy(sp, msg.ptr + static_cast<size_t>(id) * tc.S, plen);
                            const WirehairV3Result cr = wirehair_v3_decoder_commit_slot(dec, sl, id, plen);
                            WH3_REQUIRE(cr == WirehairV3_NeedMore || cr == WirehairV3_Success);
                        }

                        bool solved = false;
                        for (uint32_t r = 0u; r < tc.rep_cnt && !solved; ++r) {
                            uint32_t sl = 0u, cap = 0u; void* sp = nullptr;
                            WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &sl, &sp, &cap) == WirehairV3_Success);
                            std::memcpy(sp, cand_range.ptr + static_cast<size_t>(r) * odd_stride, tc.S);
                            const WirehairV3Result cr = wirehair_v3_decoder_commit_slot(dec, sl, tc.K + r, tc.S);
                            WH3_REQUIRE(cr == WirehairV3_NeedMore || cr == WirehairV3_Success);
                            if (r + 1u >= dropped) {
                                const WirehairV3Result tr = wirehair_v3_decoder_try_decode(dec);
                                if (tr == WirehairV3_Success) {
                                    solved = true;
                                    break;
                                }
                                WH3_REQUIRE(tr == WirehairV3_NeedMore);
                            }
                        }
                        WH3_REQUIRE(solved);
                        const void* view_ptr = nullptr;
                        uint64_t view_len = 0ULL;
                        WH3_REQUIRE(wirehair_v3_decoder_message_view(dec, &view_ptr, &view_len) == WirehairV3_Success);
                        WH3_REQUIRE(view_len == mb && std::memcmp(view_ptr, msg.ptr, static_cast<size_t>(mb)) == 0);
                    }
                }
            }
        }
    }
}

}  // namespace


// ============================================================================
// Suite [17/17]: Plan-Attached R4 Direct Small-Loss Fastpath & Front-Shortening
// ============================================================================
static void test_plan_direct_r4_and_front_shortening(bool fast_mode) {
    std::printf("[17/17] Plan-Attached R4 Direct Small-Loss (10-ISA, PROT_READ 8T, Corrupt-Tail, C++20) & Front-Shortening...\n");

    struct [[maybe_unused]] HotAllocScope {
#ifndef WH3_TEST_SANITIZED
        uint64_t before;
        HotAllocScope() noexcept : before(g_hot_alloc_count.load(std::memory_order_seq_cst)) {
            g_track_hot_alloc.store(true, std::memory_order_seq_cst);
        }
        ~HotAllocScope() {
            g_track_hot_alloc.store(false, std::memory_order_seq_cst);
            g_hot_alloc_checks_run.fetch_add(1ULL, std::memory_order_relaxed);
            WH3_REQUIRE(g_hot_alloc_count.load(std::memory_order_seq_cst) == before);
        }
#else
        HotAllocScope() noexcept {}
        ~HotAllocScope() noexcept {}
#endif
    };

    const std::vector<LiveIsaEntry> isas = collect_live_isa_pairs();
    WH3_REQUIRE(!isas.empty());
    SimpleThreadPool pool4(4u);

    // 17a. Negative option & aliasing contracts for WIREHAIR_V3_DECODER_*_WITH_PLAN
    {
        constexpr uint32_t K = 64u, S = 128u;
        WirehairV3Descriptor desc{}, desc_bad_k{}, desc_bad_seed{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&desc, 0ULL, static_cast<uint64_t>(K) * S, S, 0u) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_descriptor_init(&desc_bad_k, 0ULL, static_cast<uint64_t>(K + 1u) * S, S, 0u) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_descriptor_init(&desc_bad_seed, 0ULL, static_cast<uint64_t>(K) * S, S, 9u) == WirehairV3_Success);

        WirehairV3PlanRequirements preq{};
        WH3_REQUIRE(wirehair_v3_plan_requirements(0ULL, K, 0u, nullptr, &preq) == WirehairV3_Success);
        AlignedBuf pa(static_cast<size_t>(preq.arena_bytes));
        WirehairV3EncoderPlan* plan = nullptr;
        WH3_REQUIRE(wirehair_v3_plan_init(0ULL, K, 0u, nullptr, pa.ptr, pa.len, &plan) == WirehairV3_Success);

        WirehairV3Requirements dreq{};
        for (size_t bad_ueo : {size_t{2u}, size_t{3u}, size_t{62u}, size_t{63u}, ~size_t{0u}}) {
            WirehairV3DecoderOptions dop{};
            dop.use_external_output = bad_ueo;
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&desc, &dop, &dreq) == WirehairV3_InvalidInput);
        }
        // Misaligned plan pointer or uninitialized magic at 64B-aligned buffer -> InvalidInput
        AlignedBuf fake_pa(256u);
        std::memset(fake_pa.ptr, 0, fake_pa.len);
        {
            WirehairV3DecoderOptions dop_unaligned{};
            dop_unaligned.plan = reinterpret_cast<const WirehairV3EncoderPlan*>(pa.ptr + 8u);
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&desc, &dop_unaligned, &dreq) == WirehairV3_InvalidInput);

            WirehairV3DecoderOptions dop{};
            dop.plan = reinterpret_cast<const WirehairV3EncoderPlan*>(fake_pa.ptr);
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&desc, &dop, &dreq) == WirehairV3_InvalidInput);
        }
        // Mismatched K or seed -> InvalidInput
        {
            WirehairV3DecoderOptions dop{};
            dop.plan = plan;
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&desc_bad_k, &dop, &dreq) == WirehairV3_InvalidInput);
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&desc_bad_seed, &dop, &dreq) == WirehairV3_InvalidInput);
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&desc, &dop, &dreq) == WirehairV3_Success);

            // req_out, decoder_out, arena, or external_output_buf aliasing plan_arena -> InvalidInput (preserving plan_arena!)
            WH3_REQUIRE(pa.len >= 256u);
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&desc, &dop, reinterpret_cast<WirehairV3Requirements*>(pa.ptr + 128u)) == WirehairV3_InvalidInput);
            AlignedBuf da(static_cast<size_t>(dreq.arena_bytes));
            auto** aliased_out = reinterpret_cast<WirehairV3Decoder**>(pa.ptr + 128u);
            WirehairV3Decoder* saved_word = *aliased_out;
            WH3_REQUIRE(wirehair_v3_decoder_init(&desc, &dop, da.ptr, da.len, aliased_out) == WirehairV3_InvalidInput);
            WH3_REQUIRE(*aliased_out == saved_word);

            WirehairV3Decoder* dec = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_init(&desc, &dop, pa.ptr, pa.len, &dec) == WirehairV3_InvalidInput);

            WirehairV3DecoderOptions dop_ext{};
            dop_ext.use_external_output   = 1u;
            dop_ext.plan                  = plan;
            dop_ext.external_output_buf   = pa.ptr;
            dop_ext.external_output_bytes = static_cast<uint64_t>(K) * S;
            if (pa.len >= static_cast<size_t>(K) * S) {
                WH3_REQUIRE(wirehair_v3_decoder_init(&desc, &dop_ext, da.ptr, da.len, &dec) == WirehairV3_InvalidInput);
            }
        }
    }

    // 17b. Multi-ISA 1T & 4T R4 direct decode (m=1..4 + m=5/uncached/odd-S/surplus/20KB-crossover fallbacks + CorruptPayload atomicity)
    const uint32_t test_ks[] = {2u, 16u, 33u, 64u, 256u, 1024u, 2048u};
    const uint32_t test_ss[] = {64u, 1000u, 1407u, 20000u};
    for (uint32_t K : test_ks) {
        if (fast_mode && (K == 33u || K == 2048u)) continue;
        for (const auto& isa : isas) {
            WirehairV3PlanOptions pop{};
            pop.isa_override = isa.ov;
            WirehairV3PlanRequirements preq{};
            WH3_REQUIRE(wirehair_v3_plan_requirements(0ULL, K, 0u, &pop, &preq) == WirehairV3_Success);
            AlignedBuf pa(static_cast<size_t>(preq.arena_bytes));
            WirehairV3EncoderPlan* plan = nullptr;
            {
                HotAllocScope ha;
                WH3_REQUIRE(wirehair_v3_plan_init(0ULL, K, 0u, &pop, pa.ptr, pa.len, &plan) == WirehairV3_Success);
            }

            for (uint32_t S : test_ss) {
                if (S == 20000u && K != 1024u) continue; // S=20000 exercises 1T m_cap=2 vs 4T m_cap=4 crossover at K=1024
                if (K >= 1024u && S == 1407u && isa.ov != isas.back().ov && isa.ov != WirehairV3Isa_Scalar) continue;
                const uint32_t final_b = (S > 17u) ? (S - 13u) : S; // short final block!
                const uint64_t msg_b   = static_cast<uint64_t>(K - 1u) * S + final_b;

                AlignedBuf msg(static_cast<size_t>(msg_b));
                fill_pattern(msg.ptr, msg.len, (static_cast<uint64_t>(K) << 24u) ^ S ^ static_cast<uint32_t>(isa.ov));

                WirehairV3Descriptor desc{};
                WH3_REQUIRE(wirehair_v3_descriptor_init(&desc, 0ULL, msg_b, S, 0u) == WirehairV3_Success);
                WirehairV3EncoderOptions eop{};
                eop.isa_override = isa.ov;
                eop.exec         = pool4.make_exec();
                WirehairV3Requirements ereq{};
                WH3_REQUIRE(wirehair_v3_encoder_requirements_with_plan(plan, &desc, &eop, &ereq) == WirehairV3_Success);
                AlignedBuf ea(static_cast<size_t>(ereq.arena_bytes));
                WirehairV3Encoder* enc = nullptr;
                WH3_REQUIRE(wirehair_v3_encoder_init_with_plan(plan, &desc, msg.ptr, &eop, ea.ptr, ea.len, &enc) == WirehairV3_Success);

                AlignedBuf reps(10ULL * S);
                WH3_REQUIRE(wirehair_v3_encoder_emit_range(enc, K, 10u, reps.ptr, S) == WirehairV3_Success);

                const uint32_t max_m = (K < 5u) ? K : 5u; // m=1..4 direct + m=5 fallback
                for (uint32_t m = 1u; m <= max_m; ++m) {
                    for (int mt = 0; mt < 2; ++mt) {
                        if (mt == 1 && S < 256u) continue;
                        AlignedBuf ext_out(static_cast<size_t>(K) * S);
                        std::memset(ext_out.ptr, 0x3C, ext_out.len);

                        WirehairV3DecoderOptions dop{};
                        dop.isa_override          = isa.ov;
                        dop.use_external_output   = 1u;
                        dop.plan                  = plan;
                        dop.external_output_buf   = ext_out.ptr;
                        dop.external_output_bytes = ext_out.len;
                        if (mt == 1) dop.exec = pool4.make_exec();

                        WirehairV3Requirements dreq{}, dreq_no_plan{};
                        WirehairV3DecoderOptions dop_np = dop;
                        dop_np.plan = nullptr;
                        WH3_REQUIRE(wirehair_v3_decoder_requirements(&desc, &dop, &dreq) == WirehairV3_Success);
                        WH3_REQUIRE(wirehair_v3_decoder_requirements(&desc, &dop_np, &dreq_no_plan) == WirehairV3_Success);
                        // 0 extra decoder arena bytes when binding a plan!
                        WH3_REQUIRE(dreq.arena_bytes == dreq_no_plan.arena_bytes);

                        AlignedBuf da(static_cast<size_t>(dreq.arena_bytes));
                        std::vector<uint8_t> lost(K, 0u);
                        lost[K - 1u] = 1u; // Always erase short final block K - 1!
                        uint32_t er = 1u;
                        for (uint32_t step = 0u; er < m; ++step) {
                            const uint32_t idx = static_cast<uint32_t>((step * 2654435761ULL) % (K - 1u));
                            if (!lost[idx]) { lost[idx] = 1u; ++er; }
                        }

                        WirehairV3Decoder* dec = nullptr;
                        WirehairV3Result last_r = WirehairV3_NeedMore;
                        {
                            HotAllocScope ha;
                            WH3_REQUIRE(wirehair_v3_decoder_init(&desc, &dop, da.ptr, da.len, &dec) == WirehairV3_Success);
                            for (uint32_t i = 0u; i < K; ++i) {
                                if (lost[i]) continue;
                                const uint32_t plen = (i + 1u == K) ? final_b : S;
                                last_r = wirehair_v3_decoder_push_packet(dec, i, msg.ptr + static_cast<size_t>(i) * S, plen);
                                WH3_REQUIRE(last_r == WirehairV3_NeedMore);
                            }
                            for (uint32_t r = 0u; r < 10u && last_r == WirehairV3_NeedMore; ++r) {
                                last_r = wirehair_v3_decoder_push_packet(dec, K + r, reps.ptr + static_cast<size_t>(r) * S, S);
                            }
                        }
                        WH3_REQUIRE(last_r == WirehairV3_Success);
                        const void* vptr = nullptr;
                        uint64_t vlen = 0ULL;
                        WH3_REQUIRE(wirehair_v3_decoder_message_view(dec, &vptr, &vlen) == WirehairV3_Success);
                        WH3_REQUIRE(vlen == msg_b && std::memcmp(vptr, msg.ptr, static_cast<size_t>(msg_b)) == 0);
                        // Post-decode repair verification must remain intact after direct R4 decode!
                        WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, K + 6u, reps.ptr + 6ULL * S, S) == WirehairV3_Success);
                    }
                }

                // Atomic zero-tail CorruptPayload check at K=64, S=1000 (short final block erased, 0x3C external slot untouched!)
                if (K == 64u && S == 1000u && final_b < S) {
                    AlignedBuf ext_out(static_cast<size_t>(K) * S);
                    std::memset(ext_out.ptr, 0x3C, ext_out.len);
                    WirehairV3DecoderOptions dop{};
                    dop.isa_override          = isa.ov;
                    dop.use_external_output   = 1u;
                    dop.plan                  = plan;
                    dop.external_output_buf   = ext_out.ptr;
                    dop.external_output_bytes = ext_out.len;
                    WirehairV3Requirements dreq{};
                    WH3_REQUIRE(wirehair_v3_decoder_requirements(&desc, &dop, &dreq) == WirehairV3_Success);
                    AlignedBuf da(static_cast<size_t>(dreq.arena_bytes));
                    WirehairV3Decoder* dec = nullptr;
                    WH3_REQUIRE(wirehair_v3_decoder_init(&desc, &dop, da.ptr, da.len, &dec) == WirehairV3_Success);
                    // Erase block 0 AND short final block K - 1 (m = 2)
                    for (uint32_t i = 1u; i + 1u < K; ++i) {
                        WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, i, msg.ptr + static_cast<size_t>(i) * S, S) == WirehairV3_NeedMore);
                    }
                    WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, K + 0u, reps.ptr, S) == WirehairV3_NeedMore);
                    AlignedBuf bad_r1(S);
                    std::memcpy(bad_r1.ptr, reps.ptr + S, S);
                    bad_r1.ptr[S - 1u] ^= 0x80u; // corrupt zero-padded tail byte!
                    WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, K + 1u, bad_r1.ptr, S) == WirehairV3_CorruptPayload);
                    // Both missing slots (0 and K - 1) in external_output_buf MUST remain 100% untouched 0x3C!
                    for (uint32_t b = 0u; b < S; ++b) {
                        WH3_REQUIRE(ext_out.ptr[b] == 0x3Cu);
                        WH3_REQUIRE(ext_out.ptr[static_cast<size_t>(K - 1u) * S + b] == 0x3Cu);
                    }
                    // Also verify uncached repair offset >= 4 falls back seamlessly and recovers bit-exact!
                    WH3_REQUIRE(wirehair_v3_decoder_init(&desc, &dop, da.ptr, da.len, &dec) == WirehairV3_Success);
                    for (uint32_t i = 1u; i < K; ++i) {
                        const uint32_t plen = (i + 1u == K) ? final_b : S;
                        WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, i, msg.ptr + static_cast<size_t>(i) * S, plen) == WirehairV3_NeedMore);
                    }
                    WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, K + 5u, reps.ptr + 5ULL * S, S) == WirehairV3_Success);
                    WH3_REQUIRE(std::memcmp(ext_out.ptr, msg.ptr, static_cast<size_t>(msg_b)) == 0);
                }
            }
        }
    }

    // 17c. Hardware PROT_READ mmap on WirehairV3EncoderPlan shared concurrently across 8 direct-R4 decoder threads + C++20 RAII wrapper!
#if defined(__unix__) || defined(__APPLE__)
    {
        const long pg_raw = ::sysconf(_SC_PAGESIZE);
        WH3_REQUIRE(pg_raw > 0);
        const size_t pg = static_cast<size_t>(pg_raw);
        constexpr uint32_t K = 256u, S = 1408u;
        const uint64_t mb = static_cast<uint64_t>(K) * S;
        WirehairV3Descriptor desc{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&desc, 0ULL, mb, S, 0u) == WirehairV3_Success);
        WirehairV3PlanRequirements preq{};
        WH3_REQUIRE(wirehair_v3_plan_requirements(0ULL, K, 0u, nullptr, &preq) == WirehairV3_Success);
        const size_t map_len = ((static_cast<size_t>(preq.arena_bytes) + pg - 1u) / pg) * pg;
        void* map_ptr = ::mmap(nullptr, map_len, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
        WH3_REQUIRE(map_ptr != MAP_FAILED);
        WirehairV3EncoderPlan* ro_plan = nullptr;
        WH3_REQUIRE(wirehair_v3_plan_init(0ULL, K, 0u, nullptr, map_ptr, static_cast<size_t>(preq.arena_bytes), &ro_plan) == WirehairV3_Success);
        WH3_REQUIRE(::mprotect(map_ptr, map_len, PROT_READ) == 0);

        AlignedBuf msg(static_cast<size_t>(mb)), reps(4ULL * S);
        fill_pattern(msg.ptr, msg.len, 0x2561408ULL);
        {
            WirehairV3Requirements er{};
            WH3_REQUIRE(wirehair_v3_encoder_requirements_with_plan(ro_plan, &desc, nullptr, &er) == WirehairV3_Success);
            AlignedBuf ea(static_cast<size_t>(er.arena_bytes));
            WirehairV3Encoder* enc = nullptr;
            WH3_REQUIRE(wirehair_v3_encoder_init_with_plan(ro_plan, &desc, msg.ptr, nullptr, ea.ptr, ea.len, &enc) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_encoder_emit_range(enc, K, 4u, reps.ptr, S) == WirehairV3_Success);
        }

        std::vector<std::thread> ths;
        for (uint32_t t = 0u; t < 8u; ++t) {
            ths.emplace_back([&, t]() {
                const uint32_t m = 1u + (t % 4u);
                WirehairV3DecoderOptions dop{};
                dop.plan = ro_plan;
                WirehairV3Requirements dr{};
                WH3_REQUIRE(wirehair_v3_decoder_requirements(&desc, &dop, &dr) == WirehairV3_Success);
                AlignedBuf da(static_cast<size_t>(dr.arena_bytes));
                WirehairV3Decoder* dec = nullptr;
                WH3_REQUIRE(wirehair_v3_decoder_init(&desc, &dop, da.ptr, da.len, &dec) == WirehairV3_Success);
                for (uint32_t i = m; i < K; ++i) {
                    WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, i, msg.ptr + static_cast<size_t>(i) * S, S) == WirehairV3_NeedMore);
                }
                WirehairV3Result r = WirehairV3_NeedMore;
                for (uint32_t q = 0u; q < m; ++q) {
                    r = wirehair_v3_decoder_push_packet(dec, K + q, reps.ptr + static_cast<size_t>(q) * S, S);
                }
                WH3_REQUIRE(r == WirehairV3_Success);
                const void* vp = nullptr; uint64_t vl = 0ULL;
                WH3_REQUIRE(wirehair_v3_decoder_message_view(dec, &vp, &vl) == WirehairV3_Success);
                WH3_REQUIRE(vl == mb && std::memcmp(vp, msg.ptr, static_cast<size_t>(mb)) == 0);
            });
        }
        for (auto& th : ths) th.join();
        WH3_REQUIRE(::munmap(map_ptr, map_len) == 0);
    }
#endif

    // Live 63-thread canary worker-stack audit (<= 12,288 B) on both fast-dot and generic direct-R4 MT workers!
#ifndef WH3_TEST_SANITIZED
    {
        Audited63TWorkerPool pool63;
        const WirehairV3Exec ex63 = pool63.make_exec();
        constexpr uint32_t K = 512u, S = 4096u;
        AlignedBuf msg(K * S), reps(4u * S);
        fill_pattern(msg.ptr, msg.len, 0x6373746BULL);
        WirehairV3Descriptor desc{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&desc, 0ULL, K * S, S, 0u) == WirehairV3_Success);
        for (const auto& isa : isas) {
            WirehairV3PlanOptions pop{};
            pop.isa_override = isa.ov;
            WirehairV3PlanRequirements preq{};
            WH3_REQUIRE(wirehair_v3_plan_requirements(0ULL, K, 0u, &pop, &preq) == WirehairV3_Success);
            AlignedBuf pa(static_cast<size_t>(preq.arena_bytes));
            WirehairV3EncoderPlan* plan = nullptr;
            WH3_REQUIRE(wirehair_v3_plan_init(0ULL, K, 0u, &pop, pa.ptr, pa.len, &plan) == WirehairV3_Success);

            WirehairV3EncoderOptions eop{};
            eop.isa_override = isa.ov;
            WirehairV3Requirements ereq{};
            WH3_REQUIRE(wirehair_v3_encoder_requirements_with_plan(plan, &desc, &eop, &ereq) == WirehairV3_Success);
            AlignedBuf ea(static_cast<size_t>(ereq.arena_bytes));
            WirehairV3Encoder* enc = nullptr;
            WH3_REQUIRE(wirehair_v3_encoder_init_with_plan(plan, &desc, msg.ptr, &eop, ea.ptr, ea.len, &enc) == WirehairV3_Success);
            WH3_REQUIRE(wirehair_v3_encoder_emit_range(enc, K, 4u, reps.ptr, S) == WirehairV3_Success);

            WirehairV3DecoderOptions dop{};
            dop.isa_override = isa.ov;
            dop.plan         = plan;
            dop.exec                = ex63;
            WirehairV3Requirements dreq{};
            WH3_REQUIRE(wirehair_v3_decoder_requirements(&desc, &dop, &dreq) == WirehairV3_Success);
            AlignedBuf da(static_cast<size_t>(dreq.arena_bytes));
            WirehairV3Decoder* dec = nullptr;
            WH3_REQUIRE(wirehair_v3_decoder_init(&desc, &dop, da.ptr, da.len, &dec) == WirehairV3_Success);
            for (uint32_t i = 4u; i < K; ++i) {
                WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, i, msg.ptr + i * S, S) == WirehairV3_NeedMore);
            }
            WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, K + 0u, reps.ptr + 0u * S, S) == WirehairV3_NeedMore);
            WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, K + 1u, reps.ptr + 1u * S, S) == WirehairV3_NeedMore);
            WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, K + 2u, reps.ptr + 2u * S, S) == WirehairV3_NeedMore);
            WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, K + 3u, reps.ptr + 3u * S, S) == WirehairV3_Success);
        }
        const size_t max_st = pool63.join_and_max_worker_stack();
        WH3_REQUIRE(max_st <= 12288u);
    }
#endif

    // C++20 wirehair::Decoder::init(..., &plan) lifetime-retention verification
    {
        constexpr uint32_t K = 64u, S = 256u;
        AlignedBuf msg(K * S), rep(4u * S);
        fill_pattern(msg.ptr, msg.len, 0xC20DECULL);
        wirehair::Descriptor desc{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&desc, 0ULL, K * S, S, 0u) == WirehairV3_Success);
        wirehair::Decoder cpp_dec;
        {
            wirehair::Plan cpp_plan;
            WH3_REQUIRE(cpp_plan.init(K, 0u) == WirehairV3_Success);
            wirehair::Encoder cpp_enc;
            WH3_REQUIRE(cpp_enc.init(desc, wirehair::View(msg.ptr, msg.len), {}, &cpp_plan) == WirehairV3_Success);
            WH3_REQUIRE(cpp_enc.emit_range(K, 3u, wirehair::Bytes(rep.ptr, 3u * S)) == WirehairV3_Success);
            WH3_REQUIRE(cpp_dec.init(desc, {}, &cpp_plan) == WirehairV3_Success);
            // cpp_plan leaves scope here; cpp_dec retains ref-counted plan arena!
        }
        for (uint32_t i = 3u; i < K; ++i) {
            WH3_REQUIRE(cpp_dec.push_packet(i, wirehair::View(msg.ptr + i * S, S)) == WirehairV3_NeedMore);
        }
        WH3_REQUIRE(cpp_dec.push_packet(K + 0u, wirehair::View(rep.ptr + 0u * S, S)) == WirehairV3_NeedMore);
        WH3_REQUIRE(cpp_dec.push_packet(K + 1u, wirehair::View(rep.ptr + 1u * S, S)) == WirehairV3_NeedMore);
        WH3_REQUIRE(cpp_dec.push_packet(K + 2u, wirehair::View(rep.ptr + 2u * S, S)) == WirehairV3_Success);
        wirehair::View rec_view;
        WH3_REQUIRE(cpp_dec.message_view(rec_view) == WirehairV3_Success);
        WH3_REQUIRE(rec_view.size() == msg.len && std::memcmp(rec_view.data(), msg.ptr, msg.len) == 0);
    }

    // 17d. Leading-Zero Front-Shortening Recipe Verification:
    //   (1) Exact k = 1,024 -> M = 2,049 (seed = 0) 3-of-8 witness ({264, 770, 957} + {0, 1, 7}):
    //       native K = 1,024 returns NeedMore, shortened M = 2,049 returns Success bit-exact!
    //   (2) Boundary k = 2,048 -> M = 2,049 (z = 1) with odd S = 1,407 B (S-TAIL), short final_block_bytes = 313 B,
    //       trailing r = 118 burst erasing final block, and deterministic shuffled arrivals!
    {
        constexpr uint32_t k1 = 1024u, M1 = 2049u, z1 = M1 - k1, S1 = 64u;
        AlignedBuf real1(k1 * S1), virt1(M1 * S1), rep_nat(8u * S1), rep_sh(8u * S1), zblk1(S1);
        fill_pattern(real1.ptr, real1.len, 0x10242049ULL);
        std::memset(virt1.ptr, 0, z1 * S1);
        std::memcpy(virt1.ptr + z1 * S1, real1.ptr, real1.len);
        std::memset(zblk1.ptr, 0, S1);

        WirehairV3Descriptor d_nat{}, d_sh{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&d_nat, 0ULL, static_cast<uint64_t>(k1) * S1, S1, 0u) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_descriptor_init(&d_sh,  0ULL, static_cast<uint64_t>(M1) * S1, S1, 0u) == WirehairV3_Success);

        WirehairV3Requirements er_n{}, dr_n{}, er_s{}, dr_s{};
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&d_nat, nullptr, &er_n) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_requirements(&d_nat, nullptr, &dr_n) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&d_sh,  nullptr, &er_s) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_requirements(&d_sh,  nullptr, &dr_s) == WirehairV3_Success);

        AlignedBuf ea_n(static_cast<size_t>(er_n.arena_bytes)), da_n(static_cast<size_t>(dr_n.arena_bytes));
        AlignedBuf ea_s(static_cast<size_t>(er_s.arena_bytes)), da_s(static_cast<size_t>(dr_s.arena_bytes));
        WirehairV3Encoder *enc_n = nullptr, *enc_s = nullptr;
        WirehairV3Decoder *dec_n = nullptr, *dec_s = nullptr;
        WH3_REQUIRE(wirehair_v3_encoder_init(&d_nat, real1.ptr, nullptr, ea_n.ptr, ea_n.len, &enc_n) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_init(&d_nat, nullptr, da_n.ptr, da_n.len, &dec_n) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_encoder_init(&d_sh,  virt1.ptr, nullptr, ea_s.ptr, ea_s.len, &enc_s) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_init(&d_sh,  nullptr, da_s.ptr, da_s.len, &dec_s) == WirehairV3_Success);

        WH3_REQUIRE(wirehair_v3_encoder_emit_range(enc_n, k1, 8u, rep_nat.ptr, S1) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_encoder_emit_range(enc_s, M1, 8u, rep_sh.ptr,  S1) == WirehairV3_Success);

        for (uint32_t i = 0u; i < k1; ++i) {
            if (i == 264u || i == 770u || i == 957u) continue;
            WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec_n, i, real1.ptr + i * S1, S1) == WirehairV3_NeedMore);
        }
        WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec_n, k1 + 0u, rep_nat.ptr + 0u * S1, S1) == WirehairV3_NeedMore);
        WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec_n, k1 + 1u, rep_nat.ptr + 1u * S1, S1) == WirehairV3_NeedMore);
        WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec_n, k1 + 7u, rep_nat.ptr + 7u * S1, S1) == WirehairV3_NeedMore);

        {
            HotAllocScope ha;
            for (uint32_t i = 0u; i < z1; ++i) {
                WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec_s, i, zblk1.ptr, S1) == WirehairV3_NeedMore);
            }
            for (uint32_t i = 0u; i < k1; ++i) {
                if (i == 264u || i == 770u || i == 957u) continue;
                WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec_s, z1 + i, real1.ptr + i * S1, S1) == WirehairV3_NeedMore);
            }
            WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec_s, M1 + 0u, rep_sh.ptr + 0u * S1, S1) == WirehairV3_NeedMore);
            WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec_s, M1 + 1u, rep_sh.ptr + 1u * S1, S1) == WirehairV3_NeedMore);
            WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec_s, M1 + 7u, rep_sh.ptr + 7u * S1, S1) == WirehairV3_Success);
        }
        const void* vptr = nullptr; uint64_t vlen = 0ULL;
        WH3_REQUIRE(wirehair_v3_decoder_message_view(dec_s, &vptr, &vlen) == WirehairV3_Success);
        WH3_REQUIRE(vlen == static_cast<uint64_t>(M1) * S1);
        WH3_REQUIRE(std::memcmp(static_cast<const uint8_t*>(vptr) + z1 * S1, real1.ptr, real1.len) == 0);
    }

    {
        constexpr uint32_t k2 = 2048u, M2 = 2049u, z2 = M2 - k2, S2 = 1407u, fb2 = 313u, r_burst = 118u;
        const uint64_t real_b = static_cast<uint64_t>(k2 - 1u) * S2 + fb2;
        const uint64_t virt_b = static_cast<uint64_t>(z2) * S2 + real_b;
        AlignedBuf virt2(static_cast<size_t>(virt_b)), reps2(r_burst * S2), zblk2(S2);
        std::memset(virt2.ptr, 0, z2 * S2);
        std::memset(zblk2.ptr, 0, S2);
        fill_pattern(virt2.ptr + z2 * S2, static_cast<size_t>(real_b), 0x204820491407ULL);

        WirehairV3Descriptor desc2{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&desc2, 0ULL, virt_b, S2, 0u) == WirehairV3_Success);
        WirehairV3EncoderOptions eop2{};
        eop2.strip_resident = 1u;
        WirehairV3DecoderOptions dop2{};
        dop2.max_extra_repairs = 128u;
        WirehairV3Requirements er2{}, dr2{};
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&desc2, &eop2, &er2) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_requirements(&desc2, &dop2, &dr2) == WirehairV3_Success);
        WH3_REQUIRE(dr2.block_count == M2 && dr2.final_block_bytes == fb2);

        AlignedBuf ea2(static_cast<size_t>(er2.arena_bytes)), da2(static_cast<size_t>(dr2.arena_bytes));
        WirehairV3Encoder* enc2 = nullptr;
        WirehairV3Decoder* dec2 = nullptr;
        WH3_REQUIRE(wirehair_v3_encoder_init(&desc2, virt2.ptr, &eop2, ea2.ptr, ea2.len, &enc2) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_encoder_emit_range(enc2, M2, r_burst, reps2.ptr, S2) == WirehairV3_Success);

        std::vector<uint32_t> arrivals;
        arrivals.reserve(k2);
        for (uint32_t i = 0u; i < k2 - r_burst; ++i) arrivals.push_back(z2 + i);
        for (uint32_t r = 0u; r < r_burst; ++r) arrivals.push_back(M2 + r);
        for (size_t idx = arrivals.size(); idx > 1u; --idx) {
            const size_t sw = static_cast<size_t>((idx * 2654435761ULL) % idx);
            std::swap(arrivals[idx - 1u], arrivals[sw]);
        }

        WirehairV3Result last_r = WirehairV3_NeedMore;
        {
            HotAllocScope ha;
            WH3_REQUIRE(wirehair_v3_decoder_init(&desc2, &dop2, da2.ptr, da2.len, &dec2) == WirehairV3_Success);
            for (uint32_t i = 0u; i < z2; ++i) {
                WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec2, i, zblk2.ptr, S2) == WirehairV3_NeedMore);
            }
            for (uint32_t pid : arrivals) {
                const uint8_t* ptr = (pid < M2)
                    ? (virt2.ptr + static_cast<size_t>(pid) * S2)
                    : (reps2.ptr + static_cast<size_t>(pid - M2) * S2);
                const uint32_t plen = (pid + 1u == M2) ? fb2 : S2;
                last_r = wirehair_v3_decoder_push_packet(dec2, pid, ptr, plen);
            }
        }
        WH3_REQUIRE(last_r == WirehairV3_Success);
        const void* vptr = nullptr; uint64_t vlen = 0ULL;
        WH3_REQUIRE(wirehair_v3_decoder_message_view(dec2, &vptr, &vlen) == WirehairV3_Success);
        WH3_REQUIRE(vlen == virt_b);
        WH3_REQUIRE(std::memcmp(static_cast<const uint8_t*>(vptr) + z2 * S2,
                                virt2.ptr + z2 * S2, static_cast<size_t>(real_b)) == 0);
    }

    // 17e. Typed option-field bounds, forged plan-handle hardening, C++20 ReservedSlot plan retention,
    //      and latched CorruptPayload precedence on direct-R4 tail corruption.
    {
        constexpr uint32_t K = 33u, S = 64u, fb = 37u;
        const uint64_t mb = static_cast<uint64_t>(K - 1u) * S + fb;
        WirehairV3Descriptor desc{};
        WH3_REQUIRE(wirehair_v3_descriptor_init(&desc, 0ULL, mb, S, 0u) == WirehairV3_Success);

        WirehairV3PlanRequirements preq{};
        WirehairV3PlanOptions bad_pop{};
        bad_pop.isa_override = static_cast<WirehairV3IsaOverride>(0x10000);
        WH3_REQUIRE(wirehair_v3_plan_requirements(0ULL, K, 0u, &bad_pop, &preq) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_plan_requirements(0ULL, K, 0u, nullptr, &preq) == WirehairV3_Success);
        AlignedBuf pa(static_cast<size_t>(preq.arena_bytes));
        WirehairV3EncoderPlan* plan = nullptr;
        WH3_REQUIRE(wirehair_v3_plan_init(0ULL, K, 0u, nullptr, pa.ptr, pa.len, &plan) == WirehairV3_Success);

        WirehairV3Requirements req{};
        WirehairV3EncoderOptions bad_eop{};
        bad_eop.isa_override = static_cast<WirehairV3IsaOverride>(0x10000);
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&desc, &bad_eop, &req) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_encoder_requirements_with_plan(plan, &desc, &bad_eop, &req) == WirehairV3_InvalidInput);
        bad_eop = WirehairV3EncoderOptions{};
        bad_eop.strip_resident = 2u;
        WH3_REQUIRE(wirehair_v3_encoder_requirements(&desc, &bad_eop, &req) == WirehairV3_InvalidInput);
        WH3_REQUIRE(wirehair_v3_encoder_requirements_with_plan(plan, &desc, &bad_eop, &req) == WirehairV3_InvalidInput);

        WirehairV3DecoderOptions bad_dop{};
        bad_dop.isa_override = static_cast<WirehairV3IsaOverride>(0x10000);
        WH3_REQUIRE(wirehair_v3_decoder_requirements(&desc, &bad_dop, &req) == WirehairV3_InvalidInput);
        bad_dop = WirehairV3DecoderOptions{};
        bad_dop.use_external_output = 2u;
        WH3_REQUIRE(wirehair_v3_decoder_requirements(&desc, &bad_dop, &req) == WirehairV3_InvalidInput);

        // Forged plan arena (zeroed header) must be rejected by decoder_requirements and decoder_init
        AlignedBuf forged_pa(static_cast<size_t>(preq.arena_bytes));
        std::memset(forged_pa.ptr, 0, forged_pa.len);
        bad_dop = WirehairV3DecoderOptions{};
        bad_dop.plan = reinterpret_cast<const WirehairV3EncoderPlan*>(forged_pa.ptr);
        WH3_REQUIRE(wirehair_v3_decoder_requirements(&desc, &bad_dop, &req) == WirehairV3_InvalidInput);

        // C++20 wrapper: reject unretained raw options.plan when plan wrapper pointer is omitted,
        // and retain Plan across Decoder & Plan destruction while ReservedSlot remains outstanding.
        {
            WirehairV3DecoderOptions raw_dop{};
            raw_dop.plan = plan;
            wirehair::Decoder rej_dec;
            WH3_REQUIRE(rej_dec.init(desc, raw_dop, nullptr) == WirehairV3_InvalidInput);
        }
        {
            wirehair::ReservedSlot outliving_slot;
            {
                wirehair::Decoder tmp_dec;
                {
                    wirehair::Plan tmp_plan;
                    WH3_REQUIRE(tmp_plan.init(K, 0u) == WirehairV3_Success);
                    WH3_REQUIRE(tmp_dec.init(desc, {}, &tmp_plan) == WirehairV3_Success);
                }
                WH3_REQUIRE(tmp_dec.reserve_slot(outliving_slot) == WirehairV3_Success);
                std::memset(outliving_slot.payload().data(), 0, outliving_slot.payload().size());
            }
            WH3_REQUIRE(outliving_slot.abort() == WirehairV3_Success);
        }

        // Direct-R4 tail corruption latches CorruptPayload across push_packet/reserve/commit/try_decode while allowing abort_slot
        AlignedBuf msg(static_cast<size_t>(mb)), rep(S);
        fill_pattern(msg.ptr, msg.len, 0x17E0064ULL);
        WirehairV3Requirements ereq{}, dreq{};
        WH3_REQUIRE(wirehair_v3_encoder_requirements_with_plan(plan, &desc, nullptr, &ereq) == WirehairV3_Success);
        AlignedBuf ea(static_cast<size_t>(ereq.arena_bytes));
        WirehairV3Encoder* enc = nullptr;
        WH3_REQUIRE(wirehair_v3_encoder_init_with_plan(plan, &desc, msg.ptr, nullptr, ea.ptr, ea.len, &enc) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_encoder_emit_repair(enc, K, rep.ptr, S, nullptr) == WirehairV3_Success);

        WirehairV3DecoderOptions dop{};
        dop.plan = plan;
        dop.max_extra_repairs = 4u;
        WH3_REQUIRE(wirehair_v3_decoder_requirements(&desc, &dop, &dreq) == WirehairV3_Success);
        AlignedBuf da(static_cast<size_t>(dreq.arena_bytes));
        WirehairV3Decoder* dec = nullptr;
        WH3_REQUIRE(wirehair_v3_decoder_init(&desc, &dop, da.ptr, da.len, &dec) == WirehairV3_Success);

        uint32_t held_abort = 0u, held_commit = 0u, cap = 0u;
        void *p_abort = nullptr, *p_commit = nullptr;
        WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &held_abort, &p_abort, &cap) == WirehairV3_Success);
        WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &held_commit, &p_commit, &cap) == WirehairV3_Success);
        for (uint32_t i = 0u; i + 1u < K; ++i) {
            WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, i, msg.ptr + static_cast<size_t>(i) * S, S) == WirehairV3_NeedMore);
        }
        rep.ptr[S - 1u] ^= 0x01u; // corrupt zero-padded tail byte of missing final block K-1
        WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, K, rep.ptr, S) == WirehairV3_CorruptPayload);
        WH3_REQUIRE(wirehair_v3_decoder_push_packet(dec, K + 1u, rep.ptr, S - 1u) == WirehairV3_CorruptPayload);
        uint32_t dummy_sl = 0u; void* dummy_p = nullptr;
        WH3_REQUIRE(wirehair_v3_decoder_reserve_slot(dec, &dummy_sl, &dummy_p, &cap) == WirehairV3_CorruptPayload);
        WH3_REQUIRE(wirehair_v3_decoder_commit_slot(dec, held_commit, K + 2u, S) == WirehairV3_CorruptPayload);
        WH3_REQUIRE(wirehair_v3_decoder_try_decode(dec) == WirehairV3_CorruptPayload);
        WH3_REQUIRE(wirehair_v3_decoder_abort_slot(dec, held_abort) == WirehairV3_Success);
    }
}

int main(int argc, char** argv) {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    int  only_section = 0;
    bool fast_mode    = (std::getenv("WH3_FAST") != nullptr);
    bool mc100k_only  = false;
    bool dump_golden  = false;
    const char* dump_json_path = nullptr;
    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], "--kernels-only") == 0) {
            only_section = 1;
        } else if (std::strcmp(argv[i], "--fast") == 0) {
            fast_mode = true;
        } else if (std::strcmp(argv[i], "--mc100k") == 0) {
            mc100k_only = true;
        } else if (std::strcmp(argv[i], "--dump-golden") == 0) {
            dump_golden = true;
        } else if (std::strcmp(argv[i], "--dump-vectors-json") == 0 && i + 1 < argc) {
            dump_json_path = argv[++i];
        } else if (std::strcmp(argv[i], "--section") == 0 && i + 1 < argc) {
            errno = 0;
            char* end = nullptr;
            const long v = std::strtol(argv[++i], &end, 10);
            if (errno != 0 || end == argv[i] || *end != '\0' || v < 1 || v > 17) {
                std::fprintf(stderr, "Invalid --section '%s' (expected 1..17)\n", argv[i]);
                return 2;
            }
            only_section = static_cast<int>(v);
        } else {
            std::fprintf(stderr, "Usage: %s [--kernels-only] [--section 1..17] [--fast] [--mc100k] [--dump-vectors-json <path>]\n", argv[0]);
            return 2;
        }
    }

    std::printf("=== Wirehair V3.0 Pure-Binary Pencil Verification Suite (Active ISA: %s) ===\n",
                wirehair_v3_active_isa_name(WirehairV3Isa_Auto));

    if (dump_golden) {
        test_frozen_wire_golden_vectors(true);
        return 0;
    }
    if (dump_json_path != nullptr) {
        dump_reference_vectors_json(dump_json_path);
        return 0;
    }
    if (mc100k_only) {
        test_mc_100k_exact_k0();
        return 0;
    }

    auto run_sec = [&](int s) -> bool { return only_section == 0 || only_section == s; };

    if (run_sec(1))  test_all_isa_kernels_differential();
    if (run_sec(2))  test_descriptor_and_edge_contracts();
    if (run_sec(3))  test_unpadded_sizes_and_high_ids();
    if (run_sec(4))  test_cross_isa_bit_exact_parity();
    if (run_sec(5))  test_full_k_range_and_ram_budget();
    if (run_sec(6))  test_exact_k_10000_trials(fast_mode);
    if (run_sec(7))  test_exact_size_canary_arenas();
    if (run_sec(8))  test_stack_budget_and_starved_exec();
    if (run_sec(9))  test_receive_fsm_and_async_ring();
    if (run_sec(10)) test_zero_copy_slot_backup_and_aliasing();
    if (run_sec(11)) test_tsan_concurrent_partial_final_block();
    if (run_sec(12)) test_encoder_plan_reuse();
    if (run_sec(13)) test_reusable_plan_direct_w_and_1t_mt_parity();
    if (run_sec(14)) test_mined_rare_failure_witnesses();
    if (run_sec(15)) test_wave6_wh3k002_and_projection_regressions(fast_mode);
    if (run_sec(16)) test_r4_strip_resident_schur(fast_mode);
    if (run_sec(17)) test_plan_direct_r4_and_front_shortening(fast_mode);

#ifndef WH3_TEST_SANITIZED
    const uint64_t ha_checks = g_hot_alloc_checks_run.load(std::memory_order_relaxed);
    if (ha_checks > 0ULL) {
        std::printf("=== WIREHAIR V3.0 VERIFICATION SUITE PASSED (hot_alloc == 0 across %llu 1T/MT roundtrips, bit-exact) ===\n",
                    static_cast<unsigned long long>(ha_checks));
    } else {
        std::printf("=== WIREHAIR V3.0 VERIFICATION SUITE PASSED (section %d, bit-exact) ===\n", only_section);
    }
#else
    std::printf("=== WIREHAIR V3.0 VERIFICATION SUITE PASSED (sanitized build, bit-exact) ===\n");
#endif
    return 0;
}
