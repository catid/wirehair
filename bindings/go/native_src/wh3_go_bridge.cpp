// Copyright (c) 2026 Christopher A. Taylor.  All rights reserved.
// BSD-3-Clause License.
//
// Thin -fno-exceptions -fno-rtti C/POSIX bridge for Wirehair V3 Go cgo bindings:
//   - 64-byte aligned arena allocator (keeps arenas off Go heap for strict cgocheck=2 compliance)
//   - Lock-protected synchronous POSIX pthread pool implementing WirehairV3Exec
//   - Flat-buffer batch repair trampoline (avoids Go-pointer-in-Go-memory cgo violations)

#include "wh3_go_bridge.h"

#include <atomic>
#include <cstdlib>
#include <cstring>
#include <new>
#include <pthread.h>
#include <unistd.h>

struct Wh3GoPool {
    pid_t                 owner_pid;
    pthread_mutex_t       dispatch_mu;
    pthread_mutex_t       work_mu;
    pthread_cond_t        cv_work;
    pthread_cond_t        cv_done;
    pthread_t*            threads;
    uint32_t              bg_count;
    uint32_t              max_workers;
    uint64_t              epoch;
    uint32_t              task_count;
    WirehairV3TaskFn      task_fn;
    void*                 task_ctx;
    std::atomic<uint32_t> next_idx;
    uint32_t              done_workers;
    bool                  stop;
};

static void* wh3_go_worker_main(void* arg) {
    auto* p = static_cast<Wh3GoPool*>(arg);
    uint64_t seen_epoch = 0u;
    for (;;) {
        pthread_mutex_lock(&p->work_mu);
        while (!p->stop && p->epoch == seen_epoch) {
            pthread_cond_wait(&p->cv_work, &p->work_mu);
        }
        if (p->stop) {
            pthread_mutex_unlock(&p->work_mu);
            break;
        }
        seen_epoch            = p->epoch;
        const uint32_t count  = p->task_count;
        const auto     fn     = p->task_fn;
        void* const    ctx    = p->task_ctx;
        pthread_mutex_unlock(&p->work_mu);

        for (;;) {
            const uint32_t idx = p->next_idx.fetch_add(1u, std::memory_order_relaxed);
            if (idx >= count) break;
            fn(ctx, idx);
        }

        pthread_mutex_lock(&p->work_mu);
        ++p->done_workers;
        if (p->done_workers == p->bg_count) {
            pthread_cond_signal(&p->cv_done);
        }
        pthread_mutex_unlock(&p->work_mu);
    }
    return nullptr;
}

static void wh3_go_parallel_for(void* exec_ctx,
                                uint32_t task_count,
                                WirehairV3TaskFn task_fn,
                                void* task_ctx) {
    if (task_count == 0u || task_fn == nullptr) return;
    auto* p = static_cast<Wh3GoPool*>(exec_ctx);
    if (p == nullptr || p->bg_count == 0u || task_count <= 1u || getpid() != p->owner_pid) {
        for (uint32_t i = 0u; i < task_count; ++i) task_fn(task_ctx, i);
        return;
    }

    pthread_mutex_lock(&p->dispatch_mu);
    pthread_mutex_lock(&p->work_mu);
    p->task_count   = task_count;
    p->task_fn      = task_fn;
    p->task_ctx     = task_ctx;
    p->done_workers = 0u;
    p->next_idx.store(0u, std::memory_order_relaxed);
    ++p->epoch;
    pthread_cond_broadcast(&p->cv_work);
    pthread_mutex_unlock(&p->work_mu);

    for (;;) {
        const uint32_t idx = p->next_idx.fetch_add(1u, std::memory_order_relaxed);
        if (idx >= task_count) break;
        task_fn(task_ctx, idx);
    }

    pthread_mutex_lock(&p->work_mu);
    while (p->done_workers < p->bg_count) {
        pthread_cond_wait(&p->cv_done, &p->work_mu);
    }
    p->task_fn  = nullptr;
    p->task_ctx = nullptr;
    pthread_mutex_unlock(&p->work_mu);
    pthread_mutex_unlock(&p->dispatch_mu);
}

extern "C" {

void* wh3_go_aligned_alloc(size_t alignment, size_t size) {
    if (size == 0u) return nullptr;
    if (alignment < sizeof(void*)) alignment = sizeof(void*);
    void* ptr = nullptr;
    if (posix_memalign(&ptr, alignment, size) != 0) {
        return nullptr;
    }
    std::memset(ptr, 0, size);
    return ptr;
}

void wh3_go_aligned_free(void* ptr) {
    std::free(ptr);
}

void* wh3_go_malloc(size_t size) {
    if (size == 0u) return nullptr;
    return std::malloc(size);
}

int wh3_go_arena_contains_range(const void* arena, size_t arena_bytes, uintptr_t lo, uintptr_t hi) {
    if (arena == nullptr || lo >= hi) return 0;
    const auto* base = static_cast<const uint8_t*>(arena);
    const size_t step = alignof(uintptr_t);
    for (size_t off = 0u; off + sizeof(uintptr_t) <= arena_bytes; off += step) {
        uintptr_t v = 0u;
        std::memcpy(&v, base + off, sizeof(uintptr_t));
        if (v >= lo && v < hi) return 1;
    }
    return 0;
}

Wh3GoPool* wh3_go_pool_create(uint32_t max_workers) {
    if (max_workers < 2u || max_workers > WIREHAIR_V3_MAX_WORKERS) {
        return nullptr;
    }
    auto* p = static_cast<Wh3GoPool*>(std::calloc(1u, sizeof(Wh3GoPool)));
    if (p == nullptr) return nullptr;
    new (&p->next_idx) std::atomic<uint32_t>(0u);

    p->owner_pid   = getpid();
    p->max_workers = max_workers;
    p->bg_count    = max_workers - 1u;
    p->threads     = static_cast<pthread_t*>(std::calloc(p->bg_count, sizeof(pthread_t)));
    if (p->threads == nullptr) {
        std::free(p);
        return nullptr;
    }

    if (pthread_mutex_init(&p->dispatch_mu, nullptr) != 0) {
        std::free(p->threads);
        std::free(p);
        return nullptr;
    }
    if (pthread_mutex_init(&p->work_mu, nullptr) != 0) {
        pthread_mutex_destroy(&p->dispatch_mu);
        std::free(p->threads);
        std::free(p);
        return nullptr;
    }
    if (pthread_cond_init(&p->cv_work, nullptr) != 0) {
        pthread_mutex_destroy(&p->work_mu);
        pthread_mutex_destroy(&p->dispatch_mu);
        std::free(p->threads);
        std::free(p);
        return nullptr;
    }
    if (pthread_cond_init(&p->cv_done, nullptr) != 0) {
        pthread_cond_destroy(&p->cv_work);
        pthread_mutex_destroy(&p->work_mu);
        pthread_mutex_destroy(&p->dispatch_mu);
        std::free(p->threads);
        std::free(p);
        return nullptr;
    }

    uint32_t started = 0u;
    for (; started < p->bg_count; ++started) {
        if (pthread_create(&p->threads[started], nullptr, &wh3_go_worker_main, p) != 0) {
            break;
        }
    }
    if (started != p->bg_count) {
        pthread_mutex_lock(&p->work_mu);
        p->stop = true;
        pthread_cond_broadcast(&p->cv_work);
        pthread_mutex_unlock(&p->work_mu);
        for (uint32_t i = 0u; i < started; ++i) {
            pthread_join(p->threads[i], nullptr);
        }
        pthread_cond_destroy(&p->cv_done);
        pthread_cond_destroy(&p->cv_work);
        pthread_mutex_destroy(&p->work_mu);
        pthread_mutex_destroy(&p->dispatch_mu);
        std::free(p->threads);
        std::free(p);
        return nullptr;
    }

    return p;
}

WirehairV3Exec wh3_go_pool_exec(Wh3GoPool* pool) {
    WirehairV3Exec ex{};
    if (pool == nullptr) {
        ex.max_workers = 1u;
        return ex;
    }
    ex.parallel_for = &wh3_go_parallel_for;
    ex.exec_ctx     = pool;
    ex.max_workers  = pool->max_workers;
    ex.reserved     = 0u;
    return ex;
}

WirehairV3Exec wh3_go_probe_exec(uint32_t max_workers) {
    WirehairV3Exec ex{};
    if (max_workers <= 1u) {
        ex.max_workers = 1u;
        return ex;
    }
    ex.parallel_for = &wh3_go_parallel_for;
    ex.exec_ctx     = nullptr;
    ex.max_workers  = max_workers;
    ex.reserved     = 0u;
    return ex;
}

void wh3_go_pool_destroy(Wh3GoPool* pool) {
    if (pool == nullptr) return;
    if (getpid() != pool->owner_pid) {
        std::free(pool->threads);
        std::free(pool);
        return;
    }
    pthread_mutex_lock(&pool->work_mu);
    pool->stop = true;
    pthread_cond_broadcast(&pool->cv_work);
    pthread_mutex_unlock(&pool->work_mu);

    for (uint32_t i = 0u; i < pool->bg_count; ++i) {
        pthread_join(pool->threads[i], nullptr);
    }
    pthread_cond_destroy(&pool->cv_done);
    pthread_cond_destroy(&pool->cv_work);
    pthread_mutex_destroy(&pool->work_mu);
    pthread_mutex_destroy(&pool->dispatch_mu);
    std::free(pool->threads);
    std::free(pool);
}

WirehairV3Result wh3_go_emit_repair_batch_flat(
    const WirehairV3Encoder* encoder,
    const uint32_t* repair_ids,
    void* flat_out,
    uint32_t count,
    uint32_t stride_bytes)
{
    if (count == 0u) return WirehairV3_Success;
    if (encoder == nullptr || repair_ids == nullptr || flat_out == nullptr) {
        return WirehairV3_InvalidInput;
    }
    void* stack_ptrs[64];
    void** ptrs = stack_ptrs;
    if (count > 64u) {
        ptrs = static_cast<void**>(std::malloc(static_cast<size_t>(count) * sizeof(void*)));
        if (ptrs == nullptr) return WirehairV3_InvalidSize;
    }
    auto* base = static_cast<uint8_t*>(flat_out);
    for (uint32_t i = 0u; i < count; ++i) {
        ptrs[i] = base + static_cast<size_t>(i) * static_cast<size_t>(stride_bytes);
    }
    const WirehairV3Result rc = wirehair_v3_encoder_emit_repair_batch(
        encoder, repair_ids, ptrs, count, stride_bytes);
    if (ptrs != stack_ptrs) {
        std::free(ptrs);
    }
    return rc;
}

}  // extern "C"
