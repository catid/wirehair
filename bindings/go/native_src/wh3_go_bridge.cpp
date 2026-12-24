// Copyright (c) 2026 Christopher A. Taylor.  All rights reserved.
// BSD-3-Clause License.
//
// Thin -fno-exceptions -fno-rtti C/OS bridge for Wirehair V3 Go cgo bindings:
//   - 64-byte aligned non-zeroing arena allocator (off Go heap for strict cgocheck=2 compliance)
//   - Lock-protected synchronous POSIX pthread / Win32 worker pool implementing WirehairV3Exec

#include "wh3_go_bridge.h"

#include <atomic>
#include <cstdlib>
#include <cstring>
#include <new>

#if defined(_WIN32)
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#include <malloc.h>
#include <process.h>

struct Wh3GoPool {
    DWORD                 owner_pid;
    CRITICAL_SECTION      dispatch_mu;
    CRITICAL_SECTION      work_mu;
    CONDITION_VARIABLE    cv_work;
    CONDITION_VARIABLE    cv_done;
    HANDLE*               threads;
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

static unsigned __stdcall wh3_go_worker_main(void* arg) {
    auto* p = static_cast<Wh3GoPool*>(arg);
    uint64_t seen_epoch = 0u;
    for (;;) {
        EnterCriticalSection(&p->work_mu);
        while (!p->stop && p->epoch == seen_epoch) {
            SleepConditionVariableCS(&p->cv_work, &p->work_mu, INFINITE);
        }
        if (p->stop) {
            LeaveCriticalSection(&p->work_mu);
            break;
        }
        seen_epoch           = p->epoch;
        const uint32_t count = p->task_count;
        const auto     fn    = p->task_fn;
        void* const    ctx   = p->task_ctx;
        LeaveCriticalSection(&p->work_mu);

        for (;;) {
            const uint32_t idx = p->next_idx.fetch_add(1u, std::memory_order_relaxed);
            if (idx >= count) break;
            fn(ctx, idx);
        }

        EnterCriticalSection(&p->work_mu);
        ++p->done_workers;
        if (p->done_workers == p->bg_count) {
            WakeConditionVariable(&p->cv_done);
        }
        LeaveCriticalSection(&p->work_mu);
    }
    return 0u;
}

static void wh3_go_parallel_for(void* exec_ctx,
                                uint32_t task_count,
                                WirehairV3TaskFn task_fn,
                                void* task_ctx) {
    if (task_count == 0u || task_fn == nullptr) return;
    auto* p = static_cast<Wh3GoPool*>(exec_ctx);
    if (p == nullptr || p->bg_count == 0u || task_count <= 1u || GetCurrentProcessId() != p->owner_pid) {
        for (uint32_t i = 0u; i < task_count; ++i) task_fn(task_ctx, i);
        return;
    }

    EnterCriticalSection(&p->dispatch_mu);
    EnterCriticalSection(&p->work_mu);
    p->task_count   = task_count;
    p->task_fn      = task_fn;
    p->task_ctx     = task_ctx;
    p->done_workers = 0u;
    p->next_idx.store(0u, std::memory_order_relaxed);
    ++p->epoch;
    WakeAllConditionVariable(&p->cv_work);
    LeaveCriticalSection(&p->work_mu);

    for (;;) {
        const uint32_t idx = p->next_idx.fetch_add(1u, std::memory_order_relaxed);
        if (idx >= task_count) break;
        task_fn(task_ctx, idx);
    }

    EnterCriticalSection(&p->work_mu);
    while (p->done_workers < p->bg_count) {
        SleepConditionVariableCS(&p->cv_done, &p->work_mu, INFINITE);
    }
    p->task_fn  = nullptr;
    p->task_ctx = nullptr;
    LeaveCriticalSection(&p->work_mu);
    LeaveCriticalSection(&p->dispatch_mu);
}

#else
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
#endif

extern "C" {

void* wh3_go_aligned_alloc(size_t alignment, size_t size) {
    if (size == 0u) return nullptr;
    if (alignment < sizeof(void*)) alignment = sizeof(void*);
    if ((alignment & (alignment - 1u)) != 0u) return nullptr;
#if defined(_WIN32)
    return _aligned_malloc(size, alignment);
#else
    void* ptr = nullptr;
    if (posix_memalign(&ptr, alignment, size) != 0) {
        return nullptr;
    }
    return ptr;
#endif
}

void wh3_go_aligned_free(void* ptr) {
#if defined(_WIN32)
    _aligned_free(ptr);
#else
    std::free(ptr);
#endif
}

Wh3GoPool* wh3_go_pool_create(uint32_t max_workers) {
    if (max_workers < 2u || max_workers > WIREHAIR_V3_MAX_WORKERS) {
        return nullptr;
    }
    auto* p = static_cast<Wh3GoPool*>(std::calloc(1u, sizeof(Wh3GoPool)));
    if (p == nullptr) return nullptr;
    new (&p->next_idx) std::atomic<uint32_t>(0u);

    p->max_workers = max_workers;
    p->bg_count    = max_workers - 1u;

#if defined(_WIN32)
    p->owner_pid = GetCurrentProcessId();
    p->threads   = static_cast<HANDLE*>(std::calloc(p->bg_count, sizeof(HANDLE)));
    if (p->threads == nullptr) {
        std::free(p);
        return nullptr;
    }
    InitializeCriticalSection(&p->dispatch_mu);
    InitializeCriticalSection(&p->work_mu);
    InitializeConditionVariable(&p->cv_work);
    InitializeConditionVariable(&p->cv_done);

    uint32_t started = 0u;
    for (; started < p->bg_count; ++started) {
        uintptr_t h = _beginthreadex(nullptr, 0u, &wh3_go_worker_main, p, 0u, nullptr);
        if (h == 0u) break;
        p->threads[started] = reinterpret_cast<HANDLE>(h);
    }
    if (started != p->bg_count) {
        EnterCriticalSection(&p->work_mu);
        p->stop = true;
        WakeAllConditionVariable(&p->cv_work);
        LeaveCriticalSection(&p->work_mu);
        for (uint32_t i = 0u; i < started; ++i) {
            WaitForSingleObject(p->threads[i], INFINITE);
            CloseHandle(p->threads[i]);
        }
        DeleteCriticalSection(&p->work_mu);
        DeleteCriticalSection(&p->dispatch_mu);
        std::free(p->threads);
        std::free(p);
        return nullptr;
    }
    return p;
#else
    p->owner_pid = getpid();
    p->threads   = static_cast<pthread_t*>(std::calloc(p->bg_count, sizeof(pthread_t)));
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
#endif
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
    return ex;
}

void wh3_go_pool_destroy(Wh3GoPool* pool) {
    if (pool == nullptr) return;
#if defined(_WIN32)
    if (GetCurrentProcessId() == pool->owner_pid) {
        EnterCriticalSection(&pool->work_mu);
        pool->stop = true;
        WakeAllConditionVariable(&pool->cv_work);
        LeaveCriticalSection(&pool->work_mu);
        for (uint32_t i = 0u; i < pool->bg_count; ++i) {
            WaitForSingleObject(pool->threads[i], INFINITE);
            CloseHandle(pool->threads[i]);
        }
        DeleteCriticalSection(&pool->work_mu);
        DeleteCriticalSection(&pool->dispatch_mu);
    }
    std::free(pool->threads);
    std::free(pool);
#else
    if (getpid() == pool->owner_pid) {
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
    }
    std::free(pool->threads);
    std::free(pool);
#endif
}

}  // extern "C"
