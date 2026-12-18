#ifndef WH3_GO_BRIDGE_H
#define WH3_GO_BRIDGE_H

#include "wirehair/wirehair_v3.h"
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct Wh3GoPool Wh3GoPool;

void* wh3_go_aligned_alloc(size_t alignment, size_t size);
void  wh3_go_aligned_free(void* ptr);
void* wh3_go_malloc(size_t size);
int   wh3_go_arena_contains_range(const void* arena, size_t arena_bytes, uintptr_t lo, uintptr_t hi);

Wh3GoPool*     wh3_go_pool_create(uint32_t max_workers);
WirehairV3Exec wh3_go_pool_exec(Wh3GoPool* pool);
WirehairV3Exec wh3_go_probe_exec(uint32_t max_workers);
void           wh3_go_pool_destroy(Wh3GoPool* pool);

WirehairV3Result wh3_go_emit_repair_batch_flat(
    const WirehairV3Encoder* encoder,
    const uint32_t* repair_ids,
    void* flat_out,
    uint32_t count,
    uint32_t stride_bytes);

#ifdef __cplusplus
}
#endif

#endif /* WH3_GO_BRIDGE_H */
