# Wirehair Integration & Usage Guide

This guide covers caller-owned zero-allocation C99 workspaces (`<wirehair/wirehair_v3.h>`), reusable encoder plans, batch repair emission, zero-copy socket receive (`reserve_slot` / `commit_slot`), multi-threading, and `SIMD` dispatch for `WIREHAIR_3.0`.

For Rust, Go, Python, and freestanding WebAssembly (`SIMD128`) packages, see **[bindings/](../bindings/)**.

---

## 1. API & Platform Overview

- **C99 (`<wirehair/wirehair_v3.h>`):** Exposes `26` functions under the `WIREHAIR_3.0` symbol version. Zero-initialize option structs or pass `NULL` for defaults. Both encoder and decoder operate strictly inside caller-owned, `64`-byte-aligned arenas with zero hot-path heap allocations.
- **C++20 (`<wirehair/wirehair.hpp>`):** Header-only wrapper (`-fno-exceptions -fno-rtti -fno-lto` clean) managing aligned arenas, accepting `std::span`, returning status codes without exceptions, and providing an RAII `ReservedSlot` that automatically aborts uncommitted packet slots.
- **Runtime `SIMD` Dispatch:** Automatically selects the fastest supported backend among `AVX-512+GFNI`, `AVX-512`, `AVX2+GFNI`, `AVX2`, `SSSE3`, ARM64 `NEON_SHA3` (`PMULL` + `EOR3`), `NEON_PMULL`, baseline `ARMv8.0-A` `NEON`, WebAssembly `WASM_SIMD128`, and portable `Scalar`. Passing an explicit ISA override unsupported by the build or host CPU returns `WirehairV3_UnsupportedIsa`.
- **Edge ARM64 & WebAssembly Targets:** Integrate on iOS/macOS via SwiftPM (`Package.swift`) or `scripts/build_ios_xcframework.sh`, on Android (`16 KiB` ELF page alignment) via `scripts/build_android.sh`, on Raspberry Pi (`armhf` and `aarch64`) via CMake, or in browsers/Node via `scripts/build_wasm.sh` and [`bindings/wasm/`](../bindings/wasm/) (zero-import freestanding `SIMD128` + `Scalar` fallback, `ESM`/TypeScript).
- **Parallel Execution:** Bind a synchronous worker-pool callback (`options.exec`) at initialization for up to `63` workers. Release builds bound individual worker frames below `12 KiB` (`12,288 B`) and the caller's decoder strip-dispatch frame below `2 KiB` (`2,048 B`).

---

## 2. C99 Quick Start — Caller-Owned Zero-Allocation Arenas

This standalone C99 example sizes `64`-byte-aligned encoder and decoder arenas up front, drops every other original packet of a `1 MB` message, emits repair packets on demand, and reads the recovered message directly from the decoder arena:

```c
#include <wirehair/wirehair_v3.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void* align64(size_t n, void** raw) {
  *raw = malloc(n + 64u);
  return *raw ? (void*)(((uintptr_t)*raw + 63u) & ~(uintptr_t)63u) : NULL;
}

int main(void) {
  const uint64_t len = 1000000u; /* 711 packets (last = 320 B, unpadded) */
  uint8_t *msg = (uint8_t*)malloc((size_t)len), pkt[1408];
  const void* out = NULL;
  void *eraw = NULL, *draw = NULL, *ea = NULL, *da = NULL;
  WirehairV3Descriptor d;
  WirehairV3Requirements er, dr;
  WirehairV3Encoder* enc = NULL;
  WirehairV3Decoder* dec = NULL;
  WirehairV3Result r = WirehairV3_Success;
  uint32_t nb = 0u, id = 0u;
  uint64_t got = 0u;
  int rc = 1;

  if (!msg) goto done;
  for (size_t i = 0; i < (size_t)len; ++i) msg[i] = (uint8_t)(i * 131u + 17u);
  if ((r = wirehair_v3_descriptor_init(&d, WIREHAIR_V3_PROFILE_DEFAULT, len, 1408u, 1u)) != WirehairV3_Success ||
      (r = wirehair_v3_encoder_requirements(&d, NULL, &er)) != WirehairV3_Success ||
      (r = wirehair_v3_decoder_requirements(&d, NULL, &dr)) != WirehairV3_Success ||
      !(ea = align64((size_t)er.arena_bytes, &eraw)) || !(da = align64((size_t)dr.arena_bytes, &draw)) ||
      (r = wirehair_v3_encoder_init(&d, msg, NULL, ea, (size_t)er.arena_bytes, &enc)) != WirehairV3_Success ||
      (r = wirehair_v3_decoder_init(&d, NULL, da, (size_t)dr.arena_bytes, &dec)) != WirehairV3_Success) goto done;

  for (id = 0u; id < UINT32_MAX; ++id) {
    if (id < er.block_count && (id & 1u) == 0u) continue; /* Drop every other original packet */
    if ((r = wirehair_v3_encoder_emit_packet(enc, id, pkt, sizeof(pkt), &nb)) != WirehairV3_Success) goto done;
    if ((r = wirehair_v3_decoder_push_packet(dec, id, pkt, nb)) == WirehairV3_Success) break;
    if (r != WirehairV3_NeedMore) goto done;
  }
  if (r == WirehairV3_Success && (r = wirehair_v3_decoder_message_view(dec, &out, &got)) == WirehairV3_Success &&
      got == len && memcmp(msg, out, (size_t)len) == 0) {
    printf("Recovered %llu bytes via %s\n", (unsigned long long)got, wirehair_v3_active_isa_name(WirehairV3Isa_Auto));
    rc = 0;
  }
done:
  if (rc != 0) {
    if (r != WirehairV3_Success) fprintf(stderr, "%s\n", wirehair_v3_result_string(r));
    else fputs(!msg || !ea || !da ? "Allocation failed\n" : "Recovery mismatch\n", stderr);
  }
  free(eraw); free(draw); free(msg);
  return rc;
}
```

---

## 3. Reusable Encoder Plans & Batch Repair Emission

Both `wirehair_v3_encoder_init` and `wirehair_v3_encoder_init_with_plan` consume the source message before returning (so the caller does not need to keep `msg` alive during `emit_*`). When encoding many messages that share the same `(profile, block_count, seed)`, compile a `WirehairV3EncoderPlan` (`wirehair::Plan`) once and pass it to each encoder to amortize graph factorization across sessions (keep the plan alive while any encoder using it remains active).

For high-rate senders (`sendmmsg`, GSO, or ring buffers), emit repair packets (`id >= K`) in batches:
- `wirehair_v3_encoder_emit_range` (`Encoder::emit_range`): Emits `count` consecutive repair IDs starting at `first_id`.
- `wirehair_v3_encoder_emit_repairs` (`Encoder::emit_repairs`): Emits an arbitrary array of repair IDs in transmission order.

Pass `stride = 0` to pack `block_bytes` payloads back-to-back, or pass `stride >= block_bytes` to leave per-packet header/trailer framing space untouched between slots (reserving `count * effective_stride` bytes):

```cpp
#include <wirehair/wirehair.hpp>

// Write 16 consecutive repair payloads into 1,440-byte packet buffers (leaving 32 B for framing).
wirehair::Result send_batch(const wirehair::Encoder& encoder, uint32_t first_id,
                            std::span<uint8_t> packet_ring) noexcept {
    return encoder.emit_range(first_id, 16, packet_ring, 1440);
}
```

---

## 4. Zero-Copy Socket Receive & Error Semantics

- **Direct-to-Arena Socket Reads (`reserve_slot` / `commit_slot`):** Call `wirehair_v3_decoder_reserve_slot` (`Decoder::reserve_slot`) to obtain a writable packet buffer directly inside decoder storage for `recvfrom` / `recvmmsg`. On valid packet arrival, call `commit_slot` with its `id` and payload length (or `abort_slot` if the datagram fails transport authentication), then call `try_decode` once a batch is staged. Settle all outstanding slot reservations before calling `message_view`.
- **Caller-Owned Output Buffer (`use_external_output`):** To reconstruct directly into your own destination buffer without an arena output copy, size the buffer via `wirehair_v3_external_output_bytes`, set `options.use_external_output = 1` when querying `wirehair_v3_decoder_requirements`, and pass the buffer at `wirehair_v3_decoder_init`.
- **Transport Integrity & Status Codes:** Always authenticate packet integrity at the transport layer (CRC-32C / AEAD). `WirehairV3_NeedMore` requests additional independent packets; inconsistent surplus equations latch `WirehairV3_CorruptPayload` until decoder reinitialization; a conflicting duplicate packet ID or post-decode packet mismatch returns `WirehairV3_DuplicateConflict` while leaving already-recovered output data intact.
