# Wirehair Integration & Usage Guide

This guide covers caller-owned C99 arenas (`<wirehair/wirehair_v3.h>`), reusable encoder plans, strided batch repair emission, zero-copy socket receive (`reserve_slot` / `commit_slot`), and platform builds for `WIREHAIR_3.0` (`0` hot-path heap allocations). For Rust, Go, Python, and WebAssembly (`SIMD128`) packages, see **[bindings/](../bindings/)**.

---

## 1. C99 Quick Start — Caller-Owned Arenas

This standalone C99 example sizes `64`-byte-aligned encoder and decoder arenas up front, drops every other original packet of a `1 MB` message, emits repair packets on demand, and borrows the recovered message directly from the decoder arena:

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
  if ((r = wirehair_v3_descriptor_init(&d, WIREHAIR_V3_PROFILE_DEFAULT,
                                       len, 1408u, 1u)) != WirehairV3_Success ||
      (r = wirehair_v3_encoder_requirements(&d, NULL, &er)) != WirehairV3_Success ||
      (r = wirehair_v3_decoder_requirements(&d, NULL, &dr)) != WirehairV3_Success ||
      !(ea = align64((size_t)er.arena_bytes, &eraw)) ||
      !(da = align64((size_t)dr.arena_bytes, &draw)) ||
      (r = wirehair_v3_encoder_init(&d, msg, NULL, ea,
                                    (size_t)er.arena_bytes, &enc)) != WirehairV3_Success ||
      (r = wirehair_v3_decoder_init(&d, NULL, da,
                                    (size_t)dr.arena_bytes, &dec)) != WirehairV3_Success)
    goto done;

  for (id = 0u; id < UINT32_MAX; ++id) {
    if (id < er.block_count && (id & 1u) == 0u) continue; /* Drop every other original */
    r = wirehair_v3_encoder_emit_packet(enc, id, pkt, sizeof(pkt), &nb);
    if (r != WirehairV3_Success) goto done;
    if ((r = wirehair_v3_decoder_push_packet(dec, id, pkt, nb)) == WirehairV3_Success) break;
    if (r != WirehairV3_NeedMore) goto done;
  }
  if (r == WirehairV3_Success &&
      (r = wirehair_v3_decoder_message_view(dec, &out, &got)) == WirehairV3_Success &&
      got == len && memcmp(msg, out, (size_t)len) == 0) {
    printf("Recovered %llu bytes via %s\n",
           (unsigned long long)got, wirehair_v3_active_isa_name(WirehairV3Isa_Auto));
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

## 2. Reusable Encoder Plans & Batch Repair Emission

Both `wirehair_v3_encoder_init` and `wirehair_v3_encoder_init_with_plan` consume the source buffer before returning, so callers can release `msg` immediately after initialization (unless `WIREHAIR_V3_ENCODER_OPT_STRIP_RESIDENT` is set to borrow `msg` in place for large-`K` L3-wave bulk encoding). To amortize symbolic graph compilation across messages that share `(profile, block_count, seed)`, build one `WirehairV3EncoderPlan` (`wirehair::Plan`) and reuse it across any block size `S`.

Receivers sharing that `(profile, block_count, seed)` plan can also bind it via `WIREHAIR_V3_DECODER_WITH_PLAN(plan)` or `WIREHAIR_V3_DECODER_EXT_WITH_PLAN(plan)` (`decoder.init(desc, options, &plan)` in C++20) to accelerate `1`–`4` packet small-loss recovery from the plan's precomputed `4`-row `GF(2⁶⁴)` repair cache with `0` extra decoder arena bytes. Keep the plan arena alive while any encoder or decoder initialized from it remains active.

For high-rate senders (`sendmmsg`, GSO, or ring buffers), emit repair packets (`id >= K`) in batches:
- `wirehair_v3_encoder_emit_range` (`Encoder::emit_range`): Emits `count` consecutive repair IDs `[first_id, first_id + count)` where `first_id >= K` and the exclusive end `first_id + count` fits in `uint32_t`.
- `wirehair_v3_encoder_emit_repairs` (`Encoder::emit_repairs`): Emits an explicit `uint32_t` array of repair IDs (`>= K`) in caller order.

Pass `stride = 0` to pack `block_bytes` payloads back-to-back, or `stride >= block_bytes` to leave per-packet framing headers/trailers untouched between buffers:

```cpp
#include <wirehair/wirehair.hpp>

// Write 16 consecutive repair payloads into 1,440-byte buffers (32 B framing headroom).
wirehair::Result send_batch(const wirehair::Encoder& encoder, uint32_t first_id,
                            std::span<uint8_t> packet_ring) noexcept {
    return encoder.emit_range(first_id, 16, packet_ring, 1440);
}
```

---

## 3. Zero-Copy Socket Receive & Error Semantics

### Receive Sequence (`reserve_slot` / `commit_slot`)

1. **Reserve:** Call `wirehair_v3_decoder_reserve_slot` (`Decoder::reserve_slot`) to obtain a writable `block_bytes` buffer directly inside decoder storage for `recvfrom` / `recvmmsg`.
2. **Validate transport frame:** Verify your transport checksum (CRC-32C for accidental bit errors) or AEAD/MAC tag (for authenticated transport); call `abort_slot` if the datagram is discarded.
3. **Commit:** Call `commit_slot(dec, slot, packet_id, data_bytes)`. **Note:** If `data_bytes` does not match the expected length for `packet_id` (`block_bytes`, or `S_final` for `packet_id == K - 1`), `commit_slot` releases/settles `slot` and returns `WirehairV3_InvalidSize` — call `reserve_slot` again before staging the next datagram.
4. **Solve & read:** Once `unique_packets >= K`, call `try_decode` (or let `push_packet` trigger it automatically). Settle all outstanding slot reservations before calling `message_view` or aliasing `recover`.

### Caller-Owned Output Buffer (`external_output_buf`)

To reconstruct directly into caller memory without an arena output buffer, compute the padded capacity (`K * block_bytes`) via `wirehair_v3_external_output_bytes(message_bytes, block_bytes)`. Set `options.use_external_output = 1` when calling `wirehair_v3_decoder_requirements`, then pass both `options.external_output_buf` and `options.external_output_bytes` (`>= padded capacity`) to `wirehair_v3_decoder_init`.

### Key Decoder Return Codes

| Status Code | Meaning & Caller Action |
| :--- | :--- |
| `WirehairV3_Success` | Message recovered; settle any open reservations and read via `message_view` or `recover`. |
| `WirehairV3_NeedMore` | Additional independent packets needed (`0` staged buffers mutated); keep receiving. |
| `WirehairV3_InvalidSize` | Wrong `data_bytes` for `packet_id`; reservation is already settled — call `reserve_slot` again. |
| `WirehairV3_DuplicateConflict` | Duplicate `packet_id` or post-decode packet disagrees with staged/recovered data (decoded message stays intact; does not latch). |
| `WirehairV3_BadSeed` | Uncertified singular seed (including post-decode repair verification after an all-systematic shortcut on a singular custom seed). |
| `WirehairV3_CorruptPayload` | Inconsistent surplus equations detected during read-only prevalidation; **latches** until `decoder_init`. |

---

## 4. ABI, Runtime SIMD & Platform Targets

- **C99 (`<wirehair/wirehair_v3.h>`) & C++20 (`<wirehair/wirehair.hpp>`):** `26` exported C99 symbols under `WIREHAIR_3.0` (`64`-byte-aligned caller arenas, `NULL` options for defaults). The header-only C++20 wrapper (`-fno-exceptions -fno-rtti -fno-lto` clean) allocates its aligned arena once at `init()` and provides an RAII `ReservedSlot`.
- **Runtime `SIMD` & Thread Pools:** `WirehairV3Isa_Auto` selects among `10` isolated backends (`AVX-512+GFNI` down to `Scalar`; full primitive table in [Ch. 4 §4.5](math/04-unpadded-tail-and-parallel.md#45-per-tu-isa-kernel-isolation)), returning `WirehairV3_UnsupportedIsa` on unavailable explicit overrides. `options.exec` binds up to `63` synchronous workers (`< 12 KiB` worker stack frames, `< 2 KiB` dispatch frame).
- **Mobile, Embedded & WebAssembly:** Build for iOS/macOS via SwiftPM (`Package.swift`) or `scripts/build_ios_xcframework.sh`, Android (`16 KiB` ELF page alignment) via `scripts/build_android.sh`, Raspberry Pi (`armhf`/`aarch64`) via CMake, and WebAssembly (`SIMD128` + `Scalar` fallback) via `scripts/build_wasm.sh` and [`bindings/wasm/`](../bindings/wasm/).

### Low-memory bulk encoding

For large blocks (`K >= 4,096`, `S >= 16 KiB`), setting `WIREHAIR_V3_ENCODER_OPT_STRIP_RESIDENT` in `WirehairV3EncoderOptions::isa_override` solves `G`-strip L3 waves on demand directly from the caller-retained message buffer instead of storing the full intermediate table, reducing encoder workspace from ~1.2 GiB to ~3.9 MiB at `K = 16,384, S = 64 KiB` (`1T`) while emitting bit-identical wire packets.

### Leading-zero front-shortening for certified burst guarantees

Callers whose real block count `k` sits up to ~15% below a burst-certified mother block count `M` (`z = M - k`, `z / k <= 0.15`) can inherit `M`'s zero-overhead contiguous-burst, `2`-burst, `(r - 2) + 2` mixed-burst, and `3-of-8` repair-triple guarantees with zero wire-format or decoder changes (`seed = 0` on `WIREHAIR_V3_PROFILE_DEFAULT`):

| Certified Mother `M` | Zero-Overhead Burst Width `r` | Recommended Real `k` Window (`z / k <= 0.15`) | Notes |
| ---: | ---: | :--- | :--- |
| `512` | `r <= 64` | `446 .. 511` (`z = 1 .. 66`) | `64`-packet burst & `(62) + 2` mixed-burst recovery at `0` extra packets. |
| `2,049` | `r <= 118` | `1,782 .. 2,048` (`z = 1 .. 267`) | Includes `3-of-8` repair-triple certification; `k = 2,048 → M = 2,049` (`z = 1`, `+0.05%` block count) also steps from the `48`-row to the `32`-row `GF(2⁶⁴)` pencil, speeding up bulk `STRIP_RESIDENT` encoding and `80`-packet burst decoding. |
| `4,096` | `r <= 80` | `3,562 .. 4,095` (`z = 1 .. 534`) | `80`-packet burst & `(78) + 2` mixed-burst recovery at `0` extra packets. |

To front-shorten `k` real blocks (`real_bytes = (k - 1) * S + S_final`, `1 <= S_final <= S`) into mother `M`:
1. **Descriptor & encoder:** Initialize the descriptor with `message_bytes = z * S + real_bytes`, `block_bytes = S`, and `seed = 0` (`block_count == M`, `final_block_bytes == S_final`). Place `z * S` zero bytes ahead of the `real_bytes` payload when initializing the encoder, emit repair packets at IDs `M + r` (`r >= 0`), and transmit **only** the `k` real systematic packets (`0 .. k - 1` on the wire) plus repairs (never transmit the `z` virtual zeros).
2. **Decoder:** Initialize the decoder with the same `M`-block descriptor, push a single shared `S`-byte all-zero buffer for virtual packet IDs `0 .. z - 1` in natural order, push surviving real packets at shifted IDs `z + i` (`0 <= i < k`, with `S_final` bytes on packet `M - 1`) and received repairs at `M + r`, and read the recovered `real_bytes` slice starting at byte offset `z * S` of `message_view`.

