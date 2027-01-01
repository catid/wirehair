# How to send and recover a message with Wirehair

Start with [four packets in C++](../README.md#quick-start) or the [complete C99 example](#how-do-i-use-my-own-memory-in-c) below. Both examples run the sender and receiver in one process. On a real link, the peers share a descriptor and exchange packet IDs and payloads.

[Framing](#what-goes-on-the-wire) · [Batches](#how-do-i-send-a-batch) · [Receiving](#how-do-i-receive-directly-into-the-decoder) · [Results](#what-should-i-do-with-each-result) · [Plans](#when-can-i-reuse-a-plan) · [Builds](#how-do-i-build-for-my-platform)

## What goes on the wire?

Suppose you have a 1,000,000-byte file and room for 1,408 payload bytes per packet after your headers. Set `message_bytes = 1000000`, `block_bytes = 1408` and `seed = 0`. That gives `K = ceil(1000000 / 1408) = 711` originals.

| Packet ID | Payload | Length |
| ---: | --- | ---: |
| 0–709 | The first 710 file blocks | 1,408 bytes each |
| 710 | The last file block | **320 bytes** |
| 711–4,294,967,295 | Repairs | 1,408 bytes each |

Send the exact length returned by `wirehair_v3_encoder_emit_packet`. Padding ID 710 to 1,408 bytes on the wire gives `WirehairV3_InvalidSize` at the receiver. Leave room for a full repair even when the last original is short.

**Your protocol supplies the framing.** Associate the descriptor with an object identifier. Carry that identifier, a 32-bit packet ID and the exact payload in each frame.

Agree on ID byte order and verify frame integrity, including the descriptor and IDs, before accepting data. The codec adds no checksum or authentication tag.

Two files of the same size can have identical descriptors. Mixing their packets can silently give the wrong message. A seed selects equations and cannot identify or authenticate a file.

<details>
<summary>How do I serialize the 32-byte descriptor?</summary>

Call `wirehair_v3_descriptor_init` with `WIREHAIR_V3_PROFILE_DEFAULT` or the shorthand 0. Write the descriptor with `wirehair_v3_descriptor_serialize`. Read it with `wirehair_v3_descriptor_validate`, passing exactly `WIREHAIR_V3_DESCRIPTOR_BYTES` and a separate output struct, or `NULL` for validation only.

| Byte offsets | Contents |
| --- | --- |
| 0–3 | ASCII `WHV3` |
| 4–7 | `encoding_version`, currently 1 |
| 8–15 | `profile_id`, `0x574856334B303032` |
| 16–23 | `message_bytes` |
| 24–27 | `block_bytes` |
| 28–31 | `seed` |

All integer fields are little-endian. Use the serializer even on a host with matching byte order. On the wire the profile must be the actual ID. For the million-byte file above, the 32 bytes are

```text
57 48 56 33 01 00 00 00 32 30 30 4b 33 56 48 57
40 42 0f 00 00 00 00 00 80 05 00 00 00 00 00 00
```

The nominal block size `S` is 7 bytes through 64 MiB. The block count `K = ceil(message_bytes / S)` must be 2 through 262,144. Both the message and `K × S` must fit `size_t`.

A valid descriptor can still exceed your memory budget. Check requirements before allocating.

</details>

## How do I use my own memory in C?

The [C99 header](../include/wirehair/wirehair_v3.h) exposes 26 functions under the [`WIREHAIR_3.0` ABI](../abi/wirehair.map). Query requirements with the same descriptor and options you'll use at initialization. Give each handle its own 64-byte-aligned arena and free the original allocation after the handle's last use.

Save this as `example.c`. It skips every even original, sends new repair IDs until recovery and compares the entire file. The loop allows the default 16 extra packets beyond the 356 missing originals.

```c
#include <wirehair/wirehair_v3.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void *arena(uint64_t n, void **allocation) {
    const size_t mask = WIREHAIR_V3_ARENA_ALIGNMENT - 1u;
    if (n > SIZE_MAX - mask) return NULL;
    *allocation = malloc((size_t)n + mask);
    if (!*allocation) return NULL;
    return (void *)(((uintptr_t)*allocation + mask) & ~(uintptr_t)mask);
}

int main(void) {
    const size_t length = 1000000;
    uint8_t *source = malloc(length);
    uint8_t packet[1408];
    void *raw_enc = NULL, *raw_dec = NULL;
    const void *view = NULL;
    uint64_t recovered = 0;
    WirehairV3Descriptor desc;
    WirehairV3Requirements er, dr;
    WirehairV3Encoder *enc = NULL;
    WirehairV3Decoder *dec = NULL;
    int status = 1;

    if (!source) return 1;
    for (size_t i = 0; i < length; ++i) source[i] = (uint8_t)(131u * i + 17u);
    if (wirehair_v3_descriptor_init(&desc, WIREHAIR_V3_PROFILE_DEFAULT,
                                    length, sizeof packet, 0) != WirehairV3_Success ||
        wirehair_v3_encoder_requirements(&desc, NULL, &er) != WirehairV3_Success ||
        wirehair_v3_decoder_requirements(&desc, NULL, &dr) != WirehairV3_Success)
        goto done;

    void *ea = arena(er.arena_bytes, &raw_enc);
    void *da = arena(dr.arena_bytes, &raw_dec);
    if (!ea || !da) goto done;
    if (wirehair_v3_encoder_init(&desc, source, NULL, ea, (size_t)er.arena_bytes,
                                 &enc) != WirehairV3_Success ||
        wirehair_v3_decoder_init(&desc, NULL, da, (size_t)dr.arena_bytes,
                                 &dec) != WirehairV3_Success)
        goto done;

    const uint32_t k = er.block_count;
    const uint32_t missing = (k + 1u) / 2u;
    for (uint32_t id = 0; id < k + missing + 16u; ++id) {
        if (id < k && id % 2u == 0) continue;
        uint32_t n = 0;
        if (wirehair_v3_encoder_emit_packet(enc, id, packet, sizeof packet, &n)
            != WirehairV3_Success) goto done;
        WirehairV3Result r = wirehair_v3_decoder_push_packet(dec, id, packet, n);
        if (r == WirehairV3_NeedMore) continue;
        if (r != WirehairV3_Success) goto done;
        if (wirehair_v3_decoder_message_view(dec, &view, &recovered)
            != WirehairV3_Success) goto done;
        if (recovered != length || memcmp(view, source, length) != 0) goto done;
        printf("Recovered %zu bytes from %u source blocks\n", length, k);
        status = 0;
        break;
    }
done:
    free(raw_dec);
    free(raw_enc);
    free(source);
    return status;
}
```

With the [default build](../README.md#quick-start) on Linux or macOS, compile the example as C and link with the C++ driver.

```sh
cc -std=c99 -Iinclude -c example.c -o example.o
c++ example.o build/libwirehair.a -pthread -o example
./example
```

The program prints `Recovered 1000000 bytes from 711 source blocks`. It keeps the source for comparison. With default options, the encoder has consumed the source by the time initialization returns.

## How do I send a batch?

Use `emit_packet` for any ID and `emit_repair` for a single repair. The batch functions accept only repairs. In C, prefix these names with `wirehair_v3_encoder_`.

| Call | IDs | Destination |
| --- | --- | --- |
| `emit_range` | `count` consecutive IDs starting at `first ≥ K` | One payload per stride |
| `emit_repairs` | Explicit array, all IDs ≥ `K` | Same order as the array |

A zero stride packs the payloads together. For a nonzero stride, choose at least `S` and provide `count × stride` bytes from the address passed to the call. The codec leaves the gap after each payload untouched.

For example, this C++ helper writes 16 repairs for a 1,408-byte encoder, leaving 32 bytes after each payload. The buffer needs at least 23,040 bytes.

```cpp
#include <wirehair/wirehair.hpp>

wirehair::Result send_batch(const wirehair::Encoder& enc, uint32_t first,
                            wirehair::Bytes ring) noexcept {
    return enc.emit_range(first, 16, ring, 1440);
}
```

The **exclusive** end `first + count` must fit in `uint32_t`. Use a single emit or an explicit ID array for `UINT32_MAX`.

For zero count, data pointers may be null. Range and stride validation still apply.

Keep output, ID arrays, byte counts, plan and arena storage separate. Default encoders support concurrent emits into disjoint destinations. [Borrowed input](#how-can-i-reduce-encoder-memory) changes that rule.

## How do I receive directly into the decoder?

If you already have a payload, `wirehair_v3_decoder_push_packet` copies it and tries to solve automatically once an accepted new ID brings the count to at least `K`. It checks duplicate contents. An identical duplicate adds no equation.

To avoid that input copy, use the following calls with the `wirehair_v3_decoder_` prefix.

1. **Reserve** with `reserve_slot`. It returns a reservation number, writable address and capacity `S`. The reservation number and packet ID are independent.
2. **Receive** the payload only. Keep your header separately. Discard a truncated or invalid frame with `abort_slot`.
3. **Commit** with `commit_slot(dec, reservation, id, received_bytes)` and drop all references to the writable buffer. A wrong length settles the reservation and returns `InvalidSize`. Reserve again to retry.
4. **Solve** with `try_decode` when a batch is ready, even before `K` packets. A commit can finish immediately when all originals are present. Otherwise `NeedMore` from a commit can simply mean that the solve is still pending.

Serialize access to a decoder. Finish writes to reserved memory before a solve or recovery call.

In C++, `wirehair::ReservedSlot` aborts an unused reservation on destruction. Its `payload()` span expires at commit or abort.

<details>
<summary>How do I batch four receives in C++?</summary>

In the [quick start](../README.md#quick-start), replace the declaration of `packet` and the receive loop with this call. Keep the final `message_view` check.

```cpp
if (receive_four(sender, receiver) != WirehairV3_Success) return 1;
```

Define this helper above `main`. Here the sender writes directly to the reserved address. On a network, read the frame into that address and verify it before committing.

```cpp
#include <wirehair/wirehair.hpp>
#include <initializer_list>

wirehair::Result receive_four(const wirehair::Encoder& sender,
                              wirehair::Decoder& receiver) noexcept {
    for (uint32_t id : {0u, 3u, 4u, 5u}) {
        wirehair::ReservedSlot buf;
        auto result = receiver.reserve_slot(buf);
        if (result != WirehairV3_Success) return result;
        uint32_t bytes = 0;
        result = sender.emit_packet(id, buf.payload(), &bytes);
        if (result != WirehairV3_Success) return result;
        result = buf.commit(id, bytes);
        if (result != WirehairV3_NeedMore) return result;
    }
    return receiver.try_decode();
}
```

All four commits return `NeedMore` for these IDs. The single `try_decode` returns `Success`. If receiving fails before commit, `buf` goes out of scope and releases the reservation.

</details>

### How much storage is available?

The decoder can stage `K + E` packets, including reservations. `max_extra_repairs = 0` chooses `E = 16`, and explicit values range from 1 through 1,024. The extra count is room **beyond K**, so you can replace hundreds of lost originals even with `E = 16`.

On `PoolFull`, commit verified packets in outstanding reservations, abort unused reservations and call `try_decode`. If you still need another packet and have no free slots, increase `max_extra_repairs`, query the new arena size and initialize a new decoder with the same descriptor. Replay the verified packets with their original IDs.

A repair can occupy a missing original's space. If its original arrives later, the decoder may need to move data. Direct receive and a borrowed output view avoid application copies while allowing these internal moves.

### Can I give the decoder my output buffer?

Ask `wirehair_v3_external_output_bytes(message_bytes, block_bytes)` for the required capacity. Zero means invalid or unaddressable geometry. The file above needs `711 × 1,408 = 1,001,088` bytes, even though the final view is exactly 1,000,000 bytes.

Set `use_external_output = 1` for `decoder_requirements` with pointer and byte count initially zero. For `decoder_init`, supply `external_output_buf` and `external_output_bytes` as well. A non-null pointer also selects external storage.

Keep that buffer writable, separate from the arena and plan, and alive for the whole decoder lifetime.

**A successful solve can still leave `message_view` unavailable.** A pending reservation in a source slot (slot index below `K`) makes `message_view` and in-place recovery into the external output return `WirehairV3_NotReady`. Commit or abort those reservations before borrowing the view. To read the message sooner, call `recover` with a separate, non-overlapping destination. The decoder copies reserved blocks from its backups.

| After a successful decode | Lifetime and size |
| --- | --- |
| `message_view` | Borrow exactly `message_bytes` until decoder or output storage is reused or freed |
| `recover` | Copy the message into independent storage |
| `recover_block` | Copy one original, using `final_block_bytes` for the last ID |

## What should I do with each result?

These are `WirehairV3Result` names with the `WirehairV3_` prefix omitted. [`wirehair_v3_result_string`](../include/wirehair/wirehair_v3.h) supplies a diagnostic string.

| Result | What to do |
| --- | --- |
| `Success` | Push, commit or solve completed decoding. Settle source-slot reservations before borrowing `message_view` or copy with `recover` into separate storage. For other calls the requested operation succeeded. |
| `NeedMore` | After a commit, try decoding. After a solve, keep staged data and receive another ID. |
| `NotReady` | Wait for a successful solve or settle reservations blocking a view. |
| `PoolFull` | Settle reservations and try decoding. If still full and short of rank, [increase capacity and replay verified packets](#how-much-storage-is-available). |
| `InvalidSize` | Check descriptor geometry, lengths, stride and counts. A commit with the wrong length consumes its reservation. |
| `InvalidInput` | Check handles, pointer overlap, packet IDs and option values. |
| `UnsupportedVersion` or `UnsupportedProfile` | Check the serialized descriptor against the sender's settings. |
| `BufferTooSmall` or `UnalignedArena` | Query requirements again. Check capacities and align the arena to 64 bytes. |
| `UnsupportedIsa` | Use `WirehairV3Isa_Auto` or choose a compiled backend supported by this CPU. |
| `BadSeed` | A graph or support could not be built. For failed encoder setup, choose a new seed and share the new descriptor before sending. |
| `DuplicateConflict` | Data for an ID disagrees with the staged copy or the decoded equations. Check the transport and message identity. |
| `CorruptPayload` | A surplus equation failed or the direct solver found nonzero padding. Abort remaining reservations, reinitialize and supply verified data. |

`DuplicateConflict` leaves a decoded message valid. After success even a previously unseen repair is checked. If all originals arrived and bypassed graph compilation, checking a late repair for a singular custom seed can give `BadSeed`.

`CorruptPayload` **latches**. Further reserve, commit, push and solve calls return that error until reinitialization.

An exactly determined system can decode incorrect inputs without any inconsistency. Surplus checks cannot replace frame integrity.

## When can I reuse a plan?

Reuse a `WirehairV3EncoderPlan` for messages with the same **profile, K and seed**. Block size and final length can vary as long as the count stays the same. Pay once to compute the graph, then solve only for new payloads.

| In C, with prefix `wirehair_v3_` | In C++20 |
| --- | --- |
| `plan_requirements` → `plan_init` | `wirehair::Plan plan; plan.init(k, seed)` |
| `encoder_requirements_with_plan` → `encoder_init_with_plan` | `enc.init(desc, message, {}, &plan)` |
| Set `WirehairV3DecoderOptions.plan` for both sizing and initialization | `dec.init(desc, {}, &plan)` |

Check every result before using the handle. The C plan and its arena must outlive all attached handles.

In C++, `dec.init(desc, {}, &plan)` takes the **owning, initialized `wirehair::Plan`** as its third argument. The wrapper retains a share of its arena. Passing a raw C plan only in `options.plan` returns `WirehairV3_InvalidInput`. If you set that field too, it must match the same owner.

An initialized plan is immutable and shareable within a process. It contains pointers, so keep it at the original address.

<details>
<summary>What gets cached? Can the receiver skip a full solve?</summary>

`prefix_repair_cache` counts consecutive supports starting at ID `K`. Zero selects `max(64, min(K, 4096))` and `UINT32_MAX` disables this cache. Other counts must be at most `UINT32_MAX − K`.

Within that prefix, the plan reserves dense coefficient rows for at most **the first four IDs**. Four rows take `32 × K` bytes in the plan. A matching decoder can use them without additional decoder arena space.

The [direct solve](../codec/v3/wh3_pencil_solver.cpp) requires exactly `K` committed packets and `S` divisible by eight. Every received repair must have a dense row and occupy extra storage. Displaced originals, reserved source positions, an unavailable kernel or a singular small system send the decoder through the general path.

The usual limit is four missing originals. It drops to two when `S > 16 KiB`, the decoder has fewer than four workers and `256 < K < 8,192`. A shorter cache can limit it further.

If a short last original is missing, this solver checks the reconstructed bytes beyond the end of the message **before** writing any missing block. Those bytes must be zero, even when there are no surplus equations.

</details>

## How can I reduce encoder memory?

Set `WirehairV3EncoderOptions.strip_resident = 1` at both sizing and initialization. Keep the source **alive and unchanged** throughout the encoder's use and **serialize calls to emit on that encoder**. Internal parallelism is still available.

The encoder can solve successive parts of the message during emission. Asking for one repair at a time can repeat work, so batch requests. The implementation accepts this option even below 4,096 sources, where its working buffers can cost more than the saved storage.

Compare both requirements before choosing. These are one-worker `encoder_requirements` results in bytes without a plan, with full originals, seed 0 and `AVX512_GFNI` on 64-bit Linux.

| K | S | Default arena | Borrowed-input arena |
| ---: | ---: | ---: | ---: |
| 64 | 1,408 | 212,160 | 220,096 |
| 16,384 | 65,536 | 1,187,650,688 | 4,399,360 |

The second example still requires the caller's 1 GiB source. The arena sizes exclude that buffer, any plan and the destination for repairs. See [memory layout](../simd_details.md) for the work behind these choices.

<details>
<summary>Can I change the graph by adding known zeros?</summary>

**Front shortening** represents `k` real blocks inside a larger graph of `M` blocks. Agree on `z = M − k` with the receiver. This costs more local work and can change which loss patterns decode immediately.

1. Prepend `z × S` zero bytes to the source and use that larger message length on both peers. The last block keeps its exact length.
2. Skip the zero blocks on the network. Real source `i` has codec ID `z + i` and repairs begin at `M`. If your protocol numbers real sources from zero, translate those IDs on receipt.
3. Locally push a zero-filled `S`-byte buffer for each ID from 0 through `z − 1`. Push the received data and, after success, skip the first `z × S` bytes of the view.

[The tests](../test/Wh3Test.cpp) exercise two cases with seed 0. For 1,024 sources of 64 bytes, losses 264, 770 and 957 with repair offsets 0, 1 and 7 need more data at the original size. With `M = 2,049`, the same offsets suffice.

The second case adds one zero block to 2,048 originals of 1,407 bytes with a 313-byte final block. It recovers a trailing burst of 118 losses with the first 118 repairs. The change from 2,048 to 2,049 **increases** the heavy checks from 32 to 48.

These examples establish specific patterns. The [prefix coverage table](math/01-fountain-model-and-precode.md#which-losses-does-seed-zero-cover) gives the general guarantees.

</details>

## How do I use more cores?

Size each executor thread for nested calls and the executor itself. The [release budgets](../include/wirehair/wirehair_v3.h) apply to individual frames, under 12 KiB for a worker and under 2 KiB for the caller’s decoder strip dispatch. Use `wirehair_v3_decoder_requirements` to size the separate decoder arena for the selected worker count.

The C API accepts a synchronous executor in `options.exec`. A null callback and `max_workers` of 0 or 1 select serial execution. With a callback, pass 1 through 63, where 1 also selects serial execution.

Run `task_fn(task_ctx, i)` exactly once for each index `0 ≤ i < task_count` and join all tasks before `parallel_for` returns. Keep `exec_ctx` alive for the handle's lifetime and avoid reentering an active handle. A shared executor must tolerate concurrent submissions from clients sharing a plan or default encoder.

Use the same worker count and ISA settings when sizing and initializing. `Auto` inherits the plan's backend when attached to a plan.

Query `wirehair_v3_active_isa_name` for available overrides. An unavailable or unknown choice returns a null name. See [SIMD and thread scheduling](../simd_details.md).

## How do I build for my platform?

The installation supplies `wirehair.pc` for `pkg-config`. Profile-guided optimization defaults to `WH_PGO_MODE=OFF`.

The [top-level CMake build](../CMakeLists.txt) defaults to static. Use `-DBUILD_SHARED_LIBS=ON` for shared or `-DWIREHAIR_BUILD_BOTH=ON` for both. With an installed package, link your target using

```cmake
find_package(wirehair CONFIG REQUIRED)
target_link_libraries(my_app PRIVATE wirehair::wirehair)
```

| Target | Build or example |
| --- | --- |
| C++20 | [Header-only wrapper](../include/wirehair/wirehair.hpp) around the native library. It owns aligned arenas and returns status codes. |
| Rust, Go, Python | [Rust](../bindings/rust/README.md) · [Go](../bindings/go/README.md) · [Python](../bindings/python/README.md) |
| Apple | [Swift Package Manager](../Package.swift) product `Wirehair` or [build an XCFramework](../scripts/build_ios_xcframework.sh) with Xcode on macOS |
| Android | Set `ANDROID_NDK_HOME` and run [`scripts/build_android.sh`](../scripts/build_android.sh). It checks ELF alignment for 16 KiB pages. |
| Windows | [CI](../.github/workflows/ci.yml) tests MSVC on x64. Windows ARM64 remains unverified in CI. [CMake](../codec/v3/CMakeLists.txt) builds baseline NEON for ARM64. The [runtime probe](../codec/v3/kernels/wh3_kernels_scalar.cpp) uses `IsProcessorFeaturePresent` to select compiled PMULL and SHA3 kernels on supported CPUs. |
| Raspberry Pi | Native CMake build. AArch64 can select NEON. A 32-bit ARM target uses scalar kernels. |
| WebAssembly | With Clang and a WASI sysroot, run `bash scripts/build_wasm.sh` then `node bindings/wasm/test_node.mjs build_wasm`. |

The [build script](../scripts/build_wasm.sh) writes `wirehair_scalar.wasm` and `wirehair_simd128.wasm`. The optional `WIREHAIR_WASM_RELAXED_SIMD=ON` setting enables relaxed swizzles inside the SIMD128 module. Leave it off for runtimes that support only standard SIMD128. The script emits two files in either configuration.

The [JavaScript loader](../bindings/wasm/wirehair.mjs) supports separate SIMD128 and scalar modules. Its [TypeScript declarations](../bindings/wasm/wirehair.d.ts) and [NodeNext declarations](../bindings/wasm/wirehair.d.mts) distinguish scratch views from copies. Copy data you need to keep before reusing scratch space or growing WebAssembly memory.

[Scalar walkthrough](../codec_details.md) · [Performance measurements](../BENCHMARKS.md) · [Tests and portability](../ci/README.md)
