> [!NOTE]
> **Related project: [Serval (`catid/serval`)](https://github.com/catid/serval)** — a companion C++20 exact-MDS rateless erasure code (Mode 1: `FountainEncoder` / `FountainDecoder`; Mode 2: sliding-window streaming).
> - **Choose Serval** when you need zero-overhead exact-MDS fountain recovery ($`\varepsilon = 0`$ across all $`K \le 16,777,215`$), higher single-core and multi-core decode throughput across $`K = 288 .. 16.7\text{M}`$, or low-latency sliding-window streaming FEC.
> - **Choose Wirehair** when you want a zero-dependency **strict-C99 caller-owned arena ABI (`WIREHAIR_3.0`, zero heap allocations)**, ultra-compact **`1.0025x–1.094x` live decoder RAM** up to **$`K = 4,194,304`$** blocks ($`138.6\text{ MB}`$ arena on a $`1.48\text{ GB}`$ message), exact unpadded repair packets for arbitrary lengths $`S \ge 7\text{ B}`$, $`O(1)`$ isolated random repair emission (`18–56 GB/s` batched), blazing $`K < 288`$ `R0-Cauchy` MDS (`15–62 GB/s` `1T`, `135 GB/s` `63T`), or drop-in `WIREHAIR_2.0` / Python `wirehair-fec` compatibility.

# Wirehair
## Fast, Zero-Allocation & Portable Fountain Codes in C

Wirehair transforms an arbitrary byte buffer into a rateless stream of fixed-size packets ($`K`$ systematic source blocks followed by up to $`2^{32} - K`$ repair blocks) in $`O(K)`$ linear time. Once a receiver collects $`K`$ packets (`0` extra packets in `R0-Cauchy`, and `0` extra packets observed across all `110` verified `R1`/`R2` benchmark configurations; $`\approx +0.02`$ packets average precode tail), it reconstructs the exact original message.

Wirehair ships **two side-by-side versioned C ABIs** in a single zero-dependency library (`73` versioned exports in [`abi/wirehair.map`](abi/wirehair.map)):

| Feature | **Wirehair V3 (`WIREHAIR_3.0`)** | **Wirehair V2 & V1 (`WIREHAIR_2.0`)** |
| :--- | :--- | :--- |
| **Public Headers** | [`<wirehair/wirehair_v3.h>`](include/wirehair/wirehair_v3.h) (strict C99) | [`<wirehair/wirehair.h>`](include/wirehair/wirehair.h), [`<wirehair/wirehair.hpp>`](include/wirehair/wirehair.hpp), Python `wirehair-fec` |
| **Block Count $`K`$** | **`2 .. 4,194,304`** (`R0`: `2..287`, `R1`: `288..60,000`, `R2`: `60,001..4,194,304`) | `2 .. 64,000` |
| **Block Size $`S`$** | **`7 B .. 64 MiB`** (exact unpadded $`S\text{-TAIL}`$ fields, no 4-byte rounding) | `1 B ..` (`uint32_t` packet sizing) |
| **Base Finite Field** | Standard primitive RS **$`\mathbb{F}_{2^8}`$ `0x11D`** ($`z^8 + z^4 + z^3 + z^2 + 1`$, generator `0x02`) | Legacy `GF(256)` polynomial `0x14D` (`WIREHAIR_2.0` wire frozen) |
| **Memory Model** | **Caller-owned 64 B arena (`0` heap allocations)** + zero-copy `external_output_buf` | Internal `new`/`malloc` heap allocation (`wirehair_free`) |
| **Live Decoder RAM** | **`1.0025x – 1.094x`** at $`K \ge 16,384`$ ($`S \ge 1,408\text{ B}`$) via 8-phase interval compaction | $`\approx 1.1\times - 2.0\times`$ internal tables |
| **Multi-Core Support** | Optional strip-parallel `WirehairV3Exec` callback ($`\le 12\text{ KiB}`$ `63T` worker stacks) | Single-threaded per codec instance |
| **Wire Determinism** | Pure-integer **Q60** degree CDF (`0` float/libm/FMA drift) + 32-byte `"WHV3"` LE descriptor | Canonical V2 descriptor ([`V2_WIRE_PROFILE.md`](V2_WIRE_PROFILE.md)) / V1 profiles ([`LEGACY_WIRE_PROFILES.md`](LEGACY_WIRE_PROFILES.md)) |
| **Exported Symbols** | `20` `WIREHAIR_3.0` C99 functions (`-fno-exceptions -fno-rtti -fno-lto`) | `53` `WIREHAIR_2.0` C functions |

> [!IMPORTANT]
> **FEC is not cryptographic authentication.** Successful equation solving proves only linear algebraic consistency. Applications exchanging packets over untrusted networks must verify a trusted digest or AEAD/MAC over recovered data before use.

---

## 1. Wirehair V3 Architecture & Documentation

- **Mathematical Overview (~5-minute read):** [`math.md`](math.md)
- **Complete Split Mathematical & Wire Reference:** [`math_details.md`](math_details.md)
  1. [Chapter 1 — Standard `0x11D` Field Tower, Hardware SIMD & `R0-Cauchy` MDS](docs/math/01-field-0x11d-and-r0-cauchy.md)
  2. [Chapter 2 — `R1-Flat` & `R2-Ring` Sparse-Heavy Precode, Q60 CDF & 8-Phase Arena](docs/math/02-r1-flat-and-r2-ring-precode.md)
  3. [Chapter 3 — `WIREHAIR_3.0` Descriptor, $`S\text{-TAIL}`$ Unpadded Framing & Zero-Copy Receive FSM](docs/math/03-wire-format-and-zero-copy-fsm.md)
- **Full Verified Benchmark Tables & Methodology:** [`docs/BENCHMARKS.md`](docs/BENCHMARKS.md)

### Key Architectural Highlights (`WIREHAIR_3.0`)
1. **Standard Primitive RS Base Field (`0x11D`) & Multi-ISA Hardware Kernels:**
   - Adopts the industry-standard primitive Reed-Solomon polynomial $`p_8(z) = z^8 + z^4 + z^3 + z^2 + 1`$ (`0x11D`, primitive generator $`g = \mathtt{0x02}`$) with nested quadratic Cantor extensions $`\mathbb{F}_{2^{16}} = \mathbb{F}_{2^8}[u]/(u^2 + u + \mathtt{0x20})`$ and $`\mathbb{F}_{2^{32}} = \mathbb{F}_{2^{16}}[v]/(v^2 + v + \mathtt{0x20}u)`$.
   - **x86 `AVX-512+GFNI` & `AVX2+GFNI`:** Planar constant multipliers dispatch directly through a `2 KiB` `consteval` `.rodata` `VGF2P8AFFINEQB` matrix table (zero `.init_array` constructors); general lane-by-lane products and hardware inversions conjugate `VGF2P8MULB` / `VGF2P8AFFINEINVQB` via the self-inverse Pascal shift isomorphism $`T = T^{-1} = \mathtt{0xFFAACC88F0A0C080}`$ ($`z \mapsto z + 1`$).
   - **ARM64 `NEON`:** Degree-4 reduction polynomial $`z^4 + z^3 + z^2 + 1`$ (`0x1D`) enables spill-free 2-step `vmull_p8` + `vmulq_p8(0x1D)` AdvSIMD multiplication using strictly baseline `ARMv8.0-A` instructions (validated across `ARMv8.0-A`, AWS Graviton3 `neoverse-v1`, NVIDIA GB300 `neoverse-v2`, and Apple Silicon `apple-m3` with `0` SVE, `0` `eor3`, `0` Crypto `PMULL`, and `0` Q-register stack spills), plus true 32-bit `ILP32` portability.
2. **Three Seamless Regimes ($`K = 2 .. 4,194,304`$):**
   - **`R0-Cauchy` ($`2 \le K < 288`$):** Exact-MDS systematic Cauchy code over $`\mathbb{F}_{2^8} \subset \mathbb{F}_{2^{16}} \subset \mathbb{F}_{2^{32}}`$ with $`O(e^2)`$ rank-1 diagonal inverse factors and zero-copy systematic source access (`WarmPrep` is `0-copy`).
   - **`R1-Flat` ($`288 \le K \le 60,000`$):** Homogeneous equation system $`D_i = W_i Y`$ over $`n_b = K + s`$ intermediate blocks using `uint16_t` column indices, a deterministic Q60 Matched-Fold sparse graph, an $`8 \times 64 = 512`$-bucket $`\mathbb{F}_{2^{24}}^\times`$ cube check matrix ($`d_{\min} \ge 6`$), and a single-register `uint64_t` ($`52 + 12 = 64`$-column) heavy closure driven by the $`\mathbb{F}_{2^{64}}`$ (`0x1B`) companion shift $`\Theta`$.
   - **`R2-Ring` ($`60,001 \le K \le 4,194,304`$):** Tail-biting circular spatially coupled ring ($`L = 2^{\lceil \log_2 \max(8, \lceil K/8192 \rceil) \rceil}`$ slots, coupling window $`w = 4`$, keyed Latin rotor) solved in $`O(K)`$ linear time via zero-DSU reverse-CSR peeling and bordered-band seam LU + M4RI closure.
3. **8-Phase Lifetime-Union Arena & Pigeonhole Zero-Copy Receive FSM:**
   - `Wh3LayoutPlanner` packs non-overlapping lifecycle intervals across `8` execution phases with a pairwise $`O(N^2)`$ disjointness check (`requirements == init` byte-exact, `hot_alloc == 0`).
   - Callers can pass a mutable `K * block_bytes` `external_output_buf` and receive network DMA directly into `wirehair_v3_decoder_reserve_slot()` buffers. Displaced systematic packets and uncommitted pre-reserved slots are preserved across `try_decode()` and in-place `recover()` with **+0 bytes** of extra arena or stack overhead.

---

## 2. Wirehair V3 Benchmarks (AMD Ryzen Threadripper 9980X)

Measured on an idle **AMD Ryzen Threadripper 9980X** (`AVX-512 + GFNI`, GCC 13.3 `-O3`, PGO OFF; full 110-row CSVs and methodology in [`docs/BENCHMARKS.md`](docs/BENCHMARKS.md)). Every `Enc+Emit` column emits the exact same repair count $`n_{\mathrm{rep}}`$ across V3, V2, and V1, and `0` extra packets beyond $`K`$ were required across all `110 / 110` verified configurations.

![Wirehair V3 vs Wirehair V2 and V1 scaling to K = 1,048,576](docs/charts/wh3_scaling_vs_wh2_wh1.png)

![Wirehair V3 8-Phase Arena Footprint and Payload-Size Scaling](docs/charts/wh3_ram_and_payload_sweep.png)

![Wirehair V3 Cross-ISA Single-Thread Portability](docs/charts/wh3_isa_portability.png)

### Verified Highlights (`S = 1,408 B` and `S = 64 KiB`, `50%` Packet Loss)

| Regime | $`K`$ | $`S`$ | WH3 `Warm+Emit` (`1T` / `63T`) | WH3 `EmitBatch` (`8T` / `63T`) | WH3 `TryDecode` (`1T` / `8T`–`63T`) | WH2 `Enc+Emit` / `Dec` (`1T`) | WH3 Dec Arena (Live RAM Ratio) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **`R0-Cauchy`** *(10% loss)* | `64` | `1,408 B` | **61.64** / 31.03 GB/s | — / 15.28 GB/s | **42.23** / 13.12 GB/s | 1.67 / 1.25 GB/s | 53.5 KiB (`1.608x`) |
| **`R0-Cauchy`** | `64` | `1,408 B` | **15.28** / 15.59 GB/s | **19.39** / 13.21 GB/s | **14.97** / **21.22 GB/s** *(8T)* | 1.61 / 1.23 GB/s | 53.5 KiB (`1.608x`) |
| **`R0-Cauchy`** | `64` | `64 KiB` | 12.41 / **134.88 GB/s** | — / **81.13 GB/s** | 13.91 / **19.65 GB/s** *(63T)* | 1.51 / 1.28 GB/s | 2.01 MiB (`1.502x`) |
| **`R1-Flat`** | `1,024` | `1,408 B` | **1.88** / 8.70 GB/s *(9.06 8T)* | **46.14** / 29.07 GB/s | 0.55 / 0.61 GB/s *(8T)* | 1.53 / **1.49 GB/s** | 339.3 KiB (`1.241x`) |
| **`R1-Flat`** | `4,096` | `1,408 B` | **2.47** / 11.11 GB/s *(12.57 8T)* | **55.77** / 34.30 GB/s | 0.54 / 0.87 GB/s *(8T)* | 1.62 / **1.66 GB/s** | 791.3 KiB (`1.141x`) |
| **`R1-Flat`** | `16,384` | `64 KiB` | **1.65** / **18.10 GB/s** | — / 17.62 GB/s | 0.40 / 1.09 GB/s *(63T)* | 1.61 / **1.15 GB/s** | 5.20 MiB (**`1.005x`**) |
| **`R1-Flat`** | `60,000` | `1,408 B` | **1.30** / **8.40 GB/s** | 12.66 / **24.14 GB/s** | 0.57 / **0.76 GB/s** *(8T)* | 0.74 / 0.59 GB/s | 6.05 MiB (**`1.075x`**) |
| **`R1-Flat`** | `60,000` | `64 KiB` | **0.99** / **11.31 GB/s** | — / **17.67 GB/s** | **0.52** / **0.64 GB/s** *(63T)* | Unsupported ($`>2\text{ GiB}`$) | 9.53 MiB (**`1.0025x`**) |
| **`R2-Ring`** | `262,144` | `1,408 B` | 0.43 / **2.05 GB/s** | 8.40 / **13.50 GB/s** | 0.31 / **0.54 GB/s** *(8T)* | Unsupported ($`>64\text{K}`$) | 32.90 MiB (**`1.094x`**) |
| **`R2-Ring`** | `1,048,576` | `1,408 B` | 0.28 / **2.29 GB/s** | 7.47 / **18.58 GB/s** | 0.18 / **0.24 GB/s** *(8T/63T)* | Unsupported ($`>64\text{K}`$) | 132.18 MiB (**`1.094x`**) |

---

## 3. Wirehair V3 Quick-Start Example (Zero-Allocation C99)

```c
#include <wirehair/wirehair_v3.h>
#include <stdlib.h>
#include <string.h>

int wh3_demo(const uint8_t* message, uint64_t message_bytes, uint32_t block_bytes)
{
    /* 1. Build and serialize the endian-stable 32-byte "WHV3" descriptor */
    WirehairV3Descriptor desc;
    if (wirehair_v3_descriptor_init(&desc, 0, message_bytes, block_bytes, 0x12345678u) != WirehairV3_Success)
        return -1;

    uint8_t wire_desc[WIREHAIR_V3_DESCRIPTOR_BYTES];
    if (wirehair_v3_descriptor_serialize(&desc, wire_desc, sizeof(wire_desc)) != WirehairV3_Success)
        return -1;

    /* 2. Query exact 64-byte-aligned encoder & decoder arena sizes (0 hot-path heap!) */
    WirehairV3Requirements enc_req, dec_req;
    if (wirehair_v3_encoder_requirements(&desc, NULL, &enc_req) != WirehairV3_Success)
        return -1;

    /* Optional: stage received packets directly inside a caller-owned K * block_bytes buffer */
    const size_t full_out_bytes = (size_t)enc_req.block_count * (size_t)block_bytes;
    void* out_buf   = aligned_alloc(WIREHAIR_V3_ARENA_ALIGNMENT, full_out_bytes);
    WirehairV3DecoderOptions dopts;
    memset(&dopts, 0, sizeof(dopts));
    dopts.struct_bytes          = sizeof(dopts);
    dopts.options_version       = WIREHAIR_V3_API_VERSION;
    dopts.max_extra_repairs     = 16u;
    dopts.external_output_buf   = out_buf;
    dopts.external_output_bytes = full_out_bytes;

    if (wirehair_v3_decoder_requirements(&desc, &dopts, &dec_req) != WirehairV3_Success)
        return -1;

    void* enc_arena = aligned_alloc(WIREHAIR_V3_ARENA_ALIGNMENT, (size_t)enc_req.arena_bytes);
    void* dec_arena = aligned_alloc(WIREHAIR_V3_ARENA_ALIGNMENT, (size_t)dec_req.arena_bytes);
    uint8_t* pkt    = (uint8_t*)malloc(block_bytes);

    WirehairV3Encoder* enc = NULL;
    WirehairV3Decoder* dec = NULL;
    if (wirehair_v3_encoder_init(&desc, message, NULL, enc_arena, (size_t)enc_req.arena_bytes, &enc) != WirehairV3_Success ||
        wirehair_v3_decoder_init(&desc, &dopts, dec_arena, (size_t)dec_req.arena_bytes, &dec) != WirehairV3_Success)
        return -1;

    /* 3. Stream packets across a 50%-loss channel until WirehairV3_Success */
    for (uint32_t pkt_id = 0; ; ++pkt_id) {
        if ((pkt_id & 1u) == 0u) continue; /* drop 50% */
        uint32_t pkt_len = 0;
        if (wirehair_v3_encoder_emit_packet(enc, pkt_id, pkt, block_bytes, &pkt_len) != WirehairV3_Success)
            return -1;

        WirehairV3Result r = wirehair_v3_decoder_push_packet(dec, pkt_id, pkt, pkt_len);
        if (r == WirehairV3_Success) break;
        if (r != WirehairV3_NeedMore) return -1;
    }

    /* 4. Finalize in-place recovery into out_buf (verify trusted digest/MAC before use!) */
    uint64_t recovered_bytes = 0;
    if (wirehair_v3_decoder_recover(dec, out_buf, message_bytes, &recovered_bytes) != WirehairV3_Success)
        return -1;

    const int ok = (recovered_bytes == message_bytes && memcmp(out_buf, message, (size_t)message_bytes) == 0) ? 0 : -1;
    free(pkt);
    free(dec_arena);
    free(enc_arena);
    free(out_buf);
    return ok;
}
```

---

## 4. Building, Packaging & ABI Compatibility

Wirehair has zero external runtime dependencies. Standard CMake builds compile both `WIREHAIR_2.0` and `WIREHAIR_3.0` into a single library target (`wirehair::wirehair`):

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure -LE "ci-once"
```

Useful CMake build options:
- `BUILD_SHARED_LIBS=ON` builds the shared library (`libwirehair.so` / `libwirehair.dylib` / `wirehair.dll`).
- `WIREHAIR_BUILD_BOTH=ON` builds both static and shared libraries (sharing PIC object compilations on Unix and distinct `WIREHAIR_STATIC` / `WIREHAIR_DLL` object compilations on Windows).
- `WIREHAIR_STATIC_PIC=OFF` disables PIC on static-only builds (`ON` by default for plugin embedding).
- `MARCH_NATIVE=ON` opts into host-specific `-march=native` (`OFF` by default; portable builds dispatch x86 `SSSE3` / `AVX2` / `AVX2+GFNI` / `AVX-512` / `AVX-512+GFNI` via runtime `CPUID + XGETBV` and emit strictly baseline `ARMv8.0-A` instructions on ARM64).
- `BUILD_TESTS`, `BUILD_CODEC_V2`, `WIREHAIR_BUILD_TOOLS`, and `WIREHAIR_BUILD_BENCHMARKS` enable developer test, tool, and benchmark targets (`wh3_bench`, `wirehair_v2_bench`, `gen_tables`).
- `WH_LTO` and `WH_PGO_MODE` control optional target-scoped optimization on legacy V1/V2 TUs while keeping `codec/v3/` strictly `-fno-exceptions -fno-rtti -fno-lto` with PGO `OFF` by default.

Downstream CMake and `pkg-config` usage:

```cmake
find_package(wirehair CONFIG REQUIRED)
target_link_libraries(my_target PRIVATE wirehair::wirehair)
```

```sh
cc app.c $(pkg-config --cflags --libs wirehair)
cc app.c $(pkg-config --static --cflags --libs wirehair)
```

The public shared-library ABI is enforced against [`abi/wirehair.map`](abi/wirehair.map) (`53` `WIREHAIR_2.0` symbols + `20` `WIREHAIR_3.0` symbols = `73` total versioned exports; all internal implementation symbols hidden) and audited per translation unit by [`scripts/audit_isa.py`](scripts/audit_isa.py).

---

## 5. Wirehair V2 & Legacy V1 API (`WIREHAIR_2.0`) and Python Bindings

All `WIREHAIR_2.0` C/C++ entry points (`<wirehair/wirehair.h>`, `<wirehair/wirehair.hpp>`) and wire formats remain 100% intact alongside `WIREHAIR_3.0`:
- Legacy V1 wire profiles: [`LEGACY_WIRE_PROFILES.md`](LEGACY_WIRE_PROFILES.md)
- Canonical V2 wire descriptor (`0x14D`, $`K \le 64,000`$): [`V2_WIRE_PROFILE.md`](V2_WIRE_PROFILE.md)
- Diagnostic V1 vs. V2 lifecycle notes and SVG sweeps: [`docs/benchmarks/README.md`](docs/benchmarks/README.md) ([`wh1-vs-wh2.svg`](docs/benchmarks/wh1-vs-wh2.svg), [`wh1-vs-wh2-large-k.svg`](docs/benchmarks/wh1-vs-wh2-large-k.svg))

Legacy/V2 decoders handle datagram retransmission safely (`N + 1024` bounded identity table, idempotent identical duplicates, `128`-bit fixed-key fingerprint conflict detection, and `wirehair_encoder_detach_input()` borrowed-source release).

### Python Distribution (`wirehair-fec`)

Shared or dual builds support the portable `wirehair-fec` PEP 517 Python package (`import wirehair`, preserving `import whirehair` compatibility; full details in [`python/README.md`](python/README.md)):

```sh
python -m pip install .
```

```python
packet = bytearray(1200)
written = encoder.encode_into(packet_id, packet)
send(packet_id, memoryview(packet)[:written])

message = bytearray(decoder.message_bytes)
assert decoder.recover_into(message) == len(message)
```

### Legacy / V2 C++ Example (`<wirehair/wirehair.h>`)

```cpp
#include <wirehair/wirehair.h>
#include <cstring>
#include <iostream>
#include <vector>

static bool ReadmeV2Example()
{
    static const int kPacketSize   = 1400;
    static const int kMessageBytes = 1000 * 1000 + 333;

    std::vector<uint8_t> message(kMessageBytes, 1);
    WirehairCodec encoder = wirehair_encoder_create(nullptr, message.data(), kMessageBytes, kPacketSize);
    WirehairCodec decoder = wirehair_decoder_create(nullptr, kMessageBytes, kPacketSize);
    if (!encoder || !decoder) {
        wirehair_free(encoder);
        wirehair_free(decoder);
        return false;
    }

    std::vector<uint8_t> block(kPacketSize);
    for (unsigned blockId = 1; ; ++blockId) {
        if (blockId % 10 == 0) continue; // Simulate 10% packet loss
        uint32_t writeLen = 0;
        if (wirehair_encode(encoder, blockId, block.data(), kPacketSize, &writeLen) != Wirehair_Success)
            return false;

        WirehairResult r = wirehair_decode(decoder, blockId, block.data(), writeLen);
        if (r == Wirehair_Success) break;
        if (r != Wirehair_NeedMore) return false;
    }

    std::vector<uint8_t> decoded(kMessageBytes);
    const bool ok = (wirehair_recover(decoder, decoded.data(), kMessageBytes) == Wirehair_Success) &&
                    (std::memcmp(decoded.data(), message.data(), kMessageBytes) == 0);
    wirehair_free(encoder);
    wirehair_free(decoder);
    return ok;
}
```

---

## Credits

Software by Christopher A. Taylor (<mrcatid@gmail.com>). Please reach out if you need support or would like to collaborate on a project.
