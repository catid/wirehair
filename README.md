# <img src="docs/logo.svg" alt="Wirehair logo" width="64" height="64" align="absmiddle">&nbsp; Wirehair — Rateless Fountain Codes

When packets drop over Wi-Fi, cellular, multicast, or satellite links, waiting on retransmissions stalls delivery — while fixed-rate Reed–Solomon codes force you to pick a loss budget up front and cap block counts at `255` packets.

**Wirehair** turns a message of `K = 2–262,144` source packets (`7 B–64 MiB` nominal block size; final packet `1 B–S`) into an on-demand stream of interchangeable repair packets. Receivers reconstruct the exact original message as soon as enough independent packets arrive in any order.

![Wirehair fountain code animation: data blocks streaming across a lossy network with repair symbols filling in missing blocks](docs/charts/wirehair_fountain_demo.gif)

Implemented in C99 and C++20 with **zero hot-path heap allocations**, runtime `SIMD` dispatch across x86-64, ARM64 (servers, iOS, Android, Raspberry Pi), and freestanding WebAssembly `SIMD128`, plus Rust, Go, Python, and WebAssembly bindings.

## How the Core Trick Works

From a shared session seed and each packet's `32`-bit ID, every packet XORs `6` (`K ≤ 1,024`) or `5` (`K ≥ 1,025`) intermediate blocks alongside sparse binary check rows — no out-of-band generator matrices or coordination handshakes required. On the receiver, linear-time sparse XOR peeling resolves the bulk of the system directly.

**Why `GF(2⁶⁴)` instead of byte tables?** Byte-field (`GF(256)`) fountain codes hit a rank deficit in roughly `1 in 256` (`~0.4%`) exact-`K` decodes, forcing the receiver to wait for extra packets. Wirehair confines extension-field arithmetic to a `32`- or `48`-row `GF(2⁶⁴)` core even at `K = 262,144`, cutting general exact-`K` rank misses to roughly **1 in 4.5 million** (`33` in `150M` trials; [Ch. 1](docs/math/01-fountain-model-and-precode.md)) while sustaining multi-GB/s throughput on one core.

Under the default profile (`seed = 0`) with consecutive prefix repairs (`K .. K + L - 1`), a built-in seed table guarantees **100% zero-overhead recovery** for every `1`- and `2`-loss pattern across all `K = 2–262,144` and full MDS recovery across all loss patterns for `K ≤ 27` (see [Ch. 1](docs/math/01-fountain-model-and-precode.md) for intermediate `3`–`8`-loss bands).

## Wirehair vs. Classical Erasure Codes

| Capability | Wirehair (`WIREHAIR_3.0`) | RFC 6330 RaptorQ | `GF(256)` Reed–Solomon |
| :--- | :--- | :--- | :--- |
| **Packets per Block (`K`)** | **`2` – `262,144`** | Up to `56,403` | Up to `255` (data + parity) |
| **Packet / Chunk Size** | **`7 B` – `64 MiB`** (`1 B` min final packet) | Up to `65,535 B` | Arbitrary |
| **Repair Packet Supply** | Rateless (on demand) | Rateless (on demand) | Fixed parity count |
| **Exact-`K` Rank Miss Rate** | **`0`** (`1`–`2` losses at prefix repairs `K..K+L-1`, `seed = 0`); **`~1 in 4.5M`** general | `~1 in 300` (`GF(256)` core) | `0` (fixed Cauchy/Vandermonde) |
| **1-Core Speed (`K = 1,024`, `1,408 B`, `50%` loss)** | **`5.44 / 5.16 GB/s`** (enc / dec) | `2.34 / 2.12 GB/s` (`nanorq`) · `1.20 / 1.17 GB/s` (`raptorq`) | `N/A` above `255` packets |

## Performance at a Glance

In the pinned single-core 3-codec shootout on an **AMD Ryzen Threadripper 9980X** ([`results/wh3_vs_raptorq_9980x.csv`](results/wh3_vs_raptorq_9980x.csv), `1,408 B` UDP payloads, `50%` packet loss), Wirehair reaches **`5.49 / 5.19 GB/s`** encode / full decode at `K = 256` and **`5.44 / 5.16 GB/s`** at `K = 1,024`, keeping `1T` zero-copy decoder arena overhead to `8.6%–13.6%` across measured `K ≥ 1,024`:

![Wirehair vs RFC 6330 RaptorQ](docs/charts/wh3_vs_raptorq.png)

In the standalone `wh3_bench` release grid ([`results/wh3_final_release_9980x.csv`](results/wh3_final_release_9980x.csv), `50%` loss), `8`-thread bulk throughput (`K = 64`, `S = 65,536 B`) reaches **`26.6 GB/s`** cold encode and **`20.1 GB/s`** full decode. Full methodology, standalone vs. shootout tables, multi-core scaling, and ARM64 (`Apple M5 Max` & `Neoverse-V2`) results live in **[BENCHMARKS.md](BENCHMARKS.md)**.

## Where Wirehair Fits

- **Multicast OTA updates & game patches:** Broadcast one repair stream to thousands of endpoints experiencing independent packet loss without NACK storms or per-client state.
- **High-RTT satellite, radio & drone links:** Pace continuous forward repair packets alongside telemetry or media instead of stalling hundreds of milliseconds on ARQ retransmissions.
- **Multi-path Wi-Fi + 5G UDP bonding:** Stripe fountain packets across multiple radios at once and reconstruct as soon as enough independent packets arrive across all paths combined.
- **Distributed storage & AI checkpoint fan-in:** Read chunks in parallel across storage nodes and finish as soon as the fastest `K` independent chunks arrive, cutting straggler tail latency.
- **Unidirectional broadcasts & optical streams:** Join a data diode or animated optical stream mid-transmission and decode once enough independent frames arrive.

## Quick Start

Build and run the test suite with CMake 3.15+ and a C++20 compiler (add `-DBUILD_SHARED_LIBS=ON` for a shared library):

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j
(cd build && ctest --output-on-failure)
```

### C++20 Example (`<wirehair/wirehair.hpp>`)

This zero-exception example splits a `1 MB` message into `711` UDP-sized packets (`1,408 B`, `320 B` unpadded final packet), drops every other original packet, fills the gaps with repair packets, and reads the recovered message directly from the decoder arena:

```cpp
#include <wirehair/wirehair.hpp>
#include <cstdio>
#include <cstring>
#include <vector>

int main() {
  std::vector<uint8_t> msg(1000000);
  for (size_t i = 0; i < msg.size(); ++i) msg[i] = static_cast<uint8_t>(i * 131u + 17u);

  wirehair::Descriptor desc{};
  if (wirehair_v3_descriptor_init(&desc, WIREHAIR_V3_PROFILE_DEFAULT,
                                  msg.size(), 1408u, 0u) != WirehairV3_Success) return 1;

  wirehair::Encoder enc;
  wirehair::Decoder dec;
  if (enc.init(desc, msg) != WirehairV3_Success ||
      dec.init(desc) != WirehairV3_Success) return 1;

  std::vector<uint8_t> pkt(1408);
  const uint32_t k = static_cast<uint32_t>((msg.size() + 1407u) / 1408u);
  for (uint32_t id = 0; ; ++id) {
    if (id < k && (id & 1u) == 0u) continue; /* Simulate 50% packet loss */
    uint32_t bytes = 0;
    if (enc.emit_packet(id, pkt, &bytes) != WirehairV3_Success) return 1;
    auto rc = dec.push_packet(id, {pkt.data(), bytes});
    if (rc == WirehairV3_Success) break;
    if (rc != WirehairV3_NeedMore) return 1;
  }

  wirehair::View recovered;
  if (dec.message_view(recovered) != WirehairV3_Success ||
      recovered.size() != msg.size() ||
      std::memcmp(recovered.data(), msg.data(), msg.size()) != 0) return 1;

  std::printf("Recovered %zu bytes via %s\n",
              recovered.size(), wirehair_v3_active_isa_name(WirehairV3Isa_Auto));
  return 0;
}
```

## Documentation & Formal Proofs

- **[docs/USAGE.md](docs/USAGE.md)** — C99 caller-owned arena quick start, reusable encoder plans, strided batch emission, and zero-copy socket receive.
- **[bindings/](bindings/)** — **[Rust](bindings/rust/)**, **[Go](bindings/go/)**, **[Python](bindings/python/)**, and freestanding **[WebAssembly `SIMD128`](bindings/wasm/)** (`wirehair.mjs` / `wirehair.d.ts`) packages, plus SwiftPM, Android/iOS scripts, and CMake.
- **[BENCHMARKS.md](BENCHMARKS.md)** — x86-64, ARM64 (`Apple M5 Max` & `Neoverse-V2`), multi-core scaling, memory overhead, and RFC 6330 RaptorQ shootout tables.
- **[code_details.md](code_details.md)** — Step-by-step walkthrough with 6 shaded text matrix diagrams covering encoding, decoding, and L3 cache regimes.
- **[math.md](math.md)**, **[math_details.md](math_details.md)** & **[proofs/](proofs/wirehair_v3_bounds/README.md)** — 5-minute math overview, [`docs/math/`](docs/math/01-fountain-model-and-precode.md) derivations, and `18` machine-checked Lean 4 theorems.
- **[Whitepaper / Defensive Prior Art](docs/papers/01_block_tower_storage_fec.pdf)** ([TDCommons #14269](https://www.tdcommons.org/dpubs_series/14269), [Zenodo DOI 10.5281/zenodo.25497474](https://doi.org/10.5281/zenodo.25497474), [LaTeX](docs/papers/01_block_tower_storage_fec.tex)) — Block fountain, tower-FFT, and erasure-coding whitepaper.

## Credits & Prior Art

Created and maintained by **Christopher A. Taylor** (`catid/wirehair`, `<mrcatid@gmail.com>`) under the **BSD 3-Clause License** (historical V1/V2 generations live on branch `archive/wirehair-v1-v2`). Wirehair builds on foundational work in fountain codes (Luby; Shokrollahi; IETF RFC 5053 & RFC 6330), Method-of-Four-Russians binary elimination (Arlazarov, Dinic, Kronrod & Faradžev; Albrecht, Bard & Hart), matrix pencils and Krylov algebra (Gantmacher; Wiedemann; Coppersmith; Montgomery; Rabin), unbiased sampling (Bentley & Floyd; Lemire), and `SipHash-2-4` (Aumasson & Bernstein); full citations appear at the end of each [`docs/math/`](docs/math/01-fountain-model-and-precode.md) chapter.

*Note: AI research tools (including Google Gemini and OpenAI models) assisted with algorithm exploration, proof search, and benchmarking; all formal theorems are machine-checked in Lean 4 and all implementations are independently tested and verified.*

## License

BSD-3-Clause — see **[LICENSE](LICENSE)** and **[PATENTS.md](PATENTS.md)** (irrevocable patent grant & non-assertion pledge).
