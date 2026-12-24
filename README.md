# <img src="docs/logo.svg" alt="Wirehair logo" width="64" height="64" align="absmiddle">&nbsp; Wirehair — Rateless Fountain Codes

When packets drop over Wi-Fi, cellular, multicast, or long-delay satellite links, waiting on retransmissions stalls delivery — while fixed-rate Reed–Solomon codes force you to pick a loss budget up front and cap block counts at `255` packets.

**Wirehair** turns any message of `K` packets (`2`–`262,144` packets, `7 B`–`64 MiB` each) into an on-demand fountain of interchangeable repair packets. Receivers reconstruct the exact original message as soon as *any* `K` independent packets arrive in any order — implemented in zero-allocation C99/C++20 (`SIMD`-accelerated across x86-64, ARM64 for servers/iOS/Android/Raspberry Pi, and freestanding WebAssembly `SIMD128`) with Rust, Go, Python, and WebAssembly bindings.

![Wirehair fountain code animation: data blocks streaming across a lossy network with repair symbols filling in missing blocks](docs/charts/wirehair_fountain_demo.gif)

## How the Core Trick Works

From a shared session seed and each packet's `32`-bit ID, every repair packet XORs just `5` or `6` intermediate blocks alongside compact check rows — no out-of-band generator matrices or coordination handshakes required. On the receiver, linear-time sparse XOR peeling resolves almost the entire system on the fly.

**Why `GF(2⁶⁴)` instead of byte tables?** Standard byte-field (`GF(256)`) fountain codes hit a rank deficit in roughly `1 in 256` (`~0.4%`) exact-`K` decodes, forcing the receiver to wait for extra packets. Wirehair confines dense linear algebra to a tiny `32`- or `48`-row core (even at `K = 262,144`) and solves it as a binary matrix pencil over `GF(2⁶⁴)` with Method-of-Four-Russians (`M4RI`) bit-slicing — dropping exact-`K` rank misses to roughly **1 in 4.5 million** while sustaining multi-GB/s throughput on a single core.

Under the default profile (`seed = 0`) using consecutive prefix repairs (`K .. K + L - 1`), a `980`-byte per-`K` seed exception table goes even further: it guarantees **100% zero-overhead recovery** for every `1`- and `2`-loss pattern across all `K = 2`–`262,144`, every `3`-loss pattern for `K ≤ 1,024` and `2,049`–`8,192`, every `4`- and `5`-loss pattern for `K ≤ 128` and `257`–`512`, and full MDS recovery across all loss patterns for `K ≤ 27`.

## Wirehair vs. Classical Erasure Codes

| Capability | Wirehair (`WIREHAIR_3.0`) | RFC 6330 RaptorQ | `GF(256)` Reed–Solomon |
| :--- | :--- | :--- | :--- |
| **Packets per Block (`K`)** | **`2` – `262,144`** | Up to `56,403` | Up to `255` (data + parity) |
| **Packet / Chunk Size** | **`7 B` – `64 MiB`** | Up to `65,535 B` | Arbitrary |
| **Repair Packet Supply** | Rateless (on demand) | Rateless (on demand) | Fixed parity count |
| **Exact-`K` Rank Miss Rate** | **`0`** (`1`–`2` losses at prefix repairs `K..K+L-1`, `seed = 0`); **`~1 in 4.5M`** general | `~1 in 300` (`GF(256)` core) | `0` (fixed Cauchy/Vandermonde) |
| **1-Core Speed (`1,408 B`, `50%` loss)** | **`~5.2–5.5 GB/s`** | `~1.1–2.4 GB/s` | `N/A` above `255` packets |

## Performance at a Glance

At `50%` packet loss with `1,408 B` UDP payloads on a single core (`AMD Ryzen Threadripper 9980X`), Wirehair sustains **`5.49 GB/s`** encode and **`5.19 GB/s`** full decode in the unified 3-codec shootout (`K = 256`; up to **`5.99 / 5.54 GB/s`** in standalone `wh3_bench`) while keeping `1T` decoder arena overhead to ~`9%–14%` above the message buffer across `K ≥ 1,024` (`5.44 GB/s` encode and `5.16 GB/s` decode at `K = 1,024`):

![Wirehair vs RFC 6330 RaptorQ](docs/charts/wh3_vs_raptorq.png)

For large-block storage and object fan-in (`K = 16,384`–`262,144` across `4 KiB`–`64 KiB` chunks, `67 MB`–`4.3 GB` blocks), In-L3 backward-unpeel and monotonic multi-strip slab tiling eliminate random `4 KiB` page-walk bottlenecks — delivering **`1.48×–2.29×` faster `1T` full end-to-end decode** (`1.53×–2.57×` faster `try_decode` solve, up to **`3.25 GB/s`** full / **`3.95 GB/s`** solve on `1` core and **`8.21 GB/s`** full / **`14.98 GB/s`** [`2.08×`] solve on an `8`-core CCD) within **`1.01×–1.07×`** live decoder RAM:

![Wirehair Large-K In-L3 Backward-Unpeel and Monotonic Slab Speedup](docs/charts/wh3_large_k_l3.png)

Full methodology, multi-core scaling (`20.1 GB/s` `8T` full decode, `26.6 GB/s` `8T` cold encode), ARM64 (`Apple M5 Max` and `Neoverse-V2`) tables, and recovery statistics live in **[BENCHMARKS.md](BENCHMARKS.md)**.

## Where Wirehair Fits

- **Multicast OTA updates & game patches:** Broadcast one repair stream to thousands of endpoints suffering independent packet loss without NACK storms or per-client state.
- **High-RTT satellite, radio & drone links:** Pace continuous forward repair packets alongside telemetry or media instead of stalling hundreds of milliseconds on ARQ retransmissions.
- **Multi-path Wi-Fi + 5G UDP bonding:** Stripe distinct fountain packets across multiple radios at once; the receiver finishes as soon as `K` independent packets arrive across all paths combined (`0` extra packets across certified prefix losses, `+0.021` extra packets on average across random loss).
- **Distributed storage & AI checkpoint fan-in:** Read chunks in parallel across storage nodes and reconstruct as soon as the fastest `K` independent chunks arrive, cutting straggler tail latency even on multi-megabyte chunks.
- **Unidirectional broadcasts & optical streams:** Join a data diode or animated QR stream mid-transmission and finish once `K` (or `K + 1`) distinct frames are captured.

## Quick Start

Build and run the test suite with CMake 3.15+ and a C++20 compiler (add `-DBUILD_SHARED_LIBS=ON` for a shared library):

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j && ctest --test-dir build --output-on-failure
```

### C++20 Example (`<wirehair/wirehair.hpp>`)

This zero-exception example splits a `1 MB` message into `711` UDP-sized packets (`1,408 B`, unpadded tail), drops every other original packet, fills the gaps with repair packets, and reads the recovered message directly from the decoder arena:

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

For caller-owned zero-allocation C99 arenas (`<wirehair/wirehair_v3.h>`), reusable encoder `Plan`s, batch repair emission, zero-copy `reserve_slot` / `commit_slot` socket receive, iOS/Android/Raspberry Pi builds, and **Rust / Go / Python / WebAssembly** bindings, see **[docs/USAGE.md](docs/USAGE.md)** and **[bindings/](bindings/)**.

## Documentation & Formal Proofs

- **[docs/USAGE.md](docs/USAGE.md)** — C99 caller-owned arena quick start, reusable encoder plans, batch repair emission, zero-copy receive slots, multi-threading, and `SIMD` dispatch.
- **[bindings/](bindings/)** — **[Rust](bindings/rust/)**, **[Go](bindings/go/)**, **[Python](bindings/python/)**, and freestanding **[WebAssembly `SIMD128`](bindings/wasm/)** (`ESM`/TypeScript) packages, plus SwiftPM (`Package.swift`), Android/iOS build scripts, CMake (`wirehair::wirehair`), and `pkg-config`.
- **[BENCHMARKS.md](BENCHMARKS.md)** — x86-64, ARM64 (`Apple M5 Max` & `Neoverse-V2`), multi-core scaling, memory footprints, and RFC 6330 RaptorQ shootout tables.
- **[math.md](math.md)**, **[math_details.md](math_details.md)** & **[proofs/](proofs/wirehair_v3_bounds/README.md)** — 5-minute overview, full [`docs/math/`](docs/math/01-fountain-model-and-precode.md) derivations, and `18` machine-checked Lean 4 theorems.
- **[Whitepaper / Defensive Prior Art](docs/papers/01_block_tower_storage_fec.pdf)** ([TDCommons #14269](https://www.tdcommons.org/dpubs_series/14269), [Zenodo DOI 10.5281/zenodo.25497474](https://doi.org/10.5281/zenodo.25497474), [LaTeX](docs/papers/01_block_tower_storage_fec.tex)) — Block fountain, tower-FFT, and storage erasure-coding technical whitepaper and defensive publication.

## Credits & Prior Art

Created and maintained by **Christopher A. Taylor** (`catid/wirehair`, `<mrcatid@gmail.com>`) under the **BSD 3-Clause License** (historical V1/V2 generations are archived on branch `archive/wirehair-v1-v2`).

Wirehair builds on foundational work in fountain coding, binary linear algebra, unbiased sampling, and pseudorandom hashing:

- **LT & Raptor Fountain Codes:** M. Luby (*"LT Codes"*, FOCS 2002); A. Shokrollahi (*"Raptor Codes"*, IEEE Trans. Inf. Theory 2006); IETF RFC 5053 (2007) and IETF RFC 6330 (*"RaptorQ"*, 2011; benchmarked against [`cberner/raptorq`](https://github.com/cberner/raptorq) and [`ursoid-tech/nanorq`](https://github.com/ursoid-tech/nanorq)).
- **Method of Four Russians (`M4RI`):** V. L. Arlazarov, E. A. Dinic, M. A. Kronrod, and I. A. Faradžev (1970); G. V. Bard (*Algebraic Cryptanalysis*, Springer 2009); M. Albrecht, G. Bard, and W. Hart (*ACM TOMS* 2010).
- **Matrix Pencils, Krylov Algebra & Finite Fields:** F. R. Gantmacher (*The Theory of Matrices*, 1959); D. H. Wiedemann (1986); D. Coppersmith (1994); P. L. Montgomery (1987); A. Karatsuba and Yu. Ofman (1962); M. O. Rabin (1980); S. Gueron and M. E. Kounavis (2014).
- **Unbiased Sampling & `SipHash-2-4`:** J. Bentley and R. Floyd (1987); D. Lemire (*ACM TOMACS* 2019); J.-P. Aumasson and D. J. Bernstein (*INDOCRYPT* 2012).

*Note: AI research tools (including Google Gemini and OpenAI models) assisted with algorithm exploration, proof search, and benchmarking; all formal theorems are machine-checked in Lean 4 and all implementations are independently tested and verified.*

## License

BSD-3-Clause — see **[LICENSE](LICENSE)** and **[PATENTS.md](PATENTS.md)** (irrevocable patent grant & non-assertion pledge).
