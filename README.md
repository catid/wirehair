# <img src="docs/logo.svg" alt="Wirehair logo" width="64" height="64" align="absmiddle"> Wirehair

*Part of the [PurrFEC](https://purrfec.com) collection of public-domain coding theory releases.*

**Wirehair is a rateless fountain code for sending a message over a lossy link.** Send the original packets once, then make repair packets on demand. Each receiver uses the packets it got to reconstruct the ones it missed.

Imagine broadcasting a software update. One device misses packets 1 and 2 while another misses 0 and 3. The same two repairs can help both, without either device sending you a list of missing packets.

![A Wirehair broadcast sends source and repair packets across a lossy network](docs/charts/wirehair_fountain_demo.gif)

[Quick start](#quick-start) · [C and C++ guide](docs/USAGE.md) · [Work it out by hand](codec_details.md) · [SIMD](simd_details.md) · [Benchmarks](BENCHMARKS.md) · [Math](math.md)

## How does one repair help different receivers?

Think of each packet as an equation. If you know `A` and receive `A ⊕ B`, XOR out `A` to get `B`. Someone who already has `B` can use that same packet to recover `A`.

Wirehair first mixes the message into intermediate blocks. A repair XORs just **six** of those blocks for up to 1,024 originals, or **five** for larger messages. Both peers use the packet ID and shared settings to pick the same blocks.

The receiver solves easy equations first. When that stalls, 32 or 48 weighted checks help separate the remaining unknowns. [Recover two lost packets by hand](codec_details.md) and see the actual bytes Wirehair sends for the same example.

## When can I stop sending?

Split one message into `K` source packets. A receiver that gets all `K` originals is done. Otherwise, it can finish as soon as the repairs supply enough independent equations.

**A receiver can stop on `WirehairV3_Success`** from `push_packet` or `try_decode`. Start repairs at ID `K`. On `WirehairV3_NeedMore`, send the next unused repair ID. With four originals, if you've sent 4 and 5, send **6** next. Repeating an ID adds no equation. For a broadcast without feedback, the sender chooses a repair budget.

The decoder has **`K + 16` packet slots** by default, including reservations. On `WirehairV3_PoolFull`, commit or abort outstanding reservations and call `try_decode`. If the pool is still full and the solve needs more packets, [initialize a larger decoder](docs/USAGE.md#how-much-storage-is-available) and replay the verified packets.

The [seed table](docs/math/01-fountain-model-and-precode.md#which-losses-does-seed-zero-cover) records the certification for the default `WHV3K002` profile with **seed 0**. If you keep all other originals, repair `K` covers any one loss and consecutive repairs `K` and `K + 1` cover any two. Some sizes have stronger coverage. Arbitrary sets of `K` IDs can still fall short.

The [Lean proofs](proofs/wirehair_v3_bounds/README.md) establish algebraic properties of the solver and fields. The [regression tests](test/Wh3Test.cpp) exercise packet patterns in the implementation. Neither establishes the seed table's coverage.

| Parameter | Limits |
| --- | --- |
| Source packets per message | `K = 2–262,144` |
| Nominal payload | `S = 7 bytes–64 MiB`, subject to available memory |
| Original IDs | `0` through `K − 1`. The last original carries 1 to `S` bytes. |
| Repair IDs | `K` through `4,294,967,295`. Each repair carries `S` bytes. |

Wirehair works on a finite message. For live data, choose chunks you can afford to buffer. Smaller chunks let you start recovery sooner, while larger chunks spread setup costs over more data.

Your transport identifies each message, carries the descriptor and packet IDs, checks integrity and decides how to pace repairs. Wirehair adds no packet header or checksum.

## Quick start

Build from the repository root with CMake 3.15 or later, a C compiler and a C++20 compiler. The default native build includes tests and a static library.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --parallel
(cd build && ctest -C Release --output-on-failure)
```

Save this as `example.cpp`. It drops originals 1 and 2 from a four-packet message and checks all 32 recovered bytes.

The encoder and decoder share a descriptor here. Across a network, [serialize the descriptor](docs/USAGE.md#what-goes-on-the-wire) for the receiver.

```cpp
#include <wirehair/wirehair.hpp>
#include <array>
#include <cstdio>
#include <cstring>

int main() {
    std::array<uint8_t, 32> message{};
    message[0] = 0x11;
    message[8] = 0x22;
    message[16] = 0x37;
    message[24] = 0x44;

    wirehair::Descriptor desc{};
    if (wirehair_v3_descriptor_init(&desc, WIREHAIR_V3_PROFILE_DEFAULT,
                                    message.size(), 8, 0) != WirehairV3_Success)
        return 1;

    wirehair::Encoder sender;
    wirehair::Decoder receiver;
    if (sender.init(desc, message) != WirehairV3_Success ||
        receiver.init(desc) != WirehairV3_Success)
        return 1;

    std::array<uint8_t, 8> packet{};
    for (uint32_t id : {0u, 3u, 4u, 5u}) {
        uint32_t bytes = 0;
        if (sender.emit_packet(id, packet, &bytes) != WirehairV3_Success)
            return 1;
        auto result = receiver.push_packet(id, {packet.data(), bytes});
        if (result == WirehairV3_Success) break;
        if (result != WirehairV3_NeedMore) return 1;
    }

    wirehair::View recovered;
    if (receiver.message_view(recovered) != WirehairV3_Success ||
        recovered.size() != message.size() ||
        std::memcmp(recovered.data(), message.data(), message.size()) != 0)
        return 1;
    std::printf("Recovered %zu bytes\n", recovered.size());
}
```

With the default single-configuration build on Linux or macOS, run

```sh
c++ -std=c++20 -Iinclude example.cpp build/libwirehair.a -pthread -o example
./example
```

You should see `Recovered 32 bytes`. The view borrows the decoder's storage. Copy it before destroying or reinitializing the decoder if you need to keep the data.

## How fast is it?

On one AMD Ryzen Threadripper 9980X core with 1,408-byte payloads and a 50% target loss rate, the [comparison run](results/wh3_vs_raptorq_9980x.csv) measured these rates in GB/s of original message data. Encoding includes setup and repair generation. Decoding includes packet ingestion.

| Sources | Wirehair encode / decode | nanorq encode / decode | Rust raptorq encode / decode |
| ---: | ---: | ---: | ---: |
| 64 | 3.74 / 3.08 | 3.24 / 3.18 | 1.58 / 1.66 |
| 1,024 | 5.44 / 5.16 | 2.34 / 2.12 | 1.20 / 1.17 |

![Single-core Wirehair and RaptorQ throughput and decoder memory measurements](docs/charts/wh3_vs_raptorq.png)

Packet size, cache capacity and the number of workers all matter. See [benchmarks and memory costs](BENCHMARKS.md) for the test conditions, larger blocks and separate results for reusable plans.

## Where do I start integrating?

Wirehair selects SIMD kernels at runtime on supported x86-64 and AArch64 machines. The web build offers scalar and SIMD128 modules. All of them send the same packet bytes for the same message, descriptor and ID.

The [C99 API](include/wirehair/wirehair_v3.h) works in caller-provided memory. The [C++20 wrapper](include/wirehair/wirehair.hpp) allocates aligned storage at initialization. The native codec does no heap allocation while emitting or decoding packets.

| I want to… | Start here |
| --- | --- |
| Receive directly into decoder storage, batch repairs or reuse a plan | [Integration guide](docs/USAGE.md) |
| Use another language | [Rust](bindings/rust/README.md) · [Go](bindings/go/README.md) · [Python](bindings/python/README.md) · [WebAssembly and JavaScript](bindings/wasm/wirehair.d.ts) |
| Build for Apple platforms, Android or the web | [Platform builds](docs/USAGE.md#how-do-i-build-for-my-platform) |
| Understand the algorithm | [Scalar walkthrough](codec_details.md) · [SIMD, memory and threads](simd_details.md) |
| Check a derivation | [Math overview](math.md) · [Detailed chapters](math_details.md) · [Lean proofs and their scope](proofs/wirehair_v3_bounds/README.md) |

## Credits and license

[Christopher A. Taylor](mailto:mrcatid@gmail.com) created and maintains Wirehair. The [math chapters and references](math_details.md#references-and-credits) credit the work on fountain codes, binary elimination, sampling and finite fields behind the implementation. AI tools, including Google Gemini and OpenAI models, assisted with algorithm exploration, proof search and benchmarking.

For related work see the [paper on fountain codes and distributed storage](docs/papers/01_block_tower_storage_fec.pdf) ([source](docs/papers/01_block_tower_storage_fec.tex), [TDCommons](https://www.tdcommons.org/dpubs_series/14269), [Zenodo](https://doi.org/10.5281/zenodo.25497474)) and the [December 2026 addendum](https://doi.org/10.5281/zenodo.25765389) ([TDCommons #14576](https://www.tdcommons.org/dpubs_series/14576)).

[BSD-3-Clause codec license](LICENSE) · [Apache-2.0 proof license](proofs/wirehair_v3_bounds/LICENSE) · [Patent grant and non-assertion pledge](PATENTS.md)
