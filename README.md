# <img src="docs/logo.svg" alt="Wirehair logo" width="64" height="64" align="absmiddle"> Wirehair

**Broadcast one repair stream to receivers with different losses.** Wirehair is a rateless fountain code. Generate another repair whenever a receiver needs more data, without tracking which packets each one missed.

![Source and repair packets cross a lossy network](docs/charts/wirehair_fountain_demo.gif)

## Why Wirehair?

- **Share repairs.** If a repair carries `A ⊕ B`, a receiver with `A` can recover `B` and a receiver with `B` can recover `A`. Wirehair applies this idea to intermediate blocks.
- **Stop on success.** With `K` originals, start repairs at ID `K`. Stop when `push_packet` or `try_decode` returns `WirehairV3_Success`. If the solve needs more data, send the next unused repair ID.
- **Reuse a plan.** Amortize setup across messages with the same profile, source count and seed, up to 262,144 sources.
- **Use it commercially.** The BSD-3-Clause codec comes with the author’s [royalty-free patent grant](PATENTS.md).

![Single-core Wirehair and RaptorQ throughput and decoder memory measurements](docs/charts/wh3_vs_raptorq.png)

At 1,024 sources and 50% target loss, Wirehair decoded **5.16 GB/s** of original data, nanorq 2.12 and Rust raptorq 1.17. At 64 sources nanorq led 3.18 to 3.08 GB/s. The comparison used 1,408-byte packets on one Threadripper 9980X core.

[Quick start](#quick-start) · [Integration guides](#integrate-and-learn-more) · [PurrFEC](https://purrfec.com)

## Quick start

[Try it in your browser](https://purrfec.com/demo/) or build the native example below. The CPU codec needs no third-party libraries.

Build from the repository root with CMake 3.15 or later, a C99 compiler and a C++20 compiler. The default native build includes tests and a static library.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --parallel
(cd build && ctest -C Release --output-on-failure)
```

Save this as `example.cpp`. It drops originals 1 and 2 from a four-packet message and checks all 32 recovered bytes.

Send the descriptor and packet IDs with your own framing and integrity checks.

<details>
<summary>Show the complete C++20 example</summary>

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

</details>

With the default single-configuration build on Linux or macOS, run

```sh
c++ -std=c++20 -Iinclude example.cpp build/libwirehair.a -pthread -o example
./example
```

You should see `Recovered 32 bytes`. The view borrows the decoder's storage; copy it before destroying or reinitializing the decoder if you need to keep the data. In C, supply 64-byte-aligned arenas up front (the C++ wrappers allocate once at `init`), so emitting and decoding packets make no heap allocations.

## Integrate and learn more

| Guide | What it covers |
| --- | --- |
| [Usage](docs/USAGE.md) | C99 and C++20, receive slots, reusable plans and WebAssembly |
| [Python](bindings/python/README.md) · [Rust](bindings/rust/README.md) · [Go](bindings/go/README.md) | Binding examples and installation |
| [Benchmarks](BENCHMARKS.md) | Throughput, memory and test conditions |
| [SIMD](simd_details.md) | Runtime x86 and Arm SIMD, opt-in WebAssembly Relaxed SIMD |
| [Math](math.md) | 18 Lean 4 theorems on fields and the solver |

## Credits and license

Christopher A. Taylor created and maintains Wirehair. AI tools, including Google Gemini and OpenAI models, assisted with algorithm exploration, proof search and benchmarking.

[BSD-3-Clause codec license](LICENSE) · [Apache-2.0 proof license](proofs/wirehair_v3_bounds/LICENSE)
