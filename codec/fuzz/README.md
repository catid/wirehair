# What do Wirehair’s codec regression tests cover?

Two executables check the [C API](../../include/wirehair/wirehair_v3.h) and its [C++ wrapper](../../include/wirehair/wirehair.hpp). One follows a message through the codec. The other checks the limits of individual calls.

| CMake target | What it checks |
| --- | --- |
| [`wirehair_v3_stateful_fuzz`](V3StatefulFuzz.cpp) | Descriptor round trips, plan reuse, repair batches, duplicate handling, reservations, decoder progress and the recovered message |
| [`wirehair_v3_boundary_fuzz`](V3BoundaryFuzz.cpp) | Sizes, option combinations, alignment, overlapping buffers, packet ID limits and reuse of an arena |

For example, a wrong-length commit consumes its reservation. A later valid packet needs a fresh reservation. The [integration guide](../../docs/USAGE.md#how-do-i-receive-directly-into-the-decoder) describes the application contract behind these checks.

## How do I run the registered tests?

From the repository root, use a native build with `BUILD_TESTS=ON`.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTS=ON
cmake --build build --config Release --parallel \
  --target wirehair_v3_stateful_fuzz wirehair_v3_boundary_fuzz
(cd build && ctest -C Release -L fuzz --output-on-failure)
```

The [driver](Wh3FuzzDriver.cpp) reads the eight files listed in the [corpus manifest](corpus/v3_stateful/manifest.txt). The [reference vectors](../../test/vectors/wirehair_v3_reference_vectors.json) are a separate record of packet sequences and expected outcomes.

| Registered CTest | Deterministic mutations after the fixed inputs | Seed |
| --- | ---: | --- |
| `wirehair_v3_stateful_fuzz_test` | 2,000 | `0x574856334b303031` |
| `wirehair_v3_boundary_fuzz_test` | 4,000 | `0x57485633424e4431` |

Each registered run has a 55-second driver budget and a 60-second CTest timeout. The [CMake configuration](../../CMakeLists.txt) puts preserved inputs under `Testing/Temporary/wh3-fuzz-artifacts` in the build directory.

## Why might CTest list neither test?

`WIREHAIR_ENABLE_LIBFUZZER=ON` selects Clang's libFuzzer entry point in place of the standalone driver. CMake leaves these two deterministic tests unregistered in that build. See the [CI guide](../../ci/README.md) for the ordinary and sanitizer builds.
