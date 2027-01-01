# How to run Wirehair’s CI checks locally

Run these commands from the repository root. [`run_ci.py`](run_ci.py) drives native builds, tests and package checks, while [`run_portability.py`](run_portability.py) handles other target architectures. Use `--help` after a subcommand to inspect its options.

## What can I check without building?

```sh
python3 -B ci/run_ci.py data-integrity
python3 -B -m unittest ci/test_run_ci.py ci/test_run_portability.py
```

`data-integrity` runs the [ISA auditor](../scripts/audit_isa.py) and [performance checker](../scripts/verify_perf_gates.py) self-tests, then checks the codec source. It doesn't measure throughput. The second command tests the Python drivers themselves.

## What do the burst and stack tests cover?

CTest runs [`test_wh3_cyclic_burst`](../test/Wh3CyclicBurstTest.cpp) with 200 originals and 312 repairs of 64 bytes each, using seed 1. For each circular starting position it drops 302 consecutive packets and commits the 210 survivors. All 512 starts must recover the original message with at most 65 inactive columns.

On Linux and macOS the [unsanitized pthread stack probe](../test/Wh3Test.cpp) checks the available minimums from `sysconf(_SC_THREAD_STACK_MIN)` and `PTHREAD_STACK_MIN`. It raises the requested size to at least each applicable minimum plus 64 KiB and rounds up to a system page. This sets the test thread's stack size. Applications provide their own executor stacks.

## How do I verify an installed library?

This Linux example uses GCC, Ninja and a shared Release build. The driver builds the library, runs CTest, installs into a private prefix and builds a consumer of that installation.

```sh
python3 -B ci/run_ci.py matrix --linkage shared --strict --repository-gates \
  --build-dir build/ci-gcc-shared --install-dir build/install-gcc-shared \
  --generator Ninja --cmake-arg=-DCMAKE_C_COMPILER=gcc \
  --cmake-arg=-DCMAKE_CXX_COMPILER=g++ \
  --cmake-arg=-DCMAKE_EXPORT_COMPILE_COMMANDS=ON
python3 -B scripts/audit_isa.py --build-dir build/ci-gcc-shared --require-shared
```

`--strict` treats compiler warnings as errors. `--repository-gates` requires shared linkage and includes the Python driver tests and the nested `ci-once` CTests. Other matrix runs skip that label.

Use different build and install directories for different compilers or linkages.

The separate audit checks compiled objects, compiler flags and the shared library's 26 [public exports](../abi/wirehair.map). `--tool-smoke` on a matrix run adds one small `wh3_bench` invocation. See [benchmarks](../BENCHMARKS.md) for the meaning of its metrics.

<details>
<summary>Which tests run under sanitizers?</summary>

```sh
python3 -B ci/run_ci.py sanitizer --config Debug --generator Ninja \
  --cmake-arg=-DCMAKE_C_COMPILER=clang --cmake-arg=-DCMAKE_CXX_COMPILER=clang++
python3 -B ci/run_ci.py tsan --config Debug --generator Ninja \
  --cmake-arg=-DCMAKE_C_COMPILER=gcc --cmake-arg=-DCMAKE_CXX_COMPILER=g++
```

`sanitizer` builds with AddressSanitizer and UndefinedBehaviorSanitizer and runs CTest excluding `ci-once`. `tsan` builds and runs only `test_wh3` and `test_wh3_surplus_prevalidate`. CMake selects the shorter `--fast` suite for `test_wh3` under ThreadSanitizer.

</details>

## Where do the other checks run?

| Check | Entry point |
| --- | --- |
| Linux ARM64 and Intel 32-bit | `run_portability.py native-arm64` or `cross --target i686` |
| Other cross builds | `run_portability.py cross --target s390x` or `cross --target riscv64` |
| Apple silicon | `run_portability.py macos-arm64` |
| Linux x86 feature selection under QEMU | `run_ci.py qemu` runs the C consumer on Conroe with and without SSSE3, then Haswell |
| Windows cross build | `run_ci.py mingw` |
| Longer deterministic checks | `run_ci.py scheduled` runs `test_wh3` and the stateful [codec test](../codec/fuzz/README.md) |

See [continuous integration](../.github/workflows/ci.yml) for compilers and binding tests, [scheduled checks](../.github/workflows/scheduled.yml) for cross toolchains and [Lean checks](../.github/workflows/lean-proofs.yml) for the separate [proof package](../proofs/wirehair_v3_bounds/README.md).
