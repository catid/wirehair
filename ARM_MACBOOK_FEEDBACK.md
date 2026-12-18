# Apple Silicon (ARM64 macOS) Optimization & Porting Feedback (`arm/macbook`)

This document summarizes the Darwin/Mach-O fixes, ARM64 NEON / `PMULL` / `FEAT_SHA3` optimizations, dual-machine verification results, before/after locked benchmarks, negative experiments to avoid, and the prioritized roadmap for the next engineering swarm working on Wirehair (`V1`, `V2`, `K6`, and `V3`).

---

## 1. Hardware, OS, Toolchain & Runtime ISA Dispatch

### Test Machines
| Machine | SoC & Core Topology | Unified Memory | Cache / VM Geometry | OS & Toolchain |
|---|---|---|---|---|
| **Local (`M5 Max`)** | Apple M5 Max (`18` cores = `6` Super + `12` Performance) | `128 GB` | `128 B` coherence line, `16 KiB` VM page | macOS `27.2.1` (`arm64`), Apple Clang C++20 + Ninja |
| **Remote (`scenefit`, `M4 Max`)** | Apple M4 Max (`16` cores = `12` Performance + `4` Efficiency) | `64 GB` | `128 B` coherence line, `16 KiB` VM page | macOS `26.5.2` (`arm64`), Apple Clang C++20 + Ninja |

### Verified Runtime SIMD / ISA Paths (Zero Unintended Scalar Fallbacks)
1. **Wirehair V3 (`codec/v3/`)**:
   - Runtime probe `sysctlbyname("hw.optional.arm.FEAT_PMULL", ...)` selects **`NEON_PMULL`** (`wirehair_v3_active_isa_name(WirehairV3Isa_Auto) == "NEON_PMULL"`).
   - `wirehair_v3_available_isa_mask() == 0x7` (`Scalar | NEON | NEON_PMULL`); all 3 live kernel tables are cross-tested bit-exact across 21 regime boundaries and 11 mined rare-failure witnesses in `test_wh3`.
2. **Wirehair V1 & V2 (`gf256.cpp`)**:
   - `CpuHasNeon = true` (`__aarch64__`) plus new runtime `CpuHasNeonSha3 = true` via `sysctlbyname("hw.optional.arm.FEAT_SHA3", ...)` (`= 1` on both M5 Max and M4 Max; `getauxval(AT_HWCAP) & (1UL << 17)` on Linux `aarch64`).
   - Dispatches isolated `__attribute__((target("+sha3")))` 3-input `eor3.16b` kernels while keeping baseline objects strictly ARMv8.0-A clean when `FEAT_SHA3` is absent.
   - **Eliminated 3 unintended ARM64 scalar fallbacks**:
     - `gf256_mulset_multi_mem` (previously fell through `#if defined(GF256_TRY_AVX2)` straight to a 1-byte scalar lookup-table loop on ARM64; now dispatches 128 B / 8-vector NEON and NEON+`eor3` kernels).
     - `gf256_memswap` (previously scalar 8-byte `uint64_t` loop on ARM64; now 64 B / 4-vector NEON swap).
     - `gf256_xor_multi_generic` (previously scalar `uint64_t` pair loop for count `> 16` on ARM64; now 64 B NEON / NEON+`eor3` multi-source sweep).
3. **Wirehair K=6 Small-K Payload (`codec/WirehairK6Payload.inc`)**:
   - Previously only accelerated on x86 `GFNI+AVX512BW` and `SSSE3`, falling back to scalar `GF256_MUL_TABLE` loads on ARM64.
   - Now dispatches guard-page-safe `ApplyNeon64` (`vmull_p8` polynomial multiply + 16 B register `vqtbl1q_u8` mod-`0x14D` reduction), touching `0 B` of the `64 KiB` `GF256_MUL_TABLE`.

---

## 2. Commit 1 (`e3a415a`) Summary & Verification Status

### Code, Kernel, Solver & Tooling Changes (`16 files, +1255 / -238`)
- **`codec/v3/wh3_pencil_solver.cpp`**:
  - **ARM NEON `OPT-02` Composed-Panel Crossover (`comp_k_lim = 64u`)**: On x86 `GFNI`, hardware `vgf2p8affineqb` executes $`8 \times 8`$ binary matrix-vector products in 1 instruction, making dense `composed_Z_panels` profitable up to `K <= 1024`. On ARM64 NEON, each `8x64` slice uses two `vqtbl1q_u8` nibble lookups; capping `comp_k_lim` to `64u` on `NEON`/`NEON_PMULL` preserves composed panels at `K <= 64` (where `k_blk = 8` matches `m3_blk = 6`) while switching `K = 256..1024` to sparse 4-XOR Pass-1 peeling + L1D-resident `R_lut32`, yielding a **1.85x–2.15x encoder speedup at `K = 1024`**.
  - **128 B Cache-Line Decoder Strip Staging & DTLB-Tiled Non-Temporal Output (`dec_strip_grp = 4`)**: Enabled `choose_decoder_strip_group() == 4u` (`2` solved + `2` staged 64 B strips = **128 B full Apple Silicon coherence line per packet** via `staged_dec_ptrs`) with 32-packet L1-DTLB tiled output emission for `k > 64, num_strips_64 >= 256` (`block_bytes >= 16 KiB`, `max_strip_workers <= 2`), plus `WH3_EMIT_FLAG_STREAM_NT` (`stnp`) when total block size exceeds `32 MiB`. Eliminates 64 KiB power-of-2 L1D/DTLB set aliasing at `S = 65536`, delivering a **2.05x–2.08x `TryDec` speedup** at `K = 4096..16384` on M5 Max (**1.52x–1.56x** on M4 Max).
- **`codec/v3/kernels/wh3_kernels_neon.cpp`**:
  - Rewrote `neon_transpose_8x16_slice` using baseline ARMv8.0-A `vbslq_u8` (`BSL`/`BIT`) for `S = 1, 2` and `vsliq_n_u8` / `vsriq_n_u8` (`SLI`/`SRI`) for `S = 4`, cutting critical-path latency from `15` cycles to `5` cycles and ALU instructions from `72` to `40` per 16 B slice (`0` Q-register spills).
  - Tree-reduced `tbl_lo ^ tbl_hi` in `neon_panel_matvec_t` (`aa = neon_xor128(aa, neon_xor128(tbl_lo, tbl_hi))`), halving loop-carried accumulator latency while keeping `neon_xor128` inline-asm barriers intact (`0` Q-register spills).
  - Implemented ARMv8.0-A non-temporal `strip64_store_nt` (`stnp` pairs when 16 B-aligned + `dmb ishst` completion fence) and 2x-unrolled `deg == 5` fast paths in `neon_emit_sparse_64_impl`.
- **`gf256.cpp` & `codec/WirehairK6Payload.inc`**:
  - Added runtime `FEAT_SHA3` detection + `+sha3` `eor3.16b` kernels; vectorized `gf256_mulset_multi_mem` (128 B / 8-vector unroll), `gf256_memswap`, and `gf256_xor_multi_generic`; unrolled `gf256_add2_mem`, `gf256_xor_multi_fixed` (`3..16`), `gf256_mul_mem`, `gf256_muladd_mem`, and `gf256_muladd_multi_mem` to 64 B (4 independent `uint8x16_t` chains) and removed redundant post-`vshrq_n_u8(x, 4)` mask instructions; added `ApplyNeon64` in `WirehairK6Payload.inc`.
- **Darwin / Mach-O Build, ABI & CTest Fixes**:
  - Guarded Linux-only helpers under `#if defined(__linux__)` in `bench/Wh2Public{BorrowedCurrentVsWh1R1,AaCalibrationR0,PageAaR0}.cpp` (`0` warnings under `-DWIREHAIR_STRICT_WARNINGS=ON` / `-Wall -Wextra -Wpedantic -Werror` across all `271` targets).
  - Fixed `Audited63TWorkerPool` worker startup `entry_sp` barrier and multi-task worker dispatch race in `test/Wh3Test.cpp`.
  - Fixed `peel_avalanche_small_stack` on Darwin 16 KiB pages via guard-paged `mmap` (`PROT_NONE`) + `pthread_attr_setstack` exact `65,536 B` stack in `test/PeelAvalancheTest.cpp`.
  - Enabled `k6_payload_test` (`403,000+` guard-paged cases) and added Mach-O `libwirehair.dylib` `nm -gU -P` exact 77-symbol ABI audit (`macho_public_exports`) in `CMakeLists.txt`, `test/cmake/CheckElfExports.cmake`, and `test/package/RunPackageE2E.cmake` while preserving ELF paths verbatim.
  - Gated Linux-only `/proc`, `O_TMPFILE`, `sched_setaffinity`, `RDPRU`, and `RLIMIT_AS` (`ulimit -v`) CTests cleanly on `CMAKE_SYSTEM_NAME STREQUAL "Linux"` / `NOT APPLE`; added `--isa neon_pmull` to `bench/Wh3Bench.cpp`.

### Verification Matrix (Independently Re-Verified on Both Machines)
- **Strict Build (`-DBUILD_TESTS=ON -DWIREHAIR_BUILD_BENCHMARKS=ON -DWIREHAIR_BUILD_BOTH=ON -DWIREHAIR_STRICT_WARNINGS=ON`)**: `271/271` targets built with **`0` warnings / `0` errors** on M5 Max & `scenefit` M4 Max.
- **Full CTest (`ctest --test-dir build --output-on-failure -j4`)**:
  - **Local Apple M5 Max**: **`90/90` PASS (`100%`)** (baseline was `80/91`, `11` failures).
  - **Remote `scenefit` Apple M4 Max**: **`90/90` PASS (`100%`)** (baseline was `79/91`, `12` failures).
- **ISA Isolation & Spill Audit (`python3 -B scripts/audit_isa.py --build-dir build --require-shared`)**: **PASS** on both machines (`6` `codec/v3` TUs, `0` ISA leaks, `0` Q-register spills, `0` `.init_array`/COMDAT/weak-FUNC, `53 WIREHAIR_2.0 + 24 WIREHAIR_3.0 = 77` dylib exports).
- **Performance & Source Invariant Gates (`python3 -B scripts/verify_perf_gates.py --check-source .`)**: **PASS** on both machines (`13` `codec/v3/` files, `17` indirect kernel slots, `0` regressions, frozen SHA-256 calibration files untouched).
- **Language Bindings (`bindings/{rust,go,python}` on M5 Max)**:
  - **Rust** (`cargo test --release -j4`): **`11/11` unit + `1/1` doctest PASS**.
  - **Go** (`./build_native.sh && go test -count=1 -v ./...`): **`10/10` PASS**.
  - **Python** (`python3 setup.py build_ext --inplace && python3 -m unittest discover -s tests -v`): **`17/17` PASS**.

---

## 3. Locked Before vs. After Benchmark Results (`/tmp/purrfec_bench.lock`)

All runs executed exclusively under `/tmp/purrfec_bench.lock` with `wh3_bench` (`Loss = 50%`, `ExtraCap = 32`, `ISA = NEON_PMULL` unless noted; all throughput values in **GB/s**).

### A. Local Apple M5 Max

#### `1T, S = 1408 B, Loss = 50%` (`ISA = NEON_PMULL`)
| Reg | K | ColdE Before -> After | WarmE Before -> After | WPrep Before -> After | EmitB Before -> After | TryDec Before -> After | FulDec Before -> After | WH2 Enc/Dec Before -> After | WH1 Enc/Dec Before -> After | Gate Before -> After |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| Pc16 | 64 | 1.22 -> **1.33** (+9%) | 1.54 -> **1.71** (+11%) | 1.62 -> **1.80** (+11%) | 14.23 -> **14.32** (+1%) | 1.11 -> **1.24** (+12%) | 1.08 -> **1.19** (+10%) | 1.27/1.18 -> **1.58/1.47** (+24%) | 2.82/1.26 -> **2.99/1.28** | FAIL -> FAIL |
| Pc16 | 256 | 1.84 -> **2.15** (+17%) | 2.30 -> **2.71** (+18%) | 2.45 -> **2.92** (+19%) | 15.37 -> **15.82** (+3%) | 2.15 -> **2.26** (+5%) | 2.02 -> **2.12** (+5%) | 1.34/1.26 -> **1.62/1.51** (+21%) | 2.72/1.22 -> 2.68/1.20 | FAIL -> FAIL (`1.01x/1.49x`) |
| Pc16 | 1024 | 1.73 -> **2.90** (+68%) | 2.13 -> **3.94** (+85%) | 2.29 -> **4.52** (+97%) | 13.37 -> **13.42** | 2.99 -> **3.06** (+2%) | 2.74 -> **2.81** (+3%) | 1.68/1.61 -> **1.89/1.80** (+12%) | 2.41/1.18 -> **2.61/1.22** | FAIL -> **WIN** (`1.51x/1.70x`) |
| Pc16 | 4096 | 2.39 -> **2.44** (+2%) | 3.22 -> **3.31** (+3%) | 3.80 -> **3.84** (+1%) | 11.27 -> **13.31** (+18%) | 2.49 -> **2.58** (+4%) | 2.28 -> **2.36** (+4%) | 1.58/1.54 -> **1.72/1.70** (+10%) | 1.83/1.00 -> **1.90/0.97** | WIN -> **WIN** (`1.74x/1.52x`) |
| Pc16 | 16384 | 1.86 -> 1.81 | 2.53 -> 2.34 | 3.36 -> 3.19 | 5.64 -> 5.05 | 1.85 -> 1.76 | 1.71 -> 1.63 | 1.12/1.04 -> 1.11/1.01 | 0.93/0.64 -> 0.89/0.61 | WIN -> **WIN** (`2.11x/1.75x`) |
| Pc32 | 60000 | 1.57 -> 1.52 | 1.95 -> 1.90 | 2.66 -> 2.57 | 3.93 -> 3.70 | 1.39 -> 1.37 | 1.31 -> 1.29 | 0.87/0.81 -> 0.83/0.78 | 0.66/0.49 -> 0.61/0.48 | WIN -> **WIN** (`2.29x/1.77x`) |
| Pc32 | 65536 | 1.55 -> 1.49 | 1.92 -> 1.89 | 2.60 -> 2.57 | 3.70 -> 3.44 | 1.36 -> 1.33 | 1.28 -> 1.25 | N/A | N/A | INFO |
| Pc32 | 262144 | 0.85 -> 0.79 | 1.07 -> 1.02 | 1.36 -> 1.30 | 2.53 -> 2.41 | 0.72 -> 0.70 | 0.70 -> 0.68 | N/A | N/A | INFO |

#### `8T, S = 1408 B, Loss = 50%` (`ISA = NEON_PMULL`)
| Reg | K | ColdE Before -> After | WarmE Before -> After | WPrep Before -> After | EmitB Before -> After | TryDec Before -> After | FulDec Before -> After |
|---|---:|---:|---:|---:|---:|---:|---:|
| Pc16 | 64 | 2.17 -> **2.62** (+21%) | 4.92 -> **5.46** (+11%) | 5.75 -> **6.53** (+14%) | 25.45 -> **30.45** (+20%) | 1.96 -> **2.45** (+25%) | 1.75 -> **2.18** (+25%) |
| Pc16 | 256 | 3.33 -> **4.96** (+49%) | 7.17 -> **9.65** (+35%) | 8.64 -> **11.32** (+31%) | 37.13 -> **51.49** (+39%) | 3.77 -> **4.97** (+32%) | 3.14 -> **4.23** (+35%) |
| Pc16 | 1024 | 4.56 -> **7.66** (+68%) | 8.65 -> **16.06** (+86%) | 9.56 -> **19.52** (+104%) | 43.15 -> **43.47** (+1%) | 6.18 -> **6.86** (+11%) | 5.13 -> **5.44** (+6%) |
| Pc16 | 4096 | 5.54 -> **5.58** (+1%) | 12.28 -> **12.51** (+2%) | 14.39 -> 14.19 | 43.62 -> 43.55 | 5.60 -> 5.54 | 4.60 -> **4.60** |
| Pc16 | 16384 | 4.89 -> 4.85 | 8.82 -> 8.79 | 10.79 -> 10.60 | 25.23 -> **27.12** (+7%) | 5.49 -> **5.49** | 4.34 -> 4.31 |
| Pc32 | 60000 | 3.32 -> 2.97 | 4.85 -> 4.30 | 5.76 -> 5.17 | 16.34 -> 14.83 | 3.57 -> 3.22 | 3.06 -> 2.74 |
| Pc32 | 65536 | 3.20 -> 2.75 | 4.66 -> 4.16 | 5.54 -> 4.88 | 14.49 -> 12.22 | 3.35 -> 3.06 | 2.89 -> 2.67 |
| Pc32 | 262144 | 1.87 -> 1.71 | 3.36 -> 3.13 | 3.93 -> 3.68 | 11.14 -> 11.13 | 1.88 -> 1.74 | 1.73 -> 1.60 |

#### `1T, S = 65536 B, Loss = 50%` (`ISA = NEON_PMULL`)
| Reg | K | ColdE Before -> After | WarmE Before -> After | WPrep Before -> After | EmitB Before -> After | TryDec Before -> After | FulDec Before -> After | WH2 Enc/Dec Before -> After | Gate Before -> After |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| Pc16 | 64 | 1.34 -> **1.37** (+2%) | 1.35 -> **1.37** (+1%) | 1.51 -> **1.53** (+1%) | 6.65 -> 6.28 | 1.32 -> **1.36** (+3%) | 1.28 -> **1.32** (+3%) | 1.28/1.21 -> **1.37/1.33** (+9%) | FAIL -> FAIL |
| Pc16 | 256 | 1.78 -> **1.90** (+7%) | 1.78 -> **1.91** (+7%) | 2.10 -> **2.28** (+9%) | 6.04 -> 5.86 | 1.60 -> **2.08** (+30%) | 1.55 -> **2.00** (+29%) | 1.21/1.17 -> **1.25/1.21** (+3%) | FAIL -> FAIL |
| Pc16 | 1024 | 1.56 -> **2.25** (+44%) | 1.57 -> **2.34** (+49%) | 1.84 -> **3.02** (+64%) | 5.55 -> 5.36 | 2.79 -> **3.12** (+12%) | 2.64 -> **2.89** (+9%) | 1.63/1.54 -> **1.66/1.51** | FAIL -> **WIN** (`1.06x/2.06x`) |
| Pc16 | 4096 | 2.18 -> **2.38** (+9%) | 2.20 -> **2.40** (+9%) | 2.78 -> **3.02** (+9%) | 5.30 -> **5.83** (+10%) | 1.48 -> **3.04** (+105%) | 1.44 -> **2.86** (+99%) | 1.92/1.82 -> **2.15/2.02** (+12%) | FAIL -> **WIN** (`1.02x/1.50x`) |
| Pc16 | 16384 | 2.37 -> **2.46** (+4%) | 2.34 -> **2.47** (+6%) | 3.12 -> **3.25** (+4%) | 4.71 -> **5.08** (+8%) | 1.48 -> **3.08** (+108%) | 1.43 -> **2.88** (+101%) | 1.90/1.77 -> **2.36/2.20** (+24%) | FAIL -> **WIN** (`1.05x/1.40x`) |

---

### B. Remote `scenefit` Apple M4 Max

#### `1T, S = 1408 B, Loss = 50%` (`ISA = NEON_PMULL`)
| Reg | K | ColdE Before -> After | WarmE Before -> After | WPrep Before -> After | EmitB Before -> After | TryDec Before -> After | FulDec Before -> After | WH2 Enc/Dec Before -> After | WH1 Enc/Dec Before -> After | Gate Before -> After |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| Pc16 | 64 | 1.10 -> **1.39** (+26%) | 1.38 -> **1.78** (+29%) | 1.45 -> **1.88** (+30%) | 12.15 -> **14.04** (+16%) | 1.01 -> **1.30** (+29%) | 0.98 -> **1.25** (+28%) | 1.12/1.04 -> **1.61/1.48** (+43%) | 2.58/1.15 -> **3.07/1.36** | FAIL -> FAIL |
| Pc16 | 256 | 1.88 -> **1.94** (+3%) | 2.32 -> **2.44** (+5%) | 2.49 -> **2.65** (+6%) | 15.15 -> 13.50 | 2.18 -> 2.04 | 2.05 -> 1.91 | 1.18/1.10 -> **1.44/1.35** (+22%) | 2.38/1.11 -> **2.44/1.12** | FAIL -> FAIL (`1.00x/1.51x`) |
| Pc16 | 1024 | 1.57 -> **2.92** (+86%) | 1.87 -> **3.76** (+101%) | 2.02 -> **4.34** (+115%) | 11.48 -> **12.25** (+7%) | 2.74 -> **3.12** (+14%) | 2.51 -> **2.85** (+14%) | 1.52/1.43 -> **1.87/1.77** (+23%) | 2.25/1.10 -> **2.44/1.23** | FAIL -> **WIN** (`1.54x/1.76x`) |
| Pc16 | 4096 | 2.20 -> **2.57** (+17%) | 2.95 -> **3.39** (+15%) | 3.37 -> **3.84** (+14%) | 11.26 -> **13.69** (+22%) | 2.17 -> **2.63** (+21%) | 2.01 -> **2.44** (+21%) | 1.29/1.36 -> **1.94/1.86** (+50%/+37%) | 1.42/0.89 -> **2.07/1.11** | WIN -> **WIN** (`1.64x/1.41x`) |
| Pc16 | 16384 | 1.63 -> **2.08** (+28%) | 2.12 -> **2.74** (+29%) | 2.76 -> **3.34** (+21%) | 5.01 -> **8.98** (+79%) | 1.77 -> **2.42** (+37%) | 1.64 -> **2.20** (+34%) | 1.00/0.94 -> **1.22/1.17** (+23%) | 0.90/0.61 -> **1.14/0.76** | WIN -> **WIN** (`2.24x/2.07x`) |
| Pc32 | 60000 | 1.35 -> **1.56** (+16%) | 1.72 -> **1.90** (+10%) | 2.44 -> **2.67** (+9%) | 2.81 -> **3.35** (+19%) | 1.37 -> **1.58** (+15%) | 1.27 -> **1.45** (+14%) | 0.80/0.76 -> 0.75/0.71 | 0.70/0.52 -> 0.70/0.52 | WIN -> **WIN** (`2.54x/2.21x`) |
| Pc32 | 65536 | 1.60 -> 1.56 | 2.01 -> 1.96 | 2.82 -> 2.70 | 3.33 -> **3.51** (+5%) | 1.70 -> 1.60 | 1.56 -> 1.48 | N/A | N/A | INFO |
| Pc32 | 262144 | 0.97 -> **1.05** (+8%) | 1.24 -> **1.37** (+10%) | 1.69 -> **1.91** (+13%) | 2.30 -> **2.51** (+9%) | 0.88 -> 0.87 | 0.84 -> 0.83 | N/A | N/A | INFO |

#### `8T, S = 1408 B, Loss = 50%` (`ISA = NEON_PMULL`)
| Reg | K | ColdE Before -> After | WarmE Before -> After | WPrep Before -> After | EmitB Before -> After | TryDec Before -> After | FulDec Before -> After |
|---|---:|---:|---:|---:|---:|---:|---:|
| Pc16 | 64 | 1.83 -> **2.72** (+49%) | 2.88 -> **6.27** (+118%) | 3.39 -> **8.07** (+138%) | 10.71 -> **22.77** (+113%) | 1.73 -> **2.57** (+49%) | 1.60 -> **2.30** (+44%) |
| Pc16 | 256 | 3.10 -> **5.17** (+67%) | 4.82 -> **12.15** (+152%) | 6.05 -> **15.10** (+150%) | 15.87 -> **39.50** (+149%) | 3.12 -> **5.34** (+71%) | 2.80 -> **4.49** (+60%) |
| Pc16 | 1024 | 3.12 -> **7.93** (+154%) | 4.90 -> **21.91** (+347%) | 5.27 -> **26.54** (+404%) | 23.85 -> **62.69** (+163%) | 4.03 -> **7.67** (+90%) | 3.56 -> **6.12** (+72%) |
| Pc16 | 4096 | 3.94 -> **7.59** (+93%) | 7.61 -> **19.79** (+160%) | 8.97 -> **23.65** (+164%) | 27.82 -> **68.39** (+146%) | 4.20 -> **7.49** (+78%) | 3.67 -> **5.99** (+63%) |
| Pc16 | 16384 | 4.72 -> **6.19** (+31%) | 9.43 -> **14.56** (+54%) | 12.03 -> **17.85** (+48%) | 20.08 -> **45.85** (+128%) | 5.53 -> **7.01** (+27%) | 4.48 -> **5.39** (+20%) |
| Pc32 | 60000 | 3.96 -> **4.04** (+2%) | 6.82 -> **6.88** (+1%) | 8.41 -> 8.05 | 26.49 -> 26.14 | 4.22 -> **4.35** (+3%) | 3.45 -> **3.53** (+2%) |
| Pc32 | 65536 | 4.08 -> 3.94 | 6.94 -> 6.87 | 8.10 -> 8.07 | 26.03 -> 24.79 | 4.32 -> 4.23 | 3.52 -> 3.45 |
| Pc32 | 262144 | 2.35 -> 2.31 | 4.35 -> 4.34 | 5.02 -> **5.02** | 16.51 -> 16.28 | 2.42 -> **2.42** | 2.14 -> **2.14** |

#### `1T, S = 65536 B, Loss = 50%` (`ISA = NEON_PMULL`)
| Reg | K | ColdE Before -> After | WarmE Before -> After | WPrep Before -> After | EmitB Before -> After | TryDec Before -> After | FulDec Before -> After | WH2 Enc/Dec Before -> After | Gate Before -> After |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| Pc16 | 64 | 1.35 -> **1.43** (+6%) | 1.37 -> **1.45** (+6%) | 1.51 -> **1.62** (+7%) | 7.35 -> 6.98 | 1.34 -> **1.44** (+7%) | 1.30 -> **1.40** (+8%) | 1.17/1.11 -> **1.41/1.34** (+21%) | FAIL -> FAIL |
| Pc16 | 256 | 1.88 -> **2.13** (+13%) | 1.92 -> **2.15** (+12%) | 2.21 -> **2.54** (+15%) | 7.29 -> 6.96 | 1.93 -> **2.32** (+20%) | 1.85 -> **2.21** (+19%) | 1.14/1.14 -> **1.17/1.16** (+3%) | FAIL -> FAIL (`0.94x/2.00x`) |
| Pc16 | 1024 | 1.60 -> **2.34** (+46%) | 1.62 -> **2.37** (+46%) | 1.85 -> **2.95** (+59%) | 7.11 -> 6.66 | 2.91 -> **3.15** (+8%) | 2.75 -> **2.95** (+7%) | 1.72/1.61 -> **1.93/1.80** (+12%) | FAIL -> **WIN** (`1.02x/1.75x`) |
| Pc16 | 4096 | 2.35 -> **2.36** | 2.37 -> **2.38** | 2.96 -> **2.98** (+1%) | 5.86 -> 5.85 | 1.90 -> **2.96** (+56%) | 1.83 -> **2.80** (+53%) | 1.89/1.79 -> **2.16/2.06** (+15%) | WIN -> **WIN** (`1.03x/1.44x`) |
| Pc16 | 16384 | 2.31 -> 2.30 | 2.32 -> 2.31 | 3.15 -> 3.12 | 4.52 -> **4.54** | 1.95 -> **2.97** (+52%) | 1.88 -> **2.79** (+48%) | 2.12/2.02 -> **2.37/2.23** (+12%) | FAIL -> FAIL (`0.97x/1.33x` vs boosted WH2) |

#### `NEON` (Baseline AdvSIMD) vs. `NEON_PMULL` Probe (`1T, S = 1408 B`, WarmE / TryDec GB/s)
| Machine | `K = 64` (`NEON` vs `NEON_PMULL`) | `K = 1024` (`NEON` vs `NEON_PMULL`) | `K = 4096` (`NEON` vs `NEON_PMULL`) |
|---|---|---|---|
| **Apple M5 Max** | `1.68 / 1.24` vs `1.71 / 1.24` | `3.94 / 3.14` vs `3.94 / 3.06` | `3.31 / 2.50` vs `3.31 / 2.58` |
| **Apple M4 Max** | `1.75 / 1.30` vs `1.78 / 1.30` | `3.85 / 3.16` vs `3.76 / 3.12` | `3.34 / 2.57` vs `3.39 / 2.63` |

*(Payload strip kernels in V3 are pure binary `GF(2)` XOR + `vqtbl1q_u8` nibble panels; `NEON_PMULL` specifically accelerates `clmul64` polynomial ring algebra during `Pc16`/`Pc32` dense precode factorization.)*

---

## 4. Tested & Reverted Experiments, Dead Ends & Benchmarking Caveats

1. **Do NOT set `comp_k_lim = 0u` globally on ARM NEON**:
   - Disabling `OPT-02` composed panels across *all* `K` boosted `K = 256, 1024` by up to `2.15x`, **but regressed `K = 64` `WarmE` from `1.54 -> 1.24 GB/s` (-19%)**.
   - At `K <= 64`, `k_blk = 8` is almost equal to `m3_blk = 6`, so skipping Pass-1 sparse pivots + `Q_top`/`U_p` pays for the `k_blk` panel matvec. Keep `comp_k_lim = 64u` on ARM NEON unless a hardware `SME2` / `SHA3` panel kernel shifts the crossover higher.
2. **Do NOT emit `eor3` / `xar` / `bcax` inside `wh3_kernels_neon.cpp` or `wh3_kernels_neon_pmull.cpp`**:
   - `scripts/audit_isa.py` disassembles every `codec/v3` object file and strictly enforces baseline ARMv8.0-A (`wh3_kernels_neon.cpp`) and ARMv8.0-A+PMULL (`wh3_kernels_neon_pmull.cpp`) with **`0` `eor3`/SVE/LSE instructions**. Any `FEAT_SHA3` usage in V3 must live in a dedicated runtime-dispatched 9th ISA translation unit.
3. **Do NOT remove `neon_xor128` inline-asm barriers in `wh3_kernels_neon.cpp`**:
   - Replacing `neon_xor128` with plain C `veorq_u8` inside `neon_panel_matvec_t` causes Apple Clang's scheduler to hoist `vqtbl1q_u8` loads across loop iterations, exhausting all 32 Q-registers and spilling `q` registers onto the stack — which fails `scripts/audit_isa.py`'s strict **`0` ZMM/Q stack-spill gate**.
4. **Why `K = 64` and `K = 256` 1T Supremacy Gates Still Report `FAIL` vs. `WH1`**:
   - `wh3_bench`'s strict 1T gate requires V3 to beat $`\max(\text{WH1}, \text{WH2}) \times 1.02`$ on *both* `WarmE` and `TryDec`. At `K = 256` (`S = 1408`), V3 now beats `WH2` by **1.67x Encode / 1.50x Decode** and beats `WH1` Decode by **1.88x**, reaching **1.01x parity** with `WH1` Encode (`2.71` vs `2.68 GB/s`), just shy of the `1.02x` margin. At `K = 64`, `WH1`'s tiny `64x64` `GF(256)` table-free row solver avoids V3's `W`-materialization pass (`K <= 32` uses `OPT-01` Direct-W, whereas `K = 64` still materializes `W`). See `P2` below to close both gates.
5. **Benchmarking & CTest Hygiene on Apple Silicon**:
   - Never invoke `wh3_bench --s 65536` without explicit `--k <K>` values: the default `K` sweep runs up to `K = 262144` (`262144 * 65536 B` $`\approx 72\text{ GB}`$ arena+source+output), which exceeds 64 GB machines (`scenefit`) and hits macOS swap.
   - Always keep frozen calibration files untouched (`bench/Wh2NativeRdpruAaCalibration{,V2}.cpp`, `bench/Wh2RdpruTargetIdentityV2.{cpp,h}`); `scripts/verify_perf_gates.py` enforces exact SHA-256 digests on them.

---

## 5. Prioritized Algorithmic & Apple Silicon Roadmap (`P1..P5`)

### `P1` (High Impact, Low Risk): Add 9th V3 ISA Tier `WirehairV3Isa_NEON_SHA3_PMULL` (`-march=armv8.2-a+crypto+sha3`)
- **Opportunity**: Every Apple Silicon Mac (M1 through M5) implements `FEAT_SHA3` (`eor3.16b`, `xar.2d`, `bcax.16b`) and `FEAT_PMULL`. Creating an isolated `wh3_kernels_neon_sha3_pmull.cpp` TU (and whitelisting `eor3`/`xar`/`bcax` for that TU in `scripts/audit_isa.py`, mirroring `gf256.cpp`) unlocks:
  1. Single-instruction `eor3.16b(aa, tbl_lo, tbl_hi)` inside `neon_panel_matvec_t` (cutting panel matvec XOR instructions in half).
  2. `eor3.16b` 3-way sparse XOR trees in `emit_sparse_64`, `apply_pivots_batch_64`, and `xor_4way_64` (`5 -> 2` instructions for degree-5 packets).
  3. `xar.2d` fused XOR-and-rotate inside `siphash24_x4` packet equation generation.
- **Expected Gain**: **+15–25%** `WarmE`, `EmitB`, and `TryDec` across `K = 64..16384`.

### `P2` (High Impact, Closes `6/6` 1T Supremacy Gates): Direct-W Extension to `K <= 64` + 4-Output-Block Panel Tiling
- **Opportunity**:
  1. Extend `OPT-01` Direct-W (`W == U`, skipping `d_table_64` materialization) from `K <= 32` to `K <= 64` using `2 x uint64_t` row masks per equation. This removes an entire pass over the block at `K = 64`.
  2. Tile `neon_panel_matvec_t` across `4` output blocks (`ob0..ob3` held in `q0..q15`, `24` live Q-registers total, `0` spills) per `W`-strip load, or pack 6-bit slices into 4-register `vqtbl4q_u8` (`TBL` 64 B table) lookups, cutting `W`-strip load bandwidth 4x at `K = 64, 256`.
- **Expected Gain**: **+45–70%** at `K = 64` and **+15–25%** at `K = 256`, flipping `1T Incumbent Supremacy` from `4/6 WIN` to **`6/6 WIN`**.

### `P3` (High Impact on M4 / M5): `FEAT_SME2` Streaming `LUTI4` / `ZA` Outer-Product Panel Engine
- **Opportunity**: Both Apple M4 Max and M5 Max support `FEAT_SME2` (`hw.optional.arm.FEAT_SME2 = 1`, 512-bit SVL). Entering streaming mode (`smstart`) across contiguous strip batches (`S >= 16 KiB` or `K >= 1024` `R_lut32` / composed panels) allows multi-vector `luti4` table lookups and `ZA` tile accumulation at 4x–8x the width of 128-bit AdvSIMD `vqtbl1q_u8`, amortizing `smstart`/`smstop` transitions across hundreds of 64 B strips.

### `P4` (Medium-High Impact, MT Scaling): Hybrid P/S/E-Core Dynamic Strip Stealing & Darwin QoS
- **Opportunity**: `wh3_pencil_solver.cpp` (`effective_strip_workers`) and `Wh3Bench` partition 64 B strips statically across `threads` without setting `pthread_set_qos_class_self_np(QOS_CLASS_USER_INTERACTIVE, 0)` or querying `hw.perflevel0.logicalcpu`. When thread counts span M4 Max E-cores (`12P + 4E`) or M5 Max Super vs. Performance cores (`6S + 12P`), static strip partitions stall on the slowest core at phase barriers.
- **Fix**: Set `QOS_CLASS_USER_INTERACTIVE` on Darwin worker pools and switch strip execution to cache-line-aligned atomic chunk stealing (`fetch_add(chunk_strips, memory_order_relaxed)`).

### `P5` (Medium Impact, WH2 / `gf256`): Multi-Destination Fused Row Elimination with `FEAT_SHA3`
- **Opportunity**: Commit 1 boosted WH2 on ARM64 by **+20–50%** via 128 B `gf256_mulset_multi_mem` + `eor3.16b`. Adding a 2-to-4 destination `gf256_muladd_multi_rows` kernel (loading a pivot row once and applying `vqtbl1q_u8` + `eor3.16b` into 4 target rows simultaneously) will cut L1D/L2 pivot-read traffic 4x during WH2 dense Gaussian elimination.

---

## 6. Intel / `x86_64` Port Follow-Up Items (For Cross-Platform Parity)

*(Note: All `arm/macbook` CMake, Mach-O export, and `audit_isa.py` checks in Wirehair preserve Linux/Intel `x86_64` ELF & Mach-O builds verbatim.)*

1. **Windows MSVC `x64` SIMD Enablement (`codec/v3/CMakeLists.txt:209`, `wh3_kernels_scalar.cpp:1818-1853`)**:
   - `if(NOT MSVC AND ... x86_64/AMD64)` currently skips all 5 `x86_64` SIMD TUs (`SSSE3`, `AVX2`, `AVX2_GFNI`, `AVX512`, `AVX512_GFNI`) under MSVC / `clang-cl`, forcing 100% scalar fallback on Windows `x64` (whereas ARM64 MSVC is already wired). Enable MSVC `/arch:AVX2` & `/arch:AVX512` (or `clang-cl` target flags) and gate `FMA` / `BMI1` / `BMI2` / `F16C` / `AVX512CD` in `wh3_kernels_scalar.cpp` CPUID detection before dispatching MSVC-compiled TUs.
2. **VEX 256-Bit `AVX2 + GFNI` in V1/V2 & K6 (`gf256.cpp:584-591`, `gf256.h:89-105`, `codec/WirehairK6Payload.inc:90-148`)**:
   - `gf256` and `WirehairK6Payload.inc` currently gate `GFNI` on `AVX512F + AVX512BW + GFNI` (`zmm_state`), locking Intel 12th–15th Gen client CPUs (Alder / Raptor / Arrow / Lunar Lake, which have VEX 256-bit `AVX2 + GFNI` without AVX-512) out of hardware `vgf2p8mulb` / `vgf2p8affineqb`. Also tighten `gf256.cpp` `features->AVX512` / `features->GFNI` CPUID checks to require `AVX512BW` + `AVX512VL` alongside `AVX512F`.
3. **256-Bit `VPCLMULQDQ` in `AVX2_GFNI` (`codec/v3/CMakeLists.txt:236`, `bindings/go/build_native.sh:238`, `wh3_kernels_avx2_gfni.cpp`)**:
   - Add runtime `VPCLMULQDQ` detection / `-mvpclmulqdq` tiering for 256-bit carryless polynomial products on Intel 12th–15th Gen client CPUs (currently `AVX2_GFNI` compiles with 128-bit `-mpclmul` only).
4. **Intel Hybrid P+E Core Scheduling & AVX-512 Frequency Licensing**:
   - Pair `P4`'s dynamic atomic strip work-stealing with Linux (`/sys/devices/cpu_core/cpus`, `CPUID 0x1A`) and Windows (`GetLogicalProcessorInformationEx` `EfficiencyClass`) P-core preference on Alder/Raptor/Arrow Lake, and benchmark `AVX2_GFNI` vs. non-GFNI `AVX512` on Skylake-X/Cascade Lake/Ice Lake where short ZMM bursts can trigger AVX-512 L2 frequency downclocking.

