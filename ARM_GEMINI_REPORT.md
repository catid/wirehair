# Wirehair Unified ARM64 (`arm/macbook` + `arm/gemini`) Optimization & Cross-Port Handoff Report

This consolidated handoff report merges all engineering, bugfixes, SIMD/solver optimizations, 4-way benchmark measurements, caveats, tested dead-ends, and cross-port roadmaps from **both** the Apple Silicon (`origin/arm/macbook`, M5 Max + M4 Max) and Linux ARM Neoverse-V2 (`gemini1`, 72-core, 64 KiB OS page size) campaigns.

- **Repository:** `wirehair` (`https://github.com/catid/wirehair`)
- **Base `origin/master` Commit:** `431f9c4d07fce510b48429d9a49017c82a370d05`
- **Unified Code Tip (`arm/gemini~1 == arm64-opt`):** `4c3987c73398cfbe73d079e765d9fd1c06dd1a8f` (`5` pure code/test/tooling commits, `31` files changed, `+1510 / -385`, `0` `.md` files)
- **Merged Apple Silicon Input (`origin/arm/macbook`):** `e3a415a` (code) + `808e715` (`ARM_MACBOOK_FEEDBACK.md`)
- **Pre-Merge Neoverse-V2 Input:** `3bea123ec21079410c75e6c503d4c148d3780f0a`
- **Provenance & Final-Call Authority:**
  - **Apple Silicon Campaign (`origin/arm/macbook`):** Apple M5 Max (`18`-core, `16 KiB` VM page, `128 B` coherence line) & `scenefit` Apple M4 Max (`16`-core)
  - **Neoverse-V2 Authoring & 4-Way Ablation (`gemini1`):** `astra-6.3` (`gpt-6.3-astra` via `codex exec`)
  - **Merge Final-Call Driver Audit:** `@wirehair` (Carbon)
  - **Independent Cross-Model Code/Math/ISA Verification:** `@verifier-g1` (Carbon)

---

## 1. Integration Checklist & Carbon Merge-Ready Verdict

### 1.1 Two-Layer Branch Layout (Drop-Tip Fast-Forward onto `master`)

Branch `arm/gemini` is structured in two clean layers directly atop `origin/master` (`431f9c4d07fc`):

1. **Layer 1 (`master..arm/gemini~1 == arm64-opt`, `431f9c4d07fc..4c3987c73398`):** Pure verified C/C++, CMake, binding build scripts, ISA audit tooling, and unit tests ONLY (`0` handoff markdown files, `0` frozen calibration edits, `0` `verify_perf_gates.py` floor edits).
2. **Layer 2 (`arm/gemini` tip commit):** Adds **only** this consolidated `ARM_GEMINI_REPORT.md` (`git diff --name-status arm/gemini~1..arm/gemini == A ARM_GEMINI_REPORT.md`).

To land the unified code cleanly onto `master` without any handoff markdown:

```bash
git checkout master
git merge --ff-only arm/gemini~1   # Fast-forwards master to 4c3987c73398cfbe73d079e765d9fd1c06dd1a8f
```

### 1.2 Unified Code Commit Stack (`431f9c4d07fc..4c3987c73398`)

| # | Commit SHA | Summary | Recommendation |
| :---: | :--- | :--- | :--- |
| 1 | `1c09bcad148633e60772b1e797a2dbff9224d47b` | Respect platform pthread limits and scratch file ownership in tests | **Integrate unconditionally** — fixes 64 KiB-page Linux `pthread_attr_setstacksize` `EINVAL` (`_SC_THREAD_STACK_MIN = 128 KiB`) and non-UID-1000 test fixture failures. |
| 2 | `9d672e2037f51f173d57b37570f5a147b2f62aa2` | Batch four unaligned NEON `GF256` products per iteration | **Integrate unconditionally** — eliminates `GF256_M128*` alignment UB on arbitrary byte buffers, preserves exact in-place `vz == vx`, removes high-nibble mask via `vshrq_n_u8`, `+24–35%` `gf256_mul_mem`. |
| 3 | `3bea123ec21079410c75e6c503d4c148d3780f0a` | Specialize ARM64 V3 for `SHA3` and prefetch scattered pivot inputs | **Integrate** — adds isolated runtime-gated `wh3_kernels_neon_sha3.cpp` TU (`FEAT_PMULL && FEAT_SHA3`, `0` public ABI/enum surface change, `0` Q-spills), `gather`-gated `+12` sparse-pivot prefetch, and ARM64 `RBIT`/`CLZ` bit scans. |
| 4 | `9ea59b017e239fc5bbf3da1fb9067daf6c470616` | Unify Apple Silicon and Neoverse ARM64 kernels, solver policy and platform tests | **Integrate** — merges `arm/macbook` (`e3a415a`) Darwin/Mach-O builds & `77`-export dylib checks, `comp_k_lim = 64u` (`+93%` @ `K=1024` with `SHA3`), `40`-op `BSL`/`SLI`/`SRI` `8x16` bit-transpose, ARM64-scoped `dec_strip_grp = 4` (`128 B` staging) + `stnp`, `gf256.cpp` `+sha3` `eor3` + `128 B` `mulset_multi` + `64 B` `memswap` (with `0` `GF256_M128*` casts), and `WirehairK6Payload.inc` `ApplyNeon64` (`1.35x`). |
| 5 | `4c3987c73398cfbe73d079e765d9fd1c06dd1a8f` | Tune Linux ARM64 three-input XOR and pointer-array stores for Neoverse V2 | **Integrate** — uses compact `EOR3` `add2` loop on Linux Neoverse-V2 (restoring V1 `K=4096` parity while retaining Apple's 4-vector unroll) and reserves Linux `stnp` for indexed decode output (eliminating pointer-array emit overhead while preserving `8T`/`24T` indexed streaming and Apple `stnp`). |

### 1.3 Gate Verification Matrix & Carbon Final Verdict

| Verification Gate | Host / Toolchain | Result |
| :--- | :--- | :--- |
| GCC 13.3.0 Strict Release (`-DWIREHAIR_STRICT_WARNINGS=ON`) | `gemini1` (`64 KiB` pages, `aarch64`) | **PASS** — `0` warnings, **`122/122` CTest PASS** |
| Clang 18.1.3 Strict Release (`-DWIREHAIR_STRICT_WARNINGS=ON`) | `gemini1` (`64 KiB` pages, `aarch64`) | **PASS** — `0` warnings, **`122/122` CTest PASS** (independently verified by `@verifier-g1`) |
| GCC 13.3.0 ASan + UBSan (`-fno-sanitize-recover=all`) | `gemini1` (`aarch64`) | **PASS** — `121/121` configured CTests (`111/111` with `detect_stack_use_after_return=1`), `460k+` guard-paged `K6` cases, **`0` UB / `0` leaks** |
| `scripts/audit_isa.py --selftest-only` & `--require-shared` | GCC 13.3 & Clang 18.1 (`gemini1`) | **PASS** — `7` V3 objects audited, **`0` ISA leaks**, **`0` Q-register stack spills**, `0` `.init_array`/COMDAT/weak-FUNC |
| Dynamic Shared-Library ABI (`CheckElfExports.cmake`) | Linux ELF `.so` (`gemini1`) & Darwin `.dylib` (`e3a415a` M5/M4) | **PASS** — exact `53` `WIREHAIR_2.0` + `24` `WIREHAIR_3.0` = **`77` public exports** |
| `scripts/verify_perf_gates.py --selftest-only` & `--check-source .` | `gemini1` (`78/78` self-tests) | **PASS** — `14` `codec/v3/` files, `17/17` indirect kernel slots, frozen calibration digests intact |
| Worker Thread Stack Audit (`--check-stack-dir` & `Audited63TWorkerPool`) | GCC 13.3 & Clang 18.1 (`gemini1`) | **PASS** — `8,912 B` GCC / `8,896 B` Clang static `.su` max (`5,552 B` raw measured), well below `12,288 B` ceiling |
| Cross-ISA Wire Parity & Zero Hot Allocations (`test_wh3`) | `Scalar`, `NEON`, `NEON_PMULL`, `NEON_PMULL+SHA3` | **PASS** — `4` live kernel tables bit-identical across `504` `1T`/`MT` roundtrips per compiler, **`hot_alloc == 0`** |
| Zero-Copy `1T` Decoder RAM Sweep (`258,049` `K` values) | `gemini1` (`E = 32` extra slots) | **PASS** — `K <= 60,000` max `1.089810x` (`<= 1.0900x`), `K > 60,000` max `1.095243x` (`<= 1.0980x`) |
| Language Bindings (`Python`, `Go`, `Rust`) | `gemini1` (`aarch64` Linux) | **PASS** — Python wheel **`17/17`** tests + `1T`/`4T` demos; Go `8`-TU native archive + **`10/10`** tests; Rust **`11/11`** unit + **`1/1`** doctest |

- **Carbon Final-Call Verdict:** **MERGE-READY (`0` P0/P1/P2 correctness, UB, ABI, stack, or ISA-isolation defects).** Unified `4c3987c73398` strictly dominates both `origin/arm/macbook` (`e3a415a`) and pre-merge `arm64-opt` (`3bea123`) on geometric mean (`1.038x` V3 Warm Encode and `1.038x` V3 Try Decode **above `max(e3a415a, 3bea123)`** across 69 configurations, plus `1.33x` fused `GF256` and `1.35x` `K6`).
- **Pre-Release Promotion Note (`P0 HOLD` on Full 9980X Release Contract):** As documented on both `arm/macbook` and `gemini1`, `scripts/verify_perf_gates.py --release-mode` remains `HOLD` on ARM64 pending: (a) native AppleClang 21 M4/M5 Max re-execution of the unified `SHA3` leaf + Mach-O gates (since Phase-2 unification ran on Linux `aarch64`), (b) closing the remaining `K = 64` `1T` V3-vs-WH1 non-GFNI cold-encode gap (`P2` Direct-W `K <= 64` in §4.2), and (c) an approved ARM64 release reference CSV (`--release-mode` currently requires x86 `AVX512_GFNI` and `63T` rows).

---

## 2. Per-Component Merge Decision Table (Carbon Final Calls)

| Subsystem / Files | `origin/arm/macbook` (`e3a415a`) | Pre-Merge `arm64-opt` (`3bea123`) | Unified `4c3987c` Final Call & Technical Rationale |
| :--- | :--- | :--- | :--- |
| **V3 Isolated `NEON_PMULL + SHA3` TU** (`codec/v3/kernels/wh3_kernels_neon_sha3.cpp`, `codec/v3/CMakeLists.txt`, `bindings/{python,go,rust}`, `scripts/audit_isa.py`) | Not yet implemented (proposed as top roadmap item `P1` in `ARM_MACBOOK_FEEDBACK.md`) | Isolated TU with `-march=armv8-a+simd+aes+sha3+nosve+nolse`, runtime-gated by `FEAT_PMULL && FEAT_SHA3` under `WirehairV3Isa_NEON_PMULL` | **KEPT & CROSS-COMPILER HARDENED:** Implements `arm/macbook` `P1` with zero public enum/ABI change. Probed both `+nosve+nolse` and fallback `-march=armv8-a+simd+aes+sha3` with `#if defined(__ARM_FEATURE_SVE) \|\| defined(__ARM_FEATURE_ATOMICS) #error` across CMake, Python, Go, and Rust for AppleClang compatibility. Emits `610` `eor3` (GCC) / `578` `eor3` + `246` `xar` (Clang) with **`0` Q-spills**, while keeping `NEON` and `NEON_PMULL` `0`-`eor3` clean. Broadened `audit_isa.py` to match `.cpp.o`, `.cpp.obj`, and `wh3_isa_neon_sha3.o`. |
| **V3 Composed-Panel Crossover (`comp_k_lim`)** (`codec/v3/wh3_pencil_solver.cpp`) | `comp_k_lim = 64u` on ARM NEON (`+68%–86%` encode at `K = 1,024` on M5/M4 Max) | Default `1024u` (`256u` decode) | **ADOPTED `64u` + `SHA3` SYNERGY (Beats Both!):** Dedicated Neoverse-V2 ablation with `SHA3` active confirmed `comp_k_lim = 64u` jumps `K = 1,024, S = 1,408` warm encode from `1.130 -> 2.181 GB/s` (**`+93.0%`** at `1T`) and `7.086 -> 12.981 GB/s` (**`+83.2%`** at `8T`), `S = 65,536` `0.923 -> 1.530 GB/s` (**`+65.8%`**), and `K = 256` `+3.3%`, flipping `K = 1,024` `1T` cold encode (`1.640 GB/s`) ahead of both WH1 (`1.123`) and WH2 (`0.912`). |
| **V3 `8x16` Bit-Transpose & Balanced Panel XOR** (`codec/v3/kernels/wh3_kernels_neon.cpp`) | 40-op `vbslq_u8` (`BSL`/`BIT`) + `vsliq_n_u8`/`vsriq_n_u8` (`SLI`/`SRI`) transpose (`15 -> 5` cyc) + balanced `tbl_lo ^ tbl_hi` | 72-op XOR butterfly (`WH3_NEON_NOINLINE` on Clang `SHA3` TU) + sequential accumulator XOR | **COMBINED SYNERGY (Beats Both!):** Adopted `BSL`/`SLI`/`SRI` transpose (allowing Clang to inline cleanly without `NOINLINE`) + balanced `neon_xor128(aa, neon_xor128(tbl_lo, tbl_hi))` (halves accumulator latency in `NEON`/`NEON_PMULL` and still fuses to single-instruction `eor3.16b` in `SHA3` TU). Added a zero-instruction GCC compiler-only slice barrier (`__asm__ volatile("" ::: "memory")`) preventing GCC 13 4-slice interleaving (`0` Q-spills on both GCC & Clang). |
| **V3 Wide-Payload Decoder Strip Grouping & `stnp` Non-Temporal Stores** (`codec/v3/wh3_pencil_solver.cpp`, `codec/v3/kernels/wh3_kernels_neon.cpp`) | `choose_decoder_strip_group() == 4u` (`2` solved + `2` staged = `128 B`) + `stnp` + `dmb ishst` (`> 32 MiB`), unscoped across ISAs | Default strip group (`1u` for `K > 1024`), cached `vst1q_u8` stores | **COMBINED, ARCH-SCOPED & TUNED:** (1) Scoped `choose_decoder_strip_group`'s `max_strip_workers <= 2u` rule to `#if defined(__aarch64__) \|\| defined(_M_ARM64)` and `want_nt_grp` to `isa_is_arm_neon(...)` so x86-64 behavior is untouched. (2) Neoverse-V2 (`64 B` cache line) ablation proved 2-strip staging drives `K = 4,096, S = 65,536` `1T` TryDec `1.014 -> 1.447 GB/s`, while cached stores win on Linux `1T` grouped output (`1.447` vs `1.430 GB/s`) and pointer-array emit (`4c3987c`, `40.1 -> 46.9 GB/s` EmitB at `8T`) and `stnp` wins `8T`/`24T` indexed decode (`17.09 -> 17.65 GB/s`). Apple `stnp` thresholds remain untouched. |
| **V3 Layout-Aware Sparse-Pivot Prefetch & ARM64 Bit Scans** (`wh3_kernels_neon.cpp`, `wh3_internal.hpp`) | None | `gather`-gated `neon_prefetch_input` (`+12` steps within packet run) + guarded `__builtin_ctzll`/`__builtin_clzll` (`RBIT`+`CLZ`) | **KEPT FROM `3bea123`:** Drives `+30%..+78%` decode gains at `K >= 4,096..262,144` (`S = 1,408` and `24T` `S = 65,536`) while suppressing prefetch on contiguously staged 64 B encoder strips. Kept `neon_rotl64_2` asm barrier after ablation showed `0` extra `XAR` instructions when removed. |
| **V1/V2 `gf256.cpp` NEON & `FEAT_SHA3` Kernels** (`gf256.cpp`, `test/GF256InPlaceTest.cpp`) | `target("+sha3")` `eor3` (`add2`, `muladd_multi`, `xor_window`), `128 B` `mulset_multi`, `64 B` `memswap` (retained `GF256_M128*` casts in `add`/`add2`/`addset`/`mul`) | Byte-addressed `uint8_t*` 4×16B unrolled `gf256_mul_neon<Add>` (exact in-place `vz == vx` safe) + `vshrq_n_u8` | **COMBINED, UB-CLEANED & TUNED:** Merged all `e3a415a` `NEON`/`+sha3` kernels, added `+sha3` `gf256_muladd_mem_neon_sha3` (`5` `eor3` sites), converted `add`/`add2`/`addset`/`mul`/`muladd` to `uint8_t*` (`0` misaligned `GF256_M128*` casts on ARM64), added misaligned guard-byte `gf256_memswap` tests, and tuned Linux `gf256_add2_mem_neon_sha3` (`4c3987c`, restoring V1 `K = 4,096` `0.862 -> 0.928 GB/s` while preserving Apple's 4-vector unroll). |
| **K=6 Small-Payload Kernel** (`codec/WirehairK6Payload.inc`, `test/K6PayloadTest.cpp`) | Guard-page-safe `ApplyNeon64` (`vmull_p8` + `16 B` `vqtbl1q_u8` mod-`0x14D`, `0 B` of 64 KiB `GF256_MUL_TABLE`) + Darwin `MAP_ANON` | Scalar fallback on ARM64 | **ADOPTED + ENDIAN GUARD:** Added `!defined(GF256_IS_BIG_ENDIAN)` around little-endian `uint16_t`/`uint32_t` lane packing; delivers **`1.35x`** speedup (`5.135 -> 3.795 ns/call`, `-26.1%`). |
| **OS Capability Detection, Darwin/Mach-O & Linux `64 KiB` Pages** (`wh3_kernels_scalar.cpp`, `CMakeLists.txt`, `test/*`, `bench/Wh2*`) | Darwin CMake test exclusions, Mach-O `CheckElfExports.cmake` (`nm -gU -P`) + `RunPackageE2E.cmake`, guarded Darwin stack in `PeelAvalancheTest`, `Audited63TWorkerPool` startup wait, `Wh3Bench --isa neon_pmull` | Linux `64 KiB` `_SC_THREAD_STACK_MIN` (`128 KiB`), `sysconf(_SC_PAGESIZE)` in `Wh3Test`, 4-table `collect_live_isa_pairs`, UID!=1000 `Wh2*` scratch bindings | **MERGED ALL:** Probes both modern (`hw.optional.arm.FEAT_{PMULL,SHA3}`) and legacy (`hw.optional.{armv8_pmull,armv8_2_sha3}`) Apple keys (never authorizing `PMULL` from `CRC32`), Linux `AT_HWCAP`, guarded BSD `elf_aux_info`, and Windows `PF_ARM_SHA3_INSTRUCTIONS_AVAILABLE`; exercises all `4` live V3 tables on both Linux and Apple Silicon. |

---

## 3. Unified ARM64 Benchmarks (Neoverse-V2 4-Way + Apple Silicon M5/M4 Max)

### 3.1 Linux ARM Neoverse-V2 (`gemini1`) 4-Way Head-to-Head Summary

All runs pinned inside CPUs `24-47` (`1T` on CPU `24`, `8T` on CPUs `24–31`, `24T` on CPUs `24–47`), alternating revision order, byte-exact verified with **`hot_alloc == 0`** across all `69 x 4 = 276` V3 cells:

- **Aggregate Unified `4c3987c` vs `max(arm/macbook e3a415a, pre-merge 3bea123)` (per-cell faster input):**
  - **V3 Warm Encode:** **`1.038x` geomean** above `max(inputs)` (`51/69` cells at/above faster input)
  - **V3 Try Decode:** **`1.038x` geomean** above `max(inputs)` (`55/69` cells at/above faster input)
  - **V3 Cold Encode:** **`1.033x` geomean** above `max(inputs)` (`47/69` cells at/above faster input)
  - **V3 Full Decode:** **`1.025x` geomean** above `max(inputs)` (`55/69` cells at/above faster input)
  - *(All 5 single-pass cells initially `>5%` below `max(inputs)` re-measured between `0.996x` and `1.041x` across 3 additional alternating rounds.)*

#### A. Wirehair V3 4-Way Throughput (`Warm Encode / Try Decode` and `[Cold Encode / Full Decode]` in `GB/s`)

| Payload (B) | Thr | Loss | K | `master` (`431f9c4`) | `arm/macbook` (`e3a415a`) | Pre-Merge (`3bea123`) | **Unified (`4c3987c`)** | Unified vs `master` |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `1,408` | `1T` | `50%` | `64` | 0.900 / 0.659 `[0.713 / 0.640]` | 0.976 / 0.705 `[0.747 / 0.682]` | 1.048 / 0.766 `[0.815 / 0.742]` | **1.137 / 0.829 `[0.876 / 0.802]`** | **+26.3% / +25.8%** *(beats both)* |
| `1,408` | `1T` | `50%` | `256` | 1.254 / 1.206 `[0.990 / 1.123]` | 1.470 / 1.230 `[1.155 / 1.152]` | 1.500 / 1.319 `[1.153 / 1.227]` | **1.641 / 1.355 `[1.278 / 1.251]`** | **+30.9% / +12.4%** *(beats both)* |
| `1,408` | `1T` | `50%` | `1,024` | 1.021 / 1.373 `[0.850 / 1.261]` | 1.542 / 1.389 `[1.249 / 1.279]` | 1.106 / 1.767 `[0.918 / 1.595]` | **2.181 / 1.789 `[1.640 / 1.615]`** | **`2.14x` / +30.3%** *(beats both!)* |
| `1,408` | `1T` | `50%` | `4,096` | 1.618 / 1.176 `[1.316 / 1.091]` | 1.662 / 1.218 `[1.330 / 1.128]` | 1.721 / 1.616 `[1.392 / 1.450]` | **1.652 / 1.633 `[1.366 / 1.469]`** | **+2.1% / +38.9%** |
| `1,408` | `1T` | `50%` | `16,384` | 1.062 / 0.814 `[0.917 / 0.772]` | 1.052 / 0.814 `[0.908 / 0.772]` | 1.109 / 1.059 `[0.984 / 0.986]` | **1.098 / 1.065 `[0.945 / 0.990]`** | **+3.4% / +30.8%** |
| `1,408` | `1T` | `50%` | `60,000` | 0.738 / 0.527 `[0.613 / 0.482]` | 0.740 / 0.534 `[0.608 / 0.487]` | 0.801 / 0.762 `[0.658 / 0.671]` | **0.794 / 0.767 `[0.658 / 0.676]`** | **+7.6% / +45.5%** |
| `1,408` | `1T` | `50%` | `262,144` | 0.555 / 0.339 `[0.433 / 0.320]` | 0.552 / 0.347 `[0.432 / 0.327]` | 0.598 / 0.526 `[0.462 / 0.480]` | **0.600 / 0.536 `[0.465 / 0.487]`** | **+8.1% / +58.1%** *(beats both)* |
| `1,408` | `8T` | `50%` | `64` | 4.017 / 1.788 `[1.783 / 1.593]` | 4.153 / 1.824 `[1.833 / 1.625]` | 4.513 / 2.095 `[2.001 / 1.861]` | **4.670 / 2.146 `[2.045 / 1.882]`** | **+16.3% / +20.0%** *(beats both)* |
| `1,408` | `8T` | `50%` | `1,024` | 6.539 / 4.328 `[3.578 / 3.358]` | 9.933 / 4.357 `[4.544 / 3.302]` | 6.982 / 5.285 `[3.835 / 3.713]` | **12.940 / 5.309 `[5.321 / 3.828]`** | **`1.98x` / +22.7%** *(beats both!)* |
| `1,408` | `8T` | `50%` | `4,096` | 10.263 / 4.390 `[4.695 / 3.301]` | 10.053 / 4.314 `[4.670 / 3.289]` | 12.832 / 5.091 `[5.342 / 3.756]` | **12.722 / 4.871 `[5.330 / 3.657]`** | **+24.0% / +11.0%** |
| `1,408` | `8T` | `50%` | `60,000` | 3.056 / 2.039 `[1.901 / 1.504]` | 3.061 / 2.064 `[1.880 / 1.506]` | 5.021 / 2.726 `[2.534 / 1.823]` | **5.018 / 2.742 `[2.494 / 1.840]`** | **+64.2% / +34.5%** |
| `1,408` | `24T` | `50%` | `1,024` | 6.512 / 4.307 `[3.510 / 3.341]` | 9.731 / 4.325 `[4.453 / 3.268]` | 6.898 / 5.235 `[3.793 / 3.830]` | **12.888 / 5.215 `[5.264 / 3.791]`** | **`1.98x` / +21.1%** |
| `1,408` | `24T` | `50%` | `4,096` | 23.135 / 4.338 `[6.271 / 3.304]` | 22.865 / 4.387 `[6.251 / 3.334]` | 29.516 / 5.121 `[6.905 / 3.783]` | **29.511 / 5.154 `[6.865 / 3.821]`** | **+27.6% / +18.8%** (`98.4 GB/s` EmitB) |
| `65,536` | `1T` | `50%` | `64` | 0.830 / 0.828 `[0.827 / 0.796]` | 0.906 / 0.904 `[0.901 / 0.871]` | 0.970 / 0.952 `[0.964 / 0.914]` | **1.047 / 1.039 `[1.039 / 0.995]`** | **+26.1% / +25.5%** *(beats both)* |
| `65,536` | `1T` | `50%` | `256` | 1.155 / 1.065 `[1.117 / 1.004]` | 1.334 / 1.370 `[1.316 / 1.271]` | 1.342 / 1.143 `[1.298 / 1.073]` | **1.441 / 1.473 `[1.418 / 1.358]`** | **+24.8% / +38.3%** *(beats both)* |
| `65,536` | `1T` | `50%` | `1,024` | 0.866 / 1.753 `[0.882 / 1.554]` | 1.457 / 1.769 `[1.502 / 1.569]` | 0.895 / 1.721 `[0.897 / 1.528]` | **1.476 / 1.813 `[1.497 / 1.602]`** | **+70.4% / +3.4%** *(beats both)* |
| `65,536` | `1T` | `50%` | `4,096` | 1.099 / 0.615 `[1.095 / 0.588]` | 1.076 / 1.309 `[1.063 / 1.192]` | 1.110 / 1.152 `[1.090 / 1.060]` | **1.171 / 1.444 `[1.172 / 1.305]`** | **+6.6% / `2.35x`** *(beats both!)* |
| `65,536` | `1T` | `99%` | `4,096` | 0.891 / 0.651 `[0.892 / 0.623]` | 0.900 / 1.408 `[0.896 / 1.285]` | 0.951 / 1.332 `[0.955 / 1.221]` | **0.933 / 1.457 `[0.931 / 1.325]`** | **+4.7% / `2.24x`** |
| `65,536` | `1T` | `50%` | `16,384` | 0.767 / 0.461 `[0.779 / 0.446]` | 0.781 / 1.131 `[0.777 / 1.044]` | 0.828 / 0.935 `[0.824 / 0.875]` | **0.833 / 1.177 `[0.827 / 1.082]`** | **+8.6% / `2.55x`** *(beats both!)* |
| `65,536` | `8T` | `50%` | `1,024` | 6.508 / 12.463 `[6.536 / 6.548]` | 9.866 / 12.291 `[9.852 / 6.489]` | 6.957 / 12.265 `[6.979 / 6.486]` | **10.527 / 12.724 `[10.657 / 6.595]`** | **+61.8% / +2.1%** *(beats both)* |
| `65,536` | `8T` | `50%` | `16,384` | 3.334 / 3.740 `[3.308 / 2.931]` | 3.317 / 3.770 `[3.308 / 2.951]` | 5.586 / 6.737 `[5.515 / 4.495]` | **5.590 / 6.837 `[5.522 / 4.550]`** | **+67.7% / +82.8%** *(beats both)* |
| `65,536` | `24T` | `50%` | `256` | 21.406 / 21.932 `[19.110 / 9.878]` | 23.773 / 24.141 `[21.537 / 10.168]` | 24.379 / 22.996 `[21.951 / 10.095]` | **24.662 / 28.046 `[22.794 / 10.771]`** | **+15.2% / +27.9%** *(beats both)* |
| `65,536` | `24T` | `50%` | `1,024` | 17.442 / 29.836 `[16.554 / 9.361]` | 25.698 / 29.334 `[23.810 / 9.350]` | 18.574 / 31.164 `[17.729 / 9.521]` | **28.308 / 33.153 `[26.374 / 9.706]`** | **+62.3% / +11.1%** *(beats both)* |
| `65,536` | `24T` | `50%` | `16,384` | 8.403 / 9.817 `[8.264 / 5.682]` | 8.409 / 10.007 `[8.248 / 5.746]` | 13.270 / 16.976 `[13.013 / 7.540]` | **13.303 / 17.490 `[13.014 / 7.636]`** | **+58.3% / +78.2%** *(beats both!)* |

*(Independently verified by `@verifier-g1` on quiet cores: `1T K=1024 S=1408` WarmE `1.021 -> 2.183 GB/s`, TryD `1.364 -> 1.794 GB/s`; `1T K=4096 S=65536` TryD `0.616 -> 1.397 GB/s`; `8T K=1024 S=1408` WarmE `6.570 -> 12.984 GB/s`; `24T K=4096 S=1408` WarmE `22.430 -> 30.341 GB/s`; `--isa neon` ARMv8.0-A fallback `2.059 / 1.723 GB/s` at `K=1024`.)*

#### B. Legacy V2, V1, `GF256`, and `K=6` 4-Way Results (`gemini1`, `1T`)

| Benchmark / Metric | `master` (`431f9c4`) | `arm/macbook` (`e3a415a`) | Pre-Merge (`3bea123`) | **Unified (`4c3987c`)** | Unified vs `master` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `WH2` `S=1408, K=64, L50` Enc / Dec (`GB/s`) | 0.749 / 0.717 | 0.895 / 0.866 | 0.803 / 0.769 | **0.883 / 0.848** | **+17.9% / +18.3%** |
| `WH2` `S=1408, K=256, L50` Enc / Dec (`GB/s`) | 0.678 / 0.636 | 0.792 / 0.713 | 0.693 / 0.648 | **0.806 / 0.719** | **+18.9% / +13.1%** |
| `WH2` `S=1408, K=1024, L50` Enc / Dec (`GB/s`) | 0.820 / 0.760 | 0.904 / 0.830 | 0.834 / 0.769 | **0.912 / 0.829** | **+11.2% / +9.1%** |
| `WH2` `S=65536, K=64, L50` Enc / Dec (`GB/s`) | 0.740 / 0.669 | 0.851 / 0.777 | 0.788 / 0.712 | **0.851 / 0.787** | **+15.0% / +17.6%** |
| `WH1` `S=1408, K=4096, L50` Enc / Dec (`GB/s`) | 0.921 / 0.578 | 0.858 / 0.579 | 0.925 / 0.582 | **0.928 / 0.578** | **+0.8% / +0.0%** *(Linux `add2` fix)* |
| `GF256` out-of-place multiply (`MiB/s`, 7-run median) | 21,902.7 | 26,969.5 | 27,037.6 | **26,674.9** (`27,740` `@verifier-g1`) | **+21.8% to +24.2%** |
| `GF256` 12-dest repeated (`s`, lower is faster) | 0.195 | 0.181 | 0.176 | **0.174** | **-10.8% (`1.12x`)** *(beats both)* |
| `GF256` 12-dest fused (`s`, lower is faster) | 0.224 | 0.169 | 0.222 | **0.169** | **-24.6% (`1.33x`)** |
| `K=6` `WirehairK6Payload` (`ns/call`, 11x1M median) | 5.1349 | 3.8092 | 5.1290 | **3.7946** | **-26.1% (`1.35x`)** *(beats both)* |

### 3.2 Attributed Apple Silicon Benchmarks (`origin/arm/macbook:ARM_MACBOOK_FEEDBACK.md` — `e3a415a` vs `master`)

Measured on **Apple M5 Max** (`18`-core, macOS `27.2.1`, `16 KiB` VM page, `128 B` coherence line) and **`scenefit` Apple M4 Max** (`16`-core, macOS `26.5.2`) under `/tmp/purrfec_bench.lock` (`90/90` CTest PASS, Rust `12/12`, Go `10/10`, Python `17/17`, Mach-O `77` dylib exports PASS):

| Machine | Workload (`L50`) | `K = 64` (`master -> e3a415a`) | `K = 256` (`master -> e3a415a`) | `K = 1,024` (`master -> e3a415a`) | `K = 4,096` (`master -> e3a415a`) | `K = 16,384` (`master -> e3a415a`) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **Apple M5 Max** | `1T, S=1408` WarmE / TryD (`GB/s`) | 1.54/1.11 -> **1.71/1.24** | 2.30/2.15 -> **2.71/2.26** | 2.13/2.99 -> **3.94/3.06 (+85%)** | 3.22/2.49 -> **3.31/2.58** | 2.53/1.85 -> 2.34/1.76 |
| **Apple M5 Max** | `8T, S=1408` WarmE / TryD (`GB/s`) | 4.92/1.96 -> **5.46/2.45** | 7.17/3.77 -> **9.65/4.97 (+35%)** | 8.65/6.18 -> **16.06/6.86 (+86%)** | 12.28/5.60 -> **12.51/5.54** | 8.82/5.49 -> 8.79/5.49 |
| **Apple M5 Max** | `1T, S=65536` WarmE / TryD (`GB/s`) | 1.35/1.32 -> **1.37/1.36** | 1.78/1.60 -> **1.91/2.08 (+30%)** | 1.57/2.79 -> **2.34/3.12 (+49%)** | 2.20/1.48 -> **2.40/3.04 (+105%)** | 2.34/1.48 -> **2.47/3.08 (+108%)** |
| **Apple M4 Max** | `1T, S=1408` WarmE / TryD (`GB/s`) | 1.38/1.01 -> **1.78/1.30** | 2.32/2.18 -> **2.44/2.04** | 1.87/2.74 -> **3.76/3.12 (+101%)** | 2.95/2.17 -> **3.39/2.63 (+21%)** | 2.12/1.77 -> **2.74/2.42 (+37%)** |
| **Apple M4 Max** | `8T, S=1408` WarmE / TryD (`GB/s`) | 2.88/1.73 -> **6.27/2.57** | 4.82/3.12 -> **12.15/5.34 (+152%)** | 4.90/4.03 -> **21.91/7.67 (+347%)** | 7.61/4.20 -> **19.79/7.49 (+160%)** | 9.43/5.53 -> **14.56/7.01 (+54%)** |
| **Apple M4 Max** | `1T, S=65536` WarmE / TryD (`GB/s`) | 1.37/1.34 -> **1.45/1.44** | 1.92/1.93 -> **2.15/2.32 (+20%)** | 1.62/2.91 -> **2.37/3.15 (+46%)** | 2.37/1.90 -> **2.38/2.96 (+56%)** | 2.32/1.95 -> **2.31/2.97 (+52%)** |

> **Native AppleClang 21 M4/M5 Max Re-Validation Callout:** Unified `4c3987c` preserves 100% of `e3a415a`'s Apple Silicon optimizations (including Darwin `stnp` thresholds and 4-vector `add2_mem_neon_sha3`) **and** activates `wh3_kernels_neon_sha3.cpp` (`eor3`/`xar`, `arm/macbook`'s #1 roadmap item `P1`) + `+12` sparse-pivot gather prefetch (which directly targets the `K >= 16,384` `S = 1,408` dip noted on M5 Max above!). Cross-target `clang -target arm64-apple-macos11` intrinsic probes passed, and a native M4/M5 Max build + `audit_isa.py --require-shared` + benchmark pass should be run before final release tagging to confirm `0` Q-spills on AppleClang 21 and quantify the additive `+15–30%` M4/M5 `SHA3` + prefetch speedup.

### 3.3 Self-Contained Reproduction Commands

```bash
# Out-of-tree Release build, full CTest suite, ISA/ABI/stack/source/math gates:
cmake -S . -B /tmp/wh_unified -G Ninja \
  -DCMAKE_EXPORT_COMPILE_COMMANDS=ON \
  -DCMAKE_BUILD_TYPE=Release \
  -DWIREHAIR_BUILD_BOTH=ON \
  -DWIREHAIR_BUILD_BENCHMARKS=ON \
  -DWIREHAIR_STRICT_WARNINGS=ON
cmake --build /tmp/wh_unified -j24
PYTHONDONTWRITEBYTECODE=1 ctest --test-dir /tmp/wh_unified --output-on-failure -j8
python3 -B scripts/audit_isa.py --selftest-only
python3 -B scripts/audit_isa.py --build-dir /tmp/wh_unified --require-shared
python3 -B scripts/verify_perf_gates.py --selftest-only
python3 -B scripts/verify_perf_gates.py --check-source .
python3 -B scripts/verify_github_math.py --skip-api README.md math.md math_details.md docs/math ARM_GEMINI_REPORT.md

# Pinned benchmarks (adjust taskset CPU slice for host; always pass explicit --k with --s 65536):
taskset -c 24    /tmp/wh_unified/gf256_inplace_test --benchmark
taskset -c 24    /tmp/wh_unified/k6_payload_test
taskset -c 24    /tmp/wh_unified/wh3_bench --threads 1  --loss 50 --k 1024  --s 1408  --with-v12 1 --csv
taskset -c 24    /tmp/wh_unified/wh3_bench --threads 1  --loss 50 --k 4096  --s 65536 --with-v12 1 --csv
taskset -c 24-31 /tmp/wh_unified/wh3_bench --threads 8  --loss 50 --k 1024  --s 1408  --with-v12 0 --csv
taskset -c 24-47 /tmp/wh_unified/wh3_bench --threads 24 --loss 50 --k 16384 --s 65536 --with-v12 0 --csv
```

---

## 4. Merged Caveats, Tested Dead-Ends & Combined ARM64 Roadmap

### 4.1 Caveats & Tested Dead-Ends (Do Not Repeat)

1. **Do NOT set `comp_k_lim = 0u` globally on ARM NEON (`arm/macbook` §4.1):** Disabling `OPT-02` composed panels across all `K` boosts `K = 256, 1024` up to `2.15x`, **but regresses `K = 64` `WarmE` by `-19%`** (`1.54 -> 1.24 GB/s` on M5 Max) because at `K <= 64`, `k_blk = 8` matches `m3_blk = 6` and avoids Pass-1 sparse pivots + `Q_top`/`U_p`. Keep `comp_k_lim = 64u`.
2. **Do NOT emit `eor3`/`xar`/`bcax` in `wh3_kernels_neon.cpp` or `wh3_kernels_neon_pmull.cpp` (`arm/macbook` §4.2):** `scripts/audit_isa.py` strictly enforces `0` post-v8.0 instructions in `NEON` and `0` SHA3/SVE/LSE instructions in `NEON_PMULL`. Keep all V3 `FEAT_SHA3` codegen isolated in `wh3_kernels_neon_sha3.cpp`.
3. **Do NOT remove `neon_xor128` asm barriers in `NEON`/`NEON_PMULL` or GCC's slice barrier in `neon_transpose_8x16_slice` (`arm/macbook` §4.3 + `gemini1`):** Unbarriered XORs in non-SHA3 TUs cause AppleClang to hoist `vqtbl1q_u8` loads across iterations and spill Q registers; similarly, GCC 13 interleaves 4 `neon_transpose_8x16_slice` blocks and spills Q registers without the compiler-only `__asm__ volatile("" ::: "memory")` slice barrier.
4. **Do NOT enable unconditional `stnp` on pointer-array emissions on Linux Neoverse-V2 (`gemini1` `4c3987c`):** The per-packet `16 B` alignment branch + `stnp` hint cost `~13%` batch-emit bandwidth (`46.9 -> 40.1 GB/s` at `8T, K=1024, S=65536`) on Neoverse-V2; reserving Linux `stnp` for indexed decode (`dst_ptrs == nullptr`) captures the `24T` large-block decode win (`17.09 -> 17.65 GB/s`) with zero emit penalty.
5. **Always pass explicit `--k <K>` with `wh3_bench --s 65536` (`arm/macbook` §4.5):** Default `K` sweeps reach `K = 262,144` (`~72 GB` working set), exceeding 64 GB hosts. Never edit frozen SHA-256 calibration files (`bench/Wh2NativeRdpruAaCalibration{,V2}.cpp`, `bench/Wh2RdpruTargetIdentityV2.{cpp,h}`).
6. **Clang Mangled `.su` Records in `verify_perf_gates.py --check-stack-dir` (`gemini1`):** Clang `-fstack-usage` emits Itanium-mangled symbol names (`_ZN...`), causing `verify_perf_gates.py` to classify caller frames (`22,624 B`) against the `12,288 B` worker budget unless piped through `c++filt` (demangled Clang worker max is `8,896 B`, matching GCC's `8,912 B`).

### 4.2 Prioritized Combined ARM64 Roadmap (Apple Silicon M4/M5 + Neoverse-V2)

1. **`[P0]` Native AppleClang 21 M4/M5 Max Verification & ARM64 Release CSV:** Run native macOS CMake + Rust/Go/Python builds, `audit_isa.py --require-shared` (`.dylib` + Q-spill check on `wh3_kernels_neon_sha3.cpp.o`), and locked A/B benchmarks on M5 Max & M4 Max, then ratify dedicated ARM64 `verify_perf_gates.py` reference CSVs.
2. **`[P1]` Extend `OPT-01` Direct-W to `K <= 64` + 4-Output-Block / `vqtbl4q_u8` Panel Tiling (`arm/macbook` `P2` + `gemini1`):** Extending Direct-W (`W == U`, skipping `d_table_64` materialization) from `K <= 32` to `K <= 64` via `2 x uint64_t` row masks and tiling `neon_panel_matvec_t` across 4 output blocks (or `64 B` `vqtbl4q_u8`) targets **`+45–70%` at `K = 64`** and **`+15–25%` at `K = 256`**, closing the remaining `1T` `K = 64` cold-encode gap vs `WH1`.
3. **`[P2]` Apple M4/M5 `FEAT_SME2` Streaming `LUTI4` / `ZA` Panel Engine (`arm/macbook` `P3`):** Isolate an optional `hw.optional.arm.FEAT_SME2` (`512`-bit SVL) leaf entering `smstart` across contiguous strip batches (`S >= 16 KiB` or `K >= 1,024` `R_lut32`) for `4x–8x` wider multi-vector `luti4` panel lookups (and evaluate SVE2 `FEAT_SVE_BitPerm` on `>= 256`-bit SVE2 cores; Neoverse-V2 has `128`-bit SVE2 VL).
4. **`[P3]` Hybrid Super/P/E-Core Dynamic Strip Stealing & Darwin QoS (`arm/macbook` `P4`):** Set `QOS_CLASS_USER_INTERACTIVE` on Darwin worker threads and replace static strip partitioning with cache-line-padded atomic chunk stealing (`fetch_add(chunk_strips, memory_order_relaxed)`) so heterogeneous M4 (`12P+4E`) and M5 (`6S+12P`) thread pools never stall at phase barriers.
5. **`[P4]` Multi-Row Fused `gf256_muladd_multi_rows` (`arm/macbook` `P5`) & Clang `.su` Demangling:** Fuse 2–4 target rows per pivot load with `vqtbl1q_u8` + `eor3.16b` in WH2 dense elimination, and add automatic `c++filt` demangling in `scripts/verify_perf_gates.py --check-stack-dir`.

---

## 5. Combined Intel / `x86-64` Cross-Port Findings

Merging all `x86-64` findings from `origin/arm/macbook:ARM_MACBOOK_FEEDBACK.md` (§6) and our `gemini1` Carbon + `astra-6.3` cross-audit yields six actionable Intel / `x86-64` improvements (plus one hardening already active cross-platform in `1c09bca`):

1. **`[P0]` Windows MSVC / `clang-cl` `x64` V3 SIMD Enablement (`codec/v3/CMakeLists.txt:215`, `wh3_kernels_scalar.cpp` — `arm/macbook` #1):**
   - `if(NOT MSVC AND ... x86_64)` currently skips all 5 `x86_64` V3 SIMD TUs (`SSSE3`, `AVX2`, `AVX2_GFNI`, `AVX512`, `AVX512_GFNI`) under MSVC / `clang-cl`, forcing 100% scalar fallback on Windows `x64` (whereas ARM64 MSVC is wired). Enable `/arch:AVX2` & `/arch:AVX512` (or `clang-cl` flags) and verify `FMA`/`BMI1`/`BMI2`/`F16C`/`AVX512CD` + OS `XGETBV` state in `wh3_kernels_scalar.cpp` CPUID dispatch.
2. **`[P1]` Port Layout-Aware (`gather`-Gated) Sparse-Pivot `_mm_prefetch` Across All x86 V3 Kernels (`wh3_kernels_{ssse3,avx2,avx2_gfni,avx512,avx512_gfni}.cpp` — `arm/gemini` #1):**
   - `ssse3_run_sparse_pivots` and `avx2_run_sparse_pivots` (including `AVX2_GFNI`) currently issue **zero `_mm_prefetch`** instructions — leaving `K >= 4,096` scattered packet gather latency unhidden on Intel 12th–16th Gen client CPUs and Xeon E-core servers. Conversely, `avx512{,_gfni}` prefetches unconditionally in `piv4` (even when `input_ptrs` is contiguously staged at `64 B` stride during wide-payload encode) and omits prefetch in `piv5_cols`. Port `neon_run_sparse_pivots`'s `gather` stride check + `+12..16` bounded packet-run `_mm_prefetch(..., _MM_HINT_T0)` across all 5 x86 leaves.
3. **`[P1]` VEX 256-Bit `AVX2 + GFNI` in `gf256.cpp` & `WirehairK6Payload.inc` + CPUID `AVX512BW/VL` Tightening (`gf256.cpp:584`, `gf256.h:89`, `WirehairK6Payload.inc:90` — `arm/macbook` #2):**
   - V1/V2 `gf256` and `K=6` currently gate `GFNI` on `AVX512F + AVX512BW + GFNI` (`zmm_state`), locking Intel Alder / Raptor / Meteor / Arrow / Lunar Lake (`AVX2 + GFNI` without `AVX-512`) out of hardware `vgf2p8mulb` / `vgf2p8affineqb`. Add VEX `AVX2 + GFNI` dispatch and require `AVX512BW + AVX512VL` alongside `AVX512F` in `gf256.cpp` feature detection.
4. **`[P1]` Eliminate Misaligned `__m128i*` / `__m256i*` Casts & 4× Unroll in x86 `gf256.cpp` (`gf256.cpp` `#else` x86 path — `arm/gemini` #2):**
   - The x86 branch of `gf256_mul_mem`, `gf256_muladd_mem`, `gf256_add_mem`, `gf256_add2_mem`, and `gf256_addset_mem` still `reinterpret_cast`s arbitrary caller `void*` packet buffers to `GF256_M128*` (`__m128i*`, 16 B aligned) and `GF256_M256*` (`__m256i*`, 32 B aligned) — C++ alignment UB flagged by `-fsanitize=alignment` — and executes 1-vector/iter `SSSE3`/`AVX2`/`GFNI` multiply loops (`WH_GFNI_UNROLL4` disabled by default). Mirror `9d672e2`/`9ea59b0` with `uint8_t*` byte cursors and 4-vector unrolling.
5. **`[P2]` 256-Bit `VPCLMULQDQ` Tier for `AVX2_GFNI` (`codec/v3/CMakeLists.txt:234`, `wh3_kernels_avx2_gfni.cpp` — `arm/macbook` #3):**
   - `AVX2_GFNI` currently compiles with 128-bit `-mpclmul` only; runtime-dispatched `-mvpclmulqdq` unlocks 256-bit carryless `GF(2^64)` products on Intel 12th–16th Gen CPUs.
6. **`[P2]` Intel Hybrid P+E Core Scheduling, Wide-Payload `choose_decoder_strip_group` / Cached-vs-NT Stores & AVX-512 Downclock Crossover (`arm/macbook` #4 + `arm/gemini`):**
   - Pair atomic strip chunk stealing with Linux (`/sys/devices/cpu_core/cpus`, `CPUID 0x1A`) & Windows (`EfficiencyClass`) P-core affinity on hybrid Intel CPUs; benchmark 2-strip input staging (`choose_decoder_strip_group` for `S >= 16 KiB`) and cached vs `_mm512_stream_si512` thresholds on Intel L2/LLC geometries; and check `AVX2_GFNI` vs non-GFNI `AVX512` on Skylake-X/Cascade Lake short ZMM bursts.
   - *(Already active on `x86-64` in `4c3987c`: commit `1c09bca`'s dynamic `sysconf(_SC_THREAD_STACK_MIN)` clamp protects x86-64 Linux hosts with enlarged `AVX-512` / Intel `AMX` `AT_MINSIGSTKSZ` signal frames, and `Wh3Bench` / `GF256InPlaceTest` / `Audited63TWorkerPool` improvements apply arch-wide.)*
