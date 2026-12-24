# Wirehair V3 Benchmarks

Complete end-to-end throughput (`GB/s` = `10^9 B/s`), per-message latency (`µs` / `ms`), zero-copy memory footprint, exact-`K` recovery rate, multi-thread scaling, multi-ISA dispatch, and ARM64 (Linux Neoverse-V2 & Apple M5 Max) measurements for **Wirehair V3 (`WIREHAIR_3.0`)**.

## Metrics and methodology

All x86-64 tables below are generated verbatim from pinned single-core and multi-core CSVs in [`results/`](results/) measured on an idle **AMD Ryzen Threadripper 9980X** (`Clang 20`, `PGO=OFF` by default). **Loss (`10%`, `50%`, `99%`)** means the percentage of original packets dropped in the simulation before supplying replacement repair packets, and **throughput (`GB/s`)** measures how fast the CPU processes the message (`K * S`) once the necessary packets are available. Wirehair V3 recorded zero hot-path heap allocations (`hot_alloc = 0`). Every decoded message was checked byte-for-byte. Timed encoding checked the final repair chunk against reference data, and standalone batch emission checked every emitted repair.

- **Cold Encode (`GB/s` & elapsed time):** One-shot end-to-end sender throughput — fresh encoder creation, full symbolic/algebraic solve, and emitting all `max(1, floor(K * loss_pct / 100))` replacement packets. In the RFC 6330 shootout, `cberner/raptorq`'s internal static plan cache is explicitly bypassed so every codec runs genuinely cold.
- **Warm Encode (`GB/s`):** The sender calls `wirehair_v3_encoder_init_with_plan` and emits replacement packets with `wirehair_v3_encoder_emit_range`. Plan compilation for a given profile, `K` and seed is outside the timed interval.
- **Batch Repair Emit (`GB/s`):** Throughput of `emit_range` for `min(K, 4096)` sequential repairs after preparation. Both `emit_range` and the explicit-ID `emit_repairs` write strided output.
- **Full End-to-End Decode (`GB/s` & elapsed time):** Fresh decoder creation, ingesting `K` received packets across the simulated original-packet loss mask (plus any needed extra repair packets), solving, and reconstructing all `K * S` output bytes.
- **Solve-Only `try_decode` (`GB/s`):** Algorithmic solve + reconstruction step after packets have already been staged zero-copy into `reserve_slot` / `commit_slot` buffers.
- **Decoder RAM (`×` message size):** Estimated live decoder memory divided by `K * S` (`1.00×` = output message buffer alone; lower is better). In the shootout, Wirehair V3 counts output buffer plus exact decoder arena (`dr.arena_bytes`), `ursoid-tech/nanorq` counts the output buffer plus calculated decoder workspace, matrix storage, and schedule storage, and `cberner/raptorq` counts tracked peak heap allocations adjusted for unused packet buffers.
- **Exact-`K` Recovery (`K+0 %`):** Percentage of deterministic recovery trials where recovery succeeds at the exact original packet count `K` (`0` extra packets = `0%` packet overhead). All `60` Wirehair V3 throughput tests in `wh3_vs_raptorq_9980x.csv` recovered without an extra packet, and a separate `1,080`-trial deterministic recovery sweep (`21` `(K, loss)` combinations at `S = 64 B`, reused across packet sizes) also succeeded at `K+0` every time (for reference, IETF RFC 6330 §5.8 specifies average RaptorQ decoder failure ceilings under uniform random ESI sampling of $`\le 1\%`$ at exact $`K'`$, $`\le 0.01\%`$ at $`K' + 1`$, and $`\le 0.0001\%`$ at $`K' + 2`$, while `nanorq` and `cberner/raptorq` each missed `3 / 1,065 = 0.28%` deterministic recovery trials at `K+0` and `0 / 1,065` at `K+1`).

---

## 1. Wirehair V3 vs. RFC 6330 RaptorQ (`1T`, `PGO=OFF`)

Apples-to-apples single-thread shootout ([`bench/raptorq_shootout/`](bench/raptorq_shootout/), [`results/wh3_vs_raptorq_9980x.csv`](results/wh3_vs_raptorq_9980x.csv)) inside one unified binary with `AVX-512+GFNI` verified active across all three codecs: **Wirehair V3 (`WIREHAIR_3.0`)**, [`ursoid-tech/nanorq`](https://github.com/ursoid-tech/nanorq) (`@873ce182`, C11), and [`cberner/raptorq`](https://github.com/cberner/raptorq) (`@3bec7755`, Rust).

![Wirehair V3 vs RFC 6330 RaptorQ](docs/charts/wh3_vs_raptorq.png)

### 1.1 UDP MTU Packets (`S = 1,408 B`, `50%` Packet Loss)

| `K` | Message | Wirehair V3 Enc / Dec | V3 Time (Enc / Dec) | `nanorq` Enc / Dec | `cberner/raptorq` Enc / Dec | V3 vs. `nanorq` | V3 vs. `raptorq` | Decoder RAM (V3 / `nrq` / `rq`) |
| ---: | ---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `64` | `90.1 KB` | **3.74 / 3.08 GB/s** | `24.1 µs` / `29.2 µs` | 3.24 / 3.18 GB/s | 1.58 / 1.66 GB/s | **1.15×** / 0.97× | **2.36× / 1.85×** | **2.14×** / 3.34× / 5.08× |
| `256` | `360.4 KB` | **5.49 / 5.19 GB/s** | `65.7 µs` / `69.4 µs` | 3.44 / 3.21 GB/s | 1.46 / 1.42 GB/s | **1.60× / 1.62×** | **3.76× / 3.67×** | **1.38×** / 2.89× / 4.42× |
| `1,024` | `1.44 MB` | **5.44 / 5.16 GB/s** | `265.2 µs` / `279.4 µs` | 2.34 / 2.12 GB/s | 1.20 / 1.17 GB/s | **2.32× / 2.43×** | **4.52× / 4.42×** | **1.14×** / 2.77× / 4.28× |
| `4,096` | `5.77 MB` | **4.32 / 4.18 GB/s** | `1.34 ms` / `1.38 ms` | 1.98 / 1.99 GB/s | 1.13 / 1.16 GB/s | **2.18× / 2.10×** | **3.80× / 3.61×** | **1.09×** / 2.73× / 4.15× |
| `16,384` | `23.07 MB` | **2.59 / 2.61 GB/s** | `8.90 ms` / `8.84 ms` | 1.28 / 1.13 GB/s | 0.73 / 0.66 GB/s | **2.03× / 2.32×** | **3.54× / 3.97×** | **1.09×** / 2.73× / 4.13× |
| `56,403` | `79.42 MB` | **1.74 / 1.67 GB/s** | `45.54 ms` / `47.62 ms` | 0.69 / 0.64 GB/s | 0.38 / 0.36 GB/s | **2.52× / 2.60×** | **4.65× / 4.59×** | **1.08×** / 2.74× / 4.19× |
| `262,144` | `369.10 MB` | **1.04 / 1.08 GB/s** | `354.11 ms` / `342.01 ms` | — | — | — | — | **1.10×** / — / — |

*`—` exceeds RFC 6330's `K_max = 56,403` single-block limit. Across `K = 1,024–56,403`, Wirehair V3 is **3.54×–4.65×** faster on cold encode and **3.61×–4.59×** faster on full decode than `cberner/raptorq` (**2.03×–2.52×** / **2.10×–2.60×** vs. `nanorq`), winning every shared cold-encode comparison and every shared full-decode comparison for `K >= 256` (`K = 64` decode is `3.08` vs. `3.18 GB/s` `nanorq`).*

### 1.2 Bulk Chunks (`S = 65,472 B` Max-Aligned RFC 6330 `u16`, `50%` Packet Loss)

RFC 6330 §3.3.2 encodes symbol size `T` in `16` bits (`T <= 65,535`), so `65,472 B` is the largest `64`-byte-aligned payload supported by `cberner/raptorq`:

| `K` | Message | Wirehair V3 Enc / Dec | V3 Time (Enc / Dec) | `nanorq` Enc / Dec | `cberner/raptorq` Enc / Dec | V3 vs. `nanorq` | V3 vs. `raptorq` | Decoder RAM (V3 / `nrq` / `rq`) |
| ---: | ---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `64` | `4.19 MB` | **5.85 / 5.14 GB/s** | `716.2 µs` / `815.3 µs` | 3.30 / 3.31 GB/s | 2.72 / 2.68 GB/s | **1.78× / 1.55×** | **2.15× / 1.92×** | **1.53×** / 2.46× / 3.45× |
| `256` | `16.76 MB` | **3.68 / 6.88 GB/s** | `4.55 ms` / `2.44 ms` | 3.18 / 2.89 GB/s | 2.13 / 2.07 GB/s | **1.16× / 2.38×** | **1.73× / 3.33×** | **1.14×** / 2.17× / 3.16× |
| `1,024` | `67.04 MB` | **3.20 / 4.64 GB/s** | `20.97 ms` / `14.46 ms` | 1.60 / 1.56 GB/s | 0.97 / 1.02 GB/s | **1.99× / 2.96×** | **3.30× / 4.53×** | **1.04×** / 2.09× / 3.08× |
| `4,096` | `268.17 MB` | **3.30 / 4.13 GB/s** | `81.27 ms` / `64.88 ms` | 1.32 / 1.29 GB/s | 0.85 / 0.88 GB/s | **2.51× / 3.21×** | **3.89× / 4.70×** | **1.01×** / 2.05× / 3.04× |
| `16,384` | `1.07 GB` | **2.96 / 2.83 GB/s** | `362.49 ms` / `379.16 ms` | 1.15 / 1.13 GB/s | 0.75 / 0.80 GB/s | **2.57× / 2.50×** | **3.97× / 3.54×** | **1.00×** / 2.04× / 3.03× |
| `56,403` | `3.69 GB` | **2.21 / 2.37 GB/s** | `1.67 s` / `1.56 s` | 0.99 / 0.97 GB/s | 0.66 / 0.72 GB/s | **2.23× / 2.46×** | **3.37× / 3.30×** | **1.00×** / 2.03× / 3.02× |

*At exact `S = 65,536 B` (`64 KiB`, unsupported by `cberner/raptorq`'s `u16` symbol limit), Wirehair V3 runs **2.05–5.68 GB/s** cold encode (`1.18×–2.49×` vs. `nanorq`) and **1.16–6.04 GB/s** full decode (`1.20×–2.65×` vs. `nanorq`) across `K = 64–56,403` at `50%` loss, and scales to `K = 262,144` (`17.18 GB` single block) at **1.32 / 0.74 GB/s** with **`1.00×`** (`1.002×`) live decoder RAM. Across the entire `wh3_vs_raptorq_9980x.csv` matrix (`10%`, `50%`, and `99%` loss across `S in {1,408, 65,472, 65,536}`), Wirehair V3 won every shared encode comparison and every shared decode comparison except `S = 1,408 B, K = 64, 50%` loss (`3.08 GB/s` V3 vs. `3.18 GB/s` `nanorq`). All `60` Wirehair V3 throughput tests recovered without an extra packet (`hot_alloc = 0`), and the separate `1,080`-trial deterministic recovery sweep succeeded at `K+0` (`100.00%`) every time.*

### 1.3 Opt-In Profile-Guided Optimization (`WH_PGO_MODE=USE`, `S = 1,408 B`, `50%` Loss)

Release builds leave PGO **OFF** by default. The archived balanced-PGO reference run on `Clang 20` ([`results/wh3_vs_raptorq_pgo_9980x.csv`](results/wh3_vs_raptorq_pgo_9980x.csv), trained across balanced `Pc16` + `Pc32` block counts) yields:

| `K` | Wirehair V3 (`PGO=USE`) Enc / Dec | V3 Batch Repair Emit | `nanorq` Enc / Dec | `cberner/raptorq` Enc / Dec |
| ---: | :---: | :---: | :---: | :---: |
| `64` | **4.57 / 3.72 GB/s** | **42.85 GB/s** | 3.52 / 3.42 GB/s | 1.71 / 1.76 GB/s |
| `128` | **5.27 / 5.00 GB/s** | **46.14 GB/s** | 3.63 / 3.45 GB/s | 1.53 / 1.54 GB/s |
| `256` | **5.59 / 5.32 GB/s** | **43.26 GB/s** | 3.66 / 3.42 GB/s | 1.56 / 1.51 GB/s |
| `512` | **5.54 / 5.07 GB/s** | **35.65 GB/s** | 3.29 / 3.12 GB/s | 1.23 / 1.44 GB/s |
| `1,024` | **5.63 / 5.58 GB/s** | **32.13 GB/s** | 2.52 / 2.29 GB/s | 1.28 / 1.27 GB/s |
| `4,096` | **4.61 / 4.57 GB/s** | **31.13 GB/s** | 2.12 / 2.14 GB/s | 0.93 / 1.24 GB/s |
| `16,384` | **2.71 / 2.86 GB/s** | **15.59 GB/s** | 1.32 / 1.18 GB/s | 0.83 / 0.73 GB/s |
| `56,403` | **1.85 / 1.77 GB/s** | **8.52 GB/s** | 0.71 / 0.67 GB/s | 0.39 / 0.39 GB/s |

---

## 2. Single-Thread Throughput Across `K = 64`–`262,144` (`1T`, `AVX-512+GFNI`, `50%` Loss)

Measured with `wh3_bench` on the pinned **AMD Ryzen Threadripper 9980X** ([`results/wh3_final_release_9980x.csv`](results/wh3_final_release_9980x.csv), `50%` simulated original-packet loss, `hot_alloc = 0`, reporting both one-shot **Cold Encode / Full End-to-End Decode** and reusable-plan **Warm Encode / Solve-Only `try_decode`** across both the `Pc16` (`K <= 58,368`) and `Pc32` (`K >= 58,369`) regimes):

### 2.1 Single-Thread UDP MTU (`S = 1,408 B`, `50%` Loss)

| `K` | Message | Cold Enc / Full Dec | Warm Enc / `try_decode` | Batch Repair Emit | Live Decoder RAM |
| ---: | ---: | :---: | :---: | :---: | :---: |
| `64` | `90.1 KB` | **4.05 / 3.52 GB/s** | 7.61 / 3.78 GB/s | 49.16 GB/s | `2.137×` |
| `256` | `360.4 KB` | **5.99 / 5.54 GB/s** | 9.81 / 6.21 GB/s | 45.91 GB/s | `1.378×` |
| `1,024` | `1.44 MB` | **5.16 / 5.02 GB/s** | 8.62 / 5.61 GB/s | 35.04 GB/s | `1.136×` |
| `4,096` | `5.77 MB` | **4.10 / 3.85 GB/s** | 6.89 / 4.79 GB/s | 29.65 GB/s | `1.089×` |
| `16,384` | `23.07 MB` | **2.53 / 2.37 GB/s** | 3.28 / 3.28 GB/s | 9.89 GB/s | `1.086×` |
| `60,000` | `84.48 MB` | **1.78 / 1.77 GB/s** | 2.19 / 2.25 GB/s | 8.73 GB/s | `1.090×` |
| `65,536` | `92.27 MB` | **1.75 / 1.87 GB/s** | 2.14 / 2.41 GB/s | 8.54 GB/s | `1.094×` |
| `262,144` | `369.10 MB` | **1.05 / 1.10 GB/s** | 1.31 / 1.26 GB/s | 4.78 GB/s | `1.095×` |

### 2.2 Single-Thread Bulk Chunks (`S = 65,536 B`, `50%` Loss)

| `K` | Message | Cold Enc / Full Dec | Warm Enc / `try_decode` | Batch Repair Emit | Live Decoder RAM |
| ---: | ---: | :---: | :---: | :---: | :---: |
| `64` | `4.19 MB` | **4.95 / 5.07 GB/s** | 5.90 / 5.75 GB/s | 31.76 GB/s | `1.526×` |
| `256` | `16.78 MB` | **3.47 / 5.78 GB/s** | 3.72 / 7.24 GB/s | 9.19 GB/s | `1.139×` |
| `1,024` | `67.11 MB` | **3.15 / 4.51 GB/s** | 3.18 / 5.77 GB/s | 6.73 GB/s | `1.037×` |
| `4,096` | `268.44 MB` | **3.26 / 3.51 GB/s** | 3.28 / 4.25 GB/s | 6.54 GB/s | `1.013×` |
| `16,384` | `1.07 GB` | **2.92 / 3.28 GB/s** | 2.92 / 3.92 GB/s | 9.01 GB/s | `1.012×` |

### 2.3 Large-`K` In-L3 Backward-Unpeel & Monotonic Multi-Strip Slab (`S = 4 KiB`–`64 KiB`, `50%` Loss)

At large block counts (`K = 16,384`–`262,144`) with multi-kilobyte chunks (`S > 2,048 B`), random `4 KiB` STLB page walks across scattered input packets historically dominated Pass-2 payload reconstruction. Wirehair V3 gathers `G in {2, 4, 8}` `64`-byte strips monotonically into an L3-resident slab once, solves Pass 1, reconstructs $`b = L \cdot y`$ **backward in-place inside L3** (zero second DRAM gather), runs the binary pencil + forward repeel in L3, and scatters all `G` solved strips while destination pages remain L1-DTLB hot ([`results/wh3_large_k_l3_9980x.csv`](results/wh3_large_k_l3_9980x.csv)):

![Wirehair V3 Large-K In-L3 Backward-Unpeel and Monotonic Slab Speedup](docs/charts/wh3_large_k_l3.png)

| Chunk `S` | `K` | Message | Threads | Full Decode (Prior → In-L3) | Solve `try_decode` (Prior → In-L3) | Batch Repair Emit | Live Decoder RAM |
| ---: | ---: | ---: | :---: | :---: | :---: | :---: | :---: |
| `4 KiB` | `16,384` | `67.11 MB` | `1T` | 1.74 → **3.12 GB/s** (**1.79×**) | 1.98 → **3.95 GB/s** (**2.00×**) | **9.52 GB/s** (`1.49×`) | `1.069×` |
| `4 KiB` | `65,536` | `268.44 MB` | `1T` | 1.10 → **2.52 GB/s** (**2.29×**) | 1.19 → **3.05 GB/s** (**2.57×**) | **8.25 GB/s** (`1.64×`) | `1.070×` |
| `4 KiB` | `262,144` | `1.07 GB` | `1T` | 0.92 → **1.36 GB/s** (**1.48×**) | 0.98 → **1.50 GB/s** (**1.53×**) | **4.41 GB/s** (`1.00×`) | `1.052×` |
| `16 KiB` | `16,384` | `268.44 MB` | `1T` | 1.78 → **3.13 GB/s** (**1.76×**) | 1.97 → **3.78 GB/s** (**1.92×**) | **9.10 GB/s** (`1.48×`) | `1.040×` |
| `16 KiB` | `65,536` | `1.07 GB` | `1T` | 1.13 → **2.34 GB/s** (**2.07×**) | 1.21 → **2.69 GB/s** (**2.22×**) | **7.96 GB/s** (`1.69×`) | `1.022×` |
| `16 KiB` | `262,144` | `4.29 GB` | `1T` | 0.91 → **1.48 GB/s** (**1.63×**) | 0.96 → **1.62 GB/s** (**1.69×**) | **3.69 GB/s** (`0.95×`) | `1.013×` |
| `64 KiB` | `16,384` | `1.07 GB` | `1T` | 1.74 → **3.25 GB/s** (**1.87×**) | 1.90 → **3.88 GB/s** (**2.04×**) | **9.02 GB/s** (`1.48×`) | `1.012×` |
| `64 KiB` | `65,536` | `4.29 GB` | `1T` | 1.12 → **2.05 GB/s** (**1.84×**) | 1.18 → **2.30 GB/s** (**1.94×**) | **7.82 GB/s** (`1.71×`) | `1.006×` |
| `4 KiB` | `16,384` | `67.11 MB` | `8T` (1 CCD) | 4.58 → **6.22 GB/s** (**1.36×**) | 6.75 → **11.06 GB/s** (**1.64×**) | **23.13 GB/s** (`0.98×`) | `1.160×` |
| `16 KiB` | `16,384` | `268.44 MB` | `8T` (1 CCD) | 5.15 → **8.21 GB/s** (**1.59×**) | 7.19 → **14.98 GB/s** (**2.08×**) | **12.68 GB/s** (`0.99×`) | `1.041×` |
| `16 KiB` | `65,536` | `1.07 GB` | `8T` (1 CCD) | 4.54 → **4.57 GB/s** (**1.01×**) | 6.08 → **6.12 GB/s** (**1.01×**) | **13.40 GB/s** (`1.22×`) | `1.039×` |

*At `S <= 2,048 B` (`S = 1,408 B` UDP MTU), both `1T` and `8T` add **`+0 B`** to decoder arena requirements (`1.086×–1.095×` live decoder RAM across `K = 16,384–262,144`), while `8T` at `S >= 4 KiB` reuses the worker strip-scratch region (`+0 B` at `K >= 65,536` and `S = 64 KiB`).*

---

## 3. Multi-Thread Scaling (`8T` & `63T`, `50%` Loss)

Wirehair V3 partitions payloads into independent `64`-byte strips across caller-provided thread pools (`exec.parallel_for`, `1..63` workers, zero background threads, `<= 12,288 B` audited worker stack frames):

![Wirehair V3 Multi-Thread Scaling](docs/charts/wh3_mt_scaling.png)

| Packet Size `S` | `K` | Message | Threads | Cold Encode | Warm Encode | Batch Repair Emit | Solve `try_decode` | Full Decode | Decoder RAM |
| :--- | ---: | ---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| MTU (`1,408 B`) | `64` | `90.1 KB` | `8T` | **6.20 GB/s** | 22.66 GB/s | 58.44 GB/s | 6.41 GB/s | **5.54 GB/s** | `3.38×` |
| MTU (`1,408 B`) | `256` | `360.4 KB` | `8T` | **11.28 GB/s** | 38.53 GB/s | 95.71 GB/s | 11.67 GB/s | **9.43 GB/s** | `2.15×` |
| MTU (`1,408 B`) | `1,024` | `1.44 MB` | `8T` | **13.73 GB/s** | 49.83 GB/s | 164.53 GB/s | 14.40 GB/s | **11.11 GB/s** | `1.55×` |
| MTU (`1,408 B`) | `4,096` | `5.77 MB` | `8T` | **10.01 GB/s** | 51.55 GB/s | 249.72 GB/s | 10.01 GB/s | **6.59 GB/s** | `1.48×` |
| MTU (`1,408 B`) | `16,384` | `23.07 MB` | `8T` | **6.96 GB/s** | 16.21 GB/s | 38.81 GB/s | 8.04 GB/s | **4.38 GB/s** | `1.45×` |
| MTU (`1,408 B`) | `60,000` | `84.48 MB` | `8T` | **5.12 GB/s** | 10.70 GB/s | 24.06 GB/s | 5.80 GB/s | **3.43 GB/s** | `1.45×` |
| MTU (`1,408 B`) | `65,536` | `92.27 MB` | `8T` | **5.12 GB/s** | 10.57 GB/s | 25.05 GB/s | 5.81 GB/s | **3.46 GB/s** | `1.45×` |
| MTU (`1,408 B`) | `262,144` | `369.10 MB` | `8T` | **3.31 GB/s** | 7.98 GB/s | 24.04 GB/s | 3.65 GB/s | **2.55 GB/s** | `1.45×` |
| MTU (`1,408 B`) | `1,024` | `1.44 MB` | `63T` | **10.61 GB/s** | 32.34 GB/s | 119.27 GB/s | 12.09 GB/s | **9.41 GB/s** | `1.55×` |
| MTU (`1,408 B`) | `4,096` | `5.77 MB` | `63T` | **7.28 GB/s** | 21.30 GB/s | 51.28 GB/s | 8.25 GB/s | **6.14 GB/s** | `1.48×` |
| MTU (`1,408 B`) | `16,384` | `23.07 MB` | `63T` | **7.30 GB/s** | 23.86 GB/s | 41.06 GB/s | 7.58 GB/s | **4.19 GB/s** | `2.18×` |
| MTU (`1,408 B`) | `60,000` | `84.48 MB` | `63T` | **5.29 GB/s** | 15.87 GB/s | 22.86 GB/s | 6.23 GB/s | **3.56 GB/s** | `2.16×` |
| MTU (`1,408 B`) | `65,536` | `92.27 MB` | `63T` | **5.27 GB/s** | 15.69 GB/s | 22.91 GB/s | 6.05 GB/s | **3.53 GB/s** | `2.17×` |
| MTU (`1,408 B`) | `262,144` | `369.10 MB` | `63T` | **3.27 GB/s** | 9.35 GB/s | 18.09 GB/s | 3.31 GB/s | **2.36 GB/s** | `1.60×` |
| Bulk (`65,536 B`) | `64` | `4.19 MB` | `8T` | **26.56 GB/s** | 31.64 GB/s | 84.95 GB/s | 36.06 GB/s | **20.07 GB/s** | `1.66×` |
| Bulk (`65,536 B`) | `256` | `16.78 MB` | `8T` | **10.79 GB/s** | 19.69 GB/s | 34.41 GB/s | 40.74 GB/s | **16.80 GB/s** | `1.22×` |
| Bulk (`65,536 B`) | `1,024` | `67.11 MB` | `8T` | **11.52 GB/s** | 12.05 GB/s | 19.13 GB/s | 26.55 GB/s | **11.50 GB/s** | `1.07×` |
| Bulk (`65,536 B`) | `4,096` | `268.44 MB` | `8T` | **9.63 GB/s** | 9.85 GB/s | 21.80 GB/s | 19.94 GB/s | **10.06 GB/s** | `1.04×` |
| Bulk (`65,536 B`) | `16,384` | `1.07 GB` | `8T` | **11.67 GB/s** | 11.88 GB/s | 30.32 GB/s | 13.92 GB/s | **8.20 GB/s** | `1.01×` |

---

## 4. Loss-Rate Stability (`10%`–`99%`) & Zero-Copy Memory Overhead (`1T`)

Full end-to-end single-core decode throughput across `10%`, `50%`, and `99%` simulated original-packet loss, together with exact zero-copy decoder arena overhead (`32` extra repair slots in `Wh3Bench`, `hot_alloc = 0`):

![Wirehair V3 Full Decode Loss Stability and Zero-Copy RAM Overhead](docs/charts/wh3_loss_and_ram.png)

| Packet Size `S` | `K` | `10%` Loss Full Dec | `50%` Loss Full Dec | `99%` Loss Full Dec | `L99 / L10` Retention | Decoder Arena | Live Decoder RAM (`%` Overhead) |
| :--- | ---: | :---: | :---: | :---: | :---: | ---: | :---: |
| MTU (`1,408 B`) | `64` | 3.88 GB/s | 3.52 GB/s | **3.74 GB/s** | **96.6%** | `100.1 KiB` | **2.137×** (`+113.7%`) |
| MTU (`1,408 B`) | `256` | 5.67 GB/s | 5.54 GB/s | **4.97 GB/s** | **87.7%** | `132.9 KiB` | **1.378×** (`+37.8%`) |
| MTU (`1,408 B`) | `1,024` | 5.34 GB/s | 5.02 GB/s | **4.60 GB/s** | **86.1%** | `191.3 KiB` | **1.136×** (`+13.6%`) |
| MTU (`1,408 B`) | `4,096` | 4.11 GB/s | 3.85 GB/s | **3.55 GB/s** | **86.5%** | `498.5 KiB` | **1.089×** (`+8.9%`) |
| MTU (`1,408 B`) | `16,384` | 2.45 GB/s | 2.37 GB/s | **2.35 GB/s** | **95.7%** | `1,931.6 KiB` | **1.086×** (`+8.6%`) |
| MTU (`1,408 B`) | `60,000` | 1.86 GB/s | 1.77 GB/s | **1.67 GB/s** | **90.0%** | `7,391.2 KiB` | **1.090×** (`+9.0%`) |
| MTU (`1,408 B`) | `65,536` | 1.96 GB/s | 1.87 GB/s | **1.75 GB/s** | **89.2%** | `8,499.3 KiB` | **1.094×** (`+9.4%`) |
| MTU (`1,408 B`) | `262,144` | 1.17 GB/s | 1.10 GB/s | **1.03 GB/s** | **87.9%** | `34,312.4 KiB` | **1.095×** (`+9.5%`) |
| Bulk (`65,536 B`) | `64` | 6.29 GB/s | 5.07 GB/s | **4.80 GB/s** | **76.4%** | `2,155.2 KiB` | **1.526×** (`+52.6%`) |
| Bulk (`65,536 B`) | `256` | 6.41 GB/s | 5.78 GB/s | **4.85 GB/s** | **75.5%** | `2,276.8 KiB` | **1.139×** (`+13.9%`) |
| Bulk (`65,536 B`) | `1,024` | 4.89 GB/s | 4.51 GB/s | **4.05 GB/s** | **82.9%** | `2,431.9 KiB` | **1.037×** (`+3.7%`) |
| Bulk (`65,536 B`) | `4,096` | 3.89 GB/s | 3.51 GB/s | **3.40 GB/s** | **87.5%** | `3,474.9 KiB` | **1.013×** (`+1.3%`) |
| Bulk (`65,536 B`) | `16,384` | 3.55 GB/s | 3.28 GB/s | **3.03 GB/s** | **85.4%** | `12,131.8 KiB` | **1.012×** (`+1.2%`) |

*At `S = 1,408 B`, `99%`-loss full decode retains **86.1%–96.6%** of `10%`-loss throughput across all `K = 64–262,144` (`75.5%–87.5%` at bulk `S = 65,536 B`), while `1T` zero-copy decoder arena overhead stays at **8.6%–9.5%** for all `K >= 4,096` at `1,408 B` and **1.2%–3.7%** for `K = 1,024–16,384` at `65,536 B`.*

---

## 5. Runtime Multi-ISA Dispatch (x86-64 `Scalar` Through `AVX-512+GFNI`)

All ten isolated runtime backends (`AVX-512+GFNI`, `AVX-512`, `AVX2+GFNI`, `AVX2`, `SSSE3`, `NEON_SHA3`, `ARMv8+Crypto NEON_PMULL`, `ARMv8.0-A NEON`, WebAssembly `WASM_SIMD128`, and portable C++20 `Scalar`) emit **bit-exact identical wire packets**. Single-thread `S = 1,408 B`, `50%` loss sweep on the pinned **9980X** ([`results/wh3_final_isa_9980x.csv`](results/wh3_final_isa_9980x.csv)):

![Wirehair V3 Multi-ISA Speedup](docs/charts/wh3_isa_speedup.png)

### 5.1 Reference Operating Point (`K = 4,096`, `S = 1,408 B`, `50%` Loss, `1T`)

| Runtime ISA Backend | Cold Encode | Warm Encode | Batch Repair Emit | Full End-to-End Decode | vs. Portable `Scalar` (Cold / Full) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `Scalar` (Portable C++20) | **1.10 GB/s** | 1.29 GB/s | 14.91 GB/s | **1.07 GB/s** | `1.0×` / `1.0×` |
| `SSSE3` (+`PCLMULQDQ`) | **2.34 GB/s** | 3.29 GB/s | 12.84 GB/s | **2.19 GB/s** | `2.1×` / `2.0×` |
| `AVX2` (+`PCLMULQDQ`) | **3.25 GB/s** | 5.06 GB/s | 21.31 GB/s | **3.04 GB/s** | `2.9×` / `2.8×` |
| `AVX2+GFNI` | **3.55 GB/s** | 5.72 GB/s | 21.11 GB/s | **3.32 GB/s** | `3.2×` / `3.1×` |
| `AVX-512` | **3.92 GB/s** | 6.36 GB/s | 29.45 GB/s | **3.68 GB/s** | `3.6×` / `3.4×` |
| **`AVX-512+GFNI`** | **4.10 GB/s** | 6.85 GB/s | 30.11 GB/s | **3.89 GB/s** | `3.7×` / `3.6×` |

### 5.2 Full x86-64 Multi-ISA Matrix (`Cold Encode / Full Decode`, `GB/s`, `S = 1,408 B`, `50%` Loss, `1T`)

| `K` | `Scalar` | `SSSE3` | `AVX2` | `AVX2+GFNI` | `AVX-512` | `AVX-512+GFNI` |
| ---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `64` | 0.28 / 0.30 | 1.20 / 1.12 | 2.05 / 1.88 | 2.79 / 2.53 | 3.32 / 2.93 | **4.06 / 3.52** |
| `256` | 0.35 / 0.66 | 1.76 / 1.86 | 3.04 / 2.77 | 4.18 / 3.97 | 4.82 / 3.74 | **6.00 / 5.54** |
| `1,024` | 0.27 / 1.13 | 1.32 / 2.48 | 2.07 / 3.64 | 3.85 / 4.03 | 3.40 / 4.66 | **5.19 / 5.04** |
| `4,096` | 1.10 / 1.07 | 2.34 / 2.19 | 3.25 / 3.04 | 3.55 / 3.32 | 3.92 / 3.68 | **4.10 / 3.89** |
| `16,384` | 1.17 / 0.93 | 1.68 / 1.36 | 2.13 / 1.60 | 2.18 / 1.65 | 2.49 / 2.29 | **2.49 / 2.31** |
| `60,000` | 0.78 / 0.68 | 1.08 / 0.89 | 1.39 / 1.17 | 1.44 / 1.20 | 1.66 / 1.77 | **1.79 / 1.79** |
| `65,536` | 0.79 / 0.68 | 1.07 / 0.92 | 1.38 / 1.24 | 1.41 / 1.27 | 1.63 / 1.83 | **1.75 / 1.88** |
| `262,144` | 0.46 / 0.33 | 0.67 / 0.53 | 0.90 / 0.76 | 0.94 / 0.78 | 1.04 / 1.08 | **1.04 / 1.10** |

---

## 6. ARM64 Performance (Linux Neoverse-V2 & Apple Silicon M5 Max)

AArch64 has three separately compiled kernels. Baseline `NEON` uses byte products and table lookups. `NEON_PMULL` adds 64-bit carry-less multiplication. Only `NEON_SHA3` uses three-input XOR (`EOR3`), and it requires both PMULL and SHA3. An unavailable explicit selection returns `WirehairV3_UnsupportedIsa`. Linux Neoverse-V2 rows below were measured bare-metal on `NEON_SHA3` (`GCC 13.3`, `64 KiB` Linux pages, `50%` loss, `PGO=OFF`, `hot_alloc = 0`); Apple M5 Max rows are preserved reference measurements (`PGO=OFF`).

| Platform | Packet Size `S` | `K` | Message | Threads | Metric (`50%` Loss) | Throughput | Approx. Time |
| :--- | :---: | ---: | ---: | :---: | :--- | :---: | :---: |
| **Linux ARM64 (Neoverse-V2)** | `1,408 B` | `1,024` | `1.44 MB` | `1T` | Warm encode (`NEON_SHA3`) | **2.17 GB/s** | `~664 µs` |
| **Linux ARM64 (Neoverse-V2)** | `1,408 B` | `1,024` | `1.44 MB` | `8T` | Warm encode (`NEON_SHA3`) | **12.72 GB/s** | `~113 µs` |
| **Linux ARM64 (Neoverse-V2)** | `1,408 B` | `1,024` | `1.44 MB` | `24T` | Warm encode (`NEON_SHA3`) | **12.48 GB/s** | `~115 µs` |
| **Linux ARM64 (Neoverse-V2)** | `1,408 B` | `4,096` | `5.77 MB` | `24T` | Warm encode (`NEON_SHA3`) | **30.13 GB/s** | `~191 µs` |
| **Linux ARM64 (Neoverse-V2)** | `65,536 B` | `4,096` | `268.44 MB` | `1T` | Solve-only decode (`try_decode`) | **1.40 GB/s** | `~192 ms` |
| **Linux ARM64 (Neoverse-V2)** | `65,536 B` | `16,384` | `1.07 GB` | `1T` | Solve-only decode (`try_decode`) | **1.14 GB/s** | `~939 ms` |
| **Linux ARM64 (Neoverse-V2)** | `65,536 B` | `1,024` | `67.11 MB` | `24T` | Warm encode / solve-only decode | **28.59 / 33.47 GB/s** | `~2.35 ms` / `~2.00 ms` |
| **Apple Silicon (M5 Max)** | `1,408 B` | `1,024` | `1.44 MB` | `1T` | Warm encode | **3.94 GB/s** | `~366 µs` |
| **Apple Silicon (M5 Max)** | `1,408 B` | `1,024` | `1.44 MB` | `8T` | Warm encode | **16.06 GB/s** | `~89.8 µs` |
| **Apple Silicon (M5 Max)** | `65,536 B` | `4,096` | `268.44 MB` | `1T` | Solve-only decode (`try_decode`) | **3.04 GB/s** | `~88.3 ms` |
| **Apple Silicon (M5 Max)** | `65,536 B` | `16,384` | `1.07 GB` | `1T` | Solve-only decode (`try_decode`) | **3.08 GB/s** | `~349 ms` |

*`Approx. Time` is computed from the unrounded throughput measurements (`(K * S) / throughput`, `1 GB/s = 10^9 B/s`; e.g., `1.07374 GB / 1.144 GB/s = ~939 ms` on Neoverse-V2 `1T, K = 16,384`). On Neoverse-V2 (`NEON_SHA3`), the corresponding one-shot `Cold encode / Full decode` rates are `1.641 / 1.610 GB/s` (`1T, K = 1,024, 1,408 B`, with `6.27 GB/s` batch repair emit — `+12.7%` over baseline `NEON` `5.57 GB/s` and `10.7×` over portable `Scalar` `0.15 GB/s` cold encode), `5.298 / 3.656 GB/s` (`8T, K = 1,024, 1,408 B`), `5.178 / 3.635 GB/s` (`24T, K = 1,024, 1,408 B`, `128.82 GB/s` batch repair emit at `K = 4,096`), `6.952 / 3.690 GB/s` (`24T, K = 4,096, 1,408 B`), `1.161 / 1.269 GB/s` (`1T, K = 4,096, 65,536 B`), `0.815 / 1.054 GB/s` (`1T, K = 16,384, 65,536 B`), and **`26.913 / 9.579 GB/s`** (`~2.49 ms` / `~7.01 ms` at `24T, K = 1,024, 65,536 B`, `115.47 GB/s` batch repair emit). Apple M5 Max figures are archived reference runs at `e3a415a`.*

---

## 7. Transactional Surplus Prevalidation (`checks_only`)

When all `K` original packets arrive directly, the decoder completes immediately without a matrix solve. When recovery requires a solve and batched socket drains (such as `recvmmsg()`) stage `1..B` surplus packets beyond `K` (`q_chk > 0` binary consistency rows or overdetermined heavy-pencil rows), Wirehair V3 runs a read-only **`checks_only` prevalidation pass** across every `64`-byte strip and unpadded tail lane before modifying staged or output data:

- **Zero memory bloat:** Adds **`+0 B`** to compiled plan layouts and decoder arena requirements, keeping maximum worker stack frames well within the `12,288 B` ceiling, while leaving the exact-`K` square-bijection fastpath unchanged.
- **Skips redundant payload reconstruction during prevalidation:** Evaluates binary (`Q_bot Y_res == 0`) and heavy-pencil (`Delta_r == 0`) consistency checks in the scalar, x86-64, and ARM64 kernels without reconstructing payload strips twice.
- **Atomic fault rejection:** If any surplus check fails, `wirehair_v3_decoder_try_decode()` returns `WirehairV3_CorruptPayload` and latches that status until reinitialization. Staged payloads and output remain intact (exercised on x86-64 ISAs by `Wh3SurplusPrevalidateTest`, including unpadded tails, `Pc32`, and multi-thread cases).

---

## 8. Reproducing Benchmarks & Regenerating Charts

```bash
set -e

# 1. Build Release binaries (with compile_commands.json for audit_isa.py) and run unit + ISA + source gates
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_EXPORT_COMPILE_COMMANDS=ON \
  -DWIREHAIR_BUILD_BENCHMARKS=ON
cmake --build build -j
(cd build && ctest --output-on-failure)
python3 -B scripts/verify_perf_gates.py --check-source .
python3 -B scripts/audit_isa.py --build-dir build

# 2. Measure the full 96-row V3 release grid, 48-row ISA sweep, and pinned 1T RaptorQ shootout
#    into a separate output directory so results/wh3_final_release_9980x.csv stays intact as the baseline
out="$PWD/build/benchmark-results"
mkdir -p "$out"

./build/wh3_bench --header > "$out/release.csv"
for loss in 10 50 99; do
  for threads in 1 8; do
    ./build/wh3_bench --threads "$threads" --loss "$loss" \
      --s 1408 --csv >> "$out/release.csv"
    for k in 64 256 1024 4096 16384; do
      ./build/wh3_bench --threads "$threads" --loss "$loss" \
        --s 65536 --k "$k" --csv >> "$out/release.csv"
    done
  done
  for k in 1024 4096 16384 60000 65536 262144; do
    ./build/wh3_bench --threads 63 --loss "$loss" \
      --s 1408 --k "$k" --csv >> "$out/release.csv"
  done
done

./build/wh3_bench --header > "$out/isa.csv"
for isa in scalar ssse3 avx2 avx2_gfni avx512 avx512_gfni; do
  ./build/wh3_bench --threads 1 --loss 50 --s 1408 \
    --isa "$isa" --csv >> "$out/isa.csv"
done

CORE=16 bench/raptorq_shootout/run_shootout.sh "$out/raptorq.csv"

# 3. Verify the 96-row candidate CSV against the distinct pinned release baseline
python3 -B scripts/verify_perf_gates.py \
  --release-mode --strict-cold-incumbent --require-hot-alloc \
  --baseline-csv results/wh3_final_release_9980x.csv \
  "$out/release.csv"

# 4. Regenerate all five 200-DPI PNG charts from the newly measured CSVs
python3 -B -W error::UserWarning scripts/plot_wh3_benchmarks.py \
  --csv "$out/release.csv" \
  --isa-csv "$out/isa.csv" \
  --raptorq-csv "$out/raptorq.csv" \
  --large-k-csv results/wh3_large_k_l3_9980x.csv \
  --out-dir "$out/charts" --require-isa
```

**Opt-in PGO workflow (`WH_PGO_MODE=OFF` by default):**
- **CMake builds:** Configure with `-DWH_PGO_MODE=GENERATE -DWH_PGO_DIR="$PWD/build/pgo"`, build, and run a balanced training workload spanning both `Pc16` (`K <= 58,368`) and `Pc32` (`K >= 58,369`). On Clang (`Clang 20`), merge the raw profiles before reconfiguring:
  ```bash
  llvm-profdata-20 merge -output="$PWD/build/pgo/default.profdata" "$PWD/build/pgo"/*.profraw
  ```
  Then reconfigure **in the same build directory** (required for GCC `.gcda` path matching) with `-DWH_PGO_MODE=USE -DWH_PGO_DIR="$PWD/build/pgo"` and rebuild.
- **Cargo RaptorQ shootout (`bench/raptorq_shootout/`):** Pass `WH_PGO_MODE=GENERATE` / `WH_PGO_MODE=USE` and `WH_PGO_DIR=/abs/path/to/pgo` as environment variables (consumed by `bindings/rust/wirehair-sys/build.rs`), running `llvm-profdata-20 merge -output="$WH_PGO_DIR/default.profdata" "$WH_PGO_DIR"/*.profraw` between the `GENERATE` training pass and the `USE` build on Clang.
