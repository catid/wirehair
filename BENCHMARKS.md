# Wirehair V3 Benchmarks

Complete end-to-end throughput (`GB/s` = `10^9 B/s`), per-message latency (`µs` / `ms`), zero-copy memory footprint, exact-`K` recovery rate, multi-thread scaling, multi-ISA dispatch, and ARM64 (Linux Neoverse-V2 & Apple M5 Max) measurements for **Wirehair V3 (`WIREHAIR_3.0`)**.

## Plain-English Metric Glossary & Fair Methodology

All x86-64 tables below are generated verbatim from pinned single-core and multi-core CSVs in [`results/`](results/) measured on an idle **AMD Ryzen Threadripper 9980X** (`Clang 20`, `PGO=OFF` by default, `hot_alloc = 0` dynamic allocations on every hot path, `100%` byte-for-byte payload verification on every repetition):

- **Cold Encode (`GB/s` & elapsed time):** One-shot end-to-end sender throughput — fresh encoder creation, full symbolic/algebraic solve, and emitting all `max(1, floor(K * loss_pct / 100))` replacement packets. In the RFC 6330 shootout, `cberner/raptorq`'s internal static plan cache is explicitly bypassed so every codec runs genuinely cold.
- **Warm Encode (`GB/s`):** Sender throughput when reusing a precompiled `WirehairV3EncoderPlan` (or `wirehair_v3_encoder_encode_block()`) for the same block count `K`.
- **Batch Repair Emit (`GB/s`):** Pure repair-packet streaming speed (`min(K, 4096)` fresh repair packets) once intermediate blocks are prepared.
- **Full End-to-End Decode (`GB/s` & elapsed time):** Fresh decoder creation, ingesting `K` received packets across the loss mask (plus any needed extra repair packets), solving, and reconstructing all `K * S` output bytes.
- **Solve-Only `try_decode` (`GB/s`):** Algorithmic solve + reconstruction step after packets have already been staged zero-copy into `reserve_slot` / `commit_slot` buffers.
- **Decoder RAM (`×` message size):** Peak live decoder memory divided by `K * S` (`1.00×` = output message buffer alone, lower is better).
- **Exact-`K` Recovery (`K+0 %`):** Percentage of deterministic trials where recovery succeeds on the exact packet count `K` (`0` extra packets = `0%` packet overhead).

---

## 1. Wirehair V3 vs. RFC 6330 RaptorQ (`1T`, `PGO=OFF`)

Apples-to-apples single-thread shootout ([`bench/raptorq_shootout/`](bench/raptorq_shootout/), [`results/wh3_vs_raptorq_9980x.csv`](results/wh3_vs_raptorq_9980x.csv)) inside one unified binary with `AVX-512+GFNI` verified active across all three codecs: **Wirehair V3 (`WIREHAIR_3.0`)**, [`ursoid-tech/nanorq`](https://github.com/ursoid-tech/nanorq) (`@873ce182`, C11), and [`cberner/raptorq`](https://github.com/cberner/raptorq) (`@3bec7755`, Rust).

![Wirehair V3 vs RFC 6330 RaptorQ](docs/charts/wh3_vs_raptorq.png)

### 1.1 UDP MTU Packets (`S = 1,408 B`, `50%` Packet Loss)

| `K` | Message | Wirehair V3 Enc / Dec | V3 Time (Enc / Dec) | `nanorq` Enc / Dec | `cberner/raptorq` Enc / Dec | V3 vs. `nanorq` | V3 vs. `raptorq` | Decoder RAM (V3 / `nrq` / `rq`) |
| ---: | ---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `64` | `90.1 KB` | **4.14 / 3.44 GB/s** | `21.8 µs` / `26.2 µs` | 3.46 / 3.37 GB/s | 1.68 / 1.71 GB/s | **1.19× / 1.02×** | **2.46× / 2.02×** | **1.89×** / 3.34× / 5.08× |
| `256` | `360.4 KB` | **5.12 / 4.83 GB/s** | `70.4 µs` / `74.6 µs` | 3.61 / 3.41 GB/s | 1.55 / 1.52 GB/s | **1.42× / 1.42×** | **3.31× / 3.17×** | **1.32×** / 2.89× / 4.42× |
| `1,024` | `1.44 MB` | **5.47 / 5.34 GB/s** | `263.8 µs` / `270.1 µs` | 2.51 / 2.26 GB/s | 1.29 / 1.24 GB/s | **2.18× / 2.36×** | **4.24× / 4.31×** | **1.13×** / 2.77× / 4.28× |
| `4,096` | `5.77 MB` | **4.39 / 4.39 GB/s** | `1.31 ms` / `1.31 ms` | 2.11 / 2.17 GB/s | 1.21 / 1.24 GB/s | **2.08× / 2.02×** | **3.63× / 3.53×** | **1.09×** / 2.73× / 4.15× |
| `16,384` | `23.07 MB` | **2.50 / 2.77 GB/s** | `9.23 ms` / `8.33 ms` | 1.39 / 1.27 GB/s | 0.77 / 0.69 GB/s | **1.80× / 2.18×** | **3.26× / 4.04×** | **1.08×** / 2.73× / 4.13× |
| `56,403` | `79.42 MB` | **1.70 / 1.73 GB/s** | `46.72 ms` / `45.98 ms` | 0.71 / 0.67 GB/s | 0.39 / 0.37 GB/s | **2.41× / 2.59×** | **4.41× / 4.62×** | **1.08×** / 2.74× / 4.19× |
| `262,144` | `369.10 MB` | **1.07 / 1.08 GB/s** | `346.51 ms` / `342.39 ms` | — | — | — | — | **1.09×** / — / — |

*`—` exceeds RFC 6330's `K_max = 56,403` single-block limit. Across `K = 1,024–56,403`, Wirehair V3 is **3.26×–4.41×** faster on cold encode and **3.53×–4.62×** faster on full decode than `cberner/raptorq` (**1.80×–2.41×** / **2.02×–2.59×** vs. `nanorq`), winning every `K >= 64` encode and decode cell.*

### 1.2 Bulk Chunks (`S = 65,472 B` Max-Aligned RFC 6330 `u16`, `50%` Packet Loss)

RFC 6330 Section 3.3.3 encodes symbol size `T` in `16` bits (`T <= 65,535`), so `65,472 B` is the largest `64`-byte-aligned payload supported by `cberner/raptorq`:

| `K` | Message | Wirehair V3 Enc / Dec | V3 Time (Enc / Dec) | `nanorq` Enc / Dec | `cberner/raptorq` Enc / Dec | V3 vs. `nanorq` | V3 vs. `raptorq` | Decoder RAM (V3 / `nrq` / `rq`) |
| ---: | ---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `64` | `4.19 MB` | **5.13 / 5.52 GB/s** | `816.1 µs` / `759.3 µs` | 3.56 / 3.58 GB/s | 2.90 / 2.78 GB/s | **1.44× / 1.54×** | **1.77× / 1.99×** | **1.52×** / 2.46× / 3.45× |
| `256` | `16.76 MB` | **3.51 / 6.71 GB/s** | `4.78 ms` / `2.50 ms` | 3.38 / 2.92 GB/s | 2.16 / 2.20 GB/s | **1.04× / 2.30×** | **1.63× / 3.06×** | **1.14×** / 2.17× / 3.16× |
| `1,024` | `67.04 MB` | **2.97 / 4.20 GB/s** | `22.54 ms` / `15.97 ms` | 1.63 / 1.58 GB/s | 0.98 / 1.04 GB/s | **1.82× / 2.66×** | **3.02× / 4.05×** | **1.04×** / 2.09× / 3.08× |
| `4,096` | `268.17 MB` | **3.02 / 3.27 GB/s** | `88.67 ms` / `81.94 ms` | 1.32 / 1.30 GB/s | 0.86 / 0.89 GB/s | **2.28× / 2.52×** | **3.50× / 3.69×** | **1.01×** / 2.05× / 3.04× |
| `16,384` | `1.07 GB` | **2.64 / 2.89 GB/s** | `406.17 ms` / `370.84 ms` | 1.15 / 1.13 GB/s | 0.75 / 0.80 GB/s | **2.31× / 2.56×** | **3.51× / 3.63×** | **1.00×** / 2.04× / 3.03× |
| `56,403` | `3.69 GB` | **2.12 / 2.55 GB/s** | `1.75 s` / `1.45 s` | 0.99 / 0.97 GB/s | 0.68 / 0.72 GB/s | **2.13× / 2.64×** | **3.09× / 3.53×** | **1.00×** / 2.03× / 3.02× |

*At exact `S = 65,536 B` (`64 KiB`, unsupported by `cberner/raptorq`'s `u16` symbol limit), Wirehair V3 runs **1.93–5.72 GB/s** cold encode (`1.11×–2.34×` vs. `nanorq`) and **1.17–6.42 GB/s** full decode (`1.21×–2.13×` vs. `nanorq`) across `K = 64–56,403` at `50%` loss, and scales to `K = 262,144` (`17.18 GB` single object) at **1.31 / 0.76 GB/s** with **`1.00×`** (`1.002×`) live decoder RAM. Across all `60` Wirehair V3 cells in `wh3_vs_raptorq_9980x.csv` (`10%`, `50%`, and `99%` loss across `S in {1,408, 65,472, 65,536}`), observed `K+0` exact-count recovery is **`100.00%`** (`0` hot allocations).*

### 1.3 Opt-In Profile-Guided Optimization (`WH_PGO_MODE=USE`, `S = 1,408 B`, `50%` Loss)

Release builds leave PGO **OFF** by default. Enabling balanced PGO on `Clang 20` ([`results/wh3_vs_raptorq_pgo_9980x.csv`](results/wh3_vs_raptorq_pgo_9980x.csv), trained across balanced `Pc16` + `Pc32` block counts) yields:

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

## 2. Wirehair V3 vs. Wirehair V2 & V1 (`1T`, `AVX-512+GFNI`)

Measured with `Wh3Bench` on the same pinned **AMD Ryzen Threadripper 9980X** ([`results/wh3_final_release_9980x.csv`](results/wh3_final_release_9980x.csv), `50%` systematic packet loss, strictly one-shot **Cold Encode** and **Full End-to-End Decode** alongside warm plan-reuse and `try_decode` columns):

![Wirehair V3 1T Cold Encode and Full Decode vs V2 and V1](docs/charts/wh3_1t_vs_v1_v2.png)

### 2.1 Single-Thread UDP MTU (`S = 1,408 B`, `50%` Loss)

| `K` | Message | V3 Cold Enc / Full Dec | V3 Warm Enc / `try_decode` | V3 Batch Emit | V2 Enc / Dec | V1 Enc / Dec | V3 vs. V2 (Cold / Full) |
| ---: | ---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `64` | `90.1 KB` | **3.84 / 3.12 GB/s** | 7.19 / 3.35 GB/s | 35.86 GB/s | 2.14 / 2.11 GB/s | 3.38 / 1.50 GB/s | **1.79× / 1.48×** |
| `256` | `360.4 KB` | **5.35 / 5.25 GB/s** | 8.91 / 5.91 GB/s | 32.81 GB/s | 1.96 / 1.83 GB/s | 3.84 / 1.54 GB/s | **2.73× / 2.87×** |
| `1,024` | `1.44 MB` | **4.89 / 4.78 GB/s** | 8.16 / 5.36 GB/s | 27.82 GB/s | 2.13 / 1.92 GB/s | 2.62 / 1.32 GB/s | **2.30× / 2.49×** |
| `4,096` | `5.77 MB` | **3.94 / 3.82 GB/s** | 6.47 / 4.61 GB/s | 25.13 GB/s | 1.73 / 1.75 GB/s | 2.15 / 1.15 GB/s | **2.28× / 2.18×** |
| `16,384` | `23.07 MB` | **2.43 / 2.14 GB/s** | 3.18 / 2.84 GB/s | 9.63 GB/s | 1.39 / 1.08 GB/s | 1.20 / 0.73 GB/s | **1.75× / 1.99×** |
| `60,000` | `84.48 MB` | **1.60 / 1.60 GB/s** | 1.94 / 1.97 GB/s | 5.04 GB/s | 0.78 / 0.61 GB/s | 0.62 / 0.42 GB/s | **2.05× / 2.63×** |
| `65,536` | `92.27 MB` | **1.58 / 1.55 GB/s** | 1.92 / 1.89 GB/s | 4.93 GB/s | — | — | — |
| `262,144` | `369.10 MB` | **1.02 / 1.08 GB/s** | 1.26 / 1.24 GB/s | 4.43 GB/s | — | — | — |

*`—` exceeds Wirehair V1/V2's `K_max = 64,000` single-block limit.*

### 2.2 Single-Thread Bulk Chunks (`S = 65,536 B`, `50%` Loss)

| `K` | Message | V3 Cold Enc / Full Dec | V3 Warm Enc / `try_decode` | V3 Batch Emit | V2 Enc / Dec | V1 Enc / Dec | V3 vs. V2 (Cold / Full) |
| ---: | ---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `64` | `4.19 MB` | **4.44 / 4.62 GB/s** | 5.14 / 5.13 GB/s | 11.60 GB/s | 1.49 / 1.26 GB/s | 3.30 / 1.53 GB/s | **2.99× / 3.65×** |
| `256` | `16.78 MB` | **3.33 / 5.64 GB/s** | 3.61 / 7.01 GB/s | 8.78 GB/s | 1.62 / 1.38 GB/s | 2.80 / 1.31 GB/s | **2.06× / 4.08×** |
| `1,024` | `67.11 MB` | **3.11 / 3.28 GB/s** | 3.14 / 3.92 GB/s | 5.83 GB/s | 1.68 / 1.12 GB/s | 1.50 / 0.79 GB/s | **1.85× / 2.93×** |
| `4,096` | `268.44 MB` | **3.12 / 2.05 GB/s** | 3.15 / 2.28 GB/s | 5.84 GB/s | 1.56 / 1.13 GB/s | 1.42 / 0.78 GB/s | **2.00× / 1.81×** |
| `16,384` | `1.07 GB` | **2.69 / 1.70 GB/s** | 2.71 / 1.85 GB/s | 5.53 GB/s | 1.59 / 1.13 GB/s | 1.31 / 0.75 GB/s | **1.69× / 1.49×** |

---

## 3. Multi-Thread Scaling (`8T` & `63T`, `50%` Loss)

Wirehair V3 partitions payloads into independent `64`-byte strips across caller-provided thread pools (`exec.parallel_for`, `1..63` workers, zero background threads, `<= 12,288 B` audited worker stack frames):

![Wirehair V3 Multi-Thread Scaling](docs/charts/wh3_mt_scaling.png)

| Packet Size `S` | `K` | Message | Threads | Cold Encode | Warm Encode | Batch Repair Emit | Solve `try_decode` | Full Decode | Decoder RAM |
| :--- | ---: | ---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| MTU (`1,408 B`) | `64` | `90.1 KB` | `8T` | **5.48 GB/s** | 20.59 GB/s | 39.47 GB/s | 5.28 GB/s | **4.60 GB/s** | `3.38×` |
| MTU (`1,408 B`) | `256` | `360.4 KB` | `8T` | **10.25 GB/s** | 28.07 GB/s | 63.36 GB/s | 10.84 GB/s | **8.66 GB/s** | `2.15×` |
| MTU (`1,408 B`) | `1,024` | `1.44 MB` | `8T` | **12.95 GB/s** | 47.78 GB/s | 120.27 GB/s | 13.84 GB/s | **10.11 GB/s** | `1.55×` |
| MTU (`1,408 B`) | `4,096` | `5.77 MB` | `8T` | **9.58 GB/s** | 50.49 GB/s | 177.57 GB/s | 9.59 GB/s | **6.43 GB/s** | `1.48×` |
| MTU (`1,408 B`) | `16,384` | `23.07 MB` | `8T` | **6.75 GB/s** | 16.01 GB/s | 36.67 GB/s | 8.07 GB/s | **4.35 GB/s** | `1.45×` |
| MTU (`1,408 B`) | `60,000` | `84.48 MB` | `8T` | **5.17 GB/s** | 11.09 GB/s | 25.80 GB/s | 5.87 GB/s | **3.51 GB/s** | `1.45×` |
| MTU (`1,408 B`) | `65,536` | `92.27 MB` | `8T` | **5.09 GB/s** | 10.78 GB/s | 21.81 GB/s | 5.84 GB/s | **3.49 GB/s** | `1.45×` |
| MTU (`1,408 B`) | `262,144` | `369.10 MB` | `8T` | **3.31 GB/s** | 7.71 GB/s | 21.76 GB/s | 3.78 GB/s | **2.63 GB/s** | `1.45×` |
| MTU (`1,408 B`) | `1,024` | `1.44 MB` | `63T` | **10.47 GB/s** | 31.72 GB/s | 82.98 GB/s | 11.91 GB/s | **8.75 GB/s** | `1.55×` |
| MTU (`1,408 B`) | `4,096` | `5.77 MB` | `63T` | **6.54 GB/s** | 21.65 GB/s | 46.47 GB/s | 8.28 GB/s | **6.22 GB/s** | `1.48×` |
| MTU (`1,408 B`) | `16,384` | `23.07 MB` | `63T` | **7.20 GB/s** | 22.92 GB/s | 38.39 GB/s | 7.67 GB/s | **4.28 GB/s** | `2.18×` |
| MTU (`1,408 B`) | `60,000` | `84.48 MB` | `63T` | **5.30 GB/s** | 16.32 GB/s | 22.21 GB/s | 5.96 GB/s | **3.53 GB/s** | `2.16×` |
| MTU (`1,408 B`) | `65,536` | `92.27 MB` | `63T` | **5.28 GB/s** | 14.99 GB/s | 22.34 GB/s | 6.03 GB/s | **3.55 GB/s** | `2.17×` |
| MTU (`1,408 B`) | `262,144` | `369.10 MB` | `63T` | **3.27 GB/s** | 9.34 GB/s | 17.86 GB/s | 3.41 GB/s | **2.42 GB/s** | `1.60×` |
| Bulk (`65,536 B`) | `64` | `4.19 MB` | `8T` | **27.09 GB/s** | 31.33 GB/s | 65.96 GB/s | 32.98 GB/s | **19.36 GB/s** | `1.66×` |
| Bulk (`65,536 B`) | `256` | `16.78 MB` | `8T` | **10.40 GB/s** | 19.15 GB/s | 33.99 GB/s | 39.76 GB/s | **16.62 GB/s** | `1.22×` |
| Bulk (`65,536 B`) | `1,024` | `67.11 MB` | `8T` | **11.71 GB/s** | 12.22 GB/s | 20.41 GB/s | 23.90 GB/s | **10.94 GB/s** | `1.07×` |
| Bulk (`65,536 B`) | `4,096` | `268.44 MB` | `8T` | **9.49 GB/s** | 9.09 GB/s | 20.01 GB/s | 15.08 GB/s | **8.60 GB/s** | `1.02×` |
| Bulk (`65,536 B`) | `16,384` | `1.07 GB` | `8T` | **11.67 GB/s** | 11.95 GB/s | 29.41 GB/s | 14.07 GB/s | **8.31 GB/s** | `1.01×` |

---

## 4. Loss-Rate Stability (`10%`–`99%`) & Zero-Copy Memory Overhead (`1T`)

Full end-to-end single-core decode throughput across `10%`, `50%`, and `99%` systematic packet loss, together with exact zero-copy decoder arena overhead (`32` extra repair slots in `Wh3Bench`, `hot_alloc = 0`):

![Wirehair V3 Full Decode Loss Stability and Zero-Copy RAM Overhead](docs/charts/wh3_loss_and_ram.png)

| Packet Size `S` | `K` | `10%` Loss Full Dec | `50%` Loss Full Dec | `99%` Loss Full Dec | `L99 / L10` Retention | Decoder Arena | Live Decoder RAM (`%` Overhead) |
| :--- | ---: | :---: | :---: | :---: | :---: | ---: | :---: |
| MTU (`1,408 B`) | `64` | 3.83 GB/s | 3.12 GB/s | **3.51 GB/s** | **91.6%** | `79.2 KiB` | **1.901×** (`+90.1%`) |
| MTU (`1,408 B`) | `256` | 5.30 GB/s | 5.25 GB/s | **4.62 GB/s** | **87.1%** | `113.2 KiB` | **1.322×** (`+32.2%`) |
| MTU (`1,408 B`) | `1,024` | 5.14 GB/s | 4.78 GB/s | **4.48 GB/s** | **87.2%** | `176.1 KiB` | **1.125×** (`+12.5%`) |
| MTU (`1,408 B`) | `4,096` | 3.95 GB/s | 3.82 GB/s | **3.38 GB/s** | **85.5%** | `505.8 KiB` | **1.090×** (`+9.0%`) |
| MTU (`1,408 B`) | `16,384` | 2.08 GB/s | 2.14 GB/s | **2.08 GB/s** | **100.0%** | `1,904.2 KiB` | **1.085×** (`+8.5%`) |
| MTU (`1,408 B`) | `60,000` | 1.64 GB/s | 1.60 GB/s | **1.59 GB/s** | **96.6%** | `7,385.2 KiB` | **1.090×** (`+9.0%`) |
| MTU (`1,408 B`) | `65,536` | 1.59 GB/s | 1.55 GB/s | **1.57 GB/s** | **98.3%** | `8,493.3 KiB` | **1.094×** (`+9.4%`) |
| MTU (`1,408 B`) | `262,144` | 1.14 GB/s | 1.08 GB/s | **1.02 GB/s** | **89.1%** | `34,306.4 KiB` | **1.095×** (`+9.5%`) |
| Bulk (`65,536 B`) | `64` | 6.24 GB/s | 4.62 GB/s | **4.37 GB/s** | **70.0%** | `2,142.8 KiB` | **1.523×** (`+52.3%`) |
| Bulk (`65,536 B`) | `256` | 6.23 GB/s | 5.64 GB/s | **4.88 GB/s** | **78.3%** | `2,264.2 KiB` | **1.138×** (`+13.8%`) |
| Bulk (`65,536 B`) | `1,024` | 3.48 GB/s | 3.28 GB/s | **2.94 GB/s** | **84.7%** | `2,401.4 KiB` | **1.037×** (`+3.7%`) |
| Bulk (`65,536 B`) | `4,096` | 2.30 GB/s | 2.05 GB/s | **1.91 GB/s** | **83.1%** | `2,541.6 KiB` | **1.010×** (`+1.0%`) |
| Bulk (`65,536 B`) | `16,384` | 1.85 GB/s | 1.70 GB/s | **1.62 GB/s** | **87.8%** | `3,952.1 KiB` | **1.004×** (`+0.4%`) |

*At `S = 1,408 B`, `99%`-loss full decode retains **85.5%–100.0%** of `10%`-loss throughput across all `K = 64–262,144` (`70.0%–87.8%` at bulk `S = 65,536 B`), while `1T` zero-copy decoder arena overhead stays at **8.5%–9.5%** for all `K >= 4,096` at `1,408 B` and **0.4%–3.7%** for `K = 1,024–16,384` at `65,536 B`.*

---

## 5. Runtime Multi-ISA Dispatch (x86-64 `Scalar` Through `AVX-512+GFNI`)

All eight isolated per-TU runtime backends (`AVX-512+GFNI`, `AVX-512`, `AVX2+GFNI`, `AVX2`, `SSSE3`, `ARMv8+Crypto NEON_PMULL`, `ARMv8.0-A NEON`, and portable C++20 `Scalar`) emit **bit-exact identical wire packets**. Single-thread `S = 1,408 B`, `50%` loss sweep on the pinned **9980X** ([`results/wh3_final_isa_9980x.csv`](results/wh3_final_isa_9980x.csv)):

![Wirehair V3 Multi-ISA Speedup](docs/charts/wh3_isa_speedup.png)

### 5.1 Reference Operating Point (`K = 4,096`, `S = 1,408 B`, `50%` Loss, `1T`)

| Runtime ISA Backend | Cold Encode | Warm Encode | Batch Repair Emit | Full End-to-End Decode | vs. Portable `Scalar` (Cold / Full) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `Scalar` (Portable C++20) | **1.03 GB/s** | 1.20 GB/s | 12.48 GB/s | **1.01 GB/s** | `1.0×` / `1.0×` |
| `SSSE3` (+`PCLMULQDQ`) | **2.23 GB/s** | 3.11 GB/s | 10.69 GB/s | **2.12 GB/s** | `2.2×` / `2.1×` |
| `AVX2` (+`PCLMULQDQ`) | **3.21 GB/s** | 5.07 GB/s | 17.53 GB/s | **3.00 GB/s** | `3.1×` / `3.0×` |
| `AVX2+GFNI` | **3.47 GB/s** | 5.77 GB/s | 17.42 GB/s | **3.29 GB/s** | `3.4×` / `3.3×` |
| `AVX-512` | **3.64 GB/s** | 5.87 GB/s | 25.18 GB/s | **3.55 GB/s** | `3.5×` / `3.5×` |
| **`AVX-512+GFNI`** | **3.84 GB/s** | 6.40 GB/s | 25.69 GB/s | **3.80 GB/s** | `3.7×` / `3.7×` |

### 5.2 Full x86-64 Multi-ISA Matrix (`Cold Encode / Full Decode`, `GB/s`, `S = 1,408 B`, `50%` Loss, `1T`)

| `K` | `Scalar` | `SSSE3` | `AVX2` | `AVX2+GFNI` | `AVX-512` | `AVX-512+GFNI` |
| ---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `64` | 0.26 / 0.28 | 1.11 / 1.02 | 1.94 / 1.73 | 2.63 / 2.27 | 3.09 / 2.60 | **3.86 / 3.10** |
| `256` | 0.33 / 0.62 | 1.61 / 1.72 | 2.81 / 2.77 | 3.80 / 3.71 | 4.32 / 3.48 | **5.25 / 5.22** |
| `1,024` | 0.27 / 1.11 | 1.27 / 2.32 | 2.03 / 3.48 | 3.70 / 3.84 | 3.26 / 4.42 | **4.71 / 4.71** |
| `4,096` | 1.03 / 1.01 | 2.23 / 2.12 | 3.21 / 3.00 | 3.47 / 3.29 | 3.64 / 3.55 | **3.84 / 3.80** |
| `16,384` | 1.05 / 0.95 | 1.62 / 1.23 | 2.08 / 1.59 | 2.12 / 1.64 | 2.39 / 2.08 | **2.50 / 2.14** |
| `60,000` | 0.78 / 0.70 | 1.04 / 0.87 | 1.38 / 1.11 | 1.41 / 1.14 | 1.59 / 1.58 | **1.61 / 1.59** |
| `65,536` | 0.78 / 0.66 | 1.01 / 0.89 | 1.35 / 1.12 | 1.39 / 1.13 | 1.55 / 1.55 | **1.57 / 1.55** |
| `262,144` | 0.43 / 0.32 | 0.64 / 0.51 | 0.86 / 0.74 | 0.88 / 0.77 | 0.99 / 1.04 | **1.02 / 1.06** |

---

## 6. ARM64 Performance (Linux Neoverse-V2 & Apple Silicon M5 Max)

On `AArch64`, Wirehair V3 provides two strictly isolated SIMD paths: baseline **`ARMv8.0-A NEON`** (byte-sliced Karatsuba `VMULL.P8` + `VQTBL1Q_U8` nibble tables; zero `PMULL64`, `EOR3`, SVE, or Q-register spills) and runtime-gated **`ARMv8+Crypto NEON_PMULL`** (`PMULL.1Q` carry-less multiply with an isolated `PMULL + SHA3` `EOR3` three-input XOR leaf, `40`-op `BSL`/`SLI`/`SRI` bit-transposes, gather-gated sparse-pivot prefetch, and paired wide-strip staging). Verified absolute performance at `50%` packet loss (`PGO=OFF`):

| Platform | Packet Size `S` | `K` | Message | Threads | Metric (`50%` Loss) | Throughput | Approx. Time |
| :--- | :---: | ---: | ---: | :---: | :--- | :---: | :---: |
| **Linux ARM64 (Neoverse-V2)** | `1,408 B` | `1,024` | `1.44 MB` | `1T` | Warm encode | **2.18 GB/s** | `~661 µs` |
| **Linux ARM64 (Neoverse-V2)** | `1,408 B` | `1,024` | `1.44 MB` | `8T` | Warm encode | **12.94 GB/s** | `~111 µs` |
| **Linux ARM64 (Neoverse-V2)** | `1,408 B` | `1,024` | `1.44 MB` | `24T` | Warm encode | **12.89 GB/s** | `~112 µs` |
| **Linux ARM64 (Neoverse-V2)** | `1,408 B` | `4,096` | `5.77 MB` | `24T` | Warm encode | **29.51 GB/s** | `~195 µs` |
| **Linux ARM64 (Neoverse-V2)** | `65,536 B` | `4,096` | `268.44 MB` | `1T` | Decode | **1.44 GB/s** | `~186 ms` |
| **Linux ARM64 (Neoverse-V2)** | `65,536 B` | `16,384` | `1.07 GB` | `1T` | Decode | **1.18 GB/s** | `~910 ms` |
| **Linux ARM64 (Neoverse-V2)** | `65,536 B` | `1,024` | `67.11 MB` | `24T` | Encode / Decode | **28.31 / 33.15 GB/s** | `~2.37 ms` / `~2.02 ms` |
| **Apple Silicon (M5 Max)** | `1,408 B` | `1,024` | `1.44 MB` | `1T` | Warm encode | **3.94 GB/s** | `~366 µs` |
| **Apple Silicon (M5 Max)** | `1,408 B` | `1,024` | `1.44 MB` | `8T` | Warm encode | **16.06 GB/s** | `~89.8 µs` |
| **Apple Silicon (M5 Max)** | `65,536 B` | `4,096` | `268.44 MB` | `1T` | Decode | **3.04 GB/s** | `~88.3 ms` |
| **Apple Silicon (M5 Max)** | `65,536 B` | `16,384` | `1.07 GB` | `1T` | Decode | **3.08 GB/s** | `~349 ms` |

*`Approx. Time` is computed as `(K * S) / throughput` (`1 GB/s = 10^9 B/s`).*

---

## 7. Transactional Surplus Prevalidation (`checks_only`)

In real UDP deployments, receivers draining batched socket queues (e.g., `recvmmsg()`) frequently stage `1..B` surplus packets beyond `K` before calling `wirehair_v3_decoder_try_decode()`. When the received system is overdetermined (`q_chk > 0` binary consistency rows or `f < h` / `m_c + nu < h` heavy-pencil rows), Wirehair V3 runs a read-only **`checks_only` prevalidation pass** across every `64`-byte strip and unpadded tail lane before touching caller output memory:

- **Zero memory bloat:** Adds **`+0 B`** to compiled plan layouts, decoder arena requirements, and worker stack frames (`<= 12,288 B`), while leaving the exact-`K` square-bijection fastpath completely unchanged.
- **Skips redundant payload reconstruction during prevalidation:** Evaluates all binary (`Q_bot Y_res == 0`) and heavy-pencil (`Delta_r == 0`) algebraic consistency checks across every x86-64, ARM64, and `Scalar` backend without reconstructing full payload strips twice.
- **Atomic fault rejection:** Any inconsistent overdetermined strip or tail aborts immediately with `WirehairV3_InvalidInput` and `0` mutations to staged systematic or output buffers (verified across all ISAs by `Wh3SurplusPrevalidateTest`).

---

## 8. Reproducing Benchmarks & Regenerating Charts

```bash
# 1. Build Release binaries (including wh3_bench) and run unit + ISA + source gates
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DWIREHAIR_BUILD_BENCHMARKS=ON
cmake --build build -j
ctest --test-dir build --output-on-failure
python3 -B scripts/verify_perf_gates.py --check-source .
python3 -B scripts/audit_isa.py --build-dir build

# 2. Run the standalone V3/V2/V1 sweep and the pinned 1T RFC 6330 RaptorQ shootout
./build/wh3_bench --threads all --with-v12 1 --csv > results/wh3_final_release_9980x.csv
CORE=16 bench/raptorq_shootout/run_shootout.sh results/wh3_vs_raptorq_9980x.csv

# 3. Regenerate all five 200-DPI PNG charts strictly from verified CSVs
python3 -B -W error::UserWarning scripts/plot_wh3_benchmarks.py \
  --csv results/wh3_final_release_9980x.csv \
  --isa-csv results/wh3_final_isa_9980x.csv \
  --raptorq-csv results/wh3_vs_raptorq_9980x.csv \
  --out-dir docs/charts --require-isa

# 4. Verify all CSV rows against non-regression floors
python3 -B scripts/verify_perf_gates.py results/wh3_final_release_9980x.csv
```

**Opt-in PGO workflow (`WH_PGO_MODE=OFF` by default):** Configure with `-DWH_PGO_MODE=GENERATE`, run a balanced training workload spanning both `Pc16` (`K <= 58,368`) and `Pc32` (`K >= 58,369`), then reconfigure **in the same build directory** (required for GCC `.gcda` path matching) with `-DWH_PGO_MODE=USE` and rebuild.

Historical Wirehair V1 vs. V2 public-API diagnostic notes remain preserved in **[docs/benchmarks/README.md](docs/benchmarks/README.md)**.
