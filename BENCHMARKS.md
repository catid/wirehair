# Wirehair V3 Benchmarks

End-to-end throughput (`GB/s` = `10^9 B/s`), per-message latency (`µs` / `ms`), zero-copy memory footprint, exact-`K` recovery rate, multi-thread scaling, SIMD dispatch, and ARM64 (Linux Neoverse-V2 & Apple M5 Max) measurements for **Wirehair V3**.

## Metrics and Methodology

All x86-64 tables below are calculated from the checked-in pinned single-core and multi-core CSVs in [`results/`](results/), measured on an idle **AMD Ryzen Threadripper 9980X** (`Clang 20`, `PGO=OFF` by default). **Loss (`10%`, `50%`, `99%`)** means the percentage of original packets dropped in the simulation before supplying replacement repair packets, and **throughput (`GB/s`)** measures how fast the CPU processes the message (`K * S`) once the necessary packets are available. Wirehair V3 recorded zero hot-path heap allocations (`hot_alloc = 0`). Every decoded message was verified byte-for-byte; timed encoding checked the final repair chunk against reference data, and standalone batch emission checked every emitted repair.

- **Cold Encode (`GB/s` & elapsed time):** One-shot end-to-end sender throughput — fresh encoder creation, full symbolic/algebraic solve, and emitting all `max(1, floor(K * loss_pct / 100))` replacement packets. In the RFC 6330 shootout, `cberner/raptorq`'s internal static plan cache is explicitly bypassed so every codec runs genuinely cold.
- **Warm Encode (`GB/s`):** The sender calls `wirehair_v3_encoder_init_with_plan` and emits replacement packets with `wirehair_v3_encoder_emit_range`. Plan compilation for a given profile, `K`, and seed is outside the timed interval.
- **Batch Repair Emit (`GB/s`):** Throughput of `emit_range` for `min(K, 4096)` sequential repairs after preparation. Both `emit_range` and the explicit-ID `emit_repairs` write strided output.
- **Full End-to-End Decode (`GB/s` & elapsed time):** Fresh decoder creation, ingesting `K` received packets across the simulated original-packet loss mask (plus any needed extra repair packets), solving, and reconstructing all `K * S` output bytes.
- **Solve-Only `try_decode` (`GB/s`):** Algorithmic solve + reconstruction step after packets have already been staged zero-copy into `reserve_slot` / `commit_slot` buffers.
- **Decoder RAM (`×` message size):** Estimated live decoder memory divided by `K * S` (`1.00×` = output message buffer alone; lower is better). In the shootout, Wirehair V3 counts output buffer plus exact decoder arena (`dr.arena_bytes`), `ursoid-tech/nanorq` counts the output buffer plus calculated decoder workspace, matrix storage, and schedule storage, and `cberner/raptorq` counts tracked peak heap allocations adjusted for unused packet buffers.
- **Exact-`K` Recovery (`K+0 %`):** Share of deterministic trials recovering at exact packet count `K` (`0` extra packets). In `wh3_vs_raptorq_9980x.csv`, all `60` Wirehair V3 throughput rows and all `1,080` deduplicated `(K, loss)` deterministic recovery trials succeeded at `K+0` (`100.00%`). For comparison, `nanorq` and `cberner/raptorq` each missed `3 / 1,065 = 0.28%` deterministic trials at `K+0` (`0 / 1,065` at `K+1`), consistent with IETF RFC 6330 §5.8's average RaptorQ failure ceilings (`≤ 1%` at `K'`, `≤ 0.01%` at `K'+1`, `≤ 0.0001%` at `K'+2`).

---

## 1. Comparison with RFC 6330 RaptorQ

Apples-to-apples single-thread shootout ([`bench/raptorq_shootout/`](bench/raptorq_shootout/), [`results/wh3_vs_raptorq_9980x.csv`](results/wh3_vs_raptorq_9980x.csv), `1T`, `PGO=OFF`) inside one unified binary with `AVX-512+GFNI` verified active across all three codecs: **Wirehair V3**, [`ursoid-tech/nanorq`](https://github.com/ursoid-tech/nanorq) (`@873ce182`, C11), and [`cberner/raptorq`](https://github.com/cberner/raptorq) (`@3bec7755`, Rust).

![Wirehair V3 vs RFC 6330 RaptorQ](docs/charts/wh3_vs_raptorq.png)

### 1.1 UDP MTU Packets (1,408 B)

Measured at `S = 1,408 B` and `50%` simulated packet loss:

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

### 1.2 Bulk Chunks (65,472 B)

RFC 6330 §3.3.2 encodes symbol size `T` in `16` bits (`T <= 65,535`), so `65,472 B` is the largest `64`-byte-aligned payload supported by `cberner/raptorq` (measured at `50%` packet loss):

| `K` | Message | Wirehair V3 Enc / Dec | V3 Time (Enc / Dec) | `nanorq` Enc / Dec | `cberner/raptorq` Enc / Dec | V3 vs. `nanorq` | V3 vs. `raptorq` | Decoder RAM (V3 / `nrq` / `rq`) |
| ---: | ---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `64` | `4.19 MB` | **5.85 / 5.14 GB/s** | `716.2 µs` / `815.3 µs` | 3.30 / 3.31 GB/s | 2.72 / 2.68 GB/s | **1.78× / 1.55×** | **2.15× / 1.92×** | **1.53×** / 2.46× / 3.45× |
| `256` | `16.76 MB` | **3.68 / 6.88 GB/s** | `4.55 ms` / `2.44 ms` | 3.18 / 2.89 GB/s | 2.13 / 2.07 GB/s | **1.16× / 2.38×** | **1.73× / 3.33×** | **1.14×** / 2.17× / 3.16× |
| `1,024` | `67.04 MB` | **3.20 / 4.64 GB/s** | `20.97 ms` / `14.46 ms` | 1.60 / 1.56 GB/s | 0.97 / 1.02 GB/s | **1.99× / 2.96×** | **3.30× / 4.53×** | **1.04×** / 2.09× / 3.08× |
| `4,096` | `268.17 MB` | **3.30 / 4.13 GB/s** | `81.27 ms` / `64.88 ms` | 1.32 / 1.29 GB/s | 0.85 / 0.88 GB/s | **2.51× / 3.21×** | **3.89× / 4.70×** | **1.01×** / 2.05× / 3.04× |
| `16,384` | `1.07 GB` | **2.96 / 2.83 GB/s** | `362.49 ms` / `379.16 ms` | 1.15 / 1.13 GB/s | 0.75 / 0.80 GB/s | **2.57× / 2.50×** | **3.97× / 3.54×** | **1.00×** / 2.04× / 3.03× |
| `56,403` | `3.69 GB` | **2.21 / 2.37 GB/s** | `1.67 s` / `1.56 s` | 0.99 / 0.97 GB/s | 0.66 / 0.72 GB/s | **2.23× / 2.46×** | **3.37× / 3.30×** | **1.00×** / 2.03× / 3.02× |

*At exact `S = 65,536 B` (`64 KiB`, above `cberner/raptorq`'s `u16` symbol limit), Wirehair V3 sustains **2.05–5.68 GB/s** cold encode (`1.18×–2.49×` vs. `nanorq`) and **1.16–6.04 GB/s** full decode (`1.20×–2.65×` vs. `nanorq`) across `K = 64–56,403` at `50%` loss, reaching `K = 262,144` (`17.18 GB` block) at **1.32 / 0.74 GB/s** with **`1.002×`** live decoder RAM. Across the full `wh3_vs_raptorq_9980x.csv` matrix (`10%`, `50%`, `99%` loss; `S in {1,408, 65,472, 65,536}`), Wirehair V3 wins every shared encode cell and every shared decode cell except `S = 1,408 B, K = 64, 50%` loss (`3.08` vs. `3.18 GB/s` `nanorq`).*

### 1.3 Profile-Guided Optimization

Release builds leave PGO **OFF** by default. With opt-in balanced PGO (`WH_PGO_MODE=USE` on `Clang 20`, [`results/wh3_vs_raptorq_pgo_9980x.csv`](results/wh3_vs_raptorq_pgo_9980x.csv), `S = 1,408 B`, `50%` loss, trained across balanced `Pc16` + `Pc32` block counts):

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

## 2. Single-Thread Throughput

Measured with `wh3_bench` on the pinned **AMD Ryzen Threadripper 9980X** (`1T`, `AVX-512+GFNI`, [`results/wh3_final_release_9980x.csv`](results/wh3_final_release_9980x.csv), `50%` simulated original-packet loss, `hot_alloc = 0`), reporting one-shot **Cold Encode / Full Decode** alongside reusable-plan **Warm Encode / Solve-Only `try_decode`** across the `Pc16` (`K <= 58,368`) and `Pc32` (`K >= 58,369`) regimes:

### 2.1 UDP MTU Packets (1,408 B)

| `K` | Message | Cold Enc / Full Dec | Warm Enc / `try_decode` | Batch Repair Emit | Live Decoder RAM |
| ---: | ---: | :---: | :---: | :---: | :---: |
| `64` | `90.1 KB` | **4.05 / 3.51 GB/s** | 7.59 / 3.78 GB/s | 49.19 GB/s | `2.137×` |
| `256` | `360.4 KB` | **5.82 / 5.60 GB/s** | 9.76 / 6.30 GB/s | 46.32 GB/s | `1.378×` |
| `1,024` | `1.44 MB` | **5.23 / 5.09 GB/s** | 8.76 / 5.70 GB/s | 35.18 GB/s | `1.136×` |
| `4,096` | `5.77 MB` | **4.02 / 3.91 GB/s** | 6.75 / 4.78 GB/s | 29.70 GB/s | `1.089×` |
| `16,384` | `23.07 MB` | **2.52 / 2.36 GB/s** | 3.26 / 3.25 GB/s | 9.81 GB/s | `1.086×` |
| `60,000` | `84.48 MB` | **1.78 / 1.76 GB/s** | 2.19 / 2.21 GB/s | 8.61 GB/s | `1.090×` |
| `65,536` | `92.27 MB` | **1.70 / 1.94 GB/s** | 2.13 / 2.50 GB/s | 8.42 GB/s | `1.094×` |
| `262,144` | `369.10 MB` | **1.05 / 1.08 GB/s** | 1.28 / 1.28 GB/s | 4.57 GB/s | `1.095×` |

### 2.2 Bulk Chunks (64 KiB)

| `K` | Message | Cold Enc / Full Dec | Warm Enc / `try_decode` | Batch Repair Emit | Live Decoder RAM |
| ---: | ---: | :---: | :---: | :---: | :---: |
| `64` | `4.19 MB` | **5.10 / 5.16 GB/s** | 5.85 / 5.75 GB/s | 29.49 GB/s | `1.526×` |
| `256` | `16.78 MB` | **3.63 / 5.82 GB/s** | 3.87 / 7.31 GB/s | 9.26 GB/s | `1.139×` |
| `1,024` | `67.11 MB` | **3.16 / 4.50 GB/s** | 3.17 / 5.77 GB/s | 6.75 GB/s | `1.037×` |
| `4,096` | `268.44 MB` | **3.26 / 3.50 GB/s** | 3.29 / 4.26 GB/s | 6.54 GB/s | `1.013×` |
| `16,384` | `1.07 GB` | **3.00 / 3.48 GB/s** | 2.97 / 4.22 GB/s | 8.84 GB/s | `1.013×` |

### 2.3 Large Block Counts (4–64 KiB Chunks)

At large block counts (`K >= 4,096`) with wide chunks (`S > 2,048 B`, `K * S >= 8 MiB`), Wirehair V3 tiles `G in [2, 16]` full `64`-byte strips (`G in {2, 4, 8}` across `K = 16,384–262,144`, up to `16` at `K = 4,096`) monotonically into an L3-resident slab, runs Pass 1, reconstructs `b = L * y` backward in place inside L3, solves the binary pencil + forward repeel in L3, and scatters all `G` solved strips while destination pages remain L1-DTLB hot ([`results/wh3_large_k_l3_9980x.csv`](results/wh3_large_k_l3_9980x.csv), `50%` loss):

| Chunk `S` | `K` | Message | Threads | Cold Enc / Full Dec | Warm Enc / `try_decode` | Batch Repair Emit | Live Decoder RAM |
| ---: | ---: | ---: | :---: | :---: | :---: | :---: | :---: |
| `4 KiB` | `16,384` | `67.11 MB` | `1T` | **2.75 / 3.12 GB/s** | 2.99 / 3.95 GB/s | 9.52 GB/s | `1.069×` |
| `4 KiB` | `65,536` | `268.44 MB` | `1T` | **1.94 / 2.52 GB/s** | 2.10 / 3.05 GB/s | 8.25 GB/s | `1.070×` |
| `4 KiB` | `262,144` | `1.07 GB` | `1T` | **1.19 / 1.36 GB/s** | 1.30 / 1.50 GB/s | 4.41 GB/s | `1.052×` |
| `16 KiB` | `16,384` | `268.44 MB` | `1T` | **2.90 / 3.13 GB/s** | 2.96 / 3.78 GB/s | 9.10 GB/s | `1.040×` |
| `16 KiB` | `65,536` | `1.07 GB` | `1T` | **2.06 / 2.34 GB/s** | 2.11 / 2.69 GB/s | 7.96 GB/s | `1.022×` |
| `16 KiB` | `262,144` | `4.29 GB` | `1T` | **1.27 / 1.48 GB/s** | 1.28 / 1.62 GB/s | 3.69 GB/s | `1.013×` |
| `64 KiB` | `16,384` | `1.07 GB` | `1T` | **2.94 / 3.25 GB/s** | 2.96 / 3.88 GB/s | 9.02 GB/s | `1.012×` |
| `64 KiB` | `65,536` | `4.29 GB` | `1T` | **2.23 / 2.05 GB/s** | 2.23 / 2.30 GB/s | 7.82 GB/s | `1.006×` |
| `4 KiB` | `16,384` | `67.11 MB` | `8T` (1 CCD) | **5.38 / 6.22 GB/s** | 6.07 / 11.06 GB/s | 23.13 GB/s | `1.160×` |
| `4 KiB` | `65,536` | `268.44 MB` | `8T` (1 CCD) | **4.31 / 3.69 GB/s** | 5.07 / 4.96 GB/s | 13.03 GB/s | `1.155×` |
| `16 KiB` | `16,384` | `268.44 MB` | `8T` (1 CCD) | **5.63 / 8.21 GB/s** | 5.82 / 14.98 GB/s | 12.68 GB/s | `1.041×` |
| `16 KiB` | `65,536` | `1.07 GB` | `8T` (1 CCD) | **4.89 / 4.57 GB/s** | 5.11 / 6.12 GB/s | 13.40 GB/s | `1.039×` |

*At `S <= 2,048 B`, the multi-strip L3 slab stays off (`+0 B` slab workspace): live decoder RAM at `S = 1,408 B` across `K = 16,384–262,144` is **`1.086×–1.095×` on `1T`** (§2.1 / §4) and **`1.448×–1.452×` on `8T`** (§3, per-worker strip scratch). Additional `8T` cross-CCD rows appear in [`results/wh3_large_k_l3_9980x.csv`](results/wh3_large_k_l3_9980x.csv).*

---

## 3. Multi-Thread Scaling

Wirehair V3 partitions payloads into independent `64`-byte strips across caller-provided thread pools (`exec.parallel_for`, `1..63` workers, zero background threads, `<= 12,288 B` audited worker stack frames; `50%` loss):

![Wirehair V3 Multi-Thread Scaling](docs/charts/wh3_mt_scaling.png)

| Packet Size `S` | `K` | Message | Threads | Cold Encode | Warm Encode | Batch Repair Emit | Solve `try_decode` | Full Decode | Decoder RAM |
| :--- | ---: | ---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| MTU (`1,408 B`) | `64` | `90.1 KB` | `8T` | **6.22 GB/s** | 23.01 GB/s | 58.44 GB/s | 6.40 GB/s | **5.53 GB/s** | `3.38×` |
| MTU (`1,408 B`) | `256` | `360.4 KB` | `8T` | **11.28 GB/s** | 38.09 GB/s | 92.99 GB/s | 11.81 GB/s | **9.54 GB/s** | `2.15×` |
| MTU (`1,408 B`) | `1,024` | `1.44 MB` | `8T` | **13.85 GB/s** | 49.90 GB/s | 165.48 GB/s | 14.57 GB/s | **11.04 GB/s** | `1.55×` |
| MTU (`1,408 B`) | `4,096` | `5.77 MB` | `8T` | **9.96 GB/s** | 49.68 GB/s | 242.77 GB/s | 10.05 GB/s | **6.60 GB/s** | `1.48×` |
| MTU (`1,408 B`) | `16,384` | `23.07 MB` | `8T` | **7.01 GB/s** | 15.66 GB/s | 40.08 GB/s | 7.97 GB/s | **4.33 GB/s** | `1.45×` |
| MTU (`1,408 B`) | `60,000` | `84.48 MB` | `8T` | **5.09 GB/s** | 10.42 GB/s | 23.25 GB/s | 5.79 GB/s | **3.44 GB/s** | `1.45×` |
| MTU (`1,408 B`) | `65,536` | `92.27 MB` | `8T` | **5.09 GB/s** | 10.46 GB/s | 21.65 GB/s | 5.79 GB/s | **3.46 GB/s** | `1.45×` |
| MTU (`1,408 B`) | `262,144` | `369.10 MB` | `8T` | **3.32 GB/s** | 7.92 GB/s | 25.83 GB/s | 3.66 GB/s | **2.56 GB/s** | `1.45×` |
| MTU (`1,408 B`) | `1,024` | `1.44 MB` | `63T` | **10.67 GB/s** | 33.59 GB/s | 117.04 GB/s | 12.24 GB/s | **9.53 GB/s** | `1.55×` |
| MTU (`1,408 B`) | `4,096` | `5.77 MB` | `63T` | **7.51 GB/s** | 27.54 GB/s | 57.85 GB/s | 8.26 GB/s | **6.23 GB/s** | `1.48×` |
| MTU (`1,408 B`) | `16,384` | `23.07 MB` | `63T` | **7.37 GB/s** | 24.00 GB/s | 41.52 GB/s | 7.46 GB/s | **4.14 GB/s** | `2.18×` |
| MTU (`1,408 B`) | `60,000` | `84.48 MB` | `63T` | **5.33 GB/s** | 16.08 GB/s | 22.78 GB/s | 6.00 GB/s | **3.53 GB/s** | `2.16×` |
| MTU (`1,408 B`) | `65,536` | `92.27 MB` | `63T` | **5.33 GB/s** | 15.37 GB/s | 22.74 GB/s | 6.10 GB/s | **3.56 GB/s** | `2.17×` |
| MTU (`1,408 B`) | `262,144` | `369.10 MB` | `63T` | **3.26 GB/s** | 9.42 GB/s | 17.91 GB/s | 3.33 GB/s | **2.38 GB/s** | `1.60×` |
| Bulk (`65,536 B`) | `64` | `4.19 MB` | `8T` | **26.30 GB/s** | 31.73 GB/s | 84.87 GB/s | 35.53 GB/s | **20.21 GB/s** | `1.66×` |
| Bulk (`65,536 B`) | `256` | `16.78 MB` | `8T` | **10.83 GB/s** | 19.86 GB/s | 34.84 GB/s | 41.42 GB/s | **16.88 GB/s** | `1.22×` |
| Bulk (`65,536 B`) | `1,024` | `67.11 MB` | `8T` | **11.41 GB/s** | 12.13 GB/s | 20.88 GB/s | 26.93 GB/s | **11.65 GB/s** | `1.07×` |
| Bulk (`65,536 B`) | `4,096` | `268.44 MB` | `8T` | **9.76 GB/s** | 9.96 GB/s | 22.27 GB/s | 19.93 GB/s | **10.12 GB/s** | `1.04×` |
| Bulk (`65,536 B`) | `16,384` | `1.07 GB` | `8T` | **11.66 GB/s** | 11.87 GB/s | 29.95 GB/s | 13.89 GB/s | **8.25 GB/s** | `1.01×` |

---

## 4. Loss-Rate Stability & Memory Overhead

Full end-to-end single-core decode throughput across `10%`, `50%`, and `99%` simulated original-packet loss, together with exact zero-copy decoder arena overhead (`32` extra repair slots in `Wh3Bench`, `1T`, `hot_alloc = 0`):

![Wirehair V3 Full Decode Loss Stability and Zero-Copy RAM Overhead](docs/charts/wh3_loss_and_ram.png)

| Packet Size `S` | `K` | `10%` Loss Full Dec | `50%` Loss Full Dec | `99%` Loss Full Dec | `L99 / L10` Retention | Decoder Arena | Live Decoder RAM (`%` Overhead) |
| :--- | ---: | :---: | :---: | :---: | :---: | ---: | :---: |
| MTU (`1,408 B`) | `64` | 3.93 GB/s | 3.51 GB/s | **3.74 GB/s** | **95.1%** | `100.1 KiB` | **2.137×** (`+113.7%`) |
| MTU (`1,408 B`) | `256` | 5.71 GB/s | 5.60 GB/s | **5.03 GB/s** | **88.1%** | `132.9 KiB` | **1.378×** (`+37.8%`) |
| MTU (`1,408 B`) | `1,024` | 5.42 GB/s | 5.09 GB/s | **4.73 GB/s** | **87.3%** | `191.3 KiB` | **1.136×** (`+13.6%`) |
| MTU (`1,408 B`) | `4,096` | 4.05 GB/s | 3.91 GB/s | **3.56 GB/s** | **87.7%** | `498.5 KiB` | **1.089×** (`+8.9%`) |
| MTU (`1,408 B`) | `16,384` | 2.40 GB/s | 2.36 GB/s | **2.32 GB/s** | **96.9%** | `1,931.6 KiB` | **1.086×** (`+8.6%`) |
| MTU (`1,408 B`) | `60,000` | 1.85 GB/s | 1.76 GB/s | **1.71 GB/s** | **92.6%** | `7,391.2 KiB` | **1.090×** (`+9.0%`) |
| MTU (`1,408 B`) | `65,536` | 2.00 GB/s | 1.94 GB/s | **1.76 GB/s** | **88.0%** | `8,499.3 KiB` | **1.094×** (`+9.4%`) |
| MTU (`1,408 B`) | `262,144` | 1.17 GB/s | 1.08 GB/s | **1.05 GB/s** | **89.9%** | `34,312.4 KiB` | **1.095×** (`+9.5%`) |
| Bulk (`65,536 B`) | `64` | 6.38 GB/s | 5.16 GB/s | **4.88 GB/s** | **76.5%** | `2,155.2 KiB` | **1.526×** (`+52.6%`) |
| Bulk (`65,536 B`) | `256` | 6.45 GB/s | 5.82 GB/s | **4.91 GB/s** | **76.2%** | `2,276.8 KiB` | **1.139×** (`+13.9%`) |
| Bulk (`65,536 B`) | `1,024` | 4.84 GB/s | 4.50 GB/s | **4.05 GB/s** | **83.6%** | `2,431.9 KiB` | **1.037×** (`+3.7%`) |
| Bulk (`65,536 B`) | `4,096` | 3.87 GB/s | 3.50 GB/s | **3.38 GB/s** | **87.4%** | `3,474.9 KiB` | **1.013×** (`+1.3%`) |
| Bulk (`65,536 B`) | `16,384` | 3.84 GB/s | 3.48 GB/s | **3.27 GB/s** | **85.3%** | `13,263.2 KiB` | **1.013×** (`+1.3%`) |

*Across the measured operating points above, `99%`-loss full decode retains **87.3%–96.9%** of `10%`-loss throughput at `S = 1,408 B` (`K = 64–262,144`) and **76.2%–87.4%** at `S = 65,536 B` (`K = 64–16,384`), while `1T` zero-copy decoder arena overhead stays at **8.6%–9.5%** across measured `K >= 4,096` (`1,408 B`) and **1.3%–3.7%** across measured `K = 1,024–16,384` (`65,536 B`).*

---

## 5. SIMD Instruction-Set Scaling

All ten isolated runtime backends (`AVX-512+GFNI`, `AVX-512`, `AVX2+GFNI`, `AVX2`, `SSSE3`, `NEON_SHA3`, `ARMv8+Crypto NEON_PMULL`, `ARMv8.0-A NEON`, WebAssembly `WASM_SIMD128`, and portable C++20 `Scalar`) emit **bit-exact identical wire packets**. Single-thread `S = 1,408 B`, `50%` loss sweep on the pinned **9980X** ([`results/wh3_final_isa_9980x.csv`](results/wh3_final_isa_9980x.csv)):

![Wirehair V3 Multi-ISA Speedup](docs/charts/wh3_isa_speedup.png)

### 5.1 Reference Operating Point (K = 4,096, 1,408 B)

| Runtime ISA Backend | Cold Encode | Warm Encode | Batch Repair Emit | Full End-to-End Decode | vs. Portable `Scalar` (Cold / Full) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `Scalar` (Portable C++20) | **1.09 GB/s** | 1.28 GB/s | 14.62 GB/s | **1.07 GB/s** | `1.0×` / `1.0×` |
| `SSSE3` (+`PCLMULQDQ`) | **2.37 GB/s** | 3.31 GB/s | 13.05 GB/s | **2.23 GB/s** | `2.2×` / `2.1×` |
| `AVX2` (+`PCLMULQDQ`) | **3.14 GB/s** | 4.86 GB/s | 21.09 GB/s | **2.96 GB/s** | `2.9×` / `2.8×` |
| `AVX2+GFNI` | **3.40 GB/s** | 5.49 GB/s | 21.29 GB/s | **3.33 GB/s** | `3.1×` / `3.1×` |
| `AVX-512` | **3.86 GB/s** | 6.36 GB/s | 29.51 GB/s | **3.71 GB/s** | `3.5×` / `3.5×` |
| **`AVX-512+GFNI`** | **4.08 GB/s** | 6.85 GB/s | 29.32 GB/s | **3.95 GB/s** | `3.8×` / `3.7×` |

### 5.2 x86-64 Multi-ISA Matrix (Cold Encode / Full Decode, GB/s)

| `K` | `Scalar` | `SSSE3` | `AVX2` | `AVX2+GFNI` | `AVX-512` | `AVX-512+GFNI` |
| ---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `64` | 0.28 / 0.30 | 1.20 / 1.12 | 2.02 / 1.86 | 2.75 / 2.50 | 3.35 / 2.94 | **4.08 / 3.53** |
| `256` | 0.35 / 0.66 | 1.78 / 1.87 | 2.98 / 2.90 | 4.03 / 3.89 | 4.78 / 3.80 | **6.04 / 5.65** |
| `1,024` | 0.27 / 1.14 | 1.32 / 2.50 | 2.04 / 3.54 | 3.76 / 3.90 | 3.39 / 4.76 | **5.11 / 5.09** |
| `4,096` | 1.09 / 1.07 | 2.37 / 2.23 | 3.14 / 2.96 | 3.40 / 3.33 | 3.86 / 3.71 | **4.08 / 3.95** |
| `16,384` | 1.17 / 0.93 | 1.70 / 1.50 | 2.16 / 1.83 | 2.19 / 1.91 | 2.47 / 2.23 | **2.51 / 2.35** |
| `60,000` | 0.78 / 0.69 | 1.07 / 0.91 | 1.56 / 1.45 | 1.60 / 1.48 | 1.75 / 1.75 | **1.78 / 1.82** |
| `65,536` | 0.79 / 0.68 | 1.08 / 0.94 | 1.53 / 1.54 | 1.55 / 1.57 | 1.69 / 1.87 | **1.75 / 1.88** |
| `262,144` | 0.45 / 0.33 | 0.66 / 0.53 | 0.87 / 0.92 | 0.90 / 0.94 | 1.00 / 1.10 | **1.03 / 1.10** |

---

## 6. ARM64 Performance

AArch64 builds three separately compiled kernels: baseline `NEON` (`ARMv8.0-A` byte products and table lookups), `NEON_PMULL` (`64`-bit carry-less multiply), and `NEON_SHA3` (three-input `EOR3`, gated on both PMULL and SHA3). Selecting an unavailable backend returns `WirehairV3_UnsupportedIsa`. Linux Neoverse-V2 rows below were measured bare-metal on `NEON_SHA3` (`GCC 13.3`, `64 KiB` Linux pages, `50%` loss, `PGO=OFF`, `hot_alloc = 0`); Apple M5 Max rows are standalone reference measurements (`PGO=OFF`).

| Platform | `S` | `K` | Message | Threads | Warm Enc / `try_decode` | Cold Enc / Full Dec | Approx. Warm/Solve Time |
| :--- | :---: | ---: | ---: | :---: | :---: | :---: | :---: |
| **Linux ARM64 (Neoverse-V2)** | `1,408 B` | `1,024` | `1.44 MB` | `1T` | **2.17 GB/s** (warm enc) | 1.64 / 1.61 GB/s | `~664 µs` |
| **Linux ARM64 (Neoverse-V2)** | `1,408 B` | `1,024` | `1.44 MB` | `8T` | **12.72 GB/s** (warm enc) | 5.30 / 3.66 GB/s | `~113 µs` |
| **Linux ARM64 (Neoverse-V2)** | `1,408 B` | `1,024` | `1.44 MB` | `24T` | **12.48 GB/s** (warm enc) | 5.18 / 3.64 GB/s | `~115 µs` |
| **Linux ARM64 (Neoverse-V2)** | `1,408 B` | `4,096` | `5.77 MB` | `24T` | **30.13 GB/s** (warm enc) | 6.95 / 3.69 GB/s | `~191 µs` |
| **Linux ARM64 (Neoverse-V2)** | `65,536 B` | `4,096` | `268.44 MB` | `1T` | **1.40 GB/s** (`try_decode`) | 1.16 / 1.27 GB/s | `~192 ms` |
| **Linux ARM64 (Neoverse-V2)** | `65,536 B` | `16,384` | `1.07 GB` | `1T` | **1.14 GB/s** (`try_decode`) | 0.82 / 1.05 GB/s | `~939 ms` |
| **Linux ARM64 (Neoverse-V2)** | `65,536 B` | `1,024` | `67.11 MB` | `24T` | **28.59 / 33.47 GB/s** | **26.91 / 9.58 GB/s** | `~2.35 ms` / `~2.00 ms` |
| **Apple Silicon (M5 Max)** | `1,408 B` | `1,024` | `1.44 MB` | `1T` | **3.94 GB/s** (warm enc) | — | `~366 µs` |
| **Apple Silicon (M5 Max)** | `1,408 B` | `1,024` | `1.44 MB` | `8T` | **16.06 GB/s** (warm enc) | — | `~89.8 µs` |
| **Apple Silicon (M5 Max)** | `65,536 B` | `4,096` | `268.44 MB` | `1T` | **3.04 GB/s** (`try_decode`) | — | `~88.3 ms` |
| **Apple Silicon (M5 Max)** | `65,536 B` | `16,384` | `1.07 GB` | `1T` | **3.08 GB/s** (`try_decode`) | — | `~349 ms` |

*`Approx. Warm/Solve Time` equals `(K * S) / throughput` (`1 GB/s = 10^9 B/s`). ARM64 rows are standalone platform measurements outside the x86-64 `results/*.csv` files.*

---

## 7. Surplus Packet Validation

When batched socket receives stage surplus packets beyond `K`, `wirehair_v3_decoder_try_decode()` runs a read-only `checks_only` prevalidation pass before modifying staged or output memory, adding **`+0 B`** to plan or decoder arena sizes and zero overhead on the exact-`K` fastpath (returning latched `WirehairV3_CorruptPayload` on inconsistent surplus equations; see [Ch. 4 §4.3](docs/math/04-unpadded-tail-and-parallel.md)).

---

## 8. Reproducing Benchmarks & Regenerating Charts

```bash
set -e

# 1. Build Release binaries (with compile_commands.json) and run unit, ISA, and source gates
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_EXPORT_COMPILE_COMMANDS=ON \
  -DWIREHAIR_BUILD_BENCHMARKS=ON
cmake --build build -j
(cd build && ctest --output-on-failure)
python3 -B scripts/verify_perf_gates.py --check-source .
python3 -B scripts/audit_isa.py --build-dir build

# 2. Measure the full 96-row V3 release grid, 48-row ISA sweep, and pinned 1T RaptorQ shootout
#    into a separate directory so results/wh3_final_release_9980x.csv remains intact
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

# 4. Regenerate the four 200-DPI PNG charts
python3 -B -W error::UserWarning scripts/plot_wh3_benchmarks.py \
  --csv "$out/release.csv" \
  --isa-csv "$out/isa.csv" \
  --raptorq-csv "$out/raptorq.csv" \
  --out-dir "$out/charts" --require-isa
```

**Opt-in PGO workflow (`WH_PGO_MODE=OFF` by default):**
- **CMake builds:** Configure with `-DWH_PGO_MODE=GENERATE -DWH_PGO_DIR="$PWD/build/pgo"`, build, and run a balanced training workload spanning both `Pc16` (`K <= 58,368`) and `Pc32` (`K >= 58,369`). On Clang (`Clang 20`), merge the raw profiles before reconfiguring:
  ```bash
  llvm-profdata-20 merge -output="$PWD/build/pgo/default.profdata" "$PWD/build/pgo"/*.profraw
  ```
  Then reconfigure **in the same build directory** (required for GCC `.gcda` path matching) with `-DWH_PGO_MODE=USE -DWH_PGO_DIR="$PWD/build/pgo"` and rebuild.
- **Cargo RaptorQ shootout (`bench/raptorq_shootout/`):** Pass `WH_PGO_MODE=GENERATE` / `WH_PGO_MODE=USE` and `WH_PGO_DIR=/abs/path/to/pgo` as environment variables (consumed by `bindings/rust/wirehair-sys/build.rs`), running `llvm-profdata-20 merge -output="$WH_PGO_DIR/default.profdata" "$WH_PGO_DIR"/*.profraw` between the `GENERATE` training pass and the `USE` build on Clang.
