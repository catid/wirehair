# Wirehair V3 Benchmarks

All Wirehair V3 (`WIREHAIR_3.0`), Wirehair V2 (`WIREHAIR_2.0`), and Wirehair V1 benchmarks below were measured on an idle **AMD Ryzen Threadripper 9980X** (64 physical Zen 5 cores, `AVX-512 + GFNI + VPCLMULQDQ`, Linux, GCC 13.3 `-O3 -fno-exceptions -fno-rtti -fno-lto`, PGO OFF) under an exclusive benchmark lock (`wh3_bench`). Every benchmark iteration clears output buffers prior to timed decode and runs a full-message `memcmp` verification outside the timing window.

- **Primary datasets:**
  - [`results/wh3_vs_wh2_sweep.csv`](../results/wh3_vs_wh2_sweep.csv) — `80 / 80` bit-exact verified rows across $`K \in \{64, 288, 1024, 4096, 16384, 60000, 262144, 1048576\}`$, $`S \in \{64, 1408, 65536\}\text{ B}`$, loss $`\in \{10\%, 50\%, 99\%\}`$, and $`1 / 8 / 63`$ threads (`extra_pkts_v3 == 0` on all `80` rows).
  - [`results/wh3_isa_sweep.csv`](../results/wh3_isa_sweep.csv) — `30 / 30` bit-exact verified single-thread rows across all `6` x86 backends (`AVX512_GFNI`, `AVX512`, `AVX2_GFNI`, `AVX2`, `SSSE3`, `SCALAR`) at $`S = 1,408\text{ B}`$, $`50\%`$ loss (`extra_pkts_v3 == 0` on all `30` rows).
- **Chart reproduction:**
  ```bash
  PYTHONDONTWRITEBYTECODE=1 python3 -B -W error::UserWarning scripts/plot_benchmarks.py
  ```

---

## 1. Metric Definitions & Apples-to-Apples Methodology

To ensure strict parity between Wirehair V3 and Wirehair V1/V2, `wh3_bench` emits the **exact same number of repair packets** $`n_{\mathrm{rep}} = \max(1, \lfloor K \cdot \text{loss\_pct} / 100 \rfloor)`$ inside every `Enc+Emit` column across all three regimes (`R0-Cauchy`, `R1-Flat`, and `R2-Ring`):

| Column | Timed Operations | Throughput Numerator |
| :--- | :--- | :--- |
| **`Cold+Emit`** | `wirehair_v3_encoder_init` (seed-fixed graph + intermediate solve) + `n_rep` repair emissions | $`K \cdot S`$ |
| **`Warm+Emit`** | `wirehair_v3_encoder_encode_block` (reused arena, new payload) + `n_rep` repair emissions | $`K \cdot S`$ |
| **`WarmPrep`** | `wirehair_v3_encoder_encode_block` alone (intermediate solve $`Y`$; `0-copy` in `R0-Cauchy`) | $`K \cdot S`$ |
| **`EmitBatch`** | `wirehair_v3_encoder_emit_repair_batch` across `64` repairs (`R0`: `K` repairs up to `64`) | $`N_{\mathrm{emit}} \cdot S`$ |
| **`TryDecode`** | Zero-copy `external_output_buf` slot staging + `wirehair_v3_decoder_try_decode` | $`K \cdot S`$ |
| **`Full Dec`** | `TryDecode` + `wirehair_v3_decoder_recover` copy into a separate output buffer | $`K \cdot S`$ |
| **`WH2 Enc+Emit / Dec`** | `wirehair_encoder_create` + `n_rep` `wirehair_encode` calls / `K` `wirehair_decode` + `wirehair_recover` | $`K \cdot S`$ |
| **`WH1 Enc+Emit / Dec`** | Legacy V1 profile via `wirehair_encoder_create_with_profile` (`reuseOpt`) + matched `n_rep` repairs | $`K \cdot S`$ |
| **`Dec RAM Ratio`** | $`(\text{Message Bytes} + \text{Decoder Arena Bytes}) / \text{Message Bytes}`$ with `external_output_buf` | Dimensionless ($`1.0\times`$ = ideal) |

---

## 2. Scaling from $`K = 64`$ to $`K = 1,048,576`$ ($`S = 1,408\text{ B}`$)

![Wirehair V3 vs Wirehair V2 and V1 scaling across K = 64 .. 1,048,576](charts/wh3_scaling_vs_wh2_wh1.png)

### 2.1 Single-Thread & Multi-Thread Head-to-Head at `50%` Packet Loss ($`S = 1,408\text{ B}`$)

| Regime | $`K`$ | Thr | WH3 `Cold+Emit` | WH3 `Warm+Emit` | WH3 `WarmPrep` | WH3 `EmitBatch` | WH3 `TryDecode` | WH3 `Full Dec` | WH2 `Enc+Emit` / `Dec` (`1T`) | WH1 `Enc+Emit` / `Dec` (`1T`) | WH3 Dec Arena (RAM Ratio) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `R0-Cauchy` | `64` | `1T` | **14.90 GB/s** | **15.28 GB/s** | `0-copy` | 7.71 GB/s | **14.97 GB/s** | **10.87 GB/s** | 1.61 / 1.23 GB/s | 3.45 / 0.90 GB/s | 53.5 KiB (`1.608x`) |
| `R0-Cauchy` | `64` | `8T` | **33.33 GB/s** | **35.70 GB/s** | `0-copy` | **19.39 GB/s** | **21.22 GB/s** | **12.44 GB/s** | — | — | 53.5 KiB (`1.608x`) |
| `R1-Flat` | `288` | `1T` | 0.35 GB/s | 1.15 GB/s | 1.26 GB/s | 7.58 GB/s | 0.22 GB/s | 0.21 GB/s | 1.86 / **1.80 GB/s** | **2.86** / 1.33 GB/s | 340.1 KiB (`1.859x`) |
| `R1-Flat` | `288` | `8T` | 0.44 GB/s | **4.67 GB/s** | 5.20 GB/s | **34.46 GB/s** | 0.22 GB/s | 0.21 GB/s | — | — | 340.1 KiB (`1.859x`) |
| `R1-Flat` | `1,024` | `1T` | 0.83 GB/s | 1.88 GB/s | 2.19 GB/s | 6.77 GB/s | 0.55 GB/s | 0.53 GB/s | 1.53 / **1.49 GB/s** | **2.56** / 1.30 GB/s | 339.3 KiB (`1.241x`) |
| `R1-Flat` | `1,024` | `8T` | 1.47 GB/s | **9.06 GB/s** | 10.19 GB/s | **46.14 GB/s** | 0.61 GB/s | 0.58 GB/s | — | — | 339.3 KiB (`1.241x`) |
| `R1-Flat` | `4,096` | `1T` | 1.42 GB/s | **2.47 GB/s** | 2.94 GB/s | 7.71 GB/s | 0.54 GB/s | 0.52 GB/s | 1.62 / **1.66 GB/s** | 2.12 / 1.16 GB/s | 791.3 KiB (`1.141x`) |
| `R1-Flat` | `4,096` | `8T` | 3.26 GB/s | **12.57 GB/s** | 14.15 GB/s | **55.77 GB/s** | 0.87 GB/s | 0.81 GB/s | — | — | 791.3 KiB (`1.141x`) |
| `R1-Flat` | `4,096` | `63T` | 2.64 GB/s | 11.11 GB/s | **15.41 GB/s** | 34.30 GB/s | 0.77 GB/s | 0.74 GB/s | — | — | 791.3 KiB (`1.141x`) |
| `R1-Flat` | `16,384` | `1T` | 1.21 GB/s | **1.57 GB/s** | 1.96 GB/s | 4.98 GB/s | 0.40 GB/s | 0.38 GB/s | 1.30 / **1.06 GB/s** | 1.18 / 0.66 GB/s | 1.72 MiB (`1.078x`) |
| `R1-Flat` | `16,384` | `63T` | **4.30 GB/s** | **12.02 GB/s** | **16.11 GB/s** | **30.42 GB/s** | 0.57 GB/s | 0.53 GB/s | — | — | 1.72 MiB (`1.078x`) |
| `R1-Flat` | `60,000` | `1T` | **1.08 GB/s** | **1.30 GB/s** | 1.62 GB/s | 3.39 GB/s | 0.57 GB/s | 0.53 GB/s | 0.74 / 0.59 GB/s | 0.61 / 0.42 GB/s | 6.05 MiB (**`1.075x`**) |
| `R1-Flat` | `60,000` | `8T` | 2.85 GB/s | 3.92 GB/s | 4.87 GB/s | 12.66 GB/s | **0.76 GB/s** | **0.69 GB/s** | — | — | 6.05 MiB (**`1.075x`**) |
| `R1-Flat` | `60,000` | `63T` | **4.23 GB/s** | **8.40 GB/s** | **10.56 GB/s** | **24.14 GB/s** | 0.67 GB/s | 0.61 GB/s | — | — | 6.05 MiB (**`1.075x`**) |
| `R2-Ring` | `262,144` | `1T` | 0.37 GB/s | 0.43 GB/s | 0.46 GB/s | 3.09 GB/s | 0.31 GB/s | 0.30 GB/s | Unsupported ($`\gt64\text{K}`$) | Unsupported ($`\gt64\text{K}`$) | 32.90 MiB (**`1.094x`**) |
| `R2-Ring` | `262,144` | `8T` | 0.90 GB/s | 1.11 GB/s | 1.19 GB/s | 8.40 GB/s | **0.54 GB/s** | **0.50 GB/s** | Unsupported | Unsupported | 32.90 MiB (**`1.094x`**) |
| `R2-Ring` | `262,144` | `63T` | **1.41 GB/s** | **2.05 GB/s** | **2.22 GB/s** | **13.50 GB/s** | 0.42 GB/s | 0.39 GB/s | Unsupported | Unsupported | 32.90 MiB (**`1.094x`**) |
| `R2-Ring` | `1,048,576` | `1T` | 0.24 GB/s | 0.28 GB/s | 0.30 GB/s | 2.69 GB/s | 0.18 GB/s | 0.18 GB/s | Unsupported ($`\gt64\text{K}`$) | Unsupported ($`\gt64\text{K}`$) | 132.18 MiB (**`1.094x`**) |
| `R2-Ring` | `1,048,576` | `63T` | **1.03 GB/s** | **2.29 GB/s** | **2.43 GB/s** | **18.58 GB/s** | **0.24 GB/s** | **0.23 GB/s** | Unsupported | Unsupported | 132.18 MiB (**`1.094x`**) |

*(Note: $`138,600,448\text{ B} = 138.60\text{ MB}`$ decimal / $`132.18\text{ MiB}`$ binary arena on a $`1,476,395,008\text{ B} = 1.48\text{ GB}`$ message at $`K = 1,048,576, S = 1,408\text{ B}`$, giving exact ratio $`1.0939\times`$.)*

### 2.2 Loss-Rate Sensitivity (`10%`, `50%`, `99%` Loss at $`S = 1,408\text{ B}`$)

| Regime | $`K`$ | Loss | WH3 `Warm+Emit` (`1T` / `63T`) | WH3 `EmitBatch` (`63T`) | WH3 `TryDecode` (`1T` / `63T`) | WH2 `Enc+Emit` / `Dec` (`1T`) | Extra Packets |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `R0-Cauchy` | `64` | `10%` | **61.64** / 31.03 GB/s | 15.28 GB/s | **42.23** / 13.12 GB/s | 1.67 / 1.25 GB/s | `0` |
| `R0-Cauchy` | `64` | `50%` | **15.28** / 15.59 GB/s | 13.21 GB/s | **14.97** / 7.80 GB/s | 1.61 / 1.23 GB/s | `0` |
| `R0-Cauchy` | `64` | `99%` | 7.57 / **12.87 GB/s** | 14.13 GB/s | 6.52 / **12.93 GB/s** | 1.48 / 1.11 GB/s | `0` |
| `R1-Flat` | `4,096` | `10%` | 2.85 / **18.46 GB/s** | 27.81 GB/s | **0.92** / 0.91 GB/s | 1.98 / 0.79 GB/s | `0` |
| `R1-Flat` | `4,096` | `50%` | 2.47 / **11.11 GB/s** | 34.30 GB/s | 0.54 / 0.77 GB/s | 1.62 / **1.66 GB/s** | `0` |
| `R1-Flat` | `4,096` | `99%` | 2.15 / **8.94 GB/s** | **41.10 GB/s** | 0.28 / 0.51 GB/s | 1.66 / **1.39 GB/s** | `0` |
| `R1-Flat` | `16,384` | `10%` | 1.88 / **19.66 GB/s** | 22.76 GB/s | 0.87 / **0.93 GB/s** | 1.41 / **1.14 GB/s** | `0` |
| `R1-Flat` | `60,000` | `10%` | **1.55** / **9.87 GB/s** | 20.78 GB/s | 0.64 / **0.67 GB/s** | 0.82 / 0.65 GB/s | `0` |
| `R1-Flat` | `60,000` | `99%` | **1.10** / **7.02 GB/s** | **26.17 GB/s** | 0.32 / **0.59 GB/s** | 0.66 / 0.55 GB/s | `0` |
| `R2-Ring` | `262,144` | `10%` | 0.45 / **2.22 GB/s** | 10.43 GB/s | 0.53 / **0.70 GB/s** | Unsupported | `0` |
| `R2-Ring` | `262,144` | `99%` | 0.40 / **1.96 GB/s** | **19.83 GB/s** | 0.26 / **0.42 GB/s** | Unsupported | `0` |
| `R2-Ring` | `1,048,576` | `10%` | 0.29 / **2.39 GB/s** | 16.89 GB/s | 0.22 / **0.24 GB/s** | Unsupported | `0` |
| `R2-Ring` | `1,048,576` | `99%` | 0.27 / **2.18 GB/s** | **18.80 GB/s** | 0.16 / **0.23 GB/s** | Unsupported | `0` |

---

## 3. Arena Memory Footprint & Block-Size Sweep ($`S = 64\text{ B}`$, $`1,408\text{ B}`$, $`64\text{ KiB}`$)

![Wirehair V3 8-Phase Arena Footprint and Payload-Size Scaling](charts/wh3_ram_and_payload_sweep.png)

### 3.1 Large-Payload (`S = 65,536 B` = `64 KiB`, `50%` Loss) & Tiny-Packet (`S = 64 B`, `50%` Loss) Sweep

| Regime | $`K`$ | $`S`$ | Message Size | WH3 `Cold+Emit` (`1T` / `63T`) | WH3 `Warm+Emit` (`1T` / `63T`) | WH3 `TryDecode` (`1T` / `63T`) | WH2 `Enc+Emit` / `Dec` (`1T`) | WH3 Dec Arena (RAM Ratio) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `R0-Cauchy` | `64` | `64 B` | 4.0 KiB | **3.27** / 1.29 GB/s | **3.68** / 1.47 GB/s | **3.44** / 1.11 GB/s | 0.21 / 0.21 GB/s | 11.5 KiB (`3.875x`) |
| `R1-Flat` | `16,384` | `64 B` | 1.00 MiB | **0.18** / **0.24 GB/s** | **0.64** / **0.97 GB/s** | 0.16 / **0.19 GB/s** | 0.18 / 0.16 GB/s | 1.65 MiB (`2.652x`) |
| `R1-Flat` | `60,000` | `64 B` | 3.66 MiB | **0.17** / **0.28 GB/s** | **0.48** / **1.08 GB/s** | **0.17** / **0.21 GB/s** | 0.14 / 0.13 GB/s | 5.98 MiB (`2.632x`) |
| `R2-Ring` | `1,048,576` | `64 B` | 64.0 MiB | 0.05 / 0.07 GB/s | 0.20 / **0.29 GB/s** | 0.05 / 0.06 GB/s | Unsupported | 131.89 MiB (`3.061x`) |
| `R0-Cauchy` | `64` | `64 KiB` | 4.00 MiB | 12.44 / **118.54 GB/s** | 12.41 / **134.88 GB/s** | 13.91 / **19.65 GB/s** | 1.51 / 1.28 GB/s | 2.01 MiB (`1.502x`) |
| `R1-Flat` | `1,024` | `64 KiB` | 64.0 MiB | **1.61** / **11.96 GB/s** | **1.65** / **13.81 GB/s** | 0.78 / 0.74 GB/s | 1.58 / **1.09 GB/s** | 2.29 MiB (**`1.036x`**) |
| `R1-Flat` | `4,096` | `64 KiB` | 256 MiB | **2.09** / **15.30 GB/s** | **2.13** / **16.59 GB/s** | 0.63 / **4.03 GB/s** | 1.58 / 1.11 GB/s | 4.25 MiB (**`1.017x`**) |
| `R1-Flat` | `16,384` | `64 KiB` | 1.00 GiB | **1.63** / **17.53 GB/s** | **1.65** / **18.10 GB/s** | 0.40 / 1.09 GB/s | 1.61 / **1.15 GB/s** | 5.20 MiB (**`1.005x`**) |
| `R1-Flat` | `60,000` | `64 KiB` | 3.66 GiB | **0.98** / **11.04 GB/s** | **0.99** / **11.31 GB/s** | **0.52** / **0.64 GB/s** | Unsupported ($`\gt2\text{ GiB}`$) | 9.53 MiB (**`1.0025x`**) |

*(Note: Legacy Wirehair V1/V2 `wirehair_encoder_create` takes a 32-bit `uint64_t`/`uint32_t`-clamped message size limit and rejects $`K = 60,000, S = 65,536\text{ B}`$ ($`3.93\text{ GB}`$), whereas Wirehair V3 decodes the $`3.93\text{ GB}`$ object using only $`9.99\text{ MB}`$ (`9.53 MiB`) of decoder arena — **`0.25%` memory overhead (`1.0025x`)**.)*

---

## 4. Cross-ISA Single-Thread Portability (`AVX512_GFNI` .. `SCALAR`)

![Wirehair V3 Cross-ISA Single-Thread Portability](charts/wh3_isa_portability.png)

All `6` x86 backends below (plus the `7`-target ARM64 NEON backend validated across baseline `ARMv8.0-A`, AWS Graviton3 `neoverse-v1`, NVIDIA GB300 `neoverse-v2`, and Apple Silicon `apple-m3`) produce **bit-for-bit identical wire packets and identical Q60 degree schedules**:

| ISA Backend | `K = 64` (`R0-Cauchy`) `Warm+Emit` / `TryDecode` | `K = 1,024` (`R1-Flat`) `Warm+Emit` / `TryDecode` | `K = 16,384` (`R1-Flat`) `Warm+Emit` / `TryDecode` | `K = 60,000` (`R1-Flat`) `Warm+Emit` / `TryDecode` | `K = 262,144` (`R2-Ring`) `Warm+Emit` / `TryDecode` |
| :--- | ---: | ---: | ---: | ---: | ---: |
| **`AVX-512 + GFNI`** | **15.38** / **15.10 GB/s** | **1.89** / **0.55 GB/s** | **1.56** / **0.40 GB/s** | **1.31** / **0.56 GB/s** | **0.44** / **0.31 GB/s** |
| **`AVX-512`** *(no GFNI)* | 0.36 / 0.34 GB/s | 0.91 / 0.35 GB/s | 1.49 / 0.35 GB/s | 1.27 / 0.49 GB/s | 0.43 / 0.31 GB/s |
| **`AVX2 + GFNI`** | 7.74 / 5.99 GB/s | 0.62 / 0.21 GB/s | 0.73 / 0.17 GB/s | 0.50 / 0.20 GB/s | 0.37 / 0.24 GB/s |
| **`AVX2`** *(no GFNI)* | 0.38 / 0.36 GB/s | 0.62 / 0.21 GB/s | 0.72 / 0.17 GB/s | 0.51 / 0.20 GB/s | 0.36 / 0.24 GB/s |
| **`SSSE3`** | 0.18 / 0.17 GB/s | 0.37 / 0.18 GB/s | 0.41 / 0.16 GB/s | 0.33 / 0.19 GB/s | 0.20 / 0.16 GB/s |
| **`Scalar C++20`** | 0.095 / 0.093 GB/s | 0.052 / 0.037 GB/s | 0.29 / 0.13 GB/s | 0.30 / 0.17 GB/s | 0.17 / 0.13 GB/s |

- **In `R0-Cauchy` ($`K \lt 288`$):** `VGF2P8AFFINEQB` accelerates planar $`\mathbb{F}_{2^8}`$ (`0x11D`) Cauchy matrix-multiply by **`163x`** on `AVX-512+GFNI` and **`82x`** on `AVX2+GFNI` relative to `Scalar` (with zero `.init_array` startup constructors via a `2 KiB` `consteval` `.rodata` matrix table).
- **In `R1-Flat` and `R2-Ring` ($`K \ge 288`$):** Because the outer graph and $`64`$-column heavy closure operate primarily via wide XOR peeling, `16x16` nibble-tag tables, and M4RI row operations, **non-GFNI `AVX-512` retains `95%–99%` of `AVX-512+GFNI` throughput** at $`K \ge 16,384`$ (`1.49` vs `1.56 GB/s` at $`K = 16,384`$; `0.43` vs `0.44 GB/s` at $`K = 262,144`$).

---

## 5. Same-Host Cross-Reference vs. Serval & RaptorQ (Threadripper 9980X)

For architectural context, the table below cross-references verified single-thread (`AVX-512+GFNI`, $`S = 1,408\text{ B}`$, `50%` loss) measurements recorded on the **same AMD Ryzen Threadripper 9980X** in the companion [`catid/serval`](https://github.com/catid/serval) benchmark suite (`serval_v2_benchmarks.csv` for Serval `BLOCK_PC` `0x11D`; `competitors/mode1_fountain.csv` for RFC 6330 `cberner/raptorq` with cached `SourceBlockEncodingPlan`):

| Codec / Engine | Max $`K`$ | Overhead | `K = 64` Enc / Dec (`1T`) | `K = 1,024` Enc / Dec (`1T`) | `K = 4,096` Enc / Dec (`1T`) | `K = 16,384` Enc / Dec (`1T`) | `K = 262,144` Enc / Dec (`1T`) |
| :--- | ---: | :--- | ---: | ---: | ---: | ---: | ---: |
| **Wirehair V3 (`WIREHAIR_3.0`)** | **`4,194,304`** | `0` (`R0`), `+0.02` avg (`R1/R2`) | **15.28** / **14.97 GB/s** | 1.88 / 0.55 GB/s | 2.47 / 0.54 GB/s | 1.57 / 0.40 GB/s | **0.43** / **0.31 GB/s** |
| **Wirehair V2 (`WIREHAIR_2.0`)** | `64,000` | `+0.02` avg | 1.61 / 1.23 GB/s | 1.53 / 1.49 GB/s | 1.62 / 1.66 GB/s | 1.30 / 1.06 GB/s | Unsupported |
| **RaptorQ (`cberner/raptorq`)** | `56,403` | `+0.02` avg (RFC 6330) | 4.13 / 1.61 GB/s | 3.22 / 1.24 GB/s | 2.77 / 1.07 GB/s | 1.66 / 0.60 GB/s | Unsupported |
| **Serval `BLOCK_PC` (`0x11D`)** | `65,535` *(Mode 1: `16.7M`)* | `+0.02` avg *(Mode 1: `0` MDS)* | *(Mode 1 MDS)* | **4.55** / **4.32 GB/s** | **4.19** / **3.98 GB/s** | **2.65** / **2.74 GB/s** | *(Use Serval Mode 1)* |

### Practical Selection Summary
1. **Use Wirehair V3 (`<wirehair/wirehair_v3.h>`)** when you want a zero-dependency C99 library with **strict zero-heap caller-owned arenas (`hot_alloc == 0`)**, block counts up to **$`K = 4,194,304`$** with **`1.0025x–1.094x` live decoder RAM**, exact-MDS **`15–62 GB/s` (`1T`) / `135 GB/s` (`63T`)** small-block performance ($`K \lt 288`$), multi-threaded `R1/R2` encoding and **`18–56 GB/s` batched repair emission**, arbitrary unpadded packet sizes $`S \ge 7\text{ B}`$, and bit-exact cross-architecture determinism (`x86_64`, `ARM64`, `ILP32`).
2. **Use Wirehair V2 (`<wirehair/wirehair.h>`)** (shipped in the same library binary) when interoperating with existing `WIREHAIR_2.0` (`0x14D`) wire streams, using the Python `wirehair-fec` wrapper, or optimizing single-threaded software decode throughput in the mid-range $`K \in [288, 16384]`$.
3. **Use [Serval (`catid/serval`)](https://github.com/catid/serval)** when you need zero-overhead exact-MDS recovery ($`\varepsilon = 0`$ across all $`K \le 16,777,215`$) or maximum single-core and multi-core decode throughput across $`K = 288 .. 16.7\text{M}`$.
