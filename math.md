# Wirehair V3 Mathematical Overview (~5-Minute Guide)

Wirehair V3 (`WIREHAIR_3.0`) maps an arbitrary $`M`$-byte message ($`M \ge 14`$) and block size $`S \in [7, 64\text{ MiB}]`$ into $`K = \lceil M / S \rceil \in [2, 4{,}194{,}304]`$ source blocks $`X_0, \dots, X_{K-1}`$ (zero-padding the partial final block $`X_{K-1}`$ internally from $`S_{\mathrm{final}} \in [1, S]`$ to $`S`$ bytes without inflating its wire size) and emits an unbounded rateless stream of packets $`P_{\mathrm{id}}`$ for $`\mathrm{id} \in [0, 2^{32})`$:
- **Systematic packets ($`0 \le \mathrm{id} < K`$):** $`P_{\mathrm{id}} = X_{\mathrm{id}}`$ (exact length $`S_{\mathrm{final}}`$ when $`\mathrm{id} = K - 1`$, else $`S`$).
- **Repair packets ($`K \le \mathrm{id} < 2^{32}`$):** Exact length $`S`$ bytes (zero wire padding, even when $`S`$ is prime).

Full derivations and proofs are organized in [`math_details.md`](math_details.md) and the split chapters under [`docs/math/`](docs/math/).

---

## 1. Unified Three-Regime Equation Architecture

Wirehair V3 partitions $`K \in [2, 4{,}194{,}304]`$ into three deterministic regimes selected solely from $`K`$:

| Regime | Block Count $`K`$ | Algebraic Construction | Index Width | Average Extra Packets | Live Decoder RAM ($`S \ge 1408\text{ B}`$) |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **`R0-Cauchy`** | $`2 \le K < 288`$ | Exact-MDS nested Cantor tower $`\mathbb{F}_{2^8} \subset \mathbb{F}_{2^{16}} \subset \mathbb{F}_{2^{32}}`$ + $`S\text{-TAIL}`$ | `uint16_t` / `uint32_t` | **`0` (Exact MDS)** | $`1.50\times - 1.61\times`$ ($`K = 64`$) |
| **`R1-Flat`** | $`288 \le K \le 60{,}000`$ | Sparse Matched-Fold + $`512`$-bucket cube checks + $`64`$-col $`\mathbb{F}_{2^{64}}`$ closure | `uint16_t` | $`\approx 0.02`$ (`0` on `110/110` bench rows) | **`1.0025x – 1.078x`** ($`K \ge 16{,}384`$) |
| **`R2-Ring`** | $`60{,}001 \le K \le 4{,}194{,}304`$ | Tail-biting circular coupled ring ($`L`$ slots, window $`w = 4`$, Latin rotor) | `uint32_t` | $`\approx 0.02`$ (`0` on `110/110` bench rows) | **`1.0935x – 1.0939x`** ($`K = 256\text{K}..1\text{M}`$) |

---

## 2. Standard Primitive RS Base Field (`0x11D`) & Hardware SIMD

Wirehair V3 standardizes on the primitive Reed-Solomon base field used across modern storage and optical standards ( keeping legacy `WIREHAIR_2.0` frozen on `0x14D` for backward wire compatibility):

```math
\mathbb{F}_{2^8} \cong \mathbb{F}_2[z] / (z^8 + z^4 + z^3 + z^2 + 1) \quad (\text{hex }\mathtt{0x11D},\ \text{generator } g = z = \mathtt{0x02},\ \operatorname{ord}(g) = 255).
```

To cover the full $`2^{32}`$ packet ID space in `R0-Cauchy`, Wirehair V3 builds a two-level quadratic Artin-Schreier / Cantor tower over $`\mathbb{F}_{2^8}`$ using $`\kappa = z^5 = \mathtt{0x20}`$, which satisfies $`\operatorname{Tr}_{\mathbb{F}_{2^8}/\mathbb{F}_2}(\kappa) = 1`$:

```math
\mathbb{F}_{2^{16}} = \mathbb{F}_{2^8}[u] / (u^2 + u + \kappa), \qquad
\mathbb{F}_{2^{32}} = \mathbb{F}_{2^{16}}[v] / (v^2 + v + \kappa u).
```

### Hardware Acceleration Across x86 GFNI and ARM64 NEON
1. **Planar x86 GFNI (`VGF2P8AFFINEQB`):** Multiplication by any fixed constant $`c \in \mathbb{F}_{2^8}`$ is an $`\mathbb{F}_2`$-linear operator on $`8`$-bit bytes. Wirehair V3 precomputes all $`256`$ packed $`8 \times 8`$ bit matrices $`M_c \in \mathbb{F}_2^{8 \times 8}`$ at compile time (`consteval`, `2 KiB` `.rodata`, zero `.init_array` startup code), executing `64` byte-multiplies per single `VGF2P8AFFINEQB` instruction on `AVX-512+GFNI`.
2. **Self-Inverse Pascal Shift Isomorphism (`0x11D <-> 0x11B`):** Substituting $`z = w + 1`$ maps $`p_{\mathtt{11D}}(w + 1) = w^8 + w^4 + w^3 + w + 1 = p_{\mathtt{11B}}(w)`$. The resulting basis change is the involutory upper-triangular Pascal matrix ($`T^2 = I_8`$ over $`\mathbb{F}_2`$):
   ```math
   T = T^{-1} = \mathtt{0xFFAACC88F0A0C080},
   ```
   allowing lane-varying products and hardware inversions to conjugate GFNI's native `VGF2P8MULB` / `VGF2P8AFFINEINVQB` instructions cleanly.
3. **Baseline `ARMv8.0-A` NEON 2-Step `PMULL.P8`:** Because $`z^8 \equiv z^4 + z^3 + z^2 + 1`$ (`0x1D`) has degree $`4`$, reducing the upper byte $`H_1`$ (`deg <= 6`) via `vmull_p8(H_1, 0x1D)` produces a second-stage high byte $`H_2`$ of degree $`\le 6 + 4 - 8 = 2 < 8`$. A single 8-bit `vmulq_p8(H_2, 0x1D)` finishes the reduction with zero overflow and zero Crypto/SVE/`eor3` dependencies.

---

## 3. Small-Block Exact MDS: `R0-Cauchy` ($`2 \le K < 288`$)

For $`K < 288`$, repair packet $`r \ge K`$ evaluates a systematic Cauchy linear combination over the smallest tower tier containing $`\max(\mathrm{id})`$:
- **Tier 1 ($`\max(\mathrm{id}) < 256`$):** $`x_r = r \in \mathbb{F}_{2^8}`$, $`y_s = s \in \mathbb{F}_{2^8}`$.
- **Tier 2 ($`256 \le \max(\mathrm{id}) < 65{,}536`$):** $`x_r, y_s \in \mathbb{F}_{2^{16}}`$.
- **Tier 3 ($`\max(\mathrm{id}) \ge 65{,}536`$):** $`x_r = r + 288 \in \mathbb{F}_{2^{32}}`$ (disjoint from $`y_s = s \in [0, K)`$ across the entire $`[K, 2^{32})`$ repair range).

Given $`e`$ erased systematic blocks $`y_{\mathrm{miss}}[0..e-1]`$ and $`e`$ received repairs $`x_{\mathrm{rep}}[0..e-1]`$, the $`e \times e`$ Cauchy submatrix $`C_{i, j} = (x_{\mathrm{rep}}[i] \oplus y_{\mathrm{miss}}[j])^{-1}`$ is always nonsingular (**`0` extra packets**) and admits an explicit $`O(e^2)`$ rank-1 diagonal inverse factorization:

```math
(C_{\mathrm{miss}}^{-1})_{j, i} = \frac{y_f[j]\, x_f[i]}{x_{\mathrm{rep}}[i] \oplus y_{\mathrm{miss}}[j]},
\qquad
x_f[i] = \frac{\prod_{k=0}^{e-1} (x_{\mathrm{rep}}[i] \oplus y_{\mathrm{miss}}[k])}{\prod_{k \neq i} (x_{\mathrm{rep}}[i] \oplus x_{\mathrm{rep}}[k])},
\qquad
y_f[j] = \frac{\prod_{k=0}^{e-1} (x_{\mathrm{rep}}[k] \oplus y_{\mathrm{miss}}[j])}{\prod_{k \neq j} (y_{\mathrm{miss}}[j] \oplus y_{\mathrm{miss}}[k])}.
```

The decoder forms the merged $`e \times K`$ recovery operator $`M = C_{\mathrm{miss}}^{-1} [I_e \mid C_{\mathrm{surv}}]`$ and reconstructs all $`e`$ missing blocks in a single cache-tiled SIMD matrix-multiply pass.

---

## 4. Linear-Time Sparse-Heavy Precode: `R1-Flat` & `R2-Ring` ($`K \ge 288`$)

For $`K \in [288, 4{,}194{,}304]`$, Wirehair V3 expresses every packet (including systematic blocks $`0 \le i < K`$) as a homogeneous sparse-heavy linear equation over $`n_b + 64`$ intermediate blocks $`Y = (Y_{\mathrm{main}}, Y_{\mathrm{aux}})`$, where $`n_b = K + s`$ ($`s \ge \max(32, \lceil K/16 \rceil)`$ with $`\binom{s}{2} \ge 2K`$):

```math
\begin{bmatrix} H_{\mathrm{cube}} & H_{\mathrm{aux}} \\ W_{\mathrm{sys}} & A_{\mathrm{sys}} \end{bmatrix}
\begin{bmatrix} Y_{\mathrm{main}} \\ Y_{\mathrm{aux}} \end{bmatrix}
=
\begin{bmatrix} 0 \\ X \end{bmatrix},
\qquad
P_i = W_i Y_{\mathrm{main}} \oplus A_i Y_{\mathrm{aux}} \quad (\forall i \in [0, 2^{32})).
```

1. **Pure-Integer Deterministic Q60 Degree Schedule:** Degree thresholds are computed strictly in 60-bit unsigned fixed-point (`WH3_Q60_ONE = 2^60`, `WH3_LN2_Q60 = 0x0B17217F7D1CF79B`, `wh3_u128_div64`, 19-term `atanh` logarithm) with **zero floating-point instructions**, guaranteeing bit-identical graphs across x86, ARM64, and 32-bit `ILP32`.
2. **$`8 \times 64`$ Cube Precode ($`d_{\min} \ge 6`$) & $`52 + 12 = 64`$-Column Single-Register Closure:**
   - Each main variable hashes into `3` distinct check buckets across an $`8 \times 64 = 512`$-bucket 3D parity cube (`32 KiB` L1D footprint), eliminating small stopping sets ($`d_{\min} \ge 6`$).
   - The $`64`$ auxiliary heavy columns (`12` binary parity columns + `52` algebraic heavy columns) fit inside a **single `uint64_t` bitmask** per active row. During bordered-band elimination, heavy rows evolve under the companion shift operator $`\Theta`$ of $`p_{64}(x) = x^{64} + x^4 + x^3 + x + 1`$ (`0x1B`), closing up to $`52`$ sparse rank deficiencies in tiny $`\le 116 \times 116`$ Gauss-Jordan algebra over $`\mathbb{F}_{2^{64}}`$ (and exact unpadded $`S\text{-TAIL}`$ fields $`\mathbb{F}_{2^{8t}}`$ with $`8t \ge 56 > 52`$).
3. **Spatially Coupled Circular Ring (`R2-Ring`, $`K > 60{,}000`$):** Partitioning $`n_b`$ across $`L = 2^{\lceil \log_2 \max(8, \lceil K/8192 \rceil) \rceil}`$ ring slots with coupling window $`w = 4`$ and an independent-round keyed Latin rotor bounds the unpeeled seam width ($`u_{\mathrm{seam}} \le 400`$), preserving strict $`O(K)`$ solve complexity up to $`K = 4{,}194{,}304`$.

---

## 5. 8-Phase Arena Compaction & Pigeonhole Zero-Copy Receive FSM

- **8-Phase Lifetime-Union Arena (`1.0025x–1.094x` RAM):** `Wh3LayoutPlanner` assigns every buffer an 8-bit phase mask (`P0` through `S2`) and packs non-overlapping lifetime intervals in a single caller-owned 64-byte-aligned buffer (`0` heap allocations), verified by an unconditional $`O(N^2)`$ pairwise disjointness audit.
- **Pigeonhole `+0 B` Slot-Backup Guarantee:** With `external_output_buf` ($`K`$ slots) and $`E`$ extra arena slots, total slot conservation across $`K + E`$ pool slots guarantees that at `try_decode()` ($`C \ge K`$ committed packets), the displaced systematics $`\lvert S_{\mathrm{disp}} \rvert`$ and pre-reserved missing systematic slots $`\lvert S_{\mathrm{miss}} \rvert`$ satisfy $`\lvert S_{\mathrm{disp}} \rvert + \lvert S_{\mathrm{miss}} \rvert + R_{\ge K} + (C - K) \le E`$. Every displaced payload and uncommitted DMA buffer is evacuated or swap-preserved inside `extra_blocks[0..E-1]` with **zero extra arena bytes**.
