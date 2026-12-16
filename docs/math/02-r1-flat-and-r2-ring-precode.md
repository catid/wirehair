# Chapter 2 — `R1-Flat` & `R2-Ring` Sparse-Heavy Precode, Q60 CDF & 8-Phase Arena

[Back to `math_details.md`](../../math_details.md) | [Prev: Chapter 1 (`0x11D` & `R0-Cauchy`)](01-field-0x11d-and-r0-cauchy.md) | [Next: Chapter 3 (Wire Format & Receive FSM)](03-wire-format-and-zero-copy-fsm.md)

---

## 2.1 Homogeneous Sparse-Heavy Equation System ($`K \in [288, 4{,}194{,}304]`$)

For $`K \ge 288`$, Wirehair V3 models both systematic packets ($`0 \le i < K`$) and repair packets ($`K \le i < 2^{32}`$) through a single homogeneous linear map over $`n_b + 64`$ intermediate blocks $`Y = (Y_0, \dots, Y_{n_b - 1}, Z_0, \dots, Z_{63})`$:
- **Main sparse columns ($`n_b = K + s`$):** $`s = \max(32, \lceil K / 16 \rceil)`$, incremented until $`\binom{s}{2} \ge 2 K`$ (and rounded up to a multiple of $`L`$ in `R2-Ring`), guaranteeing deduplicated 2-socket check pairs never saturate.
- **Single-register auxiliary closure columns ($`64 = b_0 + h`$):** $`b_0 = 12`$ binary dense parity columns plus $`h = 52`$ algebraic heavy columns, packed into a single `uint64_t` bitmask per equation.

During encoding, $`Y`$ is the unique solution of the $`(s + K) \times (n_b + 64)`$ precode+systematic system:

```math
\begin{bmatrix}
H_{\mathrm{cube}} & H_{\mathrm{aux}} \\
W_{0..K-1} & A_{0..K-1}
\end{bmatrix}
\begin{bmatrix}
Y_{\mathrm{main}} \\
Y_{\mathrm{aux}}
\end{bmatrix}
=
\begin{bmatrix}
0_s \\
X_{0..K-1}
\end{bmatrix}.
```

Every emitted packet $`i \in [0, 2^{32})`$ is then evaluated identically as $`P_i = W_i Y_{\mathrm{main}} \oplus A_i Y_{\mathrm{aux}}`$ (with systematic IDs $`i < K`$ served directly from attached source memory in $`O(1)`$, and zero-loss systematic reception at the decoder bypassing matrix solving completely).

---

## 2.2 Pure-Integer Deterministic Q60 Fixed-Point Degree Distribution

Floating-point degree tables (`double`, `log`, `pow`, FMA) can drift by 1 ULP across compilers, libm implementations, or CPU rounding modes, desynchronizing encoder and decoder graphs. Wirehair V3 computes its entire Matched-Fold degree CDF using **100% pure-integer Q60 unsigned arithmetic** (`WH3_Q60_ONE = 2^{60}`, `codec/v3/wh3_sparse_engine.hpp`):

1. **Exact $`O(1)`$ Base-$`2^{32}`$ 128-by-64 Division (`wh3_u128_div64`):** Normalizes divisor $`D`$ by $`s = 63 - \lfloor \log_2 D \rfloor`$ so $`d = D \cdot 2^s \in [2^{63}, 2^{64})`$, estimates each 32-bit quotient digit from $`d_{\mathrm{hi}} = \lfloor d / 2^{32} \rfloor + 1`$, and applies at most $`2`$ upward correction steps per digit (requiring $`< 20{,}000`$ `consteval` steps for the entire `1,024`-entry `WH3_HCDF` table).
2. **Exact Q60 Natural Logarithm (`wh3_neg_ln_q60`):** Normalizes $`x \in (0, 2^{60}]`$ via $`m = x \cdot 2^k \in [2^{59}, 2^{60}]`$ and evaluates the 19-term `atanh` series for $`z = \frac{1 - m/2^{60}}{1 + m/2^{60}} \in [0, 1/3]`$:
   ```math
   -\ln\!\left(\frac{x}{2^{60}}\right) = k \ln(2) + 2 \sum_{j=0}^{18} \frac{z^{2j + 1}}{2j + 1},
   \qquad
   \mathrm{WH3\_LN2\_Q60} = \operatorname{round}\!\bigl(\ln(2)\cdot 2^{60}\bigr) = \mathtt{0x0B17217F7D1CF79B}.
   ```
3. **Compile-Time Base Harmonic-Exponential Table (`WH3_HCDF`) & Matched-Fold Bisection:**
   - With taper base $`b_0 = 1 - 0.007406 = \frac{992594}{1000000}`$, `WH3_HCDF` tabulates normalized 53-bit cumulative weights $`\sum_{d=2}^{D} \frac{b_0^{d-2}}{d}`$ for $`D \le 1024`$.
   - Given folding cap $`D_0 \in \{64, 256, 512\}`$ and aspect ratio $`\alpha_0 = K / n_b`$, `Wh3DegreeTable::init` bisects the exponential tilt in Q60 over $`[\mathtt{0.002}, \mathtt{0.020}]`$ to match the peeling stability target $`J_{\mathrm{target}} = (1 - \alpha_0)/2`$, folds tail mass above $`D_0`$, and builds a 256-entry `top8_lut` that resolves $`> 96\%`$ of degree draws in $`O(1)`$ without binary search.

---

## 2.3 $`8 \times 64`$ Cube Precode ($`d_{\min} \ge 6`$) & $`64`$-Column Companion Closure

### 2.3.1 3D Cube Check Matrix & Keyed Feistel Bijections
To prevent low-weight stopping sets without dense check rows, Wirehair V3 arranges up to $`8 \times 64 = 512`$ check buckets (`32 KiB` L1D footprint) and permanent high-degree pool indices ($`p_{\mathrm{pool}} \in \{32, 64, 128\}`$) using keyed 4-round balanced Feistel bijections and cycle-walking Format-Preserving Encryption (`wh3_fpe_bijection_batch`) plus $`O(1)`$ division-free colexicographic unranking (`wh3_unrank_small`). Every variable participates in deduplicated check sockets such that any non-empty stopping set of main columns has minimum check-neighborhood weight confirming $`d_{\min} \ge 6`$ (verified by exhaustive pre-freeze witnesses in `test/Wh3Test.cpp`).

### 2.3.2 Single-Register `uint64_t` Heavy Closure via $`\Theta \in \mathbb{F}_2^{64 \times 64}`$
Every equation carries a 64-bit auxiliary mask $`a_i \in \mathbb{F}_2^{64}`$ (`12` binary columns + `52` algebraic columns). During Stage 1.2 row operations, XORing row $`p`$ into row $`r`$ updates the auxiliary tag in a **single 64-bit register XOR** (`tag[r] ^= tag[p]`).

For the $`h = 52`$ algebraic closure columns, payloads are partitioned into 8-byte (64-bit) lanes interpreted as elements of

```math
\mathbb{F}_{2^{64}} \cong \mathbb{F}_2[x] / (x^{64} + x^4 + x^3 + x + 1) \quad (\text{low polynomial }\mathtt{0x1B}).
```

In transposed 8-byte bit-plane form (`plane_0transpose_mul_theta`), multiplying an 8-plane strip $`B = (B_0, \dots, B_7)`$ by the companion generator $`\Theta`$ (`x mod p_64(x)`) requires **only shifts, a byte-rotate on $`B_7`$, and 3 plane XORs** ($`z^4 + z^3 + z + 1`$):

```math
(\Theta B)_7 = B_6,\quad
(\Theta B)_6 = B_5,\quad
(\Theta B)_5 = B_4,\quad
(\Theta B)_4 = B_3 \oplus H,\quad
(\Theta B)_3 = B_2 \oplus H,\quad
(\Theta B)_2 = B_1,\quad
(\Theta B)_1 = B_0 \oplus H,\quad
(\Theta B)_0 = \operatorname{ROL}_8(B_7),
```

where $`H = B_7 \gg 56`$ in each 64-bit lane. Because $`h = 52 < 64`$ (and every unpadded $`S\text{-TAIL}`$ field for $`S \ge 7`$ has degree $`8t \in \{56, 72, 80, 88, 96, 104, 112\} > 52`$), up to $`52`$ sparse rank deficiencies are absorbed into a tiny $`\le 116 \times 116`$ dense Gauss-Jordan closure system (`Stage 1.3`), keeping average packet overhead near $`+0.02`$ packets (`0` extra packets across all `110 / 110` benchmark rows).

---

## 2.4 `R1-Flat` vs. `R2-Ring` Spatial Coupling ($`K > 60{,}000`$)

| Parameter | **`R1-Flat` ($`288 \le K \le 60{,}000`$)** | **`R2-Ring` ($`60{,}001 \le K \le 4{,}194{,}304`$)** |
| :--- | :--- | :--- |
| **Column Index Type** | `uint16_t` ($`n_b = K + s < 65{,}535`$) | `uint32_t` ($`n_b \le 4{,}456{,}448`$) |
| **Ring Slots $`L`$ & Window $`w`$** | $`L = 1`$, $`w = 1`$ (global flat graph) | $`L = 2^{\lceil \log_2 \max(8, \lceil K / 8192 \rceil) \rceil}`$, $`w = 4`$ |
| **Slot Assignment** | Global (`slot 0`) | Keyed Latin Rotor $\sigma_{\mathrm{rnd}}(\mathrm{id} \bmod L)$ (`wh3_keyed_latin_rotor`) |
| **Unpeeled Core Cap $`u_{\mathrm{cap}}`$** | $`288 .. 544`$ columns | $`44 L + p_{\mathrm{pool}} + 384`$ (seam width $`u_{\mathrm{seam}} \le 400`$) |

In `R2-Ring`, `wh3_keyed_latin_rotor` maps packet ID $`i = \mathrm{rnd} \cdot L + \phi`$ ($`\phi \in [0, L)`$) to a starting ring slot via an invertible affine-xorshift permutation over $`\mathbb{Z} / L\mathbb{Z}`$ refreshed each round $`\mathrm{rnd}`$:

```math
x_1 = (\phi \cdot \mathrm{odd}_1) \bmod L, \quad
x_2 = x_1 \oplus (x_1 \gg \lfloor (\log_2 L)/2 \rfloor), \quad
\sigma_{\mathrm{rnd}}(\phi) = y_2 \bmod L,\ \ y_1 = \bigl((x_2 + \mathrm{add}_1)\cdot \mathrm{odd}_2\bigr) \bmod L,\ \ y_2 = y_1 \oplus (y_1 \gg \lfloor (\log_2 L)/2 \rfloor).
```

Because each round $`\mathrm{rnd}`$ forms an exact bijection of $`\{0, \dots, L - 1\}`$, any contiguous burst of $`B = q L + r`$ received packet IDs straddling at most two rounds hits every ring slot $`\in [q, q + 2]`$ times — preventing localized slot starvation under burst loss or ECMP multipath stride drops. Each equation connects strictly to $`w = 4`$ cyclically adjacent slots $`\{\sigma, \sigma+1, \sigma+2, \sigma+3\} \bmod L`$ (plus the tiny global permanent pool), producing a **bordered-band linear system** whose active LU wavefront stays $`O(w \cdot V_{\mathrm{slot}}) = O(1)`$ independent of $`L`$, preserving strict **$`O(K)`$ linear time** all the way to $`K = 4{,}194{,}304`$.

---

## 2.5 Four-Stage Solver & 8-Phase Lifetime-Union Arena (`Wh3LayoutPlanner`)

Both `encode_block` and `try_decode` execute in four decoupled stages:
1. **Stage 1.0 & 1.1 (Zero-DSU Reverse-CSR Peeling):** Constructs the check+packet CSR graph and peels degree-1 and degree-2 cascades using packed `32`-bit row trackers (`24`-bit XOR neighbor sum + `8`-bit residual degree) with zero Disjoint-Set-Union allocations.
2. **Stage 1.2 (512-Bit Slabbed Symbolic Propagation & Bordered-Band M4RI LU):** Propagates `64`-bit auxiliary tags through the peel tree in `64`-byte (`1-ZMM` / `4-Q`) column slabs (`propagate_peel_64b`), then factors the small unpeeled core via M4RI 4-Russian row-echelon LU.
3. **Stage 1.3 (Heavy Closure Gauss-Jordan):** Solves the $`\le 116`$-variable closure over $`\mathbb{F}_{2^{64}}`$ (and $`S\text{-TAIL}`$ if $`8 \nmid S`$). If rank-deficient, `try_decode` returns `WirehairV3_NeedMore` **before touching a single payload byte**.
4. **Stage 2 (Disjoint-Strip Single-Pass Payload Materialization):** Once Stage 1.3 succeeds, partitions $`[0, S)`$ into cache-resident strips across `WirehairV3Exec` workers (`<= 12 KiB` worker stack), applying `16x16` nibble-tag tables and Stage-2 peel replay directly into output blocks.

### Checked 8-Phase Interval Packing (`1.0025x – 1.094x` Live RAM)
`Wh3LayoutPlanner` (`codec/v3/wh3_internal.hpp`) tags every buffer with an 8-bit lifetime mask over phases `P0`, `P1`, `S10`, `S11A`, `S11B`, `S12`, `S13`, and `S2`:
- Buffers whose phase bitmasks satisfy $`\mathrm{mask}_i \mathbin{\&} \mathrm{mask}_j = 0`$ (e.g., Stage 1.1a peeling queues vs. Stage 1.2 M4RI slabs vs. Stage 2 strip buffers, or pre-S2 retry hash tables `WH3_PH_PRE_S2` vs. irrevocable `WH3_PH_S2` output scratch) **alias the exact same arena byte offsets**.
- `Wh3LayoutPlanner::finalize()` runs an unconditional $`O(N^2)`$ pairwise check asserting $`(\mathrm{mask}_i \mathbin{\&} \mathrm{mask}_j) \neq 0 \implies [a_i, b_i) \cap [a_j, b_j) = \emptyset`$. At $`K = 1{,}048{,}576, S = 1{,}408\text{ B}`$ ($`1.48\text{ GB}`$ message), the entire decoder arena occupies just $`138.6\text{ MB}`$ (**`1.0939x` live RAM**); at $`K = 60{,}000, S = 64\text{ KiB}`$ ($`3.93\text{ GB}`$ message), it occupies just $`9.99\text{ MB}`$ (**`1.0025x` live RAM**).
