# Mathematical Foundations of Wirehair V3

This short guide (~5-minute read) introduces the **pure-binary + $`\mathbb{F}_{2^{64}}`$ matrix-pencil algebra** behind Wirehair V3. Full theorem statements, proofs, bit-level wire specifications, parameter tables, and bibliographic references live in the split chapters indexed at **[math_details.md](math_details.md)**. Machine-checked **Lean 4 (`v4.35.0-rc2`) + Mathlib** proofs of the core algebraic theorems (**`18` proved theorems**, **`17` definitions**, `0` `native_decide`, verified across Lean's default kernel, `leanchecker`, `nanoda`, and `con-ron`) live in **[proofs/wirehair_v3_bounds/](proofs/wirehair_v3_bounds/README.md)**.

> **Core design goal.** Classical fountain codes either pay dense-elimination costs over byte fields ($`\mathbb{F}_{2^8}`$) or accept higher exact-$`K`$ failure rates. Wirehair V3 keeps nearly all payload arithmetic (every peeling, precode, and bucket update — $`100\%`$ of all $`N`$ equations except $`h \in \{32, 48\}`$ dense check rows) in pure binary XOR over $`\mathbb{F}_2`$, while resolving the residual $`h`$-row system through a **binary matrix pencil** $`A_f \oplus \theta B_f`$ over $`\mathbb{F}_{2^{64}}`$. This architecture achieves:
> - **Continuous scale** from $`K = 2`$ to $`K = 262{,}144`$ source packets ($`7 \le S \le 67{,}108{,}864`$ bytes per packet),
> - **Sub-millionth exact-$`K`$ failure rate ($`\le 7.81 \times 10^{-7}`$ 4-term leading-order analytical estimate; $`2.20 \times 10^{-7}`$ observed across $`1.5 \times 10^8`$ Monte Carlo trials)** across all $`262{,}143`$ values of $`K`$ (`0 / 262,143` encoder `BadSeed` at `seed = 0`), resolving any rare rank deficit or pencil singularity with additional repairs,
> - **Zero byte-field lookup tables** (no $`\mathbb{F}_{2^8}`$, $`\mathbb{F}_{2^{16}}`$, or $`\mathbb{F}_{2^{32}}`$ multiplication tables or Cauchy matrices),
> - **Compact Krylov companion inversion** reducing core field multiplies on each 64-byte strip to $`c`$ vector-scalar products (random-matrix mean $`\mathbb{E}[c] = 2.00`$, $`\mathbb{P}[c \le 3] = 96.1\%`$, deterministic worst case $`c \le m_c \le 48`$), and
> - **Exact unpadded packet lengths** for every $`7 \le S \le 67{,}108{,}864`$ bytes with zero wire padding and identical algebraic rank across main and tail lanes.

---

## 1. The Three-Layer Linear System

Given a message of $`B_{\mathrm{msg}}`$ bytes split into $`K = \lceil B_{\mathrm{msg}} / S \rceil`$ source blocks $`M_0, \dots, M_{K-1}`$ ($`2 \le K \le 262{,}144`$, $`7 \le S \le 67{,}108{,}864`$; final block length $`S_{\mathrm{final}} \in [1, S]`$ zero-extended internally to $`S`$ bytes), Wirehair V3 defines an intermediate symbol vector $`D = (D_0, \dots, D_{N-1})^\top`$ of length

```math
N = K + S_{\mathrm{LDPC}} + h, \qquad h \in \{32, 48\},
```

partitioned into $`a = N - p`$ **active columns** $`[0, a)`$ and $`p \in [20, 320]`$ **permanent-inactive hub columns** $`[a, N)`$. Every packet identifier $`i \in [0, 2^{32})`$ — systematic ($`i \lt K`$) or repair ($`i \ge K`$) — defines an **exact-weight** binary equation combining $`w = 6`$ ($`K \le 1{,}024`$) or $`w = 5`$ ($`K \ge 1{,}025`$) intermediate symbols (executing $`w - 1 \in \{5, 4\}`$ binary XORs):

```math
Y_i = \bigoplus_{j \in \mathrm{supp}(i)} D_j, \qquad \lvert \mathrm{supp}(i) \rvert = \begin{cases} 6 & (K \le 1{,}024), \\ 5 & (K \ge 1{,}025), \end{cases}
```

where $`\mathrm{supp}(i)`$ is drawn deterministically from a domain-separated $`K`$-only SipHash-2-4 key schedule (`"WHV3K002"`, `0x574856334B303032`) whose 128-bit master-key input packs $`(\mathrm{profile\_id}, \mathrm{seed} \oplus c(K), K)`$ bijectively via the certified per-$`K`$ seed-offset involution $`c(K)`$. Stacking $`M_{\mathrm{rx}} \ge K`$ distinct received packets above two zero-valued precode blocks yields:

```math
\begin{pmatrix} G_{\mathrm{rx}} \\ H_{\mathrm{LDPC}} \\ A_{\mathrm{heavy}} \oplus \theta B_{\mathrm{heavy}} \end{pmatrix} D = \begin{pmatrix} Y_{\mathrm{rx}} \\ 0 \\ 0 \end{pmatrix}.
```

1. **Packet rows $`G_{\mathrm{rx}} \in \mathbb{F}_2^{M_{\mathrm{rx}} \times N}`$:** Constant-weight binary rows — weight $`6`$ (`20`-bit draws) for $`K \le 1{,}024`$, weight $`5`$ (`24`-bit draws) for $`K \ge 1{,}025`$ — partitioned across active and hub columns via a 3-class selector using Lemire + Floyd without-replacement sampling ([Ch. 1](docs/math/01-fountain-model-and-precode.md)).
2. **Sparse binary LDPC rows $`H_{\mathrm{LDPC}} \in \mathbb{F}_2^{S_{\mathrm{LDPC}} \times N}`$:** Pure-XOR constraints (mean column weight $`6.5\text{–}9.5`$ for $`K \le 63`$, $`5.5`$ for $`64 \le K \le 128`$, $`4.5`$ for $`129 \le K \le 256`$, and $`2.25\text{–}2.50`$ for $`K \ge 257`$) that keep binary peeling nullity within $`h`$ with high probability.
3. **Heavy matrix-pencil rows $`(A_{\mathrm{heavy}} \oplus \theta B_{\mathrm{heavy}}) \in \mathbb{F}_{2^{64}}^{h \times N}`$:** Only $`h \in \{32, 48\}`$ rows involve $`\theta`$, and every entry has the binary linear form $`a_{r, j} \oplus \theta b_{r, j}`$ ($`a_{r, j}, b_{r, j} \in \mathbb{F}_2`$) with $`\theta = X \bmod (X^{64} + X^4 + X^3 + X + 1)`$ (`0x1B`).

### Sketch of the Matrix Structure (Before vs. After Peeling & Inactivation)

```text
1. Original System Matrix — (M_rx + S_LDPC + h) rows × N columns  (N = K + S_LDPC + h)
   Columns partitioned into: [ Active Columns: a = N - p ]  [ Permanent Hubs: p ]

                        <--------- a = N - p ---------> <-- p -->
                       +-------------------------------+---------+   +-------+   +------+
  Packet rows G_rx     | Sparse exact-weight binary    | Hub     |   |  D_0  |   | Y_rx |
  (M_rx >= K rows)     | w = 6 (K<=1024), w = 5 (else) | taps    |   |  ...  |   | (or  |
                       | 0/1 pure XOR over GF(2)       | (0..4)  |   |       |   |  M)  |
                       +-------------------------------+---------+   |       |   +------+
  Precode H_LDPC       | Sparse pure-XOR check rows    | Hub     | x |  D_j  | = |  0   |
  (S_LDPC rows)        | 0/1 over GF(2) (mean col wt   | taps    |   |       |   |      |
                       | 2.25..9.5 depending on K)     |         |   |  ...  |   +------+
                       +===============================+=========+   |       |   |      |
  Heavy Matrix Pencil  | Dense h rows (h = 32 or 48): a_rj + θ*b_rj | D_N-1 |   |  0   |
  A_heavy + θ*B_heavy  | factored via 3m <= 261 buckets (GF(2^64))  +-------+   +------+
                       +-------------------------------+---------+

2. Permuted Block Form (After Sparse Peeling + DSU Inactivation)
   Columns reordered as: [ Peeled Pivots: P_0 (~98% of N) ] [ Inactive Set U: u = p + u_dsu ]

                        <------ P_0 (~98% of N) ------> <-- u -->
                       +-------------------------------+---------+   +-------+   +-------+
  Peeled rows (P_0)    | \                             |         |   |       |   |       |
  (Unit lower-tri      | | \   L_PP  (unit lower-tri,  |  F_PU   |   |  D_P  |   | Y_piv |
   pure binary!)       | |   \   pure XOR over GF(2))  | (sparse)|   |       |   |       |
                       | |     \                       |         |   +-------+   +-------+
                       +-------------------------------+---------+ x |       | = |       |
  Residual binary      |         0  (eliminated        |  H_res  |   |  D_U  |   | Y_res |
  q = M_rx+S_LDPC-P_0  |             by L_PP)          | (q x u) |   |       |   |       |
                       +===============================+=========+   +-------+   +-------+
  Heavy pencil (h)     | 0 (eliminated via O(N) reverse| A_f+θB_f|               | rhs_h |
  (h = 32 or 48 rows)  |    heavy-tag sweep over L_PP) | (h x f) |               |       |
                       +-------------------------------+---------+               +-------+

  Solve Pipeline:
   [1] Binary RREF (SWAR / M4RI) on H_res splits D_U -> r pivots (D_piv) + f = u-r <= h free vars (D_free).
   [2] Cyclic Krylov over GF(2^64) solves the tiny h x f pencil (A_f + θ*B_f)*D_free = rhs_h (mean 2.00 muls!).
   [3] Pure-XOR back-substitution plugs D_free -> D_piv -> D_U, then replays L_PP forward in L3 cache -> D_P.
```

---

## 2. Three-Bucket Heavy Scatter: $`O(N)`$ Instead of $`O(h N)`$

Evaluating $`A_{\mathrm{heavy}} D`$ and $`B_{\mathrm{heavy}} D`$ directly over $`h = 48`$ dense binary rows would cost $`O(h N)`$ payload updates. Wirehair V3 factors both binary matrices through **$`3 m \le 261`$ compact buckets** ($`m \in [21, 87]`$, satisfying $`N \lt m^3`$ across every band):

- Each column $`j \in [0, N)`$ receives a collision-free triple $`(x_j, y_j, z_j) \in \{0, \dots, m - 1\}^3`$ via uniform collision-free sampling ($`N \le 200`$: a 145-word (1,160-byte) membership bitmap for $`K \le 128`$ and open-addressed hash table for $`K \in [129, 132]`$) or a full-period base-$`m`$ odometer followed by a **5-round ($`200 \lt N \le 8{,}192`$) or 3-round ($`N \gt 8{,}192`$) Generalized Feistel modular-shear bijection** on $`(\mathbb{Z}/m\mathbb{Z})^3`$.
- Each bucket $`b \in [0, 3m)`$ carries a $`2h`$-bit binary tag pair $`(a_b, b_b) \in \mathbb{F}_2^h \times \mathbb{F}_2^h`$, defining

```math
A_{\mathrm{heavy}}[:, j] = a_{x_j} \oplus a_{m + y_j} \oplus a_{2m + z_j}, \qquad B_{\mathrm{heavy}}[:, j] = b_{x_j} \oplus b_{m + y_j} \oplus b_{2m + z_j}.
```

On the standard scatter path, accumulating all $`2h \le 96`$ heavy projections on a 64-byte strip requires **$`3 P_0`$ peeled bucket XORs** into a $`3m`$-row buffer (padded to multiples of 8 rows, at most $`264 \times 64\,\text{B} = 16.5\,\text{KiB}`$), followed by one $`2h \times 3m`$ binary panel projection ([Ch. 1](docs/math/01-fountain-model-and-precode.md), [Ch. 2](docs/math/02-peeling-m4ri-and-panels.md)).

---

## 3. Five-Step Pure-Binary Reduction & Krylov Matrix-Pencil Finish

Because `"WHV3K002"` derives graph keys solely from $`(\mathrm{profile\_id}, \mathrm{seed}, K)`$, symbolic graph compilation is completely independent of both payload values and packet length $`S`$ — allowing one `PROT_READ`-immutable `WirehairV3EncoderPlan` to serve arbitrary $`S \in [7\,\text{B}, 64\,\text{MiB}]`$ (and precompute Direct-Form $`W \in \mathbb{F}_{2^{64}}^{N \times K}`$ for $`K \le 32`$):

1. **Flat-CSR + DSU Inactivation Peeling:** Permanently inactivates the $`p`$ hub columns, peels degree-1 packet (FIFO) and precode (LIFO) rows into a unit lower-triangular factor $`L_{PP}`$, and uses a disjoint-set-union (DSU) bit-length bucket heuristic (falling back to min-active-degree rows) to move a small set $`U`$ ($`p \le u \ll N`$) of columns into the inactive set.
2. **Sequential Slabbed Propagation & M4RI RREF:** Propagates inactive dependence bits across $`L_{PP}`$ in sequential power-of-2 slabs ($`1, 2, 4`$, or $`8`$ 64-bit words, reusing one $`F_{\mathrm{slab}}`$ buffer of at most $`32 N\text{–}64 N`$ bytes) to form the word-aligned augmented matrix $`[H_{\mathrm{res}} \mid I_q]`$. Small instances use `F64`, `F128` or 32-byte-aligned `F192` SWAR RREF according to $`\max(u,q)`$ (up to 64, 128 or 192 bits). Larger instances run Method of Four Russians (`M4RI`) Gray-code elimination up to **8 pivots (`256` entries)**, yielding rank $`r`$, $`f = u - r`$ free variables $`D_{\mathrm{free}}`$, pivot expressions $`D_{\mathrm{piv}} = U_p D_{\mathrm{free}} \oplus Q_{\mathrm{top}} Y_{\mathrm{res}}`$, and $`q_{\mathrm{chk}} = q - r`$ binary checks $`Q_{\mathrm{bot}} Y_{\mathrm{res}} = 0`$. If the rank guard $`f \le h`$ fails, the decoder returns `WirehairV3_NeedMore` without mutating staged slots.
3. **Reverse Heavy-Tag Propagation & Factored `8x8` Bit-Panels:** Sweeps $`2h`$-bit heavy tags backward across the peeling order in $`O(N)`$ scalar bit ops, producing factored panels (`Q_bot`, `Q_top`, `Y_panels`, `U_p_panels`, `R_panels`) executed via `VGF2P8AFFINEQB` on GFNI CPUs or 4-bit nibble-LUT shuffles (`VPSHUFB`/`VQTBL1Q_U8`) on non-GFNI SIMD ([Ch. 2](docs/math/02-peeling-m4ri-and-panels.md)).
4. **Recursive Singular-$`B'`$ Reduction + Cyclic Krylov Companion Chains:** Substituting $`D_P`$ and $`D_{\mathrm{piv}}`$ produces the $`h \times f`$ binary matrix pencil $`(A_f \oplus \theta B_f)\, D_{\mathrm{free}} = \mathrm{rhs}_h`$ ($`A_f, B_f \in \mathbb{F}_2^{h \times f}`$, $`f \le h \le 48`$). Eliminating $`\ker(B_f)`$ over $`\mathbb{F}_2`$ deflates $`\nu = f - m_c`$ steps to a full-column-rank binary core $`B_{\mathrm{core}}`$. Left-inverting $`B_{\mathrm{core}}`$ over $`\mathbb{F}_2`$ ($`L_{\mathrm{inv}} B_{\mathrm{core}} = I_{m_c}`$) yields the binary transition matrix $`T = L_{\mathrm{inv}} A_{\mathrm{core}} \in \mathbb{F}_2^{m_c \times m_c}`$. Cyclic Krylov sifting transforms $`T`$ into upper block-triangular companion blocks of lengths $`L_0, \dots, L_{c-1}`$ ($`\sum L_i = m_c`$, deterministic $`0 \le c \le m_c \le 48`$; random-matrix mean $`\mathbb{E}[c] = 2.00`$, $`\mathbb{P}[c \le 3] = 96.1\%`$). Each block's monic polynomial $`p_i(X) \in \mathbb{F}_2[X]`$ ($`\deg p_i = L_i \le 48 \lt 64`$) is inverted once during compile via extended binary polynomial GCD in $`\mathbb{F}_{2^{64}}`$ for all $`1 \le m_c \le 48`$ (batched via Montgomery's trick), and each 64-byte strip solves each chain via $`L_i - 1`$ Horner shifts, **$`1`$ vector-scalar product** by $`p_i(\theta)^{-1}`$, and $`L_i - 1`$ backward shifts ([Ch. 3](docs/math/03-binary-pencil-and-krylov.md)).
5. **Strip-Parallel Execution & In-L3 Backward-Unpeel:** Each 64-byte strip (`8` independent $`\mathbb{F}_{2^{64}}`$ lanes) executes the compiled Krylov schedule (at most $`2(m_c - c) + \nu \le 94`$ core/deflation shifts, or up to $`190`$ logical shifts across the full strip pass including heavy RHS and residual verification), reverses the unit lower-triangular `piv4`/`piv5` tape while `d_stripe`[$`P_0 \dots N-1`$] $`= 0`$ to restore $`b = L_{PP}\, y`$ in-place inside L3 (`+0 B` RAM), expands $`D_{\mathrm{piv}}`$, replays forward binary peeling in L3 without re-reading scattered packet pointers (or skips Pass 2 when $`u = 0`$), and reconstructs missing source blocks. Independent strips and any unpadded tail run in parallel on up to 63 caller-supplied workers (sharing a monotonic L3 multi-strip slab for large packets). [Chapter 4](docs/math/04-unpadded-tail-and-parallel.md) covers scheduling, strided repair emission and ISA dispatch.

---

## 4. Exact Unpadded Arbitrary Packet Sizes ($`7 \le S \le 67{,}108{,}864`$ Bytes)

When $`S \equiv 0 \pmod 8`$, all bytes run on the 8-byte / 64-byte $`\mathbb{F}_{2^{64}}`$ strip path. Otherwise Wirehair V3 splits $`S = 8 \ell + t`$ with tail width $`t \in \{7, 9, 10, 11, 12, 13, 14\}`$ and extension degree

```math
\delta = 8 t \in \{56, 72, 80, 88, 96, 104, 112\} \gt 48 \ge h.
```

Because every Krylov companion polynomial $`p_i(X) \in \mathbb{F}_2[X]`$ has degree $`L_i \le h \le 48 \lt 56 \le \delta`$, and each tail field $`\mathbb{F}_{2^\delta} = \mathbb{F}_2[\theta_\delta]/(g_\delta(\theta_\delta))`$ uses a Rabin-verified irreducible polynomial $`g_\delta`$, $`g_\delta`$ never divides $`p_i`$. Thus $`p_i(\theta_\delta) \neq 0`$ holds unconditionally: the tail lane reuses the **exact same binary schedule** with zero wire padding and identical algebraic rank ([Ch. 4](docs/math/04-unpadded-tail-and-parallel.md)).

---

## 5. Exact-$`K`$ Rank Conditions & Index Regimes

When $`M_{\mathrm{rx}} = K`$ distinct packets arrive, the binary subsystem $`[G_{\mathrm{rx}};\; H_{\mathrm{LDPC}}]`$ has $`N - h`$ rows and $`N`$ columns, so its nullity satisfies $`f \ge h`$ (with $`f = h`$ iff the binary subsystem has full row rank). Recovery succeeds at $`M_{\mathrm{rx}} = K`$ if and only if $`f = h`$ and the reduced $`h \times h`$ pencil $`A_h \oplus X B_h`$ is nonsingular over $`\mathbb{F}_2[X]`$ (equivalently, full column rank over $`\mathbb{F}_{2^{64}}`$, since any nonzero $`f \times f`$ minor has degree $`\le f \le 48 \lt 64`$). Adversarial or extreme collision draws (for example duplicate supports at tiny $`K`$) lack binary rank and resolve as soon as sufficient independent repair packets arrive. Across all $`262{,}143`$ production values of $`K`$, the 4-term leading-order analytical failure estimate in [Ch. 1](docs/math/01-fountain-model-and-precode.md) (repair–repair and systematic–repair support collisions, empty LDPC row, random $`h \times h`$ binary pencil singularity, and a scatter estimate using $`\min(N-1,3m-2)`$, which is 59 at $`K=2`$) stays strictly below $`8.5 \times 10^{-7} \lt 10^{-6}`$ (max $`7.81 \times 10^{-7}`$ at $`K = 192`$), while higher-order sparse dependencies and peel-core cap exhaustion ($`u \gt u_{\mathrm{cap}}`$) are evaluated empirically across $`1.5 \times 10^8`$ Monte Carlo trials ($`2.20 \times 10^{-7}`$ observed) alongside `0 / 262,143` encoder `BadSeed` at `seed = 0`.

| Regime | Source Packets $`K`$ | Index Width | Heavy Rows $`h`$ | Exact Packet Degree | Measured 1T Zero-Copy RAM ($`S = 1{,}408`$ B, 32 Extra Slots) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Compact (`Pc16`) | $`2 \le K \le 58{,}368`$ | `uint16_t` (across all admitted $`0 \le E_{\mathrm{extra}} \le 1{,}024`$) | $`32`$ or $`48`$ | $`6`$ ($`K \le 1{,}024`$), $`5`$ ($`K \ge 1{,}025`$) | $`1.082\times\text{–}1.090\times`$ ($`K = 4\text{K}\text{..}58{,}368`$); $`1.136\times\text{–}2.137\times`$ ($`K = 64\text{..}1\text{K}`$) |
| Extended (`Pc32`) | $`58{,}369 \le K \le 262{,}144`$ | `uint32_t` (with 16/17-bit packed pivot tape for $`K \le 60{,}000`$) | $`48`$ | $`5`$ | $`1.089\times\text{–}1.095\times`$ ($`\le 1.090\times`$ through $`K = 60{,}000`$; up to $`369\,\text{MB}`$ messages) |

Continue to **[math_details.md](math_details.md)** for complete proofs, bit-level wire equations, and literature references, or inspect **[proofs/wirehair_v3_bounds/](proofs/wirehair_v3_bounds/README.md)** for the 18-theorem Lean 4 formalization.
