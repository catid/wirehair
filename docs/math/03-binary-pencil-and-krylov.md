# Chapter 3: Binary Matrix Pencil & Krylov Companion Chains

> **Navigation:** [Quick Overview](../../math.md) | [Chapter Index](../../math_details.md) | [Prev: Ch. 2](02-peeling-m4ri-and-panels.md) | [Next: Ch. 4](04-unpadded-tail-and-parallel.md)

After binary peeling, M4RI reduction, and reverse heavy-tag propagation ([Ch. 2](02-peeling-m4ri-and-panels.md)), the remaining algebraic system on every 64-byte payload strip is an $`h \times f`$ **binary matrix pencil** over $`\mathbb{F}_{2^{64}}`$:

```math
(A_f \oplus \theta B_f)\, D_{\mathrm{free}} = \mathrm{rhs}_h, \qquad A_f, B_f \in \mathbb{F}_2^{h \times f}, \quad 0 \le f \le h \le 48.
```

A dense pre-inverted $`48 \times 48`$ matrix-vector multiply over $`\mathbb{F}_{2^{64}}`$ costs $`48^2 = 2{,}304`$ scalar field multiplies per 64-bit lane (`18,432` per 64-byte strip) after an $`O(h^3) \approx 48^3 = 110{,}592`$-multiply dense inversion setup. Because $`A_f`$ and $`B_f`$ are **strictly binary** matrices ($`\mathbb{F}_2`$) coupled only by the single generator $`\theta`$, Wirehair V3 compiles the pencil once over $`\mathbb{F}_2`$ via **recursive singular-$`B'`$ reduction** and **cyclic Krylov companion decomposition**, cutting core non-binary strip work to $`c`$ vector-scalar products (random-matrix mean $`\mathbb{E}[c] = 2.00`$, deterministic $`0 \le c \le m_c \le 48`$).

---

## 3.1 The Extension Field $`\mathbb{F}_{2^{64}}`$ (`0x1B`)

Each 64-byte strip holds $`8`$ independent 64-bit lanes $`u \in \mathbb{F}_{2^{64}}`$. On the wire, bytes are **LSB-first** (byte $`0`$ carries polynomial coefficients $`X^0 \dots X^7`$, byte $`7`$ carries $`X^{56} \dots X^{63}`$), representing $`\sum_{k=0}^{63} u_k \theta^k`$ modulo the Rabin-verified irreducible (and primitive) pentanomial:

```math
g_{64}(X) = X^{64} + X^4 + X^3 + X + 1 \in \mathbb{F}_2[X] \qquad (\text{low mask } \texttt{0x1B}).
```

Multiplication by $`\theta = X \bmod g_{64}(X)`$ (`xtime`) shifts left by 1 bit and conditionally XORs `0x1B`:

```math
\theta \cdot u = (u \ll 1) \oplus \bigl(-(u \gg 63) \mathbin{\&} \texttt{0x1B}\bigr).
```

On `AVX-512` backends, all $`8`$ lanes in a 64-byte ZMM register execute `xtime` in parallel (using packed 64-bit addition `VPADDQ` for doubling plus arithmetic right-shift mask and `VPTERNLOGQ`), with zero lookup tables.

---

## 3.2 Step 1: Recursive Singular-$`B'`$ Reduction over $`\mathbb{F}_2`$

The binary matrix $`B_f \in \mathbb{F}_2^{h \times f}`$ is frequently rank-deficient (roughly $`71.1\%`$ of random square binary matrices have $`\ker(B_f) \neq \{0\}`$). Wirehair V3 deflates every null direction of $`B_f`$ purely over $`\mathbb{F}_2`$ before any extension-field arithmetic runs.

### Theorem 3.1 (Recursive Singular-$`B'`$ Deflation over $`\mathbb{F}_2`$)

Let $`A_{\mathrm{act}}, B_{\mathrm{act}} \in \mathbb{F}_2^{h_{\mathrm{act}} \times f_{\mathrm{act}}}`$ denote the active sub-pencil on remaining rows $`R`$ and columns $`C`$ ($`h_{\mathrm{act}} \ge f_{\mathrm{act}} \ge 1`$). Suppose $`v \in \ker(B_{\mathrm{act}}) \setminus \{0\}`$ ($`B_{\mathrm{act}} v = 0`$ over $`\mathbb{F}_2`$) and set $`a = A_{\mathrm{act}} v \in \mathbb{F}_2^{h_{\mathrm{act}}}`$.

1. **Active-pencil singularity witness:** If $`a = 0`$, then $`(A_{\mathrm{act}} \oplus \theta B_{\mathrm{act}}) v = 0`$ for $`v \in \mathbb{F}_2^{f_{\mathrm{act}}} \setminus \{0\}`$, so the active sub-pencil has a nontrivial binary nullvector; lifting $`v`$ back through any prior decoupled pivot rows (whose off-pivot coefficients include $`\theta u^{(B)}_j`$) produces a nonzero nullvector in $`\mathbb{F}_{2^\delta}^f`$ (binary at step $`0`$, and generally extension-field-valued after $`\ge 1`$ deflation steps), proving the full pencil is singular over every binary extension field $`\mathbb{F}_{2^\delta}`$.
2. **Exact binary deflation:** Otherwise let $`p_{\mathrm{row}} = \mathrm{msb}(a)`$ and $`q_{\mathrm{col}} = \mathrm{msb}(v)`$. Let $`V \in \mathrm{GL}_{f_{\mathrm{act}}}(\mathbb{F}_2)`$ replace column $`q_{\mathrm{col}}`$ of $`I`$ by $`v`$ (so $`V^2 = I`$), and let $`E \in \mathrm{GL}_{h_{\mathrm{act}}}(\mathbb{F}_2)`$ add row $`p_{\mathrm{row}}`$ to every row $`r \in \mathrm{supp}(a) \setminus \{p_{\mathrm{row}}\}`$. Then:
   - Column $`q_{\mathrm{col}}`$ of $`E B_{\mathrm{act}} V`$ is identically **$`0`$**, and
   - Column $`q_{\mathrm{col}}`$ of $`E A_{\mathrm{act}} V`$ is the unit vector $`e_{p_{\mathrm{row}}}`$.
   Hence the transformed full pencil is strictly equivalent to the original pencil, and its remaining $`(h_{\mathrm{act}} - 1) \times (f_{\mathrm{act}} - 1)`$ deflated sub-pencil stands in exact bijection with the full solution via the decoupled row-$`p_{\mathrm{row}}`$ back-substitution equation:

```math
w_{q_{\mathrm{col}}} = \tilde{r}_{p_{\mathrm{row}}} \oplus \bigoplus_{j \in C \setminus \{q_{\mathrm{col}}\}} (u^{(A)}_j \oplus \theta u^{(B)}_j)\, w_j,
```

where $`u^{(A)}`$ and $`u^{(B)}`$ are the off-pivot entries of row $`p_{\mathrm{row}}`$ in $`E A_{\mathrm{act}} V`$ and $`E B_{\mathrm{act}} V`$.

*Proof.* Since $`v_{q_{\mathrm{col}}} = 1`$, $`V`$ is an involution over $`\mathbb{F}_2`$ ($`V^2 = I`$, $`\det V = 1`$). Under $`x = V w`$, column $`q_{\mathrm{col}}`$ of $`B_{\mathrm{act}} V`$ is $`B_{\mathrm{act}} v = 0`$ and column $`q_{\mathrm{col}}`$ of $`A_{\mathrm{act}} V`$ is $`A_{\mathrm{act}} v = a`$. Left-multiplying by $`E \in \mathrm{GL}_{h_{\mathrm{act}}}(\mathbb{F}_2)`$ leaves column $`q_{\mathrm{col}}`$ of $`E B_{\mathrm{act}} V`$ equal to $`0`$ while clearing every nonzero entry of $`a`$ outside row $`p_{\mathrm{row}}`$. Because $`E`$ and $`V`$ are invertible over $`\mathbb{F}_2`$, the full transformed system has identical solution set; isolating $`w_{q_{\mathrm{col}}}`$ in row $`p_{\mathrm{row}}`$ removes column $`q_{\mathrm{col}}`$ from all remaining rows and establishes a bijection with the deflated sub-pencil. $`\blacksquare`$

Repeating Theorem 3.1 removes $`\nu = f - m_c`$ column-row pairs until $`B_{\mathrm{core}} \in \mathbb{F}_2^{h_c \times m_c}`$ ($`h_c = h - \nu \ge m_c`$) achieves **full column rank $`m_c`$**. Each deflation step records four 64-bit masks (`rec_elim_rows`, `rec_col_map = v`, `rec_upper_A`, `rec_upper_B`) and one 8-bit pivot-row index (`rec_piv_row`) in separate schedule arrays, costing at most **1 `xtime`** during back-substitution (0 if `rec_upper_B == 0`).

---

## 3.3 Step 2: Reduction to the Binary Transition Matrix $`T`$

Because $`B_{\mathrm{core}} \in \mathbb{F}_2^{h_c \times m_c}`$ has full column rank $`m_c \le h_c`$, binary Gauss–Jordan elimination on $`[B_{\mathrm{core}} \mid I_{h_c}]`$ computes a binary **left inverse** $`L_{\mathrm{inv}} \in \mathbb{F}_2^{m_c \times h_c}`$ satisfying $`L_{\mathrm{inv}} B_{\mathrm{core}} = I_{m_c}`$. Multiplying the core pencil on the left by $`L_{\mathrm{inv}}`$ gives the square $`m_c \times m_c`$ subsystem:

```math
(T \oplus \theta I_{m_c})\, z = y, \qquad T := L_{\mathrm{inv}} A_{\mathrm{core}} \in \mathbb{F}_2^{m_c \times m_c}, \quad y := L_{\mathrm{inv}} r_{\mathrm{cur}}.
```

Notice that $`T`$ is **purely binary** ($`m_c \le 48`$, fitting in $`48`$ `uint64_t` masks). Whenever the rectangular $`h \times f`$ pencil $`A_f \oplus X B_f`$ has full column rank over $`\mathbb{F}_2[X]`$ (equivalently, at least one nonzero $`f \times f`$ maximal minor), this square core uniquely determines the candidate solution $`z`$, and whenever $`f \lt h`$ or $`m_c + \nu \lt h`$ all $`h`$ original heavy rows are verified as detailed in Section 3.6 (skipped when $`f = h`$ and $`m_c + \nu = h`$, where the square $`h \times h`$ pencil is a proven bijection).

---

## 3.4 Step 3: Cyclic Krylov Companion Decomposition over $`\mathbb{F}_2`$

Rather than inverting $`T \oplus \theta I_{m_c}`$ directly over $`\mathbb{F}_{2^{64}}`$, Wirehair V3 builds a binary similarity basis $`W = [w_0, \dots, w_{m_c - 1}] \in \mathrm{GL}_{m_c}(\mathbb{F}_2)`$ that reduces $`T`$ to upper block-triangular **Krylov companion form**.

### Construction (Upper-Echelon Krylov Sifting)

Maintain basis count $`k = 0`$ and an incremental upper-echelon table `piv_vec[b]` keyed by highest pivot bit $`b \in [0, m_c)`$, paired with coordinate mask `piv_comb[b]` expressing `piv_vec[b]` in $`w_0, \dots, w_{k-1}`$:

1. While $`k \lt m_c`$, pick the smallest standard basis vector $`e_{\mathrm{seed}}`$ whose pivot bit is unoccupied, record `start = k`, and set $`v \leftarrow e_{\mathrm{seed}}`$.
2. **Sift $`v`$ against existing pivots:** Reduce $`v`$ against `piv_vec[b]` while accumulating the linear combination mask `cm`:
   - If the remainder $`v_{\mathrm{rem}} \neq 0`$, then $`v`$ is linearly independent of $`\mathrm{span}(w_0, \dots, w_{k-1})`$. Store $`w_k := v`$, set `(piv_vec[msb(v_rem)] = v_rem, piv_comb[msb(v_rem)] = cm ^ (1ULL << k))`, increment $`k`$, and advance $`v \leftarrow T v`$.
   - If $`v_{\mathrm{rem}} = 0`$, the chain closes at length $`L = k - \mathrm{start} \ge 1`$ with dependence

```math
T w_{\mathrm{start} + L - 1} = \bigoplus_{j=0}^{L-1} c_{\mathrm{start} + j}\, w_{\mathrm{start} + j} \;\oplus\; \bigoplus_{j=0}^{\mathrm{start}-1} c_j\, w_j,
```

where the binary coefficients $`c_0, \dots, c_{k-1}`$ are the bits of `cm`. Record chain $`i`$ as `(start, len = L, dep_mask = cm)` and resume Step 1 until $`k = m_c`$.

### Block Structure & Echelon $`W^{-1}`$ Recovery

In basis $`W`$, $`W^{-1} T W`$ is **upper block-triangular** with $`c`$ diagonal companion blocks $`C_0, \dots, C_{c-1}`$ of sizes $`L_0, \dots, L_{c-1}`$ ($`\sum_{i=0}^{c-1} L_i = m_c`$):

```math
W^{-1} T W = \begin{pmatrix} C_0 & M_{0,1} & \cdots & M_{0, c-1} \\ 0 & C_1 & \cdots & M_{1, c-1} \\ \vdots & \vdots & \ddots & \vdots \\ 0 & 0 & \cdots & C_{c-1} \end{pmatrix}, \qquad C_i = \begin{pmatrix} 0 & 0 & \cdots & 0 & c_{i, 0} \\ 1 & 0 & \cdots & 0 & c_{i, 1} \\ 0 & 1 & \cdots & 0 & c_{i, 2} \\ \vdots & \vdots & \ddots & \vdots & \vdots \\ 0 & 0 & \cdots & 1 & c_{i, L_i - 1} \end{pmatrix},
```

and every off-diagonal coupling block $`M_{r, i}`$ is nonzero **only in its final column** (`dep_mask & ((1ULL << start_i) - 1)`). Sifting each standard basis vector $`e_j`$ through the completed `piv_vec`/`piv_comb` table recovers $`W^{-1} \in \mathbb{F}_2^{m_c \times m_c}`$ directly (1 XOR per occupied lower pivot bit, avoiding a separate Gauss–Jordan pass).

### Theorem 3.2 (Unconditional Companion-Chain Nonsingularity & 1-Product Block Solve)

Let $`C_i \in \mathbb{F}_2^{L_i \times L_i}`$ be the $`i`$-th Krylov companion block with monic characteristic polynomial

```math
p_i(X) = X^{L_i} \oplus \bigoplus_{j=0}^{L_i - 1} c_{i, j}\, X^j \in \mathbb{F}_2[X].
```

Over any degree-$`\delta`$ binary extension field $`\mathbb{F}_{2^\delta} = \mathbb{F}_2[\theta]/(g_\delta(\theta))`$ with **$`\delta \gt h`$** ($`\delta = 64 \gt 48 \ge h`$ for the main strip path, and $`\delta \in \{56, 72, \dots, 112\} \gt 48`$ for the unpadded tail path in [Ch. 4](04-unpadded-tail-and-parallel.md)):

1. **Unconditional invertibility:** $`p_i(\theta) \neq 0`$ in $`\mathbb{F}_{2^\delta}`$, so $`(C_i \oplus \theta I_{L_i})`$ and the entire core $`(T \oplus \theta I_{m_c})`$ are invertible with zero field-dependent failures.
2. **Exact 1-product companion solve:** Dropping subscript $`i`$, for any RHS $`(y_0, \dots, y_{L-1})^\top \in \mathbb{F}_{2^\delta}^L`$, the unique solution $`(x_0, \dots, x_{L-1})^\top`$ to $`(C \oplus \theta I_L) x = y`$ is:
   - **Horner fold ($`L - 1`$ shifts):**

```math
t_0 = \bigoplus_{j=0}^{L-1} \theta^j y_j = y_0 \oplus \theta\bigl(y_1 \oplus \theta(\cdots \oplus \theta y_{L-1})\bigr).
```

   - **Single vector-scalar product:**

```math
x_{L-1} = t_0 \cdot p(\theta)^{-1}.
```

   - **Backward shift recurrence ($`L - 1`$ shifts, for $`j = L - 2, L - 3, \dots, 0`$):**

```math
x_j = \theta\, x_{j+1} \oplus c_{j+1}\, x_{L-1} \oplus y_{j+1}.
```

*Proof.*
**(1)** Since $`p_i(X) \in \mathbb{F}_2[X]`$ is monic of degree $`L_i \le m_c \le h \lt \delta`$, $`g_\delta(X)`$ (irreducible of degree $`\delta`$) cannot divide $`p_i(X)`$, so $`p_i(\theta) \neq 0 \in \mathbb{F}_{2^\delta}`$. Because $`W^{-1}(T \oplus \theta I_{m_c}) W`$ is upper block-triangular with diagonal determinants $`\det(C_i \oplus \theta I_{L_i}) = p_i(\theta) \neq 0`$, the core is invertible.

**(2)** Expanding $`(C \oplus \theta I_L) x = y`$ in characteristic $`2`$ gives:

```math
\begin{aligned}
\theta x_0 \oplus c_0 x_{L-1} &= y_0, \\
x_0 \oplus \theta x_1 \oplus c_1 x_{L-1} &= y_1, \\
&\;\;\vdots \\
x_{L-2} \oplus \theta x_{L-1} \oplus c_{L-1} x_{L-1} &= y_{L-1}.
\end{aligned}
```

Multiplying row $`j`$ by $`\theta^j`$ and XORing all $`L`$ rows cancels every interior term $`\theta^{j+1} x_j`$, leaving $`p(\theta) x_{L-1} = t_0`$, whence $`x_{L-1} = t_0 \cdot p(\theta)^{-1}`$. Row $`j + 1`$ then rearranges immediately to $`x_j = \theta x_{j+1} \oplus c_{j+1} x_{L-1} \oplus y_{j+1}`$ for $`j = L - 2, \dots, 0`$. $`\blacksquare`$

---

## 3.5 Step 4: Compile-Time Batch Inversion & Per-Strip Execution

Because $`\deg p_i = L_i \le 48 \lt 64`$, $`p_i(\theta) \in \mathbb{F}_{2^{64}}`$ is directly the 64-bit mask `(1ULL << L_i) | chain_self_mask` (zero modular reduction). Computing $`p_0(\theta)^{-1}, \dots, p_{c-1}(\theta)^{-1}`$ once during compilation dispatches cleanly across two cases:

- **$`m_c = 0`$:** No field inversion required (pure singular-$`B'`$ deflation solved the entire pencil).
- **$`1 \le m_c \le 48`$:** Precomputed `consteval` inverses and `GFNI` maps for constant singleton secondary multipliers $`p_i(\theta) \in \{2, 3\}`$ ($`L_i = 1`$), and — when $`c_{\mathrm{active}} \ge 1`$ non-constant chains ($`L_i \ge 2`$) remain ($`0`$ field inversions when $`c_{\mathrm{active}} = 0`$) — one **extended binary polynomial GCD inversion** (`gf64_inv_egcd_scalar`) in $`\mathbb{F}_{2^{64}}`$ across those $`c_{\mathrm{active}}`$ chains up to $`48`$ plus $`3(c_{\mathrm{active}} - 1)`$ Montgomery batch multiplies ([Montgomery, 1987](#ref-montgomery1987)).

At strip execution time (across 8 parallel 64-bit lanes per 64-byte strip):

1. **Forward RHS deflation replay:** Replay the $`\nu`$ recorded `rec_piv_row` / `rec_elim_rows` binary row operations on the strip's $`h`$-row RHS vector $`\mathrm{rhs}_h`$, producing $`r_{\mathrm{cur}}`$.
2. **Apply fused binary prefix $`M_{\mathrm{pre}} = W^{-1} L_{\mathrm{inv}}`$:** Pre-multiplied during compile and applied to the active rows of $`r_{\mathrm{cur}}`$ via one compact `8x8` bit-panel pass ([Ch. 2](02-peeling-m4ri-and-panels.md)).
3. **Reverse-order chain sweep ($`i = c - 1, \dots, 0`$):** Solve block $`(C_i \oplus \theta I_{L_i}) x^{(i)} = y^{(i)}`$ by Theorem 3.2, then propagate off-diagonal coupling by XORing $`x^{(i)}_{L_i - 1}`$ into $`y_k`$ for each set bit $`k \lt \mathrm{start}_i`$ in `dep_mask_i`.
4. **Recover $`D_{\mathrm{free}}`$:** Map $`z_{\mathrm{core}} = W x`$ via one `8x8` bit-panel pass, then replay the $`\nu`$ singular-$`B'`$ back-substitution steps in reverse order (XORing `rec_upper_A` rows and at most one `xtime` over `rec_upper_B` rows per step).

### Corollary 3.3 (Exact Chain Statistics & Per-Strip Arithmetic Cost)

- **Chain count distribution:** Deterministically $`0 \le c \le m_c \le f \le h \le 48`$ (worst case $`c = m_c`$ when $`T = 0`$). For a uniform random binary transition matrix $`T \in \mathbb{F}_2^{m_c \times m_c}`$ ($`m_c \in \{32, 48\}`$), the cyclic chain count satisfies exact mean **$`\mathbb{E}[c] = 2 - 2^{1 - m_c} \approx 2.0000`$** and **$`\mathbb{P}[c \le 3] = 96.13\%`$**.
- **Algebraic vs. per-ISA multiply cost:** Each 64-byte strip performs **$`c`$ vector-scalar products** (`8c` lane products over $`\mathbb{F}_{2^{64}}`$). Hardware realization varies by ISA ([Ch. 4, Sec. 4.5](04-unpadded-tail-and-parallel.md)): `AVX-512+GFNI` executes `2` wide `VPCLMULQDQ` instructions for chain `0` and `0`-`VPCLMUL` `VGF2P8AFFINEQB` linear maps for secondary chains (`4` cached, remainder built in registers); `AVX-512`, `AVX2+GFNI`, `AVX2`, and `SSSE3` execute `8` 128-bit `PCLMULQDQ` instructions per strip multiply; runtime-gated `ARMv8+Crypto` `NEON_PMULL` executes `8` 64-bit `PMULL.1Q` (`vmull_p64`) carry-less multiplies with lazy `0x1B` reduction; baseline `ARMv8.0-A` `NEON` executes `57` byte-sliced Karatsuba `VMULL.P8` instructions per strip multiply.
- **Logical `xtime` shift counts:** Compiled core + deflation replay uses $`2(m_c - c) + b \le 2(h - 1) \le 94`$ logical 1-bit shifts (`b <= nu` steps with `rec_upper_B != 0`; `AVX-512+GFNI` further pairs consecutive shifts into $`\theta^2`$ steps). Including the $`h`$ heavy-RHS shifts and up to $`h`$ residual-verification shifts (Section 3.6), a full strip pass performs at most $`190`$ logical `xtime`s at $`h = 48`$ (plus a read-only prevalidation pass when overdetermined). The Krylov working state is compact (`48 x 64 B = 3 KiB` per strip).

---

## 3.6 Full $`h`$-Row Residual Verification

Two distinct consistency checks govern overdetermined or rank-reduced systems:

1. **Binary residual check ($`q_{\mathrm{chk}} \gt 0`$):** Whenever $`q_{\mathrm{chk}} = q - r \gt 0`$ redundant binary equations remain after M4RI RREF (for example, duplicate-support packets even when $`f = h`$), Stage 2 read-only prevalidation ([Ch. 4, Sec. 4.3](04-unpadded-tail-and-parallel.md)) verifies $`Q_{\mathrm{bot}} Y_{\mathrm{res}} = 0`$ across every strip and tail lane independently of the heavy pencil.
2. **Heavy $`h`$-row pencil residual check ($`f \lt h`$ or $`m_c + \nu \lt h`$):** When $`f = h`$ and $`m_c + \nu = h`$, the square $`h \times h`$ pencil $`A_h \oplus \theta B_h`$ is a proven nonsingular linear bijection over $`\mathbb{F}_{2^{64}}`$, so heavy `orig_A`/`orig_B` panels and heavy residual verification are skipped unconditionally (`2 * 36` active LUT cells instead of `4 * 36`). Otherwise ($`f \lt h`$ or $`m_c + \nu \lt h`$), solving the square $`m_c \times m_c`$ core yields the unique candidate $`D_{\mathrm{free}}`$, which is checked against all $`h`$ original heavy rows:

```math
\Delta_r = \mathrm{rhs}_r \;\oplus\; \bigoplus_{j : A_f[r, j] = 1} D_{\mathrm{free}}[j] \;\oplus\; \theta \Bigl(\bigoplus_{j : B_f[r, j] = 1} D_{\mathrm{free}}[j]\Bigr) \qquad (0 \le r \lt h).
```

If any strip or tail lane exhibits $`\Delta_r \neq 0`$, the read-only prevalidation pass ([Ch. 4](04-unpadded-tail-and-parallel.md)) aborts atomically and returns **`WirehairV3_CorruptPayload`** before mutating any output memory. This result remains latched until decoder reinitialization. Note that this is strictly an **algebraic consistency check** on overdetermined equations — consistent corruptions (including square full-rank systems with $`M_{\mathrm{rx}} = K`$ or the all-systematic shortcut) pass algebraically and require a transport CRC for accidental-error detection or an AEAD/MAC for cryptographic integrity.

---

## Primary References for Chapter 3

- <a id="ref-wiedemann1986"></a>D. H. Wiedemann, "Solving Sparse Linear Equations over Finite Fields," *IEEE Transactions on Information Theory*, 32(1):54–62, Jan. 1986.
- <a id="ref-coppersmith1994"></a>D. Coppersmith, "Solving Homogeneous Linear Equations over GF(2) via Block Wiedemann Algorithm," *Mathematics of Computation*, 62(205):333–350, Jan. 1994.
- <a id="ref-montgomery1987"></a>P. L. Montgomery, "Speeding the Pollard and Elliptic Curve Methods of Factorization," *Mathematics of Computation*, 48(177):243–264, Jan. 1987.
- <a id="ref-gantmacher1959"></a>F. R. Gantmacher, *The Theory of Matrices*, Vol. 2, Ch. XII ("Singular Pencils of Matrices"), Chelsea Publishing, 1959.
- <a id="ref-lidlniederreiter"></a>R. Lidl and H. Niederreiter, *Finite Fields*, 2nd ed., Cambridge University Press, 1997.
