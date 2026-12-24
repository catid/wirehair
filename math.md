# Mathematical Foundations of Wirehair V3

This ~5-minute overview introduces the **pure-binary + $`\mathbb{F}_{2^{64}}`$ matrix-pencil algebra** behind Wirehair V3. Full derivations, wire equations, parameter tables, and references live in the split chapters indexed at **[math_details.md](math_details.md)**; **`18` machine-checked Lean 4 theorems** live in **[proofs/wirehair_v3_bounds/](proofs/wirehair_v3_bounds/README.md)**; and the visual step-by-step matrix walkthrough lives in **[code_details.md](code_details.md)**.

> **Core design goal.** Classical byte-field ($`\mathbb{F}_{2^8}`$) fountain codes either pay dense byte-table elimination costs or incur roughly $`1 / 256`$ exact-$`K`$ rank deficits. Wirehair V3 keeps all packet, precode, and bucket updates in pure binary XOR over $`\mathbb{F}_2`$ and confines extension-field algebra to $`h \in \{32, 48\}`$ rows solved as a **binary matrix pencil** $`A_f \oplus \theta B_f`$ over $`\mathbb{F}_{2^{64}}`$:
> - **Continuous scale:** $`2 \le K \le 262{,}144`$ source packets, nominal block sizes $`7 \le S \le 67{,}108{,}864`$ bytes (final block $`S_{\mathrm{final}} \in [1, S]`$).
> - **Sub-millionth exact-$`K`$ failure rate:** $`\le 7.81 \times 10^{-7}`$ leading-order 4-term analytical estimate and $`2.20 \times 10^{-7}`$ observed across $`1.5 \times 10^8`$ Monte Carlo trials (`0 / 262,143` encoder `BadSeed` at `seed = 0`).
> - **Zero byte-field tables & compact Krylov finish:** Core field multiplies per 64-byte strip reduce to $`c`$ vector-scalar products (random-matrix mean $`\mathbb{E}[c] = 2.00`$, deterministic ceiling $`c \le m_c \le 48`$).
> - **Unpadded arbitrary packet sizes:** Any $`S \not\equiv 0 \pmod 8`$ reuses the identical compiled binary schedule on one tail field $`\mathbb{F}_{2^\delta}`$ ($`\delta \in \{56, 72\text{..}112\}`$).

---

## 1. The Three-Layer Linear System

A message of $`B_{\mathrm{msg}}`$ bytes splits into $`K = \lceil B_{\mathrm{msg}} / S \rceil`$ source blocks $`M_0, \dots, M_{K-1}`$ (final block zero-extended internally from $`S_{\mathrm{final}} \in [1, S]`$ to $`S`$ bytes). Wirehair V3 introduces an intermediate symbol vector $`D = (D_0, \dots, D_{N-1})^\top`$ of length

```math
N = K + S_{\mathrm{LDPC}} + h, \qquad h \in \{32, 48\},
```

partitioned into $`a = N - p`$ **active columns** $`[0, a)`$ and $`p \in [20, 320]`$ **permanent-inactive hub columns** $`[a, N)`$. Every packet ID $`i \in [0, 2^{32})`$ — systematic ($`i \lt K`$) or repair ($`i \ge K`$) — combines an exact-weight support drawn via the domain-separated `"WHV3K002"` SipHash-2-4 schedule packing $`(\mathrm{profile\_id}, \mathrm{seed} \oplus c(K), K)`$ bijectively:

```math
Y_i = \bigoplus_{j \in \mathrm{supp}(i)} D_j, \qquad \lvert \mathrm{supp}(i) \rvert = \begin{cases} 6 & (K \le 1{,}024), \\ 5 & (K \ge 1{,}025). \end{cases}
```

Stacking $`M_{\mathrm{rx}} \ge K`$ distinct received packets above two zero-valued precode blocks gives the unified linear system solved by both encoder and decoder (see **[code_details.md](code_details.md)** for the shaded block-form diagrams):

```math
\begin{pmatrix} G_{\mathrm{rx}} \\ H_{\mathrm{LDPC}} \\ A_{\mathrm{heavy}} \oplus \theta B_{\mathrm{heavy}} \end{pmatrix} D = \begin{pmatrix} Y_{\mathrm{rx}} \\ 0 \\ 0 \end{pmatrix}.
```

1. **Packet rows $`G_{\mathrm{rx}} \in \mathbb{F}_2^{M_{\mathrm{rx}} \times N}`$:** Constant-weight binary rows ($`w \in \{6, 5\}`$) sampled without replacement across active and hub columns ([Ch. 1](docs/math/01-fountain-model-and-precode.md)).
2. **Sparse binary LDPC rows $`H_{\mathrm{LDPC}} \in \mathbb{F}_2^{S_{\mathrm{LDPC}} \times N}`$:** Pure-XOR check rows whose column weights keep post-peeling binary nullity within $`h`$ with overwhelming probability ([Ch. 1](docs/math/01-fountain-model-and-precode.md)).
3. **Heavy matrix-pencil rows $`(A_{\mathrm{heavy}} \oplus \theta B_{\mathrm{heavy}}) \in \mathbb{F}_{2^{64}}^{h \times N}`$:** Only $`h \in \{32, 48\}`$ rows use $`\theta = X \bmod (X^{64} + X^4 + X^3 + X + 1)`$ (`0x1B`), with binary entries $`a_{r, j} \oplus \theta b_{r, j}`$ ($`a_{r, j}, b_{r, j} \in \mathbb{F}_2`$).

---

## 2. Three-Bucket Heavy Scatter: $`O(N)`$ Instead of $`O(h N)`$

Evaluating $`A_{\mathrm{heavy}} D`$ and $`B_{\mathrm{heavy}} D`$ directly across $`h = 48`$ dense rows would require $`O(h N)`$ payload updates. Instead, Wirehair V3 factors both binary planes through **$`3 m \le 261`$ compact buckets** ($`m \in [21, 87]`$, $`N \lt m^3`$):

- Each column $`j \in [0, N)`$ is deterministically assigned a distinct bucket triple $`(x_j, y_j, z_j) \in \{0, \dots, m - 1\}^3`$ ([Ch. 1](docs/math/01-fountain-model-and-precode.md)).
- Each bucket $`b \in [0, 3m)`$ holds a $`2h`$-bit binary tag pair $`(a_b, b_b) \in \mathbb{F}_2^h \times \mathbb{F}_2^h`$, defining

```math
A_{\mathrm{heavy}}[:, j] = a_{x_j} \oplus a_{m + y_j} \oplus a_{2m + z_j}, \qquad B_{\mathrm{heavy}}[:, j] = b_{x_j} \oplus b_{m + y_j} \oplus b_{2m + z_j}.
```

Accumulating all $`2h \le 96`$ heavy projections on a 64-byte strip costs just **$`3 P_0`$ peeled bucket XORs** into an L1-resident $`3m`$-row buffer (at most $`264 \times 64\,\text{B} = 16.5\,\text{KiB}`$), followed by one $`2h \times 3m`$ `8x8` bit-panel projection ([Ch. 2](docs/math/02-peeling-m4ri-and-panels.md)).

---

## 3. Five-Step Pure-Binary Reduction & Krylov Matrix-Pencil Finish

Because `"WHV3K002"` derives graph keys solely from $`(\mathrm{profile\_id}, \mathrm{seed}, K)`$, symbolic graph compilation is independent of payload bytes and block size $`S`$, allowing one immutable `WirehairV3EncoderPlan` to serve any $`S \in [7\,\text{B}, 64\,\text{MiB}]`$:

**Step 1 — Inactivation Peeling ($`L_{PP}`$).** Permanently defers the $`p`$ hub columns, peels degree-1 rows into a unit lower-triangular factor $`L_{PP}`$ of dimension $`P_0 = N - u`$, and uses a disjoint-set-union (DSU) degree-2 component heuristic to keep the inactive set $`U`$ small ($`p \le u \ll N`$; [Ch. 2](docs/math/02-peeling-m4ri-and-panels.md)).

**Step 2 — Binary Residual RREF ($`H_{\mathrm{res}}`$).** Eliminates $`D_P`$ across the $`q`$ unpeeled binary rows and reduces $`[H_{\mathrm{res}} \mid I_q]`$ over $`\mathbb{F}_2`$ via word-level SWAR ($`\max(u, q) \le 192`$) or 8-bit `M4RI` Gray-code elimination. This yields rank $`r`$, $`f = u - r`$ free columns $`D_{\mathrm{free}}`$, pivot map $`D_{\mathrm{piv}} = U_p D_{\mathrm{free}} \oplus Q_{\mathrm{top}} Y_{\mathrm{res}}`$, and $`q_{\mathrm{chk}} = q - r`$ consistency rows $`Q_{\mathrm{bot}} Y_{\mathrm{res}} = 0`$ (returning `WirehairV3_NeedMore` without mutating staged packets if $`f \gt h`$).

**Step 3 — Reverse Heavy-Tag Sweep & `8x8` Bit-Panels.** Propagates $`2h`$-bit heavy tags backward across $`L_{PP}`$ in $`O(N)`$ bit operations and packs all binary projections into `8x8` bit-panels for byte-affine SIMD execution ([Ch. 2](docs/math/02-peeling-m4ri-and-panels.md)).

**Step 4 — Singular-$`B_f`$ Deflation & Cyclic Krylov Chains.** Eliminates $`\ker(B_f)`$ over $`\mathbb{F}_2`$ in $`\nu = f - m_c`$ involutive steps to obtain an invertible $`B_{\mathrm{core}}`$, forms $`T = L_{\mathrm{inv}} A_{\mathrm{core}} \in \mathbb{F}_2^{m_c \times m_c}`$, and decomposes $`T`$ into $`c`$ upper block-triangular cyclic companion blocks $`C_i`$ of lengths $`L_0, \dots, L_{c-1}`$ ($`\sum L_i = m_c \le 48`$, $`\mathbb{E}[c] = 2.00`$). Pre-inverting each monic $`p_i(\theta) = \theta^{L_i} \oplus \bigoplus_{j=0}^{L_i-1} c_{i,j}\theta^j \in \mathbb{F}_{2^{64}}`$ once at compile time solves every companion block $`(C_i \oplus \theta I_{L_i}) x = y`$ on a 64-byte strip in **$`1`$ vector-scalar product** and $`2(L_i - 1)`$ 1-bit shifts ([Ch. 3](docs/math/03-binary-pencil-and-krylov.md)):

```math
x_{L_i - 1} = p_i(\theta)^{-1} \bigoplus_{j=0}^{L_i - 1} \theta^j y_j, \qquad x_j = \theta\, x_{j+1} \oplus c_{i, j+1}\, x_{L_i - 1} \oplus y_{j+1} \quad (j = L_i - 2, \dots, 0).
```

**Step 5 — Strip-Parallel Execution & In-L3 Backward-Unpeel.** Independent 64-byte strips (`8` parallel $`\mathbb{F}_{2^{64}}`$ lanes) and any unpadded tail lane run across up to 63 workers. On large-$`K`$ decodes ($`K \ge 4{,}096`$), walking the `piv4` tape backward while $`d_{\mathrm{stripe}}[P_0 \dots N-1] = 0`$ restores $`b = L_{PP}\, y`$ in-place inside L3 (`+0 B` extra workspace), and wide packets tile multi-strip L3 slabs to keep DRAM traffic monotonic ([Ch. 4](docs/math/04-unpadded-tail-and-parallel.md)).

---

## 4. Exact Unpadded Arbitrary Packet Sizes ($`7 \le S \le 67{,}108{,}864`$ Bytes)

When $`S \equiv 0 \pmod 8`$, all payload bytes run on the 8-byte / 64-byte $`\mathbb{F}_{2^{64}}`$ lane path. Otherwise Wirehair V3 splits $`S = 8 \ell + t`$ into $`\ell`$ 8-byte lanes plus **one** unpadded tail lane of width $`t \in \{7, 9, 10, 11, 12, 13, 14\}`$ bytes and extension degree

```math
\delta = 8 t \in \{56, 72, 80, 88, 96, 104, 112\} \gt 48 \ge h.
```

Because every Krylov companion polynomial $`p_i(X) \in \mathbb{F}_2[X]`$ is monic of degree $`L_i \le h \le 48 \lt 56 \le \delta`$, no Rabin-verified irreducible modulus $`g_\delta(X)`$ of degree $`\delta`$ can divide $`p_i(X)`$. Thus $`p_i(\theta_\delta) \neq 0`$ holds unconditionally in $`\mathbb{F}_{2^\delta}`$, and the tail lane reuses the **identical compiled binary schedule** with zero wire padding and identical algebraic rank ([Ch. 4](docs/math/04-unpadded-tail-and-parallel.md)).

---

## 5. Exact-$`K`$ Rank Conditions & Index Regimes

- **Exact algebraic solvability at $`M_{\mathrm{rx}} = K`$:** The binary subsystem $`[G_{\mathrm{rx}};\; H_{\mathrm{LDPC}}]`$ has $`N - h`$ rows and $`N`$ columns, so its nullity satisfies $`f \ge h`$. Decoding succeeds at exact $`K`$ if and only if $`f = h`$ (full binary row rank) and the reduced $`h \times h`$ pencil $`A_h \oplus X B_h`$ has $`\det(A_h \oplus X B_h) \neq 0 \in \mathbb{F}_2[X]`$ (equivalently, full rank over $`\mathbb{F}_{2^{64}}`$, since $`\deg \det \le h \le 48 \lt 64`$). Any rank deficit resolves as soon as additional independent repair packets arrive.
- **Leading-order analytical estimate:** Across all $`262{,}143`$ values of $`K`$, the 4-term leading-order failure estimate in [Ch. 1](docs/math/01-fountain-model-and-precode.md) (support collisions, empty LDPC rows, random $`h \times h`$ binary pencil singularity, and 3-bucket heavy scatter rank) stays strictly below $`8.5 \times 10^{-7}`$ (peaking at $`7.81 \times 10^{-7}`$ at $`K = 192`$).
- **Empirical & certified verification:** Higher-order sparse dependencies and $`u \le u_{\mathrm{cap}}`$ bounds were tested across $`1.5 \times 10^8`$ Monte Carlo trials ($`33`$ exact-$`K`$ misses = $`2.20 \times 10^{-7}`$), alongside `0 / 262,143` encoder `BadSeed` at `seed = 0` and exhaustive prefix-loss certification ([Ch. 1](docs/math/01-fountain-model-and-precode.md)).

| Regime | Source Packets $`K`$ | Index Width | Heavy Rows $`h`$ | Exact Packet Degree $`w`$ |
| :--- | :---: | :---: | :---: | :---: |
| **Compact (`Pc16`)** | $`2 \le K \le 58{,}368`$ ($`K + S_{\mathrm{LDPC}} + E_{\mathrm{extra}} \le 65{,}533`$) | `uint16_t` | $`32`$ ($`K \le 256`$ or $`513\text{..}2{,}048`$) / $`48`$ | $`6`$ ($`K \le 1{,}024`$), $`5`$ ($`K \ge 1{,}025`$) |
| **Extended (`Pc32`)** | $`58{,}369 \le K \le 262{,}144`$ (or sum $`\gt 65{,}533`$) | `uint32_t` (16/17-bit packed `piv4` tape for $`K \le 60{,}000`$) | $`48`$ | $`5`$ |

For measured single-thread and multi-thread decoder RAM ratios across all operating points, see **[BENCHMARKS.md §3–§4](BENCHMARKS.md#4-loss-rate-stability-1099--zero-copy-memory-overhead-1t)**. Continue to **[math_details.md](math_details.md)** for full chapter proofs or **[proofs/wirehair_v3_bounds/](proofs/wirehair_v3_bounds/README.md)** for the Lean 4 formalization.
