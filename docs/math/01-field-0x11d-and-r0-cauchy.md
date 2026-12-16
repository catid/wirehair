# Chapter 1 — Standard `0x11D` Field Tower, Hardware SIMD & `R0-Cauchy` MDS

[Back to `math_details.md`](../../math_details.md) | [Next: Chapter 2 (`R1-Flat` & `R2-Ring` Precode)](02-r1-flat-and-r2-ring-precode.md)

---

## 1.1 Standard Primitive Reed-Solomon Base Field (`0x11D`)

Wirehair V3 constructs its byte-level finite field over the primitive degree-8 polynomial

```math
p_8(z) = z^8 + z^4 + z^3 + z^2 + 1 \in \mathbb{F}_2[z] \quad (\text{hex }\mathtt{0x11D},\ \text{tail }\mathtt{0x1D}).
```

Every byte $`a = \sum_{i=0}^7 a_i 2^i \in \{0, \dots, 255\}`$ represents the polynomial $`\sum_{i=0}^7 a_i z^i \in \mathbb{F}_{2^8}`$. Because $`p_8(z)`$ is primitive over $`\mathbb{F}_2`$, the monomial $`g = z`$ (`0x02`) generates the full multiplicative group $`\mathbb{F}_{2^8}^\times`$ of order $`255 = 3 \cdot 5 \cdot 17`$:

```math
\operatorname{ord}(g) = 255, \qquad g^{255} = 1, \qquad (\mathtt{0x53})^{-1} = \mathtt{0x8C} \pmod{p_8(z)}.
```

`WH3_GF8_TAB` (`codec/v3/wh3_kernels.hpp`) evaluates `exp[0..511]`, `log[0..255]` (with convention `log[0] = 0` for branchless Cauchy products), and `inv[0..255]` via `consteval` at compile time, emitting pure `.rodata` with zero `.init_array` dynamic initializers.

---

## 1.2 Nested Quadratic Artin-Schreier / Cantor Tower ($`\mathbb{F}_{2^8} \subset \mathbb{F}_{2^{16}} \subset \mathbb{F}_{2^{32}}`$)

To index packet IDs across the entire 32-bit range $`[0, 2^{32})`$ without table blowup, Wirehair V3 builds two successive Artin-Schreier quadratic extensions over $`\mathbb{F}_{2^8}`$:

### Level 1: $`\mathbb{F}_{2^{16}} = \mathbb{F}_{2^8}[u] / (u^2 + u + \kappa)`$
A quadratic polynomial $`u^2 + u + \kappa \in \mathbb{F}_{2^8}[u]`$ is irreducible over $`\mathbb{F}_{2^8}`$ if and only if the absolute trace satisfies

```math
\operatorname{Tr}_{\mathbb{F}_{2^8}/\mathbb{F}_2}(\kappa) = \bigoplus_{j=0}^{7} \kappa^{2^j} = 1.
```

Choosing $`\kappa = z^5 = \mathtt{0x20}`$ gives $`\operatorname{Tr}_{\mathbb{F}_{2^8}/\mathbb{F}_2}(\mathtt{0x20}) = 1`$ (enforced at compile time via `static_assert(wh3_gf8_trace_ref(0x20) == 1)`). Writing elements in little-endian byte order as $`A = a_0 + a_1 u`$ and $`B = b_0 + b_1 u`$ ($`a_i, b_i \in \mathbb{F}_{2^8}`$), Karatsuba multiplication uses `3` $`\mathbb{F}_{2^8}`$ multiplies:

```math
(a_0 + a_1 u)(b_0 + b_1 u) = \bigl(a_0 b_0 \oplus \kappa\, a_1 b_1\bigr) + \bigl((a_0 \oplus a_1)(b_0 \oplus b_1) \oplus a_0 b_0\bigr) u.
```

When multiplying a streaming payload $`v = v_0 + v_1 u`$ by a fixed scalar $`C = a + b u`$, precomputing $`\kappa b`$ and $`a \oplus b`$ reduces each 16-bit lane multiply to a fused 2-shuffle byte linear operator:

```math
C \cdot v = \bigl(a\, v_0 \oplus (\kappa b)\, v_1\bigr) + \bigl(b\, v_0 \oplus (a \oplus b)\, v_1\bigr) u.
```

### Level 2: $`\mathbb{F}_{2^{32}} = \mathbb{F}_{2^{16}}[v] / (v^2 + v + \mu)`$ with $`\mu = \kappa u`$
For $`\mu = \kappa u \in \mathbb{F}_{2^{16}}`$, the relative trace is $`\operatorname{Tr}_{\mathbb{F}_{2^{16}}/\mathbb{F}_{2^8}}(\kappa u) = \kappa u \oplus \kappa(u \oplus 1) = \kappa`$, hence the absolute trace is

```math
\operatorname{Tr}_{\mathbb{F}_{2^{32}}\text{-base}}(\mu) = \operatorname{Tr}_{\mathbb{F}_{2^{16}}/\mathbb{F}_2}(\kappa u) = \operatorname{Tr}_{\mathbb{F}_{2^8}/\mathbb{F}_2}(\kappa) = 1.
```

Therefore $`v^2 + v + \kappa u`$ is irreducible over $`\mathbb{F}_{2^{16}}`$, yielding $`\mathbb{F}_{2^{32}}`$ with basis $`\{1, u, v, u v\}`$ over $`\mathbb{F}_{2^8}`$ and 3-multiply Karatsuba product over $`\mathbb{F}_{2^{16}}`$:

```math
(A_0 + A_1 v)(B_0 + B_1 v) = \bigl(A_0 B_0 \oplus (\kappa u)\, A_1 B_1\bigr) + \bigl((A_0 \oplus A_1)(B_0 \oplus B_1) \oplus A_0 B_0\bigr) v.
```

---

## 1.3 Multi-ISA Hardware Algebra (`VGF2P8AFFINEQB`, Pascal `T`, and 2-Step NEON `PMULL`)

### 1.3.1 Planar x86 GFNI (`VGF2P8AFFINEQB`)
Intel/AMD GFNI provides `VGF2P8AFFINEQB(x, M, imm8)`, which evaluates $`y = M x \oplus \mathrm{imm8}`$ over $`\mathbb{F}_2^8`$ on 64 bytes simultaneously (`ZMM`), packing row $`7 - r`$ of $`M \in \mathbb{F}_2^{8 \times 8}`$ into byte $`r`$ of a `uint64_t` qword. Because multiplication by a fixed constant $`c \in \mathbb{F}_{2^8}`$ is $`\mathbb{F}_2`$-linear with $`j`$-th column $`c \cdot z^j \bmod p_8(z)`$, `WH3_GFNI_MUL_MAT_11D.mat[c]` (`2,048 B` in `.rodata`) encodes exact `0x11D` multiplication with **zero isomorphism overhead** on every planar scale/FMA kernel.

### 1.3.2 Self-Inverse Pascal Shift Isomorphism (`0x11D <-> 0x11B`)
GFNI's non-constant lane-by-lane multiply (`VGF2P8MULB`) and hardware inversion (`VGF2P8AFFINEINVQB`) are hardwired to the AES polynomial $`p_{\mathtt{11B}}(w) = w^8 + w^4 + w^3 + w + 1`$. Applying the affine shift $`z = w + 1`$ over $`\mathbb{F}_2`$ gives:

```math
\begin{aligned}
p_8(w + 1) &= (w + 1)^8 + (w + 1)^4 + (w + 1)^3 + (w + 1)^2 + 1 \\
&= (w^8 + 1) + (w^4 + 1) + (w^3 + w^2 + w + 1) + (w^2 + 1) + 1 \\
&= w^8 + w^4 + w^3 + w + 1 = p_{\mathtt{11B}}(w).
\end{aligned}
```

Thus $`\Phi : \mathbb{F}_2[z]/(p_8(z)) \to \mathbb{F}_2[w]/(p_{\mathtt{11B}}(w))`$ defined by $`\Phi(z^j) = (w + 1)^j`$ is an exact ring isomorphism. Since $`\Phi(\Phi(z)) = (z + 1) + 1 = z`$, its $`8 \times 8`$ upper-triangular Pascal matrix $`T_{r, j} = \binom{j}{r} \bmod 2`$ is **strictly self-inverse** ($`T^2 = I_8`$):

```math
T = T^{-1} = \mathtt{0xFFAACC88F0A0C080}, \qquad
a \otimes_{\mathtt{11D}} b = T\bigl((T a) \otimes_{\mathtt{11B}} (T b)\bigr), \qquad
a^{-1}_{\mathtt{11D}} = T\bigl((T a)^{-1}_{\mathtt{11B}}\bigr).
```

The static ISA auditor (`scripts/audit_isa.py`) verifies every compiled object file to ensure `VGF2P8MULB` and `VGF2P8AFFINEINVQB` never appear without `VGF2P8AFFINEQB` conjugation.

### 1.3.3 Baseline `ARMv8.0-A` NEON 2-Step `0x1D` Polynomial Reduction
On AArch64, baseline `ARMv8.0-A` AdvSIMD provides 8-bit polynomial carryless widening `vmull_p8` / `vmull_high_p8` and 8-bit truncation `vmulq_p8` (without requiring optional `FEAT_PMULL` 64-bit Crypto or `FEAT_SHA3` `eor3`). For any $`a, b \in \mathbb{F}_{2^8}`$:
1. $`P = a \otimes_{\mathbb{F}_2[z]} b = L_1 \oplus z^8 H_1`$, where $`\deg(L_1) \le 7`$ and $`\deg(H_1) \le 6`$.
2. Since $`z^8 \equiv q(z) = z^4 + z^3 + z^2 + 1`$ (`0x1D`) has **degree $`4`$**, the product $`R_1 = H_1 \otimes_{\mathbb{F}_2[z]} q = L_2 \oplus z^8 H_2`$ satisfies $`\deg(R_1) \le 6 + 4 = 10`$, so **$`\deg(H_2) \le 2`$**.
3. Because $`\deg(H_2 \otimes_{\mathbb{F}_2[z]} q) \le 2 + 4 = 6 \lt 8`$, the final reduction $`R_2 = H_2 \otimes_{\mathbb{F}_2[z]} q`$ fits inside a single 8-bit `vmulq_p8` with **zero high-byte overflow**:

```math
a \otimes_{\mathtt{11D}} b = L_1 \oplus L_2 \oplus \bigl(H_2 \otimes_{\mathbb{F}_2[z]} \mathtt{0x1D}\bigr).
```

---

## 1.4 Regime `R0-Cauchy` ($`2 \le K \lt 288`$): Systematic Exact-MDS Code

### 1.4.1 Horizon-Adaptive Field Selection
For $`2 \le K \lt 288`$, systematic packets $`0 \le s \lt K`$ emit source block $`X_s`$ directly (`WarmPrep` is `0-copy`). For repair packet IDs $`r \ge K`$, Wirehair V3 selects the narrowest tower tier covering all active packet IDs $`\mathrm{max\_lbl}`$:

| Tier | Active ID Range | Node Assignment ($`y_s`$ for $`0 \le s \lt K`$, $`x_r`$ for $`r \ge K`$) | Field |
| :--- | :--- | :--- | :--- |
| **Tier 1** | $`\max(\mathrm{id}) \lt 256`$ | $`y_s = s`$, $`x_r = r`$ ($`0 \le s \lt K \le r \le 255 \implies x_r \neq y_s`$) | $`\mathbb{F}_{2^8}`$ (`1 B` / lane) |
| **Tier 2** | $`256 \le \max(\mathrm{id}) \lt 65{,}536`$ | $`y_s = s`$, $`x_r = r`$ ($`x_r \neq y_s`$ in $`[0, 65535]`$) | $`\mathbb{F}_{2^{16}}`$ (`2 B` / lane) |
| **Tier 3** | $`65{,}536 \le \max(\mathrm{id}) \lt 2^{32}`$ | $`y_s = s \in [0, 287]`$, $`x_r = (r + 288) \bmod 2^{32}`$ (or disjoint mapped label $`\ge 288`$) | $`\mathbb{F}_{2^{32}}`$ (`4 B` / lane) |

*(Note: When $`r \ge 2^{32} - 288`$, wrapping is prevented by Wirehair V3's bijective disjoint label mapping in `wh3_r0_cauchy.cpp`, guaranteeing $`\{x_r\} \cap \{y_s\} = \emptyset`$ and pairwise distinctness across all $`r \in [K, 2^{32})`$. For $`S \bmod 4 \neq 0`$, `r0_split_bytes` splits $`S = S_{\mathrm{tower}} + t`$ with $`4 \mid S_{\mathrm{tower}}`$ and $`t \in \{5, 6, 7\}`$ evaluated over exact $`\mathbb{F}_{2^{40}}`$, $`\mathbb{F}_{2^{48}}`$, or $`\mathbb{F}_{2^{56}}`$ so all field widths exceed $`32`$ bits.)*

### 1.4.2 $`O(e^2)`$ Rank-1 Cauchy Inverse & Single-Pass Merged Decode
Partition the $`K`$ source indices into $`e`$ erased indices $`y_{\mathrm{miss}}[0..e-1]`$ and $`n_{\mathrm{surv}} = K - e`$ surviving systematic indices $`y_{\mathrm{surv}}[0..n_{\mathrm{surv}}-1]`$, paired with $`e`$ received repair IDs $`x_{\mathrm{rep}}[0..e-1]`$. Each repair satisfies

```math
R_i = \bigoplus_{j=0}^{e-1} (x_{\mathrm{rep}}[i] \oplus y_{\mathrm{miss}}[j])^{-1} X_{y_{\mathrm{miss}}[j]}
\;\oplus\;
\bigoplus_{s=0}^{n_{\mathrm{surv}}-1} (x_{\mathrm{rep}}[i] \oplus y_{\mathrm{surv}}[s])^{-1} X_{y_{\mathrm{surv}}[s]}.
```

By Cauchy's determinant theorem, $`\det(C_{\mathrm{miss}}) = \frac{\prod_{i \lt k}(x_{\mathrm{rep}}[i] \oplus x_{\mathrm{rep}}[k])(y_{\mathrm{miss}}[i] \oplus y_{\mathrm{miss}}[k])}{\prod_{i, k}(x_{\mathrm{rep}}[i] \oplus y_{\mathrm{miss}}[k])} \neq 0`$ for every choice of $`e`$ distinct repairs (**exact MDS, $`\varepsilon = 0`$**), and $`C_{\mathrm{miss}}^{-1}`$ factors in $`O(e^2)`$ scalar operations:

```math
(C_{\mathrm{miss}}^{-1})_{j, i} = y_f[j]\, x_f[i]\, (x_{\mathrm{rep}}[i] \oplus y_{\mathrm{miss}}[j])^{-1}.
```

Rather than subtracting surviving source blocks in one pass and multiplying by $`C_{\mathrm{miss}}^{-1}`$ in a second memory pass, Wirehair V3 forms the compact $`e \times K`$ merged operator

```math
M = \bigl[\, C_{\mathrm{miss}}^{-1} \;\big|\; C_{\mathrm{miss}}^{-1} C_{\mathrm{surv}} \,\bigr] \in \mathbb{F}_{2^w}^{e \times K}
```

(accelerated in Tier 1 by `r0_gf8_build_merged_cauchy` using discrete-log tables and GFNI) and reconstructs all $`e`$ missing blocks in **one single-read cache-strip GEMM** $`X_{\mathrm{miss}} = M \cdot [R_{\mathrm{rep}} \,;\, X_{\mathrm{surv}}]`$ (`<= 12 KiB` stack per worker across `63` threads).
