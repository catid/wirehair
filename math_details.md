# Mathematical Foundations of Wirehair V3 — Chapter Index & Notation Hub

This guide indexes the complete first-principles mathematical reference for **Wirehair V3**: a pure-binary inactivation fountain code with a compact $`32/48`$-row $`\mathbb{F}_{2^{64}}`$ Krylov matrix-pencil finish covering $`2 \le K \le 262{,}144`$ source packets and arbitrary unpadded packet lengths $`7 \le S \le 67{,}108{,}864`$ bytes.

> **Quick 5-minute overview.** Start with **[math.md](math.md)** for a concise narrative summary without full derivations.

**Machine-checked Lean 4 formalization.** Core algebraic theorems across Chapters 3–4 — **18 proved theorems**, **17 public definitions**, and **18 constructive non-vacuity witnesses** with zero solution `sorry`s and zero `native_decide` (Lean + Mathlib `v4.35.0-rc2`, multi-kernel verified via Lean's default kernel, `leanchecker`, `nanoda`, and `con-ron` under standard axioms `propext`, `Quot.sound`, `Classical.choice`) — live in **[proofs/wirehair_v3_bounds/](proofs/wirehair_v3_bounds/README.md)** ([manifest](proofs/wirehair_v3_bounds/formalization.yaml)). *Scope boundary:* the formalization proves binary matrix-pencil rank-deficit separation ($`m = 64`$ vs $`m = 8`$), one-step involutive singular-$`B'`$ deflation, minimal cyclic Krylov companion representations, determinant/shift-count identities for supplied companion chains and $`\mathrm{GL}_{m_c}(\mathbb{F}_2)`$-similar cores, algebraic 1-scalar-product Horner/shift solvers and reverse back-substitution, Rabin-certified irreducibility of all eight production extension moduli (`56..112` bits), algebraic invariants supporting unpadded `S-TAIL` schedule reuse, and two-stage Schur-complement elimination with peeled heavy-row RHS (full polynomial column rank guarantees at most one solution — hence unique recovery for every consistent RHS — and when the reduced pencil is also square, every RHS admits exactly one solution); it does not certify procedural sifting-compiler construction/termination, C++ SIMD kernels, or empirical SipHash-2-4 graph-expansion failure rates.

---

## Chapter Guide (`docs/math/`)

Each chapter is kept compact (`< 22 KiB`) for fast GitHub MathJax rendering and self-contained theorem proofs:

| # | Chapter | Scope & Main Theorems | Read Time |
| :---: | :--- | :--- | :---: |
| **1** | [**Ch. 1: Fountain Model, SipHash Support & Precode**](docs/math/01-fountain-model-and-precode.md) | 3-layer linear system, Bijective 128-bit $`(\mathrm{profile\_id}, \mathrm{seed} \oplus c(K), K)`$ packing + `"WHV3K002"` SipHash-2-4 key schedule, bounded Lemire+Floyd exact-weight 3-class support sampler, 1/2-word Lehmer LDPC precode, 3-path Generalized Feistel heavy scatter, verified 11-band $`K = 2\text{..}262{,}144`$ schedule ($`h = 48`$ across $`K \ge 2{,}049`$), systematic–repair collisions, scatter rank and the four-term exact-$`K`$ estimate. | ~7 min |
| **2** | [**Ch. 2: Peeling, Slabbed M4RI & `8x8` Bit-Panels**](docs/math/02-peeling-m4ri-and-panels.md) | Flat-CSR + `64`-head exact-small DSU inactivation peeling, sequential power-of-2 slabbed $`F/H`$ propagation, `F64`, `F128` and aligned `F192` SWAR tiers, M4RI table budgets, reverse $`2h`$-bit heavy-tag propagation, factored `8x8` GFNI / 4-bit nibble-LUT bit-panels & post-compaction adaptive last-pass output projection. | ~7 min |
| **3** | [**Ch. 3: Binary Matrix Pencil & Krylov Companion Chains**](docs/math/03-binary-pencil-and-krylov.md) | Recursive singular-$`B'`$ elimination over $`\mathbb{F}_2`$, cyclic Krylov companion decomposition of $`T = L_{\mathrm{inv}} A_{\mathrm{core}}`$, Horner/shift block inversion over $`\mathbb{F}_{2^{64}}`$ (`0x1B`), extended binary polynomial GCD + Montgomery batch inversion, square-pencil bijection & exact chain statistics. | ~7 min |
| **4** | [**Ch. 4: Unpadded `S-TAIL` Fields, Transactions & Parallelism**](docs/math/04-unpadded-tail-and-parallel.md) | Pure-Binary `S-TAIL` Krylov Theorem across all 7 Rabin-verified irreducible $`\mathbb{F}_{2^\delta}`$ fields ($`\delta \in \{56, 72\text{..}112\}`$), exact final-block wire contract, 3-phase transactional prevalidation, strip-major $`D_{\mathrm{table}}`$, `WirehairV3EncoderPlan` & Direct-Form $`W`$, $`O(1)`$ 5-cursor arena planning, strip scheduling, batch tiling and nine ISA backends. | ~6 min |

---

## Notation and Conventions

| Symbol | Meaning |
| :--- | :--- |
| $`\mathbb{F}_2`$ | Binary field $`\{0, 1\}`$ with addition $`\oplus`$ (XOR) and multiplication $`\cdot`$ (AND). |
| $`\mathbb{F}_{2^{64}}`$ | Main lane field $`\mathbb{F}_2[\theta]/(\theta^{64} + \theta^4 + \theta^3 + \theta + 1)`$ (low mask `0x1B`, generator $`\theta = X`$, LSB-first wire order: byte 0 holds $`X^0\text{..}X^7`$). |
| $`\mathbb{F}_{2^\delta}`$ | Unpadded tail-lane extension field $`\mathbb{F}_2[\theta_\delta]/(g_\delta(\theta_\delta))`$ for degree $`\delta = 8 t \in \{56, 72, 80, 88, 96, 104, 112\}`$. |
| $`K, S, B_{\mathrm{msg}}`$ | Source packet count ($`2 \le K \le 262{,}144`$), nominal block length ($`7 \le S \le 67{,}108{,}864`$ B), and message length $`B_{\mathrm{msg}}`$ B. |
| $`S_{\mathrm{final}}`$ | Exact wire length of final systematic packet $`K - 1`$ ($`1 \le S_{\mathrm{final}} \le S`$, zero-extended internally to $`S`$ B). |
| $`S_{\mathrm{LDPC}}, h`$ | Sparse binary LDPC check row count and heavy matrix-pencil row count ($`h \in \{32, 48\}`$). |
| $`N, a, p`$ | Intermediate column count $`N = K + S_{\mathrm{LDPC}} + h`$, active columns $`a = N - p`$, permanent hub columns $`p \in [20, 320]`$. |
| $`D`$ | Intermediate symbol vector $`(D_0, \dots, D_{N-1})^\top`$ solved by encoder and decoder. |
| $`m`$ | Per-axis bucket count ($`m \in [21, 87]`$, satisfying $`N \lt m^3`$) in the 3-bucket heavy tag scatter ($`3m \le 261`$ total buckets). |
| $`U, u, r, f`$ | Inactive column set of size $`u \ge p`$, binary M4RI residual rank $`r \le u`$, and free column count $`f = u - r`$ (rank guard requires $`f \le h`$). |
| $`A_f, B_f`$ | Reduced $`h \times f`$ binary matrices over $`\mathbb{F}_2`$ forming the pencil $`(A_f \oplus \theta B_f) D_{\mathrm{free}} = \mathrm{rhs}_h`$. |
| $`T, L_i, p_i(X)`$ | Core binary transition matrix $`T = L_{\mathrm{inv}} A_{\mathrm{core}} \in \mathbb{F}_2^{m_c \times m_c}`$ (via binary left inverse $`L_{\mathrm{inv}} B_{\mathrm{core}} = I_{m_c}`$), Krylov chain lengths $`L_i`$, and monic companion polynomials $`p_i(X) \in \mathbb{F}_2[X]`$ of degree $`L_i \le h \le 48`$. |
| Conventions | Vectors over $`\mathbb{F}_{2^{64}}`$ act identically across all 8 parallel 64-bit lanes in a 64-byte strip. Bitwise AND is written $`\mathbin{\&}`$; XOR is written $`\oplus`$. |
