# Chapter 2: Inactivation Peeling, Slabbed M4RI & `8x8` Bit-Panels

> **Navigation:** [Quick Overview](../../math.md) | [Chapter Index](../../math_details.md) | [Prev: Ch. 1](01-fountain-model-and-precode.md) | [Next: Ch. 3](03-binary-pencil-and-krylov.md)

---

## 2.1 Flat-CSR + DSU Inactivation Peeling

Let $`M_{\mathrm{bin}} \in \mathbb{F}_2^{M_{\mathrm{rows}} \times N}`$ stack the $`M_{\mathrm{rx}}`$ received packet rows above the $`S_{\mathrm{LDPC}}`$ binary precode rows ($`M_{\mathrm{rows}} = M_{\mathrm{rx}} + S_{\mathrm{LDPC}}`$). Rather than running dense $`O(N^3)`$ Gaussian elimination on an $`N \times N`$ matrix, Wirehair V3 executes **inactivation decoding** ([Shokrollahi, 2006](01-fountain-model-and-precode.md#ref-shokrollahi2006); [RFC 6330](01-fountain-model-and-precode.md#ref-rfc6330)) purely over $`\mathbb{F}_2`$, reducing the active sparse graph to a small inactive core $`u \ll N`$ in near-linear time on sparse production graphs:

1. **Initialization:** Mark all $`p`$ hub columns $`[a, N)`$ permanently inactive. Build a flat compressed-sparse-row (CSR) column-to-row adjacency list (`col_head`, `col_rows`), and pack each row's active degree and XOR-sum of active column indices into a single 32-bit word (`rs_hot`):
   - In `Pc16` ($`N \le 65{,}533 \lt 2^{16}`$): upper 16 bits store `deg`, lower 16 bits store `xor_sum` of active columns.
   - In `Pc32` ($`N \le 288{,}816 \lt 2^{20}`$): upper 12 bits store `deg` (enforcing a 12-bit cap that rejects rows with degree $`\ge 4{,}094`$), lower 20 bits store `xor_sum`.
   Removing an active column $`v`$ from row $`r`$ updates `rs_hot[r]` via one subtraction-and-XOR (`rs_hot[r] = (rs_hot[r] - OneDeg) ^ v`), directly exposing the sole remaining column index in the low bits whenever `deg` reaches $`1`$, with zero auxiliary row-touch arrays.
2. **Degree-1 peeling cascade:** Any row with active degree $`1`$ has unique active column $`v = \mathrm{rs\_hot}[r] \mathbin{\&} \mathrm{XorMask}`$. Row $`r`$ becomes pivot row $`O[k]`$ for column $`C[k] = v`$ ($`k = 0, \dots, P_0 - 1`$), retiring $`v`$ from all incident rows. Packet degree-1 rows are popped **FIFO** strictly ahead of precode degree-1 rows (popped **LIFO**) to curb downstream fill-in.
3. **DSU `64`-head exact-small bucket & fallback inactivation:** When both degree-1 queues empty while active columns remain, active degree-2 rows are tracked as edges of a disjoint-set-union (DSU) forest grouped into `64` component-size buckets — **exact size** $`b = s`$ for $`1 \le s \le 47`$, and logarithmic $`b = \min(63,\; 42 + \lfloor \log_2 s \rfloor + 1)`$ for $`s \ge 48`$:
   - If a nonempty degree-2 component bucket exists, the solver picks the most recent valid root from the highest nonempty bucket and inactivates one column from that component, breaking ties strictly in favor of larger degree-2 trees ($`s \le 47`$) and shrinking the inactive core $`u`$ without altering single-RHS peeling tapes.
   - If no active degree-2 row remains, the solver falls back to a minimum-active-degree row (stable-sorted by original CSR degree), selects its lowest-degree column as the pivot, and **inactivates all remaining active columns of that row simultaneously**.

When peeling terminates, $`P_0 = N - u`$ active columns have been ordered into $`C[0..P_0 - 1]`$ with pivot rows $`O[0..P_0 - 1]`$, leaving $`u \ge p`$ inactive columns $`U = C[P_0..N - 1]`$ and $`q = M_{\mathrm{rows}} - P_0`$ residual rows $`O[P_0..M_{\mathrm{rows}} - 1]`$. Under this permutation, the binary system takes partitioned block form with a unit lower-triangular leading block $`L_{PP}`$:

```math
\begin{pmatrix} L_{PP} & F_{PU} \\ G_{QP} & G_{QU} \end{pmatrix} \begin{pmatrix} D_P \\ D_U \end{pmatrix} = \begin{pmatrix} Y_P \\ Y_Q \end{pmatrix},
```

where $`L_{PP} \in \mathbb{F}_2^{P_0 \times P_0}`$ is **unit lower triangular** with at most 5 or 6 nonzeros per packet row (and sparse LDPC rows elsewhere). To keep dense compilation strictly within the caller-owned arena, the solver enforces an inactive-core cap $`u \le u_{\mathrm{cap}}`$ (returning `NeedMore` on decode or `BadSeed` on encode if exceeded); in `Pc32` ($`K \ge 58{,}369`$), $`u_{\mathrm{cap}} = \max(1{,}280,\; A_{32}(u_{\mathrm{base}} + \lfloor 88 K / 8{,}192 \rfloor))`$ with $`u_{\mathrm{base}} = 384`$ for $`K \le 131{,}072`$ and $`u_{\mathrm{base}} = 640`$ for $`K \gt 131{,}072`$ (tracking the $`p = 256 \to 320`$ hub step to eliminate large-$`K`$ cap cliffs).

---

## 2.2 Sequential Power-of-2 Slabbed Symbolic Propagation ($`F`$ and $`H_{\mathrm{res}}`$)

Eliminating $`D_P`$ from the lower block yields the $`q \times u`$ dense binary residual system:

```math
H_{\mathrm{res}} D_U = Y_{\mathrm{res}}, \qquad H_{\mathrm{res}} := G_{QU} \oplus G_{QP} L_{PP}^{-1} F_{PU} \in \mathbb{F}_2^{q \times u}, \qquad Y_{\mathrm{res}} := Y_Q \oplus G_{QP} L_{PP}^{-1} Y_P.
```

Materializing all $`u_{\mathrm{words}} = \lceil u / 64 \rceil`$ 64-bit bit-words of $`F := L_{PP}^{-1} F_{PU} \in \mathbb{F}_2^{P_0 \times u}`$ at once would require $`8 N u_{\mathrm{words}}`$ bytes — blowing past L3 cache and live decoder RAM targets at large $`K`$ ($`K = 262{,}144`$, $`u \approx 2{,}500`$). Because columns of $`F`$ propagate independently across the fixed DAG $`L_{PP}`$, Wirehair V3 sweeps $`u_{\mathrm{words}}`$ **sequentially** in horizontal **power-of-2 slabs** of width $`s_w \in \{8, 4, 2, 1\}`$ 64-bit words, reusing one single `F_slab` buffer in place:

- The slab width budget starts at $`s_w = 8`$ words ($`64 N`$ bytes) when arena slack permits (budgeted at $`\max s_w = 4`$ words = $`32 N`$ bytes on `Pc32`), stepping down power-of-2 ($`8 \to 4 \to 2 \to 1`$) across remaining trailing words (for example, $`u = 320`$, i.e. `5` words, executes as a `4`-word slab followed by a `1`-word slab).
- For each slab $`[w_0, w_0 + s_w)`$, `F_slab[C[P_0 + j]]` is seeded with the unit bit for each inactive column $`j`$ inside the slab (zero elsewhere), swept forward $`k = 0, \dots, P_0 - 1`$:

```math
F_{\mathrm{slab}}[C[k]] = \bigoplus_{c \in \mathrm{row}(O[k]) \setminus \{C[k]\}} F_{\mathrm{slab}}[c],
```

  and accumulated into the word-aligned augmented matrix $`H_{\mathrm{aug}} = [H_{\mathrm{res}} \mid I_q]`$ of row width $`\lceil u / 64 \rceil + \lceil q / 64 \rceil`$ 64-bit words (identity block aligned on a 64-bit word boundary). Sequential reuse guarantees `F_slab` memory never multiplies with thread count.

---

## 2.3 Small-$`u`$ SWAR & 8-Pivot Method of Four Russians (M4RI) Binary RREF

For positive $`u,q`$, the compiler selects the smallest representation that holds both the residual coefficients and the identity rows. The first three paths propagate $`F`$ and reduce $`[H_{\mathrm{res}}\mid I_q]`$ with wordwise XORs (SWAR), without a lookup table.

| $`\max(u,q)`$ | Representation | Storage per row of $`F`$ |
| --- | --- | --- |
| 1–64 | `F64`, one `uint64_t` | 8 B |
| 65–128 | `F128`, two words | 16 B |
| 129–192 | `F192`, three words and a zero pad word | 32 B, aligned to 32 B |
| 193 and above | Slabbed propagation (Section 2.2) and M4RI | $`8s_w`$ B per slab |

**M4RI table budget.** Let $`W=\lceil u/64\rceil+\lceil q/64\rceil`$. The compiler reserves space for the pivot flags and chooses the largest table of $`T`$ full rows that fits. It tries 256, 128 and 64 entries, with 16 as the minimum. The dimension cap is 64 for $`q \le 256`$, 128 for $`257 \le q \le 512`$, and 256 above that. Scalar and NEON use $`E=T`$. The x86 SIMD kernels tile the augmented rows into at most eight words, allowing $`E=\lfloor TW/\min(W,8)\rfloor`$ entries in the same space.

**Pivot width.** Choose the largest $`k`$ with $`E\ge 2^k`$ and the indicated minimum $`q`$. Both GFNI variants follow their vector width. All three NEON variants share the scalar thresholds.

| Maximum $`k`$ | Entries required | Minimum $`q`$ for Scalar, NEON, AVX-512 | Minimum $`q`$ for SSSE3, AVX2 |
| ---: | ---: | ---: | ---: |
| 8 | 256 | 512 | 896 |
| 7 | 128 | 192 | 384 |
| 6 | 64 | 48 | 48 |
| 5 | 32 | 32 | 32 |
| 4 | 16 | 1 | 1 |

The kernel can also accept 8, 4 or 2 entries for widths 3, 2 or 1. The production allocator supplies at least 16. A block can end early when fewer independent pivots remain. For $`b\le k`$ pivots, reduce their subblock to the identity, form all $`2^b`$ combinations in Gray-code order, then eliminate those columns from each remaining row with one lookup and one XOR per tile ([Arlazarov et al.](#ref-m4ri1970), [Bard](#ref-bard2006), [Albrecht et al.](#ref-m4ri)).

The reduced matrix $`Q [H_{\mathrm{res}} \mid I_q]`$ partitions the $`u`$ inactive columns into $`r = \mathrm{rank}_{\mathbb{F}_2}(H_{\mathrm{res}})`$ **pivot columns** $`D_{\mathrm{piv}}`$ and $`f = u - r`$ **free columns** $`D_{\mathrm{free}}`$, and partitions $`Q`$ into $`Q_{\mathrm{top}} \in \mathbb{F}_2^{r \times q}`$ and $`Q_{\mathrm{bot}} \in \mathbb{F}_2^{q_{\mathrm{chk}} \times q}`$ ($`q_{\mathrm{chk}} = q - r`$):

```math
D_{\mathrm{piv}} = U_p D_{\mathrm{free}} \oplus Q_{\mathrm{top}} Y_{\mathrm{res}}, \qquad Q_{\mathrm{bot}} Y_{\mathrm{res}} = 0.
```

- **Rank guard:** The heavy pencil provides at most $`h`$ equations, so if $`f \gt h`$ the system lacks rank and the decoder returns `WirehairV3_NeedMore` without mutating staged packet slots.
- **Overdetermined binary syndrome:** When $`q_{\mathrm{chk}} \gt 0`$, prevalidation checks $`Q_{\mathrm{bot}} Y_{\mathrm{res}} = 0`$ across all strips before mutating outputs, catching binary-inconsistent inputs (consistent corruptions or the all-systematic shortcut are outside binary-syndrome scope and require application-level authentication/CRC).

---

## 2.4 Reverse $`2h`$-Bit Heavy-Tag Propagation (Transposition Principle)

Substituting $`D_P = L_{PP}^{-1}(Y_P \oplus F_{PU} D_U)`$ into the $`h`$ heavy pencil rows $`(A_{\mathrm{heavy}} \oplus \theta B_{\mathrm{heavy}}) D = 0`$ from the right would touch every entry of $`F`$ ($`O(h N u)`$). Evaluating from the **left** by reversing the peeling DAG costs strictly $`O(N)`$ scalar bit operations.

**Proposition 2.1 (Reverse $`2h`$-Bit Heavy-Tag Propagation).** *Initialize an array of $`N`$ tag pairs $`T[0..N-1] \in (\mathbb{F}_2^h \times \mathbb{F}_2^h)^N`$ to each column's 3-bucket heavy tag $`T[j] = (A_{\mathrm{heavy}}[:, j],\; B_{\mathrm{heavy}}[:, j])`$. Sweep the peeling order **in reverse** from $`k = P_0 - 1`$ down to $`0`$: for every nonpivot neighbor $`c \in \mathrm{row}(O[k]) \setminus \{C[k]\}`$, update*

```math
T[c] \leftarrow T[c] \oplus T[C[k]].
```

*Then upon termination:*
1. *For every inactive column $`j \in \{0, \dots, u - 1\}`$, $`T[C[P_0 + j]]`$ equals column $`j`$ of the eliminated heavy pencil $`\big(A_{\mathrm{heavy}}[:, U] \oplus A_{\mathrm{heavy}}[:, P] L_{PP}^{-1} F_{PU},\; B_{\mathrm{heavy}}[:, U] \oplus B_{\mathrm{heavy}}[:, P] L_{PP}^{-1} F_{PU}\big)`$.*
2. *For every peeled column $`k \in \{0, \dots, P_0 - 1\}`$, $`T[C[k]]`$ equals column $`k`$ of $`(A_{\mathrm{heavy}}[:, P] L_{PP}^{-1},\; B_{\mathrm{heavy}}[:, P] L_{PP}^{-1})`$, giving the exact RHS contribution of peeled row $`O[k]`$.*

*Proof.* At step $`k`$, $`D_{C[k]} = Y_{O[k]} \oplus \bigoplus_{c \neq C[k]} D_c`$, where every neighbor $`c`$ is either an earlier peeled column ($`k' \lt k`$) or an inactive column in $`U`$. Substituting into $`\bigoplus_j T[j] D_j`$ adds $`T[C[k]]`$ to $`T[c]`$ for each neighbor $`c \neq C[k]`$ and replaces $`T[C[k]] D_{C[k]}`$ by $`T[C[k]] Y_{O[k]}`$. Backward induction from $`P_0 - 1`$ to $`0`$ eliminates all $`D_P`$ identically. For $`h = 48`$, each tag pair spans two 64-bit words, costing **2 scalar 64-bit XORs per nonpivot neighbor** ($`\approx 2 \cdot \mathrm{nnz}(L_{PP} \mid F_{PU})`$). $`\blacksquare`$

---

## 2.5 Factored `8x8` Bit-Panel Execution

Rather than materializing a dense $`2h \times q`$ matrix over $`Y_{\mathrm{res}}`$, production keeps all binary strip projections in **factored form**:

- `Q_bot` ($`q_{\mathrm{chk}} \times q`$) — binary consistency check rows;
- `Q_top` ($`r \times q`$) — maps $`Y_{\mathrm{res}}`$ to intermediate pivot RHS $`w = Q_{\mathrm{top}} Y_{\mathrm{res}}`$;
- `R_panels` ($`2h \times 3m`$) and `U_p_panels` ($`2h \times r`$, denoted $`T_{\mathrm{piv}}`$) — assemble the heavy RHS vector $`Z = R_{\mathrm{mat}} W \oplus T_{\mathrm{piv}} w`$ from the $`3m`$ accumulated bucket sums $`W`$ and $`w`$, feeding the reduced $`h \times f`$ binary pencil $`(A_f \oplus \theta B_f) D_{\mathrm{free}} = \mathrm{rhs}_h`$;
- `Y_panels` ($`r \times f`$, denoted $`U_p`$) — expands the solved free variables back to pivot symbols via $`D_{\mathrm{piv}} = w \oplus U_p D_{\mathrm{free}}`$.

Each binary projection matrix is tiled into **`8x8` bit-blocks** applied to 8-row groups of a 64-byte strip (`512` bytes per 8-row group):

1. **8x64 bit-transpose:** Every group of 8 rows is bit-transposed within each byte column so byte $`b`$ packs vertical bits $`(v_{0, b}, \dots, v_{7, b})`$.
2. **GFNI `8x8` affine multiply:** Each `8x8` binary submatrix packs into one `uint64_t`. Multiplying a transposed `8 x 64 B` (`512 B`) input block by an `8x8` submatrix executes **8 `VGF2P8AFFINEQB` instructions** on `AVX-512+GFNI` (64 B/insn) or **16 instructions** on `AVX2+GFNI` (32 B/insn).
3. **Opportunistic 4-bit nibble-LUT fallback (non-GFNI SIMD):** On `AVX-512`, `AVX2`, `SSSE3`, `NEON_SHA3`, `NEON_PMULL`, and baseline `ARMv8.0-A` `NEON`, when strip count, arena slack, and a `64 KiB` cache cap permit, `8x8` blocks precompile into pairs of 16-byte nibble lookup tables (`lo_lut[16]`, `hi_lut[16]`, `32 B` per block), executing via `VPSHUFB` / `VQTBL1Q_U8` shuffles + XOR with zero byte-field arithmetic.

---

## 2.6 Post-Compaction Adaptive Last-Pass Output Projection

During decoding at low-to-moderate erasure counts ($`m_{\mathrm{miss}} \le 8 h_{2,\mathrm{blk}} \le 96`$, $`S \ge 256`$ B), materializing all $`N`$ intermediate symbols via the $`P_0`$-step Pass-2 sparse pivot replay is wasteful when only $`m_{\mathrm{miss}} \ll K`$ systematic blocks are missing. After Step 9 compacts solver slots into $`[0..P_0 - 1 \mid P_0..P_0 + r - 1 \mid P_0 + r..P_0 + r + f - 1]`$, Pass 1 ($`D_U = 0`$) already materializes homogeneous peeled symbols $`D_P^0 = L_{PP}^{-1} Y_P`$ while leaving $`D^0[\ge P_0] \equiv 0`$ (preserving in-place $`w`$ aliasing at `d_stripe + 64 * P_0` with `+0 B` arena growth).

By the Transposition Principle (Proposition 2.1), seeding an $`m_{\mathrm{miss}}`$-bit reverse adjoint $`A[0..N-1]`$ with the compacted supports of the $`m_{\mathrm{miss}}`$ missing systematic rows and sweeping $`k = P_0 - 1`$ down to $`0`$ yields exact inactive projection panels $`[M_p \mid M_f] \in \mathbb{F}_2^{m_{\mathrm{miss}} \times (r + f)}`$ at $`A[P_0 .. P_0 + r + f - 1]`$:

```math
Y_{\mathrm{miss}} = S_{\mathrm{peeled}} D_P^0 \oplus M_p (w \oplus U_p D_{\mathrm{free}}) \oplus M_f D_{\mathrm{free}}.
```

When $`m_{\mathrm{miss}} \le 64`$, $`f \le 64`$, and $`m_{\mathrm{miss}} \lt 2 L_{\mathrm{strips}}`$, a 1-word compile-time fold $`M_{\mathrm{fold}} = M_f \oplus M_p U_p`$ skips per-strip `Y_panels` back-substitution altogether ($`Y_{\mathrm{miss}} = S_{\mathrm{peeled}} D_P^0 \oplus M_p w \oplus M_{\mathrm{fold}} D_{\mathrm{free}}`$). When projected `8x8` panel cost plus amortized reverse-adjoint setup is below Pass-2 replay cost, `solve_strip_64` (and `S-TAIL`) evaluates $`P_{\mathrm{inact}}`$ directly inside `ab_buf` and stores $`P_{\mathrm{inact}}[0..m_{\mathrm{miss}}-1]`$ at `d_stripe[P_0 .. P_0 + m_miss - 1]` (with a zero sentinel at `P_0 + m_miss`), folding $`S_{\mathrm{peeled}} D_P^0 \oplus P_{\mathrm{inact}}`$ into the existing sparse emitter.

---

## Primary References for Chapter 2

- <a id="ref-m4ri1970"></a>V. L. Arlazarov, E. A. Dinic, M. A. Kronrod, and I. A. Faradžev, "On Economical Construction of the Transitive Closure of a Directed Graph," *Soviet Mathematics Doklady*, 11(5):1209–1210, 1970.
- <a id="ref-bard2006"></a>G. V. Bard, "Accelerating Cryptanalysis with the Method of Four Russians," *IACR Cryptology ePrint Archive*, Report 2006/251, 2006.
- <a id="ref-m4ri"></a>M. Albrecht, G. Bard, and W. Hart, "Algorithm 898: Efficient Multiplication of Dense Matrices over GF(2)," *ACM Transactions on Mathematical Software*, 37(1):9:1–9:14, 2010.
