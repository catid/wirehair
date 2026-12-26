# 2. How does peeling shrink the system?

[Overview](../../math.md) · [Notation](../../math_details.md) · [Previous · Packet equations](01-fountain-model-and-precode.md) · [Next · Weighted solve](03-binary-pencil-and-krylov.md)

Start with three equations. The letters on the right are known packets. Set $`u,v`$ aside as **inactive** variables.

```math
\begin{aligned}
 x\oplus u &= a,\\
 x\oplus y\oplus v &= b,\\
 y\oplus u &= c.
\end{aligned}
```

The first row has only one active variable, so we can peel it to get $`x=a\oplus u`$. The second gives $`y=a\oplus b\oplus u\oplus v`$. Substitution into the last row cancels $`u`$ and gives $`v=a\oplus b\oplus c`$.

We used three binary equations and still have one free variable. A weighted equation can finish the job. Crucially, the choice of pivots depended only on **which variables occurred**, so every byte position can use that same order.

## How does Wirehair choose what to peel?

Stack the $`R`$ packet rows over the $`s`$ sparse checks from [Chapter 1](01-fountain-model-and-precode.md). The heavy rows wait. Each binary row starts with a count of its columns and the XOR of their indices.

Removing column 11 from the active set of a row with indices 5 and 11 changes its count to one. Its index XOR becomes $`5\oplus11\oplus11=5`$. We know the pivot without searching the row.

[`run_inactivation_peel`](../../codec/v3/wh3_pencil_solver.cpp) starts by inactivating the last $`p`$ columns, the hubs. It then repeats three choices in priority order.

| What is available? | Choice |
| --- | --- |
| A row with one active column | Record the row and its pivot. Remove that column from every incident row. Packet rows run first, oldest first. Sparse check rows run newest first. |
| A component linked by degree-two rows | Inactivate its root. This gives adjacent rows just one active column, often restarting a cascade. |
| Other rows with at least two active columns | Pick a row of minimum active degree. Keep its least connected active column as pivot and inactivate the rest of that row. |

If no row remains usable, any isolated active columns join the inactive set. **Inactive means deferred.** Their eventual values can still change every pivot that depends on them.

### How are the graph and component priorities stored?

`col_head` and `col_rows` give a contiguous list of incident rows for each column, in compressed sparse row format on the transposed graph. `rs_hot` packs each row into one 32-bit word.

| Index type | High bits for degree | Low bits for index XOR | First reserved degree |
| --- | ---: | ---: | ---: |
| `Pc16` | 16 | 16 | 65,534 |
| `Pc32` | 12 | 20 | 4,094 |

For a live incident row, `peel_kill_col` subtracts one degree unit and XORs out the column. Dead rows and entries that have lost their last active column are skipped.

The fallback orders a chosen row's active columns by **original** adjacency length with a stable insertion sort. The row itself is the first minimum in scan order.

Degree-two rows join pairs of columns in a disjoint-set union (DSU) structure. Union by size and path shortening keep root lookups cheap. After a merge, the root enters one of 64 lists. For component size $`t`$, the index is

```math
b(t)=
\begin{cases}
 t & t\lt48,\\
 \min(63,43+\lfloor\log_2 t\rfloor) & t\ge48.
\end{cases}
```

Search the highest list first, newest entries first, skipping inactive columns and former roots. Sizes through 47 have separate lists, while sizes 48 through 63 share one. The rule favors large components without comparing every size.

## What is left after the last pivot?

Let $`u`$ now denote the **number** of inactive columns. Write $`P_0=N-u`$ for the number peeled and $`q=R+s-P_0`$ for the remaining binary rows. Since $`N=K+s+h`$, we get

```math
q=u-h+(R-K).
```

The solver records a column permutation `C` and a row permutation `O`. In that order the first $`P_0`$ rows have a unit lower triangular block $`L`$. Each pivot row can mention only its own pivot, earlier pivots and inactive columns.

```math
\begin{pmatrix}
 L & F_0\\ G_P & G_U
\end{pmatrix}
\begin{pmatrix}D_P\\D_U\end{pmatrix}
=
\begin{pmatrix}Y_P\\Y_Q\end{pmatrix}.
```

The right side includes zeros for sparse checks. Forward substitution gives a particular solution $`D_P^0=L^{-1}Y_P`$ with the inactive variables set to zero, and a correction $`F=L^{-1}F_0`$. Substitute $`D_P=D_P^0\oplus F D_U`$ in the remaining rows.

```math
\begin{aligned}
 H_{\rm res} &= G_U\oplus G_P F,\\
 Y_{\rm res} &= Y_Q\oplus G_P D_P^0,\\
 H_{\rm res}D_U &= Y_{\rm res}.
\end{aligned}
```

This is the **Schur complement** of $`L`$. In the opening example $`H_{\rm res}`$ is the row $`(0,1)`$ and $`Y_{\rm res}=a\oplus b\oplus c`$. Wirehair never needs to form $`L^{-1}`$.

<details><summary>What keeps the dense part within the memory budget?</summary>

[`wh3_prf.cpp`](../../codec/v3/wh3_prf.cpp) sets `default_ucap`. The storage calculation can clamp it to $`N`$.

A solve needing more inactive variables than the cap returns `WirehairV3_NeedMore` on decode. Encoder and plan compilation translate this to `WirehairV3_BadSeed`. A budget failure alone says nothing definitive about mathematical rank.

As in [the parameter table](01-fountain-model-and-precode.md#how-does-k-set-the-graph), `up(d,x)` rounds up to a multiple of `d`. Integer divisions below round down first.

| Sources | Inactive limit |
| ---: | --- |
| 2–3 | 64 |
| 4–63 | 80 |
| 64–128 | 96 |
| 129–256 | 112 |
| 257–512 | `up(8,p+52)` |
| 513–1,024 | 144 |
| 1,025–2,048 | `up(8,p+48)` |
| 2,049–4,096 | `up(16,p+48)` |
| 4,097–4,352 | 288 |
| 4,353–16,384 | `16+up(16,272+304(K−4352)/12032)` |
| 16,385–58,368 | `up(64,320+15K/1024)` |
| 58,369–131,072 | `max(1280,up(32,384+88K/8192))` |
| 131,073–262,144 | `max(1280,up(32,640+88K/8192))` |

At 262,144 sources the limit is 3,456. A dense binary matrix with 262,144 rows and columns would take 8 GiB just for the coefficients.

</details>

## How can the solver propagate so many bits?

To get column $`j`$ of $`F`$, start with zero packet data and set only inactive variable $`j`$ to one. Replay the peels forward, XORing the values of all nonpivot neighbors into each pivot. Evaluate the leftover rows the same way to obtain column $`j`$ of $`H_{\rm res}`$.

One machine word carries 64 such experiments. [`compile_pc_system`](../../codec/v3/wh3_pencil_solver.cpp) chooses a representation using **both** dimensions. For positive $`q,u`$, the larger decides how many bits a coefficient row and a row of the identity need.

| Larger of $`u,q`$ | Symbolic row | Binary elimination |
| ---: | --- | --- |
| 1–64 | One 64-bit word | Word XOR |
| 65–128 | Two words | Two-word XOR |
| 129–192 | Three words and a zero pad word, aligned to 32 bytes | `F192` XOR |
| 193 and up | Slabs of 1, 2, 4 or 8 words | Method of Four Russians (M4RI) |

If $`q=0`$ there is no residual binary solve. Every inactive variable is free. If $`u=0`$, every leftover row is a consistency check.

<details><summary>How does a slab save space?</summary>

The larger path builds an augmented row matrix $`[H_{\rm res}\mid I_q]`$. Each row has $`W=\lceil u/64\rceil+\lceil q/64\rceil`$ words, so the identity starts on a word boundary. While the matrix stays in memory, the scratch array `F_slab` covers only a slice of the columns.

For $`u=320`$, five words suffice. A four-word sweep followed by a one-word sweep covers them all.

Each sweep starts by seeding the inactive unit bits for its slice, then visits the pivot rows in the same order. The temporary array takes $`8N`$ bytes per word of slab width and is reused across sweeps.

The width starts at the largest power of two up to eight that fits the remaining columns and the arena. `Pc32` budgets up to four words in its worst-case sizing calculation but can use eight if space permits. The solver releases this scratch before allocating the elimination table.

</details>

## What does the lookup table do?

Suppose two pivot rows $`P_1,P_2`$ have the identity in their pivot columns. A target row with both pivot bits set needs their XOR. Store the four possible corrections once.

| Target bits | Correction to XOR |
| --- | --- |
| `00` | Zero |
| `10` | $`P_1`$ |
| `11` | $`P_1\oplus P_2`$ |
| `01` | $`P_2`$ |

Each step in this Gray code changes just one bit, so each new table entry costs one row XOR. With $`b`$ pivots, $`2^b`$ entries let one lookup and XOR per tile clear all $`b`$ columns in each other row. The solver applies the same operations to the appended identity to record the row transform $`Q`$.

<details><summary>How many pivots fit in one table?</summary>

After reserving pivot flags, the allocator tries 256, 128 or 64 full rows and falls back to 16. The dimension cap is 64 through $`q=256`$, 128 through $`q=512`$ and 256 above. Call the resulting number of full rows $`T`$.

The x86 SIMD kernels tile the augmented rows into at most eight words. This gives an effective entry capacity $`E=\lfloor TW/\min(W,8)\rfloor`$. The other kernels select the pivot count using $`E=T`$.

Choose the largest eligible number of pivots. The final block or a rank shortage can use fewer pivots.

| Pivots | Minimum $`E`$ | Minimum $`q`$ for scalar, Wasm, NEON_SHA3, AVX-512 | Minimum $`q`$ for SSSE3, AVX2 | Minimum $`q`$ for NEON, NEON_PMULL |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 256 | 512 | 896 | Unavailable |
| 7 | 128 | 192 | 384 | 192 |
| 6 | 64 | 48 | 48 | 48 |
| 5 | 32 | 32 | 32 | 32 |
| 4 | 16 | 1 | 1 | 1 |

Both GFNI variants use the thresholds of their vector width. See the [scalar implementation](../../codec/v3/kernels/wh3_kernels_scalar.cpp), [NEON specializations](../../codec/v3/kernels/wh3_kernels_neon.cpp) and [x86 kernels](../../codec/v3/kernels/).

</details>

## How many variables still need a heavy check?

Let $`r`$ be the binary rank of $`H_{\rm res}`$. Reorder the inactive columns into pivots and free variables. Reduced row echelon form gives

```math
Q H_{\rm res} =
\begin{pmatrix}I_r&U_p\\0&0\end{pmatrix},
\qquad Q=\begin{pmatrix}Q_{\rm top}\\Q_{\rm bot}\end{pmatrix}.
```

So $`w=Q_{\rm top}Y_{\rm res}`$ determines $`D_{\rm piv}=w\oplus U_p D_{\rm free}`$. The remaining $`q_{\rm chk}=q-r`$ rows require $`Q_{\rm bot}Y_{\rm res}=0`$. A nonzero result means the packets disagree.

There are $`f=u-r`$ free variables. If $`f\gt h`$, even independent heavy rows cannot resolve them all. Otherwise the counts give a useful check on the bookkeeping.

```math
q_{\rm chk}+(h-f)=R-K.
```

At exactly $`K`$ packets, a full-rank system therefore has **no spare equation**. Every additional packet creates a binary check or leaves an extra heavy equation. [Chapter 4](04-unpadded-tail-and-parallel.md) explains when the decoder tests those equations.

## Why run the peels backward?

Suppose a heavy row contains $`t x`$ and the peel tells us $`x=a\oplus u`$. Substitution adds $`t a`$ to the known side and $`t`$ to the coefficient of $`u`$. The same operation works on the coefficients of all heavy rows at once.

Write $`T=\binom{A}{B}`$ for the two stacked **binary** halves of the heavy matrix. Each column's $`2h`$ bits fit in [two 64-bit masks](../../codec/v3/wh3_kernels.hpp). In reverse pivot order, XOR the pivot column's masks into each nonpivot neighbor.

```math
T[:,c]\gets T[:,c]\oplus T[:,C[k]],
\qquad c\in\operatorname{supp}(O[k])\setminus\{C[k]\}.
```

Every neighbor is inactive or an earlier pivot. Reverse order therefore accumulates every use of a pivot before substituting it. The work is proportional to the number of edges visited, with a fixed pair of masks per column.

### What matrix does the backward sweep compute?

Use the original columns $`T_P,T_U`$ in peeled and inactive order. Direct substitution would give

```math
T_P D_P\oplus T_U D_U
 = T_P D_P^0\oplus (T_U\oplus T_P F)D_U.
```

At reverse step $`k`$ the pivot value equals $`Y_{O[k]}`$ XOR the other variables in its row. Distributing its current column of tags across those other variables is exactly the update above. Its retained tag now multiplies $`Y_{O[k]}`$.

Induction to the first pivot gives $`T_P L^{-1}`$ on the peeled side and $`\widehat T_U=T_U\oplus T_P F`$ on the inactive side.

Partition $`\widehat T_U`$ into $`T_{\rm piv},T_{\rm free}`$. Substitute $`D_{\rm piv}=w\oplus U_pD_{\rm free}`$ to obtain

```math
\begin{aligned}
 \begin{pmatrix}A_f\\B_f\end{pmatrix}
 &= T_{\rm free}\oplus T_{\rm piv}U_p,\\
 \begin{pmatrix}Z_A\\Z_B\end{pmatrix}
 &= T_P D_P^0\oplus T_{\rm piv}w,\\
 (A_f\oplus\theta B_f)D_{\rm free}
 &= Z_A\oplus\theta Z_B .
\end{aligned}
```

The last line combines the two halves into $`h`$ weighted equations. Imposing each half as its own equation would double the number of checks and change the code.

### How does this become executable work?

The solver packs these linear maps into 8 × 8 binary blocks, called **panels**. For instance, the first term in the right side above comes from scattering $`D_P^0`$ into [three groups of buckets](01-fountain-model-and-precode.md#how-are-the-heavy-checks-built), then applying the bucket tags.

| Stored panels | Map | Shape in bits |
| --- | --- | --- |
| `Q_top_panels` | Residual values → $`w`$ | $`r\times q`$ |
| `Q_bot_panels` | Residual values → consistency checks | $`q_{\rm chk}\times q`$ |
| `R_panels` | Bucket sums → both halves of the heavy right side | $`2h\times 3m`$ |
| `U_p_panels` | $`w`$ → contribution from $`T_{\rm piv}`$ | $`2h\times r`$ |
| `Y_panels` | Free variables → pivot corrections $`U_pD_{\rm free}`$ | $`r\times f`$ |

For some small systems with no binary check rows, `composed_W_panels` and `composed_Z_panels` combine several maps into direct maps from packet values. The [SIMD guide](../../simd_details.md) shows how the same panel acts on many payload bits at once.

## Can we reconstruct only the missing packets?

For a small number of losses the decoder can avoid a second full replay. Let $`S_P,S_U`$ be the missing rows split between peeled and inactive columns.

The first pass already computed $`D_P^0`$. Run the reverse substitution again, seeded with the missing rows.

```math
\begin{aligned}
 [M_p\mid M_f] &= S_U\oplus S_P F,\\
 Y_{\rm miss}
 &= S_P D_P^0\oplus M_p w
    \oplus (M_f\oplus M_pU_p)D_{\rm free}.
\end{aligned}
```

The decoder can form the last parenthesis once or apply $`U_p`$ and then $`M_p`$ per strip. The formula is identical. When setup is too expensive the decoder falls back to replaying the pivot order and emitting the missing supports.

### When is the projection worth building?

[`build_post_compaction_output_proj`](../../codec/v3/wh3_pencil_solver.cpp) needs at least 256 payload bytes and four ordinary strips. It requires compact pivot storage, a flat cache of missing supports, no composed `Z` map and enough workspace. It limits the number $`d`$ of missing packets to $`2h`$ and checks that the output rows and a zero sentinel fit.

Write $`b(x)=\lceil x/8\rceil`$ and let $`L_s`$ count ordinary strips, including a partial strip. The estimated cost must satisfy

```math
c\, b(d)\bigl(b(r)+b(f)\bigr)+\lfloor P_0/L_s\rfloor\lt 4P_0.
```

The weights are 16 with GFNI, 24 with available nibble tables and 36 otherwise. The nibble tables must fit in both 64 KiB and the remaining workspace.

These are selection heuristics. Folding $`M_f\oplus M_pU_p`$ in advance requires $`d\le64`$, $`f\le64`$ and $`d\lt2L_s`$.

### Further reading

- V. L. Arlazarov, E. A. Dinic, M. A. Kronrod and I. A. Faradžev, *On Economical Construction of the Transitive Closure of a Directed Graph*, Soviet Mathematics Doklady (1970), introduces the lookup method.
- M. Albrecht, G. Bard and W. Hart, *Algorithm 898: Efficient Multiplication of Dense Matrices over GF(2)*, ACM Transactions on Mathematical Software (2010), develops its use in binary matrix arithmetic.

[Next · How do the weighted equations close the system?](03-binary-pencil-and-krylov.md)
