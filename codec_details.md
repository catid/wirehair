# How Wirehair recovers missing packets

[Architecture](#architecture-and-core-innovations) · [Worked example](#1-recover-two-packets-by-hand) · [Real packets](#what-does-wirehair-send-for-these-four-words) · [Encoding](#2-where-do-repairs-come-from) · [Decoding](#3-how-does-the-receiver-solve-the-graph) · [Recovery limits](#4-when-are-k-packets-enough) · [Memory](#5-where-do-the-packets-live) · [Sizes](#6-what-changes-with-block-size)

## Architecture and core innovations

Wirehair V3 is a systematic `O(N)` rateless block-fountain erasure codec for `K ∈ [2, 262,144]` source blocks of nominal size `S` bytes, achieving near-MDS recovery (`≈ 0.02` expected excess packets beyond `K`, and **exact zero-overhead `1`- and `2`-loss prefix recovery across all supported `K`** under seed `0`) without `GF(2⁸)` Gaussian-elimination bottlenecks or zero-padded wire tails. Both encoder and decoder solve the same structured `N × N` (`N = K + s + h`) precode-plus-fountain linear system over `GF(2⁶⁴) = F₂[X] / (X⁶⁴ + X⁴ + X³ + X + 1)` (`0x1B`) for intermediate symbols `D[0 … N−1]` ([wh3_pencil_solver.cpp](codec/v3/wh3_pencil_solver.cpp), [wh3_prf.cpp](codec/v3/wh3_prf.cpp)):

```text
[      G      ]         [ Y ]     R ≥ K received/systematic sparse rows (degree 6 for K ≤ 1,024; degree 5 for K > 1,024)
[      H      ] × D  =  [ 0 ]     s sparse GF(2) LDPC precode rows
[  A ⊕ θ · B  ]         [ 0 ]     h ∈ {32, 48} dense binary-pencil heavy rows factored as (R_A ⊕ θ·R_B)(J·D), θ = X (0x02)
```

| Solver Stage | Mathematical & Data-Structure Mechanism | Complexity (`N = K + s + h`, `f ≤ h ≤ 48` free vars, `W_64 = ⌈S/8⌉` words) | Source Anchor |
| --- | --- | --- | --- |
| **1. Deterministic row & CRT-bucket heavy generation** | Packet ID `id ∈ [0, 2³²−1]` seeds a constant-degree sparse support in `G` (`id < K` systematic). Each intermediate column `j` hashes into `1` XOR bucket in each of `3` CRT banks (`≤ 87 × 3 = 261` buckets `J·D`), mixed into `h` `{0, 1, θ, 1⊕θ}` rows via two `h`-bit masks per bucket | `O(N)` bucket accumulation (`3` XORs/block instead of `O(h · N)` dense scans); `980 B` per-`K` tuned seed table guarantees `0`-overhead small-loss prefixes | [wh3_prf.cpp](codec/v3/wh3_prf.cpp), [wh3k002_seed_table.hpp](codec/v3/wh3k002_seed_table.hpp) |
| **2. Hub deferral, DSU inactivation & peeling** | Pre-defers high-degree **hub** columns, tracks degree-`2` chains in a disjoint-set union (DSU) forest so each stall inactivation cracks a maximal cycle/chain component, and triangularizes `N − u` pivots via `64`-head degree buckets | `O(N)` graph triangulation; isolates `N − u` sparse XOR substitutions and leaves `q = u − h + (R − K)` compact binary rows on `u` deferred columns | [wh3_pencil_solver.cpp](codec/v3/wh3_pencil_solver.cpp) |
| **3. M4RI binary elimination & `8 × 8` panel compilation** | Reduces the `q × u` `GF(2)` Schur block (`r` binary pivots, leaving `f = u − r ≤ h` free variables) and compiles dense binary transformations into bit-transposed `8 × 8` linear byte maps (`GFNI` `uint64_t` affine words or split-nibble shuffle tables) | `O(u² / log u)` bit-matrix ops independent of `S`; `64×` fewer payload memory ops than row-by-row XOR replay | [wh3_pencil_solver.cpp](codec/v3/wh3_pencil_solver.cpp) |
| **4. Binary-pencil deflation & Krylov companion solve** | Substitutes binary pivots into `A ⊕ θ·B` to obtain an `(h) × f` binary matrix pencil `P(θ) = A_f ⊕ θ·B_f`. Deflates any nullspace vector `B_f v = 0` via pure `GF(2)` pivots until `B_f` has a binary left inverse, reducing the square system to `T ⊕ θ·I`, decomposed into cyclic **Krylov companion chains** | **`1` general `GF(2⁶⁴)` multiply** (by the precomputed scalar inverse `p_i(θ)⁻¹`) + `O(f)` shifts/`0x1B` XORs **per chain per `8 B` payload word** (`f ≤ 48`) | [wh3_pencil_solver.cpp](codec/v3/wh3_pencil_solver.cpp) |
| **5. Unpadded high-degree tail field & zero-copy staging** | When `S mod 8 ≠ 0`, partitions each block into `8 B` `GF(2⁶⁴)` words plus **at most one** unpadded tail word of `7 B` (`GF(2⁵⁶)`) or `9..14 B` (`GF(2⁷²)..GF(2¹¹²)`). All `8` irreducible moduli have degree `d ≥ 56 > 48 ≥ deg det P(X)` | **Identical binary schedule & rank** across body and tail words (`det P(X) ≠ 0 ⇒ det P(θ_d) ≠ 0` by degree bound), `0` wire padding bytes, zero-copy `reserve`/`commit` into `K` output + `extra` slots | [wh3_pencil_solver.cpp](codec/v3/wh3_pencil_solver.cpp), [wh3_c_api.cpp](codec/v3/wh3_c_api.cpp) |

- **Why binary pencils + Krylov chains beat `GF(2⁸)` RaptorQ-style dense GE.** Traditional rateless precodes use dense `GF(2⁸)` rows, forcing `O(u³)` byte-field Gaussian elimination and `O(u² · S)` `GF(2⁸)` payload multiply-accumulates across the entire dense core. Wirehair V3 restricts heavy rows to degree-`1` binary pencils `A ⊕ θ·B` (`A, B ∈ {0,1}`) over `GF(2⁶⁴)`. Every binary elimination step stays strictly over `GF(2)` (`8 × 8` bit-panel maps), and the final `f ≤ 48` algebraic core `T ⊕ θ·I` reduces via companion-matrix Horner folding (`acc ← y ⊕ θ·acc`) to **one** carry-less multiplication per Krylov chain per `64`-bit word, while pushing the Schwartz–Zippel singular-minor floor from `≈ 2⁻⁸` (`GF(2⁸)`) down to `≤ 48 · 2⁻⁵⁶`.
- **Plan-attached fastpaths & surplus-row consistency.** Reusable immutable `WirehairV3Plan` objects ([wh3_c_api.cpp](codec/v3/wh3_c_api.cpp)) precompute `K`-dependent graph schedules, optional direct `K ≤ 32` source-to-intermediate maps, and dense coefficients for up to the first `4` repair IDs at **any** `K`—allowing `≤ 4` missing originals covered by early repairs to invert at most a `4 × 4` matrix and project missing blocks directly without building `D`. When `R > K` packets are staged for the general solver, the `R − K` surplus binary and pencil rows act as exact algebraic consistency checks before borrowing output slots in place.

*The sections below walk through the same mechanics step by step on a four-packet hand calculation; skip them if the summary above is already clear.*

---

## 1. Recover two packets by hand

Look at one 64-bit word in each packet. All the high bytes are zero, so we can write just the low byte in hexadecimal.

| Packet ID | 0 | 1 | 2 | 3 |
| --- | --- | --- | --- | --- |
| Sender has | `11` | `22` | `37` | `44` |
| Receiver has | `11` | **?** | **?** | `44` |
| Name | A | B | C | D |

We'll build a tiny fountain code with two extra words, `P` and `Q`. These words stay inside the codec. The [real packets](#what-does-wirehair-send-for-these-four-words) use a larger set of intermediate words.

The sender and receiver agree on two rules called the **precode**. The first is a sparse XOR check. The second is a **heavy check** that gives one word a different weight.

```text
A ⊕ B ⊕ D ⊕ P = 0
        P ⊕ C ⊕ 2·Q = 0
```

Here `⊕` means XOR, so two copies of the same value cancel. The sender gets `P = 11 ⊕ 22 ⊕ 44 = 77`, then `2·Q = 77 ⊕ 37 = 40`. Doubling `20` gives `40`, so `Q = 20`.

| Repair | Sender computes | Receiver gets |
| --- | --- | --- |
| 4 | `A ⊕ B = 11 ⊕ 22` | `33` |
| 5 | `C ⊕ Q = 37 ⊕ 20` | `17` |

**Peel the easy equations.** Repair 4 has just one unknown, so `B = 33 ⊕ 11 = 22`. Now the first check has just one unknown too, so `P = 33 ⊕ 44 = 77`.

**What if peeling stops?** Repair 5 and the heavy check each have two unknowns. XOR the equations to cancel `C`.

```text
C ⊕     Q = 17
C ⊕   2·Q = 77
──────────────
      3·Q = 60
```

In this arithmetic `3·Q` means `Q ⊕ 2·Q`. We can see that `20` works because `20 ⊕ 40 = 60`. Every nonzero weight has an inverse, so this is the only answer.

Recover **`C = 17 ⊕ 20 = 37`**. The receiver now has all four originals.

**Why the weight of 2?** With a weight of 1, the heavy check would say `C ⊕ Q = P`. Repair 5 would just repeat the known value of `P`, leaving us unable to separate `C` from `Q`.

<details>
<summary>How do you multiply a 64-bit word by 2 or divide by 3?</summary>

Treat bit `j` as the coefficient of `Xʲ` in a polynomial. The bit pattern `2` stands for `X` and `3` stands for `X + 1`. Addition is XOR, so there are no carries.

To multiply by 2, shift the word left once. If the top bit was set, keep the low 64 bits and XOR in `0x1B`. This implements the rule `X⁶⁴ = X⁴ + X³ + X + 1`.

The defining polynomial is irreducible, so these words form a field called `GF(2⁶⁴)`. Division by 3 multiplies by the field inverse of `X + 1`. For this small example you can also factor `60` as `X⁶ + X⁵ = (X + 1)·X⁵` and read off `X⁵ = 20`.

</details>

[Real packets](#what-does-wirehair-send-for-these-four-words) · [Encoding](#2-where-do-repairs-come-from) · [Decoding](#3-how-does-the-receiver-solve-the-graph) · [Recovery limits](#4-when-are-k-packets-enough) · [Memory](#5-where-do-the-packets-live) · [Sizes](#6-what-changes-with-block-size)

### What does Wirehair send for these four words?

Use the default profile, seed 0, `message_bytes = 32` and `block_bytes = 8`. Each source has the byte above followed by seven zero bytes. Packet IDs 0 through 3 carry those words unchanged.

Wirehair actually solves for **66 intermediate words** in this case. Each repair XORs six of them. Here are the indices and payloads in wire order.

| ID | Intermediate indices | Eight payload bytes |
| ---: | --- | --- |
| 4 | 22, 17, 13, 9, 64, 65 | `d6 b2 f2 19 74 5c 9c ee` |
| 5 | 39, 4, 30, 40, 46, 58 | `31 c5 4b cc 5c 53 65 48` |

The [C++ example](README.md#quick-start) pushes IDs `0, 3, 4, 5` in that order. The first three calls return `WirehairV3_NeedMore`. The fourth returns `WirehairV3_Success`, with `22` and `37` back at offsets 8 and 16.

## 2. Where do repairs come from?

If a repair picked five of 4,096 source blocks directly, the other 4,091 would have no influence on that repair. Wirehair first mixes the sources into **intermediate blocks**. A few of these blocks can carry information from many sources.

Split the message into `K` source blocks. Add `s` sparse checks and `h` heavy checks. Now there are `N = K + s + h` intermediate blocks, which we'll call `D[0]` through `D[N−1]`.

Each packet ID names a row. Its **support** lists the intermediate blocks to XOR. The code is **systematic** because the sender solves for values that make the first `K` rows reproduce the sources exactly.

```text
                 N intermediate blocks            Required result
                ┌──────────────────────┐
K source rows   │ · ·  ·     ·   ·  · │  ┐       source blocks
                ├──────────────────────┤  │
s sparse checks │  ·   ·  ·  · ·   ·  │  ├ × D = zero blocks
                ├──────────────────────┤  │
h heavy checks  │▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓│  ┘       zero blocks
                └──────────────────────┘
```

Each dot stands for a selected block. A shaded row can give blocks different weights.

For the four-word message there are 4 source rows, 30 sparse checks and 32 heavy checks. That's where the 66 unknowns come from.

### How can two receivers use the same repair?

Both receivers know the profile, seed and `K`. Using the packet ID, each recreates the same support. For instance, repair 4 above is exactly

```text
D[22] ⊕ D[17] ⊕ D[13] ⊕ D[9] ⊕ D[64] ⊕ D[65].
```

A receiver that missed blocks 1 and 2 can use that equation, as can one that missed 0 and 3. Each substitutes its own surviving rows into the system. The sender doesn't need a loss report to choose the next repair.

**Rateless** means the sender can decide how many repairs to make as it goes. IDs run from `K` through `4,294,967,295`. Reusing an ID for the same message repeats its equation.

### Why have both sparse and heavy checks?

Sparse checks connect the graph cheaply. The heavy rows provide a second way to separate unknowns when XOR equations alone leave choices open. Our example used weights 1 and 2, while the real heavy matrix uses `0, 1, θ, 1 ⊕ θ`, where `θ` is the field element represented by 2.

Even a dense check can share work with its neighbors. Wirehair XORs every intermediate block into one bucket in each of three groups. A check combines buckets, so selecting one bucket includes every block in it.

<details>
<summary>How can three bucket addresses describe a column of dense weights?</summary>

Give each bucket two strings of `h` bits. The first string selects weight 1 for each check and the second selects weight `θ`. For a block at addresses `(x, y, z)`, XOR the corresponding three strings of each kind to get the two masks for that block.

For one check, suppose the three selected buckets give weights `1, θ, 1`. Adding their contributions gives `1 ⊕ θ ⊕ 1 = θ`. This works because field multiplication distributes over XOR.

There are at most 87 buckets in each group, or 261 total. Every column has a distinct triple. The [bucket construction](docs/math/01-fountain-model-and-precode.md#how-are-the-heavy-checks-built) explains why distinct addresses alone cannot guarantee independent equations.

</details>

## 3. How does the receiver solve the graph?

When `R` distinct packets arrive, replace the `K` source rows in the diagram with those `R` rows and their payloads. Keep both sets of zero checks. Recovering the intermediate blocks lets the receiver evaluate any missing source row by its ID.

Wirehair first works with indices and bits. It records the operations so it can apply the same decisions to every part of the payload.

### How does peeling even start if a packet has five or six terms?

Set aside a group of intermediate blocks called **hubs** from the start. A row's active degree counts only the terms still being considered for peeling. A degree-one row can express its last active block in terms of the deferred blocks and earlier results.

For example, set `x` aside. If `a ⊕ x = 11` and `a ⊕ b = 33`, record `a = 11 ⊕ x` and then `b = 22 ⊕ x`. Neither needs the value of `x` yet.

If no row has degree one, **inactivate** another block. A chain of degree-two rows can then peel from one end. The decoder tracks connected components of those rows with a disjoint-set data structure so it can open a large component with one choice.

<details>
<summary>What remains after the easy rows are gone?</summary>

Reorder the rows and columns by the order in which they peeled. Each pivot row depends only on previous pivots and the deferred columns. That's the triangle on the left.

```text
                      peeled       deferred
                    ┌───────────┬──────────┐
pivot rows          │1          │ ·   ·  · │
                    │· 1        │  ·   ·   │
                    │  · 1      │ ·   ·    │
                    ├───────────┼──────────┤
remaining XOR rows  │     0     │ ▓▓▓▓▓▓▓▓ │
heavy checks        │     0     │ ▓▓▓▓▓▓▓▓ │
                    └───────────┴──────────┘
```

The zeros appear after substituting the pivot expressions. With `u` deferred columns, `N − u` pivots have peeled. Exactly `R + s − (N − u) = u − h + (R − K)` binary rows remain.

The decoder reduces those rows by XOR. If they supply `r` pivots, `f = u − r` variables remain free. The [binary elimination chapter](docs/math/02-peeling-m4ri-and-panels.md) follows the row operations through to the payload.

</details>

### How do the heavy rows finish the job?

There are only `h` heavy rows. If more than `h` unknowns remain free after binary elimination, the receiver needs more packets. Otherwise it substitutes the binary solution into the heavy checks.

The remaining matrix has the form `A ⊕ θ·B`. Both `A` and `B` contain only bits. This pair is called a **matrix pencil** when we think of `θ` as a variable.

Wirehair first removes directions in which the `θ` term vanishes. It then expresses the remaining problem as chains of related columns called **Krylov chains**. Inside each chain, doubling and XOR carry one value to the next.

For each word position, one multiplication by a precomputed inverse fixes the last unknown in the chain, just like our division by 3.

After solving the small system, substitute back through the recorded XORs. The decoder can now write the missing originals. [How the pencil works](docs/math/03-binary-pencil-and-krylov.md) derives the recurrence and the rank test.

## 4. When are K packets enough?

**All `K` originals always suffice** for valid input. With repairs, the equations need to determine the unknowns uniquely. An extra packet helps when it contributes information the receiver was missing.

For `WIREHAIR_V3_PROFILE_DEFAULT` and **seed 0**, the [seed table](codec/v3/wh3k002_seed_table.hpp) covers every choice of one or two missing originals at every supported `K`, provided you receive the **first** one or two repairs respectively. At `K ≤ 27` it covers every number of missing originals with the matching repair prefix.

At `K = 4`, the guarantee covers any two losses with repairs 4 and 5. If repair 4 disappears and you receive 5 and 6, try decoding. The guarantee alone gives no answer for that pair.

<details>
<summary>Can different packet IDs really leave you short?</summary>

A [test vector](test/vectors/wirehair_v3_reference_vectors.json) uses `K = 4`, seed 0 and IDs `16141, 26352, 14771, 4`. The decoder still needs data after ID `27882`. ID `5` completes the solve.

The solver also has a finite workspace for deferred columns. A graph that exceeds it can produce `NeedMore`. The [exact prefix limits](docs/math/01-fountain-model-and-precode.md#which-losses-does-seed-zero-cover) and the [integration guide](docs/USAGE.md) explain what to send next.

</details>

## 5. Where do the packets live?

The decoder sets aside `K` positions for the output and, by default, 16 extra positions for incoming packets. It prefers the extras when reserving space. With the default settings, both repairs in our four-packet example fit there.

Set `max_extra_repairs = 1` and [reserve and commit](docs/USAGE.md#how-do-i-receive-directly-into-the-decoder) IDs `0, 3, 4, 5`. Originals A and D move home. Repair 4 takes the only extra position, so repair 5 borrows C's place.

```text
output position       0        1        2        3         extra
                     ┌────────┬────────┬────────┬────────┐ ┌────────┐
before try_decode    │   A    │  free  │repair 5│   D    │ │repair 4│
                     ├────────┼────────┼────────┼────────┤ ├────────┤
after recovery       │   A    │   B    │   C    │   D    │ │  free  │
                     └────────┴────────┴────────┴────────┘ └────────┘
```

With **zero-copy receive**, the application reads the payload directly into the reservation and commits the ID and length. This saves a copy from a separate receive buffer. The decoder can still move data internally, for example if a late original needs its home position.

A decode attempt that needs more equations leaves staged payloads intact. When there are surplus equations, the general solver checks consistency before reusing those bytes. A square full-rank system can give a unique answer even for damaged data, so check transport integrity before accepting each packet.

After success, settle open reservations and borrow the exact message with `message_view`. See [receiving directly into the decoder](docs/USAGE.md#how-do-i-receive-directly-into-the-decoder) for the lifetime rules.

## 6. What changes with block size?

The **number of source blocks** `K` sets the graph. The **nominal bytes per block** `S` determine how much data each equation carries. For a given message, `K = ceil(message_bytes / S)`.

| K | Sparse checks | Heavy checks | Intermediate blocks | Terms per packet |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 30 | 32 | 66 | 6 |
| 256 | 40 | 32 | 328 | 6 |
| 1,024 | 72 | 32 | 1,128 | 6 |
| 2,048 | 168 | 32 | 2,248 | 5 |
| 2,049 | 200 | 48 | 2,297 | 5 |
| 4,096 | 392 | 48 | 4,536 | 5 |
| 65,536 | 6,656 | 48 | 72,240 | 5 |
| 262,144 | 26,624 | 48 | 288,816 | 5 |

The [parameter schedule](docs/math/01-fountain-model-and-precode.md#how-does-k-set-the-graph) selects six terms through `K = 1,024` and five above it. A plan can reuse the sender's graph for different messages and packet sizes with the same profile, `K` and seed.

### What if the bytes don't divide evenly?

For a 1,000,000-byte message and `S = 1,408`, there are 710 full originals and a final 320-byte original. Only those 320 bytes travel for ID 710, and the equations treat the rest of that block as zeros. Every repair carries 1,408 bytes.

There's a separate question when `S` itself isn't divisible by eight. Wirehair uses 8-byte words and at most one special word of 7 or 9–14 bytes. For example, a 17-byte block uses 8 + 9 bytes.

The smallest field has degree 56, larger than the maximum of 48 heavy checks. That gap preserves the solver's rank decisions across word sizes. The [math overview](math.md) explains why.

<details>
<summary>Why not handle a leftover byte in GF(2⁸)?</summary>

A divisor in the weighted solve can be a polynomial of degree up to 48. Consider `X⁸ + X⁴ + X³ + X² + 1`. In the byte field defined by this polynomial, evaluating it at `θ` gives zero, so we can't divide by it.

In the ordinary 64-bit field the same polynomial evaluates to `0x11D`, which has an inverse. The [Lean example](proofs/wirehair_v3_bounds/README.md#when-does-the-field-preserve-rank) exhibits a matrix with this determinant. Grouping that extra byte with the preceding eight bytes prevents this problem.

</details>

**Next** · [How SIMD executes these equations](simd_details.md) · [Build a sender and receiver](docs/USAGE.md) · [Measure the cost](BENCHMARKS.md)
