# 1. How does a packet ID become an equation?

[Overview](../../math.md) · [Notation and chapters](../../math_details.md) · [Next · Binary elimination](02-peeling-m4ri-and-panels.md)

Take repair 4 from the [four-packet example](../../codec_details.md#what-does-wirehair-send-for-these-four-words). Why do both peers choose columns 22, 17, 13, 9, 64 and 65?

The descriptor fixes a graph. The ID selects one row in that graph. This chapter specifies the row generator, the two sets of precode checks and exactly which losses the default seed covers.

[System](#what-do-the-two-peers-solve) · [Guarantees](#which-losses-does-seed-zero-cover) · [Parameters](#how-does-k-set-the-graph) · [Sampling](#how-does-the-sampler-pick-a-row) · [Checks](#how-are-the-sparse-checks-built) · [Estimates](#how-often-will-the-first-k-packets-suffice)

## What do the two peers solve?

Split a message of $`B_{\rm msg}`$ bytes into $`K=\lceil B_{\rm msg}/S\rceil`$ source blocks. The codec accepts $`2\le K\le262{,}144`$ and $`7\le S\le67{,}108{,}864`$ bytes. Internal storage must also fit the platform's address space.

| ID | Meaning | Payload bytes |
| --- | --- | --- |
| `0` through `K − 2` | Original block | `S` |
| `K − 1` | Last original | `B_msg − (K − 1)·S`, from 1 through `S` |
| `K` through `2³² − 1` | Repair | `S` |

[Chapter 4](04-unpadded-tail-and-parallel.md) specifies the internal zero extension of the last original. The following equations apply independently at each field element position.

Let $`s`$ count sparse checks and $`h`$ count heavy checks. There are $`N=K+s+h`$ intermediate blocks. For $`R`$ received packets the decoder solves

```math
\begin{pmatrix}
 G \\ H \\ A \oplus \theta B
\end{pmatrix}
D =
\begin{pmatrix}
 Y \\ 0 \\ 0
\end{pmatrix},
\qquad
Y_i=\bigoplus_{j\in\mathrm{supp}(i)}D_j.
```

Here $`i`$ labels a packet by ID. The rows of $`G`$ are its support indicators.

The matrices $`G,H,A,B`$ are binary, with $`N`$ columns and respectively $`R,s,h,h`$ rows. Only the last block of checks uses the field element $`\theta`$.

The encoder uses IDs `0` through `K − 1` and the actual sources as $`Y`$. Solving this square system makes those IDs systematic. If the receiver has all originals it can skip the solve.

### What does full rank require?

At $`R=K`$, the binary part has $`N-h`$ rows. Its nullity $`f`$ is at least $`h`$. Losing even one binary pivot leaves more free variables than the $`h`$ heavy rows can resolve.

With surplus rows, $`f`$ can fall below $`h`$. After [binary elimination](02-peeling-m4ri-and-panels.md), unique recovery of valid data requires the residual $`h\times f`$ pencil to have full column rank. The [pencil chapter](03-binary-pencil-and-krylov.md) shows how to test this using bits.

The implementation also bounds the number of deferred columns during peeling. Exceeding that workspace limit can yield `WirehairV3_NeedMore` even though the rank test alone would allow recovery.

## Which losses does seed zero cover?

Use `WIREHAIR_V3_PROFILE_DEFAULT` (`WHV3K002`) with **seed 0**. Lose any $`L`$ originals, keep the other $`K-L`$, and receive consecutive repairs **`K` through `K + L − 1`**. The [per-K seed table](../../codec/v3/wh3k002_seed_table.hpp) records exhaustive certification for all 262,143 supported block counts, with the loss limits below and exactly $`K`$ received packets.

| K | Every loss count through | K | Every loss count through |
| ---: | ---: | ---: | ---: |
| 2–27 | K | 257–512 | 5 |
| 28–38 | 8 | 513–1,024 | 3 |
| 39–46 | 7 | 1,025–2,048 | 2 |
| 47–64 | 6 | 2,049–8,192 | 3 |
| 65–128 | 5 | 8,193–262,144 | 2 |
| 129–256 | 4 | | |

This is a **prefix** condition on IDs. Reordering the rows preserves rank. Skipping a repair ID can change the rank, even if the number of repairs is unchanged.

The certification is specific to this profile, seed and repair prefix. The [Lean proofs](../../proofs/wirehair_v3_bounds/README.md) establish algebraic results about rank, elimination and the fields given a system of equations. They do not verify the seed table or the packet sampler. The [C++ regression tests](../../test/Wh3Test.cpp) exercise selected loss patterns, including the [10,000-trial sweep](#how-often-will-the-first-k-packets-suffice) with varied seeds.

A maximum distance separable (MDS) code would recover from **any** set of $`K`$ distinct IDs. Wirehair makes a narrower guarantee about the repair prefix.

At $`K=2`$ the three allowed support classes give at most

```math
\binom{40}{4}\binom{20}{2}+
\binom{40}{5}\binom{20}{1}+
\binom{40}{6}=34{,}362{,}640
```

possible supports. There are far more IDs, so two different IDs can carry the same equation. The [reference vectors](../../test/vectors/wirehair_v3_reference_vectors.json) include cases needing one or two additional packets and cases where a custom seed fails encoder setup.

## How does K set the graph?

The last $`p`$ columns are hubs, deferred from the start. The remaining $`a=N-p`$ are active. Each column has one address in each of three groups of $`m`$ buckets.

Here is the schedule from [`wh3_get_pc_params`](../../codec/v3/wh3_prf.cpp). In the tables, `up(b,x)` rounds `x` up to a multiple of `b`. Integer division rounds down unless marked `ceil(x/y)`.

| K | h | Sparse rows s | Hubs p | m |
| ---: | ---: | --- | --- | ---: |
| 2–8 | 32 | `26 + 2(K−2)` | 20 | 21 |
| 9–57 | 32 | 38 | 24 | 21 |
| 58–63 | 32 | `95−K` | 24 | 21 |
| 64–128 | 32 | 32 | 24 through 68, 28 through 96, then 32 | 21 |
| 129–256 | 32 | 36 through 192, then 40 | 48 | 29 |
| 257–512 | 48 | `up(4,36+12(K−256)/256)` | `up(4,60+28(K−256)/256)` | 31 |
| 513–1,024 | 32 | `64 + d` | `80 + d` | 31 |
| 1,025–2,048 | 32 | `up(4,72+96(K−1024)/1024)` | `up(4,128+48(K−1024)/1024)` | 31 |
| 2,049–4,096 | 48 | `up(8,ceil(96K/1024))` plus 8 above 3,840 | `up(8,180+44(K−2048)/2048)` | 47 |
| 4,097–16,384 | 48 | `up(8,408+1256(K−4096)/12288)` | `up(8,192+64(K−4096)/12288)` | 47 through 6,144, then 55 |
| 16,385–58,368 | 48 | `up(32,ceil(104K/1024))` | 256 | 80 through 32,768, then 87 |
| 58,369–262,144 | 48 | `up(64,ceil(104K/1024))` | 256 through 131,072, then 320 | 87 |

For `513–1,024`, `d = up(4,8(K−512)/512)`. For example, going from 2,048 to 2,049 sources increases $`h`$ from 32 to 48 and $`N`$ from 2,248 to 2,297.

For **index width**, [`wh3_use_u32_indices`](../../codec/v3/wh3_internal.hpp) permits `Pc16` when `K ≤ 58,368`, `N ≤ 65,533` and `K + s + E ≤ 65,533`. Here `E` is zero for an encoder or plan and the effective extra capacity for a decoder. Otherwise the codec uses `Pc32`.

At the last `Pc16` size, `N = 64,368` and even `E = 1,024` gives `K + s + E = 65,344`. The largest `Pc32` graph has 288,816 columns. Packet IDs stay 32 bits in both cases.

## How does the sampler pick a row?

The input to the sampler is the pair consisting of the graph's support key and the packet ID. See [`wh3_derive_prf_keys_konly` and `sample_pc_support_impl`](../../codec/v3/wh3_prf.cpp).

### Where do the keys come from?

The numeric profile ID is `0x574856334B303032` (`WHV3K002`). XOR the caller's 32-bit seed with `wh3_default_seed_offset(K)`. Only 486 of the 262,143 block counts have a nonzero offset, and the largest is 7.

```math
m_0=\mathrm{profile\_id},\qquad
m_1=2^{32}K+(\mathrm{seed}\oplus c(K)).
```

For fixed $`K`$, XOR by $`c(K)`$ is its own inverse. The fields occupy disjoint bits, so the packing is injective.

No message bytes or packet lengths enter the key once $`K`$ is known. A [plan](../USAGE.md#when-can-i-reuse-a-plan) therefore works across payload sizes.

<details>
<summary>Reproduce the SipHash-2-4 inputs</summary>

Use SipHash-2-4 on a single little-endian 64-bit message word per call. Each row below gives two **numeric words**, one per output key half. Pass the integers directly to `wh3_siphash24_u64`.

| Output pair | Key | Word 0 | Word 1 |
| --- | --- | --- | --- |
| Master | `m0, m1` | `0x5748334D53545230` | `0x5748334D53545231` |
| Supports | Master | `0x5748335355504B30` | `0x5748335355504B31` |
| Sparse checks | Master | `0x57483343484B4B30` | `0x57483343484B4B31` |
| Heavy tags | Master | `0x5748335441474B30` | `0x5748335441474B31` |

The two check streams each start at counter zero and consume successive 64-bit outputs under their own key. The support sampler uses the counters below.

These are reproducible public inputs. Transport integrity remains the caller's responsibility.

</details>

### How many active columns and hubs?

Take the low five bits of the support hash at the packet ID, $`\mathrm{sel}=\mathrm{lo}_0\mathbin{\&}31`$. Pick class 0 below $`t_0`$, class 1 from $`t_0`$ through $`t_1-1`$ and class 2 otherwise. Each pair in the table means **active + hub** draws.

| K | Class 0 | Class 1 | Class 2 | `t₀, t₁` | Bits per draw |
| ---: | ---: | ---: | ---: | --- | ---: |
| 2–8 | 4+2 | 5+1 | 6+0 | 16, 29 | 20 |
| 9–16 | 4+2 | 5+1 | 6+0 | 13, 27 | 20 |
| 17–63 | 4+2 | 5+1 | 6+0 | 10, 24 | 20 |
| 64–128 | 4+2 | 5+1 | 6+0 | 9, 23 | 20 |
| 129–256 | 2+4 | 3+3 | 6+0 | 13, 23 | 20 |
| 257–512 | 2+4 | 3+3 | 6+0 | 16, 24 | 20 |
| 513–1,024 | 2+4 | 3+3 | 6+0 | 16, 22 | 20 |
| 1,025–2,048 | 2+3 | 3+2 | 5+0 | 14, 21 | 24 |
| 2,049–262,144 | 2+3 | 3+2 | 5+0 | 17, 22 | 24 |

Both layouts consume 125 bits including the selector. At `K = 4`, columns 0–45 are active. Repair 4 belongs to class 0, with two hubs at indices 64 and 65.

<details>
<summary>Trace all six draws for repair 4</summary>

With `K = 4` and seed 0, the support key halves are `0x977d9cb4ef86919b` and `0x4cf21cd081a073bc`. Hashing 4 and `2³² + 4` gives `0x9aa72ce54d0b4d6c` and `0x9e479dead7a64a4e`. The low five bits give 12, below the first threshold of 16.

Skip those five bits and read six 20-bit integers, taking four draws for the 46 active columns and two for the 20 hubs. For each draw, multiply by the current range size and keep the bits above the bottom 20. All six draws pass the rejection test below.

| Segment | Draw | Range size | Scaled value | Column |
| --- | ---: | ---: | ---: | ---: |
| Active | 547,435 | 43 | 22 | 22 |
| Active | 422,566 | 44 | 17 | 17 |
| Active | 316,729 | 45 | 13 | 13 |
| Active | 206,119 | 46 | 9 | 9 |
| Hub | 1,005,245 | 19 | 18 | 64 |
| Hub | 992,206 | 20 | 18 | **65** |

The first hub is `46 + 18 = 64`. The second draw picks 18 again, so use the newly available index 19 to get `46 + 19 = 65`. Without that substitution the two copies of column 64 would cancel.

</details>

### How do the draws avoid duplicates and bias?

For attempt $`r=0,\ldots,15`$, hash $`i+2^{33}r`$ and $`i+2^{33}r+2^{32}`$ to get the low and high words. Starting at bit 5 of the concatenated 128 bits, read successive $`b`$-bit draws, least significant first. Every retry keeps the **first** attempt's class.

Sample the active segment first, then the hubs. For a segment of size $`M`$ with $`c`$ draws, iterate $`j=M-c,\ldots,M-1`$. Let $`P=x(j+1)`$ for the next draw $`x`$.

1. Reject the entire attempt if $`P\bmod 2^b\lt 2^b\bmod(j+1)`$.
2. Otherwise take $`\lfloor P/2^b\rfloor`$. If it already occurs in this segment, take $`j`$ instead.
3. Add the segment base, 0 for active columns or $`a`$ for hubs.

After 16 rejected attempts the sampler reports failure, which can surface as `WirehairV3_BadSeed`.

Under an ideal independent-word model, step 1 leaves exactly $`\lfloor 2^b/(j+1)\rfloor`$ preimages per accepted quotient. Floyd's substitution in step 2 gives a uniform subset by induction. The two disjoint segments therefore give a uniform support **within the selected class**, conditional on acceptance.

For class $`c`$, multiply the factors $`1-(2^b\bmod(j+1))/2^b`$ over both segments to get single-attempt acceptance $`1-\rho_c`$. The minimum over the schedule is about 0.91863. In this model the probability of 16 rejections is below $`4\times10^{-18}`$.

The initial class weights are $`\pi=(t_0,t_1-t_0,32-t_1)/32`$. Conditioning on success changes the weight of class $`c`$ to

```math
\frac{\pi_c(1-\rho_c^{16})}{\sum_j\pi_j(1-\rho_j^{16})}.
```

This argument describes a distribution. For fixed inputs the real sampler is deterministic.

## How are the sparse checks built?

Each intermediate column participates in a small number of distinct low-density parity-check (LDPC) rows. The table gives the number of rows **per column**. A row can contain many more terms.

| K | Rows per column | Draw bits, low to high | Extra row selected by |
| ---: | --- | --- | --- |
| 2–32 | 9 or 10 | Two words, six 10-bit fields per word | Bit 63 of second word |
| 33–48 | 7 or 8 | Same | Same |
| 49–63 | 6 or 7 | Same | Same |
| 64–128 | 5 or 6 | Six 10-bit fields | Bit 63 |
| 129–256 | 4 or 5 | Five 12-bit fields | Bit 63 |
| 257–768 and 2,049–262,144 | 2 or 3 | 21, 21, 21 | Bit 63 |
| 769–2,048 | 2 or 3 | 20, 21, 21 | Both high bits set |

For draw number $`d`$ starting at zero, scale its $`b`$-bit value $`x`$ to $`\lfloor x(s-d)/2^b\rfloor`$. Interpret that as an index among the remaining rows. In ascending order of already selected rows, increment the index whenever it reaches or passes that row.

This guarantees distinct rows within a column. Here the codec uses fixed-width scaling without the packet sampler's rejection step. It counts entries per row, then scatters column indices into contiguous row lists.

## How are the heavy checks built?

Let $`J`$ have shape $`3m\times N`$. Column $`j`$ has ones at $`x_j,m+y_j,2m+z_j`$. Split each bucket's tag into two $`h`$-bit columns of matrices $`R_A,R_B`$. Then

```math
A=R_AJ,\qquad B=R_BJ,\qquad
(A\oplus\theta B)D=(R_A\oplus\theta R_B)(JD).
```

Compute $`JD`$ by XORing each block into three buckets. With at most 261 buckets, the final dense multiplication has a bounded input width. [Chapter 2](02-peeling-m4ri-and-panels.md) shows how to apply it after peeling.

### How do both peers generate exactly the same bucket addresses?

Consume all `3m` tags first. For `h = 32`, the low and high halves of one word give the two masks.

For `h = 48`, use the low 48 bits of word 0 for the first mask. The second uses the top 16 bits of word 0 as its low bits and the low 32 bits of word 1 as its high bits.

For the remaining draws, consume each word low 32 bits first, then high. To sample below a bound, use the packet sampler's multiply-high rejection rule with 32 bits, repeating the individual draw as needed.

**Up to 200 columns**, sample numbers below $`m^3`$, rejecting repeats. Take the three base-$`m`$ digits from most to least significant. The implementation uses a bitmap through `K = 128` and a scratch hash table for `K = 129–132`.

**Above 200 columns**, initialize three identity permutations of size $`m`$. Run descending Fisher–Yates shuffles interleaved in order 0, 1, 2 at each index. Call the resulting permutations $`\pi_0,\pi_1,\pi_2`$.

Draw three starting digits in $`[0,m)`$, then increments $`d_x,d_y,d_z`$ in $`[1,m)`$. Increment $`d_z`$, wrapping to 1, until it is coprime to $`m`$. For each column take the current digits $`u,v,w`$ and perform these updates modulo $`m`$.

```math
\begin{aligned}
u_1 &= u+\pi_0(v)+\pi_1(w),\\
v_1 &= v+\pi_2(w)+\pi_0(u_1),\\
w_1 &= w+\pi_1(u_1)+\pi_2(v_1).
\end{aligned}
```

If $`N\gt8192`$, emit $`(u_1,v_1,w_1)`$. Otherwise compute two more coordinates modulo $`m`$ and emit $`(u_2,v_2,w_1)`$.

```math
u_2=u_1+\pi_2(v_1)+\pi_0(w_1),\qquad
v_2=v_1+\pi_1(w_1)+\pi_2(u_2).
```

Advance the original counter $`um^2+vm+w`$ by $`\Delta=d_xm^2+d_ym+d_z`$ modulo $`m^3`$. Since $`\gcd(\Delta,m^3)=1`$, the counter has full period.

Each coordinate update is reversible by subtraction using the other two coordinates. As $`N\lt m^3`$, **no two columns get the same triple**.

The sum of all rows in each axis of $`J`$ is the all-ones vector. Two row dependencies follow, so $`\mathrm{rank}\,J\le\min(N,3m-2)`$. Distinct triples ensure neither equality here nor independence after tag projection.

## How often will the first K packets suffice?

[`Wh3Test.cpp`](../../test/Wh3Test.cpp) separates two questions. Its full exact-count test runs 2,500 trials apiece at `K = 64, 256, 1,024, 4,096` with 64-byte payloads, varied seeds, 50% or 99% source drop probability and consecutive repairs. It requires all 10,000 to decode at `K`.

A separate sweep evaluates `compute_exact_p_lb` for every supported `K`. This **heuristic** peaks at about $`7.809\times10^{-7}`$ at `K = 192` for each of its two repair counts.

It omits higher-order sparse dependencies and exhaustion of the peeling budget. Neither test supplies a failure probability for arbitrary traffic.

### What is in the four-term estimate?

Let $`n`$ be the number of repairs among $`K`$ arrivals. Use $`n=K`$ or $`n=K-\lfloor K/100\rfloor`$ for the two sweeps. Class $`c`$ has initial weight $`\pi_c`$ and support count $`\Omega_c=\binom a{d_{a,c}}\binom p{d_{p,c}}`$.

```math
\begin{aligned}
P_{\rm pair}&=\left[\binom n2+n(K-n)\right]\sum_c\frac{\pi_c^2}{\Omega_c},\\
P_{\rm model}&=P_{\rm pair}+s(1-\bar c/s)^N
 +(h-1.61)2^{-h}+\min(1,2^{h-r_*}).
\end{aligned}
```

The pair term counts repair–repair and systematic–repair pairs. The next terms estimate empty sparse rows, pencil singularity and scatter deficiency.

Here $`\bar c`$ is mean column weight, and the model sets $`r_*=\min(N-1,3m-2)`$. For `K = 2` it uses 59, giving a scatter term of $`2^{-27}`$. Actual scatter rank depends on the graph.

### Further reading

- M. Luby, *LT Codes*, FOCS, 2002. A. Shokrollahi, *Raptor Codes*, IEEE Transactions on Information Theory, 2006. [RFC 6330](https://www.rfc-editor.org/rfc/rfc6330) describes a separate fountain code.
- J. Bentley and R. Floyd, *A Sample of Brilliance*, Communications of the ACM, 1987. D. Lemire, *Fast Random Integer Generation in an Interval*, ACM Transactions on Modeling and Computer Simulation, 2019.
- J.-P. Aumasson and D. Bernstein, *SipHash: A Fast Short-Input PRF*, INDOCRYPT, 2012.

[Next · How does peeling shrink the system?](02-peeling-m4ri-and-panels.md)
