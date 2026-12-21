# Sparse Binary Matrix-Pencil Fountain Codes, Subfield-Collapsed Artin–Schreier Tower-LCH Codes, and Transposed-Parity Distributed Storage Array Codes

**Author:** Christopher A. Taylor  
**Date:** 2026

> PurrFEC Technical Whitepaper Portfolio  
> Paper 1 of 4 $`\bullet`$ Open Defensive Disclosure

**Open Defensive Disclosure Notice.** This manuscript is an open defensive technical disclosure intended to establish publicly accessible prior art under 35 U.S.C. § 102, Article 54 of the European Patent Convention (EPC), and the applicable Patent Cooperation Treaty (PCT) rules, including Rule 33.1 [1, 2, 3]. Its permanent innovation identifiers, mathematical descriptions, implementation parameters, and proof inventories are intended to facilitate examination, independent implementation, and technical comparison. Public availability, date, enablement, and relevance to particular claims must be established in the applicable proceedings. Publication does not warrant patent validity, noninfringement, or global freedom to operate. No legal warranty of global patent freedom is given.

## Abstract

Three families of systematic erasure codes address complementary constraints on computational work, recovery probability, and storage traffic. First, sparse binary block fountain coding combines exact-weight binary packet supports, permanent-inactive columns, slabbed elimination, and a bounded extension-field matrix pencil in which binary singular-direction elimination and Krylov companion chains reduce the remaining field arithmetic to a small number of vector-scalar products while unequal packet tails retain the same algebraic rank criterion, implemented in the open-source Wirehair C/C++ library (<https://github.com/catid/wirehair>). Second, high-rate Reed–Solomon erasure coding uses unit-normalized additive Fourier transforms over nested Artin–Schreier extensions, identifies the exact subfield of each transform stage, and supports incremental parity maintenance and bounded-distance shard corruption recovery, implemented in the open-source Cheetah C/C++ library (<https://github.com/catid/cheetah>). Third, distributed storage array coding combines shared-plane coupled-layer codes, six-parity array constructions, transposed-parity constraints, local repair codes, and authenticated reconstruction, implemented in the open-source Lynx C/C++ library (<https://github.com/catid/lynx>). We give explicit algorithms, conditions for correctness, finite-parameter certificates, and reproducible measurement coordinates. The accompanying formalization inventory comprises 72 native Lean 4 theorem declarations across three repository proof packages (18 in `WirehairV3Bounds`, 35 in `TowerLchShardEc`, and 19 in `TransposedParityMds`). We distinguish algebraic guarantees, exhaustive finite checks, statistical models, measured results, and proposed generalizations throughout.

---

**Keywords.** Fountain codes, inactivation decoding, matrix pencils, Krylov chains, Reed–Solomon codes, additive FFT, Cantor basis, Artin–Schreier extensions, SIMD, regenerating codes, transposed parity, sum-rank codes, partial MDS, verified repair, Lean 4.

## 1. Introduction and Motivation

A block fountain encoder must produce additional independent repair opportunities without negotiating a final code rate. A storage Reed–Solomon (RS) encoder must sustain high stripe throughput while preserving recovery from every admissible set of erasures. A distributed storage array additionally pays for every helper byte transferred, every sector fetched, and every unsuccessful repair attempt.

These objectives interact. Increasing a field's degree can improve a rank argument while making payload multiplication more expensive. Reducing subpacketization can make physical reads cheaper while increasing the logical repair volume. Detecting silent errors requires stronger evidence than solving a square erasure system.

The nine disclosures below separate the coefficient construction, the compiled algebraic schedule, the payload execution, and the acceptance test. This separation permits independent optimization of finite-field arithmetic, memory traffic, and recovery semantics. All nine constructions are implemented across three standalone open-source C/C++ libraries exposing C interfaces (C99 in Wirehair and Cheetah; C11 in Lynx): sparse binary matrix-pencil fountain coding in Wirehair (<https://github.com/catid/wirehair>), Artin–Schreier additive-FFT Reed–Solomon coding in Cheetah (<https://github.com/catid/cheetah>), and regenerating, transposed-parity, and locally repairable distributed storage arrays in Lynx (<https://github.com/catid/lynx>).

### 1.1. Historical Context – Patent Encumbrances in Error-Correction Coding

Berrou, Glavieux, and Thitimajshima presented turbo codes in 1993 [4]. France Telecom and Telediffusion de France's US5446747A claimed priority from French application FR 91 05280 of April 23, 1991, was filed April 16, 1992, and was granted August 29, 1995 [5]. Its patent history spans approximately two decades from priority to anticipated expiration. France Telecom's fee-bearing turbo-code licensing program included a publicly announced 3G agreement with Qualcomm [6]. The subsequent Digital Fountain and Qualcomm fountain-code standards include Raptor in RFC 5053 and RaptorQ in RFC 6330 [9, 10]. Qualcomm recorded licensing conditions for RFC 6330 with the IETF [11]. Such conditions are relevant to implementers choosing between fountain delivery, retransmission, and fixed-rate RS. The available records do not establish a single licensing cause for adoption decisions across browsers, WebRTC, operating-system distributions, or independent software.

Intel's SIMD parallel-table-lookup application US20040054879A1, filed July 1, 2003, published March 18, 2004, and granted June 15, 2010 as US7739319B2, describes packed byte shuffling including `PSHUFB` [12]. In February 2013, Plank, Greenan, and Miller published split-nibble SIMD `PSHUFB` Galois-field multiplication techniques at USENIX FAST alongside the open-source GF-Complete library [14] (subsequently adopted in Jerasure 2.0 in January 2014). StreamScale filed application 13/341,833 on December 30, 2011 and received US8683296B2 on March 25, 2014 [13]. Its subsequent assertions concerning GF-Complete and Jerasure were recorded in a public project notice, and the patent was litigated in *StreamScale, Inc. v. Cloudera, Inc.* [15, 16]. Modern 3GPP NR coding includes LDPC and polar codes within a standards-essential patent declaration framework [17, 18]. These histories motivate durable, examiner-searchable disclosures of block fountain algorithms, SIMD RS arithmetic, and distributed repair schedules. Source code alone can leave the underlying identities, parameter families, hardware equivalents, and limits of an implementation difficult to retrieve and compare.

In response to this patent history, the author hereby releases all new methods, algorithms, wire formats, and mathematical constructions originated in this paper into the public domain as open defensive prior art. The author seeks no patent rights over any disclosed method, so that engineers, researchers, standards bodies, and independent projects may implement, adapt, and extend these techniques freely without royalties or patent-licensing barriers imposed by the author. The accompanying reference C/C++ source code is distributed under the permissive BSD-3-Clause license, the machine-checked Lean 4 formalizations under the Apache-2.0 license, and this manuscript text under Creative Commons Attribution 4.0 International (CC BY 4.0); as noted in the opening disclosure notice, defensive prior-art publication establishes public technical disclosure and does not constitute a legal opinion or warranty regarding third-party patents or freedom to operate.

## 2. Unified Architectural Overview and Innovation Index

Write $`K`$ for source or data count, $`R`$ for parity count, and $`S`$ for nominal packet or stored shard size in bytes. In array-code sections lowercase $`k,r`$ denote node counts. An array node contains $`\alpha`$ separately addressable planes. All indices begin at zero. In characteristic two, addition and subtraction coincide with XOR, written $`+`$ or $`\oplus`$. The notation $`F_b=\mathbb{F}_{2^b}`$ specifies a field by its binary extension degree.

| ID | Codec | Algebra | Principal result | Application |
| :--- | :--- | :--- | :--- | :--- |
| **INV-W1** | Wirehair | $`\mathbb{F}_2`$ | Sparse triangular elimination and binary panels | Multicast and OTA delivery |
| **INV-W2** | Wirehair | $`\mathbb{F}_2[X],F_{64}`$ | Pencil nonvanishing and conditional recovery | Checkpoint fan-in |
| **INV-W3** | Wirehair | $`F_{8t}`$ | Tail-lane rank invariance | Exact-length datagrams |
| **INV-C1** | Cheetah | $`F_8,F_{16},F_{32}`$ | Optimal stage collapse and additive interpolation | Wide MDS stripes |
| **INV-C2** | Cheetah | $`F_{16}`$ | Sparse parity linearity and two guarded transforms | Mutable storage |
| **INV-C3** | Cheetah | $`F_8,F_{16},F_{32}`$ | Syndrome equivalence, zero-tail and lane uniqueness | Bit-rot correction |
| **INV-L1** | Lynx | $`F_8,E_a`$ | Coupled-array rank and transposed-parity MDS | Drive and rack rebuild |
| **INV-L2** | Lynx | $`F_8,F_{16}`$ | Minimum-nonzero schedules and bounded probes | Dual-drive repair |
| **INV-L3** | Lynx | $`F_8,F_{16}`$ | Sum-rank recovery and authenticated acceptance | Distributed object stores |

The source revisions are Wirehair `faefaf03` (exporting the pure 24-function fountain C99 API in `include/wirehair/wirehair_v3.h`, together with standalone Palomar Registry snapshot `c0d3d5b7` on `palomar/wirehair-v3-bounds`), Cheetah `5bbb7446` (together with standalone Palomar Registry snapshot `f3bfa81a` on `palomar/tower-lch-shard-ec-v2`), and Lynx `c1d3107a` (together with standalone Palomar Registry snapshot `9c7256b2` on `palomar/transposed-parity-mds-v2`) [41, 42, 43]. The source catalogue in Section 12 identifies the measurement and proof artifacts.

The common execution pattern is to derive immutable coefficients from a descriptor, compile an elimination or transform plan, process independent symbol regions, and verify all applicable equations before publishing reconstructed data. The meaning of verification depends on the code. Fountain rank, RS minimum distance, array-code minor invertibility, and authenticated integrity are distinct properties.

## 3. [INV-W1] Exact-Weight Binary Precode, Permanent-Inactive Hubs, and M4RI Panels

### 3.1. The Innovation

Wirehair implements a systematic precoded fountain construction in the tradition of LT and Raptor codes [7, 8]. Let $`B_{\rm msg}`$ be the message length and let

```math
K=\left\lceil B_{\rm msg}/S\right\rceil,\qquad
 2\le K\le262144,\qquad N=K+s+h.
```

Here $`s`$ counts sparse precode checks and $`h\in\{32,48\}`$ counts heavy checks. There are $`a=N-p`$ active intermediate columns and $`p`$ permanent-inactive hub columns. For $`M`$ received packets, the complete system on intermediate symbols $`D`$ is

```math
\begin{bmatrix}G_{\rm rx}\\ H\\ A+\theta B\end{bmatrix}D
 =
 \begin{bmatrix}Y_{\rm rx}\\0\\0\end{bmatrix},
 \quad
 G_{\rm rx}\in\mathbb{F}_2^{M\times N},\quad H\in\mathbb{F}_2^{s\times N},
 \quad A,B\in\mathbb{F}_2^{h\times N}. \tag{1}
```

The systematic encoding instance uses packet identifiers $`0,\ldots,K-1`$. Once solved, a repair identifier $`i\ge K`$ selects a binary row with

```math
Y_i=\bigoplus_{j\in\operatorname{supp}(i)}D_j,\qquad
 |\operatorname{supp}(i)|=w=
 \begin{cases}6&K\le1024,\\5&K>1024.\end{cases}
```

The extension generator $`\theta`$ occurs only in the final check layer.

**Deterministic packet supports.** The standard profile word is $`\mathtt{0x574856334B303031}`$, denoting `WHV3K001`. The initial SipHash-2-4 key words are the profile and $`\mathrm{seed}+2^{32}K`$. Hash the integer ASCII domain words `WH3MSTR0` and `WH3MSTR1` to derive the master key. Under that key hash the paired domains `WH3SUPK0/1`, `WH3CHKK0/1`, and `WH3TAGK0/1` for supports, precode checks, and heavy tags, respectively. These public deterministic parameters serve graph generation.

For packet ID $`i`$, the low five bits of its first support hash choose a class by thresholds $`t_0,t_1`$ on $`[0,32)`$. Classes draw distinct active and hub coordinates separately. Their respective weights are

```math
\begin{array}{c|ccc}
K&0&1&2\\ \hline
2\ldots128 &(4,2)&(5,1)&(6,0)\\
129\ldots1024 &(2,4)&(3,3)&(6,0)\\
1025\ldots262144 &(2,3)&(3,2)&(5,0).
\end{array}
```

Let $`b=20`$ for $`w=6`$ and $`b=24`$ for $`w=5`$. Attempt $`r`$ uses the two hash counters $`i+r2^{33}`$ and $`i+r2^{33}+2^{32}`$. Extract successive $`b`$-bit draws starting at bit offset 5 of the concatenated pair. For a population of size $`L`$ and $`d`$ required elements, iterate $`j=L-d,\ldots,L-1`$. For draw $`x`$ set $`P=x(j+1)`$. Reject the attempt if

```math
P\bmod 2^b < 2^b\bmod(j+1).
```

Otherwise select $`\lfloor P/2^b\rfloor`$, substituting $`j`$ when that coordinate has already been selected. This is Floyd sampling with multiply-high rejection [19, 20]. Add $`a`$ to hub indices. Retain the original class through all 16 attempts. Exhaustion reports `WirehairV3_BadSeed`.

**Parameter schedule.** Define $`A_d(x)=d\lceil x/d\rceil`$ and $`J(x,y,z)=\lfloor xy/z\rfloor`$. The following table specifies the production bands. The entry $`m`$ is the per-axis heavy bucket count. An interval ending at a threshold includes that threshold.

| $`K`$ | $`h`$ | $`s`$ | $`p`$ | $`m`$ | $`(t_0,t_1)`$ |
| :--- | :--- | :--- | :--- | :--- | :--- |
| $`2`$–$`8`$ | 32 | $`26+2(K-2)`$ | 20 | 21 | $`(16,29)`$ |
| $`9`$–$`16`$ | 32 | 38 | 24 | 21 | $`(13,27)`$ |
| $`17`$–$`63`$ | 32 | $`\min(38,95-K)`$ | 24 | 21 | $`(10,24)`$ |
| $`64`$–$`128`$ | 32 | 32 | 24, 28, 32 at cuts 68, 96 | 21 | $`(9,23)`$ |
| $`129`$–$`256`$ | 32 | 36 through 192, then 40 | 48 | 29 | $`(13,23)`$ |
| $`257`$–$`512`$ | 48 | $`A_4(36+J(K-256,12,256))`$ | $`A_4(60+J(K-256,28,256))`$ | 31 | $`(16,24)`$ |
| $`513`$–$`1024`$ | 32 | $`A_4(64+J(K-512,8,512))`$ | $`A_4(80+J(K-512,8,512))`$ | 31 | $`(16,22)`$ |
| $`1025`$–$`2048`$ | 32 | $`A_4(72+J(K-1024,96,1024))`$ | $`A_4(128+J(K-1024,48,1024))`$ | 31 | $`(14,21)`$ |
| $`2049`$–$`4096`$ | 48 | $`A_8(\lceil96K/1024\rceil)+8\mathbf{1}_{K \gt 3840}`$ | $`A_8(180+J(K-2048,44,2048))`$ | 47 | $`(17,22)`$ |
| $`4097`$–$`16384`$ | 32 | $`A_8(408+J(K-4096,1256,12288))`$ | $`A_8(192+J(K-4096,64,12288))`$ | 47/55 | $`(17,22)`$ |
| $`16385`$–$`58368`$ | 48 | $`A_{32}(\lceil104K/1024\rceil)`$ | 256 | 80/87 | $`(17,22)`$ |
| $`58369`$–$`262144`$ | 48 | $`A_{64}(\lceil104K/1024\rceil)`$ | 256 through 131072, then 320 | 87 | $`(17,22)`$ |

The two bucket transitions occur at $`K=6145`$ and $`32769`$. The implementation switches from 16-bit `Pc16` indices to 32-bit `Pc32` indices at $`K=58369`$.

**Sparse precode.** For each intermediate column, select $`c_0`$ or $`c_0+1`$ distinct check rows. The successive base weights are $`9,7,6,5,4,2`$ with upper endpoints $`32,48,63,128,256,262144`$. The extra row is selected by the high bit of a hash word, except on $`769\le K\le2048`$, where both high bits must be one. The check stream starts at counter zero. Tiny regimes use two words per column and successive 10-bit chunks, six in the first word. The next regimes use six 10-bit or five 12-bit chunks in one word. The weight-two regime uses three 21-bit chunks, or widths $`20,21,21`$ in the two-selector-bit regime. For draw number $`d`$, map its $`b_d`$-bit chunk $`x`$ to $`\lfloor x(s-d)/2^{b_d}\rfloor`$ and skip previously selected positions in ascending order. This realizes distinct check indices with bounded work. A histogram and scatter construct compressed sparse adjacency.

**Heavy scatter.** Generate $`3m`$ successive tag pairs of $`h`$ bits from the tag counter stream. In the independent-uniform-word model, treat the pairs as independent. At $`h=32`$ one word holds a pair. At $`h=48`$ use the low 48 bits of one word for the first tag and its remaining 16 bits followed by the low 32 bits of the next word for the second. Each column selects three buckets, one on each axis. If $`S_{\rm bkt}`$ denotes this three-ones-per-column incidence matrix, then

```math
A=R_A S_{\rm bkt},\qquad B=R_B S_{\rm bkt}.
```

For $`N\le200`$, draw distinct integers in $`[0,m^3)`$ with duplicate rejection and expand in base $`m`$. Otherwise construct three Fisher–Yates permutations $`\pi_0,\pi_1,\pi_2`$ using interleaved draws, initialize a uniform base-$`m`$ counter $`(u,v,w)`$, and choose increments $`d_x,d_y,d_z`$ in $`[1,m-1]`$. Increment $`d_z`$ cyclically until $`\gcd(d_z,m)=1`$. Apply the following shears modulo $`m`$ before advancing the counter by $`d_xm^2+d_ym+d_z`$:

```math
\begin{aligned}
u_1&=u+\pi_0(v)+\pi_1(w),&
 v_1&=v+\pi_2(w)+\pi_0(u_1),\\
 w_1&=w+\pi_1(u_1)+\pi_2(v_1).
\end{aligned}
```

For $`200 \lt N\le8192`$ also compute $`u_2=u_1+\pi_2(v_1)+\pi_0(w_1)`$ and $`v_2=v_1+\pi_1(w_1)+\pi_2(u_2)`$. Use $`(u_2,v_2,w_1)`$ in this regime and $`(u_1,v_1,w_1)`$ above it. The tag stream's bounded integer draws use successive low and high 32-bit halves with multiply-high rejection.

**Inactivation and elimination.** Initialize all hubs inactive. Store each residual row's active degree and XOR of active indices together. Removing a column decrements the degree and XORs away its index. At degree one the remaining index is immediately available. Process degree-one packet rows FIFO ahead of degree-one precode rows LIFO. At a stall, use degree-two connected components maintained by disjoint-set union. Choose a root from the highest nonempty component-size bit-length bucket and inactivate one column. If no such component exists, select a minimum-active-degree row and inactivate its remaining nonpivot columns.

With $`u`$ inactive columns, $`P_0=N-u`$ peeled pivots and $`q`$ residual rows, the permuted binary system has the form

```math
\begin{bmatrix}L&F\\G&J\end{bmatrix}
 \begin{bmatrix}D_P\\D_U\end{bmatrix}
 =\begin{bmatrix}Y_P\\Y_Q\end{bmatrix},
 \qquad L\text{ unit lower triangular}.
```

Its dense residual is

```math
H_{\rm res}=J+GL^{-1}F,\qquad
 Y_{\rm res}=Y_Q+GL^{-1}Y_P. \tag{2}
```

Propagate independent bit-column slabs through $`L`$, reusing scratch. Reduce $`[H_{\rm res}\mid I_q]`$ over $`\mathbb{F}_2`$. Small systems use one-, two-, or three-word register elimination. Larger systems use the Method of Four Russians for Inversion (M4RI) [21], with 4–8 pivot rows and Gray-code tables of at most 256 binary row combinations.

### 3.2. Algorithmic Impact

Ordinary prepared repair emission reads five or six intermediate symbols and performs four or five vector XORs. Direct-form modes for very small $`K`$ use a separate generator representation. The sparse graph and three-bucket scatter have linear size in $`N`$. The dense residual depends on $`u`$ and $`q`$, so the construction does not imply an unconditional linear-time dense solve.

The symbolic slab allocation uses $`8Ns_w`$ bytes for $`s_w`$ 64-bit words per intermediate symbol. The maximum initial width is eight words where space permits and four in `Pc32`. Reusing slabs avoids an $`8N\lceil u/64\rceil`$-byte full propagation matrix.

Payload projections use $`8\times8`$ binary panels. Transpose the vertical bits from eight source rows, apply a packed binary matrix, and transpose back. AVX-512 GFNI can apply one panel to eight 64-byte rows with eight affine-byte instructions. AVX2 GFNI uses 16. Non-GFNI kernels may use pairs of 16-byte nibble tables. There are zero $`\mathbb{F}_{2^8}`$ multiplication tables for the fountain algebra. Binary combination tables and nibble implementations of binary maps remain useful.

At $`K=4096`$, $`S=1408`$, 50% source loss, one thread, and `AVX512_GFNI`, the Wirehair release CSV records cold encode-plus-emission of $`3.939236`$ GB/s, prepared batch emission of $`25.134529`$ GB/s, and full decode of $`3.823522`$ GB/s. The decoder arena is 517952 bytes and the live-memory ratio is $`1.089810`$. The row records zero hot allocations and successful verification.

### 3.3. Downstream Application(s)

An over-the-air (OTA) update publisher can compile one block plan, serve the original packets systematically, and generate additional identifiers for receivers experiencing different loss patterns. A satellite file carousel can continue broadcasting repairs until the intended reception window closes. Neither application requires the sender to maintain a separate missing-packet list for every receiver. File authentication remains an application responsibility.

### 3.4. Proved Theorems and Machine-Checked Formalizations

**Proposition 3.1 (Support and scatter invariants).** Under independent uniform draw words, conditional on a fixed support class and acceptance, each admissible pair of subsets has probability

```math
\left[\binom{a}{d_a}\binom{p}{d_p}\right]^{-1}.
```

Every production heavy scatter assigns distinct coordinate triples.

*Proof.* Multiply-high rejection gives the same number of accepted preimages for every quotient. Induction on the Floyd sampling loop establishes uniform subsets. Retries preserve the chosen class. For the scatter, the base-$`m`$ increment is a unit modulo $`m^3`$, and $`N \lt m^3`$. Each shear changes one coordinate by a function of the other two and has a modular-subtraction inverse. Duplicate rejection supplies the small-$`N`$ case. Subsequent binary tag projections can still collide. ∎

**Proposition 3.2 (Binary residual equivalence).** Let $`r=\operatorname{rank} H_{\rm res}`$ and $`f=u-r`$. Invertible row operations produce matrices $`Q_{\rm top},Q_{\rm bot},U_p`$ for which the binary system is equivalent to

```math
D_{\rm piv}=U_pD_{\rm free}+Q_{\rm top}Y_{\rm res},
 \qquad Q_{\rm bot}Y_{\rm res}=0.
```

If $`f \gt h`$, the complete coefficient matrix cannot have full column rank.

*Proof.* Forward substitution gives (2). Row reduction preserves the solution set and separates pivot, free, and consistency rows. The last $`h`$ equations can remove at most $`h`$ independent degrees of freedom. ∎

For reverse heavy-tag propagation, initialize $`T[j]=(A_{:,j},B_{:,j})`$. Visit peeled pivots in reverse order and XOR the pivot tag into every other column of the current pivot equation, including previously peeled pivots. Substitution of the pivot equation proves by backward induction that the resulting inactive tags equal the corresponding columns of the eliminated heavy checks. This avoids materializing the dense product of all heavy checks with $`L^{-1}F`$.

Declaration W17 in Section 4 formalizes the two-stage binary Schur elimination with explicit peeled-symbol heavy-row contributions across all eight payload lane fields, while Theorem 4.1 in Section 4 gives the analytical constant-read incidence bound motivating the dense heavy layer. The deterministic sparse sampler, peeling queue heuristic, and M4RI SIMD panel schedules have no separately advertised Lean declarations in `WirehairV3Bounds`.

### 3.5. Broad Parametric and Hardware Generalizations

The construction admits other active/hub partitions, bounded support weights, additional check layers, bucket dimensions, and deterministic samplers. Every variant must establish its own support distribution, rank behavior, and memory cap. A binary implementation may use scalar bitsets, SIMD shuffles, GPU warp ballots and XOR reductions, FPGA XOR networks, ASIC SRAM panels, or programmable SmartNIC and DPU datapaths. CXL-attached buffers may hold immutable plans and intermediate symbols. Over $`\operatorname{GF}(q)`$ the same Schur elimination applies with field additions and scalar coefficients, while binary XOR identities require the corresponding specialization.

*Source locations.* Wirehair `docs/math/01-fountain-model-and-precode.md`, `02-peeling-m4ri-and-panels.md`, `codec/v3/wh3_prf.cpp`, `wh3_pencil_solver.cpp`, and `test/Wh3Test.cpp`.

## 4. [INV-W2] Binary Matrix-Pencil Resolution and Compact Krylov Inversion

### 4.1. The Innovation

Let $`G_f\in\mathbb{F}_2^{N\times f}`$ be a basis for the binary nullspace after the sparse and residual stages, and write $`D=D_0+G_fz`$. The heavy equations reduce to

```math
(A_f+\theta B_f)z=b,\qquad
 A_f=AG_f,\quad B_f=BG_f,\quad
 b=(A+\theta B)D_0 . \tag{3}
```

All coefficient matrices in the reduction are binary. The main payload field is

```math
F_{64}=\mathbb{F}_2[X]/(X^{64}+X^4+X^3+X+1),\qquad
 \theta=X\bmod (X^{64}+X^4+X^3+X+1).
```

Multiplication by $`\theta`$ shifts left one bit and conditionally XORs $`\mathtt{0x1B}`$ when the old high bit was set.

**Recursive singular-$`B`$ elimination.** For a remaining pencil $`A'+XB'`$, choose a nonzero $`v\in\ker B'`$ over $`\mathbb{F}_2`$. If $`A'v=0`$, the pencil has a common null direction. Otherwise replace column $`j`$ of the identity by $`v`$, choosing $`v_j=1`$, to form an invertible substitution $`V`$. Clear $`A'v`$ to a single unit entry by binary row additions $`E`$. Column $`j`$ of $`EB'V`$ is zero and column $`j`$ of $`EA'V`$ is a unit vector. Record the pivot equation and remove its row and column. Repeat until the remaining $`B_c`$ has full column rank $`m_c`$. The schedule stores pivot and elimination masks, basis substitutions, and the upper coefficients needed for reverse substitution.

Compute a binary left inverse $`L_cB_c=I_{m_c}`$ and set

```math
T=L_cA_c,\qquad y=L_cb_c,\qquad
 (T+\theta I)z_c=y.
```

When the original system is rectangular the candidate must also satisfy every unused original equation.

**Krylov chain compilation.** Choose an unoccupied standard basis direction, append its successive images under $`T`$, and sift them against the current binary echelon basis. Stop that chain at the first dependence. Repeat until the basis $`W`$ spans $`\mathbb{F}_2^{m_c}`$. Then $`W^{-1}TW`$ is block upper triangular with companion diagonal blocks. The final column of each chain records its dependence on both its own chain and previous chains. A chain of length $`L`$ has monic polynomial

```math
p(X)=X^L+\sum_{j=0}^{L-1}c_jX^j.
```

For its transformed right-hand side $`y_0,\ldots,y_{L-1}`$, execute

```math
\begin{align}
t&=\sum_{j=0}^{L-1}\theta^jy_j,\qquad
 x_{L-1}=t\,p(\theta)^{-1}, \\
x_j&=y_{j+1}+\theta x_{j+1}+c_{j+1}x_{L-1},
 \qquad j=L-2,\ldots,0. \tag{4}
\end{align}
```

Process chains in reverse order, XORing the final coordinate of each solved chain into earlier right-hand sides according to its dependency mask. Recover $`z_c=Wx`$ and reverse the singular-direction eliminations. Precompute chain reciprocals using singleton constants and batched inversion of the remaining polynomial masks.

### 4.2. Algorithmic Impact

A dense inverse application at $`h=48`$ requires $`48^2=2304`$ field products per scalar lane. Equation (4) requires one general vector-scalar product per companion chain, with the remaining field operations implemented by shifts and XORs. For $`c`$ chains, a 64-byte strip comprises $`8c`$ scalar products. The deterministic bounds are $`0\le c\le m_c\le f\le48`$. The compact 48-row strip state occupies 3072 bytes. Executing $`2\sum_i d_i=2(m_c-c)`$ companion shifts together with $`b`$ deflation-replay shifts requires $`2(m_c-c)+b\le2(h-1)\le94`$ logical single-bit shifts.

For a uniform random binary transition matrix of dimension $`m_c`$, the dimension-exposure model gives the probability-generating polynomial

```math
\mathbb{E}[z^c]=
 \prod_{j=0}^{m_c-1}(1-2^{-j}+2^{-j}z).
```

Indeed, after exposing a fresh independent vector, its image under a uniform linear map is uniform conditional on the previous images. The probability of falling inside the current span is $`2^{-j}`$ when its codimension is $`j`$. Hence $`\mathbb{E}[c]=2-2^{1-m_c}`$, which rounds to $`2.00`$ at both $`m_c=32`$ and $`48`$. Summing coefficients through degree three gives approximately $`96.13\%`$. These are random-matrix statistics, not a worst-case guarantee for the structured production graph.

**Exact-$`K`$ failure model.** Let $`\pi_i`$ be the initial class probabilities from the five-bit selector and let $`\Omega_i=\binom{a}{d_{i,a}}\binom{p}{d_{i,p}}`$. For $`n_{\rm rep}`$ received repair packets the implementation's four-term model is

```math
\widehat P=
 \binom{n_{\rm rep}}2\sum_i\frac{\pi_i^2}{\Omega_i}
 +s\left(1-\frac{\bar c}{s}\right)^N
 +(h-1.61)2^{-h}+2^{h-(3m-2)} , \tag{5}
```

where $`\bar c=c_0+0.25`$ in the biased band and $`c_0+0.50`$ elsewhere. The terms represent duplicate repair supports, empty precode rows, a random-square-pencil approximation, and projected bucket-rank deficiency.

Evaluating the production schedule across all 262143 admissible $`K`$ values with $`n_{\rm rep}=K`$ gives a maximum $`7.8090791449\times10^{-7}`$ at $`K=192`$, hence $`\widehat P\le7.81\times10^{-7}`$. This bound applies to the specified model. Higher-order sparse dependencies and inactive-core capacity failures require separate analysis.

Byte-field ($`\mathbb{F}_{2^8}`$) fountain codes typically require an extra repair packet in roughly $`0.4\%`$ of exact-$`K`$ trials (matching the $`2^{-8}\approx 0.39\%`$ rank-deficit heuristic for a random $`\mathbb{F}_{2^8}`$ dense core; RFC 6330 §5.8 separately specifies a theoretical $`\le1\%`$ failure ceiling at exact $`K'`$ under independent uniform encoding-symbol-ID selection [10]). By contrast, the Wirehair mathematical report records 33 exact-$`K`$ recovery misses across $`150{,}000{,}000`$ Monte Carlo trials ($`\approx 0.000022\%`$, $`2.20\times10^{-7}`$, or roughly one in $`4.5`$ million) and zero systematic encoder `WirehairV3_BadSeed` outcomes across the exhaustive seed-zero sweep of all 262143 supported block counts. In the separate deterministic RFC 6330 shootout (`results/wh3_vs_raptorq_9980x.csv` and deterministic exact-$`K`$ recovery sweep), Wirehair recorded $`0/1{,}080`$ exact-$`K`$ recovery misses, whereas `cberner/raptorq` and `nanorq` each independently recorded $`3/1{,}065`$ ($`0.28\%`$) misses. Across `results/wh3_vs_raptorq_9980x.csv` ($`K=64`$–$`56{,}403`$), Wirehair outperformed both baselines on every shared full-decode comparison and on every cell of the $`S=1408`$ B, $`50\%`$ loss sweep (for example, $`4.1370`$ GB/s cold encode and $`3.4448`$ GB/s full decode versus `nanorq`'s $`3.4620`$ and $`3.3712`$ GB/s at $`K=64`$, $`S=1408`$ B, $`50\%`$ loss, reaching $`2.0\times`$–$`4.6\times`$ faster full decode across $`K=1024`$–$`56{,}403`$), with a single cold-encode exception across the complete shootout matrix at $`K=256`$, $`S=65472`$ B, $`99\%`$ loss ($`2.7488`$ GB/s for Wirehair versus $`2.8832`$ GB/s for `nanorq`), while holding live decoder memory to $`1.08\times`$–$`1.13\times`$ of the source block for $`K\ge1024`$ at $`S=1408`$ B ($`1.00\times`$–$`1.04\times`$ at $`S=65472`$ B, the largest 64-byte-aligned symbol below RFC 6330 §3.3.2's 16-bit $`T\le65535`$ limit). The release throughput CSV is a separate experiment; the aggregate Monte Carlo and seed-sweep figures are reported results without per-trial rows in that CSV.

### 4.3. Downstream Application(s)

A $`64`$ MiB checkpoint can use $`K=1024`$ and $`S=65536`$ bytes. Independent workers may supply distinct packet IDs to a fan-in receiver, provided they share the same source block, descriptor, and encoding convention. With 50% simulated source loss the release CSV records one-thread cold encode and full decode of $`3.108062`$ and $`3.282677`$ GB/s, respectively. With eight threads the corresponding values are $`11.710264`$ and $`10.937002`$ GB/s. The one-thread decoder memory ratio is $`1.036642`$. A reliable rateless multicast receiver can request subsequent repairs upon rank deficiency.

### 4.4. Proved Theorems and Machine-Checked Formalizations

**Theorem 4.1 (Constant-read rateless ceiling).** Let $`K\ge1`$, $`M\ge K-1`$, and suppose an encoder stores $`M`$ packet-sized cells. Each of $`R`$ repair maps reads at most $`d`$ predetermined cells. If every $`(K+t)`$-subset of repairs uniquely determines the $`K`$ inputs, then

```math
R\binom{K-1}{d}\le(K+t-1)\binom{M}{d}.
```

The theorem applies to linear encoders over a field and, in its finite-alphabet form, to arbitrary encoders and repair maps over an alphabet of cardinality greater than one.

*Proof.* For $`d\le K-1`$, enlarge each support to $`d`$ cells. Any $`K-1`$ cells can support at most $`K+t-1`$ repairs, since their contents cannot injectively represent all $`K`$ inputs. Count incidences between repairs and $`(K-1)`$-subsets containing their enlarged supports. The resulting inequality is $`R\binom{M-d}{K-1-d}\le(K+t-1)\binom{M}{K-1}`$. Simplification gives the result. The remaining case has zero left binomial coefficient. (A machine-checked formalization of Theorem 4.1 resides in the companion streaming proof package of Paper 2 outside this paper's 72-declaration inventory.) ∎

**Theorem 4.2 (Pencil nonvanishing and recovery).** Let $`A,B`$ be $`r\times f`$ matrices over $`F`$, and let $`\theta`$ have minimal polynomial degree $`D \gt f`$ over $`F`$. Then $`A+\theta B`$ has full column rank $`f`$ over the extension $`F(\theta)`$ if and only if $`r\ge f`$ and $`A+XB`$ has a nonzero $`f\times f`$ minor in $`F[X]`$ using all $`f`$ columns. In particular, $`\det(T+\theta I_f)\ne0`$ for every $`T\in F^{f\times f}`$.

*Proof.* If $`r \lt f`$, neither $`A+\theta B`$ nor $`A+XB`$ can have $`f`$ independent columns or an $`f\times f`$ minor. For $`r\ge f`$, any $`f\times f`$ minor using all $`f`$ columns is a polynomial in $`F[X]`$ of degree at most $`f`$. Evaluation at $`\theta`$ cannot annihilate a nonzero polynomial of degree strictly below $`D`$; conversely, if every $`f\times f`$ minor of $`A+XB`$ vanishes in $`F[X]`$, every $`f\times f`$ minor of $`A+\theta B`$ vanishes in $`F(\theta)`$. The polynomial $`\det(T+XI_f)`$ is monic of degree $`f`$. Singular-$`B`$ elimination uses invertible changes of coordinates followed by elimination of a unit pivot. For a companion block, multiplying row $`j`$ by $`\theta^j`$ and summing cancels all interior coordinates, leaving $`p(\theta)x_{L-1}=t`$. This proves (4). ∎

Consequently, a binary nullspace basis $`G_f`$ lifts to a basis over the extension. The joint homogeneous kernel of (1) is trivial precisely when the reduced pencil has full column rank. At $`M=K`$ the binary nullity is at least $`h`$, so full recovery requires $`f=h`$ and a nonzero pencil determinant. An existing consistent solution is then unique. Practical completion also requires the configured solver capacity.

**Complete WirehairV3Bounds declaration inventory.** The following 18 names are relative to namespace `WirehairV3Bounds` in `proofs/wirehair_v3_bounds/`. Entries W01–W06 reside in `BinaryPencilSeparation.lean`, W07–W12 in `KrylovCompanion.lean`, W13–W14 in `RabinCert.lean`, and W15–W18 in `UnpaddedTailFields.lean`.

**W01** `binary_pencil_schwartz_zippel_root_bound` For $`A,B\in\mathbb{F}_2^{f\times f}`$ with $`\det(A+XB)\ne0`$ and finite extension $`L/\mathbb{F}_2`$, proves $`\deg\det(A+XB)\le f`$ and that at most $`\deg\det(A+XB)\le f`$ evaluation points $`\alpha\in L`$ make $`A+\alpha B`$ singular.

**W02** `binary_pencil_bad_irreducible_moduli_bound` Under $`\det(A+XB)\ne0`$ and $`m\ge1`$, proves $`\det(A+\theta_p B)=0\iff p\mid\det(A+XB)`$ for $`\theta_p=X\bmod p`$, bounding any finite set $`S`$ of bad monic degree-$`m`$ irreducibles by $`m|S|\le\deg\det(A+XB)`$ and $`|S|\le\lfloor f/m\rfloor`$ ($`S=\emptyset`$ when $`f \lt m`$).

**W03** `rectangular_binary_pencil_full_col_rank_iff_of_deg_gt` For $`A,B\in\mathbb{F}_2^{h\times f}`$ and a root $`\theta`$ of irreducible $`p\in\mathbb{F}_2[X]`$ with $`\deg p \gt f`$, proves $`A+\theta B`$ is column-injective iff $`A+XB`$ has a nonzero $`f\times f`$ minor in $`\mathbb{F}_2[X]`$ using all $`f`$ columns ($`f\le h`$).

**W04** `binary_pencil_small_field_collapse_and_tight_moduli` For $`m\ge1`$ and any set $`S`$ of $`|S|\le\lfloor H/m\rfloor`$ monic degree-$`m`$ irreducibles, constructs an $`H\times H`$ binary pencil with $`\det(A+XB)=\prod_{p\in S}p\ne0`$ collapsing over $`\mathbb{F}_2[X]/(p)`$ for every $`p\in S`$ yet invertible over every degree-$`\gt m`$ irreducible modulus (attaining $`\lfloor H/m\rfloor`$ whenever enough degree-$`m`$ irreducibles exist).

**W05** `gf256_0x11D_vs_gf2_64_0x1B_concrete_separation` At $`H\in\{32,48\}`$, kernel-certifies irreducibility of $`X^8+X^4+X^3+X^2+1`$ ($`\mathtt{0x11D}`$, degree 8) and $`X^{64}+X^4+X^3+X+1`$ (low-byte mask $`\mathtt{0x1B}`$, degree 64), minor-to-$`F_{64}`$ rank equivalence for $`f\le H`$, and an explicit full-$`\mathbb{F}_2[X]`$-rank $`H\times H`$ binary pencil singular over $`F_8`$ yet invertible over $`F_{64}`$.

**W06** `frobenius_orbit_binary_pencil_invariance_and_nonsingularity` Proves $`\det(A+\theta^{2^k}B)=(\det(A+\theta B))^{2^k}`$ for all $`k\ge0`$, giving simultaneous nonsingularity across the Frobenius orbit when $`\det(A+XB)\ne0`$ and the orbit size exceeds $`f`$.

**W07** `singular_B_binary_deflation_step` One-step binary deflation for $`v\in\ker B`$ with $`v_q=1`$: if $`Av=0`$, then $`v`$ is a common nonzero nullvector of $`A+\theta B`$ over every nontrivial $`\mathbb{F}_2`$-algebra; if $`(Av)_p=1`$, involutions $`V^2=I_f`$ and $`E^2=I_h`$ bijectively decouple $`(A+\theta B)x=y`$ into an $`(h-1)\times(f-1)`$ sub-pencil plus row-$`p`$ back-substitution.

**W08** `companion_pencil_det_eq_aeval` For companion matrix $`C\in\mathbb{F}_2^{(L+1)\times(L+1)}`$ with recurrence $`c`$, proves $`p(X)`$ is monic of degree $`L+1`$, $`\det(C+XI_{L+1})=p(X)`$, and $`\det(C+\theta I_{L+1})=p(\theta)`$.

**W09** `companion_horner_one_mul_solve_iff` Equates $`(C+\theta I_{L+1})x=y`$ with $`p(\theta)x_L=\sum_{j=0}^L\theta^j y_j`$ and the backward recurrence (4), yielding the unique one-multiply solution whenever $`p(\theta)p_{\rm inv}=1`$.

**W10** `cyclic_krylov_orbit_minimal_companion` For any $`T\in\mathbb{F}_2^{m\times m}`$ and nonzero $`v\in\mathbb{F}_2^m\setminus\{0\}`$, constructs a closed independent Krylov sequence $`(v,Tv,\ldots,T^Lv)`$ with unique recurrence coefficients $`c`$ at that length, proving $`L+1\le\deg\min_{\mathbb{F}_2}(T)\le m`$, companion action equivalence, and $`p_v\mid\min_{\mathbb{F}_2}(T),\chi_T`$.

**W11** `upper_companion_chain_decomposition_bounds_and_det` For a supplied $`c`$-chain upper block-triangular companion matrix $`U`$ of dimension $`m_c=\sum_i(d_i+1)`$, proves $`c\le m_c`$, shift-budget identity $`2\sum_i d_i+2c=2m_c`$ (with $`2\sum_i d_i=2(m_c-c)`$ executed companion shifts), $`1\le\deg p_i\le m_c`$, and $`\det(U+\theta I)=\det(T+\theta I_{m_c})=\prod_i p_i(\theta)`$ for any $`T`$ given as $`\operatorname{GL}_{m_c}(\mathbb{F}_2)`$-similar to $`U`$.

**W12** `multi_chain_reverse_backsubstitution_equivalence` Under $`p_i(\theta)p_{{\rm inv},i}=1`$ for every chain of $`U`$, proves unique solvability of $`(U+\theta I)x=y`$ via reverse-order one-multiply companion solves with final-column XOR updates into earlier chains.

**W13** `rabin_irreducibility_criterion_f2` For monic $`g\in\mathbb{F}_2[X]`$ of degree $`n=\deg g\ge1`$, proves that $`g\mid(X^{2^n}+X)`$ and $`\gcd(g,X^{2^{n/q}}+X)=1`$ for every prime divisor $`q\mid n`$ imply irreducibility of $`g`$ over $`\mathbb{F}_2`$.

**W14** `wh3_all_eight_extension_polys_irreducible` Kernel-certified irreducibility (via `BitVec 256` Frobenius and Bezout witnesses without `native_decide`) of all eight production moduli $`g_{8t}`$ for $`t\in\{7,\ldots,14\}`$.

**W15** `unpadded_tail_partition_complete_and_bounded` Proves existence of an exact zero-padding decomposition $`S=8\ell+t`$ with $`t\in\{0\}\cup\{7,9,10,11,12,13,14\}`$ for all $`S\ge7`$, satisfying $`48 \lt 56\le8t\le112`$ whenever $`t\ne0`$.

**W16** `s_tail_krylov_schedule_invariance_and_rank_equivalence` For $`t\in\{7,9,\ldots,14\}`$ and $`f\le h\le48`$, proves column-rank equivalence between $`\mathbb{F}_2[X]/(g_{8t})`$ and $`F_{64}`$, nonvanishing and Fermat inversion $`p(\theta_t)^{2^{8t}-2}`$ for every monic $`p\in\mathbb{F}_2[X]`$ of degree $`\deg p\le h`$, field cardinality $`2^{8t}`$, and at most $`f`$ singular roots when $`\det(A_{\rm sq}+XB_{\rm sq})\ne0`$.

**W17** `two_stage_schur_pencil_unique_recovery_iff` Across all eight lane widths ($`t\in\{7,\ldots,14\}`$, $`f\le h\le48`$) with explicit peeled-symbol heavy-row contribution $`z_{\rm peel}`$, proves two-stage Schur-elimination equivalence and, under full polynomial column rank of the reduced pencil ($`A_f+XB_f`$), at most one solution for every right-hand side; if additionally $`f=h`$, every right-hand side admits a unique solution ($`\exists!`$).

**W18** `nonvacuous_wirehair_v3_end_to_end_witness` Constructive multi-pillar ground witness bundle covering MTU lengths $`S\in[1407,1414]`$, $`H=48`$ collapse over $`F_8`$ versus survival across all eight lane fields, nontrivial $`2\times2`$ singular-$`B'`$ deflation ($`V\ne I_2`$, $`E\ne I_2`$), and a coupled two-chain Krylov solve over $`F_{64}`$.

The package formalizes the algebraic rank separation, deflation steps, supplied upper-companion chain recurrences, kernel-checked Rabin certificates, and two-stage Schur reduction across all eight lane fields. Imperative sparse-graph sampling, M4RI echelon-sifter loop termination, and probabilistic failure-rate bounds for random packet-ID sets remain separate from the Lean proof surface.

### 4.5. Broad Parametric and Hardware Generalizations

Replace $`\mathbb{F}_2`$ by $`\operatorname{GF}(q)`$ and $`\theta`$ by an element of degree $`D \gt f`$ over that field. Binary masks become base-field matrices, and companion recurrence signs follow the selected characteristic. For entries of polynomial degree at most $`e`$, the sufficient nonvanishing criterion becomes $`ef \lt D`$. Multivariate substitutions require their own degree or independence argument.

The binary implementation can employ carry-less CPU multiplication, ARM polynomial multiplication, vector affine maps for fixed multipliers, GPU carry-less arithmetic, or FPGA and ASIC recurrence networks. Compiled chain descriptors can reside in DPU SRAM or CXL-accessible immutable memory. Parallel implementations must preserve the chain dependency order.

*Source locations.* Wirehair `docs/math/03-binary-pencil-and-krylov.md`, `codec/v3/wh3_pencil_solver.cpp`, `test/Wh3Test.cpp` function `compute_exact_p_lb`, and `proofs/wirehair_v3_bounds/`.

## 5. [INV-W3] Exact Unpadded Arbitrary-Tail Packet Coding

### 5.1. The Innovation

The admitted nominal packet interval is $`7\le S\le67108864`$ bytes. Write $`S=8\ell+t`$ with

```math
t=\begin{cases}
 0&S\bmod8=0,\\
 7&S\bmod8=7,\\
 8+(S\bmod8)&1\le S\bmod8\le6.
 \end{cases} \tag{6}
```

The last case borrows an eight-byte lane. Every nonempty tail then has binary degree greater than the maximum heavy dimension. The main lanes use $`F_{64}`$, and a tail uses $`\mathbb{F}_2[X]/(X^{8t}+g_t)`$ with the following low coefficient masks. Bit $`j`$ of a mask is the coefficient of $`X^j`$.

| Bytes | Degree | Mask | Bytes | Degree | Mask |
| :--- | :--- | :--- | :--- | :--- | :--- |
| 7 | 56 | $`\mathtt{0x95}`$ | 11 | 88 | $`\mathtt{0x3F}`$ |
| 8 (main) | 64 | $`\mathtt{0x1B}`$ | 12 | 96 | $`\mathtt{0x6F}`$ |
| 9 | 72 | $`\mathtt{0x5F}`$ | 13 | 104 | $`\mathtt{0x1B}`$ |
| 10 | 80 | $`\mathtt{0xAF}`$ | 14 | 112 | $`\mathtt{0x39}`$ |

The coefficient order is least-significant-bit first. A tail element occupies two 64-bit words internally. The same binary peeling, heavy-tag, deflation, and companion descriptions operate on each field. Only extension multiplication, reduction, and polynomial reciprocal values change.

**Wire convention.** The 32-byte serialized descriptor has the following byte layout. Numeric entries are little-endian.

| Offsets | Representation | Meaning |
| :--- | :--- | :--- |
| 0–3 | Four bytes | ASCII `WHV3` |
| 4–7 | Unsigned 32-bit | Encoding version 1 |
| 8–15 | Unsigned 64-bit | Profile ID $`\mathtt{0x574856334B303031}`$ |
| 16–23 | Unsigned 64-bit | Message length $`B_{\rm msg}`$ |
| 24–27 | Unsigned 32-bit | Nominal packet length $`S`$ |
| 28–31 | Unsigned 32-bit | Seed |

A transport supplies a 32-bit packet ID and its payload. Systematic IDs below $`K-1`$ and all repair IDs have length $`S`$. The final systematic payload has exact length $`S_f=B_{\rm msg}-(K-1)S\in[1,S]`$. Its missing bytes are extended by zero internally. No zero-extension bytes are transmitted. A caller-owned in-place decoder output area must accommodate $`KS`$ bytes during staging.

**Interoperability example.** The reference vector with $`(K,S,B_{\rm msg},\mathrm{seed})=(2,7,14,0)`$ uses message byte $`j`$ equal to $`(131j+17K+S)\bmod256`$. Repair IDs 2, 3, and 101 respectively produce hexadecimal payloads `46e5d90b719237`, `9046becc75fbdc`, and `2c31ac61c780f1`. The $`(4,31,112,0)`$ vector has a 19-byte final systematic packet.

### 5.2. Algorithmic Impact

For the strip-major intermediate table the payload storage is

```math
64N\left\lceil\ell/8\right\rceil+
 16N\mathbf{1}_{t>0}\quad\text{bytes}. \tag{7}
```

The tail adds one internal 16-byte slot per intermediate symbol when present. Certain small-block direct-form modes avoid this table. An external synchronous parallel executor supplies up to 63 workers. Main strips are independent and the tail follows them. At $`S=1408`$, there are 22 main strips. The documented worker-stack audit uses a 12288-byte ceiling.

The receiver compiles in scratch, prevalidates redundant binary and heavy equations when applicable, then relocates slots and executes reconstruction. Rank deficiency returns `WirehairV3_NeedMore`. An inconsistent checked residual returns `WirehairV3_InvalidInput` before output mutation. The all-systematic shortcut and square nonsingular systems do not supply independent corruption detection.

The one-thread $`K=1024`$, $`S=65536`$ benchmark of Section 4 records a 2459008-byte decoder arena. The eight-thread row records 4600448 bytes. These aligned-size measurements characterize strip execution. They do not measure every tail width.

### 5.3. Downstream Application(s)

An OTA distributor can select packet lengths compatible with different encapsulation overheads and maximum transmission units (MTUs). Telemetry gateways can preserve exact frame payload sizes. A storage-transfer implementation can process large blocks in parallel without introducing an additional partial-symbol packet or serializing the entire payload through a final-byte codec.

### 5.4. Proved Theorems and Machine-Checked Formalizations

**Theorem 5.1 (Tail rank invariance).** For the fields of (6), every compiled binary pencil with $`f\le h\le48`$ has the same full-column-rank predicate on the main and tail lanes. Every companion polynomial generated after successful deflation is invertible at each lane generator.

*Proof.* The seven tail degrees and the main degree satisfy $`8t\ge56 \gt 48`$ for nonempty tails and $`64 \gt 48`$ for the main field. Each listed modulus is irreducible. This can be verified by $`X^{2^\delta}\equiv X\bmod g`$ and $`\gcd(X^{2^{\delta/p}}-X,g)=1`$ for every prime divisor $`p`$ of degree $`\delta`$ [22]. Every maximal minor has degree at most $`f`$ and every companion polynomial is monic of degree at most $`h`$. Theorem 4.2 therefore gives identical nonvanishing predicates. Binary coordinate operations are unchanged. ∎

Declarations W13–W17 in Section 4 machine-check Rabin's criterion over $`\mathbb{F}_2[X]`$, kernel-certified irreducibility of all eight moduli in (6), the zero-padding tail decomposition for $`S\ge7`$, algebraic rank and Fermat-inverse invariance across all seven tail fields, and two-stage Schur elimination across all eight lane widths. Byte serialization order and the multi-worker parallel transaction protocol remain separate C++ implementation obligations. Corruption in one lane can invalidate its residual even when another lane passes.

### 5.5. Broad Parametric and Hardware Generalizations

A general framing scheme can partition a payload into extension elements of unequal degrees, provided every degree strictly exceeds the relevant polynomial-minor bound. One may borrow more than one ordinary lane, change the bit order by an agreed basis map, or schedule multiple residual elements. A negotiated profile must identify every modulus and partition rule.

Scalar and SIMD implementations may combine variable-width shifts with fixed-width carry-less products. GPUs can dedicate separate warps to the last element. FPGA, ASIC, SmartNIC, and DPU pipelines can implement several reduction polynomials behind a common binary control path. Disjoint CXL-resident output ranges permit independent strip execution with an explicit publication barrier.

*Source locations.* Wirehair `include/wirehair/wirehair_v3.h`, `docs/math/04-unpadded-tail-and-parallel.md`, `codec/v3/wh3_internal.hpp`, `wh3_c_api.cpp`, and `test/vectors/wirehair_v3_reference_vectors.json`.

## 6. [INV-C1] Subfield-Collapsed Tower-LCH MDS Transforms and Spectral Cauchy Recovery

### 6.1. The Innovation

Cheetah combines systematic RS evaluation [23], the additive Fourier transform of Cantor and subsequent constructions [25, 26], the Lin–Chung–Han (LCH) novel polynomial basis [27], and specialized erasure interpolation [28]. Its admitted total shard count extends to $`2^{24}`$.

**Tower and evaluation basis.** Use the byte representation

```math
F_8=\mathbb{F}_2[x]/(x^8+x^4+x^3+x^2+1)
```

and the two extensions

```math
\begin{align}
F_{16}&=F_8[u]/(u^2+u+\alpha),&
 \alpha&=\mathtt{0x20}, \\
F_{32}&=F_{16}[v]/(v^2+v+\beta),&
 \beta&=\alpha u=\mathtt{0x2000}. \tag{8}
\end{align}
```

Let $`e_0,\ldots,e_7`$ be the byte Cantor basis with hexadecimal entries

```math
(01,\mathrm{D7},\mathrm{4E},\mathrm{0A},
   \mathrm{C5},48,09,\mathrm{FA}).
```

The `PhiLCH16` basis consists of $`e_j,ue_j`$ in successive eight-element groups. The `PhiLCH32` evaluation basis adds $`ve_j`$ as a third group. Its 24-dimensional span $`W_{24}`$ is a proper subspace of the ambient 32-dimensional binary field.

For ordered basis elements $`b_i`$ define

```math
V_j=\operatorname{span}_{\mathbb{F}_2}\{b_0,\ldots,b_{j-1}\},\quad
 s_j(X)=\prod_{z\in V_j}(X-z),\quad
 \rho_j=s_j(b_j),\quad \kappa_j=s_j'(X).
```

Starting with $`s_0=X`$, the recurrence is

```math
s_{j+1}=s_j(s_j+\rho_j),\qquad
 \kappa_{j+1}=\rho_j\kappa_j.
```

The normalized novel basis is $`\bar X_k=\prod_{j:k_j=1}(s_j/\rho_j)`$ for binary digits $`k_j`$. Its degree is $`k`$. Both tower evaluation bases have $`\rho_j=\kappa_j=1`$ throughout the active stages.

On a coset with origin $`c`$, a forward butterfly with $`w=s_j(c)/\rho_j`$ maps

```math
(x,y)\longmapsto (x+wy,\ x+(w+1)y). \tag{9}
```

The inverse recovers $`y`$ by summing the outputs and then recovers $`x`$ by adding $`wy`$ to the first output. Forward stages descend in $`j`$, inverse stages ascend. With unit derivative normalization,

```math
\frac{d}{dX}\sum_k a_k\bar X_k
 =\sum_k a_k\sum_{j:k_j=1}\bar X_{k-2^j}.
```

Thus formal differentiation requires only XOR accumulation.

**Normalized Cauchy repair.** For distinct parity labels $`x_r`$, data labels $`y_j`$, disjoint label sets, $`y_0=0`$, and nonzero $`x_r`$, use

```math
C'_{rj}=\frac{x_r(x_0+y_j)}{x_0(x_r+y_j)}. \tag{10}
```

Both the first row and the first column consist of ones. Let $`\mathcal J`$ contain $`e`$ missing data coordinates and $`\mathcal R`$ contain $`e`$ usable parity rows. Set

```math
A(X)=\prod_{r\in\mathcal R}(X+x_r),\qquad
 B(X)=\prod_{j\in\mathcal J}(X+y_j).
```

For missing $`j_v`$, selected row $`r_u`$, and surviving data $`s`$, form

```math
\begin{aligned}
a_v&=\frac{A(y_{j_v})}{(x_0+y_{j_v})B'(y_{j_v})},&
 b_u&=\frac{x_0B(x_{r_u})}{x_{r_u}A'(x_{r_u})},\\
 d_s&=(x_0+y_s)\frac{B(y_s)}{A(y_s)}.
\end{aligned}
```

Schechter inversion and merged repair [24] give

```math
(C'_{\mathcal R,\mathcal J})^{-1}_{vu}
 =\frac{a_vb_u}{x_{r_u}+y_{j_v}},\qquad
 M_{vs}=\frac{a_vd_s}{y_s+y_{j_v}}. \tag{11}
```

The missing data equal the inverse-weighted received parity plus the merged contributions from surviving data. This permits a single payload pass after coefficient preparation.

**High-rate layout and Algorithm 5.** For $`R\le K`$, take $`T=2^t=\operatorname{nextpow2}(R)`$ and parent size $`N_p=2^n=\min(C,\operatorname{nextpow2}(T+K))`$ for the selected evaluation capacity $`C`$. Assign parity to $`[0,R)`$ and bulk data to $`[T,T+K_b)`$ where $`K_b=\min(K,N_p-T)`$. With no spillover, shorten the unused bulk positions to zero and puncture $`[R,T)`$. Otherwise place the remaining data in $`[R,R+K-K_b)`$ and shorten the residual gap. The parent polynomial degree is below $`N_p-T`$ in the former case and below $`N_p-R`$ in the latter.

Let $`\omega_i=\gamma+\sum_j i_jb_j`$. Let $`\mathcal E`$ contain the actual erasures together with the punctured positions and set $`\Lambda(X)=\prod_{i\in\mathcal E}(X-\omega_i)`$. In the zero-spillover case $`|\mathcal E|\le T`$, and in the spillover case $`|\mathcal E|\le R`$. For each bulk block $`b \gt 0`$, interpolate its received values with erased positions zeroed. Compute

```math
\begin{align}
h&=\sum_{b>0}\operatorname{IFFT}_b(\tilde f_b),&
 h_0&=\operatorname{FFT}_0(h), \\
z&=\operatorname{IFFT}_0\big((\tilde f_0+h_0)\Lambda|_{B_0}\big). \tag{12}
\end{align}
```

Here $`B_0=\gamma+V_t`$. The product is zero at locator roots. No virtual erasures are introduced to force $`|\mathcal E|=T`$. Recover an erased point $`x=\omega_i`$ in bulk block $`b \gt 0`$ or in Block 0, respectively, by

```math
P(x)=
 \begin{cases}
 \displaystyle
 \frac{\kappa_t z(x)}
 {s_t(\omega_{bT}+\gamma)\Lambda'(x)}
      &x\notin B_0,\\[5pt]
 \displaystyle h_0[i]+\frac{z'(x)}{\Lambda'(x)}
      &x\in B_0.
 \end{cases} \tag{13}
```

The low-rate dual uses $`T=\operatorname{nextpow2}(K)`$ and places the data in Block 0. A clean bulk parity block permits direct interpolation. Otherwise the derivative of the Block-0 interpolant and weighted bulk interpolants supply the dual Algorithm 4 recovery identity.

**Transposed spectral Cauchy recovery.** Let $`x_0,\ldots,x_{b-1}`$ now denote target coordinates, and $`O\subseteq\Omega`$ usable observation coordinates, disjoint from the targets, with $`b\le |O|`$. Suppose the vanishing polynomial of $`\Omega`$ has derivative one. Define

```math
P_*(X)=\prod_i(X+x_i),\quad
 D(X)=\prod_{u\in O}(X+u),\quad
 C(X)=\prod_{w\in\Omega\setminus O}(X+w).
```

For scaled-Cauchy residuals $`R_u=\sum_i f_i E_i/(u+x_i)`$ define the transposed operator

```math
(U^\top\eta)_i=\sum_{u\in O}\eta_u\frac{P_*(u)}{u+x_i}.
```

Then

```math
\begin{align}
P_*'(x_i)f_iE_i
 &=D(x_i)\big(U^\top(R_u C(u))_{u\in O}\big)_i, \\
\big((U^\top\eta^{(0)})_i\big)^2
 &=P_*'(x_i)/D(x_i),&
 (\eta^{(0)}_u)^2&=C(u)/P_*(u). \tag{14}
\end{align}
```

The first equation accommodates targets within the complement $`\Omega\setminus O`$ without division by $`C(x_i)`$. The second provides derivative normalization from one additional column. A product tree propagates observation functionals toward leaves by multiplying by the opposite child's polynomial and applying the appropriate transposed shift/interpolation map.

**Coupled projections.** On a binary vector space $`V`$ of size $`R_0`$, let $`W,U`$ be subspaces, with projections $`L_W,L_U`$ given by their vanishing polynomials. Powers below $`q=R_0/|W|`$ and $`p=R_0/|U|`$ span their respective coset-invariant function spaces. After partitioning a coupled check matrix into blocks with invertible leading $`q\times q`$ block $`A`$, the remaining rank is

```math
\operatorname{rank}\begin{bmatrix}A&B\\H&J\end{bmatrix}
 =q+\operatorname{rank}(J+HA^{-1}B).
```

The available additional dimension is bounded by the overlap of the two invariant spaces, as proved below.

### 6.2. Algorithmic Impact

A length-$`2^n`$ transform has $`n2^{n-1}`$ radix-two butterflies. On the 24-dimensional domain, eight stages use byte-subfield twiddles, eight use quadratic-subfield twiddles, and eight require the full quartic field. The documented generic Karatsuba cost model gives $`0.50`$, $`0.75`$, and $`1.125`$ byte multiplications per payload byte per stage in those respective regions. Constant multipliers, fused butterflies, and deferred shears change the instruction count.

A quadratic packet contains 32 low bytes followed by 32 high bytes. A quartic packet contains four successive 32-byte planes. A coefficient in a proper subfield acts independently on the corresponding extension components. Direct GFNI multiplication matrices or nibble shuffles implement the base-field maps. A deferred inverse shear follows from

```math
B^{-1}(w+h)=
 \begin{bmatrix}1&h\\0&1\end{bmatrix}B^{-1}(w).
```

Shears on distinct tensor dimensions commute, permitting common high components to be applied after block accumulation.

The following `full_range_16m.csv` rows use `AVX512_GFNI`, code rate $`0.75`$, and verified output. Throughput is in decimal GB/s, and workspace is in MiB.

| $`K`$ | $`R`$ | $`S`$ (B) | Threads | Encode | Burst decode | Workspace |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| 49152 | 16384 | 4096 | 1 | 6.2389 | 6.2328 | 17.19 |
| 49152 | 16384 | 4096 | 64 | 67.9027 | 63.9853 | 129.19 |
| 98304 | 32768 | 4096 | 1 | 6.0379 | 5.8969 | 18.25 |
| 98304 | 32768 | 4096 | 64 | 74.0333 | 66.6454 | 130.25 |
| 12582912 | 4194304 | 256 | 1 | 3.1685 | 3.0807 | 1312.00 |
| 12582912 | 4194304 | 256 | 64 | 18.8233 | 14.6770 | 1344.00 |

The first pair uses the quadratic engine. The remaining pairs use the `PhiLCH32` engine detail; at the $`2^{24}`$-coordinate high-rate extreme ($`16{,}777{,}152+64`$, $`S=64`$ B, 63 threads, `AVX512_GFNI`), `docs/BENCHMARKS.md` records $`158.04`$ GB/s packed-64B deferred-shear systematic encode ($`154.9972`$ GB/s at 64 threads in `results/full_range_16m.csv`). Small Cauchy repair prepares an $`e`$-erasure inverse in $`O(e^2)`$ field operations and merges survivor coefficients in $`O(eK)`$: on a standard $`10+6`$, $`256`$ KiB storage stripe (`cheetah_10plus6_shootout_9980x.csv`, eight threads, warm cache, `AVX512_GFNI`), the direct $`\mathbb{F}_{2^8}`$ engine reaches $`535.2882`$ GB/s ($`535.3`$ GB/s) systematic encode and $`1204.8443`$ GB/s ($`1{,}204.8`$ GB/s) single-erasure repair ($`24.8012`$ GB/s auto-engine encode and $`42.4374`$ GB/s direct-engine single-erasure repair from cold DRAM).

### 6.3. Downstream Application(s)

High-rate cloud checkpoints can stripe data across many memory or storage workers while retaining a fixed, deterministic erasure budget. The larger evaluation domain permits wide object-storage stripes without requiring a separate codeword for every 65536 coordinates. Spectral recovery is useful when only a subset of missing data must be restored. The coupled-projection analysis also applies to aligned group failures in aggregated storage layouts.

### 6.4. Proved Theorems and Machine-Checked Formalizations

**Theorem 6.1 (Optimal subfield stage collapse).** For the unshifted `PhiLCH16` basis, $`s_j(V_n)\subseteq F_8`$ if and only if $`n-j\le8`$. For the `PhiLCH32` basis on $`V_n\subseteq W_{24}`$, the corresponding equivalence holds for both $`F_8`$ and $`F_{16}`$, with bounds $`8`$ and $`16`$, respectively. Given unshifted collapse into a subfield $`E`$, collapse on $`\gamma+V_n`$ holds if and only if $`s_j(\gamma)\in E`$.

*Proof.* The map $`s_j`$ is binary-linear and its kernel on $`V_n`$ is $`V_j`$. Its image has dimension $`n-j`$, proving necessity. The canonical tower has

```math
u^{256}=u+1,\qquad
 v^{256}=v+u+1,\qquad v^{65536}=v+1 .
```

The trace-one Artin–Schreier constants establish irreducibility. On $`a_0+a_1u+a_2v`$ with $`a_i\in F_8`$, one obtains

```math
s_8=(a_1+a_2)+a_2u,\qquad s_{16}=a_2.
```

In particular $`W_{24}=s_{16}^{-1}(F_8)`$, whereas $`s_{16}(uv)=u\notin F_8`$. The seam compositions $`s_{8+j}=s_j\circ s_8`$ and $`s_{16+j}=s_j\circ s_{16}`$ on their applicable stages, together with unit normalization of the byte chain, establish sufficiency. Additivity gives the affine-shift criterion. ∎

**Proposition 6.2 (Algorithm 5 with exact erasure count).** Under the high-rate layout and degree assumptions above, (13) recovers every erased coordinate.

*Proof.* Let $`F`$ have degree below $`N_p-T`$, matching the zero-filled bulk values. The sum of the bulk inverse transforms determines its Block-0 values $`h_0`$ by top-block coefficient cancellation. Set

```math
D_{\rm res}=P-F,\qquad
 U_0(X)=\frac{s_n(X+\gamma)}{s_t(X+\gamma)}.
```

The polynomial $`D_{\rm res}\Lambda`$ vanishes on the entire bulk domain, so it equals $`U_0Q`$. The applicable parent degree and locator degree give $`\deg Q \lt T`$. On Block 0, $`U_0=\kappa_n/\kappa_t`$, and therefore $`z=(\kappa_n/\kappa_t)Q`$. Differentiating the product at each erased coordinate gives the two cases of (13). ∎

**Proposition 6.3 (Cauchy and projection identities).** Equation (11) holds for every admissible selected minor. Equation (14) holds under its stated observation-domain hypotheses. The maximum extra check dimension of the coupled projections is

```math
\Delta_{\max}
 =p-\frac{R_0}{|W+U|}
 =p\left(1-\frac{|W\cap U|}{|W|}\right).
```

*Proof.* For Cauchy inversion, expand $`B(X)/(A(X)(X+y_{j_v}))`$ by partial fractions and evaluate at the missing or surviving data labels. For spectral recovery, interpolate the polynomial $`P_*(X)\sum_i f_iE_i/(X+x_i)`$ on $`O`$, using $`D'(u)C(u)=1`$. Evaluation at a target proves the first identity. Squaring the transposed normalization sum eliminates cross terms in characteristic two. The derivative of the interpolated rational identity gives the second. A function invariant under both $`W`$ and $`U`$ is constant on $`W+U`$ cosets. Counting these cosets yields the dimension formula. ∎

**Theorem 6.4 (Binary group-loss rank reduction).** Let the erased coordinates be a disjoint union of translates $`c_i+T`$ of a finite binary subspace $`T`$. If the homogeneous kernel is invariant under all translations $`\tau_g`$, $`g\in T`$, then the kernel is nonzero if and only if it contains a nonzero vector constant on each erased coset.

*Proof.* Each $`I+\tau_g`$ squares to zero. The operators commute. Starting with a nonzero vector, for each basis translation retain the vector if fixed and otherwise replace it by its nonzero image under $`I+\tau_g`$. Previously acquired invariances persist. The final vector is fixed by all translations.

For a binary-linear projection $`\phi`$ injective on $`T`$, put $`B=\phi(T)`$ and $`t_0=|T|`$. The coset power sum of $`\phi(x)^jL_B(\phi(x))^k`$ for $`0\le j \lt t_0`$ vanishes except at $`j=t_0-1`$, when it equals $`L_B'(0)L_B(\phi(c_i))^k`$. If $`\phi`$ has nontrivial kernel on $`T`$, each image occurs with even multiplicity and all such sums vanish. These identities reduce the fixed-vector rank test to group-level equations. ∎

The exact `TowerLchShardEc` declarations C01–C10, C21–C32 are listed in Section 8. They include the subspace, tower, interpolation, derivative, Cauchy, and coupled projection statements.

### 6.5. Broad Parametric and Hardware Generalizations

Let $`E_0\subset E_1\subset\cdots\subset E_d`$ be nested finite fields. A stage can execute over $`E_i`$ precisely when its twiddles belong to $`E_i`$. Rank-nullity supplies a necessary dimension condition. A constructive basis and, for shifted evaluation, the affine condition of Theorem 6.1 establish sufficiency. Other quadratic tower constants, irreducible bases, and coefficient representations require explicit field isomorphisms.

The transform graph admits scalar, SIMD, GPU shared-memory, FPGA butterfly, ASIC systolic, SmartNIC, and DPU implementations. Stage placement may follow cache capacity or CXL memory topology. Puncturing, shortening, and spillover conventions must be included in the negotiated profile. Ordinary RS evaluation extends to $`\operatorname{GF}(q^m)`$, while the binary Cantor identities require the appropriate characteristic and additive basis.

*Source locations.* Cheetah `docs/math/01`, `01b`, `02`, `03`, `03b`, `04`, `05`, and `05b`; `src/internal/core/gf65536_tower.hpp`; `code_details.md`; and `results/full_range_16m.csv`.

## 7. [INV-C2] Guarded Cantor Incremental Parity Updates

### 7.1. The Innovation

Let $`G`$ be the systematic parity generator over a characteristic-two tower field. For a batch of strictly ascending original indices $`i_j`$, form the XOR difference $`\Delta_j=D_{i_j}^{\rm old}+D_{i_j}^{\rm new}`$ or supply an already computed delta. Update all parity buffers by

```math
P_r^{\rm new}=P_r^{\rm old}
       +\sum_{j=0}^{U-1}G_{r,i_j}\Delta_j . \tag{15}
```

The public batch API accepts replacement and delta descriptors. A replacement descriptor supplies old and new pointers with a null delta pointer. A delta descriptor supplies only the delta pointer. Validation precedes arithmetic.

In the unshifted standard Cantor high-rate, non-spillover layout with $`T=R=2^t`$, let $`x_r`$ denote parity point $`r`$ and $`y_j`$ the data point at coordinate $`T+i_j`$. The generator coefficient is

```math
G_{r,i_j}=\frac{s_t(y_j)}{x_r+y_j}. \tag{16}
```

Two narrowly guarded specializations apply this operator without executing a general dense update for every parity-data pair.

**Path A, Rational-32.** The admitted configuration has $`K=8192`$, $`R=1024`$, $`U=32`$, and $`S=65536`$ bytes. Define

```math
D(X)=\prod_{j=0}^{31}(X+y_j),\qquad
 N_j(X)=s_{10}(y_j)\frac{D(X)}{X+y_j}.
```

Each $`N_j`$ has degree at most 31. Evaluate $`D(x_i)`$ for $`0\le i \lt 32`$ and, for each column $`j`$, interpolate

```math
W_{:,j}=\operatorname{IFFT}_{32,0}
 \left(\left(D(x_i)\frac{s_{10}(y_j)}{x_i+y_j}\right)_{i=0}^{31}\right). \tag{17}
```

Store these 32 columns consecutively in column-major order. The numerator coefficient vector on a payload lane is $`w=\sum_j W_{:,j}\Delta_j`$.

Since $`D`$ is monic of degree 32 and $`s_5`$ is monic of degree 32, the interpolant $`d`$ of $`D`$ on the first parity coset is $`D+s_5`$. For every block origin $`b=0,32,\ldots,992`$,

```math
D(x_{b+i})=(\operatorname{FFT}_{32,b}d)_i+s_5(x_b).
```

Precompute the inverse of every such denominator. The final update is

```math
P_{b+i}\gets P_{b+i}+
   D(x_{b+i})^{-1}(\operatorname{FFT}_{32,b}w)_i . \tag{18}
```

The implementation separates the low-byte twiddles from constant high components in four 256-coordinate regions. The latter are represented by deferred shear levels.

**Path B, Compact-64.** The admitted configuration has $`K=8192`$, $`R=64`$, $`U=61`$, and $`S=1408`$ bytes. The 61 updated indices must lie in the same aligned 64-coordinate data coset. Set $`o=64\lfloor i_0/64\rfloor`$ and form a length-64 vector $`d`$ with $`d_{i_j-o}=\Delta_j`$ and all other entries zero. Let $`y_o`$ denote the first coordinate of that data coset. The exact update is

```math
P\gets P+
 \frac{s_t(y_o)}{s_6(y_o+x_0)}
 \operatorname{FFT}_{64,0}\!\left(\operatorname{IFFT}_{64,o}^{\rm data}(d)\right),
 \qquad t=6. \tag{19}
```

The inverse twiddles are computed at data origins and the forward twiddles at parity origins. The scalar is evaluated as written by the plan builder. In this unshifted $`T=64`$ case $`x_0=0`$, so it equals one. The plan retains relative indices for compact placement and stages the three absent delta positions as zero.

**Exact dispatch boundary.** The specialized paths are entered only through the wide-tier executor with `CHEETAH_ISA_AVX512_GFNI` and no external tail. The following further conditions are conjunctive:

- No pool with more than one thread, a nonzero-workspace tier, and no populated column cache.
- Family `PhiLCH16`, $`K=8192`$, $`T=R`$, high rate, no spillover, no full midrate representation, $`\gamma=0`$, standard Cantor basis, and no GL8 conjugation.
- Field width 16, tower constant $`\mathtt{0x20}`$, planar alternate mapping, two-byte symbols, and 64-byte internal packets.
- Every descriptor is a replacement with distinct old and new pointers. The matching kernel function must exist.
- Path A requires a 64-byte-aligned delta slab of at least $`524288+8192=532480`$ bytes and aligned coset scratch. Path B requires $`(i_0\mathbin{\mathrm{xor}}i_{60}) \lt 64`$, an aligned coefficient panel of at least 65536 bytes, and aligned coset scratch.

A zero plan denominator rejects the specialization. Failed specialization guards resume the ordinary wide update path when the underlying descriptor is supported. These labels designate the update kernels, separately from the shard-correction paths in Section 8.

### 7.2. Algorithmic Impact

A direct update costs $`O(URS)`$ field work for fixed symbol width. Path A prepares a $`32\times32`$ numerator operator and 1024 reciprocal scales. Its per-lane work consists of a 32-column accumulation, 32 length-32 forward transforms and pointwise scaling. Path B replaces a $`64\times61`$ direct operator by one length-64 inverse and one length-64 forward transform with sparse placement.

The wide workspace includes 16384 32-bit coefficient entries, 8192 bytes of coset scratch, and a delta slab with tile width 4096 bytes, up to 32 update columns per chunk, and a slab-thread count clamped to $`[1,64]`$ from the number of tiles. The specialized AVX-512 scratch structures are statically checked at 404032 bytes for Rational-32 and 29312 bytes for Compact-64. They reuse caller workspace.

The general small-update tier has zero caller workspace for $`R\le64`$ and $`U\le4`$. At $`16+4`$, $`S=65536`$, one thread, `AVX512_GFNI`, `cheetah_v11_odd_s_update.csv` direct-engine rows record $`621.8390`$ GB/s ($`9.8651\times`$ vs. full encode) for one replacement and $`697.4233`$ GB/s ($`11.1506\times`$) for one precomputed delta with zero caller workspace; on $`10+6`$, $`S=1{,}048{,}576`$ ($`1`$ MiB), eight threads, `GF256_LCH` reaches $`1457.2663`$ GB/s ($`5.8386\times`$) for one replacement and $`1637.2488`$ GB/s ($`1{,}637.2`$ GB/s, $`8.2394\times`$) for one zero-workspace precomputed delta ($`1420.0`$ GB/s, $`62.99\times`$, on $`1000+64`$, $`4`$ KiB, one thread). For the two guarded $`K=8192`$ Cantor $`F_{16}`$ batch schedules in caller workspace (`docs/BENCHMARKS.md`, one thread, `AVX512_GFNI`), Path B (Compact-64, $`8192+64`$, $`S=1408`$ B, $`U=61`$) records $`6.336~\mu`$s median latency ($`1820.55`$ GB/s, or $`1{,}820.6`$ GB/s effective full-stripe goodput) and Path A (Rational-32, $`8192+1024`$, $`S=65536`$ B, $`U=32`$) records $`3562.548~\mu`$s ($`150.70`$ GB/s).

### 7.3. Downstream Application(s)

An NVMe object store can update a small group of overwritten blocks while retaining the unchanged data shards in place. Database write-ahead-log segments can accumulate changes in a sorted batch and update parity from old/new pairs or journaled deltas. A storage engine must independently arrange durable ordering of data, parity, and generation metadata.

### 7.4. Proved Theorems and Machine-Checked Formalizations

**Proposition 7.1 (Exact incremental parity).** For a systematic linear encoder over a characteristic-two field, equation (15) equals complete re-encoding of the modified data. Under the stated Cantor configuration, both (18) and (19) implement that equation.

*Proof.* Linearity gives $`G(D+\Delta D)=GD+G\Delta D`$. For Path A the rational function $`\sum_j s_{10}(y_j)\Delta_j/(X+y_j)`$ has denominator $`D`$ and numerator $`\sum_jN_j\Delta_j`$. Interpolation on the initial coset is exact since the numerator degree is below 32. The denominator correction follows from $`D+s_5`$ having degree below 32 and $`s_5`$ being constant on each translate of $`V_5`$.

For Path B the source coset vanishing polynomial is $`s_6(X+y_o)`$ and its derivative is one. The Lagrange basis weight from data point $`y`$ to parity point $`x`$ is $`s_6(x+y_o)/(x+y)`$. The numerator is constant over the parity coset. Multiplying by the scalar in (19) produces $`s_t(y_o)/(x+y)=s_t(y)/(x+y)`$, giving (16). ∎

C25 below includes sparse delta read-modify-write exactness. C26 supplies butterfly inversion and deferred-shear identities. C01–C10 supply the field and subspace identities used here. The inventory contains no independently named Rational-32 or Compact-64 implementation theorem. The dispatch conditions and scratch sizes come from the C++ implementation.

### 7.5. Broad Parametric and Hardware Generalizations

For $`U`$ arbitrary updates, a rational numerator of degree below $`U`$ can be evaluated on a transform domain of size at least $`U`$. When the denominator degree equals the interpolation size, its known leading coefficient permits explicit vanishing-polynomial correction. Compact updates can use larger aligned cosets or several cosets, accumulating their contributions independently. Non-unit derivative constants require the corresponding Lagrange normalization.

Other $`\operatorname{GF}(2^w)`$ or $`\operatorname{GF}(q^m)`$ representations can implement (15) using the signed difference $`\Delta_j=D_{i_j}^{\rm new}-D_{i_j}^{\rm old}`$ in general characteristic (which reduces to $`D_{i_j}^{\rm old}+D_{i_j}^{\rm new}`$ in characteristic two). GPU thread blocks, FPGA transform pipelines, ASIC constant-multiplier arrays, and DPU-side read-modify-write engines may cache coefficients or stream delta tiles. CXL implementations must preserve input snapshots and exclude unintended aliasing. These are additional embodiments, outside the specific dispatch guards above.

*Source locations.* Cheetah `include/cheetah.h`, `src/internal/shard_ec/parity_update_cantor_gf16.cpp`, `parity_update.cpp`, `shard_ec_kernels_avx512_gfni.cpp`, `src/internal/core/parity_update.hpp`, `generator_column.hpp`, and `update_layout.hpp`.

## 8. [INV-C3] Split-Strip Reed–Solomon Error and Erasure Correction

### 8.1. The Innovation

Let a systematic codeword be $`(D,P)`$ with $`P=GD`$. A known erasure occupies one shard position regardless of its byte length. Let $`I`$ be the known-erasure set and $`E`$ the unknown corrupted-shard set, with $`s=|I|`$ and $`e=|E|`$. Zero the erased inputs conceptually and write the resulting received word as $`(D+E_D,P+E_P)`$. Then

```math
\operatorname{Syn}=P_{\rm rx}-GD_{\rm rx}=E_P-GE_D,\qquad
 H_P\operatorname{Syn}=[H_D\mid H_P]\begin{bmatrix}E_D\\E_P\end{bmatrix}, \tag{20}
```

whenever $`H_D+H_PG=0`$. Subsequent correction can operate on the parity residual without rereading all $`K`$ data shards.

**Dual moments and single-error inversion.** For an affine generalized RS code with distinct evaluation points $`\xi_i`$ and nonzero multipliers $`g_i`$, put

```math
W(X)=\prod_i(X-\xi_i),\qquad
 v_i=(g_iW'(\xi_i))^{-1},\qquad H_{j,i}=v_i\xi_i^j,
 \quad 0\le j<R.
```

These checks follow from Lagrange interpolation. For a scaled-Cauchy generator $`G_{rj}=R_rC_j/(y_r+x_j)`$, a single data error at $`j^*`$ gives two nonzero residuals $`S_0,S_1`$ satisfying

```math
\rho=\frac{S_1R_0}{S_0R_1}
      =\frac{y_0+x_{j^*}}{y_1+x_{j^*}},\qquad
 x_{j^*}=\frac{y_0+\rho y_1}{1+\rho}. \tag{21}
```

The labels $`y_0,y_1`$ are distinct and disjoint from the data labels, so $`\rho\ne1`$. A candidate must still satisfy the complete syndrome system. A parity-only error has a separate sparse residual pattern.

**Shifted erasure annihilation.** For one scalar lane, form the truncated syndrome series $`S(z)=\sum_{j=0}^{R-1}S_jz^j`$ from the dual checks. Define

```math
A_I(X)=\prod_{i\in I}(X-\xi_i),\qquad
 \Gamma(z)=\prod_{i\in I}(1-\xi_i z),\qquad R'=R-s .
```

For $`0\le t \lt R'`$ the modified syndromes satisfy

```math
\widetilde S_t=[z^{s+t}]\Gamma(z)S(z)
   =\sum_{i\in E}v_i\Delta_i A_I(\xi_i)\xi_i^t . \tag{22}
```

The shift is by the cardinality $`s`$, even if a zero coordinate reduces the ordinary degree of $`\Gamma`$. With $`\widetilde S(z)=\sum_{t \lt R'}\widetilde S_tz^t`$, define

```math
\sigma(z)=\prod_{\substack{i\in E\\\xi_i\ne0}}(1-\xi_i z).
```

The unified Forney equation [29] is

```math
\sigma(z)\widetilde S(z)\equiv\Omega(z)\pmod{z^{R'}},
 \qquad \deg\Omega<e,\qquad
 \Lambda_E(X)=X^e\sigma(1/X)=\prod_{i\in E}(X-\xi_i). \tag{23}
```

An error at zero contributes to the zeroth moment. Its forward locator factor is retained by padding the reversal to length $`e`$. This permits a common solver for zero and nonzero affine labels.

**Support discovery and strip execution.** Linear combinations of syndrome lanes give projected columns whose error supports are contained in the true shard support. Cheetah initially projects a primary column, then verifies candidate support against actual lanes. A failing scalar lane supplies an additional exact decoding problem. The implementation uses small-degree formulas, narrow-prefix stacked Hankel systems, Berlekamp–Massey and larger polynomial solvers [30, 31]. Root finding can exploit binary subspace partitions and subfield GCDs.

For a candidate union $`\mathcal U=\mathcal U_D\cup\mathcal U_P`$, write $`u_D=|\mathcal U_D|`$, $`u_P=|\mathcal U_P|`$, and $`u=u_D+u_P`$. The repair dispatch is:

1. Direct codecs and LCH with $`u_D\le16`$ use a selected submatrix inverse and verify the remaining clean rows.
2. High-rate LCH with $`u_D \gt 16`$ uses a syndrome-domain Algorithm 5 transform and the degree test below.
3. Low-rate LCH with $`u_D \gt 16`$ uses the clean-block shortcut or a syndrome-domain Algorithm 4 solve.

High-rate verification and commit split each eligible subtile into independent strips. The minimum strip is $`\max(\mathrm{packet\ bytes},256)`$ bytes. The initial upper target is $`\lfloor524288/T\rfloor`$ bytes, capped at 1024 for $`T\le128`$, then reduced for available parallelism. The chooser selects a compatible doubling of the minimum strip that divides the subtile, or retains the unsplit subtile when the divisibility conditions fail. Verification and commit share this convention.

### 8.2. Algorithmic Impact

The syndrome-only representation has $`R`$ shard rows. Repeated support tests use those rows instead of repeating a full data encode. A verified prefix can be retained across monotonic support extensions. High-rate verification has an empty check tail when $`u=R`$, permitting that verification transform to be skipped.

The following one-thread `AVX512_GFNI` measurements come from `shard_ec_benchmarks.csv`. Correction figures use effective data-stripe throughput.

| Geometry | $`S`$ (B) | $`e`$ | $`s`$ | Correct (GB/s) | Correction workspace (B) |
| :--- | :--- | :--- | :--- | :--- | :--- |
| $`10+4`$ | 65536 | 1 | 0 | 43.7140 | 280064 |
| $`10+4`$ | 65536 | 1 | 2 | 27.5639 | 280064 |
| $`12288+4096`$ | 4096 | 1 | 0 | 7.4347 | 33882368 |
| $`12288+4096`$ | 4096 | 3 | 2 | 6.3546 | 33882368 |
| $`43690+21846`$ | 4096 | 1 | 0 | 1.2573 | 101146432 |

The $`10+4`$ clean verification row records $`69.9221`$ GB/s and zero verification workspace. Its one-error locate row records $`48.1210`$ GB/s. At $`192+64`$, 4096-byte shards, `docs/BENCHMARKS.md` and `docs/benchmark_tables.md` report $`17.93`$ GB/s four-error correction ($`18.52`$ GB/s locate), while the workspace column of `results/shard_ec_benchmarks.csv` independently records the corresponding 790848-byte workspace. These rows represent different codec paths.

### 8.3. Downstream Application(s)

An archival scrubber can verify a stripe, locate corrupted shards without mutating them, and stage corrected replacements. An NVMe cluster can combine known unavailable drives with unknown corruption within the RS error-erasure radius. Cross-lane verification is particularly relevant when different damaged drives contain errors at different byte offsets.

### 8.4. Proved Theorems and Machine-Checked Formalizations

**Theorem 8.1 (Shard-level bounded-distance uniqueness).** An MDS parity check with $`R`$ rows has no nonzero kernel vector of weight at most $`R`$. For $`R \lt N`$ the minimum nonzero weight is exactly $`R+1`$. If

```math
2|E|+|I|\le R,\qquad 2|\widehat E|+|I|\le R,
```

and the true and candidate multi-lane error arrays have equal systematic syndromes on every lane, then the arrays are equal.

*Proof.* Every $`R`$ columns are independent. Dependence among any $`R+1`$ columns gives attainment when such a set exists. By (20), each difference lane is a kernel vector supported on $`I\cup E\cup\widehat E`$ of size at most $`R`$. Every difference lane is consequently zero. ∎

**Theorem 8.2 (Shifted Forney and zero-tail criteria).** Equation (22) holds even when an erased or erroneous coordinate equals zero. Under $`2e+s\le R`$ the true modified syndrome satisfies (23).

For the high-rate parent domain, let $`B_0`$ have size $`T`$ and $`I_{\rm par}\subseteq B_0`$ have size $`R`$. Let $`I_{\rm punc}`$ be the punctured subset of $`B_0`$, disjoint from parity. Set

```math
\Lambda_B(X)=
 \prod_{x\in\mathcal U_D\cup\mathcal U_P}(X-x)
 \prod_{x\in I_{\rm punc}}(X-x).
```

Let $`\deg z \lt T`$, with $`z(y)=\operatorname{Syn}(y)\Lambda_B(y)`$ on parity and $`z=0`$ on the remaining Block-0 positions. For $`u\le R`$, consistency with an error supported on $`\mathcal U`$ is equivalent to

```math
\deg z<u+T-R
 \quad\Longleftrightarrow\quad
 z_{u+T-R}=\cdots=z_{T-1}=0 \tag{24}
```

in any degree-graded basis with basis element $`k`$ of degree $`k`$.

*Proof.* The coefficient of $`z^{s+t}`$ in the product defining the modified syndrome multiplies each moment contribution by $`A_I(\xi_i)`$. Thus every erased coordinate is annihilated. Summing the remaining geometric series and multiplying by $`\sigma`$ gives the key equation. The impulse from a zero label persists only in degree zero before multiplication. Padded reversal restores its factor $`X`$.

For the degree test, a consistent error polynomial vanishes at the surviving data and shortened coordinates. Multiplication by the locator forces all other required bulk zeros. Division by the bulk vanishing polynomial bounds the remaining degree by $`u+T-R-1`$. Conversely, the polynomials below this degree bound vanishing at $`\mathcal U_P`$ and the nonparity gap form a space of dimension $`u_D`$. The map from $`u_D`$ data-error coordinates to the clean parity evaluations is injective by MDS. Its image therefore fills that space. Degree grading establishes the coefficient characterization. ∎

A failing lane cannot have its entire unknown support inside a correctly verified candidate support. Exact scalar decoding therefore identifies at least one new true error coordinate. When an enlarged support still obeys $`|E|+|\widehat E'|+|I|\le R`$, already verified lanes retain their unique values. This proves deterministic progress under the scalar decoding hypotheses. Outside the bounded-distance radius a received word can lie closer to a different codeword. The zero-silent-miscorrection guarantee is confined to its stated radius.

**Complete TowerLchShardEc declaration inventory.** All 35 names below are relative to namespace `TowerLchShardEc`. Their numbering follows the comparator manifest.

**Part I. Subspace and Cantor basis identities, five declarations.**

**C01** `subspacePoly_monic_additive_and_deriv` Monicity, degree $`2^j`$, binary additivity and constant derivative $`\kappa_j`$.

**C02** `subspacePoly_ker_and_prod` Kernel $`V_j`$ and the linear-factor product on an independent basis.

**C03** `cantorChain_unit_normalized_and_independent` Cantor-chain independence and $`\rho_j=\kappa_j=1`$.

**C04** `novelBasisPoly_degree_and_monic` Degree $`k`$ under nonzero active normalizers and monicity under unit normalizers.

**C05** `subspace_stage_collapse_finrank_bound` Rank-nullity collapse bound and conditional affine-shift equivalence.

**Part II. Tower arithmetic and stage collapse, five declarations.**

**C06** `artinSchreier_irreducible_and_frobenius` Trace-one quadratic irreducibility and $`u^{256}=u+1`$.

**C07** `phiLCH16_seam_and_subfield_collapse` Quadratic seam, normalization, adjacent $`\mathbb{F}_4`$ pairing and exact byte collapse.

**C08** `phiLCH32_quartic_frobenius_and_W24_maps` Quartic Frobenius, independence, $`W_{24}=s_{16}^{-1}(F_8)`$ and the $`uv`$ obstruction.

**C09** `phiLCH32_seam_and_double_subfield_collapse` The two seam compositions and exact $`F_8,F_{16}`$ stage bounds on the tower domain.

**C10** `canonical_0x11D_0x20_0x2000_tower_frobenius` Canonical trace and half-trace constants, including $`v^{256}=v+u+1`$.

**Part III. MDS checks and syndrome equivalence, five declarations.**

**C11** `mdsParityCheck_minWeight_iff` Equivalence of maximal-minor independence and the minimum-weight inequality, with attainment for $`R \lt N`$.

**C12** `bounded_distance_mds_unique` Uniqueness under the error-erasure budget.

**C13** `multiLane_zero_silent_miscorrection` Equality of the complete bounded-distance multi-lane error arrays under equal residuals.

**C14** `syndrome_only_equivalence` Both identities in (20), over a commutative ring.

**C15** `grs_dual_orthogonality_and_mds` Nonzero dual weights, affine GRS orthogonality, and invertible maximal minors.

**Part IV. Solvers and degree tests, five declarations.**

**C16** `scaled_cauchy_single_error_moebius_inversion` Equation (21) and uniqueness over injective data labels.

**C17** `shifted_forney_modified_syndrome_identity` Exact erasure annihilation by the shifted coefficient extraction.

**C18** `shifted_forney_key_equation_and_forward_locator` Truncated key equation and padded forward-locator reversal including zero coordinates.

**C19** `degreeGradedBasis_top_coeffs_zero_iff` Degree below $`m\le T`$ iff all coefficients of indices $`m,\ldots,T-1`$ vanish.

**C20** `highRate_zero_tail_degree_iff` The high-rate error-polynomial existence equivalence in (24).

**Part V. Non-vacuity, two declarations.**

**C21** `nonvacuous_tower_phiLCH16_and_phiLCH32` A symbolic finite-field witness for both tower constructions.

**C22** `nonvacuous_shard_ec_moebius_and_zero_tail_gf256` A coupled $`12+4`$ witness over $`\operatorname{GF}(256)`$ exercising the error-erasure boundary and zero evaluation.

**Part VI. Repair, transforms, spectral rank, and solvers, thirteen declarations.**

**C23** `schechter_normalizedCauchy_inv_and_merged_repair` Closed inverse and merged survivor coefficients with two-stage Schur equivalence.

**C24** `normalizedCauchy_row0_col0_mds_and_dual_weights` Unit borders, arbitrary square-minor invertibility, systematic MDS and GRS dual weights.

**C25** `shortened_punctured_mds_and_schur_rmw` Systematic minor characterization, admissible shortening and puncturing, erasure uniqueness and delta parity.

**C26** `lch_butterflies_f4_radix4_and_deferred_shear` Butterfly inversion, deferred shear, stage commutation and depth-one radix-four factorization.

**C27** `novelBasis_zeroMul_formal_derivative` Differentiation by deleting active degree bits under unit derivative factors.

**C28** `lch_block_sum_and_zero_padding_alg5_recovery` Top-block isolation and high-rate bulk and Block-0 recovery without virtual padding.

**C29** `pascal_shift_0x11D_0x11B_and_toom25_gf32` Involutive polynomial shift exchanging the two byte moduli and seven-point Toom product uniqueness.

**C30** `transposed_cauchy_recovery_and_char2_sq_norm` Both target recovery and one-column normalization in (14).

**C31** `coupled_projection_check_overlap_ceiling` Exact invariant-function dimensions, intersection and available additional dimension.

**C32** `binary_subspace_group_loss_rank_reduction` Translation fixed-vector equivalence and the projected coset power-sum identities.

**C33** `narrow_prefix_annihilated_moments_and_hankel` Cauchy-to-moment conversion, known-erasure annihilation over $`t+|I_{\rm er}| \lt m`$, and stacked degree minimality and monic locator uniqueness across all $`t+L \lt 2h`$ equations for $`u_{\rm act}\le h`$ injective active roots with nonzero retained-column contributions.

**C34** `multiLane_adversarial_fallback_step_and_prefix_retention` Strict discovery progress and uniqueness on already verified lanes under support enlargement.

**C35** `char2_frobenius_newton_and_subfield_gcd_split` Characteristic-two reciprocal doubling, subfield and conjugate root isolation, and bounded basis-trace splitting.

For C33, moment weighting of an $`m`$-row clean Cauchy prefix uses the inverse row factor and the inverse derivative of the prefix vanishing polynomial. Convolution with the known-data-erasure polynomial removes $`I_{\rm er}`$ across $`t+|I_{\rm er}| \lt m`$, supplying at least $`2h`$ retained moments whenever $`m-|I_{\rm er}|\ge2h`$. For $`u_{\rm act}\le h`$ active roots (Lean parameter `u`, distinct from the candidate-union cardinality $`u=u_D+u_P`$ above), imposing all stacked Hankel equations over $`t+L \lt 2h`$ excludes every shorter degree-$`L \lt u_{\rm act}`$ locator via Vandermonde factorization whenever the active coordinates are distinct and each contributes a nonzero amplitude to at least one retained column. Under those same conditions across $`t+u_{\rm act} \lt 2h`$, the unique monic degree-$`u_{\rm act}`$ solution is the true locator. C35 includes the characteristic-two reciprocal iteration $`g_{\rm new}=fg^2\bmod X^{2m}`$ when $`fg\equiv1\bmod X^m`$, since $`1-f^2g^2=(1-fg)^2`$.

### 8.5. Broad Parametric and Hardware Generalizations

For affine GRS over $`\operatorname{GF}(q^m)`$ the shifted moment argument holds with characteristic-appropriate signs. Projective coordinates require their own treatment. Projection weights, scalar locator solvers, strip widths, and root-search methods may vary, provided the exact support and all-lane residual checks remain intact.

A GPU can distribute strip transforms and reduce the first failing coordinate deterministically. FPGA and ASIC engines can stream syndrome formation, reciprocal updates, and candidate checks. SmartNIC and DPU scrubbers can retain syndrome state beside storage. CXL-based execution should isolate uncommitted candidates from consumer-visible data until verification succeeds.

*Source locations.* Cheetah `docs/math/06`, `07`, `07b`, `08`; `src/internal/shard_ec/shard_ec.cpp`; `include/cheetah.h`; and `proofs/tower_lch_shard_ec/`.

## 9. [INV-L1] Sector-Aligned Shared-Plane, Six-Parity, and Transposed-Parity Array Codes

### 9.1. The Innovation

For an MDS array code with $`k`$ data nodes, $`r`$ parity nodes, and $`d`$ symmetric helpers, the conventional minimum-storage repair cut-set lower bound is $`dS/(d-k+1)`$ [32]. Physical I/O additionally depends on subpacket layout. If a helper's requested intervals are $`[a_i,b_i)`$, the planned 4096-byte sector volume is

```math
B_{\rm sec}=4096\sum_{\rm helpers}
 \left|\bigcup_i
 \{\lfloor a_i/4096\rfloor,\ldots,\lceil b_i/4096\rceil-1\}\right|. \tag{25}
```

Offsets include the applicable physical alignment. Counting the union avoids charging an overlapping sector twice.

**Clay101 Shared16.** Classical coupled-layer constructions can require a distinct plane digit per node group [33]. Lynx Profile 101 fixes $`r=4`$, $`\alpha=16`$, and $`k\in\{6,10,12,16,20\}`$. Let $`t=\lceil(k+4)/4\rceil`$, $`N_0=4t`$, and $`K_0=N_0-4`$. Shorten mother data coordinates $`k,\ldots,K_0-1`$ to zero. External parity $`k+p`$ maps to mother node $`K_0+p`$.

For mother node $`i=4g+j`$ let $`d=g\bmod2`$ and $`z=z_0+4z_1`$ with $`z_0,z_1\in\{0,1,2,3\}`$. For $`j\ne z_d`$ pair $`(4g+j,z)`$ with

```math
(4g+z_d,\ z+(j-z_d)4^d).
```

Diagonal coordinates remain unchanged. Apply the same involution to each off-diagonal pair,

```math
T_c(A,B)=(A+c(A+B),\,B+c(A+B)),\qquad c=\mathtt{0x07}. \tag{26}
```

The uncoupled planes satisfy $`H_{\rm sys}B_{:,z}=0`$, with $`V_{a,i}=i^a`$, $`0\le a \lt 4`$, $`0^0=1`$, and $`H_{\rm sys}=V_P^{-1}V`$ over the byte field $`\mathtt{0x11D}`$.

To repair $`f=4g_f+j_f`$, read the slice $`z_{d_f}=j_f`$. A remote group sharing the axis and local index $`j_f`$ supplies a full sibling shard if that node is real. Other helpers supply four planes. Paired coordinates from the orthogonal axis close on the selected slice, and same-axis off-slice terms come from the full siblings. Solve the four missing uncoupled group coordinates on each selected plane and invert the remaining couplings. For $`s_f`$ full siblings,

```math
B_{101}=\left(s_f+\frac{n-1-s_f}{4}\right)S. \tag{27}
```

The default `LYNX_SHARED_ROTATE` layout has ID 7. Its physical-to-logical base permutation is

```math
(0,1,5,6,10,11,15,12,4,7,3,2,14,13,9,8).
```

Decode each entry as $`(d_0,d_1)`$ in base four. Rotate the first digit by $`j`$ modulo four, then exchange digits for odd $`g`$. This produces the helper-specific plane map. With aligned shard bases and $`4096\mid S/16`$, plane reads need no sector overread.

**Six-parity outer generators.** Profiles 105 and 106 use six parity rows. For $`k\le10`$ use the systematic Vandermonde generator $`G=V_P^{-1}V_D`$, with data labels beginning at zero and fixed parity labels 10 through 15. At $`10+6`$ the bit-zero XOR symmetry pairs successive inputs and permits the documented 20-multiply byte encoder.

For larger widths use the Augmented Self-Reciprocal Reed–Solomon (ASR-RS) generator together with paired-register `2-Vec` lookup-table sharing [43]. With $`\alpha_0=\mathtt{0x02}`$ in $`F_8`$,

```math
\begin{align}
g_5(X)&=\prod_{m=-2}^{2}(X+\alpha_0^m) \\
&=X^5+\mathtt{0xCE}X^4+\mathtt{0xE6}X^3+
       \mathtt{0xE6}X^2+\mathtt{0xCE}X+1. \tag{28}
\end{align}
```

For outer data width $`k_0`$, choose $`P_0,\ldots,P_4`$ to make

```math
C_5(X)=\sum_{j=0}^{k_0-1}D_jX^{k_0+4-j}
          +\sum_{p=0}^4P_pX^p
```

divisible by $`g_5`$. Store $`P_5=C_5(\mathtt{0x08})`$. One feedback step shares the products by $`\mathtt{0xCE}`$ and $`\mathtt{0xE6}`$ between reciprocal positions and updates a Horner accumulator with $`\mathtt{0x08}`$. The resulting arithmetic count is $`3k_0+4`$ nontrivial multiplications. The `2-Vec` kernels reuse coefficient lookup tables across paired vector registers.

**Profile 105, `SHARED16_R6`.** For $`6\le k\le18`$, let $`t=\max(4,\lceil(k+6)/4\rceil)`$ and $`k_0=4t-6`$. Use 16 planes and the shared-axis pairing of (26) with $`c=z`$ in

```math
E_2=F_8[z]/(z^2+z+a_0),\qquad
 a_0=\begin{cases}\mathtt{0x20}&k\le10,\\
                  \mathtt{0x2B}&11\le k\le18.
       \end{cases}
```

Multiplication by $`z`$ maps $`(d_l,d_h)`$ to $`(a_0d_h,d_l+d_h)`$, using one byte multiplication per two-byte field symbol. The 128-byte strips store 64 low and 64 high bytes. For a mixed pair with known uncoupled data $`D`$ and coupled coordinate $`B'=zD+(1+z)P`$, put $`U=B'+D`$. Then

```math
P=D+a_0^{-1}zU,\qquad A'=U+P .
```

For a failed local index $`u_f`$ choose a distinct same-axis partner group. In that group omit the two nonbuddy slots $`u_f\mathbin{\mathrm{xor}}2`$ and $`u_f\mathbin{\mathrm{xor}}3`$. Read the $`u_f`$ partner on the two digit values $`u_f,u_f\mathbin{\mathrm{xor}}1`$ and its buddy on digit $`u_f`$. A third same-axis hub at offset $`u_f`$, when real, supplies all planes. Other real helpers contribute the selected four-plane slice. Shortened nodes supply known zeros. In the $`10+6`$ case one half-shard and twelve quarter-shards suffice for a single data or parity failure.

**Profile 106, `FLAT64_R6`.** For $`6\le k\le24`$ split the stored shard without a padding tail:

```math
S=6L_6+4L_4,\qquad S\ge4096,\quad512\mid S.
```

Prefer $`L_4=4096`$ if $`S\ge17920`$ and $`1536\mid(S-16384)`$. Otherwise prefer $`L_4=2048`$ if $`S\ge9728`$ and $`1536\mid(S-8192)`$. Otherwise let $`m=S/512`$, choose $`b\in\{1,2,3\}`$ with $`b\equiv2m\bmod3`$, set $`a=(m-2b)/3`$, and use $`(L_6,L_4)=(256a,256b)`$.

In either component with $`a\in\{6,4\}`$ planes, let data column $`j`$ belong to group $`j\bmod a`$. For $`0\le p \lt 6`$ define

```math
P_{p,t}=\sum_jG_{p,j}X_{j,t}
 +\begin{cases}
 \displaystyle\theta\sum_{j\bmod a=t}X_{j,p}&p<a,\\
 0&p\ge a.
 \end{cases} \tag{29}
```

For $`k\le10`$ both twists are quadratic with $`a_0=\mathtt{0x20}`$. For $`11\le k\le16`$ the respective quadratic constants are $`\mathtt{0x2B}`$ and $`\mathtt{0x60}`$. For $`17\le k\le24`$ use $`\theta=u`$ in $`E_4=F_8[u]/(u^4+u^3+u^2+\mathtt{0x06})`$. Its multiplication map is

```math
(x_0,x_1,x_2,x_3)\mapsto
 (\mathtt{0x06}x_3,x_0,x_1+x_3,x_2+x_3).
```

For a single lost data node $`f`$, read the entire component from data peers in group $`f\bmod a`$ and the corresponding single plane from other surviving nodes. A parity failure uses all $`k`$ data shards.

**General transposed-parity arrays.** Let $`F\subset E`$, let $`V\in F^{r\times n}`$, $`U\in F^{a\times n}`$, $`P\in F^{r\times a}`$, and $`\gamma\in E`$. An array $`X\in E^{n\times a}`$ satisfies

```math
VX+\gamma P(UX)^\top=0. \tag{30}
```

For systematic encoding partition $`V=[I_r\mid V_D]`$, $`U=[U_P\mid U_D]`$, and assume $`U_PP=I_a`$ and $`1-\gamma^2\ne0`$. Given $`X_D`$, compute

```math
\begin{align}
C&=-V_DX_D,\qquad Y_0=U_DX_D+U_PC, \\
Y&=(Y_0-\gamma Y_0^\top)/(1-\gamma^2),&
 X_P&=C-\gamma PY^\top . \tag{31}
\end{align}
```

Profile 230, Flat-T16, uses $`n=80`$, $`k=64`$, $`r=a=16`$,

```math
E_{16}=F_8[z]/(z^{16}+z^3+z+\mathtt{0x06}),\qquad \gamma=1+z.
```

In internal parity-first coordinates $`P=I_{16}`$, $`U_{g,c}=\mathbf{1}_{c\bmod16=g}`$, and the data part of $`V`$ is

```math
(V_D)_{p,c}=\frac{(p+c)^{-1}}
 {\sum_{j=0}^{15}(j+c)^{-1}},\qquad 16\le c<80,
```

where label addition is field addition. Flat-T8 and Rack-T8 are separately formalized eight-plane constructions. The pinned public profile list exposes Flat-T16. Rack-T8 has reserved ID 231 pending its relay interface.

### 9.2. Algorithmic Impact

For Profile 101 with 1 MiB shards, the sector-summary CSV gives mean physical read reductions of $`2.5688\times`$ for $`10+4`$ and $`2.6891\times`$ for $`16+4`$, relative to reading $`k`$ complete shards. The corresponding mean volumes are approximately $`3.89S`$ and $`5.95S`$. At $`16+4`$, $`S=16384`$, the same CSV gives a $`1.3793\times`$ physical cut despite the unchanged $`2.6891\times`$ logical cut. Equation (25) explains the difference.

The following cold, one-thread, 1 MiB $`10+6`$ measurements use the six-parity shootout CSV. CPU goodput is the data-stripe size divided by measured CPU time.

| Profile | Operation | Helpers | 4 KiB sectors | Median $`\mu`$s | GB/s |
| :--- | :--- | :--- | :--- | :--- | :--- |
| 105 | One data loss | 13 | 896 | 251.946 | 41.6191 |
| 106 | One data loss | 15 | 859 | 186.458 | 56.2366 |
| 105 | Two losses | 12 | 1536 | 275.601 | 38.0469 |
| 106 | Two losses | 14 | 1544 | 257.685 | 40.6922 |

With eight threads from cold DRAM (`results/lynx_10plus6_8t_9980x_r6.csv`, $`1`$ MiB shards), single-data-loss repair scales to $`299.0548`$ GB/s for Profile 106 and $`249.8811`$ GB/s for Profile 105 ($`75.3249`$ and $`71.3176`$ GB/s encode). The two-loss rows represent the measured patterns. For Profile 105 at $`10+6`$, the documented distribution across the 120 pairs is 48 at $`6S`$, 64 at $`6.125S`$, and eight at $`10S`$. Profile 106 has a separate parity-rebuild tradeoff.

Flat-T16 reads four complete same-group helpers and one plane from each of 75 foreign helpers, totaling $`139/16=8.6875`$ shard equivalents. The formal Flat-T8 geometry reads nine same-group helpers and 62 foreign planes after omitting eight foreign nodes, totaling $`67/4=16.75`$. Rack-T8 aggregates four plane-sized moments from each of seven remote racks for $`7/2=3.5`$ cross-rack shard equivalents.

### 9.3. Downstream Application(s)

Profile 101 serves sector-aligned $`10+4`$ and $`16+4`$ NVMe stripes. Profile 105 supports symmetric data and parity rebuilds in $`10+6`$ storage. Profile 106 is useful when data rebuild dominates the workload and full parity regeneration is acceptable. Flat-T16 addresses wider storage systems where reading a single foreign plane can save substantial helper traffic. The Rack-T8 construction supplies an algebraic design for rack-local reductions before data crosses a more expensive network boundary.

### 9.4. Proved Theorems and Machine-Checked Formalizations

**Proposition 9.1 (Coupling and finite-array certification).** For every characteristic-two field and scalar $`c`$, $`T_c^2=I`$ and $`\det T_c=1`$. A selected set of erased array nodes is uniquely recoverable exactly when its corresponding block columns of the parity-check matrix are independent.

*Proof.* The sum of a coupled pair equals its original sum. Applying the same correction twice cancels it. The determinant is $`(1+c)^2+c^2=1`$. The difference of two completions is a kernel vector supported on erased block columns, proving the rank test. ∎

The outer RS property alone does not establish the coupled-array property. The six-parity negative control with the original byte-field coupling $`\mathtt{0x07}`$ at $`10+6`$ has rank 95 in a 96-dimensional erased system. The selected extension twists therefore require explicit certification.

For Profile 105 the three mother-code tests cover $`\binom{16}{6}=8008`$, $`\binom{20}{6}=38760`$, and $`\binom{24}{6}=134596`$ supports. The pinned six-mother test also includes Profile 106 at widths 10, 16, and 24, for an aggregate 857760 supports. Its separate quadratic Profile 106 all-width check covers 244365 supports for $`6\le k\le16`$.

For clarity, the following finite audit provides a reproducible independent test of (29) over every supported width. For six erased nodes ($`e_d\in[0,6]`$ erased data nodes and $`6-e_d`$ erased parity nodes, spanning $`g_{\rm act}\in[0,\min(a,e_d)]`$ active data groups containing at least one erased data node for $`a\in\{6,4\}`$), form the invertible scalar submatrix $`H_E\in F_8^{6\times 6}`$ of $`[G\mid I_6]`$ on the six erased columns and compute $`H_E^{-1}\in F_8^{6\times 6}`$. Let $`J\in F_8^{e_d\times 6}`$ extract the $`e_d`$ rows of $`H_E^{-1}`$ indexed by erased data nodes, let $`Q\in F_8^{g_{\rm act}\times e_d}`$ sum those rows within each active erased data group, and let $`D\in F_8^{6\times g_{\rm act}}`$ place each active group's unit vector into its corresponding row among the first $`a`$ coupled parity coordinates (and zero in uncoupled parity rows $`p\ge a`$). Groups with zero erased data nodes contribute zero active sums, so eliminating uncoupled coordinates block-triangularizes the $`a\times a`$ group variable with unit-determinant identity blocks on the $`a-g_{\rm act}`$ inactive groups and leaves the square reduced matrix $`B=QJH_E^{-1}D\in F_8^{g_{\rm act}\times g_{\rm act}}`$ acting on $`Y\in E^{g_{\rm act}\times g_{\rm act}}`$ via

```math
\mathcal L(Y)=Y+\theta BY^\top,\qquad
 \det\mathcal L=\det(I_{g_{\rm act}}+\theta B)
                 \det(I_{\binom{g_{\rm act}}{2}}+\theta^2\textstyle\bigwedge^2 B).
```

Triangularize $`B`$ over an algebraic closure. Diagonal terms contribute $`1+\theta\lambda_i`$ and unordered pairs contribute $`1+\theta^2\lambda_i\lambda_j`$, proving the formula. For binary characteristic, invertibility may be checked entirely over $`F_8`$ by applying the reciprocal minimal polynomial of $`\theta`$ to $`B`$ and that of $`\theta^2`$ to $`\bigwedge^2B`$. For the quadratic case these polynomials are $`1+X+a_0X^2`$ and $`1+X+a_0^2X^2`$. For the quartic case they are $`1+X+X^2+\mathtt{0x06}X^4`$ and $`1+X+X^2+(\mathtt{0x06})^2X^4`$. Enumeration of $`\sum_{k=6}^{24}\binom{k+6}{6}=2628783`$ supports with both component tests gives no singular operator. This independent finite calculation concerns the specified matrices and does not establish a general theorem for arbitrary twists.

**Theorem 9.2 (Transposed-parity MDS uniqueness).** Let $`F`$ be finite, $`E/F`$ a field extension, $`a=2^d`$ with $`d\ge1`$, and $`V`$ an MDS check matrix. Suppose every column of $`V,U,P`$ sums to one, and $`\deg\min_F(\gamma^2)=a`$. Two arrays satisfying (30) and agreeing outside at most $`r`$ nodes are equal. In characteristic two one may instead require $`\deg\min_F(\gamma)=a`$. For $`a=2`$ the general-field variant requires $`\gamma^2\notin F`$.

*Proof mechanism.* Enlarge the erased support to $`r`$ nodes. Since $`V_E`$ is invertible, the homogeneous difference reduces, after multiplication by $`U_E`$, to $`Y+\gamma BY^\top=0`$ with $`B=U_EV_E^{-1}P`$. Unit column sums give the corresponding unit-sum identity for $`B`$. Substituting the transpose relation yields $`Y=\gamma^2BYB^\top`$.

The formal proof uses commuting endomorphisms and Cayley–Hamilton reduction to extract a simultaneous eigenvalue obstruction from a hypothetical nonzero solution. The unit-sum condition supplies the distinguished eigenvalue one. The finite-field degree argument for the remaining eigenvalues and their composita excludes the required product of degree $`2^d`$. In characteristic two the Frobenius automorphism preserves the extension degree. The quadratic specialization uses the two-dimensional obstruction directly. Consequently $`Y=0`$ and the original difference is zero. ∎

Note first that the systematic encoder equivalence (31) holds whenever $`V=[I_r\mid V_D]`$, $`U_PP=I_a`$, and $`1-\gamma^2\ne0`$, without requiring MDS $`V`$ or unit column sums. For flat single-node repair, specialize $`U`$ to the group-incidence matrix $`U_{g,i}=\mathbf{1}_{{\rm grp}(i)=g}`$ with $`1\le a`$, let $`f`$ be the failed node in group $`g={\rm grp}(f)`$, and let $`S_{\rm omit}`$ be a set of omitted helpers strictly outside group $`g`$ ($`f\notin S_{\rm omit}`$ and $`{\rm grp}(i)\ne g`$ for all $`i\in S_{\rm omit}`$). Suppose $`A\in F^{a\times r}`$ annihilates every column of $`V`$ in $`S_{\rm omit}`$ ($`(AV)_{:,i}=0`$ for $`i\in S_{\rm omit}`$), $`AP`$ is invertible over $`F`$, and $`\gamma\notin F`$. Restricting the projected check equations to plane $`g`$ leaves a rank-one column update: for $`1\le a`$, $`R_0\in F^{a\times a}`$, and column $`w`$,

```math
\det(\gamma R_0+we_g^\top)
 =\gamma^a\det R_0+
  \gamma^{a-1}\det(R_0^{(g\leftarrow w)}).
```

Multilinearity proves the formula; because $`\det R_0=\det(AP)\ne0`$ and $`\gamma\notin F`$, the operator is invertible and uniquely determines $`X_f`$ from all surviving same-group full shards ($`X_i`$ for $`i\ne f`$, $`{\rm grp}(i)=g`$) together with plane $`g`$ from every non-omitted foreign helper ($`X_{i,g}`$ for $`i\notin S_{\rm omit}`$, $`{\rm grp}(i)\ne g`$). When group $`g`$ has size $`M`$, $`a\le r`$, $`M+(r-a)\le n`$, and $`|S_{\rm omit}|=r-a`$, the exact helper volume is

```math
\frac{B_{\rm flat}}S=M-1+\frac{n-M-(r-a)}a .
```

For rack aggregation let $`1\le m`$, $`a=2m`$ racks with $`U_{g,i}=\mathbf{1}_{{\rm grp}(i)=g}`$, and $`b(\lambda,x)=(1,x,\ldots,x^{m-1}, \lambda,\lambda x,\ldots,\lambda x^{m-1})^\top`$. Suppose $`(A_QV)_{:,i}=q_i b(\lambda_{{\rm grp}(i)},x_i)`$. Given all surviving host-rack full shards ($`i\ne f`$, $`{\rm grp}(i)={\rm grp}(f)`$) and, from every remote rack $`h\ne{\rm grp}(f)`$, the $`m`$ weighted plane-$`{\rm grp}(f)`$ moments $`\sum_{i:{\rm grp}(i)=h,\,q_i\ne0}q_ix_i^jX_{i,{\rm grp}(f)}`$ for $`0\le j \lt m`$ (reading zero bytes from helpers with $`q_i=0`$), unique recovery of $`X_f`$ follows from the same determinant identity either when $`A_QP`$ is invertible and $`\gamma\notin F`$, or when $`\det(A_QP)=0`$, replacing column $`{\rm grp}(f)`$ of $`A_QP`$ by $`q_fb(\lambda_{{\rm grp}(f)},x_f)`$ yields an invertible matrix, and $`\gamma\ne0`$.

In the five-moment single-corrupt-remote-disk extension let $`m=4`$ ($`a=8`$ racks, $`U_{g,i}=\mathbf{1}_{{\rm grp}(i)=g}`$). The shift matrix $`N_c`$ has ones at $`(0,1),(1,2),(2,3),(4,5),(5,6),(6,7)`$, entry $`c`$ at $`(7,3)`$, and zero elsewhere. Then $`N_c^5=0`$ and $`(N_c^4)_{4,3}=c`$ (so $`N_c`$ has nilpotency index at most $`5`$, and exact index $`5`$ whenever $`c\ne0`$), and for $`x\ne0`$,

```math
(xI_8-N_c)b(\lambda,x)
 =x^4e_3+x^4(\lambda-c/x)e_7 .
```

Whenever all $`x_i\ne0`$ and the scalar error tags $`i\mapsto\lambda_{{\rm grp}(i)}-c/x_i`$ are injective across nodes, a nonzero single-disk shifted syndrome uniquely determines both the remote disk index and its nonzero amplitude. End-to-end corrupted-transcript uniqueness additionally requires projections $`(AV)_{:,i}=b(\lambda_{{\rm grp}(i)},x_i)`$ and $`(A_{\rm shift}V)_{:,i}=x_ib(\lambda_{{\rm grp}(i)},x_i)`$, intertwining $`A_{\rm shift}P=N_c(AP)`$, invertible $`AP`$, $`\gamma\notin F`$, exact surviving host-rack shards, and five unweighted remote moments per remote rack $`h\ne{\rm grp}(f)`$ corrupted by at most one remote disk ($`{\rm grp}(i_{\rm err})\ne{\rm grp}(f)`$) contributing the correlated geometric moment error $`x_{i_{\rm err}}^j\delta`$ across $`0\le j \lt 5`$ (arbitrary independent corruption of the five aggregated moments lies outside the theorem).

**Complete TransposedParityMds declaration inventory.** All 19 names are relative to `TransposedParityMds`.

**L01** `transposed_parity_mds_unique_recovery` Finite-field power-of-two dimension ($`a=2^d`$) uniqueness in Theorem 9.2 under MDS $`V`$, unit column sums of $`V,U,P`$, and $`\deg\min_F(\gamma^2)=a`$.

**L02** `transposed_parity_mds_charTwo` Characteristic-two specialization replacing $`\deg\min_F(\gamma^2)=a`$ with $`\deg\min_F(\gamma)=a`$.

**L03** `transposed_parity_mds_quadratic` Two-plane ($`a=2`$) uniqueness over an arbitrary base field under $`\gamma^2\notin F`$.

**L04** `systematic_codeword_iff` Exact systematic encoder equivalence (31) under $`V=[I_r\mid V_D]`$, $`U_PP=I_a`$, and $`1-\gamma^2\ne0`$.

**L05** `det_smul_add_colOuterBasis` Rank-one column-update determinant identity for $`1\le a`$ over commutative algebras.

**L06** `det_smul_one_add_colOuterBasis` Identity-matrix specialization $`\det(\gamma I_a+we_g^\top)=\gamma^{a-1}(\gamma+w_g)`$.

**L07** `flat_single_node_repair_unique` Unique recovery of $`X_f`$ for $`U_{g,i}=\mathbf{1}_{{\rm grp}(i)=g}`$ ($`1\le a`$) from surviving same-group shards and non-omitted foreign plane-$`{\rm grp}(f)`$ reads under foreign-only $`S_{\rm omit}`$, $`(AV)_{:,S_{\rm omit}}=0`$, invertible $`AP`$, and $`\gamma\notin F`$.

**L08** `flatRepairVolume_eq_formula` Closed-form volume $`(M-1)+(n-M-(r-a))/a`$ under $`1\le a\le r`$, $`M+(r-a)\le n`$, group size $`M`$, and $`|S_{\rm omit}|=r-a`$ foreign omissions.

**L09** `flat_T16_repair_bandwidth` Exact $`139/16`$ shard-equivalent volume for $`64+16`$ ($`a=16`$, $`M=5`$, zero omissions).

**L10** `flat_T8_repair_bandwidth` Exact $`67/4`$ shard-equivalent volume for $`64+16`$ ($`a=8`$, $`M=10`$, eight omitted foreign nodes).

**L11** `rack_single_node_repair_unique` Unique recovery for $`2m`$-rack $`U_{g,i}=\mathbf{1}_{{\rm grp}(i)=g}`$ ($`1\le m`$) from surviving host-rack shards and $`m`$ weighted remote-rack moments per remote rack under $`(A_QV)_{:,i}=q_ib(\lambda_{{\rm grp}(i)},x_i)`$ and the two-branch $`(A_QP,\gamma)`$ regularity condition.

**L12** `rack_T8_cross_rack_bandwidth_achieves_cutset` Balanced eight-rack ($`64+16`$, $`m=4`$) cross-rack volume and single-rack-entry MSR cut-set bound both equal $`7/2`$.

**L13** `rackShiftMatrix_nilpotent` Proves $`N_c^5=0`$ and $`(N_c^4)_{4,3}=c`$ (nilpotency index at most $`5`$, and exact index $`5`$ when $`c\ne0`$).

**L14** `rack_error_tag_identity` Two-coordinate shifted check identity $`(xI_8-N_c)b(\lambda,x)=x^4e_3+x^4(\lambda-c/x)e_7`$ for $`x\ne0`$.

**L15** `rack_five_moment_error_localization` For $`x_i\ne0`$ and injective tags $`\lambda_{{\rm grp}(i)}-c/x_i`$, a nonzero single-disk shifted error syndrome uniquely identifies the disk and amplitude.

**L16** `rack_five_moment_corrupt_repair_unique` Under $`AV=b`$, $`A_{\rm shift}V=xb`$, $`A_{\rm shift}P=N_c(AP)`$, invertible $`AP`$, $`\gamma\notin F`$, $`x_i\ne0`$, injective tags, surviving host-rack shards, and single-remote-disk geometric moment corruption $`x_{i_{\rm err}}^j\delta`$ ($`0\le j \lt 5`$), uniquely determines $`X_f`$ and either zero error or $`(i_{\rm err},\delta)`$.

**L17** `nonvacuous_flat_T16_64_plus_16` Existential $`F_8=\operatorname{GF}(256)`$ Vandermonde witness satisfying the $`64+16`$ Flat-T16 MDS, systematic, and flat-repair hypotheses.

**L18** `nonvacuous_flat_T8_64_plus_16` Constructive $`\operatorname{GF}(256)`$ witness for $`64+16`$ Flat-T8 with eight omitted foreign helpers per group and invertible projections.

**L19** `nonvacuous_rack_T8_64_plus_16` Constructive balanced $`\operatorname{GF}(256)`$ Rack-T8 witness with distinct nonzero labels and four-moment repair projections.

The three non-vacuity theorems establish feasibility over $`\operatorname{GF}(256)`$: L17 witnesses the Flat-T16 repair and MDS hypotheses via an existential Vandermonde construction at the $`64+16`$ geometry of Profile 230 (the production normalized inverse-difference coefficient matrix and `e16_gamma()` extension-field parameters are separately specified and checked in the implementation), while L18 and L19 witness the formal eight-plane Flat-T8 and four-moment Rack-T8 models (the stronger five-moment corruption theorem L16 retains its additional intertwining hypothesis $`A_{\rm shift}P=N_c(AP)`$).

### 9.5. Broad Parametric and Hardware Generalizations

Shared axes can be assigned to more groups, digits, and physical plane permutations. Alternative coupling scalars and twists require full coupled-matrix certification. The general transposed family permits other MDS checks and group functions satisfying the column and degree conditions of Theorem 9.2. The formula for $`a=2^d`$ does not automatically certify arbitrary plane counts, including the six-plane component of Profile 106.

Scalar, SIMD, and GPU realizations can fuse uncoupling with systematic multiplication. FPGA and ASIC implementations can map the paired involution to XOR and constant-multiplication networks. SmartNICs and DPUs can compute rack moments near the source. CXL memory placement can separate full-shard helpers from sparse plane reads. Every realization must respect the wire permutation and the distinction between transferred symbols and physical sectors.

*Source locations.* Lynx `docs/math/01`, `02`, `03`, and `06`; `src/profiles/clay/clay_reference.cpp`; `src/profiles/clay_r6/clay_r6_engine.cpp`; `tests/clay_r6/test_clay_r6.cpp`; `src/wire/lynx_wire.cpp`; and `proofs/transposed_parity_mds/`.

## 10. [INV-L2] Bounded Syndrome Probes, PAIR16 Omission Scheduling, and Fused Pair-Q4 Verification

### 10.1. The Innovation

This section distinguishes three optimizations with different units of cost. The designation SPLAT is used here for the single-projection locator discussion. The verified $`4(b-1)+1`$ expression counts syndrome probe evaluations in `lrc_ec.cpp`. The pinned sources do not establish it as a general physical single-plane-access bound for Clay.

**Deterministic singleton probing.** For Profile 300 with $`(k,\ell,h)=(32,4,4)`$ and no erasures, let $`b`$ independent syndrome basis columns be $`B_0,\ldots,B_{b-1}`$. A probe is

```math
V(x)=\sum_{j=0}^{b-1}x^jB_j .
```

When at most four active local groups each contribute a nonzero local syndrome polynomial of degree at most $`b-1`$, the dedicated singleton locator uses $`4(b-1)+1`$ distinct probe points for $`1\le b\le4`$. The resulting counts are $`1,5,9,13`$.

For a successful singleton probe, let $`\delta_g`$ be the local syndrome of each active group and undo the global normalization using $`W`$ from Section 11. Apply the inverse of the $`16`$-power Frobenius, namely the $`4096`$-power map on $`F_{16}`$, $`j`$ times to global moment $`j`$. Construct each local column by starting at $`\delta_g`$ and iterating $`v\gets(a_gv)^{4096}`$. Solve the resulting square system on the active groups. Match each recovered weight against the nine possible local slots, including the local XOR parity. Verify all four global moments before submitting the support candidate to authenticated acceptance.

**PAIR16.** The dual-erasure schedule is explicitly selected by `LYNX_PAIR` for Profile 101 with $`k=16`$, $`r=4`$, $`n=20`$, and `LYNX_SHARED_ROTATE`. Sort the failed nodes $`e_0 \lt e_1`$ and compute

```math
i(e_0,e_1)=\frac{e_0(39-e_0)}2+e_1-e_0-1 . \tag{32}
```

The immutable table `kClay101Shared16PairOmit[190][2]` holds two byte-sized omitted survivor IDs for each pair. Its size is exactly $`190\cdot2=380`$ bytes.

For a pair of failures $`E`$ and an omission pair $`O`$, use the four-erasure support $`Q=E\cup O`$. Let $`H`$ be the full $`64\times320`$ byte-field check matrix in logical plane coordinates. For surviving nodes $`J=\{0,\ldots,19\}\setminus Q`$, recovery is

```math
X_E=\Pi_E H_Q^{-1}H_JX_J , \tag{33}
```

where $`\Pi_E`$ selects the 32 target coordinates. The two omitted nodes need not be published. The plan supplies full-shard ranges for exactly 16 surviving helpers.

An equivalent table-generation algorithm enumerates every four-node support, computes its inverse, and scores each of its six choices of target pair by

```math
C(E,O)=\operatorname{nnz}\bigl(\Pi_EH_{E\cup O}^{-1}H_J\bigr). \tag{34}
```

For each target pair retain the least score, breaking ties lexicographically on the omitted pair. The number of nonzero coefficients includes unit coefficients.

If two survivors are unavailable under the caller's resident and region constraints, the planner omits those two. With one additional unavailable survivor outside the preferred pair, it retains the first default omission and substitutes the unavailable survivor, sorting the result. More than two blocked survivors causes `LYNX_NEED_MORE_DATA`. Such constrained schedules retain four-erasure correctness without claiming the unconstrained cost minimum.

**Fused Pair-Q4 verification.** Reorder active groups by plane-digit stride, placing the parity stride last. Assemble each group's real-coordinate permutation, physical plane pointers, and coefficient families $`H`$, $`cH`$, and $`(1+c)H`$. Accumulate the uncoupled Vandermonde syndrome over a strip. The grouped dispatcher divides each same-stride run into chunks of two until at most three groups remain. For the final verification chunk with $`\alpha=16`$ and strip length at most 64 bytes, it invokes `encode_fused_pair_q4` with a nonzero-syndrome reduction. Other chunks use the ordinary grouped kernels.

The grouped verification path requires a complete plane range and sufficient aligned scratch. It rounds usable strip length down to a multiple of 64, caps it at 2048 bytes, and selects grouped execution when the resulting capacity is at least 512 bytes. Smaller scratch or partial plane ranges use the matrix-vector verification path. The actual final strip may be shorter than the allocated capacity.

### 10.2. Algorithmic Impact

The PAIR16 lookup requires constant schedule-table storage. The ordinary two-loss AUTO and FULL tests use 18 helpers, whereas the opt-in PAIR16 schedule uses 16. Its logical read volume is $`16S`$ instead of $`18S`$, a reduction of $`2/18=11.11\%`$. For the tested full-range aligned scheduling convention the physical byte count is $`16\cdot4096\lceil S/4096\rceil`$.

The finite schedule space contains

```math
\binom{20}{4}=4845\ \text{quadruples},\qquad
 \binom{20}{2}=190\ \text{target pairs},\qquad
 \binom{18}{2}=153\ \text{omissions per target}.
```

There are $`4845\cdot6=190\cdot153=29070`$ candidate scores. An independent enumeration of the source-defined matrix and the compiled table found all 4845 quadruples nonsingular and all 190 table entries equal to the lexicographically first global minimum of (34). For example, target $`\{0,1\}`$ omits $`\{2,3\}`$ and has 1424 nonzero survivor-to-target coefficients. Counting the selected identity columns as well would give 1456, a different convention.

The grouped verifier uses a $`4\alpha`$-row syndrome workspace and can reduce its last eligible group chunk without a separate scan of the completed syndrome. The dispatch source registers scalar, SSSE3, AVX2, AVX2-GFNI, AVX-512, AVX-512-GFNI, and NEON variants. The available release CSVs do not isolate the incremental speedup from this final-chunk fusion.

### 10.3. Downstream Application(s)

A $`16+4`$ NVMe stripe with dual-drive failure can exclude two additional busy or inaccessible survivors while still contacting 16 helpers. The same omission mechanism accommodates maintenance windows and deterministic I/O limits. Fused verification is useful for frequent small-strip scrubbing. The singleton-probe method supports a different workload, namely sparse errors distributed among the four local groups of a $`32+4+4`$ stripe.

### 10.4. Proved Theorems and Machine-Checked Formalizations

**Proposition 10.1 (Four-group non-cancellation).** If each active local group contributes a nonzero polynomial of degree at most $`b-1`$ and at most four groups are active, then $`4(b-1)+1`$ distinct field points suffice to obtain a probe on which no active local syndrome vanishes.

*Proof.* Each polynomial has at most $`b-1`$ distinct roots. Their union has cardinality at most $`4(b-1)`$. One further distinct point escapes the union. The bound is sharp for the unrestricted polynomial model when disjoint root sets of the indicated sizes can be chosen. Additional algebraic restrictions can reduce the number of probes needed on a particular stripe. ∎

**Proposition 10.2 (PAIR16 correctness and finite optimality).** For the specified $`16+4`$ Profile 101 matrix, the default PAIR16 schedule recovers both requested nodes using 16 complete helpers. The table minimizes (34) over the 153 possible survivor omission pairs for each target pair.

*Finite certificate and reconstruction procedure.* Construct $`H_{\rm sys}`$ as in Section 9. For node $`i=4g+j`$ and plane $`z`$, place its diagonal contribution in rows $`4z,\ldots,4z+3`$. When the position is off-diagonal, use $`(1+c)H_{{\rm sys},:,i}`$ in those rows and $`cH_{{\rm sys},:,4g+z_d}`$ in the four rows of plane $`z+(j-z_d)4^d`$. This is the source function `build_shared16_node_block_raw`.

For each sorted quadruple, reduce $`[H_Q\mid H]`$ over $`\mathbb{F}_{2^8}`$ with modulus $`\mathtt{0x11D}`$. Require 64 pivots. For each chosen pair of 16-row target blocks count nonzeros in the 256 survivor columns. Compare the minimum and omitted indices against the table at (32). The exhaustive counts above result. Invertibility and the parity equations give (33). The test suite additionally decodes each quadruple with 64-byte subpackets, compares reconstructed bytes, and examines the AUTO, FULL, and PAIR schedules for all 190 pairs. ∎

The source unit test checks quadruple decoding and schedule properties. The global nonzero-minimum calculation is the separate matrix enumeration specified here. Neither result is one of the 19 transposed-parity Lean declarations. Similarly, the grouped syndrome computation is justified by linearity of (26) and the parity checks. It has no separate advertised Lean theorem.

### 10.5. Broad Parametric and Hardware Generalizations

For $`n`$ nodes, $`r`$ parities, and $`e`$ actual failures, a planner may omit $`r-e`$ additional survivors whenever the resulting $`r`$ block columns are invertible. Possible cost objectives include nonzero coefficients, distinct multiplier constants, sector unions, network distance, and helper load. Changing the objective requires regenerating the table and its optimality certificate.

For $`g`$ active syndrome polynomials of degree at most $`b-1`$, $`g(b-1)+1`$ distinct evaluations give the analogous sufficient bound when the field contains enough points. Accelerator implementations can evaluate these projections concurrently. SIMD and GPU reductions, FPGA and ASIC compare trees, and SmartNIC or DPU repair planners can share compiled schedules. CXL-resident tables may be indexed by geometry and erasure mask with the selected wire profile bound to every schedule.

*Source locations.* Lynx `src/profiles/clay/clay_engine.hpp`, `clay_engine.cpp`, especially the omission table and `clay_run_grouped_stage1_q4`; `clay_kernels_dispatch.cpp`; `tests/clay/test_clay_pair16.cpp`; and `src/profiles/lrc/lrc_ec.cpp`.

## 11. [INV-L3] Sum-Rank and Cauchy Local Repair with Authenticated Verify-Then-Commit

### 11.1. The Innovation

A locally repairable code (LRC) with geometry $`(k,\ell,h)`$ has $`k`$ data shards, $`\ell`$ local XOR parities, and $`h`$ global parities [35, 36, 37, 39]. The public fields `cfg.k`, `cfg.l`, and `cfg.r` represent these three quantities. Partition the data into balanced contiguous groups $`D_g`$ and define

```math
L_g=\sum_{i\in D_g}D_i,\qquad H_g=D_g\cup\{L_g\}.
```

For an erased set $`I`$ and global parity set $`\mathcal P`$ define the excess count

```math
\Delta(I)=|I\cap\mathcal P|+
 \sum_{g=0}^{\ell-1}\max(0,|I\cap H_g|-1). \tag{35}
```

One erased coordinate per affected local group is eliminated through its local equation.

**Profile 300, MR-SumRank.** The common constraints are $`1\le\ell\le k`$, $`1\le h\le4`$, and $`k+\ell+h\le256`$. Write $`k_{\max}=\lceil k/\ell\rceil`$. The field-selection precedence is as follows.

| Order | Condition | Field | $`Q`$ | $`\gamma`$ | $`\eta`$ |
| :--- | :--- | :--- | :--- | :--- | :--- |
| 1 | $`k_{\max}\le15,\ \ell\le14,\ h\le2`$ | $`F_8`$ | 16 | $`\mathtt{0x02}`$ | $`\mathtt{0x98}`$ |
| 2 | $`k_{\max}\le15,\ \ell\le14,\ 3\le h\le4`$ | $`F_{16}`$ | 16 | $`\mathtt{0x0104}`$ | $`\mathtt{0x0098}`$ |
| 3 | $`h\le2,\ k_{\max}\le255,\ \ell\le254`$ | $`F_{16}`$ | 256 | $`\mathtt{0x0104}`$ | $`\mathtt{0x0002}`$ |

Use the first applicable row. A geometry matching none is unsupported. The quadratic field is $`F_8[u]/(u^2+u+\mathtt{0x20})`$. Both active LRC profiles use one logical plane, linear layout, minimum stored shard size 64 bytes, and stored sizes divisible by 64. Profile 300 selects one- or two-byte symbols according to the table.

Define

```math
M_j(a,v)=a^{(Q^j-1)/(Q-1)}v^{Q^j},\quad 0\le j<h,\qquad
 M(a,v)=(M_0,\ldots,M_{h-1})^\top .
```

For group $`g`$ and zero-based within-group data index $`i`$ use

```math
\begin{align}
a_g&=\gamma^g,\qquad x_i=\eta^i,\qquad
 v_i=\sum_{t=1}^h\gamma^{t-1}x_i^t, \\
W_{j,c}&=M_j(\gamma^\ell,\gamma^c),\qquad
 C_{g,i}=W^{-1}M(a_g,v_i). \tag{36}
\end{align}
```

The global parity vector is the sum of the data columns $`C_{g,i}`$ times their symbols. The extra conjugacy class $`\gamma^\ell`$ supplies the global normalization matrix.

**Profile 301, normalized Cauchy.** The exact geometry constraints are

```math
1\le\ell\le k,\quad1\le h\le4,\quad
 k+h+1\le256,\quad k+\ell+h\le256 .
```

All arithmetic uses $`F_8`$ with one-byte symbols. The global coefficients are

```math
C_{a,j}=\frac{(k+a+1)(k\oplus j)}
                    {k\big((k+a+1)\oplus j\big)},
 \quad 0\le a<h,\quad0\le j<k, \tag{37}
```

where integer labels are first formed and then interpreted as byte-field elements. This yields optimal distance $`h+2`$ without a universal maximal-recoverability guarantee.

**Authenticated reconstruction.** Let $`W_{32}`$ be SHA-256 of the canonical 64-byte wire descriptor. Let $`\Vert`$ denote byte concatenation. With NUL-terminated ASCII domain strings $`d_S=\texttt{LYNX-STRIPE-V1}`$ and $`d_L=\texttt{LYNX-LEAF-V1}`$, define

```math
\begin{align}
H_S={}&\operatorname{SHA256}\bigl(d_S\Vert W_{32}\Vert
  \operatorname{LE}_{64}(\mathrm{id})\Vert\operatorname{LE}_{64}(\mathrm{generation})
  \Vert D_0\Vert\cdots\Vert D_{k-1}\bigr), \\
H_L={}&\operatorname{SHA256}\bigl(d_L\Vert W_{32}\Vert
  \operatorname{LE}_{64}(\mathrm{id})\Vert\operatorname{LE}_{64}(\mathrm{leafGeneration}) \\
&\hspace{2.7em}\Vert\operatorname{LE}_{32}(\mathrm{node})
  \Vert\operatorname{LE}_{64}(\mathrm{offset})\Vert\operatorname{LE}_{64}(\mathrm{length})
  \Vert\mathrm{storedBytes}\bigr). \tag{38}
\end{align}
```

The prefixes including their terminating zero bytes have lengths 15 and 13. SHA-256 follows FIPS 180-4 [40]. Only systematic shard contents enter the full-stripe payload concatenation. Parity is additionally checked algebraically.

A verify-then-commit (VTC) transaction performs the following:

1. Validate dimensions, supported mode, descriptor binding, workspace, spans, and authentication metadata before payload access.
2. Stage candidate erasure and error reconstructions in private storage.
3. Check surviving data and all applicable parity equations over the full required ranges.
4. Compute the candidate full-stripe digest or the requested target-leaf digests.
5. Compare against trusted expected commitments and reject failed candidates without publishing shard output.
6. Scatter verified replacements into caller-visible buffers.

The multi-buffer SHA-256 implementation processes independent preimages in parallel. It supports 16-lane AVX-512, eight-lane AVX2, four-lane SSSE3 or NEON, and scalar execution. Each stripe keeps its original sequential SHA-256 message order. Parallelism between independent preimages does not change the digest definition. The partial-repair path verifies staged targets before scattering them. The public batch repair interface returns a status per job after cross-job overlap preflight. It does not establish an all-jobs-or-none durable transaction.

**Authenticated PMDS search.** For `LYNX_EC_AUTH_PMDS`, the active Profile 300 requires a full-stripe SHA-256 authentication descriptor. Write $`S_e`$ for known erasures and $`E`$ for unknown errors. The acceptance budget for a nonempty candidate error support is

```math
\Delta(E\cup S_e)\le h-1 . \tag{39}
```

Pure erasures allow $`\Delta(S_e)\le h`$. A separate exception allows up to $`h`$ unknown global-parity errors when there are no erasures and all candidate error nodes are global parities.

Candidate discovery includes generalized multi-column syndrome localization, low-weight support search, projected syndrome matching, and the specialized singleton method of Section 10. At most eight independent syndrome basis columns are retained. The general no-erasure probe counts are

```math
N_{\rm probe}(b)=
 \begin{cases}
 1&b=1,\\
 19&2\le b\le4,\\
 29&5\le b\le8.
 \end{cases}
```

The mixed three-error search uses projected basis dimension at most three and one probe for dimension one, otherwise 19. The standard maximum-error constraint, rank tests, all-lane verification, and authentication still govern acceptance. The numerical budget alone does not ensure locator coverage.

### 11.2. Algorithmic Impact

A single lost data or local node can be repaired using the other members of its augmented group. Global recovery first removes one pivot per affected local group, leaving $`\Delta(I)`$ excess coordinates. The global field system has at most four rows in the active profiles. The larger cost is streaming shard data.

For $`(10,2,4)`$, one-thread cold 1 MiB single-data-loss rows in the Lynx shootout read five helpers, 1280 sectors and 5242880 bytes for either active LRC. Measured CPU goodput is $`73.6758`$ GB/s for Profile 300 and $`72.9317`$ GB/s for Profile 301. For $`(12,2,2)`$ with 1 MiB shards, the integrity summary records a one-thread cold `AVX512_GFNI` authenticated one-error VTC observation of 11637986 ns, within-radius recovery rate $`1.0000`$, and maximum rejected mutated bytes zero. That summary cell contains one observation. It provides a workload example and cannot establish a population failure probability.

The stripe and leaf hash implementations use bounded segmented multi-buffer streams. Their full workspace cost must be taken from the selected operation's requirements, including candidate storage. Rejection atomicity concerns caller shard bytes and does not prohibit changes to designated diagnostic or scratch storage.

### 11.3. Downstream Application(s)

A multi-rack object store can place local XOR groups within failure domains and global parities across domains. Profile 300 supports every admissible excess-erasure pattern, while Profile 301 offers a one-byte arithmetic alternative when the distance guarantee is sufficient. A geographically distributed deployment can verify reconstructed objects against a separately protected generation manifest before promotion.

For malicious or Byzantine storage participants, the expected digests, stripe identities, and generations must originate from an independently authenticated and freshness-protected source. An unkeyed digest supplied by the same untrusted participant cannot by itself authenticate the object. The scheme protects candidate acceptance under the declared trust model and makes no guarantee of availability against arbitrary refusal to serve.

### 11.4. Proved Theorems and Machine-Checked Formalizations

**Theorem 11.1 (Excess-erasure recovery of Profile 300).** For the admitted domains and construction (36), every erasure set with $`\Delta(I)\le h`$ is recoverable. The minimum distance is $`h+2`$.

*Construction argument.* Eliminating a local erased pivot replaces remaining local evaluation vectors by differences with the pivot vector, using zero as the weight of the local parity slot. The powers $`x_i,\ldots,x_i^h`$ form the required Vandermonde difference system over $`\operatorname{GF}(Q)`$. Distinct within-group points and the extension basis give independence for each admissible local contribution. The group scalars occupy distinct Frobenius conjugacy classes. The linearized sum-rank MDS construction [39] gives full rank after every such independent within-group transformation with total remaining dimension at most $`h`$. The global normalization $`W^{-1}`$ preserves rank.

Any $`h+1`$ erased coordinates leave at most $`h`$ excess erasures. A pattern consisting of one data coordinate, its local parity, and all $`h`$ global parities has $`h+1`$ excess coordinates and is unrecoverable. Thus the distance is $`h+2`$. ∎

**Proposition 11.2 (Profile 301 distance and a non-MR witness).** The normalized Cauchy LRC has minimum distance $`h+2`$. For $`(k,\ell,h)=(12,2,2)`$ the erasure set $`\{0,3,8,11\}`$ has excess two but rank three in the four-column check system.

*Proof.* Adjoin the normalized all-ones check at field label $`k`$ to the $`h`$ global Cauchy rows. On data coordinates the resulting matrix has nonsingular admissible square minors. The sum of all local equations gives the all-ones data row when the local parity values are available. If a local parity is erased, at most $`h`$ other coordinates remain erased and the global Cauchy code recovers the missing data. Otherwise the adjoined row resolves up to $`h+1`$ erasures. The upper bound follows from the same data, local parity, and global parity pattern as for Profile 300.

For the stated witness eliminate one data coordinate in each affected group. The two remaining columns are $`C_{:,0}+C_{:,3}`$ and $`C_{:,8}+C_{:,11}`$ using (37). Their two-dimensional determinant vanishes and the reduced rank is one. Restoring the two local pivots gives rank three. The Profile 300 reduced rank is two. ∎

**Proposition 11.3 (Conditional probe coverage and VTC).** If $`b`$ syndrome basis columns span the relevant error contributions and each of $`e`$ active coordinates induces a nonzero polynomial of degree at most $`b-1`$, more than $`e(b-1)`$ distinct Vandermonde probes suffice to retain the entire support in one probe. A staged reconstruction whose publication is conditional on successful verification leaves caller shard output unchanged upon rejection.

*Proof.* The union of coordinate root sets contains at most $`e(b-1)`$ points. The first statement follows. For the second, all candidate writes precede publication in separate staged storage and every failure exits before the output scatter. The argument assumes validated nonoverlap and an unchanged input snapshot. ∎

The general probe schedule, for example, does not provide the root-count guarantee at $`e=b=6`$, since $`30 \gt 29`$. Authentication can reject an incorrect candidate without making the locator complete. The selected Lean packages contain no advertised LRC300, LRC301, SHA-256, or VTC implementation theorem. The formal transposed-parity results do not extend automatically to these profiles.

### 11.5. Broad Parametric and Hardware Generalizations

The sum-rank construction extends to suitable $`\operatorname{GF}(q^m)`$ fields with enough distinct conjugacy classes and independent within-group coordinates. Multiple local parities require a corresponding local rank and excess-budget definition. Alternative Cauchy normalizations must preserve the required minors. An implementation can use scalar arithmetic, SIMD multi-buffer hashing, GPU batches, FPGA field engines, ASIC integrity pipelines, or DPU-local candidate staging.

Expected commitments may be supplied through authenticated manifests, a trusted metadata service, or a separately protected commitment hierarchy. CXL-visible output requires an explicit visibility barrier. Persistent recovery additionally requires a crash-consistent publication protocol outside the in-memory VTC contract.

*Source locations.* Lynx `docs/math/04-lrc-sumrank-and-cauchy.md`, `05-vtc-integrity-and-references.md`, `src/profiles/lrc/lrc_active.cpp`, `lrc_ec.cpp`, `src/integrity/lynx_sha256.cpp`, `lynx_sha256.hpp`, `src/api/lynx_api.cpp`, and `include/lynx/lynx.h`.

## 12. Cross-Cutting Machine-Checked Formal Verification Ledger and Systems Generalization Summary

### 12.1. Formalization scope and reproducibility

The selected proof packages pin Lean `v4.35.0-rc2` with Mathlib. The following counts refer to distinct advertised theorem names in the comparator manifests. They exclude internal helper lemmas, definitions, and duplicated statement or solution declarations.

| Namespace | Ledger | Count | Formalized scope |
| :--- | :--- | :--- | :--- |
| `WirehairV3Bounds` | W01–W06 | 6 | Binary pencil root bounds, small-field collapse and Frobenius invariance |
| `WirehairV3Bounds` | W07–W12 | 6 | Singular-$`B`$ binary deflation and cyclic Krylov companion chains |
| `WirehairV3Bounds` | W13–W18 | 6 | Rabin certificates, unpadded tail fields, two-stage Schur recovery and witness |
| `TowerLchShardEc` | C01–C05 | 5 | Subspace polynomials and Cantor chains |
| `TowerLchShardEc` | C06–C10 | 5 | Quadratic and quartic tower collapse |
| `TowerLchShardEc` | C11–C15 | 5 | MDS, duality and multi-lane uniqueness |
| `TowerLchShardEc` | C16–C20 | 5 | Moebius, Forney and degree tests |
| `TowerLchShardEc` | C21–C22 | 2 | Symbolic non-vacuity witnesses |
| `TowerLchShardEc` | C23–C35 | 13 | Cauchy, updates, transforms, rank and solvers |
| `TransposedParityMds` | L01–L06 | 6 | MDS, systematic encoding and determinant identities |
| `TransposedParityMds` | L07–L10 | 4 | Flat repair uniqueness and volumes |
| `TransposedParityMds` | L11–L16 | 6 | Rack repair and remote error conditions |
| `TransposedParityMds` | L17–L19 | 3 | Finite-field existence witnesses |
| **Native total** |  | **72** | $`18+35+19`$ advertised declarations |

The Wirehair package advertises 18 theorems and 17 public definitions (16 `def` declarations and one `abbrev`), accompanied by 18 constructive ground witnesses in `AxiomAudit.lean` and zero `native_decide` dependencies. The Cheetah package advertises 35 theorems and provides 12 core definitions. The Lynx package advertises 19 theorems.

Each proof package contains `Challenge.lean`, `Solution.lean`, the namespace implementation modules, `comparator.json`, and `formalization.yaml`. Wirehair and Lynx additionally supply compile-time axiom and manifest audit modules (`AxiomAudit.lean`), whereas Cheetah supplies source and metadata validators (`scripts/check-lean-sources.py` and `scripts/validate-formalization.rb`) together with its comparator verification workflow (`scripts/verify-comparator.sh`). Each package is also mirrored on a standalone `Apache-2.0` orphan root branch (`palomar/wirehair-v3-bounds`, `palomar/tower-lch-shard-ec-v2`, and `palomar/transposed-parity-mds-v2`) for direct Palomar Registry intake. Transitive axioms are restricted to the standard Lean set `propext`, `Quot.sound`, and `Classical.choice`, verified locally across Lean's default kernel (`v4.35.0-rc2`), `leanchecker`, `nanoda`, and `con-ron`.

The declaration inventories above were checked against both the challenge and solution sources. Machine-checked proofs certify the mathematical theorem statements and explicit finite-field witnesses; they do not claim external Palomar Registry acceptance or machine verification of the C++ binaries. A reproducer can use the pinned toolchain, build the corresponding Lake project, and execute its supplied comparator verification script in an isolated build environment.

### 12.2. Source snapshots and empirical evidence

The following immutable Git object identifiers specify the source material and standalone Palomar proof branches used for this disclosure.

| Repository | Git commits (mainline and standalone Palomar proof root) |
| :--- | :--- |
| Wirehair | `faefaf038c7e01deb3c64cfee819e256274ffdf0` (`palomar/wirehair-v3-bounds`: `c0d3d5b7ce318f0a8797266726926c316ba8dc5c`) |
| Cheetah | `5bbb744651a5fa923e7559047e29d3e6fbc7c49e` (`palomar/tower-lch-shard-ec-v2`: `f3bfa81aa6ae105329985684d213eec9bfda608d`) |
| Lynx | `c1d3107a57499d9ee6a7ef618ed00df65466d13a` (`palomar/transposed-parity-mds-v2`: `9c7256b281e6dd176ff9f47ed9f79c8cc7884855`) |

The primary benchmark records below are relative to each repository root (under `results/` and `docs/`).

| Family | Artifact | Interpretation |
| :--- | :--- | :--- |
| Wirehair | `results/wh3_final_release_9980x.csv`, `results/wh3_vs_raptorq_9980x.csv` | Cold and warm throughput, batch emission, solve, full decode, RFC 6330 comparison, arena and live-memory ratios |
| Cheetah | `results/cheetah_10plus6_shootout_9980x.csv`, `docs/BENCHMARKS.md` | Storage $`10+6`$ warm and cold throughput, single-erasure repair, and $`2^{24}`$-coordinate multi-thread throughput summary |
| Cheetah | `results/full_range_16m.csv` | Field-engine detail, burst and random decode, workspace and thread counts |
| Cheetah | `results/cheetah_v11_odd_s_update.csv` | Incremental goodput, caller workspace and odd-size cases |
| Cheetah | `results/shard_ec_benchmarks.csv`, `docs/benchmark_tables.md` | Verification, multi-error location and correction, and workspace tables |
| Lynx | `results/lynx_10plus6_shootout_9980x_r6.csv`, `results/lynx_10plus6_8t_9980x_r6.csv` | One-thread and eight-thread cold and warm CPU time, helper count and sectors |
| Lynx | `results/summary/axis1_io_extents_summary.csv` | Per-geometry physical and logical repair volumes |
| Lynx | `results/summary/axis7_integrity_summary.csv` | Integrity workloads, observation counts and rejected mutation |

The x86 measurement platform identified in the benchmark documentation is an AMD Ryzen Threadripper 9980X. GB/s denotes $`10^9`$ bytes per second. KiB and MiB denote $`2^{10}`$ and $`2^{20}`$ bytes. Wirehair cold encoding includes initialization, solving, and the requested repair emission. Prepared batch emission counts generated repair payload. Cheetah update goodput credits the equivalent protected data stripe. Lynx CPU goodput and planned sector traffic describe different resources. The Lynx summary tables retain pinned baseline run identifiers; their presence in the pinned repository establishes the provenance of those measurements without claiming a fresh rerun of every unaltered summary axis.

The independent calculations reported here comprise the four-term Wirehair model sweep, irreducibility checks of the eight Wirehair lane polynomials, the Profile 101 quadruple and omission-cost enumeration, and the Profile 106 finite-width matrix tests. These calculations verify algebraic properties of the disclosed parameters. The throughput values are transcribed from the indicated repository records.

### 12.3. Wire and implementation generalization

The canonical Lynx descriptor is 64 bytes, little-endian, with the following fields from `include/lynx/lynx.h`.

| Offsets | Widths | Contents |
| :--- | :--- | :--- |
| 0–3 | 4 bytes | ASCII `LYNX` |
| 4–11 | $`4\times16`$ bits | Wire version, code family, profile, layout |
| 12–31 | $`5\times32`$ bits | Layout parameter, $`k`$, global parity count, local parity count, $`\alpha`$ |
| 32–39 | 64 bits | Stored shard byte count |
| 40–55 | $`4\times32`$ bits | Field tag, ring parameter, generator tag, group tag |
| 56–63 | $`2\times32`$ bits | Reserved words, both zero |

Cheetah's externally visible shard geometry and chosen field granularity must be shared by participants. Its internal SIMD packet size is distinct from its external field-symbol granularity. The pinned API admits positive multiples of the selected one-, two-, or four-byte field granularity, using internal tail staging where required. The Wirehair descriptor and exact packet length contract were specified in Section 5.

The following generalization principles apply across the portfolio.

1. **Coefficient equivalence.** A coordinate permutation, change of basis, or field isomorphism must conjugate all coefficients, payload coordinates, and corresponding verification equations consistently.
2. **Schedule equivalence.** Gaussian elimination, factored panels, companion recurrences, FFT butterflies, and merged coefficient products may be reordered only across established dependencies.
3. **Memory equivalence.** Scratch lifetimes may overlap when the associated phases cannot execute concurrently. Immutable plans may be shared, while each worker requires disjoint writable regions or an equivalent synchronization mechanism.
4. **Hardware equivalence.** Scalar CPUs, SIMD instruction sets, GPU kernels, FPGAs, ASICs, SmartNICs, DPUs, and CXL-attached memory systems can realize the same linear maps. Fixed-multiplier LUTs, carry-less products, XOR circuits, and table-free affine maps are interchangeable only when their represented field maps agree.
5. **Acceptance equivalence.** A faster solver must preserve rank guards, unused-equation checks, bounded-distance conditions, metadata binding, and the applicable commit barrier. Hardware acceleration cannot enlarge a mathematical correction radius.
6. **Framing equivalence.** Alternative packet identifiers, negotiated fields, variable headers, pre-established descriptors, and storage layouts can carry these constructions. A change that alters coefficient generation or serialized interpretation requires distinct version or profile identification.

The proposed hardware embodiments are enabling descriptions of additional realizations. Performance measurements in this paper apply only to the indicated software and benchmark configurations.

## 13. Prior Art Positioning, Academic Citations, and Attribution

The disclosures build on established coding theory. LT and Raptor codes provide the precoded fountain setting [7, 8, 9, 10]. The distinguishing Wirehair combination presented here consists of bounded exact support weight, permanent-inactive hubs, slabbed binary elimination, structured heavy scatter, a binary matrix pencil, compact companion-chain inversion, and unequal-degree tail fields.

Classical RS evaluation, Cauchy inversion, additive FFTs, the LCH basis, and existing fast erasure algorithms [23, 24, 25, 26, 27, 28] provide the mathematical setting for Cheetah. The disclosed combinations include the specific tower evaluation domain, strict stage-collapse characterization, zero-virtual-padding recovery, transposed normalization, guarded incremental transforms, and verified multi-lane syndrome correction.

Regenerating codes and coupled layers [32, 33, 34] motivate the distributed storage constructions. The disclosed embodiments include shared plane digits, specific extension twists, heterogeneous plane sizes, transposed check equations, finite omission schedules, and authenticated candidate handling. The LRC constructions use the established locality, partial-MDS and sum-rank literature [35, 36, 37, 38, 39].

Split-nibble SIMD Galois-field table-lookup multiplication and its subsequent open-source storage history follow the published literature and public patent and litigation records [12, 14, 13, 15, 16]. The public patent and standards records are cited solely to establish technical context and historical motivation for open defensive disclosure.

The innovation identifiers designate technical disclosures and their combinations. They make no determination of patent priority, novelty over every earlier publication, essentiality of a patent to a standard, or ownership of any particular claim. An archival publication should preserve this manuscript, its publication date, and the identified source snapshots together so that each disclosed embodiment remains independently reviewable.

## References

1. United States Code, Title 35, § 102, *Conditions for patentability; novelty*. [Statutory text](https://www.law.cornell.edu/uscode/text/35/102).
2. European Patent Office, *European Patent Convention, Article 54, Novelty*. [Convention text](https://www.epo.org/en/legal/epc/2020/a54.html).
3. World Intellectual Property Organization, *Regulations under the Patent Cooperation Treaty, Rule 33, Relevant Prior Art for the International Search*. [Rule 33.1](https://www.wipo.int/en/web/pct-system/texts/rules/r33).
4. C. Berrou, A. Glavieux, and P. Thitimajshima, "Near Shannon limit error-correcting coding and decoding: Turbo-codes. 1," *IEEE International Conference on Communications*, 1993, pp. 1064–1070. [doi:10.1109/ICC.1993.397441](https://doi.org/10.1109/ICC.1993.397441).
5. C. Berrou, *Error-correction coding method with at least two systematic convolutional codings in parallel, corresponding iterative decoding method, decoding module and decoder*. [US5446747A](https://patents.google.com/patent/US5446747A/en), granted August 29, 1995. French priority April 23, 1991, [FR9105280A](https://patents.google.com/patent/FR2675971B1/fr).
6. Qualcomm and France Telecom, *Qualcomm Enters France Telecom's Turbo Codes Licensing Program for 3G Applications*, November 2003. [Joint licensing announcement](https://www.qualcomm.com/news/releases/2003/11/qualcomm-enters-france-telecoms-turbo-codes-licensing-program-3g).
7. M. Luby, "LT codes," *Proceedings of the 43rd Annual IEEE Symposium on Foundations of Computer Science*, 2002, pp. 271–280.
8. A. Shokrollahi, "Raptor codes," *IEEE Transactions on Information Theory*, vol. 52, no. 6, pp. 2551–2567, 2006.
9. M. Luby, A. Shokrollahi, M. Watson, and T. Stockhammer, *Raptor Forward Error Correction Scheme for Object Delivery*, IETF RFC 5053, October 2007. [RFC Editor](https://www.rfc-editor.org/rfc/rfc5053).
10. M. Luby, A. Shokrollahi, M. Watson, T. Stockhammer, and L. Minder, *RaptorQ Forward Error Correction Scheme for Object Delivery*, IETF RFC 6330, August 2011. [RFC Editor](https://www.rfc-editor.org/rfc/rfc6330).
11. Qualcomm Incorporated, *Statement about IPR Related to RFC 6330*, IETF Intellectual Property Rights Disclosure 2554. [Disclosure and licensing conditions](https://datatracker.ietf.org/ipr/2554/).
12. Intel Corporation, *Method and apparatus for parallel table lookup using SIMD instructions*. U.S. application 10/612,592, filed July 1, 2003. [US20040054879A1](https://patents.google.com/patent/US20040054879A1/en), published March 18, 2004. [US7739319B2](https://patents.google.com/patent/US7739319B2/en), granted June 15, 2010.
13. StreamScale, Inc., *Accelerated erasure coding system and method*. U.S. application 13/341,833, filed December 30, 2011. [US8683296B2](https://patents.google.com/patent/US8683296B2/en), granted March 25, 2014.
14. J. S. Plank, K. M. Greenan, and E. L. Miller, "Screaming fast Galois field arithmetic using Intel SIMD instructions," *11th USENIX Conference on File and Storage Technologies (FAST '13)*, February 2013, pp. 299–306. [FAST 2013 paper](https://www.usenix.org/conference/fast13/technical-sessions/presentation/plank_james_simd).
15. J. S. Plank et al., *GF-Complete: A Comprehensive Open Source Library for Galois Field Arithmetic*, University of Tennessee, Technical Report CS-13-703, accompanying patent assertion notice. [Report and notice](https://web.eecs.utk.edu/~jplank/plank/papers/CS-13-703.pdf).
16. *StreamScale, Inc. v. Cloudera, Inc. et al.*, No. 6:21-cv-00198, United States District Court for the Western District of Texas. [Case and patent record summary](https://www.patsnap.com/resources/blog/litigation/streamscale-v-cloudera-240m-erasure-coding-patent-verdict-patsnap/).
17. 3GPP, *Study on New Radio Access Technology*, Technical Report 38.912, Release 18. [ETSI TR 138 912 V18.0.0](https://www.etsi.org/deliver/etsi_tr/138900_138999/138912/18.00.00_60/tr_138912v180000p.pdf), 2024.
18. European Telecommunications Standards Institute, *ETSI Guide on Intellectual Property Rights*. [IPR guide and declaration framework](https://www.etsi.org/images/files/IPR/etsi-guide-on-ipr.pdf).
19. J. Bentley and R. Floyd, "A sample of brilliance," *Communications of the ACM*, vol. 30, no. 9, pp. 754–757, 1987.
20. D. Lemire, "Fast random integer generation in an interval," *ACM Transactions on Modeling and Computer Simulation*, vol. 29, no. 1, article 3, 2019.
21. M. Albrecht, G. Bard, and W. Hart, "Algorithm 898: Efficient multiplication of dense matrices over GF(2)," *ACM Transactions on Mathematical Software*, vol. 37, no. 1, 2010.
22. M. O. Rabin, "Probabilistic algorithms in finite fields," *SIAM Journal on Computing*, vol. 9, no. 2, pp. 273–280, 1980.
23. I. S. Reed and G. Solomon, "Polynomial codes over certain finite fields," *Journal of the Society for Industrial and Applied Mathematics*, vol. 8, no. 2, pp. 300–304, 1960.
24. S. Schechter, "On the inversion of certain matrices," *Mathematical Tables and Other Aids to Computation*, vol. 13, no. 66, pp. 73–77, 1959.
25. D. G. Cantor, "On arithmetical algorithms over finite fields," *Journal of Combinatorial Theory, Series A*, vol. 50, no. 2, pp. 285–300, 1989. [doi:10.1016/0097-3165(89)90020-4](https://doi.org/10.1016/0097-3165(89)90020-4).
26. S. Gao and T. Mateer, "Additive fast Fourier transforms over finite fields," *IEEE Transactions on Information Theory*, vol. 56, no. 12, pp. 6265–6272, 2010.
27. S.-J. Lin, W.-H. Chung, and Y. S. Han, "Novel polynomial basis and its application to Reed–Solomon erasure codes," *55th Annual IEEE Symposium on Foundations of Computer Science*, 2014, pp. 316–325. [FOCS 2014 paper](https://ieee-focs.org/FOCS-2014-Papers/6517a316.pdf).
28. C. Chen, S.-J. Lin, N. Tang, Y. S. Han, S. Cai, L. Yu, Z. Li, B. Bai, and B. Bai, "Two fast erasure decoding algorithms for Reed–Solomon codes based on LCH-FFT," *IEEE Transactions on Information Theory*, vol. 72, no. 6, pp. 3784–3798, 2026. [doi:10.1109/TIT.2026.3685291](https://doi.org/10.1109/TIT.2026.3685291).
29. G. D. Forney, Jr., "On decoding BCH codes," *IEEE Transactions on Information Theory*, vol. 11, no. 4, pp. 549–557, 1965.
30. E. R. Berlekamp, *Algebraic Coding Theory*, McGraw-Hill, 1968.
31. J. L. Massey, "Shift-register synthesis and BCH decoding," *IEEE Transactions on Information Theory*, vol. 15, no. 1, pp. 122–127, 1969.
32. A. G. Dimakis, P. B. Godfrey, Y. Wu, M. J. Wainwright, and K. Ramchandran, "Network coding for distributed storage systems," *IEEE Transactions on Information Theory*, vol. 56, no. 9, pp. 4539–4551, 2010.
33. M. Vajha et al., "Clay codes: Moulding MDS codes to yield an MSR code," *16th USENIX Conference on File and Storage Technologies*, 2018. [FAST 2018 paper](https://www.usenix.org/conference/fast18/presentation/vajha).
34. M. Ye and A. Barg, "Explicit constructions of high-rate MDS array codes with optimal repair bandwidth," *IEEE Transactions on Information Theory*, vol. 63, no. 4, pp. 2001–2014, 2017.
35. P. Gopalan, C. Huang, H. Simitci, and S. Yekhanin, "On the locality of codeword symbols," *IEEE Transactions on Information Theory*, vol. 58, no. 11, pp. 6925–6934, 2012.
36. C. Huang, H. Simitci, Y. Xu, A. Ogus, B. Calder, P. Gopalan, J. Li, and S. Yekhanin, "Erasure coding in Windows Azure Storage," *USENIX Annual Technical Conference*, 2012. [ATC 2012 paper](https://www.usenix.org/conference/atc12/technical-sessions/presentation/huang).
37. P. Gopalan, C. Huang, B. Jenkins, and S. Yekhanin, "Explicit maximally recoverable codes with locality," *IEEE Transactions on Information Theory*, 2014. [Publication record](https://www.microsoft.com/en-us/research/publication/explicit-maximally-recoverable-codes-with-locality-2/).
38. M. Blaum, J. L. Hafner, and S. Hetzler, "Partial-MDS codes and their application to RAID type of architectures," *IEEE Transactions on Information Theory*, vol. 59, no. 7, pp. 4510–4519, 2013.
39. U. Martínez-Peñas and F. R. Kschischang, "Universal and dynamic locally repairable codes with maximal recoverability via sum-rank codes," *IEEE Transactions on Information Theory*, vol. 65, no. 12, pp. 7790–7805, 2019. [arXiv:1809.11158](https://arxiv.org/abs/1809.11158).
40. National Institute of Standards and Technology, *Secure Hash Standard*, FIPS PUB 180-4, August 2015. [NIST publication](https://csrc.nist.gov/pubs/fips/180-4/upd1/final).
41. C. A. Taylor, *Wirehair*, source snapshot `faefaf03` (standalone Palomar Registry branch `palomar/wirehair-v3-bounds` snapshot `c0d3d5b7`). [Source, WirehairV3Bounds formalization, mathematical specification, test vectors, and benchmarks](https://github.com/catid/wirehair/tree/faefaf038c7e01deb3c64cfee819e256274ffdf0).
42. C. A. Taylor, *Cheetah-RS*, source snapshot `5bbb7446` (standalone Palomar Registry branch `palomar/tower-lch-shard-ec-v2` snapshot `f3bfa81a`). [Source, TowerLchShardEc formalization, and measurements](https://github.com/catid/cheetah/tree/5bbb744651a5fa923e7559047e29d3e6fbc7c49e).
43. C. A. Taylor, *Lynx distributed storage erasure coding*, source snapshot `c1d3107a` (standalone Palomar Registry branch `palomar/transposed-parity-mds-v2` snapshot `9c7256b2`). [Source, TransposedParityMds formalization, and measurements](https://github.com/catid/lynx/tree/c1d3107a57499d9ee6a7ef618ed00df65466d13a).
