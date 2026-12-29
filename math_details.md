# Where can I check the math behind Wirehair?

To see a complete recovery, [do the XORs by hand](codec_details.md) or [trace the real solver](math.md) with the same four source words. The chapters below follow one packet ID all the way to reconstructed bytes.

## Which chapter answers my question?

| I want to know… | Start with |
| --- | --- |
| Why do both peers pick the same five or six blocks? | [1. The fountain and its precode](docs/math/01-fountain-model-and-precode.md) |
| How many losses do the first repairs cover? | [Seed-zero coverage](docs/math/01-fountain-model-and-precode.md#which-losses-does-seed-zero-cover) · [Estimates and their limits](docs/math/01-fountain-model-and-precode.md#how-often-will-the-first-k-packets-suffice) |
| What happens when no equation has just one unknown? | [2. Peeling and binary elimination](docs/math/02-peeling-m4ri-and-panels.md) |
| Can the decoder reconstruct only the missing originals? | [Projecting the output](docs/math/02-peeling-m4ri-and-panels.md#can-we-reconstruct-only-the-missing-packets) |
| Why can a chain of weighted equations share a single division? | [3. Binary pencils and Krylov chains](docs/math/03-binary-pencil-and-krylov.md) |
| Can the solver find a candidate even if the data disagree? | [Tall systems](docs/math/03-binary-pencil-and-krylov.md#why-does-a-square-solve-suffice-for-a-tall-system) · [Residual checks](docs/math/03-binary-pencil-and-krylov.md#what-if-the-packets-disagree) |
| Why does a 9-byte repair need no padding? | [4. Word sizes, rank and parallel execution](docs/math/04-unpadded-tail-and-parallel.md) |
| When is it safe to overwrite a received packet? | [Validation and output](docs/math/04-unpadded-tail-and-parallel.md#when-can-the-decoder-overwrite-a-received-packet) |

## What do the symbols mean?

One row describes an equation. One column describes an intermediate block. The same equations act independently at each word position, so most derivations show just one word per block.

| On the wire | Meaning |
| --- | --- |
| $`B_{\rm msg},S`$ | Message length and nominal packet payload in bytes |
| $`K=\lceil B_{\rm msg}/S\rceil`$ | Number of originals, from 2 through 262,144 |
| $`R`$ | Number of distinct packets in the solve, including repairs |
| $`Y`$ | The packet values, ordered as the rows of $`G`$ |
| $`\ell,t`$ | Number of eight-byte words and remaining special word length, $`S=8\ell+t`$ |
| $`\theta`$ | Residue of $`X`$ modulo the word's irreducible polynomial. Its bit pattern is 2. |
| $`\oplus`$ | XOR, also addition and subtraction in these fields |

<details>
<summary>How do the columns and rows fit together?</summary>

| Graph | Meaning |
| --- | --- |
| $`s,h`$ | Counts of sparse binary checks and weighted heavy checks |
| $`N=K+s+h`$ | Number of intermediate blocks in $`D`$ |
| $`a,p`$ | Initially active columns and permanently deferred hubs, $`a+p=N`$ |
| $`G,H`$ | Packet support rows and sparse precode rows |
| $`A,B`$ | The two binary halves of the $`h`$ heavy equations, $`A\oplus\theta B`$ |
| $`m,J`$ | Buckets per group and the $`3m\times N`$ matrix assigning each column to three buckets |
| $`R_A,R_B`$ | Binary bucket tags, with $`A=R_AJ`$ and $`B=R_BJ`$ |

</details>

<details>
<summary>What survives each elimination?</summary>

| Solver | Meaning |
| --- | --- |
| $`P_0,u`$ | Peeled and deferred column counts, $`P_0+u=N`$ |
| $`L,F`$ | Unit lower triangular pivot block and the map from deferred values to peeled corrections |
| $`q,r`$ | Rows and rank of the residual binary matrix $`H_{\rm res}`$ |
| $`Q,U_p`$ | Binary row transform and the free-variable coefficients of the residual pivots |
| $`f=u-r`$ | Number of free variables to pass to the weighted solve |
| $`q_{\rm chk}=q-r`$ | Binary consistency checks after reduction |
| $`A_f,B_f`$ | The $`h\times f`$ binary halves after substitution |
| $`\nu,m_c`$ | Directions eliminated from the pencil and remaining width, $`\nu+m_c=f`$ |
| $`L_c,T`$ | A binary left inverse of $`B_c`$ and the core transition matrix $`T=L_c A_c`$ |
| $`c,L_i,p_i`$ | Chain count, length and monic recurrence polynomial of chain $`i`$ |

In Chapter 2, $`T`$ denotes stacked tags. In Chapter 3, $`T`$ is the transition matrix and $`L`$ denotes the length of one chain. The Lean companion definitions write that dimension as $`L+1`$.

</details>

## Which parts have machine-checked proofs?

The [Lean package](proofs/wirehair_v3_bounds/README.md) proves 18 statements about binary pencils, companion recurrences, irreducible polynomials, word partitions and elimination. It includes an example that separates an eight-bit field from all eight fields used by the codec.

The proofs cover algebra under explicit hypotheses. The [row sampler](codec/v3/wh3_prf.cpp), [solver implementation](codec/v3/wh3_pencil_solver.cpp), [seed table](codec/v3/wh3k002_seed_table.hpp) and [reference vectors](test/vectors/wirehair_v3_reference_vectors.json) let you check how those hypotheses apply in the library.

## References and credits

The four chapters above build on the following literature:

- **Fountain codes ([Chapter 1](docs/math/01-fountain-model-and-precode.md#further-reading)):** M. Luby, *LT Codes*, FOCS (2002); A. Shokrollahi, *Raptor Codes*, IEEE Transactions on Information Theory (2006). ([RFC 6330](https://www.rfc-editor.org/rfc/rfc6330) specifies a separate fountain code.)
- **Sampling and hashing ([Chapter 1](docs/math/01-fountain-model-and-precode.md#further-reading)):** J. Bentley and R. Floyd, *A Sample of Brilliance*, Communications of the ACM (1987); J.-P. Aumasson and D. J. Bernstein, *SipHash: A Fast Short-Input PRF*, INDOCRYPT (2012); D. Lemire, *Fast Random Integer Generation in an Interval*, ACM TOMACS (2019).
- **Binary elimination ([Chapter 2](docs/math/02-peeling-m4ri-and-panels.md#further-reading)):** V. L. Arlazarov, E. A. Dinic, M. A. Kronrod and I. A. Faradžev, *On Economical Construction of the Transitive Closure of a Directed Graph*, Soviet Mathematics Doklady (1970); M. Albrecht, G. Bard and W. Hart, *Algorithm 898: Efficient Multiplication of Dense Matrices over GF(2)*, ACM TOMS (2010).
- **Matrix pencils, Krylov chains and finite fields ([Chapter 3](docs/math/03-binary-pencil-and-krylov.md#further-reading) · [Chapter 4](docs/math/04-unpadded-tail-and-parallel.md#further-reading)):** F. Gantmacher, *The Theory of Matrices*, vol. 2, ch. XII (1959); M. Rabin, *Probabilistic Algorithms in Finite Fields*, SIAM Journal on Computing (1980); D. Wiedemann, *Solving Sparse Linear Equations over Finite Fields* (1986); P. Montgomery, *Speeding the Pollard and Elliptic Curve Methods of Factorization* (batch inversion, 1987); D. Coppersmith, *Solving Homogeneous Linear Equations over GF(2) via Block Wiedemann Algorithm* (1994); R. Lidl and H. Niederreiter, *Finite Fields*, 2nd ed. (1997).

[Scalar walkthrough](codec_details.md) · [SIMD and memory layout](simd_details.md) · [C and C++ integration](docs/USAGE.md) · [Measured costs](BENCHMARKS.md)
