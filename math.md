# Why does Wirehair recover the missing packets?

The [quick start](README.md#quick-start) sends four words and loses two. The receiver gets originals 0 and 3 plus repairs 4 and 5. How can two repairs, each an XOR of six words, tell us the exact values of words 1 and 2?

**Both ends know 62 extra equations with right side zero.** Together with the four received words they determine 66 intermediate words. The missing originals are two more XORs of those words.

[Try a smaller example by hand](codec_details.md) · [Chapter index and notation](math_details.md) · [Lean proofs](proofs/wirehair_v3_bounds/README.md)

## What do the sender and receiver agree on?

Let $`K`$ be the number of source blocks. The profile, seed and $`K`$ fix a set of $`s`$ sparse checks and $`h`$ weighted **heavy checks**. Each packet ID selects a short list of intermediate blocks, called its support.

For one word position, let $`D`$ be the vector of $`N=K+s+h`$ intermediate words. Stack the received words in $`Y`$ and their support rows in $`G`$. Both peers solve a system of this form.

```math
\begin{pmatrix}
G\\ H\\ A\oplus\theta B
\end{pmatrix}D
=
\begin{pmatrix}
Y\\0\\0
\end{pmatrix}.
```

| Rows | What they say | Four-word example |
| --- | --- | ---: |
| $`G`$ | XOR these intermediate words to get a packet | 4 |
| $`H`$ | XOR these intermediate words to get zero | 30 |
| $`A\oplus\theta B`$ | Add weighted intermediate words to get zero | 32 |

All four matrices $`G,H,A,B`$ contain bits, and the only extra weight is $`\theta`$, represented by the integer 2. In an ordinary 64-bit word, multiplying by $`\theta`$ shifts left one bit and XORs in `0x1B` if a one shifted out. Addition is XOR throughout.

The **sender** uses the first $`K`$ packet IDs and puts the source words in $`Y`$. This makes those packets systematic. The sender can now generate any repair by evaluating its row on $`D`$.

The **receiver** uses whichever rows arrived. If they determine $`D`$ uniquely, evaluating rows 1 and 2 recovers the lost words. Receiving all originals lets the decoder skip the algebra.

### How can the checks be dense if each packet reads only a few blocks?

The sender has already mixed the source data into $`D`$. A single intermediate word can depend on many sources. Each packet reads six intermediate blocks through $`K=1{,}024`$ and five above that.

Every intermediate block contributes to one bucket in each of three groups. If $`J`$ records these choices, $`JD`$ contains the XORs in the buckets. The heavy matrix factors as

```math
(A\oplus\theta B)D=(R_A\oplus\theta R_B)(JD).
```

Thus three bucket updates per contributing word feed many checks. There are at most 261 buckets and 48 checks. [Chapter 1](docs/math/01-fountain-model-and-precode.md) gives the row generator and the exact parameter schedule.

## How much work is left after XOR?

Defer some columns. A row with only one remaining active column can express it in terms of known data and deferred columns. To **peel** the row, record the expression and remove that column from its neighbors.

When peeling stalls, defer another column. Once all columns are peeled or deferred, ordinary binary elimination handles the remaining XOR equations. Only the variables still free need the weighted checks.

Here are the counts from [`compile_pc_system`](codec/v3/wh3_pencil_solver.cpp) for the default profile and seed 0. The last column shows what happens if the receiver stages an extra repair **before** trying to decode.

| Count | Send `0,1,2,3` | Receive `0,3,4,5` | Receive `0,3,4,5,6` |
| --- | ---: | ---: | ---: |
| Binary rows including sparse checks | 34 | 34 | 35 |
| Peeled pivots | 19 | 18 | 19 |
| Deferred columns $`u`$ | 47 | 48 | 47 |
| Remaining binary rows $`q`$ | 15 | 16 | 16 |
| Independent pivots among them $`r`$ | 15 | 16 | 16 |
| Free variables $`f=u-r`$ | 32 | 32 | 31 |
| Heavy equations | 32 | 32 | 32 |

In the middle column, **18 + 16 + 32 = 66**. The last column leaves one spare constraint.

The 32 heavy equations must supply **31 independent constraints** on the free variables in that case. Counting rows alone cannot tell us whether they do.

### Where does every extra equation go?

With $`R`$ received packets, the number of peeled pivots is $`N-u`$. Subtract those pivots from the $`R+s`$ binary equations.

```math
q=R+s-(N-u)=u-h+(R-K).
```

The binary solve leaves $`q-r`$ checks and $`u-r`$ unknowns. When $`f\le h`$, count the spare rows.

```math
\underbrace{q-r}_{\text{binary checks}}+
\underbrace{h-f}_{\text{extra heavy rows}}=R-K.
```

For exactly $`K`$ packets we need every binary pivot. If one is missing, $`f\gt h`$ and the heavy equations cannot make up the difference. [Chapter 2](docs/math/02-peeling-m4ri-and-panels.md) follows the substitutions and right sides.

## Why does the last solve take so few multiplications?

XORing equations changes their coefficients but keeps each one in the form $`a\oplus\theta b`$ for bits $`a,b`$. After substituting the binary pivots the **matrix pencil** is

```math
P(X)=A_f\oplus X B_f,\qquad P(\theta)x=b.
```

If $`B_f`$ has dependent columns, choose a nonzero binary vector $`v`$ with $`B_fv=0`$. If $`A_fv=0`$ too, the receiver cannot distinguish solutions that differ by $`v`$. Otherwise eliminate this direction using its purely binary pivot and repeat.

The remaining coefficient of $`\theta`$ has a binary left inverse. Apply it to get a square system with matrix $`T\oplus\theta I`$.

Follow a vector through $`v,Tv,T^2v,\ldots`$ until it depends on the preceding basis vectors. This builds a **Krylov chain**. Start another outside their span if necessary.

Each chain has a recurrence. Folding its right side with shifts and XORs leaves one division by a fixed polynomial evaluated at $`\theta`$.

Precompute the inverse once. One product by that inverse per word and a backward pass then solve the chain.

For `0,3,4,5` the solver eliminates one binary direction and gets **one chain of length 31**. The chain takes one general product and 60 doublings per word.

Recovering the eliminated variable takes one more doubling. These counts exclude forming the right side and applying the binary maps.

With packet 6 included there are two chains, of lengths 29 and 2. The chain count depends on the matrix. [Chapter 3](docs/math/03-binary-pencil-and-krylov.md) works a two-equation example and explains why a tall system also needs a consistency check.

## Why do seven-byte words preserve rank?

Every $`f\times f`$ minor of $`P(X)`$ has degree at most $`f\le h\le48`$ when it is nonzero. It cannot vanish at a root of an irreducible polynomial of degree greater than 48. A minor that is identically zero stays zero.

Wirehair uses eight-byte words and, if needed, one word of 7 or 9–14 bytes. The smallest field degree is 56.

**All word sizes therefore agree on full column rank.** They use the same binary decisions, with inverses computed in the appropriate field.

For example, a 17-byte repair uses 8 + 9 bytes.

A short final original is a separate issue. Its unwritten suffix counts as zeros inside the equations and only its actual bytes travel. [Chapter 4](docs/math/04-unpadded-tail-and-parallel.md) shows the partition and the checks before output is overwritten.

## When should a receiver ask for another packet?

Use the decoder result. With the default profile and seed 0, the first one or two repairs cover any one or two missing originals respectively at every supported $`K`$. [The coverage table](docs/math/01-fountain-model-and-precode.md#which-losses-does-seed-zero-cover) gives the larger guarantees at some sizes.

Arbitrary IDs can give dependent rows. The solver also has a finite budget for deferred columns. Either can lead to `WirehairV3_NeedMore`.

A square full-rank system can return a unique answer even for damaged data, so validate each packet before adding it.

[Build a receiver](docs/USAGE.md) · [See how SIMD runs the equations](simd_details.md) · [Explore the proofs and estimates](math_details.md)

## Papers and supporting material

For related work see the [paper on fountain codes and distributed storage](docs/papers/01_block_tower_storage_fec.pdf) ([source](docs/papers/01_block_tower_storage_fec.tex), [TDCommons](https://www.tdcommons.org/dpubs_series/14269), [Zenodo](https://doi.org/10.5281/zenodo.25497474)) and the [December 2026 addendum](https://doi.org/10.5281/zenodo.25765389) ([TDCommons #14576](https://www.tdcommons.org/dpubs_series/14576)).
