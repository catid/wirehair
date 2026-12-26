# 3. How do the weighted equations close the system?

[Overview](../../math.md) · [Notation](../../math_details.md) · [Previous · Peeling](02-peeling-m4ri-and-panels.md) · [Next · Packet lengths and decoding](04-unpadded-tail-and-parallel.md)

Try these two equations. The numbers are small polynomial bit patterns, written in hexadecimal. The weight $`\theta`$ doubles a small value by shifting its bits left once.

```math
\begin{aligned}
 \theta x_0\oplus x_1 &= 4,\\
 x_0\oplus(\theta\oplus1)x_1 &= 5.
\end{aligned}
```

Multiply the second equation by $`\theta`$ and XOR it into the first. The $`x_0`$ terms cancel. We get

```math
(\theta^2\oplus\theta\oplus1)x_1=4\oplus\theta\cdot 5.
```

The left coefficient is `0x07` and the right side is `0x04 ⊕ 0x0A = 0x0E`. So $`x_1=2`$ and $`x_0=5\oplus4\oplus2=3`$. Check the first equation with `6 ⊕ 2 = 4`.

The important part is that **the divisor depends only on the equations**. Compute its inverse once, then reuse it at every position in a packet. A chain of 48 equations can use the same trick.

## Why does a matrix contain just one weight?

[Binary elimination](02-peeling-m4ri-and-panels.md) leaves $`f`$ free variables. XOR and binary changes of coordinates keep the heavy coefficients in their original set $`\{0,1,\theta,1\oplus\theta\}`$. The solver therefore receives a **matrix pencil**, a matrix depending linearly on one parameter.

```math
P(X)=A_f\oplus X B_f,\qquad
P(\theta)D_{\rm free}=b,\qquad
A_f,B_f\in\mathbb F_2^{h\times f},\quad 0\le f\le h\le48.
```

The opening example has $`B_f=I_2`$ and $`A_f`$ with rows $`(0,1)`$ and $`(1,1)`$. The general solver first handles any dependence in the columns of $`B_f`$. It then changes basis to get one or more chains like the example.

### What is a field word?

An ordinary eight-byte word encodes a polynomial, least significant byte first. Bit $`i`$ is the coefficient of $`X^i`$. Work in the field $`\mathbb F_2[X]/(g_{64})`$, with $`\theta`$ the residue class of $`X`$ and

```math
g_{64}(X)=X^{64}+X^4+X^3+X+1.
```

Adding is XOR. Multiplying by $`\theta`$ shifts left and replaces any departing top bit by `0x1B`. In unsigned 64-bit arithmetic the implementation of this operation, often called `xtime`, is

```math
\theta u=(u\ll1)\oplus
 \bigl(-(u\gg63)\mathbin{\&}\texttt{0x1B}\bigr).
```

For example, doubling `0x8000000000000000` gives `0x1B`. The only field property we need for the rank argument is that the defining polynomial is irreducible and has degree greater than $`h`$. [Chapter 4](04-unpadded-tail-and-parallel.md) checks the other word sizes.

## What if the weight matrix is singular?

If $`B_f`$ has a zero column, the corresponding variable has only binary coefficients. We can pivot on a 1 in that column. A dependency among several columns lets us manufacture the same situation.

Let $`A,B`$ denote the current active matrices. Find a nonzero binary vector $`v`$ with $`Bv=0`$. Compute $`a=Av`$.

| Result | Consequence |
| --- | --- |
| $`a=0`$ | A nonzero vector is killed by both halves. The active system lacks column rank for every choice of $`\theta`$. |
| $`a\ne0`$ | The combination of columns selected by $`v`$ has only binary coefficients. Use it as a pivot and remove one row and one column. |

The second operation is called **deflation**. Each step removes one unknown exactly. [`compile_pencil_schedule`](../../codec/v3/wh3_pencil_solver.cpp) repeats it until no columns remain or the remaining $`B`$ has full column rank.

### Why does deflation preserve the solutions?

Choose $`j`$ as the highest set bit of $`v`$ and $`i`$ as the highest set bit of $`a`$. Replace column $`j`$ of the identity by $`v`$ to obtain $`V`$.

Its action adds the $`j`$th component to the other coordinates selected by $`v`$. Since $`v_j=1`$, applying it twice restores the input.

Set $`x=Vz`$. Column $`j`$ of $`BV`$ is zero, and column $`j`$ of $`AV`$ equals $`a`$.

Let $`E`$ add row $`i`$ to the other rows selected by $`a`$. Both $`E`$ and $`V`$ are invertible over the binary field. We have

```math
 E B V e_j=0,\qquad E A V e_j=e_i.
```

Only row $`i`$ now mentions $`z_j`$, with coefficient 1. After solving the remaining rows and columns, recover

```math
 z_j=(Eb)_i\oplus
 \bigoplus_{k\ne j}\bigl((EAV)_{ik}\oplus\theta(EBV)_{ik}\bigr)z_k.
```

Undo the column change using $`x=Vz`$. This gives a bijection between solutions of the smaller system and solutions of the original one.

For the failure case $`a=0`$, lift the active null vector through all previous steps with zero right side. The lifted vector stays nonzero, though it may have extension-field entries. A binary null vector of the active matrix need not lift to a binary null vector of the initial matrix.

[`Wh3PencilSchedule`](../../codec/v3/wh3_kernels.hpp) stores the pivot row in `rec_piv_row`, the two transformations in `row_map` and `col_map`, and the remaining pivot coefficients in `upper_A` and `upper_B`. XOR the terms selected by `upper_B` first. One shift then handles all of them.

## Why does a square solve suffice for a tall system?

After $`\nu`$ steps, let $`m_c=f-\nu`$ be the remaining width. If $`m_c=0`$, back-substitution alone gives the candidate. Otherwise $`B_c`$ has full column rank and a binary left inverse $`L_c`$ with $`L_c B_c=I_{m_c}`$.

Multiplying the active equations by that left inverse gives

```math
 (T\oplus\theta I)z=y,\qquad
 T=L_c A_c,\qquad y=L_c b_c.
```

The determinant of $`T\oplus X I`$ is monic of degree $`m_c`$. No nonzero binary polynomial of degree at most 48 can vanish at an element whose minimal polynomial has degree 64. So the square system always has one solution **once this point is reached**.

If the original matrix was tall, the left inverse may discard constraints. This argument proves uniqueness of a **candidate**. It takes a residual check to establish existence.

For example, reducing the two rows $`\theta x=b_0`$ and $`x=b_1`$ to the first row alone would miss any disagreement in the second.

<details><summary>Where does the left inverse come from?</summary>

With a square invertible $`B_f`$ and no deflation, the solver has already reduced its columns while looking for dependencies. Clearing the lower bits of that echelon table produces the inverse directly.

Otherwise `compile_pencil_rect_fallback` reduces the remaining matrix using binary row operations. Applying the same operations to the identity gives $`L_c`$ in the rows corresponding to pivots. The schedule also keeps the indices of the surviving variables in `core_col_map`.

</details>

## How does a binary matrix turn into chains?

Start with a standard basis vector $`w_0`$ and keep applying $`T`$.

```math
 w_0,\quad w_1=T w_0,\quad w_2=T w_1,\quad \ldots
```

Keep each vector that adds a dimension. As soon as the next vector is an XOR of those already kept, record that dependency and close the chain. If the basis is incomplete, start another chain with the first standard basis vector outside the span.

Concatenating these **Krylov chains** gives an invertible binary matrix $`W`$. In this basis $`W^{-1}TW`$ is upper block triangular. Within a chain, each column except the last just advances to the next basis vector.

For a three-vector chain, the diagonal block has the companion form

```math
 C=\begin{pmatrix}
 0&0&c_0\\
 1&0&c_1\\
 0&1&c_2
 \end{pmatrix}.
```

The last column may also have entries in *earlier* chains. It has none in later chains because those vectors had yet to be chosen when this chain closed.

This is why the solver visits the chains **last to first**. Each finished chain contributes only its last unknown to earlier right sides.

<details><summary>How does the compiler find dependencies and the inverse basis?</summary>

`sift` reduces a candidate by its highest set bit. For each occupied pivot bit $`j`$, `ech_rv[j]` is an echelon vector and `ech_cm[j]` a mask of the original basis vectors whose XOR equals it.

If the remainder is nonzero, append the **original** vector to $`W`$. Record the remainder at its leading bit along with the accumulated mask XOR the bit for the new basis vector. If the remainder is zero, the accumulated mask describes exactly the closing dependency.

When all dimensions have pivots, clearing their lower bits in increasing pivot order transforms the echelon vectors into the identity. The matching masks become the columns of $`W^{-1}`$. The scheduled input map combines $`W^{-1}L_c`$ so that one binary map takes the transformed right side to chain coordinates.

`Wh3KrylovChain::desc` packs the dependency in bits 0–47, the start in 48–53 and the length in 54–59. Dependency bits before the start describe coupling to earlier chains. Bits within the chain give its own $`c_j`$.

</details>

## How can one multiplication solve an entire chain?

Take a chain of length $`L`$ after applying the contributions from all later chains. Call the local unknowns $`x_j`$ and right sides $`y_j`$. Let

```math
 p(X)=X^L\oplus\bigoplus_{j=0}^{L-1} c_j X^j.
```

This is the determinant of $`C\oplus X I`$. The equations are

```math
\begin{aligned}
 \theta x_0\oplus c_0 x_{L-1}&=y_0,\\
 x_{j-1}\oplus\theta x_j\oplus c_jx_{L-1}&=y_j
 \qquad (1\le j\lt L).
\end{aligned}
```

Multiply row $`j`$ by $`\theta^j`$ and XOR the rows together. Each interior term $`\theta^{j+1}x_j`$ occurs twice and cancels. That gives the same cancellation as in the two-row example.

```math
 p(\theta)x_{L-1}=\bigoplus_{j=0}^{L-1}\theta^j y_j.
```

| Operation | Calculation |
| --- | --- |
| Fold | Start at $`t=y_{L-1}`$. For $`j=L-2,\ldots,0`$, set $`t=y_j\oplus\theta t`$. |
| Scale | $`x_{L-1}=t\,p(\theta)^{-1}`$ |
| Work backward | For $`j=L-2,\ldots,0`$, set $`x_j=y_{j+1}\oplus\theta x_{j+1}\oplus c_{j+1}x_{L-1}`$. |

The fold uses Horner's rule, leaving scaling as the only general field product per lane in the chain. Both loops are empty for $`L=1`$. Since $`1\le L\le m_c\le h\lt64`$, the monic $`p`$ cannot vanish at $`\theta`$.

After all chains, apply $`W`$, scatter the surviving variables back to their positions and undo deflation in reverse. [`scalar_execute_pencil_64`](../../codec/v3/kernels/wh3_kernels_scalar.cpp) is a direct implementation of this calculation.

<details><summary>How many inversions does setup need?</summary>

For a 64-bit word, $`p(\theta)`$ is the bit for $`X^L`$ plus the chain's coefficient mask. There is no reduction because $`L\lt64`$. A singleton gives `0x02` or `0x03`, whose inverses are constants `0x800000000000000D` and `0xFFFFFFFFFFFFFFF6`.

For $`n`$ other values, the compiler builds prefix products, inverts their total with `gf64_inv_egcd_scalar` and walks backward. For two values $`a,b`$ and $`t=(ab)^{-1}`$, the inverses are $`bt`$ and $`at`$.

The same idea gives all $`n`$ inverses with one polynomial inversion and $`3(n-1)`$ field products when $`n\gt0`$. When $`n=0`$ no inversion is needed.

The resulting `p_theta_inv` values belong to the 64-bit field. The [tail calculation](04-unpadded-tail-and-parallel.md) uses the same polynomials and computes inverses in its own field.

</details>

### How much work does this save?

A dense 48 × 48 inverse applied directly would take 2,304 field products per lane. For $`c`$ chains, the recurrence uses $`c`$ general constant products and $`2(m_c-c)`$ shifts. Back-substitution adds one shift for each deflated pivot with a nonzero `upper_B` mask.

Thus `total_shifts` is $`2(m_c-c)+b`$ with $`b\le\nu`$, at most 94. This count excludes forming the weighted right side, checking residuals, binary projections and sparse XORs. Eight ordinary lanes share a 64-byte strip, so $`c`$ counts **vector by scalar products**, independent of the [instructions chosen](../../simd_details.md).

### Why do people quote about two chains?

The deterministic bound is $`0\le c\le m_c\le48`$. The zero matrix gives one singleton per dimension.

The following calculation instead assumes **a uniformly random binary transition matrix** of dimension $`d`$. The codec's distribution of $`T`$ is not assumed uniform.

In the quotient by completed chains, the next unexamined independent vector has a uniform image. After $`j`$ independent vectors of the current chain, that image lands in their span with probability $`2^{j-d}`$. A first chain of length $`i`$ therefore has probability

```math
 a_{d,i}=2^{i-d}\prod_{j=1}^{i-1}(1-2^{j-d}).
```

The closed span is invariant. Images of independent input directions outside it remain unexamined, so the induced map on the remaining quotient is uniform.

Write $`F_d(t)=\mathbb E[t^c]`$ and $`F_0(t)=1`$. Conditioning on the first length gives $`F_d(t)=t\sum_{i=1}^d a_{d,i}F_{d-i}(t)`$.

Split off length one at dimension $`d+1`$. The other probabilities are $`a_{d+1,i+1}=(1-2^{-d})a_{d,i}`$. Hence

```math
 F_{d+1}(t)=(1+(t-1)2^{-d})F_d(t),\qquad
 F_d(t)=t\prod_{j=1}^{d-1}(1+(t-1)2^{-j})\quad(d\ge1).
```

Differentiating at 1 gives $`\mathbb E[c]=2-2^{1-d}`$. Summing coefficients through degree three gives about 96.13% for both $`d=32`$ and $`d=48`$.

Deflation can change the actual dimension. Neither figure bounds the chain count of a particular packet set.

## What if the packets disagree?

For $`f=h`$, a successfully compiled square pencil is bijective. Every right side has a solution, so a heavy residual would reveal nothing. For $`f\lt h`$, test the candidate against **all original heavy rows**.

```math
 \Delta=b\oplus A_fD_{\rm free}\oplus\theta(B_fD_{\rm free}).
```

For $`f=0`$, this simply tests whether $`b=0`$. The binary check $`Q_{\rm bot}Y_{\rm res}=0`$ remains independent of the heavy check, including when $`f=h`$.

A nonzero residual during read-only validation gives `WirehairV3_CorruptPayload`. Satisfying the equations cannot establish that the sender intended those bytes. [Chapter 4](04-unpadded-tail-and-parallel.md) covers the all-original shortcut and the timing of writes.

### Further reading

- F. Gantmacher, *The Theory of Matrices*, vol. 2, chapter XII (1959), on matrix pencils. R. Lidl and H. Niederreiter, *Finite Fields*, second edition (1997), on polynomial representations.
- D. Wiedemann, *Solving Sparse Linear Equations over Finite Fields* (1986), and D. Coppersmith, *Solving Homogeneous Linear Equations over GF(2) via Block Wiedemann Algorithm* (1994), for related Krylov methods. Wirehair explicitly constructs its small basis.
- P. Montgomery (1987) introduced the batch inversion technique used in setup. The [Lean project](../../proofs/wirehair_v3_bounds/README.md) identifies the algebraic statements checked mechanically.

[Next · Why do seven bytes suffice?](04-unpadded-tail-and-parallel.md)
