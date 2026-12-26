# 4. Why do seven bytes suffice?

[Overview](../../math.md) · [Notation](../../math_details.md) · [Previous · Weighted solve](03-binary-pencil-and-krylov.md) · [Hardware guide](../../simd_details.md)

Send 29 bytes, `01 02 03 … 1d` in hexadecimal. Choose `S = 9`, the default profile and seed 0. Drop IDs 1 and 2 of the four originals.

| Packet ID | Bytes on the wire | Result of `push_packet` |
| ---: | --- | --- |
| 0 | `01 02 03 04 05 06 07 08 09` | `NeedMore` |
| 3 | `1c 1d` | `NeedMore` |
| 4 | `54 fc 96 fe ba 5d 46 cc 32` | `NeedMore` |
| 5 | `1f d1 19 9e af 66 af b1 96` | `Success` |

Two different lengths matter. The field partition lets **every repair carry nine bytes**, even though an ordinary field word is eight. The framing lets **the final original carry just two bytes**, even though the smallest nominal packet is seven.

## Where does the final byte go?

A nine-byte packet could be split into an eight-byte word and one byte. But the small field for that one byte could change the rank of a weighted equation. Instead Wirehair treats all nine bytes as a single 72-bit field element.

For any nominal length $`S`$, [`wh3_split_sparse_lanes`](../../codec/v3/wh3_internal.hpp) uses $`\ell`$ ordinary eight-byte words and at most one tail of $`t`$ bytes. Write $`r=S\bmod8`$ for the remainder. The partition is

```math
t=\begin{cases}
 0 & r=0,\\
 7 & r=7,\\
 8+r & 1\le r\le6,
\end{cases}
\qquad \ell=(S-t)/8.
```

If $`1\le r\le6`$, the API minimum $`S\ge7`$ implies $`S\ge9`$. There is always one ordinary word available to combine with those remaining bytes.

| Nominal bytes | Ordinary words | Tail bytes | Check |
| ---: | ---: | ---: | --- |
| 7 | 0 | 7 | One 56-bit element |
| 8 | 1 | 0 | One 64-bit element |
| 9 | 0 | 9 | One 72-bit element |
| 63 | 7 | 7 | 56 + 7 bytes |
| 1,407 | 175 | 7 | 1,400 + 7 bytes |
| 1,408 | 176 | 0 | 22 complete 64-byte strips |
| 1,409 | 175 | 9 | 1,400 + 9 bytes |

The smallest field degree is 56. It exceeds the maximum of 48 heavy rows. Six bytes would give degree 48 and lose the strict inequality that the rank argument needs.

## Why do ordinary words and tails agree on rank?

Fix the packet IDs and graph. After [binary elimination](02-peeling-m4ri-and-panels.md), a pencil with $`f\le h`$ columns has full column rank precisely when at least one $`f\times f`$ minor is nonzero.

Before evaluating at the field element, each such determinant is a polynomial over $`\mathbb F_2`$ of degree at most $`f`$. A determinant term picks at most one linear factor per column.

Let $`g_\delta`$ be the irreducible polynomial for a word of $`\delta`$ bits and $`\theta_\delta`$ the class of $`X`$ in $`\mathbb F_2[X]/(g_\delta)`$. For any minor $`p`$,

```math
 p(\theta_\delta)=0
 \ \Longleftrightarrow\ g_\delta\mid p
 \ \Longleftrightarrow\ p=0,
 \qquad \deg p\le f\le h\le48\lt\delta.
```

So the **same minors vanish** at all eight widths. Every monic [companion polynomial](03-binary-pencil-and-krylov.md) also has degree at most 48, so its value is invertible at every width.

The solver reuses the peel order, binary maps, deflations and chain dependencies. It changes the field operations and the inverses. Equal rank does not imply equal numeric answers or equal consistency for damaged input.

### Which exact fields does the wire format use?

Bit $`i`$ of the low mask selects $`X^i`$. Include the leading term $`X^\delta`$ separately. Bytes appear in increasing degree order, with the constant coefficient in the low bit of the first byte.

| Bytes | Degree | Low mask | Lower terms of $`g_\delta`$ |
| ---: | ---: | --- | --- |
| 7 | 56 | `0x95` | $`X^7+X^4+X^2+1`$ |
| 8 | 64 | `0x1B` | $`X^4+X^3+X+1`$ |
| 9 | 72 | `0x5F` | $`X^6+X^4+X^3+X^2+X+1`$ |
| 10 | 80 | `0xAF` | $`X^7+X^5+X^3+X^2+X+1`$ |
| 11 | 88 | `0x3F` | $`X^5+X^4+X^3+X^2+X+1`$ |
| 12 | 96 | `0x6F` | $`X^6+X^5+X^3+X^2+X+1`$ |
| 13 | 104 | `0x1B` | $`X^4+X^3+X+1`$ |
| 14 | 112 | `0x39` | $`X^5+X^4+X^3+1`$ |

Eight bytes is the ordinary field. The other seven sizes come from `wh3_tail_low_poly`. The shared mask at 8 and 13 bytes still gives different polynomials because their degrees differ.

For each monic polynomial $`g`$ of degree $`\delta`$, Rabin's test checks

```math
 X^{2^\delta}\equiv X\pmod g,\qquad
 \gcd\bigl(g,X^{2^{\delta/q}}+X\bigr)=1
 \quad\text{for every prime }q\mid\delta.
```

The first condition restricts irreducible factors to degrees dividing $`\delta`$ and rules out repeated factors. The second excludes every proper divisor as a factor degree. See the [Lean certificates](../../proofs/wirehair_v3_bounds/WirehairV3Bounds/RabinCert.lean) and [scope of the proof](../../proofs/wirehair_v3_bounds/README.md).

<details><summary>How is the tail evaluated?</summary>

[`Wh3U128`](../../codec/v3/wh3_internal.hpp) holds one element in two 64-bit words. Only the low $`8t`$ bits are significant.

Multiplication builds a 16-entry table of polynomial multiples for a four-bit window. `wh3_tail_inv` has precomputed inverses for nonzero values below 16 and uses polynomial Euclid for larger ones.

[`tail_execute_pencil`](../../codec/v3/wh3_pencil_solver.cpp) reads the binary dependency mask for each chain and builds its polynomial. It can reuse the previous tail inverse when adjacent chains have the same polynomial. A 64-bit inverse from the ordinary schedule would generally give the wrong result.

</details>

## What happens to a short final original?

Given $`B_{\rm msg}`$ bytes and nominal length $`S`$, the last original has

```math
 K=\lceil B_{\rm msg}/S\rceil,\qquad
 S_{\rm final}=B_{\rm msg}-(K-1)S,\qquad
 1\le S_{\rm final}\le S.
```

All blocks use **the partition of the nominal length**. Internally the two-byte packet in the example represents `1c 1d 00 00 00 00 00 00 00`. This zero extension lets it share the other packets' 72-bit field without transmitting seven extra bytes.

| Interface | Length for the example |
| --- | --- |
| `encoder_emit_packet` for ID 3 | Writes 2 payload bytes |
| `decoder_reserve_slot` | Offers 9 bytes before the ID is known |
| `decoder_commit_slot` or `decoder_push_packet` for ID 3 | Requires exactly 2 bytes |
| External output capacity | At least `4 × 9 = 36` bytes |
| `decoder_message_view` or `decoder_recover` | Returns 29 bytes |
| `decoder_recover_block` for ID 3 | Returns 2 bytes |

A commit with the wrong length settles the reservation and returns `WirehairV3_InvalidSize`. Reserve another buffer before trying again. See the [C API](../../include/wirehair/wirehair_v3.h) and [receive example](../USAGE.md#how-do-i-receive-directly-into-the-decoder).

## When can the decoder overwrite a received packet?

A missing original's final position may already hold a repair. If the first attempt comes up short, the receiver will need that repair again. The [decoder](../../codec/v3/wh3_c_api.cpp) separates the decision to solve from the work that reuses input bytes.

Two shortcuts come first. Receiving all originals completes the message without checking surplus repairs against a compiled system. With a matching plan, a few losses may use a [small direct solve](../USAGE.md#when-can-i-reuse-a-plan).

If the direct solver must reconstruct a short final original, it first computes the part containing the implicit zero extension in scratch memory. Any nonzero byte in that extension gives `WirehairV3_CorruptPayload` before any missing block is written. This check can fail even with exactly $`K`$ packets.

The general path follows this order.

| Work | What can still prevent a write? |
| --- | --- |
| Compile the equations | Too few rows, too many inactive columns or deficient rank can give `WirehairV3_NeedMore`. Keep the staged packets. |
| Check consistency when required | A nonzero residual gives `WirehairV3_CorruptPayload`. Staged payloads remain intact. |
| Check relocation space | If too many buffers are reserved, there may be nowhere to put a displaced original. The capacity check can return `WirehairV3_PoolFull`. |
| Relocate, solve and store | Use the recorded equations to write missing originals. An unexpected execution failure after relocation invalidates the handle. |

A call to `commit_slot` can return `WirehairV3_NeedMore` even after the receiver has enough rank. It accepts the packet and normally leaves the solve for `try_decode`. The copying interface `push_packet` attempts that solve automatically on a new ID once the count reaches $`K`$.

### Which checks run before relocation?

[`pc_decoder_compile_impl`](../../codec/v3/wh3_pencil_solver.cpp) requests a read-only validation pass if there are leftover binary rows, fewer free variables than heavy rows, or a reservation in a source position. The first two cases account for all surplus equations after successful compilation.

| Condition | Required equality |
| --- | --- |
| $`q_{\rm chk}\gt0`$ | $`Q_{\rm bot}Y_{\rm res}=0`$ |
| $`f\lt h`$ | $`(A_f\oplus\theta B_f)D_{\rm free}=b`$ on all $`h`$ rows |
| $`f=0`$ | The heavy check reduces to $`b=0`$. |

The `checks_only` path tests the ordinary strips and the tail, stopping on failure. A square solve with an open reservation can still trigger this pass even though it has no independent consistency check. [The surplus tests](../../test/Wh3SurplusPrevalidateTest.cpp) exercise this distinction between accepting input, checking it and writing output.

`WirehairV3_CorruptPayload` latches until reinitialization. Outstanding reservations can still be aborted.

A conflicting duplicate instead gives `WirehairV3_DuplicateConflict` and leaves a completed message valid. After completion the decoder checks even an unseen repair against the decoded message when it can compile that check.

A consistent set of wrong packets could describe a different message. Check packet integrity before committing bytes. Use [the result table](../USAGE.md#what-should-i-do-with-each-result) to decide whether to retry or restart.

<details><summary>Why can a successful solve still have no message view?</summary>

The caller may have reserved the buffer for original 3 and then supplied original 3 elsewhere. The decoder must keep that reservation usable. It can keep the recovered original in an extra buffer until the reservation is settled.

While any source position is reserved, `message_view` returns `WirehairV3_NotReady`. Recovery into a distinct buffer can read from the backups, but in-place recovery into the external output must wait. Commit or abort the outstanding reservations before asking for a contiguous view.

Do not write to a reserved buffer concurrently with `try_decode`, `recover` or `recover_block`. The reservation can survive a solve even though the decoder temporarily moves bytes during that call.

</details>

## Why can workers solve different parts independently?

The matrix acts on rows of field elements. It never mixes two **word positions** in the same packet. For two groups of right sides $`Y_1,Y_2`$ over the same field and a common coefficient matrix $`M`$,

```math
 M[D_1\ D_2]=[Y_1\ Y_2]
 \quad\Longleftrightarrow\quad
 MD_1=Y_1\ \text{and}\ MD_2=Y_2.
```

This lets workers own disjoint byte ranges once the schedule is fixed. Before overwriting a range, its worker must consume the packet data needed for that range. The tail is another independent problem, over its own field.

### How much storage does the ordinary layout require?

Let $`L_s=\lceil\ell/8\rceil`$. The full intermediate table has $`N`$ cells of 64 bytes per ordinary strip. If a tail exists, it also has $`N`$ elements of 16 bytes each.

```math
 \operatorname{bytes}(D_{\rm table})=64NL_s+
 \begin{cases}
 16N & t\ne0,\\
 0 & t=0.
 \end{cases}
```

This counts the table alone. Unused bytes in the last main cell leave the wire length unchanged. The [borrowed-input encoder](../USAGE.md#how-can-i-reduce-encoder-memory) can trade additional work per emission for a smaller working set.

The decoder can instead solve a limited group of strips and reuse that storage. With an external output buffer, the minimum output capacity plus the queried decoder arena, relative to the original message, is

```math
 \frac{KS+\operatorname{arena\_bytes}}{B_{\rm msg}}.
```

A separate plan, transport buffers and worker stacks add to this figure. [Benchmark ratios](../../BENCHMARKS.md#how-much-do-loss-and-buffer-space-matter) use full-length originals, so their denominator is $`KS`$.

<details><summary>How can different parts of the solver share one arena?</summary>

[`Wh3LayoutPlanner`](../../codec/v3/wh3_prf.cpp) tracks five end offsets for persistent state, receive lookup, compilation, validation and execution. A request names the lifetimes in which its storage must exist. The allocator aligns the largest corresponding end offset and advances those entries to the new end.

Two requests sharing a lifetime cannot overlap. Requests for disjoint lifetimes can reuse addresses.

For example, receive metadata must survive a failed rank test. Once validation starts, the decoder can reuse some lookup storage and rebuild it on a failed check.

The sizing call runs the layout calculation without assigning storage. Initialization repeats it with the buffer, checking alignment, arithmetic overflow and capacity. See [the hardware guide](../../simd_details.md) for strip grouping, cache reuse and parallel scheduling.

</details>

### Further reading

M. Rabin, *Probabilistic Algorithms in Finite Fields*, SIAM Journal on Computing (1980), gives the irreducibility test. [`UnpaddedTailFields.lean`](../../proofs/wirehair_v3_bounds/WirehairV3Bounds/UnpaddedTailFields.lean) connects the partition, field ranks and binary elimination.

[Return to the chapter index](../../math_details.md) · [Use the decoder](../USAGE.md)
