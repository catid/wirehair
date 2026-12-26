# What does Lean prove about Wirehair?

Take a 1,409-byte repair. Wirehair uses 175 ordinary eight-byte words and one nine-byte word. Could a set of repair equations recover the first 1,400 bytes but lose rank on the last nine?

**No.** After binary elimination, a nonzero determinant of a square submatrix has degree at most 48.

The irreducible polynomials for the two word sizes have degrees 64 and 72. Neither can divide it. The same argument works for every word size in the codec.

[`WirehairV3Bounds`](WirehairV3Bounds.lean) contains Lean 4 proofs of 18 statements about that argument, the solver and its fields. Start with the [math overview](https://github.com/catid/wirehair/blob/master/math.md) for a numerical example or read the [exact statements](Challenge.lean).

[Run the checks](#how-do-i-check-the-proofs) · [Rank](#when-does-the-field-preserve-rank) · [Chains](#why-does-one-product-solve-a-chain) · [Word sizes](#which-word-sizes-are-covered) · [Contribute](CONTRIBUTING.md)

## What are the limits of the proofs?

A binary matrix pencil is a matrix `A + X·B` with bit matrices `A` and `B`. The solver substitutes the field element `θ` for `X`. At most 48 variables reach this solve in a system the heavy checks can resolve.

With **full polynomial column rank**, there is at most one solution. A consistent right side then has exactly one.

For a square pencil with that rank, every right side has exactly one. A tall system needs a consistency check.

The proofs start from algebraic inputs. They leave the packet sampler, loss coverage, peeling choices, construction of the full chain basis, C++ implementation, memory safety and timings outside their scope. In particular, they give no probability that a particular set of packet IDs will decode.

## How do I check the proofs?

Run from the directory containing [`lean-toolchain`](lean-toolchain). Use Python 3, Elan and the pinned Lean and Mathlib versions (`v4.35.0-rc2`). Fetching dependencies and the Mathlib cache requires network access on a fresh machine.

```sh
python3 -B scripts/check-lean-sources.py
lake exe cache get
lake build Challenge WirehairV3Bounds Solution AxiomAudit
lake env leanchecker Solution
lake env leanchecker AxiomAudit
```

[`Challenge.lean`](Challenge.lean) deliberately leaves the 18 proofs as `by sorry` so the statements can be read independently. [`Solution.lean`](Solution.lean) imports the complete proofs through `WirehairV3Bounds`. The proof library contains no `sorry`.

Look for `AxiomAudit PASS` on a fresh build. [`AxiomAudit.lean`](AxiomAudit.lean) compares 17 definitions by type and body and 18 theorems by type in separate environments. It checks the ordered theorem lists in [`comparator.json`](comparator.json) and [`formalization.yaml`](formalization.yaml).

The audit also checks 18 concrete witnesses and restricts the transitive axioms of proofs and witnesses to `propext`, `Quot.sound` and `Classical.choice`. The witnesses exhibit inputs satisfying the hypotheses.

<details>
<summary>How do I run the independent comparator?</summary>

On Linux with Bash, Bubblewrap (`bwrap`) and permission to create its sandbox, run

```sh
./scripts/verify-comparator.sh
```

The [script](scripts/verify-comparator.sh) checks the pinned toolchain, prepares a temporary configuration for its bundled `nanoda_bin` and `con-ron`, fetches the Mathlib cache and runs `lake comparator`. This is a separate check from building `AxiomAudit` or running `leanchecker`.

</details>

## When does the field preserve rank?

The determinant of a square pencil of width `f` has degree at most `f` if it is nonzero. Evaluation at a root of an irreducible polynomial of degree greater than `f` preserves that nonzero determinant. In a tall pencil, apply the argument to a full-width minor.

The proof includes a counterexample for `GF(2⁸)`. A pencil can have determinant `X⁸ + X⁴ + X³ + X² + 1`. Evaluation modulo that very polynomial (`0x11D`) gives zero.

Evaluation in Wirehair's ordinary `GF(2⁶⁴)` field preserves the determinant's nonzero value. The byte field appears here only for comparison.

<details>
<summary>Statements 1–6 in BinaryPencilSeparation.lean</summary>

[Proofs](WirehairV3Bounds/BinaryPencilSeparation.lean) · [Definitions](WirehairV3Bounds/Defs.lean). All declaration names below are in `WirehairV3Bounds`.

| Declaration | What it proves |
| --- | --- |
| `binary_pencil_schwartz_zippel_root_bound` | A nonzero determinant has at most its degree many roots in a finite extension. |
| `binary_pencil_bad_irreducible_moduli_bound` | Singular evaluation at the residue of `X` means divisibility. At most `⌊f/m⌋` distinct irreducible monic degree-`m` factors fit in a nonzero determinant. |
| `rectangular_binary_pencil_full_col_rank_iff_of_deg_gt` | Above degree `f`, full column rank is equivalent to a nonzero polynomial minor of width `f`. |
| `binary_pencil_small_field_collapse_and_tight_moduli` | Construct a pencil whose determinant is the product of a chosen set of degree-`m` irreducibles fitting the dimension. |
| `gf256_0x11D_vs_gf2_64_0x1B_concrete_separation` | At heights 32 and 48, prove the rank criterion and exhibit the byte-field counterexample. |
| `frobenius_orbit_binary_pencil_invariance_and_nonsingularity` | Squaring the evaluation point squares the determinant. More than `f` conjugates rule out a root of a nonzero determinant. |

</details>

## Why does one product solve a chain?

A dependency among columns of `B` either exposes a common null vector or permits a binary pivot. After removing those pivots, a change of basis organizes the remaining equations into chains. In a chain, each equation relates neighboring values to the last value.

Fold the right side with shifts and XOR, then multiply once by a precomputed inverse to get the last value. Solve backward, then apply its contribution to earlier chains. [The pencil chapter](https://github.com/catid/wirehair/blob/master/docs/math/03-binary-pencil-and-krylov.md) works the arithmetic.

<details>
<summary>Statements 7–12 in KrylovCompanion.lean</summary>

[Proofs](WirehairV3Bounds/KrylovCompanion.lean) · [Single-chain definitions](WirehairV3Bounds/Defs.lean) · [Coupling between chains](WirehairV3Bounds/KrylovDefs.lean). In the single-chain statements `L + 1` counts the variables, so the fold and backward pass take `2L` multiplications by `θ`.

| Declaration | What it proves |
| --- | --- |
| `singular_B_binary_deflation_step` | One step gives a null vector or reversible row and column changes and a smaller solve with back-substitution. |
| `companion_pencil_det_eq_aeval` | The companion determinant equals the monic recurrence polynomial evaluated at the chosen element. |
| `companion_horner_one_mul_solve_iff` | The equations are equivalent to the Horner fold and backward recurrence. An inverse gives the unique solution. |
| `cyclic_krylov_orbit_minimal_companion` | A nonzero starting vector gives a minimal cyclic basis. Its polynomial divides both the minimal and characteristic polynomials. |
| `upper_companion_chain_decomposition_bounds_and_det` | Given the chain representation, factor the determinant and count `2(m_c − c)` shifts for `c` chains of total length `m_c`. |
| `multi_chain_reverse_backsubstitution_equivalence` | Given the inverses, reverse substitution with final-column updates solves the coupled system uniquely. |

</details>

## Which word sizes are covered?

[`wh3LanePoly`](WirehairV3Bounds/Defs.lean) specifies the polynomials. For a word of `t` bytes, add `X^(8t)` to the polynomial encoded by the low mask.

For instance, `0x1B` selects `X⁴ + X³ + X + 1`. The degree distinguishes the eight-byte and thirteen-byte cases.

| Bytes | Degree | Low mask | Bytes | Degree | Low mask |
| ---: | ---: | --- | ---: | ---: | --- |
| 7 | 56 | `0x95` | 11 | 88 | `0x3F` |
| 8 | 64 | `0x1B` | 12 | 96 | `0x6F` |
| 9 | 72 | `0x5F` | 13 | 104 | `0x1B` |
| 10 | 80 | `0xAF` | 14 | 112 | `0x39` |

Rabin's criterion certifies all eight. The [packet partition](https://github.com/catid/wirehair/blob/master/docs/math/04-unpadded-tail-and-parallel.md) uses zero or more ordinary eight-byte words plus at most one word of another width.

<details>
<summary>Statements 13–18 in RabinCert.lean and UnpaddedTailFields.lean</summary>

[Irreducibility proofs](WirehairV3Bounds/RabinCert.lean) · [Word sizes and recovery](WirehairV3Bounds/UnpaddedTailFields.lean)

| Declaration | What it proves |
| --- | --- |
| `rabin_irreducibility_criterion_f2` | The Frobenius and coprimality tests suffice for irreducibility of a monic polynomial of positive degree over the binary field. |
| `wh3_all_eight_extension_polys_irreducible` | Each listed polynomial is monic, has the stated degree and is irreducible. |
| `unpadded_tail_partition_complete_and_bounded` | Every length of at least seven bytes splits exactly into ordinary words and an allowed remainder. |
| `s_tail_krylov_schedule_invariance_and_rank_equivalence` | Tail and ordinary fields agree on full column rank. Companion polynomials have inverses in every tail field. |
| `two_stage_schur_pencil_unique_recovery_iff` | Eliminating binary pivots preserves the equations, including the peeled contribution. Full rank gives uniqueness for consistent data and existence for every right side in the square case. |
| `nonvacuous_wirehair_v3_end_to_end_witness` | Exhibit partitions for 1,407–1,414 bytes, a 48-row separating pencil, a nontrivial two-variable pivot and two coupled chains. |

</details>

## Where is the standalone package?

This directory is licensed under [Apache-2.0](LICENSE). The surrounding [Wirehair repository](https://github.com/catid/wirehair) uses BSD-3-Clause for the library. The `palomar/wirehair-v3-bounds` branch places the proof package at the repository root for the [Palomar Registry](https://submit.palomar-registry.org/).

See [Contributing](CONTRIBUTING.md) for source limits, metadata checks and API documentation builds.
