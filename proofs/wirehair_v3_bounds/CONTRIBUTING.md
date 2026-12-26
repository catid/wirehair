# How to contribute to the Wirehair proofs

Suppose you improve a proof of the companion recurrence. If its statement stays the same, edit the proof in [`KrylovCompanion.lean`](WirehairV3Bounds/KrylovCompanion.lean). You can check that module first with `lake build WirehairV3Bounds.KrylovCompanion`.

The [proof guide](README.md) maps every advertised theorem to its module. Run the commands here from the directory containing [`lakefile.toml`](lakefile.toml).

## What has to match?

[`Challenge.lean`](Challenge.lean) lists the mathematical objects and statements a reader can check independently. [`Solution.lean`](Solution.lean) re-exports the proof library through [`WirehairV3Bounds.lean`](WirehairV3Bounds.lean). Keep these environments independent.

| If you change… | Keep in sync |
| --- | --- |
| A public definition | The type and body in `Challenge.lean` and [`Defs.lean`](WirehairV3Bounds/Defs.lean) or [`KrylovDefs.lean`](WirehairV3Bounds/KrylovDefs.lean) |
| A theorem statement | Its type in both environments, the proof, its witness and the explanation in [`formalization.yaml`](formalization.yaml) |
| An advertised name or order | `publicTheorems` in [`AxiomAudit.lean`](AxiomAudit.lean), `theorem_names` in [`comparator.json`](comparator.json) and the YAML alignment entries |
| A dependency | Both Lake manifests and the compatible toolchain and documentation pins |

The audit checks 17 unique public definitions (16 `def` declarations and one `abbrev`), 18 unique theorems and 18 concrete witnesses. Lean checks definitional equality across environments. Keep the YAML `lean: "…"` entries in the same order and format because the audit reads them line by line.

Limit the challenge imports to Mathlib modules. Give complete definitions and state the theorems with `by sorry` there, then supply complete proofs in the solution. The comparator's `definition_names` list stays empty because the audit separately compares definitions.

## Which constructs can the proofs use?

The only permitted axioms are `propext`, `Quot.sound` and `Classical.choice`. Check the dependencies of helpers too. The audit follows transitive axiom use in the advertised theorems and witnesses.

Keep `sorry` out of the proof library. Avoid custom axioms, opaque or unsafe declarations and `native_decide`. The project scan rejects references to `sorryAx`, `Lean.ofReduceBool` and `Lean.trustCompiler`.

<details>
<summary>How does the source checker count lines?</summary>

[`check-lean-sources.py`](scripts/check-lean-sources.py) scans UTF-8 `.lean` files throughout the package, including generated certificates, unused files and nested projects. It skips `.git` and `.lake`, does not follow directory symlinks and rejects symlinked Lean files.

| File | Maximum physical lines | Other limits |
| --- | ---: | --- |
| `Challenge.lean` | 1,000 | 102,400 bytes, `module` required |
| `lakefile.lean` | 10,000 | `module` optional |
| Other Lean sources | 10,000 | `module` required |

Blank and comment lines count. LF and CRLF each delimit one line. An unterminated last line counts and a trailing newline adds no empty line.

Ordinary comments may precede `module`. Put documentation comments after it.

</details>

## How do I check a change?

Use the pinned [Lean toolchain](lean-toolchain), Python 3 and Ruby. On a fresh checkout, allow Lake to fetch dependencies. The [proof workflow](https://github.com/catid/wirehair/blob/master/.github/workflows/lean-proofs.yml) also checks that the package license is Apache-2.0.

```sh
python3 -B scripts/check-lean-sources.py
ruby test/validate_formalization_test.rb
ruby scripts/validate-formalization.rb formalization.yaml
lake exe cache get
lake build Challenge WirehairV3Bounds Solution AxiomAudit
lake env leanchecker Solution
lake env leanchecker AxiomAudit
```

Before proposing a change, also build the API documentation and run the independent comparator. The latter needs Linux, Bash and working Bubblewrap namespaces. See the [comparator instructions](README.md#how-do-i-check-the-proofs).

```sh
(cd docbuild && lake build WirehairV3Bounds:docs)
./scripts/verify-comparator.sh
```

The comparator script adds `nanoda_bin` and `con-ron` from the toolchain to a temporary configuration. Leave `external_kernels` out of the checked-in `comparator.json`.

<details>
<summary>How do I update Lean, Mathlib or doc-gen4?</summary>

Keep [`lean-toolchain`](lean-toolchain) and [`docbuild/lean-toolchain`](docbuild/lean-toolchain) identical. Choose compatible [Mathlib](lakefile.toml) and [doc-gen4](docbuild/lakefile.toml) pins and refresh both dependency graphs.

```sh
lake update
(cd docbuild && MATHLIB_NO_CACHE_ON_UPDATE=1 lake update)
```

Review [`lake-manifest.json`](lake-manifest.json) and [`docbuild/lake-manifest.json`](docbuild/lake-manifest.json) together. Include both updated manifests with the change and rerun the checks.

</details>

## How is the proof package distributed?

The library repository keeps these files under `proofs/wirehair_v3_bounds/`. The standalone `palomar/wirehair-v3-bounds` branch places the package at the root.

Keep the package [license](LICENSE) and `project.license` in `formalization.yaml` aligned on `Apache-2.0`. The library's own license is BSD-3-Clause.
