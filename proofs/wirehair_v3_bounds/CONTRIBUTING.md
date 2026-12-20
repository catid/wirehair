# Contributing to WirehairV3Bounds

1. Keep `Challenge.lean` as a concise, self-contained human-auditable statement
   surface importing only `Mathlib.*` (`<= 1,000` physical lines, `<= 102,400`
   bytes). Every advertised theorem in `Challenge.lean` remains statement-only
   (`by sorry`), while its complete proof lives under `WirehairV3Bounds/` and is
   re-exported through `WirehairV3Bounds.lean` and `Solution.lean`.
2. Keep all `17` public definitions (`16` `def` declarations and `1` `abbrev`)
   in `WirehairV3Bounds/Defs.lean` and `WirehairV3Bounds/KrylovDefs.lean`
   definitionally identical to their counterparts in `Challenge.lean`, and
   ensure `comparator.json` and `formalization.yaml` list all `18` advertised
   theorems with `definition_names: []` and
   `permitted_axioms: ["propext", "Quot.sound", "Classical.choice"]`.
3. Do not introduce `sorry` outside `Challenge.lean`, custom axioms, or
   `native_decide` (`Lean.ofReduceBool` / `Lean.trustCompiler`).
4. **Licensing & Palomar Orphan-Branch Packaging:** On `master` of
   `catid/wirehair` (whose C99/C++20 library root is `BSD-3-Clause`),
   `proofs/wirehair_v3_bounds/` is licensed under `Apache-2.0`
   (`proofs/wirehair_v3_bounds/LICENSE`) by sole copyright holder Christopher
   Taylor. Because Palomar Registry intake detects the license at the
   repository root and requires it to match `project.license` (Palomar accepts
   `Apache-2.0` and `BSD-3-Clause`, among others; `Apache-2.0` is this proof
   package's chosen license), Palomar submissions are published
   from the standalone **Apache-2.0 orphan root branch
   `palomar/wirehair-v3-bounds`**, which promotes `proofs/wirehair_v3_bounds/`
   to `/` so `LICENSE` (`Apache-2.0`), `formalization.yaml`
   (`project.license: "Apache-2.0"`), `comparator.json`, and
   `.github/workflows/ci.yml` sit at the repository root. Verify metadata with
   `ruby scripts/validate-formalization.rb formalization.yaml` and
   `ruby test/validate_formalization_test.rb`.
5. If Lean or Mathlib dependencies change, run `lake update` and
   `(cd docbuild && MATHLIB_NO_CACHE_ON_UPDATE=1 lake update)` and commit both
   `lake-manifest.json` files.
6. Before opening a pull request or updating `palomar/wirehair-v3-bounds`, run:
   - `python3 -B scripts/check-lean-sources.py`
   - `ruby scripts/validate-formalization.rb formalization.yaml`
   - `lake build Challenge WirehairV3Bounds Solution AxiomAudit`
   - `lake env leanchecker Solution`
   - `lake env leanchecker AxiomAudit`
   - `(cd docbuild && lake build WirehairV3Bounds:docs)`
   - `./scripts/verify-comparator.sh`

## Module system and file sizes

Every regular `.lean` source file in the submitted repository must use Lean's
module system and contain at most **10,000 physical lines**. This includes
Challenge, Solution, AxiomAudit, unused source files, generated certificates,
contained projects, and local path dependencies. Ordinary comments may precede
the `module` header; module documentation belongs after it. Blank and comment
lines count. LF and CRLF each delimit one line; an unterminated final line
counts, and a final newline does not add an empty line.

Lake configuration files named `lakefile.lean` are exempt from the module
header requirement, but still have the 10,000-line cap. Files below `.git` or
`.lake` are excluded; submitted `.lean` symbolic links are rejected so a link
cannot hide an oversized source file. The Challenge limits of **1,000 lines and
100 KiB (`102,400` bytes)** also apply.
