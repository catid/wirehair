# Agent Instructions

This project uses **bd** (beads) for issue tracking. Run `bd prime` for full workflow context.

> **Architecture in one line:** Issues live in a local Dolt database
> (`.beads/dolt/`); cross-machine sync uses `bd dolt push/pull` (a
> git-compatible protocol), stored under `refs/dolt/data` on your git
> remote — separate from `refs/heads/*` where your code lives.
> `.beads/issues.jsonl` is a passive export, not the wire protocol.
>
> See [SYNC_CONCEPTS.md](https://github.com/gastownhall/beads/blob/main/docs/SYNC_CONCEPTS.md)
> for the one-screen overview and anti-patterns (don't treat JSONL as the
> source of truth; don't `bd import` during normal operation; don't
> reach for third-party Dolt hosting before trying the default).

## Quick Reference

```bash
bd ready                      # Find available work
# Set issue_id to the chosen ID before running the following commands.
bd show "$issue_id"           # View issue details
bd update "$issue_id" --claim # Claim work atomically
bd close "$issue_id"          # Complete work
bd dolt push                  # Push beads data to remote
```

## Non-Interactive Shell Commands

**ALWAYS use non-interactive flags** with file operations to avoid hanging on confirmation prompts.

Shell commands like `cp`, `mv`, and `rm` may be aliased to include `-i` (interactive) mode on some systems, causing the agent to hang indefinitely waiting for y/n input.

**Use these forms instead:**
```bash
# Force overwrite without prompting
cp -f source dest           # NOT: cp source dest
mv -f source dest           # NOT: mv source dest
rm -f file                  # NOT: rm file

# For recursive operations
rm -rf directory            # NOT: rm -r directory
cp -rf source dest          # NOT: cp -r source dest
```

**Other commands that may prompt:**
- `scp` - use `-o BatchMode=yes` for non-interactive
- `ssh` - use `-o BatchMode=yes` to fail instead of prompting
- `apt-get` - use `-y` flag
- `brew` - use `HOMEBREW_NO_AUTO_UPDATE=1` env var

## Forwarded SSH Agent

The client SSH session cycles frequently, so a persisted `SSH_AUTH_SOCK`
(including the value exported by `.bashrc`) is usually stale.  Before any
GitHub push, refresh the shell and then locate the newest live forwarded agent
socket under `/tmp/ssh-*/agent.*`; do not assume the persisted path is valid.
Validate the selected socket with both `ssh-add -l` and non-interactive GitHub
SSH authentication before using it, and export that live path only for the
commands that need it.

## Bug Fix Passes

Bug fix passes are not just running unit tests. They require actually reading
the code thoroughly, especially newly edited areas, and looking for potential
bugs, edge cases, and incorrect assumptions before declaring the pass complete.
After making code edits, always do repeated bug fix passes until a full pass
finds no bugs.

## External Max-Effort Planning and Review

When the user authorizes Claude/Fable, use it as a read-only planning and
adversarial-review aid:

```bash
env -u ANTHROPIC_API_KEY -u OPENAI_API_KEY -u GOOGLE_API_KEY \
  -u GEMINI_API_KEY -u EXA_API_KEY -u SLACK_APP_TOKEN -u SLACK_BOT_TOKEN \
  claude -p --model fable --effort max \
  --permission-mode plan --tools 'Read,Grep,Glob,Bash' \
  --no-session-persistence --max-budget-usd 20 '<focused review prompt>'
```

- Prefer the signed-in Claude Max session (`ANTHROPIC_API_KEY` unset) when a
  separately configured API key is quota-limited.  Strip unrelated secrets
  from the subprocess environment.
- Scope the prompt to an exact commit/diff and subsystem.  State that the
  review is read-only, forbid edits and long workloads, enumerate the risks to
  inspect, and request prioritized findings with exact file:line evidence and
  minimal fixes.
- For complex work, use two narrow passes when worthwhile: before coding, ask
  for architecture alternatives, failure modes, and a validation plan; after
  the diff is coherent, ask for the adversarial file:line review.  Reusing one
  giant session is slower and makes budget failures less actionable.
- A budget-exhausted run that returns no report is not a review.  Narrow the
  scope or, when authorized, use a sufficient cap; the first successful
  repository review here needed more than a 5 USD cap and completed under 20 USD.
- Claude CLI reviews can legitimately run far longer than 300 seconds.  Keep
  the subprocess in a resumable session and poll it carefully; do not kill or
  classify an otherwise-live review as failed merely because a five-minute
  client/tool wait expired.
- If the most recent Claude CLI attempt produced no report because the client
  timed out, retry it once with the same scoped prompt and a sufficiently long
  session/wall-time allowance.  Do not treat authentication, quota, model, or
  substantive command failures as timeout-only failures.
- Fable is advisory, not an authority.  Reproduce every finding locally,
  reject unsound suggestions explicitly, apply fixes ourselves, and rerun the
  relevant gates.  Never expose private code to an external reviewer without
  the user's authorization.

## Web Research With Exa

Use the Exa MCP as the default discovery-and-fetch pipeline for web searches
and other external research:

1. Call `web_search_exa` with a semantically rich description of the ideal
   page (including technology/version and the evidence sought), normally with
   3-5 results.  Do not submit a loose keyword pile.
2. Prefer primary papers, standards, official documentation, and upstream
   repositories from the result set.  Follow the best URLs with
   `web_fetch_exa`; batch related URLs and set a bounded character limit.
3. Verify material claims against the fetched primary source and cite that
   source, not the search highlight.  Use the normal browser/search path when
   Exa is unavailable, when an authoritative site needs direct inspection, or
   when current facts require an additional check.

Exa is for external discovery, not facts already available in the repository.
The validated pattern in this project was a targeted technical search that
surfaced the primary inactivation-decoding paper, followed by a focused fetch
of its authoritative arXiv page.

## Documentation, Benchmarks & GitHub MathJax Rules

### When to Update Docs
The codec uses the [BSD-3-Clause license](LICENSE). The Lean proof project uses the [Apache-2.0 license](proofs/wirehair_v3_bounds/LICENSE).

Update `README.md`, benchmark tables/charts (`docs/charts/*.png`), `math.md`, `math_details.md`, and `docs/math/*.md` **together** before landing any milestone or algorithm/wire-profile wave:
- **Benchmark refreshes:** Re-run quiet pinned benchmarks, regenerate all charts, **visually inspect** updated PNGs for label overlap or clipping, and update `README.md` / `BENCHMARKS.md` verbatim from verified CSVs.
- **Algorithm / proof changes:** Keep `math.md` short (~5-minute human read, `< 18 KiB`) and split full derivations into chapters under `docs/math/` (`< 22 KiB` per chapter, indexed from `math_details.md`) so GitHub's browser MathJax never hits large-page timeouts.
- **README tone:** Keep `README.md` crisp and product-facing — never include internal process jargon (`"Wave 3"`, `"Cycle 2"`, internal ticket IDs).

### Mandatory GitHub GFM + MathJax v3 Formatting Rules
GitHub runs `cmark-gfm` **before** MathJax. Plain `$...$` and `$$...$$` repeatedly break on GitHub even when regex checks pass:
1. **Inline math MUST use GitHub's backtick-protected syntax `` $`...`$ ``** (never plain `$...$`, where `cmark-gfm` eats `_` subscripts into `<em>`, `*` superscripts, `\{`/`\}`, and hyphen-prefixed `degree-$\le 3$`).
2. **Never place a single italic `*` directly touching `` $` `` or `` `$ ``.** The adjacent single-asterisk pattern below breaks into literal `$<code>x</code>$` on GitHub (whereas bold `` **$`x`$** `` and punctuation before `*` like `` ... $`x`$.* `` are safe):

```text
BAD: *$`x`$*   and   1. *$`x`$ ...*
```
3. **Display math MUST use flush-left (column-0) fenced ` ```math ` blocks** (never raw `$$ ... $$`, where `cmark-gfm` strips `\\` -> `\` and `\&` -> `&`, causing MathJax `Misplaced &` errors; and **never indent ` ```math ` inside a list item**, where GitHub fails to convert it into `<math-renderer>` and leaves a raw `<pre lang="math">` code block!).
4. **Never put raw `<` or `>` inside `` $`...`$ `` inline math — ALWAYS use `\lt` and `\gt`!** (`cmark-gfm` double-escapes `<`/`>` in backtick inline math as `&amp;lt;`/`&amp;gt;`, which browser DOM `textContent` decodes once into `&lt;`/`&gt;`, triggering MathJax `Misplaced &` errors on GitHub!)
5. **Strict MathJax v3 TeX hygiene:** Never use `\[...\]`/`\(...\)`, never put `\textbackslash` inside `\text{...}`/`\texttt{...}`, always write `\mathbin{\&}` instead of bare `&`, avoid raw `|` inside GFM table math (`\mid`, `\lvert`/`\rvert`), and stick strictly to GitHub's supported MathJax v3 packages (never `physics`).

### Mandatory Verification Gate Before Every Docs Push (No Exceptions)
Before committing or pushing **any** edit to `README.md`, `BENCHMARKS.md`, `math.md`, `math_details.md`, or `docs/math/*.md`, run the 3-stage live-GitHub + real-MathJax-v3 verifier (browser-exact single-unescape + `<pre lang="math">` rejection) and require `local_errs=0, gfm_errs=0, mathjax_tex_errs=0`:

```bash
python3 -B scripts/verify_github_math.py README.md BENCHMARKS.md math.md math_details.md docs/math
```

## Spec Fidelity, Performance Non-Regression & Release Gates

### Repo Spec Anchor (Compaction-Proof — Edit Only on Explicit User Instruction)
- **Core Invariants:** Pure Wirehair V3 (`WIREHAIR_3.0`, `K = 2..262,144`) — 100% pure-binary `GF(2)` sparse-XOR DSU peeling (`deg = 6` for `K <= 1,024`, `deg = 5` for `K > 1,024`) + 3-bucket tag scatter + `8x8` M4RI bit-panels + adaptive `h in {32, 48}`-row `GF(2^64)` (`0x1B`) Krylov companion pencil (`<= 3` `VPCLMULQDQ`/64B strip) across 10 ISAs (`AVX-512+GFNI`, `AVX-512`, `AVX2+GFNI`, `AVX2`, `SSSE3`, `ARMv8+PMULL+SHA3 NEON_SHA3` (isolated `EOR3`), `ARMv8+Crypto NEON_PMULL`, `ARMv8.0-A NEON`, `WASM_SIMD128`, `Scalar`). Legacy Wirehair generations are retired to `archive/wirehair-v1-v2`.
- **Banned Regressions:** Zero `GF(2^8)`/`GF(2^16)`/`GF(2^32)` math, zero dense `O(h^3)` per-strip `GF(2^64)` matvecs, zero `< 64 B` AVX-512 strips, zero `< 100%` `L99` missing-source support cache caps, zero single-strip `63T` spin barriers, zero ARMv8 Crypto `pmull .1q`/SVE/`eor3` in baseline NEON.
- **Primary Floors:** `1T` & `MT` encode/decode `>=` frozen historical `1T` `AVX-512+GFNI` incumbent floors across all `K <= 60,000` (`L10/L50/L99`) and `>= 0.85x..0.90x` `Serval BLOCK_PC` reference floors (`verify_perf_gates.py`); exact `26` `WIREHAIR_3.0` ABI exports; `hot_alloc == 0`; `1T` zero-copy RAM `<= 1.09x` (`<= 1.10x` @ `262K`); worker stacks `<= 12,288 B`.

### Mandatory Anti-Regression Rules (No Exceptions)
1. **Machine-Checked Spec Anchor.** Keep the `Repo Spec Anchor` above synchronized in `AGENTS.md` (auto-loaded across `/compact` and all subagents). Run `python3 -B scripts/verify_perf_gates.py --check-source .` from the repository root (`0` banned symbols, `0` dead kernel-table slots, `>= 1` non-test production caller for every documented algorithm or fastpath). Never document an algorithm without verifying it is called in the compiled binary.
2. **Fail-Closed Pre-Push Gates (`exit != 0` Blocks Push) + Post-Push SHA Check:**
   - **Performance Gate (`scripts/verify_perf_gates.py`).** Require exit `0` on idle pinned-core CSVs across the **full** `(K, payload, loss/erasure, 1T & MT, cold & warm)` matrix before any `main`/`master` push. Add missing coverage for a touched engine first. Require `>= 1.00x` `max(incumbents)` on new-engine primary cells and a `<= 5%` noise band strictly against the pinned `main`/`master` CSV, with no cumulative commit-to-commit drift.
   - **Loss-rate checks.** Compare L99 with the matching L10 throughput. For `K >= 1024`, both `try_dec` and `full_dec` must retain at least 70%. For `K < 1024`, the check covers only `try_dec` and requires 70% for `S < 64 KiB` or **55%** for `S >= 64 KiB`. The `AVX512_GFNI` single-thread cell at `K = 4096` and `S = 1408` bytes also requires `warm_enc` to retain 75%.
   - **Math & Live GitHub HTML Gate:** Require `verify_github_math.py` `exit 0` (`local_errs=0, gfm_errs=0, mathjax_tex_errs=0`) **before** push, then fetch `https://github.com/catid/wirehair/blob/<pushed-sha>/README.md` (and touched math pages) immediately post-push to confirm `0` `<pre lang="math">` blocks and `0` unrendered math tokens (hotfix/revert immediately if non-zero).
3. **No Zero-Payload Pivots or Extreme-Scale Bleed:** Never replace a working engine or freeze a wire format from `0`-payload symbolic simulations. Win a real-payload shootout at core operating points first, and never let extreme-scale regimes (e.g., `K > 60K` / `1M+`) degrade core-regime algorithms, strip widths (`>= 64 B` on AVX-512), or support caches (`100%` `L99` cached).
4. **Separation of Powers & Self-Activating Pillar 0 Review:**
   - **Ratchet-Only Harness:** Engine authors may run — **never loosen floors, delete grid rows, or re-pair `warm` vs `cold` metrics in** — `bench/*` or `scripts/verify_perf_gates.py`; harness/floor edits belong to independent QA/reviewers and require explicit user approval to loosen.
   - **Pillar 0 First (Even If Omitted From Brief):** Every review (`Astra` / `Carbon` / `#613`) must enforce **Pillar 0 (Spec Anchor Fidelity in Hot-Path Code + Full-Matrix `verify_perf_gates.py` `exit == 0`)** even if the review prompt omitted it. Any unapproved spec drift or red cell is an automatic **`P0 HOLD`**.
5. **Hard Stop-and-Ask on Tradeoffs (Overrides Any "Push to Finish" Rule):** Secondary goals (RAM caps, wider `K`, new ISAs, stack limits) must **never** regress primary `1T` or `MT` throughput below incumbent or `> 5%` below pinned `main`/`master`. If a tradeoff seems unavoidable, **STOP unpushed and ask the user with the exact before/after table** — never rationalize a slowdown as an "honest tradeoff" in docs or push without explicit user sign-off (`User-Approved-Tradeoff: <delta>` in commit message).

<!-- BEGIN BEADS INTEGRATION v:1 profile:minimal hash:7510c1e2 -->
## Beads Issue Tracker

This project uses **bd (beads)** for issue tracking. Run `bd prime` to see full workflow context and commands.

### Quick Reference

```bash
bd ready                      # Find available work
# Set issue_id to the chosen ID before running the following commands.
bd show "$issue_id"           # View issue details
bd update "$issue_id" --claim # Claim work
bd close "$issue_id"          # Complete work
```

### Rules

- Use `bd` for ALL task tracking — do NOT use TodoWrite, TaskCreate, or markdown TODO lists
- Run `bd prime` for detailed command reference and session close protocol
- Use `bd remember` for persistent knowledge — do NOT use MEMORY.md files

**Architecture in one line:** issues live in a local Dolt DB; sync uses `refs/dolt/data` on your git remote; `.beads/issues.jsonl` is a passive export. See https://github.com/gastownhall/beads/blob/main/docs/SYNC_CONCEPTS.md for details and anti-patterns.

## README Editorial Standard (Chris's Policy)
- **95% of visitors only read `README.md`:** Keep it welcoming, fun, educational, and immediately clear to an engineer discovering the project for the first time, showcasing the full breadth of what the library does and *why* the core idea works.
- **Short paragraphs & clean tables:** Use 2–3 sentence paragraphs, generous whitespace, compact scannable tables, and a working Quick Start — never walls of text, number-blasts, or nested parentheticals (move exhaustive benchmarks and API knobs to `BENCHMARKS.md` / `docs/USAGE.md` / `math.md`).
- **Zero math-decorator `$` tokens in `README.md` and `docs/USAGE.md`:** Never use LaTeX math delimiters or `math` code blocks in `README.md` or `docs/USAGE.md`; use plain Unicode and inline code (`k`, `K`, `→`, `GF(2⁶⁴)`, `2⁻¹²⁶`, `A △ B`, `O(N·d)`) so GitHub Mobile, editors, package registries, and terminals render cleanly (reserve MathJax for `math.md`, `docs/math/*.md`, and `BENCHMARKS.md`).
- **Zero internal workflow jargon:** Never leak internal wave/phase/cycle labels, ticket IDs, or invariant tags (`Wave 4`, `Phase 3`, `Cycle 1`, `INV-*`) into `README.md` or `docs/USAGE.md`.

## Session Completion

**When ending a work session**, complete ALL steps below — **SUBJECT TO Anti-Regression Rule 5 above: NEVER push to `master` if any quality, math, or performance gate is red; stopping unpushed and reporting the exact before/after table IS required completion.**

**MANDATORY WORKFLOW:**

1. **File issues for remaining work** - Create issues for anything that needs follow-up
2. **Run quality gates** (if code changed) - Tests, linters, builds
3. **Update issue status** - Close finished work, update in-progress items
4. **PUSH TO REMOTE** - This is MANDATORY:
   ```bash
   git pull --rebase
   git push
   git status  # MUST show "up to date with origin"
   ```
5. **Clean up** - Clear stashes, prune remote branches
6. **Verify** - All changes committed AND pushed
7. **Hand off** - Provide context for next session

**CRITICAL RULES:**
- Push only after ALL tests, `audit_isa.py`, `verify_perf_gates.py`, and `verify_github_math.py` pass (`exit == 0`); stopping unpushed on a red gate overrides pushing!
- Once all gates are green, do not leave finished work stranded locally — push cleanly and verify live SHA HTML.
<!-- END BEADS INTEGRATION -->
