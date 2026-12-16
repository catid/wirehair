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
bd ready              # Find available work
bd show <id>          # View issue details
bd update <id> --claim  # Claim work atomically
bd close <id>         # Complete work
bd dolt push          # Push beads data to remote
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

## WH2 Field Architecture

WH2 must not use GF(2^16), GF(65536), extension-field completion rows, or the
former mixed GF(256)/GF(2^16) profile in production code, experiments,
benchmarks, documentation, or future Beads work.  The project objective is no
more than 1% decode failure under a frozen loss/overhead contract, zero bad
construction seeds across hard-pattern validation for every K, and encoder and
decoder performance faster than Wirehair1 throughout the validated K ranges.
GF(256) is sufficient for that target.  Prefer GF(256) rows, denser binary
structure, scheduling improvements, and post-selection seed repair.  Retain
cheap, bounded experiments that can quickly screen plausible improvements, but
require a passing short screen before launching expensive all-K campaigns.

Treat all historical mixed-field results as rejected, non-promotional evidence.
Do not revive, port, optimize, benchmark, or create follow-up tasks for GF(2^16)
without an explicit new user instruction reversing this decision.  Retired wire
profile identifiers must fail safely and must never be silently reinterpreted as
a different equation system.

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
  repository review here needed more than a $5 cap and completed under $20.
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
Update `README.md`, benchmark tables/charts (`docs/charts/*.png`), `math.md`, `math_details.md`, and `docs/math/*.md` **together** before landing any milestone or algorithm/wire-profile wave:
- **Benchmark refreshes:** Re-run quiet pinned benchmarks, regenerate all charts, **visually inspect** updated PNGs for label overlap or clipping, and update `README.md` / `BENCHMARKS.md` verbatim from verified CSVs.
- **Algorithm / proof changes:** Keep `math.md` short (~5-minute human read, `< 18 KiB`) and split full derivations into chapters under `docs/math/` (`< 22 KiB` per chapter, indexed from `math_details.md`) so GitHub's browser MathJax never hits large-page timeouts.
- **README tone:** Keep `README.md` crisp and product-facing — never include internal process jargon (`"Wave 3"`, `"Cycle 2"`, internal ticket IDs).

### Mandatory GitHub GFM + MathJax v3 Formatting Rules
GitHub runs `cmark-gfm` **before** MathJax. Plain `$...$` and `$$...$$` repeatedly break on GitHub even when regex checks pass:
1. **Inline math MUST use GitHub's backtick-protected syntax `` $`...`$ ``** (never plain `$...$`, where `cmark-gfm` eats `_` subscripts into `<em>`, `*` superscripts, `\{`/`\}`, and hyphen-prefixed `degree-$\le 3$`).
2. **Never place a single italic `*` directly touching `` $` `` or `` `$ ``** (`*$`x`$*` breaks into `$<code>x</code>$`; bold `**$`x`$**` and punctuation before `*` like `... $`x`$.*` are safe).
3. **Display math MUST use flush-left (column-0) fenced ` ```math ` blocks** (never raw `$$ ... $$`, where `cmark-gfm` strips `\\` -> `\` and `\&` -> `&`, causing MathJax `Misplaced &` errors; and **never indent ` ```math ` inside a list item**, where GitHub fails to convert it into `<math-renderer>` and leaves a raw `<pre lang="math">` code block!).
4. **Never put raw `<` or `>` inside `` $`...`$ `` inline math — ALWAYS use `\lt` and `\gt`!** (`cmark-gfm` double-escapes `<`/`>` in backtick inline math as `&amp;lt;`/`&amp;gt;`, which browser DOM `textContent` decodes once into `&lt;`/`&gt;`, triggering MathJax `Misplaced &` errors on GitHub!)
5. **Strict MathJax v3 TeX hygiene:** Never use `\[...\]`/`\(...\)`, never put `\textbackslash` inside `\text{...}`/`\texttt{...}`, always write `\mathbin{\&}` instead of bare `&`, avoid raw `|` inside GFM table math (`\mid`, `\lvert`/`\rvert`), and stick strictly to GitHub's supported MathJax v3 packages (never `physics`).

### Mandatory Verification Gate Before Every Docs Push (No Exceptions)
Before committing or pushing **any** edit to `README.md`, `BENCHMARKS.md`, `math.md`, `math_details.md`, or `docs/math/*.md`, run the 3-stage live-GitHub + real-MathJax-v3 verifier (browser-exact single-unescape + `<pre lang="math">` rejection) and require `local_errs=0, gfm_errs=0, mathjax_tex_errs=0`:

```bash
python3 -B scripts/verify_github_math.py README.md docs/BENCHMARKS.md math.md math_details.md docs/math
```

<!-- BEGIN BEADS INTEGRATION v:1 profile:minimal hash:7510c1e2 -->
## Beads Issue Tracker

This project uses **bd (beads)** for issue tracking. Run `bd prime` to see full workflow context and commands.

### Quick Reference

```bash
bd ready              # Find available work
bd show <id>          # View issue details
bd update <id> --claim  # Claim work
bd close <id>         # Complete work
```

### Rules

- Use `bd` for ALL task tracking — do NOT use TodoWrite, TaskCreate, or markdown TODO lists
- Run `bd prime` for detailed command reference and session close protocol
- Use `bd remember` for persistent knowledge — do NOT use MEMORY.md files

**Architecture in one line:** issues live in a local Dolt DB; sync uses `refs/dolt/data` on your git remote; `.beads/issues.jsonl` is a passive export. See https://github.com/gastownhall/beads/blob/main/docs/SYNC_CONCEPTS.md for details and anti-patterns.

## Session Completion

**When ending a work session**, you MUST complete ALL steps below. Work is NOT complete until `git push` succeeds.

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
- Work is NOT complete until `git push` succeeds
- NEVER stop before pushing - that leaves work stranded locally
- NEVER say "ready to push when you are" - YOU must push
- If push fails, resolve and retry until it succeeds
<!-- END BEADS INTEGRATION -->
