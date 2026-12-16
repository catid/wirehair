#!/usr/bin/env python3
"""End-to-end GitHub GFM + Real MathJax v3 Markdown verifier.

Validates target Markdown files/directories in three strict stages:
  Stage 1: Renders via GitHub's live GFM API (POST https://api.github.com/markdown)
           and asserts 0 unrendered '$', 0 broken '$<code>...</code>$', and 0 leaked
           HTML tags inside <math-renderer> elements.
  Stage 2: Compiles every extracted <math-renderer> TeX expression with real
           MathJax v3 (`mathjax-full`) using GitHub's strict browser TeX package
           subset (with `noerrors` and `noundefined` disabled) and asserts 0 TeX errors.
  Stage 3: Audits balanced code fences, single-'*' adjacency to $`...`$, and local
           relative Markdown links/images (0 broken paths).

Usage:
  python3 -B scripts/verify_github_math.py README.md math.md math_details.md docs/
"""

from __future__ import annotations

import argparse
import html as html_mod
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import urllib.request


GH_STRICT_NODE_JS = r"""
const fs = require('fs');
const base = process.env.MATHJAX_DIR + '/node_modules/mathjax-full/js';
const { mathjax } = require(base + '/mathjax.js');
const { TeX } = require(base + '/input/tex.js');
const { SVG } = require(base + '/output/svg.js');
const { liteAdaptor } = require(base + '/adaptors/liteAdaptor.js');
const { RegisterHTMLHandler } = require(base + '/handlers/html.js');
for (const [dir, cls] of [
  ['base', 'Base'], ['ams', 'Ams'], ['newcommand', 'Newcommand'],
  ['boldsymbol', 'Boldsymbol'], ['braket', 'Braket'], ['cancel', 'Cancel'],
  ['color', 'Color'], ['enclose', 'Enclose'], ['extpfeil', 'Extpfeil'],
  ['html', 'Html'], ['mhchem', 'Mhchem'], ['unicode', 'Unicode'],
  ['verb', 'Verb'], ['mathtools', 'Mathtools'], ['cases', 'Cases'],
]) {
  require(`${base}/input/tex/${dir}/${cls}Configuration.js`);
}
const adaptor = liteAdaptor();
RegisterHTMLHandler(adaptor);
const pkgs = [
  'base','ams','newcommand','boldsymbol','braket','cancel','color',
  'enclose','extpfeil','html','mhchem','unicode','verb','mathtools','cases'
];
const tex = new TeX({ packages: pkgs, formatError: (jax, err) => { throw err; } });
const doc = mathjax.document('', { InputJax: tex, OutputJax: new SVG({ fontCache: 'none' }) });
const items = JSON.parse(fs.readFileSync(process.argv[1], 'utf8'));
const errors = [];
for (const it of items) {
  try {
    doc.convert(it.tex, { display: it.display });
  } catch (e) {
    errors.push({ file: it.file, display: it.display, msg: e.message || String(e), tex: it.tex.slice(0, 180) });
  }
}
console.log(JSON.stringify({ total: items.length, errors }));
"""


def collect_md_files(targets: list[str]) -> list[Path]:
    seen: set[Path] = set()
    out: list[Path] = []
    for t in targets:
        p = Path(t)
        if p.is_dir():
            for fp in sorted(p.rglob("*.md")):
                rp = fp.resolve()
                if rp not in seen:
                    seen.add(rp)
                    out.append(fp)
        elif p.is_file():
            rp = p.resolve()
            if rp not in seen:
                seen.add(rp)
                out.append(p)
        else:
            raise FileNotFoundError(f"Target not found: {t}")
    return out


def gh_render(md_text: str) -> tuple[str, str | None]:
    headers = {
        "Accept": "application/vnd.github+json",
        "User-Agent": "verify-github-math",
    }
    tok = os.environ.get("GITHUB_TOKEN") or os.environ.get("GH_TOKEN")
    if tok:
        headers["Authorization"] = f"Bearer {tok}"
    req = urllib.request.Request(
        "https://api.github.com/markdown",
        data=json.dumps({"text": md_text, "mode": "gfm"}).encode("utf-8"),
        headers=headers,
        method="POST",
    )
    with urllib.request.urlopen(req, timeout=60) as resp:
        return resp.read().decode("utf-8"), resp.headers.get("X-RateLimit-Remaining")


def find_node() -> str:
    node = shutil.which("node")
    if node:
        return node
    nvm_root = Path.home() / ".nvm" / "versions" / "node"
    if nvm_root.is_dir():
        for cand in sorted(nvm_root.glob("*/bin/node"), reverse=True):
            if cand.is_file():
                return str(cand)
    raise RuntimeError("node binary not found on PATH or under ~/.nvm")


def ensure_mathjax(mathjax_dir: Path, node_bin: str) -> None:
    if (mathjax_dir / "node_modules" / "mathjax-full" / "js" / "mathjax.js").is_file():
        return
    npm_bin = str(Path(node_bin).with_name("npm"))
    mathjax_dir.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env["PATH"] = str(Path(node_bin).parent) + os.pathsep + env.get("PATH", "")
    subprocess.run([npm_bin, "init", "-y"], cwd=mathjax_dir, env=env, check=False, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    subprocess.run([npm_bin, "install", "--no-audit", "--no-fund", "mathjax-full"], cwd=mathjax_dir, env=env, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def check_local_syntax_and_links(files: list[Path]) -> list[str]:
    errs: list[str] = []
    link_re = re.compile(r"!?\[[^\]]*\]\(([^)\n]+)\)")
    for fp in files:
        txt = fp.read_text(encoding="utf-8")
        lines = txt.splitlines()
        in_fence = False
        fence_ch = ""
        fence_len = 0
        for ln, line in enumerate(lines, 1):
            if not in_fence and re.match(r"^[ \t]+```math\b", line):
                errs.append(f"{fp}:{ln}: indented '```math' inside a list item fails to render on GitHub (<pre lang=\"math\">); place '```math' at column 0")
            m = re.match(r"^ {0,3}(`{3,}|~{3,})", line)
            if not in_fence and m:
                in_fence = True
                fence_ch = m.group(1)[0]
                fence_len = len(m.group(1))
                continue
            if in_fence:
                if re.match(rf"^ {{0,3}}{re.escape(fence_ch)}{{{fence_len},}}\s*$", line):
                    in_fence = False
                continue
            if re.search(r"(?<!\*)\*\$(?=`)|(?<=`)\$\*(?!\*)", line):
                errs.append(f"{fp}:{ln}: single '*' directly touching $`...`$ breaks GitHub MathJax")
            for im in re.finditer(r"\$`([^`\n]+)`\$", line):
                if "<" in im.group(1) or ">" in im.group(1):
                    errs.append(f"{fp}:{ln}: raw '<' or '>' inside $`...`$ gets double-escaped (&amp;lt;/&amp;gt;) on GitHub and causes MathJax 'Misplaced &'; use \\lt / \\gt instead: {im.group(0)[:100]}")
            if re.match(r"^[ \t>]*\$\$\s*$", line):
                errs.append(f"{fp}:{ln}: raw '$$' display fence found; use fenced '```math' instead so GitHub cmark-gfm cannot strip \\\\ or \\&")
            for lm in link_re.finditer(line):
                tgt = lm.group(1).strip().split()[0]
                if tgt.startswith(("http://", "https://", "mailto:", "#")):
                    continue
                if tgt.startswith(("file://", "sidecar://")):
                    errs.append(f"{fp}:{ln}: forbidden local URI scheme in link: {tgt}")
                    continue
                path_part = tgt.split("#", 1)[0]
                if path_part:
                    resolved = (fp.parent / path_part).resolve()
                    if not resolved.exists():
                        errs.append(f"{fp}:{ln}: broken relative link/image: {tgt}")
        if in_fence:
            errs.append(f"{fp}: unclosed fenced code block")
    return errs


def main() -> int:
    ap = argparse.ArgumentParser(description="Verify Markdown math rendering via live GitHub GFM API + real MathJax v3")
    ap.add_argument("targets", nargs="+", help="Markdown files or directories to verify")
    ap.add_argument("--mathjax-dir", default="/tmp/mathjax_check", help="Cache directory for mathjax-full npm package")
    ap.add_argument("--skip-api", action="store_true", help="Skip Stage 1 live GitHub API (local link/syntax check only)")
    args = ap.parse_args()

    files = collect_md_files(args.targets)
    if not files:
        print("No Markdown files found.")
        return 1

    # Stage 3 first (fast local link/syntax checks)
    local_errs = check_local_syntax_and_links(files)

    extracted: list[dict] = []
    gfm_errs: list[str] = []
    rem = None
    if not args.skip_api:
        batches: list[list[tuple[Path, str]]] = []
        cur: list[tuple[Path, str]] = []
        cur_sz = 0
        for fp in files:
            txt = fp.read_text(encoding="utf-8")
            if cur and cur_sz + len(txt) > 75000:
                batches.append(cur)
                cur, cur_sz = [], 0
            cur.append((fp, txt))
            cur_sz += len(txt)
        if cur:
            batches.append(cur)

        for batch in batches:
            parts = [
                f"\n\nAUDITMARKERSTART{idx}XYZ\n\n{txt}\n\nAUDITMARKEREND{idx}XYZ\n\n"
                for idx, (_, txt) in enumerate(batch)
            ]
            rendered, rem = gh_render("\n".join(parts))
            for idx, (fp, _) in enumerate(batch):
                m = re.search(rf"AUDITMARKERSTART{idx}XYZ(.*?)AUDITMARKEREND{idx}XYZ", rendered, re.S)
                if not m:
                    gfm_errs.append(f"{fp}: missing rendered marker segment")
                    continue
                seg = m.group(1)
                for pm in re.finditer(r'<pre\b[^>]*\blang="math"[^>]*>.*?</pre>', seg, re.S):
                    gfm_errs.append(f"{fp}: unrendered <pre lang=\"math\"> block (GitHub failed to convert ```math to <math-renderer>): {pm.group(0)[:140]}")
                for bm in re.finditer(r"\$<code[^>]*>.*?</code>\$", seg, re.S):
                    gfm_errs.append(f"{fp}: broken backtick math: {bm.group(0)[:140]}")
                for mr in re.finditer(r"<math-renderer\b([^>]*)>(.*?)</math-renderer>", seg, re.S):
                    attrs, raw_body = mr.group(1), mr.group(2)
                    is_display = "js-display-math" in attrs
                    if re.search(r"</?(?:em|strong|code|a|br)\b", raw_body):
                        gfm_errs.append(f"{fp}: HTML tag leaked inside <math-renderer>: {raw_body[:140]}")
                    # Match browser DOM textContent: unescape HTML entities ONCE (never twice!),
                    # so GitHub cmark-gfm double-escaping (&amp;lt; -> &lt;) is caught by MathJax!
                    tex = html_mod.unescape(raw_body).strip()
                    if is_display and tex.startswith("$$") and tex.endswith("$$"):
                        tex = tex[2:-2].strip()
                    elif not is_display and tex.startswith("$") and tex.endswith("$"):
                        tex = tex[1:-1].strip()
                    extracted.append({"file": str(fp), "display": is_display, "tex": tex})
                seg_clean = re.sub(r"<math-renderer\b[^>]*>.*?</math-renderer>", " [M] ", seg, flags=re.S)
                seg_clean = re.sub(r"<pre\b[^>]*>.*?</pre>", " [P] ", seg_clean, flags=re.S)
                seg_clean = re.sub(r"<code\b[^>]*>.*?</code>", " [C] ", seg_clean, flags=re.S)
                for line in seg_clean.splitlines():
                    if "$" in line:
                        gfm_errs.append(f"{fp}: unrendered '$': {line.strip()[:160]}")

    tex_errs: list[dict] = []
    if extracted:
        node_bin = find_node()
        mj_dir = Path(args.mathjax_dir)
        ensure_mathjax(mj_dir, node_bin)
        with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False, encoding="utf-8") as tf:
            json.dump(extracted, tf)
            tmp_json = tf.name
        try:
            env = os.environ.copy()
            env["MATHJAX_DIR"] = str(mj_dir)
            proc = subprocess.run(
                [node_bin, "-e", GH_STRICT_NODE_JS, tmp_json],
                env=env,
                check=True,
                capture_output=True,
                text=True,
            )
            res = json.loads(proc.stdout)
            tex_errs = res["errors"]
        finally:
            os.unlink(tmp_json)

    print(
        f"Verified {len(files)} file(s), {len(extracted)} <math-renderer> expression(s): "
        f"local_errs={len(local_errs)}, gfm_errs={len(gfm_errs)}, mathjax_tex_errs={len(tex_errs)}"
        + (f" (GitHub API remaining={rem})" if rem is not None else "")
    )
    for e in local_errs[:25]:
        print(f"  [LOCAL] {e}")
    for e in gfm_errs[:25]:
        print(f"  [GFM]   {e}")
    for e in tex_errs[:25]:
        print(f"  [TEX]   {e['file']} ({'DISPLAY' if e['display'] else 'INLINE'}): {e['msg']} :: {e['tex']}")

    return 0 if (not local_errs and not gfm_errs and not tex_errs) else 1


if __name__ == "__main__":
    sys.exit(main())
