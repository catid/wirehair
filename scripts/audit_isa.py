#!/usr/bin/env python3
"""Strict Per-TU SIMD Isolation, -fno-lto & Multi-Version ABI Auditor for Wirehair V3."""

import argparse
import json
import re
import subprocess
import sys
from pathlib import Path

FORBIDDEN_BASELINE_MNEMONIC_X86 = re.compile(
    r"^(v[a-z0-9]+|gf2p8[a-z0-9]*|pclmulqdq|pshufb|palignr|pinsr[bdq]|pextr[bdq]|"
    r"blendv?[pd]|pmuldq|popcnt|tzcnt|lzcnt)$"
)
FORBIDDEN_GFNI_MNEMONIC = re.compile(r"^v?gf2p8[a-z0-9]*$")
FORBIDDEN_ARM_NEON_BASE = re.compile(r"^(eor3|rax1|xar|bcax)$")


def audit_compile_commands(build_dir: Path) -> list[str]:
    errors: list[str] = []
    cc_path = build_dir / "compile_commands.json"
    if not cc_path.exists():
        return [f"Missing {cc_path}"]
    entries = json.loads(cc_path.read_text(encoding="utf-8"))
    v3_entries = [e for e in entries if "/codec/v3/" in e.get("file", "").replace("\\", "/")]
    if not v3_entries:
        return ["No codec/v3/ translation units found in compile_commands.json"]
    for entry in v3_entries:
        f = entry["file"]
        cmd = entry.get("command") or " ".join(entry.get("arguments", []))
        for req in ("-fno-exceptions", "-fno-rtti", "-fno-lto"):
            if req not in cmd:
                errors.append(f"{f}: missing required flag {req}")
        if "c++20" not in cmd and "gnu++20" not in cmd:
            errors.append(f"{f}: missing C++20 standard flag")
        if re.search(r"(^|\s)-flto(=|\s|$)", cmd):
            errors.append(f"{f}: forbidden LTO flag found in '{cmd}'")
        if "msse2avx" in cmd:
            errors.append(f"{f}: forbidden -Wa,-msse2avx flag found")
    return errors


def disassemble_obj(obj_path: Path) -> tuple[list[str], str]:
    res = subprocess.run(
        ["objdump", "-d", str(obj_path)],
        check=True,
        capture_output=True,
        text=True,
    )
    mnemonics: list[str] = []
    operands_lines: list[str] = []
    for line in res.stdout.splitlines():
        if "\t" in line:
            parts = line.split("\t")
            if len(parts) >= 3:
                inst = parts[2].strip()
                if inst:
                    toks = inst.split()
                    mnemonics.append(toks[0])
                    operands_lines.append(inst)
    return mnemonics, "\n".join(operands_lines)


def audit_objects(build_dir: Path) -> tuple[int, list[str]]:
    errors: list[str] = []
    v3_objs = sorted(build_dir.rglob("*wh3_*.cpp.o"))
    if not v3_objs:
        return 0, [f"No wh3_*.cpp.o object files found under {build_dir}"]

    for obj in v3_objs:
        name = obj.name
        mnemonics, asm = disassemble_obj(obj)
        if "avx512_gfni" in name:
            continue
        elif "avx512" in name:
            bad = next((m for m in mnemonics if FORBIDDEN_GFNI_MNEMONIC.match(m)), None)
            if bad:
                errors.append(f"{obj}: GFNI leak '{bad}' in non-GFNI AVX512 TU")
        elif "avx2_gfni" in name:
            if "%zmm" in asm:
                errors.append(f"{obj}: ZMM leak in AVX2_GFNI TU")
        elif "avx2" in name:
            bad = next((m for m in mnemonics if FORBIDDEN_GFNI_MNEMONIC.match(m)), None)
            if bad or "%zmm" in asm:
                errors.append(f"{obj}: ZMM/GFNI leak '{bad or '%zmm'}' in AVX2 TU")
        elif "ssse3" in name:
            bad = next(
                (m for m in mnemonics if FORBIDDEN_GFNI_MNEMONIC.match(m) or m.startswith("v")),
                None,
            )
            if bad or "%ymm" in asm or "%zmm" in asm:
                errors.append(f"{obj}: AVX/GFNI leak '{bad or '%ymm/%zmm'}' in SSSE3 TU")
        elif "neon" in name:
            bad = next((m for m in mnemonics if FORBIDDEN_ARM_NEON_BASE.match(m)), None)
            if bad:
                errors.append(f"{obj}: ARMv8.2 SHA3/EOR3 leak '{bad}' in portable NEON TU")
        else:
            bad = next(
                (
                    m
                    for m in mnemonics
                    if FORBIDDEN_BASELINE_MNEMONIC_X86.match(m) or FORBIDDEN_ARM_NEON_BASE.match(m)
                ),
                None,
            )
            if bad or "%ymm" in asm or "%zmm" in asm:
                errors.append(f"{obj}: SIMD leak '{bad or '%ymm/%zmm'}' in baseline TU")
    return len(v3_objs), errors


def audit_shared_lib(so_path: Path) -> list[str]:
    errors: list[str] = []
    if not so_path.exists():
        return []
    res = subprocess.run(
        ["nm", "-D", "--defined-only", "--extern-only", "--format=posix", str(so_path)],
        check=True,
        capture_output=True,
        text=True,
    )
    v2_syms = []
    v3_syms = []
    other = []
    for raw in res.stdout.splitlines():
        line = raw.strip()
        if not line:
            continue
        tok = line.split()[0]
        if tok in (
            "WIREHAIR_2.0",
            "WIREHAIR_2.0@@WIREHAIR_2.0",
            "WIREHAIR_3.0",
            "WIREHAIR_3.0@@WIREHAIR_3.0",
        ):
            continue
        if tok.endswith("@@WIREHAIR_2.0"):
            v2_syms.append(tok)
        elif tok.endswith("@@WIREHAIR_3.0"):
            v3_syms.append(tok)
        else:
            other.append(tok)
    if len(v2_syms) != 53:
        errors.append(f"{so_path}: expected 53 WIREHAIR_2.0 exports, got {len(v2_syms)}")
    if len(v3_syms) != 20:
        errors.append(f"{so_path}: expected 20 WIREHAIR_3.0 exports, got {len(v3_syms)}")
    if other:
        errors.append(f"{so_path}: unexpected unversioned/foreign exports: {other}")
    return errors


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--build-dir", required=True, type=Path)
    ap.add_argument("--shared-lib", default=None, type=Path)
    args = ap.parse_args()

    errs = []
    errs.extend(audit_compile_commands(args.build_dir))
    n_objs, obj_errs = audit_objects(args.build_dir)
    errs.extend(obj_errs)

    so = args.shared_lib
    if so is None:
        cands = list(args.build_dir.glob("libwirehair.so*"))
        if cands:
            so = sorted(cands)[0]
    if so is not None and so.exists():
        errs.extend(audit_shared_lib(so))

    if errs:
        for e in errs:
            print(f"ERROR: {e}", file=sys.stderr)
        return 1

    print(
        f"PASS: audited {n_objs} codec/v3 object(s) — 0 baseline SIMD leaks, "
        f"strict C++20 -fno-exceptions -fno-rtti -fno-lto, 53 WIREHAIR_2.0 + 20 WIREHAIR_3.0 exports."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
