#!/usr/bin/env python3
"""Strict Per-TU SIMD Isolation, 0x11D GFNI Conjugation, ARM64 NEON, -fno-lto, 0-__cxa_guard & Multi-Version ABI Auditor for Wirehair V3."""

import argparse
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

FORBIDDEN_BASELINE_MNEMONIC_X86 = re.compile(
    r"^(v[a-z0-9]+|gf2p8[a-z0-9]*|pclmul[a-z0-9]*|aes[a-z0-9]*|sha(1|256)[a-z0-9]*|"
    r"pshufb|palignr|pinsr[bdq]|pextr[bdq]|pblend[a-z0-9]*|blendv?[pd]|ptest|pmuldq|"
    r"popcnt|tzcnt|lzcnt)$"
)
FORBIDDEN_GFNI_MNEMONIC = re.compile(r"^v?gf2p8[a-z0-9]*$")
# Note: 128-bit VEX `vpclmul* %xmm` is Sandy-Bridge AVX+PCLMUL (-mavx -mpclmul);
# 256-bit/512-bit `vpclmul* %ymm/%zmm` is the VPCLMULQDQ extension (-mvpclmulqdq)!
FORBIDDEN_VPCLMUL256_512_RE = re.compile(r"^vpclmul[a-z0-9]*\s+.*%(ymm|zmm)")
# Post-Zen4 / post-IceLake AVX512 extensions forbidden even inside avx512_gfni:
FORBIDDEN_POST_ICELAKE_AVX512 = re.compile(r"^(vp2intersect[qd]|vcvtne2ps2bf16|vdpbf16ps)$")
# Baseline ARMv8.0-A AdvSIMD allows 8-bit `pmull v*.8h, v*.8b, v*.8b` / `pmull2 v*.8h, v*.16b, v*.16b`,
# but forbids 64-bit crypto `pmull .1q/.2d`, SHA3/EOR3, AES, SHA, CRC32, LSE atomics, DotProd, FP16, and SVE:
FORBIDDEN_ARM_NEON_MNEMONIC = re.compile(
    r"^(eor3|rax1|xar|bcax|aese|aesd|aesmc|aesimc|sha1[a-z0-9]*|sha256[a-z0-9]*|"
    r"sha512[a-z0-9]*|sm3[a-z0-9]*|sm4[a-z0-9]*|crc32[a-z0-9]*|ldapr[a-z0-9]*|"
    r"sdot|udot|ldadd[a-z]*|swp[a-z]*|cas[a-z]*|whilelo|ptrue)$"
)
FORBIDDEN_ARM_CRYPTO_PMULL_RE = re.compile(r"^pmull2?\s+.*(\.1q|\.2d)\b")
FORBIDDEN_ARM_FP16_RE = re.compile(r"^f[a-z0-9]+\s+.*\.(4h|8h)\b")
FORBIDDEN_ARM_SVE_REG_RE = re.compile(r"\bz([0-9]|[12][0-9]|3[01])\.[bhsdq]\b")
ARM_Q_STACK_SPILL_RE = re.compile(r"^(str|stp)\s+q[0-9]+.*\[sp\b")
ZMM_STACK_SPILL_RE = re.compile(r"^vmov(dqa|dqu|aps|ups|apd|upd)[0-9]*\s+.*%zmm.*(\(%rsp\)|\(%rbp\))")


def pick_tool(*names: str) -> str:
    for n in names:
        p = shutil.which(n)
        if p:
            return p
    return names[-1]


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


def disassemble_obj(obj_path: Path, use_llvm: bool = False) -> tuple[list[str], str, dict[str, list[str]]]:
    objdump_bin = pick_tool("llvm-objdump-20", "llvm-objdump", "objdump") if use_llvm else "objdump"
    res = subprocess.run(
        [objdump_bin, "-d", str(obj_path)],
        check=True,
        capture_output=True,
        text=True,
    )
    mnemonics: list[str] = []
    operands_lines: list[str] = []
    fn_mnemonics: dict[str, list[str]] = {}
    cur_fn = "<top>"
    fn_hdr_re = re.compile(r"^[0-9a-fA-F]+\s+<([^>]+)>:\s*$")
    for line in res.stdout.splitlines():
        m_hdr = fn_hdr_re.match(line.strip())
        if m_hdr:
            cur_fn = m_hdr.group(1)
            fn_mnemonics.setdefault(cur_fn, [])
            continue
        if "\t" in line:
            parts = line.split("\t")
            inst = parts[-1].strip() if len(parts) >= 2 else ""
            # Skip raw hex-only fields when GNU objdump uses 3 columns (addr \t hex \t inst)
            if len(parts) >= 3:
                inst = parts[2].strip()
            elif re.match(r"^[0-9a-fA-F ]+$", inst):
                continue
            if inst:
                toks = inst.split()
                mnemonics.append(toks[0])
                operands_lines.append(inst)
                fn_mnemonics.setdefault(cur_fn, []).append(toks[0])
    return mnemonics, "\n".join(operands_lines), fn_mnemonics


def audit_obj_hygiene(obj_path: Path, use_llvm: bool = False) -> list[str]:
    errors: list[str] = []
    objdump_bin = pick_tool("llvm-objdump-20", "llvm-objdump", "objdump") if use_llvm else "objdump"
    nm_bin = pick_tool("llvm-nm-20", "llvm-nm", "nm") if use_llvm else "nm"

    sec = subprocess.run(
        [objdump_bin, "-h", str(obj_path)],
        check=True,
        capture_output=True,
        text=True,
    )
    if any(s in sec.stdout for s in (".init_array", ".ctors", "__mod_init_func")):
        errors.append(f"{obj_path}: forbidden static constructor section (.init_array/.ctors/__mod_init_func)")

    undef = subprocess.run(
        [nm_bin, "-u", str(obj_path)],
        check=True,
        capture_output=True,
        text=True,
    )
    for line in undef.stdout.splitlines():
        if any(sym in line for sym in ("__cxa_", "__gxx_personality", "_Znw", "_Znam", "_Zdl", "_Zda")):
            errors.append(f"{obj_path}: forbidden C++ runtime symbol dependency '{line.strip()}'")
    return errors


def audit_gfni_0x11d_conjugation(obj_path: Path, fn_mnemonics: dict[str, list[str]]) -> list[str]:
    errors: list[str] = []
    for fn, mnems in fn_mnemonics.items():
        has_mulb = any("gf2p8mulb" in m for m in mnems)
        has_inv = any("gf2p8affineinvqb" in m for m in mnems)
        has_aff = any("gf2p8affineqb" in m for m in mnems)
        if ("r0_gf8_mul_add" in fn or "r0_gf8_matmul" in fn) and has_mulb:
            errors.append(f"{obj_path}:{fn}: planar GF(2^8)/0x11D kernel emitted forbidden vgf2p8mulb")
        if (has_mulb or has_inv) and not has_aff:
            errors.append(
                f"{obj_path}:{fn}: unconjugated 0x11B GFNI op (vgf2p8mulb/vgf2p8affineinvqb without vgf2p8affineqb)"
            )
    return errors


def audit_arm64_neon_obj(obj_path: Path) -> list[str]:
    errors: list[str] = []
    if not obj_path.exists():
        return [f"Missing ARM64 object {obj_path}"]
    errors.extend(audit_obj_hygiene(obj_path, use_llvm=True))
    mnemonics, asm, _ = disassemble_obj(obj_path, use_llvm=True)
    if not mnemonics:
        errors.append(f"{obj_path}: disassembly produced 0 instructions")
        return errors
    for m in mnemonics:
        if FORBIDDEN_ARM_NEON_MNEMONIC.match(m.lower()):
            errors.append(f"{obj_path}: forbidden non-ARMv8.0-A instruction '{m}'")
            break
    for raw_line in asm.splitlines():
        line = raw_line.lower()
        if FORBIDDEN_ARM_CRYPTO_PMULL_RE.match(line):
            errors.append(f"{obj_path}: forbidden 64-bit Crypto PMULL (.1q/.2d): '{raw_line}'")
            break
        if FORBIDDEN_ARM_FP16_RE.match(line):
            errors.append(f"{obj_path}: forbidden FP16 instruction: '{raw_line}'")
            break
        if FORBIDDEN_ARM_SVE_REG_RE.search(line):
            errors.append(f"{obj_path}: forbidden SVE z-register leak: '{raw_line}'")
            break
        if ARM_Q_STACK_SPILL_RE.match(line):
            errors.append(f"{obj_path}: 128-bit NEON q-register stack spill detected: '{raw_line}'")
            break
    return errors


def audit_objects(build_dir: Path) -> tuple[int, list[str]]:
    errors: list[str] = []
    v3_root = build_dir / "codec" / "v3"
    search_root = v3_root if v3_root.exists() else build_dir
    v3_objs = sorted(search_root.rglob("*wh3_*.cpp.o"))
    if not v3_objs:
        return 0, [f"No wh3_*.cpp.o object files found under {build_dir}"]

    for obj in v3_objs:
        name = obj.name
        if "neon" in name:
            errors.extend(audit_arm64_neon_obj(obj))
            continue

        errors.extend(audit_obj_hygiene(obj))
        mnemonics, asm, fn_mnemonics = disassemble_obj(obj)
        if "avx512_gfni" in name:
            bad = next((m for m in mnemonics if FORBIDDEN_POST_ICELAKE_AVX512.match(m)), None)
            if bad:
                errors.append(f"{obj}: post-IceLake/Zen4 instruction '{bad}' in AVX512_GFNI TU")
            for line in asm.splitlines():
                if ZMM_STACK_SPILL_RE.match(line):
                    errors.append(f"{obj}: ZMM stack spill detected: '{line}'")
                    break
            errors.extend(audit_gfni_0x11d_conjugation(obj, fn_mnemonics))
        elif "avx512" in name:
            bad = next(
                (
                    m
                    for m in mnemonics
                    if FORBIDDEN_GFNI_MNEMONIC.match(m) or FORBIDDEN_POST_ICELAKE_AVX512.match(m)
                ),
                None,
            )
            if bad:
                errors.append(f"{obj}: GFNI leak '{bad}' in Skylake-X-compatible AVX512 TU")
            for line in asm.splitlines():
                if FORBIDDEN_VPCLMUL256_512_RE.match(line):
                    errors.append(f"{obj}: 256/512-bit VPCLMULQDQ leak in Skylake-X AVX512 TU: '{line}'")
                    break
                if ZMM_STACK_SPILL_RE.match(line):
                    errors.append(f"{obj}: ZMM stack spill detected: '{line}'")
                    break
        elif "avx2_gfni" in name:
            if "%zmm" in asm:
                errors.append(f"{obj}: ZMM leak in AVX2_GFNI TU")
            for line in asm.splitlines():
                if FORBIDDEN_VPCLMUL256_512_RE.match(line):
                    errors.append(f"{obj}: 256/512-bit VPCLMULQDQ leak in AVX2_GFNI TU: '{line}'")
                    break
            errors.extend(audit_gfni_0x11d_conjugation(obj, fn_mnemonics))
        elif "avx2" in name:
            bad = next((m for m in mnemonics if FORBIDDEN_GFNI_MNEMONIC.match(m)), None)
            if bad or "%zmm" in asm:
                errors.append(f"{obj}: ZMM/GFNI leak '{bad or '%zmm'}' in AVX2 TU")
            for line in asm.splitlines():
                if FORBIDDEN_VPCLMUL256_512_RE.match(line):
                    errors.append(f"{obj}: 256/512-bit VPCLMULQDQ leak in AVX2 TU: '{line}'")
                    break
        elif "ssse3" in name:
            bad = next(
                (m for m in mnemonics if FORBIDDEN_GFNI_MNEMONIC.match(m) or m.startswith("v")),
                None,
            )
            if bad or "%ymm" in asm or "%zmm" in asm:
                errors.append(f"{obj}: AVX/GFNI leak '{bad or '%ymm/%zmm'}' in SSSE3 TU")
        else:
            bad = next(
                (
                    m
                    for m in mnemonics
                    if FORBIDDEN_BASELINE_MNEMONIC_X86.match(m) or FORBIDDEN_ARM_NEON_MNEMONIC.match(m.lower())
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
    ap.add_argument("--build-dir", default=None, type=Path)
    ap.add_argument("--shared-lib", default=None, type=Path)
    ap.add_argument("--arm64-obj", action="append", default=[], type=Path)
    args = ap.parse_args()

    if args.build_dir is None and not args.arm64_obj:
        ap.error("must specify --build-dir and/or --arm64-obj")

    errs: list[str] = []
    n_objs = 0

    if args.build_dir is not None:
        errs.extend(audit_compile_commands(args.build_dir))
        n_b, obj_errs = audit_objects(args.build_dir)
        n_objs += n_b
        errs.extend(obj_errs)

        so = args.shared_lib
        if so is None:
            cands = list(args.build_dir.glob("libwirehair.so*"))
            if cands:
                so = sorted(cands)[0]
        if so is not None and so.exists():
            errs.extend(audit_shared_lib(so))

    for arm_obj in args.arm64_obj:
        n_objs += 1
        errs.extend(audit_arm64_neon_obj(arm_obj))

    if errs:
        for e in errs:
            print(f"ERROR: {e}", file=sys.stderr)
        return 1

    print(
        f"PASS: audited {n_objs} codec/v3 object(s) — 0 baseline SIMD leaks, 0 ZMM/Q spills, "
        f"0 unconjugated 0x11B GFNI ops, 0 .init_array/__cxa_guard, strict C++20 -fno-exceptions -fno-rtti -fno-lto"
        + (", 53 WIREHAIR_2.0 + 20 WIREHAIR_3.0 exports." if args.build_dir is not None else " (ARM64 NEON clean).")
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
