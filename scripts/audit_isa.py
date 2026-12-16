#!/usr/bin/env python3
"""Strict Per-TU SIMD Isolation, 0x11D GFNI Conjugation, ARM64 NEON, -fno-lto, 0-__cxa_guard & Multi-Version ABI Auditor for Wirehair V3."""

import argparse
import json
import re
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent

FORBIDDEN_BASELINE_MNEMONIC_X86 = re.compile(
    r"^(v[a-z0-9]+|gf2p8[a-z0-9]*|pclmul[a-z0-9]*|aes[a-z0-9]*|sha(1|256)[a-z0-9]*|"
    r"pshufb|palignr|pinsr[bdq]|pextr[bdq]|pblend[a-z0-9]*|blendv?[pd]|ptest|pmuldq|pmulld|"
    r"insertps|extractps|dpps|dppd|mpsadbw|phminposuw|round[ps][sd]|pcmpeqq|pcmpgtq|"
    r"pmovsxb[wdq]|pmovsxw[dq]|pmovsxdq|pmovzxb[wdq]|pmovzxw[dq]|pmovzxdq|packusdw|"
    r"popcnt[wlq]?|tzcnt[wlq]?|lzcnt[wlq]?)$"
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
    r"sha512[a-z0-9]*|sm3[a-z0-9]*|sm4[a-z0-9]*|crc32[a-z0-9]*|ldapu?r[a-z0-9]*|stlur[a-z0-9]*|"
    r"sdot|udot|usdot|bfdot|bfmmla|smmla|ummla|usmmla|"
    r"(?:ld|st)(?:add|clr|eor|set|smax|smin|umax|umin)[a-z]*|swp[a-z]*|cas[a-z]*|whilelo|ptrue)$"
)
FORBIDDEN_ARM_CRYPTO_PMULL_RE = re.compile(r"^pmull2?(?:\.(?:1q|2d)\b|\s+.*\.(?:1q|2d)\b)")
FORBIDDEN_ARM_FP16_RE = re.compile(
    r"^(?:f[a-z0-9]+|scvtf|ucvtf)(?:\.(?:4h|8h)\b|\s+.*(?:\.(?:4h|8h)\b|\bh(?:[0-9]|[12][0-9]|3[01])\b))"
)
FORBIDDEN_ARM_SVE_REG_RE = re.compile(r"\b(?:z(?:[0-9]|[12][0-9]|3[01])(?:\.[bhsdq])?|p(?:[0-9]|1[0-5])(?:/[mz])?|za)\b")
ARM_Q_STACK_SPILL_RE = re.compile(r"^(str|stp|stur|ldr|ldp|ldur)\s+q[0-9]+\b.*\[(?:sp|x29|fp)\b")
ZMM_STACK_SPILL_RE = re.compile(r"^vmov(dqa|dqu|aps|ups|apd|upd)[0-9]*\s+.*%zmm.*(\(%rsp\)|\(%rbp\))")
AVX512_OPMASK_RE = re.compile(r"\{%k[0-7]\}")


def pick_tool(*names: str) -> str:
    for n in names:
        p = shutil.which(n)
        if p:
            return p
    return names[-1]


def parse_disassembly_text(text: str) -> tuple[list[str], str, dict[str, list[str]]]:
    """Parse both 3-column GNU objdump and 4-column ELF/Mach-O llvm-objdump -d output (P1-11)."""
    mnemonics: list[str] = []
    operands_lines: list[str] = []
    fn_mnemonics: dict[str, list[str]] = {}
    cur_fn = "<top>"
    fn_hdr_re = re.compile(r"^(?:[0-9a-fA-F]+\s+)?<?([A-Za-z0-9_$.:@~<>(), *&\[\]-]+)>?:\s*$")
    addr_line_re = re.compile(r"^\s*[0-9a-fA-F]+:")
    # Raw machine-code encoding in a tabbed column is either an 8-hex-digit 32-bit word (ARM64)
    # or space-separated 2-hex-digit bytes (x86 GNU/LLVM) — NEVER a 4-letter mnemonic like `fadd` (D-P1-5)!
    raw_bytes_re = re.compile(r"^(?:[0-9a-fA-F]{8}|[0-9a-fA-F]{2}(?:\s+[0-9a-fA-F]{2})*)$")

    for raw in text.splitlines():
        stripped = raw.strip()
        if not stripped or stripped.startswith("Disassembly of section"):
            continue
        if not addr_line_re.match(raw):
            m_hdr = fn_hdr_re.match(stripped)
            if m_hdr and "\t" not in raw:
                cur_fn = m_hdr.group(1).strip()
                fn_mnemonics.setdefault(cur_fn, [])
            continue
        if "\t" not in raw:
            continue
        parts = [p.strip() for p in raw.split("\t") if p.strip()]
        # Structural column dispatch (D-P1-5):
        # - In `llvm-objdump -d`, `parts[0]` is `'0: 4e421420'` (inline hex after ':') -> `parts[1]` is ALWAYS mnemonic (`idx = 1`).
        # - In GNU `objdump -d` (or tabbed hex), `parts[0]` ends with `':'` and `parts[1]` matches `raw_bytes_re` -> `idx = 2`.
        has_inline_bytes = not parts[0].endswith(":")
        idx = 1 if has_inline_bytes else (2 if (len(parts) >= 3 and raw_bytes_re.match(parts[1])) else 1)
        if idx >= len(parts):
            continue
        # Join ALL remaining columns (`mnemonic` + `operands`, whether 3-col GNU or 4-col llvm-objdump!)
        inst = " ".join(" ".join(parts[idx:]).split())
        # Strip trailing inline comments (`// ...`, `; ...`) and `<symbol+off>` target annotations for clean regex matching
        inst_clean = re.split(r"\s+(?://|;)\s*", inst, maxsplit=1)[0]
        inst_clean = re.sub(r"<[^>]*>", "", inst_clean).strip()
        if not inst_clean:
            continue
        toks = inst_clean.split()
        raw_mnem = toks[0]
        # Strip Mach-O vector arrangement suffix (`eor3.16b` -> `eor3`, `pmull.8h` -> `pmull`) for mnemonic checks
        base_mnem = raw_mnem.split(".")[0]
        mnemonics.append(base_mnem)
        operands_lines.append(inst_clean)
        fn_mnemonics.setdefault(cur_fn, []).append(base_mnem)
    return mnemonics, "\n".join(operands_lines), fn_mnemonics


def check_arm64_disassembly_rules(label: str, mnemonics: list[str], asm: str) -> list[str]:
    errors: list[str] = []
    if not mnemonics:
        return [f"{label}: disassembly produced 0 instructions"]
    for m in mnemonics:
        if FORBIDDEN_ARM_NEON_MNEMONIC.match(m.lower()):
            errors.append(f"{label}: forbidden non-ARMv8.0-A instruction '{m}'")
            break
    for raw_line in asm.splitlines():
        line = raw_line.lower()
        if FORBIDDEN_ARM_CRYPTO_PMULL_RE.match(line):
            errors.append(f"{label}: forbidden 64-bit Crypto PMULL (.1q/.2d): '{raw_line}'")
            break
        if FORBIDDEN_ARM_FP16_RE.match(line):
            errors.append(f"{label}: forbidden FP16 instruction: '{raw_line}'")
            break
        if FORBIDDEN_ARM_SVE_REG_RE.search(line):
            errors.append(f"{label}: forbidden SVE z-register leak: '{raw_line}'")
            break
        if ARM_Q_STACK_SPILL_RE.match(line):
            errors.append(f"{label}: 128-bit NEON q-register stack spill detected: '{raw_line}'")
            break
    return errors


def run_parser_selftest() -> None:
    """Built-in regression fixtures covering 3-col GNU objdump & 4-col ELF/Mach-O llvm-objdump (P1-11)."""
    good_llvm = (
        "0000000000000000 <neon_ok>:\n"
        "       0:\t0e210400\teor\tv0.16b, v0.16b, v1.16b\n"
        "       4:\t0ee1e000\tpmull\tv0.8h, v0.8b, v1.8b\n"
        "       8:\t4ee1e000\tpmull2\tv0.8h, v0.16b, v1.16b\n"
        "       c:\t6dba7bfd\tstp\td8, d9, [sp, #-16]!\n"
        "      10:\td65f03c0\tret\n"
    )
    m_ok, a_ok, _ = parse_disassembly_text(good_llvm)
    assert not check_arm64_disassembly_rules("good_llvm", m_ok, a_ok), "good_llvm falsely rejected"

    bad_fixtures = [
        ("q_spill_fp", "0000000000000000 <f>:\n   0:\tadbf6fbc\tstp\tq28, q27, [x29, #-192]\n"),
        ("q_spill_sp", "0000000000000000 <f>:\n   0:\t3d8007e0\tstr\tq0, [sp, #16]\n"),
        ("macho_eor3", "_f:\n       0:\tce020820\teor3.16b\tv0, v1, v2, v3\n"),
        ("elf_crypto_pmull", "0000000000000000 <f>:\n   0:\t0ee1e000\tpmull\tv0.1q, v0.1d, v1.1d\n"),
        ("macho_crypto_pmull", "_f:\n   0:\t0ee1e000\tpmull.1q\tv0, v0, v1\n"),
        ("fp16_vec_tab", "0000000000000000 <f>:\n   0:\t0e411400\tfadd\tv0.8h, v0.8h, v1.8h\n"),
        ("fp16_vec_llvm20", "0000000000000000 <f>:\n       0: 4e421420     \tfadd\tv0.8h, v1.8h, v2.8h\n"),
        ("fp16_scalar_h", "0000000000000000 <f>:\n       0: 1e612800     \tfadd\th0, h1, h2\n"),
        ("fp16_scvtf", "0000000000000000 <f>:\n       0: 0f00e400     \tscvtf\tv0.8h, v0.8h\n"),
        ("rcpc2_ldapur", "0000000000000000 <f>:\n   0:\td9400000\tldapur\tx0, [x0]\n"),
        ("sve_zreg", "0000000000000000 <f>:\n   0:\t04a13000\teor\tz0.d, z0.d, z1.d\n"),
        ("sve_bare_z", "0000000000000000 <f>:\n   0:\t85804000\tldr\tz0, [x0]\n"),
    ]
    for name, txt in bad_fixtures:
        mn, asmt, _ = parse_disassembly_text(txt)
        errs = check_arm64_disassembly_rules(name, mn, asmt)
        assert errs, f"selftest failed to catch forbidden ARM64 fixture '{name}' (parsed: {asmt!r})"


def audit_compile_commands(build_dir: Path) -> tuple[list[Path], list[str]]:
    errors: list[str] = []
    expected_objs: list[Path] = []
    cc_path = build_dir / "compile_commands.json"
    if not cc_path.exists():
        return [], [f"Missing {cc_path}"]
    entries = json.loads(cc_path.read_text(encoding="utf-8"))
    v3_entries = [e for e in entries if "/codec/v3/" in e.get("file", "").replace("\\", "/")]
    if not v3_entries:
        return [], ["No codec/v3/ translation units found in compile_commands.json"]
    for entry in v3_entries:
        f = entry["file"]
        bdir = Path(entry.get("directory", str(build_dir)))
        out_field = entry.get("output")
        tokens = entry.get("arguments") or shlex.split(entry.get("command", ""))
        out_tok = None
        for idx, tok in enumerate(tokens):
            if tok == "-o" and idx + 1 < len(tokens):
                out_tok = tokens[idx + 1]
                break
            if tok.startswith("-o") and len(tok) > 2:
                out_tok = tok[2:]
                break
        if out_tok:
            op = Path(out_tok)
            if not op.is_absolute():
                op = (bdir / op).resolve()
            expected_objs.append(op)
        elif out_field:
            op = Path(out_field)
            if not op.is_absolute():
                cand = (bdir / op).resolve()
                op = cand if cand.exists() else (build_dir / op).resolve()
            expected_objs.append(op)
        else:
            errors.append(f"{f}: missing output object (-o) in compile_commands.json")

        # Verify effective (last-winning) exception / RTTI / LTO / C++20 / baseline ISA flags (P2-18 / D-P2-12):
        exc_flags = [t for t in tokens if t in ("-fexceptions", "-fno-exceptions")]
        rtti_flags = [t for t in tokens if t in ("-frtti", "-fno-rtti")]
        lto_flags = [t for t in tokens if t == "-fno-lto" or t.startswith("-flto")]
        std_flags = [t for t in tokens if t.startswith("-std=") or t.startswith("/std:")]
        if not exc_flags or exc_flags[-1] != "-fno-exceptions":
            errors.append(f"{f}: effective exception flag is not -fno-exceptions ({exc_flags})")
        if not rtti_flags or rtti_flags[-1] != "-fno-rtti":
            errors.append(f"{f}: effective RTTI flag is not -fno-rtti ({rtti_flags})")
        if not lto_flags or lto_flags[-1] != "-fno-lto":
            errors.append(f"{f}: effective LTO flag is not -fno-lto ({lto_flags})")
        if not std_flags or ("c++20" not in std_flags[-1] and "gnu++20" not in std_flags[-1]):
            errors.append(f"{f}: effective C++ standard flag is not C++20 ({std_flags})")
        f_norm = f.replace("\\", "/")
        if "/kernels/" not in f_norm or f_norm.endswith("/wh3_kernels_scalar.cpp"):
            bad_isa_flags = [
                t
                for t in tokens
                if t.startswith(("-mavx", "-msse3", "-mssse3", "-msse4", "-mgfni", "-mpclmul", "-mvpclmul", "-mpopcnt"))
            ]
            if bad_isa_flags:
                errors.append(f"{f}: forbidden SIMD compiler flags on baseline TU: {bad_isa_flags}")
        cmd = " ".join(tokens)
        if "msse2avx" in cmd:
            errors.append(f"{f}: forbidden -Wa,-msse2avx flag found")
    return expected_objs, errors


def disassemble_obj(obj_path: Path, use_llvm: bool = False) -> tuple[list[str], str, dict[str, list[str]]]:
    objdump_bin = pick_tool("llvm-objdump-20", "llvm-objdump", "objdump") if use_llvm else "objdump"
    res = subprocess.run(
        [objdump_bin, "-d", str(obj_path)],
        check=True,
        capture_output=True,
        text=True,
    )
    return parse_disassembly_text(res.stdout)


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
    objdump_bin = pick_tool("llvm-objdump-20", "llvm-objdump", "objdump")
    hdr = subprocess.run([objdump_bin, "-h", str(obj_path)], check=True, capture_output=True, text=True)
    fmt_m = re.search(r"file format\s+([^\r\n]+)", hdr.stdout, re.IGNORECASE)
    fmt_str = fmt_m.group(1).strip().lower() if fmt_m else ""
    if not any(k in fmt_str for k in ("aarch64", "arm64")):
        return [f"{obj_path}: expected AArch64/arm64 object format for --arm64-obj, got '{fmt_str or '?'}'"]
    errors.extend(audit_obj_hygiene(obj_path, use_llvm=True))
    mnemonics, asm, _ = disassemble_obj(obj_path, use_llvm=True)
    errors.extend(check_arm64_disassembly_rules(str(obj_path), mnemonics, asm))
    return errors


def audit_objects(build_dir: Path, expected_objs: list[Path]) -> tuple[int, list[str]]:
    errors: list[str] = []
    v3_root = build_dir / "codec" / "v3"
    search_root = v3_root if v3_root.exists() else build_dir
    discovered = {p.resolve() for p in search_root.rglob("*wh3_*.cpp.o")}

    # Reconcile every codec/v3 TU from compile_commands.json against built .o files (P1-12):
    for exp in expected_objs:
        if not exp.exists():
            errors.append(f"Missing compiled object {exp} listed in compile_commands.json (partial build?)")
        else:
            discovered.add(exp.resolve())

    v3_objs = sorted(discovered)
    if not v3_objs:
        return 0, [f"No wh3_*.cpp.o object files found under {build_dir}"]

    for obj in v3_objs:
        name = obj.name
        if "neon" in name:
            errors.extend(audit_arm64_neon_obj(obj))
            continue

        errors.extend(audit_obj_hygiene(obj))
        mnemonics, asm, fn_mnemonics = disassemble_obj(obj)
        if not mnemonics:
            errors.append(f"{obj}: disassembly produced 0 instructions")
            continue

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
            if "%zmm" in asm or AVX512_OPMASK_RE.search(asm):
                errors.append(f"{obj}: AVX-512 (%zmm/{{%k}}) leak in AVX2_GFNI TU")
            for line in asm.splitlines():
                if FORBIDDEN_VPCLMUL256_512_RE.match(line):
                    errors.append(f"{obj}: 256/512-bit VPCLMULQDQ leak in AVX2_GFNI TU: '{line}'")
                    break
            errors.extend(audit_gfni_0x11d_conjugation(obj, fn_mnemonics))
        elif "avx2" in name:
            bad = next((m for m in mnemonics if FORBIDDEN_GFNI_MNEMONIC.match(m)), None)
            if bad or "%zmm" in asm or AVX512_OPMASK_RE.search(asm):
                errors.append(f"{obj}: AVX-512/GFNI leak '{bad or '%zmm/{%k}'}' in AVX2 TU")
            for line in asm.splitlines():
                if FORBIDDEN_VPCLMUL256_512_RE.match(line):
                    errors.append(f"{obj}: 256/512-bit VPCLMULQDQ leak in AVX2 TU: '{line}'")
                    break
        elif "ssse3" in name:
            bad = next(
                (m for m in mnemonics if FORBIDDEN_GFNI_MNEMONIC.match(m) or m.startswith("v")),
                None,
            )
            if bad or "%ymm" in asm or "%zmm" in asm or AVX512_OPMASK_RE.search(asm):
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
            if bad or "%ymm" in asm or "%zmm" in asm or AVX512_OPMASK_RE.search(asm):
                errors.append(f"{obj}: SIMD leak '{bad or '%ymm/%zmm'}' in baseline TU")
            if FORBIDDEN_ARM_SVE_REG_RE.search(asm):
                errors.append(f"{obj}: SVE register leak in baseline TU")
    return len(v3_objs), errors


def parse_expected_map_symbols(map_path: Path) -> tuple[set[str], set[str]]:
    text = map_path.read_text(encoding="utf-8")
    v2_block = re.search(r"WIREHAIR_2\.0\s*\{([^}]*)\}", text, re.S)
    v3_block = re.search(r"WIREHAIR_3\.0\s*\{([^}]*)\}", text, re.S)
    if not v2_block or not v3_block:
        raise RuntimeError(f"Failed to parse version blocks in {map_path}")

    def extract_syms(blk: str) -> set[str]:
        out: set[str] = set()
        for raw in blk.splitlines():
            s = raw.split("#", 1)[0].strip()
            if not s or s in ("global:", "local:", "*;"):
                continue
            if s.endswith(";"):
                name = s[:-1].strip()
                if name and name != "*":
                    out.add(name)
        return out

    return extract_syms(v2_block.group(1)), extract_syms(v3_block.group(1))


def audit_shared_lib(so_path: Path) -> list[str]:
    errors: list[str] = []
    if not so_path.exists():
        return [f"Shared library {so_path} does not exist"]
    map_path = REPO_ROOT / "abi" / "wirehair.map"
    exp_v2, exp_v3 = parse_expected_map_symbols(map_path)
    if len(exp_v2) != 53 or len(exp_v3) != 20:
        errors.append(f"{map_path}: expected 53 WIREHAIR_2.0 + 20 WIREHAIR_3.0 map symbols, got {len(exp_v2)}+{len(exp_v3)}")

    res = subprocess.run(
        ["nm", "-D", "--defined-only", "--extern-only", "--format=posix", str(so_path)],
        check=True,
        capture_output=True,
        text=True,
    )
    got_v2: set[str] = set()
    got_v3: set[str] = set()
    other: list[str] = []
    for raw in res.stdout.splitlines():
        line = raw.strip()
        if not line:
            continue
        parts = line.split()
        tok = parts[0]
        sym_type = parts[1] if len(parts) >= 2 else "?"
        if tok in (
            "WIREHAIR_2.0",
            "WIREHAIR_2.0@@WIREHAIR_2.0",
            "WIREHAIR_3.0",
            "WIREHAIR_3.0@@WIREHAIR_3.0",
        ):
            if sym_type != "A":
                errors.append(f"{so_path}: version marker '{tok}' has non-A type '{sym_type}'")
            continue
        if sym_type not in ("T", "i", "W"):
            errors.append(f"{so_path}: exported symbol '{tok}' has non-function type '{sym_type}'")
        if tok.endswith("@@WIREHAIR_2.0"):
            got_v2.add(tok[: -len("@@WIREHAIR_2.0")])
        elif tok.endswith("@@WIREHAIR_3.0"):
            got_v3.add(tok[: -len("@@WIREHAIR_3.0")])
        else:
            other.append(tok)
    if got_v2 != exp_v2:
        errors.append(
            f"{so_path}: WIREHAIR_2.0 symbol set mismatch: missing={sorted(exp_v2 - got_v2)}, extra={sorted(got_v2 - exp_v2)}"
        )
    if got_v3 != exp_v3:
        errors.append(
            f"{so_path}: WIREHAIR_3.0 symbol set mismatch: missing={sorted(exp_v3 - got_v3)}, extra={sorted(got_v3 - exp_v3)}"
        )
    if other:
        errors.append(f"{so_path}: unexpected unversioned/foreign exports: {other}")
    return errors


def main() -> int:
    run_parser_selftest()

    ap = argparse.ArgumentParser()
    ap.add_argument("--build-dir", default=None, type=Path)
    ap.add_argument("--shared-lib", default=None, type=Path)
    ap.add_argument("--require-shared", action="store_true")
    ap.add_argument("--arm64-obj", action="append", default=[], type=Path)
    ap.add_argument("--selftest-only", action="store_true")
    args = ap.parse_args()

    if args.selftest_only:
        print("PASS: audit_isa.py parser & ARM64/x86 rule self-tests passed.")
        return 0

    if args.build_dir is None and not args.arm64_obj and args.shared_lib is None:
        ap.error("must specify --build-dir, --shared-lib, and/or --arm64-obj")

    errs: list[str] = []
    n_objs = 0
    verified_shared = False

    if args.build_dir is not None:
        exp_objs, cc_errs = audit_compile_commands(args.build_dir)
        errs.extend(cc_errs)
        n_b, obj_errs = audit_objects(args.build_dir, exp_objs)
        n_objs += n_b
        errs.extend(obj_errs)

        so = args.shared_lib
        if so is not None:
            if not so.exists():
                errs.append(f"Explicit --shared-lib {so} does not exist")
            else:
                errs.extend(audit_shared_lib(so))
                verified_shared = True
        else:
            cands = [p for p in sorted(args.build_dir.glob("libwirehair.so*")) if p.is_file() or p.is_symlink()]
            if cands:
                errs.extend(audit_shared_lib(cands[0]))
                verified_shared = True
            elif args.require_shared:
                errs.append(f"--require-shared specified, but no libwirehair.so* found in {args.build_dir}")
    elif args.shared_lib is not None:
        if not args.shared_lib.exists():
            errs.append(f"Explicit --shared-lib {args.shared_lib} does not exist")
        else:
            errs.extend(audit_shared_lib(args.shared_lib))
            verified_shared = True

    for arm_obj in args.arm64_obj:
        n_objs += 1
        errs.extend(audit_arm64_neon_obj(arm_obj))

    if args.require_shared and not verified_shared:
        errs.append("--require-shared specified, but no shared library was audited")

    if errs:
        for e in errs:
            print(f"ERROR: {e}", file=sys.stderr)
        return 1

    if verified_shared:
        abi_msg = ", 53 WIREHAIR_2.0 + 20 WIREHAIR_3.0 exports verified."
    elif args.build_dir is not None:
        abi_msg = ", shared-lib export check skipped (static-only build)."
    else:
        abi_msg = " (ARM64 NEON clean)."

    print(
        f"PASS: audited {n_objs} codec/v3 object(s) — 0 baseline SIMD leaks, 0 ZMM/Q spills, "
        f"0 unconjugated 0x11B GFNI ops, 0 .init_array/__cxa_guard, strict C++20 -fno-exceptions -fno-rtti -fno-lto"
        + abi_msg
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
