#!/usr/bin/env python3
"""Strict Per-TU SIMD Isolation, Pure-Binary GFNI, ARM64 NEON, -fno-lto, 0-__cxa_guard & Multi-Version ABI Auditor for Wirehair V3."""

from __future__ import annotations

import argparse
import json
import re
import shlex
import shutil
import struct
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Dict, FrozenSet, List, Optional, Sequence, Set, Tuple

REPO_ROOT = Path(__file__).resolve().parent.parent

# Frozen exact ABI symbol manifests (prevents synchronized rename/deletion in abi/wirehair.map!)
FROZEN_WIREHAIR_2_0_EXPORTS: FrozenSet[str] = frozenset({
    "wirehair_decode",
    "wirehair_decoder_becomes_encoder",
    "wirehair_decoder_create",
    "wirehair_decoder_create_ex",
    "wirehair_decoder_create_profile_ex",
    "wirehair_encode",
    "wirehair_encoder_create",
    "wirehair_encoder_create_ex",
    "wirehair_encoder_create_owned",
    "wirehair_encoder_create_owned_ex",
    "wirehair_encoder_create_profile_ex",
    "wirehair_encoder_detach_input",
    "wirehair_free",
    "wirehair_init_",
    "wirehair_k6_decode",
    "wirehair_k6_decoder_create",
    "wirehair_k6_encode",
    "wirehair_k6_encoder_create",
    "wirehair_k6_encoder_create_profile",
    "wirehair_k6_encoder_detach_input",
    "wirehair_k6_free",
    "wirehair_k6_profile_validate",
    "wirehair_k6_recover",
    "wirehair_recover",
    "wirehair_recover_block",
    "wirehair_recover_block_ex",
    "wirehair_result_string",
    "wirehair_small_decode",
    "wirehair_small_decoder_create",
    "wirehair_small_encode",
    "wirehair_small_encoder_create",
    "wirehair_small_encoder_create_profile",
    "wirehair_small_encoder_detach_input",
    "wirehair_small_free",
    "wirehair_small_profile_validate",
    "wirehair_small_recover",
    "wirehair_v2_decode",
    "wirehair_v2_decoder_create",
    "wirehair_v2_encode",
    "wirehair_v2_encoder_create",
    "wirehair_v2_encoder_create_profile",
    "wirehair_v2_encoder_create_profile_id",
    "wirehair_v2_encoder_create_profile_id_with_options",
    "wirehair_v2_encoder_create_profile_with_options",
    "wirehair_v2_encoder_create_with_options",
    "wirehair_v2_encoder_detach_input",
    "wirehair_v2_free",
    "wirehair_v2_profile_deserialize",
    "wirehair_v2_profile_serialize",
    "wirehair_v2_profile_validate",
    "wirehair_v2_recover",
    "wirehair_v2_result_string",
    "wirehair_wire_profile_init",
})

FROZEN_WIREHAIR_3_0_EXPORTS: FrozenSet[str] = frozenset({
    "wirehair_v3_active_isa_name",
    "wirehair_v3_decoder_commit_slot",
    "wirehair_v3_decoder_init",
    "wirehair_v3_decoder_push_packet",
    "wirehair_v3_decoder_recover",
    "wirehair_v3_decoder_recover_block",
    "wirehair_v3_decoder_requirements",
    "wirehair_v3_decoder_reserve_slot",
    "wirehair_v3_decoder_try_decode",
    "wirehair_v3_descriptor_init",
    "wirehair_v3_descriptor_serialize",
    "wirehair_v3_descriptor_validate",
    "wirehair_v3_encoder_detach_input",
    "wirehair_v3_encoder_emit_packet",
    "wirehair_v3_encoder_emit_repair",
    "wirehair_v3_encoder_emit_repair_batch",
    "wirehair_v3_encoder_encode_block",
    "wirehair_v3_encoder_init",
    "wirehair_v3_encoder_requirements",
    "wirehair_v3_result_string",
})

assert len(FROZEN_WIREHAIR_2_0_EXPORTS) == 53
assert len(FROZEN_WIREHAIR_3_0_EXPORTS) == 20

FORBIDDEN_BASELINE_MNEMONIC_X86 = re.compile(
    r"^(v[a-z0-9]+|gf2p8[a-z0-9]*|pclmul[a-z0-9]*|aes[a-z0-9]*|sha(1|256)[a-z0-9]*|"
    r"pshufb|palignr|pinsr[bdq]|pextr[bdq]|pblend[a-z0-9]*|blendv?[pd]|ptest|pmuldq|pmulld|"
    r"insertps|extractps|dpps|dppd|mpsadbw|phminposuw|round[ps][sd]|pcmpeqq|pcmpgtq|"
    r"pmovsxb[wdq]|pmovsxw[dq]|pmovsxdq|pmovzxb[wdq]|pmovzxw[dq]|pmovzxdq|packusdw|"
    r"popcnt[wlq]?|tzcnt[wlq]?|lzcnt[wlq]?)$"
)
FORBIDDEN_GFNI_MNEMONIC = re.compile(r"^v?gf2p8[a-z0-9]*$")
# Pure-binary Wirehair V3 uses ONLY `vgf2p8affineqb` for 8x8 binary GF(2) bit-panels — ZERO GF(2^8) mul/inv!
FORBIDDEN_GF8_GFNI_MNEMONIC = re.compile(r"^v?gf2p8(?:mulb|affineinvqb)$")
# Note: 128-bit VEX `vpclmul* %xmm` is Sandy-Bridge AVX+PCLMUL (-mavx -mpclmul);
# 256-bit/512-bit `vpclmul* %ymm/%zmm` is the VPCLMULQDQ extension (-mvpclmulqdq)!
FORBIDDEN_VPCLMUL256_512_RE = re.compile(r"^vpclmul[a-z0-9]*\s+.*%(ymm|zmm)")
# Post-IceLake / post-Zen4 AVX512 extensions forbidden even inside avx512_gfni:
FORBIDDEN_POST_ICELAKE_AVX512 = re.compile(
    r"^(?:vp2intersect[qd]|vcvtne[a-z0-9]*|vdpbf16ps|vbcstne[a-z0-9]*|vpmadd52[hl]uq|"
    r"vpconflict[dq]|vplzcnt[dq]|vexp2p[sd]|vrcp28[ps][sd]|vrsqrt28[ps][sd]|"
    r"vpermb|vperm[ti]2b|vpmultishiftqb|vpshufbitqmb|vpcompress[bw]|vpexpand[bw]|"
    r"vpshld[wdq]?|vpshrd[wdq]?|vpshldv[wdq]|vpshrdv[wdq]|vpopcnt[bwdq]|"
    r"v4fmadd[ps]s|v4fnmadd[ps]s|vp4dpwssd(?:s)?)$"
)
# Baseline ARMv8.0-A AdvSIMD allows 8-bit `pmull v*.8h, v*.8b, v*.8b` / `pmull2 v*.8h, v*.16b, v*.16b`,
# but forbids 64-bit crypto `pmull .1q/.2d`, SHA3/EOR3, AES, SHA, CRC32, RCPC2, LSE atomics, DotProd,
# BF16, FP16, GP-only SME/SVE (`addsvl`, `rdsvl`, `cntp`, `sqinc*`, etc.), and FRINTTS (`frint32*`/`frint64*`):
FORBIDDEN_ARM_NEON_MNEMONIC = re.compile(
    r"^(?:"
    r"eor3|rax1|xar|bcax|aese|aesd|aesmc|aesimc|sha1[a-z0-9]*|sha256[a-z0-9]*|"
    r"sha512[a-z0-9]*|sm3[a-z0-9]*|sm4[a-z0-9]*|crc32[a-z0-9]*|"
    r"ldapr[bh]?|ldapur(?:s?[bh]|sw)?|stlur[bh]?|"
    r"sqrdmlah|sqrdmlsh|fjcvtzs|fcmla|fcadd|fmlal2?|fmlsl2?|"
    r"cfinv|rmif|setf8|setf16|axflag|xaflag|"
    r"sdot|udot|usdot|sudot|bfdot|bfmmla|bfmlal[bt]|bfcvtn?2?|smmla|ummla|usmmla|"
    r"(?:ld|st)(?:add|clr|eor|set|smax|smin|umax|umin)[a-z]*|swp[a-z]*|cas[a-z]*|"
    r"whilel[teos]|whilewr|whilerw|ptrue|pfalse|"
    r"cnt[bhwdp]|inc[bhwdp]|dec[bhwdp]|sqinc[bhwdp]|uqinc[bhwdp]|sqdec[bhwdp]|uqdec[bhwdp]|"
    r"rdvl|addvl|rdsvl|addsvl|rdspl|addspl|smstart|smstop|ctermeq|ctermne|"
    r"frint32[xz]|frint64[xz]|wfet|wfit|sb|ld64b|st64b|st64bv0?|cpyfp[a-z]*|cpyp[a-z]*|setgp[a-z]*"
    r")$"
)
ARM_FP16_MNEM_RE = re.compile(
    r"^(?:"
    r"f(?:mov|add|sub|mul|mla|mls|mulx|nmul|madd|msub|nmadd|nmsub|div|abs|neg|sqrt|abd|"
    r"max(?:nm)?(?:p|v)?|min(?:nm)?(?:p|v)?|addp|recp[esx]|rsqrt[es]|"
    r"cmp|cmpe|ccmp|ccmpe|csel|cmeq|cmge|cmgt|cmle|cmlt|acge|acgt|"
    r"rint[aimnpxz]|cvt[amnpsz][su])|"
    r"[su]cvtf"
    r")$"
)
ARM_FP16_OPERAND_RE = re.compile(r"(?:\.(?:4|8)?h\b|\bh(?:[0-9]|[12][0-9]|3[01])\b)")
FORBIDDEN_ARM_SVE_REG_RE = re.compile(
    r"\b(?:z(?:[0-9]|[12][0-9]|3[01])(?:\.[bhsdq])?|p(?:[0-9]|1[0-5])(?:/[mz])?|za(?:\d+)?|zt0|ffr)\b"
)
ARM_Q_STACK_SPILL_RE = re.compile(r"^(str|stp|stur|ldr|ldp|ldur)\s+q[0-9]+\b.*\[(?:sp|x29|fp)\b")
# Innermost-loop %zmm register spill detector (catches direct AND indexed %rsp/%rbp stores & reloads,
# while allowing intentional non-hot-loop aligned stack buffers like 8-wide SipHash extraction!)
ZMM_MOVE_MNEM_RE = re.compile(r"^vmov(?:dqa(?:32|64)|dqu(?:8|16|32|64)|ap[sd]|up[sd])\b")
RSP_STACK_OPERAND_RE = re.compile(r"\([^)]*%rsp[^)]*\)")
RBP_STACK_OPERAND_RE = re.compile(r"\([^)]*%rbp[^)]*\)")
X86_INSN_ADDR_RE = re.compile(r"^\s*([0-9a-fA-F]+):\t([0-9a-fA-F]{2}(?:\s+[0-9a-fA-F]{2})*)\s*\t(.*)$")
X86_SYM_HDR_RE = re.compile(r"^[0-9a-fA-F]+ <(.+)>:$")
X86_BRANCH_TARGET_RE = re.compile(r"^j[a-z0-9]+\s+([0-9a-fA-F]+)\s+<")


def scan_avx512_hot_loop_zmm_spills(
    func_insns: Sequence[Tuple[str, Sequence[Tuple[int, str, str, str, str]]]],
) -> List[Tuple[str, str]]:
    """Detect 64-byte %zmm vector register spills/reloads (%rsp/%rbp) inside innermost SIMD back-edge loops."""
    spills: List[Tuple[str, str]] = []
    for fn_name, insns in func_insns:
        if not insns:
            continue
        fn_lo = insns[0][0]
        fn_hi = insns[-1][0]
        addr_set = {ins[0] for ins in insns}
        loops: List[Tuple[int, int]] = []
        for addr, mnem, _code, raw_code, _orig in insns:
            if not mnem.startswith("j"):
                continue
            mb = X86_BRANCH_TARGET_RE.match(raw_code)
            if not mb:
                continue
            tgt = int(mb.group(1), 16)
            if fn_lo <= tgt <= addr <= fn_hi and tgt in addr_set:
                loops.append((tgt, addr))
        if not loops:
            continue
        max_hi_by_hdr: Dict[int, int] = {}
        for lo, hi in loops:
            if lo not in max_hi_by_hdr or hi > max_hi_by_hdr[lo]:
                max_hi_by_hdr[lo] = hi
        natural_loops = sorted(max_hi_by_hdr.items())
        innermost = [
            (lo, hi) for lo, hi in natural_loops
            if not any((lo < lo2 and hi2 <= hi) for lo2, hi2 in natural_loops)
        ]
        has_rbp_frame = any(
            bool(re.match(r"^(?:movq?|leaq?)\s+.*%rsp[^,]*,\s*%rbp$", ins[2]))
            for ins in insns[:24]
        )
        seen_addrs: Set[int] = set()
        for lo, hi in innermost:
            body = [ins for ins in insns if lo <= ins[0] <= hi]
            if any(ins[1] in ("call", "callq") for ins in body):
                continue
            zmm_compute_ops = sum(
                1 for ins in body if ("%zmm" in ins[2] and not ZMM_MOVE_MNEM_RE.match(ins[1]))
            )
            if zmm_compute_ops < 2:
                continue
            for addr, mnem, code, _raw_code, orig in body:
                if addr in seen_addrs:
                    continue
                is_stack_op = bool(RSP_STACK_OPERAND_RE.search(code)) or (
                    has_rbp_frame and bool(RBP_STACK_OPERAND_RE.search(code))
                )
                if "%zmm" in code and is_stack_op and ZMM_MOVE_MNEM_RE.match(mnem):
                    seen_addrs.add(addr)
                    spills.append((fn_name, orig))
    return spills


def scan_avx512_gfni_pencil_vpclmul(
    func_insns: Sequence[Tuple[str, Sequence[Tuple[int, str, str, str, str]]]],
    max_per_fn: int = 2,
) -> List[Tuple[str, str]]:
    """Enforce BUG-05 / OPT-01: <= max_per_fn (default 2) vpclmulqdq per 64B strip in AVX-512+GFNI pencil solvers,
    and ZERO vpclmulqdq inside any back-edge loop of execute_pencil_64_panels / solve_strip_64."""
    violations: List[Tuple[str, str]] = []
    for fn_name, insns in func_insns:
        if not insns:
            continue
        if not any(tag in fn_name for tag in ("execute_pencil_64_panels", "solve_strip_64")):
            continue
        vpcl_insns = [ins for ins in insns if ins[1].startswith("vpclmul")]
        if len(vpcl_insns) > max_per_fn:
            violations.append(
                (fn_name, f"found {len(vpcl_insns)} vpclmulqdq instructions (limit <= {max_per_fn}/strip)")
            )
            continue
        if not vpcl_insns:
            continue
        # Verify none of those vpclmulqdq instructions sit inside a per-chain back-edge loop!
        fn_lo = insns[0][0]
        fn_hi = insns[-1][0]
        addr_set = {ins[0] for ins in insns}
        for addr, mnem, _code, raw_code, _orig in insns:
            if not mnem.startswith("j"):
                continue
            mb = X86_BRANCH_TARGET_RE.match(raw_code)
            if not mb:
                continue
            tgt = int(mb.group(1), 16)
            if fn_lo <= tgt <= addr <= fn_hi and tgt in addr_set:
                loop_vpcl = [v for v in vpcl_insns if tgt <= v[0] <= addr]
                if loop_vpcl:
                    violations.append(
                        (
                            fn_name,
                            f"vpclmulqdq inside back-edge loop [0x{tgt:x}..0x{addr:x}]: '{loop_vpcl[0][4]}'",
                        )
                    )
                    break
    return violations


def parse_x86_objdump_funcs(obj_path: Path) -> List[Tuple[str, List[Tuple[int, str, str, str, str]]]]:
    res = subprocess.run(["objdump", "-d", "-C", str(obj_path)], check=True, capture_output=True, text=True)
    funcs: List[Tuple[str, List[Tuple[int, str, str, str, str]]]] = []
    cur_fn: Optional[str] = None
    cur_ins: List[Tuple[int, str, str, str, str]] = []
    for raw in res.stdout.splitlines():
        ms = X86_SYM_HDR_RE.match(raw)
        if ms:
            if cur_fn is not None:
                funcs.append((cur_fn, cur_ins))
            cur_fn = ms.group(1)
            cur_ins = []
            continue
        mi = X86_INSN_ADDR_RE.match(raw)
        if mi and cur_fn is not None:
            addr = int(mi.group(1), 16)
            raw_code = mi.group(3).strip()
            code = raw_code.split("#", 1)[0].strip()
            mnem = code.split()[0].lower() if code else ""
            cur_ins.append((addr, mnem, code, raw_code, raw.strip()))
    if cur_fn is not None:
        funcs.append((cur_fn, cur_ins))
    return funcs
AVX512_OPMASK_RE = re.compile(r"\{%k[0-7]\}")


def pick_tool(*names: str) -> str:
    for n in names:
        p = shutil.which(n)
        if p:
            return p
    return names[-1]


def parse_disassembly_text(text: str) -> Tuple[List[str], str, Dict[str, List[str]]]:
    """Parse both 3-column GNU objdump and 4-column ELF/Mach-O llvm-objdump -d output."""
    mnemonics: List[str] = []
    operands_lines: List[str] = []
    fn_mnemonics: Dict[str, List[str]] = {}
    cur_fn = "<top>"
    fn_hdr_re = re.compile(r"^(?:[0-9a-fA-F]+\s+)?<?([A-Za-z0-9_$.:@~<>(), *&\[\]-]+)>?:\s*$")
    addr_line_re = re.compile(r"^\s*[0-9a-fA-F]+:")
    # Raw machine-code encoding in a tabbed column is either an 8-hex-digit 32-bit word (ARM64)
    # or space-separated 2-hex-digit bytes (x86 GNU/LLVM) — NEVER a 4-letter mnemonic like `fadd`!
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
        # Structural column dispatch:
        # - In `llvm-objdump -d`, `parts[0]` is `'0: 4e421420'` (inline hex after ':') -> `parts[1]` is ALWAYS mnemonic (`idx = 1`).
        # - In GNU `objdump -d` (or tabbed hex), `parts[0]` ends with `':'` and `parts[1]` matches `raw_bytes_re` -> `idx = 2`.
        has_inline_bytes = not parts[0].endswith(":")
        idx = 1 if has_inline_bytes else (2 if (len(parts) >= 3 and raw_bytes_re.match(parts[1])) else 1)
        if idx >= len(parts):
            continue
        inst = " ".join(" ".join(parts[idx:]).split())
        inst_no_comment = re.split(r"\s+(?://|;)\s*", inst, maxsplit=1)[0].strip()
        if not inst_no_comment:
            continue
        first_tok = inst_no_comment.split()[0]
        first_low = first_tok.lower()
        # BUG-09 fix: detect `<unknown>`, `(bad)`, and directive pseudo-ops (`.inst`, `.word`, `.byte`, etc.)
        # BEFORE stripping `<...>` annotations or splitting on `.`!
        if first_low in ("<unknown>", "(bad)") or first_low.startswith("."):
            base_mnem = first_low
            inst_clean = inst_no_comment
        else:
            inst_clean = re.sub(r"<[^>]*>", "", inst_no_comment).strip()
            if not inst_clean:
                continue
            toks = inst_clean.split()
            raw_mnem = toks[0]
            base_mnem = raw_mnem.split(".")[0]
        mnemonics.append(base_mnem)
        operands_lines.append(inst_clean)
        fn_mnemonics.setdefault(cur_fn, []).append(base_mnem)
    return mnemonics, "\n".join(operands_lines), fn_mnemonics


def check_arm64_disassembly_rules(
    label: str,
    mnemonics: List[str],
    asm: str,
    *,
    check_q_spills: bool = True,
) -> List[str]:
    errors: List[str] = []
    if not mnemonics:
        return [f"{label}: disassembly produced 0 instructions"]
    for m in mnemonics:
        ml = m.lower()
        if ml in ("(bad)", "<unknown>", "udf") or ml.startswith(
            (".inst", ".word", ".byte", ".short", ".long", ".quad", ".2byte", ".4byte", ".8byte")
        ):
            errors.append(f"{label}: invalid/undefined ARM64 instruction '{m}'")
            break
        if FORBIDDEN_ARM_NEON_MNEMONIC.match(ml):
            errors.append(f"{label}: forbidden non-ARMv8.0-A instruction '{m}'")
            break
    for raw_line in asm.splitlines():
        line = raw_line.lower()
        toks = line.split(None, 1)
        if not toks:
            continue
        raw_m = toks[0]
        base_m = raw_m if raw_m.startswith(".") else raw_m.split(".")[0]
        ops = toks[1] if len(toks) > 1 else ""

        # Strict 8-bit baseline ARMv8.0-A pmull/pmull2 check (forbids 64-bit Crypto .1q/.2d in BOTH ELF & Mach-O!)
        if base_m in ("pmull", "pmull2"):
            if "." in raw_m:
                # Mach-O suffix syntax: `pmull.8h v0, v1, v2` allowed; `pmull.1q` / `pmull.2d` forbidden!
                if not raw_m.endswith(".8h"):
                    errors.append(f"{label}: forbidden 64-bit Crypto PMULL (Mach-O): '{raw_line}'")
                    break
            else:
                expected_src = ".8b" if base_m == "pmull" else ".16b"
                op_parts = [p.strip() for p in ops.split(",")]
                if (
                    len(op_parts) != 3
                    or not op_parts[0].endswith(".8h")
                    or not op_parts[1].endswith(expected_src)
                    or not op_parts[2].endswith(expected_src)
                ):
                    errors.append(f"{label}: forbidden 64-bit Crypto PMULL (.1q/.2d): '{raw_line}'")
                    break

        if ARM_FP16_MNEM_RE.match(base_m) and (
            ARM_FP16_OPERAND_RE.search(ops) or raw_m.endswith((".4h", ".8h"))
        ):
            errors.append(f"{label}: forbidden FP16 instruction: '{raw_line}'")
            break
        if FORBIDDEN_ARM_SVE_REG_RE.search(ops):
            errors.append(f"{label}: forbidden SVE/SME register leak: '{raw_line}'")
            break
        if check_q_spills and ARM_Q_STACK_SPILL_RE.match(line):
            errors.append(f"{label}: 128-bit NEON q-register stack spill detected: '{raw_line}'")
            break
    return errors


def audit_arm64_neon_obj(obj_path: Path, *, check_q_spills: bool = True) -> List[str]:
    errors: List[str] = []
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
    errors.extend(check_arm64_disassembly_rules(str(obj_path), mnemonics, asm, check_q_spills=check_q_spills))
    return errors


def audit_obj_hygiene(obj_path: Path, use_llvm: bool = False) -> List[str]:
    errors: List[str] = []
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
    if any(s in sec.stdout for s in (".gnu.lto_", ".llvm.lto")):
        errors.append(f"{obj_path}: forbidden LTO bitcode section (.gnu.lto_/.llvm.lto)")

    # On ELF objects, also verify zero executable .text COMDAT groups and zero weak/unique FUNC symbols!
    raw_magic = obj_path.read_bytes()[:4]
    if raw_magic == b"\x7fELF" and shutil.which("readelf"):
        grp = subprocess.run(["readelf", "-gW", str(obj_path)], check=True, capture_output=True, text=True)
        for line in grp.stdout.splitlines():
            if ".text" in line:
                errors.append(f"{obj_path}: forbidden executable .text COMDAT group: '{line.strip()}'")
                break
        syms = subprocess.run(["readelf", "-Ws", str(obj_path)], check=True, capture_output=True, text=True)
        for line in syms.stdout.splitlines():
            parts = line.split()
            if len(parts) >= 8 and parts[3] == "FUNC" and parts[4] in ("WEAK", "UNIQUE") and parts[6] != "UND":
                errors.append(f"{obj_path}: forbidden weak/unique FUNC symbol: '{line.strip()}'")
                break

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


def disassemble_obj(obj_path: Path, use_llvm: bool = False) -> Tuple[List[str], str, Dict[str, List[str]]]:
    objdump_bin = pick_tool("llvm-objdump-20", "llvm-objdump", "objdump") if use_llvm else "objdump"
    res = subprocess.run(
        [objdump_bin, "-d", str(obj_path)],
        check=True,
        capture_output=True,
        text=True,
    )
    return parse_disassembly_text(res.stdout)


def run_parser_selftest() -> None:
    """Built-in regression fixtures covering 3-col GNU objdump, 4-col ELF/Mach-O llvm-objdump, indexed ZMM spills & encoded AArch64 ELF."""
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

    good_macho = (
        "_neon_macho_ok:\n"
        "       0:\t0e210400\teor.16b\tv0, v0, v1\n"
        "       4:\t0ee1e000\tpmull.8h\tv0, v0, v1\n"
        "       8:\td65f03c0\tret\n"
    )
    m_mo, a_mo, _ = parse_disassembly_text(good_macho)
    assert not check_arm64_disassembly_rules("good_macho", m_mo, a_mo), "good_macho falsely rejected"

    bad_fixtures = [
        ("q_spill_fp", "0000000000000000 <f>:\n   0:\tadbf6fbc\tstp\tq28, q27, [x29, #-192]\n"),
        ("q_spill_sp", "0000000000000000 <f>:\n   0:\t3d8007e0\tstr\tq0, [sp, #16]\n"),
        ("macho_eor3", "_f:\n       0:\tce020820\teor3.16b\tv0, v1, v2, v3\n"),
        ("elf_crypto_pmull", "0000000000000000 <f>:\n   0:\t0ee1e000\tpmull\tv0.1q, v0.1d, v1.1d\n"),
        ("macho_crypto_pmull", "_f:\n   0:\t0ee1e000\tpmull.1q\tv0, v0, v1\n"),
        ("fp16_vec_tab", "0000000000000000 <f>:\n   0:\t0e411400\tfadd\tv0.8h, v0.8h, v1.8h\n"),
        ("fp16_vec_llvm20", "0000000000000000 <f>:\n       0: 4e421420     \tfadd\tv0.8h, v1.8h, v2.8h\n"),
        ("fp16_scalar_h", "0000000000000000 <f>:\n       0: 1e612800     \tfadd\th0, h1, h2\n"),
        ("fp16_scalar_fmov", "0000000000000000 <f>:\n       0: 1ee70000     \tfmov\th0, w0\n"),
        ("fp16_scvtf", "0000000000000000 <f>:\n       0: 0f00e400     \tscvtf\tv0.8h, v0.8h\n"),
        ("rcpc2_ldapur", "0000000000000000 <f>:\n   0:\td9400000\tldapur\tx0, [x0]\n"),
        ("sme_addsvl", "0000000000000000 <f>:\n   0:\t04215820\taddsvl\tx0, x1, #1\n"),
        ("sve_cntp", "0000000000000000 <f>:\n   0:\t04bf5820\tcntp\tx0, p0, p1.b\n"),
        ("frintts", "0000000000000000 <f>:\n   0:\t1e68c020\tfrint32x\td0, d1\n"),
        ("sve_zreg", "0000000000000000 <f>:\n   0:\t04a13000\teor\tz0.d, z0.d, z1.d\n"),
        ("sve_bare_z", "0000000000000000 <f>:\n   0:\t85804000\tldr\tz0, [x0]\n"),
        ("llvm_unknown_op", "0000000000000000 <f>:\n       0: 00000000     \t<unknown>\n"),
        ("gnu_dot_inst", "0000000000000000 <f>:\n   0:\t00000000\t.inst\t0x00000000 ; undefined\n"),
        ("gnu_dot_word", "0000000000000000 <f>:\n   0:\t00000000\t.word\t0x00000000\n"),
        ("arm_udf", "0000000000000000 <f>:\n   0:\t00000001\tudf\t#1\n"),
        ("lse_cas", "0000000000000000 <f>:\n   0:\t88a17c02\tcas\tw1, w2, [x0]\n"),
    ]
    for name, txt in bad_fixtures:
        mn, asmt, _ = parse_disassembly_text(txt)
        errs = check_arm64_disassembly_rules(name, mn, asmt)
        assert errs, f"selftest failed to catch forbidden ARM64 fixture '{name}' (parsed: {asmt!r})"
    # Also confirm baseline ARM64 TUs (check_q_spills=False) STILL catch Crypto pmull.1q, FP16, eor3, <unknown>, .word:
    for name, txt in (
        ("base_crypto_pmull", "0000000000000000 <f>:\n   0:\t0ee1e000\tpmull\tv0.1q, v0.1d, v1.1d\n"),
        ("base_fp16", "0000000000000000 <f>:\n   0:\t1ee70000\tfmov\th0, w0\n"),
        ("base_unknown", "0000000000000000 <f>:\n       0: 00000000     \t<unknown>\n"),
    ):
        mn, asmt, _ = parse_disassembly_text(txt)
        assert check_arm64_disassembly_rules(name, mn, asmt, check_q_spills=False), f"baseline ARM64 missed {name}"

    # BUG-05 / OPT-01 vpclmulqdq per-strip ceiling fixtures:
    bad_4_vpcl = [
        (
            "avx512_gfni_execute_pencil_64_panels",
            [
                (0x10, "vpclmulqdq", "vpclmulqdq $0x0,%zmm1,%zmm0,%zmm2", "vpclmulqdq", "10: c0"),
                (0x18, "vpclmulqdq", "vpclmulqdq $0x11,%zmm1,%zmm0,%zmm3", "vpclmulqdq", "18: c1"),
                (0x20, "vpclmulqdq", "vpclmulqdq $0x10,%zmm1,%zmm0,%zmm4", "vpclmulqdq", "20: c2"),
                (0x28, "vpclmulqdq", "vpclmulqdq $0x01,%zmm1,%zmm0,%zmm5", "vpclmulqdq", "28: c3"),
            ],
        )
    ]
    assert scan_avx512_gfni_pencil_vpclmul(bad_4_vpcl, max_per_fn=2), "missed 4-vpclmulqdq BUG-05 regression"
    bad_loop_vpcl = [
        (
            "avx512_gfni_solve_strip_64_u16",
            [
                (0x10, "vpclmulqdq", "vpclmulqdq $0x0,%zmm1,%zmm0,%zmm2", "vpclmulqdq", "10: c0"),
                (0x18, "vpclmulqdq", "vpclmulqdq $0x11,%zmm1,%zmm0,%zmm3", "vpclmulqdq", "18: c1"),
                (0x20, "jne", "jne 10", "jne 10 <avx512_gfni_solve_strip_64_u16+0x10>", "20: loop"),
            ],
        )
    ]
    assert scan_avx512_gfni_pencil_vpclmul(bad_loop_vpcl, max_per_fn=2), "missed loop-resident vpclmulqdq"
    good_2_vpcl = [
        (
            "avx512_gfni_execute_pencil_64_panels",
            [
                (0x10, "vpclmulqdq", "vpclmulqdq $0x0,%zmm1,%zmm0,%zmm2", "vpclmulqdq", "10: c0"),
                (0x18, "vpclmulqdq", "vpclmulqdq $0x11,%zmm1,%zmm0,%zmm3", "vpclmulqdq", "18: c1"),
                (0x20, "vgf2p8affineqb", "vgf2p8affineqb $0,%zmm4,%zmm5,%zmm6", "vgf2p8affineqb", "20: gfni_chain2"),
                (0x28, "jne", "jne 20", "jne 20 <avx512_gfni_execute_pencil_64_panels+0x20>", "28: chain_loop"),
            ],
        )
    ]
    assert not scan_avx512_gfni_pencil_vpclmul(good_2_vpcl, max_per_fn=2), "good 2-vpclmulqdq falsely flagged"

    # Innermost-loop %zmm spill scanner fixtures (direct, indexed %rsp/%rbp store & reload, outer-loop clean, multi-backedge):
    indexed_spill_fixture = [
        (
            "indexed_spill_kernel",
            [
                (0x00, "movq", "movq %rsp,%rbp", "movq %rsp,%rbp", "00: fp"),
                (0x10, "vpxord", "vpxord %zmm1,%zmm2,%zmm0", "vpxord %zmm1,%zmm2,%zmm0", "10: xor0"),
                (0x18, "vpxord", "vpxord %zmm3,%zmm4,%zmm5", "vpxord %zmm3,%zmm4,%zmm5", "18: xor1"),
                (0x20, "vmovdqa64", "vmovdqa64 %zmm5,0x40(%rsp,%rax,1)", "vmovdqa64 %zmm5,0x40(%rsp,%rax,1)", "20: idx_rsp"),
                (0x28, "vmovdqu64", "vmovdqu64 -0x40(%rbp,%rax,1),%zmm6", "vmovdqu64 -0x40(%rbp,%rax,1),%zmm6", "28: idx_rbp"),
                (0x30, "jne", "jne 10", "jne 10 <indexed_spill_kernel+0x10>", "30: backedge"),
            ],
        )
    ]
    assert len(scan_avx512_hot_loop_zmm_spills(indexed_spill_fixture)) == 2, "missed indexed %rsp/%rbp ZMM spills"
    clean_outer_fixture = [
        (
            "outer_reload_only",
            [
                (0x10, "vmovdqa64", "vmovdqa64 0x40(%rsp),%zmm0", "vmovdqa64 0x40(%rsp),%zmm0", "10: outer_load"),
                (0x20, "vpxord", "vpxord %zmm1,%zmm2,%zmm0", "vpxord %zmm1,%zmm2,%zmm0", "20: inner0"),
                (0x28, "vpxord", "vpxord %zmm3,%zmm4,%zmm5", "vpxord %zmm3,%zmm4,%zmm5", "28: inner1"),
                (0x30, "jne", "jne 20", "jne 20 <outer_reload_only+0x10>", "30: inner_backedge"),
                (0x38, "jne", "jne 10", "jne 10 <outer_reload_only>", "38: outer_backedge"),
            ],
        )
    ]
    assert not scan_avx512_hot_loop_zmm_spills(clean_outer_fixture), "outer-loop stack load falsely flagged"
    # Clang callee-save `mov %rbp, -0x38(%rsp)` is NOT a frame pointer -> `%rbp` used as pointer base is NOT a spill!
    non_fp_rbp_fixture = [
        (
            "clang_rbp_as_ptr",
            [
                (0x00, "movq", "movq %rbp,-0x38(%rsp)", "movq %rbp,-0x38(%rsp)", "00: save_rbp"),
                (0x10, "vpxord", "vpxord %zmm1,%zmm2,%zmm0", "vpxord %zmm1,%zmm2,%zmm0", "10: xor0"),
                (0x18, "vpxord", "vpxord %zmm3,%zmm4,%zmm5", "vpxord %zmm3,%zmm4,%zmm5", "18: xor1"),
                (0x20, "vmovdqa64", "vmovdqa64 %zmm0,0x0(%rbp,%r15,1)", "vmovdqa64 %zmm0,0x0(%rbp,%r15,1)", "20: b2_store"),
                (0x28, "jne", "jne 10", "jne 10 <clang_rbp_as_ptr+0x10>", "28: backedge"),
            ],
        )
    ]
    assert not scan_avx512_hot_loop_zmm_spills(non_fp_rbp_fixture), "callee-save rbp pointer store falsely flagged"
    # Baseline x86 `incw`/`decw` must NOT collide with ARM64 SVE `inc[bhwdp]`/`dec[bhwdp]`:
    assert not FORBIDDEN_BASELINE_MNEMONIC_X86.match("incw"), "x86 incw falsely matched baseline x86 ban"
    assert not FORBIDDEN_BASELINE_MNEMONIC_X86.match("decw"), "x86 decw falsely matched baseline x86 ban"

    # Pure-binary GF(2^8) GFNI ban fixture:
    assert FORBIDDEN_GF8_GFNI_MNEMONIC.match("vgf2p8mulb"), "missed vgf2p8mulb"
    assert FORBIDDEN_GF8_GFNI_MNEMONIC.match("vgf2p8affineinvqb"), "missed vgf2p8affineinvqb"
    assert not FORBIDDEN_GF8_GFNI_MNEMONIC.match("vgf2p8affineqb"), "falsely banned vgf2p8affineqb"

    # Verify frozen 53+20 symbol sets reject synchronized rename in wirehair.map:
    with tempfile.TemporaryDirectory() as td_map:
        bad_map = Path(td_map) / "wirehair.map"
        v2_lines = "\n".join(f"    {s};" for s in sorted(FROZEN_WIREHAIR_2_0_EXPORTS))
        v3_mod = (set(FROZEN_WIREHAIR_3_0_EXPORTS) - {"wirehair_v3_result_string"}) | {"wirehair_v3_renamed_fn"}
        v3_lines = "\n".join(f"    {s};" for s in sorted(v3_mod))
        bad_map.write_text(
            f"WIREHAIR_2.0 {{\n  global:\n{v2_lines}\n  local:\n    *;\n}};\n"
            f"WIREHAIR_3.0 {{\n  global:\n{v3_lines}\n}} WIREHAIR_2.0;\n",
            encoding="utf-8",
        )
        m_v2, m_v3 = parse_expected_map_symbols(bad_map)
        assert m_v2 == FROZEN_WIREHAIR_2_0_EXPORTS and m_v3 != FROZEN_WIREHAIR_3_0_EXPORTS, "frozen ABI selftest failed"

    # Encoded 64-bit EM_AARCH64 ET_REL ELF negative self-test (tests real llvm-objdump decoding of 4 post-ARMv8.0 ops):
    if shutil.which("llvm-objdump-20") or shutil.which("llvm-objdump"):
        with tempfile.TemporaryDirectory() as td_arm:
            # 0x04215820 (addsvl), 0x04BF5820 (rdvl/cntp), 0x1EE70000 (fmov h0, w0), 0x1E68C020 (frint32x)
            for idx_op, word in enumerate((0x04215820, 0x04BF5820, 0x1EE70000, 0x1E68C020)):
                text_bytes = struct.pack("<I", word)
                shstrtab = b"\x00.text\x00.shstrtab\x00.symtab\x00.strtab\x00"
                shstrtab_pad = shstrtab + (b"\x00" * ((8 - (len(shstrtab) % 8)) % 8))
                strtab = b"\x00bad_post_v80\x00"
                strtab_pad = strtab + (b"\x00" * ((8 - (len(strtab) % 8)) % 8))
                symtab = struct.pack("<IBBHQQ", 0, 0, 0, 0, 0, 0) + struct.pack("<IBBHQQ", 1, 0x12, 0, 1, 0, 4)
                off_text = 64
                off_shstr = off_text + 4
                off_str = off_shstr + len(shstrtab_pad)
                off_sym = off_str + len(strtab_pad)
                off_shdr = off_sym + len(symtab)
                e_ident = b"\x7fELF\x02\x01\x01\x00" + (b"\x00" * 8)
                ehdr = e_ident + struct.pack("<HHIQQQIHHHHHH", 1, 183, 1, 0, 0, off_shdr, 0, 64, 0, 0, 64, 5, 2)

                def shdr(name: int, stype: int, flags: int, addr: int, offset: int, size: int,
                         link: int, info: int, align: int, entsize: int) -> bytes:
                    return struct.pack("<IIQQQQIIQQ", name, stype, flags, addr, offset, size, link, info, align, entsize)

                shdrs = (
                    shdr(0, 0, 0, 0, 0, 0, 0, 0, 0, 0)
                    + shdr(1, 1, 6, 0, off_text, 4, 0, 0, 4, 0)
                    + shdr(7, 3, 0, 0, off_shstr, len(shstrtab), 0, 0, 1, 0)
                    + shdr(25, 3, 0, 0, off_str, len(strtab), 0, 0, 1, 0)
                    + shdr(17, 2, 0, 0, off_sym, len(symtab), 3, 1, 8, 24)
                )
                elf_p = Path(td_arm) / f"post_v80_neg_{idx_op}.o"
                elf_p.write_bytes(ehdr + text_bytes + shstrtab_pad + strtab_pad + symtab + shdrs)
                errs_elf = audit_arm64_neon_obj(elf_p)
                assert errs_elf, f"Encoded AArch64 ELF negative fixture #{idx_op} (0x{word:08x}) was NOT caught!"


def audit_compile_commands(build_dir: Path) -> Tuple[List[Path], List[str]]:
    errors: List[str] = []
    expected_objs: List[Path] = []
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
                or (
                    t.startswith("-march=")
                    and any(ext in t.lower() for ext in ("+sve", "+sha3", "+crypto", "+fp16", "+dotprod", "+lse", "+bf16", "+i8mm"))
                )
            ]
            if bad_isa_flags:
                errors.append(f"{f}: forbidden SIMD compiler flags on baseline TU: {bad_isa_flags}")
        cmd = " ".join(tokens)
        if "msse2avx" in cmd:
            errors.append(f"{f}: forbidden -Wa,-msse2avx flag found")
    return expected_objs, errors


def audit_pure_binary_gfni(obj_path: Path, fn_mnemonics: Dict[str, List[str]]) -> List[str]:
    """Pure-binary Wirehair V3 forbids GF(2^8) mul/inv GFNI instructions (only vgf2p8affineqb 8x8 bit-panels allowed)."""
    errors: List[str] = []
    for fn, mnems in fn_mnemonics.items():
        bad = next((m for m in mnems if FORBIDDEN_GF8_GFNI_MNEMONIC.match(m)), None)
        if bad:
            errors.append(f"{obj_path}:{fn}: forbidden GF(2^8) GFNI instruction '{bad}' in pure-binary codec/v3/")
    return errors


def audit_objects(
    build_dir: Path,
    expected_objs: List[Path],
    *,
    max_pencil_vpclmul: int = 2,
) -> Tuple[int, List[str]]:
    errors: List[str] = []
    v3_root = build_dir / "codec" / "v3"
    search_root = v3_root if v3_root.exists() else build_dir
    discovered = {p.resolve() for p in search_root.rglob("*wh3_*.cpp.o")}

    for exp in expected_objs:
        if not exp.exists():
            errors.append(f"Missing compiled object {exp} listed in compile_commands.json (partial build?)")
        else:
            discovered.add(exp.resolve())

    v3_objs = sorted(discovered)
    if not v3_objs:
        return 0, [f"No wh3_*.cpp.o object files found under {build_dir}"]

    objdump_hdr_bin = pick_tool("llvm-objdump-20", "llvm-objdump", "objdump")
    for obj in v3_objs:
        name = obj.name
        if "neon" in name:
            errors.extend(audit_arm64_neon_obj(obj, check_q_spills=True))
            continue

        obj_hdr = subprocess.run([objdump_hdr_bin, "-h", str(obj)], check=True, capture_output=True, text=True)
        is_arm64_obj = any(k in obj_hdr.stdout.lower() for k in ("aarch64", "arm64"))
        if is_arm64_obj:
            # BUG-09 fix: run FULL ARMv8.0-A forbidden mnemonic + Crypto pmull.1q + FP16 + SVE + <unknown>
            # verification on EVERY ARM64 V3 object (including wirehair_v3_core baseline TUs!).
            errors.extend(audit_arm64_neon_obj(obj, check_q_spills=False))
            continue

        errors.extend(audit_obj_hygiene(obj))
        mnemonics, asm, fn_mnemonics = disassemble_obj(obj)
        if not mnemonics:
            errors.append(f"{obj}: disassembly produced 0 instructions")
            continue
        bad_undef = next((m for m in mnemonics if m.lower() in ("(bad)", "<unknown>")), None)
        if bad_undef:
            errors.append(f"{obj}: invalid/undefined x86 instruction '{bad_undef}'")

        if "avx512_gfni" in name:
            bad = next((m for m in mnemonics if FORBIDDEN_POST_ICELAKE_AVX512.match(m)), None)
            if bad:
                errors.append(f"{obj}: post-IceLake/Zen4 instruction '{bad}' in AVX512_GFNI TU")
            parsed_funcs = parse_x86_objdump_funcs(obj)
            for fn_sp, ln_sp in scan_avx512_hot_loop_zmm_spills(parsed_funcs)[:3]:
                errors.append(f"{obj}: hot-loop ZMM stack spill in '{fn_sp}': '{ln_sp}'")
            if max_pencil_vpclmul >= 0:
                for fn_vp, msg_vp in scan_avx512_gfni_pencil_vpclmul(parsed_funcs, max_per_fn=max_pencil_vpclmul):
                    errors.append(f"{obj}: BUG-05 vpclmulqdq budget exceeded in '{fn_vp}': {msg_vp}")
            errors.extend(audit_pure_binary_gfni(obj, fn_mnemonics))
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
                errors.append(f"{obj}: GFNI/post-Skylake leak '{bad}' in Skylake-X-compatible AVX512 TU")
            for line in asm.splitlines():
                if FORBIDDEN_VPCLMUL256_512_RE.match(line):
                    errors.append(f"{obj}: 256/512-bit VPCLMULQDQ leak in Skylake-X AVX512 TU: '{line}'")
                    break
            for fn_sp, ln_sp in scan_avx512_hot_loop_zmm_spills(parse_x86_objdump_funcs(obj))[:3]:
                errors.append(f"{obj}: hot-loop ZMM stack spill in '{fn_sp}': '{ln_sp}'")
        elif "avx2_gfni" in name:
            if "%zmm" in asm or AVX512_OPMASK_RE.search(asm):
                errors.append(f"{obj}: AVX-512 (%zmm/{{%k}}) leak in AVX2_GFNI TU")
            for line in asm.splitlines():
                if FORBIDDEN_VPCLMUL256_512_RE.match(line):
                    errors.append(f"{obj}: 256/512-bit VPCLMULQDQ leak in AVX2_GFNI TU: '{line}'")
                    break
            errors.extend(audit_pure_binary_gfni(obj, fn_mnemonics))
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
            bad = next((m for m in mnemonics if FORBIDDEN_BASELINE_MNEMONIC_X86.match(m)), None)
            if bad or "%ymm" in asm or "%zmm" in asm or AVX512_OPMASK_RE.search(asm):
                errors.append(f"{obj}: SIMD leak '{bad or '%ymm/%zmm'}' in baseline x86 TU")
    return len(v3_objs), errors


def parse_expected_map_symbols(map_path: Path) -> Tuple[Set[str], Set[str]]:
    text = map_path.read_text(encoding="utf-8")
    v2_block = re.search(r"WIREHAIR_2\.0\s*\{([^}]*)\}", text, re.S)
    v3_block = re.search(r"WIREHAIR_3\.0\s*\{([^}]*)\}", text, re.S)
    if not v2_block or not v3_block:
        raise RuntimeError(f"Failed to parse version blocks in {map_path}")

    def extract_syms(blk: str) -> Set[str]:
        out: Set[str] = set()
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


def parse_header_v3_exports(header_path: Path) -> Set[str]:
    text = header_path.read_text(encoding="utf-8")
    text = re.sub(r"/\*.*?\*/", "", text, flags=re.S)
    text = re.sub(r"//[^\n]*", "", text)
    syms = re.findall(r"\bWIREHAIR_V3_EXPORT\b[^;{}]*?\b(wirehair_v3_[A-Za-z0-9_]+)\s*\(", text, flags=re.S)
    return set(syms)


def audit_shared_lib(so_path: Path, expected_v3_count: Optional[int] = 20) -> Tuple[int, int, List[str]]:
    errors: List[str] = []
    if not so_path.exists():
        return 0, 0, [f"Shared library {so_path} does not exist"]
    map_path = REPO_ROOT / "abi" / "wirehair.map"
    hdr_path = REPO_ROOT / "include" / "wirehair" / "wirehair_v3.h"
    exp_v2, exp_v3 = parse_expected_map_symbols(map_path)
    if exp_v2 != FROZEN_WIREHAIR_2_0_EXPORTS:
        errors.append(
            f"{map_path}: WIREHAIR_2.0 manifest drift vs frozen 53-symbol ABI! "
            f"missing={sorted(FROZEN_WIREHAIR_2_0_EXPORTS - exp_v2)}, "
            f"extra={sorted(exp_v2 - FROZEN_WIREHAIR_2_0_EXPORTS)}"
        )
    if exp_v3 != FROZEN_WIREHAIR_3_0_EXPORTS:
        errors.append(
            f"{map_path}: WIREHAIR_3.0 manifest drift vs frozen 20-symbol ABI! "
            f"missing={sorted(FROZEN_WIREHAIR_3_0_EXPORTS - exp_v3)}, "
            f"extra={sorted(exp_v3 - FROZEN_WIREHAIR_3_0_EXPORTS)}"
        )
    if expected_v3_count is not None and len(exp_v3) != expected_v3_count:
        errors.append(f"{map_path}: expected {expected_v3_count} WIREHAIR_3.0 symbols, got {len(exp_v3)}")
    if hdr_path.exists():
        hdr_v3 = parse_header_v3_exports(hdr_path)
        if hdr_v3 != FROZEN_WIREHAIR_3_0_EXPORTS:
            errors.append(
                f"{hdr_path}: WIREHAIR_3.0 header drift vs frozen 20-symbol ABI: "
                f"missing={sorted(FROZEN_WIREHAIR_3_0_EXPORTS - hdr_v3)}, "
                f"extra={sorted(hdr_v3 - FROZEN_WIREHAIR_3_0_EXPORTS)}"
            )

    res = subprocess.run(
        ["nm", "-D", "--defined-only", "--extern-only", "--format=posix", str(so_path)],
        check=True,
        capture_output=True,
        text=True,
    )
    got_v2: Set[str] = set()
    got_v3: Set[str] = set()
    other: List[str] = []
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
    if got_v2 != FROZEN_WIREHAIR_2_0_EXPORTS:
        errors.append(
            f"{so_path}: WIREHAIR_2.0 symbol set mismatch: missing={sorted(FROZEN_WIREHAIR_2_0_EXPORTS - got_v2)}, extra={sorted(got_v2 - FROZEN_WIREHAIR_2_0_EXPORTS)}"
        )
    if got_v3 != FROZEN_WIREHAIR_3_0_EXPORTS:
        errors.append(
            f"{so_path}: WIREHAIR_3.0 symbol set mismatch: missing={sorted(FROZEN_WIREHAIR_3_0_EXPORTS - got_v3)}, extra={sorted(got_v3 - FROZEN_WIREHAIR_3_0_EXPORTS)}"
        )
    if other:
        errors.append(f"{so_path}: unexpected unversioned/foreign exports: {other}")
    return len(FROZEN_WIREHAIR_2_0_EXPORTS), len(FROZEN_WIREHAIR_3_0_EXPORTS), errors


def main() -> int:
    run_parser_selftest()

    ap = argparse.ArgumentParser()
    ap.add_argument("--build-dir", default=None, type=Path)
    ap.add_argument("--shared-lib", default=None, type=Path)
    ap.add_argument("--require-shared", action="store_true")
    ap.add_argument("--expected-v3-exports", default=20, type=int)
    ap.add_argument("--max-pencil-vpclmul", default=2, type=int)
    ap.add_argument("--arm64-obj", action="append", default=[], type=Path)
    ap.add_argument("--arm64-baseline-obj", action="append", default=[], type=Path)
    ap.add_argument("--selftest-only", action="store_true")
    args = ap.parse_args()

    if args.selftest_only:
        print("PASS: audit_isa.py parser, indexed-ZMM, BUG-05 vpclmulqdq, pure-binary GFNI, frozen 53+20 ABI & ARM64 ELF/Mach-O rule self-tests passed.")
        return 0

    if args.build_dir is None and not args.arm64_obj and not args.arm64_baseline_obj and args.shared_lib is None:
        ap.error("must specify --build-dir, --shared-lib, --arm64-obj, and/or --arm64-baseline-obj")

    errs: List[str] = []
    n_objs = 0
    verified_shared = False
    n_v2 = 0
    n_v3 = 0

    if args.build_dir is not None:
        exp_objs, cc_errs = audit_compile_commands(args.build_dir)
        errs.extend(cc_errs)
        n_b, obj_errs = audit_objects(args.build_dir, exp_objs, max_pencil_vpclmul=args.max_pencil_vpclmul)
        n_objs += n_b
        errs.extend(obj_errs)

        so = args.shared_lib
        if so is not None:
            if not so.exists():
                errs.append(f"Explicit --shared-lib {so} does not exist")
            else:
                n_v2, n_v3, s_errs = audit_shared_lib(so, args.expected_v3_exports)
                errs.extend(s_errs)
                verified_shared = True
        else:
            cands = [p for p in sorted(args.build_dir.glob("libwirehair.so*")) if p.is_file() or p.is_symlink()]
            if cands:
                n_v2, n_v3, s_errs = audit_shared_lib(cands[0], args.expected_v3_exports)
                errs.extend(s_errs)
                verified_shared = True
            elif args.require_shared:
                errs.append(f"--require-shared specified, but no libwirehair.so* found in {args.build_dir}")
    elif args.shared_lib is not None:
        if not args.shared_lib.exists():
            errs.append(f"Explicit --shared-lib {args.shared_lib} does not exist")
        else:
            n_v2, n_v3, s_errs = audit_shared_lib(args.shared_lib, args.expected_v3_exports)
            errs.extend(s_errs)
            verified_shared = True

    for arm_obj in args.arm64_obj:
        n_objs += 1
        errs.extend(audit_arm64_neon_obj(arm_obj, check_q_spills=True))

    for arm_base_obj in args.arm64_baseline_obj:
        n_objs += 1
        errs.extend(audit_arm64_neon_obj(arm_base_obj, check_q_spills=False))

    if args.require_shared and not verified_shared:
        errs.append("--require-shared specified, but no shared library was audited")

    if errs:
        for e in errs:
            print(f"ERROR: {e}", file=sys.stderr)
        return 1

    if verified_shared:
        abi_msg = f", {n_v2} WIREHAIR_2.0 + {n_v3} WIREHAIR_3.0 exports verified."
    elif args.build_dir is not None:
        abi_msg = ", shared-lib export check skipped (static-only build)."
    else:
        abi_msg = " (ARM64 NEON clean)."

    print(
        f"PASS: audited {n_objs} codec/v3 object(s) — 0 baseline SIMD leaks, 0 ZMM/Q spills, "
        f"0 GF(2^8) GFNI ops, 0 .init_array/__cxa_guard/COMDAT/weak-FUNC, strict C++20 -fno-exceptions -fno-rtti -fno-lto"
        + abi_msg
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
