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
FROZEN_WIREHAIR_3_0_EXPORTS: FrozenSet[str] = frozenset({
    "wirehair_v3_active_isa_name",
    "wirehair_v3_decoder_abort_slot",
    "wirehair_v3_decoder_commit_slot",
    "wirehair_v3_decoder_init",
    "wirehair_v3_decoder_message_view",
    "wirehair_v3_decoder_push_packet",
    "wirehair_v3_decoder_recover",
    "wirehair_v3_decoder_recover_block",
    "wirehair_v3_decoder_requirements",
    "wirehair_v3_decoder_reserve_slot",
    "wirehair_v3_decoder_try_decode",
    "wirehair_v3_descriptor_init",
    "wirehair_v3_descriptor_serialize",
    "wirehair_v3_descriptor_validate",
    "wirehair_v3_encoder_emit_packet",
    "wirehair_v3_encoder_emit_range",
    "wirehair_v3_encoder_emit_repair",
    "wirehair_v3_encoder_emit_repairs",
    "wirehair_v3_encoder_init",
    "wirehair_v3_encoder_init_with_plan",
    "wirehair_v3_encoder_requirements",
    "wirehair_v3_encoder_requirements_with_plan",
    "wirehair_v3_external_output_bytes",
    "wirehair_v3_plan_init",
    "wirehair_v3_plan_requirements",
    "wirehair_v3_result_string",
})

if len(FROZEN_WIREHAIR_3_0_EXPORTS) != 26:
    raise RuntimeError("Corrupted frozen ABI manifest constants")

# Standalone AVX-512 opmask instructions (forbidden in AVX2_GFNI, AVX2, SSSE3, and baseline x86 — P2A-P1-27):
FORBIDDEN_AVX512_OPMASK_MNEM = re.compile(
    r"^(?:kmov[bwdq]|kandn?[bwdq]|kor[bwdq]|kxor[bwdq]|kxnor[bwdq]|knot[bwdq]|"
    r"kshift[lr][bwdq]|kadd[bwdq]|ktest[bwdq]|kortest[bwdq]|kunpck(?:bw|wd|dq))$"
)

# AVX-512VL / EVEX-exclusive mnemonics that can run unmasked on %xmm/%ymm without %zmm or {%k} (P2A-P1-27):
FORBIDDEN_AVX512VL_MNEM = re.compile(
    r"^(?:vpternlog[dq]|vpxor[dq]|vpandn?[dq]|vpor[dq]|"
    r"vmovdqa(?:32|64)|vmovdqu(?:8|16|32|64)|"
    r"vprolv?[dq]|vprorv?[dq]|valign[dq]|vdbpsadbw|"
    r"vpermb|vperm[ti]2[bwdq]|vperm[ti]2p[sd]|vpmultishiftqb|vpshufbitqmb|"
    r"vpcompress[bwdq]|vpexpand[bwdq]|vpconflict[dq]|vplzcnt[dq]|vpopcnt[bwdq]|"
    r"vpshldv?[wdq]|vpshrdv?[wdq]|"
    r"vpmov(?:s|us)?[qd][bw]|vpmov[bwdq]2m|vpmovm2[bwdq]|vpcmpu?[bwdq]|"
    r"vpbroadcastm(?:b2q|w2d)|vscatter[dq][a-z0-9]*)$"
)

# Baseline x86-64 (strict SSE2-only) forbids SSE3/SSSE3/SSE4/AVX/AVX2/AVX-512/GFNI/BMI/POPCNT/MOVBE/ADX/opmasks (P2A-P1-27):
FORBIDDEN_BASELINE_MNEMONIC_X86 = re.compile(
    r"^(v[a-z0-9]+|gf2p8[a-z0-9]*|pclmul[a-z0-9]*|aes[a-z0-9]*|sha(1|256)[a-z0-9]*|"
    r"pshufb|palignr|pabs[bwd]|pmaddubsw|phadd[wd]|phaddsw|phsub[wd]|phsubsw|psign[bwd]|pmulhrsw|"
    r"lddqu|movddup|movshdup|movsldup|addsubp[sd]|haddp[sd]|hsubp[sd]|"
    r"pinsr[bdq]|pextr[bdq]|pblend[a-z0-9]*|blendv?p[sd]|ptest|pmuldq|pmulld|"
    r"pmin(?:s[bd]|u[wd])|pmax(?:s[bd]|u[wd])|movntdqa|pcmp[ie]str[im]|"
    r"insertps|extractps|dpps|dppd|mpsadbw|phminposuw|round[ps][sd]|pcmpeqq|pcmpgtq|"
    r"pmovsxb[wdq]|pmovsxw[dq]|pmovsxdq|pmovzxb[wdq]|pmovzxw[dq]|pmovzxdq|packusdw|"
    r"popcnt[wlq]?|tzcnt[wlq]?|lzcnt[wlq]?|crc32[bwlq]?|movbe[wlq]?|"
    r"adcx[lq]?|adox[lq]?|mulx[lq]?|rorx[lq]?|sarx[lq]?|shlx[lq]?|shrx[lq]?|"
    r"bextr[lq]?|blsi[lq]?|blsmsk[lq]?|blsr[lq]?|andn[lq]?|pdep[lq]?|pext[lq]?|"
    r"kmov[bwdq]|kandn?[bwdq]|kor[bwdq]|kxor[bwdq]|kxnor[bwdq]|knot[bwdq]|"
    r"kshift[lr][bwdq]|kadd[bwdq]|ktest[bwdq]|kortest[bwdq]|kunpck(?:bw|wd|dq))$"
)
FORBIDDEN_GFNI_MNEMONIC = re.compile(r"^v?gf2p8[a-z0-9]*$")
# Scalar/integer extensions not checked by SSSE3 (`SSSE3|SSE4.1|PCLMUL`) or AVX2 (`AVX2|PCLMUL[|GFNI]`) dispatch
# (note: `rep bsf` = `F3 0F BC`, printed as `tzcnt` by objdump, is architectural NOP-prefixed `BSF` on pre-BMI1 CPUs
# and GCC `-mtune=generic -mno-bmi` emits it only on proven non-zero operands where `BSF == TZCNT`; `lzcnt` is NOT safe!):
FORBIDDEN_UNCHECKED_X86_SCALAR_EXT = re.compile(
    r"^(?:popcnt[wlq]?|lzcnt[wlq]?|crc32[bwlq]?|movbe[wlq]?|"
    r"adcx[lq]?|adox[lq]?|mulx[lq]?|rorx[lq]?|sarx[lq]?|shlx[lq]?|shrx[lq]?|"
    r"bextr[lq]?|blsi[lq]?|blsmsk[lq]?|blsr[lq]?|andn[lq]?|pdep[lq]?|pext[lq]?|"
    r"aes[a-z0-9]*|sha(?:1|256)[a-z0-9]*)$"
)
# SSE4.2 SIMD mnemonics not checked by SSSE3 (`SSSE3|SSE4.1|PCLMUL`) dispatch:
FORBIDDEN_SSE42_SIMD_MNEMONIC = re.compile(r"^(?:pcmpgtq|pcmp[ie]str[im])$")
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
# Baseline ARMv8.0-A AdvSIMD forbids 64-bit crypto pmull .1q/.2d, SHA3/EOR3, AES, SHA, CRC32, RCPC2, LSE,
# DotProd, BF16, FP16, SVE/SME (incl. scalar-reg `addpl`/`addvl`/`rdvl`/`cnt*`), and FRINTTS:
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
    r"rdvl|addvl|addpl|rdsvl|addsvl|rdspl|addspl|smstart|smstop|ctermeq|ctermne|"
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
# P2A-P1-28 + P2-05 + P1-R6-01 + P2-R6-02: exact 128-bit Q-register spill detection
# (full 128-bit q-reg load/store and full-width 16B st1..4/ld1..4 vector transfers; excludes 64-bit
# .8b/.4h/.2s/.1d transfers, single-lane [idx] transfers, and scalar ld1r replicate loads).
ARM_Q_SP_SPILL_RE = re.compile(
    r"^(?:(?:str|stp|stnp|stur|ldr|ldp|ldnp|ldur)\s+q[0-9]+\b|"
    r"(?:st|ld)[1-4]\.(?:16b|8h|4s|2d|1q)\s+\{\s*v[0-9]+[^}]*\}(?!\s*\[)|"
    r"(?:st|ld)[1-4]\s+\{\s*v[0-9]+\.(?:16b|8h|4s|2d|1q)\b[^}]*\}(?!\s*\[)).*\[sp\b"
)
ARM_Q_FP_SPILL_RE = re.compile(
    r"^(?:(?:str|stp|stnp|stur|ldr|ldp|ldnp|ldur)\s+q[0-9]+\b|"
    r"(?:st|ld)[1-4]\.(?:16b|8h|4s|2d|1q)\s+\{\s*v[0-9]+[^}]*\}(?!\s*\[)|"
    r"(?:st|ld)[1-4]\s+\{\s*v[0-9]+\.(?:16b|8h|4s|2d|1q)\b[^}]*\}(?!\s*\[)).*\[(?:x29|fp)\b"
)
ARM_Q_BASE_REG_RE = re.compile(
    r"^(?:(?:str|stp|stnp|stur|ldr|ldp|ldnp|ldur)\s+q[0-9]+\b|"
    r"(?:st|ld)[1-4]\.(?:16b|8h|4s|2d|1q)\s+\{\s*v[0-9]+[^}]*\}(?!\s*\[)|"
    r"(?:st|ld)[1-4]\s+\{\s*v[0-9]+\.(?:16b|8h|4s|2d|1q)\b[^}]*\}(?!\s*\[)).*\[\s*([a-z0-9]+)\b"
)
ARM_FP_FROM_SP_RE = re.compile(r"^(?:mov|adds?|subs?)\s+(?:x29|fp)\s*,\s*sp\b")
ARM_FP_PROLOGUE_SAVE_RE = re.compile(r"^(?:stp|str|stur)\s+.*\b(?:x29|fp)\b.*\[sp\b")
ARM_FP_EPILOGUE_RESTORE_RE = re.compile(
    r"^ldp\s+(?:(?:x29|fp)\s*,\s*(?:x30|lr)|(?:x30|lr)\s*,\s*(?:x29|fp))\s*,\s*\[sp\b"
)
ARM_FP_SELF_ADJ_RE = re.compile(
    r"^(?:"
    r"(?:adds?|subs?)\s+(?:x29|fp)\s*,\s*(?:x29|fp)\s*,\s*(?:#|xzr\b)|"
    r"adds?\s+(?:x29|fp)\s*,\s*xzr\s*,\s*(?:x29|fp)\b|"
    r"mov\s+(?:x29|fp)\s*,\s*(?:x29|fp)\b|"
    r"(?:orr|eor)\s+(?:x29|fp)\s*,\s*(?:xzr\s*,\s*(?:x29|fp)|(?:x29|fp)\s*,\s*xzr)\b|"
    r"(?:csel|csinc)\s+(?:x29|fp)\s*,\s*(?:(?:x29|fp)\s*,|[^,]+\s*,\s*(?:x29|fp)\b)|"
    r"(?:csinv|csneg|cinc|cinv|cneg)\s+(?:x29|fp)\s*,\s*(?:x29|fp)\b"
    r")"
)
ARM_FP_NON_SP_WRITE_RE = re.compile(
    r"^(?:"
    r"(?:mov|movz|movk|movn|fmov|add|adds|sub|subs|adr|adrp|"
    r"ldr[bhsw]*|ldur[bhsw]*|ldp|ldnp|ldpsw|madd|msub|orr|eor|and|"
    r"ubfiz|sbfiz|ubfx|sbfx|lsl|lsr|asr|"
    r"csel|csinc|csinv|csneg|cset|csetm|cinc|cinv|cneg)\s+"
    r"(?:[xw]29|fp)\s*,\s*(?!\s)(?!sp\b)|"
    r"(?:ldp|ldnp|ldpsw)\s+[xw][0-9a-z]+\s*,\s*(?:w29\s*,\s*\[|(?:x29|fp)\s*,\s*\[(?!sp\b))"
    r")"
)
ARM_GP_REG_RE = re.compile(r"^(?:([xw])([0-9]|[12][0-9]|30)|(fp)|(lr)|(sp)|(xzr)|(wzr))$")
ARM_GP_WRITE_MNEMS = frozenset({
    "mov", "movz", "movk", "movn", "mvn", "fmov", "umov", "smov", "mrs",
    "add", "adds", "sub", "subs", "adc", "adcs", "sbc", "sbcs", "neg", "negs", "ngc", "ngcs",
    "adr", "adrp",
    "ldr", "ldrb", "ldrh", "ldrsb", "ldrsh", "ldrsw",
    "ldur", "ldurb", "ldurh", "ldursb", "ldursh", "ldursw",
    "ldar", "ldarb", "ldarh", "ldxr", "ldxrb", "ldxrh", "ldaxr", "ldaxrb", "ldaxrh",
    "ldtr", "ldtrb", "ldtrh", "ldtrsb", "ldtrsh", "ldtrsw",
    "mul", "mneg", "madd", "msub", "udiv", "sdiv",
    "smull", "umull", "smaddl", "umaddl", "smsubl", "umsubl", "smulh", "umulh",
    "orr", "orn", "eor", "eon", "and", "ands", "bic", "bics",
    "ubfiz", "sbfiz", "ubfx", "sbfx", "bfi", "bfxil", "bfm", "sbfm", "ubfm", "extr",
    "sxtb", "sxth", "sxtw", "uxtb", "uxth",
    "lsl", "lsr", "asr", "ror", "rbit", "rev", "rev16", "rev32", "clz", "cls",
    "csel", "csinc", "csinv", "csneg", "cset", "csetm", "cinc", "cinv", "cneg",
})
ARM_PAIR_LOAD_MNEMS = frozenset({"ldp", "ldnp", "ldpsw", "ldxp", "ldaxp"})


def _canon_arm64_gp(tok: str) -> Tuple[Optional[str], int]:
    """Return (canonical_x_name_or_sp_or_zr, bit_width) for an ARM64 GP register token."""
    t = tok.strip().lower()
    m = ARM_GP_REG_RE.match(t)
    if not m:
        return None, 0
    if m.group(1):
        return f"x{m.group(2)}", (64 if m.group(1) == "x" else 32)
    if m.group(3):
        return "x29", 64
    if m.group(4):
        return "x30", 64
    if m.group(5):
        return "sp", 64
    if m.group(6):
        return "xzr", 64
    return "wzr", 32


def _step_arm64_sp_provenance(
    lln: str, sp_derived: Set[str], *, reset_on_epilogue: bool = True
) -> str:
    """Update tracked SP-derived 64-bit GP registers for one lowercased ARM64 instruction.
    Returns one of: 'reset', 'fp_sp', 'fp_non_sp', 'fp_preserve', 'other'."""
    toks = lln.split(None, 1)
    if not toks:
        return "other"
    raw_m = toks[0]
    if raw_m == ".fn_boundary":
        sp_derived.clear()
        sp_derived.add("sp")
        return "reset"
    base_m = raw_m if raw_m.startswith(".") else raw_m.split(".")[0]
    ops = toks[1] if len(toks) > 1 else ""

    if ARM_FP_PROLOGUE_SAVE_RE.match(lln):
        # Frame save stores x29/fp to [sp] without clobbering other live SP-derived GP aliases (P1-R6-01).
        sp_derived.discard("x29")
        sp_derived.add("sp")
        return "reset"
    if ARM_FP_EPILOGUE_RESTORE_RE.match(lln) or base_m in ("ret", "retaa", "retab"):
        if reset_on_epilogue:
            sp_derived.clear()
            sp_derived.add("sp")
        else:
            # P1-R6d-01: In the linear region pre-scan, an early epilogue/ret may be skipped
            # by a rotated-loop entry branch; keep live non-x29 SP aliases intact until .fn_boundary.
            sp_derived.discard("x29")
            sp_derived.add("sp")
        return "epilogue"

    parts = [p.strip() for p in ops.split(",")] if ops else []

    if base_m in ARM_PAIR_LOAD_MNEMS and len(parts) >= 3:
        # P2-R6-01 & P2-R6b-01: Frame-restoring epilogues (`ldp x29, x30, [sp...]`) were already
        # handled above; any other pair load overwrites BOTH destination registers with non-SP data.
        fp_event = "other"
        for reg_tok in (parts[0], parts[1]):
            rname, _rbits = _canon_arm64_gp(reg_tok)
            if rname and rname not in ("sp", "xzr", "wzr"):
                sp_derived.discard(rname)
                if rname == "x29":
                    fp_event = "fp_non_sp"
        return fp_event

    if base_m not in ARM_GP_WRITE_MNEMS or len(parts) < 2:
        return "other"

    dst_name, dst_bits = _canon_arm64_gp(parts[0])
    if not dst_name or dst_name in ("sp", "xzr", "wzr"):
        return "other"

    prev_fp_sp = "x29" in sp_derived
    new_is_sp = False
    is_fp_self_op = False

    if dst_bits == 64:
        if base_m == "mov" and len(parts) >= 2:
            src_name, src_bits = _canon_arm64_gp(parts[1])
            if src_bits == 64 and src_name:
                if dst_name == "x29" and src_name == "x29":
                    is_fp_self_op = True
                    new_is_sp = prev_fp_sp
                else:
                    new_is_sp = src_name in sp_derived
        elif base_m in ("add", "adds", "sub", "subs") and len(parts) >= 3:
            rn_name, rn_bits = _canon_arm64_gp(parts[1])
            op2 = parts[2]
            rm_name, rm_bits = _canon_arm64_gp(op2)
            if rn_name == "sp":
                # P1-R6-01: Any 64-bit add/adds/sub/subs with `sp` as Rn computes an SP-derived
                # stack address (immediate, extended wzr/xzr, or register-held offset like `add x29, sp, x8`).
                new_is_sp = True
            elif rn_bits == 64 and rn_name and (op2.startswith("#") or rm_name in ("xzr", "wzr")):
                if dst_name == "x29" and rn_name == "x29":
                    is_fp_self_op = True
                    new_is_sp = prev_fp_sp
                else:
                    new_is_sp = rn_name in sp_derived
            elif base_m in ("add", "adds") and rn_name == "xzr" and rm_bits == 64 and rm_name:
                if dst_name == "x29" and rm_name == "x29":
                    is_fp_self_op = True
                    new_is_sp = prev_fp_sp
                else:
                    new_is_sp = rm_name in sp_derived
        elif base_m in ("orr", "eor") and len(parts) >= 3:
            rn_name, rn_bits = _canon_arm64_gp(parts[1])
            rm_name, rm_bits = _canon_arm64_gp(parts[2])
            eff_src = None
            if rn_name == "xzr" and rm_bits == 64 and rm_name:
                eff_src = rm_name
            elif rm_name == "xzr" and rn_bits == 64 and rn_name:
                eff_src = rn_name
            if eff_src is not None:
                if dst_name == "x29" and eff_src == "x29":
                    is_fp_self_op = True
                    new_is_sp = prev_fp_sp
                else:
                    new_is_sp = eff_src in sp_derived
        elif base_m in ("csel", "csinc") and len(parts) >= 4:
            rn_name, rn_bits = _canon_arm64_gp(parts[1])
            rm_name, rm_bits = _canon_arm64_gp(parts[2])
            rn_sp = (rn_bits == 64 and rn_name in sp_derived)
            rm_sp = (rm_bits == 64 and rm_name in sp_derived)
            if dst_name == "x29" and (rn_name == "x29" or rm_name == "x29") and not (
                (rn_name != "x29" and rn_sp) or (rm_name != "x29" and rm_sp)
            ):
                is_fp_self_op = True
                new_is_sp = prev_fp_sp
            else:
                new_is_sp = rn_sp or rm_sp
        elif base_m in ("csinv", "csneg", "cinc", "cinv", "cneg") and len(parts) >= 3:
            rn_name, rn_bits = _canon_arm64_gp(parts[1])
            if rn_bits == 64 and rn_name:
                if dst_name == "x29" and rn_name == "x29":
                    is_fp_self_op = True
                    new_is_sp = prev_fp_sp
                else:
                    new_is_sp = rn_name in sp_derived

    if new_is_sp:
        sp_derived.add(dst_name)
    else:
        sp_derived.discard(dst_name)

    if dst_name == "x29":
        if is_fp_self_op:
            return "fp_preserve"
        return "fp_sp" if new_is_sp else "fp_non_sp"
    return "other"

ZMM_MOVE_MNEM_RE = re.compile(r"^vmov(?:dqa(?:32|64)|dqu(?:8|16|32|64)|ap[sd]|up[sd]|ntdq[a]?)\b")
RSP_STACK_OPERAND_RE = re.compile(r"\([^)]*%rsp[^)]*\)")
RBP_STACK_OPERAND_RE = re.compile(r"\([^)]*%rbp[^)]*\)")
AVX512_OPMASK_RE = re.compile(r"(?:\{%k[0-7]\}|\{z\}|\{1to\d+\}|\{(?:rn|rd|ru|rz)?-?sae\})")
# Unified GNU + LLVM x86 symbol header, instruction line, and branch target regexes (P2A-P0-12):
X86_SYM_HDR_RE = re.compile(r"^(?:[0-9a-fA-F]+\s+)?<(.+)>:\s*$")
X86_INSN_GNU_RE = re.compile(r"^\s*([0-9a-fA-F]+):\t([0-9a-fA-F]{2}(?:\s+[0-9a-fA-F]{2})*)\s*\t(.*)$")
X86_INSN_LLVM_RE = re.compile(r"^\s*([0-9a-fA-F]+):\s+([0-9a-fA-F]{2}(?:\s+[0-9a-fA-F]{2})*)\s*\t(.*)$")
X86_BRANCH_TARGET_RE = re.compile(r"^j[a-z0-9]+\s+(?:0x)?([0-9a-fA-F]+)(?:\s+<|$)")
X86_CALL_TARGET_RE = re.compile(r"^callq?\s+(?:0x)?[0-9a-fA-F]+\s+<(.+)>(?:\s|$)")

# Hot AVX-512 functions audited unconditionally for ZMM stack spills across all instructions (C-BUG-04 + P2A-P1-28):
HOT_AVX512_ZMM_FUNC_TAGS = (
    "solve_strip_64",
    "execute_pencil_64_panels",
    "solve_krylov_chains",
    "emit_sparse_64",
    "emit_direct_w",
    "panel_matvec",
    "m4ri_rref",
    "m4ri_strip_le8",
    "sample_pc_support",
    "symbolic_f_and_h",
    "reverse_tag_prop",
    "pivot_backsub_to_dst",
)

# Pencil/Krylov/Strip function tags audited for BUG-05 vpclmulqdq <= 2 budget (C-BUG-04):
PENCIL_VPCLMUL_FUNC_TAGS = (
    "execute_pencil_64_panels",
    "solve_strip_64",
    "solve_krylov_chains",
    "krylov",
)


def parse_x86_disassembly_funcs(text: str) -> List[Tuple[str, List[Tuple[int, str, str, str, str, str]]]]:
    """Parse BOTH GNU objdump -d -C AND llvm-objdump -d -C x86 disassembly into per-function instruction tuples:
    (addr, mnem, code_no_comment, raw_code, orig_line, hex_bytes)."""
    funcs: List[Tuple[str, List[Tuple[int, str, str, str, str, str]]]] = []
    cur_fn: Optional[str] = None
    cur_ins: List[Tuple[int, str, str, str, str, str]] = []
    for raw in text.splitlines():
        ms = X86_SYM_HDR_RE.match(raw.strip())
        if ms and "\t" not in raw:
            if cur_fn is not None:
                funcs.append((cur_fn, cur_ins))
            cur_fn = ms.group(1)
            cur_ins = []
            continue
        mi = X86_INSN_GNU_RE.match(raw) or X86_INSN_LLVM_RE.match(raw)
        if mi and cur_fn is not None:
            addr = int(mi.group(1), 16)
            hex_bytes = mi.group(2).strip().lower()
            raw_code = mi.group(3).strip()
            code = re.split(r"\s*(?:#|//)\s*", raw_code, maxsplit=1)[0].strip()
            code = " ".join(code.split())
            mnem = code.split()[0].lower() if code else ""
            cur_ins.append((addr, mnem, code, raw_code, raw.strip(), hex_bytes))
    if cur_fn is not None:
        funcs.append((cur_fn, cur_ins))
    return funcs


def scan_avx512_hot_loop_zmm_spills(
    func_insns: Sequence[Tuple[str, Sequence[Tuple[int, str, str, str, str, str]]]],
    *,
    require_hot_funcs: bool = False,
) -> List[Tuple[str, str]]:
    """Detect 64-byte %zmm stack spills/reloads (%rsp/%rbp) in innermost SIMD loops AND across hot AVX-512 functions."""
    spills: List[Tuple[str, str]] = []
    matched_hot = 0

    for fn_name, insns in func_insns:
        if not insns:
            continue
        is_hot_fn = any(tag in fn_name for tag in HOT_AVX512_ZMM_FUNC_TAGS)
        if is_hot_fn:
            matched_hot += 1
        has_rbp_frame = any(
            bool(re.match(r"^(?:movq?|leaq?)\s+.*%rsp[^,]*,\s*%rbp$", ins[2]))
            for ins in insns[:24]
        )
        seen_addrs: Set[int] = set()

        # 1. Innermost back-edge loop scan across ALL functions (including call-bearing loops — P2A-P1-28!)
        fn_lo = insns[0][0]
        fn_hi = insns[-1][0]
        addr_set = {ins[0] for ins in insns}
        loops: List[Tuple[int, int]] = []
        for ins in insns:
            addr, mnem, _code, raw_code = ins[0], ins[1], ins[2], ins[3]
            if not mnem.startswith("j"):
                continue
            mb = X86_BRANCH_TARGET_RE.match(raw_code)
            if not mb:
                continue
            tgt = int(mb.group(1), 16)
            if fn_lo <= tgt <= addr <= fn_hi and tgt in addr_set:
                loops.append((tgt, addr))

        if loops:
            max_hi_by_hdr: Dict[int, int] = {}
            for lo, hi in loops:
                if lo not in max_hi_by_hdr or hi > max_hi_by_hdr[lo]:
                    max_hi_by_hdr[lo] = hi
            natural_loops = sorted(max_hi_by_hdr.items())
            innermost = [
                (lo, hi) for lo, hi in natural_loops
                if not any((lo < lo2 and hi2 <= hi) for lo2, hi2 in natural_loops)
            ]
            for lo, hi in innermost:
                body = [ins for ins in insns if lo <= ins[0] <= hi]
                has_call = any(ins[1] in ("call", "callq") for ins in body)
                zmm_compute_ops = sum(
                    1 for ins in body if ("%zmm" in ins[2] and not ZMM_MOVE_MNEM_RE.match(ins[1]))
                )
                # P1-21: Audit any innermost loop with >= 1 ZMM compute op OR any hot-fn loop with a call!
                if zmm_compute_ops < 1 and not (is_hot_fn and has_call):
                    continue
                for ins in body:
                    addr, mnem, code, _raw_code, orig = ins[0], ins[1], ins[2], ins[3], ins[4]
                    if addr in seen_addrs:
                        continue
                    is_stack_op = bool(RSP_STACK_OPERAND_RE.search(code)) or (
                        has_rbp_frame and bool(RBP_STACK_OPERAND_RE.search(code))
                    )
                    if "%zmm" in code and is_stack_op and ZMM_MOVE_MNEM_RE.match(mnem):
                        seen_addrs.add(addr)
                        spills.append((fn_name, orig))

        # 2. P1-21: Unconditional complete-body ZMM stack-spill check across ALL designated hot AVX-512 functions
        # (including straight-line / unrolled / outlined helpers with 0 back-edges):
        if is_hot_fn:
            for ins in insns:
                addr, mnem, code, _raw_code, orig = ins[0], ins[1], ins[2], ins[3], ins[4]
                if addr in seen_addrs:
                    continue
                is_stack_op = bool(RSP_STACK_OPERAND_RE.search(code)) or (
                    has_rbp_frame and bool(RBP_STACK_OPERAND_RE.search(code))
                )
                if "%zmm" in code and is_stack_op and ZMM_MOVE_MNEM_RE.match(mnem):
                    seen_addrs.add(addr)
                    spills.append((fn_name, orig))

    if require_hot_funcs:
        fn_names = [fn for fn, _ in func_insns]
        if matched_hot == 0:
            spills.append(("<coverage>", "0 expected hot AVX-512 kernel functions matched in disassembly"))
        else:
            for req_tag in (
                "solve_strip_64",
                "execute_pencil_64_panels",
                "emit_sparse_64",
                "m4ri_rref",
                "m4ri_strip_le8",
            ):
                if not any(req_tag in fn for fn in fn_names):
                    spills.append(("<coverage>", f"missing expected hot AVX-512 function matching '{req_tag}'"))
    return spills


def scan_avx512_gfni_pencil_vpclmul(
    func_insns: Sequence[Tuple[str, Sequence[Tuple[int, str, str, str, str, str]]]],
    max_per_fn: int = 2,
    *,
    require_matches: bool = False,
) -> List[Tuple[str, str]]:
    """Enforce BUG-05 / OPT-01 / C-BUG-04: <= max_per_fn (default 2, >= 0) vpclmulqdq per 64B strip in
    AVX-512+GFNI pencil/Krylov/strip solvers (following intra-TU outlined helper calls!), and ZERO
    vpclmulqdq inside any back-edge loop."""
    if max_per_fn < 0:
        return [("<config>", f"refusing negative max_pencil_vpclmul={max_per_fn} (must be >= 0)")]

    violations: List[Tuple[str, str]] = []
    insns_by_fn: Dict[str, Sequence[Tuple[int, str, str, str, str, str]]] = {fn: ins for fn, ins in func_insns}
    matched_count = 0

    for fn_name, insns in func_insns:
        if not insns:
            continue
        if not any(tag in fn_name.lower() for tag in PENCIL_VPCLMUL_FUNC_TAGS):
            continue
        matched_count += 1

        vpcl_insns = [ins for ins in insns if ins[1].startswith("vpclmul")]

        # Follow intra-TU helper calls (1-hop & transitive) so outlined helpers cannot evade the strip budget (P2A-P0-12):
        visited_callees: Set[str] = {fn_name}
        callee_queue: List[str] = [fn_name]
        helper_vpcl_total = 0
        while callee_queue:
            cur = callee_queue.pop()
            for ins in insns_by_fn.get(cur, ()):
                if ins[1] not in ("call", "callq"):
                    continue
                mc = X86_CALL_TARGET_RE.match(ins[3])
                if not mc:
                    continue
                callee = re.sub(r"\+0x[0-9a-fA-F]+$", "", mc.group(1))
                if callee in insns_by_fn and callee not in visited_callees:
                    visited_callees.add(callee)
                    callee_queue.append(callee)
                    helper_vpcl_total += sum(1 for ci in insns_by_fn[callee] if ci[1].startswith("vpclmul"))

        total_vpcl = len(vpcl_insns) + helper_vpcl_total
        if total_vpcl > max_per_fn:
            violations.append(
                (
                    fn_name,
                    f"found {total_vpcl} vpclmulqdq instructions ({len(vpcl_insns)} direct + "
                    f"{helper_vpcl_total} in outlined helpers; limit <= {max_per_fn}/strip)",
                )
            )
            continue

        if not vpcl_insns:
            continue
        # Verify none of those vpclmulqdq instructions sit inside a per-chain back-edge loop!
        fn_lo = insns[0][0]
        fn_hi = insns[-1][0]
        addr_set = {ins[0] for ins in insns}
        for ins in insns:
            addr, mnem, _code, raw_code = ins[0], ins[1], ins[2], ins[3]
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

    if require_matches and matched_count == 0:
        violations.append(("<coverage>", "0 expected pencil/Krylov/strip functions matched in AVX512_GFNI TU"))
    return violations


def parse_x86_objdump_funcs(obj_path: Path) -> List[Tuple[str, List[Tuple[int, str, str, str, str, str]]]]:
    objdump_bin = pick_tool("objdump", "llvm-objdump-20", "llvm-objdump")
    res = subprocess.run([objdump_bin, "-d", "-C", str(obj_path)], check=True, capture_output=True, text=True)
    return parse_x86_disassembly_funcs(res.stdout)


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
                operands_lines.append(f".fn_boundary {cur_fn}")
            continue
        if "\t" not in raw:
            continue
        parts = [p.strip() for p in raw.split("\t") if p.strip()]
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
    allow_pmull64: bool = False,
    allow_sha3: bool = False,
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
        if allow_sha3 and ml.split(".")[0] in ("eor3", "rax1", "xar", "bcax"):
            continue  # SVE operands are independently rejected below.
        if FORBIDDEN_ARM_NEON_MNEMONIC.match(ml):
            errors.append(f"{label}: forbidden non-ARMv8.0-A instruction '{m}'")
            break
    asm_lines = asm.splitlines()
    # Pre-scan prologue-saved x29 regions so rotated loop latches before the loop body
    # in frame-pointer-omitted functions (where x29 is saved, never set from sp, and written
    # with non-sp pointers/data) do not false-positive on Windows/ELF ARM64 (P2-05).
    fn_repurposed_fp: List[bool] = [False] * len(asm_lines)
    reg_start: Optional[int] = None
    reg_has_sp = False
    reg_has_non_sp = False

    def flush_region(end_idx: int) -> None:
        if reg_start is not None and (not reg_has_sp) and reg_has_non_sp:
            for k in range(reg_start, end_idx):
                fn_repurposed_fp[k] = True

    pre_sp_regs: Set[str] = {"sp"}
    for idx_ln, rln in enumerate(asm_lines):
        lln = rln.lower()
        if lln.startswith(".fn_boundary "):
            flush_region(idx_ln)
            reg_start = None
            reg_has_sp = False
            reg_has_non_sp = False
            pre_sp_regs = {"sp"}
        elif ARM_FP_PROLOGUE_SAVE_RE.match(lln):
            flush_region(idx_ln)
            reg_start = idx_ln
            reg_has_sp = False
            reg_has_non_sp = False
            pre_sp_regs.discard("x29")
            pre_sp_regs.add("sp")
        else:
            # P1-R6-01: Track SP-derived GP aliases before the first frame save too,
            # while only recording region FP provenance inside active frame regions.
            ev = _step_arm64_sp_provenance(lln, pre_sp_regs, reset_on_epilogue=False)
            if reg_start is not None:
                if ev == "epilogue":
                    # Keep region open across mid-function rotated-loop `ret`/epilogue blocks
                    # without treating callee-saved epilogue `ldp x29, x30, [sp]` as a non-SP write.
                    pass
                elif ev == "fp_sp":
                    reg_has_sp = True
                elif ev == "fp_non_sp":
                    reg_has_non_sp = True
    flush_region(len(asm_lines))

    fp_from_sp = False
    fp_non_sp_write = False
    fwd_sp_regs: Set[str] = {"sp"}
    for idx_ln, raw_line in enumerate(asm_lines):
        line = raw_line.lower()
        toks = line.split(None, 1)
        if not toks:
            continue
        raw_m = toks[0]
        if raw_m == ".fn_boundary":
            fp_from_sp = False
            fp_non_sp_write = False
            fwd_sp_regs = {"sp"}
            continue
        base_m = raw_m if raw_m.startswith(".") else raw_m.split(".")[0]
        ops = toks[1] if len(toks) > 1 else ""

        if (not allow_pmull64) and base_m in ("pmull", "pmull2"):
            if "." in raw_m:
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

        ev = _step_arm64_sp_provenance(line, fwd_sp_regs)
        if ev in ("reset", "epilogue"):
            fp_from_sp = False
            fp_non_sp_write = False
        elif ev == "fp_sp":
            fp_from_sp = True
            fp_non_sp_write = False
        elif ev == "fp_non_sp":
            fp_from_sp = False
            fp_non_sp_write = True

        if check_q_spills:
            is_sp_spill = bool(ARM_Q_SP_SPILL_RE.match(line))
            is_fp_spill = bool(ARM_Q_FP_SPILL_RE.match(line)) and (
                fp_from_sp or (not fp_non_sp_write and not fn_repurposed_fp[idx_ln])
            )
            is_alias_spill = False
            if not (is_sp_spill or is_fp_spill):
                m_base = ARM_Q_BASE_REG_RE.match(line)
                if m_base:
                    bname, bbits = _canon_arm64_gp(m_base.group(1))
                    if bbits == 64 and bname and bname not in ("sp", "x29") and bname in fwd_sp_regs:
                        is_alias_spill = True
            if is_sp_spill or is_fp_spill or is_alias_spill:
                errors.append(f"{label}: 128-bit NEON q-register stack spill detected: '{raw_line}'")
                break
    return errors



# WASM SIMD128 vector opcodes
WASM_SIMD128_OP_RE = re.compile(
    r"^(?:v128\.|i8x16\.|i16x8\.|i32x4\.|i64x2\.|f32x4\.|f64x2\.)[a-z0-9_]+$"
)
WASM_RELAXED_OP_RE = re.compile(r"(?:\.relaxed_|_relaxed$)")
# Note: LLVM MC disassembles untyped WASM MVP `0x1b` (`select`) as `1b  f32.select`;
# we parse the leading opcode hex bytes so `0x1b` untyped `select` is distinguished from true float ops.
WASM_FORBIDDEN_FLOAT_OP_RE = re.compile(
    r"^(?:f32\.|f64\.|f32x4\.|f64x2\.|"
    r"i(?:32|64)\.trunc_(?:sat_)?f(?:32|64)_[su]|"
    r"i(?:32|64)\.reinterpret_f(?:32|64)|"
    r"(?:i32x4|i64x2)\.trunc_sat_f(?:32x4|64x2)_[su])"
)
WASM_FORBIDDEN_ATOMIC_OP_RE = re.compile(r"^(?:memory\.atomic\.|atomic\.fence$|i(?:32|64)\.atomic\.)")
WASM_FORBIDDEN_EH_OP_RE = re.compile(r"^(?:try|try_table|catch|catch_all|throw|throw_ref|rethrow|delegate)$")

# LLVM objdump prints `<unknown>` for stripped WASM modules containing 0xfd 0x100..0x113 Relaxed-SIMD opcodes.
WASM_RELAXED_FD_SUBOPS: Dict[int, str] = {
    0x100: "i8x16.relaxed_swizzle",
    0x101: "i32x4.relaxed_trunc_f32x4_s",
    0x102: "i32x4.relaxed_trunc_f32x4_u",
    0x103: "i32x4.relaxed_trunc_f64x2_s_zero",
    0x104: "i32x4.relaxed_trunc_f64x2_u_zero",
    0x105: "f32x4.relaxed_madd",
    0x106: "f32x4.relaxed_nmadd",
    0x107: "f64x2.relaxed_madd",
    0x108: "f64x2.relaxed_nmadd",
    0x109: "i8x16.relaxed_laneselect",
    0x10A: "i16x8.relaxed_laneselect",
    0x10B: "i32x4.relaxed_laneselect",
    0x10C: "i64x2.relaxed_laneselect",
    0x10D: "f32x4.relaxed_min",
    0x10E: "f32x4.relaxed_max",
    0x10F: "f64x2.relaxed_min",
    0x110: "f64x2.relaxed_max",
    0x111: "i16x8.relaxed_q15mulr_s",
    0x112: "i16x8.relaxed_dot_i8x16_i7x16_s",
    0x113: "i32x4.relaxed_dot_i8x16_i7x16_add_s",
}


def parse_wasm_disassembly(
    text: str,
    *,
    allow_relaxed_simd: bool = False,
) -> Tuple[List[str], int, int, List[str], List[str]]:
    """Parse llvm-objdump -d output for wasm32 objects/modules.

    Returns (all_opcodes, simd128_count, swizzle_count, relaxed_ops, forbidden_ops).
    """
    ops: List[str] = []
    simd_count = 0
    swizzle_count = 0
    relaxed_ops: List[str] = []
    forbidden_ops: List[str] = []
    wasm_insn_re = re.compile(
        r"^\s*[0-9a-fA-F]+:\s+([0-9a-fA-F]{2}(?:\s+[0-9a-fA-F]{2})*)\s+(<unknown>|[a-z][a-z0-9_.]*)"
    )
    for raw in text.splitlines():
        m = wasm_insn_re.match(raw)
        if not m:
            continue
        hex_bytes = m.group(1).strip().lower().split()
        op = m.group(2).lower()
        # LLVM MC prints untyped WASM MVP `0x1b` (`select`) as `f32.select`
        if op == "f32.select" and hex_bytes and hex_bytes[0] == "1b":
            op = "select"
        elif op == "<unknown>" and hex_bytes:
            b_arr = bytes(int(h, 16) for h in hex_bytes)
            if b_arr[0] == 0xFD and len(b_arr) >= 2:
                subop, _ = _wasm_read_uleb(b_arr, 1)
                op = WASM_RELAXED_FD_SUBOPS.get(subop, f"v128.unknown_0x{subop:x}")
            elif b_arr[0] == 0xFE:
                op = "memory.atomic.unknown"
        ops.append(op)
        if WASM_RELAXED_OP_RE.search(op):
            relaxed_ops.append(op)
        if (
            op == "<unknown>"
            or "unknown" in op
            or "relaxed_trunc_f" in op
            or WASM_FORBIDDEN_FLOAT_OP_RE.match(op)
            or WASM_FORBIDDEN_ATOMIC_OP_RE.match(op)
            or WASM_FORBIDDEN_EH_OP_RE.match(op)
        ):
            forbidden_ops.append(op)
        if WASM_SIMD128_OP_RE.match(op):
            simd_count += 1
            if op == "i8x16.swizzle" or (allow_relaxed_simd and op == "i8x16.relaxed_swizzle"):
                swizzle_count += 1
    return ops, simd_count, swizzle_count, relaxed_ops, forbidden_ops

def check_wasm_simd128_disassembly_rules(
    label: str,
    text: str,
    *,
    require_simd_ops: bool = True,
    require_swizzle: bool = False,
    allow_relaxed_simd: bool = False,
) -> List[str]:
    ops, simd_count, swizzle_count, relaxed_ops, forbidden_ops = parse_wasm_disassembly(
        text,
        allow_relaxed_simd=allow_relaxed_simd,
    )
    errors: List[str] = []
    if not ops:
        return [f"{label}: WASM disassembly produced 0 instructions"]
    if forbidden_ops:
        uniq = sorted(set(forbidden_ops))[:6]
        errors.append(
            f"{label}: WASM artifact contains {len(forbidden_ops)} forbidden float/atomic/EH instruction(s): {uniq}"
        )
    if relaxed_ops and not allow_relaxed_simd:
        uniq = sorted(set(relaxed_ops))[:6]
        errors.append(
            f"{label}: WASM artifact contains {len(relaxed_ops)} non-portable Relaxed-SIMD instruction(s) "
            f"without --allow-wasm-relaxed-simd: {uniq}"
        )
    if require_simd_ops and simd_count == 0:
        errors.append(f"{label}: WASM SIMD128 artifact contains 0 v128/i*x* SIMD instructions")
    if require_simd_ops and require_swizzle and swizzle_count == 0:
        errors.append(f"{label}: WASM SIMD128 artifact contains 0 i8x16.swizzle nibble-LUT instructions")
    if not require_simd_ops and simd_count > 0:
        errors.append(
            f"{label}: baseline/scalar non-SIMD WASM artifact contains {simd_count} forbidden v128/i*x* SIMD instruction(s)"
        )
    return errors


def _wasm_read_uleb(buf: bytes, pos: int) -> Tuple[int, int]:
    val = 0
    shift = 0
    while pos < len(buf):
        b = buf[pos]
        pos += 1
        val |= (b & 0x7F) << shift
        if (b & 0x80) == 0:
            return val, pos
        shift += 7
    return val, pos


def scan_wasm_comdat_groups(wasm_bytes: bytes) -> List[str]:
    """Parse WebAssembly custom 'linking' section subsection 7 (WASM_COMDAT_INFO)."""
    if len(wasm_bytes) < 8 or wasm_bytes[:8] != b"\x00asm\x01\x00\x00\x00":
        return []
    comdats: List[str] = []
    pos = 8
    n = len(wasm_bytes)
    while pos < n:
        sec_id = wasm_bytes[pos]
        pos += 1
        sec_len, pos = _wasm_read_uleb(wasm_bytes, pos)
        sec_end = min(n, pos + sec_len)
        if sec_id == 0 and pos < sec_end:
            name_len, p2 = _wasm_read_uleb(wasm_bytes, pos)
            sec_name = wasm_bytes[p2 : p2 + name_len].decode("utf-8", errors="replace")
            p2 += name_len
            if sec_name == "linking" and p2 < sec_end:
                _ver, p2 = _wasm_read_uleb(wasm_bytes, p2)
                while p2 < sec_end:
                    sub_ty = wasm_bytes[p2]
                    p2 += 1
                    sub_len, p2 = _wasm_read_uleb(wasm_bytes, p2)
                    sub_end = min(sec_end, p2 + sub_len)
                    if sub_ty == 7:  # WASM_COMDAT_INFO
                        if p2 < sub_end:
                            cnt, p3 = _wasm_read_uleb(wasm_bytes, p2)
                            for _ in range(cnt):
                                if p3 >= sub_end:
                                    break
                                clen, p3 = _wasm_read_uleb(wasm_bytes, p3)
                                cname = wasm_bytes[p3 : p3 + clen].decode("utf-8", errors="replace")
                                p3 += clen
                                _flags, p3 = _wasm_read_uleb(wasm_bytes, p3)
                                scnt, p3 = _wasm_read_uleb(wasm_bytes, p3)
                                for _ in range(scnt):
                                    if p3 >= sub_end:
                                        break
                                    p3 += 1  # kind
                                    _idx, p3 = _wasm_read_uleb(wasm_bytes, p3)
                                comdats.append(cname or "<unnamed-wasm-comdat>")
                    p2 = sub_end
        pos = sec_end
    return comdats


def scan_wasm_init_funcs(wasm_bytes: bytes) -> int:
    """Parse WebAssembly custom 'linking' section subsection 6 (WASM_INIT_FUNCS -> static constructors)."""
    if len(wasm_bytes) < 8 or wasm_bytes[:8] != b"\x00asm\x01\x00\x00\x00":
        return 0
    total = 0
    pos = 8
    n = len(wasm_bytes)
    while pos < n:
        sec_id = wasm_bytes[pos]
        pos += 1
        sec_len, pos = _wasm_read_uleb(wasm_bytes, pos)
        sec_end = min(n, pos + sec_len)
        if sec_id == 0 and pos < sec_end:
            name_len, p2 = _wasm_read_uleb(wasm_bytes, pos)
            sec_name = wasm_bytes[p2 : p2 + name_len].decode("utf-8", errors="replace")
            p2 += name_len
            if sec_name == "linking" and p2 < sec_end:
                _ver, p2 = _wasm_read_uleb(wasm_bytes, p2)
                while p2 < sec_end:
                    sub_ty = wasm_bytes[p2]
                    p2 += 1
                    sub_len, p2 = _wasm_read_uleb(wasm_bytes, p2)
                    sub_end = min(sec_end, p2 + sub_len)
                    if sub_ty == 6 and p2 < sub_end:  # WASM_INIT_FUNCS
                        cnt, _ = _wasm_read_uleb(wasm_bytes, p2)
                        total += cnt
                    p2 = sub_end
        pos = sec_end
    return total


def scan_wasm_sections_and_features(
    wasm_bytes: bytes,
) -> Tuple[Set[str], bool, bool, bool]:
    """Scan WASM binary for (+enabled target_features, has_start_sec, has_tag_sec, has_shared_or_64_mem)."""
    enabled_features: Set[str] = set()
    has_start = False
    has_tag = False
    has_bad_mem = False
    if len(wasm_bytes) < 8 or wasm_bytes[:8] != b"\x00asm\x01\x00\x00\x00":
        return enabled_features, has_start, has_tag, has_bad_mem
    pos = 8
    n = len(wasm_bytes)
    while pos < n:
        sec_id = wasm_bytes[pos]
        pos += 1
        sec_len, pos = _wasm_read_uleb(wasm_bytes, pos)
        sec_end = min(n, pos + sec_len)
        if sec_id == 0 and pos < sec_end:
            name_len, p2 = _wasm_read_uleb(wasm_bytes, pos)
            sec_name = wasm_bytes[p2 : p2 + name_len].decode("utf-8", errors="replace")
            p2 += name_len
            if sec_name == "target_features" and p2 < sec_end:
                cnt, p2 = _wasm_read_uleb(wasm_bytes, p2)
                for _ in range(cnt):
                    if p2 >= sec_end:
                        break
                    prefix = wasm_bytes[p2]
                    p2 += 1
                    flen, p2 = _wasm_read_uleb(wasm_bytes, p2)
                    fname = wasm_bytes[p2 : p2 + flen].decode("utf-8", errors="replace")
                    p2 += flen
                    if prefix == 0x2B:  # '+'
                        enabled_features.add(fname)
        elif sec_id == 2 and pos < sec_end:  # IMPORT (check memory import flags)
            cnt, p2 = _wasm_read_uleb(wasm_bytes, pos)
            for _ in range(cnt):
                if p2 >= sec_end:
                    break
                mlen, p2 = _wasm_read_uleb(wasm_bytes, p2)
                p2 += mlen
                flen, p2 = _wasm_read_uleb(wasm_bytes, p2)
                p2 += flen
                if p2 >= sec_end:
                    break
                kind = wasm_bytes[p2]
                p2 += 1
                if kind == 0:
                    _, p2 = _wasm_read_uleb(wasm_bytes, p2)
                elif kind == 1:
                    p2 += 1
                    lim_flags, p2 = _wasm_read_uleb(wasm_bytes, p2)
                    _, p2 = _wasm_read_uleb(wasm_bytes, p2)
                    if lim_flags & 1:
                        _, p2 = _wasm_read_uleb(wasm_bytes, p2)
                elif kind == 2:
                    lim_flags, p2 = _wasm_read_uleb(wasm_bytes, p2)
                    if lim_flags & 0x06:  # bit 1 = shared, bit 2 = memory64
                        has_bad_mem = True
                    _, p2 = _wasm_read_uleb(wasm_bytes, p2)
                    if lim_flags & 1:
                        _, p2 = _wasm_read_uleb(wasm_bytes, p2)
                elif kind == 3:
                    p2 += 2
        elif sec_id == 5 and pos < sec_end:  # MEMORY
            cnt, p2 = _wasm_read_uleb(wasm_bytes, pos)
            for _ in range(cnt):
                if p2 >= sec_end:
                    break
                lim_flags, p2 = _wasm_read_uleb(wasm_bytes, p2)
                if lim_flags & 0x06:  # bit 1 = shared, bit 2 = memory64
                    has_bad_mem = True
                _, p2 = _wasm_read_uleb(wasm_bytes, p2)
                if lim_flags & 1:
                    _, p2 = _wasm_read_uleb(wasm_bytes, p2)
        elif sec_id == 8:  # START
            has_start = True
        elif sec_id == 13:  # TAG (exceptions)
            has_tag = True
        pos = sec_end
    return enabled_features, has_start, has_tag, has_bad_mem


def scan_wasm_module_imports_exports(wasm_bytes: bytes) -> Tuple[List[Tuple[str, str, int]], Dict[str, int]]:
    """Parse standard WASM IMPORT (id=2) and EXPORT (id=7) sections of a linked .wasm reactor module."""
    imports: List[Tuple[str, str, int]] = []
    exports: Dict[str, int] = {}
    if len(wasm_bytes) < 8 or wasm_bytes[:8] != b"\x00asm\x01\x00\x00\x00":
        return imports, exports
    pos = 8
    n = len(wasm_bytes)
    while pos < n:
        sec_id = wasm_bytes[pos]
        pos += 1
        sec_len, pos = _wasm_read_uleb(wasm_bytes, pos)
        sec_end = min(n, pos + sec_len)
        if sec_id == 2 and pos < sec_end:
            cnt, p2 = _wasm_read_uleb(wasm_bytes, pos)
            for _ in range(cnt):
                if p2 >= sec_end:
                    break
                mlen, p2 = _wasm_read_uleb(wasm_bytes, p2)
                mname = wasm_bytes[p2 : p2 + mlen].decode("utf-8", errors="replace")
                p2 += mlen
                flen, p2 = _wasm_read_uleb(wasm_bytes, p2)
                fname = wasm_bytes[p2 : p2 + flen].decode("utf-8", errors="replace")
                p2 += flen
                kind = wasm_bytes[p2]
                p2 += 1
                if kind == 0:  # func
                    _, p2 = _wasm_read_uleb(wasm_bytes, p2)
                elif kind == 1:  # table
                    p2 += 1  # elemtype
                    lim_flags, p2 = _wasm_read_uleb(wasm_bytes, p2)
                    _, p2 = _wasm_read_uleb(wasm_bytes, p2)
                    if lim_flags & 1:
                        _, p2 = _wasm_read_uleb(wasm_bytes, p2)
                elif kind == 2:  # mem
                    lim_flags, p2 = _wasm_read_uleb(wasm_bytes, p2)
                    _, p2 = _wasm_read_uleb(wasm_bytes, p2)
                    if lim_flags & 1:
                        _, p2 = _wasm_read_uleb(wasm_bytes, p2)
                elif kind == 3:  # global
                    p2 += 2
                imports.append((mname, fname, kind))
        elif sec_id == 7 and pos < sec_end:
            cnt, p2 = _wasm_read_uleb(wasm_bytes, pos)
            for _ in range(cnt):
                if p2 >= sec_end:
                    break
                elen, p2 = _wasm_read_uleb(wasm_bytes, p2)
                ename = wasm_bytes[p2 : p2 + elen].decode("utf-8", errors="replace")
                p2 += elen
                ekind = wasm_bytes[p2]
                p2 += 1
                _, p2 = _wasm_read_uleb(wasm_bytes, p2)
                exports[ename] = ekind
        pos = sec_end
    return imports, exports


def validate_wasm_reactor_abi(
    label: str,
    wasm_bytes: bytes,
    *,
    expected_v3_count: int = 26,
) -> List[str]:
    """Validate linked Wirehair .wasm reactor binary hygiene, imports, and exact 26+2 ABI export manifest."""
    errors: List[str] = []
    _feats, has_start, has_tag, has_bad_mem = scan_wasm_sections_and_features(wasm_bytes)
    if has_start:
        errors.append(f"{label}: forbidden WASM start section (id=8) in freestanding reactor module")
    if has_tag:
        errors.append(f"{label}: forbidden WASM exception tag section (id=13)")
    if has_bad_mem:
        errors.append(f"{label}: forbidden shared or memory64 WASM linear memory flags")
    imports, exports = scan_wasm_module_imports_exports(wasm_bytes)
    if imports:
        errors.append(f"{label}: expected 0 WASM imports (freestanding reactor), found {imports}")
    fn_exports = {k for k, kind in exports.items() if kind == 0}
    v3_exports = {k for k in fn_exports if k.startswith("wirehair_v3_")}
    if v3_exports != FROZEN_WIREHAIR_3_0_EXPORTS or len(v3_exports) != expected_v3_count:
        errors.append(
            f"{label}: WIREHAIR_3.0 WASM export drift! "
            f"missing={sorted(FROZEN_WIREHAIR_3_0_EXPORTS - v3_exports)}, "
            f"extra={sorted(v3_exports - FROZEN_WIREHAIR_3_0_EXPORTS)}"
        )
    for req_sym in ("malloc", "free"):
        if req_sym not in fn_exports:
            errors.append(f"{label}: missing required WASM function export '{req_sym}'")
    allowed_fn_exports = set(FROZEN_WIREHAIR_3_0_EXPORTS) | {"malloc", "free", "_initialize"}
    extra_fn_exports = sorted(fn_exports - allowed_fn_exports)
    if extra_fn_exports:
        errors.append(f"{label}: unexpected extra WASM function export(s): {extra_fn_exports}")
    if exports.get("memory") != 2:
        errors.append(f"{label}: missing required WASM linear memory export 'memory'")
    non_fn_exports = {k: kind for k, kind in exports.items() if kind != 0 and k != "memory"}
    if non_fn_exports:
        errors.append(f"{label}: unexpected non-function WASM export(s): {non_fn_exports}")
    return errors


def audit_wasm_obj(
    obj_path: Path,
    *,
    require_simd_ops: bool = True,
    require_swizzle: bool = False,
    is_linked_module: bool = False,
    expected_v3_count: int = 26,
    allow_relaxed_simd: bool = False,
) -> List[str]:
    """Audit a wasm32 .o object, .a static archive, or linked .wasm reactor module."""
    errors: List[str] = []
    if not obj_path.exists():
        return [f"Missing WASM artifact {obj_path}"]
    raw_bytes = obj_path.read_bytes()
    if raw_bytes[:8] == b"!<arch>\n":
        ar_bin = pick_tool("llvm-ar-20", "llvm-ar", "ar")
        with tempfile.TemporaryDirectory() as td:
            subprocess.run([ar_bin, "x", str(obj_path)], cwd=td, check=True)
            members = sorted(Path(td).glob("*.o")) + sorted(Path(td).glob("*.obj"))
            if not members:
                return [f"{obj_path}: static archive contains 0 object members"]
            for mem in members:
                is_simd_mem = "wasm_simd128" in mem.name.lower()
                mem_req_simd = require_simd_ops and is_simd_mem
                mem_errs = audit_wasm_obj(
                    mem,
                    require_simd_ops=mem_req_simd,
                    require_swizzle=mem_req_simd,
                    is_linked_module=False,
                    allow_relaxed_simd=(allow_relaxed_simd and mem_req_simd),
                )
                errors.extend(f"{obj_path}({mem.name}): {e}" for e in mem_errs)
        return errors

    if raw_bytes[:4] != b"\x00asm":
        return [f"{obj_path}: expected WebAssembly magic \\0asm, got {raw_bytes[:4]!r}"]

    comdats = scan_wasm_comdat_groups(raw_bytes)
    if comdats:
        errors.append(f"{obj_path}: forbidden WASM COMDAT group(s): {comdats[:4]}")
    init_fns = scan_wasm_init_funcs(raw_bytes)
    if init_fns > 0:
        errors.append(f"{obj_path}: forbidden WASM static global constructor(s) (WASM_INIT_FUNCS={init_fns})")

    enabled_feats, has_start, has_tag, has_bad_mem = scan_wasm_sections_and_features(raw_bytes)
    if "relaxed-simd" in enabled_feats and not allow_relaxed_simd:
        errors.append(f"{obj_path}: WASM target_features enables +relaxed-simd without --allow-wasm-relaxed-simd")
    if not require_simd_ops and ("simd128" in enabled_feats or "relaxed-simd" in enabled_feats):
        errors.append(
            f"{obj_path}: baseline/scalar WASM target_features leaks SIMD feature(s): {sorted(enabled_feats)}"
        )
    if has_tag:
        errors.append(f"{obj_path}: forbidden WASM exception tag section (id=13)")
    if has_bad_mem:
        errors.append(f"{obj_path}: forbidden shared or memory64 WASM linear memory flags")

    objdump_bin = pick_tool("llvm-objdump-20", "llvm-objdump")
    hdr = subprocess.run([objdump_bin, "-h", str(obj_path)], check=True, capture_output=True, text=True)
    if "wasm" not in hdr.stdout.lower():
        return [f"{obj_path}: expected wasm format from {objdump_bin} -h"]

    if not is_linked_module and obj_path.suffix != ".wasm":
        if has_start:
            errors.append(f"{obj_path}: unexpected WASM start section in relocatable object")
        errors.extend(audit_obj_hygiene(obj_path, use_llvm=True))
    else:
        errors.extend(validate_wasm_reactor_abi(str(obj_path), raw_bytes, expected_v3_count=expected_v3_count))

    dis = subprocess.run([objdump_bin, "-d", str(obj_path)], check=True, capture_output=True, text=True)
    errors.extend(
        check_wasm_simd128_disassembly_rules(
            str(obj_path),
            dis.stdout,
            require_simd_ops=require_simd_ops,
            require_swizzle=require_swizzle,
            allow_relaxed_simd=allow_relaxed_simd,
        )
    )
    return errors

def audit_arm64_neon_obj(
    obj_path: Path, *, check_q_spills: bool = True, allow_pmull64: bool = False,
    allow_sha3: bool = False,
) -> List[str]:
    errors: List[str] = []
    if not obj_path.exists():
        return [f"Missing ARM64 object {obj_path}"]
    objdump_bin = pick_tool("llvm-objdump-20", "llvm-objdump", "objdump", "aarch64-linux-gnu-objdump")
    hdr = subprocess.run([objdump_bin, "-h", str(obj_path)], check=True, capture_output=True, text=True)
    fmt_m = re.search(r"file format\s+([^\r\n]+)", hdr.stdout, re.IGNORECASE)
    fmt_str = fmt_m.group(1).strip().lower() if fmt_m else ""
    if not any(k in fmt_str for k in ("aarch64", "arm64")):
        return [f"{obj_path}: expected AArch64/arm64 object format for --arm64-obj, got '{fmt_str or '?'}'"]
    errors.extend(audit_obj_hygiene(obj_path, use_llvm=True))
    mnemonics, asm, _ = disassemble_obj(obj_path, use_llvm=True)
    errors.extend(
        check_arm64_disassembly_rules(
            str(obj_path), mnemonics, asm, check_q_spills=check_q_spills,
            allow_pmull64=allow_pmull64, allow_sha3=allow_sha3,
        )
    )
    return errors


def audit_obj_hygiene(obj_path: Path, use_llvm: bool = False) -> List[str]:
    errors: List[str] = []
    objdump_bin = pick_tool("llvm-objdump-20", "llvm-objdump", "objdump", "aarch64-linux-gnu-objdump") if use_llvm else "objdump"
    nm_bin = pick_tool("llvm-nm-20", "llvm-nm", "nm", "aarch64-linux-gnu-nm") if use_llvm else "nm"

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

    # P2A-P1-29: Fail closed if readelf is missing on an ELF object!
    raw_magic = obj_path.read_bytes()[:4]
    if raw_magic == b"\x7fELF":
        readelf_bin = (shutil.which("readelf") or shutil.which("aarch64-linux-gnu-readelf"))
        if not readelf_bin:
            errors.append(f"{obj_path}: 'readelf' tool not found; cannot verify ELF COMDAT / weak-FUNC hygiene")
        else:
            grp = subprocess.run([readelf_bin, "-gW", str(obj_path)], check=True, capture_output=True, text=True)
            for line in grp.stdout.splitlines():
                if ".text" in line:
                    errors.append(f"{obj_path}: forbidden executable .text COMDAT group: '{line.strip()}'")
                    break
            syms = subprocess.run([readelf_bin, "-Ws", str(obj_path)], check=True, capture_output=True, text=True)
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
    objdump_bin = pick_tool("llvm-objdump-20", "llvm-objdump", "objdump", "aarch64-linux-gnu-objdump") if use_llvm else "objdump"
    res = subprocess.run(
        [objdump_bin, "-d", str(obj_path)],
        check=True,
        capture_output=True,
        text=True,
    )
    return parse_disassembly_text(res.stdout)


def _expand_response_files(tokens: Sequence[str], base_dir: Path) -> Tuple[List[str], List[str]]:
    """Expand @response_file compiler arguments recursively (P2A-P1-29)."""
    out: List[str] = []
    errs: List[str] = []
    seen: Set[Path] = set()

    def _walk(toks: Sequence[str]) -> None:
        for tok in toks:
            if tok.startswith("@") and len(tok) > 1:
                rsp_p = Path(tok[1:])
                if not rsp_p.is_absolute():
                    rsp_p = (base_dir / rsp_p).resolve()
                if not rsp_p.is_file():
                    errs.append(f"Missing compiler response file '{tok}' (resolved: {rsp_p})")
                    continue
                if rsp_p in seen:
                    continue
                seen.add(rsp_p)
                _walk(shlex.split(rsp_p.read_text(encoding="utf-8")))
            else:
                out.append(tok)

    _walk(tokens)
    return out, errs


def check_x86_tu_isa_rules(
    label: str,
    tu_name: str,
    mnemonics: Sequence[str],
    asm: str,
    fn_mnemonics: Dict[str, List[str]],
    parsed_funcs: Optional[Sequence[Tuple[str, Sequence[Tuple[int, str, str, str, str, str]]]]] = None,
    *,
    is_x86_64: bool = True,
    max_pencil_vpclmul: int = 2,
    require_hot_funcs: bool = False,
) -> List[str]:
    """Audit per-TU x86 ISA isolation, EVEX/AVX-512VL/opmask leaks, ZMM spills & vpclmulqdq budgets."""
    errors: List[str] = []
    if not mnemonics:
        return [f"{label}: disassembly produced 0 instructions"]
    bad_undef = next((m for m in mnemonics if m.lower() in ("(bad)", "<unknown>")), None)
    if bad_undef:
        errors.append(f"{label}: invalid/undefined x86 instruction '{bad_undef}'")

    def check_no_evex_bytes() -> None:
        if not is_x86_64 or parsed_funcs is None:
            return
        for fn, insns in parsed_funcs:
            for ins in insns:
                hb = ins[5].split()
                if hb and hb[0] == "62":
                    errors.append(f"{label}:{fn}: EVEX-encoded (AVX-512) instruction leak '{ins[2]}' ({ins[5]})")
                    return

    if "avx512_gfni" in tu_name:
        bad = next((m for m in mnemonics if FORBIDDEN_POST_ICELAKE_AVX512.match(m)), None)
        if bad:
            errors.append(f"{label}: post-IceLake/Zen4 instruction '{bad}' in AVX512_GFNI TU")
        if parsed_funcs is not None:
            for fn_sp, ln_sp in scan_avx512_hot_loop_zmm_spills(parsed_funcs, require_hot_funcs=require_hot_funcs)[:3]:
                errors.append(f"{label}: hot-loop ZMM stack spill in '{fn_sp}': '{ln_sp}'")
            for fn_vp, msg_vp in scan_avx512_gfni_pencil_vpclmul(
                parsed_funcs, max_per_fn=max_pencil_vpclmul, require_matches=require_hot_funcs
            ):
                errors.append(f"{label}: BUG-05 vpclmulqdq budget exceeded in '{fn_vp}': {msg_vp}")
        errors.extend(audit_pure_binary_gfni(Path(label), fn_mnemonics))
    elif "avx512" in tu_name:
        bad = next(
            (m for m in mnemonics if FORBIDDEN_GFNI_MNEMONIC.match(m) or FORBIDDEN_POST_ICELAKE_AVX512.match(m)),
            None,
        )
        if bad:
            errors.append(f"{label}: GFNI/post-Skylake leak '{bad}' in Skylake-X-compatible AVX512 TU")
        for line in asm.splitlines():
            if FORBIDDEN_VPCLMUL256_512_RE.match(line):
                errors.append(f"{label}: 256/512-bit VPCLMULQDQ leak in Skylake-X AVX512 TU: '{line}'")
                break
        if parsed_funcs is not None:
            for fn_sp, ln_sp in scan_avx512_hot_loop_zmm_spills(parsed_funcs, require_hot_funcs=require_hot_funcs)[:3]:
                errors.append(f"{label}: hot-loop ZMM stack spill in '{fn_sp}': '{ln_sp}'")
    elif "avx2_gfni" in tu_name:
        bad_vl = next(
            (
                m for m in mnemonics
                if FORBIDDEN_AVX512VL_MNEM.match(m)
                or FORBIDDEN_AVX512_OPMASK_MNEM.match(m)
                or FORBIDDEN_UNCHECKED_X86_SCALAR_EXT.match(m)
            ),
            None,
        )
        if bad_vl or "%zmm" in asm or AVX512_OPMASK_RE.search(asm):
            errors.append(f"{label}: AVX-512/AVX-512VL/BMI/POPCNT/opmask leak '{bad_vl or '%zmm/{%k}'}' in AVX2_GFNI TU")
        check_no_evex_bytes()
        for line in asm.splitlines():
            if FORBIDDEN_VPCLMUL256_512_RE.match(line):
                errors.append(f"{label}: 256/512-bit VPCLMULQDQ leak in AVX2_GFNI TU: '{line}'")
                break
        errors.extend(audit_pure_binary_gfni(Path(label), fn_mnemonics))
    elif "avx2" in tu_name:
        bad = next(
            (
                m for m in mnemonics
                if FORBIDDEN_GFNI_MNEMONIC.match(m)
                or FORBIDDEN_AVX512VL_MNEM.match(m)
                or FORBIDDEN_AVX512_OPMASK_MNEM.match(m)
                or FORBIDDEN_UNCHECKED_X86_SCALAR_EXT.match(m)
            ),
            None,
        )
        if bad or "%zmm" in asm or AVX512_OPMASK_RE.search(asm):
            errors.append(f"{label}: AVX-512/AVX-512VL/GFNI/BMI/POPCNT/opmask leak '{bad or '%zmm/{%k}'}' in AVX2 TU")
        check_no_evex_bytes()
        for line in asm.splitlines():
            if FORBIDDEN_VPCLMUL256_512_RE.match(line):
                errors.append(f"{label}: 256/512-bit VPCLMULQDQ leak in AVX2 TU: '{line}'")
                break
    elif "ssse3" in tu_name:
        bad = next(
            (
                m for m in mnemonics
                if FORBIDDEN_GFNI_MNEMONIC.match(m)
                or FORBIDDEN_AVX512_OPMASK_MNEM.match(m)
                or FORBIDDEN_UNCHECKED_X86_SCALAR_EXT.match(m)
                or FORBIDDEN_SSE42_SIMD_MNEMONIC.match(m)
                or m.startswith("v")
            ),
            None,
        )
        if bad or "%ymm" in asm or "%zmm" in asm or AVX512_OPMASK_RE.search(asm):
            errors.append(f"{label}: AVX/GFNI/SSE4.2/BMI/POPCNT/opmask leak '{bad or '%ymm/%zmm'}' in SSSE3 TU")
        check_no_evex_bytes()
    else:
        bad = next((m for m in mnemonics if FORBIDDEN_BASELINE_MNEMONIC_X86.match(m)), None)
        if bad or "%ymm" in asm or "%zmm" in asm or AVX512_OPMASK_RE.search(asm):
            errors.append(f"{label}: SIMD leak '{bad or '%ymm/%zmm'}' in baseline x86 TU")
        check_no_evex_bytes()
    return errors


def parse_macho_nm_exports(nm_stdout: str) -> Tuple[Set[str], List[str]]:
    """Parse `nm -gU` / `llvm-nm -gU` output for Mach-O dylib exports (P2A-P1-29)."""
    syms: Set[str] = set()
    errs: List[str] = []
    for raw in nm_stdout.splitlines():
        line = raw.strip()
        if not line:
            continue
        parts = line.split()
        if len(parts) < 2:
            continue
        sym_type = parts[-2]
        sym_name = parts[-1]
        if sym_name.startswith("_"):
            sym_name = sym_name[1:]
        if sym_type not in ("T", "I", "S"):
            errs.append(f"Mach-O exported symbol '{sym_name}' has unexpected type '{sym_type}'")
        syms.add(sym_name)
    return syms, errs


def run_parser_selftest() -> None:
    """Built-in regression fixtures (assert-free so python3 -O executes every single check — P2A-P2-29!)."""
    failures: List[str] = []

    def expect(cond: bool, msg: str) -> None:
        if not cond:
            failures.append(msg)

    good_llvm = (
        "0000000000000000 <neon_ok>:\n"
        "       0:\t0e210400\teor\tv0.16b, v0.16b, v1.16b\n"
        "       4:\t0ee1e000\tpmull\tv0.8h, v0.8b, v1.8b\n"
        "       8:\t4ee1e000\tpmull2\tv0.8h, v0.16b, v1.16b\n"
        "       c:\t6dba7bfd\tstp\td8, d9, [sp, #-16]!\n"
        "      10:\td65f03c0\tret\n"
    )
    m_ok, a_ok, _ = parse_disassembly_text(good_llvm)
    expect(not check_arm64_disassembly_rules("good_llvm", m_ok, a_ok), "good_llvm falsely rejected")

    good_macho = (
        "_neon_macho_ok:\n"
        "       0:\t0e210400\teor.16b\tv0, v0, v1\n"
        "       4:\t0ee1e000\tpmull.8h\tv0, v0, v1\n"
        "       8:\td65f03c0\tret\n"
    )
    m_mo, a_mo, _ = parse_disassembly_text(good_macho)
    expect(not check_arm64_disassembly_rules("good_macho", m_mo, a_mo), "good_macho falsely rejected")

    bad_fixtures = [
        ("q_spill_fp", "0000000000000000 <f>:\n   0:\tadbf6fbc\tstp\tq28, q27, [x29, #-192]\n"),
        ("q_spill_sp", "0000000000000000 <f>:\n   0:\t3d8007e0\tstr\tq0, [sp, #16]\n"),
        ("q_spill_stnp", "0000000000000000 <f>:\n   0:\tac0007e0\tstnp\tq0, q1, [sp]\n"),
        ("q_spill_st1", "0000000000000000 <f>:\n   0:\t4c007fe0\tst1\t{ v0.16b }, [sp]\n"),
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
        ("sve_addpl", "0000000000000000 <f>:\n   0:\t04615020\taddpl\tx0, x1, #1\n"),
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
        errs = check_arm64_disassembly_rules(name, mn, asmt, check_q_spills=True)
        expect(bool(errs), f"selftest failed to catch forbidden ARM64 fixture '{name}' (parsed: {asmt!r})")
    pm_m, pm_a, _ = parse_disassembly_text("0000000000000000 <f>:\n   0:\t0ee1e000\tpmull\tv0.1q, v0.1d, v1.1d\n")
    expect(not check_arm64_disassembly_rules("neon_pmull_ok", pm_m, pm_a, allow_pmull64=True),
           "neon_pmull rejected valid 64-bit pmull")
    pm_eor3_m, pm_eor3_a, _ = parse_disassembly_text("_f:\n   0:\tce020820\teor3.16b\tv0, v1, v2, v3\n")
    expect(bool(check_arm64_disassembly_rules("neon_pmull_eor3", pm_eor3_m, pm_eor3_a, allow_pmull64=True)),
           "neon_pmull failed to reject SHA3 eor3")
    expect(not check_arm64_disassembly_rules("sha3", pm_eor3_m, pm_eor3_a,
                                              allow_pmull64=True, allow_sha3=True),
           "isolated SHA3 leaf rejected eor3")
    for dis in ("eor3 z0.d, z0.d, z1.d, z2.d", "sha512h q0, q1, v2.2d",
                "str q0, [sp, #16]", "cas w0, w1, [x2]"):
        expect(bool(check_arm64_disassembly_rules(
            "sha3", [dis.split()[0]], dis, allow_pmull64=True, allow_sha3=True)),
            "isolated SHA3 leaf accepted " + dis)

    # P2-05: Windows GNU ARM64 repurposed x29 pointer cursor must not false-positive, whereas real x29=sp frame spill must fail!
    mingw_x29_ptr = (
        "0000000000000000 <wh3_emit_direct_w_neon>:\n"
        "   0:\ta9bc7bfd\tstp\tx29, x30, [sp, #-64]!\n"
        "   4:\taa0403fd\tmov\tx29, x4\n"
        "   8:\t3dc007a0\tldr\tq0, [x29, #16]\n"
        "   c:\t3d8007a0\tstr\tq0, [x29, #16]\n"
        "  10:\ta8c47bfd\tldp\tx29, x30, [sp], #64\n"
        "  14:\td65f03c0\tret\n"
    )
    mw_m, mw_a, _ = parse_disassembly_text(mingw_x29_ptr)
    expect(not check_arm64_disassembly_rules("mingw_x29_ptr", mw_m, mw_a, check_q_spills=True),
           "Windows GNU ARM64 repurposed x29 pointer falsely flagged as Q-stack spill")

    mingw_rot_x29 = (
        "0000000000000000 <neon_emit_sparse_64_u16>:\n"
        "   0:\ta90177fe\tstp\tx30, x29, [sp, #0x10]\n"
        "   4:\t14000003\tb\t0x10\n"
        "   8:\tad000ba3\tstp\tq3, q2, [x29]\n"
        "   c:\td65f03c0\tret\n"
        "  10:\t7940003d\tldrh\tw29, [x1]\n"
        "  14:\t8b0801bd\tadd\tx29, x13, x8\n"
        "  18:\t17fffffc\tb\t0x8\n"
    )
    mr_m, mr_a, _ = parse_disassembly_text(mingw_rot_x29)
    expect(not check_arm64_disassembly_rules("mingw_rot_x29", mr_m, mr_a, check_q_spills=True),
           "Windows ARM64 rotated-latch repurposed x29 pointer falsely flagged as Q-stack spill")

    real_fp_spill = (
        "0000000000000000 <real_fp_fn>:\n"
        "   0:\ta9bc7bfd\tstp\tx29, x30, [sp, #-64]!\n"
        "   4:\t910003fd\tmov\tx29, sp\n"
        "   8:\t3d8007a0\tstr\tq0, [x29, #16]\n"
        "   c:\td65f03c0\tret\n"
    )
    rfp_m, rfp_a, _ = parse_disassembly_text(real_fp_spill)
    expect(bool(check_arm64_disassembly_rules("real_fp_fn", rfp_m, rfp_a, check_q_spills=True)),
           "missed real x29=sp frame-pointer Q-stack spill")

    cross_fn_fp = (
        "0000000000000000 <fn_one>:\n"
        "   0:\ta9bc7bfd\tstp\tx29, x30, [sp, #-64]!\n"
        "   4:\t8b0801bd\tadd\tx29, x13, x8\n"
        "   8:\td65f03c0\tret\n"
        "000000000000000c <fn_two>:\n"
        "   c:\t3d8007a0\tstr\tq0, [x29, #16]\n"
        "  10:\td65f03c0\tret\n"
    )
    cfp_m, cfp_a, _ = parse_disassembly_text(cross_fn_fp)
    expect(bool(check_arm64_disassembly_rules("cross_fn_fp", cfp_m, cfp_a, check_q_spills=True)),
           "x29 provenance leaked across ARM64 function boundary")

    postidx_fp_spill = (
        "0000000000000000 <postidx_fp_spill_fn>:\n"
        "   0:\ta9bc7bfd\tstp\tx29, x30, [sp, #-64]!\n"
        "   4:\t910003fd\tmov\tx29, sp\n"
        "   8:\t3c8107a0\tstr\tq0, [x29], #16\n"
        "   c:\td65f03c0\tret\n"
    )
    pfps_m, pfps_a, _ = parse_disassembly_text(postidx_fp_spill)
    expect(bool(check_arm64_disassembly_rules("postidx_fp_spill_fn", pfps_m, pfps_a, check_q_spills=True)),
           "missed post-indexed [x29], #16 stack-derived Q-register spill")

    repurposed_after_fp = (
        "0000000000000000 <repurposed_after_fp_fn>:\n"
        "   0:\ta9bc7bfd\tstp\tx29, x30, [sp, #-64]!\n"
        "   4:\t910003fd\tmov\tx29, sp\n"
        "   8:\taa0803fd\tmov\tx29, x8\n"
        "   c:\t3cc107a0\tldr\tq0, [x29], #16\n"
        "  10:\td65f03c0\tret\n"
    )
    rafp_m, rafp_a, _ = parse_disassembly_text(repurposed_after_fp)
    expect(not check_arm64_disassembly_rules("repurposed_after_fp_fn", rafp_m, rafp_a, check_q_spills=True),
           "post-indexed [x29], #16 after non-SP x29 overwrite falsely flagged as Q-stack spill")

    # P1-R4-06: Constant self-adjustment `add x29, x29, #16` / `sub fp, fp, #32` MUST preserve
    # stack provenance (catching post-index Q-spills) while preserving non-SP provenance after `mov x29, x8`!
    expect(bool(ARM_FP_SELF_ADJ_RE.match("add x29, x29, #16")) and bool(ARM_FP_SELF_ADJ_RE.match("sub fp, fp, #32")),
           "ARM_FP_SELF_ADJ_RE failed to match constant x29/fp self-adjustment")
    self_adj_fp_spill = (
        "0000000000000000 <self_adj_fp_spill_fn>:\n"
        "   0:\ta9bc7bfd\tstp\tx29, x30, [sp, #-64]!\n"
        "   4:\t910003fd\tmov\tx29, sp\n"
        "   8:\t910043bd\tadd\tx29, x29, #16\n"
        "   c:\t3c8107a0\tstr\tq0, [x29], #16\n"
        "  10:\td65f03c0\tret\n"
    )
    safp_m, safp_a, _ = parse_disassembly_text(self_adj_fp_spill)
    expect(bool(check_arm64_disassembly_rules("self_adj_fp_spill_fn", safp_m, safp_a, check_q_spills=True)),
           "missed post-indexed [x29], #16 stack spill after add x29, x29, #16")

    sub_fp_spill = (
        "0000000000000000 <sub_fp_spill_fn>:\n"
        "   0:\ta9bc7bfd\tstp\tfp, lr, [sp, #-64]!\n"
        "   4:\t910003fd\tmov\tfp, sp\n"
        "   8:\td10083bd\tsub\tfp, fp, #32\n"
        "   c:\t3cc107a1\tldr\tq1, [fp], #16\n"
        "  10:\td65f03c0\tret\n"
    )
    sfps_m, sfps_a, _ = parse_disassembly_text(sub_fp_spill)
    expect(bool(check_arm64_disassembly_rules("sub_fp_spill_fn", sfps_m, sfps_a, check_q_spills=True)),
           "missed post-indexed [fp], #16 stack spill after sub fp, fp, #32")

    repurposed_self_adj = (
        "0000000000000000 <repurposed_self_adj_fn>:\n"
        "   0:\ta9bc7bfd\tstp\tx29, x30, [sp, #-64]!\n"
        "   4:\t910003fd\tmov\tx29, sp\n"
        "   8:\taa0803fd\tmov\tx29, x8\n"
        "   c:\t910043bd\tadd\tx29, x29, #16\n"
        "  10:\t3cc107a0\tldr\tq0, [x29], #16\n"
        "  14:\td65f03c0\tret\n"
    )
    rsa_m, rsa_a, _ = parse_disassembly_text(repurposed_self_adj)
    expect(not check_arm64_disassembly_rules("repurposed_self_adj_fn", rsa_m, rsa_a, check_q_spills=True),
           "repurposed x29 + add x29, x29, #16 falsely flagged as Q-stack spill")

    # P1-R5-03 & P2-R5-04: Identity 64-bit FP ops, adds/subs SP establishment, Mach-O arrangement-suffixed
    # st1/ld1 spills, and second-destination ldp / csel non-SP overwrites.
    for tag, asm_txt, should_detect in (
        (
            "mov_x29_x29_spill_fn",
            "0000000000000000 <mov_x29_x29_spill_fn>:\n"
            "   0:\ta9bc7bfd\tstp\tx29, x30, [sp, #-64]!\n"
            "   4:\t910003fd\tmov\tx29, sp\n"
            "   8:\taa1d03fd\tmov\tx29, x29\n"
            "   c:\t3c8107a0\tstr\tq0, [x29], #16\n"
            "  10:\td65f03c0\tret\n",
            True,
        ),
        (
            "add_x29_xzr_spill_fn",
            "0000000000000000 <add_x29_xzr_spill_fn>:\n"
            "   0:\ta9bc7bfd\tstp\tx29, x30, [sp, #-64]!\n"
            "   4:\t910003fd\tmov\tx29, sp\n"
            "   8:\t8b1f03bd\tadd\tx29, x29, xzr\n"
            "   c:\t3c8107a0\tstr\tq0, [x29], #16\n"
            "  10:\td65f03c0\tret\n",
            True,
        ),
        (
            "adds_fp_from_sp_spill_fn",
            "0000000000000000 <adds_fp_from_sp_spill_fn>:\n"
            "   0:\ta9bc7bfd\tstp\tx29, x30, [sp, #-64]!\n"
            "   4:\tb10043fd\tadds\tx29, sp, #16\n"
            "   8:\t3c8107a0\tstr\tq0, [x29], #16\n"
            "   c:\td65f03c0\tret\n",
            True,
        ),
        (
            "macho_st1_16b_fp_spill_fn",
            "0000000000000000 <macho_st1_16b_fp_spill_fn>:\n"
            "   0:\ta9bc7bfd\tstp\tx29, x30, [sp, #-64]!\n"
            "   4:\t910003fd\tmov\tx29, sp\n"
            "   8:\t4c9f73a0\tst1.16b\t{ v0 }, [x29], #16\n"
            "   c:\td65f03c0\tret\n",
            True,
        ),
        (
            "macho_ld1_16b_sp_spill_fn",
            "0000000000000000 <macho_ld1_16b_sp_spill_fn>:\n"
            "   0:\t4c4073e0\tld1.16b\t{ v0 }, [sp]\n"
            "   4:\td65f03c0\tret\n",
            True,
        ),
        (
            "repurposed_identity_fp_fn",
            "0000000000000000 <repurposed_identity_fp_fn>:\n"
            "   0:\ta9bc7bfd\tstp\tx29, x30, [sp, #-64]!\n"
            "   4:\t910003fd\tmov\tx29, sp\n"
            "   8:\taa0803fd\tmov\tx29, x8\n"
            "   c:\taa1d03fd\tmov\tx29, x29\n"
            "  10:\t8b1f03bd\tadd\tx29, x29, xzr\n"
            "  14:\t3cc107a0\tldr\tq0, [x29], #16\n"
            "  18:\td65f03c0\tret\n",
            False,
        ),
        (
            "ldp_second_dest_w29_fn",
            "0000000000000000 <ldp_second_dest_w29_fn>:\n"
            "   0:\ta9bc7bfd\tstp\tx29, x30, [sp, #-64]!\n"
            "   4:\t910003fd\tmov\tx29, sp\n"
            "   8:\t29407509\tldp\tw9, w29, [x8]\n"
            "   c:\t3cc107a0\tldr\tq0, [x29], #16\n"
            "  10:\td65f03c0\tret\n",
            False,
        ),
        (
            "csel_w29_repurposed_fn",
            "0000000000000000 <csel_w29_repurposed_fn>:\n"
            "   0:\ta9bc7bfd\tstp\tx29, x30, [sp, #-64]!\n"
            "   4:\t910003fd\tmov\tx29, sp\n"
            "   8:\t1a89011d\tcsel\tw29, w8, w9, eq\n"
            "   c:\t3cc107a0\tldr\tq0, [x29], #16\n"
            "  10:\td65f03c0\tret\n",
            False,
        ),
        (
            "csel_x29_x29_x29_spill_fn",
            "0000000000000000 <csel_x29_x29_x29_spill_fn>:\n"
            "   0:\ta9bc7bfd\tstp\tx29, x30, [sp, #-64]!\n"
            "   4:\t910003fd\tmov\tx29, sp\n"
            "   8:\t9a9d03bd\tcsel\tx29, x29, x29, eq\n"
            "   c:\t3c8107a0\tstr\tq0, [x29], #16\n"
            "  10:\td65f03c0\tret\n",
            True,
        ),
        (
            "csel_x29_x29_x8_spill_fn",
            "0000000000000000 <csel_x29_x29_x8_spill_fn>:\n"
            "   0:\ta9bc7bfd\tstp\tx29, x30, [sp, #-64]!\n"
            "   4:\t910003fd\tmov\tx29, sp\n"
            "   8:\t9a8803bd\tcsel\tx29, x29, x8, eq\n"
            "   c:\t3c8107a0\tstr\tq0, [x29], #16\n"
            "  10:\td65f03c0\tret\n",
            True,
        ),
        (
            "csel_x29_x8_x29_spill_fn",
            "0000000000000000 <csel_x29_x8_x29_spill_fn>:\n"
            "   0:\ta9bc7bfd\tstp\tx29, x30, [sp, #-64]!\n"
            "   4:\t910003fd\tmov\tx29, sp\n"
            "   8:\t9a9d111d\tcsel\tx29, x8, x29, ne\n"
            "   c:\t3c8107a0\tstr\tq0, [x29], #16\n"
            "  10:\td65f03c0\tret\n",
            True,
        ),
        (
            "csel_x29_x8_x9_clears_fp_fn",
            "0000000000000000 <csel_x29_x8_x9_clears_fp_fn>:\n"
            "   0:\ta9bc7bfd\tstp\tx29, x30, [sp, #-64]!\n"
            "   4:\t910003fd\tmov\tx29, sp\n"
            "   8:\t9a89011d\tcsel\tx29, x8, x9, eq\n"
            "   c:\t3cc107a0\tldr\tq0, [x29], #16\n"
            "  10:\td65f03c0\tret\n",
            False,
        ),
        (
            "csel_w29_w29_w8_clears_fp_fn",
            "0000000000000000 <csel_w29_w29_w8_clears_fp_fn>:\n"
            "   0:\ta9bc7bfd\tstp\tx29, x30, [sp, #-64]!\n"
            "   4:\t910003fd\tmov\tx29, sp\n"
            "   8:\t1a8803bd\tcsel\tw29, w29, w8, eq\n"
            "   c:\t3cc107a0\tldr\tq0, [x29], #16\n"
            "  10:\td65f03c0\tret\n",
            False,
        ),
        (
            "csel_two_sp_aliases_spill_fn",
            "0000000000000000 <csel_two_sp_aliases_spill_fn>:\n"
            "   0:\ta9bc7bfd\tstp\tx29, x30, [sp, #-64]!\n"
            "   4:\t910003fd\tmov\tx29, sp\n"
            "   8:\t910003e8\tmov\tx8, sp\n"
            "   c:\t910043e9\tadd\tx9, sp, #16\n"
            "  10:\t9a89011d\tcsel\tx29, x8, x9, eq\n"
            "  14:\t3d8007a0\tstr\tq0, [x29, #16]\n"
            "  18:\td65f03c0\tret\n",
            True,
        ),
        (
            "add_xzr_x29_identity_spill_fn",
            "0000000000000000 <add_xzr_x29_identity_spill_fn>:\n"
            "   0:\ta9bc7bfd\tstp\tx29, x30, [sp, #-64]!\n"
            "   4:\t910003fd\tmov\tx29, sp\n"
            "   8:\t8b1d03fd\tadd\tx29, xzr, x29\n"
            "   c:\t3d8007a0\tstr\tq0, [x29, #16]\n"
            "  10:\td65f03c0\tret\n",
            True,
        ),
        (
            "eor_x29_xzr_identity_spill_fn",
            "0000000000000000 <eor_x29_xzr_identity_spill_fn>:\n"
            "   0:\ta9bc7bfd\tstp\tx29, x30, [sp, #-64]!\n"
            "   4:\t910003fd\tmov\tx29, sp\n"
            "   8:\tca1f03bd\teor\tx29, x29, xzr\n"
            "   c:\t3d8007a0\tstr\tq0, [x29, #16]\n"
            "  10:\td65f03c0\tret\n",
            True,
        ),
        (
            "ldp_w9_w29_sp_clears_fp_fn",
            "0000000000000000 <ldp_w9_w29_sp_clears_fp_fn>:\n"
            "   0:\ta9bc7bfd\tstp\tx29, x30, [sp, #-64]!\n"
            "   4:\t910003fd\tmov\tx29, sp\n"
            "   8:\t294277e9\tldp\tw9, w29, [sp, #16]\n"
            "   c:\t3d8007a0\tstr\tq0, [x29, #16]\n"
            "  10:\td65f03c0\tret\n",
            False,
        ),
        (
            "macho_st1_8b_not_q_spill_fn",
            "0000000000000000 <macho_st1_8b_not_q_spill_fn>:\n"
            "   0:\t0c0073e0\tst1.8b\t{ v0 }, [sp]\n"
            "   4:\td65f03c0\tret\n",
            False,
        ),
        (
            "macho_st1_lane_not_q_spill_fn",
            "0000000000000000 <macho_st1_lane_not_q_spill_fn>:\n"
            "   0:\t0d0003e0\tst1.b\t{ v0 }[0], [sp]\n"
            "   4:\td65f03c0\tret\n",
            False,
        ),
        (
            "add_sp_wzr_uxtw_spill_fn",
            "0000000000000000 <add_sp_wzr_uxtw_spill_fn>:\n"
            "   0:\ta9bc7bfd\tstp\tx29, x30, [sp, #-64]!\n"
            "   4:\t8b3f43fd\tadd\tx29, sp, wzr, uxtw\n"
            "   8:\t3d8007a0\tstr\tq0, [x29, #16]\n"
            "   c:\td65f03c0\tret\n",
            True,
        ),
        (
            "add_sp_x8_offset_spill_fn",
            "0000000000000000 <add_sp_x8_offset_spill_fn>:\n"
            "   0:\ta9bc7bfd\tstp\tx29, x30, [sp, #-64]!\n"
            "   4:\td2800208\tmov\tx8, #0x10\n"
            "   8:\t8b2863fd\tadd\tx29, sp, x8\n"
            "   c:\t3d8003a0\tstr\tq0, [x29]\n"
            "  10:\td65f03c0\tret\n",
            True,
        ),
        (
            "sp_alias_x8_across_save_spill_fn",
            "0000000000000000 <sp_alias_x8_across_save_spill_fn>:\n"
            "   0:\t910003e8\tmov\tx8, sp\n"
            "   4:\ta9bc7bfd\tstp\tx29, x30, [sp, #-64]!\n"
            "   8:\t3d800500\tstr\tq0, [x8, #16]\n"
            "   c:\td65f03c0\tret\n",
            True,
        ),
        (
            "non_epilogue_ldp_x29_x9_sp_clears_fp_fn",
            "0000000000000000 <non_epilogue_ldp_x29_x9_sp_clears_fp_fn>:\n"
            "   0:\ta9bc7bfd\tstp\tx29, x30, [sp, #-64]!\n"
            "   4:\t910003fd\tmov\tx29, sp\n"
            "   8:\ta90107e0\tstp\tx0, x1, [sp, #16]\n"
            "   c:\ta94127fd\tldp\tx29, x9, [sp, #16]\n"
            "  10:\t3d8003a0\tstr\tq0, [x29]\n"
            "  14:\td65f03c0\tret\n",
            False,
        ),
        (
            "rotated_sp_aliases_before_save_spill_fn",
            "0000000000000000 <rotated_sp_aliases_before_save_spill_fn>:\n"
            "   0:\td10083e8\tsub\tx8, sp, #32\n"
            "   4:\td10043e9\tsub\tx9, sp, #16\n"
            "   8:\ta9bc77fe\tstp\tx30, x29, [sp, #-64]!\n"
            "   c:\t14000003\tb\t0x18\n"
            "  10:\t3d8003a0\tstr\tq0, [x29]\n"
            "  14:\t14000003\tb\t0x20\n"
            "  18:\tf100001f\tcmp\tx0, #0\n"
            "  1c:\t9a89011d\tcsel\tx29, x8, x9, eq\n"
            "  20:\ta8c477fe\tldp\tx30, x29, [sp], #64\n"
            "  24:\td65f03c0\tret\n",
            True,
        ),
        (
            "ldar_x8_clears_sp_alias_fn",
            "0000000000000000 <ldar_x8_clears_sp_alias_fn>:\n"
            "   0:\td10043ff\tsub\tsp, sp, #16\n"
            "   4:\t910003e8\tmov\tx8, sp\n"
            "   8:\tf9000100\tstr\tx0, [x8]\n"
            "   c:\tc8dffd08\tldar\tx8, [x8]\n"
            "  10:\t3d800100\tstr\tq0, [x8]\n"
            "  14:\t910043ff\tadd\tsp, sp, #16\n"
            "  18:\td65f03c0\tret\n",
            False,
        ),
        (
            "ldar_w8_clears_sp_alias_fn",
            "0000000000000000 <ldar_w8_clears_sp_alias_fn>:\n"
            "   0:\td10043ff\tsub\tsp, sp, #16\n"
            "   4:\t910003e8\tmov\tx8, sp\n"
            "   8:\t88dffd08\tldar\tw8, [x8]\n"
            "   c:\t3d800100\tstr\tq0, [x8]\n"
            "  10:\t910043ff\tadd\tsp, sp, #16\n"
            "  14:\td65f03c0\tret\n",
            False,
        ),
        (
            "rotated_skipped_epilogue_sp_aliases_spill_fn",
            "0000000000000000 <rotated_skipped_epilogue_sp_aliases_spill_fn>:\n"
            "   0:\td10083e8\tsub\tx8, sp, #32\n"
            "   4:\td10043e9\tsub\tx9, sp, #16\n"
            "   8:\ta9bc77fe\tstp\tx30, x29, [sp, #-64]!\n"
            "   c:\t14000004\tb\t0x1c\n"
            "  10:\t3d8003a0\tstr\tq0, [x29]\n"
            "  14:\ta8c477fe\tldp\tx30, x29, [sp], #64\n"
            "  18:\td65f03c0\tret\n"
            "  1c:\tf100001f\tcmp\tx0, #0\n"
            "  20:\t9a89011d\tcsel\tx29, x8, x9, eq\n"
            "  24:\t17fffffb\tb\t0x10\n",
            True,
        ),
        (
            "rotated_skipped_epilogue_non_sp_control_fn",
            "0000000000000000 <rotated_skipped_epilogue_non_sp_control_fn>:\n"
            "   0:\ta9bc77fe\tstp\tx30, x29, [sp, #-64]!\n"
            "   4:\t14000004\tb\t0x14\n"
            "   8:\t3d8003a0\tstr\tq0, [x29]\n"
            "   c:\ta8c477fe\tldp\tx30, x29, [sp], #64\n"
            "  10:\td65f03c0\tret\n"
            "  14:\tf100001f\tcmp\tx0, #0\n"
            "  18:\t9a89011d\tcsel\tx29, x8, x9, eq\n"
            "  1c:\t17fffffb\tb\t0x8\n",
            False,
        ),
        (
            "mov_w29_w29_clears_fp_fn",
            "0000000000000000 <mov_w29_w29_clears_fp_fn>:\n"
            "   0:\ta9bc7bfd\tstp\tx29, x30, [sp, #-64]!\n"
            "   4:\t910003fd\tmov\tx29, sp\n"
            "   8:\t2a1d03fd\tmov\tw29, w29\n"
            "   c:\t3cc107a0\tldr\tq0, [x29], #16\n"
            "  10:\td65f03c0\tret\n",
            False,
        ),
    ):
        pm, pa, _ = parse_disassembly_text(asm_txt)
        got = bool(check_arm64_disassembly_rules(tag, pm, pa, check_q_spills=True))
        expect(got == should_detect, f"P1-R5-03/P2-R5-04 fixture {tag}: expected detected={should_detect}, got {got}")

    # P2A-P0-12: LLVM x86 format parsing (inline bytes + 0x branch target) + C-BUG-04 solve_krylov_chains + outlined helper!
    llvm_x86_vpcl = (
        "0000000000000000 <avx512_gfni_solve_krylov_chains>:\n"
        "      10: 62 f3 7d 48 44 d1 00 \tvpclmulqdq\t$0x0, %zmm1, %zmm0, %zmm2\n"
        "      18: 62 f3 7d 48 44 d9 11 \tvpclmulqdq\t$0x11, %zmm1, %zmm0, %zmm3\n"
        "      20: 75 ee                 \tjne\t0x10 <avx512_gfni_solve_krylov_chains+0x10>\n"
    )
    pf_llvm = parse_x86_disassembly_funcs(llvm_x86_vpcl)
    expect(bool(scan_avx512_gfni_pencil_vpclmul(pf_llvm, max_per_fn=2, require_matches=True)),
           "missed LLVM-format vpclmulqdq loop in solve_krylov_chains")
    expect(bool(scan_avx512_gfni_pencil_vpclmul(pf_llvm, max_per_fn=-1)),
           "failed to reject negative max_pencil_vpclmul=-1")
    expect(bool(scan_avx512_gfni_pencil_vpclmul([("unrelated_fn", [(0x0, "ret", "ret", "ret", "0: ret", "c3")])],
                                                max_per_fn=2, require_matches=True)),
           "failed to reject 0 matched pencil/strip functions")

    # Outlined helper vpclmulqdq folding test:
    outlined_vpcl = (
        "0000000000000000 <wirehair::v3::my_secret_helper<unsigned short>(int)>:\n"
        "       0:\t62 f3 7d 48 44 d1 00\tvpclmulqdq $0x0,%zmm1,%zmm0,%zmm2\n"
        "       8:\t62 f3 7d 48 44 d9 11\tvpclmulqdq $0x11,%zmm1,%zmm0,%zmm3\n"
        "      10:\t62 f3 7d 48 44 e1 10\tvpclmulqdq $0x10,%zmm1,%zmm0,%zmm4\n"
        "0000000000000020 <wirehair::v3::avx512_gfni_solve_strip_64_u16(Wh3SparseStripPlanT<unsigned short> const*)>:\n"
        "      20:\te8 db ff ff ff\tcallq 0 <wirehair::v3::my_secret_helper<unsigned short>(int)>\n"
        "      25:\tc3\tret\n"
    )
    expect(bool(scan_avx512_gfni_pencil_vpclmul(parse_x86_disassembly_funcs(outlined_vpcl), max_per_fn=2, require_matches=True)),
           "missed 3 vpclmulqdq hidden in outlined helper called by solve_strip_64")

    good_2_vpcl = (
        "0000000000000000 <avx512_gfni_solve_krylov_chains>:\n"
        "      10: 62 f3 7d 48 44 d1 00 \tvpclmulqdq\t$0x0, %zmm1, %zmm0, %zmm2\n"
        "      18: 62 f3 7d 48 44 d9 11 \tvpclmulqdq\t$0x11, %zmm1, %zmm0, %zmm3\n"
        "      20: 62 f3 d5 48 cf f4 00 \tvgf2p8affineqb\t$0x0, %zmm4, %zmm5, %zmm6\n"
        "      28: 75 f6                 \tjne\t0x20 <avx512_gfni_solve_krylov_chains+0x20>\n"
    )
    expect(not scan_avx512_gfni_pencil_vpclmul(parse_x86_disassembly_funcs(good_2_vpcl), max_per_fn=2, require_matches=True),
           "good 2-vpclmulqdq LLVM krylov fixture falsely flagged")

    # P2A-P1-27: Baseline SSE3/SSSE3/SSE4, AVX2 unmasked vpternlogd YMM, standalone kmovw/kxorw, EVEX bytes:
    for m_bad in ("pabsb", "pmaddubsw", "phaddw", "kmovw", "kxorw", "blendps", "blendpd", "blendvps", "blendvpd"):
        expect(bool(FORBIDDEN_BASELINE_MNEMONIC_X86.match(m_bad)), f"baseline x86 missed {m_bad}")
    for m_ext in ("popcntq", "pext", "shlx", "adcx", "crc32q"):
        expect(
            bool(check_x86_tu_isa_rules("ssse3_ext", "wh3_kernels_ssse3.cpp.o", [m_ext], m_ext, {})),
            f"missed unchecked {m_ext} in SSSE3 TU",
        )
        expect(
            bool(check_x86_tu_isa_rules("avx2_ext", "wh3_kernels_avx2.cpp.o", [m_ext], m_ext, {})),
            f"missed unchecked {m_ext} in AVX2 TU",
        )
        expect(
            bool(check_x86_tu_isa_rules("avx2g_ext", "wh3_kernels_avx2_gfni.cpp.o", [m_ext], m_ext, {})),
            f"missed unchecked {m_ext} in AVX2_GFNI TU",
        )
    expect(
        bool(check_x86_tu_isa_rules("ssse3_42", "wh3_kernels_ssse3.cpp.o", ["pcmpgtq"], "pcmpgtq %xmm1, %xmm0", {})),
        "missed SSE4.2 pcmpgtq in SSSE3 TU",
    )
    expect(not FORBIDDEN_BASELINE_MNEMONIC_X86.match("incw"), "x86 incw falsely matched baseline x86 ban")
    expect(not FORBIDDEN_BASELINE_MNEMONIC_X86.match("decw"), "x86 decw falsely matched baseline x86 ban")

    avx2_vl_errs = check_x86_tu_isa_rules(
        "avx2_vl", "wh3_kernels_avx2.cpp.o", ["vpternlogd"], "vpternlogd $0x96, %ymm2, %ymm1, %ymm0", {}
    )
    expect(bool(avx2_vl_errs), "missed unmasked AVX-512VL vpternlogd %ymm in AVX2 TU")
    avx2_km_errs = check_x86_tu_isa_rules(
        "avx2_km", "wh3_kernels_avx2_gfni.cpp.o", ["kmovw"], "kmovw %eax, %k1", {}
    )
    expect(bool(avx2_km_errs), "missed standalone kmovw in AVX2_GFNI TU")
    ssse3_km_errs = check_x86_tu_isa_rules(
        "ssse3_km", "wh3_kernels_ssse3.cpp.o", ["kxorw"], "kxorw %k1, %k2, %k3", {}
    )
    expect(bool(ssse3_km_errs), "missed standalone kxorw in SSSE3 TU")

    # Innermost-loop & call-bearing hot-loop %zmm spill fixtures (GNU + LLVM):
    indexed_spill_fixture = [
        (
            "avx512_solve_strip_64_u16",
            [
                (0x00, "movq", "movq %rsp,%rbp", "movq %rsp,%rbp", "00: fp", "48 89 e5"),
                (0x10, "vpxord", "vpxord %zmm1,%zmm2,%zmm0", "vpxord %zmm1,%zmm2,%zmm0", "10: xor0", "62 f1"),
                (0x18, "vpxord", "vpxord %zmm3,%zmm4,%zmm5", "vpxord %zmm3,%zmm4,%zmm5", "18: xor1", "62 f1"),
                (0x20, "vmovdqa64", "vmovdqa64 %zmm5,0x40(%rsp,%rax,1)", "vmovdqa64 %zmm5,0x40(%rsp,%rax,1)", "20: idx_rsp", "62 f1"),
                (0x28, "vmovdqu64", "vmovdqu64 -0x40(%rbp,%rax,1),%zmm6", "vmovdqu64 -0x40(%rbp,%rax,1),%zmm6", "28: idx_rbp", "62 f1"),
                (0x30, "jne", "jne 10", "jne 10 <avx512_solve_strip_64_u16+0x10>", "30: backedge", "75 de"),
            ],
        )
    ]
    expect(len(scan_avx512_hot_loop_zmm_spills(indexed_spill_fixture, require_hot_funcs=False)) == 2,
           "missed indexed %rsp/%rbp ZMM spills")

    call_loop_spill_fixture = [
        (
            "avx512_gfni_solve_krylov_chains",
            [
                (0x10, "vmovdqa64", "vmovdqa64 %zmm0,0x40(%rsp)", "vmovdqa64 %zmm0,0x40(%rsp)", "10: spill_before_call", "62 f1"),
                (0x18, "callq", "callq 0 <build_map>", "callq 0 <build_map>", "18: call", "e8 00"),
                (0x20, "jne", "jne 0x10", "jne 0x10 <avx512_gfni_solve_krylov_chains+0x10>", "20: backedge", "75 ee"),
            ],
        )
    ]
    expect(bool(scan_avx512_hot_loop_zmm_spills(call_loop_spill_fixture, require_hot_funcs=False)),
           "missed ZMM spill inside call-bearing hot loop (P2A-P2-21)")
    cov_errs = scan_avx512_hot_loop_zmm_spills(indexed_spill_fixture, require_hot_funcs=True)
    expect(any("execute_pencil_64_panels" in m for _, m in cov_errs), "missed missing execute_pencil_64_panels coverage check")

    clean_outer_fixture = [
        (
            "outer_reload_only",
            [
                (0x10, "vmovdqa64", "vmovdqa64 0x40(%rsp),%zmm0", "vmovdqa64 0x40(%rsp),%zmm0", "10: outer_load", "62 f1"),
                (0x20, "vpxord", "vpxord %zmm1,%zmm2,%zmm0", "vpxord %zmm1,%zmm2,%zmm0", "20: inner0", "62 f1"),
                (0x28, "vpxord", "vpxord %zmm3,%zmm4,%zmm5", "vpxord %zmm3,%zmm4,%zmm5", "28: inner1", "62 f1"),
                (0x30, "jne", "jne 20", "jne 20 <outer_reload_only+0x10>", "30: inner_backedge", "75 ee"),
                (0x38, "jne", "jne 10", "jne 10 <outer_reload_only>", "38: outer_backedge", "75 d6"),
            ],
        )
    ]
    expect(not scan_avx512_hot_loop_zmm_spills(clean_outer_fixture), "outer-loop stack load falsely flagged")

    non_fp_rbp_fixture = [
        (
            "clang_rbp_as_ptr",
            [
                (0x00, "movq", "movq %rbp,-0x38(%rsp)", "movq %rbp,-0x38(%rsp)", "00: save_rbp", "48 89"),
                (0x10, "vpxord", "vpxord %zmm1,%zmm2,%zmm0", "vpxord %zmm1,%zmm2,%zmm0", "10: xor0", "62 f1"),
                (0x18, "vpxord", "vpxord %zmm3,%zmm4,%zmm5", "vpxord %zmm3,%zmm4,%zmm5", "18: xor1", "62 f1"),
                (0x20, "vmovdqa64", "vmovdqa64 %zmm0,0x0(%rbp,%r15,1)", "vmovdqa64 %zmm0,0x0(%rbp,%r15,1)", "20: b2_store", "62 f1"),
                (0x28, "jne", "jne 10", "jne 10 <clang_rbp_as_ptr+0x10>", "28: backedge", "75 e6"),
            ],
        )
    ]
    expect(not scan_avx512_hot_loop_zmm_spills(non_fp_rbp_fixture), "callee-save rbp pointer store falsely flagged")

    # P1-21: 1-XOR innermost loop spill AND straight-line (0 back-edge) hot-function spill fixtures!
    one_xor_loop_spill = [
        (
            "helper_1xor_loop",
            [
                (0x10, "vpxorq", "vpxorq %zmm1,%zmm2,%zmm0", "vpxorq %zmm1,%zmm2,%zmm0", "10: xor_only", "62 f1"),
                (0x18, "vmovdqa64", "vmovdqa64 %zmm0,0x40(%rsp)", "vmovdqa64 %zmm0,0x40(%rsp)", "18: spill", "62 f1"),
                (0x20, "jne", "jne 10", "jne 10 <helper_1xor_loop>", "20: backedge", "75 ee"),
            ],
        )
    ]
    expect(bool(scan_avx512_hot_loop_zmm_spills(one_xor_loop_spill, require_hot_funcs=False)),
           "missed ZMM spill in 1-XOR innermost loop (P1-21)")

    straight_line_hot_spill = [
        (
            "avx512_m4ri_strip_le8",
            [
                (0x00, "vpxorq", "vpxorq %zmm1,%zmm2,%zmm0", "vpxorq %zmm1,%zmm2,%zmm0", "00: xor", "62 f1"),
                (0x08, "vmovdqa64", "vmovdqa64 %zmm0,0x80(%rsp)", "vmovdqa64 %zmm0,0x80(%rsp)", "08: straight_spill", "62 f1"),
                (0x10, "ret", "ret", "ret", "10: ret", "c3"),
            ],
        )
    ]
    expect(bool(scan_avx512_hot_loop_zmm_spills(straight_line_hot_spill, require_hot_funcs=False)),
           "missed straight-line ZMM spill in m4ri_strip_le8 (P1-21)")
    expect(any("m4ri_strip_le8" in m for _, m in cov_errs),
           "missed m4ri_strip_le8 requirement in require_hot_funcs (P1-21)")

    # Pure-binary GF(2^8) GFNI ban fixture:
    expect(bool(FORBIDDEN_GF8_GFNI_MNEMONIC.match("vgf2p8mulb")), "missed vgf2p8mulb")
    expect(bool(FORBIDDEN_GF8_GFNI_MNEMONIC.match("vgf2p8affineinvqb")), "missed vgf2p8affineinvqb")
    expect(not FORBIDDEN_GF8_GFNI_MNEMONIC.match("vgf2p8affineqb"), "falsely banned vgf2p8affineqb")

    # Mach-O nm -gU export parser & @rsp + -march=native check:
    macho_nm_txt = "\n".join(f"0000000000001000 T _{s}" for s in sorted(FROZEN_WIREHAIR_3_0_EXPORTS))
    mo_syms, mo_errs = parse_macho_nm_exports(macho_nm_txt)
    expect(not mo_errs and mo_syms == FROZEN_WIREHAIR_3_0_EXPORTS,
           f"Mach-O export parser failed: {mo_errs}")

    with tempfile.TemporaryDirectory() as td_rsp:
        rsp_f = Path(td_rsp) / "flags.rsp"
        rsp_f.write_text("-std=c++20 -fno-exceptions -fno-rtti -fno-lto -march=native\n", encoding="utf-8")
        cc_f = Path(td_rsp) / "compile_commands.json"
        cc_f.write_text(
            json.dumps([{
                "directory": td_rsp,
                "file": "/repo/codec/v3/wh3_prf.cpp",
                "command": "clang++ @flags.rsp -o wh3_prf.cpp.o -c /repo/codec/v3/wh3_prf.cpp",
            }]),
            encoding="utf-8",
        )
        _, cc_errs = audit_compile_commands(Path(td_rsp))
        expect(any("-march=native" in e for e in cc_errs), f"missed -march=native inside @rsp: {cc_errs}")

    # Verify frozen 26-symbol WIREHAIR_3.0 set rejects synchronized rename and legacy WIREHAIR_2.0 blocks:
    with tempfile.TemporaryDirectory() as td_map:
        bad_map = Path(td_map) / "wirehair.map"
        v3_mod = (set(FROZEN_WIREHAIR_3_0_EXPORTS) - {"wirehair_v3_result_string"}) | {"wirehair_v3_renamed_fn"}
        v3_lines = "\n".join(f"    {s};" for s in sorted(v3_mod))
        bad_map.write_text(
            f"WIREHAIR_3.0 {{\n  global:\n{v3_lines}\n  local:\n    *;\n}};\n",
            encoding="utf-8",
        )
        m_v3 = parse_expected_map_symbols(bad_map)
        expect(m_v3 != FROZEN_WIREHAIR_3_0_EXPORTS, "frozen ABI selftest failed")
        legacy_map = Path(td_map) / "legacy.map"
        good_v3_lines = "\n".join(f"    {s};" for s in sorted(FROZEN_WIREHAIR_3_0_EXPORTS))
        legacy_map.write_text(
            f"WIREHAIR_2.0 {{\n  global:\n    wirehair_init_;\n}};\n"
            f"WIREHAIR_3.0 {{\n  global:\n{good_v3_lines}\n  local:\n    *;\n}};\n",
            encoding="utf-8",
        )
        caught_legacy = False
        try:
            parse_expected_map_symbols(legacy_map)
        except RuntimeError:
            caught_legacy = True
        expect(caught_legacy, "failed to reject legacy WIREHAIR_2.0 block in wirehair.map")

    # Encoded 64-bit EM_AARCH64 ET_REL ELF negative self-test (tests real llvm-objdump decoding of 4 post-ARMv8.0 ops):
    if shutil.which("llvm-objdump-20") or shutil.which("llvm-objdump"):
        with tempfile.TemporaryDirectory() as td_arm:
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
                expect(bool(errs_elf), f"Encoded AArch64 ELF negative fixture #{idx_op} (0x{word:08x}) was NOT caught!")

    # WASM disassembly, COMDAT & init_funcs parser self-tests
    wasm_dis_simd = (
        "00000001 <fn>:\n"
        "       3: 20 00         local.get 0\n"
        "       5: fd 00 00 00   v128.load 0:p2align=0\n"
        "       9: fd 0e         i8x16.swizzle\n"
        "       b: 0b            end\n"
    )
    wasm_dis_scalar = (
        "00000001 <fn>:\n"
        "       3: 20 00         local.get 0\n"
        "       5: 28 02 00      i32.load 0\n"
        "       8: 0b            end\n"
    )
    expect(not check_wasm_simd128_disassembly_rules("simd_ok", wasm_dis_simd, require_simd_ops=True, require_swizzle=True),
           "WASM SIMD128 positive disassembly check failed")
    expect(bool(check_wasm_simd128_disassembly_rules("simd_leak", wasm_dis_simd, require_simd_ops=False)),
           "WASM baseline SIMD128 leak was NOT caught")
    expect(not check_wasm_simd128_disassembly_rules("scalar_ok", wasm_dis_scalar, require_simd_ops=False), "WASM scalar disassembly check failed")
    expect(bool(check_wasm_simd128_disassembly_rules("simd_missing", wasm_dis_scalar, require_simd_ops=True)),
           "WASM missing SIMD128 ops was NOT caught")
    # Synthetic WASM binary with linking section COMDAT subsection 7 and INIT_FUNCS subsection 6
    comdat_sub = b"\x07\x07\x01\x03foo\x00\x00"
    linking_payload = b"\x07linking\x02" + comdat_sub
    fake_wasm_comdat = b"\x00asm\x01\x00\x00\x00\x00" + bytes([len(linking_payload)]) + linking_payload
    expect(scan_wasm_comdat_groups(fake_wasm_comdat) == ["foo"], "WASM COMDAT subsection-7 scanner failed")
    init_sub = b"\x06\x03\x01\x00\x00"
    linking_init = b"\x07linking\x02" + init_sub
    fake_wasm_init = b"\x00asm\x01\x00\x00\x00\x00" + bytes([len(linking_init)]) + linking_init
    expect(scan_wasm_init_funcs(fake_wasm_init) == 1, "WASM INIT_FUNCS subsection-6 scanner failed")
    wasm_dis_relaxed = (
        "00000010 <fn>:\n"
        "       12: fd 80 02     <unknown>\n"
        "       15: 1b           f32.select\n"
        "       16: 0b           end\n"
    )
    expect(
        bool(check_wasm_simd128_disassembly_rules("relaxed_reject", wasm_dis_relaxed, require_simd_ops=True, require_swizzle=True)),
        "WASM default mode failed to reject i8x16.relaxed_swizzle",
    )
    expect(
        not check_wasm_simd128_disassembly_rules(
            "relaxed_allow", wasm_dis_relaxed, require_simd_ops=True, require_swizzle=True, allow_relaxed_simd=True
        ),
        "WASM --allow-wasm-relaxed-simd failed to accept i8x16.relaxed_swizzle + 0x1b untyped select",
    )
    wasm_dis_float = (
        "00000010 <fn>:\n"
        "       12: 43 00 00 00 00 f32.const 0.0\n"
        "       17: 0b             end\n"
    )
    expect(
        bool(check_wasm_simd128_disassembly_rules("float_reject", wasm_dis_float, require_simd_ops=False)),
        "WASM disassembly failed to reject floating-point instruction",
    )
    # Linked WASM reactor start-section (id=8), shared-memory (id=5, flags=0x03), & extra export rejection selftests
    fake_wasm_start_shared = b"\x00asm\x01\x00\x00\x00\x05\x04\x01\x03\x01\x02\x08\x01\x00"
    abi_errs = validate_wasm_reactor_abi("fake_bad.wasm", fake_wasm_start_shared)
    expect(any("start section" in e for e in abi_errs), "WASM reactor validator failed to reject start section")
    expect(any("shared" in e for e in abi_errs), "WASM reactor validator failed to reject shared memory")

    if failures:
        raise RuntimeError("audit_isa.py selftest failed:\n  - " + "\n  - ".join(failures))


def audit_compile_commands(build_dir: Path, *, allow_relaxed_simd: bool = False) -> Tuple[List[Path], List[str]]:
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
        raw_tokens = entry.get("arguments") or shlex.split(entry.get("command", ""))
        tokens, rsp_errs = _expand_response_files(raw_tokens, bdir)
        errors.extend(f"{f}: {e}" for e in rsp_errs)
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
        # P2A-P1-27: forbid -march=native / -mcpu=native on ANY TU!
        native_flags = [t for t in tokens if t.lower() in ("-march=native", "-mcpu=native")]
        if native_flags:
            errors.append(f"{f}: forbidden host-dependent flag {native_flags} (breaks per-TU ISA isolation)")
        f_norm = f.replace("\\", "/")
        if "/kernels/" not in f_norm or f_norm.endswith("/wh3_kernels_scalar.cpp"):
            bad_isa_flags = [
                t
                for t in tokens
                if t.startswith(("-mavx", "-msse3", "-mssse3", "-msse4", "-mgfni", "-mpclmul", "-mvpclmul", "-mpopcnt", "-mbmi", "-madx", "-msimd128", "-mrelaxed-simd"))
                or (
                    t.startswith("-march=")
                    and any(ext in t.lower() for ext in ("+sve", "+sha3", "+crypto", "+fp16", "+dotprod", "+lse", "+bf16", "+i8mm"))
                )
            ]
            if bad_isa_flags:
                errors.append(f"{f}: forbidden SIMD compiler flags on baseline TU: {bad_isa_flags}")
        if not allow_relaxed_simd:
            rel_flags = [t for t in tokens if t.startswith("-mrelaxed-simd")]
            if rel_flags:
                errors.append(f"{f}: forbidden -mrelaxed-simd flag without --allow-wasm-relaxed-simd: {rel_flags}")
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
    hooks_off: bool = False,
    allow_relaxed_simd: bool = False,
) -> Tuple[int, List[str]]:
    errors: List[str] = []
    if max_pencil_vpclmul < 0:
        return 0, [f"Refusing negative --max-pencil-vpclmul={max_pencil_vpclmul} (must be >= 0)"]

    v3_root = build_dir / "codec" / "v3"
    search_root = v3_root if v3_root.exists() else build_dir
    discovered = {p.resolve() for pattern in ("*wh3_*.cpp.o", "*wh3_*.cpp.obj", "wh3_isa_neon*.o")
                  for p in search_root.rglob(pattern)}

    for exp in expected_objs:
        if not exp.exists():
            errors.append(f"Missing compiled object {exp} listed in compile_commands.json (partial build?)")
        else:
            discovered.add(exp.resolve())

    v3_objs = sorted(discovered)
    if not v3_objs:
        return 0, [f"No wh3_*.cpp.o object files found under {build_dir}"]

    objdump_hdr_bin = pick_tool("llvm-objdump-20", "llvm-objdump", "objdump", "aarch64-linux-gnu-objdump")
    for obj in v3_objs:
        name = obj.name
        if hooks_off:
            nm = pick_tool("llvm-nm-20", "llvm-nm", "nm", "aarch64-linux-gnu-nm")
            symbols = subprocess.run([nm, "-C", str(obj)], check=True, capture_output=True, text=True)
            if "wh3_test_hooks" in symbols.stdout or "TestHooks" in symbols.stdout:
                errors.append(f"{obj}: test hooks present in production build")
        if name in ("wh3_kernels_neon_sha3.cpp.o", "wh3_kernels_neon_sha3.cpp.obj",
                    "wh3_isa_neon_sha3.o"):
            errors.extend(audit_arm64_neon_obj(obj, allow_pmull64=True, allow_sha3=True))
            continue
        if "neon_pmull" in name:
            errors.extend(audit_arm64_neon_obj(obj, check_q_spills=True, allow_pmull64=True))
            continue
        if "neon" in name:
            errors.extend(audit_arm64_neon_obj(obj, check_q_spills=True, allow_pmull64=False))
            continue

        if obj.read_bytes()[:4] == b"\x00asm":
            is_wasm_simd = "wasm_simd128" in name.lower()
            errors.extend(
                audit_wasm_obj(
                    obj,
                    require_simd_ops=is_wasm_simd,
                    require_swizzle=is_wasm_simd,
                    is_linked_module=False,
                    allow_relaxed_simd=(allow_relaxed_simd and is_wasm_simd),
                )
            )
            continue

        obj_hdr = subprocess.run([objdump_hdr_bin, "-h", str(obj)], check=True, capture_output=True, text=True)
        hdr_low = obj_hdr.stdout.lower()
        is_arm64_obj = any(k in hdr_low for k in ("aarch64", "arm64"))
        if is_arm64_obj:
            # P2A-P1-28: Enable Q-spill checks on ALL ARM64 objects (including baseline core TUs)!
            errors.extend(audit_arm64_neon_obj(obj, check_q_spills=True))
            continue

        is_arm32_obj = any(k in hdr_low for k in ("elf32-littlearm", "elf32-arm"))
        if is_arm32_obj:
            errors.extend(audit_obj_hygiene(obj, use_llvm=True))
            mnemonics, _, _ = disassemble_obj(obj, use_llvm=True)
            if not mnemonics:
                errors.append(f"{obj}: 32-bit ARM disassembly produced 0 instructions")
            bad_undef = next((m for m in mnemonics if m.lower() in ("(bad)", "<unknown>")), None)
            if bad_undef:
                errors.append(f"{obj}: invalid/undefined 32-bit ARM instruction '{bad_undef}'")
            continue

        is_x86_64 = any(k in hdr_low for k in ("x86-64", "x86_64", "amd64"))
        errors.extend(audit_obj_hygiene(obj))
        mnemonics, asm, fn_mnemonics = disassemble_obj(obj)
        parsed_funcs = parse_x86_objdump_funcs(obj)
        is_avx512_tu = ("avx512" in name)
        errors.extend(
            check_x86_tu_isa_rules(
                str(obj),
                name,
                mnemonics,
                asm,
                fn_mnemonics,
                parsed_funcs,
                is_x86_64=is_x86_64,
                max_pencil_vpclmul=max_pencil_vpclmul,
                require_hot_funcs=is_avx512_tu,
            )
        )
    return len(v3_objs), errors


def parse_expected_map_symbols(map_path: Path) -> Set[str]:
    text = map_path.read_text(encoding="utf-8")
    cleaned = "\n".join(line.split("#", 1)[0] for line in text.splitlines())
    blocks = re.findall(r"([A-Za-z0-9_.]+)\s*\{([^}]*)\}\s*([A-Za-z0-9_.]*)\s*;", cleaned, re.S)
    if len(blocks) != 1 or blocks[0][0] != "WIREHAIR_3.0" or blocks[0][2] != "":
        raise RuntimeError(f"Expected single unchained WIREHAIR_3.0 version block in {map_path}")
    blk = blocks[0][1]
    if "local:" not in blk or "*;" not in blk:
        raise RuntimeError(f"Missing local: *; catch-all in {map_path}")
    out: Set[str] = set()
    for raw in blk.splitlines():
        s = raw.strip()
        if not s or s in ("global:", "local:", "*;"):
            continue
        if s.endswith(";"):
            name = s[:-1].strip()
            if name and name != "*":
                out.add(name)
    return out


def parse_header_v3_exports(header_path: Path) -> Set[str]:
    text = header_path.read_text(encoding="utf-8")
    text = re.sub(r"/\*.*?\*/", "", text, flags=re.S)
    text = re.sub(r"//[^\n]*", "", text)
    syms = re.findall(r"\bWIREHAIR_V3_EXPORT\b[^;{}]*?\b(wirehair_v3_[A-Za-z0-9_]+)\s*\(", text, flags=re.S)
    return set(syms)


def audit_shared_lib(so_path: Path, expected_v3_count: Optional[int] = 26) -> Tuple[int, List[str]]:
    errors: List[str] = []
    if not so_path.exists():
        return 0, [f"Shared library {so_path} does not exist"]
    map_path = REPO_ROOT / "abi" / "wirehair.map"
    hdr_path = REPO_ROOT / "include" / "wirehair" / "wirehair_v3.h"
    if not map_path.is_file():
        return 0, [f"Missing version map {map_path}"]
    if not hdr_path.is_file():
        return 0, [f"Missing public V3 header {hdr_path}"]

    try:
        exp_v3 = parse_expected_map_symbols(map_path)
    except RuntimeError as exc:
        return 0, [str(exc)]
    if exp_v3 != FROZEN_WIREHAIR_3_0_EXPORTS:
        errors.append(
            f"{map_path}: WIREHAIR_3.0 manifest drift vs frozen 26-symbol ABI! "
            f"missing={sorted(FROZEN_WIREHAIR_3_0_EXPORTS - exp_v3)}, "
            f"extra={sorted(exp_v3 - FROZEN_WIREHAIR_3_0_EXPORTS)}"
        )
    if expected_v3_count is not None and len(exp_v3) != expected_v3_count:
        errors.append(f"{map_path}: expected {expected_v3_count} WIREHAIR_3.0 symbols, got {len(exp_v3)}")

    hdr_v3 = parse_header_v3_exports(hdr_path)
    if hdr_v3 != FROZEN_WIREHAIR_3_0_EXPORTS:
        errors.append(
            f"{hdr_path}: WIREHAIR_3.0 header drift vs frozen 26-symbol ABI: "
            f"missing={sorted(FROZEN_WIREHAIR_3_0_EXPORTS - hdr_v3)}, "
            f"extra={sorted(hdr_v3 - FROZEN_WIREHAIR_3_0_EXPORTS)}"
        )

    raw_magic = so_path.read_bytes()[:4]
    is_macho = raw_magic in (b"\xcf\xfa\xed\xfe", b"\xfe\xed\xfa\xcf", b"\xca\xfe\xba\xbe")
    if is_macho:
        nm_bin = pick_tool("llvm-nm-20", "llvm-nm", "nm", "aarch64-linux-gnu-nm")
        res = subprocess.run([nm_bin, "-gU", str(so_path)], check=True, capture_output=True, text=True)
        got_all, mo_errs = parse_macho_nm_exports(res.stdout)
        errors.extend(f"{so_path}: {e}" for e in mo_errs)
        if got_all != FROZEN_WIREHAIR_3_0_EXPORTS:
            errors.append(
                f"{so_path}: Mach-O export mismatch: missing={sorted(FROZEN_WIREHAIR_3_0_EXPORTS - got_all)}, "
                f"extra={sorted(got_all - FROZEN_WIREHAIR_3_0_EXPORTS)}"
            )
        return len(FROZEN_WIREHAIR_3_0_EXPORTS), errors

    res = subprocess.run(
        [pick_tool("nm", "llvm-nm-20", "llvm-nm", "aarch64-linux-gnu-nm"), "-D", "--defined-only", "--extern-only", "--format=posix", str(so_path)],
        check=True,
        capture_output=True,
        text=True,
    )
    got_v3: Set[str] = set()
    other: List[str] = []
    for raw in res.stdout.splitlines():
        line = raw.strip()
        if not line:
            continue
        parts = line.split()
        tok = parts[0]
        sym_type = parts[1] if len(parts) >= 2 else "?"
        if tok in ("WIREHAIR_3.0", "WIREHAIR_3.0@@WIREHAIR_3.0"):
            if sym_type != "A":
                errors.append(f"{so_path}: version marker '{tok}' has non-A type '{sym_type}'")
            continue
        if sym_type not in ("T", "i", "W"):
            errors.append(f"{so_path}: exported symbol '{tok}' has non-function type '{sym_type}'")
        if tok.endswith("@@WIREHAIR_3.0"):
            got_v3.add(tok[: -len("@@WIREHAIR_3.0")])
        else:
            other.append(tok)
    if got_v3 != FROZEN_WIREHAIR_3_0_EXPORTS:
        errors.append(
            f"{so_path}: WIREHAIR_3.0 symbol set mismatch: missing={sorted(FROZEN_WIREHAIR_3_0_EXPORTS - got_v3)}, extra={sorted(got_v3 - FROZEN_WIREHAIR_3_0_EXPORTS)}"
        )
    if other:
        errors.append(f"{so_path}: unexpected unversioned/foreign exports: {other}")
    return len(FROZEN_WIREHAIR_3_0_EXPORTS), errors


def main() -> int:
    run_parser_selftest()

    ap = argparse.ArgumentParser()
    ap.add_argument("--build-dir", default=None, type=Path)
    ap.add_argument("--shared-lib", default=None, type=Path)
    ap.add_argument("--require-shared", action="store_true")
    ap.add_argument("--hooks-off", action="store_true", help="Require production objects without test hooks")
    ap.add_argument("--expected-v3-exports", default=26, type=int)
    ap.add_argument("--max-pencil-vpclmul", default=2, type=int)
    ap.add_argument("--arm64-obj", action="append", default=[], type=Path)
    ap.add_argument("--arm64-pmull-obj", action="append", default=[], type=Path)
    ap.add_argument("--arm64-baseline-obj", action="append", default=[], type=Path)
    ap.add_argument("--wasm-obj", action="append", default=[], type=Path)
    ap.add_argument("--wasm-baseline-obj", action="append", default=[], type=Path)
    ap.add_argument("--wasm-module", action="append", default=[], type=Path)
    ap.add_argument("--wasm-scalar-module", action="append", default=[], type=Path)
    ap.add_argument("--allow-wasm-relaxed-simd", action="store_true", help="Allow opt-in WASM Relaxed-SIMD opcodes in SIMD128 kernel TU")
    ap.add_argument("--selftest-only", action="store_true")
    args = ap.parse_args()

    if args.selftest_only:
        print(
            "PASS: audit_isa.py GNU+LLVM x86/ARM64 parser, EVEX/AVX-512VL/opmask, "
            "ZMM/Q spill (incl. call-loops/stnp/baseline-ARM), BUG-05/C-BUG-04 krylov+outlined vpclmulqdq, "
            "pure-binary GFNI, @rsp/-march=native & frozen 26-symbol WIREHAIR_3.0 ELF/Mach-O ABI self-tests passed."
        )
        return 0

    if args.max_pencil_vpclmul < 0:
        print(f"ERROR: refusing negative --max-pencil-vpclmul={args.max_pencil_vpclmul}", file=sys.stderr)
        return 1

    if (args.build_dir is None and not args.arm64_obj and not args.arm64_pmull_obj and not args.arm64_baseline_obj and not args.wasm_obj and not args.wasm_baseline_obj and not args.wasm_module and not args.wasm_scalar_module and args.shared_lib is None):
        ap.error("must specify --build-dir, --shared-lib, --arm64-obj, --arm64-pmull-obj, and/or --arm64-baseline-obj")

    errs: List[str] = []
    n_objs = 0
    verified_cc = False
    verified_shared = False
    n_v3 = 0

    if args.build_dir is not None:
        exp_objs, cc_errs = audit_compile_commands(args.build_dir, allow_relaxed_simd=args.allow_wasm_relaxed_simd)
        errs.extend(cc_errs)
        verified_cc = (not cc_errs)
        n_b, obj_errs = audit_objects(args.build_dir, exp_objs, max_pencil_vpclmul=args.max_pencil_vpclmul, hooks_off=args.hooks_off, allow_relaxed_simd=args.allow_wasm_relaxed_simd)
        n_objs += n_b
        errs.extend(obj_errs)

        so = args.shared_lib
        if so is not None:
            if not so.exists():
                errs.append(f"Explicit --shared-lib {so} does not exist")
            else:
                n_v3, s_errs = audit_shared_lib(so, args.expected_v3_exports)
                errs.extend(s_errs)
                verified_shared = True
        else:
            cands = [
                p for p in (
                    list(sorted(args.build_dir.glob("libwirehair.so*")))
                    + list(sorted(args.build_dir.glob("libwirehair*.dylib")))
                )
                if p.is_file() or p.is_symlink()
            ]
            if cands:
                n_v3, s_errs = audit_shared_lib(cands[0], args.expected_v3_exports)
                errs.extend(s_errs)
                verified_shared = True
            elif args.require_shared:
                errs.append(f"--require-shared specified, but no libwirehair.so* / .dylib found in {args.build_dir}")
    elif args.shared_lib is not None:
        if not args.shared_lib.exists():
            errs.append(f"Explicit --shared-lib {args.shared_lib} does not exist")
        else:
            n_v3, s_errs = audit_shared_lib(args.shared_lib, args.expected_v3_exports)
            errs.extend(s_errs)
            verified_shared = True

    for arm_obj in args.arm64_obj:
        n_objs += 1
        errs.extend(audit_arm64_neon_obj(arm_obj, check_q_spills=True, allow_pmull64=False))

    for arm_pmull_obj in args.arm64_pmull_obj:
        n_objs += 1
        errs.extend(audit_arm64_neon_obj(arm_pmull_obj, check_q_spills=True, allow_pmull64=True))

    # P2A-P1-28: baseline ARM64 objects ALSO enforce Q-spill checks (no silent bypass)!
    for arm_base_obj in args.arm64_baseline_obj:
        n_objs += 1
        errs.extend(audit_arm64_neon_obj(arm_base_obj, check_q_spills=True))

    for wasm_obj in args.wasm_obj:
        n_objs += 1
        errs.extend(audit_wasm_obj(wasm_obj, require_simd_ops=True, require_swizzle=True, is_linked_module=(wasm_obj.suffix == ".wasm"), expected_v3_count=args.expected_v3_exports, allow_relaxed_simd=args.allow_wasm_relaxed_simd))

    for wasm_base in args.wasm_baseline_obj:
        n_objs += 1
        errs.extend(audit_wasm_obj(wasm_base, require_simd_ops=False, require_swizzle=False, is_linked_module=(wasm_base.suffix == ".wasm"), expected_v3_count=args.expected_v3_exports))

    for wasm_mod in args.wasm_module:
        n_objs += 1
        errs.extend(audit_wasm_obj(wasm_mod, require_simd_ops=True, require_swizzle=True, is_linked_module=True, expected_v3_count=args.expected_v3_exports, allow_relaxed_simd=args.allow_wasm_relaxed_simd))

    for wasm_smod in args.wasm_scalar_module:
        n_objs += 1
        errs.extend(audit_wasm_obj(wasm_smod, require_simd_ops=False, require_swizzle=False, is_linked_module=True, expected_v3_count=args.expected_v3_exports))

    if args.require_shared and not verified_shared:
        errs.append("--require-shared specified, but no shared library was audited")

    if errs:
        for e in errs:
            print(f"ERROR: {e}", file=sys.stderr)
        return 1

    parts: List[str] = []
    if n_objs > 0:
        parts.append(f"audited {n_objs} codec/v3 object(s) (0 ISA/EVEX/opmask leaks, 0 ZMM/Q spills, 0 GF8 GFNI, 0 .init_array/COMDAT/weak-FUNC)")
    if verified_cc:
        parts.append("compile_commands verified (C++20 -fno-exceptions -fno-rtti -fno-lto, 0 -march=native)")
    if verified_shared:
        parts.append(f"shared-lib ABI verified ({n_v3} WIREHAIR_3.0 exports)")
    elif args.build_dir is not None:
        parts.append("shared-lib ABI not checked (no shared lib present)")

    print("PASS: " + "; ".join(parts) + ".")
    return 0


if __name__ == "__main__":
    sys.exit(main())
