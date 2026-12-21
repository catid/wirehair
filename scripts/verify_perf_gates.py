#!/usr/bin/env python3
"""Fail-closed Performance Non-Regression, Source-Invariant & Stack Gate for Wirehair V3 (Pure-Binary BLOCK_PC).

Enforces every permanent anti-regression invariant from AGENTS.md, postmortem_wirehair_v3_regression.md,
and wh3_pass2_merged_plan.md:
  1. Single-Pass Strict CSV Integrity:
     - Rejects missing/duplicate header columns, extra/short rows, NaN/Inf, negative/zero V3 throughputs,
       threads > 63, malformed numerics, duplicate (isa, K, S, threads, loss_pct) keys, verified != 1,
       and hot_alloc != 0 (whenever the hot_alloc column is present or --require-hot-alloc is set).
  2. Incumbent Supremacy (K <= 60,000, S in {1408, 65536}, Loss in {10, 50, 99}):
     - Applicable 1T rows require ALL FOUR incumbent fields (v1_enc, v1_dec, v2_enc, v2_dec) strictly > 0.
     - Applicable MT rows ALWAYS pair strictly against the canonical paired 1T row incumbents (never
       allowing weaker local MT incumbent values to override the paired 1T baseline).
     - Enforces warm_enc >= max(v1_enc, v2_enc), cold_enc >= cold_inc_ratio * max(v1_enc, v2_enc)
       (0.90 default, 1.00 with --strict-cold-incumbent), try_dec >= max(v1_dec, v2_dec), and
       full_dec >= max(v1_dec, v2_dec).
     - MT (threads > 1, K >= 1,024, S >= 1,408): requires paired 1T row and mt_try_dec >= 1.50 * 1t_try_dec.
  3. Serval v2 BLOCK_PC Non-Regression Floor (S = 1,408 B, 1T, AVX512_GFNI):
     - Independently enforces warm_enc >= 0.90x BLOCK_PC enc AND try_dec >= 0.90x BLOCK_PC dec, plus
       frozen hard decode floors (incl. 3.60 GB/s at K=1024 L99 and K=4096 L50).
  4. Loss-Rate Cliff Detector (L10 -> L99):
     - Fails closed if either L10 or L99 partner is missing.
     - K >= 1,024: try_dec(L99) >= 0.70 * try_dec(L10) AND full_dec(L99) >= 0.70 * full_dec(L10).
     - K in {64, 256}: try_dec(L99) >= 0.70 * try_dec(L10) at S < 65,536, and >= 0.55 * try_dec(L10) at S >= 65,536.
     - K = 4,096, S = 1,408, 1T: warm_enc(L99) >= 0.75 * warm_enc(L10).
  5. Exact Integer 1T Zero-Copy Decoder RAM Gate (S >= 1,408 B, 1T):
     - Recomputes exact ratio = 1 + dec_arena_bytes / (K * S) from integer arena bytes, rejects CSV ratio
       tampering/drift > 0.0005, and enforces <= 1.0900x for K in [4,096..60,000] and <= 1.1000x for K > 60,000.
  6. Pinned Baseline Non-Regression Gate (--baseline-csv):
     - Under --strict-coverage, enforces all 96 required keys on BOTH candidate and baseline CSVs (exact >= 384
       primary metric comparisons). Rejects self-comparison (identical path or identical digest), NaN/Inf or
       loosened CLI thresholds, and missing --baseline-csv in --release-mode.
  7. Source Structural Audit (--check-source <repo_root>):
     - C++20 comment/string/raw-string/char/#if-0 stripper that PRESERVES inline-asm string literals.
     - Freezes exact 17/17 Wh3KernelTable slot manifest and verifies indirect production callers outside kernels/.
     - Zero GF(2^8) / GF(2^16) / GF(2^32) / Cauchy math in codec/v3/.
     - Zero sub-64B strip caps/clamps (including 48 B) on AVX-512 paths.
  8. Compiler Stack Usage Gate (--check-stack-dir <build_dir>):
     - Audits GCC/Clang -fstack-usage (.su) files under codec/v3/: reconciles against compile_commands.json
       (or requires >= 9 TUs), rejects empty files, negative sizes, VLA/dynamic/unbounded frames, any
       worker/kernel frame > 12,288 B, or any caller frame > 24,576 B.

Exits 0 ONLY when ALL enabled checks pass with 0 violations; exits non-zero otherwise.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import re
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, FrozenSet, List, Optional, Sequence, Set, Tuple

# Frozen ratchet-only release thresholds (Rule 4: never loosen without explicit user approval).
FROZEN_PC_RATIO = 0.90
FROZEN_MAX_CLIFF = 0.30
FROZEN_SMALL_K_65K_MIN_RATIO = 0.55
FROZEN_WARM_4K_MIN_RATIO = 0.75
FROZEN_MT_MIN_SPEEDUP = 1.50
FROZEN_COLD_INC_RATIO = 0.90
FROZEN_MAX_RAM_PC16 = 1.0900
FROZEN_MAX_RAM_PC32 = 1.1000
FROZEN_MAX_BASELINE_REGRESS = 0.05

# Verified same-host AMD Threadripper 9980X (AVX-512+GFNI, PGO OFF, S=1408 B, 1T)
# Serval v2 BLOCK_PC reference baselines from /home/catid/stream/results/serval_v2_benchmarks.csv:
#   (K, loss_bucket) -> (enc_gbs, dec_gbs)
SERVAL_BLOCK_PC_REF_1T_1408: Dict[Tuple[int, int], Tuple[float, float]] = {
    (1024, 10):  (4.5510, 4.3192),
    (1024, 50):  (4.5510, 4.3192),
    (1024, 99):  (4.2008, 4.0290),
    (4096, 10):  (4.1901, 3.9752),
    (4096, 50):  (4.1901, 3.9752),
    (4096, 99):  (3.8948, 3.6428),
    (16384, 10): (2.6544, 2.7371),
    (16384, 50): (2.6544, 2.7371),
    (16384, 99): (2.4038, 2.5975),
}

# Hard minimum 1T decode floors at S=1408 B on AVX512_GFNI (restored 3.60 GB/s at 1024 L99 & 4096 L50 — P2A-P0-02):
HARD_MIN_DEC_1T_1408: Dict[Tuple[int, int], float] = {
    (1024, 10):   3.60,
    (1024, 50):   3.60,
    (1024, 99):   3.60,
    (4096, 10):   3.60,
    (4096, 50):   3.60,
    (4096, 99):   3.28,
    (16384, 10):  2.20,
    (16384, 50):  2.20,
    (16384, 99):  2.20,
    (65536, 10):  1.20,
    (65536, 50):  1.20,
    (65536, 99):  1.20,
    (262144, 10): 0.80,
    (262144, 50): 0.80,
    (262144, 99): 0.80,
}

# Frozen exact 17-slot production Wh3KernelTable manifest (P2A-P0-11):
FROZEN_WH3_KERNEL_SLOTS: FrozenSet[str] = frozenset({
    "xor_row",
    "xor_row_copy",
    "gf64_mul_64",
    "gf64_xt_64",
    "siphash24_batch",
    "siphash24_counter_batch",
    "sample_pc_support_retry0_u16",
    "sample_pc_support_retry0_u32",
    "symbolic_f_and_h_u16",
    "symbolic_f_and_h_u32",
    "m4ri_rref",
    "reverse_tag_prop_96_u16",
    "reverse_tag_prop_96_u32",
    "solve_strip_64_u16",
    "solve_strip_64_u32",
    "emit_sparse_64_u16",
    "emit_sparse_64_u32",
})

# Frozen historical 1T AVX512_GFNI max(WH1, WH2) (inc_enc_gbs, inc_dec_gbs) floors
# captured verbatim from results/wh3_final_release_9980x.csv before legacy V1/V2
# source removal (plus conservative K=16,384 S=65,536 floors extended to K=60,000 S=65,536).
FROZEN_HISTORICAL_INCUMBENT_FLOORS_1T: Dict[Tuple[int, int, int], Tuple[float, float]] = {
    (64, 1408, 10): (3.620701, 1.413854),
    (64, 1408, 50): (3.383980, 2.108672),
    (64, 1408, 99): (3.434277, 1.282642),
    (64, 65536, 10): (3.681707, 1.573302),
    (64, 65536, 50): (3.303478, 1.526464),
    (64, 65536, 99): (3.036712, 1.444684),
    (256, 1408, 10): (4.322748, 1.981115),
    (256, 1408, 50): (3.835777, 1.830029),
    (256, 1408, 99): (2.852368, 1.768783),
    (256, 65536, 10): (3.348727, 1.432426),
    (256, 65536, 50): (2.800276, 1.381205),
    (256, 65536, 99): (2.613049, 1.395120),
    (1024, 1408, 10): (3.351906, 2.160037),
    (1024, 1408, 50): (2.622107, 1.923756),
    (1024, 1408, 99): (2.288744, 1.907241),
    (1024, 65536, 10): (1.871276, 1.262526),
    (1024, 65536, 50): (1.675969, 1.122141),
    (1024, 65536, 99): (1.434369, 1.033012),
    (4096, 1408, 10): (2.388378, 1.228967),
    (4096, 1408, 50): (2.151209, 1.750650),
    (4096, 1408, 99): (2.140900, 1.415348),
    (4096, 65536, 10): (1.800281, 1.237777),
    (4096, 65536, 50): (1.560871, 1.132072),
    (4096, 65536, 99): (1.385194, 1.038585),
    (16384, 1408, 10): (1.428133, 1.165645),
    (16384, 1408, 50): (1.385635, 1.076076),
    (16384, 1408, 99): (1.283916, 1.030036),
    (16384, 65536, 10): (1.813609, 1.242436),
    (16384, 65536, 50): (1.589708, 1.134887),
    (16384, 65536, 99): (1.381402, 1.021270),
    (60000, 1408, 10): (0.868774, 0.690165),
    (60000, 1408, 50): (0.779663, 0.608709),
    (60000, 1408, 99): (0.679837, 0.546980),
    (60000, 65536, 10): (1.813609, 1.242436),
    (60000, 65536, 50): (1.589708, 1.134887),
    (60000, 65536, 99): (1.381402, 1.021270),
}

REQUIRED_COLUMNS = (
    "isa",
    "K",
    "S",
    "loss_pct",
    "threads",
    "cold_enc_emit_gbs",
    "warm_enc_emit_gbs",
    "warm_prep_gbs",
    "emit_batch_gbs",
    "try_dec_gbs",
    "full_dec_gbs",
    "enc_arena_bytes",
    "dec_arena_bytes",
    "dec_ram_ratio",
    "extra_pkts_v3",
    "verified",
)

LEGACY_INCUMBENT_COLUMNS = (
    "v2_enc_emit_gbs",
    "v2_dec_gbs",
    "v1_enc_emit_gbs",
    "v1_dec_gbs",
)

RowKey = Tuple[str, int, int, int, int]  # (isa, K, S, threads, loss_pct)


def build_strict_coverage_keys() -> FrozenSet[RowKey]:
    keys: Set[RowKey] = set()
    for K in (64, 256, 1024, 4096, 16384, 60000, 65536, 262144):
        for thr in (1, 8):
            for loss in (10, 50, 99):
                keys.add(("AVX512_GFNI", K, 1408, thr, loss))
    for K in (1024, 4096, 16384, 60000, 65536, 262144):
        for loss in (10, 50, 99):
            keys.add(("AVX512_GFNI", K, 1408, 63, loss))
    for K in (64, 256, 1024, 4096, 16384):
        for thr in (1, 8):
            for loss in (10, 50, 99):
                keys.add(("AVX512_GFNI", K, 65536, thr, loss))
    return frozenset(keys)


REQUIRED_STRICT_KEYS: FrozenSet[RowKey] = build_strict_coverage_keys()


@dataclass(frozen=True)
class ParsedRow:
    line_no: int
    isa: str
    K: int
    S: int
    loss_pct: int
    threads: int
    cold_enc: float
    warm_enc: float
    warm_prep: float
    emit_batch: float
    try_dec: float
    full_dec: float
    v2_enc: float
    v2_dec: float
    v1_enc: float
    v1_dec: float
    enc_arena_bytes: int
    dec_arena_bytes: int
    dec_ram: float
    extra_pkts: int
    verified: int
    hot_alloc: Optional[int] = None
    has_incumbent_cols: bool = True

    @property
    def key(self) -> RowKey:
        return (self.isa, self.K, self.S, self.threads, self.loss_pct)

    @property
    def tag(self) -> str:
        return f"Row {self.line_no} ({self.isa} K={self.K} S={self.S} L{self.loss_pct} {self.threads}T)"


def _norm_isa(raw: str) -> str:
    return raw.strip().upper().replace("-", "_")


def _parse_int(row: Dict[str, str], key: str, *, lo: int, hi: Optional[int] = None) -> int:
    raw = row.get(key)
    if raw is None or not raw.strip():
        raise ValueError(f"blank integer field '{key}'")
    s = raw.strip()
    if not re.fullmatch(r"[+-]?\d+", s):
        raise ValueError(f"invalid integer '{s}' in '{key}'")
    val = int(s)
    if val < lo or (hi is not None and val > hi):
        raise ValueError(f"out-of-range '{key}'={val} (expected [{lo}..{hi if hi is not None else 'inf'}])")
    return val


def _parse_float(row: Dict[str, str], key: str, *, require_positive: bool = False) -> float:
    raw = row.get(key)
    if raw is None or not raw.strip():
        raise ValueError(f"blank float field '{key}'")
    val = float(raw.strip())
    if not math.isfinite(val):
        raise ValueError(f"non-finite float '{raw.strip()}' in '{key}'")
    if require_positive:
        if val <= 0.0:
            raise ValueError(f"non-positive '{key}'={val}")
    elif val < 0.0:
        raise ValueError(f"negative '{key}'={val}")
    return val


def load_and_parse_csv(
    text: str,
    *,
    require_hot_alloc_col: bool = False,
) -> Tuple[List[ParsedRow], Dict[RowKey, ParsedRow], List[str]]:
    """Fail-closed single-pass CSV parser rejecting NaN, Inf, negative/zero V3 metrics, malformed rows & duplicates."""
    errors: List[str] = []
    reader = csv.DictReader(io.StringIO(text))
    if reader.fieldnames is None:
        return [], {}, ["CSV is empty or missing header row"]
    if len(set(reader.fieldnames)) != len(reader.fieldnames):
        return [], {}, [f"CSV contains duplicate header column(s): {reader.fieldnames}"]
    missing = [c for c in REQUIRED_COLUMNS if c not in reader.fieldnames]
    if missing:
        return [], {}, [f"CSV missing required column(s): {missing}"]

    present_inc_cols = [c for c in LEGACY_INCUMBENT_COLUMNS if c in reader.fieldnames]
    if 0 < len(present_inc_cols) < len(LEGACY_INCUMBENT_COLUMNS):
        return [], {}, [
            f"CSV has partial legacy incumbent column(s) {present_inc_cols}; "
            f"expected either all 4 {list(LEGACY_INCUMBENT_COLUMNS)} or 0 (pure-V3 CSV)"
        ]
    has_incumbent_cols = (len(present_inc_cols) == len(LEGACY_INCUMBENT_COLUMNS))

    has_hot_alloc_col = "hot_alloc" in reader.fieldnames
    if require_hot_alloc_col and not has_hot_alloc_col:
        errors.append("CSV missing required 'hot_alloc' column (--require-hot-alloc)")

    parsed: List[ParsedRow] = []
    by_key: Dict[RowKey, ParsedRow] = {}
    saw_any_row = False

    for line_no, raw_row in enumerate(reader, start=2):
        if not any((v or "").strip() for v in raw_row.values() if isinstance(v, str)):
            continue
        saw_any_row = True
        if None in raw_row:
            errors.append(f"Row {line_no}: extra trailing CSV column(s): {raw_row[None]}")
            continue
        if (
            any(raw_row.get(c) is None for c in REQUIRED_COLUMNS)
            or (has_incumbent_cols and any(raw_row.get(c) is None for c in LEGACY_INCUMBENT_COLUMNS))
            or (has_hot_alloc_col and raw_row.get("hot_alloc") is None)
        ):
            errors.append(f"Row {line_no}: truncated CSV row (missing column values)")
            continue
        try:
            isa = _norm_isa(raw_row["isa"])
            if not isa:
                raise ValueError("empty isa")
            K = _parse_int(raw_row, "K", lo=2, hi=262144)
            S = _parse_int(raw_row, "S", lo=7)
            loss_pct = _parse_int(raw_row, "loss_pct", lo=0, hi=99)
            threads = _parse_int(raw_row, "threads", lo=1, hi=63)
            cold_enc = _parse_float(raw_row, "cold_enc_emit_gbs", require_positive=True)
            warm_enc = _parse_float(raw_row, "warm_enc_emit_gbs", require_positive=True)
            warm_prep = _parse_float(raw_row, "warm_prep_gbs", require_positive=True)
            emit_batch = _parse_float(raw_row, "emit_batch_gbs", require_positive=True)
            try_dec = _parse_float(raw_row, "try_dec_gbs", require_positive=True)
            full_dec = _parse_float(raw_row, "full_dec_gbs", require_positive=True)
            if has_incumbent_cols:
                v2_enc = _parse_float(raw_row, "v2_enc_emit_gbs", require_positive=False)
                v2_dec = _parse_float(raw_row, "v2_dec_gbs", require_positive=False)
                v1_enc = _parse_float(raw_row, "v1_enc_emit_gbs", require_positive=False)
                v1_dec = _parse_float(raw_row, "v1_dec_gbs", require_positive=False)
            else:
                v2_enc, v2_dec, v1_enc, v1_dec = 0.0, 0.0, 0.0, 0.0
            enc_arena_bytes = _parse_int(raw_row, "enc_arena_bytes", lo=1)
            dec_arena_bytes = _parse_int(raw_row, "dec_arena_bytes", lo=1)
            dec_ram = _parse_float(raw_row, "dec_ram_ratio", require_positive=True)
            extra_pkts = _parse_int(raw_row, "extra_pkts_v3", lo=0)
            verified = _parse_int(raw_row, "verified", lo=0, hi=1)
            hot_alloc = _parse_int(raw_row, "hot_alloc", lo=0) if has_hot_alloc_col else None
        except (KeyError, ValueError) as exc:
            errors.append(f"Row {line_no}: malformed CSV field: {exc}")
            continue

        prow = ParsedRow(
            line_no=line_no,
            isa=isa,
            K=K,
            S=S,
            loss_pct=loss_pct,
            threads=threads,
            cold_enc=cold_enc,
            warm_enc=warm_enc,
            warm_prep=warm_prep,
            emit_batch=emit_batch,
            try_dec=try_dec,
            full_dec=full_dec,
            v2_enc=v2_enc,
            v2_dec=v2_dec,
            v1_enc=v1_enc,
            v1_dec=v1_dec,
            enc_arena_bytes=enc_arena_bytes,
            dec_arena_bytes=dec_arena_bytes,
            dec_ram=dec_ram,
            extra_pkts=extra_pkts,
            verified=verified,
            hot_alloc=hot_alloc,
            has_incumbent_cols=has_incumbent_cols,
        )
        if prow.verified != 1:
            errors.append(f"{prow.tag}: verified={prow.verified} != 1")
        if prow.hot_alloc is not None and prow.hot_alloc != 0:
            errors.append(f"{prow.tag}: HOT-PATH ALLOCATION REGRESSION hot_alloc={prow.hot_alloc} != 0")
        if prow.key in by_key:
            errors.append(
                f"{prow.tag}: duplicate key {prow.key} (first seen at Row {by_key[prow.key].line_no})"
            )
            continue
        by_key[prow.key] = prow
        parsed.append(prow)

    if not saw_any_row or not parsed:
        errors.append("CSV contains 0 valid data rows")
    return parsed, by_key, errors


def _validate_gate_thresholds(
    *,
    pc_ratio: float,
    max_cliff: float,
    small_k_65k_min_ratio: float,
    warm_4k_min_ratio: float,
    mt_min_speedup: float,
    cold_inc_ratio: float,
    max_ram_pc16: Optional[float],
    max_ram_pc32: Optional[float],
    baseline_max_regress: float,
    allow_diagnostic_override: bool,
    release_mode: bool,
) -> List[str]:
    """Fail-closed validation of all gate thresholds (rejects NaN/Inf and Rule-4 ratchet loosening)."""
    errs: List[str] = []

    def chk_finite(name: str, val: float, lo: float, hi: float) -> bool:
        if not isinstance(val, (int, float)) or not math.isfinite(val):
            errs.append(f"Non-finite threshold '{name}'={val!r}")
            return False
        if val < lo or val > hi:
            errs.append(f"Out-of-range threshold '{name}'={val} (expected [{lo}, {hi}])")
            return False
        return True

    ok_pc = chk_finite("pc_ratio", pc_ratio, 0.01, 2.0)
    ok_cl = chk_finite("max_cliff", max_cliff, 0.0, 0.99)
    ok_sk = chk_finite("small_k_65k_min_ratio", small_k_65k_min_ratio, 0.01, 1.0)
    ok_w4 = chk_finite("warm_4k_min_ratio", warm_4k_min_ratio, 0.01, 1.0)
    ok_mt = chk_finite("mt_min_speedup", mt_min_speedup, 0.10, 64.0)
    ok_ci = chk_finite("cold_inc_ratio", cold_inc_ratio, 0.01, 2.0)
    ok_br = chk_finite("baseline_max_regress", baseline_max_regress, 0.0, 0.99)
    ok_r16 = True if max_ram_pc16 is None else chk_finite("max_ram_pc16", max_ram_pc16, 1.0, 4.0)
    ok_r32 = True if max_ram_pc32 is None else chk_finite("max_ram_pc32", max_ram_pc32, 1.0, 4.0)

    if release_mode:
        if allow_diagnostic_override:
            errs.append("--release-mode forbids --allow-diagnostic-override")
        if max_ram_pc16 is None or max_ram_pc32 is None:
            errs.append("--release-mode forbids --no-ram-gate")

    enforce_ratchet = release_mode or (not allow_diagnostic_override)
    if enforce_ratchet:
        if ok_pc and pc_ratio < FROZEN_PC_RATIO:
            errs.append(f"Refusing loosened pc_ratio={pc_ratio} < frozen {FROZEN_PC_RATIO}")
        if ok_cl and max_cliff > FROZEN_MAX_CLIFF:
            errs.append(f"Refusing loosened max_cliff={max_cliff} > frozen {FROZEN_MAX_CLIFF}")
        if ok_sk and small_k_65k_min_ratio < FROZEN_SMALL_K_65K_MIN_RATIO:
            errs.append(
                f"Refusing loosened small_k_65k_min_ratio={small_k_65k_min_ratio} < frozen {FROZEN_SMALL_K_65K_MIN_RATIO}"
            )
        if ok_w4 and warm_4k_min_ratio < FROZEN_WARM_4K_MIN_RATIO:
            errs.append(f"Refusing loosened warm_4k_min_ratio={warm_4k_min_ratio} < frozen {FROZEN_WARM_4K_MIN_RATIO}")
        if ok_mt and mt_min_speedup < FROZEN_MT_MIN_SPEEDUP:
            errs.append(f"Refusing loosened mt_min_speedup={mt_min_speedup} < frozen {FROZEN_MT_MIN_SPEEDUP}")
        if ok_ci and cold_inc_ratio < FROZEN_COLD_INC_RATIO:
            errs.append(f"Refusing loosened cold_inc_ratio={cold_inc_ratio} < frozen {FROZEN_COLD_INC_RATIO}")
        if ok_br and baseline_max_regress > FROZEN_MAX_BASELINE_REGRESS:
            errs.append(
                f"Refusing loosened baseline_max_regress={baseline_max_regress} > frozen {FROZEN_MAX_BASELINE_REGRESS}"
            )
        if ok_r16 and max_ram_pc16 is not None and max_ram_pc16 > FROZEN_MAX_RAM_PC16:
            errs.append(f"Refusing loosened max_ram_pc16={max_ram_pc16} > frozen {FROZEN_MAX_RAM_PC16}")
        if ok_r32 and max_ram_pc32 is not None and max_ram_pc32 > FROZEN_MAX_RAM_PC32:
            errs.append(f"Refusing loosened max_ram_pc32={max_ram_pc32} > frozen {FROZEN_MAX_RAM_PC32}")
    return errs


def check_csv_gates(
    rows: Sequence[ParsedRow],
    by_key: Dict[RowKey, ParsedRow],
    *,
    pc_ratio: float = FROZEN_PC_RATIO,
    max_cliff: float = FROZEN_MAX_CLIFF,
    small_k_65k_min_ratio: float = FROZEN_SMALL_K_65K_MIN_RATIO,
    warm_4k_min_ratio: float = FROZEN_WARM_4K_MIN_RATIO,
    mt_min_speedup: float = FROZEN_MT_MIN_SPEEDUP,
    cold_inc_ratio: float = FROZEN_COLD_INC_RATIO,
    max_ram_pc16: Optional[float] = FROZEN_MAX_RAM_PC16,
    max_ram_pc32: Optional[float] = FROZEN_MAX_RAM_PC32,
    strict_coverage: bool = False,
    baseline_by_key: Optional[Dict[RowKey, ParsedRow]] = None,
    baseline_max_regress: float = FROZEN_MAX_BASELINE_REGRESS,
    allow_diagnostic_override: bool = False,
    release_mode: bool = False,
    reject_self_baseline: bool = False,
) -> Tuple[List[str], List[str]]:
    """Return (errors, summaries)."""
    errors: List[str] = []
    notes: List[str] = []

    thresh_errs = _validate_gate_thresholds(
        pc_ratio=pc_ratio,
        max_cliff=max_cliff,
        small_k_65k_min_ratio=small_k_65k_min_ratio,
        warm_4k_min_ratio=warm_4k_min_ratio,
        mt_min_speedup=mt_min_speedup,
        cold_inc_ratio=cold_inc_ratio,
        max_ram_pc16=max_ram_pc16,
        max_ram_pc32=max_ram_pc32,
        baseline_max_regress=baseline_max_regress,
        allow_diagnostic_override=allow_diagnostic_override,
        release_mode=release_mode,
    )
    if thresh_errs:
        return thresh_errs, notes

    if release_mode:
        strict_coverage = True
        reject_self_baseline = True
        if baseline_by_key is None:
            errors.append("--release-mode requires --baseline-csv for full 384-metric pinned regression check")

    if not rows:
        return errors + ["Refusing to pass 0 benchmark rows"], notes

    # Build canonical 1T incumbent lookup (requiring ALL 4 incumbent fields positive on applicable 1T rows — P2A-P0-09!)
    incumbent_by_shape: Dict[Tuple[str, int, int, int], Tuple[float, float]] = {}
    for r in rows:
        if r.threads == 1 and r.K <= 60000 and r.loss_pct in (10, 50, 99) and r.S in (1408, 65536):
            if r.v1_enc > 0.0 and r.v1_dec > 0.0 and r.v2_enc > 0.0 and r.v2_dec > 0.0:
                incumbent_by_shape[(r.isa, r.K, r.S, r.loss_pct)] = (
                    max(r.v1_enc, r.v2_enc),
                    max(r.v1_dec, r.v2_dec),
                )

    # An ISA sweep can have L50 rows without WH1/WH2 measurements.
    # Only an all-zero tuple denotes unsupported loss. Partial data still fails.
    isa_sweep = len({r.isa for r in rows}) > 1
    checked_incumbent = 0
    checked_pc_floor = 0
    checked_mt = 0
    checked_ram = 0

    for r in rows:
        # 1a. Exact Integer 1T Zero-Copy Decoder RAM Gate (P2A-P2-25: recompute from dec_arena_bytes!)
        msg_bytes = r.K * r.S
        exact_dec_ram = 1.0 + (r.dec_arena_bytes / float(msg_bytes))
        if abs(r.dec_ram - exact_dec_ram) > 0.0005:
            errors.append(
                f"{r.tag}: CSV dec_ram_ratio={r.dec_ram:.6f}x disagrees with exact integer "
                f"1 + {r.dec_arena_bytes}/({r.K}*{r.S})={exact_dec_ram:.6f}x"
            )
        if r.threads == 1 and r.S >= 1408 and r.K >= 4096:
            ram_cap = max_ram_pc16 if r.K <= 60000 else max_ram_pc32
            if ram_cap is not None:
                checked_ram += 1
                # Check both exact integer arithmetic (avoiding 4-decimal rounding concealment) and reported float:
                cap_excess_num = int(round((ram_cap - 1.0) * 1_000_000.0))
                exceeds_exact = (r.dec_arena_bytes * 1_000_000) > (cap_excess_num * msg_bytes)
                if exceeds_exact or exact_dec_ram > ram_cap or r.dec_ram > ram_cap:
                    errors.append(
                        f"{r.tag}: 1T ZERO-COPY RAM REGRESSION exact_dec_ram={exact_dec_ram:.6f}x "
                        f"(csv={r.dec_ram:.4f}x, dec_arena={r.dec_arena_bytes} B) > {ram_cap:.4f}x"
                    )

        # 1b. Incumbent Supremacy Gate (K <= 60,000, loss in {10, 50, 99}, S in {1408, 65536})
        if r.K <= 60000 and r.loss_pct in (10, 50, 99) and r.S in (1408, 65536):
            unsupported_l50 = (isa_sweep and r.loss_pct == 50 and r.threads == 1 and
                               r.v1_enc == r.v1_dec == r.v2_enc == r.v2_dec == 0.0)
            if not r.has_incumbent_cols or unsupported_l50:
                # Pure-V3 CSV: enforce frozen historical 1T max(WH1, WH2) floors on AVX512_GFNI (1T & MT).
                if r.isa == "AVX512_GFNI":
                    frozen_inc = FROZEN_HISTORICAL_INCUMBENT_FLOORS_1T.get((r.K, r.S, r.loss_pct))
                    if frozen_inc is None:
                        errors.append(
                            f"{r.tag}: missing frozen historical incumbent floor for pure-V3 cell "
                            f"(K={r.K}, S={r.S}, L{r.loss_pct})"
                        )
                        inc_enc, inc_dec = 0.0, 0.0
                    else:
                        inc_enc, inc_dec = frozen_inc
                else:
                    inc_enc, inc_dec = 0.0, 0.0
            elif r.threads == 1:
                all_four_pos = (r.v1_enc > 0.0 and r.v1_dec > 0.0 and r.v2_enc > 0.0 and r.v2_dec > 0.0)
                any_pos = (r.v1_enc > 0.0 or r.v1_dec > 0.0 or r.v2_enc > 0.0 or r.v2_dec > 0.0)
                if (not all_four_pos) and (r.isa == "AVX512_GFNI" or any_pos):
                    errors.append(
                        f"{r.tag}: incomplete/missing WH1/WH2 incumbent baselines "
                        f"(v1={r.v1_enc:.3f}/{r.v1_dec:.3f}, v2={r.v2_enc:.3f}/{r.v2_dec:.3f}; all 4 must be > 0)"
                    )
                    inc_enc, inc_dec = 0.0, 0.0
                elif all_four_pos:
                    inc_enc = max(r.v1_enc, r.v2_enc)
                    inc_dec = max(r.v1_dec, r.v2_dec)
                else:
                    inc_enc, inc_dec = 0.0, 0.0
            else:
                # P2A-P0-09: MT rows ALWAYS pair strictly against canonical paired 1T incumbents!
                base_inc = incumbent_by_shape.get((r.isa, r.K, r.S, r.loss_pct))
                if base_inc is None:
                    if r.isa == "AVX512_GFNI":
                        errors.append(f"{r.tag}: missing paired 1T WH1/WH2 incumbent baselines for MT cell")
                    inc_enc, inc_dec = 0.0, 0.0
                else:
                    inc_enc, inc_dec = base_inc

            if inc_enc > 0.0 and inc_dec > 0.0:
                checked_incumbent += 1
                if r.warm_enc < inc_enc:
                    errors.append(
                        f"{r.tag}: INCUMBENT WARM ENC REGRESSION warm_enc={r.warm_enc:.4f} GB/s "
                        f"< max(WH1,WH2)={inc_enc:.4f} GB/s"
                    )
                cold_floor = cold_inc_ratio * inc_enc
                if r.cold_enc < cold_floor:
                    errors.append(
                        f"{r.tag}: INCUMBENT COLD ENC REGRESSION cold_enc={r.cold_enc:.4f} GB/s "
                        f"< {cold_inc_ratio:.2f}x max(WH1,WH2) ({cold_floor:.4f} GB/s)"
                    )
                if r.try_dec < inc_dec:
                    errors.append(
                        f"{r.tag}: INCUMBENT TRY_DEC REGRESSION try_dec={r.try_dec:.4f} GB/s "
                        f"< max(WH1,WH2)={inc_dec:.4f} GB/s"
                    )
                if r.full_dec < inc_dec:
                    errors.append(
                        f"{r.tag}: INCUMBENT FULL_DEC REGRESSION full_dec={r.full_dec:.4f} GB/s "
                        f"< max(WH1,WH2)={inc_dec:.4f} GB/s"
                    )

        # 1c. Serval BLOCK_PC Non-Regression Floor (S = 1408, 1T, AVX512_GFNI) — checks warm_enc directly!
        if r.isa == "AVX512_GFNI" and r.threads == 1 and r.S == 1408:
            ref = SERVAL_BLOCK_PC_REF_1T_1408.get((r.K, r.loss_pct))
            if ref is not None:
                checked_pc_floor += 1
                ref_enc, ref_dec = ref
                enc_floor = pc_ratio * ref_enc
                dec_floor = pc_ratio * ref_dec
                if r.warm_enc < enc_floor:
                    errors.append(
                        f"{r.tag}: BLOCK_PC WARM ENC FLOOR REGRESSION warm_enc={r.warm_enc:.4f} GB/s "
                        f"< {pc_ratio:.2f}x BLOCK_PC ({enc_floor:.4f} GB/s, ref={ref_enc:.4f})"
                    )
                if r.try_dec < dec_floor:
                    errors.append(
                        f"{r.tag}: BLOCK_PC DEC FLOOR REGRESSION try_dec={r.try_dec:.4f} GB/s "
                        f"< {pc_ratio:.2f}x BLOCK_PC ({dec_floor:.4f} GB/s, ref={ref_dec:.4f})"
                    )
            hard_dec = HARD_MIN_DEC_1T_1408.get((r.K, r.loss_pct))
            if hard_dec is not None:
                if ref is None:
                    checked_pc_floor += 1
                if r.try_dec < hard_dec:
                    errors.append(
                        f"{r.tag}: HARD DEC FLOOR REGRESSION try_dec={r.try_dec:.4f} GB/s < floor {hard_dec:.4f} GB/s"
                    )

        # 1d. Multi-thread scaling gate (threads > 1 vs 1T for K >= 1024, S >= 1408) — FAIL CLOSED if 1T missing!
        if r.threads > 1 and r.K >= 1024 and r.S >= 1408:
            row_1t = by_key.get((r.isa, r.K, r.S, 1, r.loss_pct))
            if row_1t is None:
                errors.append(f"{r.tag}: missing paired 1T row for MT scaling check")
            else:
                checked_mt += 1
                if r.try_dec < mt_min_speedup * row_1t.try_dec:
                    errors.append(
                        f"{r.tag}: MT SCALING REGRESSION try_dec={r.try_dec:.4f} GB/s "
                        f"< {mt_min_speedup:.2f}x 1T ({mt_min_speedup * row_1t.try_dec:.4f} GB/s, 1T={row_1t.try_dec:.4f})"
                    )

    # 2. Loss-Rate Cliff Detector (L10 -> L99) — covers ALL K (incl. K=64/256 & full_dec at K>=1024, P2A-P0-06)!
    checked_cliffs = 0
    seen_groups = sorted({(r.isa, r.K, r.S, r.threads) for r in rows})
    for isa, K, S, thr in seen_groups:
        r10 = by_key.get((isa, K, S, thr, 10))
        r99 = by_key.get((isa, K, S, thr, 99))
        if (r10 is None) != (r99 is None):
            missing_l = 99 if r99 is None else 10
            errors.append(
                f"({isa} K={K} S={S} {thr}T): missing L{missing_l} partner for L10->L99 cliff check"
            )
            continue
        if r10 is None or r99 is None:
            continue
        checked_cliffs += 1
        min_ratio = 1.0 - max_cliff
        if K >= 1024:
            if r99.try_dec < min_ratio * r10.try_dec:
                drop_pct = (1.0 - (r99.try_dec / r10.try_dec)) * 100.0
                errors.append(
                    f"({isa} K={K} S={S} {thr}T): L10->L99 DECODE CLIFF {r10.try_dec:.4f} -> {r99.try_dec:.4f} GB/s "
                    f"(-{drop_pct:.1f}% > {max_cliff * 100.0:.0f}% limit)"
                )
            if r99.full_dec < min_ratio * r10.full_dec:
                drop_pct = (1.0 - (r99.full_dec / r10.full_dec)) * 100.0
                errors.append(
                    f"({isa} K={K} S={S} {thr}T): L10->L99 FULL_DEC CLIFF {r10.full_dec:.4f} -> {r99.full_dec:.4f} GB/s "
                    f"(-{drop_pct:.1f}% > {max_cliff * 100.0:.0f}% limit)"
                )
        else:
            small_min = min_ratio if S < 65536 else small_k_65k_min_ratio
            if r99.try_dec < small_min * r10.try_dec:
                ratio = r99.try_dec / r10.try_dec
                errors.append(
                    f"({isa} K={K} S={S} {thr}T): L10->L99 SMALL-K DECODE CLIFF {r10.try_dec:.4f} -> {r99.try_dec:.4f} GB/s "
                    f"(ratio={ratio:.4f} < {small_min:.2f} limit)"
                )
        # BUG-10: 4K 1T S=1408 WarmE L99/L10 >= 0.75
        if isa == "AVX512_GFNI" and K == 4096 and S == 1408 and thr == 1:
            if r99.warm_enc < warm_4k_min_ratio * r10.warm_enc:
                ratio = r99.warm_enc / r10.warm_enc
                errors.append(
                    f"({isa} K=4096 S=1408 1T): BUG-10 4K WARM ENC L99/L10 CLIFF "
                    f"{r10.warm_enc:.4f} -> {r99.warm_enc:.4f} GB/s (ratio={ratio:.4f} < {warm_4k_min_ratio:.2f})"
                )

    # 3. Mandatory Full Matrix Coverage (--strict-coverage) on BOTH candidate AND baseline CSVs (P2A-P0-07)!
    if strict_coverage:
        for req_key in sorted(REQUIRED_STRICT_KEYS):
            isa_r, K_r, S_r, thr_r, loss_r = req_key
            if req_key not in by_key:
                errors.append(
                    f"Strict coverage (candidate): missing required row ({isa_r}, K={K_r}, S={S_r}, {thr_r}T, L{loss_r})"
                )
            if baseline_by_key is not None and req_key not in baseline_by_key:
                errors.append(
                    f"Strict coverage (baseline): missing required row ({isa_r}, K={K_r}, S={S_r}, {thr_r}T, L{loss_r})"
                )

    # 4. Pinned Baseline CSV <= 5% Non-Regression Check (--baseline-csv)
    checked_baseline = 0
    checked_baseline_metrics = 0
    if baseline_by_key is not None:
        if not baseline_by_key:
            errors.append("Pinned baseline CSV contains 0 rows (refusing 0-comparison pass)")
        else:
            all_identical = True
            min_keep = 1.0 - baseline_max_regress
            for key, brow in sorted(baseline_by_key.items()):
                crow = by_key.get(key)
                if crow is None:
                    errors.append(f"Pinned baseline row missing/deleted from candidate CSV: {key}")
                    all_identical = False
                    continue
                checked_baseline += 1
                for mname, bval, cval in (
                    ("cold_enc", brow.cold_enc, crow.cold_enc),
                    ("warm_enc", brow.warm_enc, crow.warm_enc),
                    ("try_dec", brow.try_dec, crow.try_dec),
                    ("full_dec", brow.full_dec, crow.full_dec),
                ):
                    checked_baseline_metrics += 1
                    if cval != bval:
                        all_identical = False
                    if cval < min_keep * bval:
                        drop = (1.0 - (cval / bval)) * 100.0
                        errors.append(
                            f"{crow.tag}: PINNED BASELINE REGRESSION {mname}={cval:.4f} GB/s "
                            f"< {min_keep:.2f}x baseline ({min_keep * bval:.4f} GB/s, base={bval:.4f}, -{drop:.2f}%)"
                        )
            if reject_self_baseline and checked_baseline > 0 and all_identical and len(baseline_by_key) == len(by_key):
                errors.append(
                    "Refusing self-comparison: candidate and baseline CSV have bit-identical metrics across all rows"
                )
            if strict_coverage and checked_baseline_metrics < len(REQUIRED_STRICT_KEYS) * 4:
                errors.append(
                    f"Strict baseline coverage shortfall: checked {checked_baseline_metrics} primary metrics "
                    f"< required {len(REQUIRED_STRICT_KEYS) * 4}"
                )

    notes.append(
        f"Checked {len(rows)} CSV row(s): incumbent_cells={checked_incumbent}, "
        f"block_pc_floor_cells={checked_pc_floor}, mt_scaling_cells={checked_mt}, "
        f"l10_l99_cliff_pairs={checked_cliffs}, ram_cells={checked_ram}, "
        f"baseline_cells={checked_baseline} ({checked_baseline_metrics} metrics)."
    )
    return errors, notes


def strip_cpp20_for_audit(text: str) -> str:
    """Strip C++20 comments, non-asm string/char/raw-string literals, and dead `#if 0` / `#if false` blocks.
    Preserves inline-asm string literals (`asm(...)` / `__asm__(...)`) so forbidden opcodes in inline asm are audited!"""
    src = text.replace("\\\r\n", "").replace("\\\n", "")
    out: List[str] = []
    i = 0
    n = len(src)
    raw_prefix_re = re.compile(r"(?:u8|u|U|L)?R\"([^\s()\\]{0,16})\(")
    asm_kw_re = re.compile(r"(?:^|[^A-Za-z0-9_])(?:__asm__|__asm|asm)\s*(?:volatile|__volatile__|inline|goto)?\s*$")
    asm_paren_depth = 0
    in_asm_block = False

    while i < n:
        ch = src[i]
        # Line comment
        if ch == "/" and i + 1 < n and src[i + 1] == "/":
            nl = src.find("\n", i + 2)
            if nl == -1:
                break
            out.append("\n")
            i = nl + 1
            continue
        # Block comment
        if ch == "/" and i + 1 < n and src[i + 1] == "*":
            end = src.find("*/", i + 2)
            if end == -1:
                break
            out.append("\n" * src[i : end + 2].count("\n"))
            i = end + 2
            continue
        # Track inline-asm parentheses so asm("...") strings are preserved verbatim for opcode scanning
        if ch == "(":
            if in_asm_block:
                asm_paren_depth += 1
            else:
                tail = "".join(out[-32:])
                if asm_kw_re.search(tail):
                    in_asm_block = True
                    asm_paren_depth = 1
            out.append(ch)
            i += 1
            continue
        if ch == ")" and in_asm_block:
            asm_paren_depth -= 1
            if asm_paren_depth <= 0:
                in_asm_block = False
                asm_paren_depth = 0
            out.append(ch)
            i += 1
            continue
        # Raw string literal: R"delim(...)delim" (with optional u8/u/U/L prefix)
        if ch in ("R", "u", "U", "L") and (i == 0 or not (src[i - 1].isalnum() or src[i - 1] == "_")):
            m = raw_prefix_re.match(src, i)
            if m:
                delim = m.group(1)
                close_seq = f"){delim}\""
                end = src.find(close_seq, m.end())
                if end == -1:
                    break
                if in_asm_block:
                    out.append(src[i : end + len(close_seq)])
                else:
                    out.append(" " + "\n" * src[i : end + len(close_seq)].count("\n"))
                i = end + len(close_seq)
                continue
        # Standard string or char literal (ignore C++14 digit separators like 100'000!)
        if ch in ('"', "'"):
            if ch == "'" and i > 0 and (src[i - 1].isalnum() or src[i - 1] == "_"):
                k_start = i - 1
                while k_start > 0 and (src[k_start - 1].isalnum() or src[k_start - 1] == "_"):
                    k_start -= 1
                prefix_tok = src[k_start:i]
                if prefix_tok not in ("u", "U", "L", "u8"):
                    out.append(ch)
                    i += 1
                    continue
            quote = ch
            j = i + 1
            while j < n:
                if src[j] == "\\" and j + 1 < n:
                    j += 2
                    continue
                if src[j] == quote:
                    j += 1
                    break
                if src[j] == "\n":
                    break
                j += 1
            if in_asm_block and quote == '"':
                out.append(src[i:j])
            else:
                out.append(" ")
            i = j
            continue
        out.append(ch)
        i += 1

    # Strip dead `#if 0` / `#if false` AND `#else`/`#elif` after literal `#if 1` / `#if true`
    lines = "".join(out).splitlines()
    kept: List[str] = []
    stack: List[Tuple[bool, bool, bool]] = []
    zero_lits = ("0", "false", "(0)", "(false)", "0u", "0U", "0LL", "0ULL")
    one_lits = ("1", "true", "(1)", "(true)", "1u", "1U", "1LL", "1ULL")
    for line in lines:
        s = line.strip()
        if s.startswith("#"):
            m_if = re.match(r"^#\s*if\s+(.+)$", s)
            m_elif = re.match(r"^#\s*elif\s+(.+)$", s)
            m_elifdef = re.match(r"^#\s*elifn?def\b", s)
            m_ifdef = re.match(r"^#\s*if(?:n)?def\b", s)
            m_else = re.match(r"^#\s*else\b", s)
            m_endif = re.match(r"^#\s*endif\b", s)
            parent_act = all(st[0] for st in stack)
            if m_if:
                expr = m_if.group(1).strip()
                is_zero = expr in zero_lits
                is_one = expr in one_lits
                act = parent_act and (not is_zero)
                stack.append((act, parent_act, is_one))
                kept.append("")
                continue
            if m_ifdef:
                stack.append((parent_act, parent_act, False))
                kept.append("")
                continue
            if m_elifdef and stack:
                _cur, p_act, known_true = stack.pop()
                act = p_act and (not known_true)
                stack.append((act, p_act, known_true))
                kept.append("")
                continue
            if m_elif and stack:
                _cur, p_act, known_true = stack.pop()
                expr = m_elif.group(1).strip()
                is_zero = expr in zero_lits
                is_one = expr in one_lits
                act = p_act and (not known_true) and (not is_zero)
                stack.append((act, p_act, known_true or is_one))
                kept.append("")
                continue
            if m_else and stack:
                _cur, p_act, known_true = stack.pop()
                act = p_act and (not known_true)
                stack.append((act, p_act, True))
                kept.append("")
                continue
            if m_endif and stack:
                stack.pop()
                kept.append("")
                continue
        if all(st[0] for st in stack):
            kept.append(line)
        else:
            kept.append("")
    return "\n".join(kept)


def verify_wh3_bench_floor_sync(bench_cpp_path: Path) -> List[str]:
    """Verify bench/Wh3Bench.cpp kFrozenHistoricalIncumbentFloors1T matches FROZEN_HISTORICAL_INCUMBENT_FLOORS_1T."""
    if not bench_cpp_path.is_file():
        return [f"Missing benchmark source file for floor-sync audit: {bench_cpp_path}"]
    raw_src = bench_cpp_path.read_text(encoding="utf-8", errors="replace")
    text = strip_cpp20_for_audit(raw_src)
    m = re.search(
        r"kFrozenHistoricalIncumbentFloors1T\s*\[\s*\]\s*=\s*\{(.*?)\}\s*;",
        text,
        re.S,
    )
    if m is None:
        return [f"{bench_cpp_path}: missing kFrozenHistoricalIncumbentFloors1T[] floor table"]
    body = m.group(1)
    entry_re = re.compile(
        r"\{\s*(\d+)[uUlL]*\s*,\s*(\d+)[uUlL]*\s*,\s*(\d+)[uUlL]*\s*,\s*"
        r"([0-9]+(?:\.[0-9]+)?)\s*,\s*([0-9]+(?:\.[0-9]+)?)\s*\}"
    )
    parsed: Dict[Tuple[int, int, int], Tuple[float, float]] = {}
    errors: List[str] = []
    for em in entry_re.finditer(body):
        key = (int(em.group(1)), int(em.group(2)), int(em.group(3)))
        val = (float(em.group(4)), float(em.group(5)))
        if key in parsed:
            errors.append(f"{bench_cpp_path}: duplicate kFrozenHistoricalIncumbentFloors1T key {key}")
        parsed[key] = val
    exp_keys = set(FROZEN_HISTORICAL_INCUMBENT_FLOORS_1T.keys())
    got_keys = set(parsed.keys())
    if got_keys != exp_keys:
        errors.append(
            f"{bench_cpp_path}: kFrozenHistoricalIncumbentFloors1T key mismatch vs verify_perf_gates.py: "
            f"missing={sorted(exp_keys - got_keys)}, extra={sorted(got_keys - exp_keys)}"
        )
    for k in sorted(exp_keys & got_keys):
        ee, ed = FROZEN_HISTORICAL_INCUMBENT_FLOORS_1T[k]
        ge, gd = parsed[k]
        if abs(ee - ge) > 1e-9 or abs(ed - gd) > 1e-9:
            errors.append(
                f"{bench_cpp_path}: floor drift at {k}: Wh3Bench=({ge:.6f}, {gd:.6f}) != "
                f"verify_perf_gates=({ee:.6f}, {ed:.6f})"
            )
    if "--gate" not in raw_src or "beats_incumbent" not in text:
        errors.append(f"{bench_cpp_path}: missing beats_incumbent enforcement in standalone --gate mode")
    return errors


def check_source_invariants(
    repo_root: Path,
    *,
    enforce_frozen_slots: bool = True,
    require_bench_floor_sync: bool = False,
) -> Tuple[List[str], List[str]]:
    """Structural anti-regression checks on codec/v3/:
    1. Exact frozen 17/17 Wh3KernelTable slot manifest + strict indirect-only production callers outside kernels/.
    2. Zero GF(2^8) / GF(2^16) / GF(2^32) / Cauchy math in codec/v3/ (including inline asm strings!).
    3. Zero sub-64B strip caps or sub-64B strip clamps (1..63 B, incl. 48 B) on AVX-512 paths.
    """
    errors: List[str] = []
    notes: List[str] = []
    v3_dir = repo_root / "codec" / "v3"
    if not v3_dir.is_dir():
        return [f"Missing codec/v3 directory under {repo_root}"], notes

    if require_bench_floor_sync:
        if __package__:
            from .audit_isa import FROZEN_WIREHAIR_3_0_EXPORTS
        else:
            from audit_isa import FROZEN_WIREHAIR_3_0_EXPORTS

        header = repo_root / "include" / "wirehair" / "wirehair_v3.h"
        if not header.is_file():
            errors.append(f"Missing V3 C API header: {header}")
        else:
            api = strip_cpp20_for_audit(header.read_text(encoding="utf-8"))
            declared = set(re.findall(r"\bwirehair_v3_\w+(?=\s*\()", api))
            drift = declared ^ FROZEN_WIREHAIR_3_0_EXPORTS
            if drift:
                errors.append(f"WIREHAIR_3.0 declaration drift: {sorted(drift)}")
            if re.search(r"\b(WirehairV3SourcePolicy|WirehairV3_ReservedNonzero|"
                         r"struct_bytes|options_version|external_ptr_pad|reserved)\b", api):
                errors.append("Retired V3 options or status in public header")

    all_files = sorted(
        p for p in v3_dir.rglob("*")
        if p.is_file() and p.suffix in (".h", ".hpp", ".cpp", ".cc", ".inc")
    )
    if not all_files:
        return [f"No source files found under {v3_dir}"], notes

    stripped_by_file: Dict[Path, str] = {}
    for p in all_files:
        raw = p.read_text(encoding="utf-8", errors="replace")
        stripped_by_file[p] = strip_cpp20_for_audit(raw)

    # 1. Parse function-pointer slots from any *KernelTable struct under codec/v3/ (excludes *TestHooks!)
    kt_struct_re = re.compile(r"struct\s+(?:alignas\([^)]*\)\s+)?([A-Za-z0-9_]*KernelTable)\s*\{(.*?)\};", re.S)
    fp_slot_re = re.compile(r"\(\s*\*\s*([A-Za-z_][A-Za-z0-9_]*)\s*\)\s*\(")
    declared_slots: List[Tuple[str, str]] = []
    wh3_table_slots: Set[str] = set()
    for p, clean in stripped_by_file.items():
        for sm in kt_struct_re.finditer(clean):
            sname = sm.group(1)
            body = sm.group(2)
            for fm in fp_slot_re.finditer(body):
                slot_name = fm.group(1)
                declared_slots.append((sname, slot_name))
                if sname == "Wh3KernelTable":
                    wh3_table_slots.add(slot_name)

    if not declared_slots:
        errors.append(f"{v3_dir}: could not find any *KernelTable function-pointer slots to audit")
    else:
        if enforce_frozen_slots and wh3_table_slots != FROZEN_WH3_KERNEL_SLOTS:
            errors.append(
                f"Wh3KernelTable slot manifest drift (expected exact 17/17 frozen slots): "
                f"missing={sorted(FROZEN_WH3_KERNEL_SLOTS - wh3_table_slots)}, "
                f"extra={sorted(wh3_table_slots - FROZEN_WH3_KERNEL_SLOTS)}"
            )
        # Strict indirect-only dispatch audit across non-kernel production codec/v3/ files!
        non_kernel_texts = [
            clean for p, clean in stripped_by_file.items()
            if "kernels" not in p.relative_to(v3_dir).parts
        ]
        joined_prod = "\n".join(non_kernel_texts) if non_kernel_texts else "\n".join(stripped_by_file.values())
        dead_slots: List[str] = []
        for sname, slot in declared_slots:
            indirect_re = re.compile(rf"(?:->|\.)\s*{re.escape(slot)}\s*\(")
            if not indirect_re.search(joined_prod):
                dead_slots.append(f"{sname}::{slot}")
        if dead_slots:
            errors.append(
                f"Dead SIMD kernel table slot(s) with 0 indirect production callers in codec/v3/: {dead_slots}"
            )

    # 2. Pure-binary invariant: zero GF(2^8) / GF(2^16) / GF(2^32) / Cauchy math in codec/v3/
    forbidden_field_re = re.compile(
        r"\b(?:"
        r"gf8_mul[A-Za-z0-9_]*|gf8_inv[A-Za-z0-9_]*|gf256_[A-Za-z0-9_]*|"
        r"gf16_mul[A-Za-z0-9_]*|gf16_inv[A-Za-z0-9_]*|gf65536_[A-Za-z0-9_]*|"
        r"gf32_mul[A-Za-z0-9_]*|gf32_inv[A-Za-z0-9_]*|"
        r"r0_gf(?:8|16|32)_[A-Za-z0-9_]*|r0_cauchy[A-Za-z0-9_]*|cauchy_mat[A-Za-z0-9_]*|"
        r"WH3_GFNI_MUL_MAT_11[BD]|"
        r"vgf2p8mulb|gf2p8mulb|vgf2p8affineinvqb|gf2p8affineinvqb|"
        r"_mm(?:256|512)?_gf2p8mul_epi8|_mm(?:256|512)?_gf2p8affineinv_epi64_epi8"
        r")\b",
        re.IGNORECASE,
    )
    for p, clean in stripped_by_file.items():
        m = forbidden_field_re.search(clean)
        if m:
            errors.append(
                f"{p.relative_to(repo_root)}: forbidden non-binary GF(2^8/16/32)/Cauchy symbol "
                f"'{m.group(0)}' in pure-binary codec/v3/"
            )

    # 3. Minimum 64 B strip width invariant: catch ANY < 64 B (1..63, incl. 16/24/32/48 B!) strip cap or clamp!
    sub64 = r"(?:[1-9]|[1-5]\d|6[0-3])"
    bad_strip_re = re.compile(
        rf"(?:\b(?:out_strip_cap|strip_cap|kStripBytes|kMaxStripBytes|kDecoderStripBytes)\s*=(?!=)\s*{sub64}[uUlL]*\b|"
        rf"\bstrip_len\s*=(?!=)\s*{sub64}[uUlL]*\b|"
        rf"\(\s*rem\s*<\s*{sub64}[uUlL]*\s*\)\s*\?\s*rem\s*:\s*{sub64}[uUlL]*\b)"
    )
    for p, clean in stripped_by_file.items():
        m = bad_strip_re.search(clean)
        if m:
            errors.append(
                f"{p.relative_to(repo_root)}: sub-64B strip width '{m.group(0)}' violates 64B AVX-512 strip invariant"
            )

    bench_cpp = repo_root / "bench" / "Wh3Bench.cpp"
    if require_bench_floor_sync or bench_cpp.is_file():
        errors.extend(verify_wh3_bench_floor_sync(bench_cpp))

    notes.append(
        f"Source audit scanned {len(all_files)} codec/v3/ file(s), {len(declared_slots)} indirect kernel slot(s)"
        + (", plus Wh3Bench.cpp 36/36 frozen floor sync." if (require_bench_floor_sync or bench_cpp.is_file()) else ".")
    )
    return errors, notes


def check_stack_usage_dir(
    build_dir: Path,
    *,
    max_worker_bytes: int = 12288,
    max_caller_bytes: int = 24576,
    min_su_files: int = 9,
) -> Tuple[List[str], List[str]]:
    """Audit GCC/Clang -fstack-usage (.su) files under codec/v3/ (P2A-P1-30 hardened)."""
    errors: List[str] = []
    notes: List[str] = []
    v3_root = build_dir / "codec" / "v3"
    search_root = v3_root if v3_root.exists() else build_dir
    su_files = sorted(search_root.rglob("*wh3_*.su"))
    if not su_files:
        return [f"No codec/v3/ .su stack-usage files found under {search_root} (compile with -fstack-usage)"], notes

    # Reconcile .su files against compile_commands.json when present (or enforce >= min_su_files)
    cc_path = build_dir / "compile_commands.json"
    su_names = {p.name for p in su_files}
    if cc_path.is_file():
        try:
            cc_entries = json.loads(cc_path.read_text(encoding="utf-8"))
        except Exception as exc:
            errors.append(f"Failed to parse {cc_path}: {exc}")
            cc_entries = []
        v3_tu_stems = sorted({
            Path(e.get("file", "")).name
            for e in cc_entries
            if "/codec/v3/" in e.get("file", "").replace("\\", "/") and Path(e.get("file", "")).suffix == ".cpp"
        })
        if not v3_tu_stems:
            errors.append(f"{cc_path}: contains 0 codec/v3/*.cpp entries to reconcile against .su files")
        for tu_name in v3_tu_stems:
            if not any(n == f"{tu_name}.su" or n.endswith(f".{tu_name}.su") or n == f"{Path(tu_name).stem}.su" for n in su_names):
                errors.append(f"Missing .su stack-usage report for compiled TU '{tu_name}' listed in {cc_path}")
    elif len(su_files) < min_su_files:
        errors.append(
            f"Incomplete .su stack-usage coverage: found {len(su_files)} wh3_*.su file(s) < required {min_su_files}"
        )

    max_worker_seen = 0
    max_caller_seen = 0
    total_fns = 0
    caller_only_tokens = (
        "wirehair_v3_encoder_init",
        "wirehair_v3_decoder_init",
        "wirehair_v3_decoder_try_decode",
        "wirehair_v3_decoder_push_packet",
        "run_decoder_phase4_stack",
        "pc_decoder_solve_impl",
        "pc_encoder_compile_plan",
    )
    caller_res = [re.compile(rf"(?:^|::|\s|:[0-9]+:){re.escape(tok)}(?:\s*\(|<|$)") for tok in caller_only_tokens]

    for su_p in su_files:
        file_fns = 0
        for raw in su_p.read_text(encoding="utf-8", errors="replace").splitlines():
            line = raw.strip()
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) < 3:
                errors.append(f"{su_p}: malformed .su line: '{line}'")
                continue
            fn_desc = parts[0].strip()
            try:
                frame_bytes = int(parts[1].strip())
            except ValueError:
                errors.append(f"{su_p}: non-integer stack size in '{line}'")
                continue
            if frame_bytes < 0:
                errors.append(f"{su_p}: negative stack frame size {frame_bytes} B in '{fn_desc}'")
                continue
            qual = parts[2].strip().lower()
            file_fns += 1
            total_fns += 1
            # GCC -fstack-usage emits "static" or "dynamic,bounded" (bounded stack realignment for AVX/AVX-512)
            # for compile-time-bounded frames, and bare "dynamic" / "*unbounded*" for VLAs / alloca().
            if qual not in ("static", "dynamic,bounded"):
                errors.append(f"{su_p}: forbidden {qual} stack frame in '{fn_desc}' ({frame_bytes} B)")
                continue
            is_caller_only = any(rx.search(fn_desc) for rx in caller_res)
            if is_caller_only:
                max_caller_seen = max(max_caller_seen, frame_bytes)
                if frame_bytes > max_caller_bytes:
                    errors.append(
                        f"{su_p}: caller stack frame {frame_bytes} B > {max_caller_bytes} B in '{fn_desc}'"
                    )
            else:
                max_worker_seen = max(max_worker_seen, frame_bytes)
                if frame_bytes > max_worker_bytes:
                    errors.append(
                        f"{su_p}: worker/leaf stack frame {frame_bytes} B > {max_worker_bytes} B in '{fn_desc}'"
                    )
        if file_fns == 0:
            errors.append(f"{su_p}: empty .su stack-usage file (0 functions parsed)")

    if total_fns == 0:
        errors.append("Stack audit parsed 0 total functions across all .su files")

    notes.append(
        f"Stack audit scanned {len(su_files)} .su file(s), {total_fns} function(s): "
        f"max_worker_frame={max_worker_seen} B (<= {max_worker_bytes} B), "
        f"max_caller_frame={max_caller_seen} B (<= {max_caller_bytes} B)."
    )
    return errors, notes


def _make_full_passing_csv(speed_mul: float = 1.0, include_hot_alloc: bool = True) -> str:
    hdr = (
        "regime,isa,K,S,loss_pct,threads,cold_enc_emit_gbs,warm_enc_emit_gbs,warm_prep_gbs,"
        "emit_batch_gbs,try_dec_gbs,full_dec_gbs,v2_enc_emit_gbs,v2_dec_gbs,"
        "v1_enc_emit_gbs,v1_dec_gbs,enc_arena_bytes,dec_arena_bytes,enc_ram_ratio,dec_ram_ratio,extra_pkts_v3,verified"
        + (",hot_alloc\n" if include_hot_alloc else "\n")
    )
    lines = [hdr]
    for S, k_list, t_list_fn in (
        (
            1408,
            (64, 256, 1024, 4096, 16384, 60000, 65536, 262144),
            lambda k: (1, 8, 63) if k >= 1024 else (1, 8),
        ),
        (
            65536,
            (64, 256, 1024, 4096, 16384),
            lambda _k: (1, 8),
        ),
    ):
        for K in k_list:
            for thr in t_list_fn(K):
                for loss in (10, 50, 99):
                    reg = "Pc16" if K <= 60000 else "Pc32"
                    scale = 1.0 if thr == 1 else (2.5 if thr == 8 else 4.0)
                    lscale = 1.0 if loss == 10 else (0.95 if loss == 50 else 0.88)
                    if K <= 256:
                        base_c, base_w, base_d = 4.2, 6.0, 4.5
                    elif K <= 4096:
                        base_c, base_w, base_d = 4.6, 5.4, 4.4
                    elif K == 16384:
                        base_c, base_w, base_d = 2.8, 3.3, 2.8
                    elif K <= 65536:
                        base_c, base_w, base_d = 1.9, 2.3, 2.0
                    else:
                        base_c, base_w, base_d = 1.1, 1.4, 1.2
                    ce = base_c * scale * lscale * speed_mul
                    we = base_w * scale * lscale * speed_mul
                    td = base_d * scale * lscale * speed_mul
                    fd = td * 0.92
                    if thr == 1 and K <= 60000:
                        if K <= 256:
                            v2e, v2d, v1e, v1d = (1.5, 1.3, 2.5, 1.0)
                        elif K <= 4096:
                            v2e, v2d, v1e, v1d = (1.6, 1.4, 2.2, 1.1)
                        elif K == 16384:
                            v2e, v2d, v1e, v1d = (1.3, 1.1, 1.2, 0.7)
                        else:
                            v2e, v2d, v1e, v1d = (0.9, 0.8, 0.7, 0.5)
                    else:
                        v2e, v2d, v1e, v1d = (0.0, 0.0, 0.0, 0.0)
                    msg_b = K * S
                    dec_arena_b = int(msg_b * (0.088 if K <= 60000 else 0.096))
                    dec_arena_b = max(dec_arena_b, 64)
                    enc_arena_b = max(int(msg_b * 1.15), 64)
                    ram = 1.0 + (dec_arena_b / float(msg_b))
                    eram = 1.0 + (enc_arena_b / float(msg_b))
                    tail = ",0\n" if include_hot_alloc else "\n"
                    lines.append(
                        f"{reg},AVX512_GFNI,{K},{S},{loss},{thr},{ce:.6f},{we:.6f},{we*1.1:.6f},{we*3.0:.6f},"
                        f"{td:.6f},{fd:.6f},{v2e:.6f},{v2d:.6f},{v1e:.6f},{v1d:.6f},"
                        f"{enc_arena_b},{dec_arena_b},{eram:.6f},{ram:.6f},0,1{tail}"
                    )
    return "".join(lines)


def _row_line(
    K: int, S: int, loss: int, thr: int,
    ce: float, we: float, td: float, fd: float,
    v2e: float, v2d: float, v1e: float, v1d: float,
    dec_ram_excess: float = 0.08,
    *,
    dec_arena_override: Optional[int] = None,
    dec_ram_override: Optional[float] = None,
    verified: int = 1,
    hot_alloc: Optional[int] = None,
) -> str:
    reg = "Pc16" if K <= 60000 else "Pc32"
    msg_b = K * S
    da = dec_arena_override if dec_arena_override is not None else max(64, int(msg_b * dec_ram_excess))
    ea = max(64, int(msg_b * 1.15))
    dr = dec_ram_override if dec_ram_override is not None else (1.0 + da / float(msg_b))
    ha = f",{hot_alloc}" if hot_alloc is not None else ""
    return (
        f"{reg},AVX512_GFNI,{K},{S},{loss},{thr},{ce:.6f},{we:.6f},{we*1.1:.6f},{we*3.0:.6f},"
        f"{td:.6f},{fd:.6f},{v2e:.6f},{v2d:.6f},{v1e:.6f},{v1d:.6f},{ea},{da},2.150000,{dr:.6f},0,{verified}{ha}\n"
    )


def run_selftest() -> int:
    hdr = (
        "regime,isa,K,S,loss_pct,threads,cold_enc_emit_gbs,warm_enc_emit_gbs,warm_prep_gbs,"
        "emit_batch_gbs,try_dec_gbs,full_dec_gbs,v2_enc_emit_gbs,v2_dec_gbs,"
        "v1_enc_emit_gbs,v1_dec_gbs,enc_arena_bytes,dec_arena_bytes,enc_ram_ratio,dec_ram_ratio,extra_pkts_v3,verified\n"
    )
    hdr_ha = hdr.rstrip("\n") + ",hot_alloc\n"
    checks = 0
    failures: List[str] = []

    def expect(cond: bool, msg: str) -> None:
        nonlocal checks
        checks += 1
        if not cond:
            failures.append(msg)

    # 1. Full strict-coverage matrix + pinned distinct baseline in --release-mode MUST pass with 0 errors
    base_csv = _make_full_passing_csv(speed_mul=1.00, include_hot_alloc=False)
    cand_csv = _make_full_passing_csv(speed_mul=1.02, include_hot_alloc=True)
    _, base_map, b_perrs = load_and_parse_csv(base_csv)
    c_rows, cand_map, c_perrs = load_and_parse_csv(cand_csv, require_hot_alloc_col=True)
    expect(not b_perrs, f"base_csv parse failed: {b_perrs}")
    expect(not c_perrs, f"cand_csv parse failed: {c_perrs}")
    g_errs, _ = check_csv_gates(c_rows, cand_map, strict_coverage=True, baseline_by_key=base_map, release_mode=True)
    expect(not g_errs, f"good release-mode csv falsely rejected: {g_errs}")

    # 2. Release-mode self-comparison, missing baseline, partial 1-row baseline, NaN/loosened CLI flags MUST FAIL!
    self_errs, _ = check_csv_gates(c_rows, cand_map, strict_coverage=True, baseline_by_key=cand_map, release_mode=True)
    expect(any("self-comparison" in e for e in self_errs), f"missed self-comparison: {self_errs}")
    nobase_errs, _ = check_csv_gates(c_rows, cand_map, strict_coverage=True, baseline_by_key=None, release_mode=True)
    expect(any("--release-mode requires --baseline-csv" in e for e in nobase_errs), f"missed missing baseline: {nobase_errs}")
    one_key = next(iter(base_map))
    part_errs, _ = check_csv_gates(c_rows, cand_map, strict_coverage=True, baseline_by_key={one_key: base_map[one_key]})
    expect(any("Strict coverage (baseline)" in e for e in part_errs), f"missed 1-row baseline under strict-coverage: {part_errs}")
    nan_errs, _ = check_csv_gates(c_rows, cand_map, baseline_max_regress=float("nan"))
    expect(any("Non-finite threshold" in e for e in nan_errs), f"missed NaN baseline_max_regress: {nan_errs}")
    loose_errs, _ = check_csv_gates(c_rows, cand_map, baseline_max_regress=0.10)
    expect(any("Refusing loosened baseline_max_regress" in e for e in loose_errs), f"missed loosened baseline_max_regress: {loose_errs}")
    loose_cliff, _ = check_csv_gates(c_rows, cand_map, max_cliff=0.45)
    expect(any("Refusing loosened max_cliff" in e for e in loose_cliff), f"missed loosened max_cliff: {loose_cliff}")
    noram_rel, _ = check_csv_gates(c_rows, cand_map, max_ram_pc16=None, max_ram_pc32=None, baseline_by_key=base_map, release_mode=True)
    expect(any("forbids --no-ram-gate" in e for e in noram_rel), f"missed --no-ram-gate in release-mode: {noram_rel}")

    # 3. Strict parser rejection fixtures (NaN, Inf, zero, negative, threads>63, duplicate, blank, unverified, hot_alloc>0)
    parse_bad = [
        ("nan_metric", hdr + "Pc16,AVX512_GFNI,64,1408,50,1,NaN,5.0,6.0,20.0,4.0,3.8,1.5,1.2,2.5,1.0,1000,1000,2.0,1.0111,0,1\n", "non-finite"),
        ("inf_metric", hdr + "Pc16,AVX512_GFNI,64,1408,50,1,4.0,inf,6.0,20.0,4.0,3.8,1.5,1.2,2.5,1.0,1000,1000,2.0,1.0111,0,1\n", "non-finite"),
        ("zero_metric", hdr + "Pc16,AVX512_GFNI,64,1408,50,1,4.0,5.0,6.0,20.0,0.0,3.8,1.5,1.2,2.5,1.0,1000,1000,2.0,1.0111,0,1\n", "non-positive"),
        ("neg_metric", hdr + "Pc16,AVX512_GFNI,64,1408,50,1,-1.0,5.0,6.0,20.0,4.0,3.8,1.5,1.2,2.5,1.0,1000,1000,2.0,1.0111,0,1\n", "non-positive"),
        ("threads_64", hdr + "Pc16,AVX512_GFNI,64,1408,50,64,4.0,5.0,6.0,20.0,4.0,3.8,1.5,1.2,2.5,1.0,1000,1000,2.0,1.0111,0,1\n", "out-of-range 'threads'"),
        (
            "dup_key",
            hdr + _row_line(64, 1408, 50, 1, 4.0, 5.0, 4.0, 3.8, 1.5, 1.2, 2.5, 1.0)
            + _row_line(64, 1408, 50, 1, 4.1, 5.1, 4.1, 3.9, 1.5, 1.2, 2.5, 1.0),
            "duplicate key",
        ),
        ("header_only", hdr, "0 valid data rows"),
        ("dup_header", "K," + hdr + "64," + _row_line(64, 1408, 50, 1, 4.0, 5.0, 4.0, 3.8, 1.5, 1.2, 2.5, 1.0), "duplicate header"),
        ("unverified", hdr + _row_line(64, 1408, 50, 1, 4.0, 5.0, 4.0, 3.8, 1.5, 1.2, 2.5, 1.0, verified=0), "verified=0 != 1"),
        ("hot_alloc_nonzero", hdr_ha + _row_line(64, 1408, 50, 1, 4.0, 5.0, 4.0, 3.8, 1.5, 1.2, 2.5, 1.0, hot_alloc=1), "HOT-PATH ALLOCATION REGRESSION"),
    ]
    for name, txt, needle in parse_bad:
        _, _, perrs = load_and_parse_csv(txt)
        expect(any(needle in e for e in perrs), f"{name}: expected '{needle}' in {perrs}")

    # A secondary-ISA sweep may encode unsupported L50 as four zeros.
    # The primary ISA must still beat its frozen floor, and partial data fails.
    probe = _row_line(64, 1408, 50, 1, 4.5, 5.0, 4.0, 3.8, 0, 0, 0, 0)
    sweep = hdr + probe.replace("AVX512_GFNI", "AVX2")
    sweep_rows, sweep_map, sweep_errs = load_and_parse_csv(sweep + probe)
    sweep_gerrs, _ = check_csv_gates(sweep_rows, sweep_map)
    expect(not sweep_errs and not sweep_gerrs, f"L50 sentinel rejected: {sweep_errs + sweep_gerrs}")

    # 4. Gate-logic negative fixtures (EVERY Pass #1 + Pass #2 rule!)
    gate_bad = [
        ("sweep_frozen_floor", sweep + _row_line(64, 1408, 50, 1, 4.5, 2.0, 4.0, 3.8, 0, 0, 0, 0), "INCUMBENT WARM ENC REGRESSION"),
        ("sweep_partial", sweep + _row_line(64, 1408, 50, 1, 4.5, 5.0, 4.0, 3.8, 1, 0, 0, 0), "incomplete/missing WH1/WH2"),
        ("sweep_nonzero", sweep + _row_line(64, 1408, 50, 1, 4.5, 5.0, 4.0, 3.8, 6, 1, 1, 1), "INCUMBENT WARM ENC REGRESSION"),
        # P2A-P0-02: restored 3.60 GB/s hard floors (3.59 > 3.57768 Serval 90% at 4096 L50!)
        ("hard_floor_1024_l99_360", hdr + _row_line(1024, 1408, 99, 1, 4.5, 4.8, 3.59, 3.40, 1.6, 1.4, 2.1, 1.1), "HARD DEC FLOOR REGRESSION"),
        ("hard_floor_4096_l50_360", hdr + _row_line(4096, 1408, 50, 1, 4.5, 4.8, 3.59, 3.40, 1.6, 1.4, 2.1, 1.1), "HARD DEC FLOOR REGRESSION"),
        # P2A-P2-29: dedicated incumbent-warm and Serval-decode negative fixtures
        ("incumbent_warm_enc_regression", hdr + _row_line(64, 1408, 50, 1, 3.0, 2.40, 4.0, 3.8, 1.5, 1.2, 2.5, 1.0), "INCUMBENT WARM ENC REGRESSION"),
        ("block_pc_dec_regression", hdr + _row_line(1024, 1408, 50, 1, 4.5, 4.8, 3.80, 3.60, 1.6, 1.4, 2.1, 1.1), "BLOCK_PC DEC FLOOR REGRESSION"),
        # P2A-P0-09: partial missing incumbent (one field = 0) & weaker local MT incumbent override
        ("partial_missing_wh1_enc", hdr + _row_line(64, 1408, 50, 1, 4.5, 5.0, 4.0, 3.8, 1.5, 1.2, 0.0, 1.0), "all 4 must be > 0"),
        (
            "mt_weaker_local_incumbent_ignored",
            hdr + _row_line(1024, 1408, 50, 1, 4.5, 5.0, 4.2, 3.9, 1.6, 1.4, 3.5, 1.1)
            + _row_line(1024, 1408, 50, 8, 4.5, 3.2, 8.0, 7.5, 0.5, 0.5, 0.5, 0.5),
            "INCUMBENT WARM ENC REGRESSION",
        ),
        ("incumbent_1t_dec_regression", hdr + _row_line(4096, 1408, 50, 1, 4.2, 4.5, 1.5, 1.4, 1.62, 1.66, 2.12, 1.16), "INCUMBENT TRY_DEC REGRESSION"),
        ("incumbent_cold_enc_below_90pct", hdr + _row_line(64, 1408, 50, 1, 2.5, 4.5, 4.0, 3.8, 1.5, 1.3, 3.2, 1.0), "INCUMBENT COLD ENC REGRESSION"),
        ("block_pc_warm_enc_hidden_by_cold", hdr + _row_line(4096, 1408, 50, 1, 5.0, 3.5, 4.1, 3.8, 1.62, 1.66, 2.12, 1.16), "BLOCK_PC WARM ENC FLOOR REGRESSION"),
        # P2A-P0-06: K>=1024 try_dec + full_dec cliffs AND K=64/256 S=1408/65536 cliffs!
        (
            "l10_l99_decode_cliff",
            hdr + _row_line(4096, 1408, 10, 1, 4.5, 4.8, 4.35, 4.10, 1.98, 0.79, 2.38, 1.26)
            + _row_line(4096, 1408, 99, 1, 3.9, 4.2, 2.80, 2.60, 1.66, 1.39, 1.88, 1.12),
            "L10->L99 DECODE CLIFF",
        ),
        (
            "l10_l99_full_dec_cliff",
            hdr + _row_line(4096, 1408, 10, 1, 4.5, 4.8, 4.35, 4.20, 1.98, 0.79, 2.38, 1.26)
            + _row_line(4096, 1408, 99, 1, 3.9, 4.2, 3.60, 2.80, 1.66, 1.39, 1.88, 1.12),
            "L10->L99 FULL_DEC CLIFF",
        ),
        (
            "small_k_1408_cliff",
            hdr + _row_line(256, 1408, 10, 1, 4.5, 5.0, 5.00, 4.50, 1.5, 1.3, 2.5, 1.0)
            + _row_line(256, 1408, 99, 1, 4.0, 4.5, 3.20, 3.00, 1.5, 1.3, 2.5, 1.0),
            "SMALL-K DECODE CLIFF",
        ),
        (
            "small_k_65536_cliff",
            hdr + _row_line(256, 65536, 10, 1, 4.5, 5.0, 8.70, 7.50, 1.5, 1.3, 2.5, 1.0)
            + _row_line(256, 65536, 99, 1, 4.0, 4.5, 4.00, 3.80, 1.5, 1.3, 2.5, 1.0),
            "SMALL-K DECODE CLIFF",
        ),
        ("missing_l99_partner", hdr + _row_line(4096, 1408, 10, 1, 4.5, 4.8, 4.35, 4.10, 1.98, 0.79, 2.38, 1.26), "missing L99 partner"),
        (
            "bug10_4k_warm_enc_cliff",
            hdr + _row_line(4096, 1408, 10, 1, 4.5, 7.0, 4.50, 4.00, 1.98, 0.79, 2.38, 1.26)
            + _row_line(4096, 1408, 99, 1, 3.9, 4.8, 3.80, 3.50, 1.66, 1.39, 1.88, 1.12),
            "BUG-10 4K WARM ENC L99/L10 CLIFF",
        ),
        ("mt_missing_1t_partner", hdr + _row_line(4096, 1408, 50, 8, 8.0, 12.0, 9.0, 7.0, 0, 0, 0, 0), "missing paired 1T row"),
        (
            "mt_serial_regression",
            hdr + _row_line(4096, 1408, 50, 1, 4.2, 4.5, 3.98, 3.70, 1.62, 1.66, 2.12, 1.16)
            + _row_line(4096, 1408, 50, 63, 4.3, 4.6, 4.50, 4.10, 0, 0, 0, 0),
            "MT SCALING REGRESSION",
        ),
        # P2A-P2-25: exact integer RAM catches 4-decimal rounded 1.0900x that actually exceeds 1.0900x!
        (
            "ram_exact_integer_rounding_trap",
            hdr + _row_line(4096, 1408, 50, 1, 4.5, 4.8, 4.1, 3.9, 1.6, 1.4, 2.1, 1.1,
                            dec_arena_override=519200, dec_ram_override=1.0900),
            "1T ZERO-COPY RAM REGRESSION",
        ),
        ("ram_pc16_over_1_09", hdr + _row_line(16384, 1408, 50, 1, 2.8, 3.2, 2.8, 2.5, 1.3, 1.06, 1.18, 0.66, 0.095), "1T ZERO-COPY RAM REGRESSION"),
        ("ram_pc32_over_1_10", hdr + _row_line(262144, 1408, 50, 1, 1.1, 1.4, 1.2, 1.05, 0, 0, 0, 0, 0.105), "1T ZERO-COPY RAM REGRESSION"),
    ]
    for name, txt, needle in gate_bad:
        b_rows, b_map, b_perrs = load_and_parse_csv(txt)
        expect(not b_perrs, f"{name}: unexpected parse err {b_perrs}")
        b_errs, _ = check_csv_gates(b_rows, b_map)
        expect(any(needle in e for e in b_errs), f"{name}: expected '{needle}' in {b_errs}")

    # Strict 100% cold incumbent flag fixture
    sc_txt = hdr + _row_line(64, 1408, 50, 1, 2.95, 4.5, 4.0, 3.8, 1.5, 1.3, 3.1, 1.0)
    sc_rows, sc_map, _ = load_and_parse_csv(sc_txt)
    sc_errs, _ = check_csv_gates(sc_rows, sc_map, cold_inc_ratio=1.00)
    expect(any("INCUMBENT COLD ENC REGRESSION" in e for e in sc_errs), f"missed 100% strict cold incumbent: {sc_errs}")

    # 5. Pinned baseline CSV negative fixtures (> 5% drop & empty baseline)
    base_txt = hdr + _row_line(64, 1408, 50, 1, 4.0, 5.0, 4.0, 3.8, 1.5, 1.2, 2.5, 1.0)
    cand_drop = hdr + _row_line(64, 1408, 50, 1, 4.0, 5.0, 3.7, 3.8, 1.5, 1.2, 2.5, 1.0)
    _, bmap, _ = load_and_parse_csv(base_txt)
    crows, cmap, _ = load_and_parse_csv(cand_drop)
    be, _ = check_csv_gates(crows, cmap, baseline_by_key=bmap)
    expect(any("PINNED BASELINE REGRESSION try_dec" in e for e in be), f"missed 7.5% baseline drop: {be}")
    be_empty, _ = check_csv_gates(crows, cmap, baseline_by_key={})
    expect(any("0 rows" in e for e in be_empty), f"missed empty baseline: {be_empty}")

    # 5b. Pure-V3 CSV (0 legacy v1/v2 columns) positive + negative frozen historical incumbent floor fixtures
    pure_hdr = (
        "regime,isa,K,S,loss_pct,threads,cold_enc_emit_gbs,warm_enc_emit_gbs,warm_prep_gbs,"
        "emit_batch_gbs,try_dec_gbs,full_dec_gbs,enc_arena_bytes,dec_arena_bytes,"
        "enc_ram_ratio,dec_ram_ratio,extra_pkts_v3,verified,hot_alloc\n"
    )
    pure_lines = [pure_hdr]
    for raw_ln in _make_full_passing_csv(speed_mul=1.05, include_hot_alloc=True).splitlines()[1:]:
        cols = raw_ln.split(",")
        pure_lines.append(",".join(cols[:12] + cols[16:]) + "\n")
    pure_full_csv = "".join(pure_lines)
    p_rows, p_map, p_perrs = load_and_parse_csv(pure_full_csv, require_hot_alloc_col=True)
    expect(not p_perrs, f"pure_full_csv parse failed: {p_perrs}")
    p_gerrs, _ = check_csv_gates(p_rows, p_map, strict_coverage=True, baseline_by_key=base_map, release_mode=True)
    expect(not p_gerrs, f"pure-V3 release-mode against 23-col baseline falsely rejected: {p_gerrs}")

    # Partial legacy header (only v1_enc_emit_gbs) MUST fail closed
    _, _, part_inc_errs = load_and_parse_csv(
        pure_hdr.replace(",enc_arena_bytes", ",v1_enc_emit_gbs,enc_arena_bytes")
        + "Pc16,AVX512_GFNI,64,1408,50,1,4.0,5.0,5.5,20.0,4.0,3.8,3.5,1000,1000,2.0,1.0111,0,1,0\n"
    )
    expect(any("partial legacy incumbent" in e for e in part_inc_errs), f"missed partial legacy header: {part_inc_errs}")

    # Pure-V3 row below frozen historical floor (64, 1408, 50) = (3.383980, 2.108672) MUST fail closed
    pure_bad_enc = pure_hdr + "Pc16,AVX512_GFNI,64,1408,50,1,3.50,3.30,3.60,20.0,4.00,3.80,200000,80000,3.22,1.887778,0,1,0\n"
    pbe_rows, pbe_map, pbe_perrs = load_and_parse_csv(pure_bad_enc, require_hot_alloc_col=True)
    expect(not pbe_perrs, f"pure_bad_enc parse failed: {pbe_perrs}")
    pbe_gerrs, _ = check_csv_gates(pbe_rows, pbe_map)
    expect(any("INCUMBENT WARM ENC REGRESSION" in e for e in pbe_gerrs), f"missed pure-V3 frozen warm_enc floor: {pbe_gerrs}")

    pure_bad_dec = pure_hdr + "Pc16,AVX512_GFNI,64,1408,50,1,3.80,4.50,4.80,20.0,2.05,2.00,200000,80000,3.22,1.887778,0,1,0\n"
    pbd_rows, pbd_map, pbd_perrs = load_and_parse_csv(pure_bad_dec, require_hot_alloc_col=True)
    expect(not pbd_perrs, f"pure_bad_dec parse failed: {pbd_perrs}")
    pbd_gerrs, _ = check_csv_gates(pbd_rows, pbd_map)
    expect(any("INCUMBENT TRY_DEC REGRESSION" in e for e in pbd_gerrs), f"missed pure-V3 frozen try_dec floor: {pbd_gerrs}")

    # 5c. Standalone Wh3Bench.cpp <-> verify_perf_gates.py 36/36 floor-table synchronization self-test
    repo_bench_cpp = Path(__file__).resolve().parent.parent / "bench" / "Wh3Bench.cpp"
    sync_errs = verify_wh3_bench_floor_sync(repo_bench_cpp)
    expect(not sync_errs, f"live bench/Wh3Bench.cpp floor sync failed: {sync_errs}")
    with tempfile.TemporaryDirectory() as td_bs:
        drifted_cpp = Path(td_bs) / "Wh3Bench.cpp"
        drifted_cpp.write_text(
            repo_bench_cpp.read_text(encoding="utf-8").replace("3.383980", "3.380000", 1),
            encoding="utf-8",
        )
        drift_errs = verify_wh3_bench_floor_sync(drifted_cpp)
        expect(any("floor drift" in e for e in drift_errs), f"missed Wh3Bench.cpp floor drift: {drift_errs}")

    # 6. Source invariant fixtures (frozen 17/17 slots, inline-asm preservation, 48B strip cap, #if 0, raw string, GF16/32)
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        v3 = root / "codec" / "v3"
        v3.mkdir(parents=True)
        (v3 / "wh3_kernels.hpp").write_text(
            "struct Wh3KernelTable {\n"
            "  void (*live_op)(uint8_t*);\n"
            "  void (*intra_only_op)(uint8_t*);\n"
            "  void (*ifdef_dead_op)(uint8_t*);\n"
            "  void (*else_dead_op)(uint8_t*);\n"
            "  void (*rawstr_dead_op)(uint8_t*);\n"
            "  void (*after_digsep_live_op)(uint8_t*);\n"
            "};\n"
            "struct Wh3IsaTestHooks {\n"
            "  void (*leaf_test_only)(uint8_t*);\n"
            "};\n",
            encoding="utf-8",
        )
        (v3 / "wh3_solver.cpp").write_text(
            "void scalar_intra_only_op(uint8_t* p) { (void)p; }\n"
            "void f(Wh3KernelTable* k) {\n"
            "  const uint32_t big = 100'000u;\n"
            "  (void)big;\n"
            "  k->after_digsep_live_op(nullptr);\n"
            "  k->live_op(nullptr);\n"
            "  scalar_intra_only_op(nullptr);\n"
            "#if 0\n"
            "  k->ifdef_dead_op(nullptr);\n"
            "#endif\n"
            "#if 1\n"
            "  // active\n"
            "#else\n"
            "  k->else_dead_op(nullptr);\n"
            "#endif\n"
            '  const char* s = R"xyz(k->rawstr_dead_op(nullptr);)xyz"; (void)s;\n'
            "  constexpr size_t kStripBytes = 48u;\n"
            '  __asm__ volatile("vgf2p8mulb %%zmm0, %%zmm1, %%zmm2" ::: "memory");\n'
            "}\n",
            encoding="utf-8",
        )
        s_errs_frozen, _ = check_source_invariants(root, enforce_frozen_slots=True)
        expect(any("slot manifest drift" in e for e in s_errs_frozen), f"missed frozen 17/17 manifest drift: {s_errs_frozen}")
        s_errs_mini, _ = check_source_invariants(root, enforce_frozen_slots=False)
        expect(any("intra_only_op" in e for e in s_errs_mini), f"missed intra-TU direct-only slot: {s_errs_mini}")
        expect(any("ifdef_dead_op" in e for e in s_errs_mini), f"missed #if 0 dead slot: {s_errs_mini}")
        expect(any("else_dead_op" in e for e in s_errs_mini), f"missed #if 1 #else dead slot: {s_errs_mini}")
        expect(not any("after_digsep_live_op" in e for e in s_errs_mini), f"digit separator broke lexer: {s_errs_mini}")
        expect(any("rawstr_dead_op" in e for e in s_errs_mini), f"missed raw-string fake caller: {s_errs_mini}")
        expect(not any("leaf_test_only" in e for e in s_errs_mini), f"falsely flagged Wh3IsaTestHooks: {s_errs_mini}")
        expect(any("vgf2p8mulb" in e for e in s_errs_mini), f"missed inline-asm vgf2p8mulb: {s_errs_mini}")
        expect(any("kStripBytes = 48u" in e for e in s_errs_mini), f"missed 48B strip cap: {s_errs_mini}")

        # 7. Stack usage .su fixtures (reconciliation, empty .su, negative size, bounded/VLA)
        bdir = root / "build"
        su_dir = bdir / "codec" / "v3"
        su_dir.mkdir(parents=True)
        (bdir / "compile_commands.json").write_text(
            json.dumps([
                {"directory": str(bdir), "file": str(root / "codec" / "v3" / "wh3_pencil_solver.cpp"), "command": "g++ -c"},
                {"directory": str(bdir), "file": str(root / "codec" / "v3" / "wh3_prf.cpp"), "command": "g++ -c"},
            ]),
            encoding="utf-8",
        )
        (su_dir / "wh3_pencil_solver.cpp.su").write_text(
            "wh3_pencil_solver.cpp:10:1:decode_strip_worker(void*)\t4096\tstatic\n"
            "wh3_pencil_solver.cpp:15:1:avx512_aligned_worker(void*)\t2048\tdynamic,bounded\n"
            "wh3_pencil_solver.cpp:20:1:wirehair_v3_decoder_try_decode(WirehairV3Decoder*)\t18000\tstatic\n",
            encoding="utf-8",
        )
        # Missing wh3_prf.cpp.su must fail reconciliation!
        miss_su, _ = check_stack_usage_dir(bdir)
        expect(any("Missing .su stack-usage report for compiled TU 'wh3_prf.cpp'" in e for e in miss_su), f"missed TU reconciliation: {miss_su}")
        # Empty wh3_prf.cpp.su must fail!
        (su_dir / "wh3_prf.cpp.su").write_text("", encoding="utf-8")
        empty_su, _ = check_stack_usage_dir(bdir)
        expect(any("empty .su stack-usage file" in e for e in empty_su), f"missed empty .su file: {empty_su}")
        # Valid wh3_prf.cpp.su must pass!
        (su_dir / "wh3_prf.cpp.su").write_text("wh3_prf.cpp:5:1:wh3_siphash24\t256\tstatic\n", encoding="utf-8")
        ok_st, _ = check_stack_usage_dir(bdir)
        expect(not ok_st, f"valid .su rejected: {ok_st}")
        # Negative frame size + oversized dynamic,bounded + VLA dynamic must fail!
        (su_dir / "wh3_bad.cpp.su").write_text(
            "wh3_bad.cpp:1:1:bad_worker\t12800\tdynamic,bounded\n"
            "wh3_bad.cpp:2:1:bad_vla\t128\tdynamic\n"
            "wh3_bad.cpp:3:1:bad_neg\t-16\tstatic\n",
            encoding="utf-8",
        )
        bad_st, _ = check_stack_usage_dir(bdir)
        expect(any("12800 B" in e for e in bad_st), f"missed >12KiB worker frame: {bad_st}")
        expect(any("forbidden dynamic stack frame" in e for e in bad_st), f"missed VLA dynamic frame: {bad_st}")
        expect(any("negative stack frame size" in e for e in bad_st), f"missed negative stack frame: {bad_st}")

    if failures:
        print(f"FAIL: verify_perf_gates.py --selftest-only failed {len(failures)}/{checks} check(s):", file=sys.stderr)
        for f in failures:
            print(f"  - {f}", file=sys.stderr)
        return 1

    print(
        f"PASS: verify_perf_gates.py --selftest-only clean ({checks}/{checks} checks: "
        "3.60 hard floors, strict 96x2 baseline, release-mode/NaN/self-baseline guards, "
        "4-field 1T/MT incumbents, K=64..262K try+full cliffs, exact integer RAM, hot_alloc==0, "
        "frozen 17/17 slots, inline-asm/48B strip checks & TU-reconciled .su stack)."
    )
    return 0


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="Fail-closed Wirehair V3 performance, source & stack invariant gate.")
    ap.add_argument("csv_paths", nargs="*", type=Path, help="Benchmark CSV file(s) to gate.")
    ap.add_argument("--selftest-only", action="store_true", help="Run built-in positive/negative self-tests and exit.")
    ap.add_argument("--check-source", type=Path, default=None, help="Audit codec/v3/ source invariants at repo root.")
    ap.add_argument("--check-stack-dir", type=Path, default=None, help="Audit codec/v3/ .su stack usage in build dir.")
    ap.add_argument("--baseline-csv", type=Path, default=None, help="Pinned baseline CSV for <= 5%% non-regression gate.")
    ap.add_argument("--max-baseline-regress", type=float, default=FROZEN_MAX_BASELINE_REGRESS, help="Max drop vs --baseline-csv (default: 0.05).")
    ap.add_argument("--pc-ratio", type=float, default=FROZEN_PC_RATIO, help="Min fraction of Serval BLOCK_PC 1T (default: 0.90).")
    ap.add_argument("--max-cliff", type=float, default=FROZEN_MAX_CLIFF, help="Max L10->L99 decode drop fraction (default: 0.30).")
    ap.add_argument("--mt-min-speedup", type=float, default=FROZEN_MT_MIN_SPEEDUP, help="Min MT speedup over 1T at K>=1024, S>=1408 (default: 1.50).")
    ap.add_argument("--strict-cold-incumbent", action="store_true", help="Require cold_enc >= 1.00x max(WH1,WH2) instead of 0.90x.")
    ap.add_argument("--max-ram-pc16", type=float, default=FROZEN_MAX_RAM_PC16, help="Max 1T zero-copy RAM ratio for 4K..60K (default: 1.0900).")
    ap.add_argument("--max-ram-pc32", type=float, default=FROZEN_MAX_RAM_PC32, help="Max 1T zero-copy RAM ratio for 65K..262K (default: 1.1000).")
    ap.add_argument("--no-ram-gate", action="store_true", help="Disable default 1T zero-copy RAM ratio gate (forbidden in --release-mode).")
    ap.add_argument("--strict-coverage", action="store_true", help="Require complete 96-row matrix on candidate AND baseline CSVs.")
    ap.add_argument("--require-hot-alloc", action="store_true", help="Require hot_alloc column present and == 0 on every candidate row.")
    ap.add_argument("--release-mode", action="store_true", help="Enforce full release-mode lock: strict 96-row coverage, mandatory distinct baseline, immutable floors.")
    ap.add_argument("--allow-diagnostic-override", action="store_true", help="Allow diagnostic threshold loosening outside --release-mode.")
    args = ap.parse_args(argv)

    if args.selftest_only:
        return run_selftest()

    if args.release_mode and not args.csv_paths:
        ap.error("--release-mode requires at least one candidate CSV path")
    if not args.csv_paths and args.check_source is None and args.check_stack_dir is None:
        ap.error("Provide at least one CSV path, --check-source <repo>, --check-stack-dir <build>, or --selftest-only")
    if args.baseline_csv is not None and not args.csv_paths:
        ap.error("--baseline-csv requires at least one candidate CSV path to compare against")

    all_errors: List[str] = []
    all_notes: List[str] = []

    baseline_map: Optional[Dict[RowKey, ParsedRow]] = None
    baseline_sha256: Optional[str] = None
    baseline_resolved: Optional[Path] = None
    if args.baseline_csv is not None:
        if not args.baseline_csv.is_file():
            all_errors.append(f"Baseline CSV file not found: {args.baseline_csv}")
        else:
            b_bytes = args.baseline_csv.read_bytes()
            baseline_sha256 = hashlib.sha256(b_bytes).hexdigest()
            baseline_resolved = args.baseline_csv.resolve()
            _, bmap, berrs = load_and_parse_csv(b_bytes.decode("utf-8"))
            all_errors.extend(f"{args.baseline_csv}: {e}" for e in berrs)
            baseline_map = bmap

    cold_inc_ratio = 1.00 if args.strict_cold_incumbent else FROZEN_COLD_INC_RATIO

    for csv_path in args.csv_paths:
        if not csv_path.is_file():
            all_errors.append(f"CSV file not found: {csv_path}")
            continue
        c_bytes = csv_path.read_bytes()
        if baseline_resolved is not None and (
            csv_path.resolve() == baseline_resolved or hashlib.sha256(c_bytes).hexdigest() == baseline_sha256
        ):
            all_errors.append(
                f"{csv_path}: refusing self-comparison against identical --baseline-csv {args.baseline_csv}"
            )
        rows, by_key, p_errs = load_and_parse_csv(
            c_bytes.decode("utf-8"),
            require_hot_alloc_col=args.require_hot_alloc,
        )
        all_errors.extend(f"{csv_path}: {e}" for e in p_errs)
        if rows:
            g_errs, g_notes = check_csv_gates(
                rows,
                by_key,
                pc_ratio=args.pc_ratio,
                max_cliff=args.max_cliff,
                mt_min_speedup=args.mt_min_speedup,
                cold_inc_ratio=cold_inc_ratio,
                max_ram_pc16=None if args.no_ram_gate else args.max_ram_pc16,
                max_ram_pc32=None if args.no_ram_gate else args.max_ram_pc32,
                strict_coverage=args.strict_coverage or args.release_mode,
                baseline_by_key=baseline_map,
                baseline_max_regress=args.max_baseline_regress,
                allow_diagnostic_override=args.allow_diagnostic_override,
                release_mode=args.release_mode,
                reject_self_baseline=True,
            )
            all_errors.extend(f"{csv_path}: {e}" for e in g_errs)
            all_notes.extend(f"{csv_path}: {n}" for n in g_notes)

    if args.check_source is not None:
        s_errs, s_notes = check_source_invariants(args.check_source, require_bench_floor_sync=True)
        all_errors.extend(s_errs)
        all_notes.extend(s_notes)

    if args.check_stack_dir is not None:
        st_errs, st_notes = check_stack_usage_dir(args.check_stack_dir)
        all_errors.extend(st_errs)
        all_notes.extend(st_notes)

    for n in all_notes:
        print(f"INFO: {n}")

    if all_errors:
        print(f"FAIL: verify_perf_gates.py detected {len(all_errors)} violation(s):", file=sys.stderr)
        for e in all_errors:
            print(f"  - {e}", file=sys.stderr)
        return 1

    print("PASS: verify_perf_gates.py — 0 regressions across all performance, source & stack invariants.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
