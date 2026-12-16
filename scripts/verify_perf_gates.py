#!/usr/bin/env python3
"""Fail-closed Performance Non-Regression, Source-Invariant & Stack Gate for Wirehair V3 (Pure-Binary BLOCK_PC).

Enforces every permanent anti-regression invariant from AGENTS.md, postmortem_wirehair_v3_regression.md,
and wh3_pass1_merged_plan.md (BUG-08 + BUG-10):
  1. Single-Pass Strict CSV Integrity:
     - Rejects missing columns, extra/short rows, NaN/Inf, negative/zero throughputs, malformed numerics,
       duplicate (isa, K, S, threads, loss_pct) keys, and any row with verified != 1.
  2. Incumbent Supremacy (K <= 60,000, S in {1408, 65536}, Loss in {10, 50, 99}):
     - 1T & MT: warm_enc_emit_gbs >= max(v1_enc, v2_enc),
                cold_enc_emit_gbs >= 0.90 * max(v1_enc, v2_enc),
                try_dec_gbs >= max(v1_dec, v2_dec),
                full_dec_gbs >= max(v1_dec, v2_dec).
     - MT (threads > 1, K >= 1,024, S >= 1,408): requires paired 1T row (never silently skipped!) and
       mt_try_dec_gbs >= 1.50 * 1t_try_dec_gbs.
  3. Serval v2 BLOCK_PC Non-Regression Floor (S = 1,408 B, 1T, AVX512_GFNI):
     - Independently enforces warm_enc_emit_gbs >= 0.90x BLOCK_PC enc AND try_dec_gbs >= 0.90x BLOCK_PC dec
       (never max(cold, warm)!), plus hard decode floors at K in {1024, 4096, 16384, 65536, 262144}.
  4. Loss-Rate Cliff Detector (L10 -> L99):
     - Requires paired L10 & L99 rows at K >= 1,024 (fails closed if partner missing!), enforcing
       try_dec_gbs(L99) >= 0.70 * try_dec_gbs(L10) everywhere AND warm_enc_emit_gbs(L99) >= 0.75 * warm_enc(L10)
       at K = 4,096, S = 1,408, 1T (BUG-10).
  5. 1T Zero-Copy Decoder RAM Gate (S >= 1,408 B, 1T):
     - K in [4,096 .. 60,000]: dec_ram_ratio <= 1.0900x.
     - K in [60,001 .. 262,144]: dec_ram_ratio <= 1.1000x.
  6. Pinned Baseline Non-Regression Gate (--baseline-csv <stage1_pinned.csv>):
     - Rejects empty/header-only baseline CSVs and missing/deleted baseline rows; fails if any matched cell
       regresses > 5% below pinned baseline across cold_enc, warm_enc, try_dec, or full_dec.
  7. Mandatory Full Matrix Coverage (--strict-coverage):
     - 1T + 8T across S=1408 K in {64, 256, 1024, 4096, 16384, 60000, 65536, 262144} x L{10,50,99},
       63T across S=1408 K in {1024, 4096, 16384, 60000, 65536, 262144} x L{10,50,99}, and
       1T + 8T across S=65536 K in {64, 256, 1024, 4096, 16384} x L{10,50,99}.
  8. Source Structural Audit (--check-source <repo_root>):
     - C++20 comment/string/raw-string/char/#if-0 stripper.
     - Strict INDIRECT-ONLY (.slot( / ->slot() live-slot verification on all *KernelTable structs (0 loopholes!).
     - Zero GF(2^8) / GF(2^16) / GF(2^32) / Cauchy math in codec/v3/.
     - Zero sub-64B strip caps or sub-64B strip clamps on AVX-512 paths.
  9. Compiler Stack Usage Gate (--check-stack-dir <build_dir>):
     - Audits GCC/Clang -fstack-usage (.su) files under codec/v3/: rejects 0 files, dynamic/unbounded frames,
       any worker/kernel frame > 12,288 B, or any caller frame > 24,576 B.

Exits 0 ONLY when ALL enabled checks pass with 0 violations; exits non-zero otherwise.
"""

from __future__ import annotations

import argparse
import csv
import io
import math
import re
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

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

# Hard minimum 1T decode floors at S=1408 B on AVX512_GFNI (from #3178 & Postmortem §5.1):
HARD_MIN_DEC_1T_1408: Dict[Tuple[int, int], float] = {
    (1024, 10):   3.60,
    (1024, 50):   3.60,
    (1024, 99):   3.40,
    (4096, 10):   3.60,
    (4096, 50):   3.40,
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
    "v2_enc_emit_gbs",
    "v2_dec_gbs",
    "v1_enc_emit_gbs",
    "v1_dec_gbs",
    "dec_ram_ratio",
    "extra_pkts_v3",
    "verified",
)

RowKey = Tuple[str, int, int, int, int]  # (isa, K, S, threads, loss_pct)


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
    dec_ram: float
    extra_pkts: int
    verified: int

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


def load_and_parse_csv(text: str) -> Tuple[List[ParsedRow], Dict[RowKey, ParsedRow], List[str]]:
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
        if any(raw_row.get(c) is None for c in REQUIRED_COLUMNS):
            errors.append(f"Row {line_no}: truncated CSV row (missing column values)")
            continue
        try:
            isa = _norm_isa(raw_row["isa"])
            if not isa:
                raise ValueError("empty isa")
            K = _parse_int(raw_row, "K", lo=2, hi=262144)
            S = _parse_int(raw_row, "S", lo=7)
            loss_pct = _parse_int(raw_row, "loss_pct", lo=0, hi=99)
            threads = _parse_int(raw_row, "threads", lo=1, hi=1024)
            cold_enc = _parse_float(raw_row, "cold_enc_emit_gbs", require_positive=True)
            warm_enc = _parse_float(raw_row, "warm_enc_emit_gbs", require_positive=True)
            warm_prep = _parse_float(raw_row, "warm_prep_gbs", require_positive=True)
            emit_batch = _parse_float(raw_row, "emit_batch_gbs", require_positive=True)
            try_dec = _parse_float(raw_row, "try_dec_gbs", require_positive=True)
            full_dec = _parse_float(raw_row, "full_dec_gbs", require_positive=True)
            v2_enc = _parse_float(raw_row, "v2_enc_emit_gbs", require_positive=False)
            v2_dec = _parse_float(raw_row, "v2_dec_gbs", require_positive=False)
            v1_enc = _parse_float(raw_row, "v1_enc_emit_gbs", require_positive=False)
            v1_dec = _parse_float(raw_row, "v1_dec_gbs", require_positive=False)
            dec_ram = _parse_float(raw_row, "dec_ram_ratio", require_positive=True)
            extra_pkts = _parse_int(raw_row, "extra_pkts_v3", lo=0)
            verified = _parse_int(raw_row, "verified", lo=0, hi=1)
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
            dec_ram=dec_ram,
            extra_pkts=extra_pkts,
            verified=verified,
        )
        if prow.verified != 1:
            errors.append(f"{prow.tag}: verified={prow.verified} != 1")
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


def check_csv_gates(
    rows: Sequence[ParsedRow],
    by_key: Dict[RowKey, ParsedRow],
    *,
    pc_ratio: float = 0.90,
    max_cliff: float = 0.30,
    warm_4k_min_ratio: float = 0.75,
    mt_min_speedup: float = 1.50,
    cold_inc_ratio: float = 0.90,
    max_ram_pc16: Optional[float] = 1.0900,
    max_ram_pc32: Optional[float] = 1.1000,
    strict_coverage: bool = False,
    baseline_by_key: Optional[Dict[RowKey, ParsedRow]] = None,
    baseline_max_regress: float = 0.05,
) -> Tuple[List[str], List[str]]:
    """Return (errors, summaries)."""
    errors: List[str] = []
    notes: List[str] = []

    if not rows:
        return ["Refusing to pass 0 benchmark rows"], notes

    # Build 1T incumbent lookup so MT rows inherit exact 1T WH1/WH2 baselines
    incumbent_by_shape: Dict[Tuple[str, int, int, int], Tuple[float, float]] = {}
    for r in rows:
        if r.threads == 1 and r.K <= 60000:
            max_enc = max(r.v1_enc, r.v2_enc)
            max_dec = max(r.v1_dec, r.v2_dec)
            if max_enc > 0.0 or max_dec > 0.0:
                incumbent_by_shape[(r.isa, r.K, r.S, r.loss_pct)] = (max_enc, max_dec)

    checked_incumbent = 0
    checked_pc_floor = 0
    checked_mt = 0
    checked_ram = 0

    for r in rows:
        # 1a. 1T Zero-Copy Decoder RAM Gate (BUG-10: S >= 1408, 1T, K >= 4096)
        if r.threads == 1 and r.S >= 1408 and r.K >= 4096:
            ram_cap = max_ram_pc16 if r.K <= 60000 else max_ram_pc32
            if ram_cap is not None:
                checked_ram += 1
                if r.dec_ram > ram_cap:
                    errors.append(
                        f"{r.tag}: 1T ZERO-COPY RAM REGRESSION dec_ram_ratio={r.dec_ram:.4f}x > {ram_cap:.4f}x"
                    )

        # 1b. Incumbent Supremacy Gate (K <= 60,000, loss in {10, 50, 99}, S in {1408, 65536})
        if r.K <= 60000 and r.loss_pct in (10, 50, 99) and r.S in (1408, 65536):
            inc_enc = max(r.v1_enc, r.v2_enc)
            inc_dec = max(r.v1_dec, r.v2_dec)
            if r.threads > 1 and (inc_enc <= 0.0 or inc_dec <= 0.0):
                base_inc = incumbent_by_shape.get((r.isa, r.K, r.S, r.loss_pct))
                if base_inc is not None:
                    inc_enc, inc_dec = base_inc

            if r.threads == 1 and (inc_enc <= 0.0 or inc_dec <= 0.0) and r.isa == "AVX512_GFNI":
                errors.append(
                    f"{r.tag}: missing WH1/WH2 incumbent baselines "
                    f"(v1={r.v1_enc:.2f}/{r.v1_dec:.2f}, v2={r.v2_enc:.2f}/{r.v2_dec:.2f})"
                )
            elif r.threads > 1 and (inc_enc <= 0.0 or inc_dec <= 0.0) and r.isa == "AVX512_GFNI":
                errors.append(f"{r.tag}: missing paired 1T WH1/WH2 incumbent baselines for MT cell")
            elif inc_enc > 0.0 or inc_dec > 0.0:
                checked_incumbent += 1
                if inc_enc > 0.0:
                    if r.warm_enc < inc_enc:
                        errors.append(
                            f"{r.tag}: INCUMBENT WARM ENC REGRESSION warm_enc={r.warm_enc:.3f} GB/s "
                            f"< max(WH1,WH2)={inc_enc:.3f} GB/s"
                        )
                    cold_floor = cold_inc_ratio * inc_enc
                    if r.cold_enc < cold_floor:
                        errors.append(
                            f"{r.tag}: INCUMBENT COLD ENC REGRESSION cold_enc={r.cold_enc:.3f} GB/s "
                            f"< {cold_inc_ratio:.2f}x max(WH1,WH2) ({cold_floor:.3f} GB/s)"
                        )
                if inc_dec > 0.0:
                    if r.try_dec < inc_dec:
                        errors.append(
                            f"{r.tag}: INCUMBENT TRY_DEC REGRESSION try_dec={r.try_dec:.3f} GB/s "
                            f"< max(WH1,WH2)={inc_dec:.3f} GB/s"
                        )
                    if r.full_dec < inc_dec:
                        errors.append(
                            f"{r.tag}: INCUMBENT FULL_DEC REGRESSION full_dec={r.full_dec:.3f} GB/s "
                            f"< max(WH1,WH2)={inc_dec:.3f} GB/s"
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
                        f"{r.tag}: BLOCK_PC WARM ENC FLOOR REGRESSION warm_enc={r.warm_enc:.3f} GB/s "
                        f"< {pc_ratio:.2f}x BLOCK_PC ({enc_floor:.3f} GB/s, ref={ref_enc:.3f})"
                    )
                if r.try_dec < dec_floor:
                    errors.append(
                        f"{r.tag}: BLOCK_PC DEC FLOOR REGRESSION try_dec={r.try_dec:.3f} GB/s "
                        f"< {pc_ratio:.2f}x BLOCK_PC ({dec_floor:.3f} GB/s, ref={ref_dec:.3f})"
                    )
            hard_dec = HARD_MIN_DEC_1T_1408.get((r.K, r.loss_pct))
            if hard_dec is not None:
                if ref is None:
                    checked_pc_floor += 1
                if r.try_dec < hard_dec:
                    errors.append(
                        f"{r.tag}: HARD DEC FLOOR REGRESSION try_dec={r.try_dec:.3f} GB/s < floor {hard_dec:.3f} GB/s"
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
                        f"{r.tag}: MT SCALING REGRESSION try_dec={r.try_dec:.3f} GB/s "
                        f"< {mt_min_speedup:.2f}x 1T ({mt_min_speedup * row_1t.try_dec:.3f} GB/s, 1T={row_1t.try_dec:.3f})"
                    )

    # 2. Loss-Rate Cliff Detector (L10 -> L99) — FAIL CLOSED if either L10 or L99 partner is missing at K >= 1024!
    checked_cliffs = 0
    seen_groups = sorted({(r.isa, r.K, r.S, r.threads) for r in rows if r.K >= 1024})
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
        if r99.try_dec < min_ratio * r10.try_dec:
            drop_pct = (1.0 - (r99.try_dec / r10.try_dec)) * 100.0
            errors.append(
                f"({isa} K={K} S={S} {thr}T): L10->L99 DECODE CLIFF {r10.try_dec:.3f} -> {r99.try_dec:.3f} GB/s "
                f"(-{drop_pct:.1f}% > {max_cliff * 100.0:.0f}% limit)"
            )
        # BUG-10: 4K 1T S=1408 WarmE L99/L10 >= 0.75
        if isa == "AVX512_GFNI" and K == 4096 and S == 1408 and thr == 1:
            if r99.warm_enc < warm_4k_min_ratio * r10.warm_enc:
                ratio = r99.warm_enc / r10.warm_enc
                errors.append(
                    f"({isa} K=4096 S=1408 1T): BUG-10 4K WARM ENC L99/L10 CLIFF "
                    f"{r10.warm_enc:.3f} -> {r99.warm_enc:.3f} GB/s (ratio={ratio:.4f} < {warm_4k_min_ratio:.2f})"
                )

    # 3. Mandatory Full Matrix Coverage (--strict-coverage)
    if strict_coverage:
        req_1408_1t_8t = (64, 256, 1024, 4096, 16384, 60000, 65536, 262144)
        req_1408_63t = (1024, 4096, 16384, 60000, 65536, 262144)
        req_65k_1t_8t = (64, 256, 1024, 4096, 16384)
        for K in req_1408_1t_8t:
            for thr in (1, 8):
                for loss in (10, 50, 99):
                    if ("AVX512_GFNI", K, 1408, thr, loss) not in by_key:
                        errors.append(
                            f"Strict coverage: missing required row (AVX512_GFNI, K={K}, S=1408, {thr}T, L{loss})"
                        )
        for K in req_1408_63t:
            for loss in (10, 50, 99):
                if ("AVX512_GFNI", K, 1408, 63, loss) not in by_key:
                    errors.append(
                        f"Strict coverage: missing required row (AVX512_GFNI, K={K}, S=1408, 63T, L{loss})"
                    )
        for K in req_65k_1t_8t:
            for thr in (1, 8):
                for loss in (10, 50, 99):
                    if ("AVX512_GFNI", K, 65536, thr, loss) not in by_key:
                        errors.append(
                            f"Strict coverage: missing required row (AVX512_GFNI, K={K}, S=65536, {thr}T, L{loss})"
                        )

    # 4. Pinned Baseline CSV <= 5% Non-Regression Check (--baseline-csv)
    checked_baseline = 0
    if baseline_by_key is not None:
        if not baseline_by_key:
            errors.append("Pinned baseline CSV contains 0 rows (refusing 0-comparison pass)")
        else:
            min_keep = 1.0 - baseline_max_regress
            for key, brow in sorted(baseline_by_key.items()):
                crow = by_key.get(key)
                if crow is None:
                    errors.append(f"Pinned baseline row missing/deleted from candidate CSV: {key}")
                    continue
                checked_baseline += 1
                for mname, bval, cval in (
                    ("cold_enc", brow.cold_enc, crow.cold_enc),
                    ("warm_enc", brow.warm_enc, crow.warm_enc),
                    ("try_dec", brow.try_dec, crow.try_dec),
                    ("full_dec", brow.full_dec, crow.full_dec),
                ):
                    if cval < min_keep * bval:
                        drop = (1.0 - (cval / bval)) * 100.0
                        errors.append(
                            f"{crow.tag}: PINNED BASELINE REGRESSION {mname}={cval:.3f} GB/s "
                            f"< {min_keep:.2f}x baseline ({min_keep * bval:.3f} GB/s, base={bval:.3f}, -{drop:.1f}%)"
                        )

    notes.append(
        f"Checked {len(rows)} CSV row(s): incumbent_cells={checked_incumbent}, "
        f"block_pc_floor_cells={checked_pc_floor}, mt_scaling_cells={checked_mt}, "
        f"l10_l99_cliff_pairs={checked_cliffs}, ram_cells={checked_ram}, "
        f"baseline_cells={checked_baseline}."
    )
    return errors, notes


def strip_cpp20_for_audit(text: str) -> str:
    """Strip C++20 comments, string/char/raw-string literals, and dead `#if 0` / `#if false` blocks."""
    # First splice escaped newlines so preprocessor directives are contiguous
    src = text.replace("\\\r\n", "").replace("\\\n", "")
    out: List[str] = []
    i = 0
    n = len(src)
    raw_prefix_re = re.compile(r"(?:u8|u|U|L)?R\"([^\s()\\]{0,16})\(")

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
        # Raw string literal: R"delim(...)delim" (with optional u8/u/U/L prefix)
        if ch in ("R", "u", "U", "L") and (i == 0 or not (src[i - 1].isalnum() or src[i - 1] == "_")):
            m = raw_prefix_re.match(src, i)
            if m:
                delim = m.group(1)
                close_seq = f"){delim}\""
                end = src.find(close_seq, m.end())
                if end == -1:
                    break
                out.append(" " + "\n" * src[i : end + len(close_seq)].count("\n"))
                i = end + len(close_seq)
                continue
        # Standard string or char literal (ignore C++14 digit separators like 100'000!)
        if ch in ('"', "'"):
            if ch == "'" and i > 0 and (src[i - 1].isalnum() or src[i - 1] == "_"):
                # Only treat as char literal if preceded by exact prefix token u/U/L/u8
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
            out.append(" ")
            i = j
            continue
        out.append(ch)
        i += 1

    # Strip dead `#if 0` / `#if false` AND `#else`/`#elif` after literal `#if 1` / `#if true`
    lines = "".join(out).splitlines()
    kept: List[str] = []
    # Stack entries: (is_active_here, parent_active, known_true_taken)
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
                # If a prior `#if 1` / `#elif 1` was literally true, `#else` is dead; otherwise keep live.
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


def check_source_invariants(repo_root: Path) -> Tuple[List[str], List[str]]:
    """Structural anti-regression checks on codec/v3/:
    1. Strict INDIRECT-ONLY (.slot( / ->slot() live-slot verification on all *KernelTable structs (0 loopholes!).
    2. Zero GF(2^8) / GF(2^16) / GF(2^32) / Cauchy math in codec/v3/.
    3. Zero sub-64B strip caps or sub-64B strip clamps on AVX-512 paths.
    """
    errors: List[str] = []
    notes: List[str] = []
    v3_dir = repo_root / "codec" / "v3"
    if not v3_dir.is_dir():
        return [f"Missing codec/v3 directory under {repo_root}"], notes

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
    for p, clean in stripped_by_file.items():
        for sm in kt_struct_re.finditer(clean):
            sname = sm.group(1)
            body = sm.group(2)
            for fm in fp_slot_re.finditer(body):
                declared_slots.append((sname, fm.group(1)))

    if not declared_slots:
        errors.append(f"{v3_dir}: could not find any *KernelTable function-pointer slots to audit")
    else:
        # Strict indirect-only dispatch audit across all stripped production codec/v3/ files!
        joined = "\n".join(stripped_by_file.values())
        dead_slots: List[str] = []
        for sname, slot in declared_slots:
            indirect_re = re.compile(rf"(?:->|\.)\s*{re.escape(slot)}\s*\(")
            if not indirect_re.search(joined):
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
        r"vgf2p8mulb|_mm(?:256|512)?_gf2p8mul_epi8|_mm(?:256|512)?_gf2p8affineinv_epi64_epi8"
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

    # 3. Minimum 64 B strip width invariant (catch regression back to 16B/32B strip caps or clamps!)
    bad_strip_re = re.compile(
        r"(?:\b(?:out_strip_cap|strip_cap|kStripBytes|kMaxStripBytes|kDecoderStripBytes)\s*=\s*(?:16|32)u?\b|"
        r"\bstrip_len\s*=\s*(?:16|32)u?\b|"
        r"\(\s*rem\s*<\s*(?:16|32)u?\s*\)\s*\?\s*rem\s*:\s*(?:16|32)u?\b)"
    )
    for p, clean in stripped_by_file.items():
        m = bad_strip_re.search(clean)
        if m:
            errors.append(
                f"{p.relative_to(repo_root)}: sub-64B strip width '{m.group(0)}' violates 64B AVX-512 strip invariant"
            )

    notes.append(
        f"Source audit scanned {len(all_files)} codec/v3/ file(s), {len(declared_slots)} indirect kernel slot(s)."
    )
    return errors, notes


def check_stack_usage_dir(
    build_dir: Path,
    *,
    max_worker_bytes: int = 12288,
    max_caller_bytes: int = 24576,
) -> Tuple[List[str], List[str]]:
    """Audit GCC/Clang -fstack-usage (.su) files under codec/v3/."""
    errors: List[str] = []
    notes: List[str] = []
    v3_root = build_dir / "codec" / "v3"
    search_root = v3_root if v3_root.exists() else build_dir
    su_files = sorted(search_root.rglob("*wh3_*.su"))
    if not su_files:
        return [f"No codec/v3/ .su stack-usage files found under {search_root} (compile with -fstack-usage)"], notes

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

    for su_p in su_files:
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
            qual = parts[2].strip().lower()
            total_fns += 1
            # GCC -fstack-usage emits "static" or "dynamic,bounded" (bounded stack realignment for AVX/AVX-512)
            # for compile-time-bounded frames, and bare "dynamic" / "*unbounded*" for VLAs / alloca().
            if qual not in ("static", "dynamic,bounded"):
                errors.append(f"{su_p}: forbidden {qual} stack frame in '{fn_desc}' ({frame_bytes} B)")
                continue
            is_caller_only = any(tok in fn_desc for tok in caller_only_tokens)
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

    notes.append(
        f"Stack audit scanned {len(su_files)} .su file(s), {total_fns} function(s): "
        f"max_worker_frame={max_worker_seen} B (<= {max_worker_bytes} B), "
        f"max_caller_frame={max_caller_seen} B (<= {max_caller_bytes} B)."
    )
    return errors, notes


def _make_full_passing_csv() -> str:
    hdr = (
        "regime,isa,K,S,loss_pct,threads,cold_enc_emit_gbs,warm_enc_emit_gbs,warm_prep_gbs,"
        "emit_batch_gbs,try_dec_gbs,full_dec_gbs,v2_enc_emit_gbs,v2_dec_gbs,"
        "v1_enc_emit_gbs,v1_dec_gbs,enc_arena_bytes,dec_arena_bytes,enc_ram_ratio,dec_ram_ratio,extra_pkts_v3,verified\n"
    )
    lines = [hdr]
    # Exact full strict-coverage matrix: S=1408 (1T, 8T, 63T) + S=65536 (1T, 8T)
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
                    ce = base_c * scale * lscale
                    we = base_w * scale * lscale
                    td = base_d * scale * lscale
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
                    ram = 1.088 if K <= 60000 else 1.096
                    lines.append(
                        f"{reg},AVX512_GFNI,{K},{S},{loss},{thr},{ce:.4f},{we:.4f},{we*1.1:.4f},{we*3.0:.4f},"
                        f"{td:.4f},{fd:.4f},{v2e:.4f},{v2d:.4f},{v1e:.4f},{v1d:.4f},"
                        f"100000,100000,2.1500,{ram:.4f},0,1\n"
                    )
    return "".join(lines)


def run_selftest() -> int:
    hdr = (
        "regime,isa,K,S,loss_pct,threads,cold_enc_emit_gbs,warm_enc_emit_gbs,warm_prep_gbs,"
        "emit_batch_gbs,try_dec_gbs,full_dec_gbs,v2_enc_emit_gbs,v2_dec_gbs,"
        "v1_enc_emit_gbs,v1_dec_gbs,enc_arena_bytes,dec_arena_bytes,enc_ram_ratio,dec_ram_ratio,extra_pkts_v3,verified\n"
    )
    checks = 0

    # 1. Full strict-coverage matrix + self-baseline MUST pass with 0 errors
    good_csv = _make_full_passing_csv()
    rows, by_key, errs = load_and_parse_csv(good_csv)
    assert not errs, f"good_csv parse failed: {errs}"
    g_errs, _ = check_csv_gates(rows, by_key, strict_coverage=True, baseline_by_key=by_key)
    assert not g_errs, f"good_csv falsely rejected: {g_errs}"
    checks += 1

    # 2. Strict parser rejection fixtures (NaN, Inf, zero, negative, duplicate, truncated, blank)
    parse_bad = [
        ("nan_metric", hdr + "Pc16,AVX512_GFNI,64,1408,50,1,NaN,5.0,6.0,20.0,4.0,3.8,1.5,1.2,2.5,1.0,10,10,2.0,1.08,0,1\n", "non-finite"),
        ("inf_metric", hdr + "Pc16,AVX512_GFNI,64,1408,50,1,4.0,inf,6.0,20.0,4.0,3.8,1.5,1.2,2.5,1.0,10,10,2.0,1.08,0,1\n", "non-finite"),
        ("zero_metric", hdr + "Pc16,AVX512_GFNI,64,1408,50,1,4.0,5.0,6.0,20.0,0.0,3.8,1.5,1.2,2.5,1.0,10,10,2.0,1.08,0,1\n", "non-positive"),
        ("neg_metric", hdr + "Pc16,AVX512_GFNI,64,1408,50,1,-1.0,5.0,6.0,20.0,4.0,3.8,1.5,1.2,2.5,1.0,10,10,2.0,1.08,0,1\n", "non-positive"),
        (
            "dup_key",
            hdr
            + "Pc16,AVX512_GFNI,64,1408,50,1,4.0,5.0,6.0,20.0,4.0,3.8,1.5,1.2,2.5,1.0,10,10,2.0,1.08,0,1\n"
            + "Pc16,AVX512_GFNI,64,1408,50,1,4.1,5.1,6.0,20.0,4.1,3.9,1.5,1.2,2.5,1.0,10,10,2.0,1.08,0,1\n",
            "duplicate key",
        ),
        ("header_only", hdr, "0 valid data rows"),
        ("dup_header", "K," + hdr + "64,Pc16,AVX512_GFNI,64,1408,50,1,4.0,5.0,6.0,20.0,4.0,3.8,1.5,1.2,2.5,1.0,10,10,2.0,1.08,0,1\n", "duplicate header"),
        ("unverified", hdr + "Pc16,AVX512_GFNI,64,1408,50,1,4.0,5.0,6.0,20.0,4.0,3.8,1.5,1.2,2.5,1.0,10,10,2.0,1.08,0,0\n", "verified=0 != 1"),
    ]
    for name, txt, needle in parse_bad:
        _, _, perrs = load_and_parse_csv(txt)
        assert any(needle in e for e in perrs), f"{name}: expected '{needle}' in {perrs}"
        checks += 1

    # 3. Gate-logic negative fixtures (EVERY BUG-08 / BUG-10 rule!)
    gate_bad = [
        (
            "incumbent_1t_dec_regression",
            hdr + "Pc16,AVX512_GFNI,4096,1408,50,1,4.20,4.50,5.0,20.0,1.50,1.40,1.62,1.66,2.12,1.16,500,500,2.0,1.08,0,1\n",
            "INCUMBENT TRY_DEC REGRESSION",
        ),
        (
            "incumbent_cold_enc_below_90pct_wh1",
            hdr + "Pc16,AVX512_GFNI,64,1408,50,1,2.50,4.50,5.0,20.0,4.00,3.80,1.50,1.30,3.20,1.00,500,500,2.0,1.08,0,1\n",
            "INCUMBENT COLD ENC REGRESSION",
        ),
        (
            "block_pc_warm_enc_hidden_by_cold",
            hdr + "Pc16,AVX512_GFNI,4096,1408,50,1,5.00,3.50,5.0,20.0,4.10,3.80,1.62,1.66,2.12,1.16,500,500,2.0,1.08,0,1\n",
            "BLOCK_PC WARM ENC FLOOR REGRESSION",
        ),
        (
            "l10_l99_decode_cliff",
            hdr
            + "Pc16,AVX512_GFNI,4096,1408,10,1,4.50,4.80,5.0,20.0,4.35,4.10,1.98,0.79,2.38,1.26,500,500,2.0,1.08,0,1\n"
            + "Pc16,AVX512_GFNI,4096,1408,99,1,3.90,4.20,5.0,20.0,2.80,2.60,1.66,1.39,1.88,1.12,500,500,2.0,1.08,0,1\n",
            "L10->L99 DECODE CLIFF",
        ),
        (
            "missing_l99_partner",
            hdr + "Pc16,AVX512_GFNI,4096,1408,10,1,4.50,4.80,5.0,20.0,4.35,4.10,1.98,0.79,2.38,1.26,500,500,2.0,1.08,0,1\n",
            "missing L99 partner",
        ),
        (
            "bug10_4k_warm_enc_cliff",
            hdr
            + "Pc16,AVX512_GFNI,4096,1408,10,1,4.50,7.00,7.5,20.0,4.50,4.00,1.98,0.79,2.38,1.26,500,500,2.0,1.08,0,1\n"
            + "Pc16,AVX512_GFNI,4096,1408,99,1,3.90,4.80,6.5,20.0,3.80,3.50,1.66,1.39,1.88,1.12,500,500,2.0,1.08,0,1\n",
            "BUG-10 4K WARM ENC L99/L10 CLIFF",
        ),
        (
            "mt_missing_1t_partner",
            hdr + "Pc16,AVX512_GFNI,4096,1408,50,8,8.00,12.00,14.0,40.0,9.00,7.00,0,0,0,0,500,500,2.0,1.40,0,1\n",
            "missing paired 1T row",
        ),
        (
            "mt_serial_regression",
            hdr
            + "Pc16,AVX512_GFNI,4096,1408,50,1,4.20,4.50,5.0,20.0,3.98,3.70,1.62,1.66,2.12,1.16,500,500,2.0,1.08,0,1\n"
            + "Pc16,AVX512_GFNI,4096,1408,50,63,4.30,4.60,5.0,20.0,4.50,4.10,0,0,0,0,500,500,2.0,1.40,0,1\n",
            "MT SCALING REGRESSION",
        ),
        (
            "ram_pc16_over_1_09",
            hdr + "Pc16,AVX512_GFNI,16384,1408,50,1,2.80,3.20,3.8,10.0,2.80,2.50,1.30,1.06,1.18,0.66,500,500,2.0,1.0950,0,1\n",
            "1T ZERO-COPY RAM REGRESSION",
        ),
        (
            "ram_pc32_over_1_10",
            hdr + "Pc32,AVX512_GFNI,262144,1408,50,1,1.10,1.40,1.6,4.0,1.20,1.05,0,0,0,0,500,500,2.0,1.1050,0,1\n",
            "1T ZERO-COPY RAM REGRESSION",
        ),
    ]
    for name, txt, needle in gate_bad:
        b_rows, b_map, b_perrs = load_and_parse_csv(txt)
        assert not b_perrs, f"{name}: unexpected parse err {b_perrs}"
        b_errs, _ = check_csv_gates(b_rows, b_map)
        assert any(needle in e for e in b_errs), f"{name}: expected '{needle}' in {b_errs}"
        checks += 1

    # 4. Pinned baseline CSV negative fixtures (> 5% drop & deleted row)
    base_txt = hdr + "Pc16,AVX512_GFNI,64,1408,50,1,4.00,5.00,6.0,20.0,4.00,3.80,1.50,1.20,2.50,1.00,10,10,2.0,1.08,0,1\n"
    cand_drop = hdr + "Pc16,AVX512_GFNI,64,1408,50,1,4.00,5.00,6.0,20.0,3.70,3.80,1.50,1.20,2.50,1.00,10,10,2.0,1.08,0,1\n"
    _, bmap, _ = load_and_parse_csv(base_txt)
    crows, cmap, _ = load_and_parse_csv(cand_drop)
    be, _ = check_csv_gates(crows, cmap, baseline_by_key=bmap)
    assert any("PINNED BASELINE REGRESSION try_dec" in e for e in be), f"missed 7.5% baseline drop: {be}"
    be_empty, _ = check_csv_gates(crows, cmap, baseline_by_key={})
    assert any("0 rows" in e for e in be_empty), f"missed empty baseline: {be_empty}"
    checks += 2

    # 5. Source invariant fixtures (strict indirect-only slot, #if 0, raw string, GF16/GF32/Cauchy, strip width)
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
            "  constexpr size_t kStripBytes = 32u;\n"
            "  uint16_t x = gf16_mul_ref(1, 2);\n"
            "  uint32_t y = gf32_inv_ref(3);\n"
            "}\n",
            encoding="utf-8",
        )
        s_errs, _ = check_source_invariants(root)
        assert any("intra_only_op" in e for e in s_errs), f"missed intra-TU direct-only slot: {s_errs}"
        assert any("ifdef_dead_op" in e for e in s_errs), f"missed #if 0 dead slot: {s_errs}"
        assert any("else_dead_op" in e for e in s_errs), f"missed #if 1 #else dead slot: {s_errs}"
        assert not any("after_digsep_live_op" in e for e in s_errs), f"digit separator broke lexer: {s_errs}"
        assert any("rawstr_dead_op" in e for e in s_errs), f"missed raw-string fake caller: {s_errs}"
        assert not any("leaf_test_only" in e for e in s_errs), f"falsely flagged Wh3IsaTestHooks: {s_errs}"
        assert any("gf16_mul_ref" in e for e in s_errs), f"missed GF(2^16): {s_errs}"
        assert any("kStripBytes = 32u" in e for e in s_errs), f"missed kStripBytes=32u: {s_errs}"
        checks += 8

        # 6. Stack usage .su fixtures
        bdir = root / "build" / "codec" / "v3"
        bdir.mkdir(parents=True)
        (bdir / "wh3_pencil_solver.cpp.su").write_text(
            "wh3_pencil_solver.cpp:10:1:decode_strip_worker\t4096\tstatic\n"
            "wh3_pencil_solver.cpp:15:1:avx512_aligned_worker\t2048\tdynamic,bounded\n"
            "wh3_pencil_solver.cpp:20:1:wirehair_v3_decoder_try_decode\t18000\tstatic\n",
            encoding="utf-8",
        )
        ok_st, _ = check_stack_usage_dir(root / "build")
        assert not ok_st, f"valid .su rejected: {ok_st}"
        (bdir / "wh3_bad.cpp.su").write_text(
            "wh3_bad.cpp:1:1:bad_worker\t12800\tdynamic,bounded\n"
            "wh3_bad.cpp:2:1:bad_vla\t128\tdynamic\n",
            encoding="utf-8",
        )
        bad_st, _ = check_stack_usage_dir(root / "build")
        assert any("12800 B" in e for e in bad_st), f"missed >12KiB dynamic,bounded worker frame: {bad_st}"
        assert any("forbidden dynamic stack frame" in e for e in bad_st), f"missed VLA dynamic frame: {bad_st}"
        checks += 3

    print(
        f"PASS: verify_perf_gates.py --selftest-only clean ({checks}/{checks} checks: "
        "NaN/Inf/dup CSV, incumbent cold/warm, BLOCK_PC, L10->L99 + 4K WarmE cliffs, MT, RAM, "
        "baseline 5%, indirect-only slots, C++20 #if-0/raw-string, GF8/16/32, strip-width & .su stack)."
    )
    return 0


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="Fail-closed Wirehair V3 performance, source & stack invariant gate.")
    ap.add_argument("csv_paths", nargs="*", type=Path, help="Benchmark CSV file(s) to gate.")
    ap.add_argument("--selftest-only", action="store_true", help="Run built-in positive/negative self-tests and exit.")
    ap.add_argument("--check-source", type=Path, default=None, help="Audit codec/v3/ source invariants at repo root.")
    ap.add_argument("--check-stack-dir", type=Path, default=None, help="Audit codec/v3/ .su stack usage in build dir.")
    ap.add_argument("--baseline-csv", type=Path, default=None, help="Pinned baseline CSV for <= 5% non-regression gate.")
    ap.add_argument("--max-baseline-regress", type=float, default=0.05, help="Max drop vs --baseline-csv (default: 0.05).")
    ap.add_argument("--pc-ratio", type=float, default=0.90, help="Min fraction of Serval BLOCK_PC 1T (default: 0.90).")
    ap.add_argument("--max-cliff", type=float, default=0.30, help="Max L10->L99 decode drop fraction (default: 0.30).")
    ap.add_argument("--mt-min-speedup", type=float, default=1.50, help="Min MT speedup over 1T at K>=1024, S>=1408 (default: 1.50).")
    ap.add_argument("--max-ram-pc16", type=float, default=1.0900, help="Max 1T zero-copy RAM ratio for 4K..60K (default: 1.0900).")
    ap.add_argument("--max-ram-pc32", type=float, default=1.1000, help="Max 1T zero-copy RAM ratio for 65K..262K (default: 1.1000).")
    ap.add_argument("--no-ram-gate", action="store_true", help="Disable default 1T zero-copy RAM ratio gate.")
    ap.add_argument("--strict-coverage", action="store_true", help="Require complete 1T/8T/63T x S={1408,65536} x L{10,50,99} matrix.")
    args = ap.parse_args(argv)

    if args.selftest_only:
        return run_selftest()

    if not args.csv_paths and args.check_source is None and args.check_stack_dir is None:
        ap.error("Provide at least one CSV path, --check-source <repo>, --check-stack-dir <build>, or --selftest-only")
    if args.baseline_csv is not None and not args.csv_paths:
        ap.error("--baseline-csv requires at least one candidate CSV path to compare against")

    all_errors: List[str] = []
    all_notes: List[str] = []

    baseline_map: Optional[Dict[RowKey, ParsedRow]] = None
    if args.baseline_csv is not None:
        if not args.baseline_csv.is_file():
            all_errors.append(f"Baseline CSV file not found: {args.baseline_csv}")
        else:
            _, bmap, berrs = load_and_parse_csv(args.baseline_csv.read_text(encoding="utf-8"))
            all_errors.extend(f"{args.baseline_csv}: {e}" for e in berrs)
            baseline_map = bmap

    for csv_path in args.csv_paths:
        if not csv_path.is_file():
            all_errors.append(f"CSV file not found: {csv_path}")
            continue
        rows, by_key, p_errs = load_and_parse_csv(csv_path.read_text(encoding="utf-8"))
        all_errors.extend(f"{csv_path}: {e}" for e in p_errs)
        if rows:
            g_errs, g_notes = check_csv_gates(
                rows,
                by_key,
                pc_ratio=args.pc_ratio,
                max_cliff=args.max_cliff,
                mt_min_speedup=args.mt_min_speedup,
                max_ram_pc16=None if args.no_ram_gate else args.max_ram_pc16,
                max_ram_pc32=None if args.no_ram_gate else args.max_ram_pc32,
                strict_coverage=args.strict_coverage,
                baseline_by_key=baseline_map,
                baseline_max_regress=args.max_baseline_regress,
            )
            all_errors.extend(f"{csv_path}: {e}" for e in g_errs)
            all_notes.extend(f"{csv_path}: {n}" for n in g_notes)

    if args.check_source is not None:
        s_errs, s_notes = check_source_invariants(args.check_source)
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
