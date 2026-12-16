#!/usr/bin/env python3
"""Fail-closed Performance Non-Regression & Spec-Fidelity Gate for Wirehair V3 (Pure-Binary BLOCK_PC).

Enforces every permanent anti-regression invariant from postmortem_wirehair_v3_regression.md:
  1. Bit-exactness: every CSV row must have verified == 1.
  2. Incumbent Supremacy (K <= 60,000, S in {1408, 65536}, Loss in {10, 50, 99}):
     - 1T: warm_enc_emit_gbs >= max(v1_enc, v2_enc), cold_enc_emit_gbs >= 0.90 * v2_enc
           (per Postmortem §5.1), try_dec_gbs >= max(v1_dec, v2_dec),
           AND full_dec_gbs >= max(v1_dec, v2_dec).
     - MT (threads > 1, e.g. 8T / 63T):
           mt_enc >= max(v1_enc, v2_enc), mt_try_dec > max(v1_dec, v2_dec),
           mt_full_dec > max(v1_dec, v2_dec), AND mt_try_dec >= 1.50 * 1t_try_dec
           for K >= 1,024 and S >= 1,408.
  3. Serval v2 BLOCK_PC Non-Regression Floor (S = 1,408 B, 1T, AVX512_GFNI):
     - >= 0.90x verified Serval BLOCK_PC 1T encode & decode at K in {1024, 4096, 16384}
       (with explicit >= 3.60 GB/s at 1K..4K L50 and >= 2.20 GB/s at 16K),
       plus scaling floors at K in {65536, 262144}.
  4. Loss-Rate Cliff Detector:
     - Fails if try_dec_gbs(L99) < 0.70 * try_dec_gbs(L10) (i.e. > 30% drop) at any K >= 1,024
       for the same (isa, S, threads).
  5. Optional Source Structural Audit (--check-source <repo_root>):
     - Zero dead kernel function-pointer slots in codec/v3/ kernel table.
     - Zero GF(2^8) / Cauchy math in codec/v3/.
     - Minimum 64 B AVX-512 strip width (never 32 B!).

Exits 0 ONLY when ALL applicable checks pass with 0 violations; exits non-zero otherwise.
"""

from __future__ import annotations

import argparse
import csv
import io
import re
import sys
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

# Verified same-host AMD Threadripper 9980X (AVX-512+GFNI, PGO OFF, S=1408 B, 1T)
# Serval v2 BLOCK_PC reference baselines from /home/catid/stream/results/serval_v2_benchmarks.csv:
#   (K, loss_bucket) -> (enc_gbs, dec_gbs)
# Note: Serval CSV measured L5/L50/L99; L10 is benchmarked against L50/L5 conservatively.
SERVAL_BLOCK_PC_REF_1T_1408: Dict[Tuple[int, int], Tuple[float, float]] = {
    (1024, 10):  (4.5510, 4.3192),  # conservative floor (Serval L5 was 4.9127 / 4.6136)
    (1024, 50):  (4.5510, 4.3192),
    (1024, 99):  (4.2008, 4.0290),
    (4096, 10):  (4.1901, 3.9752),  # conservative floor (Serval L5 was 4.4742 / 4.3489)
    (4096, 50):  (4.1901, 3.9752),
    (4096, 99):  (3.8948, 3.6428),
    (16384, 10): (2.6544, 2.7371),  # conservative floor (Serval L5 was 2.9207 / 2.8496)
    (16384, 50): (2.6544, 2.7371),
    (16384, 99): (2.4038, 2.5975),
}

# Hard minimum 1T decode floors at S=1408 B on AVX512_GFNI (from #3178 & Postmortem §5.1):
# (K, loss_pct) -> min_try_dec_gbs
HARD_MIN_DEC_1T_1408: Dict[Tuple[int, int], float] = {
    (1024, 10):   3.60,
    (1024, 50):   3.60,
    (1024, 99):   3.60,
    (4096, 10):   3.60,
    (4096, 50):   3.60,
    (4096, 99):   3.28,  # 0.90 * 3.6428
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
    "try_dec_gbs",
    "full_dec_gbs",
    "v2_enc_emit_gbs",
    "v2_dec_gbs",
    "v1_enc_emit_gbs",
    "v1_dec_gbs",
    "verified",
)


def _norm_isa(raw: str) -> str:
    return raw.strip().upper().replace("-", "_")


def _to_int(row: Dict[str, str], key: str) -> int:
    return int(row[key].strip())


def _to_float(row: Dict[str, str], key: str) -> float:
    v = row.get(key, "").strip()
    if not v:
        return 0.0
    return float(v)


def load_csv_rows(text: str) -> Tuple[List[Dict[str, str]], List[str]]:
    errors: List[str] = []
    reader = csv.DictReader(io.StringIO(text))
    if reader.fieldnames is None:
        return [], ["CSV is empty or missing header row"]
    missing = [c for c in REQUIRED_COLUMNS if c not in reader.fieldnames]
    if missing:
        return [], [f"CSV missing required column(s): {missing}"]
    rows = [r for r in reader if any((v or "").strip() for v in r.values())]
    if not rows:
        errors.append("CSV contains 0 data rows")
    return rows, errors


def check_csv_gates(
    rows: Sequence[Dict[str, str]],
    *,
    pc_ratio: float = 0.90,
    max_cliff: float = 0.30,
    mt_min_speedup: float = 1.50,
    cold_v2_ratio: float = 0.90,
    strict_cold_beats_v12: bool = False,
    max_ram_ratio: Optional[float] = None,
    strict_coverage: bool = False,
) -> Tuple[List[str], List[str]]:
    """Return (errors, summaries)."""
    errors: List[str] = []
    notes: List[str] = []

    # Index 1T rows by (isa, K, S, loss_pct) for incumbent & MT joins, and all rows by (isa, K, S, threads, loss_pct)
    by_key: Dict[Tuple[str, int, int, int, int], Dict[str, str]] = {}
    incumbent_by_shape: Dict[Tuple[str, int, int, int], Tuple[float, float, float]] = {}

    for idx, row in enumerate(rows, start=2):
        try:
            isa = _norm_isa(row["isa"])
            K = _to_int(row, "K")
            S = _to_int(row, "S")
            loss = _to_int(row, "loss_pct")
            thr = _to_int(row, "threads")
            verified = _to_int(row, "verified")
            v1_enc = _to_float(row, "v1_enc_emit_gbs")
            v1_dec = _to_float(row, "v1_dec_gbs")
            v2_enc = _to_float(row, "v2_enc_emit_gbs")
            v2_dec = _to_float(row, "v2_dec_gbs")
        except (KeyError, ValueError) as exc:
            errors.append(f"Row {idx}: malformed numeric field: {exc}")
            continue

        if verified != 1:
            errors.append(f"Row {idx} ({isa} K={K} S={S} L{loss} {thr}T): verified={verified} != 1")

        by_key[(isa, K, S, thr, loss)] = row
        if thr == 1 and K <= 60000:
            max_enc = max(v1_enc, v2_enc)
            max_dec = max(v1_dec, v2_dec)
            if max_enc > 0.0 or max_dec > 0.0:
                incumbent_by_shape[(isa, K, S, loss)] = (max_enc, max_dec, v2_enc)

    # 1. Per-row gates: Incumbent supremacy, BLOCK_PC floor, MT scaling, optional RAM ratio
    checked_incumbent = 0
    checked_pc_floor = 0
    checked_mt = 0

    for idx, row in enumerate(rows, start=2):
        try:
            isa = _norm_isa(row["isa"])
            K = _to_int(row, "K")
            S = _to_int(row, "S")
            loss = _to_int(row, "loss_pct")
            thr = _to_int(row, "threads")
            cold_enc = _to_float(row, "cold_enc_emit_gbs")
            warm_enc = _to_float(row, "warm_enc_emit_gbs")
            try_dec = _to_float(row, "try_dec_gbs")
            full_dec = _to_float(row, "full_dec_gbs")
            v1_enc = _to_float(row, "v1_enc_emit_gbs")
            v1_dec = _to_float(row, "v1_dec_gbs")
            v2_enc = _to_float(row, "v2_enc_emit_gbs")
            v2_dec = _to_float(row, "v2_dec_gbs")
            dec_ram = _to_float(row, "dec_ram_ratio")
        except (KeyError, ValueError):
            continue

        tag = f"Row {idx} ({isa} K={K} S={S} L{loss} {thr}T)"

        if max_ram_ratio is not None and dec_ram > 0.0 and K >= 1024 and S >= 1408:
            if dec_ram > max_ram_ratio:
                errors.append(f"{tag}: dec_ram_ratio={dec_ram:.4f}x exceeds max {max_ram_ratio:.4f}x")

        # 1a. Incumbent supremacy gate for K <= 60,000, loss in {10, 50, 99}
        if K <= 60000 and loss in (10, 50, 99) and S in (1408, 65536):
            inc_enc = max(v1_enc, v2_enc)
            inc_dec = max(v1_dec, v2_dec)
            inc_v2_enc = v2_enc
            if thr > 1 and (inc_enc <= 0.0 or inc_dec <= 0.0):
                # Inherit 1T incumbent baselines for the same (isa, K, S, loss)
                base_inc = incumbent_by_shape.get((isa, K, S, loss))
                if base_inc is not None:
                    inc_enc, inc_dec, inc_v2_enc = base_inc

            if thr == 1 and (inc_enc <= 0.0 or inc_dec <= 0.0) and isa == "AVX512_GFNI":
                errors.append(
                    f"{tag}: missing WH1/WH2 incumbent baselines (v1={v1_enc:.2f}/{v1_dec:.2f}, v2={v2_enc:.2f}/{v2_dec:.2f})"
                )
            elif inc_enc > 0.0 or inc_dec > 0.0:
                checked_incumbent += 1
                if inc_enc > 0.0:
                    if warm_enc < inc_enc:
                        errors.append(
                            f"{tag}: INCUMBENT ENC REGRESSION warm_enc={warm_enc:.3f} GB/s < max(WH1,WH2)={inc_enc:.3f} GB/s"
                        )
                    if strict_cold_beats_v12 and cold_enc < inc_enc:
                        errors.append(
                            f"{tag}: INCUMBENT COLD ENC REGRESSION cold_enc={cold_enc:.3f} GB/s < max(WH1,WH2)={inc_enc:.3f} GB/s"
                        )
                if inc_v2_enc > 0.0 and cold_enc < cold_v2_ratio * inc_v2_enc:
                    errors.append(
                        f"{tag}: INCUMBENT COLD ENC REGRESSION cold_enc={cold_enc:.3f} GB/s < {cold_v2_ratio:.2f}x WH2 ({cold_v2_ratio * inc_v2_enc:.3f} GB/s)"
                    )
                if inc_dec > 0.0:
                    if try_dec < inc_dec:
                        errors.append(
                            f"{tag}: INCUMBENT TRY_DEC REGRESSION try_dec={try_dec:.3f} GB/s < max(WH1,WH2)={inc_dec:.3f} GB/s"
                        )
                    if full_dec < inc_dec:
                        errors.append(
                            f"{tag}: INCUMBENT FULL_DEC REGRESSION full_dec={full_dec:.3f} GB/s < max(WH1,WH2)={inc_dec:.3f} GB/s"
                        )

        # 1b. Serval BLOCK_PC Non-Regression Floor (S = 1408, 1T, AVX512_GFNI)
        if isa == "AVX512_GFNI" and thr == 1 and S == 1408:
            ref = SERVAL_BLOCK_PC_REF_1T_1408.get((K, loss))
            if ref is not None:
                checked_pc_floor += 1
                ref_enc, ref_dec = ref
                enc_floor = pc_ratio * ref_enc
                dec_floor = pc_ratio * ref_dec
                best_enc = max(cold_enc, warm_enc)
                if best_enc < enc_floor:
                    errors.append(
                        f"{tag}: BLOCK_PC ENC FLOOR REGRESSION best_enc={best_enc:.3f} GB/s "
                        f"< {pc_ratio:.2f}x BLOCK_PC ({enc_floor:.3f} GB/s, ref={ref_enc:.3f})"
                    )
                if try_dec < dec_floor:
                    errors.append(
                        f"{tag}: BLOCK_PC DEC FLOOR REGRESSION try_dec={try_dec:.3f} GB/s "
                        f"< {pc_ratio:.2f}x BLOCK_PC ({dec_floor:.3f} GB/s, ref={ref_dec:.3f})"
                    )
            hard_dec = HARD_MIN_DEC_1T_1408.get((K, loss))
            if hard_dec is not None:
                if ref is None:
                    checked_pc_floor += 1
                if try_dec < hard_dec:
                    errors.append(
                        f"{tag}: HARD DEC FLOOR REGRESSION try_dec={try_dec:.3f} GB/s < floor {hard_dec:.3f} GB/s"
                    )

        # 1c. Multi-thread scaling gate (threads > 1 vs 1T for K >= 1024, S >= 1408)
        if thr > 1 and K >= 1024 and S >= 1408:
            row_1t = by_key.get((isa, K, S, 1, loss))
            if row_1t is not None:
                checked_mt += 1
                t1_dec = _to_float(row_1t, "try_dec_gbs")
                if t1_dec > 0.0 and try_dec < mt_min_speedup * t1_dec:
                    errors.append(
                        f"{tag}: MT SCALING REGRESSION try_dec={try_dec:.3f} GB/s "
                        f"< {mt_min_speedup:.2f}x 1T ({mt_min_speedup * t1_dec:.3f} GB/s, 1T={t1_dec:.3f})"
                    )

    # 2. Loss-Rate Cliff Detector (L10 -> L99 drop <= max_cliff, i.e. L99 >= (1 - max_cliff) * L10)
    checked_cliffs = 0
    seen_groups = sorted({(k[0], k[1], k[2], k[3]) for k in by_key.keys() if k[1] >= 1024})
    for isa, K, S, thr in seen_groups:
        r10 = by_key.get((isa, K, S, thr, 10))
        r99 = by_key.get((isa, K, S, thr, 99))
        if r10 is None or r99 is None:
            continue
        checked_cliffs += 1
        d10 = _to_float(r10, "try_dec_gbs")
        d99 = _to_float(r99, "try_dec_gbs")
        min_ratio = 1.0 - max_cliff
        if d10 > 0.0 and d99 < min_ratio * d10:
            drop_pct = (1.0 - (d99 / d10)) * 100.0
            errors.append(
                f"({isa} K={K} S={S} {thr}T): L10->L99 DECODE CLIFF {d10:.3f} -> {d99:.3f} GB/s "
                f"(-{drop_pct:.1f}% > {max_cliff * 100.0:.0f}% limit)"
            )

    # 3. Optional strict coverage check (ensures benchmark sweep cannot cherry-pick L10-only!)
    if strict_coverage:
        req_ks = (64, 1024, 4096, 16384, 60000)
        for K in req_ks:
            for loss in (10, 50, 99):
                if ("AVX512_GFNI", K, 1408, 1, loss) not in by_key:
                    errors.append(f"Strict coverage: missing required 1T row (AVX512_GFNI, K={K}, S=1408, L{loss})")

    notes.append(
        f"Checked {len(rows)} CSV row(s): incumbent_cells={checked_incumbent}, "
        f"block_pc_floor_cells={checked_pc_floor}, mt_scaling_cells={checked_mt}, "
        f"l10_l99_cliff_pairs={checked_cliffs}."
    )
    return errors, notes


def check_source_invariants(repo_root: Path) -> Tuple[List[str], List[str]]:
    """Structural anti-regression checks on codec/v3/:
    1. Zero dead kernel function-pointer slots in Wh3*KernelTable.
    2. Zero GF(2^8) / Cauchy math in codec/v3/.
    3. Zero 32-byte strip caps (must be >= 64 B strips for AVX-512).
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

    file_texts: Dict[Path, str] = {}
    for p in all_files:
        file_texts[p] = p.read_text(encoding="utf-8", errors="replace")

    # 1. Parse function-pointer slots from any *KernelTable struct under codec/v3/
    kt_struct_re = re.compile(r"struct\s+(?:alignas\([^)]*\)\s+)?([A-Za-z0-9_]*KernelTable)\s*\{(.*?)\};", re.S)
    fp_slot_re = re.compile(r"\(\s*\*\s*([A-Za-z_][A-Za-z0-9_]*)\s*\)\s*\(")
    declared_slots: List[Tuple[str, str]] = []
    for p, txt in file_texts.items():
        # Strip comments for clean parsing
        clean = re.sub(r"/\*.*?\*/", "", txt, flags=re.S)
        clean = re.sub(r"//[^\n]*", "", clean)
        for sm in kt_struct_re.finditer(clean):
            sname = sm.group(1)
            body = sm.group(2)
            for fm in fp_slot_re.finditer(body):
                declared_slots.append((sname, fm.group(1)))

    if not declared_slots:
        errors.append(f"{v3_dir}: could not find any *KernelTable function-pointer slots to audit")
    else:
        # Non-kernel registration code (or any `->slot(` / `.slot(` call anywhere in codec/v3/)
        non_reg_texts = [
            re.sub(r"//[^\n]*", "", re.sub(r"/\*.*?\*/", "", txt, flags=re.S))
            for txt in file_texts.values()
        ]
        joined = "\n".join(non_reg_texts)
        dead_slots: List[str] = []
        for sname, slot in declared_slots:
            # 1) Indirect call via kernel table (`->slot(` or `.slot(`)
            indirect_re = re.compile(rf"(?:->|\.)\s*{re.escape(slot)}\s*\(")
            if indirect_re.search(joined):
                continue
            # 2) Direct zero-overhead intra-TU SIMD leaf call (`<isa>_<slot>(` NOT preceded by a return type definition)
            direct_call_re = re.compile(
                rf"(?<![A-Za-z0-9_&*])[A-Za-z0-9_]+_{re.escape(slot)}\s*\([^;{{}}]*\)\s*(?:;|\)|\|\||&&|==|!=|\?)"
            )
            if direct_call_re.search(joined):
                continue
            dead_slots.append(f"{sname}::{slot}")
        if dead_slots:
            errors.append(
                f"Dead SIMD kernel table slot(s) with 0 production callers in codec/v3/: {dead_slots}"
            )

    # 2. Pure-binary invariant: zero GF(2^8) / Cauchy math in codec/v3/
    forbidden_gf8_re = re.compile(
        r"\b(?:gf8_mul[A-Za-z0-9_]*|gf8_inv[A-Za-z0-9_]*|gf256_[A-Za-z0-9_]*|"
        r"r0_gf8_[A-Za-z0-9_]*|r0_cauchy[A-Za-z0-9_]*|WH3_GFNI_MUL_MAT_11[BD]|"
        r"vgf2p8mulb|_mm(?:256|512)?_gf2p8mul_epi8|_mm(?:256|512)?_gf2p8affineinv_epi64_epi8)\b",
        re.IGNORECASE,
    )
    for p, txt in file_texts.items():
        clean = re.sub(r"/\*.*?\*/", "", txt, flags=re.S)
        clean = re.sub(r"//[^\n]*", "", clean)
        m = forbidden_gf8_re.search(clean)
        if m:
            errors.append(f"{p.relative_to(repo_root)}: forbidden GF(2^8)/Cauchy symbol '{m.group(0)}' in pure-binary codec/v3/")

    # 3. Minimum 64 B strip cap check (catch regression back to 32 B strips)
    bad_strip_re = re.compile(r"\b(?:out_strip_cap|strip_cap)\s*=\s*(?:16|32)u?\b")
    for p, txt in file_texts.items():
        clean = re.sub(r"/\*.*?\*/", "", txt, flags=re.S)
        clean = re.sub(r"//[^\n]*", "", clean)
        m = bad_strip_re.search(clean)
        if m:
            errors.append(f"{p.relative_to(repo_root)}: sub-64B strip cap '{m.group(0)}' violates 64B AVX-512 strip invariant")

    notes.append(
        f"Source audit scanned {len(all_files)} codec/v3/ file(s), {len(declared_slots)} kernel slot(s)."
    )
    return errors, notes


def run_selftest() -> int:
    hdr = (
        "regime,isa,K,S,loss_pct,threads,cold_enc_emit_gbs,warm_enc_emit_gbs,warm_prep_gbs,"
        "emit_batch_gbs,try_dec_gbs,full_dec_gbs,v2_enc_emit_gbs,v2_dec_gbs,"
        "v1_enc_emit_gbs,v1_dec_gbs,enc_arena_bytes,dec_arena_bytes,enc_ram_ratio,dec_ram_ratio,extra_pkts_v3,verified\n"
    )
    # 1. Clean passing sweep (pure-binary BLOCK_PC targets beating WH1/WH2 and >= 0.90x BLOCK_PC)
    good_csv = hdr + (
        "BLOCK_PC,AVX512_GFNI,64,1408,10,1,8.50,12.00,15.00,40.00,8.20,7.50,2.50,2.10,3.10,1.90,20000,20000,1.22,1.22,0,1\n"
        "BLOCK_PC,AVX512_GFNI,64,1408,50,1,8.10,11.50,14.50,40.00,7.80,7.10,2.40,2.00,2.90,1.80,20000,20000,1.22,1.22,0,1\n"
        "BLOCK_PC,AVX512_GFNI,64,1408,99,1,7.50,10.50,14.00,40.00,7.20,6.50,2.20,1.80,2.70,1.70,20000,20000,1.22,1.22,0,1\n"
        "BLOCK_PC,AVX512_GFNI,1024,1408,10,1,4.80,5.20,6.00,25.00,4.55,4.10,1.68,1.55,2.88,1.38,150000,150000,1.10,1.10,0,1\n"
        "BLOCK_PC,AVX512_GFNI,1024,1408,50,1,4.55,4.90,5.80,25.00,4.30,3.85,1.53,1.49,2.56,1.30,150000,150000,1.10,1.10,0,1\n"
        "BLOCK_PC,AVX512_GFNI,1024,1408,99,1,4.20,4.50,5.50,25.00,4.00,3.60,1.43,1.40,2.25,1.23,150000,150000,1.10,1.10,0,1\n"
        "BLOCK_PC,AVX512_GFNI,1024,1408,50,8,12.00,15.00,18.00,80.00,12.50,10.00,0,0,0,0,150000,150000,1.10,1.10,0,1\n"
        "BLOCK_PC,AVX512_GFNI,4096,1408,10,1,4.45,4.80,5.50,24.00,4.35,4.00,1.98,0.79,2.38,1.26,500000,500000,1.087,1.087,0,1\n"
        "BLOCK_PC,AVX512_GFNI,4096,1408,50,1,4.18,4.50,5.20,24.00,3.98,3.70,1.62,1.66,2.12,1.16,500000,500000,1.087,1.087,0,1\n"
        "BLOCK_PC,AVX512_GFNI,4096,1408,99,1,3.90,4.20,4.90,24.00,3.65,3.40,1.66,1.39,1.88,1.12,500000,500000,1.087,1.087,0,1\n"
        "BLOCK_PC,AVX512_GFNI,16384,1408,10,1,2.90,3.20,3.80,22.00,2.85,2.65,1.41,1.14,1.35,0.70,2400000,2400000,1.10,1.10,0,1\n"
        "BLOCK_PC,AVX512_GFNI,16384,1408,50,1,2.65,2.90,3.50,22.00,2.74,2.50,1.30,1.06,1.18,0.66,2400000,2400000,1.10,1.10,0,1\n"
        "BLOCK_PC,AVX512_GFNI,16384,1408,99,1,2.40,2.70,3.20,22.00,2.60,2.35,1.20,1.03,1.12,0.64,2400000,2400000,1.10,1.10,0,1\n"
        "BLOCK_PC,AVX512_GFNI,60000,1408,10,1,1.70,1.90,2.20,20.00,1.65,1.50,0.85,0.65,0.70,0.45,7500000,7500000,1.089,1.089,0,1\n"
        "BLOCK_PC,AVX512_GFNI,60000,1408,50,1,1.55,1.75,2.00,20.00,1.55,1.40,0.74,0.59,0.61,0.42,7500000,7500000,1.089,1.089,0,1\n"
        "BLOCK_PC,AVX512_GFNI,60000,1408,99,1,1.40,1.60,1.85,20.00,1.40,1.28,0.66,0.55,0.54,0.39,7500000,7500000,1.089,1.089,0,1\n"
    )
    rows, errs = load_csv_rows(good_csv)
    assert not errs, f"good_csv parse failed: {errs}"
    g_errs, _ = check_csv_gates(rows, strict_coverage=True)
    assert not g_errs, f"good_csv falsely rejected: {g_errs}"

    # 2. Negative fixtures — every single failure mode MUST be caught!
    bad_cases = [
        (
            "incumbent_1t_dec_regression",
            hdr + "R1-Flat,AVX512_GFNI,4096,1408,50,1,4.20,4.50,5.0,20.0,1.50,1.40,1.62,1.66,2.12,1.16,500000,500000,1.08,1.08,0,1\n",
            "INCUMBENT TRY_DEC REGRESSION",
        ),
        (
            "block_pc_floor_regression",
            hdr + "BLOCK_PC,AVX512_GFNI,4096,1408,50,1,4.20,4.50,5.0,20.0,2.80,2.60,1.62,1.66,2.12,1.16,500000,500000,1.08,1.08,0,1\n",
            "BLOCK_PC DEC FLOOR REGRESSION",
        ),
        (
            "l10_l99_cliff_regression",
            hdr
            + "BLOCK_PC,AVX512_GFNI,4096,1408,10,1,4.50,4.80,5.0,20.0,4.35,4.10,1.98,0.79,2.38,1.26,500000,500000,1.08,1.08,0,1\n"
            + "BLOCK_PC,AVX512_GFNI,4096,1408,99,1,3.90,4.20,5.0,20.0,2.80,2.60,1.66,1.39,1.88,1.12,500000,500000,1.08,1.08,0,1\n",
            "L10->L99 DECODE CLIFF",
        ),
        (
            "mt_serial_regression",
            hdr
            + "BLOCK_PC,AVX512_GFNI,4096,1408,50,1,4.20,4.50,5.0,20.0,3.98,3.70,1.62,1.66,2.12,1.16,500000,500000,1.08,1.08,0,1\n"
            + "BLOCK_PC,AVX512_GFNI,4096,1408,50,63,4.30,4.60,5.0,20.0,4.50,4.10,0,0,0,0,500000,500000,1.08,1.08,0,1\n",
            "MT SCALING REGRESSION",
        ),
        (
            "unverified_row",
            hdr + "BLOCK_PC,AVX512_GFNI,64,1408,50,1,8.10,11.50,14.5,40.0,7.80,7.10,2.40,2.00,2.90,1.80,20000,20000,1.22,1.22,0,0\n",
            "verified=0 != 1",
        ),
        (
            "incumbent_enc_regression",
            hdr + "BLOCK_PC,AVX512_GFNI,64,1408,50,1,2.00,2.10,14.5,40.0,7.80,7.10,2.40,2.00,2.90,1.80,20000,20000,1.22,1.22,0,1\n",
            "INCUMBENT ENC REGRESSION",
        ),
    ]
    for name, csv_txt, needle in bad_cases:
        b_rows, b_perrs = load_csv_rows(csv_txt)
        assert not b_perrs, f"{name}: unexpected parse err {b_perrs}"
        b_errs, _ = check_csv_gates(b_rows)
        assert any(needle in e for e in b_errs), f"{name}: expected '{needle}' in {b_errs}"

    # 3. Source invariant negative fixture test (dead slot, GF(2^8), 32B strip cap)
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        v3 = root / "codec" / "v3"
        v3.mkdir(parents=True)
        (v3 / "wh3_kernels.hpp").write_text(
            "struct Wh3KernelTable {\n"
            "  void (*live_op)(uint8_t*);\n"
            "  void (*plane_0transpose_mul_theta)(uint8_t*);\n"
            "};\n",
            encoding="utf-8",
        )
        (v3 / "wh3_solver.cpp").write_text(
            "void f(Wh3KernelTable* k) {\n"
            "  k->live_op(nullptr);\n"
            "  uint32_t out_strip_cap = 32u;\n"
            "  uint8_t x = gf8_mul_ref(1, 2);\n"
            "}\n",
            encoding="utf-8",
        )
        s_errs, _ = check_source_invariants(root)
        assert any("plane_0transpose_mul_theta" in e for e in s_errs), f"missed dead slot: {s_errs}"
        assert any("gf8_mul" in e for e in s_errs), f"missed GF(2^8): {s_errs}"
        assert any("strip cap" in e for e in s_errs), f"missed 32B strip cap: {s_errs}"

    print("PASS: verify_perf_gates.py --selftest-only clean (incumbent, BLOCK_PC floor, L10->L99 cliff, MT scaling, dead-slot & GF8 checks verified).")
    return 0


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="Fail-closed Wirehair V3 performance & pure-binary invariant gate.")
    ap.add_argument("csv_paths", nargs="*", type=Path, help="Benchmark CSV file(s) to gate.")
    ap.add_argument("--selftest-only", action="store_true", help="Run built-in positive/negative self-tests and exit.")
    ap.add_argument("--check-source", type=Path, default=None, help="Also audit codec/v3/ source invariants at repo root.")
    ap.add_argument("--pc-ratio", type=float, default=0.90, help="Minimum fraction of Serval BLOCK_PC 1T throughput (default: 0.90).")
    ap.add_argument("--max-cliff", type=float, default=0.30, help="Maximum allowed L10->L99 decode drop fraction (default: 0.30).")
    ap.add_argument("--mt-min-speedup", type=float, default=1.50, help="Minimum MT speedup over 1T at K>=1024, S>=1408 (default: 1.50).")
    ap.add_argument("--max-ram-ratio", type=float, default=None, help="Optional max decoder RAM ratio (M+arena)/M for K>=1024, S>=1408.")
    ap.add_argument("--strict-cold-beats-v12", action="store_true", help="Also require cold_enc >= max(WH1, WH2) (default enforces Postmortem §5.1 cold_enc >= 0.90x WH2 & warm_enc >= max(WH1, WH2)).")
    ap.add_argument("--strict-coverage", action="store_true", help="Require complete 1T K in {64,1024,4096,16384,60000} x L{10,50,99} coverage.")
    args = ap.parse_args(argv)

    if args.selftest_only:
        return run_selftest()

    if not args.csv_paths and args.check_source is None:
        ap.error("Provide at least one CSV path, --check-source <repo>, or --selftest-only")

    all_errors: List[str] = []
    all_notes: List[str] = []

    for csv_path in args.csv_paths:
        if not csv_path.is_file():
            all_errors.append(f"CSV file not found: {csv_path}")
            continue
        rows, p_errs = load_csv_rows(csv_path.read_text(encoding="utf-8"))
        all_errors.extend(f"{csv_path}: {e}" for e in p_errs)
        if rows:
            g_errs, g_notes = check_csv_gates(
                rows,
                pc_ratio=args.pc_ratio,
                max_cliff=args.max_cliff,
                mt_min_speedup=args.mt_min_speedup,
                strict_cold_beats_v12=args.strict_cold_beats_v12,
                max_ram_ratio=args.max_ram_ratio,
                strict_coverage=args.strict_coverage,
            )
            all_errors.extend(f"{csv_path}: {e}" for e in g_errs)
            all_notes.extend(f"{csv_path}: {n}" for n in g_notes)

    if args.check_source is not None:
        s_errs, s_notes = check_source_invariants(args.check_source)
        all_errors.extend(s_errs)
        all_notes.extend(s_notes)

    for n in all_notes:
        print(f"INFO: {n}")

    if all_errors:
        print(f"FAIL: verify_perf_gates.py detected {len(all_errors)} violation(s):", file=sys.stderr)
        for e in all_errors:
            print(f"  - {e}", file=sys.stderr)
        return 1

    print("PASS: verify_perf_gates.py — 0 regressions across all performance & pure-binary invariants.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
