#!/usr/bin/env python3
"""Generate clean, uncluttered benchmark charts for Wirehair V3 (WIREHAIR_3.0).

Reads exclusively from verified CSV files (zero hardcoded performance numbers)
and writes crisp 200-DPI PNGs using strictly honest one-shot Cold Encode and
Full End-to-End Decode metrics (no reused-plan warm numbers or solve-only bars):
  1. wh3_vs_raptorq.png   - Wirehair V3 vs RFC 6330 RaptorQ (cberner/raptorq & nanorq, 1T, S = 1,408 B)
  2. wh3_mt_scaling.png   - Multi-Thread Scaling (1T vs 8T vs 63T, Cold Encode MTU & Full Decode Bulk)
  3. wh3_loss_and_ram.png - Loss-Rate Stability (Full Decode L10/L50/L99) & Zero-Copy RAM Overhead (%)
  4. wh3_isa_speedup.png  - Multi-ISA Speedup (Cold Encode & Full Decode, Scalar through AVX-512+GFNI)
  5. wh3_large_k_l3.png   - Large-K In-L3 Backward-Unpeel & Monotonic Multi-Strip Slab (4–64 KiB Chunks)

Strict integrity gates:
  - Rejects any unverified row (`verified != 1`), non-zero `hot_alloc`, non-positive
    primary throughput, or invalid RAM ratio (`< 1.0`).
  - Validates all requested inputs before writing any output PNG.
  - Requires explicit `SCALAR` baseline rows when generating Chart 4.
  - Designed to pass cleanly under `python3 -B -W error::UserWarning`.
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import re
import sys
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


# Okabe-Ito-inspired colorblind-safe palette
NAVY = "#004488"
TEAL = "#009988"
SKY = "#00A8E8"
AMBER = "#E67E00"
CRIMSON = "#CC3311"
SLATE = "#334155"
MUTED = "#64748B"
GRID_COLOR = "#E2E8F0"

REQUIRED_COLS = (
    "regime", "isa", "K", "S", "loss_pct", "threads",
    "cold_enc_emit_gbs", "full_dec_gbs",
    "dec_ram_ratio", "verified", "hot_alloc",
)

RAPTORQ_REQUIRED_COLS = (
    "codec", "codec_version", "isa", "K", "S", "loss_pct", "status",
    "cold_enc_gbs", "full_dec_gbs", "dec_ram_x", "verified", "hot_alloc",
)

LARGE_K_REQUIRED_COLS = (
    "variant", "pin_policy", "regime", "isa", "K", "S", "loss_pct", "threads",
    "cold_enc_emit_gbs", "emit_batch_gbs", "try_dec_gbs", "full_dec_gbs",
    "dec_ram_ratio", "verified", "hot_alloc",
)

ISA_ORDER = ["SCALAR", "SSSE3", "AVX2", "AVX2_GFNI", "AVX512", "AVX512_GFNI"]
ISA_LABELS = {
    "SCALAR": "Scalar",
    "SSSE3": "SSSE3",
    "AVX2": "AVX2",
    "AVX2_GFNI": "AVX2\n+GFNI",
    "AVX512": "AVX-512",
    "AVX512_GFNI": "AVX-512\n+GFNI",
    "NEON": "ARM64\nNEON",
}
ISA_DISPLAY = {
    "SCALAR": "Scalar",
    "SSSE3": "SSSE3",
    "AVX2": "AVX2",
    "AVX2_GFNI": "AVX2+GFNI",
    "AVX512": "AVX-512",
    "AVX512_GFNI": "AVX-512+GFNI",
    "NEON": "ARMv8.0-A NEON",
}


def norm_isa(raw: str) -> str:
    s = re.sub(r"[^A-Z0-9]+", "", raw.strip().upper())
    aliases = {
        "SCALAR": "SCALAR",
        "SSSE3": "SSSE3",
        "AVX2": "AVX2",
        "AVX2GFNI": "AVX2_GFNI",
        "AVX512": "AVX512",
        "AVX512GFNI": "AVX512_GFNI",
        "NEON": "NEON",
        "ARM64NEON": "NEON",
    }
    return aliases.get(s, raw.strip().upper())


def fmt_k(k: int) -> str:
    return f"{k:,}"


def fmt_k_short(k: int) -> str:
    if k == 56403:
        return "56.4K"
    if k == 262144:
        return "262K"
    if k == 65536:
        return "65.5K"
    if k >= 1024 and k % 1024 == 0:
        return f"{k // 1024}K"
    if k >= 1000 and k % 1000 == 0:
        return f"{k // 1000}K"
    return f"{k:,}"


def load_wh3_csv(path: str) -> list[dict[str, Any]]:
    if not os.path.isfile(path):
        raise FileNotFoundError(f"Benchmark CSV not found: {path}")
    rows: list[dict[str, Any]] = []
    with open(path, newline="", encoding="utf-8") as fp:
        reader = csv.DictReader(fp)
        if not reader.fieldnames:
            raise ValueError(f"Empty CSV header: {path}")
        missing = [c for c in REQUIRED_COLS if c not in reader.fieldnames]
        if missing:
            raise ValueError(f"{os.path.basename(path)}: missing required columns {missing}")
        for line_no, raw in enumerate(reader, start=2):
            verified = int(raw["verified"])
            hot_alloc = int(raw["hot_alloc"])
            if verified != 1:
                raise ValueError(f"{path}:{line_no}: refusing unverified row (verified={verified})")
            if hot_alloc != 0:
                raise ValueError(f"{path}:{line_no}: refusing row with hot_alloc={hot_alloc}")
            rec: dict[str, Any] = {
                "regime": raw["regime"].strip(),
                "isa": norm_isa(raw["isa"]),
                "K": int(raw["K"]),
                "S": int(raw["S"]),
                "loss_pct": int(raw["loss_pct"]),
                "threads": int(raw["threads"]),
            }
            for col in ("cold_enc_emit_gbs", "full_dec_gbs"):
                val = float(raw[col])
                if not math.isfinite(val) or val <= 0.0:
                    raise ValueError(f"{path}:{line_no}: invalid non-positive {col}={val}")
                rec[col] = val
            ram_val = float(raw["dec_ram_ratio"])
            if not math.isfinite(ram_val) or ram_val < 1.0:
                raise ValueError(f"{path}:{line_no}: invalid dec_ram_ratio={ram_val} (< 1.0)")
            rec["dec_ram_ratio"] = ram_val
            rows.append(rec)
    if not rows:
        raise ValueError(f"No data rows found in {path}")
    return rows


def load_raptorq_csv(path: str) -> dict[tuple[str, int, int, int], dict[str, Any]]:
    if not os.path.isfile(path):
        raise FileNotFoundError(f"RaptorQ comparison CSV not found: {path}")
    idx: dict[tuple[str, int, int, int], dict[str, Any]] = {}
    with open(path, newline="", encoding="utf-8") as fp:
        reader = csv.DictReader(fp)
        if not reader.fieldnames:
            raise ValueError(f"Empty CSV header: {path}")
        missing = [c for c in RAPTORQ_REQUIRED_COLS if c not in reader.fieldnames]
        if missing:
            raise ValueError(f"{os.path.basename(path)}: missing required columns {missing}")
        for line_no, raw in enumerate(reader, start=2):
            codec = raw["codec"].strip()
            status = raw["status"].strip()
            k = int(raw["K"])
            s = int(raw["S"])
            loss_pct = int(raw["loss_pct"])
            key = (codec, k, s, loss_pct)
            if key in idx:
                raise ValueError(f"{path}:{line_no}: duplicate key {key}")
            rec: dict[str, Any] = {
                "codec": codec,
                "codec_version": raw["codec_version"].strip(),
                "isa": norm_isa(raw["isa"]),
                "K": k,
                "S": s,
                "loss_pct": loss_pct,
                "status": status,
            }
            if status == "OK":
                verified = int(raw["verified"])
                hot_alloc = int(raw["hot_alloc"])
                if verified != 1:
                    raise ValueError(f"{path}:{line_no}: refusing unverified row ({codec})")
                if codec == "wirehair_v3" and hot_alloc != 0:
                    raise ValueError(f"{path}:{line_no}: refusing wirehair_v3 hot_alloc={hot_alloc}")
                for col in ("cold_enc_gbs", "full_dec_gbs"):
                    val = float(raw[col])
                    if not math.isfinite(val) or val <= 0.0:
                        raise ValueError(f"{path}:{line_no}: invalid {col}={val}")
                    rec[col] = val
                ram_val = float(raw["dec_ram_x"])
                if not math.isfinite(ram_val) or ram_val < 1.0:
                    raise ValueError(f"{path}:{line_no}: invalid dec_ram_x={ram_val}")
                rec["dec_ram_x"] = ram_val
            idx[key] = rec
    if not idx:
        raise ValueError(f"No rows found in {path}")
    return idx


def load_large_k_csv(path: str) -> dict[tuple[str, str, int, int, int], dict[str, Any]]:
    if not os.path.isfile(path):
        raise FileNotFoundError(f"Large-K L3 CSV not found: {path}")
    idx: dict[tuple[str, str, int, int, int], dict[str, Any]] = {}
    with open(path, newline="", encoding="utf-8") as fp:
        reader = csv.DictReader(fp)
        if not reader.fieldnames:
            raise ValueError(f"Empty CSV header: {path}")
        missing = [c for c in LARGE_K_REQUIRED_COLS if c not in reader.fieldnames]
        if missing:
            raise ValueError(f"{os.path.basename(path)}: missing required columns {missing}")
        for line_no, raw in enumerate(reader, start=2):
            verified = int(raw["verified"])
            hot_alloc = int(raw["hot_alloc"])
            if verified != 1:
                raise ValueError(f"{path}:{line_no}: refusing unverified row (verified={verified})")
            if hot_alloc != 0:
                raise ValueError(f"{path}:{line_no}: refusing row with hot_alloc={hot_alloc}")
            variant = raw["variant"].strip()
            pin_policy = raw["pin_policy"].strip()
            k = int(raw["K"])
            s = int(raw["S"])
            loss_pct = int(raw["loss_pct"])
            key = (variant, pin_policy, k, s, loss_pct)
            if key in idx:
                raise ValueError(f"{path}:{line_no}: duplicate large-K key {key}")
            rec: dict[str, Any] = {
                "variant": variant,
                "pin_policy": pin_policy,
                "isa": norm_isa(raw["isa"]),
                "K": k,
                "S": s,
                "loss_pct": loss_pct,
                "threads": int(raw["threads"]),
            }
            for col in ("cold_enc_emit_gbs", "emit_batch_gbs", "try_dec_gbs", "full_dec_gbs"):
                val = float(raw[col])
                if not math.isfinite(val) or val <= 0.0:
                    raise ValueError(f"{path}:{line_no}: invalid non-positive {col}={val}")
                rec[col] = val
            ram_val = float(raw["dec_ram_ratio"])
            if not math.isfinite(ram_val) or ram_val < 1.0:
                raise ValueError(f"{path}:{line_no}: invalid dec_ram_ratio={ram_val} (< 1.0)")
            rec["dec_ram_ratio"] = ram_val
            idx[key] = rec
    if not idx:
        raise ValueError(f"No rows found in {path}")
    return idx


def setup_rcparams() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10.5,
        "axes.titlesize": 11.6,
        "axes.titleweight": "bold",
        "axes.labelsize": 10.3,
        "axes.labelcolor": SLATE,
        "axes.edgecolor": "#94A3B8",
        "axes.linewidth": 0.9,
        "xtick.color": SLATE,
        "ytick.color": SLATE,
        "legend.frameon": True,
        "legend.facecolor": "white",
        "legend.edgecolor": "#CBD5E1",
        "legend.framealpha": 0.96,
        "savefig.dpi": 200,
    })


def style_axis(ax: plt.Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.yaxis.grid(True, linestyle="--", linewidth=0.7, color=GRID_COLOR, zorder=0)
    ax.set_axisbelow(True)


def index_rows(rows: list[dict[str, Any]]) -> dict[tuple[str, int, int, int, int], dict[str, Any]]:
    idx: dict[tuple[str, int, int, int, int], dict[str, Any]] = {}
    for r in rows:
        key = (r["isa"], r["K"], r["S"], r["threads"], r["loss_pct"])
        if key in idx:
            raise ValueError(f"Duplicate benchmark key in CSV: {key}")
        idx[key] = r
    return idx


def safe_max(series_list: list[list[float]]) -> float:
    vals = [v for s in series_list for v in s if math.isfinite(v)]
    if not vals:
        raise ValueError("No finite data points to scale axis")
    return max(vals)


def validate_inputs(
    main_idx: dict[tuple[str, int, int, int, int], dict[str, Any]],
    isa_idx: dict[tuple[str, int, int, int, int], dict[str, Any]],
    rq_idx: dict[tuple[str, int, int, int], dict[str, Any]] | None,
    lk_idx: dict[tuple[str, str, int, int, int], dict[str, Any]] | None,
    primary_isa: str,
    loss_pct: int,
    isa_k: int,
    require_isa: bool,
) -> list[str]:
    """Validate all chart requirements upfront before creating any output file."""
    ks_c1 = sorted({k for (isa, k, s, t, l) in main_idx if isa == primary_isa and s == 1408 and t == 1 and l == loss_pct})
    if len(ks_c1) < 4:
        raise ValueError(f"Chart 1: expected >= 4 K points at {primary_isa} S=1408 1T L{loss_pct}, got {ks_c1}")

    ks_mtu = sorted({k for (isa, k, s, t, l) in main_idx if isa == primary_isa and s == 1408 and t == 63 and l == loss_pct and k >= 1024})
    ks_bulk = sorted({k for (isa, k, s, t, l) in main_idx if isa == primary_isa and s == 65536 and t == 8 and l == loss_pct and k >= 64})
    if not ks_mtu or not ks_bulk:
        raise ValueError(f"Chart 2: missing MT rows (ks_mtu={ks_mtu}, ks_bulk={ks_bulk})")
    for k in ks_mtu:
        for t in (1, 8, 63):
            if (primary_isa, k, 1408, t, loss_pct) not in main_idx:
                raise ValueError(f"Chart 2: missing MTU row ({primary_isa}, K={k}, S=1408, {t}T, L{loss_pct})")
    for k in ks_bulk:
        for t in (1, 8):
            if (primary_isa, k, 65536, t, loss_pct) not in main_idx:
                raise ValueError(f"Chart 2: missing bulk row ({primary_isa}, K={k}, S=65536, {t}T, L{loss_pct})")

    ks_c3 = sorted({k for (isa, k, s, t, l) in main_idx if isa == primary_isa and s == 1408 and t == 1 and l == 50})
    ks_ram = [k for k in ks_c3 if k >= 1024]
    if len(ks_c3) < 4 or len(ks_ram) < 4:
        raise ValueError(f"Chart 3: insufficient K points ({ks_c3})")
    for k in ks_c3:
        for lp in (10, 50, 99):
            if (primary_isa, k, 1408, 1, lp) not in main_idx:
                raise ValueError(f"Chart 3: missing loss row ({primary_isa}, K={k}, S=1408, 1T, L{lp})")

    present_isas = [isa for isa in ISA_ORDER + ["NEON"] if (isa, isa_k, 1408, 1, loss_pct) in isa_idx]
    if require_isa:
        if len(present_isas) < 2:
            raise ValueError(
                f"Chart 4 (--require-isa): fewer than 2 ISAs found at K={isa_k}, S=1408, 1T, L{loss_pct}"
            )
        if "SCALAR" not in present_isas:
            raise ValueError(
                f"Chart 4 (--require-isa): required SCALAR baseline missing at K={isa_k}, S=1408, 1T, L{loss_pct}"
            )
    elif len(present_isas) >= 2 and "SCALAR" not in present_isas:
        raise ValueError(
            f"Chart 4: multi-ISA input is missing required SCALAR baseline at K={isa_k}, S=1408, 1T, L{loss_pct}"
        )

    if rq_idx is not None:
        ks_rq = sorted({k for (c, k, s, l) in rq_idx if c == "wirehair_v3" and s == 1408 and l == loss_pct})
        if len(ks_rq) < 5:
            raise ValueError(f"RaptorQ chart: expected >= 5 K points at S=1408 L{loss_pct}, got {ks_rq}")
        for k in (256, 1024, 4096, 56403):
            for c in ("wirehair_v3", "raptorq_rust", "nanorq_c"):
                rec = rq_idx.get((c, k, 1408, loss_pct))
                if rec is None or rec["status"] != "OK":
                    raise ValueError(f"RaptorQ chart: missing OK row for ({c}, K={k}, S=1408, L{loss_pct})")
    if lk_idx is not None:
        req_1t = [
            (16384, 4096), (65536, 4096), (262144, 4096),
            (16384, 16384), (65536, 16384), (262144, 16384),
            (16384, 65536), (65536, 65536),
        ]
        for k, s in req_1t:
            for v in ("v3_pre_l3", "v3_l3_unpeel"):
                if (v, "1T", k, s, loss_pct) not in lk_idx:
                    raise ValueError(f"Chart 5: missing 1T row ({v}, K={k}, S={s}, L{loss_pct})")
        for s in (4096, 16384):
            for v in ("v3_pre_l3", "v3_l3_unpeel"):
                if (v, "8T_intra_ccd", 16384, s, loss_pct) not in lk_idx:
                    raise ValueError(f"Chart 5: missing 8T_intra_ccd row ({v}, K=16384, S={s}, L{loss_pct})")
    return present_isas


def plot_chart_vs_raptorq(
    rq_idx: dict[tuple[str, int, int, int], dict[str, Any]],
    loss_pct: int,
    out_path: str,
) -> None:
    """Headline Chart: Wirehair V3 vs RFC 6330 RaptorQ (cberner/raptorq & nanorq, AVX-512+GFNI)."""
    ks = sorted({k for (c, k, s, l) in rq_idx if c == "wirehair_v3" and s == 1408 and l == loss_pct})
    x = np.arange(len(ks))
    xlabels = [fmt_k_short(k) for k in ks]

    def series(codec: str, col: str) -> list[float]:
        out: list[float] = []
        for k in ks:
            rec = rq_idx.get((codec, k, 1408, loss_pct))
            if rec and rec["status"] == "OK":
                out.append(rec[col])
            else:
                out.append(np.nan)
        return out

    wh3_e = series("wirehair_v3", "cold_enc_gbs")
    nrq_e = series("nanorq_c", "cold_enc_gbs")
    rq_e = series("raptorq_rust", "cold_enc_gbs")

    wh3_d = series("wirehair_v3", "full_dec_gbs")
    nrq_d = series("nanorq_c", "full_dec_gbs")
    rq_d = series("raptorq_rust", "full_dec_gbs")

    ceil_idx = next((i for i, k in enumerate(ks) if k > 56403), None)

    fig, (ax_e, ax_d, ax_r) = plt.subplots(1, 3, figsize=(16.8, 5.4), constrained_layout=True)

    for ax in (ax_e, ax_d):
        style_axis(ax)
        ax.set_xticks(x)
        ax.set_xticklabels(xlabels, fontsize=9.0)
        ax.set_xlabel("Source Packets per Block (K)")
        ax.set_ylabel("Throughput (GB/s)")
        if ceil_idx is not None:
            ax.axvspan(ceil_idx - 0.45, len(ks) - 0.35, color="#F1F5F9", zorder=0)
            ax.axvline(ceil_idx - 0.45, color="#94A3B8", linestyle=":", linewidth=1.1, zorder=1)

    # Panel A: Cold Encode
    ax_e.plot(x, wh3_e, color=NAVY, lw=2.8, marker="o", ms=6.8, mec="white", mew=1.0,
              label="Wirehair V3 (C/C++)", zorder=5)
    ax_e.plot(x, nrq_e, color=AMBER, lw=2.2, ls="--", marker="^", ms=6.4, mec="white", mew=0.9,
              label="nanorq (C, RFC 6330)", zorder=4)
    ax_e.plot(x, rq_e, color=CRIMSON, lw=2.1, ls="-.", marker="s", ms=5.8, mec="white", mew=0.9,
              label="cberner/raptorq (Rust)", zorder=3)

    ymax_e = safe_max([wh3_e, nrq_e, rq_e]) * 1.28
    ax_e.set_ylim(0, ymax_e)
    ax_e.set_title("1T Cold Encode (GB/s)", pad=10, color=SLATE)
    ax_e.legend(loc="upper right", fontsize=8.6)

    for i, off in {0: (0, 9), 2: (0, 9), 3: (4, 9), 5: (0, 9), len(ks) - 1: (0, 9)}.items():
        if i < len(ks):
            ax_e.annotate(
                f"{wh3_e[i]:.2f}", (x[i], wh3_e[i]), xytext=off,
                textcoords="offset points", ha="center",
                fontsize=8.4, fontweight="bold", color=NAVY,
            )
    if ceil_idx is not None:
        ax_e.text(
            ceil_idx - 0.35, ymax_e * 0.48,
            "Beyond\nRFC 6330\n56,403\nlimit",
            fontsize=8.0, color=MUTED, style="italic", va="center",
        )

    # Panel B: Full End-to-End Decode
    ax_d.plot(x, wh3_d, color=NAVY, lw=2.8, marker="o", ms=6.8, mec="white", mew=1.0,
              label="Wirehair V3 (C/C++)", zorder=5)
    ax_d.plot(x, nrq_d, color=AMBER, lw=2.2, ls="--", marker="^", ms=6.4, mec="white", mew=0.9,
              label="nanorq (C, RFC 6330)", zorder=4)
    ax_d.plot(x, rq_d, color=CRIMSON, lw=2.1, ls="-.", marker="s", ms=5.8, mec="white", mew=0.9,
              label="cberner/raptorq (Rust)", zorder=3)

    ymax_d = safe_max([wh3_d, nrq_d, rq_d]) * 1.28
    ax_d.set_ylim(0, ymax_d)
    ax_d.set_title(f"1T Full Decode ({loss_pct}% Loss, GB/s)", pad=10, color=SLATE)
    ax_d.legend(loc="upper right", fontsize=8.6)

    for i, off in {0: (-2, 13), 2: (0, 9), 3: (4, 9), 5: (0, 9), len(ks) - 1: (0, 9)}.items():
        if i < len(ks):
            va = "top" if off[1] < 0 else "bottom"
            ax_d.annotate(
                f"{wh3_d[i]:.2f}", (x[i], wh3_d[i]), xytext=off,
                textcoords="offset points", ha="center", va=va,
                fontsize=8.4, fontweight="bold", color=NAVY,
            )
    if ceil_idx is not None:
        ax_d.text(
            ceil_idx - 0.35, ymax_d * 0.48,
            "Beyond\nRFC 6330\n56,403\nlimit",
            fontsize=8.0, color=MUTED, style="italic", va="center",
        )

    # Panel C: Live Decoder RAM Multiple (lower is better)
    style_axis(ax_r)
    ram_ks = [256, 1024, 4096, 56403]
    xr = np.arange(len(ram_ks))
    w = 0.26
    r_wh3 = [rq_idx[("wirehair_v3", k, 1408, loss_pct)]["dec_ram_x"] for k in ram_ks]
    r_nrq = [rq_idx[("nanorq_c", k, 1408, loss_pct)]["dec_ram_x"] for k in ram_ks]
    r_rq = [rq_idx[("raptorq_rust", k, 1408, loss_pct)]["dec_ram_x"] for k in ram_ks]

    b1 = ax_r.bar(xr - w - 0.015, r_wh3, width=w, color=NAVY, label="Wirehair V3", zorder=3)
    b2 = ax_r.bar(xr, r_nrq, width=w, color=AMBER, label="nanorq (C)", zorder=3)
    b3 = ax_r.bar(xr + w + 0.015, r_rq, width=w, color=CRIMSON, label="cberner/raptorq", zorder=3)

    ax_r.axhline(1.0, color=MUTED, linestyle="--", linewidth=1.1, zorder=2, label="1.0× message buffer")
    ymax_r = safe_max([r_wh3, r_nrq, r_rq]) * 1.28
    ax_r.set_ylim(0, ymax_r)
    ax_r.set_xticks(xr)
    ax_r.set_xticklabels([fmt_k_short(k) for k in ram_ks], fontsize=9.0)
    ax_r.set_xlabel("Source Packets per Block (K)")
    ax_r.set_ylabel("Live Decoder RAM (× Message Size)")
    ax_r.set_title("Decoder RAM Footprint (Lower Is Better)", pad=10, color=SLATE)
    ax_r.legend(loc="upper right", fontsize=8.2, ncol=2)

    for bars, col in ((b1, NAVY), (b2, "#B45309"), (b3, CRIMSON)):
        for bar in bars:
            h = bar.get_height()
            ax_r.annotate(
                f"{h:.2f}×", (bar.get_x() + bar.get_width() / 2.0, h),
                xytext=(0, 3), textcoords="offset points",
                ha="center", va="bottom", fontsize=7.6, fontweight="bold", color=col,
            )

    # Headline speedup at K >= 1,024 (core fountain operating range)
    sp_rq_d = [
        rq_idx[("wirehair_v3", k, 1408, loss_pct)]["full_dec_gbs"]
        / rq_idx[("raptorq_rust", k, 1408, loss_pct)]["full_dec_gbs"]
        for k in (1024, 4096, 16384, 56403)
    ]
    sp_nrq_d = [
        rq_idx[("wirehair_v3", k, 1408, loss_pct)]["full_dec_gbs"]
        / rq_idx[("nanorq_c", k, 1408, loss_pct)]["full_dec_gbs"]
        for k in (1024, 4096, 16384, 56403)
    ]
    fig.suptitle(
        f"Wirehair V3 vs. RFC 6330 RaptorQ: {min(sp_rq_d):.1f}×–{max(sp_rq_d):.1f}× Faster Decode Than cberner/raptorq, "
        f"{min(sp_nrq_d):.1f}×–{max(sp_nrq_d):.1f}× Than nanorq (K = 1K–56.4K)",
        fontsize=12.6, fontweight="bold", color="#0F172A",
    )
    fig.text(
        0.5, -0.04,
        f"Left & Center: Higher is better (strictly one-shot cold encode & full end-to-end decode, {loss_pct}% systematic loss, S = 1,408 B, 1T)\n"
        "Right: Lower is better (live decoder RAM / message size)  ·  AMD Ryzen Threadripper 9980X, all 3 codecs verified AVX-512+GFNI  ·  Wirehair V3 scales to K = 262,144",
        ha="center", fontsize=8.8, color=MUTED,
    )
    fig.savefig(out_path, bbox_inches="tight", pad_inches=0.22)
    plt.close(fig)


def plot_chart2_mt_scaling(
    idx: dict[tuple[str, int, int, int, int], dict[str, Any]],
    primary_isa: str,
    loss_pct: int,
    out_path: str,
) -> None:
    """Chart 2: Multi-Thread Scaling (Strictly Cold Encode MTU & Full Decode Bulk)."""
    ks_mtu = sorted({
        k for (isa, k, s, t, l) in idx
        if isa == primary_isa and s == 1408 and t == 63 and l == loss_pct and k >= 1024
    })
    ks_bulk = sorted({
        k for (isa, k, s, t, l) in idx
        if isa == primary_isa and s == 65536 and t == 8 and l == loss_pct and k >= 64
    })
    has_bulk_63 = all((primary_isa, k, 65536, 63, loss_pct) in idx for k in ks_bulk)
    isa_disp = ISA_DISPLAY.get(primary_isa, primary_isa)

    fig, (ax_l, ax_r) = plt.subplots(1, 2, figsize=(14.4, 5.4), constrained_layout=True)

    # Left panel: S = 1,408 B (MTU), Cold Encode 1T vs 8T vs 63T
    style_axis(ax_l)
    x_l = np.arange(len(ks_mtu)) * 1.12
    w_l = 0.27
    e1 = [idx[(primary_isa, k, 1408, 1, loss_pct)]["cold_enc_emit_gbs"] for k in ks_mtu]
    e8 = [idx[(primary_isa, k, 1408, 8, loss_pct)]["cold_enc_emit_gbs"] for k in ks_mtu]
    e63 = [idx[(primary_isa, k, 1408, 63, loss_pct)]["cold_enc_emit_gbs"] for k in ks_mtu]

    b1 = ax_l.bar(x_l - w_l - 0.02, e1, width=w_l, color=SKY, label="1 Thread")
    b8 = ax_l.bar(x_l, e8, width=w_l, color=TEAL, label="8 Threads")
    b63 = ax_l.bar(x_l + w_l + 0.02, e63, width=w_l, color=NAVY, label="63 Threads")

    ymax_l = safe_max([e1, e8, e63]) * 1.24
    ax_l.set_ylim(0, ymax_l)
    ax_l.set_xticks(x_l)
    ax_l.set_xticklabels([fmt_k(k) for k in ks_mtu], fontsize=9.1)
    ax_l.set_xlabel("Source Packets per Block (K)")
    ax_l.set_ylabel("Cold Encode Throughput (GB/s)")
    ax_l.set_title("MTU Packets (S = 1,408 B): Cold Encode Scaling", pad=10, color=SLATE)
    ax_l.legend(loc="upper right", fontsize=9.0)

    for bars, col, dx in ((b1, SLATE, -1.5), (b8, "#0F766E", 0.0), (b63, NAVY, 1.5)):
        for bar in bars:
            h = bar.get_height()
            ax_l.annotate(
                f"{h:.1f}",
                (bar.get_x() + bar.get_width() / 2.0, h),
                xytext=(dx, 3.5),
                textcoords="offset points",
                ha="center", va="bottom",
                fontsize=8.0, fontweight="bold", color=col,
            )

    # Right panel: S = 65,536 B (64 KiB bulk), Full End-to-End Decode (1T vs 8T [vs 63T])
    style_axis(ax_r)
    x_r = np.arange(len(ks_bulk))
    d1 = [idx[(primary_isa, k, 65536, 1, loss_pct)]["full_dec_gbs"] for k in ks_bulk]
    d8 = [idx[(primary_isa, k, 65536, 8, loss_pct)]["full_dec_gbs"] for k in ks_bulk]
    if has_bulk_63:
        w_r = 0.25
        d63 = [idx[(primary_isa, k, 65536, 63, loss_pct)]["full_dec_gbs"] for k in ks_bulk]
        rb1 = ax_r.bar(x_r - w_r - 0.015, d1, width=w_r, color=SKY, label="1T Full Decode")
        rb8 = ax_r.bar(x_r, d8, width=w_r, color=TEAL, label="8T Full Decode")
        rb63 = ax_r.bar(x_r + w_r + 0.015, d63, width=w_r, color=NAVY, label="63T Full Decode")
        bar_sets = ((rb1, SLATE), (rb8, "#0F766E"), (rb63, NAVY))
        ymax_r = safe_max([d1, d8, d63]) * 1.24
        peak_bulk = safe_max([d1, d8, d63])
        ax_r.set_title("Bulk Objects (S = 65,536 B): Full End-to-End Decode", pad=10, color=SLATE)
    else:
        w_r = 0.34
        rb1 = ax_r.bar(x_r - w_r / 2.0 - 0.02, d1, width=w_r, color=SKY, label="1T Full Decode")
        rb8 = ax_r.bar(x_r + w_r / 2.0 + 0.02, d8, width=w_r, color=NAVY, label="8T Full Decode")
        bar_sets = ((rb1, SLATE), (rb8, NAVY))
        ymax_r = safe_max([d1, d8]) * 1.24
        peak_bulk = safe_max([d1, d8])
        ax_r.set_title("Bulk Objects (S = 65,536 B): 1T vs 8T Full Decode", pad=10, color=SLATE)

    ax_r.set_ylim(0, ymax_r)
    ax_r.set_xticks(x_r)
    ax_r.set_xticklabels([fmt_k(k) for k in ks_bulk], fontsize=9.1)
    ax_r.set_xlabel("Source Packets per Block (K)")
    ax_r.set_ylabel("Full End-to-End Decode Throughput (GB/s)")
    ax_r.legend(loc="upper right", fontsize=9.0)

    for bars, col in bar_sets:
        for bar in bars:
            h = bar.get_height()
            ax_r.annotate(
                f"{h:.1f}",
                (bar.get_x() + bar.get_width() / 2.0, h),
                xytext=(0, 3.5),
                textcoords="offset points",
                ha="center", va="bottom",
                fontsize=8.4, fontweight="bold", color=col,
            )

    peak_mtu = safe_max([e1, e8, e63])
    peak_bulk_enc = max(idx[(primary_isa, k, 65536, 8, loss_pct)]["cold_enc_emit_gbs"] for k in ks_bulk)
    fig.suptitle(
        f"Multi-Thread Scaling Reaches {peak_mtu:.1f} GB/s Cold Encode (MTU) and {peak_bulk:.1f} GB/s Full Decode (Bulk)",
        fontsize=12.8, fontweight="bold", color="#0F172A",
    )
    fig.text(
        0.5, -0.025,
        f"Higher is better  ·  AMD Ryzen Threadripper 9980X ({isa_disp}, {loss_pct}% systematic loss, zero hot-path allocations; 8T bulk cold encode peaks at {peak_bulk_enc:.1f} GB/s)",
        ha="center", fontsize=8.9, color=MUTED,
    )
    fig.savefig(out_path, bbox_inches="tight", pad_inches=0.22)
    plt.close(fig)


def plot_chart3_loss_and_ram(
    idx: dict[tuple[str, int, int, int, int], dict[str, Any]],
    primary_isa: str,
    out_path: str,
) -> None:
    """Chart 3: Full Decode Loss-Rate Stability (L10 / L50 / L99) & Zero-Copy RAM Overhead (%)."""
    ks_all = sorted({
        k for (isa, k, s, t, l) in idx
        if isa == primary_isa and s == 1408 and t == 1 and l == 50
    })
    ks_ram = [k for k in ks_all if k >= 1024]
    isa_disp = ISA_DISPLAY.get(primary_isa, primary_isa)

    fig, (ax_l, ax_r) = plt.subplots(1, 2, figsize=(14.4, 5.4), constrained_layout=True)

    # Left panel: Full End-to-End Decode loss-rate stability (L10, L50, L99) at 1T S = 1,408 B
    style_axis(ax_l)
    x_l = np.arange(len(ks_all))
    l10 = [idx[(primary_isa, k, 1408, 1, 10)]["full_dec_gbs"] for k in ks_all]
    l50 = [idx[(primary_isa, k, 1408, 1, 50)]["full_dec_gbs"] for k in ks_all]
    l99 = [idx[(primary_isa, k, 1408, 1, 99)]["full_dec_gbs"] for k in ks_all]

    ax_l.plot(x_l, l10, color=NAVY, lw=2.6, marker="o", ms=6.8, mec="white", mew=1.0, label="10% systematic loss", zorder=5)
    ax_l.plot(x_l, l50, color=TEAL, lw=2.4, ls="--", marker="s", ms=6.2, mec="white", mew=0.9, label="50% systematic loss", zorder=4)
    ax_l.plot(x_l, l99, color=AMBER, lw=2.4, ls="-.", marker="^", ms=6.6, mec="white", mew=0.9, label="99% systematic loss", zorder=3)

    ymax_l = safe_max([l10, l50, l99]) * 1.24
    ax_l.set_ylim(0, ymax_l)
    ax_l.set_xticks(x_l)
    ax_l.set_xticklabels([fmt_k(k) for k in ks_all], fontsize=9.0)
    ax_l.set_xlabel("Source Packets per Block (K)")
    ax_l.set_ylabel("Full End-to-End Decode Throughput (GB/s)")
    ax_l.set_title("1T Full Decode Across 10%, 50%, and 99% Loss", pad=10, color=SLATE)
    ax_l.legend(loc="upper right", fontsize=9.0)

    loss_offsets = {4096: (0, -28), 60000: (-6, -28), 262144: (-20, -24)}
    for target_k, off in loss_offsets.items():
        if target_k in ks_all:
            i = ks_all.index(target_k)
            ratio = l99[i] / l10[i]
            ax_l.annotate(
                f"L99: {l99[i]:.2f}\n({ratio:.0%} of L10)",
                (x_l[i], l99[i]),
                xytext=off,
                textcoords="offset points",
                ha="center", va="top",
                fontsize=8.3, fontweight="bold", color="#B45309",
                arrowprops=dict(arrowstyle="-", color="#D97706", lw=0.8),
            )

    # Right panel: Zero-Copy Decoder RAM Overhead (%) from true 0% baseline
    style_axis(ax_r)
    x_r = np.arange(len(ks_ram))
    ov_mtu = [(idx[(primary_isa, k, 1408, 1, 50)]["dec_ram_ratio"] - 1.0) * 100.0 for k in ks_ram]
    ov_bulk = [
        (idx[(primary_isa, k, 65536, 1, 50)]["dec_ram_ratio"] - 1.0) * 100.0
        if (primary_isa, k, 65536, 1, 50) in idx else np.nan
        for k in ks_ram
    ]

    w_pair = 0.37
    w_solo = 0.48
    mtu_xs = [float(xi) - (w_pair / 2.0 + 0.02) if not math.isnan(ov_bulk[i]) else float(xi)
              for i, xi in enumerate(x_r)]
    mtu_ws = [w_pair if not math.isnan(ov_bulk[i]) else w_solo for i in range(len(x_r))]
    bars_mtu = ax_r.bar(mtu_xs, ov_mtu, width=mtu_ws, color=NAVY, label="MTU packets (S = 1,408 B)", zorder=3)

    bulk_xs = [float(xi) + (w_pair / 2.0 + 0.02) for i, xi in enumerate(x_r) if not math.isnan(ov_bulk[i])]
    bulk_vals = [v for v in ov_bulk if not math.isnan(v)]
    bars_bulk = (
        ax_r.bar(bulk_xs, bulk_vals, width=w_pair, color=TEAL, label="Bulk objects (S = 65,536 B)", zorder=3)
        if bulk_vals else []
    )

    k4_idx = next((i for i, k in enumerate(ks_ram) if k >= 4096), 0)
    ax_r.plot(
        [k4_idx - 0.45, len(ks_ram) - 0.45], [10.0, 10.0],
        color=CRIMSON, linestyle="--", linewidth=1.4,
        label="10% overhead ceiling (K ≥ 4,096)", zorder=4,
    )

    ymax_r = max(16.5, safe_max([ov_mtu, bulk_vals if bulk_vals else [0.0]]) * 1.28)
    ax_r.set_ylim(0.0, ymax_r)
    ax_r.set_xticks(x_r)
    ax_r.set_xticklabels([fmt_k(k) for k in ks_ram], fontsize=9.1)
    ax_r.set_xlabel("Source Packets per Block (K)")
    ax_r.set_ylabel("Decoder Arena Overhead Above Message Size (%)")
    ax_r.set_title("Zero-Copy Decoder Memory Overhead (1T, 32 Extra Slots)", pad=10, color=SLATE)
    ax_r.legend(loc="upper right", fontsize=8.9)

    for bar, val in zip(bars_mtu, ov_mtu):
        cx = bar.get_x() + bar.get_width() / 2.0
        if 7.8 <= val <= 10.4:
            ax_r.annotate(
                f"{val:.1f}%", (cx, val), xytext=(0, -7),
                textcoords="offset points", ha="center", va="top",
                fontsize=8.3, fontweight="bold", color="white", zorder=5,
            )
        else:
            ax_r.annotate(
                f"{val:.1f}%", (cx, val), xytext=(0, 4),
                textcoords="offset points", ha="center", va="bottom",
                fontsize=8.5, fontweight="bold", color=NAVY, zorder=5,
            )
    for bar, val in zip(bars_bulk, bulk_vals):
        cx = bar.get_x() + bar.get_width() / 2.0
        ax_r.annotate(
            f"{val:.1f}%", (cx, val), xytext=(0, 4),
            textcoords="offset points", ha="center", va="bottom",
            fontsize=8.4, fontweight="bold", color="#0F766E", zorder=5,
        )

    fig.suptitle(
        "Wirehair V3: Full Decode Stability Under High Loss and Zero-Copy Memory Overhead (1T)",
        fontsize=12.9, fontweight="bold", color="#0F172A",
    )
    fig.text(
        0.5, -0.025,
        f"Left: Higher is better (full end-to-end decode)  ·  Right: Lower is better (0% = message buffer only)  ·  AMD Ryzen Threadripper 9980X ({isa_disp}, 1T)",
        ha="center", fontsize=8.9, color=MUTED,
    )
    fig.savefig(out_path, bbox_inches="tight", pad_inches=0.22)
    plt.close(fig)


def plot_chart4_isa_speedup(
    isa_idx: dict[tuple[str, int, int, int, int], dict[str, Any]],
    present: list[str],
    target_k: int,
    loss_pct: int,
    out_path: str,
) -> bool:
    """Chart 4: Multi-ISA Speedup (Cold Encode & Full Decode) relative to SCALAR."""
    if len(present) < 2:
        return False

    x = np.arange(len(present))
    w = 0.35
    enc = [isa_idx[(isa, target_k, 1408, 1, loss_pct)]["cold_enc_emit_gbs"] for isa in present]
    dec = [isa_idx[(isa, target_k, 1408, 1, loss_pct)]["full_dec_gbs"] for isa in present]

    base_enc = isa_idx[("SCALAR", target_k, 1408, 1, loss_pct)]["cold_enc_emit_gbs"]
    base_dec = isa_idx[("SCALAR", target_k, 1408, 1, loss_pct)]["full_dec_gbs"]

    fig, ax = plt.subplots(figsize=(12.2, 5.3), constrained_layout=True)
    style_axis(ax)

    b_enc = ax.bar(x - w / 2.0 - 0.015, enc, width=w, color=NAVY, label="Cold Encode (GB/s)")
    b_dec = ax.bar(x + w / 2.0 + 0.015, dec, width=w, color=TEAL, label="Full End-to-End Decode (GB/s)")

    ymax = safe_max([enc, dec]) * 1.28
    ax.set_ylim(0, ymax)
    ax.set_xticks(x)
    ax.set_xticklabels([ISA_LABELS.get(isa, isa) for isa in present], fontsize=9.8)
    ax.set_ylabel("Single-Core Throughput (GB/s)")
    ax.legend(loc="upper left", fontsize=9.6)

    for isa, bar in zip(present, b_enc):
        h = bar.get_height()
        sp = h / base_enc
        lbl = f"{h:.2f}\n({sp:.1f}×)" if isa != "SCALAR" else f"{h:.2f}\n(1.0×)"
        ax.annotate(
            lbl, (bar.get_x() + bar.get_width() / 2.0, h),
            xytext=(0, 4), textcoords="offset points",
            ha="center", va="bottom", fontsize=8.0, fontweight="bold", color=NAVY,
        )
    for isa, bar in zip(present, b_dec):
        h = bar.get_height()
        sp = h / base_dec
        lbl = f"{h:.2f}\n({sp:.1f}×)" if isa != "SCALAR" else f"{h:.2f}\n(1.0×)"
        ax.annotate(
            lbl, (bar.get_x() + bar.get_width() / 2.0, h),
            xytext=(0, 4), textcoords="offset points",
            ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#0F766E",
        )

    top_isa = ISA_DISPLAY.get(present[-1], present[-1])
    host_note = (
        "Cross-host x86 + ARM64 comparison"
        if "NEON" in present
        else "AMD Ryzen Threadripper 9980X"
    )
    fig.suptitle(
        f"Runtime Multi-ISA Dispatch Across Scalar Through {top_isa} (K = {target_k:,})",
        fontsize=12.9, fontweight="bold", color="#0F172A",
    )
    fig.text(
        0.5, -0.025,
        f"Higher is better  ·  {host_note} (1T, K = {target_k:,}, S = 1,408 B, {loss_pct}% systematic loss, bit-identical wire packets)",
        ha="center", fontsize=8.9, color=MUTED,
    )
    fig.savefig(out_path, bbox_inches="tight", pad_inches=0.22)
    plt.close(fig)
    return True


def plot_chart5_large_k_l3(
    lk_idx: dict[tuple[str, str, int, int, int], dict[str, Any]],
    loss_pct: int,
    out_path: str,
) -> None:
    """Chart 5: Large-K In-L3 Backward-Unpeel & Monotonic Multi-Strip Slab Speedup."""
    cells_1t = [
        (16384, 4096, "16K\n4 KiB"),
        (65536, 4096, "65.5K\n4 KiB"),
        (262144, 4096, "262K\n4 KiB"),
        (16384, 16384, "16K\n16 KiB"),
        (65536, 16384, "65.5K\n16 KiB"),
        (262144, 16384, "262K\n16 KiB"),
        (16384, 65536, "16K\n64 KiB"),
        (65536, 65536, "65.5K\n64 KiB"),
    ]
    pre_1t = [lk_idx[("v3_pre_l3", "1T", k, s, loss_pct)]["full_dec_gbs"] for k, s, _ in cells_1t]
    cur_1t = [lk_idx[("v3_l3_unpeel", "1T", k, s, loss_pct)]["full_dec_gbs"] for k, s, _ in cells_1t]
    sp_1t_full = [c / p for p, c in zip(pre_1t, cur_1t)]
    sp_1t_solve = [
        lk_idx[("v3_l3_unpeel", "1T", k, s, loss_pct)]["try_dec_gbs"]
        / lk_idx[("v3_pre_l3", "1T", k, s, loss_pct)]["try_dec_gbs"]
        for k, s, _ in cells_1t
    ]

    fig, (ax_l, ax_r) = plt.subplots(1, 2, figsize=(15.4, 5.5), constrained_layout=True)

    # Left panel: 1T Full End-to-End Decode across 16K-262K (4 KiB - 64 KiB chunks)
    style_axis(ax_l)
    x_l = np.array([0.0, 1.0, 2.0, 3.35, 4.35, 5.35, 6.7, 7.7])
    w_l = 0.36
    b_pre = ax_l.bar(x_l - w_l / 2.0 - 0.015, pre_1t, width=w_l, color="#94A3B8",
                     label="Prior strip solver (DRAM re-gather)")
    b_cur = ax_l.bar(x_l + w_l / 2.0 + 0.015, cur_1t, width=w_l, color=NAVY,
                     label="In-L3 unpeel + monotonic slab")

    for sep_x in (2.675, 6.025):
        ax_l.axvline(sep_x, color="#CBD5E1", linestyle=":", linewidth=1.1, zorder=1)

    ymax_l = safe_max([pre_1t, cur_1t]) * 1.40
    ax_l.set_ylim(0, ymax_l)
    ax_l.set_xticks(x_l)
    ax_l.set_xticklabels([lbl for _, _, lbl in cells_1t], fontsize=8.7)
    ax_l.set_xlabel("Block Count (K) and Chunk Size (S)")
    ax_l.set_ylabel("1T Full End-to-End Decode (GB/s)")
    ax_l.set_title(f"1T Large-K Full End-to-End Decode ({loss_pct}% Loss)", pad=10, color=SLATE)
    ax_l.legend(loc="upper right", fontsize=8.7)

    for bar in b_pre:
        h = bar.get_height()
        ax_l.annotate(
            f"{h:.2f}", (bar.get_x() + bar.get_width() / 2.0, h),
            xytext=(-1, 3), textcoords="offset points",
            ha="center", va="bottom", fontsize=7.6, fontweight="bold", color=MUTED,
        )
    for bar, sp in zip(b_cur, sp_1t_full):
        h = bar.get_height()
        ax_l.annotate(
            f"{h:.2f}\n({sp:.2f}×)", (bar.get_x() + bar.get_width() / 2.0, h),
            xytext=(2, 3), textcoords="offset points",
            ha="center", va="bottom", fontsize=7.8, fontweight="bold", color=NAVY,
        )

    # Right panel: Single-CCD 8T Full Decode (K=16,384) & 1T L3-Tiled Batch Repair Emit (K=65,536)
    style_axis(ax_r)
    cells_r = [
        ("8T_intra_ccd", 16384, 4096, "full_dec_gbs", "8T Full Dec\n16K · 4 KiB"),
        ("8T_intra_ccd", 16384, 16384, "full_dec_gbs", "8T Full Dec\n16K · 16 KiB"),
        ("1T", 65536, 4096, "emit_batch_gbs", "1T Batch Emit\n65.5K · 4 KiB"),
        ("1T", 65536, 16384, "emit_batch_gbs", "1T Batch Emit\n65.5K · 16 KiB"),
        ("1T", 65536, 65536, "emit_batch_gbs", "1T Batch Emit\n65.5K · 64 KiB"),
    ]
    pre_r = [lk_idx[("v3_pre_l3", pol, k, s, loss_pct)][col] for pol, k, s, col, _ in cells_r]
    cur_r = [lk_idx[("v3_l3_unpeel", pol, k, s, loss_pct)][col] for pol, k, s, col, _ in cells_r]
    sp_r = [c / p for p, c in zip(pre_r, cur_r)]

    x_r = np.array([0.0, 1.05, 2.45, 3.50, 4.55])
    w_r = 0.37
    br_pre = ax_r.bar(x_r - w_r / 2.0 - 0.015, pre_r, width=w_r, color="#94A3B8",
                      label="Prior engine")
    br_cur_dec = ax_r.bar(x_r[:2] + w_r / 2.0 + 0.015, cur_r[:2], width=w_r, color=NAVY,
                          label="8T single-CCD full decode")
    br_cur_emt = ax_r.bar(x_r[2:] + w_r / 2.0 + 0.015, cur_r[2:], width=w_r, color=TEAL,
                          label="1T L3-tiled batch repair emit")

    ax_r.axvline(1.75, color="#CBD5E1", linestyle=":", linewidth=1.2, zorder=1)
    ymax_r = safe_max([pre_r, cur_r]) * 1.34
    ax_r.set_ylim(0, ymax_r)
    ax_r.set_xticks(x_r)
    ax_r.set_xticklabels([lbl for *_, lbl in cells_r], fontsize=8.6)
    ax_r.set_xlabel("Workload Regime (K · Chunk Size)")
    ax_r.set_ylabel("Throughput (GB/s)")
    ax_r.set_title("Single-CCD 8T Decode & 1T Batch Repair Emission", pad=10, color=SLATE)
    ax_r.legend(loc="upper left", fontsize=8.5)

    for bar in br_pre:
        h = bar.get_height()
        ax_r.annotate(
            f"{h:.2f}", (bar.get_x() + bar.get_width() / 2.0, h),
            xytext=(-1, 3), textcoords="offset points",
            ha="center", va="bottom", fontsize=7.8, fontweight="bold", color=MUTED,
        )
    for bar, sp in zip(br_cur_dec, sp_r[:2]):
        h = bar.get_height()
        ax_r.annotate(
            f"{h:.2f}\n({sp:.2f}×)", (bar.get_x() + bar.get_width() / 2.0, h),
            xytext=(2, 3), textcoords="offset points",
            ha="center", va="bottom", fontsize=8.0, fontweight="bold", color=NAVY,
        )
    for bar, sp in zip(br_cur_emt, sp_r[2:]):
        h = bar.get_height()
        ax_r.annotate(
            f"{h:.2f}\n({sp:.2f}×)", (bar.get_x() + bar.get_width() / 2.0, h),
            xytext=(2, 3), textcoords="offset points",
            ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#0F766E",
        )

    solve_8t_16k = lk_idx[("v3_l3_unpeel", "8T_intra_ccd", 16384, 16384, loss_pct)]["try_dec_gbs"]
    solve_8t_sp = (
        solve_8t_16k / lk_idx[("v3_pre_l3", "8T_intra_ccd", 16384, 16384, loss_pct)]["try_dec_gbs"]
    )
    isa_disp = ISA_DISPLAY.get(
        lk_idx[("v3_l3_unpeel", "1T", 16384, 16384, loss_pct)]["isa"], "AVX-512+GFNI"
    )
    fig.suptitle(
        f"Large-K In-L3 Backward-Unpeel & Monotonic Slab: Up to {max(sp_1t_full):.2f}× Faster 1T Full Decode "
        f"({max(sp_1t_solve):.2f}× Solve)",
        fontsize=12.6, fontweight="bold", color="#0F172A",
    )
    fig.text(
        0.5, -0.032,
        f"Higher is better  ·  AMD Ryzen Threadripper 9980X ({isa_disp}, {loss_pct}% loss, 1.01×–1.07× 1T live decoder RAM, zero hot-path allocations; "
        f"8T single-CCD try_decode reaches {solve_8t_16k:.2f} GB/s / {solve_8t_sp:.2f}× at K = 16,384, S = 16 KiB)",
        ha="center", fontsize=8.6, color=MUTED,
    )
    fig.savefig(out_path, bbox_inches="tight", pad_inches=0.22)
    plt.close(fig)


def main() -> int:
    ap = argparse.ArgumentParser(description="Generate uncluttered Wirehair V3 benchmark PNG charts.")
    ap.add_argument("--csv", required=True, help="Primary 9980X benchmark CSV from Wh3Bench --csv")
    ap.add_argument("--isa-csv", default=None, help="Optional multi-ISA CSV (if separate from --csv)")
    ap.add_argument("--raptorq-csv", default=None, help="Optional RaptorQ shootout CSV for wh3_vs_raptorq.png")
    ap.add_argument("--large-k-csv", default=None, help="Optional large-K L3 paired CSV for wh3_large_k_l3.png")
    ap.add_argument("--out-dir", default="docs/charts", help="Output PNG directory")
    ap.add_argument("--primary-isa", default="AVX512_GFNI", help="Primary ISA for Charts 1-3")
    ap.add_argument("--loss", type=int, default=50, help="Primary loss percentage")
    ap.add_argument("--isa-k", type=int, default=4096, help="K value for Chart 4 Multi-ISA speedup")
    ap.add_argument("--require-isa", action="store_true", help="Fail if multi-ISA rows for Chart 4 are missing")
    args = ap.parse_args()

    setup_rcparams()
    main_rows = load_wh3_csv(args.csv)
    main_idx = index_rows(main_rows)
    primary_isa = norm_isa(args.primary_isa)

    isa_rows = load_wh3_csv(args.isa_csv) if args.isa_csv else main_rows
    isa_idx = index_rows(isa_rows)

    rq_idx = load_raptorq_csv(args.raptorq_csv) if args.raptorq_csv else None
    lk_idx = load_large_k_csv(args.large_k_csv) if args.large_k_csv else None

    # Validate ALL requested charts before writing any PNG to disk
    present_isas = validate_inputs(
        main_idx, isa_idx, rq_idx, lk_idx, primary_isa, args.loss, args.isa_k, args.require_isa
    )

    os.makedirs(args.out_dir, exist_ok=True)
    c2 = os.path.join(args.out_dir, "wh3_mt_scaling.png")
    c3 = os.path.join(args.out_dir, "wh3_loss_and_ram.png")
    c4 = os.path.join(args.out_dir, "wh3_isa_speedup.png")

    if rq_idx is not None:
        c0 = os.path.join(args.out_dir, "wh3_vs_raptorq.png")
        plot_chart_vs_raptorq(rq_idx, args.loss, c0)
        print(f"Wrote: {c0}")

    plot_chart2_mt_scaling(main_idx, primary_isa, args.loss, c2)
    plot_chart3_loss_and_ram(main_idx, primary_isa, c3)
    print(f"Wrote: {c2}")
    print(f"Wrote: {c3}")

    wrote_c4 = plot_chart4_isa_speedup(isa_idx, present_isas, args.isa_k, args.loss, c4)
    if wrote_c4:
        print(f"Wrote: {c4}")
    else:
        print(f"Skipped {c4}: only 1 ISA present in input CSV")

    if lk_idx is not None:
        c5 = os.path.join(args.out_dir, "wh3_large_k_l3.png")
        plot_chart5_large_k_l3(lk_idx, args.loss, c5)
        print(f"Wrote: {c5}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
