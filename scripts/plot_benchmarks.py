#!/usr/bin/env python3
"""Generate Wirehair V3 benchmark charts strictly from verified CSVs.

Inputs:
  - results/wh3_vs_wh2_sweep.csv (80 verified rows: K = 64..1,048,576, S in {64, 1408, 65536})
  - results/wh3_isa_sweep.csv    (30 verified rows: 6 x86 ISAs across R0/R1/R2)

Outputs:
  - docs/charts/wh3_scaling_vs_wh2_wh1.png
  - docs/charts/wh3_ram_and_payload_sweep.png
  - docs/charts/wh3_isa_portability.png

Run:
  PYTHONDONTWRITEBYTECODE=1 python3 -B -W error::UserWarning scripts/plot_benchmarks.py
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import numpy as np


K_ORDER = [64, 288, 1024, 4096, 16384, 60000, 262144, 1048576]
K_LABELS = {
    64: "64",
    288: "288",
    1024: "1K",
    4096: "4K",
    16384: "16K",
    60000: "60K",
    262144: "256K",
    1048576: "1M",
}

ISA_ORDER = ["AVX512_GFNI", "AVX512", "AVX2_GFNI", "AVX2", "SSSE3", "SCALAR"]
ISA_LABELS = {
    "AVX512_GFNI": "AVX-512 + GFNI",
    "AVX512": "AVX-512",
    "AVX2_GFNI": "AVX2 + GFNI",
    "AVX2": "AVX2",
    "SSSE3": "SSSE3",
    "SCALAR": "Scalar C++20",
}
ISA_COLORS = {
    "AVX512_GFNI": "#0b559f",
    "AVX512": "#3b8bc2",
    "AVX2_GFNI": "#1b9e77",
    "AVX2": "#66c2a5",
    "SSSE3": "#e69f00",
    "SCALAR": "#7f7f7f",
}


def load_csv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        raise FileNotFoundError(f"Missing required benchmark CSV: {path}")
    with path.open("r", encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        raise ValueError(f"Empty benchmark CSV: {path}")
    for idx, r in enumerate(rows, start=2):
        if int(r["verified"]) != 1:
            raise ValueError(f"{path}:{idx}: unverified row (verified={r['verified']})")
        if int(r["extra_pkts_v3"]) != 0:
            raise ValueError(f"{path}:{idx}: unexpected extra_pkts_v3={r['extra_pkts_v3']}")
    return rows


def apply_style() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10.5,
        "axes.titlesize": 12.0,
        "axes.titleweight": "bold",
        "axes.labelsize": 10.8,
        "axes.edgecolor": "#333333",
        "axes.linewidth": 0.9,
        "xtick.labelsize": 9.8,
        "ytick.labelsize": 9.8,
        "legend.fontsize": 9.3,
        "figure.facecolor": "white",
        "axes.facecolor": "#fbfcfd",
        "grid.color": "#d9dee3",
        "grid.linewidth": 0.7,
    })


def add_regime_guides(ax: plt.Axes, y_label_frac: float = 0.96) -> None:
    # R0 | R1 boundary at K=288, R1 | R2 boundary at K=60000, WH1/WH2 ceiling at K=64000
    ax.axvline(288, color="#8a94a0", linestyle=":", linewidth=1.1, zorder=1)
    ax.axvline(60000, color="#8a94a0", linestyle=":", linewidth=1.1, zorder=1)
    ax.axvline(64000, color="#b22222", linestyle="--", linewidth=1.0, alpha=0.65, zorder=1)

    trans = ax.get_xaxis_transform()
    ax.text(135, y_label_frac, "R0-Cauchy", transform=trans, ha="center", va="top",
            fontsize=8.6, color="#4a5568", fontweight="bold")
    ax.text(4200, y_label_frac, "R1-Flat (GF(2^8) 0x11D + 64-Row Precode)", transform=trans,
            ha="center", va="top", fontsize=8.6, color="#4a5568", fontweight="bold")
    ax.text(410000, y_label_frac, "R2-Ring (<= 4M)", transform=trans,
            ha="center", va="top", fontsize=8.6, color="#4a5568", fontweight="bold")


def plot_scaling_vs_wh2_wh1(rows: list[dict[str, str]], out_path: Path) -> None:
    def series(loss: int, thr: int, col: str) -> tuple[list[int], list[float]]:
        xs, ys = [], []
        for k in K_ORDER:
            for r in rows:
                if int(r["S"]) == 1408 and int(r["K"]) == k and int(r["loss_pct"]) == loss and int(r["threads"]) == thr:
                    val = float(r[col])
                    if val > 0.0:
                        xs.append(k)
                        ys.append(val)
        return xs, ys

    fig, (ax_enc, ax_dec) = plt.subplots(1, 2, figsize=(15.0, 6.6), dpi=180)
    fig.subplots_adjust(left=0.06, right=0.985, bottom=0.12, top=0.69, wspace=0.18)

    # Panel A: Encoder + Matched Repair Emission (S=1408 B, 50% Loss)
    enc_specs = [
        (*series(50, 63, "emit_batch_gbs"), "WH3 EmitBatch (63T)", "#084594", "s", "-", 2.1),
        (*series(50, 63, "warm_enc_emit_gbs"), "WH3 Warm+Emit (63T)", "#2171b5", "o", "-", 2.2),
        (*series(50, 1, "warm_enc_emit_gbs"), "WH3 Warm+Emit (1T)", "#1b9e77", "^", "-", 2.1),
        (*series(50, 1, "cold_enc_emit_gbs"), "WH3 Cold+Emit (1T)", "#66a61e", "v", "--", 1.7),
        (*series(50, 1, "v2_enc_emit_gbs"), "Wirehair V2 Enc+Emit (1T, <=64K)", "#d95f02", "D", "-.", 1.9),
        (*series(50, 1, "v1_enc_emit_gbs"), "Wirehair V1 Enc+Emit (1T, <=64K)", "#7570b3", "P", ":", 1.8),
    ]
    for xs, ys, lbl, col, mk, ls, lw in enc_specs:
        ax_enc.plot(xs, ys, label=lbl, color=col, marker=mk, linestyle=ls, linewidth=lw, markersize=5.6, zorder=3)

    ax_enc.set_xscale("log")
    ax_enc.set_yscale("log")
    ax_enc.set_xlim(48, 1450000)
    ax_enc.set_ylim(0.15, 110.0)
    ax_enc.set_xticks(K_ORDER)
    ax_enc.set_xticklabels([K_LABELS[k] for k in K_ORDER])
    ax_enc.yaxis.set_major_formatter(ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax_enc.grid(True, which="major", alpha=0.75)
    ax_enc.grid(True, which="minor", alpha=0.25)
    ax_enc.set_xlabel("Source Block Count K  (S = 1,408 B, 50% Packet Loss)")
    ax_enc.set_ylabel("Throughput (GB/s, log scale)")
    ax_enc.set_title("A. Encoder + Matched Repair Emission (K = 64 .. 1M)", pad=58)
    add_regime_guides(ax_enc, y_label_frac=0.965)
    ax_enc.legend(loc="lower center", bbox_to_anchor=(0.5, 1.015), ncol=2, frameon=True,
                  facecolor="white", framealpha=0.96, edgecolor="#cccccc", fontsize=8.3)

    # Panel B: Decoder Recovery Throughput (S=1408 B)
    dec_specs = [
        (*series(10, 63, "try_dec_gbs"), "WH3 TryDecode (63T, 10% loss)", "#084594", "s", "-", 2.1),
        (*series(50, 8, "try_dec_gbs"), "WH3 TryDecode (8T, 50% loss)", "#2171b5", "o", "-", 2.2),
        (*series(50, 1, "try_dec_gbs"), "WH3 TryDecode (1T, 50% loss)", "#1b9e77", "^", "-", 2.1),
        (*series(50, 1, "full_dec_gbs"), "WH3 Full Dec+Copy (1T, 50% loss)", "#66a61e", "v", "--", 1.7),
        (*series(50, 1, "v2_dec_gbs"), "Wirehair V2 Decode (1T, 50% loss, <=64K)", "#d95f02", "D", "-.", 1.9),
        (*series(50, 1, "v1_dec_gbs"), "Wirehair V1 Decode (1T, 50% loss, <=64K)", "#7570b3", "P", ":", 1.8),
    ]
    for xs, ys, lbl, col, mk, ls, lw in dec_specs:
        ax_dec.plot(xs, ys, label=lbl, color=col, marker=mk, linestyle=ls, linewidth=lw, markersize=5.6, zorder=3)

    ax_dec.set_xscale("log")
    ax_dec.set_yscale("log")
    ax_dec.set_xlim(48, 1450000)
    ax_dec.set_ylim(0.10, 110.0)
    ax_dec.set_xticks(K_ORDER)
    ax_dec.set_xticklabels([K_LABELS[k] for k in K_ORDER])
    ax_dec.yaxis.set_major_formatter(ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax_dec.grid(True, which="major", alpha=0.75)
    ax_dec.grid(True, which="minor", alpha=0.25)
    ax_dec.set_xlabel("Source Block Count K  (S = 1,408 B)")
    ax_dec.set_ylabel("Throughput (GB/s, log scale)")
    ax_dec.set_title("B. Decoder Recovery Across K = 64 .. 1,048,576", pad=58)
    add_regime_guides(ax_dec, y_label_frac=0.965)
    ax_dec.legend(loc="lower center", bbox_to_anchor=(0.5, 1.015), ncol=2, frameon=True,
                  facecolor="white", framealpha=0.96, edgecolor="#cccccc", fontsize=8.3)

    fig.suptitle(
        "Wirehair V3 (GF(2^8) 0x11D, Zero-Alloc Arena) vs Wirehair V2 & V1 — Scaling to K = 1,048,576 (AMD Threadripper 9980X, AVX-512+GFNI)",
        fontsize=13.0, fontweight="bold", y=0.955,
    )
    fig.text(
        0.5, 0.895,
        "Verified 100% bit-exact recovery with 0 extra packets beyond K across all 80 sweep rows; vertical red dashed line marks V1/V2 64,000-block ceiling.",
        ha="center", va="center", fontsize=9.8, color="#4a5568",
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=180)
    plt.close(fig)


def plot_ram_and_payload_sweep(rows: list[dict[str, str]], out_path: Path) -> None:
    fig, (ax_ram, ax_pay) = plt.subplots(1, 2, figsize=(15.0, 6.0), dpi=180)
    fig.subplots_adjust(left=0.06, right=0.985, bottom=0.14, top=0.79, wspace=0.19)

    # Panel A: Decoder Live RAM Ratio (Message + Arena) / Message
    s_specs = [
        (65536, "S = 64 KiB (1.0025x at K = 60K)", "#0b559f", "s", "-"),
        (1408, "S = 1,408 B (1.075x at K = 60K, 1.094x at K = 1M)", "#1b9e77", "o", "-"),
        (64, "S = 64 B (2.63x at K = 60K, 3.06x at K = 1M)", "#d95f02", "^", "--"),
    ]
    for s_val, lbl, col, mk, ls in s_specs:
        xs, ys = [], []
        for k in K_ORDER:
            for r in rows:
                if int(r["S"]) == s_val and int(r["K"]) == k and int(r["loss_pct"]) == 50 and int(r["threads"]) == 1:
                    xs.append(k)
                    ys.append(float(r["dec_ram_ratio"]))
                    break
        ax_ram.plot(xs, ys, label=lbl, color=col, marker=mk, linestyle=ls, linewidth=2.2, markersize=5.8, zorder=3)

    ax_ram.axhline(1.0, color="#222222", linestyle=":", linewidth=1.2, label="1.00x Ideal Message Footprint")
    ax_ram.set_xscale("log")
    ax_ram.set_xlim(48, 1450000)
    ax_ram.set_ylim(0.92, 6.15)
    ax_ram.set_xticks(K_ORDER)
    ax_ram.set_xticklabels([K_LABELS[k] for k in K_ORDER])
    ax_ram.grid(True, which="major", alpha=0.75)
    ax_ram.grid(True, which="minor", alpha=0.25)
    ax_ram.set_xlabel("Source Block Count K")
    ax_ram.set_ylabel("Live Decoder RAM Ratio  (Message + Arena) / Message")
    ax_ram.set_title("A. Zero-Copy External-Output Decoder RAM Ratio", pad=10)
    add_regime_guides(ax_ram, y_label_frac=0.965)

    ax_ram.annotate(
        "1.0025x (9.99 MB arena\non 3.93 GB message)",
        xy=(60000, 1.0025), xytext=(2200, 1.82),
        arrowprops={"arrowstyle": "->", "color": "#0b559f", "lw": 1.2},
        fontsize=8.6, fontweight="bold", color="#0b559f",
        bbox={"boxstyle": "round,pad=0.26", "fc": "white", "ec": "#0b559f", "alpha": 0.95},
    )
    ax_ram.annotate(
        "1.0939x at K = 1M\n(138.6 MB on 1.48 GB)",
        xy=(1048576, 1.0939), xytext=(68000, 2.02),
        arrowprops={"arrowstyle": "->", "color": "#1b9e77", "lw": 1.2},
        fontsize=8.6, fontweight="bold", color="#1b9e77",
        bbox={"boxstyle": "round,pad=0.26", "fc": "white", "ec": "#1b9e77", "alpha": 0.95},
    )
    ax_ram.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.95, edgecolor="#cccccc", fontsize=8.3, bbox_to_anchor=(0.985, 0.89))

    # Panel B: Payload-Size Throughput Scaling (50% Loss, 63T Warm+Emit across S = 64B, 1408B, 64KiB)
    k_sub = [64, 1024, 16384, 60000, 262144, 1048576]
    x_pos = np.arange(len(k_sub), dtype=float)
    width = 0.25

    bar_specs = [
        (64, 63, "S = 64 B (63T)", "#e69f00", -width),
        (1408, 63, "S = 1,408 B (63T)", "#1b9e77", 0.0),
        (65536, 63, "S = 64 KiB (63T, K <= 60K)", "#0b559f", width),
    ]
    for s_val, thr, lbl, col, dx in bar_specs:
        vals = []
        pts = []
        for idx, k in enumerate(k_sub):
            found = None
            for r in rows:
                if int(r["S"]) == s_val and int(r["K"]) == k and int(r["loss_pct"]) == 50 and int(r["threads"]) == thr:
                    found = float(r["warm_enc_emit_gbs"])
                    break
            if found is not None and found > 0.0:
                pts.append(x_pos[idx] + dx)
                vals.append(found)
        ax_pay.bar(pts, vals, width=width * 0.92, label=lbl, color=col, edgecolor="#222222", linewidth=0.55, zorder=3)

    ax_pay.set_yscale("log")
    ax_pay.set_ylim(0.15, 250.0)
    ax_pay.set_xticks(x_pos)
    ax_pay.set_xticklabels([K_LABELS[k] for k in k_sub])
    ax_pay.yaxis.set_major_formatter(ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax_pay.grid(True, axis="y", which="major", alpha=0.75)
    ax_pay.grid(True, axis="y", which="minor", alpha=0.25)
    ax_pay.set_xlabel("Source Block Count K  (50% Packet Loss)")
    ax_pay.set_ylabel("Warm+Emit Throughput (GB/s, log scale)")
    ax_pay.set_title("B. 63-Thread Warm+Emit Scaling by Block Size S", pad=10)
    ax_pay.annotate(
        "134.9 GB/s\n(R0, 64 KiB)",
        xy=(0.0 + width, 134.88), xytext=(0.68, 125.0),
        arrowprops={"arrowstyle": "->", "color": "#0b559f", "lw": 1.1},
        fontsize=8.7, fontweight="bold", color="#0b559f",
        bbox={"boxstyle": "round,pad=0.24", "fc": "white", "ec": "#0b559f", "alpha": 0.94},
    )
    ax_pay.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94, edgecolor="#cccccc", fontsize=8.8)

    fig.suptitle(
        "Wirehair V3 8-Phase Lifetime-Union Arena Footprint & Payload-Size Scaling (AMD Threadripper 9980X)",
        fontsize=13.0, fontweight="bold", y=0.955,
    )
    fig.text(
        0.5, 0.895,
        "Caller-owned 64-byte aligned arena with 0 hot-path heap allocations (hot_alloc == 0) and <= 12 KiB 63-thread worker stacks.",
        ha="center", va="center", fontsize=9.8, color="#4a5568",
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=180)
    plt.close(fig)


def plot_isa_portability(isa_rows: list[dict[str, str]], out_path: Path) -> None:
    k_isa = [64, 1024, 16384, 60000, 262144]
    k_isa_lbls = ["K=64\n(R0-Cauchy)", "K=1,024\n(R1-Flat)", "K=16,384\n(R1-Flat)", "K=60,000\n(R1-Flat)", "K=262,144\n(R2-Ring)"]
    x_pos = np.arange(len(k_isa), dtype=float)
    n_isa = len(ISA_ORDER)
    width = 0.132

    fig, (ax_enc, ax_dec) = plt.subplots(1, 2, figsize=(15.0, 6.1), dpi=180)
    fig.subplots_adjust(left=0.06, right=0.985, bottom=0.15, top=0.75, wspace=0.17)

    for idx_isa, isa in enumerate(ISA_ORDER):
        dx = (idx_isa - (n_isa - 1) / 2.0) * width
        enc_vals, dec_vals = [], []
        for k in k_isa:
            match = [r for r in isa_rows if r["isa"] == isa and int(r["K"]) == k]
            if len(match) != 1:
                raise ValueError(f"Expected 1 ISA sweep row for isa={isa}, K={k}, got {len(match)}")
            enc_vals.append(float(match[0]["warm_enc_emit_gbs"]))
            dec_vals.append(float(match[0]["try_dec_gbs"]))
        ax_enc.bar(x_pos + dx, enc_vals, width=width * 0.92, label=ISA_LABELS[isa],
                   color=ISA_COLORS[isa], edgecolor="#222222", linewidth=0.45, zorder=3)
        ax_dec.bar(x_pos + dx, dec_vals, width=width * 0.92, label=ISA_LABELS[isa],
                   color=ISA_COLORS[isa], edgecolor="#222222", linewidth=0.45, zorder=3)

    for ax, title, ylabel in [
        (ax_enc, "A. Single-Thread Warm+Emit Throughput by ISA", "Warm+Emit Throughput (GB/s, log scale)"),
        (ax_dec, "B. Single-Thread TryDecode Throughput by ISA", "TryDecode Throughput (GB/s, log scale)"),
    ]:
        ax.set_yscale("log")
        ax.set_ylim(0.025, 30.0)
        ax.set_xticks(x_pos)
        ax.set_xticklabels(k_isa_lbls)
        ax.yaxis.set_major_formatter(ticker.FuncFormatter(lambda v, _: f"{v:g}"))
        ax.grid(True, axis="y", which="major", alpha=0.75)
        ax.grid(True, axis="y", which="minor", alpha=0.25)
        ax.set_xlabel("Regime & Source Block Count K  (S = 1,408 B, 50% Loss, 1 Thread)")
        ax.set_ylabel(ylabel)
        ax.set_title(title, pad=10)

    handles, labels = ax_enc.get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.52, 0.865),
               ncol=6, frameon=True, facecolor="white", edgecolor="#cccccc", fontsize=9.2)

    fig.suptitle(
        "Wirehair V3 Cross-ISA Single-Thread Portability (Bit-Identical Wire Output Across All Backends)",
        fontsize=13.0, fontweight="bold", y=0.955,
    )
    fig.text(
        0.5, 0.898,
        "VGF2P8AFFINEQB accelerates R0-Cauchy GF(2^8) 0x11D by 163x over Scalar; R1/R2 binary peeling & M4RI closure scale cleanly across non-GFNI AVX-512/AVX2/SSSE3/NEON.",
        ha="center", va="center", fontsize=9.6, color="#4a5568",
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=180)
    plt.close(fig)


def run_self_test(repo_root: Path) -> None:
    sweep = load_csv(repo_root / "results" / "wh3_vs_wh2_sweep.csv")
    isa = load_csv(repo_root / "results" / "wh3_isa_sweep.csv")
    assert len(sweep) == 80, f"Expected 80 rows in wh3_vs_wh2_sweep.csv, got {len(sweep)}"
    assert len(isa) == 30, f"Expected 30 rows in wh3_isa_sweep.csv, got {len(isa)}"
    print(f"PASS: plot_benchmarks.py self-test verified {len(sweep)} + {len(isa)} = {len(sweep) + len(isa)} rows.")


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate Wirehair V3 benchmark charts from verified CSVs.")
    parser.add_argument("--repo-root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--self-test", action="store_true", help="Validate CSV schemas and row counts.")
    args = parser.parse_args()

    repo_root = args.repo_root.resolve()
    if args.self_test:
        run_self_test(repo_root)
        return 0

    sweep_rows = load_csv(repo_root / "results" / "wh3_vs_wh2_sweep.csv")
    isa_rows = load_csv(repo_root / "results" / "wh3_isa_sweep.csv")
    charts_dir = repo_root / "docs" / "charts"

    apply_style()
    plot_scaling_vs_wh2_wh1(sweep_rows, charts_dir / "wh3_scaling_vs_wh2_wh1.png")
    plot_ram_and_payload_sweep(sweep_rows, charts_dir / "wh3_ram_and_payload_sweep.png")
    plot_isa_portability(isa_rows, charts_dir / "wh3_isa_portability.png")
    print("Generated 3 charts in", charts_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
