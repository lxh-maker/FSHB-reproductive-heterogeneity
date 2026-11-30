#!/usr/bin/env python3
"""Plot FinnGen R12 sentinel validation and cis-excluded reverse MR."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


ORDER = ["Uterine leiomyoma", "Endometriosis", "Ovarian cyst", "Irregular menstruation"]


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("results_dir", type=Path)
    parser.add_argument("figure_dir", type=Path)
    args = parser.parse_args()
    args.figure_dir.mkdir(parents=True, exist_ok=True)

    validation = {r["trait_finngen"]: r for r in read_csv(args.results_dir / "finngen_r12_fshb_validation_comparison.csv")}
    reverse = {
        r["trait"]: r
        for r in read_csv(args.results_dir / "finngen_r12_reverse_mr_fshb_results.csv")
        if r["sensitivity"] == "exclude_fshb_locus"
        and r["method"] in ("IVW multiplicative random effects", "Wald ratio", "Not estimable")
    }

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.titlesize": 11,
        "axes.labelsize": 9,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.5), gridspec_kw={"wspace": 0.52})
    y = np.arange(len(ORDER))[::-1]

    ax = axes[0]
    for offset, prefix, label, color, marker in [
        (0.10, "discovery", "Primary meta-analysis", "#333333", "o"),
        (-0.10, "finngen", "FinnGen R12 validation", "#0072B2", "s"),
    ]:
        centers, lower, upper = [], [], []
        for trait in ORDER:
            row = validation[trait]
            if prefix == "discovery":
                centers.append(float(row["discovery_mr_or"]))
                lower.append(float(row["discovery_mr_or_lower"]))
                upper.append(float(row["discovery_mr_or_upper"]))
            else:
                centers.append(float(row["finngen_wald_or"]))
                lower.append(float(row["finngen_wald_or_lower"]))
                upper.append(float(row["finngen_wald_or_upper"]))
        centers = np.asarray(centers)
        lower = np.asarray(lower)
        upper = np.asarray(upper)
        ax.errorbar(
            centers, y + offset,
            xerr=np.vstack([centers - lower, upper - centers]),
            fmt=marker, color=color, ecolor=color, capsize=2.5,
            markersize=5, linewidth=1.2, label=label,
        )
    ax.axvline(1, color="#888888", linestyle="--", linewidth=1)
    ax.set_xscale("log")
    ax.set_xlim(1.25, 5.4)
    ax.set_xticks([1.5, 2, 3, 4, 5], labels=["1.5", "2", "3", "4", "5"])
    ax.set_yticks(y, ORDER)
    ax.set_xlabel("OR per genetically predicted 1-SD higher FSHB")
    ax.set_title("A  Sentinel-effect validation", loc="left", fontweight="bold")
    ax.grid(axis="x", color="#E6E6E6", linewidth=0.7)
    ax.legend(frameon=False, fontsize=7.7, loc="upper right")

    ax = axes[1]
    plotted = []
    for trait, yy in zip(ORDER, y):
        row = reverse[trait]
        if row["method"] == "Not estimable":
            ax.text(0.0, yy, "No non-cis instrument", ha="center", va="center", color="#777777", fontsize=8)
            continue
        beta = float(row["beta_fshb_sd_per_logodds"])
        lo = float(row["ci_lower"])
        hi = float(row["ci_upper"])
        ax.errorbar(
            beta, yy, xerr=[[beta - lo], [hi - beta]], fmt="D",
            color="#D55E00", ecolor="#D55E00", capsize=3,
            markersize=5, linewidth=1.2,
        )
        plotted.append(beta)
    ax.axvline(0, color="#888888", linestyle="--", linewidth=1)
    ax.set_xlim(-0.11, 0.11)
    ax.set_yticks(y, ORDER)
    ax.set_xlabel("Reverse MR beta: FSHB SD per log-odds disease liability")
    ax.set_title("B  Reverse MR excluding FSHB +/-1 Mb", loc="left", fontweight="bold")
    ax.grid(axis="x", color="#E6E6E6", linewidth=0.7)

    for ax in axes:
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    fig.text(
        0.01, 0.01,
        "FinnGen R12 partially overlaps the FinnGen component of the primary outcome meta-analysis; panel A is later-release validation, not fully independent replication.",
        fontsize=7.2, color="#555555",
    )
    fig.subplots_adjust(bottom=0.19, left=0.18, right=0.98, top=0.90)
    for ext in ("png", "pdf"):
        fig.savefig(args.figure_dir / f"Figure_FSHB_validation_reverse_MR.{ext}", dpi=400, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
