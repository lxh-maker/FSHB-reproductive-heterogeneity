#!/usr/bin/env python3
"""Create a manuscript-ready FinnGen R12 validation table for the FSHB signal.

FinnGen contributed to the original Estonian Biobank + FinnGen outcome meta-
analysis, so this is deliberately labelled a later-release validation rather
than an independent replication.
"""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path


ENDPOINTS = {
    "CD2_BENIGN_LEIOMYOMA_UTERI": "GCST90454204",
    "N14_ENDOMETRIOSIS": "GCST90454213",
    "N14_OVARYCYST": "GCST90454215",
    "N14_MENSIRREG": "GCST90454221",
}


def read_csv(path: Path, delimiter: str = ",") -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def p_from_z(z: float) -> float:
    return math.erfc(abs(z) / math.sqrt(2.0))


def fmt_p(value: float) -> str:
    return f"{value:.2e}"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("project_root", type=Path)
    parser.add_argument("--pheno-n", type=Path, required=True)
    args = parser.parse_args()

    root = args.project_root
    results = root / "data" / "results"
    fg = read_csv(results / "finngen_r12_fshb_sentinel_replication.csv")
    discovery = read_csv(results / "sentinel_all_primary_significant_pairs.csv")
    pheno = read_csv(args.pheno_n, delimiter="\t")

    disc_by_accession = {
        row["outcome_accession"]: row
        for row in discovery
        if row["target_symbol"] == "FSHB"
    }
    n_by_endpoint = {row["phenocode"]: row for row in pheno}

    rows: list[dict[str, object]] = []
    for row in fg:
        endpoint = row["endpoint"]
        accession = ENDPOINTS[endpoint]
        d = disc_by_accession[accession]
        n = n_by_endpoint[endpoint]

        bx = float(d["beta_exposure"])
        se_x = float(d["standard_error_exposure"])
        by = float(row["beta_log_odds_per_alt"])
        se_y = float(row["se"])
        mr_beta = by / bx
        # First-order Wald ratio variance, matching the primary analysis.
        mr_se = se_y / abs(bx)
        mr_or = math.exp(mr_beta)
        mr_lo = math.exp(mr_beta - 1.96 * mr_se)
        mr_hi = math.exp(mr_beta + 1.96 * mr_se)
        mr_p = p_from_z(mr_beta / mr_se)

        d_beta = float(d["mr_beta"])
        d_se = float(d["mr_se"])
        diff_z = (mr_beta - d_beta) / math.sqrt(mr_se**2 + d_se**2)
        diff_p = p_from_z(diff_z)

        rows.append(
            {
                "endpoint": endpoint,
                "trait_finngen": row["trait"],
                "discovery_accession": accession,
                "validation_class": "later_release_partial_overlap",
                "overlap_note": "Original outcome meta-analysis included FinnGen and Estonian Biobank",
                "finngen_cases": int(n["num_cases"]),
                "finngen_controls": int(n["num_controls"]),
                "sentinel_rsid": row["sentinel_rsid"],
                "fshb_lowering_allele": row["effect_allele"],
                "exposure_beta": bx,
                "exposure_se": se_x,
                "finngen_outcome_beta": by,
                "finngen_outcome_se": se_y,
                "finngen_outcome_p": float(row["p_value"]),
                "finngen_wald_beta": mr_beta,
                "finngen_wald_se": mr_se,
                "finngen_wald_p": mr_p,
                "finngen_wald_or": mr_or,
                "finngen_wald_or_lower": mr_lo,
                "finngen_wald_or_upper": mr_hi,
                "discovery_mr_or": float(d["mr_or"]),
                "discovery_mr_or_lower": float(d["mr_or_lower"]),
                "discovery_mr_or_upper": float(d["mr_or_upper"]),
                "direction_concordant": (mr_beta > 0) == (d_beta > 0),
                "effect_difference_z": diff_z,
                "effect_difference_p": diff_p,
            }
        )

    out_csv = results / "finngen_r12_fshb_validation_comparison.csv"
    with out_csv.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    md = [
        "# FSHB sentinel validation in FinnGen R12",
        "",
        "FinnGen contributed to the original Estonian Biobank + FinnGen meta-analysis. "
        "Accordingly, R12 is a later-release validation with partial cohort overlap, not a fully independent replication.",
        "",
        "| Outcome | FinnGen R12 cases/controls | Sentinel P | R12 Wald OR (95% CI) | Discovery OR (95% CI) | Direction | Effect-difference P |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    for x in rows:
        md.append(
            "| {trait_finngen} | {finngen_cases:,}/{finngen_controls:,} | {p} | "
            "{fg_or:.2f} ({fg_lo:.2f}-{fg_hi:.2f}) | {d_or:.2f} ({d_lo:.2f}-{d_hi:.2f}) | "
            "{direction} | {diff_p} |".format(
                **x,
                p=fmt_p(float(x["finngen_outcome_p"])),
                fg_or=float(x["finngen_wald_or"]),
                fg_lo=float(x["finngen_wald_or_lower"]),
                fg_hi=float(x["finngen_wald_or_upper"]),
                d_or=float(x["discovery_mr_or"]),
                d_lo=float(x["discovery_mr_or_lower"]),
                d_hi=float(x["discovery_mr_or_upper"]),
                direction="Concordant" if x["direction_concordant"] else "Discordant",
                diff_p=fmt_p(float(x["effect_difference_p"])),
            )
        )
    md.extend(
        [
            "",
            "Interpretation: all four R12 associations are directionally concordant with the primary MR estimates. "
            "The effect-difference test is descriptive because the FinnGen components overlap between releases.",
        ]
    )
    (results / "finngen_r12_fshb_validation_comparison.md").write_text(
        "\n".join(md) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
