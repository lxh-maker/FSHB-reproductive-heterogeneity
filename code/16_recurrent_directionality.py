#!/usr/bin/env python3
"""Steiger-style sample-scale directionality checks for recurrent non-FSHB proteins."""

from __future__ import annotations

import csv
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "data" / "results" / "sentinel_all_primary_significant_pairs.csv"
OUTPUT = ROOT / "data" / "results" / "recurrent_proteins_steiger_directionality.csv"
REPORT = ROOT / "data" / "results" / "recurrent_proteins_steiger_directionality.md"
PROTEINS = {"FGF5", "RSPO3", "TFPI"}


def norm_sf(value: float) -> float:
    return 0.5 * math.erfc(value / math.sqrt(2))


def r2_from_z(z_value: float, sample_size: float) -> float:
    return z_value * z_value / (z_value * z_value + sample_size - 2)


def fisher_one_sided(r2_exposure: float, n_exposure: float, r2_outcome: float, n_outcome: float) -> float:
    statistic = (math.atanh(math.sqrt(r2_exposure)) - math.atanh(math.sqrt(r2_outcome))) / math.sqrt(
        1 / (n_exposure - 3) + 1 / (n_outcome - 3)
    )
    return norm_sf(statistic)


def main() -> None:
    with INPUT.open("r", encoding="utf-8", newline="") as handle:
        rows = [row for row in csv.DictReader(handle) if row["target_symbol"] in PROTEINS]
    expected = {"FGF5": 2, "RSPO3": 4, "TFPI": 3}
    observed = {protein: sum(row["target_symbol"] == protein for row in rows) for protein in PROTEINS}
    if observed != expected:
        raise ValueError(f"Unexpected recurrent-pair counts: {observed}")

    output_rows: list[dict[str, object]] = []
    for row in rows:
        n_exposure = float(row["pqtl_sample_size"])
        cases = float(row["outcome_cases"])
        controls = float(row["outcome_controls"])
        n_total = cases + controls
        n_effective = 4 / (1 / cases + 1 / controls)
        z_exposure = abs(float(row["beta_exposure"]) / float(row["standard_error_exposure"]))
        z_outcome = abs(float(row["beta_outcome"]) / float(row["standard_error_outcome"]))
        exposure_r2 = r2_from_z(z_exposure, n_exposure)
        outcome_r2_effective = r2_from_z(z_outcome, n_effective)
        outcome_r2_total = r2_from_z(z_outcome, n_total)
        output_rows.append(
            {
                "protein": row["target_symbol"],
                "sentinel_rsid": row["rsid"],
                "outcome_accession": row["outcome_accession"],
                "outcome_trait": row["outcome_trait"],
                "direction": row["direction"],
                "n_exposure": n_exposure,
                "outcome_cases": cases,
                "outcome_controls": controls,
                "outcome_n_effective": n_effective,
                "exposure_z": z_exposure,
                "outcome_z": z_outcome,
                "r2_exposure_sample_scale": exposure_r2,
                "r2_outcome_effective_n": outcome_r2_effective,
                "r2_outcome_total_n": outcome_r2_total,
                "r2_ratio_exposure_to_outcome_effective_n": exposure_r2 / outcome_r2_effective,
                "steiger_supports_protein_to_disease": exposure_r2 > outcome_r2_effective,
                "steiger_one_sided_p_effective_n": fisher_one_sided(
                    exposure_r2, n_exposure, outcome_r2_effective, n_effective
                ),
            }
        )

    output_rows.sort(key=lambda item: (str(item["protein"]), str(item["outcome_trait"])))
    with OUTPUT.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(output_rows[0]))
        writer.writeheader()
        writer.writerows(output_rows)

    lines = [
        "# Directionality sensitivity analysis for recurrent non-FSHB proteins",
        "",
        "Binary-outcome R2 uses the conservative effective sample size 4/(1/cases+1/controls). This sample-scale Steiger check is not a substitute for reverse MR with independent disease instruments.",
        "",
        "| Protein | Outcome | Exposure R2 | Outcome R2 | R2 ratio | One-sided P | Supports protein to disease |",
        "|---|---|---:|---:|---:|---:|---|",
    ]
    for row in output_rows:
        lines.append(
            "| {protein} | {outcome_trait} | {r2_exposure_sample_scale:.4g} | "
            "{r2_outcome_effective_n:.4g} | {r2_ratio_exposure_to_outcome_effective_n:.2f} | "
            "{steiger_one_sided_p_effective_n:.3g} | {support} |".format(
                **row,
                support="YES" if row["steiger_supports_protein_to_disease"] else "NO",
            )
        )
    lines.extend(
        [
            "",
            "Interpretation boundary: the same cis sentinel underlies each comparison, so horizontal pleiotropy remains possible. Dual-window colocalization is required before locus-level prioritization.",
            "",
        ]
    )
    REPORT.write_text("\n".join(lines), encoding="utf-8")
    supported = sum(bool(row["steiger_supports_protein_to_disease"]) for row in output_rows)
    print(f"supported={supported}/{len(output_rows)}; output={OUTPUT}")


if __name__ == "__main__":
    main()
