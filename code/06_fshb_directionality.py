from __future__ import annotations

import csv
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "data" / "results" / "sentinel_all_primary_significant_pairs.csv"
OUTPUT = ROOT / "data" / "results" / "FSHB_steiger_directionality.csv"
REPORT = ROOT / "data" / "results" / "FSHB_steiger_directionality.md"


def norm_sf(value: float) -> float:
    return 0.5 * math.erfc(value / math.sqrt(2))


def r2_from_z(z_value: float, sample_size: float) -> float:
    return z_value * z_value / (z_value * z_value + sample_size - 2)


def fisher_one_sided(r2_exposure: float, n_exposure: float, r2_outcome: float, n_outcome: float) -> float:
    r_exposure = math.sqrt(r2_exposure)
    r_outcome = math.sqrt(r2_outcome)
    statistic = (math.atanh(r_exposure) - math.atanh(r_outcome)) / math.sqrt(
        1 / (n_exposure - 3) + 1 / (n_outcome - 3)
    )
    return norm_sf(statistic)


def main() -> None:
    with INPUT.open("r", encoding="utf-8", newline="") as handle:
        rows = [row for row in csv.DictReader(handle) if row["target_symbol"] == "FSHB"]
    if len(rows) != 8:
        raise ValueError(f"Expected eight FSHB associations, found {len(rows)}")

    output_rows: list[dict[str, str | float | bool]] = []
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

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(output_rows[0]))
        writer.writeheader()
        writer.writerows(output_rows)

    lines = [
        "# FSHB Steiger directionality sensitivity analysis",
        "",
        "This is a sample-scale directionality check. For binary outcomes, the conservative effective sample size 4/(1/cases+1/controls) is used; it is not a substitute for reverse MR with independent disease instruments.",
        "",
        "| Outcome | Exposure R2 | Outcome R2 (effective N) | R2 ratio | One-sided P | Supports protein to disease |",
        "|---|---:|---:|---:|---:|---|",
    ]
    for row in sorted(output_rows, key=lambda item: str(item["outcome_trait"])):
        lines.append(
            "| {outcome_trait} | {r2_exposure_sample_scale:.4g} | "
            "{r2_outcome_effective_n:.4g} | "
            "{r2_ratio_exposure_to_outcome_effective_n:.2f} | "
            "{steiger_one_sided_p_effective_n:.3g} | {support} |".format(
                **row,
                support="YES" if row["steiger_supports_protein_to_disease"] else "NO",
            )
        )
    lines.extend(
        [
            "",
            "Interpretation boundary: all comparisons use the same sentinel and therefore cannot rule out horizontal pleiotropy. Regional colocalization is the complementary locus-level check.",
            "",
        ]
    )
    REPORT.write_text("\n".join(lines), encoding="utf-8")
    print(f"outcomes={len(output_rows)}; output={OUTPUT}")


if __name__ == "__main__":
    main()
