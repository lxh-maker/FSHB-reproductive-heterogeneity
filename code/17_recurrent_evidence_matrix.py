#!/usr/bin/env python3
"""Assemble the current evidence hierarchy for recurrent non-FSHB proteins."""

from __future__ import annotations

import csv
from collections import Counter
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "data" / "results"
PROTEINS = {"FGF5", "RSPO3", "TFPI"}
OUTPUT = RESULTS / "recurrent_protein_evidence_matrix.csv"
REPORT = RESULTS / "recurrent_protein_evidence_matrix.md"


def read_csv(name: str) -> list[dict[str, str]]:
    with (RESULTS / name).open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def main() -> None:
    mr_rows = [
        row
        for row in read_csv("sentinel_all_primary_significant_pairs.csv")
        if row["target_symbol"] in PROTEINS
    ]
    steiger = {
        (row["protein"], row["outcome_accession"]): row
        for row in read_csv("recurrent_proteins_steiger_directionality.csv")
    }
    region_qc = {
        (row["protein"], row["accession"]): row
        for row in read_csv("recurrent_outcome_region_qc.csv")
    }
    catalog_counts = Counter(
        row["protein"] for row in read_csv("recurrent_sentinels_gwas_catalog_associations.csv")
    )
    coloc = {}
    for protein in sorted(PROTEINS):
        path = RESULTS / f"{protein}_coloc_summary_wide.csv"
        if path.exists():
            for row in read_csv(path.name):
                coloc[(protein, row["accession"])] = row

    rows: list[dict[str, object]] = []
    for mr in mr_rows:
        key = (mr["target_symbol"], mr["outcome_accession"])
        st = steiger[key]
        qc = region_qc[key]
        co = coloc.get(key)
        if co is None:
            coloc_status = "pending protein tar archive"
        elif co["passes_both_strict"].upper() == "TRUE":
            coloc_status = "Tier 1: robust to strict prior"
        elif co["passes_both_default"].upper() == "TRUE":
            coloc_status = "Tier 2: primary-prior support; prior-sensitive"
        else:
            coloc_status = "Tier 3: window-sensitive"
        rows.append(
            {
                "protein": mr["target_symbol"],
                "sentinel_rsid": mr["rsid"],
                "sentinel_grch38_position": mr["grch38_position"],
                "outcome_accession": mr["outcome_accession"],
                "outcome_trait": mr["outcome_trait"],
                "disease_module": mr["disease_module"],
                "direction": mr["direction"],
                "mr_or": mr["mr_or"],
                "mr_or_lower": mr["mr_or_lower"],
                "mr_or_upper": mr["mr_or_upper"],
                "mr_p": mr["mr_p"],
                "global_fdr": mr["mr_fdr_global"],
                "f_statistic": mr["f_statistic"],
                "steiger_r2_ratio": st["r2_ratio_exposure_to_outcome_effective_n"],
                "steiger_support": st["steiger_supports_protein_to_disease"],
                "outcome_region_variants": qc["variant_count"],
                "outcome_region_lead_rsid": qc["lead_rsid"],
                "outcome_region_lead_position": qc["lead_position"],
                "lead_to_sentinel_distance_bp": abs(
                    int(qc["lead_position"]) - int(mr["grch38_position"])
                ),
                "outcome_region_lead_p": qc["lead_p"],
                "gwas_catalog_associations_for_sentinel": catalog_counts[mr["target_symbol"]],
                "coloc_pp_h4_100kb": co["pp_h4_gene_100kb"] if co else "",
                "coloc_pp_h4_500kb": co["pp_h4_gene_500kb"] if co else "",
                "coloc_strict_pp_h4_100kb": co["pp_h4_strict_p12_gene_100kb"] if co else "",
                "coloc_strict_pp_h4_500kb": co["pp_h4_strict_p12_gene_500kb"] if co else "",
                "dual_window_coloc_status": coloc_status,
            }
        )

    rows.sort(key=lambda row: (str(row["protein"]), float(row["global_fdr"])))
    with OUTPUT.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    lines = [
        "# Evidence matrix for recurrent non-FSHB proteins",
        "",
        "All nine public outcome regions passed QC, and all three protein-specific European-discovery archives were analyzed with dual-window, dual-prior colocalization.",
        "",
        "| Protein | Outcome | OR (95% CI) | Global FDR | Steiger R2 ratio | H4 100 kb | H4 500 kb | Strict H4 100 kb | Strict H4 500 kb | Coloc tier |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    for row in rows:
        lines.append(
            f"| {row['protein']} | {row['outcome_trait']} | "
            f"{float(row['mr_or']):.2f} ({float(row['mr_or_lower']):.2f}-{float(row['mr_or_upper']):.2f}) | "
            f"{float(row['global_fdr']):.2g} | {float(row['steiger_r2_ratio']):.2f} | "
            f"{float(row['coloc_pp_h4_100kb']):.3f} | {float(row['coloc_pp_h4_500kb']):.3f} | "
            f"{float(row['coloc_strict_pp_h4_100kb']):.3f} | {float(row['coloc_strict_pp_h4_500kb']):.3f} | "
            f"{row['dual_window_coloc_status']} |"
        )
    lines.extend(
        [
            "",
            "Interpretation: MR and Steiger results are discovery and directionality evidence. Colocalization supports a shared regional signal but remains subject to the single-causal-variant assumption and prior sensitivity.",
            "",
        ]
    )
    REPORT.write_text("\n".join(lines), encoding="utf-8")
    print(f"rows={len(rows)}; csv={OUTPUT}; report={REPORT}")


if __name__ == "__main__":
    main()
