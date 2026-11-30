#!/usr/bin/env python3
"""Build a compact external ancestry evidence table for the FSHB sentinel."""

import csv
import gzip
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GWAS = ROOT / "analysis_cache" / "external_gwas"
OUT = ROOT / "analysis_cache" / "results"
OUT.mkdir(parents=True, exist_ok=True)
TARGET = "rs11031006"


def find_row(path: Path):
    if not path.exists():
        return None
    with gzip.open(path, "rt", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            if row.get("SNP") == TARGET:
                return row
    return None


records = []
fibroid_path = OUT / "fshb_cross_ancestry_fibroid_validation.csv"
with fibroid_path.open("r", encoding="utf-8-sig", newline="") as handle:
    for row in csv.DictReader(handle):
        records.append(
            {
                "trait": "Uterine fibroid",
                "ancestry": row["ancestry"],
                "accession_or_source": row["accession"],
                "effect_allele": row["effect_allele"].upper(),
                "other_allele": row["other_allele"].upper(),
                "effect_allele_frequency": row["effect_allele_frequency"],
                "association_metric": "beta",
                "association_value": row["outcome_beta"],
                "association_se": row["outcome_se"],
                "p_value": row["outcome_p"],
                "weighted_n_or_cases_controls": f"{row['cases']} cases/{row['controls']} controls",
                "direction_for_higher_FSHB": row["direction_for_higher_FSHB"],
                "replication_label": "significant directional replication",
            }
        )

compact_path = GWAS / "koller2026_endometriosis_rs11031006.tsv"
if compact_path.exists():
    with compact_path.open("r", encoding="utf-8", newline="") as handle:
        endometriosis_rows = [(r.pop("ancestry"), r) for r in csv.DictReader(handle, delimiter="\t")]
else:
    endometriosis_rows = []
    for ancestry, filename in [
        ("East Asian", "endometriosis_EAS.txt.gz"),
        ("African", "endometriosis_AFR.txt.gz"),
        ("Admixed American", "endometriosis_AMR.txt.gz"),
    ]:
        row = find_row(GWAS / filename)
        if row is not None:
            endometriosis_rows.append((ancestry, row))

for ancestry, row in endometriosis_rows:
    z = float(row["Z"])
    p = float(row["P.value"])
    # A lowers FSHB in UKB-PPP; a negative outcome Z therefore implies higher FSHB risk.
    higher_fshb_direction = "risk" if z < 0 else "protective"
    label = (
        "significant directional replication" if p < 0.05 and higher_fshb_direction == "risk"
        else "significant discordance" if p < 0.05
        else "null" if p >= 0.20
        else "concordant trend" if higher_fshb_direction == "risk"
        else "discordant non-significant"
    )
    records.append(
        {
            "trait": "Endometriosis",
            "ancestry": ancestry,
            "accession_or_source": "Koller et al. 2026 / Zenodo 18983492",
            "effect_allele": row["Allele1"].upper(),
            "other_allele": row["Allele2"].upper(),
            "effect_allele_frequency": row["Freq1"],
            "association_metric": "Z",
            "association_value": row["Z"],
            "association_se": "",
            "p_value": row["P.value"],
            "weighted_n_or_cases_controls": f"meta-analysis weight N={row['N']}",
            "direction_for_higher_FSHB": higher_fshb_direction,
            "replication_label": label,
        }
    )

csv_path = OUT / "fshb_external_ancestry_validation.csv"
with csv_path.open("w", encoding="utf-8-sig", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=records[0].keys())
    writer.writeheader()
    writer.writerows(records)

md_path = OUT / "fshb_external_ancestry_validation.md"
with md_path.open("w", encoding="utf-8") as handle:
    handle.write("# External ancestry validation at rs11031006\n\n")
    handle.write("| Trait | Ancestry | A1 frequency | Association | P | Higher-FSHB direction | Evidence label |\n")
    handle.write("|---|---|---:|---:|---:|---|---|\n")
    for r in records:
        assoc = f"{r['association_metric']}={float(r['association_value']):.4g}"
        handle.write(
            f"| {r['trait']} | {r['ancestry']} | {float(r['effect_allele_frequency']):.4g} | "
            f"{assoc} | {float(r['p_value']):.3g} | {r['direction_for_higher_FSHB']} | {r['replication_label']} |\n"
        )
    handle.write(
        "\nFibroid rows permit same-sentinel Wald estimates because beta and SE were available. "
        "The Koller et al. endometriosis files report sample-size-weighted Z statistics, so they are used only "
        "for allele-direction validation. Cross-ancestry estimates use a European exposure effect and are not "
        "ancestry-matched MR.\n"
    )

print(csv_path)
print(md_path)
