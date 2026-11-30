#!/usr/bin/env python3
"""Query GWAS Catalog for the sentinel variants of recurrent non-FSHB proteins."""

from __future__ import annotations

import csv
import json
import math
import re
import urllib.parse
import urllib.request
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = ROOT / "data" / "raw" / "gwas_catalog"
RESULTS_DIR = ROOT / "data" / "results"
SIGNIFICANT = RESULTS_DIR / "sentinel_all_primary_significant_pairs.csv"
API = "https://www.ebi.ac.uk/gwas/rest/api/v2/associations"
PROTEINS = ("FGF5", "RSPO3", "TFPI")


def numeric_value(value: object) -> float | None:
    if value in (None, ""):
        return None
    if isinstance(value, (int, float)):
        return float(value)
    match = re.search(r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?", str(value))
    return float(match.group(0)) if match else None


def read_sentinels() -> dict[str, dict[str, str]]:
    with SIGNIFICANT.open("r", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    result: dict[str, dict[str, str]] = {}
    for protein in PROTEINS:
        matches = [row for row in rows if row["target_symbol"] == protein]
        if not matches:
            raise ValueError(f"No significant rows for {protein}")
        keys = ("rsid", "effect_allele_exposure", "other_allele_exposure", "beta_exposure")
        for key in keys:
            if len({row[key] for row in matches}) != 1:
                raise ValueError(f"Inconsistent {key} for {protein}")
        result[protein] = {key: matches[0][key] for key in keys}
    return result


def fetch(rsid: str) -> dict:
    query = urllib.parse.urlencode({"rs_id": rsid, "size": 100})
    request = urllib.request.Request(
        f"{API}?{query}",
        headers={"Accept": "application/json", "User-Agent": "female-reproductive-pqtl-research/1.0"},
    )
    with urllib.request.urlopen(request, timeout=90) as response:
        return json.load(response)


def align_effect(
    catalog_allele: str,
    high_protein_allele: str,
    other_allele: str,
    beta: object,
    odds_ratio: object,
) -> tuple[str, str]:
    if not catalog_allele or catalog_allele not in {high_protein_allele, other_allele}:
        return "unknown", ""
    orientation = "same" if catalog_allele == high_protein_allele else "flipped"
    beta_value = numeric_value(beta)
    odds_ratio_value = numeric_value(odds_ratio)
    if beta_value is not None:
        value = beta_value
        if orientation == "flipped":
            value = -value
        return orientation, f"beta={value:.6g}"
    if odds_ratio_value is not None:
        value = odds_ratio_value
        if orientation == "flipped" and value > 0:
            value = 1.0 / value
        return orientation, f"OR={value:.6g}"
    return orientation, ""


def main() -> None:
    sentinels = read_sentinels()
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    combined: list[dict[str, object]] = []

    for protein, meta in sentinels.items():
        payload = fetch(meta["rsid"])
        (RAW_DIR / f"{meta['rsid']}_associations_v2.json").write_text(
            json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
        )
        associations = payload.get("_embedded", {}).get("associations", [])
        for item in associations:
            alleles = sorted(
                {
                    str(allele.get("effect_allele", ""))
                    for allele in (item.get("snp_allele") or [])
                    if allele.get("effect_allele")
                }
            )
            catalog_allele = alleles[0] if len(alleles) == 1 else ""
            orientation, aligned_effect = align_effect(
                catalog_allele,
                meta["effect_allele_exposure"],
                meta["other_allele_exposure"],
                item.get("beta"),
                item.get("or_per_copy_num"),
            )
            combined.append(
                {
                    "protein": protein,
                    "rsid": meta["rsid"],
                    "higher_protein_allele": meta["effect_allele_exposure"],
                    "other_allele": meta["other_allele_exposure"],
                    "pqtl_beta": meta["beta_exposure"],
                    "association_id": item.get("association_id"),
                    "accession_id": item.get("accession_id", ""),
                    "pubmed_id": item.get("pubmed_id", ""),
                    "first_author": item.get("first_author", ""),
                    "reported_trait": ";".join(item.get("reported_trait") or []),
                    "efo_trait": ";".join(
                        str(trait.get("efo_trait", "")) for trait in (item.get("efo_traits") or [])
                    ),
                    "catalog_effect_allele": ";".join(alleles),
                    "effect_orientation_to_higher_protein": orientation,
                    "effect_aligned_to_higher_protein": aligned_effect,
                    "p_value": item.get("p_value"),
                    "beta_reported": item.get("beta", ""),
                    "or_per_copy_reported": item.get("or_per_copy_num", ""),
                    "confidence_interval": item.get("range", ""),
                    "mapped_genes": ";".join(item.get("mapped_genes") or []),
                }
            )

    combined.sort(
        key=lambda row: (
            str(row["protein"]),
            float(row["p_value"]) if row["p_value"] not in (None, "") else math.inf,
        )
    )
    output = RESULTS_DIR / "recurrent_sentinels_gwas_catalog_associations.csv"
    with output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(combined[0]))
        writer.writeheader()
        writer.writerows(combined)

    lines = [
        "# GWAS Catalog lookup for recurrent non-FSHB sentinel variants",
        "",
        "Effects in the last column are aligned, when possible, to the allele associated with higher measured protein in UKB-PPP. This is a curated top-association lookup, not a uniform PheWAS.",
        "",
    ]
    for protein in PROTEINS:
        meta = sentinels[protein]
        rows = [row for row in combined if row["protein"] == protein]
        lines.extend(
            [
                f"## {protein}: {meta['rsid']}",
                "",
                f"- UKB-PPP higher-protein allele: {meta['effect_allele_exposure']} (beta={float(meta['beta_exposure']):.6g}).",
                f"- Curated associations returned: {len(rows)}.",
                "",
                "| Reported trait | Catalog allele | Aligned effect | P | PubMed | Study |",
                "|---|---:|---:|---:|---:|---|",
            ]
        )
        for row in rows[:10]:
            p_value = float(row["p_value"]) if row["p_value"] not in (None, "") else math.nan
            lines.append(
                f"| {row['reported_trait']} | {row['catalog_effect_allele']} | "
                f"{row['effect_aligned_to_higher_protein']} | {p_value:.2g} | "
                f"{row['pubmed_id']} | {row['accession_id']} |"
            )
        lines.append("")

    report = RESULTS_DIR / "recurrent_sentinels_gwas_catalog_summary.md"
    report.write_text("\n".join(lines), encoding="utf-8")
    counts = {protein: sum(row["protein"] == protein for row in combined) for protein in PROTEINS}
    print(f"counts={counts}; csv={output}; report={report}")


if __name__ == "__main__":
    main()
