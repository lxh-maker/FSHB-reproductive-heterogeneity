from __future__ import annotations

import csv
import json
import urllib.parse
import urllib.request
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = ROOT / "data" / "raw" / "gwas_catalog"
RESULTS_DIR = ROOT / "data" / "results"
RSID = "rs11031006"
API = "https://www.ebi.ac.uk/gwas/rest/api/v2/associations"


def main() -> None:
    query = urllib.parse.urlencode({"rs_id": RSID, "size": 100})
    request = urllib.request.Request(
        f"{API}?{query}",
        headers={"Accept": "application/json", "User-Agent": "female-reproductive-pqtl-research/1.0"},
    )
    with urllib.request.urlopen(request, timeout=90) as response:
        payload = json.load(response)

    RAW_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    raw_path = RAW_DIR / f"{RSID}_associations_v2.json"
    raw_path.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")

    associations = payload.get("_embedded", {}).get("associations", [])
    rows: list[dict[str, str | int | float | None]] = []
    for item in associations:
        alleles = item.get("snp_allele") or []
        effect_alleles = sorted(
            {str(allele.get("effect_allele", "")) for allele in alleles if allele.get("effect_allele")}
        )
        traits = item.get("efo_traits") or []
        rows.append(
            {
                "association_id": item.get("association_id"),
                "accession_id": item.get("accession_id", ""),
                "pubmed_id": item.get("pubmed_id", ""),
                "first_author": item.get("first_author", ""),
                "reported_trait": ";".join(item.get("reported_trait") or []),
                "efo_trait": ";".join(str(trait.get("efo_trait", "")) for trait in traits),
                "effect_allele": ";".join(effect_alleles),
                "risk_frequency": item.get("risk_frequency", ""),
                "p_value": item.get("p_value"),
                "beta": item.get("beta", ""),
                "or_per_copy": item.get("or_per_copy_num"),
                "confidence_interval": item.get("range", ""),
                "location": ";".join(item.get("locations") or []),
                "mapped_genes": ";".join(item.get("mapped_genes") or []),
            }
        )
    rows.sort(key=lambda row: (float(row["p_value"]) if row["p_value"] is not None else 1.0))

    output_path = RESULTS_DIR / f"FSHB_{RSID}_gwas_catalog_associations.csv"
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    trait_count = len({str(row["efo_trait"]) for row in rows})
    key_terms = (
        "FSHB protein",
        "Follicle stimulating hormone",
        "Luteinizing hormone",
        "Polycystic ovary",
        "Uterine",
        "Heavy menstrual",
        "Length of menstrual cycle",
        "Menopause",
        "twin",
        "Ovarian cyst",
    )
    key_rows = [
        row
        for row in rows
        if any(term.lower() in str(row["reported_trait"]).lower() for term in key_terms)
    ]
    lines = [
        "# GWAS Catalog locus lookup for rs11031006",
        "",
        f"- API: GWAS Catalog REST API v2.",
        f"- Curated top associations returned: {len(rows)}.",
        f"- Distinct EFO trait labels: {trait_count}.",
        "- UKB-PPP reference orientation: A is the effect allele for the plasma pQTL and lowers measured FSHB; G therefore corresponds to higher measured FSHB.",
        "",
        "| Reported trait | Effect allele | Effect | P | PubMed | Study |",
        "|---|---|---|---:|---:|---|",
    ]
    for row in key_rows:
        effect = str(row["beta"])
        if row["or_per_copy"] not in (None, ""):
            effect = f"OR={float(row['or_per_copy']):.3g}"
        lines.append(
            f"| {row['reported_trait']} | {row['effect_allele']} | {effect} | "
            f"{float(row['p_value']):.2g} | {row['pubmed_id']} | {row['accession_id']} |"
        )
    lines.extend(
        [
            "",
            "## Directional interpretation",
            "",
            "- The A allele is associated with lower measured FSHB protein and lower FSH, but higher LH in independent curated studies, supporting a biologically coherent gonadotropin axis while also showing that circulating protein and transcriptional effects should not be treated as interchangeable.",
            "- A is a PCOS risk allele in multiple published studies; because A lowers measured FSHB, this is directionally concordant with the present estimate that higher genetically predicted FSHB is protective for PCOS.",
            "- G is a heavy-menstrual-bleeding risk allele; because G corresponds to higher measured FSHB, this is directionally concordant with the present risk estimate for excessive/frequent/irregular menstruation.",
            "- Uterine-fibroid records contain duplicate beta/OR representations with non-uniform direction metadata. They are retained in the raw table but should not be used as an allele-direction replication claim without checking the source publication.",
            "",
            "This is a curated top-association lookup, not a complete PheWAS using uniform phenotype definitions and multiple-testing correction.",
            "",
        ]
    )
    report_path = RESULTS_DIR / f"FSHB_{RSID}_gwas_catalog_summary.md"
    report_path.write_text("\n".join(lines), encoding="utf-8")
    print(f"associations={len(rows)}; csv={output_path}; raw={raw_path}; report={report_path}")


if __name__ == "__main__":
    main()
