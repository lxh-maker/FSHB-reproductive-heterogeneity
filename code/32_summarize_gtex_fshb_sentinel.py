#!/usr/bin/env python3
"""Summarise GTEx v8 rs11031006 eQTL evidence in relevant tissues."""

import csv
import gzip
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "analysis_cache" / "results"
OUT.mkdir(parents=True, exist_ok=True)

TISSUES = {
    "Pituitary": ROOT / "analysis_cache" / "Pituitary_FSHB_350bp.tsv.gz",
    "Ovary": ROOT / "analysis_cache" / "Ovary_FSHB_350bp.tsv.gz",
    "Uterus": ROOT / "analysis_cache" / "Uterus_FSHB_350bp.tsv.gz",
    "Vagina": ROOT / "analysis_cache" / "Vagina_FSHB_350bp.tsv.gz",
}
GENES = {
    "ENSG00000131808": "FSHB",
    "ENSG00000152219": "ARL14EP",
}

records = []
for tissue, path in TISSUES.items():
    with gzip.open(path, "rt", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    at_sentinel = [r for r in rows if r["V18"] == "rs11031006"]
    by_gene = {r["V4"]: r for r in at_sentinel}
    for gene_id, gene_symbol in GENES.items():
        row = by_gene.get(gene_id)
        records.append(
            {
                "tissue": tissue,
                "gene_symbol": gene_symbol,
                "gene_id": gene_id,
                "variant": "rs11031006",
                "effect_allele": "A",
                "other_allele": "G",
                "beta": float(row["V9"]) if row else "",
                "se": float(row["V10"]) if row else "",
                "p_value": float(row["V3"]) if row else "",
                "sample_size": int(row["V11"]) if row else "",
                "tested": bool(row),
                "note": "" if row else "gene not tested/detectably expressed in this GTEx tissue dataset",
            }
        )

csv_path = OUT / "fshb_sentinel_gtex_v8_eqtl.csv"
with csv_path.open("w", newline="", encoding="utf-8-sig") as handle:
    writer = csv.DictWriter(handle, fieldnames=records[0].keys())
    writer.writeheader()
    writer.writerows(records)

md_path = OUT / "fshb_sentinel_gtex_v8_eqtl.md"
with md_path.open("w", encoding="utf-8") as handle:
    handle.write("# GTEx v8 eQTL evidence at the FSHB pQTL sentinel\n\n")
    handle.write("Variant rs11031006 (effect allele A) was queried in GTEx v8 nominal cis-eQTL data via the eQTL Catalogue.\n\n")
    handle.write("| Tissue | Gene | Beta (SE) | P | N | Interpretation |\n")
    handle.write("|---|---|---:|---:|---:|---|\n")
    for r in records:
        if r["tested"]:
            value = f"{r['beta']:.3f} ({r['se']:.3f})"
            p = f"{r['p_value']:.3g}"
            note = "nominal association" if r["p_value"] < 0.05 else "no nominal association"
        else:
            value, p, note = "not tested", "—", r["note"]
        handle.write(f"| {r['tissue']} | {r['gene_symbol']} | {value} | {p} | {r['sample_size'] or '—'} | {note} |\n")
    handle.write(
        "\nThe sentinel is not an eQTL for FSHB in pituitary (P=0.884), and FSHB was not tested/detectably expressed "
        "in the three reproductive tissues. In contrast, allele A is associated with higher ARL14EP expression "
        "in all four tissues (nominal P=0.00123–0.0469). This creates a plausible regulatory-pleiotropy alternative "
        "to a purely FSHB-mediated interpretation. Nominal sentinel results alone do not establish eQTL colocalization.\n"
    )

print(csv_path)
print(md_path)
