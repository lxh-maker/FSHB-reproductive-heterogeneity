from __future__ import annotations

import csv
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "data" / "raw" / "UKB_PPP_cis_matrix_discover_eur.json"
PROTEINS = ROOT / "data" / "derived" / "ukb_ppp_protein_manifest.csv"
SENTINELS = ROOT / "data" / "derived" / "ukb_ppp_cis_sentinels.csv"


def first(annotation: dict, key: str, default: str = "") -> str:
    value = annotation.get(key, default)
    if isinstance(value, list):
        return str(value[0]) if value else default
    return str(value)


def main() -> None:
    with SOURCE.open("r", encoding="utf-8") as handle:
        payload = json.load(handle)

    proteins: list[dict] = []
    sentinels: list[dict] = []
    for response in payload["responses"]:
        anno = response["anno"]
        protein = {
            "protein_id": response["pheno"],
            "target_symbol": response["t"],
            "target_name": response["tf"],
            "olink_id": first(anno, "oli"),
            "uniprot": first(anno, "Uniprot"),
            "panel": first(anno, "panel"),
            # Some assays map to several paralogous loci. Preserve the
            # semicolon-delimited coordinates instead of inventing one span.
            "chromosome": first(anno, "chr"),
            "gene_start": first(anno, "st"),
            "gene_end": first(anno, "end"),
            "n_cis_sentinels": len(response.get("cis", [])),
            "n_trans_sentinels": len(response.get("trans", [])),
            "pqtl_sample_size": 34557,
            "genome_build": "GRCh38",
            "source": "UKB-PPP European discovery cis matrix",
        }
        proteins.append(protein)

        for hit in response.get("cis", []):
            chrom, position = hit["name"].split(":", maxsplit=1)
            neg_log10_p = float(hit["p"])
            sentinels.append(
                {
                    **protein,
                    "variant_chromosome": chrom,
                    "variant_position": int(position),
                    "rsid": hit["rsid"],
                    # Despite the legacy a1/a2 field names, the matrix keeps
                    # the source file's ALLELE0/ALLELE1 ordering. UKB-PPP
                    # reports BETA and A1FREQ with respect to ALLELE1, so a2
                    # is the effect allele and a1 is the other allele.
                    "effect_allele": hit["a2"],
                    "other_allele": hit["a1"],
                    "effect_allele_frequency": hit["a1f"],
                    "beta": hit["e"],
                    "standard_error": hit["se"],
                    "neg_log10_p": neg_log10_p,
                    "p_value": 10 ** (-neg_log10_p)
                    if neg_log10_p < 300
                    else 0.0,
                }
            )

    PROTEINS.parent.mkdir(parents=True, exist_ok=True)
    for path, rows in ((PROTEINS, proteins), (SENTINELS, sentinels)):
        with path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)

    print(f"Wrote {len(proteins)} proteins to {PROTEINS}")
    print(f"Wrote {len(sentinels)} cis sentinel associations to {SENTINELS}")


if __name__ == "__main__":
    main()
