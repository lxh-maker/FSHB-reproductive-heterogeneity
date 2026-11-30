from __future__ import annotations

import csv
import gzip
import math
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "finngen_r12"
DERIVED = ROOT / "data" / "derived" / "finngen_r12"
RESULTS = ROOT / "data" / "results"

ENDPOINTS = {
    "CD2_BENIGN_LEIOMYOMA_UTERI": "Uterine leiomyoma",
    "N14_ENDOMETRIOSIS": "Endometriosis",
    "N14_OVARYCYST": "Ovarian cyst",
    "N14_MENSIRREG": "Irregular menstruation",
}

SENTINEL_RSID = "rs11031006"
REGION_CHROM = "11"
REGION_START = 29_704_981
REGION_END = 30_704_981
GWAS_THRESHOLD = 5e-8


def main() -> None:
    DERIVED.mkdir(parents=True, exist_ok=True)
    summary: list[dict[str, object]] = []
    significant: list[dict[str, str]] = []

    requested = set(sys.argv[1:])
    unknown = requested - set(ENDPOINTS)
    if unknown:
        raise SystemExit(f"Unknown endpoint(s): {', '.join(sorted(unknown))}")

    for endpoint, trait in ENDPOINTS.items():
        if requested and endpoint not in requested:
            continue
        source = RAW / f"finngen_R12_{endpoint}.gz"
        if not source.is_file():
            continue

        region_path = DERIVED / f"finngen_R12_{endpoint}_FSHB_500kb.tsv.gz"
        sentinel_rows: list[dict[str, str]] = []
        total_rows = 0
        region_rows = 0
        sig_rows = 0

        with gzip.open(source, "rt", encoding="utf-8", newline="") as handle, gzip.open(
            region_path, "wt", encoding="utf-8", newline=""
        ) as out:
            reader = csv.DictReader(handle, delimiter="\t")
            if reader.fieldnames is None:
                raise RuntimeError(f"Missing header: {source}")
            writer = csv.DictWriter(out, fieldnames=reader.fieldnames, delimiter="\t")
            writer.writeheader()

            for row in reader:
                total_rows += 1
                chrom = row["#chrom"]
                pos = int(row["pos"])
                pval = float(row["pval"])
                rsids = row.get("rsids", "").replace(",", ";").split(";")

                if SENTINEL_RSID in rsids:
                    sentinel_rows.append(row.copy())
                if pval < GWAS_THRESHOLD:
                    hit = row.copy()
                    hit["endpoint"] = endpoint
                    hit["trait"] = trait
                    significant.append(hit)
                    sig_rows += 1
                if chrom == REGION_CHROM and REGION_START <= pos <= REGION_END:
                    writer.writerow(row)
                    region_rows += 1

        if len(sentinel_rows) != 1:
            raise RuntimeError(
                f"Expected one {SENTINEL_RSID} row for {endpoint}, found {len(sentinel_rows)}"
            )
        sentinel = sentinel_rows[0]
        beta = float(sentinel["beta"])
        se = float(sentinel["sebeta"])
        summary.append(
            {
                "endpoint": endpoint,
                "trait": trait,
                "sentinel_rsid": SENTINEL_RSID,
                "chromosome": sentinel["#chrom"],
                "position": sentinel["pos"],
                "effect_allele": sentinel["alt"],
                "other_allele": sentinel["ref"],
                "beta_log_odds_per_alt": beta,
                "se": se,
                "odds_ratio_per_alt": math.exp(beta),
                "ci_lower": math.exp(beta - 1.96 * se),
                "ci_upper": math.exp(beta + 1.96 * se),
                "p_value": sentinel["pval"],
                "effect_allele_frequency": sentinel["af_alt"],
                "total_variants": total_rows,
                "genomewide_significant_variants": sig_rows,
                "fshb_region_variants": region_rows,
                "source_file": source.name,
            }
        )
        print(
            f"{endpoint}: rows={total_rows}; sentinel beta={beta:.6g}; "
            f"p={float(sentinel['pval']):.3g}; significant={sig_rows}; region={region_rows}"
        )

    if not summary:
        raise RuntimeError("No complete FinnGen files were found")

    summary_path = RESULTS / "finngen_r12_fshb_sentinel_replication.csv"
    with summary_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(summary[0]))
        writer.writeheader()
        writer.writerows(summary)

    significant_path = DERIVED / "finngen_r12_genomewide_significant_variants.tsv.gz"
    if significant:
        fields = ["endpoint", "trait"] + [
            field for field in significant[0] if field not in {"endpoint", "trait"}
        ]
        with gzip.open(significant_path, "wt", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
            writer.writeheader()
            writer.writerows(significant)

    print(f"summary={summary_path}")
    print(f"significant={significant_path}")


if __name__ == "__main__":
    main()
