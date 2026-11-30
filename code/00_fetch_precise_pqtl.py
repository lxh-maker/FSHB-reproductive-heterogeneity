from __future__ import annotations

import argparse
import csv
import gzip
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path


ENDPOINT = "https://metabolomips.org/ukbbpgwas/processing/retr.php"


def fetch_target(target_name: str, retries: int = 4) -> list[dict]:
    query = urllib.parse.urlencode(
        {
            "m": "target",
            "t": target_name,
            "pop": "discover_eur",
            "trait": "",
            "pma": "0.05",
        }
    )
    url = f"{ENDPOINT}?{query}"
    for attempt in range(1, retries + 1):
        try:
            request = urllib.request.Request(
                url,
                headers={"User-Agent": "female-reproductive-pqtl-research/1.0"},
            )
            with urllib.request.urlopen(request, timeout=90) as response:
                payload = json.load(response)
            header = payload["header"]
            return [dict(zip(header, row)) for row in payload["results"]]
        except Exception:
            if attempt == retries:
                raise
            time.sleep(min(2**attempt, 10))
    raise AssertionError("unreachable")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Fetch precise UKB-PPP pQTL estimates for shortlisted sentinel hits."
    )
    parser.add_argument("--screen", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--fdr", type=float, default=0.05)
    parser.add_argument(
        "--selection",
        choices=["global", "within", "either"],
        default="either",
        help=(
            "Select candidates by global FDR, disease-specific FDR, or either. "
            "The default supports unbiased per-disease ranking."
        ),
    )
    args = parser.parse_args()

    with gzip.open(args.screen, "rt", encoding="utf-8", newline="") as handle:
        screen_rows = list(csv.DictReader(handle, delimiter="\t"))

    def selected(row: dict[str, str]) -> bool:
        global_hit = float(row["mr_fdr_global"]) < args.fdr
        within_hit = float(row["mr_fdr_within_outcome"]) < args.fdr
        if args.selection == "global":
            return global_hit
        if args.selection == "within":
            return within_hit
        return global_hit or within_hit

    candidates = [row for row in screen_rows if selected(row)]

    # A protein sentinel can be significant for more than one outcome.  The
    # exposure estimate is identical across outcomes, so query each sentinel
    # once and reuse it during refinement.
    unique_candidates: list[dict] = []
    seen: set[tuple[str, str]] = set()
    for candidate in candidates:
        key = (candidate["protein_id"], candidate["rsid"])
        if key in seen:
            continue
        seen.add(key)
        unique_candidates.append(candidate)

    precise_rows: list[dict] = []
    for index, candidate in enumerate(unique_candidates, start=1):
        print(
            f"Fetching {index}/{len(unique_candidates)}: {candidate['target_symbol']} "
            f"({candidate['rsid']})",
            flush=True,
        )
        associations = fetch_target(candidate["target_name"])
        matches = [
            row
            for row in associations
            if row["rsid"] == candidate["rsid"] and row["olink"] == candidate["olink_id"]
        ]
        if not matches:
            precise_rows.append(
                {
                    "protein_id": candidate["protein_id"],
                    "target_symbol": candidate["target_symbol"],
                    "target_name": candidate["target_name"],
                    "olink_id": candidate["olink_id"],
                    "rsid": candidate["rsid"],
                    "lookup_status": "not_found",
                }
            )
            continue
        for match in matches:
            precise_rows.append(
                {
                    "protein_id": candidate["protein_id"],
                    "target_symbol": candidate["target_symbol"],
                    "target_name": candidate["target_name"],
                    "olink_id": candidate["olink_id"],
                    "rsid": candidate["rsid"],
                    "lookup_status": "matched",
                    "chromosome": match["chr"],
                    "position": match["pos"],
                    # The portal display labels ALLELE0/ALLELE1 as EA/OA,
                    # respectively, while UKB-PPP's BETA and A1FREQ are for
                    # ALLELE1.  Therefore OA is the true effect allele for
                    # the reported beta and frequency (verified against the
                    # original per-chromosome summary-statistics archive).
                    "effect_allele": match["OA"],
                    "other_allele": match["EA"],
                    "effect_allele_frequency": match["EAF"],
                    "beta": match["beta"],
                    "standard_error": match["SE"],
                    "p_value": match["p"],
                    "locus_annotation": match["locus_annotation"],
                    "gene_ensembl": match["gene_ensembl"],
                }
            )
        time.sleep(0.3)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = list(dict.fromkeys(key for row in precise_rows for key in row))
    with args.output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(precise_rows)
    matched = sum(row["lookup_status"] == "matched" for row in precise_rows)
    print(
        f"selection={args.selection}; candidate_rows={len(candidates)}; "
        f"unique_sentinels={len(unique_candidates)}; "
        f"precise_matches={matched}; output={args.output}"
    )


if __name__ == "__main__":
    main()
