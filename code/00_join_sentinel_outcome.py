from __future__ import annotations

import argparse
import csv
import gzip
from collections import defaultdict
from pathlib import Path


EXPOSURE_FIELDS = {
    "effect_allele",
    "other_allele",
    "effect_allele_frequency",
    "beta",
    "standard_error",
    "p_value",
}


def read_manifest(path: Path, accession: str) -> dict[str, str]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        matches = [row for row in csv.DictReader(handle) if row["accession"] == accession]
    if len(matches) != 1:
        raise ValueError(f"Expected one manifest row for {accession}, found {len(matches)}")
    return matches[0]


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Join sparse outcome rows to UKB-PPP cis sentinel exposures."
    )
    parser.add_argument("--accession", required=True)
    parser.add_argument("--exposure", required=True, type=Path)
    parser.add_argument("--outcome", required=True, type=Path)
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    metadata = read_manifest(args.manifest, args.accession)
    exposure_by_key: dict[tuple[str, int, str], list[dict[str, str]]] = defaultdict(list)
    with args.exposure.open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            chromosome = row.get("grch38_chromosome", "")
            position = row.get("grch38_position", "")
            if chromosome and position:
                exposure_by_key[(chromosome, int(position), row["rsid"])].append(row)

    joined: list[dict[str, str | int]] = []
    with gzip.open(args.outcome, "rt", encoding="utf-8", newline="") as handle:
        for outcome in csv.DictReader(handle, delimiter="\t"):
            key = (
                outcome["chromosome"],
                int(outcome["base_pair_location"]),
                outcome["rsid"],
            )
            for exposure in exposure_by_key.get(key, []):
                row: dict[str, str | int] = {}
                for field, value in exposure.items():
                    row[f"{field}_exposure" if field in EXPOSURE_FIELDS else field] = value
                for field, value in outcome.items():
                    if field in EXPOSURE_FIELDS:
                        row[f"{field}_outcome"] = value
                    elif field not in {"chromosome", "base_pair_location", "rsid"}:
                        row[f"{field}_outcome"] = value
                row.update(
                    {
                        "outcome_accession": args.accession,
                        "outcome_trait": metadata["trait"],
                        "outcome_group": metadata["group"],
                        "outcome_cases": int(metadata["cases"]),
                        "outcome_controls": int(metadata["controls"]),
                        "outcome_n": int(metadata["cases"]) + int(metadata["controls"]),
                    }
                )
                joined.append(row)

    if not joined:
        raise RuntimeError(f"No exposure-outcome rows joined for {args.accession}")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(args.output, "wt", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(joined[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(joined)
    print(f"accession={args.accession}; joined_rows={len(joined)}; output={args.output}")


if __name__ == "__main__":
    main()
