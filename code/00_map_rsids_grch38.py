from __future__ import annotations

import argparse
import csv
import json
import time
import urllib.request
from pathlib import Path


ENSEMBL_URL = "https://rest.ensembl.org/variation/human"


def request_batch(rsids: list[str], retries: int = 4) -> dict:
    body = json.dumps({"ids": rsids}).encode("utf-8")
    for attempt in range(1, retries + 1):
        request = urllib.request.Request(
            ENSEMBL_URL,
            data=body,
            method="POST",
            headers={
                "Content-Type": "application/json",
                "Accept": "application/json",
                "User-Agent": "female-reproductive-pqtl-research/1.0",
            },
        )
        try:
            with urllib.request.urlopen(request, timeout=90) as response:
                return json.load(response)
        except Exception:
            if attempt == retries:
                raise
            time.sleep(min(2**attempt, 10))
    raise AssertionError("unreachable")


def choose_grch38(record: dict) -> dict[str, str | int]:
    mappings = [
        mapping
        for mapping in record.get("mappings", [])
        if mapping.get("assembly_name") == "GRCh38"
        and str(mapping.get("seq_region_name")) in {*(str(i) for i in range(1, 23)), "X"}
    ]
    if not mappings:
        return {
            "grch38_chromosome": "",
            "grch38_position": "",
            "grch38_allele_string": "",
        }
    mapping = mappings[0]
    return {
        "grch38_chromosome": str(mapping["seq_region_name"]),
        "grch38_position": int(mapping["start"]),
        "grch38_allele_string": mapping.get("allele_string", ""),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Map pQTL rsIDs to GRCh38 with Ensembl REST.")
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--batch-size", type=int, default=100)
    parser.add_argument("--limit", type=int, default=0)
    args = parser.parse_args()

    with args.input.open("r", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    rsids = list(dict.fromkeys(row["rsid"] for row in rows if row["rsid"].startswith("rs")))
    if args.limit:
        rsids = rsids[: args.limit]

    mapping: dict[str, dict[str, str | int]] = {}
    for start in range(0, len(rsids), args.batch_size):
        batch = rsids[start : start + args.batch_size]
        print(
            f"Mapping rsIDs {start + 1}-{start + len(batch)} of {len(rsids)}",
            flush=True,
        )
        response = request_batch(batch)
        for rsid in batch:
            mapping[rsid] = choose_grch38(response.get(rsid, {}))
        time.sleep(0.2)

    output_rows = []
    for row in rows:
        if row["rsid"] not in mapping:
            continue
        output_rows.append({**row, **mapping[row["rsid"]]})

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(output_rows[0]))
        writer.writeheader()
        writer.writerows(output_rows)

    mapped = sum(bool(row["grch38_position"]) for row in output_rows)
    print(f"rows={len(output_rows)}; mapped_GRCh38={mapped}; output={args.output}")


if __name__ == "__main__":
    main()
