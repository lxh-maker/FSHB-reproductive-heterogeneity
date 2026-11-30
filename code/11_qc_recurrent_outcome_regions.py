#!/usr/bin/env python3
"""QC the public outcome regions used for recurrent non-FSHB follow-up."""

from __future__ import annotations

import csv
import gzip
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
REGION_ROOT = ROOT / "data" / "derived" / "outcome_regions"
OUTPUT = ROOT / "data" / "results" / "recurrent_outcome_region_qc.csv"

SPECS = {
    "FGF5": {
        "chromosome": 4,
        "start": 79_766_639,
        "end": 80_836_680,
        "accessions": ["GCST90454232", "GCST90454233"],
    },
    "RSPO3": {
        "chromosome": 6,
        "start": 126_618_671,
        "end": 127_699_481,
        "accessions": [
            "GCST90454204",
            "GCST90454213",
            "GCST90454216",
            "GCST90454221",
        ],
    },
    "TFPI": {
        "chromosome": 2,
        "start": 186_964_230,
        "end": 188_065_760,
        "accessions": ["GCST90454205", "GCST90454213", "GCST90454215"],
    },
}


def qc_file(protein: str, accession: str, spec: dict[str, object]) -> dict[str, object]:
    path = REGION_ROOT / protein / f"{accession}_{protein}_500kb.tsv.gz"
    if not path.exists():
        raise FileNotFoundError(path)

    count = 0
    chromosomes: set[int] = set()
    positions: list[int] = []
    lead_p = float("inf")
    lead_rsid = ""
    lead_position = ""
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"chromosome", "base_pair_location", "p_value", "rsid"}
        if not reader.fieldnames or not required.issubset(reader.fieldnames):
            raise ValueError(f"Unexpected columns in {path}")
        for row in reader:
            count += 1
            chrom = int(row["chromosome"])
            pos = int(row["base_pair_location"])
            p_value = float(row["p_value"])
            chromosomes.add(chrom)
            positions.append(pos)
            if p_value < lead_p:
                lead_p = p_value
                lead_rsid = row.get("rsid", "")
                lead_position = pos

    observed_min = min(positions) if positions else None
    observed_max = max(positions) if positions else None
    expected_chrom = int(spec["chromosome"])
    expected_start = int(spec["start"])
    expected_end = int(spec["end"])
    passed = (
        count >= 50
        and chromosomes == {expected_chrom}
        and observed_min is not None
        and observed_max is not None
        and observed_min >= expected_start
        and observed_max <= expected_end
    )
    return {
        "protein": protein,
        "accession": accession,
        "file": str(path),
        "variant_count": count,
        "observed_chromosomes": ";".join(map(str, sorted(chromosomes))),
        "observed_min_position": observed_min,
        "observed_max_position": observed_max,
        "expected_start": expected_start,
        "expected_end": expected_end,
        "lead_rsid": lead_rsid,
        "lead_position": lead_position,
        "lead_p": lead_p,
        "qc_pass": passed,
    }


def main() -> None:
    rows: list[dict[str, object]] = []
    for protein, spec in SPECS.items():
        for accession in spec["accessions"]:
            rows.append(qc_file(protein, accession, spec))

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    passed = sum(row["qc_pass"] is True for row in rows)
    print(f"QC passed for {passed}/{len(rows)} files; wrote {OUTPUT}")
    if passed != len(rows):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
