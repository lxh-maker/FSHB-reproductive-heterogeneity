#!/usr/bin/env python3
"""Extract only the target chromosome from a UKB-PPP per-protein tar archive."""

from __future__ import annotations

import argparse
import gzip
import shutil
import tarfile
from pathlib import Path


TARGETS = {
    "FGF5": {"chromosome": "4", "archive": "FGF5_P12034_OID20490_v1_Inflammation.tar"},
    "RSPO3": {"chromosome": "6", "archive": "RSPO3_Q9BXY4_OID21415_v1_Oncology.tar"},
    "TFPI": {"chromosome": "2", "archive": "TFPI_P10646_OID20388_v1_Cardiometabolic.tar"},
}


def extract_one(project_root: Path, protein: str) -> Path:
    spec = TARGETS[protein]
    raw_dir = project_root / "data" / "raw" / "ukb_ppp"
    archive = raw_dir / str(spec["archive"])
    if not archive.exists():
        raise FileNotFoundError(f"Missing required archive: {archive}")

    chromosome = str(spec["chromosome"])
    with tarfile.open(archive, "r") as tar:
        candidates = [
            member
            for member in tar.getmembers()
            if member.isfile()
            and Path(member.name).name.startswith(f"discovery_chr{chromosome}_")
            and member.name.endswith(".gz")
        ]
        if len(candidates) != 1:
            raise RuntimeError(
                f"Expected one chr{chromosome} member in {archive.name}; found {len(candidates)}"
            )
        member = candidates[0]
        source = tar.extractfile(member)
        if source is None:
            raise RuntimeError(f"Could not read {member.name}")

        output_dir = raw_dir / archive.stem
        output_dir.mkdir(parents=True, exist_ok=True)
        safe_member_name = Path(member.name).name.replace(":", "_")
        output = output_dir / safe_member_name
        with output.open("wb") as target:
            shutil.copyfileobj(source, target, length=1024 * 1024)

    with gzip.open(output, "rt", encoding="utf-8") as handle:
        header = handle.readline().strip().split()
    required = {"CHROM", "GENPOS", "ID", "ALLELE0", "ALLELE1", "A1FREQ", "N", "BETA", "SE", "LOG10P"}
    if not required.issubset(header):
        output.unlink(missing_ok=True)
        raise ValueError(f"Extracted file has unexpected columns: {output}")
    print(output)
    return output


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("project_root", type=Path)
    parser.add_argument("protein", choices=sorted(TARGETS))
    args = parser.parse_args()
    extract_one(args.project_root.resolve(), args.protein)


if __name__ == "__main__":
    main()
