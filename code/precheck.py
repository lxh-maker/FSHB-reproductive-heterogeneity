from __future__ import annotations

from pathlib import Path
import csv
import sys
import yaml


ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "data" / "disease_manifest.csv"
CONFIG = ROOT / "scripts" / "config.yaml"
PROTEINS = ROOT / "data" / "derived" / "ukb_ppp_protein_manifest.csv"
SENTINELS = ROOT / "data" / "derived" / "ukb_ppp_cis_sentinels.csv"


def fail(message: str) -> None:
    print(f"ERROR: {message}")
    raise SystemExit(1)


def main() -> None:
    if not MANIFEST.exists():
        fail(f"Missing manifest: {MANIFEST}")
    if not CONFIG.exists():
        fail(f"Missing config: {CONFIG}")

    with CONFIG.open("r", encoding="utf-8") as handle:
        config = yaml.safe_load(handle)

    with MANIFEST.open("r", encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle))

    if len(rows) != 42:
        fail(f"Expected 42 outcomes, found {len(rows)}")

    accessions = [row["accession"] for row in rows]
    if len(set(accessions)) != len(accessions):
        fail("Duplicate GWAS accessions detected")

    expected = {f"GCST90454{i:03d}" for i in range(202, 244)}
    missing = sorted(expected.difference(accessions))
    extra = sorted(set(accessions).difference(expected))
    if missing or extra:
        fail(f"Accession range mismatch; missing={missing}, extra={extra}")

    primary = [row for row in rows if row["in_primary"].lower() == "true"]
    expansion = [row for row in rows if row["in_primary"].lower() != "true"]
    modules = sorted({row["group"] for row in primary})

    low_case_primary = [
        row["accession"] for row in primary if int(row["cases"]) < 2000
    ]
    if low_case_primary:
        fail(f"Primary outcomes below 2,000 cases: {low_case_primary}")

    assert config["discovery"]["coloc_require_both_windows"] is True
    assert config["prioritization"]["min_distinct_modules"] >= 2

    protein_count = None
    sentinel_count = None
    if PROTEINS.exists():
        with PROTEINS.open("r", encoding="utf-8", newline="") as handle:
            protein_count = sum(1 for _ in csv.DictReader(handle))
        if protein_count != 1954:
            fail(f"Expected 1,954 UKB cis-matrix proteins, found {protein_count}")
    if SENTINELS.exists():
        with SENTINELS.open("r", encoding="utf-8", newline="") as handle:
            sentinel_count = sum(1 for _ in csv.DictReader(handle))
        if sentinel_count != 1955:
            fail(f"Expected 1,955 UKB cis sentinels, found {sentinel_count}")

    print("Precheck passed")
    print(f"Total outcomes: {len(rows)}")
    print(f"Primary outcomes: {len(primary)}")
    print(f"Expansion outcomes: {len(expansion)}")
    print(f"Primary disease modules: {len(modules)}")
    print("Modules: " + ", ".join(modules))
    if protein_count is not None:
        print(f"UKB-PPP proteins/assays with cis signals: {protein_count}")
    if sentinel_count is not None:
        print(f"UKB-PPP cis sentinel associations: {sentinel_count}")
    print("No statistical results have been generated at this stage.")


if __name__ == "__main__":
    main()

