from __future__ import annotations

import argparse
import csv
import gzip
from pathlib import Path


ALLELE_FIELDS = ("effect_allele", "other_allele")


def read_csv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        return list(reader.fieldnames or []), list(reader)


def write_csv(path: Path, fields: list[str], rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def repair_grch38(base_path: Path, grch38_path: Path) -> int:
    _, base_rows = read_csv(base_path)
    fields, grch38_rows = read_csv(grch38_path)
    corrected = {
        (row["protein_id"], row["rsid"], row["olink_id"]): row
        for row in base_rows
    }
    changed = 0
    for row in grch38_rows:
        key = (row["protein_id"], row["rsid"], row["olink_id"])
        source = corrected.get(key)
        if source is None:
            raise KeyError(f"Corrected sentinel missing for {key}")
        before = tuple(row[field] for field in ALLELE_FIELDS)
        for field in (
            "effect_allele",
            "other_allele",
            "effect_allele_frequency",
            "beta",
            "standard_error",
            "neg_log10_p",
            "p_value",
        ):
            row[field] = source[field]
        changed += before != tuple(row[field] for field in ALLELE_FIELDS)
    write_csv(grch38_path, fields, grch38_rows)
    return changed


def repair_precise(input_path: Path, output_path: Path) -> int:
    fields, rows = read_csv(input_path)
    changed = 0
    for row in rows:
        if row.get("lookup_status") != "matched":
            continue
        row["effect_allele"], row["other_allele"] = (
            row["other_allele"],
            row["effect_allele"],
        )
        changed += 1
    write_csv(output_path, fields, rows)
    return changed


def compare_screens(old_path: Path, new_path: Path, output_path: Path) -> None:
    def load(path: Path) -> dict[tuple[str, str, str], dict[str, str]]:
        with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
            rows = csv.DictReader(handle, delimiter="\t")
            return {
                (row["outcome_accession"], row["protein_id"], row["rsid"]): row
                for row in rows
            }

    old = load(old_path)
    new = load(new_path)
    if old.keys() != new.keys():
        raise ValueError(
            f"Screen keys changed: old={len(old)}, new={len(new)}, "
            f"old_only={len(old.keys() - new.keys())}, new_only={len(new.keys() - old.keys())}"
        )
    fields = [
        "outcome_accession",
        "protein_id",
        "rsid",
        "old_effect_allele",
        "new_effect_allele",
        "old_mr_beta",
        "new_mr_beta",
        "beta_sum",
        "old_mr_or",
        "new_mr_or",
        "or_product",
        "old_mr_p",
        "new_mr_p",
        "p_difference",
        "old_direction",
        "new_direction",
    ]
    audit: list[dict[str, str | float]] = []
    for key in sorted(old):
        before, after = old[key], new[key]
        old_beta, new_beta = float(before["mr_beta"]), float(after["mr_beta"])
        old_or, new_or = float(before["mr_or"]), float(after["mr_or"])
        old_p, new_p = float(before["mr_p"]), float(after["mr_p"])
        audit.append(
            {
                "outcome_accession": key[0],
                "protein_id": key[1],
                "rsid": key[2],
                "old_effect_allele": before["effect_allele_exposure"],
                "new_effect_allele": after["effect_allele_exposure"],
                "old_mr_beta": old_beta,
                "new_mr_beta": new_beta,
                "beta_sum": old_beta + new_beta,
                "old_mr_or": old_or,
                "new_mr_or": new_or,
                "or_product": old_or * new_or,
                "old_mr_p": old_p,
                "new_mr_p": new_p,
                "p_difference": new_p - old_p,
                "old_direction": before["direction"],
                "new_direction": after["direction"],
            }
        )
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(audit)


def main() -> None:
    parser = argparse.ArgumentParser(description="Repair UKB-PPP ALLELE0/ALLELE1 semantics.")
    subparsers = parser.add_subparsers(dest="command", required=True)

    inputs = subparsers.add_parser("inputs")
    inputs.add_argument("--base-sentinels", required=True, type=Path)
    inputs.add_argument("--grch38-sentinels", required=True, type=Path)
    inputs.add_argument("--precise-input", required=True, type=Path)
    inputs.add_argument("--precise-output", required=True, type=Path)

    audit = subparsers.add_parser("audit")
    audit.add_argument("--old-screen", required=True, type=Path)
    audit.add_argument("--new-screen", required=True, type=Path)
    audit.add_argument("--output", required=True, type=Path)

    args = parser.parse_args()
    if args.command == "inputs":
        sentinel_changes = repair_grch38(args.base_sentinels, args.grch38_sentinels)
        precise_changes = repair_precise(args.precise_input, args.precise_output)
        print(
            f"corrected_grch38_sentinels={sentinel_changes}; "
            f"corrected_precise_rows={precise_changes}"
        )
    else:
        compare_screens(args.old_screen, args.new_screen, args.output)
        print(f"audit={args.output}")


if __name__ == "__main__":
    main()
