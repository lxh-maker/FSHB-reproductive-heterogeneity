#!/usr/bin/env python3
"""Extract FSHB discovery/replication pQTL evidence from UKB-PPP ST9."""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

import openpyxl


def normal_p(z: float) -> float:
    return math.erfc(abs(z) / math.sqrt(2.0))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("workbook", type=Path)
    parser.add_argument("out_dir", type=Path)
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    wb = openpyxl.load_workbook(args.workbook, read_only=True, data_only=True)
    ws = wb["ST9"]
    rows = ws.iter_rows(values_only=True)
    for _ in range(4):
        next(rows)
    header = next(rows)
    records = [dict(zip(header, row)) for row in rows if row[8] == "FSHB"]
    if not records:
        raise RuntimeError("No FSHB records found in ST9")

    csv_path = args.out_dir / "fshb_ukb_ppp_independent_replication.csv"
    fields = [
        "variant", "rsid", "cis_trans", "effect_allele", "other_allele",
        "discovery_eaf", "discovery_beta", "discovery_se", "discovery_log10p",
        "replication_eaf", "replication_beta", "replication_se", "replication_log10p",
        "direction_concordant",
    ]
    output = []
    for row in records:
        variant = row["Variant ID (CHROM:GENPOS (hg37):A0:A1:imp:v1)"]
        parts = variant.split(":")
        b1 = float(row["BETA (discovery, wrt. A1)"])
        b2 = float(row["BETA (replication)"])
        output.append({
            "variant": variant,
            "rsid": row["rsID"],
            "cis_trans": row["cis/trans"],
            "effect_allele": parts[3],
            "other_allele": parts[2],
            "discovery_eaf": row["A1FREQ (discovery)"],
            "discovery_beta": b1,
            "discovery_se": row["SE (discovery)"],
            "discovery_log10p": row["log10(p) (discovery)"],
            "replication_eaf": row["A1FREQ (replication)"],
            "replication_beta": b2,
            "replication_se": row["SE (replication)"],
            "replication_log10p": row["log10(p) (replication)"],
            "direction_concordant": (b1 > 0) == (b2 > 0),
        })
    with csv_path.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(output)

    sentinel = next(row for row in output if row["rsid"] == "rs11031006")
    b1, s1 = float(sentinel["discovery_beta"]), float(sentinel["discovery_se"])
    b2, s2 = float(sentinel["replication_beta"]), float(sentinel["replication_se"])
    w1, w2 = 1 / s1**2, 1 / s2**2
    meta_beta = (w1 * b1 + w2 * b2) / (w1 + w2)
    meta_se = math.sqrt(1 / (w1 + w2))
    q = w1 * (b1 - meta_beta) ** 2 + w2 * (b2 - meta_beta) ** 2
    q_p = math.erfc(math.sqrt(q / 2.0))  # chi-square with one degree of freedom
    i2 = max(0.0, (q - 1) / q) * 100 if q > 0 else 0.0

    md_path = args.out_dir / "fshb_ukb_ppp_independent_replication.md"
    with md_path.open("w", encoding="utf-8") as handle:
        handle.write("# Independent UKB-PPP replication of the FSHB pQTL\n\n")
        handle.write(
            "UKB-PPP ST9 reports discovery results in 34,557 randomly selected European-ancestry "
            "participants and replication results in a non-overlapping set of 17,806 participants.\n\n"
        )
        handle.write("| Variant | Type | Discovery beta (SE) | Discovery P | Replication beta (SE) | Replication P | Concordant |\n")
        handle.write("|---|---|---:|---:|---:|---:|---|\n")
        for row in output:
            handle.write(
                f"| {row['rsid']} | {row['cis_trans']} | "
                f"{row['discovery_beta']:.6g} ({row['discovery_se']:.6g}) | "
                f"10^-{row['discovery_log10p']:.3f} | "
                f"{row['replication_beta']:.6g} ({row['replication_se']:.6g}) | "
                f"10^-{row['replication_log10p']:.3f} | "
                f"{'yes' if row['direction_concordant'] else 'no'} |\n"
            )
        handle.write("\n## Sentinel meta-analysis\n\n")
        handle.write(
            f"For rs11031006-A, discovery beta={b1:.6f} (SE={s1:.6f}) and independent-replication "
            f"beta={b2:.6f} (SE={s2:.6f}; P=10^-{sentinel['replication_log10p']:.3f}). "
            f"The inverse-variance fixed-effect estimate is beta={meta_beta:.6f} "
            f"(SE={meta_se:.6f}; P={normal_p(meta_beta/meta_se):.3g}). "
            f"Between-sample heterogeneity is Q={q:.3f}, P={q_p:.3g}, I2={i2:.1f}%.\n\n"
        )
        handle.write(
            "This is a strong independent-sample, same-platform replication. It is not a fully "
            "external-cohort or cross-platform replication because both subsets belong to UKB-PPP.\n"
        )

    print(csv_path)
    print(md_path)


if __name__ == "__main__":
    main()
