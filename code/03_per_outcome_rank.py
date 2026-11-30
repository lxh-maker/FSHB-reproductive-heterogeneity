from __future__ import annotations

import argparse
import csv
import gzip
import math
from collections import defaultdict
from pathlib import Path


OUTPUT_FIELDS = [
    "outcome_accession",
    "outcome_trait",
    "rank_within_outcome",
    "target_symbol",
    "target_name",
    "protein_id",
    "olink_id",
    "rsid",
    "mr_or",
    "mr_or_lower",
    "mr_or_upper",
    "mr_beta",
    "mr_se",
    "mr_p",
    "mr_fdr_within_outcome",
    "mr_fdr_global",
    "direction",
    "f_statistic",
    "pqtl_precision",
]


def numeric(row: dict[str, str], key: str, default: float = math.inf) -> float:
    try:
        value = float(row.get(key, ""))
    except (TypeError, ValueError):
        return default
    return value if math.isfinite(value) else default


def safe_name(value: str) -> str:
    return "".join(character if character.isalnum() else "_" for character in value)


def write_rows(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=OUTPUT_FIELDS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Rank every tested protein separately within each outcome."
    )
    parser.add_argument("--screen", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--summary-csv", required=True, type=Path)
    parser.add_argument("--summary-md", required=True, type=Path)
    parser.add_argument("--top-n", type=int, default=30)
    args = parser.parse_args()

    with gzip.open(args.screen, "rt", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        grouped[row["outcome_accession"]].append(row)

    summary_rows: list[dict[str, str | int | float]] = []
    combined_top_rows: list[dict[str, str]] = []
    combined_within_rows: list[dict[str, str]] = []
    args.output_dir.mkdir(parents=True, exist_ok=True)

    for accession in sorted(grouped):
        outcome_rows = sorted(
            grouped[accession],
            key=lambda row: (
                numeric(row, "mr_fdr_within_outcome"),
                numeric(row, "mr_p"),
            ),
        )
        for rank, row in enumerate(outcome_rows, start=1):
            row["rank_within_outcome"] = str(rank)
        trait = outcome_rows[0]["outcome_trait"]
        top_rows = outcome_rows[: args.top_n]
        within_hits = [
            row
            for row in outcome_rows
            if numeric(row, "mr_fdr_within_outcome") < 0.05
        ]
        global_hits = [
            row for row in outcome_rows if numeric(row, "mr_fdr_global") < 0.05
        ]

        prefix = f"{accession}_{safe_name(trait)[:80]}"
        write_rows(args.output_dir / f"{prefix}_top{args.top_n}.csv", top_rows)
        write_rows(args.output_dir / f"{prefix}_within_fdr.csv", within_hits)
        combined_top_rows.extend(top_rows)
        combined_within_rows.extend(within_hits)

        best = outcome_rows[0]
        summary_rows.append(
            {
                "outcome_accession": accession,
                "outcome_trait": trait,
                "tests": len(outcome_rows),
                "within_fdr_hits": len(within_hits),
                "global_fdr_hits": len(global_hits),
                "best_protein": best.get("target_symbol", ""),
                "best_rsid": best.get("rsid", ""),
                "best_or": best.get("mr_or", ""),
                "best_p": best.get("mr_p", ""),
                "best_within_fdr": best.get("mr_fdr_within_outcome", ""),
                "best_global_fdr": best.get("mr_fdr_global", ""),
                "best_direction": best.get("direction", ""),
                "within_fdr_proteins": ";".join(
                    dict.fromkeys(row.get("target_symbol", "") for row in within_hits)
                ),
            }
        )

    write_rows(args.output_dir / "all_outcomes_top30.csv", combined_top_rows)
    write_rows(args.output_dir / "all_outcomes_within_fdr.csv", combined_within_rows)

    args.summary_csv.parent.mkdir(parents=True, exist_ok=True)
    summary_fields = list(summary_rows[0])
    with args.summary_csv.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=summary_fields)
        writer.writeheader()
        writer.writerows(summary_rows)

    markdown = [
        "# 逐疾病全蛋白筛查摘要",
        "",
        "每个疾病独立排序全部通过协调与工具强度过滤的蛋白，不预设疾病领域或核心蛋白。",
        "",
        "| 疾病 | 检验数 | 疾病内FDR<0.05 | 全局FDR<0.05 | 第一蛋白 | OR | P | 疾病内FDR | 方向 |",
        "|---|---:|---:|---:|---|---:|---:|---:|---|",
    ]
    for row in summary_rows:
        markdown.append(
            "| {outcome_trait} | {tests} | {within_fdr_hits} | {global_fdr_hits} | "
            "{best_protein} | {best_or} | {best_p} | {best_within_fdr} | "
            "{best_direction} |".format(**row)
        )
    markdown.extend(
        [
            "",
            "说明：疾病内FDR用于各疾病独立发现；全局FDR用于全部疾病与蛋白联合校正。最终跨病种总结应在全部疾病完成后进行。",
            "",
        ]
    )
    args.summary_md.write_text("\n".join(markdown), encoding="utf-8")

    print(
        f"outcomes={len(summary_rows)}; tests={len(rows)}; "
        f"output_dir={args.output_dir}; summary={args.summary_csv}"
    )


if __name__ == "__main__":
    main()
