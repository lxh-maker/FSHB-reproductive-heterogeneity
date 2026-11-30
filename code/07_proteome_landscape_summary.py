from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "data" / "results" / "sentinel_all_primary_significant_pairs.csv"
RESULTS = ROOT / "data" / "results"


def unique_join(values: list[str]) -> str:
    return ";".join(sorted(set(values)))


def write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    with INPUT.open("r", encoding="utf-8", newline="") as handle:
        hits = list(csv.DictReader(handle))

    by_protein: dict[str, list[dict[str, str]]] = defaultdict(list)
    by_outcome: dict[str, list[dict[str, str]]] = defaultdict(list)
    by_module: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in hits:
        by_protein[row["target_symbol"]].append(row)
        by_outcome[row["outcome_accession"]].append(row)
        by_module[row["disease_module"]].append(row)

    proteins: list[dict[str, object]] = []
    for protein, rows in by_protein.items():
        outcomes = {row["outcome_accession"] for row in rows}
        modules = {row["disease_module"] for row in rows}
        directions = {row["direction"] for row in rows}
        if len(modules) >= 2:
            breadth = "cross-module"
        elif len(outcomes) >= 2:
            breadth = "within-module recurrent"
        else:
            breadth = "single-outcome"
        proteins.append(
            {
                "target_symbol": protein,
                "significant_outcomes": len(outcomes),
                "disease_modules": len(modules),
                "risk_outcomes": sum(row["direction"] == "risk" for row in rows),
                "protective_outcomes": sum(row["direction"] == "protective" for row in rows),
                "bidirectional": directions == {"risk", "protective"},
                "breadth_class": breadth,
                "best_global_fdr": min(float(row["mr_fdr_global"]) for row in rows),
                "modules": unique_join([row["disease_module"] for row in rows]),
                "outcomes": unique_join([row["outcome_trait"] for row in rows]),
                "directions": unique_join([row["direction"] for row in rows]),
            }
        )
    proteins.sort(
        key=lambda row: (
            not bool(row["bidirectional"]),
            -int(row["disease_modules"]),
            -int(row["significant_outcomes"]),
            float(row["best_global_fdr"]),
        )
    )

    outcomes_summary: list[dict[str, object]] = []
    for accession, rows in by_outcome.items():
        rows.sort(key=lambda row: float(row["mr_fdr_global"]))
        outcomes_summary.append(
            {
                "outcome_accession": accession,
                "outcome_trait": rows[0]["outcome_trait"],
                "disease_module": rows[0]["disease_module"],
                "significant_proteins": len({row["target_symbol"] for row in rows}),
                "risk_proteins": unique_join(
                    [row["target_symbol"] for row in rows if row["direction"] == "risk"]
                ),
                "protective_proteins": unique_join(
                    [row["target_symbol"] for row in rows if row["direction"] == "protective"]
                ),
                "top_protein": rows[0]["target_symbol"],
                "top_global_fdr": rows[0]["mr_fdr_global"],
            }
        )
    outcomes_summary.sort(key=lambda row: (-int(row["significant_proteins"]), str(row["outcome_trait"])))

    modules_summary: list[dict[str, object]] = []
    for module, rows in by_module.items():
        modules_summary.append(
            {
                "disease_module": module,
                "significant_pairs": len(rows),
                "outcomes_with_hits": len({row["outcome_accession"] for row in rows}),
                "proteins": len({row["target_symbol"] for row in rows}),
                "protein_list": unique_join([row["target_symbol"] for row in rows]),
            }
        )
    modules_summary.sort(key=lambda row: (-int(row["significant_pairs"]), str(row["disease_module"])))

    write_csv(RESULTS / "proteome_landscape_by_protein.csv", proteins)
    write_csv(RESULTS / "proteome_landscape_by_outcome.csv", outcomes_summary)
    write_csv(RESULTS / "proteome_landscape_by_module.csv", modules_summary)

    repeated = [row for row in proteins if int(row["significant_outcomes"]) >= 2]
    non_fshb = [row for row in repeated if row["target_symbol"] != "FSHB"]
    lines = [
        "# Proteome-wide female reproductive disease landscape",
        "",
        f"- Tests: 53,498 across 33 primary outcomes.",
        f"- Global FDR-significant protein-outcome pairs: {len(hits)}.",
        f"- Distinct proteins: {len(proteins)}.",
        f"- Recurrent proteins (at least two outcomes): {len(repeated)}.",
        "",
        "## Recurrent proteins identified without pre-grouping outcomes",
        "",
        "| Protein | Outcomes | Modules | Risk | Protective | Breadth | Best global FDR |",
        "|---|---:|---:|---:|---:|---|---:|",
    ]
    for row in repeated:
        lines.append(
            "| {target_symbol} | {significant_outcomes} | {disease_modules} | "
            "{risk_outcomes} | {protective_outcomes} | {breadth_class} | "
            "{best_global_fdr:.3g} |".format(**row)
        )
    lines.extend(
        [
            "",
            "## Non-FSHB recurrent patterns",
            "",
        ]
    )
    for row in non_fshb:
        lines.append(
            f"- {row['target_symbol']}: {row['significant_outcomes']} outcomes across "
            f"{row['disease_modules']} modules; {row['directions']}. Outcomes: {row['outcomes']}."
        )
    lines.extend(
        [
            "",
            "## Interpretation",
            "",
            "FSHB is the sole bidirectional and broadest cross-module signal. RSPO3 and TFPI form separate recurrent non-FSHB axes, while FGF5 is a coherent pregnancy-hypertension-specific signal. Single-outcome proteins remain discovery leads and should not be promoted above recurrent proteins without regional colocalization or replication.",
            "",
        ]
    )
    (RESULTS / "proteome_landscape_summary.md").write_text("\n".join(lines), encoding="utf-8")
    print(f"proteins={len(proteins)}; outcomes_with_hits={len(outcomes_summary)}; modules={len(modules_summary)}")


if __name__ == "__main__":
    main()
