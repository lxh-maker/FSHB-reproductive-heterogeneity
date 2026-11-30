from __future__ import annotations

import argparse
import csv
import gzip
import math
from pathlib import Path


def bh_adjust(p_values: list[float]) -> list[float]:
    count = len(p_values)
    order = sorted(range(count), key=p_values.__getitem__)
    adjusted = [1.0] * count
    running = 1.0
    for reverse_rank, index in enumerate(reversed(order), start=1):
        rank = count - reverse_rank + 1
        running = min(running, p_values[index] * count / rank)
        adjusted[index] = min(running, 1.0)
    return adjusted


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Replace rounded cis-matrix effects with precise portal estimates."
    )
    parser.add_argument("--screen", required=True, type=Path)
    parser.add_argument(
        "--precise",
        "--precise-pqtl",
        dest="precise",
        required=True,
        type=Path,
    )
    parser.add_argument(
        "--output",
        "--output-screen",
        dest="output",
        required=True,
        type=Path,
    )
    parser.add_argument(
        "--candidate-output",
        "--output-candidates",
        dest="candidate_output",
        required=True,
        type=Path,
    )
    args = parser.parse_args()

    with gzip.open(args.screen, "rt", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    with args.precise.open("r", encoding="utf-8", newline="") as handle:
        precise_rows = [
            row for row in csv.DictReader(handle) if row["lookup_status"] == "matched"
        ]
    precise = {(row["protein_id"], row["rsid"]): row for row in precise_rows}

    refined = 0
    for row in rows:
        row["pqtl_precision"] = "cis_matrix_rounded"
        match = precise.get((row["protein_id"], row["rsid"]))
        if match is None:
            continue
        old_ea = row["effect_allele_exposure"]
        old_oa = row["other_allele_exposure"]
        new_ea = match["effect_allele"]
        new_oa = match["other_allele"]
        beta = float(match["beta"])
        eaf = float(match["effect_allele_frequency"])
        if (new_ea, new_oa) == (old_ea, old_oa):
            pass
        elif (new_ea, new_oa) == (old_oa, old_ea):
            beta = -beta
            eaf = 1 - eaf
        else:
            raise ValueError(
                f"Allele mismatch for {row['protein_id']} {row['rsid']}: "
                f"matrix={old_ea}/{old_oa}, portal={new_ea}/{new_oa}"
            )
        se = float(match["standard_error"])
        beta_outcome = float(row["beta_outcome"])
        se_outcome = float(row["standard_error_outcome"])
        mr_beta = beta_outcome / beta
        mr_se = abs(se_outcome / beta)
        mr_p = math.erfc(abs(mr_beta / mr_se) / math.sqrt(2))
        row.update(
            {
                "beta_exposure": str(beta),
                "standard_error_exposure": str(se),
                "effect_allele_frequency_exposure": str(eaf),
                "p_value_exposure": match["p_value"],
                "f_statistic": str((beta / se) ** 2),
                "mr_beta": str(mr_beta),
                "mr_se": str(mr_se),
                "mr_p": str(mr_p),
                "mr_or": str(math.exp(mr_beta)),
                "mr_or_lower": str(math.exp(mr_beta - 1.96 * mr_se)),
                "mr_or_upper": str(math.exp(mr_beta + 1.96 * mr_se)),
                "direction": "risk" if mr_beta > 0 else "protective",
                "pqtl_precision": "ukb_ppp_portal_precise",
            }
        )
        refined += 1

    adjusted = bh_adjust([float(row["mr_p"]) for row in rows])
    for row, fdr in zip(rows, adjusted):
        row["mr_fdr_global"] = str(fdr)

    outcome_groups: dict[str, list[int]] = {}
    for index, row in enumerate(rows):
        outcome_groups.setdefault(row["outcome_accession"], []).append(index)
    for indices in outcome_groups.values():
        within_adjusted = bh_adjust([float(rows[index]["mr_p"]) for index in indices])
        for index, fdr in zip(indices, within_adjusted):
            rows[index]["mr_fdr_within_outcome"] = str(fdr)
    rows.sort(key=lambda row: (float(row["mr_fdr_global"]), float(row["mr_p"])))

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(args.output, "wt", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    candidates = [row for row in rows if float(row["mr_fdr_global"]) < 0.05]
    with args.candidate_output.open("w", encoding="utf-8", newline="") as handle:
        fields = [
            "outcome_accession",
            "outcome_trait",
            "target_symbol",
            "target_name",
            "olink_id",
            "rsid",
            "beta_exposure",
            "standard_error_exposure",
            "f_statistic",
            "beta_outcome",
            "standard_error_outcome",
            "mr_beta",
            "mr_se",
            "mr_p",
            "mr_fdr_global",
            "mr_or",
            "mr_or_lower",
            "mr_or_upper",
            "direction",
            "pqtl_precision",
        ]
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(candidates)
    print(
        f"tests={len(rows)}; refined={refined}; FDR_candidates={len(candidates)}; "
        f"output={args.output}"
    )


if __name__ == "__main__":
    main()
