#!/usr/bin/env python3
"""Validate the FinnGen validation/coloc/reverse-MR supplement."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("project_root", type=Path)
    args = parser.parse_args()
    root = args.project_root
    results = root / "data" / "results"

    checks: list[tuple[str, bool, str]] = []
    validation = read_csv(results / "finngen_r12_fshb_validation_comparison.csv")
    checks.append(("Four FinnGen R12 validation outcomes", len(validation) == 4, f"n={len(validation)}"))
    checks.append(("All sentinel directions concordant", all(r["direction_concordant"] == "True" for r in validation), "4/4 expected"))
    expected_n = {
        "CD2_BENIGN_LEIOMYOMA_UTERI": (42107, 239957),
        "N14_ENDOMETRIOSIS": (20190, 130160),
        "N14_OVARYCYST": (28358, 130160),
        "N14_MENSIRREG": (24344, 239434),
    }
    observed_n = {r["endpoint"]: (int(r["finngen_cases"]), int(r["finngen_controls"])) for r in validation}
    checks.append(("Official R12 sample sizes reproduced", observed_n == expected_n, str(observed_n)))

    coloc = read_csv(results / "finngen_r12_fshb_coloc_summary.csv")
    checks.append(("Four R12 coloc summaries", len(coloc) == 4, f"n={len(coloc)}"))
    strong = {r["endpoint"] for r in coloc if r["strong_both_windows"].lower() == "true"}
    expected_strong = {"CD2_BENIGN_LEIOMYOMA_UTERI", "N14_ENDOMETRIOSIS", "N14_OVARYCYST"}
    checks.append(("Pre-specified R12 H4 classification", strong == expected_strong, ";".join(sorted(strong))))

    instruments = read_csv(results / "finngen_r12_reverse_mr_fshb_instruments.csv")
    matched = [r for r in instruments if r["pqtl_matched"] == "True"]
    checks.append(("Reverse-MR regional instruments selected", len(instruments) == 108, f"n={len(instruments)}"))
    checks.append(("Reverse-MR instruments matched to FSHB archive", len(matched) == 94, f"n={len(matched)}"))
    checks.append(("All matched reverse instruments strong", all(float(r["f_statistic"]) > 10 for r in matched), f"min F={min(float(r['f_statistic']) for r in matched):.2f}"))

    reverse = read_csv(results / "finngen_r12_reverse_mr_fshb_results.csv")
    primary = [
        r for r in reverse
        if r["sensitivity"] == "exclude_fshb_locus"
        and r["method"] in ("IVW multiplicative random effects", "Wald ratio")
    ]
    checks.append(("Three cis-excluded reverse-MR estimates", len(primary) == 3, f"n={len(primary)}"))
    checks.append(("No cis-excluded reverse association", all(float(r["p_value"]) > 0.05 for r in primary), "; ".join(f"{r['trait']} P={float(r['p_value']):.3g}" for r in primary)))
    mens = [r for r in reverse if r["endpoint"] == "N14_MENSIRREG" and r["sensitivity"] == "exclude_fshb_locus"]
    checks.append(("Menstrual reverse MR correctly non-estimable", len(mens) == 1 and mens[0]["method"] == "Not estimable", mens[0]["method"] if mens else "missing"))

    for suffix in ("png", "pdf"):
        path = results / "figures" / f"Figure_FSHB_validation_reverse_MR.{suffix}"
        checks.append((f"Validation figure {suffix.upper()} exists", path.exists() and path.stat().st_size > 1000, str(path)))

    manuscript = (root / "manuscript" / "results_draft.md").read_text(encoding="utf-8")
    checks.append(("Results draft contains R12 validation", "## Later-release validation in FinnGen R12" in manuscript, "section heading"))
    checks.append(("Results draft contains formal reverse MR", "## Formal reverse MR did not support disease-to-FSHB effects" in manuscript, "section heading"))

    passed = sum(ok for _, ok, _ in checks)
    lines = [
        "# FSHB supplementation validation report",
        "",
        f"Passed {passed}/{len(checks)} checks.",
        "",
        "| Check | Status | Detail |",
        "|---|---:|---|",
    ]
    for name, ok, detail in checks:
        lines.append(f"| {name} | {'PASS' if ok else 'FAIL'} | {detail} |")
    out = results / "finngen_r12_fshb_supplement_validation.md"
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    if passed != len(checks):
        raise SystemExit(f"Validation failed: {passed}/{len(checks)} checks passed")


if __name__ == "__main__":
    main()
