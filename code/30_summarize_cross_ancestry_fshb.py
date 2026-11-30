#!/usr/bin/env python3
"""Summarise rs11031006 cross-ancestry validation for FSHB and uterine fibroids."""

import csv
import gzip
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "analysis_cache" / "external_gwas"
OUT = ROOT / "analysis_cache" / "results"
OUT.mkdir(parents=True, exist_ok=True)

BX = -0.146851
SE_X = 0.00726083
RSID = "rs11031006"


def normal_p(z: float) -> float:
    return math.erfc(abs(z) / math.sqrt(2.0))


def ratio_estimate(by: float, se_y: float):
    beta = by / BX
    # First-order delta method, retaining uncertainty in both outcome and exposure.
    var = (se_y * se_y) / (BX * BX) + (by * by * SE_X * SE_X) / (BX ** 4)
    se = math.sqrt(var)
    lo = beta - 1.96 * se
    hi = beta + 1.96 * se
    return beta, se, math.exp(beta), math.exp(lo), math.exp(hi), normal_p(beta / se)


def load_sentinel(accession: str):
    path = DATA / f"{accession}_FSHB_300bp.tsv.gz"
    with gzip.open(path, "rt", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    hits = [r for r in rows if r["V9"] == RSID]
    if len(hits) != 1:
        raise RuntimeError(f"Expected one {RSID} row in {path}, found {len(hits)}")
    return hits[0]


populations = [
    ("GCST90461959", "East/South/Central Asian", 14905, 69609),
    ("GCST90461960", "African", 5678, 15760),
]

records = []
for accession, ancestry, cases, controls in populations:
    row = load_sentinel(accession)
    by = float(row["V5"])
    se_y = float(row["V6"])
    beta, se, odds, lo, hi, p_ratio = ratio_estimate(by, se_y)
    records.append(
        {
            "accession": accession,
            "ancestry": ancestry,
            "cases": cases,
            "controls": controls,
            "variant": RSID,
            "effect_allele": row["V3"],
            "other_allele": row["V4"],
            "effect_allele_frequency": float(row["V7"]),
            "outcome_beta": by,
            "outcome_se": se_y,
            "outcome_p": float(row["V8"]),
            "exposure_beta": BX,
            "exposure_se": SE_X,
            "wald_beta": beta,
            "wald_se_delta": se,
            "wald_or": odds,
            "wald_or_l95": lo,
            "wald_or_u95": hi,
            "wald_p_delta": p_ratio,
            "direction_for_higher_FSHB": "risk" if beta > 0 else "protective",
            "interpretation": "directional cross-ancestry replication at the same sentinel; not independent multi-variant MR",
        }
    )

csv_path = OUT / "fshb_cross_ancestry_fibroid_validation.csv"
with csv_path.open("w", newline="", encoding="utf-8-sig") as handle:
    writer = csv.DictWriter(handle, fieldnames=records[0].keys())
    writer.writeheader()
    writer.writerows(records)

md_path = OUT / "fshb_cross_ancestry_fibroid_validation.md"
with md_path.open("w", encoding="utf-8") as handle:
    handle.write("# FSHB–uterine fibroid cross-ancestry validation\n\n")
    handle.write(
        "At rs11031006, allele A lowers circulating FSHB in UKB-PPP "
        f"(beta={BX}, SE={SE_X}). The same allele lowers uterine fibroid risk in both external datasets. "
        "Consequently, the Wald ratio is positive in each ancestry, supporting a directionally concordant "
        "association of genetically higher FSHB with higher fibroid risk.\n\n"
    )
    handle.write("| Ancestry | Cases/controls | Outcome beta (SE) | Outcome P | Wald OR (95% CI) | Wald P |\n")
    handle.write("|---|---:|---:|---:|---:|---:|\n")
    for r in records:
        handle.write(
            f"| {r['ancestry']} | {r['cases']:,}/{r['controls']:,} | "
            f"{r['outcome_beta']:.4f} ({r['outcome_se']:.4f}) | {r['outcome_p']:.3g} | "
            f"{r['wald_or']:.3f} ({r['wald_or_l95']:.3f}–{r['wald_or_u95']:.3f}) | "
            f"{r['wald_p_delta']:.3g} |\n"
        )
    handle.write(
        "\n**Caution.** These are same-sentinel Wald estimates using the European UKB-PPP protein effect. "
        "They are useful as cross-ancestry directional replication, but they are not ancestry-matched, "
        "multi-instrument MR estimates and should not be interpreted as proving transportability of the effect size.\n"
    )

print(csv_path)
print(md_path)
