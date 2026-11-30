#!/usr/bin/env python3
"""Reverse MR: FinnGen R12 female reproductive traits -> plasma FSHB.

Instruments are conservatively chosen as one genome-wide significant, highest-
PIP variant per non-overlapping FinnGen SuSiE region. The primary sensitivity
removes the FSHB cis region so a local FSHB signal cannot be mistaken for
evidence that disease liability changes circulating FSHB.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import math
import re
import tarfile
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import chi2


ENDPOINT_TRAITS = {
    "CD2_BENIGN_LEIOMYOMA_UTERI": "Uterine leiomyoma",
    "N14_ENDOMETRIOSIS": "Endometriosis",
    "N14_OVARYCYST": "Ovarian cyst",
    "N14_MENSIRREG": "Irregular menstruation",
}
FSHB_CHR = 11
FSHB_EXCLUSION_START = 29_231_014  # gene start minus 1 Mb
FSHB_EXCLUSION_END = 31_235_261    # gene end plus 1 Mb


def read_tsv(path: Path) -> list[dict[str, str]]:
    opener = gzip.open if path.suffix == ".gz" else path.open
    if path.suffix == ".gz":
        handle = opener(path, "rt", encoding="utf-8", newline="")
    else:
        handle = opener("r", encoding="utf-8", newline="")
    with handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def variant_key(chrom: int, pos: int, a0: str, a1: str) -> tuple[int, int, str, str]:
    lo, hi = sorted((a0.upper(), a1.upper()))
    return chrom, pos, lo, hi


def parse_v(value: str) -> tuple[int, int, str, str]:
    chrom, pos, ref, alt = value.split(":")
    return variant_key(int(chrom), int(pos), ref, alt)


def norm_p(z: float) -> float:
    return math.erfc(abs(z) / math.sqrt(2.0))


def weighted_median(values: np.ndarray, weights: np.ndarray) -> float:
    order = np.argsort(values)
    v = values[order]
    w = weights[order]
    cumulative = np.cumsum(w) / np.sum(w)
    return float(v[np.searchsorted(cumulative, 0.5, side="left")])


def select_instruments(finemap_dir: Path, gwas_sig_path: Path) -> list[dict[str, object]]:
    gwas_rows = read_tsv(gwas_sig_path)
    gwas: dict[tuple[str, tuple[int, int, str, str]], dict[str, str]] = {}
    for row in gwas_rows:
        key = variant_key(int(row["#chrom"]), int(row["pos"]), row["ref"], row["alt"])
        gwas[(row["endpoint"], key)] = row

    selected: list[dict[str, object]] = []
    for endpoint, trait in ENDPOINT_TRAITS.items():
        path = finemap_dir / f"finngen_R12_{endpoint}.SUSIE.cred.summary.tsv"
        groups: dict[str, list[dict[str, str]]] = defaultdict(list)
        for row in read_tsv(path):
            if row["good_cs"].lower() != "true":
                continue
            key = parse_v(row["v"])
            if (endpoint, key) not in gwas:
                continue
            if len(key[2]) != 1 or len(key[3]) != 1:
                continue
            groups[row["region"]].append(row)

        for region, candidates in groups.items():
            # One signal per non-overlapping region; prefer the highest CS-specific PIP.
            lead = max(
                candidates,
                key=lambda r: (float(r["cs_specific_prob"]), -float(r["p"])),
            )
            key = parse_v(lead["v"])
            marginal = gwas[(endpoint, key)]
            selected.append(
                {
                    "endpoint": endpoint,
                    "trait": trait,
                    "region": region,
                    "cs_id": lead["cs_id"],
                    "finemap_pip": float(lead["cs_specific_prob"]),
                    "chromosome": key[0],
                    "position": key[1],
                    "ref": marginal["ref"].upper(),
                    "alt": marginal["alt"].upper(),
                    "rsid": marginal["rsids"],
                    "nearest_genes": marginal["nearest_genes"],
                    "beta_disease_alt": float(marginal["beta"]),
                    "se_disease": float(marginal["sebeta"]),
                    "p_disease": float(marginal["pval"]),
                    "af_alt": float(marginal["af_alt"]),
                }
            )
    return selected


def extract_pqtl_from_tar(tar_path: Path, instruments: list[dict[str, object]]) -> None:
    targets: dict[tuple[int, int, str, str], list[dict[str, object]]] = defaultdict(list)
    for row in instruments:
        key = variant_key(
            int(row["chromosome"]), int(row["position"]), str(row["ref"]), str(row["alt"])
        )
        targets[key].append(row)

    wanted_chromosomes = {key[0] for key in targets}
    found: set[tuple[int, int, str, str]] = set()
    member_re = re.compile(r"discovery_chr(\d+|X)_", re.IGNORECASE)

    with tarfile.open(tar_path, "r") as archive:
        for member in archive.getmembers():
            match = member_re.search(member.name)
            if not match:
                continue
            chrom_token = match.group(1).upper()
            chrom = 23 if chrom_token == "X" else int(chrom_token)
            if chrom not in wanted_chromosomes:
                continue
            raw = archive.extractfile(member)
            if raw is None:
                continue
            with gzip.GzipFile(fileobj=raw, mode="rb") as compressed:
                header = compressed.readline().decode("utf-8").strip().split()
                index = {name: i for i, name in enumerate(header)}
                for binary_line in compressed:
                    fields = binary_line.decode("utf-8").strip().split()
                    pos = int(fields[index["GENPOS"]])
                    a0 = fields[index["ALLELE0"]].upper()
                    a1 = fields[index["ALLELE1"]].upper()
                    key = variant_key(chrom, pos, a0, a1)
                    if key not in targets:
                        continue
                    for target in targets[key]:
                        target["pqtl_allele0"] = a0
                        target["pqtl_allele1"] = a1
                        target["pqtl_a1freq"] = float(fields[index["A1FREQ"]])
                        target["pqtl_n"] = int(fields[index["N"]])
                        target["beta_fshb_a1"] = float(fields[index["BETA"]])
                        target["se_fshb"] = float(fields[index["SE"]])
                        target["pqtl_log10p"] = float(fields[index["LOG10P"]])
                    found.add(key)

    for row in instruments:
        row["pqtl_matched"] = "beta_fshb_a1" in row
        if not row["pqtl_matched"]:
            continue
        if row["pqtl_allele1"] == row["alt"] and row["pqtl_allele0"] == row["ref"]:
            beta_fshb_alt = float(row["beta_fshb_a1"])
        elif row["pqtl_allele1"] == row["ref"] and row["pqtl_allele0"] == row["alt"]:
            beta_fshb_alt = -float(row["beta_fshb_a1"])
        else:
            row["pqtl_matched"] = False
            continue
        row["beta_fshb_alt_aligned"] = beta_fshb_alt

        bx = float(row["beta_disease_alt"])
        by = beta_fshb_alt
        # Orient every instrument to the disease-liability increasing allele.
        if bx < 0:
            bx = -bx
            by = -by
            row["disease_increasing_allele"] = row["ref"]
        else:
            row["disease_increasing_allele"] = row["alt"]
        row["beta_disease_oriented"] = bx
        row["beta_fshb_oriented"] = by
        row["f_statistic"] = (bx / float(row["se_disease"])) ** 2
        row["wald_beta"] = by / bx
        row["wald_se"] = float(row["se_fshb"]) / bx
        row["wald_p"] = norm_p(float(row["wald_beta"]) / float(row["wald_se"]))
        row["in_fshb_exclusion_region"] = (
            int(row["chromosome"]) == FSHB_CHR
            and FSHB_EXCLUSION_START <= int(row["position"]) <= FSHB_EXCLUSION_END
        )


def analyse(rows: list[dict[str, object]], endpoint: str, sensitivity: str) -> list[dict[str, object]]:
    if sensitivity == "exclude_fshb_locus":
        rows = [r for r in rows if not bool(r["in_fshb_exclusion_region"])]
    if not rows:
        return [{
            "endpoint": endpoint,
            "trait": ENDPOINT_TRAITS[endpoint],
            "sensitivity": sensitivity,
            "method": "Not estimable",
            "n_instruments": 0,
            "beta_fshb_sd_per_logodds": "",
            "se": "",
            "p_value": "",
            "ci_lower": "",
            "ci_upper": "",
            "cochran_q": "",
            "q_df": "",
            "q_p_approx": "",
            "egger_intercept": "",
            "egger_intercept_se": "",
            "egger_intercept_p": "",
        }]

    bx = np.array([float(r["beta_disease_oriented"]) for r in rows])
    by = np.array([float(r["beta_fshb_oriented"]) for r in rows])
    sey = np.array([float(r["se_fshb"]) for r in rows])
    ratio = by / bx
    ratio_se = sey / bx
    weights = 1.0 / ratio_se**2
    k = len(rows)

    beta_ivw = float(np.sum(weights * ratio) / np.sum(weights))
    se_fe = float(math.sqrt(1.0 / np.sum(weights)))
    q = float(np.sum(weights * (ratio - beta_ivw) ** 2))
    q_df = max(k - 1, 0)
    phi = max(1.0, q / q_df) if q_df else 1.0
    se_ivw = se_fe * math.sqrt(phi)
    result: list[dict[str, object]] = [
        {
            "endpoint": endpoint,
            "trait": ENDPOINT_TRAITS[endpoint],
            "sensitivity": sensitivity,
            "method": "Wald ratio" if k == 1 else "IVW multiplicative random effects",
            "n_instruments": k,
            "beta_fshb_sd_per_logodds": beta_ivw,
            "se": se_ivw,
            "p_value": norm_p(beta_ivw / se_ivw),
            "ci_lower": beta_ivw - 1.96 * se_ivw,
            "ci_upper": beta_ivw + 1.96 * se_ivw,
            "cochran_q": q,
            "q_df": q_df,
            "q_p_approx": float(chi2.sf(q, q_df)) if q_df else "",
            "egger_intercept": "",
            "egger_intercept_se": "",
            "egger_intercept_p": "",
        }
    ]

    if k >= 3:
        median_beta = weighted_median(ratio, weights)
        rng = np.random.default_rng(26012026)
        simulated = rng.normal(by, sey, size=(5000, k)) / bx
        boot = np.array([weighted_median(draw, weights) for draw in simulated])
        median_se = float(np.std(boot, ddof=1))
        result.append(
            {
                "endpoint": endpoint,
                "trait": ENDPOINT_TRAITS[endpoint],
                "sensitivity": sensitivity,
                "method": "Weighted median",
                "n_instruments": k,
                "beta_fshb_sd_per_logodds": median_beta,
                "se": median_se,
                "p_value": norm_p(median_beta / median_se),
                "ci_lower": median_beta - 1.96 * median_se,
                "ci_upper": median_beta + 1.96 * median_se,
                "cochran_q": "",
                "q_df": "",
                "q_p_approx": "",
                "egger_intercept": "",
                "egger_intercept_se": "",
                "egger_intercept_p": "",
            }
        )

        x = np.column_stack([np.ones(k), bx])
        w = np.diag(1.0 / sey**2)
        xtwx_inv = np.linalg.inv(x.T @ w @ x)
        coef = xtwx_inv @ (x.T @ w @ by)
        resid = by - x @ coef
        q_egger = float(resid.T @ w @ resid)
        scale = max(1.0, q_egger / (k - 2))
        coef_se = np.sqrt(np.diag(xtwx_inv) * scale)
        result.append(
            {
                "endpoint": endpoint,
                "trait": ENDPOINT_TRAITS[endpoint],
                "sensitivity": sensitivity,
                "method": "MR-Egger",
                "n_instruments": k,
                "beta_fshb_sd_per_logodds": float(coef[1]),
                "se": float(coef_se[1]),
                "p_value": norm_p(float(coef[1] / coef_se[1])),
                "ci_lower": float(coef[1] - 1.96 * coef_se[1]),
                "ci_upper": float(coef[1] + 1.96 * coef_se[1]),
                "cochran_q": q_egger,
                "q_df": k - 2,
                "q_p_approx": "",
                "egger_intercept": float(coef[0]),
                "egger_intercept_se": float(coef_se[0]),
                "egger_intercept_p": norm_p(float(coef[0] / coef_se[0])),
            }
        )
    return result


def write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        return
    fields: list[str] = []
    for row in rows:
        for key in row:
            if key not in fields:
                fields.append(key)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--finemap-dir", type=Path, required=True)
    parser.add_argument("--gwas-significant", type=Path, required=True)
    parser.add_argument("--fshb-tar", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    instruments = select_instruments(args.finemap_dir, args.gwas_significant)
    extract_pqtl_from_tar(args.fshb_tar, instruments)
    matched = [r for r in instruments if bool(r.get("pqtl_matched", False))]
    write_csv(args.output_dir / "finngen_r12_reverse_mr_fshb_instruments.csv", instruments)

    results: list[dict[str, object]] = []
    for endpoint in ENDPOINT_TRAITS:
        endpoint_rows = [r for r in matched if r["endpoint"] == endpoint]
        results.extend(analyse(endpoint_rows, endpoint, "all_instruments"))
        results.extend(analyse(endpoint_rows, endpoint, "exclude_fshb_locus"))
    write_csv(args.output_dir / "finngen_r12_reverse_mr_fshb_results.csv", results)

    primary = [
        r for r in results
        if r["sensitivity"] == "exclude_fshb_locus"
        and r["method"] in ("IVW multiplicative random effects", "Wald ratio", "Not estimable")
    ]
    md = [
        "# Reverse MR: female reproductive disease liability to plasma FSHB",
        "",
        "Instruments were one genome-wide significant, highest-PIP variant per FinnGen SuSiE region. "
        "The primary sensitivity excludes the FSHB gene +/-1 Mb region.",
        "",
        f"- Selected regional instruments: {len(instruments)}",
        f"- Matched to UKB-PPP FSHB pQTL: {len(matched)}",
        "",
        "| Outcome | Instruments after FSHB-locus exclusion | Method | Beta (95% CI), FSHB SD per log-odds liability | P |",
        "|---|---:|---|---:|---:|",
    ]
    for r in primary:
        if r["method"] == "Not estimable":
            md.append(f"| {r['trait']} | 0 | Not estimable | NA | NA |")
        else:
            md.append(
                "| {trait} | {n_instruments} | {method} | {beta:.3f} ({lo:.3f}, {hi:.3f}) | {p:.2e} |".format(
                    trait=r["trait"], n_instruments=r["n_instruments"], method=r["method"],
                    beta=float(r["beta_fshb_sd_per_logodds"]), lo=float(r["ci_lower"]),
                    hi=float(r["ci_upper"]), p=float(r["p_value"]),
                )
            )
    md.extend(
        [
            "",
            "Interpretation must emphasize the FSHB-locus-excluded estimates; an all-instrument association driven by the cis FSHB locus is not evidence of reverse causality.",
        ]
    )
    (args.output_dir / "finngen_r12_reverse_mr_fshb_summary.md").write_text(
        "\n".join(md) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
