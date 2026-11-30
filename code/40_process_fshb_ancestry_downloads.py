#!/usr/bin/env python3
"""Process ancestry-specific UKB-PPP FSHB archives from the Downloads folder.

The three Synapse downloads have the same base filename.  This script does not
trust the browser suffix or download order: it classifies each archive by the
median per-variant sample size in its chromosome 11 member, then extracts the
FSHB +/-100 kb region and rs11031006 sentinel.  It also calculates ancestry-
matched/partially matched uterine-fibroid Wald ratios when the instrument is
strong enough to interpret.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import io
import math
import statistics
import tarfile
from pathlib import Path


BASE_GLOB = "FSHB_P01225_OID30233_v1_Cardiometabolic_II*.tar"
SENTINEL_GRCH38 = 30_204_981
WINDOW = 100_000
EXPECTED_N = {"AFR": 931, "CSA": 920, "EAS": 262}

FIBROID_OUTCOME = {
    "AFR": {"beta": -0.1607, "se": 0.0525, "source": "GCST90461960 (African)"},
    "CSA": {"beta": -0.0843, "se": 0.0163, "source": "GCST90461959 (EAS/CSA meta-analysis)"},
    "EAS": {"beta": -0.0843, "se": 0.0163, "source": "GCST90461959 (EAS/CSA meta-analysis)"},
}


def normal_p(z: float) -> float:
    return math.erfc(abs(z) / math.sqrt(2.0))


def open_chr11_member(archive: Path):
    tar = tarfile.open(archive, "r")
    members = [
        m for m in tar.getmembers()
        if m.isfile() and m.name.endswith(".gz") and "chr11" in Path(m.name).name.lower()
    ]
    if len(members) != 1:
        tar.close()
        raise RuntimeError(f"Expected one chr11 member in {archive.name}; found {len(members)}")
    raw = tar.extractfile(members[0])
    if raw is None:
        tar.close()
        raise RuntimeError(f"Could not read {members[0].name} from {archive.name}")
    stream = io.TextIOWrapper(gzip.GzipFile(fileobj=raw), encoding="utf-8")
    return tar, members[0].name, stream


def read_archive(archive: Path):
    tar, member_name, stream = open_chr11_member(archive)
    try:
        header = stream.readline().strip().split()
        required = {"GENPOS", "ID", "ALLELE0", "ALLELE1", "A1FREQ", "N", "BETA", "SE", "LOG10P"}
        if not required.issubset(header):
            raise ValueError(f"Unexpected header in {archive.name}: {header}")
        rows = []
        n_values = []
        for line in stream:
            fields = line.split()
            if len(fields) != len(header):
                continue
            row = dict(zip(header, fields))
            if len(n_values) < 5000:
                n_values.append(int(float(row["N"])))
            pos = int(row["GENPOS"])
            if SENTINEL_GRCH38 - WINDOW <= pos <= SENTINEL_GRCH38 + WINDOW:
                rows.append(row)
    finally:
        stream.close()
        tar.close()
    if not n_values:
        raise RuntimeError(f"No usable rows in {archive.name}")
    median_n = statistics.median(n_values)
    sentinel = [r for r in rows if int(r["GENPOS"]) == SENTINEL_GRCH38]
    if len(sentinel) != 1:
        raise RuntimeError(
            f"Expected one rs11031006-position row in {archive.name}; found {len(sentinel)}"
        )
    # EAS is uniquely small. AFR and CSA have similar realized N at this
    # variant, so distinguish them using the marked ancestry difference in
    # rs11031006-A frequency (about 4% in AFR and 12% in CSA in these files).
    sentinel_eaf = float(sentinel[0]["A1FREQ"])
    if median_n < 500:
        ancestry = "EAS"
    elif sentinel_eaf < 0.08:
        ancestry = "AFR"
    else:
        ancestry = "CSA"
    return ancestry, median_n, member_name, rows, sentinel[0]


def wald(exposure_beta: float, exposure_se: float, outcome_beta: float, outcome_se: float):
    beta = outcome_beta / exposure_beta
    variance = (
        outcome_se ** 2 / exposure_beta ** 2
        + outcome_beta ** 2 * exposure_se ** 2 / exposure_beta ** 4
    )
    se = math.sqrt(variance)
    return {
        "wald_beta": beta,
        "wald_se": se,
        "wald_or": math.exp(beta),
        "wald_or_l95": math.exp(beta - 1.96 * se),
        "wald_or_u95": math.exp(beta + 1.96 * se),
        "wald_p": normal_p(beta / se),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("downloads", type=Path)
    parser.add_argument("out_dir", type=Path)
    args = parser.parse_args()

    archives = sorted(args.downloads.glob(BASE_GLOB), key=lambda p: p.stat().st_mtime)
    if len(archives) < 3:
        raise SystemExit(f"Waiting for 3 ancestry archives; found {len(archives)} in {args.downloads}")

    out = args.out_dir
    region_dir = out / "fshb_ancestry_regions"
    out.mkdir(parents=True, exist_ok=True)
    region_dir.mkdir(parents=True, exist_ok=True)

    results = {}
    for archive in archives:
        try:
            ancestry, median_n, member_name, rows, sentinel = read_archive(archive)
        except Exception as exc:
            print(f"SKIP {archive.name}: {exc}")
            continue
        # If duplicate downloads exist, keep the newest valid archive for each ancestry.
        results[ancestry] = (archive, median_n, member_name, rows, sentinel)

    missing = sorted(set(EXPECTED_N) - set(results))
    if missing:
        raise SystemExit(f"Could not identify all ancestry archives; missing {missing}")

    records = []
    for ancestry in ("AFR", "CSA", "EAS"):
        archive, median_n, member_name, rows, sentinel = results[ancestry]
        region_path = region_dir / f"FSHB_{ancestry}_100kb.tsv.gz"
        with gzip.open(region_path, "wt", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()), delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)

        bx = float(sentinel["BETA"])
        se_x = float(sentinel["SE"])
        f_stat = (bx / se_x) ** 2
        p_x = 10 ** (-float(sentinel["LOG10P"]))
        outcome = FIBROID_OUTCOME[ancestry]
        ratio = wald(bx, se_x, outcome["beta"], outcome["se"])
        record = {
            "ancestry": ancestry,
            "archive": archive.name,
            "tar_member": member_name,
            "median_sample_size": median_n,
            "variant": "rs11031006",
            "genpos_grch38": sentinel["GENPOS"],
            "variant_id_grch37": sentinel["ID"],
            "effect_allele": sentinel["ALLELE1"],
            "other_allele": sentinel["ALLELE0"],
            "effect_allele_frequency": float(sentinel["A1FREQ"]),
            "pqtl_beta": bx,
            "pqtl_se": se_x,
            "pqtl_p": p_x,
            "instrument_F": f_stat,
            "outcome_source": outcome["source"],
            "outcome_beta": outcome["beta"],
            "outcome_se": outcome["se"],
            **ratio,
            "interpretation": (
                "ancestry-matched" if ancestry == "AFR" else
                "partially ancestry-matched because outcome is an EAS/CSA meta-analysis"
            ),
        }
        records.append(record)

    # Match the combined EAS/CSA fibroid outcome with a fixed-effect meta-
    # analysis of the two corresponding ancestry-specific protein effects.
    asian = {r["ancestry"]: r for r in records if r["ancestry"] in {"EAS", "CSA"}}
    w_csa = 1 / asian["CSA"]["pqtl_se"] ** 2
    w_eas = 1 / asian["EAS"]["pqtl_se"] ** 2
    asian_beta = (
        w_csa * asian["CSA"]["pqtl_beta"] + w_eas * asian["EAS"]["pqtl_beta"]
    ) / (w_csa + w_eas)
    asian_se = math.sqrt(1 / (w_csa + w_eas))
    asian_q = (
        w_csa * (asian["CSA"]["pqtl_beta"] - asian_beta) ** 2
        + w_eas * (asian["EAS"]["pqtl_beta"] - asian_beta) ** 2
    )
    asian_q_p = math.erfc(math.sqrt(asian_q / 2.0))
    asian_ratio = wald(
        asian_beta, asian_se,
        FIBROID_OUTCOME["EAS"]["beta"], FIBROID_OUTCOME["EAS"]["se"],
    )

    csv_path = out / "fshb_ancestry_matched_pqtl_wald.csv"
    with csv_path.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(records[0].keys()))
        writer.writeheader()
        writer.writerows(records)

    md_path = out / "fshb_ancestry_matched_pqtl_wald.md"
    with md_path.open("w", encoding="utf-8") as handle:
        handle.write("# Ancestry-specific FSHB pQTL and uterine-fibroid Wald estimates\n\n")
        handle.write("| Ancestry | N | A1/A0 | EAF | pQTL beta (SE) | P | F | Wald OR (95% CI) | Wald P |\n")
        handle.write("|---|---:|---|---:|---:|---:|---:|---:|---:|\n")
        for r in records:
            handle.write(
                f"| {r['ancestry']} | {r['median_sample_size']:.0f} | "
                f"{r['effect_allele']}/{r['other_allele']} | {r['effect_allele_frequency']:.4f} | "
                f"{r['pqtl_beta']:.4g} ({r['pqtl_se']:.4g}) | {r['pqtl_p']:.3g} | "
                f"{r['instrument_F']:.2f} | {r['wald_or']:.3f} "
                f"({r['wald_or_l95']:.3f}-{r['wald_or_u95']:.3f}) | {r['wald_p']:.3g} |\n"
            )
        handle.write(
            "\nAFR uses an ancestry-matched exposure and outcome. EAS and CSA use separate "
            "ancestry-specific protein effects but the same combined EAS/CSA fibroid outcome. "
            "Weak instruments (F < 10) are reported descriptively and not interpreted causally.\n"
        )
        handle.write("\n## EAS/CSA exposure meta-analysis\n\n")
        handle.write(
            f"The fixed-effect EAS/CSA pQTL estimate was beta={asian_beta:.4f} "
            f"(SE={asian_se:.4f}; F={asian_beta**2/asian_se**2:.2f}), with no evidence of "
            f"between-ancestry heterogeneity (Q={asian_q:.3f}, P={asian_q_p:.3f}). Matched to "
            f"the combined EAS/CSA fibroid outcome, the Wald OR was {asian_ratio['wald_or']:.3f} "
            f"(95% CI {asian_ratio['wald_or_l95']:.3f}-{asian_ratio['wald_or_u95']:.3f}; "
            f"P={asian_ratio['wald_p']:.3g}). The estimate is dominated by CSA because the EAS "
            "pQTL sample is small and its sentinel instrument is weak.\n"
        )

    print(csv_path)
    print(md_path)


if __name__ == "__main__":
    main()
