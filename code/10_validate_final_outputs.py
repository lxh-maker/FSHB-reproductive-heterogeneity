from __future__ import annotations

import csv
import gzip
import hashlib
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "data" / "results"


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while block := handle.read(1024 * 1024):
            digest.update(block)
    return digest.hexdigest().upper()


def main() -> None:
    checks: list[tuple[str, bool, str]] = []

    screen_path = RESULTS / "sentinel_mr_screen_refined_all_primary.tsv.gz"
    with gzip.open(screen_path, "rt", encoding="utf-8", newline="") as handle:
        screen_rows = list(csv.DictReader(handle, delimiter="\t"))
    checks.append(("Final MR row count", len(screen_rows) == 53498, str(len(screen_rows))))

    significant = read_csv(RESULTS / "sentinel_all_primary_significant_pairs.csv")
    checks.append(("Global-FDR significant pairs", len(significant) == 35, str(len(significant))))
    proteins = {row["target_symbol"] for row in significant}
    checks.append(("Distinct significant proteins", len(proteins) == 22, str(len(proteins))))

    fshb = [row for row in significant if row["target_symbol"] == "FSHB"]
    expected_risk = {
        "GCST90454204",
        "GCST90454213",
        "GCST90454214",
        "GCST90454215",
        "GCST90454221",
    }
    expected_protective = {"GCST90454205", "GCST90454219", "GCST90454220"}
    observed_risk = {row["outcome_accession"] for row in fshb if row["direction"] == "risk"}
    observed_protective = {
        row["outcome_accession"] for row in fshb if row["direction"] == "protective"
    }
    checks.append(("FSHB outcome count", len(fshb) == 8, str(len(fshb))))
    checks.append(("FSHB risk directions", observed_risk == expected_risk, ";".join(sorted(observed_risk))))
    checks.append(
        (
            "FSHB protective directions",
            observed_protective == expected_protective,
            ";".join(sorted(observed_protective)),
        )
    )

    coloc = read_csv(RESULTS / "FSHB_coloc_summary_wide.csv")
    primary_pass = sum(row["passes_both_default"].upper() == "TRUE" for row in coloc)
    strict_pass = sum(row["passes_both_strict"].upper() == "TRUE" for row in coloc)
    checks.append(("FSHB primary-prior coloc passes", primary_pass == 8, str(primary_pass)))
    checks.append(("FSHB strict-prior coloc passes", strict_pass == 4, str(strict_pass)))

    credible = read_csv(RESULTS / "FSHB_coloc_credible_sets.csv")
    credible_ok = all(
        row["top_shared_rsid"] == "rs11031006"
        and int(row["credible_set_95_n"]) == 2
        and row["sentinel_in_credible_set"].upper() == "TRUE"
        for row in credible
    )
    checks.append(("FSHB credible-set consistency", credible_ok and len(credible) == 8, str(len(credible))))

    gwas_catalog = read_csv(RESULTS / "FSHB_rs11031006_gwas_catalog_associations.csv")
    checks.append(("GWAS Catalog curated associations", len(gwas_catalog) == 21, str(len(gwas_catalog))))

    recurrent_qc = read_csv(RESULTS / "recurrent_outcome_region_qc.csv")
    recurrent_ok = len(recurrent_qc) == 9 and all(
        row["qc_pass"].upper() == "TRUE" and int(row["variant_count"]) >= 50
        for row in recurrent_qc
    )
    checks.append(("Recurrent-protein outcome-region QC", recurrent_ok, str(len(recurrent_qc))))

    recurrent_scripts = [
        ROOT / "scripts" / "12_extract_recurrent_pqtl_chromosome.py",
        ROOT / "scripts" / "13_recurrent_protein_coloc.R",
        ROOT / "scripts" / "14_run_recurrent_coloc.ps1",
    ]
    checks.append(
        (
            "Recurrent-protein coloc pipeline present",
            all(path.is_file() for path in recurrent_scripts),
            str(sum(path.is_file() for path in recurrent_scripts)),
        )
    )

    recurrent_steiger = read_csv(RESULTS / "recurrent_proteins_steiger_directionality.csv")
    recurrent_steiger_ok = len(recurrent_steiger) == 9 and all(
        row["steiger_supports_protein_to_disease"].upper() == "TRUE"
        for row in recurrent_steiger
    )
    checks.append(("Recurrent-protein Steiger checks", recurrent_steiger_ok, str(len(recurrent_steiger))))

    recurrent_catalog = read_csv(RESULTS / "recurrent_sentinels_gwas_catalog_associations.csv")
    catalog_counts = {
        protein: sum(row["protein"] == protein for row in recurrent_catalog)
        for protein in ("FGF5", "RSPO3", "TFPI")
    }
    catalog_ok = catalog_counts == {"FGF5": 81, "RSPO3": 14, "TFPI": 0}
    checks.append(("Recurrent-sentinel GWAS Catalog lookup", catalog_ok, str(catalog_counts)))

    evidence_matrix = read_csv(RESULTS / "recurrent_protein_evidence_matrix.csv")
    evidence_tier_counts = {
        tier: sum(row["dual_window_coloc_status"].startswith(tier) for row in evidence_matrix)
        for tier in ("Tier 1", "Tier 2", "Tier 3")
    }
    evidence_ok = len(evidence_matrix) == 9 and evidence_tier_counts == {
        "Tier 1": 3,
        "Tier 2": 5,
        "Tier 3": 1,
    }
    checks.append(("Recurrent-protein evidence matrix", evidence_ok, str(len(evidence_matrix))))

    recurrent_coloc = []
    for protein in ("FGF5", "RSPO3", "TFPI"):
        recurrent_coloc.extend(read_csv(RESULTS / f"{protein}_coloc_summary_wide.csv"))
    recurrent_primary_pass = sum(
        row["passes_both_default"].upper() == "TRUE" for row in recurrent_coloc
    )
    recurrent_strict_pass = sum(
        row["passes_both_strict"].upper() == "TRUE" for row in recurrent_coloc
    )
    checks.append(
        (
            "Recurrent-protein primary-prior coloc passes",
            len(recurrent_coloc) == 9 and recurrent_primary_pass == 8,
            str(recurrent_primary_pass),
        )
    )
    checks.append(
        (
            "Recurrent-protein strict-prior coloc passes",
            len(recurrent_coloc) == 9 and recurrent_strict_pass == 3,
            str(recurrent_strict_pass),
        )
    )

    recurrent_credible = read_csv(RESULTS / "recurrent_coloc_credible_sets.csv")
    expected_top = {"FGF5": ("rs12509595", 1), "RSPO3": ("rs1936800", 2), "TFPI": ("rs7576066", 10)}
    recurrent_credible_ok = len(recurrent_credible) == 9 and all(
        row["top_shared_rsid"] == expected_top[row["protein"]][0]
        and int(row["credible_set_95_n"]) == expected_top[row["protein"]][1]
        and row["sentinel_in_credible_set"].upper() == "TRUE"
        for row in recurrent_credible
    )
    checks.append(("Recurrent-protein credible-set consistency", recurrent_credible_ok, str(len(recurrent_credible))))

    recurrent_figures = [
        RESULTS / "figures" / f"Figure_{protein}_outcome_regions.{extension}"
        for protein in ("FGF5", "RSPO3", "TFPI")
        for extension in ("png", "pdf")
    ]
    checks.append(
        (
            "Recurrent-protein regional figures",
            all(path.is_file() and path.stat().st_size > 0 for path in recurrent_figures),
            str(sum(path.is_file() and path.stat().st_size > 0 for path in recurrent_figures)),
        )
    )
    recurrent_coloc_figures = [
        RESULTS / "figures" / f"Figure_recurrent_proteins_colocalization.{extension}"
        for extension in ("png", "pdf")
    ]
    checks.append(
        (
            "Recurrent-protein colocalization figures",
            all(path.is_file() and path.stat().st_size > 0 for path in recurrent_coloc_figures),
            str(sum(path.is_file() and path.stat().st_size > 0 for path in recurrent_coloc_figures)),
        )
    )
    recurrent_regional_coloc_figures = [
        RESULTS / "figures" / f"Figure_{protein}_regional_colocalization.{extension}"
        for protein in ("FGF5", "RSPO3", "TFPI")
        for extension in ("png", "pdf")
    ]
    checks.append(
        (
            "Recurrent-protein posterior regional figures",
            all(path.is_file() and path.stat().st_size > 0 for path in recurrent_regional_coloc_figures),
            str(sum(path.is_file() and path.stat().st_size > 0 for path in recurrent_regional_coloc_figures)),
        )
    )

    susie = read_csv(RESULTS / "recurrent_strict_pairs_susie_coloc_summary.csv")
    susie_converged = len(susie) == 7 and all(
        row["exposure_susie_converged"].upper() == "TRUE"
        and row["outcome_susie_converged"].upper() == "TRUE"
        for row in susie
    )
    strict_susie = {
        (row["protein"], row["accession"])
        for row in susie
        if row["max_susie_coloc_pp_h4_strict"]
        and float(row["max_susie_coloc_pp_h4_strict"]) >= 0.8
    }
    primary_susie = {
        (row["protein"], row["accession"])
        for row in susie
        if row["max_susie_coloc_pp_h4"]
        and float(row["max_susie_coloc_pp_h4"]) >= 0.8
    }
    checks.append(("SuSiE model convergence", susie_converged, str(len(susie))))
    checks.append(
        (
            "SuSiE primary-prior shared signals",
            primary_susie
            == {
                ("FSHB", "GCST90454204"),
                ("FSHB", "GCST90454215"),
                ("FGF5", "GCST90454233"),
            },
            str(sorted(primary_susie)),
        )
    )
    checks.append(
        (
            "SuSiE strict-prior shared signals",
            strict_susie == {("FSHB", "GCST90454215")},
            str(sorted(strict_susie)),
        )
    )

    ld_qc_files = list(
        (ROOT / "data" / "raw" / "ld_reference" / "1000g_highcov_eur_unrelated").glob("*_ld_qc.csv")
    )
    checks.append(("1000G EUR LD reference QC", len(ld_qc_files) == 3, str(len(ld_qc_files))))

    archive = (
        ROOT
        / "data"
        / "raw"
        / "ukb_ppp"
        / "FSHB_P01225_OID30233_v1_Cardiometabolic_II.tar"
    )
    expected_hash = "44BC6F4793B113BCF5F2B208AD600CE48185EE3C971DC1EC951C01247A561F11"
    observed_hash = sha256(archive)
    checks.append(("FSHB Synapse archive SHA256", observed_hash == expected_hash, observed_hash))

    recurrent_archive_hashes = {
        "FGF5_P12034_OID20490_v1_Inflammation.tar": "E3C6BC86FD21B028E4D71AF0EF9747159C2578A3F2DB96102304C82F5C507FFA",
        "RSPO3_Q9BXY4_OID21415_v1_Oncology.tar": "99C086836A31CF7D324C6DA11D3F38A9F55DE7179DC19EF12828BD63CD197486",
        "TFPI_P10646_OID20388_v1_Cardiometabolic.tar": "BF4197E84206A453D2947DADD2C746CD1759EDFD012C3CA872B4802173243140",
    }
    for name, expected in recurrent_archive_hashes.items():
        observed = sha256(ROOT / "data" / "raw" / "ukb_ppp" / name)
        checks.append((f"{name.split('_', 1)[0]} Synapse archive SHA256", observed == expected, observed))

    corrected_temp = list(ROOT.rglob("*.corrected"))
    uncompressed_regions = list(
        (ROOT / "data" / "derived" / "outcome_regions" / "FSHB").glob("*_FSHB_500kb.tsv")
    )
    checks.append(("No corrected temporary files", not corrected_temp, str(len(corrected_temp))))
    checks.append(("No uncompressed FSHB outcome regions", not uncompressed_regions, str(len(uncompressed_regions))))
    validation_copies = list(RESULTS.glob("FSHB_generic_validation*"))
    checks.append(("No coloc regression-test copies", not validation_copies, str(len(validation_copies))))

    failed = [name for name, passed, _ in checks if not passed]
    lines = [
        "# Final analysis validation",
        "",
        "| Check | Status | Observed |",
        "|---|---|---|",
    ]
    for name, passed, observed in checks:
        lines.append(f"| {name} | {'PASS' if passed else 'FAIL'} | {observed} |")
    lines.extend(
        [
            "",
            f"Overall status: {'PASS' if not failed else 'FAIL'}.",
            "",
        ]
    )
    report = RESULTS / "final_validation_report.md"
    report.write_text("\n".join(lines), encoding="utf-8")
    if failed:
        raise SystemExit("Validation failed: " + ", ".join(failed))
    print(f"checks={len(checks)}; status=PASS; report={report}")


if __name__ == "__main__":
    main()
