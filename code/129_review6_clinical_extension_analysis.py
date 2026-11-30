from __future__ import annotations

import math
from pathlib import Path

import pandas as pd
from scipy.stats import chi2, norm


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "analysis_cache" / "review6" / "clinical_extension"
TABLES = ROOT / "manuscript" / "review6" / "tables"
TABLES.mkdir(parents=True, exist_ok=True)


def se_from_ci(or_value: float, low: float, high: float) -> float:
    return (math.log(high) - math.log(low)) / (2 * 1.96)


def or_row(stratum: str, or_value: float, low: float, high: float, p: float | None = None) -> dict:
    beta = math.log(or_value)
    se = se_from_ci(or_value, low, high)
    if p is None:
        p = 2 * norm.sf(abs(beta / se))
    return {
        "stratum": stratum,
        "aligned_allele": "rs11031006-A / rs11031005-C proxy",
        "beta_log_or": beta,
        "se_derived_from_displayed_ci": se,
        "or": or_value,
        "ci_low": low,
        "ci_high": high,
        "p": p,
    }


def diagnostic_criteria() -> pd.DataFrame:
    rows = [
        or_row("NIH", 1.29, 1.19, 1.38),
        or_row("Non-NIH Rotterdam", 1.22, 1.10, 1.33),
        or_row("Clinical: NIH plus Rotterdam", 1.26, 1.19, 1.33),
        or_row("Self-reported", 1.11, 1.06, 1.17),
        or_row("Combined", 1.17, 1.13, 1.22),
    ]
    df = pd.DataFrame(rows)
    df["source"] = "Day et al. 2018 Figure 2"
    df["note"] = "Effects shown in the source for rs11031005-C, the phase-aligned proxy; beta/SE reconstructed from displayed OR and CI."
    df.to_csv(TABLES / "S31_pcos_diagnostic_criteria_effects.csv", index=False)

    exact = pd.DataFrame([{
        "variant": "rs11031005",
        "source_reference_allele": "T",
        "source_other_allele": "C",
        "aligned_proxy_allele": "C",
        "aligned_pooled_beta": 0.153631,
        "aligned_pooled_se": 0.022910,
        "Cochran_Q": 7.197922,
        "df": 2,
        "p_Q": 0.027352,
        "I2": 0.722142,
        "multiple_test_threshold": 0.05 / 14,
        "passes_14_locus_threshold": False,
        "source": "Day et al. 2018 Supplementary Table 3",
    }])
    exact.to_csv(TABLES / "S32_pcos_diagnostic_heterogeneity.csv", index=False)
    return df


def bmi_and_adjustment() -> None:
    for filename, target in [
        ("burns2024_bmi_aligned_effects.csv", "S33_pcos_bmi_stratified_effects.csv"),
        ("burns2024_bmi_direct_contrasts.csv", "S34_pcos_bmi_direct_contrasts.csv"),
        ("burns2024_bmi_heterogeneity.csv", "S35_pcos_bmi_heterogeneity.csv"),
    ]:
        pd.read_csv(OUT / filename).to_csv(TABLES / target, index=False)

    age_beta = 0.1765
    age_se = 0.0192
    bmi_beta = 0.176827
    bmi_se = 0.021515
    rows = []
    for model, beta, se, p in [
        ("Two-strata age-adjusted", age_beta, age_se, 4.312e-20),
        ("Two-strata age-and-BMI-adjusted", bmi_beta, bmi_se, 2.16e-16),
    ]:
        rows.append({
            "model": model,
            "variant": "rs11031005-C proxy aligned to rs11031006-A",
            "beta_log_or": beta,
            "se": se,
            "or": math.exp(beta),
            "ci_low": math.exp(beta - 1.96 * se),
            "ci_high": math.exp(beta + 1.96 * se),
            "p": p,
            "source": "Moolhuijsen et al. 2026 Supplementary Table 4",
        })
    pd.DataFrame(rows).to_csv(TABLES / "S36_pcos_bmi_adjusted_comparison.csv", index=False)


def life_course() -> pd.DataFrame:
    rows = [
        {
            "endpoint": "Age at natural menopause",
            "source": "Moolhuijsen et al. 2026 locus lookup",
            "variant": "rs11031005-C proxy",
            "effect_scale": "years",
            "beta_per_A_or_phase_proxy": 0.1999,
            "se": 0.0171,
            "or_or_ratio": None,
            "ci_low": 0.1999 - 1.96 * 0.0171,
            "ci_high": 0.1999 + 1.96 * 0.0171,
            "p": 2.08e-31,
            "evidence_tier": "external sentinel lookup",
        },
        {
            "endpoint": "Spontaneous dizygotic twinning: discovery",
            "source": "Mbarek et al. 2016",
            "variant": "rs11031006-A (reciprocal of published G effect)",
            "effect_scale": "odds ratio",
            "beta_per_A_or_phase_proxy": -math.log(1.41),
            "se": se_from_ci(1.41, 1.29, 1.53),
            "or_or_ratio": 1 / 1.41,
            "ci_low": 1 / 1.53,
            "ci_high": 1 / 1.29,
            "p": 1.54e-9,
            "evidence_tier": "independent external disease/trait GWAS",
        },
        {
            "endpoint": "Spontaneous dizygotic twinning: Iceland replication",
            "source": "Mbarek et al. 2016",
            "variant": "rs11031006-A (reciprocal of published G effect)",
            "effect_scale": "odds ratio",
            "beta_per_A_or_phase_proxy": -math.log(1.14),
            "se": se_from_ci(1.14, 1.06, 1.22),
            "or_or_ratio": 1 / 1.14,
            "ci_low": 1 / 1.22,
            "ci_high": 1 / 1.06,
            "p": 3e-3,
            "evidence_tier": "independent external replication",
        },
        {
            "endpoint": "Has children",
            "source": "Mbarek et al. 2016 deCODE women",
            "variant": "rs11031006-A (reciprocal of published G effect)",
            "effect_scale": "odds ratio",
            "beta_per_A_or_phase_proxy": -math.log(1.07),
            "se": se_from_ci(1.07, 0.98, 1.17),
            "or_or_ratio": 1 / 1.07,
            "ci_low": 1 / 1.17,
            "ci_high": 1 / 0.98,
            "p": 0.12,
            "evidence_tier": "external sentinel null",
        },
        {
            "endpoint": "Number of children",
            "source": "Mbarek et al. 2016 deCODE women",
            "variant": "rs11031006-A (reciprocal of published G effect)",
            "effect_scale": "multiplicative count ratio",
            "beta_per_A_or_phase_proxy": -math.log(1.014),
            "se": None,
            "or_or_ratio": 1 / 1.014,
            "ci_low": None,
            "ci_high": None,
            "p": 0.03,
            "evidence_tier": "external nominal sentinel association",
        },
        {
            "endpoint": "Age at first child",
            "source": "Mbarek et al. 2016 deCODE women",
            "variant": "rs11031006-A (sign-reversed from published G effect)",
            "effect_scale": "years",
            "beta_per_A_or_phase_proxy": 0.20,
            "se": (0.31 - 0.086) / (2 * 1.96),
            "or_or_ratio": None,
            "ci_low": 0.086,
            "ci_high": 0.31,
            "p": 5.3e-4,
            "evidence_tier": "external sentinel association",
        },
    ]

    phewas = pd.read_csv(ROOT / "manuscript" / "review5" / "tables" / "S22_finngen_r12_full_phewas.csv")
    for code, tier in [
        ("O15_TWIN_GEST", "partly overlapping biobank support"),
        ("E4_OVARFAIL", "partly overlapping nominal support"),
        ("N14_MENOPAUSOT", "partly overlapping nominal support"),
    ]:
        hit = phewas[(phewas.rsid == "rs11031006") & (phewas.phenocode == code)].iloc[0]
        se = float(hit.sebeta) if pd.notna(hit.sebeta) and str(hit.sebeta) != "" else None
        beta = float(hit.beta)
        rows.append({
            "endpoint": hit.phenostring,
            "source": "FinnGen R12 full PheWAS",
            "variant": "rs11031006-A",
            "effect_scale": "log odds",
            "beta_per_A_or_phase_proxy": beta,
            "se": se,
            "or_or_ratio": math.exp(beta),
            "ci_low": math.exp(beta - 1.96 * se) if se else None,
            "ci_high": math.exp(beta + 1.96 * se) if se else None,
            "p": float(hit.pval),
            "evidence_tier": tier,
        })
    df = pd.DataFrame(rows)
    df.to_csv(TABLES / "S37_reproductive_life_course_axis.csv", index=False)
    return df


def assisted_reproduction_gap() -> None:
    endpoints = [
        "Total exogenous FSH dose",
        "Stimulation days",
        "Oocytes retrieved",
        "Mature oocytes",
        "Low response",
        "High response",
        "Cycle cancellation",
        "Ovarian hyperstimulation syndrome",
        "Clinical pregnancy",
        "Live birth",
        "FSHB rs11031006 x FSHR rs6166 interaction",
    ]
    rows = []
    for endpoint in endpoints:
        rows.append({
            "endpoint": endpoint,
            "required_data": "individual-level genotype, treatment, outcome and covariate data",
            "public_locus_specific_data_found": False,
            "analysis_status": "not estimable from public summary data",
            "reason": "Available 2026 results concern a genome-wide PCOS PRS, not rs11031006; substituting PRS results would misattribute a locus-specific effect.",
            "planned_covariates": "age; BMI; AMH; AFC; basal FSH/LH; infertility cause; stimulation protocol",
        })
    pd.DataFrame(rows).to_csv(TABLES / "S38_assisted_reproduction_data_gap.csv", index=False)


def severity_and_medical_outcomes() -> None:
    phewas = pd.read_csv(ROOT / "manuscript" / "review5" / "tables" / "S22_finngen_r12_full_phewas.csv")
    codes = {
        "Iron deficiency anaemia secondary to chronic blood loss": "D3_ANAEMIA_IRONDEF_BLOODLOSS",
        "Iron deficiency anaemia": "D3_ANAEMIA_IRONDEF",
        "Iron deficiency": "E4_FE_DEF",
        "Medical treatment for female infertility": "RX_INFERTILITY",
    }
    rows = []
    for endpoint, code in codes.items():
        hit = phewas[(phewas.rsid == "rs11031006") & (phewas.phenocode == code)].iloc[0]
        rows.append({
            "clinical_domain": endpoint,
            "phenocode": code,
            "variant": "rs11031006-A",
            "beta": float(hit.beta),
            "se": float(hit.sebeta) if pd.notna(hit.sebeta) and str(hit.sebeta) != "" else None,
            "p": float(hit.pval),
            "FDR_global": float(hit.fdr_global),
            "n_case": int(hit.n_case),
            "n_control": int(hit.n_control),
            "interpretation": "no multiplicity-adjusted association",
        })
    unavailable = [
        "Endometriosis-related surgery",
        "Myomectomy/fibroid surgery",
        "Hysterectomy linked to the target disease",
        "Transfusion linked to menstrual bleeding",
        "Disease-specific hospitalization",
        "Disease recurrence",
    ]
    for endpoint in unavailable:
        rows.append({
            "clinical_domain": endpoint,
            "phenocode": None,
            "variant": "rs11031006-A",
            "beta": None,
            "se": None,
            "p": None,
            "FDR_global": None,
            "n_case": None,
            "n_control": None,
            "interpretation": "no directly corresponding public FinnGen R12 endpoint in the queried PheWAS inventory",
        })
    pd.DataFrame(rows).to_csv(TABLES / "S39_disease_severity_medical_outcomes.csv", index=False)


def sentinel_coloc_availability() -> None:
    rows = [
        {
            "analysis": "BMI-stratified FSHB colocalization",
            "full_regional_summary_statistics": False,
            "performed": False,
            "reason": "Burns et al. 2024 publicly reports sentinel/proxy rows but not complete BMI-stratified FSHB-region statistics.",
        },
        {
            "analysis": "diagnostic-definition-stratified FSHB colocalization",
            "full_regional_summary_statistics": False,
            "performed": False,
            "reason": "Public tables provide lead-variant strata and heterogeneity statistics, not complete NIH/Rotterdam/self-report regional statistics.",
        },
    ]
    pd.DataFrame(rows).to_csv(TABLES / "S40_clinical_stratified_coloc_availability.csv", index=False)


def main() -> None:
    diagnostic_criteria()
    bmi_and_adjustment()
    life_course()
    assisted_reproduction_gap()
    severity_and_medical_outcomes()
    sentinel_coloc_availability()
    print("Wrote S31-S40 clinical extension tables")


if __name__ == "__main__":
    main()
