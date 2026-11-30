from __future__ import annotations

import json
import math
import gzip
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "analysis_cache" / "direction_axis_v5"
OUT.mkdir(parents=True, exist_ok=True)


def near_psd(a: np.ndarray, floor: float = 1e-8) -> np.ndarray:
    a = (a + a.T) / 2
    val, vec = np.linalg.eigh(a)
    val = np.maximum(val, floor)
    return (vec * val) @ vec.T


def gls_two_group(beta: np.ndarray, cov: np.ndarray, group: np.ndarray) -> dict:
    """GLS intercept + group contrast (group=1 minus group=0)."""
    x = np.column_stack([np.ones(len(beta)), group])
    cov = near_psd(cov)
    vi = np.linalg.pinv(cov)
    xtvix = x.T @ vi @ x
    vc = np.linalg.pinv(xtvix)
    bh = vc @ x.T @ vi @ beta
    se = np.sqrt(np.diag(vc))
    resid = beta - x @ bh
    q_within = float(resid.T @ vi @ resid)
    p_within = float(stats.chi2.sf(q_within, len(beta) - 2))
    z = float(bh[1] / se[1])
    return {
        "protective_group_mean": float(bh[0]),
        "ovulatory_minus_protective": float(bh[1]),
        "ovulatory_group_mean": float(bh.sum()),
        "contrast_se": float(se[1]),
        "contrast_z": z,
        "contrast_p": float(2 * stats.norm.sf(abs(z))),
        "within_group_Q": q_within,
        "within_group_Q_df": len(beta) - 2,
        "within_group_Q_p": p_within,
    }


def fixed_random(beta: np.ndarray, se: np.ndarray) -> dict:
    w = 1 / se**2
    fixed = float(np.sum(w * beta) / np.sum(w))
    q = float(np.sum(w * (beta - fixed) ** 2))
    df = len(beta) - 1
    c = float(np.sum(w) - np.sum(w**2) / np.sum(w))
    tau2 = max(0.0, (q - df) / c) if c > 0 else 0.0
    wr = 1 / (se**2 + tau2)
    random = float(np.sum(wr * beta) / np.sum(wr))
    random_se = float(math.sqrt(1 / np.sum(wr)))
    return {
        "k": len(beta),
        "fixed_beta": fixed,
        "fixed_se": float(math.sqrt(1 / np.sum(w))),
        "Q": q,
        "Q_df": df,
        "Q_p": float(stats.chi2.sf(q, df)) if df else np.nan,
        "tau2_DL": tau2,
        "random_beta": random,
        "random_se": random_se,
        "random_p": float(2 * stats.norm.sf(abs(random / random_se))),
    }


all33 = pd.read_csv(
    ROOT / "manuscript" / "review4" / "tables" / "FSHB_all33_per_A_with_original_ratios.csv"
)
all33["short"] = all33.outcome_trait.replace(
    {
        "Leiomyoma of uterus": "Leiomyoma",
        "Polycystic ovarian syndrome": "PCOS",
        "Endometriosis": "Endometriosis",
        "Female genital prolapse": "Prolapse",
        "Ovarian cyst including follicular corpus luteum and other cysts": "OvarianCyst",
        "Amenorrhea including primary secondary and unspecified": "Amenorrhea",
        "Oligomenorrhea including primary secondary and unspecified": "Oligomenorrhea",
        "Excessive frequent and irregular menstruation": "Bleeding",
        "Female infertility associated with anovulation": "Anovulation",
    }
)
all33.to_csv(OUT / "all_33_diseases_per_rs11031006_A.csv", index=False)

primary_names = [
    "Leiomyoma",
    "Endometriosis",
    "OvarianCyst",
    "PCOS",
    "Amenorrhea",
    "Oligomenorrhea",
]
primary = all33.set_index("short").loc[primary_names].reset_index()
primary["group"] = ["proliferative"] * 3 + ["ovulatory"] * 3

# Genomic SEM LDSC intercepts are used only as a sampling-error-correlation proxy.
# Trait order is fixed by the original eight-trait run.
order8 = [
    "Leiomyoma",
    "PCOS",
    "Endometriosis",
    "Prolapse",
    "OvarianCyst",
    "Amenorrhea",
    "Oligomenorrhea",
    "Bleeding",
]
i_raw = pd.read_csv(ROOT / "analysis_cache" / "upgrade_v3" / "genomicsem" / "I.csv", index_col=0).to_numpy(float)
i_corr = i_raw / np.sqrt(np.outer(np.diag(i_raw), np.diag(i_raw)))
i_corr = near_psd(i_corr)
idx = [order8.index(x) for x in primary_names]
se = primary.disease_SE.to_numpy(float)
beta = primary.disease_beta_A.to_numpy(float)
corr6 = i_corr[np.ix_(idx, idx)]
cov_proxy = corr6 * np.outer(se, se)
cov_ind = np.diag(se**2)
grp = (primary.group == "ovulatory").astype(int).to_numpy()

rows = []
for model, cov in [("LDSC-intercept correlation proxy", cov_proxy), ("independence sensitivity", cov_ind)]:
    r = gls_two_group(beta, cov, grp)
    r["model"] = model
    r["group_definition"] = "post-hoc: leiomyoma/endometriosis/cyst vs PCOS/amenorrhea/oligomenorrhea"
    rows.append(r)
pd.DataFrame(rows).to_csv(OUT / "primary_group_contrast_GLS.csv", index=False)

meta_rows = []
for g, d in primary.groupby("group", sort=False):
    r = fixed_random(d.disease_beta_A.to_numpy(), d.disease_SE.to_numpy())
    r.update(group=g, traits=";".join(d.short))
    meta_rows.append(r)
pd.DataFrame(meta_rows).to_csv(OUT / "grouped_random_effects_descriptive.csv", index=False)

# Leave one disease out, preserving at least two diagnoses in each group.
loo = []
for omit in primary_names:
    keep = [x for x in primary_names if x != omit]
    d = primary.set_index("short").loc[keep].reset_index()
    ids = [order8.index(x) for x in keep]
    ses = d.disease_SE.to_numpy(float)
    cov = i_corr[np.ix_(ids, ids)] * np.outer(ses, ses)
    r = gls_two_group(
        d.disease_beta_A.to_numpy(float), cov, (d.group == "ovulatory").astype(int).to_numpy()
    )
    r.update(omitted=omit, model="LDSC-intercept correlation proxy")
    loo.append(r)
pd.DataFrame(loo).to_csv(OUT / "group_contrast_leave_one_disease_out.csv", index=False)

# Extended, explicitly secondary direction spectrum. The anovulation result did
# not survive the global screen, so this is not allowed to redefine discovery.
ext_names = ["Leiomyoma", "Endometriosis", "OvarianCyst", "Bleeding", "PCOS", "Amenorrhea", "Oligomenorrhea", "Anovulation"]
ext = all33.set_index("short").loc[ext_names].reset_index()
ext["group"] = ["proliferative_or_bleeding"] * 4 + ["ovulatory"] * 4
ext.to_csv(OUT / "extended_direction_spectrum_per_A.csv", index=False)
ext_res = gls_two_group(
    ext.disease_beta_A.to_numpy(float),
    np.diag(ext.disease_SE.to_numpy(float) ** 2),
    (ext.group == "ovulatory").astype(int).to_numpy(),
)
ext_res.update(model="independence-only secondary sensitivity", note="includes anovulation, which failed global FDR")
pd.DataFrame([ext_res]).to_csv(OUT / "extended_group_contrast_secondary.csv", index=False)

# Published independent PCOS evidence. Rounded confidence intervals are retained.
pcos = pd.DataFrame(
    [
        ["Day2015 23andMe", "European", "rs11031006", "A", 1.11, 1.05, 1.18, 2.9e-4, 5184, 82759, "self-reported PCOS", "independent source", "10.1038/ncomms9464"],
        ["Day2015 Rotterdam follow-up", "European", "rs11031006", "A", 1.25, 1.14, 1.37, 4.4e-6, 1875, np.nan, "Rotterdam criteria; includes deCODE", "overlaps NIH arm at deCODE", "10.1038/ncomms9464"],
        ["Day2015 NIH follow-up", "European", "rs11031006", "A", 1.29, 1.11, 1.52, 1.4e-3, 861, np.nan, "NIH criteria; includes deCODE", "overlaps Rotterdam arm at deCODE", "10.1038/ncomms9464"],
        ["Day2015 deduplicated combined", "European", "rs11031006", "A", 1.16, 1.11, 1.22, 1.3e-9, 7229, 181645, "self-report plus clinical criteria", "core external comparison; no EstBB/FinnGen/UKB", "10.1038/ncomms9464"],
        ["Day2018 clinical meta-analysis", "European", "rs11031006", "A", math.exp(0.1585), math.exp(0.1585-1.96*0.0223), math.exp(0.1585+1.96*0.0223), 1.062e-12, 10074, 103164, "mixed NIH/Rotterdam/self-report source meta-analysis", "partly overlapping: includes EGCUT/EstBB and Day2015 cohorts", "10.1371/journal.pgen.1007813"],
        ["Korean2020", "Korean", "rs11031006", "A", 1.37, 1.02, 1.83, 3.31e-2, 883, 927, "ESHRE/Rotterdam-style clinical criteria", "independent; nominal only and not significant after 12-variant correction", "10.1038/s41598-020-66633-2"],
    ],
    columns=["study", "ancestry", "rsid", "effect_allele", "OR", "CI_lower", "CI_upper", "P", "cases", "controls", "diagnostic_definition", "independence", "DOI"],
)

# Independent 2025 Chinese-only meta-analysis. Its public file reports G as A1
# at rs11031006, so the reciprocal OR is the per-A estimate used everywhere else.
chn_path = ROOT / "analysis_cache" / "independent_direction" / "OMIX010148-02_PCOS_CHN.gz"
if chn_path.exists() and chn_path.stat().st_size > 80_000_000:
    chn = None
    with gzip.open(chn_path, "rt") as handle:
        header = next(handle).rstrip("\n").split("\t")
        for line in handle:
            if line.startswith("11_30226528\t"):
                chn = dict(zip(header, line.rstrip("\n").split("\t")))
                break
    if chn is not None:
        or_g, se_g, p_g = float(chn["OR"]), float(chn["SE"]), float(chn["P"])
        beta_a = -math.log(or_g)
        pcos.loc[len(pcos)] = [
            "Zhao2025 Chinese-only meta-analysis", "Chinese", "rs11031006", "A",
            math.exp(beta_a), math.exp(beta_a - 1.96 * se_g), math.exp(beta_a + 1.96 * se_g), p_g,
            12419, 34235,
            "four Chinese cohorts; cohort-specific ascertainment in the source study",
            "independent of EstBB/FinnGen/UKB/BBJ; public full-summary lookup",
            "10.1038/s41588-025-02393-x",
        ]
pcos.to_csv(OUT / "PCOS_external_evidence_per_A.csv", index=False)

# Diagnostic-criteria contrast. The two follow-up arms share deCODE; vary their
# log-OR correlation rather than pretending they are independent studies.
rot = pcos.loc[pcos.study == "Day2015 Rotterdam follow-up"].iloc[0]
nih = pcos.loc[pcos.study == "Day2015 NIH follow-up"].iloc[0]
def ci_se(row):
    return (math.log(row.CI_upper) - math.log(row.CI_lower)) / (2 * 1.96)
s1, s2 = ci_se(rot), ci_se(nih)
diag = []
for rho in [0, 0.25, 0.5, 0.75, 0.9]:
    diff = math.log(rot.OR) - math.log(nih.OR)
    sed = math.sqrt(max(1e-12, s1*s1 + s2*s2 - 2*rho*s1*s2))
    z = diff / sed
    diag.append({"rho_logOR_assumed":rho,"Rotterdam_minus_NIH_logOR":diff,"SE":sed,"Z":z,"P":2*stats.norm.sf(abs(z)),"interpretation":"overlap sensitivity; not an independent-arm meta-analysis"})
pd.DataFrame(diag).to_csv(OUT / "PCOS_diagnostic_criteria_overlap_sensitivity.csv", index=False)

# Disease-level external contrast: Day2015 PCOS versus two BBJ diagnoses.
bbj = pd.read_csv(ROOT / "analysis_cache" / "upgrade_v3" / "results" / "BBJ_independent_sentinel_validation.csv")
bbj = bbj.query("rsid == 'rs11031006'").copy()
extrows = []
day = pcos.loc[pcos.study == "Day2015 deduplicated combined"].iloc[0]
day_beta, day_se = math.log(day.OR), ci_se(day)
for trait_key, source_label in [("Endometriosis", "Endometriosis"), ("Leiomyoma", "Uterine fibroid")]:
    hit = bbj[bbj.phenostring.str.contains(source_label, case=False, na=False)].iloc[0]
    # Source beta/SE in this file are already aligned to A.
    diff = day_beta - float(hit.beta)
    sed = math.sqrt(day_se**2 + float(hit.sebeta)**2)
    z = diff / sed
    extrows.append({"comparison":f"Day2015 PCOS minus BBJ {trait_key}","difference_logOR":diff,"SE":sed,"Z":z,"P":2*stats.norm.sf(abs(z)),"assumption":"independent source cohorts; rounded published estimates"})
pd.DataFrame(extrows).to_csv(OUT / "external_opposite_direction_contrasts.csv", index=False)

# Second-tier later-release FinnGen phenotypes. R12 overlaps the R7 discovery
# source and therefore cannot be called independent replication.
phe = pd.read_csv(ROOT / "analysis_cache" / "upgrade_v3" / "results" / "finngen_r12_full_phewas.csv")
keys = ["N14_AMENORRHEAPRIM", "N14_OLIGOMEN", "N14_FIANOV"]
second = phe[(phe.rsid == "rs11031006") & phe.phenocode.isin(keys)].copy()
second["evidence_tier"] = "later-release biobank support; partly overlapping with FinnGen R7 discovery"
second.to_csv(OUT / "tier2_amenorrhea_oligomenorrhea_anovulation.csv", index=False)

# Quantitative/pathway triangulation. Effects are deliberately not converted to
# disease odds ratios or pooled across incompatible scales.
tri = pd.DataFrame(
    [
        ["FSH", "Day2015 deCODE women", "A", -0.089, np.nan, 9.2e-10, 15586, "SD", "independent of EstBB/FinnGen disease GWAS; hormone source shares deCODE with Day PCOS follow-up"],
        ["LH", "Day2015 deCODE women", "A", 0.115, np.nan, 3.6e-15, 17469, "SD", "same caveat"],
        ["LH/FSH ratio", "Day2015 deCODE women", "A", 0.272, np.nan, 5.94e-68, 14310, "SD", "same caveat"],
        ["Menstrual cycle length", "UK Biobank", "A", 0.16, 0.01, 1.1e-38, np.nan, "SD of binned cycle length", "reverse of reported G effect; UKB overlaps UKB-PPP"],
        ["Menstrual cycle length", "EGCUT", "A", 0.06, 0.02, 6.6e-4, np.nan, "SD of binned cycle length", "reverse of reported G effect; EGCUT/EstBB provenance may overlap"],
        ["Free testosterone in PCOS", "Korean2020", "A carrier", np.nan, np.nan, 1.94e-3, 862, "geometric mean comparison", "case-only genotype contrast; no additive beta reported"],
        ["LH in PCOS", "Korean2020", "A carrier", np.nan, np.nan, 1.96e-3, 520, "geometric mean comparison", "case-only genotype contrast; no additive beta reported"],
        ["Menstrual cycles/year in PCOS", "Korean2020", "A carrier", np.nan, np.nan, np.nan, 883, "genotype comparison", "reported null; exact coefficient unavailable"],
    ],
    columns=["trait", "source", "effect_allele", "beta", "SE", "P", "N", "scale", "limitation"],
)
tri.to_csv(OUT / "tier3_quantitative_triangulation.csv", index=False)

# A compact tier table drives both the mirror figure and manuscript wording.
tier = pd.DataFrame(
    [
        [1,"PCOS","Day2015 deduplicated combined",1.16,1.11,1.22,1.3e-9,"independent external disease evidence"],
        [1,"PCOS","Korean2020",1.37,1.02,1.83,3.31e-2,"independent cross-ancestry, nominal direction support"],
        [1,"Endometriosis","BBJ-only",math.exp(-0.31),math.exp(-0.31-1.96*0.11),math.exp(-0.31+1.96*0.11),0.0065,"independent external disease evidence"],
        [1,"Leiomyoma","BBJ-only",math.exp(-0.20),math.exp(-0.20-1.96*0.045),math.exp(-0.20+1.96*0.045),9.3e-6,"independent external disease evidence"],
    ],
    columns=["tier","trait","source","OR_A","CI_lower","CI_upper","P","interpretation"],
)
if (pcos.study == "Zhao2025 Chinese-only meta-analysis").any():
    z25 = pcos.loc[pcos.study == "Zhao2025 Chinese-only meta-analysis"].iloc[0]
    tier.loc[len(tier)] = [1, "PCOS", z25.study, z25.OR, z25.CI_lower, z25.CI_upper, z25.P, "independent Chinese-only external disease evidence"]
tier.to_csv(OUT / "tier1_external_disease_evidence.csv", index=False)

summary = {
    "primary_group_contrast": rows,
    "extended_secondary_contrast": ext_res,
    "important_caveats": [
        "Primary disease groups were chosen after inspecting effect signs and are exploratory.",
        "The LDSC intercept matrix is a sampling-error correlation proxy, not a participant-level overlap matrix.",
        "Random-effects summaries compare heterogeneous diagnoses and are descriptive, not a common clinical odds ratio.",
        "FinnGen R12 menstrual phenotypes partly overlap the R7 discovery source.",
        "Korean2020 is nominal direction support and not significant after correcting its 12-variant panel.",
    ],
}
(OUT / "direction_axis_analysis_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
print(json.dumps(summary, indent=2, ensure_ascii=False))
