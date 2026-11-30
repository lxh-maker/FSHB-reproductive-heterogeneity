from __future__ import annotations

import gzip
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "analysis_cache" / "review5"
REG = OUT / "infertility_regions"
OUT.mkdir(parents=True, exist_ok=True)


def bh(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, float)
    order = np.argsort(p)
    q = np.empty(len(p), float)
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    q[order] = np.minimum(ranked, 1)
    return q


def pairwise(a: pd.Series, b: pd.Series, rho: float = 0.0) -> dict:
    diff = float(a.beta - b.beta)
    se = math.sqrt(max(1e-15, a.standard_error**2 + b.standard_error**2 - 2 * rho * a.standard_error * b.standard_error))
    z = diff / se
    return {"difference": diff, "SE": se, "Z": z, "P": float(2 * stats.norm.sf(abs(z))), "rho_assumed": rho}


def lbf(beta: np.ndarray, se: np.ndarray, prior_sd: float) -> np.ndarray:
    v = np.asarray(se, float) ** 2
    z = np.asarray(beta, float) / np.asarray(se, float)
    w = prior_sd**2
    r = w / (v + w)
    return 0.5 * (np.log1p(-r) + r * z**2)


def logsumexp(x: np.ndarray) -> float:
    m = float(np.max(x))
    return m + math.log(float(np.exp(x - m).sum()))


def coloc_abf(beta1, se1, beta2, se2, p1=1e-4, p2=1e-4, p12=1e-5):
    l1 = lbf(beta1, se1, 0.15)
    l2 = lbf(beta2, se2, 0.20)
    lsum1 = logsumexp(l1)
    lsum2 = logsumexp(l2)
    lprod = l1 + l2
    lsumprod = logsumexp(lprod)
    # H3 is all distinct-variant pairs: sum1*sum2 - sum_same.
    prod_all = math.exp(lsum1 + lsum2)
    prod_same = math.exp(lsumprod)
    distinct = max(prod_all - prod_same, np.finfo(float).tiny)
    logw = np.array([
        0.0,
        math.log(p1) + lsum1,
        math.log(p2) + lsum2,
        math.log(p1) + math.log(p2) + math.log(distinct),
        math.log(p12) + lsumprod,
    ])
    den = logsumexp(logw)
    pp = np.exp(logw - den)
    post_variant = np.exp(lprod - lsumprod)
    return pp, post_variant


# ---------------------------------------------------------------------------
# Clinical infertility subtypes, aligned to rs11031006-A.
# ---------------------------------------------------------------------------
sent = pd.read_csv(REG / "infertility_subtypes_FSHB_sentinels_source_orientation.csv")
sent = sent[sent.rsid.eq("rs11031006")].copy()
sent["OR_per_A"] = np.exp(sent.beta)
sent["CI_lower"] = np.exp(sent.beta - 1.96 * sent.standard_error)
sent["CI_upper"] = np.exp(sent.beta + 1.96 * sent.standard_error)
sent["FDR_5_subtypes"] = bh(sent.p_value.to_numpy(float))
sent["genome_build"] = "GRCh38"
sent["coordinate"] = "11:30204981"
sent["evidence_role"] = "clinical subtype decomposition; cohorts partly overlap discovery resources"
sent.to_csv(OUT / "clinical_infertility_subtypes_rs11031006_A.csv", index=False)

by_id = sent.set_index("study_accession")
comparisons = []
for label, other in [
    ("anovulatory minus anatomical", "GCST90483464"),
    ("anovulatory minus all-cause", "GCST90483463"),
    ("anovulatory minus idiopathic-exclusion", "GCST90483466"),
    ("anovulatory minus idiopathic-EHR", "GCST90483467"),
]:
    for rho in [-0.5, 0.0, 0.25, 0.5]:
        r = pairwise(by_id.loc["GCST90483465"], by_id.loc[other], rho)
        r.update(comparison=label, covariance_note="rho is a sensitivity parameter because cross-GWAS sampling covariance is unavailable")
        comparisons.append(r)
pd.DataFrame(comparisons).to_csv(OUT / "clinical_infertility_subtype_pairwise_heterogeneity.csv", index=False)

# Cochran Q across the five subtype estimates is descriptive because samples overlap.
w = 1 / sent.standard_error.to_numpy(float) ** 2
fixed = float(np.sum(w * sent.beta) / np.sum(w))
q = float(np.sum(w * (sent.beta - fixed) ** 2))
global_het = {
    "k": len(sent), "fixed_mean": fixed, "Q": q, "df": len(sent)-1,
    "P": float(stats.chi2.sf(q, len(sent)-1)),
    "note": "descriptive independence approximation; subtype GWAS share participants",
}
(OUT / "clinical_infertility_subtype_heterogeneity.json").write_text(json.dumps(global_het, indent=2), encoding="utf-8")

# ---------------------------------------------------------------------------
# Regional single-signal coloc.abf with prior sensitivity.
# ---------------------------------------------------------------------------
pq = pd.read_csv(ROOT / "analysis_cache" / "FSHB_pqtl_gene_500kb.tsv.gz", sep="\t")
pq["allele_key"] = pq.apply(lambda x: ":".join(sorted([str(x.ALLELE0), str(x.ALLELE1)])), axis=1)
pq = pq[(pq.INFO >= 0.8) & (pq.A1FREQ.between(0.01, 0.99)) & pq.SE.gt(0)].copy()
pq["join_key"] = pq.GENPOS.astype(str) + ":" + pq.allele_key

coloc_rows = []
variant_rows = []
for accession, phenotype in zip(sent.study_accession, sent.phenotype):
    d = pd.read_csv(REG / f"{accession}_FSHB_GRCh38.tsv", sep="\t")
    d["allele_key"] = d.apply(lambda x: ":".join(sorted([str(x.effect_allele), str(x.other_allele)])), axis=1)
    d = d[d.effect_allele_frequency.between(0.01, 0.99) & d.standard_error.gt(0)].copy()
    d["join_key"] = d.base_pair_location.astype(str) + ":" + d.allele_key
    m = pq.merge(d, on="join_key", suffixes=("_protein", "_disease"))
    m = m.drop_duplicates("join_key")
    for p12 in [1e-6, 1e-5, 1e-4]:
        pp, post = coloc_abf(m.BETA, m.SE, m.beta, m.standard_error, p12=p12)
        top = int(np.argmax(post))
        coloc_rows.append({
            "study_accession": accession, "phenotype": phenotype, "n_variants": len(m),
            "p1": 1e-4, "p2": 1e-4, "p12": p12,
            "PP_H0": pp[0], "PP_H1": pp[1], "PP_H2": pp[2], "PP_H3": pp[3], "PP_H4": pp[4],
            "top_shared_variant": m.iloc[top].join_key,
            "top_shared_variant_posterior_given_H4": post[top],
            "method": "single-signal coloc.abf; clinical subtype analysis",
        })
        if p12 == 1e-5:
            tmp = m[["join_key", "GENPOS", "BETA", "SE", "beta", "standard_error", "p_value_disease"]].copy()
            tmp["shared_variant_posterior_given_H4"] = post
            tmp["study_accession"] = accession
            tmp["phenotype"] = phenotype
            variant_rows.append(tmp.sort_values("shared_variant_posterior_given_H4", ascending=False).head(20))
pd.DataFrame(coloc_rows).to_csv(OUT / "clinical_infertility_subtype_coloc_prior_sensitivity.csv", index=False)
pd.concat(variant_rows, ignore_index=True).to_csv(OUT / "clinical_infertility_subtype_coloc_top_variants.csv", index=False)

# ---------------------------------------------------------------------------
# Chinese PCOS allele audit and cross-ancestry heterogeneity.
# ---------------------------------------------------------------------------
chn_file = ROOT / "analysis_cache" / "independent_direction" / "OMIX010148-02_PCOS_CHN.gz"
hit = None
with gzip.open(chn_file, "rt") as fh:
    header = next(fh).rstrip().split("\t")
    for line in fh:
        if line.startswith("11_30226528\t"):
            hit = dict(zip(header, line.rstrip().split("\t")))
            break
if hit is None:
    raise RuntimeError("Chinese rs11031006 row not found")

or_g = float(hit["OR"])
se_g = float(hit["SE"])
p_g = float(hit["P"])
beta_g = math.log(or_g)
beta_a = -beta_g
audit = pd.DataFrame([{
    "study": "Zhao2025 Chinese-only four-cohort meta-analysis",
    "source_file": chn_file.name,
    "source_file_sha256": hashlib.sha256(chn_file.read_bytes()).hexdigest(),
    "genome_build": "GRCh37/hg19 coordinate convention (11:30226528 matches rs11031006); public file header does not explicitly name the build",
    "chromosome": 11, "position": 30226528, "rsid": "rs11031006",
    "source_effect_allele": "G", "source_other_allele": "A",
    "source_OR_G": or_g, "source_beta_G_logOR": beta_g, "source_SE": se_g, "source_P": p_g,
    "presentation_effect_allele": "A", "presentation_other_allele": "G",
    "transform": "beta_A=-beta_G; OR_A=exp(beta_A)=1/OR_G; SE unchanged; P unchanged",
    "beta_A_logOR": beta_a, "OR_A": math.exp(beta_a),
    "CI_lower_A": math.exp(beta_a - 1.96 * se_g), "CI_upper_A": math.exp(beta_a + 1.96 * se_g),
    "EAF_or_MAF": "not released in the public CHN summary file",
    "imputation_INFO": "not released in the public CHN summary file",
    "cases": 12419, "controls": 34235,
    "cohorts": "ASA 7891/12001; CHB 2406/4863; ASI 1362/10501; SNP6 760/6870",
    "cohort_specific_rs11031006_direction": "not released in Supplementary Tables or Figure 1 source data; cannot verify separately",
    "interpretation": "strong cross-ancestry directional replication; not pooled with European or Korean effects",
}])
audit.to_csv(OUT / "Chinese_PCOS_rs11031006_allele_and_source_audit.csv", index=False)

cross = pd.DataFrame([
    ["Day2015 deduplicated European", math.log(1.16), (math.log(1.22)-math.log(1.11))/(2*1.96), "published rounded 95% CI"],
    ["Zhao2025 Chinese-only", beta_a, se_g, "public full-summary row"],
    ["Korean2020", math.log(1.37), (math.log(1.83)-math.log(1.02))/(2*1.96), "published rounded 95% CI"],
], columns=["study", "beta_A", "SE", "precision_source"])
w = 1 / cross.SE**2
mu = float(np.sum(w * cross.beta_A) / np.sum(w))
q = float(np.sum(w * (cross.beta_A - mu)**2))
df = len(cross)-1
cross["OR_A"] = np.exp(cross.beta_A)
cross["CI_lower"] = np.exp(cross.beta_A - 1.96*cross.SE)
cross["CI_upper"] = np.exp(cross.beta_A + 1.96*cross.SE)
cross["heterogeneity_Q_all"] = q
cross["heterogeneity_df_all"] = df
cross["heterogeneity_P_all"] = stats.chi2.sf(q, df)
cross["I2_all_percent"] = max(0.0, (q-df)/q)*100 if q > 0 else 0
cross["pooled_effect_reported"] = False
cross.to_csv(OUT / "PCOS_cross_ancestry_heterogeneity_no_pooling.csv", index=False)

pair = []
for i in range(len(cross)):
    for j in range(i+1, len(cross)):
        diff = cross.loc[i, "beta_A"] - cross.loc[j, "beta_A"]
        sed = math.sqrt(cross.loc[i, "SE"]**2 + cross.loc[j, "SE"]**2)
        pair.append({"study_1": cross.loc[i,"study"], "study_2": cross.loc[j,"study"], "logOR_difference": diff, "SE": sed, "Z": diff/sed, "P": 2*stats.norm.sf(abs(diff/sed))})
pd.DataFrame(pair).to_csv(OUT / "PCOS_cross_ancestry_pairwise_effect_differences.csv", index=False)

summary = {
    "infertility_global_heterogeneity": global_het,
    "anovulatory_vs_anatomical_independence": next(
        x for x in comparisons
        if x["comparison"] == "anovulatory minus anatomical" and x["rho_assumed"] == 0.0
    ),
    "chinese_pcos_per_A": audit.iloc[0].to_dict(),
    "pcos_cross_ancestry": {"Q": q, "df": df, "P": float(stats.chi2.sf(q, df)), "I2_percent": float(max(0.0, (q-df)/q)*100)},
}
(OUT / "clinical_and_pcos_audit_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
print(json.dumps(summary, indent=2, ensure_ascii=False))
