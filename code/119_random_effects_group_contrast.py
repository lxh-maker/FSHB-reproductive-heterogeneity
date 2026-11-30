from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, stats


ROOT = Path(__file__).resolve().parents[1]
IN_DIR = ROOT / "analysis_cache" / "direction_axis_v5"
OUT_DIR = ROOT / "analysis_cache" / "review5"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def near_psd(a: np.ndarray, floor: float = 1e-10) -> np.ndarray:
    a = (a + a.T) / 2
    val, vec = np.linalg.eigh(a)
    val = np.maximum(val, floor)
    return (vec * val) @ vec.T


def reml_meta_regression(y: np.ndarray, v: np.ndarray, group: np.ndarray) -> dict:
    """Two-group REML meta-regression with ordinary and modified KH inference.

    The random component is a diagnosis-level N(0, tau2) deviation.  `v` may be
    diagonal or a sampling-covariance proxy.  The coefficient is group 1 minus
    group 0.  With only six diagnoses, modified KH (max(q, 1)) is designated
    primary to avoid an anti-conservative scale estimate.
    """
    y = np.asarray(y, float)
    v = near_psd(np.asarray(v, float))
    x = np.column_stack([np.ones(len(y)), np.asarray(group, float)])
    k, p = x.shape

    def fit_tau(tau2: float):
        vt = near_psd(v + np.eye(k) * tau2)
        w = np.linalg.pinv(vt)
        xtwx = x.T @ w @ x
        covb = np.linalg.pinv(xtwx)
        beta = covb @ x.T @ w @ y
        resid = y - x @ beta
        sign1, logdet1 = np.linalg.slogdet(vt)
        sign2, logdet2 = np.linalg.slogdet(xtwx)
        if sign1 <= 0 or sign2 <= 0:
            return np.inf, None
        reml_nll = 0.5 * (logdet1 + logdet2 + float(resid.T @ w @ resid))
        return reml_nll, (vt, w, covb, beta, resid)

    diag = np.diag(v)
    upper = max(float(np.var(y, ddof=1) * 20), float(np.max(diag) * 100), 0.1)
    opt = optimize.minimize_scalar(
        lambda t: fit_tau(float(t))[0], bounds=(0.0, upper), method="bounded",
        options={"xatol": 1e-14},
    )
    tau2 = max(0.0, float(opt.x))
    _, fitted = fit_tau(tau2)
    vt, w, covb, beta, resid = fitted
    qe = float(resid.T @ w @ resid)
    df = k - p
    kh_scale = qe / df
    modified_scale = max(1.0, kh_scale)
    se_model = float(np.sqrt(covb[1, 1]))
    se_kh = float(np.sqrt(covb[1, 1] * kh_scale))
    se_mkh = float(np.sqrt(covb[1, 1] * modified_scale))
    contrast = float(beta[1])
    q_between = float((contrast / se_model) ** 2)

    return {
        "k": k,
        "p": p,
        "df_KH": df,
        "group0_mean": float(beta[0]),
        "group1_mean": float(beta[0] + beta[1]),
        "group1_minus_group0": contrast,
        "tau2_REML": tau2,
        "tau_REML": float(np.sqrt(tau2)),
        "Q_residual": qe,
        "Q_residual_df": df,
        "Q_residual_p_chisq": float(stats.chi2.sf(qe, df)),
        "Q_between": q_between,
        "Q_between_df": 1,
        "Q_between_p_chisq": float(stats.chi2.sf(q_between, 1)),
        "SE_model_based": se_model,
        "P_model_based_normal": float(2 * stats.norm.sf(abs(contrast / se_model))),
        "KH_scale": kh_scale,
        "SE_KH": se_kh,
        "t_KH": float(contrast / se_kh),
        "P_KH_t": float(2 * stats.t.sf(abs(contrast / se_kh), df)),
        "modified_KH_scale": modified_scale,
        "SE_modified_KH": se_mkh,
        "t_modified_KH": float(contrast / se_mkh),
        "P_modified_KH_t": float(2 * stats.t.sf(abs(contrast / se_mkh), df)),
        "REML_converged": bool(opt.success),
    }


all33 = pd.read_csv(
    ROOT / "manuscript" / "review4" / "tables" / "FSHB_all33_per_A_with_original_ratios.csv"
)
all33["short"] = all33.outcome_trait.replace(
    {
        "Leiomyoma of uterus": "Leiomyoma",
        "Polycystic ovarian syndrome": "PCOS",
        "Endometriosis": "Endometriosis",
        "Ovarian cyst including follicular corpus luteum and other cysts": "OvarianCyst",
        "Amenorrhea including primary secondary and unspecified": "Amenorrhea",
        "Oligomenorrhea including primary secondary and unspecified": "Oligomenorrhea",
    }
)
names = ["Leiomyoma", "Endometriosis", "OvarianCyst", "PCOS", "Amenorrhea", "Oligomenorrhea"]
d = all33.set_index("short").loc[names].reset_index()
d["group"] = ["proliferative"] * 3 + ["ovulatory_or_absence"] * 3
y = d.disease_beta_A.to_numpy(float)
se = d.disease_SE.to_numpy(float)
g = (d.group == "ovulatory_or_absence").astype(int).to_numpy()

order8 = ["Leiomyoma", "PCOS", "Endometriosis", "Prolapse", "OvarianCyst", "Amenorrhea", "Oligomenorrhea", "Bleeding"]
i_raw = pd.read_csv(ROOT / "analysis_cache" / "upgrade_v3" / "genomicsem" / "I.csv", index_col=0).to_numpy(float)
i_corr = i_raw / np.sqrt(np.outer(np.diag(i_raw), np.diag(i_raw)))
i_corr = near_psd(i_corr)
idx = [order8.index(x) for x in names]
v_proxy = i_corr[np.ix_(idx, idx)] * np.outer(se, se)
v_ind = np.diag(se**2)

rows = []
for label, v in [
    ("LDSC-intercept sampling-correlation proxy", v_proxy),
    ("independence sensitivity", v_ind),
]:
    r = reml_meta_regression(y, v, g)
    r["model"] = label
    r["primary_inference"] = "modified Knapp-Hartung t with df=k-p"
    rows.append(r)
pd.DataFrame(rows).to_csv(OUT_DIR / "random_effects_group_meta_regression.csv", index=False)

loo = []
for omit in names:
    keep = [j for j, x in enumerate(names) if x != omit]
    r = reml_meta_regression(y[keep], v_proxy[np.ix_(keep, keep)], g[keep])
    r["omitted"] = omit
    loo.append(r)
pd.DataFrame(loo).to_csv(OUT_DIR / "random_effects_group_meta_regression_LOO.csv", index=False)

d.to_csv(OUT_DIR / "random_effects_group_input.csv", index=False)
np.savetxt(OUT_DIR / "random_effects_sampling_covariance_proxy.csv", v_proxy, delimiter=",")

summary = {
    "primary": rows[0],
    "independence_sensitivity": rows[1],
    "leave_one_diagnosis_out": loo,
    "interpretation": (
        "The disease grouping was defined after inspection and is exploratory. "
        "Modified Knapp-Hartung is primary because only six diagnoses contribute. "
        "The fixed-effect GLS is retained only as a sensitivity analysis."
    ),
}
(OUT_DIR / "random_effects_group_meta_regression.json").write_text(
    json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
)
print(json.dumps(summary, indent=2, ensure_ascii=False))
