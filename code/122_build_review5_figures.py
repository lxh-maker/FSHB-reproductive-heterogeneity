"""Rebuild the two revised main figures for review5."""
from pathlib import Path
import json

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch


ROOT = Path(__file__).resolve().parents[1]
P = ROOT / "manuscript" / "review5"
F = P / "figures"
R = ROOT / "analysis_cache" / "upgrade_v3" / "results"
blue, orange, green, gray, purple = "#0072B2", "#D55E00", "#009E73", "#777777", "#CC79A7"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10.5, "axes.titlesize": 11.5,
    "axes.labelsize": 10.5, "xtick.labelsize": 9.5, "ytick.labelsize": 9.5,
    "axes.spines.top": False, "axes.spines.right": False,
    "pdf.fonttype": 42, "svg.fonttype": "none",
})


def save(fig, name):
    for ext in ["png", "pdf", "svg"]:
        fig.savefig(F / f"{name}.{ext}", dpi=500 if ext == "png" else None,
                    bbox_inches="tight", facecolor="white")
    plt.close(fig)


axis_dir = ROOT / "analysis_cache" / "direction_axis_v5"
all_a = pd.read_csv(axis_dir / "all_33_diseases_per_rs11031006_A.csv")
pcos = pd.read_csv(axis_dir / "PCOS_external_evidence_per_A.csv")
tier2 = pd.read_csv(axis_dir / "tier2_amenorrhea_oligomenorrhea_anovulation.csv")
tri = pd.read_csv(axis_dir / "tier3_quantitative_triangulation.csv")
bbj = pd.read_csv(R / "BBJ_independent_sentinel_validation.csv").query("rsid=='rs11031006'")
protein = pd.read_csv(ROOT / "analysis_cache" / "results" / "fshb_ukb_ppp_independent_replication.csv").query("rsid=='rs11031006'").iloc[0]
karma = pd.read_csv(R / "KARMA_FSHB_sentinel_replication.csv").query("SNPID=='rs11031006'").iloc[0]
clinical = pd.read_csv(ROOT / "analysis_cache" / "review5" / "clinical_infertility_subtypes_rs11031006_A.csv")
meta = pd.read_csv(ROOT / "analysis_cache" / "review5" / "random_effects_group_meta_regression.csv").iloc[0]

fig = plt.figure(figsize=(8.1, 11.2), layout="constrained")
gs = fig.add_gridspec(4, 2, height_ratios=[0.74, 2.55, 1.42, 1.18])

# A: protein replication, explicitly separate platform scales.
a = fig.add_subplot(gs[0, 0])
for i, (v, se) in enumerate([(protein.discovery_beta, protein.discovery_se),
                              (protein.replication_beta, protein.replication_se)]):
    a.errorbar(v, i, xerr=1.96*se, fmt="o", color=blue, capsize=3)
a.set_yticks([0, 1], ["UKB discovery", "UKB nonoverlapping\nreplication"])
a.set_ylim(1.6, -0.6); a.axvline(0, color=gray, ls="--", lw=0.8)
a.set_xlabel("FSHB beta (UKB scale)"); a.set_title("A1  UKB protein comparison", loc="left")

b = fig.add_subplot(gs[0, 1])
b.errorbar(karma.BETA, 0, xerr=1.96*karma.SE, fmt="o", color=blue, capsize=3)
b.set_yticks([0], ["KARMA\n570 women"]); b.set_ylim(0.65, -0.65)
b.axvline(0, color=gray, ls="--", lw=0.8); b.set_xlabel("FSHB beta (KARMA scale)")
b.set_title("A2  External Olink support", loc="left")
b.text(.03, .08, "P=5.17×10⁻⁵; F=16.64", transform=b.transAxes, fontsize=9)

# B: disease mirror forest.
a = fig.add_subplot(gs[1, :])
rows = []
for trait, lab in [
    ("Endometriosis", "Endometriosis · discovery"), ("Leiomyoma", "Leiomyoma · discovery"),
    ("OvarianCyst", "Ovarian cyst · discovery"), ("PCOS", "PCOS · discovery"),
    ("Amenorrhea", "Amenorrhea · discovery"), ("Oligomenorrhea", "Oligomenorrhea · discovery"),
    ("Anovulation", "Anovulatory infertility · discovery"),
]:
    r = all_a[all_a.short.eq(trait)].iloc[0]
    rows.append((lab, r.disease_beta_A, r.disease_SE, "discovery"))
for source, lab in [
    ("Day2015 deduplicated combined", "PCOS · European 2015"),
    ("Zhao2025 Chinese-only meta-analysis", "PCOS · Chinese 2025"),
    ("Korean2020", "PCOS · Korean 2020"),
]:
    r = pcos[pcos.study.eq(source)].iloc[0]
    rows.append((lab, np.log(r.OR), (np.log(r.CI_upper)-np.log(r.CI_lower))/(2*1.96), "independent"))
for code, lab in [("Endometriosis", "Endometriosis · BBJ"), ("UF", "Leiomyoma · BBJ")]:
    r = bbj[bbj.phenocode.eq(code)].iloc[0]
    rows.append((lab, r.beta, r.sebeta, "independent"))
for code, lab in [
    ("N14_AMENORRHEAPRIM", "Amenorrhea · FinnGen R12"),
    ("N14_OLIGOMEN", "Oligomenorrhea · FinnGen R12"),
    ("N14_FIANOV", "Anovulation · FinnGen R12"),
]:
    r = tier2[tier2.phenocode.eq(code)].iloc[0]
    rows.append((lab, r.beta, r.sebeta, "later"))
cols = {"independent": blue, "discovery": green, "later": gray}
marks = {"independent": "D", "discovery": "o", "later": "s"}
for i, (lab, v, se, kind) in enumerate(rows):
    a.errorbar(v, i, xerr=1.96*se, fmt=marks[kind], color=cols[kind], capsize=2.5, markersize=5)
a.set_yticks(range(len(rows)), [x[0] for x in rows], fontsize=8.7)
a.set_ylim(len(rows)-.35, -.75); a.axvline(0, color="black", lw=.8)
a.axvspan(-.75, 0, color="#eef5fb", alpha=.55); a.axvspan(0, .75, color="#f5f2e9", alpha=.55)
a.set_xlim(-.6, .62); a.set_xlabel("Disease log odds per rs11031006-A (95% CI)")
a.set_title("B  Opposing disease axis: protection ← 0 → risk", loc="left")
a.legend(handles=[
    Line2D([0], [0], marker=marks[k], color="none", markerfacecolor=cols[k], markeredgecolor=cols[k],
           label={"independent":"Independent external", "discovery":"EstBB–FinnGen discovery", "later":"Later-release/partly overlapping"}[k])
    for k in ["independent", "discovery", "later"]
], loc="lower right", fontsize=8.3, frameon=False)
a.text(.99, .30,
       f"Exploratory random-effects meta-regression\nΔ={meta.group1_minus_group0:.3f}; τ²={meta.tau2_REML:.4f}\nmodified KH P={meta.P_modified_KH_t:.3g}",
       ha="right", va="center", transform=a.transAxes, fontsize=8.6,
       bbox=dict(boxstyle="round,pad=.28", fc="white", ec="#cccccc", alpha=.92))

# C: clinical infertility etiologic subtypes.
a = fig.add_subplot(gs[2, :])
order = ["GCST90483464", "GCST90483463", "GCST90483467", "GCST90483466", "GCST90483465"]
c = clinical.set_index("study_accession").loc[order].reset_index()
labels = ["Anatomical", "All causes", "Idiopathic (EHR)", "Idiopathic (exclusion)", "Anovulatory"]
colors = [blue, gray, gray, gray, orange]
for i, r in enumerate(c.itertuples()):
    a.errorbar(r.beta, i, xerr=1.96*r.standard_error, fmt="o", color=colors[i], capsize=3, markersize=5)
a.set_yticks(range(len(c)), labels); a.set_ylim(len(c)-.45, -.65); a.axvline(0, color="black", lw=.8)
a.set_xlabel("Infertility log odds per rs11031006-A (95% CI)")
a.set_title("C  Clinical infertility subtype decomposition", loc="left")
a.text(.99, .96,
       "Anovulatory vs anatomical: Δ=0.176\nZ=4.90; P=9.42×10⁻⁷ (independence)\nAnovulatory coloc PP.H4=0.989",
       ha="right", va="top", transform=a.transAxes, fontsize=8.8,
       bbox=dict(boxstyle="round,pad=.25", fc="white", ec="#cccccc"))

# D: quantitative traits, kept separate from disease log odds.
a = fig.add_subplot(gs[3, :])
q = tri[tri.beta.notna() & tri.trait.isin(["FSH", "LH", "LH/FSH ratio", "Menstrual cycle length"])].copy()
labels = [f"{r.trait} · {r.source}" for r in q.itertuples()]
for i, r in enumerate(q.itertuples()):
    xe = 1.96*r.SE if pd.notna(r.SE) else 0
    a.errorbar(r.beta, i, xerr=xe, fmt="o", color=gray if "cycle" in r.trait.lower() else orange, capsize=2.5)
a.set_yticks(range(len(q)), labels, fontsize=8.6); a.set_ylim(len(q)-.3, -.6)
a.axvline(0, color="black", lw=.8); a.set_xlabel("Published standardized quantitative-trait effect per A")
a.set_title("D  Endocrine and cycle triangulation (not disease replication)", loc="left")
save(fig, "Figure4_external_support")

# Figure 5: retain all hormone estimates in the main text, but reduce visual stacking.
don = pd.read_csv(ROOT / "analysis_cache" / "strengthening" / "results" / "single_cell_donor_contrasts.csv")
hm = pd.read_csv(ROOT / "analysis_cache" / "strengthening" / "results" / "hormone_ld_mr_results.csv")
fig = plt.figure(figsize=(8.0, 8.6), layout="constrained")
gs = fig.add_gridspec(3, 2, height_ratios=[.72, 1.05, 1.78])
a = fig.add_subplot(gs[0, :]); a.axis("off"); a.set_title("A  Clinically oriented FSH-axis model", loc="left")
texts = ["FSHB locus\nA lowers Olink signal", "Gonadotroph–ovarian axis\ncell localization", "Ovulation and cycle\nquantitative traits", "Infertility and disease\nsubtype-specific effects"]
for i, t in enumerate(texts):
    x = .01 + i*.247
    a.add_patch(FancyBboxPatch((x, .24), .215, .56, boxstyle="round,pad=.012", ec=gray, fc="#f2f5f7", transform=a.transAxes))
    a.text(x+.107, .52, t, ha="center", va="center", transform=a.transAxes, fontsize=8.8)
    if i < 3:
        a.annotate("", xy=(x+.242, .52), xytext=(x+.218, .52), xycoords="axes fraction",
                   arrowprops={"arrowstyle":"->", "linestyle":"--", "color":gray})
a.text(.5, .02, "The trajectory is an interpretive framework; mediation and prediction were not established.",
       ha="center", transform=a.transAxes, fontsize=8.6)

for ax, dataset, gene, title in [
    (fig.add_subplot(gs[1, 0]), "Human pituitary", "FSHB", "B1  Pituitary FSHB"),
    (fig.add_subplot(gs[1, 1]), "Independent human ovary", "FSHR", "B2  Ovarian FSHR"),
]:
    d = don[(don.dataset == dataset) & (don.gene == gene)]
    ax.scatter(range(1, len(d)+1), d.difference,
               c=[blue if x == "Normal" else orange for x in d.disease_status], s=30)
    ax.axhline(0, color=gray, ls="--"); ax.set_xticks(range(1, len(d)+1)); ax.set_xlabel("Donor")
    ax.set_ylabel("Within-donor contrast"); ax.set_title(title, loc="left")
    ax.text(.98, .96, "Localization, not perturbation", ha="right", va="top", transform=ax.transAxes, fontsize=8)

a = fig.add_subplot(gs[2, :])
outcomes = ["Uterine leiomyoma", "Endometriosis", "Ovarian cyst", "Menstrual bleeding abnormalities"]
colors = {"FSH":blue, "LH":orange, "Estradiol":gray, "Testosterone":green}
for j, (h, col) in enumerate(colors.items()):
    d = hm[hm.hormone.eq(h)].set_index("outcome").loc[outcomes]
    y = np.arange(4) + (j-1.5)*.15
    a.errorbar(d.beta, y, xerr=1.96*d.se, fmt="o", color=col, capsize=2, markersize=4.5,
               label=f"{h} (n={int(d.nsnp.iloc[0])})")
a.set_yticks(range(4), ["Leiomyoma", "Endometriosis", "Ovarian cyst", "Menstrual bleeding"])
a.set_ylim(4.0, -.58); a.axvline(0, color=gray, ls="--")
a.set_xlabel("Hormone-to-disease log odds (source scale; 95% CI)")
a.set_title("C  All prespecified endocrine-pathway estimates", loc="left", pad=30)
a.legend(ncol=4, fontsize=8.5, loc="lower center", bbox_to_anchor=(.5, 1.01), frameon=False)
a.text(.01, .02, "MVMR conditional F<10 for every hormone; no mediated proportions or independent mediator claims.",
       transform=a.transAxes, fontsize=8.3)
save(fig, "Figure5_axis_evidence")

assets = json.loads((F / "figure_assets.json").read_text())
alts = json.loads((F / "figure_alt_text.json").read_text())
alts["4"] = "Separate UKB and KARMA protein effects; a mirror forest of opposing reproductive-disease effects per rs11031006-A; clinical female-infertility subtype estimates showing positive anovulatory and negative anatomical effects; and endocrine/cycle quantitative-trait triangulation."
alts["5"] = "A clinically oriented FSH-axis trajectory, donor-level pituitary FSHB and ovarian FSHR localization, and all prespecified univariable hormone-to-outcome estimates; mediation and prediction remain unestablished."
(F / "figure_alt_text.json").write_text(json.dumps(alts, indent=2), encoding="utf-8")
print("review5 figures rebuilt")
