#!/usr/bin/env python
"""Reanalyse public pituitary and ovary single-cell count matrices.

The analysis deliberately retains the submitted cell labels.  It extracts raw
counts, calculates cell-level detection and log-normalised expression, and
constructs donor-by-cell-type pseudobulk CPM values for the FSH-axis genes.
"""

from pathlib import Path
import json

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import fisher_exact
import seaborn as sns


ROOT = Path("analysis_cache")
SC = ROOT / "single_cell"
OUT = ROOT / "results"
OUT.mkdir(parents=True, exist_ok=True)

DATASETS = [
    {
        "name": "Tabula Microcebus hypothalamus-pituitary",
        "species": "Microcebus murinus",
        "path": SC / "tabula_microcebus_hypothalamus_pituitary.h5ad",
        "genes": ["FSHB", "CGA", "GNRHR", "FSHR", "LHCGR", "CYP19A1", "ESR2", "INHA"],
        "targets": {"FSHB": "gonadtroph", "CGA": "gonadtroph", "GNRHR": "gonadtroph"},
        "display_types": ["gonadtroph", "somatotroph", "mammotroph", "corticotroph", "thyrotroph"],
        "source": "CZ CELLxGENE collection a137437b-d284-4a27-b1e9-36958a8f92c1",
    },
    {
        "name": "GSE118127 adult human ovary",
        "species": "Homo sapiens",
        "path": SC / "GSE118127_adult_human_ovary.h5ad",
        "genes": ["FSHR", "LHCGR", "CYP19A1", "ESR2", "INHA", "INHBA", "CGA", "FSHB"],
        "targets": {
            "FSHR": "granulosa cell", "CYP19A1": "granulosa cell",
            "INHA": "granulosa cell", "LHCGR": "theca cell",
        },
        "display_types": [
            "granulosa cell", "theca cell", "stromal cell of ovary",
            "endothelial cell", "smooth muscle cell", "T cell",
        ],
        "source": "CZ CELLxGENE collection 2902f08c-f83c-470e-a541-e463e25e5058",
    },
]


def bh(pvalues):
    p = np.asarray(pvalues, dtype=float)
    ans = np.full(len(p), np.nan)
    ok = np.isfinite(p)
    vals = p[ok]
    if not len(vals):
        return ans
    order = np.argsort(vals)
    ranked = vals[order]
    q = ranked * len(ranked) / np.arange(1, len(ranked) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    tmp = np.empty(len(vals))
    tmp[order] = np.clip(q, 0, 1)
    ans[ok] = tmp
    return ans


def raw_matrix_and_genes(adata):
    if adata.raw is not None:
        x = adata.raw.X
        var = adata.raw.var.copy()
        names = adata.raw.var_names.astype(str)
    else:
        x = adata.X
        var = adata.var.copy()
        names = adata.var_names.astype(str)
    if "feature_name" in var.columns:
        symbols = var["feature_name"].astype(str).to_numpy()
    elif "name" in var.columns:
        symbols = var["name"].astype(str).to_numpy()
    else:
        symbols = np.asarray(names)
    return x, np.char.upper(symbols.astype(str))


all_cell = []
all_pseudo = []
all_tests = []
metadata = []

for spec in DATASETS:
    adata = ad.read_h5ad(spec["path"])
    x, symbols = raw_matrix_and_genes(adata)
    if not sparse.issparse(x):
        x = sparse.csr_matrix(x)
    else:
        x = x.tocsr()
    totals = np.asarray(x.sum(axis=1)).ravel()
    cell_type = adata.obs["cell_type"].astype(str).to_numpy()
    donor = adata.obs["donor_id"].astype(str).to_numpy()
    metadata.append({
        "dataset": spec["name"], "species": spec["species"],
        "n_cells": int(adata.n_obs), "n_genes": int(x.shape[1]),
        "n_donors": int(pd.Series(donor).nunique()), "source": spec["source"],
    })

    for gene in spec["genes"]:
        idx = np.flatnonzero(symbols == gene.upper())
        if not len(idx):
            continue
        counts = np.asarray(x[:, idx[0]].toarray()).ravel()
        lognorm = np.log1p(np.divide(counts * 1e4, totals, out=np.zeros_like(counts, dtype=float), where=totals > 0))
        for ct in sorted(pd.unique(cell_type)):
            mask = cell_type == ct
            all_cell.append({
                "dataset": spec["name"], "species": spec["species"],
                "cell_type": ct, "gene": gene, "n_cells": int(mask.sum()),
                "n_positive": int((counts[mask] > 0).sum()),
                "pct_positive": float(100 * np.mean(counts[mask] > 0)),
                "mean_log1p_cptt": float(np.mean(lognorm[mask])),
            })

        frame = pd.DataFrame({"donor_id": donor, "cell_type": cell_type, "counts": counts, "library": totals})
        pseudo = frame.groupby(["donor_id", "cell_type"], observed=True)[["counts", "library"]].sum().reset_index()
        pseudo["pseudobulk_cpm"] = np.divide(
            pseudo["counts"] * 1e6, pseudo["library"],
            out=np.zeros(len(pseudo), dtype=float), where=pseudo["library"].to_numpy() > 0,
        )
        pseudo["dataset"] = spec["name"]
        pseudo["species"] = spec["species"]
        pseudo["gene"] = gene
        all_pseudo.extend(pseudo.to_dict("records"))

        target = spec["targets"].get(gene)
        if target is not None and np.any(cell_type == target):
            hit = cell_type == target
            a = int(np.sum((counts > 0) & hit))
            b = int(np.sum((counts == 0) & hit))
            c = int(np.sum((counts > 0) & ~hit))
            d = int(np.sum((counts == 0) & ~hit))
            odds, p = fisher_exact([[a, b], [c, d]], alternative="greater")
            all_tests.append({
                "dataset": spec["name"], "gene": gene, "target_cell_type": target,
                "target_n": int(hit.sum()), "target_positive": a,
                "other_n": int((~hit).sum()), "other_positive": c,
                "detection_odds_ratio": float(odds), "fisher_p": float(p),
            })

cell_stats = pd.DataFrame(all_cell)
pseudobulk = pd.DataFrame(all_pseudo)
tests = pd.DataFrame(all_tests)
tests["fisher_fdr"] = bh(tests["fisher_p"])
meta = pd.DataFrame(metadata)

cell_stats.to_csv(OUT / "public_single_cell_celltype_expression.csv", index=False)
pseudobulk.to_csv(OUT / "public_single_cell_pseudobulk_cpm.csv", index=False)
tests.to_csv(OUT / "public_single_cell_target_specificity_tests.csv", index=False)
meta.to_csv(OUT / "public_single_cell_dataset_metadata.csv", index=False)

sns.set_theme(style="whitegrid", font_scale=0.85)
fig, axes = plt.subplots(1, 2, figsize=(13, 5.2), constrained_layout=True)
for ax, spec in zip(axes, DATASETS):
    d = cell_stats[(cell_stats["dataset"] == spec["name"]) & cell_stats["cell_type"].isin(spec["display_types"])].copy()
    order_y = [x for x in spec["display_types"] if x in set(d["cell_type"])]
    order_x = [x for x in spec["genes"] if x in set(d["gene"])]
    ymap = {x: i for i, x in enumerate(order_y)}
    xmap = {x: i for i, x in enumerate(order_x)}
    d["x"] = d["gene"].map(xmap)
    d["y"] = d["cell_type"].map(ymap)
    sca = ax.scatter(
        d["x"], d["y"], s=18 + 5.5 * d["pct_positive"],
        c=d["mean_log1p_cptt"], cmap="viridis", vmin=0,
        vmax=max(0.5, float(d["mean_log1p_cptt"].quantile(0.98))),
        edgecolors="black", linewidths=0.25,
    )
    ax.set_xticks(range(len(order_x)), order_x, rotation=45, ha="right")
    ax.set_yticks(range(len(order_y)), order_y)
    ax.invert_yaxis()
    ax.set_title(spec["name"])
    ax.set_xlabel("FSH-axis gene")
    ax.set_ylabel("")
    fig.colorbar(sca, ax=ax, shrink=0.7, label="Mean log1p(counts per 10,000)")
fig.suptitle("Public single-cell reanalysis of the pituitary–ovarian FSH axis", fontsize=13)
fig.savefig(OUT / "public_single_cell_fsh_axis_dotplot.png", dpi=300, bbox_inches="tight")
plt.close(fig)

lines = [
    "# Public single-cell reanalysis of the FSH axis", "",
    "Raw-count layers from curated H5AD objects were reanalysed while retaining the submitted cell labels. Expression summaries use cell-level detection and log1p counts per 10,000; donor-by-cell-type pseudobulk values use CPM.", "",
    "## Datasets", "", "| Dataset | Species | Cells | Donors | Source |", "|---|---|---:|---:|---|",
]
for _, z in meta.iterrows():
    lines.append(f"| {z.dataset} | {z.species} | {z.n_cells:,} | {z.n_donors} | {z.source} |")
lines += ["", "## Prespecified target-cell enrichment", "", "| Dataset | Gene | Target | Positive/total | Other positive/total | OR | P | FDR |", "|---|---|---|---:|---:|---:|---:|---:|"]
for _, z in tests.iterrows():
    lines.append(
        f"| {z.dataset} | {z.gene} | {z.target_cell_type} | {z.target_positive}/{z.target_n} | "
        f"{z.other_positive}/{z.other_n} | {z.detection_odds_ratio:.2f} | {z.fisher_p:.3g} | {z.fisher_fdr:.3g} |"
    )
lines += [
    "", "The primate pituitary subset contains only four annotated gonadotrophs, so its enrichment estimates are a localization check rather than a population-level test. The human ovarian atlas is larger and directly quantifies FSH-axis receptor and steroidogenic gene localization. Single-cell expression supports cellular plausibility but does not establish mediation or causal direction.",
]
(OUT / "public_single_cell_reanalysis.md").write_text("\n".join(lines), encoding="utf-8")

print(meta.to_string(index=False))
print(tests.to_string(index=False))
