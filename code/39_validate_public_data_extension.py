#!/usr/bin/env python3
"""Validate the public-data extension outputs before manuscript handoff."""

import csv
import json
import math
import sys
from pathlib import Path


ROOT = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path(__file__).resolve().parents[1]
RESULTS = ROOT / "data" / "results" if (ROOT / "data" / "results").exists() else ROOT / "analysis_cache" / "results"
checks = []


def check(name, condition, detail):
    checks.append((name, bool(condition), detail))


with (RESULTS / "fshb_external_ancestry_validation.csv").open(encoding="utf-8-sig") as handle:
    ancestry = list(csv.DictReader(handle))
check("external ancestry row count", len(ancestry) == 4, f"observed={len(ancestry)}")
fibroid = [r for r in ancestry if r["trait"] == "Uterine fibroid"]
check(
    "fibroid cross-ancestry direction",
    len(fibroid) == 2 and all(r["direction_for_higher_FSHB"] == "risk" for r in fibroid),
    "; ".join(f"{r['ancestry']} P={r['p_value']}" for r in fibroid),
)

with (RESULTS / "fshb_ancestry_matched_pqtl_wald.csv").open(encoding="utf-8-sig") as handle:
    ancestry_pqtl = list(csv.DictReader(handle))
check("ancestry-specific pQTL row count", len(ancestry_pqtl) == 3, f"observed={len(ancestry_pqtl)}")
by_ancestry = {r["ancestry"]: r for r in ancestry_pqtl}
check(
    "ancestry pQTL direction concordance",
    set(by_ancestry) == {"AFR", "CSA", "EAS"}
    and all(float(r["pqtl_beta"]) < 0 for r in ancestry_pqtl),
    "; ".join(f"{r['ancestry']} beta={float(r['pqtl_beta']):.4f}" for r in ancestry_pqtl),
)
check(
    "ancestry instrument strength classification",
    float(by_ancestry.get("CSA", {}).get("instrument_F", 0)) >= 10
    and float(by_ancestry.get("AFR", {}).get("instrument_F", 999)) < 10
    and float(by_ancestry.get("EAS", {}).get("instrument_F", 999)) < 10,
    "; ".join(
        f"{key} F={float(by_ancestry[key]['instrument_F']):.2f}"
        for key in ("CSA", "EAS", "AFR")
        if key in by_ancestry
    ),
)

with (RESULTS / "fshb_ukb_ppp_independent_replication.csv").open(encoding="utf-8-sig") as handle:
    replication = list(csv.DictReader(handle))
sentinel_replication = [r for r in replication if r["rsid"] == "rs11031006"]
check(
    "FSHB sentinel independent-sample replication",
    len(sentinel_replication) == 1
    and sentinel_replication[0]["direction_concordant"].lower() == "true"
    and float(sentinel_replication[0]["replication_log10p"]) > 30,
    (
        f"beta={sentinel_replication[0]['replication_beta']}; "
        f"-log10P={sentinel_replication[0]['replication_log10p']}"
        if sentinel_replication
        else "missing"
    ),
)

with (RESULTS / "fshb_functional_evidence_matrix.csv").open(encoding="utf-8-sig") as handle:
    functional = list(csv.DictReader(handle))
check(
    "multi-layer functional triangulation",
    len(functional) >= 8
    and {"Reporter assay", "DNA-protein binding", "CRISPR perturbation", "In-vivo point mutation"}
    .issubset({r["evidence_layer"] for r in functional}),
    f"layers={len(functional)}",
)

with (RESULTS / "fshb_sentinel_gtex_v8_eqtl.csv").open(encoding="utf-8-sig") as handle:
    eqtl = list(csv.DictReader(handle))
pituitary_fshb = [r for r in eqtl if r["tissue"] == "Pituitary" and r["gene_symbol"] == "FSHB"]
check(
    "pituitary FSHB sentinel null",
    len(pituitary_fshb) == 1 and float(pituitary_fshb[0]["p_value"]) > 0.05,
    f"P={pituitary_fshb[0]['p_value'] if pituitary_fshb else 'missing'}",
)

with (RESULTS / "fshb_pqtl_gtex_v8_eqtl_coloc.csv").open() as handle:
    eqtl_coloc = list(csv.DictReader(handle))
primary_eqtl = [r for r in eqtl_coloc if r["p12"] == "1e-05" and r["PP.H4"]]
check(
    "no strong pQTL-eQTL colocalization",
    primary_eqtl and max(float(r["PP.H4"]) for r in primary_eqtl) < 0.8,
    f"max_PP.H4={max(float(r['PP.H4']) for r in primary_eqtl):.4f}",
)

qc_path = ROOT / "data" / "raw" / "ld_reference" / "ukbb_ld" / "ukbb_ld_fshb_100kb_qc.json"
if not qc_path.exists():
    qc_path = ROOT / "analysis_cache" / "ukbb_ld_fshb_100kb_qc.json"
qc = json.loads(qc_path.read_text())
check("UKBB-LD target match", qc["matched_rsids"] >= 790, f"matched={qc['matched_rsids']}")
check("UKBB-LD symmetry", qc["symmetry_error"] <= 1e-8, f"error={qc['symmetry_error']}")

with (RESULTS / "fshb_ukbb_ld_100kb_susie_coloc_summary.csv").open() as handle:
    susie = list(csv.DictReader(handle))
check("UKBB-LD SuSiE row count", len(susie) == 4, f"observed={len(susie)}")
check(
    "all UKBB-LD SuSiE models converged",
    all(r["exposure_susie_converged"] == "TRUE" and r["outcome_susie_converged"] == "TRUE" for r in susie),
    "four exposure/outcome pairs expected",
)
strict = {r["trait"]: float(r["max_susie_coloc_pp_h4_strict"]) for r in susie}
check(
    "strict multi-signal core",
    strict.get("Endometriosis", 0) >= 0.8 and strict.get("Ovarian cyst", 0) >= 0.8,
    f"endometriosis={strict.get('Endometriosis'):.3f}; ovarian_cyst={strict.get('Ovarian cyst'):.3f}",
)

report = RESULTS / "public_data_extension_validation.md"
lines = ["# Public-data extension validation", ""]
for name, passed, detail in checks:
    lines.append(f"- {'PASS' if passed else 'FAIL'} — {name}: {detail}")
lines.extend(["", f"Passed {sum(x[1] for x in checks)}/{len(checks)} checks."])
report.write_text("\n".join(lines) + "\n", encoding="utf-8")
print(report)
if not all(x[1] for x in checks):
    raise SystemExit(1)
