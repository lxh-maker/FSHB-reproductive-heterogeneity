from __future__ import annotations

import json
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd
from docx import Document
from scipy.stats import chi2, norm


ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "analysis_cache" / "review6" / "sources"
OUT = ROOT / "analysis_cache" / "review6" / "clinical_extension"
OUT.mkdir(parents=True, exist_ok=True)


def docx_tables(path: Path) -> list[pd.DataFrame]:
    doc = Document(path)
    frames: list[pd.DataFrame] = []
    for table in doc.tables:
        rows = [[cell.text.strip() for cell in row.cells] for row in table.rows]
        if not rows:
            continue
        width = max(len(r) for r in rows)
        rows = [r + [""] * (width - len(r)) for r in rows]
        frames.append(pd.DataFrame(rows[1:], columns=rows[0]))
    return frames


def se_from_two_sided_p(beta: float, p: float) -> float:
    z = norm.isf(p / 2.0)
    return abs(beta) / z


def estimate_row(label: str, beta: float, p: float, source_variant: str, allele: str) -> dict:
    se = se_from_two_sided_p(beta, p)
    return {
        "stratum": label,
        "variant": source_variant,
        "aligned_allele": allele,
        "beta": beta,
        "se_derived_from_p": se,
        "or": math.exp(beta),
        "ci_low": math.exp(beta - 1.96 * se),
        "ci_high": math.exp(beta + 1.96 * se),
        "p": p,
    }


def contrast(a: dict, b: dict, label: str) -> dict:
    # Published strata are treated as non-overlapping; covariance is unavailable.
    diff = a["beta"] - b["beta"]
    se = math.sqrt(a["se_derived_from_p"] ** 2 + b["se_derived_from_p"] ** 2)
    z = diff / se
    return {
        "contrast": label,
        "beta_difference": diff,
        "se_independence": se,
        "z": z,
        "p_independence": 2 * norm.sf(abs(z)),
        "assumption": "non-overlapping BMI strata; no cross-stratum sampling covariance",
    }


def cochran_q(rows: list[dict]) -> dict:
    beta = np.array([r["beta"] for r in rows], dtype=float)
    var = np.array([r["se_derived_from_p"] ** 2 for r in rows], dtype=float)
    w = 1.0 / var
    pooled = float(np.sum(w * beta) / np.sum(w))
    q = float(np.sum(w * (beta - pooled) ** 2))
    df = len(rows) - 1
    return {
        "fixed_effect_beta": pooled,
        "fixed_effect_or": math.exp(pooled),
        "Q": q,
        "df": df,
        "p_Q": float(chi2.sf(q, df)),
    }


def extract_burns() -> dict:
    table3 = docx_tables(SRC / "Burns2024_MOESM10.docx")
    table4 = docx_tables(SRC / "Burns2024_MOESM11.docx")
    for i, frame in enumerate(table3, start=1):
        frame.to_csv(OUT / f"burns_moesm10_table_{i}.csv", index=False)
    for i, frame in enumerate(table4, start=1):
        frame.to_csv(OUT / f"burns_moesm11_table_{i}.csv", index=False)

    # Exact source rows, aligned to rs11031006-A. rs11031005-C is the high-LD
    # phase-aligned proxy; the publication reports T, so signs are inverted.
    rows = [
        estimate_row("Lean BMI <=25", 0.12, 0.00380, "rs11031005 proxy", "C"),
        estimate_row("Overweight 25<BMI<30", 0.25, 6.61e-5, "rs11031005 proxy", "C"),
        estimate_row("Obese BMI >=30", 0.20, 4.38e-4, "rs11031005 proxy", "C"),
    ]
    combined = [
        estimate_row("Lean BMI <=25", 0.12, 3.96e-3, "rs11031006", "A"),
        estimate_row("Overweight/obese combined", 0.22, 1.42e-7, "rs11031006", "A"),
    ]
    pd.DataFrame(rows + combined).to_csv(OUT / "burns2024_bmi_aligned_effects.csv", index=False)

    contrasts = [
        contrast(rows[1], rows[0], "Overweight minus lean"),
        contrast(rows[2], rows[0], "Obese minus lean"),
        contrast(rows[1], rows[2], "Overweight minus obese"),
        contrast(combined[1], combined[0], "Overweight/obese combined minus lean"),
    ]
    pd.DataFrame(contrasts).to_csv(OUT / "burns2024_bmi_direct_contrasts.csv", index=False)
    q3 = cochran_q(rows)
    q2 = cochran_q(combined)
    pd.DataFrame([
        {"analysis": "three BMI strata via rs11031005-C proxy", **q3},
        {"analysis": "lean versus overweight/obese via rs11031006-A", **q2},
    ]).to_csv(OUT / "burns2024_bmi_heterogeneity.csv", index=False)
    return {"three_strata": q3, "combined": q2, "contrasts": contrasts}


def normalize_cell(value: object) -> str:
    if pd.isna(value):
        return ""
    return str(value).strip()


def extract_moolhuijsen() -> dict:
    path = SRC / "Moolhuijsen2026_supplementary_tables.xlsx"
    book = pd.ExcelFile(path)
    target_prefixes = ["ST1 ", "ST2 ", "ST4 ", "ST11 ", "ST12 ", "ST13 ", "ST14 ", "ST23 ", "ST24 "]
    targets = [sheet for sheet in book.sheet_names if any(sheet.startswith(prefix) for prefix in target_prefixes)]
    extracted: dict[str, int] = {}
    for sheet in targets:
        if sheet not in book.sheet_names:
            continue
        raw = pd.read_excel(path, sheet_name=sheet, header=None)
        text = raw.apply(lambda col: col.map(normalize_cell))
        mask = text.apply(lambda row: row.str.contains(r"rs1103100[56]|FSHB|menopause|childless|number of children|oocyte|treatment days|live birth|cycle", case=False, regex=True).any(), axis=1)
        hits = raw.loc[mask].copy()
        safe = re.sub(r"[^A-Za-z0-9]+", "_", sheet).strip("_").lower()
        hits.to_csv(OUT / f"moolhuijsen_{safe}_keyword_rows.csv", index=True)
        extracted[sheet] = int(mask.sum())
    return extracted


def severity_scan() -> dict:
    path = ROOT / "manuscript" / "review5" / "tables" / "S22_finngen_r12_full_phewas.csv"
    df = pd.read_csv(path)
    text_cols = [c for c in df.columns if df[c].dtype == object]
    combined = df[text_cols].fillna("").astype(str).agg(" | ".join, axis=1)
    patterns = {
        "endometriosis surgery": r"endometriosis.*(surg|operation)|(?:surg|operation).*endometriosis",
        "fibroid surgery": r"(leiomyoma|fibroid).*(surg|operation|myomect)|(?:surg|operation|myomect).*(leiomyoma|fibroid)",
        "hysterectomy": r"hysterect",
        "iron deficiency anemia": r"iron.?deficien|anaemia|anemia",
        "transfusion": r"transfusion",
        "hospitalization": r"hospitali[sz]|inpatient",
        "infertility treatment": r"infertility.*(treat|ivf|assisted)|(?:treat|ivf|assisted).*infertility",
        "recurrence": r"recurr",
    }
    summary = []
    all_hits = []
    for domain, pattern in patterns.items():
        mask = combined.str.contains(pattern, case=False, regex=True)
        hits = df.loc[mask].copy()
        hits.insert(0, "clinical_domain", domain)
        all_hits.append(hits)
        pcol = next((c for c in df.columns if c.lower() in {"p", "pval", "p_value", "pvalue"}), None)
        min_p = float(hits[pcol].min()) if pcol and not hits.empty else None
        summary.append({"clinical_domain": domain, "matched_endpoints": len(hits), "minimum_p": min_p})
    matched = pd.concat(all_hits, ignore_index=True) if all_hits else pd.DataFrame()
    matched.to_csv(OUT / "finngen_severity_endpoint_matches.csv", index=False)
    pd.DataFrame(summary).to_csv(OUT / "finngen_severity_scan_summary.csv", index=False)
    return {"columns": list(df.columns), "summary": summary}


def main() -> None:
    result = {
        "burns2024": extract_burns(),
        "moolhuijsen2026": extract_moolhuijsen(),
        "severity_scan": severity_scan(),
    }
    (OUT / "extraction_manifest.json").write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
