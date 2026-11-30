from pathlib import Path
import hashlib
import json
import re
from docx import Document

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "manuscript" / "review5"
md = (OUT / "FSHB_review5_revised.md").read_text(encoding="utf-8")

body = md.split("## Introduction", 1)[1].split("## References", 1)[0]
word_count = len(re.findall(r"\b[A-Za-z0-9]+(?:[-–—][A-Za-z0-9]+)*\b", body))
refs = md.split("## References", 1)[1].split("## Figure legends", 1)[0]
abstract = md.split("## Abstract", 1)[1].split("## Introduction", 1)[0]

doc = Document(OUT / "FSHB_review5_revised.docx")
line_numbers = any(
    node.tag.endswith("lnNumType")
    for section in doc.sections
    for node in section._sectPr.iter()
)

required = [
    OUT / "supplementary" / "FSHB_review5_supplement.docx",
    OUT / "tables" / "S30_clinical_infertility_subtypes_rs11031006_A.csv",
    OUT / "tables" / "S30_clinical_infertility_subtype_pairwise_heterogeneity.csv",
    OUT / "tables" / "S30_clinical_infertility_subtype_coloc_prior_sensitivity.csv",
    OUT / "FSHB_reproducibility_release_v1.0.0.zip",
]

def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()

report = {
    "main_text_words": word_count,
    "reference_count": len(re.findall(r"^\d+\. ", refs, flags=re.M)),
    "figure_legend_count": len(re.findall(r"^\*\*Figure \d+\. ", md, flags=re.M)),
    "embedded_main_figures": len(doc.inline_shapes),
    "continuous_line_numbers": line_numbers,
    "old_fixed_gls_p_absent_from_abstract": "1.79×10⁻⁴³" not in abstract,
    "new_communications_biology_doi_present": "10.1038/s42003-026-10426-2" in md,
    "new_leiomyoma_proteomic_mr_doi_present": "10.2147/IJWH.S638707" in md,
    "all_required_files_present": all(path.exists() for path in required),
    "sha256": {
        str(path.relative_to(ROOT)): sha256(path)
        for path in [
            OUT / "FSHB_review5_revised.docx",
            OUT / "supplementary" / "FSHB_review5_supplement.docx",
            OUT / "FSHB_reproducibility_release_v1.0.0.zip",
        ]
    },
}

expected = {
    "main_text_words": 4891,
    "reference_count": 37,
    "figure_legend_count": 5,
    "embedded_main_figures": 5,
    "continuous_line_numbers": True,
    "old_fixed_gls_p_absent_from_abstract": True,
    "new_communications_biology_doi_present": True,
    "new_leiomyoma_proteomic_mr_doi_present": True,
    "all_required_files_present": True,
}
report["checks"] = {key: report[key] == value for key, value in expected.items()}
report["all_checks_pass"] = all(report["checks"].values())

destination = OUT / "validation_report.json"
destination.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
print(json.dumps(report, ensure_ascii=False, indent=2))
if not report["all_checks_pass"]:
    raise SystemExit(1)
