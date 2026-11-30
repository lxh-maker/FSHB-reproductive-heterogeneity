"""Prepare a DOI-ready, author-completable reproducibility release."""
from pathlib import Path
import csv
import hashlib
import json
import platform
import shutil
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[1]
REV = ROOT / "manuscript" / "review5"
REL = REV / "repository_release"
if REL.exists():
    shutil.rmtree(REL)
for d in [REL / "code", REL / "results" / "tables", REL / "manuscript", REL / "metadata"]:
    d.mkdir(parents=True, exist_ok=True)

# The complete local analysis code is included; data downloads remain accession-based.
for p in (ROOT / "scripts").iterdir():
    if p.is_file() and p.suffix.lower() in {".py", ".r", ".ps1", ".sh"}:
        shutil.copy2(p, REL / "code" / p.name)
for p in (REV / "tables").iterdir():
    if p.is_file() and p.suffix.lower() in {".csv", ".tsv", ".gz", ".json", ".md"}:
        shutil.copy2(p, REL / "results" / "tables" / p.name)
for p in [
    REV / "FSHB_review5_revised.md",
    REV / "supplementary" / "Supplementary_methods_results.md",
    REV / "supplementary_table_index.csv",
    REV / "figure_alt_text.csv",
]:
    if p.exists(): shutil.copy2(p, REL / "manuscript" / p.name)

readme = """# FSHB cross-disorder cis-pQTL mapping: reproducibility release

This archive accompanies the manuscript **Cross-disorder cis-pQTL mapping prioritizes divergent reproductive associations at the FSHB locus**.

It contains analysis code, complete derived result tables (including null and sensitivity results), allele and provenance audits, manuscript source, supplementary methods/results, and software-session information. Large public source files and controlled UK Biobank data are not redistributed. Their accessions, URLs, transformations and checksums are recorded in the manuscript and tables.

## Important scope

- All main SNP effects are presented per rs11031006-A; source orientations remain in audit tables.
- rs11031005 and rs11031006 are highly linked candidates and are not independent replications.
- The disease-group random-effects meta-regression and infertility-subtype analyses are post-screen/exploratory.
- Clinical infertility subtype GWASs include cohorts used elsewhere and are not independent validation.
- This archive is DOI-ready but **does not itself have a DOI**. Authors must replace creator placeholders, upload to Zenodo/OSF or a GitHub–Zenodo release, and insert the real DOI before manuscript submission.

## Principal review-5 scripts

1. `119_random_effects_group_contrast.py`: REML meta-regression, modified Knapp–Hartung and leave-one-diagnosis-out analyses.
2. `120_extract_infertility_fshb_regions.R`: remote Tabix extraction of GCST90483463–GCST90483467 FSHB regions.
3. `121_clinical_subtypes_and_pcos_audit.py`: infertility subtype tests/colocalization and Chinese PCOS audit.
4. `122_build_review5_figures.py`: revised main Figures 4–5.
5. `123_rewrite_review5_manuscript.py`: reproducible main-text revision.
6. `125_prepare_review5_release.py`: release manifest and checksums.

Earlier numbered scripts reproduce screening, regional colocalization/fine-mapping, Genomic SEM, HyPrColoc, cellular, ATAC, hormone and PheWAS analyses. See `code/` and the supplementary table index.

## Recommended deposition

Create a public GitHub release from this archive, connect the repository to Zenodo, complete authors/affiliations/license, mint a DOI, and replace the manuscript's pending-deposition sentence only after the DOI resolves.
"""
(REL / "README.md").write_text(readme, encoding="utf-8")

citation = """cff-version: 1.2.0
message: "If you use this release, please cite the associated manuscript and archived DOI."
title: "FSHB cross-disorder cis-pQTL mapping: reproducibility release"
version: "1.0.0"
date-released: "2026-11-30"
authors:
  - family-names: "TO_BE_COMPLETED"
    given-names: "TO_BE_COMPLETED"
doi: "TO_BE_MINTED"
repository-code: "TO_BE_COMPLETED"
license: "MIT"
"""
(REL / "CITATION.cff").write_text(citation, encoding="utf-8")

zenodo = {
    "title": "FSHB cross-disorder cis-pQTL mapping: reproducibility release",
    "description": "Code, derived tables, audits and manuscript sources for cross-disorder FSHB locus analyses.",
    "creators": [{"name": "TO_BE_COMPLETED"}],
    "version": "1.0.0",
    "upload_type": "software",
    "access_right": "open",
    "license": "MIT",
    "keywords": ["FSHB", "cis-pQTL", "female reproductive health", "Genomic SEM", "colocalization"],
    "notes": "Replace creator placeholders and verify target-repository metadata before deposition."
}
(REL / ".zenodo.json").write_text(json.dumps(zenodo, indent=2, ensure_ascii=False), encoding="utf-8")

software = {
    "python": sys.version,
    "platform": platform.platform(),
}
(REL / "metadata" / "runtime.json").write_text(json.dumps(software, indent=2), encoding="utf-8")
try:
    freeze = subprocess.run([sys.executable, "-m", "pip", "freeze"], capture_output=True, text=True, check=True).stdout
except Exception as exc:
    freeze = f"pip freeze unavailable: {exc}\n"
(REL / "metadata" / "python_environment.txt").write_text(freeze, encoding="utf-8")
try:
    rs = subprocess.run(["Rscript", "-e", "sessionInfo()"], capture_output=True, text=True, check=True)
    rinfo = rs.stdout + rs.stderr
except Exception as exc:
    rinfo = f"R sessionInfo unavailable: {exc}\n"
(REL / "metadata" / "r_sessionInfo.txt").write_text(rinfo, encoding="utf-8")

manifest = []
for p in sorted(REL.rglob("*")):
    if p.is_file() and p.name not in {"checksums_sha256.csv", "release_manifest.json"}:
        raw = p.read_bytes()
        manifest.append({
            "path": p.relative_to(REL).as_posix(),
            "bytes": len(raw),
            "sha256": hashlib.sha256(raw).hexdigest(),
        })
(REL / "release_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
with (REL / "checksums_sha256.csv").open("w", encoding="utf-8", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["path", "bytes", "sha256"])
    w.writeheader(); w.writerows(manifest)

archive = REV / "FSHB_reproducibility_release_v1.0.0"
zip_path = shutil.make_archive(str(archive), "zip", REL)
print(json.dumps({"files": len(manifest), "zip": zip_path, "bytes": Path(zip_path).stat().st_size}, indent=2))
