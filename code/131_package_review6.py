"""Build review6 reproducibility and transparent null/data-gap archives."""
from __future__ import annotations

from pathlib import Path
import csv
import hashlib
import json
import shutil
import zipfile


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "manuscript" / "review6"
RELEASE = OUT / "repository_release"


def copy(source: Path, destination: Path) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source, destination)


copy(OUT / "FSHB_review6_revised.md", RELEASE / "manuscript" / "FSHB_review6_revised.md")
copy(
    OUT / "supplementary" / "Supplementary_methods_results.md",
    RELEASE / "manuscript" / "Supplementary_methods_results.md",
)
copy(OUT / "supplementary_table_index.csv", RELEASE / "manuscript" / "supplementary_table_index.csv")
copy(
    OUT / "本轮临床扩展结果_阳性与未入正文结果.md",
    RELEASE / "manuscript" / "clinical_extension_results_zh.md",
)

for number in range(31, 41):
    matches = list((OUT / "tables").glob(f"S{number}_*.csv"))
    if len(matches) != 1:
        raise RuntimeError(f"Expected one S{number} table, found {len(matches)}")
    copy(matches[0], RELEASE / "results" / "tables" / matches[0].name)

for script_name in [
    "128_review6_extract_clinical_sources.py",
    "129_review6_clinical_extension_analysis.py",
    "130_export_review6_documents.py",
    "131_package_review6.py",
]:
    copy(ROOT / "scripts" / script_name, RELEASE / "code" / script_name)

manifest_path = RELEASE / "release_manifest.json"
manifest = json.loads(manifest_path.read_text(encoding="utf-8")) if manifest_path.exists() else {}
if isinstance(manifest, list):
    manifest = {"previous_release_files": manifest}
manifest.update(
    {
        "release_version": "1.1.0-review6",
        "clinical_extension_tables": [f"S{i}" for i in range(31, 41)],
        "main_text_words_excluding_abstract_references_legends": 4896,
        "reference_count": 44,
        "public_doi_status": "not_issued",
    }
)
manifest_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")

checksum_path = RELEASE / "checksums_sha256.csv"
rows = []
for path in sorted(p for p in RELEASE.rglob("*") if p.is_file() and p != checksum_path):
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    rows.append((path.relative_to(RELEASE).as_posix(), digest, path.stat().st_size))
with checksum_path.open("w", encoding="utf-8-sig", newline="") as handle:
    writer = csv.writer(handle)
    writer.writerow(["relative_path", "sha256", "bytes"])
    writer.writerows(rows)

release_zip = OUT / "FSHB_reproducibility_release_v1.1.0_review6.zip"
with zipfile.ZipFile(release_zip, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as archive:
    for path in sorted(p for p in RELEASE.rglob("*") if p.is_file()):
        archive.write(path, path.relative_to(RELEASE).as_posix())

null_members = []
for number in [32, 34, 35, 38, 39, 40]:
    null_members.extend((OUT / "tables").glob(f"S{number}_*.csv"))
null_members.extend(
    [
        OUT / "本轮临床扩展结果_阳性与未入正文结果.md",
        OUT / "本轮临床扩展结果_阳性与未入正文结果.docx",
    ]
)
null_zip = OUT / "阴性与不可估计结果.zip"
with zipfile.ZipFile(null_zip, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as archive:
    for path in null_members:
        archive.write(path, path.name)

print(json.dumps({"release_zip": str(release_zip), "release_files": len(rows), "null_zip": str(null_zip), "null_files": len(null_members)}, ensure_ascii=False))
