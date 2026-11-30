"""Prepare FinnGen R12 other-menopausal-disorders HapMap3 summary statistics.

This is used only for a literature-structure five-disease Genomic SEM
sensitivity.  The other four traits reuse the already munged EstBB--FinnGen R7
files.  The resulting five-trait model is therefore a structure sensitivity,
not an exact replication of Kiewa et al. and not a fully independent cohort.
"""
from pathlib import Path
import gzip, json, math
import pandas as pd

root = Path("analysis_cache")
src = root / "direction_axis_v5" / "finngen_R12_N14_MENOPAUSOT.gz"
outdir = root / "direction_axis_v5" / "five_trait_sem"
outdir.mkdir(parents=True, exist_ok=True)

ldscore_dir = root / "upgrade_v3" / "ldsc_weights" / "1000G_Phase3_weights_hm3_no_MHC"
hm3 = set()
for fn in ldscore_dir.glob("*.ldscore.gz"):
    hm3.update(pd.read_csv(fn, sep="\t", usecols=["SNP"]).SNP.astype(str))

cases, controls = 24386, 130160
n_eff = 4.0 / (1.0 / cases + 1.0 / controls)
dest = outdir / "MenopausalSymptoms_FinnGenR12.sumstats.gz"
two = []
n_raw = n_hm3 = n_keep = 0
ambig = {b"AT", b"TA", b"CG", b"GC"}
with gzip.open(src, "rb") as fi, gzip.open(dest, "wt", newline="") as fo:
    header = fi.readline().rstrip(b"\r\n").split(b"\t")
    ix = {v.decode(): i for i, v in enumerate(header)}
    fo.write("SNP\tA1\tA2\tZ\tN\n")
    for line in fi:
        n_raw += 1
        p = line.rstrip(b"\r\n").split(b"\t")
        rs = p[ix["rsids"]].decode()
        if rs in ("rs11031005", "rs11031006"):
            two.append({k: p[v].decode() for k, v in ix.items()})
        if rs not in hm3:
            continue
        n_hm3 += 1
        ref, alt = p[ix["ref"]], p[ix["alt"]]
        if len(ref) != 1 or len(alt) != 1 or ref + alt in ambig:
            continue
        af = float(p[ix["af_alt"]])
        se = float(p[ix["sebeta"]])
        if not (0.01 <= af <= 0.99 and math.isfinite(se) and se > 0):
            continue
        chrom = int(p[ix["#chrom"]])
        pos = int(p[ix["pos"]])
        if chrom == 6 and 26_000_000 <= pos <= 34_000_000:
            continue
        z = float(p[ix["beta"]]) / se
        fo.write(f"{rs}\t{alt.decode()}\t{ref.decode()}\t{z:.12g}\t{n_eff:.12g}\n")
        n_keep += 1

pd.DataFrame(two).to_csv(outdir / "MenopausalSymptoms_FinnGenR12_two_snps.csv", index=False)
meta = {
    "source": str(src), "cases": cases, "controls": controls,
    "N_effective": n_eff, "n_raw": n_raw, "n_hm3": n_hm3,
    "n_retained": n_keep, "INFO": "not present",
    "filters": "HapMap3 weights; MAF>=0.01; nonambiguous SNV; MHC excluded",
    "interpretation": "later-release, partly overlapping literature-structure sensitivity"
}
(outdir / "MenopausalSymptoms_FinnGenR12_qc.json").write_text(
    json.dumps(meta, indent=2), encoding="utf-8")
print(json.dumps(meta))
