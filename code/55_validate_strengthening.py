"""Audit the completed hormone and donor analyses and archive provenance."""
from pathlib import Path
import hashlib,json, shutil
import numpy as np,pandas as pd,anndata as ad

root=Path('analysis_cache/strengthening'); out=root/'results'
gen=pd.read_csv(root/'ld/hormone_EUR503_genotypes.csv.gz',index_col=0)
sel=pd.read_csv(out/'hormone_ld_pruned_instruments.csv')
checks=[]
for hormone,z in sel.groupby('hormone'):
    pairs=[]
    for i,a in z.iterrows():
        for j,b in z.iterrows():
            if j<=i or a.chromosome!=b.chromosome or abs(a.base_pair_location-b.base_pair_location)>10_000_000: continue
            aa=gen.loc[a.rsid].to_numpy();bb=gen.loc[b.rsid].to_numpy();m=np.isfinite(aa)&np.isfinite(bb)
            pairs.append(np.corrcoef(aa[m],bb[m])[0,1]**2)
    assert not pairs or max(pairs)<.001
    checks.append(dict(hormone=hormone,n_selected=len(z),n_pairs_checked=len(pairs),max_retained_local_r2=max(pairs) if pairs else None))

r=pd.read_csv(out/'hormone_ld_mr_results.csv')
assert len(r)==16 and r[['hormone','outcome']].drop_duplicates().shape[0]==16
assert all(r.loc[r.hormone=='Testosterone','nsnp']==100)
assert all(r.loc[r.hormone=='FSH','nsnp']==8)
first=pd.read_csv('analysis_cache/results/fshb_hormone_mediation_stage1.csv').set_index('hormone')
tt=pd.read_csv(root/'testosterone_all_candidates.csv').query("rsid=='rs11031006'").iloc[0]
assert np.isclose(tt.beta,first.loc['Testosterone','sentinel_beta'])
assert np.isclose(tt.standard_error,first.loc['Testosterone','sentinel_se'])

expr=pd.read_csv(root/'human_pituitary_target_expression.csv.gz')
meta=pd.read_csv(root/'human_pituitary_cell_metadata.csv')
assert len(expr)==len(meta)==28330
assert meta.donor_id.nunique()==9 and sum(meta.celltype_level1=='gonadotroph')==1990
raw=[]
for p in [Path('analysis_cache/single_cell/GSE118127_adult_human_ovary.h5ad'),root/'human_ovary_independent.h5ad']:
    a=ad.read_h5ad(p,backed='r');v=a.raw.X[:200,:].data
    assert np.allclose(v,np.round(v)) and np.all(v>=0)
    raw.append(dict(path=str(p),n_cells=a.n_obs,n_donors=a.obs.donor_id.nunique(),raw_first_200_cells_nonnegative_integer=True))
    a.file.close()

figdir=Path('manuscript/figures');figdir.mkdir(exist_ok=True)
shutil.copy2(out/'human_single_cell_donor_validation.png',figdir/'Figure5_human_single_cell.png')
shutil.copy2(out/'hormone_ld_forest.png',figdir/'Figure7_hormone_paths.png')
tables=Path('manuscript/tables');tables.mkdir(exist_ok=True)
archive=tables/'archive_before_strengthening';archive.mkdir(exist_ok=True)
for filename,newfile in [('S10_exploratory_hormone_paths.csv','hormone_ld_mr_results.csv'),('S11_hormone_heterogeneity_sensitivity.csv','hormone_indirect_covariance_sensitivity.csv')]:
    old=tables/filename
    if old.exists() and not (archive/filename).exists():shutil.copy2(old,archive/filename)
    shutil.copy2(out/newfile,old)
for p in out.glob('*.csv'):shutil.copy2(p,tables/('strengthening_'+p.name))

paths=[root/'human_ovary_independent.h5ad',root/'human_pituitary_cell_metadata.csv',root/'human_pituitary_target_expression.csv.gz',root/'ld/hormone_EUR503_genotypes.csv.gz',root/'testosterone_all_candidates.csv']
paths+=list(out.glob('*.csv'))
files=[]
for p in paths:
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    files.append(dict(path=str(p),bytes=p.stat().st_size,sha256=h.hexdigest()))
report=dict(date='2026-11-29',ld_checks=checks,ovarian_raw_checks=raw,testosterone_stage1_matches_fresh_summary_statistics=True,files=files,
    sources=dict(pituitary='https://hormonecellatlas.cellgeni.sanger.ac.uk/pituitary/',independent_ovary='https://datasets.cellxgene.cziscience.com/e9e271ae-3414-4481-8b92-0ffe5e28594e.h5ad',ovary_publication='https://doi.org/10.1038/s43587-024-00762-5',ld_publication='https://doi.org/10.1016/j.cell.2022.08.004'),
    scope='Processed targeted human cell localization and LD-pruned endocrine pathway analysis; no disease mechanism or mediation identification claimed.')
(out/'strengthening_provenance.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({k:v for k,v in report.items() if k!='files'},ensure_ascii=False,indent=2))
