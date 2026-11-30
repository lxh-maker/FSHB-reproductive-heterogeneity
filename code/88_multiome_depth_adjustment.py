"""Descriptive within-donor partial rank correlations; no donor-level P-values."""
from pathlib import Path
import h5py,numpy as np,pandas as pd,re
from scipy import sparse
from scipy.stats import rankdata
P=Path('analysis_cache/upgrade_v3');O=P/'results';m=pd.read_csv(O/'multiome_RNA_cell_annotations.csv')
with h5py.File(P/'atac/HF1_multiome.range.h5') as f:
 g=f['matrix'];x=sparse.csc_matrix((g['data'][:],g['indices'][:],g['indptr'][:]),shape=g['shape'][:]);names=g['features/name'][:].astype(str);ids=g['features/id'][:].astype(str);typ=g['features/feature_type'][:].astype(str);bars=g['barcodes'][:].astype(str)
ix=pd.Index(bars).get_indexer(m.barcode);assert (ix>=0).all();x=x[:,ix];rna=x[typ=='Gene Expression',:];atac=x[typ=='Peaks',:];pn=ids[typ=='Peaks'];rn=names[typ=='Gene Expression'];nn=np.asarray(rna.sum(axis=0)).ravel();an=np.asarray(atac.sum(axis=0)).ravel();FSHB=np.log1p(np.asarray(rna[rn=='FSHB',:].sum(axis=0)).ravel()*1e4/nn)
peak=[re.match(r'(chr[^:\-]+)[:\-](\d+)[\-:](\d+)',n) for n in pn];c=np.array([v[1] if v else '' for v in peak]);a=np.array([int(v[2]) if v else -1 for v in peak]);b=np.array([int(v[3]) if v else -1 for v in peak]);enh=np.asarray(atac[(c=='chr11')&(a<30205500)&(b>30204300),:].sum(axis=0)).ravel();pro=np.asarray(atac[(c=='chr11')&(a<30233014)&(b>30229014),:].sum(axis=0)).ravel()
out=[]
for name,mask in [('all_cells',np.ones(len(m),bool)),('gonadotroph',m.RNA_annotation.eq('Gonadotroph').to_numpy())]:
 cc=pd.get_dummies(m.loc[mask,'cluster'],dtype=float).to_numpy();X=np.column_stack([np.ones(mask.sum()),np.log1p(nn[mask]),np.log1p(an[mask]),cc[:,1:]])
 for label,y in [('enhancer_promoter',pro),('enhancer_FSHB_RNA',FSHB)]:
  v=rankdata(enh[mask]);w=rankdata(y[mask]);rv=v-X@np.linalg.lstsq(X,v,rcond=None)[0];rw=w-X@np.linalg.lstsq(X,w,rcond=None)[0];out.append(dict(reference_donor='HF1 only',subset=name,n_cells=int(mask.sum()),relationship=label,partial_rank_r=np.corrcoef(rv,rw)[0,1],adjustment='log RNA library size, log ATAC peak-count depth, RNA cluster',interpretation='descriptive within-donor association, not donor replication or physical contact'))
pd.DataFrame(out).to_csv(O/'multiome_depth_adjusted_associations.csv',index=False);print(pd.DataFrame(out).to_string(index=False))
