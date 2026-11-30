"""RNA-anchored ATAC label transfer; all FSHB +/-100kb tiles excluded from classifier.

Six unique donors, one ATAC library each. Paired HF1 multiome is an annotation
reference, NOT a seventh donor. No donor genotypes or allele-specific inference.
"""
from pathlib import Path
import gzip,shutil,h5py,json,re,sys,gc
import numpy as np,pandas as pd
from scipy import sparse
from scipy.stats import wilcoxon,spearmanr
from sklearn.decomposition import TruncatedSVD
from sklearn.cluster import KMeans
from sklearn.neighbors import KNeighborsClassifier,NearestNeighbors
from sklearn.preprocessing import StandardScaler
sys.stdout.reconfigure(encoding='utf8');P=Path('analysis_cache/upgrade_v3');D=P/'atac';O=P/'results';O.mkdir(exist_ok=True)
def load(p):
 if p.suffix=='.gz':
  h=p.with_suffix('')
  if not h.exists():
   with gzip.open(p,'rb') as a,h.open('wb') as b:shutil.copyfileobj(a,b)
  p=h
 with h5py.File(p) as f:
  m=f['matrix'];x=sparse.csc_matrix((m['data'][:].astype(np.float32),m['indices'][:],m['indptr'][:]),shape=m['shape'][:]);names=m['features/name'][:].astype(str);ids=m['features/id'][:].astype(str);types=m['features/feature_type'][:].astype(str);bar=m['barcodes'][:].astype(str)
 return x,names,ids,types,bar
def coords(ids):
 vals=[re.match(r'(chr[^:\-]+)[:\-](\d+)[\-:](\d+)',n) for n in ids]
 return np.array([v[1] if v else '' for v in vals]),np.array([int(v[2]) if v else -1 for v in vals]),np.array([int(v[3]) if v else -1 for v in vals])
def bins(ids):
 c,s,e=coords(ids);return np.array([f'{a}:{(b+d)//2//5000}' for a,b,d in zip(c,s,e)])
def tile_matrix(x,ids,features):
 b=bins(ids);lookup={s:i for i,s in enumerate(features)};rows=np.array([lookup.get(v,-1) for v in b]);ok=rows>=0
 mapper=sparse.csr_matrix((np.ones(ok.sum()),(rows[ok],np.flatnonzero(ok))),shape=(len(features),len(ids)))
 return (mapper@x).T.tocsr()
x,n,ids,t,bar=load(D/'HF1_multiome.range.h5');rna=x[t=='Gene Expression',:];gn=n[t=='Gene Expression'];atac=x[t=='Peaks',:];peaks=ids[t=='Peaks']
rn=np.asarray(rna.sum(axis=0)).ravel();nf=np.asarray((rna>0).sum(axis=0)).ravel();an=np.asarray(atac.sum(axis=0)).ravel();mt=np.asarray(rna[np.char.startswith(gn,'MT-'),:].sum(axis=0)).ravel()/np.maximum(rn,1)
keep=(nf>=200)&(mt<=.20)&(an>=1000);rna=rna[:,keep];atac=atac[:,keep];bar=bar[keep];rn=rn[keep]
ln=rna.T.tocsr().multiply((10000/rn)[:,None]).tocsr();ln.data=np.log1p(ln.data)
mean=np.asarray(ln.mean(axis=0)).ravel();var=np.asarray(ln.power(2).mean(axis=0)).ravel()-mean**2;disp=var/np.maximum(mean,.1);disp[(mean<.03)|(gn=='FSHB')]=-np.inf;hvg=np.argsort(disp)[-2000:]
rs=TruncatedSVD(30,n_iter=5,random_state=20261129).fit_transform(ln[:,hvg]);cl=KMeans(n_clusters=24,n_init=10,random_state=20261129).fit_predict(StandardScaler().fit_transform(rs[:,1:]))
groups={'Gonadotroph':['LHB','GNRHR','NR5A1','CGA'],'Somatotroph':['GH1','GHRHR'],'Lactotroph':['PRL','DRD2'],'Thyrotroph':['TSHB','TRHR'],'Corticotroph':['POMC','TBX19','CRHR1'],'Stem_epithelial':['SOX2','SOX9','PROP1','KRT8','KRT18','EPCAM'],'Endothelial':['PECAM1','VWF','EMCN'],'Immune':['PTPRC','CD74'],'Mesenchymal':['COL1A1','COL1A2','PDGFRB','DCN'],'Pituicyte':['S100B','SOX10','PLP1']}
markers=list(dict.fromkeys(g for v in groups.values() for g in v if g in gn));mx=ln[:,[list(gn).index(g) for g in markers]].toarray();cm=pd.DataFrame(mx,columns=markers).groupby(cl).mean();zm=(cm-cm.mean())/cm.std(ddof=0).replace(0,1);scores=pd.DataFrame({k:zm[[g for g in gs if g in zm]].mean(axis=1) for k,gs in groups.items()});labs=scores.idxmax(axis=1)
# Require two independent gonadotroph markers beyond the shared CGA signal.
ng=(zm[['LHB','GNRHR','NR5A1']]>1).sum(axis=1);labs[(labs=='Gonadotroph')&(ng<2)]='Uncertain';labs[scores.max(axis=1)<.6]='Uncertain'
labels=np.array([labs[i] for i in cl]);cm.to_csv(O/'multiome_RNA_cluster_marker_means.csv');scores.assign(annotation=labs).to_csv(O/'multiome_RNA_cluster_annotations.csv');pd.DataFrame({'barcode':bar,'cluster':cl,'RNA_annotation':labels}).to_csv(O/'multiome_RNA_cell_annotations.csv',index=False)
print('REFERENCE_RNA',pd.Series(labels).value_counts().to_dict(),flush=True)
# Fixed genomic tiles make peak sets from separately called libraries comparable.
tileids=np.unique(bins(peaks));c,ss,ee=coords(peaks);excluded=set(bins(peaks)[(c=='chr11')&(ss<=30335261)&(ee>=30104981)])
tileids=np.array([v for v in tileids if v not in excluded]);tx=tile_matrix(atac,peaks,tileids);freq=np.asarray((tx>0).sum(axis=0)).ravel();eligible=(freq>=max(20,len(bar)*.01))&(freq<len(bar)*.8);chosen=np.flatnonzero(eligible);chosen=chosen[np.argsort(freq[chosen])[-15000:]];tileids=tileids[chosen];tx=tx[:,chosen]
idf=np.log1p(len(bar)/np.maximum(freq[chosen],1));den=np.asarray(tx.sum(axis=1)).ravel();tf=tx.multiply((10000/np.maximum(den,1))[:,None]).multiply(idf).tocsr();tf.data=np.log1p(tf.data)
svd=TruncatedSVD(35,n_iter=5,random_state=20261129);emb=svd.fit_transform(tf)[:,1:];sc=StandardScaler().fit(emb);emb=sc.transform(emb);train=labels!='Uncertain';knn=KNeighborsClassifier(n_neighbors=25,weights='distance').fit(emb[train],labels[train]);dist=NearestNeighbors(n_neighbors=26).fit(emb[train]).kneighbors()[0][:,-1];cut=np.quantile(dist,.99)
donors=[];peakrows=[];localcache=[]
gene=json.loads((P/'gene_FSHB.json').read_text());tss=gene['start'];targets={'rs11031005':(30204808,30204809),'rs11031006':(30204980,30204981),'enhancer_union':(30204300,30205500),'FSHB_promoter':(tss-2000,tss+2000)}
for f in sorted(D.glob('GSM*_filtered_peak_bc_matrix.h5.gz')):
 donor=re.search(r'_(H[FM]A[123])_',f.name)[1];xx,nn,ii,tt,bb=load(f);depth=np.asarray(xx.sum(axis=0)).ravel();ok=depth>=1000;xx=xx[:,ok];bb=bb[ok];depth=depth[ok]
 tm=tile_matrix(xx,ii,tileids);tf=tm.multiply((10000/np.maximum(np.asarray(tm.sum(axis=1)).ravel(),1))[:,None]).multiply(idf).tocsr();tf.data=np.log1p(tf.data);em=sc.transform(svd.transform(tf)[:,1:]);pr=knn.predict_proba(em);lab=knn.classes_[pr.argmax(axis=1)];dd=knn.kneighbors(em)[0][:,-1];lab[(pr.max(axis=1)<.8)|(dd>cut)]='Uncertain';isg=lab=='Gonadotroph';other=(lab!='Gonadotroph')&(lab!='Uncertain')
 pd.DataFrame({'donor':donor,'barcode':bb,'annotation':lab,'confidence':pr.max(axis=1),'distance':dd,'peak_counts':depth}).to_csv(O/(donor+'_ATAC_annotations.csv.gz'),index=False)
 cc,ss,ee=coords(ii);loc=(cc=='chr11')&(ss<30335261)&(ee>30104981)
 for k,(start,end) in targets.items():
  hit=(cc=='chr11')&(ss<end)&(ee>start);counts=np.asarray(xx[hit,:].sum(axis=0)).ravel();denomg=depth[isg].sum();denomo=depth[other].sum();rateG=counts[isg].sum()/max(denomg,1)*1e6;rateO=counts[other].sum()/max(denomo,1)*1e6
  donors.append(dict(donor=donor,target=k,n_gonadotroph=int(isg.sum()),n_other=int(other.sum()),n_uncertain=int((lab=='Uncertain').sum()),n_peaks=int(hit.sum()),gonado_CPM=rateG,other_CPM=rateO,log2_fold=np.log2((rateG+.5)/(rateO+.5)),gonado_detected=int((counts[isg]>0).sum()),other_detected=int((counts[other]>0).sum()),peak_ids=';'.join(ii[hit])))
 for j in np.flatnonzero(loc):peakrows.append(dict(donor=donor,peak=ii[j],start=int(ss[j]),end=int(ee[j]),gonado_counts=float(xx[j,isg].sum()),other_counts=float(xx[j,other].sum())))
 localcache.append((donor,xx[loc,:].T.tocsr(),ii[loc],depth,isg,other))
 print('ATAC_DONOR',donor,'gonado',isg.sum(),'other',other.sum(),'uncertain',(lab=='Uncertain').sum(),flush=True)
 del xx,tm,tf;gc.collect()
d=pd.DataFrame(donors);d.to_csv(O/'ATAC_donor_pseudobulk.csv',index=False);pd.DataFrame(peakrows).to_csv(O/'ATAC_local_peaks.csv',index=False)
# A region absent from a library's called-peak feature set is unmeasured here,
# not demonstrated closed chromatin; do not turn absent features into zeros.
for col in ['gonado_CPM','other_CPM','log2_fold','gonado_detected','other_detected']:d.loc[d.n_peaks==0,col]=np.nan
d['feature_status']=np.where(d.n_peaks>0,'called_peak_measured','not_in_called_peak_set')
d.to_csv(O/'ATAC_donor_pseudobulk.csv',index=False)
tests=[]
for k,z in d.groupby('target'):
 z=z[(z.n_gonadotroph>=20)&(z.n_other>=20)&(z.n_peaks>0)];v=z.log2_fold.to_numpy();p=wilcoxon(v,alternative='greater',method='exact').pvalue if len(v) and np.any(v!=0) else 1.;tests.append(dict(target=k,n_donors=len(v),n_positive=int((v>0).sum()),median_log2_fold=float(np.median(v)) if len(v) else None,p_one_sided=p))
pd.DataFrame(tests).to_csv(O/'ATAC_donor_specificity_tests.csv',index=False)
# Descriptive enhancer-promoter association within RNA-defined paired cells (not physical looping).
cc,ss,ee=coords(peaks);enh=(cc=='chr11')&(ss<30205500)&(ee>30204300);pro=(cc=='chr11')&(ss<tss+2000)&(ee>tss-2000)
vg=np.asarray(atac[enh,:].sum(axis=0)).ravel();vp=np.asarray(atac[pro,:].sum(axis=0)).ravel();rf=np.asarray(ln[:,np.flatnonzero(gn=='FSHB')].toarray()).ravel();labg=labels=='Gonadotroph'
link=[]
for mask,name in [(np.ones(len(labels),dtype=bool),'all_RNA_annotated_cells'),(labg,'gonadotroph')]:
 for xx,yy,nnn in [(vg,vp,'enhancer_promoter'),(vg,rf,'enhancer_FSHB_RNA')]:
  r=spearmanr(xx[mask],yy[mask]);link.append(dict(reference='HF1 paired multiome (one donor)',cell_subset=name,n_cells=int(mask.sum()),relationship=nnn,spearman_r=r.statistic,p_descriptive=r.pvalue,interpretation='cell-level exploratory association; not donor-replicated, physical looping, or allele-specific accessibility'))
pd.DataFrame(link).to_csv(O/'multiome_local_associations.csv',index=False)
(O/'atac_analysis_design.json').write_text(json.dumps({'n_donors':6,'reference_donor':'HF1; not additional donor','annotation':'RNA clusters excluding FSHB; ATAC label transfer excludes entire FSHB +/-100kb region','classifier_tiles':len(tileids),'minimum_vote_confidence':.8,'distance_threshold_reference_99pct':float(cut),'FSHB_TSS_GRCh38':tss,'limitations':['No donor genotype','No allele-specific accessibility','ATAC identities are predicted, not original author annotations','Peak matrices do not permit raw fragment TSS enrichment QC','Enhancer-promoter association is not a physical chromatin interaction']},indent=2));print(pd.DataFrame(tests).to_string(index=False),flush=True)
