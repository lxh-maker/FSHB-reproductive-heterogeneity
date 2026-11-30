"""Donor-level human pituitary and ovary localization with sensitivity analyses."""
from pathlib import Path
import numpy as np,pandas as pd,anndata as ad
from scipy.stats import wilcoxon
from scipy import sparse
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

root=Path('analysis_cache/strengthening');out=root/'results';out.mkdir(exist_ok=True)
obs=pd.read_csv(root/'human_pituitary_cell_metadata.csv')
expr=pd.read_csv(root/'human_pituitary_target_expression.csv.gz')
pit=pd.concat([obs,expr],axis=1)
def load_ovary(path,study):
    ov=ad.read_h5ad(path)
    x=ov.raw.X.tocsr();library=np.asarray(x.sum(axis=1)).ravel()
    genes=ov.raw.var.feature_name.astype(str).str.upper().to_numpy()
    o=ov.obs[['donor_id','cell_type']].copy().reset_index(drop=True).rename(columns={'cell_type':'celltype_level1'})
    o['study']=study;o['sex']='F';o['disease_status']='Normal'
    for gene in ['FSHB','FSHR','LHCGR','CYP19A1','INHA','INHBA','ESR2','CGA']:
        where=np.flatnonzero(genes==gene)
        if not len(where):
            print('GENE_NOT_IN_OBJECT',study,gene,flush=True)
            continue
        count=x[:,where[0]].toarray().ravel()
        o[gene]=np.log1p(np.divide(count*1e4,library,out=np.zeros(len(count)),where=library>0))
    return o
ovobs=load_ovary('analysis_cache/single_cell/GSE118127_adult_human_ovary.h5ad','Fan et al., 2019')
rep=load_ovary(root/'human_ovary_independent.h5ad','Jin et al., 2025')

tests=[];donorrows=[];cellrows=[]
datasets=[('Human pituitary',pit,{'FSHB':'gonadotroph','LHB':'gonadotroph','CGA':'gonadotroph','GNRHR':'gonadotroph','NR5A1':'gonadotroph'}),
          ('Human ovary',ovobs,{'FSHR':'granulosa cell','CYP19A1':'granulosa cell','INHA':'granulosa cell','LHCGR':'theca cell'}),
          ('Independent human ovary',rep,{'FSHR':'granulosa cell','CYP19A1':'granulosa cell','INHA':'granulosa cell','LHCGR':'theca cell'})]
for name,frame,targets in datasets:
    for gene,target in targets.items():
        if gene not in frame:
            print('TARGET_UNAVAILABLE',name,gene,flush=True)
            continue
        for ct,z in frame.groupby('celltype_level1',observed=True):
            cellrows.append(dict(dataset=name,gene=gene,cell_type=ct,n=len(z),positive=int(sum(z[gene]>0)),pct_positive=100*np.mean(z[gene]>0),mean_expression=z[gene].mean()))
        for donor,z in frame.groupby('donor_id',observed=True):
            mask=z.celltype_level1==target
            # Require enough cells on both sides to represent a donor contrast.
            if sum(mask)<10 or sum(~mask)<10:continue
            donorrows.append(dict(dataset=name,gene=gene,target_cell=target,donor_id=donor,
                sex=z.sex.iloc[0],study=z.study.iloc[0],disease_status=z.disease_status.iloc[0],
                n_target=int(mask.sum()),n_other=int((~mask).sum()),
                mean_target=z.loc[mask,gene].mean(),mean_other=z.loc[~mask,gene].mean(),
                pct_target=100*np.mean(z.loc[mask,gene]>0),pct_other=100*np.mean(z.loc[~mask,gene]>0)))

donors=pd.DataFrame(donorrows);donors['difference']=donors.mean_target-donors.mean_other
rg=np.random.default_rng(20261129)
for (name,gene),z in donors.groupby(['dataset','gene']):
    for subset,zz in [('all',z),('normal_only',z[z.disease_status=='Normal']),('female_only',z[z.sex=='F'])]:
        if zz.empty:continue
        delta=zz.difference.to_numpy()
        ci=np.quantile(rg.choice(delta,(10000,len(delta)),replace=True).mean(axis=1),[.025,.975])
        tests.append(dict(dataset=name,gene=gene,subset=subset,n_donors=len(zz),positive_donors=int(sum(delta>0)),mean_difference=delta.mean(),bootstrap_lower=ci[0],bootstrap_upper=ci[1],
            wilcoxon_one_sided_p=wilcoxon(delta,alternative='greater',method='exact').pvalue if np.any(delta!=0) else 1))
res=pd.DataFrame(tests)
for subset,zz in res.groupby('subset'):
    order=np.argsort(zz.wilcoxon_one_sided_p.to_numpy());p=zz.wilcoxon_one_sided_p.to_numpy()[order];q=np.minimum.accumulate((p*len(p)/np.arange(1,len(p)+1))[::-1])[::-1].clip(0,1)
    res.loc[zz.index[order],'fdr']=q
donors.to_csv(out/'single_cell_donor_contrasts.csv',index=False)
res.to_csv(out/'single_cell_donor_tests.csv',index=False)
pd.DataFrame(cellrows).to_csv(out/'single_cell_human_celltype_expression.csv',index=False)
pit.groupby(['donor_id','sex','study','disease_status']).agg(n_cells=('FSHB','size'),gonadotrophs=('celltype_level1',lambda v:sum(v=='gonadotroph'))).to_csv(out/'human_pituitary_donor_coverage.csv')
# Leave-one-study-out tests are descriptive because only three studies contribute.
los=[]
z=donors[(donors.dataset=='Human pituitary') & (donors.gene=='FSHB')]
for study in z.study.unique():
    d=z[z.study!=study]
    los.append(dict(excluded_study=study,n_donors=len(d),positive_donors=int(sum(d.difference>0)),mean_difference=d.difference.mean()))
pd.DataFrame(los).to_csv(out/'pituitary_leave_one_study_out.csv',index=False)

fig,axs=plt.subplots(1,3,figsize=(12,4.6),constrained_layout=True)
for ax,(name,geneset) in zip(axs,[('Human pituitary',['FSHB','LHB','GNRHR','NR5A1']),('Human ovary',['FSHR','CYP19A1','INHA','LHCGR']),('Independent human ovary',['FSHR','CYP19A1','INHA','LHCGR'])]):
    for i,gene in enumerate(geneset):
        z=donors[(donors.dataset==name)&(donors.gene==gene)]
        xs=np.linspace(i-.15,i+.15,len(z))
        ax.scatter(xs,z.difference,c=['#275478' if s=='Normal' else '#bb8038' for s in z.disease_status],s=35,alpha=.85)
        ax.plot([i-.22,i+.22],[z.difference.mean()]*2,color='black',lw=1.4)
    ax.axhline(0,color='gray',linestyle='--');ax.set_xticks(range(4),geneset);ax.set_ylabel('Target minus other cell mean expression');ax.set_title(name)
    ax.text(.03,.96,'Viewer normalized layer' if name=='Human pituitary' else 'log1p(CP10k)',transform=ax.transAxes,va='top',fontsize=8)
axs[0].legend(handles=[Line2D([0],[0],marker='o',linestyle='',color='#275478',label='Normal'),Line2D([0],[0],marker='o',linestyle='',color='#bb8038',label='Adjacent to disease')],loc='upper right',fontsize=7)
fig.suptitle('Human FSH-axis localization with donors as biological replicates',fontsize=12)
fig.savefig(out/'human_single_cell_donor_validation.png',dpi=250)
print(res.to_string(index=False));print('PITUITARY',len(pit),pit.donor_id.nunique(),sum(pit.celltype_level1=='gonadotroph'))
