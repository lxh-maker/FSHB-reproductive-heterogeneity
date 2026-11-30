"""LD-pruned hormone pathway MR with heterogeneity and leave-one-out checks."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import norm,chi2,t
import matplotlib.pyplot as plt

root=Path('analysis_cache/strengthening'); out=root/'results'; out.mkdir(exist_ok=True)
g=pd.read_csv(root/'ld/hormone_EUR503_genotypes.csv.gz',index_col=0)
ins=pd.read_csv(root/'all_hormone_candidates.csv')
ins['chromosome']=ins.chromosome.astype(str)
rg=np.random.default_rng(20261129)

def bh(p):
    p=np.asarray(p); order=np.argsort(p); q=p[order]*len(p)/np.arange(1,len(p)+1)
    r=np.empty(len(p));r[order]=np.minimum.accumulate(q[::-1])[::-1].clip(0,1);return r

def weighted_median(b,w):
    ix=np.argsort(b);cw=np.cumsum(w[ix])/sum(w)
    return np.interp(.5,cw-.5*w[ix]/sum(w),b[ix])

def ivw(z):
    x=z.beta_hormone.to_numpy();y=z.beta_outcome.to_numpy();s=z.se_outcome.to_numpy();w=1/s**2
    b=np.sum(w*x*y)/np.sum(w*x*x);se=np.sqrt(1/np.sum(w*x*x));Q=np.sum(w*(y-b*x)**2);df=len(x)-1
    rse=se*np.sqrt(max(1,Q/df)) if df else se
    return dict(nsnp=len(x),beta=b,se_fixed=se,p_fixed=2*norm.sf(abs(b/se)),se=rse,p=2*norm.sf(abs(b/rse)),Q=Q,Q_df=df,Q_p=chi2.sf(Q,df) if df else np.nan)

audit=[];kept=[];pair_audit=[]
for hormone,z in ins.groupby('hormone'):
    selected=[]
    for idx,row in z.sort_values('p_hormone').iterrows():
        reason='kept';blocking=None;maxr2=0
        if row.rsid not in g.index:reason='missing_reference'
        elif row.chromosome=='6' and 28510120<=row.base_pair_location<=33480577:reason='MHC_exclusion'
        else:
            for previous in selected:
                if previous.chromosome!=row.chromosome or abs(previous.base_pair_location-row.base_pair_location)>10_000_000:continue
                a=g.loc[row.rsid].to_numpy();b=g.loc[previous.rsid].to_numpy();valid=np.isfinite(a)&np.isfinite(b)
                r2=np.corrcoef(a[valid],b[valid])[0,1]**2
                pair_audit.append(dict(hormone=hormone,rsid1=row.rsid,rsid2=previous.rsid,r2=r2,n_reference=int(valid.sum())))
                maxr2=max(maxr2,r2)
                if r2>=.001:reason='LD_r2_at_least_0.001';blocking=previous.rsid;break
        audit.append(dict(hormone=hormone,rsid=row.rsid,decision=reason,blocking_variant=blocking,max_r2=maxr2))
        if reason=='kept':selected.append(row);kept.append(row)

sel=pd.DataFrame(kept)
pd.DataFrame(audit).to_csv(out/'hormone_ld_selection_audit.csv',index=False)
pd.DataFrame(pair_audit).to_csv(out/'hormone_ld_pairs.csv',index=False)
sel.to_csv(out/'hormone_ld_pruned_instruments.csv',index=False)
outcomes={'GCST90454204':'Uterine leiomyoma','GCST90454213':'Endometriosis','GCST90454215':'Ovarian cyst','GCST90454221':'Menstrual bleeding abnormalities'}
accessions={'FSH':'GCST90483475','LH':'GCST90483478','Estradiol':'GCST90483481','Testosterone':'GCST90483486'}
allrows=[];loo=[];harmonised=[]
for hormone,z in sel.groupby('hormone'):
    for accession,label in outcomes.items():
        if hormone=='Testosterone':p=root/f'testosterone_{accession}.csv'
        else:p=Path('analysis_cache/outcome_indexes')/f'{accessions[hormone]}_{accession}.selected.csv'
        od=pd.read_csv(p).drop_duplicates('rsid')
        d=z.merge(od[['rsid','effect_allele','other_allele','beta','standard_error','effect_allele_frequency']],on='rsid',suffixes=('','_outcome'))
        same=(d.effect_allele==d.effect_allele_outcome)&(d.other_allele==d.other_allele_outcome)
        flip=(d.effect_allele==d.other_allele_outcome)&(d.other_allele==d.effect_allele_outcome)
        d=d[same|flip].copy()
        d['beta_outcome']=np.where(d.effect_allele==d.effect_allele_outcome,d.beta,-d.beta)
        d['se_outcome']=d.standard_error
        pal=(d.effect_allele+d.other_allele).isin(['AT','TA','CG','GC'])
        # Use exact hormone EAF from saved GWAS records where available.
        if hormone=='Testosterone':full=pd.read_csv(root/'testosterone_all_candidates.csv')
        else:full=pd.read_csv(Path('analysis_cache/hormone_indexes')/f'{accessions[hormone]}.selected.csv')
        eaf=full.drop_duplicates('rsid').set_index('rsid').effect_allele_frequency
        d['eaf']=d.rsid.map(eaf)
        d=d[~(pal & (d.eaf.isna()|d.eaf.between(.42,.58)))].copy()
        if d.empty:continue
        # Orient all exposure effects positively for Egger regression.
        signs=np.sign(d.beta_hormone)
        d['beta_hormone']=d.beta_hormone*signs;d['beta_outcome']=d.beta_outcome*signs
        d['outcome']=label;d['outcome_accession']=accession
        harmonised.append(d)
        result=ivw(d);result.update(hormone=hormone,outcome=label,outcome_accession=accession,method='IVW multiplicative random effects' if len(d)>1 else 'Wald ratio')
        if len(d)>=3:
            x=d.beta_hormone.to_numpy();y=d.beta_outcome.to_numpy();s=d.se_outcome.to_numpy();w=1/s**2
            X=np.column_stack([np.ones(len(x)),x]);v=np.linalg.inv(X.T@(w[:,None]*X));coef=v@(X.T@(w*y));res=y-X@coef
            cov=v*max(1,np.sum(w*res**2)/(len(x)-2))
            result.update(egger_beta=coef[1],egger_se=np.sqrt(cov[1,1]),egger_p=2*t.sf(abs(coef[1]/np.sqrt(cov[1,1])),len(x)-2),egger_intercept=coef[0],egger_intercept_p=2*t.sf(abs(coef[0]/np.sqrt(cov[0,0])),len(x)-2))
            result['weighted_median']=weighted_median(y/x,(x/s)**2)
            boot=[]
            for _ in range(2000):
                xb=rg.normal(x,d.se_hormone.to_numpy());yb=rg.normal(y,s)
                boot.append(weighted_median(yb/xb,(xb/s)**2))
            result['weighted_median_se_bootstrap']=np.std(boot,ddof=1)
            result['weighted_median_p']=2*norm.sf(abs(result['weighted_median']/result['weighted_median_se_bootstrap']))
        if len(d)>2:
            for idx,row in d.iterrows():
                zloo=ivw(d.drop(idx));zloo.update(hormone=hormone,outcome=label,dropped=row.rsid);loo.append(zloo)
        allrows.append(result)

results=pd.DataFrame(allrows);results['fdr_primary']=bh(results.p)
results.to_csv(out/'hormone_ld_mr_results.csv',index=False)
pd.DataFrame(loo).to_csv(out/'hormone_ld_leave_one_out.csv',index=False)
pd.concat(harmonised).to_csv(out/'hormone_ld_harmonised.csv',index=False)
fig,axes=plt.subplots(2,2,figsize=(9,7),sharex=True,constrained_layout=True)
for ax,(a,label) in zip(axes.ravel(),outcomes.items()):
    r=results[results.outcome_accession==a].set_index('hormone').reindex(list(accessions))
    yy=np.arange(len(r))
    ax.errorbar(r.beta,yy,xerr=1.96*r.se,fmt='o',color='#275478',capsize=3)
    ax.axvline(0,color='gray',linestyle='--');ax.set_yticks(yy,r.index);ax.set_title(label,fontsize=10);ax.set_xlabel('Log odds per hormone GWAS unit')
fig.savefig(out/'hormone_ld_forest.png',dpi=250)
print(results[['hormone','outcome','nsnp','beta','se','p','fdr_primary','Q_p']].to_string(index=False))
print('SELECTED',sel.groupby('hormone').size().to_dict())
