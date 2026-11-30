from pathlib import Path
import pandas as pd,numpy as np
P=Path('analysis_cache/upgrade_v3');O=P/'results';O.mkdir(exist_ok=True)
ins=pd.read_csv('analysis_cache/strengthening/all_hormone_candidates.csv');ins=ins[ins.hormone.isin(['FSH','LH','Testosterone'])].sort_values('p_hormone').drop_duplicates('rsid')
g=pd.read_csv('analysis_cache/strengthening/ld/hormone_EUR503_genotypes.csv.gz',index_col=0)
selected=[];audit=[]
for _,r in ins.iterrows():
 reason='kept';block=''
 if r.rsid not in g.index:reason='no_EUR_reference'
 elif r.chromosome==6 and 28510120<=r.base_pair_location<=33480577:reason='MHC'
 else:
  for z in selected:
   if r.chromosome!=z.chromosome or abs(r.base_pair_location-z.base_pair_location)>10_000_000:continue
   x=g.loc[r.rsid].to_numpy();y=g.loc[z.rsid].to_numpy();v=np.isfinite(x)&np.isfinite(y)
   if np.corrcoef(x[v],y[v])[0,1]**2>=.001:reason='LD';block=z.rsid;break
 audit.append(dict(rsid=r.rsid,decision=reason,blocking_variant=block))
 if reason=='kept':selected.append(r)
d=pd.DataFrame(selected)[['rsid','chromosome','base_pair_location','effect_allele','other_allele']]
for h,a in [('FSH','GCST90483475'),('LH','GCST90483478'),('Testosterone','GCST90483486')]:
 z=pd.read_csv(P/('mvmr_'+a+'.csv')).drop_duplicates('rsid');d=d.merge(z[['rsid','effect_allele','other_allele','beta','standard_error','effect_allele_frequency']],on='rsid',suffixes=('','_new'))
 same=(d.effect_allele==d.effect_allele_new)&(d.other_allele==d.other_allele_new);flip=(d.effect_allele==d.other_allele_new)&(d.other_allele==d.effect_allele_new)
 d=d[same|flip].copy();d['b_'+h]=np.where(d.effect_allele==d.effect_allele_new,d.beta,-d.beta);d['s_'+h]=d.standard_error
 pal=(d.effect_allele+d.other_allele).isin(['AT','TA','CG','GC']);d=d[~(pal & d.effect_allele_frequency.between(.42,.58))].copy();d=d.drop(columns=['effect_allele_new','other_allele_new','beta','standard_error','effect_allele_frequency'])
pd.DataFrame(audit).to_csv(O/'mvmr_union_ld_audit.csv',index=False);d.to_csv(O/'mvmr_exposure_matrix.csv',index=False)
for a in ['GCST90454204','GCST90454213','GCST90454215','GCST90454221']:
 paths=[Path('analysis_cache/strengthening')/('testosterone_'+a+'.csv')]+list(Path('analysis_cache/outcome_indexes').glob('*_'+a+'.selected.csv'))
 z=pd.concat([pd.read_csv(p) for p in paths]).drop_duplicates('rsid');v=d.merge(z[['rsid','effect_allele','other_allele','beta','standard_error']],on='rsid',suffixes=('','_new'))
 same=(v.effect_allele==v.effect_allele_new)&(v.other_allele==v.other_allele_new);flip=(v.effect_allele==v.other_allele_new)&(v.other_allele==v.effect_allele_new);v=v[same|flip].copy();v['by']=np.where(v.effect_allele==v.effect_allele_new,v.beta,-v.beta);v['sy']=v.standard_error
 v.to_csv(O/('mvmr_'+a+'.csv'),index=False);print(a,len(v))
print('EXPOSURE_COMPLETE',len(d))
