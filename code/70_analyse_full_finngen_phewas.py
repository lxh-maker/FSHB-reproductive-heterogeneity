"""Two-variant, all-returned-endpoint FinnGen R12 PheWAS with explicit denominator."""
from pathlib import Path
import json,re,numpy as np,pandas as pd
from scipy.stats import spearmanr
import matplotlib.pyplot as plt
P=Path('analysis_cache/upgrade_v3');O=P/'results';O.mkdir(exist_ok=True)
frames=[];audit=[]
for rs in ['rs11031005','rs11031006']:
 x=json.loads((P/('finngen_'+rs+'_complete.json')).read_text(encoding='utf8'))
 z=pd.DataFrame(x['results']);assert not z.phenocode.duplicated().any()
 z['rsid']=rs;z['effect_allele']=x['variant']['alt'];z['other_allele']=x['variant']['ref'];z['GRCh38_position']=x['variant']['pos']
 z['female_reproductive']=z.phenostring.str.contains(r'female|uter|ovari|ovary|endometri|menstru|menses|menorr|amenorr|oligomen|menopaus|vagin|vulv|cervix|cervicitis|cervical cancer|cervical dysplasia|cervical intraepithelial|cervical incompetence|fallop|salping|oophor|placent|pregnan|abortion|puerper|labour|labor and|childbirth|delivery',case=False,regex=True) | z.phenocode.str.startswith('O15_')
 z['female_reproductive_rule']='label keyword or O15 endpoint; explicit classification, not tissue specificity'
 z['quantitative']=z.phenocode.isin(['HEIGHT_IRN','WEIGHT_IRN','BMI_IRN'])
 assert np.isfinite(z.pval).all() and z.pval.between(0,1).all(), 'All endpoints must be retrieved before calling this complete PheWAS'
 z=z.copy();frames.append(z)
 audit.append(dict(rsid=rs,n_returned=len(x['results']),n_valid=len(z),n_missing_p=len(x['results'])-len(z)))
d=pd.concat(frames,ignore_index=True);p=d.pval.to_numpy();order=np.argsort(p);q=p[order]*len(p)/np.arange(1,len(p)+1);q=np.minimum.accumulate(q[::-1])[::-1].clip(0,1);d['fdr_global']=0.;d.loc[order,'fdr_global']=q
d['bonferroni_global']=d.pval<.05/len(d);d['bonferroni_per_variant']=d.pval<.05/(len(d)/2)
d['mlogp']=np.maximum(pd.to_numeric(d.mlogp,errors='coerce'),-np.log10(d.pval.clip(lower=1e-300)))
d.drop(columns=['matching_results'],errors='ignore').to_csv(O/'finngen_r12_full_phewas.csv',index=False)
a=pd.DataFrame(audit);a['total_global_tests']=len(d);a['bonferroni_cutoff']=.05/len(d);a.to_csv(O/'finngen_r12_phewas_denominator.csv',index=False)
summary=d.groupby(['rsid','female_reproductive','quantitative']).agg(n_tested=('pval','size'),n_bonf=('bonferroni_global','sum'),n_fdr=('fdr_global',lambda x:int((x<.05).sum()))).reset_index();summary.to_csv(O/'finngen_r12_phewas_summary.csv',index=False)
paired=d.pivot(index='phenocode',columns='rsid',values=['beta','mlogp','bonferroni_global']);pd.DataFrame([{'n_common_endpoints':len(paired),'beta_spearman_r':spearmanr(paired['beta']['rs11031005'].astype(float),paired['beta']['rs11031006'].astype(float)).statistic,'note':'Both estimates oriented to alternate C or A; dependent variants, not independent replications'}]).to_csv(O/'two_variant_phewas_concordance.csv',index=False)
cats=d.sort_values('category_index').category.drop_duplicates().tolist();cx={s:i for i,s in enumerate(cats)}
fig,axs=plt.subplots(2,1,figsize=(12,7),sharex=True,constrained_layout=True)
for ax,(rs,z) in zip(axs,d.groupby('rsid')):
 z=z.sort_values(['category_index','phenocode']).copy();z['x']=[cx[c]+(i%23-11)*.025 for i,c in enumerate(z.category)]
 ax.scatter(z.x,z.mlogp,s=8,c=np.where(z.female_reproductive,'#D55E00','#0072B2'),alpha=.6,rasterized=True)
 ax.axhline(-np.log10(.05/len(d)),ls='--',color='black',lw=.8);ax.set_ylabel('-log10(P)');ax.set_title(rs+' | all FinnGen R12 returned endpoints',loc='left',fontsize=11)
 for _,r in z.nlargest(6,'mlogp').iterrows():ax.annotate(r.phenostring[:32],(r.x,r.mlogp),fontsize=6,xytext=(3,3),textcoords='offset points')
axs[-1].set_xticks(range(len(cats)),[re.sub(r' \(.*','',s)[:25] for s in cats],rotation=70,ha='right',fontsize=7)
for ext in ['png','pdf','svg']:fig.savefig(O/('full_phewas.'+ext),dpi=400)
print(a.to_string(index=False));print(summary.to_string(index=False));print(d[d.bonferroni_global&~d.female_reproductive][['rsid','phenocode','phenostring','pval','beta']].sort_values('pval').head(18).to_string(index=False))
