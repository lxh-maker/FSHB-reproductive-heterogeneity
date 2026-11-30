from pathlib import Path
import pandas as pd,json,re,sys,numpy as np
from scipy.stats import norm
P=Path('analysis_cache/upgrade_v3');O=P/'results';O.mkdir(exist_ok=True);sys.stdout.reconfigure(encoding='utf8')
out=O/'KARMA_FSHB_cis_pQTL.csv'
if not out.exists():
 parts=[]
 for z in pd.read_csv(P/'KARMA_cis_pQTL.txt.gz',sep='\t',chunksize=300000):
  a=z[z.ASSAY=='FSHB'];
  if len(a):parts.append(a)
 pd.concat(parts).to_csv(out,index=False)
karma=pd.read_csv(out);sent=karma[karma.SNPID.isin(['rs11031005','rs11031006','rs11031002'])];sent.to_csv(O/'KARMA_FSHB_sentinel_replication.csv',index=False);print('KARMA',sent.to_string(index=False),flush=True)
rows=[]
for rs in ['rs11031005','rs11031006']:
 f=P/('bbj_rs11031006.json') if rs.endswith('6') else P/'bbj_rs11031005.html'
 if f.suffix=='.html':x=json.loads(re.search(r'window\.variant = (\{.*?\});',f.read_text(encoding='utf8'))[1])
 else:x=json.loads(f.read_text())
 for z in x['phenos']:
  if z['phenocode'] in ['Endometriosis','Ovarian_Cyst','UF','Uterine_prolapse']:
   rows.append(dict(rsid=rs,GRCh37=x['pos'],effect_allele=x['alt'],other_allele=x['ref'],**z))
d=pd.DataFrame(rows);order=np.argsort(d.pval.to_numpy());vals=d.pval.to_numpy()[order]*len(d)/np.arange(1,len(d)+1);v=np.minimum.accumulate(vals[::-1])[::-1].clip(0,1);d['FDR_eight_tests']=0.;d.loc[order,'FDR_eight_tests']=v;d['cohort']='BBJ only';d['discovery_overlap']='No EstBB/FinnGen; BBJ overlaps previously used Asian follow-up meta-analyses';d['precision']='web values rounded; do not treat derived estimates as full precision';d.to_csv(O/'BBJ_independent_sentinel_validation.csv',index=False)
protein=pd.read_csv('analysis_cache/fshb_coloc_details/GCST90454213_gene_100kb_coloc_snps.tsv.gz',sep='\t').drop_duplicates('rsid')
for key in ['Endometriosis','Ovarian_Cyst','UF','Uterine_prolapse']:
 z=pd.DataFrame(json.loads((P/('bbj_region_'+key+'.json')).read_text())['data']);z.to_csv(O/('BBJ_'+key+'_regional.csv'),index=False)
 d=protein.merge(z,on='rsid',suffixes=('_protein','_bbj'));same=(d.ALLELE1==d.alt)&(d.ALLELE0==d.ref);flip=(d.ALLELE1==d.ref)&(d.ALLELE0==d.alt);d=d[same|flip].copy();d['beta_bbj_aligned']=np.where(d.ALLELE1==d.alt,d.beta,-d.beta);d.to_csv(O/('BBJ_'+key+'_coloc_input.csv'),index=False)
print('BBJ',pd.DataFrame(rows)[['rsid','phenocode','beta','sebeta','pval']].to_string(index=False))
