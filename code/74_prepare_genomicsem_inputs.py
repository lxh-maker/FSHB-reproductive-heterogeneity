"""HapMap3 LD-score SNP preprocessing with explicit cohort-effective N."""
from pathlib import Path
import pandas as pd,numpy as np,concurrent.futures as cf,shutil,time,json
P=Path('analysis_cache/upgrade_v3');O=P/'genomicsem';O.mkdir(exist_ok=True)
meta=pd.read_csv('analysis_cache/reviewer_revision/primary_outcome_cohort_overlap_audit.csv').set_index('accession')
accs=['GCST90454204','GCST90454205','GCST90454213','GCST90454214','GCST90454215','GCST90454219','GCST90454220','GCST90454221']
refs=pd.concat([pd.read_csv(f,sep='\t',usecols=['CHR','SNP','BP']) for f in (P/'ldsc_weights/1000G_Phase3_weights_hm3_no_MHC').glob('*.ldscore.gz')]);ids=set(refs.SNP)
configs=[]
for a in accs:
 m=meta.loc[a];neff=sum(4/(1/m[c]+1/m[t]) for c,t in [('EstBB_cases','EstBB_controls'),('FinnGen_R7_cases','FinnGen_R7_controls')]);configs.append(dict(accession=a,trait=m.trait,N_effective=neff,N_total=m.meta_N,casecontrol_scale='sum of cohort-specific effective N; no population prevalence assumed'))
pd.DataFrame(configs).to_csv(O/'sample_size_design.csv',index=False)
def one(c):
 a=c['accession'];output=O/(a+'.sumstats.gz');raw=Path('D:/ChatGPT/共病/data/raw/genomic_sem_v3')/(a+'.tsv.gz');mark=raw.with_suffix('.verified')
 if output.exists():return
 while not mark.exists():time.sleep(5)
 rows=[];nraw=0;local=[]
 cols=['chromosome','base_pair_location','effect_allele','other_allele','beta','standard_error','effect_allele_frequency','p_value','rs_id','n_studies']
 for z in pd.read_csv(raw,sep='\t',usecols=cols,chunksize=300000):
  nraw+=len(z)
  local.append(z[z.rs_id.isin(['rs11031005','rs11031006'])].copy())
  z=z[z.rs_id.isin(ids)&z.n_studies.eq(2)&z.effect_allele_frequency.between(.01,.99)&(z.standard_error>0)].copy()
  z=z[z.effect_allele.str.fullmatch('[ACGT]')&z.other_allele.str.fullmatch('[ACGT]')&~(z.effect_allele+z.other_allele).isin(['AT','TA','CG','GC'])]
  z=z[~((z.chromosome==6)&z.base_pair_location.between(26000000,34000000))];rows.append(z)
 z=pd.concat(rows).drop_duplicates('rs_id',keep=False);z=z.sort_values(['chromosome','base_pair_location'])
 d=pd.DataFrame(dict(SNP=z.rs_id,A1=z.effect_allele,A2=z.other_allele,Z=z.beta/z.standard_error,N=c['N_effective']))
 d.to_csv(output,sep='\t',index=False);pd.concat(local).to_csv(O/(a+'_two_snps.csv'),index=False)
 (O/(a+'_munge_qc.json')).write_text(json.dumps(dict(n_raw=nraw,n_retained=len(d),INFO='not present in original release; cannot apply INFO threshold',filters='HapMap3 LD-score weights, two cohorts, MAF>=.01, nonambiguous SNV, MHC exclusion, unique rsID')))
 print('MUNGED',a,len(d),'from',nraw,flush=True)
with cf.ThreadPoolExecutor(max_workers=2) as ex:list(ex.map(one,configs))
for typ,src,prefix in [('ld',P/'ldsc_reference/LDscore','LDscore.'),('weights',P/'ldsc_weights/1000G_Phase3_weights_hm3_no_MHC','weights.hm3_noMHC.')]:
 dest=O/typ;dest.mkdir(exist_ok=True)
 for f in src.iterdir():
  if f.is_file() and any(f.name.endswith(e) for e in ['.l2.ldscore.gz','.l2.M_5_50','.l2.M']):shutil.copy2(f,dest/f.name.replace(prefix,''))
