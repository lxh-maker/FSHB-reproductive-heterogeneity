from pathlib import Path
import pandas as pd,numpy as np,json
from scipy.stats import norm
P=Path('analysis_cache/upgrade_v3');O=P/'ancestry';gen=pd.read_csv(O/'FSHB_1000G_four_ancestry_genotypes.csv.gz',index_col=0);var=pd.read_csv(O/'FSHB_1000G_variant_alleles.csv');panel=pd.read_csv(O/'FSHB_1000G_sample_panel.csv');rows=[]
def export(name,ancestry,d,n,typ,notes):
 d=d.merge(var,on='rsid').drop_duplicates('rsid');same=(d.ea==d.alt)&(d.oa==d.ref);flip=(d.ea==d.ref)&(d.oa==d.alt);d=d[same|flip].copy();d['z']=np.where(d.ea==d.alt,d.beta/d.se,-d.beta/d.se)
 if name.startswith('BBJ'):
  d['z']=np.sign(d.z)*norm.isf(np.maximum(d.p_value,1e-300)/2)
 gs=gen.loc[d.rsid,panel.loc[panel.super_pop==ancestry,'sample']].to_numpy(float);f=np.nanmean(gs,axis=1)/2;keep=(np.minimum(f,1-f)>=.01)&(np.mean(np.isfinite(gs),axis=1)>=.95);d=d.iloc[np.flatnonzero(keep)].copy();gs=gs[keep];freq=f[keep];gs=np.where(np.isfinite(gs),gs,2*freq[:,None]);R=np.corrcoef(gs);d=d.reset_index(drop=True);d['reference_af_alt']=freq;d.to_csv(O/(name+'_variants.csv'),index=False);pd.DataFrame(R,index=d.rsid,columns=d.rsid).to_csv(O/(name+'_LD.csv.gz'))
 rows.append(dict(dataset=name,ancestry=ancestry,type=typ,n_model=n,n_reference=gs.shape[1],n_variants=len(d),maximum_abs_z=abs(d.z).max(),notes=notes))
for a,an in [('AFR','AFR'),('CSA','SAS'),('EAS','EAS')]:
 z=pd.read_csv(Path('analysis_cache/results/fshb_ancestry_regions')/('FSHB_'+a+'_100kb.tsv.gz'),sep='\t');z=z[z.INFO>=.8].merge(var[['rsid','position38']],left_on='GENPOS',right_on='position38');z=z.rename(columns={'ALLELE1':'ea','ALLELE0':'oa','BETA':'beta','SE':'se'});export('UKB_FSHB_'+a,an,z[['rsid','ea','oa','beta','se']],float(z.N.median()),'protein','Per-variant N varies; median N used; INFO>=.8; continental reference approximates ancestry')
for key in ['Endometriosis','Ovarian_Cyst','UF','Uterine_prolapse']:
 z=pd.read_csv(P/'results'/('BBJ_'+key+'_regional.csv')).rename(columns={'alt':'ea','ref':'oa','sebeta':'se','pvalue':'p_value'});ns={'Endometriosis':(1786,80975),'Ovarian_Cyst':(2896,79865),'UF':(14475,65733),'Uterine_prolapse':(423,82338)};a,b=ns[key];export('BBJ_'+key,'EAS',z[['rsid','ea','oa','beta','se','p_value']],4/(1/a+1/b),'disease','BBJ-only outcome; webpage precision; signed z from reported P; common reference-covered SNP set')
z=pd.read_csv(O/'GCST90461960_FSHB_100kb.tsv.gz',sep='\t').rename(columns={'effect_allele':'ea','other_allele':'oa','standard_error':'se'});export('Fibroid_AFR','AFR',z[['rsid','ea','oa','beta','se']],4/(1/5678+1/15760),'disease','AFR meta-analysis and continental reference; admixed LD mismatch possible')
z=pd.read_csv(P/'results/KARMA_FSHB_cis_pQTL.csv').rename(columns={'SNPID':'rsid','EA':'ea','0A':'oa','BETA':'beta','SE':'se'});z=z[z.rsid.isin(var.rsid)];export('KARMA_FSHB','EUR',z[['rsid','ea','oa','beta','se']],float(z.N.median()),'protein','Independent Olink cohort; variable N; EUR503 reference; common SNP set')
pd.DataFrame(rows).to_csv(O/'finemapping_dataset_design.csv',index=False)
ld=[]
for an,z in panel.groupby('super_pop'):
 g=gen.loc[['rs11031005','rs11031006'],z['sample']].to_numpy(float);ld.append(dict(ancestry=an,n_reference=g.shape[1],r=np.corrcoef(g)[0,1],r2=np.corrcoef(g)[0,1]**2))
pd.DataFrame(ld).to_csv(O/'two_variant_ancestry_LD.csv',index=False)
print(pd.DataFrame(rows).to_string(index=False))
