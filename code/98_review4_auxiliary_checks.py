"""Traceable allele, LDSC and empirical-null-correlation audits for revision 4."""
from pathlib import Path
import re,json
import numpy as np,pandas as pd
P=Path('analysis_cache/upgrade_v3');G=P/'genomicsem';O=Path('analysis_cache/review4');O.mkdir(exist_ok=True)
names=['Leiomyoma','PCOS','Endometriosis','Prolapse','OvarianCyst','Amenorrhea','Oligomenorrhea','Bleeding']
accs=pd.read_csv(G/'sample_size_design.csv').accession.tolist()
frames=[]
for i,(a,n) in enumerate(zip(accs,names)):
 d=pd.read_csv(G/(a+'.sumstats.gz'),sep='\t',usecols=['SNP','A1','A2','Z']).set_index('SNP')
 if i==0:ref=d[['A1','A2']];d=d.rename(columns={'Z':n});frames.append(d[[n]])
 else:
  d=d.join(ref,rsuffix='_ref',how='inner');same=d.A1.eq(d.A1_ref)&d.A2.eq(d.A2_ref);flip=d.A1.eq(d.A2_ref)&d.A2.eq(d.A1_ref)
  assert (same|flip).all();frames.append(pd.DataFrame({n:np.where(same,d.Z,-d.Z)},index=d.index))
z=pd.concat(frames,axis=1,join='inner').dropna()
weights=P/'ldsc_weights/1000G_Phase3_weights_hm3_no_MHC'
pos=pd.concat([pd.read_csv(f,sep='\t',usecols=['SNP','CHR','BP']) for f in weights.glob('*.ldscore.gz')]).drop_duplicates('SNP').set_index('SNP')
z=z.join(pos,how='inner');z=z[~((z.CHR==11)&z.BP.between(29200000,31300000))]
# A block is called nonassociated only if none of the 8 GWAS has |Z|>=3.8906
# (two-sided P<=1e-4) at any available HapMap3 SNP in that 1-Mb block.
# Selection and residual LD mean this is a sensitivity proxy, not an estimate
# of phenotypic correlation or of participant overlap.
z['block']=z.CHR.astype(str)+':'+(z.BP//1000000).astype(str)
z['maximum_abs_z']=z[names].abs().max(axis=1)
blockmax=z.groupby('block').maximum_abs_z.max();eligible=set(blockmax[blockmax<3.890591886].index)
null=z[z.block.isin(eligible)]
assert len(null)>5000,len(null)
c=null[names].corr();c.to_csv(O/'HyPr_empirical_null_Z_correlation.csv')
# Also report the selection sensitivity at a more permissive regional cutoff.
altblocks=set(blockmax[blockmax<4.417173413].index)
z[z.block.isin(altblocks)][names].corr().to_csv(O/'HyPr_empirical_null_Z_correlation_P1e5.csv')
qc={'common_SNPs_outside_FSHB':len(z),'nonassociated_blocks':len(eligible),'null_region_SNPs':len(null),'block_width_bp':1000000,'region_exclusion_P_any_trait':1e-4,'alternative_P':1e-5,'alternative_null_region_SNPs':int(z.block.isin(altblocks).sum()),'allele_alignment':'all Z scores aligned to first GWAS A1; incompatible allele pairs asserted absent','interpretation':'Descriptive composite error-correlation proxy for HyPrColoc sensitivity with full assumed disease overlap; not phenotypic correlation, not genetic correlation, not estimated overlap fraction. Region selection can attenuate estimates and LD remains.'}
(O/'HyPr_empirical_null_Z_design.json').write_text(json.dumps(qc,indent=2))
null.groupby('block').size().rename('n_snps').to_csv(O/'HyPr_nonassociated_region_inventory.csv')
# Add the published single-trait intercept SEs from the retained LDSC log.
log=(G/'eight_traits_ldsc.log').read_text(encoding='utf8',errors='replace')
vals=re.findall(r'(?m)^Intercept: ([\d.]+) \(([\d.]+)\)',log)
h=pd.read_csv(O/'LDSC_univariate_full.csv');assert len(vals)==8
h['intercept_SE_log_precision']=[float(x[1]) for x in vals];h['intercept_log_precision']=[float(x[0]) for x in vals]
h=h.merge(pd.read_csv(G/'sample_size_design.csv')[['accession','N_effective']],left_index=True,right_index=True)
h.to_csv(O/'LDSC_univariate_full.csv',index=False)
# Original data allele orientation is retained separately from display orientation.
raw=pd.read_csv(G/'two_snp_effective_scale.csv');aligned=pd.read_csv(O/'SEM_two_snps_C_A.csv')
q=raw[['SNP','A1','A2']].merge(aligned[['SNP','A1','A2']],on='SNP',suffixes=('_source','_display'));q['beta_sign_multiplier']=-1
ldvar=pd.read_csv('analysis_cache/ukbb_ld_fshb_100kb_variants.tsv',sep='\t').set_index('rsid')
ld=pd.read_csv('analysis_cache/ukbb_ld_fshb_100kb_matrix.tsv.gz',sep='\t',index_col=0)
ids=['rs11031005','rs11031006'];targets=['C','A'];sg=[]
for v,a in zip(ids,targets):
 assert a in [ldvar.loc[v,'allele1'],ldvar.loc[v,'allele2']]
 sg.append(1 if a==ldvar.loc[v,'allele2'] else -1)
r=float(ld.loc[ids[0],ids[1]]*sg[0]*sg[1])
q['UKB_LD_dosage_r_C_A']=r;q['interpretation']='Positive signed dosage LD supports concordant C/A orientation; this is not direct haplotype phasing.'
q.to_csv(O/'allele_orientation_audit.csv',index=False)
gen=pd.read_csv(P/'ancestry/FSHB_1000G_four_ancestry_genotypes.csv.gz',index_col=0)
var=pd.read_csv(P/'ancestry/FSHB_1000G_variant_alleles.csv').set_index('rsid');panel=pd.read_csv(P/'ancestry/FSHB_1000G_sample_panel.csv');rows=[]
for an,df in panel.groupby('super_pop'):
 g=gen.loc[ids,df['sample']].to_numpy(float)
 for i,(v,a) in enumerate(zip(ids,targets)):
  if var.loc[v,'alt']!=a:g[i]=2-g[i]
 rr=np.corrcoef(g)[0,1];rows.append(dict(ancestry=an,n_reference=g.shape[1],allele_rs11031005='C',allele_rs11031006='A',signed_r=rr,r2=rr**2))
pd.DataFrame(rows).to_csv(O/'two_variant_LD_C_A.csv',index=False)
# Separate proper model families; invalid fits are retained and flagged.
q=pd.read_csv(O/'SEM_model_QSNP_C_A.csv');fit=pd.read_csv(O/'SEM_model_fit_admissibility.csv')
q=q.merge(fit[['model','negative_residual','loading_above_one']],on='model')
q['unconstrained_admissible']=~(q.negative_residual|q.loading_above_one)
q['LOO_Bonferroni_12']=np.where(q.model.str.startswith('omit_'),np.minimum(q.Q_SNP_pval*12,1),np.nan)
q.to_csv(O/'SEM_model_QSNP_C_A.csv',index=False)
print(json.dumps(qc));print('SIGNED_C_A_LD',r)
