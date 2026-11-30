from pathlib import Path
import pandas as pd,numpy as np,json
P=Path('analysis_cache/upgrade_v3');O=P/'results'
# Upgrade the literature synthesis with original independent cohort statistics.
z=pd.read_csv(O/'cross_platform_published_evidence.csv');k=pd.read_csv(O/'KARMA_FSHB_sentinel_replication.csv');r=k[k.SNPID=='rs11031006'].iloc[0];idx=z.cohort=='KARMA';z.loc[idx,'effect_allele']=r.EA;z.loc[idx,'other_allele']=r['0A'];z.loc[idx,'beta']=r.BETA;z.loc[idx,'se']=r.SE;z.loc[idx,'p_pqtl']=r.P;z.loc[idx,'evidence_source']='Original KARMA public cis-pQTL (Zenodo 8387905), independently extracted';z['N_variant']=np.nan;z.loc[idx,'N_variant']=r.N;z.loc[idx,'note']='Same-direction rs11031006 A effect; cohort N=598, variant N=570; effect units not pooled with UKB';z.to_csv(O/'cross_platform_published_evidence.csv',index=False)
# A zero-PIP null fit has no top variant; do not assign the first row as a finding.
p=P/'ancestry/ancestry_susie_summary.csv';s=pd.read_csv(p);s.loc[s.max_PIP==0,'top_variant']=None
cs=pd.read_csv(P/'ancestry/ancestry_susie_credible_sets.csv');sizes=cs.groupby('dataset').apply(lambda x:';'.join(f'{k}:{len(a)}' for k,a in x.groupby('credible_set')),include_groups=False);s['credible_set_sizes']=s.dataset.map(sizes);s.to_csv(p,index=False)
# All donor tests must exclude unmeasured (not-called) peaks, rather than encode closure.
a=pd.read_csv(O/'ATAC_donor_pseudobulk.csv');assert a.loc[a.n_peaks==0,'gonado_CPM'].isna().all()
ph=pd.read_csv(O/'finngen_r12_full_phewas.csv');assert len(ph)==4940 and ph.pval.notna().all() and ph.groupby('rsid').size().eq(2470).all();assert not ph.duplicated(['rsid','phenocode']).any()
g=pd.read_csv(P/'genomicsem/six_trait_fixed_SNP.csv');assert len(g)==2 and (g.error==0).all() and (g.Z_smooth==0).all();f=pd.read_csv(P/'genomicsem/onefactor6_fit.csv').iloc[0];assert f.CFI>.95 and f.SRMR<.08
sr=pd.read_csv(P/'genomicsem/one_at_time_direct_SNP_effects.csv');assert len(sr)==12
q=pd.read_csv(O/'mvmr_conditional_strength.csv');assert len(q)==48 and q.conditional_F.max()<10
checks={'PheWAS_tests':len(ph),'PheWAS_variants':2,'PheWAS_endpoints_per_variant':2470,'genomicsem_commonfactor_QSNP_valid_fits':2,'GenomicSEM_six_factor_CFI':f.CFI,'GenomicSEM_six_factor_SRMR':f.SRMR,'single_direct_path_tests':len(sr),'MVMR_all_conditionally_weak':True,'KARMA_sentinel_N':int(r.N),'ATAC_no_missing_peak_as_zero':True,'ancestry_datasets':len(s),'main_manuscript_modified_this_upgrade':False}
(O/'upgrade_validation.json').write_text(json.dumps(checks,indent=2));print(json.dumps(checks,indent=2))
