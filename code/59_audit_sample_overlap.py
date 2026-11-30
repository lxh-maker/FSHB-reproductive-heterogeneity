from pathlib import Path
import pandas as pd,numpy as np,json
root=Path('analysis_cache/reviewer_revision')
st=pd.read_excel(root/'outcome_atlas_supplement.xlsx',sheet_name='ST1',header=None).iloc[3:].copy()
st=st.iloc[:,:16]
st.columns=['icd10','source_trait','abbreviation','EstBB_cases','EstBB_controls','EstBB_N','FinnGen_R7_cases','FinnGen_R7_controls','FinnGen_R7_N','meta_cases','meta_controls','meta_N','lambda_gc','ldsc_intercept','rg_included','finngen_definition']
st=st.dropna(subset=['icd10'])
st['icd10']=st.icd10.astype(str).str.replace(' | ','/',regex=False).str.strip()
manifest=pd.read_csv(root/'disease_manifest.csv')
m=manifest[manifest.in_primary.astype(str).str.lower()=='true'].merge(st,on='icd10',how='left',validate='one_to_one')
for c in ['cases','controls','EstBB_cases','EstBB_controls','FinnGen_R7_cases','FinnGen_R7_controls','meta_cases','meta_controls','meta_N']:
    m[c]=pd.to_numeric(m[c],errors='raise')
assert len(m)==33 and m.source_trait.notna().all()
assert np.allclose(m.cases,m.meta_cases) and np.allclose(m.controls,m.meta_controls)
assert np.allclose(m.EstBB_cases+m.FinnGen_R7_cases,m.meta_cases)
assert np.allclose(m.EstBB_controls+m.FinnGen_R7_controls,m.meta_controls)
m['UKB_cases']=0;m['UKB_controls']=0;m['UKB_fraction']=0.0
m['protein_discovery_cohort']='UK Biobank PPP European discovery'
m['expected_primary_exposure_outcome_overlap_by_cohort_design']=0
m['overlap_note']='No UKB contribution in source ST1; participant IDs unavailable, zero inferred from separate cohort design, not directly measured.'
m['FinnGen_R7_fraction']=m.FinnGen_R7_N.astype(float)/m.meta_N
m['FinnGen_R12_validation']='Later-release, partially overlapping outcome validation; exact shared participant count unavailable.'
m.to_csv(root/'primary_outcome_cohort_overlap_audit.csv',index=False)
rows=[
dict(comparison='UKB PPP discovery vs 33 primary outcomes',exposure_cohorts='UKB PPP EUR',outcome_cohorts='EstBB + FinnGen R7',overlap='No shared source cohort; expected 0 by design',interpretation='Primary two-sample locus screen; exact participant IDs unavailable'),
dict(comparison='Protein discovery vs protein replication',exposure_cohorts='UKB PPP discovery 34,557',outcome_cohorts='UKB PPP replication 17,806',overlap='Source publication specifies nonoverlapping subsets',interpretation='Independent participants; same biobank and Olink platform'),
dict(comparison='Primary outcomes vs FinnGen R12',exposure_cohorts='EstBB + FinnGen R7',outcome_cohorts='FinnGen R12',overlap='Shared FinnGen cohort; exact overlap not recoverable',interpretation='Later-release comparison, not independent replication'),
dict(comparison='Hormone stage 1 vs protein discovery',exposure_cohorts='UKB PPP',outcome_cohorts='Hormone GWAS includes UKB and other cohorts',overlap='Possible UKB participant overlap; exact counts unknown',interpretation='Do not treat first-stage ratios as identified protein-to-hormone causal effects'),
dict(comparison='Hormone stage 1 vs stage 2 coefficient covariance',exposure_cohorts='Same hormone source GWAS',outcome_cohorts='EstBB + FinnGen reproductive GWAS',overlap='Unknown cross-estimate covariance',interpretation='rho scenarios only; no mediated fractions'),
dict(comparison='EUR protein discovery vs Asian/African fibroid lookup',exposure_cohorts='UKB PPP EUR',outcome_cohorts='Ancestry-specific multi-cohort fibroid meta-analysis including ancestry-specific UKB',overlap='No overlap expected across distinct ancestry strata; no IDs to verify',interpretation='Cross-ancestry outcome concordance, not independent mechanistic replication'),
dict(comparison='Ancestry-matched protein vs Asian/African fibroid outcomes',exposure_cohorts='UKB PPP EAS/CSA/AFR small subsets',outcome_cohorts='Asian/African fibroid meta-analysis may include corresponding UKB strata',overlap='Potential source-cohort overlap; participant fraction unknown',interpretation='Partially matched sensitivity; not fully independent external-cohort MR')]
pd.DataFrame(rows).to_csv(root/'validation_overlap_designs.csv',index=False)
print(m[['accession','icd10','EstBB_cases','FinnGen_R7_cases','UKB_fraction','FinnGen_R7_fraction']].to_string(index=False))
