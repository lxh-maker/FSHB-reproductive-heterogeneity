from pathlib import Path
import hashlib,json,shutil,zipfile,sys,re,importlib.metadata as md
import numpy as np,pandas as pd
sys.path.insert(0,'analysis_cache/python_libs')
sys.stdout.reconfigure(encoding='utf8')
root=Path('analysis_cache/reviewer_revision');tables=Path('manuscript/tables');repro=Path('manuscript/reproducibility')
repro.mkdir(exist_ok=True)
mapping={'ld_regularization_summary.csv':'S12_LD_regularization_sensitivity.csv','multitrait_hyprcoloc_clusters.csv':'S13_multitrait_colocalization.csv','primary_outcome_cohort_overlap_audit.csv':'S14_sample_cohort_overlap.csv','validation_overlap_designs.csv':'S15_validation_designs.csv','hyprcoloc_two_variant_contributions.csv':'S16_HyPrColoc_variant_contributions.csv','ld_regularization_credible_sets.csv':'reviewer_LD_credible_sets.csv','ld_regularization_pips.csv.gz':'reviewer_LD_PIPs.csv.gz'}
for a,b in mapping.items():shutil.copy2(root/a,tables/b)
v={p:md.version(p) for p in ['numpy','pandas','scipy','matplotlib','anndata','h5py','requests','flatbuffers','openpyxl'] if md.packages_distributions().get(p) or p=='flatbuffers'}
v['python']=sys.version;v['R']='4.5.2';v['coloc']='5.2.3';v['susieR']='0.14.2';v['hyprcoloc']='0.0.2';v['HyPrColoc_RcppEigen']='0.3.3.9.3'
(repro/'environment_versions.json').write_text(json.dumps(v,indent=2),encoding='utf8')
ld=pd.read_csv(root/'ld_regularization_summary.csv');cs=pd.read_csv(root/'ld_regularization_credible_sets.csv')
assert len(ld)==20 and ld.converged_protein.all() and ld.converged_outcome.all()
core=cs[(cs.component=='protein')&cs.members.str.contains('rs11031006')]
assert len(core)==20 and (core.members=='rs11031005;rs11031006').all()
for trait in ['Endometriosis','Ovarian cyst']:assert (ld.loc[ld.trait==trait,'pp_h4_strict']>=.8).all()
for trait in ['Uterine leiomyoma','Menstrual bleeding abnormalities']:assert (ld.loc[ld.trait==trait,'pp_h4_strict']<.8).all()
hy=pd.read_csv(root/'multitrait_hyprcoloc_clusters.csv');assert hy.config.nunique()==7
ov=pd.read_csv(root/'primary_outcome_cohort_overlap_audit.csv');assert len(ov)==33 and (ov.UKB_fraction==0).all()
m=Path('manuscript/full_manuscript.md').read_text(encoding='utf8')
assert all(x not in m for x in ['0.367','0.212','0.410','testosterone stage two extraction was incomplete','systematic ridge sensitivity remains outstanding'])
assert all(x in m for x in ['Prior-sensitive multi-trait colocalization suggests local sharing','From regulatory variation to the FSH axis','100 testosterone instruments','42,568','28,330'])
abstract=m.split('## Abstract\n\n')[1].split('**Keywords:**')[0]
assert 'posterior probability 0.875' not in abstract and 'Prior-sensitive multi-trait' in abstract
assert len(abstract.split())<=300
assert '10.1038/s41591-026-04326-5' in m and '10.1097/MD.0000000000049148' in m
refblock=m.split('## References\n\n')[1].split('## Figure legends')[0]
assert len(re.findall(r'^\d+\. ',refblock,re.M))==27
figs=sorted(Path('manuscript/figures').glob('Figure*.png'));assert len(figs)==7
vs=pd.read_csv(root/'hyprcoloc_two_variant_contributions.csv');assert len(vs)==14 and np.allclose(vs.groupby('config').posterior_contribution.sum(),1)
report=dict(ld_models=20,all_converged=True,core_protein_set_stable=True,hyprcoloc_configs=7,overlap_audited_outcomes=33,primary_UKB_contribution=0,references=27,main_figures=7,abstract_words=len(abstract.split()),prior_sensitive_abstract=True,competitor_discussed=True,variant_contribution_rows=14,
    identified_causal_mediator=False,wet_lab_validation=False,author_declarations_complete=False,permanent_repository_published=False,docx_full_page_render_complete=False)
(repro/'revision_validation.json').write_text(json.dumps(report,indent=2),encoding='utf8')
files=list(Path('scripts').glob('*.py'))+list(Path('scripts').glob('*.R'))+list(Path('scripts').glob('*.ps1'))+[Path('scripts/config.yaml')]
files+=list(repro.glob('*'))+list(tables.glob('*.csv'))+list(tables.glob('*.md'))
files+=[root/'multitrait_betas.csv',root/'multitrait_ses.csv',root/'multitrait_alleles.csv',root/'disease_manifest.csv',root/'R_sessionInfo.txt',root/'HyPrColoc_sessionInfo.txt']
files+=[Path('manuscript/STROBE_MR_checklist.md'),Path('manuscript/reviewer_response_v2_zh.md')]
files=list(dict.fromkeys(p for p in files if p.is_file() and p.suffix!='.zip' and p.name!='file_checksums.json'))
archive=repro/'FSHB_analysis_code_review_revision.zip'
with zipfile.ZipFile(archive,'w',compression=zipfile.ZIP_DEFLATED) as z:
    for p in files:z.write(p,p.as_posix())
checks=[]
for p in [archive,Path('manuscript/full_manuscript.md'),Path('manuscript/FSHB_complete_manuscript.docx')]+figs+list(tables.glob('S1[2-6]*')):
    checks.append({'file':str(p),'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()})
(repro/'file_checksums.json').write_text(json.dumps(checks,indent=2),encoding='utf8')
shutil.copy2('manuscript/FSHB_complete_manuscript.docx','manuscript/FSHB_revised_after_review_v2.docx')
shutil.copy2('manuscript/full_manuscript.md','manuscript/full_manuscript_revised_after_review_v2.md')
with zipfile.ZipFile('manuscript/FSHB_main_figures_v2.zip','w',compression=zipfile.ZIP_DEFLATED) as z:
    for p in [p for p in Path('manuscript/figures').glob('Figure*.*') if p.suffix in ['.png','.pdf','.svg']]+[Path('manuscript/figures/figure_alt_text.json')]:z.write(p,p.name)
print(json.dumps(report,indent=2));print('ARCHIVE',archive.stat().st_size,'bytes')
