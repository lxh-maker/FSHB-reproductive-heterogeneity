from pathlib import Path
import shutil,json,re
import pandas as pd,numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
O=Path('manuscript/review4');T=O/'tables';F=O/'supplementary/figures';U=Path('analysis_cache/upgrade_v3');R=U/'results';G=Path('analysis_cache/review4');V=Path('analysis_cache/reviewer_revision')
index=[]
def copy(src,name,family,description):
 dst=T/name;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(src,dst);index.append(dict(table=family,file=name,description=description))
for f in Path('manuscript/tables').glob('*'):
 if f.is_file():copy(f,f.name,re.match(r'(S\d+)',f.name)[1] if re.match(r'(S\d+)',f.name) else 'Legacy audit','Original result table; original source directions retained unless otherwise identified')
# Replace the mixed native-direction S13 by a complete, explicitly labelled scenario family.
legacy=pd.read_csv(V/'multitrait_hyprcoloc_clusters.csv');legacy['scenario_type']='working independence or assumed correlation stress test'
emp=pd.read_csv(G/'HyPr_empirical_clusters.csv');emp['scenario_type']='empirical null-region composite proxy; full disease overlap assumed'
inter=pd.read_csv(R/'hyprcoloc_LDSC_clusters.csv');inter['config']='intercept_proxy_prior_'+inter.prior_c.astype(str);inter['scenario_type']='normalized LDSC intercept composite proxy; full disease overlap assumed'
allhy=pd.concat([legacy,emp,inter],ignore_index=True);allhy.to_csv(T/'S13_multitrait_colocalization.csv',index=False)
copy(G/'HyPr_empirical_two_variant_contributions.csv','S13_empirical_variant_contributions.csv','S13','Full two-candidate contributions for every empirical scenario returned cluster')
for file in ['HyPr_empirical_null_Z_correlation.csv','HyPr_empirical_null_Z_correlation_P1e5.csv','HyPr_empirical_null_Z_design.json','HyPr_nonassociated_region_inventory.csv','HyPr_empirical_matrix_QC.csv']:
 copy(G/file,'S13_'+file,'S13','Empirical null-region sensitivity input or design; not phenotypic correlation or measured overlap')
for file in ['LDSC_effective_error_correlation.csv','LDSC_error_correlation_qc.csv']:copy(R/file,'S13_'+file,'S13','LDSC intercept proxy, not genetic S supplied as trait correlation')
for file in ['S.csv','V.csv','I.csv','N.csv','S_Stand.csv','V_Stand.csv','sample_size_design.csv']:copy(U/'genomicsem'/file,'S17_'+file,'S17','Complete genome-wide covariance, sampling covariance, intercept or effective-sample input')
for file in ['LDSC_univariate_full.csv','LDSC_genetic_correlations_full.csv','SEM_all_model_parameters.csv','SEM_model_fit_admissibility.csv','allele_orientation_audit.csv','two_variant_LD_C_A.csv','SEM_two_snps_C_A.csv']:
 copy(G/file,'S17_'+file,'S17','Full SEM and LDSC audit, standardized loadings/SE and residuals included')
pars=pd.read_csv(G/'SEM_all_model_parameters.csv').query("model=='six_trait'")
pars.to_csv(T/'S17_six_diagnosis_loadings_and_residuals.csv',index=False);index.append(dict(table='S17',file='S17_six_diagnosis_loadings_and_residuals.csv',description='Six-diagnosis standardized-genotype loadings with supplied SE and unstandardized residual variance/SE; factor variance fixed at one'))
for file in ['SEM_model_QSNP_C_A.csv','SEM_boundary_QSNP_C_A.csv','SEM_boundary_fit.csv','SEM_boundary_parameters.csv']:copy(G/file,'S18_'+file,'S18','All Q_SNP models, nominal and 12-test sensitivity, invalid or boundary fits retained')
FIVE=Path('analysis_cache/direction_axis_v5/five_trait_sem')
for file in ['five_factor_fit.csv','five_factor_parameters.csv','five_QSNP_C_A.csv','five_LDSC_univariate.csv','five_S.csv','five_V.csv','five_I.csv','five_N.csv','five_two_snps_C_A.csv','MenopausalSymptoms_FinnGenR12_qc.json']:
 if (FIVE/file).exists():copy(FIVE/file,'S18_five_trait_'+file,'S18','Literature-structure five-trait sensitivity using later-release FinnGen R12 other menopausal disorders; not an exact independent replication')
copy(G/'SEM_joint_paths_C_A.csv','S19_joint_direct_paths_C_A.csv','S19','Exploratory selected direct paths, harmonized C/A orientation')
one=pd.read_csv(U/'genomicsem/one_at_time_direct_SNP_effects.csv');one['source_A1']=one.A1;one['source_A2']=one.A2;one['source_est']=one.est;one['source_Z_Estimate']=one.Z_Estimate
for c in ['est','Z_Estimate']:one[c]=-one[c]
one['A1']=one.SNP.map({'rs11031005':'C','rs11031006':'A'});one['A2']=one.SNP.map({'rs11031005':'T','rs11031006':'G'});one.to_csv(T/'S19_all_screened_direct_paths_C_A.csv',index=False);index.append(dict(table='S19',file='S19_all_screened_direct_paths_C_A.csv',description='All 12 screened paths, native source direction retained in explicitly named columns; fitted direction C/A'))
copy(R/'KARMA_FSHB_sentinel_replication.csv','S20_KARMA_complete_candidate_comparisons.csv','S20','All nominated KARMA candidate comparisons; normalization scale distinct from UKB')
for f in ['BBJ_independent_sentinel_validation.csv']:
 copy(R/f,'S21_'+f,'S21','Complete eight-test BBJ family including null disease comparisons')
copy(U/'ancestry/BBJ_cross_ancestry_ABF_coloc.csv','S21_BBJ_cross_ancestry_ABF.csv','S21','All BBJ cross-ancestry ABF hypotheses under both priors')
for f in ['finngen_r12_full_phewas.csv','finngen_r12_phewas_summary.csv','finngen_r12_phewas_denominator.csv','two_variant_phewas_concordance.csv']:
 copy(R/f,'S22_'+f,'S22','Complete phenome denominator and all results, classified reproductive and other/unclassified')
ph=pd.read_csv(R/'finngen_r12_full_phewas.csv');ph[~ph.female_reproductive & (ph.fdr_global<.05)].to_csv(T/'S22_other_or_unclassified_FDR_results.csv',index=False)
for f in ['ATAC_donor_pseudobulk.csv','ATAC_donor_specificity_tests.csv','ATAC_local_peaks.csv','atac_analysis_design.json','multiome_depth_adjusted_associations.csv','multiome_local_associations.csv','multiome_RNA_cluster_annotations.csv']:
 copy(R/f,'S23_'+f,'S23','Donor-level accessibility and one-donor multiome context; missing called peaks remain missing')
copy(R/'FSHB_motif_allele_predictions.csv','S24_all_motif_predictions.csv','S24','All scanned motif profiles and both alleles; computational annotation')
for f in ['ancestry_susie_summary.csv','ancestry_susie_credible_sets.csv','finemapping_dataset_design.csv','two_variant_ancestry_LD.csv']:
 copy(U/'ancestry'/f,'S25_'+f,'S25','All ancestry-specific fits including no-credible-set outcomes; native allele LD table clearly labelled')
copy(R/'cross_platform_published_evidence.csv','S26_cross_platform_evidence.csv','S26','Published cross-platform evidence including FSHB-subunit nulls; missing effect orientation not imputed')
for f in ['mvmr_conditional_strength.csv','mvmr_estimates.csv','mvmr_exposure_matrix.csv','mvmr_leave_one_out.csv','mvmr_QA_sensitivity.csv','mvmr_union_ld_audit.csv']:
 copy(R/f,'S27_'+f,'S27','Complete MVMR weak-instrument, Q_A, LD and covariance sensitivity results')
pd.DataFrame(index).to_csv(O/'supplementary_table_index.csv',index=False)
# Verified opposite-direction comparison and rejected independence labels.
D=Path('analysis_cache/independent_direction')
for file in ['Day2015_PCOS_all_arms_A.csv','Day2015_cohort_audit.json','Independent_direction_PCOS_and_all_BBJ.csv','Day2018_two_candidates_PARTLY_OVERLAPPING.csv','PCOS2025_independence_audit.json','PCOS2025_ST14_candidate_rows_NATIVE_ORIENTATION.csv']:
 if (D/file).exists():copy(D/file,'S28_'+file,'S28','Independent published PCOS sentinel evidence, full clinical arms, and explicit audits rejecting partially overlapping resources')
D5=Path('analysis_cache/direction_axis_v5')
for file in ['all_33_diseases_per_rs11031006_A.csv','primary_group_contrast_GLS.csv','grouped_random_effects_descriptive.csv','group_contrast_leave_one_disease_out.csv','extended_direction_spectrum_per_A.csv','extended_group_contrast_secondary.csv','PCOS_external_evidence_per_A.csv','PCOS_diagnostic_criteria_overlap_sensitivity.csv','external_opposite_direction_contrasts.csv','tier1_external_disease_evidence.csv','tier2_amenorrhea_oligomenorrhea_anovulation.csv','tier3_quantitative_triangulation.csv']:
 if (D5/file).exists():copy(D5/file,'S29_'+file,'S29','Complete bidirectional-axis analysis, including null, overlapping, quantitative and leave-one-diagnosis-out results')
pd.DataFrame(index).to_csv(O/'supplementary_table_index.csv',index=False)
pc=pd.read_csv(D5/'PCOS_external_evidence_per_A.csv');keep=['Day2015 23andMe','Day2015 Rotterdam follow-up','Day2015 NIH follow-up','Day2015 deduplicated combined','Korean2020','Zhao2025 Chinese-only meta-analysis'];pc=pc[pc.study.isin(keep)].copy();fig,ax=plt.subplots(figsize=(8.0,5.0),layout='constrained')
for i,r in enumerate(pc.itertuples()):
 primary=r.study in ['Day2015 deduplicated combined','Zhao2025 Chinese-only meta-analysis'];nominal=r.study=='Korean2020';color='#D55E00' if primary else ('#999999' if nominal else '#0072B2');ax.errorbar(r.OR,i,xerr=np.array([[r.OR-r.CI_lower],[r.CI_upper-r.OR]]),fmt='D' if primary else 'o',color=color,capsize=3)
ax.set_yticks(range(len(pc)),['23andMe discovery','Rotterdam follow-up*','NIH follow-up*','Day2015 deduplicated','Korean 2020†','Chinese 2025']);ax.invert_yaxis();ax.axvline(1,color='gray',ls='--');ax.set_xlabel('PCOS OR per rs11031006-A (95% CI)');ax.set_title('S9  External PCOS evidence and diagnostic-source audit',loc='left',fontsize=11);ax.text(.02,-.18,'* share deCODE participants; † nominal in its original 12-locus context',transform=ax.transAxes,fontsize=8)
for e in ['png','pdf','svg']:fig.savefig(F/('S9_independent_PCOS_source.'+e),dpi=450 if e=='png' else None,bbox_inches='tight')
plt.close(fig)
# A compact figure includes all returned memberships; colors refer to returned
# cluster order within each model, not fixed biological groups across models.
configs=['default_independence','prior_c_0.01','prior_c_0.005','overlap_rho_0.2','overlap_rho_0.5','empirical_P1e4_prior_0.02','empirical_P1e4_prior_0.01','empirical_P1e4_prior_0.005','intercept_proxy_prior_0.02','intercept_proxy_prior_0.005']
labs=['Independence · 0.02','Independence · 0.01','Independence · 0.005','Assumed rho 0.20','Assumed rho 0.50','Null-region proxy · 0.02','Null-region proxy · 0.01','Null-region proxy · 0.005','Intercept proxy · 0.02','Intercept proxy · 0.005']
traits=['FSHB','Leiomyoma','PMOS_historical_PCOS','Endometriosis','Genital_prolapse','Ovarian_cyst','Amenorrhea','Oligomenorrhea','Menstrual_bleeding'];m=np.zeros((len(configs),9));first=[]
for i,c in enumerate(configs):
 rows=allhy[allhy.config.eq(c)]
 assert len(rows),c
 first.append(float(rows.iloc[0].posterior_prob))
 for r in rows.itertuples():
  if pd.isna(r.posterior_prob):continue
  for t in str(r.traits).split(', '):
   if t in traits:m[i,traits.index(t)]=r.iteration if r.posterior_prob>=.8 else 3
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False})
fig=plt.figure(figsize=(8.1,7.0),layout='constrained');gs=fig.add_gridspec(2,1,height_ratios=[1.3,1]);a=fig.add_subplot(gs[0]);a.imshow(m,aspect='auto',interpolation='none',vmin=0,vmax=3,cmap=ListedColormap(['#e6e6e6','#0072B2','#009E73','#D55E00']));a.set_yticks(range(len(labs)),labs,fontsize=9);a.set_xticks(range(9),['FSHB','Leiomyoma','PMOS','Endometriosis','Prolapse','Ovarian\ncyst','Amenorrhea','Oligomenorrhea','Bleeding'],rotation=35,ha='right',fontsize=9);a.set_title('A  Returned memberships under correlation sensitivities',loc='left',fontsize=11,pad=30);a.legend(handles=[Patch(color=c,label=l) for c,l in [('#0072B2','Cluster 1, PP≥0.80'),('#009E73','Cluster 2, PP≥0.80'),('#D55E00','PP<0.80'),('#e6e6e6','Not retained')]],ncol=2,loc='lower center',bbox_to_anchor=(.5,1),fontsize=8,frameon=False)
a=fig.add_subplot(gs[1]);a.scatter(first,range(len(labs)),c=['#0072B2' if x>=.8 else '#D55E00' for x in first],s=32);a.set_yticks(range(len(labs)),labs,fontsize=9);a.invert_yaxis();a.axvline(.8,color='gray',ls='--');a.set_xlim(.7,1.01);a.set_xlabel('Posterior probability of first returned cluster');a.set_title('B  Posterior values refer to different memberships',loc='left',fontsize=11)
for e in ['png','pdf','svg']:fig.savefig(F/('S2_HyPrColoc_complete_sensitivity.'+e),dpi=450 if e=='png' else None,bbox_inches='tight')
plt.close(fig)
scores=pd.concat([pd.read_csv(V/'hyprcoloc_two_variant_contributions.csv'),pd.read_csv(G/'HyPr_empirical_two_variant_contributions.csv')]);scores.to_csv(T/'S13_two_variant_contributions_combined.csv',index=False)
keys=['default_independence','prior_c_0.01','prior_c_0.005','overlap_rho_0.2','overlap_rho_0.5','empirical_P1e4_prior_0.02','empirical_P1e4_prior_0.01','empirical_P1e4_prior_0.005'];sl=labs[:8]
z=scores[scores.config.isin(keys)&scores.cluster_iteration.eq(1)].pivot(index='config',columns='rsid',values='posterior_contribution').reindex(keys)
fig,ax=plt.subplots(figsize=(7.6,4.8),layout='constrained');y=np.arange(len(keys));ax.barh(y,z.rs11031005,color='#0072B2',label='rs11031005');ax.barh(y,z.rs11031006,left=z.rs11031005,color='#D55E00',label='rs11031006');ax.set_yticks(y,sl,fontsize=9);ax.invert_yaxis();ax.set_xlim(0,1.02);ax.set_xlabel('Contribution within first returned cluster');ax.legend(loc='lower center',bbox_to_anchor=(.5,1.01),ncol=2,frameon=False,fontsize=9);ax.set_title('S8  Candidate contributions change with cluster assumptions',loc='left',fontsize=11,pad=28)
for e in ['png','pdf','svg']:fig.savefig(F/('S8_candidate_contributions.'+e),dpi=450 if e=='png' else None,bbox_inches='tight')
plt.close(fig)
supp='''# Supplementary methods and results

## Scope and file index

The main manuscript retains donor-level human expression and endocrine pathway results. Supplementary Tables S1–S29 contain complete analysis families, source provenance and sensitivity results, including null, weak-instrument, inadmissible and nonestimable outcomes. The machine-readable supplementary_table_index.csv maps every file to its family; table numbers refer to families and can comprise several CSV files. Original source directions are retained where explicitly labelled, while presentation SNP effects are aligned to rs11031005-C and rs11031006-A.

## Genomic SEM model diagnostics

The six-diagnosis measurement model used a unit-variance latent factor and DWLS. Table S17 supplies all six loadings, Genomic SEM standardized-genotype SEs, unstandardized residual variances/SEs, complete S/V/I/N matrices and genetic correlations with delta-method SEs. All six residual point estimates were positive, with maximum standardized loading 0.9644; cyst residual variance was close to zero and uncertain. This qualifies the global model fit rather than demonstrates a precisely estimated cyst-specific component.

The original eight-diagnosis fit is retained despite poor fit and smoothing warnings. The two-factor structural/ovulatory model had apparently good global fit but a negative PCOS residual in the unconstrained fit; imposing a positive boundary left a loading slightly above one. Neither was used as a clean confirmed factor structure. Six leave-one-diagnosis-out models and both SNPs were retained. In the leiomyoma omission, the unconstrained cyst residual was −0.000407 and standardized loading 1.00845. Constraining its variance to ≥10⁻⁶ placed the estimate at that bound and left loading 1.00411. The nominal Q_SNP remained strong, but this boundary-sensitive fit was not counted as an admissible independent robustness check. Omitting historical PCOS gave the weakest heterogeneity (rs11031006 P=0.00536), which fails 0.05/12 Bonferroni. Table S18 distinguishes raw P values, conservative omission-family correction, warnings and all boundary fits.

The prior five-trait model included menopausal symptoms in addition to leiomyoma, endometriosis, ovarian cyst and menorrhagia. Our structural sensitivity used those four primary outcomes plus FinnGen R12 other menopausal disorders as an operational fifth trait. This later-release phenotype differs from the original menopausal-symptom definition and partly overlaps the R7 source, so it is not an exact or independent replication. The one-factor fit was CFI=0.9945 and SRMR=0.0333; all residual estimates were positive. rs11031006-A retained Q_SNP=32.31 (4 df; P=1.65×10⁻⁶). Source bleeding definitions also differ from narrowly defined menorrhagia. Table S18 contains the complete five-trait LDSC matrices, loadings and both candidate tests. All direct-path screening remained post hoc; Table S19 contains all screened paths and the selected joint model.

## HyPrColoc correlation interpretation

The developer vignette (https://jrs95.github.io/hyprcoloc/articles/hyprcoloc.html) distinguishes marginal trait correlations, SNP LD and sample-overlap proportions. Genetic covariance S is not phenotype covariance, V is not a trait-correlation matrix, and the LDSC intercept I can summarize a composite of sampling overlap, residual phenotype correlation and intercept contributions. Consequently none was substituted as a formally calibrated three-part HyPrColoc correction.

Working independence, assumed 0.20/0.50 full-overlap stress tests, normalized-intercept proxies and null-region Z-correlation proxies are reported separately. Empirical proxies were computed on allele-aligned common HapMap3 SNPs outside FSHB and 1-Mb blocks containing a P≤10⁻⁴ association in any of eight outcomes; 814,048 SNPs and 1,987 blocks remained. The P≤10⁻⁵ alternative retained 1,016,940 SNPs. These are descriptive correlation proxies under an operational unit disease-overlap assumption. They do not estimate true participant overlap or remove uncertainty from phenotype correlation. Selection can attenuate correlation and SNP LD remains. Table S13 records all matrices, block counts, repair amounts, every returned cluster, dropped trait and candidate score. Scores refer to the cluster being fitted, and changes are not estimates for a fixed eight-disease set.

## Human accessibility and multiome analysis

Six GSE178451 donors supplied filtered peak matrices; the paired HF1 RNA–ATAC library represented an already counted donor. GRCh38 candidate peaks were called in HFA1, HFA2 and HMA1. Peak absence from a filtered feature list was recorded unmeasured, not chromatin closure. RNA clusters and ATAC label transfer excluded FSHB or its ±100-kb region from identity construction. ATAC labels were predictions rather than original author annotations; confidence/distance filtering left many nuclei uncertain. Filtered matrices lacked raw fragments for a full TSS-enrichment and fragment-quality reanalysis.

Donor contrasts required at least twenty predicted gonadotroph and twenty comparator cells with an evaluable peak. Only two donors were eligible at the enhancer (both positive, one-sided P=0.25), and three at the FSHB promoter (three positive, P=0.125). These results do not establish cell-type-specific enhancer accessibility. The paired-library analysis retained 14,279 nuclei, including 4,699 classified gonadotrophs, from one donor. Depth- and RNA-cluster-adjusted rank associations in gonadotrophs were 0.0262 for enhancer–FSHB RNA and −0.00844 for enhancer–promoter accessibility. These are weak descriptive within-donor links, not biological replication, physical chromatin contact or a validated peak-to-gene connection. Donor genotypes were unavailable, so allele-specific accessibility was not tested (Table S23).

JASPAR scanning used a pseudocount of 0.8 per base, uniform background, both strands and maximum overlapping scores. At the nominated human NR5A1 site, rs11031006 G-to-A increased the score from 9.2777 to 14.1793 bits. The reference and alternate words were TTCAGGGTCAA and TTCAAGGTCAA. The rs11031005 score change occurred at a much weaker site. All scanned TF profiles and background tails remain in Table S24; tails are single-site, uncorrected scan annotations. None is a new binding-affinity or occupancy measurement.

## Complete endocrine sensitivity

Tables S10–S11 and the strengthening-prefixed tables contain all sixteen random-effects hormone estimates, fixed-effect comparisons, heterogeneity, weighted median, MR-Egger, LD pruning, leave-one-out and product-covariance scenarios. Ovarian-cyst testosterone and all estradiol comparisons were not significant; bleeding testosterone did not survive FDR. Strong LH–leiomyoma heterogeneity removed its earlier fixed-effect significance. Product directions incompatible with positive mediation are retained. No mediated proportions are reported.

Table S27 contains all three-hormone MVMR coefficients and Q_A estimates at exposure-error correlations −0.25, 0, 0.25 and 0.50. Every conditional F was below ten. Neither nominal adjusted coefficients nor apparently acceptable Q_A establishes identification with such weak conditional instruments. These results are a limitation of the mediation hypothesis, not independent hormone validation.

## External and ancestry comparisons

Table S20 distinguishes total KARMA N=598 from sentinel N=570 and preserves the original Olink normalization units. Table S21 lists both candidates across all four BBJ outcomes and both cross-ancestry ABF priors. Rounded BBJ web values are not reconstructed as full-precision measurements. BBJ does not overlap EstBB or FinnGen discovery cohorts, but it contributes to the Asian fibroid meta-analysis shown for context. Regional ABF does not receive the same strength label as sentinel association replication.

All nine ancestry-specific SuSiE fits are in Table S25, including no-credible-set results. The continental LD references approximate the source ancestries; admixture and sample-size limitations remain. The lower African LD between candidates did not resolve the locus with weak protein data. Table S26 separates FSHB-subunit and FSH-complex measurements. It retains deCODE/Fenland nulls and unavailable coefficients/alleles without imputing direction or combining incompatible scales.

## Complete phenome reporting

Table S22 contains exactly 4,940 tests: 2,470 phenotypes for each candidate, with no duplicated variant–phenotype records and no missing P values. The global Bonferroni threshold is 1.01215×10⁻⁵. Forty-two significant variant–endpoint rows represent twenty-one unique reproductive endpoints. Other/unclassified endpoints contain five global-FDR associations per variant but none at Bonferroni. The classification is an explicit label/code rule rather than proof of tissue-specific action; broad genitourinary codes are not automatically treated as specific reproductive disease. FinnGen overlap, nested definitions and strong candidate LD limit independence.

## External opposite-direction disease comparison

The original Day et al. PCOS report (Nature Communications 2015;6:8464; doi:10.1038/ncomms9464) defines Table 1 alleles as risk/effect allele, other allele and effect frequency. The rs11031006 row is A/G/0.14. Published ORs are 1.11 (1.05–1.18; P=2.9×10⁻⁴) in 23andMe discovery, 1.25 (1.14–1.37; P=4.4×10⁻⁶) in Rotterdam-criteria follow-up, 1.29 (1.11–1.52; P=0.0014) in NIH-criteria follow-up, and 1.16 (1.11–1.22; P=1.3×10⁻⁹) in the combined nonoverlapping sample. The combined cohort has 7,229 cases and 181,645 controls, including 2,045 nonoverlapping follow-up cases. The two clinical arms overlap at deCODE and are not independent evidence units to pool again.

Named source cohorts are 23andMe, deCODE, Rotterdam and Boston, separate from EstBB/FinnGen and BBJ. Independence is inferred from source provenance, without matching individual identities. The combined published PCOS estimate is counted once and contrasted with BBJ-only endometriosis/fibroid effects using the same A allele. This is external concordance of a nominated sentinel, not newly generated GWAS statistics, independent full-region colocalization or proof of a shared circulating mediator. Published rounded OR/CI and P are preserved; any CI-derived SE in the audit is approximate and is not substituted for an original full-precision SE or used to recalculate the published P.

The downloaded 2018 Cambridge PCOS resource contains EGCUT/EstBB and overlapping Day2015 cohorts and is not labelled fully independent. In contrast, the 2025 Chinese-only file contains four Chinese cohorts and no EstBB, FinnGen, UKB or BBJ. Its exact source row reports rs11031006-G OR=0.62788 (SE=0.0428; P=1.564×10⁻²⁷); reciprocal alignment gives A OR=1.59266 (95% CI 1.46451–1.73203). The independent Korean estimate is directionally concordant but nominal after its original 12-locus context. Table S28 retains provenance audits and Table S29 contains the full aligned evidence hierarchy. No independent amenorrhea/oligomenorrhea replication is inferred from PCOS.

The post-hoc disease-axis contrast used three proliferative diagnoses and three ovulatory/menstrual-absence diagnoses. The LDSC-intercept proxy GLS difference was 0.25272 log odds (SE=0.01828; P=1.79×10⁻⁴³); independence gave 0.25609 (SE=0.01640). Every leave-one-diagnosis-out contrast remained positive and significant, but residual proliferative-group heterogeneity was strong. Random-effects group summaries are descriptive because diseases are not exchangeable study replications. The extended sensitivity adds bleeding and non-FDR-significant anovulatory infertility and is separately labelled. Table S29 also retains the FinnGen R12 oligomenorrhea null and all quantitative-trait limitations.

## Supplementary figure legends

**Figure S1. Full LD-repair sensitivity overview.** Explicit minimum–maximum probabilities across repairs and both protein candidates; source data are Table S12. The main figure retains the substantive hierarchy rather than five overlapping line series.

**Figure S2. HyPrColoc membership sensitivity.** A, Every returned cluster membership in ten representative scenarios. Blue and green refer to first and second returned clusters within each scenario, not fixed biological groups across scenarios; orange indicates a cluster PP<0.80. Gray denotes no retained assignment. B, Posterior of the first returned cluster, whose membership differs across models. Complete additional prior, threshold, uniform and alternative-null-cutoff scenarios are in Table S13. No scenario estimates actual participant overlap.

**Figure S3. Bonferroni-significant reproductive phenotypes.** Twenty-one unique nested endpoints, showing both linked variants per C/A allele. This is a subset display of the complete 4,940-test family; all tests and other/unclassified FDR findings are in Table S22 and Figure S7.

**Figure S4. Complete human cellular marker results.** Within-donor target-minus-comparator expression for pituitary and both ovarian datasets, with original normal/disease-adjacent status. Null or inconsistent INHA/LHCGR and the small first ovarian FSHR sample remain displayed. Expression scales differ by dataset.

**Figure S5. Complete hormone overview.** Sixteen hormone–outcome random-effects IVW estimates with instrument counts. The confidence intervals include heterogeneity inflation. Corresponding sensitivities and weak MVMR results are in Tables S10–S11 and S27.

**Figure S6. Accessibility and motif context.** A, Evaluable donors at promoter and enhancer among six retrieved donors, with nonsignificant donor-level P values. B, NR5A1 PWM score in reference and A sequences. Neither panel demonstrates a human gonadotroph-specific enhancer, peak-to-FSHB physical link or allele-specific accessibility.

**Figure S7. Complete FinnGen PheWAS.** All 2,470 tests for each candidate, sorted by phenotype code. Orange denotes the predefined reproductive label class; blue denotes other/unclassified phenotypes. The dashed line is the global 0.05/4,940 threshold. The display includes nonsignificant results rather than a default nominal-only response.

**Figure S8. Candidate variant contributions.** Proportions assigned to rs11031005 and rs11031006 in the first returned cluster under independence, assumed-correlation and empirical-null-proxy scenarios. Each row is conditional on that scenario's different cluster; the remaining contribution is negligible in these first clusters. Full other-cluster scores are retained in Table S13.

**Figure S9. External PCOS evidence and diagnostic-source audit.** rs11031006-A ORs are shown for the Day2015 arms and deduplicated result, the independent Chinese-only meta-analysis and the smaller Korean study. The two clinical Day2015 arms overlap at deCODE and are not re-pooled. The Korean estimate is nominal in its original 12-locus setting. PCOS retains the source studies' historical diagnostic definitions.
'''
(O/'supplementary/Supplementary_methods_results.md').write_text(supp,encoding='utf8')
assets={str(i):n for i,n in enumerate(['S1_LD_repair_sensitivity','S2_HyPrColoc_complete_sensitivity','S3_significant_PheWAS','S4_all_cell_markers','S5_hormone_sensitivity_overview','S6_accessibility_and_motif','S7_complete_PheWAS','S8_candidate_contributions','S9_independent_PCOS_source'],1)}
(O/'supplementary/figure_assets.json').write_text(json.dumps(assets,indent=2))
salt={'1':'Strict multi-signal colocalization ranges across five LD repairs preserve support for endometriosis and ovarian cyst, with both protein candidates retained.','2':'Memberships and first-cluster posterior probabilities change under independence, assumed correlation, empirical-null and intercept proxies; the fixed eight-diagnosis cluster is not robust.','3':'Two linked candidate coefficients across twenty-one Bonferroni-significant reproductive endpoints, which contain nested diagnoses and are not independent replications.','4':'All donor-level marker contrasts in human pituitary and two ovarian datasets, including null or inconsistent ovarian INHA, LHCGR and the first small FSHR sample.','5':'All sixteen hormone-to-outcome random-effects estimates, with heterogeneous LH and testosterone comparisons and nonsignificant estradiol results retained.','6':'Only two enhancer and three promoter donors support an evaluable contrast, with nonsignificant donor tests. The NR5A1 score change is a sequence prediction, not measured occupancy.','7':'All 2470 phenotype tests per candidate with reproductive and other/unclassified categories; the global Bonferroni threshold is shown and nonsignificant tests retained.','8':'Posterior contributions of the two candidates change across first-cluster configurations; contributions are conditional on different cluster memberships.','9':'All external PCOS estimates point to risk per rs11031006-A. Day2015 diagnostic arms overlap, Chinese 2025 is independently sourced, and Korean 2020 is nominal in its original multiple-testing setting.'}
(O/'supplementary/figure_alt_text.json').write_text(json.dumps(salt,indent=2))
print('SUPPLEMENTARY_TABLE_FILES',len(index),'FIGURES',len(assets))
