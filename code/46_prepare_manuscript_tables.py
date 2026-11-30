"""Prepare manuscript tables directly from saved analysis outputs."""
from pathlib import Path
import json
import pandas as pd
from scipy.stats import norm

SOURCE = Path('D:/ChatGPT/共病')
DEST = Path('manuscript/tables')
DEST.mkdir(parents=True, exist_ok=True)
screen = pd.read_csv(SOURCE / 'data/results/sentinel_mr_screen_refined_all_primary.tsv.gz', sep='\t')
hits = screen[screen.mr_fdr_global < 0.05].copy()
assert len(screen) == 53498 and screen.protein_id.nunique() == 1624
assert len(hits) == 35 and hits.target_symbol.nunique() == 22
assert screen.outcome_accession.nunique() == 33 and hits.outcome_accession.nunique() == 16

meta_cols = ['outcome_accession', 'outcome_trait', 'outcome_group', 'outcome_cases', 'outcome_controls']
s1 = screen[meta_cols].drop_duplicates().sort_values('outcome_accession')
coverage = screen.groupby('outcome_accession').agg(tested_targets=('protein_id', 'nunique'), tested_pairs=('protein_id', 'size'))
s1 = s1.merge(coverage, on='outcome_accession')
s1.to_csv(DEST / 'S1_outcomes_and_coverage.csv', index=False)

cols = ['target_symbol', 'outcome_accession', 'outcome_trait', 'rsid', 'effect_allele_exposure',
        'beta_exposure', 'standard_error_exposure', 'f_statistic', 'mr_or', 'mr_or_lower',
        'mr_or_upper', 'mr_p', 'mr_fdr_global']
hits[cols].to_csv(DEST / 'S2_global_fdr_associations.csv', index=False)
screen[screen.target_symbol == 'FSHB'][cols].sort_values('outcome_accession').to_csv(DEST / 'S3_FSHB_all_33_outcomes.csv', index=False)
screen.to_csv(DEST / 'S4_all_53498_tests.tsv.gz', sep='\t', index=False, compression='gzip')

summary = hits.groupby('target_symbol').agg(outcomes=('outcome_accession', 'nunique'), minimum_fdr=('mr_fdr_global', 'min'))
summary['risk_associations'] = hits.assign(risk=hits.mr_beta > 0).groupby('target_symbol').risk.sum()
summary['inverse_associations'] = summary.outcomes - summary.risk_associations
summary.sort_values(['outcomes', 'minimum_fdr'], ascending=[False, True]).to_csv(DEST / 'Table1_discovery_proteins.csv')

root = Path('analysis_cache/results')
for source, target in [
    ('fshb_ukbb_ld_credible_sets.csv','S5_FSHB_credible_sets.csv'),
    ('fshb_ukbb_ld_variant_pips.csv','S6_FSHB_variant_PIPs.csv'),
    ('fshb_unified_gwas_catalog_phewas.csv','S7_curated_phenotype_associations.csv'),
    ('public_single_cell_celltype_expression.csv','S8_single_cell_expression.csv'),
    ('public_single_cell_pseudobulk_cpm.csv','S9_donor_pseudobulk.csv'),
    ('fshb_hormone_two_step_mediation.csv','S10_exploratory_hormone_paths.csv'),
]:
    pd.read_csv(root / source).to_csv(DEST / target, index=False)

# Diagnostic only: assess the effect of observed heterogeneity on the IVW SE.
# These calculations do not repair instrument dependence or prove mediation.
mr = pd.read_csv(root / 'hormone_to_gynecologic_mr.csv')
mr = mr[mr.method == 'IVW fixed effect'].copy()
mr['se_multiplicative_random_effect'] = mr.se * (mr.q / mr.q_df).clip(lower=1).pow(0.5)
mr['p_multiplicative_random_effect'] = 2 * norm.sf(abs(mr.beta / mr.se_multiplicative_random_effect))
mr.to_csv(DEST / 'S11_hormone_heterogeneity_sensitivity.csv', index=False)

audit = dict(tests=len(screen), tested_protein_targets=screen.protein_id.nunique(),
             tested_outcomes=screen.outcome_accession.nunique(), significant_pairs=len(hits),
             significant_proteins=hits.target_symbol.nunique(), significant_outcomes=hits.outcome_accession.nunique())
Path('manuscript/verified_counts.json').write_text(json.dumps(audit, indent=2), encoding='utf-8')
print(json.dumps(audit, indent=2))
print(mr[(mr.hormone == 'LH') & (mr.outcome == 'Uterine leiomyoma')][['beta','se','q','q_p','se_multiplicative_random_effect','p_multiplicative_random_effect']].to_string(index=False))
