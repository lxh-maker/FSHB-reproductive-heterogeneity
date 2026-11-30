# Table index for the revised manuscript

The single-cell and hormone methods, primary results, interpretation and actual Figures 5 and 7 remain in the main manuscript. These machine-readable tables provide the underlying numerical records; they do not replace those main-text sections.

S1–S7 and Table 1 retain the original discovery, regional and curated-phenotype results. S8 and S9 retain the original cell-level and pseudobulk summaries for traceability; the donor-level files below are the current inferential results.

S10 now contains the completed LD-pruned hormone MR results, including testosterone, multiplicative random-effects uncertainty, heterogeneity, weighted median, MR-Egger and 16-test FDR. S11 now contains the updated pathway-product covariance scenarios. Previous versions are retained in `archive_before_strengthening`; the old mediated fractions must not be used with the revised manuscript.

S12 contains all 20 LD regularization comparisons; the separate reviewer LD credible-set and PIP tables retain variant-level results. S13 contains all seven HyPrColoc configurations, including unretained/dropped traits and prior-sensitive clusters. S14 audits the EstBB/FinnGen R7 contributions to every primary outcome; S15 separates validation designs and their overlap limitations.

S16 contains the two candidate variants' within-cluster posterior contributions, extracted directly from each HyPrColoc fit and checked against the returned leading-variant contribution. Figure 6 now displays the S13 membership/probability sensitivities and S16 contributions; the former Figure 6 evidence table is archived.

| Current file prefix or name | Contents |
| --- | --- |
| strengthening_single_cell_donor_tests | Primary 13-test donor-level family, normal-only and female-only sensitivities |
| strengthening_single_cell_donor_contrasts | Per-donor target versus other cell contrasts and eligible cell counts |
| strengthening_single_cell_human_celltype_expression | Descriptive cell-type expression and detection |
| strengthening_human_pituitary_donor_coverage | Donor, sex, contributing study and tissue status |
| strengthening_pituitary_leave_one_study_out | FSHB localization after excluding each contributing study |
| strengthening_hormone_ld_selection_audit | Kept variants and reasons for exclusions |
| strengthening_hormone_ld_pairs | Genotype-based pairwise LD comparisons during clumping |
| strengthening_hormone_ld_pruned_instruments | Instruments after LD clumping and before outcome harmonization |
| strengthening_hormone_ld_harmonised | Outcome-specific instruments after harmonization |
| strengthening_hormone_ld_mr_results | Same current analysis as S10 |
| strengthening_hormone_ld_leave_one_out | Each single-instrument omission |
| strengthening_hormone_indirect_covariance_sensitivity | Same current analysis as S11; no mediated proportions |

Primary FDR families differ between the discovery screen (53,498), cellular localization (13), and endocrine analyses (16). They must not be interchanged. Expression scales differ between the pituitary viewer and count-derived ovarian analysis. Bootstrap intervals are descriptive with small donor samples.
