# FSHB reproductive phenotype heterogeneity

Reproducible code, harmonized summary results, quality-control records and figure assets for the manuscript **Opposing reproductive disease associations and phenotype heterogeneity at the FSHB locus**.

## Study scope

This repository supports a summary-data analysis of 1,624 cis-pQTL-instrumented protein targets across 33 female reproductive outcomes. The central analysis evaluates whether the established FSHB locus follows one common reproductive-liability pattern or shows phenotype-dependent association heterogeneity. The repository includes the unrestricted screening results, allele-orientation audits, regional colocalization and fine-mapping outputs, Genomic SEM inputs and model results, external PCOS and BioBank Japan comparisons, infertility-subtype analyses, PheWAS results, cellular analyses and sensitivity checks.

The repository does **not** contain individual-level participant data, UK Biobank participant records or controlled-access source files. Source GWAS and pQTL data remain subject to the access terms of their original providers.

## Repository layout

| Path | Contents |
| --- | --- |
| `code/` | R, Python and PowerShell analysis scripts, numbered in approximate workflow order |
| `tables/` | Primary and sensitivity results, allele audits, overlap matrices and model inputs |
| `figures/` | Main figure assets in PNG, PDF and SVG formats |
| `supplementary/figures/` | Supplementary figure assets |
| `supplementary_table_index.csv` | Index and description of supplementary result families |
| `figure_alt_text.csv` | Accessibility text for main figures |
| `MANIFEST.sha256` | SHA-256 checksums for versioned repository files |
| `environment.yml` | Python environment specification |
| `R_PACKAGES.txt` | R and package versions used for the principal analyses |

## Key reproducibility files

- `tables/S4_all_53498_tests.tsv.gz`: all 53,498 primary screening comparisons.
- `tables/S43_delta_method_all_53498_tests.tsv.gz`: delta-method sensitivity results for the full screen.
- `tables/S17_*.csv` and `tables/S18_*.csv`: LDSC and Genomic SEM matrices, parameters and model sensitivities.
- `tables/S28_*.csv` and `tables/S29_*.csv`: independent PCOS evidence, allele audits and direction-heterogeneity analyses.
- `tables/S30_*.csv`: clinical infertility-subtype effects and colocalization results.
- `tables/S46_data_source_analysis_overlap_matrix.csv`: data-source and participant-overlap audit.
- `tables/S47_LD_reference_matching_audit.csv`: LD-reference matching and provenance audit.

## Reproduction

1. Create the Python environment with `conda env create -f environment.yml`.
2. Install the R packages listed in `R_PACKAGES.txt` using R 4.6.1 or a compatible release.
3. Obtain the public or controlled-access source summary data from the original providers. Accession and provenance information are recorded in the supplementary tables and code comments.
4. Run only the analysis modules relevant to the result being reproduced. Scripts are numbered by the historical workflow, but some later scripts are validation or manuscript-export utilities rather than prerequisites for every analysis.
5. Compare generated outputs with the versioned files in `tables/` and verify checksums with `MANIFEST.sha256`.

Because several source datasets are large or governed by provider-specific access terms, a single one-command rebuild from raw files is not provided. The committed harmonized result tables and complete screening outputs allow numerical audit of the reported findings without redistributing restricted source data.

## Main data sources

- UKB Pharma Proteomics Project pQTL summary data (Synapse UKB-PPP project).
- Female reproductive disease GWAS summary statistics, GCST90454202–GCST90454243.
- Female infertility subtype GWAS summary statistics, GCST90483463–GCST90483467.
- KARMA pQTL statistics, Zenodo record 8387905.
- FinnGen R12, BioBank Japan and published European and Chinese PCOS resources.
- Public cellular datasets GSE178451, GSE118127 and GSE202601.

Users must comply with each source provider's terms and cite the original studies when reusing source data.

## Interpretation boundary

The cis-pQTL evidence prioritizes an established regulatory locus. It does not by itself prove that circulating FSHB, intact FSH or another endocrine intermediate mediates the disease associations. Post-screen disease grouping and the six-diagnosis Genomic SEM model are exploratory, and participant overlap is explicitly documented.

## Citation

The manuscript is under preparation. Until a journal citation or archival DOI is available, cite this repository using `CITATION.cff` and include the repository URL and version tag.

## Authors and contact

- Xiaohan Liu, Shandong University of Traditional Chinese Medicine
- Yining Zhou, The Second Affiliated Hospital of Shandong University of Traditional Chinese Medicine

Repository questions can be raised through GitHub Issues. Journal correspondence details are provided in the manuscript.

## Licensing

Code is released under the MIT License. Original result tables and figures generated for this study are made available under CC BY 4.0, except where a file contains or derives from third-party material governed by the original provider's terms. See `DATA_LICENSE.md`.
