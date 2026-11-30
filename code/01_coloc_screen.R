suppressPackageStartupMessages({
  library(data.table)
  library(yaml)
})

if (!requireNamespace("coloc", quietly = TRUE)) {
  stop("Package 'coloc' is required. Install it before running the screen.")
}

cfg <- yaml::read_yaml("scripts/config.yaml")
manifest <- data.table::fread(cfg$project$primary_manifest)
manifest <- manifest[in_primary == TRUE]

required_cols <- c("snp", "beta", "se", "effect_allele", "other_allele", "eaf", "p", "n")

validate_sumstats <- function(dt, label) {
  missing <- setdiff(required_cols, names(dt))
  if (length(missing) > 0) {
    stop(sprintf("%s is missing columns: %s", label, paste(missing, collapse = ", ")))
  }
  dt <- dt[is.finite(beta) & is.finite(se) & se > 0 & is.finite(p)]
  if (nrow(dt) < cfg$discovery$min_snps_per_locus) {
    stop(sprintf("%s has fewer than %s usable SNPs", label, cfg$discovery$min_snps_per_locus))
  }
  dt
}

harmonise_locus <- function(pqtl, outcome) {
  pqtl <- validate_sumstats(copy(pqtl), "pQTL")
  outcome <- validate_sumstats(copy(outcome), "outcome")
  merged <- merge(pqtl, outcome, by = "snp", suffixes = c("_p", "_o"))
  same <- merged$effect_allele_p == merged$effect_allele_o &
    merged$other_allele_p == merged$other_allele_o
  flip <- merged$effect_allele_p == merged$other_allele_o &
    merged$other_allele_p == merged$effect_allele_o
  merged <- merged[same | flip]
  merged[flip, `:=`(beta_o = -beta_o, eaf_o = 1 - eaf_o)]
  merged
}

run_coloc <- function(pqtl, outcome, outcome_type = "cc", case_fraction = NA_real_) {
  x <- harmonise_locus(pqtl, outcome)
  d1 <- list(
    beta = x$beta_p,
    varbeta = x$se_p^2,
    snp = x$snp,
    MAF = pmin(x$eaf_p, 1 - x$eaf_p),
    N = median(x$n_p, na.rm = TRUE),
    type = "quant"
  )
  d2 <- list(
    beta = x$beta_o,
    varbeta = x$se_o^2,
    snp = x$snp,
    MAF = pmin(x$eaf_o, 1 - x$eaf_o),
    N = median(x$n_o, na.rm = TRUE),
    type = outcome_type
  )
  if (outcome_type == "cc") d2$s <- case_fraction
  fit <- coloc::coloc.abf(dataset1 = d1, dataset2 = d2)
  list(summary = fit$summary, results = fit$results)
}

# The project deliberately does not fabricate a candidate protein here.
# Full pQTL access and region extraction must be completed before iterating
# over proteins, outcomes and both configured windows.
message("Colocalization functions loaded. Input summary-statistic regions are still required.")

