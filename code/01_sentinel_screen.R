suppressPackageStartupMessages({
  library(data.table)
  library(yaml)
})

project_path <- normalizePath(".", winslash = "/", mustWork = TRUE)
project_drive <- substr(project_path, 1L, 2L)
fread_tmpdir <- paste0(project_drive, "/ChatGPT/rtmp")
dir.create(fread_tmpdir, recursive = TRUE, showWarnings = FALSE)

cfg <- yaml::read_yaml("scripts/config.yaml")
args <- commandArgs(trailingOnly = TRUE)
input_dir <- if (length(args) >= 1L) {
  args[[1L]]
} else {
  "data/derived/sentinel_outcomes"
}
output_file <- if (length(args) >= 2L) {
  args[[2L]]
} else {
  "data/results/sentinel_mr_screen.tsv.gz"
}

harmonise_sentinel <- function(x) {
  required <- c(
    "effect_allele_exposure", "other_allele_exposure", "beta_exposure",
    "standard_error_exposure", "effect_allele_outcome",
    "other_allele_outcome", "beta_outcome", "standard_error_outcome"
  )
  missing <- setdiff(required, names(x))
  if (length(missing) > 0L) {
    stop(sprintf("Sentinel outcome file is missing: %s", paste(missing, collapse = ", ")))
  }

  x <- copy(x)
  same <- x$effect_allele_exposure == x$effect_allele_outcome &
    x$other_allele_exposure == x$other_allele_outcome
  flip <- x$effect_allele_exposure == x$other_allele_outcome &
    x$other_allele_exposure == x$effect_allele_outcome

  pair <- paste0(x$effect_allele_exposure, x$other_allele_exposure)
  palindromic <- pair %chin% c("AT", "TA", "CG", "GC")
  ambiguous <- palindromic &
    x$effect_allele_frequency_exposure > 0.42 &
    x$effect_allele_frequency_exposure < 0.58

  x <- x[(same | flip) & !ambiguous]
  flip_kept <- x$effect_allele_exposure == x$other_allele_outcome &
    x$other_allele_exposure == x$effect_allele_outcome
  x[flip_kept, `:=`(
    beta_outcome = -beta_outcome,
    effect_allele_frequency_outcome = 1 - effect_allele_frequency_outcome
  )]
  x
}

run_sentinel_screen <- function(files) {
  x <- rbindlist(
    lapply(files, function(path) fread(path, tmpdir = fread_tmpdir)),
    fill = TRUE,
    use.names = TRUE
  )
  x <- harmonise_sentinel(x)
  x <- x[
    is.finite(beta_exposure) & is.finite(standard_error_exposure) &
      standard_error_exposure > 0 & is.finite(beta_outcome) &
      is.finite(standard_error_outcome) & standard_error_outcome > 0
  ]
  x[, f_statistic := beta_exposure^2 / standard_error_exposure^2]
  x <- x[f_statistic >= cfg$mr$minimum_f_statistic]
  x[, `:=`(
    mr_beta = beta_outcome / beta_exposure,
    mr_se = abs(standard_error_outcome / beta_exposure)
  )]
  x[, `:=`(
    mr_p = 2 * pnorm(-abs(mr_beta / mr_se)),
    mr_or = exp(mr_beta),
    mr_or_lower = exp(mr_beta - 1.96 * mr_se),
    mr_or_upper = exp(mr_beta + 1.96 * mr_se),
    direction = fifelse(mr_beta > 0, "risk", "protective")
  )]
  x[, mr_fdr_within_outcome := p.adjust(mr_p, method = "BH"), by = outcome_accession]
  x[, mr_fdr_global := p.adjust(mr_p, method = "BH")]
  setorder(x, mr_fdr_global, mr_p)
  x
}

if (sys.nframe() == 0L) {
  files <- list.files(input_dir, pattern = "\\.tsv\\.gz$", full.names = TRUE)
  files <- files[file.info(files)$size > 20]
  if (length(files) == 0L) {
    stop("No non-empty sentinel outcome files are available yet")
  }
  result <- run_sentinel_screen(files)
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  fwrite(result, output_file, sep = "\t", compress = "gzip")
  message(sprintf("Wrote %s harmonised sentinel MR tests", nrow(result)))
}
