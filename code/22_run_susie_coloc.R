#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(coloc)
})

args <- commandArgs(trailingOnly = TRUE)
project_root <- if (length(args) >= 1L) args[[1L]] else "."
setwd(project_root)

results_dir <- file.path("data", "results")
ld_dir <- file.path("data", "raw", "ld_reference", "1000g_highcov_eur_unrelated")
analysis_tmp <- file.path(Sys.getenv("SystemDrive", unset = "C:"), "tmp", "codex_ld")
dir.create(analysis_tmp, recursive = TRUE, showWarnings = FALSE)

targets <- list(
  FSHB = list(chromosome = "11", detail_dir = "FSHB_coloc_details"),
  FGF5 = list(chromosome = "4", detail_dir = "FGF5_coloc_details"),
  RSPO3 = list(chromosome = "6", detail_dir = "RSPO3_coloc_details")
)
sig <- fread(file.path(results_dir, "sentinel_all_primary_significant_pairs.csv"))
summary_rows <- list()
signal_rows <- list()

for (protein in names(targets)) {
  spec <- targets[[protein]]
  wide <- fread(file.path(results_dir, sprintf("%s_coloc_summary_wide.csv", protein)))
  wide <- wide[passes_both_strict == TRUE]
  if (!nrow(wide)) next
  ld_path <- file.path(
    ld_dir, sprintf("%s_chr%s_1000g_eur_ld_reference.rds", protein, spec$chromosome)
  )
  if (!file.exists(ld_path)) stop("Missing LD reference: ", ld_path)
  ref <- readRDS(ld_path)

  for (i in seq_len(nrow(wide))) {
    z <- wide[i]
    message("Running SuSiE coloc: ", protein, " - ", z$accession)
    detail_path <- file.path(
      results_dir, spec$detail_dir,
      sprintf("%s_gene_500kb_coloc_snps.tsv.gz", z$accession)
    )
    x <- fread(detail_path, tmpdir = analysis_tmp)
    x <- x[
      nchar(ALLELE0) == 1L & nchar(ALLELE1) == 1L &
        is.finite(BETA) & is.finite(SE) & SE > 0 &
        is.finite(beta_o) & is.finite(standard_error) & standard_error > 0
    ]
    x[, variant_key := paste(
      spec$chromosome, GENPOS, pmin(ALLELE0, ALLELE1), pmax(ALLELE0, ALLELE1), sep = ":"
    )]
    x <- unique(x, by = "variant_key")
    x <- merge(x, ref$variants, by = "variant_key")
    x <- x[
      (ALLELE1 == alt & ALLELE0 == ref) |
        (ALLELE1 == ref & ALLELE0 == alt)
    ]
    if (nrow(x) < 100L) stop("Too few LD-matched variants for ", protein, " ", z$accession)
    setorder(x, GENPOS)

    dosage <- ref$alt_dosage[x$variant_key, , drop = FALSE]
    flip <- x$ALLELE1 == x$ref
    dosage[flip, ] <- 2 - dosage[flip, , drop = FALSE]
    for (j in seq_len(nrow(dosage))) {
      missing <- !is.finite(dosage[j, ])
      if (any(missing)) dosage[j, missing] <- mean(dosage[j, !missing])
    }
    keep <- apply(dosage, 1L, sd) > 0
    dosage <- dosage[keep, , drop = FALSE]
    x <- x[keep]
    ld <- cor(t(dosage))
    ld[!is.finite(ld)] <- 0
    diag(ld) <- 1
    dimnames(ld) <- list(x$variant_key, x$variant_key)

    meta <- sig[target_symbol == protein & outcome_accession == z$accession][1L]
    effective_n <- 4 / (1 / meta$outcome_cases + 1 / meta$outcome_controls)
    attr(ld, "eigen") <- eigen(ld, symmetric = TRUE)
    lambda_exposure <- susieR::estimate_s_rss(
      x$BETA / x$SE, ld, n = as.numeric(meta$pqtl_sample_size), method = "null-mle"
    )
    lambda_outcome <- susieR::estimate_s_rss(
      x$beta_o / x$standard_error, ld, n = as.numeric(effective_n), method = "null-mle"
    )
    lambda_used <- max(lambda_exposure, lambda_outcome)
    message(sprintf(
      "  RSS mismatch lambda: exposure=%.4f, outcome=%.4f; using %.4f",
      lambda_exposure, lambda_outcome, lambda_used
    ))
    ld_regularized <- (1 - lambda_used) * unclass(ld) + lambda_used * diag(nrow(ld))
    dimnames(ld_regularized) <- dimnames(ld)
    d1 <- list(
      beta = x$BETA,
      varbeta = x$SE^2,
      snp = x$variant_key,
      N = as.numeric(meta$pqtl_sample_size),
      LD = ld_regularized,
      type = "quant",
      sdY = 1
    )
    d2 <- list(
      beta = x$beta_o,
      varbeta = x$standard_error^2,
      snp = x$variant_key,
      N = as.numeric(effective_n),
      LD = ld_regularized,
      type = "cc",
      s = meta$outcome_cases / (meta$outcome_cases + meta$outcome_controls)
    )

    susie_args <- list(L = 10, maxit = 1000, repeat_until_convergence = FALSE)
    s1 <- do.call(runsusie, c(list(d = d1), susie_args))
    s2 <- do.call(runsusie, c(list(d = d2), susie_args))
    fit <- coloc.susie(s1, s2, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5)
    fit_strict <- coloc.susie(s1, s2, p1 = 1e-4, p2 = 1e-4, p12 = 1e-6)

    summary <- fit$summary
    summary_strict <- fit_strict$summary
    if (is.null(summary) || !nrow(summary)) {
      max_h4 <- NA_real_
      max_h4_strict <- NA_real_
      shared_signals <- 0L
      shared_signals_strict <- 0L
    } else {
      max_h4 <- max(summary$PP.H4.abf, na.rm = TRUE)
      max_h4_strict <- max(summary_strict$PP.H4.abf, na.rm = TRUE)
      shared_signals <- sum(summary$PP.H4.abf >= 0.8, na.rm = TRUE)
      shared_signals_strict <- sum(summary_strict$PP.H4.abf >= 0.8, na.rm = TRUE)
      signal <- merge(
        as.data.table(summary),
        as.data.table(summary_strict)[, .(idx1, idx2, PP.H4.strict = PP.H4.abf)],
        by = c("idx1", "idx2"), all.x = TRUE
      )
      signal[, `:=`(protein = protein, accession = z$accession, trait = z$trait)]
      signal_rows[[length(signal_rows) + 1L]] <- signal
    }

    summary_rows[[length(summary_rows) + 1L]] <- data.table(
      protein = protein,
      accession = z$accession,
      trait = z$trait,
      n_ld_matched_variants = nrow(x),
      ld_reference_samples = ncol(dosage),
      rss_lambda_exposure = lambda_exposure,
      rss_lambda_outcome = lambda_outcome,
      rss_lambda_used = lambda_used,
      exposure_susie_converged = isTRUE(s1$converged),
      outcome_susie_converged = isTRUE(s2$converged),
      exposure_credible_sets = length(s1$sets$cs),
      outcome_credible_sets = length(s2$sets$cs),
      max_susie_coloc_pp_h4 = max_h4,
      max_susie_coloc_pp_h4_strict = max_h4_strict,
      shared_signal_pairs_pp_h4_ge_0_8 = shared_signals,
      shared_signal_pairs_strict_ge_0_8 = shared_signals_strict,
      abf_pp_h4_500kb = z$pp_h4_gene_500kb,
      abf_pp_h4_strict_500kb = z$pp_h4_strict_p12_gene_500kb
    )
    saveRDS(
      list(exposure = s1, outcome = s2, coloc = fit, coloc_strict = fit_strict),
      file.path(results_dir, sprintf("%s_%s_susie_coloc.rds", protein, z$accession)),
      compress = "gzip"
    )
  }
}

summary <- rbindlist(summary_rows, fill = TRUE)
fwrite(summary, file.path(results_dir, "recurrent_strict_pairs_susie_coloc_summary.csv"))
if (length(signal_rows)) {
  signals <- rbindlist(signal_rows, fill = TRUE)
  fwrite(signals, file.path(results_dir, "recurrent_strict_pairs_susie_coloc_signals.csv"))
}
print(summary)
