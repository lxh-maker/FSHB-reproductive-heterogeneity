#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(coloc)
})

cache <- "analysis_cache"
detail_dir <- file.path(cache, "fshb_coloc_details")
out_dir <- file.path(cache, "results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

ld_table <- fread(file.path(cache, "ukbb_ld_fshb_100kb_matrix.tsv"))
rsids <- ld_table[[1L]]
ld_full <- as.matrix(ld_table[, -1L])
storage.mode(ld_full) <- "double"
dimnames(ld_full) <- list(rsids, names(ld_table)[-1L])
if (!identical(rownames(ld_full), colnames(ld_full))) stop("LD row/column names differ")
variants <- fread(file.path(cache, "ukbb_ld_fshb_100kb_variants.tsv"))

outcomes <- data.table(
  accession = c("GCST90454204", "GCST90454213", "GCST90454215", "GCST90454221"),
  trait = c("Uterine leiomyoma", "Endometriosis", "Ovarian cyst", "Irregular menstruation"),
  cases = c(51378, 19588, 32208, 60359),
  controls = c(243913, 213669, 199850, 189515)
)
pqtl_n <- 33042

summary_rows <- list()
signal_rows <- list()

for (i in seq_len(nrow(outcomes))) {
  outcome <- outcomes[i]
  message("Running UKBB-LD SuSiE coloc: ", outcome$trait)
  x <- fread(file.path(detail_dir, sprintf("%s_gene_100kb_coloc_snps.tsv", outcome$accession)))
  x <- x[
    startsWith(rsid, "rs") & nchar(ALLELE0) == 1L & nchar(ALLELE1) == 1L &
      is.finite(BETA) & is.finite(SE) & SE > 0 &
      is.finite(beta_o) & is.finite(standard_error) & standard_error > 0
  ]
  x <- unique(x, by = "rsid")
  x <- merge(x, variants[, .(rsid, ld_allele1 = allele1, ld_allele2 = allele2)], by = "rsid")
  x <- x[ALLELE1 %in% c(ld_allele1, ld_allele2) & ALLELE0 %in% c(ld_allele1, ld_allele2)]
  x[, matrix_order := match(rsid, rsids)]
  setorder(x, matrix_order)

  ld <- ld_full[x$rsid, x$rsid, drop = FALSE]
  flip <- x$ALLELE1 != x$ld_allele2
  beta1 <- x$BETA
  beta2 <- x$beta_o
  beta1[flip] <- -beta1[flip]
  beta2[flip] <- -beta2[flip]

  min_eigen_raw <- min(eigen(ld, symmetric = TRUE, only.values = TRUE)$values)
  lambda_psd <- max(0, -min_eigen_raw / (1 - min_eigen_raw) + 1e-6)
  ld_psd <- (1 - lambda_psd) * ld + lambda_psd * diag(nrow(ld))
  dimnames(ld_psd) <- dimnames(ld)
  attr(ld_psd, "eigen") <- eigen(ld_psd, symmetric = TRUE)

  effective_n <- 4 / (1 / outcome$cases + 1 / outcome$controls)
  lambda_exposure <- susieR::estimate_s_rss(
    beta1 / x$SE, ld_psd, n = pqtl_n, method = "null-mle"
  )
  lambda_outcome <- susieR::estimate_s_rss(
    beta2 / x$standard_error, ld_psd, n = effective_n, method = "null-mle"
  )
  lambda_rss <- max(lambda_exposure, lambda_outcome)
  ld_final <- (1 - lambda_rss) * unclass(ld_psd) + lambda_rss * diag(nrow(ld_psd))
  dimnames(ld_final) <- dimnames(ld_psd)

  d1 <- list(
    beta = beta1, varbeta = x$SE^2, snp = x$rsid,
    N = pqtl_n, LD = ld_final, type = "quant", sdY = 1
  )
  d2 <- list(
    beta = beta2, varbeta = x$standard_error^2, snp = x$rsid,
    N = effective_n, LD = ld_final, type = "cc",
    s = outcome$cases / (outcome$cases + outcome$controls)
  )
  args <- list(L = 10, maxit = 1000, repeat_until_convergence = FALSE)
  s1 <- do.call(runsusie, c(list(d = d1), args))
  s2 <- do.call(runsusie, c(list(d = d2), args))
  fit <- coloc.susie(s1, s2, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5)
  strict <- coloc.susie(s1, s2, p1 = 1e-4, p2 = 1e-4, p12 = 1e-6)

  if (is.null(fit$summary) || !nrow(fit$summary)) {
    max_h4 <- max_h4_strict <- NA_real_
    n_shared <- n_shared_strict <- 0L
  } else {
    max_h4 <- max(fit$summary$PP.H4.abf, na.rm = TRUE)
    max_h4_strict <- max(strict$summary$PP.H4.abf, na.rm = TRUE)
    n_shared <- sum(fit$summary$PP.H4.abf >= 0.8, na.rm = TRUE)
    n_shared_strict <- sum(strict$summary$PP.H4.abf >= 0.8, na.rm = TRUE)
    signals <- merge(
      as.data.table(fit$summary),
      as.data.table(strict$summary)[, .(idx1, idx2, PP.H4.strict = PP.H4.abf)],
      by = c("idx1", "idx2"), all.x = TRUE
    )
    signals[, `:=`(accession = outcome$accession, trait = outcome$trait)]
    signal_rows[[length(signal_rows) + 1L]] <- signals
  }

  summary_rows[[length(summary_rows) + 1L]] <- data.table(
    accession = outcome$accession,
    trait = outcome$trait,
    n_ld_matched_variants = nrow(x),
    ld_reference = "UKBB-LD 337K British ancestry; chr11:30-33 Mb sparse block",
    raw_minimum_eigenvalue = min_eigen_raw,
    psd_ridge_lambda = lambda_psd,
    rss_lambda_exposure = lambda_exposure,
    rss_lambda_outcome = lambda_outcome,
    rss_lambda_used = lambda_rss,
    exposure_susie_converged = isTRUE(s1$converged),
    outcome_susie_converged = isTRUE(s2$converged),
    exposure_credible_sets = length(s1$sets$cs),
    outcome_credible_sets = length(s2$sets$cs),
    max_susie_coloc_pp_h4 = max_h4,
    max_susie_coloc_pp_h4_strict = max_h4_strict,
    shared_signal_pairs_pp_h4_ge_0_8 = n_shared,
    shared_signal_pairs_strict_ge_0_8 = n_shared_strict
  )
  saveRDS(
    list(exposure = s1, outcome = s2, coloc = fit, coloc_strict = strict),
    file.path(out_dir, sprintf("FSHB_%s_ukbb_ld_100kb_susie_coloc.rds", outcome$accession)),
    compress = "gzip"
  )
}

summary <- rbindlist(summary_rows, fill = TRUE)
fwrite(summary, file.path(out_dir, "fshb_ukbb_ld_100kb_susie_coloc_summary.csv"))
if (length(signal_rows)) {
  fwrite(rbindlist(signal_rows, fill = TRUE), file.path(out_dir, "fshb_ukbb_ld_100kb_susie_coloc_signals.csv"))
}

lines <- c(
  "# FSHB multi-signal colocalization with UKBB-LD",
  "",
  "The FSHB +/-100 kb analyses used the public UKBB-LD reference derived from 337,000 British-ancestry UK Biobank participants. The downloaded sparse block was subset to rsIDs shared with each pQTL-outcome pair. A small ridge correction restored positive definiteness before trait-specific RSS mismatch regularization.",
  "",
  "| Outcome | Variants | RSS lambda (exposure/outcome) | Credible sets (exposure/outcome) | Max PP.H4 | Strict max PP.H4 |",
  "|---|---:|---:|---:|---:|---:|"
)
for (i in seq_len(nrow(summary))) {
  z <- summary[i]
  lines <- c(lines, sprintf(
    "| %s | %d | %.3f / %.3f | %d / %d | %s | %s |",
    z$trait, z$n_ld_matched_variants, z$rss_lambda_exposure, z$rss_lambda_outcome,
    z$exposure_credible_sets, z$outcome_credible_sets,
    ifelse(is.na(z$max_susie_coloc_pp_h4), "—", sprintf("%.3f", z$max_susie_coloc_pp_h4)),
    ifelse(is.na(z$max_susie_coloc_pp_h4_strict), "—", sprintf("%.3f", z$max_susie_coloc_pp_h4_strict))
  ))
}
lines <- c(
  lines, "",
  "These results use a large ancestry-matched reference panel rather than individual-level LD from each outcome cohort; they therefore improve on the 503-sample 1000 Genomes sensitivity analysis but are not literally in-sample LD."
)
writeLines(lines, file.path(out_dir, "fshb_ukbb_ld_100kb_susie_coloc_summary.md"), useBytes = TRUE)
print(summary)
