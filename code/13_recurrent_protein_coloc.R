#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(coloc)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L || length(args) > 4L) {
  stop("Usage: Rscript scripts/13_recurrent_protein_coloc.R <project_root> <protein> <chromosome_pqtl.gz> [output_prefix]")
}
project_root <- args[[1L]]
protein <- toupper(args[[2L]])
pqtl_arg <- args[[3L]]
output_prefix <- if (length(args) == 4L) args[[4L]] else protein
if (!dir.exists(project_root)) stop("Project root does not exist: ", project_root)
setwd(project_root)
if (!file.exists(pqtl_arg)) stop("pQTL file does not exist: ", pqtl_arg)
pqtl_path <- pqtl_arg

supported <- c("FGF5", "RSPO3", "TFPI", "FSHB")
if (!protein %in% supported) stop("Supported proteins: ", paste(supported, collapse = ", "))

sig_path <- file.path("data", "results", "sentinel_all_primary_significant_pairs.csv")
sig <- fread(sig_path)
sig <- sig[target_symbol == protein]
if (nrow(sig) == 0L) stop("No globally significant primary pairs found for ", protein)

meta_cols <- c(
  "chromosome", "gene_start", "gene_end", "rsid", "grch38_position",
  "effect_allele_exposure", "other_allele_exposure"
)
for (col in meta_cols) {
  vals <- unique(sig[[col]])
  if (length(vals) != 1L) stop("Inconsistent ", col, " for ", protein)
}
chromosome <- as.integer(sig$chromosome[[1L]])
target_chromosome <- chromosome
gene_start <- as.integer(sig$gene_start[[1L]])
gene_end <- as.integer(sig$gene_end[[1L]])
sentinel_rsid <- sig$rsid[[1L]]
sentinel_position <- as.integer(sig$grch38_position[[1L]])
sentinel_effect_allele <- sig$effect_allele_exposure[[1L]]
sentinel_other_allele <- sig$other_allele_exposure[[1L]]

outcomes <- unique(sig[, .(
  accession = outcome_accession,
  trait = outcome_trait,
  cases = as.integer(outcome_cases),
  controls = as.integer(outcome_controls)
)])
setorder(outcomes, accession)

windows <- data.table(
  window = c("gene_100kb", "gene_500kb"),
  start = c(gene_start - 100000L, gene_start - 500000L),
  end = c(gene_end + 100000L, gene_end + 500000L)
)

region_dir <- file.path("data", "derived", "pqtl_regions", protein)
result_dir <- file.path("data", "results")
detail_dir <- file.path(result_dir, sprintf("%s_coloc_details", output_prefix))
dir.create(region_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(detail_dir, recursive = TRUE, showWarnings = FALSE)
analysis_tmp <- file.path(Sys.getenv("SystemDrive", unset = "C:"), "tmp", "codex_coloc")
dir.create(analysis_tmp, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(analysis_tmp)) stop("Could not create ASCII-only temporary directory: ", analysis_tmp)

message("Reading ", protein, " chr", chromosome, " pQTL summary statistics...")
pqtl <- fread(pqtl_path, sep = " ", showProgress = TRUE, tmpdir = analysis_tmp)
required_pqtl <- c("CHROM", "GENPOS", "ID", "ALLELE0", "ALLELE1", "A1FREQ", "N", "BETA", "SE", "LOG10P")
if (!all(required_pqtl %in% names(pqtl))) stop("Unexpected pQTL columns")
pqtl <- pqtl[
  CHROM == chromosome & is.finite(GENPOS) & is.finite(BETA) & is.finite(SE) & SE > 0 &
    is.finite(A1FREQ) & A1FREQ > 0 & A1FREQ < 1 & is.finite(N)
]
pqtl[, p_value := 10^(-LOG10P)]
pqtl[p_value < .Machine$double.xmin, p_value := .Machine$double.xmin]
pqtl[, variant_key := paste(CHROM, GENPOS, pmin(ALLELE0, ALLELE1), pmax(ALLELE0, ALLELE1), sep = ":")]
setorder(pqtl, GENPOS)

for (i in seq_len(nrow(windows))) {
  w <- windows[i]
  fwrite(
    pqtl[GENPOS >= w$start & GENPOS <= w$end],
    file.path(region_dir, sprintf("%s_pqtl_%s.tsv.gz", protein, w$window)),
    sep = "\t"
  )
}

sentinel <- pqtl[
  GENPOS == sentinel_position &
    ALLELE1 == sentinel_effect_allele & ALLELE0 == sentinel_other_allele
]
if (nrow(sentinel) != 1L) stop("Expected exactly one sentinel row for ", sentinel_rsid, "; found ", nrow(sentinel))

harmonise <- function(p, o) {
  o <- o[
    chromosome == target_chromosome & is.finite(base_pair_location) & is.finite(beta) &
      is.finite(standard_error) & standard_error > 0 &
      is.finite(effect_allele_frequency) & effect_allele_frequency > 0 & effect_allele_frequency < 1
  ]
  o[, variant_key := paste(
    chromosome, base_pair_location,
    pmin(effect_allele, other_allele), pmax(effect_allele, other_allele), sep = ":"
  )]
  setorder(o, p_value)
  o <- unique(o, by = "variant_key")
  x <- merge(p, o, by = "variant_key", suffixes = c("_p", "_o"))
  if ("beta" %in% names(x)) setnames(x, "beta", "beta_o")
  same <- x$ALLELE1 == x$effect_allele & x$ALLELE0 == x$other_allele
  flip <- x$ALLELE1 == x$other_allele & x$ALLELE0 == x$effect_allele
  x <- x[same | flip]
  x[, flipped_outcome := flip[same | flip]]
  x[flipped_outcome == TRUE, `:=`(
    beta_o = -beta_o,
    effect_allele_frequency = 1 - effect_allele_frequency
  )]
  x
}

run_one <- function(x, case_fraction, p12) {
  d1 <- list(
    beta = x$BETA, varbeta = x$SE^2, snp = x$variant_key, position = x$GENPOS,
    MAF = pmin(x$A1FREQ, 1 - x$A1FREQ), N = as.numeric(round(median(x$N))),
    sdY = 1, type = "quant"
  )
  d2 <- list(
    beta = x$beta_o, varbeta = x$standard_error^2, snp = x$variant_key,
    position = x$base_pair_location,
    MAF = pmin(x$effect_allele_frequency, 1 - x$effect_allele_frequency),
    N = as.numeric(round(median(x$n))), s = case_fraction, type = "cc"
  )
  coloc.abf(d1, d2, p1 = 1e-4, p2 = 1e-4, p12 = p12)
}

rows <- list()
for (j in seq_len(nrow(outcomes))) {
  out <- outcomes[j]
  outcome_path <- file.path(
    "data", "derived", "outcome_regions", protein,
    sprintf("%s_%s_500kb.tsv.gz", out$accession, protein)
  )
  if (!file.exists(outcome_path)) stop("Missing outcome region: ", outcome_path)
  o <- fread(outcome_path, tmpdir = analysis_tmp)
  case_fraction <- out$cases / (out$cases + out$controls)

  for (i in seq_len(nrow(windows))) {
    w <- windows[i]
    p <- pqtl[GENPOS >= w$start & GENPOS <= w$end]
    o_window <- o[base_pair_location >= w$start & base_pair_location <= w$end]
    x <- harmonise(p, o_window)
    if (nrow(x) < 50L) stop(sprintf("Only %s harmonised variants for %s %s", nrow(x), out$accession, w$window))

    default_fit <- run_one(x, case_fraction, p12 = 1e-5)
    strict_fit <- run_one(x, case_fraction, p12 = 1e-6)
    sm <- default_fit$summary
    sms <- strict_fit$summary
    top_p <- x[which.min(p_value_p)]
    top_o <- x[which.min(p_value_o)]
    sentinel_x <- x[
      GENPOS == sentinel_position &
        ALLELE1 == sentinel_effect_allele & ALLELE0 == sentinel_other_allele
    ]
    direction <- if (nrow(sentinel_x) == 1L) {
      if (sentinel_x$beta_o / sentinel_x$BETA > 0) "risk" else "protective"
    } else "unknown"

    rows[[length(rows) + 1L]] <- data.table(
      protein = protein,
      accession = out$accession,
      trait = out$trait,
      window = w$window,
      window_start = w$start,
      window_end = w$end,
      n_pqtl_variants = nrow(p),
      n_outcome_variants = nrow(o_window),
      n_harmonised = nrow(x),
      case_fraction = case_fraction,
      pp_h0 = unname(sm[["PP.H0.abf"]]),
      pp_h1 = unname(sm[["PP.H1.abf"]]),
      pp_h2 = unname(sm[["PP.H2.abf"]]),
      pp_h3 = unname(sm[["PP.H3.abf"]]),
      pp_h4 = unname(sm[["PP.H4.abf"]]),
      pp_h4_strict_p12 = unname(sms[["PP.H4.abf"]]),
      h4_over_h3 = unname(sm[["PP.H4.abf"]]) / unname(sm[["PP.H3.abf"]]),
      top_pqtl_position = top_p$GENPOS,
      top_pqtl_id = top_p$ID,
      top_pqtl_p = top_p$p_value_p,
      top_outcome_position = top_o$base_pair_location,
      top_outcome_rsid = top_o$rsid,
      top_outcome_p = top_o$p_value_o,
      sentinel_rsid = sentinel_rsid,
      sentinel_position = sentinel_position,
      sentinel_beta_p = sentinel_x$BETA,
      sentinel_se_p = sentinel_x$SE,
      sentinel_beta_outcome_aligned = sentinel_x$beta_o,
      sentinel_se_outcome = sentinel_x$standard_error,
      sentinel_outcome_p = sentinel_x$p_value_o,
      mr_direction = direction
    )

    detail <- copy(default_fit$results)
    setDT(detail)
    detail <- merge(
      detail,
      x[, .(variant_key, GENPOS, ID, ALLELE0, ALLELE1, A1FREQ, BETA, SE, p_value_p,
             rsid, beta_o, standard_error, p_value_o)],
      by.x = "snp", by.y = "variant_key", all.x = TRUE
    )
    fwrite(
      detail,
      file.path(detail_dir, sprintf("%s_%s_coloc_snps.tsv.gz", out$accession, w$window)),
      sep = "\t"
    )
  }
}

res <- rbindlist(rows, fill = TRUE)
setorder(res, accession, window)
result_path <- file.path(result_dir, sprintf("%s_coloc_results.csv", output_prefix))
fwrite(res, result_path)

wide <- dcast(
  res,
  protein + accession + trait + mr_direction ~ window,
  value.var = c("pp_h3", "pp_h4", "pp_h4_strict_p12", "n_harmonised")
)
wide[, passes_both_default := pp_h4_gene_100kb >= 0.8 & pp_h4_gene_500kb >= 0.8]
wide[, passes_both_strict := pp_h4_strict_p12_gene_100kb >= 0.8 & pp_h4_strict_p12_gene_500kb >= 0.8]
fwrite(wide, file.path(result_dir, sprintf("%s_coloc_summary_wide.csv", output_prefix)))

md <- c(
  sprintf("# %s regional colocalization summary", protein),
  "",
  sprintf("- pQTL sentinel: %s at GRCh38 chr%s:%s; median N=%s.", sentinel_rsid, chromosome, sentinel$GENPOS, median(pqtl$N)),
  "- Primary coloc priors: p1=1e-4, p2=1e-4, p12=1e-5; strict sensitivity p12=1e-6.",
  "- Strong evidence threshold: PP.H4 >= 0.80 in both gene +/-100 kb and gene +/-500 kb windows.",
  "",
  "| Outcome | Direction | H4 100 kb | H3 100 kb | H4 500 kb | H3 500 kb | H4 strict 100 kb | H4 strict 500 kb | Pass both |",
  "|---|---:|---:|---:|---:|---:|---:|---:|---:|"
)
for (i in seq_len(nrow(wide))) {
  z <- wide[i]
  md <- c(md, sprintf(
    "| %s | %s | %.4f | %.4f | %.4f | %.4f | %.4f | %.4f | %s |",
    z$trait, z$mr_direction,
    z$pp_h4_gene_100kb, z$pp_h3_gene_100kb,
    z$pp_h4_gene_500kb, z$pp_h3_gene_500kb,
    z$pp_h4_strict_p12_gene_100kb, z$pp_h4_strict_p12_gene_500kb,
    ifelse(z$passes_both_default, "YES", "NO")
  ))
}
writeLines(md, file.path(result_dir, sprintf("%s_coloc_summary.md", output_prefix)), useBytes = TRUE)
message(protein, " colocalization complete: ", result_path)
