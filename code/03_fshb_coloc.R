#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(coloc)
})

args <- commandArgs(trailingOnly = TRUE)
project_root <- if (length(args) >= 1L) args[[1L]] else "."
if (!dir.exists(project_root)) stop("Project root does not exist: ", project_root)
setwd(project_root)
project_root <- "."
pqtl_chr11 <- if (length(args) >= 2L) args[[2L]] else stop("Pass the extracted chr11 pQTL .gz as the second argument")
if (!file.exists(pqtl_chr11)) stop("pQTL file does not exist: ", pqtl_chr11)

gene_start <- 30231014L
gene_end <- 30235261L
windows <- data.table(
  window = c("gene_100kb", "gene_500kb"),
  start = c(gene_start - 100000L, gene_start - 500000L),
  end = c(gene_end + 100000L, gene_end + 500000L)
)

outcomes <- data.table(
  accession = c(
    "GCST90454204", "GCST90454205", "GCST90454213", "GCST90454214",
    "GCST90454215", "GCST90454219", "GCST90454220", "GCST90454221"
  ),
  trait = c(
    "Leiomyoma of uterus",
    "Polycystic ovarian syndrome",
    "Endometriosis",
    "Female genital prolapse",
    "Ovarian cyst including follicular corpus luteum and other cysts",
    "Amenorrhea including primary secondary and unspecified",
    "Oligomenorrhea including primary secondary and unspecified",
    "Excessive frequent and irregular menstruation"
  ),
  cases = c(51378L, 5171L, 19588L, 21385L, 32208L, 8884L, 7569L, 60359L),
  controls = c(243913L, 283185L, 213669L, 213236L, 199850L, 214040L, 214465L, 189515L)
)

region_dir <- file.path(project_root, "data", "derived", "pqtl_regions", "FSHB")
result_dir <- file.path(project_root, "data", "results")
detail_dir <- file.path(result_dir, "FSHB_coloc_details")
dir.create(region_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(detail_dir, recursive = TRUE, showWarnings = FALSE)

message("Reading FSHB chr11 pQTL summary statistics...")
pqtl <- fread(pqtl_chr11, sep = " ", showProgress = TRUE)
stopifnot(all(c("CHROM", "GENPOS", "ID", "ALLELE0", "ALLELE1", "A1FREQ", "N", "BETA", "SE", "LOG10P") %in% names(pqtl)))
pqtl <- pqtl[
  CHROM == 11 & is.finite(GENPOS) & is.finite(BETA) & is.finite(SE) & SE > 0 &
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
    file.path(region_dir, sprintf("FSHB_pqtl_%s.tsv.gz", w$window)),
    sep = "\t"
  )
}

sentinel <- pqtl[GENPOS == 30204981L & ALLELE0 == "G" & ALLELE1 == "A"]
if (nrow(sentinel) != 1L) stop("Expected exactly one rs11031006 sentinel row at GRCh38 chr11:30204981 G>A")

harmonise <- function(p, o) {
  o <- o[
    chromosome == 11 & is.finite(base_pair_location) & is.finite(beta) &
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
    beta = x$BETA,
    varbeta = x$SE^2,
    snp = x$variant_key,
    position = x$GENPOS,
    MAF = pmin(x$A1FREQ, 1 - x$A1FREQ),
    N = as.numeric(round(median(x$N))),
    sdY = 1,
    type = "quant"
  )
  d2 <- list(
    beta = x$beta_o,
    varbeta = x$standard_error^2,
    snp = x$variant_key,
    position = x$base_pair_location,
    MAF = pmin(x$effect_allele_frequency, 1 - x$effect_allele_frequency),
    N = as.numeric(round(median(x$n))),
    s = case_fraction,
    type = "cc"
  )
  coloc.abf(d1, d2, p1 = 1e-4, p2 = 1e-4, p12 = p12)
}

rows <- list()
for (j in seq_len(nrow(outcomes))) {
  out <- outcomes[j]
  outcome_path <- file.path(
    project_root, "data", "derived", "outcome_regions", "FSHB",
    sprintf("%s_FSHB_500kb.tsv", out$accession)
  )
  o <- fread(outcome_path)
  case_fraction <- out$cases / (out$cases + out$controls)

  for (i in seq_len(nrow(windows))) {
    w <- windows[i]
    p <- pqtl[GENPOS >= w$start & GENPOS <= w$end]
    x <- harmonise(p, o[base_pair_location >= w$start & base_pair_location <= w$end])
    if (nrow(x) < 50L) stop(sprintf("Only %s harmonised variants for %s %s", nrow(x), out$accession, w$window))

    default_fit <- run_one(x, case_fraction, p12 = 1e-5)
    strict_fit <- run_one(x, case_fraction, p12 = 1e-6)
    sm <- default_fit$summary
    sms <- strict_fit$summary

    top_p <- x[which.min(p_value_p)]
    top_o <- x[which.min(p_value_o)]
    sentinel_x <- x[GENPOS == 30204981L]
    direction <- if (nrow(sentinel_x) == 1L && sentinel_x$beta_o / sentinel_x$BETA > 0) "risk" else "protective"

    rows[[length(rows) + 1L]] <- data.table(
      accession = out$accession,
      trait = out$trait,
      window = w$window,
      window_start = w$start,
      window_end = w$end,
      n_pqtl_variants = nrow(p),
      n_outcome_variants = nrow(o[base_pair_location >= w$start & base_pair_location <= w$end]),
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
      top_pqtl_p = top_p$p_value_p,
      top_outcome_position = top_o$base_pair_location,
      top_outcome_rsid = top_o$rsid,
      top_outcome_p = top_o$p_value_o,
      sentinel_beta_p = sentinel_x$BETA,
      sentinel_se_p = sentinel_x$SE,
      sentinel_beta_outcome_aligned = sentinel_x$beta_o,
      sentinel_se_outcome = sentinel_x$standard_error,
      sentinel_outcome_p = sentinel_x$p_value_o,
      mr_direction = direction
    )

    detail <- copy(default_fit$results)
    setDT(detail)
    detail <- merge(detail, x[, .(variant_key, GENPOS, ID, ALLELE0, ALLELE1, A1FREQ, BETA, SE, p_value_p, rsid, beta_o, standard_error, p_value_o)], by.x = "snp", by.y = "variant_key", all.x = TRUE)
    fwrite(detail, file.path(detail_dir, sprintf("%s_%s_coloc_snps.tsv.gz", out$accession, w$window)), sep = "\t")
  }
}

res <- rbindlist(rows, fill = TRUE)
setorder(res, accession, window)
fwrite(res, file.path(result_dir, "FSHB_coloc_results.csv"))

wide <- dcast(res, accession + trait + mr_direction ~ window, value.var = c("pp_h3", "pp_h4", "pp_h4_strict_p12", "n_harmonised"))
wide[, passes_both_default := pp_h4_gene_100kb >= 0.8 & pp_h4_gene_500kb >= 0.8]
wide[, passes_both_strict := pp_h4_strict_p12_gene_100kb >= 0.8 & pp_h4_strict_p12_gene_500kb >= 0.8]
fwrite(wide, file.path(result_dir, "FSHB_coloc_summary_wide.csv"))

md <- c(
  "# FSHB regional colocalization summary",
  "",
  sprintf("- pQTL source: UKB-PPP European discovery, OID30233, median N=%s.", median(pqtl$N)),
  sprintf("- Sentinel check: GRCh38 chr11:30204981 G>A, beta=%.6f, SE=%.8f, EAF=%.6f.", sentinel$BETA, sentinel$SE, sentinel$A1FREQ),
  "- Primary coloc priors: p1=1e-4, p2=1e-4, p12=1e-5; strict sensitivity p12=1e-6.",
  "- H4 threshold used for strong evidence: 0.80 in both windows.",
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
writeLines(md, file.path(result_dir, "FSHB_coloc_summary.md"), useBytes = TRUE)

message("FSHB colocalization complete: ", file.path(result_dir, "FSHB_coloc_results.csv"))
