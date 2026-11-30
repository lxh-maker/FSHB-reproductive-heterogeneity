#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(coloc)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L) {
  stop("Usage: 25_finngen_fshb_coloc.R <pqtl.gz> <finngen_region_dir> <output_dir>")
}
pqtl_path <- args[[1L]]
finngen_dir <- args[[2L]]
output_dir <- args[[3L]]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

gene_start <- 30231014L
gene_end <- 30235261L
windows <- data.table(
  window = c("gene_100kb", "gene_500kb"),
  start = c(gene_start - 100000L, gene_start - 500000L),
  end = c(gene_end + 100000L, gene_end + 500000L)
)

outcomes <- data.table(
  endpoint = c(
    "CD2_BENIGN_LEIOMYOMA_UTERI", "N14_ENDOMETRIOSIS",
    "N14_OVARYCYST", "N14_MENSIRREG"
  ),
  trait = c("Uterine leiomyoma", "Endometriosis", "Ovarian cyst", "Irregular menstruation"),
  cases = c(42107L, 20190L, 28358L, 24344L),
  controls = c(239957L, 130160L, 130160L, 239434L)
)

message("Reading FSHB pQTL region...")
p <- fread(pqtl_path)
stopifnot(all(c("CHROM", "GENPOS", "ALLELE0", "ALLELE1", "A1FREQ", "N", "BETA", "SE") %in% names(p)))
p <- p[
  CHROM == 11 & is.finite(GENPOS) & is.finite(BETA) & is.finite(SE) & SE > 0 &
    is.finite(A1FREQ) & A1FREQ > 0 & A1FREQ < 1
]
p[, variant_key := paste(CHROM, GENPOS, pmin(ALLELE0, ALLELE1), pmax(ALLELE0, ALLELE1), sep = ":")]
p <- unique(p[order(SE)], by = "variant_key")

harmonise <- function(px, ox) {
  ox <- ox[
    `#chrom` == 11 & is.finite(pos) & is.finite(beta) & is.finite(sebeta) & sebeta > 0 &
      is.finite(af_alt) & af_alt > 0 & af_alt < 1
  ]
  ox[, variant_key := paste(`#chrom`, pos, pmin(ref, alt), pmax(ref, alt), sep = ":")]
  ox <- unique(ox[order(pval)], by = "variant_key")
  x <- merge(px, ox, by = "variant_key")
  same <- x$ALLELE1 == x$alt & x$ALLELE0 == x$ref
  flip <- x$ALLELE1 == x$ref & x$ALLELE0 == x$alt
  x <- x[same | flip]
  x[, flipped_outcome := flip[same | flip]]
  x[flipped_outcome == TRUE, `:=`(beta = -beta, af_alt = 1 - af_alt)]
  x
}

run_coloc <- function(x, n_total, case_fraction, p12) {
  d1 <- list(
    beta = x$BETA, varbeta = x$SE^2, snp = x$variant_key,
    position = x$GENPOS, MAF = pmin(x$A1FREQ, 1 - x$A1FREQ),
    N = as.numeric(round(median(x$N))), sdY = 1, type = "quant"
  )
  d2 <- list(
    beta = x$beta, varbeta = x$sebeta^2, snp = x$variant_key,
    position = x$pos, MAF = pmin(x$af_alt, 1 - x$af_alt),
    N = as.numeric(n_total), s = case_fraction, type = "cc"
  )
  coloc.abf(d1, d2, p1 = 1e-4, p2 = 1e-4, p12 = p12)
}

rows <- list()
detail_dir <- file.path(output_dir, "finngen_r12_fshb_coloc_details")
dir.create(detail_dir, recursive = TRUE, showWarnings = FALSE)

for (i in seq_len(nrow(outcomes))) {
  o <- outcomes[i]
  path <- file.path(finngen_dir, sprintf("finngen_R12_%s_FSHB_500kb.tsv.gz", o$endpoint))
  g <- fread(path)
  for (j in seq_len(nrow(windows))) {
    w <- windows[j]
    px <- p[GENPOS >= w$start & GENPOS <= w$end]
    gx <- g[pos >= w$start & pos <= w$end]
    x <- harmonise(px, gx)
    if (nrow(x) < 50L) stop("Too few harmonised variants for ", o$endpoint, " ", w$window)

    fit <- run_coloc(x, o$cases + o$controls, o$cases / (o$cases + o$controls), 1e-5)
    strict <- run_coloc(x, o$cases + o$controls, o$cases / (o$cases + o$controls), 1e-6)
    sm <- fit$summary
    ss <- strict$summary
    sentinel <- x[GENPOS == 30204981L]
    rows[[length(rows) + 1L]] <- data.table(
      endpoint = o$endpoint,
      trait = o$trait,
      cases = o$cases,
      controls = o$controls,
      window = w$window,
      window_start = w$start,
      window_end = w$end,
      n_pqtl = nrow(px),
      n_finngen = nrow(gx),
      n_harmonised = nrow(x),
      pp_h0 = unname(sm[["PP.H0.abf"]]),
      pp_h1 = unname(sm[["PP.H1.abf"]]),
      pp_h2 = unname(sm[["PP.H2.abf"]]),
      pp_h3 = unname(sm[["PP.H3.abf"]]),
      pp_h4 = unname(sm[["PP.H4.abf"]]),
      pp_h4_strict_p12 = unname(ss[["PP.H4.abf"]]),
      h4_over_h3 = unname(sm[["PP.H4.abf"]]) / unname(sm[["PP.H3.abf"]]),
      sentinel_pqtl_beta = sentinel$BETA,
      sentinel_finngen_beta_aligned = sentinel$beta,
      sentinel_finngen_p = sentinel$pval
    )

    detail <- as.data.table(fit$results)
    fwrite(detail, file.path(detail_dir, sprintf("%s_%s_coloc_snps.tsv.gz", o$endpoint, w$window)), sep = "\t")
  }
}

res <- rbindlist(rows, fill = TRUE)
setorder(res, endpoint, window)
fwrite(res, file.path(output_dir, "finngen_r12_fshb_coloc_results.csv"))

wide <- dcast(
  res, endpoint + trait + cases + controls ~ window,
  value.var = c("pp_h3", "pp_h4", "pp_h4_strict_p12", "n_harmonised")
)
wide[, strong_both_windows := pp_h4_gene_100kb >= 0.8 & pp_h4_gene_500kb >= 0.8]
wide[, strict_both_windows := pp_h4_strict_p12_gene_100kb >= 0.8 & pp_h4_strict_p12_gene_500kb >= 0.8]
fwrite(wide, file.path(output_dir, "finngen_r12_fshb_coloc_summary.csv"))

md <- c(
  "# FSHB colocalization with FinnGen R12",
  "",
  "FinnGen R12 is a later-release validation with partial cohort overlap with the original outcome meta-analysis.",
  "",
  "| Outcome | H4 100 kb | H4 500 kb | Strict H4 100 kb | Strict H4 500 kb | Strong both |",
  "|---|---:|---:|---:|---:|---:|"
)
for (i in seq_len(nrow(wide))) {
  z <- wide[i]
  md <- c(md, sprintf(
    "| %s | %.4f | %.4f | %.4f | %.4f | %s |",
    z$trait, z$pp_h4_gene_100kb, z$pp_h4_gene_500kb,
    z$pp_h4_strict_p12_gene_100kb, z$pp_h4_strict_p12_gene_500kb,
    ifelse(z$strong_both_windows, "YES", "NO")
  ))
}
writeLines(md, file.path(output_dir, "finngen_r12_fshb_coloc_summary.md"), useBytes = TRUE)
message("FinnGen R12 FSHB coloc complete")
