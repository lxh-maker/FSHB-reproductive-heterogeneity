#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(coloc)
})

root <- normalizePath(".", winslash = "/")
cache <- file.path(root, "analysis_cache")
out_dir <- file.path(cache, "results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

pqtl <- fread(file.path(cache, "FSHB_pqtl_gene_100kb.tsv"))
pqtl[, allele_key := paste(pmin(ALLELE0, ALLELE1), pmax(ALLELE0, ALLELE1), sep = ":")]
pqtl[, merge_key := paste(GENPOS, allele_key, sep = ":")]
pqtl <- unique(pqtl[is.finite(BETA) & is.finite(SE) & SE > 0], by = "merge_key")

tissues <- c("Pituitary", "Ovary", "Uterus", "Vagina")
genes <- c(FSHB = "ENSG00000131808", ARL14EP = "ENSG00000152219")

run_one <- function(tissue, symbol, gene_id, p12) {
  path <- file.path(cache, sprintf("%s_FSHB_100kb.tsv", tissue))
  eqtl <- fread(path, header = TRUE)
  eqtl <- eqtl[V4 == gene_id]
  if (nrow(eqtl) == 0L) {
    return(list(summary = data.table(
      tissue = tissue, gene_symbol = symbol, gene_id = gene_id,
      n_overlap = 0L, p12 = p12, PP.H0 = NA_real_, PP.H1 = NA_real_,
      PP.H2 = NA_real_, PP.H3 = NA_real_, PP.H4 = NA_real_, status = "gene_not_tested"
    ), detail = NULL))
  }
  eqtl[, allele_key := paste(pmin(V15, V16), pmax(V15, V16), sep = ":")]
  eqtl[, merge_key := paste(V14, allele_key, sep = ":")]
  eqtl <- unique(eqtl[is.finite(V9) & is.finite(V10) & V10 > 0], by = "merge_key")
  x <- merge(
    pqtl[, .(merge_key, position = GENPOS, rsid_pqtl = ID, beta_pqtl = BETA,
             se_pqtl = SE, maf_pqtl = pmin(A1FREQ, 1 - A1FREQ), n_pqtl = N)],
    eqtl[, .(merge_key, rsid = V18, beta_eqtl = V9, se_eqtl = V10,
             p_eqtl = V3, maf_eqtl = pmin(V6, 1 - V6), n_eqtl = V11)],
    by = "merge_key"
  )
  x <- x[maf_pqtl > 0 & maf_pqtl < 0.5 & maf_eqtl > 0 & maf_eqtl < 0.5]
  if (nrow(x) < 50L) {
    return(list(summary = data.table(
      tissue = tissue, gene_symbol = symbol, gene_id = gene_id,
      n_overlap = nrow(x), p12 = p12, PP.H0 = NA_real_, PP.H1 = NA_real_,
      PP.H2 = NA_real_, PP.H3 = NA_real_, PP.H4 = NA_real_, status = "insufficient_overlap"
    ), detail = x))
  }
  d1 <- list(
    beta = x$beta_pqtl, varbeta = x$se_pqtl^2, snp = x$merge_key,
    MAF = x$maf_pqtl, N = as.integer(stats::median(x$n_pqtl)), type = "quant"
  )
  d2 <- list(
    beta = x$beta_eqtl, varbeta = x$se_eqtl^2, snp = x$merge_key,
    MAF = x$maf_eqtl, N = as.integer(stats::median(x$n_eqtl)), type = "quant"
  )
  fit <- coloc.abf(d1, d2, p1 = 1e-4, p2 = 1e-4, p12 = p12)
  s <- fit$summary
  x[, SNP.PP.H4 := fit$results$SNP.PP.H4]
  list(summary = data.table(
    tissue = tissue, gene_symbol = symbol, gene_id = gene_id,
    n_overlap = nrow(x), p12 = p12,
    PP.H0 = unname(s["PP.H0.abf"]), PP.H1 = unname(s["PP.H1.abf"]),
    PP.H2 = unname(s["PP.H2.abf"]), PP.H3 = unname(s["PP.H3.abf"]),
    PP.H4 = unname(s["PP.H4.abf"]), status = "ok"
  ), detail = x[order(-SNP.PP.H4)])
}

summaries <- list()
for (tissue in tissues) {
  for (symbol in names(genes)) {
    for (p12 in c(1e-5, 1e-6)) {
      z <- run_one(tissue, symbol, genes[[symbol]], p12)
      summaries[[length(summaries) + 1L]] <- z$summary
      if (!is.null(z$detail) && p12 == 1e-5) {
        fwrite(
          z$detail,
          file.path(out_dir, sprintf("fshb_pqtl_%s_%s_eqtl_coloc_snps.tsv.gz", tolower(tissue), tolower(symbol))),
          sep = "\t"
        )
      }
    }
  }
}
res <- rbindlist(summaries, fill = TRUE)
fwrite(res, file.path(out_dir, "fshb_pqtl_gtex_v8_eqtl_coloc.csv"))

primary <- res[p12 == 1e-5]
lines <- c(
  "# FSHB pQTL–GTEx v8 eQTL colocalization",
  "",
  "ABF colocalization used the FSHB ±100 kb window. Primary p12=1e-5; p12=1e-6 was retained as a strict sensitivity analysis.",
  "",
  "| Tissue | Gene | Overlapping variants | PP.H4 (primary) | PP.H4 (strict) | Status |",
  "|---|---|---:|---:|---:|---|"
)
for (i in seq_len(nrow(primary))) {
  z <- primary[i]
  strict <- res[tissue == z$tissue & gene_symbol == z$gene_symbol & p12 == 1e-6]
  h4 <- ifelse(is.na(z$PP.H4), "—", sprintf("%.4f", z$PP.H4))
  h4s <- ifelse(nrow(strict) == 0L || is.na(strict$PP.H4), "—", sprintf("%.4f", strict$PP.H4))
  lines <- c(lines, sprintf("| %s | %s | %d | %s | %s | %s |", z$tissue, z$gene_symbol, z$n_overlap, h4, h4s, z$status))
}
lines <- c(
  lines, "",
  "PP.H4 should be interpreted together with PP.H3 and signal strength. A nominal sentinel eQTL does not by itself establish a shared causal variant."
)
writeLines(lines, file.path(out_dir, "fshb_pqtl_gtex_v8_eqtl_coloc.md"), useBytes = TRUE)
message("Wrote pQTL-eQTL colocalization outputs")
