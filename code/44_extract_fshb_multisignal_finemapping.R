#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table)})

indir <- "analysis_cache/finemap"
outdir <- "analysis_cache/results"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
outcome_names <- c(
  GCST90454204 = "Uterine leiomyoma", GCST90454213 = "Endometriosis",
  GCST90454215 = "Ovarian cyst", GCST90454221 = "Irregular menstruation"
)

pip_rows <- list(); cs_rows <- list(); coloc_rows <- list()
files <- list.files(indir, pattern = "ukbb_ld_100kb_susie_coloc\\.rds$", full.names = TRUE)
for (f in files) {
  accession <- sub("^FSHB_(GCST[0-9]+).*$", "\\1", basename(f))
  x <- readRDS(f)
  for (trait in c("exposure", "outcome")) {
    s <- x[[trait]]
    p <- data.table(rsid = names(s$pip), pip = as.numeric(s$pip))
    p[, `:=`(accession = accession, outcome = unname(outcome_names[accession]),
             trait = ifelse(trait == "exposure", "FSHB pQTL", "gynecologic outcome"))]
    p[, credible_set := NA_character_]
    if (length(s$sets$cs)) {
      for (k in seq_along(s$sets$cs)) {
        cs <- s$sets$cs[[k]]
        ids <- names(cs)
        label <- names(s$sets$cs)[k]
        p[rsid %in% ids, credible_set := fifelse(is.na(credible_set), label, paste(credible_set, label, sep = ";"))]
        purity <- s$sets$purity[k, ]
        cs_rows[[paste(accession, trait, label)]] <- data.table(
          accession, outcome = unname(outcome_names[accession]), trait = p$trait[1],
          credible_set = label, n_variants = length(ids),
          coverage = s$sets$coverage[k], min_abs_r = purity[["min.abs.corr"]],
          mean_abs_r = purity[["mean.abs.corr"]], variants = paste(ids, collapse = ";")
        )
      }
    }
    p[, pip_rank := frank(-pip, ties.method = "min")]
    pip_rows[[paste(accession, trait)]] <- p
  }
  for (prior in c("coloc", "coloc_strict")) {
    z <- as.data.table(x[[prior]]$summary)
    z[, `:=`(accession = accession, outcome = unname(outcome_names[accession]), prior = prior)]
    coloc_rows[[paste(accession, prior)]] <- z
  }
}

pips <- rbindlist(pip_rows, fill = TRUE)
sets <- rbindlist(cs_rows, fill = TRUE)
coloc <- rbindlist(coloc_rows, fill = TRUE)
fwrite(pips, file.path(outdir, "fshb_ukbb_ld_variant_pips.csv"))
fwrite(sets, file.path(outdir, "fshb_ukbb_ld_credible_sets.csv"))
fwrite(coloc, file.path(outdir, "fshb_ukbb_ld_multisignal_coloc.csv"))

# Published FinnGen R12 fine-mapping provides external credible-set resolution.
fg_files <- list.files(indir, pattern = "finngen_.*SUSIE\\.cred\\.summary\\.tsv$", full.names = TRUE)
fg <- rbindlist(lapply(fg_files, fread), fill = TRUE)
fg_fshb <- fg[grepl("^chr11:", region) & as.integer(sub(".*:([0-9]+)-.*", "\\1", region)) < 32000000 &
                as.integer(sub(".*-([0-9]+)$", "\\1", region)) > 29000000]
fwrite(fg_fshb, file.path(outdir, "fshb_finngen_r12_published_credible_sets.csv"))

sent <- pips[rsid %chin% c("rs11031005", "rs11031006")]
top <- pips[pip_rank <= 10]
lines <- c(
  "# Multi-signal fine-mapping of the FSHB locus", "",
  "SuSiE was fitted with L=10 to the complete +/-100-kb region using an empirical UK Biobank LD matrix. Variant-level posterior inclusion probabilities (PIPs), 95% credible sets and purity metrics are reported for both the FSHB pQTL and each outcome. Published FinnGen R12 SuSiE credible sets were extracted independently for the extended FSHB region.", "",
  "## Sentinel PIPs", "", "| Outcome | Trait | Variant | PIP | Credible set |", "|---|---|---|---:|---|"
)
for (i in seq_len(nrow(sent))) {
  z <- sent[i]
  lines <- c(lines, sprintf("| %s | %s | %s | %.4f | %s |", z$outcome, z$trait, z$rsid, z$pip, fifelse(is.na(z$credible_set), "-", z$credible_set)))
}
lines <- c(lines, "", "## Credible-set summary", "", "| Outcome | Trait | Set | Variants | Coverage | Minimum |r| |", "|---|---|---|---:|---:|---:|")
for (i in seq_len(nrow(sets))) {
  z <- sets[i]
  lines <- c(lines, sprintf("| %s | %s | %s | %d | %.3f | %.3f |", z$outcome, z$trait, z$credible_set, z$n_variants, z$coverage, z$min_abs_r))
}
lines <- c(lines, "", sprintf("Published FinnGen FSHB-region extraction retained %d credible-set rows across %d phenotypes. Low-purity sets and broad sets are retained but explicitly flagged in the source columns.", nrow(fg_fshb), uniqueN(fg_fshb$trait)), "", "Fine-mapping narrows probabilistic candidates; it does not by itself identify the causal nucleotide. Functional enhancer evidence for rs11031006 is therefore treated as orthogonal support, not as a replacement for posterior uncertainty.")
writeLines(lines, file.path(outdir, "fshb_multisignal_finemapping.md"), useBytes = TRUE)

print(sets[, .(outcome, trait, credible_set, n_variants, coverage, min_abs_r)])
print(sent[, .(outcome, trait, rsid, pip, credible_set)])
