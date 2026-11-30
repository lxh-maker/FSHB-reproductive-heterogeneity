#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
project_root <- if (length(args) >= 1L) args[[1L]] else "."
setwd(project_root)

results_dir <- file.path("data", "results")
figure_dir <- file.path(results_dir, "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
analysis_tmp <- file.path(Sys.getenv("SystemDrive", unset = "C:"), "tmp", "codex_coloc")
dir.create(analysis_tmp, recursive = TRUE, showWarnings = FALSE)

proteins <- c("FGF5", "RSPO3", "TFPI")
wide <- rbindlist(lapply(proteins, function(protein) {
  path <- file.path(results_dir, sprintf("%s_coloc_summary_wide.csv", protein))
  if (!file.exists(path)) stop("Missing colocalization summary: ", path)
  fread(path)
}), fill = TRUE)

sig <- fread(file.path(results_dir, "sentinel_all_primary_significant_pairs.csv"))
sig <- sig[target_symbol %chin% proteins]
if (nrow(sig) != 9L) stop("Expected nine recurrent non-FSHB protein-outcome pairs; found ", nrow(sig))

credible_rows <- list()
for (i in seq_len(nrow(wide))) {
  z <- wide[i]
  path <- file.path(
    results_dir, sprintf("%s_coloc_details", z$protein),
    sprintf("%s_gene_100kb_coloc_snps.tsv.gz", z$accession)
  )
  if (!file.exists(path)) stop("Missing SNP-level colocalization output: ", path)
  x <- fread(path, tmpdir = analysis_tmp)
  x <- x[is.finite(SNP.PP.H4)]
  setorder(x, -SNP.PP.H4)
  x[, cumulative_pp_h4 := cumsum(SNP.PP.H4)]
  crossing <- which(x$cumulative_pp_h4 >= 0.95)[1L]
  if (is.na(crossing)) crossing <- nrow(x)
  credible <- x[seq_len(crossing)]
  top <- x[1L]
  sentinel_position <- sig[
    target_symbol == z$protein & outcome_accession == z$accession,
    as.integer(grch38_position[[1L]])
  ]
  credible_rows[[length(credible_rows) + 1L]] <- data.table(
    protein = z$protein,
    accession = z$accession,
    trait = z$trait,
    top_shared_rsid = top$rsid,
    top_shared_position = top$GENPOS,
    top_shared_alleles = paste0(top$ALLELE0, ">", top$ALLELE1),
    top_snp_pp_h4 = top$SNP.PP.H4,
    credible_set_95_n = nrow(credible),
    credible_set_95_start = min(credible$GENPOS),
    credible_set_95_end = max(credible$GENPOS),
    sentinel_in_credible_set = any(credible$GENPOS == sentinel_position),
    credible_set_pp_sum = sum(credible$SNP.PP.H4)
  )
}
credible <- rbindlist(credible_rows)
fwrite(credible, file.path(results_dir, "recurrent_coloc_credible_sets.csv"))

integrated <- merge(
  sig[, .(
    protein = target_symbol,
    accession = outcome_accession,
    outcome = outcome_trait,
    disease_module,
    direction,
    mr_or,
    mr_or_lower,
    mr_or_upper,
    mr_p,
    mr_fdr_global,
    sentinel_rsid = rsid,
    sentinel_position = grch38_position
  )],
  wide,
  by = c("protein", "accession")
)
integrated <- merge(integrated, credible, by = c("protein", "accession"))
integrated[, evidence_tier := fifelse(
  passes_both_strict,
  "Tier 1: robust to strict prior",
  fifelse(
    passes_both_default,
    "Tier 2: strong under primary prior; prior-sensitive",
    "Tier 3: window-sensitive under primary prior"
  )
)]
setorder(integrated, protein, evidence_tier, -pp_h4_gene_500kb)
fwrite(integrated, file.path(results_dir, "recurrent_coloc_integrated_evidence.csv"))

n_primary <- integrated[passes_both_default == TRUE, .N]
n_strict <- integrated[passes_both_strict == TRUE, .N]
n_window <- integrated[passes_both_default == FALSE, .N]
md <- c(
  "# Regional colocalization evidence for recurrent non-FSHB proteins",
  "",
  sprintf("- %d/9 pairs reached PP.H4 >= 0.80 in both windows under the primary prior.", n_primary),
  sprintf("- %d/9 pairs also reached PP.H4 >= 0.80 in both windows under the strict p12=1e-6 prior.", n_strict),
  sprintf("- %d/9 pair was window-sensitive under the primary prior.", n_window),
  "",
  "| Protein | Outcome | MR OR (95% CI) | H4 100 kb | H4 500 kb | Strict H4 100 kb | Strict H4 500 kb | 95% shared set | Tier |",
  "|---|---|---:|---:|---:|---:|---:|---:|---|"
)
for (i in seq_len(nrow(integrated))) {
  z <- integrated[i]
  md <- c(md, sprintf(
    "| %s | %s | %.2f (%.2f-%.2f) | %.3f | %.3f | %.3f | %.3f | %d SNPs | %s |",
    z$protein, z$outcome, z$mr_or, z$mr_or_lower, z$mr_or_upper,
    z$pp_h4_gene_100kb, z$pp_h4_gene_500kb,
    z$pp_h4_strict_p12_gene_100kb, z$pp_h4_strict_p12_gene_500kb,
    z$credible_set_95_n, z$evidence_tier
  ))
}
md <- c(
  md, "",
  "Tier 1 passes both regional windows under both prior specifications. Tier 2 passes both windows under the primary prior but is prior-sensitive. Tier 3 does not pass both windows under the primary prior.",
  ""
)
writeLines(md, file.path(results_dir, "recurrent_coloc_integrated_evidence.md"), useBytes = TRUE)

plot_data <- melt(
  integrated,
  id.vars = c("protein", "accession", "outcome"),
  measure.vars = c(
    "pp_h4_gene_100kb", "pp_h4_gene_500kb",
    "pp_h4_strict_p12_gene_100kb", "pp_h4_strict_p12_gene_500kb"
  ),
  variable.name = "analysis",
  value.name = "PP.H4"
)
plot_data[, prior := fifelse(grepl("strict", analysis), "Strict p12=1e-6", "Primary p12=1e-5")]
plot_data[, window := fifelse(grepl("100kb", analysis), "Gene +/-100 kb", "Gene +/-500 kb")]
plot_data[, label := paste(protein, outcome, sep = " - ")]
label_order <- integrated[order(protein, -pp_h4_gene_500kb), paste(protein, outcome, sep = " - ")]
plot_data[, label := factor(label, levels = rev(label_order))]

p <- ggplot(plot_data, aes(x = PP.H4, y = label, colour = prior, shape = window)) +
  geom_vline(xintercept = 0.8, colour = "grey55", linetype = 2) +
  geom_point(size = 2.8, position = position_dodge(width = 0.5)) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  scale_colour_manual(values = c("Primary p12=1e-5" = "#2F7D32", "Strict p12=1e-6" = "#8C5AAE")) +
  labs(x = "Posterior probability of a shared causal signal (PP.H4)", y = NULL, colour = NULL, shape = NULL) +
  theme_bw(base_size = 10) +
  theme(legend.position = "top", panel.grid.minor = element_blank())

ggsave(file.path(figure_dir, "Figure_recurrent_proteins_colocalization.png"), p, width = 10.2, height = 6.5, dpi = 320)
ggsave(file.path(figure_dir, "Figure_recurrent_proteins_colocalization.pdf"), p, width = 10.2, height = 6.5)

message(sprintf("Summarized %d pairs: primary=%d, strict=%d, window-sensitive=%d", nrow(integrated), n_primary, n_strict, n_window))
