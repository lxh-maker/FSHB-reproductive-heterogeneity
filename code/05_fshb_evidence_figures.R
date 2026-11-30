#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
project_root <- if (length(args) >= 1L) args[[1L]] else "."
setwd(project_root)
project_path <- normalizePath(".", winslash = "/", mustWork = TRUE)
project_drive <- substr(project_path, 1L, 2L)
fread_tmpdir <- paste0(project_drive, "/ChatGPT/rtmp")
dir.create(fread_tmpdir, recursive = TRUE, showWarnings = FALSE)

results_dir <- file.path("data", "results")
figure_dir <- file.path(results_dir, "figures")
detail_dir <- file.path(results_dir, "FSHB_coloc_details")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

sig <- fread(file.path(results_dir, "sentinel_all_primary_significant_pairs.csv"))
fshb <- sig[target_symbol == "FSHB"]
if (nrow(fshb) != 8L) stop("Expected eight globally significant FSHB outcomes.")

short_trait <- c(
  GCST90454204 = "Leiomyoma",
  GCST90454205 = "PCOS",
  GCST90454213 = "Endometriosis",
  GCST90454214 = "Genital prolapse",
  GCST90454215 = "Ovarian cyst",
  GCST90454219 = "Amenorrhea",
  GCST90454220 = "Oligomenorrhea",
  GCST90454221 = "Excessive/irregular menstruation"
)
fshb[, outcome_short := unname(short_trait[outcome_accession])]
setorder(fshb, mr_or)
fshb[, outcome_short := factor(outcome_short, levels = outcome_short)]

forest <- ggplot(fshb, aes(x = mr_or, y = outcome_short, colour = direction)) +
  geom_vline(xintercept = 1, colour = "grey55", linetype = 2) +
  geom_errorbarh(aes(xmin = mr_or_lower, xmax = mr_or_upper), height = 0.18, linewidth = 0.7) +
  geom_point(size = 3) +
  scale_x_log10() +
  scale_colour_manual(values = c(protective = "#2474B5", risk = "#C4413A")) +
  labs(x = "Odds ratio per 1-SD higher genetically predicted FSHB", y = NULL, colour = NULL) +
  theme_bw(base_size = 11) +
  theme(legend.position = "top", panel.grid.minor = element_blank())

ggsave(file.path(figure_dir, "Figure_FSHB_MR_forest.png"), forest, width = 8.2, height = 5.2, dpi = 320)
ggsave(file.path(figure_dir, "Figure_FSHB_MR_forest.pdf"), forest, width = 8.2, height = 5.2)

all_hits <- copy(sig)
all_hits[, outcome_short := fifelse(
  outcome_accession %chin% names(short_trait),
  unname(short_trait[outcome_accession]),
  outcome_trait
)]
all_hits[, outcome_short := factor(outcome_short, levels = rev(unique(outcome_short)))]
atlas <- ggplot(all_hits, aes(x = target_symbol, y = outcome_short)) +
  geom_point(aes(size = -log10(mr_fdr_global), colour = mr_beta), alpha = 0.9) +
  scale_colour_gradient2(low = "#2474B5", mid = "white", high = "#C4413A", midpoint = 0) +
  scale_size_continuous(range = c(2.5, 8)) +
  labs(x = NULL, y = NULL, colour = "MR beta", size = expression(-log[10](FDR))) +
  theme_bw(base_size = 9) +
  theme(
    axis.text.x = element_text(angle = 55, hjust = 1),
    panel.grid.minor = element_blank(),
    legend.position = "right"
  )
ggsave(file.path(figure_dir, "Figure_proteome_wide_significant_atlas.png"), atlas, width = 11.5, height = 8.0, dpi = 320)
ggsave(file.path(figure_dir, "Figure_proteome_wide_significant_atlas.pdf"), atlas, width = 11.5, height = 8.0)

coloc_wide <- fread(file.path(results_dir, "FSHB_coloc_summary_wide.csv"))
coloc_wide[, outcome_short := unname(short_trait[accession])]
coloc_long <- melt(
  coloc_wide,
  id.vars = c("accession", "outcome_short", "mr_direction"),
  measure.vars = c(
    "pp_h4_gene_100kb", "pp_h4_gene_500kb",
    "pp_h4_strict_p12_gene_100kb", "pp_h4_strict_p12_gene_500kb"
  ),
  variable.name = "analysis",
  value.name = "PP.H4"
)
coloc_long[, prior := fifelse(grepl("strict", analysis), "Strict p12=1e-6", "Primary p12=1e-5")]
coloc_long[, window := fifelse(grepl("100kb", analysis), "Gene +/-100 kb", "Gene +/-500 kb")]
coloc_long[, outcome_short := factor(outcome_short, levels = levels(fshb$outcome_short))]

coloc_plot <- ggplot(coloc_long, aes(x = PP.H4, y = outcome_short, colour = prior, shape = window)) +
  geom_vline(xintercept = 0.8, colour = "grey55", linetype = 2) +
  geom_point(size = 3, position = position_dodge(width = 0.45)) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  scale_colour_manual(values = c("Primary p12=1e-5" = "#2F7D32", "Strict p12=1e-6" = "#8C5AAE")) +
  labs(x = "Posterior probability of a shared causal signal (PP.H4)", y = NULL, colour = NULL, shape = NULL) +
  theme_bw(base_size = 11) +
  theme(legend.position = "top", panel.grid.minor = element_blank())
ggsave(file.path(figure_dir, "Figure_FSHB_colocalization.png"), coloc_plot, width = 8.4, height = 5.4, dpi = 320)
ggsave(file.path(figure_dir, "Figure_FSHB_colocalization.pdf"), coloc_plot, width = 8.4, height = 5.4)

credible_rows <- list()
for (accession in names(short_trait)) {
  path <- file.path(detail_dir, sprintf("%s_gene_100kb_coloc_snps.tsv.gz", accession))
  x <- fread(path, tmpdir = fread_tmpdir)
  setorder(x, -SNP.PP.H4)
  x[, cumulative_pp_h4 := cumsum(SNP.PP.H4)]
  crossing <- which(x$cumulative_pp_h4 >= 0.95)[1L]
  if (is.na(crossing)) crossing <- nrow(x)
  credible <- x[seq_len(crossing)]
  top <- x[1L]
  credible_rows[[length(credible_rows) + 1L]] <- data.table(
    accession = accession,
    outcome_short = unname(short_trait[accession]),
    top_shared_rsid = top$rsid,
    top_shared_position = top$GENPOS,
    top_shared_alleles = paste0(top$ALLELE0, ">", top$ALLELE1),
    top_snp_pp_h4 = top$SNP.PP.H4,
    credible_set_95_n = nrow(credible),
    credible_set_95_start = min(credible$GENPOS),
    credible_set_95_end = max(credible$GENPOS),
    sentinel_in_credible_set = any(credible$GENPOS == 30204981L),
    credible_set_pp_sum = sum(credible$SNP.PP.H4)
  )
}
credible_summary <- rbindlist(credible_rows)
fwrite(credible_summary, file.path(results_dir, "FSHB_coloc_credible_sets.csv"))

integrated <- merge(
  fshb[, .(
    accession = outcome_accession,
    outcome = outcome_trait,
    direction,
    mr_or,
    mr_or_lower,
    mr_or_upper,
    mr_p,
    mr_fdr_global
  )],
  coloc_wide,
  by = "accession"
)
integrated <- merge(
  integrated,
  credible_summary[, !"outcome_short"],
  by = "accession"
)
integrated[, outcome_short := unname(short_trait[accession])]
integrated[, evidence_tier := fifelse(
  pp_h4_strict_p12_gene_100kb >= 0.8 & pp_h4_strict_p12_gene_500kb >= 0.8,
  "Tier 1: robust to strict prior",
  "Tier 2: strong under primary prior; prior-sensitive"
)]
setorder(integrated, evidence_tier, -pp_h4_gene_500kb)
fwrite(integrated, file.path(results_dir, "FSHB_integrated_evidence.csv"))

md <- c(
  "# FSHB integrated causal-evidence table",
  "",
  "All eight outcomes pass PP.H4 >= 0.80 under the primary prior in both regional windows. Tier 1 additionally passes the strict p12=1e-6 sensitivity analysis in both windows.",
  "",
  "| Outcome | MR direction | OR (95% CI) | Global FDR | H4 100 kb | H4 500 kb | Strict H4 100 kb | Strict H4 500 kb | 95% shared-signal set | Tier |",
  "|---|---|---:|---:|---:|---:|---:|---:|---:|---|"
)
for (i in seq_len(nrow(integrated))) {
  z <- integrated[i]
  md <- c(md, sprintf(
    "| %s | %s | %.2f (%.2f–%.2f) | %.2g | %.3f | %.3f | %.3f | %.3f | %d SNPs | %s |",
    z$outcome_short, z$direction, z$mr_or, z$mr_or_lower, z$mr_or_upper,
    z$mr_fdr_global, z$pp_h4_gene_100kb, z$pp_h4_gene_500kb,
    z$pp_h4_strict_p12_gene_100kb, z$pp_h4_strict_p12_gene_500kb,
    z$credible_set_95_n, z$evidence_tier
  ))
}
writeLines(md, file.path(results_dir, "FSHB_integrated_evidence.md"), useBytes = TRUE)

message("Wrote integrated FSHB evidence tables and manuscript figures to ", results_dir)
