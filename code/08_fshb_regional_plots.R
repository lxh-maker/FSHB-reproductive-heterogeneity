#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
project_root <- if (length(args) >= 1L) args[[1L]] else "."
setwd(project_root)
project_path <- normalizePath(".", winslash = "/", mustWork = TRUE)
project_drive <- substr(project_path, 1L, 2L)
fread_tmpdir <- paste0(project_drive, "/ChatGPT/rtmp")
dir.create(fread_tmpdir, recursive = TRUE, showWarnings = FALSE)

detail_dir <- file.path("data", "results", "FSHB_coloc_details")
figure_dir <- file.path("data", "results", "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

tier1 <- data.table(
  accession = c("GCST90454213", "GCST90454215", "GCST90454221", "GCST90454204"),
  outcome_short = c("Endometriosis", "Ovarian cyst", "Excessive/irregular menstruation", "Leiomyoma")
)

plot_rows <- list()
credible_rows <- list()
for (i in seq_len(nrow(tier1))) {
  z <- tier1[i]
  path <- file.path(detail_dir, sprintf("%s_gene_100kb_coloc_snps.tsv.gz", z$accession))
  x <- fread(path, tmpdir = fread_tmpdir)
  setorder(x, -SNP.PP.H4)
  x[, posterior_rank := seq_len(.N)]
  x[, cumulative_pp_h4 := cumsum(SNP.PP.H4)]
  crossing <- which(x$cumulative_pp_h4 >= 0.95)[1L]
  if (is.na(crossing)) crossing <- nrow(x)
  x[, in_credible_set_95 := posterior_rank <= crossing]
  x[, is_sentinel := GENPOS == 30204981L]
  x[, `:=`(accession = z$accession, outcome_short = z$outcome_short)]

  credible_rows[[length(credible_rows) + 1L]] <- x[in_credible_set_95 == TRUE, .(
    accession,
    outcome_short,
    posterior_rank,
    rsid,
    position = GENPOS,
    allele0 = ALLELE0,
    allele1_effect = ALLELE1,
    SNP.PP.H4,
    cumulative_pp_h4,
    beta_pqtl = BETA,
    se_pqtl = SE,
    p_pqtl = p_value_p,
    beta_outcome_aligned = beta_o,
    se_outcome = standard_error,
    p_outcome = p_value_o,
    is_sentinel
  )]

  p_data <- x[, .(
    outcome_short,
    trait_type = "FSHB pQTL",
    position_mb = GENPOS / 1e6,
    log10p = -log10(pmax(p_value_p, 1e-300)),
    in_credible_set_95,
    is_sentinel
  )]
  o_data <- x[, .(
    outcome_short,
    trait_type = "Disease GWAS",
    position_mb = GENPOS / 1e6,
    log10p = -log10(pmax(p_value_o, 1e-300)),
    in_credible_set_95,
    is_sentinel
  )]
  plot_rows[[length(plot_rows) + 1L]] <- rbind(p_data, o_data)
}

plot_data <- rbindlist(plot_rows)
plot_data[, highlight := fifelse(
  is_sentinel,
  "Sentinel rs11031006",
  fifelse(in_credible_set_95, "Other 95% set variant", "Background")
)]
plot_data[, panel := paste(outcome_short, trait_type, sep = " | ")]
panel_levels <- as.vector(rbind(
  paste(tier1$outcome_short, "FSHB pQTL", sep = " | "),
  paste(tier1$outcome_short, "Disease GWAS", sep = " | ")
))
plot_data[, panel := factor(panel, levels = panel_levels)]

regional <- ggplot(plot_data, aes(x = position_mb, y = log10p)) +
  geom_vline(xintercept = 30.204981, colour = "#C4413A", linetype = 2, linewidth = 0.45) +
  geom_point(data = plot_data[highlight == "Background"], colour = "grey70", size = 0.65, alpha = 0.65) +
  geom_point(
    data = plot_data[highlight != "Background"],
    aes(colour = highlight, shape = highlight),
    size = 2.2
  ) +
  facet_wrap(~panel, ncol = 2, scales = "free_y") +
  scale_colour_manual(values = c("Other 95% set variant" = "#2F7D32", "Sentinel rs11031006" = "#C4413A")) +
  scale_shape_manual(values = c("Other 95% set variant" = 17, "Sentinel rs11031006" = 19)) +
  labs(x = "Chromosome 11 position (Mb, GRCh38)", y = "-log10(P)", colour = NULL, shape = NULL) +
  theme_bw(base_size = 9) +
  theme(
    legend.position = "top",
    panel.grid.minor = element_blank(),
    strip.text = element_text(size = 8.5)
  )

ggsave(file.path(figure_dir, "Figure_FSHB_regional_Tier1.png"), regional, width = 9.2, height = 9.5, dpi = 320)
ggsave(file.path(figure_dir, "Figure_FSHB_regional_Tier1.pdf"), regional, width = 9.2, height = 9.5)
fwrite(rbindlist(credible_rows), file.path("data", "results", "FSHB_Tier1_credible_variants.csv"))

message("Wrote Tier 1 FSHB regional plot and credible-variant table.")
