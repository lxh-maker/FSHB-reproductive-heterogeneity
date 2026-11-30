#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
project_root <- if (length(args) >= 1L) args[[1L]] else "."
if (!dir.exists(project_root)) stop("Project root does not exist: ", project_root)
setwd(project_root)

results_dir <- file.path("data", "results")
figure_dir <- file.path(results_dir, "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
analysis_tmp <- file.path(Sys.getenv("SystemDrive", unset = "C:"), "tmp", "codex_region_plots")
dir.create(analysis_tmp, recursive = TRUE, showWarnings = FALSE)

sig <- fread(file.path(results_dir, "sentinel_all_primary_significant_pairs.csv"))
sig <- sig[target_symbol %in% c("FGF5", "RSPO3", "TFPI")]

short_trait <- c(
  "Gestational hypertension" = "Gestational hypertension",
  "Pre-eclampsia" = "Pre-eclampsia",
  "Endometriosis" = "Endometriosis",
  "Leiomyoma of uterus" = "Leiomyoma",
  "Excessive frequent and irregular menstruation" = "Heavy/irregular menstruation",
  "Polyp of female genital tract" = "Genital tract polyp",
  "Polycystic ovarian syndrome" = "PCOS",
  "Ovarian cyst including follicular corpus luteum and other cysts" = "Ovarian cyst"
)

for (protein in c("FGF5", "RSPO3", "TFPI")) {
  s <- sig[target_symbol == protein]
  meta <- s[1L]
  plot_rows <- list()
  lead_rows <- list()

  for (i in seq_len(nrow(s))) {
    row <- s[i]
    path <- file.path(
      "data", "derived", "outcome_regions", protein,
      sprintf("%s_%s_500kb.tsv.gz", row$outcome_accession, protein)
    )
    d <- fread(path, tmpdir = analysis_tmp)
    d <- d[is.finite(base_pair_location) & is.finite(p_value) & p_value > 0]
    d[, `:=`(
      protein = protein,
      accession = row$outcome_accession,
      trait = unname(short_trait[row$outcome_trait]),
      position_mb = base_pair_location / 1e6,
      neg_log10_p = -log10(p_value)
    )]
    plot_rows[[length(plot_rows) + 1L]] <- d[, .(
      protein, accession, trait, position_mb, neg_log10_p, rsid, p_value
    )]
    lead_rows[[length(lead_rows) + 1L]] <- d[which.min(p_value), .(
      protein, accession, trait, position_mb, neg_log10_p, rsid, p_value
    )]
  }

  plot_data <- rbindlist(plot_rows)
  lead_data <- rbindlist(lead_rows)
  trait_order <- unique(s[order(mr_fdr_global), unname(short_trait[outcome_trait])])
  plot_data[, trait := factor(trait, levels = trait_order)]
  lead_data[, trait := factor(trait, levels = trait_order)]

  gene_box <- data.table(
    xmin = as.numeric(meta$gene_start) / 1e6,
    xmax = as.numeric(meta$gene_end) / 1e6
  )
  sentinel_mb <- as.numeric(meta$grch38_position) / 1e6
  facet_columns <- if (protein == "TFPI") 3 else 2
  p <- ggplot(plot_data, aes(position_mb, neg_log10_p)) +
    geom_rect(
      data = gene_box,
      aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
      inherit.aes = FALSE,
      fill = "#6BAED6", alpha = 0.14
    ) +
    geom_point(color = "#53677A", size = 0.7, alpha = 0.55) +
    geom_point(data = lead_data, color = "#C0392B", size = 2.0) +
    geom_vline(xintercept = sentinel_mb, color = "#D97706", linewidth = 0.65, linetype = "dashed") +
    facet_wrap(~trait, ncol = facet_columns, scales = "free_y") +
    labs(
      title = sprintf("%s outcome-region association architecture", protein),
      subtitle = sprintf("Blue band: %s gene; dashed line: pQTL sentinel %s; red: outcome lead SNP", protein, meta$rsid),
      x = sprintf("Chromosome %s position (Mb, GRCh38)", meta$chromosome),
      y = expression(-log[10](italic(P)))
    ) +
    theme_bw(base_size = 10.5) +
    theme(
      plot.title = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(color = "#4B5563", size = 9),
      strip.text = element_text(face = "bold"),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank()
    )

  height <- if (protein == "RSPO3") 7.0 else 4.5
  ggsave(
    file.path(figure_dir, sprintf("Figure_%s_outcome_regions.png", protein)),
    p, width = 10.0, height = height, dpi = 320, bg = "white"
  )
  ggsave(
    file.path(figure_dir, sprintf("Figure_%s_outcome_regions.pdf", protein)),
    p, width = 10.0, height = height, device = cairo_pdf, bg = "white"
  )
}

message("Wrote recurrent-protein outcome-region figures to ", figure_dir)
