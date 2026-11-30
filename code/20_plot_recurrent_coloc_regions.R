#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
project_root <- if (length(args) >= 1L) args[[1L]] else "."
setwd(project_root)

results_dir <- file.path("data", "results")
figure_dir <- file.path(results_dir, "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
analysis_tmp <- file.path(Sys.getenv("SystemDrive", unset = "C:"), "tmp", "codex_coloc")
dir.create(analysis_tmp, recursive = TRUE, showWarnings = FALSE)

integrated <- fread(file.path(results_dir, "recurrent_coloc_integrated_evidence.csv"))
proteins <- c("FGF5", "RSPO3", "TFPI")
posterior_colours <- c("#56B4E9", "#E69F00", "#D55E00")

make_track <- function(x, position_col, p_col, y_label, sentinel_position, show_x = TRUE) {
  p <- ggplot(x, aes(x = get(position_col) / 1e6, y = -log10(get(p_col)), colour = SNP.PP.H4)) +
    geom_vline(xintercept = sentinel_position / 1e6, colour = "black", linetype = 2, linewidth = 0.35) +
    geom_point(size = 0.7, alpha = 0.78) +
    scale_colour_gradientn(
      colours = posterior_colours,
      values = c(0, 0.25, 1), limits = c(0, 1),
      name = "SNP posterior\nunder H4"
    ) +
    labs(x = if (show_x) "GRCh38 position (Mb)" else NULL, y = y_label) +
    theme_bw(base_size = 8.5) +
    theme(
      panel.grid.minor = element_blank(),
      plot.margin = margin(2, 4, 2, 4),
      axis.title.x = if (show_x) element_text() else element_blank(),
      axis.text.x = if (show_x) element_text() else element_blank(),
      axis.ticks.x = if (show_x) element_line() else element_blank()
    )
  p
}

alt_lines <- c(
  "# Figure alt text: recurrent-protein regional colocalization",
  "",
  "Dashed vertical lines mark each protein sentinel. Point colour encodes the SNP-level posterior probability under the shared-signal hypothesis, using a colour-blind-safe blue-to-orange-to-vermillion scale.",
  ""
)

for (protein_name in proteins) {
  z <- integrated[protein == protein_name]
  setorder(z, -pp_h4_gene_500kb)
  outcome_panels <- list()
  for (i in seq_len(nrow(z))) {
    row <- z[i]
    detail_path <- file.path(
      results_dir, sprintf("%s_coloc_details", protein_name),
      sprintf("%s_gene_500kb_coloc_snps.tsv.gz", row$accession)
    )
    x <- fread(detail_path, tmpdir = analysis_tmp)
    x <- x[
      is.finite(GENPOS) & is.finite(p_value_p) & p_value_p > 0 &
        is.finite(p_value_o) & p_value_o > 0 &
        is.finite(SNP.PP.H4)
    ]
    outcome_label <- paste(strwrap(row$outcome, width = 48), collapse = "\n")
    title <- sprintf(
      "%s | H4 %.3f; strict %.3f | 95%% set: %d SNP%s",
      outcome_label, row$pp_h4_gene_500kb, row$pp_h4_strict_p12_gene_500kb,
      row$credible_set_95_n, ifelse(row$credible_set_95_n == 1, "", "s")
    )
    p_pqtl <- make_track(
      x, "GENPOS", "p_value_p", expression(-log[10](italic(P))[pQTL]),
      row$sentinel_position, show_x = FALSE
    ) +
      labs(title = title) +
      guides(colour = "none") +
      theme(plot.title = element_text(size = 8.5, face = "bold", lineheight = 1.0))
    p_outcome <- make_track(
      x, "GENPOS", "p_value_o", expression(-log[10](italic(P))[disease]),
      row$sentinel_position, show_x = TRUE
    )
    outcome_panels[[i]] <- (p_pqtl / p_outcome) +
      plot_layout(heights = c(1, 1))
    alt_lines <- c(
      alt_lines,
      sprintf(
        "- %s, %s: the upper track shows protein-pQTL association strength and the lower track shows disease-GWAS association strength across the gene +/-500 kb region. PP.H4 was %.3f under the primary prior and %.3f under the strict prior; the 95%% shared-signal set contained %d SNPs and was led by %s.",
        protein_name, row$outcome, row$pp_h4_gene_500kb,
        row$pp_h4_strict_p12_gene_500kb, row$credible_set_95_n, row$top_shared_rsid
      )
    )
  }

  ncol <- if (nrow(z) == 2L) 2L else 2L
  combined <- wrap_plots(outcome_panels, ncol = ncol, guides = "collect") +
    plot_annotation(
      title = sprintf("%s regional pQTL-disease colocalization", protein_name),
      subtitle = "European-discovery pQTL; gene +/-500 kb; dashed line marks the protein sentinel",
      theme = theme(
        plot.title = element_text(size = 14, face = "bold"),
        plot.subtitle = element_text(size = 9)
      )
    ) & theme(legend.position = "bottom")

  width <- 12
  height <- if (nrow(z) <= 2L) 5.7 else if (nrow(z) == 3L) 10.5 else 10.5
  base <- file.path(figure_dir, sprintf("Figure_%s_regional_colocalization", protein_name))
  ggsave(paste0(base, ".png"), combined, width = width, height = height, dpi = 600, bg = "white")
  ggsave(paste0(base, ".pdf"), combined, width = width, height = height, bg = "white")
}

writeLines(alt_lines, file.path(results_dir, "recurrent_regional_coloc_figure_alt_text.md"), useBytes = TRUE)
message("Wrote recurrent-protein regional colocalization figures and alt text.")
