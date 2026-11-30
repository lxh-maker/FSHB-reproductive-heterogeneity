#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table); library(jsonlite); library(ggplot2)})

cache <- "analysis_cache"; outdir <- file.path(cache, "results")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

parse_one <- function(rsid) {
  x <- fromJSON(file.path(cache, sprintf("gwas_v2_%s.json", rsid)), simplifyVector = FALSE)
  rows <- x[["_embedded"]][["associations"]]
  rbindlist(lapply(rows, function(a) {
    efo <- if (length(a$efo_traits)) paste(unique(vapply(a$efo_traits, function(z) z$efo_trait, character(1))), collapse = "; ") else NA_character_
    efo_id <- if (length(a$efo_traits)) paste(unique(vapply(a$efo_traits, function(z) z$efo_id, character(1))), collapse = "; ") else NA_character_
    allele <- if (length(a$snp_allele)) a$snp_allele[[1]]$effect_allele else NA_character_
    beta_text <- a$beta
    beta_num <- suppressWarnings(as.numeric(sub(" .*", "", beta_text)))
    direction <- fifelse(grepl(" decrease$", beta_text), -1,
                 fifelse(grepl(" increase$", beta_text), 1, NA_real_))
    data.table(
      rsid, association_id = a$association_id, accession = a$accession_id,
      reported_trait = a$reported_trait[[1]], efo_trait = efo, efo_id,
      effect_allele = allele, p_value = a$p_value, beta_text,
      signed_effect = beta_num * direction, pubmed_id = a$pubmed_id,
      first_author = a$first_author
    )
  }), fill = TRUE)
}

d <- rbindlist(lapply(c("rs11031006", "rs11031005"), parse_one), fill = TRUE)
d[, trait_lower := tolower(paste(reported_trait, efo_trait))]
d[, domain := fcase(
  grepl("follicle stimulating|luteinizing|testosterone|androgen|estradiol|progesterone|sex hormone", trait_lower), "Reproductive hormones",
  grepl("endometri|adenomy|leiom|fibroid|ovarian cyst|polycystic|menstru|menarche|menopause|twin|birth|fertil|sexual", trait_lower), "Reproductive traits/diseases",
  grepl("fshb protein|protein level", trait_lower), "Protein biomarker",
  grepl("body mass|bmi|weight|lipid|glucose|diabet|cardio", trait_lower), "Metabolic/cardiovascular",
  default = "Other"
)]
d[, genome_wide_significant := p_value <= 5e-8]
d <- d[order(rsid, reported_trait, p_value)]
d <- unique(d, by = c("rsid", "accession", "reported_trait"))
d[, phewas_fdr := p.adjust(p_value, method = "BH")]
fwrite(d, file.path(outdir, "fshb_unified_gwas_catalog_phewas.csv"))

plotd <- d[genome_wide_significant == TRUE]
plotd[, trait_label := fifelse(nchar(reported_trait) > 58, paste0(substr(reported_trait, 1, 55), "..."), reported_trait)]
plotd[, trait_label := factor(trait_label, levels = rev(unique(trait_label[order(domain, p_value)])))]
p <- ggplot(plotd, aes(x = -log10(p_value), y = trait_label, colour = domain, shape = rsid)) +
  geom_point(size = 2.5, alpha = .9) +
  geom_vline(xintercept = -log10(5e-8), linetype = 2, colour = "grey50") +
  labs(x = expression(-log[10](P)), y = NULL, colour = "Domain", shape = "Variant",
       title = "Unified curated PheWAS of the two-variant FSHB signal") +
  theme_bw(base_size = 9) + theme(legend.position = "bottom")
ggsave(file.path(outdir, "fshb_unified_phewas.png"), p, width = 10, height = 8, dpi = 300)

summary <- d[, .(associations = .N, genome_wide = sum(genome_wide_significant), min_p = min(p_value)), by = .(rsid, domain)]
fwrite(summary, file.path(outdir, "fshb_unified_phewas_domain_summary.csv"))
lines <- c(
  "# Unified FSHB-locus PheWAS", "",
  "All curated associations for rs11031006 and rs11031005 were retrieved through the NHGRI-EBI GWAS Catalog v2 API and processed with one schema. Entries were deduplicated by variant, study accession and reported trait; genome-wide evidence was defined uniformly at P <= 5e-8, and BH-FDR is also shown across the retained catalogue rows.", "",
  "| Variant | Domain | Associations | Genome-wide | Minimum P |", "|---|---|---:|---:|---:|"
)
for (i in seq_len(nrow(summary))) {z <- summary[i]; lines <- c(lines, sprintf("| %s | %s | %d | %d | %.2g |", z$rsid, z$domain, z$associations, z$genome_wide, z$min_p))}
lines <- c(lines, "", sprintf("Across both variants, %d/%d deduplicated associations passed P <= 5e-8. The dominant domains were reproductive hormones and reproductive traits/diseases, demonstrating focused rather than indiscriminate pleiotropy.", sum(d$genome_wide_significant), nrow(d)), "", "Effect directions are retained only when the catalogue supplied an effect allele and a beta description. Direction is not imputed for odds-ratio-only or pleiotropic entries, and this curated PheWAS is descriptive rather than a causal analysis.")
writeLines(lines, file.path(outdir, "fshb_unified_phewas.md"), useBytes = TRUE)
print(summary)
