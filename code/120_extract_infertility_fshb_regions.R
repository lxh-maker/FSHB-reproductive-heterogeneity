suppressPackageStartupMessages({
  library(Rsamtools)
  library(GenomicRanges)
})

out_dir <- Sys.getenv("FSHB_R_OUT", unset = file.path("C:/Windows/Temp", "fshb_review5_infertility_regions"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

studies <- c(
  GCST90483463 = "Female infertility, all causes (European)",
  GCST90483464 = "Female infertility, anatomical (European)",
  GCST90483465 = "Female infertility, anovulatory (European)",
  GCST90483466 = "Female infertility, idiopathic exclusion definition (European)",
  GCST90483467 = "Female infertility, idiopathic EHR inclusion definition (European)"
)

cols <- c(
  "chromosome", "base_pair_location", "effect_allele", "other_allele",
  "beta", "standard_error", "effect_allele_frequency", "p_value",
  "rsid", "rs_id", "n_cases", "n_controls", "direction", "HetISq",
  "HetChiSq", "HetDf", "HetPVal", "hm_coordinate_conversion", "hm_code",
  "variant_id"
)

base <- "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90483001-GCST90484000"
all_sentinel <- list()
for (id in names(studies)) {
  url <- sprintf("%s/%s/harmonised/%s.h.tsv.gz", base, id, id)
  tf <- TabixFile(url, index = paste0(url, ".tbi"))
  # Wide enough to find the GRCh38 lift of the GRCh37 FSHB sentinel.
  z <- scanTabix(tf, param = GRanges("11", IRanges(29500000, 31000000)))[[1]]
  if (!length(z)) stop("No chr11 rows for ", id)
  d <- read.delim(text = z, header = FALSE, col.names = cols, stringsAsFactors = FALSE)
  d$study_accession <- id
  d$phenotype <- unname(studies[id])
  write.table(d, file.path(out_dir, paste0(id, "_FSHB_GRCh38.tsv")), sep = "\t", row.names = FALSE, quote = FALSE)
  s <- d[d$rsid %in% c("rs11031006", "rs11031005") | d$rs_id %in% c("rs11031006", "rs11031005"), ]
  if (!nrow(s)) warning("Sentinel not found for ", id)
  all_sentinel[[id]] <- s
}

sent <- do.call(rbind, all_sentinel)
write.csv(sent, file.path(out_dir, "infertility_subtypes_FSHB_sentinels_source_orientation.csv"), row.names = FALSE)
cat("Saved", nrow(sent), "sentinel rows across", length(studies), "studies\n")
