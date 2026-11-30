#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(Rsamtools)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5L) {
  stop("Usage: 29_fetch_remote_tabix_region.R <url> <chrom> <start> <end> <output.tsv.gz>")
}
url <- args[[1L]]
chrom <- args[[2L]]
start <- as.integer(args[[3L]])
end <- as.integer(args[[4L]])
output <- args[[5L]]

columns <- c(
  "chromosome", "base_pair_location", "effect_allele", "other_allele",
  "beta", "standard_error", "effect_allele_frequency", "p_value",
  "rsid", "rs_id", "n_studies", "effects", "hm_coordinate_conversion",
  "hm_code", "variant_id"
)
region <- GRanges(seqnames = chrom, ranges = IRanges(start = start, end = end))
lines <- scanTabix(TabixFile(url, index = paste0(url, ".tbi")), param = region)[[1L]]
if (length(lines) == 0L) {
  result <- data.table()
} else {
  result <- fread(
    text = paste(lines, collapse = "\n"), sep = "\t", header = FALSE,
    na.strings = c("#NA", "NA", "")
  )
  if (ncol(result) == length(columns)) {
    setnames(result, columns)
  } else {
    message("Unexpected field count: ", ncol(result), "; retaining V1...Vn names")
  }
}
dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
fwrite(result, output, sep = "\t", compress = "gzip")
message(sprintf("Wrote %s rows for chr%s:%s-%s", nrow(result), chrom, start, end))
