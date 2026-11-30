suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(Rsamtools)
  library(yaml)
})

cfg <- yaml::read_yaml("scripts/config.yaml")
manifest <- data.table::fread(cfg$project$primary_manifest)

gwas_ssf_columns <- c(
  "chromosome", "base_pair_location", "effect_allele", "other_allele",
  "beta", "standard_error", "effect_allele_frequency", "p_value",
  "rsid", "rs_id", "n_studies", "effects", "hm_coordinate_conversion",
  "hm_code", "variant_id"
)

build_harmonised_url <- function(accession) {
  acc <- accession
  base <- manifest[accession == acc, summary_stats_base]
  if (length(base) != 1L) {
    stop(sprintf("Accession %s is absent or duplicated in the disease manifest", accession))
  }
  sprintf("%s/harmonised/%s.h.tsv.gz", base, accession)
}

query_outcome_region <- function(accession, chrom, start, end) {
  acc <- accession
  row <- manifest[accession == acc]
  if (nrow(row) != 1L) stop(sprintf("Unknown accession: %s", accession))

  url <- build_harmonised_url(accession)
  region <- GenomicRanges::GRanges(
    seqnames = as.character(chrom),
    ranges = IRanges::IRanges(start = as.integer(start), end = as.integer(end))
  )
  lines <- Rsamtools::scanTabix(Rsamtools::TabixFile(url), param = region)[[1L]]

  if (length(lines) == 0L) return(data.table())
  raw <- data.table::fread(
    text = paste(lines, collapse = "\n"),
    sep = "\t",
    header = FALSE,
    col.names = gwas_ssf_columns,
    na.strings = c("#NA", "NA", "")
  )

  raw[, `:=`(
    snp = fifelse(!is.na(rsid) & nzchar(rsid), rsid, variant_id),
    eaf = effect_allele_frequency,
    p = p_value,
    se = standard_error,
    n = as.integer(row$cases + row$controls),
    cases = as.integer(row$cases),
    controls = as.integer(row$controls),
    accession = acc
  )]
  raw[]
}

parse_args <- function(args) {
  if (length(args) != 5L) {
    stop(
      paste(
        "Usage:",
        "Rscript scripts/00_fetch_outcome_regions.R",
        "<accession> <chromosome> <start> <end> <output.tsv.gz>"
      )
    )
  }
  list(
    accession = args[[1L]],
    chrom = args[[2L]],
    start = as.integer(args[[3L]]),
    end = as.integer(args[[4L]]),
    output = args[[5L]]
  )
}

if (sys.nframe() == 0L) {
  opt <- parse_args(commandArgs(trailingOnly = TRUE))
  dir.create(dirname(opt$output), recursive = TRUE, showWarnings = FALSE)
  result <- query_outcome_region(opt$accession, opt$chrom, opt$start, opt$end)
  data.table::fwrite(result, opt$output, sep = "\t", compress = "gzip")
  message(sprintf(
    "Wrote %s variants for %s, chr%s:%s-%s to %s",
    nrow(result), opt$accession, opt$chrom, opt$start, opt$end, opt$output
  ))
}
