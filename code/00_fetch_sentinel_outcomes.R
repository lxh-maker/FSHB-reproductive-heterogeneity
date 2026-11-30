suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(Rsamtools)
  library(yaml)
})

cfg <- yaml::read_yaml("scripts/config.yaml")
manifest <- data.table::fread(cfg$project$primary_manifest)
sentinel_path <- "data/derived/ukb_ppp_cis_sentinels.csv"

gwas_ssf_columns <- c(
  "chromosome", "base_pair_location", "effect_allele", "other_allele",
  "beta", "standard_error", "effect_allele_frequency", "p_value",
  "rsid", "rs_id", "n_studies", "effects", "hm_coordinate_conversion",
  "hm_code", "variant_id"
)

parse_args <- function(args) {
  if (length(args) != 2L) {
    stop(paste(
      "Usage: Rscript scripts/00_fetch_sentinel_outcomes.R",
      "<accession> <output.tsv.gz>"
    ))
  }
  list(accession = args[[1L]], output = args[[2L]])
}

build_url <- function(accession) {
  acc <- accession
  row <- manifest[accession == acc]
  if (nrow(row) != 1L) stop(sprintf("Unknown accession: %s", accession))
  sprintf(
    "%s/harmonised/%s.h.tsv.gz",
    row$summary_stats_base[[1L]], accession
  )
}

build_index_path <- function(accession) {
  file.path("data", "raw", "gwas_indexes", sprintf("%s.h.tsv.gz.tbi", accession))
}

fetch_sentinel_outcomes <- function(accession) {
  acc <- accession
  row <- manifest[accession == acc]
  if (nrow(row) != 1L) stop(sprintf("Unknown accession: %s", accession))
  sentinels <- data.table::fread(sentinel_path)
  positions <- unique(sentinels[
    variant_chromosome %chin% as.character(1:22),
    .(chromosome = as.character(variant_chromosome),
      base_pair_location = as.integer(variant_position))
  ])
  positions[, chr_order := as.integer(chromosome)]
  setorder(positions, chr_order, base_pair_location)
  positions[, chr_order := NULL]

  regions <- GenomicRanges::GRanges(
    seqnames = positions$chromosome,
    ranges = IRanges::IRanges(
      start = positions$base_pair_location,
      end = positions$base_pair_location
    )
  )
  index_path <- build_index_path(accession)
  tabix <- if (file.exists(index_path)) {
    Rsamtools::TabixFile(build_url(accession), index = index_path)
  } else {
    warning(sprintf(
      "Local index not found at %s; using the slower remote index",
      index_path
    ))
    Rsamtools::TabixFile(build_url(accession))
  }
  Rsamtools::open.TabixFile(tabix)
  on.exit(Rsamtools::close.TabixFile(tabix), add = TRUE)
  chunk_size <- as.integer(Sys.getenv("SENTINEL_CHUNK_SIZE", "100"))
  limit <- as.integer(Sys.getenv("SENTINEL_LIMIT", "0"))
  if (is.finite(limit) && limit > 0L) {
    regions <- regions[seq_len(min(limit, length(regions)))]
  }
  chunk_id <- ceiling(seq_along(regions) / chunk_size)
  chunks <- split(seq_along(regions), chunk_id)
  records <- character()
  for (i in seq_along(chunks)) {
    message(sprintf(
      "Querying %s: chunk %s/%s (%s positions)",
      accession, i, length(chunks), length(chunks[[i]])
    ))
    part <- Rsamtools::scanTabix(tabix, param = regions[chunks[[i]]])
    records <- c(records, unlist(part, use.names = FALSE))
  }

  if (length(records) == 0L) return(data.table())
  outcome <- unique(data.table::fread(
    text = paste(records, collapse = "\n"),
    sep = "\t",
    header = FALSE,
    col.names = gwas_ssf_columns,
    na.strings = c("#NA", "NA", "")
  ))

  joined <- merge(
    sentinels,
    outcome,
    by.x = c("variant_chromosome", "variant_position", "rsid"),
    by.y = c("chromosome", "base_pair_location", "rsid"),
    all.x = FALSE,
    all.y = FALSE,
    suffixes = c("_exposure", "_outcome")
  )
  joined[, `:=`(
    outcome_accession = accession,
    outcome_trait = row$trait[[1L]],
    outcome_group = row$group[[1L]],
    outcome_cases = as.integer(row$cases[[1L]]),
    outcome_controls = as.integer(row$controls[[1L]]),
    outcome_n = as.integer(row$cases[[1L]] + row$controls[[1L]])
  )]
  joined[]
}

if (sys.nframe() == 0L) {
  opt <- parse_args(commandArgs(trailingOnly = TRUE))
  result <- fetch_sentinel_outcomes(opt$accession)
  dir.create(dirname(opt$output), recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(result, opt$output, sep = "\t", compress = "gzip")
  message(sprintf(
    "Matched %s of 1,955 cis sentinel associations for %s",
    nrow(result), opt$accession
  ))
}
