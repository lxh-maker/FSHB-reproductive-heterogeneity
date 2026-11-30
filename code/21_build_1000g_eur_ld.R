#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(Rsamtools)
  library(GenomicRanges)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) stop("Usage: Rscript 21_build_1000g_eur_ld.R <project_root> <protein>")
project_root <- args[[1L]]
protein <- toupper(args[[2L]])
setwd(project_root)

targets <- list(
  FSHB = list(chromosome = "11", detail_dir = "FSHB_coloc_details"),
  FGF5 = list(chromosome = "4", detail_dir = "FGF5_coloc_details"),
  RSPO3 = list(chromosome = "6", detail_dir = "RSPO3_coloc_details"),
  TFPI = list(chromosome = "2", detail_dir = "TFPI_coloc_details")
)
if (!protein %chin% names(targets)) stop("Unsupported protein: ", protein)
spec <- targets[[protein]]

results_dir <- file.path("data", "results")
detail_dir <- file.path(results_dir, spec$detail_dir)
ld_dir <- file.path("data", "raw", "ld_reference", "1000g_highcov_eur_unrelated")
dir.create(ld_dir, recursive = TRUE, showWarnings = FALSE)
analysis_tmp <- file.path(Sys.getenv("SystemDrive", unset = "C:"), "tmp", "codex_ld")
dir.create(analysis_tmp, recursive = TRUE, showWarnings = FALSE)

detail_files <- list.files(detail_dir, pattern = "_gene_500kb_coloc_snps[.]tsv[.]gz$", full.names = TRUE)
if (!length(detail_files)) stop("No gene +/-500 kb detail files found for ", protein)
detail <- rbindlist(lapply(detail_files, function(path) {
  x <- fread(path, select = c("GENPOS", "ALLELE0", "ALLELE1"), tmpdir = analysis_tmp)
  x[, source_file := basename(path)]
  x
}), fill = TRUE)
detail <- detail[
  nchar(ALLELE0) == 1L & nchar(ALLELE1) == 1L &
    ALLELE0 %chin% c("A", "C", "G", "T") & ALLELE1 %chin% c("A", "C", "G", "T")
]
detail[, variant_key := paste(
  spec$chromosome, GENPOS, pmin(ALLELE0, ALLELE1), pmax(ALLELE0, ALLELE1), sep = ":"
)]
requested <- unique(detail[, .(GENPOS, variant_key)])
setorder(requested, GENPOS)

base_url <- paste0(
  "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/",
  "1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/"
)
vcf_url <- paste0(
  base_url, "1kGP_high_coverage_Illumina.chr", spec$chromosome,
  ".filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
)
panel_url <- paste0(
  "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/",
  "integrated_call_samples_v3.20130502.ALL.panel"
)

message("Reading Phase 3 population panel...")
panel_cache <- file.path(analysis_tmp, "integrated_call_samples_v3.20130502.ALL.panel")
if (!file.exists(panel_cache)) {
  download.file(panel_url, panel_cache, mode = "wb", quiet = TRUE)
}
panel <- fread(panel_cache)
eur_samples <- panel[super_pop == "EUR", sample]
if (length(eur_samples) != 503L) stop("Expected 503 unrelated Phase 3 EUR samples; found ", length(eur_samples))

message("Reading remote VCF header for chr", spec$chromosome, "...")
tabix <- TabixFile(vcf_url, index = paste0(vcf_url, ".tbi"))
header <- headerTabix(tabix)$header
column_line <- header[startsWith(header, "#CHROM")]
if (length(column_line) != 1L) stop("Could not identify VCF column header")
vcf_columns <- strsplit(column_line, "\t", fixed = TRUE)[[1L]]
vcf_samples <- vcf_columns[-seq_len(9L)]
sample_match <- match(eur_samples, vcf_samples)
if (anyNA(sample_match)) stop("Some Phase 3 EUR samples are absent from the high-coverage VCF")
sample_columns <- 9L + sample_match

message("Fetching the target regional span in 50 kb blocks from chr", spec$chromosome, "...")
positions <- requested$GENPOS
block_starts <- seq(min(positions), max(positions), by = 50000L)
record_chunks <- vector("list", length(block_starts))
for (i in seq_along(block_starts)) {
  block_end <- min(block_starts[[i]] + 49999L, max(positions))
  ranges <- GRanges(
    seqnames = paste0("chr", spec$chromosome),
    ranges = IRanges(start = block_starts[[i]], end = block_end)
  )
  record_chunks[[i]] <- unlist(scanTabix(tabix, param = ranges), use.names = FALSE)
  message(
    "  block ", i, "/", length(record_chunks), " [", block_starts[[i]], "-", block_end,
    "]: ", length(record_chunks[[i]]), " records"
  )
}
records <- unique(unlist(record_chunks, use.names = FALSE))

target_keys <- requested$variant_key
variant_rows <- list()
genotype_rows <- list()
for (line in records) {
  fields <- strsplit(line, "\t", fixed = TRUE)[[1L]]
  if (length(fields) < 10L) next
  ref <- fields[[4L]]
  alt <- fields[[5L]]
  if (nchar(ref) != 1L || nchar(alt) != 1L || grepl(",", alt, fixed = TRUE)) next
  position <- as.integer(fields[[2L]])
  key <- paste(spec$chromosome, position, min(ref, alt), max(ref, alt), sep = ":")
  if (!key %chin% target_keys) next

  format_fields <- strsplit(fields[[9L]], ":", fixed = TRUE)[[1L]]
  gt_index <- match("GT", format_fields)
  if (is.na(gt_index)) next
  sample_fields <- fields[sample_columns]
  if (gt_index == 1L) {
    gt <- sub(":.*$", "", sample_fields)
  } else {
    gt <- vapply(strsplit(sample_fields, ":", fixed = TRUE), function(z) {
      if (length(z) >= gt_index) z[[gt_index]] else "."
    }, character(1L))
  }
  dosage <- rep(NA_real_, length(gt))
  dosage[gt %chin% c("0|0", "0/0")] <- 0
  dosage[gt %chin% c("0|1", "1|0", "0/1", "1/0")] <- 1
  dosage[gt %chin% c("1|1", "1/1")] <- 2
  call_rate <- mean(is.finite(dosage))
  allele_frequency <- mean(dosage, na.rm = TRUE) / 2
  maf <- min(allele_frequency, 1 - allele_frequency)
  if (!is.finite(maf) || call_rate < 0.95 || maf < 0.01) next

  variant_rows[[length(variant_rows) + 1L]] <- data.table(
    variant_key = key,
    chromosome = spec$chromosome,
    position = position,
    vcf_id = fields[[3L]],
    ref = ref,
    alt = alt,
    alt_frequency_eur = allele_frequency,
    maf_eur = maf,
    call_rate_eur = call_rate
  )
  genotype_rows[[length(genotype_rows) + 1L]] <- dosage
}

if (!length(variant_rows)) stop("No eligible EUR reference variants matched for ", protein)
variants <- rbindlist(variant_rows)
genotypes <- do.call(rbind, genotype_rows)
rownames(genotypes) <- variants$variant_key
colnames(genotypes) <- eur_samples

reference <- list(
  protein = protein,
  chromosome = spec$chromosome,
  source = "1000 Genomes high-coverage phased panel, GRCh38, 20220422 release",
  population = "503 unrelated Phase 3 EUR samples",
  vcf_url = vcf_url,
  sample_ids = eur_samples,
  variants = variants,
  alt_dosage = genotypes
)
output <- file.path(ld_dir, sprintf("%s_chr%s_1000g_eur_ld_reference.rds", protein, spec$chromosome))
saveRDS(reference, output, compress = "gzip")

qc <- data.table(
  protein = protein,
  chromosome = spec$chromosome,
  requested_unique_snp_positions = nrow(requested),
  remote_records_returned = length(records),
  matched_common_biallelic_snps = nrow(variants),
  match_fraction = nrow(variants) / nrow(requested),
  eur_samples = length(eur_samples),
  min_maf = min(variants$maf_eur),
  median_maf = median(variants$maf_eur),
  min_call_rate = min(variants$call_rate_eur),
  output = output
)
fwrite(qc, file.path(ld_dir, sprintf("%s_chr%s_1000g_eur_ld_qc.csv", protein, spec$chromosome)))
print(qc)
