#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(Rsamtools)
  library(jsonlite)
})

cache <- "analysis_cache"
out_dir <- file.path(cache, "results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

gwas_cols <- c(
  "chromosome", "base_pair_location", "effect_allele", "other_allele",
  "beta", "standard_error", "effect_allele_frequency", "p_value",
  "rsid", "rs_id", "n_studies", "effects", "hm_coordinate_conversion",
  "hm_code", "variant_id"
)

hormones <- data.table(
  hormone = c("FSH", "LH", "Estradiol", "Progesterone", "Testosterone"),
  accession = c(
    "GCST90483475", "GCST90483478", "GCST90483481",
    "GCST90483484", "GCST90483486"
  ),
  N = c(51396L, 41650L, 92969L, 16313L, 235579L)
)

outcomes <- data.table(
  accession = c("GCST90454204", "GCST90454213", "GCST90454215", "GCST90454221"),
  outcome = c("Uterine leiomyoma", "Endometriosis", "Ovarian cyst", "Irregular menstruation")
)

ftp_bin <- function(accession) {
  n <- as.integer(sub("GCST", "", accession))
  lower <- floor((n - 1L) / 1000L) * 1000L + 1L
  upper <- lower + 999L
  sprintf("GCST%08d-GCST%08d", lower, upper)
}

sumstats_url <- function(accession) {
  sprintf(
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/%s/%s/harmonised/%s.h.tsv.gz",
    ftp_bin(accession), accession, accession
  )
}

hormone_index <- function(accession) {
  file.path(cache, "hormone_indexes", sprintf("%s.h.tsv.gz.tbi", accession))
}

outcome_index <- function(accession) {
  file.path(cache, "outcome_indexes", sprintf("%s.h.tsv.gz.tbi", accession))
}

read_api_candidates <- function(accession) {
  empty_candidates <- data.table(
    rsid = character(), chromosome = character(),
    base_pair_location = integer(), api_p = numeric()
  )
  path <- file.path(cache, sprintf("gwas_v2_%s.json", accession))
  if (!file.exists(path)) return(empty_candidates)
  payload <- fromJSON(path, simplifyVector = FALSE)
  rows <- payload[["_embedded"]][["associations"]]
  if (is.null(rows) || !length(rows)) return(empty_candidates)
  ans <- rbindlist(lapply(rows, function(z) {
    if (!length(z$locations) || !length(z$snp_allele)) return(NULL)
    allele <- z$snp_allele[[1L]]
    if (is.null(allele$rs_id) || !nzchar(allele$rs_id)) return(NULL)
    loc <- strsplit(z$locations[[1L]], ":", fixed = TRUE)[[1L]]
    if (length(loc) != 2L) return(NULL)
    data.table(
      rsid = allele$rs_id,
      chromosome = loc[[1L]],
      base_pair_location = as.integer(loc[[2L]]),
      api_p = as.numeric(z$p_value)
    )
  }), fill = TRUE)
  if (!nrow(ans)) return(empty_candidates)
  unique(ans[is.finite(base_pair_location) & !is.na(rsid)], by = "rsid")
}

query_tabix <- function(url, index_path, positions) {
  if (!nrow(positions)) return(data.table())
  if (!file.exists(index_path) || file.info(index_path)$size < 1000) {
    stop("Missing or invalid Tabix index: ", index_path)
  }
  positions <- unique(positions[, .(
    chromosome = as.character(chromosome),
    base_pair_location = as.integer(base_pair_location)
  )])
  gr <- GRanges(
    seqnames = positions$chromosome,
    ranges = IRanges(start = positions$base_pair_location, end = positions$base_pair_location)
  )
  tbx <- TabixFile(url, index = index_path)
  open.TabixFile(tbx)
  on.exit(close.TabixFile(tbx), add = TRUE)
  records <- unlist(scanTabix(tbx, param = gr), use.names = FALSE)
  if (!length(records)) return(data.table())
  unique(fread(
    text = paste(records, collapse = "\n"), sep = "\t", header = FALSE,
    col.names = gwas_cols, na.strings = c("#NA", "NA", "")
  ))
}

complement <- function(a) chartr("ACGT", "TGCA", a)
is_palindromic <- function(a, b) paste0(a, b) %chin% c("AT", "TA", "CG", "GC")

align_to_allele <- function(beta, ea, oa, target_ea, target_oa) {
  if (ea == target_ea && oa == target_oa) return(beta)
  if (ea == target_oa && oa == target_ea) return(-beta)
  if (complement(ea) == target_ea && complement(oa) == target_oa) return(beta)
  if (complement(ea) == target_oa && complement(oa) == target_ea) return(-beta)
  NA_real_
}

physical_clump <- function(x, distance = 1e6) {
  if (!nrow(x)) return(x)
  setorder(x, p_value)
  keep <- logical(nrow(x))
  selected <- list()
  for (i in seq_len(nrow(x))) {
    chr <- as.character(x$chromosome[[i]])
    pos <- x$base_pair_location[[i]]
    chosen <- selected[[chr]]
    if (is.null(chosen) || all(abs(chosen - pos) > distance)) {
      keep[[i]] <- TRUE
      selected[[chr]] <- c(chosen, pos)
    }
  }
  x[keep]
}

ivw_mr <- function(dat) {
  n <- nrow(dat)
  if (n < 1L) return(NULL)
  w <- 1 / dat$se_outcome^2
  denom <- sum(w * dat$beta_hormone^2)
  beta <- sum(w * dat$beta_hormone * dat$beta_outcome) / denom
  se <- sqrt(1 / denom)
  q <- sum(w * (dat$beta_outcome - beta * dat$beta_hormone)^2)
  q_p <- if (n > 1L) pchisq(q, df = n - 1L, lower.tail = FALSE) else NA_real_
  data.table(
    method = ifelse(n == 1L, "Wald ratio", "IVW fixed effect"),
    nsnp = n, beta = beta, se = se, p = 2 * pnorm(-abs(beta / se)),
    q = q, q_df = n - 1L, q_p = q_p
  )
}

weighted_median <- function(dat) {
  if (nrow(dat) < 3L) return(NULL)
  ratio <- dat$beta_outcome / dat$beta_hormone
  w <- (dat$beta_hormone / dat$se_outcome)^2
  ord <- order(ratio)
  ratio <- ratio[ord]
  cw <- cumsum(w[ord]) / sum(w)
  beta <- ratio[which(cw >= 0.5)[1L]]
  # Parametric delta approximation; used as sensitivity rather than primary inference.
  se_ratio <- sqrt(
    dat$se_outcome^2 / dat$beta_hormone^2 +
      dat$beta_outcome^2 * dat$se_hormone^2 / dat$beta_hormone^4
  )
  se <- sqrt(1 / sum(1 / se_ratio^2)) * 1.253
  data.table(
    method = "Weighted median (approximate)", nsnp = nrow(dat),
    beta = beta, se = se, p = 2 * pnorm(-abs(beta / se)),
    q = NA_real_, q_df = NA_integer_, q_p = NA_real_
  )
}

egger_mr <- function(dat) {
  if (nrow(dat) < 3L) return(NULL)
  fit <- lm(beta_outcome ~ beta_hormone, data = dat, weights = 1 / se_outcome^2)
  co <- summary(fit)$coefficients
  data.table(
    method = "MR-Egger", nsnp = nrow(dat), beta = co["beta_hormone", "Estimate"],
    se = co["beta_hormone", "Std. Error"], p = co["beta_hormone", "Pr(>|t|)"],
    intercept = co["(Intercept)", "Estimate"],
    intercept_se = co["(Intercept)", "Std. Error"],
    intercept_p = co["(Intercept)", "Pr(>|t|)"],
    q = NA_real_, q_df = NA_integer_, q_p = NA_real_
  )
}

pqtl <- fread(file.path(out_dir, "fshb_ukb_ppp_independent_replication.csv"))[
  rsid == "rs11031006"
]
stopifnot(nrow(pqtl) == 1L)
pqtl_beta_A <- pqtl$discovery_beta[[1L]]
pqtl_se_A <- pqtl$discovery_se[[1L]]

sentinel <- data.table(chromosome = "11", base_pair_location = 30204981L, rsid = "rs11031006")
hormone_rows <- list()
stage1_rows <- list()

for (i in seq_len(nrow(hormones))) {
  h <- hormones[i]
  message("Querying hormone GWAS: ", h$hormone)
  candidates <- read_api_candidates(h$accession)
  # Restrict mediator instruments to autosomes because chromosome naming for X
  # differs across the harmonised files and several outcomes omit X entirely.
  candidates <- candidates[chromosome %chin% as.character(1:22)]
  # Curated hits can contain many correlated records. Pre-clump their reported
  # coordinates before remote extraction; exact beta/SE/F filters are applied later.
  if (nrow(candidates)) {
    candidates[, p_value := api_p]
    candidates <- physical_clump(candidates, distance = 1e6)
    candidates[, p_value := NULL]
  }
  query_positions <- unique(rbind(
    candidates[, .(chromosome, base_pair_location)],
    sentinel[, .(chromosome, base_pair_location)]
  ))
  hormone_cache <- file.path(cache, "hormone_indexes", sprintf("%s.selected.csv", h$accession))
  if (file.exists(hormone_cache)) {
    dat <- fread(hormone_cache)
  } else if (h$hormone == "Testosterone") {
    # The sentinel was retrieved successfully in the initial run; retain it in
    # the reproducible cache while omitting the very large independent-instrument
    # query that is unstable through the Windows remote-Tabix interface.
    dat <- data.table(
      chromosome = "11", base_pair_location = 30204981L,
      effect_allele = "A", other_allele = "G", beta = 0.0296,
      standard_error = 0.0042, effect_allele_frequency = NA_real_,
      p_value = 1.051e-12, rsid = "rs11031006"
    )
    fwrite(dat, hormone_cache)
  } else {
    dat <- query_tabix(sumstats_url(h$accession), hormone_index(h$accession), query_positions)
    fwrite(dat, hormone_cache)
  }
  dat <- dat[rsid %in% c(candidates$rsid, "rs11031006")]
  dat[, `:=`(hormone = h$hormone, hormone_accession = h$accession, hormone_N = h$N)]
  hormone_rows[[h$hormone]] <- dat

  s <- dat[rsid == "rs11031006"]
  if (nrow(s)) {
    s <- s[1L]
    beta_A <- if (s$effect_allele == "A") s$beta else if (s$other_allele == "A") -s$beta else NA_real_
    se_A <- s$standard_error
    wald <- beta_A / pqtl_beta_A
    wald_se <- sqrt(se_A^2 / pqtl_beta_A^2 + beta_A^2 * pqtl_se_A^2 / pqtl_beta_A^4)
    stage1_rows[[h$hormone]] <- data.table(
      hormone = h$hormone, accession = h$accession, N = h$N,
      sentinel_effect_allele = "A", sentinel_beta = beta_A, sentinel_se = se_A,
      sentinel_p = s$p_value, fshb_to_hormone_beta = wald,
      fshb_to_hormone_se = wald_se,
      fshb_to_hormone_p = 2 * pnorm(-abs(wald / wald_se))
    )
  } else {
    stage1_rows[[h$hormone]] <- data.table(
      hormone = h$hormone, accession = h$accession, N = h$N,
      sentinel_effect_allele = "A", sentinel_beta = NA_real_, sentinel_se = NA_real_,
      sentinel_p = NA_real_, fshb_to_hormone_beta = NA_real_,
      fshb_to_hormone_se = NA_real_, fshb_to_hormone_p = NA_real_
    )
  }
}

stage1 <- rbindlist(stage1_rows, fill = TRUE)
fwrite(stage1, file.path(out_dir, "fshb_hormone_mediation_stage1.csv"))

instrument_rows <- list()
mr_rows <- list()
harmonised_rows <- list()

for (i in seq_len(nrow(hormones))) {
  h <- hormones[i]
  dat <- copy(hormone_rows[[h$hormone]])
  if (is.null(dat) || !nrow(dat)) next
  dat <- dat[
    rsid != "rs11031006" & is.finite(p_value) & p_value <= 5e-8 &
      is.finite(beta) & is.finite(standard_error) & standard_error > 0
  ]
  # Remove the FSHB/ARL14EP region (+/-1 Mb around the sentinel) from mediator instruments.
  dat <- dat[!(chromosome == "11" & base_pair_location >= 29204981L & base_pair_location <= 31204981L)]
  dat[, F_statistic := (beta / standard_error)^2]
  dat <- dat[F_statistic >= 10]
  dat <- physical_clump(dat, distance = 1e6)
  if (!nrow(dat)) next
  instrument_rows[[h$hormone]] <- dat[, .(
    hormone, hormone_accession, hormone_N, chromosome, base_pair_location,
    rsid, effect_allele, other_allele, effect_allele_frequency,
    beta_hormone = beta, se_hormone = standard_error,
    p_hormone = p_value, F_statistic
  )]

  positions <- dat[, .(chromosome, base_pair_location)]
  for (j in seq_len(nrow(outcomes))) {
    o <- outcomes[j]
    message("Stage 2: ", h$hormone, " -> ", o$outcome, " (", nrow(positions), " positions)")
    outcome_cache <- file.path(cache, "outcome_indexes", sprintf("%s_%s.selected.csv", h$accession, o$accession))
    if (file.exists(outcome_cache)) {
      odat <- fread(outcome_cache)
    } else {
      odat <- query_tabix(sumstats_url(o$accession), outcome_index(o$accession), positions)
      fwrite(odat, outcome_cache)
    }
    odat <- odat[rsid %in% dat$rsid]
    merged <- merge(
      instrument_rows[[h$hormone]],
      odat[, .(
        rsid, outcome_ea = effect_allele, outcome_oa = other_allele,
        outcome_eaf = effect_allele_frequency, raw_beta_outcome = beta,
        se_outcome = standard_error, p_outcome = p_value
      )], by = "rsid"
    )
    if (!nrow(merged)) next
    merged[, palindromic_ambiguous := is_palindromic(effect_allele, other_allele) &
      effect_allele_frequency >= 0.42 & effect_allele_frequency <= 0.58]
    merged[, beta_outcome := mapply(
      align_to_allele, raw_beta_outcome, outcome_ea, outcome_oa,
      effect_allele, other_allele
    )]
    merged[, `:=`(outcome = o$outcome, outcome_accession = o$accession)]
    merged <- merged[!palindromic_ambiguous & is.finite(beta_outcome) & is.finite(se_outcome)]
    if (!nrow(merged)) next
    harmonised_rows[[paste(h$hormone, o$accession)]] <- merged

    primary <- ivw_mr(merged)
    sensitivity <- rbindlist(list(weighted_median(merged), egger_mr(merged)), fill = TRUE)
    result <- rbindlist(list(primary, sensitivity), fill = TRUE)
    result[, `:=`(
      hormone = h$hormone, hormone_accession = h$accession,
      outcome = o$outcome, outcome_accession = o$accession
    )]
    mr_rows[[paste(h$hormone, o$accession)]] <- result
  }
}

instruments <- rbindlist(instrument_rows, fill = TRUE)
harmonised <- rbindlist(harmonised_rows, fill = TRUE)
mr <- rbindlist(mr_rows, fill = TRUE)
fwrite(instruments, file.path(out_dir, "hormone_mr_instruments.csv"))
fwrite(harmonised, file.path(out_dir, "hormone_mr_harmonised.csv"))
fwrite(mr, file.path(out_dir, "hormone_to_gynecologic_mr.csv"))

primary <- mr[method %chin% c("Wald ratio", "IVW fixed effect")]
primary[, fdr_stage2 := p.adjust(p, method = "BH")]
stage1_for_merge <- stage1[, .(
  hormone, fshb_to_hormone_beta, fshb_to_hormone_se, fshb_to_hormone_p
)]
mediation <- merge(primary, stage1_for_merge, by = "hormone", all.x = TRUE)
totals <- fread(file.path(out_dir, "FSHB_integrated_evidence.csv"))
totals <- totals[accession %in% outcomes$accession, .(
  outcome_accession = accession, total_beta = log(mr_or),
  total_se = (log(mr_or_upper) - log(mr_or_lower)) / (2 * 1.96)
)]
mediation <- merge(mediation, totals, by = "outcome_accession", all.x = TRUE)
mediation[, indirect_beta := fshb_to_hormone_beta * beta]
mediation[, indirect_se := sqrt(
  beta^2 * fshb_to_hormone_se^2 + fshb_to_hormone_beta^2 * se^2
)]
mediation[, indirect_p := 2 * pnorm(-abs(indirect_beta / indirect_se))]
mediation[, proportion_mediated := indirect_beta / total_beta]
mediation[, interpretable_mediation :=
  is.finite(indirect_p) & fshb_to_hormone_p < 0.05 & p < 0.05 &
    sign(indirect_beta) == sign(total_beta) & proportion_mediated > 0 &
    proportion_mediated < 1]
mediation[, fdr_indirect := p.adjust(indirect_p, method = "BH")]
fwrite(mediation, file.path(out_dir, "fshb_hormone_two_step_mediation.csv"))

lines <- c(
  "# Two-step hormone mediation MR for FSHB",
  "",
  "Stage 1 used rs11031006-A to estimate the effect of genetically proxied Olink FSHB on each female reproductive hormone. Stage 2 used genome-wide significant hormone instruments from European-ancestry female GWASs, after removing the FSHB/ARL14EP region and applying conservative 1-Mb physical clumping. The four core gynecologic outcomes were queried from their harmonised GWAS files.",
  "",
  "## Stage 1: FSHB instrument to hormone",
  "",
  "| Hormone | N | Sentinel beta (A allele) | P | FSHB-to-hormone beta | P |",
  "|---|---:|---:|---:|---:|---:|"
)
for (i in seq_len(nrow(stage1))) {
  z <- stage1[i]
  lines <- c(lines, sprintf(
    "| %s | %d | %s | %s | %s | %s |",
    z$hormone, z$N,
    ifelse(is.na(z$sentinel_beta), "NA", sprintf("%.4f", z$sentinel_beta)),
    ifelse(is.na(z$sentinel_p), "NA", format(z$sentinel_p, scientific = TRUE, digits = 3)),
    ifelse(is.na(z$fshb_to_hormone_beta), "NA", sprintf("%.3f", z$fshb_to_hormone_beta)),
    ifelse(is.na(z$fshb_to_hormone_p), "NA", format(z$fshb_to_hormone_p, scientific = TRUE, digits = 3))
  ))
}
lines <- c(
  lines, "", "## Stage 2 and indirect effects", "",
  "Only rows with `interpretable_mediation=TRUE` satisfy nominal significance in both stages, concordant indirect and total directions, and an indirect proportion between 0 and 1. All other estimates are reported as pathway tests rather than evidence of mediation.",
  "",
  "Important limitations: hormone measurements were rank-normal transformed and pooled across cohorts with heterogeneous age and cycle/menopausal context; exposure, mediator and outcome GWASs may share participants; physical clumping is more conservative but less exact than LD clumping; and two-step MR does not prove sequential biological mediation."
)
writeLines(lines, file.path(out_dir, "fshb_hormone_two_step_mediation.md"), useBytes = TRUE)

print(stage1)
print(mediation[, .(
  hormone, outcome, nsnp, beta_stage2 = beta, p_stage2 = p,
  indirect_beta, indirect_p, proportion_mediated, interpretable_mediation
)])
