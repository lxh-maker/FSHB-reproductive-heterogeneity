suppressPackageStartupMessages({
  library(data.table)
  library(yaml)
})

cfg <- yaml::read_yaml("scripts/config.yaml")
manifest <- data.table::fread(cfg$project$primary_manifest)

score_candidates <- function(coloc_results) {
  stopifnot(all(c("protein", "accession", "window", "pp_h4", "replicated_pqtl", "cross_ancestry", "direction") %in% names(coloc_results)))

  x <- merge(
    coloc_results,
    manifest[, .(accession, disease_module = group, trait)],
    by = "accession",
    all.x = TRUE
  )

  pass <- x[pp_h4 >= cfg$discovery$coloc_pp_h4_threshold]
  window_pass <- pass[, .(n_windows = uniqueN(window)), by = .(protein, accession)]
  stable_pairs <- window_pass[n_windows >= length(cfg$discovery$coloc_windows)]
  pass <- merge(pass, stable_pairs[, .(protein, accession)], by = c("protein", "accession"))

  candidate <- pass[, .(
    disease_count = uniqueN(accession),
    module_count = uniqueN(disease_module),
    replicated_pqtl = any(replicated_pqtl),
    cross_ancestry = any(cross_ancestry),
    antagonistic = uniqueN(direction[direction %in% c("risk", "protective")]) > 1
  ), by = protein]

  w <- cfg$prioritization$score_weights
  candidate[, priority_score :=
    disease_count * w$disease_count +
    module_count * w$module_count +
    as.integer(replicated_pqtl) * w$pqtl_replication +
    as.integer(cross_ancestry) * w$cross_ancestry_replication +
    as.integer(antagonistic) * w$antagonistic_direction
  ]

  candidate[
    disease_count >= cfg$prioritization$min_distinct_diagnoses &
      module_count >= cfg$prioritization$min_distinct_modules
  ][order(-priority_score, -module_count, -disease_count)]
}

message("Prioritization functions loaded. No candidates are scored until real coloc results exist.")

