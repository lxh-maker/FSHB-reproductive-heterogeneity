suppressPackageStartupMessages({
  library(data.table)
})

project_path <- normalizePath(".", winslash = "/", mustWork = TRUE)
project_drive <- substr(project_path, 1L, 2L)
fread_tmpdir <- paste0(project_drive, "/ChatGPT/rtmp")
dir.create(fread_tmpdir, recursive = TRUE, showWarnings = FALSE)

args <- commandArgs(trailingOnly = TRUE)
input_file <- if (length(args) >= 1L) {
  args[[1L]]
} else {
  "data/results/sentinel_mr_screen_refined_all_primary.tsv.gz"
}
output_prefix <- if (length(args) >= 2L) {
  args[[2L]]
} else {
  "data/results/sentinel"
}

if (!file.exists(input_file)) {
  stop(sprintf("Input screen does not exist: %s", input_file))
}

x <- fread(input_file, tmpdir = fread_tmpdir)
required <- c(
  "outcome_accession", "outcome_trait", "target_symbol", "rsid",
  "mr_beta", "mr_or", "mr_p", "mr_fdr_global", "direction"
)
missing <- setdiff(required, names(x))
if (length(missing) > 0L) {
  stop(sprintf("Screen is missing columns: %s", paste(missing, collapse = ", ")))
}

manifest <- fread("data/disease_manifest.csv")
x <- merge(
  x,
  manifest[, .(accession, disease_module = group, analysis_tier)],
  by.x = "outcome_accession",
  by.y = "accession",
  all.x = TRUE
)

significant <- x[is.finite(mr_fdr_global) & mr_fdr_global < 0.05]
setorder(significant, mr_fdr_global, mr_p)

priority <- significant[, .(
  disease_count = uniqueN(outcome_accession),
  module_count = uniqueN(disease_module),
  risk_count = uniqueN(outcome_accession[direction == "risk"]),
  protective_count = uniqueN(outcome_accession[direction == "protective"]),
  antagonistic = all(c("risk", "protective") %chin% unique(direction)),
  best_global_fdr = min(mr_fdr_global),
  accessions = paste(sort(unique(outcome_accession)), collapse = ";"),
  diseases = paste(sort(unique(outcome_trait)), collapse = ";"),
  modules = paste(sort(unique(disease_module)), collapse = ";"),
  directions = paste(sort(unique(direction)), collapse = ";")
), by = .(target_symbol, rsid)]

setorder(
  priority,
  -antagonistic,
  -module_count,
  -disease_count,
  best_global_fdr
)

dir.create(dirname(output_prefix), recursive = TRUE, showWarnings = FALSE)
fwrite(significant, paste0(output_prefix, "_significant_pairs.csv"))
fwrite(priority, paste0(output_prefix, "_protein_priority.csv"))

report_file <- paste0(output_prefix, "_summary.md")
report_lines <- c(
  "# 女性生殖疾病多病种蛋白因果筛查结果",
  "",
  sprintf("生成时间：%s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "## 全局概况",
  "",
  sprintf("- 完成单 SNP Wald ratio 检验：%s 项。", format(nrow(x), big.mark = ",")),
  sprintf("- 全局 BH-FDR < 0.05：%s 个蛋白–疾病组合。", nrow(significant)),
  sprintf("- 涉及蛋白：%s 个。", nrow(priority)),
  sprintf("- 同时具有风险与保护方向的蛋白：%s 个。", sum(priority$antagonistic)),
  "",
  "## 蛋白优先级",
  "",
  "| 蛋白 | 显著疾病数 | 疾病模块数 | 风险 | 保护 | 双向 | 最佳全局FDR |",
  "|---|---:|---:|---:|---:|---|---:|"
)

if (nrow(priority) > 0L) {
  priority_rows <- priority[, sprintf(
    "| %s | %d | %d | %d | %d | %s | %.3g |",
    gsub("\\|", "\\\\|", target_symbol),
    disease_count,
    module_count,
    risk_count,
    protective_count,
    ifelse(antagonistic, "是", "否"),
    best_global_fdr
  )]
  report_lines <- c(report_lines, priority_rows)
} else {
  report_lines <- c(report_lines, "| 无 | 0 | 0 | 0 | 0 | 否 | NA |")
}

report_lines <- c(
  report_lines,
  "",
  "## 双向作用候选",
  ""
)

antagonistic_targets <- priority[antagonistic == TRUE, target_symbol]
if (length(antagonistic_targets) == 0L) {
  report_lines <- c(report_lines, "未发现同时跨越风险与保护方向的全局 FDR 显著蛋白。")
} else {
  for (protein in antagonistic_targets) {
    report_lines <- c(report_lines, sprintf("### %s", protein), "")
    protein_rows <- significant[target_symbol == protein]
    setorder(protein_rows, mr_fdr_global, mr_p)
    report_lines <- c(
      report_lines,
      "| 疾病 | 模块 | OR | 95% CI | P | 全局FDR | 方向 |",
      "|---|---|---:|---:|---:|---:|---|",
      protein_rows[, sprintf(
        "| %s | %s | %.3f | %.3f–%.3f | %.3g | %.3g | %s |",
        gsub("\\|", "\\\\|", outcome_trait),
        disease_module,
        mr_or,
        mr_or_lower,
        mr_or_upper,
        mr_p,
        mr_fdr_global,
        ifelse(direction == "risk", "风险", "保护")
      )],
      ""
    )
  }
}

report_lines <- c(
  report_lines,
  "## 解释边界",
  "",
  "- 这是单 SNP、单工具变量的发现性筛查，不等同于已经证实的因果关系。",
  "- 全局 FDR 控制的是当前纳入的全部蛋白–疾病检验；疾病间可能存在样本与表型重叠。",
  "- 正式论文结论仍需区域共定位、独立 pQTL 复现、反向分析和组织层面的机制证据。",
  "- 风险与保护方向并存是优先研究线索，不应直接解释为药物干预方向。",
  ""
)

writeLines(report_lines, report_file, useBytes = TRUE)

per_outcome_script <- "scripts/03_per_outcome_rank.py"
if (file.exists(per_outcome_script)) {
  per_outcome_dir <- paste0(output_prefix, "_per_outcome")
  per_outcome_summary_csv <- paste0(output_prefix, "_per_outcome_summary.csv")
  per_outcome_summary_md <- paste0(output_prefix, "_per_outcome_summary.md")
  rank_status <- system2(
    "python",
    c(
      per_outcome_script,
      "--screen", input_file,
      "--output-dir", per_outcome_dir,
      "--summary-csv", per_outcome_summary_csv,
      "--summary-md", per_outcome_summary_md,
      "--top-n", "30"
    )
  )
  if (!identical(rank_status, 0L)) {
    stop(sprintf("Per-outcome ranking failed with exit code %s", rank_status))
  }
}

message(sprintf(
  paste0(
    "tests=%s; significant_pairs=%s; proteins=%s; ",
    "antagonistic_proteins=%s; report=%s"
  ),
  nrow(x),
  nrow(significant),
  nrow(priority),
  sum(priority$antagonistic),
  report_file
))
