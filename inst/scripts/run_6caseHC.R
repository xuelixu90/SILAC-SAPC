#!/usr/bin/env Rscript
# ============================================================================
# 6-case classification + H-constraint on Acquired-only (rule cases 1 & 2)
#   case 1, control 000        : target H must be 0 in ALL replicates
#   case 1, control 00H/00L/00B: target H > 0 in at most one replicate
#   case 2 (0HH/HHH/HHB)       : target H > 0 in at most one replicate
# Usage: Rscript run_6caseHC.R 5284|5298
# Output: results_6caseHC_<n>/  (previous result folders untouched)
# ============================================================================
args <- commandArgs(trailingOnly = TRUE)
n_proteins <- if (length(args) >= 1 && args[1] == "5298") "5298" else "5284"

suppressPackageStartupMessages({
  library(dplyr)
  library(readxl)
  library(tibble)
})

pkg_dir <- "F:/WYF/NP_1/提交/SerumSourceAnalyzer"
for (f in c("helpers.R", "params.R", "prepare.R", "sample_mapping.R",
            "analysis.R", "run_core_analysis.R")) {
  source(file.path(pkg_dir, "R", f), encoding = "UTF-8")
}

input_full <- "F:/WYF/NP_1/提交/Proteomic data-20261105_final.xlsx"
out_dir    <- sprintf("F:/WYF/NP_1/提交/results_6caseHC_%s", n_proteins)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

raw <- read_input_data(input_full, sheet_name = 1)
message("Full workbook rows: ", nrow(raw))

typo_col <- "Intensity H EV\u2013PC_3"
if (typo_col %in% names(raw)) {
  names(raw)[names(raw) == typo_col] <- "Intensity H UCEV\u2013PC_3"
}

if (n_proteins == "5284") {
  input_list <- "F:/WYF/NP_1/MaxQuant_5284.xlsx"
  ref <- read_excel(input_list, sheet = 1)
  keep_ids <- unique(trimws(ref[["Protein IDs"]]))
  raw_f <- raw %>% dplyr::filter(trimws(.data[["Protein IDs"]]) %in% keep_ids)
  if (nrow(raw_f) < length(keep_ids)) {
    keep_rep <- unique(trimws(ref[["Representative ID"]]))
    raw_f <- raw %>% dplyr::filter(trimws(.data[["Representative ID"]]) %in% keep_rep)
  }
} else {
  raw_f <- raw
}
message("Proteins used for analysis: ", nrow(raw_f))

params      <- serum_source_params()
sample_info <- build_sample_info()

prepared <- prepare_long_data(
  raw_f, sample_info,
  min_light_dominance_ratio = params$min_light_dominance_ratio
)
ucev <- compute_ucev_background(
  prepared$lh_long, "UCEV",
  params$min_valid_reps, params$minimum_fraction_sd_floor
)
target_groups <- setdiff(unique(sample_info$group), "UCEV")

all_cmp  <- list()
all_full <- list()
for (tgt in target_groups) {
  message("--> Processing: ", tgt, "_vs_UCEV")
  cmp <- analyze_one_group(
    lh_long           = prepared$lh_long,
    annotation_data   = prepared$annotation,
    reference_group   = "UCEV",
    target_group      = tgt,
    params            = params,
    global_fraction_sd_floor = ucev$global_fraction_sd_floor
  )
  full <- calibrate_serum_light(
    cmp_results     = cmp,
    data_converted  = prepared$data_converted,
    sample_info     = sample_info,
    target_group    = tgt,
    reference_group = "UCEV"
  )
  all_cmp[[tgt]]  <- cmp
  all_full[[tgt]] <- full
  write.csv(full,
            file.path(out_dir, paste0(tgt, "_vs_UCEV_all_", n_proteins, ".csv")),
            row.names = FALSE, fileEncoding = "UTF-8")
}

cmp_all  <- dplyr::bind_rows(all_cmp)
full_all <- dplyr::bind_rows(all_full)

rule_summary <- cmp_all %>%
  dplyr::count(comparison, assigned_case, Control_Rule_Case, classification,
               name = "protein_count") %>%
  dplyr::arrange(comparison, Control_Rule_Case, classification)

sheets <- list(classification_summary = rule_summary)
for (tgt in target_groups) sheets[[tgt]] <- all_full[[tgt]]
writexl::write_xlsx(sheets,
  file.path(out_dir, sprintf("serum_source_6caseHC_%s_results.xlsx", n_proteins)))

primary <- primary_serum_categories()
for (tgt in target_groups) {
  sub <- all_full[[tgt]] %>% dplyr::filter(classification %in% primary)
  write.csv(sub,
            file.path(out_dir, paste0(tgt, "_vs_UCEV_primary_serum_", n_proteins, ".csv")),
            row.names = FALSE, fileEncoding = "UTF-8")
}

message("Done. Results written to: ", out_dir)
print(rule_summary, n = 200)
