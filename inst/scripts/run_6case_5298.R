#!/usr/bin/env Rscript
# ============================================================================
# Run the 6-case control-pattern classification on ALL 5298 proteins
# (full "Fig. 5a and S10" sheet, no protein-list filtering)
# Output: results_6case_5298/  (new folder, existing results untouched)
# ============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
})

pkg_dir <- "F:/WYF/NP_1/提交/SerumSourceAnalyzer"
for (f in c("helpers.R", "params.R", "prepare.R", "sample_mapping.R",
            "analysis.R", "run_core_analysis.R")) {
  source(file.path(pkg_dir, "R", f), encoding = "UTF-8")
}

input_full <- "F:/WYF/NP_1/提交/Proteomic data-20261105_final.xlsx"
out_dir    <- "F:/WYF/NP_1/提交/results_6case_5298"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

raw <- read_input_data(input_full, sheet_name = 1)
message("Full workbook rows: ", nrow(raw))

# Fix known header typo in-memory only
typo_col <- "Intensity H EV\u2013PC_3"
if (typo_col %in% names(raw)) {
  names(raw)[names(raw) == typo_col] <- "Intensity H UCEV\u2013PC_3"
}

params      <- serum_source_params()
sample_info <- build_sample_info()

prepared <- prepare_long_data(
  raw,
  sample_info,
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
            file.path(out_dir, paste0(tgt, "_vs_UCEV_all_5298.csv")),
            row.names = FALSE, fileEncoding = "UTF-8")
}

cmp_all  <- dplyr::bind_rows(all_cmp)
full_all <- dplyr::bind_rows(all_full)

rule_summary <- cmp_all %>%
  dplyr::count(comparison, assigned_case, Control_Rule_Case, classification,
               name = "protein_count") %>%
  dplyr::arrange(comparison, Control_Rule_Case, classification)

pattern_summary <- cmp_all %>%
  dplyr::count(comparison,
               Control_n_H_only_reps, Control_n_L_only_reps,
               Control_n_Both_reps, assigned_case,
               name = "protein_count") %>%
  dplyr::arrange(comparison, assigned_case)

primary <- primary_serum_categories()
primary_tbl <- full_all %>% dplyr::filter(classification %in% primary)

sheets <- list(
  classification_summary = rule_summary,
  control_pattern_summary = pattern_summary
)
for (tgt in target_groups) sheets[[tgt]] <- all_full[[tgt]]
writexl::write_xlsx(sheets, file.path(out_dir, "serum_source_6case_5298_results.xlsx"))

for (tgt in target_groups) {
  sub <- all_full[[tgt]] %>% dplyr::filter(classification %in% primary)
  write.csv(sub,
            file.path(out_dir, paste0(tgt, "_vs_UCEV_primary_serum_5298.csv")),
            row.names = FALSE, fileEncoding = "UTF-8")
}

message("Done. Results written to: ", out_dir)
print(rule_summary, n = 200)
