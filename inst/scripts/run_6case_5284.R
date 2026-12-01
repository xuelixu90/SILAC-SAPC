#!/usr/bin/env Rscript
# ============================================================================
# Run the 6-case control-pattern classification on the 5284-protein dataset
# ----------------------------------------------------------------------------
# Input : Proteomic data-20261105_final.xlsx (sheet 1, full annotation columns)
#         filtered to the 5284 proteins listed in MaxQuant_5284.xlsx
# Output: results_6case_5284/  (new folder, original results untouched)
# ============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readxl)
  library(tibble)
})

# --- 1. Source the (modified) serumsource package R files -------------------
pkg_dir <- "F:/WYF/NP_1/提交/SerumSourceAnalyzer"
for (f in c("helpers.R", "params.R", "prepare.R", "sample_mapping.R",
            "analysis.R", "run_core_analysis.R")) {
  source(file.path(pkg_dir, "R", f), encoding = "UTF-8")
}

# --- 2. Load and filter input to the 5284-protein list ----------------------
input_full <- "F:/WYF/NP_1/提交/Proteomic data-20261105_final.xlsx"
input_list <- "F:/WYF/NP_1/MaxQuant_5284.xlsx"
out_dir    <- "F:/WYF/NP_1/提交/results_6case_5284"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

raw <- read_input_data(input_full, sheet_name = 1)
message("Full workbook rows: ", nrow(raw))

# Fix known header typo in the workbook: "Intensity H EV–PC_3" should be
# "Intensity H UCEV–PC_3" (missing "UC"). Renamed in-memory only.
typo_col <- "Intensity H EV\u2013PC_3"
if (typo_col %in% names(raw)) {
  names(raw)[names(raw) == typo_col] <- "Intensity H UCEV\u2013PC_3"
  message("Renamed header typo: ", typo_col, " -> Intensity H UCEV\u2013PC_3")
}

ref5284 <- read_excel(input_list, sheet = 1)
keep_ids <- unique(trimws(ref5284[["Protein IDs"]]))
raw5284 <- raw %>% dplyr::filter(trimws(.data[["Protein IDs"]]) %in% keep_ids)

if (nrow(raw5284) < length(keep_ids)) {
  message("Protein IDs match incomplete (", nrow(raw5284),
          "/", length(keep_ids), "), falling back to Representative ID ...")
  keep_rep <- unique(trimws(ref5284[["Representative ID"]]))
  raw5284 <- raw %>% dplyr::filter(trimws(.data[["Representative ID"]]) %in% keep_rep)
}
message("Proteins used for analysis: ", nrow(raw5284))

# --- 3. Core computation -----------------------------------------------------
params      <- serum_source_params()
sample_info <- build_sample_info()

prepared <- prepare_long_data(
  raw5284,
  sample_info,
  min_light_dominance_ratio = params$min_light_dominance_ratio
)
ucev <- compute_ucev_background(
  prepared$lh_long, "UCEV",
  params$min_valid_reps, params$minimum_fraction_sd_floor
)
target_groups <- setdiff(unique(sample_info$group), "UCEV")
message("Target groups: ", paste(target_groups, collapse = ", "))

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
            file.path(out_dir, paste0(tgt, "_vs_UCEV_all_5284.csv")),
            row.names = FALSE, fileEncoding = "UTF-8")
}

# --- 4. Summaries and workbook output ---------------------------------------
cmp_all   <- dplyr::bind_rows(all_cmp)
full_all  <- dplyr::bind_rows(all_full)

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
writexl::write_xlsx(sheets, file.path(out_dir, "serum_source_6case_5284_results.xlsx"))

# primary serum-derived proteins (one csv per comparison)
for (tgt in target_groups) {
  sub <- all_full[[tgt]] %>% dplyr::filter(classification %in% primary)
  write.csv(sub,
            file.path(out_dir, paste0(tgt, "_vs_UCEV_primary_serum_5284.csv")),
            row.names = FALSE, fileEncoding = "UTF-8")
}

message("Done. Results written to: ", out_dir)
print(rule_summary, n = 200)
