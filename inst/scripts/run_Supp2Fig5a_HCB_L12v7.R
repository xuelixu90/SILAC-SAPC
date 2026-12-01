#!/usr/bin/env Rscript
# ============================================================================
# Run 6-case classification + H-constraint using Shi_Supplementary_Data_2
# ("Fig. 5a and S10" sheet, 5284 proteins) as the base data table.
# NOTE: Fig. 5a lacks all 18 "Unique peptides" columns (peptide-evidence
# rules for Level 1/2 require them); these are joined from the
# Proteomic data-20261105_final.xlsx workbook (values verified identical).
# Output: results_Supp2Fig5a_HCB_L12v7/  (all previous folders untouched)
# ============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readxl); library(tibble)
})

pkg_dir <- "F:/WYF/NP_1/提交/SerumSourceAnalyzer"
for (f in c("helpers.R", "params.R", "prepare.R", "sample_mapping.R",
            "analysis.R", "run_core_analysis.R")) {
  source(file.path(pkg_dir, "R", f), encoding = "UTF-8")
}

supp2     <- "F:/WYF/NP_1/Shi_Supplementary_Data_2（即Proteomic_data-20261116-final）.xlsx"
old_full  <- "F:/WYF/NP_1/提交/Proteomic data-20261105_final.xlsx"
out_dir   <- "F:/WYF/NP_1/提交/results_Supp2Fig5a_HCB_L12v7"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

base <- read_excel(supp2, sheet = "Fig. 5a and S10")
message("Fig.5a rows: ", nrow(base))

# join the 18 Unique peptides columns from the old workbook
pep_cols <- grep("^Unique peptides", names(read_excel(old_full, sheet = 1, n_max = 1)),
                 value = TRUE)
old <- read_excel(old_full, sheet = 1)[, c("Protein IDs", pep_cols)]
base <- base %>% dplyr::select(-dplyr::any_of(pep_cols)) %>%
  dplyr::left_join(old, by = "Protein IDs")
message("Merged columns: ", ncol(base), " | missing peptides cols: ",
        sum(!pep_cols %in% names(base)))

params      <- serum_source_params()
sample_info <- build_sample_info()
prepared <- prepare_long_data(base, sample_info,
                              min_light_dominance_ratio = params$min_light_dominance_ratio)
ucev <- compute_ucev_background(prepared$lh_long, "UCEV",
                                params$min_valid_reps,
                                params$minimum_fraction_sd_floor)
target_groups <- setdiff(unique(sample_info$group), "UCEV")

all_full <- list()
for (tgt in target_groups) {
  message("--> Processing: ", tgt, "_vs_UCEV")
  cmp <- analyze_one_group(
    lh_long = prepared$lh_long, annotation_data = prepared$annotation,
    reference_group = "UCEV", target_group = tgt, params = params,
    global_fraction_sd_floor = ucev$global_fraction_sd_floor)
  full <- calibrate_serum_light(
    cmp_results = cmp, data_converted = prepared$data_converted,
    sample_info = sample_info, target_group = tgt, reference_group = "UCEV")
  all_full[[tgt]] <- full
  write.csv(full, file.path(out_dir, paste0(tgt, "_vs_UCEV_all_Supp2Fig5a_HCB_L12v7.csv")),
            row.names = FALSE, fileEncoding = "UTF-8")
}

cmp_all <- dplyr::bind_rows(all_full)
rule_summary <- all_full %>% dplyr::bind_rows(.id = "grp") %>%
  dplyr::count(grp, Control_Rule_Case, classification, name = "n") %>%
  dplyr::arrange(grp, Control_Rule_Case, classification)

primary <- primary_serum_categories()
for (tgt in target_groups) {
  all_full[[tgt]] %>% dplyr::filter(classification %in% primary) %>%
    write.csv(file.path(out_dir, paste0(tgt, "_vs_UCEV_primary_serum_Supp2Fig5a_HCB_L12v7.csv")),
              row.names = FALSE, fileEncoding = "UTF-8")
}
writexl::write_xlsx(c(list(classification_summary = rule_summary), all_full),
                    file.path(out_dir, "serum_source_Supp2Fig5a_HCB_L12v7_results.xlsx"))
message("Done: ", out_dir)
print(as.data.frame(rule_summary), right = FALSE)
