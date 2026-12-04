#!/usr/bin/env Rscript
# Re-run v10 defaults into VERIFY folders (comparison only, deleted afterwards)
args <- commandArgs(trailingOnly = TRUE)
which_run <- args[1]  # "5284" or "MRB"

suppressPackageStartupMessages({
  library(dplyr); library(readxl); library(tibble)
})
pkg_dir <- "F:/WYF/NP_1/提交/SerumSourceAnalyzer"
for (f in c("helpers.R", "params.R", "prepare.R", "sample_mapping.R",
            "analysis.R", "run_core_analysis.R")) {
  source(file.path(pkg_dir, "R", f), encoding = "UTF-8")
}
source(file.path(pkg_dir, "case_column_3rep_local.R"), encoding = "UTF-8")

params      <- serum_source_params()
sample_info <- build_sample_info()
primary     <- primary_serum_categories()

if (which_run == "5284") {
  dat <- file.path(Sys.getenv("TEMP"), "fig5a_report",
                   "EV_PC_corona_dataset.xlsx")
  out_dir <- "F:/WYF/NP_1/提交/results_v10VERIFY_5284"
  d5284 <- read_excel(dat, sheet = 1)
  d5284$Rule_case <- add_case_column_3rep(d5284)
  prepared <- prepare_long_data(d5284, sample_info,
    min_light_dominance_ratio = params$min_light_dominance_ratio,
    case2_min_light_ratio = params$case2_min_light_ratio)
  suffix <- ""
} else {
  supp2 <- "F:/WYF/NP_1/Shi_Supplementary_Data_2（即Proteomic_data-20261116-final）.xlsx"
  mrb_xl <- "F:/WYF/NP_1/MaxQuant_SILAC_MRB_harmonized.xlsx"
  out_dir <- "F:/WYF/NP_1/提交/results_v10VERIFY_MRB"
  rep_of <- function(x) vapply(strsplit(as.character(x), ";", fixed = TRUE),
                               function(p) trimws(p[1]), character(1))
  fig <- read_excel(supp2, sheet = "Fig. 5a and S10")
  fig$rep <- rep_of(fig$`Protein IDs`)
  ann_cols <- grep("nnotation|PeptideAtlas|In.house|in_house", names(fig),
                   value = TRUE)
  ann_map <- fig[, c("rep", ann_cols)]
  name_map <- c()
  for (cl in ann_cols) {
    new <- cl
    if (grepl("In.house|in_house", cl)) new <- "In_house_db"
    if (grepl("PeptideAtlas|Plasma", cl)) new <- "Plasma_Altas_db"
    name_map[cl] <- new
  }
  ann_map <- ann_map %>% dplyr::rename(dplyr::all_of(name_map))
  mrb <- read_excel(mrb_xl, sheet = 1)
  mrb$rep <- rep_of(mrb$`Protein IDs`)
  mrb_f <- mrb %>% dplyr::filter(rep %in% unique(fig$rep))
  mrb_f <- mrb_f %>% dplyr::select(-dplyr::any_of(unname(name_map))) %>%
    dplyr::left_join(ann_map, by = "rep")
  mrb_f$`Representative ID` <- mrb_f$rep
  mrb_f$rep <- NULL
  mrb_f$Rule_case <- add_case_column_3rep(mrb_f)
  prepared <- prepare_long_data(mrb_f, sample_info,
    min_light_dominance_ratio = params$min_light_dominance_ratio,
    case2_min_light_ratio = params$case2_min_light_ratio)
  suffix <- "_MRB"
}
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
ucev <- compute_ucev_background(prepared$lh_long, "UCEV",
  params$min_valid_reps, params$minimum_fraction_sd_floor)
for (tgt in setdiff(unique(sample_info$group), "UCEV")) {
  message("--> VERIFY [", which_run, "] ", tgt)
  cmp <- analyze_one_group(prepared$lh_long, prepared$annotation,
    "UCEV", tgt, params, ucev$global_fraction_sd_floor)
  full <- calibrate_serum_light(cmp, prepared$data_converted,
    sample_info, tgt, "UCEV")
  write.csv(full, file.path(out_dir, paste0(tgt, "_vs_UCEV_all", suffix, ".csv")),
    row.names = FALSE, fileEncoding = "UTF-8")
  full %>% dplyr::filter(classification %in% primary) %>%
    write.csv(file.path(out_dir, paste0(tgt, "_vs_UCEV_primary", suffix, ".csv")),
      row.names = FALSE, fileEncoding = "UTF-8")
}
message("done: ", out_dir)
