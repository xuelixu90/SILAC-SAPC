#!/usr/bin/env Rscript
# ============================================================================
# v10 FINAL DEFAULT run on the MRB dataset (MaxQuant_SILAC_MRB_harmonized.xlsx,
# match-between-runs enabled), restricted to the Fig. 5a 5,284-protein set.
# Default parameters (serum_source_params()): HHB gate disabled; case6
# statistics on the qualifying set (H = 0 allowed); case2 = 0.10; case1
# H>0 reps <= 1; 4-case scheme.
# Output: results_v10hhb-无_case2-0.1_case1约束H_统计含H0_MRB/
#         (existing folders untouched)
# ============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readxl); library(tibble)
})

pkg_dir <- "F:/WYF/NP_1/提交/SerumSourceAnalyzer"
for (f in c("helpers.R", "params.R", "prepare.R", "sample_mapping.R",
            "analysis.R", "run_core_analysis.R")) {
  source(file.path(pkg_dir, "R", f), encoding = "UTF-8")
}
# LOCAL ONLY: our 3-replicate control rule, injecting the `Rule_case`
# input column (gitignored; public users supply the column themselves).
source(file.path(pkg_dir, "case_column_3rep_local.R"), encoding = "UTF-8")

supp2   <- "F:/WYF/NP_1/Shi_Supplementary_Data_2（即Proteomic_data-20261116-final）.xlsx"
mrb_xl  <- "F:/WYF/NP_1/MaxQuant_SILAC_MRB_harmonized.xlsx"
out_dir <- "F:/WYF/NP_1/提交/results_v10hhb-无_case2-0.1_case1约束H_统计含H0_MRB"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

rep_of <- function(x) vapply(strsplit(as.character(x), ";", fixed = TRUE),
                             function(p) trimws(p[1]), character(1))

fig <- read_excel(supp2, sheet = "Fig. 5a and S10")
fig$rep <- rep_of(fig$`Protein IDs`)
ids_5284 <- unique(fig$rep)
ann_cols <- grep("nnotation|PeptideAtlas|In.house|in_house", names(fig),
                 value = TRUE)
ann_map <- fig[, c("rep", ann_cols)]

mrb <- read_excel(mrb_xl, sheet = 1)
mrb$rep <- rep_of(mrb$`Protein IDs`)
mrb_f <- mrb %>% filter(rep %in% ids_5284)
message("MRB rows: ", nrow(mrb), " | after 5284-set filter: ", nrow(mrb_f),
        " | unique reps: ", nrow(distinct(mrb_f, rep)))
stopifnot(!anyDuplicated(mrb_f$rep))

name_map <- c()
for (cl in ann_cols) {
  new <- cl
  if (grepl("In.house|in_house", cl)) new <- "In_house_db"
  if (grepl("PeptideAtlas|Plasma", cl)) new <- "Plasma_Altas_db"
  name_map[cl] <- new
}
ann_map <- ann_map %>% dplyr::rename(dplyr::all_of(name_map))
mrb_f <- mrb_f %>% select(-any_of(unname(name_map))) %>%
  left_join(ann_map, by = "rep")
mrb_f$`Representative ID` <- mrb_f$rep
mrb_f$rep <- NULL
mrb_f$Rule_case <- add_case_column_3rep(mrb_f)

params      <- serum_source_params()   # v10 defaults, no overrides
sample_info <- build_sample_info()
prepared <- prepare_long_data(mrb_f, sample_info,
  min_light_dominance_ratio = params$min_light_dominance_ratio,
  case2_min_light_ratio = params$case2_min_light_ratio)
ucev <- compute_ucev_background(prepared$lh_long, "UCEV",
  params$min_valid_reps, params$minimum_fraction_sd_floor)

targets <- setdiff(unique(sample_info$group), "UCEV")
primary <- primary_serum_categories()
for (tgt in targets) {
  message("--> v10default [MRB] ", tgt)
  cmp <- analyze_one_group(prepared$lh_long, prepared$annotation,
    "UCEV", tgt, params, ucev$global_fraction_sd_floor)
  full <- calibrate_serum_light(cmp, prepared$data_converted,
    sample_info, tgt, "UCEV")
  write.csv(full, file.path(out_dir, paste0(tgt, "_vs_UCEV_all_MRB.csv")),
    row.names = FALSE, fileEncoding = "UTF-8")
  full %>% filter(classification %in% primary) %>%
    write.csv(file.path(out_dir, paste0(tgt, "_vs_UCEV_primary_MRB.csv")),
      row.names = FALSE, fileEncoding = "UTF-8")
}
message("done: ", out_dir)
