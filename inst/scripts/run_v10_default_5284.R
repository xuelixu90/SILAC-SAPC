#!/usr/bin/env Rscript
# ============================================================================
# v10 FINAL DEFAULT run on the Fig. 5a 5,284-protein set.
# Default parameters (serum_source_params()):
#   * HHB gate disabled (case2_hhb_min_heavy_fraction = 0, no limit)
#   * case6 statistics on the qualifying set (L>0, H>=0; H = 0 allowed)
#   * case2 loose dominance 0.10; case1 H>0 reps <= 1
#   * case 1/2 -> Acquired-only; case 3 (>=2 B) -> Source-corrected;
#     case 4 -> Unclassified
# Output: results_v10hhb-无_case2-0.1_case1约束H_统计含H0_5284/
#         (all existing folders untouched)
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

dat_5284 <- file.path(Sys.getenv("TEMP"), "fig5a_report",
                      "EV_PC_corona_dataset.xlsx")
fig5a <- read_excel(dat_5284, sheet = 1)
fig5a$Rule_case <- add_case_column_3rep(fig5a)

out_root <- "F:/WYF/NP_1/提交"
tag      <- "5284"

params      <- serum_source_params()   # v10 defaults, no overrides
sample_info <- build_sample_info()
prepared <- prepare_long_data(fig5a, sample_info,
  min_light_dominance_ratio = params$min_light_dominance_ratio,
  case2_min_light_ratio = params$case2_min_light_ratio)
ucev <- compute_ucev_background(prepared$lh_long, "UCEV",
  params$min_valid_reps, params$minimum_fraction_sd_floor)

targets <- setdiff(unique(sample_info$group), "UCEV")
out_dir <- file.path(out_root,
  paste0("results_v10hhb-无_case2-0.1_case1约束H_统计含H0_", tag))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
primary <- primary_serum_categories()
for (tgt in targets) {
  message("--> v10default [", tag, "] ", tgt)
  cmp <- analyze_one_group(prepared$lh_long, prepared$annotation,
    "UCEV", tgt, params, ucev$global_fraction_sd_floor)
  full <- calibrate_serum_light(cmp, prepared$data_converted,
    sample_info, tgt, "UCEV")
  write.csv(full, file.path(out_dir, paste0(tgt, "_vs_UCEV_all.csv")),
    row.names = FALSE, fileEncoding = "UTF-8")
  full %>% filter(classification %in% primary) %>%
    write.csv(file.path(out_dir, paste0(tgt, "_vs_UCEV_primary.csv")),
      row.names = FALSE, fileEncoding = "UTF-8")
}
message("done: ", out_dir)
