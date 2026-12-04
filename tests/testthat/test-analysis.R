# ============================================================================
# Tests for the serum-source classification rules (see helper-case-fn.R).
# Authoritative implementation: R/analysis.R + R/prepare.R (do not regress).
#
# Rule summary under test (the rule case is an input column, pre-assigned
# per protein by the analyst):
#   * Acquired-only (rule cases 1/2):
#     - case 1: target Heavy > 0 in at most one replicate
#     - case 2: no Heavy constrainttraint (N/A in the rule table)
#   * Acquired-only levels: >=2 Light-dominant target replicates;
#     Level 1 needs enough L-dominant reps with >=2 unique peptides,
#     Level 2 needs enough with >=1 unique peptide (>=1, not ==1)
#   * case 1 uses the strict 0.70 dominance set; case 2 the loose set
#     (L/(L+H) >= 0.10); the optional HHB gate (Heavy fraction of the
#     control B replicate) is a case-assignment detail, default off
#   * case 4 (labeling failure / conflict) -> Unclassified;
#   * Source-corrected (case 3): qualification (>=2 valid reps) and
#     peptide support on the qualifying set (Light > 0, Heavy present,
#     may be 0); statistics default to the same set
#   * no baseline -> Target_group_missing
#   * thresholds: max(0.05, 3*sigma) high / max(0.05, 2*sigma) medium with
#     sigma = max(control robust SD, 0.02); high confidence also needs
#     serum-fraction CV <= 0.50
# ============================================================================

# ---- Flexible 3-vs-3 scenario builder for the rule tests -------------------
# (make_mini_data() / make_mini_sample_info() live in helper-data.R)
# Control channel-pattern primitives: c(Light, Heavy); NA intensity = absent
nn <- c(NA_real_, NA_real_)  # 0 : not detected
hh <- c(NA_real_, 500)       # H : Heavy only
ll <- c(1000, 0)             # L : Light only (Heavy present, = 0)
bb <- c(1000, 500)           # B : both channels

# Repeat a single cell or pass through an explicit 3-cell list
rep3 <- function(x) if (is.list(x)) x else list(x, x, x)

# Build a scenario spec: control cells, target cells, peptide counts
spec <- function(ctl, tgt, cp = c(5, 5, 5), tp = c(5, 5, 5)) {
  list(ctl = ctl, tgt = tgt, cp = cp, tp = tp)
}

make_rule_data <- function(specs) {
  nm <- names(specs)
  cols <- list(
    `Protein IDs` = nm,
    `Representative ID` = nm,
    `Protein names` = nm,
    `Gene names` = toupper(nm),
    In_house_db = NA_character_,
    Plasma_Altas_db = NA_character_
  )
  for (s in c("C1", "C2", "C3", "T1", "T2", "T3")) {
    is_ctl <- startsWith(s, "C")
    idx <- as.integer(substr(s, 2, 2))
    key <- if (is_ctl) "ctl" else "tgt"
    cells <- lapply(specs, function(sp) sp[[key]][[idx]])
    cols[[paste("Intensity L", s)]] <- vapply(cells, function(x) x[1], numeric(1))
    cols[[paste("Intensity H", s)]] <- vapply(cells, function(x) x[2], numeric(1))
    pkey <- if (is_ctl) "cp" else "tp"
    cols[[paste("Unique peptides", s)]] <- vapply(
      specs, function(sp) sp[[pkey]][idx], numeric(1)
    )
  }
  # Fixture-level stand-in for the upstream classification step: in real
  # usage the rule case is an INPUT column pre-assigned by the analyst, so
  # each fixture declares the case that matches its control pattern
  # (branch semantics are documented in the README).
  case_of <- function(sp) {
    cl <- sp$ctl
    Lp <- vapply(cl, function(x) !is.na(x[1]) && x[1] > 0, logical(1))
    Hp <- vapply(cl, function(x) !is.na(x[2]) && x[2] > 0, logical(1))
    nb <- sum(Lp & Hp)
    nh <- sum(!Lp & Hp)
    nl <- sum(Lp & !Hp)
    nd <- nb + nh + nl
    if (nd <= 1) {
      1L
    } else if (nh >= 2 && nl == 0) {
      2L
    } else if (nb >= 2) {
      3L
    } else {
      4L
    }
  }
  cols[["Rule_case"]] <- vapply(specs, case_of, integer(1))
  tibble::as_tibble(cols)
}

make_rule_sample_info <- function() {
  tibble::tibble(
    sample_id = c("C1", "C2", "C3", "T1", "T2", "T3"),
    group = c(rep("CTL", 3), rep("TGT", 3)),
    light_column = paste("Intensity L", sample_id),
    heavy_column = paste("Intensity H", sample_id),
    peptide_column = paste("Unique peptides", sample_id)
  )
}

# Prepare + analyze one 3-vs-3 scenario table
run_rule_analysis <- function(specs, params = serum_source_params()) {
  prep <- prepare_long_data(make_rule_data(specs), make_rule_sample_info())
  ag(
    prep$lh_long, prep$annotation, "CTL", "TGT",
    params = params,
    global_fraction_sd_floor = 0.02
  )
}

get_row <- function(res, id) {
  res %>% dplyr::filter(Protein_Row_ID == id)
}

# ---- Generic helper / parameter behaviour ----------------------------------

test_that("numeric helpers behave as expected", {
  expect_equal(safe_median(c(1, NA, 3)), 2)
  expect_true(is.na(safe_median(c(NA, NA))))
  expect_equal(robust_sd(c(5, 5, 5)), 0)
  expect_true(is.na(robust_sd(5)))
  expect_equal(safe_fraction(1, 4), 0.25)
  expect_true(is.na(safe_fraction(1, 0)))
  expect_true(is.na(safe_fraction(NA, 4)))
})

test_that("get_support_rule n semantics: threshold depends on valid count", {
  # n = 3 valid replicates -> need >= 2 supporting replicates
  expect_false(get_support_rule(3, 1))
  expect_true(get_support_rule(3, 2))
  expect_true(get_support_rule(3, 3))
  # n = 2 valid replicates -> current default requires 2 supporting reps
  # (threshold is parameterised via min_support_when_two_valid)
  expect_false(get_support_rule(2, 1))
  expect_true(get_support_rule(2, 2))
  expect_true(get_support_rule(2, 1, min_support_when_two_valid = 1))
  # fewer than 2 valid replicates never passes
  expect_false(get_support_rule(1, 5))
  expect_false(get_support_rule(0, 5))
})

test_that("params and categories factory", {
  p <- serum_source_params()
  expect_s3_class(p, "serum_source_params")
  expect_equal(p$min_absolute_light_excess, 0.05)
  expect_equal(p$background_multiplier_high, 3)
  expect_equal(p$background_multiplier_medium, 2)
  expect_equal(p$minimum_fraction_sd_floor, 0.02)
  expect_equal(p$min_light_dominance_ratio, 0.70)
  expect_equal(p$max_serum_fraction_cv_high_confidence, 0.50)
  expect_length(primary_serum_categories(), 4)
})

test_that("sample mapping contains en dash columns", {
  si <- build_sample_info()
  expect_true(any(grepl("\u2013", si$light_column)))
  expect_equal(nrow(si), 15)
})

# ---- Data preparation flags ------------------------------------------------

test_that("prepare_long_data builds valid flags and fractions", {
  prep <- prepare_long_data(make_mini_data(), make_mini_sample_info())
  lh <- prep$lh_long

  expect_setequal(unique(lh$group), c("CTR", "TGT"))
  alb <- lh %>% dplyr::filter(Protein_Row_ID == "P_ALB", group == "CTR")
  expect_true(all(alb$Paired_LH_Valid_Rep))
  # 口径B flag: Light > 0 and Heavy channel present (may be 0)
  expect_true(all(alb$Lpos_Hany_Valid_Rep))
  expect_true(all(abs(alb$Light_fraction - c(2 / 3, 2 / 3)) < 1e-6))

  acq <- lh %>% dplyr::filter(Protein_Row_ID == "P_ACQ", group == "CTR")
  expect_true(all(acq$Both_channels_zero_or_na))
  expect_true(all(!acq$Lpos_Hany_Valid_Rep))

  acq_t <- lh %>% dplyr::filter(Protein_Row_ID == "P_ACQ", group == "TGT")
  expect_true(all(acq_t$Target_L_Dominant_Rep))
  # Heavy channel absent (NA) -> not 口径B-valid even though Light > 0
  expect_true(all(!acq_t$Lpos_Hany_Valid_Rep))

  expect_true(all(c("Database_evidence", "Gene_names") %in% names(lh)))
})

test_that("optional annotation columns can be omitted", {
  mini <- make_mini_data()
  mini_min <- mini[, !names(mini) %in% c("Representative ID", "In_house_db", "Plasma_Altas_db")]

  prep_full <- prepare_long_data(mini, make_mini_sample_info())
  prep_min <- prepare_long_data(mini_min, make_mini_sample_info())

  keep <- c("Protein_Row_ID", "sample_id", "group", "Light", "Heavy", "Light_fraction")
  expect_equal(prep_full$lh_long[keep], prep_min$lh_long[keep])

  expect_true(all(is.na(prep_min$annotation$Representative_ID)))
  expect_true(all(prep_min$lh_long$Database_evidence == "Not annotated in either database"))

  tmp_xlsx <- tempfile(fileext = ".xlsx")
  on.exit(unlink(tmp_xlsx), add = TRUE)
  writexl::write_xlsx(list(Sheet1 = mini_min), path = tmp_xlsx)
  res <- rca(
    input_file = tmp_xlsx,
    sample_info = make_mini_sample_info(),
    reference_group = "CTR",
    target_groups = "TGT"
  )

  alb <- res$results %>% dplyr::filter(Protein_Row_ID == "P_ALB")
  expect_equal(alb$classification, "Source-corrected, high confidence")
  acq <- res$results %>% dplyr::filter(Protein_Row_ID == "P_ACQ")
  expect_equal(acq$classification, "Acquired-only (Level 1)")
  expect_true(all(res$database_summary$Database_evidence ==
                    "Not annotated in either database"))
})

test_that("build_sample_info defaults stay unchanged and custom datasets work", {
  si <- build_sample_info()
  expect_equal(nrow(si), 15)
  expect_equal(si$light_column, paste("Intensity L", si$sample_id))
  expect_equal(si$heavy_column, paste("Intensity H", si$sample_id))
  expect_equal(si$peptide_column, paste("Unique peptides", si$sample_id))
  # en dash preserved in default names
  expect_true("Intensity H DGEV\u2013PC_1-3_1" %in% si$heavy_column)
  expect_true("Intensity H UCEV\u2013PC_3" %in% si$heavy_column)

  si2 <- build_sample_info(
    sample_names = c("WT_1", "WT_2", "WT_3", "KO_1", "KO_2", "KO_3"),
    groups = rep(c("WT", "KO"), each = 3)
  )
  expect_equal(si2$group, rep(c("WT", "KO"), each = 3))
  expect_equal(si2$heavy_column[1], "Intensity H WT_1")

  expect_error(
    build_sample_info(sample_names = c("A", "B")),
    "together"
  )
  expect_error(
    build_sample_info(sample_names = c("A", "B", "C"), groups = c("X", "Y")),
    "same length"
  )
})

test_that("compute_ucev_background returns floor", {
  prep <- prepare_long_data(make_mini_data(), make_mini_sample_info())
  bg <- compute_ucev_background(prep$lh_long, "CTR")
  expect_equal(bg$global_fraction_sd_floor, 0.02)
  # P_RES has two slightly different control fractions -> sd > 0;
  # P_ALB has identical fractions (sd = 0) and P_ACQ has no valid reps,
  # so exactly one protein passes the filter
  expect_equal(nrow(bg$sd_table), 1)
})

# ---- v9 rule case 1-6: control channel-pattern assignment ------------------

test_that("six control rule cases are assigned from raw channel patterns", {
  res <- run_rule_analysis(list(
    rc1_000 = spec(rep3(nn), rep3(list(c(2000, 0), c(2100, 0), c(1900, 0)))),
    rc1_00H = spec(list(nn, nn, hh), rep3(list(c(2000, 0), c(2100, 0), c(1900, 0)))),
    rc2_HHH = spec(rep3(hh), rep3(list(c(2000, 0), c(2100, 0), c(1900, 0)))),
    rc3_LLL = spec(rep3(ll), rep3(list(c(2000, 0), c(2100, 0), c(1900, 0)))),
    rc4_LH  = spec(list(ll, hh, nn), rep3(list(c(2000, 300), c(2100, 320), c(1900, 280)))),
    rc5_HB  = spec(list(nn, hh, bb), rep3(list(c(2000, 300), c(2100, 320), c(1900, 280)))),
    rc6_BB  = spec(list(bb, bb, nn), rep3(list(c(2000, 300), c(2100, 320), c(1900, 280))))
  ))

  # case 1: at most one control detection (000 / 00H)
  r1 <- get_row(res, "rc1_000")
  expect_equal(r1$Control_Rule_Case, 1L)
  expect_equal(r1$assigned_case, "Rule_case_1")
  expect_equal(r1$Control_n_detect_reps, 0L)
  expect_equal(r1$Control_n_H_only_reps, 0L)
  expect_equal(r1$Control_n_L_only_reps, 0L)
  expect_equal(r1$Control_n_Both_reps, 0L)

  r2 <- get_row(res, "rc1_00H")
  expect_equal(r2$Control_Rule_Case, 1L)
  expect_equal(r2$Control_n_detect_reps, 1L)
  expect_equal(r2$Control_n_H_only_reps, 1L)

  # case 2: >= 2 Heavy-only control replicates
  r3 <- get_row(res, "rc2_HHH")
  expect_equal(r3$Control_Rule_Case, 2L)
  expect_equal(r3$Control_n_H_only_reps, 3L)
  expect_equal(r3$Control_n_detect_reps, 3L)

  # case 4: >= 2 Light-only control replicates (Unclassified)
  r4 <- get_row(res, "rc3_LLL")
  expect_equal(r4$Control_Rule_Case, 4L)
  expect_equal(r4$Control_n_L_only_reps, 3L)

  # case 4: H-only and L-only co-occur -> Unclassified, no statistics
  r5 <- get_row(res, "rc4_LH")
  expect_equal(r5$Control_Rule_Case, 4L)
  expect_equal(r5$Control_n_L_only_reps, 1L)
  expect_equal(r5$Control_n_H_only_reps, 1L)
  expect_equal(r5$classification, "Unclassified")
  expect_true(is.na(r5$Peptide_Evidence_Level))
  expect_true(is.na(r5$UCEV_baseline_Light_fraction))
  expect_true(is.na(r5$Light_fraction_excess))

  # case 4: one B + one single-channel replicate (Unclassified)
  r6 <- get_row(res, "rc5_HB")
  expect_equal(r6$Control_Rule_Case, 4L)
  expect_equal(r6$Control_n_Both_reps, 1L)
  expect_equal(r6$Control_n_H_only_reps, 1L)

  # case 3: >= 2 B replicates (Source-corrected)
  r7 <- get_row(res, "rc6_BB")
  expect_equal(r7$Control_Rule_Case, 3L)
  expect_equal(r7$Control_n_Both_reps, 2L)
})

# ---- rule case 4 patterns (LLL / LH mixed / 1B+single) ----------------------

test_that("rule case 4 patterns (LLL, LH mixed, HB) are Unclassified without statistics", {
  res <- run_rule_analysis(list(
    c3_LLL = spec(rep3(ll), rep3(list(c(2000, 0), c(2100, 0), c(1900, 0)))),
    c4_LH  = spec(list(ll, hh, nn), rep3(list(c(2000, 300), c(2100, 320), c(1900, 280)))),
    c5_HB  = spec(list(nn, hh, bb), rep3(list(c(2000, 300), c(2100, 320), c(1900, 280))))
  ))

  for (id in c("c3_LLL", "c4_LH", "c5_HB")) {
    r <- get_row(res, id)
    expect_equal(r$classification, "Unclassified", info = id)
    expect_true(is.na(r$Peptide_Evidence_Level), info = id)
    expect_true(is.na(r$UCEV_baseline_Light_fraction), info = id)
    expect_true(is.na(r$Light_fraction_excess), info = id)
  }
  expect_equal(get_row(res, "c3_LLL")$Control_Rule_Case, 4L)
  expect_equal(get_row(res, "c4_LH")$Control_Rule_Case, 4L)
  expect_equal(get_row(res, "c5_HB")$Control_Rule_Case, 4L)
})

test_that("the optional HHB gate is an upstream case-assignment detail", {
  # The package never gates by itself: with the same HHB-style control
  # pattern (2 H-only + 1 B replicate) the branch follows the DECLARED
  # Rule_case, whatever params$case2_hhb_min_heavy_fraction says.
  specs <- list(
    hhb_low = spec(list(hh, hh, bb), rep3(list(c(2000, 100), c(2100, 0), c(1900, 0)))),
    hhb_ok  = spec(list(hh, hh, c(1000, 19000)),
                   rep3(list(c(2000, 100), c(2100, 0), c(1900, 0))))
  )
  gated <- serum_source_params(case2_hhb_min_heavy_fraction = 0.95)
  res <- run_rule_analysis(specs, params = gated)
  # fixture stand-in derives case 2 for both patterns (gating is upstream)
  expect_equal(get_row(res, "hhb_low")$Control_Rule_Case, 2L)
  expect_equal(get_row(res, "hhb_ok")$Control_Rule_Case, 2L)
  expect_equal(get_row(res, "hhb_low")$classification, "Acquired-only (Level 1)")
  expect_equal(get_row(res, "hhb_ok")$classification, "Acquired-only (Level 1)")

  # When the analyst classifies the low-Heavy B replicate as case 4
  # (gate failed upstream), the protein becomes Unclassified.
  data <- make_rule_data(specs)
  data$Rule_case[data[["Protein IDs"]] == "hhb_low"] <- 4L
  prep <- prepare_long_data(data, make_rule_sample_info())
  res2 <- ag(prep$lh_long, prep$annotation, "CTL", "TGT",
             params = gated, global_fraction_sd_floor = 0.02)
  low2 <- get_row(res2, "hhb_low")
  expect_equal(low2$Control_Rule_Case, 4L)
  expect_equal(low2$classification, "Unclassified")
})

# ---- v9 Acquired-only Heavy-channel constraint (rule cases 1/2) ------------

test_that("Heavy constraint: case 1 allows Heavy > 0 in at most one rep", {
  res <- run_rule_analysis(list(
    # control 000, one target replicate with Heavy > 0 -> allowed (uniform guard)
    acq_one = spec(rep3(nn), list(c(2000, 100), c(2100, 0), c(1900, 0))),
    # control 000, two target replicates with Heavy > 0 -> violates the guard
    acq_bad = spec(rep3(nn), list(c(2000, 100), c(2100, 150), c(1900, 0)))
  ))

  ok <- get_row(res, "acq_one")
  expect_equal(ok$classification, "Acquired-only (Level 1)")
  expect_equal(ok$Peptide_Evidence_Level, "Level 1 (>=2 unique peptides)")

  bad <- get_row(res, "acq_bad")
  expect_equal(bad$classification, "Control_absent_other")
  expect_true(is.na(bad$Peptide_Evidence_Level))
})

test_that("Heavy constraint: case 2 has no guard, case 1 keeps the <=1 rule", {
  res <- run_rule_analysis(list(
    # control 00L (case 1): 1 target H>0 rep allowed
    c1_ok = spec(list(nn, nn, ll), list(c(2000, 100), c(2100, 0), c(1900, 0))),
    # control 00L: 2 target H>0 reps -> violation
    c1_bad = spec(list(nn, nn, ll), list(c(2000, 100), c(2100, 150), c(1900, 0))),
    # control HHH (case 2): no H constraint -> 2 target H>0 reps still fine
    c2_ok = spec(rep3(hh), list(c(2000, 100), c(2100, 150), c(1900, 0)))
  ))

  expect_equal(get_row(res, "c1_ok")$classification, "Acquired-only (Level 1)")
  expect_equal(get_row(res, "c1_bad")$classification, "Control_absent_other")
  expect_equal(get_row(res, "c2_ok")$classification, "Acquired-only (Level 1)")
})

# ---- v9 peptide evidence: Level 1 / Level 2 with >=1 semantics -------------

test_that("Acquired-only levels use >=1-peptide semantics for Level 2", {
  res <- run_rule_analysis(list(
    # 2 L-dominant reps: 1 with 3 peptides, 1 with exactly 1 peptide.
    # >=2-pep support = 1 -> not Level 1; >=1-pep support = 2 -> Level 2
    # (under the old ==1 semantics this would fail Level 2 entirely)
    lvl2 = spec(rep3(nn), list(c(2000, 0), c(2100, 0), nn),
                tp = c(3, 1, NA)),
    # 2 L-dominant reps but peptide support below the threshold
    lvl_none = spec(rep3(nn), list(c(2000, 0), c(2100, 0), nn),
                    tp = c(1, NA, NA))
  ))

  l2 <- get_row(res, "lvl2")
  expect_equal(l2$classification, "Acquired-only (Level 2)")
  expect_equal(l2$Peptide_Evidence_Level, "Level 2 (>=1 unique peptide)")
  expect_equal(l2$Target_L_Dominant_Reps, 2L)
  expect_equal(l2$Target_High_Pep_L_Dom_Reps, 1L)
  expect_equal(l2$Target_Single_Pep_L_Dom_Reps, 2L)

  l0 <- get_row(res, "lvl_none")
  expect_equal(l0$classification, "Control_absent_other")
})

# ---- v9 Source-corrected gate on the 口径B (Lpos_Hany) set -----------------

test_that("Paired-only mode (case6_stats_use_qualifying_set = FALSE): qualification gate and Likely_residual", {
  res <- run_rule_analysis(list(
    # control B,B,0 (case 3, baseline = paired fraction 2/3);
    # target: only 1 of 3 Light-positive reps is paired (H > 0).
    # 口径B valid count = 3 -> gate passes (paired-only count would fail);
    # excess < 0 -> Likely_residual
    gate_pass = spec(list(bb, bb, nn),
                     list(c(1000, 0), c(2000, 1000), c(1900, 0))),
    # only 1 Light-positive target replicate -> below the >=2 gate
    gate_fail = spec(list(bb, bb, nn), list(c(2000, 0), nn, nn))
  ), params = serum_source_params(case6_stats_use_qualifying_set = FALSE))

  ok <- get_row(res, "gate_pass")
  expect_equal(ok$Target_LposHany_Valid_Reps, 3L)
  expect_equal(ok$Target_Both_LH_Valid_Reps, 1L)
  expect_equal(ok$classification, "Likely_residual")
  expect_true(is.na(ok$Peptide_Evidence_Level))

  bad <- get_row(res, "gate_fail")
  expect_equal(bad$Target_LposHany_Valid_Reps, 1L)
  expect_equal(bad$classification, "Target_group_missing")
})

test_that("case 2 loose dominance uses the 0.10 ratio floor", {
  res <- run_rule_analysis(list(
    # rep1 L/(L+H) = 1000/8333 = 0.12 (>= 0.10 but < 0.15),
    # rep2 Light-only, rep3 L/(L+H) = 0.095 (< 0.10):
    # exactly 2 loose-dominant reps -> qualifies under 0.10 only
    ratio_012 = spec(rep3(hh), list(c(1000, 7333), c(2100, 0), c(1000, 9500))),
    # all reps below 0.10 -> no qualification
    ratio_low = spec(rep3(hh), list(c(1000, 9500), c(1000, 9500), c(1000, 9500)))
  ))

  ok <- get_row(res, "ratio_012")
  expect_equal(ok$classification, "Acquired-only (Level 1)")
  low <- get_row(res, "ratio_low")
  expect_equal(low$classification, "Control_absent_other")
})

test_that("Paired-only mode: statistics are computed on paired reps only", {
  res <- run_rule_analysis(list(
    # control B,B,0 (case 3); target 2 paired + 1 Light-only replicate.
    # The unpaired Light-only replicate has Light_fraction 1.0 but must NOT
    # enter medians or per-replicate excess support
    paired_only = spec(list(bb, bb, nn),
                       list(c(2000, 200), c(2100, 220), c(1900, 0)))
  ), params = serum_source_params(case6_stats_use_qualifying_set = FALSE))

  r <- get_row(res, "paired_only")
  expect_equal(r$classification, "Source-corrected, high confidence")
  expect_equal(r$Target_Both_LH_Valid_Reps, 2L)
  expect_equal(r$Target_LposHany_Valid_Reps, 3L)
  # median over the 2 paired replicates only
  expect_equal(r$target_Light_fraction,
               (2000 / 2200 + 2100 / 2320) / 2, tolerance = 1e-6)
})

test_that("Default qualifying-set mode: statistics include H = 0 replicates", {
  res <- run_rule_analysis(list(
    # same data as above; with the default (statistics on the L>0, H>=0 set)
    # the Light-only replicate (fraction 1.0) enters the median
    stats_h0 = spec(list(bb, bb, nn),
                    list(c(2000, 200), c(2100, 220), c(1900, 0)))
  ))

  r <- get_row(res, "stats_h0")
  expect_equal(r$Target_LposHany_Valid_Reps, 3L)
  # median over all 3 qualifying replicates: 0.909, 0.905, 1.0 -> 0.909
  expect_equal(r$target_Light_fraction,
               median(c(2000 / 2200, 2100 / 2320, 1)), tolerance = 1e-6)
  expect_true(r$Light_fraction_excess > (2000 / 2200 + 2100 / 2320) / 2 - 2 / 3)
})

# ---- v9 Source-corrected thresholds, support and CV gate -------------------

test_that("Source-corrected thresholds, support counts and labels", {
  res <- run_rule_analysis(list(
    # strong excess, 3/3 supporting reps, low CV -> high confidence
    sc_high = spec(list(bb, bb, nn),
                   list(c(2000, 200), c(2100, 220), c(1900, 180))),
    # strong excess but serum-fraction CV far above 0.50 -> medium only
    sc_cv_gate = spec(list(bb, bb, nn),
                      list(c(1000, 450), c(2000, 200), c(2100, 210))),
    # >=1-peptide evidence only -> single-peptide strong candidate
    sc_single = spec(list(bb, bb, nn),
                     list(c(2000, 200), c(2100, 220), c(1900, 180)),
                     tp = c(1, 1, 1)),
    # excess in (0, medium threshold) -> Ambiguous
    sc_ambig = spec(list(bb, bb, nn),
                    list(c(1000, 470), c(1050, 494), c(1020, 480))),
    # no target data at all -> Target_group_missing
    sc_missing = spec(list(bb, bb, nn), rep3(nn))
  ))

  hi <- get_row(res, "sc_high")
  expect_equal(hi$Control_Rule_Case, 3L)
  expect_equal(hi$classification, "Source-corrected, high confidence")
  expect_equal(hi$Peptide_Evidence_Level, "Level 1 (>=2 unique peptides)")
  # sigma = max(control robust SD = 0, floor 0.02); thresholds = max(0.05, k*sigma)
  expect_equal(hi$sigma_used, 0.02)
  expect_equal(hi$high_threshold, 0.06)
  expect_equal(hi$medium_threshold, 0.05)
  expect_equal(hi$UCEV_heavy_labeling_p0, 1 / 3, tolerance = 1e-6)
  expect_equal(hi$Light_fraction_excess, 0.9090909 - 2 / 3, tolerance = 1e-4)
  expect_equal(hi$estimated_serum_fraction, 0.7272727, tolerance = 1e-4)
  expect_true(hi$serum_fraction_CV <= 0.5)

  med <- get_row(res, "sc_cv_gate")
  expect_equal(med$classification, "Source-corrected, medium confidence")
  expect_true(is.finite(med$serum_fraction_CV) && med$serum_fraction_CV > 0.5)

  sgl <- get_row(res, "sc_single")
  expect_equal(sgl$classification,
               "Source-corrected, single-peptide strong candidate")
  expect_equal(sgl$Peptide_Evidence_Level, "Level 2 (>=1 unique peptide)")

  amb <- get_row(res, "sc_ambig")
  expect_equal(amb$classification, "Ambiguous")
  expect_true(amb$Light_fraction_excess > 0)
  expect_true(amb$Light_fraction_excess < amb$medium_threshold)

  mis <- get_row(res, "sc_missing")
  expect_equal(mis$classification, "Target_group_missing")
})

# ---- v9: 1 B + single-channel control (case 4) gives no Source-corrected ----

test_that("1 B + one single-channel control (case 4) is Unclassified", {
  res <- run_rule_analysis(list(
    # control H,B,0: previously Source-corrected via the any-signal baseline
    # fallback; under the v9 rules it is Unclassified without statistics
    sc_case5 = spec(list(hh, bb, nn),
                    list(c(2000, 300), c(2100, 320), c(1900, 280)))
  ))

  r <- get_row(res, "sc_case5")
  expect_equal(r$Control_Rule_Case, 4L)
  expect_equal(r$classification, "Unclassified")
  expect_true(is.na(r$UCEV_heavy_labeling_p0))
  expect_true(is.na(r$UCEV_baseline_Light_fraction))
})

# ---- End-to-end behaviour on the mini dataset ------------------------------

test_that("analyze_one_group classifies mini proteins correctly", {
  prep <- prepare_long_data(make_mini_data(), make_mini_sample_info())
  bg <- compute_ucev_background(prep$lh_long, "CTR")
  res <- ag(
    prep$lh_long, prep$annotation, "CTR", "TGT",
    global_fraction_sd_floor = bg$global_fraction_sd_floor
  )

  expect_setequal(res$Protein_Row_ID, c("P_ALB", "P_RES", "P_ACQ"))

  alb <- res %>% dplyr::filter(Protein_Row_ID == "P_ALB")
  expect_equal(alb$classification, "Source-corrected, high confidence")
  expect_true(alb$CI_separated)
  expect_equal(round(alb$UCEV_heavy_labeling_p0, 3), 0.333)
  expect_equal(round(alb$estimated_serum_fraction, 3), 0.5)
  expect_equal(alb$Control_Rule_Case, 3L)

  # Peptide-evidence columns: Level 1 call has >=2-peptide paired support,
  # an explicit Level label, and unassigned rows stay blank
  expect_true(all(c("Peptide_Evidence_Level", "Target_High_Pep_Paired_Reps",
                    "Target_Single_Pep_Paired_Reps") %in% names(res)))
  expect_equal(alb$Peptide_Evidence_Level, "Level 1 (>=2 unique peptides)")
  expect_true(alb$Target_High_Pep_Paired_Reps >= 2)

  res_alb_num <- res %>% dplyr::filter(Protein_Row_ID == "P_ALB")
  expect_true(abs(res_alb_num$Light_fraction_excess - 1 / 6) < 1e-3)

  acq <- res %>% dplyr::filter(Protein_Row_ID == "P_ACQ")
  expect_equal(acq$classification, "Acquired-only (Level 1)")
  expect_true(acq$Control_Is_Absent)
  expect_equal(acq$Peptide_Evidence_Level, "Level 1 (>=2 unique peptides)")
  expect_true(acq$Target_High_Pep_L_Dom_Reps >= 2)
  expect_equal(acq$Control_Rule_Case, 1L)

  # target Light fractions (0.676, 0.662) sit marginally above the control
  # baseline (0.6655): excess is positive but far below the medium
  # threshold -> Ambiguous
  resi <- res %>% dplyr::filter(Protein_Row_ID == "P_RES")
  expect_equal(resi$classification, "Ambiguous")
  expect_true(resi$Light_fraction_excess > 0)
  expect_true(resi$Light_fraction_excess < resi$medium_threshold)
  expect_true(is.na(resi$Peptide_Evidence_Level))
})

test_that("calibrate_serum_light adds calibrated columns", {
  prep <- prepare_long_data(make_mini_data(), make_mini_sample_info())
  bg <- compute_ucev_background(prep$lh_long, "CTR")
  full <- calibrate_serum_light(ag(
    prep$lh_long, prep$annotation, "CTR", "TGT",
    global_fraction_sd_floor = bg$global_fraction_sd_floor
  ), prep$data_converted,
    make_mini_sample_info(), "TGT", "CTR")
  expect_true("Serum_L_Calibrated T1" %in% names(full))
  expect_true("Serum_L_Calibrated T2" %in% names(full))

  # ACQ (control absent) keeps raw light intensity
  acq <- full %>% dplyr::filter(Protein_Row_ID == "P_ACQ")
  expect_equal(acq[["Serum_L_Calibrated T1"]], 1500)
})

test_that("calibrated columns carry no unexpected NA", {
  prep <- prepare_long_data(make_rule_data(list(
    # case 2 (Heavy-only control): Control_Is_Absent is FALSE but no
    # baseline exists -> raw Light intensity, not NA
    acq_honly = spec(rep3(hh), rep3(list(c(2000, 100), c(2100, 0), c(1900, 0)))),
    # case 1: a target replicate with Light = 0 keeps the original 0
    acq_zero = spec(rep3(nn), list(c(2000, 100), c(0, 300), c(1900, 0))),
    # case 3: one target replicate without Light signal -> calibrated 0
    src_zero = spec(rep3(bb), list(c(2000, 500), c(2100, 520), c(NA_real_, 400)))
  )), make_rule_sample_info())
  bg <- compute_ucev_background(prep$lh_long, "CTL")
  full <- calibrate_serum_light(ag(
    prep$lh_long, prep$annotation, "CTL", "TGT",
    global_fraction_sd_floor = bg$global_fraction_sd_floor
  ), prep$data_converted, make_rule_sample_info(), "TGT", "CTL")

  acq <- full %>% dplyr::filter(Protein_Row_ID == "acq_honly")
  expect_equal(acq[["Serum_L_Calibrated T1"]], 2000)
  expect_equal(acq[["Serum_L_Calibrated T2"]], 2100)
  expect_equal(acq[["Serum_L_Calibrated T3"]], 1900)

  acqz <- full %>% dplyr::filter(Protein_Row_ID == "acq_zero")
  expect_equal(acqz[["Serum_L_Calibrated T1"]], 2000)
  expect_equal(acqz[["Serum_L_Calibrated T2"]], 0)
  expect_equal(acqz[["Serum_L_Calibrated T3"]], 1900)

  src <- full %>% dplyr::filter(Protein_Row_ID == "src_zero")
  expect_true(all(is.finite(c(
    src[["Serum_L_Calibrated T1"]],
    src[["Serum_L_Calibrated T2"]],
    src[["Serum_L_Calibrated T3"]]
  ))))
  expect_equal(src[["Serum_L_Calibrated T3"]], 0)
})

test_that("run_core_analysis returns the full computed result list", {
  tmp_xlsx <- tempfile(fileext = ".xlsx")
  on.exit(unlink(tmp_xlsx), add = TRUE)
  writexl::write_xlsx(list(Sheet1 = make_mini_data()), path = tmp_xlsx)

  res <- rca(
    input_file = tmp_xlsx,
    sample_info = make_mini_sample_info(),
    reference_group = "CTR",
    target_groups = "TGT"
  )

  expected_names <- c(
    "lh_long", "annotation", "data_converted", "ucev_sd",
    "global_fraction_sd_floor", "results", "all_merged",
    "primary_serum", "case_summary", "database_summary"
  )
  expect_named(res, expected_names)
  expect_equal(nrow(res$results), 3)
  expect_true("Serum_L_Calibrated T1" %in% names(res$all_merged))
  expect_true("comparison" %in% names(res$case_summary))
})
