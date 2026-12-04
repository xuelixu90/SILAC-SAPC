# ============================================================
# Core per-group serum-source classification
# ============================================================

#' Analyze one target group against the reference control group
#'
#' For every protein row, determines the control-pattern rule case (1-6),
#' computes
#' replicate-level Light-fraction statistics, classifies the protein into
#' serum-source categories and estimates the source-corrected serum fraction.
#' Logic is a faithful port of the original hard-coded analysis script.
#'
#' @param lh_long long-format data from [prepare_long_data()]
#' @param annotation_data annotation table from [prepare_long_data()]
#' @param reference_group control group name (e.g. "UCEV")
#' @param target_group target group name (e.g. "UCEVPC")
#' @param params parameters from [serum_source_params()]
#' @param global_fraction_sd_floor background SD floor from
#'   [compute_ucev_background()]
#' @return tibble with one row per protein and all statistics
#' @export
analyze_one_group <- function(lh_long,
                              annotation_data,
                              reference_group,
                              target_group,
                              params = serum_source_params(),
                              global_fraction_sd_floor =
                                params$minimum_fraction_sd_floor) {
  eps <- params$eps
  comparison_name <- paste0(target_group, "_vs_", reference_group)

  ref_data <- lh_long %>% dplyr::filter(group == reference_group)
  tgt_data <- lh_long %>% dplyr::filter(group == target_group)

  # Split once for O(1) lookup per protein (identical semantics to
  # filter-by-protein but much faster on large tables)
  ref_list <- split(ref_data, ref_data$Protein_Row_ID)
  tgt_list <- split(tgt_data, tgt_data$Protein_Row_ID)
  get_one <- function(lst, id, fallback) {
    x <- lst[[id]]
    if (is.null(x)) fallback else x
  }

  purrr::map_dfr(annotation_data$Protein_Row_ID, function(protein_id) {
    ref_one <- get_one(ref_list, protein_id, ref_data[0, ])
    tgt_one <- get_one(tgt_list, protein_id, tgt_data[0, ])

    n_valid_ref_lh <- sum(ref_one$Paired_LH_Valid_Rep, na.rm = TRUE)
    ref_control_absent <- (nrow(ref_one) > 0 &&
      sum(ref_one$Both_channels_zero_or_na, na.rm = TRUE) == nrow(ref_one))

    n_valid_tgt_lh <- sum(tgt_one$Paired_LH_Valid_Rep, na.rm = TRUE)
    # 口径B qualifying counts (rule case 3 only): L>0, H present (>=0)
    n_qual_tgt_lh <- sum(tgt_one$Lpos_Hany_Valid_Rep, na.rm = TRUE)
    n_tgt_high_pep_qual <- sum(tgt_one$High_Pep_LposHany_Rep, na.rm = TRUE)
    n_tgt_single_pep_qual <- sum(tgt_one$Single_Pep_LposHany_Rep, na.rm = TRUE)
    n_tgt_high_pep_paired <- sum(tgt_one$High_Pep_Matched_Rep, na.rm = TRUE)
    n_tgt_single_pep_paired <- sum(tgt_one$Single_Pep_Matched_Rep, na.rm = TRUE)

    n_tgt_l_dom <- sum(tgt_one$Target_L_Dominant_Rep, na.rm = TRUE)
    n_tgt_high_pep_l_dom <- sum(tgt_one$High_Pep_L_Dominant_Rep, na.rm = TRUE)
    n_tgt_single_pep_l_dom <- sum(tgt_one$Single_Pep_L_Dominant_Rep, na.rm = TRUE)

    # ---- Control rule case (input column `Rule_case`, values 1-4) ----
    # The rule case is NOT computed here: it is pre-classified upstream and
    # carried in as the `Rule_case` column (one value per protein; see
    # prepare_long_data). 1/2 -> Acquired-only, 3 -> Source-corrected,
    # 4 -> Unclassified; missing/invalid values -> Rule_case_uncovered.
    # Channel counts below are plain bookkeeping carried into the output.
    ref_L_pos <- is.finite(ref_one$Light_raw) & ref_one$Light_raw > 0
    ref_H_pos <- is.finite(ref_one$Heavy_raw) & ref_one$Heavy_raw > 0
    n_ref_both <- sum(ref_L_pos & ref_H_pos)
    n_ref_H_only <- sum(!ref_L_pos & ref_H_pos)
    n_ref_L_only <- sum(ref_L_pos & !ref_H_pos)
    n_ref_detect <- n_ref_both + n_ref_H_only + n_ref_L_only
    rc_case <- unique(ref_one$Rule_case_input)
    rc_case <- rc_case[!is.na(rc_case)]
    rule_case <- if (length(rc_case) == 1L) as.integer(rc_case) else NA_integer_

    # ---- target-side Heavy channel guard for Acquired-only (rule cases 1/2) ----
    # Plan A ("standard"): rule case 1 requires target H > 0 in at most one
    #   replicate (uniformly for 000/00H/00L/00B); Plan B ("none"): no
    #   constraint at all.
    # Rule case 2: no H constraint; light dominance is evaluated with the
    #   loose ratio floor (params$case2_min_light_ratio, default 0.1).
    n_tgt_H_pos <- sum(is.finite(tgt_one$Heavy_raw) & tgt_one$Heavy_raw > 0)
    acq_h_ok <- if (isTRUE(rule_case == 1L)) {
      if (identical(params$case1_h_constraint, "none")) {
        TRUE
      } else {
        n_tgt_H_pos <= 1L
      }
    } else {
      TRUE
    }

    # ---- target-side support flags ----
    # Acquired-only (control patterns 1/2): L-dominant replicates with peptide
    # support. Rule case 2 uses the loose dominance set; rule case 1 the
    # strict set.
    if (isTRUE(rule_case == 2L)) {
      n_dom <- sum(tgt_one$Target_L_Dominant_Loose_Rep, na.rm = TRUE)
      n_dom_high <- sum(tgt_one$High_Pep_L_Dominant_Loose_Rep, na.rm = TRUE)
      n_dom_single <- sum(tgt_one$Single_Pep_L_Dominant_Loose_Rep, na.rm = TRUE)
    } else {
      n_dom <- n_tgt_l_dom
      n_dom_high <- n_tgt_high_pep_l_dom
      n_dom_single <- n_tgt_single_pep_l_dom
    }
    is_acq_l1 <- (
      rule_case %in% c(1L, 2L) &&
        acq_h_ok &&
        n_dom >= params$min_valid_reps &&
        ((n_dom >= 3 && n_dom_high >= params$min_support_reps_when_three_valid) ||
           (n_dom == 2 && n_dom_high >= params$min_support_reps_when_two_valid))
    )
    is_acq_l2 <- (
      rule_case %in% c(1L, 2L) &&
        acq_h_ok &&
        n_dom >= params$min_valid_reps &&
        !is_acq_l1 &&
        ((n_dom >= 3 && n_dom_single >= params$min_support_reps_when_three_valid) ||
           (n_dom == 2 && n_dom_single >= params$min_support_reps_when_two_valid))
    )

    # Source-corrected (control pattern 6, >=2 B replicates): qualification
    # (>=2 valid replicates) and peptide support use the 口径B set (L>0, H>=0);
    # all statistics (medians, SD, CV, per-replicate excess support) remain on
    # the paired H>0 set (valid_tgt_mask).
    is_case1 <- (
      n_qual_tgt_lh >= params$min_valid_reps &&
        ((n_qual_tgt_lh >= 3 && n_tgt_high_pep_qual >= params$min_support_reps_when_three_valid) ||
           (n_qual_tgt_lh == 2 && n_tgt_high_pep_qual >= params$min_support_reps_when_two_valid))
    )
    is_case2 <- (
      n_qual_tgt_lh >= params$min_valid_reps &&
        !is_case1 &&
        ((n_qual_tgt_lh >= 3 && n_tgt_single_pep_qual >= params$min_support_reps_when_three_valid) ||
           (n_qual_tgt_lh == 2 && n_tgt_single_pep_qual >= params$min_support_reps_when_two_valid))
    )

    assigned_case <- dplyr::case_when(
      is.na(rule_case) ~ "Rule_case_uncovered",
      TRUE ~ paste0("Rule_case_", rule_case)
    )

    # ---- quantitative calculations ----
    L0 <- ref_one$Light
    H0 <- ref_one$Heavy
    r0 <- ref_one$Light_fraction
    Lx <- tgt_one$Light
    Hx <- tgt_one$Heavy
    rx <- tgt_one$Light_fraction

    p0 <- NA_real_
    baseline_light_fraction <- NA_real_
    target_light_fraction <- NA_real_
    light_fraction_excess <- NA_real_
    ref_sd_raw <- NA_real_
    tgt_sd_raw <- NA_real_
    sigma_used <- NA_real_
    high_threshold <- NA_real_
    medium_threshold <- NA_real_
    z_score <- NA_real_
    prob_excess <- NA_real_
    ci_sep <- NA
    supporting_high_reps <- NA_integer_
    supporting_med_reps <- NA_integer_
    est_serum_frac <- NA_real_
    serum_frac_cv <- NA_real_

    if (is.na(rule_case)) {
      # ---- input has no valid `Rule_case` value for this protein ----
      classification <- "Rule_case_uncovered"
    } else if (rule_case %in% c(1L, 2L)) {
      # ---- no reliable control baseline: acquired-only branches ----
      target_light_fraction <- safe_median(rx[tgt_one$Target_L_Dominant_Rep])
      tgt_sd_raw <- robust_sd(rx[tgt_one$Target_L_Dominant_Rep])
      if (!is.finite(tgt_sd_raw)) tgt_sd_raw <- global_fraction_sd_floor
      sigma_used <- global_fraction_sd_floor
      high_threshold <- max(
        params$min_absolute_light_excess,
        params$background_multiplier_high * sigma_used
      )
      medium_threshold <- max(
        params$min_absolute_light_excess,
        params$background_multiplier_medium * sigma_used
      )

      classification <- dplyr::case_when(
        is_acq_l1 ~ "Acquired-only (Level 1)",
        is_acq_l2 ~ "Acquired-only (Level 2)",
        TRUE ~ "Control_absent_other"
      )
    } else if (rule_case == 4L) {
      # ---- labeling failure / conflict / no reliable replicates ----
      # (>=2 L-only controls, H+L co-occurring controls, or 1 B + 1
      # single-channel control): no quantitative conclusions possible.
      classification <- "Unclassified"
    } else if (rule_case == 3L &&
      n_qual_tgt_lh >= params$min_valid_reps) {
      # ---- control baseline present (>=2 B replicates): source-corrected ----      # Target statistics mask: standard = paired L>0 & H>0 replicates only;
      # relaxed ("stats include H=0") = qualifying set L>0, H>=0.
      valid_tgt_mask <- if (isTRUE(params$case6_stats_use_qualifying_set)) {
        tgt_one$Lpos_Hany_Valid_Rep
      } else {
        tgt_one$Paired_LH_Valid_Rep
      }
      n_stats_tgt <- sum(valid_tgt_mask)

      # Reference mask: paired control replicates when available (standard,
      # keeps historical results unchanged); otherwise fall back to all
      # replicates with any control signal (safety fallback).
      if (n_valid_ref_lh >= params$min_valid_reps) {
        ref_use_mask <- ref_one$Paired_LH_Valid_Rep
        ref_light_fraction_use <- r0
        ref_heavy_fraction_use <- safe_fraction(H0, L0 + H0)
      } else {
        ref_use_mask <- ref_L_pos | ref_H_pos
        ref_light_fraction_use <- ifelse(
          ref_use_mask,
          safe_fraction(ref_one$Light_raw, ref_one$Light_raw + ref_one$Heavy_raw),
          NA_real_
        )
        ref_heavy_fraction_use <- ifelse(
          ref_use_mask,
          safe_fraction(ref_one$Heavy_raw, ref_one$Light_raw + ref_one$Heavy_raw),
          NA_real_
        )
      }

      p0 <- safe_median(ref_heavy_fraction_use[ref_use_mask])
      baseline_light_fraction <- safe_median(ref_light_fraction_use[ref_use_mask])
      target_light_fraction <- safe_median(rx[valid_tgt_mask])
      light_fraction_excess <- target_light_fraction - baseline_light_fraction

      ref_sd_raw <- robust_sd(ref_light_fraction_use[ref_use_mask])
      tgt_sd_raw <- robust_sd(rx[valid_tgt_mask])
      if (!is.finite(ref_sd_raw)) ref_sd_raw <- global_fraction_sd_floor
      if (!is.finite(tgt_sd_raw)) tgt_sd_raw <- global_fraction_sd_floor

      sigma_used <- max(ref_sd_raw, global_fraction_sd_floor)
      high_threshold <- max(
        params$min_absolute_light_excess,
        params$background_multiplier_high * sigma_used
      )
      medium_threshold <- max(
        params$min_absolute_light_excess,
        params$background_multiplier_medium * sigma_used
      )

      pooled_se <- sqrt(
        (ref_sd_raw^2 / max(n_valid_ref_lh, 1L)) +
          (tgt_sd_raw^2 / max(n_stats_tgt, 1L)) +
          global_fraction_sd_floor^2
      )
      if (is.finite(light_fraction_excess) && is.finite(pooled_se) &&
        pooled_se > eps) {
        z_score <- light_fraction_excess / pooled_se
        prob_excess <- stats::pnorm(z_score)
      }

      ref_upper_95 <- if (n_valid_ref_lh > 0) {
        baseline_light_fraction + 1.96 * ref_sd_raw / sqrt(n_valid_ref_lh)
      } else {
        NA_real_
      }
      tgt_lower_95 <- target_light_fraction -
        1.96 * tgt_sd_raw / sqrt(n_stats_tgt)
      ci_sep <- is.finite(tgt_lower_95) && is.finite(ref_upper_95) &&
        tgt_lower_95 > ref_upper_95

      tgt_excess_rep <- rx - baseline_light_fraction
      # 口径B: per-replicate excess support counted on the statistics mask
      # (paired reps by default; qualifying set when relaxed)
      supporting_high_reps <- sum(is.finite(tgt_excess_rep) &
        valid_tgt_mask & tgt_excess_rep >= high_threshold)
      supporting_med_reps <- sum(is.finite(tgt_excess_rep) &
        valid_tgt_mask & tgt_excess_rep >= medium_threshold)

      high_supp_rule <- get_support_rule(
        n_qual_tgt_lh, supporting_high_reps,
        params$min_support_reps_when_three_valid,
        params$min_support_reps_when_two_valid,
        params$n_replicates
      )
      med_supp_rule <- get_support_rule(
        n_qual_tgt_lh, supporting_med_reps,
        params$min_support_reps_when_three_valid,
        params$min_support_reps_when_two_valid,
        params$n_replicates
      )

      if (!is.finite(p0) || p0 <= eps || p0 >= 1) {
        serum_frac_rep <- rep(NA_real_, length(Hx))
      } else {
        A <- Hx / p0
        expected_residual_L <- A * (1 - p0)
        estimated_serum_L <- pmax(Lx - expected_residual_L, 0)
        serum_frac_rep <- safe_fraction(estimated_serum_L, A + estimated_serum_L)
      }

      est_serum_frac <- safe_median(serum_frac_rep[valid_tgt_mask])
      serum_frac_cv <- safe_cv(serum_frac_rep[valid_tgt_mask])

      strong_quant <- (
        is.finite(light_fraction_excess) &&
          light_fraction_excess >= high_threshold &&
          high_supp_rule &&
          is.finite(serum_frac_cv) &&
          serum_frac_cv <= params$max_serum_fraction_cv_high_confidence
      )

      med_quant <- (
        is.finite(light_fraction_excess) &&
          light_fraction_excess >= medium_threshold &&
          med_supp_rule
      )

      classification <- dplyr::case_when(
        is_case1 && strong_quant ~ "Source-corrected, high confidence",
        is_case1 && med_quant ~ "Source-corrected, medium confidence",
        is_case2 && strong_quant ~
          "Source-corrected, single-peptide strong candidate",
        is_case2 && med_quant ~
          "Source-corrected, single-peptide candidate",
        is.finite(light_fraction_excess) && light_fraction_excess <= 0 ~
          "Likely_residual",
        TRUE ~ "Ambiguous"
      )
    } else {
      classification <- "Target_group_missing"
    }

    peptide_level <- dplyr::case_when(
      classification %in% c(
        "Acquired-only (Level 1)",
        "Source-corrected, high confidence",
        "Source-corrected, medium confidence"
      ) ~ "Level 1 (>=2 unique peptides)",
      classification %in% c(
        "Acquired-only (Level 2)",
        "Source-corrected, single-peptide strong candidate",
        "Source-corrected, single-peptide candidate"
      ) ~ "Level 2 (>=1 unique peptide)",
      TRUE ~ NA_character_
    )

    tibble::tibble(
      Protein_Row_ID = protein_id,
      comparison = comparison_name,
      assigned_case = assigned_case,
      classification = classification,
      Peptide_Evidence_Level = peptide_level,

      Target_Both_LH_Valid_Reps = n_valid_tgt_lh,
      Target_LposHany_Valid_Reps = n_qual_tgt_lh,
      Control_Both_LH_Valid_Reps = n_valid_ref_lh,

      Target_L_Dominant_Reps = n_tgt_l_dom,
      Target_High_Pep_L_Dom_Reps = n_tgt_high_pep_l_dom,
      Target_Single_Pep_L_Dom_Reps = n_tgt_single_pep_l_dom,
      Target_High_Pep_Paired_Reps = n_tgt_high_pep_paired,
      Target_Single_Pep_Paired_Reps = n_tgt_single_pep_paired,

      Control_Is_Absent = ref_control_absent,
      Control_Rule_Case = rule_case,
      Control_n_detect_reps = n_ref_detect,
      Control_n_H_only_reps = n_ref_H_only,
      Control_n_L_only_reps = n_ref_L_only,
      Control_n_Both_reps = n_ref_both,

      UCEV_heavy_labeling_p0 = p0,
      UCEV_baseline_Light_fraction = baseline_light_fraction,
      target_Light_fraction = target_light_fraction,
      Light_fraction_excess = light_fraction_excess,

      sigma_used = sigma_used,
      high_threshold = high_threshold,
      medium_threshold = medium_threshold,

      z_score = z_score,
      probability_excess_Light = prob_excess,
      CI_separated = ci_sep,

      estimated_serum_fraction = est_serum_frac,
      serum_fraction_CV = serum_frac_cv
    )
  }) %>%
    dplyr::left_join(annotation_data, by = "Protein_Row_ID")
}

#' Calibrate serum Light intensity for each target replicate
#'
#' Converts each target replicate into a serum Light intensity, adding one
#' `Serum_L_Calibrated_<sample>` column per target replicate. No control
#' baseline (Acquired-only branches): the raw Light intensity is kept as-is.
#' Control baseline present (Source-corrected): the UCEV baseline Light
#' fraction is subtracted and the excess is converted back to intensity
#' units; replicates without a Light signal contribute 0, so the calibrated
#' columns carry no NA whenever a baseline exists.
#'
#' @param cmp_results results tibble from [analyze_one_group()]
#' @param data_converted converted wide data from [prepare_long_data()]
#' @param sample_info sample mapping tibble
#' @param target_group target group name
#' @param reference_group reference group name
#' @return cmp_results joined with raw intensity columns and the calibrated
#'   serum Light columns
#' @export
calibrate_serum_light <- function(cmp_results,
                                  data_converted,
                                  sample_info,
                                  target_group,
                                  reference_group) {
  tgt_sample_table <- sample_info %>% dplyr::filter(group == target_group)
  ref_sample_table <- sample_info %>% dplyr::filter(group == reference_group)

  output_raw_columns <- unique(c(
    tgt_sample_table$light_column,
    tgt_sample_table$heavy_column,
    tgt_sample_table$peptide_column,
    ref_sample_table$light_column,
    ref_sample_table$heavy_column,
    ref_sample_table$peptide_column
  ))

  pair_raw_data <- data_converted %>%
    dplyr::select(Protein_Row_ID, dplyr::all_of(output_raw_columns))

  cmp_full <- cmp_results %>%
    dplyr::left_join(pair_raw_data, by = "Protein_Row_ID")

  for (i in seq_len(nrow(tgt_sample_table))) {
    sample_id <- tgt_sample_table$sample_id[i]
    light_col <- tgt_sample_table$light_column[i]
    heavy_col <- tgt_sample_table$heavy_column[i]

    output_column <- paste("Serum_L_Calibrated", sample_id)

    light_value <- cmp_full[[light_col]]
    heavy_value <- cmp_full[[heavy_col]]
    heavy_value_fixed <- ifelse(is.na(heavy_value), 0, heavy_value)
    total_value <- light_value + heavy_value_fixed

    baseline_fraction <- cmp_full$UCEV_baseline_Light_fraction
    has_light <- is.finite(light_value) & light_value > 0 &
      is.finite(total_value) & total_value > 0

    calibrated_value <- rep(NA_real_, nrow(cmp_full))

    # No control baseline (Acquired-only branches; Control_Is_Absent marks
    # the fully-absent-control special case): keep the ORIGINAL Light value
    # as-is (0 stays 0, NA stays NA).
    raw_light_mask <- !is.finite(baseline_fraction)
    calibrated_value[raw_light_mask] <- light_value[raw_light_mask]

    # Control baseline present (Source-corrected): subtract the baseline
    # Light fraction and convert the per-replicate excess back to intensity
    # units. Replicates without a Light signal contribute 0.
    light_fraction_rep <- ifelse(has_light, light_value / total_value, NA_real_)
    delta_fraction <- light_fraction_rep - baseline_fraction
    calibration_mask <- is.finite(baseline_fraction)
    calibrated_value[calibration_mask] <- ifelse(
      has_light[calibration_mask],
      pmax(
        (delta_fraction[calibration_mask] / light_fraction_rep[calibration_mask]) *
          light_value[calibration_mask],
        0
      ),
      0
    )

    cmp_full[[output_column]] <- calibrated_value
  }

  cmp_full
}
