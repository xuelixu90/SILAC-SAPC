# ============================================================
# Default control rule-case assignment (replicate-count agnostic)
# ============================================================

#' Assign the control rule case for one protein
#'
#' Maps the control-group channel pattern of one protein to one of four
#' rule cases. All thresholds are of the form ">= 2 replicates of a type",
#' so the assignment works for any number of replicates >= 2. This is the
#' default for the `assign_case_fn` argument of [analyze_one_group()] /
#' [run_core_analysis()]; supply your own function to override it.
#'
#' Per replicate, the raw channels are typed: `0` not detected,
#' `H` Heavy only, `L` Light only, `B` both channels.
#'
#' Rule cases:
#' \itemize{
#'   \item **1** — almost no signal (at most 1 detected replicate):
#'     Acquired-only branch
#'   \item **2** — Heavy-channel dominant (>= 2 H-only replicates):
#'     Acquired-only branch
#'   \item **3** — both channels reliably detected (>= 2 B replicates):
#'     Source-corrected branch
#'   \item **4** — labeling failure or conflict (all remaining patterns,
#'     e.g. Light-dominated or internally inconsistent controls):
#'     Unclassified
#' }
#'
#' Optionally, an HHB gate can be enabled via
#' `params$case2_hhb_min_heavy_fraction` (default 0 = off): when the
#' control has exactly one B replicate alongside >= 2 H-only replicates
#' and the B replicate's Heavy fraction
#' H/(H+L) falls below the threshold, the protein is assigned to case 4
#' instead of case 2.
#'
#' @param ref_one control-group rows for one protein
#' @param params parameters from [serum_source_params()]
#' @return list with `rule_case` (integer 1-4) and the control channel
#'   counters (`ref_L_pos`, `ref_H_pos`, `n_ref_both`, `n_ref_H_only`,
#'   `n_ref_L_only`, `n_ref_detect`) carried into the output columns
#' @export
assign_rule_case <- function(ref_one, params) {
  # per-replicate channel pattern (raw channels)
  # 0 = not detected; H = Heavy only; L = Light only; B = both channels
  ref_L_pos <- is.finite(ref_one$Light_raw) & ref_one$Light_raw > 0
  ref_H_pos <- is.finite(ref_one$Heavy_raw) & ref_one$Heavy_raw > 0
  n_ref_both <- sum(ref_L_pos & ref_H_pos)
  n_ref_H_only <- sum(!ref_L_pos & ref_H_pos)
  n_ref_L_only <- sum(ref_L_pos & !ref_H_pos)
  n_ref_detect <- n_ref_both + n_ref_H_only + n_ref_L_only

  # optional HHB gate: Heavy fraction of the (single) control B replicate
  case2_gate_ok <- TRUE
  if (n_ref_both == 1L && n_ref_H_only >= 2L && n_ref_L_only == 0L) {
    b_idx <- which(ref_L_pos & ref_H_pos)
    case2_gate_ok <- all(
      safe_fraction(
        ref_one$Heavy_raw[b_idx],
        ref_one$Light_raw[b_idx] + ref_one$Heavy_raw[b_idx]
      ) >= params$case2_hhb_min_heavy_fraction
    )
  }

  rule_case <- dplyr::case_when(
    n_ref_detect <= 1 ~ 1L,   # case 1: almost no signal (<=1 detection)
    n_ref_H_only >= 2 && n_ref_L_only == 0L && case2_gate_ok ~ 2L,
                              # case 2: H-dominant (EV-endogenous)
    n_ref_H_only >= 2 && n_ref_L_only == 0L ~ 4L,
                              # HHB gate failed (optional variant only)
    n_ref_both >= 2 ~ 3L,     # case 3: both channels reliably detected
    n_ref_L_only >= 2 && n_ref_H_only == 0L ~ 4L,
                              # case 4: L-dominant (labeling failure)
    n_ref_H_only >= 1 && n_ref_L_only >= 1 ~ 4L,
                              # case 4: H and L co-occur (label conflict)
    n_ref_both == 1 && (n_ref_H_only + n_ref_L_only) == 1L ~ 4L,
                              # case 4: 1 B + 1 single-channel (unreliable)
    TRUE ~ NA_integer_
  )

  list(
    rule_case = rule_case,
    ref_L_pos = ref_L_pos,
    ref_H_pos = ref_H_pos,
    n_ref_both = n_ref_both,
    n_ref_H_only = n_ref_H_only,
    n_ref_L_only = n_ref_L_only,
    n_ref_detect = n_ref_detect
  )
}
