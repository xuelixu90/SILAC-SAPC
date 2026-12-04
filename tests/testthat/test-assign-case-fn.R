# ============================================================================
# Public contract: analyze_one_group() requires a user-supplied
# `assign_case_fn`; the shipped package contains no case-assignment rule.
# These tests use a trivial user-defined function — no design specifics.
# ============================================================================

test_that("analyze_one_group errors informatively without assign_case_fn", {
  prep <- prepare_long_data(make_mini_data(), make_mini_sample_info())
  expect_error(
    analyze_one_group(prep$lh_long, prep$annotation, "CTR", "TGT"),
    "assign_case_fn"
  )
})

test_that("analyze_one_group honors a user-defined assign_case_fn", {
  prep <- prepare_long_data(make_mini_data(), make_mini_sample_info())

  # Trivial example assignment: everything is Source-corrected (case 3).
  # Users plug in their own design-specific rule here.
  always_case3 <- function(ref_one, params) {
    ref_L_pos <- is.finite(ref_one$Light_raw) & ref_one$Light_raw > 0
    ref_H_pos <- is.finite(ref_one$Heavy_raw) & ref_one$Heavy_raw > 0
    list(
      rule_case = 3L,
      ref_L_pos = ref_L_pos,
      ref_H_pos = ref_H_pos,
      n_ref_both = sum(ref_L_pos & ref_H_pos),
      n_ref_H_only = sum(!ref_L_pos & ref_H_pos),
      n_ref_L_only = sum(ref_L_pos & !ref_H_pos),
      n_ref_detect = sum(ref_L_pos | ref_H_pos)
    )
  }

  res <- analyze_one_group(prep$lh_long, prep$annotation, "CTR", "TGT",
                           assign_case_fn = always_case3)
  expect_true(all(res$Control_Rule_Case == 3L))
  expect_true(nrow(res) == 3)
})
