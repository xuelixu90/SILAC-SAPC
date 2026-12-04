# ============================================================================
# assign_case_fn contract: the shipped default (assign_rule_case) applies
# when nothing is passed; a user-defined function can override it.
# The override test uses a trivial function — no design specifics.
# ============================================================================

test_that("analyze_one_group uses the shipped default assign_rule_case", {
  prep <- prepare_long_data(make_mini_data(), make_mini_sample_info())
  res <- analyze_one_group(prep$lh_long, prep$annotation, "CTR", "TGT")
  expect_true(all(res$Control_Rule_Case %in% 1:4))
  expect_true(nrow(res) == 3)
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
