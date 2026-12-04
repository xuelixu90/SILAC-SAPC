# ============================================================================
# `Rule_case` input column handling: the pre-classified control rule case
# (integer 1-4) is read from the input data; missing / invalid values
# become `Rule_case_uncovered` instead of failing the run.
# ============================================================================

get_rc_row <- function(res, id) {
  res %>% dplyr::filter(Protein_Row_ID == id)
}

test_that("Rule_case values drive the classification branches", {
  prep <- prepare_long_data(make_mini_data(), make_mini_sample_info())
  res <- ag(prep$lh_long, prep$annotation, "CTR", "TGT")
  # mini data declares Rule_case = c(3, 3, 1)
  expect_equal(get_rc_row(res, "P_ALB")$Control_Rule_Case, 3)
  expect_equal(get_rc_row(res, "P_RES")$Control_Rule_Case, 3)
  expect_equal(get_rc_row(res, "P_ACQ")$Control_Rule_Case, 1)
  expect_match(get_rc_row(res, "P_ALB")$assigned_case, "Rule_case_3")
})

test_that("missing Rule_case values become Rule_case_uncovered", {
  mini <- make_mini_data()
  mini$Rule_case <- NA_integer_
  prep <- prepare_long_data(mini, make_mini_sample_info())
  res <- ag(prep$lh_long, prep$annotation, "CTR", "TGT")
  expect_true(all(res$assigned_case == "Rule_case_uncovered"))
  expect_true(all(res$classification == "Rule_case_uncovered"))
  # no statistics are produced for uncovered proteins
  expect_true(all(is.na(res$UCEV_heavy_labeling_p0)))
})

test_that("a Rule_case column absent entirely behaves like uncovered", {
  mini <- make_mini_data()
  mini$Rule_case <- NULL
  prep <- prepare_long_data(mini, make_mini_sample_info())
  res <- ag(prep$lh_long, prep$annotation, "CTR", "TGT")
  expect_true(all(res$classification == "Rule_case_uncovered"))
})

test_that("invalid Rule_case values are treated as uncovered", {
  mini <- make_mini_data()
  mini$Rule_case <- c(3, 7, 1)  # 7 out of range
  prep <- prepare_long_data(mini, make_mini_sample_info())
  res <- ag(prep$lh_long, prep$annotation, "CTR", "TGT")
  expect_true(is.na(get_rc_row(res, "P_RES")$Control_Rule_Case) ||
                get_rc_row(res, "P_RES")$classification == "Rule_case_uncovered")
  expect_equal(get_rc_row(res, "P_ALB")$Control_Rule_Case, 3)
  expect_equal(get_rc_row(res, "P_ACQ")$Control_Rule_Case, 1)
})

test_that("run_core_analysis reads the Rule_case column end to end", {
  tmp_xlsx <- tempfile(fileext = ".xlsx")
  on.exit(unlink(tmp_xlsx), add = TRUE)
  writexl::write_xlsx(list(Sheet1 = make_mini_data()), path = tmp_xlsx)
  res <- rca(
    input_file = tmp_xlsx,
    sample_info = make_mini_sample_info(),
    reference_group = "CTR",
    target_groups = "TGT"
  )
  expect_true(all(c("Rule_case_1", "Rule_case_3") %in%
                    unique(res$results$assigned_case)))
})
