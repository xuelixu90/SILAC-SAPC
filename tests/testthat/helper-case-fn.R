# Helper: case-assignment injection for the rule tests.
#
# The authors' 3-replicate rule-case assignment (R/rule_case_3rep_local.R)
# is design-specific and intentionally NOT part of the public package.
# These tests exercise the downstream computation through the real local
# assignment when it is present; on a public checkout the rule tests skip
# (a separate test covers the assign_case_fn contract with a trivial
# user-defined function).

local_rules_path <- file.path("..", "..", "R", "rule_case_3rep_local.R")
if (file.exists(local_rules_path)) {
  source(local_rules_path, encoding = "UTF-8")
}
has_local_rules <- exists("assign_rule_case_3rep")

# analyze_one_group() with the local case assignment injected
ag <- function(...) {
  if (!has_local_rules) {
    testthat::skip("local 3-replicate rule-case file not present")
  }
  analyze_one_group(..., assign_case_fn = assign_rule_case_3rep)
}

# run_core_analysis() with the local case assignment injected
rca <- function(...) {
  if (!has_local_rules) {
    testthat::skip("local 3-replicate rule-case file not present")
  }
  run_core_analysis(..., assign_case_fn = assign_rule_case_3rep)
}
