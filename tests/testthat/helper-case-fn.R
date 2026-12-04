# Helper wrappers for the rule tests.
#
# The shipped default assignment (assign_rule_case) is used throughout;
# these wrappers keep the test call sites short. A separate test file
# (test-assign-case-fn.R) covers overriding assign_case_fn with a
# user-defined function.

ag <- function(...) {
  analyze_one_group(...)
}

rca <- function(...) {
  run_core_analysis(...)
}
