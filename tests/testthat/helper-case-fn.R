# Helper wrappers for the rule tests (plain pass-through; kept so the
# test call sites stay short). The rule case is an INPUT column in these
# fixtures; a separate test file covers the `Rule_case` column handling.

ag <- function(...) {
  analyze_one_group(...)
}

rca <- function(...) {
  run_core_analysis(...)
}
