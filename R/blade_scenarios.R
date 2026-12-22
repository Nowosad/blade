#' @rdname blade
#' @export
blade_scenarios <- function(x, blocks, target_fraction, J, max_sweeps = 2000L,
                            na_action = "error", tolerance = NULL) {
  assert_finite_numeric(J)
  blade_forecasts(x, blocks, target_fraction, J, max_sweeps, na_action, tolerance)
}
