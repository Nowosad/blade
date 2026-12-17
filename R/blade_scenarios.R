#' @rdname blade
#' @export
blade_scenarios <- function(x, blocks, target_fraction, J, max_sweeps = 2000L,
                            na_action = "error") {
  assert_finite_numeric(J)
  stats::setNames(
    blade_forecasts(x, blocks, target_fraction, J, max_sweeps, na_action),
    make.unique(paste0("J_", J))
  )
}
