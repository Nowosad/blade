#' Allocate a prescribed focal-class density
#'
#' @param x A single-layer `SpatRaster` with values 0 and 1.
#'   The focal class is coded as 1.
#' @param blocks Block side length in input cells. For example, `blocks = 20L`
#'   gives blocks of 20 by 20 input cells. Both raster dimensions must be
#'   divisible by `blocks`.
#' @param target_fraction Desired fraction of retained input cells in the
#'   focal class, from 0 to 1.
#' @param J One spatial coupling strength for `blade()`, or a numeric vector
#'   of strengths for `blade_scenarios()`. Zero gives independent blocks.
#' @param max_sweeps Maximum number of synchronous sweeps per trial pressure.
#' @param na_action Use `"error"` to require complete input, or `"mask"` to
#'   retain only blocks where every pixel is valid.
#' @details The simulation ignores rounding errors near whole cell counts.
#'   Each trial stops at the first target crossing or after `max_sweeps`.
#'   The function returns the closest map among trials that reached the target.
#'   If all trials miss, the function warns and returns the closest final map.
#'
#'   `blade_scenarios()` reuses the starting block grid and its fitted
#'   costs, then searches for one pressure per coupling in input order.
#'   Use `set.seed()` before the call to reproduce the forecasts.
#' @return `blade()` returns a single-layer `SpatRaster` of forecast block
#'   densities. `blade_scenarios()` returns a named list in input order.
#'   For `J = c(0, 0, 0.1)`, both list entries and raster layers are named
#'   `J_0`, `J_0_rep1`, and `J_0.1`.
#'
#'   Read run details with `terra::metags(result, layer = 1)`.
#'   `reached` indicates whether the trial met or crossed the target.
#'   `absolute_error` is `abs(achieved - target)` in fraction units.
#'   With `na_action = "mask"`, excluded blocks are `NA` in the forecast and
#'   the `excluded_valid_pixels` tag gives the number of valid input pixels
#'   dropped from mixed blocks.
#' @examples
#' # Six 2 by 2 blocks, with 1 marking the focal class.
#' x <- terra::rast(nrows = 4, ncols = 6, vals = c(
#'   0, 0, 1, 0, 1, 1,
#'   0, 0, 0, 0, 0, 1,
#'   1, 0, 0, 0, 1, 0,
#'   1, 1, 0, 1, 1, 0
#' ))
#' set.seed(42)
#' forecast <- blade(x, blocks = 2, target_fraction = 0.55, J = 0.1, max_sweeps = 20)
#' terra::as.matrix(forecast, wide = TRUE)
#' terra::metags(forecast, layer = 1)
#'
#' set.seed(58)
#' scenarios <- blade_scenarios(x, 2, 0.55, J = c(0.1, 0), max_sweeps = 20)
#' names(scenarios)
#' @export
blade <- function(x, blocks, target_fraction, J, max_sweeps = 2000L,
                  na_action = "error") {
  assert_finite_numeric(J, len = 1L)
  blade_forecasts(x, blocks, target_fraction, J, max_sweeps, na_action)[[1L]]
}

# Prepare the shared block grid and return one forecast raster per coupling.
blade_forecasts <- function(x, blocks, target_fraction, J, max_sweeps, na_action) {
  na_action <- match.arg(na_action, c("error", "mask"))
  stopifnot(
    "`x` must be a single-layer SpatRaster with values." =
      inherits(x, "SpatRaster") && terra::nlyr(x) == 1L && terra::hasValues(x)
  )
  assert_positive_whole_number(blocks)
  assert_finite_numeric(target_fraction, len = 1L)
  stopifnot("`target_fraction` must be between 0 and 1." =
              target_fraction >= 0 && target_fraction <= 1)
  assert_positive_whole_number(max_sweeps)
  # Above this limit adding one to a double can leave the counter unchanged.
  stopifnot("`max_sweeps` must not exceed 2^53." = max_sweeps <= 2^53)

  extra <- dim(x)[1:2] %% blocks
  if (any(extra != 0)) {
    stop(
      sprintf("Raster dimensions must be divisible by `blocks` (%s). ", blocks),
      sprintf("The grid has %s extra rows and %s extra columns.", extra[1L], extra[2L]),
      call. = FALSE
    )
  }
  allow_missing <- na_action == "mask"
  valid_cells <- count_valid_cells(x, allow_missing)

  # Propagate missing cells so a block is retained only if every pixel is valid.
  block_grid <- if (blocks == 1L) x else terra::aggregate(x, blocks, "sum", na.rm = FALSE)
  counts <- terra::as.matrix(block_grid, wide = TRUE)
  capacity <- blocks^2
  # Subtract the retained block capacity to count valid pixels lost from mixed blocks.
  excluded_pixels <- if (allow_missing) valid_cells - sum(!is.na(counts)) * capacity
  fits <- fit_pressures(counts, capacity, target_fraction, J, max_sweeps)
  names(fits) <- make.unique(paste0("J_", J), sep = "_rep")
  Map(function(fit, coupling, scenario) {
    forecast_raster(block_grid, capacity, fit, coupling, excluded_pixels, scenario)
  }, fits, J, names(fits))
}

# Require plain numeric vectors so arithmetic and indexing use base R semantics.
assert_finite_numeric <- function(x, len = NULL, .var.name = checkmate::vname(x)) {
  checkmate::assert_vector(x, strict = TRUE, .var.name = .var.name)
  checkmate::assert_numeric(
    x, len = len, min.len = 1L, finite = TRUE, any.missing = FALSE, .var.name = .var.name
  )
}

# Require one positive whole number, including values above R's integer limit.
assert_positive_whole_number <- function(x, .var.name = checkmate::vname(x)) {
  assert_finite_numeric(x, len = 1L, .var.name = .var.name)
  checkmate::assert(
    if (x >= 1 && x %% 1 == 0) TRUE else "Must be a positive integer",
    .var.name = .var.name
  )
}

# Convert fitted counts to block densities and attach the trial metadata.
forecast_raster <- function(block_grid, capacity, fit, J, excluded_pixels, scenario) {
  # Transpose before flattening to write cells in raster row order.
  forecast <- terra::rast(
    block_grid, vals = as.vector(t(fit$counts)) / capacity, names = scenario
  )
  metadata <- fit[c("pressure", "sweeps", "target", "achieved", "reached")]
  metadata$J <- J
  metadata$absolute_error <- abs(fit$achieved - fit$target)
  metadata$excluded_valid_pixels <- excluded_pixels

  # Convert each scalar separately so paste() never deparses named values.
  values <- vapply(metadata, as.character, character(1L))
  terra::metags(forecast, layer = 1L) <- paste(names(metadata), values, sep = "=")

  if (!fit$reached) {
    warning(sprintf(
      "[%s] Target density %.12g was missed. The closest achieved density was %.12g.",
      scenario, fit$target, fit$achieved
    ), call. = FALSE)
  }
  forecast
}

# Validate input values and count nonmissing pixels in bounded chunks.
count_valid_cells <- function(x, allow_missing) {
  rows <- nrow(x)
  rows_per_read <- max(1, 1e6 %/% ncol(x))
  allowed <- if (allow_missing) c(0, 1, NA_real_, NaN) else 0:1
  valid <- 0
  terra::readStart(x)
  on.exit(terra::readStop(x))
  for (row in seq.int(1, rows, by = rows_per_read)) {
    cells <- terra::readValues(x, row, min(rows_per_read, rows - row + 1))
    if (!all(cells %in% allowed)) {
      message <- if (allow_missing) {
        "`x` must contain only 0, 1, or missing values."
      } else {
        "`x` must contain only 0 and 1, with no missing cells."
      }
      stop(message, call. = FALSE)
    }
    valid <- valid + if (allow_missing) sum(!is.na(cells)) else length(cells)
  }
  valid
}
