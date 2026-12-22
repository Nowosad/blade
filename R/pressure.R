# Fit one pressure per coupling using shared costs and the same starting grid.
fit_pressures <- function(counts, capacity, target, J, max_sweeps, tolerance = NULL) {
  grid <- counts
  # Compact masked grids for simulation and restore the excluded blocks on return.
  active <- if (anyNA(counts)) which(!is.na(counts))
  if (!is.null(active)) counts <- counts[active]
  if (length(counts) == 0) stop("`x` has no fully valid blocks.", call. = FALSE)

  # Snap to a whole cell count only within floating-point roundoff.
  total_cells <- length(counts) * capacity
  nearest <- round(target * total_cells) / total_cells
  roundoff <- min(4 * .Machine$double.eps * nearest, 0.5 / total_cells)
  if (abs(target - nearest) <= roundoff) target <- nearest

  initial <- sum(counts) / total_cells
  if (initial == target) {
    fit <- list(
      counts = grid, pressure = NA_real_, sweeps = 0, target = target,
      achieved = initial, reached = TRUE
    )
    return(rep(list(fit), length(J)))
  }

  costs <- infer_costs(counts, capacity)
  neighborhood <- if (!is.null(active) && any(J != 0)) {
    masked_neighborhood(dim(grid), active)
  }
  lapply(J, function(coupling) {
    simulate <- function(pressure) {
      run_pressure(counts, capacity, target, coupling, pressure, costs, max_sweeps,
                   neighborhood)
    }
    fit <- fit_pressure(simulate, costs$reference, target, coupling, tolerance)
    if (!is.null(active)) fit$counts <- replace(grid, active, fit$counts)
    fit
  })
}

# Allow for subtraction roundoff at either edge of a positive tolerance band.
within_tolerance <- function(achieved, target, tolerance) {
  if (is.null(tolerance) || tolerance == 0) return(achieved == target)
  roundoff <- 4 * .Machine$double.eps * max(achieved, target)
  abs(achieved - target) <= tolerance + roundoff
}

# Only midpoint trials can end the search early on a nonzero error.
fit_pressure <- function(simulate, reference, target, J, tolerance = NULL) {
  best <- NULL
  # Keep the best endpoint in case the target cannot be bracketed.
  evaluate <- function(pressure) {
    trial <- simulate(pressure)
    best <<- better_trial(best, trial, target)
    sign(trial$achieved - target)
  }

  # Double the width until the target is bracketed or the limit is reached.
  width <- 5 + abs(J)
  # Allow for four full neighbors in addition to the uncoupled limit of 35.
  max_width <- min(35 + 4 * abs(J), .Machine$double.xmax)
  repeat {
    lower <- reference - width
    upper <- reference + width
    lower_side <- evaluate(lower)
    upper_side <- evaluate(upper)
    if (lower_side == 0 || upper_side == 0) return(best)
    if (lower_side != upper_side) break
    if (width >= max_width) return(best)
    width <- min(2 * width, max_width)
  }

  # Bisect the bracket, replacing the endpoint on the midpoint's side of the target.
  for (step in seq_len(8L)) {
    midpoint <- lower / 2 + upper / 2
    trial <- simulate(midpoint)
    if (within_tolerance(trial$achieved, target, tolerance)) return(trial)
    if (sign(trial$achieved - target) == lower_side) {
      lower <- midpoint
    } else {
      upper <- midpoint
    }
  }
  trial
}

# Prefer trials that reached the target, then minimize the absolute density error.
better_trial <- function(best, trial, target) {
  if (is.null(best)) return(trial)
  if (trial$reached != best$reached) {
    return(if (trial$reached) trial else best)
  }
  if (abs(trial$achieved - target) < abs(best$achieved - target)) trial else best
}
