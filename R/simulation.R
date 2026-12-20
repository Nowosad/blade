# Estimate the reference pressure and adjacent occupancy costs from the starting grid.
infer_costs <- function(counts, capacity) {
  k <- 0:capacity
  # Add a half-count to keep the log weights finite for unobserved occupancies.
  histogram <- tabulate(counts + 1L, nbins = length(k)) + 0.5
  # Divide by the binomial number of cell arrangements at each occupancy on the log scale.
  log_weights <- log(histogram) - lchoose(capacity, k)
  # Choose the reference so the fitted preference is equal at empty and full occupancy.
  reference <- (log_weights[1L] - log_weights[length(k)]) / capacity
  # Histogram normalization adds a constant that cancels in the adjacent differences.
  edge_cost <- -diff(log_weights) - reference
  # Pad each lookup so both use count + 1 as the index.
  # The padded entries correspond to moves with zero probability.
  list(reference = reference, up = c(edge_cost, 0), down = c(0, edge_cost))
}

# Sum the four edge-neighbor densities on a complete grid with a zero border.
neighbor_sum <- function(density) {
  rows <- seq_len(nrow(density))
  cols <- seq_len(ncol(density))
  padded <- matrix(0, nrow(density) + 2L, ncol(density) + 2L)
  padded[rows + 1L, cols + 1L] <- density

  # Keep matrix dimensions even for a one-row or one-column grid.
  padded[rows, cols + 1L, drop = FALSE] +
    padded[rows + 2L, cols + 1L, drop = FALSE] +
    padded[rows + 1L, cols, drop = FALSE] +
    padded[rows + 1L, cols + 2L, drop = FALSE]
}

# Precompute four neighbor indices for each retained block in a masked grid.
masked_neighborhood <- function(shape, active) {
  rows <- shape[1L]
  stride <- rows + 2
  # Convert column-major indices to the grid padded by one cell on each side.
  centers <- active + stride + 1 + 2 * ((active - 1) %/% rows)
  # The first entry in the density vector represents the border and excluded blocks.
  lookup <- rep.int(1L, stride * (shape[2L] + 2))
  lookup[centers] <- seq.int(2, length(active) + 1)
  list(
    north = lookup[centers - 1], south = lookup[centers + 1],
    west = lookup[centers - stride], east = lookup[centers + stride]
  )
}

# Simulate one trial through the first target crossing or the sweep limit.
run_pressure <- function(counts, capacity, target, J, pressure, costs, max_sweeps,
                         neighborhood = NULL) {
  spatial <- J != 0
  n_blocks <- length(counts)
  total_cells <- n_blocks * capacity
  achieved <- sum(counts) / total_cells
  direction <- sign(target - achieved)
  # A double can count past R's 32-bit integer limit.
  sweeps <- 0
  # With independent blocks, cache rates by count when the table is small relative to the run.
  cache_rates <- !spatial && length(costs$up) <= n_blocks / 4 * max_sweeps
  if (cache_rates) {
    density <- (0:capacity) / capacity
    up_by_count <- (1 - density) * (1 / (1 + exp(pressure + costs$up)))
    move_by_count <- up_by_count + density * (1 / (1 + exp(-pressure - costs$down)))
  }

  while (sweeps < max_sweeps && direction * (target - achieved) > 0) {
    index <- counts + 1L
    if (cache_rates) {
      p_up <- up_by_count[index]
      p_move <- move_by_count[index]
    } else {
      density <- counts / capacity
      field <- if (!spatial) {
        pressure
      } else if (is.null(neighborhood)) {
        pressure - J * neighbor_sum(density)
      } else {
        density_with_border <- c(0, density)
        neighbors <- density_with_border[neighborhood$north] +
          density_with_border[neighborhood$south] +
          density_with_border[neighborhood$west] +
          density_with_border[neighborhood$east]
        pressure - J * neighbors
      }
      p_up <- (1 - density) * (1 / (1 + exp(field + costs$up[index])))
      p_down <- density * (1 / (1 + exp(-field - costs$down[index])))
      p_move <- p_up + p_down
    }
    # One draw per block selects up, down, or stay. Apply all moves together.
    draw <- stats::runif(n_blocks)
    move_up <- draw < p_up
    move_down <- !move_up & draw < p_move
    counts <- counts + move_up - move_down
    sweeps <- sweeps + 1
    achieved <- sum(counts) / total_cells
  }

  list(
    counts = counts, pressure = pressure, sweeps = sweeps, target = target,
    achieved = achieved, reached = direction * (achieved - target) >= 0
  )
}
