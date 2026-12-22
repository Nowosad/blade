library(blade)

input <- rbind(
  c(0, 0, 1, 0, 1, 1),
  c(0, 0, 0, 0, 0, 1),
  c(1, 0, 0, 0, 1, 0),
  c(1, 1, 0, 1, 1, 0)
)
x <- terra::rast(
  nrows = 4, ncols = 6, xmin = 1, xmax = 7, ymin = 2, ymax = 6,
  crs = "EPSG:3857", vals = as.vector(t(input))
)
expected <- rbind(c(0, 1, 3), c(3, 1, 2)) / 4
tags <- function(raster) {
  metadata <- terra::metags(raster, layer = 1L)
  setNames(metadata$value, metadata$name)
}

unchanged <- blade(x, blocks = 2L, target_fraction = mean(input), J = 0.1)
stopifnot(
  inherits(unchanged, "SpatRaster"),
  identical(names(unchanged), "J_0.1"),
  identical(terra::as.matrix(unchanged, wide = TRUE), expected),
  identical(terra::crs(unchanged), terra::crs(x)),
  identical(as.vector(terra::ext(unchanged)), as.vector(terra::ext(x))),
  all(terra::res(unchanged) == 2 * terra::res(x)),
  tags(unchanged)[["sweeps"]] == "0",
  tags(unchanged)[["absolute_error"]] == "0",
  tags(unchanged)[["reached"]] == "TRUE"
)

partial <- tryCatch(blade(x, 3L, 0.5, 0.1), error = conditionMessage)
stopifnot(grepl("1 extra rows and 0 extra columns", partial, fixed = TRUE))

set.seed(5)
increased <- blade(x, 2L, target_fraction = 0.55, J = 0.1, max_sweeps = 20L)
set.seed(5)
repeat_run <- blade(x, 2L, 0.55, 0.1, max_sweeps = 20L)
decreased <- blade(x, 2L, 0.30, 0, max_sweeps = 20L)
stopifnot(
  identical(terra::values(increased), terra::values(repeat_run)),
  identical(tags(increased), tags(repeat_run)),
  mean(terra::values(increased)) >= 0.55,
  mean(terra::values(decreased)) <= 0.30,
  isTRUE(all.equal(as.numeric(tags(decreased)[["absolute_error"]]),
                   0.30 - mean(terra::values(decreased)))),
  tags(increased)[["reached"]] == "TRUE",
  tags(decreased)[["reached"]] == "TRUE"
)

# The eighth midpoint wins even when an earlier midpoint was closer and crossed.
# With lower = -5 and upper = 5, the first seven midpoints replace the lower end.
simulate <- function(pressure) {
  achieved <- if (pressure < 4.95) 0.51 else 0.3
  list(pressure = pressure, achieved = achieved, reached = achieved >= 0.5)
}
last <- blade:::fit_pressure(simulate, reference = 0, target = 0.5, J = 0)
stopifnot(last$pressure == 5 - 10 / 256, last$achieved == 0.3, !last$reached)

early <- blade:::fit_pressure(simulate, 0, 0.5, 0, tolerance = 0.01)
stopifnot(early$pressure == 0, early$achieved == 0.51,
          identical(last, blade:::fit_pressure(simulate, 0, 0.5, 0, tolerance = 0)))

# An exact match at either an endpoint or a midpoint ends the search.
exact <- function(pressure) {
  list(pressure = pressure, achieved = 0.5 - pressure / 20, reached = pressure <= 0)
}
for (reference in c(-5, 0, 5)) {
  fit <- blade:::fit_pressure(exact, reference, target = 0.5, J = 0)
  stopifnot(fit$pressure == 0, fit$achieved == 0.5)
}

# Names on numeric inputs must not become part of the layer tags.
set.seed(5)
named_run <- blade(x, c(side = 2L), c(scenario = 0.55), c(weak = 0.1),
                   max_sweeps = c(limit = 20L))
stopifnot(
  identical(terra::values(named_run), terra::values(increased)),
  identical(tags(named_run), tags(increased))
)

# A second zero coupling must remain distinguishable from J = 0.1.
couplings <- c(0, 0, 0.1)
set.seed(8)
scenarios <- blade_scenarios(x, 2L, 0.55, couplings, max_sweeps = 20L)
scenario_seed <- .Random.seed
set.seed(8)
single <- lapply(couplings, function(J) blade(x, 2L, 0.55, J, max_sweeps = 20L))
stopifnot(
  identical(names(scenarios), c("J_0", "J_0_rep1", "J_0.1")),
  identical(vapply(unname(scenarios), names, ""), names(scenarios)),
  identical(lapply(unname(scenarios), terra::values, mat = FALSE),
            lapply(single, terra::values, mat = FALSE)),
  identical(lapply(unname(scenarios), tags), lapply(single, tags)),
  identical(.Random.seed, scenario_seed)
)

stopifnot(
  grepl("Assertion on 'J' failed: Must have length 1",
        tryCatch(blade(x, 2L, 0.55, couplings), error = conditionMessage), fixed = TRUE),
  grepl("Assertion on 'J' failed: Must have length >= 1",
        tryCatch(blade_scenarios(x, 2L, 0.55, numeric()), error = conditionMessage), fixed = TRUE)
)

# Reject classed numbers and arrays before their storage or dimensions affect a fit.
classed <- structure(1, class = "custom_numeric")
for (bad_number in list(classed, matrix(1))) {
  stopifnot(
    inherits(try(blade(x, bad_number, 0.5, 0), silent = TRUE), "try-error"),
    inherits(try(blade(x, 2L, bad_number, 0), silent = TRUE), "try-error"),
    inherits(try(blade(x, 2L, 0.5, bad_number), silent = TRUE), "try-error"),
    inherits(try(blade(x, 2L, 0.5, 0, max_sweeps = bad_number), silent = TRUE), "try-error"),
    inherits(try(blade_scenarios(x, 2L, 0.5, bad_number), silent = TRUE), "try-error")
  )
}

# Sweep limits are exact positive whole numbers and may exceed the integer type's range.
fractional_limit <- tryCatch(blade(x, 2L, mean(input), 0.1, max_sweeps = 1 + 1e-10),
                             error = conditionMessage)
large_limit <- blade(x, 2L, mean(input), 0.1, max_sweeps = 1e10)
too_large <- tryCatch(blade(x, 2L, mean(input), 0.1, max_sweeps = 2^53 + 2),
                      error = conditionMessage)
stopifnot(grepl("positive integer", fractional_limit, fixed = TRUE),
          grepl("2^53", too_large, fixed = TRUE),
          identical(tags(large_limit), tags(unchanged)))

# Exercise the counter with a large limit and a guaranteed first-sweep crossing.
one_step <- blade:::run_pressure(
  matrix(0), 1, 1, 0, -1000, blade:::infer_costs(matrix(0), 1), 1e10
)
stopifnot(identical(one_step$sweeps, 1),
          .Machine$integer.max + one_step$sweeps == 2^31)

expect_warnings <- function(expr, scenarios, pattern = "was missed") {
  messages <- character()
  result <- withCallingHandlers(expr, warning = function(w) {
    messages <<- c(messages, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  stopifnot(length(messages) == length(scenarios),
            all(startsWith(messages, paste0("[", scenarios, "] "))),
            all(grepl(pattern, messages, fixed = TRUE)))
  result
}

misses <- expect_warnings(
  blade_scenarios(x, 2L, 1, couplings, max_sweeps = 1L),
  c("J_0", "J_0_rep1", "J_0.1")
)
missed <- misses[[1L]]
missed_density <- terra::as.matrix(missed, wide = TRUE)
stopifnot(
  tags(missed)[["reached"]] == "FALSE",
  tags(missed)[["sweeps"]] == "1",
  isTRUE(all.equal(as.numeric(tags(missed)[["achieved"]]), mean(missed_density))),
  all(missed_density >= 0 & missed_density <= 1),
  all(abs(missed_density - expected) <= 1 / 4)
)

line <- matrix(c(0, 0.25, 1), nrow = 1L)
stopifnot(identical(blade:::neighbor_sum(line), matrix(c(0.25, 1, 0.25), nrow = 1L)))

# A mean derived from the fine grid should also match on a one-row block grid.
strip <- terra::rast(nrows = 3, ncols = 9, vals = c(rep(1, 5), rep(0, 22)))
strip_forecast <- blade(strip, 3L, 5 / 27, 0.1)
stopifnot(
  tags(strip_forecast)[["sweeps"]] == "0",
  identical(terra::as.matrix(strip_forecast, wide = TRUE), matrix(c(3, 2, 0) / 9, 1L))
)

# Equivalent fractions can differ by roundoff in either direction.
seed_before <- .Random.seed
for (target in 5 / 27 + c(-1, 1) * .Machine$double.eps / 4) {
  same_strip <- blade(strip, 3L, target, 0.1, max_sweeps = 10L)
  stopifnot(
    identical(terra::values(same_strip), terra::values(strip_forecast)),
    tags(same_strip)[["sweeps"]] == "0",
    tags(same_strip)[["reached"]] == "TRUE",
    identical(.Random.seed, seed_before)
  )
}
small_change <- expect_warnings(
  blade(strip, 3L, 5 / 27 + 1e-12, 0.1, max_sweeps = 10L), "J_0.1"
)
stopifnot(as.numeric(tags(small_change)[["sweeps"]]) > 0)

# Roundoff on either side of 1/4 must not trigger an extra sweep.
empty <- terra::rast(nrows = 2, ncols = 2, vals = 0)
set.seed(1)
up <- blade(empty, 2, 0.55 - 0.30, 0, max_sweeps = 20)
down <- blade(1 - empty, 2, 0.70 - 0.45, 0, max_sweeps = 20)
stopifnot(all(terra::values(up) == 0.25), all(terra::values(down) == 0.25))

# Strong coupling requires a wider pressure interval in both directions.
set.seed(1)
loss <- blade(terra::rast(x, vals = 1), 1, 0, 40, max_sweeps = 50)
gain <- blade(x, 2, 1, -40, max_sweeps = 50)
stopifnot(all(terra::values(loss) == 0), all(terra::values(gain) == 1))

# At the reference pressure with J = 0, adjacent states exchange equal flux.
costs <- blade:::infer_costs(matrix(c(0, 0, 1, 3, 3, 4), nrow = 2L), 4L)
histogram <- c(2, 1, 0, 2, 1) + 0.5
density <- (0:4) / 4
up_flux <- histogram * (1 - density) * plogis(-costs$reference - costs$up)
down_flux <- histogram * density * plogis(costs$reference + costs$down)
stopifnot(isTRUE(all.equal(up_flux[1:4], down_flux[2:5])))

# Rate lookups preserve the forecast and the draw order of seeded fits.
set.seed(917L, kind = "Mersenne-Twister")
# Three final midpoints miss the target despite earlier crossings.
fits <- expect_warnings(
  blade_scenarios(x, 1L, 0.56, c(0, 0.1, 2, -2), max_sweeps = 25L),
  c("J_0.1", "J_2", "J_-2")
)
fit_seed <- .Random.seed
cells <- vapply(fits, function(fit) paste0(terra::values(fit), collapse = ""), "")
sweeps <- vapply(fits, function(fit) as.integer(tags(fit)[["sweeps"]]), 0L)
set.seed(917L, kind = "Mersenne-Twister")
invisible(runif(16152L))
stopifnot(
  identical(unname(cells), c(
    "111101000000111100111110", "101100001011001110000100",
    "000000000000000000000000", "001000001101000101000001"
  )),
  identical(unname(sweeps), c(13L, 25L, 25L, 25L)),
  identical(.Random.seed, fit_seed)
)

# Ocean blocks and mixed coastal blocks are excluded from masked fits.
mask_values <- input
mask_values[1L, 3L] <- NA
mask_values[3:4, 5:6] <- NA
masked <- terra::writeRaster(
  terra::rast(x, vals = as.vector(t(mask_values))),
  tempfile(fileext = ".tif"), datatype = "INT1U"
)
expected_mask <- c(FALSE, TRUE, FALSE, FALSE, FALSE, TRUE)
set.seed(32)
batch <- blade_scenarios(masked, 2, 0.5, couplings, 20, "mask", tolerance = 1)
stopifnot(all(vapply(batch, function(m) tags(m)[["within_tolerance"]] == "TRUE", logical(1))))
set.seed(56L)
seed_before <- .Random.seed
same <- blade(masked, 2L, 7 / 16 + .Machine$double.eps / 4, 0.6, na_action = "mask", tolerance = 0)
same_values <- as.vector(terra::values(same))
stopifnot(
  terra::compareGeom(same, unchanged),
  identical(is.na(same_values), expected_mask),
  identical(same_values[!expected_mask], c(0, 3, 3, 1) / 4),
  tags(same)[["sweeps"]] == "0", tags(same)[["within_tolerance"]] == "TRUE",
  tags(same)[["excluded_valid_pixels"]] == "3",
  identical(.Random.seed, seed_before)
)

set.seed(56L)
masked_fits <- expect_warnings(
  blade_scenarios(masked, 2L, 0.61, c(0, 0.6), max_sweeps = 20L, na_action = "mask"),
  "J_0"
)
stopifnot(tags(masked_fits[[1]])[["reached"]] == "FALSE",
          tags(masked_fits[[2]])[["reached"]] == "TRUE")
for (fit in masked_fits) {
  cells <- as.vector(terra::values(fit))
  achieved <- mean(cells, na.rm = TRUE)
  stopifnot(
    identical(is.na(cells), expected_mask),
    identical(achieved >= 0.61, as.logical(tags(fit)[["reached"]])),
    isTRUE(all.equal(achieved, as.numeric(tags(fit)[["achieved"]]))),
    tags(fit)[["excluded_valid_pixels"]] == "3"
  )
}

invalid_mask <- mask_values
invalid_mask[1L, 4L] <- 0.5
bad <- terra::rast(x, vals = as.vector(t(invalid_mask)))
no_full_block <- terra::rast(nrows = 2L, ncols = 2L, vals = c(1, 0, NA, 1))
stopifnot(
  grepl("no missing cells", tryCatch(blade(masked, 2L, 0.61, 0), error = conditionMessage)),
  grepl("only 0, 1", tryCatch(blade(bad, 2L, 0.61, 0, na_action = "mask"),
                            error = conditionMessage)),
  grepl("no fully valid blocks",
        tryCatch(blade(no_full_block, 2L, 0.61, 0, na_action = "mask"), error = conditionMessage))
)

# Check both edges of the tolerance interval.
for (bad in list(-0.1, 1.1, NA_real_, NaN, Inf, "0", c(0, 1), matrix(0))) {
  stopifnot(inherits(try(blade(x, 2, 0.5, 1, tolerance = bad), silent = TRUE), "try-error"))
}
stopifnot(
  !("within_tolerance" %in% names(tags(unchanged))),
  !blade:::within_tolerance(11 / 24, 0.5, 1 / 24 - 1e-12),
  !blade:::within_tolerance(13 / 24, 0.5, 1 / 24 - 1e-12)
)

# One cell on either side is acceptable, even if the trial ran out of sweeps.
set.seed(96)
below <- blade(x, 2, 0.5, 1, max_sweeps = 20, tolerance = 1 / 24)
set.seed(3)
above <- blade(x, 2, 0.5, 1, max_sweeps = 20, tolerance = c(margin = 1 / 24))
set.seed(10)
contract <- blade(x, 2, 8 / 24, 1, max_sweeps = 20, tolerance = 1 / 24)
stopifnot(
  sum(terra::values(below)) * 4 == 11, tags(below)[["reached"]] == "FALSE",
  tags(below)[["sweeps"]] == "20", tags(below)[["within_tolerance"]] == "TRUE",
  sum(terra::values(above)) * 4 == 13, tags(above)[["within_tolerance"]] == "TRUE",
  sum(terra::values(contract)) * 4 == 7, tags(contract)[["within_tolerance"]] == "TRUE",
  isTRUE(all.equal(as.numeric(tags(above)[["tolerance"]]), 1 / 24))
)

# Zero tolerance keeps the same trial but flags even a small overshoot.
set.seed(5)
strict <- expect_warnings(blade(x, 2, 0.55, 0.1, 20, tolerance = 0),
                          "J_0.1", "exceeds tolerance 0 ")
stopifnot(identical(terra::values(strict), terra::values(increased)),
          tags(strict)[["reached"]] == "TRUE", tags(strict)[["within_tolerance"]] == "FALSE")
