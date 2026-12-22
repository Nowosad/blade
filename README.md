

<!-- Edit README.qmd and run `quarto render README.qmd` to regenerate README.md. -->

# blade

**blade** is an experimental R package for simulating where a land-cover class might expand or contract.
You supply a binary raster and the fraction of the region the class should cover.
`blade()` returns a coarser raster showing the simulated fraction in each block.

## Installation

Install the development version from GitHub with [pak](https://pak.r-lib.org/).

``` r
# install.packages("pak")
pak::pak("nowosad/blade")
```

## Example

What might the landscape look like if non-forest cover reached 54% of the region?
The example map covers part of Brazil and uses `1` for non-forest and `0` for forest.

``` r
library(blade)
library(terra)

path <- system.file("raster", "site2-1985.tif", package = "blade")
initial <- rast(path)

set.seed(1)
forecast <- blade(initial, blocks = 20, target_fraction = 0.54, J = 0.1)
global(forecast, "mean")
#>            mean
#> J_0.1 0.5400063
```

The simulated share is within 0.001 percentage points of the target.
Each output cell represents a 20 × 20 block of input cells.
A positive `J` favors expansion near blocks where the class is already common.

``` r
before <- aggregate(initial, 20, "mean")
panel(c(before, forecast),
      main = c("1985", "Simulated with a 54% target"),
      nc = 2, axes = FALSE, range = c(0, 1),
      col = hcl.colors(30, "YlOrBr", rev = TRUE))
```

![Non-forest cover by block, from 0 (light) to 1 (dark).](man/figures/README-maps-1.png)

Learn [how blade works](vignettes/how-blade-works.qmd) with a 24-cell map.
