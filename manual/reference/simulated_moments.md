# Fit a log-normal by simulated moments

Searches a coarse grid of log-mean and log-sd, then a fine grid around
its best pair, for the pair whose simulated per-unit estimates have the
quantiles closest (sum of squares) to the observed ones. The same random
draws are used for every pair (common random numbers), so the search is
smooth.

## Usage

``` r
simulated_moments(observed, simulate_estimates, n_units)
```

## Arguments

- observed:

  `numeric`. Per-unit estimates of the real data.

- simulate_estimates:

  `function`. Takes the per-unit true values and returns the per-unit
  estimates of simulated data.

- n_units:

  `numeric(1)`. Number of units of the simulation.

## Value

`numeric(2)`. Fitted `log_mean` and `log_sd`.
