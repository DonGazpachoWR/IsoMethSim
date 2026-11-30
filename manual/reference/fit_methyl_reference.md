# Fit the methylation simulator to real read-level counts

Estimates the coverage profile (median and log-sd of the CpG level,
range of the library factors and CV of the local noise beyond Poisson)
and the log-normal distribution of rho of the beta-binomial regimes, by
simulated moments on the moment estimates of rho of the CpGs with a
pooled level in (0.05, 0.95). The samples should come from one
condition.

## Usage

``` r
fit_methyl_reference(methylated, coverage, min_coverage = 5)
```

## Arguments

- methylated:

  `matrix` (numeric). Methylated reads, CpGs x samples.

- coverage:

  `matrix` (numeric). Total reads, same dimensions.

- min_coverage:

  `numeric(1)`. Coverage a CpG needs in every sample to enter the fit.

## Value

`list`. Parameters for
[`sim_methyl_counts()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/sim_methyl_counts.md):
`profile` (a list with `median`, `log_sd`, `lib`, `cv`), `log_rho_mean`
and `log_rho_sd`.

## Examples

``` r
dataset <- run_simulation(sim_methyl_counts(n_units = 2000),
                          two_group_experiment(3, seed = 1))
# \donttest{
fit <- fit_methyl_reference(
  SummarizedExperiment::assay(dataset, "methylated"),
  SummarizedExperiment::assay(dataset, "coverage")
)
fit$log_rho_mean
#> [1] -2.9
# }
```
