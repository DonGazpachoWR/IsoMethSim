# Create a methylation simulator

Create a methylation simulator

## Usage

``` r
sim_methyl_counts(...)
```

## Arguments

- ...:

  Parameters that replace those of
  [`methyl_defaults()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/methyl_defaults.md).

## Value

`SimMethylCounts`.

## Examples

``` r
dataset <- run_simulation(sim_methyl_counts(n_units = 2000),
                          two_group_experiment(3, seed = 1))
mean(SummarizedExperiment::rowData(dataset)$dmc)
#> [1] 0.1036896
```
