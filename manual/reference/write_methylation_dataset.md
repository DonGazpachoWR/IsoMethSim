# Write a methylation dataset in the WP18p format of tappAS 2

Writes `meth.tsv.gz` (test, pos and `m_<sample>`, `y_<sample>` for every
sample), `design.tsv` (sample, group) and `truth.tsv.gz` (test, dmc,
mu_a, mu_b, rho, dmr), the files that the WP18p methods (wp18p_r.R)
read.

## Usage

``` r
write_methylation_dataset(dataset, out_dir)
```

## Arguments

- dataset:

  `SummarizedExperiment`. Output of a
  [SimMethylCounts](https://dongazpachowr.github.io/IsoMethSim/manual/reference/SimMethylCounts-class.md)
  simulation.

- out_dir:

  `character(1)`. Output folder, created if missing.

## Value

`integer(1)`. Number of CpGs written.

## Examples

``` r
dataset <- run_simulation(sim_methyl_counts(n_units = 2000),
                          two_group_experiment(3, seed = 1))
write_methylation_dataset(dataset, file.path(tempdir(), "meth"))
#> [1] 1572
```
