# Write an isoform usage dataset in the WP08 format of tappAS 2

Writes the files that the tappAS 2 usage benchmarks read (wp08_sim.py):
`counts.tsv.gz`, `tx.tsv.gz` (gene, p1, p2, od), `genes.tsv.gz` (dtu,
dtu_type, de_fold and, with heterogeneity, het), `features.tsv.gz`,
`classes.tsv.gz` and `class_inc.tsv.gz`.

## Usage

``` r
write_usage_dataset(dataset, out_dir)
```

## Arguments

- dataset:

  `SummarizedExperiment`. Output of a
  [SimIsoUsage](https://dongazpachowr.github.io/IsoMethSim/manual/reference/SimIsoUsage-class.md)
  simulation.

- out_dir:

  `character(1)`. Output folder, created if missing.

## Value

`integer(1)`. Number of transcripts written.

## Examples

``` r
tx <- read.delim(system.file("extdata", "tutorial_tx.tsv.gz",
                             package = "IsoMethSim"))
names(tx)[1] <- "tx"
tx <- tx[tx$gene %in% unique(tx$gene)[1:50], ]
dataset <- run_simulation(sim_iso_usage(tx, replicas = 1),
                          two_group_experiment(3, seed = 1))
write_usage_dataset(dataset, file.path(tempdir(), "usage"))
#> [1] 136
```
