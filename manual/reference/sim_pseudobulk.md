# Create a single-cell simulator with donors

Create a single-cell simulator with donors

## Usage

``` r
sim_pseudobulk(transcripts = NULL, ...)
```

## Arguments

- transcripts:

  `data.frame` or `NULL`. Reference transcripts with `tx`, `gene` and
  `mu`; `NULL` uses the tappAS tutorial.

- ...:

  Parameters that replace those of
  [`pseudobulk_defaults()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/pseudobulk_defaults.md).

## Value

`SimPseudobulk`.

## Examples

``` r
tx <- read.delim(system.file("extdata", "tutorial_tx.tsv.gz",
                             package = "IsoMethSim"))
names(tx)[1] <- "tx"
tx <- tx[tx$gene %in% unique(tx$gene)[1:50], ]
cells <- run_simulation(sim_pseudobulk(tx, mean_cells = 20),
                        two_group_experiment(2, seed = 1))
dim(cells)
#> [1] 272  87
```
