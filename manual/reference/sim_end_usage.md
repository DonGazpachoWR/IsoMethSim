# Create a 3' end usage simulator

The default reference is the set of genes of the tappAS tutorial, as in
the WP12 calibration of tappAS 2, and the default pools come from the
small SQANTI3 classification in `extdata` (a subsample of the mouse
Iso-Seq classification of the calibration); for a calibration use pools
from a full classification. Only two-group experiments are supported.

## Usage

``` r
sim_end_usage(transcripts = NULL, pools = NULL, ...)
```

## Arguments

- transcripts:

  `data.frame` or `NULL`. Reference transcripts with `tx`, `gene` and
  `mu`; `NULL` uses the tutorial.

- pools:

  `list` or `NULL`. Output of
  [`sqanti_end_pools()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/sqanti_end_pools.md);
  `NULL` uses the `extdata` classification.

- ...:

  Parameters that replace those of
  [`end_usage_defaults()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/end_usage_defaults.md).

## Value

`SimEndUsage`.

## Examples

``` r
tx <- read.delim(system.file("extdata", "tutorial_tx.tsv.gz",
                             package = "IsoMethSim"))
names(tx)[1] <- "tx"
tx <- tx[tx$gene %in% unique(tx$gene)[1:50], ]
dataset <- run_simulation(
  sim_end_usage(tx, replicas = 1, artefacts = "shifted"),
  two_group_experiment(3, seed = 1)
)
table(SummarizedExperiment::rowData(dataset)$is_artefact)
#> 
#> FALSE  TRUE 
#>   136    15 
```
