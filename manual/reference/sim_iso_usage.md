# Create an isoform usage simulator

The default reference is the set of genes of the tappAS tutorial (mouse,
6 792 transcripts) with their functional features, as in the WP08
simulation of tappAS 2.

## Usage

``` r
sim_iso_usage(transcripts = NULL, features = NULL, ...)
```

## Arguments

- transcripts:

  `data.frame` or `NULL`. Reference transcripts with `tx`, `gene` and
  `mu`; `NULL` uses the tutorial.

- features:

  `data.frame` or `NULL`. Feature incidence with `feature`, `gene`,
  `cat` and `tx`; `NULL` uses the tutorial features when `transcripts`
  is also `NULL`, and none otherwise.

- ...:

  Parameters that replace those of
  [`iso_usage_defaults()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/iso_usage_defaults.md).

## Value

`SimIsoUsage`.

## Examples

``` r
tx <- read.delim(system.file("extdata", "tutorial_tx.tsv.gz",
                             package = "IsoMethSim"))
names(tx)[1] <- "tx"
tx <- tx[tx$gene %in% unique(tx$gene)[1:50], ]
dataset <- run_simulation(sim_iso_usage(tx, replicas = 1),
                          two_group_experiment(3, seed = 1))
head(S4Vectors::metadata(dataset)$genes)
#>               gene   dtu dtu_type de_fold
#> 1 0610037L13Rik_r0 FALSE     none     0.5
#> 2 1110004F10Rik_r0 FALSE     none     1.0
#> 3 1110051M20Rik_r0 FALSE     none     2.0
#> 4 1110057K04Rik_r0 FALSE     none     1.0
#> 5 1110059E24Rik_r0 FALSE     none     1.0
#> 6 1500004A13Rik_r0 FALSE     none     1.0
```
