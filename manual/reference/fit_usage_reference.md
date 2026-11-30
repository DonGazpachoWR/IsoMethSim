# Fit the isoform usage simulator to real transcript counts

Estimates the transcript means at the depth of the data (counts per
library scaled to the mean library), the spread of the library sizes and
the log-normal distribution of the gene dispersion of
[SimIsoUsage](https://dongazpachowr.github.io/IsoMethSim/manual/reference/SimIsoUsage-class.md),
by simulated moments on the median moment dispersion of the transcripts
of every gene. The samples should come from one condition, so that the
dispersion is biological and not a group effect. The result plugs into
[`sim_iso_usage()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/sim_iso_usage.md).

## Usage

``` r
fit_usage_reference(counts, tx2gene, min_mean = 1)
```

## Arguments

- counts:

  `matrix` (numeric). Transcript counts, transcripts x samples, with row
  names; at least 3 samples.

- tx2gene:

  `data.frame`. Columns `isoform_id` and `gene_id`.

- min_mean:

  `numeric(1)`. Minimum mean count of a transcript to enter the
  reference.

## Value

`list`. `transcripts` (`data.frame`: `tx`, `gene`, `mu`) and `params`
(`replicas`, `depth`, `phi_mean`, `phi_log_sd`, `lib_log_sd`), to use as
`do.call(sim_iso_usage, c(list(fit$transcripts), fit$params))`.

## Examples

``` r
set.seed(1)
counts <- matrix(rnbinom(600 * 12, mu = 50, size = 10), nrow = 600,
                 dimnames = list(sprintf("t%d", 1:600),
                                 sprintf("s%d", 1:12)))
tx2gene <- data.frame(isoform_id = rownames(counts),
                      gene_id = sprintf("g%d", rep(1:200, each = 3)))
# \donttest{
fit <- fit_usage_reference(counts, tx2gene)
fit$params
#> $replicas
#> [1] 1
#> 
#> $depth
#> [1] 1
#> 
#> $phi_mean
#> [1] 0.04096653
#> 
#> $phi_log_sd
#> [1] 0.1
#> 
#> $lib_log_sd
#> [1] 0.01195648
#> 
# }
```
