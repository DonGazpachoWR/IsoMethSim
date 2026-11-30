# Levels of both groups with clusters and DMRs

Every cluster draws a level from the bimodal mixture and its CpGs
scatter around it; DMRs are contiguous runs of randomly chosen clusters,
each with one shift towards the centre, until they hold `dmc_share` of
the CpGs.

## Usage

``` r
spatial_levels(cluster, params, soft)
```

## Arguments

- cluster:

  `numeric`. Cluster of every CpG (from 0).

- params:

  `list`. Simulator parameters.

- soft:

  `logical(1)`. Whether the DMRs are blurred (half-sine profile, a
  factor per CpG and unchanged CpGs).

## Value

`list`. `mu_a`, `mu_b`, `dmc` and `dmr` (DMR of every CpG, -1 outside).
