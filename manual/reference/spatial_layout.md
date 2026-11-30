# Positions and clusters of the CpGs along one chromosome

With `mixed`, dense clusters alternate with sparse stretches whose CpGs
are each a cluster of their own; otherwise all clusters are dense.

## Usage

``` r
spatial_layout(n_units, mixed)
```

## Arguments

- n_units:

  `numeric(1)`. Number of CpGs.

- mixed:

  `logical(1)`. Whether to alternate dense and sparse stretches.

## Value

`list`. `position` (bp, increasing) and `cluster` (from 0).
