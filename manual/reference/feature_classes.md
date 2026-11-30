# Equivalence classes of a non-empty feature incidence

Equivalence classes of a non-empty feature incidence

## Usage

``` r
feature_classes(kept, feats)
```

## Arguments

- kept:

  `data.frame`. Kept transcripts with `tx`, `gene`, `p1` and `p2`.

- feats:

  `data.frame`. Feature incidence of the kept transcripts, with at least
  one row.

## Value

`list`. As
[`build_classes()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/build_classes.md).
