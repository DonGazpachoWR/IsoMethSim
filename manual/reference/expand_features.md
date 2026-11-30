# Copy the reference feature incidence

Copy the reference feature incidence

## Usage

``` r
expand_features(features, replicas)
```

## Arguments

- features:

  `data.frame`. `feature`, `gene`, `cat`, `tx`.

- replicas:

  `numeric(1)`. Number of copies.

## Value

`data.frame`. The incidence with `_r<k>` appended to the feature, gene
and transcript names, as expand_reference.
