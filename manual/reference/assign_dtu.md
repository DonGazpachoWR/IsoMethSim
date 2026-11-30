# Draw the group-B proportions of the DTU genes

Half of the DTU genes swap the proportions of their two most used
isoforms; the other half multiply the odds of one random isoform
(proportion between 0.05 and 0.95) by 2 to 4 up or down.

## Usage

``` r
assign_dtu(tx, params)
```

## Arguments

- tx:

  `data.frame`. From expand_reference.

- params:

  `list`. Simulator parameters.

## Value

`data.frame`. tx with `prop2`, `dtu_type` (`none`, `swap`, `shift`) and
`de_fold`.
