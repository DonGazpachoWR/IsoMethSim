# Draw the filter metrics of every end from the pools

Draw the filter metrics of every end from the pools

## Usage

``` r
draw_end_metrics(is_artefact, pools)
```

## Arguments

- is_artefact:

  `logical`. Whether every end is an artefact.

- pools:

  `list`. `true` and `artefact` pools.

## Value

`data.frame`. One row of the matching pool per end, drawn with
replacement, with the columns of the pools.
