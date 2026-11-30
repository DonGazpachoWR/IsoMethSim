# Draw log-normal values with a given mean

Draw log-normal values with a given mean

## Usage

``` r
rlnorm_mean(n, mean, log_sd)
```

## Arguments

- n:

  `numeric(1)`. Number of values.

- mean:

  `numeric(1)`. Mean of the values.

- log_sd:

  `numeric(1)`. Standard deviation on the log scale; 0 gives `mean` for
  every value.

## Value

`numeric`. `n` values with expectation `mean`.
