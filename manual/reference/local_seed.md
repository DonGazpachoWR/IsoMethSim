# Seed the generator until the calling function returns

Sets the seed and registers, in the calling function, the restoration of
the previous state of the generator on exit, so that a seeded simulation
does not change the random stream of the session.

## Usage

``` r
local_seed(seed, env = parent.frame())
```

## Arguments

- seed:

  `numeric(1)`. Seed.

- env:

  `environment`. Frame whose exit restores the state.

## Value

`logical(1)`. `TRUE`, invisibly.
