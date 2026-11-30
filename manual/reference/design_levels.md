# Level of every CpG in every sample under a design

Paired and block designs add to the logit of the level of the group or
condition a normal effect per CpG and donor or block; blocks also get a
log-normal depth factor. A time course gives the changed CpGs the logit
trend b1 s + b2 s^2 around the level of the reference (s = 0), with b1
towards the centre and b2 of random sign. The levels are kept within the
bounds of the levels of group B, which also keeps the Gaussian copula of
the spatial layouts accurate.

## Usage

``` r
design_levels(levels, simulation)
```

## Arguments

- levels:

  `list`. `mu_a`, `mu_b` and `dmc`, from the levels functions.

- simulation:

  `CountSimulation`. Not of two groups.

## Value

`list`. `levels` (with, in a time course, `mu_a` and `mu_b` at the first
and last times and `slope` and `curve`), `level` (`matrix`, CpGs x
samples), `effect` (`matrix` or `NULL`) and `depth` (factor of every
sample).
