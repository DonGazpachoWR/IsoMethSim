# Truth of the design effects of a dataset

Truth of the design effects of a dataset

## Usage

``` r
design_metadata(simulation, effect, keep, depth, ids)
```

## Arguments

- simulation:

  `CountSimulation`. Not of two groups.

- effect:

  `matrix` or `NULL`. Donor or block effect of every unit on the logit
  (or log proportion) scale, units x donors or blocks.

- keep:

  `logical`. Units kept by the filter.

- depth:

  `numeric`. Depth factor of every sample.

- ids:

  `character`. Names of all the units, before the filter.

## Value

`list`. `type`, `effects` (the sizes of the design), `unit_effects` (the
effects of the kept units, or `NULL`) and `depth`.
