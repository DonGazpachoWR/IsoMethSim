# Settings of one simulated experiment

Holds the experimental design and the seed shared by the simulators, as
the `MOSimulation` object of MOSim.

## Value

An object of class `CountSimulation`, made with
[`two_group_experiment()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/two_group_experiment.md),
[`paired_experiment()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/paired_experiment.md),
[`time_course_experiment()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/time_course_experiment.md)
or
[`block_experiment()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/block_experiment.md).

## Slots

- `design`:

  `data.frame`. One row per sample: `sample_id`, `group` (group,
  condition or time point) and, depending on the type, `donor`, `block`,
  `time` and `scaled_time`.

- `seed`:

  `numeric`. Seed of the experiment.

- `type`:

  `character`. `"two_group"`, `"paired"`, `"time_course"` or `"blocks"`.

- `effects`:

  `list`. Sizes of the design effects on the logit scale (empty for two
  groups).

## Examples

``` r
two_group_experiment(2, seed = 1)@design
#>   sample_id group
#> 1       A_1     A
#> 2       A_2     A
#> 3       B_1     B
#> 4       B_2     B
```
