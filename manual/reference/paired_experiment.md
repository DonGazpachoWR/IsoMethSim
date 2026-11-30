# Define a paired experiment

Every donor (or individual) is measured in all the conditions, as
tissues or cell types of the same donor. The simulators add to the logit
of every unit a donor effect drawn from a normal distribution with
standard deviation `donor_sd` and shared by all the conditions of the
donor, as wp18pp_sim.py: logit pi_ij = mu_i + d_ij + tau_j. The units
that change take the level of the first condition in the first one and
the changed level in all the others.

## Usage

``` r
paired_experiment(n_donors, seed, conditions = c("A", "B"), donor_sd = 0.5)
```

## Arguments

- n_donors:

  `numeric(1)`. Number of donors, at least 2.

- seed:

  `numeric(1)`. Seed of the experiment.

- conditions:

  `character`. Labels of the T \>= 2 conditions; samples are named
  `<condition>_<donor number>`.

- donor_sd:

  `numeric(1)`. Standard deviation of the donor effect on the logit
  scale; 0.5 is the value of wp18pp_sim.py.

## Value

`CountSimulation`. Design with `sample_id`, `group` (the condition) and
`donor`, ordered by condition.

## Examples

``` r
paired_experiment(3, seed = 1, conditions = c("liver", "lung"))@design
#>   sample_id group donor
#> 1   liver_1 liver    D1
#> 2   liver_2 liver    D2
#> 3   liver_3 liver    D3
#> 4    lung_1  lung    D1
#> 5    lung_2  lung    D2
#> 6    lung_3  lung    D3
```
