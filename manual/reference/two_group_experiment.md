# Define a two-group experiment

Define a two-group experiment

## Usage

``` r
two_group_experiment(n_per_group, seed, groups = c("A", "B"))
```

## Arguments

- n_per_group:

  `numeric(1)`. Samples (or donors) per group.

- seed:

  `numeric(1)`. Seed of the experiment.

- groups:

  `character(2)`. Labels of the groups; samples are named `<group>_<i>`.

## Value

`CountSimulation`.

## Examples

``` r
two_group_experiment(3, seed = 1)
#> An object of class "CountSimulation"
#> Slot "design":
#>   sample_id group
#> 1       A_1     A
#> 2       A_2     A
#> 3       A_3     A
#> 4       B_1     B
#> 5       B_2     B
#> 6       B_3     B
#> 
#> Slot "seed":
#> [1] 1
#> 
#> Slot "type":
#> [1] "two_group"
#> 
#> Slot "effects":
#> list()
#> 
```
