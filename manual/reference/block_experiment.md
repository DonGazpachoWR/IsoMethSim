# Define a two-group experiment in blocks

Every block (batch, lane, centre) holds both groups. The simulators add
to the logit of every unit a block effect drawn from a normal
distribution with standard deviation `block_sd`, shared by the samples
of the block, and multiply the depth of the block by a log-normal factor
with log-scale standard deviation `depth_log_sd` (0, the default, leaves
the depth alone).

## Usage

``` r
block_experiment(
  n_per_group,
  n_blocks,
  seed,
  groups = c("A", "B"),
  block_sd = 0.3,
  depth_log_sd = 0
)
```

## Arguments

- n_per_group:

  `numeric(1)`. Samples per group in every block.

- n_blocks:

  `numeric(1)`. Number of blocks, at least 2.

- seed:

  `numeric(1)`. Seed of the experiment.

- groups:

  `character(2)`. Labels of the groups.

- block_sd:

  `numeric(1)`. Standard deviation of the block effect on the logit
  scale.

- depth_log_sd:

  `numeric(1)`. Log-scale standard deviation of the depth factor of
  every block.

## Value

`CountSimulation`. Design with `sample_id` (`<group>_b<block>_<i>`),
`group` and `block`, ordered by group.

## Examples

``` r
block_experiment(2, 3, seed = 1)@design
#>    sample_id group block
#> 1     A_b1_1     A    b1
#> 2     A_b1_2     A    b1
#> 3     A_b2_1     A    b2
#> 4     A_b2_2     A    b2
#> 5     A_b3_1     A    b3
#> 6     A_b3_2     A    b3
#> 7     B_b1_1     B    b1
#> 8     B_b1_2     B    b1
#> 9     B_b2_1     B    b2
#> 10    B_b2_2     B    b2
#> 11    B_b3_1     B    b3
#> 12    B_b3_2     B    b3
```
