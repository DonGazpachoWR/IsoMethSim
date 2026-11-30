# Draw two groups of samples as satuRn's getBenchmark_data.

Draws `2 n_per_group` sample names at random and labels them `a` and `b`
alternately, in the order drawn, before sorting by label. Since the draw
is random, this is a random balanced split. The alternation reproduces
the recycling of a two-element condition vector in the original satuRn
code, on which the bit-for-bit reproduction of its datasets depends.

## Usage

``` r
draw_two_groups(sample_names, n_per_group)
```

## Arguments

- sample_names:

  `character`. Names of the samples of the population.

- n_per_group:

  `numeric(1)`. Samples per group.

## Value

`data.frame`. `sample_id` and `condition` (`a` or `b`), sorted by
condition.
