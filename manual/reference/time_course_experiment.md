# Define a time course

Replicates at every time point. The times are scaled to `scaled_time` in
-1 to 1 (-1 at the first time, 1 at the last); the units that change
follow logit pi(t) = logit pi_0 + b1 s + b2 s^2, with s the scaled time,
\|b1\| uniform on `slope` and \|b2\| uniform on `curve`. The simulators
store b1 and b2 in the truth.

## Usage

``` r
time_course_experiment(
  times,
  n_per_time,
  seed,
  slope = c(0.5, 1.5),
  curve = c(0, 1)
)
```

## Arguments

- times:

  `numeric`. At least three distinct time points.

- n_per_time:

  `numeric(1)`. Replicates per time point.

- seed:

  `numeric(1)`. Seed of the experiment.

- slope:

  `numeric(2)`. Range of the absolute linear coefficient on the logit
  scale (change from the centre to the last time).

- curve:

  `numeric(2)`. Range of the absolute quadratic coefficient on the logit
  scale.

## Value

`CountSimulation`. Design with `sample_id`, `group` (`t<time>`), `time`
and `scaled_time`.

## Examples

``` r
time_course_experiment(c(0, 6, 12, 24), 2, seed = 1)@design
#>   sample_id group time scaled_time
#> 1      t0_1    t0    0        -1.0
#> 2      t0_2    t0    0        -1.0
#> 3      t6_1    t6    6        -0.5
#> 4      t6_2    t6    6        -0.5
#> 5     t12_1   t12   12         0.0
#> 6     t12_2   t12   12         0.0
#> 7     t24_1   t24   24         1.0
#> 8     t24_2   t24   24         1.0
```
