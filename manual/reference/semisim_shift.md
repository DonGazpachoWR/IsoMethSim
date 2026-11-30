# Semi-simulate differential methylation by shifting binary units.

Draws `2 n_per_group` samples of a single population and, in
`frac_units` of the units with coverage, moves the level of group `b`
towards 0.5 by a shift drawn from Uniform(`delta_min`, `delta_max`). The
shift converts reads, so coverage does not change: when the pooled level
of the unit is below 0.5, every unmethylated read of group `b` becomes
methylated with probability `q = delta / (1 - p)`; otherwise every
methylated read becomes unmethylated with probability `q = delta / p`
(`p` is the pooled level of the drawn samples, and `q` is capped at 1).
The biological variation between samples is that of the real data.

## Usage

``` r
semisim_shift(
  methylated,
  coverage,
  n_per_group,
  seed,
  frac_units = 0.1,
  delta_min = 0.1,
  delta_max = 0.3
)
```

## Arguments

- methylated:

  `matrix` (numeric). Methylated reads, units x samples, with row and
  column names.

- coverage:

  `matrix` (numeric). Total reads, same dimensions and names as
  `methylated`, never below it.

- n_per_group:

  `numeric(1)`. Samples per group.

- seed:

  `numeric(1)`. Seed of the dataset.

- frac_units:

  `numeric(1)`. Share of the units with coverage that change, between 0
  and 1.

- delta_min, delta_max:

  `numeric(1)`. Range of the absolute shift of the level, between 0 and
  1.

## Value

`SummarizedExperiment`. Assays `methylated` and `coverage`; `colData`
with `condition`; `rowData` with `level` (pooled level of the drawn
samples before the shift), `differential` and `shift` (signed target
shift of group `b`, 0 when not differential).

## Examples

``` r
dataset <- run_simulation(sim_methyl_counts(n_units = 2000),
                          two_group_experiment(3, seed = 1))
shifted <- semisim_shift(
  SummarizedExperiment::assay(dataset, "methylated"),
  SummarizedExperiment::assay(dataset, "coverage"), n_per_group = 2,
  seed = 1
)
sum(SummarizedExperiment::rowData(shifted)$differential)
#> [1] 157
```
