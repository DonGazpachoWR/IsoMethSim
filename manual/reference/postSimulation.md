# Filter the simulated units and build the dataset

Filter the simulated units and build the dataset

## Usage

``` r
postSimulation(object, simulation)
```

## Arguments

- object:

  `CountSimulator`. With truth and counts.

- simulation:

  `CountSimulation`.

## Value

`SummarizedExperiment`. Counts with the truth in `rowData`, the design
in `colData` and the remaining truth in `metadata`.

## Examples

``` r
simulator <- sim_methyl_counts(n_units = 500)
simulation <- two_group_experiment(2, seed = 1)
set.seed(1)
simulator <- initializeData(simulator, simulation)
simulator <- simulateCounts(simulator, simulation)
postSimulation(simulator, simulation)
#> class: SummarizedExperiment 
#> dim: 402 4 
#> metadata(5): method seed params dup call_error
#> assays(2): methylated coverage
#> rownames(402): cpg000000 cpg000001 ... cpg000497 cpg000498
#> rowData names(7): dmc mu_a ... position cluster
#> colnames(4): A_1 A_2 B_1 B_2
#> colData names(1): group
```
