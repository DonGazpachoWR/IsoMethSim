# Run a simulator from truth to dataset

Calls
[`initializeData()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/initializeData.md),
[`simulateCounts()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/simulateCounts.md)
and
[`postSimulation()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/postSimulation.md)
in turn, with the seed of the experiment set before the first step. The
random stream of the session is restored afterwards.

## Usage

``` r
run_simulation(simulator, simulation)
```

## Arguments

- simulator:

  `CountSimulator`.

- simulation:

  `CountSimulation`.

## Value

`SummarizedExperiment`. Output of postSimulation.

## Examples

``` r
dataset <- run_simulation(sim_methyl_counts(n_units = 2000),
                          two_group_experiment(3, seed = 1))
dataset
#> class: SummarizedExperiment 
#> dim: 1572 6 
#> metadata(5): method seed params dup call_error
#> assays(2): methylated coverage
#> rownames(1572): cpg000000 cpg000001 ... cpg001998 cpg001999
#> rowData names(7): dmc mu_a ... position cluster
#> colnames(6): A_1 A_2 ... B_2 B_3
#> colData names(1): group
```
