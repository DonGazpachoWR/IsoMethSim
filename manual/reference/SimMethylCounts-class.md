# Simulator of read-level methylation counts

Simulator of read-level methylation counts

## Usage

``` r
# S4 method for class 'SimMethylCounts'
initializeData(object, simulation)

# S4 method for class 'SimMethylCounts'
simulateCounts(object, simulation)

# S4 method for class 'SimMethylCounts'
postSimulation(object, simulation)
```

## Arguments

- object:

  `SimMethylCounts`.

- simulation:

  `CountSimulation`. Any design; with two groups or blocks, the second
  group is the changed one.

## Value

An object of class `SimMethylCounts`, made with
[`sim_methyl_counts()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/sim_methyl_counts.md).

## Methods (by generic)

- `initializeData(SimMethylCounts)`: Draw the layout, the levels of both
  groups and rho, and the design effects.

- `simulateCounts(SimMethylCounts)`: Draw the expected coverage, the
  biological variation, call errors and PCR duplicates, and the reads.

- `postSimulation(SimMethylCounts)`: Keep the CpGs with `min_coverage`
  in every sample and build the dataset.

## Examples

``` r
methods::getClass("SimMethylCounts")
#> Class "SimMethylCounts" [package "IsoMethSim"]
#> 
#> Slots:
#>                                               
#> Name:       name    params     truth  sim_data
#> Class: character      list      list      list
#> 
#> Extends: "CountSimulator"
```
