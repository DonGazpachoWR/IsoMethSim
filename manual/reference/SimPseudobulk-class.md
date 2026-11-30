# Simulator of single cells nested in donors

Simulator of single cells nested in donors

## Usage

``` r
# S4 method for class 'SimPseudobulk'
initializeData(object, simulation)

# S4 method for class 'SimPseudobulk'
simulateCounts(object, simulation)

# S4 method for class 'SimPseudobulk'
postSimulation(object, simulation)
```

## Arguments

- object:

  `SimPseudobulk`.

- simulation:

  `CountSimulation`. Two groups of donors, A first.

## Value

An object of class `SimPseudobulk`, made with
[`sim_pseudobulk()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/sim_pseudobulk.md).

## Methods (by generic)

- `initializeData(SimPseudobulk)`: Copy the reference and draw the DTU
  genes and the between-donor dispersion of every gene.

- `simulateCounts(SimPseudobulk)`: Draw the donor proportions and scales
  and the cell counts.

- `postSimulation(SimPseudobulk)`: Build the cell-level dataset with the
  truth. Sum the cells by donor with
  [`pseudobulk()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/pseudobulk.md);
  after filtering isoforms, the truth of a gene is whether its
  renormalised proportions `prop_a` and `prop_b` still differ.

## Slots

- `transcripts`:

  `data.frame`. Reference transcripts: `tx`, `gene` and `mu`.

## Examples

``` r
methods::getClass("SimPseudobulk")
#> Class "SimPseudobulk" [package "IsoMethSim"]
#> 
#> Slots:
#>                                                                   
#> Name:  transcripts        name      params       truth    sim_data
#> Class:  data.frame   character        list        list        list
#> 
#> Extends: "CountSimulator"
```
