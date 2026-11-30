# Simulator of 3' end usage

Simulator of 3' end usage

## Usage

``` r
# S4 method for class 'SimEndUsage'
initializeData(object, simulation)

# S4 method for class 'SimEndUsage'
simulateCounts(object, simulation)

# S4 method for class 'SimEndUsage'
postSimulation(object, simulation)
```

## Arguments

- object:

  `SimEndUsage`.

- simulation:

  `CountSimulation`. Two groups, A first.

## Value

An object of class `SimEndUsage`, made with
[`sim_end_usage()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/sim_end_usage.md).

## Methods (by generic)

- `initializeData(SimEndUsage)`: Draw the isoform truth (as
  SimIsoUsage), the PAS layout and the true APA of every gene.

- `simulateCounts(SimEndUsage)`: Draw the isoform counts (as
  SimIsoUsage) and the internal-priming artefacts.

- `postSimulation(SimEndUsage)`: Build the isoform dataset (as
  SimIsoUsage), add the artefact ends of the genes kept and the end
  positions and filter metrics of every end.

## Slots

- `pools`:

  `list`. `true` and `artefact` pools of end metrics, from
  [`sqanti_end_pools()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/sqanti_end_pools.md).

## Examples

``` r
methods::getClass("SimEndUsage")
#> Class "SimEndUsage" [package "IsoMethSim"]
#> 
#> Slots:
#>                                                                               
#> Name:        pools transcripts    features        name      params       truth
#> Class:        list  data.frame  data.frame   character        list        list
#>                   
#> Name:     sim_data
#> Class:        list
#> 
#> Extends: 
#> Class "SimIsoUsage", directly
#> Class "CountSimulator", by class "SimIsoUsage", distance 2
```
