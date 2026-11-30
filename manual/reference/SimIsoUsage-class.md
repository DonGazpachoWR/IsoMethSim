# Simulator of isoform and feature usage

Simulator of isoform and feature usage

## Usage

``` r
# S4 method for class 'SimIsoUsage'
initializeData(object, simulation)

# S4 method for class 'SimIsoUsage'
simulateCounts(object, simulation)

# S4 method for class 'SimIsoUsage'
postSimulation(object, simulation)
```

## Arguments

- object:

  `SimIsoUsage`.

- simulation:

  `CountSimulation`. Any design; the groups, conditions or time points
  are taken in order of appearance.

## Value

An object of class `SimIsoUsage`, made with
[`sim_iso_usage()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/sim_iso_usage.md).

## Methods (by generic)

- `initializeData(SimIsoUsage)`: Copy the reference and draw DTU,
  differential expression, dispersions, library factors and
  heterogeneity.

- `simulateCounts(SimIsoUsage)`: Draw gamma-Poisson transcript counts
  and, if asked, quantification ambiguity.

- `postSimulation(SimIsoUsage)`: Filter lowly expressed transcripts,
  compute the kept proportions and the truth per gene, feature and
  class, and build the dataset.

## Slots

- `transcripts`:

  `data.frame`. Reference transcripts: `tx`, `gene` and `mu` (mean
  count).

- `features`:

  `data.frame`. Reference feature incidence: `feature`, `gene`, `cat`
  and `tx`.

## Examples

``` r
methods::getClass("SimIsoUsage")
#> Class "SimIsoUsage" [package "IsoMethSim"]
#> 
#> Slots:
#>                                                                               
#> Name:  transcripts    features        name      params       truth    sim_data
#> Class:  data.frame  data.frame   character        list        list        list
#> 
#> Extends: "CountSimulator"
#> 
#> Known Subclasses: "SimEndUsage"
```
