# Virtual parent of the count simulators

Every simulator stores its parameters, the truth drawn by
[`initializeData()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/initializeData.md)
and the counts drawn by
[`simulateCounts()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/simulateCounts.md).

## Value

A virtual class; see
[SimIsoUsage](https://dongazpachowr.github.io/IsoMethSim/manual/reference/SimIsoUsage-class.md),
[SimPseudobulk](https://dongazpachowr.github.io/IsoMethSim/manual/reference/SimPseudobulk-class.md)
and
[SimMethylCounts](https://dongazpachowr.github.io/IsoMethSim/manual/reference/SimMethylCounts-class.md).

## Slots

- `name`:

  `character`. Data type.

- `params`:

  `list`. Parameters of the generative model.

- `truth`:

  `list`. Ground truth drawn by initializeData.

- `sim_data`:

  `list`. Simulated assays drawn by simulateCounts.

## Examples

``` r
methods::getClass("CountSimulator")
#> Virtual Class "CountSimulator" [package "IsoMethSim"]
#> 
#> Slots:
#>                                               
#> Name:       name    params     truth  sim_data
#> Class: character      list      list      list
#> 
#> Known Subclasses: 
#> Class "SimIsoUsage", directly
#> Class "SimMethylCounts", directly
#> Class "SimPseudobulk", directly
#> Class "SimEndUsage", by class "SimIsoUsage", distance 2
```
