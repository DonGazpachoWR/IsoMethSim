# Default parameters of SimPseudobulk

The values of wp12_pseudobulk_sim.py 1.0, which give the median gene
about 0.5 reads per cell.

## Usage

``` r
pseudobulk_defaults()
```

## Value

`list`. Named parameters: `replicas`, `dtu_fraction` (as in
[`iso_usage_defaults()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/iso_usage_defaults.md)),
`cell_depth` (scale from the reference means to reads per cell),
`mean_cells` and `min_cells` (cells per donor, Poisson with a floor),
`cell_log_sd` and `donor_log_sd` (log-scale sd of the cell size factors
and of the donor scale), `rho_median` and `rho_log_sd` (between-donor
dispersion of the proportions, log-normal between genes) and
`cell_precision` (Dirichlet precision of the cell proportions around the
donor).

## Examples

``` r
str(pseudobulk_defaults())
#> List of 10
#>  $ replicas      : num 2
#>  $ dtu_fraction  : num 0.15
#>  $ cell_depth    : num 0.001
#>  $ mean_cells    : num 100
#>  $ min_cells     : num 20
#>  $ cell_log_sd   : num 0.5
#>  $ donor_log_sd  : num 0.3
#>  $ rho_median    : num 0.05
#>  $ rho_log_sd    : num 1
#>  $ cell_precision: num 20
```
