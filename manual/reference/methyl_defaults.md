# Default parameters of SimMethylCounts

Default parameters of SimMethylCounts

## Usage

``` r
methyl_defaults()
```

## Value

`list`. `regime` (`"bb"`, `"bbconst"`, `"flat"` or `"mix"`), `profile`
(`"rrbs"`, `"wgbs"`, `"lr"`, `"classes"` or a list with `median`,
`log_sd`, `lib`, `cv` and optionally `error`, as from
[`fit_methyl_reference()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/fit_methyl_reference.md);
or with `depth_range`, `sample_log_sd` and `noise_log_sd` as
`"classes"`; any profile may add `levels`, a range of uniform levels
that replaces the bimodal mixture. The classes profile, with
`log_rho_sd = 0`, is the generator of wp18pp_sim.py), `log_rho_mean` and
`log_rho_sd` (log-normal rho of the bb and mix regimes), `spatial`
(`"none"`, `"region"`, `"dmr"`, `"soft"` or `"mixed"`), `n_units` (CpGs
before the filter), `dmc_share` (share of differentially methylated
CpGs; 0 gives a null dataset), `delta_range` (range of the shift towards
the centre) and `min_coverage` (coverage a CpG needs in every sample to
be kept).

## Examples

``` r
str(methyl_defaults())
#> List of 9
#>  $ regime      : chr "bb"
#>  $ profile     : chr "rrbs"
#>  $ log_rho_mean: num -3.39
#>  $ log_rho_sd  : num 1.08
#>  $ spatial     : chr "none"
#>  $ n_units     : num 50000
#>  $ dmc_share   : num 0.1
#>  $ delta_range : num [1:2] 0.1 0.3
#>  $ min_coverage: num 5
```
