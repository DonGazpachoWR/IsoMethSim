# Default parameters of SimIsoUsage

The values of wp08_sim.py 1.3.

## Usage

``` r
iso_usage_defaults()
```

## Value

`list`. Named parameters: `replicas` (copies of the reference genes),
`depth` (scale of the reference means), `dtu_fraction`, `de_fraction`
(shares of genes with DTU and with a two-fold expression change),
`dispersion` (`"var"`: log-normal between genes, or `"const"`),
`phi_mean`, `phi_log_sd`, `lib_log_sd`, `gene_log_sd` (log-scale sd of
the library sizes and of the per-sample gene scale), `lib_range` (extra
log-uniform library factor, or `NULL`), `overdispersion` (`"bb"`,
`"flat"` or `"mix"`), `flat_phi_scale`, `mix_flat_share`, `hetero`
(share of carriers of individual usage changes, or `NULL`),
`het_gene_share`, `ambiguity` (`logical`), `amb_beta`,
`amb_inflation_median`, `amb_inflation_log_sd`, `n_boot`, `min_mean` and
`min_tx` (expression filter).

## Examples

``` r
str(iso_usage_defaults())
#> List of 22
#>  $ replicas            : num 4
#>  $ depth               : num 0.05
#>  $ dtu_fraction        : num 0.15
#>  $ de_fraction         : num 0.2
#>  $ dispersion          : chr "var"
#>  $ phi_mean            : num 0.05
#>  $ phi_log_sd          : num 1
#>  $ lib_log_sd          : num 0.25
#>  $ gene_log_sd         : num 0.2
#>  $ lib_range           : NULL
#>  $ overdispersion      : chr "bb"
#>  $ flat_phi_scale      : num 0.2
#>  $ mix_flat_share      : num 0.5
#>  $ hetero              : NULL
#>  $ het_gene_share      : num 0.3
#>  $ ambiguity           : logi FALSE
#>  $ amb_beta            : num [1:2] 1 3
#>  $ amb_inflation_median: num 8
#>  $ amb_inflation_log_sd: num 0.5
#>  $ n_boot              : num 20
#>  $ min_mean            : num 1
#>  $ min_tx              : num 2
```
