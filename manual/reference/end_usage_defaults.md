# Default parameters of SimEndUsage

Those of
[`iso_usage_defaults()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/iso_usage_defaults.md)
with the settings of the WP12 calibration (variable dispersion, no
ambiguity and no expression filter, which is left to the APA analysis)
and the PAS layout and artefact parameters of wp12_apa_sim.py 1.0.

## Usage

``` r
end_usage_defaults()
```

## Value

`list`. The isoform usage parameters plus `artefacts` (`"balanced"`: the
priming rate only varies between samples, or `"shifted"`: it is
`artefact_fold` times higher in group B), `max_clusters` (PAS clusters
per gene, at most), `new_cluster_prob` (probability that an extra
isoform opens a new cluster), `cluster_gap` (range of the distance
between consecutive clusters, nt), `end_jitter` (largest distance of an
end to its cluster, nt), `artefact_fraction` (share of genes with an
internal-priming end), `artefact_beta` (beta shapes of its share of the
gene counts), `artefact_log_sd` (log-scale sd of the per-sample priming
rate), `artefact_fold`, `artefact_phi` (gamma-Poisson dispersion of the
artefact counts) and `artefact_offset` (range of its distance upstream
of the proximal cluster, nt).

## Examples

``` r
str(end_usage_defaults())
#> List of 33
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
#>  $ min_mean            : num 0
#>  $ min_tx              : num 1
#>  $ artefacts           : chr "balanced"
#>  $ max_clusters        : num 4
#>  $ new_cluster_prob    : num 0.5
#>  $ cluster_gap         : num [1:2] 150 2000
#>  $ end_jitter          : num 15
#>  $ artefact_fraction   : num 0.3
#>  $ artefact_beta       : num [1:2] 1 15
#>  $ artefact_log_sd     : num 0.2
#>  $ artefact_fold       : num 2
#>  $ artefact_phi        : num 0.05
#>  $ artefact_offset     : num [1:2] 300 3000
```
