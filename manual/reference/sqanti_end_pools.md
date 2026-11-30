# Pools of real 3' end metrics from a SQANTI3 classification

Reads the 3' end metrics of a SQANTI3 classification (version 5 or
later) as `pytappas` does and splits them, as the WP12 calibration of
tappAS 2 (wp12_pools.py), into true ends (full-splice matches) and
internal-priming artefacts (monoexonic genic intron models).

## Usage

``` r
sqanti_end_pools(classification)
```

## Arguments

- classification:

  `character(1)`. Path of the classification (tab-separated, may be
  gzipped).

## Value

`list`. `true` and `artefact`, two `data.frame`s with the isoforms as
row names and `perc_a` (A content downstream of the end, `NA` if
missing), `within_site` (`logical`), `site_distance` (distance to the
nearest PolyASite cluster, `NA` if none) and `motif` (`logical`).

## Examples

``` r
pools <- sqanti_end_pools(system.file(
  "extdata", "sqanti3_classification_sample.txt.gz",
  package = "IsoMethSim"
))
vapply(pools, nrow, integer(1))
#>     true artefact 
#>      250      100 
```
