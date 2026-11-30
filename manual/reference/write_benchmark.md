# Write a transcript dataset in the tappAS 2 benchmark format.

Writes the three tables that the tappAS 2 benchmark scripts read
(wp18e_export_saturn.R): `counts.tsv.gz` (transcript and one column per
sample), `design.tsv` (sample, condition) and `meta.tsv.gz` (transcript,
gene, gene_modified as 0/1). The files are the same as those of the
original exporter for the same dataset.

## Usage

``` r
write_benchmark(dataset, out_dir)
```

## Arguments

- dataset:

  `SummarizedExperiment`. Assay `counts`, `colData` with `condition` and
  `rowData` with `gene_id` and `gene_modified` (as from
  [`semisim_swap()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/semisim_swap.md)).

- out_dir:

  `character(1)`. Output folder, created if missing.

## Value

`integer(1)`. Number of transcripts written.

## Examples

``` r
set.seed(1)
counts <- matrix(rnbinom(600 * 12, mu = 50, size = 10), nrow = 600,
                 dimnames = list(sprintf("t%d", 1:600),
                                 sprintf("s%d", 1:12)))
tx2gene <- data.frame(isoform_id = rownames(counts),
                      gene_id = sprintf("g%d", rep(1:200, each = 3)))
dataset <- semisim_swap(counts, tx2gene, n_per_group = 4, seed = 1)
write_benchmark(dataset, file.path(tempdir(), "swap"))
#> [1] 600
```
