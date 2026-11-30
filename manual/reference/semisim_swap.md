# Semi-simulate differential transcript usage by swapping transcripts.

The procedure of satuRn (Gilis et al. 2021) on a single population:
draws `2 n_per_group` samples, keeps the transcripts that pass a lenient
[`edgeR::filterByExpr`](https://rdrr.io/pkg/edgeR/man/filterByExpr.html)
and belong to genes with two or more kept transcripts, and, in
`frac_genes` of those genes, permutes the counts of 2 to about a third
of the transcripts in the samples of group `b`. Gene totals do not
change, so library sizes and gene expression stay those of the real
samples. With the same seed the dataset is identical to satuRn's and to
that of tappAS 2 (wp18k_gtex_sets.R). `frac_genes = 0` gives a null
dataset with the same filter.

## Usage

``` r
semisim_swap(counts, tx2gene, n_per_group, seed, frac_genes = 0.15)
```

## Arguments

- counts:

  `matrix` (numeric). Transcript counts of one population, transcripts x
  samples, with row and column names.

- tx2gene:

  `data.frame`. Columns `isoform_id` and `gene_id`, one row per
  transcript of `counts` at least.

- n_per_group:

  `numeric(1)`. Samples per group.

- seed:

  `numeric(1)`. Seed of the dataset.

- frac_genes:

  `numeric(1)`. Share of the kept genes with swapped transcripts,
  between 0 and 1. Default 0.15, as satuRn.

## Value

`SummarizedExperiment`. Assay `counts`; `colData` with `condition`;
`rowData` with `gene_id`, `tx_swapped` and `gene_modified` (any
transcript of the gene swapped); `metadata` with the method, the seed
and the parameters.

## Examples

``` r
set.seed(1)
counts <- matrix(rnbinom(600 * 12, mu = 50, size = 10), nrow = 600,
                 dimnames = list(sprintf("t%d", 1:600),
                                 sprintf("s%d", 1:12)))
tx2gene <- data.frame(isoform_id = rownames(counts),
                      gene_id = sprintf("g%d", rep(1:200, each = 3)))
dataset <- semisim_swap(counts, tx2gene, n_per_group = 4, seed = 1)
table(SummarizedExperiment::rowData(dataset)$tx_swapped)
#> 
#> FALSE  TRUE 
#>   540    60 
```
