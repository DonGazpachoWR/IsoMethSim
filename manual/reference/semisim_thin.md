# Semi-simulate differential expression by binomial thinning.

Draws `2 n_per_group` samples of a single population and gives
`frac_genes` of the features a log2 fold change between the groups, with
absolute value from Uniform(`lfc_min`, `lfc_max`) and random sign.
Counts can only be thinned, so a positive change thins group `a` and a
negative one thins group `b`, each count becoming Binomial(count,
2^-\|lfc\|) (Gerard 2020, seqgendiff). Half the changes are positive on
average, so both groups lose about the same share of their libraries;
normalization still has to absorb it.

## Usage

``` r
semisim_thin(
  counts,
  n_per_group,
  seed,
  frac_genes = 0.1,
  lfc_min = 0.5,
  lfc_max = 2
)
```

## Arguments

- counts:

  `matrix` (numeric, whole numbers). Features x samples, with row and
  column names.

- n_per_group:

  `numeric(1)`. Samples per group.

- seed:

  `numeric(1)`. Seed of the dataset.

- frac_genes:

  `numeric(1)`. Share of features that change.

- lfc_min, lfc_max:

  `numeric(1)`. Range of the absolute log2 fold change, positive.

## Value

`SummarizedExperiment`. Assay `counts`; `colData` with `condition`;
`rowData` with `differential` and `lfc` (log2 fold change of `b` over
`a`, 0 when not differential).

## Examples

``` r
set.seed(1)
counts <- matrix(rnbinom(600 * 12, mu = 50, size = 10), nrow = 600,
                 dimnames = list(sprintf("t%d", 1:600),
                                 sprintf("s%d", 1:12)))
tx2gene <- data.frame(isoform_id = rownames(counts),
                      gene_id = sprintf("g%d", rep(1:200, each = 3)))
dataset <- semisim_thin(counts, n_per_group = 4, seed = 1)
summary(SummarizedExperiment::rowData(dataset)$lfc)
#>      Min.   1st Qu.    Median      Mean   3rd Qu.      Max. 
#> -1.977643  0.000000  0.000000  0.004021  0.000000  1.843168 
```
