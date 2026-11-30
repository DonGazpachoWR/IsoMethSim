# Draw Dirichlet proportions within every gene and column

Draw Dirichlet proportions within every gene and column

## Usage

``` r
dirichlet_by_gene(alpha, code, n_genes)
```

## Arguments

- alpha:

  `matrix` (numeric). Concentrations, transcripts x columns.

- code:

  `integer`. Gene of every transcript.

- n_genes:

  `integer(1)`. Number of genes.

## Value

`matrix`. Proportions of the same shape, summing to 1 within every gene
and column.
