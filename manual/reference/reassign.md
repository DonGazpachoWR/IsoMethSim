# Reassign the ambiguous reads of every gene with Dirichlet noise

The expected assignment equals the true share of each isoform, so the
noise adds variance but no bias; with A ambiguous reads in a gene the
concentration A / (c - 1) inflates their variance by about c.

## Usage

``` r
reassign(unique, ambiguous, code, n_genes, inflation)
```

## Arguments

- unique, ambiguous:

  `matrix`. Uniquely assigned reads and ambiguous reads by true origin,
  transcripts x samples.

- code:

  `integer`. Gene of every transcript.

- n_genes:

  `integer(1)`. Number of genes.

- inflation:

  `numeric`. Variance inflation of every gene (\> 1).

## Value

`matrix`. Estimated counts (not rounded).
