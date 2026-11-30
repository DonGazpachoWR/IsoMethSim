# Odds shift of one isoform per gene with rescaling of the others

Odds shift of one isoform per gene with rescaling of the others

## Usage

``` r
shift_odds(prop, code, target, fold, n_genes)
```

## Arguments

- prop:

  `numeric`. Proportions of the transcripts.

- code:

  `integer`. Gene of every transcript.

- target:

  `logical`. Isoform whose odds change (one per gene at most).

- fold:

  `numeric`. Odds factor of every transcript.

- n_genes:

  `integer(1)`. Number of genes.

## Value

`numeric`. New proportions: the target takes `fold p / (1 - p + fold p)`
and the other isoforms of its gene are rescaled to sum to 1; genes
without a target are unchanged.
