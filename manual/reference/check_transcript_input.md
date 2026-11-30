# Check a count matrix and its transcript-to-gene table.

Check a count matrix and its transcript-to-gene table.

## Usage

``` r
check_transcript_input(counts, tx2gene)
```

## Arguments

- counts:

  `matrix` (numeric). Transcripts x samples, with row and column names.

- tx2gene:

  `data.frame`. Columns `isoform_id` and `gene_id`.

## Value

`logical(1)`. `TRUE` when the inputs are valid.
