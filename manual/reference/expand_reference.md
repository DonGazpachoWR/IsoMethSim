# Copy the reference genes and transcripts

Copy the reference genes and transcripts

## Usage

``` r
expand_reference(transcripts, replicas, depth)
```

## Arguments

- transcripts:

  `data.frame`. `tx`, `gene`, `mu`.

- replicas:

  `numeric(1)`. Number of copies.

- depth:

  `numeric(1)`. Scale of the means.

## Value

`data.frame`. `tx`, `gene`, `mu` and `prop` (share of the gene), with
the copy appended to the names as `_r<k>`.
