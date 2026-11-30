# Draw per-sample proportions with individual usage changes

A share `het_gene_share` of the null genes with an eligible isoform is
affected; each sample carries the change of an affected gene with
probability `hetero`, in all groups alike, so the genes stay null.

## Usage

``` r
assign_heterogeneity(tx, base, params)
```

## Arguments

- tx:

  `data.frame`. From assign_dtu.

- base:

  `matrix` (numeric). Proportions of every sample without heterogeneity,
  transcripts x samples.

- params:

  `list`. Simulator parameters.

## Value

`list`. `props` (`matrix`, transcripts x samples) and `affected`
(`logical`, per transcript).
