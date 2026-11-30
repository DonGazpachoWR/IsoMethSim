# Add one internal-priming end to a share of the genes

The artefact of a gene has mean counts equal to the gene total times its
share (beta) times the priming rate of the sample (log-normal,
`artefact_fold` times higher in group B when shifted), with
gamma-Poisson noise; it lies `artefact_offset` nt upstream of the
proximal cluster.

## Usage

``` r
end_artefacts(counts, tx, layout, params, in_b)
```

## Arguments

- counts:

  `matrix`. Transcript counts, transcripts x samples.

- tx:

  `data.frame`. Transcripts with `gene` and `tx`.

- layout:

  `data.frame`. From end_layout.

- params:

  `list`. Simulator parameters.

- in_b:

  `logical`. Whether every sample is in group B.

## Value

`list`. `counts` (`matrix`, artefacts x samples), `layout` (`data.frame`
with `gene`, `strand`, `cluster` = -1, `offset` and `proximal_pos`,
artefact names as row names) and `rate` (priming rate of every sample).
