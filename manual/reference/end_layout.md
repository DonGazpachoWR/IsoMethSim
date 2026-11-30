# Draw the PAS clusters and the 3' end of every isoform

A gene with I isoforms gets K = min(max_clusters, 1 + Binomial(I - 1,
new_cluster_prob)) clusters; K random isoforms open one cluster each and
the others join a random cluster. Consecutive clusters are `cluster_gap`
apart and every end lies within `end_jitter` nt of its cluster.

## Usage

``` r
end_layout(tx, params)
```

## Arguments

- tx:

  `data.frame`. Transcripts with `gene`.

- params:

  `list`. Simulator parameters.

## Value

`data.frame`. One row per transcript: `strand`, `cluster` (0 =
proximal), `offset` (oriented position of the end relative to the
proximal cluster) and `proximal_pos`; attribute `n_clusters` per gene,
in the order of the sorted genes.
