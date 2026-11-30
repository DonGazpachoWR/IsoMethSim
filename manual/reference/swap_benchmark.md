# Build a semisimulated transcript dataset as satuRn's benchmark.

Body of satuRn's getBenchmark_data, kept in the order of its random
draws so that a seed gives the same dataset as satuRn and as tappAS 2
(wp18k_gtex_sets.R).

## Usage

``` r
swap_benchmark(counts, tx2gene, n_per_group, seed, frac_genes)
```

## Arguments

- counts:

  `matrix` (numeric). Transcripts x samples.

- tx2gene:

  `data.frame`. `isoform_id` and `gene_id`.

- n_per_group:

  `numeric(1)`. Samples per group.

- seed:

  `numeric(1)`. Seed of the dataset.

- frac_genes:

  `numeric(1)`. Share of the genes with swapped transcripts.

## Value

`list`. `data` (`matrix`, swapped counts), `design` (`data.frame`,
`sample_id`, `condition`) and `metaInfo` (`data.frame`, `TXNAME`,
`GENEID`, `txSwapped`, `nrSamplesPerCondition`), as in satuRn.
