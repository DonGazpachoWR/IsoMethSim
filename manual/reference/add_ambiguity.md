# Add quantification ambiguity and estimate its overdispersion

Add quantification ambiguity and estimate its overdispersion

## Usage

``` r
add_ambiguity(counts, code, params, seed)
```

## Arguments

- counts:

  `matrix`. True counts, transcripts x samples.

- code:

  `integer`. Gene of every transcript.

- params:

  `list`. Simulator parameters.

- seed:

  `numeric(1)`. Seed of the experiment, for the stream of the ambiguity
  parameters.

## Value

`list`. `counts` (rounded estimates) and `od` (catchSalmon
overdispersion per transcript).
