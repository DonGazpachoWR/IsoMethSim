# Add the donor or block effects of a design to the proportions

Every transcript gets a normal effect per donor (paired) or block on its
log proportion, shared by the samples of the donor or block, and the
proportions of every gene are rescaled to sum to 1 (logistic normal).
The logit of a minor isoform thus moves by about the standard deviation
of the effect. Blocks also get a log-normal depth factor.

## Usage

``` r
unit_effects(props, code, simulation)
```

## Arguments

- props:

  `matrix` (numeric). Proportions, transcripts x samples.

- code:

  `integer`. Gene of every transcript.

- simulation:

  `CountSimulation`. Paired or in blocks.

## Value

`list`. `props` (`matrix`), `effect` (`matrix`, transcripts x donors or
blocks) and `depth` (`numeric`, factor of every sample).
