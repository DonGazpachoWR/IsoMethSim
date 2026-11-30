# Evaluate code with its own random stream

Seeds the generator from the seed of the experiment and a stream number,
evaluates the code and restores the previous state of the generator.
Each component of a model (truth, dispersions, library factors...) gets
its own stream, so that scenarios with the same seed share the parts
they have in common and switching an option on does not change the draws
of the other components.

## Usage

``` r
with_stream(seed, stream, code)
```

## Arguments

- seed:

  `numeric(1)`. Seed of the experiment.

- stream:

  `numeric(1)`. Stream of the component, 1 to 999.

- code:

  Expression to evaluate.

## Value

The value of `code`.
