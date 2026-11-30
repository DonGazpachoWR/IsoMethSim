# Weight of the changed state in every sample

Two groups and blocks: 0 in the first group and 1 in the second. Paired:
0 in the first condition and 1 in the others. Time course: (s + 1) / 2,
from 0 at the first time to 1 at the last. The simulators raise the
expression fold changes to this weight.

## Usage

``` r
changed_weight(simulation)
```

## Arguments

- simulation:

  `CountSimulation`.

## Value

`numeric`. One weight per sample, in design order.
