# Draw the time trends of the changing genes of a time course

The genes chosen for DTU by assign_dtu change over time instead: one
isoform per gene (proportion between 0.05 and 0.95) has logit logit p +
b1 s + b2 s^2 relative to the rest of its gene, at the scaled time s,
and the other isoforms are rescaled; the proportion at s = 0 is that of
the reference.

## Usage

``` r
time_course_props(tx, simulation)
```

## Arguments

- tx:

  `data.frame`. From assign_dtu.

- simulation:

  `CountSimulation`. A time course.

## Value

`list`. `tx` with `prop` and `prop2` at the first and last time, `slope`
and `curve` (b1 and b2, 0 for the other isoforms) and `dtu_type`
`"time"` for the changing genes, and `props` (`matrix`, transcripts x
samples).
