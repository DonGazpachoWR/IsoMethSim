# Estimate the quantification overdispersion as edgeR catchSalmon

Estimate the quantification overdispersion as edgeR catchSalmon

## Usage

``` r
catch_overdispersion(boot)
```

## Arguments

- boot:

  `array`. Bootstrap counts, transcripts x samples x replicates.

## Value

`numeric`. Overdispersion of every transcript, at least 1, moderated
with a prior of 3 degrees of freedom.
