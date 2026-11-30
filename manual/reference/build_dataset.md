# Build the SummarizedExperiment of a simulated dataset.

Build the SummarizedExperiment of a simulated dataset.

## Usage

``` r
build_dataset(assays, row_data, design, metadata)
```

## Arguments

- assays:

  `list`. Named matrices with the same dimensions and the same sample
  order as `design`.

- row_data:

  `data.frame`. One row per unit, the truth, with the unit names as row
  names.

- design:

  `data.frame`. One row per sample, with `sample_id` as first column.

- metadata:

  `list`. Method, seed and parameters.

## Value

`SummarizedExperiment`.
