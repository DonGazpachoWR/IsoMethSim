# Sum single-cell counts by donor.

Builds one pseudobulk sample per donor by summing the counts of its
cells, after leaving out the donors with fewer than `min_cells` cells.
Non-integer counts (e.g. Salmon estimates) are rounded after summing.

## Usage

``` r
pseudobulk(cell_counts, donor, min_cells = 1, cell_data = NULL)
```

## Arguments

- cell_counts:

  `matrix` or `Matrix` (numeric). Features x cells, with row names.

- donor:

  `character` or `factor`. Donor of every cell, in the order of the
  columns.

- min_cells:

  `numeric(1)`. Minimum number of cells of a donor.

- cell_data:

  `data.frame` or `NULL`. Optional per-cell table in column order; the
  columns that are constant within every kept donor (e.g. condition) are
  carried to the donor samples.

## Value

`SummarizedExperiment`. Assay `counts` (features x donors); `colData`
with `n_cells` and the carried columns.

## Examples

``` r
cells <- matrix(rpois(40, 3), nrow = 4,
                dimnames = list(sprintf("t%d", 1:4), sprintf("c%d", 1:10)))
donors <- pseudobulk(cells, rep(c("d1", "d2"), each = 5))
SummarizedExperiment::assay(donors)
#>    d1 d2
#> t1 11 13
#> t2  8 10
#> t3 15 13
#> t4 21 15
```
