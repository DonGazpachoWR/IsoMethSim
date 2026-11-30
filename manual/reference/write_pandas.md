# Write a table as pandas does, with the first column as index

Logical columns are written as `True` and `False`, as pandas, so that
the tappAS 2 readers parse them.

## Usage

``` r
write_pandas(table, path)
```

## Arguments

- table:

  `data.frame`. Table to write.

- path:

  `character(1)`. Output file; `.gz` is compressed.

## Value

`logical(1)`. `TRUE` once written.
