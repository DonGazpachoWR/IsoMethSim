# Sum the rows of a vector or matrix by group

Sum the rows of a vector or matrix by group

## Usage

``` r
group_sums(values, code, n_groups)
```

## Arguments

- values:

  `numeric` or `matrix`. Values, one row per unit.

- code:

  `integer`. Group (1 to `n_groups`) of every unit.

- n_groups:

  `integer(1)`. Number of groups.

## Value

`matrix`. One row per group, in group order, with the columns of
`values`; groups without units get zeros.
