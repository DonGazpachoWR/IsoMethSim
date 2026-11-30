# Intra-class correlation of every CpG

Intra-class correlation of every CpG

## Usage

``` r
methyl_rho(params, n_units, cluster = NULL)
```

## Arguments

- params:

  `list`. Simulator parameters (regime and log rho).

- n_units:

  `numeric(1)`. Number of CpGs.

- cluster:

  `numeric` or `NULL`. Cluster of every CpG when log rho is partly
  shared by the cluster; `NULL` for independent CpGs.

## Value

`numeric`. rho of every CpG (0 in the flat regime).
