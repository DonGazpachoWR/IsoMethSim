# Method of moments estimate of rho per CpG

With p the pooled level, the beta-binomial gives
`E[(p_s - p)^2 m_s / (p (1 - p))] = 1 + (m_s - 1) rho`, so rho is the
mean excess of that ratio over the mean coverage minus one. The estimate
is not bounded and can be negative.

## Usage

``` r
moment_rho(y, m, p_bar)
```

## Arguments

- y, m:

  `matrix`. Methylated and total reads, CpGs x samples.

- p_bar:

  `numeric`. Pooled level of every CpG.

## Value

`numeric`. rho estimate of every CpG.
