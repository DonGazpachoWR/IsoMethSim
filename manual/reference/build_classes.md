# Group the features of the kept isoforms in equivalence classes

Two features of a gene are equivalent when they are carried by the same
kept isoforms or by complementary sets, since both give the same test.
Each class is stored with its canonical set, the one that does not
contain the first kept isoform of the gene.

## Usage

``` r
build_classes(kept, feats)
```

## Arguments

- kept:

  `data.frame`. Kept transcripts with `tx`, `gene`, `p1` and `p2`.

- feats:

  `data.frame`. Feature incidence (`feature`, `gene`, `cat`, `tx`).

## Value

`list`. `features` (one row per testable feature: `feature`, `gene`,
`cat`, `class`, `flip`, `delta_u`), `classes` (`class`, `gene`,
`delta_u`) and `class_inc` (`class`, `tx`).
