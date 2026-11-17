# countsim 0.0.0.9000

* `semisim_swap()`: satuRn transcript swapping on a single population,
  identical to satuRn and tappAS 2 (wp18k) for the same seed;
  `frac_genes = 0` gives a null dataset.
* `semisim_shift()`: read-converting shifts of binary units (methylation)
  that keep coverage.
* `semisim_thin()`: binomial thinning for differential expression.
* `pseudobulk()`: sums cells by donor, dense or sparse.
* `write_benchmark()`: export to the plain-table format of the tappAS 2
  benchmarks, byte-identical to wp18e_export_saturn.R.
