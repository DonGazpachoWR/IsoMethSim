# IsoMethSim 0.99.0

* Semi-simulation: `semisim_swap()` (satuRn transcript swapping,
  identical to satuRn and tappAS 2 for the same seed; `frac_genes = 0`
  gives a null), `semisim_shift()` (methylation shifts that keep
  coverage), `semisim_thin()` (binomial thinning) and `pseudobulk()`.
* Parametric simulators with the MOSim simulator steps
  (`initializeData()`, `simulateCounts()`, `postSimulation()`):
  `sim_iso_usage()`, `sim_pseudobulk()` and `sim_methyl_counts()`,
  ported from the tappAS 2 WP08, WP12 and WP18p generators.
* `fit_usage_reference()` and `fit_methyl_reference()` fit the
  simulators to real data by simulated moments.
* Export to the tappAS 2 benchmark formats: `write_benchmark()`,
  `write_usage_dataset()` and `write_methylation_dataset()`.
* Seeded functions restore the random stream of the session on exit.
