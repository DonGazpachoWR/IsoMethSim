# IsoMethSim 0.99.1

* New designs for `sim_iso_usage()` and `sim_methyl_counts()`:
  `paired_experiment()` (T >= 2 conditions per donor, normal donor
  effect on the logit, as wp18pp_sim.py), `time_course_experiment()`
  (linear and quadratic trend of the logit over scaled time, with the
  coefficients in the truth) and `block_experiment()` (normal block
  effect on the logit crossed with the groups and an optional depth
  factor per block). `CountSimulation` gains the slots `type` and
  `effects`. With the same seed, two-group datasets are identical to
  those of 0.99.0.
* `sim_end_usage()` (class `SimEndUsage`, extends `SimIsoUsage`): 3' end
  usage with PAS clusters and internal-priming artefacts, ported from
  the tappAS 2 WP12 APA calibration (wp12_apa_sim.py).
  `sqanti_end_pools()` builds the pools of real end metrics from any
  SQANTI3 classification; `extdata` has a 400-row sample.
* `sim_methyl_counts()` gains the `classes` profile (generic
  beta-binomial classes of wp18pp_sim.py: uniform levels, log-uniform
  depth, rounded totals) and the `levels` field of custom profiles.
* `sim_pseudobulk()` stops with a clear message on designs other than
  two groups.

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
