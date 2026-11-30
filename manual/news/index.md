# Changelog

## IsoMethSim 0.99.1

- New designs for
  [`sim_iso_usage()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/sim_iso_usage.md)
  and
  [`sim_methyl_counts()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/sim_methyl_counts.md):
  [`paired_experiment()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/paired_experiment.md)
  (T \>= 2 conditions per donor, normal donor effect on the logit, as
  wp18pp_sim.py),
  [`time_course_experiment()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/time_course_experiment.md)
  (linear and quadratic trend of the logit over scaled time, with the
  coefficients in the truth) and
  [`block_experiment()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/block_experiment.md)
  (normal block effect on the logit crossed with the groups and an
  optional depth factor per block). `CountSimulation` gains the slots
  `type` and `effects`. With the same seed, two-group datasets are
  identical to those of 0.99.0.
- [`sim_end_usage()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/sim_end_usage.md)
  (class `SimEndUsage`, extends `SimIsoUsage`): 3’ end usage with PAS
  clusters and internal-priming artefacts, ported from the tappAS 2 WP12
  APA calibration (wp12_apa_sim.py).
  [`sqanti_end_pools()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/sqanti_end_pools.md)
  builds the pools of real end metrics from any SQANTI3 classification;
  `extdata` has a 400-row sample.
- [`sim_methyl_counts()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/sim_methyl_counts.md)
  gains the `classes` profile (generic beta-binomial classes of
  wp18pp_sim.py: uniform levels, log-uniform depth, rounded totals) and
  the `levels` field of custom profiles.
- [`sim_pseudobulk()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/sim_pseudobulk.md)
  stops with a clear message on designs other than two groups.

## IsoMethSim 0.99.0

- Semi-simulation:
  [`semisim_swap()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/semisim_swap.md)
  (satuRn transcript swapping, identical to satuRn and tappAS 2 for the
  same seed; `frac_genes = 0` gives a null),
  [`semisim_shift()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/semisim_shift.md)
  (methylation shifts that keep coverage),
  [`semisim_thin()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/semisim_thin.md)
  (binomial thinning) and
  [`pseudobulk()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/pseudobulk.md).
- Parametric simulators with the MOSim simulator steps
  ([`initializeData()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/initializeData.md),
  [`simulateCounts()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/simulateCounts.md),
  [`postSimulation()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/postSimulation.md)):
  [`sim_iso_usage()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/sim_iso_usage.md),
  [`sim_pseudobulk()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/sim_pseudobulk.md)
  and
  [`sim_methyl_counts()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/sim_methyl_counts.md),
  ported from the tappAS 2 WP08, WP12 and WP18p generators.
- [`fit_usage_reference()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/fit_usage_reference.md)
  and
  [`fit_methyl_reference()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/fit_methyl_reference.md)
  fit the simulators to real data by simulated moments.
- Export to the tappAS 2 benchmark formats:
  [`write_benchmark()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/write_benchmark.md),
  [`write_usage_dataset()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/write_usage_dataset.md)
  and
  [`write_methylation_dataset()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/write_methylation_dataset.md).
- Seeded functions restore the random stream of the session on exit.
