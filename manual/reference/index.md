# Package index

## Run a simulation

A `CountSimulation` holds the design and the seed;
[`run_simulation()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/run_simulation.md)
calls the three simulator steps in turn.

- [`run_simulation()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/run_simulation.md)
  : Run a simulator from truth to dataset
- [`CountSimulation-class`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/CountSimulation-class.md)
  : Settings of one simulated experiment
- [`CountSimulator-class`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/CountSimulator-class.md)
  : Virtual parent of the count simulators
- [`initializeData()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/initializeData.md)
  : Draw the ground truth of a simulator
- [`simulateCounts()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/simulateCounts.md)
  : Draw the counts of a simulator
- [`postSimulation()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/postSimulation.md)
  : Filter the simulated units and build the dataset

## Experimental designs

- [`two_group_experiment()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/two_group_experiment.md)
  : Define a two-group experiment
- [`paired_experiment()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/paired_experiment.md)
  : Define a paired experiment
- [`time_course_experiment()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/time_course_experiment.md)
  : Define a time course
- [`block_experiment()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/block_experiment.md)
  : Define a two-group experiment in blocks

## Parametric simulators

- [`sim_iso_usage()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/sim_iso_usage.md)
  : Create an isoform usage simulator
- [`iso_usage_defaults()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/iso_usage_defaults.md)
  : Default parameters of SimIsoUsage
- [`initializeData(`*`<SimIsoUsage>`*`)`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/SimIsoUsage-class.md)
  [`simulateCounts(`*`<SimIsoUsage>`*`)`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/SimIsoUsage-class.md)
  [`postSimulation(`*`<SimIsoUsage>`*`)`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/SimIsoUsage-class.md)
  : Simulator of isoform and feature usage
- [`sim_end_usage()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/sim_end_usage.md)
  : Create a 3' end usage simulator
- [`end_usage_defaults()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/end_usage_defaults.md)
  : Default parameters of SimEndUsage
- [`initializeData(`*`<SimEndUsage>`*`)`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/SimEndUsage-class.md)
  [`simulateCounts(`*`<SimEndUsage>`*`)`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/SimEndUsage-class.md)
  [`postSimulation(`*`<SimEndUsage>`*`)`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/SimEndUsage-class.md)
  : Simulator of 3' end usage
- [`sqanti_end_pools()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/sqanti_end_pools.md)
  : Pools of real 3' end metrics from a SQANTI3 classification
- [`sim_pseudobulk()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/sim_pseudobulk.md)
  : Create a single-cell simulator with donors
- [`pseudobulk_defaults()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/pseudobulk_defaults.md)
  : Default parameters of SimPseudobulk
- [`initializeData(`*`<SimPseudobulk>`*`)`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/SimPseudobulk-class.md)
  [`simulateCounts(`*`<SimPseudobulk>`*`)`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/SimPseudobulk-class.md)
  [`postSimulation(`*`<SimPseudobulk>`*`)`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/SimPseudobulk-class.md)
  : Simulator of single cells nested in donors
- [`sim_methyl_counts()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/sim_methyl_counts.md)
  : Create a methylation simulator
- [`methyl_defaults()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/methyl_defaults.md)
  : Default parameters of SimMethylCounts
- [`initializeData(`*`<SimMethylCounts>`*`)`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/SimMethylCounts-class.md)
  [`simulateCounts(`*`<SimMethylCounts>`*`)`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/SimMethylCounts-class.md)
  [`postSimulation(`*`<SimMethylCounts>`*`)`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/SimMethylCounts-class.md)
  : Simulator of read-level methylation counts

## Semi-simulation of real data

- [`semisim_swap()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/semisim_swap.md)
  : Semi-simulate differential transcript usage by swapping transcripts.
- [`semisim_shift()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/semisim_shift.md)
  : Semi-simulate differential methylation by shifting binary units.
- [`semisim_thin()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/semisim_thin.md)
  : Semi-simulate differential expression by binomial thinning.
- [`pseudobulk()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/pseudobulk.md)
  : Sum single-cell counts by donor.

## Fitting to a real dataset

- [`fit_usage_reference()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/fit_usage_reference.md)
  : Fit the isoform usage simulator to real transcript counts
- [`fit_methyl_reference()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/fit_methyl_reference.md)
  : Fit the methylation simulator to real read-level counts

## Export to benchmark formats

- [`write_benchmark()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/write_benchmark.md)
  : Write a transcript dataset in the tappAS 2 benchmark format.
- [`write_usage_dataset()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/write_usage_dataset.md)
  : Write an isoform usage dataset in the WP08 format of tappAS 2
- [`write_methylation_dataset()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/write_methylation_dataset.md)
  : Write a methylation dataset in the WP18p format of tappAS 2
