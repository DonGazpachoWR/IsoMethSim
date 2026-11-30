# IsoMethSim

[![Website](https://img.shields.io/badge/website-IsoMethSim-0a7f6f)](https://dongazpachowr.github.io/IsoMethSim/)
[![Version](https://img.shields.io/github/r-package/v/DonGazpachoWR/IsoMethSim)](https://github.com/DonGazpachoWR/IsoMethSim/blob/main/DESCRIPTION)
[![Manual](https://img.shields.io/badge/docs-manual-blue)](https://dongazpachowr.github.io/IsoMethSim/manual/)

Website, browser playground and reference manual:
<https://dongazpachowr.github.io/IsoMethSim/>

Count-level simulation and semi-simulation of sequencing experiments for
benchmarking differential analyses. **Work in progress, not usable
yet.**

## Scope

IsoMethSim generates count matrices and their ground truth, not reads.
It complements read simulators such as SQANTI-SIM, which target
transcript discovery, and regulatory-network simulators such as MOSim,
which work at the gene or region level.

All data types share one model: a set of binary units, `y` successes out
of `m` per sample, built from

- a **depth model** (unit level, library factor, local noise, PCR
  duplicates),
- a **biological variation model** (beta or Dirichlet with an
  intra-class correlation that is constant, log-normal or fitted to real
  data),
- an **experimental design** (two groups, time course, paired or
  blocked, cells nested in donors),
- a **signal** (isoform swaps, proportion shifts, individual-level
  heterogeneity) recorded as truth.

Simulators:

| Simulator | Units | Origin |
|----|----|----|
| Isoform usage (bulk) | isoform and feature classes within genes | tappAS 2 WP08 |
| 3’ end usage (APA) | PAS clusters, with internal-priming artefacts | tappAS 2 WP12 |
| Pseudobulk | cells nested in donors, summed per donor | tappAS 2 WP12 |
| Read-level methylation | CpGs, methylated reads over coverage | tappAS 2 WP18p |

The isoform usage and methylation simulators take four designs: two
groups
([`two_group_experiment()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/two_group_experiment.md)),
paired conditions with a donor effect on the logit
([`paired_experiment()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/paired_experiment.md)),
time courses with linear and quadratic logit trends
([`time_course_experiment()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/time_course_experiment.md))
and two groups in blocks with block effects and depth factors
([`block_experiment()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/block_experiment.md)).

The semi-simulation module adds known signal to a real count matrix
(transcript swapping as in satuRn, proportion shifts, binomial thinning)
or builds null datasets by random splits of a homogeneous population.
[`fit_usage_reference()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/fit_usage_reference.md)
and
[`fit_methyl_reference()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/fit_methyl_reference.md)
estimate the simulator parameters from a real dataset.

## Quick start

``` r
library(IsoMethSim)
dataset <- run_simulation(sim_methyl_counts(regime = "bb", profile = "lr"),
                          two_group_experiment(6, seed = 1))
```

See the vignette for the other simulators, semi-simulation and fitting.

## Validation

- [`semisim_swap()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/semisim_swap.md)
  rebuilds the satuRn GTEx dataset and the tappAS 2 Nagura and TEMRA
  semi-simulations identically, file by file.
- Each simulator was compared with the Python generator it was ported
  from, over 20 seeds per scenario: dataset statistics, and FDP and
  sensitivity of the tappAS 2 usage tests (and of the APA analysis for
  the 3’ end simulator). The paired design was compared with the
  generator of the tappAS 2 paired benchmark (wp18pp). The time-course
  and block designs were checked by recovering their logit coefficients
  with a binomial GLM and by the null rejection rate of the
  quasi-binomial F test. The tables are in `dev/results/`.
- With the same seed, the two-group design gives the same datasets as
  version 0.99.0 (`tests/testthat/test-design-invariant.R`).

## Relation to MOSim

The simulator classes follow the `MOSimulator` interface of
[MOSim](https://github.com/ConesaLab/MOSim) so that they can later be
proposed to it as new omic types.

## License

GPL-3.
