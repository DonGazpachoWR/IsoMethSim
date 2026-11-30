# IsoMethSim: count-level simulation and semi-simulation

Simulates count matrices with their ground truth for benchmarking
differential isoform usage (bulk and pseudobulk) and differential
methylation. Every data type is a set of binary units, a number of
successes `y` out of a total `m` per sample, generated from a depth
model, a biological variation model and an experimental design. The
simulator classes follow the `MOSimulator` interface of MOSim
(`initializeData`, `simulateParams`, `postSimulation`).

## See also

Useful links:

- <https://github.com/DonGazpachoWR/IsoMethSim>

- Report bugs at <https://github.com/DonGazpachoWR/IsoMethSim/issues>

## Author

**Maintainer**: Adrian Berenguer-Agustí <adrian9420agusti@gmail.com>
(I2SysBio-CSIC)
