# File: classes.R
# Purpose: S4 classes and generics of the parametric simulators. They
#   follow the simulator interface of MOSim (a simulation object with the
#   experimental design and one simulator object per data type, with the
#   steps initializeData, simulate and postSimulation), so that the
#   simulators can later be contributed to MOSim as new omic types. The
#   counts step is called simulateCounts here so that the package does
#   not mask stats::simulate.
# Version: 0.1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17

#' Settings of one simulated experiment
#'
#' Holds the experimental design and the seed shared by the simulators,
#' as the `MOSimulation` object of MOSim.
#'
#' @slot design `data.frame`. One row per sample: `sample_id`, `group`
#'   and, when it applies, `donor`.
#' @slot seed `numeric`. Seed of the experiment.
#' @return An object of class `CountSimulation`, made with
#'   [two_group_experiment()].
#' @examples
#' two_group_experiment(2, seed = 1)@design
#' @export
setClass("CountSimulation",
         slots = c(design = "data.frame", seed = "numeric"))

#' Virtual parent of the count simulators
#'
#' Every simulator stores its parameters, the truth drawn by
#' [initializeData()] and the counts drawn by [simulateCounts()].
#'
#' @slot name `character`. Data type.
#' @slot params `list`. Parameters of the generative model.
#' @slot truth `list`. Ground truth drawn by initializeData.
#' @slot sim_data `list`. Simulated assays drawn by simulateCounts.
#' @return A virtual class; see [SimIsoUsage-class],
#'   [SimPseudobulk-class] and [SimMethylCounts-class].
#' @examples
#' methods::getClass("CountSimulator")
#' @export
setClass("CountSimulator",
         representation("VIRTUAL", name = "character", params = "list",
                        truth = "list", sim_data = "list"))

#' Draw the ground truth of a simulator
#'
#' @param object `CountSimulator`.
#' @param simulation `CountSimulation`.
#' @return `CountSimulator`. The object with its `truth` slot filled.
#' @examples
#' simulator <- sim_methyl_counts(n_units = 500)
#' simulation <- two_group_experiment(2, seed = 1)
#' set.seed(1)
#' simulator <- initializeData(simulator, simulation)
#' simulator <- simulateCounts(simulator, simulation)
#' postSimulation(simulator, simulation)
#' @export
# The camelCase names of the generics are those of MOSim.
setGeneric("initializeData", function(object, simulation) { # nolint
  standardGeneric("initializeData")
})

#' Draw the counts of a simulator
#'
#' @param object `CountSimulator`. With its truth drawn.
#' @param simulation `CountSimulation`.
#' @return `CountSimulator`. The object with its `sim_data` slot filled.
#' @examples
#' simulator <- sim_methyl_counts(n_units = 500)
#' simulation <- two_group_experiment(2, seed = 1)
#' set.seed(1)
#' simulator <- initializeData(simulator, simulation)
#' simulator <- simulateCounts(simulator, simulation)
#' postSimulation(simulator, simulation)
#' @export
setGeneric("simulateCounts", function(object, simulation) { # nolint
  standardGeneric("simulateCounts")
})

#' Filter the simulated units and build the dataset
#'
#' @param object `CountSimulator`. With truth and counts.
#' @param simulation `CountSimulation`.
#' @return `SummarizedExperiment`. Counts with the truth in `rowData`,
#'   the design in `colData` and the remaining truth in `metadata`.
#' @examples
#' simulator <- sim_methyl_counts(n_units = 500)
#' simulation <- two_group_experiment(2, seed = 1)
#' set.seed(1)
#' simulator <- initializeData(simulator, simulation)
#' simulator <- simulateCounts(simulator, simulation)
#' postSimulation(simulator, simulation)
#' @export
setGeneric("postSimulation", function(object, simulation) { # nolint
  standardGeneric("postSimulation")
})

#' Define a two-group experiment
#'
#' @param n_per_group `numeric(1)`. Samples (or donors) per group.
#' @param seed `numeric(1)`. Seed of the experiment.
#' @param groups `character(2)`. Labels of the groups; samples are named
#'   `<group>_<i>`.
#' @return `CountSimulation`.
#' @examples
#' two_group_experiment(3, seed = 1)
#' @export
two_group_experiment <- function(n_per_group, seed, groups = c("A", "B")) {
  stopifnot(is.numeric(n_per_group), length(n_per_group) == 1,
            n_per_group >= 1, is.numeric(seed), length(seed) == 1,
            is.character(groups), length(groups) == 2)
  group <- rep(groups, each = n_per_group)
  design <- data.frame(
    sample_id = paste(group, rep(seq_len(n_per_group), 2), sep = "_"),
    group = group
  )
  result <- methods::new("CountSimulation", design = design, seed = seed)
  return(result)
}

#' Run a simulator from truth to dataset
#'
#' Calls [initializeData()], [simulateCounts()] and [postSimulation()]
#' in turn, with the seed of the experiment set before the first step.
#' The random stream of the session is restored afterwards.
#'
#' @param simulator `CountSimulator`.
#' @param simulation `CountSimulation`.
#' @return `SummarizedExperiment`. Output of postSimulation.
#' @examples
#' dataset <- run_simulation(sim_methyl_counts(n_units = 2000),
#'                           two_group_experiment(3, seed = 1))
#' dataset
#' @export
run_simulation <- function(simulator, simulation) {
  stopifnot(methods::is(simulator, "CountSimulator"),
            methods::is(simulation, "CountSimulation"))
  local_seed(simulation@seed)
  simulator <- initializeData(simulator, simulation)
  simulator <- simulateCounts(simulator, simulation)
  result <- postSimulation(simulator, simulation)
  return(result)
}
