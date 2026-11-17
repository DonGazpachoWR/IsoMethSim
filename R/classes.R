# File: classes.R
# Purpose: S4 classes and generics of the parametric simulators. They
#   follow the simulator interface of MOSim (a simulation object with the
#   experimental design and one simulator object per data type, with the
#   steps initializeData, simulate and postSimulation), so that the
#   simulators can later be contributed to MOSim as new omic types. The
#   counts step is called simulateCounts here so that the package does
#   not mask stats::simulate.
#   The constructors of the experiments (two groups, paired, time
#   course and blocks) and the per-sample weights of the changed state
#   live here too.
# Version: 0.2.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17

#' Settings of one simulated experiment
#'
#' Holds the experimental design and the seed shared by the simulators,
#' as the `MOSimulation` object of MOSim.
#'
#' @slot design `data.frame`. One row per sample: `sample_id`, `group`
#'   (group, condition or time point) and, depending on the type,
#'   `donor`, `block`, `time` and `scaled_time`.
#' @slot seed `numeric`. Seed of the experiment.
#' @slot type `character`. `"two_group"`, `"paired"`, `"time_course"` or
#'   `"blocks"`.
#' @slot effects `list`. Sizes of the design effects on the logit scale
#'   (empty for two groups).
#' @return An object of class `CountSimulation`, made with
#'   [two_group_experiment()], [paired_experiment()],
#'   [time_course_experiment()] or [block_experiment()].
#' @examples
#' two_group_experiment(2, seed = 1)@design
#' @export
setClass("CountSimulation",
         slots = c(design = "data.frame", seed = "numeric",
                   type = "character", effects = "list"),
         prototype = list(type = "two_group", effects = list()))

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

#' Define a paired experiment
#'
#' Every donor (or individual) is measured in all the conditions, as
#' tissues or cell types of the same donor. The simulators add to the
#' logit of every unit a donor effect drawn from a normal distribution
#' with standard deviation `donor_sd` and shared by all the conditions
#' of the donor, as wp18pp_sim.py: logit pi_ij = mu_i + d_ij + tau_j.
#' The units that change take the level of the first condition in the
#' first one and the changed level in all the others.
#'
#' @param n_donors `numeric(1)`. Number of donors, at least 2.
#' @param seed `numeric(1)`. Seed of the experiment.
#' @param conditions `character`. Labels of the T >= 2 conditions;
#'   samples are named `<condition>_<donor number>`.
#' @param donor_sd `numeric(1)`. Standard deviation of the donor effect
#'   on the logit scale; 0.5 is the value of wp18pp_sim.py.
#' @return `CountSimulation`. Design with `sample_id`, `group` (the
#'   condition) and `donor`, ordered by condition.
#' @examples
#' paired_experiment(3, seed = 1, conditions = c("liver", "lung"))@design
#' @export
paired_experiment <- function(n_donors, seed, conditions = c("A", "B"),
                              donor_sd = 0.5) {
  stopifnot(is.numeric(n_donors), length(n_donors) == 1, n_donors >= 2,
            is.numeric(seed), length(seed) == 1, is.character(conditions),
            length(conditions) >= 2, !anyDuplicated(conditions),
            is.numeric(donor_sd), length(donor_sd) == 1, donor_sd >= 0)
  group <- rep(conditions, each = n_donors)
  donor <- rep(seq_len(n_donors), length(conditions))
  design <- data.frame(sample_id = paste(group, donor, sep = "_"),
                       group = group, donor = paste0("D", donor))
  result <- methods::new("CountSimulation", design = design, seed = seed,
                         type = "paired",
                         effects = list(donor_sd = donor_sd))
  return(result)
}

#' Define a time course
#'
#' Replicates at every time point. The times are scaled to
#' `scaled_time` in -1 to 1 (-1 at the first time, 1 at the last); the
#' units that change follow logit pi(t) = logit pi_0 + b1 s + b2 s^2,
#' with s the scaled time, |b1| uniform on `slope` and |b2| uniform on
#' `curve`. The simulators store b1 and b2 in the truth.
#'
#' @param times `numeric`. At least three distinct time points.
#' @param n_per_time `numeric(1)`. Replicates per time point.
#' @param seed `numeric(1)`. Seed of the experiment.
#' @param slope `numeric(2)`. Range of the absolute linear coefficient
#'   on the logit scale (change from the centre to the last time).
#' @param curve `numeric(2)`. Range of the absolute quadratic
#'   coefficient on the logit scale.
#' @return `CountSimulation`. Design with `sample_id`, `group`
#'   (`t<time>`), `time` and `scaled_time`.
#' @examples
#' time_course_experiment(c(0, 6, 12, 24), 2, seed = 1)@design
#' @export
time_course_experiment <- function(times, n_per_time, seed,
                                   slope = c(0.5, 1.5), curve = c(0, 1)) {
  stopifnot(is.numeric(times), length(unique(times)) >= 3,
            is.numeric(n_per_time), length(n_per_time) == 1,
            n_per_time >= 1, is.numeric(seed), length(seed) == 1,
            is.numeric(slope), length(slope) == 2, all(slope >= 0),
            is.numeric(curve), length(curve) == 2, all(curve >= 0))
  times <- sort(unique(times))
  time <- rep(times, each = n_per_time)
  centre <- (min(times) + max(times)) / 2
  half_range <- (max(times) - min(times)) / 2
  group <- paste0("t", time)
  design <- data.frame(
    sample_id = paste(group, rep(seq_len(n_per_time), length(times)),
                      sep = "_"),
    group = group, time = time, scaled_time = (time - centre) / half_range
  )
  result <- methods::new("CountSimulation", design = design, seed = seed,
                         type = "time_course",
                         effects = list(slope = sort(slope),
                                        curve = sort(curve)))
  return(result)
}

#' Define a two-group experiment in blocks
#'
#' Every block (batch, lane, centre) holds both groups. The simulators
#' add to the logit of every unit a block effect drawn from a normal
#' distribution with standard deviation `block_sd`, shared by the
#' samples of the block, and multiply the depth of the block by a
#' log-normal factor with log-scale standard deviation `depth_log_sd`
#' (0, the default, leaves the depth alone).
#'
#' @param n_per_group `numeric(1)`. Samples per group in every block.
#' @param n_blocks `numeric(1)`. Number of blocks, at least 2.
#' @param seed `numeric(1)`. Seed of the experiment.
#' @param groups `character(2)`. Labels of the groups.
#' @param block_sd `numeric(1)`. Standard deviation of the block effect
#'   on the logit scale.
#' @param depth_log_sd `numeric(1)`. Log-scale standard deviation of the
#'   depth factor of every block.
#' @return `CountSimulation`. Design with `sample_id`
#'   (`<group>_b<block>_<i>`), `group` and `block`, ordered by group.
#' @examples
#' block_experiment(2, 3, seed = 1)@design
#' @export
block_experiment <- function(n_per_group, n_blocks, seed,
                             groups = c("A", "B"), block_sd = 0.3,
                             depth_log_sd = 0) {
  stopifnot(is.numeric(n_per_group), length(n_per_group) == 1,
            n_per_group >= 1, is.numeric(n_blocks), length(n_blocks) == 1,
            n_blocks >= 2, is.numeric(seed), length(seed) == 1,
            is.character(groups), length(groups) == 2,
            is.numeric(block_sd), length(block_sd) == 1, block_sd >= 0,
            is.numeric(depth_log_sd), length(depth_log_sd) == 1,
            depth_log_sd >= 0)
  per_group <- n_per_group * n_blocks
  group <- rep(groups, each = per_group)
  block <- paste0("b", rep(rep(seq_len(n_blocks), each = n_per_group), 2))
  replicate <- rep(seq_len(n_per_group), 2 * n_blocks)
  design <- data.frame(sample_id = paste(group, block, replicate, sep = "_"),
                       group = group, block = block)
  result <- methods::new("CountSimulation", design = design, seed = seed,
                         type = "blocks",
                         effects = list(block_sd = block_sd,
                                        depth_log_sd = depth_log_sd))
  return(result)
}

#' Weight of the changed state in every sample
#'
#' Two groups and blocks: 0 in the first group and 1 in the second.
#' Paired: 0 in the first condition and 1 in the others. Time course:
#' (s + 1) / 2, from 0 at the first time to 1 at the last. The
#' simulators raise the expression fold changes to this weight.
#'
#' @param simulation `CountSimulation`.
#' @return `numeric`. One weight per sample, in design order.
#' @keywords internal
changed_weight <- function(simulation) {
  stopifnot(methods::is(simulation, "CountSimulation"))
  design <- simulation@design
  if (simulation@type == "time_course") {
    result <- (design$scaled_time + 1) / 2
  } else if (simulation@type == "paired") {
    result <- as.numeric(design$group != design$group[1])
  } else {
    result <- as.numeric(design$group == design$group[nrow(design)])
  }
  return(result)
}

#' Truth of the design effects of a dataset
#'
#' @param simulation `CountSimulation`. Not of two groups.
#' @param effect `matrix` or `NULL`. Donor or block effect of every unit
#'   on the logit (or log proportion) scale, units x donors or blocks.
#' @param keep `logical`. Units kept by the filter.
#' @param depth `numeric`. Depth factor of every sample.
#' @param ids `character`. Names of all the units, before the filter.
#' @return `list`. `type`, `effects` (the sizes of the design),
#'   `unit_effects` (the effects of the kept units, or `NULL`) and
#'   `depth`.
#' @keywords internal
design_metadata <- function(simulation, effect, keep, depth, ids) {
  stopifnot(methods::is(simulation, "CountSimulation"), is.logical(keep),
            is.numeric(depth), is.character(ids), length(ids) == length(keep))
  unit_effects <- NULL
  if (!is.null(effect)) {
    unit_effects <- effect[keep, , drop = FALSE]
    rownames(unit_effects) <- ids[keep]
  }
  result <- list(type = simulation@type, effects = simulation@effects,
                 unit_effects = unit_effects,
                 depth = stats::setNames(depth,
                                         simulation@design$sample_id))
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
