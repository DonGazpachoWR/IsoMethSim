# File: sim_methyl_counts.R
# Purpose: Simulator of read-level DNA methylation (methylated reads over
#   coverage per CpG), ported from the WP18p simulation of tappAS 2
#   (wp18p_sim.py 1.5). Levels follow a bimodal mixture, a share of the
#   CpGs shift towards the centre in group B, and the reads come from one
#   of four variance regimes (beta-binomial with log-normal or constant
#   rho, PCR duplicates without biological variation, or both), with an
#   RRBS-like, WGBS-like or long-read coverage profile and optional
#   spatial layouts (clusters, DMRs, soft DMRs, dense and sparse
#   stretches). The 'classes' profile reproduces the generic
#   beta-binomial classes of wp18pp_sim.py (uniform levels, log-uniform
#   depth, rounded totals). Besides two groups, it simulates paired
#   experiments (donor effects on the logit), time courses (linear and
#   quadratic logit trends) and experiments in blocks (block effects on
#   the logit and depth factors).
# Version: 0.2.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17

# Bimodal mixture of the level of group A: weights and beta shapes of
# the unmethylated, methylated and intermediate CpGs.
METH_LEVEL_WEIGHTS <- c(0.25, 0.60, 0.15)
METH_SHAPE_A <- c(1.0, 19.0, 2.0)
METH_SHAPE_B <- c(19.0, 1.5, 2.0)
# Bounds of the level of group B.
METH_LEVEL_CLIP <- c(0.001, 0.999)
# Log-normal rho of the bb and mix regimes (DSS prior quoted by
# HBCR_DMR), its cap, and the constant of bbconst.
METH_LOG_RHO_MEAN <- -3.39
METH_LOG_RHO_SD <- 1.08
METH_RHO_CAP <- 0.5
METH_RHO_CONST <- 0.034
# Range of the mean PCR duplication lambda of every sample.
METH_DUP_RANGE <- c(0.25, 1.0)
# Coverage profiles: median and log-sd of the CpG level, range of the
# log-uniform library factor, CV of the local gamma noise and, for long
# reads, the range of the per-sample error of the call of every read.
# The classes profile of wp18pp_sim.py has instead a log-uniform depth
# per unit, log-normal factors per sample and per unit and sample,
# rounded totals and uniform levels.
METH_PROFILES <- list(
  rrbs = list(median = 25, log_sd = 0.9, lib = c(0.5, 2.0), cv = 0.3),
  wgbs = list(median = 15, log_sd = 0.35, lib = c(0.7, 1.4), cv = 0.15),
  lr = list(median = 20, log_sd = 0.3, lib = c(0.5, 2.0), cv = 0.2,
            error = c(0.03, 0.07)),
  classes = list(depth_range = c(20, 500), sample_log_sd = 0.5,
                 noise_log_sd = 0.6, levels = c(0.05, 0.95))
)
# Random stream of the effects of the designs other than two groups
# (see with_stream); the rest of the simulator uses the stream of the
# experiment.
METH_STREAM_DESIGN <- 8
# Spatial layout: mean CpGs per dense cluster and per sparse stretch
# (geometric), mean bp between their CpGs (geometric) and range of the
# gap between clusters (uniform).
METH_CLUSTER_SIZE <- 15
METH_CPG_GAP <- 30
METH_CLUSTER_GAP <- c(1000, 10000)
METH_SPARSE_RUN <- 15
METH_SPARSE_GAP <- 300
# Concentration of the CpG levels around the level of their cluster,
# range of the share of a cluster covered by its DMR, log-sd of rho at
# cluster level, correlation of a sample across a cluster, and the
# holes and jitter of soft DMRs.
METH_LEVEL_CONCENTRATION <- 20
METH_DMR_SPAN <- c(0.3, 1.0)
METH_RHO_REGION_SD <- 1.0
METH_SAMPLE_CORR <- 0.5
METH_SOFT_HOLE <- 0.2
METH_SOFT_JITTER <- c(0.5, 1.5)

#' Default parameters of SimMethylCounts
#'
#' @return `list`. `regime` (`"bb"`, `"bbconst"`, `"flat"` or `"mix"`),
#'   `profile` (`"rrbs"`, `"wgbs"`, `"lr"`, `"classes"` or a list with
#'   `median`, `log_sd`, `lib`, `cv` and optionally `error`, as from
#'   [fit_methyl_reference()]; or with `depth_range`, `sample_log_sd`
#'   and `noise_log_sd` as `"classes"`; any profile may add `levels`, a
#'   range of uniform levels that replaces the bimodal mixture. The
#'   classes profile, with `log_rho_sd = 0`, is the generator of
#'   wp18pp_sim.py), `log_rho_mean` and `log_rho_sd`
#'   (log-normal rho of the bb and mix regimes), `spatial` (`"none"`,
#'   `"region"`, `"dmr"`, `"soft"` or `"mixed"`), `n_units` (CpGs
#'   before the filter), `dmc_share` (share of differentially
#'   methylated CpGs; 0 gives a null dataset), `delta_range` (range of
#'   the shift towards the centre) and `min_coverage` (coverage a CpG
#'   needs in every sample to be kept).
#' @examples
#' str(methyl_defaults())
#' @export
methyl_defaults <- function() {
  result <- list(regime = "bb", profile = "rrbs",
                 log_rho_mean = METH_LOG_RHO_MEAN,
                 log_rho_sd = METH_LOG_RHO_SD, spatial = "none",
                 n_units = 50000, dmc_share = 0.10,
                 delta_range = c(0.10, 0.30), min_coverage = 5)
  return(result)
}

#' Simulator of read-level methylation counts
#'
#' @return An object of class `SimMethylCounts`, made with
#'   [sim_methyl_counts()].
#' @examples
#' methods::getClass("SimMethylCounts")
#' @export
setClass("SimMethylCounts", contains = "CountSimulator")

#' Create a methylation simulator
#'
#' @param ... Parameters that replace those of [methyl_defaults()].
#' @return `SimMethylCounts`.
#' @examples
#' dataset <- run_simulation(sim_methyl_counts(n_units = 2000),
#'                           two_group_experiment(3, seed = 1))
#' mean(SummarizedExperiment::rowData(dataset)$dmc)
#' @export
sim_methyl_counts <- function(...) {
  params <- utils::modifyList(methyl_defaults(), list(...))
  unknown <- setdiff(names(params), names(methyl_defaults()))
  if (length(unknown) > 0) {
    stop("Unknown parameters: ", paste(unknown, collapse = ", "))
  }
  if (is.character(params$profile)) {
    if (!params$profile %in% names(METH_PROFILES)) {
      stop("Unknown profile: ", params$profile)
    }
    params$profile <- METH_PROFILES[[params$profile]]
  }
  fields <- names(params$profile)
  coverage <- all(c("median", "log_sd", "lib", "cv") %in% fields) ||
    all(c("depth_range", "sample_log_sd", "noise_log_sd") %in% fields)
  if (!coverage) {
    stop("A custom profile needs median, log_sd, lib and cv, or ",
         "depth_range, sample_log_sd and noise_log_sd.")
  }
  valid <- params$regime %in% c("bb", "bbconst", "flat", "mix") &&
    params$spatial %in% c("none", "region", "dmr", "soft", "mixed")
  if (!valid) {
    stop("Unknown regime, profile or spatial layout.")
  }
  result <- methods::new("SimMethylCounts", name = "methylation",
                         params = params)
  return(result)
}

#' Draw a geometric number of trials (support 1, 2, ...)
#'
#' @param n `numeric(1)`. Number of values.
#' @param mean `numeric(1)`. Mean of the values.
#' @return `numeric`. Draws, as numpy's geometric.
#' @keywords internal
rgeom_trials <- function(n, mean) {
  result <- stats::rgeom(n, 1 / mean) + 1
  return(result)
}

#' Levels of both groups for independent CpGs
#'
#' @param n_units `numeric(1)`. Number of CpGs.
#' @param params `list`. Simulator parameters.
#' @return `list`. `mu_a`, `mu_b` and `dmc`.
#' @keywords internal
independent_levels <- function(n_units, params) {
  uniform <- params$profile$levels
  if (is.null(uniform)) {
    component <- sample.int(3, n_units, replace = TRUE,
                            prob = METH_LEVEL_WEIGHTS)
    mu_a <- stats::rbeta(n_units, METH_SHAPE_A[component],
                         METH_SHAPE_B[component])
  } else {
    mu_a <- stats::runif(n_units, uniform[1], uniform[2])
  }
  dmc <- stats::runif(n_units) < params$dmc_share
  delta <- stats::runif(n_units, params$delta_range[1],
                        params$delta_range[2])
  shifted <- ifelse(mu_a < 0.5, mu_a + delta, mu_a - delta)
  mu_b <- ifelse(dmc, pmin(pmax(shifted, METH_LEVEL_CLIP[1]),
                           METH_LEVEL_CLIP[2]), mu_a)
  result <- list(mu_a = mu_a, mu_b = mu_b, dmc = dmc)
  return(result)
}

#' Positions and clusters of the CpGs along one chromosome
#'
#' With `mixed`, dense clusters alternate with sparse stretches whose
#' CpGs are each a cluster of their own; otherwise all clusters are
#' dense.
#'
#' @param n_units `numeric(1)`. Number of CpGs.
#' @param mixed `logical(1)`. Whether to alternate dense and sparse
#'   stretches.
#' @return `list`. `position` (bp, increasing) and `cluster` (from 0).
#' @keywords internal
spatial_layout <- function(n_units, mixed) {
  if (mixed) {
    n_blocks <- 2 * n_units %/% (METH_CLUSTER_SIZE + METH_SPARSE_RUN) + 10
    sizes <- as.vector(rbind(rgeom_trials(n_blocks, METH_CLUSTER_SIZE),
                             rgeom_trials(n_blocks, METH_SPARSE_RUN)))
    block <- rep(seq_along(sizes) - 1, sizes)[seq_len(n_units)]
    sparse <- block %% 2 == 1
    starts <- diff(c(-1, block)) != 0
    cluster <- cumsum(starts | sparse) - 1
    gaps <- ifelse(sparse, rgeom_trials(n_units, METH_SPARSE_GAP),
                   rgeom_trials(n_units, METH_CPG_GAP))
  } else {
    sizes <- rgeom_trials(2 * n_units %/% METH_CLUSTER_SIZE + 10,
                          METH_CLUSTER_SIZE)
    while (sum(sizes) < n_units) {
      sizes <- c(sizes, rgeom_trials(n_units %/% METH_CLUSTER_SIZE + 10,
                                     METH_CLUSTER_SIZE))
    }
    cluster <- rep(seq_along(sizes) - 1, sizes)[seq_len(n_units)]
    starts <- diff(c(-1, cluster)) != 0
    gaps <- rgeom_trials(n_units, METH_CPG_GAP)
  }
  gaps[starts] <- floor(stats::runif(sum(starts), METH_CLUSTER_GAP[1],
                                     METH_CLUSTER_GAP[2]))
  result <- list(position = cumsum(gaps), cluster = cluster)
  return(result)
}

#' Levels of both groups with clusters and DMRs
#'
#' Every cluster draws a level from the bimodal mixture and its CpGs
#' scatter around it; DMRs are contiguous runs of randomly chosen
#' clusters, each with one shift towards the centre, until they hold
#' `dmc_share` of the CpGs.
#'
#' @param cluster `numeric`. Cluster of every CpG (from 0).
#' @param params `list`. Simulator parameters.
#' @param soft `logical(1)`. Whether the DMRs are blurred (half-sine
#'   profile, a factor per CpG and unchanged CpGs).
#' @return `list`. `mu_a`, `mu_b`, `dmc` and `dmr` (DMR of every CpG,
#'   -1 outside).
#' @keywords internal
spatial_levels <- function(cluster, params, soft) {
  n_units <- length(cluster)
  n_clusters <- cluster[n_units] + 1
  uniform <- params$profile$levels
  if (is.null(uniform)) {
    component <- sample.int(3, n_clusters, replace = TRUE,
                            prob = METH_LEVEL_WEIGHTS)
    centre <- stats::rbeta(n_clusters, METH_SHAPE_A[component],
                           METH_SHAPE_B[component])[cluster + 1]
  } else {
    centre <- stats::runif(n_clusters, uniform[1], uniform[2])[cluster + 1]
  }
  mu_a <- pmin(pmax(stats::rbeta(n_units,
                                 METH_LEVEL_CONCENTRATION * centre,
                                 METH_LEVEL_CONCENTRATION * (1 - centre)),
                    METH_LEVEL_CLIP[1]), METH_LEVEL_CLIP[2])
  sizes <- tabulate(cluster + 1, n_clusters)
  starts <- c(0, cumsum(sizes)[-n_clusters])
  order <- sample.int(n_clusters)
  span <- pmax(round(stats::runif(n_clusters, METH_DMR_SPAN[1],
                                  METH_DMR_SPAN[2]) * sizes), 1)
  offset <- floor(stats::runif(n_clusters) * (sizes - span + 1))
  delta <- stats::runif(n_clusters, params$delta_range[1],
                        params$delta_range[2])
  # The DMRs are taken in random cluster order until the share is
  # reached; the cluster that crosses it is kept whole.
  target <- params$dmc_share * n_units
  n_chosen <- min(sum(cumsum(span[order]) < target) + (target > 0),
                  n_clusters)
  dmr <- rep(-1, n_units)
  profile <- rep(1, n_units)
  for (index in order[seq_len(n_chosen)]) {
    rows <- starts[index] + offset[index] + seq_len(span[index])
    dmr[rows] <- index - 1
    profile[rows] <- sin(pi * (seq_len(span[index]) - 0.5) / span[index])
  }
  dmc <- dmr >= 0
  shift <- delta[cluster + 1]
  if (soft) {
    shift <- shift * profile * stats::runif(n_units, METH_SOFT_JITTER[1],
                                            METH_SOFT_JITTER[2])
    dmc <- dmc & stats::runif(n_units) >= METH_SOFT_HOLE
  }
  shifted <- ifelse(mu_a < 0.5, mu_a + shift, mu_a - shift)
  mu_b <- ifelse(dmc, pmin(pmax(shifted, METH_LEVEL_CLIP[1]),
                           METH_LEVEL_CLIP[2]), mu_a)
  result <- list(mu_a = mu_a, mu_b = mu_b, dmc = dmc, dmr = dmr)
  return(result)
}

#' Intra-class correlation of every CpG
#'
#' @param params `list`. Simulator parameters (regime and log rho).
#' @param n_units `numeric(1)`. Number of CpGs.
#' @param cluster `numeric` or `NULL`. Cluster of every CpG when log rho
#'   is partly shared by the cluster; `NULL` for independent CpGs.
#' @return `numeric`. rho of every CpG (0 in the flat regime).
#' @keywords internal
methyl_rho <- function(params, n_units, cluster = NULL) {
  regime <- params$regime
  if (regime %in% c("bb", "mix") && !is.null(cluster)) {
    # The cluster takes the part of the log-sd it can, up to
    # METH_RHO_REGION_SD, and the CpG the rest.
    region_sd <- min(METH_RHO_REGION_SD, params$log_rho_sd)
    shared <- stats::rnorm(max(cluster) + 1, 0, region_sd)
    own <- stats::rnorm(n_units, 0, sqrt(params$log_rho_sd^2 -
                                           region_sd^2))
    result <- pmin(exp(params$log_rho_mean + shared[cluster + 1] + own),
                   METH_RHO_CAP)
  } else if (regime %in% c("bb", "mix")) {
    result <- pmin(exp(stats::rnorm(n_units, params$log_rho_mean,
                                    params$log_rho_sd)), METH_RHO_CAP)
  } else if (regime == "bbconst") {
    result <- rep(METH_RHO_CONST, n_units)
  } else {
    result <- rep(0, n_units)
  }
  return(result)
}

#' Level of every CpG in every sample under a design
#'
#' Paired and block designs add to the logit of the level of the group
#' or condition a normal effect per CpG and donor or block; blocks also
#' get a log-normal depth factor. A time course gives the changed CpGs
#' the logit trend b1 s + b2 s^2 around the level of the reference
#' (s = 0), with b1 towards the centre and b2 of random sign. The
#' levels are kept within the bounds of the levels of group B, which
#' also keeps the Gaussian copula of the spatial layouts accurate.
#'
#' @param levels `list`. `mu_a`, `mu_b` and `dmc`, from the levels
#'   functions.
#' @param simulation `CountSimulation`. Not of two groups.
#' @return `list`. `levels` (with, in a time course, `mu_a` and `mu_b`
#'   at the first and last times and `slope` and `curve`), `level`
#'   (`matrix`, CpGs x samples), `effect` (`matrix` or `NULL`) and
#'   `depth` (factor of every sample).
#' @keywords internal
design_levels <- function(levels, simulation) {
  stopifnot(is.list(levels), simulation@type != "two_group")
  design <- simulation@design
  effects <- simulation@effects
  n_units <- length(levels$mu_a)
  n_samples <- nrow(design)
  effect <- NULL
  depth <- rep(1, n_samples)
  if (simulation@type == "time_course") {
    dmc <- levels$dmc
    n_dmc <- sum(dmc)
    slope <- numeric(n_units)
    curve <- numeric(n_units)
    slope[dmc] <- stats::runif(n_dmc, effects$slope[1], effects$slope[2]) *
      ifelse(levels$mu_a[dmc] < 0.5, 1, -1)
    curve[dmc] <- stats::runif(n_dmc, effects$curve[1], effects$curve[2]) *
      sample(c(-1, 1), n_dmc, replace = TRUE)
    logit <- stats::qlogis(levels$mu_a)
    at_time <- function(time) {
      trend <- stats::plogis(logit + slope * time + curve * time^2)
      ifelse(dmc, pmin(pmax(trend, METH_LEVEL_CLIP[1]), METH_LEVEL_CLIP[2]),
             levels$mu_a)
    }
    level <- matrix(vapply(design$scaled_time, at_time, numeric(n_units)),
                    nrow = n_units)
    levels$mu_b <- at_time(1)
    levels$mu_a <- at_time(-1)
    levels$slope <- slope
    levels$curve <- curve
  } else {
    changed <- matrix(changed_weight(simulation) > 0, nrow = n_units,
                      ncol = n_samples, byrow = TRUE)
    base <- ifelse(changed, levels$mu_b, levels$mu_a)
    paired <- simulation@type == "paired"
    unit <- if (paired) design$donor else design$block
    sd <- if (paired) effects$donor_sd else effects$block_sd
    unit_names <- unique(unit)
    index <- match(unit, unit_names)
    effect <- matrix(stats::rnorm(n_units * length(unit_names), 0, sd),
                     nrow = n_units, dimnames = list(NULL, unit_names))
    level <- stats::plogis(stats::qlogis(base) +
                             effect[, index, drop = FALSE])
    level[] <- pmin(pmax(level, METH_LEVEL_CLIP[1]), METH_LEVEL_CLIP[2])
    if (!paired) {
      depth <- exp(stats::rnorm(length(unit_names), 0,
                                effects$depth_log_sd))[index]
    }
  }
  result <- list(levels = levels, level = level, effect = effect,
                 depth = depth)
  return(result)
}

#' @describeIn SimMethylCounts Draw the layout, the levels of both
#'   groups and rho, and the design effects.
#' @param object `SimMethylCounts`.
#' @param simulation `CountSimulation`. Any design; with two groups or
#'   blocks, the second group is the changed one.
#' @export
setMethod("initializeData", "SimMethylCounts", function(object, simulation) {
  params <- object@params
  n_units <- params$n_units
  if (params$spatial == "none") {
    levels <- independent_levels(n_units, params)
    levels$dmr <- ifelse(levels$dmc, seq_len(n_units) - 1, -1)
    position <- seq_len(n_units) * 100
    cluster <- NULL
    rho <- methyl_rho(params, n_units)
  } else {
    layout <- spatial_layout(n_units, params$spatial == "mixed")
    position <- layout$position
    levels <- spatial_levels(layout$cluster, params,
                             params$spatial == "soft")
    shared_rho <- params$spatial %in% c("region", "soft", "mixed")
    cluster <- if (shared_rho) layout$cluster else NULL
    rho <- methyl_rho(params, n_units, cluster)
  }
  design <- NULL
  if (simulation@type != "two_group") {
    design <- with_stream(simulation@seed, METH_STREAM_DESIGN,
                          design_levels(levels, simulation))
    levels <- design$levels
  }
  object@truth <- c(levels, list(rho = rho, position = position,
                                 cluster = cluster, level = design$level,
                                 effect = design$effect,
                                 depth = design$depth))
  result <- object
  return(result)
})

#' @describeIn SimMethylCounts Draw the expected coverage, the
#'   biological variation, call errors and PCR duplicates, and the reads.
#' @export
setMethod("simulateCounts", "SimMethylCounts", function(object, simulation) {
  params <- object@params
  truth <- object@truth
  profile <- params$profile
  groups <- simulation@design$group
  in_b <- groups == groups[length(groups)]
  n_units <- length(truth$mu_a)
  n_samples <- length(in_b)
  per_sample <- function(values) {
    matrix(values, nrow = n_units, ncol = n_samples, byrow = TRUE)
  }
  mu <- truth$level
  if (is.null(mu)) {
    mu <- ifelse(per_sample(in_b), truth$mu_b, truth$mu_a)
  }
  rounded <- !is.null(profile$depth_range)
  if (rounded) {
    level <- exp(stats::runif(n_units, log(profile$depth_range[1]),
                              log(profile$depth_range[2])))
    library <- exp(stats::rnorm(n_samples, 0, profile$sample_log_sd))
    noise <- matrix(exp(stats::rnorm(n_units * n_samples, 0,
                                     profile$noise_log_sd)),
                    nrow = n_units)
  } else {
    level <- profile$median * exp(stats::rnorm(n_units, 0, profile$log_sd))
    library <- exp(stats::runif(n_samples, log(profile$lib[1]),
                                log(profile$lib[2])))
    shape <- 1 / profile$cv^2
    noise <- matrix(stats::rgamma(n_units * n_samples, shape,
                                  rate = shape), nrow = n_units)
  }
  if (!is.null(truth$depth)) {
    library <- library * truth$depth
  }
  depth <- level * noise * per_sample(library)
  call_error <- NULL
  if (!is.null(profile$error)) {
    call_error <- stats::runif(n_samples, profile$error[1],
                               profile$error[2])
  }
  if (params$regime == "flat") {
    prob <- mu
  } else {
    tau <- ifelse(truth$rho > 0, (1 - truth$rho) / truth$rho, 1)
    if (is.null(truth$cluster)) {
      prob <- matrix(stats::rbeta(length(mu), mu * tau, (1 - mu) * tau),
                     nrow = n_units)
    } else {
      # Gaussian copula: the deviations of a sample are correlated
      # within a cluster, with the same beta margins.
      shared <- matrix(stats::rnorm((max(truth$cluster) + 1) * n_samples),
                       ncol = n_samples)
      own <- matrix(stats::rnorm(length(mu)), nrow = n_units)
      latent <- sqrt(METH_SAMPLE_CORR) * shared[truth$cluster + 1, ] +
        sqrt(1 - METH_SAMPLE_CORR) * own
      prob <- matrix(stats::qbeta(stats::pnorm(latent), mu * tau,
                                  (1 - mu) * tau), nrow = n_units)
    }
  }
  if (!is.null(call_error)) {
    error <- per_sample(call_error)
    prob <- prob * (1 - error) + (1 - prob) * error
  }
  dup <- rep(0, n_samples)
  if (params$regime %in% c("flat", "mix")) {
    # Molecules are Poisson and every one is read 1 + Poisson(lambda)
    # times, so the extra reads of k molecules are Poisson(lambda k).
    dup <- stats::runif(n_samples, METH_DUP_RANGE[1], METH_DUP_RANGE[2])
    lambda <- per_sample(dup)
    molecules <- stats::rpois(length(depth), depth / (1 + lambda))
    methylated <- stats::rbinom(length(depth), molecules, prob)
    unmethylated <- molecules - methylated
    y <- methylated + stats::rpois(length(depth), lambda * methylated)
    m <- y + unmethylated + stats::rpois(length(depth),
                                         lambda * unmethylated)
  } else if (rounded) {
    # The classes profile of wp18pp_sim.py rounds the expected depth.
    m <- pmax(round(depth), 1)
    y <- stats::rbinom(length(depth), m, prob)
  } else {
    m <- stats::rpois(length(depth), depth)
    y <- stats::rbinom(length(depth), m, prob)
  }
  object@sim_data <- list(methylated = matrix(y, nrow = n_units),
                          coverage = matrix(m, nrow = n_units),
                          dup = dup, call_error = call_error)
  result <- object
  return(result)
})

#' @describeIn SimMethylCounts Keep the CpGs with `min_coverage` in every
#'   sample and build the dataset.
#' @export
setMethod("postSimulation", "SimMethylCounts", function(object, simulation) {
  truth <- object@truth
  y <- object@sim_data$methylated
  m <- object@sim_data$coverage
  kept <- rowSums(m >= object@params$min_coverage) == ncol(m)
  ids <- sprintf("cpg%06d", seq_along(kept) - 1)
  dimnames(y) <- list(ids, simulation@design$sample_id)
  dimnames(m) <- dimnames(y)
  position <- truth$position[kept]
  if (object@params$spatial == "none") {
    position <- seq_len(sum(kept)) * 100
  }
  cluster <- if (is.null(truth$cluster)) NA else truth$cluster[kept]
  row_data <- data.frame(dmc = truth$dmc[kept], mu_a = truth$mu_a[kept],
                         mu_b = truth$mu_b[kept], rho = truth$rho[kept],
                         dmr = truth$dmr[kept], position = position,
                         cluster = cluster, row.names = ids[kept])
  if (simulation@type == "time_course") {
    row_data$slope <- truth$slope[kept]
    row_data$curve <- truth$curve[kept]
  }
  metadata <- list(method = object@name, seed = simulation@seed,
                   params = object@params, dup = object@sim_data$dup,
                   call_error = object@sim_data$call_error)
  if (simulation@type != "two_group") {
    metadata$design <- design_metadata(simulation, truth$effect, kept,
                                       truth$depth, ids)
  }
  result <- build_dataset(
    assays = list(methylated = y[kept, , drop = FALSE],
                  coverage = m[kept, , drop = FALSE]),
    row_data = row_data, design = simulation@design, metadata = metadata
  )
  return(result)
})
