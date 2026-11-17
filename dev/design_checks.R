# File: design_checks.R
# Purpose: Checks of the paired, time-course and block designs of WP19
#   for one simulator, check and seed: recovery of the logit
#   coefficients with a binomial GLM per unit and many replicates
#   (time_recovery, blocks_recovery), and null rejection rate of the
#   quasi-binomial F test with few replicates (time_null, blocks_null,
#   paired_null, and two_null as the two-group baseline), over all
#   units and over those with a true level between 0.1 and 0.9 (near 0
#   and 1 the test is anti-conservative whatever the design). Writes
#   one row of statistics.
#   Usage: Rscript design_checks.R PKG_DIR SIM CHECK SEED OUT_TSV
#   SIM is methyl or usage; PKG_DIR holds tests/testthat/helper-design-
#   glm.R, whose fitting functions are shared with the tests.
# Version: 1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17

suppressPackageStartupMessages(library(IsoMethSim))

# Time points and replicates of the recovery and null time courses.
TIMES <- c(0, 1, 2, 3, 4)
N_RECOVERY <- 30
N_NULL <- 3
# Samples per group and block, and blocks, of the block checks.
BLOCK_RECOVERY <- 15
BLOCK_NULL <- 3
N_BLOCKS <- 3
BLOCK_DEPTH_SD <- 0.3
# Donors of the paired null check and samples per group of the
# two-group baseline.
N_DONORS <- 4
N_TWO <- 6
# Units of the methylation checks.
METH_UNITS <- 10000
# Range of the true levels of the units used in the recovery checks:
# outside it the bounds of the levels (and empty or full units) break
# the logit model.
LEVEL_RANGE <- c(0.02, 0.98)
# Range of the true levels of the moderate units of the null checks.
NULL_RANGE <- c(0.1, 0.9)
# Nominal levels of the rejection rates.
ALPHAS <- c(0.05, 0.01)

#' Simulate the dataset of a check
#'
#' @param sim `character(1)`. `"methyl"` or `"usage"`.
#' @param check `character(1)`. Name of the check.
#' @param seed `numeric(1)`. Seed.
#' @return `SummarizedExperiment`.
simulate_check <- function(sim, check, seed) {
  stopifnot(sim %in% c("methyl", "usage"), is.numeric(seed))
  signal <- endsWith(check, "recovery")
  experiment <- switch(
    check,
    time_recovery = time_course_experiment(TIMES, N_RECOVERY, seed),
    time_null = time_course_experiment(TIMES, N_NULL, seed),
    blocks_recovery = block_experiment(BLOCK_RECOVERY, N_BLOCKS, seed,
                                       depth_log_sd = BLOCK_DEPTH_SD),
    blocks_null = block_experiment(BLOCK_NULL, N_BLOCKS, seed,
                                   depth_log_sd = BLOCK_DEPTH_SD),
    paired_null = paired_experiment(N_DONORS, seed),
    two_null = two_group_experiment(N_TWO, seed)
  )
  if (sim == "methyl") {
    simulator <- sim_methyl_counts(n_units = METH_UNITS,
                                   dmc_share = if (signal) 0.5 else 0)
  } else {
    # Deeper than the default and without expression changes; in the
    # recovery checks no transcript is filtered, so the gene totals are
    # those of the truth.
    simulator <- sim_iso_usage(
      replicas = 1, depth = if (signal) 0.5 else 0.05,
      dtu_fraction = if (signal) 0.5 else 0, de_fraction = 0,
      min_mean = if (signal) 0 else 1, min_tx = if (signal) 1 else 2
    )
  }
  result <- run_simulation(simulator, experiment)
  return(result)
}

#' Successes, totals and true coefficients of the units of a check
#'
#' @param dataset `SummarizedExperiment`.
#' @param sim `character(1)`. `"methyl"` or `"usage"`.
#' @param check `character(1)`. Name of the check.
#' @return `list`. `y`, `m`, `level` (true level at the first time or
#'   in the first group) and `truth` (`matrix` of the true tested
#'   coefficients, or `NULL` in the null checks).
check_units <- function(dataset, sim, check) {
  row_data <- SummarizedExperiment::rowData(dataset)
  if (sim == "methyl") {
    units <- list(y = SummarizedExperiment::assay(dataset, "methylated"),
                  m = SummarizedExperiment::assay(dataset, "coverage"))
    first <- row_data$mu_a
    last <- row_data$mu_b
    changed <- row_data$dmc
  } else {
    units <- usage_units(dataset)
    first <- row_data$p1
    last <- row_data$p2
    changed <- if (check == "time_recovery") row_data$slope != 0 else
      abs(row_data$p2 - row_data$p1) > 0.01
  }
  units$level <- first
  inside <- function(level) level >= LEVEL_RANGE[1] & level <= LEVEL_RANGE[2]
  truth <- NULL
  if (check == "time_recovery") {
    truth <- cbind(slope = row_data$slope, curve = row_data$curve)
  } else if (check == "blocks_recovery") {
    truth <- cbind(group = stats::qlogis(last) - stats::qlogis(first))
    effect <- S4Vectors::metadata(dataset)$design$unit_effects
    if (sim == "methyl") {
      truth <- cbind(effect[, -1, drop = FALSE] - effect[, 1], truth)
    }
  }
  if (!is.null(truth)) {
    used <- changed & inside(first) & inside(last)
    units <- list(y = units$y[used, , drop = FALSE],
                  m = units$m[used, , drop = FALSE],
                  truth = truth[used, , drop = FALSE])
  }
  result <- units
  return(result)
}

#' Recovery statistics of the coefficients
#'
#' @param estimate,truth `matrix`. Estimated and true coefficients,
#'   units x coefficients, matching columns.
#' @return `list`. Per coefficient: mean bias, median absolute error,
#'   slope of the regression of the estimate on the truth and
#'   correlation.
recovery_stats <- function(estimate, truth) {
  stopifnot(all(dim(estimate) == dim(truth)))
  result <- list(units = nrow(truth))
  for (name in colnames(truth)) {
    est <- estimate[, name]
    tru <- truth[, name]
    ok <- is.finite(est)
    result[[paste0(name, ".bias")]] <- mean(est[ok] - tru[ok])
    result[[paste0(name, ".mae")]] <- stats::median(abs(est[ok] - tru[ok]))
    result[[paste0(name, ".reg_slope")]] <-
      unname(stats::coef(stats::lm(est[ok] ~ tru[ok]))[2])
    result[[paste0(name, ".cor")]] <- stats::cor(est[ok], tru[ok])
  }
  return(result)
}

#' Run one check
#'
#' @param sim `character(1)`. `"methyl"` or `"usage"`.
#' @param check `character(1)`. Name of the check.
#' @param seed `numeric(1)`. Seed.
#' @return `data.frame`. One row of statistics.
run_check <- function(sim, check, seed) {
  dataset <- simulate_check(sim, check, seed)
  design <- as.data.frame(SummarizedExperiment::colData(dataset))
  designs <- switch(
    sub("_.*", "", check),
    time = time_designs(design$scaled_time),
    blocks = block_designs(design$block, design$group),
    paired = block_designs(design$donor, design$group),
    two = block_designs(rep("all", nrow(design)), design$group)
  )
  units <- check_units(dataset, sim, check)
  if (is.null(units$truth)) {
    p_value <- quasi_f_pvalues(units$y, units$m, designs$full,
                               designs$reduced)
    moderate <- units$level >= NULL_RANGE[1] & units$level <= NULL_RANGE[2]
    stats <- list()
    for (subset in c("all", "moderate")) {
      used <- !is.na(p_value) & (subset == "all" | moderate)
      stats[[paste0("units_", subset)]] <- sum(used)
      for (alpha in ALPHAS) {
        stats[[paste0("rate_", alpha, "_", subset)]] <-
          mean(p_value[used] < alpha)
      }
    }
  } else {
    estimate <- fit_units(units$y, units$m, designs$full)
    stats <- recovery_stats(estimate[, colnames(units$truth),
                                     drop = FALSE], units$truth)
  }
  result <- data.frame(sim = sim, check = check, seed = seed, stats,
                       check.names = FALSE)
  return(result)
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 5) {
    stop("Usage: Rscript design_checks.R PKG_DIR SIM CHECK SEED OUT_TSV")
  }
  source(file.path(args[1], "tests", "testthat", "helper-design-glm.R"))
  row <- run_check(args[2], args[3], as.numeric(args[4]))
  utils::write.table(row, args[5], sep = "\t", quote = FALSE,
                     row.names = FALSE)
  print(row)
}

main()
