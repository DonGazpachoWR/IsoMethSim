# File: test-designs.R
# Purpose: Paired, time-course and block designs: constructors, truth
#   of the design effects in SimIsoUsage and SimMethylCounts, recovery
#   of the logit coefficients with a binomial GLM and null rejection
#   rate of the quasi-binomial F test (light versions of
#   dev/design_checks.R).
# Version: 1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17

design_tx <- function(n_genes = 150) {
  tx <- utils::read.delim(system.file("extdata", "tutorial_tx.tsv.gz",
                                      package = "IsoMethSim"))
  names(tx)[1] <- "tx"
  result <- tx[tx$gene %in% unique(tx$gene)[seq_len(n_genes)], ]
  return(result)
}

# The truth of a simulator, drawn with the seed of the experiment.
draw_truth <- function(simulator, experiment) {
  local_seed(experiment@seed)
  result <- initializeData(simulator, experiment)@truth
  return(result)
}

test_that("the constructors build the designs", {
  paired <- paired_experiment(3, seed = 1, conditions = c("A", "B", "C"))
  expect_identical(paired@type, "paired")
  expect_identical(nrow(paired@design), 9L)
  expect_identical(as.vector(table(paired@design$donor)), rep(3L, 3))
  time <- time_course_experiment(c(4, 0, 1), 2, seed = 1)
  expect_identical(time@design$time, rep(c(0, 1, 4), each = 2))
  expect_identical(range(time@design$scaled_time), c(-1, 1))
  blocks <- block_experiment(2, 3, seed = 1)
  expect_identical(as.vector(table(blocks@design$group,
                                   blocks@design$block)), rep(2L, 6))
  expect_identical(two_group_experiment(2, 1)@type, "two_group")
  expect_error(paired_experiment(1, seed = 1))
  expect_error(time_course_experiment(c(0, 1), 2, seed = 1))
  expect_error(block_experiment(2, 1, seed = 1))
  expect_error(run_simulation(sim_pseudobulk(design_tx(20)),
                              paired_experiment(2, seed = 1)),
               "two-group")
})

test_that("SimMethylCounts adds the donor and block effects on the logit", {
  simulator <- sim_methyl_counts(n_units = 1500, dmc_share = 0.2)
  for (experiment in list(paired_experiment(3, seed = 2),
                          block_experiment(2, 2, seed = 2,
                                           depth_log_sd = 0.5))) {
    truth <- draw_truth(simulator, experiment)
    unit <- if (experiment@type == "paired") experiment@design$donor else
      experiment@design$block
    changed <- experiment@design$group == "B"
    base <- ifelse(matrix(changed, nrow = 1500, ncol = length(unit),
                          byrow = TRUE), truth$mu_b, truth$mu_a)
    expected <- stats::plogis(stats::qlogis(base) + truth$effect[, unit])
    expected[] <- pmin(pmax(expected, 0.001), 0.999)
    expect_equal(truth$level, expected)
    expect_identical(ncol(truth$effect), length(unique(unit)))
    dataset <- run_simulation(simulator, experiment)
    design <- S4Vectors::metadata(dataset)$design
    expect_identical(design$type, experiment@type)
    expect_identical(rownames(design$unit_effects), rownames(dataset))
    expect_identical(length(unique(design$depth)),
                     if (experiment@type == "blocks") 2L else 1L)
  }
})

test_that("the time course follows the logit trend in both simulators", {
  experiment <- time_course_experiment(0:4, 2, seed = 3)
  methyl <- run_simulation(sim_methyl_counts(n_units = 2000),
                           experiment)
  truth <- SummarizedExperiment::rowData(methyl)
  inside <- truth$dmc & pmin(truth$mu_a, truth$mu_b) > 0.001 &
    pmax(truth$mu_a, truth$mu_b) < 0.999
  expect_equal(stats::qlogis(truth$mu_b[inside]) -
                 stats::qlogis(truth$mu_a[inside]),
               2 * truth$slope[inside])
  expect_true(all(truth$slope[!truth$dmc] == 0))
  expect_true(all(abs(truth$slope[truth$dmc]) >= 0.5 &
                    abs(truth$slope[truth$dmc]) <= 1.5))
  truth <- draw_truth(sim_iso_usage(design_tx(), replicas = 1), experiment)
  tx <- truth$tx
  target <- tx$slope != 0
  expect_equal(stats::qlogis(tx$prop2[target]) -
                 stats::qlogis(tx$prop[target]), 2 * tx$slope[target])
  expect_true(all(tx$dtu_type[target] == "time"))
  sums <- rowsum(truth$props, tx$gene)
  expect_equal(unname(sums), matrix(1, nrow(sums), ncol(sums)))
})

test_that("SimIsoUsage shares the truth across designs and keeps sums", {
  simulator <- sim_iso_usage(design_tx(), replicas = 1)
  two <- run_simulation(simulator, two_group_experiment(3, seed = 4))
  for (experiment in list(paired_experiment(3, seed = 4),
                          block_experiment(1, 3, seed = 4,
                                           depth_log_sd = 0.3))) {
    dataset <- run_simulation(simulator, experiment)
    genes <- S4Vectors::metadata(dataset)$genes
    common <- intersect(genes$gene, S4Vectors::metadata(two)$genes$gene)
    expect_gt(length(common), 0.9 * nrow(genes))
    expect_identical(
      genes$dtu_type[match(common, genes$gene)],
      S4Vectors::metadata(two)$genes$dtu_type[
        match(common, S4Vectors::metadata(two)$genes$gene)
      ]
    )
    truth <- draw_truth(simulator, experiment)
    sums <- rowsum(truth$props, truth$tx$gene)
    expect_equal(unname(sums), matrix(1, nrow(sums), ncol(sums)))
  }
})

test_that("a binomial GLM recovers the time and group coefficients", {
  experiment <- time_course_experiment(0:4, 15, seed = 5)
  dataset <- run_simulation(sim_methyl_counts(n_units = 600,
                                              dmc_share = 1), experiment)
  truth <- SummarizedExperiment::rowData(dataset)
  used <- pmin(truth$mu_a, truth$mu_b) > 0.05 &
    pmax(truth$mu_a, truth$mu_b) < 0.95
  designs <- time_designs(SummarizedExperiment::colData(dataset)$scaled_time)
  estimate <- fit_units(
    SummarizedExperiment::assay(dataset, "methylated")[used, ],
    SummarizedExperiment::assay(dataset, "coverage")[used, ], designs$full
  )
  expect_lt(abs(mean(estimate[, "slope"] - truth$slope[used])), 0.05)
  expect_lt(abs(mean(estimate[, "curve"] - truth$curve[used])), 0.05)
  expect_gt(stats::cor(estimate[, "slope"], truth$slope[used]), 0.95)
  blocks <- run_simulation(sim_methyl_counts(n_units = 600,
                                             dmc_share = 1),
                           block_experiment(10, 2, seed = 5))
  truth <- SummarizedExperiment::rowData(blocks)
  used <- pmin(truth$mu_a, truth$mu_b) > 0.05 &
    pmax(truth$mu_a, truth$mu_b) < 0.95
  col_data <- SummarizedExperiment::colData(blocks)
  designs <- block_designs(col_data$block, col_data$group)
  estimate <- fit_units(
    SummarizedExperiment::assay(blocks, "methylated")[used, ],
    SummarizedExperiment::assay(blocks, "coverage")[used, ], designs$full
  )
  effect <- stats::qlogis(truth$mu_b[used]) - stats::qlogis(truth$mu_a[used])
  expect_lt(abs(mean(estimate[, "group"] - effect)), 0.05)
  expect_gt(stats::cor(estimate[, "group"], effect), 0.95)
})

test_that("the quasi-binomial F test holds its level without signal", {
  checks <- list(
    time = time_course_experiment(0:4, 3, seed = 6),
    blocks = block_experiment(3, 3, seed = 6, depth_log_sd = 0.3),
    paired = paired_experiment(4, seed = 6)
  )
  for (name in names(checks)) {
    dataset <- run_simulation(sim_iso_usage(design_tx(400), replicas = 1,
                                            dtu_fraction = 0),
                              checks[[name]])
    col_data <- as.data.frame(SummarizedExperiment::colData(dataset))
    designs <- switch(name,
                      time = time_designs(col_data$scaled_time),
                      blocks = block_designs(col_data$block,
                                             col_data$group),
                      paired = block_designs(col_data$donor,
                                             col_data$group))
    units <- usage_units(dataset)
    p_value <- quasi_f_pvalues(units$y, units$m, designs$full,
                               designs$reduced)
    rate <- mean(p_value < 0.05, na.rm = TRUE)
    expect_gt(rate, 0.02)
    expect_lt(rate, 0.09)
  }
})
