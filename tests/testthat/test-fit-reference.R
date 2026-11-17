# File: test-fit-reference.R
# Purpose: fit_methyl_reference() and fit_usage_reference() recover the
#   parameters of data simulated with known values.
# Version: 0.1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17

test_that("fit_methyl_reference recovers rho and the coverage profile", {
  dataset <- run_simulation(
    sim_methyl_counts(profile = "wgbs", dmc_share = 0, n_units = 15000,
                      log_rho_mean = -2.5, log_rho_sd = 0.5),
    two_group_experiment(8, seed = 9)
  )
  fit <- fit_methyl_reference(
    SummarizedExperiment::assay(dataset, "methylated"),
    SummarizedExperiment::assay(dataset, "coverage")
  )
  expect_equal(fit$log_rho_mean, -2.5, tolerance = 0.3 / 2.5)
  expect_lt(abs(fit$log_rho_sd - 0.5), 0.3)
  expect_equal(fit$profile$median, 15, tolerance = 0.2)
  refit <- run_simulation(do.call(sim_methyl_counts,
                                  c(fit, list(n_units = 2000))),
                          two_group_experiment(3, seed = 1))
  expect_gt(nrow(refit), 1000)
})

test_that("fit_usage_reference recovers the gene dispersion", {
  tx <- utils::read.delim(system.file("extdata", "tutorial_tx.tsv.gz",
                                      package = "IsoMethSim"))
  names(tx)[1] <- "tx"
  tx <- tx[tx$gene %in% unique(tx$gene)[1:1500], ]
  population <- run_simulation(
    sim_iso_usage(tx, replicas = 1, dtu_fraction = 0, de_fraction = 0,
                  phi_mean = 0.1, phi_log_sd = 0.5),
    two_group_experiment(6, seed = 3)
  )
  tx2gene <- data.frame(
    isoform_id = rownames(population),
    gene_id = SummarizedExperiment::rowData(population)$gene_id
  )
  fit <- fit_usage_reference(SummarizedExperiment::assay(population),
                             tx2gene)
  expect_equal(fit$params$phi_mean, 0.1, tolerance = 0.3)
  expect_lt(abs(fit$params$phi_log_sd - 0.5), 0.35)
  simulator <- do.call(sim_iso_usage, c(list(fit$transcripts), fit$params))
  expect_s4_class(simulator, "SimIsoUsage")
  two_samples <- SummarizedExperiment::assay(population)[, 1:2]
  expect_error(fit_usage_reference(two_samples, tx2gene), "At least 3")
})
