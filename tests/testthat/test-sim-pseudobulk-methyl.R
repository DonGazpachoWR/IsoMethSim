# File: test-sim-pseudobulk-methyl.R
# Purpose: Properties of SimPseudobulk and SimMethylCounts and of the
#   methylation export.
# Version: 0.1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17

small_tx <- function() {
  tx <- utils::read.delim(system.file("extdata", "tutorial_tx.tsv.gz",
                                      package = "IsoMethSim"))
  names(tx)[1] <- "tx"
  result <- tx[tx$gene %in% unique(tx$gene)[1:200], ]
  return(result)
}

test_that("SimPseudobulk nests cells in donors with the group truth", {
  dataset <- run_simulation(sim_pseudobulk(small_tx(), mean_cells = 30,
                                           min_cells = 10),
                            two_group_experiment(3, seed = 4))
  cells <- SummarizedExperiment::colData(dataset)
  expect_setequal(unique(cells$donor), c(paste0("A_", 1:3),
                                         paste0("B_", 1:3)))
  expect_true(all(table(cells$donor) >= 10))
  expect_identical(cells$group, substr(cells$donor, 1, 1))
  row_data <- SummarizedExperiment::rowData(dataset)
  genes <- S4Vectors::metadata(dataset)$genes
  changed <- tapply(abs(row_data$prop_b - row_data$prop_a),
                    row_data$gene_id, max)
  expect_identical(genes$dtu, as.vector(changed[genes$gene]) > 1e-9)
  donors <- pseudobulk(SummarizedExperiment::assay(dataset), cells$donor,
                       cell_data = data.frame(group = cells$group))
  expect_identical(ncol(donors), 6L)
  expect_equal(sum(SummarizedExperiment::assay(donors)),
               sum(SummarizedExperiment::assay(dataset)))
})

test_that("SimMethylCounts keeps covered CpGs and its truth is coherent", {
  for (regime in c("bb", "bbconst", "flat", "mix")) {
    dataset <- run_simulation(
      sim_methyl_counts(regime = regime, n_units = 3000),
      two_group_experiment(3, seed = 2)
    )
    y <- SummarizedExperiment::assay(dataset, "methylated")
    m <- SummarizedExperiment::assay(dataset, "coverage")
    truth <- SummarizedExperiment::rowData(dataset)
    expect_true(all(m >= 5), label = regime)
    expect_true(all(y >= 0 & y <= m), label = regime)
    expect_identical(truth$dmc, truth$mu_a != truth$mu_b, label = regime)
    # The shift goes towards the centre and may cross it.
    upwards <- truth$mu_b > truth$mu_a
    expect_identical(upwards[truth$dmc], truth$mu_a[truth$dmc] < 0.5,
                     label = regime)
    duplicated_reads <- regime %in% c("flat", "mix")
    expect_identical(all(S4Vectors::metadata(dataset)$dup > 0),
                     duplicated_reads, label = regime)
  }
})

test_that("spatial layouts give DMRs and a null dataset has no DMC", {
  for (spatial in c("region", "dmr", "soft", "mixed")) {
    dataset <- run_simulation(
      sim_methyl_counts(spatial = spatial, n_units = 5000),
      two_group_experiment(3, seed = 3)
    )
    truth <- SummarizedExperiment::rowData(dataset)
    expect_true(all(diff(truth$position) > 0), label = spatial)
    expect_gt(sum(truth$dmc), 0)
  }
  null_set <- run_simulation(sim_methyl_counts(dmc_share = 0,
                                               n_units = 3000),
                             two_group_experiment(3, seed = 3))
  expect_false(any(SummarizedExperiment::rowData(null_set)$dmc))
})

test_that("long reads add call errors and the export has WP18p tables", {
  dataset <- run_simulation(sim_methyl_counts(profile = "lr",
                                              n_units = 2000),
                            two_group_experiment(2, seed = 1))
  error <- S4Vectors::metadata(dataset)$call_error
  expect_length(error, 4)
  expect_true(all(error >= 0.03 & error <= 0.07))
  out_dir <- withr_tempdir()
  expect_identical(write_methylation_dataset(dataset, out_dir),
                   nrow(dataset))
  header <- readLines(gzfile(file.path(out_dir, "meth.tsv.gz")), n = 1)
  expected <- paste(c("test", "pos", "m_A_1", "y_A_1", "m_A_2", "y_A_2",
                      "m_B_1", "y_B_1", "m_B_2", "y_B_2"), collapse = "\t")
  expect_identical(header, expected)
  expect_error(sim_methyl_counts(regime = "x"), "Unknown regime")
})
