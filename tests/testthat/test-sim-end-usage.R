# File: test-sim-end-usage.R
# Purpose: Properties of sqanti_end_pools() and SimEndUsage: pools from
#   a SQANTI3 classification, PAS layout, APA truth, artefacts and end
#   metrics.
# Version: 1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17

sample_classification <- system.file(
  "extdata", "sqanti3_classification_sample.txt.gz", package = "IsoMethSim"
)

end_tx <- function(n_genes = 300) {
  tx <- utils::read.delim(system.file("extdata", "tutorial_tx.tsv.gz",
                                      package = "IsoMethSim"))
  names(tx)[1] <- "tx"
  result <- tx[tx$gene %in% unique(tx$gene)[seq_len(n_genes)], ]
  return(result)
}

test_that("sqanti_end_pools splits FSM ends and monoexonic intron models", {
  pools <- sqanti_end_pools(sample_classification)
  expect_identical(vapply(pools, nrow, integer(1)),
                   c(true = 250L, artefact = 100L))
  expect_identical(names(pools$true),
                   c("perc_a", "within_site", "site_distance", "motif"))
  expect_type(pools$true$within_site, "logical")
  expect_gt(mean(pools$artefact$perc_a >= 60, na.rm = TRUE),
            mean(pools$true$perc_a >= 60, na.rm = TRUE))
  bad <- withr_tempdir()
  path <- file.path(bad, "classification.txt")
  utils::write.table(data.frame(isoform = c("a", "a"),
                                structural_category = "x"), path,
                     sep = "\t", quote = FALSE, row.names = FALSE)
  expect_error(sqanti_end_pools(path), "lacks the columns")
  expect_error(sqanti_end_pools(file.path(bad, "missing.txt")), "Missing")
})

test_that("SimEndUsage adds clusters, artefacts and metrics", {
  dataset <- run_simulation(
    sim_end_usage(end_tx(), replicas = 1, artefacts = "shifted"),
    two_group_experiment(3, seed = 1)
  )
  row_data <- SummarizedExperiment::rowData(dataset)
  genes <- S4Vectors::metadata(dataset)$genes
  isoforms <- row_data[!row_data$is_artefact, ]
  # Without an expression filter all the isoforms are kept.
  expect_identical(nrow(isoforms), nrow(end_tx()))
  expect_equal(sum(row_data$is_artefact), floor(0.3 * nrow(genes)))
  expect_true(all(row_data$cluster[row_data$is_artefact] == -1))
  n_clusters <- tapply(isoforms$cluster, isoforms$gene_id, max) + 1
  expect_identical(as.vector(n_clusters[genes$gene]), genes$n_clusters)
  expect_true(all(genes$n_clusters <= 4))
  # A swap within one cluster is not APA, so APA implies DTU.
  expect_true(all(genes$dtu[genes$apa]))
  # Every artefact lies upstream of the proximal cluster of its gene.
  proximal <- isoforms[isoforms$cluster == 0, ]
  art <- row_data[row_data$is_artefact, ]
  near <- proximal$pas[match(art$gene_id, proximal$gene_id)]
  upstream <- ifelse(art$strand == "+", near - art$pas, art$pas - near)
  expect_true(all(upstream > 250 & upstream < 3100))
  expect_true(all(c("perc_a", "within_site", "site_distance", "motif") %in%
                    names(row_data)))
  rate <- S4Vectors::metadata(dataset)$artefact_rate
  expect_gt(mean(log(rate[4:6])) - mean(log(rate[1:3])), 0)
})

test_that("SimEndUsage keeps the isoform truth of SimIsoUsage", {
  tx <- end_tx(100)
  ends <- run_simulation(sim_end_usage(tx, replicas = 1),
                         two_group_experiment(2, seed = 7))
  usage <- run_simulation(sim_iso_usage(tx, replicas = 1, min_mean = 0,
                                        min_tx = 1),
                          two_group_experiment(2, seed = 7))
  isoforms <- !SummarizedExperiment::rowData(ends)$is_artefact
  expect_identical(SummarizedExperiment::assay(ends)[isoforms, ],
                   SummarizedExperiment::assay(usage))
  expect_error(run_simulation(sim_end_usage(tx, replicas = 1),
                              paired_experiment(2, seed = 1)),
               "two-group")
  expect_error(sim_end_usage(tx, artefacts = "odd"), "balanced")
  expect_error(sim_end_usage(tx, pools = list()), "sqanti_end_pools")
})
