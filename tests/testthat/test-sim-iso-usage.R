# File: test-sim-iso-usage.R
# Purpose: Properties of SimIsoUsage on a subset of the tutorial genes:
#   reproducibility, shared truth across scenarios, filter, truth
#   tables, equivalence classes and export to the WP08 format.
# Version: 0.1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17

#' Small reference: the first 300 tutorial genes and their features.
#'
#' @return `list`. `transcripts` and `features` data.frames.
small_reference <- function() {
  tx <- utils::read.delim(system.file("extdata", "tutorial_tx.tsv.gz",
                                      package = "IsoMethSim"))
  names(tx)[1] <- "tx"
  genes <- unique(tx$gene)[1:300]
  tx <- tx[tx$gene %in% genes, ]
  feats <- utils::read.delim(system.file("extdata",
                                         "tutorial_features.tsv.gz",
                                         package = "IsoMethSim"))
  result <- list(transcripts = tx, features = feats[feats$tx %in% tx$tx, ])
  return(result)
}

reference <- small_reference()

simulate_small <- function(seed = 1, n = 3, ...) {
  simulator <- sim_iso_usage(reference$transcripts, reference$features,
                             replicas = 2, ...)
  result <- run_simulation(simulator, two_group_experiment(n, seed))
  return(result)
}

test_that("the same seed gives the same dataset", {
  expect_identical(simulate_small(seed = 3), simulate_small(seed = 3))
  expect_false(identical(
    SummarizedExperiment::assay(simulate_small(seed = 3)),
    SummarizedExperiment::assay(simulate_small(seed = 4))
  ))
})

test_that("scenarios with the same seed share the truth", {
  plain <- S4Vectors::metadata(simulate_small(seed = 5))$genes
  noisy <- S4Vectors::metadata(simulate_small(
    seed = 5, ambiguity = TRUE, overdispersion = "mix",
    lib_range = c(0.5, 2)
  ))$genes
  common <- intersect(plain$gene, noisy$gene)
  expect_gt(length(common), 0.9 * nrow(plain))
  expect_identical(plain$dtu_type[match(common, plain$gene)],
                   noisy$dtu_type[match(common, noisy$gene)])
})

test_that("kept genes have two or more expressed transcripts", {
  dataset <- simulate_small()
  counts <- SummarizedExperiment::assay(dataset)
  row_data <- SummarizedExperiment::rowData(dataset)
  expect_true(all(rowMeans(counts) >= 1))
  expect_true(all(table(row_data$gene_id) >= 2))
  sums <- tapply(row_data$p1, row_data$gene_id, sum)
  expect_equal(as.vector(sums), rep(1, length(sums)))
  genes <- S4Vectors::metadata(dataset)$genes
  changed <- tapply(abs(row_data$p2 - row_data$p1), row_data$gene_id, max)
  expect_identical(genes$dtu, as.vector(changed[genes$gene]) > 1e-9)
})

test_that("classes group features with the same or complementary sets", {
  meta <- S4Vectors::metadata(simulate_small())
  inc <- meta$class_inc
  # A canonical set never contains the first kept isoform of the gene
  # and never covers the whole gene.
  sets <- split(inc$tx, inc$class)
  expect_true(all(lengths(sets) >= 1))
  expect_setequal(names(sets), meta$classes$class)
  expect_true(all(meta$features$class %in% meta$classes$class))
  flipped <- meta$features[meta$features$flip, ]
  plain <- meta$features[!meta$features$flip, ]
  delta_class <- meta$classes$delta_u[match(plain$class,
                                            meta$classes$class)]
  expect_equal(plain$delta_u, delta_class)
  delta_flip <- meta$classes$delta_u[match(flipped$class,
                                           meta$classes$class)]
  expect_equal(flipped$delta_u, -delta_flip)
})

test_that("heterogeneity marks only null genes", {
  dataset <- simulate_small(seed = 2, n = 4, hetero = 0.5)
  genes <- S4Vectors::metadata(dataset)$genes
  expect_true(any(genes$het))
  expect_false(any(genes$het & genes$dtu))
})

test_that("ambiguity gives overdispersion of at least 1", {
  dataset <- simulate_small(ambiguity = TRUE)
  od <- SummarizedExperiment::rowData(dataset)$od
  expect_true(all(od >= 1))
  expect_gt(stats::median(od), 1.1)
})

test_that("write_usage_dataset writes the six WP08 tables", {
  dataset <- simulate_small(hetero = 0.3)
  out_dir <- withr_tempdir()
  n_tx <- write_usage_dataset(dataset, out_dir)
  expect_identical(n_tx, nrow(dataset))
  genes <- utils::read.delim(gzfile(file.path(out_dir, "genes.tsv.gz")))
  expect_identical(names(genes), c("gene", "dtu", "dtu_type", "de_fold",
                                   "het"))
  expect_true(all(genes$dtu %in% c("True", "False")))
  header <- readLines(gzfile(file.path(out_dir, "counts.tsv.gz")), n = 1)
  expect_identical(header, paste(c("tx", colnames(dataset)),
                                 collapse = "\t"))
})

test_that("bad parameters fail", {
  expect_error(sim_iso_usage(reference$transcripts, dispersion = "x"),
               "dispersion")
  expect_error(sim_iso_usage(reference$transcripts, foo = 1),
               "Unknown parameters")
  expect_error(sim_iso_usage(reference$transcripts, hetero = 2), "hetero")
})
