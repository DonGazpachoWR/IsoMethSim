# File: test-semisim-units.R
# Purpose: Properties of semisim_shift(), semisim_thin() and
#   pseudobulk() on synthetic populations.
# Version: 0.1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17

#' Synthetic methylation population: beta-binomial reads.
#'
#' @return `list`. `methylated` and `coverage` matrices, 2000 CpGs x 40
#'   samples.
methylation_population <- function() {
  set.seed(7)
  n_units <- 2000
  n_samples <- 40
  level <- stats::rbeta(n_units, 0.6, 0.6)
  m <- matrix(stats::rpois(n_units * n_samples, 30), nrow = n_units)
  p <- matrix(stats::rbeta(n_units * n_samples, level * 20,
                           (1 - level) * 20), nrow = n_units)
  y <- matrix(stats::rbinom(length(m), m, p), nrow = n_units)
  names <- list(sprintf("cpg%d", seq_len(n_units)),
                sprintf("s%02d", seq_len(n_samples)))
  dimnames(m) <- names
  dimnames(y) <- names
  result <- list(methylated = y, coverage = m)
  return(result)
}

test_that("semisim_shift keeps coverage and moves levels as asked", {
  population <- methylation_population()
  dataset <- semisim_shift(population$methylated, population$coverage,
                           n_per_group = 10, seed = 3, frac_units = 0.2)
  y <- SummarizedExperiment::assay(dataset, "methylated")
  m <- SummarizedExperiment::assay(dataset, "coverage")
  truth <- SummarizedExperiment::rowData(dataset)
  expect_identical(m, population$coverage[, colnames(m)])
  expect_true(all(y >= 0 & y <= m))
  expect_equal(mean(truth$differential), 0.2, tolerance = 0.01)
  in_b <- SummarizedExperiment::colData(dataset)$condition == "b"
  level_a <- rowSums(y[, !in_b]) / rowSums(m[, !in_b])
  level_b <- rowSums(y[, in_b]) / rowSums(m[, in_b])
  observed <- (level_b - level_a)[truth$differential]
  target <- truth$shift[truth$differential]
  # Shifts move towards 0.5 and their size matches the target on
  # average (q capped at 1 only near the bounds).
  expected_sign <- ifelse(truth$level[truth$differential] < 0.5, 1, -1)
  expect_true(all(sign(target) == expected_sign))
  expect_lt(abs(mean(observed - target)), 0.02)
  null_y <- y[!truth$differential, ]
  expect_identical(null_y,
                   population$methylated[!truth$differential, colnames(y)])
})

test_that("semisim_thin only lowers counts and matches the fold changes", {
  set.seed(11)
  counts <- matrix(stats::rnbinom(3000 * 30, mu = 200, size = 20),
                   nrow = 3000,
                   dimnames = list(sprintf("g%d", 1:3000),
                                   sprintf("s%02d", 1:30)))
  dataset <- semisim_thin(counts, n_per_group = 12, seed = 5)
  x <- SummarizedExperiment::assay(dataset, "counts")
  truth <- SummarizedExperiment::rowData(dataset)
  expect_true(all(x <= counts[, colnames(x)]))
  in_b <- SummarizedExperiment::colData(dataset)$condition == "b"
  observed <- log2(rowMeans(x[, in_b]) / rowMeans(x[, !in_b]))
  error <- observed[truth$differential] - truth$lfc[truth$differential]
  expect_lt(abs(mean(error)), 0.05)
  expect_lt(stats::sd(error), 0.25)
})

test_that("pseudobulk sums cells by donor and carries donor columns", {
  cells <- matrix(1:24, nrow = 2,
                  dimnames = list(c("t1", "t2"), sprintf("c%d", 1:12)))
  donor <- rep(c("d1", "d2", "d3"), times = c(5, 6, 1))
  cell_data <- data.frame(condition = rep(c("x", "y", "y"),
                                          times = c(5, 6, 1)),
                          cluster = rep(1:2, 6))
  dataset <- pseudobulk(cells, donor, min_cells = 2, cell_data = cell_data)
  summed <- SummarizedExperiment::assay(dataset, "counts")
  expect_identical(colnames(summed), c("d1", "d2"))
  expect_equal(summed[, "d1"], rowSums(cells[, 1:5]))
  col_data <- SummarizedExperiment::colData(dataset)
  expect_identical(col_data$n_cells, c(5L, 6L))
  expect_identical(col_data$condition, c("x", "y"))
  expect_false("cluster" %in% names(col_data))
  expect_error(pseudobulk(cells, donor, min_cells = 20), "No donor")
})

test_that("pseudobulk accepts sparse matrices", {
  skip_if_not_installed("Matrix")
  cells <- Matrix::rsparsematrix(50, 30, density = 0.1,
                                 rand.x = function(n) rpois(n, 3) + 1)
  rownames(cells) <- sprintf("t%d", 1:50)
  donor <- rep(c("a", "b", "c"), each = 10)
  dense <- pseudobulk(as.matrix(cells), donor)
  sparse <- pseudobulk(cells, donor)
  expect_equal(SummarizedExperiment::assay(sparse, "counts"),
               SummarizedExperiment::assay(dense, "counts"))
})

test_that("seeded functions leave the session generator untouched", {
  set.seed(123)
  before <- .Random.seed
  run_simulation(sim_methyl_counts(n_units = 300),
                 two_group_experiment(2, seed = 1))
  counts <- matrix(rpois(200, 20), nrow = 20,
                   dimnames = list(sprintf("g%d", 1:20),
                                   sprintf("s%d", 1:10)))
  set.seed(123)
  semisim_thin(counts, n_per_group = 3, seed = 5)
  expect_identical(.Random.seed, before)
})
