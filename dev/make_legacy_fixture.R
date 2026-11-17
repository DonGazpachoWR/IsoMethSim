# File: make_legacy_fixture.R
# Purpose: Freeze the output of the original satuRn-style semisimulation
#   of tappAS 2 (benchmark_set() of wp18k_gtex_sets.R and write_dataset()
#   of wp18e_export_saturn.R) on a synthetic count matrix, so that the
#   tests of IsoMethSim can check that semisim_swap() and write_benchmark()
#   reproduce it exactly. Run from the package root:
#   Rscript dev/make_legacy_fixture.R LEGACY_DIR
#   (LEGACY_DIR: folder with wp18k_gtex_sets.R and wp18e_export_saturn.R)
# Version: 1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17

suppressPackageStartupMessages(library(edgeR))

# Seed of the synthetic input matrix.
INPUT_SEED <- 20261117
# Genes, samples and maximum transcripts per gene of the input.
N_GENES <- 150
N_SAMPLES <- 30
MAX_TX <- 5
# Datasets to freeze: samples per condition and seed.
CASES <- data.frame(size = c(5, 10, 3), seed = c(1, 101, 100007))
# Fixture written by this script.
FIXTURE <- "tests/testthat/fixtures/legacy_swap.rds"

#' Simulate a synthetic transcript count matrix.
#'
#' Transcript means are log-normal and counts negative binomial, with
#' some low transcripts so that the edgeR filter removes part of them.
#'
#' @return `list`. `counts` (`matrix`, transcripts x samples) and
#'   `tx_info` (`data.frame`, `isoform_id`, `gene_id`).
synthetic_input <- function() {
  set.seed(INPUT_SEED)
  n_tx <- sample(seq_len(MAX_TX), N_GENES, replace = TRUE)
  gene_id <- rep(sprintf("G%03d", seq_len(N_GENES)), n_tx)
  isoform_id <- sprintf("T%04d", seq_along(gene_id))
  means <- exp(rnorm(length(gene_id), mean = 3, sd = 1.5))
  counts <- matrix(rnbinom(length(means) * N_SAMPLES,
                           mu = rep(means, N_SAMPLES), size = 5),
                   ncol = N_SAMPLES)
  dimnames(counts) <- list(isoform_id, sprintf("S%02d", seq_len(N_SAMPLES)))
  result <- list(counts = counts,
                 tx_info = data.frame(isoform_id = isoform_id,
                                      gene_id = gene_id))
  return(result)
}

#' Read back the three files of write_dataset() as text lines.
#'
#' @param out_dir `character(1)`. Folder written by write_dataset().
#' @return `list`. One `character` vector per file.
read_files <- function(out_dir) {
  stopifnot(is.character(out_dir), dir.exists(out_dir))
  files <- c("counts.tsv.gz", "design.tsv", "meta.tsv.gz")
  result <- setNames(lapply(file.path(out_dir, files), readLines), files)
  return(result)
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 1) {
    stop("Usage: Rscript dev/make_legacy_fixture.R LEGACY_DIR")
  }
  source(file.path(args[1], "wp18k_gtex_sets.R"))
  source(file.path(args[1], "wp18e_export_saturn.R"))
  input <- synthetic_input()
  cases <- lapply(seq_len(nrow(CASES)), function(i) {
    dataset <- benchmark_set(input$counts, input$tx_info, CASES$size[i],
                             CASES$seed[i])
    out_dir <- file.path(tempdir(), sprintf("case_%d", i))
    write_dataset(dataset, out_dir)
    list(size = CASES$size[i], seed = CASES$seed[i], dataset = dataset,
         files = read_files(out_dir))
  })
  dir.create(dirname(FIXTURE), recursive = TRUE, showWarnings = FALSE)
  saveRDS(list(input = input, cases = cases), FIXTURE)
  cat("Fixture written:", FIXTURE, "\n")
  for (case in cases) {
    cat("size", case$size, "seed", case$seed, "transcripts",
        nrow(case$dataset$data), "swapped",
        sum(case$dataset$metaInfo$txSwapped), "\n")
  }
}

main()
