# File: check_real_sets.R
# Purpose: Rebuild with IsoMethSim some of the real semisimulated datasets of
#   tappAS 2 (GTEx adrenal gland as satuRn, Nagura and TEMRA with
#   wp18n_nagura_sets.R) and compare the three exported files with the
#   original ones. Runs on Garnatxa.
#   Usage: Rscript dev/check_real_sets.R BENCH_DIR OUT_DIR
#   (BENCH_DIR: ~/tappas_bench)
# Version: 1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17

suppressPackageStartupMessages(library(IsoMethSim))

#' Read a population in the format of wp18e_external.py.
#'
#' @param set_dir `character(1)`. Folder with counts.tsv.gz and
#'   meta.tsv.gz (transcript, gene).
#' @return `list`. `counts` (`matrix`) and `tx2gene` (`data.frame`).
read_population <- function(set_dir) {
  stopifnot(dir.exists(set_dir))
  table <- read.delim(gzfile(file.path(set_dir, "counts.tsv.gz")),
                      check.names = FALSE)
  meta <- read.delim(gzfile(file.path(set_dir, "meta.tsv.gz")),
                     check.names = FALSE)
  meta <- meta[match(table$transcript, meta$transcript), ]
  counts <- as.matrix(table[, -1])
  rownames(counts) <- table$transcript
  result <- list(counts = counts,
                 tx2gene = data.frame(isoform_id = meta$transcript,
                                      gene_id = meta$gene))
  return(result)
}

#' Read the GTEx adrenal gland subset of wp18k_gtex_sets.R.
#'
#' @param path `character(1)`. Tab-separated transcript_id, gene_id and
#'   one column per sample.
#' @return `list`. `counts` (`matrix`) and `tx2gene` (`data.frame`).
read_gtex <- function(path) {
  stopifnot(file.exists(path))
  table <- read.delim(path, check.names = FALSE)
  counts <- as.matrix(table[, -(1:2)])
  rownames(counts) <- table$transcript_id
  result <- list(counts = counts,
                 tx2gene = data.frame(isoform_id = table$transcript_id,
                                      gene_id = table$gene_id))
  return(result)
}

#' Compare the files of a rebuilt dataset with the original ones.
#'
#' @param new_dir,old_dir `character(1)`. Folders to compare.
#' @return `character(1)`. "identical" or the names of the files that
#'   differ.
compare_dirs <- function(new_dir, old_dir) {
  files <- c("counts.tsv.gz", "design.tsv", "meta.tsv.gz")
  same <- vapply(files, function(file) {
    identical(readLines(file.path(new_dir, file)),
              readLines(file.path(old_dir, file)))
  }, logical(1))
  result <- if (all(same)) "identical" else
    paste(files[!same], collapse = ",")
  return(result)
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 2) {
    stop("Usage: Rscript dev/check_real_sets.R BENCH_DIR OUT_DIR")
  }
  bench <- args[1]
  out <- args[2]
  gtex <- read_gtex(file.path(bench, "wp18/external/GTEx",
                              "gtex_adrenal_counts.tsv"))
  nagura <- read_population(file.path(bench, "wp18/external/sets/nagura"))
  temra <- read_population(file.path(bench, "wp18n/temra"))
  sets <- list(gtex = gtex, nagura = nagura, temra = temra)
  # Dataset, population, samples per group, seed and original folder.
  plan <- data.frame(
    name = c("satuRn_gtex_20_rep_1", "gtex_5_rep_4", "gtex_50_rep_8",
             "nagura_semi_12_rep_1", "nagura_semi_30_rep_5",
             "temra_semi_3_rep_1", "temra_semi_7_rep_20"),
    population = c("gtex", "gtex", "gtex", "nagura", "nagura", "temra",
                   "temra"),
    size = c(20, 5, 50, 12, 30, 3, 7),
    seed = c(1, 101, 115, 112001, 130005, 203001, 207020),
    original = c("wp18/external/wp18k_gtex/check_gtex_samples_used_20_rep_1",
                 "wp18/external/wp18k_gtex/gtex_samples_used_5_rep_4",
                 "wp18/external/wp18k_gtex/gtex_samples_used_50_rep_8",
                 "wp18n/sets/nagura_semi_12_rep_1",
                 "wp18n/sets/nagura_semi_30_rep_5",
                 "wp18n/sets/temra_semi_3_rep_1",
                 "wp18n/sets/temra_semi_7_rep_20"))
  plan$result <- vapply(seq_len(nrow(plan)), function(i) {
    population <- sets[[plan$population[i]]]
    dataset <- semisim_swap(population$counts, population$tx2gene,
                            plan$size[i], plan$seed[i])
    new_dir <- file.path(out, plan$name[i])
    write_benchmark(dataset, new_dir)
    compare_dirs(new_dir, file.path(bench, plan$original[i]))
  }, character(1))
  print(plan[, c("name", "size", "seed", "result")], row.names = FALSE)
}

main()
