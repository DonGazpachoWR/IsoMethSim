# File: sim_end.R
# Purpose: Command-line front end of SimEndUsage for the equivalence
#   runs of WP19; writes the counts, ends, end metrics and gene truth
#   that apa_equiv.py reads.
#   Usage: Rscript sim_end.R OUT_DIR N ARTEFACTS SEED POOLS_RDS
# Version: 1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17

suppressPackageStartupMessages(library(IsoMethSim))

#' Write a table as tab-separated text with pandas-style flags
#'
#' @param table `data.frame`. Table to write.
#' @param path `character(1)`. Output file, gzipped.
#' @return `integer(1)`. Number of rows written.
write_table <- function(table, path) {
  stopifnot(is.data.frame(table), is.character(path))
  flags <- vapply(table, is.logical, logical(1))
  table[flags] <- lapply(table[flags], function(x) {
    ifelse(x, "True", "False")
  })
  connection <- gzfile(path, "w")
  utils::write.table(table, connection, sep = "\t", quote = FALSE,
                     row.names = FALSE, na = "")
  close(connection)
  result <- nrow(table)
  return(result)
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 5) {
    stop("Usage: Rscript sim_end.R OUT_DIR N ARTEFACTS SEED POOLS_RDS")
  }
  dataset <- run_simulation(
    sim_end_usage(pools = readRDS(args[5]), artefacts = args[3]),
    two_group_experiment(as.numeric(args[2]), seed = as.numeric(args[4]))
  )
  dir.create(args[1], recursive = TRUE, showWarnings = FALSE)
  row_data <- as.data.frame(SummarizedExperiment::rowData(dataset))
  counts <- SummarizedExperiment::assay(dataset, "counts")
  ids <- rownames(counts)
  write_table(data.frame(transcript = ids, counts, check.names = FALSE),
              file.path(args[1], "counts.tsv.gz"))
  write_table(data.frame(transcript = ids, row_data[, c(
    "gene_id", "chrom", "strand", "pas", "cluster", "is_artefact", "p1",
    "p2", "perc_a", "within_site", "site_distance", "motif"
  )]), file.path(args[1], "ends.tsv.gz"))
  genes <- S4Vectors::metadata(dataset)$genes
  write_table(genes[, c("gene", "dtu", "apa", "n_clusters", "artefact")],
              file.path(args[1], "genes.tsv.gz"))
  cat("ends", nrow(counts), "\n")
}

main()
