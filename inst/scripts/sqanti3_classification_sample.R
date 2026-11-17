# File: sqanti3_classification_sample.R
# Purpose: How inst/extdata/sqanti3_classification_sample.txt.gz was
#   made: a random subsample of the SQANTI3 (version 5) classification
#   of the mouse Iso-Seq data used in the APA calibration of tappAS 2
#   (WP12; Jetzinger et al. data mapped to mm10), with 250 full-splice
#   matches, 100 monoexonic genic intron models and 50 other isoforms,
#   and the columns read by sqanti_end_pools() plus a few descriptive
#   ones.
#   Usage: Rscript sqanti3_classification_sample.R CLASSIFICATION OUT_GZ
# Version: 1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17

# Columns kept in the sample.
KEPT_COLUMNS <- c("isoform", "chrom", "strand", "length", "exons",
                  "structural_category", "subcategory", "associated_gene",
                  "associated_transcript", "perc_A_downstream_TTS",
                  "dist_to_polyA_site", "within_polyA_site",
                  "polyA_motif_found")
# Rows of every kind in the sample.
N_FSM <- 250
N_ARTEFACT <- 100
N_OTHER <- 50

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 2) {
    stop("Usage: Rscript sqanti3_classification_sample.R CLASSIFICATION ",
         "OUT_GZ")
  }
  table <- utils::read.delim(args[1], colClasses = "character",
                             na.strings = character(), quote = "",
                             check.names = FALSE)
  fsm <- which(table$structural_category == "full-splice_match")
  artefact <- which(table$structural_category == "genic_intron" &
                      table$exons == "1")
  other <- setdiff(seq_len(nrow(table)), c(fsm, artefact))
  set.seed(20261117)
  rows <- sort(c(sample(fsm, N_FSM), sample(artefact, N_ARTEFACT),
                 sample(other, N_OTHER)))
  connection <- gzfile(args[2], "w")
  utils::write.table(table[rows, KEPT_COLUMNS], connection, sep = "\t",
                     quote = FALSE, row.names = FALSE)
  close(connection)
  cat("rows", length(rows), "\n")
}

main()
