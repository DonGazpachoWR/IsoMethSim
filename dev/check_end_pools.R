# File: check_end_pools.R
# Purpose: Check that sqanti_end_pools() rebuilds from the SQANTI3
#   classification the pools of the WP12 APA calibration
#   (wp12_pools.py) and save them for the equivalence runs of WP19.
#   Usage: Rscript check_end_pools.R CLASSIFICATION POOL_DIR OUT_RDS
# Version: 1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17

suppressPackageStartupMessages(library(IsoMethSim))

#' Read a pool written by wp12_pools.py
#'
#' @param path `character(1)`. Pool table (pandas, True/False flags).
#' @return `data.frame`. The pool with logical flags and the isoforms as
#'   row names.
read_python_pool <- function(path) {
  stopifnot(file.exists(path))
  table <- utils::read.delim(path, colClasses = "character",
                             na.strings = c("", "NaN", "nan"))
  result <- data.frame(perc_a = as.numeric(table$perc_a),
                       within_site = table$within_site == "True",
                       site_distance = as.numeric(table$site_distance),
                       motif = table$motif == "True",
                       row.names = table$transcript)
  return(result)
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 3) {
    stop("Usage: Rscript check_end_pools.R CLASSIFICATION POOL_DIR ",
         "OUT_RDS")
  }
  pools <- sqanti_end_pools(args[1])
  for (name in c("true", "artefact")) {
    python <- read_python_pool(file.path(args[2],
                                         paste0(name, "_ends.tsv.gz")))
    cat(name, "rows", nrow(pools[[name]]), nrow(python),
        "same", isTRUE(all.equal(pools[[name]], python)), "\n")
  }
  saveRDS(pools, args[3])
}

main()
