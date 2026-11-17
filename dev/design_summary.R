# File: design_summary.R
# Purpose: Summary of the checks of the new designs of WP19: for every
#   simulator, check and statistic, the mean over the seeds and its
#   95 % t interval.
#   Usage: Rscript design_summary.R IN_DIR OUT_TSV
# Version: 1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17

#' Summarise the rows of one simulator and check
#'
#' @param rows `data.frame`. One row per seed.
#' @return `data.frame`. One row per statistic: n, mean, sd, ci_low and
#'   ci_high.
summarise_check <- function(rows) {
  stopifnot(is.data.frame(rows), nrow(rows) > 1)
  values <- setdiff(names(rows), c("sim", "check", "seed"))
  result <- do.call(rbind, lapply(values, function(value) {
    x <- rows[[value]][is.finite(rows[[value]])]
    half <- stats::qt(0.975, length(x) - 1) * stats::sd(x) / sqrt(length(x))
    data.frame(sim = rows$sim[1], check = rows$check[1], statistic = value,
               n = length(x), mean = mean(x), sd = stats::sd(x),
               ci_low = mean(x) - half, ci_high = mean(x) + half)
  }))
  return(result)
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 2) {
    stop("Usage: Rscript design_summary.R IN_DIR OUT_TSV")
  }
  files <- list.files(args[1], pattern = "\\.tsv$", full.names = TRUE)
  rows <- lapply(files, utils::read.delim, check.names = FALSE)
  keys <- vapply(rows, function(row) paste(row$sim, row$check), "")
  table <- do.call(rbind, lapply(split(rows, keys), function(part) {
    summarise_check(do.call(rbind, part))
  }))
  utils::write.table(table, args[2], sep = "\t", quote = FALSE,
                     row.names = FALSE)
  cat("files", length(files), "rows", nrow(table), "\n")
}

main()
