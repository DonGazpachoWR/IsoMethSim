# File: helper-tempdir.R
# Purpose: Test helpers of IsoMethSim.
# Version: 0.1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17

#' Create an empty temporary folder that is deleted after the test.
#'
#' @param env `environment`. Frame whose exit deletes the folder.
#' @return `character(1)`. Path of the folder.
withr_tempdir <- function(env = parent.frame()) {
  result <- tempfile("IsoMethSim_")
  dir.create(result)
  do.call(on.exit, list(substitute(unlink(path, recursive = TRUE),
                                   list(path = result)), add = TRUE),
          envir = env)
  return(result)
}
