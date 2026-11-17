# File: helper-design-glm.R
# Purpose: Binomial and quasi-binomial fits per unit for the checks of
#   the paired, time-course and block designs (test-designs.R and
#   dev/design_checks.R): recovery of the logit coefficients and null
#   rejection rate of the quasi-binomial F test.
# Version: 1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17

#' Fit a binomial GLM to one unit
#'
#' @param y `numeric`. Successes of every sample.
#' @param m `numeric`. Totals of every sample.
#' @param x `matrix`. Design, samples x coefficients.
#' @return `list`. Coefficients, deviance, Pearson statistic and
#'   residual degrees of freedom.
fit_unit <- function(y, m, x) {
  stopifnot(length(y) == length(m), nrow(x) == length(y))
  prop <- ifelse(m > 0, y / m, 0)
  fit <- suppressWarnings(stats::glm.fit(x, prop, weights = m,
                                         family = stats::binomial()))
  mu <- fit$fitted.values
  pearson <- sum(ifelse(m > 0, m * (prop - mu)^2 / (mu * (1 - mu)), 0))
  result <- list(coef = fit$coefficients, deviance = fit$deviance,
                 pearson = pearson, df = fit$df.residual)
  return(result)
}

#' Binomial GLM coefficients of every unit
#'
#' @param y,m `matrix`. Successes and totals, units x samples.
#' @param x `matrix`. Design, samples x coefficients.
#' @return `matrix`. Coefficients, units x columns of `x`.
fit_units <- function(y, m, x) {
  stopifnot(is.matrix(y), all(dim(y) == dim(m)), nrow(x) == ncol(y))
  result <- t(vapply(seq_len(nrow(y)), function(i) {
    fit_unit(y[i, ], m[i, ], x)$coef
  }, numeric(ncol(x))))
  colnames(result) <- colnames(x)
  return(result)
}

#' Quasi-binomial F test of nested designs for every unit
#'
#' The dispersion is the Pearson statistic of the full model over its
#' residual degrees of freedom, as anova(test = "F") for the
#' quasi-binomial family. Units whose successes are all 0 or all equal
#' to the totals are not tested.
#'
#' @param y,m `matrix`. Successes and totals, units x samples.
#' @param full,reduced `matrix`. Designs, samples x coefficients, the
#'   reduced one nested in the full one.
#' @return `numeric`. P-value of every unit (`NA` if not tested).
quasi_f_pvalues <- function(y, m, full, reduced) {
  stopifnot(is.matrix(y), all(dim(y) == dim(m)), nrow(full) == ncol(y),
            nrow(reduced) == ncol(y), ncol(reduced) < ncol(full))
  df_test <- ncol(full) - ncol(reduced)
  result <- vapply(seq_len(nrow(y)), function(i) {
    yi <- y[i, ]
    mi <- m[i, ]
    p_value <- NA_real_
    if (any(yi > 0) && any(yi < mi)) {
      big <- fit_unit(yi, mi, full)
      small <- fit_unit(yi, mi, reduced)
      dispersion <- big$pearson / big$df
      statistic <- (small$deviance - big$deviance) / df_test / dispersion
      p_value <- stats::pf(statistic, df_test, big$df, lower.tail = FALSE)
    }
    p_value
  }, numeric(1))
  return(result)
}

#' Design matrices of a time course
#'
#' @param scaled_time `numeric`. Scaled time of every sample.
#' @return `list`. `full` (intercept, s and s^2) and `reduced`
#'   (intercept).
time_designs <- function(scaled_time) {
  stopifnot(is.numeric(scaled_time))
  full <- cbind(intercept = 1, slope = scaled_time, curve = scaled_time^2)
  result <- list(full = full, reduced = full[, 1, drop = FALSE])
  return(result)
}

#' Design matrices of an experiment in blocks
#'
#' @param block `character`. Block of every sample.
#' @param group `character`. Group of every sample; the second level is
#'   tested.
#' @return `list`. `full` (intercept, blocks and group) and `reduced`
#'   (intercept and blocks).
block_designs <- function(block, group) {
  stopifnot(length(block) == length(group))
  blocks <- unique(block)
  dummies <- outer(block, blocks[-1], "==") * 1
  colnames(dummies) <- blocks[-1]
  reduced <- cbind(intercept = 1, dummies)
  full <- cbind(reduced, group = as.numeric(group == unique(group)[2]))
  result <- list(full = full, reduced = reduced)
  return(result)
}

#' Successes and totals of the binary units of an isoform dataset
#'
#' Every transcript against the rest of its gene.
#'
#' @param dataset `SummarizedExperiment`. Output of a SimIsoUsage
#'   simulation.
#' @return `list`. `y` (transcript counts) and `m` (gene totals),
#'   transcripts x samples.
usage_units <- function(dataset) {
  stopifnot(methods::is(dataset, "SummarizedExperiment"))
  counts <- SummarizedExperiment::assay(dataset, "counts")
  gene <- SummarizedExperiment::rowData(dataset)$gene_id
  totals <- rowsum(counts, gene)[gene, , drop = FALSE]
  result <- list(y = counts * 1, m = unname(totals) * 1)
  return(result)
}
