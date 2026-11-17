# File: fit_reference.R
# Purpose: Estimate the parameters of the simulators from a real dataset,
#   so that a simulation looks like it: transcript means, between-sample
#   dispersion and library sizes for SimIsoUsage, and the distribution
#   of rho and the coverage profile for SimMethylCounts. The log-normal
#   spread of the dispersion or of rho is fitted by simulated moments,
#   so that the noise of the per-unit estimates cancels out.
# Version: 0.1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17

# Quantiles of the per-unit estimates matched by the simulated moments.
FIT_QUANTILES <- c(0.1, 0.25, 0.5, 0.75, 0.9)
# Coarse grids of the log-normal mean and log-sd searched by the fit,
# and the step of the fine grid around the best coarse pair.
FIT_LOG_MEAN_GRID <- seq(-7, -0.5, by = 0.5)
FIT_LOG_SD_GRID <- seq(0.1, 2.6, by = 0.5)
FIT_FINE_STEP <- 0.1
# Random stream of the simulated moments (see with_stream) and the seed
# used with it, so that a fit does not touch the session generator.
FIT_STREAM <- 900
FIT_SEED <- 20261117

#' Fit a log-normal by simulated moments
#'
#' Searches a coarse grid of log-mean and log-sd, then a fine grid
#' around its best pair, for the pair whose simulated per-unit estimates
#' have the quantiles closest (sum of squares) to the observed ones. The
#' same random draws are used for every pair (common random numbers), so
#' the search is smooth.
#'
#' @param observed `numeric`. Per-unit estimates of the real data.
#' @param simulate_estimates `function`. Takes the per-unit true values
#'   and returns the per-unit estimates of simulated data.
#' @param n_units `numeric(1)`. Number of units of the simulation.
#' @return `numeric(2)`. Fitted `log_mean` and `log_sd`.
#' @keywords internal
simulated_moments <- function(observed, simulate_estimates, n_units) {
  target <- stats::quantile(observed, FIT_QUANTILES, na.rm = TRUE)
  z <- stats::rnorm(n_units)
  sim_state <- get(".Random.seed", envir = globalenv())
  search <- function(grid) {
    loss <- vapply(seq_len(nrow(grid)), function(i) {
      assign(".Random.seed", sim_state, envir = globalenv()) # nolint
      values <- exp(grid$log_mean[i] + grid$log_sd[i] * z)
      estimates <- simulate_estimates(values)
      sum((stats::quantile(estimates, FIT_QUANTILES, na.rm = TRUE) -
             target)^2)
    }, numeric(1))
    grid[which.min(loss), ]
  }
  coarse <- search(expand.grid(log_mean = FIT_LOG_MEAN_GRID,
                               log_sd = FIT_LOG_SD_GRID))
  offsets <- seq(-0.5, 0.5, by = FIT_FINE_STEP)
  fine <- search(expand.grid(log_mean = coarse$log_mean + offsets,
                             log_sd = pmax(coarse$log_sd + offsets,
                                           FIT_FINE_STEP)))
  result <- c(log_mean = fine$log_mean, log_sd = fine$log_sd)
  return(result)
}

#' Fit the isoform usage simulator to real transcript counts
#'
#' Estimates the transcript means at the depth of the data (counts per
#' library scaled to the mean library), the spread of the library sizes
#' and the log-normal distribution of the gene dispersion of
#' [SimIsoUsage-class], by simulated moments on the median moment
#' dispersion of the transcripts of every gene. The samples should come
#' from one condition, so that the dispersion is biological and not a
#' group effect. The result plugs into [sim_iso_usage()].
#'
#' @param counts `matrix` (numeric). Transcript counts, transcripts x
#'   samples, with row names; at least 3 samples.
#' @param tx2gene `data.frame`. Columns `isoform_id` and `gene_id`.
#' @param min_mean `numeric(1)`. Minimum mean count of a transcript to
#'   enter the reference.
#' @return `list`. `transcripts` (`data.frame`: `tx`, `gene`, `mu`) and
#'   `params` (`replicas`, `depth`, `phi_mean`, `phi_log_sd`,
#'   `lib_log_sd`), to use as
#'   `do.call(sim_iso_usage, c(list(fit$transcripts), fit$params))`.
#' @examples
#' set.seed(1)
#' counts <- matrix(rnbinom(600 * 12, mu = 50, size = 10), nrow = 600,
#'                  dimnames = list(sprintf("t%d", 1:600),
#'                                  sprintf("s%d", 1:12)))
#' tx2gene <- data.frame(isoform_id = rownames(counts),
#'                       gene_id = sprintf("g%d", rep(1:200, each = 3)))
#' \donttest{
#' fit <- fit_usage_reference(counts, tx2gene)
#' fit$params
#' }
#' @export
fit_usage_reference <- function(counts, tx2gene, min_mean = 1) {
  check_transcript_input(counts, tx2gene)
  if (ncol(counts) < 3) {
    stop("At least 3 samples are needed to estimate a dispersion.")
  }
  counts <- counts[rowMeans(counts) >= min_mean, , drop = FALSE]
  gene <- tx2gene$gene_id[match(rownames(counts), tx2gene$isoform_id)]
  code <- match(gene, unique(gene))
  library <- colSums(counts)
  scale <- library / mean(library)
  mu <- rowMeans(sweep(counts, 2, scale, "/"))
  gene_log_sd <- iso_usage_defaults()$gene_log_sd
  # The same estimator on the real and on the simulated counts: the
  # median over the transcripts of a gene of the moment dispersion.
  estimate <- function(x) {
    normalised <- sweep(x, 2, scale, "/")
    means <- rowMeans(normalised)
    variances <- rowSums((normalised - means)^2) / (ncol(x) - 1)
    dispersion <- (variances - means) / means^2
    as.vector(tapply(dispersion, code, stats::median))
  }
  simulate <- function(phi_gene) {
    # Gamma-Poisson counts of SimIsoUsage: gene dispersion plus the
    # technical term, a gene scale per sample and the library factor.
    gene_scale <- matrix(exp(stats::rnorm(max(code) * ncol(counts), 0,
                                          gene_log_sd)), nrow = max(code))
    mean <- mu * gene_scale[code, , drop = FALSE] *
      matrix(scale, nrow = length(mu), ncol = ncol(counts), byrow = TRUE)
    phi <- phi_gene[code] + 1 / (mu + 1)
    lam <- stats::rgamma(length(mean), shape = 1 / phi, scale = mean * phi)
    estimate(matrix(stats::rpois(length(lam), lam), nrow = length(mu)))
  }
  fitted <- with_stream(FIT_SEED, FIT_STREAM, simulated_moments(
    estimate(counts), simulate, max(code)
  ))
  result <- list(
    transcripts = data.frame(tx = rownames(counts), gene = gene, mu = mu),
    params = list(replicas = 1, depth = 1,
                  phi_mean = exp(fitted[["log_mean"]] +
                                   fitted[["log_sd"]]^2 / 2),
                  phi_log_sd = fitted[["log_sd"]],
                  lib_log_sd = stats::sd(log(library)))
  )
  return(result)
}

#' Method of moments estimate of rho per CpG
#'
#' With p the pooled level, the beta-binomial gives
#' `E[(p_s - p)^2 m_s / (p (1 - p))] = 1 + (m_s - 1) rho`, so rho is the
#' mean excess of that ratio over the mean coverage minus one. The
#' estimate is not bounded and can be negative.
#'
#' @param y,m `matrix`. Methylated and total reads, CpGs x samples.
#' @param p_bar `numeric`. Pooled level of every CpG.
#' @return `numeric`. rho estimate of every CpG.
#' @keywords internal
moment_rho <- function(y, m, p_bar) {
  n <- ncol(y)
  ratio <- rowMeans((y / m - p_bar)^2 * m) / (p_bar * (1 - p_bar)) *
    n / (n - 1)
  result <- (ratio - 1) / (rowMeans(m) - 1)
  return(result)
}

#' Fit the methylation simulator to real read-level counts
#'
#' Estimates the coverage profile (median and log-sd of the CpG level,
#' range of the library factors and CV of the local noise beyond
#' Poisson) and the log-normal distribution of rho of the beta-binomial
#' regimes, by simulated moments on the moment estimates of rho of the
#' CpGs with a pooled level in (0.05, 0.95). The samples should come
#' from one condition.
#'
#' @param methylated `matrix` (numeric). Methylated reads, CpGs x
#'   samples.
#' @param coverage `matrix` (numeric). Total reads, same dimensions.
#' @param min_coverage `numeric(1)`. Coverage a CpG needs in every
#'   sample to enter the fit.
#' @return `list`. Parameters for [sim_methyl_counts()]: `profile` (a
#'   list with `median`, `log_sd`, `lib`, `cv`), `log_rho_mean` and
#'   `log_rho_sd`.
#' @examples
#' dataset <- run_simulation(sim_methyl_counts(n_units = 2000),
#'                           two_group_experiment(3, seed = 1))
#' \donttest{
#' fit <- fit_methyl_reference(
#'   SummarizedExperiment::assay(dataset, "methylated"),
#'   SummarizedExperiment::assay(dataset, "coverage")
#' )
#' fit$log_rho_mean
#' }
#' @export
fit_methyl_reference <- function(methylated, coverage, min_coverage = 5) {
  stopifnot(is.matrix(methylated), is.matrix(coverage),
            identical(dim(methylated), dim(coverage)), ncol(coverage) >= 3)
  kept <- rowSums(coverage >= min_coverage) == ncol(coverage)
  y <- methylated[kept, , drop = FALSE]
  m <- coverage[kept, , drop = FALSE]
  library <- apply(m, 2, stats::median)
  library <- library / exp(mean(log(library)))
  level <- rowMeans(sweep(m, 2, library, "/"))
  expected <- outer(level, library)
  # Variance of the coverage over its expectation beyond Poisson.
  excess <- ((m - expected)^2 - expected) / expected^2
  p_bar <- rowSums(y) / rowSums(m)
  usable <- p_bar > 0.05 & p_bar < 0.95
  m_use <- m[usable, , drop = FALSE]
  p_use <- p_bar[usable]
  simulate <- function(rho) {
    rho <- pmin(rho, METH_RHO_CAP)
    tau <- (1 - rho) / rho
    prob <- stats::rbeta(length(m_use), p_use * tau, (1 - p_use) * tau)
    y_sim <- matrix(stats::rbinom(length(m_use), m_use, prob),
                    nrow = nrow(m_use))
    moment_rho(y_sim, m_use, rowSums(y_sim) / rowSums(m_use))
  }
  fitted <- with_stream(FIT_SEED, FIT_STREAM, simulated_moments(
    moment_rho(y[usable, , drop = FALSE], m_use, p_use), simulate,
    nrow(m_use)
  ))
  result <- list(
    profile = list(median = stats::median(level),
                   log_sd = stats::sd(log(level)),
                   lib = range(library), cv = sqrt(max(mean(excess), 1e-4))),
    log_rho_mean = fitted[["log_mean"]],
    log_rho_sd = fitted[["log_sd"]]
  )
  return(result)
}
