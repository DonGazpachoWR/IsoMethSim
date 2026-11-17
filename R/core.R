# File: core.R
# Purpose: Building blocks shared by the parametric simulators: separate
#   random streams per model component, log-normal draws with a fixed
#   mean, sums by group and Dirichlet rows.
# Version: 0.1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17

#' Seed the generator until the calling function returns
#'
#' Sets the seed and registers, in the calling function, the
#' restoration of the previous state of the generator on exit, so that
#' a seeded simulation does not change the random stream of the session.
#'
#' @param seed `numeric(1)`. Seed.
#' @param env `environment`. Frame whose exit restores the state.
#' @return `logical(1)`. `TRUE`, invisibly.
#' @keywords internal
local_seed <- function(seed, env = parent.frame()) {
  stopifnot(is.numeric(seed), length(seed) == 1)
  had_state <- exists(".Random.seed", envir = globalenv())
  old_state <- if (had_state) get(".Random.seed", envir = globalenv())
  restore <- function() {
    if (had_state) {
      assign(".Random.seed", old_state, envir = globalenv()) # nolint
    } else if (exists(".Random.seed", envir = globalenv())) {
      rm(".Random.seed", envir = globalenv())
    }
  }
  # The call carries the function itself, so nothing is added to the
  # calling frame.
  do.call(on.exit, list(as.call(list(restore)), add = TRUE), envir = env)
  set.seed(seed)
  result <- TRUE
  return(invisible(result))
}

#' Evaluate code with its own random stream
#'
#' Seeds the generator from the seed of the experiment and a stream
#' number, evaluates the code and restores the previous state of the
#' generator. Each component of a model (truth, dispersions, library
#' factors...) gets its own stream, so that scenarios with the same seed
#' share the parts they have in common and switching an option on does
#' not change the draws of the other components.
#'
#' @param seed `numeric(1)`. Seed of the experiment.
#' @param stream `numeric(1)`. Stream of the component, 1 to 999.
#' @param code Expression to evaluate.
#' @return The value of `code`.
#' @keywords internal
with_stream <- function(seed, stream, code) {
  stopifnot(is.numeric(seed), is.numeric(stream), stream >= 1,
            stream < 1000)
  had_state <- exists(".Random.seed", envir = globalenv())
  if (had_state) {
    old_state <- get(".Random.seed", envir = globalenv())
  }
  set.seed((seed * 1000 + stream) %% .Machine$integer.max)
  result <- force(code)
  if (had_state) {
    assign(".Random.seed", old_state, envir = globalenv()) # nolint
  }
  return(result)
}

#' Draw log-normal values with a given mean
#'
#' @param n `numeric(1)`. Number of values.
#' @param mean `numeric(1)`. Mean of the values.
#' @param log_sd `numeric(1)`. Standard deviation on the log scale; 0
#'   gives `mean` for every value.
#' @return `numeric`. `n` values with expectation `mean`.
#' @keywords internal
rlnorm_mean <- function(n, mean, log_sd) {
  stopifnot(is.numeric(mean), is.numeric(log_sd), log_sd >= 0)
  result <- mean * exp(log_sd * stats::rnorm(n) - log_sd^2 / 2)
  return(result)
}

#' Sum the rows of a vector or matrix by group
#'
#' @param values `numeric` or `matrix`. Values, one row per unit.
#' @param code `integer`. Group (1 to `n_groups`) of every unit.
#' @param n_groups `integer(1)`. Number of groups.
#' @return `matrix`. One row per group, in group order, with the columns
#'   of `values`; groups without units get zeros.
#' @keywords internal
group_sums <- function(values, code, n_groups) {
  values <- as.matrix(values)
  stopifnot(is.numeric(values), length(code) == nrow(values))
  result <- matrix(0, nrow = n_groups, ncol = ncol(values))
  sums <- rowsum(values, code, reorder = TRUE)
  result[as.integer(rownames(sums)), ] <- sums
  return(result)
}

#' Draw one Dirichlet vector per row
#'
#' @param alpha `matrix` (numeric, positive). Concentrations, one row
#'   per vector.
#' @return `matrix`. Same dimensions, rows summing to 1.
#' @keywords internal
rdirichlet_rows <- function(alpha) {
  stopifnot(is.matrix(alpha), all(alpha > 0))
  draws <- matrix(stats::rgamma(length(alpha), alpha), nrow = nrow(alpha))
  result <- draws / rowSums(draws)
  return(result)
}
