# File: sim_iso_usage.R
# Purpose: Simulator of isoform and feature usage in bulk two-group
#   experiments, ported from the WP08 simulation of tappAS 2
#   (wp08_sim.py 1.3). Reference genes are copied several times; each
#   copy gets its own differential transcript usage (DTU), differential
#   expression and dispersion. Transcript counts are gamma-Poisson with a
#   gene-level biological dispersion, with options for unequal
#   libraries, a usage variance that does not grow with depth ('flat' or
#   'mix'), individual usage changes in null genes (as an isoform eQTL)
#   and quantification ambiguity with catchSalmon overdispersion.
#   Besides two groups, it simulates paired experiments (donor effects
#   on the log proportions), time courses (linear and quadratic trend
#   of the logit of one isoform per gene) and experiments in blocks
#   (block effects and depth factors).
# Version: 0.2.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17

# Random streams of the components (see with_stream). Truth, dispersion,
# library factor, mixed genes, heterogeneity, ambiguity and class keys
# have their own streams, as the generators of wp08_sim.py; the effects
# of the designs other than two groups have the eighth.
STREAM_TRUTH <- 1
STREAM_PHI <- 2
STREAM_LIB <- 3
STREAM_MIX <- 4
STREAM_HET <- 5
STREAM_AMB <- 6
STREAM_CLASSES <- 7
STREAM_DESIGN <- 8
# Range of the proportion of an isoform whose odds may change.
ELIGIBLE_PROP <- c(0.05, 0.95)
# Tolerance below which a change in proportion is treated as zero.
ZERO_TOL <- 1e-9

#' Default parameters of SimIsoUsage
#'
#' The values of wp08_sim.py 1.3.
#'
#' @return `list`. Named parameters:
#'   `replicas` (copies of the reference genes), `depth` (scale of the
#'   reference means), `dtu_fraction`, `de_fraction` (shares of genes
#'   with DTU and with a two-fold expression change), `dispersion`
#'   (`"var"`: log-normal between genes, or `"const"`), `phi_mean`,
#'   `phi_log_sd`, `lib_log_sd`, `gene_log_sd` (log-scale sd of the
#'   library sizes and of the per-sample gene scale), `lib_range`
#'   (extra log-uniform library factor, or `NULL`), `overdispersion`
#'   (`"bb"`, `"flat"` or `"mix"`), `flat_phi_scale`, `mix_flat_share`,
#'   `hetero` (share of carriers of individual usage changes, or
#'   `NULL`), `het_gene_share`, `ambiguity` (`logical`), `amb_beta`,
#'   `amb_inflation_median`, `amb_inflation_log_sd`, `n_boot`,
#'   `min_mean` and `min_tx` (expression filter).
#' @examples
#' str(iso_usage_defaults())
#' @export
iso_usage_defaults <- function() {
  result <- list(
    replicas = 4, depth = 0.05, dtu_fraction = 0.15, de_fraction = 0.20,
    dispersion = "var", phi_mean = 0.05, phi_log_sd = 1.0,
    lib_log_sd = 0.25, gene_log_sd = 0.2, lib_range = NULL,
    overdispersion = "bb", flat_phi_scale = 0.2, mix_flat_share = 0.5,
    hetero = NULL, het_gene_share = 0.3, ambiguity = FALSE,
    amb_beta = c(1, 3), amb_inflation_median = 8,
    amb_inflation_log_sd = 0.5, n_boot = 20, min_mean = 1, min_tx = 2
  )
  return(result)
}

#' Simulator of isoform and feature usage
#'
#' @slot transcripts `data.frame`. Reference transcripts: `tx`, `gene`
#'   and `mu` (mean count).
#' @slot features `data.frame`. Reference feature incidence: `feature`,
#'   `gene`, `cat` and `tx`.
#' @return An object of class `SimIsoUsage`, made with [sim_iso_usage()].
#' @examples
#' methods::getClass("SimIsoUsage")
#' @export
setClass("SimIsoUsage", contains = "CountSimulator",
         slots = c(transcripts = "data.frame", features = "data.frame"))

#' Create an isoform usage simulator
#'
#' The default reference is the set of genes of the tappAS tutorial
#' (mouse, 6 792 transcripts) with their functional features, as in the
#' WP08 simulation of tappAS 2.
#'
#' @param transcripts `data.frame` or `NULL`. Reference transcripts with
#'   `tx`, `gene` and `mu`; `NULL` uses the tutorial.
#' @param features `data.frame` or `NULL`. Feature incidence with
#'   `feature`, `gene`, `cat` and `tx`; `NULL` uses the tutorial
#'   features when `transcripts` is also `NULL`, and none otherwise.
#' @param ... Parameters that replace those of [iso_usage_defaults()].
#' @return `SimIsoUsage`.
#' @examples
#' tx <- read.delim(system.file("extdata", "tutorial_tx.tsv.gz",
#'                              package = "IsoMethSim"))
#' names(tx)[1] <- "tx"
#' tx <- tx[tx$gene %in% unique(tx$gene)[1:50], ]
#' dataset <- run_simulation(sim_iso_usage(tx, replicas = 1),
#'                           two_group_experiment(3, seed = 1))
#' head(S4Vectors::metadata(dataset)$genes)
#' @export
sim_iso_usage <- function(transcripts = NULL, features = NULL, ...) {
  if (is.null(transcripts)) {
    transcripts <- utils::read.delim(
      system.file("extdata", "tutorial_tx.tsv.gz", package = "IsoMethSim")
    )
    names(transcripts)[1] <- "tx"
    if (is.null(features)) {
      features <- utils::read.delim(
        system.file("extdata", "tutorial_features.tsv.gz",
                    package = "IsoMethSim")
      )
    }
  }
  if (is.null(features)) {
    features <- data.frame(feature = character(), gene = character(),
                           cat = character(), tx = character())
  }
  stopifnot(all(c("tx", "gene", "mu") %in% names(transcripts)),
            all(c("feature", "gene", "cat", "tx") %in% names(features)))
  params <- utils::modifyList(iso_usage_defaults(), list(...))
  unknown <- setdiff(names(params), names(iso_usage_defaults()))
  if (length(unknown) > 0) {
    stop("Unknown parameters: ", paste(unknown, collapse = ", "))
  }
  valid_models <- params$dispersion %in% c("var", "const") &&
    params$overdispersion %in% c("bb", "flat", "mix")
  if (!valid_models) {
    stop("dispersion must be var or const and overdispersion bb, flat ",
         "or mix.")
  }
  valid_hetero <- is.null(params$hetero) ||
    (params$hetero > 0 && params$hetero <= 1)
  if (!valid_hetero) {
    stop("hetero must lie in (0, 1].")
  }
  result <- methods::new(
    "SimIsoUsage", name = "isoform-usage", params = params,
    transcripts = transcripts[, c("tx", "gene", "mu")],
    features = features[, c("feature", "gene", "cat", "tx")]
  )
  return(result)
}

#' Copy the reference genes and transcripts
#'
#' @param transcripts `data.frame`. `tx`, `gene`, `mu`.
#' @param replicas `numeric(1)`. Number of copies.
#' @param depth `numeric(1)`. Scale of the means.
#' @return `data.frame`. `tx`, `gene`, `mu` and `prop` (share of the
#'   gene), with the copy appended to the names as `_r<k>`.
#' @keywords internal
expand_reference <- function(transcripts, replicas, depth) {
  suffix <- rep(sprintf("_r%d", seq_len(replicas) - 1),
                each = nrow(transcripts))
  tx <- data.frame(
    tx = paste0(rep(transcripts$tx, replicas), suffix),
    gene = paste0(rep(transcripts$gene, replicas), suffix),
    mu = rep(transcripts$mu, replicas) * depth
  )
  tx$prop <- tx$mu / stats::ave(tx$mu, tx$gene, FUN = sum)
  result <- tx
  return(result)
}

#' Copy the reference feature incidence
#'
#' @param features `data.frame`. `feature`, `gene`, `cat`, `tx`.
#' @param replicas `numeric(1)`. Number of copies.
#' @return `data.frame`. The incidence with `_r<k>` appended to the
#'   feature, gene and transcript names, as expand_reference.
#' @keywords internal
expand_features <- function(features, replicas) {
  suffix <- rep(sprintf("_r%d", seq_len(replicas) - 1),
                each = nrow(features))
  result <- data.frame(
    feature = paste0(rep(features$feature, replicas), suffix),
    gene = paste0(rep(features$gene, replicas), suffix),
    cat = rep(features$cat, replicas),
    tx = paste0(rep(features$tx, replicas), suffix)
  )
  return(result)
}

#' Odds shift of one isoform per gene with rescaling of the others
#'
#' @param prop `numeric`. Proportions of the transcripts.
#' @param code `integer`. Gene of every transcript.
#' @param target `logical`. Isoform whose odds change (one per gene at
#'   most).
#' @param fold `numeric`. Odds factor of every transcript.
#' @param n_genes `integer(1)`. Number of genes.
#' @return `numeric`. New proportions: the target takes
#'   `fold p / (1 - p + fold p)` and the other isoforms of its gene are
#'   rescaled to sum to 1; genes without a target are unchanged.
#' @keywords internal
shift_odds <- function(prop, code, target, fold, n_genes) {
  new_target <- fold * prop / (1 - prop + fold * prop)
  gene_new <- group_sums(ifelse(target, new_target, 0), code, n_genes)[, 1]
  gene_old <- group_sums(ifelse(target, prop, 0), code, n_genes)[, 1]
  has_target <- gene_old > 0
  scale <- ifelse(has_target, (1 - gene_new) / pmax(1 - gene_old, 1e-12),
                  1)
  result <- ifelse(target, new_target, prop * scale[code])
  return(result)
}

#' Pick one eligible isoform per gene at random
#'
#' @param eligible `logical`. Eligible transcripts.
#' @param code `integer`. Gene of every transcript.
#' @return `logical`. One eligible transcript per gene with any.
#' @keywords internal
pick_one_per_gene <- function(eligible, code) {
  key <- ifelse(eligible, stats::runif(length(eligible)), -1)
  best <- stats::ave(key, code, FUN = max)
  result <- eligible & key == best
  return(result)
}

#' Draw the group-B proportions of the DTU genes
#'
#' Half of the DTU genes swap the proportions of their two most used
#' isoforms; the other half multiply the odds of one random isoform
#' (proportion between 0.05 and 0.95) by 2 to 4 up or down.
#'
#' @param tx `data.frame`. From expand_reference.
#' @param params `list`. Simulator parameters.
#' @return `data.frame`. tx with `prop2`, `dtu_type` (`none`, `swap`,
#'   `shift`) and `de_fold`.
#' @keywords internal
assign_dtu <- function(tx, params) {
  genes <- unique(tx$gene)
  n_genes <- length(genes)
  code <- match(tx$gene, genes)
  dtu_type <- rep("none", n_genes)
  chosen <- sample.int(n_genes, floor(params$dtu_fraction * n_genes))
  dtu_type[chosen] <- ifelse(stats::runif(length(chosen)) < 0.5, "swap",
                             "shift")
  de_fold <- rep(1, n_genes)
  de_genes <- sample.int(n_genes, floor(params$de_fraction * n_genes))
  de_fold[de_genes] <- 2^sample(c(-1, 1), length(de_genes), replace = TRUE)
  tx_type <- dtu_type[code]
  prop <- tx$prop
  prop2 <- prop
  # Swap: exchange the proportions of the two most used isoforms; ties
  # are ranked by position, as rank(method = "first").
  order_in_gene <- order(code, -prop, seq_along(prop))
  rank <- integer(length(prop))
  rank[order_in_gene] <- stats::ave(seq_along(prop), code[order_in_gene],
                                    FUN = seq_along)
  swap <- tx_type == "swap"
  top1 <- which(swap & rank == 1)
  top2 <- which(swap & rank == 2)
  top1 <- top1[order(code[top1])]
  top2 <- top2[order(code[top2])]
  # Genes with a single transcript have no second isoform to swap with.
  paired <- code[top1] %in% code[top2]
  top1 <- top1[paired]
  prop2[top1] <- prop[top2]
  prop2[top2] <- prop[top1]
  shift <- tx_type == "shift"
  target <- pick_one_per_gene(shift & prop >= 0.05 & prop <= 0.95, code)
  fold <- exp(stats::runif(length(prop), log(2), log(4)) *
                sample(c(-1, 1), length(prop), replace = TRUE))
  shifted <- shift_odds(prop, code, target, fold, n_genes)
  prop2[shift] <- shifted[shift]
  tx$prop2 <- prop2
  tx$dtu_type <- tx_type
  tx$de_fold <- de_fold[code]
  result <- tx
  return(result)
}

#' Draw per-sample proportions with individual usage changes
#'
#' A share `het_gene_share` of the null genes with an eligible isoform
#' is affected; each sample carries the change of an affected gene with
#' probability `hetero`, in all groups alike, so the genes stay null.
#'
#' @param tx `data.frame`. From assign_dtu.
#' @param base `matrix` (numeric). Proportions of every sample without
#'   heterogeneity, transcripts x samples.
#' @param params `list`. Simulator parameters.
#' @return `list`. `props` (`matrix`, transcripts x samples) and
#'   `affected` (`logical`, per transcript).
#' @keywords internal
assign_heterogeneity <- function(tx, base, params) {
  stopifnot(is.matrix(base), nrow(base) == nrow(tx))
  genes <- unique(tx$gene)
  n_genes <- length(genes)
  code <- match(tx$gene, genes)
  prop <- tx$prop
  eligible <- tx$dtu_type == "none" & prop >= 0.05 & prop <= 0.95
  has_eligible <- tabulate(code[eligible], n_genes) > 0
  affected <- has_eligible &
    stats::runif(n_genes) < params$het_gene_share
  target <- pick_one_per_gene(eligible & affected[code], code)
  fold <- exp(stats::runif(n_genes, log(2), log(4)) *
                sample(c(-1, 1), n_genes, replace = TRUE))[code]
  alt <- shift_odds(prop, code, target, fold, n_genes)
  carriers <- matrix(stats::runif(n_genes * ncol(base)) < params$hetero,
                     nrow = n_genes) & affected
  props <- ifelse(carriers[code, , drop = FALSE], alt, base)
  result <- list(props = props, affected = affected[code])
  return(result)
}

#' Draw the time trends of the changing genes of a time course
#'
#' The genes chosen for DTU by assign_dtu change over time instead:
#' one isoform per gene (proportion between 0.05 and 0.95) has logit
#' logit p + b1 s + b2 s^2 relative to the rest of its gene, at the
#' scaled time s, and the other isoforms are rescaled; the proportion
#' at s = 0 is that of the reference.
#'
#' @param tx `data.frame`. From assign_dtu.
#' @param simulation `CountSimulation`. A time course.
#' @return `list`. `tx` with `prop` and `prop2` at the first and last
#'   time, `slope` and `curve` (b1 and b2, 0 for the other isoforms) and
#'   `dtu_type` `"time"` for the changing genes, and `props`
#'   (`matrix`, transcripts x samples).
#' @keywords internal
time_course_props <- function(tx, simulation) {
  stopifnot(is.data.frame(tx), simulation@type == "time_course")
  genes <- unique(tx$gene)
  n_genes <- length(genes)
  code <- match(tx$gene, genes)
  effects <- simulation@effects
  changing <- tx$dtu_type != "none"
  target <- pick_one_per_gene(changing & tx$prop >= ELIGIBLE_PROP[1] &
                                tx$prop <= ELIGIBLE_PROP[2], code)
  n_target <- sum(target)
  slope <- numeric(nrow(tx))
  curve <- numeric(nrow(tx))
  slope[target] <- stats::runif(n_target, effects$slope[1],
                                effects$slope[2]) *
    sample(c(-1, 1), n_target, replace = TRUE)
  curve[target] <- stats::runif(n_target, effects$curve[1],
                                effects$curve[2]) *
    sample(c(-1, 1), n_target, replace = TRUE)
  at_time <- function(time) {
    shift_odds(tx$prop, code, target, exp(slope * time + curve * time^2),
               n_genes)
  }
  props <- vapply(simulation@design$scaled_time, at_time,
                  numeric(nrow(tx)))
  tx$prop2 <- at_time(1)
  tx$prop <- at_time(-1)
  tx$dtu_type[changing] <- "time"
  tx$slope <- slope
  tx$curve <- curve
  result <- list(tx = tx, props = matrix(props, nrow = nrow(tx)))
  return(result)
}

#' Add the donor or block effects of a design to the proportions
#'
#' Every transcript gets a normal effect per donor (paired) or block on
#' its log proportion, shared by the samples of the donor or block, and
#' the proportions of every gene are rescaled to sum to 1 (logistic
#' normal). The logit of a minor isoform thus moves by about the
#' standard deviation of the effect. Blocks also get a log-normal depth
#' factor.
#'
#' @param props `matrix` (numeric). Proportions, transcripts x samples.
#' @param code `integer`. Gene of every transcript.
#' @param simulation `CountSimulation`. Paired or in blocks.
#' @return `list`. `props` (`matrix`), `effect` (`matrix`, transcripts x
#'   donors or blocks) and `depth` (`numeric`, factor of every sample).
#' @keywords internal
unit_effects <- function(props, code, simulation) {
  stopifnot(is.matrix(props), simulation@type %in% c("paired", "blocks"))
  design <- simulation@design
  paired <- simulation@type == "paired"
  unit <- if (paired) design$donor else design$block
  sd <- if (paired) simulation@effects$donor_sd else
    simulation@effects$block_sd
  unit_names <- unique(unit)
  index <- match(unit, unit_names)
  effect <- matrix(stats::rnorm(nrow(props) * length(unit_names), 0, sd),
                   nrow = nrow(props), dimnames = list(NULL, unit_names))
  shifted <- props * exp(effect[, index, drop = FALSE])
  totals <- group_sums(shifted, code, max(code))
  depth <- rep(1, length(unit))
  if (!paired) {
    factor <- exp(stats::rnorm(length(unit_names), 0,
                               simulation@effects$depth_log_sd))
    depth <- factor[index]
  }
  result <- list(props = shifted / pmax(totals[code, , drop = FALSE],
                                        1e-300),
                 effect = effect, depth = depth)
  return(result)
}

#' @describeIn SimIsoUsage Copy the reference and draw DTU, differential
#'   expression, dispersions, library factors and heterogeneity.
#' @param object `SimIsoUsage`.
#' @param simulation `CountSimulation`. Any design; the groups,
#'   conditions or time points are taken in order of appearance.
#' @export
setMethod("initializeData", "SimIsoUsage", function(object, simulation) {
  params <- object@params
  seed <- simulation@seed
  n_samples <- nrow(simulation@design)
  tx <- expand_reference(object@transcripts, params$replicas,
                         params$depth)
  tx <- with_stream(seed, STREAM_TRUTH, assign_dtu(tx, params))
  n_genes <- length(unique(tx$gene))
  log_sd <- if (params$dispersion == "var") params$phi_log_sd else 0
  phi_gene <- with_stream(seed, STREAM_PHI,
                          rlnorm_mean(n_genes, params$phi_mean, log_sd))
  lib_extra <- rep(1, n_samples)
  if (!is.null(params$lib_range)) {
    lib_extra <- with_stream(seed, STREAM_LIB, exp(stats::runif(
      n_samples, log(params$lib_range[1]), log(params$lib_range[2])
    )))
  }
  flat_gene <- rep(params$overdispersion == "flat", n_genes)
  if (params$overdispersion == "mix") {
    flat_gene <- with_stream(seed, STREAM_MIX,
                             stats::runif(n_genes) < params$mix_flat_share)
  }
  changed <- matrix(changed_weight(simulation) > 0, nrow = nrow(tx),
                    ncol = n_samples, byrow = TRUE)
  props <- ifelse(changed, tx$prop2, tx$prop)
  if (simulation@type == "time_course") {
    trend <- with_stream(seed, STREAM_DESIGN,
                         time_course_props(tx, simulation))
    tx <- trend$tx
    props <- trend$props
  }
  het_tx <- rep(FALSE, nrow(tx))
  if (!is.null(params$hetero)) {
    het <- with_stream(seed, STREAM_HET,
                       assign_heterogeneity(tx, props, params))
    props <- het$props
    het_tx <- het$affected
  }
  effect <- NULL
  depth <- rep(1, n_samples)
  if (simulation@type %in% c("paired", "blocks")) {
    effects <- with_stream(seed, STREAM_DESIGN, unit_effects(
      props, match(tx$gene, unique(tx$gene)), simulation
    ))
    props <- effects$props
    effect <- effects$effect
    depth <- effects$depth
    lib_extra <- lib_extra * depth
  }
  object@truth <- list(tx = tx, phi_gene = phi_gene, lib_extra = lib_extra,
                       flat_gene = flat_gene, props = props,
                       het_tx = het_tx, effect = effect, depth = depth)
  result <- object
  return(result)
})

#' Reassign the ambiguous reads of every gene with Dirichlet noise
#'
#' The expected assignment equals the true share of each isoform, so the
#' noise adds variance but no bias; with A ambiguous reads in a gene the
#' concentration A / (c - 1) inflates their variance by about c.
#'
#' @param unique,ambiguous `matrix`. Uniquely assigned reads and
#'   ambiguous reads by true origin, transcripts x samples.
#' @param code `integer`. Gene of every transcript.
#' @param n_genes `integer(1)`. Number of genes.
#' @param inflation `numeric`. Variance inflation of every gene (> 1).
#' @return `matrix`. Estimated counts (not rounded).
#' @keywords internal
reassign <- function(unique, ambiguous, code, n_genes, inflation) {
  total_amb <- group_sums(ambiguous, code, n_genes)
  conc <- total_amb / (inflation - 1)
  share <- ambiguous / pmax(total_amb[code, , drop = FALSE], 1)
  draw <- matrix(stats::rgamma(length(share),
                               pmax(conc[code, , drop = FALSE] * share,
                                    1e-8)),
                 nrow = nrow(share))
  draw[share <= 0] <- 0
  norm <- group_sums(draw, code, n_genes)
  q <- draw / pmax(norm[code, , drop = FALSE], 1e-300)
  result <- unique + total_amb[code, , drop = FALSE] * q
  return(result)
}

#' Estimate the quantification overdispersion as edgeR catchSalmon
#'
#' @param boot `array`. Bootstrap counts, transcripts x samples x
#'   replicates.
#' @return `numeric`. Overdispersion of every transcript, at least 1,
#'   moderated with a prior of 3 degrees of freedom.
#' @keywords internal
catch_overdispersion <- function(boot) {
  n_boot <- dim(boot)[3]
  # The first two dimensions run fastest, so a transcripts x samples
  # matrix recycles over the bootstrap replicates.
  mean <- rowMeans(boot, dims = 2)
  present <- mean > 0
  ss <- rowSums((boot - as.vector(mean))^2, dims = 2)
  disp <- rowSums(ifelse(present, ss / ifelse(present, mean, 1), 0))
  df <- rowSums(present * (n_boot - 1))
  ok <- df > 0
  disp[ok] <- disp[ok] / df[ok]
  df_prior <- 3
  prior <- stats::median(disp[ok]) /
    stats::qf(0.5, stats::median(df[ok]), df_prior)
  prior <- max(prior, 1)
  disp[ok] <- (df_prior * prior + df[ok] * disp[ok]) / (df_prior + df[ok])
  disp <- pmax(disp, 1)
  disp[!ok] <- prior
  result <- disp
  return(result)
}

#' Add quantification ambiguity and estimate its overdispersion
#'
#' @param counts `matrix`. True counts, transcripts x samples.
#' @param code `integer`. Gene of every transcript.
#' @param params `list`. Simulator parameters.
#' @param seed `numeric(1)`. Seed of the experiment, for the stream of
#'   the ambiguity parameters.
#' @return `list`. `counts` (rounded estimates) and `od` (catchSalmon
#'   overdispersion per transcript).
#' @keywords internal
add_ambiguity <- function(counts, code, params, seed) {
  n_genes <- max(code)
  amb <- with_stream(seed, STREAM_AMB, list(
    frac = stats::rbeta(nrow(counts), params$amb_beta[1],
                        params$amb_beta[2]),
    inflation = 1 + (params$amb_inflation_median - 1) *
      exp(stats::rnorm(n_genes, 0, params$amb_inflation_log_sd))
  ))
  ambiguous <- matrix(stats::rbinom(length(counts), counts, amb$frac),
                      nrow = nrow(counts))
  estimate <- reassign(counts - ambiguous, ambiguous, code, n_genes,
                       amb$inflation)
  # Bootstrap: resample the reads of the estimate and reassign the
  # ambiguous part again around the estimated shares.
  est_amb <- estimate * amb$frac
  est_unique <- estimate - est_amb
  boot <- array(0, dim = c(dim(estimate), params$n_boot))
  for (b in seq_len(params$n_boot)) {
    boot[, , b] <- reassign(
      matrix(stats::rpois(length(est_unique), est_unique),
             nrow = nrow(estimate)),
      matrix(stats::rpois(length(est_amb), est_amb), nrow = nrow(estimate)),
      code, n_genes, amb$inflation
    )
  }
  result <- list(counts = round(estimate), od = catch_overdispersion(boot))
  return(result)
}

#' @describeIn SimIsoUsage Draw gamma-Poisson transcript counts and, if
#'   asked, quantification ambiguity.
#' @export
setMethod("simulateCounts", "SimIsoUsage", function(object, simulation) {
  params <- object@params
  truth <- object@truth
  tx <- truth$tx
  groups <- simulation@design$group
  # Expression fold changes are raised to the weight of the changed
  # state: 0 or 1 in two groups, from 0 to 1 along a time course.
  weight <- changed_weight(simulation)
  genes <- unique(tx$gene)
  n_genes <- length(genes)
  code <- match(tx$gene, genes)
  gene_mu <- group_sums(tx$mu, code, n_genes)[, 1]
  lib <- exp(stats::rnorm(length(groups), 0, params$lib_log_sd)) *
    truth$lib_extra
  gene_scale <- 1 + params$flat_phi_scale * truth$phi_gene * gene_mu *
    mean(lib)
  # One block of columns per group, condition or time point, in order
  # of appearance; the technical term uses the mean of the block.
  columns_of <- lapply(unique(groups), function(group) {
    which(groups == group)
  })
  blocks <- lapply(columns_of, function(columns) {
    n <- length(columns)
    gscale <- matrix(exp(stats::rnorm(n_genes * n, 0, params$gene_log_sd)),
                     nrow = n_genes)
    fold <- outer(tx$de_fold, weight[columns], "^")
    mean <- (gene_mu[code] * fold) * gscale[code, , drop = FALSE] *
      truth$props[, columns, drop = FALSE] *
      matrix(lib[columns], nrow = nrow(tx), ncol = n, byrow = TRUE)
    # Biological dispersion of the gene plus a technical term that
    # inflates the noise of lowly expressed transcripts; flat genes
    # share a gamma scale instead, so their usage variance does not
    # grow with depth.
    phi <- truth$phi_gene[code] + 1 / (rowMeans(mean) + 1)
    # ifelse() takes the shape of its test, so the flag of every
    # transcript is spread over the samples.
    flat_tx <- matrix(truth$flat_gene[code], nrow = nrow(tx), ncol = n)
    shape <- ifelse(flat_tx, mean / gene_scale[code], 1 / phi)
    scale <- ifelse(flat_tx, gene_scale[code], mean * phi)
    lam <- matrix(stats::rgamma(length(mean), shape = shape, scale = scale),
                  nrow = nrow(tx))
    matrix(stats::rpois(length(lam), lam), nrow = nrow(tx))
  })
  counts <- do.call(cbind, blocks)[, order(unlist(columns_of)),
                                   drop = FALSE]
  od <- rep(1, nrow(tx))
  if (isTRUE(params$ambiguity)) {
    amb <- add_ambiguity(counts, code, params, simulation@seed)
    counts <- amb$counts
    od <- amb$od
  }
  storage.mode(counts) <- "integer"
  dimnames(counts) <- list(tx$tx, simulation@design$sample_id)
  object@sim_data <- list(counts = counts, od = od)
  result <- object
  return(result)
})

#' Group the features of the kept isoforms in equivalence classes
#'
#' Two features of a gene are equivalent when they are carried by the
#' same kept isoforms or by complementary sets, since both give the same
#' test. Each class is stored with its canonical set, the one that does
#' not contain the first kept isoform of the gene.
#'
#' @param kept `data.frame`. Kept transcripts with `tx`, `gene`, `p1`
#'   and `p2`.
#' @param feats `data.frame`. Feature incidence (`feature`, `gene`,
#'   `cat`, `tx`).
#' @return `list`. `features` (one row per testable feature: `feature`,
#'   `gene`, `cat`, `class`, `flip`, `delta_u`), `classes` (`class`,
#'   `gene`, `delta_u`) and `class_inc` (`class`, `tx`).
#' @keywords internal
build_classes <- function(kept, feats) {
  feats <- feats[feats$tx %in% kept$tx, ]
  if (nrow(feats) == 0) {
    result <- list(
      features = data.frame(feature = character(), gene = character(),
                            cat = character(), class = character(),
                            flip = logical(), delta_u = numeric()),
      classes = data.frame(class = character(), gene = character(),
                           delta_u = numeric()),
      class_inc = data.frame(class = character(), tx = character())
    )
  } else {
    result <- feature_classes(kept, feats)
  }
  return(result)
}

#' Equivalence classes of a non-empty feature incidence
#'
#' @param kept `data.frame`. Kept transcripts with `tx`, `gene`, `p1`
#'   and `p2`.
#' @param feats `data.frame`. Feature incidence of the kept transcripts,
#'   with at least one row.
#' @return `list`. As [build_classes()].
#' @keywords internal
feature_classes <- function(kept, feats) {
  # Random 40-bit keys: sums over a few dozen isoforms stay exact in
  # double precision and collisions within a gene are negligible.
  hashes <- stats::setNames(floor(stats::runif(nrow(kept)) * 2^40) + 1,
                            kept$tx)
  gene_hash <- tapply(hashes, kept$gene, sum)
  first_rows <- !duplicated(kept$gene)
  first <- stats::setNames(kept$tx[first_rows], kept$gene[first_rows])
  delta <- stats::setNames(kept$p2 - kept$p1, kept$tx)
  feature_id <- factor(feats$feature, levels = sort(unique(feats$feature)))
  agg <- data.frame(
    feature = levels(feature_id),
    gene = feats$gene[match(levels(feature_id), feats$feature)],
    cat = feats$cat[match(levels(feature_id), feats$feature)],
    h = as.vector(tapply(hashes[feats$tx], feature_id, sum)),
    delta_u = as.vector(tapply(delta[feats$tx], feature_id, sum)),
    flip = as.vector(tapply(first[feats$gene] == feats$tx, feature_id,
                            any)),
    n = as.vector(table(feature_id))
  )
  n_tx <- table(kept$gene)
  agg <- agg[agg$n < as.vector(n_tx[agg$gene]), ]
  canon <- ifelse(agg$flip, gene_hash[agg$gene] - agg$h, agg$h)
  key <- paste(agg$gene, sprintf("%.0f", canon))
  agg$class <- paste0("C", match(key, unique(key)) - 1)
  class_delta <- ifelse(agg$flip, -agg$delta_u, agg$delta_u)
  first_of_class <- !duplicated(agg$class)
  classes <- data.frame(class = agg$class[first_of_class],
                        gene = agg$gene[first_of_class],
                        delta_u = class_delta[first_of_class])
  # Canonical members: the isoforms of a non-flipped representative or
  # the complement of a flipped one.
  rep <- agg[first_of_class, ]
  members <- feats[feats$feature %in% rep$feature, ]
  members$class <- rep$class[match(members$feature, rep$feature)]
  plain <- rep$feature[!rep$flip]
  inc_plain <- members[members$feature %in% plain, c("class", "tx")]
  flipped <- rep[rep$flip, c("feature", "class", "gene")]
  candidates <- merge(flipped, kept[, c("tx", "gene")], by = "gene",
                      sort = FALSE)
  present <- paste(members$feature, members$tx)
  inc_flip <- candidates[!paste(candidates$feature, candidates$tx) %in%
                           present, c("class", "tx")]
  class_inc <- rbind(inc_plain, inc_flip)
  rownames(class_inc) <- NULL
  features <- agg[, c("feature", "gene", "cat", "class", "flip",
                      "delta_u")]
  rownames(features) <- NULL
  result <- list(features = features, classes = classes,
                 class_inc = class_inc)
  return(result)
}

#' @describeIn SimIsoUsage Filter lowly expressed transcripts, compute
#'   the kept proportions and the truth per gene, feature and class, and
#'   build the dataset.
#' @export
setMethod("postSimulation", "SimIsoUsage", function(object, simulation) {
  params <- object@params
  tx <- object@truth$tx
  counts <- object@sim_data$counts
  keep <- rowMeans(counts) >= params$min_mean
  keep <- keep & stats::ave(keep, tx$gene, FUN = sum) >= params$min_tx
  kept <- tx[keep, ]
  kept$p1 <- kept$prop / stats::ave(kept$prop, kept$gene, FUN = sum)
  kept$p2 <- kept$prop2 / stats::ave(kept$prop2, kept$gene, FUN = sum)
  kept$od <- object@sim_data$od[keep]
  kept$het <- object@truth$het_tx[keep]
  gene_delta <- tapply(abs(kept$p2 - kept$p1), kept$gene, max)
  first <- !duplicated(kept$gene)
  genes <- data.frame(gene = kept$gene[first],
                      dtu = as.vector(gene_delta[kept$gene[first]]) >
                        ZERO_TOL,
                      dtu_type = kept$dtu_type[first],
                      de_fold = kept$de_fold[first])
  if (!is.null(params$hetero)) {
    genes$het <- as.vector(tapply(kept$het, kept$gene, any)[genes$gene])
  }
  features <- expand_features(object@features, params$replicas)
  classes <- with_stream(simulation@seed, STREAM_CLASSES,
                         build_classes(kept, features))
  row_data <- data.frame(gene_id = kept$gene, p1 = kept$p1, p2 = kept$p2,
                         od = kept$od, dtu_type = kept$dtu_type,
                         de_fold = kept$de_fold, het = kept$het,
                         row.names = kept$tx)
  if (simulation@type == "time_course") {
    row_data$slope <- kept$slope
    row_data$curve <- kept$curve
  }
  metadata <- c(list(method = object@name, seed = simulation@seed,
                     params = params, genes = genes), classes)
  if (simulation@type != "two_group") {
    metadata$design <- design_metadata(simulation, object@truth$effect,
                                       keep, object@truth$depth, tx$tx)
  }
  result <- build_dataset(
    assays = list(counts = counts[keep, , drop = FALSE]),
    row_data = row_data, design = simulation@design, metadata = metadata
  )
  return(result)
})
