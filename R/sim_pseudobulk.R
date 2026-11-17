# File: sim_pseudobulk.R
# Purpose: Simulator of single-cell long-read isoform counts nested in
#   donors, ported from the pseudobulk calibration of tappAS 2
#   (wp12_pseudobulk_sim.py 1.0). Genes, isoform proportions and DTU come
#   from the isoform usage simulator; every donor draws its own isoform
#   proportions from a Dirichlet around those of its group and its own
#   expression scale, and every cell draws its proportions around those
#   of its donor, a size factor and Poisson counts.
# Version: 0.1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17

#' Default parameters of SimPseudobulk
#'
#' The values of wp12_pseudobulk_sim.py 1.0, which give the median gene
#' about 0.5 reads per cell.
#'
#' @return `list`. Named parameters: `replicas`, `dtu_fraction` (as in
#'   [iso_usage_defaults()]), `cell_depth` (scale from the reference
#'   means to reads per cell), `mean_cells` and `min_cells` (cells per
#'   donor, Poisson with a floor), `cell_log_sd` and `donor_log_sd`
#'   (log-scale sd of the cell size factors and of the donor scale),
#'   `rho_median` and `rho_log_sd` (between-donor dispersion of the
#'   proportions, log-normal between genes) and `cell_precision`
#'   (Dirichlet precision of the cell proportions around the donor).
#' @examples
#' str(pseudobulk_defaults())
#' @export
pseudobulk_defaults <- function() {
  result <- list(
    replicas = 2, dtu_fraction = 0.15, cell_depth = 1e-3,
    mean_cells = 100, min_cells = 20, cell_log_sd = 0.5,
    donor_log_sd = 0.3, rho_median = 0.05, rho_log_sd = 1.0,
    cell_precision = 20
  )
  return(result)
}

#' Simulator of single cells nested in donors
#'
#' @slot transcripts `data.frame`. Reference transcripts: `tx`, `gene`
#'   and `mu`.
#' @return An object of class `SimPseudobulk`, made with [sim_pseudobulk()].
#' @examples
#' methods::getClass("SimPseudobulk")
#' @export
setClass("SimPseudobulk", contains = "CountSimulator",
         slots = c(transcripts = "data.frame"))

#' Create a single-cell simulator with donors
#'
#' @param transcripts `data.frame` or `NULL`. Reference transcripts with
#'   `tx`, `gene` and `mu`; `NULL` uses the tappAS tutorial.
#' @param ... Parameters that replace those of [pseudobulk_defaults()].
#' @return `SimPseudobulk`.
#' @examples
#' tx <- read.delim(system.file("extdata", "tutorial_tx.tsv.gz",
#'                              package = "IsoMethSim"))
#' names(tx)[1] <- "tx"
#' tx <- tx[tx$gene %in% unique(tx$gene)[1:50], ]
#' cells <- run_simulation(sim_pseudobulk(tx, mean_cells = 20),
#'                         two_group_experiment(2, seed = 1))
#' dim(cells)
#' @export
sim_pseudobulk <- function(transcripts = NULL, ...) {
  if (is.null(transcripts)) {
    transcripts <- utils::read.delim(
      system.file("extdata", "tutorial_tx.tsv.gz", package = "IsoMethSim")
    )
    names(transcripts)[1] <- "tx"
  }
  stopifnot(all(c("tx", "gene", "mu") %in% names(transcripts)))
  params <- utils::modifyList(pseudobulk_defaults(), list(...))
  unknown <- setdiff(names(params), names(pseudobulk_defaults()))
  if (length(unknown) > 0) {
    stop("Unknown parameters: ", paste(unknown, collapse = ", "))
  }
  result <- methods::new("SimPseudobulk", name = "pseudobulk",
                         params = params,
                         transcripts = transcripts[, c("tx", "gene", "mu")])
  return(result)
}

#' Draw Dirichlet proportions within every gene and column
#'
#' @param alpha `matrix` (numeric). Concentrations, transcripts x
#'   columns.
#' @param code `integer`. Gene of every transcript.
#' @param n_genes `integer(1)`. Number of genes.
#' @return `matrix`. Proportions of the same shape, summing to 1 within
#'   every gene and column.
#' @keywords internal
dirichlet_by_gene <- function(alpha, code, n_genes) {
  draw <- matrix(stats::rgamma(length(alpha), pmax(alpha, 1e-12)),
                 nrow = nrow(alpha))
  sums <- group_sums(draw, code, n_genes)
  result <- draw / pmax(sums[code, , drop = FALSE], 1e-300)
  return(result)
}

#' @describeIn SimPseudobulk Copy the reference and draw the DTU genes
#'   and the between-donor dispersion of every gene.
#' @param object `SimPseudobulk`.
#' @param simulation `CountSimulation`. Two groups of donors, A first.
#' @export
setMethod("initializeData", "SimPseudobulk", function(object, simulation) {
  if (simulation@type != "two_group") {
    stop("SimPseudobulk simulates two-group experiments only.")
  }
  params <- object@params
  # The truth uses the DTU draw of the isoform usage simulator; its
  # expression changes are not used, as in the WP12 calibration.
  usage_params <- utils::modifyList(iso_usage_defaults(), list(
    replicas = params$replicas, dtu_fraction = params$dtu_fraction
  ))
  # The reference means are first scaled to bulk long-read depth, as
  # in wp08_sim.py, and then to reads per cell by cell_depth.
  tx <- expand_reference(object@transcripts, params$replicas,
                         usage_params$depth)
  tx <- with_stream(simulation@seed, STREAM_TRUTH,
                    assign_dtu(tx, usage_params))
  n_genes <- length(unique(tx$gene))
  rho <- with_stream(simulation@seed, STREAM_PHI, params$rho_median *
                       exp(params$rho_log_sd * stats::rnorm(n_genes)))
  object@truth <- list(tx = tx, rho = rho)
  result <- object
  return(result)
})

#' @describeIn SimPseudobulk Draw the donor proportions and scales and
#'   the cell counts.
#' @export
setMethod("simulateCounts", "SimPseudobulk", function(object, simulation) {
  params <- object@params
  tx <- object@truth$tx
  genes <- unique(tx$gene)
  n_genes <- length(genes)
  code <- match(tx$gene, genes)
  gene_mu <- group_sums(tx$mu, code, n_genes)[, 1]
  rho <- object@truth$rho
  design <- simulation@design
  groups <- unique(design$group)
  blocks <- lapply(seq_len(nrow(design)), function(i) {
    base <- if (design$group[i] == groups[1]) tx$prop else tx$prop2
    donor_p <- dirichlet_by_gene(matrix(base / rho[code]), code,
                                 n_genes)[, 1]
    scale <- exp(stats::rnorm(1, 0, params$donor_log_sd))
    n_cells <- max(params$min_cells, stats::rpois(1, params$mean_cells))
    cell_p <- dirichlet_by_gene(
      matrix(donor_p * params$cell_precision, nrow = nrow(tx),
             ncol = n_cells),
      code, n_genes
    )
    size <- exp(stats::rnorm(n_cells, 0, params$cell_log_sd))
    mean <- (gene_mu * params$cell_depth * scale)[code] * cell_p *
      matrix(size, nrow = nrow(tx), ncol = n_cells, byrow = TRUE)
    counts <- matrix(stats::rpois(length(mean), mean), nrow = nrow(tx))
    list(counts = Matrix::Matrix(counts, sparse = TRUE),
         donor = rep(design$sample_id[i], n_cells))
  })
  counts <- do.call(cbind, lapply(blocks, `[[`, "counts"))
  donor <- unlist(lapply(blocks, `[[`, "donor"))
  cell_id <- paste0(donor, "_c", stats::ave(seq_along(donor), donor,
                                            FUN = seq_along) - 1)
  dimnames(counts) <- list(tx$tx, cell_id)
  object@sim_data <- list(counts = counts, donor = donor)
  result <- object
  return(result)
})

#' @describeIn SimPseudobulk Build the cell-level dataset with the truth.
#'   Sum the cells by donor with [pseudobulk()]; after filtering
#'   isoforms, the truth of a gene is whether its renormalised
#'   proportions `prop_a` and `prop_b` still differ.
#' @export
setMethod("postSimulation", "SimPseudobulk", function(object, simulation) {
  tx <- object@truth$tx
  donor <- object@sim_data$donor
  design <- simulation@design
  cells <- data.frame(sample_id = colnames(object@sim_data$counts),
                      donor = donor,
                      group = design$group[match(donor, design$sample_id)])
  gene_delta <- tapply(abs(tx$prop2 - tx$prop), tx$gene, max)
  first <- !duplicated(tx$gene)
  genes <- data.frame(gene = tx$gene[first],
                      dtu = as.vector(gene_delta[tx$gene[first]]) >
                        ZERO_TOL,
                      dtu_type = tx$dtu_type[first],
                      rho = object@truth$rho)
  row_data <- data.frame(gene_id = tx$gene, prop_a = tx$prop,
                         prop_b = tx$prop2, row.names = tx$tx)
  result <- build_dataset(
    assays = list(counts = object@sim_data$counts), row_data = row_data,
    design = cells,
    metadata = list(method = object@name, seed = simulation@seed,
                    params = object@params, genes = genes)
  )
  return(result)
})
