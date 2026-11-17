# File: sim_iso_usage_ends.R
# Purpose: Simulator of 3' end (polyadenylation site, PAS) usage,
#   ported from the APA calibration of tappAS 2 (wp12_apa_sim.py 1.0).
#   The isoform counts and their differential usage come from
#   SimIsoUsage; on top of them every gene gets PAS clusters, a share
#   of the genes gets an internal-priming artefact end, and every end
#   gets the filter metrics of a real SQANTI3 row (true ends from
#   full-splice matches, artefacts from monoexonic genic intron
#   models). sqanti_end_pools() builds those pools from any SQANTI3
#   classification.
# Version: 0.1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17

# The file name sorts after sim_iso_usage.R, which defines the parent
# class, so no Collate field is needed.

# Random streams of the PAS layout, the artefacts and the filter
# metrics (see with_stream), after those of SimIsoUsage.
END_STREAM_LAYOUT <- 9
END_STREAM_ARTEFACT <- 10
END_STREAM_METRICS <- 11
# Spacing of the genes on the simulated chromosome and its name.
END_GENE_SPACING <- 1e6
END_CHROM <- "chrS"
# Columns of the SQANTI3 classification read by sqanti_end_pools() and
# spellings of a true value in its boolean columns (as pytappas).
END_METRIC_COLUMNS <- c("isoform", "structural_category", "exons",
                        "perc_A_downstream_TTS", "within_polyA_site",
                        "dist_to_polyA_site", "polyA_motif_found")
END_TRUE_VALUES <- c("TRUE", "T", "1", "YES")
# Spellings of a missing number in its numeric columns.
END_MISSING_VALUES <- c("", "NA", "NaN", "nan")
# Columns of a pool of end metrics.
END_POOL_COLUMNS <- c("perc_a", "within_site", "site_distance", "motif")

#' Pools of real 3' end metrics from a SQANTI3 classification
#'
#' Reads the 3' end metrics of a SQANTI3 classification (version 5 or
#' later) as `pytappas` does and splits them, as the WP12 calibration
#' of tappAS 2 (wp12_pools.py), into true ends (full-splice matches) and
#' internal-priming artefacts (monoexonic genic intron models).
#'
#' @param classification `character(1)`. Path of the classification
#'   (tab-separated, may be gzipped).
#' @return `list`. `true` and `artefact`, two `data.frame`s with the
#'   isoforms as row names and `perc_a` (A content downstream of the
#'   end, `NA` if missing), `within_site` (`logical`), `site_distance`
#'   (distance to the nearest PolyASite cluster, `NA` if none) and
#'   `motif` (`logical`).
#' @examples
#' pools <- sqanti_end_pools(system.file(
#'   "extdata", "sqanti3_classification_sample.txt.gz",
#'   package = "IsoMethSim"
#' ))
#' vapply(pools, nrow, integer(1))
#' @export
sqanti_end_pools <- function(classification) {
  stopifnot(is.character(classification), length(classification) == 1)
  if (!file.exists(classification)) {
    stop("Missing SQANTI3 classification: ", classification)
  }
  table <- utils::read.delim(classification, colClasses = "character",
                             na.strings = character(), quote = "",
                             check.names = FALSE)
  missing <- setdiff(END_METRIC_COLUMNS, names(table))
  if (length(missing) > 0) {
    stop("The classification lacks the columns ",
         paste(missing, collapse = ", "), ".")
  }
  if (anyDuplicated(table$isoform)) {
    stop("Repeated isoforms in ", classification, ".")
  }
  as_flag <- function(values) toupper(trimws(values)) %in% END_TRUE_VALUES
  # Missing numbers are written as NA (or left empty).
  as_number <- function(values) {
    as.numeric(ifelse(values %in% END_MISSING_VALUES, NA, values))
  }
  metrics <- data.frame(
    perc_a = as_number(table$perc_A_downstream_TTS),
    within_site = as_flag(table$within_polyA_site),
    site_distance = as_number(table$dist_to_polyA_site),
    motif = as_flag(table$polyA_motif_found),
    row.names = table$isoform
  )
  category <- table$structural_category
  monoexonic <- as_number(table$exons) %in% 1
  result <- list(
    true = metrics[category == "full-splice_match", , drop = FALSE],
    artefact = metrics[category == "genic_intron" & monoexonic, ,
                       drop = FALSE]
  )
  return(result)
}

#' Default parameters of SimEndUsage
#'
#' Those of [iso_usage_defaults()] with the settings of the WP12
#' calibration (variable dispersion, no ambiguity and no expression
#' filter, which is left to the APA analysis) and the PAS layout and
#' artefact parameters of wp12_apa_sim.py 1.0.
#'
#' @return `list`. The isoform usage parameters plus `artefacts`
#'   (`"balanced"`: the priming rate only varies between samples, or
#'   `"shifted"`: it is `artefact_fold` times higher in group B),
#'   `max_clusters` (PAS clusters per gene, at most),
#'   `new_cluster_prob` (probability that an extra isoform opens a new
#'   cluster), `cluster_gap` (range of the distance between consecutive
#'   clusters, nt), `end_jitter` (largest distance of an end to its
#'   cluster, nt), `artefact_fraction` (share of genes with an
#'   internal-priming end), `artefact_beta` (beta shapes of its share of
#'   the gene counts), `artefact_log_sd` (log-scale sd of the per-sample
#'   priming rate), `artefact_fold`, `artefact_phi` (gamma-Poisson
#'   dispersion of the artefact counts) and `artefact_offset` (range of
#'   its distance upstream of the proximal cluster, nt).
#' @examples
#' str(end_usage_defaults())
#' @export
end_usage_defaults <- function() {
  result <- utils::modifyList(iso_usage_defaults(), list(
    dispersion = "var", ambiguity = FALSE, min_mean = 0, min_tx = 1,
    artefacts = "balanced", max_clusters = 4, new_cluster_prob = 0.5,
    cluster_gap = c(150, 2000), end_jitter = 15, artefact_fraction = 0.3,
    artefact_beta = c(1, 15), artefact_log_sd = 0.2, artefact_fold = 2,
    artefact_phi = 0.05, artefact_offset = c(300, 3000)
  ))
  return(result)
}

#' Simulator of 3' end usage
#'
#' @slot pools `list`. `true` and `artefact` pools of end metrics, from
#'   [sqanti_end_pools()].
#' @return An object of class `SimEndUsage`, made with
#'   [sim_end_usage()].
#' @examples
#' methods::getClass("SimEndUsage")
#' @export
setClass("SimEndUsage", contains = "SimIsoUsage",
         slots = c(pools = "list"))

#' Create a 3' end usage simulator
#'
#' The default reference is the set of genes of the tappAS tutorial, as
#' in the WP12 calibration of tappAS 2, and the default pools come from
#' the small SQANTI3 classification in `extdata` (a subsample of the
#' mouse Iso-Seq classification of the calibration); for a calibration
#' use pools from a full classification. Only two-group experiments
#' are supported.
#'
#' @param transcripts `data.frame` or `NULL`. Reference transcripts with
#'   `tx`, `gene` and `mu`; `NULL` uses the tutorial.
#' @param pools `list` or `NULL`. Output of [sqanti_end_pools()]; `NULL`
#'   uses the `extdata` classification.
#' @param ... Parameters that replace those of [end_usage_defaults()].
#' @return `SimEndUsage`.
#' @examples
#' tx <- read.delim(system.file("extdata", "tutorial_tx.tsv.gz",
#'                              package = "IsoMethSim"))
#' names(tx)[1] <- "tx"
#' tx <- tx[tx$gene %in% unique(tx$gene)[1:50], ]
#' dataset <- run_simulation(
#'   sim_end_usage(tx, replicas = 1, artefacts = "shifted"),
#'   two_group_experiment(3, seed = 1)
#' )
#' table(SummarizedExperiment::rowData(dataset)$is_artefact)
#' @export
sim_end_usage <- function(transcripts = NULL, pools = NULL, ...) {
  if (is.null(pools)) {
    pools <- sqanti_end_pools(system.file(
      "extdata", "sqanti3_classification_sample.txt.gz",
      package = "IsoMethSim"
    ))
  }
  valid_pools <- is.list(pools) &&
    all(c("true", "artefact") %in% names(pools)) &&
    all(vapply(pools[c("true", "artefact")], function(pool) {
      is.data.frame(pool) && nrow(pool) > 0 &&
        all(END_POOL_COLUMNS %in% names(pool))
    }, logical(1)))
  if (!valid_pools) {
    stop("pools must be the output of sqanti_end_pools(), with rows in ",
         "both pools.")
  }
  params <- utils::modifyList(end_usage_defaults(), list(...))
  unknown <- setdiff(names(params), names(end_usage_defaults()))
  if (length(unknown) > 0) {
    stop("Unknown parameters: ", paste(unknown, collapse = ", "))
  }
  if (!params$artefacts %in% c("balanced", "shifted")) {
    stop("artefacts must be balanced or shifted.")
  }
  usage_params <- params[names(iso_usage_defaults())]
  no_features <- data.frame(feature = character(), gene = character(),
                            cat = character(), tx = character())
  usage <- do.call(sim_iso_usage, c(list(transcripts = transcripts,
                                         features = no_features),
                                    usage_params))
  result <- methods::new("SimEndUsage", usage, name = "end-usage",
                         params = params, pools = pools)
  return(result)
}

#' Draw the PAS clusters and the 3' end of every isoform
#'
#' A gene with I isoforms gets K = min(max_clusters, 1 + Binomial(I - 1,
#' new_cluster_prob)) clusters; K random isoforms open one cluster each
#' and the others join a random cluster. Consecutive clusters are
#' `cluster_gap` apart and every end lies within `end_jitter` nt of its
#' cluster.
#'
#' @param tx `data.frame`. Transcripts with `gene`.
#' @param params `list`. Simulator parameters.
#' @return `data.frame`. One row per transcript: `strand`, `cluster` (0
#'   = proximal), `offset` (oriented position of the end relative to the
#'   proximal cluster) and `proximal_pos`; attribute `n_clusters` per
#'   gene, in the order of the sorted genes.
#' @keywords internal
end_layout <- function(tx, params) {
  stopifnot(is.data.frame(tx), is.list(params))
  # Radix sorting does not depend on the locale.
  genes <- sort(unique(tx$gene), method = "radix")
  n_genes <- length(genes)
  code <- match(tx$gene, genes)
  n_iso <- tabulate(code, n_genes)
  n_clusters <- pmin(params$max_clusters,
                     1 + stats::rbinom(n_genes, n_iso - 1,
                                       params$new_cluster_prob))
  # A random order of the isoforms of every gene: the first K open the
  # clusters and the others join one at random.
  position <- stats::ave(stats::runif(nrow(tx)), code, FUN = rank)
  k <- n_clusters[code]
  cluster <- ifelse(position <= k, position - 1,
                    floor(stats::runif(nrow(tx)) * k))
  centre <- matrix(0, nrow = n_genes, ncol = params$max_clusters)
  for (j in seq_len(params$max_clusters - 1)) {
    gap <- floor(stats::runif(n_genes, params$cluster_gap[1],
                              params$cluster_gap[2]))
    centre[, j + 1] <- centre[, j] + gap
  }
  jitter <- floor(stats::runif(nrow(tx), -params$end_jitter,
                               params$end_jitter + 1))
  strand <- ifelse(stats::runif(n_genes) < 0.5, "+", "-")
  result <- data.frame(
    strand = strand[code], cluster = cluster,
    offset = centre[cbind(code, cluster + 1)] + jitter,
    proximal_pos = code * END_GENE_SPACING
  )
  attr(result, "n_clusters") <- stats::setNames(n_clusters, genes)
  return(result)
}

#' Whether the usage of some PAS cluster of every gene changes
#'
#' @param tx `data.frame`. Transcripts with `gene`, `prop` and `prop2`.
#' @param layout `data.frame`. From end_layout.
#' @return `logical`. True APA of every gene, named by gene.
#' @keywords internal
apa_truth <- function(tx, layout) {
  stopifnot(nrow(tx) == nrow(layout))
  key <- paste(tx$gene, layout$cluster, sep = "\r")
  change <- abs(tapply(tx$prop2 - tx$prop, key, sum))
  gene_of_key <- tx$gene[match(names(change), key)]
  result <- tapply(change, gene_of_key, max) > ZERO_TOL
  return(result)
}

#' Add one internal-priming end to a share of the genes
#'
#' The artefact of a gene has mean counts equal to the gene total times
#' its share (beta) times the priming rate of the sample (log-normal,
#' `artefact_fold` times higher in group B when shifted), with
#' gamma-Poisson noise; it lies `artefact_offset` nt upstream of the
#' proximal cluster.
#'
#' @param counts `matrix`. Transcript counts, transcripts x samples.
#' @param tx `data.frame`. Transcripts with `gene` and `tx`.
#' @param layout `data.frame`. From end_layout.
#' @param params `list`. Simulator parameters.
#' @param in_b `logical`. Whether every sample is in group B.
#' @return `list`. `counts` (`matrix`, artefacts x samples), `layout`
#'   (`data.frame` with `gene`, `strand`, `cluster` = -1, `offset` and
#'   `proximal_pos`, artefact names as row names) and `rate` (priming
#'   rate of every sample).
#' @keywords internal
end_artefacts <- function(counts, tx, layout, params, in_b) {
  stopifnot(is.matrix(counts), nrow(counts) == nrow(tx),
            length(in_b) == ncol(counts))
  genes <- sort(unique(tx$gene), method = "radix")
  code <- match(tx$gene, genes)
  n_chosen <- floor(params$artefact_fraction * length(genes))
  chosen <- sort(sample.int(length(genes), n_chosen))
  share <- stats::rbeta(n_chosen, params$artefact_beta[1],
                        params$artefact_beta[2])
  log_rate <- stats::rnorm(ncol(counts), 0, params$artefact_log_sd)
  if (params$artefacts == "shifted") {
    log_rate[in_b] <- log_rate[in_b] + log(params$artefact_fold)
  }
  gene_total <- group_sums(counts, code, length(genes))[chosen, ,
                                                        drop = FALSE]
  mean <- gene_total * share *
    matrix(exp(log_rate), nrow = n_chosen, ncol = ncol(counts),
           byrow = TRUE)
  lam <- stats::rgamma(length(mean), shape = 1 / params$artefact_phi,
                       scale = mean * params$artefact_phi)
  art_names <- paste0(genes[chosen], "_artefact")
  extra <- matrix(stats::rpois(length(lam), lam), nrow = n_chosen,
                  dimnames = list(art_names, colnames(counts)))
  first <- match(genes[chosen], tx$gene)
  extra_layout <- data.frame(
    gene = genes[chosen], strand = layout$strand[first], cluster = -1,
    offset = -floor(stats::runif(n_chosen, params$artefact_offset[1],
                                 params$artefact_offset[2])),
    proximal_pos = layout$proximal_pos[first], row.names = art_names
  )
  storage.mode(extra) <- "integer"
  result <- list(counts = extra, layout = extra_layout,
                 rate = exp(log_rate))
  return(result)
}

#' Draw the filter metrics of every end from the pools
#'
#' @param is_artefact `logical`. Whether every end is an artefact.
#' @param pools `list`. `true` and `artefact` pools.
#' @return `data.frame`. One row of the matching pool per end, drawn
#'   with replacement, with the columns of the pools.
#' @keywords internal
draw_end_metrics <- function(is_artefact, pools) {
  stopifnot(is.logical(is_artefact), is.list(pools))
  result <- pools$true[rep(1, length(is_artefact)), END_POOL_COLUMNS]
  for (name in c("true", "artefact")) {
    rows <- if (name == "true") !is_artefact else is_artefact
    pool <- pools[[name]]
    picked <- sample.int(nrow(pool), sum(rows), replace = TRUE)
    result[rows, ] <- pool[picked, END_POOL_COLUMNS]
  }
  rownames(result) <- NULL
  return(result)
}

#' @describeIn SimEndUsage Draw the isoform truth (as SimIsoUsage), the
#'   PAS layout and the true APA of every gene.
#' @param object `SimEndUsage`.
#' @param simulation `CountSimulation`. Two groups, A first.
#' @export
setMethod("initializeData", "SimEndUsage", function(object, simulation) {
  if (simulation@type != "two_group") {
    stop("SimEndUsage simulates two-group experiments only.")
  }
  object <- methods::callNextMethod()
  tx <- object@truth$tx
  layout <- with_stream(simulation@seed, END_STREAM_LAYOUT,
                        end_layout(tx, object@params))
  object@truth$layout <- layout
  object@truth$apa <- apa_truth(tx, layout)
  result <- object
  return(result)
})

#' @describeIn SimEndUsage Draw the isoform counts (as SimIsoUsage) and
#'   the internal-priming artefacts.
#' @export
setMethod("simulateCounts", "SimEndUsage", function(object, simulation) {
  object <- methods::callNextMethod()
  groups <- simulation@design$group
  artefacts <- with_stream(simulation@seed, END_STREAM_ARTEFACT,
                           end_artefacts(object@sim_data$counts,
                                         object@truth$tx,
                                         object@truth$layout, object@params,
                                         groups == groups[length(groups)]))
  object@sim_data$artefacts <- artefacts
  result <- object
  return(result)
})

#' @describeIn SimEndUsage Build the isoform dataset (as SimIsoUsage),
#'   add the artefact ends of the genes kept and the end positions and
#'   filter metrics of every end.
#' @export
setMethod("postSimulation", "SimEndUsage", function(object, simulation) {
  usage <- methods::callNextMethod()
  truth <- object@truth
  artefacts <- object@sim_data$artefacts
  row_data <- as.data.frame(SummarizedExperiment::rowData(usage))
  row_data$is_artefact <- FALSE
  layout <- truth$layout[match(rownames(row_data), truth$tx$tx), ]
  kept_art <- artefacts$layout$gene %in% row_data$gene_id
  art_layout <- artefacts$layout[kept_art, , drop = FALSE]
  gene_rows <- match(art_layout$gene, row_data$gene_id)
  art_rows <- data.frame(
    gene_id = art_layout$gene, p1 = 0, p2 = 0, od = 1,
    dtu_type = row_data$dtu_type[gene_rows],
    de_fold = row_data$de_fold[gene_rows], het = FALSE,
    is_artefact = TRUE, row.names = rownames(art_layout)
  )
  row_data <- rbind(row_data, art_rows)
  ends <- rbind(layout[, c("strand", "cluster", "offset", "proximal_pos")],
                art_layout[, c("strand", "cluster", "offset",
                               "proximal_pos")])
  minus <- ends$strand == "-"
  row_data$chrom <- END_CHROM
  row_data$strand <- ends$strand
  row_data$cluster <- ends$cluster
  row_data$pas <- ifelse(minus, ends$proximal_pos - ends$offset,
                         ends$proximal_pos + ends$offset)
  metrics <- with_stream(simulation@seed, END_STREAM_METRICS,
                         draw_end_metrics(row_data$is_artefact,
                                          object@pools))
  row_data <- cbind(row_data, metrics)
  counts <- rbind(SummarizedExperiment::assay(usage, "counts"),
                  artefacts$counts[kept_art, , drop = FALSE])
  metadata <- S4Vectors::metadata(usage)
  genes <- metadata$genes
  genes$apa <- as.vector(truth$apa[genes$gene])
  genes$n_clusters <- as.vector(
    attr(truth$layout, "n_clusters")[genes$gene]
  )
  genes$artefact <- genes$gene %in% art_layout$gene
  metadata$genes <- genes
  metadata$artefact_rate <- stats::setNames(artefacts$rate,
                                            simulation@design$sample_id)
  result <- build_dataset(assays = list(counts = counts),
                          row_data = row_data, design = simulation@design,
                          metadata = metadata)
  return(result)
})
