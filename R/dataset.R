# File: dataset.R
# Purpose: Common container of IsoMethSim datasets (a SummarizedExperiment
#   with the truth in rowData and the design in colData), pseudobulk
#   aggregation of cells by donor, and export to the plain-table format
#   of the tappAS 2 benchmarks.
# Version: 0.1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17

#' Build the SummarizedExperiment of a simulated dataset.
#'
#' @param assays `list`. Named matrices with the same dimensions and
#'   the same sample order as `design`.
#' @param row_data `data.frame`. One row per unit, the truth, with the
#'   unit names as row names.
#' @param design `data.frame`. One row per sample, with `sample_id` as
#'   first column.
#' @param metadata `list`. Method, seed and parameters.
#' @return `SummarizedExperiment`.
#' @keywords internal
build_dataset <- function(assays, row_data, design, metadata) {
  stopifnot(is.list(assays), is.data.frame(row_data),
            is.data.frame(design), is.list(metadata))
  col_data <- S4Vectors::DataFrame(design[, -1, drop = FALSE],
                                   row.names = design$sample_id)
  result <- SummarizedExperiment::SummarizedExperiment(
    assays = assays, rowData = S4Vectors::DataFrame(row_data),
    colData = col_data, metadata = metadata
  )
  return(result)
}

#' Sum single-cell counts by donor.
#'
#' Builds one pseudobulk sample per donor by summing the counts of its
#' cells, after leaving out the donors with fewer than `min_cells`
#' cells. Non-integer counts (e.g. Salmon estimates) are rounded after
#' summing.
#'
#' @param cell_counts `matrix` or `Matrix` (numeric). Features x cells,
#'   with row names.
#' @param donor `character` or `factor`. Donor of every cell, in the
#'   order of the columns.
#' @param min_cells `numeric(1)`. Minimum number of cells of a donor.
#' @param cell_data `data.frame` or `NULL`. Optional per-cell table in
#'   column order; the columns that are constant within every kept donor
#'   (e.g. condition) are carried to the donor samples.
#' @return `SummarizedExperiment`. Assay `counts` (features x donors);
#'   `colData` with `n_cells` and the carried columns.
#' @examples
#' cells <- matrix(rpois(40, 3), nrow = 4,
#'                 dimnames = list(sprintf("t%d", 1:4), sprintf("c%d", 1:10)))
#' donors <- pseudobulk(cells, rep(c("d1", "d2"), each = 5))
#' SummarizedExperiment::assay(donors)
#' @export
pseudobulk <- function(cell_counts, donor, min_cells = 1,
                       cell_data = NULL) {
  stopifnot(length(dim(cell_counts)) == 2,
            !is.null(rownames(cell_counts)),
            length(donor) == ncol(cell_counts), !anyNA(donor),
            is.numeric(min_cells), length(min_cells) == 1)
  bad_cell_data <- !is.data.frame(cell_data) ||
    nrow(cell_data) != ncol(cell_counts)
  if (!is.null(cell_data) && bad_cell_data) {
    stop("cell_data must be a data.frame with one row per cell.")
  }
  donor <- as.character(donor)
  n_cells <- table(donor)
  kept <- names(n_cells)[n_cells >= min_cells]
  if (length(kept) == 0) {
    stop("No donor has at least ", min_cells, " cells.")
  }
  in_kept <- donor %in% kept
  # A product with the cell-to-donor indicator sums the cells of every
  # donor and works for dense and sparse matrices alike.
  indicator <- outer(donor[in_kept], kept, "==") * 1
  summed <- round(as.matrix(cell_counts[, in_kept, drop = FALSE] %*%
                              indicator))
  dimnames(summed) <- list(rownames(cell_counts), kept)
  design <- data.frame(sample_id = kept,
                       n_cells = as.integer(n_cells[kept]))
  if (!is.null(cell_data)) {
    by_donor <- split(cell_data[in_kept, , drop = FALSE], donor[in_kept])
    constant <- vapply(names(cell_data), function(column) {
      all(vapply(by_donor, function(part) {
        length(unique(part[[column]])) == 1
      }, logical(1)))
    }, logical(1))
    for (column in names(cell_data)[constant]) {
      design[[column]] <- vapply(by_donor[kept], function(part) {
        as.character(part[[column]][1])
      }, character(1))
    }
  }
  result <- build_dataset(
    assays = list(counts = summed),
    row_data = data.frame(row.names = rownames(summed)), design = design,
    metadata = list(method = "pseudobulk", min_cells = min_cells)
  )
  return(result)
}

#' Write a transcript dataset in the tappAS 2 benchmark format.
#'
#' Writes the three tables that the tappAS 2 benchmark scripts read
#' (wp18e_export_saturn.R): `counts.tsv.gz` (transcript and one column
#' per sample), `design.tsv` (sample, condition) and `meta.tsv.gz`
#' (transcript, gene, gene_modified as 0/1). The files are the same as
#' those of the original exporter for the same dataset.
#'
#' @param dataset `SummarizedExperiment`. Assay `counts`, `colData`
#'   with `condition` and `rowData` with `gene_id` and `gene_modified`
#'   (as from [semisim_swap()]).
#' @param out_dir `character(1)`. Output folder, created if missing.
#' @return `integer(1)`. Number of transcripts written.
#' @examples
#' set.seed(1)
#' counts <- matrix(rnbinom(600 * 12, mu = 50, size = 10), nrow = 600,
#'                  dimnames = list(sprintf("t%d", 1:600),
#'                                  sprintf("s%d", 1:12)))
#' tx2gene <- data.frame(isoform_id = rownames(counts),
#'                       gene_id = sprintf("g%d", rep(1:200, each = 3)))
#' dataset <- semisim_swap(counts, tx2gene, n_per_group = 4, seed = 1)
#' write_benchmark(dataset, file.path(tempdir(), "swap"))
#' @export
write_benchmark <- function(dataset, out_dir) {
  stopifnot(methods::is(dataset, "SummarizedExperiment"),
            is.character(out_dir), length(out_dir) == 1)
  row_data <- SummarizedExperiment::rowData(dataset)
  col_data <- SummarizedExperiment::colData(dataset)
  complete <- all(c("gene_id", "gene_modified") %in% names(row_data)) &&
    "condition" %in% names(col_data) &&
    "counts" %in% SummarizedExperiment::assayNames(dataset)
  if (!complete) {
    stop("dataset needs assay counts, rowData gene_id and gene_modified ",
         "and colData condition.")
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  counts <- SummarizedExperiment::assay(dataset, "counts")
  table <- data.frame(transcript = rownames(counts), counts,
                      check.names = FALSE)
  utils::write.table(table, gzfile(file.path(out_dir, "counts.tsv.gz")),
                     sep = "\t", quote = FALSE, row.names = FALSE)
  utils::write.table(data.frame(sample = colnames(counts),
                                condition = col_data$condition),
                     file.path(out_dir, "design.tsv"), sep = "\t",
                     quote = FALSE, row.names = FALSE)
  utils::write.table(
    data.frame(transcript = rownames(counts), gene = row_data$gene_id,
               gene_modified = as.integer(row_data$gene_modified)),
    gzfile(file.path(out_dir, "meta.tsv.gz")), sep = "\t", quote = FALSE,
    row.names = FALSE
  )
  result <- nrow(counts)
  return(result)
}

#' Write a table as pandas does, with the first column as index
#'
#' Logical columns are written as `True` and `False`, as pandas, so
#' that the tappAS 2 readers parse them.
#'
#' @param table `data.frame`. Table to write.
#' @param path `character(1)`. Output file; `.gz` is compressed.
#' @return `logical(1)`. `TRUE` once written.
#' @keywords internal
write_pandas <- function(table, path) {
  stopifnot(is.data.frame(table), is.character(path))
  logical_columns <- vapply(table, is.logical, logical(1))
  table[logical_columns] <- lapply(table[logical_columns], function(x) {
    ifelse(x, "True", "False")
  })
  connection <- if (endsWith(path, ".gz")) gzfile(path) else path
  utils::write.table(table, connection, sep = "\t", quote = FALSE,
                     row.names = FALSE)
  result <- TRUE
  return(result)
}

#' Write an isoform usage dataset in the WP08 format of tappAS 2
#'
#' Writes the files that the tappAS 2 usage benchmarks read
#' (wp08_sim.py): `counts.tsv.gz`, `tx.tsv.gz` (gene, p1, p2, od),
#' `genes.tsv.gz` (dtu, dtu_type, de_fold and, with heterogeneity,
#' het), `features.tsv.gz`, `classes.tsv.gz` and `class_inc.tsv.gz`.
#'
#' @param dataset `SummarizedExperiment`. Output of a [SimIsoUsage-class]
#'   simulation.
#' @param out_dir `character(1)`. Output folder, created if missing.
#' @return `integer(1)`. Number of transcripts written.
#' @examples
#' tx <- read.delim(system.file("extdata", "tutorial_tx.tsv.gz",
#'                              package = "IsoMethSim"))
#' names(tx)[1] <- "tx"
#' tx <- tx[tx$gene %in% unique(tx$gene)[1:50], ]
#' dataset <- run_simulation(sim_iso_usage(tx, replicas = 1),
#'                           two_group_experiment(3, seed = 1))
#' write_usage_dataset(dataset, file.path(tempdir(), "usage"))
#' @export
write_usage_dataset <- function(dataset, out_dir) {
  stopifnot(methods::is(dataset, "SummarizedExperiment"),
            is.character(out_dir), length(out_dir) == 1)
  meta <- S4Vectors::metadata(dataset)
  if (!all(c("genes", "features", "classes", "class_inc") %in%
             names(meta))) {
    stop("dataset is not an isoform usage simulation.")
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  row_data <- SummarizedExperiment::rowData(dataset)
  counts <- SummarizedExperiment::assay(dataset, "counts")
  path <- function(name) file.path(out_dir, name)
  write_pandas(data.frame(tx = rownames(counts), counts,
                          check.names = FALSE), path("counts.tsv.gz"))
  write_pandas(data.frame(tx = rownames(counts), gene = row_data$gene_id,
                          p1 = row_data$p1, p2 = row_data$p2,
                          od = row_data$od), path("tx.tsv.gz"))
  write_pandas(meta$genes, path("genes.tsv.gz"))
  write_pandas(meta$features, path("features.tsv.gz"))
  write_pandas(meta$classes, path("classes.tsv.gz"))
  write_pandas(meta$class_inc, path("class_inc.tsv.gz"))
  result <- nrow(counts)
  return(result)
}

#' Write a methylation dataset in the WP18p format of tappAS 2
#'
#' Writes `meth.tsv.gz` (test, pos and `m_<sample>`, `y_<sample>` for
#' every sample), `design.tsv` (sample, group) and `truth.tsv.gz` (test,
#' dmc, mu_a, mu_b, rho, dmr), the files that the WP18p methods
#' (wp18p_r.R) read.
#'
#' @param dataset `SummarizedExperiment`. Output of a
#'   [SimMethylCounts-class] simulation.
#' @param out_dir `character(1)`. Output folder, created if missing.
#' @return `integer(1)`. Number of CpGs written.
#' @examples
#' dataset <- run_simulation(sim_methyl_counts(n_units = 2000),
#'                           two_group_experiment(3, seed = 1))
#' write_methylation_dataset(dataset, file.path(tempdir(), "meth"))
#' @export
write_methylation_dataset <- function(dataset, out_dir) {
  stopifnot(methods::is(dataset, "SummarizedExperiment"),
            all(c("methylated", "coverage") %in%
                  SummarizedExperiment::assayNames(dataset)),
            is.character(out_dir), length(out_dir) == 1)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  y <- SummarizedExperiment::assay(dataset, "methylated")
  m <- SummarizedExperiment::assay(dataset, "coverage")
  row_data <- SummarizedExperiment::rowData(dataset)
  interleaved <- do.call(cbind, lapply(seq_len(ncol(y)), function(k) {
    stats::setNames(data.frame(m[, k], y[, k]),
                    paste0(c("m_", "y_"), colnames(y)[k]))
  }))
  write_pandas(data.frame(test = rownames(y), pos = row_data$position,
                          interleaved, check.names = FALSE),
               file.path(out_dir, "meth.tsv.gz"))
  write_pandas(data.frame(
    sample = colnames(y), group = SummarizedExperiment::colData(dataset)$group
  ), file.path(out_dir, "design.tsv"))
  write_pandas(data.frame(test = rownames(y), dmc = row_data$dmc,
                          mu_a = row_data$mu_a, mu_b = row_data$mu_b,
                          rho = row_data$rho, dmr = row_data$dmr),
               file.path(out_dir, "truth.tsv.gz"))
  result <- nrow(y)
  return(result)
}
