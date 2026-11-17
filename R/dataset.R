# File: dataset.R
# Purpose: Common container of countsim datasets (a SummarizedExperiment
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
