# File: semisimulate.R
# Purpose: Semi-simulation of benchmark datasets from real count matrices:
#   transcript swapping for differential transcript usage (satuRn),
#   proportion shifts of binary units for differential methylation and
#   binomial thinning for differential expression. Every function draws
#   2N samples of a single population, splits them into two groups and
#   adds known signal to the second one.
# Version: 0.1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17

#' Draw two groups of samples as satuRn's getBenchmark_data.
#'
#' Draws `2 n_per_group` sample names at random and labels them `a` and
#' `b` alternately, in the order drawn, before sorting by label. Since
#' the draw is random, this is a random balanced split. The alternation
#' reproduces the recycling of a two-element condition vector in the
#' original satuRn code, on which the bit-for-bit reproduction of its
#' datasets depends.
#'
#' @param sample_names `character`. Names of the samples of the
#'   population.
#' @param n_per_group `numeric(1)`. Samples per group.
#' @return `data.frame`. `sample_id` and `condition` (`a` or `b`), sorted
#'   by condition.
#' @keywords internal
draw_two_groups <- function(sample_names, n_per_group) {
  stopifnot(is.character(sample_names), is.numeric(n_per_group),
            length(n_per_group) == 1, n_per_group >= 1)
  if (2 * n_per_group > length(sample_names)) {
    stop("2 * n_per_group (", 2 * n_per_group, ") exceeds the ",
         length(sample_names), " samples of the population.")
  }
  drawn <- sample(sample_names, n_per_group * 2)
  design <- data.frame(sample_id = drawn, condition = c("a", "b"),
                       stringsAsFactors = FALSE)
  result <- design[sort.list(design$condition), ]
  return(result)
}

#' Check a count matrix and its transcript-to-gene table.
#'
#' @param counts `matrix` (numeric). Transcripts x samples, with row and
#'   column names.
#' @param tx2gene `data.frame`. Columns `isoform_id` and `gene_id`.
#' @return `logical(1)`. `TRUE` when the inputs are valid.
#' @keywords internal
check_transcript_input <- function(counts, tx2gene) {
  if (!is.matrix(counts) || !is.numeric(counts)) {
    stop("counts must be a numeric matrix.")
  }
  if (is.null(rownames(counts)) || is.null(colnames(counts))) {
    stop("counts needs transcript row names and sample column names.")
  }
  has_columns <- is.data.frame(tx2gene) &&
    all(c("isoform_id", "gene_id") %in% names(tx2gene))
  if (!has_columns) {
    stop("tx2gene must be a data.frame with isoform_id and gene_id.")
  }
  missing <- setdiff(rownames(counts), tx2gene$isoform_id)
  if (length(missing) > 0) {
    stop(length(missing), " transcripts of counts are not in tx2gene, ",
         "e.g. ", missing[1], ".")
  }
  result <- TRUE
  return(result)
}

#' Build a semisimulated transcript dataset as satuRn's benchmark.
#'
#' Body of satuRn's getBenchmark_data, kept in the order of its random
#' draws so that a seed gives the same dataset as satuRn and as
#' tappAS 2 (wp18k_gtex_sets.R).
#'
#' @param counts `matrix` (numeric). Transcripts x samples.
#' @param tx2gene `data.frame`. `isoform_id` and `gene_id`.
#' @param n_per_group `numeric(1)`. Samples per group.
#' @param seed `numeric(1)`. Seed of the dataset.
#' @param frac_genes `numeric(1)`. Share of the genes with swapped
#'   transcripts.
#' @return `list`. `data` (`matrix`, swapped counts), `design`
#'   (`data.frame`, `sample_id`, `condition`) and `metaInfo`
#'   (`data.frame`, `TXNAME`, `GENEID`, `txSwapped`,
#'   `nrSamplesPerCondition`), as in satuRn.
#' @keywords internal
swap_benchmark <- function(counts, tx2gene, n_per_group, seed,
                           frac_genes) {
  local_seed(seed)
  local_design <- draw_two_groups(colnames(counts), n_per_group)
  y <- edgeR::DGEList(counts = counts[, local_design$sample_id])
  design <- stats::model.matrix(~condition, data = local_design)
  keep <- edgeR::filterByExpr(y, design = design, min.count = 10,
                              min.total.count = 15, large.n = 10,
                              min.prop = 0.7)
  local_cm <- y$counts[keep, ]
  # Keep only the genes with two or more transcripts after filtering.
  local_tx <- tx2gene[which(tx2gene$isoform_id %in% rownames(local_cm)),
                      c("isoform_id", "gene_id")]
  tx_per_gene <- table(local_tx$gene_id)
  tx_per_gene <- tx_per_gene[which(tx_per_gene >= 2)]
  local_tx <- local_tx[which(local_tx$gene_id %in% names(tx_per_gene)), ]
  local_cm <- local_cm[which(rownames(local_cm) %in% local_tx$isoform_id), ]
  genes <- unique(local_tx$gene_id)
  genes_to_modify <- sample(x = genes,
                            size = round(length(genes) * frac_genes))
  samples_to_modify <- local_design$sample_id[
    which(local_design$condition == "b")
  ]
  # One draw of rbinom and one of sample per gene, in this order, as in
  # satuRn; a vectorized version would change the random stream.
  to_swap_all <- c()
  swapped_all <- c()
  for (gene in genes_to_modify) {
    current <- local_tx[which(local_tx$gene_id == gene), ]
    n_swap <- max(2, stats::rbinom(1, nrow(current), 1 / 3))
    to_swap <- sample(x = current$isoform_id, size = n_swap)
    swapped <- c(to_swap[-1], to_swap[1])
    swapped_all <- c(swapped_all, swapped)
    to_swap_all <- c(to_swap_all, to_swap)
  }
  modified_columns <- which(colnames(local_cm) %in% samples_to_modify)
  cm_swapped <- local_cm
  cm_swapped[to_swap_all, modified_columns] <-
    cm_swapped[swapped_all, modified_columns]
  local_tx$txSwapped <- vector(length = nrow(local_tx))
  local_tx[which(local_tx$isoform_id %in% swapped_all), "txSwapped"] <- TRUE
  local_tx$nrSamplesPerCondition <- n_per_group
  colnames(local_tx) <- c("TXNAME", "GENEID", "txSwapped",
                          "nrSamplesPerCondition")
  result <- list(data = cm_swapped, design = local_design,
                 metaInfo = local_tx)
  return(result)
}

#' Semi-simulate differential transcript usage by swapping transcripts.
#'
#' The procedure of satuRn (Gilis et al. 2021) on a single population:
#' draws `2 n_per_group` samples, keeps the transcripts that pass a
#' lenient `edgeR::filterByExpr` and belong to genes with two or more
#' kept transcripts, and, in `frac_genes` of those genes, permutes the
#' counts of 2 to about a third of the transcripts in the samples of
#' group `b`. Gene totals do not change, so library sizes and gene
#' expression stay those of the real samples. With the same seed the
#' dataset is identical to satuRn's and to that of tappAS 2
#' (wp18k_gtex_sets.R). `frac_genes = 0` gives a null dataset with the
#' same filter.
#'
#' @param counts `matrix` (numeric). Transcript counts of one
#'   population, transcripts x samples, with row and column names.
#' @param tx2gene `data.frame`. Columns `isoform_id` and `gene_id`, one
#'   row per transcript of `counts` at least.
#' @param n_per_group `numeric(1)`. Samples per group.
#' @param seed `numeric(1)`. Seed of the dataset.
#' @param frac_genes `numeric(1)`. Share of the kept genes with swapped
#'   transcripts, between 0 and 1. Default 0.15, as satuRn.
#' @return `SummarizedExperiment`. Assay `counts`; `colData` with
#'   `condition`; `rowData` with `gene_id`, `tx_swapped` and
#'   `gene_modified` (any transcript of the gene swapped); `metadata`
#'   with the method, the seed and the parameters.
#' @examples
#' set.seed(1)
#' counts <- matrix(rnbinom(600 * 12, mu = 50, size = 10), nrow = 600,
#'                  dimnames = list(sprintf("t%d", 1:600),
#'                                  sprintf("s%d", 1:12)))
#' tx2gene <- data.frame(isoform_id = rownames(counts),
#'                       gene_id = sprintf("g%d", rep(1:200, each = 3)))
#' dataset <- semisim_swap(counts, tx2gene, n_per_group = 4, seed = 1)
#' table(SummarizedExperiment::rowData(dataset)$tx_swapped)
#' @export
semisim_swap <- function(counts, tx2gene, n_per_group, seed,
                         frac_genes = 0.15) {
  check_transcript_input(counts, tx2gene)
  stopifnot(is.numeric(seed), length(seed) == 1, is.numeric(frac_genes),
            length(frac_genes) == 1, frac_genes >= 0, frac_genes <= 1)
  dataset <- swap_benchmark(counts, tx2gene, n_per_group, seed,
                            frac_genes)
  meta <- dataset$metaInfo[match(rownames(dataset$data),
                                 dataset$metaInfo$TXNAME), ]
  modified_genes <- unique(meta$GENEID[meta$txSwapped])
  row_data <- data.frame(gene_id = meta$GENEID,
                         tx_swapped = meta$txSwapped,
                         gene_modified = meta$GENEID %in% modified_genes,
                         row.names = meta$TXNAME)
  result <- build_dataset(
    assays = list(counts = dataset$data), row_data = row_data,
    design = dataset$design,
    metadata = list(method = "swap", seed = seed,
                    n_per_group = n_per_group, frac_genes = frac_genes)
  )
  return(result)
}

#' Semi-simulate differential methylation by shifting binary units.
#'
#' Draws `2 n_per_group` samples of a single population and, in
#' `frac_units` of the units with coverage, moves the level of group `b`
#' towards 0.5 by a shift drawn from Uniform(`delta_min`, `delta_max`).
#' The shift converts reads, so coverage does not change: when the
#' pooled level of the unit is below 0.5, every unmethylated read of
#' group `b` becomes methylated with probability `q = delta / (1 - p)`;
#' otherwise every methylated read becomes unmethylated with probability
#' `q = delta / p` (`p` is the pooled level of the drawn samples, and `q`
#' is capped at 1). The biological variation between samples is that of
#' the real data.
#'
#' @param methylated `matrix` (numeric). Methylated reads, units x
#'   samples, with row and column names.
#' @param coverage `matrix` (numeric). Total reads, same dimensions and
#'   names as `methylated`, never below it.
#' @param n_per_group `numeric(1)`. Samples per group.
#' @param seed `numeric(1)`. Seed of the dataset.
#' @param frac_units `numeric(1)`. Share of the units with coverage that
#'   change, between 0 and 1.
#' @param delta_min,delta_max `numeric(1)`. Range of the absolute shift
#'   of the level, between 0 and 1.
#' @return `SummarizedExperiment`. Assays `methylated` and `coverage`;
#'   `colData` with `condition`; `rowData` with `level` (pooled level of
#'   the drawn samples before the shift), `differential` and `shift`
#'   (signed target shift of group `b`, 0 when not differential).
#' @examples
#' dataset <- run_simulation(sim_methyl_counts(n_units = 2000),
#'                           two_group_experiment(3, seed = 1))
#' shifted <- semisim_shift(
#'   SummarizedExperiment::assay(dataset, "methylated"),
#'   SummarizedExperiment::assay(dataset, "coverage"), n_per_group = 2,
#'   seed = 1
#' )
#' sum(SummarizedExperiment::rowData(shifted)$differential)
#' @export
semisim_shift <- function(methylated, coverage, n_per_group, seed,
                          frac_units = 0.1, delta_min = 0.1,
                          delta_max = 0.3) {
  stopifnot(is.matrix(methylated), is.numeric(methylated),
            is.matrix(coverage), is.numeric(coverage),
            identical(dimnames(methylated), dimnames(coverage)),
            !is.null(colnames(coverage)), !is.null(rownames(coverage)),
            is.numeric(seed), length(seed) == 1, frac_units >= 0,
            frac_units <= 1, delta_min >= 0, delta_min <= delta_max,
            delta_max <= 1)
  if (any(methylated > coverage) || any(methylated < 0)) {
    stop("methylated must lie between 0 and coverage.")
  }
  local_seed(seed)
  design <- draw_two_groups(colnames(coverage), n_per_group)
  y <- methylated[, design$sample_id]
  m <- coverage[, design$sample_id]
  totals <- rowSums(m)
  level <- ifelse(totals > 0, rowSums(y) / totals, NA_real_)
  candidates <- which(totals > 0)
  chosen <- candidates[sample.int(length(candidates),
                                  round(length(candidates) * frac_units))]
  delta <- stats::runif(length(chosen), delta_min, delta_max)
  up <- level[chosen] < 0.5
  q <- pmin(1, ifelse(up, delta / (1 - level[chosen]),
                      delta / level[chosen]))
  in_b <- design$condition == "b"
  y_b <- y[chosen, in_b, drop = FALSE]
  m_b <- m[chosen, in_b, drop = FALSE]
  # rbinom recycles q along the columns of each unit, so the rows of
  # the matrices are filled unit by unit with their own probability.
  gained <- matrix(stats::rbinom(length(y_b), m_b - y_b, q),
                   nrow = nrow(y_b))
  lost <- matrix(stats::rbinom(length(y_b), y_b, q), nrow = nrow(y_b))
  # ifelse() takes the shape of its test, so the direction is spread
  # over the samples of group b.
  up_b <- matrix(up, nrow = nrow(y_b), ncol = ncol(y_b))
  y[chosen, in_b] <- ifelse(up_b, y_b + gained, y_b - lost)
  shift <- numeric(nrow(y))
  shift[chosen] <- ifelse(up, delta, -delta)
  row_data <- data.frame(level = level, differential = shift != 0,
                         shift = shift, row.names = rownames(y))
  result <- build_dataset(
    assays = list(methylated = y, coverage = m), row_data = row_data,
    design = design,
    metadata = list(method = "shift", seed = seed,
                    n_per_group = n_per_group, frac_units = frac_units,
                    delta_min = delta_min, delta_max = delta_max)
  )
  return(result)
}

#' Semi-simulate differential expression by binomial thinning.
#'
#' Draws `2 n_per_group` samples of a single population and gives
#' `frac_genes` of the features a log2 fold change between the groups,
#' with absolute value from Uniform(`lfc_min`, `lfc_max`) and random
#' sign. Counts can only be thinned, so a positive change thins group
#' `a` and a negative one thins group `b`, each count becoming
#' Binomial(count, 2^-|lfc|) (Gerard 2020, seqgendiff). Half the changes
#' are positive on average, so both groups lose about the same share of
#' their libraries; normalization still has to absorb it.
#'
#' @param counts `matrix` (numeric, whole numbers). Features x samples,
#'   with row and column names.
#' @param n_per_group `numeric(1)`. Samples per group.
#' @param seed `numeric(1)`. Seed of the dataset.
#' @param frac_genes `numeric(1)`. Share of features that change.
#' @param lfc_min,lfc_max `numeric(1)`. Range of the absolute log2 fold
#'   change, positive.
#' @return `SummarizedExperiment`. Assay `counts`; `colData` with
#'   `condition`; `rowData` with `differential` and `lfc` (log2 fold
#'   change of `b` over `a`, 0 when not differential).
#' @examples
#' set.seed(1)
#' counts <- matrix(rnbinom(600 * 12, mu = 50, size = 10), nrow = 600,
#'                  dimnames = list(sprintf("t%d", 1:600),
#'                                  sprintf("s%d", 1:12)))
#' tx2gene <- data.frame(isoform_id = rownames(counts),
#'                       gene_id = sprintf("g%d", rep(1:200, each = 3)))
#' dataset <- semisim_thin(counts, n_per_group = 4, seed = 1)
#' summary(SummarizedExperiment::rowData(dataset)$lfc)
#' @export
semisim_thin <- function(counts, n_per_group, seed, frac_genes = 0.1,
                         lfc_min = 0.5, lfc_max = 2) {
  stopifnot(is.matrix(counts), is.numeric(counts),
            !is.null(colnames(counts)), !is.null(rownames(counts)),
            is.numeric(seed), length(seed) == 1, frac_genes >= 0,
            frac_genes <= 1, lfc_min > 0, lfc_min <= lfc_max)
  if (any(counts < 0) || any(counts != round(counts))) {
    stop("counts must be non-negative whole numbers.")
  }
  local_seed(seed)
  design <- draw_two_groups(colnames(counts), n_per_group)
  x <- counts[, design$sample_id]
  chosen <- sample.int(nrow(x), round(nrow(x) * frac_genes))
  size <- stats::runif(length(chosen), lfc_min, lfc_max)
  lfc_chosen <- ifelse(stats::runif(length(chosen)) < 0.5, -size, size)
  in_b <- design$condition == "b"
  # A positive change thins group a, a negative one group b; the
  # probability of the group that keeps its counts is 1.
  prob <- outer(2^-abs(lfc_chosen), rep(1, ncol(x)))
  keeps <- outer(lfc_chosen > 0, in_b) | outer(lfc_chosen < 0, !in_b)
  prob[keeps] <- 1
  x[chosen, ] <- matrix(stats::rbinom(length(prob), x[chosen, ], prob),
                        nrow = length(chosen))
  lfc <- numeric(nrow(x))
  lfc[chosen] <- lfc_chosen
  row_data <- data.frame(differential = lfc != 0, lfc = lfc,
                         row.names = rownames(x))
  result <- build_dataset(
    assays = list(counts = x), row_data = row_data, design = design,
    metadata = list(method = "thin", seed = seed,
                    n_per_group = n_per_group, frac_genes = frac_genes,
                    lfc_min = lfc_min, lfc_max = lfc_max)
  )
  return(result)
}
