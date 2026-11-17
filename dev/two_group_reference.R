# File: two_group_reference.R
# Purpose: Datasets of the two-group design of the three simulators for
#   a fixed set of seeds and options. Saved before the new designs were
#   added (0.99.0, commit 11acbee), they are the reference of the
#   invariant: with the same seed, the two-group design must give
#   identical() datasets in every later version.
#   Usage: Rscript two_group_reference.R PKG_DIR SIZE OUT_RDS
#   SIZE is "small" (the fixture of the tests) or "full" (default
#   sizes, checked once by hand).
# Version: 1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17

#' Simulate the reference datasets
#'
#' @param size `character(1)`. `"small"` or `"full"`.
#' @return `list`. Named `SummarizedExperiment` datasets.
reference_datasets <- function(size) {
  stopifnot(size %in% c("small", "full"))
  tx <- utils::read.delim(system.file("extdata", "tutorial_tx.tsv.gz",
                                      package = "IsoMethSim"))
  names(tx)[1] <- "tx"
  feats <- utils::read.delim(system.file("extdata",
                                         "tutorial_features.tsv.gz",
                                         package = "IsoMethSim"))
  small <- size == "small"
  if (small) {
    tx <- tx[tx$gene %in% unique(tx$gene)[1:40], ]
    feats <- feats[feats$tx %in% tx$tx, ]
  }
  replicas <- if (small) 2 else 4
  n_units <- if (small) 600 else 50000
  cells <- if (small) 15 else 100
  iso <- list(
    iso_default = list(1, 3, list()),
    iso_const = list(2, 3, list(dispersion = "const")),
    iso_ambiguity = list(3, 2, list(ambiguity = TRUE, n_boot = 5)),
    iso_mix_lib = list(4, 4, list(overdispersion = "mix",
                                  lib_range = c(0.5, 2))),
    iso_hetero = list(5, 3, list(hetero = 0.4)),
    iso_flat = list(6, 3, list(overdispersion = "flat"))
  )
  methyl <- list(
    methyl_bb_rrbs = list(1, 3, list(regime = "bb", profile = "rrbs")),
    methyl_bbconst_wgbs = list(2, 2, list(regime = "bbconst",
                                          profile = "wgbs")),
    methyl_flat_lr = list(3, 3, list(regime = "flat", profile = "lr")),
    methyl_mix_region = list(4, 3, list(regime = "mix",
                                        spatial = "region")),
    methyl_bb_lr_dmr = list(5, 2, list(profile = "lr", spatial = "dmr")),
    methyl_soft = list(6, 3, list(spatial = "soft")),
    methyl_mix_wgbs_mixed = list(7, 4, list(regime = "mix",
                                            profile = "wgbs",
                                            spatial = "mixed")),
    methyl_null = list(8, 3, list(dmc_share = 0))
  )
  result <- list()
  for (name in names(iso)) {
    setting <- iso[[name]]
    simulator <- do.call(sim_iso_usage,
                         c(list(tx, feats, replicas = replicas),
                           setting[[3]]))
    result[[name]] <- run_simulation(
      simulator, two_group_experiment(setting[[2]], seed = setting[[1]])
    )
  }
  for (seed in 1:2) {
    simulator <- sim_pseudobulk(tx, mean_cells = cells,
                                min_cells = cells %/% 3)
    result[[paste0("pseudobulk_s", seed)]] <- run_simulation(
      simulator, two_group_experiment(seed + 1, seed = seed)
    )
  }
  for (name in names(methyl)) {
    setting <- methyl[[name]]
    simulator <- do.call(sim_methyl_counts,
                         c(list(n_units = n_units), setting[[3]]))
    result[[name]] <- run_simulation(
      simulator, two_group_experiment(setting[[2]], seed = setting[[1]])
    )
  }
  return(result)
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 3) {
    stop("Usage: Rscript two_group_reference.R PKG_DIR SIZE OUT_RDS")
  }
  suppressPackageStartupMessages(pkgload::load_all(args[1], quiet = TRUE))
  datasets <- reference_datasets(args[2])
  saveRDS(datasets, args[3], compress = "xz")
  cat("datasets", length(datasets), "\n")
}

main()
