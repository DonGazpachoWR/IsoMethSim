# File: test-semisim-swap.R
# Purpose: semisim_swap() and write_benchmark() reproduce exactly the
#   original tappAS 2 semisimulation (benchmark_set() of
#   wp18k_gtex_sets.R and write_dataset() of wp18e_export_saturn.R),
#   frozen in fixtures/legacy_swap.rds by dev/make_legacy_fixture.R.
# Version: 0.1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17

legacy <- readRDS(test_path("fixtures", "legacy_swap.rds"))

test_that("the internal builder is identical to the original", {
  for (case in legacy$cases) {
    rebuilt <- IsoMethSim:::swap_benchmark(legacy$input$counts,
                                           legacy$input$tx_info, case$size,
                                           case$seed, frac_genes = 0.15)
    expect_identical(rebuilt, case$dataset)
  }
})

test_that("semisim_swap carries the same counts, design and truth", {
  for (case in legacy$cases) {
    dataset <- semisim_swap(legacy$input$counts, legacy$input$tx_info,
                            case$size, case$seed)
    counts <- SummarizedExperiment::assay(dataset, "counts")
    expect_identical(counts, case$dataset$data)
    expect_identical(SummarizedExperiment::colData(dataset)$condition,
                     case$dataset$design$condition)
    meta <- case$dataset$metaInfo
    swapped <- meta$txSwapped[match(rownames(counts), meta$TXNAME)]
    expect_identical(SummarizedExperiment::rowData(dataset)$tx_swapped,
                     swapped)
  }
})

test_that("write_benchmark writes the same files as the original", {
  for (case in legacy$cases) {
    dataset <- semisim_swap(legacy$input$counts, legacy$input$tx_info,
                            case$size, case$seed)
    out_dir <- withr_tempdir()
    write_benchmark(dataset, out_dir)
    for (file in names(case$files)) {
      expect_identical(readLines(file.path(out_dir, file)),
                       case$files[[file]], label = file)
    }
  }
})

test_that("frac_genes = 0 gives a null dataset with the same filter", {
  case <- legacy$cases[[1]]
  null_set <- semisim_swap(legacy$input$counts, legacy$input$tx_info,
                           case$size, case$seed, frac_genes = 0)
  expect_false(any(SummarizedExperiment::rowData(null_set)$tx_swapped))
  expect_identical(rownames(null_set), rownames(case$dataset$data))
})

test_that("bad inputs fail with clear errors", {
  input <- legacy$input
  expect_error(semisim_swap(input$counts, input$tx_info[-1, ], 3, 1),
               "not in tx2gene")
  expect_error(semisim_swap(input$counts, input$tx_info, 100, 1),
               "exceeds")
})
