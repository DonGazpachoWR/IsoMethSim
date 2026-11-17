# File: test-design-invariant.R
# Purpose: The two-group design gives, with the same seed, the same
#   datasets as version 0.99.0 (before the paired, time-course and
#   block designs), in the three simulators.
# Version: 1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17

test_that("two-group datasets are identical to those of 0.99.0", {
  reference <- readRDS(test_path("fixtures", "two_group_reference.rds"))
  current <- reference_datasets("small")
  expect_identical(names(current), names(reference))
  for (name in names(reference)) {
    expect_identical(current[[name]], reference[[name]], label = name)
  }
})
