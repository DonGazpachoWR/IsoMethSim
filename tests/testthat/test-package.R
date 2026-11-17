# File: test-package.R
# Purpose: Smoke test that the package loads.
# Version: 0.0.0.9000
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17

test_that("the package namespace loads", {
  expect_true(isNamespaceLoaded("IsoMethSim"))
})
