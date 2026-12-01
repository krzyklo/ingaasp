library(ingaasp2rcpp)
context("InGaAsP: x from y and strain, PQ_X_YStrain")

# PQ_X_YStrain(y, strain) solves eq. (1) for x, so the composition it gives
# must have exactly that strain, over the whole y and strain range.

grid <- expand.grid(y = seq(0, 1, 0.05), strain = seq(-0.03, 0.03, 0.005))

test_that("composition from PQ_X_YStrain has the requested strain", {
  x <- mapply(PQ_X_YStrain, grid$y, grid$strain)
  expect_lt(max(abs(mapply(PQ_eps_xy_f1, x, grid$y) - grid$strain)), 1e-12)
})

test_that("PQ_X_YStrain is the inverse of PQ_Y_XStrain", {
  x <- mapply(PQ_X_YStrain, grid$y, grid$strain)
  expect_equal(mapply(PQ_Y_XStrain, x, grid$strain), grid$y, tolerance = 1e-10)
})

test_that("lattice matched values on InP", {
  expect_equal(PQ_X_YStrain(0, 0), 0)                    # InP
  expect_equal(PQ_X_YStrain(1, 0), 0.468, tolerance = 1e-3)  # In0.53Ga0.47As, unchanged
  expect_equal(PQ_X_YStrain(0.5, 0), 0.2303, tolerance = 1e-3)
})
