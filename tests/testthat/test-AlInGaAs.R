library(ingaasp2rcpp)
context("AlInGaAs: In(1-x-z)Ga(x)Al(z)As on InP")

# Notation: x = Ga, z = Al, As = 1. The paper calls the Al fraction y.
#
# Functions under test:
#   AQ_Eg_unstrained(x, z), AQ_eps_xz_f1(x, z), AQ_Eg_XZ(x, z)  scalar
#   modAQ_Eg_XZ(x, z), modAQ_eps_xz_f1(x, z)                     vectorized
#   modAQ_XZ_PLStrain(PL, strain) -> matrix X, Z, NA when no composition
#
# How it is verified:
#   1. paper equations  - own transcription of eq. (2), (4)-(15) and Table I
#   2. known materials  - binaries, lattice matched InGaAs and InAlAs
#   3. InGaAsP          - unchanged, and InGaAs strain agrees between models
#   4. Fig. 2(b)        - digitized curves from the paper
#   5. reverse          - round trip over the whole triangle x + z <= 1 and
#                         brute force scan over the whole PL, strain range

comp_tol <- 1e-5
PL_tol <- 0.05
strain_tol <- 1e-6
eg2pl <- function(Eg) Eg2PL_f1(1) / Eg

# 1. Paper equations, written out here independently of src/ ----------------

tab1 <- list(a = c(GaAs = 0.56533, InAs = 0.60584, AlAs = 0.5660),  # nm
             C11 = c(GaAs = 11.879, InAs = 8.329, AlAs = 12.5),
             C12 = c(GaAs = 5.376, InAs = 4.526, AlAs = 5.34),
             ac = c(GaAs = -7.17, InAs = -5.08, AlAs = -5.64),
             av = c(GaAs = 1.16, InAs = 1.00, AlAs = 2.47),
             b = c(GaAs = -1.7, InAs = -1.8, AlAs = -1.5))
a_InP <- 0.58688
interp <- function(v, x, z) unname(v["InAs"] * (1 - x - z) + v["GaAs"] * x + v["AlAs"] * z)
paper_Eg0 <- function(x, z) {
  0.36 + 2.093 * z + 0.629 * x + 0.577 * z^2 + 0.436 * x^2 + 1.013 * x * z -
    2.0 * x * z * (1 - x - z)
}
paper_strain <- function(x, z) {
  a <- interp(tab1$a, x, z)
  (a_InP - a) / a
}
paper_Eg <- function(x, z) {
  e <- paper_strain(x, z)
  r <- interp(tab1$C12, x, z) / interp(tab1$C11, x, z)
  dEc <- 2 * interp(tab1$ac, x, z) * (1 - r) * e
  P <- -2 * interp(tab1$av, x, z) * (1 - r) * e
  Q <- -interp(tab1$b, x, z) * (1 + 2 * r) * e
  pmin(paper_Eg0(x, z) + dEc + P + Q, paper_Eg0(x, z) + dEc + P - Q)
}

triangle <- function(step) {
  g <- expand.grid(x = seq(0, 1, step), z = seq(0, 1, step))
  g[g$x + g$z <= 1 + 1e-9, ]
}

test_that("unstrained bandgap is eq. (4)", {
  g <- triangle(0.05)
  expect_equal(mapply(AQ_Eg_unstrained, g$x, g$z), paper_Eg0(g$x, g$z), tolerance = 1e-12)
})

test_that("strain uses Table I lattice constants, AlAs a = 5.660 A", {
  g <- triangle(0.05)
  expect_equal(modAQ_eps_xz_f1(g$x, g$z), paper_strain(g$x, g$z), tolerance = 1e-12)
  expect_equal(AQ_eps_xz_f1(0, 1), (a_InP - 0.5660) / 0.5660, tolerance = 1e-12)
})

test_that("strained bandgap is eq. (14), (15), smaller of hh and lh", {
  g <- triangle(0.05)
  expect_equal(modAQ_Eg_XZ(g$x, g$z), paper_Eg(g$x, g$z), tolerance = 1e-12)
  expect_equal(modAQ_Eg_XZ(g$x, g$z), mapply(AQ_Eg_XZ, g$x, g$z))
})

# 2. Known materials ----------------------------------------------------------

test_that("binary bandgaps without strain correction match eq. (4)", {
  expect_equal(AQ_Eg_unstrained(0, 0), 0.36)   # InAs
  expect_equal(AQ_Eg_unstrained(1, 0), 1.425)  # GaAs
  expect_equal(AQ_Eg_unstrained(0, 1), 3.03)   # AlAs
})

test_that("lattice matched InGaAs and InAlAs are about 0.47 Ga and 0.48 Al", {
  x <- uniroot(function(x) AQ_eps_xz_f1(x, 0), c(0, 1), tol = 1e-12)$root
  z <- uniroot(function(z) AQ_eps_xz_f1(0, z), c(0, 1), tol = 1e-12)$root
  expect_equal(x, 0.468, tolerance = 1e-3)
  expect_equal(z, 0.476, tolerance = 1e-3)
  # no strain, so no strain shift: Eg is eq. (4)
  expect_equal(AQ_Eg_XZ(x, 0), AQ_Eg_unstrained(x, 0), tolerance = 1e-9)
  expect_equal(AQ_Eg_XZ(0, z), AQ_Eg_unstrained(0, z), tolerance = 1e-9)
})

# 3. InGaAsP ------------------------------------------------------------------

test_that("InGaAs strain is the same in both models", {
  x <- seq(0, 1, 0.05)
  expect_equal(modAQ_eps_xz_f1(x, 0), modPQ_eps_xy_f1(x, 1), tolerance = 1e-12)
})

test_that("InGaAsP results are unchanged", {
  g <- expand.grid(x = c(0, 0.2, 0.47, 1), y = c(0, 0.5, 1))
  expect_equal(modPQ_Eg_XY(g$x, g$y),
               c(1.3500000000, 1.3641874608, 1.4350832396, 1.7320697581, 0.8550358403,
                 0.9733258192, 1.0519638396, 1.3009998907, 0.4062057567, 0.5355753508,
                 0.7323738690, 0.9488828368), tolerance = 1e-9)
  expect_equal(modPQ_eps_xy_f1(g$x, g$y),
               c(0.0000000000, 0.0144611885, 0.0346604553, 0.0767452527, -0.0158964384,
                 -0.0021185936, 0.0171052465, 0.0570795583, -0.0312953915, -0.0181651493,
                 0.0001358213, 0.0381193285), tolerance = 1e-9)
})

# 4. Fig. 2(b) of the paper ---------------------------------------------------

# Model Eg on a line with one fraction fixed, at a given strain. NA when the
# point lies outside the triangle (traced dashes touching the line end).
Eg_on_line <- function(fixed, strain, fixed_is_Ga) {
  vapply(strain, function(s) {
    f <- if (fixed_is_Ga) function(v) AQ_eps_xz_f1(fixed, v) - s
         else function(v) AQ_eps_xz_f1(v, fixed) - s
    if (f(0) * f(1 - fixed) > 0) return(NA_real_)
    v <- uniroot(f, c(0, 1 - fixed), tol = 1e-12)$root
    if (fixed_is_Ga) AQ_Eg_XZ(fixed, v) else AQ_Eg_XZ(v, fixed)
  }, 0)
}

# Scan pixel is 0.0044 eV, so up to about 3 pixels for single points
test_that("constant Ga lines of Fig. 2(b) follow the model", {
  for (ga in sort(unique(fig2b$Ga))) {
    d <- fig2b[fig2b$curve == "constant Ga" & fig2b$Ga == ga, ]
    err <- d$Eg - Eg_on_line(ga, d$strain, TRUE)
    info <- paste("Ga", ga)
    expect_gt(mean(!is.na(err)), 0.7, label = info)
    expect_lt(median(abs(err), na.rm = TRUE), 0.004, label = info)
    expect_lt(max(abs(err), na.rm = TRUE), 0.015, label = info)
  }
})

test_that("each dashed piece of Fig. 2(b) is one of the Al = 0.0..0.7 lines", {
  for (k in unique(fig2b$line[fig2b$curve == "constant Al"])) {
    d <- fig2b[fig2b$curve == "constant Al" & fig2b$line == k, ]
    fit <- sapply(seq(0, 0.7, 0.1), function(al) {
      err <- d$Eg - Eg_on_line(al, d$strain, FALSE)
      if (mean(!is.na(err)) < 0.9) Inf else median(abs(err), na.rm = TRUE)
    })
    expect_lt(min(fit), 0.004, label = paste("dashed piece", k))
  }
})

test_that("Fig. 2(b) is reproduced, not mirrored: solid lines are constant Ga", {
  # The figure labels the top solid line y = 0.0. Read as Al = 0 it misses badly.
  d <- fig2b[fig2b$curve == "constant Ga" & fig2b$Ga == 0, ]
  err <- d$Eg - Eg_on_line(0, d$strain, FALSE)
  expect_gt(mean(!is.na(err)), 0.9)
  expect_gt(median(abs(err), na.rm = TRUE), 0.1)
})

# 5. Reverse: PL, strain -> x, z ---------------------------------------------

forward <- function(x, z) list(PL = eg2pl(modAQ_Eg_XZ(x, z)), strain = modAQ_eps_xz_f1(x, z))

test_that("x,z round trip over the whole triangle, edges and corners", {
  s <- seq(0, 1, 0.01)
  g <- rbind(triangle(0.02),
             data.frame(x = 0, z = s), data.frame(x = s, z = 0), data.frame(x = s, z = 1 - s))
  f <- forward(g$x, g$z)
  r <- modAQ_XZ_PLStrain(f$PL, f$strain)
  expect_equal(sum(is.na(r)), 0)
  expect_lt(max(abs(r[, "X"] - g$x)), comp_tol)
  expect_lt(max(abs(r[, "Z"] - g$z)), comp_tol)
})

test_that("random compositions in the triangle round trip", {
  set.seed(2)
  u <- matrix(runif(4000), ncol = 2)
  flip <- rowSums(u) > 1
  u[flip, ] <- 1 - u[flip, ]
  f <- forward(u[, 1], u[, 2])
  r <- modAQ_XZ_PLStrain(f$PL, f$strain)
  expect_equal(sum(is.na(r)), 0)
  expect_lt(max(abs(r[, "X"] - u[, 1])), comp_tol)
  expect_lt(max(abs(r[, "Z"] - u[, 2])), comp_tol)
})

test_that("solved or rejected agrees with a scan over the whole PL, strain range", {
  # Range of the triangle, then sweep past both ends
  g <- triangle(0.01)
  f <- forward(g$x, g$z)
  PL <- seq(floor(min(f$PL) / 10) * 10 - 50, ceiling(max(f$PL) / 10) * 10 + 50, 10)
  st <- seq(floor(min(f$strain) * 400) / 400 - 0.005, ceiling(max(f$strain) * 400) / 400 + 0.005, 0.0025)
  cases <- expand.grid(PL = PL, strain = st)
  r <- modAQ_XZ_PLStrain(cases$PL, cases$strain)
  margin <- 2e-3

  for (s in st) {
    # Constant strain line: lattice constant is linear in x and z, eq. (2), (5)
    x <- seq(0, 1, 0.0005)
    a <- a_InP / (1 + s)
    z <- (a - tab1$a[["InAs"]] - x * (tab1$a[["GaAs"]] - tab1$a[["InAs"]])) /
      (tab1$a[["AlAs"]] - tab1$a[["InAs"]])
    keep <- z >= 0 & x + z <= 1
    this <- which(cases$strain == s)
    if (!any(keep)) {
      expect_true(all(is.na(r[this, ])), label = paste("strain", s))
      next
    }
    Eg <- modAQ_Eg_XZ(x[keep], z[keep])
    target <- modPQ_PL2Eg(cases$PL[this])
    reachable <- target > min(Eg) + margin & target < max(Eg) - margin
    outside <- target < min(Eg) - margin | target > max(Eg) + margin
    expect_true(all(!is.na(r[this[reachable], "X"])), label = paste("strain", s))
    expect_true(all(is.na(r[this[outside], "X"])), label = paste("strain", s))
  }

  solved <- which(!is.na(r[, "X"]))
  expect_gt(length(solved), 1000)
  expect_true(all(r[solved, ] >= 0 & rowSums(r[solved, , drop = FALSE]) <= 1 + 1e-9))
  back <- forward(r[solved, "X"], r[solved, "Z"])
  expect_lt(max(abs(back$PL - cases$PL[solved])), PL_tol)
  expect_lt(max(abs(back$strain - cases$strain[solved])), strain_tol)
})

test_that("reverse returns one row per input, named X and Z, NA when impossible", {
  r <- modAQ_XZ_PLStrain(c(1300, 1550, 300), 0)
  expect_equal(dim(r), c(3L, 2L))
  expect_equal(colnames(r), c("X", "Z"))
  expect_false(any(is.na(r[1:2, ])))
  expect_true(all(is.na(r[3, ])))
  expect_true(all(is.na(modAQ_XZ_PLStrain(NA, 0))))
  expect_true(all(is.na(modAQ_XZ_PLStrain(1300, NA))))
  expect_true(all(is.na(modAQ_XZ_PLStrain(0, 0))))
})

test_that("lattice matched 1300 nm and 1550 nm compositions are on the 0 strain line", {
  r <- modAQ_XZ_PLStrain(c(1300, 1550), 0)
  expect_lt(max(abs(modAQ_eps_xz_f1(r[, "X"], r[, "Z"]))), strain_tol)
  expect_equal(eg2pl(modAQ_Eg_XZ(r[, "X"], r[, "Z"])), c(1300, 1550), tolerance = 1e-6)
})
