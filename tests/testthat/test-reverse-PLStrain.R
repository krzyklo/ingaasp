library(ingaasp2rcpp)
context("Reverse calculation: PL, strain -> x, y")

# Function under test:
#   modPQ_XY_PLStrain(PL, strain) -> matrix with columns X, Y, one row per input
#   PL in nm, strain in absolute units (+tensile, -compressive).
#   Row is NA, NA when no composition with x,y in 0..1 has this PL and strain.
#
# How it is verified, independently of the bisection used to implement it:
#   1. known materials     - binaries and lattice matched InGaAs
#   2. forward model       - x,y -> PL,strain -> x,y over the whole composition square
#   3. brute force oracle  - scan of each constant strain line says whether a
#                            solution must exist, over the whole PL, strain range
#   4. first version       - agrees with modPQ_XY_EgStrain inside the square
#   5. paper data          - digitized Fig. 1(a) and 1(b) from Minch et al.

comp_tol <- 1e-5     # molar fraction, bisection stops at 1e-6 in x
PL_tol <- 0.05       # nm
strain_tol <- 1e-6   # absolute units

eg2pl <- function(Eg) Eg2PL_f1(1) / Eg  # Eg2PL_f1 takes a single value

forward <- function(x, y) {
  list(PL = eg2pl(modPQ_Eg_XY(x, y)), strain = modPQ_eps_xy_f1(x, y))
}

# 1. Known materials ----------------------------------------------------------

test_that("InP substrate gives x=0, y=0", {
  PL_InP <- Eg2PL_f1(modPQ_Eg_XY(0, 0))
  expect_equal(PL_InP, 918.4, tolerance = 1e-3)
  expect_equal(unname(modPQ_XY_PLStrain(PL_InP, 0)[1, ]), c(0, 0),
               tolerance = comp_tol)
})

test_that("lattice matched InGaAs is about In0.53Ga0.47As", {
  x <- PQ_X_YStrain(1, 0)
  r <- modPQ_XY_PLStrain(Eg2PL_f1(modPQ_Eg_XY(x, 1)), 0)
  expect_equal(unname(r[1, ]), c(x, 1), tolerance = comp_tol)
  expect_equal(unname(r[1, "X"]), 0.47, tolerance = 0.01)
})

test_that("all four binaries in the corners are found", {
  corners <- expand.grid(x = c(0, 1), y = c(0, 1))
  f <- forward(corners$x, corners$y)
  r <- modPQ_XY_PLStrain(f$PL, f$strain)
  expect_equal(unname(r[, "X"]), corners$x, tolerance = comp_tol)
  expect_equal(unname(r[, "Y"]), corners$y, tolerance = comp_tol)
})

# 2. Forward model, whole composition square ----------------------------------

test_that("x,y round trip over the whole composition square", {
  g <- expand.grid(x = seq(0, 1, 0.02), y = seq(0, 1, 0.02))
  f <- forward(g$x, g$y)
  r <- modPQ_XY_PLStrain(f$PL, f$strain)

  expect_equal(sum(is.na(r)), 0)
  expect_lt(max(abs(r[, "X"] - g$x)), comp_tol)
  expect_lt(max(abs(r[, "Y"] - g$y)), comp_tol)

  back <- forward(r[, "X"], r[, "Y"])
  expect_lt(max(abs(back$PL - f$PL)), PL_tol)
  expect_lt(max(abs(back$strain - f$strain)), strain_tol)
})

test_that("edges of the square, ternaries and InAsP/GaInP included", {
  s <- seq(0, 1, 0.01)
  g <- rbind(data.frame(x = 0, y = s), data.frame(x = 1, y = s),
             data.frame(x = s, y = 0), data.frame(x = s, y = 1))
  f <- forward(g$x, g$y)
  r <- modPQ_XY_PLStrain(f$PL, f$strain)
  expect_equal(sum(is.na(r)), 0)
  expect_lt(max(abs(r[, "X"] - g$x)), comp_tol)
  expect_lt(max(abs(r[, "Y"] - g$y)), comp_tol)
})

test_that("random compositions off the regular grid round trip", {
  set.seed(1)
  x <- runif(2000)
  y <- runif(2000)
  f <- forward(x, y)
  r <- modPQ_XY_PLStrain(f$PL, f$strain)
  expect_equal(sum(is.na(r)), 0)
  expect_lt(max(abs(r[, "X"] - x)), comp_tol)
  expect_lt(max(abs(r[, "Y"] - y)), comp_tol)
})

# 3. Brute force oracle, whole PL, strain range -------------------------------

test_that("solved or rejected agrees with a scan over the whole PL, strain range", {
  # Model reaches PL 716..3052 nm and strain -3.13%..+7.67%, sweep past both ends
  cases <- expand.grid(PL = seq(650, 3200, 10), strain = seq(-0.035, 0.08, 0.0025))
  r <- modPQ_XY_PLStrain(cases$PL, cases$strain)
  scan_x <- seq(0, 1, 0.0005)
  margin <- 2e-3  # eV, the scan cannot decide closer than this to the limit

  for (s in unique(cases$strain)) {
    y <- mapply(PQ_Y_XStrain, scan_x, s)
    keep <- y >= 0 & y <= 1
    this <- which(cases$strain == s)

    if (!any(keep)) {
      expect_true(all(is.na(r[this, ])), info = paste("strain", s))
      next
    }
    Eg <- modPQ_Eg_XY(scan_x[keep], y[keep])
    target <- modPQ_PL2Eg(cases$PL[this])
    # Eg is continuous along the line, so anything between its limits has a
    # solution, whatever the shape of Eg
    reachable <- target > min(Eg) + margin & target < max(Eg) - margin
    outside <- target < min(Eg) - margin | target > max(Eg) + margin

    info <- paste("strain", s, "PL", cases$PL[this])
    expect_true(all(!is.na(r[this[reachable], "X"])), info = info[1])
    expect_true(all(is.na(r[this[outside], "X"])), info = info[1])
  }

  solved <- which(!is.na(r[, "X"]))
  expect_gt(length(solved), 1500)
  expect_true(all(r[solved, ] >= 0 & r[solved, ] <= 1))
  back <- forward(r[solved, "X"], r[solved, "Y"])
  expect_lt(max(abs(back$PL - cases$PL[solved])), PL_tol)
  expect_lt(max(abs(back$strain - cases$strain[solved])), strain_tol)
})

test_that("solver result with y outside 0..1 is rejected", {
  # modPQ_XY_EgStrain(0.5, 0) returns y=1.79 without any error
  expect_true(all(is.na(modPQ_XY_PLStrain(Eg2PL_f1(0.5), 0))))
})

test_that("PL or strain beyond the material is rejected, not an error", {
  expect_true(all(is.na(modPQ_XY_PLStrain(600, 0))))     # wider gap than the model
  expect_true(all(is.na(modPQ_XY_PLStrain(1300, 0.1))))  # more tensile than GaP
  expect_true(all(is.na(modPQ_XY_PLStrain(1300, -0.05)))) # more compressive than InAs
})

# 4. First version functions --------------------------------------------------

test_that("agrees with modPQ_XY_EgStrain inside the square", {
  g <- expand.grid(x = seq(0.05, 0.95, 0.05), y = seq(0.05, 0.95, 0.05))
  f <- forward(g$x, g$y)
  old <- modPQ_XY_EgStrain(modPQ_PL2Eg(f$PL), f$strain)
  new <- modPQ_XY_PLStrain(f$PL, f$strain)
  expect_equal(unname(new), unname(old), tolerance = comp_tol)
})

# 5. Paper data, digitized so tolerances are much wider -----------------------

test_that("reverse results follow digitized constant Eg curves of Fig. 1(a)", {
  curves <- list(list(Eg = 1.3, y = fig1a$Eg01, strain = seq(0, 0.05, 0.005)),
                 list(Eg = 1.2, y = fig1a$Eg02, strain = seq(0, 0.04, 0.005)),
                 list(Eg = 1.0, y = fig1a$Eg4, strain = seq(-0.01, 0.03, 0.005)))
  for (cv in curves) {
    r <- modPQ_XY_PLStrain(Eg2PL_f1(cv$Eg), cv$strain)
    expect_equal(sum(is.na(r)), 0, info = paste("Eg", cv$Eg))
    paper <- approx(fig1a$x, cv$y, xout = r[, "X"])$y
    expect_lt(max(abs(r[, "Y"] - paper), na.rm = TRUE), 0.02)
  }
})

test_that("reverse results follow digitized 0 strain line of Fig. 1(a)", {
  r <- modPQ_XY_PLStrain(eg2pl(seq(0.75, 1.3, 0.05)), 0)
  ok <- !is.na(fig1a$Str0) & fig1a$Str0 > 0
  paper <- approx(fig1a$x[ok], fig1a$Str0[ok], xout = r[, "X"])$y
  expect_lt(max(abs(r[, "Y"] - paper), na.rm = TRUE), 0.02)
})

test_that("Fig. 1(b) points map back to the composition of their curve", {
  # fig1b$x is strain, the other columns are Eg of one composition family
  series <- list(list(v = fig1b$y09, col = "Y", want = 0.9),
                 list(v = fig1b$y07, col = "Y", want = 0.7),
                 list(v = fig1b$x01, col = "X", want = 0.1))
  for (sr in series) {
    ok <- !is.na(sr$v)
    r <- modPQ_XY_PLStrain(eg2pl(sr$v[ok]), fig1b$x[ok])
    expect_gt(mean(!is.na(r[, "X"])), 0.9)
    expect_lt(median(abs(r[, sr$col] - sr$want), na.rm = TRUE), 0.02)
  }
})

# Interface -------------------------------------------------------------------

test_that("returns one row per input, named X and Y", {
  r <- modPQ_XY_PLStrain(c(1300, 1500, 600), 0)
  expect_equal(dim(r), c(3L, 2L))
  expect_equal(colnames(r), c("X", "Y"))
  expect_true(all(is.na(r[3, ])))
  expect_false(any(is.na(r[1:2, ])))
})

test_that("strain is recycled over PL like modPQ_XY_EgStrain", {
  expect_equal(modPQ_XY_PLStrain(1300, c(0, 0.005))[2, ],
               modPQ_XY_PLStrain(1300, 0.005)[1, ])
})

test_that("missing or non-positive input gives NA, not an error", {
  expect_true(all(is.na(modPQ_XY_PLStrain(NA, 0))))
  expect_true(all(is.na(modPQ_XY_PLStrain(1300, NA))))
  expect_true(all(is.na(modPQ_XY_PLStrain(0, 0))))
  expect_true(all(is.na(modPQ_XY_PLStrain(-1300, 0))))
})
