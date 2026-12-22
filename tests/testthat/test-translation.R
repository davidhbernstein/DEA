# C9: affine displacement (Ali and Seiford 1990). Under vrs the radial score
# is unchanged by shifting the variables it does not scale, and the additive
# model by shifting any variable, so negative values there are accepted.

# Five DMUs, one input, one output with negative values, vrs, input
# orientation. Adding 3 to y gives (1,1) (2,3) (4,4) (3,3) (2,2): the frontier
# runs (1,1) - (2,3) - (4,4); DMU 4 needs only DMU 2's input, 2 of 3; DMU 5's
# output 2 is reached halfway between (1,1) and (2,3), at input 1.5 of 2.
test_that(paste0(
  "the five-DMU example with negative outputs matches the hand-worked ",
  "scores"
), {
  x <- c(1, 2, 4, 3, 2)
  y <- c(-2, 0, 1, 0, -1)
  f <- suppressWarnings(dea(x, y, rts = "vrs"))
  expect_equal(unname(f$eff), c(1, 1, 1, 2 / 3, 0.75), tolerance = 1e-10)
  expect_true(f$translated)
  expect_identical(unname(f$y[, 1]), y)
  # fitted() is in the caller's units: DMU 5 projects to (1.5, -1).
  expect_equal(unname(fitted(f)[5, ]), c(1.5, -1), tolerance = 1e-10)
})

# Values from Benchmarking 0.33, dea(..., RTS = "vrs"), which accepts negative
# values on the side its radial score does not scale; typed in because
# Benchmarking is not a dependency.
test_that("radial scores on negative data agree with Benchmarking::dea", {
  d <- dea_sim(12, 2, 2, seed = 5)
  yn <- d$y
  yn[, 2] <- yn[, 2] - 3
  xn <- d$x
  xn[, 1] <- xn[, 1] - 2
  expect_equal(unname(dea(d$x, yn, rts = "vrs")$eff),
    c(
      0.988057066223, 1, 1, 1, 1, 0.693471410205, 0.810828792547,
      1, 1, 1, 1, 0.983787019806
    ),
    tolerance = 1e-9
  )
  expect_equal(unname(dea(xn, d$y, rts = "vrs", orientation = "out")$eff),
    c(
      1.23243642543, 1, 1, 1, 1, 1.88891449781, 1.25290328873, 1,
      1, 1, 1, 1.59361050686
    ),
    tolerance = 1e-9
  )
})

test_that("shifting a translation-invariant variable moves no score or slack", {
  for (s in 1:3) {
    d <- dea_sim(60, 2, 2, seed = s)
    yn <- d$y
    yn[, 1] <- yn[, 1] - 2 * max(d$y[, 1])
    xn <- d$x
    xn[, 2] <- xn[, 2] - 10
    for (rts in c("vrs", "fdh")) {
      a <- dea(d$x, d$y, rts = rts)
      b <- dea(d$x, yn, rts = rts)
      expect_equal(b$eff, a$eff, tolerance = 1e-9)
      expect_identical(b$efficient, a$efficient)
      a <- dea(d$x, d$y, rts = rts, orientation = "out")
      b <- dea(xn, d$y, rts = rts, orientation = "out")
      expect_equal(b$eff, a$eff, tolerance = 1e-9)
    }
    a <- dea(d$x, d$y, rts = "vrs", super = TRUE)
    b <- dea(d$x, yn, rts = "vrs", super = TRUE)
    expect_equal(b$eff, a$eff, tolerance = 1e-9)
    for (m in c("ram", "unweighted")) {
      a <- dea_add(d$x, d$y, measure = m)
      b <- dea_add(xn, yn, measure = m)
      expect_equal(b$eff, a$eff, tolerance = 1e-9)
      expect_equal(b$slack_x, a$slack_x, tolerance = 1e-8)
      expect_equal(b$slack_y, a$slack_y, tolerance = 1e-8)
      expect_identical(b$efficient, a$efficient)
    }
  }
})

test_that("an external reference set is shifted with the evaluated DMUs", {
  d <- dea_sim(40, 2, 1, seed = 8)
  r <- dea_sim(25, 2, 1, seed = 9)
  # One evaluated DMU produces more than any reference DMU and is infeasible
  # either way; the NA is in the same place.
  a <- suppressWarnings(dea(d$x, d$y, rts = "vrs", xref = r$x, yref = r$y))
  b <- suppressWarnings(dea(d$x, d$y - 1,
    rts = "vrs", xref = r$x,
    yref = r$y - 1
  ))
  expect_equal(b$eff, a$eff, tolerance = 1e-9)
  expect_identical(b$nref, 25L)
})

test_that(paste0(
  "negative data are refused where the score is not translation ",
  "invariant"
), {
  d <- dea_sim(30, 2, 2, seed = 2)
  yn <- d$y
  yn[1, 1] <- -1
  xn <- d$x
  xn[1, 1] <- -1
  expect_error(dea(d$x, yn, rts = "crs"),
    "Under rts = \"vrs\", dea() also accepts",
    fixed = TRUE
  )
  expect_error(dea(xn, d$y, rts = "vrs"), "Negative values", fixed = TRUE)
  expect_error(dea(d$x, yn, rts = "vrs", orientation = "out"),
    "Negative values",
    fixed = TRUE
  )
  expect_error(dea_add(xn, yn, measure = "mip"), "Negative values")
  expect_error(dea_add(xn, yn, rts = "crs"), "Negative values")
  expect_error(
    dea(d$x, yn, rts = "vrs", multipliers = TRUE),
    "multipliers = TRUE is not available when `y` has negative values"
  )
  f <- dea(d$x, yn, rts = "vrs")
  expect_error(dea_boot(f, B = 5), "does not yet support a fit whose outputs")
  expect_false(dea(d$x, d$y)$translated)
})
