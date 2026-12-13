## Regression tests for the bugs fixed before 1.1.0 went to CRAN. Each block
## reproduces a case that gave a wrong answer, or a misleading one, before the
## fix. See NEWS.md, "Reliability".

test_that("`efficient` does not depend on the units of the data", {
  s <- dea_sim(50, p = 2, q = 2, returns = 0.8, seed = 1)
  for (o in c("in", "out")) for (r in c("crs", "vrs")) {
    a <- dea(s$x, s$y, rts = r, orientation = o)
    b <- dea(s$x * 1000, s$y * 1000, rts = r, orientation = o)
    expect_identical(unname(a$efficient), unname(b$efficient))
  }
})

test_that("super-efficiency marks the efficient DMUs", {
  s <- dea_sim(30, p = 1, q = 1, returns = 0.8, seed = 3)
  for (r in c("crs", "vrs")) {
    plain <- dea(s$x, s$y, rts = r, slack = FALSE)
    sup <- suppressWarnings(dea(s$x, s$y, rts = r, super = TRUE))
    expect_true(any(sup$efficient))
    expect_identical(unname(sup$efficient), unname(plain$efficient))
  }
})

test_that("super-efficiency multipliers stay bounded", {
  s <- dea_sim(40, p = 2, q = 2, returns = 0.8, seed = 11)
  a <- suppressWarnings(dea(s$x, s$y, rts = "vrs", super = TRUE,
                            multipliers = TRUE))
  expect_lt(max(abs(c(a$u, a$v, a$u0)), na.rm = TRUE), 1e6)
  ## And the weights still reproduce the score at the evaluated DMU.
  ok <- is.finite(a$eff)
  dual <- rowSums(a$u * s$y) - a$u0
  expect_equal(unname(dual[ok]), unname(a$eff[ok]), tolerance = 1e-6)
})

test_that("FDH ties do not hide a dominating peer", {
  f <- suppressWarnings(dea(c(1, 1, 2, 3), c(1, 2, 1, 3), rts = "fdh"))
  ## DMU 1 uses the same input as DMU 2 and produces less.
  expect_false(f$efficient[[1]])
  expect_equal(f$slack_y[1, 1], 1)
  expect_equal(unname(f$eff[1]), 1)
})

test_that("FDH reads a zero input as out of reach, not as 1e-12", {
  xr <- cbind(c(1, 2, 3), c(1, 1, 2)); yr <- c(1, 2, 3)
  f <- suppressWarnings(dea(cbind(2, 0), 1, rts = "fdh", xref = xr, yref = yr))
  expect_true(is.na(f$eff))
  expect_identical(f$status[[1]], 2L)
  ## A peer that uses none of that input is still reachable.
  xr2 <- cbind(c(1, 2, 3), c(0, 1, 2))
  g <- suppressWarnings(dea(cbind(2, 0), 1, rts = "fdh", xref = xr2, yref = yr))
  expect_equal(unname(g$eff), 0.5)
})

test_that("the frontier plot is drawn from the reference technology", {
  pf <- tempfile(fileext = ".pdf"); grDevices::pdf(pf)
  on.exit({ grDevices::dev.off(); unlink(pf) }, add = TRUE)
  ## Self-referenced: the line passes through the efficient DMUs.
  for (r in c("crs", "vrs", "fdh")) {
    f <- suppressWarnings(dea(c(1, 2, 4), c(2, 4, 5), rts = r,
                              orientation = "out"))
    fr <- plot(f, ngrid = 7)
    expect_equal(fr$y[fr$x == 1], 2)
    expect_equal(fr$y[fr$x == 4], if (r == "crs") 8 else 5)
  }
  ## External reference set: the reference DMUs' frontier, not the evaluated.
  f <- suppressWarnings(dea(c(1.5, 3), c(1, 1), rts = "vrs",
                            orientation = "out", xref = c(1, 2, 4),
                            yref = c(2, 4, 5)))
  fr <- plot(f, ngrid = 5)
  expect_equal(fr$y, c(2, 3.5, 4.25, 4.625, 5))
})

test_that("a string in the `data` position is an error everywhere", {
  d <- toy(n = 20, p = 1, q = 1)
  expect_error(dea_rts(d$x, d$y, "out"), "not the string \"out\"")
})

test_that("unbounded programs are not reported as numerical failures", {
  msgs <- character()
  f <- withCallingHandlers(
    dea(cbind(2), cbind(0), orientation = "out",
        xref = cbind(c(1, 2, 3)), yref = cbind(c(1, 2, 3))),
    warning = function(w) {
      msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning")
    })
  expect_true(any(grepl("UNBOUNDED", msgs)))
  expect_false(any(grepl("FAILED NUMERICALLY", msgs)))
  expect_true(is.na(f$eff))
})

test_that("dea_subsample() on an FDH fit subsamples FDH", {
  s <- dea_sim(60, p = 2, q = 1, returns = 0.9, seed = 11)
  ff <- dea(s$x, s$y, rts = "fdh", orientation = "out", slack = FALSE)
  r <- suppressWarnings(dea_subsample(ff, m = 30, B = 2, seed = 5,
                                      progress = FALSE))
  set.seed(5); idx <- sample.int(60, 30)
  fd <- suppressWarnings(dea(s$x, s$y, rts = "fdh", orientation = "out",
                             slack = FALSE, xref = s$x[idx, ],
                             yref = s$y[idx, ]))
  expect_equal(unname(r$boot[, 1]), unname(fd$eff), tolerance = 1e-8)
})

test_that("`seed` reproduces a parallel bootstrap", {
  skip_on_os("windows")
  skip_if_not_installed("parallel")
  d <- toy(n = 30, p = 1, q = 1, seed = 3)
  f <- dea(d$x, d$y, slack = FALSE)
  a <- dea_boot(f, B = 6, seed = 1, ncores = 2, progress = FALSE)
  b <- dea_boot(f, B = 6, seed = 1, ncores = 2, progress = FALSE)
  expect_equal(a$boot, b$boot)
})

test_that("dea_reg(seed =) leaves the caller's random stream alone", {
  s <- dea_sim(60, p = 2, q = 1, seed = 4)
  f <- dea(s$x, s$y, orientation = "out", slack = FALSE)
  set.seed(7); z <- rnorm(60)
  set.seed(99); expected <- runif(1)
  set.seed(99)
  try(suppressWarnings(dea_reg(f, z = z, L1 = 20, L2 = 20, seed = 1,
                               progress = FALSE)), silent = TRUE)
  expect_identical(runif(1), expected)
})

test_that("dea_ddf() checks that x and y have the same rows", {
  set.seed(1)
  x <- matrix(runif(20, 1, 5), 10); y <- matrix(runif(10, 1, 5), 10)
  expect_error(dea_ddf(x[1:9, ], y, direction = "in"), "different numbers")
})

test_that("dea_cone() transforms an external reference set too", {
  set.seed(5)
  x <- matrix(runif(40, 1, 5), 20); y <- matrix(runif(40, 1, 5), 20)
  A <- matrix(c(1, 0.5, 0.5, 1), 2)
  got <- suppressWarnings(dea_cone(x[1:5, ], y[1:5, ], A = A,
                                   xref = x[6:20, ], yref = y[6:20, ]))
  want <- suppressWarnings(dea(x[1:5, ] %*% t(A), y[1:5, ], rts = "crs",
                               xref = x[6:20, ] %*% t(A), yref = y[6:20, ]))
  expect_equal(unname(got$eff), unname(want$eff))
})

test_that("RAM warns when a non-vrs score falls below 0", {
  x <- cbind(c(1, 10, 10)); y <- cbind(c(1, 1.5, 1.2))
  msgs <- character()
  withCallingHandlers(dea_add(x, y, measure = "ram", rts = "crs"),
    warning = function(w) {
      msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning")
    })
  expect_true(any(grepl("below 0", msgs)))
  expect_no_warning(a <- suppressWarnings(
    dea_add(toy()$x, toy()$y, measure = "ram", rts = "vrs")))
  expect_true(all(a$eff >= 0 & a$eff <= 1))
})

test_that("an oriented SBM does not mark a dominated DMU efficient", {
  b <- suppressWarnings(dea_sbm(cbind(c(2, 2, 4)), cbind(c(1, 2, 1)),
                                rts = "vrs", orientation = "in"))
  expect_false(b$efficient[[1]])
  expect_true(b$efficient[[2]])
  n <- suppressWarnings(dea_sbm(toy()$x, toy()$y, rts = "vrs"))
  expect_identical(unname(n$efficient), unname(n$eff == 1))
})
