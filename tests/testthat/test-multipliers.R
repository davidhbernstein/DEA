## The multiplier form. Two families of check: strong duality (the two programs
## must attain the same value) and the sign table on u0, which is the only part
## a reader cannot verify by inspection and the only part that fails silently.

test_that("the multiplier program attains the envelopment value", {
  d <- toy(30, p = 2, q = 2, returns = 0.9)
  for (rts in c("crs", "vrs", "nirs", "ndrs")) {
    for (ori in c("in", "out")) {
      env <- suppressWarnings(dea(d$x, d$y, rts = rts, orientation = ori,
                                  slack = FALSE))
      mul <- suppressWarnings(dea(d$x, d$y, rts = rts, orientation = ori,
                                  slack = FALSE, multipliers = TRUE))
      u0 <- if (is.null(mul$u0)) 0 else mul$u0
      obj <- if (ori == "in") rowSums(mul$u * d$y) - u0
             else             rowSums(mul$v * d$x) - u0
      expect_equal(unname(obj), unname(env$eff), tolerance = 1e-8,
                   info = paste(rts, ori))
      ## The score itself must not move: multipliers = TRUE adds a program, it
      ## does not change the one that was already there.
      expect_equal(mul$eff, env$eff, tolerance = 1e-12)
    }
  }
})

test_that("the normalization holds in the CALLER's units, not the solver's", {
  ## Scaling divides each column by its mean before solving, so a weight that
  ## satisfies v'x = 1 inside the LP satisfies it outside only after being
  ## divided by the same factor. Getting that wrong is invisible in the score.
  d <- toy(30, p = 2, q = 2, returns = 0.9)
  for (sc in c(TRUE, FALSE)) {
    fin <- suppressWarnings(dea(d$x, d$y, rts = "vrs", orientation = "in",
                                slack = FALSE, scaling = sc, multipliers = TRUE))
    expect_equal(unname(rowSums(fin$v * d$x)), rep(1, nrow(d$x)),
                 tolerance = 1e-8, info = paste("scaling", sc))
    fout <- suppressWarnings(dea(d$x, d$y, rts = "vrs", orientation = "out",
                                 slack = FALSE, scaling = sc, multipliers = TRUE))
    expect_equal(unname(rowSums(fout$u * d$y)), rep(1, nrow(d$y)),
                 tolerance = 1e-8, info = paste("scaling", sc))
  }
})

test_that("scaling leaves the multipliers themselves unchanged", {
  d <- toy(30, p = 2, q = 2, returns = 0.9)
  a <- suppressWarnings(dea(d$x, d$y, rts = "vrs", slack = FALSE,
                            scaling = TRUE,  multipliers = TRUE))
  b <- suppressWarnings(dea(d$x, d$y, rts = "vrs", slack = FALSE,
                            scaling = FALSE, multipliers = TRUE))
  ## Only where the optimum is unique -- an efficient DMU has a whole face of
  ## optimal weights and the two runs may stop at different vertices.
  ineff <- a$eff < 1 - 1e-6
  expect_equal(a$v[ineff, ], b$v[ineff, ], tolerance = 1e-6)
  expect_equal(a$u[ineff, ], b$u[ineff, ], tolerance = 1e-6)
})

## The residual of the technology constraint at DMU o against reference DMU j.
## Input orientation:   u'Y_j - v'X_j - u0 <= 0
## Output orientation:  v'X_j - u'Y_j - u0 >= 0
## Written once because the two tests below both need it, and because getting
## the orientation's sign wrong here would make both of them vacuous.
mult_residual <- function(f, x, y) {
  u0 <- if (is.null(f$u0)) rep(0, nrow(x)) else f$u0
  if (f$orientation == "in") f$u %*% t(y) - f$v %*% t(x) - u0
  else                       f$v %*% t(x) - f$u %*% t(y) - u0
}

test_that("the weights are FEASIBLE in the multiplier program, both orientations", {
  ## This is what makes the weights a supporting price vector rather than an
  ## arbitrary positive one. Note what it does NOT catch: with the u0 sign
  ## table inverted the weights stay feasible to 1e-12, because they are then
  ## a valid price vector for a DIFFERENT technology. The complementary
  ## slackness test below is what has teeth against that.
  d <- toy(30, p = 2, q = 2, returns = 0.9)
  for (rts in c("crs", "vrs", "nirs", "ndrs")) {
    for (ori in c("in", "out")) {
      f <- suppressWarnings(dea(d$x, d$y, rts = rts, orientation = ori,
                                slack = FALSE, multipliers = TRUE))
      R <- mult_residual(f, d$x, d$y)
      if (ori == "in") expect_true(all(R <=  1e-7), info = paste(rts, ori))
      else             expect_true(all(R >= -1e-7), info = paste(rts, ori))
      expect_true(all(f$v >= -1e-9) && all(f$u >= -1e-9), info = paste(rts, ori))
    }
  }
})

test_that("complementary slackness ties the peers to the weights", {
  ## For a linear program, complementary slackness holds between ANY optimal
  ## primal solution and ANY optimal dual solution -- not merely between a
  ## corresponding pair. So although the envelopment and multiplier programs
  ## are solved independently here, a reference DMU carrying positive lambda
  ## MUST have its multiplier constraint exactly tight. Non-uniqueness of the
  ## weights does not weaken this; it is a theorem about the optimal faces.
  ##
  ## WHY IT EARNS ITS PLACE. It is the only check here that catches an
  ## inverted u0 sign table in every case. Feasibility does not catch it at
  ## all, and the value-agreement test above catches it only where the
  ## restriction binds -- which is why that one carries a skip_if. Measured
  ## against a deliberately inverted table, the residual at a positive lambda
  ## goes from 1e-12 to between 0.4 and 1.6 for all four of nirs/ndrs by
  ## in/out.
  d <- dea_sim(40, p = 2, q = 2, returns = 0.9, seed = 5)
  for (rts in c("crs", "vrs", "nirs", "ndrs")) {
    for (ori in c("in", "out")) {
      f <- suppressWarnings(dea(d$x, d$y, rts = rts, orientation = ori,
                                slack = FALSE, multipliers = TRUE))
      R <- mult_residual(f, d$x, d$y)
      pos <- f$lambda > 1e-7
      ## A degenerate sample with no positive lambda anywhere would make this
      ## vacuous; assert there is something to check before checking it.
      expect_true(sum(pos) > 0, info = paste(rts, ori))
      expect_lt(max(abs(R[pos])), 1e-6)
    }
  }
})

test_that("u0 obeys the sign table for nirs and ndrs, in both orientations", {
  ## Checked on data where the restriction BINDS -- nirs/ndrs scores that
  ## differ from the vrs ones. On data where it does not bind, every sign
  ## convention agrees and the test proves nothing. This is how the table in
  ## R/lp.R was fixed in the first place.
  d <- dea_sim(40, p = 2, q = 1, returns = 0.6, ineff = "hnorm",
               mean_ineff = 0.3, x_range = c(1, 12), seed = 103)
  want <- list(nirs = c(`in` = 1, out = -1), ndrs = c(`in` = -1, out = 1))
  for (rts in c("nirs", "ndrs")) {
    for (ori in c("in", "out")) {
      vrs <- suppressWarnings(dea(d$x, d$y, rts = "vrs", orientation = ori,
                                  slack = FALSE))$eff
      f <- suppressWarnings(dea(d$x, d$y, rts = rts, orientation = ori,
                                slack = FALSE, multipliers = TRUE))
      skip_if(sum(abs(f$eff - vrs) > 1e-6) == 0,
              paste(rts, ori, "does not bind on this sample"))
      s <- want[[rts]][[ori]]
      expect_true(all(s * f$u0 >= -1e-7), info = paste(rts, ori))
    }
  }
})

test_that("multipliers agree with Benchmarking wherever the optimum is unique", {
  ## The reference file already carries Benchmarking's weights under THIS
  ## package's names. Theirs are transposed relative to ours: dea(DUAL = TRUE)
  ## returns `ux` for the INPUT weights and `vy` for the OUTPUT weights, the
  ## reverse of the CCR notation. The swap is undone once, in
  ## tools/make_reference_values.R, so it does not have to be re-derived here.
  d <- toy(25, p = 2, q = 2, returns = 0.9, seed = 12)
  m <- suppressWarnings(dea(d$x, d$y, rts = "crs", orientation = "in",
                            slack = FALSE, multipliers = TRUE))
  ref <- ref_values("multipliers_Benchmarking.csv")
  wide <- function(w, k) {
    r <- ref[ref$which == w, ]
    matrix(r$value[order(r$j, r$dmu)], nrow(d$x), k)
  }
  bv <- wide("v", ncol(d$x)); bu <- wide("u", ncol(d$y))

  ineff <- m$eff < 1 - 1e-6
  expect_true(any(ineff))
  expect_equal(unname(m$v[ineff, ]), bv[ineff, ], tolerance = 1e-6)
  expect_equal(unname(m$u[ineff, ]), bu[ineff, ], tolerance = 1e-6)
  ## And where they disagree, the DMU is efficient -- alternate optima, not a
  ## discrepancy. Both vectors give the same score; only the vertex differs.
  differs <- rowSums(abs(unname(m$v) - bv)) > 1e-6
  expect_true(all(m$eff[differs] > 1 - 1e-6))
})

test_that("multipliers are refused for fdh, and explained", {
  d <- toy(20)
  expect_error(dea(d$x, d$y, rts = "fdh", multipliers = TRUE), "not convex")
})

test_that("multipliers() needs a fit that has them", {
  d <- toy(20)
  f <- suppressWarnings(dea(d$x, d$y))
  expect_error(multipliers(f), "multipliers = TRUE")
  g <- suppressWarnings(dea(d$x, d$y, multipliers = TRUE))
  m <- multipliers(g)
  expect_true(is.matrix(m))
  expect_identical(nrow(m), nrow(d$x))
  expect_true("u0" %in% colnames(m))          ## vrs by default
  expect_identical(rownames(m), g$dmu)
})

test_that("super-efficiency has a multiplier form too", {
  d <- toy(30, p = 2, q = 1)
  env <- suppressWarnings(dea(d$x, d$y, rts = "crs", slack = FALSE,
                              super = TRUE))
  mul <- suppressWarnings(dea(d$x, d$y, rts = "crs", slack = FALSE,
                              super = TRUE, multipliers = TRUE))
  ok <- is.finite(env$eff)
  expect_equal(unname(rowSums(mul$u * d$y)[ok]), unname(env$eff[ok]),
               tolerance = 1e-7)
})

test_that("multipliers work against an external reference set", {
  d <- toy(50, p = 2, q = 2, returns = 0.9, seed = 5)
  e <- toy(12, p = 2, q = 2, returns = 0.9, seed = 6)
  env <- suppressWarnings(dea(e$x, e$y, rts = "vrs", slack = FALSE,
                              xref = d$x, yref = d$y))
  mul <- suppressWarnings(dea(e$x, e$y, rts = "vrs", slack = FALSE,
                              xref = d$x, yref = d$y, multipliers = TRUE))
  expect_identical(dim(mul$v), c(12L, 2L))
  expect_equal(unname(rowSums(mul$u * e$y) - mul$u0), unname(env$eff),
               tolerance = 1e-7)
})

test_that("complementary slackness holds against a DIFFERENT-SIZED reference set", {
  ## 12 evaluated against 50 reference. The point is the size difference: with
  ## n == nref every place that indexes a reference column by `n` still works,
  ## which is how one such bug survived every self-referenced test in
  ## .sbm_oriented(). Here the residual matrix is 12 x 50 and `lambda` is
  ## 12 x 50, and both must be indexed by the REFERENCE set -- an evaluated-set
  ## index would not even conform.
  d <- toy(50, p = 2, q = 2, returns = 0.9, seed = 5)
  e <- toy(12, p = 2, q = 2, returns = 0.9, seed = 6)
  for (rts in c("crs", "vrs", "nirs", "ndrs")) {
    for (ori in c("in", "out")) {
      f <- suppressWarnings(dea(e$x, e$y, rts = rts, orientation = ori,
                                slack = FALSE, multipliers = TRUE,
                                xref = d$x, yref = d$y))
      u0 <- if (is.null(f$u0)) rep(0, nrow(e$x)) else f$u0
      R <- if (ori == "in") f$u %*% t(d$y) - f$v %*% t(d$x) - u0
           else             f$v %*% t(d$x) - f$u %*% t(d$y) - u0
      expect_identical(dim(R), dim(f$lambda))
      expect_identical(ncol(R), nrow(d$x))

      ## An out-of-sample DMU can be genuinely INFEASIBLE under vrs/nirs: its
      ## output may exceed anything the reference set can produce, and then no
      ## convex combination dominates it. That is reported as status 2 with an
      ## NA score, and those rows have no optimal pair to check.
      ok <- f$status == 0L & is.finite(f$eff)
      expect_true(any(ok), info = paste(rts, ori))
      pos <- f$lambda[ok, , drop = FALSE] > 1e-7
      expect_true(sum(pos) > 0, info = paste(rts, ori))
      expect_lt(max(abs(R[ok, , drop = FALSE][pos])), 1e-6)
    }
  }
})

test_that("the dual-only path agrees with the envelopment program", {
  ## With slack = FALSE and peers = FALSE, dea(multipliers = TRUE) takes the
  ## score from the multiplier program alone and sum_lambda from its dual
  ## prices, instead of solving both programs. The two optima agree to solver
  ## tolerance, not exactly, so that agreement is pinned here rather than
  ## assumed -- over every technology and both orientations.
  d <- toy(60, p = 3, q = 2, seed = 13)
  for (rts in c("crs", "vrs", "nirs", "ndrs")) for (o in c("in", "out")) {
    both <- dea(d$x, d$y, rts = rts, orientation = o, slack = FALSE,
                peers = TRUE, multipliers = TRUE)
    dual <- dea(d$x, d$y, rts = rts, orientation = o, slack = FALSE,
                peers = FALSE, multipliers = TRUE)
    expect_equal(dual$eff, both$eff, tolerance = 1e-9)
    expect_equal(dual$sum_lambda, both$sum_lambda, tolerance = 1e-8)
    expect_equal(dual$v, both$v, tolerance = 1e-8)
    expect_identical(dual$status, both$status)
    expect_null(dual$lambda)
  }
  ## An external reference set: an infeasible envelopment program is an
  ## unbounded dual, and `status` still reports the envelopment code, 2.
  xr <- d$x[1:20, ] * 1.1; yr <- d$y[1:20, ]
  env <- suppressWarnings(dea(d$x, d$y, rts = "vrs", orientation = "out",
                              slack = FALSE, xref = xr, yref = yr))
  dual <- suppressWarnings(dea(d$x, d$y, rts = "vrs", orientation = "out",
                               slack = FALSE, peers = FALSE, multipliers = TRUE,
                               xref = xr, yref = yr))
  expect_true(any(env$status == 2L))
  expect_identical(dual$status, env$status)
  expect_equal(dual$eff, env$eff, tolerance = 1e-9)
})

test_that("multipliers() is one matrix with the documented column names", {
  ## The help page, README and NEWS say: one matrix, a row per DMU, columns
  ## v_<input>, u_<output>, and u0 where the technology has one. The AI
  ## evaluation found assistants reading "returns v, u and u0" as a list and
  ## writing multipliers(fit)$v, so the documented layout is pinned here.
  set.seed(1)
  d <- data.frame(staff = runif(12, 1, 5), beds = runif(12, 1, 5),
                  days = runif(12, 1, 5))
  w <- multipliers(dea(~ staff + beds, ~ days, data = d, rts = "crs",
                       multipliers = TRUE))
  expect_true(is.matrix(w))
  expect_equal(nrow(w), 12L)
  expect_identical(colnames(w), c("v_staff", "v_beds", "u_days"))

  w <- multipliers(dea(~ staff + beds, ~ days, data = d, rts = "vrs",
                       multipliers = TRUE))
  expect_identical(colnames(w), c("v_staff", "v_beds", "u_days", "u0"))

  ## Unnamed matrices get x1, x2, ... and y1, ..., as the docs' example uses.
  w <- multipliers(dea(unname(as.matrix(d[, 1:2])), unname(as.matrix(d[, 3, drop = FALSE])),
                       rts = "vrs", multipliers = TRUE))
  expect_identical(colnames(w)[1:3], c("v_x1", "v_x2", "u_y1"))
})

## Regression tests for bugs fixed before 1.1.0 went to CRAN. See NEWS.md,
## "Reliability".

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
