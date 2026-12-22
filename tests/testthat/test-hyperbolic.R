# dea_hyperbolic(): the hyperbolic graph measure under constant returns
# (#8, C5). The identity delta = sqrt(theta) is the test, from four sides: a
# hand-worked five-DMU example, Benchmarking's bisection, dea_sim()'s closed
# form, and the rescaled radial solution itself.

test_that(paste0(
  "a hand-worked five-DMU example: delta is the root of the best-ratio ",
  "share"
), {
  # One input, one output, CRS: the frontier is the ray through DMU 1 (y/x = 1,
  # the only DMU on it), theta is each DMU's y/x, and delta = sqrt(y/x). The
  # projection (delta x, y / delta) lands on the ray, so lambda on DMU 1 is
  # y / (delta * y_1) = y / (2 delta), and no DMU keeps any slack.
  x <- c(2, 4, 3, 5, 6)
  y <- c(2, 2, 2.4, 1, 3)
  expect_warning(h <- dea_hyperbolic(x, y), "Only 5 DMUs", fixed = TRUE)
  want <- sqrt(c(1, 0.5, 0.8, 0.2, 0.5))
  expect_equal(unname(h$eff), want, tolerance = 1e-12)
  expect_identical(h$eff[[1]], 1)
  expect_identical(unname(h$efficient), c(TRUE, FALSE, FALSE, FALSE, FALSE))
  expect_equal(unname(h$lambda[, 1]), y / (2 * want), tolerance = 1e-12)
  expect_true(all(h$lambda[, -1] == 0))
  expect_true(all(h$slack_x == 0) && all(h$slack_y == 0))
  f <- fitted(h)
  expect_equal(unname(f[, 1]), x * want, tolerance = 1e-12)
  expect_equal(unname(f[, 2]), y / want, tolerance = 1e-12)
  expect_equal(unname(f[, 2] / f[, 1]), rep(1, 5), tolerance = 1e-12)
})

test_that(paste0(
  "delta is the square root of dea()'s CRS input score, with dea()'s ",
  "flags"
), {
  for (s in 1:3) {
    for (pq in list(c(1, 1), c(2, 2), c(5, 3))) {
      d <- toy(60, pq[1], pq[2], s)
      h <- dea_hyperbolic(d$x, d$y)
      r <- dea(d$x, d$y, rts = "crs", orientation = "in")
      info <- paste(s, pq[1], pq[2])
      expect_equal(h$eff, sqrt(r$eff), tolerance = 1e-14, info = info)
      expect_identical(h$theta, r$eff, info = info)
      expect_identical(h$efficient, r$efficient, info = info)
      expect_identical(h$status, r$status, info = info)
      expect_identical(peers(h)[, c("dmu", "peer")],
        peers(r)[, c("dmu", "peer")],
        info = info
      )
      # Everything else is the radial solution divided by delta.
      expect_equal(h$lambda, r$lambda / h$eff, tolerance = 1e-12, info = info)
      expect_equal(h$slack_x, r$slack_x / h$eff, tolerance = 1e-12, info = info)
      expect_equal(h$slack_y, r$slack_y / h$eff, tolerance = 1e-12, info = info)
    }
  }
})

test_that(paste0(
  "the rescaled lambda attains the hyperbolic projection, which is on the ",
  "frontier"
), {
  d <- toy(80, 2, 2, 7)
  h <- dea_hyperbolic(d$x, d$y)
  f <- fitted(h)
  # Inputs and outputs of the projection are exactly what lambda produces.
  expect_equal(unname(h$lambda %*% h$xref), unname(f[, 1:2]), tolerance = 1e-9)
  expect_equal(unname(h$lambda %*% h$yref), unname(f[, 3:4]), tolerance = 1e-9)
  # And the projection is efficient against the original data.
  back <- dea(f[, 1:2], f[, 3:4], rts = "crs", xref = d$x, yref = d$y)
  expect_equal(unname(back$eff), rep(1, 80), tolerance = 1e-8)
})

test_that(paste0(
  "it matches Benchmarking's graph orientation, on the sample and on an ",
  "external reference set"
), {
  # Benchmarking bisects on delta, so the pin holds to its tolerance (1.6e-7).
  d <- toy(30, 2, 2, 5)
  r <- toy(20, 2, 2, 6)
  ref <- ref_values("hyperbolic_Benchmarking.csv")
  h <- dea_hyperbolic(d$x, d$y)
  expect_equal(unname(h$eff), ref$eff[ref$reference == "self"],
    tolerance = 1e-6
  )
  e <- dea_hyperbolic(d$x, d$y, xref = r$x, yref = r$y)
  expect_equal(unname(e$eff), ref$eff[ref$reference == "external"],
    tolerance = 1e-6
  )
  # A reference set of a different size: 30 DMUs scored against 20, and some
  # lie outside that technology.
  expect_identical(dim(e$lambda), c(30L, 20L))
  expect_false(e$self_ref)
  expect_gt(max(e$eff), 1)
})

test_that(paste0(
  "against dea_sim()'s closed form, delta-hat bounds sqrt(theta) from above ",
  "and closes in"
), {
  # Under constant returns the true delta is sqrt(theta) = 1 / sqrt(phi). The
  # DEA technology lies inside the true one, so delta-hat >= delta, and the
  # gap shrinks with n.
  gap <- vapply(c(50, 800), function(n) {
    s <- dea_sim(n, 2, 1, seed = 1)
    expect_equal(sqrt(s$theta), 1 / sqrt(s$phi), tolerance = 1e-12)
    g <- dea_hyperbolic(s$x, s$y)$eff - sqrt(s$theta)
    expect_gte(min(g), -1e-9)
    mean(g)
  }, numeric(1))
  expect_lt(gap[2], gap[1] / 3)
})

test_that("Benchmarking's graph orientation points to dea_hyperbolic()", {
  d <- toy(20, 2, 1, 1)
  msg <- function(e) tryCatch(e, error = conditionMessage)
  expect_match(msg(dea(d$x, d$y, ORIENTATION = "graph")),
    "dea_hyperbolic(x, y, rts = ...)",
    fixed = TRUE
  )
  expect_match(msg(dea(d$x, d$y, orientation = "graph")),
    "dea_hyperbolic(x, y, rts = ...)",
    fixed = TRUE
  )
  expect_match(msg(dea_hyperbolic(d$x, d$y, ORIENTATION = "graph")),
    "is the graph measure already",
    fixed = TRUE
  )
  # The other simultaneous spellings still go to the directional model.
  expect_match(msg(dea(d$x, d$y, ORIENTATION = "in-out")), "dea_ddf",
    fixed = TRUE
  )
})

test_that("the methods read a hyperbolic fit", {
  d <- toy(30, 2, 2, 2)
  h <- dea_hyperbolic(d$x, d$y, data = NULL)
  expect_output(print(h), "hyperbolic graph", fixed = TRUE)
  expect_output(print(h), "graph orientation", fixed = TRUE)
  expect_identical(efficiency(h, type = "score"), h$eff)
  expect_identical(colnames(slacks(h)), c("sx_x1", "sx_x2", "sy_y1", "sy_y2"))
  expect_s3_class(h, "dea_hyperbolic")
  expect_error(dea_boot(h), "radial fit", fixed = TRUE)
  expect_error(multipliers(h), "only radial fits", fixed = TRUE)
  # Without slacks the flags are the radial judgement, as in dea().
  h0 <- dea_hyperbolic(d$x, d$y, slack = FALSE)
  expect_null(h0$slack_x)
  expect_identical(h0$efficient, h0$eff == 1)
})

# ---------------------------------------------------------------------------
# Variable, non-increasing and non-decreasing returns by bisection, and FDH by
# enumeration (#8, C5).

test_that("a hand-worked five-DMU example under vrs, ndrs, nirs and fdh", {
  # One input, one output. The vrs frontier is A(1, 1) - B(2, 3) - C(4, 4).
  # D(3, 1) meets the segment AB, y = 2x - 1, where 1/delta = 6 delta - 1:
  # delta = 1/2, at (1.5, 2), halfway between A and B. E(4, 2) meets the
  # segment BC, y = 2 + x/2, where 2/delta = 2 + 2 delta: delta^2 + delta = 1,
  # so delta = (sqrt(5) - 1) / 2, at x = 4 delta, with lambda_C = 2 delta - 1.
  x <- c(1, 2, 4, 3, 4)
  y <- c(1, 3, 4, 1, 2)
  g <- (sqrt(5) - 1) / 2
  expect_warning(h <- dea_hyperbolic(x, y, rts = "vrs"), "Only 5 DMUs",
    fixed = TRUE
  )
  expect_equal(unname(h$eff), c(1, 1, 1, 0.5, g), tolerance = 1e-9)
  expect_identical(unname(h$eff[1:3]), c(1, 1, 1))
  expect_identical(unname(h$efficient), c(TRUE, TRUE, TRUE, FALSE, FALSE))
  expect_equal(unname(h$lambda[4, ]), c(0.5, 0.5, 0, 0, 0), tolerance = 1e-8)
  expect_equal(unname(h$lambda[5, ]), c(0, 2 - 2 * g, 2 * g - 1, 0, 0),
    tolerance = 1e-8
  )
  expect_true(all(h$slack_x == 0) && all(h$slack_y == 0))
  f <- fitted(h)
  expect_equal(unname(f[4, ]), c(1.5, 2), tolerance = 1e-8)
  expect_equal(unname(f[5, ]), c(4 * g, 2 / g), tolerance = 1e-8)
  # Under ndrs, B scales up along y = 1.5 x, and 2B = (4, 6) dominates C:
  # C's delta solves 4 / delta = 6 delta, sqrt(2/3), and E's 2 / delta = 6
  # delta, 1 / sqrt(3). D's projection is still on AB.
  expect_warning(h <- dea_hyperbolic(x, y, rts = "ndrs"), "Only 5 DMUs",
    fixed = TRUE
  )
  expect_equal(unname(h$eff), c(1, 1, sqrt(2 / 3), 0.5, 1 / sqrt(3)),
    tolerance = 1e-9
  )
  expect_identical(unname(h$efficient), c(TRUE, TRUE, FALSE, FALSE, FALSE))
  # Under nirs the frontier from the origin is the ray through B up to B, so
  # D's delta is the cone's, sqrt(theta_crs) = sqrt((1/3) / 1.5).
  expect_warning(h <- dea_hyperbolic(x, y, rts = "nirs"), "Only 5 DMUs",
    fixed = TRUE
  )
  expect_equal(unname(h$eff[4]), sqrt(2 / 9), tolerance = 1e-9)
  # FDH: D is dominated by B at delta = max(2/3, 1/3) = 2/3, by A at 1 and by
  # C at 4/3, so delta = 2/3, the projection is (2, 1.5) and B leaves an
  # output slack of 1.5.
  expect_warning(h <- dea_hyperbolic(x, y, rts = "fdh"), "Only 5 DMUs",
    fixed = TRUE
  )
  expect_equal(unname(h$eff[4]), 2 / 3, tolerance = 1e-15)
  expect_identical(unname(h$lambda[4, ]), c(0, 1, 0, 0, 0))
  expect_equal(unname(h$slack_x[4, 1]), 0)
  expect_equal(unname(h$slack_y[4, 1]), 1.5, tolerance = 1e-12)
  expect_false(h$efficient[4])
})

test_that(paste0(
  "it matches Benchmarking's graph orientation under vrs, nirs, ndrs and ",
  "fdh"
), {
  # The pin design's smallest delta is 0.47, far above Benchmarking's 0.1
  # floor on this measure (see tools/make_reference_values.R).
  d <- toy(30, 2, 2, 5)
  r <- toy(20, 2, 2, 6)
  ref <- ref_values("hyperbolic_general_Benchmarking.csv")
  for (rts in c("vrs", "nirs", "ndrs", "fdh")) {
    h <- dea_hyperbolic(d$x, d$y, rts = rts)
    want <- ref$eff[ref$rts == rts & ref$reference == "self"]
    expect_equal(unname(h$eff), want, tolerance = 2e-6, info = rts)
    expect_identical(h$rts, rts)
    # A reference set of a different size: 30 DMUs scored against 20.
    e <- dea_hyperbolic(d$x, d$y, rts = rts, xref = r$x, yref = r$y)
    want <- ref$eff[ref$rts == rts & ref$reference == "external"]
    expect_equal(unname(e$eff), want, tolerance = 2e-6, info = rts)
    expect_identical(dim(e$lambda), c(30L, 20L))
    expect_false(e$self_ref)
  }
})

test_that(paste0(
  "against dea_sim()'s closed form under vrs, delta-hat bounds the truth and ",
  "closes in"
), {
  # The frontier is homogeneous of degree r, so (delta x, y / delta) is on it
  # when delta^(1 + r) = y / f(x) = theta^r: the true delta is
  # theta^(r / (1 + r)), which is sqrt(theta) at r = 1. Under r < 1 the true
  # technology is convex and contains the vrs estimate, so delta-hat >= delta.
  gap <- vapply(c(40, 400), function(n) {
    s <- dea_sim(n, 2, 1, returns = 0.6, seed = 3)
    truth <- s$theta^(0.6 / 1.6)
    g <- dea_hyperbolic(s$x, s$y,
      rts = "vrs", slack = FALSE,
      peers = FALSE
    )$eff - truth
    expect_gte(min(g), -1e-7)
    mean(g)
  }, numeric(1))
  expect_lt(gap[2], gap[1] * 0.75)
})

test_that(paste0(
  "each delta is the bisection's feasible end: the projection is in T and no ",
  "smaller one is"
), {
  d <- toy(40, 2, 2, 11, returns = 0.7)
  for (rts in c("vrs", "nirs", "ndrs")) {
    h <- dea_hyperbolic(d$x, d$y, rts = rts)
    f <- fitted(h)
    # The projection, slacks and all, is exactly what lambda produces.
    expect_equal(unname(h$lambda %*% d$x), unname(f[, 1:2]),
      tolerance = 1e-8,
      info = rts
    )
    expect_equal(unname(h$lambda %*% d$y), unname(f[, 3:4]),
      tolerance = 1e-8,
      info = rts
    )
    if (rts == "vrs") {
      expect_equal(unname(h$sum_lambda), rep(1, 40),
        tolerance = 1e-9
      )
    }
    # And at delta (1 - 1e-6) no DMU off the frontier is feasible: its radial
    # input score at that point, against the same technology, exceeds 1.
    k <- h$eff < 1
    dd <- h$eff[k] * (1 - 1e-6)
    back <- dea(d$x[k, ] * dd, d$y[k, ] / dd, rts = rts, xref = d$x, yref = d$y)
    expect_true(all(back$eff > 1 | is.na(back$eff)), info = rts)
  }
})

test_that(paste0(
  "the efficient set is the Pareto-efficient set, and the ordering across ",
  "technologies holds"
), {
  d <- toy(50, 2, 2, 4, returns = 0.8)
  hv <- dea_hyperbolic(d$x, d$y, rts = "vrs")
  expect_identical(
    unname(hv$efficient),
    unname(dea(d$x, d$y, rts = "vrs")$efficient)
  )
  hc <- dea_hyperbolic(d$x, d$y, rts = "crs")
  hn <- dea_hyperbolic(d$x, d$y, rts = "nirs")
  hd <- dea_hyperbolic(d$x, d$y, rts = "ndrs")
  hf <- dea_hyperbolic(d$x, d$y, rts = "fdh")
  tol <- 1e-8
  expect_true(all(hc$eff <= hn$eff + tol) && all(hn$eff <= hv$eff + tol))
  expect_true(all(hc$eff <= hd$eff + tol) && all(hd$eff <= hv$eff + tol))
  expect_true(all(hv$eff <= hf$eff + tol))
  expect_null(hv$theta)
})

test_that("delta does not move with the units or the order of the DMUs", {
  d <- toy(30, 2, 2, 8, returns = 0.7)
  for (rts in c("vrs", "fdh")) {
    h <- dea_hyperbolic(d$x, d$y, rts = rts)
    u <- dea_hyperbolic(d$x %*% diag(c(1000, 0.01)), d$y * 7, rts = rts)
    expect_equal(unname(u$eff), unname(h$eff), tolerance = 1e-8, info = rts)
    o <- 30:1
    r <- dea_hyperbolic(d$x[o, ], d$y[o, ], rts = rts)
    expect_equal(unname(r$eff), unname(h$eff[o]), tolerance = 1e-8, info = rts)
  }
})

test_that("a DMU no reference DMU can ever reach is NA with status 2", {
  # The second DMU makes an output no reference DMU makes, so no delta puts
  # it in the technology.
  x <- cbind(c(1, 2, 3))
  y <- cbind(c(1, 1, 1), c(0, 1, 0))
  xr <- cbind(c(1, 2))
  yr <- cbind(c(1, 2), c(0, 0))
  for (rts in c("vrs", "fdh")) {
    h <- suppressWarnings(dea_hyperbolic(x, y, rts = rts, xref = xr, yref = yr))
    expect_true(is.na(h$eff[2]), info = rts)
    expect_identical(h$status[2], 2L, info = rts)
    expect_true(all(is.finite(h$eff[c(1, 3)])), info = rts)
  }
})

test_that(paste0(
  "a DMU far outside an external technology is bracketed by doubling ",
  "delta"
), {
  # Reference A(1, 1), B(10, 20). The DMU (0.01, 10) needs 100 times its input
  # to reach A's, and (1, 0.1) is then below A: delta = 100 under vrs. The cone
  # bound sqrt(theta_crs) = sqrt(500) is 22.4, so the first upper end, 44.7,
  # is infeasible and the bracket has to double.
  expect_warning(
    h <- dea_hyperbolic(cbind(0.01), cbind(10),
      rts = "vrs",
      xref = cbind(c(1, 10)), yref = cbind(c(1, 20))
    ),
    "Only 2 DMUs",
    fixed = TRUE
  )
  expect_equal(unname(h$eff), 100, tolerance = 1e-9)
  expect_identical(h$status, 0L)
  expect_equal(unname(h$lambda[1, ]), c(1, 0), tolerance = 1e-9)
})

test_that("peers = FALSE drops lambda but keeps the slacks and flags", {
  d <- toy(25, 2, 1, 3, returns = 0.8)
  a <- dea_hyperbolic(d$x, d$y, rts = "vrs")
  b <- dea_hyperbolic(d$x, d$y, rts = "vrs", peers = FALSE)
  expect_null(b$lambda)
  expect_null(b$sum_lambda)
  expect_identical(b$slack_x, a$slack_x)
  expect_identical(b$efficient, a$efficient)
  expect_identical(b$eff, a$eff)
})

test_that(paste0(
  "a second stage that fails after every retry leaves NA, not a guess, and ",
  "says so"
), {
  # Forced: every slack-maximising solve fails. DMUs on the frontier have no
  # bisection lambda to fall back on (their delta = 1 came from dea()), so
  # their slacks and flags are NA, with a warning; the rest keep the lambda the
  # bisection certified.
  d <- toy(20, 2, 1, 5, returns = 0.8)
  real <- .lp_solve_retry
  local_mocked_bindings(.lp_solve_retry = function(
    lp, fresh, final = c(0L, 1L, 2L), accept = NULL
  ) {
    if (!is.null(accept)) {
      return(list(status = 5L, lp = lp))
    }
    real(lp, fresh, final, accept)
  })
  expect_warning(h <- dea_hyperbolic(d$x, d$y, rts = "vrs"),
    "second-stage program failed numerically",
    fixed = TRUE
  )
  on <- h$eff == 1
  expect_true(any(on))
  expect_true(all(is.na(h$efficient[on])))
  expect_true(all(is.na(h$slack_x[on, ])))
  expect_false(anyNA(h$efficient[!on]))
  expect_false(anyNA(h$lambda[!on, ]))
})

test_that(paste0(
  "under fdh, delta is the free disposal hull's own minimum, ties ",
  "included"
), {
  # Integer data where DMUs tie in an input. DMU 6 uses (7, 4) for 1 unit of
  # output; DMU 1 uses (4, 3) for 2, so at delta = 3/4 it is inside
  # (5.25, 3) with output 2 >= 1 / 0.75. The tie in the second input makes
  # the bound exact. Benchmarking 0.33's ORIENTATION = "graph", RTS = "fdh"
  # reports 1 for DMU 6 on these data.
  x <- cbind(c(4, 6, 9, 6, 7, 7, 8, 10), c(3, 7, 6, 6, 4, 4, 2, 4))
  y <- matrix(c(2, 7, 4, 9, 2, 1, 5, 5))
  h <- suppressWarnings(dea_hyperbolic(x, y, rts = "fdh"))
  expect_equal(unname(h$eff), c(1, 1, 8 / 9, 1, 1, 3 / 4, 1, 1),
    tolerance = 1e-12
  )

  enum <- function(x, y) {
    vapply(seq_len(nrow(x)), function(o) {
      min(vapply(
        seq_len(nrow(x)), function(j) max(x[j, ] / x[o, ], y[o, ] / y[j, ]),
        numeric(1)
      ))
    }, numeric(1))
  }
  # Integer and rounded designs, where ties are common.
  for (s in 1:6) {
    set.seed(s)
    n <- 25
    xi <- matrix(sample(1:6, 3 * n, TRUE), n, 3)
    yi <- matrix(sample(1:6, n, TRUE), n, 1)
    expect_equal(unname(dea_hyperbolic(xi, yi, rts = "fdh")$eff), enum(xi, yi),
      tolerance = 1e-12, info = s
    )
  }
})
