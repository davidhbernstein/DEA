## dea_hyperbolic(): the hyperbolic graph measure under constant returns
## (#8, C5). The identity delta = sqrt(theta) is the test, from four sides: a
## hand-worked five-DMU example, Benchmarking's bisection, dea_sim()'s closed
## form, and the rescaled radial solution itself.

test_that("a hand-worked five-DMU example: delta is the root of the best-ratio share", {
  ## One input, one output, CRS: the frontier is the ray through DMU 1 (y/x = 1,
  ## the only DMU on it), theta is each DMU's y/x, and delta = sqrt(y/x). The
  ## projection (delta x, y / delta) lands on the ray, so lambda on DMU 1 is
  ## y / (delta * y_1) = y / (2 delta), and no DMU keeps any slack.
  x <- c(2, 4, 3, 5, 6); y <- c(2, 2, 2.4, 1, 3)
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

test_that("delta is the square root of dea()'s CRS input score, with dea()'s flags", {
  for (s in 1:3) for (pq in list(c(1, 1), c(2, 2), c(5, 3))) {
    d <- toy(60, pq[1], pq[2], s)
    h <- dea_hyperbolic(d$x, d$y)
    r <- dea(d$x, d$y, rts = "crs", orientation = "in")
    info <- paste(s, pq[1], pq[2])
    expect_equal(h$eff, sqrt(r$eff), tolerance = 1e-14, info = info)
    expect_identical(h$theta, r$eff, info = info)
    expect_identical(h$efficient, r$efficient, info = info)
    expect_identical(h$status, r$status, info = info)
    expect_identical(peers(h)[, c("dmu", "peer")], peers(r)[, c("dmu", "peer")], info = info)
    ## Everything else is the radial solution divided by delta.
    expect_equal(h$lambda, r$lambda / h$eff, tolerance = 1e-12, info = info)
    expect_equal(h$slack_x, r$slack_x / h$eff, tolerance = 1e-12, info = info)
    expect_equal(h$slack_y, r$slack_y / h$eff, tolerance = 1e-12, info = info)
  }
})

test_that("the rescaled lambda attains the hyperbolic projection, which is on the frontier", {
  d <- toy(80, 2, 2, 7)
  h <- dea_hyperbolic(d$x, d$y)
  f <- fitted(h)
  ## Inputs and outputs of the projection are exactly what lambda produces.
  expect_equal(unname(h$lambda %*% h$xref), unname(f[, 1:2]), tolerance = 1e-9)
  expect_equal(unname(h$lambda %*% h$yref), unname(f[, 3:4]), tolerance = 1e-9)
  ## And the projection is efficient against the original data.
  back <- dea(f[, 1:2], f[, 3:4], rts = "crs", xref = d$x, yref = d$y)
  expect_equal(unname(back$eff), rep(1, 80), tolerance = 1e-8)
})

test_that("it matches Benchmarking's graph orientation, on the sample and on an external reference set", {
  ## Benchmarking bisects on delta, so the pin holds to its tolerance (1.6e-7).
  d <- toy(30, 2, 2, 5); r <- toy(20, 2, 2, 6)
  ref <- ref_values("hyperbolic_Benchmarking.csv")
  h <- dea_hyperbolic(d$x, d$y)
  expect_equal(unname(h$eff), ref$eff[ref$reference == "self"], tolerance = 1e-6)
  e <- dea_hyperbolic(d$x, d$y, xref = r$x, yref = r$y)
  expect_equal(unname(e$eff), ref$eff[ref$reference == "external"], tolerance = 1e-6)
  ## A reference set of a different size: 30 DMUs scored against 20, and some
  ## lie outside that technology.
  expect_identical(dim(e$lambda), c(30L, 20L))
  expect_false(e$self_ref)
  expect_gt(max(e$eff), 1)
})

test_that("against dea_sim()'s closed form, delta-hat bounds sqrt(theta) from above and closes in", {
  ## Under constant returns the true delta is sqrt(theta) = 1 / sqrt(phi). The
  ## DEA technology lies inside the true one, so delta-hat >= delta, and the
  ## gap shrinks with n.
  gap <- vapply(c(50, 800), function(n) {
    s <- dea_sim(n, 2, 1, seed = 1)
    expect_equal(sqrt(s$theta), 1 / sqrt(s$phi), tolerance = 1e-12)
    g <- dea_hyperbolic(s$x, s$y)$eff - sqrt(s$theta)
    expect_gte(min(g), -1e-9)
    mean(g)
  }, numeric(1))
  expect_lt(gap[2], gap[1] / 3)
})

test_that("the other technologies are refused by name", {
  d <- toy(20, 2, 1, 1)
  for (rts in c("vrs", "nirs", "ndrs", "fdh")) {
    m <- tryCatch(dea_hyperbolic(d$x, d$y, rts = rts), error = conditionMessage)
    expect_match(m, "nonlinear program", fixed = TRUE, info = rts)
    expect_match(m, "Fare, Grosskopf and Zaim (2002)", fixed = TRUE, info = rts)
    expect_match(m, paste0('rts = "', rts, '"'), fixed = TRUE, info = rts)
  }
  expect_identical(dea_hyperbolic(d$x, d$y, rts = "CRS")$rts, "crs")
})

test_that("Benchmarking's graph orientation points to dea_hyperbolic()", {
  d <- toy(20, 2, 1, 1)
  msg <- function(e) tryCatch(e, error = conditionMessage)
  expect_match(msg(dea(d$x, d$y, ORIENTATION = "graph")), "dea_hyperbolic(x, y)", fixed = TRUE)
  expect_match(msg(dea(d$x, d$y, orientation = "graph")), "dea_hyperbolic(x, y)", fixed = TRUE)
  expect_match(msg(dea_hyperbolic(d$x, d$y, ORIENTATION = "graph")),
               "is the graph measure already", fixed = TRUE)
  ## The other simultaneous spellings still go to the directional model.
  expect_match(msg(dea(d$x, d$y, ORIENTATION = "in-out")), "dea_ddf", fixed = TRUE)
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
  ## Without slacks the flags are the radial judgement, as in dea().
  h0 <- dea_hyperbolic(d$x, d$y, slack = FALSE)
  expect_null(h0$slack_x)
  expect_identical(h0$efficient, h0$eff == 1)
})
