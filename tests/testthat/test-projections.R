# fitted(), slacks() and multipliers() on the less common fits, and reference
# sets whose columns are named in another order.

pf_data <- function(n = 30, seed = 4) {
  set.seed(seed)
  list(
    x = matrix(runif(n * 2, 1, 10), n, dimnames = list(NULL, c("a", "b"))),
    y = matrix(runif(n * 2, 1, 10), n, dimnames = list(NULL, c("c", "d"))),
    bad = matrix(runif(n, 1, 5), n)
  )
}

test_that("xref columns named in another order are lined up by name", {
  d <- pf_data()
  xd <- as.data.frame(d$x)
  yd <- as.data.frame(d$y)
  base <- dea(xd, yd)
  swapped <- dea(xd, yd, xref = xd[, c("b", "a")], yref = yd[, c("d", "c")])
  expect_equal(unname(swapped$eff), unname(base$eff), tolerance = 1e-9)
  s1 <- dea_sbm(xd[1:6, c("b", "a")], yd[1:6, ], xref = xd, yref = yd)
  expect_equal(unname(s1$eff), unname(dea_sbm(xd, yd)$eff[1:6]),
    tolerance = 1e-9
  )
  r1 <- dea_ddf(xd[1:6, c("b", "a")], yd[1:6, ],
    xref = xd, yref = yd,
    direction = "range"
  )
  expect_equal(unname(r1$eff),
    unname(dea_ddf(xd, yd, direction = "range")$eff[1:6]),
    tolerance = 1e-9
  )
})

test_that(paste0(
  "partly matching xref names are refused; unrelated names are ",
  "positional"
), {
  d <- pf_data()
  xr <- d$x
  colnames(xr) <- c("a", "z")
  expect_error(dea(d$x, d$y, xref = xr, yref = d$y), "one to one")
  xr <- d$x
  colnames(xr) <- c("p1", "p2")
  # Read by position, as in 1.1.0, and since 2026-12-21 with a warning.
  expect_warning(e <- dea(d$x, d$y, xref = xr, yref = d$y)$eff,
    "match none of the inputs",
    fixed = TRUE
  )
  expect_equal(e, dea(d$x, d$y)$eff, tolerance = 1e-9, ignore_attr = TRUE)
  expect_equal(dea(unname(d$x), unname(d$y), xref = d$x, yref = d$y)$eff,
    dea(d$x, d$y)$eff,
    tolerance = 1e-9, ignore_attr = TRUE
  )
})

test_that(paste0(
  "fitted() on a dea_nd() fit leaves fixed inputs unscaled and lands on the ",
  "frontier"
), {
  d <- pf_data()
  f <- dea_nd(d$x, d$y, nd_x = "a")
  pr <- fitted(f)
  expect_true(all(pr >= -1e-9))
  expect_equal(unname(pr[, "a"]), unname(d$x[, "a"] - f$slack_x[, "a"]))
  # Scored against the original technology with the same mark, the
  # projection is efficient.
  g <- dea_nd(pr[, 1:2], pr[, 3:4], xref = d$x, yref = d$y, nd_x = "a")
  expect_true(all(abs(g$eff - 1) < 1e-6))
})

test_that("fitted() on a dea_weak() fit is the point along the direction", {
  d <- pf_data()
  w <- suppressWarnings(dea_weak(d$x, d$y, bad = d$bad))
  pr <- fitted(w)
  expect_identical(colnames(pr), c("a", "b", "c", "d", "bad"))
  G <- w$direction
  expect_equal(unname(pr[, "bad"]), unname(d$bad[, 1] - w$eff * G[, 5]))
  # Appended to the data, a projection is on the frontier.
  o <- which.max(w$eff)
  wa <- suppressWarnings(dea_weak(rbind(d$x, pr[o, 1:2]),
    rbind(d$y, pr[o, 3:4]),
    bad = rbind(d$bad, pr[o, 5])
  ))
  expect_lt(abs(wa$eff[nrow(d$x) + 1]), 1e-6)
})

test_that(paste0(
  "fitted() on a translated dea_undesirable() fit reports the bad ",
  "itself"
), {
  d <- pf_data()
  u <- dea_undesirable(d$x, d$y, bad = d$bad)
  pr <- fitted(u)
  expect_true("bad" %in% colnames(pr))
  expect_equal(unname(pr[, "bad"]), unname(d$bad[, 1] - u$slack_bad[, 1]))
})

test_that("slacks() and multipliers() name an argument the fit's call has", {
  d <- pf_data()
  expect_error(multipliers(dea_sbm(d$x, d$y)), "only radial fits from dea")
  expect_error(
    multipliers(dea_nd(d$x, d$y, nd_x = "a")),
    "only radial fits from dea"
  )
  expect_error(multipliers(dea(d$x, d$y)), "Refit with multipliers = TRUE")
  expect_error(slacks(dea(d$x, d$y, super = TRUE)), "super = FALSE")
  w <- suppressWarnings(dea_weak(d$x, d$y, bad = d$bad))
  expect_error(slacks(w), "weak-disposability")
})
