test_that("scaling = FALSE does not change which DMUs are efficient", {
  # An input in the tens of thousands, and evaluated DMUs that are also in the
  # reference set. Without scaling the solver leaves slacks of about 6e-8 in
  # that column, which a fixed cut of 1e-8 counted as real.
  set.seed(3)
  x <- cbind(stats::runif(12, 1, 10) * 1e4, stats::runif(12, 1, 10))
  y <- cbind(stats::runif(12, 1, 10))
  new <- cbind(stats::runif(6, 1, 10) * 1e4, stats::runif(6, 1, 10))
  xr <- rbind(x[1:4, ], new)
  yr <- rbind(y[1:4, , drop = FALSE], cbind(stats::runif(6, 1, 10)))
  for (f in list(dea, dea_sbm, dea_ddf)) {
    a <- suppressWarnings(f(x, y, rts = "vrs", xref = xr, yref = yr))
    b <- suppressWarnings(
      f(x, y, rts = "vrs", xref = xr, yref = yr, scaling = FALSE)
    )
    expect_identical(b$efficient, a$efficient)
  }
})
