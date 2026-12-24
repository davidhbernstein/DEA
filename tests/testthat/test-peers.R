test_that("a peer much larger than its DMU is kept as a peer", {
  # The small DMU's only peer is 1e9 times its size, so its lambda is 2.5e-10.
  # A fixed cut at 1e-8 zeroed it, leaving the DMU with no peer and a lambda
  # row that did not reproduce its projection.
  x <- cbind(c(1, 3e8, 2e9))
  y <- cbind(c(0.5, 1e8, 2e9))
  rownames(x) <- c("small", "mid", "big")
  f <- suppressWarnings(dea(x, y, rts = "crs"))
  expect_equal(unname(f$lambda[1, 3]), 0.25 / 1e9, tolerance = 1e-6)
  expect_equal(sum(f$lambda[1, ] * y[, 1]), y[1, 1], tolerance = 1e-6)
  p <- peers(f)
  expect_true("small" %in% p$dmu)
  expect_identical(p$peer[p$dmu == "small"], "big")
  expect_identical(
    peers(f, count = TRUE)$referenced_by[peers(f, count = TRUE)$peer == "big"],
    2L
  )
  # A caller's own, higher threshold still applies as given.
  expect_false("small" %in% peers(f, threshold = 1e-6)$dmu)

  # The same holds in the other models that report lambda.
  s <- suppressWarnings(dea_sbm(x, y, rts = "crs"))
  expect_gt(s$lambda[1, 3], 0)
  g <- suppressWarnings(dea_ddf(x, y, rts = "crs", direction = "out"))
  expect_gt(g$lambda[1, 3], 0)
})
