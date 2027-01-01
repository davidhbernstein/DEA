# dea() and dea_nd() finish through one helper, .dea_radial_tail(). With
# nothing marked non-discretionary the two must agree to the bit, in every
# returns-to-scale and orientation, and in the caller's units.
test_that("dea() and dea_nd() with nothing marked agree exactly", {
  set.seed(8)
  X <- matrix(round(runif(60, 1, 9), 2), 30) * c(1, 1000)[rep(1:2, each = 30)]
  Y <- matrix(round(runif(30, 1, 9), 2), 30)
  for (rts in c("vrs", "crs", "nirs", "ndrs")) {
    for (ori in c("in", "out")) {
      a <- dea(X, Y, rts = rts, orientation = ori)
      b <- suppressWarnings(dea_nd(X, Y,
        rts = rts, orientation = ori,
        nd_x = c(FALSE, FALSE)
      ))
      expect_identical(b$eff, a$eff)
      expect_identical(b$slack_x, a$slack_x)
      expect_identical(b$slack_y, a$slack_y)
      expect_identical(b$lambda, a$lambda)
      expect_identical(b$efficient, a$efficient)
    }
  }
})
