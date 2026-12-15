## B1: a DMU whose own column carries all but a rounding error of the weight,
## and whose score sits a rounding error from 1, is its own vertex. The case
## below came back phi = 1 + 1.2e-8 and was marked inefficient.

test_that("a DMU that is its own peer scores exactly 1 and is efficient", {
  d <- dea_sim(150, 3, 2, returns = 0.7, seed = 23)
  for (rts in c("vrs", "ndrs")) {
    f <- dea(d$x, d$y, rts = rts, orientation = "out")
    expect_identical(unname(f$eff[4]), 1, info = rts)
    expect_true(unname(f$efficient[4]), info = rts)
    expect_gt(f$lambda[4, 4], 1 - 1e-6)
  }
})

test_that("near-one scores that put no weight on the DMU itself are left alone", {
  ## Both programs agree these are a hair off 1; the self-peer rule must not
  ## touch them, which is why TOL_EFF was not simply widened.
  d <- dea_sim(40, 3, 2, returns = 0.7, seed = 49)
  f <- dea(d$x, d$y, rts = "vrs", orientation = "in")
  expect_lt(f$eff[21], 1 - 1e-7)
  expect_false(f$efficient[21])
  expect_lt(f$lambda[21, 21], 1e-6)
  g <- dea(d$x, d$y, rts = "vrs", orientation = "out")
  expect_gt(g$eff[21], 1 + 1e-7)
  expect_false(g$efficient[21])
})

test_that("an explicit copy of the data as the reference set gets the same answer", {
  d <- dea_sim(150, 3, 2, returns = 0.7, seed = 23)
  f <- dea(d$x, d$y, rts = "vrs", orientation = "out")
  r <- dea(d$x, d$y, rts = "vrs", orientation = "out", xref = d$x, yref = d$y)
  expect_identical(r$eff, f$eff)
  expect_identical(r$efficient, f$efficient)
})
