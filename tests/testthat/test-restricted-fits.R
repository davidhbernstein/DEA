# The procedures that re-solve a fit -- the bootstrap, subsampling, the
# two-stage regression and the ladder -- re-solve it as plain radial DEA.
# dea_nd(), dea_wr() and dea_categorical() fits also carry model "radial",
# and were once accepted and re-solved without their restrictions: the ladder
# of a dea_nd() fit jumped on rung 1 from its own score to the unrestricted
# one, and dea_boot() returned negative bias for some DMUs. They are refused.

test_that("re-solving procedures refuse dea_nd, dea_wr, dea_categorical fits", {
  d <- toy(n = 30, p = 2, q = 1)
  nd <- suppressMessages(dea_nd(d$x, d$y, nd_x = 2))
  wr <- suppressWarnings(dea_wr(d$x, d$y, wr_ratio("v", 2, 1,
                           lower = 0.5,
                           upper = 2
                         )))
  cf <- factor(rep(c("low", "high"), length.out = 30),
    levels = c("low", "high"), ordered = TRUE
  )
  ct <- suppressWarnings(dea_categorical(d$x, d$y, cf))
  z <- matrix(rnorm(30), ncol = 1)
  for (f in list(nd, wr, ct)) {
    kind <- class(f)[1L]
    expect_error(dea_boot(f, B = 10, progress = FALSE), kind, fixed = TRUE)
    expect_error(dea_subsample(f, B = 10, progress = FALSE), kind,
      fixed = TRUE
    )
    expect_error(dea_reg(f, z, progress = FALSE), kind, fixed = TRUE)
    expect_error(dea_ladder(f, 1), kind, fixed = TRUE)
  }
})

test_that("plain dea() fits are still accepted", {
  d <- toy(n = 30, p = 2, q = 1)
  fit <- dea(d$x, d$y)
  expect_s3_class(
    dea_ladder(fit, which.min(fit$eff), max_steps = 1),
    "dea_ladder"
  )
  expect_s3_class(suppressWarnings(dea_boot(fit,
                    B = 10, seed = 1,
                    progress = FALSE
                  )), "dea_boot")
})
