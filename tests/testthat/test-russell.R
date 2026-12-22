# The oriented Russell measure (Fare and Lovell 1978) is the oriented SBM:
#   input:  (1/p) sum_i theta_i  with theta_i = 1 - s_i^-/x_io  = rho_I
#   output: (1/q) sum_r phi_r    with phi_r   = 1 + s_r^+/y_ro  = 1 / rho_O
# ?dea_sbm states this. Pinned to npsf::tenonradial (0.8.x), which agrees with
# deaR::model_nonradial (mean_eff) to 1e-14 on these data. Neither package is
# a dependency, so the values are typed in.

russell_data <- function() {
  x <- cbind(
    x1 = c(
      7.59, 6.45, 3.12, 4.29, 6.44, 2.2, 5.73, 8.89, 4.02, 6.65, 2.05,
      7.53
    ),
    x2 = c(
      3.85, 8.79, 3.23, 4.85, 6.36, 2.01, 4.54, 2.14, 4.73, 4.75, 3.86,
      2.49
    )
  )
  y <- cbind(
    y1 = c(
      3.06, 1.93, 3.05, 1.7, 1.03, 4.01, 5.56, 1.88, 4.66, 1.08, 3.93,
      3.13
    ),
    y2 = c(
      2.05, 3.39, 4.77, 3.23, 2.86, 5.37, 3.17, 3.2, 1.41, 1.17, 5.64,
      2.47
    )
  )
  list(x = x, y = y)
}

npsf_russell <- list(
  crs_in = c(
    0.309789895673, 0.179838620398, 0.589552114696, 0.278866742375,
    0.175129102241, 1, 0.573106657977, 0.353585520392, 0.564900555612,
    0.101534134588, 1, 0.429065079505
  ),
  crs_out = c(
    3.76377696247, 5.5776998691, 1.74935337816, 3.99357978377,
    8.49554210665, 1, 2.7276470551, 2.02879650947, 4.39684954794,
    9.81041197148, 1, 2.14018549232
  ),
  vrs_in = c(
    0.405966497271, 0.284877106649, 0.6637096134, 0.463626751256,
    0.328826321341, 1, 1, 0.593360701408, 0.782378175955,
    0.376992481203, 1, 0.549696795149
  ),
  vrs_out = c(
    2.01748131202, 1.90280254243, 1.23102768936, 2.08802665231,
    3.25322493041, 1, 1, 1.9090708046, 2.10773180177, 4.2297008547,
    1, 1.73848482105
  )
)

test_that("input-oriented SBM is the input Russell measure of npsf and deaR", {
  d <- russell_data()
  for (rts in c("crs", "vrs")) {
    s <- suppressWarnings(dea_sbm(d$x, d$y, rts = rts, orientation = "in"))
    expect_equal(unname(s$eff), npsf_russell[[paste0(rts, "_in")]],
      tolerance = 1e-9, info = rts
    )
  }
})

test_that("1 / output-oriented SBM is the output Russell measure", {
  d <- russell_data()
  for (rts in c("crs", "vrs")) {
    s <- suppressWarnings(dea_sbm(d$x, d$y, rts = rts, orientation = "out"))
    expect_equal(unname(1 / s$eff), npsf_russell[[paste0(rts, "_out")]],
      tolerance = 1e-9, info = rts
    )
  }
})

test_that("the Russell factors from the slacks average to the score", {
  # theta_i = 1 - s_i / x_io is a feasible input-Russell point whose mean is
  # the SBM score; it is one optimum, and the factors need not be unique.
  d <- russell_data()
  s <- suppressWarnings(dea_sbm(d$x, d$y, rts = "vrs", orientation = "in"))
  theta <- 1 - as.matrix(slacks(s)[, c("sx_x1", "sx_x2")]) / d$x
  expect_equal(unname(rowMeans(theta)), unname(s$eff), tolerance = 1e-9)
  expect_true(all(theta > 0 & theta <= 1 + 1e-12))
  # The projected point is in the technology: lambda reproduces it.
  proj <- s$lambda %*% d$x
  expect_true(all(proj <= theta * d$x + 1e-7))
})

test_that("with one input the input Russell measure is the radial score", {
  d <- dea_sim(40, 1, 2, seed = 9)
  s <- dea_sbm(d$x, d$y, rts = "vrs", orientation = "in")
  r <- dea(d$x, d$y, rts = "vrs", orientation = "in")
  expect_equal(unname(s$eff), unname(r$eff), tolerance = 1e-8)
})
