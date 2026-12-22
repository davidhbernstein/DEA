# Cross-package pins for the estimators the original reference set left out
# (#8, B6): cross-efficiency, non-discretionary variables and undesirable
# outputs against deaR 1.5.4, and the cone-ratio model against
# Benchmarking 0.33. tools/make_reference_values.R records what each package
# means by its output and refuses to write a file where the two disagree or
# where the design cannot tell a right implementation from a wrong one.
# Categorical variables, window analysis and the partial frontiers have no
# installable counterpart; the script says so.

test_that("cross-efficiency matches deaR's Doyle-Green M3 program", {
  d <- toy(30, 2, 2, 11)
  ref <- ref_values("cross_deaR.csv")
  n <- nrow(d$x)
  for (sec in c("benevolent", "aggressive")) {
    r <- ref[ref$secondary == sec, ]
    want <- matrix(NA_real_, n, n)
    want[cbind(r$rater, r$dmu)] <- r$appraisal
    f <- dea_cross(d$x, d$y, secondary = sec, rts = "crs")
    expect_equal(unname(f$cross_matrix), want, tolerance = 1e-7, info = sec)
    expect_equal(unname(f$eff), colMeans(want), tolerance = 1e-7, info = sec)
  }
  # The two secondary goals give different answers here, so the pins are not
  # one answer recorded twice.
  b <- ref$appraisal[ref$secondary == "benevolent"]
  a <- ref$appraisal[ref$secondary == "aggressive"]
  expect_gt(max(abs(b - a)), 0.1)
})

test_that("dea_nd() matches deaR's non-discretionary model", {
  d <- toy(40, 3, 2, 21)
  ref <- ref_values("nd_deaR.csv")
  for (rts in c("crs", "vrs")) {
    for (ori in c("in", "out")) {
      want <- ref$eff[ref$rts == rts & ref$orientation == ori]
      got <- suppressMessages(if (ori == "in") {
        dea_nd(d$x, d$y, nd_x = 3, rts = rts, orientation = ori)
      } else {
        dea_nd(d$x, d$y, nd_y = 2, rts = rts, orientation = ori)
      })$eff
      expect_equal(unname(got), want, tolerance = 1e-7, info = paste(rts, ori))
      free <- dea(d$x, d$y, rts = rts, orientation = ori, slack = FALSE)$eff
      expect_gt(max(abs(want - unname(free))), 0.02)
    }
  }
})

test_that("dea_undesirable(method = 'translate') matches deaR", {
  d <- toy(40, 2, 1, 31)
  ref <- ref_values("undesirable_deaR.csv")
  for (tr in list(NULL, 5)) {
    expect_equal(
                 unname(dea_undesirable(d$x, d$y,
                                        bad = ref$bad, method = "translate",
                                        trans = tr)$eff),
                 ref$eff,
                 tolerance = 1e-7)
  }
  free <- dea(d$x, d$y, rts = "vrs", slack = FALSE)$eff
  expect_gt(max(abs(ref$eff - unname(free))), 0.02)
})

test_that(paste0(
  "dea_cone() matches Benchmarking's assurance region with the same ",
  "bounds"
), {
  d <- toy(30, 2, 2, 8)
  ref <- ref_values("cone_Benchmarking.csv")
  A <- rbind(c(1, 0.3), c(1, 0.8))
  B <- rbind(c(1, 1.2), c(1, 4.0))
  for (rts in c("crs", "vrs")) {
    for (ori in c("in", "out")) {
      want <- ref$eff[ref$rts == rts & ref$orientation == ori]
      got <- dea_cone(d$x, d$y, A = A, B = B, rts = rts, orientation = ori)$eff
      expect_equal(unname(got), want, tolerance = 1e-7, info = paste(rts, ori))
      free <- dea(d$x, d$y, rts = rts, orientation = ori, slack = FALSE)$eff
      expect_gt(max(abs(want - unname(free))), 0.02)
    }
  }
})
