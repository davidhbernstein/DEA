# dea_sbm(super = TRUE): Tone's (2002) slacks-based super-efficiency.

# Five DMUs, one input, one output, crs. Productivities y/x:
#   1.5, 0.75, 1, 0.4, 0.5.
# DMU 1 is the only efficient one. With it removed, the best productivity
# left is 1 (DMU 3), so in every orientation DMU 1 would have to move by the
# ratio 1.5 / 1 to enter the others' technology: delta = 1.5.
# The others keep their SBM score, which with one input and one output under
# crs is their productivity over 1.5.
test_that("the five-DMU example matches the hand-worked scores", {
  x <- c(2, 4, 3, 5, 6)
  y <- c(3, 3, 3, 2, 3)
  for (o in c("none", "in", "out")) {
    s <- suppressWarnings(
      dea_sbm(x, y, rts = "crs", orientation = o, super = TRUE)
    )
    expect_equal(unname(s$eff), c(1.5, 0.5, 2 / 3, 0.4 / 1.5, 1 / 3),
      tolerance = 1e-9, info = o
    )
    expect_true(s$super)
    expect_identical(unname(s$efficient), c(TRUE, FALSE, FALSE, FALSE, FALSE))
  }
})

# Tone (2002), the six power plants; reproduced by deaR::model_sbmsupereff
# (deaR 1.4), whose values are typed in because deaR is not a dependency.
power_plants <- function() {
  list(
    x = cbind(
      X1 = c(80, 65, 83, 40, 52, 94),
      X2 = c(600, 200, 400, 1000, 600, 700),
      X3 = c(54, 97, 72, 75, 20, 36),
      X4 = c(8, 1, 4, 7, 3, 5)
    ),
    y = cbind(Y1 = c(90, 58, 60, 80, 72, 96), Y2 = c(5, 1, 7, 10, 8, 6))
  )
}

test_that("it agrees with deaR::model_sbmsupereff on Tone's power plants", {
  d <- power_plants()
  s <- suppressWarnings(dea_sbm(d$x, d$y,
    rts = "crs", orientation = "none",
    super = TRUE
  ))
  expect_equal(unname(s$eff), c(
    1.01161598818, 1.41463414634, 1.078125, 1.15625,
    1.58584615385, 1.0198097644
  ), tolerance = 1e-9)
  s <- suppressWarnings(dea_sbm(d$x, d$y,
    rts = "crs", orientation = "out",
    super = TRUE
  ))
  expect_equal(unname(s$eff), c(
    1.01393027065, 1.41463414634, 1.19198664441,
    1.52941176471, 1.73222403294, 1.03043865729
  ), tolerance = 1e-9)
  # Under vrs an oriented program can be infeasible; deaR leaves the same two
  # DMUs without a score.
  w <- character(0)
  s <- withCallingHandlers(
    dea_sbm(d$x, d$y, rts = "vrs", orientation = "in", super = TRUE),
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    }
  )
  expect_equal(unname(s$eff), c(
    1.0382127193, 2, 1.08928571429, NA,
    1.87003205128, NA
  ), tolerance = 1e-9)
  msg <- "2 efficient DMU(s) have no super-efficiency score"
  expect_true(any(grepl(msg, w, fixed = TRUE)))
  expect_identical(unname(s$super_status[c(4, 6)]), c(2L, 2L))
})

test_that("with one input, input-oriented SBM super-efficiency is radial", {
  d <- dea_sim(50, 1, 2, seed = 7)
  s <- dea_sbm(d$x, d$y, rts = "crs", orientation = "in", super = TRUE)
  r <- dea(d$x, d$y, rts = "crs", orientation = "in", super = TRUE)
  expect_equal(unname(s$eff), unname(r$eff), tolerance = 1e-8)
})

test_that("super-efficiency is at least 1 exactly on the efficient set", {
  d <- dea_sim(80, 2, 2, seed = 3)
  for (rts in c("crs", "vrs")) {
    b <- dea_sbm(d$x, d$y, rts = rts)
    s <- dea_sbm(d$x, d$y, rts = rts, super = TRUE)
    expect_identical(s$efficient, b$efficient)
    expect_true(all(s$eff[b$efficient] >= 1 - 1e-9))
    expect_identical(s$eff[!b$efficient], b$eff[!b$efficient])
    expect_true(all(is.na(s$super_status[!b$efficient])))
  }
})

test_that("super = TRUE is checked and refused with an external reference", {
  d <- dea_sim(30, 2, 1, seed = 2)
  expect_error(
    dea_sbm(d$x, d$y, xref = d$x, yref = d$y, super = TRUE),
    "only meaningful when the evaluated and reference sets are the same",
    fixed = TRUE
  )
  expect_error(dea_sbm(d$x, d$y, super = NA), "`super` must be TRUE or FALSE.",
    fixed = TRUE
  )
  expect_false(dea_sbm(d$x, d$y)$super)
  expect_output(print(dea_sbm(d$x, d$y, super = TRUE)),
    "slacks-based super-efficiency (Tone 2002)",
    fixed = TRUE
  )
  expect_output(print(dea(d$x, d$y, super = TRUE)), "Andersen-Petersen")
})
