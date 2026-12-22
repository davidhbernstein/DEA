# Cross-efficiency. The substantive claim being tested is the BRACKET: the
# benevolent and aggressive secondary goals must straddle whatever an
# arbitrary choice among alternate optima would have produced, and the gap
# between them must be visible rather than numerical -- if it were negligible
# the secondary goal would not be worth having.

test_that("the diagonal of the cross matrix is the ordinary DEA score", {
  d <- toy(30, p = 2, q = 2, returns = 0.9)
  f <- dea_cross(d$x, d$y, secondary = "none")
  own <- suppressWarnings(dea(d$x, d$y,
    rts = "crs", orientation = "in",
    slack = FALSE
  ))$eff
  expect_equal(unname(diag(f$cross_matrix)), unname(own), tolerance = 1e-8)
  expect_equal(unname(f$own), unname(own), tolerance = 1e-12)
})

test_that("cross-efficiency never exceeds a DMU's own score", {
  d <- toy(30, p = 2, q = 2, returns = 0.9)
  for (sec in c("none", "benevolent", "aggressive")) {
    f <- dea_cross(d$x, d$y, secondary = sec)
    expect_true(all(f$eff <= f$own + 1e-8), info = sec)
    expect_true(all(f$eff > 0), info = sec)
    expect_true(all(f$maverick >= -1e-8), info = sec)
  }
})

test_that("benevolent brackets aggressive from above, by a visible margin", {
  d <- toy(30, p = 2, q = 2, returns = 0.9)
  b <- dea_cross(d$x, d$y, secondary = "benevolent")
  a <- dea_cross(d$x, d$y, secondary = "aggressive")
  expect_true(all(b$eff >= a$eff - 1e-8))
  # Not a rounding difference: if this ever collapses to zero the secondary
  # programs have stopped doing anything and the test should fail loudly.
  expect_gt(mean(b$eff - a$eff), 1e-3)
  # The secondary goal must not disturb the DMU's OWN score, which it holds
  # fixed by construction.
  expect_equal(b$own, a$own, tolerance = 1e-9)
})

test_that("cross-efficiency breaks ties that the DEA score cannot", {
  d <- toy(30, p = 2, q = 2, returns = 0.9)
  f <- dea_cross(d$x, d$y, secondary = "benevolent")
  n_eff <- sum(f$own >= 1 - 1e-9)
  skip_if(n_eff < 2, "no ties to break on this sample")
  expect_gt(n_eff, 1)
  expect_identical(length(unique(round(f$eff, 8))), length(f$eff))
})

test_that("excluding the self-appraisal lowers every score it can change", {
  d <- toy(30, p = 2, q = 2, returns = 0.9)
  a <- dea_cross(d$x, d$y, secondary = "none", self = TRUE)
  b <- dea_cross(d$x, d$y, secondary = "none", self = FALSE)
  # The diagonal is the most generous entry in its column, so dropping it can
  # only pull the mean down.
  expect_true(all(b$eff <= a$eff + 1e-9))
})

test_that("a secondary goal under variable returns is refused, with a reason", {
  d <- toy(30, p = 2, q = 2, returns = 0.9)
  expect_error(
    dea_cross(d$x, d$y, rts = "vrs", secondary = "benevolent"),
    "not bounded by 1"
  )
  # But descriptive cross-efficiency under vrs is allowed.
  f <- dea_cross(d$x, d$y, rts = "vrs", secondary = "none")
  expect_s3_class(f, "dea_cross")
  expect_false(is.null(f$u0))
})

test_that("an external rater panel scores outsiders, with no maverick index", {
  ref <- toy(50, p = 2, q = 2, returns = 0.9, seed = 5)
  ev <- toy(12, p = 2, q = 2, returns = 0.9, seed = 6)
  f <- dea_cross(ev$x, ev$y,
    secondary = "benevolent",
    xref = ref$x, yref = ref$y
  )
  expect_identical(dim(f$cross_matrix), c(50L, 12L))
  expect_identical(length(f$eff), 12L)
  expect_null(f$own)
  expect_null(f$maverick)
  expect_error(efficiency(f, "maverick"), "needs each rated DMU")
})

test_that("the methods report what they should", {
  d <- toy(30, p = 2, q = 2, returns = 0.9)
  f <- dea_cross(d$x, d$y, secondary = "aggressive")
  expect_output(print(f), "Cross-efficiency")
  expect_output(print(f), "aggressive")
  expect_output(print(dea_cross(d$x, d$y, secondary = "none")), "ARBITRARY")
  expect_identical(nobs(f), 30L)
  expect_equal(efficiency(f, "cross"), f$eff)
  m <- multipliers(f)
  expect_identical(dim(m), c(30L, 4L))
  expect_true(all(m >= -1e-9))
})

test_that("a DMU with no usable appraisal is NA, not NaN, and says so", {
  # Every input zero means v'x is zero whatever v is, so the cross-efficiency
  # ratio has no denominator and every rater's appraisal of this DMU is
  # missing. That used to surface as eff = NaN and spread = -Inf, explained
  # only by base R's "no non-missing arguments to max" -- which tells the
  # reader nothing they can act on.
  set.seed(3)
  xr <- cbind(runif(12, 1, 3), runif(12, 1, 3))
  yr <- cbind(runif(12, 1, 3))
  xe <- rbind(c(2, 2), c(0, 0))
  ye <- rbind(2, 1)

  expect_warning(
    f <- dea_cross(xe, ye,
      xref = xr, yref = yr, rts = "crs",
      secondary = "benevolent"
    ),
    "NO usable appraisal"
  )
  expect_true(is.na(f$eff[2]))
  expect_true(is.na(f$spread[2]))
  expect_false(is.nan(f$eff[2])) # NA, and specifically not NaN
  expect_true(is.finite(f$eff[1])) # the ordinary DMU is untouched
  expect_true(is.finite(f$spread[1]))
})

test_that("ordinary cross-efficiency is unchanged by the NA handling", {
  # The guard must not perturb the normal path: every DMU is appraised by the
  # whole panel, so no warning and no missing entries.
  s <- dea_sim(20, p = 2, q = 1, seed = 4)
  expect_silent(f <- dea_cross(s$x, s$y, rts = "crs", secondary = "benevolent"))
  expect_false(any(is.na(f$eff)))
  expect_true(all(is.finite(f$spread)))
  # The mean over a full column is exactly colMeans, which is what the old
  # code computed and what the new code must still compute.
  expect_equal(unname(f$eff), unname(colMeans(f$cross_matrix)),
    tolerance = 1e-12
  )
})

test_that("the secondary program recovers raters the reused solver loses", {
  # The Doyle-Green program always has a solution, so a lost rater is a solver
  # failure. Two of the four found in a 5600-design sweep (2026-11-03): a FALSE
  # status 2 on an efficient rater, and a status 5 that a fresh object alone
  # does not fix and the scaling stage does. Both used to leave an NA row.
  for (cs in list(c(31373, 200, 154), c(30065, 600, 39))) {
    d <- dea_sim(cs[2], p = 3, q = 2, returns = 0.6, seed = cs[1])
    f <- expect_silent(dea_cross(d$x, d$y, secondary = "benevolent"))
    expect_true(all(stats::complete.cases(f$v)), info = cs[1])
    expect_true(all(is.finite(f$cross_matrix[cs[3], ])), info = cs[1])
    # The recovered weights satisfy the program they came from: the rater's
    # own score is held at theta, and nobody scores above 1 at them.
    expect_equal(f$cross_matrix[cs[3], cs[3]], f$own[[cs[3]]], tolerance = 1e-7)
    expect_lte(max(f$cross_matrix[cs[3], ]), 1 + 1e-7)
  }
})

test_that("the weight check reads a broken row as the score it gives", {
  # Rater 1's weights put nothing on input 1 and value DMU 3 at v'x = 1e-7.
  # DMU 3's row is broken by 2e-8 in absolute terms, under the 1e-6 the check
  # allows, but its score at these weights is 1.2e-7 / 1e-7 = 1.2. The check
  # measured rows only in absolute terms until 2026-12-22; a 1.215 score came
  # through it on the R 4.0.0 CI cell.
  Xs <- rbind(c(1, 1), c(1, 1), c(1, 1e-7))
  Ys <- cbind(c(1, 1, 1.2e-7))
  w <- c(0, 1, 1)
  v <- .cross_violation(w, 1L, Xs, Ys, colSums(Xs), c(1, 1, 1), 2L)
  expect_equal(v, 0.2, tolerance = 1e-6)
  expect_gt(v, .CROSS_WEIGHT_TOL)
  # Sound weights still pass: the same rater with DMU 3 scoring exactly 1.
  Ys[3, 1] <- 1e-7
  expect_lte(
    .cross_violation(w, 1L, Xs, Ys, colSums(Xs), c(1, 1, 1), 2L),
    .CROSS_WEIGHT_TOL
  )
})

test_that("a rater lost after every retry is reported as a solver failure", {
  # Unreachable on real data once the retry is in, so forced: every secondary
  # solve fails numerically. The warning must name it as a solver failure, not
  # leave it to the generic "fewer raters" message.
  d <- toy(12, 2, 1, 41)
  real_retry <- .lp_solve_retry
  local_mocked_bindings(.lp_solve_retry = function(lp, fresh, final,
                                                   accept = NULL) {
    r <- real_retry(lp, fresh, final, accept)
    r$status <- 5L
    r
  })
  w <- character()
  f <- withCallingHandlers(dea_cross(d$x, d$y, secondary = "aggressive"),
    warning = function(cond) {
      w <<- c(w, conditionMessage(cond))
      invokeRestart("muffleWarning")
    }
  )
  expect_true(any(grepl("lost their aggressive weights", w)))
  expect_true(any(grepl("status 5", w)))
  expect_true(all(is.na(f$v)))
})

test_that("an 'optimal' secondary solve breaking its constraints is not used", {
  # Seen only on the R 4.0.0 CI cell: status 0 with weights that scored a DMU
  # 1.215. Forced here by making the first violation check report a broken
  # answer. The ladder must move on and return the same weights a clean solve
  # gives, not the rejected ones.
  d <- toy(15, 2, 1, 7)
  clean <- dea_cross(d$x, d$y, secondary = "benevolent")
  real_viol <- .lp_violation
  calls <- 0L
  local_mocked_bindings(.lp_violation = function(lp) {
    calls <<- calls + 1L
    if (calls == 1L) 1e-3 else real_viol(lp)
  })
  f <- expect_silent(dea_cross(d$x, d$y, secondary = "benevolent"))
  expect_gt(calls, nrow(d$x)) # one extra check for the rejected solve
  expect_equal(f$cross_matrix, clean$cross_matrix, tolerance = 1e-9)
  expect_lte(max(f$cross_matrix, na.rm = TRUE), 1 + 1e-9)
})

test_that("a secondary solve no rung can make feasible is a solver failure", {
  # Every answer fails the check: the rater is lost and named as a numerical
  # failure, never kept with weights that break the program.
  d <- toy(12, 2, 1, 41)
  local_mocked_bindings(.lp_violation = function(lp) 1)
  w <- character()
  f <- withCallingHandlers(dea_cross(d$x, d$y, secondary = "benevolent"),
    warning = function(cond) {
      w <<- c(w, conditionMessage(cond))
      invokeRestart("muffleWarning")
    }
  )
  expect_true(any(grepl("status 5", w)))
  expect_true(all(is.na(f$v)))
})

test_that(paste0(
  "a solve whose weights break the program is caught even when its rows look ",
  "fine"
), {
  # The check above read the row activities lpSolve reports, and the R 4.0.0
  # cell went on producing the 1.215 with it in place. So the rows are also
  # recomputed from the weights. Forced here: the solver's rows are left alone
  # and only the first weights it hands back are inflated, so every output
  # weight is half as large again -- the shape of the CI failure.
  d <- toy(15, 2, 1, 7)
  clean <- dea_cross(d$x, d$y, secondary = "benevolent")
  real_get <- lpSolveAPI::get.variables
  # Only the secondary program has 2 + n rows; the first fit's multiplier
  # program, which also reads weights, is left alone.
  hit <- 0L
  local_mocked_bindings(get.variables = function(lprec) {
    w <- real_get(lprec)
    if (hit == 0L && dim(lprec)[1] == nrow(d$x) + 2L) {
      hit <<- 1L # nolint: assignment_linter. The mock records a call.
      w[-(1:2)] <- 1.5 * w[-(1:2)]
    }
    w
  }, .package = "lpSolveAPI")
  f <- expect_silent(dea_cross(d$x, d$y, secondary = "benevolent"))
  expect_identical(hit, 1L)
  expect_equal(f$cross_matrix, clean$cross_matrix, tolerance = 1e-9)
  expect_lte(max(f$cross_matrix, na.rm = TRUE), 1 + 1e-9)
})

test_that(paste0(
  ".cross_violation() measures the secondary program's rows from the ",
  "weights"
), {
  d <- toy(12, 2, 1, 41)
  f <- dea_cross(d$x, d$y, secondary = "benevolent")
  sc <- .dea_scale(d$x, d$y, TRUE)
  sumx <- colSums(sc$X)
  w_of <- function(dd) c(f$v[dd, ] * sc$sx, f$u[dd, ] * sc$sy)
  for (dd in seq_len(nrow(d$x))) {
    expect_lt(.cross_violation(w_of(dd), dd, sc$X, sc$Y, sumx, f$own, 2L), 1e-8)
  }
  # Scale the output weight up until the best-placed DMU scores 1.2 at them:
  # the technology row it breaks bounds what the check reports from below.
  w <- w_of(1)
  vx <- drop(sc$X %*% w[1:2])
  w[3] <- w[3] * 1.2 / max(drop(sc$Y %*% w[3]) / vx)
  tech <- drop(sc$Y %*% w[3]) - vx
  expect_equal(max(drop(sc$Y %*% w[3]) / vx), 1.2)
  expect_gte(.cross_violation(w, 1L, sc$X, sc$Y, sumx, f$own, 2L), max(tech))
  expect_gt(max(tech), 0.1 * min(vx))
  expect_identical(.cross_violation(
    c(NA, 1, 1), 1L, sc$X, sc$Y, sumx, f$own,
    2L
  ), Inf)
})
