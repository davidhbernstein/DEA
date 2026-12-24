# ---------------------------------------------------------------------------
# test-status.R -- unsolved DMUs must say they are unsolved.
#
# Three defects, all the same shape: a DMU that could not be scored came back
# as NA while `status` reported 0 ("optimal") and nothing warned, so a failure
# was indistinguishable from an answer through the documented field meant to
# tell them apart. Two were found in the radial LP path; the third, in free
# disposal, was reported by GitHub Copilot on issue #1 and confirmed here.
#
# The first two were found while measuring whether the reference set could be
# thinned of provably redundant DMUs (see
# ../../../horserace/screen_experiment.R). That optimisation is NOT in the
# package; these bugs, which had nothing to do with it, are:
#
#   * `.dea_radial()` never read stage two's solver status, so a failed slack
#     program returned NA slacks while `status` still reported 0;
#   * `dea()` never called `.dea_report_unsolved()` at all -- alone among the
#     entry points -- so nothing warned.
#
#   * `.dea_fdh()` returned `integer(n)` as its status vector -- 0 for every
#     DMU including the ones with no dominating peer.
#
# The first two together hid 56 of 1200 DMUs failing numerically on a
# variable-returns fit. The cause is not tolerances: it is basis state carried
# between DMUs on the reused lpSolveAPI object, and a fresh object fixes every
# one of them.
# ---------------------------------------------------------------------------

test_that("a large variable-returns fit leaves no DMU unsolved", {
  # Regression test for the basis-carryover failure. Before the retry in
  # `.dea_radial()` this design produced 56 numerically failed DMUs, and
  # before the status fix it produced them silently: status 0, no warning,
  # NA slacks, and `efficient` quietly NA.
  s <- dea_sim(1200, p = 2, q = 2, returns = 0.8, seed = 99)
  expect_silent(fit <- dea(s$x, s$y, rts = "vrs", orientation = "in"))
  expect_true(all(fit$status %in% c(0L, 1L)))
  expect_false(any(is.na(fit$slack_x)))
  expect_false(any(is.na(fit$slack_y)))
  expect_false(any(is.na(fit$efficient)))
  expect_false(any(is.na(fit$eff)))
})

test_that("dea() reports unsolved DMUs instead of going quiet", {
  # The wiring, checked directly: constructing a genuine solver failure on
  # demand is not reliable, but the reporter must be reachable from dea() and
  # must fire on the statuses that matter.
  expect_warning(
    .dea_report_unsolved(c(0L, 0L, 5L), 3L, TRUE, "dea"),
    "FAILED NUMERICALLY"
  )
  expect_warning(
    .dea_report_unsolved(c(0L, 2L), 2L, TRUE, "dea"),
    "INFEASIBLE"
  )
  expect_silent(.dea_report_unsolved(c(0L, 1L, 0L), 3L, TRUE, "dea"))
})

test_that("super-efficiency infeasibility stays silent, as documented", {
  # Under super-efficiency an infeasible program is the expected result, not a
  # fault, so it must not start warning now that dea() reports at all. The NA
  # is the signal there.
  s <- dea_sim(200, p = 2, q = 2, returns = 0.8, seed = 99)
  expect_silent(fit <- dea(s$x, s$y,
    rts = "vrs", orientation = "in",
    super = TRUE, slack = FALSE, peers = FALSE
  ))
  expect_true(any(is.na(fit$eff)))
})

test_that("free disposal reports an undominated DMU as infeasible", {
  # Copilot, issue #1. Confirmed against the LP paths on identical data: both
  # `rts = "vrs"` and dea_sbm() returned status 2 and warned, while
  # `rts = "fdh"` returned NA with status 0 and said nothing.
  #
  # Input-oriented FDH needs a reference DMU whose outputs weakly dominate the
  # evaluated DMU's. Here the second evaluated DMU's outputs exceed every
  # reference DMU's, so nothing dominates it and the score does not exist.
  # One input, one output, and enough reference DMUs that the n < 3(p+q)
  # dimensionality warning does not fire -- the assertions below are about
  # infeasibility and should not have to filter another warning out.
  xr <- matrix(seq_len(8), ncol = 1)
  yr <- matrix(seq_len(8), ncol = 1)
  x <- matrix(c(2, 5), ncol = 1)
  y <- matrix(c(2, 99), ncol = 1)

  expect_warning(
    fit <- dea(x, y,
      rts = "fdh", orientation = "in",
      xref = xr, yref = yr
    ),
    "INFEASIBLE"
  )
  expect_true(is.na(fit$eff[2]))
  expect_identical(fit$status, c(0L, 2L))
  expect_true(is.na(fit$sum_lambda[2]))

  # The same data through the LP path, which has always been right. FDH must
  # agree with it about WHICH DMU failed and what to call the failure.
  expect_warning(lp <- dea(x, y,
    rts = "vrs", orientation = "in",
    xref = xr, yref = yr
  ), "INFEASIBLE")
  expect_identical(fit$status, lp$status)

  # And the wording is specialised: free disposal needs one dominating DMU,
  # not a combination of them.
  expect_warning(
    dea(x, y, rts = "fdh", orientation = "in", xref = xr, yref = yr),
    "a single reference DMU"
  )
})

test_that("a self-referenced free-disposal fit never reports infeasible", {
  # The fix must not start warning on ordinary use. It cannot: every DMU
  # dominates itself, so a self-referenced FDH fit has a peer for every unit
  # and the new status can only fire against an external reference set.
  s <- dea_sim(200, p = 2, q = 2, returns = 0.8, seed = 5)
  for (ori in c("in", "out")) {
    expect_silent(fit <- dea(s$x, s$y, rts = "fdh", orientation = ori))
    expect_true(all(fit$status == 0L), info = ori)
    expect_false(any(is.na(fit$eff)), info = ori)
  }
})

# ---------------------------------------------------------------------------
# The fourth of the same shape, found while checking complementary slackness:
# the MULTIPLIER sweep had neither the retry nor the reporting. A dual that
# failed returned NA weights while `status` -- which describes the envelopment
# program -- went on saying 0. Only super-efficiency fits were affected;
# ordinary fits show no dual failures even at n = 800.
# ---------------------------------------------------------------------------

test_that(paste0(
  "a reused LP object no longer loses multipliers under ",
  "super-efficiency"
), {
  # Four DMUs here returned lpSolve status 2 on the reused object and solved
  # to optimality on a fresh one. Infeasibility is a contradiction for this
  # program: the envelopment program is feasible and bounded for every DMU
  # under crs, so strong duality makes its dual feasible and bounded too.
  d <- dea_sim(40, p = 2, q = 2, returns = 0.9, seed = 5)
  for (ori in c("in", "out")) {
    f <- suppressWarnings(dea(d$x, d$y,
      rts = "crs", orientation = ori,
      super = TRUE, slack = FALSE, multipliers = TRUE
    ))
    expect_true(all(f$status == 0L), info = ori)
    expect_true(all(f$mult_status %in% c(0L, 1L)), info = ori)
    expect_false(any(is.na(f$v)), info = ori)
    expect_false(any(is.na(f$u)), info = ori)
  }
})

test_that(paste0(
  "every surviving dual failure pairs with an infeasible envelopment ",
  "program"
), {
  # Under vrs some duals still do not solve, and that is the DOCUMENTED
  # super-efficiency case rather than a fault: the envelopment program is
  # infeasible, the score is NA, and the dual has no bounded optimum. What
  # must not happen is a dual failing where the envelopment program solved.
  d <- dea_sim(40, p = 2, q = 2, returns = 0.9, seed = 5)
  for (ori in c("in", "out")) {
    f <- suppressWarnings(dea(d$x, d$y,
      rts = "vrs", orientation = ori,
      super = TRUE, slack = FALSE, multipliers = TRUE
    ))
    bad <- !f$mult_status %in% c(0L, 1L)
    expect_true(all(f$status[bad] == 2L), info = ori)
  }
  # And that documented case must stay silent -- warning about it would be
  # noise about an answer the user has already been given as NA.
  expect_silent(dea(d$x, d$y,
    rts = "crs", super = TRUE, slack = FALSE,
    multipliers = TRUE
  ))
})

test_that(paste0(
  "the multiplier reporter warns on a dual failure the duality theorem ",
  "forbids"
), {
  # Driven directly, because a solver inconsistency cannot be produced on
  # demand from data. status 2 on the dual where the envelopment program
  # solved (0) contradicts strong duality and must be reported, under
  # super-efficiency as much as without it.
  rep <- DEA:::.dea_report_mult_unsolved
  expect_warning(rep(c(0L, 2L), c(0L, 0L), 2L, super = FALSE), "NA MULTIPLIERS")
  expect_warning(rep(c(0L, 2L), c(0L, 0L), 2L, super = TRUE), "NA MULTIPLIERS")
  # The documented pairing is masked only under super-efficiency, where it is
  # the expected result; without it, the same pairing is still a fault.
  expect_silent(rep(c(0L, 3L), c(0L, 2L), 2L, super = TRUE))
  expect_warning(rep(c(0L, 3L), c(0L, 2L), 2L, super = FALSE), "NA MULTIPLIERS")
  # Whatever the solver calls the unbounded dual, the pairing is what counts.
  expect_silent(rep(c(0L, 5L), c(0L, 2L), 2L, super = TRUE))
  expect_silent(rep(c(0L, 1L), c(0L, 0L), 2L, super = FALSE))
})

# ---------------------------------------------------------------------------
# The fifth of the same shape: dea_ddf() recorded `status` and reported
# nothing, so a failed program returned beta = NA in silence. Found by
# auditing every solve site for the three things the earlier four were missing
# -- status recorded, retried on a fresh program, and reported.
# ---------------------------------------------------------------------------

test_that("dea_ddf() reports an unsolved DMU instead of returning NA quietly", {
  # direction = "in" holds g_y at zero, so outputs cannot expand: a DMU whose
  # output exceeds everything the reference set can produce has no feasible
  # point. Reachable from ordinary code, not a contrived program.
  r <- dea_sim(30, p = 1, q = 1, seed = 2)
  xe <- matrix(c(1.5, 1.5), ncol = 1)
  ye <- matrix(c(0.5, max(r$y) * 3), ncol = 1)

  expect_warning(
    f <- dea_ddf(xe, ye,
      direction = "in", rts = "vrs",
      xref = r$x, yref = r$y
    ),
    "INFEASIBLE"
  )
  expect_identical(f$status, c(0L, 2L))
  expect_true(is.na(f$beta[2]))

  # The contrast that made it a bug rather than a choice: dea() warns on the
  # same data, and beta = 1 - theta ties the two answers together.
  expect_warning(g <- dea(xe, ye,
    rts = "vrs", orientation = "in",
    xref = r$x, yref = r$y
  ), "INFEASIBLE")
  expect_identical(g$status, f$status)
  expect_equal(unname(f$beta[1]), 1 - unname(g$eff[1]), tolerance = 1e-9)
})

# ---------------------------------------------------------------------------
# The retry guard itself. Every sweep reuses one linear program and rewrites
# only the evaluated DMU's part of it, and lpSolveAPI carries basis state on
# that object; .lp_solve_retry() rebuilds once when a solve gives up for a
# reason that is not an answer about the data.
#
# The logic is tested directly rather than only through a sweep, because the
# branch is rare by construction: a guard whose first real execution is the
# day it matters has never been run.
# ---------------------------------------------------------------------------

# Three one-variable programs with known, deterministic statuses: 0, 2 and 3.
tiny_lp <- function(kind) {
  lp <- lpSolveAPI::make.lp(1L, 1L)
  lpSolveAPI::lp.control(lp,
    sense = if (kind == "unbounded") "max" else "min",
    verbose = "neutral"
  )
  lpSolveAPI::set.column(lp, 1L, 1, 1L)
  lpSolveAPI::set.objfn(lp, 1)
  lpSolveAPI::set.constr.type(lp, ">=", 1L)
  if (kind == "unbounded") {
    lpSolveAPI::set.rhs(lp, 1, 1L)
    lpSolveAPI::set.bounds(lp, lower = 0, upper = DEA:::.LP_INF, columns = 1L)
  } else if (kind == "infeasible") {
    lpSolveAPI::set.rhs(lp, 5, 1L)
    lpSolveAPI::set.bounds(lp, lower = 0, upper = 1, columns = 1L)
  } else {
    lpSolveAPI::set.rhs(lp, 2, 1L)
    lpSolveAPI::set.bounds(lp, lower = 0, upper = 10, columns = 1L)
  }
  lp
}

test_that("the retry rebuilds only when the status is not an answer", {
  retry <- DEA:::.lp_solve_retry
  # Confirm the fixtures really do produce the statuses the test relies on.
  expect_identical(solve(tiny_lp("ok")), 0L)
  expect_identical(solve(tiny_lp("infeasible")), 2L)
  expect_identical(solve(tiny_lp("unbounded")), 3L)

  # A solved program is not rebuilt.
  calls <- 0L
  fresh <- function() {
    calls <<- calls + 1L
    tiny_lp("ok")
  }
  r <- retry(tiny_lp("ok"), fresh)
  expect_identical(r$status, 0L)
  expect_identical(calls, 0L)

  # Nor is an INFEASIBLE one, by default: that is a statement about the data,
  # and re-solving cannot change it. This is the case the guard must not
  # touch -- under super-efficiency it is the expected result.
  calls <- 0L
  r <- retry(tiny_lp("infeasible"), fresh)
  expect_identical(r$status, 2L)
  expect_identical(calls, 0L)

  # Anything else is rebuilt once, and the CALLER GETS THE FRESH PROGRAM --
  # reading results off the original would report the failed solve's state.
  calls <- 0L
  r <- retry(tiny_lp("unbounded"), fresh)
  expect_identical(r$status, 0L) # the rebuilt one solves
  expect_identical(calls, 1L)
  expect_equal(lpSolveAPI::get.objective(r$lp), 2)

  # `final` is what lets the multiplier program invert the rule: there an
  # infeasible dual contradicts strong duality and IS retried, while an
  # unbounded dual is the answer and is not.
  calls <- 0L
  r <- retry(tiny_lp("infeasible"), fresh, final = c(0L, 1L, 3L))
  expect_identical(calls, 1L)
  expect_identical(r$status, 0L)
  calls <- 0L
  r <- retry(tiny_lp("unbounded"), fresh, final = c(0L, 1L, 3L))
  expect_identical(calls, 0L)
  expect_identical(r$status, 3L)
})

test_that("the oriented slacks-based measure recovers a DMU the reuse loses", {
  # n = 150, seed 12: DMU 108 gives lpSolve status 5 on the reused program.
  # Verified as recoverable AND correct -- solved independently under four
  # lpSolve scaling modes (none/geometric/curtisreid/extreme) rho is exactly
  # 1 in all four, and the package now reports exactly 1.
  s <- dea_sim(150, p = 3, q = 2, returns = 0.85, seed = 12)

  # First, the failure is real: replicate the pre-fix sweep, which reuses one
  # program and never rebuilds. If this stops failing the regression test
  # below has quietly stopped testing anything.
  sc <- DEA:::.dea_scale(s$x, s$y, TRUE)
  X <- sc$X
  Y <- sc$Y
  n <- 150L
  p <- 3L
  q <- 2L
  lp <- DEA:::.lp_slack_build(X, Y, "vrs")$lp
  st <- integer(n)
  for (o in seq_len(n)) {
    xo <- pmax(X[o, ], DEA:::.DEA_CONSTANTS$MIN_POS)
    ob <- numeric(n + p + q)
    ob[n + seq_len(p)] <- 1 / (p * xo)
    lpSolveAPI::set.objfn(lp, ob)
    lpSolveAPI::set.rhs(lp, c(X[o, ], Y[o, ]), seq_len(p + q))
    st[o] <- solve(lp)
  }
  expect_identical(which(!st %in% c(0L, 1L)), 108L)

  # With the guard the DMU is solved, not lost, and silently so.
  expect_silent(f <- dea_sbm(s$x, s$y, rts = "vrs", orientation = "in"))
  expect_true(all(f$status %in% c(0L, 1L)))
  expect_false(any(is.na(f$eff)))
  expect_equal(unname(f$eff[108]), 1, tolerance = 1e-9)
})

# ---------------------------------------------------------------------------
# A fresh program that fails just as reliably as the reused one.
#
# The retry guard was built for basis-state carryover: an lpSolveAPI object
# reused across DMUs inherits a factorisation that some right-hand sides cannot
# be solved from, and a fresh object fixes it.  This is a DIFFERENT class.  A
# freshly built program fails here five times out of five, so rebuilding cannot
# help; changing the scaling mode solves it immediately.  The two remedies are
# complementary -- rebuilding fixed all 56 of the observed carryover failures
# and scaling fixed at most a quarter, while here rebuilding fixes none and
# scaling fixes all.
#
# Every case found is a DMU that NO other DMU weakly dominates in all inputs,
# evaluated output-oriented under variable returns.  The feasible set is then a
# sliver around the single vertex lambda = e_o, which is as degenerate as this
# program gets.
#
# The answer is not guessed.  For each case the dual is feasible with objective
# 1, so phi <= 1 by weak duality, while lambda = e_o is primal-feasible, so
# phi >= 1.  Hence phi = 1 exactly, and the test asserts the recovered value
# against the dual rather than against a number recorded by hand.
# ---------------------------------------------------------------------------

fresh_fail_cases <- list(
  # The one that matters most: the DEFAULT Cobb-Douglas design, no new geometry
  # needed. Found at a rate of 1 fit in 480 on a p = 3 sweep.
  list(seed = 53456, n = 400, p = 3, shape = "cobb", par = NULL, dmu = 64),
  list(seed = 12521, n = 400, p = 3, shape = "ces", par = 0.5, dmu = 62),
  list(seed = 12521, n = 400, p = 3, shape = "ces", par = 1, dmu = 62),
  list(seed = 12521, n = 400, p = 3, shape = "facet", par = 2, dmu = 62),
  list(seed = 4041, n = 400, p = 2, shape = "facet", par = 2, dmu = 346)
)

test_that("a fresh-object solver failure is recovered by rescaling", {
  for (cs in fresh_fail_cases) {
    lab <- paste0("seed ", cs$seed, " ", cs$shape, " DMU ", cs$dmu)
    s <- dea_sim(cs$n,
      p = cs$p, q = 1, returns = 1, frontier = cs$shape,
      frontier_par = cs$par, seed = cs$seed
    )
    # No warning: the DMU is not lost, so nothing is reported unsolved.
    fit <- expect_silent(dea(s$x, s$y,
      rts = "vrs", orientation = "out",
      slack = FALSE, peers = FALSE, multipliers = TRUE
    ))
    expect_equal(fit$status[cs$dmu], 0L, info = lab)
    expect_false(is.na(fit$eff[cs$dmu]))
    # Strong duality is the check, not a recorded constant.
    dual <- unname(sum(fit$v[cs$dmu, ] * s$x[cs$dmu, ]) -
      if (is.null(fit$u0)) 0 else fit$u0[cs$dmu])
    expect_equal(unname(fit$eff[cs$dmu]), dual, tolerance = 1e-7, info = lab)
    # The structural signature: nothing else is weakly below it in every input.
    expect_equal(sum(apply(sweep(s$x, 2L, s$x[cs$dmu, ], "<="), 1L, all)), 1L,
      info = lab
    )
  }
})

test_that("the rescale stage is what recovers it, not the rebuild", {
  # Without this test the previous one would still pass if some unrelated
  # change happened to make the program solvable, and the escalation could be
  # deleted unnoticed. So: show stage two genuinely fails and stage three
  # genuinely succeeds, on the same program.
  cs <- fresh_fail_cases[[1]]
  s <- dea_sim(cs$n, p = cs$p, q = 1, returns = 1, seed = cs$seed)
  sc <- .dea_scale(s$x, s$y, TRUE)
  Xs <- sweep(s$x, 2L, sc$sx, "/")
  Ys <- sweep(s$y, 2L, sc$sy, "/")
  at <- function(mode) {
    B <- .lp_radial_build(sc$X, sc$Y, "vrs", "out")
    if (!is.null(mode)) invisible(lpSolveAPI::lp.control(B$lp, scaling = mode))
    .lp_radial_at(B, Xs, Ys, cs$dmu, exclude = NULL)
  }
  # Stage two: a brand-new object, repeatedly. Status 5 every time.
  for (i in 1:3) expect_equal(at(NULL)$status, 5L)
  # Stage three: the first fallback setting. The order in LP_FALLBACK is
  # "range" then "mean" because "range" recovered all five cases and "mean"
  # four, so the head of that list must be the one that works here.
  first <- .DEA_CONSTANTS$LP_FALLBACK[[1]]$scaling
  expect_equal(at(first)$status, 0L)
  expect_equal(at(first)$eff, 1, tolerance = 1e-9)
  # And the whole escalation, driven through the helper the sweep uses.
  B <- .lp_radial_build(sc$X, sc$Y, "vrs", "out")
  r <- .lp_radial_solve(B, sc$X, sc$Y, "vrs", "out", Xs, Ys, cs$dmu, NULL)
  expect_equal(r$status, 0L)
  expect_equal(r$eff, 1, tolerance = 1e-9)
})

test_that("a self-referenced radial fit never reports infeasible", {
  # lambda = e_o with a score of 1 is feasible for every self-referenced,
  # non-super program, so status 2 there is a SOLVER failure, not an answer.
  # Found 2026-11-02 by horserace/rts_subsample_experiment.R: on this design
  # the reused object called DMU 130 infeasible, and dea_rts_test() stopped.
  # A fresh object solves it; the dual agrees on 1.
  sm <- dea_sim(200, p = 2, q = 1, returns = 0.6, seed = 9958)
  f <- expect_silent(dea(sm$x, sm$y, rts = "vrs", orientation = "out"))
  expect_true(all(is.finite(f$eff)))
  expect_true(all(f$status == 0L))
  expect_equal(f$eff[[130]], 1, tolerance = 1e-9)
  m <- dea(sm$x, sm$y, rts = "vrs", orientation = "out", multipliers = TRUE)
  expect_equal(m$eff[130], f$eff[130], tolerance = 1e-9)

  # And super-efficiency, where infeasibility IS the answer, is left alone:
  # still NA and still silent.
  s <- dea(sm$x, sm$y, rts = "vrs", orientation = "out", super = TRUE)
  expect_true(any(s$status == 2L))
})

test_that("every sweep treats status 2 as final only where it is an answer", {
  # The false infeasible above is too rare to reproduce in every model (rarer
  # than one fit in 3000 -- horserace/false_infeasible_sweep.R), so this checks
  # the WIRING: which statuses each sweep hands the retry as final, on a
  # self-referenced fit and against an external reference set.
  expect_identical(.lp_final(1, 1, 1, 1), c(0L, 1L))
  expect_identical(.lp_final(1, 1, 1, 1, super = TRUE), c(0L, 1L, 2L))
  expect_identical(.lp_final(1, 1, 2, 1), c(0L, 1L, 2L))

  seen <- list()
  real_retry <- .lp_solve_retry
  real_radial <- .lp_radial_solve
  local_mocked_bindings(
    .lp_solve_retry = function(lp, fresh, final = c(0L, 1L, 2L)) {
      seen[[length(seen) + 1L]] <<- final
      real_retry(lp, fresh, final)
    },
    .lp_radial_solve = function(..., final = c(0L, 1L, 2L)) {
      seen[[length(seen) + 1L]] <<- final
      real_radial(..., final = final)
    }
  )
  finals <- function(expr) {
    seen <<- list()
    force(expr)
    unique(seen)
  }

  d <- toy(15, 2, 1, 31)
  xr <- d$x[1:10, , drop = FALSE]
  yr <- d$y[1:10, , drop = FALSE]
  fits <- list(
    radial  = function(...) dea(d$x, d$y, orientation = "out", ...),
    sbm     = function(...) dea_sbm(d$x, d$y, ...),
    sbm_in  = function(...) dea_sbm(d$x, d$y, orientation = "in", ...),
    ddf     = function(...) dea_ddf(d$x, d$y, ...),
    add     = function(...) dea_add(d$x, d$y, ...),
    cost    = function(...) dea_cost(d$x, d$y, w = c(1, 2), ...),
    revenue = function(...) dea_revenue(d$x, d$y, r = 1, ...)
  )
  for (nm in names(fits)) {
    expect_identical(finals(suppressWarnings(fits[[nm]]())), list(c(0L, 1L)),
      info = paste(nm, "self-referenced")
    )
    expect_identical(finals(suppressWarnings(fits[[nm]](xref = xr, yref = yr))),
      list(c(0L, 1L, 2L)),
      info = paste(nm, "external xref")
    )
  }
  # Super-efficiency removes the DMU from its own reference set, so there 2 is
  # the expected answer and must stay final.
  expect_identical(
    finals(suppressWarnings(dea(d$x, d$y, super = TRUE))),
    list(c(0L, 1L, 2L))
  )
  # Profit has only the returns-to-scale row, so it is feasible for ANY
  # reference set. Its technical half is a dea_ddf() against the same external
  # set, which rightly keeps 2 final -- so both appear, profit's first.
  expect_identical(
    finals(suppressWarnings(
      dea_profit(d$x, d$y, w = c(1, 2), r = 1, xref = xr, yref = yr)
    )),
    list(c(0L, 1L), c(0L, 1L, 2L))
  )
  # Weak disposability is always self-referenced.
  bad <- d$y * 0.5 + 0.1
  expect_identical(
    finals(suppressWarnings(dea_weak(d$x, d$y, bad = bad))),
    list(c(0L, 1L))
  )
})

test_that("the primal simplex recovers what no scaling mode does", {
  # Found 2026-11-04. Four output-oriented vrs DMUs, each undominated in every
  # input, failed the whole reused -> fresh -> range -> mean ladder with
  # status 5. Seed 51387 is one that every scaling mode fails; the primal
  # simplex, the last rung of LP_FALLBACK, solves it. The answer must be 1:
  # lambda = e_o makes phi >= 1, and the dual is feasible at 1.
  s <- dea_sim(50, p = 2, q = 1, returns = 0.9, seed = 51387)
  sc <- .dea_scale(s$x, s$y, TRUE)
  at <- function(opt) {
    B <- .lp_radial_build(sc$X, sc$Y, "vrs", "out")
    .lp_control(B$lp, opt)
    .lp_radial_at(B, sc$X, sc$Y, 40L, exclude = NULL)
  }
  for (opt in .DEA_CONSTANTS$LP_FALLBACK[1:2]) expect_equal(at(opt)$status, 5L)
  expect_equal(at(NULL)$status, 5L)
  expect_identical(
    .DEA_CONSTANTS$LP_FALLBACK[[3]]$simplextype,
    c("primal", "primal")
  )
  expect_equal(at(.DEA_CONSTANTS$LP_FALLBACK[[3]])$status, 0L)

  f <- expect_silent(dea(s$x, s$y, rts = "vrs", orientation = "out"))
  expect_equal(f$eff[[40]], 1, tolerance = 1e-9)
  expect_true(all(f$status == 0L))

  # The dual of seed 41404's failing DMU needed the same rung, and the
  # multiplier ladder did not have it.
  s2 <- dea_sim(50, p = 2, q = 1, returns = 1, seed = 41404)
  m <- expect_silent(dea(s2$x, s2$y,
    rts = "vrs", orientation = "out",
    multipliers = TRUE
  ))
  expect_true(all(m$status == 0L))
  expect_equal(m$eff[[28]], 1, tolerance = 1e-9)
})

# Regression tests for bugs fixed before 1.1.0 went to CRAN. See NEWS.md,
# "Reliability".

test_that("unbounded programs are not reported as numerical failures", {
  msgs <- character()
  f <- withCallingHandlers(
    dea(cbind(2), cbind(0),
      orientation = "out",
      xref = cbind(c(1, 2, 3)), yref = cbind(c(1, 2, 3))
    ),
    warning = function(w) {
      msgs <<- c(msgs, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_true(any(grepl("UNBOUNDED", msgs)))
  expect_false(any(grepl("FAILED NUMERICALLY", msgs)))
  expect_true(is.na(f$eff))
})

test_that("a slack solution that misses its own rows is retried, not kept", {
  # On data spanning many orders of magnitude lpSolve can return status 0 with
  # lambda and slacks that do not satisfy X'lambda + s = x. The first solve
  # here is made to do that; the retry's answer must be the one reported.
  d <- toy(12, 2, 1, 5)
  good <- dea(d$x, d$y, rts = "vrs")
  real_at <- .lp_slack_at
  calls <- 0L
  local_mocked_bindings(.lp_slack_at = function(S, xo, yo, exclude = NULL) {
    calls <<- calls + 1L
    z <- real_at(S, xo, yo, exclude)
    if (calls == 1L && z$status == 0L) z$sx <- z$sx + 1
    z
  })
  f <- dea(d$x, d$y, rts = "vrs")
  expect_gt(calls, nrow(d$x))
  expect_equal(f$slack_x, good$slack_x, tolerance = 1e-8)
  expect_identical(f$status, good$status)

  # And when no attempt satisfies the rows, the DMU is reported as a
  # numerical failure (5) with NA slacks, not as slacks. A DMU that is its own
  # vertex is answered without a feasible solve, so it keeps status 0.
  local_mocked_bindings(.lp_slack_at = function(S, xo, yo, exclude = NULL) {
    z <- real_at(S, xo, yo, exclude)
    if (z$status == 0L) z$sx <- z$sx + 1
    z
  })
  g <- suppressWarnings(dea(d$x, d$y, rts = "vrs"))
  expect_true(any(g$status == 5L))
  expect_true(all(g$status %in% c(0L, 5L)))
  expect_true(all(is.na(g$slack_x[g$status == 5L, ])))
})
