# ---------------------------------------------------------------------------
# The linear-programming layer.
#
# Every model in this package is n linear programs -- one per DMU -- that
# differ from each other only in a handful of numbers.  The whole design of
# this file follows from that: the constraint matrix is built ONCE per
# (technology, orientation) and then mutated in place, because the columns
# holding the reference technology (the lambda columns) are identical for
# every DMU.  Only the evaluated DMU's own column and right-hand side change.
#
# That is where the speed comes from.  Rebuilding an n-column LP n times is
# O(n^2) work before the solver has done anything at all, and at n = 2000 that
# dominates the solve time.
#
# Row layout, shared by every builder here:
#   rows 1..p            one per input
#   rows p+1..p+q        one per output
#   row  p+q+1           the returns-to-scale row, present unless rts = "crs"
# ---------------------------------------------------------------------------

# lpSolveAPI's stand-in for infinity.  Passing Inf works but round-trips
# through a double comparison inside the C code; 1e30 is the documented value.
.LP_INF <- 1e30

# A SOLVE THAT REPORTS OPTIMAL CAN STILL BREAK ITS OWN CONSTRAINTS (B2).
# The first solve of a freshly built program is the exposed one: lpSolve
# starts it from a crash basis, and on dea_sim(200, 5, 3, seed = 7) under vrs,
# output orientation, rows in a random order (set.seed(1007); sample(200)),
# the DMU evaluated first came back with status 0, phi = 1 + 1.74e-6, and a
# solution that missed sum(lambda) = 1 by 9e-6. Solving the same object again,
# from that basis, gave phi = 1 + 1e-13, and so did evaluating the same DMU
# anywhere but first. That 1.7e-6 is above .TOL_SELF_PEER, so the DMU lost
# its vertex snap, stage two was then asked to reach phi * y, which is outside
# the technology, and dea() stopped on the NA slacks that came back.
#
# So the radial solve checks its own answer: where the row activities miss a
# right-hand side by more than .LP_VIOLATION_TOL (in the solver's, column-mean
# scaled, units; the same 1e-9 as TOL_EFF), the object is solved once more
# from where it stopped. The check is cheap (one pass over the rows) and fires
# almost only on the first DMU of a sweep, so every other score is the same
# double as before: in 960 fits (n = 100 and 200, every technology,
# orientation and p + q in the B2 grid) not one score moved.
#
# Re-solving is NOT done for the slack program. Tried on its first solve, a
# second solve of a solved slack program returned status 5 for 86 DMUs over
# 160 fits at n = 200 -- worse than the error it was meant to fix. The slack
# stage's noise is handled at its source instead; see .lp_slack_at().
.LP_VIOLATION_TOL <- 1e-9

.lp_violation <- function(lp) {
  lhs <- lpSolveAPI::get.constraints(lp)
  rhs <- lpSolveAPI::get.rhs(lp)
  ty <- lpSolveAPI::get.constr.type(lp)
  d <- lhs - rhs
  max(0, d[ty == "<="], -d[ty == ">="], abs(d[ty == "="]))
}

.lp_solve_checked <- function(lp) {
  st <- solve(lp)
  if (st %in% c(
    0L,
    1L
  ) && .lp_violation(lp) > .LP_VIOLATION_TOL) {
    st <- solve(lp)
  }
  st
}

.rts_row <- function(rts) {
  switch(rts,
    crs = NULL,
    vrs = "=",
    nirs = "<=",
    ndrs = ">=",
    fdh = "=",
    stop("`rts` must be one of \"crs\", \"vrs\", \"nirs\", \"ndrs\" or ",
      "\"fdh\"; got \"", rts, "\".",
      call. = FALSE
    )
  )
}

# ---------------------------------------------------------------------------
# Radial (Debreu-Farrell) programs.
#
# input orientation      min theta  s.t.  X'lambda <= theta x_o
#                                         Y'lambda >= y_o
# output orientation     max phi    s.t.  X'lambda <= x_o
#                                         Y'lambda >= phi y_o
#
# Variable 1 is theta (or phi); variables 2..(n+1) are lambda.
# ---------------------------------------------------------------------------
# ---------------------------------------------------------------------------
# Solve an already-aimed program, and rebuild it once if it gives up.
#
# THE FAILURE THIS GUARDS. Every sweep in this package builds ONE linear
# program per (technology, orientation) and rewrites only the evaluated DMU's
# column and right-hand side -- that is where the speed comes from. But
# lpSolveAPI carries basis and factorisation state on that object, and for
# some right-hand sides the inherited state is bad enough that the solve gives
# up with status 5. It is not a tolerance problem: of 56 failures on a
# 1200-DMU variable-returns radial fit, loosening epsel from 1e-12 to 1e-9
# fixed one, every scaling mode fixed at most a quarter and guess.basis()
# fixed one, while REBUILDING THE OBJECT fixed all 56. The state is the cause
# and a fresh object is the remedy.
#
# It is a property of the REUSE rather than of any one program, which is why
# the guard belongs here rather than being re-derived at each sweep. Observed
# so far in the radial stage-two slack program, the multiplier program, the
# additive sweep (one DMU of 1200) and the oriented slacks-based measure
# (seeds 2 and 3 at n = 900 and 1600).
#
# WHAT IS NOT RETRIED. `final` lists the statuses that are answers rather than
# failures. It defaults to infeasible-included, because for an envelopment
# program infeasibility is a statement about the data -- under
# super-efficiency it is the expected one -- and re-solving cannot change it.
# The multiplier program passes a different set: there an infeasible dual
# contradicts strong duality whenever the primal is feasible and bounded, so
# it IS retried, while an unbounded dual is the answer and is not.
#
# `fresh` must return a newly built program already aimed at the same DMU.
# Returning the lp that produced the status lets the caller read its results
# without knowing which of the two it got.
# Apply one entry of .DEA_CONSTANTS$LP_FALLBACK (a list of lp.control()
# settings) to a program; NULL leaves it alone.
.lp_control <- function(lp, opt) {
  if (length(opt)) invisible(do.call(lpSolveAPI::lp.control, c(list(lp), opt)))
  invisible(lp)
}

# `accept`, if given, is asked about every solution the solver calls optimal
# (status 0 or 1): FALSE sends it down the ladder like a status 5. lpSolve can
# report optimal for a solution that breaks its own constraints -- see
# .lp_solve_checked() above for the radial case and .cross_secondary() for the
# one that motivated this. A solution no rung can make acceptable comes back
# with status 5, so the caller reports it as the numerical failure it is.
.lp_solve_retry <- function(lp, fresh, final = c(0L, 1L, 2L), accept = NULL) {
  done <- function(st, l) {
    st %in% final &&
      (is.null(accept) || !st %in% c(0L, 1L) || isTRUE(accept(l)))
  }
  st <- solve(lp)
  if (done(st, lp)) {
    return(list(status = st, lp = lp))
  }
  lp2 <- fresh()
  st <- solve(lp2)
  if (done(st, lp2)) {
    return(list(status = st, lp = lp2))
  }
  # STAGE THREE: a fresh object with different solver settings -- the scaling
  # modes, then the primal simplex (.DEA_CONSTANTS$LP_FALLBACK). See the second
  # half of the note above -- rebuilding cannot help a program that fails
  # identically however often it is rebuilt, and for that class a change of
  # settings does. Applied to the object `fresh()` returns rather than asking
  # every builder for an argument: lpSolveAPI applies these at solve time, so
  # setting them after the program is aimed gives the same answer as setting
  # them before (checked both ways for scaling on a failing program).
  for (opt in .DEA_CONSTANTS$LP_FALLBACK) {
    lp3 <- fresh()
    .lp_control(lp3, opt)
    st <- solve(lp3)
    if (done(st, lp3)) {
      return(list(status = st, lp = lp3))
    }
  }
  if (st %in% c(0L, 1L) && !is.null(accept)) st <- 5L
  list(status = st, lp = lp3)
}

# Which statuses are ANSWERS for a sweep scoring (X, Y) against (XR, YR).
#
# Infeasible (2) is an answer about the data only when it CAN be one. When the
# evaluated set is the reference set, lambda = e_o is feasible for every
# envelopment program in this package -- radial, slacks-based, additive,
# directional, cost and revenue -- so a status 2 there is a solver failure and
# is retried like a 5. Observed once, in the radial sweep (2026-11-02,
# dea_sim(200, 2, 1, returns = 0.6, seed = 9958), DMU 130); applied to every
# sweep on the proof, not on a measurement, because the failure is rarer than
# one fit in 3000 and horserace/false_infeasible_sweep.R could not find it
# even in the radial sweep with this guard switched off. Against an external
# reference set infeasibility is real and common -- dea_subsample() loses over
# half of an efficient DMU's draws to it -- so it stays final there rather than
# paying for three rebuilds per draw.
#
# identical() rather than the front end's `self` flag, because internal
# callers (dea_rts_test(), dea_subsample(), the bootstrap) reach the sweeps
# without going through .dea_data(). The caller passes super = TRUE where the
# DMU is excluded from its own reference set, which makes 2 real again.
.lp_final <- function(X, Y, XR, YR, super = FALSE) {
  if (!super && identical(X, XR) && identical(Y, YR)) {
    c(0L, 1L)
  } else {
    c(
      0L, 1L,
      2L
    )
  }
}

# Same three stages for the second-stage slack program, which likewise aims and
# solves in one call. Stage three here is UNEXERCISED: every stage-two failure
# observed so far -- 56 of them on a 1200-DMU variable-returns fit -- was fixed
# by the rebuild alone. It is present because the failure class that needs it
# was found in the stage-one program of the same sweep, and a guard that exists
# only where the bug has already been seen is a guard against the past.
.lp_slack_solve <- function(S, XRs, YRs, rts, rhs_x, rhs_y, exclude = NULL) {
  # The rebuilds must carry the same objective mask, or a retry would answer a
  # different question from the first attempt.
  nd_x <- S$nd_x
  nd_y <- S$nd_y
  # With a column excluded, infeasibility is an answer, not a failure.
  final <- if (is.null(exclude)) c(0L, 1L) else c(0L, 1L, 2L)
  # A solve that reports success must also satisfy its own rows. On data
  # whose columns span six or more orders of magnitude, lpSolve can return
  # status 0 with lambda and slacks that miss a row by far more than its
  # tolerance (by 600% at a spread of 1e8, round 28 on #8). Such a solution
  # is treated as a failure, so it goes through the same retries, and if
  # none of them satisfies the rows it is reported as numerical failure (5)
  # rather than as slacks.
  ok <- function(z) {
    z$status %in% final &&
      (!z$status %in% c(0L, 1L) ||
        .lp_slack_rows_ok(z, XRs, YRs, rhs_x, rhs_y))
  }
  z <- .lp_slack_at(S, rhs_x, rhs_y, exclude) # the hot path, as above
  if (ok(z)) {
    return(z)
  }
  fresh <- function(opt = NULL) {
    S2 <- .lp_slack_build(XRs, YRs, rts, nd_x, nd_y)
    .lp_control(S2$lp, opt)
    S2
  }
  z <- .lp_slack_at(fresh(), rhs_x, rhs_y, exclude)
  if (ok(z)) {
    return(z)
  }
  for (opt in .DEA_CONSTANTS$LP_FALLBACK) {
    z <- .lp_slack_at(fresh(opt), rhs_x, rhs_y, exclude)
    if (ok(z)) {
      return(z)
    }
  }
  if (z$status %in% c(0L, 1L)) {
    z <- list(
      status = 5L, lambda = rep(NA_real_, length(z$lambda)),
      sx = rep(NA_real_, length(z$sx)), sy = rep(NA_real_, length(z$sy))
    )
  }
  z
}

# Whether a slack-stage solution satisfies X'lambda + s- = x and
# Y'lambda - s+ = y, each row to 1e-4 of the largest of its three terms, so
# that a row which cancels two large terms down to a small right-hand side is
# held only to the precision those terms carry. The floor of 1e-9 is the
# solver's own scale, for rows near zero.
.lp_slack_rows_ok <- function(z, XRs, YRs, rhs_x, rhs_y) {
  if (anyNA(z$lambda)) {
    return(TRUE)
  }
  ax <- drop(crossprod(XRs, z$lambda))
  ay <- drop(crossprod(YRs, z$lambda))
  size_x <- pmax(abs(ax), abs(z$sx), abs(rhs_x))
  size_y <- pmax(abs(ay), abs(z$sy), abs(rhs_y))
  all(abs(ax + z$sx - rhs_x) <= 1e-4 * size_x + 1e-9) &&
    all(abs(ay - z$sy - rhs_y) <= 1e-4 * size_y + 1e-9)
}

# The radial sweep's own version of the three stages. It needs its own because
# .lp_radial_at() aims and solves in one call, so there is no aimed-but-unsolved
# program for .lp_solve_retry() to take; the RULE is the same and is documented
# once, above.
# `B` is the ONE object built outside the caller's loop and reused across every
# DMU -- that reuse is where this package's speed comes from, so the first
# attempt must use it and only a failure may rebuild.
.lp_radial_solve <- function(B, XRs, YRs, rts, orientation, Xs, Ys, o, exclude,
                             fixed = NULL, final = c(0L, 1L, 2L)) {
  # The first attempt is the hot path -- it runs n times per fit and succeeds
  # essentially always -- so it is written without the helper closures below
  # rather than constructing them once per DMU for nothing. That is tidiness,
  # NOT a measured win: wrapping .lp_radial_at() in this function costs 0.983x
  # on an 800-DMU sweep and 0.987x end to end, both inside noise. An earlier
  # note here claimed 5.6%, which was an artifact of always timing the old
  # package first -- whichever of the two ran second measured slower, in both
  # orders.
  r <- .lp_radial_at(B, Xs, Ys, o, exclude = exclude, fixed = fixed)
  if (r$status %in% final) {
    return(r)
  }
  ok <- function(r) r$status %in% final
  fresh <- function(opt = NULL) {
    B2 <- .lp_radial_build(XRs, YRs, rts, orientation)
    .lp_control(B2$lp, opt)
    B2
  }
  r <- .lp_radial_at(fresh(), Xs, Ys, o, exclude = exclude, fixed = fixed)
  if (ok(r)) {
    return(r)
  }
  for (opt in .DEA_CONSTANTS$LP_FALLBACK) {
    r <- .lp_radial_at(fresh(opt), Xs, Ys, o, exclude = exclude, fixed = fixed)
    if (ok(r)) {
      return(r)
    }
  }
  r
}

.lp_radial_build <- function(X, Y, rts, orientation) {
  n <- nrow(X)
  p <- ncol(X)
  q <- ncol(Y)
  rr <- .rts_row(rts)
  nrows <- p + q + (!is.null(rr))
  lp <- lpSolveAPI::make.lp(nrows, n + 1L)
  lpSolveAPI::lp.control(lp,
    sense = if (orientation == "in") "min" else "max",
    epsel = .DEA_CONSTANTS$LP_EPSEL, verbose = "neutral"
  )

  # The lambda columns: input loadings, output loadings, and a 1 in the
  # returns-to-scale row.  Fixed for the whole sweep.
  rts_one <- if (is.null(rr)) numeric(0) else 1
  for (j in seq_len(n)) {
    lpSolveAPI::set.column(lp, j + 1L, c(X[j, ], Y[j, ], rts_one))
  }

  # Constraint senses and the parts of the right-hand side that never move.
  lpSolveAPI::set.constr.type(lp, rep("<=", p), seq_len(p))
  lpSolveAPI::set.constr.type(lp, rep(">=", q), p + seq_len(q))
  if (!is.null(rr)) {
    lpSolveAPI::set.constr.type(lp, rr, p + q + 1L)
    lpSolveAPI::set.rhs(lp, 1, p + q + 1L)
  }

  obj <- numeric(n + 1L)
  obj[1L] <- 1
  lpSolveAPI::set.objfn(lp, obj)

  if (orientation == "in") {
    # theta enters only the input rows, whose rhs is then 0.
    lpSolveAPI::set.rhs(lp, rep(0, p), seq_len(p))
  } else {
    # phi enters only the output rows, whose rhs is then 0.
    lpSolveAPI::set.rhs(lp, rep(0, q), p + seq_len(q))
  }

  list(
    lp = lp, n = n, p = p, q = q, rts = rts, orientation = orientation,
    has_rts_row = !is.null(rr)
  )
}

# Point the built program at DMU `o` and solve it.
#
# `exclude` drops a DMU from its own reference set, which is what makes the
# Andersen-Petersen super-efficiency score.  Under vrs/nirs/ndrs that program
# can be genuinely INFEASIBLE -- a DMU at the boundary of the input space may
# have no other DMU able to dominate it -- and the honest answer there is NA,
# not a large number.  See ?dea, section 'super-efficiency'.
# `fixed` marks NON-DISCRETIONARY rows on the oriented side: a logical of
# length p input-oriented, of length q output-oriented. Those rows keep
# constraining the comparison set but theta does not multiply them, so the row
# reads sum(lambda_j x_ij) <= x_io rather than <= theta x_io. In the program
# that is two changes together -- a zero in the theta column and the DMU's own
# level moved into the right-hand side, which the build left at 0 -- and doing
# only the first would quietly impose x_ij <= 0. NULL is the ordinary model and
# touches nothing.
.lp_radial_at <- function(B, X, Y, o, exclude = NULL, fixed = NULL) {
  lp <- B$lp
  p <- B$p
  q <- B$q
  # The 0 index is the objective row. lpSolveAPI's set.column REPLACES the
  # whole column, objective coefficient included, so omitting it silently
  # zeroes the objective and every DMU then solves min 0 -- which returns
  # status 0 (optimal) and a feasible-but-arbitrary theta. Nothing errors;
  # the scores are simply wrong.
  if (B$orientation == "in") {
    co <- -X[o, ]
    if (!is.null(fixed)) co[fixed] <- 0
    lpSolveAPI::set.column(lp, 1L, c(1, co), c(0L, seq_len(p)))
    lpSolveAPI::set.rhs(lp, Y[o, ], p + seq_len(q))
    # Written every time rather than only for the fixed rows: the object is
    # reused across DMUs, so a level left behind by the previous one would be
    # applied to this one.
    if (!is.null(fixed)) {
      rx <- numeric(p)
      rx[fixed] <- X[o, fixed]
      lpSolveAPI::set.rhs(lp, rx, seq_len(p))
    }
  } else {
    co <- -Y[o, ]
    if (!is.null(fixed)) co[fixed] <- 0
    lpSolveAPI::set.column(lp, 1L, c(1, co), c(0L, p + seq_len(q)))
    lpSolveAPI::set.rhs(lp, X[o, ], seq_len(p))
    if (!is.null(fixed)) {
      ry <- numeric(q)
      ry[fixed] <- Y[o, fixed]
      lpSolveAPI::set.rhs(lp, ry, p + seq_len(q))
    }
  }
  if (!is.null(exclude)) {
    lpSolveAPI::set.bounds(lp,
      upper = 0,
      columns = exclude + 1L
    )
  }
  st <- .lp_solve_checked(lp)
  if (!is.null(exclude)) {
    lpSolveAPI::set.bounds(lp,
      upper = .LP_INF,
      columns = exclude + 1L
    )
  }

  # 0 optimal, 1 suboptimal but usable, 2 infeasible, 3 unbounded.
  if (!st %in% c(0L, 1L)) {
    return(list(status = st, eff = NA_real_, lambda = rep(NA_real_, B$n)))
  }
  v <- lpSolveAPI::get.variables(lp)
  list(status = st, eff = v[1L], lambda = v[-1L])
}

# ---------------------------------------------------------------------------
# Stage two: the slack-maximizing program.
#
# The radial score alone can leave a projected point on a vertical or
# horizontal face of the frontier -- technically on the boundary, but still
# dominated.  Stage two finds the largest remaining slack, which is what makes
# the efficiency judgement Pareto-Koopmans rather than merely radial:
#
#   max  sum(s_minus) + sum(s_plus)
#   s.t. X'lambda + s_minus = theta* x_o
#        Y'lambda - s_plus  = y_o
#
# Only the right-hand side depends on the DMU, so the entire matrix is fixed
# across the sweep -- this stage is close to free relative to stage one.
#
# Variables: lambda (n), s_minus (p), s_plus (q).
# ---------------------------------------------------------------------------
# `nd_x`/`nd_y` drop a slack from the OBJECTIVE while leaving it in the
# constraints, which is what makes a variable non-discretionary at the second
# stage: the DMU gets no credit for a reduction it cannot make, but the row
# still has to balance. Both sides are maskable in both orientations -- the
# orientation decides which side stage ONE scales, not which slacks count.
.lp_slack_build <- function(X, Y, rts, nd_x = NULL, nd_y = NULL) {
  n <- nrow(X)
  p <- ncol(X)
  q <- ncol(Y)
  rr <- .rts_row(rts)
  nrows <- p + q + (!is.null(rr))
  lp <- lpSolveAPI::make.lp(nrows, n + p + q)
  lpSolveAPI::lp.control(lp,
    sense = "max", epsel = .DEA_CONSTANTS$LP_EPSEL,
    verbose = "neutral"
  )
  rts_one <- if (is.null(rr)) numeric(0) else 1
  for (j in seq_len(n)) {
    lpSolveAPI::set.column(lp, j, c(X[j, ], Y[j, ], rts_one))
  }
  for (i in seq_len(p)) lpSolveAPI::set.column(lp, n + i, 1, i)
  for (r in seq_len(q)) lpSolveAPI::set.column(lp, n + p + r, -1, p + r)

  lpSolveAPI::set.constr.type(lp, rep("=", p + q), seq_len(p + q))
  if (!is.null(rr)) {
    lpSolveAPI::set.constr.type(lp, rr, p + q + 1L)
    lpSolveAPI::set.rhs(lp, 1, p + q + 1L)
  }
  obj <- c(rep(0, n), rep(1, p + q))
  if (!is.null(nd_x)) obj[n + which(nd_x)] <- 0
  if (!is.null(nd_y)) obj[n + p + which(nd_y)] <- 0
  lpSolveAPI::set.objfn(lp, obj)
  list(lp = lp, n = n, p = p, q = q, nd_x = nd_x, nd_y = nd_y)
}

# `exclude` drops one column, as .lp_radial_at() does for super-efficiency.
# dea() uses it for a DMU that stage one found to be its own vertex; why that
# leaves the slacks' optimum unchanged while removing their noise is set out
# where it is called.
.lp_slack_at <- function(S, xo, yo, exclude = NULL) {
  lp <- S$lp
  p <- S$p
  q <- S$q
  lpSolveAPI::set.rhs(lp, c(xo, yo), seq_len(p + q))
  if (!is.null(exclude)) {
    lpSolveAPI::set.bounds(lp,
      upper = 0,
      columns = exclude
    )
  }
  st <- solve(lp)
  if (!is.null(exclude)) {
    lpSolveAPI::set.bounds(lp,
      upper = .LP_INF,
      columns = exclude
    )
  }
  if (!st %in% c(0L, 1L)) {
    return(list(
      status = st, lambda = rep(NA_real_, S$n),
      sx = rep(NA_real_, p), sy = rep(NA_real_, q)
    ))
  }
  v <- lpSolveAPI::get.variables(lp)
  list(
    status = st, lambda = v[seq_len(S$n)],
    sx = v[S$n + seq_len(p)], sy = v[S$n + p + seq_len(q)]
  )
}

# ---------------------------------------------------------------------------
# Free disposal hull, by enumeration rather than by mixed-integer programming.
#
# FDH is the same program as VRS with lambda restricted to be binary, and it
# is routinely implemented that way -- but the binary program has a closed
# form, because exactly one lambda is 1 at the optimum.  Input-oriented,
#
#   theta_o = min over j dominating o of  max_i (x_ij / x_io)
#
# where j dominates o if y_j >= y_o componentwise.  That is an O(n^2 (p+q))
# sweep of arithmetic against n branch-and-bound solves, and it is exact
# rather than exact-up-to-a-gap-tolerance.
# ---------------------------------------------------------------------------
.fdh_radial <- function(X, Y, XR, YR, orientation) {
  n <- nrow(X)
  eff <- numeric(n)
  peer <- integer(n)
  unbounded <- logical(n)
  for (o in seq_len(n)) {
    ratio <- .fdh_ratios(X, Y, XR, YR, o, orientation)
    if (is.null(ratio)) {
      eff[o] <- NA_real_
      peer[o] <- NA_integer_
      next
    }
    best <- if (orientation == "in") min(ratio) else max(ratio)
    if (!is.finite(best)) {
      eff[o] <- NA_real_
      peer[o] <- NA_integer_
      # Output-oriented, Inf means every output of o is zero: the score can
      # grow without limit, which the linear programs report as status 3.
      unbounded[o] <- orientation != "in" && best == Inf
      next
    }
    # Ties are common under free disposal -- equal data, or a DMU and a peer
    # that dominates it at the same ratio -- and which.min() used to take the
    # first. When that was the DMU itself it reported zero slack and marked a
    # dominated DMU efficient. Among the tied peers take the one leaving the
    # most slack, which is what the second-stage program of the mixed-integer
    # formulation does.
    tie <- which(abs(ratio - best) <= 1e-12 * max(1, abs(best)))
    if (length(tie) > 1L) {
      projx <- if (orientation == "in") best * X[o, ] else X[o, ]
      projy <- if (orientation == "in") Y[o, ] else best * Y[o, ]
      slk <- vapply(tie, function(j) {
        sum(projx - XR[j, ]) + sum(YR[j, ] - projy)
      }, numeric(1))
      peer[o] <- tie[which.max(slk)]
    } else {
      peer[o] <- tie
    }
    eff[o] <- best
  }
  list(eff = eff, peer = peer, unbounded = unbounded)
}

# The FDH ratio of every reference DMU to DMU o: for input orientation the
# factor by which o's inputs must be scaled to reach reference DMU j, over the
# DMUs producing at least as much (Inf for the rest); for output orientation
# the factor by which o's outputs can be scaled up to j's, over the DMUs using
# no more (-Inf for the rest). NULL when nothing dominates. Shared by
# .fdh_radial(), which takes the extreme, and dea_orderm()/dea_orderalpha(),
# which take an expectation or a quantile -- so the order-m limit as m grows
# IS the FDH score, zero handling included, rather than a re-derivation of it.
.fdh_ratios <- function(X, Y, XR, YR, o, orientation) {
  if (orientation == "in") {
    ok <- .rowsAllGE(YR, Y[o, ])
    if (!any(ok)) {
      return(NULL)
    }
    # A zero input of o cannot be scaled up to a positive one: a peer that
    # uses some of it is out of reach (Inf), one that uses none of it ties at
    # 0. A 1e-12 floor used to stand in for the zero, and scored such a DMU
    # at about 1e12 instead of reporting it infeasible.
    ratio <- do.call(pmax, lapply(seq_len(ncol(X)), function(i) {
      .fdh_div(XR[, i], X[o, i])
    }))
    ratio[!ok] <- Inf
  } else {
    ok <- .rowsAllLE(XR, X[o, ])
    if (!any(ok)) {
      return(NULL)
    }
    # A zero output of o places no limit on its expansion: phi * 0 <= y_j
    # holds for every peer, whatever y_j is, so the ratio is Inf -- the
    # reading the linear program gives it. .fdh_div() is the input side's
    # division, and read 0 / 0 as 0: a peer with none of that output either,
    # the DMU itself included, then capped phi at 0, and an efficient DMU
    # with a zero output scored below 1 (1.1.0 and 1.2.0 development).
    ratio <- do.call(pmin, lapply(seq_len(ncol(Y)), function(r) {
      if (Y[o, r] > 0) YR[, r] / Y[o, r] else rep(Inf, nrow(YR))
    }))
    ratio[!ok] <- -Inf
  }
  ratio
}

# num / den for a non-negative column and a non-negative scalar, with the
# zero denominator read as a limit: 0 when num is 0 too, Inf otherwise.
.fdh_div <- function(num, den) {
  if (den > 0) num / den else ifelse(num > 0, Inf, 0)
}

.rowsAllGE <- function(M, v) {
  ok <- rep(TRUE, nrow(M))
  for (k in seq_len(ncol(M))) ok <- ok & (M[, k] >= v[k] - 1e-12)
  ok
}
.rowsAllLE <- function(M, v) {
  ok <- rep(TRUE, nrow(M))
  for (k in seq_len(ncol(M))) ok <- ok & (M[, k] <= v[k] + 1e-12)
  ok
}

# ---------------------------------------------------------------------------
# The MULTIPLIER (dual) programs.
#
# Every radial score above can be read off either of two programs.  The
# envelopment form asks "what combination of the other DMUs dominates this
# one"; the multiplier form asks "what set of prices would make this DMU look
# as good as possible".  Strong duality makes them attain the same value, so
# the score alone gives no reason to solve both -- but the multiplier form
# returns something the envelopment form does not: the weights themselves,
# v on the inputs and u on the outputs, which are what the DMU would have to
# believe about relative worth to justify its own score.
#
# Input orientation, at DMU o:
#
#   max  u'y_o - u0
#   s.t. v'x_o = 1
#        u'Y_j - v'X_j - u0 <= 0      for every reference DMU j
#        u >= 0, v >= 0
#
# Output orientation:
#
#   min  v'x_o - v0
#   s.t. u'y_o = 1
#        v'X_j - u'Y_j - v0 >= 0
#
# THE SIGN ON u0 IS THE WHOLE RETURNS-TO-SCALE ASSUMPTION, and it is not
# symmetric between the two orientations.  Under the convention above --
# u0 entering the objective and the constraints with the same MINUS sign --
#
#            input oriented      output oriented
#   crs      no u0               no u0
#   vrs      free                free
#   nirs     u0 >= 0             u0 <= 0
#   ndrs     u0 <= 0             u0 >= 0
#
# Getting one of these backwards does not error: it solves a different
# technology's program and returns a plausible number.  The table was fixed by
# checking the optimal value against the envelopment program on samples where
# the restriction actually binds (nirs and ndrs scores that differ from the
# vrs ones), because on data where it does not bind every sign convention
# agrees and the check proves nothing.  test-multipliers.R keeps that.
#
# As above, the matrix is built once: the constraint rows are the reference
# technology and never move.  Only row 1 (which holds the evaluated DMU) and
# the objective change from DMU to DMU.
# ---------------------------------------------------------------------------

# u0's bounds, given the technology and the orientation.  NULL means the model
# has no u0 at all.
.mult_u0_bounds <- function(rts, orientation) {
  if (identical(rts, "crs")) {
    return(NULL)
  }
  if (identical(rts, "vrs")) {
    return(c(-.LP_INF, .LP_INF))
  }
  nonneg <- c(0, .LP_INF)
  nonpos <- c(-.LP_INF, 0)
  switch(rts,
    nirs = if (orientation == "in") nonneg else nonpos,
    ndrs = if (orientation == "in") nonpos else nonneg,
    stop("rts = \"", rts, "\" has no multiplier form here.", call. = FALSE)
  )
}

# `restrict`, when given, is the weight-restriction block: a list with `mat`
# (k x (p+q), inputs then outputs, already in the SOLVER's units), `type` and
# `rhs`. Its rows go after the technology rows, so nothing that indexes a
# technology row by `j + 1L` has to change -- including the super-efficiency
# relaxation in .lp_mult_at(). u0 never appears in a restriction: a bound on
# the returns-to-scale intercept is a statement about the technology, not
# about relative worth, and the rts argument is where that belongs.
.lp_mult_build <- function(XR, YR, rts, orientation, restrict = NULL) {
  nr <- nrow(XR)
  p <- ncol(XR)
  q <- ncol(YR)
  b0 <- .mult_u0_bounds(rts, orientation)
  has0 <- !is.null(b0)
  nv <- p + q + has0
  k <- if (is.null(restrict)) 0L else nrow(restrict$mat)
  R <- if (k) restrict$mat else matrix(0, 0L, p + q)
  lp <- lpSolveAPI::make.lp(1L + nr + k, nv)
  lpSolveAPI::lp.control(lp,
    sense = if (orientation == "in") "max" else "min",
    epsel = .DEA_CONSTANTS$LP_EPSEL, verbose = "neutral"
  )

  # Row 1 is the normalization and is rewritten per DMU; rows 2..(nr+1) are
  # the reference technology and are written once, here; the rest, if any, are
  # the weight restrictions and never move either.
  if (orientation == "in") {
    for (i in seq_len(p)) lpSolveAPI::set.column(lp, i, c(0, -XR[, i], R[, i]))
    for (r in seq_len(q)) {
      lpSolveAPI::set.column(
        lp, p + r,
        c(0, YR[, r], R[, p + r])
      )
    }
    if (has0) lpSolveAPI::set.column(lp, nv, c(0, rep(-1, nr), rep(0, k)))
    lpSolveAPI::set.constr.type(lp, c("=", rep("<=", nr)), seq_len(1L + nr))
  } else {
    for (i in seq_len(p)) lpSolveAPI::set.column(lp, i, c(0, XR[, i], R[, i]))
    for (r in seq_len(q)) {
      lpSolveAPI::set.column(
        lp, p + r,
        c(0, -YR[, r], R[, p + r])
      )
    }
    if (has0) lpSolveAPI::set.column(lp, nv, c(0, rep(-1, nr), rep(0, k)))
    lpSolveAPI::set.constr.type(lp, c("=", rep(">=", nr)), seq_len(1L + nr))
  }
  if (k) {
    lpSolveAPI::set.constr.type(lp, restrict$type, 1L + nr + seq_len(k))
    lpSolveAPI::set.rhs(lp, restrict$rhs, 1L + nr + seq_len(k))
  }
  lpSolveAPI::set.rhs(lp, c(1, rep(0, nr)), seq_len(1L + nr))
  if (has0) {
    lpSolveAPI::set.bounds(lp, lower = b0[1L], upper = b0[2L], columns = nv)
  }
  list(
    lp = lp, nref = nr, p = p, q = q, nv = nv, has0 = has0,
    nrestrict = k, rts = rts, orientation = orientation
  )
}

.lp_mult_at <- function(M, X, Y, o, exclude = NULL) {
  lp <- M$lp
  p <- M$p
  q <- M$q
  nv <- M$nv
  # The full row, not a sparse update: set.row with an index vector zeroes the
  # entries it is not given, and writing the whole thing is both cheaper to
  # reason about and no slower at these widths.
  row1 <- numeric(nv)
  if (M$orientation == "in") {
    row1[seq_len(p)] <- X[o, ]
    obj <- c(rep(0, p), Y[o, ], if (M$has0) -1 else NULL)
  } else {
    row1[p + seq_len(q)] <- Y[o, ]
    obj <- c(X[o, ], rep(0, q), if (M$has0) -1 else NULL)
  }
  lpSolveAPI::set.row(lp, 1L, row1)
  lpSolveAPI::set.objfn(lp, obj)

  # Super-efficiency drops DMU o from its own reference set. In the
  # envelopment form that is a bound on a column; here it is the CONSTRAINT
  # contributed by o, removed by zeroing its row (0 <= 0) and restored after.
  # It used to be relaxed by pushing its right-hand side to 1e30 instead. That
  # left a vertex where the row binds at 1e30, and on a degenerate optimum the
  # solver could stop there: the score was right, but a 40-DMU vrs fit
  # returned u = 8.8e13 and u0 = 3.0e14 for one DMU.
  if (!is.null(exclude)) {
    row_ex <- vapply(seq_len(nv), function(j) {
      lpSolveAPI::get.mat(lp, exclude + 1L, j)
    }, numeric(1))
    for (j in seq_len(nv)) lpSolveAPI::set.mat(lp, exclude + 1L, j, 0)
  }
  # Restored on exit, AFTER the solution is read: changing the matrix drops
  # lpSolve's stored solution.
  if (!is.null(exclude)) {
    on.exit(for (j in seq_len(nv)) {
      lpSolveAPI::set.mat(lp, exclude + 1L, j, row_ex[j])
    }, add = TRUE)
  }
  st <- solve(lp)

  if (!st %in% c(0L, 1L)) {
    return(list(
      status = st, eff = NA_real_, sum_lambda = NA_real_,
      v = rep(NA_real_, p),
      u = rep(NA_real_, q), u0 = NA_real_
    ))
  }
  z <- lpSolveAPI::get.variables(lp)
  # The dual prices of the reference-set rows are the envelopment program's
  # lambda, by duality, so their sum is its sum_lambda. dea() reads this when
  # it skips the envelopment solve; see the note there. Element 1 of the dual
  # solution is the objective's and element 2 the normalisation row's.
  dual <- lpSolveAPI::get.dual.solution(lp)
  list(
    status = st,
    eff = lpSolveAPI::get.objective(lp),
    sum_lambda = sum(abs(dual[2L + seq_len(M$nref)])),
    v = z[seq_len(p)],
    u = z[p + seq_len(q)],
    # u0 is reported in the sign the TABLE above uses, which is the sign it
    # carries in the objective -- so that for vrs its sign is the usual
    # returns-to-scale reading rather than its negative.
    u0 = if (M$has0) z[nv] else NA_real_
  )
}
