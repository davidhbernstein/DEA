# ---------------------------------------------------------------------------
# dea_hyperbolic() -- the hyperbolic graph measure of Fare, Grosskopf and
# Lovell (1985), under constant returns to scale.
#
# THE MEASURE.  Contract every input and expand every output by the SAME
# factor, the one on the inputs being the reciprocal of the one on the outputs:
#
#   delta(x, y) = min { delta > 0 : (delta x, y / delta) in T }
#
# delta = 1 is on the frontier and smaller is worse; delta is in (0, 1] when a
# DMU is scored against a reference set that contains it.  It is the measure
# Benchmarking calls ORIENTATION = "graph".
#
# UNDER CRS IT IS THE SQUARE ROOT OF THE INPUT-ORIENTED RADIAL SCORE, and that
# is how it is computed.  T is a cone, so (delta x, y / delta) is in T exactly
# when delta times that point, (delta^2 x, y), is; and the smallest delta^2 for
# which (delta^2 x, y) is in T is the input-oriented score theta.  Hence
#
#   delta = sqrt(theta),
#
# and the same argument carries every other part of the radial solution over:
# if lambda attains theta x >= X lambda and Y lambda >= y, then lambda / delta
# attains delta x >= X (lambda / delta) and Y (lambda / delta) >= y / delta.
# The second-stage slacks at (delta x, y / delta) are the radial slacks
# divided by delta, by the same rescaling of the slack program's feasible set,
# so the efficient DMUs, the peers and the status codes are dea()'s own.
# Nothing new is solved, and that is deliberate: the identity IS the test of
# the measure, and a separate program here would only be a second place for
# the two to disagree.
#
# UNDER ANY OTHER TECHNOLOGY IT IS NOT A LINEAR PROGRAM.  Without the cone
# there is no rescaling, and the constraint on the outputs, Y lambda >= y /
# delta, is not linear in (lambda, delta).  The literature offers two routes:
# a bisection on delta, each step a feasibility LP (what Benchmarking does),
# or the first-order linearisation of Fare, Grosskopf and Zaim (2002), which
# replaces y / delta by y (2 - delta) and is exact only at delta = 1.  This
# package bisects (#8, C5, decided 2026-12-21): the answer is exact to the
# bisection's tolerance, where the linearisation is biased away from the
# frontier by an amount that grows with the distance from it.
#
# WHY BISECTION IS EXACT HERE.  Feasibility is monotone in delta: if (delta x,
# y / delta) is in T and delta' > delta, then (delta' x, y / delta') uses more
# of every input and makes less of every output, and is in T by free
# disposability.  So the feasible deltas are a half-line [delta*, Inf), and
# bisection on a bracket [lo, hi] with lo infeasible and hi feasible closes on
# delta* geometrically.  Each step asks "is (d x, y / d) in T?" through the
# input-oriented radial program at that point -- in T exactly when its score
# is at most 1 -- because an LP optimum is accurate to rounding where a bare
# feasibility verdict is only as sharp as the solver's tolerance (see the note
# at feas()).  The bracket is cheap: every technology here lies inside the
# cone, so sqrt(theta_crs) is a lower bound, as are theta_in and 1 / phi_out
# whenever delta <= 1; and delta = 1 is feasible for a DMU in its own
# reference set.  The value returned is the FEASIBLE end, hi, so the
# projection it reports is in the technology.  Stopping when hi - lo <= 1e-10
# hi takes about 33 steps.
#
# WHICH DMUs SCORE EXACTLY 1 is not left to the bisection, which can only
# approach 1: delta = 1 exactly when the DMU is on the weak frontier in either
# direction, theta_in = 1 or phi_out = 1, and that is read from dea()'s own
# radial scores. So the efficient set is dea()'s.
#
# FDH IS NOT BISECTED.  Its technology is the union of the dominance cones of
# the reference DMUs, so (delta x, y / delta) is in it exactly when one
# reference DMU j has x_j <= delta x and y_j >= y / delta; the smallest such
# delta for j is the largest of x_ij / x_io and y_ro / y_rj, and delta* is the
# smallest of those over j.  That is arithmetic, exact, and the same
# enumeration dea() uses for FDH (see .fdh_radial()).
# ---------------------------------------------------------------------------

dea_hyperbolic <- function(x, y, data = NULL,
                           rts = c("crs", "vrs", "nirs", "ndrs", "fdh"),
                           slack = TRUE, peers = TRUE, scaling = TRUE,
                           xref = NULL, yref = NULL, dataref = NULL, ...) {
  .dea_check_flags(slack = slack, peers = peers, scaling = scaling)
  .dea_reject_dots(
    match.call(expand.dots = FALSE)$..., "dea_hyperbolic",
    parent.frame()
  )
  call <- match.call()
  rts <- .match_arg_ci(rts, c("crs", "vrs", "nirs", "ndrs", "fdh"), "rts")
  t0 <- proc.time()[["elapsed"]]

  t0 <- proc.time()[["elapsed"]]
  if (!identical(rts, "crs")) {
    return(.hyperbolic_general(
      x, y, data, rts, slack, peers, scaling,
      xref, yref, dataref, call, t0
    ))
  }

  r <- dea(
    x = x, y = y, data = data, rts = "crs", orientation = "in",
    slack = slack, peers = peers, scaling = scaling,
    xref = xref, yref = yref, dataref = dataref
  )

  # delta = sqrt(theta). A DMU scored exactly 1 stays exactly 1, so the
  # efficient flags and the frontier atom are dea()'s.
  delta <- sqrt(r$eff)
  # Divide by delta wherever it is a positive number; a row whose theta is 0
  # (no output to scale) or NA (not solved) keeps dea()'s values.
  k <- ifelse(is.finite(delta) & delta > 0, 1 / delta, 1)

  L <- r$lambda
  if (!is.null(L)) L <- L * k
  sx <- r$slack_x
  sy <- r$slack_y
  if (!is.null(sx)) {
    sx <- sx * k
    sy <- sy * k
  }

  structure(list(
    eff = delta, model = "hyperbolic", rts = "crs", orientation = "graph",
    super = FALSE,
    lambda = L,
    sum_lambda = if (is.null(r$sum_lambda)) NULL else r$sum_lambda * k,
    slack_x = sx, slack_y = sy,
    efficient = r$efficient,
    status = r$status,
    theta = r$eff,
    v = NULL, u = NULL, u0 = NULL, mult_status = NULL, multipliers = FALSE,
    x = r$x, y = r$y, xref = r$xref, yref = r$yref, self_ref = r$self_ref,
    dmu = r$dmu, ref = r$ref, n = r$n, nref = r$nref, p = r$p, q = r$q,
    scaling = r$scaling, slack = r$slack,
    total_time = proc.time()[["elapsed"]] - t0,
    call = call
  ), class = c("dea_hyperbolic", "dea"))
}

# The relative width at which the bisection stops: hi - lo <= this * hi.
.HYP_BISECT_TOL <- 1e-10

# The largest amount, in the solver's (column-mean scaled) units, by which
# lambda misses the projection (xo, yo) or the returns-to-scale row.
.hyp_violation <- function(lam, xo, yo, XRs, YRs, rts) {
  if (!all(is.finite(lam))) {
    return(Inf)
  }
  s <- sum(lam)
  rr <- switch(rts,
    vrs = abs(s - 1),
    nirs = max(0, s - 1),
    ndrs = max(0, 1 - s),
    0
  )
  max(0, drop(lam %*% XRs) - xo, yo - drop(lam %*% YRs), -lam, rr)
}
.HYP_FEAS_TOL <- 1e-8

# vrs, nirs, ndrs by bisection; fdh by enumeration. See the header.
.hyperbolic_general <- function(x, y, data, rts, slack, peers, scaling,
                                xref, yref, dataref, call, t0) {
  # The data, names and checks are dea()'s, and its CRS input score against
  # the same reference set is the lower end of every bracket.
  r <- dea(
    x = x, y = y, data = data, rts = "crs", orientation = "in",
    slack = FALSE, peers = FALSE, scaling = scaling,
    xref = xref, yref = yref, dataref = dataref
  )
  X <- r$x
  Y <- r$y
  XR <- r$xref
  YR <- r$yref
  n <- r$n
  nr <- r$nref
  p <- r$p
  q <- r$q
  sc <- .dea_scale(XR, YR, scaling)
  XRs <- sc$X
  YRs <- sc$Y
  Xs <- sweep(X, 2L, sc$sx, "/")
  Ys <- sweep(Y, 2L, sc$sy, "/")

  # For each reference DMU, the smallest delta at which it dominates
  # (delta x_o, y_o / delta): every x_j <= delta x_o and y_j >= y_o / delta.
  # 0 / 0 is 0 -- a zero the DMU and the reference share binds nothing -- and
  # an output the DMU does not make binds nothing either.
  fdh_delta <- function(o) {
    xo <- rep(Xs[o, ], each = nr)
    yo <- rep(Ys[o, ], each = nr)
    dx <- XRs / xo
    dx[XRs == 0] <- 0
    dy <- yo / YRs
    dy[yo == 0] <- 0
    pmax(apply(dx, 1L, max), apply(dy, 1L, max))
  }

  delta <- rep(NA_real_, n)
  status <- integer(n)
  if (identical(rts, "fdh")) {
    for (o in seq_len(n)) {
      best <- min(fdh_delta(o))
      if (is.finite(best)) delta[o] <- best else status[o] <- 2L
    }
  } else {
    rr <- .rts_row(rts)
    # The bisection's program has no objective: a feasibility question needs
    # none, and with the stage-two objective on it lpSolve failed (status 5,
    # every rung of the retry ladder) on 2 of 50 DMUs of a vrs design where the
    # program without one solved all 50.
    cvec <- rowSums(YRs) - rowSums(XRs)
    build <- function(obj = FALSE) {
      lp <- lpSolveAPI::make.lp(p + q + (!is.null(rr)), nr)
      lpSolveAPI::lp.control(lp,
        sense = if (obj) "max" else "min", epsel = .DEA_CONSTANTS$LP_EPSEL,
        verbose = "neutral"
      )
      for (j in seq_len(nr)) {
        lpSolveAPI::set.column(
          lp, j,
          c(XRs[j, ], YRs[j, ], if (!is.null(rr)) 1)
        )
      }
      lpSolveAPI::set.constr.type(lp, c(rep("<=", p), rep(">=", q), rr))
      if (!is.null(rr)) lpSolveAPI::set.rhs(lp, 1, p + q + 1L)
      if (obj) lpSolveAPI::set.objfn(lp, cvec)
      lp
    }
    B <- .lp_radial_build(XRs, YRs, rts, "in")
    lam_at <- matrix(NA_real_, n, nr)
    # WHICH DMUs ARE ON THE FRONTIER is settled by dea()'s radial scores, not
    # by the bisection. (delta x, y / delta) for some delta < 1 is in T exactly
    # when the point can both shed inputs and gain outputs, so delta = 1 is the
    # weak frontier in either direction: theta_in = 1 or phi_out = 1. Reading
    # that from the radial programs gives an exact 1 and the efficient set
    # dea() reports, where a bisection can only approach 1 to its tolerance --
    # an efficient DMU came out at 1 - 1.1e-9 that way, past the snap.
    # (Quietly: the call above has already said what dea() has to say about
    # the data.)
    rin <- suppressWarnings(dea(
      x = X, y = Y, rts = rts, orientation = "in", slack = FALSE,
      peers = FALSE, scaling = scaling, xref = XR, yref = YR
    ))
    rout <- suppressWarnings(dea(
      x = X, y = Y, rts = rts, orientation = "out", slack = FALSE,
      peers = FALSE, scaling = scaling, xref = XR, yref = YR
    ))
    on1 <- (is.finite(rin$eff) & rin$eff == 1) |
      (is.finite(rout$eff) & rout$eff == 1)
    delta[on1] <- 1
    for (o in seq_len(n)) {
      # Status 0 = feasible, 2 = infeasible, anything else a numerical failure
      # that survived every retry; lambda comes with a feasible answer.
      # Is (d x, y / d) in T? Asked as an LP OPTIMUM rather than a
      # feasibility verdict: theta(d), the input-oriented radial score of
      # that point against the reference set, is at most 1 exactly when the
      # point is in T. An optimum is accurate to the solver's rounding, where
      # a bare feasibility verdict is only as sharp as its tolerance: with one,
      # lpSolve accepted points about 5e-8 outside the technology (an
      # efficient DMU came out at 1 - 5e-8), and checking each verdict in R at
      # 1e-8 still left delta off by 6e-9 on the hand-worked example. The
      # radial program is dea()'s own, with its retry ladder.
      feas <- function(d) {
        z <- .lp_radial_solve(B, XRs, YRs, rts, "in", matrix(d * Xs[o, ], 1L),
          matrix(Ys[o, ] / d, 1L), 1L,
          exclude = NULL
        )
        if (identical(z$status, 2L) || (z$status %in% c(0L, 1L) && z$eff > 1)) {
          return(list(status = 2L))
        }
        if (!z$status %in% c(0L, 1L)) {
          return(list(status = z$status))
        }
        list(status = 0L, lam = z$lambda)
      }
      if (on1[o]) next # delta = 1, above
      # No delta at all puts the DMU in T when some output it makes is made by
      # no reference DMU that uses none of the inputs it does without:
      # shrinking y / delta never reaches zero, and delta x keeps a zero input
      # at zero. Said here rather than found by doubling delta, where the
      # radial program fails numerically long before it reports infeasible.
      J <- rowSums(XRs[, Xs[o, ] == 0, drop = FALSE] != 0) == 0
      if (any(colSums(YRs[J, Ys[o, ] > 0, drop = FALSE] > 0) == 0)) {
        status[o] <- 2L
        next
      }
      # The bracket's lower end. T inside the cone gives delta >=
      # sqrt(theta_crs) always. If delta <= 1, (delta x, y / delta) in T puts
      # (delta x, y) and (x, y / delta) in T, so delta >= theta_in and delta >=
      # 1 / phi_out; and if delta > 1 it exceeds any bound capped at 1. Hence
      # the min()s.
      b <- c(sqrt(r$eff[o]), min(1, rin$eff[o]), min(1, 1 / rout$eff[o]))
      b <- b[is.finite(b)]
      lo <- if (length(b)) max(b) else 0
      if (lo <= 0) lo <- 0
      f_lo <- if (lo > 0) feas(lo) else list(status = 2L)
      if (f_lo$status %in% c(0L, 1L)) { # the bound is attained
        delta[o] <- lo
        lam_at[o, ] <- f_lo$lam
        next
      }
      if (!identical(f_lo$status, 2L)) {
        status[o] <- f_lo$status
        next
      }
      # The upper end: 1 for a DMU in its own reference set, else doubled
      # until feasible.
      hi <- max(1, 2 * lo)
      f_hi <- feas(hi)
      k <- 0L
      while (identical(f_hi$status, 2L) && k < 60L) {
        hi <- 2 * hi
        f_hi <- feas(hi)
        k <- k + 1L
      }
      if (!f_hi$status %in% c(0L, 1L)) {
        status[o] <- f_hi$status
        next
      }
      failed <- 0L
      while (hi - lo > .HYP_BISECT_TOL * hi) {
        mid <- (lo + hi) / 2
        f <- feas(mid)
        if (f$status %in% c(0L, 1L)) {
          hi <- mid
          f_hi <- f
        } else if (identical(f$status, 2L)) {
          lo <- mid
        } else {
          failed <- f$status
          break
        }
      }
      if (failed) {
        status[o] <- failed
        next
      }
      delta[o] <- hi
      lam_at[o, ] <- f_hi$lam
    }
  }
  names(delta) <- r$dmu

  # Stage two at the projection (delta x, y / delta): the most slack left
  # there, with lambda. With the slacks substituted out, sum(slack) =
  # 1'(delta x - X'lambda) + 1'(Y'lambda - y / delta), a constant plus
  # c'lambda with c_j = sum(Y_j) - sum(X_j), so it is the feasibility
  # program's objective, and the lambda is the one the bisection kept from the
  # solve at the reported delta. A separate solve at the boundary was tried
  # first and disagreed with the bisection: on a 400-DMU vrs design lpSolve
  # called 60 to 140 of the 400 projections infeasible, every one feasible
  # with a lambda in hand, and the equality form of .lp_slack_build() also
  # crashed R twice in five runs there.
  L <- sx <- sy <- NULL
  stage2_fail <- logical(n)
  if (slack || peers) {
    L <- matrix(NA_real_, n, nr)
    SX <- matrix(NA_real_, n, p)
    SY <- matrix(NA_real_, n, q)
    if (!identical(rts, "fdh")) lp2 <- build(TRUE)
    for (o in seq_len(n)) {
      if (!is.finite(delta[o])) next
      px <- delta[o] * Xs[o, ]
      py <- Ys[o, ] / delta[o]
      if (identical(rts, "fdh")) {
        # One reference DMU attains it; take the one leaving the most slack.
        dj <- fdh_delta(o)
        tie <- which(abs(dj - delta[o]) <= 1e-12 * max(1, delta[o]))
        slk <- vapply(
          tie, function(j) sum(px - XRs[j, ]) + sum(YRs[j, ] - py),
          numeric(1)
        )
        lam <- numeric(nr)
        lam[tie[which.max(slk)]] <- 1
      } else {
        # The most slack at the reported delta, checked like every bisection
        # verdict; should that solve fail, the same program a hair further
        # inside the technology, and failing that the bisection's own lambda,
        # which is feasible but need not leave the most slack.
        lam <- NULL
        for (dd in delta[o] * c(1, 1 + 1e-9)) {
          ax <- dd * Xs[o, ]
          ay <- Ys[o, ] / dd
          aim <- function(l) {
            lpSolveAPI::set.rhs(l, c(ax, ay), seq_len(p + q))
            l
          }
          z <- .lp_solve_retry(aim(lp2), function() aim(build(TRUE)),
            final = c(0L, 1L),
            accept = function(l) {
              .hyp_violation(
                lpSolveAPI::get.variables(l),
                ax, ay, XRs, YRs, rts
              ) <= .HYP_FEAS_TOL
            }
          )
          if (z$status %in% c(0L, 1L)) {
            lam <- lpSolveAPI::get.variables(z$lp)
            break
          }
        }
        if (is.null(lam)) {
          if (all(is.finite(lam_at[o, ]))) {
            lam <- lam_at[o, ]
          } else {
            stage2_fail[o] <- TRUE
            next
          }
        }
      }
      L[o, ] <- lam
      SX[o, ] <- pmax(px - drop(lam %*% XRs), 0)
      SY[o, ] <- pmax(drop(lam %*% YRs) - py, 0)
    }
    # Same tolerances, in the same (solver's) units, as dea().
    SX[!is.na(SX) & abs(SX) < .DEA_CONSTANTS$TOL_SLACK] <- 0
    SY[!is.na(SY) & abs(SY) < .DEA_CONSTANTS$TOL_SLACK] <- 0
    SX <- sweep(SX, 2L, sc$sx, "*")
    SY <- sweep(SY, 2L, sc$sy, "*")
    dimnames(SX) <- list(r$dmu, colnames(X))
    dimnames(SY) <- list(r$dmu, colnames(Y))
    L[!is.na(L) & abs(L) < .DEA_CONSTANTS$TOL_LAMBDA] <- 0
    dimnames(L) <- list(r$dmu, r$ref)
    if (slack) {
      sx <- SX
      sy <- SY
    }
    if (!peers) L <- NULL
  }
  eff1 <- is.finite(delta) & delta == 1
  efficient <- if (slack) {
    eff1 & rowSums(sx != 0, na.rm = TRUE) == 0 & rowSums(sy != 0,
      na.rm = TRUE
    ) == 0
  } else {
    eff1
  }
  efficient[stage2_fail] <- NA
  if (any(stage2_fail)) {
    warning(sum(stage2_fail),
      " DMU(s) have a score but no slacks or lambda: the ",
      "second-stage program failed numerically at their projection after ",
      "every retry, so whether they are efficient is NA. First: ",
      paste(utils::head(r$dmu[stage2_fail], 5), collapse = ", "), ".",
      call. = FALSE
    )
  }
  names(efficient) <- r$dmu

  structure(list(
    eff = delta, model = "hyperbolic", rts = rts, orientation = "graph",
    super = FALSE,
    lambda = L, sum_lambda = if (is.null(L)) NULL else rowSums(L),
    slack_x = sx, slack_y = sy,
    efficient = efficient,
    status = status,
    theta = NULL,
    v = NULL, u = NULL, u0 = NULL, mult_status = NULL, multipliers = FALSE,
    x = r$x, y = r$y, xref = r$xref, yref = r$yref, self_ref = r$self_ref,
    dmu = r$dmu, ref = r$ref, n = r$n, nref = r$nref, p = r$p, q = r$q,
    scaling = r$scaling, slack = slack,
    total_time = proc.time()[["elapsed"]] - t0,
    call = call
  ), class = c("dea_hyperbolic", "dea"))
}
