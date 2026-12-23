# ---------------------------------------------------------------------------
# dea_add() -- the additive model, and the weighted measures built on it.
#
#   max  sum_i w_i^- s_i^-  +  sum_r w_r^+ s_r^+
#   s.t. X'lambda + s^- = x_o,  Y'lambda - s^+ = y_o,  returns to scale
#
# THE MODEL IS THE PROJECTION, THE WEIGHTS ARE THE MEASURE.  All three options
# below solve the SAME program over the SAME technology and differ only in
# what the objective weights are.  That is worth being explicit about, because
# the literature presents RAM and MIP as separate "models" when they are one
# model read on three scales.
#
# WHY THE CLASSIC VERSION NEEDS A CAVEAT.  With w = 1 the objective adds a
# slack measured in staff-hours to one measured in euros, so the answer
# depends on the units the data happens to be recorded in -- double an input's
# units and its slack halves, changing which DMU looks worst.  The projection
# is still correct and the efficient SET is still right; it is the ORDERING of
# the inefficient DMUs that is not units invariant.  This is exactly the
# defect Tone's slacks-based measure was designed to fix, and the weighted
# measures below fix it a different way, by normalizing each slack before it
# is added.
#
#   "ram"         Range Adjusted Measure (Cooper, Park and Pastor 1999).
#                 w = 1/((p+q) R), R the range of that variable across the
#                 REFERENCE set. Units invariant, and rho = 1 - objective
#                 lands in [0, 1] with 1 exactly on the efficient set.
#   "mip"         Measure of Inefficiency Proportions (Cooper, Seiford and
#                 Tone). w = 1/((p+q) x_io), i.e. each slack as a fraction of
#                 the DMU's OWN level. Units invariant; needs strictly
#                 positive data for the same reason dea_sbm() does.
#   "unweighted"  the original of Charnes, Cooper, Golany, Seiford and Stutz
#                 (1985). Reported as a raw slack total: 0 is efficient and
#                 larger is worse, and it carries the units of the data.
#
# WHAT IT IS FOR.  The additive model has no orientation: it does not ask by
# what factor inputs could shrink or outputs grow, it asks how far the DMU is
# from the efficient frontier in every coordinate at once.  Its efficient set
# is the Pareto-Koopmans set exactly -- the same set dea_sbm() scores 1 -- so
# it is the natural companion when the question is "which units are
# dominated" rather than "by how much".
# ---------------------------------------------------------------------------

dea_add <- function(x, y, data = NULL,
                    measure = c("ram", "mip", "unweighted"),
                    rts = c("vrs", "crs", "nirs", "ndrs"),
                    peers = TRUE,
                    scaling = TRUE,
                    xref = NULL, yref = NULL, dataref = NULL,
                    super = FALSE, ...) {
  .dea_check_flags(peers = peers, scaling = scaling)
  .dea_reject_dots(
    match.call(expand.dots = FALSE)$..., "dea_add",
    parent.frame()
  )

  call <- match.call()
  measure <- .match_arg_ci(measure, c("ram", "mip", "unweighted"), "measure")
  rts <- .match_arg_ci(rts, c("vrs", "crs", "nirs", "ndrs"), "rts")
  if (!is.logical(super) || length(super) != 1L || is.na(super)) {
    stop("`super` must be TRUE or FALSE.", call. = FALSE)
  }
  if (super && !identical(measure, "mip")) {
    stop("super = TRUE is the additive super-efficiency of Du, Liang and Zhu ",
      "(2010), which weights each slack by the DMU's own level, as ",
      "measure = \"mip\" does; it has no RAM or unweighted version. Use ",
      "dea_add(x, y, measure = \"mip\", super = TRUE).",
      call. = FALSE
    )
  }
  t0 <- proc.time()[["elapsed"]]

  # MIP divides by each DMU's own levels; RAM and the unweighted model do not.
  # Under vrs the additive program is translation invariant in every
  # variable (Ali and Seiford 1990), and so are RAM's ranges and the raw
  # slack total; MIP divides by the DMU's own levels and is not. Negative
  # values are shifted for the solve (see .dea_data()).
  tr <- if (identical(rts, "vrs") && !identical(measure, "mip")) {
    c("x", "y")
  } else {
    character(0)
  }
  d <- .dea_data(x, y, data, xref, yref, dataref, super, "dea_add",
    require_positive = identical(measure, "mip"), translate = tr
  )
  X <- d$X
  Y <- d$Y
  XR <- d$XR
  YR <- d$YR
  dmu <- d$dmu
  n <- nrow(X)
  nr <- nrow(XR)
  p <- ncol(X)
  q <- ncol(Y)

  # The unweighted model is the one case where scaling is NOT neutral: it is
  # defined on the caller's units and rescaling the columns would silently
  # change the answer, which is the whole point of the caveat above.
  use_scaling <- scaling && !identical(measure, "unweighted")
  # The unweighted model is solved in the caller's units, so a wide spread of
  # column magnitudes conditions the program badly -- and it is exactly the
  # case where the measure is least meaningful anyway, since the objective is
  # then dominated by whichever variable happens to be recorded in the largest
  # units.
  if (!use_scaling && identical(measure, "unweighted")) {
    mag <- c(colMeans(abs(XR)), colMeans(abs(YR)))
    mag <- mag[mag > 0]
    if (length(mag) > 1L && max(mag) / min(mag) > 1e3) {
      warning("Column magnitudes span a factor of ",
        signif(max(mag) / min(mag), 3), ". The unweighted additive ",
        "objective adds raw slacks, so it is dominated by whichever ",
        "variable is recorded in the largest units, and the linear ",
        "program is poorly conditioned at this spread. Use ",
        "measure = \"ram\", which normalizes each slack by its range.",
        call. = FALSE
      )
    }
  }
  sc <- .dea_scale(XR, YR, use_scaling)
  XRs <- sc$X
  YRs <- sc$Y
  Xs <- sweep(X, 2L, sc$sx, "/")
  Ys <- sweep(Y, 2L, sc$sy, "/")

  res <- .dea_additive(Xs, Ys, XRs, YRs, rts, measure, peers, n, nr, p, q)

  eff <- res$eff
  eff[is.finite(eff) & abs(eff - res$efficient_at) < .DEA_CONSTANTS$TOL_EFF] <-
    res$efficient_at
  names(eff) <- dmu
  # RAM's [0, 1] bound rests on no slack exceeding its variable's range, which
  # convexity guarantees and the crs, nirs and ndrs technologies do not: a
  # scaled-up peer can lie outside the observed range. A crs fit on three
  # DMUs scored -7.5 and -7.8 with nothing to say so.
  if (identical(measure, "ram") && !identical(rts, "vrs") &&
    any(eff < 0, na.rm = TRUE)) {
    warning(sum(eff < 0, na.rm = TRUE), " DMU(s) have a RAM score below 0. ",
      "RAM is bounded in [0, 1] only under rts = \"vrs\": under \"", rts,
      "\" a slack can exceed its variable's range. Use rts = \"vrs\", ",
      "or read these scores as a ranking only.",
      call. = FALSE
    )
  }

  sx <- sweep(res$sx, 2L, sc$sx, "*")
  sy <- sweep(res$sy, 2L, sc$sy, "*")
  # RELATIVE tolerances. An absolute 1e-8 is meaningless on a column measured
  # in millions and brutal on one measured in thousandths, and the unweighted
  # measure is solved in the caller's own units precisely so that it cannot be
  # rescaled -- so the tolerance has to carry the scale instead. Without this,
  # multiplying one input by 1000 flipped four DMUs in and out of the
  # efficient set on slack totals of order 1e-9, against a smallest genuine
  # slack of 0.105.
  tolx <- .DEA_CONSTANTS$TOL_SLACK * pmax(1, colMeans(abs(XR)))
  toly <- .DEA_CONSTANTS$TOL_SLACK * pmax(1, colMeans(abs(YR)))
  sx[abs(sx) < rep(tolx, each = nrow(sx))] <- 0
  sy[abs(sy) < rep(toly, each = nrow(sy))] <- 0
  dimnames(sx) <- list(dmu, colnames(X))
  dimnames(sy) <- list(dmu, colnames(Y))
  L <- res$lambda
  if (!is.null(L)) {
    L[abs(L) < .DEA_CONSTANTS$TOL_LAMBDA] <- 0
    dimnames(L) <- list(dmu, d$ref)
  }

  .dea_report_unsolved(res$status, n, d$self, "The additive program")

  sup <- if (super) .dea_add_super(Xs, Ys, XRs, YRs, rts, n, nr, p, q) else NULL
  if (!is.null(sup)) {
    names(sup$delta) <- dmu
    .dea_report_unsolved(
      sup$status, n, TRUE,
      "The additive super-efficiency program"
    )
  }

  structure(list(
    eff = eff, model = "additive", measure = measure,
    rts = rts, orientation = "none", super = FALSE,
    lambda = L, sum_lambda = if (is.null(L)) NULL else rowSums(L),
    slack_x = sx, slack_y = sy,
    # Read off the SLACKS rather than the objective. The two agree
    # mathematically -- the objective is zero exactly when no slack remains --
    # but the slacks carry per-column tolerances and the objective is a sum
    # that can hide a negligible term behind a large one.
    efficient = is.finite(eff) & rowSums(sx) == 0 & rowSums(sy) == 0,
    status = res$status,
    x = d$X0, y = d$Y0, xref = d$XR0, yref = d$YR0, self_ref = d$self,
    translated = d$translated,
    dmu = dmu, ref = d$ref, n = n, nref = nr, p = p, q = q,
    scaling = use_scaling, slack = TRUE,
    super_eff = sup$delta, super_status = sup$status,
    total_time = proc.time()[["elapsed"]] - t0,
    call = call
  ), class = "dea")
}

# ---------------------------------------------------------------------------
# Additive super-efficiency (Du, Liang and Zhu 2010), dea_add(super = TRUE).
#
# With DMU o taken out of the reference set, find the least weighted
# movement t that puts (x_o + t_minus, y_o - t_plus) back into the
# technology spanned by the others:
#
#   min  sum_i t_minus_i / ((p + q) x_io) + sum_r t_plus_r / ((p + q) y_ro)
#   s.t. X'lambda - t_minus <= x_o,  Y'lambda + t_plus >= y_o,
#        lambda_o = 0, the returns-to-scale row, lambda, t >= 0
#
# and report Tone's (2002) ratio at the answer,
#
#   delta = (1 + mean(t_minus / x_o)) / (1 - mean(t_plus / y_o)).
#
# An inefficient DMU is dominated by the others, so t = 0 is feasible and
# delta = 1; an efficient one has to move, and delta > 1 measures how far.
# Unlike radial and SBM super-efficiency the program is always feasible --
# t absorbs any gap -- so no DMU is lost to infeasibility. The objective's
# weights are MIP's, which is why only measure = "mip" offers it. delta is
# invariant to the units of every column (each t is divided by its own
# level), so the scaled data give the same answer. A projected output that
# t_plus drives to zero or below leaves the denominator at or below zero;
# delta is then Inf, reported rather than hidden.
# ---------------------------------------------------------------------------
.dea_add_super <- function(X, Y, XR, YR, rts, n, nr, p, q) {
  rr <- .rts_row(rts)
  build <- function() {
    lp <- lpSolveAPI::make.lp(p + q + (!is.null(rr)), nr + p + q)
    lpSolveAPI::lp.control(lp,
      sense = "min", epsel = .DEA_CONSTANTS$LP_EPSEL,
      verbose = "neutral"
    )
    for (j in seq_len(nr)) {
      lpSolveAPI::set.column(lp, j, c(XR[j, ], YR[j, ], if (!is.null(rr)) 1))
    }
    for (i in seq_len(p)) lpSolveAPI::set.column(lp, nr + i, -1, i)
    for (r in seq_len(q)) lpSolveAPI::set.column(lp, nr + p + r, 1, p + r)
    lpSolveAPI::set.constr.type(lp, c(rep("<=", p), rep(">=", q), rr))
    if (!is.null(rr)) lpSolveAPI::set.rhs(lp, 1, p + q + 1L)
    lp
  }
  lp <- build()
  delta <- rep(NA_real_, n)
  status <- integer(n)
  for (o in seq_len(n)) {
    aim <- function(l) {
      lpSolveAPI::set.objfn(l, c(
        rep(0, nr), 1 / ((p + q) * X[o, ]),
        1 / ((p + q) * Y[o, ])
      ))
      lpSolveAPI::set.rhs(l, c(X[o, ], Y[o, ]), seq_len(p + q))
      lpSolveAPI::set.bounds(l,
        upper = rep(.LP_INF, nr),
        columns = seq_len(nr)
      )
      lpSolveAPI::set.bounds(l, upper = 0, columns = o)
      l
    }
    z <- .lp_solve_retry(aim(lp), function() aim(build()), final = c(0L, 1L))
    status[o] <- z$status
    if (!z$status %in% c(0L, 1L)) next
    v <- lpSolveAPI::get.variables(z$lp)
    tm <- v[nr + seq_len(p)]
    tp <- v[nr + p + seq_len(q)]
    num <- 1 + mean(tm / X[o, ])
    den <- 1 - mean(tp / Y[o, ])
    delta[o] <- if (den > 0) num / den else Inf
    # The weighted slack sum has one minimum, but it can be reached by more
    # than one t, and delta differs between them: on tied data the vertex the
    # solver stops at, and so the score, depended on the order of the DMUs.
    # Among the minimisers, report the smallest delta.
    if (delta[o] > 1) {
      d2 <- .dea_add_super_tie(
        X[o, ], Y[o, ], XR, YR, rr, o, nr, p, q,
        lpSolveAPI::get.objective(z$lp),
        feasible = is.finite(delta[o])
      )
      # The second stage may sit a hair (eps) above z*, which moves delta by
      # about 1e-8; only a real tie, a gap well beyond that, is taken.
      if (is.finite(d2) && d2 < delta[o] - 1e-6) {
        delta[o] <- d2
      }
    }
  }
  delta[is.finite(delta) & abs(delta - 1) < .DEA_CONSTANTS$TOL_EFF] <- 1
  list(delta = delta, status = status)
}

# The smallest delta among the minimisers of the additive super-efficiency
# program. delta = (1 + mean(t-/x_o)) / (1 - mean(t+/y_o)) is a ratio, so
# the Charnes-Cooper transformation makes this a linear program: with
# tau = 1 / (1 - mean(t+/y_o)) and (L, T-, T+) = tau * (lambda, t-, t+),
#
#   min  tau + mean(T- / x_o)
#   s.t. XR'L - T- <= tau x_o,  YR'L + T+ >= tau y_o,
#        tau - mean(T+ / y_o) = 1,
#        sum(w T) <= (z* + eps) tau     (stay at the first stage's minimum z*)
#        the returns-to-scale row with tau on its right, and L_o = 0.
#
# Solved through .lp_solve_retry(), as the first stage is: keeping the first
# stage's delta because one solve gave up would bring back the dependence on
# row order this program exists to remove. `feasible` says that the first
# stage's own delta was finite. Its solution then satisfies every row here, so
# a status 2 is a solver failure and is retried; where it was Inf there may be
# no minimiser with a positive denominator, and 2 is an answer.
#
# Returns NA when the program has no solution or none of the retries solves
# it, and the caller keeps the first stage's delta.
.dea_add_super_tie <- function(xo, yo, XR, YR, rr, o, nr, p, q, zstar,
                               feasible = TRUE) {
  build <- function() {
    .dea_add_super_tie_lp(xo, yo, XR, YR, rr, o, nr, p, q, zstar)
  }
  z <- .lp_solve_retry(build(), build,
    final = if (feasible) c(0L, 1L) else c(0L, 1L, 2L)
  )
  if (!z$status %in% c(0L, 1L)) {
    return(NA_real_)
  }
  lpSolveAPI::get.objective(z$lp)
}

.dea_add_super_tie_lp <- function(xo, yo, XR, YR, rr, o, nr, p, q, zstar) {
  nc <- nr + p + q + 1L
  tau <- nc
  nrow_lp <- p + q + 2L + (!is.null(rr))
  lp <- lpSolveAPI::make.lp(nrow_lp, nc)
  lpSolveAPI::lp.control(lp,
    sense = "min", epsel = .DEA_CONSTANTS$LP_EPSEL,
    verbose = "neutral"
  )
  rts_row <- if (!is.null(rr)) 1 else numeric(0)
  for (j in seq_len(nr)) {
    lpSolveAPI::set.column(lp, j, c(XR[j, ], YR[j, ], 0, 0, rts_row))
  }
  w_in <- 1 / ((p + q) * xo)
  w_out <- 1 / ((p + q) * yo)
  for (i in seq_len(p)) {
    lpSolveAPI::set.column(lp, nr + i, c(-1, w_in[i]), c(i, p + q + 2L))
  }
  for (r in seq_len(q)) {
    lpSolveAPI::set.column(
      lp, nr + p + r, c(1, -1 / (q * yo[r]), w_out[r]),
      c(p + r, p + q + 1L, p + q + 2L)
    )
  }
  eps <- 1e-10 * max(1, zstar)
  lpSolveAPI::set.column(
    lp, tau,
    c(-xo, -yo, 1, -(zstar + eps), if (!is.null(rr)) -1),
    seq_len(nrow_lp)
  )
  lpSolveAPI::set.constr.type(lp, c(
    rep("<=", p), rep(">=", q), "=", "<=",
    rr
  ))
  lpSolveAPI::set.rhs(lp, c(rep(0, p + q), 1, 0, if (!is.null(rr)) 0))
  lpSolveAPI::set.objfn(lp, c(rep(0, nr), 1 / (p * xo), rep(0, q), 1))
  lpSolveAPI::set.bounds(lp, upper = 0, columns = o)
  lp
}

# The sweep. Only the objective changes between measures, and only MIP's
# objective changes between DMUs -- RAM's weights come from the reference
# set's ranges and the unweighted model's are all 1, so both set the objective
# once and then vary nothing but the right-hand side.
.dea_additive <- function(X, Y, XR, YR, rts, measure, peers, n, nr, p, q) {
  S <- .lp_slack_build(XR, YR, rts)
  lp <- S$lp

  wx <- wy <- NULL
  if (identical(measure, "ram")) {
    # Ranges over the REFERENCE set: the technology's spread is what makes a
    # slack large or small, not the evaluated point's own level.
    rx <- apply(XR, 2L, function(v) diff(range(v)))
    ry <- apply(YR, 2L, function(v) diff(range(v)))
    # A variable with no spread contributes no scope for improvement; giving
    # it weight 0 is the limit of 1/R as R -> 0, and avoids a division by zero
    # that would otherwise make every score -Inf.
    wx <- ifelse(rx > .DEA_CONSTANTS$MIN_POS, 1 / ((p + q) * rx), 0)
    wy <- ifelse(ry > .DEA_CONSTANTS$MIN_POS, 1 / ((p + q) * ry), 0)
    lpSolveAPI::set.objfn(lp, c(rep(0, nr), wx, wy))
  } else if (identical(measure, "unweighted")) {
    lpSolveAPI::set.objfn(lp, c(rep(0, nr), rep(1, p + q)))
  }

  eff <- numeric(n)
  st <- integer(n)
  sx <- matrix(NA_real_, n, p)
  sy <- matrix(NA_real_, n, q)
  L <- if (peers) matrix(0, n, nr) else NULL

  # Point a program at DMU o. Factored out so the retry below repeats it
  # exactly: RAM and the unweighted model set their objective once outside the
  # loop, so a REBUILT program has to be given it again as well as the
  # right-hand side.
  aim <- function(lp, o, fresh = FALSE) {
    if (identical(measure, "mip")) {
      xo <- pmax(X[o, ], .DEA_CONSTANTS$MIN_POS)
      yo <- pmax(Y[o, ], .DEA_CONSTANTS$MIN_POS)
      lpSolveAPI::set.objfn(
        lp, c(rep(0, nr), 1 / ((p + q) * xo), 1 / ((p + q) * yo))
      )
    } else if (fresh) {
      lpSolveAPI::set.objfn(lp, if (identical(measure, "ram")) {
        c(rep(0, nr), wx, wy)
      } else {
        c(rep(0, nr), rep(1, p + q))
      })
    }
    lpSolveAPI::set.rhs(lp, c(X[o, ], Y[o, ]), seq_len(p + q))
  }

  fin <- .lp_final(X, Y, XR, YR)
  for (o in seq_len(n)) {
    aim(lp, o)
    # RETRY ON A FRESH LP, for the reason set out at length in .dea_radial():
    # the object is reused across all n DMUs and carries basis and
    # factorisation state, which for some right-hand sides is bad enough that
    # the solve gives up. Measured here: one DMU of 1200 under vrs returned
    # status 5 on the reused object and status 0 on a fresh one, five times
    # out of five. Without this it was reported NA -- a recoverable failure
    # presented as an unrecoverable one.
    #
    # This sweep used to carry its own two-stage copy of the retry, without the
    # scaling stage; it now uses the shared one. Infeasible (2) is final only
    # where it can be an answer -- see .lp_final().
    r <- .lp_solve_retry(lp, function() {
      l <- .lp_slack_build(XR, YR, rts)$lp
      aim(l, o, fresh = TRUE)
      l
    },
    final = fin
    )
    st[o] <- r$status
    if (!st[o] %in% c(0L, 1L)) {
      eff[o] <- NA_real_
      next
    }
    z <- lpSolveAPI::get.objective(r$lp)
    # RAM and MIP are normalized so that the objective is an inefficiency
    # share; the unweighted model has no such normalization and is reported
    # as the raw total it is.
    eff[o] <- if (identical(measure, "unweighted")) z else 1 - z
    v <- lpSolveAPI::get.variables(r$lp)
    if (peers) L[o, ] <- v[seq_len(nr)]
    sx[o, ] <- v[nr + seq_len(p)]
    sy[o, ] <- v[nr + p + seq_len(q)]
  }
  list(
    eff = eff, lambda = L, sx = sx, sy = sy, status = st,
    efficient_at = if (identical(measure, "unweighted")) 0 else 1
  )
}
