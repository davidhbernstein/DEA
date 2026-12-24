# ---------------------------------------------------------------------------
# dea_cross() -- cross-efficiency (Sexton, Silkman and Hogan 1986).
#
# Ordinary DEA lets every DMU choose the weights that flatter it most, which
# is what makes the scores generous and the efficient set large: at n close to
# p + q almost everything scores 1 and the ranking is empty.  Cross-efficiency
# answers that by making each DMU be judged by everyone else's weights too.
#
#   E[d, o] = (u_d' y_o) / (v_d' x_o)
#
# is DMU o's efficiency priced at DMU d's own optimal weights.  The diagonal
# E[d, d] is d's ordinary DEA score, the column mean is o's cross-efficiency,
# and the ranking that comes out of it is a peer appraisal rather than a
# self-appraisal.  It very rarely ties.
#
# THE WEIGHTS ARE NOT UNIQUE, AND THAT IS THE WHOLE DIFFICULTY.  An efficient
# DMU generally has a whole face of alternate optimal weight vectors, every
# one of them giving it the same score of 1 but giving OTHER DMUs quite
# different cross-efficiencies -- so a cross-efficiency computed from whatever
# vertex the solver happened to stop at is not reproducible across solvers,
# let alone across packages.  This is not a rounding problem; the spread is
# first-order.
#
# Doyle and Green (1994) fix it by choosing among the alternate optima with a
# stated secondary goal, holding the DMU's own score at theta_d and then
#
#   benevolent   maximizing the average cross-efficiency of everyone else
#   aggressive   minimizing it
#
# which brackets the answer instead of pretending to a single one.  Reporting
# both is the honest use: if a ranking survives from aggressive to benevolent
# it is a property of the data, and if it does not, it was a property of the
# solver.  `secondary = "none"` is available and is what most software does,
# but it is not the default here.
# ---------------------------------------------------------------------------

dea_cross <- function(x, y, data = NULL,
                      secondary = c("benevolent", "aggressive", "none"),
                      rts = c("crs", "vrs"),
                      self = TRUE,
                      scaling = TRUE,
                      xref = NULL, yref = NULL, dataref = NULL, ...) {
  .dea_check_flags(self = self, scaling = scaling)
  .dea_reject_dots(
    match.call(expand.dots = FALSE)$..., "dea_cross",
    parent.frame()
  )

  call <- match.call()
  secondary <- .match_arg_ci(
    secondary, c("benevolent", "aggressive", "none"),
    "secondary"
  )
  rts <- .match_arg_ci(rts, c("crs", "vrs"), "rts")
  t0 <- proc.time()[["elapsed"]]

  if (rts == "vrs" && secondary != "none") {
    stop("secondary = \"", secondary, "\" is defined here only for ",
      "rts = \"crs\". Under variable returns the cross-efficiency ratio ",
      "carries the intercept u0, is not bounded by 1 and can be negative, ",
      "so \"maximize everyone else's average\" is optimizing a quantity ",
      "that is not an efficiency. Use rts = \"crs\", or ",
      "secondary = \"none\" and read the result as descriptive.",
      call. = FALSE
    )
  }

  d <- .dea_data(x, y, data, xref, yref, dataref, FALSE, "dea_cross")
  X <- d$X
  Y <- d$Y
  XR <- d$XR
  YR <- d$YR
  n <- nrow(X)
  nr <- nrow(XR)
  p <- ncol(X)
  q <- ncol(Y)

  # The secondary goal is about the OTHER DMUs, and with a single rater there
  # are none: its objective row is all zeros, which lpSolveAPI rejected with
  # "Model has not been optimized" -- an error about the solver, not the data.
  if (nr < 2L && secondary != "none") {
    stop("secondary = \"", secondary,
      "\" chooses each rater's weights by their ",
      "effect on the other DMUs, and the reference set has only one DMU, ",
      "so there are none. Use secondary = \"none\", or score against a ",
      "reference set of at least two DMUs.",
      call. = FALSE
    )
  }

  # The RATERS are the reference DMUs and the RATED are the evaluated ones.
  # They coincide in ordinary use, and separating them is what lets a fixed
  # panel of raters score newcomers.
  fit <- .dea_quiet_dup_names(
    dea(XR, YR,
      rts = rts, orientation = "in", slack = FALSE,
      peers = FALSE, scaling = scaling, multipliers = TRUE
    )
  )
  V <- fit$v
  U <- fit$u
  u0 <- fit$u0 %||% rep(0, nr)

  if (secondary != "none") {
    dg <- .cross_secondary(XR, YR, fit$eff, nr, p, q, scaling,
      benevolent = identical(secondary, "benevolent")
    )
    V <- dg$v
    U <- dg$u
    # Said separately from the "fewer raters" warning below, which cannot tell
    # a solver failure from a zero denominator. The program always has an
    # answer (see .cross_secondary()), so a rater lost here is a numerical
    # failure that survived every retry, not a statement about the data.
    lost <- !dg$status %in% c(0L, 1L) & is.finite(fit$eff)
    if (any(lost)) {
      warning(sum(lost), " rater(s) lost their ", secondary, " weights: the ",
        "secondary program failed numerically (lpSolve status ",
        paste(sort(unique(dg$status[lost])), collapse = "/"), ") after ",
        "every retry, though it always has a solution. Their rows of ",
        "`cross_matrix` are NA. First: ",
        paste(utils::head(d$ref[lost], 5), collapse = ", "), ".",
        call. = FALSE
      )
    }
  }

  # E is nr x n: one ROW per rater, one COLUMN per rated DMU.
  denom <- V %*% t(X)
  numer <- U %*% t(Y) - u0
  bad <- abs(denom) < .DEA_CONSTANTS$MIN_POS
  denom[bad] <- NA_real_
  E <- numer / denom
  dimnames(E) <- list(d$ref, d$dmu)

  # A DMU's own appraisal is one of the n it receives. Dropping it (Doyle and
  # Green's "maverick" convention) is available because with small n the
  # diagonal, which is always the most generous entry in its column, pulls the
  # average up by 1/n of the whole gap.
  keep <- matrix(TRUE, nr, n)
  if (!self && d$self) diag(keep) <- FALSE
  Em <- E
  Em[!keep] <- NA_real_

  # An appraisal can be missing for two reasons, and averaging with
  # na.rm = TRUE alone would hide both. A rater whose weights did not solve
  # contributes an NA ROW; a rated DMU whose v'x is zero for some rater --
  # every input zero, say -- takes an NA in that COLUMN.
  #
  # Silently dropping them does not give a missing answer, it gives a
  # PLAUSIBLE WRONG ONE: a mean over fewer raters than the panel, reported as
  # though the whole panel had spoken. And a DMU with no usable appraisal at
  # all came out as NaN with `spread` -Inf, explained only by base R's "no
  # non-missing arguments to max" -- which says nothing a reader could act on.
  want <- colSums(keep)
  have <- colSums(!is.na(Em))
  cross <- rep(NA_real_, n)
  cross[have > 0L] <- colMeans(Em[, have > 0L, drop = FALSE], na.rm = TRUE)
  spread <- vapply(seq_len(n), function(j) {
    z <- Em[, j]
    z <- z[is.finite(z)]
    if (length(z) == 0L) NA_real_ else diff(range(z))
  }, numeric(1))
  names(cross) <- names(spread) <- d$dmu

  if (any(have == 0L)) {
    warning(sum(have == 0L), " of ", n, " rated DMU(s) received NO usable ",
      "appraisal and are reported as NA. This happens when the weights ",
      "of every rater value the DMU's inputs at zero -- most often ",
      "because its inputs are all zero, so v'x is zero whatever v is, ",
      "and the cross-efficiency ratio has no denominator. See ",
      "`cross_matrix` for which appraisals are missing.",
      call. = FALSE
    )
  }
  if (any(have > 0L & have < want)) {
    warning(sum(have > 0L & have < want), " of ", n, " rated DMU(s) were ",
      "scored by FEWER raters than the panel holds, and their means are ",
      "over the raters that did appraise them. The others are NA in ",
      "`cross_matrix`, either because a rater's weights did not solve ",
      "or because that rater values the DMU's inputs at zero.",
      call. = FALSE
    )
  }

  structure(list(
    eff = cross, model = "cross", rts = rts, secondary = secondary,
    self = self,
    cross_matrix = E, own = if (d$self) fit$eff else NULL, spread = spread,
    v = V, u = U, u0 = fit$u0,
    # Doyle and Green's maverick index: how much a DMU's self-appraisal
    # exceeds the appraisal it gets from everyone else. Large means a DMU that
    # looks efficient only under weights nobody else would choose. It needs a
    # self-appraisal to compare against, so it is NULL when the rated DMUs are
    # not among the raters -- an outsider has no diagonal entry.
    maverick = if (d$self) (fit$eff - cross) / cross else NULL,
    x = X, y = Y, xref = XR, yref = YR, self_ref = d$self,
    dmu = d$dmu, ref = d$ref, n = n, nref = nr, p = p, q = q,
    scaling = scaling,
    total_time = proc.time()[["elapsed"]] - t0,
    call = call
  ), class = "dea_cross")
}

# ---------------------------------------------------------------------------
# The Doyle-Green secondary program, for rater d:
#
#   max / min  u' sum_{o != d} y_o
#   s.t.       v' sum_{o != d} x_o = 1
#              u'y_d - theta_d v'x_d = 0        <- d's own score is held fixed
#              u'Y_j - v'X_j <= 0               for every j
#              u, v >= 0
#
# Rows 1 and 2 both move with d, and row 2's coefficients move with theta_d as
# well, so only the technology rows are built once here -- still the majority
# of the matrix.
# ---------------------------------------------------------------------------
# The largest constraint violation an "optimal" secondary solve may carry, in
# the solver's (column-mean scaled) units. See the note in the loop below.
.CROSS_VIOLATION_TOL <- 1e-8

# The same bound for the rows recomputed in R from the weights. Measured
# 2026-12-21 over 25,200 secondary solves (n = 100 to 400, p = 1 to 3, q = 1 to
# 2, both secondary goals): the worst was 2.7e-9 and 99.9% were under 1e-10.
# The broken solves this exists for break a row by 2.5e-4 (seed 30065) to 1e-3
# (seed 31373). 1e-6 sits more than 200 times from each, wider than the solver
# check's margin, because a false alarm here would send a sound solve down the
# ladder on a platform no one measured.
.CROSS_WEIGHT_TOL <- 1e-6

# The largest amount by which weights w = (v, u) break rater dd's secondary
# program, computed from the weights themselves and the scaled data rather
# than from the solver's own account of its rows. Same rows, same units, as
# the program built in .cross_secondary(): the normalisation, the held score,
# and u'Y_j - v'X_j <= 0 for every j.
.cross_violation <- function(w, dd, Xs, Ys, sumx, theta, p) {
  v <- w[seq_len(p)]
  u <- w[-seq_len(p)]
  if (!all(is.finite(w))) {
    return(Inf)
  }
  r1 <- sum((sumx - Xs[dd, ]) * v) - 1
  r2 <- sum(Ys[dd, ] * u) - theta[dd] * sum(Xs[dd, ] * v)
  vx <- drop(Xs %*% v)
  tech <- drop(Ys %*% u) - vx
  # The same rows as ratios: how far each DMU's score at these weights, the
  # number dea_cross() reports, goes above 1. A row broken by an absolute
  # 1e-7 is a score of 1.2 when v'x_j is 5e-7, and the absolute test alone
  # passed that. Over 25,200 sound solves (2026-12-22) the worst was 4.2e-9.
  pos <- vx > .DEA_CONSTANTS$MIN_POS
  ratio <- if (any(pos)) max(tech[pos] / vx[pos]) else 0
  max(0, abs(r1), abs(r2), tech, ratio, -w)
}

.cross_secondary <- function(XR, YR, theta, nr, p, q, scaling, benevolent) {
  sc <- .dea_scale(XR, YR, scaling)
  Xs <- sc$X
  Ys <- sc$Y
  sumx <- colSums(Xs)
  sumy <- colSums(Ys)

  nv <- p + q
  # Built as a function so the program can be REBUILT: see .lp_solve_retry().
  build <- function() {
    lp <- lpSolveAPI::make.lp(2L + nr, nv)
    lpSolveAPI::lp.control(lp,
      sense = if (benevolent) "max" else "min",
      epsel = .DEA_CONSTANTS$LP_EPSEL, verbose = "neutral"
    )
    for (i in seq_len(p)) lpSolveAPI::set.column(lp, i, c(0, 0, -Xs[, i]))
    for (r in seq_len(q)) lpSolveAPI::set.column(lp, p + r, c(0, 0, Ys[, r]))
    lpSolveAPI::set.constr.type(lp, c("=", "=", rep("<=", nr)))
    lpSolveAPI::set.rhs(lp, c(1, 0, rep(0, nr)))
    lp
  }
  aim <- function(lp, dd) {
    lpSolveAPI::set.row(lp, 1L, c(sumx - Xs[dd, ], rep(0, q)))
    lpSolveAPI::set.row(lp, 2L, c(-theta[dd] * Xs[dd, ], Ys[dd, ]))
    lpSolveAPI::set.objfn(lp, c(rep(0, p), sumy - Ys[dd, ]))
  }
  lp <- build()

  # THIS PROGRAM HAS NO INFEASIBLE OR UNBOUNDED ANSWER, so only 0 and 1 are
  # final. Feasible: d's own optimal multipliers, rescaled to meet row 1,
  # satisfy row 2 because theta_d IS their optimum, and every technology row
  # because they are a CRS multiplier solution. Bounded: summing the
  # technology rows over o != d gives u' sum y_o <= v' sum x_o = 1.
  #
  # It used to have no retry at all, and a failure left the rater's weights NA
  # with only the generic "fewer raters" warning. Measured 2026-11-03 over 5000
  # designs at n = 200 and 600 at n = 600: 4 raters lost, all benevolent --
  # three status 5 and one FALSE status 2 on an efficient rater. A fresh object
  # recovered three; the n = 600 case (seed 30065) failed fresh as well and
  # needed the scaling stage, so the whole ladder is needed, not just a rebuild.
  st <- integer(nr)
  V <- matrix(NA_real_, nr, p)
  U <- matrix(NA_real_, nr, q)
  for (dd in seq_len(nr)) {
    aim(lp, dd)
    # AN "OPTIMAL" ANSWER IS CHECKED BEFORE IT IS USED. On the R 4.0.0 CI
    # cell (lpSolveAPI 5.5.2.0-17.9 built from source on ubuntu-22.04), rater
    # 154 of dea_sim(200, 3, 2, returns = 0.6, seed = 31373), benevolent, came
    # back status 0 with weights that scored another DMU 1.215 -- a row of this
    # program broken by about 1e-3 -- in 2 of about 17 runs, silently. Over
    # 11,880 secondary solves on 108 designs here, the worst violation of an
    # accepted solve was 1.9e-9 and none exceeded 1e-8, so 1e-8 separates
    # rounding from a broken answer by a factor of 1e5 on the broken side.
    #
    # That check alone did not hold. It read the row activities lpSolve reports
    # (get.constraints), and the same CI cell went on failing the same way,
    # 1.215 again, on main at f892ee0 and on PR #36 -- after the check was in. A
    # solve whose reported rows disagree with its own variables passes a check
    # that trusts the rows. So the rows are now ALSO recomputed here, in R, from
    # the weights that are actually used: what the caller receives is what is
    # checked.
    #
    # And the weights used are the very numbers that were checked, kept from
    # the check, rather than read from the solver a second time.
    kept <- new.env(parent = emptyenv())
    z <- .lp_solve_retry(lp, function() {
      l <- build()
      aim(l, dd)
      l
    },
    final = c(0L, 1L),
    accept = function(l) {
      w <- lpSolveAPI::get.variables(l)
      ok <- .lp_violation(l) <= .CROSS_VIOLATION_TOL &&
        .cross_violation(w, dd, Xs, Ys, sumx, theta, p) <=
          .CROSS_WEIGHT_TOL
      if (ok) kept$w <- w
      ok
    }
    )
    st[dd] <- z$status
    if (!st[dd] %in% c(0L, 1L)) next
    v <- kept$w
    V[dd, ] <- v[seq_len(p)]
    U[dd, ] <- v[p + seq_len(q)]
  }
  # Back into the caller's units, exactly as in .dea_multipliers().
  list(v = sweep(V, 2L, sc$sx, "/"), u = sweep(U, 2L, sc$sy, "/"), status = st)
}
