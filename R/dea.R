# ---------------------------------------------------------------------------
# dea() -- radial (Debreu-Farrell) technical efficiency.
#
# One function covers the whole radial family, because CCR, BCC, NIRS, NDRS
# and FDH are the SAME linear program under five different restrictions on
# sum(lambda).  Splitting them into five exported functions, as several
# packages do, hides that and makes the returns-to-scale comparison -- which
# needs three of them fitted on the same data -- look like three unrelated
# calls instead of one sweep.
#
# THE REFERENCE SET.  `xref`/`yref` separate the DMUs being SCORED from the
# DMUs that SPAN the technology.  They default to each other, which is
# ordinary DEA, and pulling them apart is what makes possible:
#
#   * scoring new units against a frontier estimated from a fixed sample;
#   * comparing a group against another group's frontier (metafrontiers);
#   * the Monte Carlo designs in which the estimator's convergence RATE is
#     measured, which require a fixed interior evaluation point and a growing
#     reference sample -- scoring every sample point against itself mixes
#     interior and boundary DMUs, and the boundary ones converge more slowly
#     and dominate the average.
# ---------------------------------------------------------------------------

dea <- function(x, y, data = NULL,
                rts = c("vrs", "crs", "nirs", "ndrs", "fdh"),
                orientation = c("in", "out"),
                slack = TRUE,
                super = FALSE,
                multipliers = FALSE,
                peers = TRUE,
                scaling = TRUE,
                xref = NULL, yref = NULL, dataref = NULL, ...) {
  .dea_check_flags(
    slack = slack, super = super, multipliers = multipliers,
    peers = peers, scaling = scaling
  )
  .dea_reject_dots(match.call(expand.dots = FALSE)$..., "dea", parent.frame())

  call <- match.call()
  rts <- .match_arg_ci(rts, c("vrs", "crs", "nirs", "ndrs", "fdh"), "rts")
  orientation <- .match_arg_ci(orientation, c("in", "out"), "orientation")
  t0 <- proc.time()[["elapsed"]]

  # Under vrs and fdh the radial score is translation invariant in the
  # variables it does not scale: the outputs in input orientation, the
  # inputs in output orientation. Negative values there are shifted for the
  # solve (see .dea_data()).
  tr <- if (rts %in% c("vrs", "fdh")) {
    (if (orientation == "in") "y" else "x")
  } else {
    character(0)
  }
  d <- .dea_data(x, y, data, xref, yref, dataref, super, "dea", translate = tr)
  X <- d$X
  Y <- d$Y
  XR <- d$XR
  YR <- d$YR
  if (d$translated && multipliers) {
    stop("multipliers = TRUE is not available when ",
      if (orientation == "in") "`y`" else "`x`", " has negative values: ",
      "the scores are computed on translated data, and the dual's ",
      "intercept would refer to the translated variables.",
      call. = FALSE
    )
  }
  n <- nrow(X)
  nr <- nrow(XR)
  p <- ncol(X)
  q <- ncol(Y)

  # Scale by the REFERENCE column means, and apply the same factors to the
  # evaluated points: the two sets have to sit in one coordinate system or the
  # comparison between them is not the one that was asked for.
  sc <- .dea_scale(XR, YR, scaling)
  XRs <- sc$X
  YRs <- sc$Y
  Xs <- sweep(X, 2L, sc$sx, "/")
  Ys <- sweep(Y, 2L, sc$sy, "/")

  if (multipliers && identical(rts, "fdh")) {
    stop("multipliers = TRUE is not available for rts = \"fdh\". The free ",
      "disposal hull is not convex, so it is not the feasible set of a ",
      "linear program and has no supporting price vector -- there is no ",
      "multiplier form to return, rather than one that is merely ",
      "unimplemented.",
      call. = FALSE
    )
  }

  # The multiplier sweep is a second family of programs over the same
  # technology, run only when asked for: it doubles the solve time and most
  # callers want the score, not the prices that support it.
  mult <- if (multipliers) {
    .dea_multipliers(
      Xs, Ys, XRs, YRs, rts, orientation, super, n, nr, p, q,
      sc$sx, sc$sy, d, colnames(X), colnames(Y)
    )
  } else {
    NULL
  }

  # ONE PROGRAM INSTEAD OF TWO, WHEN NOTHING NEEDS THE SECOND. With
  # slack = FALSE and peers = FALSE nothing is read from the envelopment
  # program that the multiplier program does not also give: the score is its
  # optimal value, by strong duality, and sum_lambda is the sum of its dual
  # prices on the reference rows. Solving both was the one race this package
  # lost to Benchmarking::dea.dual (0.044 s against 0.021 s at n = 120,
  # p = 3, q = 2), which solves only the dual.
  #
  # The two optima agree to solver tolerance, not exactly -- measured at
  # about 1e-11 over all four technologies and both orientations -- so eff
  # can differ in the last digits from a fit that asks for peers.
  # test-multipliers.R pins that agreement. Super-efficiency is excluded:
  # there the dual failed on far more DMUs than the envelopment program in
  # testing, and an infeasible envelopment program is the documented answer
  # that only the envelopment status reports cleanly.
  dual_only <- multipliers && !slack && !peers && !super &&
    !identical(rts, "fdh")

  out <- if (dual_only) {
    # `status` describes the envelopment program, as documented. Its dual is
    # UNBOUNDED (3) exactly when it is infeasible (2), which only an external
    # reference set can produce here.
    est <- mult$status
    est[est == 3L] <- 2L
    list(
      eff = mult$eff, lambda = NULL, sx = NULL, sy = NULL,
      status = est, sum_lambda = mult$sum_lambda
    )
  } else if (identical(rts, "fdh")) {
    .dea_fdh(Xs, Ys, XRs, YRs, orientation, super, n, nr, p, q)
  } else {
    .dea_radial(
      Xs, Ys, XRs, YRs, rts, orientation, super, slack, peers, n, nr,
      p, q
    )
  }

  # Snap to the boundary. A simplex solver returns 0.9999999998 where the
  # answer is exactly 1, and leaving that in makes every downstream "is this
  # DMU efficient" test a lottery.
  # Report DMUs that did not solve. dea() was the ONLY entry point that never
  # did this -- dea_sbm(), dea_add() and the price models all have called
  # .dea_report_unsolved() from the start -- so a numerical failure in the
  # radial path returned NA and said nothing.
  #
  # Under super-efficiency an infeasible program is the DOCUMENTED result, not
  # a fault: removing a DMU from its own reference set can leave nothing that
  # dominates it. Those are masked so the warning stays about real failures;
  # the NA is the signal there, and ?dea explains it.
  rep_status <- out$status
  if (super) rep_status[rep_status == 2L] <- 0L
  # Free disposal needs one dominating DMU, not a combination of them, and the
  # default wording would be wrong for it.
  .dea_report_unsolved(rep_status, n, d$self, "dea",
    requires = if (identical(rts, "fdh")) {
      "a single reference DMU"
    } else {
      "some convex combination of the reference DMUs"
    }
  )

  # The multiplier sweep has its own status, and until 1.0.3 nothing read it:
  # a dual that failed returned NA weights while `status` -- which describes
  # the ENVELOPMENT program -- kept saying 0. Same silent hole that
  # .dea_radial()'s stage two had.
  # On the dual-only path the score IS the multiplier program, so its
  # failures were already reported above as unsolved DMUs.
  if (!is.null(mult) && !dual_only) {
    .dea_report_mult_unsolved(mult$status, out$status, n, super)
  }

  tl <- .dea_radial_tail(out, X, Y, XR, YR, sc, d)
  eff <- tl$eff
  sx <- tl$sx
  sy <- tl$sy
  L <- tl$lambda

  structure(list(
    eff = eff, model = "radial", rts = rts, orientation = orientation,
    super = super,
    lambda = L, sum_lambda = out$sum_lambda,
    slack_x = sx, slack_y = sy,
    # Pareto-Koopmans efficiency: radially on the frontier AND no slack left.
    # The slacks were zeroed in the solver's units above, so "no slack" is an
    # exact test here and does not move with the units of the data.
    # Under super-efficiency an efficient DMU scores past 1 (or its program is
    # infeasible), so eff == 1 marked none of them; there it is the radial
    # judgement, since no slacks are computed.
    efficient = if (super) {
      e <- if (orientation == "in") eff >= 1 else eff <= 1
      e[is.na(eff) & out$status == 2L] <- TRUE
      e
    } else if (is.null(sx)) {
      eff == 1
    } else {
      eff == 1 & rowSums(sx != 0) == 0 & rowSums(sy != 0) == 0
    },
    status = out$status,
    # The multiplier form: v on the inputs, u on the outputs, u0 the
    # returns-to-scale intercept. NULL unless multipliers = TRUE.
    v = mult$v, u = mult$u, u0 = mult$u0, mult_status = mult$status,
    multipliers = multipliers,
    x = d$X0, y = d$Y0, xref = d$XR0, yref = d$YR0, self_ref = d$self,
    translated = d$translated,
    dmu = d$dmu, ref = d$ref, n = n, nref = nr, p = p, q = q,
    scaling = scaling, slack = slack,
    total_time = proc.time()[["elapsed"]] - t0,
    call = call
  ), class = "dea")
}

# The LP sweep, in scaled coordinates.  Kept separate from dea() so that
# dea_boot() can call it directly on resampled reference sets without
# re-validating the data B times.
# `nd` is NULL for the ordinary model, or a list of two logicals naming the
# NON-DISCRETIONARY inputs and outputs. It reaches both stages and means
# something slightly different in each, which is the part worth reading twice:
# at stage one only the ORIENTED side is scaled, so only that side's mask
# changes the radial score; at stage two both masks apply, because a slack the
# DMU cannot act on should earn it no credit whichever way the program is
# oriented. See ?dea_nd.
# How far from 1, and from a full weight on itself, a self-referenced DMU's
# optimum may sit and still be read as its own vertex. Kept here rather than
# in .DEA_CONSTANTS only so that this change and the open edge-case PR do not
# edit the same file; it can move there once both are in.
.TOL_SELF_PEER <- 1e-6

# THE DOMINATION SCREEN (B3). Indices of the rows of (X, Y) that no other row
# dominates, i.e. that no other DMU matches or beats in every input and every
# output while beating it in at least one. Identical rows do not dominate
# each other, so both stay.
#
# Dropping a dominated reference column j cannot change any optimum of the
# radial or slack programs. If DMU k dominates j, moving j's weight in any
# feasible lambda onto k keeps every row feasible (k uses no more of each
# input and makes no less of each output) and leaves sum(lambda) alone, so
# each returns-to-scale row survives too; the radial objective does not see
# lambda, and the slack objective can only rise. So both programs have an
# optimum without column j, and the same optimal value with or without it.
# Non-discretionary rows are rows like any other here.
#
# What the screen cannot keep is the simplex's path. With fewer columns
# lpSolve reaches the same optimum from a different basis, so values agree to
# solver tolerance rather than to the last bit. Measured on the B2 grid
# (dea_sim, p + q from 2 to 8, crs, vrs, nirs and ndrs, both orientations,
# n = 100 and 200, 480 fits): `efficient`, `status` and every peer set are
# identical, scores differ by at most 4e-11, slacks by 9e-9 and lambda by
# 5e-8. test-screen.R pins those.
#
# Sorted by row sum first (a dominator's sum is strictly larger), so each row
# is compared only with the rows before it that were kept.
.dea_screen <- function(X, Y) {
  n <- nrow(X)
  A <- cbind(-X, Y) # dominance is "at least as large" in all of A
  d <- ncol(A)
  ord <- order(-rowSums(A))
  At <- t(A[ord, , drop = FALSE])
  # Compared only with the rows kept so far. Dominance is transitive, so a row
  # dominated by an earlier row is also dominated by an earlier row that is not
  # itself dominated: the rows dropped are exactly those a comparison with
  # every earlier row drops, and the keepers are usually few.
  K <- matrix(0, d, n)
  m <- 0L
  dom <- logical(n)
  for (i in seq_len(n)) {
    a <- At[, i]
    if (m > 0L) {
      Km <- K[, seq_len(m), drop = FALSE]
      ge <- colSums(Km >= a) == d
      if (any(ge) && any(colSums(Km[, ge, drop = FALSE] > a) > 0L)) {
        dom[i] <- TRUE
        next
      }
    }
    m <- m + 1L
    K[, m] <- a
  }
  sort(ord[!dom])
}

# The tail that dea() and dea_nd() share, once: scores within TOL_EFF of 1
# snapped to 1, slacks zeroed and unscaled, lambda cleaned, names attached.
# Written out twice until 1.2.0, so a fix to one had to be remembered in the
# other.
.dea_radial_tail <- function(out, X, Y, XR, YR, sc, d) {
  eff <- out$eff
  eff[is.finite(eff) & abs(eff - 1) < .DEA_CONSTANTS$TOL_EFF] <- 1
  names(eff) <- d$dmu

  sx <- out$sx
  sy <- out$sy
  if (!is.null(sx)) {
    # The tolerance is applied in the SOLVER's units, before unscaling. Applied
    # after, it made `efficient` depend on the units of the data: multiplying
    # every column by 1000 turned 2 of 50 DMUs from efficient to not.
    sx <- .dea_zero_slack(sx, XR, sc$sx)
    sy <- .dea_zero_slack(sy, YR, sc$sy)
    sx <- sweep(sx, 2L, sc$sx, "*") # back into the caller's units
    sy <- sweep(sy, 2L, sc$sy, "*")
    dimnames(sx) <- list(d$dmu, colnames(X))
    dimnames(sy) <- list(d$dmu, colnames(Y))
  }
  L <- out$lambda
  if (!is.null(L)) {
    L <- .dea_clean_lambda(L, X, Y, XR, YR)
    dimnames(L) <- list(d$dmu, d$ref)
  }
  list(eff = eff, sx = sx, sy = sy, lambda = L)
}

.dea_radial <- function(Xs, Ys, XRs, YRs, rts, orientation, super, slack,
                        peers, n, nr, p, q, nd = NULL) {
  fixed <- if (is.null(nd)) {
    NULL
  } else if (identical(
    orientation,
    "in"
  )) {
    nd$x
  } else {
    nd$y
  }
  if (!is.null(fixed) && !any(fixed)) fixed <- NULL
  eff <- numeric(n)
  st <- integer(n)
  L <- if (peers) matrix(0, n, nr) else NULL
  suml <- numeric(n)
  # Self-referenced and not super: status 2 is a solver failure, not an
  # answer. Where this was found is recorded at .lp_final().
  final <- .lp_final(Xs, Ys, XRs, YRs, super)
  # Where DMU o is column o of its own reference set; see the snap below.
  own <- !super && identical(Xs, XRs) && identical(Ys, YRs)
  vertex <- logical(n)
  # THE DOMINATION SCREEN (B3). A reference column that another column
  # dominates is dropped before either program is built; see .dea_screen()
  # for why that cannot change an answer. Not under super-efficiency, where a
  # DMU dropped from the reference set is one that super = TRUE must be able
  # to exclude by its own index. `keep` indexes the columns that stay and
  # `col[o]` is DMU o's own column among them on a self-referenced fit (NA for
  # a dropped DMU, which is then scored against a set it is not in, but that
  # holds its dominator). The lambda matrix keeps all nr columns, with zeros
  # for the dropped ones.
  keep <- if (super) seq_len(nr) else .dea_screen(XRs, YRs)
  col <- if (own) match(seq_len(n), keep) else rep(NA_integer_, n)
  if (length(keep) < nr) {
    XRs <- XRs[keep, , drop = FALSE]
    YRs <- YRs[keep, , drop = FALSE]
  }
  B <- .lp_radial_build(XRs, YRs, rts, orientation)

  for (o in seq_len(n)) {
    # Three stages, all in .lp_radial_solve(): the reused object, then a fresh
    # one, then a fresh one with a different scaling mode. An infeasible
    # program (status 2) is retried only where it cannot be an answer (see
    # .lp_final()) -- otherwise it is a statement about the data, and under
    # super-efficiency it is the expected one.
    #
    # Stage one DOES fail where stage two does; this file used to say it had
    # not been observed to, which was true only because nobody had looked with
    # a wide enough sweep. Measured afterwards: 1 fit in 480 on the default
    # Cobb-Douglas design at n = 400, p = 3, output-oriented vrs. Every case
    # found was a DMU that NO other DMU weakly dominates in all inputs, so the
    # feasible set is a sliver around the single vertex lambda = e_o, and the
    # rebuild alone cannot help -- a fresh object failed five times out of five
    # on the same program. See .lp_solve_retry().
    r <- .lp_radial_solve(B, XRs, YRs, rts, orientation, Xs, Ys, o,
      exclude = if (super) o else NULL, fixed = fixed,
      final = final
    )
    # ITS OWN PEER IS EFFICIENT. lambda = e_o with a score of exactly 1 is
    # always feasible, so an optimum that keeps all but a rounding error of
    # the weight on the DMU itself, and reports a score a rounding error from
    # 1, is that vertex. dea_sim(150, 3, 2, returns = 0.7, seed = 23), vrs,
    # output-oriented: DMU 4 came back phi = 1 + 1.2e-8 through lambda_4 =
    # 1 - 2.3e-8 and lambda_17 = 2.3e-8 -- above TOL_EFF, so marked
    # inefficient -- where the multiplier program (and Benchmarking) give
    # exactly 1. Widening TOL_EFF instead would snap genuine scores: the same
    # 960-fit sweep has DMUs at 1 - 8.8e-7 and 1 + 9.6e-7 that both programs
    # agree on, and each of those puts NO weight on itself.
    #
    # The score and the lambda row are snapped only after stage two (see the
    # end of this function). Stage two's right-hand side is snapped too, but
    # on its own terms -- see "A DMU THAT IS ITS OWN VERTEX" below. When B1
    # first tried it, without dropping the DMU's own column, it moved slacks
    # of order 1e-6 and flipped `efficient` for DMU 108 of seed 12; that DMU's
    # 1.1.0 slack of 2.3e-6 is one of the solver's spurious ones (its
    # renormalised peers sit 2.9e-4 outside the DMU in one output), and B2
    # reports it efficient.
    if (own && !is.na(col[o]) && r$status %in% c(0L, 1L) &&
      abs(r$eff - 1) < .TOL_SELF_PEER &&
      r$lambda[col[o]] > 1 - .TOL_SELF_PEER) {
      vertex[o] <- TRUE
    }
    eff[o] <- r$eff
    st[o] <- r$status
    suml[o] <- if (all(is.na(r$lambda))) NA_real_ else sum(r$lambda)
    if (peers) {
      if (anyNA(r$lambda)) L[o, ] <- NA_real_ else L[o, keep] <- r$lambda
    }
  }

  # Stage two runs from the RADIAL projection, so it needs stage one's theta.
  # Skipped under super-efficiency: the projection there is onto a frontier
  # the DMU is not part of, and the residual slack is not a Pareto-Koopmans
  # statement about the observed technology.
  sx <- sy <- NULL
  if (slack && !super) {
    S <- .lp_slack_build(XRs, YRs, rts, nd$x, nd$y)
    sx <- matrix(0, n, p)
    sy <- matrix(0, n, q)
    for (o in seq_len(n)) {
      if (!is.finite(eff[o])) {
        sx[o, ] <- NA_real_
        sy[o, ] <- NA_real_
        next
      }
      # A DMU scored 1 starts stage two from its OBSERVED point, not from
      # eff[o] times it. Stage one knows eff[o] only to about 1e-12, and a
      # right-hand side 1e-12 outside the DMU's own point is one the slack
      # program can reach only by shifting weight off the DMU, which is where
      # the spurious slacks below came from. eff[vertex] is set to 1 after the
      # loop in any case, and TOL_EFF is the tolerance `efficient` uses.
      e_o <- eff[o]
      if (vertex[o] || abs(e_o - 1) < .DEA_CONSTANTS$TOL_EFF) e_o <- 1
      rhs_x <- if (orientation == "in") e_o * Xs[o, ] else Xs[o, ]
      rhs_y <- if (orientation == "in") Ys[o, ] else e_o * Ys[o, ]
      # A non-discretionary row was never scaled by theta at stage one, so
      # stage two has to start from the DMU's own level rather than from the
      # radial projection. Using eff[o] * x here would ask the slack program to
      # reach a level the radial program never claimed was attainable.
      if (!is.null(fixed)) {
        if (orientation == "in") {
          rhs_x[fixed] <- Xs[o, fixed]
        } else {
          rhs_y[fixed] <- Ys[o, fixed]
        }
      }
      # A DMU THAT IS ITS OWN VERTEX IS SOLVED WITHOUT ITS OWN COLUMN (B2).
      # Before 1.2.0 such a DMU kept a slack of 1e-8 to 9e-6 in a few fits
      # per hundred at p + q = 8, and lost it when the rows were reordered or
      # dominated DMUs were deleted: 8 to 15 `efficient` flips per 640 fits.
      # Every one had the same shape. Stage two's lambda was e_o minus 1e-9 to
      # 4e-5, spread over 3 to 7 other DMUs, and the slack bought with that
      # shift was a fraction of its size. Renormalising those other weights
      # to a convex combination lands OUTSIDE the DMU's own point -- 1e-4 above
      # it in one input on dea_sim(200, 3, 2, seed = 3), ndrs, output
      # orientation, DMU 165 -- so the slack was the solver trading a 1e-10
      # miss on a constraint for a 1e-8 gain in the objective.
      #
      # Dropping column o removes that direction without changing the answer.
      # With the right-hand side at the DMU's own point (set above), any
      # feasible lambda with lambda_o < 1 rescales to lambda' = lambda_-o /
      # (1 - lambda_o), which is feasible WITHOUT column o (the rts row
      # survives: sum 1, <= 1 or >= 1 is kept by the rescaling) and carries
      # slack s / (1 - lambda_o) >= s. So the program without o has a positive
      # optimum exactly when the full one does, and is infeasible exactly when
      # lambda = e_o is the only point -- which is slack zero. Status 2 is
      # therefore an answer here, not a failure, and is read as that vertex.
      #
      # Measured on the B2 grid (dea_sim, p + q from 2 to 8, crs, vrs, nirs
      # and ndrs, both orientations): 0 flips under reordering at n = 100, 200
      # (1280 fits each) and 300, 0 under deleting dominated DMUs at n = 100
      # and 200, where 1.1.0 had 7. Against 1.1.0 on the unpermuted grid
      # (960 fits) every score is identical and 7 DMUs gain `efficient`, each
      # a vertex whose 1.1.0 slack fails the renormalisation test above; on
      # B1's design (dea_sim(150, 3, 2, returns = 0.7), seeds 1 to 60, 480
      # fits) the same holds for the 8 that gain it, DMU 108 of seed 12 among
      # them, and none loses it.
      z <- .lp_slack_solve(S, XRs, YRs, rts, rhs_x, rhs_y,
        exclude = if (vertex[o]) col[o]
      )
      if (vertex[o] && z$status == 2L) {
        z <- list(
          status = 0L, lambda = replace(numeric(nrow(XRs)), col[o], 1),
          sx = numeric(p), sy = numeric(q)
        )
      }
      # RETRY ON A FRESH LP. The single object is reused across all n DMUs and
      # only its right-hand side is rewritten -- that is where this package's
      # speed comes from -- but lpSolveAPI carries basis and factorisation
      # state along with it, and for some right-hand sides that inherited
      # state is bad enough that the solve gives up with status 5.
      #
      # It is not a tolerance problem and loosening epsel does not touch it:
      # of 56 failures on a 1200-DMU variable-returns fit, epsel from 1e-12 to
      # 1e-9 fixed one, every scaling mode fixed at most a quarter, and
      # guess.basis() fixed one -- while REBUILDING THE OBJECT fixed all 56.
      # So the state is the cause and a fresh object is the remedy.
      #
      # The cost is bounded by how often it happens: about 5% of DMUs at
      # n = 1200 under vrs, none at all under crs, and none at small n. Paying
      # a rebuild on those is far cheaper than rebuilding for everyone, which
      # is the alternative that would undo the design.
      # STAGE TWO'S STATUS HAS TO BE RECORDED. It was not, and the hole was
      # silent: a slack program that failed returned NA slacks while `status`
      # kept stage one's 0, no warning was raised, and `efficient` became NA
      # for that DMU with nothing to say why. Found when a 1200-DMU fit gave
      # one NA slack row that disappeared once the reference set was thinned --
      # i.e. it was a conditioning failure on the larger program all along.
      #
      # Stage one's status is kept where stage two succeeded, so a DMU that is
      # infeasible radially still reports 2 rather than being overwritten.
      if (!z$status %in% c(0L, 1L)) st[o] <- z$status
      sx[o, ] <- z$sx
      sy[o, ] <- z$sy
      # Stage two's lambda is the one that survives a Pareto-Koopmans
      # projection, so it replaces stage one's where both exist.
      if (peers && !any(is.na(z$lambda))) {
        L[o, ] <- 0
        L[o, keep] <- z$lambda
      }
    }
  }
  # The vertex is lambda = e_o, so the weights are snapped with the score:
  # otherwise peers() still lists the 2.3e-8 on DMU 17 (above its 1e-8
  # threshold) and peers(count = TRUE) credits DMU 17 with a referrer.
  # Not where stage two left slack that dea() will report (above TOL_SLACK
  # in these, the solver's, units): there stage two's lambda is the one that
  # produces that slack, and e_o would contradict it, since the slack at e_o
  # is zero. 9 of the 28,146 snapped rows in the 960-fit sweep are such
  # DMUs (score 1, slack of 1e-8 to 2e-6, not efficient); whether that slack
  # is real is B2's question.
  eff[vertex] <- 1
  suml[vertex] <- 1
  if (peers) {
    for (o in which(vertex)) {
      # NA slacks (a stage-two failure) leave stage one's lambda alone; the
      # test below used to stop dea() with "missing value where TRUE/FALSE
      # needed" when it met one.
      if (!is.null(sx) && (anyNA(sx[o, ]) || anyNA(sy[o, ]) ||
        any(abs(sx[o, ]) >= .DEA_CONSTANTS$TOL_SLACK) ||
        any(abs(sy[o, ]) >= .DEA_CONSTANTS$TOL_SLACK))) {
        next
      }
      L[o, ] <- 0
      L[o, o] <- 1
    }
  }
  list(eff = eff, lambda = L, sx = sx, sy = sy, status = st, sum_lambda = suml)
}

# The multiplier sweep, and the unscaling that has to go with it.
#
# SCALING IS NOT NEUTRAL FOR THE WEIGHTS, even though it is neutral for the
# score. Columns were divided by their reference means before solving, so a
# weight returned by the solver applies to x_i / sx_i and not to x_i; the
# weight the caller asked about is therefore v_i / sx_i. Returning the solver's
# numbers unchanged would give weights that satisfy v'x_o = 1 in units nobody
# supplied. u0 needs no such correction -- it multiplies the constant 1, which
# has no units.
.dea_multipliers <- function(Xs, Ys, XRs, YRs, rts, orientation, super,
                             n, nr, p, q, sx, sy, d, xnames, ynames) {
  M <- .lp_mult_build(XRs, YRs, rts, orientation)
  V <- matrix(NA_real_, n, p)
  U <- matrix(NA_real_, n, q)
  u0 <- rep(NA_real_, n)
  st <- integer(n)
  ef <- sl <- rep(NA_real_, n)
  for (o in seq_len(n)) {
    r <- .lp_mult_at(M, Xs, Ys, o, exclude = if (super) o else NULL)
    # RETRY ON A FRESH LP, for the same reason stage two of .dea_radial()
    # does: the object is reused across all n DMUs and carries basis and
    # factorisation state, which for some DMUs is bad enough that the solve
    # gives up.
    #
    # NOTE WHAT IS RETRIED HERE AND NOT THERE. The envelopment path does NOT
    # retry an infeasible program, because infeasibility is an answer about
    # the data and under super-efficiency it is the expected one. In the DUAL
    # that reasoning inverts: if the envelopment program is feasible and
    # bounded then strong duality makes its dual feasible and bounded too, so
    # a dual reported INFEASIBLE is a contradiction rather than an answer, and
    # the dual of an infeasible envelopment program is UNBOUNDED (3), not
    # infeasible (2). So status 2 is retried here and status 3 is not an
    # error. Measured on a 40-DMU super-efficiency fit: four DMUs returned
    # status 2 on the reused object under crs, and a fresh object solved all
    # four to optimality.
    #
    # And then the same fallback settings as the envelopment ladder. Until
    # 2026-11-04 this stopped after the rebuild, and the degenerate-vertex DMU
    # that needs the primal simplex in the primal program (dea_sim(50, 2, 1,
    # returns = 1, seed = 41404), DMU 28) failed here too, with status 5.
    if (!r$status %in% c(0L, 1L, 3L)) {
      M2 <- .lp_mult_build(XRs, YRs, rts, orientation)
      r <- .lp_mult_at(M2, Xs, Ys, o, exclude = if (super) o else NULL)
      for (opt in .DEA_CONSTANTS$LP_FALLBACK) {
        if (r$status %in% c(0L, 1L, 3L)) break
        M3 <- .lp_mult_build(XRs, YRs, rts, orientation)
        .lp_control(M3$lp, opt)
        r <- .lp_mult_at(M3, Xs, Ys, o, exclude = if (super) o else NULL)
      }
    }
    V[o, ] <- r$v
    U[o, ] <- r$u
    u0[o] <- r$u0
    st[o] <- r$status
    ef[o] <- r$eff
    sl[o] <- r$sum_lambda
  }
  V <- sweep(V, 2L, sx, "/")
  U <- sweep(U, 2L, sy, "/")
  dimnames(V) <- list(d$dmu, xnames)
  dimnames(U) <- list(d$dmu, ynames)
  names(u0) <- d$dmu
  list(
    v = V, u = U, u0 = if (M$has0) u0 else NULL, status = st,
    eff = ef, sum_lambda = sl
  )
}

.dea_fdh <- function(Xs, Ys, XRs, YRs, orientation, super, n, nr, p, q) {
  if (super) {
    stop(
      "super = TRUE is not implemented for rts = \"fdh\". ",
      "Andersen-Petersen ",
      "super-efficiency removes the DMU from its own reference set; under ",
      "free disposal that leaves a DMU on the boundary of the input space ",
      "with no dominating peer at all, so the score is undefined rather ",
      "than merely infeasible for a large share of any sample.",
      call. = FALSE
    )
  }
  f <- .fdh_radial(Xs, Ys, XRs, YRs, orientation)
  L <- matrix(0, n, nr)
  ok <- is.finite(f$eff) & !is.na(f$peer)
  L[cbind(which(ok), f$peer[ok])] <- 1
  # The FDH projection is onto the dominating DMU itself, so the remaining
  # slack is available in closed form -- no second program needed.
  pk <- ifelse(is.na(f$peer), 1L, f$peer)
  projx <- if (orientation == "in") f$eff * Xs else Xs
  projy <- if (orientation == "in") Ys else f$eff * Ys
  sx <- projx - XRs[pk, , drop = FALSE]
  sy <- YRs[pk, , drop = FALSE] - projy
  sx[!ok, ] <- NA_real_
  sy[!ok, ] <- NA_real_
  # A DMU with no dominating peer is INFEASIBLE, and must say so. This used to
  # return integer(n) -- status 0, "optimal" -- for every DMU including the
  # failures, so an NA score was indistinguishable from a solved one through
  # the documented `status` field and dea() had nothing to warn about. Every
  # other path in the package reports 2 on the same data; free disposal was
  # alone in not doing so.
  #
  # 2 is lpSolve's infeasibility code even though no LP is solved here: the
  # point of `status` is to mean the same thing across models, and the FDH
  # program genuinely has no feasible point when nothing dominates the
  # evaluated DMU.
  #
  # Self-referenced fits cannot reach this -- a DMU always dominates itself --
  # so this only fires against an external `xref`/`yref`, which is exactly the
  # case .dea_report_unsolved() already calls expected.
  list(
    eff = f$eff, lambda = L, sx = sx, sy = sy,
    status = ifelse(ok, 0L, ifelse(f$unbounded, 3L, 2L)),
    sum_lambda = ifelse(ok, 1, NA_real_)
  )
}

# ---------------------------------------------------------------------------
# Shared front end: coerce, validate, and work out whether the evaluated and
# reference sets are the same one.
# ---------------------------------------------------------------------------
.dea_data <- function(x, y, data, xref, yref, dataref, super, model,
                      require_positive = FALSE, allow_negative = FALSE,
                      translate = character(0)) {
  .dea_check_data_arg(data)
  .dea_check_data_arg(dataref)
  X <- .dea_matrix(x, data, "x")
  Y <- .dea_matrix(y, data, "y")
  self <- is.null(xref) && is.null(yref)
  if (xor(is.null(xref), is.null(yref))) {
    stop("`xref` and `yref` must be given together: a reference technology ",
      "needs both its inputs and its outputs.",
      call. = FALSE
    )
  }
  if (self) {
    XR <- X
    YR <- Y
  } else {
    if (is.null(dataref)) dataref <- data
    XR <- .dea_matrix(xref, dataref, "xref")
    YR <- .dea_matrix(yref, dataref, "yref")
    if (ncol(XR) != ncol(X) || ncol(YR) != ncol(Y)) {
      stop("`xref` and `yref` have ", ncol(XR), " input(s) and ", ncol(YR),
        " output(s), but `x` and `y` have ", ncol(X), " and ", ncol(Y),
        ". Give the reference set the same variables in the same order.",
        call. = FALSE
      )
    }
    # Columns are matched by name when both sides are named after the same
    # variables, as prices and directions are. They were matched by position
    # alone, so a data frame `xref` with the same columns in another order
    # scored every DMU against a technology with its inputs swapped, and
    # nothing warned. Names that share nothing (or none at all) keep the
    # positional reading.
    XR <- .align_by_name(XR, colnames(X), "xref", "inputs in `x`")
    YR <- .align_by_name(YR, colnames(Y), "yref", "outputs in `y`")
  }
  if (super && !self) {
    stop("super = TRUE removes each DMU from its own reference set, which is ",
      "only meaningful when the evaluated and reference sets are the same. ",
      "With an explicit `xref`/`yref` the DMU is already outside the ",
      "technology it is scored against.",
      call. = FALSE
    )
  }
  # AFFINE DISPLACEMENT (Ali and Seiford 1990). Where the technology is
  # translation invariant in a set of variables -- the variables a radial
  # score holds fixed, under a returns-to-scale row that makes the weights
  # sum to one -- adding a constant to every DMU's value of such a variable
  # changes no score, slack or peer. A column of those variables with a
  # negative value is therefore shifted, here and for the reference set
  # alike, so that its smallest value is 1, and the sign checks below see
  # the shifted data. The caller keeps the original data for everything it
  # reports; only the programs are solved on the shifted copy.
  shift_x <- numeric(ncol(X))
  shift_y <- numeric(ncol(Y))
  X0 <- X
  Y0 <- Y
  XR0 <- XR
  YR0 <- YR
  if (length(translate) && nrow(X) && nrow(XR)) {
    sh <- function(A, B) {
      m <- pmin(apply(A, 2L, min), apply(B, 2L, min))
      ifelse(m < 0, 1 - m, 0)
    }
    if ("x" %in% translate && ncol(X) == ncol(XR)) {
      shift_x <- sh(X, XR)
      X <- sweep(X, 2L, shift_x, "+")
      XR <- sweep(XR, 2L, shift_x, "+")
    }
    if ("y" %in% translate && ncol(Y) == ncol(YR)) {
      shift_y <- sh(Y, YR)
      Y <- sweep(Y, 2L, shift_y, "+")
      YR <- sweep(YR, 2L, shift_y, "+")
    }
  }
  if (!allow_negative) {
    # The reference set is `x`/`y` on a self-referenced fit and `xref`/`yref`
    # otherwise; messages name whichever the caller passed.
    .dea_check(XR, YR, require_positive, model,
      xname = if (self) "x" else "xref",
      yname = if (self) "y" else "yref"
    )
    if (!self) .dea_check_eval(X, Y, require_positive, model)
  } else {
    # The sign checks do not apply here, but the shape checks do. They lived
    # only in .dea_check(), so dea_ddf(x[1:9, ], y) with 10 rows of y ran on
    # mismatched rows instead of stopping.
    .dea_check_rows(
      XR, YR, if (self) "x" else "xref",
      if (self) "y" else "yref"
    )
    if (!self) .dea_check_rows(X, Y, "x", "y")
  }
  list(
    X = X, Y = Y, XR = XR, YR = YR, self = self,
    X0 = X0, Y0 = Y0, XR0 = XR0, YR0 = YR0,
    shift_x = shift_x, shift_y = shift_y,
    translated = any(shift_x != 0) || any(shift_y != 0),
    dmu = .dea_dmu_names(X, Y, "x"),
    ref = .dea_dmu_names(XR, YR, if (self) NULL else "xref")
  )
}
