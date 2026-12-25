# ---------------------------------------------------------------------------
# dea_ddf() -- the directional distance function of Chambers, Chung and Fare
# (1996).
#
#   beta_o = max beta  s.t.  X'lambda <= x_o - beta g_x
#                            Y'lambda >= y_o + beta g_y
#
# The radial measures are the special cases g = (x_o, 0) and g = (0, y_o):
# with the first, beta = 1 - theta; with the second, beta = phi - 1.  What the
# general form buys is threefold and each part matters in practice.
#
# 1. INPUTS AND OUTPUTS MOVE TOGETHER.  A radial measure has to choose a side.
#    g = (x_o, y_o) contracts inputs and expands outputs at once, which is the
#    question most efficiency studies actually ask.
#
# 2. ZEROS AND NEGATIVES ARE FINE.  beta is an ADDITIVE contraction, so
#    nothing is divided by a DMU's own level.  A zero output makes the radial
#    output score undefined and the SBM undefined; here it is just a number.
#    Negative values -- net income, net exports, a pollutant measured as an
#    abatement credit -- work under a fixed direction for the same reason.
#
# 3. THE DIRECTION IS AN ASSUMPTION YOU CAN SEE.  A radial model also picks a
#    direction; it just does not say so.
#
# UNITS.  beta is scale invariant when g is proportional to the DMU's own
# data, and NOT when g is fixed -- doubling an input's units halves the beta
# needed to move one unit of g.  That is a property of the estimand, not a
# defect, but it means a fixed direction must be stated in the same units as
# the data.  When `scaling = TRUE` the direction is rescaled with the data, so
# the reported beta is the one the caller's own units imply.
#
# Variable layout: beta (1), lambda (n).  beta is left FREE: for an observed
# DMU beta >= 0 always, since beta = 0 is feasible, but the same program
# evaluated at a point outside the technology has a genuinely negative
# solution and clamping it at zero would report that point as efficient.
# ---------------------------------------------------------------------------

dea_ddf <- function(x, y, data = NULL,
                    direction = c("both", "in", "out", "unit", "mean", "range"),
                    rts = c("vrs", "crs", "nirs", "ndrs"),
                    slack = TRUE,
                    peers = TRUE,
                    scaling = TRUE,
                    xref = NULL, yref = NULL, dataref = NULL, ...) {
  .dea_check_flags(slack = slack, peers = peers, scaling = scaling)
  .dea_reject_dots(
    match.call(expand.dots = FALSE)$..., "dea_ddf",
    parent.frame()
  )

  call <- match.call()
  rts <- .match_arg_ci(rts, c("vrs", "crs", "nirs", "ndrs"), "rts")
  t0 <- proc.time()[["elapsed"]]

  # Deliberately NOT .dea_check()'s non-negativity rule -- handling data of
  # either sign is the reason this estimator exists.
  d <- .dea_data(x, y, data, xref, yref, dataref, FALSE, "dea_ddf",
    allow_negative = TRUE
  )
  X <- d$X
  Y <- d$Y
  XR <- d$XR
  YR <- d$YR
  n <- nrow(X)
  nr <- nrow(XR)
  p <- ncol(X)
  q <- ncol(Y)
  if (nr < 3 * (p + q)) {
    warning("Only ", .dea_count(nr, "reference DMU"), " for ",
      .dea_count(p, "input"), " and ", .dea_count(q, "output"),
      "; with n < 3(p+q) most DMUs are efficient by dimension ",
      "alone.",
      call. = FALSE
    )
  }
  dmu <- d$dmu

  G <- .ddf_direction(direction, X, Y, XR, YR, n, p, q)
  sc <- .dea_scale(XR, YR, scaling && all(XR > 0) && all(YR > 0))
  XRs <- sc$X
  YRs <- sc$Y
  Xs <- sweep(X, 2L, sc$sx, "/")
  Ys <- sweep(Y, 2L, sc$sy, "/")
  # Rescaling the direction alongside the data is what keeps beta unchanged.
  Gs <- cbind(
    sweep(G[, seq_len(p), drop = FALSE], 2L, sc$sx, "/"),
    sweep(G[, p + seq_len(q), drop = FALSE], 2L, sc$sy, "/")
  )

  # Built as a function rather than inline so that it can be REBUILT. The
  # object is reused across all n DMUs and only the evaluated DMU's column and
  # right-hand side are rewritten -- that is where the speed comes from -- but
  # lpSolveAPI carries basis and factorisation state with it, and for some
  # right-hand sides that inherited state is bad enough that the solve gives
  # up. See the long note in .dea_radial(); a fresh object is the remedy.
  rr <- .rts_row(rts)
  build <- function() {
    nrows <- p + q + (!is.null(rr))
    lp <- lpSolveAPI::make.lp(nrows, nr + 1L)
    lpSolveAPI::lp.control(lp,
      sense = "max", epsel = .DEA_CONSTANTS$LP_EPSEL,
      verbose = "neutral"
    )
    rts_one <- if (is.null(rr)) numeric(0) else 1
    for (j in seq_len(nr)) {
      lpSolveAPI::set.column(
        lp, j + 1L, c(XRs[j, ], YRs[j, ], rts_one)
      )
    }
    lpSolveAPI::set.constr.type(lp, rep("<=", p), seq_len(p))
    lpSolveAPI::set.constr.type(lp, rep(">=", q), p + seq_len(q))
    if (!is.null(rr)) {
      lpSolveAPI::set.constr.type(lp, rr, p + q + 1L)
      lpSolveAPI::set.rhs(lp, 1, p + q + 1L)
    }
    lpSolveAPI::set.bounds(lp, lower = -.LP_INF, upper = .LP_INF, columns = 1L)
    lp
  }
  lp <- build()

  # Point the program at DMU o. Kept separate from the loop so the retry can
  # repeat it exactly rather than approximately.
  aim <- function(lp, o) {
    lpSolveAPI::set.column(
      lp, 1L,
      c(1, Gs[o, seq_len(p)], -Gs[o, p + seq_len(q)]),
      c(0L, seq_len(p), p + seq_len(q))
    )
    lpSolveAPI::set.rhs(lp, c(Xs[o, ], Ys[o, ]), seq_len(p + q))
  }

  # Under direction = "range" a DMU's direction is zero when it attains, or
  # beats, the best value of every input and output in the reference set. beta
  # then appears in no constraint, and what is left of the program only asks
  # whether the DMU lies in the technology at all. If it does, it is the ideal
  # point: the program is unbounded rather than infeasible, the answer is
  # beta = 0, and peers are left NA rather than faked, because a lambda of all
  # zeros would violate the vrs row. If it does not -- a DMU beyond the ideal
  # point of a separate reference set, which the clamp below the box sends to
  # a zero direction too -- there is no beta to report, and it is infeasible
  # like any other DMU outside the technology. Until 1.2.0 both cases were
  # given beta = 0 and status 0, so a DMU that the reference technology
  # cannot reach read as efficient.
  ideal <- attr(G, "ideal")
  if (is.null(ideal)) ideal <- logical(n)
  S0 <- if (any(ideal)) .lp_slack_build(XRs, YRs, rts)

  beta <- numeric(n)
  st <- integer(n)
  L <- if (peers) matrix(0, n, nr) else NULL
  # Stage one's weight on the DMU's own column, kept whether or not `peers` is:
  # the slack stage needs it to recognise a DMU that is its own vertex.
  self_w <- rep(NA_real_, n)
  fin <- .lp_final(X, Y, XR, YR)
  for (o in seq_len(n)) {
    if (ideal[o]) {
      # The slack program at the DMU's own point is feasible exactly when the
      # DMU lies in the technology; unbounded (3) is feasible too.
      z <- .lp_slack_solve(S0, XRs, YRs, rts, Xs[o, ], Ys[o, ])
      inside <- z$status %in% c(0L, 1L, 3L)
      st[o] <- if (inside) 0L else z$status
      beta[o] <- if (inside) 0 else NA_real_
      if (peers) L[o, ] <- NA_real_
      next
    }
    aim(lp, o)
    # The shared three-stage retry. Infeasible (2) is final only where it can
    # be an answer -- see .lp_final().
    z <- .lp_solve_retry(lp, function() {
      l <- build()
      aim(l, o)
      l
    },
    final = fin
    )
    st[o] <- z$status
    if (!st[o] %in% c(0L, 1L)) {
      beta[o] <- NA_real_
      next
    }
    beta[o] <- lpSolveAPI::get.objective(z$lp)
    lam <- lpSolveAPI::get.variables(z$lp)[-1L]
    if (isTRUE(d$self)) self_w[o] <- lam[o]
    if (peers) L[o, ] <- lam
  }

  # Report DMUs that did not solve. dea_ddf() recorded `status` and then said
  # nothing about it, so a failed program returned beta = NA silently -- the
  # same hole that dea() had before 1.0.2 and free disposal had before 1.0.3.
  # Reachable from ordinary code: direction = "in" holds g_y at zero, so a DMU
  # whose outputs exceed everything the reference set can produce has no
  # feasible point at all.
  at_ideal <- ideal & is.finite(beta)
  if (any(at_ideal)) {
    warning(sum(at_ideal), " DMU(s) attain the best value in EVERY input and ",
      "output of the reference set (first: ",
      paste(utils::head(which(at_ideal), 5), collapse = ", "),
      "), so they are the range direction's ideal point. Their beta is 0, ",
      "and their peers are reported as NA.",
      call. = FALSE
    )
  }
  .dea_report_unsolved(st, n, d$self, "dea_ddf",
    requires = "some convex combination of the reference DMUs"
  )
  beta[is.finite(beta) & abs(beta) < .DEA_CONSTANTS$TOL_EFF] <- 0

  # STAGE TWO: the slack left at the directional projection. beta = 0 says
  # only that the DMU cannot move along g; it can still sit on a vertical or
  # horizontal face of the frontier, dominated in some input or output that
  # g does not move (or moves less than the face allows). Every other model
  # here calls such a DMU inefficient, and until 1.2.0 this one called it
  # efficient. The program is dea()'s stage two, started from
  # (x_o - beta g_x, y_o + beta g_y) instead of the radial point.
  sx <- sy <- NULL
  if (slack) {
    S <- .lp_slack_build(XRs, YRs, rts)
    sx <- matrix(NA_real_, n, p)
    sy <- matrix(NA_real_, n, q)
    for (o in seq_len(n)) {
      if (!is.finite(beta[o])) next
      if (ideal[o]) {
        # The ideal point attains the best value of every variable in the
        # reference set, so no reference combination dominates it anywhere.
        sx[o, ] <- 0
        sy[o, ] <- 0
        next
      }
      rhs_x <- Xs[o, ] - beta[o] * Gs[o, seq_len(p)]
      rhs_y <- Ys[o, ] + beta[o] * Gs[o, p + seq_len(q)]
      # A DMU that is its own vertex is solved without its own column, for the
      # reason given at length in .dea_radial(): with the right-hand side at
      # the DMU's own point, the optimum is unchanged and the solver's
      # 1e-8-scale trades of a constraint miss for objective are removed.
      # Infeasible there means lambda = e_o is the only point: slack zero.
      vertex <- isTRUE(d$self) && beta[o] == 0 &&
        isTRUE(self_w[o] > 1 - .TOL_SELF_PEER)
      z <- .lp_slack_solve(S, XRs, YRs, rts, rhs_x, rhs_y,
        exclude = if (vertex) o
      )
      if (vertex && z$status == 2L) {
        z <- list(
          status = 0L, lambda = replace(numeric(nr), o, 1),
          sx = numeric(p), sy = numeric(q)
        )
      }
      if (!z$status %in% c(0L, 1L)) {
        st[o] <- z$status
        next
      }
      sx[o, ] <- z$sx
      sy[o, ] <- z$sy
      # Stage two's lambda is the one that reaches the Pareto-Koopmans point,
      # so it replaces stage one's, as in dea().
      if (peers) L[o, ] <- z$lambda
    }
    unsolved2 <- is.finite(beta) & !ideal & is.na(sx[, 1L])
    if (any(unsolved2)) {
      warning(sum(unsolved2), " DMU(s) solved for beta but not for the ",
        "second-stage slacks (first: ",
        paste(utils::head(dmu[unsolved2], 5), collapse = ", "),
        "); their slacks and `efficient` are NA. Refit with slack = FALSE ",
        "for beta alone.",
        call. = FALSE
      )
    }
    # Zeroed in the solver's units, then unscaled, as in dea(): a tolerance
    # applied after unscaling made `efficient` move with the data's units.
    sx <- .dea_zero_slack(sx, XR, sc$sx)
    sy <- .dea_zero_slack(sy, YR, sc$sy)
    sx <- sweep(sx, 2L, sc$sx, "*")
    sy <- sweep(sy, 2L, sc$sy, "*")
    dimnames(sx) <- list(dmu, colnames(X))
    dimnames(sy) <- list(dmu, colnames(Y))
  }
  names(beta) <- dmu
  if (!is.null(L)) {
    L <- .dea_clean_lambda(L, X, Y, XR, YR)
    dimnames(L) <- list(dmu, d$ref)
  }
  dimnames(G) <- list(dmu, c(colnames(X), colnames(Y)))

  structure(list(
    # `eff` on this object is beta, and beta measures INEFFICIENCY: 0 is
    # efficient and larger is worse, the opposite of every other model here.
    # Keeping the field name shared lets print/summary/peers work unchanged;
    # the `model` field is what tells them how to read it.
    eff = beta, beta = beta,
    model = "ddf", rts = rts, orientation = "directional",
    direction = if (is.character(direction)) direction[1] else "user",
    g = G, super = FALSE,
    lambda = L, sum_lambda = if (is.null(L)) NULL else rowSums(L),
    slack_x = sx, slack_y = sy,
    # Pareto-Koopmans, as in every other model here: no distance along g AND
    # no slack left. beta == 0 alone is weak efficiency, kept as its own
    # field; it is what `efficient` meant before 1.2.0, and what it still
    # means under slack = FALSE.
    efficient = if (is.null(sx)) {
      beta == 0
    } else {
      beta == 0 & rowSums(sx != 0) == 0 & rowSums(sy != 0) == 0
    },
    weak_efficient = beta == 0,
    status = st,
    x = X, y = Y, xref = XR, yref = YR, self_ref = d$self,
    dmu = dmu, ref = d$ref, n = n, nref = nr, p = p, q = q,
    scaling = scaling, slack = slack,
    total_time = proc.time()[["elapsed"]] - t0,
    call = call
  ), class = "dea")
}

# Build the n x (p+q) direction matrix.  A character shorthand expands to one
# row per DMU; a numeric vector is one fixed direction shared by all of them;
# a matrix is taken as given.
#
# "range" is the odd one out and deliberately so: it is the only shorthand
# taken over the REFERENCE set rather than the evaluated set.  That is not a
# stylistic choice.  The range direction points at the technology's ideal
# point, and it is the reference DMUs that span the technology, so under vrs
# the bound X'lambda >= min(XR) gives beta <= 1 for free -- the property the
# model exists for.  Measured against the evaluated set it would not hold
# whenever the two sets differ.  "mean" keeps using the evaluated set because
# it is only a scale and nothing depends on which set it comes from.
.ddf_direction <- function(direction, X, Y, XR, YR, n, p, q) {
  if (is.character(direction)) {
    direction <- .match_arg_ci(
      direction,
      c("both", "in", "out", "unit", "mean", "range"),
      "direction"
    )
    G <- switch(direction,
      both = cbind(X, Y),
      `in` = cbind(X, matrix(0, n, q)),
      out = cbind(matrix(0, n, p), Y),
      unit = matrix(1, n, p + q),
      mean = matrix(rep(c(colMeans(X), colMeans(Y)), each = n), n, p + q),
      range = .ddf_range_direction(X, Y, XR, YR, n, p, q)
    )
  } else if (is.matrix(direction) || is.data.frame(direction)) {
    G <- as.matrix(direction)
    if (nrow(G) != n || ncol(G) != p + q) {
      stop("`direction` given as a matrix must be ", n, " x ", p + q,
        " (one row per DMU, inputs then outputs); got ", nrow(G), " x ",
        ncol(G), ".",
        call. = FALSE
      )
    }
    storage.mode(G) <- "double"
  } else if (is.numeric(direction)) {
    if (length(direction) != p + q) {
      stop("`direction` given as a vector must have length p + q = ", p + q,
        " (inputs then outputs); got ", length(direction), ".",
        call. = FALSE
      )
    }
    G <- matrix(rep(direction, each = n), n, p + q,
      dimnames = list(NULL, names(direction))
    )
  } else {
    stop("`direction` must be one of \"both\", \"in\", \"out\", \"unit\", ",
      "\"mean\", \"range\", or a numeric vector/matrix.",
      call. = FALSE
    )
  }
  if (!is.character(direction)) {
    G <- .align_by_name(
      G, c(colnames(X), colnames(Y)), "direction",
      "inputs then outputs"
    )
  }
  if (any(!is.finite(G))) {
    stop("`direction` contains non-finite values.",
      call. = FALSE
    )
  }
  # An all-zero row is fatal in general -- there is no distance to measure
  # along -- but under "range" it is not an error at all, it is the ideal
  # point, and dea_ddf() answers those DMUs without an LP. See
  # .ddf_range_direction().
  ideal <- attr(G, "ideal")
  zero <- rowSums(abs(G)) <= 0
  if (!is.null(ideal)) zero <- zero & !ideal
  if (any(zero)) {
    bad <- which(zero)
    stop("`direction` is all zero for DMU(s) ",
      paste(utils::head(bad, 5), collapse = ", "),
      ". A zero direction has no distance to measure along; this usually ",
      "means direction = \"out\" was used on a DMU whose outputs are all 0.",
      call. = FALSE
    )
  }
  if (any(G < 0)) {
    warning("`direction` has negative entries. A direction vector points the ",
      "way improvement lies, so a negative input entry asks for the ",
      "input to GROW; check this is intended.",
      call. = FALSE
    )
  }
  G
}

# The range direction of Portela, Thanassoulis and Simpson (2004):
#
#   g_o = (x_o - min XR,  max YR - y_o)
#
# the vector from the DMU to the technology's IDEAL POINT, the corner of the
# reference set's bounding box that is best in every coordinate at once. Two
# properties follow, and both are worth being precise about because both are
# vrs properties and neither survives a cone.
#
# BETA LIES IN [0, 1]. Under vrs, X'lambda is a convex combination of the
# reference inputs, so X'lambda >= min XR componentwise; feasibility then
# forces x_o - beta g_x >= min XR, i.e. beta <= 1, and the same argument on
# the output side. So beta reads directly as "the fraction of the distance to
# the ideal point that this DMU could travel". Under crs, nirs or ndrs the
# convex-combination bound is gone -- lambda can scale a reference DMU past
# the box -- and beta can exceed 1. That is not a bug in the model, it is the
# bound being a statement about the technology rather than about the
# direction, and ?dea_ddf says so.
#
# AND BETA IS TRANSLATION INVARIANT, which is the reason the model exists.
# Adding a constant to an input column leaves g unchanged (it is a difference
# of two values in that column) and shifts both sides of the constraint by
# t * sum(lambda) -- equal only when sum(lambda) = 1. So translation
# invariance is exactly the vrs case too, and it is what lets negative data be
# handled without translating it at all.
.ddf_range_direction <- function(X, Y, XR, YR, n, p, q) {
  lo <- apply(XR, 2L, min)
  hi <- apply(YR, 2L, max)
  gx <- sweep(X, 2L, lo, "-")
  gy <- -sweep(Y, 2L, hi, "-")

  # An evaluated DMU can sit outside the reference set's box when xref/yref
  # are supplied separately; self-referenced, this never fires. A negative
  # component would ask an input that is already better than anything in the
  # technology to GROW, so it is clamped to zero -- that coordinate simply has
  # no room to improve toward. Clamping is announced, because it changes the
  # estimand for those DMUs and silence would hide that.
  out <- rowSums(gx < 0) + rowSums(gy < 0)
  if (any(out > 0)) {
    who <- which(out > 0)
    warning(length(who), " DMU(s) lie outside the reference set's range in at ",
      "least one coordinate (first: ",
      paste(utils::head(who, 5), collapse = ", "),
      "). Those coordinates are already better than anything the ",
      "technology contains, so their direction components are clamped to ",
      "zero rather than pointing backwards.",
      call. = FALSE
    )
    gx[gx < 0] <- 0
    gy[gy < 0] <- 0
  }

  G <- cbind(gx, gy)
  # A DMU that attains the minimum in EVERY input and the maximum in EVERY
  # output is the ideal point itself. Its direction is zero, and the program
  # would be unbounded rather than infeasible -- beta does not appear in any
  # constraint. It is also, by construction, the answer: there is nowhere to
  # improve toward, so beta = 0. dea_ddf() fills those in without solving.
  attr(G, "ideal") <- rowSums(abs(G)) <= 0
  G
}
