# ---------------------------------------------------------------------------
# Methods and extractors for class "dea".
#
# dea(), dea_sbm() and dea_ddf() all return the same class, exactly as the
# models they implement are all distances to the same estimated technology.
# The `model` field is what the methods below dispatch on internally, so a
# script that fits one and prints, plots or extracts from it does not need to
# change when it fits another.
# ---------------------------------------------------------------------------

print.dea <- function(x, ...) {
  cat("--- Data envelopment analysis ---\n")
  cat("model:       ", .dea_model_label(x), "\n", sep = "")
  cat("technology:  ", toupper(x$rts), ", ", .dea_orient_label(x), "\n",
    sep = ""
  )
  cat("DMUs: ", x$n, "   inputs: ", x$p, "   outputs: ", x$q,
    "   (", format(round(x$total_time, 3)), " sec)\n",
    sep = ""
  )
  # Only worth a line when the two sets differ -- but then it is essential,
  # because the scores are no longer bounded by 1 and a reader who has not
  # noticed the external reference set will think something is broken.
  if (!isTRUE(x$self_ref)) {
    cat("scored against an EXTERNAL reference set of ", x$nref, " DMUs; ",
      "scores are not bounded by 1\n",
      sep = ""
    )
  }
  if (isTRUE(x$super)) {
    cat(if (identical(x$model, "sbm")) {
      "slacks-based super-efficiency (Tone 2002)\n"
    } else {
      "Andersen-Petersen super-efficiency\n"
    })
  }

  e <- x$eff
  bad <- sum(!is.finite(e))
  cat("\n", .dea_measure_label(x), "\n", sep = "")
  print(round(summary(e[is.finite(e)]), 4))
  cat("\nefficient DMUs: ", sum(x$efficient, na.rm = TRUE), " of ", x$n,
    sep = ""
  )
  if (x$model %in% c("radial", "hyperbolic", "ddf") && !is.null(x$slack_x)) {
    onfront <- sum(e == .dea_score_bound(x), na.rm = TRUE)
    if (onfront > sum(x$efficient, na.rm = TRUE)) {
      cat("  (", onfront, if (identical(x$model, "ddf")) {
        " have beta = 0, but "
      } else {
        " score 1 radially, but "
      },
      onfront - sum(x$efficient, na.rm = TRUE),
      " of those still carry slack)",
      sep = ""
      )
    }
  }
  cat("\n")
  if (bad) {
    cat("NOT SOLVED: ", bad, " DMU(s). ",
      if (isTRUE(x$super)) {
        paste0(
          "Super-efficiency under a non-constant-returns technology is ",
          "genuinely infeasible for DMUs at the edge of the input space; NA ",
          "is the correct answer there, not a large number."
        )
      } else {
        "See $status for the lpSolve return codes."
      }, "\n",
      sep = ""
    )
  }
  invisible(x)
}

summary.dea <- function(object, ...) {
  print(object)
  n <- object$n
  # dea_congestion()'s eff is a congestion ratio, not an efficiency, so it is
  # shown under its own name beside the two scores it compares.
  cong <- identical(object$model, "congestion")
  cat("\n", if (cong) "congestion" else "efficiency", " by DMU (first ",
    min(10L, n), " of ", n, ")\n",
    sep = ""
  )
  tb <- if (cong) {
    data.frame(
      dmu = object$dmu, phi_strong = round(object$phi_strong, 4),
      phi_weak = round(object$phi_weak, 4), C = round(object$eff, 4),
      row.names = NULL, stringsAsFactors = FALSE
    )
  } else {
    data.frame(
      dmu = object$dmu, eff = round(object$eff, 4),
      row.names = NULL, stringsAsFactors = FALSE
    )
  }
  if (!is.null(object$slack_x)) {
    tb$slack <- round(rowSums(object$slack_x) + rowSums(object$slack_y), 6)
  }
  if (!is.null(object$sum_lambda)) tb$sum_lambda <- round(object$sum_lambda, 4)
  print(utils::head(tb, 10))
  if (!is.null(object$lambda)) {
    pc <- .dea_peer_counts(object)
    pc <- pc[pc$referenced_by > 0L, , drop = FALSE]
    cat("\nmost frequently referenced peers (other DMUs benchmarked against ",
      "each;\nall of them in peers(fit, count = TRUE))\n",
      sep = ""
    )
    print(stats::setNames(
      utils::head(pc$referenced_by, 5),
      utils::head(pc$peer, 5)
    ))
    cat("\nPeer sets are not unique when the linear program has multiple\n",
      "optima, which is common. Treat them as one valid benchmark set,\n",
      "not as the benchmark set.\n",
      sep = ""
    )
    own <- .dea_self_referencing(object)
    if (any(own)) {
      cat("\nefficient but enveloping no one: ", sum(own), " of ",
        sum(object$efficient, na.rm = TRUE), " efficient DMU(s)\n",
        sep = ""
      )
      print(utils::head(object$dmu[own], 5))
      cat("No other DMU is benchmarked against these, so nothing in the ",
        "sample\nresembles them: they are efficient by default rather than ",
        "by\ncomparison, and a mistyped value in one of them would show up ",
        "in no\nother DMU's score. See ?dea_ladder for how much the other ",
        "scores\ndepend on the units that DO envelop them.\n",
        sep = ""
      )
    }
  }
  invisible(object)
}

.dea_orient_label <- function(x) {
  if (identical(x$model, "ddf")) {
    return(paste0("direction \"", x$direction, "\""))
  }
  switch(x$orientation,
    `in` = "input orientation",
    out = "output orientation",
    graph = "graph orientation (inputs and outputs together)",
    none = "non-oriented",
    x$orientation
  )
}

.dea_model_label <- function(x) {
  switch(x$model,
    radial = "radial (Debreu-Farrell)",
    hyperbolic = "hyperbolic graph (Fare, Grosskopf and Lovell 1985)",
    sbm = "slacks-based measure (Tone 2001)",
    ddf = "directional distance (Chambers-Chung-Fare 1996)",
    additive = paste0(
      "additive (Charnes et al. 1985), ",
      switch(x$measure,
        ram = "range adjusted",
        mip = "inefficiency proportions",
        unweighted = "unweighted"
      ), " measure"
    ),
    congestion = "input congestion (Fare, Grosskopf and Lovell)",
    x$model
  )
}

.dea_measure_label <- function(x) {
  switch(x$model,
    radial = if (x$orientation == "in") {
      "theta (input-oriented, 1 = on the frontier)"
    } else {
      "phi (output-oriented, 1 = on the frontier)"
    },
    hyperbolic = paste0(
      "delta (inputs times delta, outputs divided by delta; 1 = on the ",
      "frontier)"
    ),
    sbm = "rho (1 = Pareto-Koopmans efficient)",
    ddf = "beta (INEFFICIENCY: 0 = on the frontier, larger is worse)",
    additive = if (identical(x$measure, "unweighted")) {
      "total slack (INEFFICIENCY: 0 = efficient; carries the units of the data)"
    } else if (identical(x$measure, "ram")) {
      "rho_RAM (1 = Pareto-Koopmans efficient)"
    } else {
      "rho_MIP (1 = Pareto-Koopmans efficient)"
    },
    congestion = "C (congestion: 1 = none, smaller is more)",
    "efficiency"
  )
}

nobs.dea <- function(object, ...) object$n

# ---------------------------------------------------------------------------
# efficiency() -- the scores, optionally on one common scale.
#
# Four models report on four scales: theta in (0,1], phi in [1,Inf), rho in
# (0,1] and beta in [0,Inf).  type = "score" maps all of them onto (0,1] with
# 1 meaning efficient, which is what a table comparing models needs.
#
# It REFUSES to do so for a directional model whose direction is not purely
# input or purely output.  beta is an additive measure -- units of g -- and
# there is no ratio it corresponds to; inventing one such as (1-beta)/(1+beta)
# would produce a number that looks comparable and is not.
# ---------------------------------------------------------------------------
efficiency <- function(object, ...) UseMethod("efficiency")

efficiency.dea <- function(object, type = c("natural", "score"), ...) {
  type <- .match_arg_ci(type, c("natural", "score"), "type")
  if (type == "natural") {
    return(object$eff)
  }
  switch(object$model,
    radial = if (object$orientation == "in") object$eff else 1 / object$eff,
    sbm = object$eff,
    additive = {
      if (identical(object$measure, "unweighted")) {
        stop("type = \"score\" is not defined for the unweighted additive ",
          "model. Its objective adds slacks measured in different units, ",
          "so it is a total in the data's own units rather than a ratio, ",
          "and it is not even invariant to those units -- see ?dea_add. ",
          "Use measure = \"ram\" or \"mip\", both of which normalize the ",
          "slacks and return a score in [0, 1].",
          call. = FALSE
        )
      }
      object$eff
    },
    ddf = {
      if (identical(object$direction, "in")) {
        return(1 - object$eff)
      }
      if (identical(object$direction, "out")) {
        return(1 / (1 + object$eff))
      }
      stop("type = \"score\" is not defined for a directional model with ",
        "direction \"", object$direction, "\". beta is an ADDITIVE distance ",
        "measured in units of g, and only the purely input (g = (x, 0)) and ",
        "purely output (g = (0, y)) directions correspond to a Farrell ",
        "ratio -- 1 - beta and 1/(1 + beta) respectively. Use ",
        "type = \"natural\" and report beta, or refit with ",
        "direction = \"in\" / \"out\".",
        call. = FALSE
      )
    },
    weak = stop("type = \"score\" is not defined for a dea_weak() fit. Its ",
      "eff is beta, a directional distance in units of the ",
      "direction g (0 means efficient, larger is worse), and ",
      "there is no Farrell ratio it corresponds to. Use ",
      "type = \"natural\" and report beta.",
      call. = FALSE
    ),
    congestion = stop("type = \"score\" is not defined for a ",
      "dea_congestion() fit. Its eff is C = phi_weak / phi_strong, a ",
      "congestion ratio rather than an efficiency score: an inefficient ",
      "DMU can have C = 1. Use type = \"natural\" for C, or ",
      "1 / fit$phi_strong and 1 / fit$phi_weak for the efficiency scores ",
      "it compares.",
      call. = FALSE
    ),
    object$eff
  )
}

# Peers and their weights, as a tidy long table: one row per (DMU, peer) pair
# with a non-negligible lambda.
peers <- function(object, ...) UseMethod("peers")

# The default is .DEA_CONSTANTS$TOL_LAMBDA written out: a promise referring
# to an internal object cannot be documented without a codoc mismatch, and a
# user reading args(peers.dea) should see the number.
peers.dea <- function(object, threshold = 1e-8, count = FALSE, ...) {
  if (isTRUE(count)) {
    return(.dea_peer_counts(object, threshold))
  }
  .dea_peer_table(object$lambda, object$dmu, object$ref, threshold, "dea()")
}

# Facet participation: for each reference DMU, how many OTHER evaluated DMUs
# carry weight on it. Chapter 3 section 5 and chapter 21 section 5 recommend
# tabulating it, because it says which units are actually doing the
# enveloping.
#
# THE DIAGONAL IS EXCLUDED on a self-referenced, non-super fit, for the reason
# .dea_self_referencing() gives: an efficient DMU is its own projection, so
# counting itself would add one to every efficient unit and say nothing.
# summary() once printed exactly that inflated count beside the isolated-DMU
# flag, which excluded it -- the two halves of one printout disagreed by one.
# With an external reference set the reference DMUs are not evaluated, and
# under super-efficiency each DMU is already out of its own set, so there is
# no diagonal to drop.
.dea_peer_counts <- function(object, threshold = 1e-8) {
  L <- object$lambda
  if (is.null(L)) {
    stop("This fit has no peers: the lambda matrix was not kept. Refit dea() ",
      "with peers = TRUE.",
      call. = FALSE
    )
  }
  M <- L > .dea_peer_cut(threshold)
  M[is.na(M)] <- FALSE
  if (isTRUE(object$self_ref) && !isTRUE(object$super)) {
    d <- seq_len(min(dim(M)))
    M[cbind(d, d)] <- FALSE
  }
  cnt <- colSums(M)
  o <- order(-cnt, seq_along(cnt))
  data.frame(
    peer = .dea_unit_labels(object$ref)[o], referenced_by = as.integer(cnt[o]),
    share = cnt[o] / object$n, row.names = NULL,
    stringsAsFactors = FALSE
  )
}

slacks <- function(object, ...) UseMethod("slacks")

slacks.dea <- function(object, ...) {
  if (is.null(object$slack_x)) {
    stop("This fit carries no slacks. ",
      if (identical(object$model, "ddf")) {
        "Refit with slack = TRUE."
      } else if (identical(object$model, "congestion")) {
        paste0(
          "dea_congestion() compares two radial output scores and does not ",
          "run a second-stage slack program."
        )
      } else if (identical(object$model, "weak")) {
        paste0(
          "The weak-disposability model projects onto the frontier along its ",
          "direction and does not run a second-stage slack program."
        )
      } else if (isTRUE(object$super)) {
        paste0(
          "Super-efficiency fits skip the slack stage, so refitting with ",
          "slack = TRUE would not add them; refit with super = FALSE for ",
          "slacks."
        )
      } else {
        "Refit with slack = TRUE."
      },
      call. = FALSE
    )
  }
  out <- cbind(object$slack_x, object$slack_y)
  colnames(out) <- c(
    paste0("sx_", colnames(object$slack_x)),
    paste0("sy_", colnames(object$slack_y))
  )
  out
}

# The frontier projection: where each DMU would sit if it were efficient.
# Radial contraction/expansion first, then the remaining slack, so the result
# is a Pareto-Koopmans point whenever slacks were computed.
fitted.dea <- function(object, ...) {
  X <- object$x
  Y <- object$y
  if (identical(object$model, "weak")) {
    return(.dea_fitted_weak(object))
  }
  if (identical(object$model, "congestion")) {
    # The point on the weak-disposability frontier: the congested inputs are
    # held at the DMU's own levels by construction, and the outputs scaled by
    # phi_weak. No slack stage is run.
    out <- cbind(X, Y * object$phi_weak)
    colnames(out) <- c(colnames(X), colnames(Y))
    rownames(out) <- object$dmu
    return(out)
  }
  if (identical(object$model, "ddf")) {
    # Along g first, then the slack left there, as the radial models do.
    px <- X - object$eff * object$g[, seq_len(object$p), drop = FALSE]
    py <- Y + object$eff * object$g[, object$p + seq_len(object$q),
      drop = FALSE
    ]
    if (!is.null(object$slack_x)) {
      px <- px - object$slack_x
      py <- py + object$slack_y
    }
  } else if (identical(object$model, "additive")) {
    px <- X - object$slack_x
    py <- Y + object$slack_y
  } else if (identical(object$model, "hyperbolic")) {
    # Inputs contracted and outputs expanded by the same factor, then the
    # slack left at that point.
    # A DMU with delta = 0 produces nothing, and its outputs stay at 0.
    k <- object$eff
    px <- X * k
    py <- Y / ifelse(k > 0, k, 1)
    if (!is.null(object$slack_x)) {
      px <- px - object$slack_x
      py <- py + object$slack_y
    }
  } else if (identical(object$model, "radial")) {
    # Only the discretionary side is scaled. A dea_nd() fit holds its fixed
    # variables at their observed levels -- their slack is measured from
    # there -- and contracting them as well drove projected inputs negative.
    kx <- if (is.null(object$nd_x)) rep(TRUE, ncol(X)) else !object$nd_x
    ky <- if (is.null(object$nd_y)) rep(TRUE, ncol(Y)) else !object$nd_y
    px <- X
    py <- Y
    if (object$orientation == "in") {
      px[, kx] <- X[, kx, drop = FALSE] * object$eff
    } else {
      py[, ky] <- Y[, ky, drop = FALSE] * object$eff
    }
    if (!is.null(object$slack_x)) {
      px <- px - object$slack_x
      py <- py + object$slack_y
    }
  } else {
    px <- X - object$slack_x
    py <- Y + object$slack_y
  }
  out <- cbind(px, py)
  colnames(out) <- c(colnames(X), colnames(Y))
  # Seiford-Zhu: the fit's outputs include trans - bad. Report the bad
  # itself, which is what the caller supplied and the slack is a cut in.
  if (inherits(object, "dea_undesirable") &&
    identical(object$bad_method, "translate")) {
    j <- ncol(X) + ncol(Y) - object$nbad + seq_len(object$nbad)
    out[, j] <- sweep(-out[, j, drop = FALSE], 2L, object$bad_trans, "+")
    colnames(out)[j] <- colnames(object$bad)
  }
  rownames(out) <- object$dmu
  out
}

# The weak-disposability projection: along the direction, bads included.
.dea_fitted_weak <- function(object) {
  G <- object$direction
  p <- object$p
  q <- object$q
  nb <- object$nbad
  b <- object$eff
  out <- cbind(
    object$x - b * G[, seq_len(p), drop = FALSE],
    object$y + b * G[, p + seq_len(q), drop = FALSE],
    object$bad - b * G[, p + q + seq_len(nb), drop = FALSE]
  )
  colnames(out) <- c(
    colnames(object$x), colnames(object$y),
    colnames(object$bad)
  )
  rownames(out) <- object$dmu
  out
}

# ---------------------------------------------------------------------------
# plot.dea()
#
# With one input and one output, draw the estimated frontier.  It is traced by
# EVALUATING the fitted technology on a grid of input levels rather than by
# joining up the efficient DMUs, which means the same code draws it correctly
# for every returns-to-scale assumption, including FDH's staircase, and puts
# the horizontal and vertical faces where they actually are.
#
# Otherwise, plot the distribution of scores -- with more than two dimensions
# there is nothing honest to draw of the frontier itself.
# ---------------------------------------------------------------------------
plot.dea <- function(x, ngrid = 400, ...) {
  if (x$p == 1L && x$q == 1L) {
    return(.dea_plot_frontier(x, ngrid, ...))
  }
  .dea_plot_scores(x, ...)
}

.dea_plot_frontier <- function(x, ngrid, ...) {
  X <- x$x
  Y <- x$y
  # The frontier is the REFERENCE technology's. Built from the evaluated
  # DMUs, as it used to be, it drew the wrong frontier for any fit with an
  # external `xref`/`yref`.
  XR <- if (is.null(x$xref)) X else x$xref
  YR <- if (is.null(x$yref)) Y else x$yref
  sc <- .dea_scale(XR, YR, x$scaling)
  xg <- seq(min(X, XR), max(X, XR), length.out = ngrid)
  Xg <- matrix(xg / sc$sx[1], ncol = 1L)
  Yg <- matrix(1 / sc$sy[1], nrow = ngrid, ncol = 1L)
  rts <- if (identical(x$rts, "fdh")) "fdh" else x$rts
  if (identical(rts, "fdh")) {
    # Free disposal: the frontier at any x is the largest output among DMUs
    # with no more input, which is a step function.
    yg <- vapply(xg, function(v) {
      ok <- XR[, 1L] <= v + 1e-12
      if (any(ok)) max(YR[ok, 1L]) else NA_real_
    }, numeric(1))
  } else {
    B <- .lp_radial_build(sc$X, sc$Y, rts, "out")
    yg <- vapply(
      seq_len(ngrid), function(i) .lp_radial_at(B, Xg, Yg, i)$eff,
      numeric(1)
    )
    # phi is a pure scale factor and the grid point sits at y = 1 in the
    # caller's units, so phi IS the frontier level. It used to be multiplied
    # by the column mean as well, which drew the line mean(y) times too high.
  }
  graphics::plot(X[, 1L], Y[, 1L],
    xlab = colnames(X)[1L], ylab = colnames(Y)[1L],
    xlim = range(X, XR), ylim = range(Y, YR, yg[is.finite(yg)]),
    pch = 16, col = ifelse(x$efficient, "black", "grey55"),
    main = paste0(toupper(x$rts), " frontier"), ...
  )
  graphics::lines(xg, yg, lwd = 2, col = "steelblue")
  graphics::legend("bottomright",
    bty = "n", pch = c(16, 16, NA), lty = c(NA, NA, 1),
    lwd = c(NA, NA, 2), col = c("black", "grey55", "steelblue"),
    legend = c("efficient", "inefficient", "estimated frontier")
  )
  invisible(list(x = xg, y = yg))
}

.dea_plot_scores <- function(x, ...) {
  e <- x$eff[is.finite(x$eff)]
  bound <- .dea_score_bound(x)
  dens <- .dea_density(e, bound)
  if (!length(e)) stop("No DMU has a finite score to plot.", call. = FALSE)
  if (length(unique(e)) < 2L) {
    # One DMU, or every score tied: a histogram would draw a bar of invented
    # width. Show the scores as what they are, points on the axis.
    graphics::stripchart(e,
      method = "stack", pch = 16, col = "grey35",
      xlim = range(e, bound) + c(-0.05, 0.05),
      xlab = .dea_measure_label(x),
      main = paste0(.dea_model_label(x), ", ", toupper(x$rts)), ...
    )
    graphics::abline(v = bound, lwd = 2, col = "steelblue")
    return(invisible(structure(e, density = .dea_density(e, bound))))
  }
  # Freedman-Diaconis needs a spread: with most scores tied at the frontier
  # the interquartile range is zero and so is its bin width.
  brk <- if (stats::IQR(e) > 0) "FD" else "Sturges"
  h <- graphics::hist(e, breaks = brk, plot = FALSE)
  graphics::hist(e,
    breaks = brk, freq = FALSE, col = "grey85",
    border = "white", xlab = .dea_measure_label(x),
    ylim = c(0, max(h$density, dens$y, na.rm = TRUE)),
    main = paste0(.dea_model_label(x), ", ", toupper(x$rts)), ...
  )
  graphics::abline(v = bound, lwd = 2, col = "steelblue")
  if (!is.null(dens$x)) graphics::lines(dens$x, dens$y, lwd = 2)
  # The scores, as 1.0.0 returned them, so code that used the value keeps
  # working; the density rides along as an attribute.
  invisible(structure(e, density = dens))
}

# Where the frontier sits on each model's scale: 0 for the two inefficiency
# measures, 1 for every efficiency score.
.dea_score_bound <- function(x) {
  if (identical(x$model, "ddf")) {
    return(0)
  }
  if (identical(x$model, "additive") && identical(x$measure, "unweighted")) {
    return(0)
  }
  1
}

# Kernel density of DEA scores, reflected at the frontier.
#
# A plain density() of DEA scores is wrong in a way a reader will not notice:
# the scores have a hard boundary at the frontier and usually an atom on it, so
# the kernel leaks probability past the boundary -- a density for theta > 1 --
# and is biased down exactly where the mass is. Reflection fixes it: smooth the
# 2n points {e, 2 * bound - e}, which are symmetric about the boundary, and
# keep twice the density on the feasible side. It is the same construction,
# and the same Silverman bandwidth, that dea_boot() smooths with, so the curve
# drawn here is the density that procedure resamples from
# (Benchmarking::eff.dens does the same).
#
# The side is read from the scores rather than assumed, because it depends on
# the model and orientation. When they lie on both sides -- super-efficiency
# -- there is no boundary to respect and an ordinary density() is returned.
.dea_density <- function(e, bound, n_grid = 512L) {
  e <- e[is.finite(e)]
  if (length(e) < 2L || stats::sd(e) <= 0) {
    return(list(x = NULL, y = NULL, bw = NA_real_, reflected = FALSE))
  }
  tol <- .DEA_CONSTANTS$TOL_EFF
  side <- if (all(e <= bound + tol)) {
    "below"
  } else if (all(e >= bound - tol)) {
    "above"
  } else {
    "none"
  }
  if (identical(side, "none")) {
    d <- stats::density(e, n = n_grid)
    return(list(x = d$x, y = d$y, bw = d$bw, reflected = FALSE))
  }
  refl <- c(e, 2 * bound - e)
  bw <- suppressWarnings(.dea_bandwidth("silverman", refl, length(e)))
  lim <- if (side == "below") {
    c(min(e) - 3 * bw, bound)
  } else {
    c(bound, max(e) + 3 * bw)
  }
  d <- stats::density(refl, bw = bw, from = lim[1L], to = lim[2L], n = n_grid)
  list(x = d$x, y = 2 * d$y, bw = bw, reflected = TRUE, side = side)
}
# ---------------------------------------------------------------------------
# Extractors and methods for the multiplier form, the price models and
# cross-efficiency.
# ---------------------------------------------------------------------------

# multipliers(): the weights v, u and the intercept u0, as one matrix.
#
# Kept as an extractor rather than three fields so that the ONE fact a reader
# most needs about them travels with the object: for an efficient DMU the
# optimal weights are generally not unique, so what comes back is one vertex
# of an optimal face and another solver may hand back a different one. The
# score is unique; the prices that support it are not.
multipliers <- function(object, ...) UseMethod("multipliers")

multipliers.dea <- function(object, ...) {
  if (is.null(object$v)) {
    # Only dea() (and dea_cone() and dea_undesirable(), which pass `...` on
    # to it) takes multipliers = TRUE. Telling the caller of dea_sbm() or
    # dea_nd() to set an argument their function does not have sent them to
    # an "unused argument" error.
    radial <- identical(object$model, "radial") &&
      !inherits(object, c("dea_nd", "dea_categorical")) &&
      !identical(object$rts, "fdh")
    if (!radial) {
      stop("This fit has no multipliers: only radial fits from dea() compute ",
        "the multiplier form (with multipliers = TRUE).",
        call. = FALSE
      )
    }
    stop("This fit carries no multipliers. Refit with multipliers = TRUE. ",
      "(They are off by default because the multiplier form is a second ",
      "linear program per DMU, and most callers want the score.)",
      call. = FALSE
    )
  }
  out <- cbind(object$v, object$u)
  colnames(out) <- c(
    paste0("v_", colnames(object$v)),
    paste0("u_", colnames(object$u))
  )
  if (!is.null(object$u0)) out <- cbind(out, u0 = object$u0)
  out
}

multipliers.dea_cross <- function(object, ...) {
  out <- cbind(object$v, object$u)
  colnames(out) <- c(
    paste0("v_", colnames(object$x)),
    paste0("u_", colnames(object$y))
  )
  if (!is.null(object$u0)) out <- cbind(out, u0 = object$u0)
  rownames(out) <- object$ref
  out
}

# ---------------------------------------------------------------------------
# Price models.
# ---------------------------------------------------------------------------

print.dea_price <- function(x, ...) {
  lab <- switch(x$model,
    cost    = "Cost efficiency",
    revenue = "Revenue efficiency",
    profit  = "Profit efficiency (Nerlovian)"
  )
  cat("--- ", lab, " ---\n", sep = "")
  cat("technology:  ", toupper(x$rts), "\n", sep = "")
  cat("DMUs: ", x$n, "   inputs: ", x$p, "   outputs: ", x$q,
    "   (", format(round(x$total_time, 3)), " sec)\n",
    sep = ""
  )
  if (!isTRUE(x$self_ref)) {
    cat("scored against an EXTERNAL reference set of ", x$nref, " DMUs\n",
      sep = ""
    )
  }

  if (identical(x$model, "profit")) {
    cat("\nnormalized profit gap (0 = profit maximizing, LARGER IS WORSE)\n")
    print(round(summary(x$eff[is.finite(x$eff)]), 4))
    cat("\n  = technical (directional distance, g = \"", x$direction[1L],
      "\")  +  allocative\n",
      sep = ""
    )
    tb <- rbind(
      technical = summary(x$technical[is.finite(x$technical)]),
      allocative = summary(x$allocative[is.finite(x$allocative)])
    )
    print(round(tb, 4))
    cat("\nprofit maximizing DMUs: ",
      sum(x$eff <= .DEA_CONSTANTS$TOL_EFF, na.rm = TRUE), " of ", x$n, "\n",
      sep = ""
    )
  } else {
    cat("\n", x$model, " efficiency (1 = best)\n", sep = "")
    print(round(summary(x$eff[is.finite(x$eff)]), 4))
    cat("\n  = technical  x  allocative\n")
    tb <- rbind(
      technical = summary(x$technical[is.finite(x$technical)]),
      allocative = summary(x$allocative[is.finite(x$allocative)])
    )
    print(round(tb, 4))
    cat("\nfully ", x$model, " efficient: ", sum(x$eff == 1, na.rm = TRUE),
      " of ", x$n,
      sep = ""
    )
    # The whole reason for the decomposition, in one line: a DMU can be on the
    # frontier and still be buying the wrong mix.
    onfront <- sum(x$technical >= 1 - .DEA_CONSTANTS$TOL_EFF, na.rm = TRUE)
    if (onfront > sum(x$eff == 1, na.rm = TRUE)) {
      cat("  (", onfront, " are technically efficient, of which ",
        onfront - sum(x$eff == 1, na.rm = TRUE),
        " use the wrong mix for their prices)",
        sep = ""
      )
    }
    cat("\n")
  }
  bad <- sum(!is.finite(x$eff))
  if (bad) cat("NOT SOLVED: ", bad, " DMU(s); see $status.\n", sep = "")
  invisible(x)
}

summary.dea_price <- function(object, ...) {
  print(object)
  n <- object$n
  cat("\nby DMU (first ", min(10L, n), " of ", n, ")\n", sep = "")
  tb <- if (identical(object$model, "profit")) {
    data.frame(
      dmu = object$dmu,
      observed = round(object$profit_obs, 4),
      maximum = round(object$profit_max, 4),
      nerlovian = round(object$eff, 4),
      technical = round(object$technical, 4),
      allocative = round(object$allocative, 4),
      row.names = NULL, stringsAsFactors = FALSE
    )
  } else {
    data.frame(
      dmu = object$dmu,
      observed = round(object$observed, 4),
      optimal = round(object$optimal, 4),
      overall = round(object$eff, 4),
      technical = round(object$technical, 4),
      allocative = round(object$allocative, 4),
      row.names = NULL, stringsAsFactors = FALSE
    )
  }
  print(utils::head(tb, 10))
  invisible(object)
}

efficiency.dea_price <- function(object,
                                 type = c(
                                   "natural", "overall", "technical",
                                   "allocative"
                                 ), ...) {
  type <- .match_arg_ci(type, c(
    "natural", "overall", "technical",
    "allocative"
  ), "type")
  switch(type,
    natural    = object$eff,
    overall    = object$eff,
    technical  = object$technical,
    allocative = object$allocative
  )
}

nobs.dea_price <- function(object, ...) object$n

# The cost- or revenue-optimal quantities: the input mix a DMU would buy, or
# the output mix it would sell, at its own prices.  Not defined for the profit
# model, whose optimum is a point in both spaces at once and is read off the
# peers instead.
fitted.dea_price <- function(object, ...) {
  if (identical(object$model, "profit")) {
    stop("fitted() is not defined for a profit fit: the profit-maximizing ",
      "point moves inputs AND outputs, so there is no single side to ",
      "return. Use peers() for the DMU(s) that attain it, or ",
      "fitted(dea_ddf(...)) for the projection in the direction g.",
      call. = FALSE
    )
  }
  object$optimal_q
}

peers.dea_price <- function(object, threshold = 1e-8, ...) {
  .dea_peer_table(
    object$lambda, object$dmu, object$ref, threshold,
    "dea_cost()/dea_revenue()/dea_profit()"
  )
}

# ---------------------------------------------------------------------------
# Cross-efficiency.
# ---------------------------------------------------------------------------

print.dea_cross <- function(x, ...) {
  cat("--- Cross-efficiency ---\n")
  cat("technology:  ", toupper(x$rts), ", input oriented\n", sep = "")
  cat("secondary goal: ", x$secondary,
    if (identical(x$secondary, "none")) {
      "  <- ARBITRARY among alternate optima; see ?dea_cross"
    } else {
      ""
    },
    "\n",
    sep = ""
  )
  cat("DMUs: ", x$n, "   raters: ", x$nref, "   (",
    format(round(x$total_time, 3)), " sec)\n",
    sep = ""
  )
  if (!x$self && isTRUE(x$self_ref)) cat("self-appraisal excluded\n")

  cat("\ncross-efficiency (mean appraisal by every rater)\n")
  print(round(summary(x$eff[is.finite(x$eff)]), 4))
  if (!is.null(x$own)) {
    cat("\nown DEA score, for comparison\n")
    print(round(summary(x$own[is.finite(x$own)]), 4))
    cat("\nDMUs scoring 1 on their own weights: ",
      sum(x$own >= 1 - .DEA_CONSTANTS$TOL_EFF, na.rm = TRUE), " of ", x$n,
      ";  ties in the cross ranking: ",
      x$n - length(unique(round(x$eff, 8))), "\n",
      sep = ""
    )
  }
  invisible(x)
}

summary.dea_cross <- function(object, ...) {
  print(object)
  n <- object$n
  ord <- order(object$eff, decreasing = TRUE)
  cat("\nranked by cross-efficiency (first ", min(10L, n), " of ", n, ")\n",
    sep = ""
  )
  tb <- data.frame(
    rank = seq_len(n), dmu = object$dmu[ord],
    cross = round(object$eff[ord], 4),
    row.names = NULL, stringsAsFactors = FALSE
  )
  if (!is.null(object$own)) tb$own <- round(object$own[ord], 4)
  if (!is.null(object$maverick)) tb$maverick <- round(object$maverick[ord], 4)
  tb$spread <- round(object$spread[ord], 4)
  print(utils::head(tb, 10))
  invisible(object)
}

efficiency.dea_cross <- function(object,
                                 type = c(
                                   "natural", "cross", "own",
                                   "maverick"
                                 ), ...) {
  type <- .match_arg_ci(type, c("natural", "cross", "own", "maverick"), "type")
  switch(type,
    natural  = object$eff,
    cross    = object$eff,
    own      = .cross_needs_self(object$own, "own DEA score"),
    maverick = .cross_needs_self(object$maverick, "maverick index")
  )
}

.cross_needs_self <- function(z, what) {
  if (is.null(z)) {
    stop("The ", what, " needs each rated DMU to be one of the raters, and ",
      "this fit used an external `xref`/`yref`. Score the DMUs against ",
      "themselves to get it.",
      call. = FALSE
    )
  }
  z
}

nobs.dea_cross <- function(object, ...) object$n

# ---------------------------------------------------------------------------
# Shared by every peers() method: one row per (DMU, peer) pair.
# ---------------------------------------------------------------------------
# Unit labels for the peer tables. When the data had no row names, the labels
# are the generated "1", "2", ..., "n", and a caller holding an id column
# naturally writes dat$id[p$dmu] -- which indexes by NAME and silently gives
# NA. So positional labels come back as the integers they stand for, which
# index the same rows either way. Any other names (supplied ids, or a subset
# whose row names are "3", "7", ...) are returned unchanged.
.dea_unit_labels <- function(nm) {
  if (length(nm) && identical(
    nm, as.character(seq_along(nm))
  )) {
    seq_along(nm)
  } else {
    nm
  }
}

# The cut on lambda that makes a peer. A fit has already zeroed its noise in
# .dea_clean_lambda(), and the weights it kept below TOL_LAMBDA are there
# because they supply a real share of the DMU, so at the default threshold, or
# any lower one, every weight the fit kept is a peer. A higher threshold is
# the caller's own cut and applies as given.
.dea_peer_cut <- function(threshold) {
  if (threshold <= .DEA_CONSTANTS$TOL_LAMBDA) 0 else threshold
}

.dea_peer_table <- function(L, dmu, ref, threshold, who) {
  dmu <- .dea_unit_labels(dmu)
  ref <- .dea_unit_labels(ref)
  if (is.null(L)) {
    stop("This fit was made with peers = FALSE, so the lambda matrix was not ",
      "kept. Refit ", who, " with peers = TRUE.",
      call. = FALSE
    )
  }
  idx <- which(L > .dea_peer_cut(threshold), arr.ind = TRUE)
  if (!nrow(idx)) {
    return(data.frame(
      dmu = dmu[0], peer = ref[0],
      lambda = numeric(0), stringsAsFactors = FALSE
    ))
  }
  idx <- idx[order(idx[, 1L], -L[idx]), , drop = FALSE]
  data.frame(
    dmu = dmu[idx[, 1L]],
    peer = ref[idx[, 2L]],
    lambda = L[idx],
    row.names = NULL, stringsAsFactors = FALSE
  )
}

# ---------------------------------------------------------------------------
# Which efficient DMUs envelop nobody: the outliers for which the sample
# contains no comparable group.
#
# Chapter 21 section 6 makes the point that a DMU whose reference set is only
# itself is an outlier for which no comparable group exists: it is on the
# frontier because there is nothing in the sample to compare it with, and no
# amount of data about the other units would change its score.
#
# THE LITERAL READING OF THAT SENTENCE IS VACUOUS, AND MEASURING IT IS WHAT
# SHOWED IT. "The DMU's own optimal lambda is e_o" is true of EVERY efficient
# DMU, under every technology here -- an efficient unit is its own projection.
# The first version of this function tested exactly that and fired on 27 of
# charnes1981's 70 DMUs, which is precisely its efficient count: a second name
# for `efficient`, printed as if it were news.
#
# What is not vacuous, and is what the caveat is actually about, is the other
# direction: an efficient DMU that appears in NO OTHER DMU's reference set.
# Nothing in the sample is benchmarked against it, so nothing in the sample
# resembles it. It sits in a corner of the input-output space it occupies
# alone, it is efficient by default rather than by comparison, and if its data
# carry a misplaced decimal point there is no neighbour whose score would
# reveal it. That is the zero tail of the peer counts `summary()` already
# prints, which is why the roadmap called it one line off `peers()`.
#
# The diagonal is therefore excluded before counting. Leaving it in would make
# every efficient DMU its own referrer and put the count back at one for all
# of them, which is the vacuous version again, one level down.
#
# It is a property of the SELF-REFERENCED, non-super fit and of no other. With
# an external reference set the DMU is not in the set at all; under
# super-efficiency it is excluded from its own set by construction. Both
# return all FALSE rather than an error, because this feeds a print method.
# An unsolved DMU is never flagged: not knowing whether it is efficient is not
# the same as knowing it is isolated.
# ---------------------------------------------------------------------------
.dea_self_referencing <- function(object) {
  L <- object$lambda
  if (is.null(L) || !isTRUE(object$self_ref) || isTRUE(object$super)) {
    return(rep(FALSE, object$n))
  }
  M <- L > .dea_peer_cut(.DEA_CONSTANTS$TOL_LAMBDA)
  M[is.na(M)] <- FALSE
  d <- seq_len(min(dim(M)))
  M[cbind(d, d)] <- FALSE
  eff <- object$efficient
  !is.na(eff) & eff & colSums(M) == 0L
}

# ---------------------------------------------------------------------------
# plot() for the classes that are not "dea".
#
# WHY THESE EXIST. Until 1.0.3 `plot.dea` was the only plot method, and what
# happened to the other five classes was worse than nothing.
#
# `dea_price`, `dea_cross` and `dea_sim` all carry components named `x` and
# `y` -- the input and output matrices. R's plot generic therefore fell
# through to plot.default(), which FOUND those components and silently drew
# the raw inputs against the raw outputs: a plausible-looking scatter that
# says nothing whatever about cross-efficiency, or about a price
# decomposition. `dea_rts` and `dea_boot` have no such components, so the same
# fall-through instead failed with "'x' is a list, but does not have
# components 'x' and 'y'", which is a true statement about plot.default and a
# baffling one about a returns-to-scale object.
#
# Each method below draws the thing the object is actually for, and returns
# the plotted data invisibly so a caller can redraw it their own way.
# ---------------------------------------------------------------------------

# The standard presentation of bootstrap intervals: one row per DMU, sorted,
# with the interval as a segment and the bias-corrected point on it. The raw
# score is drawn too, because the DISTANCE between the two is the bias being
# corrected and is the thing worth looking at.
plot.dea_boot <- function(x, sort = TRUE, ...) {
  .dea_plot_intervals(x$table, sort, x$alpha,
    xlab = if (x$orientation == "in") {
      "efficiency (theta)"
    } else {
      paste0(
        "efficiency ",
        "(phi)"
      )
    },
    main = paste0("Simar-Wilson bootstrap, B = ", x$B), ...
  )
}

# Shared by plot.dea_boot() and plot.dea_subsample(), whose tables have the
# same columns: eff, bias_corrected, ci_lower, ci_upper.
.dea_plot_intervals <- function(tb, sort, alpha, xlab, main, ...) {
  ok <- is.finite(tb$bias_corrected) & is.finite(tb$ci_lower) &
    is.finite(tb$ci_upper)
  tb <- tb[ok, , drop = FALSE]
  if (nrow(tb) == 0L) {
    stop("No DMU has a finite interval to plot.",
      call. = FALSE
    )
  }
  if (isTRUE(sort)) tb <- tb[order(tb$bias_corrected), , drop = FALSE]
  i <- seq_len(nrow(tb))
  rng <- range(c(tb$ci_lower, tb$ci_upper, tb$eff), finite = TRUE)
  graphics::plot(tb$bias_corrected, i,
    xlim = rng, type = "n",
    xlab = xlab, ylab = "DMU, sorted", main = main, ...
  )
  graphics::segments(tb$ci_lower, i, tb$ci_upper, i, col = "grey70")
  graphics::points(tb$eff, i, pch = 4, cex = 0.5, col = "grey35")
  graphics::points(tb$bias_corrected, i, pch = 16, cex = 0.6, col = "steelblue")
  graphics::abline(v = 1, lwd = 2, col = "grey20", lty = 2)
  graphics::legend("bottomright",
    bty = "n",
    pch = c(4, 16, NA), lty = c(NA, NA, 1),
    col = c("grey35", "steelblue", "grey70"),
    legend = c(
      "raw", "bias corrected",
      paste0(round(100 * (1 - alpha)), "% interval")
    )
  )
  invisible(tb)
}

# Scale efficiency against the criterion that CLASSIFIES it. The rule is that
# sum(lambda) under constant returns is below 1 in the increasing-returns
# region and above 1 in the decreasing one, so this draws the classification
# and its evidence in the same picture -- which is the arrangement that would
# have made the inverted IRS/DRS rule of an early version visible at a glance
# rather than only through the cross-check that caught it. See ?dea_rts.
plot.dea_rts <- function(x, ...) {
  tb <- x$table
  ok <- is.finite(tb$scale_eff) & is.finite(tb$sum_lambda_crs)
  tb <- tb[ok, , drop = FALSE]
  if (nrow(tb) == 0L) {
    stop("No DMU has a finite scale efficiency to plot.",
      call. = FALSE
    )
  }
  cls <- factor(tb$rts, levels = c("irs", "crs", "drs"))
  col <- c(
    irs = "steelblue", crs = "grey20",
    drs = "darkorange"
  )[as.character(cls)]
  graphics::plot(tb$sum_lambda_crs, tb$scale_eff,
    pch = 16, cex = 0.7, col = col,
    xlab = "sum(lambda), constant returns",
    ylab = "scale efficiency",
    main = paste0(
      "Returns to scale (",
      if (x$orientation == "in") "input" else "output",
      " orientation)"
    ), ...
  )
  graphics::abline(v = 1, lty = 2, col = "grey50")
  graphics::abline(h = 1, lty = 2, col = "grey50")
  graphics::legend("bottomright",
    bty = "n", pch = 16,
    col = c("steelblue", "grey20", "darkorange"),
    legend = paste0(
      c("irs", "crs", "drs"), " (",
      tabulate(cls, 3L), ")"
    )
  )
  invisible(tb[, c("dmu", "sum_lambda_crs", "scale_eff", "rts")])
}

# The spread of appraisals each DMU receives. The mean alone is what `eff`
# already reports; what the matrix adds is how much that mean depends on whose
# weights were used, so the segment from the least to the most generous
# appraisal is the point of the plot. The self-appraisal is marked where there
# is one, since the gap between it and the mean is the maverick index.
plot.dea_cross <- function(x, sort = TRUE, ...) {
  E <- x$cross_matrix
  lo <- apply(
    E, 2L,
    function(z) if (all(is.na(z))) NA_real_ else min(z, na.rm = TRUE)
  )
  hi <- apply(
    E, 2L,
    function(z) if (all(is.na(z))) NA_real_ else max(z, na.rm = TRUE)
  )
  ok <- is.finite(x$eff) & is.finite(lo) & is.finite(hi)
  if (!any(ok)) stop("No DMU has a finite appraisal to plot.", call. = FALSE)
  o <- which(ok)
  if (isTRUE(sort)) o <- o[order(x$eff[o])]
  i <- seq_along(o)
  own <- if (is.null(x$own)) NULL else x$own[o]
  rng <- range(c(lo[o], hi[o], own), finite = TRUE)
  graphics::plot(x$eff[o], i,
    xlim = rng, type = "n",
    xlab = "appraisal", ylab = "DMU, sorted",
    main = paste0("Cross-efficiency (", x$secondary, ")"), ...
  )
  graphics::segments(lo[o], i, hi[o], i, col = "grey70")
  if (!is.null(own)) {
    graphics::points(own, i,
      pch = 4, cex = 0.5,
      col = "grey35"
    )
  }
  graphics::points(x$eff[o], i, pch = 16, cex = 0.6, col = "steelblue")
  graphics::legend("bottomright",
    bty = "n",
    pch = c(16, if (!is.null(own)) 4 else NA, NA),
    lty = c(NA, NA, 1),
    col = c("steelblue", "grey35", "grey70"),
    legend = c(
      "cross-efficiency",
      if (!is.null(own)) "self-appraisal" else NA,
      "range of appraisals"
    )
  )
  invisible(data.frame(
    dmu = x$dmu[o], cross = x$eff[o],
    lo = lo[o], hi = hi[o], row.names = NULL
  ))
}

# The decomposition, not the score. Overall efficiency is the product of the
# technical and allocative parts, so plotting one against the other puts each
# DMU at the point whose coordinates multiply to its `eff` -- and the contours
# of constant overall efficiency are the hyperbolas drawn behind them.
plot.dea_price <- function(x, ...) {
  ok <- is.finite(x$technical) & is.finite(x$allocative)
  if (!any(ok)) {
    stop("No DMU has a finite decomposition to plot.",
      call. = FALSE
    )
  }
  tec <- x$technical[ok]
  all_ <- x$allocative[ok]
  graphics::plot(tec, all_,
    pch = 16, cex = 0.7, col = "grey35",
    xlab = "technical efficiency", ylab = "allocative efficiency",
    main = paste0(
      toupper(substring(x$model, 1, 1)),
      substring(x$model, 2), " efficiency decomposition"
    ),
    xlim = range(c(tec, 1)), ylim = range(c(all_, 1)), ...
  )
  # Contour levels come from the DATA, not from a fixed ladder: overall
  # efficiency is often confined to a narrow band near 1, and fixed levels
  # then put every contour off the panel or crowd them into a corner.
  ov <- tec * all_
  ks <- unique(stats::quantile(ov[is.finite(ov)], c(.1, .3, .5, .7, .9),
    names = FALSE
  ))
  for (k in ks) {
    g <- seq(max(k, min(tec)), 1, length.out = 200)
    graphics::lines(g, k / g, col = "grey85")
  }
  graphics::abline(v = 1, h = 1, lty = 2, col = "grey50")
  graphics::legend("bottomleft",
    bty = "n", lty = 1, col = "grey85",
    legend = "constant overall efficiency"
  )
  invisible(data.frame(
    dmu = x$dmu[ok], technical = tec, allocative = all_,
    overall = x$eff[ok], row.names = NULL
  ))
}

# The design, with the truth drawn in -- which is the whole reason dea_sim()
# exists. With one input and one output the frontier is a curve and the
# sample sits under it; otherwise the informative picture is the distribution
# of the true efficiency the design generated.
plot.dea_sim <- function(x, ...) {
  d <- x$design
  if (d$p == 1L && d$q == 1L) {
    xg <- seq(d$x_range[1], d$x_range[2], length.out = 400)
    graphics::plot(x$x[, 1L], x$y[, 1L],
      pch = 16, cex = 0.7, col = "grey45",
      xlab = "x", ylab = "y",
      main = paste0("dea_sim(): n = ", d$n, ", returns = ", d$returns),
      ...
    )
    graphics::lines(xg, xg^d$returns, lwd = 2, col = "steelblue")
    graphics::legend("bottomright",
      bty = "n", pch = c(16, NA), lty = c(NA, 1),
      lwd = c(NA, 2), col = c("grey45", "steelblue"),
      legend = c("observed", "true frontier")
    )
    return(invisible(data.frame(
      x = x$x[, 1L], y = x$y[, 1L],
      row.names = NULL
    )))
  }
  graphics::hist(x$theta,
    breaks = "FD", col = "grey85", border = "white",
    xlab = "true input efficiency (theta)",
    main = paste0(
      "dea_sim(): p = ", d$p, ", q = ", d$q,
      ", returns = ", d$returns
    ), ...
  )
  graphics::abline(v = 1, lwd = 2, col = "steelblue")
  invisible(x$theta)
}
