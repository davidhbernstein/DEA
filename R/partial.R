# ---------------------------------------------------------------------------
# dea_orderm() and dea_orderalpha() -- partial frontiers.
#
# WHAT THEY ARE FOR. A full frontier (FDH here, and DEA, which convexifies it)
# is the boundary of the WHOLE sample, so a single unit far outside the cloud
# -- an outlier, or a misplaced decimal point -- drags it, and every score
# measured against that stretch of frontier moves with it. A partial frontier
# benchmarks a DMU not against the best of everyone but against something
# less extreme:
#
#   order-m (Cazals, Florens and Simar 2002): the EXPECTED best of m units
#     drawn at random from those that produce at least as much (input
#     orientation) or use no more (output orientation).
#   order-alpha (Aragon, Daouia and Thomas-Agnan 2005; Daouia and Simar 2007):
#     the alpha-QUANTILE of the same comparison, so that a share 1 - alpha of
#     the comparable units does better.
#
# Both converge at root-n, not at the dimension-dependent rate of DEA and FDH
# (see dea_rate()), and both tend to the FDH score as m grows or as alpha
# goes to 1. The price is that a DMU can lie BEYOND a partial frontier, so
# scores cross 1: input theta_m > 1 means the unit uses less than the
# expected best of m comparable units. That is the feature, not a bug -- it is
# how an outlier shows itself -- and print() counts those units.
#
# EXACT, NOT SIMULATED. The usual implementation (Cazals et al. section 4, and
# nonparaeff::orderm) approximates the expectation with B Monte Carlo draws
# of m units each. Over the empirical distribution it has a closed form. Take
# the k comparable units' FDH ratios to DMU o, sorted, r_(1) <= ... <= r_(k).
# The minimum of m draws with replacement exceeds r_(l) with probability
# ((k - l) / k)^m, so
#
#   theta_m = sum_l r_(l) * [ ((k - l + 1)/k)^m - ((k - l)/k)^m ]
#
# and symmetrically for the maximum in output orientation. Same estimand, no
# simulation noise, no B to choose, and O(n^2 (p + q)) without a linear
# program. test-partial.R checks it against brute-force Monte Carlo.
#
# THE RATIOS ARE THE FDH ONES, shared through .fdh_ratios(), so the m -> Inf
# and alpha = 1 limits ARE dea(rts = "fdh") -- zero handling included -- and
# the tests assert that exactly rather than approximately.
#
# Free disposal only, deliberately: the order-m frontier is not convex, and
# the convex (DEA-type) variants in the literature are a different estimator
# with no closed form.
# ---------------------------------------------------------------------------

dea_orderm <- function(x, y, data = NULL, m = 25,
                       orientation = c("in", "out"),
                       xref = NULL, yref = NULL, dataref = NULL) {
  if (!is.numeric(m) || length(m) != 1L || !is.finite(m) || m < 1 ||
    m != round(m)) {
    stop("`m` must be a single whole number, at least 1: the number of ",
      "comparable units drawn. Larger m approaches the FDH frontier.",
      call. = FALSE
    )
  }
  .dea_partial(x, y, data, xref, yref, dataref, orientation, match.call(),
    type = "orderm", par = as.numeric(m)
  )
}

dea_orderalpha <- function(x, y, data = NULL, alpha = 0.95,
                           orientation = c("in", "out"),
                           xref = NULL, yref = NULL, dataref = NULL) {
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
    alpha <= 0 || alpha > 1) {
    stop("`alpha` must be a single number in (0, 1]. alpha = 1 is the FDH ",
      "frontier; smaller alpha lets a share 1 - alpha of comparable units ",
      "lie beyond the frontier.",
      call. = FALSE
    )
  }
  .dea_partial(x, y, data, xref, yref, dataref, orientation, match.call(),
    type = "orderalpha", par = alpha
  )
}

.dea_partial <- function(x, y, data, xref, yref, dataref, orientation, call,
                         type, par) {
  orientation <- .match_arg_ci(orientation, c("in", "out"), "orientation")
  t0 <- proc.time()[["elapsed"]]
  d <- .dea_data(x, y, data, xref, yref, dataref, FALSE, paste0("dea_", type))
  X <- d$X
  Y <- d$Y
  XR <- d$XR
  YR <- d$YR
  n <- nrow(X)

  # Scaled exactly as dea(rts = "fdh") scales, so the shared ratios -- and
  # their MIN_POS guard on a zero divisor -- are the same numbers there and
  # here. The ratios themselves are units invariant.
  sc <- .dea_scale(XR, YR, TRUE)
  Xs <- sweep(X, 2L, sc$sx, "/")
  Ys <- sweep(Y, 2L, sc$sy, "/")

  eff <- fdh <- rep(NA_real_, n)
  k <- integer(n)
  unbounded <- logical(n)
  inp <- identical(orientation, "in")
  for (o in seq_len(n)) {
    r <- .fdh_ratios(Xs, Ys, sc$X, sc$Y, o, orientation)
    if (is.null(r)) next
    # Output-oriented, every comparable peer at Inf means every output of o
    # is zero: no limit on its expansion (status 3, as dea() reports it).
    unbounded[o] <- !inp && all(r[r > -Inf] == Inf)
    r <- sort(r[is.finite(r)])
    # Empty when every comparable peer is out of reach through a zero input.
    if (!length(r)) next
    kk <- length(r)
    k[o] <- kk
    fdh[o] <- if (inp) r[1L] else r[kk]
    eff[o] <- if (identical(type, "orderm")) {
      .orderm_value(r, par, inp)
    } else {
      .orderalpha_value(r, par, inp)
    }
  }
  status <- ifelse(is.finite(eff), 0L, ifelse(unbounded, 3L, 2L))
  # Only an external reference set can leave a DMU with nothing comparable:
  # self-referenced, the DMU is always in its own comparison set.
  .dea_report_unsolved(status, n, d$self, paste0("dea_", type),
    requires = "a single reference DMU"
  )

  names(eff) <- names(fdh) <- names(k) <- d$dmu
  structure(list(
    eff = eff, fdh = fdh, n_comparable = k,
    model = type, m = if (type == "orderm") par else NULL,
    alpha = if (type == "orderalpha") par else NULL,
    orientation = orientation, status = status,
    x = X, y = Y, xref = XR, yref = YR, self_ref = d$self,
    dmu = d$dmu, ref = d$ref, n = n, nref = nrow(XR),
    p = ncol(X), q = ncol(Y),
    total_time = proc.time()[["elapsed"]] - t0, call = call
  ), class = "dea_partial")
}

# E[min of m draws] (input) or E[max of m draws] (output) from the empirical
# distribution of the sorted ratios r -- exact; see the header.
.orderm_value <- function(r, m, inp) {
  k <- length(r)
  l <- seq_len(k)
  w <- if (inp) {
    ((k - l + 1) / k)^m - ((k - l) / k)^m
  } else {
    (l / k)^m - ((l - 1) / k)^m
  }
  sum(w * r)
}

# The alpha-quantile of the comparison (Daouia and Simar 2007): input
# inf{theta : F(theta) > 1 - alpha}, output sup{lambda : S(lambda) > 1 - alpha},
# on the empirical distribution. Both are r_(1) or r_(k) -- the FDH score --
# at alpha = 1.
.orderalpha_value <- function(r, alpha, inp) {
  k <- length(r)
  # The small guard keeps k * alpha from landing a hair above a whole number
  # through floating point, which would skip a rank.
  j <- max(1L, ceiling(k * alpha - 1e-10))
  if (inp) r[k - j + 1L] else r[j]
}

print.dea_partial <- function(x, ...) {
  inp <- identical(x$orientation, "in")
  what <- if (identical(x$model, "orderm")) {
    paste0("order-m frontier, m = ", x$m)
  } else {
    paste0("order-alpha frontier, alpha = ", x$alpha)
  }
  cat("--- Partial frontier: ", what, " (",
    if (inp) "input" else "output", " oriented, free disposal) ---\n",
    sep = ""
  )
  cat("DMUs: ", x$n, "   inputs: ", x$p, "   outputs: ", x$q, "\n", sep = "")
  e <- x$eff[is.finite(x$eff)]
  if (length(e)) {
    cat("scores: mean ", format(round(mean(e), 4)), ", median ",
      format(round(stats::median(e), 4)), ", range ",
      format(round(min(e), 4)), " to ", format(round(max(e), 4)), "\n",
      sep = ""
    )
    beyond <- if (inp) {
      sum(e > 1 + .DEA_CONSTANTS$TOL_EFF)
    } else {
      sum(e < 1 - .DEA_CONSTANTS$TOL_EFF)
    }
    cat("beyond the partial frontier (", if (inp) "> 1" else "< 1", "): ",
      beyond, " of ", length(e), "\n",
      sep = ""
    )
  }
  bad <- sum(x$status != 0L)
  if (bad) {
    cat("NOT SOLVED: ", bad, " DMU(s) had no comparable unit.\n",
      sep = ""
    )
  }
  invisible(x)
}

summary.dea_partial <- function(object, ...) {
  print(object)
  tb <- data.frame(
    dmu = object$dmu, eff = round(object$eff, 4),
    fdh = round(object$fdh, 4),
    n_comparable = object$n_comparable, row.names = NULL,
    stringsAsFactors = FALSE
  )
  cat("\nscores by DMU (first ", min(10L, nrow(tb)), " of ", nrow(tb), ")\n",
    sep = ""
  )
  print(utils::head(tb, 10))
  cat("\n`fdh` is the full free-disposal frontier this one tends to as ",
    if (identical(object$model, "orderm")) "m grows" else "alpha goes to 1",
    ".\nA DMU beyond the partial frontier does better than the ",
    if (identical(object$model, "orderm")) {
      "expected best of m"
    } else {
      "chosen quantile of"
    }, "\ncomparable units; a few far beyond it are ",
    "the candidates for outliers.\n",
    sep = ""
  )
  invisible(object)
}

# type = "score" puts both orientations on the input-oriented scale, as
# efficiency.dea() does for a radial fit: the output-oriented score is phi,
# larger worse, so it is inverted. It used to ignore `type` and return phi
# un-inverted (issue 21, R2). Unlike a radial score it can exceed 1: a unit
# beyond the partial frontier does better than the benchmark it is held to.
efficiency.dea_partial <- function(object, type = c("natural", "score"), ...) {
  type <- .match_arg_ci(type, c("natural", "score"), "type")
  if (type == "natural" || identical(object$orientation, "in")) {
    return(object$eff)
  }
  1 / object$eff
}

nobs.dea_partial <- function(object, ...) object$n

# Partial against full: points off the diagonal are where the extreme units
# moved the full frontier, and points beyond the boundary line are the units
# doing better than the partial benchmark.
plot.dea_partial <- function(x, ...) {
  ok <- is.finite(x$eff) & is.finite(x$fdh)
  lab <- if (identical(x$model, "orderm")) {
    paste0("order-m, m = ", x$m)
  } else {
    paste0("order-alpha, alpha = ", x$alpha)
  }
  graphics::plot(x$fdh[ok], x$eff[ok],
    pch = 16,
    xlab = "FDH score (full frontier)", ylab = lab,
    main = "Partial against full frontier", ...
  )
  graphics::abline(0, 1, lty = 2)
  graphics::abline(h = 1, col = "steelblue", lwd = 2)
  invisible(data.frame(
    dmu = x$dmu[ok], fdh = x$fdh[ok], eff = x$eff[ok],
    row.names = NULL, stringsAsFactors = FALSE
  ))
}
