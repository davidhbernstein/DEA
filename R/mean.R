# ---------------------------------------------------------------------------
# dea_mean() -- inference about MEAN efficiency, after Kneip, Simar and Wilson
# (2015), "When bias kills the variance". Equation and theorem numbers below
# are those of the November 2013 working paper of the same title.
#
# WHY THE ORDINARY INTERVAL FAILS. A DEA score is biased by about C n^-kappa,
# kappa = 2/(p+q+1) under vrs and 2/(p+q) under crs. Averaging n scores shrinks
# the variance of the mean like 1/n and leaves that bias alone, so once
# kappa <= 1/2 the bias is as large as the standard error or larger, and
# mean +- 1.96 sd / sqrt(n) is centred in the wrong place at every n
# (Theorem 4.1).
#
# THE BIAS ESTIMATE (4.15)-(4.20). Split the sample at random into two halves,
# score each half against itself, and average the two means: mu*_(n/2). Its
# bias is C (n/2)^-kappa, so
#
#     B = (mu*_(n/2) - mu_n) / (2^kappa - 1)
#
# estimates C n^-kappa. The 2015 paper uses one split; averaging B over several
# random splits, which removes most of the noise that one split adds, is
# Kneip, Simar and Wilson (2016) and Simar and Wilson (2020, eq. 3.19).
#
# THE STANDARD ERROR. What B leaves behind is of smaller order than n^-kappa,
# but once kappa < 1/2 it need not be smaller than n^(-1/2). Theorem 4.4
# therefore averages only n_kappa = floor(n^(2 kappa)) scores, and the standard
# error is sigma / sqrt(n_kappa), sigma being the standard deviation of all n
# scores (Theorem 4.1 (iv), divisor n). Two centres go with that width:
#
#   "subset"  the mean of n_kappa randomly chosen scores (4.24). Correct
#             coverage in the limit, but the answer depends on the draw.
#   "full"    the mean of all n (4.25): the same width about a better centre,
#             so coverage goes to 1 and a test's size to 0.
#
# With kappa >= 1/2 n_kappa = n and the two coincide. The paper's third
# interval, (4.22), keeps sqrt(n) at kappa = 2/5; its own remarks and Monte
# Carlo find (4.24) better there, so it is not offered.
#
# THE VARIANCE CORRECTION, variance = "corrected". sigma^2 averages squared
# distances of the DEA scores from THEIR mean, which is biased by B. Simar and
# Zelenyuk (2020, eqs. 3.1 and 3.5) measure them from the bias-corrected mean
# instead, and that is sigma^2 + B^2 exactly. It vanishes in the limit, costs
# nothing, since B is already computed, and can only widen the interval. It
# applies whichever centre and n_kappa are used (their 3.3 and 3.4).
# ---------------------------------------------------------------------------

dea_mean <- function(object, mu = NULL, alpha = 0.05, splits = 20L,
                     centre = c("full", "subset"), seed = NULL, ncores = 1L,
                     variance = c("plain", "corrected")) {
  call <- match.call()
  variance <- .match_arg_ci(variance, c("plain", "corrected"), "variance")
  centre <- .match_arg_ci(centre, c("full", "subset"), "centre")
  .dea_mean_check(object)
  if (!is.null(mu) && (!is.numeric(mu) || length(mu) != 1L ||
    !is.finite(mu) || mu <= 0)) {
    stop("`mu` must be a single positive number, the mean score under the ",
      "null hypothesis, or NULL for an interval only.",
      call. = FALSE
    )
  }
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
    alpha <= 0 || alpha >= 1) {
    stop("`alpha` must be in (0, 1).", call. = FALSE)
  }
  if (!is.numeric(splits) || length(splits) != 1L || !is.finite(splits) ||
    splits < 1 || splits != round(splits)) {
    stop("`splits` must be a whole number of random splits, at least 1.",
      call. = FALSE
    )
  }
  t0 <- proc.time()[["elapsed"]]
  if (!is.null(seed)) {
    old <- .rng_snapshot()
    on.exit(.rng_restore(old), add = TRUE)
    set.seed(seed)
  }

  eff <- as.numeric(object$eff)
  n <- object$n
  kappa <- -dea_rate(object$p, object$q, object$rts, what = "estimator")
  bias_k <- .dea_mean_bias(object, eff, kappa, as.integer(splits), ncores)
  bias <- mean(bias_k)
  # The floor is taken a hair up: n^(2 kappa) at kappa = 1/2 is n only to
  # rounding, and floor() of n - 1e-13 would drop a DMU.
  n_kappa <- as.integer(min(n, floor(n^(2 * kappa) + 1e-8)))
  sigma <- sqrt(mean((eff - mean(eff))^2))
  sigma_se <- if (variance == "corrected") sqrt(sigma^2 + bias^2) else sigma
  se <- sigma_se / sqrt(n_kappa)
  middle <- if (centre == "full" || n_kappa == n) {
    mean(eff)
  } else {
    mean(eff[sample.int(n, n_kappa)])
  }
  est <- middle - bias
  z <- stats::qnorm(1 - alpha / 2)
  stat <- if (is.null(mu)) NA_real_ else (est - mu) / se

  structure(list(
    estimate = est, mean_eff = mean(eff), bias = bias, bias_splits = bias_k,
    se = se, ci = c(lower = est - z * se, upper = est + z * se),
    mu = mu, statistic = stat,
    p_value = if (is.null(mu)) NA_real_ else 2 * stats::pnorm(-abs(stat)),
    sigma = sigma, variance = variance, kappa = kappa, n_kappa = n_kappa,
    centre = centre, splits = as.integer(splits), alpha = alpha,
    orientation = object$orientation, rts = object$rts,
    n = n, p = object$p, q = object$q, fit = object,
    total_time = proc.time()[["elapsed"]] - t0, call = call
  ), class = "dea_mean")
}

# What the theorems cover, and nothing more.
.dea_mean_check <- function(object) {
  if (!inherits(object, "dea")) {
    stop("`object` must be a fit from dea().", call. = FALSE)
  }
  if (!identical(object$model, "radial")) {
    stop("`object` is a ", object$model, " fit; dea_mean() is written for the ",
      "radial scores of dea(), which are what the central limit theorems it ",
      "uses are about.",
      call. = FALSE
    )
  }
  .dea_require_plain_radial(object, "dea_mean")
  if (!object$rts %in% c("vrs", "crs")) {
    stop("dea_mean() supports rts = \"vrs\" and \"crs\"; this fit is \"",
      object$rts, "\". ",
      if (identical(object$rts, "fdh")) {
        paste0(
          "The theorems cover free disposal, but the published coverage of ",
          "the interval is far below nominal at ordinary sample sizes."
        )
      } else {
        "The theorems do not cover that technology."
      },
      call. = FALSE
    )
  }
  if (isTRUE(object$super)) {
    stop("dea_mean() needs ordinary scores; this is a super-efficiency fit. ",
      "Refit with super = FALSE.",
      call. = FALSE
    )
  }
  if (!isTRUE(object$self_ref)) {
    stop("dea_mean() splits the sample that spans the technology, so it needs ",
      "a fit whose reference set IS the sample. This fit was scored against ",
      "an explicit `xref`/`yref`.",
      call. = FALSE
    )
  }
  bad <- sum(!is.finite(object$eff))
  if (bad) {
    stop(bad, " of the supplied fit's scores are not finite, so they have no ",
      "mean. See object$status.",
      call. = FALSE
    )
  }
  # Each half has to span a technology of its own.
  if (object$n < 2L * (object$p + object$q + 1L)) {
    stop("dea_mean() scores each half of the sample against itself; n = ",
      object$n, " leaves fewer than p + q + 1 = ", object$p + object$q + 1L,
      " DMUs in a half.",
      call. = FALSE
    )
  }
  invisible(NULL)
}

# One bias estimate per random split, (4.20). An odd n puts the extra DMU in
# the second half.
.dea_mean_bias <- function(object, eff, kappa, splits, ncores = 1L) {
  n <- object$n
  sc <- .dea_scale(object$x, object$y, object$scaling)
  half <- function(i) {
    X <- sc$X[i, , drop = FALSE]
    Y <- sc$Y[i, , drop = FALSE]
    m <- length(i)
    e <- .dea_radial(X, Y, X, Y, object$rts, object$orientation,
      super = FALSE, slack = FALSE, peers = FALSE, m, m, object$p, object$q
    )$eff
    mean(e)
  }
  one <- function(k) {
    i <- sample.int(n, n %/% 2L)
    (half(i) + half(setdiff(seq_len(n), i))) / 2
  }
  mu_half <- unlist(.dea_replicate(one, splits, ncores, FALSE))
  if (anyNA(mu_half)) {
    stop("The solver gave no score for some DMU in ", sum(is.na(mu_half)),
      " of ", splits, " half-sample splits, so the bias cannot be estimated. ",
      "Try another `seed`, or scaling = TRUE in dea().",
      call. = FALSE
    )
  }
  (mu_half - mean(eff)) / (2^kappa - 1)
}

print.dea_mean <- function(x, digits = 4, ...) {
  f <- function(v) format(round(v, digits), nsmall = digits)
  cat("--- Mean efficiency (Kneip, Simar and Wilson 2015) ---\n")
  cat("technology:  ", toupper(x$rts), ", ",
    if (x$orientation == "in") "input" else "output", " orientation\n",
    sep = ""
  )
  cat("DMUs: ", x$n, "   inputs: ", x$p, "   outputs: ", x$q, "\n\n", sep = "")
  cat("mean of the DEA scores:   ", f(x$mean_eff), "\n", sep = "")
  cat("estimated bias:           ", f(x$bias), "   (", x$splits,
    " half-sample split", if (x$splits > 1L) "s", ")\n",
    sep = ""
  )
  cat("bias-corrected mean:      ", f(x$estimate), "\n", sep = "")
  corrected <- identical(x$variance, "corrected")
  root <- if (corrected) "sqrt(sigma^2 + bias^2)" else "sigma"
  cat("standard error:           ", f(x$se), "   (", root, " / sqrt(",
    x$n_kappa, "))\n",
    sep = ""
  )
  cat(format(100 * (1 - x$alpha)), "% interval:             [",
    f(x$ci[["lower"]]), ", ", f(x$ci[["upper"]]), "]\n",
    sep = ""
  )
  if (!is.null(x$mu)) {
    cat("\nH0: mean = ", format(x$mu), "   z = ", f(x$statistic),
      "   p = ", format.pval(x$p_value, digits = 3), "\n",
      sep = ""
    )
  }
  if (x$n_kappa < x$n) {
    cat("\nWith p + q = ", x$p + x$q, " the standard error is that of ",
      x$n_kappa, " DMUs, not ", x$n, ".\n",
      sep = ""
    )
  }
  invisible(x)
}

# The DMUs behind the mean, not n_kappa, which only sets the standard error.
nobs.dea_mean <- function(object, ...) object$n
