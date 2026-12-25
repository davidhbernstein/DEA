# ---------------------------------------------------------------------------
# dea_boot() -- the smoothed homogeneous bootstrap of Simar and Wilson (1998).
#
# WHY IT IS NEEDED.  The DEA frontier is spanned by the observed DMUs, so it
# lies inside the true one: every efficiency score is biased toward 1, and the
# bias is not small.  A DEA score reported on its own is a point estimate of
# unknown accuracy from an estimator with a known, one-signed bias.  This is
# the single largest gap between how DEA is used and what is known about it.
#
# WHAT THE BOOTSTRAP DOES.  Resample efficiencies, rebuild a pseudo-sample
# whose frontier is the ESTIMATED one, re-estimate against it, and read the
# sampling distribution of (theta_hat - theta) off the resulting spread.
#
# THE SMOOTHING AND THE REFLECTION.  A naive resample of the theta_hat values
# is inconsistent: it puts an atom of probability on each observed score, and
# in particular a large atom on 1, so the pseudo-frontier is a fixed set of
# points rather than a draw from a density.  Simar and Wilson smooth the
# resample with a Gaussian kernel, which fixes that but would then leak
# probability past the boundary at theta = 1 -- exactly where the mass is.
# The fix is reflection: smooth the 2n-point set {theta_hat, 2 - theta_hat},
# which is symmetric about 1 by construction, then fold draws back across 1.
# No mass crosses the boundary because the density is symmetric there.
#
# The variance correction that follows the smoothing matters for the same
# reason a kernel density is not a resample: adding h*epsilon inflates the
# variance by h^2, so the draws are rescaled to put it back.
#
# READING THE OUTPUT.  `bias_corrected` is 2*theta_hat - mean(theta_hat*).
# Simar and Wilson warn against using it unconditionally: the correction
# removes a bias but adds the variance of the estimate of that bias, and it is
# a net loss unless |bias| is large relative to the bootstrap standard error.
# Their rule of thumb -- correct only when |bias|/se > 1/sqrt(3) -- is
# evaluated here and reported per DMU as `correct_worthwhile`, rather than
# being applied silently.
# ---------------------------------------------------------------------------

dea_boot <- function(object, B = 2000, alpha = 0.05,
                     bw = c("silverman", "nrd0", "ucv", "sj"),
                     seed = NULL, ncores = 1L, progress = interactive(),
                     method = c("homogeneous", "heterogeneous")) {
  .dea_check_flags(progress = progress)
  method <- .match_arg_ci(method, c("homogeneous", "heterogeneous"), "method")
  if (!inherits(object, "dea")) {
    stop("`object` must be a fit from dea(). The Simar-Wilson bootstrap is ",
      "defined for the radial efficiency estimator; dea_sbm() and ",
      "dea_ddf() have no equivalent published resampling scheme in this ",
      "package.",
      call. = FALSE
    )
  }
  if (!identical(object$model, "radial")) {
    stop("`object` is a ", object$model, " fit; dea_boot() needs a radial ",
      "fit from dea().",
      call. = FALSE
    )
  }
  .dea_require_plain_radial(object, "dea_boot")
  if (isTRUE(object$super)) {
    stop("The bootstrap does not apply to a super-efficiency fit: the ",
      "Andersen-Petersen score is not an estimator of a distance to the ",
      "true frontier, so there is no bias to correct.",
      call. = FALSE
    )
  }
  if (identical(object$rts, "fdh")) {
    stop("The Simar-Wilson (1998) homogeneous bootstrap is built for the ",
      "convex DEA estimator. Under free disposal the relevant scheme is ",
      "the subsampling bootstrap of Jeong and Simar (2006): use ",
      "dea_subsample(), which accepts this fit.",
      call. = FALSE
    )
  }
  if (!is.numeric(B) || length(B) != 1L || B < 2) {
    stop("`B` must be a single number of bootstrap replications, at least 2.",
      call. = FALSE
    )
  }
  B <- as.integer(B)
  if (!is.numeric(alpha) || length(alpha) != 1L || alpha <= 0 || alpha >= 1) {
    stop("`alpha` must be in (0, 1).", call. = FALSE)
  }

  t0 <- proc.time()[["elapsed"]]
  if (!isTRUE(object$self_ref)) {
    stop("The bootstrap resamples the technology, so it needs a fit whose ",
      "reference set IS the sample. This fit was scored against an ",
      "explicit `xref`/`yref`.",
      call. = FALSE
    )
  }
  X <- object$x
  Y <- object$y
  n <- object$n
  p <- object$p
  q <- object$q
  ori <- object$orientation
  rts <- object$rts
  eff <- object$eff
  if (any(!is.finite(eff))) {
    stop("The supplied fit has ", sum(!is.finite(eff)), " non-finite ",
      "efficiency score(s); the bootstrap has nothing to resample for ",
      "those DMUs.",
      call. = FALSE
    )
  }

  # Reflect about 1. This holds in either orientation: theta lies in (0, 1]
  # and phi in [1, Inf), and 1 is the boundary in both cases.
  refl <- c(eff, 2 - eff)
  if (method == "homogeneous") {
    h <- .dea_bandwidth(bw, refl, n)
    sd_refl <- stats::sd(refl)
    shrink <- sqrt(1 + h^2 / sd_refl^2)
  }

  if (!is.null(seed)) {
    old <- .rng_snapshot()
    on.exit(.rng_restore(old), add = TRUE)
    set.seed(seed)
  }

  # Scaling is applied once, outside the replication loop: the pseudo-sample
  # is a rescaling of the SAME columns, so the column means used here stay
  # valid and the LP stays well conditioned for every replication.
  sc <- .dea_scale(X, Y, object$scaling)
  Xs <- sc$X
  Ys <- sc$Y

  one_rep <- function(b) {
    beta <- sample(refl, n, replace = TRUE)
    mb <- mean(beta)
    tw <- mb + (beta + h * stats::rnorm(n) - mb) / shrink
    # Fold back across the boundary. The smoothed density is symmetric about
    # 1, so folding is a measure-preserving map onto the correct half-line.
    st <- if (ori == "in") {
      ifelse(tw > 1, 2 - tw, tw)
    } else {
      ifelse(tw < 1,
        2 - tw, tw
      )
    }
    # The fold always lands at or below 1 (input) or at or above 1 (output),
    # but in input orientation a draw at or above 2, or at or below 0, lands
    # at theta <= 0, which is not an efficiency. It used to be clamped to
    # 1e-12, which multiplied that pseudo-DMU's inputs by about 1e12 and could
    # give an observed DMU a score of 1e12 (or NA) in that replication. Such a
    # draw is now redrawn -- a new resampled value, smoothed about the same
    # mean -- so theta* comes from the smoothed density restricted to (0, 1].
    # A replication with no such draw consumes the same random numbers as
    # before and gives the same scores. Output orientation folds onto
    # [1, Inf) and never needs it.
    if (ori == "in") {
      bad <- which(st <= 0)
      while (length(bad)) {
        b2 <- sample(refl, length(bad), replace = TRUE)
        t2 <- mb + (b2 + h * stats::rnorm(length(bad)) - mb) / shrink
        st[bad] <- ifelse(t2 > 1, 2 - t2, t2)
        bad <- bad[st[bad] <= 0]
      }
    }

    # The pseudo-sample: move each DMU along its own orientation so that its
    # efficiency RELATIVE TO THE ESTIMATED FRONTIER is st instead of eff.
    if (ori == "in") {
      Xb <- Xs * (eff / st)
      Yb <- Ys
    } else {
      Xb <- Xs
      Yb <- Ys * (eff / st)
    }
    Bl <- .lp_radial_build(Xb, Yb, rts, ori)
    # Note which matrices go where: the TECHNOLOGY is the pseudo-sample, the
    # points EVALUATED against it are the original observations. Bootstrapping
    # the pseudo-points against themselves would just reproduce eff.
    #
    # The resulting scores routinely cross 1 -- theta* above it, phi* below --
    # because the pseudo-technology is a shrunken copy of the estimated one and
    # an original observation need not lie inside it. That is the whole point:
    # the spread on the far side of 1 is what the interval is built from, and
    # clamping these scores to the "valid" range would truncate exactly the
    # tail being measured.
    vapply(seq_len(n), function(o) .lp_radial_at(Bl, Xs, Ys, o)$eff, numeric(1))
  }

  # The heterogeneous scheme replaces the replication above; see the header of
  # .dea_boot_het_setup() below.
  redraws <- 0L
  if (method == "heterogeneous") {
    het <- .dea_boot_het_setup(Xs, Ys, eff, rts, ori, bw, n)
    h <- het$h
    one_rep <- function(b) {
      ps <- .dea_boot_het_pseudo(het, n)
      Bl <- .lp_radial_build(ps$X, ps$Y, rts, ori)
      out <- vapply(seq_len(n), function(o) {
        .lp_radial_at(Bl, Xs, Ys, o)$eff
      }, numeric(1))
      attr(out, "redraws") <- ps$redraws
      out
    }
  }

  reps <- .dea_replicate(one_rep, B, ncores, progress)
  if (method == "heterogeneous") {
    redraws <- sum(vapply(reps, function(r) {
      attr(r, "redraws") %||% 0L
    }, integer(1)))
    reps <- lapply(reps, function(r) {
      attr(r, "redraws") <- NULL
      r
    })
  }
  boot <- do.call(cbind, reps) # n x B
  rownames(boot) <- object$dmu

  mb <- rowMeans(boot, na.rm = TRUE)
  bias <- mb - eff
  se <- apply(boot, 1L, stats::sd, na.rm = TRUE)
  bc <- eff - bias

  # Percentile interval on (theta_hat* - theta_hat), inverted. Writing it as
  # 2*theta_hat - quantile(theta_hat*) rather than quantile(theta_hat*)
  # directly is what makes it an interval for theta and not for theta_hat.
  ql <- apply(boot, 1L, stats::quantile, probs = 1 - alpha / 2, na.rm = TRUE)
  qu <- apply(boot, 1L, stats::quantile, probs = alpha / 2, na.rm = TRUE)
  ci_lo <- 2 * eff - ql
  ci_hi <- 2 * eff - qu

  tab <- data.frame(
    dmu = object$dmu, eff = as.numeric(eff),
    bias = as.numeric(bias), se = as.numeric(se),
    bias_corrected = as.numeric(bc),
    ci_lower = as.numeric(ci_lo), ci_upper = as.numeric(ci_hi),
    # Simar and Wilson's rule: the correction pays only when
    # the bias it removes exceeds the noise it adds.
    correct_worthwhile = is.finite(se) & se > 0 &
      abs(bias) / se > 1 / sqrt(3),
    row.names = NULL, stringsAsFactors = FALSE
  )

  # A DMU outside every pseudo-technology has NA for every statistic, and one
  # outside most of them has statistics from a handful of replications. Both
  # used to pass silently: print() mentioned only that some scores were
  # missing. Under variable returns they are the DMUs at the edge of the data
  # (2026-12-22: about 3% of DMUs input-oriented and 8% output-oriented on
  # dea_sim() data, n = 30 and 100, heterogeneous scheme).
  .dea_boot_warn_missing(rowSums(is.na(boot)), B, object$dmu, rts, ori)

  structure(list(
    table = tab, boot = boot, B = B, alpha = alpha, bw = h,
    bw_rule = if (method == "heterogeneous" && !is.numeric(bw)) {
      "normal reference"
    } else {
      bw[1]
    },
    method = method, redraws = redraws,
    # Replications in which the DMU lay outside the pseudo-technology and so
    # has no score. Zero under the homogeneous scheme, whose pseudo-sample
    # keeps every DMU's fixed variables; possible under the heterogeneous one,
    # as in Simar and Wilson's own example. Its statistics use the rest.
    n_missing = stats::setNames(rowSums(is.na(boot)), object$dmu),
    orientation = ori, rts = rts, n = n, p = p, q = q, dmu = object$dmu,
    fit = object, total_time = proc.time()[["elapsed"]] - t0,
    call = match.call()
  ), class = "dea_boot")
}

# Says which DMUs have no bootstrap score, or scores from fewer than half of
# the replications, and why that happens.
.dea_boot_warn_missing <- function(n_missing, B, dmu, rts, ori) {
  none <- n_missing >= B
  few <- n_missing >= B / 2 & !none
  if (!any(none) && !any(few)) {
    return(invisible(NULL))
  }
  edge <- if (ori == "in") {
    "outputs above every pseudo-DMU's"
  } else {
    "inputs below every pseudo-DMU's"
  }
  warning(
    if (any(none)) {
      paste0(
        sum(none), " of ", length(n_missing), " DMU(s) lay outside every ",
        "one of the B = ", B, " pseudo-technologies and have no bootstrap ",
        "score, so their bias, se, bias_corrected and interval are NA. First: ",
        paste(utils::head(dmu[none], 5), collapse = ", "), ". "
      )
    },
    if (any(few)) {
      paste0(
        sum(few), " more DMU(s) have scores from fewer than half of the ",
        "replications, so their intervals rest on few draws. "
      )
    },
    "Under rts = \"", rts, "\" a DMU with ", edge, " has no score in a ",
    "replication; see $n_missing and ?dea_boot.",
    call. = FALSE
  )
}

# Bandwidth for the reflected sample. "silverman" is the robust normal
# reference rule Simar and Wilson use, on 2n points; the others come straight
# from stats and are offered because the choice is genuinely open and the
# reflected density is bimodal enough that a normal reference oversmooths it.
.dea_bandwidth <- function(bw, refl, n) {
  if (is.numeric(bw)) {
    if (length(bw) != 1L || bw <= 0) {
      stop("Numeric `bw` must be a single ",
        "positive number.",
        call. = FALSE
      )
    }
    return(bw)
  }
  bw <- .match_arg_ci(bw, c("silverman", "nrd0", "ucv", "sj"), "bw")
  h <- switch(bw,
    silverman = 0.9 * min(
      stats::sd(refl),
      stats::IQR(refl) / 1.349
    ) * (2 * n)^(-1 / 5),
    nrd0 = stats::bw.nrd0(refl),
    ucv = suppressWarnings(stats::bw.ucv(refl)),
    sj = suppressWarnings(stats::bw.SJ(refl))
  )
  if (!is.finite(h) || h <= 0) {
    # Happens when every score is 1 -- a degenerate sample, but a real one.
    warning("Bandwidth rule \"", bw, "\" returned ", h, "; falling back to a ",
      "small positive value. This usually means the efficiency scores ",
      "have (almost) no spread.",
      call. = FALSE
    )
    h <- 0.01
  }
  h
}

# Replicate, on one core or several. parallel is in Suggests, so a request for
# more than one core degrades to a serial run with a message rather than an
# error if it is not installed -- and never on Windows, where mclapply is a
# serial stub anyway.
.dea_replicate <- function(fn, B, ncores, progress) {
  ncores <- as.integer(ncores)
  use_par <- ncores > 1L && .Platform$OS.type != "windows" &&
    requireNamespace("parallel", quietly = TRUE)
  if (ncores > 1L && !use_par) {
    message(
      "ncores = ", ncores, " requested but parallel execution is not ",
      "available here; running serially."
    )
  }
  if (use_par) {
    # Forked workers used to inherit the parent's stream and reseed it from
    # the clock and their process ids, so `seed` gave different numbers on
    # every run once ncores > 1. Draw one integer from the caller's stream --
    # which `seed` has fixed -- and start the parallel streams from it, so a
    # run is reproducible for a given seed and ncores.
    s <- sample.int(.Machine$integer.max, 1L)
    old <- .rng_snapshot()
    on.exit(.rng_restore(old), add = TRUE)
    set.seed(s, kind = "L'Ecuyer-CMRG")
    return(parallel::mclapply(seq_len(B), fn,
      mc.cores = ncores,
      mc.set.seed = TRUE
    ))
  }
  out <- vector("list", B)
  for (b in seq_len(B)) {
    if (progress && (b %% 50 == 0 || b == 1L)) {
      cat(sprintf("\r  bootstrap %d/%d", b, B))
      utils::flush.console()
    }
    out[[b]] <- fn(b)
  }
  if (progress) cat("\r", strrep(" ", 30), "\r", sep = "")
  out
}

print.dea_boot <- function(x, ...) {
  cat("--- Simar-Wilson bootstrap (",
    if (identical(x$method, "heterogeneous")) {
      "heterogeneous, 2000"
    } else {
      "homogeneous, 1998"
    },
    ") ---\n",
    sep = ""
  )
  cat("model: radial, ", x$rts, ", ",
    if (x$orientation == "in") "input" else "output", " orientation\n",
    sep = ""
  )
  cat("B = ", x$B, "   bandwidth = ", format(x$bw, digits = 4),
    " (", x$bw_rule, ")   ", format(round(x$total_time, 2)), " sec\n",
    sep = ""
  )
  tb <- x$table
  cat("\nmean bias: ", format(mean(tb$bias), digits = 4),
    "   mean se: ", format(mean(tb$se), digits = 4), "\n",
    sep = ""
  )
  cat("bias correction worthwhile (|bias|/se > 1/sqrt(3)) for ",
    sum(tb$correct_worthwhile), " of ", x$n, " DMUs\n",
    sep = ""
  )
  nm <- x$n_missing
  if (!is.null(nm) && any(nm > 0)) {
    cat(sum(nm > 0), " DMU(s) fell outside some pseudo-technologies and have ",
      "fewer than B scores (at most ", max(nm), " missing); see $n_missing\n",
      sep = ""
    )
  }
  cat("\nfirst rows\n")
  print(utils::head(
    data.frame(
      dmu = tb$dmu, eff = round(tb$eff, 4),
      bias_corr = round(tb$bias_corrected, 4),
      lower = round(tb$ci_lower, 4), upper = round(tb$ci_upper, 4)
    ), 10
  ))
  invisible(x)
}

summary.dea_boot <- function(object, ...) {
  print(object)
  cat("\nefficiency, raw vs bias-corrected\n")
  print(rbind(
    raw = summary(object$table$eff),
    corrected = summary(object$table$bias_corrected)
  ))
  invisible(object)
}


# ---------------------------------------------------------------------------
# The heterogeneous bootstrap of Simar and Wilson (2000), "A general
# methodology for bootstrapping in non-parametric frontier models", Journal of
# Applied Statistics 27(6), 779-802; Louvain STAT discussion paper 9811
# (1998), section 4.2, whose numbering is cited below.
#
# WHY.  The homogeneous bootstrap above resamples the efficiency scores alone
# and puts every draw back on the DMU's own ray. That is consistent only if
# the distribution of inefficiency is the same everywhere on the frontier --
# the same for a labour-intensive DMU as for a capital-intensive one. Where it
# is not, the pseudo-samples have the wrong shape and the intervals need not
# cover at their nominal rate.
#
# WHAT CHANGES.  Inefficiency is smoothed JOINTLY with where the DMU sits. In
# input orientation a DMU is written (y, eta, delta): its outputs, the p - 1
# polar angles of its input vector, eta_j = atan(x_{j+1} / x_1), and its
# Shephard input distance delta = 1 / theta >= 1. A draw from a smoothed
# estimate of the density of those coordinates is a new output level, a new
# input mix and a new inefficiency drawn together.
#
# THE KERNEL (steps [2]-[8]).  The n rows Z_i = (y_i, eta_i, delta_i) are
# stacked with their reflections (y_i, eta_i, 2 - delta_i). Sigma1 is the
# covariance of Z and Sigma2 = D Sigma1 D with D = diag(1, ..., 1, -1), the
# covariance of the reflected rows. A bootstrap draw resamples n rows of the
# 2n, adds h * N(0, Sigma_l) noise (l = 1 for an original row, 2 for a
# reflected one), shrinks the result about the draw's mean by
# (1 + h^2)^(-1/2) so that its covariance is Sigma1 again, and folds a
# delta below 1 back to 2 - delta. h is the normal reference rule
# (4 / (p + q + 2))^(1 / (p + q + 4)) n^(-1 / (p + q + 4)) (eq. 4.15).
#
# THE PSEUDO-DMU (step [9]).  For a draw (y*, eta*, delta*), the input vector
# with angles eta* and first coordinate 1 is scored against the ORIGINAL
# sample; multiplying it by that Farrell score puts it on the estimated
# frontier at output y* (eq. 4.16), and multiplying again by
# delta* puts the pseudo-DMU delta* outside it (eq. 4.17). Where no frontier
# point exists at y* (an output beyond what the sample can produce under vrs)
# the draw is redrawn, as the paper does.
#
# Output orientation is the mirror image: (x, eta(y), phi), with phi >= 1
# the output score, angles of the output vector, and the pseudo-DMU's
# outputs the frontier outputs divided by phi*. The paper writes out the
# input case only; the output case is built by that symmetry.
#
# CHOICES MADE HERE WHERE THE PAPER LEAVES ROOM, each reported in the PR:
#  - Sigma1 is Campbell's (1980) robust M-estimator, which the paper
#    recommends (its footnote 9), written out below with Campbell's
#    constants b1 = 2, b2 = 1.25. It is not optional: the sample covariance
#    is dominated by the few very inefficient DMUs (delta = 1/theta is
#    heavy-tailed), and with it the kernel noise on delta swamps the data.
#  - h defaults to the normal reference rule. The paper prefers weighted
#    least-squares cross-validation (its appendix); a numeric `bw` is taken
#    as h directly, so a cross-validated value can be supplied.
#  - A draw whose levels are negative or whose angles leave [0, pi/2) is
#    redrawn, like an infeasible one, so every pseudo-sample has n DMUs. The
#    paper says such draws are deleted. Redraws are counted in `redraws`.
# ---------------------------------------------------------------------------
.dea_boot_het_setup <- function(Xs, Ys, eff, rts, ori, bw, n) {
  dirm <- if (ori == "in") Xs else Ys # the variables the score scales
  other <- if (ori == "in") Ys else Xs # the variables it holds fixed
  side <- if (ori == "in") "input" else "output"
  if (any(dirm[, 1L] <= 0)) {
    stop("method = \"heterogeneous\" measures each DMU's mix by its angles ",
      "from the first ", side, ", so that column must be positive for ",
      "every DMU. Put a strictly positive ", side, " first.",
      call. = FALSE
    )
  }
  k <- ncol(dirm)
  ang <- if (k > 1L) {
    atan(dirm[, -1L, drop = FALSE] / dirm[, 1L])
  } else {
    matrix(0, n, 0L)
  }
  # The Shephard distance, >= 1, in either orientation: 1/theta or phi.
  del <- if (ori == "in") 1 / eff else eff
  Z <- cbind(other, ang, del)
  d <- ncol(Z)
  S1 <- .cov_campbell(Z)
  Dg <- c(rep(1, d - 1L), -1)
  S2 <- S1 * outer(Dg, Dg)
  what <- if (ori == "in") {
    "input mixes and output levels"
  } else {
    "output mixes and input levels"
  }
  chol_or_stop <- function(S) {
    L <- tryCatch(chol(S), error = function(e) NULL)
    if (is.null(L)) {
      stop("The scores, ", what, " are collinear (their ",
        "covariance matrix is singular), so the joint density that ",
        "method = \"heterogeneous\" smooths does not exist. This happens ",
        "when a variable is constant or the scores have no spread; use ",
        "method = \"homogeneous\".",
        call. = FALSE
      )
    }
    L
  }
  L1 <- chol_or_stop(S1)
  L2 <- chol_or_stop(S2)
  h <- if (is.numeric(bw)) {
    if (length(bw) != 1L || !is.finite(bw) || bw <= 0) {
      stop("Numeric `bw` must be a single positive number.", call. = FALSE)
    }
    bw
  } else {
    (4 / (d + 2))^(1 / (d + 4)) * n^(-1 / (d + 4))
  }
  list(
    Z = Z, ZR = cbind(Z[, -d, drop = FALSE], 2 - del), L1 = L1, L2 = L2,
    h = h, d = d, k = k, q_other = ncol(other), ori = ori, rts = rts,
    B0 = .lp_radial_build(Xs, Ys, rts, ori)
  )
}

# One pseudo-sample of n DMUs, in the scaled units of the fit.
.dea_boot_het_pseudo <- function(het, n) {
  d <- het$d
  k <- het$k
  qo <- het$q_other
  draw <- function(m) {
    # Steps [5]-[8]: m rows of the 2n, smoothed, shrunk, folded.
    j <- sample.int(2L * n, m, replace = TRUE)
    r <- j > n
    Zs <- het$Z[pmin(j, n), , drop = FALSE]
    Zs[r, ] <- het$ZR[j[r] - n, , drop = FALSE]
    E <- matrix(stats::rnorm(m * d), m, d)
    E1 <- E %*% het$L1
    if (any(r)) E1[r, ] <- E[r, , drop = FALSE] %*% het$L2
    zbar <- colMeans(Zs)
    G <- sweep(sweep(Zs, 2L, zbar) + het$h * E1, 2L, sqrt(1 + het$h^2), "/")
    G <- sweep(G, 2L, zbar, "+")
    s <- G[, d]
    s <- ifelse(s < 1, 2 - s, s)
    list(
      oth = G[, seq_len(qo), drop = FALSE],
      ang = G[, qo + seq_len(k - 1L), drop = FALSE], s = s
    )
  }
  res_dir <- matrix(0, n, k)
  res_oth <- matrix(0, n, qo)
  todo <- seq_len(n)
  redraws <- 0L
  tries <- 0L
  while (length(todo)) {
    tries <- tries + 1L
    if (tries > 50L) {
      stop("method = \"heterogeneous\" could not place ", length(todo),
        " pseudo-DMU(s) on the estimated frontier in 50 draws: the drawn ",
        if (het$ori == "in") "outputs" else "inputs", " keep falling ",
        "outside the technology. Use rts = \"crs\" or method = ",
        "\"homogeneous\".",
        call. = FALSE
      )
    }
    g <- draw(length(todo))
    pl <- .dea_boot_het_place(het, g$oth, g$ang, g$s)
    ok <- pl$ok
    idx <- todo[ok]
    res_dir[idx, ] <- pl$dir[ok, , drop = FALSE]
    res_oth[idx, ] <- g$oth[ok, , drop = FALSE]
    redraws <- redraws + sum(!ok)
    todo <- todo[!ok]
  }
  if (het$ori == "in") {
    list(X = res_dir, Y = res_oth, redraws = redraws)
  } else {
    list(X = res_oth, Y = res_dir, redraws = redraws)
  }
}

# Step [9] for drawn rows: the levels `oth` of the variables the score holds
# fixed, the angles `ang` of the ones it scales, and the score s >= 1. Returns
# the pseudo-DMUs' scaled variables `dir` and `ok`, FALSE where the draw lies
# outside the support or no frontier point exists at the drawn levels.
.dea_boot_het_place <- function(het, oth, ang, s) {
  k <- het$k
  in_range <- if (k > 1L) rowSums(ang < 0 | ang >= pi / 2) == 0 else TRUE
  ok <- rowSums(oth < 0) == 0 & in_range
  dir <- cbind(1, tan(ang))
  Xp <- if (het$ori == "in") dir else oth
  Yp <- if (het$ori == "in") oth else dir
  f <- rep(NA_real_, nrow(dir))
  for (i in which(ok)) f[i] <- .lp_radial_at(het$B0, Xp, Yp, i)$eff
  ok <- ok & is.finite(f) & f > 0
  # Eq. 4.16, the frontier point at that mix and level, then eq. 4.17, s
  # outside it: inputs times delta* = s, or outputs divided by phi* = s.
  fr <- dir * f
  list(dir = if (het$ori == "in") fr * s else fr / s, ok = ok)
}

# Campbell's (1980) robust M-estimator of a covariance matrix: iteratively
# reweighted, with weight w = omega(d) / d on the Mahalanobis distance d,
# omega(d) = d up to d0 = sqrt(v) + b1 / sqrt(2) and
# d0 * exp(-(d - d0)^2 / (2 b2^2)) beyond it, mean sum(w x) / sum(w), and
# covariance sum(w^2 (x - m)(x - m)') / (sum(w^2) - 1). Campbell, N. A.
# (1980), Robust procedures in multivariate analysis I: robust covariance
# estimation, Applied Statistics 29, 231-237.
.cov_campbell <- function(Z, b1 = 2, b2 = 1.25, tol = 1e-8, maxit = 200L) {
  v <- ncol(Z)
  d0 <- sqrt(v) + b1 / sqrt(2)
  m <- colMeans(Z)
  S <- stats::cov(Z)
  for (it in seq_len(maxit)) {
    Si <- tryCatch(solve(S), error = function(e) NULL)
    if (is.null(Si)) {
      return(S)
    }
    C <- sweep(Z, 2L, m)
    d <- sqrt(pmax(rowSums((C %*% Si) * C), 0))
    w <- ifelse(d <= d0, 1, d0 * exp(-(d - d0)^2 / (2 * b2^2)) / d)
    m_new <- colSums(w * Z) / sum(w)
    C <- sweep(Z, 2L, m_new)
    S_new <- crossprod(C * w) / (sum(w^2) - 1)
    done <- max(abs(S_new - S)) <= tol * max(abs(S)) &&
      max(abs(m_new - m)) <= tol * max(1, abs(m))
    m <- m_new
    S <- S_new
    if (done) break
  }
  S
}

nobs.dea_boot <- function(object, ...) object$n
