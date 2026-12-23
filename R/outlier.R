# ---------------------------------------------------------------------------
# dea_outlier() -- Wilson's (1993) outlier statistic.
#
# WHAT IT MEASURES.  Stack inputs and outputs into Z = [X Y], n x (p+q).  For
# a set L of r DMUs, the statistic is
#
#     R_L = det(Z_(L)' Z_(L)) / det(Z' Z)
#
# where Z_(L) drops the rows in L.  det(Z'Z) is the squared volume of the data
# cloud; R_L is the share of it left once L is removed.  A group of DMUs far
# from the rest -- in any direction, frontier or not -- takes a large share
# with it, so its R_L is small.  The matrix is NOT centred, as in Wilson's
# paper and in Benchmarking::outlier.ap: the cloud is measured from the
# origin, which is where a DEA technology starts.
#
# HOW IT IS COMPUTED.  By the matrix determinant lemma,
#
#     det(Z'Z - Z_L' Z_L) = det(Z'Z) det(I_r - Z_L (Z'Z)^{-1} Z_L')
#
# so R_L = det(I_r - H_LL), with H = Z (Z'Z)^{-1} Z' the hat matrix.  H is
# formed once from a QR decomposition, and every subset then costs the
# determinant of an r x r matrix -- for r <= 3 a closed form, vectorised over
# all subsets.  Benchmarking::outlier.ap instead forms and factors a
# (p+q) x (p+q) matrix for every subset.  For r = 1 the statistic is 1 minus
# the leverage h_ii, which is the closed-form check in the tests.
#
# The ratio is unchanged by rescaling any column (the factor cancels), so no
# scaling is applied.
#
# WHAT IT DOES NOT DO.  Wilson's diagnostic is graphical: for each r, plot
# log(R_L / R_min) for the smallest few R_L, and a subset whose value stands
# well apart from the rest is a candidate group.  There is no threshold in the
# paper and none is invented here; the function reports and plots, and never
# labels a DMU an outlier.
#
# A BUG IT DOES NOT SHARE.  outlier.ap records the minimising subset only when
# a later subset beats the running minimum, so when the very first subset
# enumerated -- DMUs 1..r -- is the minimum, its `imat` row is NA.  Measured:
# twelve DMUs with DMU 1 the obvious outlier gives imat[1, ] = NA; the same
# data with DMU 1 moved to the end gives 12.  Here every subset is ranked.
#
# CONNECTION TO summary.dea.  summary() lists efficient DMUs that are in no
# other DMU's reference set -- efficient for want of anything to compare
# them with.  That is a statement about the frontier; Wilson's is about the
# whole data cloud.  A DMU flagged by both is the case most worth checking by
# hand.  Given a self-referenced dea() fit of the same DMUs, `fit` marks them.
# ---------------------------------------------------------------------------

dea_outlier <- function(x, y, data = NULL, ndel = 3L, nlen = 25L, fit = NULL,
                        ...) {
  .dea_reject_dots(
    match.call(expand.dots = FALSE)$..., "dea_outlier",
    parent.frame()
  )
  call <- match.call()
  t0 <- proc.time()[["elapsed"]]

  # .dea_data() warns when there are few DMUs per variable, which is about
  # a frontier being efficient by dimension. There is no frontier here, and
  # the real limit is checked below, so that warning is muffled.
  d <- withCallingHandlers(
    .dea_data(x, y, data, NULL, NULL, NULL, FALSE, "dea_outlier"),
    warning = function(w) {
      if (startsWith(
        conditionMessage(w),
        "Only "
      )) {
        invokeRestart("muffleWarning")
      }
    }
  )
  X <- d$X
  Y <- d$Y
  Z <- cbind(X, Y)
  n <- nrow(Z)
  k <- ncol(Z)
  dmu <- d$dmu

  if (!is.numeric(ndel) || length(ndel) != 1L || is.na(ndel) ||
    ndel < 1 || ndel != round(ndel)) {
    stop("`ndel` must be a single whole number of at least 1: the largest ",
      "group of DMUs to consider removing together.",
      call. = FALSE
    )
  }
  if (!is.numeric(nlen) || length(nlen) != 1L || is.na(nlen) ||
    nlen < 2 || nlen != round(nlen)) {
    stop("`nlen` must be a single whole number of at least 2: how many of the ",
      "smallest ratios to keep for each group size.",
      call. = FALSE
    )
  }
  ndel <- as.integer(ndel)
  nlen <- as.integer(nlen)
  if (n - ndel < k) {
    stop("Removing ", ndel, " of ", n, " DMUs leaves ", n - ndel,
      ", fewer than the ", k, " inputs and outputs, so every ratio would be ",
      "0. dea_outlier() needs at least p + q + ndel = ", k + ndel,
      " DMUs; lower `ndel`.",
      call. = FALSE
    )
  }

  qz <- qr(Z)
  if (qz$rank < k) {
    stop("The inputs and outputs are linearly dependent (rank ", qz$rank,
      " of ", k, " columns), so det(Z'Z) is 0 and Wilson's ratio is not ",
      "defined. Drop a column that is a combination of the others.",
      call. = FALSE
    )
  }
  Q <- qr.Q(qz)
  H <- tcrossprod(Q)

  # The vectorised closed forms hold every subset in memory at once; the
  # general case loops over them. Both are capped rather than left to run
  # for hours or exhaust memory.
  cap <- function(r) if (r <= 3L) 1e7 else 1e6
  for (r in seq_len(ndel)) {
    m <- choose(n, r)
    if (m > cap(r)) {
      stop("Removing groups of ", r, " from ", n, " DMUs is ",
        format(m, big.mark = ",", scientific = FALSE), " subsets, more than ",
        format(cap(r), big.mark = ",", scientific = FALSE), ". Lower `ndel`; ",
        "Wilson's FEAR package (function ap) uses a faster search for ",
        "large problems.",
        call. = FALSE
      )
    }
  }

  last <- min(nlen, n)
  ratio <- matrix(NA_real_, last, ndel, dimnames = list(NULL, seq_len(ndel)))
  rmin <- stats::setNames(rep(NA_real_, ndel), seq_len(ndel))
  imat <- matrix(NA_integer_, ndel, ndel)
  tables <- vector("list", ndel)

  for (r in seq_len(ndel)) {
    cmb <- if (r == 1L) matrix(seq_len(n), 1L) else utils::combn(n, r)
    R <- .wilson_ratios(H, cmb, r)
    # R is a determinant of I - H_LL with H a projection, so it lies in
    # [0, 1]; rounding can put it a hair outside.
    R <- pmin(pmax(R, 0), 1)
    # A group whose removal leaves fewer than k independent rows has R = 0
    # exactly, but the determinant comes out as rounding noise (1e-16 or so)
    # or a hair below 0, and the noise then ranks these groups and turns
    # their log ratios into large finite numbers. Settle them by the rank of
    # what is left, which ties and duplicated DMUs make exact.
    tiny <- which(R < .WILSON_ZERO)
    if (length(tiny)) {
      dep <- vapply(
        tiny, function(j) {
          qr(Z[-cmb[, j], , drop = FALSE], tol = .WILSON_RANK_TOL)$rank < k
        },
        logical(1L)
      )
      R[tiny[dep]] <- 0
    }
    # Ties are broken by the subsets' lexicographic order (combn()'s), and
    # values equal to 10 significant digits count as tied. The determinants
    # of two subsets that are equal in exact arithmetic come out an ulp or
    # two apart, and which one is smaller depends on the platform: on the R
    # 4.0.0 CI cell the five-DMU example's tie at 5/117 put {3, 5} before
    # {2, 5}, the reverse of R 4.3, and imat followed it.
    keep <- order(signif(R, 10), seq_along(R))[seq_len(min(last, length(R)))]
    rmin[r] <- R[keep[1L]]
    # With rmin = 0, a group that also leaves a rank-deficient remainder ties
    # with it (log ratio 0) and every other group is infinitely far (Inf).
    lr <- if (rmin[r] > 0) {
      log(R[keep] / rmin[r])
    } else {
      ifelse(R[keep] == 0, 0, Inf)
    }
    ratio[seq_along(lr), r] <- lr
    imat[r, seq_len(r)] <- cmb[, keep[1L]]
    tables[[r]] <- data.frame(
      deleted = r,
      rank = seq_along(keep),
      ratio = R[keep],
      log_ratio = lr,
      dmus = vapply(
        keep, function(j) paste(dmu[cmb[, j]], collapse = ", "),
        character(1L)
      ),
      stringsAsFactors = FALSE
    )
    tables[[r]]$index <- lapply(keep, function(j) cmb[, j])
  }
  subsets <- do.call(rbind, tables)
  rownames(subsets) <- NULL

  isolated <- NULL
  if (!is.null(fit)) {
    if (!inherits(fit, "dea") || is.null(fit$n) || fit$n != n ||
      !isTRUE(fit$self_ref)) {
      stop("`fit` must be a dea() fit of the same ", n, " DMUs scored against ",
        "themselves, so that its reference sets refer to these rows.",
        call. = FALSE
      )
    }
    iso <- .dea_self_referencing(fit)
    isolated <- dmu[iso]
    subsets$isolated <- vapply(subsets$index, function(ix) {
      paste(dmu[ix[iso[ix]]], collapse = ", ")
    }, character(1L))
  }

  structure(
    list(
      ratio = ratio, rmin = rmin, imat = imat, subsets = subsets,
      isolated = isolated, ndel = ndel, nlen = last, n = n, p = ncol(X),
      q = ncol(Y), dmu = dmu, call = call,
      total_time = proc.time()[["elapsed"]] - t0
    ),
    class = "dea_outlier"
  )
}

# Below .WILSON_ZERO a ratio is checked for rank deficiency of what is left,
# at a QR tolerance far tighter than qr()'s default, so only an exact (or
# nearly exact) dependence is set to 0.
.WILSON_ZERO <- 1e-12
.WILSON_RANK_TOL <- 1e-10

# det(I_r - H[L, L]) for every column L of `cmb`. Closed forms for r <= 3,
# the general determinant otherwise.
.wilson_ratios <- function(H, cmb, r) {
  if (r == 1L) {
    return(1 - diag(H)[cmb[1L, ]])
  }
  hd <- diag(H)
  if (r == 2L) {
    i <- cmb[1L, ]
    j <- cmb[2L, ]
    return((1 - hd[i]) * (1 - hd[j]) - H[cbind(i, j)]^2)
  }
  if (r == 3L) {
    i <- cmb[1L, ]
    j <- cmb[2L, ]
    l <- cmb[3L, ]
    a <- 1 - hd[i]
    b <- 1 - hd[j]
    c <- 1 - hd[l]
    dd <- H[cbind(i, j)]
    e <- H[cbind(i, l)]
    f <- H[cbind(j, l)]
    return(a * b * c - a * f^2 - b * e^2 - c * dd^2 - 2 * dd * e * f)
  }
  I <- diag(r)
  apply(cmb, 2L, function(L) det(I - H[L, L, drop = FALSE]))
}

print.dea_outlier <- function(x, ...) {
  cat("--- Wilson (1993) outlier statistic ---\n")
  cat("DMUs: ", x$n, "   inputs: ", x$p, "   outputs: ", x$q,
    "   (", round(x$total_time, 2), " sec)\n\n",
    sep = ""
  )
  cat(
    "R = share of det(Z'Z) left after removing the group (smaller is more",
    "remote).\nlog ratio of the 2nd smallest R to the smallest: a large gap",
    "means the\nsmallest group stands apart. No threshold is applied; see",
    "plot().\n\n"
  )
  s <- x$subsets
  rows <- lapply(seq_len(x$ndel), function(r) {
    t <- s[s$deleted == r, , drop = FALSE]
    data.frame(
      removed = r, smallest = t$dmus[1L],
      R = signif(t$ratio[1L], 4),
      gap = if (nrow(t) > 1L) round(t$log_ratio[2L], 3) else NA,
      stringsAsFactors = FALSE
    )
  })
  print(do.call(rbind, rows), row.names = FALSE)
  if (!is.null(x$isolated)) {
    cat("\nEfficient in `fit` and in no other DMU's reference set: ",
      if (length(x$isolated)) paste(x$isolated, collapse = ", ") else "none",
      "\n",
      sep = ""
    )
  }
  invisible(x)
}

# Wilson's log-ratio plot, as in Benchmarking::outlier.ap.plot: for each group
# size, the log ratios of the 2nd to nlen-th smallest R to the smallest, with
# a dashed line through the 2nd. A dashed line far above 0 at some group
# size is what Wilson looks for.
plot.dea_outlier <- function(x, xlab = "Number of DMUs removed",
                             ylab = "log ratio", ...) {
  R <- x$ndel
  rat <- x$ratio[-1L, , drop = FALSE]
  fin <- rat[is.finite(rat)]
  ylim <- if (length(fin)) range(0, fin) else c(0, 1)
  graphics::plot(seq_len(R), rep(0, R),
    type = "p", ylim = ylim, xaxt = "n",
    xlab = xlab, ylab = ylab, ...
  )
  graphics::axis(1, at = seq_len(R))
  graphics::points(rep(seq_len(R), each = nrow(rat)), as.vector(rat))
  graphics::lines(seq_len(R), x$ratio[2L, ], lty = "dashed")
  invisible(x$ratio)
}

nobs.dea_outlier <- function(object, ...) object$n
