# ---------------------------------------------------------------------------
# dea_congestion() -- input congestion, after Fare, Grosskopf and Lovell
# (1985, 1994).
#
# WHAT CONGESTION IS.  An input is congesting when using LESS of it would give
# MORE output: too many workers on one machine, too much fertiliser on one
# field.  Free (strong) disposability of inputs assumes this away -- any
# extra input can be left idle at no cost -- so a strong-disposability
# frontier is flat, never downward-sloping, in an input.  Congestion is read
# off the difference between that frontier and one that does NOT assume the
# extra input can be thrown away.
#
# TWO OUTPUT-ORIENTED SCORES.  For DMU o, under variable or constant returns,
#
#   strong:  phi_S = max phi  s.t.  X lambda <= x_o,  Y lambda >= phi y_o
#   weak:    phi_W = max phi  s.t.  X lambda  = x_o,  Y lambda >= phi y_o
#
# (plus sum(lambda) = 1 under vrs).  The weak program holds the congested
# inputs at the DMU's own levels with an EQUALITY row: the comparison point
# must use exactly that much, as the DMU does.  The equality row is weak
# disposability, the same row dea_weak() puts on a bad output, and the program
# is solved by dea_weak()'s solver with the congested inputs in the bad block
# and the direction g = (0, y_o, 0), so beta is phi - 1.
#
#   congestion  C = phi_W / phi_S  in (0, 1]
#
# C = 1: no output is lost to congestion.  C < 1: the strong frontier,
# which may idle some of the input, reaches 1 / C times the output the weak
# frontier reaches at the DMU's own input levels.  phi_W itself is the
# technical efficiency that remains once congestion is accounted for; the
# decomposition phi_S = phi_W x (1 / C) is exact.
#
# WHICH INPUTS.  `congested` names the inputs that are held by equality; the
# rest stay freely disposable.  The default is every input, which asks
# whether the DMU is congested at all; naming one input asks whether THAT
# input is the one.
#
# THE FORM USED, AND THE ONE NOT USED.  Fare, Grosskopf and Lovell also wrote
# weak disposability with a scaling factor, X lambda = sigma x_o with sigma in
# (0, 1], which lets the comparison point use a proportional fraction of the
# DMU's inputs.  The plain equality above is the form the later congestion
# literature usually presents as the FGL approach, and is the one implemented;
# the two can differ, and the choice is recorded as open.
#
# AN EXTERNAL REFERENCE SET can leave the weak program infeasible: under vrs a
# DMU whose congested inputs lie outside the range of the reference set's has
# no convex combination matching them.  That DMU's phi_W and C are NA with
# status 2, as dea() reports an infeasible super-efficiency program.
# ---------------------------------------------------------------------------

dea_congestion <- function(x, y, data = NULL, congested = NULL,
                           rts = c("vrs", "crs"), peers = TRUE, scaling = TRUE,
                           xref = NULL, yref = NULL, dataref = NULL, ...) {
  .dea_check_flags(peers = peers, scaling = scaling)
  .dea_reject_dots(
    match.call(expand.dots = FALSE)$..., "dea_congestion",
    parent.frame()
  )
  call <- match.call()
  rts <- .match_arg_ci(rts, c("vrs", "crs"), "rts")
  t0 <- proc.time()[["elapsed"]]

  d <- .dea_data(x, y, data, xref, yref, dataref, FALSE, "dea_congestion")
  X <- d$X
  Y <- d$Y
  XR <- d$XR
  YR <- d$YR
  n <- nrow(X)
  nr <- nrow(XR)
  p <- ncol(X)
  q <- ncol(Y)

  cg <- .congestion_columns(congested, colnames(X), p)

  # The strong score is dea()'s own output-oriented score. Its warning about
  # a small sample repeats the one .dea_data() has just given, so it is
  # muffled; any other warning (an infeasible DMU) is passed on.
  strong <- withCallingHandlers(
    if (d$self) {
      dea(X, Y,
        rts = rts, orientation = "out", slack = FALSE, peers = FALSE,
        scaling = scaling
      )
    } else {
      dea(X, Y,
        rts = rts, orientation = "out", slack = FALSE, peers = FALSE,
        scaling = scaling, xref = XR, yref = YR
      )
    },
    warning = function(w) {
      if (startsWith(conditionMessage(w), "Only ")) {
        invokeRestart("muffleWarning")
      }
    }
  )

  # The weak score: dea_weak()'s program, congested inputs in the bad block.
  sc <- .dea_scale(XR, YR, scaling)
  Xs <- sweep(X, 2L, sc$sx, "/")
  Ys <- sweep(Y, 2L, sc$sy, "/")
  free <- !cg
  G <- cbind(matrix(0, n, sum(free)), Ys, matrix(0, n, sum(cg)))
  args <- list(
    Xs[, free, drop = FALSE], Ys, Xs[, cg, drop = FALSE], G, rts,
    FALSE, peers, n, sum(free), q, sum(cg)
  )
  if (!d$self) {
    args <- c(args, list(
      XR = sc$X[, free, drop = FALSE], YR = sc$Y,
      BR = sc$X[, cg, drop = FALSE]
    ))
  }
  res <- do.call(.weak_solve, args)

  phi_w <- 1 + res$beta
  phi_w[!res$status %in% c(0L, 1L)] <- NA_real_
  # The same snap dea() applies to its own score, so a DMU on the weak
  # frontier reads exactly 1.
  phi_w[is.finite(phi_w) & abs(phi_w - 1) < .DEA_CONSTANTS$TOL_EFF] <- 1
  phi_s <- strong$eff
  cong <- phi_w / phi_s
  # Equal to the tolerance the two scores are known to: no congestion.
  cong[is.finite(cong) & abs(cong - 1) < .DEA_CONSTANTS$TOL_EFF] <- 1

  dmu <- d$dmu
  names(phi_w) <- names(phi_s) <- names(cong) <- dmu
  L <- res$lambda
  if (!is.null(L)) {
    L[abs(L) < .DEA_CONSTANTS$TOL_LAMBDA] <- 0
    dimnames(L) <- list(dmu, d$ref)
  }

  .dea_report_unsolved(res$status, n, d$self, "dea_congestion",
    requires = paste0(
      "a combination of reference DMUs using exactly the ",
      "congested inputs"
    )
  )

  structure(list(
    eff = cong, congestion = cong, phi_strong = phi_s, phi_weak = phi_w,
    congested_dmu = is.finite(cong) & cong < 1,
    congested = colnames(X)[cg],
    model = "congestion", rts = rts, orientation = "out", super = FALSE,
    lambda = L, sum_lambda = if (is.null(L)) NULL else rowSums(L),
    efficient = is.finite(phi_w) & phi_w == 1 & is.finite(phi_s) & phi_s == 1,
    status = res$status, strong_status = strong$status,
    x = X, y = Y, xref = XR, yref = YR, self_ref = d$self,
    dmu = dmu, ref = d$ref, n = n, nref = nr, p = p, q = q,
    scaling = scaling, slack = FALSE,
    total_time = proc.time()[["elapsed"]] - t0,
    call = call
  ), class = c("dea_congestion", "dea"))
}

# `congested` as a logical mask over the inputs: NULL is all of them; names
# or positions pick some.
.congestion_columns <- function(congested, nms, p) {
  if (is.null(congested)) {
    return(rep(TRUE, p))
  }
  if (is.character(congested)) {
    bad <- setdiff(congested, nms)
    if (length(bad)) {
      stop("`congested` names ", paste0("\"", bad, "\"", collapse = ", "),
        ", which ", if (length(bad) == 1L) "is" else "are",
        " not an input. The inputs are ",
        paste0("\"", nms, "\"", collapse = ", "), ".",
        call. = FALSE
      )
    }
    out <- nms %in% congested
  } else if (is.numeric(congested)) {
    whole <- all(congested == round(congested))
    if (!whole || any(congested < 1) || any(congested > p)) {
      stop("`congested` as positions must be whole numbers from 1 to ", p,
        ", the number of inputs.",
        call. = FALSE
      )
    }
    out <- seq_len(p) %in% congested
  } else {
    stop("`congested` must be input names, input positions, or NULL for all ",
      "inputs.",
      call. = FALSE
    )
  }
  if (!any(out)) {
    stop("`congested` selects no input; give at least one, or NULL for all.",
      call. = FALSE
    )
  }
  out
}

print.dea_congestion <- function(x, ...) {
  cat("--- Input congestion (Fare, Grosskopf and Lovell) ---\n")
  cat("technology:  ", toupper(x$rts), ", output orientation\n", sep = "")
  cat("DMUs: ", x$n, "   inputs: ", x$p, "   outputs: ", x$q,
    "   (", format(round(x$total_time, 3)), " sec)\n",
    sep = ""
  )
  cat("held at observed levels: ", paste(x$congested, collapse = ", "), "\n",
    sep = ""
  )
  if (!isTRUE(x$self_ref)) {
    cat("scored against an EXTERNAL reference set of ", x$nref, " DMUs\n",
      sep = ""
    )
  }
  cat("\ncongestion C = phi_weak / phi_strong (1 = none, smaller is more)\n")
  e <- x$eff
  print(round(summary(e[is.finite(e)]), 4))
  cat("\ncongested DMUs (C < 1): ", sum(x$congested_dmu), " of ", x$n, "\n",
    sep = ""
  )
  bad <- sum(!is.finite(e))
  if (bad) cat("NOT SOLVED: ", bad, " DMU(s); see $status.\n", sep = "")
  invisible(x)
}
