## ---------------------------------------------------------------------------
## dea_hyperbolic() -- the hyperbolic graph measure of Fare, Grosskopf and
## Lovell (1985), under constant returns to scale.
##
## THE MEASURE.  Contract every input and expand every output by the SAME
## factor, the one on the inputs being the reciprocal of the one on the outputs:
##
##   delta(x, y) = min { delta > 0 : (delta x, y / delta) in T }
##
## delta = 1 is on the frontier and smaller is worse; delta is in (0, 1] when a
## DMU is scored against a reference set that contains it.  It is the measure
## Benchmarking calls ORIENTATION = "graph".
##
## UNDER CRS IT IS THE SQUARE ROOT OF THE INPUT-ORIENTED RADIAL SCORE, and that
## is how it is computed.  T is a cone, so (delta x, y / delta) is in T exactly
## when delta times that point, (delta^2 x, y), is; and the smallest delta^2 for
## which (delta^2 x, y) is in T is the input-oriented score theta.  Hence
##
##   delta = sqrt(theta),
##
## and the same argument carries every other part of the radial solution over:
## if lambda attains theta x >= X lambda and Y lambda >= y, then lambda / delta
## attains delta x >= X (lambda / delta) and Y (lambda / delta) >= y / delta.
## The second-stage slacks at (delta x, y / delta) are the radial slacks
## divided by delta, by the same rescaling of the slack program's feasible set,
## so the efficient DMUs, the peers and the status codes are dea()'s own.
## Nothing new is solved, and that is deliberate: the identity IS the test of
## the measure, and a separate program here would only be a second place for
## the two to disagree.
##
## UNDER ANY OTHER TECHNOLOGY IT IS NOT A LINEAR PROGRAM.  Without the cone
## there is no rescaling, and the constraint on the outputs, Y lambda >= y /
## delta, is not linear in (lambda, delta).  The literature offers two routes:
## a bisection on delta, each step a feasibility LP (what Benchmarking does),
## or the first-order linearisation of Fare, Grosskopf and Zaim (2002), which
## replaces y / delta by y (2 - delta) and is exact only at delta = 1.  The
## first is exact to the bisection's tolerance and slow; the second is fast
## and biased away from the frontier.  Which, if either, belongs here is an
## open decision, so the other technologies are refused, by name, rather than
## silently answered with one of them.
## ---------------------------------------------------------------------------

dea_hyperbolic <- function(x, y, data = NULL,
                           rts = c("crs", "vrs", "nirs", "ndrs", "fdh"),
                           slack = TRUE, peers = TRUE, scaling = TRUE,
                           xref = NULL, yref = NULL, dataref = NULL, ...) {
  .dea_reject_dots(match.call(expand.dots = FALSE)$..., "dea_hyperbolic",
                   parent.frame())
  call <- match.call()
  rts <- .match_arg_ci(rts, c("crs", "vrs", "nirs", "ndrs", "fdh"), "rts")
  if (!identical(rts, "crs")) {
    stop("dea_hyperbolic() is available for rts = \"crs\" only. Under rts = \"",
         rts, "\" the hyperbolic measure min { delta : (delta x, y / delta) ",
         "in T } is a nonlinear program: y / delta enters the output ",
         "constraints. It can be solved by bisection on delta or approximated ",
         "by the linearisation of Fare, Grosskopf and Zaim (2002), which ",
         "replaces y / delta by y (2 - delta); this package does neither yet. ",
         "For a simultaneous input-output measure under rts = \"", rts, "\", ",
         "use dea_ddf(x, y, direction = \"both\", rts = \"", rts, "\").",
         call. = FALSE)
  }
  t0 <- proc.time()[["elapsed"]]

  r <- dea(x = x, y = y, data = data, rts = "crs", orientation = "in",
           slack = slack, peers = peers, scaling = scaling,
           xref = xref, yref = yref, dataref = dataref)

  ## delta = sqrt(theta). A DMU scored exactly 1 stays exactly 1, so the
  ## efficient flags and the frontier atom are dea()'s.
  delta <- sqrt(r$eff)
  ## Divide by delta wherever it is a positive number; a row whose theta is 0
  ## (no output to scale) or NA (not solved) keeps dea()'s values.
  k <- ifelse(is.finite(delta) & delta > 0, 1 / delta, 1)

  L <- r$lambda
  if (!is.null(L)) L <- L * k
  sx <- r$slack_x; sy <- r$slack_y
  if (!is.null(sx)) { sx <- sx * k; sy <- sy * k }

  structure(list(
    eff = delta, model = "hyperbolic", rts = "crs", orientation = "graph",
    super = FALSE,
    lambda = L, sum_lambda = if (is.null(r$sum_lambda)) NULL else r$sum_lambda * k,
    slack_x = sx, slack_y = sy,
    efficient = r$efficient,
    status = r$status,
    theta = r$eff,
    v = NULL, u = NULL, u0 = NULL, mult_status = NULL, multipliers = FALSE,
    x = r$x, y = r$y, xref = r$xref, yref = r$yref, self_ref = r$self_ref,
    dmu = r$dmu, ref = r$ref, n = r$n, nref = r$nref, p = r$p, q = r$q,
    scaling = r$scaling, slack = r$slack,
    total_time = proc.time()[["elapsed"]] - t0,
    call = call
  ), class = c("dea_hyperbolic", "dea"))
}
