# ---------------------------------------------------------------------------
# dea_facets() -- which efficient DMUs are extreme, and the efficient faces
# they span.
#
# THE CLASSES (Charnes, Cooper and Thrall 1991). Every DMU is one of
#   "extreme efficient"   Pareto-Koopmans efficient and not a combination
#                         of other DMUs: a vertex (or, under crs, an
#                         extreme ray) of the frontier;
#   "efficient"           Pareto-Koopmans efficient but a combination of
#                         other efficient DMUs: on a face, not at a corner;
#   "weakly efficient"    radial score 1 with slack left: on the frontier's
#                         free-disposal extension, not on the efficient part;
#   "inefficient"         radial score below 1.
# Only the first two matter for the frontier's shape; deleting an
# "efficient" DMU leaves the frontier unchanged, deleting an extreme one
# does not.
#
# THE EXTREME TEST. A Pareto-efficient DMU o is a combination of others
# exactly when the program
#     sum_{j != o} lambda_j x_j <= x_o,  sum_{j != o} lambda_j y_j >= y_o,
#     returns to scale on lambda
# is feasible: a feasible lambda gives a point dominating o, which, o being
# Pareto efficient, must BE o. So o is extreme exactly when that program is
# infeasible. That is the radial super-efficiency program's feasibility
# region at theta = 1, solved here as a plain feasibility question so that a
# super-efficiency score of exactly 1 is never confused with one just above.
#
# THE FACES (Tone 2010, "friends"). A set of efficient DMUs lies on one
# efficient face exactly when their centroid is efficient: the centroid is
# in the relative interior of their convex hull, so the smallest face
# containing it contains them all. Being on one face is inherited by subsets,
# so the maximal sets -- "maximal friends" -- are found by growing sets one
# DMU at a time and keeping only those whose every smaller subset passed, as
# deaR::maximal_friends does. The efficiency test is the additive model's:
# the centroid is efficient when no slack is left, relative to its level.
#
# A face is FULL-DIMENSIONAL when its points span p + q - 1 dimensions
# (affinely under a technology with a returns-to-scale row, linearly under
# crs): a facet of the frontier, which is what sensitivity analysis needs.
# ---------------------------------------------------------------------------

dea_facets <- function(x, y, data = NULL,
                       rts = c("vrs", "crs", "nirs", "ndrs"),
                       orientation = c("in", "out"), max_sets = 1e5, ...) {
  .dea_reject_dots(
    match.call(expand.dots = FALSE)$..., "dea_facets",
    parent.frame()
  )
  call <- match.call()
  rts <- .match_arg_ci(rts, c("vrs", "crs", "nirs", "ndrs"), "rts")
  orientation <- .match_arg_ci(orientation, c("in", "out"), "orientation")
  # Checked here: a value below 1 used to run and then stop with "examined
  # more than -1 sets", which blamed the data rather than the argument.
  if (!is.numeric(max_sets) || length(max_sets) != 1L || is.na(max_sets) ||
    max_sets < 1) {
    stop("`max_sets` must be a single number of at least 1, such as the ",
      "default 1e5.",
      call. = FALSE
    )
  }
  t0 <- proc.time()[["elapsed"]]
  d <- .dea_data(x, y, data, NULL, NULL, NULL, FALSE, "dea_facets")
  X <- d$X
  Y <- d$Y
  dmu <- d$dmu
  n <- nrow(X)
  p <- ncol(X)
  q <- ncol(Y)

  quiet <- function(expr) {
    withCallingHandlers(expr, warning = function(w) {
      if (startsWith(conditionMessage(w), "Only ")) {
        invokeRestart("muffleWarning")
      }
    })
  }
  rad <- quiet(dea(X, Y, rts = rts, orientation = orientation, peers = FALSE))
  add <- quiet(dea_add(X, Y, rts = rts, measure = "ram", peers = FALSE))
  pareto <- add$efficient %in% TRUE
  weak <- !pareto & rad$eff %in% 1

  # Extreme: infeasible to reach o from the others.
  sc <- .dea_scale(X, Y, TRUE)
  Bl <- .lp_radial_build(sc$X, sc$Y, rts, "in")
  extreme <- rep(FALSE, n)
  for (o in which(pareto)) {
    # theta fixed at 1 by bounding it: the radial program with theta in
    # [1, 1] is exactly the feasibility question above.
    lpSolveAPI::set.bounds(Bl$lp, lower = 1, upper = 1, columns = 1L)
    z <- .lp_radial_at(Bl, sc$X, sc$Y, o, exclude = o)
    lpSolveAPI::set.bounds(Bl$lp, lower = 0, upper = .LP_INF, columns = 1L)
    extreme[o] <- identical(z$status, 2L)
  }
  class <- ifelse(extreme, "extreme efficient",
    ifelse(pareto, "efficient",
      ifelse(weak, "weakly efficient", "inefficient")
    )
  )
  class[is.na(rad$eff) & !pareto] <- NA_character_

  # Maximal friends among the efficient DMUs.
  E <- which(pareto)
  centroids <- function(sets, M) {
    cm <- vapply(
      sets, function(s) colMeans(M[s, , drop = FALSE]),
      numeric(ncol(M))
    )
    cm <- if (ncol(M) == 1L) matrix(cm, ncol = 1L) else t(cm)
    colnames(cm) <- colnames(M)
    cm
  }
  friends <- function(sets) {
    if (!length(sets)) {
      return(logical(0))
    }
    f <- quiet(dea_add(centroids(sets, X), centroids(sets, Y),
      xref = X, yref = Y, rts = rts, measure = "ram", peers = FALSE
    ))
    f$efficient %in% TRUE
  }
  # Every subset of u one smaller must already be a friends set.
  subsets_known <- function(u, key) {
    all(vapply(seq_along(u), function(i) {
      paste(u[-i], collapse = ",") %in% key
    }, logical(1)))
  }
  level <- lapply(E, function(e) e)
  maximal <- list()
  examined <- length(level)
  while (length(level)) {
    key <- vapply(level, paste, character(1), collapse = ",")
    cand <- list()
    if (length(level) > 1L) {
      for (a in seq_len(length(level) - 1L)) {
        for (b in (a + 1L):length(level)) {
          A <- level[[a]]
          Bs <- level[[b]]
          k <- length(A)
          if (k > 1L && !identical(A[-k], Bs[-k])) next
          u <- c(A, Bs[k])
          if (k > 1L && !subsets_known(u, key)) next
          cand[[length(cand) + 1L]] <- u
        }
      }
    }
    examined <- examined + length(cand)
    if (examined > max_sets) {
      stop("Finding the efficient faces examined more than ", max_sets,
        " sets of DMUs. The number of candidate sets grows quickly with ",
        "the number of efficient DMUs (", length(E), " here); raise ",
        "`max_sets` to go on.",
        call. = FALSE
      )
    }
    ok <- friends(cand)
    nxt <- cand[ok]
    # A set is maximal when no friends set one larger contains it.
    covered <- vapply(level, function(s) {
      any(vapply(nxt, function(u) all(s %in% u), logical(1)))
    }, logical(1))
    maximal <- c(maximal, level[!covered])
    level <- nxt
  }
  dims <- vapply(maximal, function(s) .face_dim(X, Y, s, rts), integer(1))
  full <- dims == p + q - 1L
  facets <- lapply(maximal, function(s) dmu[s])
  ord <- order(-dims, -lengths(maximal))
  facets <- facets[ord]
  dims <- dims[ord]
  full <- full[ord]
  maximal <- maximal[ord]

  structure(
    list(
      class = stats::setNames(class, dmu),
      table = data.frame(
        dmu = dmu, class = class, radial = unname(rad$eff),
        row.names = NULL, stringsAsFactors = FALSE
      ),
      faces = facets, face_index = maximal, dim = dims,
      full_dimensional = full,
      rts = rts, orientation = orientation, n = n, p = p, q = q, dmu = dmu,
      call = call, total_time = proc.time()[["elapsed"]] - t0
    ),
    class = "dea_facets"
  )
}

# Dimension of the face spanned by the DMUs in s: affine under a technology
# with a returns-to-scale row, linear (a cone through the origin) under crs.
.face_dim <- function(X, Y, s, rts) {
  Z <- cbind(X, Y)[s, , drop = FALSE]
  Z <- sweep(Z, 2L, colMeans(abs(cbind(X, Y))), "/")
  M <- if (rts == "crs") Z else sweep(Z, 2L, Z[1L, ])
  if (nrow(M) < 1L) {
    return(0L)
  }
  as.integer(qr(M, tol = 1e-9)$rank)
}

print.dea_facets <- function(x, ...) {
  cat("--- Extreme-efficient DMUs and efficient faces ---\n")
  cat("technology:  ", toupper(x$rts), "   DMUs: ", x$n, "   inputs: ", x$p,
    "   outputs: ", x$q, "   (", round(x$total_time, 2), " sec)\n\n",
    sep = ""
  )
  tb <- table(factor(x$class, levels = c(
    "extreme efficient", "efficient",
    "weakly efficient", "inefficient"
  )))
  print(tb)
  cat("\nmaximal efficient faces: ", length(x$faces), ", of which ",
    sum(x$full_dimensional), " full-dimensional (dimension ",
    x$p + x$q - 1L, ")\n",
    sep = ""
  )
  show <- utils::head(seq_along(x$faces), 10L)
  for (i in show) {
    cat("  [", x$dim[i], if (x$full_dimensional[i]) ", facet" else "", "] ",
      paste(x$faces[[i]], collapse = ", "), "\n",
      sep = ""
    )
  }
  if (length(x$faces) > 10L) {
    cat("  ... and ", length(x$faces) - 10L, " more\n", sep = "")
  }
  invisible(x)
}

# How many DMUs fall in each class, the table print() shows.
plot.dea_facets <- function(x, ...) {
  tb <- table(factor(x$class, levels = c(
    "extreme efficient", "efficient",
    "weakly efficient", "inefficient"
  )))
  args <- utils::modifyList(list(
    height = tb, ylab = "DMUs",
    main = paste0("DMU classes, ", toupper(x$rts))
  ), list(...))
  do.call(graphics::barplot, args)
  invisible(x)
}

nobs.dea_facets <- function(object, ...) object$n
