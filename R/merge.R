# ---------------------------------------------------------------------------
# dea_merge() -- potential gains from mergers, after Bogetoft and Wang (2005).
#
# THE QUESTION.  If DMUs A and B became one DMU using x_A + x_B to produce
# y_A + y_B, could that DMU do better than the two did apart?  The merged unit
# is scored against the ORIGINAL technology (the pre-merger reference set):
#
#   E      = score of (x_A + x_B, y_A + y_B)
#
# E < 1 (input orientation) means the merged unit could save a share 1 - E of
# its inputs; E > 1 (output orientation, where scores are phi >= 1) means it
# could expand its outputs by that factor.  Either way it is a POTENTIAL gain:
# the technology says such a unit is possible, not that the merger delivers it.
#
# THE DECOMPOSITION.  Part of E is only the partners being inefficient to
# begin with, which they could fix without merging.  Remove it by projecting
# each partner onto the frontier first (x_j e_j in input orientation, y_j e_j
# in output orientation, e_j its own score) and summing the projections:
#
#   E*       = score of the summed projections
#   learning = E / E*                    (what individual catch-up explains)
#   harmony  = score of E*'s point divided by the group size
#                                        (the gain from mixing the partners'
#                                         input-output mixes, at average size)
#   size     = E* / harmony              (what remains: the effect of scale)
#
# so that E = learning x harmony x size exactly.  Under constant returns the
# score is unchanged by scaling a point, so size = 1 identically; that is the
# closed-form check in the tests.
#
# The decomposition is Bogetoft and Otto (2011), table 9.1, and is what
# Benchmarking::dea.merge computes; the tests pin to it.
#
# WHERE THE MERGED UNIT IS OUTSIDE THE TECHNOLOGY.  Under variable (or
# non-increasing) returns the frontier does not extend beyond the largest
# reference DMU, and a merger adds up outputs, so in input orientation a
# merged unit whose output exceeds anything in the reference set has no
# feasible score.  Benchmarking returns Inf there and carries it into
# learning (NaN) and size (Inf).  Here the score is NA with status 2, the
# components that depend on it are NA, and a warning says which mergers and
# why.  Output orientation has the mirror case only for inputs below the
# smallest reference DMU, which a sum cannot produce.
# ---------------------------------------------------------------------------

dea_merge <- function(x, y, groups, data = NULL,
                      rts = c("vrs", "crs", "nirs", "ndrs"),
                      orientation = c("in", "out"), scaling = TRUE,
                      xref = NULL, yref = NULL, dataref = NULL, ...) {
  .dea_check_flags(scaling = scaling)
  .dea_reject_dots(
    match.call(expand.dots = FALSE)$..., "dea_merge",
    parent.frame()
  )
  call <- match.call()
  rts <- .match_arg_ci(rts, c("vrs", "crs", "nirs", "ndrs"), "rts")
  orientation <- .match_arg_ci(orientation, c("in", "out"), "orientation")
  t0 <- proc.time()[["elapsed"]]

  d <- .dea_data(x, y, data, xref, yref, dataref, FALSE, "dea_merge")
  X <- d$X
  Y <- d$Y
  XR <- d$XR
  YR <- d$YR
  n <- nrow(X)
  dmu <- d$dmu

  M <- .merge_matrix(groups, dmu, n)
  g <- nrow(M)
  size <- rowSums(M)

  # Every score below is dea()'s own radial score against the reference set.
  # Its warnings about a small sample would repeat once per call, and its
  # infeasibility warning would describe a single fit; both are muffled and
  # the infeasible mergers reported once, in this function's own words.
  score <- function(Xe, Ye) {
    rownames(Xe) <- rownames(Ye) <- NULL
    withCallingHandlers(
      dea(Xe, Ye,
        rts = rts, orientation = orientation, slack = FALSE,
        peers = FALSE, scaling = scaling, xref = XR, yref = YR
      ),
      warning = function(w) {
        m <- conditionMessage(w)
        if (startsWith(m, "Only ") || grepl("INFEASIBLE", m, fixed = TRUE)) {
          invokeRestart("muffleWarning")
        }
      }
    )
  }

  ind <- score(X, Y)
  e <- unname(ind$eff)
  in_merger <- colSums(M) > 0
  bad <- which(is.na(e) & in_merger)
  if (length(bad)) {
    stop("DMU(s) ", paste(dmu[bad], collapse = ", "), " in a merger have no ",
      "score against the reference set, so their projections -- and the ",
      "decomposition -- are undefined. Check `status` of dea() on the ",
      "same data and reference set.",
      call. = FALSE
    )
  }

  # Only partners enter a projection. A DMU in no merger may have no score
  # against an external reference set, and NA * 0 is NA in the products below.
  e_p <- ifelse(in_merger, e, 0)
  Xm <- M %*% X
  Ym <- M %*% Y
  if (orientation == "in") {
    Xp <- M %*% (X * e_p)
    Yp <- Ym
  } else {
    Xp <- Xm
    Yp <- M %*% (Y * e_p)
  }

  f_e <- score(Xm, Ym)
  f_s <- score(Xp, Yp)
  f_h <- score(Xp / size, Yp / size)
  E <- unname(f_e$eff)
  Es <- unname(f_s$eff)
  H <- unname(f_h$eff)

  learning <- E / Es
  sz <- Es / H
  # Exact by construction; snap the identities so 1 reads as 1.
  tol <- .DEA_CONSTANTS$TOL_EFF
  learning[!is.na(learning) & abs(learning - 1) < tol] <- 1
  sz[!is.na(sz) & abs(sz - 1) < tol] <- 1

  status <- cbind(
    merged = f_e$status, projected = f_s$status,
    harmony = f_h$status
  )
  labels <- rownames(M)
  rownames(status) <- labels

  infeasible <- labels[f_e$status == 2L | f_s$status == 2L]
  if (length(infeasible)) {
    warning(length(infeasible), " of ", g, " merger(s) lie outside the ",
      "reference technology and are reported as NA: ",
      paste(infeasible, collapse = "; "), ". Under rts = \"", rts,
      "\" the frontier does not extend beyond the reference DMUs, and ",
      if (orientation == "in") {
        paste0(
          "a merged unit's summed outputs exceed what any convex ",
          "combination of them produces. "
        )
      } else {
        paste0(
          "a merged unit's inputs fall outside what any convex ",
          "combination of them uses. "
        )
      },
      "rts = \"crs\" or the other orientation scores such units; which is ",
      "appropriate is a modelling choice.",
      call. = FALSE
    )
  }
  solved <- c(0L, 1L, 2L)
  unsolved <- !(f_e$status %in% solved) | !(f_s$status %in% solved) |
    !(f_h$status %in% solved)
  other <- labels[unsolved]
  if (length(other)) {
    codes <- sort(unique(c(status)[!c(status) %in% solved]))
    warning(length(other), " of ", g, " merger(s) did not solve (status ",
      paste(codes, collapse = "/"), ") and are reported as NA: ",
      paste(other, collapse = "; "), ".",
      call. = FALSE
    )
  }

  table <- data.frame(
    merger = labels, members = unname(size), eff = E,
    estar = Es, learning = learning, harmony = H,
    size = sz, row.names = NULL, stringsAsFactors = FALSE
  )

  structure(list(
    eff = stats::setNames(E, labels), estar = stats::setNames(Es, labels),
    learning = stats::setNames(learning, labels),
    harmony = stats::setNames(H, labels), size = stats::setNames(sz, labels),
    table = table, individual = stats::setNames(e, dmu), groups = M,
    merged_x = Xm, merged_y = Ym, status = status, rts = rts,
    orientation = orientation, n = n, nref = nrow(XR), self_ref = d$self,
    dmu = dmu, call = call, total_time = proc.time()[["elapsed"]] - t0
  ), class = "dea_merge")
}

# A 0/1 mergers-by-DMUs matrix from a list of groups, each given by DMU
# positions or names. Row names are the list's names where given, otherwise
# the members joined by "+".
.merge_matrix <- function(groups, dmu, n) {
  if (missing(groups) || !is.list(groups) || !length(groups)) {
    stop("`groups` must be a list with one element per merger, each giving ",
      "the DMUs that merge, by position or name: e.g. ",
      "list(c(1, 2), c(\"C\", \"D\")).",
      call. = FALSE
    )
  }
  M <- matrix(0, length(groups), n, dimnames = list(NULL, dmu))
  lab <- character(length(groups))
  for (k in seq_along(groups)) {
    gk <- groups[[k]]
    idx <- .merge_members(gk, dmu)
    if (is.null(idx) || !length(idx)) {
      stop("Merger ", k, " of `groups` must be DMU positions (whole numbers) ",
        "or DMU names.",
        call. = FALSE
      )
    }
    if (anyNA(idx)) {
      stop("Merger ", k, " names DMU(s) not in the data: ",
        paste(gk[is.na(idx)], collapse = ", "), ".",
        call. = FALSE
      )
    }
    if (any(idx < 1L | idx > n)) {
      stop("Merger ", k, " has a position outside 1 to ", n, ".",
        call. = FALSE
      )
    }
    if (anyDuplicated(idx)) {
      stop("Merger ", k, " lists the same DMU twice.", call. = FALSE)
    }
    M[k, idx] <- 1
    lab[k] <- paste(dmu[idx], collapse = "+")
  }
  nm <- names(groups)
  if (!is.null(nm)) lab[nzchar(nm)] <- nm[nzchar(nm)]
  rownames(M) <- lab
  M
}

# One merger's members as DMU positions: names are matched, whole numbers
# taken as they are, and anything else is NULL for the caller to refuse.
.merge_members <- function(gk, dmu) {
  if (is.character(gk)) {
    return(match(gk, dmu))
  }
  whole <- is.numeric(gk) && all(is.finite(gk)) && all(gk == round(gk))
  if (whole) as.integer(gk) else NULL
}

print.dea_merge <- function(x, digits = 4, ...) {
  cat("--- Potential gains from mergers (Bogetoft and Wang) ---\n")
  cat("technology:  ", toupper(x$rts), ", ",
    if (x$orientation == "in") "input" else "output", " orientation\n",
    sep = ""
  )
  cat("mergers: ", nrow(x$table), "   DMUs: ", x$n,
    if (!x$self_ref) paste0("   reference DMUs: ", x$nref) else "",
    "   (", round(x$total_time, 2), " sec)\n\n",
    sep = ""
  )
  if (x$orientation == "in") {
    cat(
      "eff < 1: the merged unit could produce its outputs with that share ",
      "of its inputs;\neff > 1: the partners do better apart.\n",
      sep = ""
    )
  } else {
    cat(
      "eff > 1: the merged unit could expand its outputs by that factor;\n",
      "eff < 1: the partners do better apart.\n",
      sep = ""
    )
  }
  cat("eff = learning x harmony x size\n\n")
  tb <- x$table
  num <- vapply(tb, is.numeric, logical(1L))
  num[["members"]] <- FALSE
  tb[num] <- lapply(tb[num], round, digits)
  print(tb, row.names = FALSE)
  invisible(x)
}

# The decomposition eff = learning x harmony x size, one group of bars per
# merger, with a line at 1 (no effect) and eff marked over each group.
plot.dea_merge <- function(x, ...) {
  tb <- x$table
  comp <- rbind(learning = tb$learning, harmony = tb$harmony, size = tb$size)
  colnames(comp) <- tb$merger
  if (all(is.na(comp))) {
    stop("No merger in this fit has a score to plot: all ", ncol(comp),
      " lie outside the reference technology (see `status`).",
      call. = FALSE
    )
  }
  args <- utils::modifyList(list(
    height = comp, beside = TRUE, legend.text = rownames(comp),
    ylim = c(0, max(c(comp, tb$eff, 1), na.rm = TRUE) * 1.1),
    ylab = "factor", main = "eff = learning x harmony x size"
  ), list(...))
  mids <- do.call(graphics::barplot, args)
  graphics::abline(h = 1, lty = 2)
  graphics::points(colMeans(mids), tb$eff, pch = 19)
  invisible(x)
}

nobs.dea_merge <- function(object, ...) object$n
