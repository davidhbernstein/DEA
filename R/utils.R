# ---------------------------------------------------------------------------
# Shared constants, input coercion and validation.
# ---------------------------------------------------------------------------

# Tolerances. DEA is a linear program, so the answer is exact up to the
# solver's tolerance -- these are about deciding when a number that "should"
# be 0 or 1 actually is, not about statistical precision.
.DEA_CONSTANTS <- list(
  TOL_EFF = 1e-9, # snap an efficiency this close to 1 onto 1
  TOL_LAMBDA = 1e-8, # a lambda below this is not a peer...
  TOL_PEER_SHARE = 1e-6, # ...unless it supplies this share of a DMU's value
  TOL_SLACK = 1e-8, # a slack below this is zero
  LP_EPSEL = 1e-12, # lpSolveAPI rounding epsilon
  MIN_POS = 1e-12, # floor for a denominator that must be positive
  # Solver settings to try, in order, each on a FRESH program, when the plain
  # rebuild still fails. These are the second remedy, not a variant of the
  # first: rebuilding fixes the basis-state class and does nothing for this
  # one. "range" recovered all five cases observed in September, "mean" four,
  # which is the order of the first two.
  #
  # The PRIMAL SIMPLEX is last, added 2026-11-04. A sweep of 160,000 fits at
  # n = 50 left 3 DMUs unsolved after both scaling modes, all output-oriented
  # vrs and all undominated in every input -- the degenerate-vertex class --
  # plus a fourth found by horserace/rts_stat_rate.R (seed 41404). lpSolve's
  # default is the dual simplex in phase 1; switching both phases to primal
  # recovered all four, every scaling mode at most two. Each recovered value is
  # phi = 1, matching Benchmarking and the duality argument at
  # .lp_solve_retry(). It is last so that every case the scaling modes already
  # recovered gets exactly the answer it got before.
  LP_FALLBACK = list(
    list(scaling = "range"),
    list(scaling = "mean"),
    list(simplextype = c("primal", "primal"))
  )
)

# Zero the intensity weights that are numerical noise, and keep the ones that
# are small only because the peer is much larger than the DMU.
#
# A fixed cut on lambda is not enough. A DMU of size 1 whose only peer has
# size 1e9 is enveloped at lambda = 1e-9, and zeroing that left the DMU with
# no peer at all and a lambda row that no longer reproduced its projection.
# So a lambda below TOL_LAMBDA is kept when it supplies at least
# TOL_PEER_SHARE of the DMU's own value in some input or output: lambda_j
# times the peer's value over the DMU's, at its largest. Columns where the
# DMU has a zero are left out of that ratio, which is unbounded there. Every
# lambda at or above TOL_LAMBDA is kept as before, so this only ever adds
# peers. The ratio is unchanged by column scaling, so the data may be passed
# in the caller's units or the solver's.
.dea_clean_lambda <- function(L, X, Y, XR, YR) {
  small <- !is.na(L) & abs(L) < .DEA_CONSTANTS$TOL_LAMBDA
  rows <- which(rowSums(small & L != 0) > 0)
  if (length(rows)) {
    R <- abs(cbind(XR, YR))
    D <- abs(cbind(X, Y))
    for (o in rows) {
      use <- D[o, ] > 0
      if (!any(use)) next
      ratio <- sweep(R[, use, drop = FALSE], 2L, D[o, use], "/")
      share <- abs(L[o, ]) * apply(ratio, 1L, max)
      small[o, ] <- small[o, ] & !(share >= .DEA_CONSTANTS$TOL_PEER_SHARE)
    }
  }
  L[small] <- 0
  L
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# `data` is the THIRD positional argument of every entry point, so a call
# meant as dea_add(x, y, "ram") quietly puts "ram" there and takes the default
# measure instead -- returning a well-formed answer to a question nobody
# asked. Nothing downstream notices, because a matrix `x` never consults
# `data`. Refuse anything that could not possibly be a data source.
.dea_check_data_arg <- function(data) {
  if (is.null(data)) {
    return(invisible(TRUE))
  }
  if (is.data.frame(data) || is.matrix(data) || is.list(data) ||
    is.environment(data)) {
    return(invisible(TRUE))
  }
  stop("`data` must be a data frame (or matrix/list), not ",
    if (is.character(data)) paste0("the string \"", data[1], "\""),
    if (!is.character(data)) paste0("a ", class(data)[1]),
    ". If you meant to set another argument, name it -- `data` is the ",
    "third positional argument of every entry point in this package.",
    call. = FALSE
  )
}

# Resolve an x/y argument into a numeric matrix with one row per DMU.
#
# Accepts a matrix, a data frame, a bare numeric vector (one variable), or --
# when `data` is supplied -- a character vector of column names or a one-sided
# formula.  The formula/character forms exist so that a call reads like the
# rest of R's modelling code; the matrix form exists because that is what the
# DEA literature and every other DEA package use.
.dea_matrix <- function(arg, data, what, factors = FALSE) {
  # Checked here as well as in .dea_data(), so that every entry point that
  # reads x/y gets it: dea_rts(x, y, "out") used to put "out" in `data`,
  # ignore it, and silently run the input orientation.
  .dea_check_data_arg(data)
  if (inherits(arg, "formula")) {
    if (is.null(data)) {
      stop("`", what, "` was given as a formula, which needs `data`.",
        call. = FALSE
      )
    }
    if (length(arg) != 2L) {
      stop("`", what, "` must be a ONE-sided formula such as ~ x1 + x2.",
        call. = FALSE
      )
    }
    tt <- stats::terms(arg, data = data)
    # na.pass, not the default na.omit: model.matrix() would otherwise drop
    # rows with a missing value without a word, so the fit silently had fewer
    # DMUs (or, with the NA in x only, failed on a row count). .dea_num()
    # below is where missing values are refused, with the reason.
    mf <- stats::model.frame(tt,
      data = as.data.frame(data),
      na.action = stats::na.pass
    )
    # model.matrix() turns a factor or character variable into 0/1 dummy
    # columns, which DEA would then read as inputs or outputs in their own
    # right: ~ labor + region gave an input "regionWest" without a word.
    # Covariates for the second-stage regression are the exception: there
    # dummies are exactly what a factor should become.
    if (!factors) .dea_refuse_nonnumeric(mf, what)
    m <- stats::model.matrix(tt, data = mf)
    m <- m[, colnames(m) != "(Intercept)", drop = FALSE]
    if (!ncol(m)) stop("`", what, "` selected no variables.", call. = FALSE)
    return(.dea_num(m, what))
  }
  if (is.character(arg)) {
    if (is.null(data)) {
      stop("`", what, "` was given as column names, which needs `data`.",
        call. = FALSE
      )
    }
    data <- as.data.frame(data)
    miss <- setdiff(arg, names(data))
    if (length(miss)) {
      have <- names(data)
      stop("`", what, "`: column(s) not found in `data`: ",
        paste(miss, collapse = ", "), ". `data` has ",
        paste(utils::head(have, 10L), collapse = ", "),
        if (length(have) > 10L) paste0(" and ", length(have) - 10L, " more"),
        ".",
        call. = FALSE
      )
    }
    return(.dea_num(data[, arg, drop = FALSE], what))
  }
  if (is.data.frame(arg)) {
    return(.dea_num(arg, what))
  }
  if (is.vector(arg) && is.numeric(arg)) {
    return(.dea_num(
      matrix(arg, ncol = 1L, dimnames = list(names(arg), what)),
      what
    ))
  }
  if (is.matrix(arg)) {
    return(.dea_num(arg, what))
  }
  stop("`", what, "` must be a matrix, data frame, numeric vector, or -- with ",
    "`data` -- column names or a one-sided formula.",
    call. = FALSE
  )
}

.dea_num <- function(m, what) {
  .dea_refuse_logical(m, what)
  # A data frame is converted column by column. as.matrix() on one with a
  # factor or character column makes the whole matrix character, formatting
  # the numeric columns to 7 significant digits on the way -- 2.123456789
  # became 2.123457 -- and a factor of codes became its labels.
  if (is.data.frame(m)) {
    .dea_refuse_nonnumeric(m, what)
    # Row names kept exactly as as.matrix() keeps them: DMU names when the
    # data frame has real ones, none when they are the automatic 1..n.
    rn <- if (.row_names_info(m) > 0L) row.names(m) else NULL
    m <- matrix(as.double(unlist(m, use.names = FALSE)), nrow(m), ncol(m),
      dimnames = list(rn, names(m))
    )
  } else if (!is.numeric(m) && !is.logical(m)) {
    stop("`", what, "` is ", typeof(m), ", not numeric. Inputs and outputs ",
      "must be numbers.",
      call. = FALSE
    )
  }
  storage.mode(m) <- "double"
  if (!is.numeric(m) || any(!is.finite(m))) {
    stop("`", what, "` contains missing or non-finite values. DEA has no ",
      "missing-data theory: drop or impute those rows before calling.",
      call. = FALSE
    )
  }
  # A zero-column matrix (df[, character(0)], or x[, 0]) used to fail below
  # with R's own "length of 'dimnames' [2] not equal to array extent".
  if (!ncol(m)) {
    stop("`", what, "` has no columns. Give at least one variable.",
      call. = FALSE
    )
  }
  if (is.null(colnames(m))) {
    colnames(m) <- paste0(what, seq_len(ncol(m)))
  }
  m
}

# A TRUE/FALSE column is not a quantity. It used to be read as 0/1, which
# puts an indicator -- urban, public, treated -- on the same footing as
# staff-hours, and a DMU with FALSE then had a zero input or output, which
# changes who is efficient. A factor or character column was already
# refused; a logical one is the same mistake, so it is refused the same way
# (decided 2026-12-21, #8). Not for `z`, the regressors of dea_reg(), where
# an indicator is exactly what a dummy variable is.
.dea_refuse_logical <- function(m, what) {
  if (identical(what, "z")) {
    return(invisible(TRUE))
  }
  bad <- if (is.data.frame(m)) {
    names(m)[vapply(m, is.logical, logical(1))]
  } else if (is.logical(m)) {
    (colnames(m) %||% paste0(what, seq_len(NCOL(m))))
  } else {
    character(0)
  }
  if (!length(bad)) {
    return(invisible(TRUE))
  }
  stop("`", what, "` has logical (TRUE/FALSE) column(s): ",
    paste(utils::head(bad, 5), collapse = ", "),
    if (length(bad) > 5) paste0(" and ", length(bad) - 5, " more") else "",
    ". DEA inputs and outputs are quantities, and an indicator is not one. ",
    "If the column marks a group of DMUs, use dea_categorical() or leave it ",
    "out; if it really holds amounts of 0 and 1, convert it with ",
    "as.numeric().",
    call. = FALSE
  )
}

# Every column must be a number. A factor, a character column or a date is
# refused by name rather than coerced: coercion either fails later with a
# message about missing values, or succeeds and gives the wrong data.
.dea_refuse_nonnumeric <- function(df, what) {
  ok <- vapply(
    df, function(v) {
      (is.numeric(v) || is.logical(v)) &&
        !is.factor(v) && !inherits(v, c("Date", "POSIXt", "difftime"))
    },
    logical(1)
  )
  if (!all(ok)) {
    bad <- names(df)[!ok]
    stop("`", what, "` has non-numeric column(s): ",
      paste(bad, collapse = ", "), " (",
      paste(vapply(df[!ok], function(v) class(v)[1L], ""), collapse = ", "),
      "). ",
      if (identical(what, "z")) {
        "Pass `z` as a one-sided formula to enter a factor as dummy variables."
      } else {
        paste0(
          "Inputs and outputs must be numbers; a factor or character ",
          "column is not turned into codes or dummy variables. Convert ",
          "it explicitly or leave it out."
        )
      },
      call. = FALSE
    )
  }
  invisible(TRUE)
}

# Shared validation for every entry point.  `require_positive` is model
# specific: radial DEA tolerates zeros, the slacks-based measure divides by
# the DMU's own levels and does not.
# The shape half of .dea_check(), for the entry points that allow data of
# either sign and so skip the rest.
.dea_check_rows <- function(X, Y, xname = "x", yname = "y") {
  if (nrow(X) != nrow(Y)) {
    stop("`", xname, "` and `", yname, "` describe different numbers of DMUs (",
      nrow(X), " vs ", nrow(Y), ").",
      call. = FALSE
    )
  }
  if (nrow(X) < 1L) {
    stop("No DMUs supplied: `", xname, "` and `", yname, "` have no rows.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

.dea_check <- function(X, Y, require_positive = FALSE, model = "dea",
                       xname = "x", yname = "y") {
  model <- if (is.null(model)) "dea" else model
  if (nrow(X) != nrow(Y)) {
    stop("`", xname, "` and `", yname, "` describe different numbers of DMUs (",
      nrow(X), " vs ", nrow(Y), ").",
      call. = FALSE
    )
  }
  n <- nrow(X)
  if (n < 1L) {
    stop("No DMUs supplied: `", xname, "` and `", yname, "` have no rows.",
      call. = FALSE
    )
  }
  if (any(X < 0) || any(Y < 0)) {
    stop("Negative values in `", xname, "` or `", yname,
      "`. The radial and slacks-based models ",
      "assume a non-negative technology; use dea_ddf(), whose translation ",
      "property handles data of either sign. Under rts = \"vrs\", dea() ",
      "also accepts negative outputs in input orientation and negative ",
      "inputs in output orientation, and dea_add() negative values of ",
      "either, because the scores there do not change when a variable is ",
      "shifted.",
      call. = FALSE
    )
  }
  if (require_positive && (any(X <= 0) || any(Y <= 0))) {
    stop(model, "() divides by each DMU's own inputs and outputs, so every ",
      "value must be strictly positive. Found ", sum(X <= 0), " zero input ",
      "and ", sum(Y <= 0), " zero output entries. Use dea() (radial ",
      "efficiency tolerates zeros) or dea_ddf() with an explicit direction.",
      call. = FALSE
    )
  }
  if (any(rowSums(Y) <= 0)) {
    # Named as the fit will label them, as the no-input refusal below is;
    # this one gave row numbers even when the DMUs had names.
    bad <- .dea_dmu_names(X, Y)[rowSums(Y) <= 0]
    stop("DMU(s) ", paste(utils::head(bad, 5), collapse = ", "),
      if (length(bad) > 5) ", ..." else "",
      " produce no output at all (every output is 0). Such a DMU has no ",
      "well-defined output efficiency and distorts the input-oriented ",
      "frontier; drop it, or check whether missing values were coded as 0.",
      call. = FALSE
    )
  }
  # The mirror image of the rule above, and it was missing until 1.1.0. A
  # reference DMU that uses no input at all produces output from nothing. Any
  # multiple of it is feasible under crs and ndrs, so it dominates every other
  # DMU and the input-oriented sweep returned theta = 0 for all of them, with
  # a warning that said "reported as NA" over scores that were 0; under vrs
  # its own theta multiplies nothing and came back 0 with status 0, silently.
  # dea_cost() returned NaN and dea_wr() and dea_cross() stopped with
  # lpSolveAPI's "Model has not been optimized". One rule here stops all of
  # them before any program is built. Applied to the REFERENCE set only: an
  # evaluated DMU with no input, scored against an external reference, is
  # outside the technology rather than a hole in it, and dea_cross() reports
  # it as an NA appraisal with a warning by design (test-cross.R).
  if (any(rowSums(X) <= 0)) {
    # Named as the fit will label them (row names, else row numbers), as
    # dea_nd()'s refusal does. No `what`, so no second warning about names.
    bad <- .dea_dmu_names(X, Y)[rowSums(X) <= 0]
    stop("DMU(s) ", paste(utils::head(bad, 5), collapse = ", "),
      if (length(bad) > 5) ", ..." else "",
      " use no input at all (every input is 0). Output from no input makes ",
      "the constant-",
      "returns frontier unbounded, and such a DMU has no well-defined input ",
      "efficiency; drop it, or check whether missing values were coded as 0.",
      call. = FALSE
    )
  }
  # Not an error -- DEA is defined for any n -- but with few DMUs relative to
  # the number of dimensions almost everything is efficient by construction
  # and the scores carry no information.  The rule of thumb is n >= 3(p+q).
  d <- ncol(X) + ncol(Y)
  if (n < 3 * d) {
    warning("Only ", .dea_count(n, "DMU"), " for ",
      .dea_count(ncol(X), "input"),
      " and ", .dea_count(ncol(Y), "output"), ". With n < 3(p+q) = ", 3 * d,
      " most DMUs are efficient ",
      "by dimension alone, not by performance -- see ?dea, 'the curse ",
      "of dimensionality'.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

# Column scaling.  Radial efficiency, the SBM and a proportional-direction DDF
# are all invariant to the units of each input and output, so rescaling every
# column to mean one leaves the answer alone and leaves the LP far better
# conditioned.  Slacks and peers are mapped back to the original units on the
# way out.  A DDF with a FIXED direction is NOT units invariant, so its
# direction is scaled by the same factors -- which restores invariance rather
# than breaking it.
# Zero the slacks below TOL_SLACK of their column's size. S is in the
# solver's units, so each column's cut is TOL_SLACK times the reference
# column's mean absolute value, divided by the factor .dea_scale() divided
# that column by. With scaling on the two are the same number and the cut is
# TOL_SLACK, as it always was. With scaling off the solver's units are the
# caller's, and a fixed 1e-8 there made `efficient` depend on the data's units:
# a slack of 3e-8 in a column of size 1e5 turned a DMU on the frontier
# inefficient.
.dea_zero_slack <- function(S, ref, s) {
  m <- colMeans(abs(ref))
  m[!is.finite(m) | m <= 0] <- 1
  tol <- .DEA_CONSTANTS$TOL_SLACK * m / s
  S[!is.na(S) & abs(S) < rep(tol, each = nrow(S))] <- 0
  S
}

.dea_scale <- function(X, Y, on = TRUE) {
  if (!on) {
    return(list(X = X, Y = Y, sx = rep(1, ncol(X)), sy = rep(1, ncol(Y))))
  }
  sx <- colMeans(X)
  sy <- colMeans(Y)
  sx[!is.finite(sx) | sx <= 0] <- 1
  sy[!is.finite(sy) | sy <= 0] <- 1
  list(X = sweep(X, 2L, sx, "/"), Y = sweep(Y, 2L, sy, "/"), sx = sx, sy = sy)
}

.dea_dmu_names <- function(X, Y, what = NULL) {
  nm <- rownames(X) %||% rownames(Y)
  if (is.null(nm)) {
    return(as.character(seq_len(nrow(X))))
  }
  if (!is.null(what)) .dea_warn_dup_names(nm, what)
  nm
}

# Every table a fit returns (scores, peers, lambdas, slacks, targets) labels
# units by name, so two units with one name cannot be told apart in them.
# The fit itself is unaffected, so this warns rather than stops.
.dea_warn_dup_names <- function(nm, what) {
  dup <- unique(nm[duplicated(nm)])
  if (!length(dup)) {
    return(invisible(NULL))
  }
  shown <- utils::head(dup, 3L)
  more <- if (length(dup) > 3L) {
    paste0(
      " and ", length(dup) - 3L,
      " more"
    )
  } else {
    ""
  }
  warning(warningCondition(paste0(
    "Unit names repeat in `", what, "`: ",
    paste0("\"", shown, "\"", collapse = ", "), more,
    ". Results label units by name, so units that share a name cannot ",
    "be told apart in the scores, peers or lambdas. Give each unit its ",
    "own name, for example with make.unique()."
  ), class = "dea_dup_names"))
  invisible(NULL)
}

# For a refit on data the caller has already checked (and warned about).
.dea_quiet_dup_names <- function(expr) {
  withCallingHandlers(expr, dea_dup_names = function(w) {
    invokeRestart("muffleWarning")
  })
}


# The evaluated set faces a weaker standard than the reference set: it does
# not span anything, so the dimensionality rule of thumb does not apply to it
# and a single evaluated DMU is perfectly well defined.
.dea_check_eval <- function(X, Y, require_positive = FALSE, model = "dea") {
  if (any(X < 0) || any(Y < 0)) {
    stop("Negative values in the evaluated `x`/`y`. Use dea_ddf(), whose ",
      "translation property handles data of either sign.",
      call. = FALSE
    )
  }
  if (require_positive && (any(X <= 0) || any(Y <= 0))) {
    stop(model, "() divides by each evaluated DMU's own inputs and outputs, ",
      "so every value must be strictly positive. Found ", sum(X <= 0),
      " zero input and ", sum(Y <= 0), " zero output entries. Use dea() ",
      "(radial efficiency tolerates zeros) or dea_ddf() with an explicit ",
      "direction.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

# ---------------------------------------------------------------------------
# Case-insensitive match.arg, so that rts = "VRS" and rts = "vrs" are the same
# choice. Applied work writes these acronyms in capitals and it is not worth
# an error.
#
# Aliases for the two one-sided technologies: Benchmarking writes
# sum(lambda) <= 1 as "drs" and sum(lambda) >= 1 as "irs". This package writes
# them as "nirs"/"ndrs" because those name the RESTRICTION rather than the
# conclusion -- a DMU evaluated against a non-increasing technology has not
# thereby been found to have decreasing returns. Both spellings are accepted
# so that switching packages does not silently change the model.
# ---------------------------------------------------------------------------
.RTS_ALIAS <- c(drs = "nirs", irs = "ndrs", nirts = "nirs", ndrts = "ndrs")

.match_arg_ci <- function(arg, choices, what) {
  if (missing(arg) || is.null(arg)) {
    return(choices[1L])
  }
  if (length(arg) > 1L) {
    if (identical(as.character(arg), as.character(choices))) {
      return(choices[1L])
    }
    stop("`", what, "` must be a single value; got ", length(arg), ".",
      call. = FALSE
    )
  }
  a <- tolower(as.character(arg))
  # "h0" names a technology too -- dea_rts_test(h0 = "drs") must mean the
  # same restriction as rts = "drs" and not an unrecognised choice.
  if (what %in% c("rts", "h0") && a %in% names(.RTS_ALIAS)) a <- .RTS_ALIAS[[a]]
  hit <- match(a, tolower(choices))
  if (is.na(hit)) {
    stop("`", what, "` must be one of ",
      paste0("\"", choices, "\"", collapse = ", "),
      "; got \"", arg, "\".", .dea_value_hint(arg, choices, what),
      call. = FALSE
    )
  }
  choices[hit]
}

# Report unsolved DMUs, distinguishing the two causes. lpSolve returns 2 for
# an infeasible program and 5 for a numerical failure, and they call for
# opposite responses: infeasibility is a statement about the data, numerical
# failure is a statement about the conditioning of the program.
# The multiplier (dual) sweep's own reporter. Separate from
# .dea_report_unsolved() because the dual's failure modes do not mean what the
# envelopment program's mean, and reusing that wording would say the wrong
# thing: there is no "combination of reference DMUs" at issue here, and an
# UNBOUNDED dual is the documented super-efficiency result rather than a
# fault.
#
# `env_status` is passed so that the documented case can be recognised rather
# than assumed. Under super-efficiency the envelopment program can be
# genuinely INFEASIBLE (status 2) -- removing a DMU from its own reference set
# can leave nothing that dominates it -- and its score is NA for that reason.
# The dual of that program has no bounded optimum, so it does not solve
# either, and warning about it would be noise about an answer the user has
# already been given.
#
# The solver does not name that case consistently: it reports the unbounded
# dual as 3 for some DMUs and as 5 for others, and repeated rebuilds do not
# move it (measured: one DMU gave 5 on five successive fresh objects, with
# its envelopment program infeasible every time). So the mask is on the
# PAIRING -- any dual failure whose envelopment program was infeasible --
# rather than on the status code, which would be reading meaning into a label
# the solver does not use consistently.
#
# The pairing is checked rather than assumed: a dual that fails where the
# envelopment program SOLVED is a real inconsistency, and is still reported.
.dea_report_mult_unsolved <- function(status, env_status, n, super) {
  bad <- !status %in% c(0L, 1L)
  if (super) bad <- bad & env_status != 2L
  if (!any(bad)) {
    return(invisible(NULL))
  }
  warning(sum(bad), " of ", n, " DMU(s) returned NA MULTIPLIERS: the dual ",
    "program did not solve (lpSolve status ",
    paste(sort(unique(status[bad])), collapse = "/"),
    "). The efficiency scores are unaffected -- they come from the ",
    "envelopment program, which has its own `status`. This one is in ",
    "`mult_status`. A dual reported infeasible where the envelopment ",
    "program solved contradicts strong duality and means the program ",
    "could not be solved reliably at these magnitudes; rescale the ",
    "columns.",
    call. = FALSE
  )
  invisible(NULL)
}

.dea_report_unsolved <- function(status, n, self_ref, model,
                                 requires = paste0(
                                   "some convex combination of the reference ",
                                   "DMUs"
                                 )) {
  n_inf <- sum(status == 2L)
  n_unb <- sum(status == 3L)
  n_num <- sum(!status %in% c(0L, 1L, 2L, 3L))
  if (n_inf > 0L) {
    # The radial score scales one side of the point, so its program needs
    # dominance only on the other side. The wording for the additive-type
    # programs, which hold both sides fixed, said "every input and every
    # output" and then "dea() has no such restriction" -- in dea()'s own
    # warning.
    radial <- identical(model, "dea")
    warning(n_inf, " of ", n, " DMU(s) gave an INFEASIBLE program and are ",
      "reported as NA. ", model, " needs ", requires,
      if (radial) {
        paste0(
          " to match the evaluated point on the side the score ",
          "does not scale: at least its outputs in input ",
          "orientation, at most its inputs in output orientation"
        )
      } else {
        paste0(
          " to weakly dominate the evaluated point in every input and every ",
          "output"
        )
      },
      "; a point outside the estimated technology has none. ",
      if (!self_ref && radial) {
        paste0(
          "That can happen when scoring against an external `xref`/`yref` ",
          "under variable or one-sided returns, whose frontier stops at the ",
          "reference DMUs."
        )
      } else if (!self_ref) {
        paste0(
          "That is expected when scoring against an external `xref`/`yref`; ",
          "dea() has no such restriction."
        )
      } else {
        "On a self-referenced fit this is unusual -- check `status`."
      },
      call. = FALSE
    )
  }
  # Status 3 is lpSolve's UNBOUNDED, a statement about the data rather than
  # a conditioning problem. It used to be reported as a numerical failure,
  # which sent the user to rescale columns: the usual cause is an evaluated
  # DMU with zero in every output, scored output-oriented against an external
  # reference set, whose outputs can be scaled up without limit.
  if (n_unb > 0L) {
    warning(n_unb, " of ", n, " DMU(s) gave an UNBOUNDED program (lpSolve ",
      "status 3) and are reported as NA. The score can grow without ",
      "limit; the usual cause is an evaluated DMU with zero in every ",
      "output, scored output-oriented, so no expansion of its outputs ",
      "ever reaches the frontier.",
      call. = FALSE
    )
  }
  if (n_num > 0L) {
    warning(n_num, " of ", n, " DMU(s) FAILED NUMERICALLY (lpSolve status ",
      paste(sort(unique(status[!status %in% c(0L, 1L, 2L, 3L)])),
        collapse = "/"
      ),
      ") and are reported as NA. This is a conditioning problem, not a ",
      "statement about the data: it means the linear program could not ",
      "be solved reliably at these magnitudes. Rescale the columns, or ",
      "use a measure that normalizes them.",
      call. = FALSE
    )
  }
  invisible(NULL)
}

# Line up a per-variable argument (prices, a direction) with the variables by
# its names, when it has them. Positional order was once the only reading, and
# names were overwritten afterwards, so c(capital = 5, labor = 1) against
# inputs (labor, capital) silently priced labor at 5. Names that are a
# permutation of the variables are honoured; names that match only some of
# them are refused; names unrelated to the variables (or none) leave the
# positional reading alone, which is what the documentation promises.
#
# A BLANK NAME IS NO NAME. cbind() names the columns of an unnamed matrix "",
# so cbind(matrix(0, n, 2), Y, -B) -- a direction with inputs held fixed, as a
# ChatGPT answer in the AI-assistant evaluation built it -- is named
# ("", "", y1, y2, b). Every name it does have is in its own variable's
# position. 1.0.0 read it positionally and gave the intended answer; 1.1.0
# refused it as a partial match. Such a matrix is read positionally again.
# Blank names with a non-blank one out of place are still refused: there the
# caller's order and their names disagree, and neither can be trusted.
.align_by_name <- function(M, varnames, what, label) {
  nm <- colnames(M)
  if (is.null(nm) || is.null(varnames) || anyDuplicated(varnames)) {
    return(M)
  }
  if (setequal(nm, varnames) && !anyDuplicated(nm)) {
    return(M[, match(varnames, nm), drop = FALSE])
  }
  named <- !is.na(nm) & nzchar(nm)
  if (!all(named) && length(nm) == length(varnames) &&
    all(nm[named] == varnames[named])) {
    return(M)
  }
  if (length(intersect(nm, varnames))) {
    stop("`", what, "` is named, but its names (", paste(nm, collapse = ", "),
      ") do not match the ", label, " (", paste(varnames, collapse = ", "),
      ") one to one. Name every entry after its variable, or pass them ",
      "unnamed in the variables' order.",
      call. = FALSE
    )
  }
  # Fully named, and no name in common: still read by position, as 1.1.0
  # did, but no longer in silence. Names that share nothing with the
  # variables' usually mean a different data source or a renamed column, and
  # position is then only a guess at the pairing (decided 2026-12-21, #8).
  # Only for a reference set: a price or direction matrix is routinely named
  # after the prices (w1, p1), not the quantities. And not when either side's
  # names are the ones this package made up for an unnamed matrix (x1, x2 or
  # xref1, xref2; a vector's single column is named after the argument
  # itself), which say nothing about the pairing.
  made_up <- function(v, stem) {
    identical(
      v, paste0(stem, seq_along(v))
    ) || identical(v, stem)
  }
  if (what %in% c(
    "xref",
    "yref"
  ) && all(named) && length(nm) == length(varnames) &&
    !made_up(varnames, sub("ref$", "", what)) && !made_up(nm, what)) {
    warning("`", what, "` has names (",
      paste(utils::head(nm, 5), collapse = ", "),
      if (length(nm) > 5) ", ..." else "", ") that match none of the ",
      label, " (", paste(utils::head(varnames, 5), collapse = ", "),
      if (length(varnames) > 5) ", ..." else "", "), so it is read by ",
      "position. If that pairing is right, unname it with ",
      "unname() to say so; if not, rename its columns after the ",
      "variables.",
      call. = FALSE
    )
  }
  M
}

# Refuse a fit whose model the procedure would silently re-specify.
#
# dea_nd(), dea_wr() and dea_categorical() return class "dea" with model
# "radial", so they passed the model check of every procedure that resamples
# or re-solves a fit. But those procedures re-solve with the plain radial
# program, which drops the non-discretionary marks, the weight restrictions or
# the category nesting: the ladder of a dea_nd() fit started at its own score
# and jumped on rung 1 to the UNRESTRICTED score, and dea_boot() bias-corrected
# a dea_nd() score against a plain-DEA pseudo-frontier. Called after the model
# check, before the self-reference check, so a categorical fit -- whose
# self_ref is FALSE -- is told the real reason instead of being sent to drop
# an `xref` it never had.
.dea_require_plain_radial <- function(object, fn) {
  # A fit on translated data (dea() with negative values in the variables it
  # holds fixed) stores the original data; a procedure that re-solves from
  # object$x and object$y would solve on untranslated data, so it is refused
  # until each procedure translates for itself.
  if (isTRUE(object$translated)) {
    stop(fn, "() does not yet support a fit whose ",
      if (identical(object$orientation, "in")) "outputs" else "inputs",
      " include negative values (translated under rts = \"",
      object$rts, "\"). Shift that variable to positive values yourself ",
      "-- the scores will not change -- and refit.",
      call. = FALSE
    )
  }
  kind <- if (inherits(object, "dea_nd")) {
    "dea_nd"
  } else if (inherits(
    object, "dea_wr"
  )) {
    "dea_wr"
  } else if (inherits(
    object, "dea_categorical"
  )) {
    "dea_categorical"
  } else {
    NULL
  }
  if (is.null(kind)) {
    return(invisible(NULL))
  }
  what <- switch(kind,
    dea_nd = "non-discretionary variables",
    dea_wr = "weight restrictions",
    dea_categorical = "categorical reference sets"
  )
  stop(fn, "() supports fits from dea() only; this is a ", kind, "() fit. ",
    "It would re-solve the model as plain radial DEA, dropping the ", what,
    ", and report numbers for a different model than the one fitted.",
    call. = FALSE
  )
}

# "1 input", "2 inputs": a count with its noun, singular when it is one.
.dea_count <- function(k, noun) paste0(k, " ", noun, if (k == 1L) "" else "s")

# Each named argument must be a single TRUE or FALSE. Without this check a
# string, NA or a vector reached the first `if ()` or `&&` that read the flag
# and failed with base R's wording ("argument is not interpretable as
# logical", "invalid 'x' type in 'x && y'"), which never named the argument.
# A single 0 or 1 is let through, because `if ()` always accepted it and
# callers may pass one.
.dea_check_flags <- function(...) {
  flags <- list(...)
  for (nm in names(flags)) {
    v <- flags[[nm]]
    ok <- length(v) == 1L && !is.na(v) &&
      (is.logical(v) || (is.numeric(v) && v %in% c(0, 1)))
    if (!ok) {
      stop("`", nm, "` must be TRUE or FALSE; got ",
        if (is.null(v)) "NULL" else paste(deparse(v), collapse = " "), ".",
        call. = FALSE
      )
    }
  }
  invisible(NULL)
}
