# Arguments that other R DEA packages (Benchmarking, rDEA, deaR) use, and what
# this package calls them. The entry points take `...` only to catch these:
# R's own "unused argument (RTS = ...)" does not say what to write instead.
# Modelled on sfa's R/foreign_args.R.

# A technology as another package spells it, as this package's `rts`; NA if
# there is no equivalent. "drs"/"irs" are also accepted by .match_arg_ci().
.DEA_RTS_SPELLINGS <- c(
  vrs = "vrs", variable = "vrs", bcc = "vrs", v = "vrs",
  crs = "crs", constant = "crs", ccr = "crs", c = "crs",
  drs = "nirs", nirs = "nirs", nonincreasing = "nirs", decreasing = "nirs",
  irs = "ndrs", ndrs = "ndrs", nondecreasing = "ndrs", increasing = "ndrs",
  fdh = "fdh"
)
.DEA_ORIENT_SPELLINGS <- c(
  `in` = "in", input = "in", io = "in", i = "in", `1` = "in",
  out = "out", output = "out", oo = "out", o = "out", `2` = "out"
)

.dea_norm <- function(v) gsub("[^a-z0-9]", "", tolower(as.character(v)))
.dea_spelling <- function(v, table) {
  if (is.null(v) || length(v) != 1L || is.na(v)) {
    return(NA_character_)
  }
  k <- .dea_norm(v)
  if (k %in% names(table)) unname(table[[k]]) else NA_character_
}

.dea_rts_advice <- function(v, fun, has) {
  r <- .dea_spelling(v, .DEA_RTS_SPELLINGS)
  if (!has("rts")) {
    if (fun == "dea_rts") {
      return("dea_rts() fits every technology itself; remove it.")
    }
    return(sprintf("%s() takes no returns-to-scale argument; remove it.", fun))
  }
  allowed <- eval(formals(get(fun, envir = asNamespace("DEA")))$rts)
  choices <- paste0("\"", allowed, "\"", collapse = ", ")
  if (is.na(r)) {
    return(sprintf("In DEA write rts = one of %s; see ?%s.", choices, fun))
  }
  if (r %in% allowed) {
    return(sprintf("In DEA write rts = \"%s\".", r))
  }
  # A translation that names a technology the function then refuses sends the
  # user from one error to another, so say here why it is not offered.
  if (fun == "dea_profit" && r %in% c("crs", "ndrs")) {
    return(sprintf(paste0(
      "dea_profit() does not offer rts = \"%s\": maximum profit over a cone ",
      "is unbounded as soon as one reference DMU is profitable. Write rts = ",
      "\"vrs\" or \"nirs\"."
    ), r))
  }
  sprintf(
    "%s() does not offer rts = \"%s\"; write rts = one of %s.",
    fun, r, choices
  )
}

.dea_orient_advice <- function(v, fun, has) {
  o <- .dea_spelling(v, .DEA_ORIENT_SPELLINGS)
  graph <- is.character(v) && length(v) == 1L && identical(
    .dea_norm(v),
    "graph"
  )
  if (graph) {
    return(.dea_graph_advice(fun))
  }
  both <- is.character(v) && length(v) == 1L && .dea_norm(v) %in% c(
    "inout",
    "3", "dir"
  )
  if (both) {
    return(paste0(
      "A simultaneous input-output direction is the directional distance ",
      "function: dea_ddf(x, y, direction = \"both\")."
    ))
  }
  if (has("orientation")) {
    if (is.na(o)) {
      return("In DEA write orientation = \"in\" or \"out\".")
    }
    return(sprintf("In DEA write orientation = \"%s\".", o))
  }
  if (fun == "dea_ddf") {
    return("dea_ddf() sets it through direction = \"in\", \"out\" or \"both\".")
  }
  sprintf("%s() has no orientation; remove it.", fun)
}

# Benchmarking's ORIENTATION = "graph" is the hyperbolic graph measure, not a
# directional distance: point there, under every technology.
.dea_graph_advice <- function(fun) {
  if (identical(fun, "dea_hyperbolic")) {
    return("dea_hyperbolic() is the graph measure already; remove it.")
  }
  paste0(
    "Benchmarking's graph orientation is the hyperbolic measure, ",
    "dea_hyperbolic(x, y, rts = ...), under any returns to scale. A ",
    "simultaneous input-output direction is dea_ddf(x, y, ",
    "direction = \"both\")."
  )
}

.dea_rename <- function(to, fun, has, where) {
  if (has(to)) {
    sprintf("In DEA write %s =", to)
  } else {
    sprintf("%s() has no such argument; %s", fun, where)
  }
}

# One advice string per foreign argument. `v` is the argument's value, or NULL
# when it could not be evaluated; `fun` the entry point; `has` whether that
# entry point has a given argument.
.DEA_FOREIGN_ARGS <- list(
  # R matches argument names case-sensitively, so Benchmarking's and rDEA's
  # X = and Y = land in `...` rather than in x and y. Untranslated, they were
  # the one part of a Benchmarking-style call left as a bare "unused
  # arguments (X = X, Y = Y)": the AI-assistant evaluation's Gemini run wrote
  # exactly dea(X = X, Y = Y, RTS = "vrs", ORIENTATION = "out").
  X = list(pkg = "Benchmarking or rDEA", f = function(v, fun, has) {
    .dea_rename("x", fun, has, "inputs go to x =.")
  }),
  Y = list(pkg = "Benchmarking or rDEA", f = function(v, fun, has) {
    .dea_rename("y", fun, has, "outputs go to y =.")
  }),
  RTS = list(pkg = "Benchmarking or rDEA", f = .dea_rts_advice),
  ORIENTATION = list(pkg = "Benchmarking", f = .dea_orient_advice),
  model = list(pkg = "rDEA", f = function(v, fun, has) {
    if (identical(.dea_norm(v), "costmin")) {
      return("Cost efficiency is dea_cost(x, y, w = ).")
    }
    .dea_orient_advice(v, fun, has)
  }),
  SLACK = list(pkg = "Benchmarking", f = function(v, fun, has) {
    if (has("slack")) {
      "In DEA write slack = (TRUE by default)."
    } else {
      "Remove it; slacks(fit) returns the slacks where the model has them."
    }
  }),
  maxslack = list(pkg = "deaR", f = function(v, fun, has) {
    if (has("slack")) {
      "In DEA write slack = (TRUE by default)."
    } else {
      "Remove it; slacks(fit) returns the slacks where the model has them."
    }
  }),
  DUAL = list(pkg = "Benchmarking", f = function(v, fun, has) {
    if (fun == "dea") {
      paste0(
        "In DEA write multipliers = TRUE; multipliers(fit) then returns one ",
        "matrix with columns v_<input>, u_<output> and u0."
      )
    } else {
      "The weights come from dea(..., multipliers = TRUE) and multipliers(fit)."
    }
  }),
  compute_multiplier = list(pkg = "deaR", f = function(v, fun, has) {
    if (fun == "dea") {
      paste0(
        "In DEA write multipliers = TRUE; multipliers(fit) then returns one ",
        "matrix with columns v_<input>, u_<output> and u0."
      )
    } else {
      "The weights come from dea(..., multipliers = TRUE) and multipliers(fit)."
    }
  }),
  DIRECT = list(pkg = "Benchmarking", f = function(v, fun, has) {
    .dea_rename(
      "direction", fun, has,
      "the directional model is dea_ddf(x, y, direction = )."
    )
  }),
  XREF = list(pkg = "Benchmarking", f = function(v, fun, has) {
    .dea_rename("xref", fun, has, "see ?dea for xref =.")
  }),
  YREF = list(pkg = "Benchmarking", f = function(v, fun, has) {
    .dea_rename("yref", fun, has, "see ?dea for yref =.")
  }),
  FRONT.IDX = list(pkg = "Benchmarking", f = function(v, fun, has) {
    paste0(
      "In DEA pass the frontier units themselves: xref = x[idx, ], yref = ",
      "y[idx, ]."
    )
  }),
  dmu_ref = list(pkg = "deaR", f = function(v, fun, has) {
    paste0(
      "In DEA pass the reference units themselves: xref = x[idx, ], yref = ",
      "y[idx, ]."
    )
  }),
  dmu_eval = list(pkg = "deaR", f = function(v, fun, has) {
    paste0(
      "In DEA pass only the units to score as x and y, and the full sample as ",
      "xref =, yref =."
    )
  }),
  # Benchmarking::malmquist(X, Y, ID, TIME): the panel's unit and period.
  ID = list(pkg = "Benchmarking", f = function(v, fun, has) {
    .dea_rename(
      "id", fun, has,
      paste0(
        "a panel's unit identifier goes to dea_malmquist(id = ) or ",
        "dea_window(id = )."
      )
    )
  }),
  TIME = list(pkg = "Benchmarking", f = function(v, fun, has) {
    .dea_rename(
      "period", fun, has,
      paste0(
        "a panel's time period goes to dea_malmquist(period = ) or ",
        "dea_window(period = )."
      )
    )
  }),
  TRANSPOSE = list(pkg = "Benchmarking", f = function(v, fun, has) {
    paste0(
      "DEA takes one row per DMU and one column per variable; transpose with ",
      "t() first if needed."
    )
  }),
  W = list(pkg = "Benchmarking or rDEA", f = function(v, fun, has) {
    .dea_rename("w", fun, has, "input prices go to dea_cost(x, y, w = ).")
  }),
  P = list(pkg = "Benchmarking", f = function(v, fun, has) {
    .dea_rename("r", fun, has, "output prices go to dea_revenue(x, y, r = ).")
  }),
  NREP = list(pkg = "Benchmarking", f = function(v, fun, has) {
    "Bootstrap a fitted model: dea_boot(fit, B = )."
  }),
  dmus = list(pkg = "deaR", f = function(v, fun, has) {
    paste0(
      "DEA takes the columns directly, with no make_deadata() step: x = ~ x1 ",
      "+ x2, y = ~ y1 + y2, data = ."
    )
  }),
  inputs = list(pkg = "deaR", f = function(v, fun, has) {
    paste0(
      "DEA takes the columns directly: x = ~ x1 + x2 (or column names), with ",
      "data = ."
    )
  }),
  outputs = list(pkg = "deaR", f = function(v, fun, has) {
    paste0(
      "DEA takes the columns directly: y = ~ y1 + y2 (or column names), with ",
      "data = ."
    )
  })
)

# Tuning arguments with no counterpart here.
.DEA_FOREIGN_NOEQUIV <- list(
  Benchmarking = c("LP", "CONTROL", "LPK", "param", "FAST"),
  deaR = c(
    "L", "U", "weight_slack_i", "weight_slack_o", "vtrans_i", "vtrans_o",
    "compute_target", "returnlp", "silent_ud", "dir_input", "dir_output"
  )
)

# Called first thing in an entry point as
#   .dea_reject_dots(match.call(expand.dots = FALSE)$..., "dea", parent.frame())
# Errors if `...` holds anything, translating what it recognises.
.dea_reject_dots <- function(dots, fun, env, via = NULL) {
  if (!length(dots)) {
    return(invisible(NULL))
  }
  fmls <- names(formals(get(fun, envir = asNamespace("DEA"))))
  if (!is.null(via)) {
    fmls <- c(
      fmls, names(formals(get(via, envir = asNamespace("DEA"))))
    )
  }
  has <- function(a) a %in% fmls
  nms <- names(dots)
  if (is.null(nms)) nms <- rep("", length(dots))
  show <- function(i) {
    e <- paste(deparse(dots[[i]], width.cutoff = 60L)[1L], collapse = "")
    if (nzchar(nms[i])) paste(nms[i], "=", e) else e
  }
  advice <- character(0)
  unknown <- character(0)
  for (i in seq_along(dots)) {
    nm <- nms[i]
    hit <- if (nzchar(nm)) .DEA_FOREIGN_ARGS[[nm]] else NULL
    noeq <- if (nzchar(nm)) {
      names(Filter(
        function(a) nm %in% a, .DEA_FOREIGN_NOEQUIV
      ))
    } else {
      character(0)
    }
    if (!is.null(hit)) {
      v <- tryCatch(eval(dots[[i]], env), error = function(e) NULL)
      a <- hit$f(v, fun, has)
      # A bare rename ("In DEA write xref =") carries the user's value over.
      if (endsWith(a, " =")) {
        a <- paste0(
          a, " ", paste(deparse(dots[[i]], width.cutoff = 60L)[1L],
            collapse = ""
          ), "."
        )
      }
      advice <- c(
        advice,
        paste0("`", show(i), "` is ", hit$pkg, " syntax. ", a)
      )
    } else if (length(noeq)) {
      advice <- c(
        advice,
        paste0(
          "`", show(i), "` is ", noeq[1L],
          " syntax with no DEA equivalent; remove it."
        )
      )
    } else {
      unknown <- c(unknown, show(i))
    }
  }
  msg <- character(0)
  if (length(advice)) {
    msg <- c(
      paste0(
        fun, "() does not take ",
        if (length(advice) == 1L) "this argument" else "these arguments",
        " from another package:"
      ),
      paste0("  ", advice)
    )
  }
  if (length(unknown)) {
    msg <- c(msg, paste0(
      if (length(advice)) "  ", fun, "(): unused argument",
      if (length(unknown) > 1L) "s", " (", paste(unknown, collapse = ", "), ")"
    ))
  }
  stop(paste(msg, collapse = "\n"), call. = FALSE)
}

# For an entry point whose `...` is passed on to `via` (dea()): reject only the
# arguments another package would use, under the caller's own name, and leave
# the rest for `via`. Without this, dea_undesirable(RTS = "crs") was reported
# as an argument dea() does not take.
.dea_reject_foreign_dots <- function(dots, fun, env, via = "dea") {
  nms <- names(dots)
  if (!length(dots) || is.null(nms)) {
    return(invisible(NULL))
  }
  foreign <- nms %in% c(names(.DEA_FOREIGN_ARGS), unlist(.DEA_FOREIGN_NOEQUIV))
  if (any(foreign)) .dea_reject_dots(dots[foreign], fun, env, via = via)
  invisible(NULL)
}

# A value another package uses for `rts` or `orientation`, as a hint for
# .match_arg_ci()'s error. "" when there is nothing to say.
.dea_value_hint <- function(arg, choices, what) {
  if (!is.character(arg) || length(arg) != 1L) {
    return("")
  }
  if (what == "orientation") {
    if (identical(.dea_norm(arg), "graph")) {
      return(paste0(
        " Benchmarking's graph orientation is the hyperbolic ",
        "measure, dea_hyperbolic(x, y, rts = ...), under any ",
        "returns to scale; a simultaneous input-output direction ",
        "is dea_ddf(x, y, direction = \"both\")."
      ))
    }
    if (.dea_norm(arg) %in% c("inout", "dir")) {
      return(paste0(
        " A simultaneous input-output direction is dea_ddf(x, y, direction = ",
        "\"both\")."
      ))
    }
    o <- .dea_spelling(arg, .DEA_ORIENT_SPELLINGS)
  } else if (what %in% c("rts", "h0")) {
    o <- .dea_spelling(arg, .DEA_RTS_SPELLINGS)
  } else {
    return("")
  }
  if (is.na(o) || !o %in% choices) {
    return("")
  }
  sprintf(" Write %s = \"%s\".", what, o)
}
