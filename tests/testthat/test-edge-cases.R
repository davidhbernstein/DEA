# ---------------------------------------------------------------------------
# test-edge-cases.R -- every exported estimator on data at the edge.
#
# The rule each case is held to: a correct answer, a warning that names the
# problem, or a refusal. Never a silent NA, and never a wrong score. Each case
# carries one of four labels, which say what kind of edge it is:
#
#   boundary          legal data the model is defined on, at the edge of it
#                     (a zero entry, n below 3(p + q), a single DMU)
#   degenerate        legal data that makes the answer trivial or tied
#                     (a constant column, an exact duplicate DMU)
#   out-of-domain     data the model is not defined on (NA, Inf, negative
#                     values, a DMU with no input or no output at all)
#   numerical stress  legal data that is hard for the solver (a column whose
#                     values span six orders of magnitude)
#
# Written for issue #8, item B8. The battery found four holes, fixed in the
# same change and pinned in the last block of this file.
# ---------------------------------------------------------------------------

edge_data <- function(n = 24, seed = 42) {
  set.seed(seed)
  X <- matrix(stats::runif(n * 2, 1, 3), n, 2,
    dimnames = list(NULL, c("x1", "x2"))
  )
  Y <- cbind(
    y1 = (X[, 1] * X[, 2])^0.4 * exp(-stats::rexp(n, 3)),
    y2 = stats::runif(n, 0.5, 1.5)
  )
  list(
    x = X, y = Y, bad = 0.2 + 0.3 * Y[, 1],
    cat = rep(1:3, length.out = n)
  )
}

edge_rows <- function(d, i) {
  d$x <- d$x[i, , drop = FALSE]
  d$y <- d$y[i, , drop = FALSE]
  d$bad <- d$bad[i]
  d$cat <- d$cat[i]
  d
}

# Every cross-sectional estimator, with the range its score must fall in.
# `eff` is theta, phi, rho or beta depending on the model, which is why each
# entry states its own range rather than sharing one. `domain` says which data
# the estimator accepts:
#   "radial"   non-negative data, through .dea_check()
#   "positive" strictly positive data (it divides by every entry, or logs it)
#   "any"      data of either sign: a directional model, which states its own
#              direction and is defined wherever the direction is
# `frontier` is the score of a DMU on the frontier: 1 unless stated (0 for
# the directional distances).
EDGE_EST <- list(
  dea_vrs_in = list(
    fit = function(d) dea(d$x, d$y),
    lo = 0, hi = 1, domain = "radial"
  ),
  dea_crs_out = list(
    fit = function(d) {
      dea(d$x, d$y,
        rts = "crs",
        orientation = "out"
      )
    },
    lo = 1, hi = Inf, domain = "radial"
  ),
  dea_fdh = list(
    fit = function(d) dea(d$x, d$y, rts = "fdh"),
    lo = 0, hi = 1, domain = "radial"
  ),
  dea_sbm = list(
    fit = function(d) dea_sbm(d$x, d$y),
    lo = 0, hi = 1, domain = "positive"
  ),
  dea_ddf = list(
    fit = function(d) dea_ddf(d$x, d$y),
    lo = 0, hi = Inf, domain = "any", frontier = 0
  ),
  dea_add = list(
    fit = function(d) dea_add(d$x, d$y),
    lo = 0, hi = 1, domain = "radial"
  ),
  dea_rts = list(
    fit = function(d) dea_rts(d$x, d$y),
    score = function(f) f$table$vrs,
    lo = 0, hi = 1, domain = "radial"
  ),
  dea_wr = list(
    fit = function(d) {
      dea_wr(d$x, d$y,
        restrictions = wr_ratio("v", 1, 2,
          lower = 0.5,
          upper = 2
        )
      )
    },
    lo = 0, hi = 1, domain = "radial"
  ),
  dea_cone = list(
    fit = function(d) dea_cone(d$x, d$y, A = diag(2)),
    lo = 0, hi = 1, domain = "radial"
  ),
  dea_undesirable = list(
    fit = function(d) {
      dea_undesirable(d$x, d$y,
        bad = d$bad
      )
    },
    lo = 0, hi = 1, domain = "radial"
  ),
  dea_mult = list(
    fit = function(d) dea_mult(d$x, d$y),
    lo = 0, hi = 1, domain = "positive"
  ),
  dea_categorical = list(
    fit = function(d) {
      dea_categorical(d$x, d$y,
        category = d$cat
      )
    },
    lo = 0, hi = 1, domain = "radial"
  ),
  dea_nd = list(
    fit = function(d) dea_nd(d$x, d$y, nd_x = 2),
    lo = 0, hi = 1, domain = "radial"
  ),
  dea_weak = list(
    fit = function(d) dea_weak(d$x, d$y, bad = d$bad),
    lo = 0, hi = 1, domain = "any", frontier = 0
  ),
  dea_cost = list(
    fit = function(d) dea_cost(d$x, d$y, w = c(1, 2)),
    lo = 0, hi = 1, domain = "radial"
  ),
  dea_revenue = list(
    fit = function(d) dea_revenue(d$x, d$y, r = c(1, 2)),
    lo = 0, hi = 1, domain = "radial"
  ),
  dea_profit = list(
    fit = function(d) {
      dea_profit(d$x, d$y,
        w = c(1, 2),
        r = c(1, 2)
      )
    },
    lo = 0, hi = Inf, domain = "any", frontier = 0
  ),
  dea_cross = list(
    fit = function(d) dea_cross(d$x, d$y),
    lo = 0, hi = 1, domain = "radial"
  ),
  dea_orderm = list(
    fit = function(d) {
      set.seed(1)
      dea_orderm(d$x, d$y, m = 10)
    },
    lo = 0, hi = Inf, domain = "radial"
  ),
  dea_orderalpha = list(
    fit = function(d) dea_orderalpha(d$x, d$y),
    lo = 0, hi = 1, domain = "radial"
  )
)

edge_score <- function(e, f) {
  s <- if (is.null(e$score)) f$eff else e$score(f)
  as.numeric(s)
}

# Run one fit and keep what it said: the result or the error, every warning,
# and nothing printed. Messages (dea_nd's note on non-discretionary outputs,
# for one) are not part of the contract here.
edge_run <- function(f) {
  ws <- character(0)
  out <- withCallingHandlers(
    tryCatch(f(), error = function(e) {
      structure(list(msg = conditionMessage(e)),
        class = "edge_error"
      )
    }),
    warning = function(w) {
      ws <<- c(ws, conditionMessage(w))
      invokeRestart("muffleWarning")
    },
    message = function(m) invokeRestart("muffleMessage")
  )
  list(out = out, warnings = ws, error = inherits(out, "edge_error"))
}

# The contract for a fit that did return: every score is a number in the
# model's range. A missing score is allowed only if a warning was raised.
expect_scores_ok <- function(r, e, label) {
  expect_false(r$error, label = paste(label, "returned"))
  if (r$error) {
    return(invisible())
  }
  s <- edge_score(e, r$out)
  if (anyNA(s)) {
    expect_true(length(r$warnings) > 0L,
      label = paste(label, "warns about its NA scores")
    )
  }
  s <- s[!is.na(s)]
  expect_true(all(is.finite(s)), label = paste(label, "scores are finite"))
  tol <- 1e-8
  expect_true(all(s >= e$lo - tol & s <= e$hi + tol),
    label = paste0(label, " scores lie in [", e$lo, ", ", e$hi, "]")
  )
}

# ---------------------------------------------------------------------------
# Out of domain: missing, infinite and negative data.
# ---------------------------------------------------------------------------

test_that(paste0(
  "NA and Inf are refused by every estimator, naming the problem ",
  "[out-of-domain]"
), {
  d0 <- edge_data()
  dna <- d0
  dna$x[1, 1] <- NA
  dinf <- d0
  dinf$y[1, 1] <- Inf
  for (nm in names(EDGE_EST)) {
    e <- EDGE_EST[[nm]]
    r <- edge_run(function() e$fit(dna))
    expect_true(r$error, label = paste(nm, "refuses NA"))
    expect_match(r$out$msg, "missing or non-finite", label = nm)
    r <- edge_run(function() e$fit(dinf))
    expect_true(r$error, label = paste(nm, "refuses Inf"))
    expect_match(r$out$msg, "missing or non-finite", label = nm)
  }
})

test_that(paste0(
  "negative data is refused, or warned about by the directional models ",
  "[out-of-domain]"
), {
  d <- edge_data()
  d$x[1, 1] <- -1
  for (nm in names(EDGE_EST)) {
    e <- EDGE_EST[[nm]]
    r <- edge_run(function() e$fit(d))
    if (identical(nm, "dea_weak")) {
      # Directional, but its technology scales the bads by a common factor,
      # which a negative level breaks; it refuses with its own wording.
      expect_true(r$error, label = nm)
      expect_match(r$out$msg, "Negative values", label = nm)
    } else if (identical(nm, "dea_add")) {
      # The additive model under vrs (its default) is translation invariant
      # in every variable (Ali and Seiford 1990), so a negative input is
      # shifted for the solve and the scores are those of the shifted data.
      expect_scores_ok(r, e, nm)
    } else if (identical(e$domain, "any")) {
      # The translation property makes a directional model defined on data
      # of either sign; the default direction (the DMU's own levels) then
      # points the wrong way along that axis, and that is what it says.
      expect_scores_ok(r, e, nm)
      expect_true(any(grepl("negative entries", r$warnings)), label = nm)
    } else {
      expect_true(r$error, label = paste(nm, "refuses negative data"))
      expect_match(r$out$msg, "Negative values|strictly positive", label = nm)
    }
  }
})

# ---------------------------------------------------------------------------
# Out of domain: a DMU with no input, or no output, at all.
# ---------------------------------------------------------------------------

test_that("a DMU that uses no input at all is refused [out-of-domain]", {
  d <- edge_data()
  d$x[1, ] <- 0
  for (nm in names(EDGE_EST)) {
    e <- EDGE_EST[[nm]]
    r <- edge_run(function() e$fit(d))
    if (identical(e$domain, "any")) {
      # Defined on any data: a free-lunch DMU is a legitimate point of a
      # directional technology and the program is bounded under vrs.
      expect_scores_ok(r, e, nm)
    } else if (identical(e$domain, "positive")) {
      expect_true(r$error, label = nm)
      expect_match(r$out$msg, "strictly positive", label = nm)
    } else {
      expect_true(r$error, label = paste(nm, "refuses a DMU with no input"))
      expect_match(r$out$msg, "DMU\\(s\\) 1 use no input at all", label = nm)
    }
  }
})

test_that("a DMU that produces no output at all is refused [out-of-domain]", {
  d <- edge_data()
  d$y[1, ] <- 0
  for (nm in names(EDGE_EST)) {
    e <- EDGE_EST[[nm]]
    r <- edge_run(function() e$fit(d))
    if (identical(e$domain, "any") || identical(nm, "dea_undesirable")) {
      # dea_undesirable() translates the bad output into a good one, so the
      # DMU it scores does produce something.
      expect_scores_ok(r, e, nm)
    } else if (identical(e$domain, "positive")) {
      expect_true(r$error, label = nm)
      expect_match(r$out$msg, "strictly positive", label = nm)
    } else {
      expect_true(r$error, label = paste(nm, "refuses a DMU with no output"))
      expect_match(r$out$msg, "produce no output at all", label = nm)
    }
  }
})

# ---------------------------------------------------------------------------
# Boundary: a single zero entry.
# ---------------------------------------------------------------------------

test_that(paste0(
  "a zero in one input or one output gives a valid score, or a refusal where ",
  "the model divides by it [boundary]"
), {
  for (side in c("x", "y")) {
    d <- edge_data()
    d[[side]][1, 1] <- 0
    for (nm in names(EDGE_EST)) {
      e <- EDGE_EST[[nm]]
      if (identical(nm, "dea_nd") && side == "x") next # pinned below
      r <- edge_run(function() e$fit(d))
      label <- paste(nm, "with a zero", side)
      if (identical(e$domain, "positive")) {
        expect_true(r$error, label = label)
        expect_match(r$out$msg, "strictly positive", label = label)
      } else {
        expect_scores_ok(r, e, label)
      }
    }
  }
})

# ---------------------------------------------------------------------------
# Degenerate: a constant column and an exact duplicate.
# ---------------------------------------------------------------------------

test_that(paste0(
  "a constant input gives valid scores, and the degenerate answer where it is ",
  "one [degenerate]"
), {
  d <- edge_data()
  d$x[, 2] <- 2
  for (nm in names(EDGE_EST)) {
    e <- EDGE_EST[[nm]]
    expect_scores_ok(edge_run(function() e$fit(d)), e, paste(nm, "constant x2"))
  }
  # Under vrs every convex combination uses exactly 2 of x2, so theta * 2 >= 2
  # and theta = 1 for every DMU: radial input efficiency cannot contract an
  # input that nobody can do with less of. That is the right answer, not a
  # solver accident.
  f <- suppressWarnings(dea(d$x, d$y))
  expect_identical(unname(f$eff), rep(1, nrow(d$x)))
})

test_that("an exact duplicate DMU gets exactly its twin's score [degenerate]", {
  d <- edge_data()
  d$x[2, ] <- d$x[1, ]
  d$y[2, ] <- d$y[1, ]
  d$bad[2] <- d$bad[1]
  d$cat[2] <- d$cat[1]
  for (nm in names(EDGE_EST)) {
    e <- EDGE_EST[[nm]]
    r <- edge_run(function() e$fit(d))
    expect_scores_ok(r, e, paste(nm, "with a duplicate"))
    if (r$error) next
    s <- edge_score(e, r$out)
    expect_equal(s[1], s[2],
      tolerance = 1e-8,
      label = paste(nm, "scores the twins alike")
    )
  }
})

# ---------------------------------------------------------------------------
# Boundary: few DMUs, and one.
# ---------------------------------------------------------------------------

test_that(paste0(
  "n < 3(p + q) gives valid scores and a warning that says so ",
  "[boundary]"
), {
  d <- edge_rows(edge_data(), 1:8)
  for (nm in names(EDGE_EST)) {
    e <- EDGE_EST[[nm]]
    r <- edge_run(function() e$fit(d))
    expect_scores_ok(r, e, paste(nm, "at n = 8"))
    # dea_profit() is the one estimator without the rule-of-thumb warning.
    # Its scores are still correct ones; see "Left for David" in the PR.
    if (!identical(nm, "dea_profit")) {
      expect_true(any(grepl("n < 3\\(", r$warnings)),
        label = paste(nm, "warns about n < 3(p + q)")
      )
    }
  }
})

test_that(paste0(
  "a single DMU is efficient, or the fit says why it cannot be done ",
  "[boundary]"
), {
  d <- edge_rows(edge_data(), 1)
  for (nm in names(EDGE_EST)) {
    e <- EDGE_EST[[nm]]
    r <- edge_run(function() e$fit(d))
    label <- paste(nm, "on one DMU")
    if (identical(nm, "dea_categorical")) {
      expect_true(r$error, label = label)
      expect_match(r$out$msg, "only one distinct value", label = label)
    } else if (identical(nm, "dea_cross")) {
      expect_true(r$error, label = label)
      expect_match(r$out$msg, "only one DMU", label = label)
    } else {
      expect_scores_ok(r, e, label)
      if (r$error) next
      # Alone, a DMU is its own frontier: 1 on a ratio scale, 0 on a
      # distance scale (beta), and 1 for order-m, whose m draws are all it.
      s <- edge_score(e, r$out)
      expect_equal(s, e$frontier %||% 1, tolerance = 1e-8, label = label)
    }
  }
  # Super-efficiency removes the only DMU from its own reference set, so the
  # program is infeasible: NA, with status 2 and the reason in print().
  f <- suppressWarnings(dea(d$x, d$y, super = TRUE))
  expect_true(is.na(f$eff))
  expect_identical(f$status, 2L)
  expect_output(print(f), "NOT SOLVED")
})

# ---------------------------------------------------------------------------
# Numerical stress: a column spanning six orders of magnitude.
# ---------------------------------------------------------------------------

test_that(paste0(
  "a column spread of 1e6 gives valid scores everywhere [numerical ",
  "stress]"
), {
  d <- edge_data()
  d$x[, 1] <- d$x[, 1] * 10^seq(0, 6, length.out = nrow(d$x))
  for (nm in names(EDGE_EST)) {
    e <- EDGE_EST[[nm]]
    expect_scores_ok(edge_run(function() e$fit(d)), e, paste(nm, "spread 1e6"))
  }
})

test_that(paste0(
  "under a 1e6 spread the radial scores are the right ones, not just ",
  "plausible [numerical stress]"
), {
  d <- edge_data()
  d$x[, 1] <- d$x[, 1] * 10^seq(0, 6, length.out = nrow(d$x))
  for (cfg in list(c("vrs", "in"), c("crs", "out"))) {
    f <- dea(d$x, d$y, rts = cfg[1], orientation = cfg[2], slack = FALSE)
    th <- unname(f$eff)
    # The peers reproduce the radial projection: the envelopment constraints
    # hold at the reported score, relative to the size of each entry.
    L <- f$lambda
    px <- if (cfg[2] == "in") th * d$x else d$x
    py <- if (cfg[2] == "in") d$y else th * d$y
    expect_true(all(L %*% d$x <= px * (1 + 1e-7) + 1e-9),
      label = paste(cfg, collapse = "-")
    )
    expect_true(all(L %*% d$y >= py * (1 - 1e-7) - 1e-9),
      label = paste(cfg, collapse = "-")
    )
    # The dual (multiplier) program reaches the same optimum.
    g <- dea(d$x, d$y,
      rts = cfg[1], orientation = cfg[2], slack = FALSE,
      peers = FALSE, multipliers = TRUE
    )
    expect_equal(unname(g$eff), th, tolerance = 1e-7)
    # And the answer does not depend on the units of the stretched column.
    d2 <- d
    d2$x[, 1] <- d2$x[, 1] / 1e6
    h <- dea(d2$x, d2$y, rts = cfg[1], orientation = cfg[2], slack = FALSE)
    expect_equal(unname(h$eff), th, tolerance = 1e-7)
  }
})

# ---------------------------------------------------------------------------
# The functions that take a fit rather than data, and the panel estimators.
# ---------------------------------------------------------------------------

test_that(paste0(
  "the inference functions refuse a sample too small for them, by name ",
  "[boundary]"
), {
  d1 <- edge_rows(edge_data(), 1)
  f1 <- suppressWarnings(dea(d1$x, d1$y))
  r <- edge_run(function() {
    dea_reg(f1,
      z = data.frame(z = 1), L1 = 20, L2 = 50,
      seed = 1, progress = FALSE
    )
  })
  expect_true(r$error)
  expect_match(r$out$msg, "inefficient")
  r <- edge_run(function() {
    dea_subsample(f1,
      m = 2, B = 50, seed = 1,
      progress = FALSE
    )
  })
  expect_true(r$error)
  expect_match(r$out$msg, "2 <= m < n")
  r <- edge_run(function() {
    dea_rts_test(d1$x, d1$y,
      B = 50, seed = 1,
      progress = FALSE
    )
  })
  expect_true(r$error)
  expect_match(r$out$msg, "too small")
  # One DMU resampled is that DMU every time: the interval collapses onto
  # the score, and the warning says the smoothing had nothing to work with.
  # (The fit itself already warned that n < 3(p + q).)
  r <- edge_run(function() dea_boot(f1, B = 50, seed = 1, progress = FALSE))
  expect_false(r$error)
  expect_true(any(grepl("Bandwidth", r$warnings)))
  expect_equal(
    unname(unlist(r$out$table[1, c("ci_lower", "ci_upper")])),
    c(1, 1)
  )
  # dea_ladder() of the only DMU: it is on the frontier, with nothing to climb.
  r <- edge_run(function() dea_ladder(f1, dmu = 1))
  expect_false(r$error)
})

test_that("the inference functions handle a duplicate DMU [degenerate]", {
  d <- edge_data()
  d$x[2, ] <- d$x[1, ]
  d$y[2, ] <- d$y[1, ]
  f <- dea(d$x, d$y)
  b <- suppressWarnings(dea_boot(f, B = 50, seed = 1, progress = FALSE))
  expect_false(anyNA(b$table$bias_corrected))
  expect_equal(b$table$eff[1], b$table$eff[2])
  expect_equal(b$table$bias_corrected[1], b$table$bias_corrected[2],
    tolerance = 1e-8
  )
})

edge_panel <- function(n = 8, periods = 3, seed = 1) {
  set.seed(seed)
  df <- expand.grid(
    id = paste0("u", seq_len(n)), period = seq_len(periods),
    stringsAsFactors = FALSE
  )
  df$x1 <- stats::runif(nrow(df), 1, 3)
  df$x2 <- stats::runif(nrow(df), 1, 3)
  df$y1 <- stats::runif(nrow(df), 1, 2)
  df$y2 <- stats::runif(nrow(df), 0.5, 1.5)
  df
}
EDGE_PANEL <- list(
  dea_malmquist = function(d) {
    dea_malmquist(cbind(d$x1, d$x2), cbind(d$y1, d$y2),
      id = d$id, period = d$period
    )
  },
  dea_window = function(d) {
    dea_window(cbind(d$x1, d$x2), cbind(d$y1, d$y2),
      id = d$id, period = d$period, width = 2
    )
  }
)

test_that(paste0(
  "the panel estimators refuse out-of-domain data, by name ",
  "[out-of-domain]"
), {
  bad <- list(
    "missing or non-finite" = function(d) {
      d$x1[1] <- NA
      d
    },
    "Negative values" = function(d) {
      d$x1[1] <- -1
      d
    },
    "use no input at all" = function(d) {
      d$x1[1] <- 0
      d$x2[1] <- 0
      d
    },
    "produce no output" = function(d) {
      d$y1[1] <- 0
      d$y2[1] <- 0
      d
    },
    "only 1 distinct value" = function(d) d[d$period == 1, ]
  )
  for (nm in names(EDGE_PANEL)) {
    for (msg in names(bad)) {
      r <- edge_run(function() EDGE_PANEL[[nm]](bad[[msg]](edge_panel())))
      expect_true(r$error, label = paste(nm, msg))
      expect_match(r$out$msg, msg, label = paste(nm, msg))
    }
  }
})

test_that(paste0(
  "the panel estimators score a duplicate unit like its twin ",
  "[degenerate]"
), {
  d <- edge_panel()
  cols <- c("x1", "x2", "y1", "y2")
  d[d$id == "u2", cols] <- d[d$id == "u1", cols]
  # 8 DMUs for 2 + 2 variables: the panel's small-sample warning is expected.
  expect_warning(
    m <- dea_malmquist(cbind(d$x1, d$x2), cbind(d$y1, d$y2),
      id = d$id,
      period = d$period
    ),
    "n < 3(p+q)",
    fixed = TRUE
  )
  t1 <- m$table[m$table$id == "u1", "malmquist"]
  t2 <- m$table[m$table$id == "u2", "malmquist"]
  expect_equal(t1, t2, tolerance = 1e-8)
  # A window of two periods pools 16 points, enough: no warning there.
  w <- dea_window(cbind(d$x1, d$x2), cbind(d$y1, d$y2),
    id = d$id,
    period = d$period, width = 2
  )
  expect_equal(w$table$eff[w$table$id == "u1"], w$table$eff[w$table$id == "u2"],
    tolerance = 1e-8
  )
})

# ---------------------------------------------------------------------------
# The four holes the battery found, pinned.
# ---------------------------------------------------------------------------

test_that(paste0(
  "a reference DMU with no input no longer yields scores of 0 ",
  "[regression]"
), {
  # Before: dea() under crs reported theta = 0 for EVERY DMU with a warning
  # that said "reported as NA"; under vrs the free-lunch DMU itself scored 0
  # with status 0 and no warning; dea_cost() returned NaN; dea_wr() and
  # dea_cross() stopped with the solver's "Model has not been optimized".
  d <- edge_data()
  d$x[1, ] <- 0
  for (rts in c("crs", "vrs", "nirs", "ndrs")) {
    expect_error(dea(d$x, d$y, rts = rts), "use no input at all")
  }
  expect_error(dea_cost(d$x, d$y, w = c(1, 2)), "use no input at all")
  expect_error(dea_cross(d$x, d$y), "use no input at all")
  # An EVALUATED DMU with no input, scored against an external reference set,
  # is outside the technology rather than a hole in it: still NA with a
  # warning, as test-cross.R pins for dea_cross().
  e <- edge_data()
  expect_warning(
    f <- dea(d$x[1:3, ], d$y[1:3, ], xref = e$x, yref = e$y),
    "INFEASIBLE"
  )
  expect_true(is.na(f$eff[1]))
})

test_that("the zero-input refusal names DMUs as the fit would label them", {
  # Issue 21, R5: it gave row numbers even when the data had names.
  d <- edge_data()
  d$x[c(2, 4), ] <- 0
  rownames(d$x) <- paste0("plant_", LETTERS[seq_len(nrow(d$x))])
  expect_error(dea(d$x, d$y), "DMU\\(s\\) plant_B, plant_D use no input at all")
  # Names on y alone are used too, as in the fit's own labels.
  d2 <- edge_data()
  d2$x[3, ] <- 0
  rownames(d2$y) <- paste0("u", seq_len(nrow(d2$y)))
  expect_error(dea(d2$x, d2$y), "DMU\\(s\\) u3 use no input")
  # Unnamed data keep row numbers.
  d3 <- edge_data()
  d3$x[3, ] <- 0
  expect_error(dea(d3$x, d3$y), "DMU\\(s\\) 3 use no input")
  # With an external reference set, the names are the reference set's.
  e <- edge_data()
  e$x[2, ] <- 0
  rownames(e$x) <- paste0("ref_", seq_len(nrow(e$x)))
  expect_error(
    dea(d3$x[4:5, ], d3$y[4:5, ], xref = e$x, yref = e$y),
    "DMU\\(s\\) ref_2 use no input"
  )
})

test_that(paste0(
  "dea_nd() refuses a DMU with no discretionary input or output ",
  "[regression]"
), {
  # Before: theta multiplied nothing and came back 0 with status 0, silently;
  # the output side gave NA with a generic "unbounded" warning.
  d <- edge_data()
  d$x[1, 1] <- 0
  expect_error(dea_nd(d$x, d$y, nd_x = 2), "zero in every discretionary input")
  d <- edge_data()
  d$y[3, 1] <- 0
  expect_error(
    suppressMessages(dea_nd(d$x, d$y, nd_y = 2, orientation = "out")),
    "DMU\\(s\\) 3 have zero in every discretionary output"
  )
  # A zero in a NON-discretionary input is fine: theta still has x1 to scale.
  d <- edge_data()
  d$x[1, 2] <- 0
  f <- dea_nd(d$x, d$y, nd_x = 2)
  expect_true(all(is.finite(f$eff)))
})

test_that(paste0(
  "dea_cross() with one rater says why its secondary goal is undefined ",
  "[regression]"
), {
  d <- edge_rows(edge_data(), 1)
  for (s in c("benevolent", "aggressive")) {
    expect_error(
      suppressWarnings(dea_cross(d$x, d$y, secondary = s)),
      "only one DMU"
    )
  }
  f <- suppressWarnings(dea_cross(d$x, d$y, secondary = "none"))
  expect_equal(unname(f$eff), 1)
})

test_that(paste0(
  "dea_reg() on a one-DMU fit refuses in words, not with an R error ",
  "[regression]"
), {
  d <- edge_rows(edge_data(), 1)
  f <- suppressWarnings(dea(d$x, d$y))
  expect_error(
    dea_reg(f,
      z = data.frame(z = 1), L1 = 20, L2 = 50, seed = 1,
      progress = FALSE
    ),
    "inefficient"
  )
})

test_that("panel estimators warn on a frontier with n < 3(p + q) [boundary]", {
  # dea() is called with its warnings suppressed inside each pair or window,
  # so the rule-of-thumb warning has to come from the panel function itself.
  d <- edge_panel(n = 4, periods = 3) # 4 DMUs for 2 + 2 variables
  m <- edge_run(function() EDGE_PANEL$dea_malmquist(d))
  expect_false(m$error)
  msg <- "3 of 3 periods have n < 3(p+q) = 12"
  expect_true(any(grepl(msg, m$warnings, fixed = TRUE)))
  # Width 2 pools 8 points, still short of 12; width 3 pools 12, which is not.
  w <- edge_run(function() {
    dea_window(cbind(d$x1, d$x2), cbind(d$y1, d$y2),
      id = d$id, period = d$period, width = 2:3
    )
  })
  expect_false(w$error)
  msg <- "2 of 3 windows have n < 3(p+q) = 12"
  expect_true(any(grepl(msg, w$warnings, fixed = TRUE)))
  expect_true(any(grepl("1-2 (8), 2-3 (8)", w$warnings, fixed = TRUE)))
  # A panel with enough DMUs per period says nothing.
  big <- edge_panel(n = 12, periods = 3)
  big_run <- edge_run(function() EDGE_PANEL$dea_malmquist(big))
  expect_false(any(grepl("n < 3(p+q)", big_run$warnings, fixed = TRUE)))
})
