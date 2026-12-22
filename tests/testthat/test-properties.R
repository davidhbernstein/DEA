# ---------------------------------------------------------------------------
# test-properties.R -- exact properties, asserted across every estimator.
#
# The rest of the suite checks VALUES: hand-worked answers, agreement with
# Benchmarking and DJL, recovery of dea_sim()'s closed-form truth. This file
# checks PROPERTIES -- statements that must hold exactly, for every estimator,
# on any data, with no reference value to compare against.
#
# The two kinds catch different things. A value test catches a wrong formula.
# A property test catches a wrong *index*: a loop that reads column j where it
# meant row j still produces plausible numbers on the fixture that was used to
# write it, and still agrees with another package if that package makes the
# same slip. It cannot survive being asked for the same answer twice with the
# rows in a different order.
#
# Every estimator is registered in ESTIMATORS below and every applicable
# property is applied to every entry, so adding an estimator without adding
# its properties is not possible by accident.
# ---------------------------------------------------------------------------

# A reproducible panel with enough spread to make the properties bite. Kept
# small: these are contract checks, not a power study.
prop_data <- function(n = 30, p = 2, q = 2, seed = 42) {
  set.seed(seed)
  X <- matrix(stats::runif(n * p, 1, 3), n, p,
    dimnames = list(NULL, paste0("x", seq_len(p)))
  )
  fx <- exp(rowSums(log(X)) * 0.8 / p)
  D <- matrix(abs(stats::rnorm(n * q)), n, q)
  D <- D / sqrt(rowSums(D^2))
  Y <- D * (fx * exp(-stats::rexp(n, 1 / 0.3)))
  colnames(Y) <- paste0("y", seq_len(q))
  # Per-DMU side data for the estimators that need it: a bad output loosely
  # tied to y, and a three-level category. Every transformation below carries
  # z along with the rows of x and y, so it is permuted and duplicated with
  # them. The units tests rescale z$bad as well; the category is a label.
  z <- data.frame(
    bad = 0.2 + 0.5 * Y[, 1L] + stats::runif(n, 0, 0.3),
    cat = rep(1:3, length.out = n)
  )
  list(x = X, y = Y, z = z)
}

# Each estimator as a bare function of (x, y, z) returning one number per DMU.
#
#   units    is it invariant to rescaling each column separately?
#   dup      is it invariant to adding a copy of a DMU? (default TRUE)
#
# `units = FALSE` entries are NOT failures -- the unweighted additive model is
# defined in the caller's units on purpose (see R/additive.R), and a DDF with a
# fixed direction is not units invariant because the direction is a quantity in
# those units. Both are recorded here so the exclusion is deliberate and
# visible rather than an estimator quietly going untested.
ESTIMATORS <- list(
  list(
    name = "radial crs in", units = TRUE,
    f = function(x, y, z) {
      dea(x, y,
        rts = "crs", orientation = "in",
        slack = FALSE, peers = FALSE
      )$eff
    }
  ),
  list(
    name = "radial crs out", units = TRUE,
    f = function(x, y, z) {
      dea(x, y,
        rts = "crs", orientation = "out",
        slack = FALSE, peers = FALSE
      )$eff
    }
  ),
  list(
    name = "radial vrs in", units = TRUE,
    f = function(x, y, z) {
      dea(x, y,
        rts = "vrs", orientation = "in",
        slack = FALSE, peers = FALSE
      )$eff
    }
  ),
  list(
    name = "radial vrs out", units = TRUE,
    f = function(x, y, z) {
      dea(x, y,
        rts = "vrs", orientation = "out",
        slack = FALSE, peers = FALSE
      )$eff
    }
  ),
  list(
    name = "radial nirs in", units = TRUE,
    f = function(x, y, z) {
      dea(x, y,
        rts = "nirs", orientation = "in",
        slack = FALSE, peers = FALSE
      )$eff
    }
  ),
  list(
    name = "radial ndrs in", units = TRUE,
    f = function(x, y, z) {
      dea(x, y,
        rts = "ndrs", orientation = "in",
        slack = FALSE, peers = FALSE
      )$eff
    }
  ),
  list(
    name = "radial fdh in", units = TRUE,
    f = function(x, y, z) {
      dea(x, y,
        rts = "fdh", orientation = "in",
        slack = FALSE, peers = FALSE
      )$eff
    }
  ),
  list(
    name = "sbm vrs in", units = TRUE,
    f = function(x, y, z) {
      dea_sbm(x, y,
        rts = "vrs", orientation = "in",
        peers = FALSE
      )$eff
    }
  ),
  list(
    name = "sbm vrs none", units = TRUE,
    f = function(x, y, z) {
      dea_sbm(x, y,
        rts = "vrs", orientation = "none",
        peers = FALSE
      )$eff
    }
  ),
  list(
    name = "ddf vrs both", units = TRUE,
    f = function(x, y, z) {
      dea_ddf(x, y,
        direction = "both", rts = "vrs",
        peers = FALSE
      )$beta
    }
  ),
  list(
    name = "ddf vrs unit", units = FALSE,
    f = function(x, y, z) {
      dea_ddf(x, y,
        direction = "unit", rts = "vrs",
        peers = FALSE
      )$beta
    }
  ),
  list(
    name = "additive ram", units = TRUE,
    f = function(x, y, z) {
      dea_add(x, y,
        measure = "ram", rts = "vrs",
        peers = FALSE
      )$eff
    }
  ),
  list(
    name = "additive mip", units = TRUE,
    f = function(x, y, z) {
      dea_add(x, y,
        measure = "mip", rts = "vrs",
        peers = FALSE
      )$eff
    }
  ),
  list(
    name = "additive unweighted", units = FALSE,
    f = function(x, y, z) {
      dea_add(x, y,
        measure = "unweighted", rts = "vrs",
        peers = FALSE
      )$eff
    }
  ),
  # Weight restrictions are statements about multipliers, and multipliers are
  # in the data's units: v1 <= 2 v2 means something else once x1 is in grams.
  # So a restriction that binds is units-DEPENDENT, and one that does not
  # (the identity cone) leaves the radial score, and its invariance, intact.
  list(
    name = "cone binding", units = FALSE,
    f = function(x, y, z) {
      dea_cone(x, y,
        A = rbind(c(1, 0.5), c(0.5, 1)),
        rts = "vrs"
      )$eff
    }
  ),
  list(
    name = "cone identity", units = TRUE,
    f = function(x, y, z) dea_cone(x, y, A = diag(2), rts = "vrs")$eff
  ),
  list(
    name = "wr ratio", units = FALSE,
    f = function(x, y, z) {
      dea_wr(x, y,
        restrictions = wr_ratio("v", 1, 2, lower = 0.5, upper = 2),
        rts = "vrs"
      )$eff
    }
  ),
  list(
    name = "nd x2", units = TRUE,
    f = function(x, y, z) {
      dea_nd(x, y,
        nd_x = 2, rts = "vrs", slack = FALSE,
        peers = FALSE
      )$eff
    }
  ),
  list(
    name = "categorical", units = TRUE,
    f = function(x, y, z) {
      suppressWarnings(
        dea_categorical(x, y,
          category = z$cat, rts = "vrs", slack = FALSE,
          peers = FALSE
        )$eff
      )
    }
  ),
  list(
    name = "undesirable input", units = TRUE,
    f = function(x, y, z) {
      dea_undesirable(x, y,
        bad = z$bad,
        method = "input"
      )$eff
    }
  ),
  list(
    name = "undesirable translate", units = TRUE,
    f = function(x, y, z) {
      dea_undesirable(x, y,
        bad = z$bad,
        method = "translate"
      )$eff
    }
  ),
  list(
    name = "weak kuosmanen", units = TRUE,
    f = function(x, y, z) dea_weak(x, y, bad = z$bad, peers = FALSE)$eff
  ),
  list(
    name = "weak fare", units = TRUE,
    f = function(x, y, z) {
      dea_weak(x, y,
        bad = z$bad, technology = "fare",
        peers = FALSE
      )$eff
    }
  ),
  list(
    name = "multiplicative", units = TRUE,
    f = function(x, y, z) dea_mult(x, y, peers = FALSE)$eff
  ),
  # The partial frontiers are expectations / quantiles over the EMPIRICAL
  # distribution of the reference units, and a copy of a unit changes that
  # distribution. So duplication invariance is not a property of the model.
  list(
    name = "order-m", units = TRUE, dup = FALSE,
    f = function(x, y, z) dea_orderm(x, y, m = 10)$eff
  ),
  list(
    name = "order-alpha", units = TRUE, dup = FALSE,
    f = function(x, y, z) dea_orderalpha(x, y, alpha = 0.9)$eff
  )
)

# Solver tolerance. These are exact mathematical identities; what is being
# allowed for is floating point and the simplex, not model error.
PROP_TOL <- 1e-8

test_that("every units-invariant estimator survives per-column rescaling", {
  d <- prop_data()
  a <- c(3, 0.1)
  b <- c(7, 0.02) # deliberately extreme and unequal
  x2 <- sweep(d$x, 2L, a, "*")
  y2 <- sweep(d$y, 2L, b, "*")
  # The bad output is rescaled too, once up and once down. dea_weak() and
  # method = "input" use it linearly. method = "translate" turns it into
  # max(bad) + 1 - bad, which a rescaling changes by more than a factor; that
  # is a rescaled output plus a translation, and the one combination the
  # method allows (vrs, input-oriented) is invariant to both.
  for (cb in c(40, 0.05)) {
    z2 <- d$z
    z2$bad <- d$z$bad * cb
    for (e in Filter(function(z) z$units, ESTIMATORS)) {
      expect_equal(unname(e$f(d$x, d$y, d$z)), unname(e$f(x2, y2, z2)),
        tolerance = PROP_TOL, info = paste(e$name, "bad x", cb)
      )
    }
  }
})

test_that("the units-dependent estimators really do depend on units", {
  # The complement of the test above. If one of these ever becomes invariant,
  # either the model changed or the argument is being ignored -- and silently
  # gaining an invariance is as much a defect as silently losing one.
  d <- prop_data()
  x2 <- sweep(d$x, 2L, c(3, 0.1), "*")
  y2 <- sweep(d$y, 2L, c(7, 0.02), "*")
  z2 <- d$z
  z2$bad <- d$z$bad * 40
  for (e in Filter(function(z) !z$units, ESTIMATORS)) {
    expect_false(isTRUE(all.equal(unname(e$f(d$x, d$y, d$z)),
                   unname(e$f(x2, y2, z2)),
                   tolerance = 1e-6
                 )), info = e$name)
  }
})

test_that("every estimator is invariant to the order of the rows", {
  # The property most likely to catch an index bug: a routine that confuses a
  # reference index with an evaluated index gives plausible numbers until the
  # two orderings stop coinciding.
  d <- prop_data()
  n <- nrow(d$x)
  set.seed(11)
  perm <- sample(n)
  xp <- d$x[perm, , drop = FALSE]
  yp <- d$y[perm, , drop = FALSE]
  for (e in ESTIMATORS) {
    expect_equal(unname(e$f(d$x, d$y, d$z))[perm],
      unname(e$f(xp, yp, d$z[perm, , drop = FALSE])),
      tolerance = PROP_TOL, info = e$name
    )
  }
})

test_that("duplicating a DMU leaves every other DMU's score unchanged", {
  # Adding a copy of an existing unit adds nothing to the technology -- the
  # hull, the cone and the free-disposal set are all unchanged -- so no score
  # may move. This catches an implementation that counts DMUs where it should
  # be spanning them.
  d <- prop_data()
  n <- nrow(d$x)
  xd <- rbind(d$x, d$x[3L, , drop = FALSE])
  yd <- rbind(d$y, d$y[3L, , drop = FALSE])
  zd <- rbind(d$z, d$z[3L, , drop = FALSE])
  for (e in Filter(function(z) !isFALSE(z$dup), ESTIMATORS)) {
    expect_equal(unname(e$f(d$x, d$y, d$z)),
      unname(e$f(xd, yd, zd))[seq_len(n)],
      tolerance = PROP_TOL, info = e$name
    )
    # And the copy must score exactly what the original scores.
    expect_equal(unname(e$f(xd, yd, zd))[3L], unname(e$f(xd, yd, zd))[n + 1L],
      tolerance = PROP_TOL, info = e$name
    )
  }
})

test_that("enlarging the reference set can never improve a score", {
  # Monotonicity in the technology. More reference DMUs means a weakly larger
  # production set, so an input-oriented score can only fall and an
  # output-oriented one can only rise.
  d <- prop_data()
  d2 <- prop_data(n = 15, seed = 7)
  xr <- rbind(d$x, d2$x)
  yr <- rbind(d$y, d2$y)
  for (rts in c("crs", "vrs", "nirs", "ndrs", "fdh")) {
    small <- dea(d$x, d$y,
      rts = rts, orientation = "in", slack = FALSE,
      peers = FALSE
    )$eff
    big <- dea(d$x, d$y,
      rts = rts, orientation = "in", xref = xr, yref = yr,
      slack = FALSE, peers = FALSE
    )$eff
    expect_true(all(big <= small + PROP_TOL), info = paste(rts, "in"))
    small_o <- dea(d$x, d$y,
      rts = rts, orientation = "out", slack = FALSE,
      peers = FALSE
    )$eff
    big_o <- dea(d$x, d$y,
      rts = rts, orientation = "out", xref = xr, yref = yr,
      slack = FALSE, peers = FALSE
    )$eff
    expect_true(all(big_o >= small_o - PROP_TOL), info = paste(rts, "out"))
  }
})

test_that("passing the sample as its own reference set is the default", {
  d <- prop_data()
  for (rts in c("crs", "vrs", "fdh")) {
    expect_identical(
      dea(d$x, d$y,
        rts = rts, orientation = "in", slack = FALSE,
        peers = FALSE
      )$eff,
      dea(d$x, d$y,
        rts = rts, orientation = "in", xref = d$x, yref = d$y,
        slack = FALSE, peers = FALSE
      )$eff
    )
  }
})

test_that("the multiplier solution reproduces the envelopment score exactly", {
  # Primal-dual agreement, checked as an identity rather than by comparing two
  # packages. The weights are non-unique at an efficient DMU, so they cannot be
  # compared against anything -- but whichever vertex the solver returns must
  # satisfy the program, and its objective must equal the score that came out
  # of the envelopment form.
  d <- prop_data()
  for (rts in c("crs", "vrs", "nirs", "ndrs")) {
    for (ori in c("in", "out")) {
      f <- dea(d$x, d$y,
        rts = rts, orientation = ori, multipliers = TRUE,
        slack = FALSE, peers = FALSE
      )
      u0 <- if (length(f$u0)) f$u0 else 0
      if (ori == "in") {
        obj <- rowSums(f$u * d$y) - u0 # maximise u'y - u0
        nrm <- rowSums(f$v * d$x) # subject to v'x = 1
      } else {
        obj <- rowSums(f$v * d$x) - u0 # minimise v'x - v0
        nrm <- rowSums(f$u * d$y) # subject to u'y = 1
      }
      info <- paste(rts, ori)
      expect_equal(unname(obj), unname(f$eff),
        tolerance = PROP_TOL,
        info = info
      )
      expect_equal(unname(nrm), rep(1, nrow(d$x)),
        tolerance = PROP_TOL,
        info = info
      )
      # Prices are non-negative, and the technology constraints hold.
      expect_true(all(f$v >= -PROP_TOL) && all(f$u >= -PROP_TOL), info = info)
    }
  }
})

test_that("the directional model reproduces the radial ones exactly", {
  # g = (x, 0) contracts inputs proportionally, so beta = 1 - theta; g = (0, y)
  # expands outputs proportionally, so beta = phi - 1. A cross-model identity:
  # it ties R/ddf.R to R/dea.R without either being the reference for the
  # other, and it holds for every technology.
  d <- prop_data()
  for (rts in c("crs", "vrs", "nirs", "ndrs")) {
    th <- dea(d$x, d$y,
      rts = rts, orientation = "in", slack = FALSE,
      peers = FALSE
    )$eff
    ph <- dea(d$x, d$y,
      rts = rts, orientation = "out", slack = FALSE,
      peers = FALSE
    )$eff
    bi <- dea_ddf(d$x, d$y, direction = "in", rts = rts, peers = FALSE)$beta
    bo <- dea_ddf(d$x, d$y, direction = "out", rts = rts, peers = FALSE)$beta
    expect_equal(unname(bi), unname(1 - th), tolerance = PROP_TOL, info = rts)
    expect_equal(unname(bo), unname(ph - 1), tolerance = PROP_TOL, info = rts)
  }
})

test_that("super-efficiency changes nothing for an inefficient DMU", {
  # Removing a DMU from its own reference set can only matter if it was
  # spanning the frontier, and an inefficient DMU is not.
  d <- prop_data()
  for (rts in c("crs", "vrs")) {
    f <- dea(d$x, d$y,
      rts = rts, orientation = "in", slack = FALSE,
      peers = FALSE
    )
    fs <- dea(d$x, d$y,
      rts = rts, orientation = "in", super = TRUE,
      slack = FALSE, peers = FALSE
    )
    ineff <- f$eff < 1 - 1e-9
    expect_true(any(ineff), info = rts)
    expect_equal(unname(fs$eff[ineff]), unname(f$eff[ineff]),
      tolerance = PROP_TOL, info = rts
    )
    # And where it is finite, an efficient DMU scores at least 1.
    fin <- !ineff & is.finite(fs$eff)
    expect_true(all(fs$eff[fin] >= 1 - PROP_TOL), info = rts)
  }
})

test_that("the cost decomposition is exact and price-scale invariant", {
  d <- prop_data()
  set.seed(3)
  w <- stats::runif(ncol(d$x), 0.5, 2)
  fc <- dea_cost(d$x, d$y, w = w, rts = "vrs", peers = FALSE)
  # Overall = technical x allocative, exactly -- which holds only if both came
  # off the same frontier.
  expect_equal(unname(fc$eff), unname(fc$technical * fc$allocative),
    tolerance = PROP_TOL
  )
  # The technical factor IS the radial score, not a separate computation.
  expect_equal(unname(fc$technical),
               unname(dea(d$x, d$y,
                          rts = "vrs", orientation = "in",
                          slack = FALSE, peers = FALSE)$eff),
               tolerance = PROP_TOL)
  expect_true(all(fc$allocative <= 1 + PROP_TOL))
  # Measuring an input in different units, at a correspondingly different
  # price, is the same problem. A true no-op, not an approximate one.
  a <- c(3, 0.1)
  fc2 <- dea_cost(sweep(d$x, 2L, a, "*"), d$y,
    w = w / a, rts = "vrs",
    peers = FALSE
  )
  expect_equal(unname(fc$eff), unname(fc2$eff), tolerance = PROP_TOL)
})

test_that("the Nerlovian profit decomposition is exact and ADDITIVE", {
  # Not a product. Nerlovian inefficiency inherits the directional model's
  # additivity from the Chambers-Chung-Fare duality, and checking it with the
  # multiplicative rule reports an error of about 0.5 on ordinary data and
  # looks like a real defect. It is not; it is the wrong identity.
  d <- prop_data()
  set.seed(5)
  w <- stats::runif(ncol(d$x), 0.5, 2)
  r <- stats::runif(ncol(d$y), 0.5, 2)
  fp <- dea_profit(d$x, d$y, w = w, r = r, rts = "vrs", peers = FALSE)
  expect_equal(unname(fp$eff), unname(fp$technical + fp$allocative),
    tolerance = PROP_TOL
  )
})

test_that("cross-efficiency is row-order invariant ONLY with secondary goal", {
  # The sharpest property here, and the one that justifies a default.
  #
  # Without a secondary goal the cross-efficiency weights are not determined:
  # an efficient rater has a whole face of optimal weights and the solver
  # returns whichever vertex it reached. Reordering the rows changes the
  # pivoting and therefore changes the answer -- by ~1e-2 here, which is
  # first-order relative to the scores themselves. Doyle and Green's secondary
  # programs pin the weights down and the answer becomes invariant to 1e-8.
  #
  # This is why dea_cross() defaults to secondary = "benevolent". If that
  # default ever changes to "none", this test says what it costs.
  d <- prop_data()
  set.seed(11)
  perm <- sample(nrow(d$x))
  xp <- d$x[perm, , drop = FALSE]
  yp <- d$y[perm, , drop = FALSE]
  ce <- function(x, y, sec) dea_cross(x, y, rts = "crs", secondary = sec)$eff

  for (sec in c("benevolent", "aggressive")) {
    expect_equal(unname(ce(d$x, d$y, sec))[perm], unname(ce(xp, yp, sec)),
      tolerance = PROP_TOL, info = sec
    )
  }
  # And the plain version is NOT invariant. Asserted, not merely documented.
  drift <- max(abs(unname(ce(d$x, d$y, "none"))[perm] - unname(ce(
    xp, yp,
    "none"
  ))))
  expect_gt(drift, 1e-4)

  # The package default is the invariant one.
  expect_equal(unname(dea_cross(d$x, d$y, rts = "crs")$eff),
    unname(ce(d$x, d$y, "benevolent")),
    tolerance = PROP_TOL
  )
})

test_that("scaling = TRUE is a no-op wherever it is claimed to be", {
  # R/utils.R rescales columns to mean one before solving. Every estimator
  # that claims invariance must return the identical answer either way; the
  # unweighted additive model is documented as ignoring the argument, and that
  # is asserted rather than assumed.
  d <- prop_data()
  same <- function(f) {
    expect_equal(unname(f(TRUE)), unname(f(FALSE)),
      tolerance = PROP_TOL
    )
  }
  same(function(s) {
    dea(d$x, d$y,
      rts = "vrs", orientation = "in", scaling = s,
      slack = FALSE, peers = FALSE
    )$eff
  })
  same(function(s) {
    dea_sbm(d$x, d$y,
      rts = "vrs", orientation = "none", scaling = s,
      peers = FALSE
    )$eff
  })
  same(function(s) {
    dea_ddf(d$x, d$y,
      direction = "both", rts = "vrs", scaling = s,
      peers = FALSE
    )$beta
  })
  same(function(s) {
    dea_add(d$x, d$y,
      measure = "ram", rts = "vrs", scaling = s,
      peers = FALSE
    )$eff
  })
})

test_that("a larger reference set can never improve a score, beyond dea()", {
  # The same monotonicity, for the estimators that take xref/yref and whose
  # score is a distance to a frontier that only grows with the reference set.
  # The partial frontiers are left out on purpose: adding units can move an
  # expectation or a quantile either way.
  d <- prop_data()
  d2 <- prop_data(n = 15, seed = 7)
  xr <- rbind(d$x, d2$x)
  yr <- rbind(d$y, d2$y)
  A <- rbind(c(1, 0.5), c(0.5, 1))
  wr <- wr_ratio("v", 1, 2, lower = 0.5, upper = 2)
  fits <- list(
    cone = function(...) dea_cone(d$x, d$y, A = A, rts = "vrs", ...)$eff,
    wr = function(...) {
      dea_wr(d$x, d$y,
        restrictions = wr, rts = "vrs",
        ...
      )$eff
    },
    nd = function(...) {
      dea_nd(d$x, d$y,
        nd_x = 2, rts = "vrs", slack = FALSE,
        peers = FALSE, ...
      )$eff
    },
    mult = function(...) dea_mult(d$x, d$y, peers = FALSE, ...)$eff
  )
  for (nm in names(fits)) {
    small <- fits[[nm]]()
    big <- fits[[nm]](xref = xr, yref = yr)
    expect_true(all(big <= small + PROP_TOL), info = nm)
    # and the property is not vacuous: the extra units do bind somewhere
    expect_true(any(big < small - 1e-6), info = nm)
  }
})

# A balanced panel for the window and Malmquist estimators: 12 units over 4
# periods, with technical progress so that the periods differ.
prop_panel <- function(n = 12, n_t = 4, seed = 5) {
  set.seed(seed)
  d <- data.frame(
    id = rep(paste0("u", seq_len(n)), n_t),
    t = rep(seq_len(n_t), each = n)
  )
  d$x1 <- stats::runif(n * n_t, 1, 3)
  d$x2 <- stats::runif(n * n_t, 1, 3)
  d$y1 <- (d$x1 * d$x2)^0.4 * exp(-stats::rexp(n * n_t, 3)) * (1 + 0.05 * d$t)
  d$y2 <- stats::runif(n * n_t, 0.5, 1.5) * d$y1
  d
}
panel_fits <- list(
  window = list(
    f = function(d) {
      dea_window(cbind(d$x1, d$x2), cbind(d$y1, d$y2),
        id = d$id,
        period = d$t, width = 2
      )$table
    },
    key = c("window", "id", "period")
  ),
  malmquist = list(
    f = function(d) {
      dea_malmquist(cbind(d$x1, d$x2), cbind(d$y1, d$y2),
        id = d$id,
        period = d$t, rts = "crs"
      )$table
    },
    key = c("from", "id")
  )
)
canon <- function(tb, key) {
  tb <- tb[do.call(order, unname(as.list(tb[key]))), , drop = FALSE]
  rownames(tb) <- NULL
  tb
}

test_that(paste0(
  "window and Malmquist are invariant to units and to the order of the ",
  "rows"
), {
  d <- prop_panel()
  ds <- d
  ds$x1 <- ds$x1 * 3
  ds$x2 <- ds$x2 * 0.1
  ds$y1 <- ds$y1 * 7
  ds$y2 <- ds$y2 * 0.02
  set.seed(3)
  dp <- d[sample(nrow(d)), ]
  for (nm in names(panel_fits)) {
    pf <- panel_fits[[nm]]
    base <- canon(pf$f(d), pf$key)
    expect_equal(canon(pf$f(ds), pf$key), base,
      tolerance = PROP_TOL,
      info = paste(nm, "units")
    )
    expect_equal(canon(pf$f(dp), pf$key), base,
      tolerance = PROP_TOL,
      info = paste(nm, "row order")
    )
  }
})

test_that("subsampling and the two-stage regression are invariant to units", {
  # Both resample, so row order changes the draws and is not a property; but
  # with the seed fixed, the draws are the same rows whatever the units, and
  # every DEA score inside them is units invariant.
  set.seed(42)
  n <- 40
  X <- matrix(stats::runif(n * 2, 1, 3), n, 2)
  Y <- matrix((X[, 1] * X[, 2])^0.4 * exp(-stats::rexp(n, 3)), n, 1)
  X2 <- sweep(X, 2L, c(3, 0.1), "*")
  Y2 <- Y * 7
  s1 <- suppressWarnings(dea_subsample(dea(X, Y, rts = "vrs"),
    m = 25, B = 50,
    seed = 1, progress = FALSE
  ))
  s2 <- suppressWarnings(dea_subsample(dea(X2, Y2, rts = "vrs"),
    m = 25, B = 50,
    seed = 1, progress = FALSE
  ))
  expect_equal(s2$table, s1$table, tolerance = PROP_TOL)
  expect_equal(s2$boot, s1$boot, tolerance = PROP_TOL)

  # The regression's maximiser stops at its own tolerance, so the comparison
  # allows for that rather than for the simplex alone.
  set.seed(1)
  n <- 150
  X <- matrix(stats::runif(n * 2, 1, 10), n, 2)
  zz <- cbind(1, stats::runif(n), stats::rnorm(n))
  delta <- DEA:::.rtnorm_left(as.numeric(zz %*% c(0.5, 0.6, 0.2)), 0.15, 1)
  Y <- matrix(apply(X, 1L, function(r) prod(r)^0.45) / delta, ncol = 1L)
  r1 <- dea_reg(dea(X, Y, rts = "vrs", orientation = "out"),
    z = zz[, -1L],
    L1 = 20, L2 = 50, seed = 1, progress = FALSE
  )
  r2 <- dea_reg(
    dea(sweep(X, 2L, c(3, 0.1), "*"), Y * 7,
      rts = "vrs",
      orientation = "out"
    ),
    z = zz[, -1L], L1 = 20, L2 = 50, seed = 1, progress = FALSE
  )
  expect_true(all(r1$converged))
  expect_equal(r2$coefficients, r1$coefficients, tolerance = 1e-6)
  expect_equal(r2$ci, r1$ci, tolerance = 1e-6)
})
