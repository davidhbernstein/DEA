# B3: the domination screen (.dea_screen()) drops reference columns that
# another column dominates. These tests refit with the screen switched off
# (every column kept) and require the same answer: every non-numeric output,
# `efficient`, `status` and the peer sets identical, and every number equal
# to solver tolerance -- the screen changes the simplex's path, not its
# optimum, so the last bits can move (see the note at .dea_screen()).

screen_off <- function(expr) {
  local_mocked_bindings(.dea_screen = function(X, Y) seq_len(nrow(X)))
  expr
}

SCREEN_TOL <- 1e-7
SCREEN_SKIP <- c("total_time", "call")

expect_same_output <- function(b, a, lab) {
  if (is.data.frame(a) || (is.list(a) && !is.null(names(a)))) {
    expect_identical(names(b), names(a), label = lab)
    for (k in setdiff(names(a), SCREEN_SKIP)) {
      expect_same_output(
        b[[k]], a[[k]], paste(lab, k)
      )
    }
  } else if (is.double(a)) {
    expect_equal(b, a, tolerance = SCREEN_TOL, label = lab)
  } else {
    expect_identical(b, a, label = lab)
  }
}

expect_same_peers <- function(b, a, lab) {
  pa <- peers(a)
  pb <- peers(b)
  expect_identical(pb[, c("dmu", "peer")], pa[, c("dmu", "peer")],
    label = paste(lab, "peers")
  )
}

test_that(".dea_screen() keeps exactly the undominated rows", {
  set.seed(3)
  n <- 120
  X <- matrix(sample(1:4, 2 * n, TRUE), n, 2)
  Y <- matrix(sample(1:4, n, TRUE), n, 1)
  X[2, ] <- X[1, ]
  Y[2, ] <- Y[1, ] # an exact duplicate
  brute <- which(!vapply(seq_len(n), function(j) {
    any(vapply(seq_len(n), function(k) {
      all(X[k, ] <= X[j, ]) && all(Y[k, ] >= Y[j, ]) &&
        (any(X[k, ] < X[j, ]) || any(Y[k, ] > Y[j, ]))
    }, logical(1)))
  }, logical(1)))
  expect_identical(.dea_screen(X, Y), brute)
  expect_true(length(brute) < n)
  # Neither copy of an undominated duplicate dominates the other.
  if (1L %in% brute) expect_true(2L %in% brute)
  expect_identical(.dea_screen(X[1, , drop = FALSE], Y[1, , drop = FALSE]), 1L)
})

test_that(".dea_screen() drops rows whose dominators are dominated too", {
  # Chains: each row is dominated by the one before it, and only the head of
  # each chain survives. Comparing with kept rows alone has to drop them all.
  brute <- function(X, Y) {
    n <- nrow(X)
    which(!vapply(seq_len(n), function(j) {
      any(vapply(seq_len(n), function(k) {
        all(X[k, ] <= X[j, ]) && all(Y[k, ] >= Y[j, ]) &&
          (any(X[k, ] < X[j, ]) || any(Y[k, ] > Y[j, ]))
      }, logical(1)))
    }, logical(1)))
  }
  X <- cbind(c(1, 2, 3, 4, 2, 3), c(1, 2, 3, 4, 1, 1))
  Y <- cbind(c(4, 3, 2, 1, 5, 4))
  expect_identical(.dea_screen(X, Y), brute(X, Y))
  set.seed(11)
  for (k in 1:40) {
    n <- sample(c(10, 40, 90), 1)
    p <- sample(1:3, 1)
    q <- sample(1:2, 1)
    X <- matrix(sample(1:3, n * p, TRUE), n, p)
    Y <- matrix(sample(1:3, n * q, TRUE), n, q)
    if (k %% 2 == 0) {
      X <- matrix(runif(n * p), n, p)
      Y <- matrix(runif(n * q), n, q)
      X[2:4, ] <- X[1, ]
      Y[2:4, ] <- Y[1, ]
    }
    expect_identical(.dea_screen(X, Y), brute(X, Y), label = paste("case", k))
  }
})

test_that("dea() gives the same answer with and without the screen", {
  for (pq in list(c(2, 1), c(5, 3))) {
    for (s in 1) {
      d <- dea_sim(100, pq[1], pq[2], seed = s)
      expect_lt(length(.dea_screen(d$x, d$y)), 100) # the screen bites
      for (rts in c("crs", "vrs", "nirs", "ndrs")) {
        for (ori in c("in", "out")) {
          lab <- paste(pq[1], pq[2], s, rts, ori)
          a <- screen_off(dea(d$x, d$y, rts = rts, orientation = ori))
          b <- dea(d$x, d$y, rts = rts, orientation = ori)
          expect_same_output(b, a, lab)
          expect_same_peers(b, a, lab)
        }
      }
    }
  }
})

test_that(paste0(
  "the other dea() settings give the same answer with and without the ",
  "screen"
), {
  d <- dea_sim(80, 3, 2, seed = 4)
  calls <- list(
    no_slack = function() dea(d$x, d$y, rts = "vrs", slack = FALSE),
    multipliers = function() dea(d$x, d$y, rts = "vrs", multipliers = TRUE),
    xref = function() {
      dea(d$x[1:30, ], d$y[1:30, ],
        xref = d$x,
        yref = d$y, rts = "vrs"
      )
    },
    no_scaling = function() {
      dea(d$x, d$y,
        rts = "crs", orientation = "out",
        scaling = FALSE
      )
    },
    super = function() dea(d$x, d$y, rts = "crs", super = TRUE)
  )
  for (nm in names(calls)) {
    a <- screen_off(calls[[nm]]())
    b <- calls[[nm]]()
    expect_same_output(b, a, nm)
    if (!is.null(a$lambda)) expect_same_peers(b, a, nm)
  }
})

test_that(paste0(
  "estimators built on dea() give the same answer with and without the ",
  "screen"
), {
  d <- dea_sim(60, 2, 2, seed = 6)
  z <- 0.2 + 0.5 * d$y[, 1] + stats::runif(60, 0, 0.3)
  calls <- list(
    nd = function() dea_nd(d$x, d$y, nd_x = 2, rts = "vrs"),
    categorical = function() {
      suppressWarnings(
        dea_categorical(d$x, d$y,
          category = rep(1:3, length.out = 60),
          rts = "vrs"
        )
      )
    },
    undesirable = function() {
      dea_undesirable(d$x, d$y,
        bad = z,
        method = "translate"
      )
    },
    cone = function() dea_cone(d$x, d$y, A = diag(2), rts = "vrs"),
    rts = function() dea_rts(d$x, d$y),
    rts_test = function() {
      suppressWarnings(dea_rts_test(d$x, d$y,
        m_grid = c(30, 40, 50),
        B = 10, B_select = 10, window = 3, seed = 1
      ))
    },
    subsample = function() {
      suppressWarnings(
        dea_subsample(dea(d$x, d$y, rts = "vrs"),
          m = 40, B = 20, seed = 1,
          progress = FALSE
        )
      )
    }
  )
  for (nm in names(calls)) {
    expect_same_output(
      calls[[nm]](),
      screen_off(calls[[nm]]()), nm
    )
  }

  set.seed(5)
  pn <- data.frame(id = rep(paste0("u", 1:15), 3), t = rep(1:3, each = 15))
  pn$x1 <- stats::runif(45, 1, 3)
  pn$x2 <- stats::runif(45, 1, 3)
  pn$y1 <- (pn$x1 * pn$x2)^0.4 * exp(-stats::rexp(45, 3)) * (1 + 0.05 * pn$t)
  pcalls <- list(
    # Two mixed-period programs are infeasible under vrs on these data, with
    # or without the screen, and dea_malmquist() says so; that warning is not
    # what this test is about.
    malmquist = function() {
      suppressWarnings(
        dea_malmquist(cbind(pn$x1, pn$x2), cbind(pn$y1),
          id = pn$id,
          period = pn$t, rts = "vrs"
        )
      )
    },
    window = function() {
      dea_window(cbind(pn$x1, pn$x2), cbind(pn$y1),
        id = pn$id,
        period = pn$t, width = 2
      )
    }
  )
  for (nm in names(pcalls)) {
    expect_same_output(
      pcalls[[nm]](),
      screen_off(pcalls[[nm]]()), nm
    )
  }
})
