# Order-m and order-alpha partial frontiers.
#
# The closed form is the claim worth testing hardest: it replaces the Monte
# Carlo approximation every other implementation uses, so it is checked
# against brute force, and its two limits are checked against dea(rts = "fdh")
# EXACTLY, because they share the ratio code and any difference is a bug.

brute_ratios <- function(x, y, i, orientation) {
  if (orientation == "in") {
    D <- which(apply(y, 1, function(r) all(r >= y[i, ])))
    apply(x[D, , drop = FALSE], 1, function(z) max(z / x[i, ]))
  } else {
    D <- which(apply(x, 1, function(r) all(r <= x[i, ])))
    apply(y[D, , drop = FALSE], 1, function(z) min(z / y[i, ]))
  }
}

test_that("the limits are the FDH score exactly, in both orientations", {
  s <- dea_sim(120, p = 2, q = 2, seed = 4)
  for (o in c("in", "out")) {
    fdh <- dea(s$x, s$y, rts = "fdh", orientation = o)$eff
    expect_equal(unname(dea_orderm(s$x, s$y, m = 1e6, orientation = o)$eff),
      unname(fdh),
      tolerance = 1e-12
    )
    a1 <- dea_orderalpha(s$x, s$y, alpha = 1, orientation = o)
    expect_equal(unname(a1$eff), unname(fdh), tolerance = 1e-12)
    expect_equal(unname(a1$fdh), unname(fdh), tolerance = 1e-12)
  }
})

test_that("the closed form is the expectation Monte Carlo approximates", {
  s <- dea_sim(80, p = 2, q = 1, seed = 7)
  set.seed(1)
  for (o in c("in", "out")) {
    f <- dea_orderm(s$x, s$y, m = 10, orientation = o)
    for (i in 1:4) {
      r <- brute_ratios(s$x, s$y, i, o)
      draws <- replicate(20000, {
        z <- sample(r, 10, replace = TRUE)
        if (o == "in") min(z) else max(z)
      })
      # Monte Carlo standard error is well under 0.003 here.
      expect_equal(unname(f$eff[i]), mean(draws), tolerance = 0.01)
    }
    # m = 1 is the plain mean of the comparable units' ratios.
    m1 <- dea_orderm(s$x, s$y, m = 1, orientation = o)
    expect_equal(unname(m1$eff[1:4]),
      vapply(
        1:4, function(i) mean(brute_ratios(s$x, s$y, i, o)),
        numeric(1)
      ),
      tolerance = 1e-12
    )
  }
})

test_that("order-alpha is the conditional quantile by definition", {
  s <- dea_sim(80, p = 2, q = 1, seed = 7)
  # Exact rationals: with k ratios, F jumps by 1/k, and a floating-point
  # 1 - alpha landing a hair below l/k once made the reference -- not the
  # implementation -- pick the wrong rank.
  for (o in c("in", "out")) {
    for (al in c(0.5, 0.9, 0.95)) {
      f <- dea_orderalpha(s$x, s$y, alpha = al, orientation = o)
      for (i in 1:5) {
        r <- sort(brute_ratios(s$x, s$y, i, o))
        k <- length(r)
        ref <- if (o == "in") {
          r[which(seq_len(k) / k > 1 - al + 1e-12)[1]]
        } else {
          r[utils::tail(which((k - seq_len(k) + 1) / k > 1 - al + 1e-12), 1)]
        }
        expect_equal(unname(f$eff[i]), ref, tolerance = 1e-12)
      }
    }
  }
})

test_that("scores move monotonically toward the full frontier", {
  s <- dea_sim(100, p = 2, q = 1, seed = 2)
  a <- dea_orderm(s$x, s$y, m = 5)$eff
  b <- dea_orderm(s$x, s$y, m = 50)$eff
  f <- dea(s$x, s$y, rts = "fdh")$eff
  expect_true(all(a >= b - 1e-12) && all(b >= f - 1e-12))
  ao <- dea_orderm(s$x, s$y, m = 5, orientation = "out")$eff
  bo <- dea_orderm(s$x, s$y, m = 50, orientation = "out")$eff
  expect_true(all(ao <= bo + 1e-12))
  # And in alpha.
  expect_true(all(dea_orderalpha(s$x, s$y, alpha = 0.8)$eff >=
    dea_orderalpha(s$x, s$y, alpha = 0.99)$eff - 1e-12))
})

test_that("one gross outlier moves the partial scores far less than FDH", {
  s <- dea_sim(150, p = 2, q = 1, seed = 4)
  x2 <- s$x
  x2[1, ] <- x2[1, ] / 10
  moved <- function(f) mean(abs(f(x2, s$y) - f(s$x, s$y))[-1])
  full <- moved(function(x, y) dea(x, y, rts = "fdh")$eff)
  om <- moved(function(x, y) dea_orderm(x, y, m = 25)$eff)
  oa <- moved(function(x, y) dea_orderalpha(x, y, alpha = 0.95)$eff)
  expect_lt(om, full / 2)
  expect_lt(oa, full / 10)
})

test_that("units invariant, permutation invariant, and named", {
  s <- dea_sim(60, p = 2, q = 2, seed = 9)
  f <- dea_orderm(s$x, s$y, m = 10)
  g <- dea_orderm(sweep(s$x, 2, c(1000, 0.01), "*"), s$y * 7, m = 10)
  expect_equal(f$eff, g$eff, tolerance = 1e-12)
  pm <- sample(60)
  h <- dea_orderm(s$x[pm, ], s$y[pm, ], m = 10)
  expect_equal(unname(h$eff), unname(f$eff[pm]), tolerance = 1e-12)
  expect_equal(names(f$eff), f$dmu)
})

test_that("an external reference set reports units with nothing comparable", {
  s <- dea_sim(60, p = 1, q = 1, seed = 3)
  top <- order(s$y[, 1])[1:20]
  f <- suppressWarnings(dea_orderm(s$x, s$y,
    m = 10,
    xref = s$x[top, , drop = FALSE],
    yref = s$y[top, , drop = FALSE]
  ))
  expect_true(any(f$status == 2L))
  expect_true(all(is.na(f$eff[f$status == 2L])))
  expect_warning(dea_orderm(s$x, s$y,
    m = 10, xref = s$x[top, , drop = FALSE],
    yref = s$y[top, , drop = FALSE]
  ))
})

test_that("arguments are validated and the methods run", {
  s <- dea_sim(40, p = 1, q = 1, seed = 1)
  expect_error(dea_orderm(s$x, s$y, m = 0), "at least 1")
  expect_error(dea_orderm(s$x, s$y, m = 2.5), "whole number")
  expect_error(dea_orderalpha(s$x, s$y, alpha = 0), "\\(0, 1\\]")
  expect_error(dea_orderalpha(s$x, s$y, alpha = 1.1), "\\(0, 1\\]")
  f <- dea_orderm(s$x, s$y, m = 10)
  expect_output(print(f), "order-m frontier, m = 10")
  expect_output(summary(f), "fdh")
  expect_equal(efficiency(f), f$eff)
  expect_equal(nobs(f), 40L)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_s3_class(plot(f), "data.frame")
})

test_that("efficiency(type = 'score') puts partial frontiers on input scale", {
  # Issue 21, R2: the method ignored `type`, so an output-oriented fit
  # returned phi (0.93 to 3.48 here, larger worse) as its "score".
  s <- dea_sim(40, 2, 1, seed = 1)
  for (est in c("orderm", "orderalpha")) {
    f_in <- if (est == "orderm") {
      dea_orderm(s$x, s$y, m = 10)
    } else {
      dea_orderalpha(s$x, s$y)
    }
    f_out <- if (est == "orderm") {
      dea_orderm(s$x, s$y, m = 10, orientation = "out")
    } else {
      dea_orderalpha(s$x, s$y, orientation = "out")
    }
    expect_identical(efficiency(f_in, type = "score"), f_in$eff, info = est)
    expect_identical(efficiency(f_out, type = "score"), 1 / f_out$eff,
      info = est
    )
    expect_identical(efficiency(f_in), f_in$eff, info = est)
    expect_identical(efficiency(f_out), f_out$eff, info = est)
    expect_lte(max(efficiency(f_out, type = "score"), na.rm = TRUE),
      1 / min(f_out$eff, na.rm = TRUE),
      label = est
    )
    expect_error(efficiency(f_out, type = "ratio"), "type")
  }
  # Beyond the partial frontier the score passes 1, in either orientation.
  f <- dea_orderm(s$x, s$y, m = 10, orientation = "out")
  expect_true(any(efficiency(f, type = "score") > 1))
  expect_true(any(efficiency(dea_orderm(s$x, s$y, m = 10), type = "score") > 1))
})

test_that("an FDH output score is not capped by a zero output", {
  # DMU 2 uses 3 units of input for outputs (0, 4). Only DMU 1 (input 2) and
  # DMU 2 itself use no more input, and DMU 1 makes just 1 of output 2, so
  # DMU 2 is on the FDH frontier: phi = 1. A zero output of DMU 2 places no
  # limit on its expansion, whatever the peer's value there. 1.1.0 read 0/0
  # as 0 through DMU 2 itself and scored it 0.25; DMU 3 (outputs (4, 0))
  # likewise 0.5 instead of 1.
  x <- cbind(c(2, 3, 4, 5))
  y <- cbind(c(2, 0, 4, 3), c(1, 4, 0, 2))
  f <- suppressWarnings(dea(x, y, rts = "fdh", orientation = "out"))
  expect_equal(unname(f$eff), c(1, 1, 1, 1))
  expect_true(all(f$status == 0L))
  # The order-m and order-alpha estimators share the ratios.
  expect_equal(
    unname(suppressWarnings(dea_orderalpha(x, y, alpha = 1,
      orientation = "out"
    ))$eff),
    c(1, 1, 1, 1)
  )
  expect_true(all(suppressWarnings(dea_orderm(x, y,
    m = 50,
    orientation = "out"
  ))$eff >= 1 - 1e-6))
  # An evaluated DMU with every output zero, scored against an external
  # reference set, can expand without limit: NA with status 3 (unbounded),
  # as the linear programs report it, not a score.
  x0 <- cbind(c(4, 3))
  y0 <- cbind(c(0, 2), c(0, 4))
  g <- suppressWarnings(dea(x0, y0,
    rts = "fdh", orientation = "out",
    xref = x, yref = y
  ))
  expect_true(is.na(g$eff[1]))
  expect_identical(g$status, c(3L, 0L))
  # The second, (3; 2, 4), lies outside the reference technology: DMU 1 gives
  # min(2/2, 1/4) = 0.25 and DMU 2 min(0/2, 4/4) = 0, so phi = 0.25.
  expect_equal(unname(g$eff[2]), 0.25)
  msgs <- character(0)
  withCallingHandlers(
    dea(x0, y0, rts = "fdh", orientation = "out", xref = x, yref = y),
    warning = function(w) {
      msgs <<- c(msgs, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_true(any(grepl("UNBOUNDED", msgs, fixed = TRUE)))
  h <- suppressWarnings(dea_orderalpha(x0, y0,
    alpha = 1, orientation = "out",
    xref = x, yref = y
  ))
  expect_identical(h$status, c(3L, 0L))
})
