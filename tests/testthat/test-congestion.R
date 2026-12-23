# dea_congestion(): input congestion after Fare, Grosskopf and Lovell (#8, C6).
# No installable DEA package computes it, so there is no cross-package pin;
# the checks are a hand-worked example, the program's identity with
# dea_weak()'s, its identity with dea() under strong disposability, and
# dea_sim(), whose technology has no congestion at all.

test_that("hand-worked five-DMU example: output falls past x = 3", {
  # One input, one output, vrs. Output rises to 4 at x = 3 and then falls.
  # Strong disposability lets DMUs 4 and 5 idle input, so phi_S is 4/3 and 2
  # (they could reach DMU 3's output). Held at their own input by an
  # equality, the best convex combination at x = 4 is halfway between DMUs 3
  # and 5, output 3, and at x = 5 only DMU 5 itself: phi_W = 1 for both.
  x <- c(1, 2, 3, 4, 5)
  y <- c(1, 3, 4, 3, 2)
  expect_warning(f <- dea_congestion(x, y), "Only 5 DMUs", fixed = TRUE)
  expect_equal(unname(f$phi_strong), c(1, 1, 1, 4 / 3, 2), tolerance = 1e-9)
  expect_identical(unname(f$phi_weak), c(1, 1, 1, 1, 1))
  expect_equal(unname(f$eff), c(1, 1, 1, 0.75, 0.5), tolerance = 1e-9)
  expect_identical(
    unname(f$congested_dmu),
    c(FALSE, FALSE, FALSE, TRUE, TRUE)
  )
  expect_identical(unname(f$efficient), c(TRUE, TRUE, TRUE, FALSE, FALSE))
  expect_equal(unname(f$lambda[4, ]), c(0, 0, 0.5, 0, 0.5), tolerance = 1e-9)
  # The decomposition phi_S = phi_W / C is exact.
  expect_equal(f$phi_strong, f$phi_weak / f$eff, tolerance = 1e-12)
  # With the same data rising throughout there is nothing to find.
  expect_warning(g <- dea_congestion(x, c(1, 2, 3, 4, 5)), "Only 5 DMUs",
    fixed = TRUE
  )
  expect_true(all(g$eff == 1))
})

test_that("phi_strong is dea()'s output score, phi_weak dea_weak()'s", {
  for (rts in c("vrs", "crs")) {
    for (s in 1:3) {
      d <- toy(60, 3, 2, s)
      f <- dea_congestion(d$x, d$y, rts = rts)
      info <- paste(rts, s)
      expect_identical(f$phi_strong,
        dea(d$x, d$y, rts = rts, orientation = "out", slack = FALSE)$eff,
        info = info
      )
      # Congested inputs in dea_weak()'s bad block, direction (0, y, 0).
      w <- suppressMessages(
        dea_weak(d$x[, 3, drop = FALSE], d$y,
          bad = d$x[, 1:2], rts = rts,
          technology = "fare", direction = unname(cbind(0, d$y, 0, 0))
        )
      )
      g <- dea_congestion(d$x, d$y, congested = 1:2, rts = rts)
      expect_equal(unname(g$phi_weak), unname(1 + w$eff),
        tolerance = 1e-9, info = info
      )
      # The weak technology is the smaller one.
      expect_true(all(f$phi_weak <= f$phi_strong + 1e-9), info = info)
      expect_true(all(f$eff > 0 & f$eff <= 1), info = info)
      # Holding fewer inputs fixed can only shrink congestion.
      expect_true(all(g$eff >= f$eff - 1e-9), info = info)
    }
  }
})

test_that("against dea_sim(), which has no congestion, C goes to 1 with n", {
  # dea_sim()'s technology is monotone, so the true C is 1 for every DMU.
  # The estimated weak frontier is the smaller hull, and at the edge of the
  # data it falls short; the shortfall shrinks with n.
  short <- vapply(c(50, 800), function(n) {
    s <- dea_sim(n, 2, 1, seed = 1)
    mean(1 - dea_congestion(s$x, s$y)$eff)
  }, numeric(1))
  expect_lt(short[2], short[1] / 3)
})

test_that("an external reference set of a different size", {
  d <- toy(30, 2, 1, 4)
  r <- toy(20, 2, 1, 5)
  ws <- character(0)
  f <- withCallingHandlers(dea_congestion(d$x, d$y, xref = r$x, yref = r$y),
    warning = function(w) {
      ws <<- c(ws, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  # One warning for the weak program's infeasible DMUs, one passed on from
  # dea() for the strong program's.
  weak_msg <- "dea_congestion needs a combination"
  strong_msg <- "dea needs some convex combination"
  expect_true(any(grepl(weak_msg, ws, fixed = TRUE)))
  expect_true(any(grepl(strong_msg, ws, fixed = TRUE)))
  expect_identical(dim(f$lambda), c(30L, 20L))
  expect_false(f$self_ref)
  # Under vrs the equality rows need x_o inside the reference set's hull;
  # DMUs outside it are NA with status 2, and the rest are solved.
  out <- f$status == 2L
  expect_true(any(out))
  expect_true(all(is.na(f$eff[out])))
  expect_true(all(f$status[!out] == 0L))
  expect_identical(f$phi_strong, suppressWarnings(
    dea(d$x, d$y,
      rts = "vrs", orientation = "out", slack = FALSE,
      xref = r$x, yref = r$y
    )
  )$eff)
  # A DMU of the reference set scored against it is feasible.
  e <- dea_congestion(r$x[1:10, ], r$y[1:10, , drop = FALSE],
    xref = r$x, yref = r$y
  )
  expect_true(all(e$status == 0L))
  expect_equal(unname(e$phi_weak),
    unname(dea_congestion(r$x, r$y)$phi_weak[1:10]),
    tolerance = 1e-9
  )
})

test_that("`congested` takes names or positions and refuses anything else", {
  d <- toy(30, 3, 1, 2)
  a <- dea_congestion(d$x, d$y, congested = c("x1", "x3"))
  b <- dea_congestion(d$x, d$y, congested = c(1, 3))
  expect_identical(a$eff, b$eff)
  expect_identical(a$congested, c("x1", "x3"))
  expect_error(dea_congestion(d$x, d$y, congested = "labour"), "not an input",
    fixed = TRUE
  )
  expect_error(dea_congestion(d$x, d$y, congested = 4), "from 1 to 3",
    fixed = TRUE
  )
  expect_error(dea_congestion(d$x, d$y, congested = TRUE),
    "input names, input positions",
    fixed = TRUE
  )
  expect_error(dea_congestion(d$x, d$y, rts = "nirs"), "rts", fixed = TRUE)
})

test_that("the methods read a congestion fit", {
  d <- toy(30, 2, 1, 2)
  f <- dea_congestion(d$x, d$y)
  expect_output(print(f), "Input congestion", fixed = TRUE)
  expect_identical(efficiency(f), f$eff)
  p <- fitted(f)
  expect_identical(unname(p[, 1:2]), unname(d$x))
  expect_equal(unname(p[, 3]), unname(d$y[, 1] * f$phi_weak),
    tolerance = 1e-12
  )
  expect_error(slacks(f), "does not run a second-stage slack program",
    fixed = TRUE
  )
  expect_error(dea_boot(f), "radial fit", fixed = TRUE)
  expect_s3_class(peers(f), "data.frame")
})

test_that("C is labelled congestion and is not offered as a score", {
  # DMU 2 of the toy sample below is technically inefficient and uncongested,
  # so reading C = 1 as "efficient" would be wrong.
  x <- c(1, 2, 3, 4, 5)
  y <- c(1, 1, 4, 3, 2)
  f <- suppressWarnings(dea_congestion(x, y))
  expect_equal(unname(f$congestion[2]), 1)
  expect_gt(f$phi_strong[2], 1)
  expect_error(efficiency(f, "score"), "congestion ratio", fixed = TRUE)
  expect_identical(efficiency(f), f$congestion)
  out <- capture.output(summary(f))
  expect_true(any(grepl("congestion by DMU", out, fixed = TRUE)))
  expect_false(any(grepl("efficiency by DMU", out, fixed = TRUE)))
  expect_true(any(grepl("dmu +phi_strong +phi_weak +C", out)))
  expect_match(.dea_measure_label(f), "congestion", fixed = TRUE)
  expect_match(.dea_model_label(f), "congestion", fixed = TRUE)
  # Other fits keep their heading and column.
  g <- capture.output(summary(suppressWarnings(dea(x, y))))
  expect_true(any(grepl("efficiency by DMU", g, fixed = TRUE)))
})

test_that("dea_weak() still solves its own self-referenced fits", {
  d <- toy(40, 2, 1, 9)
  b <- d$y[, 1] * 0.3 + 0.1
  for (tech in c("kuosmanen", "fare")) {
    w <- dea_weak(d$x, d$y, bad = b, technology = tech)
    expect_identical(dim(w$lambda), c(40L, 40L))
    expect_true(all(w$status == 0L))
  }
})
