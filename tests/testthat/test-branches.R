# Issue 8, B9: tests for the branches that covr found no test reaching. Each
# block names the file whose branch it covers. Purely defensive errors (LP
# fallback ladders, switch() defaults, guards a public call cannot reach) are
# left uncovered on purpose; the PR lists them.

s <- dea_sim(30, 2, 1, seed = 1)
X <- s$x
Y <- s$y

test_that("utils.R: malformed x and y are refused with the reason", {
  # A zero-column matrix used to stop with R's own message about dimnames.
  expect_error(dea(X, Y[, 0, drop = FALSE]), "`y` has no columns", fixed = TRUE)
  expect_error(dea(X[, 0, drop = FALSE], Y), "`x` has no columns", fixed = TRUE)
  expect_error(dea(as.data.frame(X)[, character(0)], Y), "`x` has no columns",
    fixed = TRUE
  )
  expect_error(dea_undesirable(X, Y, bad = Y[, 0, drop = FALSE]),
    "`bad` has no columns",
    fixed = TRUE
  )
  d <- data.frame(a = X[, 1], b = X[, 2], y = Y[, 1])
  expect_error(dea(~a, Y), "given as a formula, which needs `data`",
    fixed = TRUE
  )
  expect_error(dea(y ~ a, ~y, data = d), "ONE-sided formula", fixed = TRUE)
  expect_error(dea(~0, ~y, data = d), "`x` selected no variables", fixed = TRUE)
  expect_error(dea(list(1, 2), Y), "must be a matrix, data frame", fixed = TRUE)
  expect_error(dea(matrix(1i, 30, 2), Y), "is complex, not numeric",
    fixed = TRUE
  )
  expect_error(dea(X[0, , drop = FALSE], Y[0, , drop = FALSE]),
    "No DMUs supplied",
    fixed = TRUE
  )
  expect_error(dea(X, Y, orientation = c("out", "in")),
    "`orientation` must be a single value; got 2",
    fixed = TRUE
  )
  expect_error(dea(X, Y, rts = 1), "`rts` must be one of", fixed = TRUE)
})

test_that("utils.R: evaluated DMUs are checked apart from the reference set", {
  Xn <- X
  Xn[1, 1] <- -1
  expect_error(dea(Xn, Y, xref = X, yref = Y),
    "Negative values in the evaluated",
    fixed = TRUE
  )
  expect_error(dea_mult(rbind(X, c(0, 1)), rbind(Y, 1), xref = X, yref = Y),
    "every value must be strictly positive",
    fixed = TRUE
  )
})

test_that("methods.R: efficiency(type = 'score') for sbm, ddf and mult", {
  sb <- dea_sbm(X, Y)
  expect_identical(efficiency(sb, "score"), sb$eff)
  di <- dea_ddf(X, Y, direction = "in")
  expect_equal(efficiency(di, "score"), 1 - di$eff)
  do <- dea_ddf(X, Y, direction = "out")
  expect_equal(efficiency(do, "score"), 1 / (1 + do$eff))
  mu <- dea_mult(X, Y)
  sc <- efficiency(mu, "score")
  expect_identical(sc, mu$eff)
  expect_true(all(sc > 0 & sc <= 1 + 1e-9))
})

test_that(paste0(
  "methods.R: fitted() projects ddf, sbm, additive and output-oriented ",
  "fits"
), {
  # Along g, then the slack left there (1.2.0); without slacks, along g only.
  di <- dea_ddf(X, Y)
  fd <- fitted(di)
  expect_equal(fd[, 1:2], X - di$eff * di$g[, 1:2] - di$slack_x,
    ignore_attr = TRUE
  )
  expect_equal(fd[, 3], Y[, 1] + di$eff * di$g[, 3] + di$slack_y[, 1],
    ignore_attr = TRUE
  )
  expect_true(any(di$slack_x != 0) || any(di$slack_y != 0))
  dn <- dea_ddf(X, Y, slack = FALSE)
  fn <- fitted(dn)
  expect_equal(fn[, 1:2], X - dn$eff * dn$g[, 1:2], ignore_attr = TRUE)
  expect_equal(fn[, 3], Y[, 1] + dn$eff * dn$g[, 3], ignore_attr = TRUE)
  for (f in list(dea_sbm(X, Y), dea_add(X, Y))) {
    p <- fitted(f)
    expect_equal(p[, 1:2], X - f$slack_x, ignore_attr = TRUE)
    expect_equal(p[, 3], Y[, 1] + f$slack_y[, 1], ignore_attr = TRUE)
  }
  # Output orientation scales only the discretionary output.
  y2 <- cbind(Y, z = Y[, 1] * 2)
  nd <- suppressMessages(dea_nd(X, y2,
    nd_y = c(FALSE, TRUE),
    orientation = "out"
  ))
  p <- fitted(nd)
  expect_equal(p[, "z"], y2[, "z"] + nd$slack_y[, 2], ignore_attr = TRUE)
  expect_equal(p[, 3], y2[, 1] * nd$eff + nd$slack_y[, 1], ignore_attr = TRUE)
})

test_that("methods.R: peers(), multipliers() and price/cross natural values", {
  f <- dea(X, Y)
  p <- peers(f, threshold = 2)
  expect_identical(nrow(p), 0L)
  expect_named(p, c("dmu", "peer", "lambda"))
  m <- multipliers(dea(X, Y, rts = "vrs", multipliers = TRUE))
  expect_identical(colnames(m), c("v_x1", "v_x2", "u_y1", "u0"))
  co <- dea_cost(X, Y, w = c(1, 2))
  expect_identical(efficiency(co, "natural"), co$eff)
  expect_identical(efficiency(co, "overall"), co$eff)
  cr <- dea_cross(X, Y)
  expect_identical(efficiency(cr, "natural"), cr$eff)
})

test_that("methods.R: print() and summary() report what a fit has", {
  # DMU 2 scores 1 radially but has an input slack.
  w <- suppressWarnings(dea(rbind(c(1, 1), c(2, 1), c(1, 2)), matrix(1, 3, 1),
    rts = "crs"
  ))
  expect_true(any(grepl("score 1 radially, but", capture.output(print(w)))))
  out <- capture.output(print(dea(X, Y, rts = "vrs", orientation = "out")))
  expect_true(any(grepl("VRS, output orientation", out, fixed = TRUE)))
  ext <- suppressWarnings(dea(X, Y,
    xref = X[1:20, ],
    yref = Y[1:20, , drop = FALSE]
  ))
  expect_true(any(grepl(
    "EXTERNAL reference set of 20",
    capture.output(print(ext))
  )))
  sup <- suppressWarnings(dea(X, Y,
    rts = "vrs", super = TRUE,
    orientation = "out"
  ))
  expect_true(any(grepl("^NOT SOLVED: ", capture.output(print(sup)))))
  expect_true(any(grepl(
    "self-appraisal excluded",
    capture.output(print(dea_cross(X, Y, self = FALSE)))
  )))
  pr <- dea_profit(X, Y, w = c(1, 1), r = 3)
  expect_true(any(grepl("observed", capture.output(summary(pr)))))
  # A ddf summary draws its density down to 0, not 1.
  expect_true(length(capture.output(summary(dea_ddf(X, Y)))) > 5)
  # With fewer than two finite scores there is no density to draw.
  expect_identical(.dea_density(c(1, NA), 1)$bw, NA_real_)
})

test_that("ddf.R and weakdisp.R: a malformed direction is refused", {
  expect_error(dea_ddf(X, Y, direction = list(1, 1, 1)),
    "`direction` must be one of",
    fixed = TRUE
  )
  expect_error(dea_ddf(X, Y, direction = c(1, Inf, 1)),
    "`direction` contains non-finite values",
    fixed = TRUE
  )
  b <- Y[, 1] * stats::runif(30, 0.2, 3)
  expect_error(dea_weak(X, Y, bad = b, direction = matrix(1, 3, 3)),
    "must be 30 x 4",
    fixed = TRUE
  )
  expect_error(dea_weak(X, Y, bad = b, direction = list(1)),
    "`direction` must be \"goods_bads\"",
    fixed = TRUE
  )
  expect_error(dea_weak(X, Y, bad = b, direction = c(1, 1, Inf, 1)),
    "`direction` contains non-finite values",
    fixed = TRUE
  )
  # A matrix direction is the same model as the same vector in every row.
  g <- c(0, 0, 1, 1)
  expect_equal(
    dea_weak(X, Y, bad = b, direction = matrix(g, 30, 4, byrow = TRUE))$eff,
    dea_weak(X, Y, bad = b, direction = g)$eff
  )
})

test_that("price.R: prices in every accepted shape, and the refusals", {
  ref <- dea_cost(X, Y, w = c(1, 2))$eff
  expect_equal(dea_cost(X, Y, w = matrix(c(1, 2), 1, 2))$eff, ref)
  x1 <- X[, 1, drop = FALSE]
  expect_equal(dea_cost(x1, Y, w = rep(2, 30))$eff, dea_cost(x1, Y, w = 2)$eff)
  expect_error(dea_cost(X, Y, w = NULL), "`w` is required", fixed = TRUE)
  expect_error(dea_cost(X, Y, w = list(1, 2)), "`w` must be a numeric vector",
    fixed = TRUE
  )
  expect_error(dea_cost(X, Y, w = matrix(1, 3, 2)),
    "`w` is 3 x 2 but must be 30 x 2",
    fixed = TRUE
  )
})

test_that(paste0(
  "weights.R: wr_ratio(), wr_linear() and the cone check their ",
  "arguments"
), {
  expect_error(wr_ratio("v", 1, 2, lower = 3, upper = 1),
    "lower = 3 is above upper = 1",
    fixed = TRUE
  )
  expect_error(wr_linear(v = c(1, -1), rhs = NA),
    "`rhs` must be one finite number",
    fixed = TRUE
  )
  expect_error(dea_wr(X, Y, restrict = wr_linear(v = c(0, 0))),
    "Restriction 1 has no non-zero coefficient",
    fixed = TRUE
  )
  expect_error(dea_wr(X, Y, restrict = wr_ratio("v", 1, 5, lower = 0.5)),
    "refers to v[5] but there are only 2",
    fixed = TRUE
  )
  expect_error(dea_cone(X, Y, A = matrix(c(1, NA), 1, 2)),
    "`A` contains missing or non-finite values",
    fixed = TRUE
  )
})

test_that("undesirable.R: one translation constant per bad output", {
  B <- cbind(b1 = Y[, 1] * 0.3, b2 = Y[, 1] * 0.2 + 0.1)
  f <- dea_undesirable(X, Y,
    bad = B, method = "translate", rts = "vrs",
    trans = c(5, 6)
  )
  expect_equal(unname(f$bad_trans), c(5, 6))
  # Under vrs the score does not depend on the constants (Seiford and Zhu).
  g <- dea_undesirable(X, Y,
    bad = B, method = "translate", rts = "vrs",
    trans = 9
  )
  expect_equal(f$eff, g$eff, tolerance = 1e-9)
})

test_that("categorical.R, nondiscretionary.R, panel.R: argument checks", {
  d <- data.frame(x1 = X[, 1], x2 = X[, 2], y = Y[, 1], k = rep(1:3, 10))
  a <- dea_categorical(c("x1", "x2"), "y", category = "k", data = d)
  b <- dea_categorical(X, Y, category = d$k)
  expect_equal(a$eff, b$eff, ignore_attr = TRUE)
  expect_error(dea_categorical(X, Y, category = "zz", data = d),
    "column \"zz\" not found",
    fixed = TRUE
  )
  expect_error(dea_categorical(X, Y, category = c(Inf, d$k[-1])),
    "`category` contains non-finite values",
    fixed = TRUE
  )
  expect_error(dea_nd(X, Y, nd_x = c(TRUE, NA)), "`nd_x` contains NA",
    fixed = TRUE
  )
  expect_error(
    dea_panel(X, Y[1:10, , drop = FALSE],
      id = 1:30,
      period = rep(1:3, 10)
    ),
    "`x` has 30 rows and `y` has 10",
    fixed = TRUE
  )
  expect_error(dea_panel(X, Y, id = y ~ x1, period = ~k, data = d),
    "`id` must be a ONE-sided formula",
    fixed = TRUE
  )
  expect_error(dea_panel(X, Y, id = "zz", period = "k", data = d),
    "`id`: column \"zz\" not found",
    fixed = TRUE
  )
})

test_that("panel.R, malmquist.R: unbalanced panels and pairs with no overlap", {
  pu <- dea_panel(X[1:29, ], Y[1:29, , drop = FALSE],
    id = rep(1:10, 3)[1:29],
    period = rep(1:3, each = 10)[1:29]
  )
  expect_true(any(grepl("DMUs per period: 1=10  2=10  3=9",
    capture.output(print(pu)),
    fixed = TRUE
  )))
  expect_true(any(grepl("observation(s) not matched",
    capture.output(summary(pu)),
    fixed = TRUE
  )))
  pn <- dea_panel(X, Y, id = 1:30, period = rep(1:3, each = 10))
  w <- character(0)
  expect_error(withCallingHandlers(dea_malmquist(pn), warning = function(e) {
    w <<- c(w, conditionMessage(e))
    invokeRestart("muffleWarning")
  }), "No period pair had a DMU observed")
  expect_identical(length(w), 2L)
  expect_match(w[1], "No DMU is observed in both 1 and 2", fixed = TRUE)
  # One pair with no overlap is skipped with a warning; the other is kept.
  pg <- dea_panel(X, Y, id = c(1:10, 1:10, 11:20), period = rep(1:3, each = 10))
  m <- expect_warning(dea_malmquist(pg), "No DMU is observed in both 2 and 3")
  expect_true(all(m$table$period_from == 1))
})

test_that("malmquist.R: print() counts infeasible mixed distances", {
  p2 <- dea_panel(rbind(X, X), rbind(Y, Y * 3),
    id = rep(1:30, 2),
    period = rep(1:2, each = 30)
  )
  m <- suppressWarnings(dea_malmquist(p2, rts = "vrs"))
  expect_gt(sum(m$infeasible), 0)
  expect_true(any(grepl(
    "infeasible mixed distances",
    capture.output(print(m))
  )))
})

test_that("boot.R, subsample.R, rtstest.R, twostage.R: refusals and progress", {
  f <- dea(X, Y)
  expect_error(dea_boot(list(a = 1), B = 10), "must be a fit from dea()",
    fixed = TRUE
  )
  expect_error(dea_boot(f, B = 10, alpha = 2), "`alpha` must be in (0, 1)",
    fixed = TRUE
  )
  expect_error(dea_reg(list(), z = 1), "`object` must be a fit from dea()",
    fixed = TRUE
  )
  expect_true(length(capture.output(dea_boot(f,
    B = 4, progress = TRUE,
    seed = 1
  ))) > 0)
  expect_true(length(capture.output(suppressWarnings(
    dea_subsample(f, B = 4, progress = TRUE, seed = 1)
  ))) > 0)
  expect_true(length(capture.output(suppressWarnings(
    dea_rts_test(X, Y, B = 4, progress = TRUE, seed = 1)
  ))) > 0)
  fo <- dea(X, Y, orientation = "out")
  out <- capture.output(r <- dea_reg(fo,
    z = X[, 1], L1 = 4, L2 = 4,
    progress = TRUE, seed = 1
  ))
  expect_true(any(grepl("4/4", out, fixed = TRUE)))
})

test_that("ladder.R: print() points to the rest of a long ladder", {
  s2 <- dea_sim(40, 1, 1, seed = 2)
  f <- dea(s2$x, s2$y, rts = "vrs")
  l <- dea_ladder(f, which.min(f$eff))
  expect_gt(nrow(l$table), 10L)
  expect_true(any(grepl(
    paste0(
      "... ", nrow(l$table) - 10L,
      " further rung(s) in $table"
    ),
    capture.output(print(l)),
    fixed = TRUE
  )))
})

test_that("partial.R: print() reports DMUs with no comparable unit", {
  f <- suppressWarnings(dea_orderm(X, Y,
    m = 5, xref = X[1:3, ] * 2,
    yref = Y[1:3, , drop = FALSE] / 2
  ))
  expect_true(any(is.na(f$eff)))
  expect_true(any(grepl(
    "NOT SOLVED: .* had no comparable unit",
    capture.output(print(f))
  )))
})

test_that("sim.R: frontier_par is checked for the CES frontier", {
  expect_error(dea_sim(20, 2, 1, frontier = "ces", frontier_par = c(1, 2)),
    "rho, a single finite number",
    fixed = TRUE
  )
})

# ---- methods.R: price and cross methods ---------------------------------

test_that("print.dea_price reports an external reference and unsolved DMUs", {
  s <- dea_sim(30, 2, 1, seed = 1)
  co <- suppressWarnings(dea_cost(s$x, s$y,
    w = c(1, 2),
    xref = s$x[1:5, ],
    yref = s$y[1:5, , drop = FALSE]
  ))
  out <- capture.output(print(co))
  expect_true(any(grepl("EXTERNAL reference set of 5 DMUs", out)))
  expect_true(any(grepl("^NOT SOLVED: [0-9]+ DMU", out)))
})

test_that("efficiency(<dea_price>, 'allocative') is cost over technical", {
  s <- dea_sim(30, 2, 1, seed = 1)
  co <- dea_cost(s$x, s$y, w = c(1, 2))
  al <- efficiency(co, "allocative")
  expect_length(al, 30)
  expect_true(all(al > 0 & al <= 1 + 1e-8))
})

test_that("dea_cross own and maverick refuse an external reference set", {
  s <- dea_sim(30, 2, 1, seed = 1)
  ce <- suppressWarnings(dea_cross(s$x, s$y,
    xref = s$x[1:20, ],
    yref = s$y[1:20, , drop = FALSE]
  ))
  expect_error(efficiency(ce, "own"), "own DEA score needs each rated DMU")
  expect_error(efficiency(ce, "maverick"), "maverick index needs each rated")
})

test_that("multipliers(<dea_cross>) carries u0 under VRS", {
  s <- dea_sim(30, 2, 1, seed = 1)
  cr <- dea_cross(s$x, s$y, rts = "vrs", secondary = "none")
  expect_identical(
    colnames(multipliers(cr)),
    c("v_x1", "v_x2", "u_y1", "u0")
  )
})

# ---- subsample.R / rtstest.R: grid shorter than the window -------------

test_that(paste0(
  "a grid shorter than the volatility window narrows the window, with a ",
  "warning"
), {
  warnings_of <- function(expr) {
    w <- character()
    withCallingHandlers(expr, warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    })
    w
  }
  s <- dea_sim(40, 1, 1, seed = 3)
  f <- dea(s$x, s$y, rts = "vrs")
  msg <- "too short for a window of 3; the volatility rule used a window of 1"
  w <- warnings_of(dea_subsample(f,
    m_grid = c(20, 25, 30), B = 20,
    B_select = 20, window = 3, seed = 1
  ))
  expect_true(any(grepl(msg, w, fixed = TRUE)))
  w <- warnings_of(dea_rts_test(s$x, s$y,
    m_grid = c(20, 25, 30), B = 20,
    B_select = 20, window = 3, seed = 1
  ))
  expect_true(any(grepl(msg, w, fixed = TRUE)))
})

test_that("plot() of an unweighted additive fit uses a lower bound of 0", {
  s <- dea_sim(40, 2, 1, seed = 3) # p > 1, so plot() draws the scores
  a <- dea_add(s$x, s$y, measure = "unweighted")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_no_error(plot(a))
})
