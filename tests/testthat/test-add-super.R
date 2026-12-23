# dea_add(super = TRUE): the additive super-efficiency of Du, Liang and Zhu
# (2010), C3's additive half.

test_that("a hand-worked five-DMU example under vrs", {
  # A(1, 1), B(2, 3), C(4, 4), D(3, 1), E(4, 2); one input, one output.
  # Without B the frontier is the segment A-C, y = x: B moves to (2, 2) with
  # t_plus = 1, the cheaper slack (1/6 per unit against 1/4), and
  # delta = 1 / (1 - 1/3) = 3/2. Without A, every remaining DMU uses at least
  # 2: t_minus = 1 and delta = (1 + 1) / 1 = 2. Without C, no remaining DMU
  # makes more than 3: t_plus = 1 and delta = 1 / (1 - 1/4) = 4/3. D and E are
  # dominated, so they need no move: delta = 1.
  x <- c(1, 2, 4, 3, 4)
  y <- c(1, 3, 4, 1, 2)
  expect_warning(
    f <- dea_add(x, y, measure = "mip", rts = "vrs", super = TRUE),
    "Only 5 DMUs",
    fixed = TRUE
  )
  expect_equal(unname(f$super_eff), c(2, 3 / 2, 4 / 3, 1, 1),
    tolerance = 1e-12
  )
  expect_identical(f$super_status, rep(0L, 5))
  # The additive fit itself is unchanged by super = TRUE.
  expect_warning(g <- dea_add(x, y, measure = "mip", rts = "vrs"),
    "Only 5 DMUs",
    fixed = TRUE
  )
  expect_identical(f$eff, g$eff)
  expect_identical(f$efficient, g$efficient)
  expect_null(g$super_eff)
  expect_false(f$super)
})

test_that("it matches deaR::model_addsupereff (values typed from deaR 1.5.4)", {
  # deaR is not a dependency; these were computed with
  # model_addsupereff(make_deadata(data.frame(dmu, x, y), ni = 2, no = 2),
  # rts = ...) on dea_sim(12, 2, 2, returns = 0.7, seed = 4), and agree with
  # dea_add() to 1e-12 on 16 such designs.
  d <- dea_sim(12, 2, 2, returns = 0.7, seed = 4)
  ref <- list(
    vrs = c(
      1.17822414805699, 1.20953389701763, 1.02567614577822,
      1.30776550345259, 1.08364497985326, 1, 1, 1.04215066111707, 1, 1,
      1.12842552467493, 1
    ),
    crs = c(
      1.14014277121913, 1.12280944312406, 1, 1.23965335525179,
      1.02829838976925, 1, 1, 1.02816452723391, 1, 1, 1.01948271200856, 1
    )
  )
  for (rts in names(ref)) {
    f <- suppressWarnings(
      dea_add(d$x, d$y, measure = "mip", rts = rts, super = TRUE)
    )
    expect_equal(unname(f$super_eff), ref[[rts]], tolerance = 1e-9, info = rts)
  }
})

test_that("against the closed form: one input, one output, crs", {
  # Under crs the frontier without the best-ratio DMU is the ray through the
  # second best, and the cheapest move is all output (1 - 1/rho of y against
  # rho - 1 of x), so delta = rho = (y/x)_best / (y/x)_second; every other
  # DMU scores 1.
  set.seed(7)
  for (k in 1:5) {
    x <- runif(15, 1, 5)
    y <- runif(15, 1, 5)
    r <- y / x
    f <- dea_add(x, y, measure = "mip", rts = "crs", super = TRUE)
    o <- order(r, decreasing = TRUE)
    expect_equal(unname(f$super_eff[o[1]]), r[o[1]] / r[o[2]],
      tolerance = 1e-9
    )
    expect_equal(unname(f$super_eff[o[-1]]), rep(1, 14), tolerance = 1e-9)
  }
})

test_that("delta >= 1, above 1 only when efficient; units do not move it", {
  d <- dea_sim(40, 2, 2, returns = 0.8, seed = 2)
  f <- dea_add(d$x, d$y, measure = "mip", rts = "vrs", super = TRUE)
  expect_true(all(f$super_eff >= 1))
  expect_true(all(f$efficient[f$super_eff > 1]))
  expect_true(all(f$super_eff[!f$efficient] == 1))
  u <- dea_add(d$x * rep(c(1000, 0.01), each = 40), d$y * 7,
    measure = "mip",
    rts = "vrs", super = TRUE
  )
  expect_equal(unname(u$super_eff), unname(f$super_eff), tolerance = 1e-8)
})

test_that("super = TRUE is refused where it is not defined", {
  d <- dea_sim(20, 2, 1, seed = 1)
  expect_error(dea_add(d$x, d$y, measure = "ram", super = TRUE),
    'measure = "mip", super = TRUE',
    fixed = TRUE
  )
  expect_error(dea_add(d$x, d$y, measure = "unweighted", super = TRUE),
    "Du, Liang and Zhu",
    fixed = TRUE
  )
  # A reference set of a different size: refused, as dea(super = TRUE) does,
  # because the DMU is already outside the technology it is scored against.
  r <- dea_sim(10, 2, 1, seed = 2)
  expect_error(
    dea_add(d$x, d$y,
      measure = "mip", super = TRUE, xref = r$x, yref = r$y
    ),
    "only meaningful when the evaluated and reference sets are the same",
    fixed = TRUE
  )
  expect_error(dea_add(d$x, d$y, measure = "mip", super = NA), "TRUE or FALSE",
    fixed = TRUE
  )
})

test_that("ties: the smallest delta among the program's minimisers", {
  # Five DMUs, one input, one output, vrs. Without DMU 3 = (2, 2), the cheapest
  # moves cost the same weighted slack, 1/4: all input (to B = (3, 2),
  # t- = 1), all output (to A = (2, 1), t+ = 1), or any mix of the two. Along
  # that edge delta = (3 - s) / (2 - s) for s in [0, 1], from 3/2 (all input)
  # to 2 (all output). The score is the smallest, 3/2, whatever the order.
  x <- c(3, 2, 2, 3, 5)
  y <- c(1, 1, 2, 2, 3)
  f <- suppressWarnings(
    dea_add(x, y, measure = "mip", rts = "vrs", super = TRUE)
  )
  expect_equal(unname(f$super_eff), c(1, 1, 3 / 2, 1, 3 / 2),
    tolerance = 1e-9
  )

  # Tied integer data on which 1.2.0 development returned 1.6 or 136/99 for
  # DMU 6 depending on the order of the rows. Both are minimisers of the same
  # program; 136/99 is the smaller.
  X <- cbind(
    c(6, 4, 6, 6, 5, 4, 4, 3, 3),
    c(3, 2, 1, 3, 5, 1, 1, 3, 6),
    c(3, 6, 5, 5, 4, 6, 4, 6, 5)
  )
  Y <- cbind(
    c(5, 4, 3, 5, 3, 4, 1, 5, 2),
    c(6, 5, 1, 6, 5, 2, 6, 6, 3)
  )
  base <- suppressWarnings(
    dea_add(X, Y, measure = "mip", rts = "vrs", super = TRUE)
  )$super_eff
  expect_equal(unname(base[6]), 136 / 99, tolerance = 1e-9)
  set.seed(3)
  for (k in 1:30) {
    pm <- sample(9)
    g <- suppressWarnings(
      dea_add(X[pm, ], Y[pm, ], measure = "mip", rts = "vrs", super = TRUE)
    )
    expect_equal(unname(g$super_eff[order(pm)]), unname(base),
      tolerance = 1e-9, info = paste(pm, collapse = " ")
    )
  }
})

test_that("the tie program goes through the retry ladder", {
  # No data set is known on which the second program fails, so the first
  # solve of every one of them is made to fail here. Without the ladder the
  # first stage's delta would be kept, and on this data (the tied example
  # above) that depends on the row order.
  X <- cbind(
    c(6, 4, 6, 6, 5, 4, 4, 3, 3),
    c(3, 2, 1, 3, 5, 1, 1, 3, 6),
    c(3, 6, 5, 5, 4, 6, 4, 6, 5)
  )
  Y <- cbind(
    c(5, 4, 3, 5, 3, 4, 1, 5, 2),
    c(6, 5, 1, 6, 5, 2, 6, 6, 3)
  )
  fit <- function(i) {
    suppressWarnings(dea_add(X[i, ], Y[i, ],
      measure = "mip", rts = "vrs", super = TRUE
    ))$super_eff[order(i)]
  }
  want <- fit(1:9)
  build_tie <- .dea_add_super_tie_lp
  built <- 0L
  broken <- function(...) {
    built <<- built + 1L
    lp <- build_tie(...)
    # An infeasible row on the first build only: status 2, which the ladder
    # must not take as an answer when the first stage's delta is finite.
    if (built %% 2L == 1L) {
      lpSolveAPI::add.constraint(lp, 1, "<=", -1, indices = 1L)
    }
    lp
  }
  local_mocked_bindings(.dea_add_super_tie_lp = broken)
  set.seed(3)
  for (k in 1:10) {
    built <- 0L
    expect_equal(unname(fit(sample(9))), unname(want), tolerance = 1e-9)
    expect_gt(built, 1L)
  }
})
