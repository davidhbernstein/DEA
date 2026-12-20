## B10: error and warning text names the argument at fault and the fix.
## Each test pins the new wording; the condition itself is unchanged.

test_that("dea_ddf() lists every direction shorthand, \"range\" included", {
  d <- dea_sim(20, 2, 1, seed = 1)
  expect_error(dea_ddf(d$x, d$y, direction = list(1)),
               "\"mean\", \"range\", or a numeric vector/matrix", fixed = TRUE)
})

test_that("a reference set with other columns names xref/yref and x/y", {
  d <- dea_sim(20, 2, 1, seed = 1)
  expect_error(dea(d$x, d$y, xref = d$x[, 1, drop = FALSE], yref = d$y),
               "`xref` and `yref` have 1 input(s) and 1 output(s), but `x` and `y` have 2 and 1",
               fixed = TRUE)
})

test_that("wr_* refusals say what to write instead", {
  expect_error(wr_bound("v", 1, lower = 3, upper = 1), "Swap them.", fixed = TRUE)
  expect_error(wr_ratio("v", 1, 2, lower = 3, upper = 1), "Swap them.", fixed = TRUE)
  expect_error(wr_ratio("u", 2, 2, lower = 1), "Give two different indices.",
               fixed = TRUE)
  expect_error(c(wr_bound("v", 1, lower = 1), 3),
               "Build each part with wr_bound(), wr_ratio() or wr_linear().",
               fixed = TRUE)
})

test_that("a restriction outside the data says how many weights there are", {
  d <- dea_sim(20, 2, 1, seed = 1)
  expect_error(dea_wr(d$x, d$y, restrictions = wr_bound("v", 3, lower = 0.1)),
               "only 2 (one per input). Use an index in 1:2.", fixed = TRUE)
  expect_error(dea_wr(d$x, d$y, restrictions = wr_linear(v = c(1, 1, 1), rhs = 0)),
               "Give exactly 2, or a two-column matrix", fixed = TRUE)
  expect_error(dea_wr(d$x, d$y, restrictions = wr_linear(v = c(0, 0), rhs = 0)),
               "Give it at least one, or drop it.", fixed = TRUE)
})

test_that("the internal rts guard lists the valid values", {
  expect_error(.rts_row("quadratic"),
               "`rts` must be one of \"crs\", \"vrs\", \"nirs\", \"ndrs\" or \"fdh\"; got \"quadratic\".",
               fixed = TRUE)
})

test_that("dea_reg() states the alpha range the same way as the other inference functions", {
  d <- dea_sim(30, 2, 1, seed = 1)
  f <- dea(d$x, d$y, rts = "vrs")
  expect_error(dea_reg(f, z = rnorm(30), alpha = 2), "`alpha` must be in (0, 1).",
               fixed = TRUE)
})

test_that("a Malmquist panel with no overlap says to check `id`", {
  d <- dea_sim(30, 2, 1, seed = 1)
  pn <- dea_panel(d$x, d$y, id = 1:30, period = rep(1:3, each = 10))
  expect_error(suppressWarnings(dea_malmquist(pn)),
               "Check that `id` gives each DMU the same label in every period.",
               fixed = TRUE)
})
