# B10: error and warning text names the argument at fault and the fix.
# Each test pins the new wording; the condition itself is unchanged.

test_that("dea_ddf() lists every direction shorthand, \"range\" included", {
  d <- dea_sim(20, 2, 1, seed = 1)
  expect_error(dea_ddf(d$x, d$y, direction = list(1)),
    "\"mean\", \"range\", or a numeric vector/matrix",
    fixed = TRUE
  )
})

test_that("a reference set with other columns names xref/yref and x/y", {
  d <- dea_sim(20, 2, 1, seed = 1)
  expect_error(dea(d$x, d$y, xref = d$x[, 1, drop = FALSE], yref = d$y),
    paste0(
      "`xref` and `yref` have 1 input(s) and 1 output(s), but `x` and `y` ",
      "have 2 and 1"
    ),
    fixed = TRUE
  )
})

test_that("wr_* refusals say what to write instead", {
  expect_error(wr_bound("v", 1, lower = 3, upper = 1), "Swap them.",
    fixed = TRUE
  )
  expect_error(wr_ratio("v", 1, 2, lower = 3, upper = 1), "Swap them.",
    fixed = TRUE
  )
  expect_error(wr_ratio("u", 2, 2, lower = 1), "Give two different indices.",
    fixed = TRUE
  )
  expect_error(c(wr_bound("v", 1, lower = 1), 3),
    "Build each part with wr_bound(), wr_ratio() or wr_linear().",
    fixed = TRUE
  )
})

test_that("a restriction outside the data says how many weights there are", {
  d <- dea_sim(20, 2, 1, seed = 1)
  expect_error(dea_wr(d$x, d$y, restrictions = wr_bound("v", 3, lower = 0.1)),
    "only 2 (one per input). Use an index in 1:2.",
    fixed = TRUE
  )
  expect_error(
    dea_wr(d$x, d$y,
      restrictions = wr_linear(v = c(1, 1, 1), rhs = 0)
    ),
    "Give exactly 2, or a two-column matrix",
    fixed = TRUE
  )
  expect_error(dea_wr(d$x, d$y, restrictions = wr_linear(v = c(0, 0), rhs = 0)),
    "Give it at least one, or drop it.",
    fixed = TRUE
  )
})

test_that("the internal rts guard lists the valid values", {
  expect_error(.rts_row("quadratic"),
    paste0(
      "`rts` must be one of \"crs\", \"vrs\", \"nirs\", \"ndrs\" or \"fdh\"; ",
      "got \"quadratic\"."
    ),
    fixed = TRUE
  )
})

test_that(paste0(
  "dea_reg() states the alpha range the same way as the other inference ",
  "functions"
), {
  d <- dea_sim(30, 2, 1, seed = 1)
  f <- dea(d$x, d$y, rts = "vrs")
  expect_error(dea_reg(f, z = rnorm(30), alpha = 2),
    "`alpha` must be in (0, 1).",
    fixed = TRUE
  )
})

test_that("a Malmquist panel with no overlap says to check `id`", {
  d <- dea_sim(30, 2, 1, seed = 1)
  pn <- dea_panel(d$x, d$y, id = 1:30, period = rep(1:3, each = 10))
  expect_error(suppressWarnings(dea_malmquist(pn)),
    "Check that `id` gives each DMU the same label in every period.",
    fixed = TRUE
  )
})

# B10, R/utils.R (after #26).

test_that("no DMUs names the arguments that have no rows", {
  d <- dea_sim(20, 2, 1, seed = 1)
  expect_error(dea(d$x[0, , drop = FALSE], d$y[0, , drop = FALSE]),
    "No DMUs supplied: `x` and `y` have no rows.",
    fixed = TRUE
  )
  expect_error(dea_ddf(d$x[0, , drop = FALSE], d$y[0, , drop = FALSE]),
    "No DMUs supplied: `x` and `y` have no rows.",
    fixed = TRUE
  )
})

test_that("a missing column lists the columns `data` has", {
  df <- data.frame(labour = 1:12 + 1, capital = 12:1 + 1, out = 1:12)
  expect_error(dea(c("labour", "kapital"), "out", data = df),
    "column(s) not found in `data`: kapital. `data` has labour, capital, out.",
    fixed = TRUE
  )
})

test_that("a DMU with no output is named, as one with no input is", {
  x <- cbind(a = c(2, 3, 4, 5, 6, 7), b = c(5, 4, 3, 2, 6, 7))
  y <- cbind(q = c(1, 2, 0, 3, 2, 1))
  rownames(x) <- rownames(y) <- paste0("plant_", LETTERS[1:6])
  expect_error(suppressWarnings(dea(x, y)),
    "DMU(s) plant_C produce no output at all (every output is 0).",
    fixed = TRUE
  )
  x[2, ] <- 0
  y[3, ] <- 1
  expect_error(suppressWarnings(dea(x, y)),
    "DMU(s) plant_B use no input at all (every input is 0).",
    fixed = TRUE
  )
})

test_that("a zero in the evaluated set of dea_sbm() names the way out", {
  d <- dea_sim(30, 2, 1, seed = 2)
  xe <- d$x[1:3, ]
  xe[1, 1] <- 0
  expect_error(dea_sbm(xe, d$y[1:3, , drop = FALSE], xref = d$x, yref = d$y),
    "Found 1 zero input and 0 zero output entries. Use dea()",
    fixed = TRUE
  )
})

test_that("dea()'s infeasibility warning describes the radial program", {
  d <- dea_sim(30, 2, 1, seed = 3)
  ye <- d$y[1:2, , drop = FALSE] * 10
  w <- character(0)
  withCallingHandlers(
    dea(d$x[1:2, ], ye, rts = "vrs", xref = d$x, yref = d$y),
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    }
  )
  w <- w[grepl("INFEASIBLE", w)]
  expect_length(w, 1L)
  expect_match(w, "at least its outputs in input orientation", fixed = TRUE)
  expect_match(w, "whose frontier stops at the reference DMUs", fixed = TRUE)
  expect_false(grepl("dea() has no such restriction", w, fixed = TRUE))
  expect_false(grepl("every input and every output", w, fixed = TRUE))
  # The slacks-based measure keeps its own wording, which is right for it.
  w2 <- character(0)
  withCallingHandlers(
    dea_sbm(d$x[1:2, ], ye, xref = d$x, yref = d$y),
    warning = function(cnd) {
      w2 <<- c(w2, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    }
  )
  w2 <- w2[grepl("INFEASIBLE", w2)]
  expect_match(w2, "every input and every output", fixed = TRUE)
})

test_that(paste0(
  "the reference set's checks name `xref`/`yref` only when it is ",
  "external"
), {
  d <- dea_sim(30, 2, 1, seed = 4)
  xr <- d$x
  xr[1, 1] <- -1
  expect_error(dea(d$x, d$y, xref = xr, yref = d$y),
    "Negative values in `xref` or `yref`.",
    fixed = TRUE
  )
  expect_error(dea(xr, d$y), "Negative values in `x` or `y`.", fixed = TRUE)
  expect_error(dea(d$x, d$y, xref = d$x[1:5, ], yref = d$y),
    "`xref` and `yref` describe different numbers of DMUs (5 vs 30).",
    fixed = TRUE
  )
  expect_error(
    dea_ddf(d$x, d$y,
      xref = d$x[0, , drop = FALSE],
      yref = d$y[0, , drop = FALSE]
    ),
    "No DMUs supplied: `xref` and `yref` have no rows.",
    fixed = TRUE
  )
})

test_that("every logical flag names itself when given something else", {
  # Until 1.2.0 these reached the first if () or && that read them and
  # failed in base R's words, none of which named the argument.
  d <- toy(15, 2, 1, 3)
  x <- d$x
  y <- d$y
  fits <- list(
    dea = function(...) dea(x, y, ...),
    dea_sbm = function(...) dea_sbm(x, y, ...),
    dea_ddf = function(...) dea_ddf(x, y, ...),
    dea_add = function(...) dea_add(x, y, ...),
    dea_hyperbolic = function(...) dea_hyperbolic(x, y, ...),
    dea_congestion = function(...) dea_congestion(x, y, ...),
    dea_merge = function(...) dea_merge(x, y, list(1:2), ...),
    dea_cross = function(...) dea_cross(x, y, ...),
    dea_cost = function(...) dea_cost(x, y, w = c(1, 2), ...)
  )
  flags <- list(
    dea = c("slack", "super", "multipliers", "peers", "scaling"),
    dea_sbm = c("peers", "scaling", "super"),
    dea_ddf = c("slack", "peers", "scaling"),
    dea_add = c("peers", "scaling", "super"),
    dea_hyperbolic = c("slack", "peers", "scaling"),
    dea_congestion = c("peers", "scaling"),
    dea_merge = "scaling",
    dea_cross = c("self", "scaling"),
    dea_cost = c("peers", "scaling")
  )
  for (nm in names(fits)) {
    for (fl in flags[[nm]]) {
      for (bad in list("yes", NA, c(TRUE, FALSE))) {
        args <- stats::setNames(list(bad), fl)
        expect_error(do.call(fits[[nm]], args), paste0("`", fl, "` must be"),
          fixed = TRUE, info = paste(nm, fl, deparse(bad))
        )
      }
    }
  }
  # A single 0 or 1 always worked in if (), and still does.
  expect_identical(dea(x, y, slack = 0)$eff, dea(x, y, slack = FALSE)$eff)
  expect_error(dea(x, y, peers = 2), "`peers` must be", fixed = TRUE)
  fit <- dea(x, y)
  expect_error(dea_boot(fit, B = 5, progress = "no"),
    "`progress` must be TRUE or FALSE; got \"no\".",
    fixed = TRUE
  )
})

test_that("dea_malmquist() checks scale_decomposition, and reads 1 as TRUE", {
  d <- toy(20, 2, 1, 3)
  id <- rep(1:10, 2)
  per <- rep(1:2, each = 10)
  mq <- function(...) dea_malmquist(d$x, d$y, id, per, ...)
  for (bad in list("yes", NA, c(TRUE, FALSE))) {
    expect_error(mq(scale_decomposition = bad),
      "`scale_decomposition` must be",
      fixed = TRUE
    )
  }
  # Under vrs the split is refused; a 1 used to slip past isTRUE() and get it.
  # suppressWarnings() is for vrs's usual note on infeasible mixed distances.
  suppressWarnings({
    expect_warning(
      one <- mq(rts = "vrs", scale_decomposition = 1),
      "Ignoring scale_decomposition"
    )
    plain <- mq(rts = "vrs")
  })
  expect_identical(one$table, plain$table)
})
