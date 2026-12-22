# Arguments written for Benchmarking, rDEA or deaR stop with this package's
# spelling (R/foreign_args.R). Assistants trained on those packages write
# them into dea() -- the AI-assistant evaluation's self-test did exactly that.

X <- matrix(c(2, 3, 6, 9, 5, 4, 7, 3, 8, 5, 4, 8, 6, 2, 3, 7, 5, 9, 2, 6), 10)
Y <- matrix(c(1, 2, 3, 4, 2, 3, 5, 2, 4, 3), 10)

msg <- function(expr) {
  tryCatch(
    {
      expr
      NA_character_
    },
    error = conditionMessage
  )
}

test_that("Benchmarking's dea() arguments are translated", {
  m <- msg(dea(X, Y, RTS = "vrs", ORIENTATION = "in", SLACK = TRUE))
  expect_match(m, "dea() does not take these arguments", fixed = TRUE)
  expect_match(m, 'rts = "vrs"', fixed = TRUE)
  expect_match(m, 'orientation = "in"', fixed = TRUE)
  expect_match(m, "slack =", fixed = TRUE)
  expect_match(msg(dea(X, Y, RTS = "drs")), 'rts = "nirs"', fixed = TRUE)
  expect_match(msg(dea(X, Y, RTS = "irs")), 'rts = "ndrs"', fixed = TRUE)
  expect_match(msg(dea(X, Y, ORIENTATION = 2)), 'orientation = "out"',
    fixed = TRUE
  )
  expect_match(msg(dea(X, Y, ORIENTATION = "in-out")), "dea_ddf", fixed = TRUE)
  expect_match(msg(dea(X, Y, DUAL = TRUE)), "multipliers = TRUE", fixed = TRUE)
  expect_match(msg(dea(X, Y, XREF = X)), "xref = X", fixed = TRUE)
  expect_match(msg(dea(X, Y, LP = TRUE)), "no DEA equivalent", fixed = TRUE)
  # Upper-case X and Y, as Benchmarking and rDEA name them. The Gemini run of
  # the AI-assistant evaluation wrote exactly this call.
  m <- msg(dea(X = X, Y = Y, RTS = "vrs", ORIENTATION = "out"))
  expect_match(m, "In DEA write x = X.", fixed = TRUE)
  expect_match(m, "In DEA write y = Y.", fixed = TRUE)
  expect_match(m, 'rts = "vrs"', fixed = TRUE)
  expect_false(grepl("unused argument", m, fixed = TRUE))
  expect_match(msg(dea_sbm(X = X, Y = Y)), "In DEA write x = X.", fixed = TRUE)
})

test_that("rDEA and deaR arguments are translated", {
  expect_match(msg(dea(X, Y, model = "output")), 'orientation = "out"',
    fixed = TRUE
  )
  expect_match(msg(dea(X, Y, RTS = "constant")), 'rts = "crs"', fixed = TRUE)
  expect_match(msg(dea(X, Y, maxslack = TRUE)), "slack =", fixed = TRUE)
  expect_match(msg(dea(X, Y, inputs = 2:3)), "x = ~", fixed = TRUE)
  expect_match(msg(dea(X, Y, dmu_ref = 1:3)), "xref", fixed = TRUE)
})

test_that("the advice fits the function it is given in", {
  expect_match(msg(dea_cost(X, Y, W = c(1, 2))), "w = c(1, 2)", fixed = TRUE)
  expect_match(msg(dea_revenue(X, Y, P = 1)), "r = 1", fixed = TRUE)
  expect_match(msg(dea_rts(X, Y, RTS = "vrs")), "fits every technology itself",
    fixed = TRUE
  )
  expect_match(msg(dea_ddf(X, Y, DIRECT = c(1, 1, 1))),
    "direction = c(1, 1, 1)",
    fixed = TRUE
  )
  expect_match(msg(dea_ddf(X, Y, ORIENTATION = "out")), "direction =",
    fixed = TRUE
  )
  expect_match(msg(dea_cost(X, Y, w = c(1, 2), ORIENTATION = "in")),
    "has no orientation",
    fixed = TRUE
  )
  expect_match(msg(dea_sbm(X, Y, ORIENTATION = "out")), 'orientation = "out"',
    fixed = TRUE
  )
  expect_match(msg(dea_rts(X, Y, SLACK = TRUE)), "slacks(fit)", fixed = TRUE)
})

test_that("an unknown argument keeps the plain message, named and unnamed", {
  expect_match(msg(dea(X, Y, foo = 1)), "dea(): unused argument (foo = 1)",
    fixed = TRUE
  )
  m <- msg(dea(X, Y, RTS = "vrs", foo = 1))
  expect_match(m, 'rts = "vrs"', fixed = TRUE)
  expect_match(m, "unused argument (foo = 1)", fixed = TRUE)
})

test_that("partial matching of this package's own arguments still works", {
  expect_identical(dea(X, Y, orient = "out")$orientation, "out")
  expect_identical(dea_sbm(X, Y, rt = "crs")$rts, "crs")
})

test_that("other packages' VALUES get a hint in the match error", {
  expect_match(msg(dea(X, Y, orientation = "io")), 'Write orientation = "in"',
    fixed = TRUE
  )
  expect_match(msg(dea(X, Y, orientation = "output")),
    'Write orientation = "out"',
    fixed = TRUE
  )
  expect_match(msg(dea(X, Y, rts = "variable")), 'Write rts = "vrs"',
    fixed = TRUE
  )
  expect_match(msg(dea(X, Y, orientation = "graph")), "dea_ddf", fixed = TRUE)
  # A spelling that maps to a technology the function does not offer gets no
  # hint.
  expect_false(grepl("Write", msg(dea_cross(X, Y, rts = "nirs"))))
  expect_false(grepl("Write", msg(dea(X, Y, rts = "bogus"))))
})

test_that("every argument the advice names exists where it is sent", {
  ns <- asNamespace("DEA")
  has <- function(f, a) a %in% names(formals(get(f, envir = ns)))
  for (f in c("dea", "dea_sbm", "dea_nd")) {
    expect_true(has(f, "orientation"),
      info = f
    )
  }
  for (f in c("dea", "dea_nd")) expect_true(has(f, "slack"), info = f)
  expect_true(has("dea", "multipliers"))
  expect_true(has("dea_ddf", "direction"))
  expect_true(has("dea_cost", "w"))
  expect_true(has("dea_revenue", "r"))
  expect_true(has("dea_boot", "B"))
  for (f in c(
    "dea", "dea_sbm", "dea_ddf", "dea_add", "dea_cost", "dea_cross",
    "dea_nd"
  )) {
    expect_true(has(f, "xref") && has(f, "yref"), info = f)
  }
  # And the entry points that take `...` take it only for this.
  for (f in c(
    "dea", "dea_sbm", "dea_ddf", "dea_add", "dea_rts", "dea_cost",
    "dea_revenue",
    "dea_profit", "dea_cross", "dea_malmquist", "dea_nd"
  )) {
    expect_true(has(f, "..."), info = f)
  }
})

test_that("an RTS translation never suggests a technology that is refused", {
  # Issue 8, A5: dea_profit(RTS = "crs") used to advise rts = "crs", which
  # dea_profit() then refuses for its own reason.
  w <- matrix(1, nrow(X), ncol(X))
  r <- matrix(1, nrow(Y), ncol(Y))
  m <- msg(dea_profit(X, Y, w, r, RTS = "crs"))
  expect_match(m, 'does not offer rts = "crs"', fixed = TRUE)
  expect_match(m, "unbounded", fixed = TRUE)
  expect_match(m, 'rts = "vrs" or "nirs"', fixed = TRUE)
  expect_no_match(m, 'write rts = "crs"', fixed = TRUE)
  expect_match(msg(dea_profit(X, Y, w, r, RTS = "irs")),
    'does not offer rts = "ndrs"',
    fixed = TRUE
  )
  expect_match(msg(dea_profit(X, Y, w, r, RTS = "vrs")), 'write rts = "vrs"',
    fixed = TRUE
  )
  expect_match(msg(dea_sbm(X, Y, RTS = "fdh")),
    'dea_sbm() does not offer rts = "fdh"',
    fixed = TRUE
  )
})

test_that("functions passing ... to dea() name themselves in the translation", {
  # dea_undesirable() and dea_cone() hand `...` to dea(), which used to report
  # another package's argument as one "dea()" does not take.
  b <- Y[, 1] + 1
  m <- msg(dea_undesirable(X, Y, bad = b, RTS = "vrs"))
  expect_match(m, "dea_undesirable() does not take", fixed = TRUE)
  expect_match(m, 'write rts = "vrs"', fixed = TRUE)
  m <- msg(dea_cone(X, Y, SLACK = FALSE))
  expect_match(m, "dea_cone() does not take", fixed = TRUE)
  expect_match(m, "slack =", fixed = TRUE)
  # dea()'s own arguments still pass through, and unknown ones still fail. (10
  # DMUs for four variables: the curse-of-dimensionality warning is expected)
  expect_s3_class(
    suppressWarnings(dea_undesirable(X, Y, bad = b, slack = FALSE)),
    "dea_undesirable"
  )
  expect_error(dea_cone(X, Y, nonsense = 1), "unused argument")
})

test_that("Benchmarking::malmquist()'s ID and TIME are translated", {
  s <- dea_sim(8, 1, 1, seed = 1)
  pan <- data.frame(
    firm = rep(1:8, 2), year = rep(1:2, each = 8),
    x = c(s$x, s$x * 1.1), y = c(s$y, s$y)
  )
  m <- msg(dea_malmquist("x", "y", data = pan, ID = "firm", TIME = "year"))
  expect_match(m, "is Benchmarking syntax. In DEA write id = \"firm\".",
    fixed = TRUE
  )
  expect_match(m, "is Benchmarking syntax. In DEA write period = \"year\".",
    fixed = TRUE
  )
  m <- msg(dea(s$x, s$y, TIME = 1))
  expect_match(
    m,
    paste0(
      "dea() has no such argument; a panel's time period goes to ",
      "dea_malmquist(period = )"
    ),
    fixed = TRUE
  )
  # The translation's own call runs.
  expect_s3_class(
    dea_malmquist("x", "y", data = pan, id = "firm", period = "year"),
    "dea_malmquist"
  )
})
