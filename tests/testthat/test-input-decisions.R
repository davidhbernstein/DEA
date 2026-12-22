# Two input decisions from the 2026-12-20 bug hunt (#8), made 2026-12-21.

test_that("a logical input or output column is refused, by name", {
  d <- dea_sim(12, 2, 1, seed = 1)
  df <- data.frame(labour = d$x[, 1], public = rep(c(TRUE, FALSE), 6))
  expect_error(dea(df, d$y), "`x` has logical (TRUE/FALSE) column(s): public",
    fixed = TRUE
  )
  expect_error(dea(d$x, data.frame(out = d$y[, 1] > 1)), "`y` has logical",
    fixed = TRUE
  )
  expect_error(
    dea(d$x, d$y,
      xref = data.frame(a = d$x[, 1], b = TRUE),
      yref = d$y
    ),
    "`xref` has logical",
    fixed = TRUE
  )
  # A logical matrix too, and the message says what to write instead.
  m <- tryCatch(dea(matrix(c(TRUE, FALSE, TRUE, TRUE), 2), cbind(1:2)),
    error = conditionMessage
  )
  expect_match(m, "as.numeric()", fixed = TRUE)
  expect_match(m, "dea_categorical()", fixed = TRUE)
  # Converted explicitly, the same data are accepted.
  df$public <- as.numeric(df$public) + 1
  expect_s3_class(suppressWarnings(dea(df, d$y)), "dea")
})

test_that("a logical regressor in dea_reg() is still a dummy variable", {
  d <- dea_sim(30, 2, 1, seed = 1)
  f <- dea(d$x, d$y)
  z <- data.frame(urban = rep(c(TRUE, FALSE), 15), w = d$x[, 1])
  expect_s3_class(dea_reg(f, z = z, L1 = 30, L2 = 30, seed = 1), "dea_reg")
})

test_that(paste0(
  "a reference set named after none of the variables is read by position, ",
  "with a warning"
), {
  d <- dea_sim(20, 2, 1, seed = 2)
  x <- d$x
  colnames(x) <- c("labour", "capital")
  xr <- x[1:12, ]
  colnames(xr) <- c("staff", "plant")
  expect_warning(a <- dea(x, d$y, xref = xr, yref = d$y[1:12, , drop = FALSE]),
    paste0(
      "match none of the inputs in `x` (labour, capital), so it is read by ",
      "position"
    ),
    fixed = TRUE
  )
  # The answer is 1.1.0's: the positional reading.
  b <- dea(x, d$y, xref = unname(xr), yref = d$y[1:12, , drop = FALSE])
  expect_identical(a$eff, b$eff)
  # No warning when the names match, when the reference set is unnamed, or
  # when either side carries only names this package made up.
  expect_silent(dea(x, d$y, xref = x[1:12, ], yref = d$y[1:12, , drop = FALSE]))
  expect_silent(dea(unname(d$x), d$y,
    xref = xr,
    yref = d$y[1:12, , drop = FALSE]
  ))
  # A price matrix named after the prices is not a reference set: no warning.
  w <- cbind(w1 = rep(1, 20), w2 = rep(2, 20))
  expect_silent(dea_cost(x, d$y, w))
})
