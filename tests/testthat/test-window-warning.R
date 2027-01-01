# dea_subsample() and dea_rts_test() share .sub_warn_window(). Each keeps its
# own wording: the same first sentence, and dea_subsample() adds its advice.
test_that("the short-grid warning keeps each caller's exact text", {
  first <- paste0(
    "The grid of 4 candidates is too short for a window of 3; ",
    "the volatility rule used a window of 1 instead."
  )
  advice <- paste0(
    " A narrower window is a weaker rule -- pass a longer `m_grid`, ",
    "or `m` directly."
  )
  expect_warning(.sub_warn_window(4L, 3L, 1L), first, fixed = TRUE)
  w <- tryCatch(.sub_warn_window(4L, 3L, 1L), warning = conditionMessage)
  expect_identical(w, first)
  w <- tryCatch(.sub_warn_window(4L, 3L, 1L, advice = advice),
    warning = conditionMessage
  )
  expect_identical(w, paste0(first, advice))
  expect_silent(.sub_warn_window(4L, 3L, 3L))
})

test_that("dea_subsample() still gives its full short-grid warning", {
  set.seed(3)
  X <- matrix(runif(60, 1, 9), 30)
  Y <- matrix(runif(30, 1, 9), 30)
  f <- dea(X, Y, rts = "vrs")
  w <- character()
  withCallingHandlers(
    dea_subsample(f,
      m_grid = c(8, 12, 16, 20), window = 3L, B = 50,
      B_select = 20, seed = 1, progress = FALSE
    ),
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    }
  )
  msg <- paste0(
    "The grid of 4 candidates is too short for a window of 3; the ",
    "volatility rule used a window of 1 instead. A narrower window is a ",
    "weaker rule -- pass a longer `m_grid`, or `m` directly."
  )
  expect_true(msg %in% w)
})
