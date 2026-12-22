# Every table a fit returns labels units by name, so two units with one name
# cannot be told apart. The fit itself is unaffected, so this is a warning.

s <- dea_sim(30, p = 2, q = 1, seed = 2)
X <- s$x
rownames(X) <- rep(paste0("f", 1:15), 2)
Xu <- s$x
rownames(Xu) <- paste0("u", 1:30)

count_dup <- function(expr) {
  n <- 0L
  withCallingHandlers(expr, warning = function(w) {
    if (inherits(w, "dea_dup_names")) n <<- n + 1L
    invokeRestart("muffleWarning")
  })
  n
}

test_that("repeated unit names warn once and name the repeats", {
  expect_warning(dea(X, s$y), "Unit names repeat in `x`: \"f1\"")
  expect_identical(count_dup(dea(X, s$y)), 1L)
  expect_identical(count_dup(dea_sbm(X, s$y)), 1L)
  expect_identical(count_dup(dea_cross(X, s$y)), 1L)
  expect_identical(count_dup(dea_rts(X, s$y)), 1L)
  # dea_cone() reads the data and then refits dea() on transformed copies
  # that keep the row names; it warned twice before.
  expect_identical(count_dup(dea_cone(X, s$y, A = diag(2))), 1L)
  expect_identical(count_dup(dea_cone(Xu, s$y,
                     A = diag(2), xref = X,
                     yref = s$y
                   )), 1L)
  expect_warning(dea(Xu, s$y, xref = X, yref = s$y), "repeat in `xref`")
})

test_that("unique names, no names and internal refits do not warn", {
  expect_identical(count_dup(dea(Xu, s$y)), 0L)
  expect_identical(count_dup(dea(s$x, s$y)), 0L)
  f <- suppressWarnings(dea(X, s$y))
  expect_identical(
    count_dup(dea_boot(f, B = 20, seed = 1, progress = FALSE)),
    0L
  )
  p <- data.frame(
    id = rep(1:10, 3), t = rep(1:3, each = 10),
    x1 = stats::runif(30, 1, 5), x2 = stats::runif(30, 1, 5),
    y = stats::runif(30, 1, 5)
  )
  expect_identical(count_dup(dea_malmquist(~ x1 + x2, ~y,
                     id = "id",
                     period = "t", data = p
                   )), 0L)
})

test_that("the warning does not change the scores", {
  a <- suppressWarnings(dea(X, s$y))
  b <- dea(Xu, s$y)
  expect_equal(unname(a$eff), unname(b$eff))
})
