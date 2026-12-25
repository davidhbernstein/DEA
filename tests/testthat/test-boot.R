test_that("the bootstrap corrects a bias in the right direction", {
  d <- toy(n = 30, p = 1, q = 1, seed = 7)
  fit <- dea(d$x, d$y, rts = "vrs", orientation = "in")
  b <- dea_boot(fit, B = 60, seed = 1, progress = FALSE)

  expect_s3_class(b, "dea_boot")
  expect_equal(dim(b$boot), c(30L, 60L))
  # The estimated frontier is inside the true one, so theta_hat is biased
  # TOWARD 1 and the bootstrap replications sit above the original scores.
  expect_true(mean(b$table$bias) > 0)
  expect_true(all(b$table$bias_corrected <= b$table$eff + 1e-9))
  # The interval brackets the corrected estimate by construction.
  expect_true(all(b$table$ci_lower <= b$table$bias_corrected + 1e-8))
  expect_true(all(b$table$ci_upper >= b$table$bias_corrected - 1e-8))
  expect_true(all(b$table$se >= 0))
})

test_that("a seed makes the bootstrap reproducible and leaves the RNG alone", {
  d <- toy(n = 25, p = 1, q = 1, seed = 8)
  fit <- dea(d$x, d$y, rts = "vrs")
  set.seed(99)
  before <- runif(1)
  set.seed(99)
  b1 <- dea_boot(fit, B = 20, seed = 42, progress = FALSE)
  after <- runif(1)
  b2 <- dea_boot(fit, B = 20, seed = 42, progress = FALSE)
  expect_equal(b1$table$bias, b2$table$bias)
  # The caller's stream is where they left it, not where the bootstrap left it.
  expect_equal(before, after)
})

test_that("dea_boot() refuses fits it is not defined for", {
  d <- toy(n = 30, p = 1, q = 1, seed = 7)
  expect_error(dea_boot(dea(d$x, d$y, rts = "fdh"), B = 5), "Jeong and Simar")
  expect_error(dea_boot(dea(d$x, d$y, super = TRUE), B = 5), "super-efficiency")
  expect_error(dea_boot(dea_sbm(d$x, d$y), B = 5), "sbm fit")
  expect_error(
    dea_boot(dea(d$x, d$y, xref = d$x, yref = d$y), B = 5),
    "reference set IS the sample"
  )
  expect_error(dea_boot(fit <- dea(d$x, d$y), B = 1), "at least 2")
})

test_that("output orientation reflects on the correct side of 1", {
  d <- toy(n = 30, p = 1, q = 1, seed = 7)
  fit <- dea(d$x, d$y, rts = "vrs", orientation = "out")
  b <- dea_boot(fit, B = 40, seed = 2, progress = FALSE)
  # phi >= 1, so the bias runs the other way: phi_hat understates phi.
  expect_true(mean(b$table$bias) < 0)
  expect_true(all(b$table$bias_corrected >= b$table$eff - 1e-9))
  # Bootstrap scores may cross 1: the pseudo-technology is a shrunken copy
  # of the estimated one, so an original observation need not lie inside it.
  # That tail is the interval, not an error -- clamping it would truncate the
  # very thing being measured.
  expect_true(any(b$boot < 1))
  expect_true(all(is.finite(b$boot)))
})

# Regression tests for bugs fixed before 1.1.0 went to CRAN. See NEWS.md,
# "Reliability".

test_that("`seed` reproduces a parallel bootstrap", {
  skip_on_os("windows")
  skip_if_not_installed("parallel")
  d <- toy(n = 30, p = 1, q = 1, seed = 3)
  f <- dea(d$x, d$y, slack = FALSE)
  a <- dea_boot(f, B = 6, seed = 1, ncores = 2, progress = FALSE)
  b <- dea_boot(f, B = 6, seed = 1, ncores = 2, progress = FALSE)
  expect_equal(a$boot, b$boot)
})

test_that("an input-oriented draw folding below zero is redrawn, not clamped", {
  # DMU 7 scores 0.025, so the reflected set reaches 1.975 and, at this
  # bandwidth, smoothed draws above 2 are common. They fold to theta <= 0.
  # Clamped to 1e-12, such a draw put a pseudo-DMU at 1e12 times its inputs,
  # and the efficient DMUs scored about 1e12 (or NA) against it in that
  # replication.
  x <- c(1, 2, 3, 4, 5, 6, 40)
  y <- c(1, 2, 2.5, 3, 3.2, 3.3, 1)
  fit <- dea(x, y, rts = "vrs", orientation = "in")
  b <- dea_boot(fit, B = 200, bw = 0.3, seed = 1, progress = FALSE)
  expect_false(anyNA(b$boot))
  expect_lt(max(b$boot), 1e3)
  expect_true(all(is.finite(b$table$bias)))
})

test_that(paste0(
  "the clamp's reproduction: data seed 200267, bootstrap seed 267, DMU ",
  "78"
), {
  # The design of the C1 coverage study (tools/c1_coverage.R, "mix", n = 200)
  # where the clamp was found. On 1.1.0, 47 of these 200 replications held NA
  # scores and DMU 78 -- the efficient DMU with the largest output -- scored
  # 1e12 in one. Its largest score is now about 262: under vrs only its own
  # pseudo-copy can score it, so a draw near theta = 0 still gives a large
  # score, and that tail belongs to the method.
  skip_on_cran()
  set.seed(200267)
  x0 <- matrix(stats::runif(400, 1, 2), 200, 2)
  y <- (x0[, 1] * x0[, 2])^0.4
  a <- atan2(x0[, 2], x0[, 1])
  s <- (a - atan(1 / 2)) / (atan(2) - atan(1 / 2))
  th <- exp(-stats::rexp(200, 1 / (0.03 + 0.5 * s^2)))
  fit <- dea(x0 / th, cbind(y), rts = "vrs")
  b <- dea_boot(fit, B = 200, seed = 267, progress = FALSE)
  expect_false(anyNA(b$boot))
  expect_lt(max(b$boot[78, ]), 1e3)
  expect_true(all(is.finite(b$table$bias)) && all(is.finite(b$table$se)))
})

test_that("nobs() on a bootstrap fit is the number of DMUs", {
  d <- dea_sim(20, 1, 1, seed = 5)
  b <- dea_boot(dea(d$x, d$y), B = 10, seed = 1, progress = FALSE)
  expect_identical(nobs(b), 20L)
})

test_that("nobs() on an rts table and a subsample is the number of DMUs", {
  d <- dea_sim(20, 2, 1, seed = 1)
  # So few draws leave some DMUs without an interval, and it says so.
  s <- suppressWarnings(
    dea_subsample(dea(d$x, d$y), m = 10, B = 20, seed = 1, progress = FALSE)
  )
  expect_identical(nobs(s), 20L)
  expect_identical(nobs(dea_rts(d$x, d$y)), 20L)
})
