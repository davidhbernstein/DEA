# dea_mean(): inference about mean efficiency, Kneip, Simar and Wilson (2015).

test_that("the pieces are the paper's formulas, recomputed by hand", {
  # A split is random, so the draw is repeated here from the same seed and the
  # halves scored by dea() itself, a different path from dea_mean()'s own.
  d <- dea_sim(31, 2, 2, returns = 0.8, seed = 4)
  for (rts in c("vrs", "crs")) {
    for (ori in c("in", "out")) {
      f <- dea(d$x, d$y, rts = rts, orientation = ori)
      m <- dea_mean(f, mu = 0.8, splits = 2, seed = 11)
      kappa <- if (rts == "vrs") 2 / 5 else 1 / 2
      set.seed(11)
      b <- vapply(1:2, function(k) {
        i <- sample.int(31, 15)
        h <- list(i, setdiff(1:31, i))
        s <- vapply(h, function(j) {
          mean(suppressWarnings(dea(d$x[j, ], d$y[j, ],
            rts = rts, orientation = ori
          ))$eff)
        }, 0)
        (mean(s) - mean(f$eff)) / (2^kappa - 1)
      }, 0)
      info <- paste(rts, ori)
      expect_equal(m$bias_splits, b, tolerance = 1e-9, info = info)
      nk <- if (rts == "vrs") floor(31^0.8) else 31
      se <- sqrt(mean((f$eff - mean(f$eff))^2) / nk)
      expect_equal(m$n_kappa, nk, info = info)
      expect_equal(m$se, se, tolerance = 1e-12, info = info)
      est <- mean(f$eff) - mean(b)
      expect_equal(m$estimate, est, tolerance = 1e-9, info = info)
      expect_equal(unname(m$ci), est + c(-1, 1) * qnorm(0.975) * se,
        tolerance = 1e-9, info = info
      )
      expect_equal(m$p_value, 2 * pnorm(-abs((est - 0.8) / se)),
        tolerance = 1e-9, info = info
      )
    }
  }
})

test_that("n_kappa follows p + q, and is n while kappa >= 1/2", {
  nk <- function(p, q, rts) {
    d <- dea_sim(64, p, q, seed = 1)
    dea_mean(dea(d$x, d$y, rts = rts), splits = 1, seed = 1)$n_kappa
  }
  expect_identical(nk(1, 1, "vrs"), 64L)
  # kappa = 1/2 exactly: 64, not 63 through rounding.
  expect_identical(nk(2, 1, "vrs"), 64L)
  expect_identical(nk(2, 2, "vrs"), as.integer(floor(64^0.8)))
  # 64^(2/3) is 16 exactly, and floating point must not make it 15.
  expect_identical(nk(3, 2, "vrs"), 16L)
  expect_identical(nk(2, 2, "crs"), 64L)
  expect_identical(nk(3, 2, "crs"), as.integer(floor(64^0.8)))
})

test_that("the correction moves the mean toward the truth in both directions", {
  # Input scores are biased up and output scores down; the bias estimate has
  # to carry the sign. The mean over 20 samples is compared with the known
  # population means of dea_sim()'s exponential design under crs.
  est <- vapply(1:20, function(s) {
    d <- dea_sim(80, 2, 1, seed = s)
    a <- dea_mean(dea(d$x, d$y, rts = "crs"), splits = 3, seed = s)
    b <- dea_mean(dea(d$x, d$y, rts = "crs", orientation = "out"),
      splits = 3, seed = s
    )
    c(
      a$mean_eff - mean(d$theta), a$estimate - mean(d$theta),
      b$mean_eff - mean(d$phi), b$estimate - mean(d$phi)
    )
  }, numeric(4))
  m <- rowMeans(est)
  expect_gt(m[1], 0)
  expect_lt(m[3], 0)
  expect_lt(abs(m[2]), abs(m[1]) / 2)
  expect_lt(abs(m[4]), abs(m[3]) / 2)
})

test_that("seed, units and centre", {
  d <- dea_sim(40, 2, 2, returns = 0.8, seed = 2)
  f <- dea(d$x, d$y)
  a <- dea_mean(f, seed = 5)
  set.seed(1)
  before <- .Random.seed
  expect_identical(dea_mean(f, seed = 5)$ci, a$ci)
  expect_identical(.Random.seed, before)
  g <- dea(sweep(d$x, 2, c(1000, 0.01), "*"), d$y * 7)
  expect_equal(dea_mean(g, seed = 5)$ci, a$ci, tolerance = 1e-8)
  # The two centres share the width and differ in the middle.
  s <- dea_mean(f, seed = 5, centre = "subset")
  expect_equal(s$se, a$se)
  expect_equal(s$bias, a$bias)
  expect_false(isTRUE(all.equal(s$estimate, a$estimate)))
  # Without mu there is an interval and no test.
  expect_true(is.na(a$p_value))
  expect_output(print(a), "bias-corrected mean", fixed = TRUE)
  expect_output(print(dea_mean(f, mu = 0.7, seed = 1)), "H0: mean = 0.7",
    fixed = TRUE
  )
})

test_that("what the theorems do not cover is refused", {
  d <- dea_sim(30, 2, 1, seed = 3)
  no <- function(object, msg, ...) {
    expect_error(dea_mean(object, ...), msg, fixed = TRUE)
  }
  f <- dea(d$x, d$y)
  no(1, "must be a fit from dea()")
  no(dea_sbm(d$x, d$y), "sbm fit")
  no(dea(d$x, d$y, rts = "nirs"), "\"vrs\" and \"crs\"")
  no(dea(d$x, d$y, rts = "fdh"), "far below nominal")
  no(dea(d$x, d$y, rts = "crs", super = TRUE), "super-efficiency")
  no(dea(d$x, d$y, xref = d$x, yref = d$y, rts = "crs"), "reference set IS")
  no(suppressWarnings(dea(d$x[1:7, ], d$y[1:7, ])), "fewer than p + q + 1")
  no(f, "`mu`", mu = -1)
  no(f, "`alpha`", alpha = 1)
  no(f, "`splits`", splits = 1.5)
  no(f, "centre", centre = "median")
})

test_that("nobs() counts every DMU, not n_kappa", {
  d <- dea_sim(60, 3, 2, seed = 4)
  m <- dea_mean(dea(d$x, d$y), splits = 1, seed = 1)
  expect_lt(m$n_kappa, 60L)
  expect_identical(nobs(m), 60L)
})

test_that("variance = \"corrected\" is Simar and Zelenyuk's (2020) eq. 3.1", {
  # Recomputed from the definition (3.1), squared distances of the scores from
  # the BIAS-CORRECTED mean, not from the sum (3.5) that the code uses.
  d <- dea_sim(40, 2, 2, returns = 0.8, seed = 2)
  for (ori in c("in", "out")) {
    f <- dea(d$x, d$y, orientation = ori)
    for (ce in c("full", "subset")) {
      g <- function(...) {
        dea_mean(f, mu = 0.8, splits = 2, centre = ce, seed = 5, ...)
      }
      a <- g()
      b <- g(variance = "corrected")
      s2 <- mean((f$eff - (mean(f$eff) - b$bias))^2)
      expect_equal(b$se, sqrt(s2 / b$n_kappa), tolerance = 1e-12)
      expect_equal(b$statistic, (b$estimate - 0.8) / b$se, tolerance = 1e-12)
      # Only the width moves, and only outwards.
      expect_identical(b[c("estimate", "bias", "sigma")],
        a[c("estimate", "bias", "sigma")]
      )
      expect_gt(b$se, a$se)
      expect_identical(a$variance, "plain")
    }
  }
  expect_output(print(b), "sqrt(sigma^2 + bias^2) / sqrt(", fixed = TRUE)
  expect_output(print(a), "(sigma / sqrt(", fixed = TRUE)
  expect_error(dea_mean(f, variance = "simar"), "variance")
})
