# The heterogeneous bootstrap of Simar and Wilson (2000):
# dea_boot(method = "heterogeneous").

# Five DMUs, two inputs, one output fixed at 1. Under crs the input isoquant
# at y = 1 is the broken line through A = (1, 4), B = (2, 2) and C = (4, 1);
# D = (3, 3) and E = (4, 4) lie behind it.
het5 <- function(rts = "crs") {
  X <- rbind(c(1, 4), c(2, 2), c(4, 1), c(3, 3), c(4, 4))
  Y <- matrix(1, 5, 1)
  # Only what the placement step reads: the technology and the orientation.
  # (With every output equal the kernel itself is singular, so the full
  # setup would refuse this sample, as it should.)
  list(k = 2L, ori = "in", B0 = DEA:::.lp_radial_build(X, Y, rts, "in"))
}

test_that("a drawn mix and score are placed on the frontier as by hand", {
  het <- het5()
  # Angle 45 degrees: the ray (1, 1) meets the isoquant at B = (2, 2); with
  # delta* = 1.25 the pseudo-DMU is (2.5, 2.5).
  # Angle atan(2): the ray (1, 2) meets segment AB, x2 = 6 - 2 x1, at
  # (1.5, 3); with delta* = 2 the pseudo-DMU is (3, 6).
  # Angle atan(1/4): the ray (1, 0.25) meets segment BC, x2 = 3 - x1 / 2, at
  # (4, 1) = C; with delta* = 1 it is C itself.
  pl <- DEA:::.dea_boot_het_place(het,
    oth = matrix(1, 3, 1),
    ang = matrix(atan(c(1, 2, 0.25)), 3, 1),
    s = c(1.25, 2, 1)
  )
  expect_true(all(pl$ok))
  expect_equal(pl$dir, rbind(c(2.5, 2.5), c(3, 6), c(4, 1)), tolerance = 1e-10)

  # Outside the support: a negative output, an angle past pi/2 or below 0.
  bad <- DEA:::.dea_boot_het_place(het,
    oth = matrix(c(-0.1, 1, 1), 3, 1),
    ang = matrix(c(0.5, 1.6, -0.1), 3, 1),
    s = c(1, 1, 1)
  )
  expect_false(any(bad$ok))
})

test_that("under vrs a drawn output the sample cannot produce is not placed", {
  het <- het5(rts = "vrs")
  pl <- DEA:::.dea_boot_het_place(het,
    oth = matrix(c(1, 1.5), 2, 1),
    ang = matrix(atan(1), 2, 1), s = c(1, 1)
  )
  expect_equal(pl$ok, c(TRUE, FALSE))
  expect_equal(pl$dir[1, ], c(2, 2), tolerance = 1e-10)
})

test_that("Campbell's estimator is cov() with no outlier and resists one", {
  # Five points in two dimensions: no Mahalanobis distance can exceed
  # (n - 1) / sqrt(n) = 1.79, under Campbell's d0 = sqrt(2) + 2 / sqrt(2) =
  # 2.83, so every weight is 1 and the estimate is cov() exactly.
  Z <- rbind(c(1, 2), c(2, 1), c(3, 5), c(4, 3), c(6, 4))
  expect_equal(DEA:::.cov_campbell(Z), stats::cov(Z), tolerance = 1e-12)

  set.seed(1)
  Zn <- matrix(stats::rnorm(400), 200, 2)
  Zo <- rbind(Zn, c(60, 60))
  # One gross outlier multiplies the sample variances many times over and
  # leaves the robust estimate where the clean data put it.
  expect_gt(stats::cov(Zo)[1, 1], 10)
  expect_lt(max(abs(DEA:::.cov_campbell(Zo) - DEA:::.cov_campbell(Zn))), 0.1)
})

test_that("each pseudo-DMU lies its drawn score outside the frontier", {
  for (ori in c("in", "out")) {
    for (rts in c("crs", "vrs")) {
      s <- dea_sim(40, p = 2, q = 2, returns = 0.8, seed = 11)
      fit <- dea(s$x, s$y, rts = rts, orientation = ori)
      sc <- DEA:::.dea_scale(fit$x, fit$y, fit$scaling)
      het <- DEA:::.dea_boot_het_setup(
        sc$X, sc$Y, fit$eff, rts, ori,
        "silverman", 40L
      )
      oth <- if (ori == "in") {
        sc$Y[1:6, , drop = FALSE]
      } else {
        sc$X[1:6, , drop = FALSE]
      }
      dm <- if (ori == "in") sc$X[1:6, ] else sc$Y[1:6, ]
      ang <- atan(dm[, 2] / dm[, 1])
      sst <- c(1, 1.1, 1.3, 1.6, 2, 3)
      pl <- DEA:::.dea_boot_het_place(het, oth, matrix(ang, 6, 1), sst)
      expect_true(all(pl$ok))
      Xp <- if (ori == "in") pl$dir else oth
      Yp <- if (ori == "in") oth else pl$dir
      back <- dea(Xp, Yp,
        rts = rts, orientation = ori, xref = sc$X, yref = sc$Y,
        scaling = FALSE
      )$eff
      back <- unname(back)
      # Farrell input efficiency 1/delta*, or output efficiency phi*.
      expect_equal(back, if (ori == "in") 1 / sst else sst,
        tolerance = 1e-8,
        info = paste(ori, rts)
      )
      # The drawn mix is kept.
      expect_equal(atan(pl$dir[, 2] / pl$dir[, 1]), ang, tolerance = 1e-10)
    }
  }
})

test_that("method = \"heterogeneous\" runs both ways and reports skips", {
  s <- dea_sim(30, p = 2, q = 1, returns = 0.8, seed = 4)
  for (ori in c("in", "out")) {
    fit <- dea(s$x, s$y, rts = "vrs", orientation = ori)
    # Under vrs some DMUs fall outside every pseudo-technology here, and the
    # fit says so rather than leaving their NA rows to be found.
    expect_warning(
      b <- dea_boot(fit,
        B = 30, seed = 2, progress = FALSE,
        method = "heterogeneous"
      ),
      "have no bootstrap score",
      fixed = TRUE
    )
    none <- b$n_missing == b$B
    expect_true(any(none))
    expect_true(all(is.na(b$table$bias_corrected[none])))
    expect_false(anyNA(b$table$bias_corrected[!none]))
    expect_identical(b$method, "heterogeneous")
    expect_equal(dim(b$boot), c(30L, 30L))
    expect_equal(unname(b$n_missing), unname(rowSums(is.na(b$boot))))
    expect_true(b$redraws >= 0)
    ok <- b$n_missing < b$B
    # Bias toward 1 in both orientations: theta_hat* above theta_hat on
    # average, phi_hat* below phi_hat.
    if (ori == "in") {
      expect_gt(mean(b$table$bias[ok]), 0)
    } else {
      expect_lt(mean(b$table$bias[ok]), 0)
    }
    expect_true(all(b$table$ci_lower[ok] <= b$table$ci_upper[ok]))
    # Same seed, same answer.
    b2 <- suppressWarnings(dea_boot(fit,
      B = 30, seed = 2, progress = FALSE,
      method = "heterogeneous"
    ))
    expect_identical(b$boot, b2$boot)
  }
  # The default bandwidth is the normal reference rule in p + q = 3
  # dimensions; a number is used as given.
  fit <- dea(s$x, s$y, rts = "crs")
  b <- dea_boot(fit,
    B = 5, seed = 1, progress = FALSE,
    method = "heterogeneous"
  )
  expect_equal(b$bw, (4 / 5)^(1 / 7) * 30^(-1 / 7))
  expect_equal(b$bw_rule, "normal reference")
  b <- dea_boot(fit,
    B = 5, seed = 1, progress = FALSE,
    method = "heterogeneous", bw = 0.1
  )
  expect_equal(b$bw, 0.1)
  # Under crs every drawn output level has a frontier point.
  expect_equal(sum(b$n_missing), 0)
})

test_that("under vrs the sample's edge DMUs have no heterogeneous score", {
  # The pseudo-DMUs are smoothed draws, so the edges of the sample are not
  # reproduced. Input-oriented, the DMU with the largest output lies above every
  # pseudo-technology; output-oriented, each DMU with the smallest value of some
  # input lies below. Both lose every replication, which ?dea_boot documents.
  s <- dea_sim(40, p = 2, q = 1, seed = 1)
  B <- 40
  edge <- list(
    "in" = which(s$y[, 1] == max(s$y[, 1])),
    "out" = unique(unlist(apply(s$x, 2, function(v) which(v == min(v)))))
  )
  for (ori in c("in", "out")) {
    fit <- dea(s$x, s$y, rts = "vrs", orientation = ori)
    # Unscored DMUs are what this test is about, so any warning about them
    # (#56) is expected here rather than asserted.
    b <- suppressWarnings(dea_boot(fit,
      B = B, seed = 1, progress = FALSE,
      method = "heterogeneous"
    ))
    lost <- which(b$n_missing == B)
    expect_true(all(edge[[ori]] %in% lost))
    # On this design every DMU that loses every replication is on the
    # frontier, as the help page describes.
    expect_true(all(fit$efficient[lost]))
    expect_true(all(is.na(b$table$ci_lower[lost])))
    # The homogeneous bootstrap moves each DMU radially and scores them all.
    h <- dea_boot(fit, B = B, seed = 1, progress = FALSE)
    expect_equal(sum(is.na(h$boot)), 0)
  }
})

test_that("method = \"heterogeneous\" refuses what it cannot smooth", {
  s <- dea_sim(25, p = 2, q = 1, seed = 5)
  x <- s$x
  x[3, 1] <- 0
  het <- "heterogeneous"
  expect_error(
    dea_boot(dea(x, s$y, rts = "crs"), B = 5, method = het),
    "first input"
  )
  y <- cbind(s$y, 2)
  expect_error(
    dea_boot(dea(s$x, y, rts = "crs"), B = 5, method = het),
    "collinear"
  )
  expect_error(
    dea_boot(dea(s$x, s$y), B = 5, method = het, bw = -1),
    "single positive number"
  )
})
