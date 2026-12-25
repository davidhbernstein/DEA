# dea_outlier(): Wilson's (1993) ratio-of-determinants statistic.

# Five DMUs, one input and one output, Z = [x y]:
#   (1,1) (2,1) (1,2) (2,2) (4,1)
# Z'Z = [[26, 13], [13, 11]], det = 117.
# Removing one DMU at a time leaves
#   DMU 1: [[25,12],[12,10]] -> 106     DMU 2: [[22,11],[11,10]] -> 99
#   DMU 3: [[25,11],[11, 7]] ->  54     DMU 4: [[22, 9],[ 9, 7]] -> 73
#   DMU 5: [[10, 9],[ 9,10]] ->  19
# Removing two: {2,5} leaves (1,1),(1,2),(2,2): [[6,7],[7,9]] -> 5;
# {3,5} leaves (1,1),(2,1),(2,2): [[9,7],[7,6]] -> 5; {4,5} -> 11;
# {3,4} leaves (1,1),(2,1),(4,1): [[21,7],[7,3]] -> 14; {1,5} -> 17.
five <- function() list(x = c(1, 2, 1, 2, 4), y = c(1, 1, 2, 2, 1))

test_that("the five-DMU example matches the hand-worked determinants", {
  d <- five()
  o <- dea_outlier(d$x, d$y, ndel = 2)
  s1 <- o$subsets[o$subsets$deleted == 1, ]
  expect_equal(s1$ratio, c(19, 54, 73, 99, 106) / 117, tolerance = 1e-12)
  expect_equal(s1$dmus, c("5", "3", "4", "2", "1"))
  expect_equal(unname(o$rmin), c(19, 5) / 117, tolerance = 1e-12)
  s2 <- o$subsets[o$subsets$deleted == 2, ]
  # The tie at 5/117 keeps the lexicographic order of the subsets.
  expect_equal(s2$dmus[1:5], c("2, 5", "3, 5", "4, 5", "3, 4", "1, 5"))
  expect_equal(s2$ratio[1:5], c(5, 5, 11, 14, 17) / 117, tolerance = 1e-12)
  expect_equal(o$imat, matrix(c(5L, 2L, NA, 5L), 2, 2))
  expect_equal(s2$log_ratio[2], 0, tolerance = 1e-12)
  expect_equal(o$ratio[2, ], c(`1` = log(54 / 19), `2` = 0), tolerance = 1e-12)
})

test_that("it agrees with Benchmarking::outlier.ap", {
  # Values from Benchmarking 0.33, outlier.ap(x, y, NDEL = 3, NLEN = 10), on
  # the data below. Benchmarking is not a dependency, so they are typed in.
  set.seed(42)
  n <- 25
  x <- matrix(runif(2 * n, 1, 10), n, 2)
  y <- matrix((x[, 1] * x[, 2])^0.4 * runif(n, .6, 1), n, 1)
  x[7, 1] <- 30
  y[19, 1] <- y[19, 1] * 3
  o <- dea_outlier(x, y, ndel = 3, nlen = 10)
  expect_equal(unname(o$rmin),
    c(0.155761260326932, 0.0225017898226428, 0.0170288451772095),
    tolerance = 1e-10
  )
  expect_equal(unname(o$ratio[2, ]),
    c(0.903927685955541, 1.69283048013307, 0.0139024352446009),
    tolerance = 1e-10
  )
  expect_equal(unname(o$ratio[10, ]),
    c(1.7790528706661, 1.82191094593313, 0.130888432927438),
    tolerance = 1e-10
  )
  expect_equal(o$imat, matrix(c(19L, 7L, 7L, NA, 19L, 19L, NA, NA, 21L), 3, 3))
})

test_that("removing one DMU gives 1 minus its leverage (closed form)", {
  d <- dea_sim(40, 2, 2, seed = 3)
  o <- dea_outlier(d$x, d$y, ndel = 1, nlen = 40)
  Z <- cbind(d$x, d$y)
  h <- stats::hatvalues(stats::lm(rnorm(40) ~ Z - 1))
  s <- o$subsets
  expect_equal(s$ratio, unname(1 - h[unlist(s$index)]), tolerance = 1e-10)
  # The leverages sum to the number of columns.
  expect_equal(sum(1 - s$ratio), 4, tolerance = 1e-10)
})

test_that("the closed forms agree with the general determinant", {
  d <- dea_sim(15, 2, 1, seed = 8)
  Z <- cbind(d$x, d$y)
  H <- Z %*% solve(crossprod(Z)) %*% t(Z)
  for (r in 2:3) {
    cmb <- utils::combn(15, r)
    gen <- apply(cmb, 2L, function(L) det(diag(r) - H[L, L, drop = FALSE]))
    expect_equal(DEA:::.wilson_ratios(H, cmb, r), gen, tolerance = 1e-10)
  }
  # And the general path with r = 4 against the definition itself.
  o <- dea_outlier(d$x, d$y, ndel = 4, nlen = 5)
  L <- o$imat[4, ]
  expect_equal(unname(o$rmin[4]),
    det(crossprod(Z[-L, ])) / det(crossprod(Z)),
    tolerance = 1e-10
  )
})

test_that("rescaling a column leaves every ratio unchanged", {
  d <- dea_sim(30, 2, 1, seed = 5)
  a <- dea_outlier(d$x, d$y, ndel = 2)
  x2 <- d$x
  x2[, 1] <- x2[, 1] * 1000
  b <- dea_outlier(x2, d$y * 0.01, ndel = 2)
  expect_equal(a$subsets$ratio, b$subsets$ratio, tolerance = 1e-10)
  expect_identical(a$imat, b$imat)
})

test_that("an outlier that is DMU 1 is found (outlier.ap reports NA there)", {
  set.seed(1)
  n <- 12
  x <- matrix(runif(n, 1, 2))
  y <- matrix(x[, 1] * runif(n, .5, 1))
  x[1, 1] <- 10
  y[1, 1] <- 1
  o <- dea_outlier(x, y, ndel = 2)
  expect_identical(o$imat[1, 1], 1L)
  # The same DMU moved to the end is still found, as row 12.
  p <- dea_outlier(x[c(2:12, 1), , drop = FALSE], y[c(2:12, 1), , drop = FALSE],
    ndel = 1
  )
  expect_identical(p$imat[1, 1], 12L)
  expect_equal(unname(p$rmin), unname(o$rmin[1]), tolerance = 1e-12)
})

test_that("a group that removes a whole dimension gets ratio 0", {
  # Without DMUs 4 and 5 the rest are all (1, 1): rank 1, so det 0.
  o <- dea_outlier(c(1, 1, 1, 1, 3), c(1, 1, 1, 2, 1), ndel = 2)
  expect_equal(unname(o$rmin[2]), 0)
  expect_identical(o$imat[2, ], c(4L, 5L))
  expect_true(all(is.infinite(o$ratio[-1, 2])))
})

test_that("`fit` marks DMUs that are efficient and in no other reference set", {
  d <- dea_sim(30, 2, 1, seed = 11)
  f <- dea(d$x, d$y)
  iso <- f$dmu[DEA:::.dea_self_referencing(f)]
  o <- dea_outlier(d$x, d$y, ndel = 2, fit = f)
  expect_identical(o$isolated, iso)
  first <- o$subsets[1, ]
  expect_identical(
    first$isolated,
    paste(intersect(strsplit(first$dmus, ", ")[[1]], iso),
      collapse = ", "
    )
  )
  expect_output(print(o), "no other DMU's reference set")
  expect_error(
    dea_outlier(d$x, d$y, fit = dea(d$x[1:20, ], d$y[1:20, ])),
    "same 30 DMUs"
  )
  expect_error(
    dea_outlier(d$x, d$y, fit = dea(d$x, d$y, xref = d$x, yref = d$y)),
    "scored against"
  )
  expect_error(dea_outlier(d$x, d$y, fit = list(n = 30)), "dea\\(\\) fit")
})

test_that("dea_outlier() refuses what it cannot compute", {
  d <- dea_sim(20, 2, 1, seed = 2)
  expect_error(dea_outlier(d$x, d$y, ndel = 0), "single whole number")
  expect_error(dea_outlier(d$x, d$y, ndel = 1.5), "single whole number")
  expect_error(dea_outlier(d$x, d$y, nlen = 1), "at least 2")
  expect_error(
    dea_outlier(d$x[1:5, ], d$y[1:5, , drop = FALSE], ndel = 3),
    "at least p \\+ q \\+ ndel = 6"
  )
  expect_error(dea_outlier(cbind(d$x, d$x[, 1] * 2), d$y), "linearly dependent")
  big <- dea_sim(60, 2, 1, seed = 2)
  expect_error(dea_outlier(big$x, big$y, ndel = 5), "subsets, more than")
  expect_error(dea_outlier(d$x, d$y, xref = d$x), "xref")
})

test_that("print and plot work and return their input", {
  d <- dea_sim(20, 1, 1, seed = 4)
  o <- dea_outlier(d$x, d$y, ndel = 3, nlen = 8)
  expect_output(print(o), "Wilson \\(1993\\)")
  expect_identical(nrow(o$ratio), 8L)
  pdf(NULL)
  on.exit(dev.off())
  expect_identical(plot(o), o$ratio)
  expect_named(o$subsets, c(
    "deleted", "rank", "ratio", "log_ratio", "dmus",
    "index"
  ))
})

test_that(paste0(
  "a group that leaves a rank-deficient remainder has ratio exactly 0, and ",
  "the rest Inf"
), {
  # Integer data with many ties. Removing DMUs 5 and 10 leaves the other
  # eight spanning only four of the five columns, so R = 0 in exact
  # arithmetic; the determinant itself comes out near 1e-16, which used to
  # rank these groups by rounding noise and give log ratios near 33.
  x <- cbind(
    c(5, 9, 5, 5, 5, 5, 9, 5, 5, 9), c(5, 5, 9, 5, 5, 9, 9, 5, 5, 5),
    c(9, 9, 9, 1, 9, 5, 5, 9, 5, 1)
  )
  y <- cbind(c(9, 9, 9, 1, 1, 5, 5, 9, 5, 9), c(5, 9, 9, 9, 9, 9, 5, 5, 9, 5))
  Z <- cbind(x, y)
  expect_identical(qr(Z[-c(5, 10), ])$rank, 4L)
  expect_identical(qr(Z[-c(5, 7), ])$rank, 5L)

  w <- dea_outlier(x, y, ndel = 3)
  expect_identical(unname(w$rmin[2:3]), c(0, 0))
  expect_gt(w$rmin[[1]], 0.13)
  # Size 2: only {5, 10} is degenerate, so it ties with itself at 0 and
  # every other group is infinitely far.
  expect_identical(w$imat[2, 1:2], c(5L, 10L))
  expect_identical(unname(w$ratio[, 2]), c(0, rep(Inf, nrow(w$ratio) - 1L)))
  # Size 3: several groups are degenerate; they all tie at 0, in combn()
  # order, so the first is {1, 5, 10} on every platform.
  expect_identical(w$imat[3, ], c(1L, 5L, 10L))
  z3 <- w$subsets[w$subsets$deleted == 3, ]
  expect_true(all(z3$log_ratio[z3$ratio == 0] == 0))
  expect_true(all(is.infinite(z3$log_ratio[z3$ratio > 0])))
  expect_false(any(is.nan(w$ratio)))
})

test_that("nobs() on an outlier fit is the number of DMUs", {
  d <- dea_sim(20, 2, 1, seed = 5)
  expect_identical(nobs(dea_outlier(d$x, d$y)), 20L)
})
