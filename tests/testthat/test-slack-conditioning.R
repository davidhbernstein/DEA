# B2: `efficient` must not depend on the order of the rows, nor on whether
# dominated DMUs are in the data. Every case below flipped at least one flag
# in 1.1.0 (the B2 sweep: dea_sim, rows reordered with set.seed(1000 + seed),
# dominated DMUs deleted and the rest reordered with set.seed(2000 + seed)).

slack_dominated <- function(X, Y) {
  n <- nrow(X)
  vapply(seq_len(n), function(j) {
    any(vapply(seq_len(n), function(k) {
      k != j && all(X[k, ] <= X[j, ]) && all(Y[k, ] >= Y[j, ]) &&
        (any(X[k, ] < X[j, ]) || any(Y[k, ] > Y[j, ]))
    }, logical(1)))
  }, logical(1))
}

slack_cases <- list(
  list(100, 5, 3, "vrs", "out", 2),  list(100, 5, 3, "vrs", "out", 8),
  list(100, 5, 3, "vrs", "out", 14), list(100, 5, 3, "vrs", "out", 17),
  list(100, 5, 3, "ndrs", "out", 1),  list(100, 5, 3, "ndrs", "out", 2),
  list(100, 5, 3, "ndrs", "out", 8),  list(100, 5, 3, "ndrs", "out", 13),
  list(200, 2, 1, "vrs", "out", 16), list(200, 2, 1, "ndrs", "out", 16),
  list(200, 3, 2, "ndrs", "out", 3),  list(200, 5, 3, "vrs", "in", 11),
  list(200, 5, 3, "vrs", "out", 7),  list(200, 5, 3, "vrs", "out", 11),
  list(200, 5, 3, "ndrs", "in", 19), list(200, 5, 3, "ndrs", "out", 14)
)

test_that("efficient is unchanged by reordering the rows", {
  for (cs in slack_cases) {
    n <- cs[[1]]
    s <- cs[[6]]
    d <- dea_sim(n, cs[[2]], cs[[3]], seed = s)
    f1 <- dea(d$x, d$y, rts = cs[[4]], orientation = cs[[5]])
    set.seed(1000 + s)
    perm <- sample(n)
    f2 <- dea(d$x[perm, ], d$y[perm, ], rts = cs[[4]], orientation = cs[[5]])
    lab <- paste(unlist(cs), collapse = " ")
    expect_identical(unname(f2$efficient), unname(f1$efficient[perm]),
      label = lab
    )
    expect_equal(unname(f2$eff), unname(f1$eff[perm]),
      tolerance = 1e-10,
      label = lab
    )
    expect_true(all(f2$status == 0L), label = lab)
  }
})

test_that("efficient is unchanged by deleting dominated DMUs", {
  for (cs in slack_cases) {
    n <- cs[[1]]
    s <- cs[[6]]
    d <- dea_sim(n, cs[[2]], cs[[3]], seed = s)
    f1 <- dea(d$x, d$y, rts = cs[[4]], orientation = cs[[5]])
    keep <- which(!slack_dominated(d$x, d$y))
    set.seed(2000 + s)
    kk <- keep[sample(length(keep))]
    f2 <- dea(d$x[kk, ], d$y[kk, ], rts = cs[[4]], orientation = cs[[5]])
    lab <- paste(unlist(cs), collapse = " ")
    expect_identical(unname(f2$efficient), unname(f1$efficient[kk]),
      label = lab
    )
  }
})

test_that("a vertex keeps no slack that its peers cannot produce", {
  # 1.1.0 gave DMU 165 a slack of 8.9e-6 (in column-mean units) on its
  # first input, from a lambda that put 3.6e-5 on DMUs 146 and 194. Those
  # two, renormalised, use 1e-4 MORE of the third input than DMU 165 does,
  # so no point of the technology has that slack.
  d <- dea_sim(200, 3, 2, seed = 3)
  f <- dea(d$x, d$y, rts = "ndrs", orientation = "out")
  expect_equal(unname(f$eff[165]), 1)
  expect_true(all(f$slack_x[165, ] == 0) && all(f$slack_y[165, ] == 0))
  expect_true(unname(f$efficient[165]))
  pk <- peers(f)
  expect_identical(pk$peer[pk$dmu == 165], 165L)
})

test_that("a vertex with a real slack keeps it", {
  # DMU 3 is its own vertex under vrs (the only DMU with y = 3), and DMU 4
  # makes the same output with less of the second input, so the slack
  # program without DMU 3 is feasible and gives that slack.
  x <- cbind(c(1, 2, 3, 3, 5), c(4, 3, 2, 1.5, 1))
  y <- cbind(c(1, 2, 3, 3, 3.5))
  f <- suppressWarnings(dea(x, y, rts = "vrs", orientation = "in"))
  expect_equal(unname(f$eff[3]), 1)
  expect_equal(unname(f$slack_x[3, ]), c(0, 0.5))
  expect_false(unname(f$efficient[3]))
})

test_that("the first DMU of a sweep is scored as accurately as the rest", {
  # 1.1.0 scored the DMU in row 1 at phi = 1 + 1.74e-6 here, from a first
  # solve that missed sum(lambda) = 1 by 9e-6 while reporting status 0; the
  # slack stage was then infeasible and the fit warned (n = 200) or stopped
  # with "missing value where TRUE/FALSE needed" (n = 300).
  for (n in c(200, 300)) {
    d <- dea_sim(n, 5, 3, seed = 7)
    set.seed(1007)
    perm <- sample(n)
    f1 <- dea(d$x, d$y, rts = "vrs", orientation = "out")
    expect_no_warning(
      f2 <- dea(d$x[perm, ], d$y[perm, ], rts = "vrs", orientation = "out")
    )
    expect_true(all(f2$status == 0L))
    expect_equal(unname(f2$eff), unname(f1$eff[perm]), tolerance = 1e-10)
    expect_identical(unname(f2$efficient), unname(f1$efficient[perm]))
  }
})
