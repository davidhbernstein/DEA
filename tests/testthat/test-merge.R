# dea_merge(): potential gains from mergers, Bogetoft and Wang (2005).

# Five DMUs, two inputs, one unit of output each:
#   1 (1,4)  2 (4,1)  3 (2,2)  4 (4,4)  5 (3,6)
# The CRS isoquant runs 1 - 3 - 2. Individual input scores: 1, 1, 1,
# 0.5 (ray to (2,2)) and 0.5 (ray through (1.5,3) on segment 1-3).
# Merger 1+2: (5,5) for 2 units, i.e. (2.5,2.5) for 1 -> E = 2/2.5 = 0.8.
#   Both partners are efficient, so the projections are the data:
#   E* = 0.8, learning = 1; the average firm (2.5,2.5) gives harmony 0.8;
#   size = 1.
# Merger 3+4: (6,6) for 2 -> (3,3) -> E = 2/3. Projections (2,2) + (2,2) =
#   (4,4) for 2 -> E* = 1, learning = 2/3, harmony = 1, size = 1.
five <- function() {
  list(
    x = cbind(a = c(1, 4, 2, 4, 3), b = c(4, 1, 2, 4, 6)),
    y = cbind(q = rep(1, 5))
  )
}

test_that("the five-DMU example matches the hand-worked decomposition", {
  d <- five()
  m <- suppressWarnings(
    dea_merge(d$x, d$y, list(c(1, 2), c(3, 4)), rts = "crs")
  )
  expect_equal(unname(m$individual), c(1, 1, 1, 0.5, 0.5), tolerance = 1e-10)
  expect_equal(unname(m$eff), c(0.8, 2 / 3), tolerance = 1e-10)
  expect_equal(unname(m$estar), c(0.8, 1), tolerance = 1e-10)
  expect_equal(unname(m$learning), c(1, 2 / 3), tolerance = 1e-10)
  expect_equal(unname(m$harmony), c(0.8, 1), tolerance = 1e-10)
  expect_equal(unname(m$size), c(1, 1))
  expect_identical(m$table$merger, c("1+2", "3+4"))
  expect_identical(m$table$members, c(2, 2))
  expect_equal(unname(m$merged_x[1, ]), c(5, 5))
})

# Data for the Benchmarking pins: 30 DMUs, 2 inputs, 2 outputs.
pin_data <- function() {
  set.seed(7)
  n <- 30
  X <- matrix(runif(2 * n, 1, 10), n, 2)
  Y <- matrix((X[, 1]^.4 * X[, 2]^.3) * runif(n, .6, 1), n, 1)
  Y <- cbind(Y, Y * runif(n, .5, 1.5))
  set.seed(8)
  XR <- matrix(runif(80, 1, 10), 40, 2)
  YR <- matrix((XR[, 1]^.4 * XR[, 2]^.3) * runif(40, .6, 1), 40, 1)
  YR <- cbind(YR, YR * runif(40, .5, 1.5))
  list(
    X = X, Y = Y, XR = XR, YR = YR,
    grp = list(
      c(1, 2), c(3, 4, 5), c(6, 20), c(7, 8), c(10, 11),
      c(12, 13, 14, 15)
    )
  )
}

# Values from Benchmarking 0.33, dea.merge(X, Y, make.merge(grp, X = X), ...).
# Benchmarking is not a dependency, so they are typed in. Its "irs" is this
# package's "ndrs".
bench_merge <- list(
  crs_in = list(
    eff = c(
      0.661073426213, 0.900458944512, 0.697794284366, 0.664855558446,
      0.647967959082, 0.682538632986
    ),
    estar = c(
      1, 1, 0.916821176945, 0.996671837647, 0.876918842446,
      0.918575606623
    )
  ),
  vrs_out = list(
    eff = c(
      0.795507022008, 0.710627069523, 0.57887129594, 0.686800397964,
      0.900633417405, 0.402185722715
    ),
    estar = c(
      0.657210301663, 0.685786364739, 0.568470093171, 0.615439103785,
      0.759117694918, 0.373785990813
    ),
    harmony = c(
      1.05065089655, 1.0204603618, 1.00041567565, 1.08896990093,
      1.09013194733, 1.08768375863
    )
  ),
  xref_crs_in = list(
    eff = c(
      0.578208823954, 0.945468267457, 0.745297022023, 0.595565940634,
      0.692394170332, 0.721671007898
    ),
    estar = c(1, 0.929285660093, 1, 0.976131444419, 1, 1)
  )
)

test_that("it agrees with Benchmarking::dea.merge", {
  p <- pin_data()
  a <- dea_merge(p$X, p$Y, p$grp, rts = "crs", orientation = "in")
  expect_equal(unname(a$eff), bench_merge$crs_in$eff, tolerance = 1e-9)
  expect_equal(unname(a$estar), bench_merge$crs_in$estar, tolerance = 1e-9)
  # Under constant returns harmony equals E*, since size is 1.
  expect_equal(unname(a$harmony), bench_merge$crs_in$estar, tolerance = 1e-9)

  b <- dea_merge(p$X, p$Y, p$grp, rts = "vrs", orientation = "out")
  expect_equal(unname(b$eff), bench_merge$vrs_out$eff, tolerance = 1e-9)
  expect_equal(unname(b$estar), bench_merge$vrs_out$estar, tolerance = 1e-9)
  expect_equal(unname(b$harmony), bench_merge$vrs_out$harmony,
    tolerance = 1e-9
  )

  nd <- dea_merge(p$X, p$Y, p$grp, rts = "ndrs", orientation = "in")
  expect_equal(unname(nd$eff), bench_merge$crs_in$eff, tolerance = 1e-9)
})

test_that("a reference set of a different size works and is pinned", {
  p <- pin_data()
  m <- dea_merge(p$X, p$Y, p$grp,
    rts = "crs", orientation = "in",
    xref = p$XR, yref = p$YR
  )
  expect_identical(m$nref, 40L)
  expect_false(m$self_ref)
  expect_equal(unname(m$eff), bench_merge$xref_crs_in$eff, tolerance = 1e-9)
  expect_equal(unname(m$estar), bench_merge$xref_crs_in$estar,
    tolerance = 1e-9
  )
  expect_output(print(m), "reference DMUs: 40")
})

test_that("eff is exactly learning x harmony x size; size is 1 under crs", {
  d <- dea_sim(60, 2, 2, seed = 4)
  set.seed(4)
  prs <- replicate(25, sample(60, 3), simplify = FALSE)
  cfgs <- list(
    c("crs", "in"), c("crs", "out"), c("vrs", "out"),
    c("ndrs", "in")
  )
  for (cfg in cfgs) {
    info <- paste(cfg, collapse = " ")
    m <- dea_merge(d$x, d$y, prs, rts = cfg[1], orientation = cfg[2])
    ok <- !is.na(m$eff)
    expect_true(all(ok), info = info)
    expect_equal(unname((m$learning * m$harmony * m$size)[ok]),
      unname(m$eff[ok]),
      tolerance = 1e-10, info = info
    )
    if (cfg[1] == "crs") expect_true(all(m$size == 1))
  }
})

test_that("a merger of one DMU decomposes into its own score", {
  d <- dea_sim(40, 2, 1, seed = 6)
  m <- dea_merge(d$x, d$y, as.list(1:40), rts = "vrs", orientation = "out")
  expect_equal(unname(m$eff), unname(m$individual), tolerance = 1e-9)
  expect_true(all(m$estar == 1))
  expect_equal(unname(m$learning), unname(m$individual), tolerance = 1e-9)
  expect_true(all(m$harmony == 1))
  expect_true(all(m$size == 1))
})

test_that("a merged unit outside a vrs technology is NA, not Inf", {
  d <- five()
  w <- character(0)
  m <- withCallingHandlers(
    dea_merge(d$x, d$y, list(c(1, 2), c(3, 4)), rts = "vrs"),
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    }
  )
  expect_true(any(grepl("2 of 2 merger(s) lie outside", w, fixed = TRUE)))
  expect_true(all(is.na(m$eff)))
  expect_true(all(is.na(m$learning)))
  expect_true(all(is.na(m$size)))
  # The harmony point is an average of efficient points, so it is feasible.
  expect_equal(unname(m$harmony), c(0.8, 1), tolerance = 1e-10)
  expect_identical(unname(m$status[, "merged"]), c(2L, 2L))
})

test_that("a partner with no score of its own is refused", {
  p <- pin_data()
  # Under vrs, output orientation, DMU 4 uses less of an input than any of
  # the 40 reference DMUs, so its own program is infeasible.
  expect_error(
    suppressWarnings(
      dea_merge(p$X, p$Y, p$grp,
        rts = "vrs", orientation = "out",
        xref = p$XR, yref = p$YR
      )
    ),
    "DMU(s) 4 in a merger have no score",
    fixed = TRUE
  )
})

test_that("`groups` is validated and named mergers keep their names", {
  d <- dea_sim(10, 1, 1, seed = 1)
  rownames(d$x) <- rownames(d$y) <- LETTERS[1:10]
  m <- suppressWarnings(
    dea_merge(d$x, d$y, list(east = c("A", "B"), c(3, 4)), rts = "crs")
  )
  expect_identical(m$table$merger, c("east", "C+D"))
  expect_error(dea_merge(d$x, d$y, c(1, 2)), "must be a list")
  expect_error(dea_merge(d$x, d$y, list(c("A", "Z"))), "not in the data: Z")
  expect_error(dea_merge(d$x, d$y, list(c(1, 11))), "outside 1 to 10")
  expect_error(dea_merge(d$x, d$y, list(c(1, 1))), "same DMU twice")
  expect_error(dea_merge(d$x, d$y, list(c(1.5, 2))), "positions")
  expect_error(dea_merge(d$x, d$y, list(1:2), rts = "fdh"), "rts")
  expect_error(dea_merge(d$x, d$y, list(1:2), super = TRUE), "super")
})

test_that("print shows the decomposition", {
  d <- dea_sim(30, 2, 1, seed = 2)
  m <- dea_merge(d$x, d$y, list(1:2, 3:5), rts = "crs")
  expect_output(print(m), "eff = learning x harmony x size")
  expect_output(print(m), "with that share of its inputs")
  m2 <- dea_merge(d$x, d$y, list(1:2), rts = "vrs", orientation = "out")
  expect_output(print(m2), "expand its outputs")
})

test_that("plot and nobs read a merger fit", {
  d <- dea_sim(30, 2, 1, seed = 2)
  m <- dea_merge(d$x, d$y, list(1:2, 3:5), rts = "crs")
  expect_identical(nobs(m), 30L)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_identical(plot(m), m)
  expect_identical(plot(m, main = "two mergers"), m)
  # Mergers outside a vrs technology: their eff, learning and size are NA,
  # and the harmony bars that remain are still drawn.
  x <- cbind(a = c(1, 4, 2, 4, 3), b = c(4, 1, 2, 4, 6))
  y <- cbind(q = rep(1, 5))
  v <- suppressWarnings(dea_merge(x, y, list(c(1, 2), c(3, 4)), rts = "vrs"))
  expect_identical(plot(v), v)
  # With no component left at all there is nothing to draw, and it says why.
  v$table[c("learning", "harmony", "size")] <- NA_real_
  expect_error(plot(v), "No merger in this fit has a score", fixed = TRUE)
})

test_that("a DMU in no merger needs no score of its own", {
  # Against this reference set DMU 3 has no output-oriented score: it uses
  # less input than any reference DMU. It is in no merger, so the 1+2 merger
  # must come out as if DMU 3 were not in the data.
  x <- c(6, 8, 1)
  y <- c(3, 5, 2)
  xr <- c(5, 7, 10)
  yr <- c(2, 6, 7)
  for (ori in c("in", "out")) {
    v <- suppressWarnings(dea_merge(x, y,
      groups = list(c(1, 2)), rts = "vrs",
      orientation = ori, xref = xr, yref = yr
    ))
    w <- suppressWarnings(dea_merge(x[1:2], y[1:2],
      groups = list(c(1, 2)), rts = "vrs",
      orientation = ori, xref = xr, yref = yr
    ))
    cols <- c("eff", "estar", "learning", "harmony", "size")
    expect_equal(v$table[cols], w$table[cols], tolerance = 1e-12)
  }
  v <- suppressWarnings(dea_merge(x, y,
    groups = list(c(1, 2)), rts = "vrs",
    orientation = "out", xref = xr, yref = yr
  ))
  expect_true(is.na(v$individual[[3]]))
})
