# C10 (#8): data sets whose published tables the package must reproduce.
#
# Both are typed from
#   Charnes, A., Cooper, W. W., Lewin, A. Y. and Seiford, L. M. (eds) (1994).
#   Data Envelopment Analysis: Theory, Methodology, and Applications.
#   Boston: Kluwer.
# Neither appears in another R package (checked against Benchmarking, deaR,
# DJL, npsf and rDEA), so no other copy's licence bears on them. The page
# numbers are the book's printed ones.

# ---------------------------------------------------------------------------
# 1. The seven-DMU example of chapter 2 (figure 2-1, p. 25): one input x, one
# output y. Its tables give the solution of every basic model.
# ---------------------------------------------------------------------------
ccls_x <- c(2, 3, 6, 9, 5, 4, 10)
ccls_y <- c(2, 5, 7, 8, 3, 1, 7)

test_that("the chapter 2 example reproduces table 2-1 (additive model)", {
  a <- dea_add(ccls_x, ccls_y, rts = "vrs", measure = "unweighted")
  # z* = -(sum of slacks): 0 0 0 0 -4 -5 -4.
  expect_equal(unname(a$eff), c(0, 0, 0, 0, 4, 5, 4), tolerance = 1e-9)
  s <- unname(slacks(a))
  # s- (input) and s+ (output).
  expect_equal(s[, 1], c(0, 0, 0, 0, 2, 1, 4), tolerance = 1e-9)
  expect_equal(s[, 2], c(0, 0, 0, 0, 2, 4, 0), tolerance = 1e-9)
})

test_that("the chapter 2 example reproduces tables 2-2 and 2-3 (BCC)", {
  fi <- dea(ccls_x, ccls_y, rts = "vrs", orientation = "in", multipliers = TRUE)
  expect_equal(unname(fi$eff), c(1, 1, 1, 1, 7 / 15, 1 / 2, 3 / 5),
    tolerance = 1e-10
  )
  si <- unname(slacks(fi))
  expect_equal(si[, 1], rep(0, 7), tolerance = 1e-9)        # s-
  expect_equal(si[, 2], c(0, 0, 0, 0, 0, 1, 0), tolerance = 1e-9)  # s+
  pk <- peers(fi, matrix = TRUE)
  expect_equal(pk$lambda[pk$dmu == 5 & pk$peer == 1], 2 / 3, tolerance = 1e-9)
  expect_equal(pk$lambda[pk$dmu == 5 & pk$peer == 2], 1 / 3, tolerance = 1e-9)
  expect_equal(pk$lambda[pk$dmu == 6 & pk$peer == 1], 1, tolerance = 1e-9)
  expect_equal(pk$lambda[pk$dmu == 7 & pk$peer == 3], 1, tolerance = 1e-9)
  # Dual (mu, v, u0) for the inefficient DMUs whose supporting facet is
  # unique, 5 and 7. The book writes u0 with the opposite sign: its
  # w = mu y_o - v x_o + u0, this package's u_y y_o - v_x x_o - u0.
  m <- unname(as.matrix(multipliers(fi)))
  expect_equal(m[5, ], c(1 / 5, 1 / 15, -4 / 15), tolerance = 1e-9)
  expect_equal(m[7, ], c(1 / 10, 3 / 20, 9 / 20), tolerance = 1e-9)

  fo <- dea(ccls_x, ccls_y,
    rts = "vrs", orientation = "out", multipliers = TRUE
  )
  expect_equal(unname(fo$eff), c(1, 1, 1, 1, 19 / 9, 17 / 3, 8 / 7),
    tolerance = 1e-10
  )
  so <- unname(slacks(fo))
  expect_equal(so[, 1], c(0, 0, 0, 0, 0, 0, 1), tolerance = 1e-9)  # s-
  expect_equal(so[, 2], rep(0, 7), tolerance = 1e-9)               # s+
  pk <- peers(fo, matrix = TRUE)
  expect_equal(pk$lambda[pk$dmu == 5 & pk$peer == 2], 1 / 3, tolerance = 1e-9)
  expect_equal(pk$lambda[pk$dmu == 5 & pk$peer == 3], 2 / 3, tolerance = 1e-9)
  expect_equal(pk$lambda[pk$dmu == 6 & pk$peer == 2], 2 / 3, tolerance = 1e-9)
  expect_equal(pk$lambda[pk$dmu == 6 & pk$peer == 3], 1 / 3, tolerance = 1e-9)
  expect_equal(pk$lambda[pk$dmu == 7 & pk$peer == 4], 1, tolerance = 1e-9)
  # (v, mu, v0) for DMUs 5 and 6, same sign convention as above.
  m <- unname(as.matrix(multipliers(fo)))
  expect_equal(m[5, ], c(2 / 9, 1 / 3, -1), tolerance = 1e-9)
  expect_equal(m[6, ], c(2 / 3, 1, -3), tolerance = 1e-9)
})

test_that("the chapter 2 example reproduces tables 2-4 and 2-5 (CCR)", {
  fi <- dea(ccls_x, ccls_y, rts = "crs", orientation = "in", multipliers = TRUE)
  expect_equal(
    unname(fi$eff), c(3 / 5, 1, 7 / 10, 8 / 15, 9 / 25, 3 / 20, 21 / 50),
    tolerance = 1e-10
  )
  expect_equal(unname(slacks(fi)), matrix(0, 7, 2), tolerance = 1e-9)
  pk <- peers(fi, matrix = TRUE)
  expect_true(all(pk$peer == 2))
  expect_equal(pk$lambda, c(.4, 1, 1.4, 1.6, .6, .2, 1.4), tolerance = 1e-9)
  # Only DMU 2 spans the cone, so every multiplier is unique: (v, mu).
  expect_equal(unname(as.matrix(multipliers(fi))),
    cbind(
      c(1 / 2, 1 / 3, 1 / 6, 1 / 9, 1 / 5, 1 / 4, 1 / 10),
      c(3 / 10, 1 / 5, 1 / 10, 1 / 15, 3 / 25, 3 / 20, 3 / 50)
    ),
    tolerance = 1e-9
  )

  fo <- dea(ccls_x, ccls_y,
    rts = "crs", orientation = "out", multipliers = TRUE
  )
  expect_equal(
    unname(fo$eff), c(5 / 3, 1, 10 / 7, 15 / 8, 25 / 9, 20 / 3, 50 / 21),
    tolerance = 1e-10
  )
  pk <- peers(fo, matrix = TRUE)
  expect_equal(pk$lambda, c(2 / 3, 1, 2, 3, 5 / 3, 4 / 3, 10 / 3),
    tolerance = 1e-9
  )
  expect_equal(unname(as.matrix(multipliers(fo))),
    cbind(
      c(5 / 6, 1 / 3, 5 / 21, 5 / 24, 5 / 9, 5 / 3, 5 / 21),
      c(1 / 2, 1 / 5, 1 / 7, 1 / 8, 1 / 3, 1, 1 / 7)
    ),
    tolerance = 1e-9
  )
})

# ---------------------------------------------------------------------------
# 2. Highway maintenance patrols, region 20 (table 4-7, p. 84; a subset of the
# data of Cook, Roll and Kazakov, chapter 10). Outputs AREA, TRAFFIC,
# SAFETY; inputs MAINTAIN, CAPITAL; VRS, input orientation, as the text on
# p. 83 specifies. Published answers: theta and the slack sum Sigma (table
# 4-9, p. 86) and total excess inputs and slack outputs (table 4-8, p. 85).
#
# ONE VALUE DIFFERS FROM THE PRINTED TABLE. Table 4-7 prints CAPITAL = 7 for
# P:20-6. The book's own results cannot come from that value: with 7, the
# smallest CAPITAL in the region, no reference unit can use less, so P:20-6
# would score 1, while table 4-9 gives .97259 and table 4-8 a CAPITAL excess
# of -1.97 = -(1 - .97259) x 72. With 72 every published number below is
# reproduced (14 scores, 14 slack sums, 70 cells of table 4-8); with 7, P:20-6
# and P:20-11 are not. The printed 7 is taken to be a dropped digit.
# ---------------------------------------------------------------------------
patrol <- data.frame(
  dmu = paste0("P:20-", 1:14),
  area = c(
    686, 746, 808, 561, 740, 1044, 1332, 1065, 435, 634, 922, 1259, 638, 1398
  ),
  traffic = c(
    39, 192, 250, 62, 19, 56, 141, 121, 71, 59, 161, 187, 154, 75
  ),
  safety = c(
    161, 322, 330, 232, 132, 140, 409, 203, 187, 276, 326, 289, 213, 148
  ),
  maintain = c(
    665, 1636, 1482, 423, 459, 569, 640, 754, 499, 398, 1155, 889, 549, 883
  ),
  capital = c(
    35, 1866, 35, 7, 140, 72, 29, 1597, 618, 705, 27, 474, 146, 148
  )
)

test_that("the highway patrol data reproduce tables 4-8 and 4-9", {
  # n = 14 < 3(p + q) = 15: the dimension warning
  f <- suppressWarnings(
    dea(patrol[, c("maintain", "capital")],
      patrol[, c("area", "traffic", "safety")],
      rts = "vrs", orientation = "in"
    )
  )
  theta <- c(.68672, .59448, 1, 1, 1, .97259, 1, .74989, .84259, 1, .93655,
             1, 1, 1)
  sigma <- c(114.186, 1248.370, 0, 0, 0, 180.427, 0, 1124.205, 261.311, 0,
             184.582, 0, 0, 0)
  # Printed to 5 and 3 decimals, so compared to half a unit in the last place.
  expect_lt(max(abs(unname(f$eff) - theta)), 5e-6)
  s <- unname(slacks(f))
  expect_lt(max(abs(rowSums(s) - sigma)), 5e-4)

  # Table 4-8: total excess inputs, -(1 - theta) x - s-, and slack outputs.
  tab48 <- matrix(c(
    0, 29.35, 84.84, -208.33, -10.96,
    426.36, 0, 0, -663.44, -1578.72,
    0, 0, 0, 0, 0,
    0, 0, 0, 0, 0,
    0, 0, 0, 0, 0,
    0, 31.87, 148.56, -15.60, -1.97,
    0, 0, 0, 0, 0,
    0, 0, 147.46, -188.58, -1376.17,
    187.29, 0, 74.02, -78.55, -97.28,
    0, 0, 0, 0, 0,
    0, 0, 4.62, -253.25, -1.71,
    0, 0, 0, 0, 0,
    0, 0, 0, 0, 0,
    0, 0, 0, 0, 0
  ), ncol = 5, byrow = TRUE)
  X <- as.matrix(patrol[, c("maintain", "capital")])
  ours <- cbind(s[, 3:5], -(1 - f$eff) * X - s[, 1:2])
  expect_lt(max(abs(unname(ours) - tab48)), 0.005)
})
