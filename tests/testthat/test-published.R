# C10 (#8): data sets whose published tables the package must reproduce.
#
# Sections 1 and 2 are typed from
#   Charnes, A., Cooper, W. W., Lewin, A. Y. and Seiford, L. M. (eds) (1994).
#   Data Envelopment Analysis: Theory, Methodology, and Applications.
#   Boston: Kluwer.
# Neither appears in another R package (checked against Benchmarking, deaR,
# DJL, npsf and rDEA), so no other copy's licence bears on them. The page
# numbers are the book's printed ones.
#
# Section 3 is typed from Tone (2001), table 1. The same five DMUs ship as
# deaR's Tone2001 data set (deaR is GPL); they are typed here from the paper,
# not copied from deaR, and deaR is not a dependency.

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

# ---------------------------------------------------------------------------
# 3. Tone, K. (2001). A slacks-based measure of efficiency in data envelopment
# analysis. European Journal of Operational Research 130, 498-509, section 5:
# five DMUs, two inputs, two outputs (table 1). The SBM is non-oriented and
# crs; the CCR comparison is input-oriented. Tables 2 and 4 print three
# decimals, so a printed value is compared to half a unit in the last place.
#
# What the package does not reproduce, and why:
# - Table 3's SBM weights and table 4's SBM-AR scores and weights:
#   dea_sbm() returns no dual weights and takes no weight restrictions.
# - CCR weights of the efficient DMUs (C, D, E in table 3; C in table 4):
#   an efficient DMU's multipliers are not unique, and Tone prints one choice.
# - Table 3 prints B's v2 as 0.260. B's weights are A's facet scaled to
#   v'x_B = 1, (0.04, 0.28) / 1.08, so v2 = 0.2593; 0.260 looks like a
#   rounding slip. The test checks the exact value.
# ---------------------------------------------------------------------------
tone_x <- cbind(c(4, 6, 8, 8, 2), c(3, 3, 1, 1, 4))
tone_y <- cbind(c(2, 2, 6, 6, 1), c(3, 3, 2, 1, 4))

test_that("Tone (2001) table 2: CCR and SBM scores and slacks", {
  # 5 DMUs for 2 + 2 variables: the dimension warning is expected.
  ccr <- suppressWarnings(
    dea(tone_x, tone_y, rts = "crs", orientation = "in", multipliers = TRUE)
  )
  expect_equal(unname(ccr$eff), c(0.9, 5 / 6, 1, 1, 1), tolerance = 1e-9)
  expect_equal(unname(ccr$slack_x), matrix(0, 5, 2), tolerance = 1e-9)
  expect_equal(unname(ccr$slack_y),
    cbind(c(0.4, 1.5, 0, 0, 0), c(0, 0, 0, 1, 0)),
    tolerance = 1e-9
  )
  sbm <- suppressWarnings(dea_sbm(tone_x, tone_y, rts = "crs"))
  # 0.798, 0.568, 1, 0.667, 1 printed; exactly 79/99, 25/44, 1, 2/3, 1.
  expect_equal(unname(sbm$eff), c(79 / 99, 25 / 44, 1, 2 / 3, 1),
    tolerance = 1e-9
  )
  expect_lt(max(abs(unname(sbm$eff) - c(0.798, 0.568, 1, 0.667, 1))), 5e-4)
  expect_equal(unname(sbm$slack_x),
    cbind(0, c(5 / 14, 9 / 14, 0, 0, 0)),
    tolerance = 1e-9
  )
  expect_equal(unname(sbm$slack_y),
    cbind(c(5 / 7, 16 / 7, 0, 0, 0), c(0, 0, 0, 1, 0)),
    tolerance = 1e-9
  )
  # D: CCR-efficient, but its shortfall in output 2 makes it SBM-inefficient.
  expect_identical(unname(ccr$efficient), c(FALSE, FALSE, TRUE, FALSE, TRUE))
  expect_identical(unname(sbm$efficient), c(FALSE, FALSE, TRUE, FALSE, TRUE))
})

test_that("Tone (2001) table 3: CCR weights where they are unique", {
  ccr <- suppressWarnings(
    dea(tone_x, tone_y, rts = "crs", orientation = "in", multipliers = TRUE)
  )
  m <- unname(as.matrix(multipliers(ccr)))
  expect_equal(m[1, ], c(0.04, 0.28, 0, 0.3), tolerance = 1e-9)
  expect_equal(m[2, ], c(0.04, 0.28, 0, 0.3) / 1.08, tolerance = 1e-9)
})

test_that("Tone (2001) table 4: CCR under assurance-region constraints", {
  # 0.5 <= v1 / v2 <= 1 and 0.5 <= u1 / u2 <= 1, Tone's (57)-(58).
  ar <- c(
    wr_ratio("v", 1, 2, lower = 0.5, upper = 1),
    wr_ratio("u", 1, 2, lower = 0.5, upper = 1)
  )
  f <- suppressWarnings(
    dea_wr(tone_x, tone_y, ar, rts = "crs", orientation = "in")
  )
  # 0.857, 0.702, 1, 0.875, 1 printed; exactly 6/7, 40/57, 1, 7/8, 1.
  expect_equal(unname(f$eff), c(6 / 7, 40 / 57, 1, 7 / 8, 1),
    tolerance = 1e-9
  )
  w <- unname(cbind(f$v, f$u))
  printed <- rbind(
    c(0.111, 0.186, 0.107, 0.214),
    c(0.091, 0.152, 0.088, 0.175),
    c(0.111, 0.111, 0.125, 0.125),
    c(0.167, 0.167, 0.182, 0.205)
  )
  # A, B, D and E; C is efficient and its weights are not unique.
  expect_lt(max(abs(w[c(1, 2, 4, 5), ] - printed)), 5e-4)
})
