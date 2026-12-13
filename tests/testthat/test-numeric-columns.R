## Inputs, outputs, prices and z must be numbers. A data frame with a factor or
## character column used to go through as.matrix(), which turned every column
## into text: numbers were cut to 7 significant digits and a factor became its
## labels. A formula with a factor quietly made 0/1 dummy inputs.

df <- data.frame(lab = c(2.123456789, 3, 4, 5, 6, 7),
                 cap = c(1, 2, 3, 2, 1, 4),
                 out = c(1, 2, 2, 3, 2, 4),
                 region = factor(c("N", "S", "N", "W", "S", "N")),
                 note = c("a", "b", "c", "d", "e", "f"),
                 stringsAsFactors = FALSE)

test_that("a factor or character column in x or y is refused by name", {
  expect_error(dea(df[, c("lab", "region")], df["out"]), "region")
  expect_error(dea(df[, c("lab", "note")], df["out"]), "note")
  expect_error(dea(c("lab", "region"), "out", data = df), "region")
  expect_error(dea(df[, c("lab", "cap")], df[, c("out", "note")]), "note")
})

test_that("a formula with a factor no longer makes dummy inputs", {
  expect_error(dea(~ lab + region, ~ out, data = df), "region")
})

test_that("numeric data frames keep full precision and row names", {
  d <- df[, c("lab", "cap", "out")]
  rownames(d) <- letters[1:6]
  a <- suppressWarnings(dea(d[, c("lab", "cap")], d["out"]))
  b <- suppressWarnings(dea(as.matrix(d[, c("lab", "cap")]), as.matrix(d["out"])))
  expect_equal(a$eff, b$eff)
  expect_equal(names(a$eff), letters[1:6])
  m <- DEA:::.dea_num(d[, c("lab", "cap")], "x")
  expect_identical(m[1, "lab"], 2.123456789)
})

test_that("dea_reg still turns a factor in a z formula into dummies", {
  s <- dea_sim(60, p = 2, q = 1, seed = 4)
  f <- dea(s$x, s$y)
  zd <- data.frame(size = stats::runif(60),
                   region = factor(rep(c("N", "S", "W"), 20)))
  r <- dea_reg(f, ~ size + region, data = zd, L1 = 20, L2 = 50, seed = 1,
               progress = FALSE)
  expect_true(all(c("regionS", "regionW") %in% names(coef(r))))
  expect_error(dea_reg(f, zd, L1 = 20, L2 = 50, seed = 1, progress = FALSE),
               "formula")
})
