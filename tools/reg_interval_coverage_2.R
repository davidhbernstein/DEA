# Coverage of dea_reg()'s two intervals on a second design, near Simar and
# Wilson's (2007) own; tools/reg_interval_coverage.R has the first. Both come
# from the same bootstrap draws.
#
# Run from the package root, in as many pieces as wanted:
#   Rscript tools/reg_interval_coverage_2.R <n> <first> <last> <out dir>
#   Rscript tools/reg_interval_coverage_2.R table <out dir>
#
# DESIGN. delta = 0.5 + 0.5 z + e, e ~ N(0, 1) truncated so that delta >= 1,
# z ~ N(2, 4), x ~ U(6, 16), y = x^0.75 / delta. Variable returns, output
# orientation, Algorithm #2, L1 = 100, L2 = 2000. The published numbers are
# 1000 samples at n = 100 and 500 at n = 400.
a <- commandArgs(TRUE)
terms <- c("int", "z", "sigma")
if (a[1] != "table") {
  suppressMessages(pkgload::load_all(".", quiet = TRUE))
  n <- as.integer(a[1])
  dir.create(a[4], showWarnings = FALSE, recursive = TRUE)
  truth <- c(0.5, 0.5, 1)
  one <- function(r) {
    set.seed(100000 * n + r)
    z <- rnorm(n, 2, 2)
    x <- runif(n, 6, 16)
    mu <- 0.5 + 0.5 * z
    delta <- qnorm(runif(n, pnorm(1, mu, 1), 1), mu, 1)
    f <- dea(matrix(x), matrix(x^0.75 / delta), rts = "vrs", orientation = "out")
    m <- suppressWarnings(dea_reg(f,
      z = matrix(z), L1 = 100, L2 = 2000, seed = r, progress = FALSE,
      interval = "percentile"
    ))
    est <- unname(m$coefficients)
    lo <- unname(m$ci[, 1])
    hi <- unname(m$ci[, 2])
    c(
      n, r, lo <= truth & truth <= hi,
      2 * est - hi <= truth & truth <= 2 * est - lo
    )
  }
  M <- t(vapply(as.integer(a[2]):as.integer(a[3]), one, numeric(8)))
  saveRDS(M, file.path(a[4], sprintf("n%d_%s.rds", n, a[2])))
} else {
  M <- do.call(rbind, lapply(
    list.files(a[2], "^n.*\\.rds$", full.names = TRUE), readRDS
  ))
  for (n in unique(M[, 1])) {
    s <- M[M[, 1] == n, , drop = FALSE]
    cat("n = ", n, ", ", nrow(s), " samples\n", sep = "")
    for (j in 1:3) {
      cat(sprintf(
        "  %-5s  percentile %.3f  basic %.3f\n",
        terms[j], mean(s[, 2 + j]), mean(s[, 5 + j])
      ))
    }
  }
}
