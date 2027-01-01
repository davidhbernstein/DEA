# Coverage of dea_reg()'s two intervals, interval = "percentile" and "basic",
# from the SAME bootstrap draws on the same samples. Behind the second table in
# ?dea_reg.
#
# Run from the package root:
#   Rscript tools/reg_interval_coverage.R <n> <first rep> <last rep> <out dir>
#     [seed0]
#   Rscript tools/reg_interval_coverage.R table <out dir>
#
# Without seed0, sample s uses seed 5000 + s for the data and s for the
# bootstrap: the first run, 500 samples at each n. With seed0 both use
# seed0 + 10000 n + s. The current tables in ?dea_reg are 1000 samples at
# n = 150 and at n = 60 with seed0 = 90000000; their summary is in
# reg_interval_coverage_results.csv. Each sample also records OLS of the DEA
# scores on z with its usual normal interval, the third column of the first
# table.
#
# DESIGN. Two inputs uniform on [1, 10], one output, f(x) = (x1 x2)^0.45, and
# the model Simar and Wilson (2007) assume: delta = z'beta + e truncated below
# at 1, z = (1, U(0, 1), N(0, 1)), beta = (1.05, 0.5, -0.25), sigma = 0.15.
# Output orientation, variable returns, L1 = 100, L2 = 1000. The published
# numbers are 500 replications at n = 150 and at n = 60.
#
# Blocks of 25 replications are saved as they finish, and finished blocks are
# skipped on a rerun.
a <- commandArgs(TRUE)
terms <- c("int", "b1", "b2", "sigma")

if (a[1] != "table") {
  suppressMessages(pkgload::load_all(".", quiet = TRUE))
  n <- as.integer(a[1])
  first <- as.integer(a[2])
  last <- as.integer(a[3])
  out <- a[4]
  seed0 <- if (length(a) > 4) as.numeric(a[5]) else NA
  dir.create(out, showWarnings = FALSE, recursive = TRUE)
  beta <- c(1.05, 0.5, -0.25)
  sigma <- 0.15
  gen <- function(seed) {
    set.seed(seed)
    x <- matrix(runif(n * 2, 1, 10), n, 2)
    z <- cbind(1, runif(n), rnorm(n))
    delta <- .rtnorm_left(as.numeric(z %*% beta), sigma, 1)
    y <- matrix(apply(x, 1, function(r) prod(r)^0.45) / delta, ncol = 1)
    list(x = x, y = y, z = z[, -1])
  }
  one <- function(s) {
    seeds <- if (is.na(seed0)) c(5000 + s, s) else rep(seed0 + 1e4 * n + s, 2)
    d <- gen(seeds[1])
    fit <- suppressWarnings(
      dea(d$x, d$y, rts = "vrs", orientation = "out", slack = FALSE)
    )
    res <- do.call(rbind, lapply(c("sw1", "sw2"), function(al) {
      r <- suppressWarnings(dea_reg(fit, d$z,
        algorithm = al, L1 = 100, L2 = 1000, seed = seeds[2],
        progress = FALSE, interval = "percentile"
      ))
      data.frame(
        rep = s, alg = al, term = terms, est = unname(r$coefficients),
        truth = c(beta, sigma), pl = unname(r$ci[, 1]),
        ph = unname(r$ci[, 2]), nb = nrow(r$boot)
      )
    }))
    o <- stats::lm(fit$eff ~ d$z)
    ci <- stats::confint(o)
    rbind(res, data.frame(
      rep = s, alg = "ols", term = terms[1:3], est = unname(stats::coef(o)),
      truth = beta, pl = unname(ci[, 1]), ph = unname(ci[, 2]), nb = NA
    ))
  }
  for (b in seq(first, last, by = 25L)) {
    f <- file.path(out, sprintf("n%d_%04d.rds", n, b))
    if (!file.exists(f)) {
      saveRDS(do.call(rbind, lapply(b:min(b + 24L, last), one)), f)
    }
  }
} else {
  files <- list.files(a[2], "^n[0-9]+_[0-9]+\\.rds$", full.names = TRUE)
  for (n in unique(sub("_.*", "", basename(files)))) {
    d <- do.call(rbind, lapply(
      files[startsWith(basename(files), paste0(n, "_"))], readRDS
    ))
    # The basic interval is the percentile one reflected about the estimate.
    d$perc <- d$pl <= d$truth & d$truth <= d$ph
    d$basic <- 2 * d$est - d$ph <= d$truth & d$truth <= 2 * d$est - d$pl
    cat("\n", n, ", ", length(unique(d$rep)), " replications\n", sep = "")
    for (al in intersect(c("sw1", "sw2", "ols"), d$alg)) {
      for (t in terms) {
        s <- d[d$alg == al & d$term == t, ]
        if (!nrow(s)) next
        g <- s$basic - s$perc
        cat(sprintf(
          "%s %-5s  percentile %.3f  basic %.3f  gain %+.3f (%.3f)\n",
          al, t, mean(s$perc), mean(s$basic), mean(g), sd(g) / sqrt(nrow(s))
        ))
      }
    }
  }
}
