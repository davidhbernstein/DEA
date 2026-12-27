# Coverage of dea_mean()'s interval on the design of Simar and Zelenyuk (2020),
# with variance = "plain" and "corrected" and both centres. Behind the third
# table in ?dea_mean.
#
# Run from the package root, each cell in as many pieces as wanted:
#   Rscript tools/mean_variance_sz_design.R <n> <p> <first> <last> <out dir>
#   Rscript tools/mean_variance_sz_design.R table <out dir>
#
# DESIGN. x uniform on [0, 1]^p, one output, f(x) = prod x_r^b_r with
# b = (0.4, 0.2, 0.1)[1:p], y = f(x) / lambda with lambda = 1 + |N(0, 1)|, so
# the true mean of phi is 1 + sqrt(2 / pi). Variable returns, output
# orientation, 20 splits, nominal 95%. The published numbers are 1000 samples
# at n = 100 and 500 at n = 500. Inputs reach down to zero here and
# inefficiency is large, which is what separates it from tools/d3_size.R.
a <- commandArgs(TRUE)
if (a[1] != "table") {
  suppressMessages(pkgload::load_all(".", quiet = TRUE))
  n <- as.integer(a[1])
  p <- as.integer(a[2])
  dir.create(a[5], showWarnings = FALSE, recursive = TRUE)
  truth <- 1 + sqrt(2 / pi)
  b <- c(0.4, 0.2, 0.1)[seq_len(p)]
  one <- function(r) {
    set.seed(1e6 * p + 1000 * n + r)
    x <- matrix(runif(n * p), n, p)
    lambda <- 1 + abs(rnorm(n))
    y <- matrix(apply(x, 1, function(v) prod(v^b)) / lambda)
    f <- dea(x, y, rts = "vrs", orientation = "out")
    m <- lapply(c("full", "subset"), function(ce) {
      dea_mean(f, centre = ce, seed = r)
    })
    s <- c(m[[1]]$sigma, sqrt(m[[1]]$sigma^2 + m[[1]]$bias^2))
    se <- qnorm(0.975) * s / sqrt(m[[1]]$n_kappa)
    miss <- abs(vapply(m, `[[`, 0, "estimate") - truth)
    c(n = n, p = p, rep = r, full = miss[1] <= se[1],
      full_corr = miss[1] <= se[2], subset = miss[2] <= se[1],
      subset_corr = miss[2] <= se[2], wider = s[2] / s[1])
  }
  M <- t(vapply(as.integer(a[3]):as.integer(a[4]), one, numeric(8)))
  saveRDS(M, file.path(a[5], sprintf("n%d_p%d_%s.rds", n, p, a[3])))
} else {
  M <- lapply(list.files(a[2], "^n.*\\.rds$", full.names = TRUE), readRDS)
  M <- as.data.frame(do.call(rbind, M))
  for (g in split(M, list(M$n, M$p), drop = TRUE)) {
    cat(sprintf("n = %d, p = %d, %d samples: ", g$n[1], g$p[1], nrow(g)))
    cat(sprintf("%s %.3f ", names(g)[4:7], colMeans(g[4:7])))
    cat(sprintf("wider %.3f (median)\n", median(g$wider)))
  }
}
