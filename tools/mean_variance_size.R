# Size of dea_mean()'s test with variance = "plain" and "corrected" (Simar and
# Zelenyuk 2020), paired: the same samples and the same bias estimates. Behind
# the second table in ?dea_mean.
#
# Run from the package root:
#   Rscript tools/mean_variance_size.R <part> <parts> <out dir>
#   Rscript tools/mean_variance_size.R table <out dir> <out.csv>
#
# The designs are the half-normal ones of tools/d3_size.R, on fresh seeds, with
# 10 splits: 1000 samples at n = 100 and 500 at n = 400. Each cell is saved as
# it finishes, and finished cells are skipped on a rerun.
a <- commandArgs(TRUE)
s0 <- 0.3 * sqrt(pi / 2)
truth <- c(
  `in` = 2 * exp(s0^2 / 2) * pnorm(-s0), out = 2 * exp(s0^2 / 2) * pnorm(s0)
)

if (a[1] != "table") {
  suppressMessages(pkgload::load_all(".", quiet = TRUE))
  out <- a[3]
  dir.create(out, showWarnings = FALSE, recursive = TRUE)
  G <- expand.grid(
    pq = 1:4, n = c(100L, 400L), rts = c("vrs", "crs"), ori = c("in", "out"),
    stringsAsFactors = FALSE
  )
  G$p <- c(1, 2, 2, 3)[G$pq]
  G$q <- c(1, 1, 2, 2)[G$pq]
  G$cell <- seq_len(nrow(G))
  one <- function(g, k) {
    seed <- 100000L + 1000L * g$cell + k
    d <- dea_sim(g$n, g$p, g$q,
      returns = if (g$rts == "crs") 1 else 0.8, ineff = "hnorm", seed = seed
    )
    # Input orientation needs the frontier input drawn, not the observed one;
    # see tools/d3_size.R.
    if (g$ori == "in") {
      d$x <- d$x * exp(d$u)
      d$y <- d$y * exp(d$u)
    }
    f <- suppressWarnings(
      dea(d$x, d$y, rts = g$rts, orientation = g$ori, slack = FALSE)
    )
    b <- dea_mean(f, splits = 10L, seed = seed)
    set.seed(seed)
    sub <- mean(f$eff[sample.int(g$n, b$n_kappa)])
    c(
      rep = k, mean = b$mean_eff, sub = sub, bias = b$bias, sigma = b$sigma,
      nk = b$n_kappa
    )
  }
  for (i in seq_len(nrow(G))) {
    f <- file.path(out, sprintf("c%02d.rds", i))
    if ((i - 1L) %% as.integer(a[2]) == as.integer(a[1]) - 1L &&
      !file.exists(f)) {
      g <- G[i, ]
      reps <- if (g$n == 100L) 1000L else 500L
      M <- t(vapply(seq_len(reps), function(k) one(g, k), numeric(6)))
      saveRDS(list(M = M, g = g), f)
    }
  }
} else {
  res <- lapply(list.files(a[2], "^c[0-9]+\\.rds$", full.names = TRUE), \(f) {
    L <- readRDS(f)
    M <- as.data.frame(L$M)
    g <- L$g
    rejects <- function(centre, s) {
      z <- (centre - M$bias - truth[[g$ori]]) / (s / sqrt(M$nk))
      abs(z) > qnorm(0.975)
    }
    corrected <- sqrt(M$sigma^2 + M$bias^2)
    r <- list(
      full = rejects(M$mean, M$sigma), full_corr = rejects(M$mean, corrected),
      subset = rejects(M$sub, M$sigma),
      subset_corr = rejects(M$sub, corrected)
    )
    se <- function(x) 100 * sd(x) / sqrt(nrow(M))
    data.frame(
      n = g$n, rts = g$rts, ori = g$ori, p = g$p, q = g$q,
      t(round(100 * vapply(r, mean, 0), 1)),
      full_gain_se = round(se(r$full - r$full_corr), 2),
      subset_gain_se = round(se(r$subset - r$subset_corr), 2),
      wider = round(mean(corrected / M$sigma), 3), n_reps = nrow(M)
    )
  })
  res <- do.call(rbind, res)
  write.csv(res[order(res$n), ], a[3], row.names = FALSE)
}
