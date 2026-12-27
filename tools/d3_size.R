# D3 (#8): the size of dea_mean()'s test when the null is exactly true.
#
# Run from the package root:
#   Rscript tools/d3_size.R <reps> <splits> <ncores> <out.rds> [n ...]
#     [seed0=<s>] [ineff=hnorm|exp]
#
# SEEDS. Sample k of row i of the grid that is run uses seed 1000 i + k, or
# seed0 + 10000 i + k when seed0 is given. Two runs:
#   d3_size_results.csv     each n run on its own, no seed0, both
#                           inefficiencies; 1000 samples at n = 100, 500 at 400
#   d3_size_results_2.csv   half-normal only, 1000 samples at each n:
#     Rscript tools/d3_size.R 1000 10 4 a.rds 100 seed0=50000000 ineff=hnorm
#     Rscript tools/d3_size.R 1000 10 4 b.rds 400 seed0=60000000 ineff=hnorm
# The second exists because one cell of the first, n = 400, vrs, output,
# p = 2, q = 1, read 15.0%: rerun on its own seeds it gives 15.0 again, and on
# the new ones 11.4. With 500 samples a rate near 15% has a standard error of
# 1.6 points, so a gap of that size is chance.
#
# DESIGNS. f(x) = (prod x)^(r/p), r = 0.8 for vrs and 1 for crs, the DEA score
# computed under the technology that generated the data. u is half-normal or
# exponential with mean 0.3, theta = exp(-u) and phi = exp(u), so both means
# are known:
#   exp     E theta = 1/1.3              E phi = 1/0.7
#   hnorm   E theta = 2 e^(s^2/2) Phi(-s)  E phi = 2 e^(s^2/2) Phi(s),
#           s = 0.3 sqrt(pi/2)
#
# OUTPUT ORIENTATION uses dea_sim() as it stands. INPUT ORIENTATION cannot:
# dea_sim() draws the observed x, so an inefficient DMU's projection theta x
# can fall below every input in the population, and theta is then not
# identified under vrs at any n (?dea_sim; KSW's Assumption 3.2 rules it out).
# So there the FRONTIER input is uniform on [1, 2]^p and the observed one is
# x / theta, as in the paper's own experiments.
#
# FIVE TESTS OF THE TRUE MEAN, all at 5%, on the same data:
#   oracle   the true scores, no DEA: the error of the normal limit alone
#   naive    mean +- z sd / sqrt(n), no bias correction
#   one      dea_mean() with one split, centre "full"
#   full     dea_mean() with `splits` splits, centre "full"   (the default)
#   subset   the same, centre "subset"
suppressMessages(pkgload::load_all(".", quiet = TRUE))
a <- commandArgs(TRUE)
reps <- as.integer(a[1])
splits <- as.integer(a[2])
nc <- as.integer(a[3])
out <- a[4]
opt <- a[-(1:4)]
kv <- grepl("=", opt, fixed = TRUE)
ns <- if (any(!kv)) as.integer(opt[!kv]) else c(100L, 400L)
val <- function(key, default) {
  hit <- opt[kv & startsWith(opt, paste0(key, "="))]
  if (length(hit)) sub("^[^=]*=", "", hit[1]) else default
}
seed0 <- val("seed0", NA)
ineffs <- strsplit(val("ineff", "hnorm,exp"), ",")[[1]]
seed_of <- function(i, k) {
  if (is.na(seed0)) 1000L * i + k else as.integer(seed0) + 10000L * i + k
}

s <- 0.3 * sqrt(pi / 2)
truth <- list(
  exp = c(`in` = 1 / 1.3, out = 1 / 0.7),
  hnorm = c(
    `in` = 2 * exp(s^2 / 2) * pnorm(-s), out = 2 * exp(s^2 / 2) * pnorm(s)
  )
)

gen <- function(n, p, q, rts, ori, ineff, seed) {
  r <- if (rts == "crs") 1 else 0.8
  d <- dea_sim(n, p, q, returns = r, ineff = ineff, seed = seed)
  if (ori == "out") {
    return(list(x = d$x, y = d$y, true = d$phi))
  }
  list(x = d$x * exp(d$u), y = d$y * exp(d$u), true = exp(-d$u))
}

one <- function(seed, g) {
  d <- gen(g$n, g$p, g$q, g$rts, g$ori, g$ineff, seed)
  m <- truth[[g$ineff]][[g$ori]]
  f <- suppressWarnings(
    dea(d$x, d$y, rts = g$rts, orientation = g$ori, slack = FALSE)
  )
  b <- dea_mean(f, mu = m, splits = splits, seed = seed)
  sub <- if (b$n_kappa < g$n) {
    set.seed(seed)
    mean(f$eff[sample.int(g$n, b$n_kappa)])
  } else {
    b$mean_eff
  }
  sd0 <- sqrt(mean((d$true - mean(d$true))^2))
  z <- c(
    oracle = (mean(d$true) - m) / (sd0 / sqrt(g$n)),
    naive = (b$mean_eff - m) / (b$sigma / sqrt(g$n)),
    one = (b$mean_eff - b$bias_splits[1] - m) / b$se,
    full = b$statistic,
    subset = (sub - b$bias - m) / b$se
  )
  # The bias that is there, and what the correction leaves, in standard errors
  # of the oracle mean.
  c(z,
    bias_true = b$mean_eff - mean(d$true), bias_hat = b$bias, se = b$se,
    ci = 2 * qnorm(0.975) * b$se
  )
}

G <- expand.grid(
  pq = 1:4, n = ns, rts = c("vrs", "crs"), ori = c("in", "out"),
  ineff = ineffs, stringsAsFactors = FALSE
)
G$p <- c(1, 2, 2, 3)[G$pq]
G$q <- c(1, 1, 2, 2)[G$pq]
G$pq <- NULL
G <- G[order(G$n), ]
res <- vector("list", nrow(G))
for (i in seq_len(nrow(G))) {
  t0 <- proc.time()[[3]]
  r <- parallel::mclapply(seq_len(reps), function(k) {
    tryCatch(one(seed_of(i, k), G[i, ]), error = function(e) {
      conditionMessage(e)
    })
  }, mc.cores = nc)
  ok <- vapply(r, is.numeric, NA)
  if (any(!ok)) print(unique(unlist(r[!ok])))
  M <- do.call(rbind, r[ok])
  rej <- colMeans(abs(M[, 1:5]) > qnorm(0.975))
  res[[i]] <- cbind(G[i, ],
    ok = sum(ok), t(round(100 * rej, 1)),
    t(signif(colMeans(M[, 6:9]), 3)), row.names = NULL
  )
  cat(sprintf("%.0fs  ", proc.time()[[3]] - t0))
  print(res[[i]], row.names = FALSE)
  saveRDS(do.call(rbind, res), out)
}
