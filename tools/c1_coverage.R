# C1 (#8): the coverage study for dea_boot(method = "heterogeneous").
# Coverage of dea_boot() 95% intervals, homogeneous vs heterogeneous, paired
# (same data and bootstrap seed for both). Input orientation, vrs, p = 2,
# q = 1, frontier y = (x1 x2)^0.4. Inputs on the frontier uniform on [1, 2]^2.
# u ~ Exp(mean mu), theta = exp(-u).
#   het: mu = 0.03 + 0.5 s^2, s in [0, 1] the input mix (angle) rescaled
#   hom: mu = 0.03 + 0.5 / 3, the average of the het means
# args: n R B design ncores out [package path]
# Run from the package root, e.g.
#   Rscript tools/c1_coverage.R 50 300 1000 het 4 cov_n50_het.rds
args <- commandArgs(TRUE)
n <- as.integer(args[1])
R <- as.integer(args[2])
B <- as.integer(args[3])
design <- args[4]
nc <- as.integer(args[5])
out <- args[6]
pkg_dir <- if (length(args) >= 7) args[7] else "."
suppressMessages(pkgload::load_all(pkg_dir, quiet = TRUE))
gen <- function(n, design, seed) {
  set.seed(seed)
  x0 <- matrix(stats::runif(2 * n, 1, 2), n, 2)
  y <- (x0[, 1] * x0[, 2])^0.4
  a <- atan2(x0[, 2], x0[, 1])
  s <- (a - atan(1 / 2)) / (atan(2) - atan(1 / 2))
  mu <- if (design == "het") 0.03 + 0.5 * s^2 else rep(0.03 + 0.5 / 3, n)
  th <- exp(-stats::rexp(n, 1 / mu))
  list(x = x0 / th, y = cbind(y), theta = th)
}
one <- function(r) {
  g <- gen(n, design, 1000 * n + r)
  f <- dea(g$x, g$y, rts = "vrs")
  res <- c()
  # Third arm: the heterogeneous bootstrap at a quarter of the normal
  # reference bandwidth, the bottom of the range the paper's cross-validation
  # searches. d = p + q = 3.
  hlow <- 0.25 * (4 / 5)^(1 / 7) * n^(-1 / 7)
  arms <- list(list("homogeneous", c("silverman", "nrd0", "ucv", "sj")),
               list("heterogeneous", c("silverman", "nrd0", "ucv", "sj")),
               list("heterogeneous", hlow))
  for (a in arms) {
    b <- tryCatch(dea_boot(f, B = B, seed = r, progress = FALSE,
                           method = a[[1]], bw = a[[2]]),
                  error = function(e) NULL)
    if (is.null(b)) {
      res <- c(res, NA, NA, NA, NA)
      next
    }
    lo <- b$table$ci_lower
    hi <- b$table$ci_upper
    cv <- lo <= g$theta & g$theta <= hi
    res <- c(res, mean(cv, na.rm = TRUE), mean(is.na(cv)),
             mean(hi - lo, na.rm = TRUE),
             mean(b$table$bias_corrected - g$theta, na.rm = TRUE))
  }
  res
}
t0 <- proc.time()[3]
z <- parallel::mclapply(seq_len(R), one, mc.cores = nc, mc.preschedule = FALSE)
M <- do.call(rbind, z)
colnames(M) <- paste0(
  rep(c("hom", "het", "hetlow"), each = 4),
  c("_cov", "_na", "_len", "_bcerr")
)
saveRDS(M, out)
cat(design, "n =", n, "R =", R, "B =", B, " time",
  round(proc.time()[3] - t0), "s\n"
)
print(round(colMeans(M, na.rm = TRUE), 4))
