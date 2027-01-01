# Size and power of dea_rts_test()'s bootstrap, with rDEA::rts.test on the
# same samples. Behind the first table of ?dea_rts_test and the 300-sample
# note under "Size in more dimensions".
#
# Run from the package root, in pieces:
#   Rscript tools/rts_size_power.R <n> <p> <q> <r> <what> <first> <last> <out>
#   Rscript tools/rts_size_power.R table <out dir> <file pattern>
# <what> is a comma list of "boot" and "rdea". Sample k uses seed
#   7e7 + 1e6 p + 1e5 q + 1e3 round(10 r) + 10 n + k
# for both the data, dea_sim(n, p, q, returns = r), and the test. The published
# numbers: n = 60, p = 2, q = 1, r = 1, 0.8 and 0.6, samples 1 to 500 (rDEA to
# 1000); n = 150, r = 1, 1 to 500; n = 200, p = 2, q = 2, r = 1, 1 to 300. The
# summary is in rts_size_power_results.csv.
a <- commandArgs(TRUE)
if (a[1] == "table") {
  f <- list.files(a[2], a[3], full.names = TRUE)
  M <- do.call(rbind, lapply(f, readRDS))
  for (k in c("boot_rom", "boot_mor", "rdea")) {
    v <- M[!is.na(M[, k]), k]
    if (!length(v)) next
    pr <- mean(v < 0.05)
    cat(sprintf(
      "%-9s %4d samples, rejection at 5%% %.3f (se %.3f)\n", k, length(v), pr,
      sqrt(pr * (1 - pr) / length(v))
    ))
  }
} else {
  suppressMessages(pkgload::load_all(".", quiet = TRUE))
  n <- as.integer(a[1])
  p <- as.integer(a[2])
  q <- as.integer(a[3])
  ret <- as.numeric(a[4])
  what <- strsplit(a[5], ",")[[1]]
  r0 <- as.integer(a[6])
  r1 <- as.integer(a[7])
  out <- a[8]
  cols <- c("rep", "boot_rom", "boot_mor", "rdea")
  M <- matrix(NA_real_, r1 - r0 + 1, length(cols),
    dimnames = list(NULL, cols)
  )
  for (r in r0:r1) {
    i <- r - r0 + 1
    seed <- 7e7 + 1e6 * p + 1e5 * q + 1e3 * round(10 * ret) + 10 * n + r
    s <- dea_sim(n, p, q, returns = ret, seed = seed)
    M[i, "rep"] <- r
    if ("boot" %in% what) {
      t <- tryCatch(suppressWarnings(dea_rts_test(s$x, s$y,
        method = "bootstrap", B = 400, seed = seed, progress = FALSE
      )), error = function(e) NULL)
      if (!is.null(t)) {
        M[i, c("boot_rom", "boot_mor")] <-
          t$p_value[c("ratio_of_means", "mean_of_ratios")]
      }
    }
    if ("rdea" %in% what) {
      set.seed(seed)
      rr <- tryCatch(suppressWarnings(rDEA::rts.test(
        X = s$x, Y = s$y, model = "output", H0 = "constant", B = 400,
        alpha = 0.05
      )), error = function(e) NULL)
      if (!is.null(rr)) M[i, "rdea"] <- rr$pvalue
    }
  }
  saveRDS(M, out)
}
