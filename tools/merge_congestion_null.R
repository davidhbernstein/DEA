# The two null-design figures in ?dea_merge and ?dea_congestion, on 100 seeds
# (101 to 200) in place of the earlier five.
#
# Run from the package root: Rscript tools/merge_congestion_null.R
# Prints both tables; the numbers are in merge_congestion_null_results.csv.
suppressMessages(pkgload::load_all(".", quiet = TRUE))
seeds <- 101:200
se <- function(v) sd(v) / sqrt(length(v))
res <- NULL

# dea_congestion(): dea_sim() has no congestion, so every C < 1 is spurious.
for (p in 1:2) {
  for (n in c(50, 200, 800)) {
    z <- t(vapply(seeds, function(s) {
      d <- dea_sim(n, p, 1, seed = s)
      C <- suppressWarnings(dea_congestion(d$x, d$y, peers = FALSE))$congestion
      c(
        share = mean(C < 1 - 1e-9, na.rm = TRUE),
        mean = mean(C, na.rm = TRUE), min = min(C, na.rm = TRUE)
      )
    }, numeric(3)))
    res <- rbind(res, data.frame(
      figure = "congestion", p = p, n = n, rts = "vrs", seeds = length(seeds),
      share = mean(z[, "share"]), share_se = se(z[, "share"]),
      mean_c = mean(z[, "mean"]), median_min_c = stats::median(z[, "min"]),
      min_c = min(z[, "min"])
    ))
  }
}

# dea_merge(): share of 100 random pairs with no score, input orientation.
for (n in c(50, 200)) {
  for (rts in c("vrs", "nirs", "crs", "ndrs")) {
    z <- vapply(seeds, function(s) {
      d <- dea_sim(n, 2, 1, seed = s)
      set.seed(s)
      g <- lapply(1:100, function(k) sample.int(n, 2))
      m <- suppressWarnings(dea_merge(d$x, d$y, g, rts = rts))
      mean(is.na(m$table$eff))
    }, numeric(1))
    res <- rbind(res, data.frame(
      figure = "merge", p = 2, n = n, rts = rts, seeds = length(seeds),
      share = mean(z), share_se = se(z), mean_c = NA, median_min_c = NA,
      min_c = NA
    ))
  }
}
res[, 6:10] <- signif(res[, 6:10], 4)
print(res, row.names = FALSE)
utils::write.csv(res, "tools/merge_congestion_null_results.csv",
  row.names = FALSE
)
