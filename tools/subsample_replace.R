# Coverage of dea_subsample() without and with replacement, on the same
# samples and fits. Behind "With replacement" in ?dea_subsample.
#
# Run from the package root:
#   Rscript tools/subsample_replace.R <part> <parts> <out dir>
#   Rscript tools/subsample_replace.R table <out dir> <out.csv>
#
# DESIGN. dea_sim(n, p, q, returns = 0.9), variable returns, output
# orientation, B = 200, B_select = 50, m chosen by the default rule, nominal
# 95%, 200 samples per cell. An interval reported as NA counts as a miss.
# "Frontier" is what the fit calls efficient. Blocks of 10 samples are saved
# as they finish, and finished blocks are skipped on a rerun.
a <- commandArgs(TRUE)
if (a[1] != "table") {
  suppressMessages(pkgload::load_all(".", quiet = TRUE))
  dir.create(a[3], showWarnings = FALSE, recursive = TRUE)
  cells <- data.frame(
    cell = 1:6, n = rep(c(100L, 200L), each = 3), p = c(2, 2, 3),
    q = c(1, 2, 2)
  )
  jobs <- merge(data.frame(bl = seq(1L, 200L, by = 10L)), cells, by = NULL)
  jobs <- jobs[order(jobs$bl, jobs$cell), ]
  one <- function(j, s) {
    d <- dea_sim(j$n, j$p, j$q, returns = 0.9, seed = 20000L + s)
    fit <- suppressWarnings(
      dea(d$x, d$y, rts = "vrs", orientation = "out", slack = FALSE)
    )
    front <- abs(fit$eff - 1) <= 1e-9
    v <- lapply(c(wo = FALSE, wi = TRUE), function(r) {
      z <- suppressWarnings(dea_subsample(fit,
        B = 200, B_select = 50, seed = s, progress = FALSE, replace = r
      ))
      t <- z$table
      hit <- (t$ci_lower <= d$phi & d$phi <= t$ci_upper) %in% TRUE
      none <- is.na(t$ci_lower)
      c(
        all = mean(hit), front = mean(hit[front]), int = mean(hit[!front]),
        wid = mean(t$ci_upper - t$ci_lower, na.rm = TRUE),
        nafr = mean(none[front]), naint = mean(none[!front]), m = z$m
      )
    })
    c(rep = s, unlist(v))
  }
  for (i in seq_len(nrow(jobs))) {
    j <- jobs[i, ]
    f <- file.path(a[3], sprintf("c%d_%03d.rds", j$cell, j$bl))
    if ((i - 1L) %% as.integer(a[2]) == as.integer(a[1]) - 1L &&
      !file.exists(f)) {
      M <- t(vapply(j$bl:(j$bl + 9L), function(s) one(j, s), numeric(15)))
      saveRDS(list(M = M, j = j), f)
    }
  }
} else {
  L <- lapply(list.files(a[2], "^c.*\\.rds$", full.names = TRUE), readRDS)
  D <- do.call(rbind, lapply(L, function(l) {
    data.frame(l$j[c("n", "p", "q")], l$M, row.names = NULL)
  }))
  res <- lapply(split(D, list(D$q, D$p, D$n), drop = TRUE), function(g) {
    r <- data.frame(g[1, c("n", "p", "q")], samples = nrow(g))
    for (v in c("int", "front", "nafr", "all", "wid", "m")) {
      wo <- g[[paste0("wo.", v)]]
      wi <- g[[paste0("wi.", v)]]
      r[[paste0(v, "_without")]] <- round(mean(wo), 4)
      r[[paste0(v, "_with")]] <- round(mean(wi), 4)
      r[[paste0(v, "_diff_se")]] <- round(sd(wi - wo) / sqrt(nrow(g)), 4)
    }
    r
  })
  write.csv(do.call(rbind, res), a[3], row.names = FALSE)
}
