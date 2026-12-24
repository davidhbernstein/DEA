test_that("the extractors return what they say they do", {
  d <- toy(n = 40, p = 2, q = 1)
  fit <- dea(d$x, d$y, rts = "vrs", orientation = "in")

  expect_equal(nobs(fit), 40L)
  expect_equal(efficiency(fit), fit$eff)
  expect_equal(efficiency(fit, "score"), fit$eff)

  fo <- dea(d$x, d$y, rts = "vrs", orientation = "out")
  expect_equal(unname(efficiency(fo, "score")), unname(1 / fo$eff))
  expect_true(all(efficiency(fo, "score") <= 1 + 1e-9))

  p <- peers(fit)
  expect_named(p, c("dmu", "peer", "lambda"))
  expect_true(all(p$lambda > 0))
  # Every DMU appears, since every one has at least one peer.
  expect_setequal(unique(p$dmu), fit$dmu)

  s <- slacks(fit)
  expect_equal(dim(s), c(40L, 3L))
  expect_true(all(s >= 0))
})

test_that("fitted() lands on the frontier", {
  d <- toy(n = 40, p = 2, q = 1)
  fit <- dea(d$x, d$y, rts = "vrs", orientation = "in", slack = TRUE)
  f <- fitted(fit)
  expect_equal(dim(f), c(40L, 3L))
  # Scoring the projections against the same technology must return 1.
  again <- dea(f[, 1:2], f[, 3, drop = FALSE],
    rts = "vrs", orientation = "in",
    slack = FALSE, xref = d$x, yref = d$y
  )
  expect_equal(unname(again$eff), rep(1, 40), tolerance = 1e-6)
})

test_that("print, summary and plot run for every model", {
  d <- toy(n = 40, p = 1, q = 1)
  fits <- list(
    dea(d$x, d$y, rts = "vrs"),
    dea(d$x, d$y, rts = "fdh"),
    dea(d$x, d$y, rts = "crs", super = TRUE),
    dea_sbm(d$x, d$y, rts = "vrs"),
    dea_ddf(d$x, d$y, rts = "vrs")
  )
  pf <- tempfile(fileext = ".pdf")
  grDevices::pdf(pf)
  on.exit(
    {
      grDevices::dev.off()
      unlink(pf)
    },
    add = TRUE
  )
  for (f in fits) {
    expect_output(print(f), "Data envelopment analysis")
    expect_output(summary(f), "efficiency by DMU")
    expect_silent(plot(f))
  }
  # Two dimensions or more: falls back to the score distribution.
  d2 <- toy(n = 40, p = 2, q = 2)
  expect_silent(plot(dea(d2$x, d2$y, rts = "vrs")))
})

test_that("the frontier plot traces the technology, not the efficient points", {
  d <- toy(n = 40, p = 1, q = 1)
  pf <- tempfile(fileext = ".pdf")
  grDevices::pdf(pf)
  on.exit(
    {
      grDevices::dev.off()
      unlink(pf)
    },
    add = TRUE
  )
  fit <- dea(d$x, d$y, rts = "vrs")
  fr <- plot(fit)
  # The traced frontier is non-decreasing (free disposability) and lies weakly
  # above every observed point at the same input level.
  expect_true(all(diff(fr$y) >= -1e-8))
  for (i in seq_len(nrow(d$x))) {
    j <- which.min(abs(fr$x - d$x[i, 1]))
    expect_gte(fr$y[j] + 1e-6, d$y[i, 1])
  }
})

test_that("extractors refuse what was never computed", {
  d <- toy(n = 40)
  expect_error(peers(dea(d$x, d$y, peers = FALSE)), "peers = FALSE")
  expect_error(slacks(dea(d$x, d$y, slack = FALSE)), "slack = TRUE")
  expect_error(slacks(dea_ddf(d$x, d$y, slack = FALSE)), "slack = TRUE")
})

test_that("print() says when the reference set is external", {
  ref <- dea_sim(50, p = 2, q = 1, seed = 41)
  ev <- dea_sim(12, p = 2, q = 1, seed = 42)
  expect_output(
    print(dea(ev$x, ev$y, rts = "vrs", xref = ref$x, yref = ref$y)),
    "EXTERNAL reference set of 50"
  )
  # And says nothing extra for an ordinary fit.
  out <- utils::capture.output(print(dea(ref$x, ref$y, rts = "vrs")))
  expect_false(any(grepl("EXTERNAL", out)))
})

# ---------------------------------------------------------------------------
# plot() on the classes that are not "dea".
#
# Until these methods existed, plot() on such an object did one of two wrong
# things. `dea_price`, `dea_cross` and `dea_sim` all carry components named
# `x` and `y` -- the input and output matrices -- so plot.default() FOUND them
# and silently drew the raw inputs against the raw outputs: a plausible
# picture of nothing to do with the model. `dea_rts` and `dea_boot` have no
# such components, so the same fall-through failed with "'x' is a list, but
# does not have components 'x' and 'y'".
# ---------------------------------------------------------------------------

# Draw to a null device: the assertions are about dispatch and the returned
# data, not about pixels.
draw <- function(expr) {
  grDevices::pdf(NULL)
  on.exit(
    {
      grDevices::dev.off()
    },
    add = TRUE
  )
  force(expr)
}

test_that("plot() dispatches to a real method for every class", {
  skip_if_not_installed("grDevices")
  d <- toy(n = 30, p = 2, q = 2, returns = 0.9, seed = 5)
  pw <- matrix(seq(1, 2, length.out = 60), 30, 2)

  # Each must dispatch to OUR method, not to plot.default. The returned value
  # is the plotted data, which plot.default does not give.
  r <- draw(plot(dea_rts(d$x, d$y)))
  expect_true(is.data.frame(r))
  expect_true(all(c("sum_lambda_crs", "scale_eff", "rts") %in% names(r)))

  cx <- draw(plot(dea_cross(d$x, d$y, rts = "crs")))
  expect_true(is.data.frame(cx))
  expect_true(all(c("cross", "lo", "hi") %in% names(cx)))
  # The range really does bracket the mean appraisal, which is what the plot
  # claims by drawing the point on the segment.
  expect_true(all(cx$lo <= cx$cross + 1e-9))
  expect_true(all(cx$hi >= cx$cross - 1e-9))

  pc <- draw(plot(dea_cost(d$x, d$y, pw)))
  expect_true(is.data.frame(pc))
  # The decomposition the plot draws must be the one the object reports.
  expect_equal(pc$technical * pc$allocative, pc$overall, tolerance = 1e-8)

  sm <- dea_sim(25, p = 1, q = 1, returns = 0.9, seed = 5)
  s1 <- draw(plot(sm))
  expect_true(is.data.frame(s1)) # p = q = 1: the frontier plot
  s2 <- draw(plot(dea_sim(25, p = 2, q = 2, returns = 0.9, seed = 5)))
  expect_type(s2, "double") # otherwise: the theta histogram

  fit <- dea(d$x, d$y, rts = "vrs")
  b <- suppressWarnings(dea_boot(fit, B = 20, seed = 1, progress = FALSE))
  bb <- draw(plot(b))
  expect_true(is.data.frame(bb))
  # Sorted by the bias-corrected estimate, and the interval brackets it --
  # both are what the caterpillar is asserting visually.
  expect_false(is.unsorted(bb$bias_corrected))
  expect_true(all(bb$ci_lower <= bb$bias_corrected + 1e-8))
  expect_true(all(bb$ci_upper >= bb$bias_corrected - 1e-8))
  expect_identical(nrow(draw(plot(b, sort = FALSE))), nrow(bb))
})

test_that("plot() survives the NA cases these objects document", {
  skip_if_not_installed("grDevices")
  # A rated DMU with all inputs zero receives no usable appraisal, so its
  # column of the cross matrix is entirely NA. The plot must drop it rather
  # than fail on an all-NA range.
  set.seed(3)
  xr <- cbind(runif(12, 1, 3), runif(12, 1, 3))
  yr <- cbind(runif(12, 1, 3))
  cx <- suppressWarnings(dea_cross(rbind(c(2, 2), c(0, 0)), rbind(2, 1),
    xref = xr, yref = yr, rts = "crs",
    secondary = "benevolent"
  ))
  out <- draw(plot(cx))
  expect_identical(nrow(out), 1L) # the appraisable DMU only
  expect_true(all(is.finite(out$cross)))

  # Super-efficiency under vrs returns NA for DMUs with no dominating peer.
  d <- toy(n = 30, p = 2, q = 2, returns = 0.9, seed = 5)
  f <- suppressWarnings(dea(d$x, d$y, rts = "vrs", super = TRUE))
  skip_if(
    !any(is.na(f$eff)),
    "no infeasible super-efficiency DMU on this sample"
  )
  expect_silent(draw(plot(f)))
})

test_that("print() and summary() work on every class, including with NAs", {
  # These are user-facing and were the largest untested surface in the
  # package. The assertions are deliberately weak -- that the method runs and
  # says something -- because what is being guarded against is a method that
  # errors on a shape the estimators are documented to produce, not the exact
  # wording of its output.
  d <- toy(n = 30, p = 2, q = 2, returns = 0.9, seed = 5)
  pw <- matrix(seq(1, 2, length.out = 60), 30, 2)
  fit <- dea(d$x, d$y, rts = "vrs")

  objs <- list(
    dea = fit,
    rts = dea_rts(d$x, d$y),
    sim = dea_sim(20, p = 2, q = 2, returns = 0.9, seed = 5),
    sim11 = dea_sim(20, p = 1, q = 1, returns = 0.9, seed = 5),
    cost = dea_cost(d$x, d$y, pw),
    revenue = dea_revenue(d$x, d$y, pw),
    cross = dea_cross(d$x, d$y, rts = "crs"),
    boot = suppressWarnings(dea_boot(fit,
      B = 20, seed = 1,
      progress = FALSE
    )),
    sbm = dea_sbm(d$x, d$y),
    add = dea_add(d$x, d$y),
    ddf = dea_ddf(d$x, d$y)
  )

  for (nm in names(objs)) {
    o <- objs[[nm]]
    expect_gt(length(capture.output(print(o))), 0L)
    if (!is.null(utils::getS3method("summary", class(o)[1], optional = TRUE))) {
      expect_gt(length(capture.output(summary(o))), 0L)
    }
  }

  # And on the documented NA shapes. A super-efficiency fit under vrs returns
  # NA for DMUs with no dominating peer; a directional fit scored against an
  # external reference set can be infeasible.
  sup <- suppressWarnings(dea(d$x, d$y, rts = "vrs", super = TRUE))
  expect_gt(length(capture.output(print(sup))), 0L)
  expect_gt(length(capture.output(summary(sup))), 0L)

  r <- dea_sim(30, p = 1, q = 1, seed = 2)
  xe <- matrix(c(1.5, 1.5), ncol = 1)
  ye <- matrix(c(0.5, max(r$y) * 3), ncol = 1)
  gd <- suppressWarnings(dea_ddf(xe, ye,
    direction = "in", rts = "vrs",
    xref = r$x, yref = r$y
  ))
  expect_true(any(is.na(gd$beta)))
  expect_gt(length(capture.output(print(gd))), 0L)
  expect_gt(length(capture.output(summary(gd))), 0L)
})

test_that("the bandwidth rules all run and give a positive bandwidth", {
  # bw is offered as four rules and a number, and only the default was ever
  # exercised. They disagree by design -- the reflected density is bimodal
  # enough that a normal reference oversmooths it -- so the check is that each
  # produces a usable bandwidth, not that they agree.
  d <- toy(n = 30, p = 1, q = 1, seed = 7)
  fit <- dea(d$x, d$y, rts = "vrs")
  hs <- vapply(c("silverman", "nrd0", "ucv", "sj"), function(rule) {
    b <- suppressWarnings(dea_boot(fit,
      B = 10, seed = 1, bw = rule,
      progress = FALSE
    ))
    b$bw
  }, numeric(1))
  expect_true(all(is.finite(hs) & hs > 0))
  # A number is taken as the bandwidth itself.
  b <- suppressWarnings(dea_boot(fit,
    B = 10, seed = 1, bw = 0.05,
    progress = FALSE
  ))
  expect_equal(b$bw, 0.05)
  expect_error(dea_boot(fit, B = 10, bw = -1), "positive")
})

test_that("peer counts exclude the DMU itself and agree with summary()", {
  data("charnes1981", package = "DEA")
  X <- as.matrix(charnes1981[, paste0("x", 1:5)])
  Y <- as.matrix(charnes1981[, paste0("y", 1:3)])
  f <- dea(X, Y, rts = "vrs")
  pc <- peers(f, count = TRUE)
  expect_named(pc, c("peer", "referenced_by", "share"))
  expect_equal(nrow(pc), f$nref)
  expect_false(is.unsorted(-pc$referenced_by))
  # By hand from the long table: rows where the peer is someone else.
  p <- peers(f)
  hand <- table(factor(p$peer[p$peer != p$dmu], levels = f$ref))
  expect_equal(pc$referenced_by, as.integer(hand[pc$peer]))
  # The zero tail among efficient DMUs is exactly the isolated-DMU flag.
  zero <- pc$peer[pc$referenced_by == 0L]
  iso <- f$dmu[DEA:::.dea_self_referencing(f)]
  expect_setequal(intersect(zero, f$dmu[f$efficient]), iso)
  # summary() prints the same counts, not counts inflated by one.
  out <- capture.output(summary(f))
  i <- grep("most frequently referenced", out)
  printed <- as.integer(strsplit(trimws(out[i + 3L]), " +")[[1]])
  expect_equal(printed, head(pc$referenced_by, length(printed)))
  # Super-efficiency has no diagonal to drop; peers = FALSE has no table.
  s <- dea(X, Y, rts = "crs", super = TRUE)
  expect_equal(
    sum(peers(s, count = TRUE)$referenced_by),
    sum(s$lambda > 1e-8, na.rm = TRUE)
  )
  expect_error(peers(dea(X, Y, peers = FALSE), count = TRUE), "no peers")
})

test_that("the score density is reflected at the frontier, integrates to 1", {
  s <- dea_sim(200, p = 2, q = 1, seed = 3)
  trap <- function(d) sum(diff(d$x) * (head(d$y, -1) + tail(d$y, -1)) / 2)
  # Input orientation: scores at or below 1, no mass beyond it.
  f <- dea(s$x, s$y, rts = "vrs")
  d <- DEA:::.dea_density(f$eff, 1)
  expect_true(d$reflected)
  expect_identical(d$side, "below")
  expect_lte(max(d$x), 1)
  # Reflected mass is all inside: a plain density() would lose roughly half
  # the kernel of every efficient DMU past 1.
  expect_equal(trap(d), 1, tolerance = 0.02)
  plain <- stats::density(f$eff)
  inside <- plain$x <= 1
  expect_lt(sum(diff(plain$x[inside]) * head(plain$y[inside], -1)), 0.97)
  # Output orientation reflects on the other side; DDF at 0.
  g <- dea(s$x, s$y, rts = "vrs", orientation = "out")
  expect_identical(DEA:::.dea_density(g$eff, 1)$side, "above")
  h <- dea_ddf(s$x, s$y)
  expect_identical(
    DEA:::.dea_density(h$eff, DEA:::.dea_score_bound(h))$side,
    "above"
  )
  # Super-efficiency straddles 1: no reflection.
  k <- dea(s$x, s$y, rts = "crs", super = TRUE)
  expect_false(DEA:::.dea_density(k$eff, 1)$reflected)
  # The bandwidth is the robust normal-reference rule on the reflected scores.
  # (dea_boot() applies the same rule to the Shephard distances 1 / theta,
  # which is what it resamples, so the two bandwidths differ.)
  expect_equal(
    d$bw,
    DEA:::.dea_bandwidth("silverman", c(f$eff, 2 - f$eff), length(f$eff))
  )
  b <- dea_boot(f, B = 20, seed = 1, progress = FALSE)
  dist <- 1 / f$eff
  expect_equal(
    b$bw,
    DEA:::.dea_bandwidth("silverman", c(dist, 2 - dist), length(dist))
  )
  # plot() draws it and returns it.
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  fv <- dea(s$x, s$y, rts = "vrs")
  out <- plot(fv)
  expect_equal(attr(out, "density")$bw, d$bw)
  # The value is still the score vector 1.0.0 returned.
  expect_equal(as.numeric(out), as.numeric(fv$eff[is.finite(fv$eff)]))
})

test_that("peers() labels unnamed DMUs by row number, named ones by name", {
  # Assistants write data$id[peers(fit)$peer]. With character labels "1".."n"
  # that indexes by NAME and returns NA, which the AI-assistant evaluation
  # (P04) found; integer labels index the right rows.
  set.seed(3)
  x <- matrix(runif(30, 1, 5), 15)
  y <- matrix(runif(15, 1, 5), 15)
  id <- paste0("h", 1:15)
  p <- peers(dea(x, y, rts = "vrs"))
  expect_type(p$dmu, "integer")
  expect_type(p$peer, "integer")
  expect_false(anyNA(id[p$peer]))
  expect_false(anyNA(id[p$dmu]))
  pc <- peers(dea(x, y, rts = "vrs"), count = TRUE)
  expect_type(pc$peer, "integer")

  rownames(x) <- id
  pn <- peers(dea(x, y, rts = "vrs"))
  expect_type(pn$peer, "character")
  expect_true(all(pn$peer %in% id))
  # Same peer structure either way.
  expect_identical(id[p$peer], pn$peer)
  expect_equal(p$lambda, pn$lambda)
})

# Regression tests for bugs fixed before 1.1.0 went to CRAN. See NEWS.md,
# "Reliability".

test_that("the frontier plot is drawn from the reference technology", {
  pf <- tempfile(fileext = ".pdf")
  grDevices::pdf(pf)
  on.exit(
    {
      grDevices::dev.off()
      unlink(pf)
    },
    add = TRUE
  )
  # Self-referenced: the line passes through the efficient DMUs.
  for (r in c("crs", "vrs", "fdh")) {
    f <- suppressWarnings(dea(c(1, 2, 4), c(2, 4, 5),
      rts = r,
      orientation = "out"
    ))
    fr <- plot(f, ngrid = 7)
    expect_equal(fr$y[fr$x == 1], 2)
    expect_equal(fr$y[fr$x == 4], if (r == "crs") 8 else 5)
  }
  # External reference set: the reference DMUs' frontier, not the evaluated.
  f <- suppressWarnings(dea(c(1.5, 3), c(1, 1),
    rts = "vrs",
    orientation = "out", xref = c(1, 2, 4),
    yref = c(2, 4, 5)
  ))
  fr <- plot(f, ngrid = 5)
  expect_equal(fr$y, c(2, 3.5, 4.25, 4.625, 5))
})

test_that(paste0(
  "plot() has a method for the test, subsampling, regression and Malmquist ",
  "classes"
), {
  # Found 2026-12-20: these four fell through to plot.default(), which drew
  # nothing useful or stopped with "'x' is a list" / "need finite 'ylim'".
  skip_if_not_installed("grDevices")
  d <- toy(n = 30, p = 2, q = 1, returns = 0.8, seed = 1)

  # The test, both null distributions. Each panel's critical value must sit
  # on the side the method rejects on, and agree with the reported verdict.
  for (meth in c("bootstrap", "subsample")) {
    rt <- suppressWarnings(dea_rts_test(d$x, d$y,
      method = meth, B = 49,
      m = if (meth == "subsample") 20,
      seed = 1, progress = FALSE
    ))
    pr <- draw(plot(rt))
    expect_named(pr, c("replications", "observed", "critical"))
    expect_identical(dim(pr$replications), c(49L, 2L))
    rej <- if (meth == "bootstrap") {
      pr$observed < pr$critical
    } else {
      pr$observed > pr$critical
    }
    expect_identical(unname(rej), unname(as.logical(rt$reject)))
  }

  fit <- dea(d$x, d$y, rts = "vrs")
  ss <- suppressWarnings(dea_subsample(fit,
    m = 25, B = 100, seed = 1,
    progress = FALSE
  ))
  sp <- draw(plot(ss))
  expect_true(is.data.frame(sp))
  expect_false(is.unsorted(sp$bias_corrected))
  expect_true(all(sp$ci_lower <= sp$bias_corrected + 1e-8))

  set.seed(1)
  n <- 60
  X <- matrix(runif(2 * n, 1, 10), n, 2)
  z <- cbind(z1 = runif(n), z2 = rnorm(n))
  mu <- 1 + 0.8 * z[, 1] - 0.3 * z[, 2]
  lo <- pnorm((1 - mu) / 0.5)
  delta <- mu + 0.5 * qnorm(lo + (1 - lo) * runif(n))
  y <- matrix(apply(X, 1, function(r) prod(r)^0.45) / delta, ncol = 1)
  rg <- suppressWarnings(dea_reg(
    dea(X, y,
      rts = "vrs", orientation = "out",
      slack = FALSE
    ),
    z,
    algorithm = "sw1", L2 = 50, seed = 1, progress = FALSE
  ))
  rp <- draw(plot(rg))
  # Covariates only: the intercept and sigma are on other scales.
  expect_identical(rp$term, c("z1", "z2"))

  pan <- data.frame(
    id = rep(1:15, 3), t = rep(1:3, each = 15),
    x1 = seq(1, 2, length.out = 45), x2 = rev(seq(1, 3, length.out = 45)),
    y = 1 + (1:45 %% 7) / 7
  )
  mq <- suppressWarnings(dea_malmquist(c("x1", "x2"), "y",
    id = "id", period = "t",
    data = pan
  ))
  mp <- draw(plot(mq))
  # The marked points are the geometric means print() reports, pooled over
  # every DMU-pair.
  v <- mq$table$malmquist
  v <- v[is.finite(v) & v > 0]
  expect_equal(mp[["malmquist"]], exp(mean(log(v))))
})

test_that(paste0(
  "plot() on a one-DMU or all-tied fit draws points, not a broken ",
  "histogram"
), {
  # Found 2026-12-20: hist(breaks = "FD") stopped with "missing value where
  # TRUE/FALSE needed" when the scores had no spread.
  skip_if_not_installed("grDevices")
  d <- toy(n = 30, p = 2, q = 1, seed = 1)
  f1 <- suppressWarnings(dea(d$x[1, , drop = FALSE], d$y[1, , drop = FALSE]))
  expect_equal(as.numeric(draw(plot(f1))), 1)
  f3 <- suppressWarnings(dea(d$x[1:3, ], d$y[1:3, , drop = FALSE]))
  expect_length(draw(plot(f3)), 3L)
})

test_that("the small-sample warnings count in the singular when it is one", {
  # Found 2026-12-20: "Only 3 DMUs for 1 inputs and 1 outputs".
  x <- matrix(c(1, 2, 3), ncol = 1)
  y <- matrix(c(1, 3, 2), ncol = 1)
  expect_warning(dea(x, y), "for 1 input and 1 output\\.")
  expect_warning(dea_ddf(x, y), "for 1 input and 1 output;")
})

test_that("the drawn critical value reproduces the p-value's verdict exactly", {
  # Both tails, small and large B, observed values on and between the draws.
  set.seed(42)
  for (N in c(9L, 19L, 49L, 199L)) {
    for (a in c(0.01, 0.05, 0.1)) {
      d <- round(stats::runif(N), 2) # rounded: ties included
      obs <- c(d[1:5], stats::runif(20))
      lo <- DEA:::.rtst_critical(d, a, upper = FALSE)
      hi <- DEA:::.rtst_critical(d, a, upper = TRUE)
      for (o in obs) {
        expect_identical(o < lo, (sum(d <= o) + 1) / (N + 1) < a)
        expect_identical(o > hi, (sum(d >= o) + 1) / (N + 1) < a)
      }
    }
  }
})
