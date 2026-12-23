# dea_facets(): extreme-efficient classification and efficient faces.

# Five DMUs, one input, one output, vrs:
#   1 (1, 1)  2 (2, 3)  3 (3, 4)  4 (4, 5)  5 (1, 0.5)
# The vrs frontier runs 1 -> 2 (slope 2) -> 4 (slope 1). DMU 3 is the
# midpoint of 2 and 4: efficient but not a corner. DMU 5 uses the least
# input, so its radial input score is 1, but DMU 1 produces more with the
# same input: weakly efficient. Maximal faces: {2, 3, 4} and {1, 2}, each a
# segment, which is full-dimensional here (p + q - 1 = 1).
# Under crs only DMU 2 (productivity 1.5) is efficient, a single ray.
test_that("the five-DMU example matches the hand-worked classes and faces", {
  x <- c(1, 2, 3, 4, 1)
  y <- c(1, 3, 4, 5, 0.5)
  f <- suppressWarnings(dea_facets(x, y, rts = "vrs"))
  expect_identical(unname(f$class), c(
    "extreme efficient", "extreme efficient",
    "efficient", "extreme efficient",
    "weakly efficient"
  ))
  expect_identical(f$face_index, list(c(2L, 3L, 4L), c(1L, 2L)))
  expect_identical(f$dim, c(1L, 1L))
  expect_true(all(f$full_dimensional))
  expect_output(print(f), "2 full-dimensional")
  # A sixth DMU inside the technology is inefficient.
  g <- suppressWarnings(dea_facets(c(x, 4), c(y, 3), rts = "vrs"))
  expect_identical(unname(g$class[6]), "inefficient")
  h <- suppressWarnings(dea_facets(x, y, rts = "crs"))
  expect_identical(unname(h$class), c(
    "inefficient", "extreme efficient",
    "inefficient", "inefficient", "inefficient"
  ))
  expect_identical(h$faces, list("2"))
  expect_true(h$full_dimensional)
})

# Faces pinned to deaR::maximal_friends (deaR 1.4) on dea_sim(25, 2, 2,
# seed = 1). The sets are typed in because deaR is not a dependency.
test_that("the maximal faces agree with deaR::maximal_friends", {
  d <- dea_sim(25, 2, 2, seed = 1)
  key <- function(f) {
    sort(vapply(f$face_index, function(s) {
      paste(sort(s), collapse = ",")
    }, character(1)))
  }
  expect_identical(
    key(dea_facets(d$x, d$y, rts = "crs")),
    c(
      "3,10,25", "3,6,25", "4,11,17", "4,11,20", "4,6,17",
      "6,17,25"
    )
  )
  expect_identical(
    key(dea_facets(d$x, d$y, rts = "vrs")),
    c(
      "1,11,13,20", "1,11,13,22", "1,2,13,22", "1,2,5,13",
      "1,2,5,22", "1,5,11,22", "10,11,22,25", "11,17,22,25",
      "3,10,16", "3,10,22,25", "3,17,22,25", "3,6,17,22",
      "3,6,17,25", "4,6,11,17", "4,6,11,20", "5,10,11,22",
      "6,11,13,20", "6,11,13,22", "6,11,17,22"
    )
  )
})

test_that("extreme efficient is exactly radial super-efficiency above 1", {
  for (s in 1:4) {
    d <- dea_sim(60, 2, 1, seed = s)
    for (rts in c("crs", "vrs")) {
      f <- dea_facets(d$x, d$y, rts = rts)
      a <- dea(d$x, d$y, rts = rts, super = TRUE)
      ext <- f$class == "extreme efficient"
      expect_identical(unname(ext), unname(is.na(a$eff) | a$eff > 1 + 1e-9),
        info = paste(s, rts)
      )
    }
  }
})

test_that("faces contain only efficient DMUs and facets have full dimension", {
  d <- dea_sim(30, 2, 2, seed = 4)
  f <- dea_facets(d$x, d$y, rts = "vrs")
  eff <- which(f$class %in% c("extreme efficient", "efficient"))
  expect_true(all(unlist(f$face_index) %in% eff))
  expect_true(all(f$dim <= 3L))
  expect_identical(f$full_dimensional, f$dim == 3L)
  # Every efficient DMU is on some face.
  expect_true(all(eff %in% unlist(f$face_index)))
})

test_that("dea_facets() refuses what it does not offer", {
  d <- dea_sim(20, 2, 1, seed = 1)
  expect_error(dea_facets(d$x, d$y, xref = d$x), "xref")
  expect_error(dea_facets(d$x, d$y, rts = "fdh"), "rts")
  expect_error(dea_facets(d$x, d$y, max_sets = 3), "raise `max_sets`")
})

test_that("plot and nobs read a facets fit", {
  d <- dea_sim(25, 2, 1, seed = 3)
  f <- dea_facets(d$x, d$y)
  expect_identical(nobs(f), 25L)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_identical(plot(f), f)
  expect_identical(plot(f, main = "classes"), f)
})

test_that("max_sets below 1, or not a number, is refused by name", {
  d <- dea_sim(25, 2, 1, seed = 3)
  for (bad in list(-1, 0, NA, "many", c(10, 20))) {
    expect_error(dea_facets(d$x, d$y, max_sets = bad),
      "`max_sets` must be a single number of at least 1",
      fixed = TRUE, info = deparse(bad)
    )
  }
})
