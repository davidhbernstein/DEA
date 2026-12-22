# Window analysis

Window analysis: a DMU observed in each of \\T\\ periods is treated as
\\T\\ distinct DMUs inside a rolling window of \\w\\ consecutive
periods, giving \\T - w + 1\\ analyses of up to \\n w\\ units each. It
is the standard answer to a panel whose individual periods are too short
to discriminate, and it measures how stable a DMU's score is across the
windows it appears in.

## Usage

``` r
dea_window(x, y = NULL, id = NULL, period = NULL, data = NULL,
           width = 3L,
           rts = c("vrs", "crs", "nirs", "ndrs", "fdh"),
           orientation = c("in", "out"),
           scaling = TRUE)
```

## Arguments

- x, y:

  Inputs and outputs, stacked over DMU-periods, in any of the forms
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md)
  accepts. `x` may instead be a `"dea_panel"` object, in which case `y`,
  `id` and `period` are taken from it.

- id:

  Which DMU each row belongs to, as in
  [`dea_panel`](https://davidhbernstein.github.io/DEA/reference/dea_malmquist.md).

- period:

  Which period each row belongs to. **The order matters** and comes from
  the panel; see **Details**.

- data:

  Optional data frame the column names or formulas refer to.

- width:

  The window width in periods, at least 2 and at most the number of
  periods. **A vector is allowed and is the intended use**; see
  **Details**.

- rts, orientation, scaling:

  As in [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md),
  applied to every window.

## Value

An object of class `"dea_window"`. Its `table` has one row per (width,
window, DMU-period) with columns `width`, `window`, `win_from`,
`win_to`, `id`, `period`, `eff` and `status`; `panel` is the panel it
was built on. [`print()`](https://rdrr.io/r/base/print.html) gives the
mean score by window, [`summary()`](https://rdrr.io/r/base/summary.html)
the per-DMU mean, `range` and `ldr` (see Details), and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) the mean score
by window, one line per width.

## Details

**The output is a spread, not a score.** A DMU-period in the interior of
the panel appears in up to \\w\\ windows and therefore receives up to
\\w\\ different scores, because each window's technology is estimated
from a different set of points. Reading any one of them as “the” score
throws away what the method produces.
[`summary()`](https://rdrr.io/r/base/summary.html) reports two spreads
per DMU, and only one of them is about the windows. `ldr` is the largest
difference between scores of the *same* DMU-period in different windows
of the same width: the observation is held fixed and only the window
moves, so a DMU with a small `ldr` is being measured by a stable
technology and one with a large `ldr` has a score that depends on which
periods its window happens to contain. `range` is the spread of every
score the DMU received, over all its periods, windows and widths; it
also includes the DMU's genuine change between periods, so it can be
large under a perfectly stable technology.

**Why the pooling is the point.** DEA discriminates badly when the
sample is small relative to \\p + q\\ — the usual heuristic is \\n \ge
3(p + q)\\, which
[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md) warns
about — and a single period of a short panel often fails it where a
window of three periods does not. The price is that each DMU-period is
treated as a separate unit, so a window's technology is spanned by \\n
w\\ points rather than \\n\\. A window still below \\3(p + q)\\ points
is named in a warning.

**What pooling assumes, and it is the opposite of Malmquist.** Putting
several periods into one technology assumes the frontier did not move
within the window. A DMU that looks worse in a later window may simply
be facing a frontier that advanced. Window analysis measures stability
with the frontier held fixed;
[`dea_malmquist`](https://davidhbernstein.github.io/DEA/reference/dea_malmquist.md)
measures the movement of the frontier itself. Neither substitutes for
the other, and they are routinely confused.

**The width is ad hoc, and the literature says so.** No theory picks
\\w\\. The standard advice is to run two or three widths and see whether
the answer moves, so `width` takes a vector and the result carries a
`width` column — the advice costs an argument rather than a loop to be
reconciled by hand. A width equal to the number of periods is one
window, which is a pooled fit rather than a window analysis; it is
allowed, and it is the only case the method degenerates in.

**The period order is inherited from
[`dea_panel`](https://davidhbernstein.github.io/DEA/reference/dea_malmquist.md).**
A window is a contiguous block of that order, so a wrong order does not
fail here — it silently groups periods that are not neighbours. The
panel object prints the order it settled on, and a factor is how to set
it.

**Unbalanced panels are an ordinary case.** A window contains whatever
DMU-periods were observed in its periods, so a DMU absent from one
period simply has fewer scores. The `n` column of
[`summary()`](https://rdrr.io/r/base/summary.html) says how many each
DMU got.

## References

Charnes, A., Clark, C. T., Cooper, W. W. and Golany, B. (1984). A
developmental study of data envelopment analysis in measuring the
efficiency of maintenance units in the U.S. air forces. *Annals of
Operations Research* 2, 95–112.

Charnes, A., Cooper, W. W., Lewin, A. Y. and Seiford, L. M. (1994).
*Data Envelopment Analysis: Theory, Methodology and Application*.
Kluwer. Chapter 3, section 5.

## See also

[`dea_panel`](https://davidhbernstein.github.io/DEA/reference/dea_malmquist.md),
[`dea_malmquist`](https://davidhbernstein.github.io/DEA/reference/dea_malmquist.md),
[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md)

## Examples

``` r
## A four-period panel of 15 DMUs: 15 units a period is thin for p + q = 3,
## which is the situation window analysis exists for.
d <- lapply(1:4, function(t) dea_sim(15, p = 2, q = 1, seed = 100 + t))
pan <- dea_panel(do.call(rbind, lapply(d, `[[`, "x")),
                 do.call(rbind, lapply(d, `[[`, "y")),
                 id = rep(1:15, times = 4), period = rep(1:4, each = 15))

w <- dea_window(pan, width = 3)
w
#> --- Window analysis (input oriented, rts = vrs) ---
#> DMUs: 15   periods: 4   DMU-periods: 60
#> period order: 1 < 2 < 3 < 4
#> width(s): 3   windows: 2   fits scored: 90
#> 
#> mean efficiency by window
#> w3: 1-3 w3: 2-4 
#>  0.8880  0.8882 
#> 
#> The width is not pinned down by theory. Try two or three widths -- `width` takes
#> a vector -- and read the answer as stable only where it does not move.
head(w$table)
#>   width window win_from win_to id period       eff status
#> 1     3      1        1      3  1      1 0.7970109      0
#> 2     3      1        1      3  2      1 0.9877984      0
#> 3     3      1        1      3  3      1 1.0000000      0
#> 4     3      1        1      3  4      1 0.9711423      0
#> 5     3      1        1      3  5      1 1.0000000      0
#> 6     3      1        1      3  6      1 0.9471953      0

## Two widths, which is how the width's arbitrariness is meant to be handled:
## read as stable only what does not move between them.
w2 <- dea_window(pan, width = c(2, 3))
summary(w2)
#> --- Window analysis (input oriented, rts = vrs) ---
#> DMUs: 15   periods: 4   DMU-periods: 60
#> period order: 1 < 2 < 3 < 4
#> width(s): 2, 3   windows: 3, 2   fits scored: 180
#> 
#> mean efficiency by window
#> w2: 1-2 w2: 2-3 w2: 3-4 w3: 1-3 w3: 2-4 
#>  0.9252  0.8958  0.9001  0.8880  0.8882 
#> 
#> stability across windows, by DMU (first 10 of 15)
#>    id  n   mean    min    max  range    ldr
#> 1   1 12 0.8792 0.7008 0.9985 0.2978 0.1112
#> 2   2 12 0.9990 0.9878 1.0000 0.0122 0.0000
#> 3   3 12 0.9970 0.9859 1.0000 0.0141 0.0098
#> 4   4 12 0.9708 0.9306 1.0000 0.0694 0.0360
#> 5   5 12 0.9166 0.6904 1.0000 0.3096 0.0487
#> 6   6 12 0.9570 0.8593 1.0000 0.1407 0.0299
#> 7   7 12 0.8046 0.7179 0.8925 0.1746 0.0309
#> 8   8 12 0.8932 0.7942 1.0000 0.2058 0.1362
#> 9   9 12 0.8571 0.6747 1.0000 0.3253 0.0210
#> 10 10 12 0.8830 0.6798 1.0000 0.3202 0.0629
#> 
#> same DMU-period, different windows (ldr): median 0.0309, max 0.1362 (DMU 8)
#> A DMU whose ldr is large is not being measured by a stable technology;
#> its score depends on which periods the window happens to contain. `range`
#> also includes its change between periods, which is not instability.
```
