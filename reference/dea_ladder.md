# The efficiency ladder: how much of a score one peer is worth

Drop the peer a DMU's score leans on hardest, re-score it against what
is left, and repeat. The result says how much of the score was owed to a
single reference unit — the practical form of DEA's sensitivity to one
observation, for which the estimator itself offers no residual and no
standard error.

## Usage

``` r
dea_ladder(object, dmu, max_steps = NULL, threshold = 1e-8)
```

## Arguments

- object:

  A fit from
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md): the
  radial model, scored against itself, with `peers = TRUE` and
  `super = FALSE`. See **Details** for why it takes a fit rather than
  data. Fits from
  [`dea_nd`](https://davidhbernstein.github.io/DEA/reference/dea_nd.md),
  [`dea_wr`](https://davidhbernstein.github.io/DEA/reference/dea_wr.md)
  and
  [`dea_categorical`](https://davidhbernstein.github.io/DEA/reference/dea_categorical.md)
  are refused: this procedure would re-solve them without their
  restrictions.

- dmu:

  The DMU to audit, by name or by position. One DMU.

- max_steps:

  Stop after this many rungs. The default runs the ladder out.

- threshold:

  A `lambda` above this makes a reference DMU a peer, as in
  [`peers`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md).

## Value

An object of class `"dea_ladder"`. Its `table` has one row per rung:
`step` (0 is the fit as reported), `dropped` (the peer removed at that
rung, labelled as
[`peers`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
labels it), `lambda` (the weight that peer carried *in the reference set
it was dropped from*, not in the original fit), `n_ref` (reference DMUs
remaining), `eff` and `status`.
[`print()`](https://rdrr.io/r/base/print.html) shows the first ten
rungs, [`summary()`](https://rdrr.io/r/base/summary.html) adds the
single largest move and its share of the total, and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
climb.

## Details

**It only ever moves one way, and that is a check rather than a
coincidence.** Removing reference DMUs can only shrink the estimated
technology, so the evaluated point can only become *less* enveloped:
\\\theta\\ weakly increases toward 1 under an input orientation and
\\\phi\\ weakly decreases toward 1 under an output one. A ladder that
moved the other way would mean the refits were not nested.

**The evaluated DMU stays in the reference set.** Removing it would make
the program unbounded in the usual case and meaningless in the rest.
Keeping it is also what makes the ladder terminate: once its own peers
are gone it references itself alone and scores exactly 1. The ladder
therefore ends on the frontier by construction, and the number worth
reading is how many rungs that took and where the score moved most — not
the endpoint.

**Which peer goes first is defined, not left to the solver.** Each rung
drops the remaining peer with the largest `lambda`, ties broken by
reference-set order. That matters because peer sets are not unique when
the program has multiple optima, which is common, so an undefined rule
would give a different ladder on a different machine. What the ladder
measures is the sensitivity of the score to the peer set *this fit
returned*;
[`peers()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
shows it, and the caveat
[`summary()`](https://rdrr.io/r/base/summary.html) prints about
non-uniqueness applies here in full.

**Why it takes a fit rather than data.** Every setting that defines the
technology — `rts`, `orientation`, `scaling` — has to match the fit
whose score is being audited, and re-specifying them by hand invites
auditing a different model from the one fitted. The radial model only:
the non-radial fits do not carry the arguments a refit would need (a
direction, a measure), and guessing them would be the same mistake one
level down.

**Reading it with the isolated DMUs
[`summary()`](https://rdrr.io/r/base/summary.html) reports.**
[`summary()`](https://rdrr.io/r/base/summary.html) on a `"dea"` fit
lists the efficient DMUs that envelop no one — units nothing in the
sample is benchmarked against, efficient by default rather than by
comparison. The ladder is the other side of that question: for an
*inefficient* DMU, how much of its score rests on any one of the units
that do envelop it. A DMU whose score jumps most of the way to 1 on the
first rung was being measured against a single observation.

## References

Charnes, A., Cooper, W. W., Lewin, A. Y. and Seiford, L. M. (1994).
*Data Envelopment Analysis: Theory, Methodology and Application*.
Kluwer. Chapter 21, section 6.

Bogetoft, P. and Otto, L. (2011). *Benchmarking with DEA, SFA, and R*.
Springer, New York.

## See also

[`peers`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md),
[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md),
[`dea_boot`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md)
for sampling noise rather than peer dependence

## Examples

``` r
s <- dea_sim(30, p = 2, q = 1, seed = 7)
fit <- dea(s$x, s$y, rts = "vrs", orientation = "in")

## The least efficient DMU: how much of that score is one peer worth?
lad <- dea_ladder(fit, dmu = which.min(fit$eff))
lad
#> --- Efficiency ladder ---
#> DMU: 1   technology: VRS, input oriented
#> score 0.6722 -> 1 over 17 rung(s)
#>    step dropped lambda n_ref    eff status
#> 1     0      NA     NA    30 0.6722      0
#> 2     1      17 0.5443    29 0.7090      0
#> 3     2       4 0.9238    28 0.7119      0
#> 4     3       3 0.8683    27 0.7251      0
#> 5     4      28 0.6292    26 0.7319      0
#> 6     5       2 0.4954    25 0.7559      0
#> 7     6      27 0.5052    24 0.7722      0
#> 8     7      30 0.7778    23 0.8088      0
#> 9     8       5 0.6580    22 0.8107      0
#> 10    9      12 0.6795    21 0.8164      0
#> ... 8 further rung(s) in $table
#> 
#> Each rung drops the remaining peer with the largest lambda and re-scores
#> against what is left. The DMU itself always stays in the reference set, so
#> the ladder ends at 1. Peer sets are not unique: this is the sensitivity of
#> the score to the peers THIS fit returned.
summary(lad)
#> --- Efficiency ladder ---
#> DMU: 1   technology: VRS, input oriented
#> score 0.6722 -> 1 over 17 rung(s)
#>    step dropped lambda n_ref    eff status
#> 1     0      NA     NA    30 0.6722      0
#> 2     1      17 0.5443    29 0.7090      0
#> 3     2       4 0.9238    28 0.7119      0
#> 4     3       3 0.8683    27 0.7251      0
#> 5     4      28 0.6292    26 0.7319      0
#> 6     5       2 0.4954    25 0.7559      0
#> 7     6      27 0.5052    24 0.7722      0
#> 8     7      30 0.7778    23 0.8088      0
#> 9     8       5 0.6580    22 0.8107      0
#> 10    9      12 0.6795    21 0.8164      0
#> ... 8 further rung(s) in $table
#> 
#> Each rung drops the remaining peer with the largest lambda and re-scores
#> against what is left. The DMU itself always stays in the reference set, so
#> the ladder ends at 1. Peer sets are not unique: this is the sensitivity of
#> the score to the peers THIS fit returned.
#> 
#> largest single move: rung 15, dropping 7, 0.0594
#> share of the total move in that one rung: 0.181

## The score can only rise as the technology shrinks.
all(diff(lad$table$eff) >= -1e-9)
#> [1] TRUE

## Several DMUs at once, as a table of first-rung sensitivities.
who <- order(fit$eff)[1:3]
sapply(who, function(i) {
  l <- dea_ladder(fit, dmu = i, max_steps = 1)
  diff(l$table$eff)
})
#> [1] 0.03679709 0.03010142 0.03784357
```
