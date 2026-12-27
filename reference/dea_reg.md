# Two-stage efficiency regression (Simar and Wilson 2007)

Regress efficiency on covariates, correctly. `dea_reg()` implements
Algorithms \#1 and \#2 of Simar and Wilson (2007): a truncated
regression of the estimated distance functions on `z`, with a bootstrap
for the standard errors, and — under Algorithm \#2 — a bias correction
of the scores before the regression is run at all.

## Usage

``` r
dea_reg(object, z, data = NULL,
        algorithm = c("sw2", "sw1"),
        L1 = 100L, L2 = 2000L, alpha = 0.05,
        seed = NULL, progress = interactive(),
        interval = c("percentile", "basic"))

# S3 method for class 'dea_reg'
plot(x, ...)
```

## Arguments

- object:

  A radial fit from
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md). Fits
  from
  [`dea_nd`](https://davidhbernstein.github.io/DEA/reference/dea_nd.md),
  [`dea_wr`](https://davidhbernstein.github.io/DEA/reference/dea_wr.md)
  and
  [`dea_categorical`](https://davidhbernstein.github.io/DEA/reference/dea_categorical.md)
  are refused: this procedure would re-solve them without their
  restrictions.

- z:

  The covariates, in any of the forms
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md)
  accepts for `x`: a matrix, a data frame, column names or a one-sided
  formula. An intercept is added unless a constant column is already
  present. A factor enters as dummy variables when `z` is a formula;
  given as a data frame or column names, `z` must be numeric.

- data:

  Optional data frame the names or formula refer to.

- algorithm:

  `"sw2"` for the double bootstrap of Algorithm \#2, the default and the
  one the paper recommends; `"sw1"` for the single bootstrap of
  Algorithm \#1.

- L1:

  Replications in the bias-correction loop, Algorithm \#2 only. Each one
  is a full DEA sweep, so this is where the time goes.

- L2:

  Replications in the bootstrap of the coefficients.

- alpha:

  One minus the nominal coverage of the intervals.

- seed:

  Passed to [`set.seed()`](https://rdrr.io/r/base/Random.html) for
  reproducibility. The caller's random-number stream is restored
  afterwards.

- progress:

  Print a counter.

- interval:

  `"percentile"`, the default, for the quantiles of the bootstrap
  coefficients; `"basic"` for the formula in Simar and Wilson (2007),
  which reflects those quantiles about the estimate. See Details.

- x:

  An object of class `"dea_reg"`.

- ...:

  For `plot`, passed to
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

## Value

An object of class `"dea_reg"`. `table` has one row per coefficient with
the estimate, the bootstrap standard error, the interval and the
bootstrap's own estimate of the bias in that coefficient. `delta` is the
response the regression used, `delta_bc` and `bias` the corrected scores
and the correction under Algorithm \#2, and `boot` the full matrix of
bootstrap replications. `interval` is the type of interval reported.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws each
covariate's coefficient with its interval, the intercept and `sigma`
left out, and returns those rows of `table` invisibly. A coefficient
right of the zero line means less efficiency.

## Details

**Why not OLS, and why not Tobit.** Regressing DEA scores on covariates
is one of the most common things done with DEA and one of the most
common things done wrong. The scores share an estimated frontier, so
they are correlated by construction in a way that depends on the sample,
and conventional standard errors do not describe their sampling
distribution. Tobit does not fix this. Censoring is a statement about
how a variable is *observed*; the mass at the frontier here is an
artefact of a boundary estimator, not a censored observation of
something else. The efficient DMUs are therefore *dropped*, not censored
— once it is known the frontier was hit, that observation says nothing
further about `z`.

**The response is Shephard's distance, so read the signs carefully.**
The regression is in \\\delta \ge 1\\, with \\\delta = 1/\theta\\
input-oriented and \\\delta = \phi\\ output-oriented, truncated from the
left at 1. A **positive** coefficient therefore means the covariate is
associated with *less* efficiency. That is the opposite of what a reader
expects from a regression on \\\theta\\, it is what the paper reports,
and [`print()`](https://rdrr.io/r/base/print.html) says so on every fit.

**What Algorithm \#2 adds, and why it is the default.** \\\hat\delta\\
is a biased estimate of \\\delta\\, biased toward 1, so Algorithm \#1
regresses on something systematically shifted. The bias is roughly
common across DMUs, so it lands mostly on the *intercept*. Algorithm
\#2's inner loop draws a \\\delta^\*\\ from the fitted model, builds a
pseudo-sample whose true distance is that \\\delta^\*\\ — scaling a
DMU's inputs by a factor scales its input distance by the same factor,
so the construction is exact — re-estimates the original points against
the pseudo-technology, and corrects \\\hat\delta\\ before the regression
is fitted.

As in
[`dea_boot`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md),
the pseudo-sample is the *technology* and the points *evaluated* against
it are the originals. Getting that backwards produces a number for every
DMU and measures nothing.

**When the truncated regression does not converge.** The model needs the
inefficiencies to look like a truncated normal. When they look
exponential instead — a mode at 1 and a long right tail — the likelihood
can have no maximum: the fit slides toward a very negative intercept and
a growing \\\sigma\\ along a ridge where the log-likelihood gains about
0.01 in total, and the optimiser stops wherever the gain drops below its
tolerance. `dea_reg()` warns when the reported fit did not converge, and
when more than 5% of the bootstrap replications fail to; the dropped
replications are not a random subset, so the interval is then unreliable
too. On 80 DMUs with exponential inefficiencies a quarter of the
replications failed; on the truncated normal design of the examples,
none did. Restarting the optimiser does not help: it stops eventually,
at intercepts from about -80 to -400.

**On a design whose \\\beta\\ is known**, 200 replications at \\n =
150\\, against a nominal 95% interval:

|                     |               |               |                       |
|---------------------|---------------|---------------|-----------------------|
|                     | Algorithm \#1 | Algorithm \#2 | OLS on \\\hat\delta\\ |
| intercept, bias     | -0.070        | -0.039        | +0.052                |
| intercept, coverage | 0.650         | 0.785         | 0.440                 |
| slope 1, bias       | -0.015        | +0.005        | -0.160                |
| slope 1, coverage   | 0.900         | 0.905         | 0.065                 |
| slope 2, bias       | +0.009        | -0.001        | +0.083                |
| slope 2, coverage   | 0.885         | 0.920         | 0.000                 |

Read the slope rows first. **The naive route's intervals essentially
never contain the truth** — 0.065 and 0.000 against a nominal 0.95 — and
its slope bias is ten times Algorithm \#2's. Two things are wrong with
it at once and the table cannot separate them: the likelihood is
misspecified, because the data generating process is truncated, and the
standard errors describe a sampling distribution the scores do not have.

**One cell goes the other way, and it is worth saying so.** On the
*intercept point estimate* OLS is no worse: its bias is +0.052 against
Algorithm \#2's -0.039, in the opposite direction and of much the same
size, and paired across the 200 datasets the difference in absolute
error does not resolve. The case against the naive route rests on the
slopes and on the intervals, not on every number in the table.

Between the two algorithms: **\#2 is nearer the truth for every
coefficient**, and comparing them on the same 200 datasets rather than
as two samples, decisively so (paired \\\|t\|\\ of 13.4, 3.8 and 4.4).
On interval *coverage* it beats \#1 on the intercept, +0.135 with a
paired standard error of 0.027; for the slopes both sit near 0.90 and
the difference is not resolvable at this many replications. **Neither
reaches nominal coverage on the intercept**, which is where the frontier
bias concentrates.

**Which interval.** Write \\\hat\beta\\ for the estimate and \\q\_{lo},
q\_{hi}\\ for the quantiles of its bootstrap replications.
`interval = "percentile"` reports \\\[q\_{lo}, q\_{hi}\]\\.
`interval = "basic"` reports \\\[2\hat\beta - q\_{hi}, 2\hat\beta -
q\_{lo}\]\\, which is equations 22 and 23 of Simar and Wilson (2007).
The paper calls its own interval a percentile interval, so check the
formula rather than the name when comparing software. The two have the
same width. Their coverage on the design above, from the same draws on
500 samples at each \\n\\ (`L2 = 1000`, nominal 95%):

|                          |                 |            |                |           |
|--------------------------|-----------------|------------|----------------|-----------|
|                          | percentile, 150 | basic, 150 | percentile, 60 | basic, 60 |
| Algorithm \#1, intercept | 0.658           | 0.758      | 0.764          | 0.884     |
| Algorithm \#1, slope 1   | 0.900           | 0.896      | 0.906          | 0.890     |
| Algorithm \#1, slope 2   | 0.876           | 0.868      | 0.880          | 0.852     |
| Algorithm \#2, intercept | 0.824           | 0.850      | 0.802          | 0.876     |
| Algorithm \#2, slope 1   | 0.926           | 0.926      | 0.912          | 0.914     |
| Algorithm \#2, slope 2   | 0.932           | 0.916      | 0.890          | 0.892     |

`"basic"` covers the intercept better here, by 0.03 to 0.12, though
still short of nominal. On the slopes, which are usually the question,
it is level or slightly worse: the largest differences are -0.028
(paired standard error 0.007) and -0.016 (0.006).

The intercept result depends on the design. On one near Simar and
Wilson's own, with one covariate \\z\\, \\\beta = (0.5, 0.5)\\ and
\\\sigma = 1\\, the percentile interval covers better under Algorithm
\#2 (1000 samples at \\n = 100\\, 500 at \\n = 400\\, `L2 = 2000`):

|           |                 |            |                 |            |
|-----------|-----------------|------------|-----------------|------------|
|           | percentile, 100 | basic, 100 | percentile, 400 | basic, 400 |
| intercept | 0.943           | 0.893      | 0.948           | 0.942      |
| slope     | 0.947           | 0.928      | 0.944           | 0.938      |

`"percentile"` therefore stays the default. The scripts are
`tools/reg_interval_coverage.R` and `tools/reg_interval_coverage_2.R` in
the package's development repository.

The script that measures the first table is
`horserace/twostage_experiment.R` in the package's development
repository; a smaller version of it is a test.

**What is not bootstrapped.** The covariates. `z` is fixed, exactly as
in the paper; the resampling is of the error term and, under Algorithm
\#2, of the frontier.

**Cost.** Algorithm \#1 is `L2` truncated regressions and is fast.
Algorithm \#2 adds `L1` full DEA sweeps, which is where essentially all
of its time goes; the paper's suggested `L1 = 100` is the default.

## References

Simar, L. and Wilson, P. W. (2007). Estimation and inference in
two-stage, semi-parametric models of production processes. *Journal of
Econometrics* 136, 31–64.

Simar, L. and Wilson, P. W. (2011). Two-stage DEA: caveat emptor.
*Journal of Productivity Analysis* 36, 205–218.

## See also

[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md),
[`dea_boot`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md)

## Examples

``` r
## A technology whose true distances depend on z.
set.seed(1)
n <- 80
X <- matrix(runif(2 * n, 1, 10), n, 2)
z <- cbind(z1 = runif(n), z2 = rnorm(n))
## The model Simar and Wilson assume: delta = z'beta + e >= 1, with e normal
## and truncated so that delta never falls below 1. Here beta = (1, 0.8, -0.3)
## and sigma = 0.5. Inefficiencies drawn some other way -- exponential, say --
## can leave the likelihood with no maximum; dea_reg() then warns.
mu <- 1 + 0.8 * z[, 1] - 0.3 * z[, 2]
lo <- pnorm((1 - mu) / 0.5)
delta <- mu + 0.5 * qnorm(lo + (1 - lo) * runif(n))
y <- matrix(apply(X, 1, function(r) prod(r)^0.45) / delta, ncol = 1)

fit <- dea(X, y, rts = "vrs", orientation = "out", slack = FALSE)

## Algorithm #1 is quick; Algorithm #2 costs L1 DEA sweeps on top.
dea_reg(fit, z, algorithm = "sw1", L2 = 200, seed = 1, progress = FALSE)
#> --- Two-stage efficiency regression (Simar and Wilson 2007, Algorithm #1) ---
#> DMUs: 80   used (inefficient): 67   rts: vrs   orientation: out
#> bootstrap: L2 = 200   interval: 95% percentile
#> 
#>         term estimate      se    lower    upper boot_bias
#>  (Intercept)  0.66190 0.32605 -0.05881  1.12855  -0.02364
#>           z1  1.23636 0.36779  0.60424  2.01607   0.00723
#>           z2 -0.18455 0.09391 -0.37397 -0.04347  -0.01062
#>        sigma  0.49195 0.08408  0.34817  0.64230  -0.00545
#> 
#> The response is Shephard's distance, delta >= 1, so a POSITIVE
#> coefficient means the covariate is associated with LESS efficiency.

# \donttest{
r <- dea_reg(fit, z, algorithm = "sw2", L1 = 50, L2 = 500, seed = 1,
             progress = FALSE)
summary(r)
#> --- Two-stage efficiency regression (Simar and Wilson 2007, Algorithm #2) ---
#> DMUs: 80   used (above 1 after bias correction): 80   rts: vrs   orientation: out
#> bootstrap: L2 = 500, L1 = 50   interval: 95% percentile
#> 
#>         term estimate      se    lower    upper boot_bias
#>  (Intercept)  0.71721 0.30552 -0.00338  1.19188   0.00600
#>           z1  1.23144 0.36495  0.58466  1.96322  -0.01405
#>           z2 -0.19737 0.08664 -0.37020 -0.04908   0.00191
#>        sigma  0.55318 0.08004  0.40755  0.70445  -0.01660
#> 
#> The response is Shephard's distance, delta >= 1, so a POSITIVE
#> coefficient means the covariate is associated with LESS efficiency.
#> 
#> bias correction of the scores (Algorithm #2)
#>     Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
#> -0.43178 -0.19561 -0.13571 -0.16444 -0.09708 -0.06206 
#> 
#> delta_hat vs bias-corrected
#>             Min. 1st Qu. Median   Mean 3rd Qu.   Max.
#> delta_hat 1.0000  1.0936 1.3307 1.4830  1.7950 2.5944
#> corrected 1.0763  1.2947 1.4786 1.6474  1.9284 2.8568
# }
```
