# Confidence intervals by the m out of n bootstrap

Subsampling intervals for radial efficiency scores: draw \\m \< n\\
observations, without replacement unless `replace = TRUE`, rescale by
the estimator's convergence rate, and invert. Simar and Wilson (2011),
with the data-driven choice of \\m\\ following Politis, Romano and Wolf.

## Usage

``` r
dea_subsample(object, m = NULL, B = 2000, alpha = 0.05,
              m_grid = NULL, B_select = 200L, window = 3L,
              seed = NULL, ncores = 1L, progress = interactive(),
              replace = FALSE)

# S3 method for class 'dea_subsample'
print(x, ...)
# S3 method for class 'dea_subsample'
summary(object, ...)
# S3 method for class 'dea_subsample'
plot(x, sort = TRUE, ...)
```

## Arguments

- object:

  A self-referenced radial fit from
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md).
  Unlike
  [`dea_boot`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md),
  `rts = "fdh"` is accepted. Fits from
  [`dea_nd`](https://davidhbernstein.github.io/DEA/reference/dea_nd.md),
  [`dea_wr`](https://davidhbernstein.github.io/DEA/reference/dea_wr.md)
  and
  [`dea_categorical`](https://davidhbernstein.github.io/DEA/reference/dea_categorical.md)
  are refused: this procedure would re-solve them without their
  restrictions.

- m:

  Subsample size. `NULL` chooses it by minimum volatility.

- B:

  Replications at the chosen `m`.

- alpha:

  Interval level.

- m_grid:

  Candidate values of `m`. The default is twelve points spaced
  geometrically between about \\n^{0.4}\\ and \\n^{0.9}\\.

- B_select:

  Replications used at each candidate while choosing `m`. Smaller than
  `B` on purpose: the selection only needs the endpoints to be
  comparable across `m`.

- window:

  Half-width of the neighbourhood the volatility is computed over.

- seed, ncores, progress:

  As in
  [`dea_boot`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md).

- replace:

  `FALSE`, the default, draws each subsample without replacement
  (subsampling). `TRUE` draws it with replacement, the \\m\\-bootstrap.
  Both are in Simar and Wilson (2011). See ‘With replacement’.

- x:

  An object of class `"dea_subsample"`.

- sort:

  For `plot`, order the DMUs by their bias-corrected estimate. `FALSE`
  keeps the data order.

- ...:

  For `plot`, passed to
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html); otherwise
  ignored.

## Value

An object of class `"dea_subsample"` whose `table` has one row per DMU
with `eff`, `bias_corrected`, `ci_lower`, `ci_upper` and `n_valid`. Also
`m`, `m_grid`, `endpoint_path`, `volatility`, `eligible`, `kappa` and
`replace`.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
intervals one row per DMU, as
[`plot.dea_boot`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md)
does, and returns the plotted rows invisibly.

## Details

[`dea_boot`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md)
resamples all \\n\\ observations. For a boundary estimator that is not
known to be consistent: the score's limiting distribution is driven by
how many observations land near the frontier, and an \\n\\-out-of-\\n\\
resample reproduces the sample's own boundary rather than the
population's. Simar and Wilson (2011) propose subsampling instead.

Writing \\\kappa\\ for the convergence exponent that
[`dea_rate`](https://davidhbernstein.github.io/DEA/reference/dea_sim.md)
already knows — \\2/(p+q+1)\\ under variable returns, \\2/(p+q)\\ under
constant, \\1/(p+q)\\ under free disposal — \\n^{\kappa}(\hat\theta_n -
\theta)\\ has a limiting distribution, and \$\$T^\*\_m =
m^{\kappa}(\hat\theta^\*\_m - \hat\theta_n)\$\$ estimates it, where
\\\hat\theta^\*\_m\\ scores the same observation against a subsample of
size \\m\\. Inverting gives the reported interval. No orientation branch
is needed: input-oriented \\\theta\\ is biased up and \\\theta^\*\_m\\
is larger still, output-oriented \\\phi\\ is biased down and
\\\phi^\*\_m\\ smaller still, and the signs carry themselves.

It also covers the case
[`dea_boot`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md)
refuses. Free disposal has no smoothed homogeneous bootstrap — the hull
is not convex — and subsampling is the scheme Jeong and Simar (2006)
propose for it.

**Choosing \\m\\ is the whole difficulty.** The theory asks for \\m \to
\infty\\ with \\m/n \to 0\\ and says nothing about which \\m\\ to use at
the \\n\\ in front of you. The minimum-volatility rule computes the
interval across a grid and takes the \\m\\ whose neighbourhood moves the
endpoints least, on the argument that a flat stretch is where the
asymptotics have bitten. Two things about the implementation:

- Only candidates with a *full* window are eligible. A clipped window
  averages over fewer neighbours, and a standard deviation over fewer
  points is smaller for no reason connected to stability — so clipping
  biases the rule toward the extreme \\m\\. Observed before this was
  fixed: on a 100-DMU fit the rule picked the first grid point at
  volatility 0.0107 against 0.0109 for a candidate in the middle of a
  genuinely flat stretch, purely because one was scored on four
  neighbours and the other on seven.

- Politis, Romano and Wolf choose \\m\\ for *one* parameter; here there
  are \\n\\ intervals at once. The volatility is therefore computed on
  the *mean* endpoints across DMUs and one \\m\\ serves all of them.
  That aggregation is a choice the method does not make, so `m_grid`,
  `endpoint_path` and `volatility` are returned for inspection and
  [`summary()`](https://rdrr.io/r/base/summary.html) prints the path.

## What subsampling costs, and who pays

Scoring an original observation against a subsample can have no solution
at all: under variable returns the point may lie outside the smaller
hull, and then there is no answer rather than a large one. That is not
an edge case, and the burden falls on exactly the DMUs an analyst cares
about. Share of replications with no solution, on
`dea_sim(returns = 0.9)`, output-oriented, variable returns:

|                             |               |               |               |
|-----------------------------|---------------|---------------|---------------|
|                             | \\m=n^{0.4}\\ | \\m=n^{0.6}\\ | \\m=n^{0.8}\\ |
| \\n=60\\, all DMUs          | 31.3%         | 15.7%         | 6.3%          |
| \\n=60\\, called efficient  | **58.1%**     | 39.2%         | 22.1%         |
| \\n=60\\, interior          | 26.5%         | 11.5%         | 3.5%          |
| \\n=150\\, all DMUs         | 27.3%         | 13.3%         | 5.0%          |
| \\n=150\\, called efficient | **59.6%**     | 42.7%         | 24.9%         |

The worst single DMU lost between 63% and 97% of its draws. So the
interval for a frontier DMU is built from the fewest observations, and a
smaller \\m\\ makes that worse at exactly the rate that makes the
asymptotics better.

`n_valid` is therefore reported per DMU, an interval needs at least
\\\lceil 2/\alpha \rceil\\ valid draws to be reported at all — below
that the \\\alpha/2\\ quantile is extrapolation into an empty tail
rather than an order statistic — and anything short comes back `NA` with
a warning naming the count.

## Does it cover better than dea_boot

Measured against `dea_sim`'s closed-form truth, 100 replications,
output-oriented variable returns, nominal 95%, both methods on the same
fit in every replication:

|                            |           |           |           |       |
|----------------------------|-----------|-----------|-----------|-------|
|                            | coverage  | frontier  | interior  | width |
| \\n=50\\, `dea_boot`       | 0.814     | 0.794     | 0.819     | 0.170 |
| \\n=50\\, `dea_subsample`  | 0.811     | **0.602** | 0.871     | 0.157 |
| \\n=200\\, `dea_boot`      | 0.879     | 0.710     | 0.897     | 0.089 |
| \\n=200\\, `dea_subsample` | **0.925** | 0.695     | **0.950** | 0.097 |

Three things to take from it, and only one of them is a recommendation.

**At \\n=200\\ it is a real improvement, and it is the interior that
improves.** Overall coverage rises 0.046 with a paired standard error of
0.0047 (\\t = 9.8\\), and interior coverage reaches 0.950 against a
nominal 0.95 — which is the package's largest documented inference
weakness closed, not narrowed.

**At \\n=50\\ it is not an improvement at all.** The paired difference
is -0.003 and does not resolve. Subsampling needs sample size, which is
what \\m \to \infty\\ with \\m/n \to 0\\ asks for and what \\n=50\\
cannot give.

**It never helps the frontier DMUs** — 0.794 to 0.602 at \\n=50\\ and
0.710 to 0.695 at \\n=200\\ — because that is where the infeasibility
above concentrates. If the units of interest are the ones the fit calls
efficient, this method has nothing to offer them and the smaller \\m\\
the selection prefers makes it worse.

## In more dimensions

The table above is one design, two inputs and one output. Repeated at
\\n=200\\, returns 0.9, with the baseline rerun on fresh seeds as a
control (100 replications per design, `B = 200`, nominal 95%):

|  |  |  |  |  |  |
|----|----|----|----|----|----|
|  | boot, interior | subsample, interior | paired gain (se) | boot width | subsample width |
| \\p=2, q=1\\ | 0.891 | 0.943 | +0.052 (0.005) | 0.089 | 0.094 |
| \\p=2, q=2\\ | 0.713 | 0.912 | +0.199 (0.007) | 0.136 | 0.196 |
| \\p=3, q=2\\ | **0.501** | 0.850 | +0.349 (0.010) | 0.170 | 0.237 |

The control reproduces the baseline to within its Monte Carlo error.
Past it, **the bootstrap's interior coverage collapses with the
dimension**, to about one half at \\p + q = 5\\, and subsampling's falls
much more slowly. So the recommendation above gets stronger as the
dimension grows, but it is not a cure: neither method reaches nominal at
\\p + q\\ of 4 or 5. Subsampling's intervals are wider, and they need to
be.

Counting an `NA` interval as a miss lowers subsampling's overall
coverage to 0.911 / 0.888 / 0.811. About 12–14% of frontier DMUs get
`NA`, against under 1% of interior ones. On the frontier, with `NA`
counted as a miss, subsampling covers 0.68 / 0.83 / 0.74 against the
bootstrap's 0.71 / 0.83 / 0.82, so the statement above that it does not
help the frontier holds in every dimension measured.

## Input orientation

**Input-oriented intervals can fail badly, whichever method is used, and
more data does not help.** A variable-returns hull cannot reach below
the smallest input in the sample. A DMU whose true benchmark lies below
it has a score the data do not determine at any \\n\\, and its interval
usually misses. The output-oriented counterpart, a benchmark above the
largest output, is a finite-sample matter that fades as \\n\\ grows.

Coverage off the estimated frontier, nominal 95%, on the same samples in
both orientations: `dea_sim(200, p, q, returns = 0.9)`, inputs uniform
on \\\[1, 2\]\\, `rts = "vrs"`, `B = 200`, 100 replications. *Inside*
restricts to DMUs whose true benchmark is inside the data.

|             |               |              |              |              |
|-------------|---------------|--------------|--------------|--------------|
| method      | orientation   | \\p=2, q=1\\ | \\p=2, q=2\\ | \\p=3, q=2\\ |
| bootstrap   | output        | 0.891        | 0.731        | 0.526        |
| bootstrap   | input         | 0.444        | 0.340        | 0.186        |
| bootstrap   | input, inside | 0.866        | 0.733        | 0.525        |
| subsampling | output        | 0.940        | 0.918        | 0.866        |
| subsampling | input         | 0.510        | 0.487        | 0.409        |
| subsampling | input, inside | 0.958        | 0.922        | 0.911        |

Only 41 to 49% of DMUs have their benchmark inside the data here. That
share depends on how widely the inputs are spread, and \\\[1, 2\]\\ is a
narrow range. With inputs uniform on \\\[1, 5\]\\ it is 79% at \\p=2,
q=1\\ and 72% at \\p=3, q=2\\, and input-oriented coverage rises to
0.691 and 0.277 for the bootstrap and 0.828 and 0.759 for subsampling.
In output orientation the same samples give 0.880 and 0.287, and 0.936
and 0.841, so a wider range narrows the gap but does not close it for
subsampling. Which DMUs are affected cannot be seen in practice, since
it depends on the true score. Where the question allows a choice, use
the output orientation for intervals.

## With replacement

Simar and Wilson (2011) give two consistent schemes with \\m \< n\\:
drawing without replacement, the default here, and with it, the
\\m\\-bootstrap, `replace = TRUE`. A repeated DMU adds nothing to a
technology, so at the same \\m\\ the second has fewer distinct reference
DMUs. Coverage of nominal 95% intervals on the same samples:
`dea_sim(n, p, q, returns = 0.9)`, variable returns, output orientation,
`B = 200`, \\m\\ chosen by the rule, 200 samples per row, `NA` counted
as a miss.

|  |  |  |  |  |  |  |  |  |
|----|----|----|----|----|----|----|----|----|
|  | interior, without | with | frontier, without | with | frontier `NA`, without | with | mean \\m\\, without | with |
| \\n=100, p=2, q=1\\ | 0.920 | 0.925 | 0.648 | 0.658 | 0.119 | 0.079 | 21 | 27 |
| \\n=100, p=2, q=2\\ | 0.882 | 0.883 | 0.806 | 0.814 | 0.098 | 0.072 | 17 | 22 |
| \\n=100, p=3, q=2\\ | 0.826 | 0.832 | 0.713 | 0.720 | 0.102 | 0.071 | 21 | 26 |
| \\n=200, p=2, q=1\\ | 0.949 | 0.954 | 0.697 | 0.712 | 0.179 | 0.138 | 33 | 41 |
| \\n=200, p=2, q=2\\ | 0.918 | 0.917 | 0.826 | 0.837 | 0.125 | 0.098 | 24 | 33 |
| \\n=200, p=3, q=2\\ | 0.860 | 0.854 | 0.750 | 0.767 | 0.142 | 0.076 | 34 | 46 |

**It changes little.** Interior coverage moves by at most 0.006 either
way. Frontier coverage rises by 0.007 to 0.017, and fewer frontier DMUs
are left without an interval. The rule chooses a larger \\m\\ with
replacement, which works against the difference; a fixed `m` was not
compared. Neither reaches nominal coverage at \\p + q\\ of 4 or 5. The
script and every number are in `tools/subsample_replace.R` and
`tools/subsample_replace_results.csv` in the package's development
repository.

## References

Jeong, S.-O. and Simar, L. (2006). Linearly interpolated FDH estimators
of multivariate efficiency scores. *Journal of Multivariate Analysis*
97, 2141–2161.

Politis, D. N., Romano, J. P. and Wolf, M. (1999). *Subsampling*.
Springer.

Simar, L. and Wilson, P. W. (2011). Inference by the \\m\\ out of \\n\\
bootstrap in nonparametric frontier models. *Journal of Productivity
Analysis* 36, 33–53.

## See also

[`dea_boot`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md)
for the full-sample bootstrap this is an alternative to,
[`dea_rate`](https://davidhbernstein.github.io/DEA/reference/dea_sim.md)
for the exponent,
[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md).

## Examples

``` r
sim <- dea_sim(80, p = 2, q = 1, returns = 0.9, seed = 5)
fit <- dea(sim$x, sim$y, rts = "vrs", orientation = "out", slack = FALSE)

r <- dea_subsample(fit, m = 20, B = 200, seed = 1, progress = FALSE)
r
#> --- Subsampling intervals (m out of n) ---
#> model: radial, vrs, output orientation
#> n = 80   m = 20  (supplied)   kappa = 0.5
#> B = 200   1.46 sec
#> 
#> mean interval width: 0.1246   mean correction: 0.0432
#> usable replications: median 200 of 200, fewest 40
#> 
#> first rows
#>    dmu    eff bias_corr  lower  upper
#> 1    1 1.1063    1.1629 1.1063 1.2494
#> 2    2 1.3125    1.3428 1.3143 1.3807
#> 3    3 2.3802    2.4872 2.3802 2.6785
#> 4    4 1.0000    1.0066 1.0000 1.0531
#> 5    5 1.1344    1.1747 1.1439 1.2500
#> 6    6 1.5809    1.7537 1.5809 1.9110
#> 7    7 2.4307    2.4988 2.4307 2.6095
#> 8    8 1.2805    1.3089 1.2827 1.3460
#> 9    9 1.0801    1.1128 1.0801 1.1607
#> 10  10 1.2486    1.3088 1.2499 1.3786

## The m selection, as a path to be inspected rather than trusted. On 80 DMUs
## the default grid reaches down to m = 6, where a few efficient DMUs lose most
## of their draws to infeasibility and are reported as NA, so start it at 20.
# \donttest{
sel <- dea_subsample(fit, m_grid = seq(20, 50, by = 5), B = 200, B_select = 50,
                     seed = 1, progress = FALSE)
summary(sel)
#> --- Subsampling intervals (m out of n) ---
#> model: radial, vrs, output orientation
#> n = 80   m = 35  (minimum volatility)   kappa = 0.5
#> B = 200   B_select = 50   4.66 sec
#> 
#> m chosen from: 20 25 30 35 40 45 50
#> 
#> mean interval width: 0.09638   mean correction: 0.02741
#> usable replications: median 200 of 200, fewest 77
#> 
#> first rows
#>    dmu    eff bias_corr  lower  upper
#> 1    1 1.1063    1.1475 1.1063 1.2216
#> 2    2 1.3125    1.3296 1.3125 1.3709
#> 3    3 2.3802    2.4299 2.3802 2.5733
#> 4    4 1.0000    1.0120 1.0000 1.0679
#> 5    5 1.1344    1.1705 1.1344 1.2233
#> 6    6 1.5809    1.6973 1.5809 1.9651
#> 7    7 2.4307    2.4695 2.4307 2.5861
#> 8    8 1.2805    1.2985 1.2805 1.3438
#> 9    9 1.0801    1.0995 1.0801 1.1352
#> 10  10 1.2486    1.2943 1.2486 1.3999
#> 
#> the m selection, as a path over the grid
#>    m mean_lower mean_upper volatility eligible chosen
#> 1 20     1.3375     1.4496     0.0174    FALSE  FALSE
#> 2 25     1.3370     1.4656     0.0192    FALSE  FALSE
#> 3 30     1.3369     1.4334     0.0193    FALSE  FALSE
#> 4 35     1.3367     1.4278     0.0217     TRUE   TRUE
#> 5 40     1.3366     1.4180     0.0217    FALSE  FALSE
#> 6 45     1.3366     1.4174     0.0121    FALSE  FALSE
#> 7 50     1.3366     1.4021     0.0107    FALSE  FALSE
#> 
#> A flat stretch is where the asymptotics have bitten; the rule takes
#> the middle of the flattest one. Only candidates with a full window are
#> eligible -- a clipped window has fewer neighbours and so a smaller
#> standard deviation for no reason to do with stability. Inspect the path
#> rather than trusting the choice.
# }
```
