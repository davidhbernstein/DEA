# Bias correction and confidence intervals by the Simar-Wilson bootstrap

The smoothed bootstrap of Simar and Wilson for a radial DEA fit:
bias-corrected efficiency estimates and confidence intervals. The
default is their homogeneous bootstrap (1998);
`method = "heterogeneous"` is their general bootstrap (2000), which lets
the distribution of inefficiency vary with the input-output mix.

## Usage

``` r
dea_boot(object, B = 2000, alpha = 0.05,
         bw = c("silverman", "nrd0", "ucv", "sj"),
         seed = NULL, ncores = 1L, progress = interactive(),
         method = c("homogeneous", "heterogeneous"))

# S3 method for class 'dea_boot'
print(x, ...)
# S3 method for class 'dea_boot'
summary(object, ...)
# S3 method for class 'dea_boot'
plot(x, sort = TRUE, ...)
```

## Arguments

- object:

  A fit from
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md),
  scored against its own sample (no `xref`), not a super-efficiency or
  free-disposal-hull fit. Fits from
  [`dea_nd`](https://davidhbernstein.github.io/DEA/reference/dea_nd.md),
  [`dea_wr`](https://davidhbernstein.github.io/DEA/reference/dea_wr.md)
  and
  [`dea_categorical`](https://davidhbernstein.github.io/DEA/reference/dea_categorical.md)
  are refused: this procedure would re-solve them without their
  restrictions. For the `print` method, an object of class `"dea_boot"`.

- B:

  Bootstrap replications. 2000 is the usual recommendation; each one
  costs a full DEA sweep. The run is not quite `B` times the cost of the
  fit, because the original fit and the reference technology are
  computed once and do not scale with `B`: measured, that fixed part is
  about half the cost of a `B = 200` run, so ten times the replications
  costs about five times the time rather than ten.

- alpha:

  One minus the nominal coverage of the interval.

- bw:

  Bandwidth for the kernel smoothing, as a rule name or a positive
  number. `"silverman"` is the robust normal-reference rule Simar and
  Wilson use, applied to the reflected sample; the others are
  [`bw.nrd0`](https://rdrr.io/r/stats/bandwidth.html),
  [`bw.ucv`](https://rdrr.io/r/stats/bandwidth.html) and
  [`bw.SJ`](https://rdrr.io/r/stats/bandwidth.html). For
  `method = "heterogeneous"` a rule name gives the multivariate normal
  reference rule of Simar and Wilson (2000, eq. 4.15) and a number is
  used as \\h\\ directly; see the section on that method.

- seed:

  Integer seed. The caller's random-number stream is restored
  afterwards.

- ncores:

  Replications run in parallel through
  [`parallel::mclapply`](https://rdrr.io/r/parallel/mclapply.html) when
  this exceeds 1. Not available on Windows; a request there runs
  serially with a message. A parallel run is reproducible for a given
  `seed` and `ncores`, but does not give the same draws as a serial one.

- progress:

  Print a counter while running serially.

- method:

  `"homogeneous"` (the default, Simar and Wilson 1998) or
  `"heterogeneous"` (Simar and Wilson 2000). The default is unchanged
  from earlier versions, and so are its results for a given `seed`.

- x:

  An object of class `"dea_boot"`.

- sort:

  For `plot`, order the DMUs by their bias-corrected estimate. `FALSE`
  keeps the data order.

- ...:

  Ignored.

## Value

An object of class `"dea_boot"`. Its `table` component is a data frame
with one row per DMU and columns `dmu`, `eff`, `bias`, `se`,
`bias_corrected`, `ci_lower`, `ci_upper` and `correct_worthwhile`. The
full `n` by `B` matrix of bootstrap scores is returned as `boot`, and
the bandwidth actually used as `bw`. Also returned: `method`; `redraws`,
the number of draws the heterogeneous bootstrap discarded and redrew (0
for the homogeneous one); and `n_missing`, for each DMU the number of
replications in which it lay outside the pseudo-technology and so has no
score. Its statistics use the remaining replications; a DMU with none
has `NA`. `dea_boot()` warns when any DMU has no score, or scores from
fewer than half of the replications.

## Details

**Why it is needed.** The DEA frontier is spanned by the observed DMUs,
so it lies inside the true one: every efficiency score is biased toward
1, and the bias is not small. A DEA score reported on its own is a point
estimate of unknown accuracy from an estimator with a known, one-signed
bias. This is the largest gap between how DEA is used in practice and
what is known about it.

**Smoothing and reflection.** Resampling the estimated efficiencies
directly is inconsistent: it puts an atom of probability on each
observed score, in particular a large one on 1, so the pseudo-frontier
is a fixed set of points rather than a draw from a density. Smoothing
with a Gaussian kernel fixes that but would leak probability past the
boundary at 1, exactly where the mass is. The remedy is reflection:
smooth the \\2n\\-point set \\\\\hat\theta_i\\ \cup \\2 -
\hat\theta_i\\\\, which is symmetric about 1 by construction, then fold
draws back across it.

**Whether to use the correction.** `bias_corrected` is \\2\hat\theta -
\mathrm{mean}(\hat\theta^\*)\\. Simar and Wilson warn against applying
it unconditionally: it removes a bias but adds the variance of the
estimate of that bias, and is a net loss unless the bias is large
relative to the bootstrap standard error. Their rule of thumb — correct
only when \\\|bias\|/se \> 1/\sqrt{3}\\ — is evaluated per DMU and
reported as `correct_worthwhile`, rather than being applied silently.

**Intervals.** The interval is the percentile interval for
\\\hat\theta - \theta\\, inverted, and so is centred near
`bias_corrected` rather than near `eff`.

## The algorithm, step by step

Each step of Algorithm \#1 of Simar and Wilson (1998), and what this
function does for it. Stated explicitly because the details are where
bootstrap procedures for frontier models differ from one another, and
two implementations that describe themselves the same way can be doing
different things.

1.  *Fit.* \\\hat\theta_i\\ for \\i = 1, \dots, n\\ comes from the
    supplied
    [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md)
    object; it is not recomputed here. The fit must be scored against
    its own sample, because the procedure resamples the same units that
    span the technology.

2.  *Reflect.* Form the \\2n\\-point set \\\\\hat\theta_i\\ \cup \\2 -
    \hat\theta_i\\\\. This is exact in either orientation: \\\theta \in
    (0, 1\]\\ and \\\phi \in \[1, \infty)\\ both have their boundary at
    1.

3.  *Bandwidth.* \\h\\ is computed on the reflected set of \\2n\\
    points, not on the \\n\\ original scores. The default `"silverman"`
    is the robust normal-reference rule \\0.9 \min(s,
    IQR/1.349)(2n)^{-1/5}\\. The alternatives are offered because the
    choice is genuinely open — the reflected density is bimodal enough
    that a normal reference oversmooths it — and a positive number may
    be given directly.

4.  *Resample and smooth.* Draw \\\beta_i^\*\\ with replacement from the
    reflected set and set \\\tilde\theta_i^\* = \bar\beta^\* +
    (\beta_i^\* + h\varepsilon_i - \bar\beta^\*)/\sqrt{1 +
    h^2/s^2\_{refl}}\\, with \\\varepsilon_i\\ standard normal. The
    denominator is the variance correction: adding \\h\varepsilon\\
    inflates the variance by \\h^2\\, and without rescaling the
    pseudo-sample is overdispersed.

5.  *Fold.* Map draws back across the boundary — \\\theta^\* = 2 -
    \tilde\theta^\*\\ where \\\tilde\theta^\* \> 1\\ for an input
    orientation, and the mirror for an output orientation. The smoothed
    density is symmetric about 1 by construction, so folding is measure
    preserving and no mass crosses the boundary. In input orientation a
    smoothed draw at or above 2 (or at or below 0) would fold to
    \\\theta^\* \le 0\\, which is not an efficiency; such a draw is
    redrawn, so \\\theta^\*\\ comes from the smoothed density restricted
    to \\(0, 1\]\\. (Version 1.1.0 clamped it to \\10^{-12}\\, which
    could give an observed DMU a score near \\10^{12}\\ in that
    replication. A replication with no such draw gives the same scores
    as before.)

6.  *Build the pseudo-sample.* Move each DMU along its own orientation
    so that its efficiency *relative to the estimated frontier* becomes
    \\\theta^\*\_i\\ instead of \\\hat\theta_i\\: \\x^\*\_i = x_i
    \hat\theta_i / \theta^\*\_i\\ for an input orientation, \\y^\*\_i =
    y_i \hat\theta_i / \theta^\*\_i\\ for an output one.

7.  *Re-estimate.* The **technology** is the pseudo-sample; the points
    **evaluated** against it are the original observations. Scoring the
    pseudo-points against themselves would simply reproduce
    \\\hat\theta\\.

8.  *Read off.* Over `B` replications: \\bias =
    \mathrm{mean}(\hat\theta^\*) - \hat\theta\\, \\se =
    \mathrm{sd}(\hat\theta^\*)\\, and `bias_corrected` \\= \hat\theta -
    bias = 2\hat\theta - \mathrm{mean}(\hat\theta^\*)\\. The interval is
    the percentile interval on \\\hat\theta^\* - \hat\theta\\ inverted,
    i.e. \\2\hat\theta - q\_{1-\alpha/2}\\ to \\2\hat\theta -
    q\_{\alpha/2}\\, which is an interval for \\\theta\\ rather than for
    \\\hat\theta\\.

Bootstrap scores routinely cross 1 — \\\theta^\*\\ above it, \\\phi^\*\\
below — because the pseudo-technology is a shrunken copy of the
estimated one and an original observation need not lie inside it. That
tail *is* the interval, and it is not clamped.

## The heterogeneous bootstrap

`method = "heterogeneous"` follows the algorithm of Simar and Wilson
(2000), section 4.2 (steps \[1\]-\[11\] of their discussion paper
version). It is written here for an input orientation; output
orientation is the mirror image (output angles, input levels, \\\phi\\),
built by that symmetry, which the paper does not write out.

1.  *Coordinates.* Each DMU is written \\(y, \eta, \delta)\\: its
    outputs, the \\p - 1\\ polar angles of its inputs, \\\eta_j =
    \arctan(x\_{j+1} / x_1)\\, and \\\delta = 1 / \hat\theta \ge 1\\.
    The first input must therefore be positive for every DMU.

2.  *Kernel.* The rows are stacked with their reflections \\(y, \eta,
    2 - \delta)\\. \\\Sigma_1\\ is Campbell's (1980) robust M-estimate
    of the covariance of the rows, as the paper recommends, and
    \\\Sigma_2 = D \Sigma_1 D\\ with \\D = \mathrm{diag}(1, \dots, 1,
    -1)\\. The robust estimate matters: \\\delta\\ is heavy-tailed, and
    with the sample covariance the noise added to it swamps the data.

3.  *Draw.* Resample \\n\\ of the \\2n\\ rows, add \\h \varepsilon\\
    with \\\varepsilon \sim N(0, \Sigma_1)\\ or \\N(0, \Sigma_2)\\ as
    the row is original or reflected, shrink about the draw's mean by
    \\(1 + h^2)^{-1/2}\\, and fold \\\delta^\* \< 1\\ back to \\2 -
    \delta^\*\\.

4.  *Place.* The input vector \\(1, \tan\eta^\*)\\ is scored at output
    \\y^\*\\ against the *original* sample, which puts it on the
    estimated frontier (eq. 4.16), and multiplied by \\\delta^\*\\ (eq.
    4.17). A draw with a negative level, an angle outside \\\[0,
    \pi/2)\\, or no frontier point at its level (an output beyond what
    the sample can produce, under variable returns) is redrawn; the
    count is returned as `redraws`. The paper deletes out-of-support
    draws instead; redrawing keeps \\n\\ pseudo-DMUs.

5.  *Re-estimate and read off* exactly as in steps 7 and 8 above. Under
    variable returns an observed DMU can lie outside a pseudo-technology
    and then has no score in that replication, as in the paper's own
    example; `n_missing` counts these. The pseudo-DMUs are smoothed
    draws, so the edges of the sample are not reproduced:

    - input orientation: a DMU whose outputs are above every
      pseudo-DMU's is outside. Each DMU with the largest value of some
      output always is, in every replication;

    - output orientation: a DMU whose inputs no convex combination of
      the pseudo-DMUs' inputs can match is outside. Each DMU with the
      smallest value of some input always is, and with \\p \> 1\\
      usually others at the low-input end of the frontier as well. On
      `dea_sim(40, p = 2, q = 1)`, seeds 1 to 4, two to four DMUs had no
      score in any replication and so have `NA` intervals, and 10 to 14
      more lost some replications.

    Under constant returns no DMU is ever outside. Where a DMU's
    interval matters and it is `NA`, the homogeneous bootstrap, which
    keeps every pseudo-DMU's mix and moves it only radially, scores
    every DMU.

**Bandwidth.** The default \\h = (4/(p+q+2))^{1/(p+q+4)}
n^{-1/(p+q+4)}\\ is the paper's normal reference rule. The paper itself
prefers a weighted least-squares cross-validation (its appendix), which
is not implemented; a number passed as `bw` is used as \\h\\.

**Coverage.** On a variable-returns design with two inputs and one
output, 300 paired replications, nominal 0.95, the intervals covered:

|                    |             |               |                        |
|--------------------|-------------|---------------|------------------------|
| design, n          | homogeneous | heterogeneous | heterogeneous, \\h/4\\ |
| mix-dependent, 50  | 0.806       | 0.711         | 0.819                  |
| constant, 50       | 0.852       | 0.749         | 0.831                  |
| mix-dependent, 200 | 0.834       | 0.774         | 0.847                  |
| constant, 200      | 0.899       | 0.802         | 0.860                  |

Inefficiency is \\\theta = e^{-u}\\ with \\u\\ exponential. In the
mix-dependent design the mean of \\u\\ rises from 0.03 to 0.53 across
the input mix; in the constant design it is fixed at their average. At
the default bandwidth the heterogeneous intervals are wider and cover
less than the homogeneous ones in every design: the pseudo-samples are
over-smoothed and the bias is overstated. At a quarter of it (the bottom
of the range the paper's cross-validation searches, not tuned on these
designs) the heterogeneous bootstrap covers best on the mix-dependent
design and gives up a little where inefficiency does not depend on the
mix. The bandwidth decides whether this method helps; pass a number as
`bw` to set it. The script is `tools/c1_coverage.R` in the package's
development repository.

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

## What is assumed, and when it fails

**Individual scores, not mean efficiency.** Both bootstraps give bias
corrections and intervals for each DMU's score. Neither is inference
about *mean* efficiency. Under variable returns the bias of a mean of
DEA scores shrinks like \\n^{-2/(p+q+1)}\\ while its standard error
shrinks like \\n^{-1/2}\\, so from \\p + q = 3\\ the bias is not
negligible and beyond it dominates: an interval for the mean built from
the scores' sample variance does not cover at its nominal rate however
large \\n\\ is. Kneip, Simar and Wilson (2015) give central limit
theorems for means with a generalised-jackknife bias correction, which
[`dea_mean`](https://davidhbernstein.github.io/DEA/reference/dea_mean.md)
computes. Kneip, Simar and Wilson (2016) give the tests built on them
(comparing mean efficiency across groups, convexity, returns to scale),
using sample splitting. This package does not implement those.

**Homogeneity.** This is the *homogeneous* bootstrap: it assumes the
distribution of inefficiency does not depend on the input-output mix, so
that one common density of \\\theta\\ may be resampled for every DMU.
Where inefficiency varies systematically with the inputs — large units
systematically closer to the frontier than small ones, say — the
assumption fails and the procedure is not consistent. The remedy is the
heterogeneous bootstrap of Simar and Wilson (2000), which conditions the
resampled density on \\(x, y)\\: `method = "heterogeneous"`, described
above, with its measured coverage.

**Checking homogeneity is harder than it looks.** The obvious check is
to regress the estimated scores on the inputs and outputs and read off
an F test. Do not: it rejects homogeneity on data that satisfy it,
essentially always. Across 200 samples from
[`dea_sim`](https://davidhbernstein.github.io/DEA/reference/dea_sim.md),
which draws inefficiency independently of \\x\\ by construction, that
test rejected at the nominal 10, 5 and 1 per cent levels in 100 per cent
of samples. The reason is that the estimator manufactures the
association being looked for — the scores are not independent of one
another, they are all measured against one frontier estimated from the
whole sample, and the DEA bias is larger in sparse regions of the input
space than in dense ones. On the samples above the correlation between
\\x\\ and the *true* \\\theta\\ is \\+0.04\\ and the correlation between
\\x\\ and the *estimated* \\\hat\theta\\ is \\-0.36\\. This is the same
dependence that invalidates conventional standard errors in two-stage
DEA regression (Simar and Wilson, 2007).

Replacing the F distribution with a null simulated from the fitted
homogeneous model removes that objection but does not produce a usable
test either; the measurement is in `horserace/homogeneity_experiment.R`
of the package's development repository. So the assumption is documented
here rather than tested, and a user who suspects it fails should treat
the intervals with corresponding caution rather than look for a
diagnostic in this package.

**Convexity.** The resampling scheme is built for the convex DEA
estimator. Under `rts = "fdh"` the relevant procedure is the subsampling
bootstrap of Jeong and Simar (2006), not this one, and `dea_boot`
refuses a free-disposal-hull fit rather than returning something
inapplicable.

**Super-efficiency.** Refused. The Andersen-Petersen score is not an
estimator of a distance to the true frontier, so there is no bias to
correct.

**Boundary DMUs.** The sampling distribution of a DMU estimated as
efficient is one-sided, and intervals are hardest exactly there.
Coverage should be judged separately for frontier and interior units
rather than averaged; the harness in `horserace/` of the package's
development repository reports the split for that reason, and the split
is where this implementation's calibration actually lies. On a
variable-returns design with two inputs and one output, 300 replications
at `B = 200`, these intervals cover 0.887 of the frontier units and
0.593 of the interior ones at n = 50, and 0.829 against 0.723 at n =
200, against a nominal 0.95. The frontier coverage is the best of the
four implementations raced; the interior coverage is not. Read a single
averaged coverage number for this or any other implementation with that
in mind.

**More inputs and outputs.** Interior coverage falls fast with the
dimension. At n = 200, output-oriented variable returns, it was 0.891
with two inputs and one output, 0.713 with two and two, and 0.501 with
three and two, against a nominal 0.95 (100 replications each).
[`dea_subsample`](https://davidhbernstein.github.io/DEA/reference/dea_subsample.md)
covered 0.943 / 0.912 / 0.850 on the same fits; see its section "In more
dimensions". With more than one output, or p + q above 3, prefer it for
interior DMUs.

**Choosing `B`.** 2000 is the usual recommendation. Interval endpoints
are sample quantiles, so a small `B` interpolates the tails from few
order statistics, and going from 200 to 2000 is worth about +0.008 in
coverage here – real, measured over 300 replications on paired data, and
small next to how far every implementation of this procedure sits below
nominal. Cost is affine rather than linear in `B`: the original fit and
the reference technology are computed once, and on the measured design
they account for about half of a `B = 200` run, so raising `B` tenfold
costs about five times the time.

## References

Simar, L. and Wilson, P. W. (1998). Sensitivity analysis of efficiency
scores: how to bootstrap in nonparametric frontier models. *Management
Science* 44, 49–61.

Simar, L. and Wilson, P. W. (2000). A general methodology for
bootstrapping in nonparametric frontier models. *Journal of Applied
Statistics* 27, 779–802.

Simar, L. and Wilson, P. W. (2007). Estimation and inference in
two-stage, semi-parametric models of production processes. *Journal of
Econometrics* 136, 31–64.

Simar, L. and Wilson, P. W. (1998). A general methodology for
bootstrapping in nonparametric frontier models. Discussion paper 9811,
Institut de Statistique, Universite catholique de Louvain. (The
working-paper version of the 2000 article, whose equation and step
numbers are cited above.)

Kneip, A., Simar, L. and Wilson, P. W. (2015). When bias kills the
variance: central limit theorems for DEA and FDH efficiency scores.
*Econometric Theory* 31, 394–422.
[doi:10.1017/S0266466614000413](https://doi.org/10.1017/S0266466614000413)

Kneip, A., Simar, L. and Wilson, P. W. (2016). Testing hypotheses in
nonparametric models of production. *Journal of Business & Economic
Statistics* 34, 435–456.
[doi:10.1080/07350015.2015.1049747](https://doi.org/10.1080/07350015.2015.1049747)

Campbell, N. A. (1980). Robust procedures in multivariate analysis I:
robust covariance estimation. *Applied Statistics* 29, 231–237.

Jeong, S.-O. and Simar, L. (2006). Linearly interpolated FDH efficiency
score for nonconvex frontiers. *Journal of Multivariate Analysis* 97,
2141–2161.

## See also

[`dea_subsample`](https://davidhbernstein.github.io/DEA/reference/dea_subsample.md)
for the m out of n alternative, which is what free disposal needs and
what Simar and Wilson (2011) recommend when the full-sample bootstrap's
consistency is in doubt;
[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md),
[`dea_rate`](https://davidhbernstein.github.io/DEA/reference/dea_sim.md)

## Examples

``` r
sim <- dea_sim(40, p = 1, q = 1, seed = 3)
fit <- dea(sim$x, sim$y, rts = "vrs", orientation = "in")

## B is tiny here so the example runs quickly; use 2000 in practice.
b <- dea_boot(fit, B = 50, seed = 1, progress = FALSE)
b
#> --- Simar-Wilson bootstrap (homogeneous, 1998) ---
#> model: radial, vrs, input orientation
#> B = 50   bandwidth = 0.07055 (silverman)   0.09 sec
#> 
#> mean bias: 0.02879   mean se: 0.02022
#> bias correction worthwhile (|bias|/se > 1/sqrt(3)) for 40 of 40 DMUs
#> 
#> first rows
#>    dmu    eff bias_corr  lower  upper
#> 1    1 0.8949    0.8641 0.8240 0.8894
#> 2    2 0.8648    0.8265 0.7565 0.8617
#> 3    3 0.7331    0.7003 0.6591 0.7298
#> 4    4 0.9865    0.9656 0.9437 0.9834
#> 5    5 0.7143    0.7007 0.6836 0.7125
#> 6    6 0.8185    0.8013 0.7829 0.8161
#> 7    7 0.9028    0.8754 0.8237 0.9015
#> 8    8 0.7843    0.7586 0.7129 0.7832
#> 9    9 0.7781    0.7573 0.7386 0.7738
#> 10  10 0.8586    0.8402 0.8080 0.8563
head(b$table)
#>   dmu       eff       bias          se bias_corrected  ci_lower  ci_upper
#> 1   1 0.8948519 0.03078787 0.019085514      0.8640640 0.8240444 0.8894084
#> 2   2 0.8647991 0.03829329 0.031888397      0.8265058 0.7564989 0.8617359
#> 3   3 0.7331207 0.03279721 0.020369624      0.7003235 0.6591203 0.7298448
#> 4   4 0.9864836 0.02087848 0.013550719      0.9656052 0.9436858 0.9834183
#> 5   5 0.7142816 0.01358221 0.008318893      0.7006994 0.6836468 0.7124982
#> 6   6 0.8184950 0.01718272 0.011233641      0.8013122 0.7829175 0.8160782
#>   correct_worthwhile
#> 1               TRUE
#> 2               TRUE
#> 3               TRUE
#> 4               TRUE
#> 5               TRUE
#> 6               TRUE

## The correction moves the estimates toward the truth.
c(raw = mean(fit$eff - sim$theta),
  corrected = mean(b$table$bias_corrected - sim$theta))
#>        raw  corrected 
#> 0.09971746 0.07093202 
```
