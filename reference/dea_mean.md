# Inference about mean efficiency

A bias-corrected estimate of the mean efficiency of the population a
sample was drawn from, with a confidence interval and, given `mu`, a
test that the mean equals it. The method is that of Kneip, Simar and
Wilson (2015).

The interval most often reported, the mean of the DEA scores plus or
minus 1.96 standard errors, is wrong here at any sample size once there
are more than two or three inputs and outputs, because the scores' bias
does not average out.

## Usage

``` r
dea_mean(object, mu = NULL, alpha = 0.05, splits = 20L,
         centre = c("full", "subset"), seed = NULL, ncores = 1L)

# S3 method for class 'dea_mean'
print(x, digits = 4, ...)
```

## Arguments

- object:

  A fit from
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md) with
  `rts = "vrs"` or `"crs"`, in either orientation, scored against its
  own sample.

- mu:

  The mean score under the null hypothesis, on the fit's own scale:
  \\\theta\\ for an input-oriented fit, \\\phi \ge 1\\ for an
  output-oriented one. `NULL` gives an interval and no test.

- alpha:

  One minus the confidence level.

- splits:

  Number of random half-sample splits the bias estimate is averaged
  over. One is the 2015 paper's own choice; more remove noise that
  depends only on the draw.

- centre:

  Matters only when \\n\_\kappa \< n\\, which is \\p + q \ge 4\\ under
  `"vrs"` and \\p + q \ge 5\\ under `"crs"`. `"full"` centres the
  interval on all \\n\\ scores, `"subset"` on \\n\_\kappa\\ of them
  drawn at random. See Details.

- seed:

  Seed for the random splits; the caller's random number stream is
  restored afterwards.

- ncores:

  Number of forked processes for the splits. The draws for a given
  `seed` depend on whether it is 1.

- x:

  A `dea_mean` object.

- digits:

  Decimal places to print.

- ...:

  Ignored.

## Value

An object of class `"dea_mean"`: `estimate` (the bias-corrected mean),
`mean_eff` (the plain mean of the scores), `bias` and `bias_splits` (the
average bias estimate and the one from each split), `se`, `ci`, `mu`,
`statistic` and `p_value` (`NA` without `mu`), `sigma` (the standard
deviation of the scores, divisor \\n\\), `kappa`, `n_kappa`, `centre`,
`splits`, `alpha`, the fit and its dimensions.

## Details

Write \\\kappa = 2/(p+q+1)\\ under `"vrs"` and \\2/(p+q)\\ under
`"crs"`. A DEA score's bias is about \\C n^{-\kappa}\\, and so is that
of the mean of \\n\\ of them, while the mean's standard error is
\\\sigma n^{-1/2}\\.

**Bias.** The sample is split at random into halves, each half is scored
against itself, and the two means are averaged to \\\bar\mu\_{n/2}\\.
The bias estimate is \\B = (\bar\mu\_{n/2} - \bar\mu_n)/(2^\kappa -
1)\\, averaged over `splits` splits.

**Standard error.** It is \\\sigma/\sqrt{n\_\kappa}\\, with \\n\_\kappa
= \min(n, \lfloor n^{2\kappa} \rfloor)\\. For \\\kappa \< 1/2\\ the
interval is therefore wider than \\n\\ DMUs would suggest, and it has to
be: what the correction leaves of the bias shrinks more slowly than
\\n^{-1/2}\\.

**Centre.** With \\n\_\kappa \< n\\, `"subset"` has the nominal coverage
in the limit but depends on which DMUs are drawn. `"full"` has the same
width about a better estimate, so in the limit it covers *more* often
than nominal and its test rejects a true null less often. A rejection
under `"full"` is then the stronger evidence.

**Odd n.** The second half has one DMU more than the first.

**Not covered.** `"nirs"` and `"ndrs"` have no theorem. `"fdh"` has one,
but the paper's own coverage of a nominal 95% interval is 47% at \\p = q
= 1\\, \\n = 100\\, and lower in more dimensions, so it is refused.
Comparing two groups' means, or two technologies, needs the 2016 paper's
further splitting and is not offered: do not subtract two `dea_mean()`
results from one frontier.

## Size at ordinary sample sizes

The paper's guarantees are limits, and at ordinary sample sizes the test
can reject a true null too often. The table gives the percentage of
samples in which a 5% test rejects the true mean, for half-normal
inefficiency with mean 0.3 on smooth frontiers (1000 samples at \\n =
100\\, 500 at \\n = 400\\, 10 splits; simulation error about 0.7 and 1.0
points at a true 5%). “naive” is the mean plus or minus 1.96
\\\sigma/\sqrt n\\ with no correction.

|  |  |  |  |  |  |  |  |  |
|----|----|----|----|----|----|----|----|----|
| `rts` | orientation | \\p, q\\ | naive, 100 | full, 100 | subset, 100 | naive, 400 | full, 400 | subset, 400 |
| vrs | in | 1, 1 | 23.3 | 8.7 | 8.7 | 14.4 | 7.8 | 7.8 |
| vrs | in | 2, 1 | 70.4 | 18.9 | 18.9 | 57.2 | 15.8 | 15.8 |
| vrs | in | 2, 2 | 100.0 | 4.1 | 11.7 | 100.0 | 4.8 | 12.6 |
| vrs | in | 3, 2 | 100.0 | 2.1 | 10.2 | 100.0 | 0.6 | 12.8 |
| vrs | out | 1, 1 | 21.9 | 10.9 | 10.9 | 12.0 | 7.8 | 7.8 |
| vrs | out | 2, 1 | 60.4 | 15.1 | 15.1 | 44.0 | 15.0 | 15.0 |
| vrs | out | 2, 2 | 98.5 | 5.8 | 14.4 | 99.6 | 1.0 | 9.4 |
| vrs | out | 3, 2 | 99.8 | 4.2 | 14.2 | 100.0 | 0.0 | 8.4 |
| crs | in | 1, 1 | 4.5 | 5.7 | 5.7 | 4.2 | 4.6 | 4.6 |
| crs | in | 2, 1 | 23.1 | 9.4 | 9.4 | 12.6 | 6.8 | 6.8 |
| crs | in | 2, 2 | 89.6 | 12.5 | 12.5 | 87.6 | 10.4 | 10.4 |
| crs | in | 3, 2 | 100.0 | 1.9 | 9.3 | 100.0 | 0.6 | 6.4 |
| crs | out | 1, 1 | 6.8 | 6.0 | 6.0 | 5.2 | 4.6 | 4.6 |
| crs | out | 2, 1 | 21.0 | 9.6 | 9.6 | 13.4 | 7.8 | 7.8 |
| crs | out | 2, 2 | 76.1 | 13.3 | 13.3 | 70.4 | 8.6 | 8.6 |
| crs | out | 3, 2 | 95.7 | 4.4 | 11.3 | 98.0 | 0.4 | 7.4 |

Read it in three parts.

- **The uncorrected interval is unusable** beyond two dimensions.

- **Where \\n\_\kappa = n\\** (\\p + q \le 3\\ under `"vrs"`, \\\le 4\\
  under `"crs"`) the test over-rejects, worst at the largest \\p + q\\
  in that range: 15 to 19% under `"vrs"` with \\p + q = 3\\, and little
  better at \\n = 400\\. A p-value near 0.05 is not evidence there. The
  paper reports the same: 82% coverage of a 95% interval at \\p = 2, q =
  1, n = 100\\.

- **In more dimensions** `"full"` kept its size in every design tried,
  and is conservative at \\n = 400\\. `"subset"` rejected 5 to 14% of
  the time.

With exponential inefficiency the pattern is the same and mostly milder;
output oriented, \\\phi\\ then has such a heavy tail that even the true
scores reject 8 to 11% of the time at \\n = 100\\. The script and every
number are in `tools/d3_size.R` and `tools/d3_size_results.csv` in the
package's development repository.

## References

Kneip, A., Simar, L. and Wilson, P. W. (2015). When bias kills the
variance: central limit theorems for DEA and FDH efficiency scores.
*Econometric Theory* 31, 394–422.
[doi:10.1017/S0266466614000413](https://doi.org/10.1017/S0266466614000413)

Kneip, A., Simar, L. and Wilson, P. W. (2016). Testing hypotheses in
nonparametric models of production. *Journal of Business & Economic
Statistics* 34, 435–456.
[doi:10.1080/07350015.2015.1049747](https://doi.org/10.1080/07350015.2015.1049747)

Simar, L. and Wilson, P. W. (2020). Technical, allocative and overall
efficiency: estimation and inference. *European Journal of Operational
Research* 282, 1164–1176.
[doi:10.1016/j.ejor.2019.10.011](https://doi.org/10.1016/j.ejor.2019.10.011)

## See also

[`dea_boot`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md)
and
[`dea_subsample`](https://davidhbernstein.github.io/DEA/reference/dea_subsample.md)
for intervals on individual scores,
[`dea_rts_test`](https://davidhbernstein.github.io/DEA/reference/dea_rts_test.md)
for a test of returns to scale,
[`dea_rate`](https://davidhbernstein.github.io/DEA/reference/dea_sim.md)
for \\\kappa\\.

## Examples

``` r
## One input and one output under constant returns. The population mean of
## theta is 1/1.3 = 0.769.
d <- dea_sim(100, p = 1, q = 1, seed = 1)
fit <- dea(d$x, d$y, rts = "crs")
dea_mean(fit, mu = 1 / 1.3, seed = 1)
#> --- Mean efficiency (Kneip, Simar and Wilson 2015) ---
#> technology:  CRS, input orientation
#> DMUs: 100   inputs: 1   outputs: 1
#> 
#> mean of the DEA scores:   0.7683
#> estimated bias:           0.0025   (20 half-sample splits)
#> bias-corrected mean:      0.7658
#> standard error:           0.0174   (sigma / sqrt(100))
#> 95% interval:             [0.7317, 0.7999]
#> 
#> H0: mean = 0.7692308   z = -0.1973   p = 0.844

## The interval that ignores the bias, beside the one that does not, with
## three inputs and outputs under variable returns.
d <- dea_sim(100, p = 2, q = 1, returns = 0.8, seed = 2)
fit <- dea(d$x, d$y, orientation = "out")
m <- dea_mean(fit, seed = 1)
rbind(
  naive = m$mean_eff + c(-1.96, 1.96) * m$sigma / sqrt(m$n),
  corrected = m$ci
)
#>              lower    upper
#> naive     1.326486 1.564163
#> corrected 1.429196 1.666868
1 / 0.7 # the population mean of phi
#> [1] 1.428571
```
