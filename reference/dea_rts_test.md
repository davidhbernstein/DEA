# Nonparametric test of returns to scale

Test whether the technology as a whole may be taken to be
constant-returns (or non-increasing-returns) against the
variable-returns alternative, by the \\m\\ out of \\n\\ subsampling of
Simar and Wilson (2011), the default, or the bootstrap of Simar and
Wilson (2002). Where
[`dea_rts`](https://davidhbernstein.github.io/DEA/reference/dea_rts.md)
classifies each DMU with no standard error attached, this attaches a
p-value to a statement about the sample.

## Usage

``` r
dea_rts_test(x, y, data = NULL, h0 = c("crs", "nirs", "ndrs"),
             orientation = c("out", "in"),
             method = c("subsample", "bootstrap"), B = 2000, alpha = 0.05,
             bw = c("silverman", "nrd0", "ucv", "sj"),
             m = NULL, m_grid = NULL, B_select = 200L, window = 3L,
             seed = NULL, ncores = 1L, progress = interactive(),
             scaling = TRUE)

# S3 method for class 'dea_rts_test'
print(x, ...)
# S3 method for class 'dea_rts_test'
summary(object, ...)
# S3 method for class 'dea_rts_test'
plot(x, ...)
```

## Arguments

- x, y, data:

  Inputs and outputs, in any of the forms accepted by
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md). For
  the `print` method, an object of class `"dea_rts_test"`.

- h0:

  The technology under the null: `"crs"`, `"nirs"` or `"ndrs"`. The
  alternative is always `"vrs"`. Benchmarking's spellings `"drs"` and
  `"irs"` are accepted, as elsewhere in this package.

- orientation:

  `"out"`, the default, or `"in"`. This differs from
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md), whose
  default is `"in"`, because the input-oriented test rejects a true null
  when inputs are bounded away from zero: read **What this test cannot
  be asked** below before choosing `"in"`. The default was `"in"` until
  1.2.0.

- method:

  How the null distribution is obtained: `"subsample"`, the \\m\\ out of
  \\n\\ subsampling of Simar and Wilson (2011), the default; or
  `"bootstrap"`, the smoothed bootstrap of Simar and Wilson (2002). The
  default was the bootstrap until 1.0.3, and changed because the
  bootstrap's `mean_of_ratios` rejects a true null far too often in more
  dimensions: see **Size in more dimensions**. Below \\n = 8\\
  subsampling cannot choose \\m\\, so pass `m` or use the bootstrap.

- B:

  Bootstrap replications, or subsamples under `method = "subsample"`.
  The p-value's resolution is \\1/(B+1)\\, so a small `B` is not merely
  imprecise, it is a floor on how small a p-value can be reported; `B`
  below 200 warns.

- alpha:

  Nominal level, used for `reject` and, under the bootstrap, for the
  simultaneous level applied to the per-DMU tests.

- bw:

  Bandwidth for the kernel that smooths the resampled efficiencies, as
  in
  [`dea_boot`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md),
  or a single positive number. Bootstrap only.

- m:

  Subsample size, \\3 \le m \< n\\. `NULL` chooses it by minimum
  volatility over `m_grid`. Subsampling only.

- m_grid, B_select, window:

  The candidate sizes, the subsamples drawn at each, and the half-width
  of the volatility window, as in
  [`dea_subsample`](https://davidhbernstein.github.io/DEA/reference/dea_subsample.md).
  Used only when `m` is `NULL`.

- seed:

  Integer seed. Set and restored, so the caller's random stream is left
  as it was found.

- ncores:

  Replications to run in parallel, as in
  [`dea_boot`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md).

- progress:

  Print a replication counter.

- scaling:

  As in [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md).
  The statistic is units invariant either way; this only conditions the
  programs.

- object:

  An object of class `"dea_rts_test"`. For `plot`, `x` is.

- ...:

  For `plot`, passed to
  [`hist()`](https://rdrr.io/r/graphics/hist.html); otherwise ignored.

## Value

An object of class `"dea_rts_test"`, a list whose components include

- statistic:

  The two observed statistics, `ratio_of_means` and `mean_of_ratios`,
  both in \\(0, 1\]\\.

- p_value, reject:

  One-sided lower-tail p-values for each, and whether each rejects at
  `alpha`.

- table:

  One row per DMU: the two scores, the per-DMU `scale_eff`, its p-value,
  whether the DMU is scale-efficient at the simultaneous level, and
  `reachable` (see below).

- boot:

  The `B` by 2 matrix of statistics from the null distribution.

- boot_ratio:

  The `n` by `B` matrix of per-DMU ratios.

- alpha_individual:

  The Sidak level \\1 - (1-\alpha)^{1/n}\\.

- method:

  Which null distribution was used.

- kappa, m, tau, boot_tau:

  Subsampling only: the rate, the subsample size, the observed
  \\n^\kappa(1-S_n)\\ and the `B` by 2 matrix of
  \\m^\kappa(1-S^\*\_m)\\.

- m_grid, critical_path, volatility:

  Subsampling with `m` chosen: the candidates, the \\1-\alpha\\ quantile
  of `boot_tau` at each, and the volatility the choice minimised.

- m_end:

  Whether the chosen `m` is the `"smallest"` or the `"largest"` size the
  rule could choose, or `"inside"`. `NA` when `m` was supplied and under
  the bootstrap. [`print()`](https://rdrr.io/r/base/print.html) adds a
  caution at either end; see **Size in more dimensions**.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the null
distribution of each statistic with the observed value and the critical
value marked: the statistic itself under the bootstrap, which rejects in
the lower tail, and \\m^\kappa(1-S^\*\_m)\\ under subsampling, which
rejects in the upper. It returns the replications, the observed values
and the critical values invisibly.

## Details

Under the null the restricted technology is the true one, so the
restricted and the unrestricted estimator are consistent for the same
distance and their ratio tends to 1. Under the alternative the
restricted technology is strictly larger than the truth, the restricted
scores are strictly worse, and the ratio tends to something below 1. So
**the test is one-sided and rejects for small values**. Two aggregations
of the per-DMU ratio are reported, both from Simar and Wilson (2002,
section 4): the ratio of the two means, and the mean of the per-DMU
ratios. They are different numbers and need not move together — the
first weights a DMU by its own level and the second does not.

**The scale the statistic is written on.** Scores enter on this
package's common \\(0, 1\]\\ scale — \\\theta\\ input-oriented,
\\1/\phi\\ output-oriented, which is what `efficiency(fit, "score")`
returns. That makes the statistic lie in \\(0, 1\]\\ and the test
left-tailed in both orientations, and makes `mean_of_ratios` exactly the
mean of
[`dea_rts`](https://davidhbernstein.github.io/DEA/reference/dea_rts.md)'s
`scale_eff` column.

It also settles something the two packages on CRAN with this test settle
differently. Output-oriented, `npsf::nptestrts` aggregates on the
\\\phi\\ scale while this package and `rDEA::rts.test` aggregate on the
\\1/\phi\\ scale. On the 40-DMU design used for the recorded reference
values:

|                |                     |          |          |
|----------------|---------------------|----------|----------|
|                | this package / rDEA | npsf     | 1 / npsf |
| ratio of means | 0.858356            | 1.221348 | 0.818767 |
| mean of ratios | 0.862094            | 1.244737 | 0.803382 |

The third column is not the first. A mean does not commute with a
reciprocal, so neither aggregate transfers between the scales — and that
is true of the mean of ratios as much as of the ratio of means, even
though the *per-DMU* ratios are exact reciprocals of each other. Both
are legitimate statistics for the same hypothesis. Input-oriented the
question does not arise and all three packages agree to 1e-13.

**The null distribution** comes from the smoothed homogeneous bootstrap
of
[`dea_boot`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md),
driven by the *restricted* scores rather than the variable-returns ones:
resampling and smoothing \\\\s, 2-s\\\\ and moving each DMU so that its
distance to the estimated restricted frontier is the resampled value
gives a pseudo-sample whose own frontier satisfies the null by
construction. Both technologies are then fitted to that pseudo-sample
and the statistic recomputed. Two details of that are choices rather
than consequences:

- the *technology* is the pseudo-sample and the points *evaluated*
  against it are the original observations, as in
  [`dea_boot`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md)
  and as in both reference packages. One thing this buys: in each
  orientation the untouched half of the data guarantees feasibility, so
  no replication can be infeasible.

- one pseudo-sample per *replication*, shared by all \\n\\ evaluated
  DMUs. The statistic is an average over DMUs, so averaging instead over
  \\n\\ independent pseudo-samples would shrink its spread and leave the
  null distribution too narrow. `npsf::nptestrts` draws a fresh
  pseudo-sample inside its DMU loop; `rDEA::rts.test` draws one per
  replication, as here.

The p-value is \\(\mbox{count}+1)/(B+1)\\ rather than
\\\mbox{count}/B\\, the standard Monte Carlo correction for the observed
statistic being itself a draw under the null. It is therefore never
exactly zero, which is the honest report for a quantity whose resolution
is \\1/(B+1)\\.

**Per-DMU tests come free** — each replication already yields the whole
vector of pseudo-ratios — and are \\n\\ simultaneous tests, so
`scale_efficient` is read at the Sidak level \\1-(1-\alpha)^{1/n}\\
rather than at `alpha`. With `h0 = "nirs"` the per-DMU test applied to
the scale-inefficient DMUs is what distinguishes decreasing from
increasing returns.

## How well it works, measured

`dea_sim(returns = 1)` draws a cone, so H0 is exactly true and the size
of the test can be measured rather than assumed. Rejection rate at a
nominal 5%, output oriented, `B = 400`, 200 replications (100 at \\n =
150\\):

|                |           |            |             |             |
|----------------|-----------|------------|-------------|-------------|
|                | n=60, r=1 | n=150, r=1 | n=60, r=0.8 | n=60, r=0.6 |
| ratio of means | 0.025     | 0.000      | 0.020       | 0.155       |
| mean of ratios | 0.050     | 0.010      | 0.185       | 0.780       |
| `rDEA`         | 0.025     | 0.000      | 0.035       | 0.175       |
| `npsf`         | 0.315     | 0.240      | 0.680       | 0.990       |

Three things to take from it.

**On this design `mean_of_ratios` is the more powerful statistic**,
0.780 against 0.155 at \\r = 0.6\\ with a paired \\t\\ of \\-18.2\\, at
a size no worse. **But in more dimensions its bootstrap version rejects
a true null far too often** — see **Size in more dimensions** below — so
read this as a statement about \\p = 2\\, \\q = 1\\, not as a general
recommendation.

**The size is conservative, not nominal, and the power is low.** At \\r
= 0.8\\ the ratio of means rejects 2.0% of the time, below its own size;
at \\r = 0.6\\ — an elasticity of scale of 0.6, which is not subtle —
15.5%. `rDEA::rts.test` sits at 3.5% and 17.5% on the same datasets, so
this is the 2002 procedure and not this implementation of it. Do not
read a failure to reject as evidence for constant returns at these
sample sizes.

**`npsf::nptestrts`'s columns are not comparable.** It rejects a true
null 31.5% of the time, because it draws a fresh pseudo-sample inside
its DMU loop, so its apparently higher power is the same miscalibration
seen from the other side.

## Subsampling

Simar and Wilson (2011) show that the full-sample bootstrap is not
consistent for tests of this kind, and propose \\m\\ out of \\n\\
subsampling instead. `method = "subsample"` implements it. Draw \\m \<
n\\ DMUs without replacement, fit *both* technologies to the subsample
alone, and compute the statistic \\S^\*\_m\\ from it. Then compare
\$\$\tau_n = n^\kappa (1 - S_n) \quad\mbox{with}\quad \tau^\*\_m =
m^\kappa (1 - S^\*\_m),\$\$ rejecting for large \\\tau_n\\. Three things
about that are choices:

- **No recentring.**
  [`dea_subsample`](https://davidhbernstein.github.io/DEA/reference/dea_subsample.md)
  centres on the full-sample estimate because it is approximating the
  distribution of an error around an unknown value. A test knows the
  null value: under H0 the statistic tends to 1. Under H1, \\S_n\\ and
  \\S^\*\_m\\ tend to the same \\c \< 1\\, so \\\tau_n\\ outgrows
  \\\tau^\*\_m\\. That growth is the power, and centring on \\S_n\\
  would subtract it.

- **\\\kappa\\ is the variable-returns rate**, \\2/(p+q+1)\\, whatever
  `h0` is, as in Simar and Wilson (2011). Kneip, Simar and Wilson (2016)
  later proved that under constant returns the variable-returns
  estimator attains the faster \\2/(p+q)\\, so under `h0 = "crs"` the
  scaling used here is slower than the asymptotic one, which makes the
  test conservative.

- **\\m\\ is chosen by minimum volatility of the critical value**, the
  \\1-\alpha\\ quantile of \\\tau^\*\_m\\, using the same rule and the
  same full-window restriction as
  [`dea_subsample`](https://davidhbernstein.github.io/DEA/reference/dea_subsample.md).
  The path is returned in `critical_path`, so the choice can be
  inspected rather than trusted.

There are **no per-DMU tests** under subsampling. A given DMU appears in
only \\m/n\\ of the subsamples, so its own statistic would rest on a
fraction of `B`. Those columns come back `NA` rather than being computed
from whichever draws happened to include the DMU.

**What it buys, measured.** Same design as above, both methods on the
same datasets in every replication, 200 replications, `B = 400`:

|                           |           |       |       |            |       |       |
|---------------------------|-----------|-------|-------|------------|-------|-------|
|                           | n=60, r=1 | r=0.8 | r=0.6 | n=200, r=1 | r=0.8 | r=0.6 |
| bootstrap, ratio of means | 0.020     | 0.020 | 0.155 | 0.005      | 0.440 | 0.990 |
| bootstrap, mean of ratios | 0.035     | 0.195 | 0.755 | 0.035      | 0.985 | 1.000 |
| subsample, ratio of means | 0.025     | 0.265 | 0.745 | 0.000      | 0.885 | 1.000 |
| subsample, mean of ratios | 0.020     | 0.275 | 0.760 | 0.000      | 0.925 | 1.000 |

The \\r = 1\\ columns are size; the rest are power. Subsampling
**repairs the ratio of means**: paired gains of 0.245, 0.590 and 0.445
(\\t\\ = 8.0, 16.6, 12.6). After the repair the two statistics behave
alike, so the ratio of means' weakness under the bootstrap was in the
null distribution, not in the statistic. **For the mean of ratios it is
not an improvement**: +0.080 at \\n = 60, r = 0.8\\ (\\t = 2.6\\),
nothing at \\r = 0.6\\, and \\-0.060\\ at \\n = 200, r = 0.8\\ (\\t =
-3.3\\). It is also more conservative: no rejections at all under a true
cone at \\n = 200\\, against 3.5% for the bootstrap's mean of ratios.

On this design, then, the bootstrap's mean of ratios is the best column.
In more dimensions it is not — see **Size in more dimensions** — and
there subsampling is the method whose size holds, which is why it is the
default. At \\p = 2\\, \\q = 1\\ with a few hundred DMUs,
`method = "bootstrap"` and its mean of ratios is the more powerful
choice and its size holds. The chosen \\m\\ sits low in its grid (median
18–29 at \\n = 200\\), the same tendency
[`dea_subsample`](https://davidhbernstein.github.io/DEA/reference/dea_subsample.md)
shows.

**Why it is conservative: the rate, not \\m\\.** Fixing \\m\\ across the
whole grid at \\n = 200\\ (same datasets, 200 replications) gives a size
of 0.010 at \\m = 18\\ and 0.000 from \\m = 29\\ to 117. Power against
\\r = 0.8\\ falls steadily as \\m\\ grows: 0.955, 0.945, 0.895, 0.845,
0.695. So the small \\m\\ the rule picks is the best choice on both
counts. What makes the test conservative is \\\kappa\\. On
`dea_sim(returns = 1)` at \\n\\ from 50 to 1600, \\1 - S_n\\ falls at
\\n^{-0.594}\\ (95% interval \\-0.621\\ to \\-0.566\\), faster than the
\\n^{-0.5}\\ assumed here. Had the test used 0.594, its size at \\m =
29\\ would have been about 0.045 and its power about 0.990. That is a
recomputation from the same draws, rejecting when \\\tau_n\\ exceeds the
95% quantile, which differs from the p-value rule by up to 0.01. It is
**not** used, because it was measured on one design (\\p = 2\\, \\q =
1\\, Cobb-Douglas, output oriented). Estimating the rate from the data
instead would remove the power, since under H1 the statistic stops
shrinking and the estimated rate goes to zero.

Nor is the gap a constant that could be corrected for. The same
measurement over nine designs, 100 replications each, \\n\\ from 50 to
1600:

|                     |           |          |                    |
|---------------------|-----------|----------|--------------------|
| design              | rate used | measured | 95% interval       |
| \\p = 1, q = 1\\    | -0.667    | -0.759   | \[-0.789, -0.728\] |
| \\p = 2, q = 1\\    | -0.500    | -0.594   | \[-0.613, -0.574\] |
| \\p = 3, q = 1\\    | -0.400    | -0.476   | \[-0.490, -0.460\] |
| \\p = 2, q = 2\\    | -0.400    | -0.397   | \[-0.412, -0.382\] |
| \\p = 3, q = 2\\    | -0.333    | -0.303   | \[-0.315, -0.289\] |
| CES, \\\rho = -10\\ | -0.500    | -0.587   | \[-0.607, -0.567\] |
| 2 facets            | -0.500    | -0.617   | \[-0.635, -0.596\] |
| 4 facets, \\p = 3\\ | -0.400    | -0.455   | \[-0.471, -0.439\] |
| half-normal \\u\\   | -0.500    | -0.552   | \[-0.569, -0.535\] |

With one output the statistic falls faster than the rate used in every
design. With two it matches it at \\p = 2\\ and falls slower at \\p =
3\\. The inefficiency distribution matters too. Every measured rate is
slower than the asymptotic \\-2/(p+q)\\, which is therefore no better a
choice at these sample sizes.

## Size in more dimensions

**The bootstrap's `mean_of_ratios` over-rejects a true null, badly, as
the dimension grows.** Rejection rate under a true cone, output
oriented, \\n = 200\\, `B = 400`, 200 replications, nominal 5%:

|                           |          |          |          |
|---------------------------|----------|----------|----------|
|                           | p=2, q=1 | p=2, q=2 | p=3, q=2 |
| bootstrap, ratio of means | 0.005    | 0.000    | 0.005    |
| bootstrap, mean of ratios | 0.020    | 0.090    | 0.245    |
| subsample, ratio of means | 0.005    | 0.050    | 0.045    |
| subsample, mean of ratios | 0.005    | 0.040    | 0.035    |

Monte Carlo standard errors are 0.030 at most. This is the 2002
procedure and not this implementation of it: `rDEA::rts.test` rejects
25.0% of the time on the same 200 datasets at \\p = 3, q = 2\\
(`pvalue48`), a paired difference of \\-0.005\\ (se 0.015), and the two
packages agree on the observed statistic to 6e-8.

**Subsampling needs a moderate sample for this.** A second study on
fresh samples from the same designs, `B = 400`, nominal 5%, 1000
replications at \\n = 100\\ and \\n = 200\\ and 200 at \\n = 400\\:

|                           |     |          |          |          |
|---------------------------|-----|----------|----------|----------|
|                           | n   | p=2, q=1 | p=2, q=2 | p=3, q=2 |
| subsample, ratio of means | 100 | 0.015    | 0.100    | 0.091    |
|                           | 200 | 0.002    | 0.040    | 0.059    |
|                           | 400 |          |          | 0.040    |
| subsample, mean of ratios | 100 | 0.008    | 0.085    | 0.074    |
|                           | 200 | 0.001    | 0.029    | 0.045    |
|                           | 400 |          |          | 0.020    |

With two outputs it over-rejects at \\n = 100\\, significantly in all
four cells, and not at 200 or 400. The bootstrap's mean of ratios stays
at 0.207, 0.207 and 0.210 at \\p = 3, q = 2\\, so more data does not
repair it.

**The size depends on the \\m\\ the rule picks.** The same samples,
split by whether it stopped at the smallest or the largest size it could
choose; each range covers both statistics and \\n = 100\\ and 200:

|                            |                |             |               |
|----------------------------|----------------|-------------|---------------|
|                            | smallest \\m\\ | in between  | largest \\m\\ |
| \\p=2, q=1\\               | 0.004–0.009    | 0.000–0.017 | 0.000–0.015   |
| \\q=2\\, \\p=2\\ and \\3\\ | 0.119–0.314    | 0.030–0.110 | 0.008–0.038   |

The rule stopped at the smallest size in 8 to 28% of samples and at the
largest in 11 to 41%. [`print()`](https://rdrr.io/r/base/print.html)
therefore adds a caution when it stops at either end. With two or more
outputs, a rejection at the smallest \\m\\ is weak evidence, and so is a
non-rejection at the largest. Refit with other values of `m` and see
whether the verdict holds.

So: **subsampling is the only method with useful power whose size held
at \\n = 200\\ and above**, though it is conservative when \\q = 1\\.
With two or more outputs and about 100 DMUs, read a p-value near 0.05
with caution. The bootstrap's ratio of means never over-rejects but has
little power. The bootstrap's mean of ratios is the most powerful at \\p
= 2\\, \\q = 1\\ and cannot be trusted beyond it. With more than one
output, or \\p + q \> 3\\, use subsampling — which is why it is the
default.

## What this test cannot be asked

**On a bounded input support the input-oriented version of this test is
not valid, and no bootstrap repairs it.** The variable-returns program
cannot put \\\sum_i \lambda_i x\_{ij}\\ below \\\min_i x\_{ij}\\,
because a convex combination of the sample's \\j\\th input is at least
its smallest value. So a DMU whose restricted projection needs \\\theta
x\_{oj} \< \min_i x\_{ij}\\ in any input \\j\\ has \\\theta\_{VRS} \>
\theta\_{CRS}\\ for a reason that has nothing to do with returns to
scale, and no sample size removes it. This is the same identification
problem that
[`dea_sim`](https://davidhbernstein.github.io/DEA/reference/dea_sim.md)'s
`x_range` argument exists for, reaching a test instead of a convergence
rate.

Measured on `dea_sim(returns = 1)`, where the technology *is* a cone and
the null is exactly true, so a consistent statistic must approach 1:

|                        |       |       |       |       |
|------------------------|-------|-------|-------|-------|
| n                      | 80    | 200   | 800   | 3200  |
| input, ratio of means  | 0.887 | 0.903 | 0.894 | 0.898 |
| output, ratio of means | 0.970 | 0.985 | 0.991 | 0.997 |

The input-oriented statistic does not converge, so the input-oriented
test rejects a true null with probability tending to one. Splitting the
same designs on exactly the condition above separates a consistent
statistic from a constant: at \\p = 1\\ the reachable DMUs give 0.982,
0.991, 0.9991, 0.9995 while the 34% that are not reachable give 0.755,
0.751, 0.771, 0.776.

So `reachable` is computed per DMU — the output-oriented mirror is
\\\phi y\_{oj} \> \max_i y\_{ij}\\ — reported by `print`, and warned
about past a quarter of the sample. The benign case is not "none
flagged" but "a share that *shrinks* with n": output-oriented on the
same cone that share runs 0.188, 0.020, 0.050 where input-oriented it
holds at 0.362, 0.340, 0.338. Neither `npsf::nptestrts` nor
`rDEA::rts.test` reports anything of the kind, and both will run the
input-oriented test on such a design without comment.

The subsampling version shares this limitation: it changes the null
distribution, not the statistic, and the statistic is what fails to
converge.

**Tests this package does not implement.** Kneip, Simar and Wilson
(2016) test returns to scale differently: they split the sample in two,
estimate the mean score under each technology on a different half, and
compare the bias-corrected means against the normal limits of Kneip,
Simar and Wilson (2015). Because the halves are independent, the test
does not need a bootstrap of the frontier. Kneip, Simar and Wilson
(2026) extend this with conical FDH estimators. Neither is available
here; `dea_rts_test()` offers the bootstrap of Simar and Wilson (2002)
and the subsampling version above.

## References

Simar, L. and Wilson, P. W. (1998). Sensitivity analysis of efficiency
scores: how to bootstrap in nonparametric frontier models. *Management
Science* 44, 49–61.

Simar, L. and Wilson, P. W. (2002). Non-parametric tests of returns to
scale. *European Journal of Operational Research* 139, 115–132.

Simar, L. and Wilson, P. W. (2011). Inference by the \\m\\ out of \\n\\
bootstrap in nonparametric frontier models. *Journal of Productivity
Analysis* 36, 33–53.

Kneip, A., Simar, L. and Wilson, P. W. (2015). When bias kills the
variance: central limit theorems for DEA and FDH efficiency scores.
*Econometric Theory* 31, 394–422.
[doi:10.1017/S0266466614000413](https://doi.org/10.1017/S0266466614000413)

Kneip, A., Simar, L. and Wilson, P. W. (2016). Testing hypotheses in
nonparametric models of production. *Journal of Business & Economic
Statistics* 34, 435–456.
[doi:10.1080/07350015.2015.1049747](https://doi.org/10.1080/07350015.2015.1049747)

Kneip, A., Simar, L. and Wilson, P. W. (2026). Conical FDH estimators
for testing returns to scale and making inference about changes in
productivity. *Econometric Reviews* 45, 482–517.
[doi:10.1080/07474938.2025.2584132](https://doi.org/10.1080/07474938.2025.2584132)

## See also

[`dea_rts`](https://davidhbernstein.github.io/DEA/reference/dea_rts.md)
for the per-DMU classification and scale efficiency,
[`dea_boot`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md)
for the resampling scheme this builds on,
[`dea_subsample`](https://davidhbernstein.github.io/DEA/reference/dea_subsample.md)
for the subsampling machinery.

## Examples

``` r
sim <- dea_sim(80, p = 2, q = 1, returns = 0.6, seed = 2)
## Output oriented: see 'What this test cannot be asked' above. Subsampling,
## the default, picks m by minimum volatility; r$m is the one it chose.
## B_select is cut from its default of 200 only to keep the example quick.
r <- dea_rts_test(sim$x, sim$y, orientation = "out", B = 299, B_select = 25,
                  seed = 1, progress = FALSE)
r
#> --- Simar-Wilson test of returns to scale ---
#> H0: the technology is CRS    H1: VRS    (output orientation)
#> null distribution: m out of n subsampling   m = 23 (minimum volatility)   kappa = 0.5
#> B = 299   n = 80   1.48 sec
#> 
#> statistic lies in (0, 1]; the test rejects for SMALL values
#>                statistic p_value reject
#> ratio_of_means  0.946923    0.02   TRUE
#> mean_of_ratios  0.947481    0.02   TRUE
#> 
#> reject at alpha = 0.05;  p-value resolution 1/(B+1) = 0.00333
#> 
#> per-DMU tests: not available under subsampling (see ?dea_rts_test)
#> H0 projection unreachable inside the sample's support: 13 of 80 (see ?dea_rts_test)
head(r$table)
#>   dmu      crs      vrs scale_eff p_value scale_efficient reachable
#> 1   1 1.199002 1.165026 0.9716637      NA              NA      TRUE
#> 2   2 1.082498 1.000000 0.9237891      NA              NA     FALSE
#> 3   3 1.142180 1.000000 0.8755187      NA              NA      TRUE
#> 4   4 1.084070 1.042095 0.9612799      NA              NA      TRUE
#> 5   5 1.939143 1.900602 0.9801248      NA              NA      TRUE
#> 6   6 1.123612 1.000000 0.8899866      NA              NA     FALSE
# \donttest{
## The 2002 bootstrap: the same statistic, a different null distribution, and
## per-DMU tests, which subsampling cannot give.
b <- dea_rts_test(sim$x, sim$y, orientation = "out", method = "bootstrap",
                  B = 299, seed = 1, progress = FALSE)
head(b$table)
#>   dmu      crs      vrs scale_eff    p_value scale_efficient reachable
#> 1   1 1.199002 1.165026 0.9716637 0.30333333            TRUE      TRUE
#> 2   2 1.082498 1.000000 0.9237891 0.01000000            TRUE     FALSE
#> 3   3 1.142180 1.000000 0.8755187 0.32333333            TRUE      TRUE
#> 4   4 1.084070 1.042095 0.9612799 0.19333333            TRUE      TRUE
#> 5   5 1.939143 1.900602 0.9801248 0.14000000            TRUE      TRUE
#> 6   6 1.123612 1.000000 0.8899866 0.03666667            TRUE     FALSE
# }
```
