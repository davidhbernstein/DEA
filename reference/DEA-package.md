# Data Envelopment Analysis

Nonparametric efficiency measurement by data envelopment analysis.
Provides radial (Charnes-Cooper-Rhodes and Banker-Charnes-Cooper)
technical efficiency under constant, variable, non-increasing and
non-decreasing returns to scale and free disposal, the slacks-based
measure of Tone (2001), the additive model of Charnes and others (1985),
the directional distance function of Chambers, Chung and Fare (1996) and
the multiplicative model, all through one interface and one result
object. Efficiency estimates are accompanied by peers, slacks,
returns-to-scale classification, scale efficiency and the optimal
multipliers, which can be restricted by assurance regions and cone
ratios. Non-discretionary and categorical variables, undesirable outputs
under weak disposability, and panel data with the Malmquist productivity
index and window analysis are supported. Because a single observation
can move the frontier, an efficiency ladder reports how much of a score
rests on any one peer. For inference, bias-corrected estimates and
confidence intervals come from the smoothed homogeneous bootstrap of
Simar and Wilson (1998) or from m out of n subsampling (Simar and
Wilson, 2011), which also supplies a test of constant returns to scale
for the sample as a whole, and the two-stage regression of Simar and
Wilson (2007) relates efficiency to environmental variables. Where
prices are known, cost, revenue and Nerlovian profit efficiency separate
the technical component from the allocative one; where they are not,
cross-efficiency with the secondary goals of Doyle and Green (1994)
ranks units that a self-appraisal leaves tied. A simulator with
closed-form true efficiencies lets every estimator be checked against
the truth. This is a new implementation that replaces version 0.1-2 of
'DEA' (Diaz-Martinez and Fernandez-Menendez, 2008), which had been
archived on CRAN; no code is shared with it.

## Details

Technical efficiency – five estimators, one interface and one result
object:

- [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md):

  radial Debreu-Farrell efficiency under constant, variable,
  non-increasing or non-decreasing returns, or free disposal, in either
  orientation, with second-stage slacks and super-efficiency.

- [`dea_sbm`](https://davidhbernstein.github.io/DEA/reference/dea_sbm.md):

  the slacks-based measure of Tone (2001).

- [`dea_ddf`](https://davidhbernstein.github.io/DEA/reference/dea_ddf.md):

  the directional distance function of Chambers, Chung and Fare (1996),
  which handles zero and negative data.

- [`dea_hyperbolic`](https://davidhbernstein.github.io/DEA/reference/dea_hyperbolic.md):

  the hyperbolic graph measure of Fare, Grosskopf and Lovell (1985),
  inputs and outputs scaled together, under constant returns.

- [`dea_add`](https://davidhbernstein.github.io/DEA/reference/dea_add.md):

  the additive model of Charnes et al. (1985), unweighted or as the
  Range Adjusted Measure.

- [`dea_rts`](https://davidhbernstein.github.io/DEA/reference/dea_rts.md):

  scale efficiency and the returns-to-scale classification.

- [`dea_categorical`](https://davidhbernstein.github.io/DEA/reference/dea_categorical.md),
  [`dea_nd`](https://davidhbernstein.github.io/DEA/reference/dea_nd.md):

  environments the DMU did not choose: an ordered category becomes a
  nested reference set, and a fixed input stops being something theta
  contracts.

- [`dea_mult`](https://davidhbernstein.github.io/DEA/reference/dea_mult.md):

  the multiplicative, or piecewise Cobb-Douglas, model – a log-linear
  envelope and a geometric peer target rather than a linear one and an
  arithmetic target. No other package on CRAN has it.

- [`dea_weak`](https://davidhbernstein.github.io/DEA/reference/dea_weak.md):

  the weak-disposability technology, where a bad output can be reduced
  only by scaling the activity back – the one route of the three that
  encodes null-jointness.

- [`dea_congestion`](https://davidhbernstein.github.io/DEA/reference/dea_congestion.md):

  input congestion: how much output is lost because an input cannot be
  left idle, from two output scores with and without that input held at
  the DMU's own level.

- [`dea_undesirable`](https://davidhbernstein.github.io/DEA/reference/dea_undesirable.md):

  efficiency when some outputs are bad, by the Seiford-Zhu
  transformation or by treating them as inputs – with the models the
  first of those is not valid for refused rather than served.

- [`dea_merge`](https://davidhbernstein.github.io/DEA/reference/dea_merge.md):

  hypothetical mergers scored against the existing technology, with the
  gain split into learning, harmony and size effects (Bogetoft and
  Wang).

Over time, on a long-format panel:

- [`dea_panel`](https://davidhbernstein.github.io/DEA/reference/dea_malmquist.md):

  one row per DMU per period, with the period order taken from the data
  rather than guessed.

- [`dea_malmquist`](https://davidhbernstein.github.io/DEA/reference/dea_malmquist.md):

  the Malmquist productivity index of Fare, Grosskopf, Norris and Zhang
  (1994), split into efficiency change and technical change, and
  efficiency change into pure and scale parts.

- [`dea_window`](https://davidhbernstein.github.io/DEA/reference/dea_window.md):

  window analysis: a rolling block of periods pooled into one
  technology, which is what a panel too short to discriminate period by
  period needs.

Because one observation can move a frontier, and the estimator has no
residual to say so:

- [`dea_ladder`](https://davidhbernstein.github.io/DEA/reference/dea_ladder.md):

  the efficiency ladder – drop the peer a score leans on hardest,
  re-score, repeat.

- [`summary()`](https://rdrr.io/r/base/summary.html) on a fit:

  names the efficient DMUs that envelop no one: units nothing in the
  sample is comparable to.

- [`dea_outlier`](https://davidhbernstein.github.io/DEA/reference/dea_outlier.md):

  Wilson's (1993) statistic: the single DMUs and groups whose removal
  takes the largest share of the data's volume, found before any
  frontier is fitted.

- [`dea_facets`](https://davidhbernstein.github.io/DEA/reference/dea_facets.md):

  which efficient DMUs are corners of the frontier, and the efficient
  faces and facets they span.

- [`dea_orderm`](https://davidhbernstein.github.io/DEA/reference/dea_orderm.md),
  [`dea_orderalpha`](https://davidhbernstein.github.io/DEA/reference/dea_orderm.md):

  partial frontiers that one extreme unit cannot drag, with the units
  beyond them as outlier candidates.

When prices are known, efficiency splits into a technical part and a
part that is about buying the wrong mix at those prices:

- [`dea_cost`](https://davidhbernstein.github.io/DEA/reference/dea_cost.md),
  [`dea_revenue`](https://davidhbernstein.github.io/DEA/reference/dea_cost.md):

  cost and revenue efficiency, each factoring exactly into technical
  times allocative.

- [`dea_profit`](https://davidhbernstein.github.io/DEA/reference/dea_cost.md):

  Nerlovian profit inefficiency, which adds rather than multiplies and
  ties back to the directional distance function.

When they are not, and the efficient set is too large to rank:

- [`dea_cross`](https://davidhbernstein.github.io/DEA/reference/dea_cross.md):

  cross-efficiency – peer appraisal rather than self-appraisal – with
  the Doyle-Green secondary goals, which bracket an answer that is
  otherwise not reproducible across solvers.

- [`multipliers`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md):

  the optimal weights themselves, from the multiplier form of any radial
  fit.

- [`dea_wr`](https://davidhbernstein.github.io/DEA/reference/dea_wr.md),
  [`dea_cone`](https://davidhbernstein.github.io/DEA/reference/dea_wr.md):

  weight restrictions, assurance regions and the cone-ratio model, for
  when the freedom to choose any prices at all is the problem.

and, because a DEA score is an estimate and not a measurement,

- [`dea_boot`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md):

  bias correction and confidence intervals by the smoothed homogeneous
  bootstrap of Simar and Wilson (1998).

- [`dea_subsample`](https://davidhbernstein.github.io/DEA/reference/dea_subsample.md):

  the m out of n bootstrap, for when the full-sample one is not known to
  be consistent – and for free disposal, which
  [`dea_boot()`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md)
  refuses.

- [`dea_reg`](https://davidhbernstein.github.io/DEA/reference/dea_reg.md):

  the two-stage regression of Simar and Wilson (2007), for when
  efficiency is to be explained by covariates – the place applied DEA
  most often goes wrong.

- [`dea_rts_test`](https://davidhbernstein.github.io/DEA/reference/dea_rts_test.md):

  the test of constant returns for the sample as a whole, by the
  bootstrap of Simar and Wilson (2002), where
  [`dea_rts()`](https://davidhbernstein.github.io/DEA/reference/dea_rts.md)
  only classifies.

- [`dea_rate`](https://davidhbernstein.github.io/DEA/reference/dea_sim.md):

  the rate at which any of this can converge, which depends on the
  number of inputs and outputs and is never root-\\n\\.

- [`dea_sim`](https://davidhbernstein.github.io/DEA/reference/dea_sim.md):

  a technology whose efficiency is known in closed form, for checking an
  estimator against a truth rather than against another implementation.

The DESCRIPTION file: This package was not yet installed at build
time.  
Index: This package was not yet installed at build time.  

## Author

David Bernstein \[aut, cre\] (ORCID:
\<https://orcid.org/0000-0002-2267-5741\>), Zuleyka Diaz-Martinez
\[aut\], Jose Fernandez-Menendez \[aut\]

## See also

<https://www.davidharrybernstein.com/software>

<https://github.com/davidhbernstein/DEA>

## Examples

``` r
sim <- dea_sim(100, p = 2, q = 1, seed = 1)

fit <- dea(sim$x, sim$y, rts = "vrs", orientation = "in")
summary(fit)
#> --- Data envelopment analysis ---
#> model:       radial (Debreu-Farrell)
#> technology:  VRS, input orientation
#> DMUs: 100   inputs: 2   outputs: 1   (0.011 sec)
#> 
#> theta (input-oriented, 1 = on the frontier)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.6299  0.8129  0.8951  0.8789  0.9608  1.0000 
#> 
#> efficient DMUs: 12 of 100
#> 
#> efficiency by DMU (first 10 of 100)
#>    dmu    eff    slack sum_lambda
#> 1    1 0.8329 0.000000          1
#> 2    2 0.8369 0.122870          1
#> 3    3 0.8435 0.286389          1
#> 4    4 1.0000 0.000000          1
#> 5    5 0.9813 0.000000          1
#> 6    6 0.8350 0.320543          1
#> 7    7 0.8970 0.276470          1
#> 8    8 0.8913 0.000000          1
#> 9    9 1.0000 0.000000          1
#> 10  10 1.0000 0.000000          1
#> 
#> most frequently referenced peers (other DMUs benchmarked against each;
#> all of them in peers(fit, count = TRUE))
#> 16 47 92 51  4 
#> 65 34 32 27 14 
#> 
#> Peer sets are not unique when the linear program has multiple
#> optima, which is common. Treat them as one valid benchmark set,
#> not as the benchmark set.

dea_sbm(sim$x, sim$y, rts = "vrs")
#> --- Data envelopment analysis ---
#> model:       slacks-based measure (Tone 2001)
#> technology:  VRS, non-oriented
#> DMUs: 100   inputs: 2   outputs: 1   (0.011 sec)
#> 
#> rho (1 = Pareto-Koopmans efficient)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.3803  0.6726  0.8086  0.7926  0.9448  1.0000 
#> 
#> efficient DMUs: 12 of 100
dea_ddf(sim$x, sim$y, direction = "both", rts = "vrs")
#> --- Data envelopment analysis ---
#> model:       directional distance (Chambers-Chung-Fare 1996)
#> technology:  VRS, direction "both"
#> DMUs: 100   inputs: 2   outputs: 1   (0.009 sec)
#> 
#> beta (INEFFICIENCY: 0 = on the frontier, larger is worse)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.0000  0.0204  0.0721  0.0916  0.1458  0.3188 
#> 
#> efficient DMUs: 12 of 100
dea_rts(sim$x, sim$y)
#> --- Returns to scale (input orientation) ---
#> DMUs: 100   inputs: 2   outputs: 1
#> 
#> classification
#> 
#> irs crs drs 
#>  84   5  11 
#> 
#> scale efficiency
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.4554  0.8131  0.9790  0.8945  0.9944  1.0000 
#> 
#> at most productive scale size (SE = 1): 5 of 100

## Productivity over time.
later <- dea_sim(100, p = 2, q = 1, seed = 2)
dea_malmquist(rbind(sim$x, later$x * 0.95), rbind(sim$y, later$y * 1.08),
              id = rep(1:100, 2), period = rep(1:2, each = 100))
#> --- Malmquist productivity index (input oriented, rts = crs) ---
#> DMUs: 100   periods: 2   period pairs: 1
#> period order: 1 < 2
#> 
#> geometric mean by period pair (> 1 is growth)
#>        malmquist  effch techch purech scalech
#> 1 -> 2    1.0644 0.9368 1.1362 1.0087  0.9288

## With prices: on the frontier, but at the wrong point on it?
dea_cost(sim$x, sim$y, w = c(1.2, 0.8), rts = "crs")
#> --- Cost efficiency ---
#> technology:  CRS
#> DMUs: 100   inputs: 2   outputs: 1   (0.013 sec)
#> 
#> cost efficiency (1 = best)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.3399  0.6560  0.7972  0.7670  0.8992  1.0000 
#> 
#>   = technical  x  allocative
#>              Min. 1st Qu. Median   Mean 3rd Qu. Max.
#> technical  0.4182  0.6695 0.8100 0.7890  0.9211    1
#> allocative 0.8127  0.9570 0.9822 0.9713  0.9961    1
#> 
#> fully cost efficient: 1 of 100  (5 are technically efficient, of which 4 use the wrong mix for their prices)

## Without prices: ranking the units that all scored 1.
dea_cross(sim$x, sim$y, secondary = "benevolent")
#> --- Cross-efficiency ---
#> technology:  CRS, input oriented
#> secondary goal: benevolent
#> DMUs: 100   raters: 100   (0.015 sec)
#> 
#> cross-efficiency (mean appraisal by every rater)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.3556  0.6310  0.7775  0.7539  0.8814  0.9701 
#> 
#> own DEA score, for comparison
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.4182  0.6695  0.8100  0.7890  0.9211  1.0000 
#> 
#> DMUs scoring 1 on their own weights: 5 of 100;  ties in the cross ranking: 0
```
