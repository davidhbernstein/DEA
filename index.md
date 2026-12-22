# DEA

**Data envelopment analysis in R.** Five nonparametric efficiency
estimators behind one interface and one result object; cost, revenue and
profit efficiency where prices are known, and cross-efficiency where
they are not; and the sampling theory that DEA practice usually leaves
out: bias correction, confidence intervals, and an honest statement of
how fast any of it can converge.

By David H. Bernstein, Zuleyka Díaz-Martínez and José
Fernández-Menéndez. A companion to
[`sfa`](https://github.com/davidhbernstein/sfa), which does the
parametric half of the same problem.

> **On the name.** This `DEA` is a new implementation, on CRAN since
> version 1.0.0 (2026). It replaces an earlier `DEA`, version 0.1-2,
> published in 2008 by Zuleyka Díaz-Martínez and José Fernández-Menéndez
> and later archived on CRAN; both are authors here. It covers the same
> models, but no code is carried over — the 2008 package bundled a GLPK
> simplex in C, this one has no compiled code at all, and the API is
> entirely different. See
> [`NEWS.md`](https://github.com/davidhbernstein/DEA/blob/main/NEWS.md)
> for a table mapping the old function names onto the new arguments.

## Installation

From CRAN:

``` r

install.packages("DEA")
```

The development version, which may be ahead of CRAN, from GitHub:

``` r

# install.packages("remotes")
remotes::install_github("davidhbernstein/DEA")
```

## Quick start

``` r

library(DEA)

## The original DEA application: 70 school sites, 5 inputs, 3 outputs
## (Charnes, Cooper and Rhodes 1981), bundled with the package.
data(charnes1981)
x <- charnes1981[, paste0("x", 1:5)]
y <- charnes1981[, paste0("y", 1:3)]

fit <- dea(x, y, rts = "crs", orientation = "in")
fit
#> --- Data envelopment analysis ---
#> model:       radial (Debreu-Farrell)
#> technology:  CRS, input orientation
#> DMUs: 70   inputs: 5   outputs: 3
#>
#> theta (input-oriented, 1 = on the frontier)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max.
#>  0.7883  0.9002  0.9404  0.9378  1.0000  1.0000
#>
#> efficient DMUs: 19 of 70

head(efficiency(fit))   # theta, in (0, 1]
head(peers(fit))        # who each DMU is benchmarked against
head(slacks(fit))       # what the radial cut leaves behind
dea_rts(x, y)           # scale efficiency and returns to scale
```

`x` and `y` can be matrices, data frames, bare vectors, or — with `data`
— column names or one-sided formulas:

``` r

dea(~ x1 + x2 + x3 + x4 + x5, ~ y1 + y2 + y3,
    data = charnes1981, rts = "crs")
```

For checking an estimator rather than using one,
[`dea_sim()`](https://davidhbernstein.github.io/DEA/reference/dea_sim.md)
draws a technology whose true efficiency is known in closed form:

``` r

sim <- dea_sim(n = 200, p = 2, q = 1, returns = 0.9, seed = 1)
fit <- dea(sim$x, sim$y, rts = "vrs", orientation = "out")
mean(fit$eff - sim$phi)   # the bias, against a truth written down first
plot(fit)
```

## Common tasks

With `x` and `y` as in Quick start, and `fit <- dea(x, y)`:

| task | call |
|----|----|
| technical efficiency, input-oriented, variable returns | `efficiency(dea(x, y, rts = "vrs", orientation = "in"))` (theta in (0, 1\]) |
| output expansion under constant returns | `dea(x, y, rts = "crs", orientation = "out")` (phi \>= 1; phi - 1 is the expansion) |
| scale efficiency and returns to scale per DMU | `dea_rts(x, y)$table` |
| peers, slacks and targets | `peers(fit)`, `slacks(fit)`, `fitted(fit)` |
| rank the efficient DMUs | `dea(x, y, super = TRUE)` or `dea_cross(x, y)` |
| slacks-based measure (non-radial) | `dea_sbm(x, y)` |
| directional distance function | `dea_ddf(x, y, direction = "both")` (beta \>= 0, **0 is efficient**) |
| no convexity | `dea(x, y, rts = "fdh")` |
| optimal weights (multiplier form) | `multipliers(dea(x, y, multipliers = TRUE))`, a matrix with columns `v_x1`, …, `u_y1`, …, `u0` |
| bias-corrected scores and confidence intervals | `dea_boot(fit, B = 2000)` |
| test constant against variable returns | `dea_rts_test(x, y, h0 = "crs")` |
| cost efficiency = technical x allocative | `dea_cost(x, y, w = prices)` |
| second-stage regression on environmental variables | `dea_reg(dea(x, y, orientation = "out", slack = FALSE), z)` (Simar-Wilson 2007, not Tobit) |
| non-discretionary input | `dea_nd(x, y, nd_x = "x5")` |
| bad outputs (pollution, infections) | `dea_undesirable(x, y, bad = b)` |
| weight restrictions | `dea_wr(x, y, wr_ratio("v", 1, 2, lower = 0.5, upper = 2))` |
| robustness to outliers | `dea_orderm(x, y, m = 25)`, `dea_ladder(fit, dmu = 1)`, `peers(fit, count = TRUE)` |
| Malmquist productivity index on a panel | `dea_malmquist(~ x1 + x2, ~ y1 + y2, id = "id", period = "year", data = panel)` |
| window analysis on a short panel | `dea_window(~ x1 + x2, ~ y1 + y2, id = "id", period = "year", data = panel, width = 3)` |

## What is here

| function | what it estimates |
|----|----|
| [`dea()`](https://davidhbernstein.github.io/DEA/reference/dea.md) | radial Debreu–Farrell efficiency: CCR, BCC, non-increasing and non-decreasing returns, and the free disposal hull; either orientation; second-stage slacks; Andersen–Petersen super-efficiency |
| [`dea_sbm()`](https://davidhbernstein.github.io/DEA/reference/dea_sbm.md) | the slacks-based measure of Tone (2001), non-oriented or oriented |
| [`dea_ddf()`](https://davidhbernstein.github.io/DEA/reference/dea_ddf.md) | the directional distance function of Chambers, Chung and Färe (1996), which handles zero and negative data; including the range direction |
| [`dea_add()`](https://davidhbernstein.github.io/DEA/reference/dea_add.md) | the additive model of Charnes et al. (1985), unweighted or as the Range Adjusted Measure |
| [`dea_mult()`](https://davidhbernstein.github.io/DEA/reference/dea_mult.md) | the multiplicative (piecewise Cobb–Douglas) model |
| [`dea_rts()`](https://davidhbernstein.github.io/DEA/reference/dea_rts.md) | scale efficiency and the returns-to-scale classification |
| [`dea_rts_test()`](https://davidhbernstein.github.io/DEA/reference/dea_rts_test.md) | a test of returns to scale for the sample as a whole (Simar and Wilson 2002, 2011) |
| [`dea_cost()`](https://davidhbernstein.github.io/DEA/reference/dea_cost.md), [`dea_revenue()`](https://davidhbernstein.github.io/DEA/reference/dea_cost.md) | cost and revenue efficiency, each factoring exactly into technical × allocative |
| [`dea_profit()`](https://davidhbernstein.github.io/DEA/reference/dea_cost.md) | Nerlovian profit inefficiency, which decomposes by addition rather than multiplication |
| [`dea_cross()`](https://davidhbernstein.github.io/DEA/reference/dea_cross.md) | cross-efficiency, with the Doyle–Green benevolent and aggressive secondary goals |
| [`multipliers()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md) | the optimal weights of the multiplier form of any radial fit, as one matrix: a row per DMU, columns `v_<input>`, `u_<output>` and, where the technology has one, `u0` |
| [`dea_wr()`](https://davidhbernstein.github.io/DEA/reference/dea_wr.md), [`dea_cone()`](https://davidhbernstein.github.io/DEA/reference/dea_wr.md) | weight restrictions: assurance regions ([`wr_bound()`](https://davidhbernstein.github.io/DEA/reference/dea_wr.md), [`wr_ratio()`](https://davidhbernstein.github.io/DEA/reference/dea_wr.md), [`wr_linear()`](https://davidhbernstein.github.io/DEA/reference/dea_wr.md)) and cone ratios |
| [`dea_nd()`](https://davidhbernstein.github.io/DEA/reference/dea_nd.md), [`dea_categorical()`](https://davidhbernstein.github.io/DEA/reference/dea_categorical.md) | non-discretionary and categorical variables |
| [`dea_undesirable()`](https://davidhbernstein.github.io/DEA/reference/dea_undesirable.md), [`dea_weak()`](https://davidhbernstein.github.io/DEA/reference/dea_weak.md) | undesirable outputs, by translation, as inputs, or under weak disposability |
| [`dea_boot()`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md) | bias correction and confidence intervals, by the Simar–Wilson (1998) smoothed homogeneous bootstrap |
| [`dea_subsample()`](https://davidhbernstein.github.io/DEA/reference/dea_subsample.md) | m out of n subsampling intervals (Simar and Wilson 2011) |
| [`dea_reg()`](https://davidhbernstein.github.io/DEA/reference/dea_reg.md) | the two-stage efficiency regression of Simar and Wilson (2007) |
| [`dea_panel()`](https://davidhbernstein.github.io/DEA/reference/dea_malmquist.md), [`dea_malmquist()`](https://davidhbernstein.github.io/DEA/reference/dea_malmquist.md), [`dea_window()`](https://davidhbernstein.github.io/DEA/reference/dea_window.md) | panel data: the Malmquist productivity index and window analysis |
| [`dea_orderm()`](https://davidhbernstein.github.io/DEA/reference/dea_orderm.md), [`dea_orderalpha()`](https://davidhbernstein.github.io/DEA/reference/dea_orderm.md) | order-m and order-alpha partial frontiers, which one extreme unit cannot drag |
| [`dea_ladder()`](https://davidhbernstein.github.io/DEA/reference/dea_ladder.md) | the efficiency ladder: how much of a score rests on any one peer |
| [`dea_sim()`](https://davidhbernstein.github.io/DEA/reference/dea_sim.md) | a technology with a closed-form answer, for testing an estimator against a truth |
| [`dea_rate()`](https://davidhbernstein.github.io/DEA/reference/dea_sim.md) | the rate at which any of this can converge |
| `charnes1981` | the Program Follow Through data the CCR model was introduced on |

All the estimators return an object of class `"dea"`, so
[`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html),
[`plot()`](https://rdrr.io/r/graphics/plot.default.html),
[`efficiency()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md),
[`peers()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md),
[`slacks()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md),
[`multipliers()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
and [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) work the
same way across them. The price models and cross-efficiency return their
own classes, with the same methods where the same question makes sense.

``` r

## On the frontier, but buying the wrong mix for the prices you face?
ce <- dea_cost(x, y, w = c(1.4, 0.9, 2.1, 1.2, 1.0), rts = "crs")
sum(ce$technical > 1 - 1e-9)   # 19 sites are technically efficient
sum(ce$eff == 1)               # 2 of them are also allocatively efficient

## 19 sites tie at 1 and cannot be ranked. Cross-efficiency ranks all 70.
ben <- dea_cross(x, y, secondary = "benevolent")
agg <- dea_cross(x, y, secondary = "aggressive")
range(ben$eff - agg$eff)       # how much the answer depends on whose weights
```

Cross-efficiency is reported through a *pair* of secondary goals on
purpose. An efficient DMU has a whole face of optimal weight vectors,
all giving it the same score of 1 but giving everyone else different
ones, so a single cross-efficiency number is an artefact of the vertex a
solver stopped at. The benevolent and aggressive answers bracket it: a
ranking that survives from one to the other is in the data, and one that
does not was in the solver.

## Coming from Benchmarking, rDEA or deaR

`DEA` is not `Benchmarking::dea()` or `rDEA::dea()`. All three packages
export a function called
[`dea()`](https://davidhbernstein.github.io/DEA/reference/dea.md), with
different arguments, so code written for one does not run in another.
Arguments from those packages (`X =`, `Y =`, `RTS =`, `ORIENTATION =`,
`SLACK =`, `DUAL =`, `XREF =`, `model =`, `maxslack =`, …) stop with an
error that gives the spelling here.

| elsewhere | here |
|----|----|
| `Benchmarking::dea(X, Y, RTS = "vrs", ORIENTATION = "in")` | `dea(X, Y, rts = "vrs", orientation = "in")`; `RTS = "drs"`/`"irs"` are `"nirs"`/`"ndrs"` (both spellings are accepted) |
| `eff(e)`, `peers(e)`, `e$sx`, `e$sy` | `efficiency(fit)`, `peers(fit)` (a data frame of `dmu`, `peer`, `lambda`), `slacks(fit)` |
| `sdea()` | `dea(..., super = TRUE)` |
| `dea.direct()` | [`dea_ddf()`](https://davidhbernstein.github.io/DEA/reference/dea_ddf.md) |
| `dea.boot()` | `dea_boot(fit)` |
| `malmq()` | [`dea_malmquist()`](https://davidhbernstein.github.io/DEA/reference/dea_malmquist.md); its output-oriented index is the reciprocal of this one (see [`?dea_malmquist`](https://davidhbernstein.github.io/DEA/reference/dea_malmquist.md)) |
| `rDEA::dea(XREF, YREF, X, Y, model = "input", RTS = "variable")` | `dea(X, Y, rts = "vrs", orientation = "in", xref = XREF, yref = YREF)` |
| `deaR::make_deadata()` then `model_basic(d, orientation = "io")` | `dea(~ x1 + x2, ~ y1 + y2, data = dat, orientation = "in")`: no data-preparation step |
| `efficiencies(res)`, `targets(res)` | `efficiency(fit)`, `fitted(fit)` |

**Load one of them, not both.** `Benchmarking` also exports
[`peers()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md),
and `deaR` exports
[`slacks()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
and
[`multipliers()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md);
whichever package is attached last masks the other’s functions of the
same name. Code that has to use both should call them as
[`DEA::dea()`](https://davidhbernstein.github.io/DEA/reference/dea.md)
and `Benchmarking::dea()`.

The 2008 package of the same name (see **On the name** above) had a
different API, such as `dea.ccr.io.env()`; none of those functions
exists in this one.

## Four things this package insists on

**A DEA score is an estimate.** The frontier is spanned by the observed
DMUs, so it lies inside the true one and every score is biased toward 1.
On a 200-unit simulated sample the mean bias is around 0.05 on a (0, 1\]
scale — not a rounding error.
[`dea_boot()`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md)
estimates it:

``` r

b <- dea_boot(fit, B = 2000, seed = 1)
head(b$table)   # eff, bias, se, bias_corrected, ci_lower, ci_upper
```

It also reports `correct_worthwhile`, which applies Simar and Wilson’s
own warning: the correction removes a bias and adds the variance of the
estimate of that bias, so it is a net loss where the bias is small
relative to the noise. The package reports that judgement per DMU rather
than making it silently.

**Convergence is slow, and slower with every variable added.** DEA is
not root-*n* consistent.
[`dea_rate()`](https://davidhbernstein.github.io/DEA/reference/dea_sim.md)
gives the slope that log mean squared error can attain against log
sample size:

``` r

dea_rate(1, 1, "vrs")   # -1.333
dea_rate(4, 4, "vrs")   # -0.444
```

At four inputs and four outputs, a hundredfold increase in sample size
buys about a factor of 8 in mean squared error where a parametric
estimator would buy 100.
[`dea()`](https://davidhbernstein.github.io/DEA/reference/dea.md) warns
when `n < 3(p+q)`, where most DMUs are efficient by dimension alone
rather than by performance.

**Radial efficiency is not Pareto–Koopmans efficiency.** A DMU can score
1 and still be dominated, because no *common* factor cuts every input
even though one input alone could come down. The second-stage slack
program is on by default, [`print()`](https://rdrr.io/r/base/print.html)
reports both counts when they differ, and `$efficient` is the stricter
judgement.
[`dea_sbm()`](https://davidhbernstein.github.io/DEA/reference/dea_sbm.md)
folds the distinction into a single number.

**Peer sets are not unique.** These linear programs frequently have
multiple optima, so
[`peers()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
returns one valid benchmark set rather than *the* benchmark set. Scores
are unique; the weights achieving them generally are not, and no DEA
package can make them so.
[`summary()`](https://rdrr.io/r/base/summary.html) says this out loud.

## Correctness

Efficiency scores are checked three ways, in the package’s own test
suite:

- against **hand-worked answers** on a five-DMU example, so at least one
  check depends on no other package agreeing;
- against **`Benchmarking`** for every radial technology and
  orientation, the directional distance function, the additive, price
  and multiplier models and super-efficiency, and against **`DJL`** for
  all three slacks-based orientations — agreement to around 1e-12, which
  is linear-programming tolerance. Their answers are recorded in the
  tests, so the comparison runs on every machine without either package
  installed;
- against
  **[`dea_sim()`](https://davidhbernstein.github.io/DEA/reference/dea_sim.md)’s
  closed-form truth**, which is the only check that catches a
  misunderstanding rather than a coding error. Two packages making the
  same mistake agree perfectly.

Two further pipelines live in the development repository rather than the
package: a convergence study that measures each estimator’s rate against
the theoretical target from
[`dea_rate()`](https://davidhbernstein.github.io/DEA/reference/dea_sim.md),
and a horserace benchmarking this package against the other DEA packages
on CRAN for speed, agreement and edge-case behaviour.

## References

Banker, R. D., Charnes, A. and Cooper, W. W. (1984). Some models for
estimating technical and scale inefficiencies in data envelopment
analysis. *Management Science* 30, 1078–1092.

Chambers, R. G., Chung, Y. and Färe, R. (1996). Benefit and distance
functions. *Journal of Economic Theory* 70, 407–419.

Charnes, A., Cooper, W. W. and Rhodes, E. (1978). Measuring the
efficiency of decision making units. *European Journal of Operational
Research* 2, 429–444.

Kneip, A., Park, B. U. and Simar, L. (1998). A note on the convergence
of nonparametric DEA estimators for production efficiency scores.
*Econometric Theory* 14, 783–793.

Simar, L. and Wilson, P. W. (1998). Sensitivity analysis of efficiency
scores: how to bootstrap in nonparametric frontier models. *Management
Science* 44, 49–61.

Tone, K. (2001). A slacks-based measure of efficiency in data
envelopment analysis. *European Journal of Operational Research* 130,
498–509.

## License

GPL (\>= 2).
