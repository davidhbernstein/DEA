# Getting started with DEA

Data envelopment analysis estimates a production frontier as the
smallest set containing the data that satisfies whichever axioms you are
willing to assume, and measures each unit’s distance to it. This
vignette fits the main estimators in the package to one simulated data
set and one real one, and shows what each of them answers.

## The data the model was introduced on

The package bundles the Program Follow Through data of Charnes, Cooper
and Rhodes (1981): 70 US primary school sites, five inputs describing
family background and school resources, three outputs measuring reading,
mathematics and self-esteem. This is the application the CCR model was
published with.

``` r

data(charnes1981)
x <- charnes1981[, paste0("x", 1:5)]
y <- charnes1981[, paste0("y", 1:3)]

dea(x, y, rts = "crs", orientation = "in")
#> --- Data envelopment analysis ---
#> model:       radial (Debreu-Farrell)
#> technology:  CRS, input orientation
#> DMUs: 70   inputs: 5   outputs: 3   (0.019 sec)
#> 
#> theta (input-oriented, 1 = on the frontier)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.7883  0.9002  0.9404  0.9378  1.0000  1.0000 
#> 
#> efficient DMUs: 19 of 70
```

Nineteen of seventy sites score 1. Before reading anything into that,
note the dimensions: five inputs and three outputs is a problem in eight
dimensions, and a large efficient set is what eight dimensions produce
whatever the data says. The last section of this vignette is about
exactly that.

## A technology with a known answer

Real data cannot tell you whether an estimator is right, because the
right answer is not known.
[`dea_sim()`](https://davidhbernstein.github.io/DEA/reference/dea_sim.md)
draws from a technology whose distance functions have a closed form, so
every estimate below can be scored against a truth that was written down
before the estimator ran.

``` r

sim <- dea_sim(n = 150, p = 2, q = 1, returns = 0.9, seed = 1)
sim
#> --- Simulated DEA design ---
#> n = 150   inputs = 2   outputs = 1   elasticity of scale = 0.9
#> input support: [1, 2]
#> frontier shape: Cobb-Douglas (smooth, strictly concave)
#> inefficiency: exp, E[u] = 0.3
#> true input efficiency theta:  0.1212 / 0.7842 / 0.9994   (min / median / max)
#> attainable MSE slope, vrs: -1   crs: -1.333
```

`sim$theta` and `sim$phi` are the true input- and output-oriented
Farrell efficiencies.

## Radial efficiency

``` r

fit <- dea(sim$x, sim$y, rts = "vrs", orientation = "in")
fit
#> --- Data envelopment analysis ---
#> model:       radial (Debreu-Farrell)
#> technology:  VRS, input orientation
#> DMUs: 150   inputs: 2   outputs: 1   (0.023 sec)
#> 
#> theta (input-oriented, 1 = on the frontier)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.5664  0.8033  0.8876  0.8689  0.9531  1.0000 
#> 
#> efficient DMUs: 22 of 150
```

The score is the factor by which every input could be cut at unchanged
output.
[`peers()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
says which units span the piece of frontier each DMU is measured
against, and
[`slacks()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
says what is left over once the radial cut has been made.

``` r

head(peers(fit), 4)
#>   dmu peer    lambda
#> 1   1   86 0.6086542
#> 2   1  116 0.2484980
#> 3   1  106 0.1428478
#> 4   2  116 0.7687440
head(slacks(fit), 4)
#>   sx_x1 sx_x2     sy_y1
#> 1     0     0 0.0000000
#> 2     0     0 0.2822239
#> 3     0     0 0.0000000
#> 4     0     0 0.0000000
```

Those two are related. A DMU can be radially efficient — no *common*
factor cuts every input — and still be dominated, because one input
alone could come down. [`print()`](https://rdrr.io/r/base/print.html)
reports both counts when they differ, and `fit$efficient` is the
stricter, Pareto–Koopmans judgement.

## Slacks-based efficiency

[`dea_sbm()`](https://davidhbernstein.github.io/DEA/reference/dea_sbm.md)
folds that distinction into a single number: the average fraction of
each input being wasted, against the average fraction of each output
forgone. It equals 1 exactly on the Pareto–Koopmans efficient set.

``` r

rho <- dea_sbm(sim$x, sim$y, rts = "vrs")
c(radial = mean(fit$eff), sbm = mean(rho$eff))
#>    radial       sbm 
#> 0.8688975 0.7736094
all(rho$eff <= fit$eff + 1e-8)
#> [1] TRUE
```

## Directional distance

[`dea_ddf()`](https://davidhbernstein.github.io/DEA/reference/dea_ddf.md)
moves inputs down and outputs up at the same time, along a direction you
choose. It measures inefficiency additively, so 0 is on the frontier and
larger is worse — and, unlike the two above, it does not divide by the
DMU’s own data, so zeros and negative values are fine.

``` r

ddf <- dea_ddf(sim$x, sim$y, direction = "both", rts = "vrs")
summary(ddf$beta)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#> 0.00000 0.02913 0.07734 0.09634 0.14886 0.40068
```

The radial models are its two one-sided special cases:

``` r

b_in <- dea_ddf(sim$x, sim$y, direction = "in", rts = "vrs")
max(abs(b_in$beta - (1 - fit$eff)))
#> [1] 8.891221e-13
```

`direction = "range"` is the **range directional model**, which points
each DMU at the best value of every input and output at once. Its `beta`
is the fraction of that distance the DMU could travel, so it lies in
`[0, 1]` and reads like an ordinary inefficiency score — and under
`rts = "vrs"` it is unchanged by adding a constant to any column, which
is what makes it the usual answer for data that can be negative.

``` r

rdm <- dea_ddf(sim$x, sim$y, direction = "range", rts = "vrs")
range(rdm$beta)
#> [1] 0.0000000 0.6609706

## the same fit on data shifted into negative territory
shifted <- dea_ddf(sim$x - 3, sim$y - 1, direction = "range", rts = "vrs")
max(abs(shifted$beta - rdm$beta))
#> [1] 1.242684e-11
```

## Productivity over time

With a panel — one row per DMU per period —
[`dea_malmquist()`](https://davidhbernstein.github.io/DEA/reference/dea_malmquist.md)
measures how much of a change in productivity is the DMU catching up to
the frontier and how much is the frontier itself moving.

``` r

n <- nrow(sim$x)
later <- dea_sim(n, p = 2, q = 1, returns = 0.9, seed = 2)
m <- dea_malmquist(rbind(sim$x, later$x * 0.95), rbind(sim$y, later$y * 1.08),
  id = rep(seq_len(n), 2), period = rep(c(2023, 2024), each = n)
)
m
#> --- Malmquist productivity index (input oriented, rts = crs) ---
#> DMUs: 150   periods: 2   period pairs: 1
#> period order: 2023 < 2024
#> 
#> geometric mean by period pair (> 1 is growth)
#>              malmquist  effch techch purech scalech
#> 2023 -> 2024    1.1352 0.9934 1.1428 1.0256  0.9686
```

Above 1 is growth in every column, in both orientations. `effch` is
catching up, `techch` is the frontier moving, and their product is the
index.

## Scale

``` r

dea_rts(x, y, orientation = "out")
#> --- Returns to scale (output orientation) ---
#> DMUs: 70   inputs: 5   outputs: 3
#> 
#> classification
#> 
#> irs crs drs 
#>  13  19  38 
#> 
#> scale efficiency
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.8733  0.9819  0.9939  0.9843  1.0000  1.0000 
#> 
#> at most productive scale size (SE = 1): 19 of 70
```

Scale efficiency is the part of the distance to the constant-returns
frontier that comes from operating at the wrong *size* rather than from
being badly run. Note that the classification depends on the
orientation, and is meant to: it describes the frontier point a DMU is
benchmarked against, and the two orientations project to different
points.

That table has no standard error in it. A DMU whose constant- and
variable-returns scores differ by 0.001 is classified exactly as
confidently as one whose scores differ by 0.4, and nothing in it says
whether the *technology* may be taken to be a cone.
[`dea_rts_test()`](https://davidhbernstein.github.io/DEA/reference/dea_rts_test.md)
answers that second question, by default with the *m* out of *n*
subsampling of Simar and Wilson (2011). Here it is applied to the
simulated sample from above, whose truth is known:

``` r

dea_rts_test(sim$x, sim$y,
  orientation = "out", B = 200, seed = 1,
  progress = FALSE
)
#> --- Simar-Wilson test of returns to scale ---
#> H0: the technology is CRS    H1: VRS    (output orientation)
#> null distribution: m out of n subsampling   m = 47 (minimum volatility)   kappa = 0.5
#> B = 200   n = 150   11.87 sec
#> 
#> statistic lies in (0, 1]; the test rejects for SMALL values
#>                statistic  p_value reject
#> ratio_of_means  0.965134 0.039801   TRUE
#> mean_of_ratios  0.966294 0.039801   TRUE
#> 
#> reject at alpha = 0.05;  p-value resolution 1/(B+1) = 0.00498
#> 
#> Caution: m = 47 is the largest size the rule could choose, and the
#> test's size depends on m. With one output it rejects a true null less
#> often than alpha.
#> Try other values of `m`; see ?dea_rts_test.
#> 
#> per-DMU tests: not available under subsampling (see ?dea_rts_test)
#> H0 projection unreachable inside the sample's support: 29 of 150 (see ?dea_rts_test)
```

It rejects at 5%, which is right:
[`dea_sim()`](https://davidhbernstein.github.io/DEA/reference/dea_sim.md)
drew this technology with `returns = 0.9`, so it is not
constant-returns. A 10% departure at n = 150 is near the edge of what
these tests can see, and the 2002 bootstrap (`method = "bootstrap"`) on
the same data does not reject. One sample settles nothing about power
either way;
[`?dea_rts_test`](https://davidhbernstein.github.io/DEA/reference/dea_rts_test.md)
has the measured size and power of both methods, including the designs
where the bootstrap rejects a true null far too often.

Two things to read before using it. The statistic lies in (0, 1\] and
the test rejects for **small** values, in both orientations. And the
**output** orientation is not an arbitrary choice here: on a bounded
input support the input-oriented version of this test is not valid at
all, because the variable-returns program cannot reach an input level
below the smallest one observed, so a large share of DMUs differ between
the two technologies for a reason that has nothing to do with returns to
scale.
[`?dea_rts_test`](https://davidhbernstein.github.io/DEA/reference/dea_rts_test.md)
has the measured numbers and the per-DMU `reachable` flag that reports
it.

## The part most DEA analyses leave out

Every score above is biased. The estimated frontier is spanned by the
observed DMUs, so it lies inside the true one, and every efficiency
estimate is pulled toward 1. The bias is not a rounding error:

``` r

c(mean_estimate = mean(fit$eff), mean_truth = mean(sim$theta))
#> mean_estimate    mean_truth 
#>     0.8688975     0.7455112
```

[`dea_boot()`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md)
estimates that bias by resampling and returns a corrected estimate with
a confidence interval.

``` r

set.seed(1)
b <- dea_boot(fit, B = 100, seed = 1, progress = FALSE)
b
#> --- Simar-Wilson bootstrap (homogeneous, 1998) ---
#> model: radial, vrs, input orientation
#> B = 100   bandwidth = 0.04764 (silverman)   1.06 sec
#> 
#> mean bias: 0.02517   mean se: 0.01386
#> bias correction worthwhile (|bias|/se > 1/sqrt(3)) for 150 of 150 DMUs
#> 
#> first rows
#>    dmu    eff bias_corr  lower  upper
#> 1    1 0.9143    0.8928 0.8746 0.9111
#> 2    2 0.7401    0.7253 0.7027 0.7376
#> 3    3 0.7950    0.7788 0.7638 0.7919
#> 4    4 0.7155    0.7057 0.6949 0.7123
#> 5    5 0.8798    0.8616 0.8394 0.8762
#> 6    6 0.8704    0.8577 0.8439 0.8693
#> 7    7 0.6847    0.6682 0.6540 0.6798
#> 8    8 0.9558    0.9404 0.9262 0.9527
#> 9    9 0.8138    0.8033 0.7901 0.8117
#> 10  10 0.9553    0.9305 0.8998 0.9522
```

`B = 100` keeps this vignette quick; 2000 is the usual recommendation.

The `correct_worthwhile` column applies Simar and Wilson’s own warning:
the correction removes a bias and adds the variance of the estimate of
that bias, so it is a net loss where the bias is small relative to the
noise. It is reported rather than applied silently.

### Subsampling instead of the bootstrap

[`dea_boot()`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md)
resamples all *n* observations, and for a boundary estimator that is a
known weak point: a resample of size *n* reproduces the sample’s own
boundary rather than the population’s.
[`dea_subsample()`](https://davidhbernstein.github.io/DEA/reference/dea_subsample.md)
draws *m \< n* observations without replacement instead, rescales by the
estimator’s convergence rate, and inverts (Simar and Wilson 2011). It
also covers free disposal hull fits, which the bootstrap refuses.

``` r

s <- dea_subsample(fit, m = 50, B = 200, seed = 1, progress = FALSE)
s
#> --- Subsampling intervals (m out of n) ---
#> model: radial, vrs, input orientation
#> n = 150   m = 50  (supplied)   kappa = 0.5
#> B = 200   1.42 sec
#> 
#> mean interval width: 0.05083   mean correction: -0.01743
#> usable replications: median 200 of 200, fewest 69
#> 
#> first rows
#>    dmu    eff bias_corr  lower  upper
#> 1    1 0.9143    0.8980 0.8750 0.9143
#> 2    2 0.7401    0.7238 0.6808 0.7401
#> 3    3 0.7950    0.7760 0.7514 0.7950
#> 4    4 0.7155    0.7043 0.6839 0.7155
#> 5    5 0.8798    0.8597 0.8357 0.8798
#> 6    6 0.8704    0.8604 0.8344 0.8704
#> 7    7 0.6847    0.6669 0.6421 0.6847
#> 8    8 0.9558    0.9442 0.9153 0.9558
#> 9    9 0.8138    0.8015 0.7784 0.8138
#> 10  10 0.9553    0.9281 0.8792 0.9553
```

Choosing *m* is the hard part, and the theory says nothing about which
*m* to use at a given *n*. Left out, `m` is chosen by the
minimum-volatility rule: the interval is computed across a grid and the
*m* whose neighbourhood moves the endpoints least is taken. That is the
recommended use. It is fixed here only because the search re-runs the
procedure for every candidate and would slow this vignette down.

## Explaining the scores

The common next step is to regress the scores on something outside the
model: ownership, age, regulation. Ordinary least squares and Tobit both
get this wrong, because the scores share one estimated frontier and are
correlated by construction.
[`dea_reg()`](https://davidhbernstein.github.io/DEA/reference/dea_reg.md)
runs the truncated regression and bootstrap of Simar and Wilson (2007).
To see it recover a known effect, the next block builds a sample whose
inefficiency depends on a covariate `z` exactly as that model assumes:
Shephard’s output distance is 1 plus a normal draw, truncated at 0, with
mean `0.1 + 0.6 z`.

``` r

set.seed(3)
z <- runif(150)
mu <- 0.1 + 0.6 * z
e <- vapply(
  mu, function(m) {
    repeat {
      v <- rnorm(1, m, 0.15)
      if (v > 0) {
        return(v)
      }
    }
  },
  numeric(1)
)
y_obs <- sim$y * sim$phi / (1 + e) # frontier output, pulled back by 1 + e

fo <- dea(sim$x, y_obs, rts = "vrs", orientation = "out", slack = FALSE)
dea_reg(fo, data.frame(z = z), L1 = 50, L2 = 200, seed = 1, progress = FALSE)
#> --- Two-stage efficiency regression (Simar and Wilson 2007, Algorithm #2) ---
#> DMUs: 150   used (above 1 after bias correction): 150   rts: vrs   orientation: out
#> bootstrap: L2 = 200, L1 = 50   interval: 95% percentile
#> 
#>         term estimate      se   lower   upper boot_bias
#>  (Intercept)  1.07856 0.03512 1.01257 1.14009  -0.00301
#>            z  0.66362 0.05669 0.56767 0.77656   0.00684
#>        sigma  0.17189 0.01088 0.15140 0.19232  -0.00181
#> 
#> The response is Shephard's distance, delta >= 1, so a POSITIVE
#> coefficient means the covariate is associated with LESS efficiency.
```

The coefficient on `z` is close to the 0.6 the data was built with. Read
its sign with care: the response is Shephard’s distance, which is at
least 1, so a **positive** coefficient means *less* efficiency.
`L1 = 50, L2 = 200` keeps this quick; the paper uses 100 and 2000, which
are the defaults.

## How fast can any of this converge?

Slowly, and more slowly with every variable you add.
[`dea_rate()`](https://davidhbernstein.github.io/DEA/reference/dea_sim.md)
gives the slope that log mean squared error can attain against log
sample size:

``` r

c(
  `1 in, 1 out` = dea_rate(1, 1, "vrs"),
  `2 in, 2 out` = dea_rate(2, 2, "vrs"),
  `4 in, 4 out` = dea_rate(4, 4, "vrs")
)
#> 1 in, 1 out 2 in, 2 out 4 in, 4 out 
#>  -1.3333333  -0.8000000  -0.4444444
```

At four inputs and four outputs the slope is −4/9: a hundredfold
increase in sample size buys about a factor of 8 in mean squared error,
where a parametric estimator would buy 100. This is the strongest
practical argument for keeping the number of variables small, and it is
why the package warns when `n < 3(p+q)`.

Which brings the Program Follow Through analysis back into view. Seventy
units clears the `n >= 3(p+q)` rule comfortably — 70 against 24 — but
the rule is about whether the scores mean anything at all, not about
whether they are precise:

``` r

dea_rate(5, 3, "crs")
#> [1] -0.5
```

A slope of −0.5 on eight dimensions. The 1981 analysis is still the
right analysis of that data; it is simply an analysis whose efficient
set is large because the space is large, and the nineteen sites scoring
1 should be read as “not dominated by any observed combination” rather
than as “best practice”.

## Ranking the units that tied

Nineteen sites score 1 and the model cannot separate them. That is not a
failure of the data — it is what “not dominated by any observed
combination” means in eight dimensions. But it leaves the question a
Program Follow Through evaluator actually had, which of these sites to
learn from, unanswered.

Cross-efficiency answers it by replacing self-appraisal with peer
appraisal. Ordinary DEA lets every site choose the weights that flatter
it most; here each site is also scored under *every other* site’s chosen
weights, and the average is its cross-efficiency.

``` r

ben <- dea_cross(x, y, secondary = "benevolent")
summary(ben)
#> --- Cross-efficiency ---
#> technology:  CRS, input oriented
#> secondary goal: benevolent
#> DMUs: 70   raters: 70   (0.017 sec)
#> 
#> cross-efficiency (mean appraisal by every rater)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.7330  0.8121  0.8623  0.8574  0.8880  0.9831 
#> 
#> own DEA score, for comparison
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.7883  0.9002  0.9404  0.9378  1.0000  1.0000 
#> 
#> DMUs scoring 1 on their own weights: 19 of 70;  ties in the cross ranking: 0
#> 
#> ranked by cross-efficiency (first 10 of 70)
#>    rank dmu  cross own maverick spread
#> 1     1  52 0.9831   1   0.0172 0.2133
#> 2     2  44 0.9712   1   0.0296 0.2663
#> 3     3  62 0.9641   1   0.0372 0.3670
#> 4     4  22 0.9597   1   0.0420 0.3451
#> 5     5  47 0.9594   1   0.0423 0.2453
#> 6     6  17 0.9576   1   0.0443 0.2313
#> 7     7  58 0.9503   1   0.0523 0.1561
#> 8     8  20 0.9358   1   0.0686 0.1435
#> 9     9  27 0.9205   1   0.0863 0.2810
#> 10   10  21 0.9189   1   0.0883 0.2212
```

All seventy are ranked, with no ties. The `maverick` column is the gap
between what a site awards itself and what its peers award it: a large
value marks a site that looks efficient only under weights nobody else
would choose.

**The weights are not unique, and this matters enough to report twice.**
An efficient site has an entire face of optimal weight vectors, all
giving it a score of 1 and all giving *other* sites different scores. A
cross-efficiency computed from whichever vertex the solver stopped at is
therefore an artefact. Doyle and Green’s secondary goals bracket it —
hold each site’s own score fixed and then either maximize or minimize
the average score it awards everyone else:

``` r

agg <- dea_cross(x, y, secondary = "aggressive")
range(ben$eff - agg$eff)
#> [1] 0.03250341 0.11695412
```

A ranking that survives from one end of that bracket to the other is in
the data. One that does not was in the solver. Reporting a single
cross-efficiency without saying which secondary goal produced it is the
common practice and it is not a defensible one.

## How much of a score one peer is worth

A DEA score has no residual and no standard error, and it can rest
heavily on a single reference unit.
[`dea_ladder()`](https://davidhbernstein.github.io/DEA/reference/dea_ladder.md)
measures how heavily. It drops the peer the DMU’s score leans on most,
scores the DMU again against what is left, and repeats. Here it is for
the lowest-scoring Program Follow Through site:

``` r

fr <- dea(x, y, rts = "crs", orientation = "in")
lad <- dea_ladder(fr, which.min(fr$eff))
summary(lad)
#> --- Efficiency ladder ---
#> DMU: 36   technology: CRS, input oriented
#> score 0.7883 -> 1 over 47 rung(s)
#>    step dropped lambda n_ref    eff status
#> 1     0      NA     NA    70 0.7883      0
#> 2     1      62 0.4985    69 0.7900      0
#> 3     2      22 0.1975    68 0.7908      0
#> 4     3      52 0.2146    67 0.8030      0
#> 5     4      17 0.5949    66 0.8123      0
#> 6     5      40 0.3040    65 0.8130      0
#> 7     6      58 0.3767    64 0.8136      0
#> 8     7      69 0.2381    63 0.8139      0
#> 9     8      55 0.2524    62 0.8146      0
#> 10    9      63 0.2328    61 0.8154      0
#> ... 38 further rung(s) in $table
#> 
#> Each rung drops the remaining peer with the largest lambda and re-scores
#> against what is left. The DMU itself always stays in the reference set, so
#> the ladder ends at 1. Peer sets are not unique: this is the sensitivity of
#> the score to the peers THIS fit returned.
#> 
#> largest single move: rung 17, dropping 11, 0.0206
#> share of the total move in that one rung: 0.097
```

The score can only rise as peers go, and the DMU stays in its own
reference set, so the ladder always ends at 1. The useful reading is how
many rungs that takes, and whether one rung carries most of the move. A
score that jumps when one peer is removed was set by that peer. This one
does not: the largest single rung is under a tenth of the climb.
`plot(lad)` draws it.

## A frontier one unit cannot drag

DEA and free disposal envelop *every* observation, so one mismeasured
unit far out on the frontier moves the score of everyone it dominates.
Partial frontiers compare each unit with something less extreme.
[`dea_orderm()`](https://davidhbernstein.github.io/DEA/reference/dea_orderm.md)
uses the *expected* best of *m* comparable units, and
[`dea_orderalpha()`](https://davidhbernstein.github.io/DEA/reference/dea_orderm.md)
uses a quantile of them. Both converge at the parametric rate, unlike
DEA.

To see the difference, add one unit to the simulated sample that uses
almost no input and produces as much as the best:

``` r

x_out <- rbind(sim$x, c(0.05, 0.05))
y_out <- rbind(sim$y, max(sim$y))
moved <- function(f) mean(abs(f(x_out, y_out)$eff[1:150] - f(sim$x, sim$y)$eff))

c(
  fdh = moved(function(x, y) dea(x, y, rts = "fdh", slack = FALSE)),
  order_m = moved(function(x, y) dea_orderm(x, y, m = 25)),
  order_alpha = moved(function(x, y) dea_orderalpha(x, y, alpha = 0.95))
)
#>         fdh     order_m order_alpha 
#>   0.8620667   0.3519098   0.1356484
```

These are the average moves in the other 150 units’ scores. A partial
score above 1 is a normal result: the unit does better than the expected
best of *m*. A few units far beyond the partial frontier are the outlier
candidates to check.
[`?dea_orderm`](https://davidhbernstein.github.io/DEA/reference/dea_orderm.md)
has advice on choosing `m` and `alpha`.

## When prices are known

Everything above measures distance to the frontier without asking what
anything costs. That is the right default, because prices are usually
unavailable. When they are available they answer a question technical
efficiency cannot: a site can sit exactly on the frontier and still be
spending its budget on the wrong things.

``` r

w <- c(1.4, 0.9, 2.1, 1.2, 1.0) # one price list, faced by every site
ce <- dea_cost(x, y, w, rts = "crs")
ce
#> --- Cost efficiency ---
#> technology:  CRS
#> DMUs: 70   inputs: 5   outputs: 3   (0.009 sec)
#> 
#> cost efficiency (1 = best)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.6229  0.7533  0.7931  0.8087  0.8465  1.0000 
#> 
#>   = technical  x  allocative
#>              Min. 1st Qu. Median   Mean 3rd Qu. Max.
#> technical  0.7883  0.9002 0.9404 0.9378  1.0000    1
#> allocative 0.7226  0.8051 0.8516 0.8616  0.9186    1
#> 
#> fully cost efficient: 2 of 70  (19 are technically efficient, of which 17 use the wrong mix for their prices)
```

Cost efficiency factors exactly into the two:

\\CE_o \\=\\ \underbrace{\theta_o}\_{\text{technical}} \times
\underbrace{AE_o}\_{\text{allocative}}\\

and the print output above makes the point of the exercise: of the
nineteen sites that are technically efficient, only two are also buying
the cheapest mix that would keep them there. The other seventeen are on
the frontier and still overspending.

``` r

sum(ce$technical > 1 - 1e-9) # technically efficient
#> [1] 19
sum(ce$eff == 1) # and allocatively efficient too
#> [1] 2
```

[`dea_revenue()`](https://davidhbernstein.github.io/DEA/reference/dea_cost.md)
does the same on the output side.
[`dea_profit()`](https://davidhbernstein.github.io/DEA/reference/dea_cost.md)
uses both price vectors, and reports the Nerlovian profit gap rather
than a ratio — observed profit is routinely zero or negative, so a ratio
is undefined exactly where the question is most interesting. That
measure *adds* into technical plus allocative rather than multiplying,
and it needs variable returns: maximum profit over a cone is unbounded
as soon as one unit is profitable.

## The weights themselves

Every radial score can be read off either of two programs. The
envelopment form asks which combination of other units dominates this
one; the multiplier form asks what prices would make this unit look as
good as possible. Strong duality makes them agree on the score, but only
the second returns the weights:

``` r

fit <- dea(x, y, rts = "crs", orientation = "in", multipliers = TRUE)
round(head(multipliers(fit), 4), 4)
#>     v_x1   v_x2   v_x3   v_x4   v_x5 u_y1   u_y2   u_y3
#> 1 0.0000 0.0000 0.0207 0.0000 0.0000    0 0.0000 0.0241
#> 2 0.0008 0.0877 0.0000 0.0000 0.0154    0 0.0035 0.0301
#> 3 0.0016 0.0000 0.0000 0.0255 0.0039    0 0.0000 0.0325
#> 4 0.0000 0.1363 0.0066 0.0000 0.0000    0 0.0000 0.0552
```

Each row satisfies \\v'x_o = 1\\ in the caller’s own units, and values
no site above break-even. Zeros are common and are the substantive
finding: a zero weight is an input the site has chosen to declare
irrelevant to its own assessment. Restricting that freedom is what
[`dea_wr()`](https://davidhbernstein.github.io/DEA/reference/dea_wr.md)
is for. Its constructors
[`wr_bound()`](https://davidhbernstein.github.io/DEA/reference/dea_wr.md),
[`wr_ratio()`](https://davidhbernstein.github.io/DEA/reference/dea_wr.md)
and
[`wr_linear()`](https://davidhbernstein.github.io/DEA/reference/dea_wr.md)
build bounds on single weights, assurance regions on ratios of weights,
and general linear restrictions. Here every input has a floor: at the
sample’s average input level, it must carry at least 5% of the virtual
input.

``` r

floors <- do.call(c, lapply(1:5, function(i) {
  wr_bound("v", i, lower = 0.05 / mean(x[[i]]))
}))
restricted <- dea_wr(x, y, floors, rts = "crs")
c(free = sum(fit$eff == 1), restricted = sum(restricted$eff == 1))
#>       free restricted 
#>         19         14
all(restricted$eff <= fit$eff + 1e-9)
#> [1] TRUE
```

Restricting the weights can only cost a site ground, and five of the
nineteen efficient sites lose that status once no input can be valued at
almost nothing. The bounds are in the inputs’ own units, which is why
each floor above is divided by that input’s mean.
[`dea_cone()`](https://davidhbernstein.github.io/DEA/reference/dea_wr.md)
is the cone-ratio alternative, which works by transforming the data.
