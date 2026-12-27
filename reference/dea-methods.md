# Methods for objects of class "dea"

Extractors and display methods shared by
[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md),
[`dea_sbm`](https://davidhbernstein.github.io/DEA/reference/dea_sbm.md)
and
[`dea_ddf`](https://davidhbernstein.github.io/DEA/reference/dea_ddf.md),
which all return the same class.

## Usage

``` r
efficiency(object, ...)
# S3 method for class 'dea'
efficiency(object, type = c("natural", "score"), ...)

peers(object, ...)
# S3 method for class 'dea'
peers(object, threshold = 1e-08, count = FALSE, ...)

slacks(object, ...)
# S3 method for class 'dea'
slacks(object, ...)

multipliers(object, ...)
# S3 method for class 'dea'
multipliers(object, ...)
# S3 method for class 'dea_cross'
multipliers(object, ...)

# S3 method for class 'dea'
print(x, ...)
# S3 method for class 'dea'
summary(object, ...)
# S3 method for class 'dea'
plot(x, ngrid = 400, ...)
# S3 method for class 'dea'
fitted(object, ...)
# S3 method for class 'dea'
nobs(object, ...)
```

## Arguments

- object, x:

  An object of class `"dea"`, or – for `multipliers()` – one of class
  `"dea_cross"`.

- type:

  `"natural"` returns the model's own measure — \\\theta\\, \\\phi\\,
  \\\rho\\ or \\\beta\\. `"score"` maps all of them onto \\(0, 1\]\\
  with 1 meaning efficient, which is what a table comparing models
  needs. Two kinds of score go past 1 on that scale, because a DMU can
  do better than the frontier it is measured against: super-efficiency
  (`dea(super = TRUE)`), and the partial frontiers of
  [`dea_orderm`](https://davidhbernstein.github.io/DEA/reference/dea_orderm.md)
  and
  [`dea_orderalpha`](https://davidhbernstein.github.io/DEA/reference/dea_orderm.md),
  where `efficiency()` takes the same `type` argument.

- threshold:

  Intensity weights at or below this are not reported as peers. At the
  default, or any value below it, every weight the fit kept is a peer: a
  fit zeroes weights below `1e-8` unless the peer is so much larger than
  the DMU that even that weight supplies at least a millionth of the
  DMU's value in some input or output.

- count:

  For `peers()`: if `TRUE`, return one row per reference DMU with the
  number of *other* DMUs whose reference set contains it, rather than
  the long table of peers.

- ngrid:

  Number of grid points used to trace the frontier in
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

- ...:

  Passed to the underlying plot, or ignored.

## Value

`efficiency` and `nobs` return numeric vectors; `peers` returns a data
frame with columns `dmu`, `peer` and `lambda`, or with `count = TRUE`
one with columns `peer`, `referenced_by` and `share` (`referenced_by`
over the number of DMUs), most-referenced first. The `dmu` and `peer`
columns hold the DMUs' names when the data had row names, and their row
numbers (integers) when it did not, so `data$id[peers(fit)$peer]`
indexes the right rows either way; `slacks` and `fitted` return matrices
with one row per DMU. `print` and `summary` return their argument
invisibly. [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
returns the traced frontier invisibly when there is one input and one
output, and otherwise the plotted scores, with the drawn density (and
its bandwidth `bw`) as attribute `"density"`.

## Details

`efficiency(object, "score")` deliberately *fails* for a directional fit
whose direction is neither purely input nor purely output. \\\beta\\ is
an additive distance measured in units of \\g\\ and there is no ratio it
corresponds to; a formula such as \\(1-\beta)/(1+\beta)\\ would produce
a number that looks comparable to a Farrell score and is not. For the
same reason it fails for a
[`dea_weak`](https://davidhbernstein.github.io/DEA/reference/dea_weak.md)
fit, whose \\\beta\\ is a directional distance on goods and bads. It
also fails for a
[`dea_congestion`](https://davidhbernstein.github.io/DEA/reference/dea_congestion.md)
fit, whose `eff` is a congestion ratio: the efficiency scores it
compares are `1 / fit$phi_strong` and `1 / fit$phi_weak`.

[`fitted()`](https://rdrr.io/r/stats/fitted.values.html) returns the
frontier projection: where each DMU would sit if it were efficient. For
a radial fit with slacks that is the radial projection with the
remaining slack removed, so the result is a Pareto-Koopmans point. For a
[`dea_nd`](https://davidhbernstein.github.io/DEA/reference/dea_nd.md)
fit only the discretionary variables are scaled, and the fixed ones move
by their slack alone. For a
[`dea_weak`](https://davidhbernstein.github.io/DEA/reference/dea_weak.md)
fit it is the point along the direction, with a column for each bad
output; for a
[`dea_undesirable`](https://davidhbernstein.github.io/DEA/reference/dea_undesirable.md)
fit by translation the bad output is reported in the caller's units
rather than translated.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
estimated frontier when there is one input and one output, and the
distribution of scores otherwise: a histogram with a kernel density
*reflected at the frontier*. Scores have a hard boundary there and
usually an atom on it, so an ordinary
[`density()`](https://rdrr.io/r/stats/density.html) leaks probability
past the boundary and is biased down exactly where the mass is. The
reflection and the Silverman bandwidth are the ones
[`dea_boot`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md)
smooths with, so the curve is the density that procedure resamples from.
Scores on both sides of the boundary (super-efficiency) get an ordinary
density. The frontier is traced by *evaluating* the fitted technology on
a grid of input levels rather than by joining up the efficient DMUs, so
the same code draws it correctly under every returns-to-scale assumption
— including the free disposal hull's staircase — and puts the vertical
and horizontal faces where they actually are.

**Peer sets are not unique.** These linear programs frequently have
multiple optima, so `peers()` reports one valid benchmark set rather
than the benchmark set. Efficiency scores are unique; the weights
achieving them generally are not.

**Facet participation.** `peers(fit, count = TRUE)` tabulates how often
each reference DMU appears in other DMUs' reference sets, which says
which units are actually doing the enveloping. A DMU is not counted as
its own referrer: every efficient DMU is its own projection, so that
would add one to all of them and say nothing.
[`summary()`](https://rdrr.io/r/base/summary.html) prints the top of
this table.

**[`summary()`](https://rdrr.io/r/base/summary.html) names the efficient
DMUs that envelop no one.** An efficient DMU that appears in no other
DMU's reference set is efficient by default rather than by comparison:
nothing in the sample is benchmarked against it, so nothing in the
sample resembles it, and a mistyped value in it would show up in no
other DMU's score. This is the cheap half of DEA's sensitivity to a
single observation — see
[`dea_ladder`](https://davidhbernstein.github.io/DEA/reference/dea_ladder.md)
for the other half, how much an inefficient DMU's score rests on any one
of the units that do envelop it. Note that “its own optimal \\\lambda\\
is \\e_o\\” would be a different and empty statement: that is true of
every efficient DMU.

## The multiplier form

`multipliers()` returns one matrix, not a list: one row per DMU, and one
column per weight, named `v_` followed by the input's name for the
weights \\v\\ on the inputs, `u_` followed by the output's name for the
weights \\u\\ on the outputs, and `u0` where the technology has an
intercept. So with inputs `x1`, `x2` and outputs `y1`, `y2`, the columns
are `v_x1`, `v_x2`, `u_y1`, `u_y2`, and `multipliers(fit)[, "v_x1"]` is
the weight on `x1`. (The fit itself also keeps them as the fields
`fit$v`, `fit$u` and `fit$u0`.) They are the prices that make the DMU
look as good as it possibly can while valuing no reference DMU above
break-even, and they satisfy \\v'x_o = 1\\ (input orientation) in the
caller's own units.

**For an efficient DMU they are not unique.** An efficient unit
generally has a whole face of optimal weight vectors, every one giving
it the same score of 1 and giving other DMUs different ones, so what
comes back is one vertex of that face and another solver may return a
different vertex. The score is unique; the prices supporting it are not.
[`dea_cross`](https://davidhbernstein.github.io/DEA/reference/dea_cross.md)
exists largely to deal with the consequences.

## See also

[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md),
[`dea_sbm`](https://davidhbernstein.github.io/DEA/reference/dea_sbm.md),
[`dea_ddf`](https://davidhbernstein.github.io/DEA/reference/dea_ddf.md)

## Examples

``` r
sim <- dea_sim(60, p = 1, q = 1, seed = 1)
fit <- dea(sim$x, sim$y, rts = "vrs")

summary(fit)
#> --- Data envelopment analysis ---
#> model:       radial (Debreu-Farrell)
#> technology:  VRS, input orientation
#> DMUs: 60   inputs: 1   outputs: 1   (0.008 sec)
#> 
#> theta (input-oriented, 1 = on the frontier)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.5336  0.7445  0.8160  0.8215  0.9238  1.0000 
#> 
#> efficient DMUs: 4 of 60
#> 
#> efficiency by DMU (first 10 of 60)
#>    dmu    eff    slack sum_lambda
#> 1    1 0.9617 0.000000          1
#> 2    2 0.7554 0.000000          1
#> 3    3 0.9299 0.000000          1
#> 4    4 0.8179 0.000000          1
#> 5    5 0.8433 0.027373          1
#> 6    6 1.0000 0.000000          1
#> 7    7 0.7366 0.000000          1
#> 8    8 0.7505 0.000000          1
#> 9    9 0.6950 0.000000          1
#> 10  10 0.9544 0.257417          1
#> 
#> most frequently referenced peers (other DMUs benchmarked against each;
#> all of them in peers(fit, count = TRUE))
#> 27 42  6 50 
#> 55 34  1  1 
#> 
#> Peer sets are not unique when the linear program has multiple
#> optima, which is common. Treat them as one valid benchmark set,
#> not as the benchmark set.
head(efficiency(fit, "score"))
#>         1         2         3         4         5         6 
#> 0.9616791 0.7553521 0.9299352 0.8179488 0.8433100 1.0000000 
head(peers(fit))
#>   dmu peer     lambda
#> 1   1   27 0.67866100
#> 2   1   42 0.32133900
#> 3   2   27 0.96363039
#> 4   2   42 0.03636961
#> 5   3   42 0.70898335
#> 6   3   27 0.29101665
head(peers(fit, count = TRUE))
#>   peer referenced_by      share
#> 1   27            55 0.91666667
#> 2   42            34 0.56666667
#> 3    6             1 0.01666667
#> 4   50             1 0.01666667
#> 5    1             0 0.00000000
#> 6    2             0 0.00000000
head(slacks(fit))
#>   sx_x1     sy_y1
#> 1     0 0.0000000
#> 2     0 0.0000000
#> 3     0 0.0000000
#> 4     0 0.0000000
#> 5     0 0.0273728
#> 6     0 0.0000000
head(fitted(fit))
#>         x1        y1
#> 1 1.217013 1.1905567
#> 2 1.036437 1.0095877
#> 3 1.462652 1.4367292
#> 4 1.560816 1.5351071
#> 5 1.013390 0.9864913
#> 6 1.898390 1.7691474

plot(fit)
```
