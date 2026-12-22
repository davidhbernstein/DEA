# DEA for Benchmarking, rDEA and deaR users

If you already estimate DEA models in another R package, most of what
you do there has a one-line equivalent here. This vignette goes task by
task: the call in this package, the shape of what comes back, and the
conventions that differ. Every example runs on simulated data, so you
can compare it with your own code.

Every statement below about another package was checked by running it,
on 17 December 2026, against Benchmarking 0.33, deaR 1.5.4 and rDEA
1.2-8, on simulated data like the data used here. Their calls appear as
text only: this vignette does not run them, and this package does not
depend on them. Scores agreed to within about 1e-10 in every comparison;
what differs is how they are reported.

``` r

sim <- dea_sim(40, p = 2, q = 1, seed = 3)
x <- sim$x
y <- sim$y
```

## Radial scores

``` r

fit_in <- dea(x, y, rts = "vrs", orientation = "in")
fit_out <- dea(x, y, rts = "vrs", orientation = "out")
head(cbind(theta = fit_in$eff, phi = fit_out$eff))
#>       theta      phi
#> 1 0.9719090 1.110160
#> 2 1.0000000 1.000000
#> 3 0.9006744 1.347618
#> 4 0.7647086 3.412344
#> 5 1.0000000 1.000000
#> 6 0.9095333 1.168408
```

Each orientation is reported on its own scale. An input-oriented score
is \\\theta \in (0, 1\]\\, the factor by which inputs could shrink. An
output-oriented score is \\\phi \ge 1\\, the factor by which outputs
could grow. Both equal 1 on the frontier. To put any model on one \\(0,
1\]\\ scale, with 1 meaning efficient, use
[`efficiency()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md):

``` r

head(efficiency(fit_out, "score"))
#>         1         2         3         4         5         6 
#> 0.9007708 1.0000000 0.7420500 0.2930537 1.0000000 0.8558657
all.equal(unname(efficiency(fit_out, "score")), unname(1 / fit_out$eff))
#> [1] TRUE
```

Returns to scale are spelled `"crs"`, `"vrs"`, `"nirs"` and `"ndrs"`;
`"drs"` and `"irs"` are accepted as aliases for `"nirs"` and `"ndrs"`.

**Coming from other packages.**

- **Benchmarking:** `dea(X, Y, RTS = "vrs", ORIENTATION = "out")`
  reports \\\phi\\, as here. Its `RTS = "drs"` is `"nirs"` here and its
  `"irs"` is `"ndrs"`.
- **deaR:**
  `efficiencies(model_basic(data, orientation = "oo", rts = "vrs"))`
  also reports \\\phi\\. Orientation is `"io"`/`"oo"` rather than
  `"in"`/`"out"`, and the data first go through `make_deadata()`.
- **rDEA:** `dea(XREF, YREF, X, Y, model = "output", RTS = "variable")`
  reports \\1/\phi\\ in `thetaOpt`, which is what
  `efficiency(fit, "score")` gives here. Input-oriented scores are the
  same in all three.

## Which units are efficient

``` r

table(fit_in$efficient)
#> 
#> FALSE  TRUE 
#>    30    10
sum(fit_in$eff == 1)
#> [1] 10
```

`efficient` is Pareto-Koopmans efficiency: a radial score of 1 *and* no
slack left in any input or output. That is why it can be `FALSE` for a
unit whose score is exactly 1. A score of 1 alone is radial (Farrell)
efficiency. With `slack = FALSE` the slack stage is skipped and
`efficient` falls back to the radial definition.

**Coming from other packages.** None of the three returns an efficiency
flag. With Benchmarking, `dea(..., SLACK = TRUE)` returns the slack
total in `sum`; a score of 1 with `sum` of zero is what `efficient`
reports here.

## Slacks

``` r

head(slacks(fit_in))
#>        sx_x1     sx_x2     sy_y1
#> 1 0.00000000 0.0000000 0.0000000
#> 2 0.00000000 0.0000000 0.0000000
#> 3 0.09422661 0.0000000 0.0000000
#> 4 0.00000000 0.1435512 0.1100073
#> 5 0.00000000 0.0000000 0.0000000
#> 6 0.00000000 0.0000000 0.0000000
```

Slacks come from a second linear program, solved after the radial score
is fixed. They are reported in the units of the data.

**Coming from other packages.** Benchmarking’s `slack(X, Y, e)`, or
`dea(..., SLACK = TRUE)`, returns the same slacks as `sx` and `sy`;
deaR’s `slacks(model)` returns them as `slack_input` and `slack_output`.
Here they are one data frame with columns `sx_*` and `sy_*`.

## Peers and intensity weights

``` r

head(peers(fit_in))
#>   dmu peer     lambda
#> 1   1   17 0.40970735
#> 2   1    7 0.38336268
#> 3   1   38 0.20692997
#> 4   2    2 1.00000000
#> 5   3    7 0.95074366
#> 6   3   18 0.04925634
head(peers(fit_in, count = TRUE))
#>   peer referenced_by share
#> 1    7            15 0.375
#> 2   17            14 0.350
#> 3   38            12 0.300
#> 4   18             9 0.225
#> 5   22             8 0.200
#> 6   34             6 0.150
fit_in$lambda[1:3, 1:6]
#>   1 2 3 4 5 6
#> 1 0 0 0 0 0 0
#> 2 0 1 0 0 0 0
#> 3 0 0 0 0 0 0
```

[`peers()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
lists each unit’s reference set, and `count = TRUE` counts how often
each efficient unit serves as a peer for *other* units. The full
intensity matrix is `fit$lambda`, one row per evaluated unit and one
column per reference unit.

**Coming from other packages.** Benchmarking’s `peers(e)` is a wide
matrix of peer indices padded with `NA`;
[`peers()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
here is a long table with one row per unit and peer, and the weight
alongside. Benchmarking’s `lambda(e)` keeps only the columns of units
that are someone’s peer, named `L1`, `L2`, …; `fit$lambda` keeps every
reference unit, so its columns line up with the data.

## Multipliers (the dual)

``` r

fit_m <- dea(x, y, rts = "vrs", orientation = "in", multipliers = TRUE)
head(multipliers(fit_m))
#>         v_x1      v_x2      u_y1          u0
#> 1 0.66664916 0.1727128 0.2450844 -0.71907290
#> 2 0.26061162 0.2961125 0.8298577  0.35924693
#> 3 0.00000000 0.8525009 0.3057848 -0.62920983
#> 4 0.75316273 0.0000000 0.0000000 -0.76470863
#> 5 0.23350863 0.4409943 0.7185293  0.03645313
#> 6 0.03313391 0.7469419 0.3068890 -0.55491416
```

The multiplier program is a second linear program per unit, so it runs
only when asked for with `multipliers = TRUE`.

The weights are \\v\\ on the inputs, \\u\\ on the outputs, and \\u_0\\
where the technology has an intercept. The sign of \\u_0\\ is what
encodes returns to scale: it is free under `"vrs"`, and its sign is
restricted under `"nirs"` and `"ndrs"`. See
[`?multipliers`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
for the convention.

**Coming from other packages.** Where a unit’s optimal weights are
unique, the packages agree on them; the names and the sign of the
intercept differ. An efficient unit usually has many sets of optimal
weights (see “Peer sets are not unique” in
[`?dea`](https://davidhbernstein.github.io/DEA/reference/dea.md)), and
two packages can return different sets that are equally correct. On
`dea_sim(40, 2, 1, seed = 3)` under `"vrs"`, input-oriented,
Benchmarking’s `dea.dual()` matches
[`multipliers()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
for 33 of the 40 units; the other 7 are all efficient and get other
optimal weights.

- **Benchmarking:** in `dea.dual()`, `u` holds the *input* weights and
  `v` the *output* weights, the reverse of the usual letters. `gamma`
  has two columns, and `gamma[, 1] - gamma[, 2]` is `u0` here.
- **deaR:** `multipliers(model_multiplier(...))` returns
  `multiplier_rts`, which is `-u0` here.

## Super-efficiency

``` r

sup <- dea(x, y, rts = "vrs", orientation = "in", super = TRUE)
head(cbind(sup$eff, sup$status))
#>        [,1] [,2]
#> 1 0.9719090    0
#> 2 1.0097455    0
#> 3 0.9006744    0
#> 4 0.7647086    0
#> 5 1.0309225    0
#> 6 0.9095333    0
```

Andersen-Petersen super-efficiency scores each unit against all the
others. Under variable returns the problem can be infeasible for an
efficient unit; the score is then `NA` and `status` says why, rather
than a large number standing in for infinity.

**Coming from other packages.** Benchmarking’s `sdea()` reports an
infeasible unit as `Inf`; deaR’s `model_supereff()` reports `NA`, as
here. The finite scores agree.

## Bootstrap

``` r

fit_in <- dea(x, y, rts = "vrs", orientation = "in")
b <- dea_boot(fit_in, B = 100, seed = 1, progress = FALSE)
head(b$table)
#>   dmu       eff       bias         se bias_corrected  ci_lower  ci_upper
#> 1   1 0.9719090 0.02451022 0.01465283      0.9473988 0.9160404 0.9688471
#> 2   2 1.0000000 0.06438356 0.05984560      0.9356164 0.8120818 0.9961213
#> 3   3 0.9006744 0.02924273 0.01921552      0.8714317 0.8288352 0.8991822
#> 4   4 0.7647086 0.03169443 0.02401249      0.7330142 0.6737745 0.7631024
#> 5   5 1.0000000 0.05193020 0.02851207      0.9480698 0.8933291 0.9937930
#> 6   6 0.9095333 0.02447623 0.01695154      0.8850571 0.8493742 0.9054868
#>   correct_worthwhile
#> 1               TRUE
#> 2               TRUE
#> 3               TRUE
#> 4               TRUE
#> 5               TRUE
#> 6               TRUE
```

[`dea_boot()`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md)
is the smoothed homogeneous bootstrap of Simar and Wilson (1998).
`B = 100` keeps this vignette quick; use 2000 in practice. The table
gives the bias-corrected score and the interval `ci_lower`, `ci_upper`.

**Coming from other packages.** Benchmarking’s `dea.boot()` returns
`eff.bc` and a two-column `conf.int`. Its columns are labelled `97.5%`
and `2.5%` in that order, but the first holds the lower bound. rDEA’s
`dea.robust()` returns `theta_hat_hat` and `theta_ci_low`,
`theta_ci_high`, and output-oriented it works in \\1/\phi\\, like its
[`dea()`](https://davidhbernstein.github.io/DEA/reference/dea.md).
Bootstrap draws differ between packages, so the numbers agree only up to
simulation error.

## Malmquist index

``` r

a <- dea_sim(25, p = 2, q = 1, seed = 1)
b2 <- dea_sim(25, p = 2, q = 1, seed = 2)
pan <- dea_panel(rbind(a$x, b2$x * 0.92), rbind(a$y, b2$y * 1.12),
  id = rep(1:25, 2), period = rep(c(2023, 2024), each = 25)
)
mq <- dea_malmquist(pan, rts = "crs")
head(mq$table)
#>   id from   to malmquist     effch   techch    purech   scalech
#> 1  1 2023 2024 0.3865645 0.3236207 1.194499 1.0203751 0.3171586
#> 2  2 2023 2024 1.8029288 1.4074549 1.280985 1.0000000 1.4074549
#> 3  3 2023 2024 1.0410147 0.9028855 1.152986 0.9138645 0.9879861
#> 4  4 2023 2024 1.3023747 1.0698304 1.217366 1.0000000 1.0698304
#> 5  5 2023 2024 1.8411528 1.4159924 1.300256 1.0347857 1.3683919
#> 6  6 2023 2024 1.3309952 1.0000000 1.330995 1.0000000 1.0000000
```

Here a value above 1 is productivity growth in either orientation.

**Coming from other packages.** deaR’s `malmquist_index()` agrees in
both orientations. Benchmarking’s `malmq()` agrees input-oriented, but
output-oriented its index is the reciprocal of the one here, so above 1
means decline there.

## Cost efficiency

``` r

ce <- dea_cost(x, y, w = c(1, 2), rts = "vrs")
head(cbind(cost = ce$eff, technical = ce$technical, allocative = ce$allocative))
#>        cost technical allocative
#> 1 0.9109883 0.9719090  0.9373185
#> 2 1.0000000 1.0000000  1.0000000
#> 3 0.8700180 0.9006744  0.9659628
#> 4 0.7004688 0.7647086  0.9159944
#> 5 1.0000000 1.0000000  1.0000000
#> 6 0.8528579 0.9095333  0.9376874
```

Cost efficiency is minimum cost over actual cost, on \\(0, 1\]\\, and
splits exactly into technical times allocative efficiency.

**Coming from other packages.** Benchmarking’s `cost.opt()` returns the
cost-minimizing inputs `xopt`, not a score; the score is
`xopt %*% w / x %*% w`, and it needs `W` as a matrix with one row per
unit. rDEA’s `dea(..., model = "costmin")` returns the score as
`gammaOpt`.
