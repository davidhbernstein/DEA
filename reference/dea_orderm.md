# Order-m and order-alpha partial frontiers

Efficiency against a frontier that a single extreme unit cannot drag.
The order-\\m\\ score compares a DMU with the *expected* best of \\m\\
units drawn from those that produce at least as much (input orientation)
or use no more (output orientation); the order-\\\alpha\\ score compares
it with the \\\alpha\\-quantile of the same comparison. Both tend to the
free disposal hull score as \\m\\ grows or \\\alpha\\ goes to 1, and
both converge at \\\sqrt{n}\\, unlike DEA and FDH.

## Usage

``` r
dea_orderm(x, y, data = NULL, m = 25, orientation = c("in", "out"),
           xref = NULL, yref = NULL, dataref = NULL)

dea_orderalpha(x, y, data = NULL, alpha = 0.95, orientation = c("in", "out"),
               xref = NULL, yref = NULL, dataref = NULL)
```

## Arguments

- x, y, data:

  Inputs and outputs, in any of the forms
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md)
  accepts.

- m:

  The number of comparable units drawn: a whole number, at least 1.
  `m = 1` compares with the average comparable unit; large `m`
  approaches the full FDH frontier.

- alpha:

  A number in \\(0, 1\]\\. `alpha = 1` is the FDH frontier; smaller
  values let a share \\1 - \alpha\\ of comparable units lie beyond it.

- orientation:

  `"in"` (the default) or `"out"`.

- xref, yref, dataref:

  An external reference set, as in
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md).

## Value

An object of class `"dea_partial"` with components `eff` (the
partial-frontier score), `fdh` (the full FDH score it tends to),
`n_comparable` (how many reference units each DMU was compared with),
`status` (0, or 2 where no unit was comparable, which only an external
reference set can produce), `m` or `alpha`, and the data.
[`print()`](https://rdrr.io/r/base/print.html) counts the units beyond
the partial frontier, [`summary()`](https://rdrr.io/r/base/summary.html)
adds a table by DMU, and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
partial score against the FDH score. `efficiency(fit, type = "score")`
returns `eff` for an input-oriented fit and `1 / eff` for an
output-oriented one, so that larger is better in both, with 1 on the
partial frontier; `type = "natural"`, the default, returns `eff` as it
is. Unlike a radial score, the score can exceed 1: a unit beyond the
partial frontier does better than the benchmark it is held to.

## Details

**Scores cross 1, by design.** A DMU can do better than the expected
best of \\m\\ comparable units, so input-oriented \\\theta_m \> 1\\
(output \\\lambda_m \< 1\\) is a normal result: the unit lies beyond the
partial frontier. A few units far beyond it are the candidates for
outliers, which is one of the two main uses of these estimators; the
other is a score the rest of the sample can trust not to have been set
by one observation. With one gross outlier added to a 150-unit simulated
sample, the other units' FDH scores moved by 0.68 on average, their
order-\\m\\ (\\m = 25\\) scores by 0.22, and their order-\\\alpha\\
(\\\alpha = 0.95\\) scores by 0.018.

**Choosing \\m\\ or \\\alpha\\.** No rule fixes either. The usual advice
is to look at the share of units beyond the frontier as the parameter
varies and pick a value past which it stops falling quickly. That share
depends heavily on the dimension: a unit's comparable set shrinks fast
as inputs and outputs are added, and with only a few comparable units
the expected best of \\m\\ is easy to beat. In a 150-unit sample with
two inputs and two outputs, \\m = 25\\ left more than half the units
beyond the frontier.

**Exact, not simulated.** The usual implementation approximates the
expectation with Monte Carlo draws. Over the empirical distribution it
has a closed form: with the \\k\\ comparable units' ratios sorted,
\\r\_{(1)} \le \dots \le r\_{(k)}\\, \$\$\theta_m = \sum\_{l=1}^{k}
r\_{(l)} \left\[ \left(\frac{k-l+1}{k}\right)^m -
\left(\frac{k-l}{k}\right)^m \right\],\$\$ and symmetrically for the
maximum under output orientation. The estimand is the same; there is no
simulation noise and no number of draws to choose. The order-\\\alpha\\
score is \\\inf\\\theta : F(\theta) \> 1 - \alpha\\\\ on the empirical
distribution of the same ratios (output: the corresponding supremum of
the survivor function).

**Free disposal only.** The order-\\m\\ frontier is not convex. Convex
variants exist in the literature but are a different estimator without
this closed form. The ratios are computed exactly as `dea(rts = "fdh")`
computes them, so the limits are that function's scores exactly, zero
inputs included.

**The DMU is in its own comparison set.** Each unit is compared with
every unit that produces at least as much, itself included, so a
self-referenced fit always has at least one comparable unit.

## References

Cazals, C., Florens, J.-P. and Simar, L. (2002). Nonparametric frontier
estimation: a robust approach. *Journal of Econometrics* 106, 1–25.

Aragon, Y., Daouia, A. and Thomas-Agnan, C. (2005). Nonparametric
frontier estimation: a conditional quantile-based approach. *Econometric
Theory* 21, 358–389.

Daouia, A. and Simar, L. (2007). Nonparametric efficiency analysis: a
multivariate conditional quantile approach. *Journal of Econometrics*
140, 375–400.

## See also

[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md) with
`rts = "fdh"`, the full frontier these tend to;
[`dea_ladder`](https://davidhbernstein.github.io/DEA/reference/dea_ladder.md)
for the sensitivity of a DEA score to its peers.

## Examples

``` r
s <- dea_sim(100, p = 1, q = 1, seed = 1)
om <- dea_orderm(s$x, s$y, m = 25)
om
#> --- Partial frontier: order-m frontier, m = 25 (input oriented, free disposal) ---
#> DMUs: 100   inputs: 1   outputs: 1
#> scores: mean 0.8849, median 0.9099, range 0.5751 to 1.099
#> beyond the partial frontier (> 1): 22 of 100
summary(dea_orderalpha(s$x, s$y, alpha = 0.95))
#> --- Partial frontier: order-alpha frontier, alpha = 0.95 (input oriented, free disposal) ---
#> DMUs: 100   inputs: 1   outputs: 1
#> scores: mean 0.8983, median 0.9244, range 0.5908 to 1.151
#> beyond the partial frontier (> 1): 15 of 100
#> 
#> scores by DMU (first 10 of 100)
#>    dmu    eff    fdh n_comparable
#> 1    1 1.0401 1.0000           47
#> 2    2 0.8175 0.7386           65
#> 3    3 0.8774 0.8369           37
#> 4    4 1.0000 1.0000            3
#> 5    5 0.9220 0.8433           81
#> 6    6 0.9689 0.9689            6
#> 7    7 0.6859 0.6769           43
#> 8    8 0.6528 0.6102          100
#> 9    9 1.0110 1.0000           25
#> 10  10 1.0084 0.9544           99
#> 
#> `fdh` is the full free-disposal frontier this one tends to as alpha goes to 1.
#> A DMU beyond the partial frontier does better than the chosen quantile of
#> comparable units; a few far beyond it are the candidates for outliers.

## The share of units beyond the frontier as m grows.
sapply(c(5, 10, 25, 50, 100), function(m)
  mean(dea_orderm(s$x, s$y, m = m)$eff > 1))
#> [1] 0.45 0.29 0.22 0.17 0.14
```
