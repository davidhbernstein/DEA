# The multiplicative, or piecewise Cobb-Douglas, model

Envelop the data with piecewise *log*-linear facets rather than linear
ones, so that each facet is a Cobb-Douglas function and a peer group is
a weighted geometric mean. The multiplicative model of Charnes, Cooper,
Seiford and Stutz (1982, 1983).

## Usage

``` r
dea_mult(x, y, data = NULL, rts = c("vrs", "crs", "nirs", "ndrs"),
         peers = TRUE, xref = NULL, yref = NULL, dataref = NULL)

# S3 method for class 'dea_mult'
print(x, ...)
# S3 method for class 'dea_mult'
summary(object, ...)
```

## Arguments

- x, y, data:

  Inputs and outputs, in any of the forms accepted by
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md). Every
  value must be **strictly positive**: the model takes logs. For the
  `print` method, an object of class `"dea_mult"`.

- rts:

  Restriction on \\\sum\lambda\\, *in log space*. Only `"vrs"` gives a
  units-invariant model; the others warn. See below.

- peers, xref, yref, dataref:

  As in [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md).

- object:

  An object of class `"dea_mult"`.

- ...:

  Ignored.

## Value

An object of class `c("dea_mult", "dea")`, so the methods for `"dea"`
apply. Its own components:

- eff:

  \\\exp(-\mbox{total log slack})\\, in \\(0, 1\]\\ with 1 exactly on
  the frontier. It equals \\\prod_i (x_i^\*/x\_{io}) \prod_r
  (y\_{ro}/y_r^\*)\\.

- ratio_x, ratio_y:

  The factor each input could be multiplied by (in \\(0,1\]\\) and each
  output could be multiplied by (in \\\[1,\infty)\\). These are the
  model's native quantities.

- log_slack_x, log_slack_y:

  The underlying additive slacks in log space.

- slack_x, slack_y:

  The same improvements as differences in the caller's units, so that
  code written against `"dea"` still reads.

## Details

Every other estimator here builds its technology from *convex*
combinations, so the frontier is piecewise linear and a peer target is
an arithmetic average of its peers. That is an assumption about the
production function, and it is usually made silently. This model makes
the other one: \$\$\mbox{target } x_i = \prod_j x\_{ij}^{\lambda_j}
\quad\mbox{rather than}\quad \sum_j \lambda_j x\_{ij}\$\$ so each facet
of the frontier is a Cobb-Douglas function \\y = A \prod_i x_i^{b_i}\\
whose exponents are estimated rather than assumed. For most production
studies that is the natural shape. No other package on CRAN implements
it.

It needs no new solver: taking logs turns a product into a sum, so the
program is exactly the unweighted additive model of
[`dea_add`](https://davidhbernstein.github.io/DEA/reference/dea_add.md)
on `log(x)` and `log(y)`. The slacks are then log ratios, and `ratio_x`
and `ratio_y` are their exponentials, reported so that nobody has to
remember to exponentiate.

**Units invariance needs `rts = "vrs"`.** Multiplying an input column by
\\c\\ adds \\\log c\\ to that column in log space, so units invariance
here *is* the additive model's translation invariance (Ali and Seiford
1990), which needs the convexity row. The mean objective on a 40-DMU
design with one input column multiplied by \\c\\:

|      |          |          |          |
|------|----------|----------|----------|
| rts  | c = 1    | c = 10   | c = 1000 |
| vrs  | 0.370673 | 0.370673 | 0.370673 |
| crs  | 0.441869 | 0.950590 | 2.187686 |
| nirs | 0.424713 | 0.949094 | 2.187686 |
| ndrs | 0.387829 | 0.372169 | 0.370673 |

Under `"vrs"` nothing moves; under `"crs"` the answer changes by a
factor of five although nothing was done but record an input in
different units. Geometrically, without the convexity row the log-space
technology is a cone through the log-space origin — the point \\x = y =
1\\, which has no meaning and moves whenever a unit changes.

The other technologies are still offered, with a warning, because
`"crs"` is the published 1982 model and the 1983 paper's title
("Invariant multiplicative efficiency...") says what it was written to
fix; reproducing a published result is a real use. That is the opposite
of the choice made in
[`dea_undesirable`](https://davidhbernstein.github.io/DEA/reference/dea_undesirable.md),
where the invalid combinations are refused outright — there, no one had
proposed them, so serving them would have invented a quantity.

**`rts` does not mean returns to scale here.** These are restrictions on
\\\sum\lambda\\ in *log* space. `"vrs"` does give a variable-returns
Cobb-Douglas envelope, but `"crs"` does not give a constant-returns
technology in the original space; it gives the cone described above. The
argument keeps its name because it is the same row of the same program,
not because the returns-to-scale reading survives the transformation.

## The bias runs the other way when the technology is not log-convex

This is the one thing to understand before using the model in place of a
linear-envelope one.

The whole of DEA's inferential story rests on the estimated frontier
lying *inside* the true one, so that every score is biased toward 1 in a
known direction — that is what
[`dea_boot`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md)
corrects. For this model that holds only if the true technology is
**log-convex**, i.e. if \\\log f(e^z)\\ is concave. It is not implied by
ordinary convexity.

For a linear frontier \\f(x) = 0.5x_1 + 0.5x_2\\, \\\log f(e^z)\\ is
log-sum-exp, which is *convex*, so the log chord runs above the surface:
between \\x = (2, 9)\\ and \\(9, 2)\\ the chord gives 5.50 where the
truth is 4.24 at the midpoint, 30% high. No estimator is involved in
that, it is a property of the hull.

Measured in `horserace/multiplicative_experiment.R`, which asks both
envelopes for \\\max\\y : (x_0,y) \in T\\\\ at the same fixed interior
grid, so that only the envelope differs: 100 replications at \\n =
150\\:

|            |            |                       |                             |
|------------|------------|-----------------------|-----------------------------|
| true shape | envelope   | mean signed shortfall | % of points above the truth |
| cobb       | log-convex | 0.0089                | 0.0                         |
| cobb       | convex     | 0.0211                | 0.0                         |
| linear     | log-convex | **-0.0804**           | **97.1**                    |
| linear     | convex     | 0.0091                | 0.0                         |
| ces        | log-convex | 0.0174                | 0.0                         |
| ces        | convex     | 0.0239                | 0.0                         |

On a technology that really is Cobb-Douglas the log-convex envelope is
2.4 times tighter and still inside; on a CES technology, which is
neither shape, it is 1.4 times tighter and still inside. On a *linear*
technology it sits above the truth at 97% of the evaluation points. That
is not a larger error but a different kind of error: the estimated
technology contains points the true one does not.

And it does not improve with more data — it cannot, because the estimate
is converging to the log-convex hull of the technology, which strictly
contains it. Between \\n = 80\\ and \\n = 150\\ the overshoot grew from
-0.046 to -0.080 and the share of violated points from 87.5% to 97.1%.
More data makes this model more confidently wrong about the wrong
technology.

So this is a maintained hypothesis about the production function, not a
drop-in alternative. Use it when a Cobb-Douglas or log-convex technology
is what you would have assumed anyway, and do not read a score from it
as conservative.

## References

Ali, A. I. and Seiford, L. M. (1990). Translation invariance in data
envelopment analysis. *Operations Research Letters* 9, 403–405.

Charnes, A., Cooper, W. W., Seiford, L. and Stutz, J. (1982). A
multiplicative model for efficiency analysis. *Socio-Economic Planning
Sciences* 16, 223–224.

Charnes, A., Cooper, W. W., Seiford, L. and Stutz, J. (1983). Invariant
multiplicative efficiency and piecewise Cobb-Douglas envelopments.
*Operations Research Letters* 2, 101–103.

## See also

[`dea_add`](https://davidhbernstein.github.io/DEA/reference/dea_add.md),
which is the same program on untransformed data,
[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md),
[`dea_boot`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md).

## Examples

``` r
x <- as.matrix(charnes1981[, paste0("x", 1:5)])
y <- as.matrix(charnes1981[, paste0("y", 1:3)])

m <- dea_mult(x, y)
m
#> --- Multiplicative (piecewise Cobb-Douglas) model ---
#> technology:  VRS  (units invariant)
#> DMUs: 70   inputs: 5   outputs: 3   (0.007 sec)
#> 
#> efficiency, exp(-total log slack); 1 = on the frontier
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.0325  0.1519  0.2820  0.5030  1.0000  1.0000 
#> 
#> efficient DMUs: 25 of 70
#> 
#> mean factor each input could be multiplied by
#>     x1     x2     x3     x4     x5 
#> 0.7542 0.9659 0.9365 0.9511 0.7987 
#> 
#> mean factor each output could be multiplied by
#>     y1     y2     y3 
#> 1.1906 1.2147 1.0024 
head(m$ratio_x)        # the factor each input could be multiplied by
#>          x1        x2        x3        x4        x5
#> 1 0.6082288 0.8905874 0.9886109 1.0000000 0.9123807
#> 2 0.6867634 0.9508950 0.7981570 0.8420893 1.0000000
#> 3 0.5587487 0.9282928 0.9507340 1.0000000 0.6502040
#> 4 0.4852581 0.9998409 0.8233090 0.8784433 0.4950791
#> 5 1.0000000 1.0000000 1.0000000 1.0000000 1.0000000
#> 6 0.7964867 0.9757562 0.8605535 0.9919918 0.7178684

## The target is a weighted GEOMETRIC mean of the peers.
all.equal(unname(x * m$ratio_x), unname(exp(m$lambda %*% log(x))),
          tolerance = 1e-8)
#> [1] TRUE

## And the score does not change when an input is recorded in other units.
x2 <- x; x2[, 1] <- x2[, 1] * 1000
all.equal(dea_mult(x2, y)$eff, m$eff, tolerance = 1e-9)
#> [1] TRUE
```
