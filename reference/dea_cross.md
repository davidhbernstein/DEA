# Cross-efficiency

Peer appraisal instead of self-appraisal. Ordinary DEA lets every DMU
pick the weights that flatter it most, which is why so many of them
score 1 and why the ranking is so often empty. Cross-efficiency scores
each DMU under *every other* DMU's optimal weights and averages the
result.

## Usage

``` r
dea_cross(x, y, data = NULL,
          secondary = c("benevolent", "aggressive", "none"),
          rts = c("crs", "vrs"),
          self = TRUE, scaling = TRUE,
          xref = NULL, yref = NULL, dataref = NULL, ...)

# S3 method for class 'dea_cross'
plot(x, sort = TRUE, ...)
```

## Arguments

- x, y, data:

  Inputs and outputs, in any of the forms accepted by
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md).

- secondary:

  How to choose among a rater's alternate optimal weights.
  `"benevolent"` maximizes the average cross-efficiency it awards
  everyone else, `"aggressive"` minimizes it, and `"none"` takes
  whatever the solver returned. See **Details**: `"none"` is not
  reproducible and is not the default.

- rts:

  Returns to scale. `"vrs"` is accepted only with `secondary = "none"`.

- self:

  Whether a DMU's own appraisal counts in its mean. `FALSE` drops the
  diagonal, which is Doyle and Green's convention.

- sort:

  For `plot`, order the DMUs by their cross-efficiency. `FALSE` keeps
  the data order.

- ...:

  In [`plot()`](https://rdrr.io/r/graphics/plot.default.html), passed to
  the underlying plotting call. In the fitting functions, not used:
  present only so that arguments written for another DEA package –
  `RTS`, `ORIENTATION`, `SLACK`, `W` from Benchmarking, `model` from
  rDEA, `maxslack` from deaR – stop with an error that gives this
  package's spelling, rather than R's bare “unused argument”.

- scaling, xref, yref, dataref:

  As in [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md).
  The reference set is the panel of *raters*; separating it from `x`/`y`
  lets a fixed panel score newcomers.

## Value

An object of class `"dea_cross"`, a list whose components include:

- eff:

  The cross-efficiency of each DMU: the mean of the appraisals it
  receives. `NA`, with a warning, for a DMU that receives no usable
  appraisal — which happens when every rater's weights value its inputs
  at zero, most often because its inputs are all zero and the ratio has
  no denominator. A DMU appraised by only some of the panel is averaged
  over those raters, and that too is warned about rather than left to be
  inferred from `cross_matrix`.

- cross_matrix:

  The \\n\_{ref} \times n\\ matrix \\E\\, one row per rater and one
  column per rated DMU. Its diagonal is the ordinary DEA score.

- own:

  Each DMU's ordinary DEA score, or `NULL` when the rated DMUs are not
  among the raters.

- maverick:

  Doyle and Green's index, `(own - eff) / eff`: how much a DMU's
  self-appraisal exceeds what its peers award it. Large means a DMU that
  looks efficient only under weights nobody else would choose.

- spread:

  The range of appraisals each DMU receives – a direct measure of how
  much the answer depends on whose weights are used. `NA` where `eff`
  is.

- v, u, u0:

  The weights each rater used.

## Details

\$\$E\_{do} = \frac{u_d'y_o}{v_d'x_o}\$\$ is DMU \\o\\'s efficiency
priced at DMU \\d\\'s own optimal weights. The column mean is \\o\\'s
cross-efficiency. It very rarely ties, which is the practical reason to
use it: on the 70 sites of
[`charnes1981`](https://davidhbernstein.github.io/DEA/reference/charnes1981.md)
the constant-returns model calls 19 of them efficient and cannot rank
them, while cross-efficiency ranks all 70.

**The weights are not unique, and that is the whole difficulty.** An
efficient DMU generally has an entire face of optimal weight vectors,
all giving it the same score of 1 but giving *other* DMUs quite
different cross-efficiencies. A cross-efficiency computed from whichever
vertex the solver happened to stop at is therefore not reproducible
across solvers, let alone across packages, and the spread is first-order
rather than numerical.

Doyle and Green (1994) resolve this by holding the rater's own score at
\\\theta_d\\ and choosing among the remaining optima with a stated
secondary goal. Reporting both the benevolent and the aggressive answer
brackets the result: a ranking that survives from one to the other is a
property of the data, and one that does not was a property of the
solver. That is why `"none"` is available but is not the default.

**Constant returns is the default for a reason.** Under variable returns
the ratio carries the intercept \\u_0\\, is no longer bounded by 1 and
can be negative, so the average of a column is not an efficiency.
`dea_cross()` allows `rts = "vrs"` for description but refuses to attach
a secondary goal to it, because “maximize everyone else's average” would
then be optimizing something that is not an efficiency.

## References

Sexton, T. R., Silkman, R. H. and Hogan, A. J. (1986). Data envelopment
analysis: critique and extensions. *New Directions for Program
Evaluation* 32, 73–105.

Doyle, J. and Green, R. (1994). Efficiency and cross-efficiency in DEA:
derivations, meanings and uses. *Journal of the Operational Research
Society* 45, 567–578.

## See also

[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md),
[`multipliers`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)

## Examples

``` r
X <- as.matrix(charnes1981[, paste0("x", 1:5)])
Y <- as.matrix(charnes1981[, paste0("y", 1:3)])
rownames(X) <- rownames(Y) <- make.unique(charnes1981$site)

ben <- dea_cross(X, Y, secondary = "benevolent")
agg <- dea_cross(X, Y, secondary = "aggressive")
summary(ben)
#> --- Cross-efficiency ---
#> technology:  CRS, input oriented
#> secondary goal: benevolent
#> DMUs: 70   raters: 70   (0.028 sec)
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
#>    rank            dmu  cross own maverick spread
#> 1     1       Duluth.1 0.9831   1   0.0172 0.2133
#> 2     2         Tulare 0.9712   1   0.0296 0.2663
#> 3     3 E. St. Loius.1 0.9641   1   0.0372 0.3670
#> 4     4     New York.2 0.9597   1   0.0420 0.3451
#> 5     5      Ravnswood 0.9594   1   0.0423 0.2453
#> 6     6     New York.1 0.9576   1   0.0443 0.2313
#> 7     7      Wichita.1 0.9503   1   0.0523 0.1561
#> 8     8         Racine 0.9358   1   0.0686 0.1435
#> 9     9       Meridian 0.9205   1   0.0863 0.2810
#> 10   10          Flint 0.9189   1   0.0883 0.2212

## The bracket. Where it is wide, the ranking is an artefact of the weights.
range(ben$eff - agg$eff)
#> [1] 0.03250341 0.11695412

## 19 sites tie at 1 under ordinary DEA; none tie under cross-efficiency.
sum(ben$own == 1)
#> [1] 19
length(unique(round(ben$eff, 8)))
#> [1] 70
```
