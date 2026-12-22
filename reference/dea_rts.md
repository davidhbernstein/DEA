# Scale efficiency and returns to scale

Fit the constant-, variable- and non-increasing-returns technologies to
the same data in one sweep, and use the three scores to decompose
efficiency into its technical and scale parts and to classify each DMU's
local returns to scale.

## Usage

``` r
dea_rts(x, y, data = NULL, orientation = c("in", "out"), tol = 1e-6,
        scaling = TRUE, ...)

# S3 method for class 'dea_rts'
print(x, ...)
# S3 method for class 'dea_rts'
summary(object, ...)
# S3 method for class 'dea_rts'
plot(x, ...)
```

## Arguments

- x, y, data:

  Inputs and outputs, in any of the forms accepted by
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md). For
  the `print` method, an object of class `"dea_rts"`.

- orientation:

  `"in"` or `"out"`, as in
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md).

- tol:

  How close two efficiency scores must be to count as equal. The
  classification is a comparison of three linear-programming optima, so
  it needs a tolerance; `1e-6` is loose relative to the solver and tight
  relative to any economically meaningful difference.

- scaling:

  As in [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md).

- object:

  An object of class `"dea_rts"`.

- ...:

  In the methods, ignored. In the fitting functions, not used: present
  only so that arguments written for another DEA package – `RTS`,
  `ORIENTATION`, `SLACK`, `W` from Benchmarking, `model` from rDEA,
  `maxslack` from deaR – stop with an error that gives this package's
  spelling, rather than R's bare “unused argument”.

## Value

An object of class `"dea_rts"` whose `table` component is a data frame
with one row per DMU and columns `dmu`, `crs`, `vrs`, `nirs`,
`scale_eff`, `rts` (one of `"irs"`, `"crs"`, `"drs"`) and
`sum_lambda_crs`.

## Details

Scale efficiency is \\SE = \theta\_{CRS}/\theta\_{VRS}\\ under an input
orientation and \\\phi\_{VRS}/\phi\_{CRS}\\ under an output orientation,
so it lies in \\(0, 1\]\\ either way. It is 1 when the DMU operates at
the most productive scale size, and the shortfall is the part of its
distance to the constant-returns frontier that comes from being the
wrong *size* rather than from being badly run.

The classification uses the non-increasing technology, which permits
scaling a reference point down but not up. A DMU in the
increasing-returns region is smaller than the most productive scale
size, so the constant-returns frontier above it is reached by scaling
its peer *down* – which the non-increasing technology permits, and there
it coincides with the constant-returns frontier. A DMU in the
decreasing-returns region would need its peer scaled *up*, which it
forbids, and there it coincides with the variable-returns frontier:
\$\$\theta\_{CRS} = \theta\_{VRS} \Rightarrow \mbox{constant
returns}\$\$ \$\$\theta\_{NIRS} = \theta\_{CRS} \ne \theta\_{VRS}
\Rightarrow \mbox{increasing returns}\$\$ \$\$\theta\_{NIRS} =
\theta\_{VRS} \ne \theta\_{CRS} \Rightarrow \mbox{decreasing
returns}\$\$ Note that the rule runs opposite to what the label
suggests: it is agreement with the *constant*-returns frontier that
marks the increasing-returns region.

The often-quoted alternative – read \\\sum\lambda\\ off the
constant-returns program and call it increasing below 1, decreasing
above – gives the same answer when that program has a unique optimum and
an arbitrary one when it does not, which is common. `sum_lambda_crs` is
reported so the two can be compared, but the verdict uses the rule
above.

**The orientation changes the answer, and is meant to.** Returns to
scale are a property of the frontier *point* a DMU is benchmarked
against, not of the DMU's own coordinates. An output-oriented projection
holds inputs fixed, so the verdict describes the DMU's own scale. An
input-oriented projection moves inputs down, and for a badly inefficient
DMU it can land below the most productive scale size even though the DMU
itself sits above it — so the same DMU can be classified decreasing by
the output sweep and increasing by the input one. Both are correct about
their own projection. Choose the orientation that matches the decision
being made, and do not read the two tables against each other row by
row.

These are point estimates from an estimator with a known bias, and the
classification inherits that: a DMU whose constant- and variable-returns
scores differ by 0.001 is classified with exactly the confidence of one
whose scores differ by 0.4. For a test of the sample as a whole, with a
p-value attached, see
[`dea_rts_test`](https://davidhbernstein.github.io/DEA/reference/dea_rts_test.md)
— and read its warning about the input orientation, which applies to the
`scale_eff` column here too.

## References

Coelli, T. J., Rao, D. S. P., O'Donnell, C. J. and Battese, G. E.
(1998). *An Introduction to Efficiency and Productivity Analysis*.
Springer.

Fare, R., Grosskopf, S. and Lovell, C. A. K. (1994). *Production
Frontiers*. Cambridge University Press.

Simar, L. and Wilson, P. W. (2002). Non-parametric tests of returns to
scale. *European Journal of Operational Research* 139, 115–132.

## See also

[`dea_rts_test`](https://davidhbernstein.github.io/DEA/reference/dea_rts_test.md)
for the bootstrap test,
[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md),
[`dea_boot`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md)

## Examples

``` r
sim <- dea_sim(80, p = 1, q = 1, returns = 0.7, seed = 2)
r <- dea_rts(sim$x, sim$y)
r
#> --- Returns to scale (input orientation) ---
#> DMUs: 80   inputs: 1   outputs: 1
#> 
#> classification
#> 
#> irs crs drs 
#>  36   1  43 
#> 
#> scale efficiency
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.3468  0.8256  0.8875  0.8490  0.9427  1.0000 
#> 
#> at most productive scale size (SE = 1): 1 of 80
head(r$table)
#>   dmu       crs       vrs      nirs scale_eff rts sum_lambda_crs
#> 1   1 0.6969786 0.8499655 0.6969786 0.8200081 irs      0.8200081
#> 2   2 0.7833319 0.8847105 0.8847105 0.8854104 drs      1.3241107
#> 3   3 0.2623600 0.6401145 0.2623600 0.4098642 irs      0.4098642
#> 4   4 0.6588503 0.8622126 0.6588503 0.7641391 irs      0.7641391
#> 5   5 0.4599563 0.5181030 0.4599563 0.8877699 irs      0.8877699
#> 6   6 0.7803195 0.9189091 0.9189091 0.8491803 drs      1.5058265
```
