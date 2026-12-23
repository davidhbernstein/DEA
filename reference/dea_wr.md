# Weight restrictions, assurance regions and the cone-ratio model

An unrestricted DEA score lets every DMU pick the prices that flatter it
most, including prices that value an input or an output at zero.
`dea_wr()` solves the radial model with the admissible weights
restricted: bounds on individual multipliers (Dyson and Thanassoulis
1988), bounds on their ratios — assurance regions (Thompson et al. 1986)
— and general linear inequalities (Wong and Beasley 1990). `dea_cone()`
is the cone-ratio model of Charnes et al. (1989), which needs no new
linear program at all.

## Usage

``` r
wr_bound(on = c("v", "u"), index, lower = NA, upper = NA)
wr_ratio(on = c("v", "u"), numerator, denominator, lower = NA, upper = NA)
wr_linear(v = NULL, u = NULL, type = c("<=", ">=", "="), rhs = 0)

dea_wr(x, y, restrictions, data = NULL,
       rts = c("vrs", "crs", "nirs", "ndrs"),
       orientation = c("in", "out"),
       scaling = TRUE,
       xref = NULL, yref = NULL, dataref = NULL)

dea_cone(x, y, A = NULL, B = NULL, data = NULL,
         rts = c("crs", "vrs", "nirs", "ndrs"),
         orientation = c("in", "out"),
         xref = NULL, yref = NULL, dataref = NULL, ...)
```

## Arguments

- on:

  Which family of weights the restriction is about: `"v"` for the
  inputs, `"u"` for the outputs.

- index, numerator, denominator:

  Column positions, counted within that family.

- lower, upper:

  Bounds. Give one or both.

- v, u:

  For `wr_linear()`, coefficient vectors on the input and the output
  weights, one entry per column; either may be `NULL`.

- type, rhs:

  The sense and right-hand side of the inequality.

- x, y, data, rts, orientation, scaling, xref, yref, dataref:

  As in [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md).

- restrictions:

  A restriction set built by the three constructors above and combined
  with [`c()`](https://rdrr.io/r/base/c.html), or `NULL` for none.

- A, B:

  Generator matrices for the admissible input and output weight cones,
  one row per generator and one column per input or output. Every entry
  must be zero or positive: each row is an admissible weight vector, and
  a negative entry would make the transformed data negative. `NULL`
  means the identity, which is no restriction.

- ...:

  Passed to
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md).

## Value

`dea_wr()` returns an object of class `c("dea_wr", "dea")` carrying
`eff`, the weights `v`, `u` and `u0`, and `status`. **It deliberately
carries no `lambda`, peers or slacks**; see **Details**. `dea_cone()`
returns an ordinary `"dea"` object, because it is an ordinary fit on
transformed data, with the generators recorded in `$cone`.

## Details

**The score comes from the multiplier program, and with restrictions the
two forms are no longer interchangeable.** Strong duality still holds,
but the dual of the restricted multiplier program is not the ordinary
envelopment program. It acquires one extra non-negative term per
restriction, entering the constraints in exactly the place a slack does:

\$\$X'\lambda + A_x z \le \theta x_o, \qquad Y'\lambda - A_y z \ge y_o,
\qquad z \ge 0.\$\$

Those \\Az\\ terms are the *residue*. They are not slacks and the
\\\lambda\\ beside them does not project the DMU onto a point of the
technology. So `dea_wr()` reports the score and the weights and nothing
else, and
[`peers()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
and
[`slacks()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
on the result raise an error explaining why rather than returning
something plausible. That is the reason this is a separate function and
not an argument to
[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md).

With `restrictions = NULL` the two forms can still be compared, and they
agree to solver precision; the package's tests assert it, because it is
what makes the restricted results believable.

**A restriction can only make a DMU look worse.** Shrinking the
admissible weight set shrinks the feasible region of a maximum, so the
input-oriented score falls; the output-oriented program is a minimum, so
its score rises. Either way the DMU loses ground. A restriction that
improved a score would mean a row written with the wrong sign.

**Restrictions are written in the caller's units.** The solver divides
every column by its mean, so the weight it reports applies to
\\x_i/s_i\\ and the caller's weight is \\v_i/s_i\\; the coefficients of
a restriction are divided by the same factors on the way in. Getting
that wrong would not error, it would quietly impose a different
restriction, so the tests require the restricted score to be identical
with `scaling` on and off.

**Restrictions can make the program infeasible**, and that is the one
place a DEA program here can be infeasible on ordinary data — ask for
weights no price vector satisfies and there is no answer. Those DMUs
come back `NA` with a warning that points at the restrictions rather
than at the data, because an unrestricted fit of the same data cannot
fail that way.

**The cone-ratio model needs no new program.** When the admissible
weights are polyhedral cones in *sum* form, \\V = \\A'\alpha : \alpha
\ge 0\\\\ and \\U = \\B'\gamma : \gamma \ge 0\\\\, substituting \\v =
A'\alpha\\ into \\v'x\\ gives \\\alpha'(Ax)\\, so the cone-ratio model
is exactly a CCR model on transformed data \\\tilde X = XA'\\, \\\tilde
Y = YB'\\ — and \\\alpha \ge 0\\ is what an ordinary DEA program already
imposes.

`dea_cone()` and `dea_wr()` are *not* wrappers for each other. A cone in
sum form becomes a set of inequalities only through its polar, which is
a separate computation and is not generally as small. Where the two can
be written both ways they agree, which the package's tests check on a
case where the restriction binds.

## References

Charnes, A., Cooper, W. W., Wei, Q. L. and Huang, Z. M. (1989). Cone
ratio data envelopment analysis and multi-objective programming.
*International Journal of Systems Science* 20, 1099–1118.

Dyson, R. G. and Thanassoulis, E. (1988). Reducing weight flexibility in
data envelopment analysis. *Journal of the Operational Research Society*
39, 563–576.

Thompson, R. G., Singleton, F. D., Thrall, R. M. and Smith, B. A.
(1986). Comparative site evaluations for locating a high-energy physics
lab in Texas. *Interfaces* 16, 35–49.

Wong, Y.-H. B. and Beasley, J. E. (1990). Restricting weight flexibility
in data envelopment analysis. *Journal of the Operational Research
Society* 41, 829–835.

## See also

[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md),
[`multipliers`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md),
[`dea_cross`](https://davidhbernstein.github.io/DEA/reference/dea_cross.md)

## Examples

``` r
sim <- dea_sim(40, p = 2, q = 2, seed = 3)

## An assurance region: neither input may be valued more than twice the other.
rs <- c(wr_ratio("v", 2, 1, lower = 0.5, upper = 2),
        wr_ratio("u", 2, 1, lower = 0.5, upper = 2))
rs
#> --- Weight restrictions (4) ---
#>   v[2]/v[1] <= 2
#>   v[2]/v[1] >= 0.5
#>   u[2]/u[1] <= 2
#>   u[2]/u[1] >= 0.5
fit <- dea_wr(sim$x, sim$y, rs, rts = "crs")
fit
#> --- DEA with weight restrictions (radial, input oriented, rts = crs) ---
#> DMUs: 40   inputs: 2   outputs: 2   restrictions: 4
#>   v[2]/v[1] <= 2
#>   v[2]/v[1] >= 0.5
#>   u[2]/u[1] <= 2
#>   u[2]/u[1] >= 0.5
#> 
#> efficiency
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.2953  0.6373  0.8258  0.7839  0.9603  1.0000 
#> 
#> on the restricted frontier: 6 of 40
#> 
#> No peers or slacks: with restrictions the envelopment dual carries a
#> residue term per restriction, so neither is the quantity it would be
#> in an unrestricted fit. ?dea_wr explains.

## Restricting the weights can only cost a DMU ground.
free <- dea(sim$x, sim$y, rts = "crs", slack = FALSE)
all(fit$eff <= free$eff + 1e-9)
#> [1] TRUE

## A floor under one weight, so no input can be valued at nothing.
dea_wr(sim$x, sim$y, wr_bound("v", 1, lower = 0.05), rts = "crs")
#> --- DEA with weight restrictions (radial, input oriented, rts = crs) ---
#> DMUs: 40   inputs: 2   outputs: 2   restrictions: 1
#>   v[1] >= 0.05
#> 
#> efficiency
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.3324  0.7245  0.8692  0.8244  0.9855  1.0000 
#> 
#> on the restricted frontier: 8 of 40
#> 
#> No peers or slacks: with restrictions the envelopment dual carries a
#> residue term per restriction, so neither is the quantity it would be
#> in an unrestricted fit. ?dea_wr explains.

## Any linear restriction: here the first input's weight may not exceed the
## second's (v1 - v2 <= 0).
dea_wr(sim$x, sim$y, wr_linear(v = c(1, -1), type = "<="), rts = "crs")
#> --- DEA with weight restrictions (radial, input oriented, rts = crs) ---
#> DMUs: 40   inputs: 2   outputs: 2   restrictions: 1
#>   linear
#> 
#> efficiency
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.3017  0.7042  0.8454  0.7989  0.9606  1.0000 
#> 
#> on the restricted frontier: 6 of 40
#> 
#> No peers or slacks: with restrictions the envelopment dual carries a
#> residue term per restriction, so neither is the quantity it would be
#> in an unrestricted fit. ?dea_wr explains.

## The cone-ratio model, as a transformation of the data.
A <- rbind(c(1, 0.4), c(0.3, 1))
dea_cone(sim$x, sim$y, A = A, rts = "crs")
#> --- Data envelopment analysis ---
#> model:       radial (Debreu-Farrell)
#> technology:  CRS, input orientation
#> DMUs: 40   inputs: 2   outputs: 2   (0.004 sec)
#> 
#> theta (input-oriented, 1 = on the frontier)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.3211  0.6867  0.8530  0.8070  0.9695  1.0000 
#> 
#> efficient DMUs: 7 of 40
```
