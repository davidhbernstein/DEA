# The hyperbolic graph measure of technical efficiency

The hyperbolic graph measure of Fare, Grosskopf and Lovell (1985): the
factor by which every input can be contracted while every output is
expanded by its reciprocal. It is what Benchmarking calls
`ORIENTATION = "graph"`, under every technology Benchmarking offers.

## Usage

``` r
dea_hyperbolic(x, y, data = NULL,
               rts = c("crs", "vrs", "nirs", "ndrs", "fdh"),
               slack = TRUE, peers = TRUE, scaling = TRUE,
               xref = NULL, yref = NULL, dataref = NULL, ...)
```

## Arguments

- x, y, data:

  Inputs and outputs, in any of the forms accepted by
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md).

- rts:

  Returns to scale: `"crs"` (by the square-root identity), `"vrs"`,
  `"nirs"` and `"ndrs"` (by bisection), or `"fdh"` (by enumeration). See
  Details.

- slack:

  Compute the second-stage slacks at the hyperbolic projection. With
  `FALSE`, `efficient` is `eff == 1`.

- peers:

  Keep the intensity matrix `lambda`.

- scaling:

  Rescale columns before solving, as in
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md).

- xref, yref, dataref:

  An external reference set, as in
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md). It
  may have a different number of DMUs from `x`.

- ...:

  Not used. An argument from another DEA package is refused with the
  spelling to use here.

## Value

An object of class `c("dea_hyperbolic", "dea")` with
`model = "hyperbolic"` and `orientation = "graph"`, so that `print`,
`summary`,
[`efficiency`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md),
[`peers`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md),
[`slacks`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md),
`fitted` and `plot` work as for
[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md). The
fields are those of
[`dea()`](https://davidhbernstein.github.io/DEA/reference/dea.md), with:

- eff:

  \\\delta\\, in \\(0, 1\]\\ when the reference set contains the DMU; 1
  is on the frontier and smaller is worse. Against an external reference
  set a DMU outside that technology scores above 1.

- theta:

  Under `rts = "crs"`, the input-oriented radial score that \\\delta\\
  is the square root of; `NULL` under the other technologies, where no
  such identity holds.

- lambda, slack_x, slack_y, sum_lambda:

  At the hyperbolic projection \\(\delta x, y / \delta)\\. Under
  `"crs"`, the radial solution divided by \\\delta\\; under the others,
  the intensities that leave the largest total slack there, the second
  stage of
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md) at
  that point.

- efficient:

  \\\delta = 1\\ and no slack at the projection. It is the
  Pareto-efficient set, the same as
  [`dea()`](https://davidhbernstein.github.io/DEA/reference/dea.md)'s
  under the same `rts` (see Details).

- status:

  0 when solved. Under the bisection, 2 for a DMU that no \\\delta\\
  puts in the technology (it makes an output no reference DMU without
  its zero inputs makes), with `eff` `NA`; other codes are lpSolve's,
  for a program that failed after every retry.

## Details

For a DMU \\(x, y)\\ and technology \\T\\, \$\$\delta(x, y) = \min \\
\delta \> 0 : (\delta x, y / \delta) \in T \\.\$\$ Inputs and outputs
move together, by the same proportion in opposite directions, which is
what a radial measure cannot do and a directional distance does
additively
([`dea_ddf`](https://davidhbernstein.github.io/DEA/reference/dea_ddf.md)
with `direction = "both"`).

**Under constant returns it is the square root of the input-oriented
score.** \\T\\ is a cone, so \\(\delta x, y / \delta) \in T\\ exactly
when \\(\delta^2 x, y) \in T\\, and the least such \\\delta^2\\ is the
input-oriented score \\\theta\\: \\\delta = \sqrt{\theta}\\. The same
rescaling carries the rest of the solution over: an intensity vector
\\\lambda\\ attaining \\\theta\\ gives \\\lambda / \delta\\ attaining
\\\delta\\, and the slacks at the projection are the radial slacks
divided by \\\delta\\. So the efficient DMUs, the peers and the status
codes are exactly those of `dea(x, y, rts = "crs", orientation = "in")`,
and that is how it is computed: no new program is solved.

**Under `"vrs"`, `"nirs"` and `"ndrs"` it is not a linear program**,
because \\y / \delta\\ enters the output constraints. It is solved by
bisection on \\\delta\\, as Benchmarking does. Feasibility is monotone –
if \\(\delta x, y / \delta)\\ is in \\T\\, so is the point for any
larger \\\delta\\, by free disposability – so the feasible \\\delta\\
form a half-line and bisection closes on its end. Each step asks whether
\\(\delta x, y / \delta)\\ is in \\T\\ through the input-oriented radial
program at that point (in \\T\\ exactly when its score is at most 1),
because an optimum is accurate to rounding where a feasibility verdict
is only as sharp as the solver's tolerance. The bracket starts from
\\\sqrt{\theta\_{crs}}\\, which bounds \\\delta\\ from below because
every technology here lies inside the cone, and stops at a relative
width of \\10^{-10}\\, about 33 steps; the reported \\\delta\\ is the
feasible end. Which DMUs score exactly 1 is not left to the bisection:
\\\delta = 1\\ exactly when the DMU is on the weak frontier in either
direction, input score 1 or output score 1, and that is read from
[`dea()`](https://davidhbernstein.github.io/DEA/reference/dea.md)'s
radial scores.

The alternative, the linearisation of Fare, Grosskopf and Zaim (2002),
replaces \\y / \delta\\ by its first-order expansion \\y (2 - \delta)\\
around \\\delta = 1\\. Since \\2 - \delta \le 1 / \delta\\, it loosens
the output constraints and reports a smaller \\\delta\\ than the exact
one, by more the further a DMU is from the frontier, so it is not used.

**Under `"fdh"` it is computed by enumeration**, as
[`dea()`](https://davidhbernstein.github.io/DEA/reference/dea.md)
computes FDH: \\(\delta x, y / \delta)\\ is in the free disposal hull
when one reference DMU \\j\\ has \\x_j \le \delta x\\ and \\y_j \ge y /
\delta\\, so \\\delta = \min_j \max(\max_i x\_{ij} / x_i, \max_r y_r /
y\_{rj})\\. That is exact.

**Benchmarking reports this measure floored at 0.1.** Its bisection
starts there, so a true \\\delta\\ below 0.1 comes back as 0.1; this
function has no floor. Under `"fdh"` with ties in the data, Benchmarking
0.33 can also report a score above the free disposal hull's own minimum:
on integer data in the tests it gives 1 for a DMU whose \\\delta\\ is
3/4. This function enumerates the reference DMUs, as above, and agrees
with that minimum.

**Conventions.** \\\delta\\ is on the input side's scale: the projection
uses \\\delta\\ times the inputs and \\1/\delta\\ times the outputs.
Benchmarking reports the same number. Some texts report \\1/\delta \ge
1\\ instead.

## References

Fare, R., Grosskopf, S. and Lovell, C. A. K. (1985). *The Measurement of
Efficiency of Production*. Kluwer-Nijhoff, Boston.

Fare, R., Grosskopf, S. and Zaim, O. (2002). Hyperbolic efficiency and
return to the dollar. *European Journal of Operational Research* 136,
671–679.

## See also

[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md),
[`dea_ddf`](https://davidhbernstein.github.io/DEA/reference/dea_ddf.md),
[`efficiency`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)

## Examples

``` r
sim <- dea_sim(60, p = 2, q = 1, seed = 1)

fit <- dea_hyperbolic(sim$x, sim$y)
fit
#> --- Data envelopment analysis ---
#> model:       hyperbolic graph (Fare, Grosskopf and Lovell 1985)
#> technology:  CRS, graph orientation (inputs and outputs together)
#> DMUs: 60   inputs: 2   outputs: 1   (0.012 sec)
#> 
#> delta (inputs times delta, outputs divided by delta; 1 = on the frontier)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.6195  0.8114  0.9079  0.8850  0.9702  1.0000 
#> 
#> efficient DMUs: 7 of 60

## The identity that defines it under constant returns.
radial <- dea(sim$x, sim$y, rts = "crs", orientation = "in")
max(abs(fit$eff - sqrt(radial$eff)))
#> [1] 0

## The projection contracts inputs and expands outputs by the same factor.
head(cbind(delta = fit$eff, fitted(fit)), 3)
#>       delta       x1       x2       y1
#> 1 1.0000000 1.265509 1.912876 1.500765
#> 2 0.9348923 1.282788 1.209380 1.223025
#> 3 0.8899762 1.399802 1.298534 1.324192

## Variable returns, by bisection: never below the constant-returns score,
## and the same efficient set as dea().
vfit <- dea_hyperbolic(sim$x, sim$y, rts = "vrs")
summary(vfit$eff - fit$eff)
#>     Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
#> 0.000000 0.001189 0.004037 0.023666 0.026008 0.219299 
identical(vfit$efficient, dea(sim$x, sim$y, rts = "vrs")$efficient)
#> [1] TRUE
```
