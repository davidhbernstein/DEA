# Simulate a technology with known efficiency, and the rate it can be estimated at

`dea_sim` draws a sample from a production technology whose distance
functions have a closed form, so that an estimator can be scored against
a truth written down before it ran. `dea_rate` gives the rate at which
the DEA estimator can converge on such a design, expressed as the slope
of log mean squared error on log sample size.

## Usage

``` r
dea_sim(n, p = 1L, q = 1L, returns = 1, ineff = c("exp", "hnorm"),
        mean_ineff = 0.3, x_range = c(1, 2), seed = NULL,
        frontier = c("cobb", "ces", "facet"), frontier_par = NULL)

dea_rate(p, q, rts = c("vrs", "crs", "nirs", "ndrs", "fdh"),
         what = c("mse", "estimator"))

# S3 method for class 'dea_sim'
print(x, ...)
# S3 method for class 'dea_sim'
plot(x, ...)
```

## Arguments

- n:

  Number of DMUs.

- p, q:

  Numbers of inputs and outputs.

- returns:

  Elasticity of scale of the true frontier, in \\(0, 1\]\\. At 1 the
  technology is a cone, so a constant-returns fit is consistent; below 1
  it is strictly concave and a constant-returns fit is inconsistent by
  construction, which makes it a useful negative control.

- ineff:

  Distribution of the inefficiency term \\u \ge 0\\: exponential or
  half-normal. Both are parameterized so that \\E\[u\]\\ is
  `mean_ineff`, so the two designs are comparable.

- mean_ineff:

  \\E\[u\]\\.

- x_range:

  Support of each input, as two increasing positive numbers. Widening it
  downward matters for any estimand whose projection moves inputs down —
  see ‘Details’.

- frontier:

  Shape of the true frontier: `"cobb"` the Cobb-Douglas aggregate
  (smooth and strictly concave; the default and the original), `"ces"` a
  CES aggregate whose curvature `frontier_par` sets, or `"facet"` a
  piecewise-linear frontier with `frontier_par` facets. All three are
  homogeneous of degree `returns` and all agree on the diagonal, \\f(c,
  \ldots, c) = c^r\\, so `returns` means the same thing across them. See
  **Frontier geometry** below.

- frontier_par:

  The shape's one parameter, or `NULL` for its default. For `"ces"` it
  is \\\rho \le 1\\ (default `0.5`); for `"facet"` the number of facets,
  at least 2 (default `3`). Refused for `"cobb"`, which has no free
  parameter.

- seed:

  Integer seed. The caller's random-number stream is restored
  afterwards.

- rts:

  Returns-to-scale assumption of the estimator whose rate is wanted.

- what:

  `"mse"` returns the slope for mean squared error; `"estimator"`
  returns it for the estimator itself, which is half as steep.

- x:

  An object of class `"dea_sim"`.

- ...:

  Ignored.

## Value

`dea_sim` returns an object of class `"dea_sim"`: a list with `x` and
`y` (matrices), `data` (both as one data frame), `theta` and `phi` (the
true input- and output-oriented Farrell efficiencies), `u`, `frontier`
and `design`. A `frontier = "facet"` design also carries `facet`, the
index of the facet each DMU sits under, and `facet_normals`; for the
other shapes both are `NULL`.

`dea_rate` returns a single negative number.

## Details

**The design.** Inputs are uniform on `x_range`\\^p\\, by default \\\[1,
2\]^p\\. The frontier is the Cobb-Douglas aggregate \\f(x) = \prod_j
x_j^{r/p}\\ with \\r =\\ `returns`, and the output set at \\x\\ is the
non-negative part of the ball of radius \\f(x)\\: \$\$T = \\(x, y) :
\\y\\ \le f(x)\\.\$\$ This is a genuine production technology in the
sense DEA assumes – \\f\\ is concave for \\r \le 1\\ so \\T\\ is convex,
both \\f\\ and the norm are monotone so \\T\\ is freely disposable, and
at \\r = 1\\ it is a cone. Setting \\\\y\\ = f(x)e^{-u}\\ then gives
\$\$\phi = f(x)/\\y\\ = e^{u}, \qquad \theta = e^{-u/r},\$\$ the second
because scaling every input by \\\theta\\ scales \\f\\ by
\\\theta^{r}\\. With \\q \> 1\\ the direction of \\y\\ within the ball
is drawn uniformly and independently of \\u\\, so the output mix carries
no information about efficiency; fixing it instead would put every DMU
on one ray, and a \\q\\-output problem on a single ray is a one-output
problem wearing \\q\\ columns.

**Frontier geometry.** A convergence rate is a claim about a class of
technologies, and one member of that class cannot confirm it, so the
shape of \\f\\ is an argument. Changing it costs nothing, which is not
obvious: both closed forms above survive *any* change of shape provided
\\f\\ stays homogeneous of degree \\r\\, because \$\$\theta = \min\\t :
f(tx) \ge \\y\\\\ = \min\\t : t^{r} f(x) \ge f(x)e^{-u}\\ =
e^{-u/r},\$\$ which uses homogeneity and nothing else — not smoothness,
not strict concavity, and nothing Cobb-Douglas — while \\\phi =
f(x)/\\y\\\\ holds for any \\f\\ whatever. So each shape below is built
homogeneous of degree `returns` and its truth needs no re-derivation:

- `"cobb"`:

  \\f(x) = (\prod_j x_j)^{r/p}\\. Smooth and strictly concave.

- `"ces"`:

  \\f(x) = ((1/p)\sum_j x_j^{\rho})^{r/\rho}\\. Nests the others: \\\rho
  \to 0\\ *is* Cobb-Douglas, \\\rho = 1\\ is an arithmetic mean and so a
  flat frontier, and \\\rho \to -\infty\\ is Leontief \\\min_j x_j\\. So
  \\\rho\\ moves curvature continuously. \\\rho \> 1\\ is refused rather
  than clamped: it makes \\f\\ convex, so \\T\\ is not convex and a
  variable-returns estimator converges to the convex hull of \\T\\
  instead of to \\T\\. The `theta` returned would still be the true
  distance and would no longer be the estimand, so the design would
  quietly score the estimator against the wrong number.

- `"facet"`:

  \\f(x) = (\min_k a_k'x / p)^{r}\\ over `frontier_par` facets.
  Piecewise linear, which is the shape a DEA hull can represent exactly,
  and the shape with flat faces, so the optimal face need not be a point
  and the projection need not be unique. The normals are
  *deterministic*: drawn from the random stream they would move with
  `seed`, and “the same geometry at two sample sizes” — which any rate
  study depends on — would be false. Each is scaled to sum to \\p\\, so
  every facet passes through the diagonal ray and the frontier is a fan
  of flat faces meeting along it.

At \\p = 2\\ the scaled normals are collinear, and a minimum of
\\a_k'x\\ over collinear \\a_k\\ is always attained at an endpoint, so
exactly two facets can ever bind however many are asked for; more than
two at \\p = 2\\ is refused for that reason. At \\p \ge 3\\ interior
facets do bind, and the returned `facet` says which, so a design whose
geometry is simpler than it claims can be seen rather than assumed.

**`theta` needs care, and `x_range` is why it is an argument.** `theta`
is the distance to the technology as defined for *all* \\x \> 0\\, and
reaching it means scaling inputs down — for an inefficient DMU, below
\\\min(x)\\. A variable-returns hull cannot extrapolate there, so on the
default support it does not estimate `theta` consistently however large
the sample: the mean squared error hits a floor and a log-log sweep
produces a slope near zero. That is a property of the estimand, not a
bug. Three ways out: use `phi`, since outputs expand at fixed \\x\\ and
stay inside the support; fit `rts = "crs"` against `theta` on a
`returns = 1` design, where the technology is a cone and can be scaled
without bound; or widen `x_range` downward so the sample has room
beneath the points being scored. The same applies to the directional
distance function's two-sided direction, which also moves inputs down.

**The rate.** DEA is consistent but not root-\\n\\ consistent, and the
rate worsens with every variable added. For the radial estimator with
\\p\\ inputs and \\q\\ outputs, \$\$\|\hat\theta - \theta\| =
O_p(n^{-2/(p+q+1)})\$\$ under variable returns (Kneip, Park and Simar
1998), \\O_p(n^{-2/(p+q)})\\ under constant returns (Park, Jeong and
Simar 2010), and \\O_p(n^{-1/(p+q)})\\ for the free disposal hull (Park,
Simar and Weiner 2000). Squaring doubles the exponent, so regressing log
mean squared error on log \\n\\ over a grid of sample sizes has slope
\\-4/(p+q+1)\\, \\-4/(p+q)\\ and \\-2/(p+q)\\ respectively. That number,
not \\-1\\, is the benchmark: the familiar root-\\n\\ slope is reached
only at \\p + q = 3\\ under variable returns, and at \\p + q = 8\\ the
slope is \\-4/9\\, so a hundredfold increase in sample size buys about a
factor of 8 in mean squared error where a parametric estimator would buy
100.

These are worst-case rates over a class of technologies. On a frontier
that happens to be linear the estimator does better, so a slope
*steeper* than the target is not a defect; only a slope materially
flatter is.

## References

Kneip, A., Park, B. U. and Simar, L. (1998). A note on the convergence
of nonparametric DEA estimators for production efficiency scores.
*Econometric Theory* 14, 783–793.

Park, B. U., Jeong, S.-O. and Simar, L. (2010). Asymptotic distribution
of conical-hull estimators of directional edges. *The Annals of
Statistics* 38, 1320–1340.

Park, B. U., Simar, L. and Weiner, C. (2000). The FDH estimator for
productivity efficiency scores. *Econometric Theory* 16, 855–877.

Simar, L. and Wilson, P. W. (2015). Statistical approaches for
non-parametric frontier models: a guided tour. *International
Statistical Review* 83, 77–110.

## See also

[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md),
[`dea_boot`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md)

## Examples

``` r
sim <- dea_sim(200, p = 1, q = 1, returns = 1, seed = 1)
sim
#> --- Simulated DEA design ---
#> n = 200   inputs = 1   outputs = 1   elasticity of scale = 1
#> input support: [1, 2]
#> frontier shape: Cobb-Douglas (smooth, strictly concave)
#> inefficiency: exp, E[u] = 0.3
#> true input efficiency theta:  0.1497 / 0.7993 / 0.9995   (min / median / max)
#> attainable MSE slope, vrs: -1.333   crs: -2

## A constant-returns fit recovers the truth on a constant-returns design.
fit <- dea(sim$x, sim$y, rts = "crs", orientation = "in", slack = FALSE)
c(bias = mean(fit$eff - sim$theta), rmse = sqrt(mean((fit$eff - sim$theta)^2)))
#>         bias         rmse 
#> 0.0003914984 0.0004010726 

## What the rate ought to be, here and in a bigger problem.
dea_rate(1, 1, "crs")
#> [1] -2
dea_rate(4, 4, "vrs")
#> [1] -0.4444444
```
