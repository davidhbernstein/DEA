# Directional distance function

The directional technology distance function of Chambers, Chung and Fare
(1996): the number of units of a chosen direction vector by which a DMU
could move toward the frontier, contracting inputs and expanding outputs
at the same time.

## Usage

``` r
dea_ddf(x, y, data = NULL,
        direction = c("both", "in", "out", "unit", "mean", "range"),
        rts = c("vrs", "crs", "nirs", "ndrs"),
        slack = TRUE, peers = TRUE, scaling = TRUE,
        xref = NULL, yref = NULL, dataref = NULL, ...)
```

## Arguments

- x, y, data:

  Inputs and outputs, in any of the forms accepted by
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md).
  Unlike the other models here, values may be zero or negative.

- direction:

  The direction \\g = (g_x, g_y)\\ along which distance is measured. One
  of

  `"both"`

  :   \\g = (x_o, y_o)\\, each DMU's own data. The default.

  `"in"`

  :   \\g = (x_o, 0)\\; then \\\beta = 1 - \theta\\.

  `"out"`

  :   \\g = (0, y_o)\\; then \\\beta = \phi - 1\\.

  `"unit"`

  :   \\g = (1, \ldots, 1)\\, one unit of every variable.

  `"mean"`

  :   the sample mean of each variable, the same for all DMUs.

  `"range"`

  :   \\g_o = (x_o - \min x, \max y - y_o)\\, the vector from the DMU to
      the technology's ideal point. This is the **range directional
      model** of Portela, Thanassoulis and Simpson (2004); see ‘The
      range directional model’ below. The minimum and maximum are taken
      over the *reference* set, unlike `"mean"`, which uses the
      evaluated set.

  Or a numeric vector of length `p + q` giving one fixed direction,
  inputs first; or a `n` by `p + q` matrix giving one per DMU. Names (or
  column names) that are the input and output names in any order are
  matched by name; names that match only some of them are an error.

- rts:

  Returns to scale, as in
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md).

- slack:

  Run the second-stage slack program from the directional projection, as
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md) does
  from the radial one. With slacks, `efficient` is Pareto-Koopmans
  efficiency, as in every other model here; without them it is \\\beta =
  0\\ alone. See ‘Value’.

- peers, scaling, xref, yref, dataref:

  As in [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md).

- ...:

  Not used. Present only so that arguments written for another DEA
  package – `RTS`, `ORIENTATION`, `SLACK`, `DUAL`, `DIRECT`, `XREF` from
  Benchmarking, `model` from rDEA, `maxslack` or `dmu_ref` from deaR –
  stop with an error that gives this package's spelling, rather than R's
  bare “unused argument”.

## Value

An object of class `"dea"` with `model = "ddf"`. Note that `eff` (also
available as `beta`) measures *inefficiency*: **0 is on the frontier and
larger is worse**, the reverse of every other model in this package. The
direction actually used is returned in `g`.

With `slack = TRUE` (the default) the slack left at the directional
projection \\(x_o - \beta g_x, y_o + \beta g_y)\\ is returned in
`slack_x` and `slack_y`, in the data's units, and `fitted` moves along
\\g\\ and then by the slacks. `efficient` is then Pareto-Koopmans
efficiency: \\\beta = 0\\ *and* no slack left. `weak_efficient` is
\\\beta = 0\\ alone, which a DMU on a vertical or horizontal face of the
frontier satisfies while still dominated in a variable \\g\\ does not
move. Before 1.2.0, `efficient` was `weak_efficient`; it still is under
`slack = FALSE`. The slacks are maximised in mean-scaled units, as in
[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md), so
where the maximum-slack point is not unique they can differ from
`Benchmarking::dea.direct(SLACK = TRUE)`, which maximises in the data's
units; `efficient` does not. With `direction = "in"` or `"out"`,
`efficient` equals
[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md)'s in
that orientation.

A DMU whose program does not solve is reported as `NA` with a warning,
and its `status` says which kind of failure it was: 2 for an infeasible
program, anything other than 0 or 1 for a numerical one. Infeasibility
is reachable in ordinary use — `direction = "in"` holds \\g_y\\ at zero,
so a DMU whose outputs exceed everything the reference set can produce
has no feasible point at all.

## Details

**Why not just use a radial measure.** Three reasons, in order of how
often they bite.

Inputs and outputs move together. A radial measure has to pick a side;
`"both"` contracts inputs and expands outputs at once, which is what
most efficiency questions actually ask.

Zeros and negatives are fine. \\\beta\\ is an additive contraction, so
nothing is divided by a DMU's own level. A zero output leaves the radial
output score undefined and the slacks-based measure undefined; here it
is just a number. Net income, net exports and abatement credits can be
negative, and the directional distance function is the standard way to
handle them.

The direction is visible. A radial model also chooses a direction; it
simply does not say which.

**Units.** \\\beta\\ is scale invariant when \\g\\ is proportional to
the DMU's own data and is *not* when \\g\\ is fixed, since doubling an
input's units halves the \\\beta\\ needed to move one unit of \\g\\.
That is a property of the estimand rather than a defect, but a fixed
direction must be stated in the same units as the data. Internal
rescaling is applied to the direction as well, so the reported \\\beta\\
is the one the caller's units imply.

**No common ratio scale.**
[`efficiency`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)`(fit, "score")`
refuses to convert \\\beta\\ to a \\(0, 1\]\\ score for a direction that
is not purely input or purely output, because no such conversion exists.

**The range directional model.** `direction = "range"` is the model of
Portela, Thanassoulis and Simpson (2004). The direction is the vector
from each DMU to the *ideal point* of the reference set — the corner of
its bounding box that is best in every coordinate at once — so \\\beta\\
reads as the fraction of the distance to that point the DMU could
travel. Two properties follow, and both are `rts = "vrs"` properties.

\\\beta\\ lies in \\\[0, 1\]\\. Under variable returns \\X'\lambda\\ is
a convex combination of the reference inputs and so cannot fall below
their minimum, which forces \\\beta \le 1\\; the same argument applies
on the output side. The bound also held under every cone tested here,
but the elementary argument does not cover them, so it is stated for
what it is proved for.

\\\beta\\ is translation invariant, which is the reason to use this
model at all. Adding a constant to a column leaves \\g\\ unchanged,
since it is a difference of two values in that column, and shifts both
sides of the constraint by \\t \sum \lambda\\ — equal only when \\\sum
\lambda = 1\\. So negative inputs or outputs need no translation before
fitting, and the answer does not depend on one. Under a cone this fails,
and by a wide margin rather than subtly.

The range is taken over the *reference* set, because it is the reference
DMUs that span the technology and the \\\[0, 1\]\\ bound is a statement
about that technology. With a separate `xref`/`yref` an evaluated DMU
can lie outside that set's box; a direction component that would point
backwards is clamped to zero, with a warning, since a coordinate already
better than anything in the technology has no room to improve. A DMU
that attains the best value in *every* input and output is the ideal
point itself: its direction is zero, its \\\beta\\ is 0, no program is
solved — it would be unbounded, not infeasible — and its peers are
reported as `NA`, with a warning.

[`dea_profit`](https://davidhbernstein.github.io/DEA/reference/dea_cost.md)
takes the same argument, but has no answer at such a DMU: the Nerlovian
measure divides the profit gap by \\w'g_x + r'g_y\\, which is zero
there.

## References

Chambers, R. G., Chung, Y. and Fare, R. (1996). Benefit and distance
functions. *Journal of Economic Theory* 70, 407–419.

Chung, Y. H., Fare, R. and Grosskopf, S. (1997). Productivity and
undesirable outputs: a directional distance function approach. *Journal
of Environmental Management* 51, 229–240.

Portela, M. C. A. S., Thanassoulis, E. and Simpson, G. (2004). Negative
data in DEA: a directional distance approach applied to bank branches.
*Journal of the Operational Research Society* 55, 1111–1121.

## See also

[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md),
[`dea_sbm`](https://davidhbernstein.github.io/DEA/reference/dea_sbm.md)

## Examples

``` r
sim <- dea_sim(60, p = 2, q = 1, seed = 1)

dea_ddf(sim$x, sim$y, direction = "both", rts = "vrs")
#> --- Data envelopment analysis ---
#> model:       directional distance (Chambers-Chung-Fare 1996)
#> technology:  VRS, direction "both"
#> DMUs: 60   inputs: 2   outputs: 1   (0.009 sec)
#> 
#> beta (INEFFICIENCY: 0 = on the frontier, larger is worse)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.0000  0.0197  0.0650  0.0957  0.1517  0.3682 
#> 
#> efficient DMUs: 10 of 60

## The radial models are the two one-sided directions.
b <- dea_ddf(sim$x, sim$y, direction = "in", rts = "vrs")
t <- dea(sim$x, sim$y, orientation = "in", rts = "vrs", slack = FALSE)
max(abs(b$beta - (1 - t$eff)))
#> [1] 7.873147e-13

## A fixed direction: one unit of every variable.
dea_ddf(sim$x, sim$y, direction = "unit", rts = "vrs")
#> --- Data envelopment analysis ---
#> model:       directional distance (Chambers-Chung-Fare 1996)
#> technology:  VRS, direction "unit"
#> DMUs: 60   inputs: 2   outputs: 1   (0.009 sec)
#> 
#> beta (INEFFICIENCY: 0 = on the frontier, larger is worse)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.0000  0.0268  0.0902  0.1272  0.1869  0.4710 
#> 
#> efficient DMUs: 10 of 60

## The range directional model: beta is the fraction of the distance to the
## ideal point, so it lies in [0, 1], and it survives data of either sign.
r <- dea_ddf(sim$x, sim$y, direction = "range", rts = "vrs")
range(r$beta)
#> [1] 0.000000 0.547417
shifted <- dea_ddf(sim$x - 3, sim$y - 1, direction = "range", rts = "vrs")
max(abs(shifted$beta - r$beta))    # translation invariant under vrs
#> [1] 1.314768e-12
```
