# Slacks-based measure of efficiency

Tone's (2001) slacks-based measure: a non-radial efficiency score that
is 1 if and only if the DMU is Pareto-Koopmans efficient, units
invariant, and monotone in every input and output slack.

## Usage

``` r
dea_sbm(x, y, data = NULL,
        rts = c("vrs", "crs", "nirs", "ndrs"),
        orientation = c("none", "in", "out"),
        peers = TRUE, scaling = TRUE,
        xref = NULL, yref = NULL, dataref = NULL,
        super = FALSE, ...)
```

## Arguments

- x, y, data:

  Inputs and outputs, in any of the forms accepted by
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md). Every
  value must be strictly positive: the measure divides each slack by the
  DMU's own level.

- rts:

  Returns to scale, as in
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md). There
  is no `"fdh"` option – the measure is defined on a convex technology.

- orientation:

  `"none"` (the default) scores input and output slack together, as a
  ratio; `"in"` scores input slack only and `"out"` output slack only.
  All three return a score in \\(0, 1\]\\.

- peers, scaling, xref, yref, dataref:

  As in [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md).

- super:

  If `TRUE`, each efficient DMU is scored by Tone's (2002) slacks-based
  super-efficiency instead of 1; see the section below. Not available
  with an external reference set, as for
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md).

- ...:

  Not used. Present only so that arguments written for another DEA
  package – `RTS`, `ORIENTATION`, `SLACK`, `DUAL`, `DIRECT`, `XREF` from
  Benchmarking, `model` from rDEA, `maxslack` or `dmu_ref` from deaR –
  stop with an error that gives this package's spelling, rather than R's
  bare “unused argument”.

## Value

An object of class `"dea"`, with the same components as
[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md)'s return
value; `eff` holds \\\rho\\ and `model` is `"sbm"`. Slacks are always
computed. `efficient` is Pareto-Koopmans efficiency: the same thing as
`eff == 1` for the non-oriented measure, and stricter for an oriented
one, which can score 1 while slack remains on the side it does not
measure. For an oriented fit the DMUs scoring 1 are checked against the
non-oriented measure, and only the slacks on the measured side are
reported. With `super = TRUE`, `super_status` holds the lpSolve status
of each efficient DMU's super-efficiency program (`NA` for the others),
and `efficient` still refers to the ordinary measure.

## Details

The non-oriented measure is \$\$\rho = \frac{1 - (1/p)\sum_i
s_i^-/x\_{io}}{1 + (1/q)\sum_r s_r^+/y\_{ro}}\$\$ minimized over the
technology. It answers a different question from the radial score: not
“by what common factor can every input be cut” but “what fraction of
each input is being wasted”. The two coincide only when no slack remains
at the radial projection, and \\\rho \le \theta\\ always.

**The fractional program is solved exactly.** A ratio of linear forms is
not a linear program, and the Charnes-Cooper change of variable used
here – introduce \\t \> 0\\, substitute \\\Lambda = t\lambda\\ and \\S =
ts\\, and normalize the denominator to 1 – turns it into one without
approximation.

**The oriented measures are one-sided by construction.** \\\rho_I\\ sees
only input waste and \\\rho_O\\ only forgone output, so a DMU can score
1 on one of them while carrying slack on the other side. Use `"none"`
unless the orientation is a substantive assumption about what the DMU
controls.

**An external reference set can make the program infeasible.** The
balance constraints are equalities with non-negative slacks, so they
require some convex combination of the reference DMUs to weakly dominate
the evaluated point in every input *and* every output. A DMU scored
against its own sample dominates itself, so this is free; a point scored
against someone else's frontier may lie outside the estimated
technology, and then there is no solution. `dea_sbm()` reports `NA` and
warns, naming the cause.
[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md) has no
such problem — its radial score simply falls below 1 for a point outside
the technology — so use it when scoring out of sample.

**Zeros.** Because every slack is divided by the DMU's own level, a zero
input or output has no defined contribution. `dea_sbm()` stops rather
than substituting a small number, which would make the score depend on
the number chosen. Use
[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md), whose
radial score tolerates zeros, or
[`dea_ddf`](https://davidhbernstein.github.io/DEA/reference/dea_ddf.md),
whose additive measure never divides by the data.

## The Russell measure

The oriented Russell measure of Fare and Lovell (1978) is the oriented
SBM, so it needs no function of its own. The input measure cuts each
input by its own factor \\\theta_i \le 1\\ and averages them, \\\min\\
(1/p)\sum_i \theta_i\\ subject to \\\sum_j \lambda_j x\_{ij} \le
\theta_i x\_{io}\\ and \\\sum_j \lambda_j y\_{rj} \ge y\_{ro}\\. Writing
\\\theta_i = 1 - s_i^-/x\_{io}\\ turns this into the input-oriented SBM
program, so \$\$\mathrm{Russell}\_I = \rho_I, \qquad \mathrm{Russell}\_O
= 1/\rho_O,\$\$ where the output measure \\\max\\ (1/q)\sum_r \phi_r\\,
with \\\phi_r = 1 + s_r^+/y\_{ro} \ge 1\\, is reported on the scale of
[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md)'s output
score rather than SBM's \\(0, 1\]\\. Both identities are pinned in the
tests to `npsf::tenonradial` and `deaR::model_nonradial`, which agree
with `dea_sbm()` to \\10^{-11}\\. With a single input (output) the input
(output) measure is also the radial score.

The factors themselves come from the slacks:
`1 - slacks(fit)[, "sx_x1"] / x[, 1]` is \\\theta_1\\ at one optimum.
They need not be unique, so other software can report different factors
with the same average.

Two further points. npsf accepts a zero input (its help speaks of
reducing each positive input), while `dea_sbm()` refuses zeros, for the
reason under Zeros above. And the non-oriented, or graph, Russell
measure is a nonlinear program that `dea_sbm()` does not solve; its
linear version, the enhanced Russell measure of Pastor, Ruiz and Sirvent
(1999), is the non-oriented SBM computed with `orientation = "none"`.

## Super-efficiency

With `super = TRUE` an efficient DMU \\o\\ is removed from the reference
set and scored by how far it would have to move – inputs up, outputs
down – to enter the technology of the others (Tone 2002): \$\$\delta =
\min \frac{(1/p)\sum_i \bar x_i / x\_{io}}{(1/q)\sum_r \bar y_r /
y\_{ro}}\$\$ over points \\(\bar x, \bar y)\\ with \\\bar x \ge x_o\\
and \\0 \le \bar y \le y_o\\ that a combination of the other DMUs
reaches, under the same returns to scale. \\\delta \ge 1\\, and larger
means the DMU stands further beyond the others. `orientation = "in"`
holds \\\bar y = y_o\\ and scores only the numerator; `"out"` holds
\\\bar x = x_o\\, and \\\delta\\ is the reciprocal of the largest
denominator. The program is linearised exactly, as the ordinary
non-oriented measure is.

Inefficient DMUs keep their ordinary score, as with `dea(super = TRUE)`,
so `eff` ranks every DMU on one scale. The non-oriented program always
has a solution; an oriented one under a technology other than `"crs"`
may not, when no combination of the others can be reached by moving one
side only. Such a DMU's score is `NA` with a warning.

On Tone's six power plants, and on simulated data in every orientation
under `"crs"` and `"vrs"`, the scores agree with
`deaR::model_sbmsupereff` to \\10^{-10}\\, with the same DMUs left
without a score.

## References

Fare, R. and Lovell, C. A. K. (1978). Measuring the technical efficiency
of production. *Journal of Economic Theory* 19, 150–162.

Pastor, J. T., Ruiz, J. L. and Sirvent, I. (1999). An enhanced DEA
Russell graph efficiency measure. *European Journal of Operational
Research* 115, 596–607.

Tone, K. (2001). A slacks-based measure of efficiency in data
envelopment analysis. *European Journal of Operational Research* 130,
498–509.

Tone, K. (2002). A slacks-based measure of super-efficiency in data
envelopment analysis. *European Journal of Operational Research* 143,
32–41.

## See also

[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md),
[`dea_ddf`](https://davidhbernstein.github.io/DEA/reference/dea_ddf.md)

## Examples

``` r
sim <- dea_sim(60, p = 2, q = 1, seed = 1)

rho <- dea_sbm(sim$x, sim$y, rts = "vrs")
rho
#> --- Data envelopment analysis ---
#> model:       slacks-based measure (Tone 2001)
#> technology:  VRS, non-oriented
#> DMUs: 60   inputs: 2   outputs: 1   (0.004 sec)
#> 
#> rho (1 = Pareto-Koopmans efficient)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.3856  0.6841  0.8401  0.8016  0.9514  1.0000 
#> 
#> efficient DMUs: 10 of 60

## rho <= theta, with equality exactly where the radial projection leaves no
## slack behind.
th <- dea(sim$x, sim$y, rts = "vrs", orientation = "in")
all(rho$eff <= th$eff + 1e-8)
#> [1] TRUE
identical(rho$eff == 1, unname(th$efficient))
#> [1] FALSE
```
