# Additive efficiency, and the weighted measures built on it

The additive model of Charnes, Cooper, Golany, Seiford and Stutz (1985):
maximize total slack over the technology, with no orientation and no
radial contraction. Available unweighted, or normalized as the Range
Adjusted Measure or the Measure of Inefficiency Proportions.

## Usage

``` r
dea_add(x, y, data = NULL,
        measure = c("ram", "mip", "unweighted"),
        rts = c("vrs", "crs", "nirs", "ndrs"),
        peers = TRUE, scaling = TRUE,
        xref = NULL, yref = NULL, dataref = NULL,
        super = FALSE, ...)
```

## Arguments

- x, y, data:

  Inputs and outputs, in any of the forms accepted by
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md).
  `measure = "mip"` additionally requires every value to be strictly
  positive, because it divides each slack by the DMU's own level.

- measure:

  Which weights the objective carries:

  `"ram"`

  :   Range Adjusted Measure (Cooper, Park and Pastor 1999). Each slack
      is divided by the range of its variable across the reference set,
      and by \\p + q\\. Units invariant, and under `rts = "vrs"` the
      reported score \\\rho = 1 - \mbox{objective}\\ lies in \\\[0,
      1\]\\, because no slack can exceed its variable's range. Under the
      other technologies a scaled peer can lie outside the observed
      ranges, so a score can fall below 0; `dea_add()` warns when one
      does. The default.

  `"mip"`

  :   Measure of Inefficiency Proportions. Each slack is divided by the
      evaluated DMU's own level of that variable, and by \\p + q\\.
      Units invariant, and at most 1 — but **not bounded below by 0**:
      an input slack cannot exceed the DMU's own input, so its term is
      capped, while an output slack has no such ceiling and a badly
      performing DMU can score negative. RAM is bounded on both sides,
      which is what it was designed for, and is the better default.

  `"unweighted"`

  :   The original 1985 model. Reported as the raw slack total, so **0
      is efficient and larger is worse** — and it carries the units of
      the data. See ‘Details’.

- rts:

  Returns to scale, as in
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md). There
  is no `"fdh"` option — the measure is defined on a convex technology.

- peers, scaling, xref, yref, dataref:

  As in [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md),
  except that `scaling` is ignored for `measure = "unweighted"`: that
  measure is defined on the caller's units, so rescaling the columns
  would change the answer rather than leave it alone.

- super:

  Also compute the additive super-efficiency of Du, Liang and Zhu
  (2010), returned as `super_eff`; `eff` and the rest of the fit are
  unchanged. Only with `measure = "mip"`, whose weights it uses, and
  only when the reference set is the evaluated set. See Details.

- ...:

  Not used. Present only so that arguments written for another DEA
  package – `RTS`, `ORIENTATION`, `SLACK`, `DUAL`, `DIRECT`, `XREF` from
  Benchmarking, `model` from rDEA, `maxslack` or `dmu_ref` from deaR –
  stop with an error that gives this package's spelling, rather than R's
  bare “unused argument”.

## Value

An object of class `"dea"` with `model = "additive"` and the chosen
`measure` recorded. `efficient` is the Pareto-Koopmans efficient set on
every scale. With `super = TRUE`, also:

- super_eff:

  Named numeric vector: the additive super-efficiency \\\delta \ge 1\\
  of each DMU, 1 for every DMU that is not extreme efficient. `Inf` if
  the move drives a projected output to zero or below.

- super_status:

  Integer lpSolve status of each DMU's super-efficiency program (0 =
  solved).

`super` stays `FALSE`: it marks a fit whose `eff` is a super-efficiency
score, which this fit's is not.

## Details

**One model, three scales.** All three options solve the same program
over the same technology and differ only in the objective weights. The
literature often presents RAM and MIP as separate models; they are one
model read three ways, and the projection and the efficient set are
identical across them.

**The classic version is not units invariant, and that is why the other
two exist.** With unit weights the objective adds a slack measured in
staff-hours to one measured in euros: double an input's units and its
slack halves, which can change which DMU looks worst. The efficient
*set* is unaffected — a slack is zero in any units — but the *ordering*
of the inefficient DMUs is not.
[`efficiency`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)`(fit, "score")`
therefore refuses to put the unweighted measure on a common scale, and
`scaling = TRUE` is ignored for it.

Solving in the caller's units also means the unweighted program is
poorly conditioned when the columns differ wildly in magnitude, and
`dea_add()` warns above a spread of \\10^3\\. On a design with one input
multiplied by 1000, one DMU failed numerically outright. That is a real
property of the measure and another reason to prefer `"ram"`.

**No orientation.** The additive model does not ask by what factor
inputs could shrink or outputs grow; it asks how far the DMU is from the
frontier in every coordinate at once. That makes it the natural tool
when the question is *which* units are dominated rather than *by how
much*, and it is why its efficient set coincides exactly with
[`dea_sbm`](https://davidhbernstein.github.io/DEA/reference/dea_sbm.md)'s
\\\rho = 1\\ set and with
[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md)'s
Pareto-Koopmans set.

**Infeasibility with an external reference set.** As for
[`dea_sbm`](https://davidhbernstein.github.io/DEA/reference/dea_sbm.md),
the balance rows are equalities with non-negative slacks, so a solution
exists only if some convex combination of the reference DMUs weakly
dominates the evaluated point in every input and output. A point outside
the estimated technology has none; `dea_add()` warns and reports `NA`.
For the same reason `"ram"` can return a score below 0 when scoring out
of sample, since a slack may then exceed the reference range.

**Additive super-efficiency** (`super = TRUE`, Du, Liang and Zhu 2010)
ranks the efficient DMUs. With DMU \\o\\ taken out of the reference set,
it finds the least weighted movement \\t\\ that brings \\(x_o + t^-,
y_o - t^+)\\ back into the technology the others span, \$\$\min \sum_i
\frac{t^-\_i}{(p+q) x\_{io}} + \sum_r \frac{t^+\_r}{(p+q) y\_{ro}} \quad
\textrm{s.t.} \quad X'\lambda - t^- \le x_o,\\ Y'\lambda + t^+ \ge
y_o,\\ \lambda_o = 0,\$\$ with the returns-to-scale row, and reports
Tone's (2002) ratio there, \\\delta = (1 + \overline{t^-/x_o}) / (1 -
\overline{t^+/y_o})\\. A DMU that is not extreme efficient is dominated
by the others, needs no move and scores 1; an extreme-efficient DMU
scores above 1. Unlike radial and slacks-based super-efficiency
([`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md)`(super = TRUE)`,
[`dea_sbm`](https://davidhbernstein.github.io/DEA/reference/dea_sbm.md)),
the program is always feasible, because \\t\\ absorbs any gap, so no DMU
is lost under `"vrs"`. The weights are MIP's, which is why only
`measure = "mip"` offers it. It is reported in its own field rather than
in `eff` because it is a ratio \\\ge 1\\ and does not share MIP's scale.
It matches `deaR::model_addsupereff`, except on ties: the weighted slack
sum has one minimum, but more than one \\t\\ can reach it, and
\\\delta\\ differs between them. `dea_add()` reports the smallest
\\\delta\\ among the minimisers (a second linear program, by the
Charnes-Cooper transformation), so the score does not depend on the
order of the rows; `deaR` reports whichever its solver reaches. Ties
need tied or integer data; on continuous data the two agree.

## Negative data

Under `rts = "vrs"` the additive program is unchanged when a constant is
added to every DMU's value of any input or output (Ali and Seiford
1990), and so are RAM's ranges and the raw slack total. With
`measure = "ram"` or `"unweighted"`, negative values are therefore
accepted: each column with one is shifted so that its smallest value is
1, the program is solved on the shifted copy, and the fit keeps the
original data, with `translated` set to `TRUE`. `"mip"` divides by the
DMU's own levels and still needs strictly positive data, and the other
technologies are not translation invariant and refuse negative values.

## References

Ali, A. I. and Seiford, L. M. (1990). Translation invariance in data
envelopment analysis. *Operations Research Letters* 9, 403–405.

Charnes, A., Cooper, W. W., Golany, B., Seiford, L. and Stutz, J.
(1985). Foundations of data envelopment analysis for Pareto-Koopmans
efficient empirical production functions. *Journal of Econometrics* 30,
91–107.

Cooper, W. W., Park, K. S. and Pastor, J. T. (1999). RAM: a range
adjusted measure of inefficiency for use with additive models, and
relations to other models and measures in DEA. *Journal of Productivity
Analysis* 11, 5–42.

Du, J., Liang, L. and Zhu, J. (2010). A slacks-based measure of
super-efficiency in data envelopment analysis: a comment. *European
Journal of Operational Research* 204, 694–697.

Tone, K. (2002). A slacks-based measure of super-efficiency in data
envelopment analysis. *European Journal of Operational Research* 143,
32–41.

## See also

[`dea_sbm`](https://davidhbernstein.github.io/DEA/reference/dea_sbm.md),
[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md),
[`dea_ddf`](https://davidhbernstein.github.io/DEA/reference/dea_ddf.md)

## Examples

``` r
data(charnes1981)
x <- charnes1981[, paste0("x", 1:5)]
y <- charnes1981[, paste0("y", 1:3)]

dea_add(x, y, measure = "ram", rts = "vrs")
#> --- Data envelopment analysis ---
#> model:       additive (Charnes et al. 1985), range adjusted measure
#> technology:  VRS, non-oriented
#> DMUs: 70   inputs: 5   outputs: 3   (0.008 sec)
#> 
#> rho_RAM (1 = Pareto-Koopmans efficient)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.8513  0.9441  0.9764  0.9682  1.0000  1.0000 
#> 
#> efficient DMUs: 27 of 70

## The efficient set is the Pareto-Koopmans set, identical to the one the
## radial model finds after its second stage and the one dea_sbm() scores 1.
a  <- dea_add(x, y, measure = "ram", rts = "vrs")
r  <- dea(x, y, rts = "vrs", orientation = "in", slack = TRUE)
identical(unname(a$efficient), unname(r$efficient))
#> [1] TRUE

## RAM is units invariant; the unweighted model is not.
x2 <- x; x2[, 1] <- x2[, 1] * 1000
max(abs(dea_add(x2, y, measure = "ram")$eff - dea_add(x, y, measure = "ram")$eff))
#> [1] 0
## dea_add() warns about the column spread here, which is the point being
## shown, so the warning is silenced in this example only.
suppressWarnings(max(abs(dea_add(x2, y, measure = "unweighted")$eff -
                         dea_add(x, y, measure = "unweighted")$eff)))
#> [1] 41172.79

## Additive super-efficiency ranks the efficient DMUs; the rest score 1.
m <- dea_add(x, y, measure = "mip", rts = "vrs", super = TRUE)
head(sort(m$super_eff, decreasing = TRUE))
#>       59       69       62       44       58       15 
#> 1.671311 1.550054 1.320627 1.241693 1.193165 1.154376 
```
