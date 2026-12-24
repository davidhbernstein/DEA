# Panel data and the Malmquist productivity index

`dea_panel()` holds a long-format panel — one row per DMU per period —
and is the layer every index over time is built on. `dea_malmquist()`
computes the Malmquist productivity index of Fare, Grosskopf, Norris and
Zhang (1994) on it, for each pair of consecutive periods, with its
decomposition into efficiency change and technical change and the
further split of efficiency change into a pure and a scale part.

## Usage

``` r
dea_panel(x, y, id, period, data = NULL)

dea_malmquist(x, y = NULL, id = NULL, period = NULL, data = NULL,
              rts = c("crs", "vrs", "nirs", "ndrs"),
              orientation = c("in", "out"),
              scale_decomposition = TRUE,
              scaling = TRUE, ...)

# S3 method for class 'dea_malmquist'
plot(x, ...)
```

## Arguments

- x, y:

  Inputs and outputs, stacked over DMU-periods, in any of the forms
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md)
  accepts. For `dea_malmquist()`, `x` may instead be a `"dea_panel"`
  object, in which case `y`, `id` and `period` are taken from it.

- id:

  Which DMU each row belongs to: a vector, or — with `data` — a column
  name or a one-sided formula. Labels, not numbers: they are compared,
  never arithmetic.

- period:

  Which period each row belongs to, in the same forms. **The order
  matters**; see **Details**.

- data:

  Optional data frame the column names or formulas refer to.

- rts:

  Returns to scale. The default `"crs"` is the technology the index is
  defined on; see **Details** before changing it.

- orientation:

  `"in"` or `"out"`. Both report \\M \> 1\\ as growth.

- scale_decomposition:

  Split efficiency change into a pure and a scale part. Defined only for
  the `"crs"` index and ignored, with a warning if it was asked for
  explicitly, otherwise.

- scaling:

  As in [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md).

- ...:

  Not used. Present only so that arguments written for another DEA
  package – `RTS`, `ORIENTATION`, `SLACK`, `DUAL`, `DIRECT`, `XREF` from
  Benchmarking, `model` from rDEA, `maxslack` or `dmu_ref` from deaR –
  stop with an error that gives this package's spelling, rather than R's
  bare “unused argument”. For `plot`, passed to
  [`boxplot()`](https://rdrr.io/r/graphics/boxplot.html).

## Value

`dea_panel()` returns an object of class `"dea_panel"` with the stacked
`X` and `Y`, the `id` and `period` of each row, the `periods` in the
order they will be used, and whether the panel is `balanced`.

`dea_malmquist()` returns an object of class `"dea_malmquist"`. Its
`table` has one row per DMU per consecutive period pair, with columns
`id`, `from`, `to`, `malmquist`, `effch`, `techch` and — under
`rts = "crs"` — `purech` and `scalech`. `distances` carries the four
distance functions each row was built from. A value above 1 is growth in
every column.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws each
column's distribution across DMU-pairs on a log axis, with the geometric
mean marked, and returns the geometric means invisibly. For `plot`, `x`
is a `"dea_malmquist"` object.

## Details

Each period's technology is estimated from that period's DMUs alone, so
the rule of thumb \\n \ge 3(p + q)\\ that
[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md) warns
about applies period by period; a warning names any period that falls
short. With few DMUs per period,
[`dea_window`](https://davidhbernstein.github.io/DEA/reference/dea_window.md)
pools neighbouring periods instead.

**The four distance functions, and what their names mean.** For a DMU
observed in periods \\t\\ (“from”) and \\t+1\\ (“to”), the index needs
that DMU scored against both periods' technologies:

|        |                                                           |
|--------|-----------------------------------------------------------|
| `d_ff` | the from-period observation on the from-period technology |
| `d_tt` | to on to                                                  |
| `d_tf` | the to-period observation on the *from*-period technology |
| `d_ft` | from on *to*                                              |

The convention is **observation first, technology second**, and it is
worth stating because the two mixed terms are easy to swap and swapping
them replaces efficiency change with its reciprocal. Each is an ordinary
[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md) fit with
`xref`/`yref` pointing at the other period; the separation of the
evaluated and reference sets is what makes this possible at all. Then

\$\$EC = d\_{tt}/d\_{ff}, \quad TC =
\sqrt{(d\_{tf}/d\_{tt})(d\_{ff}/d\_{ft})}, \quad M = EC \times TC.\$\$

Every score is put on the common \\(0, 1\]\\ efficiency scale first, so
the output-oriented case converts \\\phi\\ to \\1/\phi\\ once at the
source rather than carrying a second set of formulas. The mixed terms
routinely leave \\(0, 1\]\\ — an observation scored against another
period's frontier need not lie inside it — and that is the measurement
rather than an error.

**A convention the field is split on.** This package follows Fare et
al.'s: the index is built from Shephard distance functions, so \\M \>
1\\ is productivity growth whichever side it is measured from, and the
two orientations agree under `"crs"`. `productivity::malm()` reports the
same numbers in both orientations. `Benchmarking::malmq()` instead
builds the index from the native scale of each orientation, so **its
output-oriented index is the reciprocal of this one**. Neither is wrong;
they are different conventions, and a number copied between them without
checking is.

**Why the default is constant returns.** The mixed distance functions
can be *infeasible* under variable returns: a convex hull cannot
extrapolate to a point outside it, while a cone can always be scaled to
reach one. That is why the index is conventionally computed on a cone.
`"vrs"` is allowed here; the infeasible terms come back `NA` and the
count is reported per period pair rather than left to be discovered.

**The pure/scale split is an identity, so it is worth saying what it
does and does not establish.** With \\v\\ the variable-returns
own-period scores,

\$\$PEC = v\_{tt}/v\_{ff}, \qquad SEC =
(d\_{tt}/v\_{tt})/(d\_{ff}/v\_{ff}),\$\$

and \\EC = PEC \times SEC\\ follows by cancellation — so that product
cannot fail and checking it establishes nothing. What the package's
tests check is that each piece equals the same quantity computed from
independent variable- and constant-returns fits.

**The order of the periods is data, not a guess.** A factor's levels are
honoured as given; anything else is sorted, which is right for numbers
and for ISO-like dates and *wrong* for labels such as `"Q1"`, `"Q10"`,
`"Q2"`. Reversing the order inverts every index, so the panel object
prints the order it settled on and a factor is how to override it.
Character labels draw a warning when they are numbers that text sorting
puts out of order, or when they are neither numbers nor year-first dates
and the sorted order differs from the order in which they first appear
in the data.

**An unbalanced panel is an ordinary case.** Each period pair uses the
DMUs observed in both; anything seen in only one has no index for that
pair. [`summary()`](https://rdrr.io/r/base/summary.html) on the panel
reports how many DMUs each pair has and how many observations went
unmatched.

**The technology is estimated per period**, from that period's DMUs
alone. Pooling the periods would define the frontier shift away.

## References

Fare, R., Grosskopf, S., Norris, M. and Zhang, Z. (1994). Productivity
growth, technical progress, and efficiency change in industrialized
countries. *American Economic Review* 84, 66–83.

Caves, D. W., Christensen, L. R. and Diewert, W. E. (1982). The economic
theory of index numbers and the measurement of input, output, and
productivity. *Econometrica* 50, 1393–1414.

## See also

[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md),
[`dea_rts`](https://davidhbernstein.github.io/DEA/reference/dea_rts.md)

## Examples

``` r
## A two-period panel with a frontier that moves outward.
a <- dea_sim(25, p = 2, q = 1, seed = 1)
b <- dea_sim(25, p = 2, q = 1, seed = 2)
pan <- dea_panel(rbind(a$x, b$x * 0.92), rbind(a$y, b$y * 1.12),
                 id = rep(1:25, 2), period = rep(c(2023, 2024), each = 25))
pan
#> --- Panel ---
#> DMU-periods: 50   DMUs: 25   periods: 2
#> inputs: 2   outputs: 1
#> period order: 2023 < 2024
#> balanced: yes

m <- dea_malmquist(pan, rts = "crs")
m
#> --- Malmquist productivity index (input oriented, rts = crs) ---
#> DMUs: 25   periods: 2   period pairs: 1
#> period order: 2023 < 2024
#> 
#> geometric mean by period pair (> 1 is growth)
#>              malmquist  effch techch purech scalech
#> 2023 -> 2024    1.1638 0.9599 1.2125  1.025  0.9365
head(m$table)
#>   id from   to malmquist     effch   techch    purech   scalech
#> 1  1 2023 2024 0.3865645 0.3236207 1.194499 1.0203751 0.3171586
#> 2  2 2023 2024 1.8029288 1.4074549 1.280985 1.0000000 1.4074549
#> 3  3 2023 2024 1.0410147 0.9028855 1.152986 0.9138645 0.9879861
#> 4  4 2023 2024 1.3023747 1.0698304 1.217366 1.0000000 1.0698304
#> 5  5 2023 2024 1.8411528 1.4159924 1.300256 1.0347857 1.3683919
#> 6  6 2023 2024 1.3309952 1.0000000 1.330995 1.0000000 1.0000000

## The four distances the index was built from.
head(m$distances)
#>   id from   to      d_ff      d_tt      d_tf      d_ft
#> 1  1 2023 2024 0.7763820 0.2512533 0.3011949 0.6522891
#> 2  2 2023 2024 0.7105023 1.0000000 1.3141290 0.5690040
#> 3  3 2023 2024 1.0000000 0.9028855 1.0453383 0.8709150
#> 4  4 2023 2024 0.9347276 1.0000000 1.2670859 0.7991882
#> 5  5 2023 2024 0.7062185 1.0000000 1.4191117 0.5927858
#> 6  6 2023 2024 1.0000000 1.0000000 1.4627668 0.8256997

## Column names work too, when the panel is a data frame.
df <- data.frame(firm = rep(1:25, 2), year = rep(c(2023, 2024), each = 25),
                 k = pan$X[, 1], l = pan$X[, 2], q = pan$Y[, 1])
dea_malmquist(c("k", "l"), "q", "firm", "year", data = df, rts = "crs")
#> --- Malmquist productivity index (input oriented, rts = crs) ---
#> DMUs: 25   periods: 2   period pairs: 1
#> period order: 2023 < 2024
#> 
#> geometric mean by period pair (> 1 is growth)
#>              malmquist  effch techch purech scalech
#> 2023 -> 2024    1.1638 0.9599 1.2125  1.025  0.9365
```
