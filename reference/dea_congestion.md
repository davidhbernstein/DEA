# Input congestion

Whether using less of an input would give more output. Two
output-oriented scores are compared: one on the ordinary technology,
where extra input can be left idle at no cost, and one where the chosen
inputs must be used at exactly the DMU's own levels. The ratio is the
share of attainable output lost to congestion, after Fare, Grosskopf and
Lovell (1985, 1994).

## Usage

``` r
dea_congestion(x, y, data = NULL, congested = NULL,
               rts = c("vrs", "crs"), peers = TRUE, scaling = TRUE,
               xref = NULL, yref = NULL, dataref = NULL, ...)

# S3 method for class 'dea_congestion'
print(x, ...)
```

## Arguments

- x, y, data:

  Inputs and outputs, in any of the forms accepted by
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md). For
  the `print` method, an object of class `"dea_congestion"`.

- congested:

  The inputs that may be congesting, by name or position. They are held
  at the DMU's own levels by an equality row in the weak program; the
  other inputs stay freely disposable. The default, every input, asks
  whether the DMU is congested at all; naming one input asks whether
  that input is the one.

- rts:

  `"vrs"` or `"crs"`, used in both programs.

- peers, scaling:

  As in
  [`dea_weak`](https://davidhbernstein.github.io/DEA/reference/dea_weak.md).

- xref, yref, dataref:

  An external reference set, as in
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md). It
  may have a different number of DMUs from the evaluated set.

- ...:

  Ignored by `print`; refused by `dea_congestion`.

## Value

An object of class `c("dea_congestion", "dea")`, with `model`
`"congestion"` and `orientation` `"out"`. `eff` and `congestion` are
both the congestion measure \\C = \phi_W / \phi_S\\, in \\(0, 1\]\\: 1
means no output is lost to congestion. Also `phi_strong` (\\\phi_S\\,
the output score from
[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md)),
`phi_weak` (\\\phi_W\\), `congested_dmu` (\\C \< 1\\), `congested` (the
names of the inputs held by equality), `efficient` (both scores equal to
1), `lambda` and `sum_lambda` from the weak program, and `status` and
`strong_status`.

## Details

For DMU \\o\\, \$\$\phi_S = \max \phi \\\\ \mathrm{s.t.} \\\\ X\lambda
\le x_o, \\ Y\lambda \ge \phi y_o\$\$ \$\$\phi_W = \max \phi \\\\
\mathrm{s.t.} \\\\ X^F\lambda \le x^F_o, \\ X^C\lambda = x^C_o, \\
Y\lambda \ge \phi y_o\$\$ with \\\sum\lambda = 1\\ under `"vrs"`, where
\\X^C\\ are the `congested` inputs and \\X^F\\ the rest. The weak
program is a smaller technology, so \\\phi_W \le \phi_S\\ always, and
\$\$\phi_S = \phi_W \times \frac{1}{C}\$\$ splits the output shortfall
exactly into technical inefficiency that remains once congestion is
allowed for (\\\phi_W\\) and the part due to congestion. A DMU with \\C
\< 1\\ could reach \\1/C\\ times more output on the ordinary frontier,
which may idle some of the congested input, than on the frontier that
must use all of it.

The equality row is the same weak-disposability row that
[`dea_weak`](https://davidhbernstein.github.io/DEA/reference/dea_weak.md)
puts on a bad output, and the weak program is solved by `dea_weak`'s
solver with the congested inputs in the bad block and the direction
\\(0, y_o, 0)\\, so its \\\beta\\ is \\\phi_W - 1\\.

Scores within `1e-9` of 1 are set to 1, so that `congested_dmu` is not
triggered by solver rounding.

**An external reference set can leave the weak program infeasible.**
Under `"vrs"` a DMU whose congested inputs lie outside the range of the
reference set's has no convex combination matching them exactly. That
DMU's \\\phi_W\\ and \\C\\ are `NA` with `status` 2, and a warning names
it. With the DMU's own sample as reference the program is always
feasible, since the DMU can match itself.

\\C\\ is not an efficiency score, and an inefficient DMU can have \\C =
1\\, so
[`efficiency`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)`(fit, "score")`
refuses; `1 / fit$phi_strong` and `1 / fit$phi_weak` are the two
efficiency scores.
[`slacks()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
has no meaning here and says so;
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html) gives the weak
projection, inputs unchanged and outputs times \\\phi_W\\.

## Congestion is found where there is none

The measure compares two frontiers estimated from the same finite
sample, and the frontier with the equality row is estimated from far
fewer feasible combinations. On
[`dea_sim`](https://davidhbernstein.github.io/DEA/reference/dea_sim.md)
data, whose data-generating process has no congestion at all, the
default call (every input congested, `"vrs"`) reports \\C \< 1\\ for a
sizeable share of DMUs. Five seeds at each size:

|        |       |            |                       |                |
|--------|-------|------------|-----------------------|----------------|
| inputs | \\n\\ | mean \\C\\ | share with \\C \< 1\\ | smallest \\C\\ |
| 1      | 50    | 0.990      | 9.2%                  | 0.41           |
| 1      | 200   | 0.998      | 3.5%                  | 0.57           |
| 1      | 800   | 0.999      | 2.4%                  | 0.36           |
| 2      | 50    | 0.979      | 26%                   | 0.40           |
| 2      | 200   | 0.985      | 20%                   | 0.10           |
| 2      | 800   | 0.996      | 7.0%                  | 0.24           |

The mean goes to 1 as \\n\\ grows, as it should, but slowly, and a few
DMUs at the edge of the input range can show large spurious congestion
at any sample size. A finding of congestion for a handful of DMUs is
therefore weak evidence by itself; one that holds for a named input
across much of the sample is stronger.

## The form used

Fare, Grosskopf and Lovell also wrote weak disposability of inputs with
a scaling factor, \\X^C\lambda = \sigma x^C_o\\ with \\0 \< \sigma \le
1\\. The plain equality above (\\\sigma = 1\\) is the form the later
literature usually presents as their approach, and is the one
implemented. The two can differ, and other congestion measures (Cooper,
Thompson and Thrall's slack-based approach among them) are not offered
here.

## References

Fare, R., Grosskopf, S. and Lovell, C. A. K. (1985). *The Measurement of
Efficiency of Production*. Boston: Kluwer-Nijhoff.

Fare, R., Grosskopf, S. and Lovell, C. A. K. (1994). *Production
Frontiers*. Cambridge: Cambridge University Press.

## See also

[`dea_weak`](https://davidhbernstein.github.io/DEA/reference/dea_weak.md)
for the same equality row on a bad output,
[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md) for the
strong score.

## Examples

``` r
## One input, one output: past x = 3, more input gives less output.
x <- c(1, 2, 3, 4, 5)
y <- c(1, 3, 4, 3, 2)
cg <- suppressWarnings(dea_congestion(x, y))
cg
#> --- Input congestion (Fare, Grosskopf and Lovell) ---
#> technology:  VRS, output orientation
#> DMUs: 5   inputs: 1   outputs: 1   (0.004 sec)
#> held at observed levels: x
#> 
#> congestion C = phi_weak / phi_strong (1 = none, smaller is more)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>    0.50    0.75    1.00    0.85    1.00    1.00 
#> 
#> congested DMUs (C < 1): 2 of 5
## DMUs 4 and 5 reach 4/3 and 2 times their output on the ordinary frontier,
## by idling input, and are efficient once they must use all of it.
cbind(strong = cg$phi_strong, weak = cg$phi_weak, C = cg$eff)
#>     strong weak    C
#> 1 1.000000    1 1.00
#> 2 1.000000    1 1.00
#> 3 1.000000    1 1.00
#> 4 1.333333    1 0.75
#> 5 2.000000    1 0.50

## Which of two inputs is congesting? dea_sim() data have no congestion, so
## these counts are the spurious rate described in the section above.
set.seed(3)
d <- dea_sim(60, 2, 1)
cg1 <- dea_congestion(d$x, d$y, congested = 1)
cg2 <- dea_congestion(d$x, d$y, congested = 2)
c(input1 = sum(cg1$congested_dmu), input2 = sum(cg2$congested_dmu))
#> input1 input2 
#>      9      8 
```
