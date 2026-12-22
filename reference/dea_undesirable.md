# Efficiency with undesirable outputs

Radial efficiency when some outputs are bad — pollution, defects,
non-performing loans, mortality — by either the Seiford and Zhu (2002)
transformation or by treating the bad outputs as inputs. Both reduce to
[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md) on
rearranged data; what this function adds is the refusals, the
diagnostics and a slack that reads directly as reducible bad output.

## Usage

``` r
dea_undesirable(x, y, bad, data = NULL,
                method = c("translate", "input"),
                rts = c("vrs", "crs", "nirs", "ndrs"),
                orientation = c("in", "out"), trans = NULL, ...)

# S3 method for class 'dea_undesirable'
print(x, ...)
```

## Arguments

- x, y, data:

  Inputs and the *desirable* outputs, in any of the forms accepted by
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md). For
  the `print` method, an object of class `"dea_undesirable"`.

- bad:

  The undesirable outputs, in any of the same forms. One column per bad
  output, one row per DMU.

- method:

  `"translate"` for Seiford and Zhu (2002), `"input"` for Hailu and
  Veeman (2001). There is no default that is right for every question;
  see **Which route** below.

- rts, orientation:

  As in [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md).
  `method = "translate"` **requires** `"vrs"` and `"in"` and refuses
  anything else, for the reason given below.

- trans:

  The translation constant for `method = "translate"`: one value per bad
  output or a single value for all of them. The default is
  `max(bad) + 1` per column, which is `deaR`'s. The score does not
  depend on it.

- ...:

  Passed to
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md) —
  `slack`, `peers`, `scaling`, `multipliers`, `xref`/`yref`.

## Value

An object of class `c("dea_undesirable", "dea")`, so every method for
`"dea"` applies. In addition to the usual components:

- bad:

  The undesirable outputs as supplied.

- bad_method, bad_trans:

  The route used, and the translation constants (`NULL` for
  `method = "input"`).

- slack_bad:

  One column per bad output: the amount by which it could be reduced, in
  the caller's own units, under either route.

## Which route

A bad output is not an output. Free disposal runs the wrong way for it,
so listing it in `y` and solving the ordinary program asks the
technology to let a unit produce *more* of it and rewards a unit for
doing so. Three routes answer this; two need no new solver and are
offered here.

`method = "translate"` replaces each bad \\b\\ by \\w - b\\, so that
more of the transformed variable is better, and runs the ordinary
program. The transformed variable is a genuine output: a cleaner unit
has more of it, and free disposal of it correctly says a unit could
always pollute more.

`method = "input"` puts the bad among the inputs. Free disposal then
runs the right way, it needs no constant and no invariance, and it works
under every technology and orientation. What it does not encode is
**null-jointness**: the program is free to recommend less bad at no cost
in good output, which the physics of most production forbids. That
objection is real, and it is why the third route exists.

The third route, the weak-disposability technology of Fare and
Grosskopf, puts the bads on equality rows with an abatement factor and
is the only one of the three that encodes null-jointness. It needs a new
program rather than a rearrangement of this one, and is
[`dea_weak`](https://davidhbernstein.github.io/DEA/reference/dea_weak.md).

## Why the translate route refuses most models

\\w\\ is arbitrary, so the answer is only meaningful where the model
does not depend on it — that is, where the model is invariant to
translating that output. Measured on a 40-DMU design, running this
transformation at \\w = \max(b)+1, 20, 100\\ and \\1000\\, the largest
change in *any* DMU's score:

|      |             |         |
|------|-------------|---------|
| rts  | input       | output  |
| vrs  | **7.0e-11** | 2.5e-01 |
| crs  | 1.8e-02     | 2.6e-02 |
| nirs | 4.0e-03     | 2.5e-01 |
| ndrs | 1.8e-02     | 2.6e-02 |

It holds in exactly one cell, with eight orders of magnitude between
that cell and every other — not a tolerance question. And not "a convex
technology" either: `nirs` is convex and moves by 4e-3. So the other
combinations are refused rather than served with a number, as
[`dea_profit`](https://davidhbernstein.github.io/DEA/reference/dea_cost.md)
refuses a cone. `deaR::undesirable_basic`'s help says `rts` must be
`vrs` and says nothing about the orientation, which is the half of the
precondition that bites hardest: studying outputs is exactly when a
reader reaches for an output orientation.

**The second precondition is numerical, and the failure is silent.** A
large \\w\\ makes the transformed column nearly constant, and after it
is scaled to mean one its values differ only in the last digits. Writing
`rel` for the column's relative spread
\\\mbox{range}(b)/\mbox{mean}(w-b)\\, measured against the default on
the same design:

|                   |                      |               |
|-------------------|----------------------|---------------|
| rel               | largest score change | DMUs unsolved |
| 1.4e+00 (default) | —                    | 0             |
| 7.7e-04           | 1.7e-08              | 0             |
| 7.7e-06           | 2.5e-06              | 1             |
| 7.7e-07           | 0.188                | 3             |
| 7.7e-09           | 0.188                | **0**         |

The last row is why this is warned about rather than merely documented:
every program reports a clean optimum, nothing is `NA`, and the scores
are wrong by 0.188. A relative spread below 1e-3 warns. The default
never triggers it.

## References

Hailu, A. and Veeman, T. S. (2001). Non-parametric productivity analysis
with undesirable outputs: an application to the Canadian pulp and paper
industry. *American Journal of Agricultural Economics* 83, 605–616.

Seiford, L. M. and Zhu, J. (2002). Modeling undesirable factors in
efficiency evaluation. *European Journal of Operational Research* 142,
16–20.

Fare, R. and Grosskopf, S. (2004). Modeling undesirable factors in
efficiency evaluation: comment. *European Journal of Operational
Research* 157, 242–245.

## See also

[`dea_weak`](https://davidhbernstein.github.io/DEA/reference/dea_weak.md)
for the weak-disposability technology,
[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md),
[`dea_ddf`](https://davidhbernstein.github.io/DEA/reference/dea_ddf.md)
for a directional measure that takes an arbitrary direction.

## Examples

``` r
set.seed(4)
n <- 40
x <- matrix(runif(n * 2, 2, 10), n, 2, dimnames = list(NULL, c("x1", "x2")))
good <- matrix((x[, 1] * x[, 2])^0.4 * exp(-abs(rnorm(n, 0, 0.2))), n, 1,
               dimnames = list(NULL, "output"))
co2 <- matrix(good[, 1]^1.2 * exp(rnorm(n, 0, 0.15)), n, 1,
              dimnames = list(NULL, "CO2"))

r <- dea_undesirable(x, good, co2)
r
#> --- Undesirable outputs: Seiford-Zhu translation ---
#> 1 undesirable output(s): CO2
#> translation constant(s): 10.588   (the score does not depend on these; see ?dea_undesirable)
#> reducible bad output (mean slack, caller's units): 0.2213
#> 
#> --- Data envelopment analysis ---
#> model:       radial (Debreu-Farrell)
#> technology:  VRS, input orientation
#> DMUs: 40   inputs: 2   outputs: 2   (0.009 sec)
#> 
#> theta (input-oriented, 1 = on the frontier)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.6361  0.8501  0.9640  0.9150  1.0000  1.0000 
#> 
#> efficient DMUs: 18 of 40
head(r$slack_bad)        # reducible CO2, in the caller's units
#>         CO2
#> 1 1.9723610
#> 2 0.0000000
#> 3 0.2193878
#> 4 0.0000000
#> 5 0.0000000
#> 6 0.0000000

## The same data with the bad treated as an input, which needs no constant.
dea_undesirable(x, good, co2, method = "input")
#> --- Undesirable outputs: bad outputs as inputs (Hailu-Veeman) ---
#> 1 undesirable output(s): CO2
#> reducible bad output (mean slack, caller's units): 0.04916
#> 
#> --- Data envelopment analysis ---
#> model:       radial (Debreu-Farrell)
#> technology:  VRS, input orientation
#> DMUs: 40   inputs: 3   outputs: 1   (0.009 sec)
#> 
#> theta (input-oriented, 1 = on the frontier)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.7466  0.8828  0.9720  0.9358  1.0000  1.0000 
#> 
#> efficient DMUs: 18 of 40

## The score does not depend on the translation constant -- that is the whole
## justification for the route, and it is why the other models are refused.
all.equal(dea_undesirable(x, good, co2, trans = 1000)$eff, r$eff,
          tolerance = 1e-8)
#> [1] TRUE
```
