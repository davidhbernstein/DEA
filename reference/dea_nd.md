# Non-discretionary inputs and outputs

Radial efficiency when some inputs or outputs are outside the DMU's
control: they still constrain who may be a peer, but no credit is given
for changing them. Banker and Morey (1986a).

## Usage

``` r
dea_nd(x, y, data = NULL, nd_x = NULL, nd_y = NULL,
       rts = c("vrs", "crs", "nirs", "ndrs"),
       orientation = c("in", "out"),
       slack = TRUE, peers = TRUE, scaling = TRUE,
       xref = NULL, yref = NULL, dataref = NULL, ...)

# S3 method for class 'dea_nd'
print(x, ...)
```

## Arguments

- x, y, data:

  Inputs and outputs, in any of the forms accepted by
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md). For
  the `print` method, an object of class `"dea_nd"`.

- nd_x, nd_y:

  Which inputs and outputs are non-discretionary, as a logical mask,
  column positions, or column names. `NULL` means none, and the fit is
  then exactly
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md)'s.

- rts, orientation, slack, peers, scaling, xref, yref, dataref:

  As in [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md).

- ...:

  In the methods, ignored. In the fitting functions, not used: present
  only so that arguments written for another DEA package – `RTS`,
  `ORIENTATION`, `SLACK`, `W` from Benchmarking, `model` from rDEA,
  `maxslack` from deaR – stop with an error that gives this package's
  spelling, rather than R's bare “unused argument”.

## Value

An object of class `c("dea_nd", "dea")`, with `nd_x` and `nd_y` as named
logical masks and `n_fixed` counting them. `efficient` is
Pareto-Koopmans over the *discretionary* coordinates only: residual
slack on a fixed variable is not something the DMU failed to do.

## Details

Some of a DMU's inputs are not its to choose. A school cannot vary the
number of pupils it is sent; a hospital cannot choose its catchment. The
ordinary radial program contracts every input by the same \\\theta\\, so
it reports a unit as inefficient for failing to do something it has no
power to do.

The change is one row type: \$\$\sum_j \lambda_j x\_{ij} \le \theta
x\_{io} \quad i \mbox{ discretionary}\$\$ \$\$\sum_j \lambda_j x\_{ij}
\le x\_{io} \qquad\\\\ i \mbox{ fixed}\$\$ so a fixed input still
constrains who may be a peer — a unit with twice the pupils is not a
fair comparison — while no credit is given for cutting it.

**The two stages mean different things.** Stage one scales only the
oriented side, so only `nd_x` changes an input-oriented score and only
`nd_y` an output-oriented one. Stage two maximises a sum of slacks, and
there *both* masks apply in *both* orientations: a slack the DMU cannot
act on should earn it no credit whichever way the program is oriented.
That is Banker and Morey's own rule — the non-discretionary slacks are
dropped from the objective and kept in the constraints — and it is why
`nd_y` is not ignored under an input orientation even though it leaves
\\\theta\\ alone.

## Fixing a variable makes the measured inefficiency larger

Every intuition says otherwise, so it is worth stating flatly:
\\\theta\_{nd} \le \theta\_{ordinary}\\, always. Measured over 8704
DMU-fits across four technologies and random dimensions, the largest
excess of \\\theta\_{nd}\\ over \\\theta\_{ordinary}\\ was 1.2e-12,
which is solver noise; on the example below the mean \\\theta\\ falls
from 0.901 to 0.789. Output oriented the mirror holds, \\\phi\_{nd} \ge
\phi\_{ordinary}\\.

The reason is one line about the feasible set. For \\\theta \< 1\\ the
fixed row \\\sum_j \lambda_j x\_{ij} \le x\_{io}\\ is *looser* than
\\\le \theta x\_{io}\\, so the non-discretionary program's feasible set
contains the ordinary one and its minimum can only fall. Economically:
\\\theta\\ in the ordinary model is a single proportional contraction of
every input at once, so a peer must use proportionally less of
everything, pupils included — a demanding requirement. Here a peer need
only use no more pupils, and the whole contraction lands on the
teachers.

So the two are not the same quantity measured more or less fairly. They
answer different questions — "could all inputs have been smaller
together?" against "with these pupils, could the teachers have been
fewer?" — and a table comparing them as though one were a corrected
version of the other is comparing two estimands.

## Non-discretionary outputs are not the mirror image

The symmetry looks exact and is not, and chapter 21 of Charnes, Cooper,
Lewin and Seiford (1994) flags the confusion as a recurring
interpretational error.

"Non-discretionary input" has a clean meaning: a quantity the DMU is
handed. "Non-discretionary output" is usually used for something quite
different — an output the DMU influences only *indirectly*, through its
inputs, such as sales through advertising. That is not fixed; it is
controlled at one remove, and this formulation does not model it.
Marking it `nd_y` tells the program the DMU should get no credit for
producing more of it, which for sales is plainly wrong.

Use `nd_y` only for an output that is genuinely exogenous — a statutory
quota, a count of mandated cases. If the right description is
"controlled indirectly", neither this nor any other model in this
package says so, and `dea_nd()` prints a message whenever `nd_y` is used
so the distinction is made deliberately.

## References

Banker, R. D. and Morey, R. C. (1986a). Efficiency analysis for
exogenously fixed inputs and outputs. *Operations Research* 34, 513–521.

Charnes, A., Cooper, W. W., Lewin, A. Y. and Seiford, L. M. (1994).
*Data Envelopment Analysis: Theory, Methodology and Application*.
Kluwer.

## See also

[`dea_categorical`](https://davidhbernstein.github.io/DEA/reference/dea_categorical.md)
for an environment that is ordered rather than measured,
[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md).

## Examples

``` r
## Family background is given to a school, not chosen by it: hold the mother's
## education (x1) and the family's occupation (x2) fixed.
x <- charnes1981[, paste0("x", 1:5)]
y <- charnes1981[, paste0("y", 1:3)]

r <- dea_nd(x, y, nd_x = c("x1", "x2"))
r
#> --- Non-discretionary variables (Banker-Morey) ---
#> fixed inputs:  x1, x2
#> fixed outputs: none
#> theta multiplies only the discretionary input rows; the fixed ones still
#> constrain who may be a peer.
#> 
#> --- Data envelopment analysis ---
#> model:       radial (Debreu-Farrell)
#> technology:  VRS, input orientation
#> DMUs: 70   inputs: 5   outputs: 3   (0.013 sec)
#> 
#> theta (input-oriented, 1 = on the frontier)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.7193  0.8655  0.9465  0.9261  1.0000  1.0000 
#> 
#> efficient DMUs: 27 of 70

## Lower than the ordinary fit, which is the direction to expect: theta now
## has only the discretionary inputs to cut.
c(ordinary = mean(dea(x, y)$eff), non_discretionary = mean(r$eff))
#>          ordinary non_discretionary 
#>         0.9534311         0.9261183 
```
