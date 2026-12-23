# Radial technical efficiency

Debreu-Farrell radial efficiency by data envelopment analysis, under any
of five returns-to-scale assumptions and either orientation, with
optional second-stage slacks and Andersen-Petersen super-efficiency.

## Usage

``` r
dea(x, y, data = NULL,
    rts = c("vrs", "crs", "nirs", "ndrs", "fdh"),
    orientation = c("in", "out"),
    slack = TRUE, super = FALSE, multipliers = FALSE,
    peers = TRUE, scaling = TRUE,
    xref = NULL, yref = NULL, dataref = NULL, ...)
```

## Arguments

- x:

  Inputs, one row per decision-making unit (DMU) and one column per
  input. A matrix, a data frame, or a numeric vector for a single input.
  With `data` supplied it may instead be a character vector of column
  names or a one-sided formula such as `~ labour + capital`.

- y:

  Outputs, in the same forms as `x`.

- data:

  Optional data frame holding the columns named by `x` and `y`.

- rts:

  Returns to scale, i.e. the restriction placed on the intensity
  weights:

  `"vrs"`

  :   variable, \\\sum\lambda = 1\\; the BCC model of Banker, Charnes
      and Cooper (1984). The default.

  `"crs"`

  :   constant, \\\lambda\\ unrestricted; the CCR model of Charnes,
      Cooper and Rhodes (1978).

  `"nirs"`

  :   non-increasing, \\\sum\lambda \le 1\\.

  `"ndrs"`

  :   non-decreasing, \\\sum\lambda \ge 1\\.

  `"fdh"`

  :   free disposal hull, \\\lambda\\ binary; drops convexity altogether
      (Deprins, Simar and Tulkens 1984).

  Matching ignores case, and `"drs"`/`"irs"` are accepted as aliases for
  `"nirs"`/`"ndrs"`, which is how Benchmarking spells them.

- orientation:

  `"in"` contracts inputs at fixed output and returns \\\theta \in (0,
  1\]\\; `"out"` expands outputs at fixed input and returns \\\phi \ge
  1\\. Both equal 1 on the frontier. Use
  [`efficiency`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)`(fit, "score")`
  to put either on a common \\(0, 1\]\\ scale.

- slack:

  Run the second-stage slack-maximizing program. Its cost is small – the
  constraint matrix does not depend on the DMU – and without it the
  `efficient` component reports radial efficiency rather than
  Pareto-Koopmans efficiency. See ‘Details’.

- super:

  Andersen-Petersen (1993) super-efficiency: score each DMU against a
  technology it is excluded from, which breaks the ties among the
  efficient units. See ‘Details’ for the infeasibility that comes with
  it.

- multipliers:

  Also solve the *multiplier* (dual) program at each DMU and return the
  optimal weights \\v\\ on the inputs, \\u\\ on the outputs and the
  returns-to-scale intercept \\u_0\\. Off by default because it is a
  second linear program per DMU and most callers want the score, which
  strong duality makes identical either way. Not available for
  `rts = "fdh"`, which is not convex and so has no multiplier form. See
  ‘Details’ and
  [`multipliers`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md).

- peers:

  Keep the \\n \times n\\ matrix of intensity weights. Set `FALSE` for
  large samples, where it is the dominant memory cost.

- scaling:

  Rescale every input and output column to mean one before solving.
  Radial efficiency is invariant to the units of each variable, so this
  changes no answer and conditions the linear program considerably
  better; slacks are returned in the original units either way.

- xref, yref:

  An explicit reference technology: the DMUs that SPAN the frontier,
  where `x` and `y` are the DMUs SCORED against it. Both must be given
  together. Default `NULL` uses `x` and `y` themselves, which is
  ordinary DEA. Columns are matched to `x` and `y` by name when their
  names are the same variables in another order, and by position when
  they share no names.

- dataref:

  Data frame for `xref`/`yref` when those are given as names or
  formulas. Defaults to `data`.

- ...:

  Not used. Present only so that arguments written for another DEA
  package – `RTS`, `ORIENTATION`, `SLACK`, `DUAL`, `DIRECT`, `XREF` from
  Benchmarking, `model` from rDEA, `maxslack` or `dmu_ref` from deaR –
  stop with an error that gives this package's spelling, rather than R's
  bare “unused argument”.

## Value

An object of class `"dea"`: a list whose components are

- eff:

  Named numeric vector of efficiency scores, on the orientation's own
  scale.

- model, rts, orientation, super:

  The specification, as resolved.

- lambda:

  Matrix of intensity weights, evaluated DMUs by reference DMUs, or
  `NULL` when `peers = FALSE`.

- sum_lambda:

  Row sums of `lambda` from the first-stage program.

- slack_x, slack_y:

  Input and output slacks in the original units, or `NULL` when
  `slack = FALSE`.

- efficient:

  Logical. Pareto-Koopmans efficiency when slacks were computed – on the
  frontier radially AND with no slack left – and radial efficiency
  otherwise. Under `super = TRUE`, where no slacks are computed, it is
  the radial judgement on the super-efficiency scale (`eff >= 1`
  input-oriented, `eff <= 1` output-oriented), and `TRUE` where the
  program is infeasible, which there only an efficient DMU can be.

- status:

  Per-DMU solver code: 0 an optimal solve, 2 an infeasible program,
  anything else a numerical failure. The three call for different
  responses – nothing, a statement about the data, and a conditioning
  problem – and DMUs that are not solved are reported as `NA` with a
  warning saying which of the three it was. Under `rts = "fdh"` no
  linear program is solved, but the codes mean the same thing: a DMU
  with no dominating peer is reported as 2, so the field can be read the
  same way across every technology.

- mult_status:

  The same, for the multiplier (dual) program, and present only when
  `multipliers = TRUE`. It is a *separate* field because it can differ
  from `status`: the two are different linear programs, and a DMU whose
  score solved can still have weights that did not. Failures are
  reported with their own warning.

  The codes do not mean quite what they mean for the envelopment
  program. If that program is feasible and bounded then strong duality
  makes its dual feasible and bounded too, so an infeasible dual is a
  contradiction rather than a statement about the data — which is why
  the dual is retried on a fresh program where the envelopment sweep
  would not bother. The converse case is ordinary: under `super = TRUE`
  an infeasible envelopment program has an unbounded dual, and both are
  reported, one as `NA` score and the other as `NA` weights.

- v, u, u0:

  With `multipliers = TRUE`, the optimal weights of the multiplier
  program: `v` and `u` are matrices with one row per evaluated DMU and
  one column per input or output, and `u0` is a named vector, or `NULL`
  under `rts = "crs"`, which has no intercept. All three are `NULL` when
  `multipliers = FALSE`.
  [`multipliers`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
  returns them as one matrix.

- multipliers, slack, scaling:

  The arguments of those names, as given. `multipliers` is a logical
  flag, not the weights.

- dmu, ref:

  Character labels of the evaluated and the reference DMUs: their row
  names, or their row numbers where the data have none.
  [`peers`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
  uses the same labels.

- self_ref:

  `TRUE` when the DMUs were scored against themselves, `FALSE` when
  `xref` and `yref` gave another reference set.

- x, y, xref, yref:

  The data, as coerced.

- n, nref, p, q:

  Counts of evaluated DMUs, reference DMUs, inputs and outputs.

- total_time:

  Elapsed seconds.

- call:

  The matched call.

## Details

**The radial score is not the whole story.** A DMU projected onto a
vertical or horizontal face of the frontier is radially efficient and
still dominated: some input can be cut further without giving up any
output. The second stage maximizes total slack at the radial projection,
and `efficient` combines the two into the Pareto-Koopmans judgement.
Where the two differ, [`print()`](https://rdrr.io/r/base/print.html)
says so.
[`dea_sbm`](https://davidhbernstein.github.io/DEA/reference/dea_sbm.md)
builds the same judgement into a single number.

**Peer sets are not unique.** These linear programs frequently have
multiple optima, so `lambda` is one valid set of benchmarks rather than
the set. Efficiency scores are unique; the weights that achieve them
generally are not, and no DEA package can make them so.

**Super-efficiency and infeasibility.** Removing a DMU from its own
reference set can leave the program with no solution at all: under
`"vrs"`, `"nirs"` or `"ndrs"` a DMU at the edge of the input space may
have no other unit able to dominate it. `eff` is `NA` there. That is the
correct answer and not a numerical failure – a package that returns a
large finite number instead is reporting something the model does not
define. Infeasibility cannot occur for input-oriented `"crs"`.

**The curse of dimensionality.** DEA is consistent but converges slowly,
at a rate that worsens with every variable added: see
[`dea_rate`](https://davidhbernstein.github.io/DEA/reference/dea_sim.md).
With \\n \< 3(p+q)\\ most DMUs are efficient by dimension alone and
`dea()` warns.

**Sampling variation.** Because the frontier is spanned by the observed
DMUs it lies inside the true one, so every score is biased toward 1. See
[`dea_boot`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md)
for the bias correction and confidence intervals.

## Negative data

Under `rts = "vrs"` or `"fdh"` the radial score does not change when a
constant is added to every DMU's value of a variable it holds fixed: the
outputs in input orientation, the inputs in output orientation (Ali and
Seiford 1990). Negative values in those variables are therefore
accepted. They are shifted, for the reference set and the evaluated DMUs
alike, so that each such column's smallest value is 1, and the programs
are solved on the shifted copy; the fit keeps the original data, so
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and the slacks
are in the caller's units, and `translated` is `TRUE`. Under the other
technologies, and in the scaled variables, negative values are refused.
On such a fit `multipliers = TRUE` is refused, because the intercept
would refer to the shifted variables, and so are
[`dea_boot`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md),
[`dea_subsample`](https://davidhbernstein.github.io/DEA/reference/dea_subsample.md),
[`dea_ladder`](https://davidhbernstein.github.io/DEA/reference/dea_ladder.md)
and
[`dea_reg`](https://davidhbernstein.github.io/DEA/reference/dea_reg.md),
which re-solve from the stored data; shifting the variable before
calling them gives the same scores.

## References

Ali, A. I. and Seiford, L. M. (1990). Translation invariance in data
envelopment analysis. *Operations Research Letters* 9, 403–405.

Andersen, P. and Petersen, N. C. (1993). A procedure for ranking
efficient units in data envelopment analysis. *Management Science* 39,
1261–1264.

Banker, R. D., Charnes, A. and Cooper, W. W. (1984). Some models for
estimating technical and scale inefficiencies in data envelopment
analysis. *Management Science* 30, 1078–1092.

Charnes, A., Cooper, W. W. and Rhodes, E. (1978). Measuring the
efficiency of decision making units. *European Journal of Operational
Research* 2, 429–444.

Deprins, D., Simar, L. and Tulkens, H. (1984). Measuring
labor-efficiency in post offices. In M. Marchand, P. Pestieau and H.
Tulkens (eds), *The Performance of Public Enterprises*. North-Holland.

## See also

[`dea_sbm`](https://davidhbernstein.github.io/DEA/reference/dea_sbm.md),
[`dea_ddf`](https://davidhbernstein.github.io/DEA/reference/dea_ddf.md),
[`dea_rts`](https://davidhbernstein.github.io/DEA/reference/dea_rts.md),
[`dea_boot`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md),
[`efficiency`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md),
[`dea_sim`](https://davidhbernstein.github.io/DEA/reference/dea_sim.md)

## Examples

``` r
sim <- dea_sim(60, p = 2, q = 1, seed = 1)

fit <- dea(sim$x, sim$y, rts = "vrs", orientation = "in")
fit
#> --- Data envelopment analysis ---
#> model:       radial (Debreu-Farrell)
#> technology:  VRS, input orientation
#> DMUs: 60   inputs: 2   outputs: 1   (0.006 sec)
#> 
#> theta (input-oriented, 1 = on the frontier)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.6059  0.8046  0.8948  0.8728  0.9643  1.0000 
#> 
#> efficient DMUs: 10 of 60
head(efficiency(fit))
#>         1         2         3         4         5         6 
#> 1.0000000 0.8842233 0.7999242 0.7771158 0.8477411 0.8061014 
head(peers(fit))
#>   dmu peer     lambda
#> 1   1    1 1.00000000
#> 2   2   47 0.62928942
#> 3   2   58 0.33895606
#> 4   2   17 0.03175452
#> 5   3   47 0.55200884
#> 6   3   58 0.38295614

## The weights behind each score, from the multiplier program.
head(multipliers(dea(sim$x, sim$y, rts = "vrs", multipliers = TRUE)))
#>        v_x1       v_x2       u_y1          u0
#> 1 0.4362345 0.23417173 0.62114633 -0.06780562
#> 2 0.3939484 0.35517379 0.73972293 -0.03842675
#> 3 0.3462233 0.31214604 0.65010873 -0.03377151
#> 4 0.0000000 0.75052837 0.05561355 -0.72520283
#> 5 0.8130796 0.01389383 0.00000000 -0.84774105
#> 6 0.0000000 0.79490196 0.05890160 -0.76807910

## The same call from a data frame, naming columns.
d <- sim$data
dea(x = c("x1", "x2"), y = "y1", data = d, rts = "crs")
#> --- Data envelopment analysis ---
#> model:       radial (Debreu-Farrell)
#> technology:  CRS, input orientation
#> DMUs: 60   inputs: 2   outputs: 1   (0.006 sec)
#> 
#> theta (input-oriented, 1 = on the frontier)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.3838  0.6584  0.8243  0.7940  0.9413  1.0000 
#> 
#> efficient DMUs: 7 of 60

## Score one group against another group's frontier.
dea(sim$x[1:10, ], sim$y[1:10, , drop = FALSE], rts = "vrs",
    xref = sim$x[11:60, ], yref = sim$y[11:60, , drop = FALSE])
#> --- Data envelopment analysis ---
#> model:       radial (Debreu-Farrell)
#> technology:  VRS, input orientation
#> DMUs: 10   inputs: 2   outputs: 1   (0.002 sec)
#> scored against an EXTERNAL reference set of 50 DMUs; scores are not bounded by 1
#> 
#> theta (input-oriented, 1 = on the frontier)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.7771  0.8165  0.8970  0.9040  0.9947  1.0285 
#> 
#> efficient DMUs: 0 of 10
```
