# DEA 1.1.0

The first update on CRAN since 1.0.0 (September 2026). It collects the
development versions 1.0.1 to 1.0.3, none of which went to CRAN; their detailed
entries follow this summary, newest first.

## Behaviour change

* **`dea_rts_test()` now uses m out of n subsampling by default.** Under a true
  null, the 2002 bootstrap's mean-of-ratios test rejects 24.5% of the time with
  three inputs and two outputs, at a nominal 5%, and `rDEA` does the same.
  Subsampling stayed at or below nominal in every design measured.
  `method = "bootstrap"` restores the old behaviour. See "Behaviour change"
  under 1.0.3 below for exactly what changes for existing code.
* **`peers()` labels unnamed DMUs by row number.** With no row names on the
  data, its `dmu` and `peer` columns (and `dea_ladder()`'s `dropped`) were the
  strings `"1"`, `"2"`, ...; they are now integers, so `data$id[peers(fit)$peer]`
  picks the right rows instead of returning `NA` (indexing by a string looks
  the string up as a name). Named data keeps its names. Comparisons such as
  `p$peer == "3"` give the same answer as before. Found by the AI-assistant
  evaluation, where a correct-looking answer indexed by the old labels.

## What changes for code written against 1.0.0

Checked by running 1.0.0 (from CRAN) and this version side by side, not
inferred from the changelog.

* **Every 1.0.0 call still runs, with one exception.** No argument of the
  sixteen 1.0.0 functions was removed, renamed, reordered or given a new
  default. The additions are `direction = "range"` in `dea_ddf()` and
  `dea_profit()`, `frontier` and `frontier_par` in `dea_sim()`, and `count` in
  `peers()`. The exception: a factor, character or date column among the
  inputs, outputs or prices is now an error. 1.0.0 accepted it and gave wrong
  numbers (see "Inputs and outputs must be numbers" below). Repeated row
  names now draw a warning; the fit is unchanged. The peer labels of unnamed
  data change type, from character to integer (above).
* **The same calls give the same numbers.** Every model in 1.0.0, in both
  orientations, with slacks, peers and multipliers, the three price models,
  cross-efficiency, the simulator and the bootstrap at a fixed seed: 28
  comparisons, all equal to 1e-8. The 1.0.0 test suite passes against this
  version except one test that required a badly conditioned DMU to fail; it is
  now recovered (below).
* **Where an answer changes, 1.0.0's was wrong:**
  * price vectors or matrices **named in a different order** from the
    variables were applied by position, so `w = c(capital = 5, labor = 1)`
    against inputs `(labor, capital)` priced labor at 5. Unnamed prices are
    read by position, as before;
  * a **formula over data with missing values** silently dropped those rows
    (a 30-DMU fit came back with 29); it is now an error;
  * DMUs the solver **failed on** came back as `NA` and are now recovered, and
    `dea_cross()` no longer loses raters that way;
  * `summary()`'s **peer counts** were one too high for every efficient DMU;
  * the **`efficient` flag** depended on the units of the data, was `FALSE`
    for every DMU under `super = TRUE`, and could mark a dominated DMU
    efficient under FDH ties and in an oriented `dea_sbm()`;
  * an **FDH score against a zero input** came back near 1e12 rather than
    infeasible, and `plot()`'s **frontier line** was drawn `mean(y)` times too
    high (all under "Reliability" below).
  Scores are otherwise unchanged by these fixes.
* `plot()` on a fit with more than one input or output returns the scores, as
  before, and now also carries the drawn density as attribute `"density"`.

## Arguments from other packages

* `dea()`, `dea_sbm()`, `dea_ddf()`, `dea_add()`, `dea_rts()`, `dea_cost()`,
  `dea_revenue()`, `dea_profit()`, `dea_cross()`, `dea_malmquist()` and
  `dea_nd()` now take `...`, solely to catch arguments written for
  Benchmarking, rDEA or deaR and stop with this package's spelling:
  `RTS = "drs"` -> `rts = "nirs"`, `ORIENTATION = "in"` -> `orientation = "in"`,
  `SLACK` -> `slack`, `DUAL` -> `multipliers = TRUE`, `DIRECT` -> `direction`,
  `X`/`Y` -> `x`/`y`, `XREF`/`YREF` -> `xref`/`yref`, rDEA's `model = "input"`, deaR's `maxslack`,
  `dmu_ref` and `make_deadata()` columns, and so on. Tuning arguments with no
  counterpart say so. Any other unknown argument is still an error. Calls that
  ran before give the same results.
* A translated `RTS =` never names a technology the function then refuses:
  `dea_profit(RTS = "crs")` now says that constant and non-decreasing returns
  are not offered because maximum profit over a cone is unbounded, and points
  to `"vrs"` or `"nirs"`; `dea_sbm(RTS = "fdh")` lists the technologies it does
  take.
* An `rts` or `orientation` VALUE spelled as another package spells it
  (`"variable"`, `"constant"`, `"io"`, `"oo"`, `"output"`) is still an error, and
  the error now names the value to write.
* The README gains a "Common tasks" table, a function table covering
  everything in this release, and "Coming from Benchmarking, rDEA or deaR",
  which maps their calls onto these and says that the packages share the names
  `dea()`, `peers()`, `slacks()` and `multipliers()`, so loading two of them
  masks one with the other.

## New functions

* **Inference:** `dea_rts_test()`, the test of returns to scale for the sample as
  a whole (Simar and Wilson 2002, 2011); `dea_subsample()`, m out of n
  subsampling intervals (Simar and Wilson 2011); and `dea_reg()`, the two-stage
  efficiency regression of Simar and Wilson (2007).
* **Panel data:** `dea_panel()`, the Malmquist productivity index
  `dea_malmquist()`, and `dea_window()` for window analysis -- a rolling block
  of periods pooled into one technology, which is what a panel too short to
  discriminate period by period needs. Its `width` takes a vector, because no
  theory picks the width and the standard advice is to try two or three.
  `summary()` reports, per DMU, both the largest difference between scores of
  the same DMU-period in different windows (`ldr`, the window's own
  instability) and the total `range`, which also includes change over time.
* **Facet participation:** `peers(fit, count = TRUE)` tabulates how many
  other DMUs are benchmarked against each reference DMU, which is what
  `summary()` prints the top of. Those printed counts used to include each
  efficient DMU referencing itself, so every one was one too high and
  disagreed with the "enveloping no one" flag printed beside it.
* **Partial frontiers:** `dea_orderm()` and `dea_orderalpha()`, the order-m
  (Cazals, Florens and Simar 2002) and order-alpha (Aragon, Daouia and
  Thomas-Agnan 2005) frontiers. A single extreme unit cannot drag them: with
  one gross outlier in a 150-unit sample, the other units' FDH scores moved by
  0.68 on average, their order-m scores by 0.22 and their order-alpha scores by
  0.018. The order-m expectation is computed in closed form over the
  empirical distribution rather than by Monte Carlo, so there is no simulation
  noise and no number of draws to choose; tests check it against brute force,
  and check that the limits equal `dea(rts = "fdh")` exactly.
* **Robustness to a single observation:** `dea_ladder()`, the efficiency
  ladder. It drops the peer a DMU's score leans on hardest, re-scores against
  what is left, and repeats, so a score that rests on one reference unit is
  visible as such. `summary()` on a fit now also names the efficient DMUs that
  appear in **no other DMU's reference set** -- units nothing in the sample is
  benchmarked against, efficient by default rather than by comparison, and in
  which a mistyped value would show up in no other score.
* **Weight restrictions:** `dea_wr()` and `dea_cone()`, with the constructors
  `wr_bound()`, `wr_ratio()` and `wr_linear()`.
* **Environments and bad outputs:** `dea_nd()` (non-discretionary variables),
  `dea_categorical()`, `dea_undesirable()` and `dea_weak()` (weak
  disposability).
* **A new model:** `dea_mult()`, the multiplicative (piecewise Cobb-Douglas)
  model.
* **The directional distance function** gains the range direction
  (`direction = "range"`).

## Documentation

* **`multipliers()` is described as what it is: one matrix.** The README,
  this file's map of the old API and the hints for Benchmarking and deaR
  arguments said it "returns `v`, `u` and `u0`", which an AI assistant read as
  a list and wrote `multipliers(fit)$v`. They, and the help page, now say one
  matrix with a row per DMU and columns `v_<input>`, `u_<output>` and `u0`.
  The function is unchanged.
* **The Description no longer reads as if this package were archived.** It said
  the package "succeeds the archived 'DEA' package", which an AI assistant read
  as `DEA` itself being archived. It now says this is a new implementation
  replacing version 0.1-2, which had been archived.
* **The vignette covers the 1.1.0 additions:** subsampling intervals, the
  two-stage regression on a sample with a known effect, the efficiency ladder,
  partial frontiers against an added outlier, and weight restrictions on the
  Program Follow Through data. It previously said weight restrictions were
  not in this version.

## Reliability

* **`efficient` no longer depends on the units of the data.** The slack
  tolerance was applied after slacks were converted back to the caller's
  units, so multiplying every column by 1000 turned 2 of 50 DMUs from
  efficient to not. It is now applied in the solver's scaled units, in
  `dea()`, `dea_nd()`, `dea_categorical()` and `dea_sbm()`.
* **`super = TRUE` marks the efficient DMUs.** `efficient` was `eff == 1`, and
  a super-efficient DMU scores past 1, so it was `FALSE` for every DMU. It is
  now the radial judgement on the super-efficiency scale, and `TRUE` where the
  program is infeasible, which under super-efficiency only an efficient DMU
  can be.
* **Super-efficiency multipliers are bounded.** The DMU's own constraint was
  relaxed by a right-hand side of 1e30, and on a degenerate optimum the solver
  could stop at that vertex: one DMU of a 40-DMU vrs fit got u = 8.8e13 and
  u0 = 3.0e14. Scores were right. The constraint is now removed outright.
* **FDH ties no longer hide a dominating peer.** Among peers tied at the
  optimal ratio the first was taken, and when that was the DMU itself it
  reported zero slack: `dea(c(1, 1, 2, 3), c(1, 2, 1, 3), rts = "fdh")`
  marked DMU 1 efficient beside DMU 2, which uses the same input and makes
  more. The peer leaving the most slack is now taken.
* **FDH reads a zero input as out of reach.** A zero was floored at 1e-12, so
  a DMU with a zero input scored against peers using some of it got a score
  near 1e12. Those peers are now unreachable and, with none other, the DMU is
  reported infeasible. `dea_orderm()` and `dea_orderalpha()` share the change.
* **`plot()` draws the right frontier.** The line was `mean(y)` times too high
  on every 1-input 1-output fit since 1.0.0, and was built from the evaluated
  DMUs rather than `xref`/`yref`.
* **An oriented `dea_sbm()` checks both sides' slacks.** It sees only its own
  side, so a DMU with output slack scored 1 input-oriented and was marked
  efficient. DMUs scoring 1 are now checked against the non-oriented measure.
* **`dea_subsample()` on an FDH fit subsamples FDH.** It solved the convex vrs
  program on every subsample instead.
* **`seed` reproduces a parallel run.** With `ncores > 1`, `dea_boot()`,
  `dea_subsample()` and `dea_rts_test()` gave different numbers at the same
  seed. Parallel streams now start from the seed, so a run is reproducible for
  a given seed and `ncores`.
* **`dea_reg(seed = )` restores the caller's random stream**, as the other
  functions taking `seed` already did.
* **`dea_cone()` takes `xref`, `yref` and `dataref`.** Passed through `...`,
  they reached `dea()` untransformed, so the evaluated DMUs were in cone units
  and the reference set was not, and every score was wrong.
* **A string in the `data` position is an error in every function.**
  `dea_rts(x, y, "out")` used to put `"out"` in `data`, ignore it, and run the
  input orientation.
* **`dea_ddf()` and `dea_profit()` check that `x` and `y` have the same
  number of rows.** The check was skipped with the sign checks they do not
  need.
* **An unbounded program is reported as unbounded.** lpSolve's status 3 was
  reported as a numerical failure with advice to rescale; the usual cause is
  an evaluated DMU with zero in every output, scored output-oriented against an
  external reference set.
* **`dea_add(measure = "ram")` warns when a score falls below 0**, which
  happens under `rts` other than `"vrs"`, where a slack can exceed its
  variable's range. The help page said RAM was always in `[0, 1]`.
* **`dea_boot()`, `dea_subsample()`, `dea_reg()` and `dea_ladder()` refuse
  fits from `dea_nd()`, `dea_wr()` and `dea_categorical()`.** All four re-solve
  the fit as plain radial DEA, and these fits also carry model `"radial"`, so
  they were accepted and their non-discretionary variables, weight
  restrictions or category nesting were silently dropped: the ladder of a
  `dea_nd()` fit jumped on its first rung to the unrestricted score, and
  `dea_boot()` reported negative bias for some DMUs. A categorical fit was
  refused before, but with a message about `xref`/`yref` it never had.
* **`xref` and `yref` columns are matched by name.** They were matched by
  position alone, so a data frame `xref` holding the same inputs in another
  order was read with its columns swapped: on a 30-DMU example every score
  changed, by up to 2.3, and nothing warned. Names that are the same variables
  in another order are now lined up, names that only partly match are an
  error, and unnamed or unrelated names keep the positional reading.
* **`fitted()` on a `dea_nd()` fit keeps the fixed variables fixed.** It
  scaled every input by the score, non-discretionary ones included, and then
  took off their slack, which is measured from the observed level: 21 of 30
  projected inputs came out negative on one example.
* **`fitted()` works on a `dea_weak()` fit**, where it stopped with a
  `dimnames` error. It returns the point along the direction, with a column
  for each bad output. On a `dea_undesirable()` fit by translation it reports
  the bad output in the caller's units instead of `trans - bad`.
* **`slacks()` and `multipliers()` give a usable reason.** They told the
  caller of `dea_sbm()`, `dea_add()`, `dea_nd()` and others to refit with
  `multipliers = TRUE`, an argument those functions do not have; told a
  super-efficiency fit to refit with `slack = TRUE`, which super-efficiency
  ignores; and told a `dea_weak()` fit to refit `dea()`.
* **Inputs and outputs must be numbers.** A data frame with a factor or
  character column used to be converted as text, which cut every number to 7
  significant digits (2.123456789 became 2.123457) and replaced a factor with
  its labels; a formula with a factor quietly added 0/1 dummy inputs. Such a
  column is now refused by name. In `dea_reg()`, a factor in a `z` formula
  still enters as dummy variables.
* **Repeated unit names now warn.** Scores, peers and lambdas label units by
  name, so two units with the same row name could not be told apart. Fits are
  unchanged; the warning names the repeats and suggests `make.unique()`.
* **Numerical failures are recovered:** reused, fresh, rescaled and finally
  primal-simplex solves, in every sweep. Any unsolved DMU is reported, never
  returned as a silent `NA`. On a self-referenced fit, a false "infeasible"
  from the solver is retried.
* **`dea_cross()` no longer loses raters** to solver failures in its secondary
  program.
* **`plot()` has a method for every result class.**
* **`plot()` of scores draws a density reflected at the frontier.** For more
  than one input or output it drew a histogram alone; it now overlays the
  kernel density that `dea_boot()` resamples from, reflected at the boundary
  so no probability leaks past 1 (or 0 for an inefficiency measure). The
  return value is still the score vector, with the density as an attribute.
* **`summary()` on a `dea_window()` result no longer merges observations
  whose labels paste alike.** Its `ldr` grouped scores by `interaction()`
  levels, which join with `"."`, so id `"a.b"` in period `"1"` and id `"a"` in
  period `"b.1"` were one cell and `ldr` could exceed the DMU's total range.
* **Named prices and directions are matched by name.** `dea_cost()`,
  `dea_revenue()` and `dea_profit()` used price vectors and matrices in
  position order and then overwrote their names, so `w = c(capital = 5,
  labor = 1)` against inputs `(labor, capital)` priced labor at 5; one test
  moved cost efficiency by 0.59. The same held for a numeric `direction` in
  `dea_ddf()` and `dea_weak()`. Names that are the variables' names in any
  order are now honoured, names that match only some of them are an error,
  and unnamed input keeps the documented positional reading.
* **`wr_linear()` with two variables means what it says.** A length-2
  coefficient vector whose first entry was a valid index was read as the
  (index, coefficient) shorthand `wr_bound()` used internally, so with two
  inputs `wr_linear(v = c(1, -2))`, meaning v1 - 2 v2 <= 0, became the vacuous
  -2 v1 <= 0; scores moved by 0.51. `wr_bound()` now stores its term as a
  matrix row and a plain vector is always dense coefficients.
* **`dea_reg()` refuses a fit scored against an external reference set**, as
  `dea_boot()` and `dea_subsample()` already did. Its bias correction builds
  the pseudo-technology from the evaluated sample, so such a fit was corrected
  against the wrong frontier and returned estimates without a warning. `L1`
  and `L2` are now checked: zero once gave a misleading "failed to converge"
  or an internal error.
* **A formula no longer drops rows with missing values.** `x = ~ x1 + x2`
  went through `model.matrix()`'s default `na.omit`, so an `NA` in both `x`
  and `y` gave a fit with one DMU fewer and no warning, and an `NA` in one of
  them failed on a row count. Missing values are now refused, as they are for
  every other way of passing data.
* **`dea_reg()` warns when its truncated regression does not converge.** It
  used to return the optimiser's last point without a word at fit time. The
  usual cause is not the optimiser: when the inefficiencies look exponential
  rather than truncated normal, the likelihood has no interior maximum and the
  fit slides along a ridge toward a very negative intercept. The bootstrap's
  warning now says the same when more than 5% of replications fail, because
  the dropped ones are not a random subset. The example in `?dea_reg` drew
  exponential inefficiencies and lost a quarter of its replications this way;
  it now uses the truncated normal design the model assumes.
* **`dea_ladder()` audits the DMU it was asked about when `dmu` is a factor.**
  A factor was used as a row index through its level code, silently auditing
  another DMU; it is now matched by name. A non-whole index such as `2.5` is
  an error instead of being truncated.

## Performance

* **`dea(multipliers = TRUE, slack = FALSE, peers = FALSE)` solves one
  program per DMU instead of two.** Nothing in that combination needs the
  envelopment program: the score is the multiplier program's optimal value by
  duality, and `sum_lambda` is the sum of its dual prices. About 1.5x faster
  at n = 120, p = 3, q = 2, and `dea_cross()`, which uses exactly this call,
  gains the same. The two optima agree to solver tolerance (about 1e-11), not
  exactly, so `eff` can differ in the last digits from a fit that asks for
  peers; a test pins the agreement. Super-efficiency and free disposal keep
  the envelopment program.

## Documentation

* **Measured size, power and coverage** are reported for the bootstrap, the
  returns-to-scale test and subsampling, including the designs where they fail.
  `?dea_rts_test`, `?dea_boot` and `?dea_subsample` say where each can and
  cannot be trusted.

# DEA 1.0.3 (development version, not released to CRAN)

## Behaviour change: `dea_rts_test()` now subsamples by default

`dea_rts_test()` now uses `method = "subsample"` unless told otherwise. It used
to run the 2002 bootstrap. The reason is size: under a true null the bootstrap's
mean-of-ratios test rejects **24.5%** of the time at p = 3, q = 2 (nominal 5%),
and `rDEA` does the same, while subsampling stayed at or below nominal in every
design measured. Details are below.

**What changes for existing code:**

- **P-values differ.** The observed statistics are unchanged.
- **No per-DMU tests by default.** Under subsampling, `table$p_value` and
  `table$scale_efficient` are `NA`, because a DMU appears in only m/n of the
  subsamples.
- **Very small samples.** Below n = 8, *m* cannot be chosen, so the call stops
  and says to pass `m` or use `method = "bootstrap"`.
- **To get the old behaviour,** pass `method = "bootstrap"`. With one output,
  p + q = 3 and a few hundred DMUs, the bootstrap's mean of ratios is still the
  more powerful test and its size holds.

The vignette's example also ran on the wrong data. It tested `charnes1981`
(5 inputs, 3 outputs), where the old default rejected, while the text described
the simulated sample and said it did not reject. It now runs on the simulated
sample, and the text matches the output.

## `dea_rts_test(method = "subsample")`: the m out of n test

Simar and Wilson (2011) show that the 2002 full-sample bootstrap behind
`dea_rts_test()` is not consistent for tests of this kind. `method = "subsample"`
is their alternative. Each subsample of *m* DMUs is scored against itself, and
`n^kappa (1 - S_n)` is compared with `m^kappa (1 - S*_m)` **without recentring**.
A test knows its null value, and recentring on `S_n` would subtract exactly the
growth that gives it power. `kappa` is the variable-returns rate whatever `h0`
is, because a contrast of two estimators converges no faster than the slower
one. *m* is chosen by minimum volatility of the critical value. There are no
per-DMU tests under subsampling, and those columns are `NA`.

**Measured, it repairs the ratio of means and not the mean of ratios.** Output
oriented, H0: CRS, 200 replications, both methods on the same datasets:

| | n=60 r=1 | r=0.8 | r=0.6 | n=200 r=1 | r=0.8 | r=0.6 |
|---|---|---|---|---|---|---|
| bootstrap, ratio of means | 0.020 | 0.020 | 0.155 | 0.005 | 0.440 | 0.990 |
| bootstrap, mean of ratios | 0.035 | 0.195 | 0.755 | 0.035 | 0.985 | 1.000 |
| subsample, ratio of means | 0.025 | 0.265 | 0.745 | 0.000 | 0.885 | 1.000 |
| subsample, mean of ratios | 0.020 | 0.275 | 0.760 | 0.000 | 0.925 | 1.000 |

The ratio of means gains 0.245, 0.590 and 0.445 (*t* = 8.0, 16.6, 12.6), so its
weakness under the bootstrap was in the null distribution, not in the statistic.
The mean of ratios gains 0.080 at n = 60, r = 0.8, nothing at r = 0.6, and loses
0.060 at n = 200, r = 0.8 (*t* = −3.3). Subsampling is also more conservative,
with no rejections at all under a true cone at n = 200. On this design alone the
bootstrap would have stayed the default; the next paragraph is why it did not.

**The bootstrap's mean of ratios over-rejects in more dimensions.** Under a true
cone at n = 200 it rejects 2.0% of the time at p = 2, q = 1, but **9.0% at
p = 2, q = 2 and 24.5% at p = 3, q = 2**, at a nominal 5%. `rDEA::rts.test`
rejects 25.0% on the same datasets, so this is the 2002 procedure, not this
implementation. Subsampling held its size in all three designs (0.005, 0.040,
0.035). `?dea_rts_test` used to recommend the bootstrap's mean of ratios without
qualification. It now has a "Size in more dimensions" section, and subsampling
is the default (see the top of this release).

Why subsampling is conservative is measured too, and the answer is the rate,
not the choice of *m*. At fixed *m* the size is at most 0.010, and power falls as
*m* grows, so the rule's small *m* is right. On a true cone the statistic falls at
n^−0.594 rather than the n^−0.5 used. Over nine designs the gap is not a constant:
faster than theory with one output, equal at p = 2, q = 2, slower at p = 3,
q = 2. So the theoretical rate is kept, and the table is in `?dea_rts_test`.

## A false "infeasible" on a self-referenced radial fit is now retried

The reused LP object can report status 2 for a program that is provably
feasible. Found when `dea_rts_test()` stopped on
`dea_sim(200, 2, 1, returns = 0.6, seed = 9958)`, where `dea(rts = "vrs",
orientation = "out")` returned NA for DMU 130. A fresh object scores it 1, and
the dual agrees. On a self-referenced, non-super fit `lambda = e_o` is always
feasible, so status 2 there is now retried like a numerical failure. Elsewhere
(an external `xref`, `super = TRUE`) infeasibility is real and is still taken as
the answer.

The same rule now covers **every** envelopment sweep: `dea_sbm()` in both forms,
`dea_ddf()`, `dea_add()`, `dea_cost()`, `dea_revenue()` and `dea_weak()`.
`dea_profit()`'s program is feasible for any reference set, so it never treats
status 2 as final. This is applied on the proof, not on an observed failure in
those models. The failure is too rare to measure: a sweep of 3,600 simulated
designs across ten models found none, and found none in the radial model
either with the fix switched off, though the known case still reproduces.
`dea_ddf()` and `dea_add()` also had their own two-stage retry without the
scaling stage; they now use the shared three-stage one.

## A last rung on the solver retry: the primal simplex

The retry for a numerically failed LP went reused object, fresh object, fresh
with "range" scaling, fresh with "mean" scaling. A sweep of 160,000 fits at
n = 50 left 3 DMUs unsolved even so, and a fourth turned up elsewhere. All four
were output-oriented vrs and undominated in every input, the degenerate-vertex
case. The scaling modes recovered at most two of them. Solving with the primal
simplex instead of lpSolve's default dual phase 1 recovered all four. Each
answer is phi = 1, which matches `Benchmarking` and the duality bound.

That is now the last rung, in every sweep. It comes after the scaling modes, so
every case they already recovered gets exactly the answer it got before. The
multiplier (dual) programs used to stop after one rebuild, and one of these DMUs
failed there too; they now climb the same ladder.

## `dea_cross()` no longer loses raters to the solver

The Doyle-Green secondary program had no retry at all, so a solver failure left
that rater's weights `NA` and its row of `cross_matrix` empty. The only warning
was the generic "fewer raters" one, which can't tell a solver failure from a
zero denominator. This was measured, not hypothetical. Over 5,000 simulated
designs at n = 200 and 600 at n = 600, 4 benevolent raters were lost: three
status 5 and one false status 2 on an efficient rater. A fresh object recovered
three. The fourth needed the scaling stage.

The program always has a solution: the rater's own optimal weights satisfy
every row, and the objective is bounded by the normalisation. So it now uses the
shared three-stage retry, with only an optimal status treated as final. The same
sweep then loses no raters. Any rater still lost after every retry gets its own
warning, naming it as a solver failure.

## `?dea_rts_test`'s size-and-power table rendered as garbage

Its `\tab` separators had become literal TAB characters followed by `ab`, so
the table read `ab 0.025 ab 0.000 ...`. Fixed; that was the only file affected.
The bug was never on CRAN: it came in after 1.0.0.

## Interval coverage in more dimensions: the bootstrap's interior collapses

`?dea_subsample` (new section "In more dimensions") and `?dea_boot` now report
coverage beyond the p = 2, q = 1 design. At n = 200, vrs, output, returns 0.9,
100 replications per design, nominal 95%:

| interior coverage | p2 q1 | p2 q2 | p3 q2 |
|---|---|---|---|
| `dea_boot()` | 0.891 | 0.713 | **0.501** |
| `dea_subsample()` | 0.943 | 0.912 | 0.850 |
| paired gain (se) | +0.052 (0.005) | +0.199 (0.007) | +0.349 (0.010) |

The p2 q1 row is a control on fresh seeds and reproduces the earlier figures.
Subsampling's advantage grows with the dimension, but neither method reaches
nominal at p + q of 4 or 5. Counting an `NA` interval as a miss, subsampling
still does not help frontier DMUs in any design. No code changed.

## Subsampling intervals: the m out of n bootstrap

`dea_subsample()` (Simar and Wilson 2011). `dea_boot()` resamples all *n*
observations, and for a boundary estimator that is not known to be consistent —
the score's limiting distribution is driven by how many observations land near
the frontier, and an *n*-out-of-*n* resample reproduces the sample's own boundary
rather than the population's. Subsampling draws *m* < *n* without replacement,
rescales by the convergence rate `dea_rate()` already knows, and inverts.

It also covers the case `dea_boot()` refuses. Free disposal has no smoothed
homogeneous bootstrap — the hull is not convex — and `dea_boot()` stopped with a
pointer to "the subsampling bootstrap of Jeong and Simar (2006), which is not
implemented here." It now is, and that message points at it.

### Does it cover better? At n = 200 yes, at n = 50 no, and never at the frontier

100 replications against `dea_sim()`'s closed-form truth, output-oriented
variable returns, nominal 95%, both methods on the same fit every replication:

| | coverage | frontier | interior | width |
|---|---|---|---|---|
| n = 50, `dea_boot` | 0.814 | 0.794 | 0.819 | 0.170 |
| n = 50, `dea_subsample` | 0.811 | **0.602** | 0.871 | 0.157 |
| n = 200, `dea_boot` | 0.879 | 0.710 | 0.897 | 0.089 |
| n = 200, `dea_subsample` | **0.925** | 0.695 | **0.950** | 0.097 |

At n = 200 the gain is +0.046 with a paired standard error of 0.0047 (*t* = 9.8),
and **interior coverage reaches 0.950 against a nominal 0.95** — the package's
largest documented inference weakness closed rather than narrowed. At n = 50 the
difference is −0.003 and does not resolve: subsampling needs the sample size that
`m → ∞` with `m/n → 0` asks for.

**It never helps the frontier DMUs**, and that is the method's own cost rather
than an implementation problem. Scoring an observation against a *subsample* can
be infeasible — the point lies outside the smaller hull — and the burden falls
on exactly the units an analyst cares about:

| | m = n^0.4 | m = n^0.6 | m = n^0.8 |
|---|---|---|---|
| n = 60, all DMUs | 31.3% | 15.7% | 6.3% |
| n = 60, **called efficient** | **58.1%** | 39.2% | 22.1% |
| n = 60, interior | 26.5% | 11.5% | 3.5% |

The worst single DMU lost 97% of its draws, and a smaller *m* makes this worse at
exactly the rate that makes the asymptotics better. So `n_valid` is reported per
DMU, an interval needs `ceiling(2/alpha)` valid draws or it comes back `NA` with
a warning naming the count, and `?dea_subsample` states the recommendation
narrowly: interior DMUs, a few hundred observations or more.

**Choosing m is the whole difficulty**, and the minimum-volatility rule of
Politis, Romano and Wolf is used. Only candidates with a *full* window are
eligible: a clipped window averages over fewer neighbours, and a standard
deviation over fewer points is smaller for reasons unconnected to stability, so
clipping biases the rule toward the extreme *m*. Observed before the fix — the
rule picked the first grid point at volatility 0.0107 over a mid-grid candidate
at 0.0109, purely because one was scored on four neighbours and the other on
seven. Politis, Romano and Wolf choose *m* for one parameter where there are *n*
intervals here, so the volatility is computed on the mean endpoints and one *m*
serves all; `m_grid`, `endpoint_path` and `volatility` are returned and
`summary()` prints the path, because that aggregation is a choice the method does
not make.

## Weak disposability, the one undesirable-output model that encodes null-jointness

`dea_weak()`, the directional distance function on the weak-disposability
technology (Chung, Färe and Grosskopf 1997), with the variable-returns
formulation of Kuosmanen (2005). This is the third and last of the three routes
the ROADMAP identified for undesirable outputs; `dea_undesirable()` has the two
that are rearrangements of an ordinary program.

Neither of those encodes the one thing everybody believes about pollution: that
you cannot simply stop producing it. Under free disposal a DMU may always cut its
bad output at no cost, so the model will cheerfully prescribe less pollution and
the same product. Weak disposability is an **equality row** on the bads, so they
can be reduced only by moving along the technology.

**Null-jointness is checked, not imposed.** The technology means what it is meant
to mean only if no good output can be had without some bad. That cannot be
written as a constraint — it is a property of the data — so a DMU with positive
goods and zero bads is reported and warned about rather than silently accepted.
One such row lets the frontier claim clean production is already feasible.

### The variable-returns formulation is disputed, and the dispute has a size

Färe and Grosskopf apply one abatement factor to the whole sample; Kuosmanen
(2005) showed that is not the minimal technology and gave a two-vector form in
which each DMU carries its own. Kuosmanen's technology contains Färe and
Grosskopf's — `mu = 0` is always available — so `beta_K >= beta_FG` is an
identity rather than a result. How often the extra freedom is *used* is not, and
**the answer depends almost entirely on the direction**, which neither paper
discusses. 50 replications at n = 60:

| direction | coupling | `mu` used | mean gap | max gap |
|---|---|---|---|---|
| goods_bads | prop | 6.6% | 0.00091 | 0.113 |
| goods_bads | steep | 0.7% | 0.00017 | 0.107 |
| bads | prop | 16.6% | 0.00435 | 0.203 |
| bads | **flat** | **30.0%** | **0.01347** | **0.393** |
| all | flat | 2.1% | 0.00039 | 0.097 |

On the standard goods-and-bads direction the second vector is used for a few per
cent of units and the mean gap is a thousandth — but the largest gap is 0.1 even
there, so the choice bites a few units hard rather than everyone a little.
Asking for bads to be cut and nothing else takes it to 30% and 0.39, which is
exactly when scaling the whole activity back is the attractive move and `mu` is
what permits it.

What it does *not* much change is who is on the frontier: the efficient set
differs for 0.2% to 0.7% of DMUs. The formulation is a question about the size of
measured inefficiency far more than about its classification.

Kuosmanen's is the default, being the one that satisfies minimal extrapolation;
Färe and Grosskopf's is kept for reproducing published results, the same reason
`dea_mult()` keeps the 1982 model. Under `crs` there is no convexity row, `mu`
only adds slack free disposal already allows, and the two are the same program —
`technology` is then ignored and says so.

### Does weak disposability change the answer at all

If it did not, the honest thing would be to say so and point at the one-liner.
Same direction, same data, bad treated as a freely disposable input instead:

| coupling | mean weak | mean strong | difference | rank correlation |
|---|---|---|---|---|
| prop | 0.0508 | 0.0519 | −0.0011 | 0.955 |
| steep | 0.0663 | 0.0697 | −0.0034 | 0.951 |
| flat | 0.0866 | 0.0950 | −0.0084 | 0.917 |

Weak disposability gives the smaller `beta` — the smaller technology, so less
improvement is available — by 2% to 10%, with rankings agreeing at 0.92 to 0.96
rather than exactly. A real difference, and a modest one.

**The gap is largest where the good–bad coupling is weakest**, which is the
opposite of the natural guess. When bads move almost independently of output the
free-disposal model finds plenty of apparently costless abatement — peers with
similar output and much lower emissions — and weak disposability forbids exactly
that. When bads are tightly tied to output there is little free abatement to find
and the two models nearly agree.

## Environments the DMU did not choose (Banker and Morey 1986a, 1986b)

Two functions for the case where part of what a DMU is scored on is not its to
choose — common in exactly the education and health applications DEA is most
used for.

**`dea_categorical()`** handles an environment that is *ordered* but is not a
quantity: a deprivation band, a rurality class. "More deprived" is a rank, not a
number of units of anything, so it cannot be added as an input. The fix is a
restriction on who may be a peer and nothing else — a DMU in category *k* is
scored against categories 1..*k*, which is `xref`/`yref` applied once per
category. Two identities make the output readable: the top category's scores are
exactly the pooled ones, and the bottom category's are exactly an ordinary fit on
that subset.

Banker and Morey's own mixed-integer formulation is **deliberately not built**.
Charnes, Cooper, Lewin and Seiford (1994, ch. 3) are explicit that it
"incorrectly prescribes categories that are undefined or meaningless"; adapting
the solution procedure instead is correct and allows several categorical
variables at once.

Which end is which is asked for explicitly, because getting it backwards does not
error — it silently answers the opposite question. An unordered factor is
**refused**: alphabetical order is not an ordering of environments, and if the
groups genuinely are not ordered (public vs private) the right analysis is a
separate one per group. Nesting also costs sample size, and the cost falls
entirely on category 1, which is scored against its own members alone; a design
comfortable when pooled can fall well below `n >= 3(p+q)` once split, so that is
warned about per category with the category named.

**`dea_nd()`** handles a variable that is continuous but fixed: pupils a school
is sent, a hospital's catchment. `theta` multiplies only the discretionary rows
while the fixed ones stay at the DMU's own level, so a fixed input still
constrains who may be a peer without the DMU being asked to cut it. In the
program that is two edits together — a zero in the `theta` column and the DMU's
own level moved into the right-hand side — and doing only the first would quietly
impose `sum(lambda_j x_ij) <= 0`.

The two stages mean different things, which is worth reading twice. Stage one
scales only the oriented side, so only `nd_x` changes an input-oriented score.
Stage two maximises a sum of slacks, and there *both* masks apply in *both*
orientations, because a slack the DMU cannot act on should earn it no credit
whichever way the program is oriented. That is Banker and Morey's own rule.

### Fixing a variable makes the measured inefficiency larger, not smaller

Every intuition says otherwise. `theta_nd <= theta_ordinary`, always: measured
over 8704 DMU-fits across four technologies and random dimensions the largest
excess was 1.2e-12, solver noise, and on the worked example the mean `theta`
falls from 0.901 to 0.789. Output-oriented the mirror holds.

For `theta < 1` the fixed row `sum(lambda_j x_ij) <= x_io` is *looser* than
`<= theta x_io`, so the feasible set grows and the minimum falls. Economically,
`theta` in the ordinary model is one proportional contraction of every input at
once, so a peer must use proportionally less of everything — pupils included.
Here a peer need only use no more pupils, and the whole contraction lands on the
teachers. The two are not the same quantity measured more or less fairly; they
answer different questions, and a table comparing them as if one corrected the
other is comparing two estimands.

**And non-discretionary outputs are not the mirror image.** "Non-discretionary
input" means a quantity the DMU is handed. "Non-discretionary output" is usually
used for something else — an output influenced only *indirectly*, through inputs,
such as sales through advertising. That is controlled at one remove, not fixed,
and marking it `nd_y` denies the DMU credit for producing more of it. Chapter 21
of Charnes and others flags the confusion as a recurring interpretational error,
so `dea_nd()` prints a message whenever `nd_y` is used rather than leaving it in
the help.

## The multiplicative model: a Cobb-Douglas envelope, and when not to use it

`dea_mult()`, the multiplicative or piecewise Cobb-Douglas model of Charnes,
Cooper, Seiford and Stutz (1982, 1983). **No other package on CRAN implements
it.**

Every other estimator here builds its technology from convex combinations, so
the frontier is piecewise linear and a peer target is an arithmetic average.
That is an assumption about the production function, usually made silently. This
one makes the other assumption — the target is a weighted *geometric* mean,
`prod_j x_ij^lambda_j`, so each facet is a Cobb-Douglas function whose exponents
are estimated rather than imposed. It needs no new solver: taking logs turns a
product into a sum, so the program is the unweighted additive model on
`log(x)`, `log(y)`. The slacks are then log ratios, and `ratio_x` and `ratio_y`
report their exponentials — the factor each input or output could be multiplied
by — so nobody has to remember to exponentiate.

**Units invariance needs `rts = "vrs"`**, because multiplying a column by *c*
translates it in log space and translation invariance of the additive model (Ali
and Seiford 1990) needs the convexity row. The mean objective with one input
column multiplied by *c*:

| rts | c = 1 | c = 10 | c = 1000 |
|---|---|---|---|
| vrs | 0.370673 | 0.370673 | 0.370673 |
| crs | 0.441869 | 0.950590 | 2.187686 |
| nirs | 0.424713 | 0.949094 | 2.187686 |

Under `crs` the answer moves by a factor of five although nothing was done but
record an input in different units: without the convexity row the log-space
technology is a cone through the point `x = y = 1`, which has no meaning and
moves whenever a unit changes. The other technologies still run, with a warning,
because `crs` is the published 1982 model and the 1983 paper's title says what it
was written to fix. That is the opposite of the choice in `dea_undesirable()`,
where the invalid combinations are refused — there nobody had proposed them.

**And `rts` does not mean returns to scale here.** It is a restriction on
`sum(lambda)` in *log* space. `"vrs"` does give a variable-returns Cobb-Douglas
envelope; `"crs"` does not give a constant-returns technology in the original
space.

### The bias runs the other way when the technology is not log-convex

This is the thing to understand before reaching for it. DEA's whole inferential
story rests on the estimated frontier lying *inside* the true one — that is the
bias `dea_boot()` corrects. For this model that holds only if the technology is
**log-convex**, which ordinary convexity does not imply. For a linear frontier
`f = 0.5x1 + 0.5x2`, `log f(e^z)` is log-sum-exp, which is convex, so the log
chord runs *above* the surface: between `x = (2,9)` and `(9,2)` the chord gives
5.50 where the truth is 4.24 — 30% high, with no estimator involved.

Measured in `horserace/multiplicative_experiment.R`, which asks both envelopes
for `max{y : (x0,y) in T}` at the same fixed interior grid so that only the
envelope differs, 100 replications at n = 150:

| true shape | envelope | signed shortfall | % of points above the truth |
|---|---|---|---|
| cobb | log-convex | 0.0089 | 0.0 |
| cobb | convex | 0.0211 | 0.0 |
| linear | log-convex | **−0.0804** | **97.1** |
| linear | convex | 0.0091 | 0.0 |
| ces | log-convex | 0.0174 | 0.0 |
| ces | convex | 0.0239 | 0.0 |

On a genuinely Cobb-Douglas technology the log-convex envelope is 2.4 times
tighter and still inside; on CES, which is neither shape, 1.4 times tighter and
still inside. On a linear technology it sits above the truth at 97% of points —
and it gets worse with n, from −0.046 at n = 80 to −0.080 at n = 150, because the
estimate is converging to the log-convex hull of the technology, which strictly
contains it. More data makes it more confidently wrong.

So this is a maintained hypothesis about the production function, not a drop-in
alternative, and `?dea_mult` says so.

## Undesirable outputs, and the precondition the usual route does not state

`dea_undesirable()`. A bad output --- pollution, defects, non-performing loans,
mortality --- is not an output: free disposal runs the wrong way for it, so
listing it in `y` asks the technology to let a unit produce *more* of it and
rewards a unit for doing so. Two routes, both of which reduce to `dea()` on
rearranged data:

* `method = "translate"`, Seiford and Zhu (2002): replace `b` by `w - b` so that
  more is better, then run the ordinary program.
* `method = "input"`, Hailu and Veeman (2001): put the bad among the inputs. No
  constant, no invariance, every technology and orientation. What it does not
  encode is null-jointness, and that is said rather than glossed.

**The translate route is valid in exactly one cell, and the function refuses the
rest.** `w` is arbitrary, so the answer only means something where the model is
invariant to translating that output. Running this transformation at
`w = max(b)+1, 20, 100, 1000` on a 40-DMU design, the largest change in any
DMU's score:

| rts | input | output |
|---|---|---|
| vrs | **7.0e-11** | 2.5e-01 |
| crs | 1.8e-02 | 2.6e-02 |
| nirs | 4.0e-03 | 2.5e-01 |
| ndrs | 1.8e-02 | 2.6e-02 |

Eight orders of magnitude between the one valid cell and every other, so this is
not a tolerance question — and not "a convex technology" either, since `nirs` is
convex and moves by 4e-3. `deaR::undesirable_basic`'s help says `rts` must be
`vrs` and says nothing about the orientation, which is the half of the
precondition that bites hardest: studying outputs is exactly when a reader
reaches for an output orientation. So `rts` and `orientation` other than `vrs`
and `in` are **refused** under this method, the way `dea_profit()` refuses a
cone.

**The second precondition is numerical, and its failure is silent.** A large `w`
makes the transformed column nearly constant, and after scaling to mean one its
values differ only in the last digits. Writing `rel` for the relative spread
`range(b)/mean(w - b)`:

| `rel` | largest score change | DMUs unsolved |
|---|---|---|
| 1.4e+00 (default) | — | 0 |
| 7.7e-04 | 1.7e-08 | 0 |
| 7.7e-06 | 2.5e-06 | 1 |
| 7.7e-07 | 0.188 | 3 |
| 7.7e-09 | 0.188 | **0** |

The last row is why this is gated: every program reports a clean optimum, nothing
is `NA`, nothing warns anywhere else, and the scores are wrong by 0.188 — the
same shape as the `set.column()` trap in the LP layer. A relative spread below
1e-3 now warns; the default never triggers it.

`slack_bad` is the reducible bad output in the caller's own units under *both*
routes, which is a piece of good luck worth stating: under the translate route
the output slack on `w - b` satisfies `b_peer = b_o - s`, so the slack is the
reduction itself with no sign flip, and under the input route it is an input
slack on `b`, the same quantity.

No cross-package reference values for this one: `deaR` is the only CRAN package
with the feature and cannot be loaded on the development machine, since it
imports `rgl`, which needs `libGLU` from X11. So the checks are the translation
invariance itself, equivalence to transforming by hand and calling `dea()`, and
a monotonicity — a cleaner DMU is never scored worse.

## A test of returns to scale, and a reason not to run it input-oriented

`dea_rts_test()`, the nonparametric test of Simar and Wilson (2002).
`dea_rts()` classifies each DMU and attaches no standard error to anything: a
DMU whose constant- and variable-returns scores differ by 0.001 is classified
exactly as confidently as one whose scores differ by 0.4, and nothing in that
table says whether the *technology* may be taken to be a cone. This tests that,
against a variable-returns alternative, under `h0 = "crs"`, `"nirs"` or
`"ndrs"`.

**Both aggregations, and the direction fixed once.** Scores enter on the
package's common (0, 1] scale, so the statistic lies in (0, 1] and the test
rejects for **small** values in both orientations, and `mean_of_ratios` is
exactly the mean of `dea_rts()`'s `scale_eff` column. The per-DMU tests come
free from the same replications and are reported at the Sidak level
1 - (1 - alpha)^(1/n) rather than at `alpha`, since there are n of them.

**The statistic agrees exactly with both packages that have this test, and the
p-value convention does not.** Input-oriented, `ratio_of_means` and
`mean_of_ratios` match `rDEA::rts.test`'s `w_hat` and `w48_hat + 1` and
`npsf::nptestrts`'s `sefficiencyMean` and `mean(sefficiency)` to 1e-13, and the
non-increasing versions match `nrsOVERvrsMean` and `mean(nrsOVERvrs)` to the
same tolerance. Output-oriented, npsf aggregates on the `phi` scale where this
package and rDEA aggregate on `1/phi`; on the recorded design that is 1.221348
against 0.858356, and the reciprocal of the first is 0.818767, not the second,
because a mean does not commute with a reciprocal. Both are legitimate
statistics; the scale is now stated rather than inferred. The p-value here is
(count + 1)/(B + 1) rather than count/B, so it is never exactly zero --- which
`npsf::nptestrts` does print, from 100 draws.

**The finding worth the item: on a bounded input support the input-oriented
version of this test is not valid, and no bootstrap repairs it.** The
variable-returns program cannot put `sum(lambda_i x_ij)` below `min_i x_ij`,
because a convex combination of the sample's *j*th input is at least its
smallest value. So a DMU whose restricted projection needs
`theta * x_oj < min_i x_ij` in any input *j* has `theta_vrs > theta_crs` for a
reason that has nothing to do with returns to scale, and no sample size removes
it. Measured on `dea_sim(returns = 1)`, where the technology **is** a cone and
the null is exactly true, so a consistent statistic must approach 1:

| n | 80 | 200 | 800 | 3200 |
|---|---|---|---|---|
| input, ratio of means | 0.887 | 0.903 | 0.894 | 0.898 |
| output, ratio of means | 0.970 | 0.985 | 0.991 | 0.997 |

The input-oriented statistic does not converge, so that test rejects a true null
with probability tending to one. Splitting the same designs on exactly the
condition above separates a consistent statistic from a constant: at p = 1 the
reachable DMUs give 0.982, 0.991, 0.9991, 0.9995 and the 34% that are not
reachable give 0.755, 0.751, 0.771, 0.776. This is the same identification
problem `dea_sim()`'s `x_range` argument exists for, reaching a test instead of
a convergence rate.

So `reachable` is reported per DMU, printed, and warned about past a quarter of
the sample. The benign case is not "none flagged" but "a share that *shrinks*
with n": output-oriented on the same cone that share runs 0.188, 0.020, 0.050
where input-oriented it holds at 0.362, 0.340, 0.338. Neither
`npsf::nptestrts` nor `rDEA::rts.test` reports anything of the kind, and both
will run the input-oriented test on such a design without comment.

**The size of the test, measured against a known truth.** `dea_sim(returns = 1)`
is a cone, so H0 is exactly true. Rejection rate at a nominal 5%, output
oriented, B = 400, from `horserace/rts_test_experiment.R`:

| | n = 60, r = 1 (size) | n = 150, r = 1 (size) | n = 60, r = 0.8 | n = 60, r = 0.6 |
|---|---|---|---|---|
| ratio of means | 0.025 | 0.000 | 0.020 | 0.155 |
| mean of ratios | 0.050 | 0.010 | 0.185 | 0.780 |
| `rDEA::rts.test` | 0.025 | 0.000 | 0.035 | 0.175 |
| `npsf::nptestrts` | **0.315** | **0.240** | 0.680 | 0.990 |

`npsf::nptestrts` rejects a true null 31.5% of the time, which was predicted from
its source before the run rather than found afterwards: it draws a fresh
pseudo-sample inside its DMU loop, so a replication averages over *n* independent
pseudo-samples instead of one and its null distribution is too narrow. Its power
columns are therefore not comparable to the others.

**Two things in that table are not flattering and are why it is here.** Size is
*conservative* rather than nominal and becomes more so with n, and power is low:
at `returns = 0.8` the ratio of means rejects 2.0%, below its own size, and at
`returns = 0.6` only 15.5%. `rDEA` sits at 3.5% and 17.5% on the same datasets,
so this is the Simar and Wilson (2002) procedure rather than this implementation.
Of the two statistics the **mean of ratios** dominates on this design — 0.780
against 0.155 at `returns = 0.6`, paired *t* = −18.2 — and nothing measured here
recommends the ratio of means.

Not implemented, and the table above is the measured case for it: Simar and
Wilson (2011) show the full-sample bootstrap used here is not consistent for
tests of this kind and propose an *m* out of *n* subsampling alternative.
`?dea_rts_test` says so; this function is the 2002 procedure, which is what both
CRAN packages provide.

## Two-stage efficiency regression, done the way Simar and Wilson say to

`dea_reg()`, implementing Algorithms #1 and #2 of Simar and Wilson (2007).
Regressing DEA scores on covariates is one of the most common things done with
DEA and one of the most common things done wrong.

**Why not OLS, and why not Tobit.** The scores share an estimated frontier, so
they are correlated by construction in a way that depends on the sample, and
conventional standard errors do not describe their sampling distribution. Tobit
does not fix it: censoring is a statement about how a variable is *observed*,
and the mass at the frontier here is an artefact of a boundary estimator, not a
censored observation of something else. So the efficient DMUs are **dropped**
rather than censored — once it is known the frontier was hit, that observation
says nothing further about `z`.

**The response is Shephard's distance, so the signs read backwards.** The
regression is in `delta >= 1` (`1/theta` input-oriented, `phi` output-oriented)
truncated at 1, so a *positive* coefficient means *less* efficiency. That is
what the paper reports and it is the opposite of what a reader expects, so
`print()` says it on every fit.

**How much this matters, measured rather than asserted.** 200 replications at
n = 150 on a design whose `beta` is known, against a nominal 95% interval:

| | Algorithm #1 | Algorithm #2 | OLS on `delta_hat` |
|---|---|---|---|
| intercept bias | -0.070 | **-0.039** | +0.052 |
| intercept coverage | 0.650 | **0.785** | 0.440 |
| slope 1 bias | -0.015 | **+0.005** | -0.160 |
| slope 1 coverage | 0.900 | **0.905** | **0.065** |
| slope 2 bias | +0.009 | **-0.001** | +0.083 |
| slope 2 coverage | 0.885 | **0.920** | **0.000** |

The naive route's slope intervals essentially never contain the truth, and its
slope bias is ten times Algorithm #2's. Between the two algorithms, #2 is
nearer the truth for every coefficient — compared on the same 200 datasets,
paired |t| of 13.4, 3.8 and 4.4 — but on interval *coverage* it beats #1 only
on the intercept (+0.135, paired se 0.027); for the slopes both sit near 0.90
and the difference is not resolvable. Neither reaches nominal on the intercept,
which is where the frontier bias concentrates. `horserace/twostage_experiment.R`
in the development repository is the script.

**The truncated-regression MLE is written here**, since neither `truncreg` nor
`npsf` is a dependency or will become one. It is pinned against both:
coefficients agree with `npsf` to 9e-9 and with `truncreg` to its own optimiser
tolerance. Recording the **log-likelihood** as well as the coefficients is what
caught the first version dropping the `0.5*log(2*pi)` constant — invisible in
every coefficient, since it does not move the optimum, and off by `n * 0.9189`
in `$logLik`.

**A note on pairing that refines the rule this package has applied twice
before.** All three methods see the same datasets, so their differences are
paired. For the two Simar-Wilson algorithms pairing shrinks the standard error
by 1.3x-1.6x, as expected. For either of them against OLS it **inflates** it by
about 1.2x, because their coverage indicators are negatively correlated.
Pairing gives the standard error the design supports; smaller is a frequent
consequence and not the point.

## Weight restrictions, assurance regions and the cone-ratio model

`dea_wr()`, with restrictions built by `wr_bound()` (Dyson and Thanassoulis
1988), `wr_ratio()` (assurance regions, Thompson et al. 1986) and `wr_linear()`
(Wong and Beasley 1990), combined with `c()`. And `dea_cone()`, the cone-ratio
model of Charnes et al. (1989).

**It is a separate function rather than an argument to `dea()`, and the reason
is the part worth reading.** With restrictions imposed the envelopment and
multiplier forms stop being interchangeable. Strong duality still holds, but
the dual of the restricted multiplier program is not the ordinary envelopment
program: it carries one extra non-negative term per restriction, entering the
constraints in exactly the place a slack does. Those residue terms are not
slacks, and the `lambda` beside them does not project the DMU onto a point of
the technology.

So `dea_wr()` returns the score and the weights and nothing else. `peers()` and
`slacks()` on the result **raise an error that explains why**, rather than
returning something plausible. Passing all this through `dea()` would have
meant one object where `$lambda` sometimes means what it says and sometimes
does not.

With `restrictions = NULL` the two forms can still be compared, and the tests
assert they agree across all four technologies and both orientations. That is
the anchor that makes the restricted results believable.

Three things checked because they could fail quietly:

* **Restrictions are in the caller's units.** The solver divides each column by
  its mean, so a restriction's coefficients are divided by the same factors on
  the way in. Getting that wrong imposes a different restriction without
  erroring, so the test requires the restricted score to be identical with
  `scaling` on and off, and to follow a change of units.
* **A restriction can only make a DMU look worse** — the input-oriented
  maximum falls, the output-oriented minimum rises. A restriction that improved
  a score would mean a row written with the wrong sign.
* **`dea_cone()` and `dea_wr()` agree where both can express the same cone.**
  They are not wrappers for each other: one transforms the *data* and calls
  `dea()`, the other adds *rows* to the multiplier program, and the bridge
  between them is the polar cone. On a binding case they agree to 1e-12.

**Restrictions are also the one place a DEA program here can be infeasible on
ordinary data**: ask for weights no price vector satisfies and there is no
answer. Those DMUs are `NA` with a warning that points at the restrictions
rather than at the data, because an unrestricted fit of the same data cannot
fail that way.

Cross-checked against `Benchmarking::dea.dual()`, which takes ratios against
the first input and the first output. **Which of its rows is which was pinned
by measurement**, with deliberately asymmetric bounds so the two readings could
not both fit — reading them the other way round moves the scores by 0.30 — and
the reference design is one where the restriction binds by 0.32, so the
comparison can fail.

## Panel data, and the Malmquist productivity index

`dea_panel()` and `dea_malmquist()`. The index is Fare, Grosskopf, Norris and
Zhang (1994), computed for every pair of consecutive periods, decomposed into
efficiency change and technical change, and efficiency change further into a
pure and a scale part.

**The panel is its own object on purpose.** It is the prerequisite for four
things rather than one — this index, window analysis, the Malmquist-Luenberger
index and the Hicks-Moorsteen family — and an interface designed around
whichever arrives first ends up with a `period` argument that means something
slightly different in each. It takes long format: one row per DMU per period,
`id` and `period` given as vectors, column names or formulas, exactly as `x`
and `y` already are.

**The period order is data, not a guess.** A factor's levels are honoured as
given; anything else is sorted, which is right for numbers and ISO-like dates
and wrong for `"Q1"`, `"Q10"`, `"Q2"`. Reversing the order inverts every index
built on the panel, so the object prints the order it settled on, and a test
asserts that reversing it really does invert the result rather than being
cosmetic.

**An unbalanced panel is an ordinary case.** Each period pair uses the DMUs
observed in both, and `summary()` reports how many that is and how many
observations went unmatched.

**The four distance functions are named observation-then-technology.** `d_tf`
is the to-period observation on the from-period technology. Each is an ordinary
`dea()` fit with `xref`/`yref` pointing at the other period — the mixed terms
are the reason that separation exists — and the naming is spelled out because
swapping the two mixed terms replaces efficiency change with its reciprocal and
nothing errors.

**A convention the field is split on, settled by checking two packages rather
than one.** This package follows Fare et al.: the index is built from Shephard
distance functions, so `M > 1` is growth whichever side it is measured from.
`productivity::malm()` agrees in both orientations. `Benchmarking::malmq()`
builds the index from the native scale of each orientation instead, so **its
output-oriented index is the reciprocal of this one**. Neither is wrong; a
number copied between them without checking is. `malmquist_productivity.csv`
pins the values, and `tools/make_reference_values.R` asserts both the agreement
and the reciprocal — including that the two are not merely equal, so that the
note stops being true loudly rather than quietly.

**The default is `rts = "crs"`, and that is not laziness.** The mixed distance
functions can be *infeasible* under variable returns, because a convex hull
cannot extrapolate to a point outside it while a cone can always be scaled to
reach one. `"vrs"` is allowed; the infeasible terms are `NA` and the count is
reported per period pair.

**The pure/scale split is an identity, and is tested as more than one.**
`EC = PEC * SEC` follows by cancellation, so checking that product establishes
nothing — it cannot fail. The test compares each piece against the same
quantity computed from independent variable- and constant-returns fits. The
split is also refused outside `"crs"`, where it would be a column of ones under
`"vrs"` or some other decomposition of some other index under `"nirs"`/`"ndrs"`.

## The range directional model, and the DDF's first cross-package check

`dea_ddf(direction = "range")` is the range directional model of Portela,
Thanassoulis and Simpson (2004): the direction is the vector from each DMU to
the *ideal point* of the reference set, the corner of its bounding box that is
best in every coordinate at once. `dea_profit()` takes it too.

It needed no new linear program — `dea_ddf()` already accepted a per-DMU
direction matrix — and what it buys is two properties, both of which hold under
`rts = "vrs"` and are tested as such:

* **`beta` lies in `[0, 1]`** and reads as the fraction of the distance to the
  ideal point the DMU could travel. Under variable returns `X'lambda` is a
  convex combination of the reference inputs and cannot fall below their
  minimum, which forces the bound.
* **`beta` is translation invariant**, which is the reason to reach for this
  model: negative inputs or outputs need no translation before fitting, and the
  answer does not depend on one. The test asserts the crs half too — that the
  invariance *fails* under a cone — because a one-sided test would pass just as
  well if the invariance came from somewhere other than the `vrs` row.

Three decisions that are not obvious:

* **The range is taken over the reference set**, not the evaluated set, because
  the reference DMUs span the technology and the `[0, 1]` bound is a statement
  about that technology. `"mean"` still uses the evaluated set; it is only a
  scale and nothing rests on which set it comes from.
* **A DMU outside the reference set's box** — only reachable with a separate
  `xref`/`yref` — has that coordinate's direction clamped to zero with a
  warning, rather than pointing backwards and asking an input that already
  beats the whole technology to grow.
* **A DMU that IS the ideal point** gets `beta = 0` with no program solved and
  `NA` peers, with a warning. Its direction is zero, so the program would be
  *unbounded* rather than infeasible. `dea_profit()` cannot do the same: the
  Nerlovian measure divides by `w'g_x + r'g_y`, which is zero there, and it now
  says so.

**And the directional model now has a cross-package reference, which it never
had.** `tests/testthat/reference/ddf_Benchmarking.csv` pins
`Benchmarking::dea.direct()` for four directions against four technologies, 640
values, agreeing to 3e-12. That gap mattered more here than anywhere else in
the package, because the direction is an *argument*: a misread convention would
show up in no other model. Two of `dea.direct()`'s own conventions had to be
pinned by measurement first — `objval` is beta and `eff` is not, and
`ORIENTATION = "in-out"` is the general direction, while `"in"` and `"out"`
zero half the direction whatever `DIRECT` says.

The design behind those values is one where every restriction binds against
*both* of its neighbours. The first one tried sat entirely in the
decreasing-returns region, where `nirs` collapses onto `crs` and `ndrs` onto
`vrs`, so half the technologies were never separately exercised while a
`vrs`-only gate passed anyway.

## `?dea_boot` on the cost of `B`, and on where these intervals are calibrated

Two documentation corrections, both from measuring rather than reasoning.

**Cost is not linear in `B`.** `?dea_boot` said "cost is linear in `B` and the
whole run is `B` times the cost of one fit". It is not: the original fit and the
reference technology are computed once and do not scale with `B`. Measured over
300 replications, that fixed part is about half the cost of a `B = 200` run and
four independent implementations agree on it, so raising `B` tenfold costs about
five times the time rather than ten. The help now says so, in both places it had
the old claim. An earlier 30-replication measurement read as linear; medians
taken under different machine load are not comparable.

**The frontier/interior split is where this implementation's calibration lies,
so the help now gives the numbers.** `?dea_boot` already said coverage should be
judged separately for frontier and interior units. On a variable-returns design
with two inputs and one output, at 300 replications, these intervals cover 0.887
of the frontier units against 0.593 of the interior ones at n = 50, and 0.829
against 0.723 at n = 200, nominal 0.95. The frontier figure is the best of the
four implementations raced in the development repository's harness; the interior
figure is not. A single averaged coverage number hides that, which is the reason
the split was worth documenting in the first place.

No code changed.

## Free disposal now reports an unsolved DMU as unsolved

Reported by GitHub Copilot on issue #1, and confirmed: `rts = "fdh"` returned
`integer(n)` as its status vector, so **every** DMU looked like an optimal
solve -- including those with no dominating peer, whose efficiency is `NA`
because the score does not exist.

The effect was that `$status` could not distinguish a valid free-disposal score
from one that could not be computed, and `dea()` had nothing to warn about. On
identical data both `rts = "vrs"` and `dea_sbm()` returned status 2 and warned;
free disposal was alone in staying silent. It now returns 2 and warns like
everything else, with wording that says free disposal needs one dominating
reference DMU rather than a combination of them.

This can only fire against an external `xref`/`yref`. A self-referenced fit is
unaffected, because every DMU dominates itself.

`?dea` now documents what the three status codes mean rather than only what 0
means.

## A startup message, and a citation that keeps up with the version

Attaching the package now prints its version and points at `citation('DEA')`,
matching `sfa`.

`inst/CITATION` used to write the version out by hand, so it went on claiming
1.0.0 after the package moved past it. It now reads `meta$Version` from the
DESCRIPTION, which is what makes the startup message's advice true. Author
names are also split into given and family parts, so BibTeX no longer braces
each one as a literal and author-year styles cite "Bernstein et al." rather
than "David H. Bernstein et al.".

## Why you cannot test the bootstrap's homogeneity assumption by regression

`?dea_boot` has said since 1.0.1 that the Simar-Wilson (1998) bootstrap assumes
inefficiency does not depend on the input-output mix. It now also says what
happens if you try to check that by regressing the estimated scores on the
inputs and outputs: the test rejects on data that satisfy the assumption, in
100 per cent of 200 samples drawn from a DGP that satisfies it by construction.

The estimator manufactures the association. Scores are all measured against one
frontier estimated from the whole sample, and the DEA bias is larger in sparse
regions than in dense ones, so the correlation between an input and the
*estimated* score is -0.36 where the correlation with the *true* score is +0.04.

A null simulated from the fitted homogeneous model removes that objection and
still does not give a usable test. The measurement is kept, reproducible, in
`horserace/homogeneity_experiment.R` of the development repository, along with
why neither route works.

## Complementary slackness now ties the peers to the multipliers

The `u0` sign table is the part of this package most likely to be silently
wrong: getting a sign backwards does not error, it solves a different
technology's program and returns a plausible number. It had two guards. Neither
was enough on its own.

Feasibility of the weights has **no** teeth against a sign error at all --- with
the table deliberately inverted the weights stay feasible to 1e-12, because
they are then a valid price vector for a different technology. Value agreement
against the envelopment form does catch it, but only where the returns-to-scale
restriction binds, which is why that test carries a `skip_if`.

The new check has teeth everywhere. For a linear program, complementary
slackness holds between *any* optimal primal solution and *any* optimal dual
solution, so a reference DMU carrying positive `lambda` must have its multiplier
constraint exactly tight --- even though the two programs are solved
independently here, and even though the weights are non-unique at an efficient
DMU. Measured against an inverted table, the residual at a positive `lambda`
goes from 1e-12 to between 0.4 and 1.6 in all four of nirs/ndrs by in/out.

The feasibility test also now runs in both orientations rather than the input
one alone; the output form's constraint has the opposite sense, and it was
untested. And the same slackness check now runs against a reference set of a
different size from the evaluated set --- 12 scored against 50 --- because with
`n == nref` every place that indexes a reference column by `n` still works,
which is how one such bug once survived every self-referenced test.

## A fourth silent failure, this time in the multiplier program

Found while adding the complementary slackness check above, which is the point
of adding it.

1.0.2 fixed two places where a linear program failed and said nothing, and
1.0.3 fixed a third. The multiplier (dual) sweep was the fourth and last: it
had neither the retry nor the reporting. A dual that failed returned `NA`
weights while `status` --- which describes the *envelopment* program --- went
on saying 0. The dual's own code was recorded in `mult_status`, and nothing
ever read it.

**Only super-efficiency fits were affected.** Ordinary fits show no dual
failures at all, including at n = 800 under either technology.

**The retry.** The same lpSolveAPI basis carryover as in 1.0.2: on a 40-DMU
constant-returns super-efficiency fit, four DMUs came back infeasible on the
reused program and solved to optimality on a fresh one. Note this is retried
where the envelopment sweep deliberately does *not* retry an infeasible
program. In the dual that reasoning inverts --- if the envelopment program is
feasible and bounded, strong duality makes its dual feasible and bounded too,
so an infeasible dual is a contradiction rather than an answer.

**The reporting** masks the documented case: under super-efficiency an
infeasible envelopment program has an unbounded dual, and warning about it
would be noise about an answer already given as `NA`. The mask is on the
*pairing* --- a dual failure whose envelopment program was infeasible --- and
not on the status code, because the solver does not name that case
consistently: one DMU reported it as 5 on five successive fresh programs. A
dual that fails where the envelopment program solved is still reported.

`?dea` now documents `mult_status`, which was returned but never described.

## Three more bugs, from auditing every solve site

The multiplier fix above was the fourth program that could fail and say
nothing. That made the pattern worth chasing to the end rather than one more
time, so every one of the package's ten linear-program solve sites was checked
for the three things the earlier four were missing: the status recorded, a
retry on a fresh program, and the failure reported.

**`dea_ddf()` never reported an unsolved DMU.** The fifth instance, and
reachable from ordinary code rather than a contrived program:
`direction = "in"` holds the output direction at zero, so a DMU whose outputs
exceed everything the reference set can produce has no feasible point at all.
It returned `beta = NA` in silence. Established the same way as the free
disposal bug in 1.0.3 --- by contrast on identical data, where `dea()` warned
and `dea_ddf()` did not, with both reporting the same status vector.

**The additive sweep lost a DMU it could have solved.** It reported failures
but never retried them, and the failure is the same lpSolveAPI basis carryover
fixed elsewhere in 1.0.2: one DMU of 1200 under variable returns gave status 5
on the reused program and status 0 on a fresh one, five times out of five.

This changes a documented behaviour. The unweighted measure at a 1000:1 column
spread used to lose a DMU outright; it is now recovered, and the recovered
answer is right --- solved independently under four `lpSolve` scaling modes the
objective is 8e-9 to 2.5e-8, zero to within the noise that spread produces, and
the DMU is efficient. The conditioning warning still fires. Users simply no
longer lose a DMU on top of it.

**`dea_cross()` returned `NaN` and `-Inf` for a DMU nobody could appraise.**
Every rater's weights value an all-zero-input DMU at zero, so the
cross-efficiency ratio has no denominator, and averaging with `na.rm = TRUE`
turned that into `NaN` with `spread` of `-Inf` --- explained to the user only
by base R's "no non-missing arguments to max". Both are now `NA` with a warning
that says what happened. A DMU appraised by only *part* of the panel is now
warned about too: that case produced not a missing answer but a plausible wrong
one, a mean over fewer raters reported as though the whole panel had spoken.

Suite 839 -> 857 assertions, none skipped.

## The retry guard now covers every sweep, and is tested directly

1.0.3 left `dea_sbm()` and the price models without the rebuild-on-failure
guard, on the grounds that no failure could be produced in either. **That was
wrong, and wrong because the search was incomplete:** it exercised the
non-oriented slacks-based program and never the oriented one. A wider search
finds the oriented measure failing readily --- nine configurations, including
n = 150 at seed 12, where DMU 108 returns lpSolve status 5 on the reused
program.

As everywhere else, the failure is recoverable and the recovered answer is
right: solved independently under four `lpSolve` scaling modes, that DMU's rho
is exactly 1 in all four, and the package now reports exactly 1 where it
previously reported `NA`.

**The guard is now one function.** `.lp_solve_retry()` holds the rule that was
being re-derived at each sweep, including which statuses are answers rather
than failures --- infeasible is an answer for an envelopment program and is not
retried, while for the multiplier program an infeasible dual contradicts strong
duality and is. It is used by the slacks-based, additive, directional, cost,
revenue and profit sweeps.

**And it is tested directly**, not only through a sweep. A rare branch whose
first real execution is the day it matters has never been run, so the retry is
driven with one-variable programs of known status: a solved program is not
rebuilt, an infeasible one is not rebuilt, anything else is rebuilt once, and
the caller receives the *fresh* program rather than the failed one.

Nothing else moved. On 800 DMUs the cost, revenue, profit and non-oriented
slacks-based scores are bit-identical before and after; the only changed number
in the package is the one DMU that used to be lost.

## plot() now draws the object, on every class

`plot.dea` was the only plot method, and what happened to the other five
classes was worse than having none.

`dea_price`, `dea_cross` and `dea_sim` all carry components named `x` and `y`
--- the input and output matrices. R's generic therefore fell through to
`plot.default`, which **found** them and silently drew the raw inputs against
the raw outputs: a plausible-looking scatter with nothing to do with a price
decomposition or a cross-efficiency ranking. `dea_rts` and `dea_boot` have no
such components, so the same fall-through failed instead with *"'x' is a list,
but does not have components 'x' and 'y'"* --- a true statement about
`plot.default` and a baffling one about a returns-to-scale object.

Five methods now draw what each object is for, and each returns the plotted
data invisibly so it can be redrawn another way:

* `plot.dea_boot` --- the standard caterpillar: DMUs sorted, interval as a
  segment, bias-corrected estimate on it, and the raw score marked too, because
  the distance between the two *is* the bias being corrected.
* `plot.dea_rts` --- scale efficiency against `sum(lambda)` under constant
  returns, coloured by class. That puts the classification and its own evidence
  in one picture: the rule is that `sum(lambda)` below 1 is the
  increasing-returns region, and an early version of this package had that
  inverted.
* `plot.dea_cross` --- the range of appraisals each DMU receives, with its
  self-appraisal marked. The mean is what `eff` already reports; the spread is
  what the matrix adds.
* `plot.dea_price` --- technical against allocative efficiency, with contours
  of constant overall efficiency taken from the data rather than a fixed
  ladder, which would otherwise fall off the panel whenever efficiency is
  confined near 1.
* `plot.dea_sim` --- the sample under its true frontier for one input and one
  output, and the distribution of true efficiency otherwise.

All five handle the `NA`s these objects are documented to produce: an
infeasible super-efficiency DMU, or a rated DMU that no rater could appraise.

`print` and `summary` are now tested on every class too, and on the `NA` shapes
the estimators are documented to produce, along with all four bootstrap
bandwidth rules --- only the default had ever been exercised.

Found by measuring test coverage rather than by guesswork: the methods were
most of what the suite never reached. Coverage 88% to **93%**, with `R/rts.R`
and `R/sim.R` going from 66% and 82% to complete.

# DEA 1.0.2 (development version, not released to CRAN)

Two silent defects in the radial path, both in how solver failures were
handled. No interface changes.

## Failed DMUs were not reported

`dea()` was the only entry point that never called the internal reporter that
`dea_sbm()`, `dea_add()` and the price models have always used. A DMU whose
linear program failed came back as `NA` with nothing said about it.

Worse, `.dea_radial()` never read the **second stage's** status at all. The
radial score is found first and the slacks by a second program from that
projection; if the second one failed, its `NA` slacks were stored while
`status` kept the first stage's `0`. The fit then reported a DMU as solved,
with missing slacks, and `efficient` quietly `NA`.

Both are fixed: stage two's status is recorded, and `dea()` reports. Under
`super = TRUE` an infeasible program is the documented result rather than a
fault, so those stay silent.

## The failures themselves are fixed

Those two bugs were hiding **56 of 1200 DMUs failing numerically** on a
variable-returns fit — about 5%, growing with `n`, and absent under constant
returns.

The cause is not tolerance. The package builds one linear program per
(technology, orientation) and rewrites only the right-hand side for each DMU,
which is where its speed comes from — but `lpSolveAPI` carries basis and
factorisation state on that object, and for some right-hand sides the inherited
state is bad enough that the solve gives up. Of those 56 failures, loosening
`epsel` from 1e-12 to 1e-9 fixed one, every scaling mode fixed at most a
quarter, and `guess.basis()` fixed one — while rebuilding the object fixed all
56.

So a failed solve is now retried once on a fresh program. Failures are rare
enough that the rebuild costs little, and none of the tested designs — up to
n = 1200 across five technologies and both orientations — now leaves any DMU
unsolved.

# DEA 1.0.1 (development version, not released to CRAN)

Documentation and testing only. **No user-visible behaviour changes**: every
function returns exactly what it returned in 1.0.0.

## Exact property tests

A new test file asserts properties rather than values — statements that must
hold for every estimator, on any data, with no reference answer to compare
against. A value test catches a wrong formula; a property test catches a wrong
*index*, which produces plausible numbers on the fixture it was written against
and survives comparison with another package that makes the same slip.

Every estimator is registered in one table and every applicable property
applied to each: invariance to rescaling each column separately, invariance to
the order of the rows, invariance to duplicating a DMU, monotonicity in the
reference set, agreement between the envelopment and multiplier solutions,
and the cross-model identities tying `dea_ddf()` to `dea()` (`beta = 1 - theta`
for a direction of `x`, `beta = phi - 1` for a direction of `y`). The
estimators that are *not* units invariant — the unweighted additive model and a
fixed-direction directional model, both by design — are asserted to remain so,
since silently gaining an invariance is as much a defect as losing one.

One property is asserted to **fail**, and it is the reason `dea_cross()`
defaults to `secondary = "benevolent"`. Without a secondary goal the
cross-efficiency weights are not determined, and reordering the rows of the
data moves the scores by about 1e-2 — first order relative to the scores
themselves. With either Doyle-Green secondary goal the answer is invariant to
1e-8.

## Fewer dependencies

**`Benchmarking` and `DJL` have been removed from `Suggests`.** A DEA package
should not make rival DEA packages a dependency of any kind: CRAN installs
Suggests in order to check, so their breakage becomes this package's check
failure, and a reader assessing what `DEA` costs to install should not find the
field listed underneath it.

Installing `DEA` now pulls in exactly one package that is not part of R itself
— `lpSolveAPI`, which has no dependencies of its own.

Nothing was lost from the test suite. The two packages were used only to
confirm that this one solves the same linear programs, behind
`skip_if_not_installed()` — which meant the comparison was **silently skipped
on any machine without them**, including most of CRAN's. Their answers are now
recorded in `tests/testthat/reference/`, and the suite compares against those
unconditionally, on every machine. The live comparison still happens, and still
covers every technology and orientation; it just happens in a maintainer script
that is not shipped, and which refuses to update the recorded values if this
package and theirs ever disagree.

## `?dea_boot` now maps onto the published algorithm

Two new sections. **The algorithm, step by step** ties each of the eight steps
of Simar and Wilson's (1998) Algorithm #1 to what the code does, including the
bandwidth (computed on the reflected `2n` points, not on the `n` scores), the
variance correction after smoothing, the folding rule at the boundary, and the
exact form of the interval.

**What is assumed, and when it fails** states, for the first time, that this is
the *homogeneous* bootstrap: it assumes the inefficiency distribution does not
depend on the input-output mix, and where that fails the procedure is not
consistent. The remedy is the heterogeneous bootstrap of Simar and Wilson
(2000), which this package does not implement. The existing refusals for
free-disposal-hull and super-efficiency fits are given their reasons in the
same place.

# DEA 1.0.0

First release.

**This package succeeds `DEA` 0.1-2**, published in 2008 by Zuleyka
Diaz-Martinez and Jose Fernandez-Menendez and archived shortly afterwards. Both
are authors of this package.

The two cover the same ground — the 2008 package had CCR, BCC, additive and
slacks-based models in envelopment and multiplier form — but **no code is
carried over**. The 2008 package bundled a C implementation of the simplex
method from GLPK; this one has no compiled code at all and solves through
**lpSolveAPI**. The implementation is new throughout and the API is entirely
different:

| `DEA` 0.1-2 | here |
|---|---|
| `dea.ccr.io.env()`, `dea.ccr.oo.env()`, `dea.bcc.io.env()`, `dea.bcc.oo.env()` | `dea(rts = "crs" / "vrs", orientation = "in" / "out")` |
| `dea.ccr.io.mul()`, `dea.ccr.oo.mul()`, `dea.bcc.io.mul()`, `dea.bcc.oo.mul()` | `dea(..., multipliers = TRUE)`, then `multipliers(fit)`: one matrix, columns `v_<input>` and `u_<output>` |
| `dea.sbm.ccr()`, `dea.sbm.ccr.io()`, `dea.sbm.ccr.oo()`, `dea.sbm.bcc()`, `dea.sbm.bcc.io()`, `dea.sbm.bcc.oo()` | `dea_sbm(rts = "crs" / "vrs", orientation = "none" / "in" / "out")` |
| `dea.add.env()` | `dea_add(measure = "unweighted")`, plus the normalized RAM and MIP measures |
| `dea.add.mul()` | `dea_add()` for the slacks; `dea(..., multipliers = TRUE)` for the supporting weights |

All sixteen entry points of 0.1-2 are covered, envelopment and multiplier form
alike. Code written against them will not run: the names, the arguments and the
return values are all different. The version number starts at 1.0.0 rather than
0.1.0 because 0.1.0 would rank *below* the archived 0.1-2 under R's version
ordering.

## Prices, and weights

* `dea(..., multipliers = TRUE)` solves the **multiplier (dual) program** at
  each DMU and returns the optimal weights `v` on the inputs, `u` on the
  outputs and the returns-to-scale intercept `u0`, in the caller's own units.
  `multipliers(fit)` puts them in one matrix. For an *efficient* DMU these are
  not unique -- there is a whole face of optimal weight vectors -- and the
  documentation says so rather than leaving it to be discovered.

* `dea_cost()` and `dea_revenue()` -- cost and revenue efficiency, each
  factoring **exactly** into technical times allocative, so a DMU that sits on
  the frontier while buying the wrong mix for its prices is visible as such.

* `dea_profit()` -- Nerlovian profit inefficiency, the profit gap normalized by
  the value of a direction. It *adds* into technical plus allocative rather
  than multiplying, because observed profit is routinely zero or negative and a
  ratio is undefined exactly where the question matters. Constant and
  non-decreasing returns are refused: maximum profit over a cone is unbounded
  as soon as one reference DMU is profitable.

* `dea_cross()` -- cross-efficiency, with the Doyle and Green (1994)
  benevolent and aggressive secondary goals. Plain cross-efficiency depends on
  which vertex of an optimal face the solver stopped at, and the spread is
  first-order rather than numerical; running both goals brackets it. On
  `charnes1981` the constant-returns model calls 19 of 70 sites efficient and
  cannot rank them, and cross-efficiency ranks all 70 with no ties.

## Estimators

* `dea()` — radial Debreu-Farrell technical efficiency under constant
  (`"crs"`), variable (`"vrs"`), non-increasing (`"nirs"`) and non-decreasing
  (`"ndrs"`) returns to scale, and under free disposal (`"fdh"`), in either
  orientation. Optional second-stage slack maximization, Andersen-Petersen
  super-efficiency, and an explicit reference technology through
  `xref`/`yref`.

* `dea_sbm()` — the slacks-based measure of Tone (2001), non-oriented,
  input-oriented or output-oriented. The non-oriented measure is a fractional
  program and is solved exactly by the Charnes-Cooper linearization.

* `dea_add()` — the additive model of Charnes, Cooper, Golany, Seiford and
  Stutz (1985), with three objective weightings: the Range Adjusted Measure of
  Cooper, Park and Pastor (1999), the Measure of Inefficiency Proportions, and
  the original unweighted total. One program on three scales; the projection
  and the efficient set are identical across them, and that set is exactly the
  Pareto-Koopmans set `dea()` and `dea_sbm()` find.

* `dea_ddf()` — the directional distance function of Chambers, Chung and Fare
  (1996), with the direction given as one of five shorthands, a fixed vector,
  or one row per DMU. Accepts zero and negative data, which the radial and
  slacks-based measures cannot.

* `dea_rts()` — scale efficiency and the returns-to-scale classification, from
  a single sweep of the constant-, variable- and non-increasing-returns
  technologies.

## Inference

* `dea_boot()` — the smoothed homogeneous bootstrap of Simar and Wilson (1998):
  bias, bootstrap standard error, bias-corrected efficiency and percentile
  confidence intervals. Reports Simar and Wilson's own `|bias|/se > 1/sqrt(3)`
  rule per DMU as `correct_worthwhile` rather than applying the correction
  silently. Parallel over replications through `parallel::mclapply`.

* `dea_rate()` — the rate a DEA estimator can attain, as the slope of log mean
  squared error on log sample size, given the number of inputs and outputs and
  the returns-to-scale assumption.

* `dea_sim()` — simulate a convex, freely disposable technology whose input-
  and output-oriented Farrell efficiencies have a closed form, so that an
  estimator can be scored against a truth rather than against another
  implementation.

## Data

* `charnes1981` — the Program Follow Through data of Charnes, Cooper and Rhodes
  (1981), 70 school sites with five inputs and three outputs. The original DEA
  application, and the standard worked example in the field. Identical to the
  copies distributed as `Benchmarking::charnes1981` and `npsf::ccr81`, which
  were checked against each other before this one was made.

## Interface

* `x` and `y` accept matrices, data frames, bare numeric vectors, or -- with
  `data` -- character column names or one-sided formulas.

* One result class, `"dea"`, shared by all three estimators, with
  `print()`, `summary()`, `plot()`, `fitted()`, `nobs()`, `efficiency()`,
  `peers()` and `slacks()` methods. `efficiency(fit, "score")` maps every
  model's measure onto a common `(0, 1]` scale, and deliberately refuses to do
  so for a directional model whose direction is neither purely input nor
  purely output, because no such mapping exists.

* `"drs"` and `"irs"` are accepted as aliases for `"nirs"` and `"ndrs"`, the
  spellings **Benchmarking** uses, so switching packages does not silently
  change the model.

* A stray positional argument is refused rather than absorbed. `data` is the
  third positional argument of every entry point, so `dea_add(x, y, "ram")`
  used to put `"ram"` there and silently take the default measure. It now
  errors.

* Input and output columns are rescaled to mean one before solving. Radial
  efficiency, the slacks-based measure and a proportional-direction
  directional distance are all invariant to this, so no answer changes and the
  linear program is much better conditioned; slacks come back in the caller's
  own units.
