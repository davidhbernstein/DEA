# Changelog

## DEA 1.2.0 (development version, not yet on CRAN)

Work toward 1.2.0, aimed at CRAN in April 2027. The version is
1.1.0.9000 until then.

### New features

- New
  [`dea_hyperbolic()`](https://davidhbernstein.github.io/DEA/reference/dea_hyperbolic.md):
  the hyperbolic graph measure of Färe, Grosskopf and Lovell (1985),
  which contracts inputs and expands outputs by the same factor, under
  constant returns to scale. It matches Benchmarking’s
  `ORIENTATION = "graph"`
  ([\#8](https://github.com/davidhbernstein/DEA/issues/8), C5). Under
  `rts = "crs"` it is the square root of the radial score; under
  `"vrs"`, `"nirs"` and `"ndrs"` it is found by bisection on delta, and
  under `"fdh"` by enumeration, each pinned to Benchmarking (whose graph
  measure floors at 0.1; this one does not).
  `dea(ORIENTATION = "graph")` now points to
  [`dea_hyperbolic()`](https://davidhbernstein.github.io/DEA/reference/dea_hyperbolic.md)
  under every technology instead of to `dea_ddf(direction = "both")`, a
  different measure.

- New
  [`dea_outlier()`](https://davidhbernstein.github.io/DEA/reference/dea_outlier.md):
  Wilson’s (1993) ratio-of-determinants outlier statistic, with his
  log-ratio plot. It agrees with `Benchmarking::outlier.ap`, except
  where that function loses a minimising group that starts at DMU 1.
  `fit =` marks the DMUs that
  [`summary()`](https://rdrr.io/r/base/summary.html) lists as efficient
  and in no other reference set
  ([\#8](https://github.com/davidhbernstein/DEA/issues/8), C2).

- Negative data where the score does not depend on it: under
  `rts = "vrs"` or `"fdh"`,
  [`dea()`](https://davidhbernstein.github.io/DEA/reference/dea.md)
  accepts negative outputs in input orientation and negative inputs in
  output orientation, and `dea_add(rts = "vrs")` with `measure = "ram"`
  or `"unweighted"` accepts negative values anywhere, by translation
  (Ali and Seiford 1990). Scores are unchanged by the shift. Where a
  shift would change the answer (other technologies,
  [`dea_sbm()`](https://davidhbernstein.github.io/DEA/reference/dea_sbm.md),
  multipliers, procedures that re-solve from the stored data) the call
  is refused with the reason
  ([\#8](https://github.com/davidhbernstein/DEA/issues/8), C9).

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods for
  `dea_rts_test`, `dea_subsample`, `dea_reg` and `dea_malmquist`
  objects, which fell through to
  [`plot.default()`](https://rdrr.io/r/graphics/plot.default.html) and
  stopped with an unhelpful error. The test plot draws each statistic’s
  null distribution with the observed and critical values; the critical
  value follows the p-value’s own counting rule, so the picture always
  agrees with the reported verdict. Subsampling intervals are drawn as
  [`dea_boot()`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md)’s
  are; the regression plot shows each covariate’s interval; the
  Malmquist plot shows each component’s spread on a log axis with its
  geometric mean.

- New
  [`dea_facets()`](https://davidhbernstein.github.io/DEA/reference/dea_facets.md):
  classifies DMUs as extreme efficient, efficient, weakly efficient or
  inefficient (Charnes, Cooper and Thrall 1991), and lists the maximal
  efficient faces and which of them are facets. It agrees with
  `deaR::maximal_friends`
  ([\#8](https://github.com/davidhbernstein/DEA/issues/8), C4).

- `dea_sbm(super = TRUE)` gives Tone’s (2002) slacks-based
  super-efficiency for the efficient DMUs, agreeing with
  `deaR::model_sbmsupereff` and `DJL::dm.sbm(se = TRUE)`.
  `dea_add(measure = "mip", super = TRUE)` adds `super_eff`, the
  additive super-efficiency of Du, Liang and Zhu (2010), agreeing with
  `deaR::model_addsupereff`
  ([\#8](https://github.com/davidhbernstein/DEA/issues/8), C3). Where
  tied data give the program several minimisers, it reports the smallest
  super-efficiency among them, so the score does not depend on the order
  of the rows; `deaR` reports whichever its solver reaches
  ([\#51](https://github.com/davidhbernstein/DEA/issues/51)).

- New
  [`dea_merge()`](https://davidhbernstein.github.io/DEA/reference/dea_merge.md):
  potential gains from hypothetical mergers and their learning, harmony
  and size effects (Bogetoft and Wang 2005), agreeing with
  `Benchmarking::dea.merge`. A merger outside the technology is reported
  as NA with a warning rather than as Inf; under the default
  `rts = "vrs"`, `orientation = "in"` that is any merger whose summed
  outputs exceed what the reference set produces
  ([\#8](https://github.com/davidhbernstein/DEA/issues/8), C7).

- New
  [`dea_mean()`](https://davidhbernstein.github.io/DEA/reference/dea_mean.md):
  a bias-corrected mean efficiency with a confidence interval and a
  test, after Kneip, Simar and Wilson (2015), for
  [`dea()`](https://davidhbernstein.github.io/DEA/reference/dea.md) fits
  under `"vrs"` and `"crs"`. The usual mean plus or minus two standard
  errors is centred in the wrong place at any sample size once p + q
  exceeds two or three.
  [`?dea_mean`](https://davidhbernstein.github.io/DEA/reference/dea_mean.md)
  tabulates the test’s measured size. It rejects a true null too often
  in low dimensions, up to 19% at a nominal 5%, and in higher ones it
  holds in some designs and not in others
  ([\#8](https://github.com/davidhbernstein/DEA/issues/8), D3).

- New
  [`dea_congestion()`](https://davidhbernstein.github.io/DEA/reference/dea_congestion.md):
  input congestion after Färe, Grosskopf and Lovell, the ratio of the
  output scores with and without the chosen inputs held at the DMU’s own
  levels. It reuses
  [`dea_weak()`](https://davidhbernstein.github.io/DEA/reference/dea_weak.md)’s
  solver, which now accepts a reference set internally
  ([\#8](https://github.com/davidhbernstein/DEA/issues/8), C6).
  `efficiency(fit, "score")` refuses such a fit, because the ratio is
  not an efficiency score.

- [`dea_subsample()`](https://davidhbernstein.github.io/DEA/reference/dea_subsample.md)
  gains `replace = TRUE`, which draws each subsample with replacement:
  the m-bootstrap of Simar and Wilson (2011). The default is unchanged.
  The help page compares the two, whose coverage is within 0.02 in every
  design.

- [`dea_mean()`](https://davidhbernstein.github.io/DEA/reference/dea_mean.md)
  gains `variance = "corrected"`, the variance of Simar and Zelenyuk
  (2020), which adds the squared bias estimate and so widens the
  interval. The default is unchanged. The help page tabulates its
  effect: it raises coverage, most where p + q is above 3, and does not
  by itself make the interval nominal at n = 100. The page now also
  gives a design where the default interval covers 72%.

- [`dea_reg()`](https://davidhbernstein.github.io/DEA/reference/dea_reg.md)
  gains `interval = "basic"`, the interval in equations 22 and 23 of
  Simar and Wilson (2007). The default is still the percentile interval.
  The help page compares their coverage on two designs: `"basic"` does
  better on the intercept in one and worse in the other, and no better
  on the slopes.

- [`dea_rts_test()`](https://davidhbernstein.github.io/DEA/reference/dea_rts_test.md)
  prints a caution when the subsample size it chose is the smallest or
  largest it could choose, and returns which as `m_end`. With two
  outputs the test rejects a true null too often at the smallest; the
  help page tabulates it. No result changes.

- [`dea_boot()`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md)
  gains `method = "heterogeneous"`, the bootstrap of Simar and Wilson
  (2000), which lets the inefficiency distribution vary with the
  input-output mix. The default, `method = "homogeneous"`, is unchanged
  ([\#8](https://github.com/davidhbernstein/DEA/issues/8), C1). A
  warning names the DMUs that lay outside every pseudo-technology, and
  so have no interval, and counts those scored in fewer than half
  ([\#56](https://github.com/davidhbernstein/DEA/issues/56)).

- [`dea_malmquist()`](https://davidhbernstein.github.io/DEA/reference/dea_malmquist.md)
  and
  [`dea_window()`](https://davidhbernstein.github.io/DEA/reference/dea_window.md)
  warn when a period’s or window’s frontier has fewer than 3(p + q)
  DMUs, naming them;
  [`dea()`](https://davidhbernstein.github.io/DEA/reference/dea.md)’s
  own warning is suppressed inside each pair or window.

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods for
  [`dea_merge()`](https://davidhbernstein.github.io/DEA/reference/dea_merge.md)
  and
  [`dea_facets()`](https://davidhbernstein.github.io/DEA/reference/dea_facets.md)
  fits, which stopped with base R’s error, and
  [`nobs()`](https://rdrr.io/r/stats/nobs.html) for `dea_boot`,
  `dea_merge`, `dea_facets`, `dea_outlier`, `dea_mean`, `dea_rts` and
  `dea_subsample` objects, which had no method
  ([\#60](https://github.com/davidhbernstein/DEA/issues/60)).

- [`dea_panel()`](https://davidhbernstein.github.io/DEA/reference/dea_malmquist.md),
  [`dea_malmquist()`](https://davidhbernstein.github.io/DEA/reference/dea_malmquist.md)
  and
  [`dea_window()`](https://davidhbernstein.github.io/DEA/reference/dea_window.md)
  warn when character period labels are numbers that text sorting puts
  out of order, or are neither numbers nor year-first dates and sort
  into an order different from the one they first appear in (“Jan”,
  “Feb”, “Mar” sorts as Feb, Jan, Mar). A wrong order can invert the
  index. The warning names the order used and points to a factor
  ([\#67](https://github.com/davidhbernstein/DEA/issues/67)).

### Behaviour change

- [`dea_rts_test()`](https://davidhbernstein.github.io/DEA/reference/dea_rts_test.md)
  defaults to `orientation = "out"`; it was `"in"`. When inputs are
  bounded away from zero the input-oriented statistic does not approach
  one under constant returns, so the old default rejected a true null
  however large the sample. `orientation = "in"` still runs, and still
  warns when more than a quarter of the DMUs are affected.
  [`dea()`](https://davidhbernstein.github.io/DEA/reference/dea.md) and
  the other functions keep `"in"`.
- [`dea_ddf()`](https://davidhbernstein.github.io/DEA/reference/dea_ddf.md)
  runs a second-stage slack program by default (`slack = TRUE`), so
  `efficient` now means Pareto-Koopmans efficiency (beta = 0 and no
  slack left), as it does for
  [`dea()`](https://davidhbernstein.github.io/DEA/reference/dea.md),
  [`dea_sbm()`](https://davidhbernstein.github.io/DEA/reference/dea_sbm.md)
  and
  [`dea_add()`](https://davidhbernstein.github.io/DEA/reference/dea_add.md).
  In 1.1.0 it was beta = 0 alone, which also marked DMUs on a vertical
  or horizontal face of the frontier as efficient; that judgement is
  kept as `weak_efficient`, and `slack = FALSE` restores the 1.1.0 fit.
  [`slacks()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
  and [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) now work
  on a directional fit, and `lambda` is the second stage’s, as in
  [`dea()`](https://davidhbernstein.github.io/DEA/reference/dea.md).
  `efficient` agrees with `Benchmarking::dea.direct(SLACK = TRUE)`, and
  with [`dea()`](https://davidhbernstein.github.io/DEA/reference/dea.md)
  for `direction = "in"` and `"out"`
  ([\#8](https://github.com/davidhbernstein/DEA/issues/8), D1).
- A logical (`TRUE`/`FALSE`) column in `x`, `y`, `xref`, `yref` or a
  price matrix is now refused, as factor and character columns already
  were; the message points to
  [`dea_categorical()`](https://davidhbernstein.github.io/DEA/reference/dea_categorical.md)
  or [`as.numeric()`](https://rdrr.io/r/base/numeric.html).
  [`dea_reg()`](https://davidhbernstein.github.io/DEA/reference/dea_reg.md)’s
  covariates still take a logical as a dummy.
- An `xref`/`yref` whose column names match none of `x`’s or `y`’s is
  still read by position, as in 1.1.0, but now with a warning that says
  to [`unname()`](https://rdrr.io/r/base/unname.html) it if the pairing
  is right or to rename its columns if not.

### Bug fixes

- [`dea_merge()`](https://davidhbernstein.github.io/DEA/reference/dea_merge.md)
  no longer stops when a DMU that is in no merger has no score against
  `xref`/`yref`
  ([\#74](https://github.com/davidhbernstein/DEA/issues/74)).

- [`dea_rate()`](https://davidhbernstein.github.io/DEA/reference/dea_sim.md)
  and
  [`dea_sim()`](https://davidhbernstein.github.io/DEA/reference/dea_sim.md)
  refuse `p` and `q` that are not single whole numbers of at least 1.
  [`dea_rate()`](https://davidhbernstein.github.io/DEA/reference/dea_sim.md)
  used to return a rate for them, and
  [`dea_sim()`](https://davidhbernstein.github.io/DEA/reference/dea_sim.md)
  truncated a fraction
  ([\#76](https://github.com/davidhbernstein/DEA/issues/76)).

- `dea_wr(rts = "crs")` returns `u0 = NULL`, as
  [`dea()`](https://davidhbernstein.github.io/DEA/reference/dea.md)
  does, rather than a column of `NA`
  ([\#78](https://github.com/davidhbernstein/DEA/issues/78)).

- [`dea_outlier()`](https://davidhbernstein.github.io/DEA/reference/dea_outlier.md)
  reports a ratio of exactly 0, and `Inf` for the other groups, when
  removing a group leaves the data rank-deficient, as tied or duplicated
  DMUs can. It used to report rounding noise, which could pick the wrong
  group, or `NaN`.

- [`dea_malmquist()`](https://davidhbernstein.github.io/DEA/reference/dea_malmquist.md)
  and the other functions translate Benchmarking’s `ID =` and `TIME =`
  into `id =` and `period =` in their error, as they already did for
  `RTS =` and `ORIENTATION =`.

- [`dea_boot()`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md)
  in input orientation no longer clamps a smoothed draw that folds to
  theta \<= 0. It set that pseudo-DMU’s efficiency to 1e-12, which
  multiplied its inputs by about 1e12, so an observed DMU could score
  1e12, or NA, in that replication, and its bias, standard error and
  bias-corrected score broke with it. Such a draw is now redrawn about
  the same mean, as
  [`dea_rts_test()`](https://davidhbernstein.github.io/DEA/reference/dea_rts_test.md)
  does, so theta\* comes from the smoothed density restricted to (0,
  1\]. A replication with no such draw gives the same scores as before.

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) on a fit with
  one DMU, or with every score tied, stopped with “missing value where
  TRUE/FALSE needed”. It now draws the scores as points.

- The small-sample warnings of
  [`dea()`](https://davidhbernstein.github.io/DEA/reference/dea.md),
  [`dea_ddf()`](https://davidhbernstein.github.io/DEA/reference/dea_ddf.md)
  and
  [`dea_weak()`](https://davidhbernstein.github.io/DEA/reference/dea_weak.md)
  no longer say “1 inputs” or “1 outputs”.

- A direction, price vector or `xref`/`yref` matrix with some names left
  blank is read by position again, as in 1.0.0, provided every name it
  does have is in its own variable’s place. `cbind(matrix(0, n, 2), Y)`
  gives the names `"", "", y1, ...`, and 1.1.0 refused it as a partial
  match. A name that is out of place is still refused.

- [`dea_cross()`](https://davidhbernstein.github.io/DEA/reference/dea_cross.md)
  checks each rater’s secondary weights against the Doyle-Green program
  before using them, recomputing its rows from the weights themselves
  rather than trusting the solver’s account of them. An answer that
  breaks the program is retried, and reported as a solver failure if no
  retry fixes it. The check also reads each row as the score it gives (a
  row broken by 1e-7 in absolute terms is a score of 1.2 when v’x is
  5e-7), and the weights used are exactly the ones checked
  ([\#52](https://github.com/davidhbernstein/DEA/issues/52)).

- `dea_rts_test(method = "bootstrap")`, input orientation: a smoothed
  draw that folds below zero is now redrawn instead of clamped. Clamped,
  it gave a pseudo-DMU a crs/vrs ratio of 0 or Inf.

- `efficiency(type = "score")` was backwards for two kinds of fit. On an
  output-oriented
  [`dea_orderm()`](https://davidhbernstein.github.io/DEA/reference/dea_orderm.md)
  or
  [`dea_orderalpha()`](https://davidhbernstein.github.io/DEA/reference/dea_orderm.md)
  fit it returned phi, so larger meant less efficient; it now returns
  `1 / eff`, as for a radial fit. Partial-frontier scores can still
  exceed 1, for a unit beyond the order-m or order-alpha frontier. On a
  [`dea_weak()`](https://davidhbernstein.github.io/DEA/reference/dea_weak.md)
  fit it returned the directional distance beta, where 0 is efficient;
  it now refuses, since beta has no Farrell ratio to map onto.

- [`dea()`](https://davidhbernstein.github.io/DEA/reference/dea.md): a
  DMU that is its own peer and scores a rounding error from 1 now scores
  exactly 1, is marked efficient, and lists only itself in
  [`peers()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md).
  A weight of order 1e-8 on another DMU could push its score just above
  the tolerance and mark it inefficient.

- A reference DMU that uses no input at all is now refused, as one that
  produces no output already was, and the error names it. It made every
  input-oriented constant-returns score 0, and gave `NaN` or a solver
  error in
  [`dea_cost()`](https://davidhbernstein.github.io/DEA/reference/dea_cost.md),
  [`dea_wr()`](https://davidhbernstein.github.io/DEA/reference/dea_wr.md)
  and
  [`dea_cross()`](https://davidhbernstein.github.io/DEA/reference/dea_cross.md).

- [`dea_nd()`](https://davidhbernstein.github.io/DEA/reference/dea_nd.md)
  refuses a DMU whose discretionary inputs (or, output-oriented,
  outputs) are all zero, instead of scoring it 0.
  [`dea_cross()`](https://davidhbernstein.github.io/DEA/reference/dea_cross.md)
  with a secondary goal and a single rater, and
  [`dea_reg()`](https://davidhbernstein.github.io/DEA/reference/dea_reg.md)
  on a one-DMU fit, now say what is wrong instead of stopping with an
  internal error.

- [`dea_cone()`](https://davidhbernstein.github.io/DEA/reference/dea_wr.md)
  names `A` or `B` when a negative generator makes the transformed data
  negative, instead of reporting negative values in `x` or `y`.

- Output-oriented free-disposal scores
  (`dea(rts = "fdh", orientation = "out")`,
  [`dea_orderm()`](https://davidhbernstein.github.io/DEA/reference/dea_orderm.md),
  [`dea_orderalpha()`](https://davidhbernstein.github.io/DEA/reference/dea_orderm.md))
  were too low, often below 1, for a DMU with a zero output, because the
  zero was read as capping the expansion at 0. A DMU whose outputs are
  all zero is now reported as unbounded, status 3
  ([\#61](https://github.com/davidhbernstein/DEA/issues/61)).

- With `scaling = FALSE`,
  [`dea()`](https://davidhbernstein.github.io/DEA/reference/dea.md),
  [`dea_sbm()`](https://davidhbernstein.github.io/DEA/reference/dea_sbm.md),
  [`dea_ddf()`](https://davidhbernstein.github.io/DEA/reference/dea_ddf.md),
  [`dea_hyperbolic()`](https://davidhbernstein.github.io/DEA/reference/dea_hyperbolic.md)
  and
  [`dea_nd()`](https://davidhbernstein.github.io/DEA/reference/dea_nd.md)
  could mark DMUs on the frontier as inefficient when a column’s values
  were large, because second-stage slacks were cut to zero at 1e-8 in
  the data’s own units and solver noise survived. The cut is now
  relative to each column’s size. Results with the default
  `scaling = TRUE` are unchanged
  ([\#71](https://github.com/davidhbernstein/DEA/issues/71)).

- `dea_ddf(direction = "range")` no longer reports a DMU that beats a
  separate reference set in every input and output as efficient with
  `beta` 0. It lies outside the technology, so its `beta` is now `NA`
  with an infeasible status
  ([\#63](https://github.com/davidhbernstein/DEA/issues/63)).

- Peers much larger than the DMU they envelop are no longer dropped.
  Every fit zeroed lambdas below 1e-8, so a DMU whose peer was about 1e8
  times its size could be left with no peer. A small lambda is now kept
  when it supplies at least a millionth of the DMU’s value. Scores are
  unchanged ([\#65](https://github.com/davidhbernstein/DEA/issues/65)).

- The second-stage slack program checks that its solution satisfies its
  own constraints. On data spanning six or more orders of magnitude
  within a column, lpSolve could report success with slacks that missed
  them. Such a solve is now retried, and reported as a numerical
  failure, status 5, if no retry satisfies them
  ([\#68](https://github.com/davidhbernstein/DEA/issues/68)).

- A `TRUE`/`FALSE` argument (`slack`, `peers`, `scaling`, `super`,
  `multipliers`, `progress`, `self`, `scale_decomposition`) given
  anything else now stops with a message naming it, instead of base R’s
  “argument is not interpretable as logical”. A single 0 or 1 is still
  accepted ([\#59](https://github.com/davidhbernstein/DEA/issues/59)).

- `dea_malmquist(scale_decomposition = 1)` under a technology other than
  `"crs"` returned the pure and scale split that `TRUE` is refused. It
  is now refused too
  ([\#59](https://github.com/davidhbernstein/DEA/issues/59)).

### Documentation

- [`?dea_rts_test`](https://davidhbernstein.github.io/DEA/reference/dea_rts_test.md)
  gives the source of its scaling rate, Simar and Wilson (2011), and
  says that Kneip, Simar and Wilson (2016) proved a faster one under
  constant returns.
  [`?dea_sim`](https://davidhbernstein.github.io/DEA/reference/dea_sim.md)
  credits the constant-returns rate to Park, Jeong and Simar (2010).

- [`?dea_boot`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md)
  says which DMUs the heterogeneous bootstrap cannot score under
  variable returns (the largest output input-oriented; the smallest
  inputs, and with p \> 1 often more of the low-input frontier,
  output-oriented), and that neither bootstrap is inference on mean
  efficiency.
  [`?dea_boot`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md)
  and
  [`?dea_rts_test`](https://davidhbernstein.github.io/DEA/reference/dea_rts_test.md)
  name the Kneip, Simar and Wilson (2016) tests this package does not
  implement.

- A documentation site, <https://davidhbernstein.github.io/DEA/>, built
  with pkgdown from the help pages, vignettes and NEWS on every push to
  `main`. It documents the development version and says so on every
  page; its `llms.txt` gives AI assistants a plain-text index of the
  package.

- [`?dea_sbm`](https://davidhbernstein.github.io/DEA/reference/dea_sbm.md)
  now shows that the oriented Russell measure (Färe and Lovell 1978) is
  the oriented SBM, input score as is and output score inverted, pinned
  to npsf and deaR in the tests
  ([\#8](https://github.com/davidhbernstein/DEA/issues/8), C8).

- New vignette, “DEA for Benchmarking, rDEA and deaR users”: the call
  here for nine common tasks, and where the other packages report the
  same answer differently.

- Every exported function now appears in an example, and
  [`?dea`](https://davidhbernstein.github.io/DEA/reference/dea.md) lists
  every component of its return value, including the multiplier weights
  `v`, `u` and `u0` and the `dmu` and `ref` labels.

### Testing

- The tests reproduce published results: every basic model on the
  seven-DMU example and the highway patrol analysis of Charnes, Cooper,
  Lewin and Seiford (1994, chapters 2 and 4), and Tone’s (2001) SBM
  example ([\#8](https://github.com/davidhbernstein/DEA/issues/8), C10,
  part).
- The tests now cover every estimator with property checks (units, row
  order, duplicate DMUs, reference-set monotonicity) and an edge-case
  battery (zero, constant and duplicate data, a single DMU, `NA`, `Inf`
  and negative values, extreme column spreads), and pin
  cross-efficiency, non-discretionary inputs, undesirable outputs and
  the cone-ratio model against deaR and Benchmarking. Continuous
  integration now also checks the package on R 4.0.0, the oldest version
  it declares.

## DEA 1.1.0

CRAN release: 2026-12-18

The first update on CRAN since 1.0.0 (September 2026). It collects the
development versions 1.0.1 to 1.0.3, none of which went to CRAN, into
one list written for a user of 1.0.0.

### Behaviour change

- **[`dea_rts_test()`](https://davidhbernstein.github.io/DEA/reference/dea_rts_test.md)
  now uses m out of n subsampling by default.** Under a true null, the
  2002 bootstrap’s mean-of-ratios test rejects 24.5% of the time with
  three inputs and two outputs, at a nominal 5%, and `rDEA` does the
  same. Subsampling stayed at or below nominal in every design measured.
  `method = "bootstrap"` restores the old behaviour, and with one output
  and a few hundred DMUs its mean of ratios is still the more powerful
  test. Under subsampling, the observed statistics are unchanged but the
  p-values differ; `table$p_value` and `table$scale_efficient` are `NA`,
  because a DMU appears in only m/n of the subsamples; and below n = 8
  the call stops and asks for `m` or `method = "bootstrap"`.
- **[`peers()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
  labels unnamed DMUs by row number.** With no row names on the data,
  its `dmu` and `peer` columns (and
  [`dea_ladder()`](https://davidhbernstein.github.io/DEA/reference/dea_ladder.md)’s
  `dropped`) were the strings `"1"`, `"2"`, …; they are now integers, so
  `data$id[peers(fit)$peer]` picks the right rows instead of returning
  `NA` (indexing by a string looks the string up as a name). Named data
  keeps its names. Comparisons such as `p$peer == "3"` give the same
  answer as before. Found by the AI-assistant evaluation, where a
  correct-looking answer indexed by the old labels.

### What changes for code written against 1.0.0

Checked by running 1.0.0 (from CRAN) and this version side by side, not
inferred from the changelog.

- **Every 1.0.0 call still runs, with one exception.** No argument of
  the sixteen 1.0.0 functions was removed, renamed, reordered or given a
  new default. The additions are `direction = "range"` in
  [`dea_ddf()`](https://davidhbernstein.github.io/DEA/reference/dea_ddf.md)
  and
  [`dea_profit()`](https://davidhbernstein.github.io/DEA/reference/dea_cost.md),
  `frontier` and `frontier_par` in
  [`dea_sim()`](https://davidhbernstein.github.io/DEA/reference/dea_sim.md),
  and `count` in
  [`peers()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md).
  The exception: a factor, character or date column among the inputs,
  outputs or prices is now an error. 1.0.0 accepted it and gave wrong
  numbers (see “Inputs and outputs must be numbers” below). Repeated row
  names now draw a warning; the fit is unchanged. The peer labels of
  unnamed data change type, from character to integer (above).
- **The same calls give the same numbers.** Every model in 1.0.0, in
  both orientations, with slacks, peers and multipliers, the three price
  models, cross-efficiency, the simulator and the bootstrap at a fixed
  seed: 28 comparisons, all equal to 1e-8. The 1.0.0 test suite passes
  against this version except one test that required a badly conditioned
  DMU to fail; it is now recovered (below).
- **Where an answer changes, 1.0.0’s was wrong:**
  - price vectors or matrices **named in a different order** from the
    variables were applied by position, so
    `w = c(capital = 5, labor = 1)` against inputs `(labor, capital)`
    priced labor at 5. Unnamed prices are read by position, as before;
  - a **formula over data with missing values** silently dropped those
    rows (a 30-DMU fit came back with 29); it is now an error;
  - DMUs the solver **failed on** came back as `NA` and are now
    recovered, and
    [`dea_cross()`](https://davidhbernstein.github.io/DEA/reference/dea_cross.md)
    no longer loses raters that way;
  - [`summary()`](https://rdrr.io/r/base/summary.html)’s **peer counts**
    were one too high for every efficient DMU;
  - the **`efficient` flag** depended on the units of the data, was
    `FALSE` for every DMU under `super = TRUE`, and could mark a
    dominated DMU efficient under FDH ties and in an oriented
    [`dea_sbm()`](https://davidhbernstein.github.io/DEA/reference/dea_sbm.md);
  - an **FDH score against a zero input** came back near 1e12 rather
    than infeasible, and
    [`plot()`](https://rdrr.io/r/graphics/plot.default.html)’s
    **frontier line** was drawn `mean(y)` times too high (all under
    “Reliability” below). Scores are otherwise unchanged by these fixes.
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) on a fit with
  more than one input or output returns the scores, as before, and now
  also carries the drawn density as attribute `"density"`.

### Arguments from other packages

- [`dea()`](https://davidhbernstein.github.io/DEA/reference/dea.md),
  [`dea_sbm()`](https://davidhbernstein.github.io/DEA/reference/dea_sbm.md),
  [`dea_ddf()`](https://davidhbernstein.github.io/DEA/reference/dea_ddf.md),
  [`dea_add()`](https://davidhbernstein.github.io/DEA/reference/dea_add.md),
  [`dea_rts()`](https://davidhbernstein.github.io/DEA/reference/dea_rts.md),
  [`dea_cost()`](https://davidhbernstein.github.io/DEA/reference/dea_cost.md),
  [`dea_revenue()`](https://davidhbernstein.github.io/DEA/reference/dea_cost.md),
  [`dea_profit()`](https://davidhbernstein.github.io/DEA/reference/dea_cost.md),
  [`dea_cross()`](https://davidhbernstein.github.io/DEA/reference/dea_cross.md),
  [`dea_malmquist()`](https://davidhbernstein.github.io/DEA/reference/dea_malmquist.md)
  and
  [`dea_nd()`](https://davidhbernstein.github.io/DEA/reference/dea_nd.md)
  now take `...`, solely to catch arguments written for Benchmarking,
  rDEA or deaR and stop with this package’s spelling: `RTS = "drs"` -\>
  `rts = "nirs"`, `ORIENTATION = "in"` -\> `orientation = "in"`, `SLACK`
  -\> `slack`, `DUAL` -\> `multipliers = TRUE`, `DIRECT` -\>
  `direction`, `X`/`Y` -\> `x`/`y`, `XREF`/`YREF` -\> `xref`/`yref`,
  rDEA’s `model = "input"`, deaR’s `maxslack`, `dmu_ref` and
  `make_deadata()` columns, and so on. Tuning arguments with no
  counterpart say so. Any other unknown argument is still an error.
  Calls that ran before give the same results.
- A translated `RTS =` never names a technology the function then
  refuses: `dea_profit(RTS = "crs")` now says that constant and
  non-decreasing returns are not offered because maximum profit over a
  cone is unbounded, and points to `"vrs"` or `"nirs"`;
  `dea_sbm(RTS = "fdh")` lists the technologies it does take.
- An `rts` or `orientation` VALUE spelled as another package spells it
  (`"variable"`, `"constant"`, `"io"`, `"oo"`, `"output"`) is still an
  error, and the error now names the value to write.
- The README gains a “Common tasks” table, a function table covering
  everything in this release, and “Coming from Benchmarking, rDEA or
  deaR”, which maps their calls onto these and says that the packages
  share the names
  [`dea()`](https://davidhbernstein.github.io/DEA/reference/dea.md),
  [`peers()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md),
  [`slacks()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
  and
  [`multipliers()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md),
  so loading two of them masks one with the other.

### New functions

- **[`dea_rts_test()`](https://davidhbernstein.github.io/DEA/reference/dea_rts_test.md)**,
  the test of returns to scale for the sample as a whole (Simar and
  Wilson 2002, 2011), under `h0 = "crs"`, `"nirs"` or `"ndrs"`. The
  statistic lies in (0, 1\] and the test rejects for small values in
  both orientations; the p-value is (count + 1)/(B + 1), so it is never
  exactly 0. Input-oriented, a DMU whose projection would need less of
  an input than any DMU in the sample uses cannot be scored under
  variable returns, whatever the true technology, so the test rejects a
  true null. Such DMUs are flagged in `reachable`, and a warning fires
  when they are more than a quarter of the sample.
- **[`dea_subsample()`](https://davidhbernstein.github.io/DEA/reference/dea_subsample.md)**,
  m out of n subsampling intervals (Simar and Wilson 2011). It also
  covers free disposal, which
  [`dea_boot()`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md)
  refuses and now points to it. *m* is chosen by minimum volatility, and
  `m_grid`, `endpoint_path` and `volatility` are returned so the choice
  can be checked. A DMU can fall outside a subsample’s hull, so
  `n_valid` is reported per DMU, and an interval with fewer than
  `ceiling(2/alpha)` valid draws is `NA` with a warning. It suits
  interior DMUs in samples of a few hundred or more; it does not improve
  coverage at the frontier.
- **[`dea_reg()`](https://davidhbernstein.github.io/DEA/reference/dea_reg.md)**,
  the two-stage efficiency regression of Simar and Wilson (2007),
  Algorithms [\#1](https://github.com/davidhbernstein/DEA/issues/1) and
  [\#2](https://github.com/davidhbernstein/DEA/issues/2). The response
  is Shephard’s distance (1 or more), so a positive coefficient means
  less efficiency, and [`print()`](https://rdrr.io/r/base/print.html)
  says so on every fit. DMUs at 1 are dropped rather than censored, as
  the paper prescribes; under Algorithm
  [\#2](https://github.com/davidhbernstein/DEA/issues/2), the default,
  the refit uses the bias-corrected scores, which put most of them back
  above 1.
- **Panel data:**
  [`dea_panel()`](https://davidhbernstein.github.io/DEA/reference/dea_malmquist.md),
  the Malmquist productivity index
  [`dea_malmquist()`](https://davidhbernstein.github.io/DEA/reference/dea_malmquist.md),
  and
  [`dea_window()`](https://davidhbernstein.github.io/DEA/reference/dea_window.md)
  for window analysis – a rolling block of periods pooled into one
  technology, which is what a panel too short to discriminate period by
  period needs. Its `width` takes a vector, because no theory picks the
  width and the standard advice is to try two or three.
  [`summary()`](https://rdrr.io/r/base/summary.html) reports, per DMU,
  both the largest difference between scores of the same DMU-period in
  different windows (`ldr`, the window’s own instability) and the total
  `range`, which also includes change over time.
- **[`dea_malmquist()`](https://davidhbernstein.github.io/DEA/reference/dea_malmquist.md)
  follows Färe, Grosskopf, Norris and Zhang (1994):** an index above 1
  is growth in both orientations. Output-oriented, that is the
  reciprocal of `Benchmarking::malmq()`. The default is `rts = "crs"`;
  under `"vrs"` the mixed-period terms can be infeasible, come back `NA`
  and are counted per period pair, and the pure and scale split of
  efficiency change is left out with a warning, since it is defined only
  for `"crs"`. Periods follow a factor’s levels and are otherwise sorted
  (so `"Q10"` comes before `"Q2"`), and the panel prints the order it
  used. An unbalanced panel uses the DMUs observed in both periods of a
  pair.
- **Facet participation:** `peers(fit, count = TRUE)` tabulates how many
  other DMUs are benchmarked against each reference DMU, which is what
  [`summary()`](https://rdrr.io/r/base/summary.html) prints the top of.
  Those printed counts used to include each efficient DMU referencing
  itself, so every one was one too high and disagreed with the
  “enveloping no one” flag printed beside it.
- **Partial frontiers:**
  [`dea_orderm()`](https://davidhbernstein.github.io/DEA/reference/dea_orderm.md)
  and
  [`dea_orderalpha()`](https://davidhbernstein.github.io/DEA/reference/dea_orderm.md),
  the order-m (Cazals, Florens and Simar 2002) and order-alpha (Aragon,
  Daouia and Thomas-Agnan 2005) frontiers. A single extreme unit cannot
  drag them: with one gross outlier in a 150-unit sample, the other
  units’ FDH scores moved by 0.68 on average, their order-m scores by
  0.22 and their order-alpha scores by 0.018. The order-m expectation is
  computed in closed form over the empirical distribution rather than by
  Monte Carlo, so there is no simulation noise and no number of draws to
  choose; tests check it against brute force, and check that the limits
  equal `dea(rts = "fdh")` exactly.
- **Robustness to a single observation:**
  [`dea_ladder()`](https://davidhbernstein.github.io/DEA/reference/dea_ladder.md),
  the efficiency ladder. It drops the peer a DMU’s score leans on
  hardest, re-scores against what is left, and repeats, so a score that
  rests on one reference unit is visible as such.
  [`summary()`](https://rdrr.io/r/base/summary.html) on a fit now also
  names the efficient DMUs that appear in **no other DMU’s reference
  set** – units nothing in the sample is benchmarked against, efficient
  by default rather than by comparison, and in which a mistyped value
  would show up in no other score.
- **Weight restrictions:**
  [`dea_wr()`](https://davidhbernstein.github.io/DEA/reference/dea_wr.md)
  and
  [`dea_cone()`](https://davidhbernstein.github.io/DEA/reference/dea_wr.md),
  with the constructors
  [`wr_bound()`](https://davidhbernstein.github.io/DEA/reference/dea_wr.md),
  [`wr_ratio()`](https://davidhbernstein.github.io/DEA/reference/dea_wr.md)
  and
  [`wr_linear()`](https://davidhbernstein.github.io/DEA/reference/dea_wr.md),
  combined with [`c()`](https://rdrr.io/r/base/c.html). Restrictions are
  written in the caller’s units.
  [`dea_wr()`](https://davidhbernstein.github.io/DEA/reference/dea_wr.md)
  returns scores and weights only: under restrictions the lambdas no
  longer project a DMU onto the technology, so
  [`peers()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
  and
  [`slacks()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
  on it are errors that say so. A DMU for which no weights satisfy the
  restrictions is `NA` with a warning.
- **Environments and bad outputs:**
  - [`dea_nd()`](https://davidhbernstein.github.io/DEA/reference/dea_nd.md)
    handles non-discretionary variables: they stay at the DMU’s own
    level while the rest are scaled. Marking an output non-discretionary
    prints a message, because the term usually means something else for
    outputs.
  - [`dea_categorical()`](https://davidhbernstein.github.io/DEA/reference/dea_categorical.md)
    scores a DMU in category *k* against categories 1 to *k*, a higher
    category being a more favourable environment. The category must be
    an ordered factor or a numeric rank, and an unordered factor is
    refused. A category with fewer than 3(p + q) DMUs to compare against
    is named in a warning.
  - [`dea_undesirable()`](https://davidhbernstein.github.io/DEA/reference/dea_undesirable.md)
    offers translation (Seiford and Zhu 2002) and the bad output as an
    input (Hailu and Veeman 2001). Translation is refused outside
    `rts = "vrs"` with `orientation = "in"`, the one case where the
    answer does not depend on the constant chosen. It warns when the
    constant makes the translated column nearly constant.
  - [`dea_weak()`](https://davidhbernstein.github.io/DEA/reference/dea_weak.md)
    is weak disposability (Chung, Färe and Grosskopf 1997). It uses
    Kuosmanen’s (2005) variable-returns technology by default, with Färe
    and Grosskopf’s available as `technology = "fare"`, and warns about
    any DMU with good output and no bad output, which contradicts
    null-jointness.
- **A new model:**
  [`dea_mult()`](https://davidhbernstein.github.io/DEA/reference/dea_mult.md),
  the multiplicative (piecewise Cobb-Douglas) model. Its `ratio_x` and
  `ratio_y` give the factor by which each variable could be multiplied.
  It is units invariant only under `rts = "vrs"`, the default; other
  `rts` run with a warning. It assumes the technology is convex in logs,
  and where it is not, the estimated frontier lies above the true one,
  as
  [`?dea_mult`](https://davidhbernstein.github.io/DEA/reference/dea_mult.md)
  explains.
- **The directional distance function** gains the range direction
  (`direction = "range"`, Portela, Thanassoulis and Simpson 2004), also
  in
  [`dea_profit()`](https://davidhbernstein.github.io/DEA/reference/dea_cost.md).
  Under `rts = "vrs"`, `beta` lies in \[0, 1\] and does not move when
  the data are shifted, so negative values need no translation. The
  range is that of the reference set. A DMU outside it has that
  coordinate’s direction set to zero, and a DMU that is itself the ideal
  point gets `beta = 0`, both with a warning;
  [`dea_profit()`](https://davidhbernstein.github.io/DEA/reference/dea_cost.md)
  stops instead, since its measure has no denominator there.

### Documentation

- **[`multipliers()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
  is described as what it is: one matrix.** The README, this file’s map
  of the old API and the hints for Benchmarking and deaR arguments said
  it “returns `v`, `u` and `u0`”, which an AI assistant read as a list
  and wrote `multipliers(fit)$v`. They, and the help page, now say one
  matrix with a row per DMU and columns `v_<input>`, `u_<output>` and
  `u0`. The function is unchanged.
- **The Description no longer reads as if this package were archived.**
  It said the package “succeeds the archived ‘DEA’ package”, which an AI
  assistant read as `DEA` itself being archived. It now says this is a
  new implementation replacing version 0.1-2, which had been archived.
- **The vignette covers the 1.1.0 additions:** subsampling intervals,
  the two-stage regression on a sample with a known effect, the
  efficiency ladder, partial frontiers against an added outlier, and
  weight restrictions on the Program Follow Through data. It previously
  said weight restrictions were not in this version. Its
  returns-to-scale example now runs on the simulated sample its text
  describes, not on `charnes1981`.
- **Measured size, power and coverage** are reported for the bootstrap,
  the returns-to-scale test and subsampling, including the designs where
  they fail.
  [`?dea_rts_test`](https://davidhbernstein.github.io/DEA/reference/dea_rts_test.md),
  [`?dea_boot`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md)
  and
  [`?dea_subsample`](https://davidhbernstein.github.io/DEA/reference/dea_subsample.md)
  say where each can and cannot be trusted.
- **[`?dea_boot`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md)
  maps onto the published algorithm.** It ties each step of Simar and
  Wilson’s (1998) Algorithm
  [\#1](https://github.com/davidhbernstein/DEA/issues/1) to the code,
  and states that this is the homogeneous bootstrap, which is not
  consistent where inefficiency depends on the input-output mix, and why
  regressing scores on the inputs cannot test that. It also corrects its
  claim that cost is linear in `B`: about half of a `B = 200` run is
  fixed cost.
- **[`?dea`](https://davidhbernstein.github.io/DEA/reference/dea.md)
  documents every status code and `mult_status`**, the multiplier
  program’s status, which was returned but never described.
- **Attaching the package prints its version and points to
  `citation("DEA")`.** The citation now reads the version from the
  DESCRIPTION instead of claiming 1.0.0, and splits author names so
  BibTeX styles cite “Bernstein et al.”.

### Reliability

- **`efficient` no longer depends on the units of the data.** The slack
  tolerance was applied after slacks were converted back to the caller’s
  units, so multiplying every column by 1000 turned 2 of 50 DMUs from
  efficient to not. It is now applied in the solver’s scaled units, in
  [`dea()`](https://davidhbernstein.github.io/DEA/reference/dea.md),
  [`dea_nd()`](https://davidhbernstein.github.io/DEA/reference/dea_nd.md),
  [`dea_categorical()`](https://davidhbernstein.github.io/DEA/reference/dea_categorical.md)
  and
  [`dea_sbm()`](https://davidhbernstein.github.io/DEA/reference/dea_sbm.md).
- **`super = TRUE` marks the efficient DMUs.** `efficient` was
  `eff == 1`, and a super-efficient DMU scores past 1, so it was `FALSE`
  for every DMU. It is now the radial judgement on the super-efficiency
  scale, and `TRUE` where the program is infeasible, which under
  super-efficiency only an efficient DMU can be.
- **Super-efficiency multipliers are bounded.** The DMU’s own constraint
  was relaxed by a right-hand side of 1e30, and on a degenerate optimum
  the solver could stop at that vertex: one DMU of a 40-DMU vrs fit got
  u = 8.8e13 and u0 = 3.0e14. Scores were right. The constraint is now
  removed outright.
- **FDH ties no longer hide a dominating peer.** Among peers tied at the
  optimal ratio the first was taken, and when that was the DMU itself it
  reported zero slack: `dea(c(1, 1, 2, 3), c(1, 2, 1, 3), rts = "fdh")`
  marked DMU 1 efficient beside DMU 2, which uses the same input and
  makes more. The peer leaving the most slack is now taken.
- **FDH reads a zero input as out of reach.** A zero was floored at
  1e-12, so a DMU with a zero input scored against peers using some of
  it got a score near 1e12. Those peers are now unreachable and, with
  none other, the DMU is reported infeasible.
  [`dea_orderm()`](https://davidhbernstein.github.io/DEA/reference/dea_orderm.md)
  and
  [`dea_orderalpha()`](https://davidhbernstein.github.io/DEA/reference/dea_orderm.md)
  share the change.
- **[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
  right frontier.** The line was `mean(y)` times too high on every
  1-input 1-output fit since 1.0.0, and was built from the evaluated
  DMUs rather than `xref`/`yref`.
- **An oriented
  [`dea_sbm()`](https://davidhbernstein.github.io/DEA/reference/dea_sbm.md)
  checks both sides’ slacks.** It sees only its own side, so a DMU with
  output slack scored 1 input-oriented and was marked efficient. DMUs
  scoring 1 are now checked against the non-oriented measure.
- **[`dea_subsample()`](https://davidhbernstein.github.io/DEA/reference/dea_subsample.md)
  on an FDH fit subsamples FDH.** It solved the convex vrs program on
  every subsample instead.
- **`seed` reproduces a parallel run.** With `ncores > 1`,
  [`dea_boot()`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md),
  [`dea_subsample()`](https://davidhbernstein.github.io/DEA/reference/dea_subsample.md)
  and
  [`dea_rts_test()`](https://davidhbernstein.github.io/DEA/reference/dea_rts_test.md)
  gave different numbers at the same seed. Parallel streams now start
  from the seed, so a run is reproducible for a given seed and `ncores`.
- **`dea_reg(seed = )` restores the caller’s random stream**, as the
  other functions taking `seed` already did.
- **[`dea_cone()`](https://davidhbernstein.github.io/DEA/reference/dea_wr.md)
  takes `xref`, `yref` and `dataref`.** Passed through `...`, they
  reached
  [`dea()`](https://davidhbernstein.github.io/DEA/reference/dea.md)
  untransformed, so the evaluated DMUs were in cone units and the
  reference set was not, and every score was wrong.
- **A string in the `data` position is an error in every function.**
  `dea_rts(x, y, "out")` used to put `"out"` in `data`, ignore it, and
  run the input orientation.
- **[`dea_ddf()`](https://davidhbernstein.github.io/DEA/reference/dea_ddf.md)
  and
  [`dea_profit()`](https://davidhbernstein.github.io/DEA/reference/dea_cost.md)
  check that `x` and `y` have the same number of rows.** The check was
  skipped with the sign checks they do not need.
- **An unbounded program is reported as unbounded.** lpSolve’s status 3
  was reported as a numerical failure with advice to rescale; the usual
  cause is an evaluated DMU with zero in every output, scored
  output-oriented against an external reference set.
- **`dea_add(measure = "ram")` warns when a score falls below 0**, which
  happens under `rts` other than `"vrs"`, where a slack can exceed its
  variable’s range. The help page said RAM was always in `[0, 1]`.
- **[`dea_boot()`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md),
  [`dea_subsample()`](https://davidhbernstein.github.io/DEA/reference/dea_subsample.md),
  [`dea_reg()`](https://davidhbernstein.github.io/DEA/reference/dea_reg.md)
  and
  [`dea_ladder()`](https://davidhbernstein.github.io/DEA/reference/dea_ladder.md)
  refuse fits from
  [`dea_nd()`](https://davidhbernstein.github.io/DEA/reference/dea_nd.md),
  [`dea_wr()`](https://davidhbernstein.github.io/DEA/reference/dea_wr.md)
  and
  [`dea_categorical()`](https://davidhbernstein.github.io/DEA/reference/dea_categorical.md).**
  All four re-solve the fit as plain radial DEA, and these fits also
  carry model `"radial"`, so they were accepted and their
  non-discretionary variables, weight restrictions or category nesting
  were silently dropped: the ladder of a
  [`dea_nd()`](https://davidhbernstein.github.io/DEA/reference/dea_nd.md)
  fit jumped on its first rung to the unrestricted score, and
  [`dea_boot()`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md)
  reported negative bias for some DMUs. A categorical fit was refused
  before, but with a message about `xref`/`yref` it never had.
- **`xref` and `yref` columns are matched by name.** They were matched
  by position alone, so a data frame `xref` holding the same inputs in
  another order was read with its columns swapped: on a 30-DMU example
  every score changed, by up to 2.3, and nothing warned. Names that are
  the same variables in another order are now lined up, names that only
  partly match are an error, and unnamed or unrelated names keep the
  positional reading.
- **[`fitted()`](https://rdrr.io/r/stats/fitted.values.html) on a
  [`dea_nd()`](https://davidhbernstein.github.io/DEA/reference/dea_nd.md)
  fit keeps the fixed variables fixed.** It scaled every input by the
  score, non-discretionary ones included, and then took off their slack,
  which is measured from the observed level: 21 of 30 projected inputs
  came out negative on one example.
- **[`fitted()`](https://rdrr.io/r/stats/fitted.values.html) works on a
  [`dea_weak()`](https://davidhbernstein.github.io/DEA/reference/dea_weak.md)
  fit**, where it stopped with a `dimnames` error. It returns the point
  along the direction, with a column for each bad output. On a
  [`dea_undesirable()`](https://davidhbernstein.github.io/DEA/reference/dea_undesirable.md)
  fit by translation it reports the bad output in the caller’s units
  instead of `trans - bad`.
- **[`slacks()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
  and
  [`multipliers()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
  give a usable reason.** They told the caller of
  [`dea_sbm()`](https://davidhbernstein.github.io/DEA/reference/dea_sbm.md),
  [`dea_add()`](https://davidhbernstein.github.io/DEA/reference/dea_add.md),
  [`dea_nd()`](https://davidhbernstein.github.io/DEA/reference/dea_nd.md)
  and others to refit with `multipliers = TRUE`, an argument those
  functions do not have; told a super-efficiency fit to refit with
  `slack = TRUE`, which super-efficiency ignores; and told a
  [`dea_weak()`](https://davidhbernstein.github.io/DEA/reference/dea_weak.md)
  fit to refit
  [`dea()`](https://davidhbernstein.github.io/DEA/reference/dea.md).
- **Inputs and outputs must be numbers.** A data frame with a factor or
  character column used to be converted as text, which cut every number
  to 7 significant digits (2.123456789 became 2.123457) and replaced a
  factor with its labels; a formula with a factor quietly added 0/1
  dummy inputs. Such a column is now refused by name. In
  [`dea_reg()`](https://davidhbernstein.github.io/DEA/reference/dea_reg.md),
  a factor in a `z` formula still enters as dummy variables.
- **Repeated unit names now warn.** Scores, peers and lambdas label
  units by name, so two units with the same row name could not be told
  apart. Fits are unchanged; the warning names the repeats and suggests
  [`make.unique()`](https://rdrr.io/r/base/make.unique.html).
- **Numerical failures are recovered and reported.** In 1.0.0, 56 of the
  1200 DMUs of one variable-returns fit failed in the solver and came
  back as `NA`, and
  [`dea()`](https://davidhbernstein.github.io/DEA/reference/dea.md) said
  nothing; a failed slack stage even left `status` at 0 with `efficient`
  quietly `NA`. Every sweep, the multiplier programs, the oriented
  [`dea_sbm()`](https://davidhbernstein.github.io/DEA/reference/dea_sbm.md),
  [`dea_add()`](https://davidhbernstein.github.io/DEA/reference/dea_add.md),
  [`dea_ddf()`](https://davidhbernstein.github.io/DEA/reference/dea_ddf.md)
  and the price models included, now retries on a reused, a fresh and a
  rescaled program and finally with the primal simplex, and on a
  self-referenced fit it retries a false “infeasible”. Any DMU still
  unsolved is warned about, never returned as a silent `NA`.
- **Free disposal reports a DMU with no dominating peer.** Against an
  external `xref`/`yref`, `rts = "fdh"` returned status 0 for every DMU,
  including those with no score; they now get status 2 and a warning, as
  the other models do.
- **[`dea_cross()`](https://davidhbernstein.github.io/DEA/reference/dea_cross.md)
  no longer loses raters** to solver failures in its secondary program.
  A DMU no rater can appraise (all inputs zero) is `NA` with a warning
  instead of `NaN` and `-Inf`, and a DMU appraised by only part of the
  panel is warned about.
- **[`plot()`](https://rdrr.io/r/graphics/plot.default.html) has a
  method for every result class.** On `dea_price`, `dea_cross` and
  `dea_sim` objects it used to draw the raw inputs against the raw
  outputs, and on `dea_rts` and `dea_boot` objects it failed with an
  error about `plot.default`. Each class now draws what it is for and
  returns the plotted data invisibly.
- **[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of scores
  draws a density reflected at the frontier.** For more than one input
  or output it drew a histogram alone; it now overlays the kernel
  density that
  [`dea_boot()`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md)
  resamples from, reflected at the boundary so no probability leaks past
  1 (or 0 for an inefficiency measure). The return value is still the
  score vector, with the density as an attribute.
- **[`summary()`](https://rdrr.io/r/base/summary.html) on a
  [`dea_window()`](https://davidhbernstein.github.io/DEA/reference/dea_window.md)
  result no longer merges observations whose labels paste alike.** Its
  `ldr` grouped scores by
  [`interaction()`](https://rdrr.io/r/base/interaction.html) levels,
  which join with `"."`, so id `"a.b"` in period `"1"` and id `"a"` in
  period `"b.1"` were one cell and `ldr` could exceed the DMU’s total
  range.
- **Named prices and directions are matched by name.**
  [`dea_cost()`](https://davidhbernstein.github.io/DEA/reference/dea_cost.md),
  [`dea_revenue()`](https://davidhbernstein.github.io/DEA/reference/dea_cost.md)
  and
  [`dea_profit()`](https://davidhbernstein.github.io/DEA/reference/dea_cost.md)
  used price vectors and matrices in position order and then overwrote
  their names, so `w = c(capital = 5, labor = 1)` against inputs
  `(labor, capital)` priced labor at 5; one test moved cost efficiency
  by 0.59. The same held for a numeric `direction` in
  [`dea_ddf()`](https://davidhbernstein.github.io/DEA/reference/dea_ddf.md)
  and
  [`dea_weak()`](https://davidhbernstein.github.io/DEA/reference/dea_weak.md).
  Names that are the variables’ names in any order are now honoured,
  names that match only some of them are an error, and unnamed input
  keeps the documented positional reading.
- **[`wr_linear()`](https://davidhbernstein.github.io/DEA/reference/dea_wr.md)
  with two variables means what it says.** A length-2 coefficient vector
  whose first entry was a valid index was read as the (index,
  coefficient) shorthand
  [`wr_bound()`](https://davidhbernstein.github.io/DEA/reference/dea_wr.md)
  used internally, so with two inputs `wr_linear(v = c(1, -2))`, meaning
  v1 - 2 v2 \<= 0, became the vacuous -2 v1 \<= 0; scores moved by 0.51.
  [`wr_bound()`](https://davidhbernstein.github.io/DEA/reference/dea_wr.md)
  now stores its term as a matrix row and a plain vector is always dense
  coefficients.
- **[`dea_reg()`](https://davidhbernstein.github.io/DEA/reference/dea_reg.md)
  refuses a fit scored against an external reference set**, as
  [`dea_boot()`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md)
  and
  [`dea_subsample()`](https://davidhbernstein.github.io/DEA/reference/dea_subsample.md)
  already did. Its bias correction builds the pseudo-technology from the
  evaluated sample, so such a fit was corrected against the wrong
  frontier and returned estimates without a warning. `L1` and `L2` are
  now checked: zero once gave a misleading “failed to converge” or an
  internal error.
- **A formula no longer drops rows with missing values.**
  `x = ~ x1 + x2` went through
  [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html)’s
  default `na.omit`, so an `NA` in both `x` and `y` gave a fit with one
  DMU fewer and no warning, and an `NA` in one of them failed on a row
  count. Missing values are now refused, as they are for every other way
  of passing data.
- **[`dea_reg()`](https://davidhbernstein.github.io/DEA/reference/dea_reg.md)
  warns when its truncated regression does not converge.** It used to
  return the optimiser’s last point without a word at fit time. The
  usual cause is not the optimiser: when the inefficiencies look
  exponential rather than truncated normal, the likelihood has no
  interior maximum and the fit slides along a ridge toward a very
  negative intercept. The bootstrap’s warning now says the same when
  more than 5% of replications fail, because the dropped ones are not a
  random subset. The example in
  [`?dea_reg`](https://davidhbernstein.github.io/DEA/reference/dea_reg.md)
  drew exponential inefficiencies and lost a quarter of its replications
  this way; it now uses the truncated normal design the model assumes.
- **[`dea_ladder()`](https://davidhbernstein.github.io/DEA/reference/dea_ladder.md)
  audits the DMU it was asked about when `dmu` is a factor.** A factor
  was used as a row index through its level code, silently auditing
  another DMU; it is now matched by name. A non-whole index such as
  `2.5` is an error instead of being truncated.
- **No rival DEA package is a dependency.** `Benchmarking` and `DJL` are
  gone from Suggests, so installing `DEA` pulls in only `lpSolveAPI`.
  Their answers are recorded in `tests/testthat/reference/`, so the
  comparison against them runs on every machine instead of being skipped
  where they are not installed.

### Performance

- **`dea(multipliers = TRUE, slack = FALSE, peers = FALSE)` solves one
  program per DMU instead of two.** Nothing in that combination needs
  the envelopment program: the score is the multiplier program’s optimal
  value by duality, and `sum_lambda` is the sum of its dual prices.
  About 1.5x faster at n = 120, p = 3, q = 2, and
  [`dea_cross()`](https://davidhbernstein.github.io/DEA/reference/dea_cross.md),
  which uses exactly this call, gains the same. The two optima agree to
  solver tolerance (about 1e-11), not exactly, so `eff` can differ in
  the last digits from a fit that asks for peers; a test pins the
  agreement. Super-efficiency and free disposal keep the envelopment
  program.

## DEA 1.0.0

CRAN release: 2026-09-10

First release.

**This package succeeds `DEA` 0.1-2**, published in 2008 by Zuleyka
Diaz-Martinez and Jose Fernandez-Menendez and archived shortly
afterwards. Both are authors of this package.

The two cover the same ground — the 2008 package had CCR, BCC, additive
and slacks-based models in envelopment and multiplier form — but **no
code is carried over**. The 2008 package bundled a C implementation of
the simplex method from GLPK; this one has no compiled code at all and
solves through **lpSolveAPI**. The implementation is new throughout and
the API is entirely different:

| `DEA` 0.1-2 | here |
|----|----|
| `dea.ccr.io.env()`, `dea.ccr.oo.env()`, `dea.bcc.io.env()`, `dea.bcc.oo.env()` | `dea(rts = "crs" / "vrs", orientation = "in" / "out")` |
| `dea.ccr.io.mul()`, `dea.ccr.oo.mul()`, `dea.bcc.io.mul()`, `dea.bcc.oo.mul()` | `dea(..., multipliers = TRUE)`, then `multipliers(fit)`: one matrix, columns `v_<input>` and `u_<output>` |
| `dea.sbm.ccr()`, `dea.sbm.ccr.io()`, `dea.sbm.ccr.oo()`, `dea.sbm.bcc()`, `dea.sbm.bcc.io()`, `dea.sbm.bcc.oo()` | `dea_sbm(rts = "crs" / "vrs", orientation = "none" / "in" / "out")` |
| `dea.add.env()` | `dea_add(measure = "unweighted")`, plus the normalized RAM and MIP measures |
| `dea.add.mul()` | [`dea_add()`](https://davidhbernstein.github.io/DEA/reference/dea_add.md) for the slacks; `dea(..., multipliers = TRUE)` for the supporting weights |

All sixteen entry points of 0.1-2 are covered, envelopment and
multiplier form alike. Code written against them will not run: the
names, the arguments and the return values are all different. The
version number starts at 1.0.0 rather than 0.1.0 because 0.1.0 would
rank *below* the archived 0.1-2 under R’s version ordering.

### Prices, and weights

- `dea(..., multipliers = TRUE)` solves the **multiplier (dual)
  program** at each DMU and returns the optimal weights `v` on the
  inputs, `u` on the outputs and the returns-to-scale intercept `u0`, in
  the caller’s own units. `multipliers(fit)` puts them in one matrix.
  For an *efficient* DMU these are not unique – there is a whole face of
  optimal weight vectors – and the documentation says so rather than
  leaving it to be discovered.

- [`dea_cost()`](https://davidhbernstein.github.io/DEA/reference/dea_cost.md)
  and
  [`dea_revenue()`](https://davidhbernstein.github.io/DEA/reference/dea_cost.md)
  – cost and revenue efficiency, each factoring **exactly** into
  technical times allocative, so a DMU that sits on the frontier while
  buying the wrong mix for its prices is visible as such.

- [`dea_profit()`](https://davidhbernstein.github.io/DEA/reference/dea_cost.md)
  – Nerlovian profit inefficiency, the profit gap normalized by the
  value of a direction. It *adds* into technical plus allocative rather
  than multiplying, because observed profit is routinely zero or
  negative and a ratio is undefined exactly where the question matters.
  Constant and non-decreasing returns are refused: maximum profit over a
  cone is unbounded as soon as one reference DMU is profitable.

- [`dea_cross()`](https://davidhbernstein.github.io/DEA/reference/dea_cross.md)
  – cross-efficiency, with the Doyle and Green (1994) benevolent and
  aggressive secondary goals. Plain cross-efficiency depends on which
  vertex of an optimal face the solver stopped at, and the spread is
  first-order rather than numerical; running both goals brackets it. On
  `charnes1981` the constant-returns model calls 19 of 70 sites
  efficient and cannot rank them, and cross-efficiency ranks all 70 with
  no ties.

### Estimators

- [`dea()`](https://davidhbernstein.github.io/DEA/reference/dea.md) —
  radial Debreu-Farrell technical efficiency under constant (`"crs"`),
  variable (`"vrs"`), non-increasing (`"nirs"`) and non-decreasing
  (`"ndrs"`) returns to scale, and under free disposal (`"fdh"`), in
  either orientation. Optional second-stage slack maximization,
  Andersen-Petersen super-efficiency, and an explicit reference
  technology through `xref`/`yref`.

- [`dea_sbm()`](https://davidhbernstein.github.io/DEA/reference/dea_sbm.md)
  — the slacks-based measure of Tone (2001), non-oriented,
  input-oriented or output-oriented. The non-oriented measure is a
  fractional program and is solved exactly by the Charnes-Cooper
  linearization.

- [`dea_add()`](https://davidhbernstein.github.io/DEA/reference/dea_add.md)
  — the additive model of Charnes, Cooper, Golany, Seiford and Stutz
  (1985), with three objective weightings: the Range Adjusted Measure of
  Cooper, Park and Pastor (1999), the Measure of Inefficiency
  Proportions, and the original unweighted total. One program on three
  scales; the projection and the efficient set are identical across
  them, and that set is exactly the Pareto-Koopmans set
  [`dea()`](https://davidhbernstein.github.io/DEA/reference/dea.md) and
  [`dea_sbm()`](https://davidhbernstein.github.io/DEA/reference/dea_sbm.md)
  find.

- [`dea_ddf()`](https://davidhbernstein.github.io/DEA/reference/dea_ddf.md)
  — the directional distance function of Chambers, Chung and Fare
  (1996), with the direction given as one of five shorthands, a fixed
  vector, or one row per DMU. Accepts zero and negative data, which the
  radial and slacks-based measures cannot.

- [`dea_rts()`](https://davidhbernstein.github.io/DEA/reference/dea_rts.md)
  — scale efficiency and the returns-to-scale classification, from a
  single sweep of the constant-, variable- and non-increasing-returns
  technologies.

### Inference

- [`dea_boot()`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md)
  — the smoothed homogeneous bootstrap of Simar and Wilson (1998): bias,
  bootstrap standard error, bias-corrected efficiency and percentile
  confidence intervals. Reports Simar and Wilson’s own
  `|bias|/se > 1/sqrt(3)` rule per DMU as `correct_worthwhile` rather
  than applying the correction silently. Parallel over replications
  through
  [`parallel::mclapply`](https://rdrr.io/r/parallel/mclapply.html).

- [`dea_rate()`](https://davidhbernstein.github.io/DEA/reference/dea_sim.md)
  — the rate a DEA estimator can attain, as the slope of log mean
  squared error on log sample size, given the number of inputs and
  outputs and the returns-to-scale assumption.

- [`dea_sim()`](https://davidhbernstein.github.io/DEA/reference/dea_sim.md)
  — simulate a convex, freely disposable technology whose input- and
  output-oriented Farrell efficiencies have a closed form, so that an
  estimator can be scored against a truth rather than against another
  implementation.

### Data

- `charnes1981` — the Program Follow Through data of Charnes, Cooper and
  Rhodes (1981), 70 school sites with five inputs and three outputs. The
  original DEA application, and the standard worked example in the
  field. Identical to the copies distributed as
  `Benchmarking::charnes1981` and `npsf::ccr81`, which were checked
  against each other before this one was made.

### Interface

- `x` and `y` accept matrices, data frames, bare numeric vectors, or –
  with `data` – character column names or one-sided formulas.

- One result class, `"dea"`, shared by all three estimators, with
  [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`nobs()`](https://rdrr.io/r/stats/nobs.html),
  [`efficiency()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md),
  [`peers()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
  and
  [`slacks()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
  methods. `efficiency(fit, "score")` maps every model’s measure onto a
  common `(0, 1]` scale, and deliberately refuses to do so for a
  directional model whose direction is neither purely input nor purely
  output, because no such mapping exists.

- `"drs"` and `"irs"` are accepted as aliases for `"nirs"` and `"ndrs"`,
  the spellings **Benchmarking** uses, so switching packages does not
  silently change the model.

- A stray positional argument is refused rather than absorbed. `data` is
  the third positional argument of every entry point, so
  `dea_add(x, y, "ram")` used to put `"ram"` there and silently take the
  default measure. It now errors.

- Input and output columns are rescaled to mean one before solving.
  Radial efficiency, the slacks-based measure and a
  proportional-direction directional distance are all invariant to this,
  so no answer changes and the linear program is much better
  conditioned; slacks come back in the caller’s own units.
