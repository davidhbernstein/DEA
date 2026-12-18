## Update submission

This is an update of `DEA` from 1.0.0, on CRAN since September 2026, to 1.1.0.

It adds nineteen exported functions, listed in `NEWS.md`. The main ones are
inference (a test of returns to scale, m out of n subsampling intervals, a
two-stage efficiency regression), panel data with the Malmquist index and
window analysis, order-m and order-alpha partial frontiers, weight restrictions, models for environmental, categorical and
undesirable variables, and an efficiency ladder reporting how much of a score
rests on any one peer. It also hardens the linear-programming layer against
numerical failures that previously left estimates silently missing.

**Compatibility with 1.0.0**, checked by running both versions side by side
(`NEWS.md`, "What changes for code written against 1.0.0"): no argument was
removed, renamed or given a new default, and the same calls give the same
numbers except where 1.0.0's answer was wrong. Two changes can affect existing
code: a factor, character or date column among the inputs, outputs or prices
is now an error (1.0.0 accepted it and returned wrong numbers), and `peers()`
labels DMUs of unnamed data by integer row number instead of the strings
"1", "2", ...

The authorship is unchanged from 1.0.0. Zuleyka Diaz-Martinez and Jose
Fernandez-Menendez, the authors of the archived `DEA` 0.1-2, are authors of
this package. No code is shared with 0.1-2, and there is still no compiled code
and no third-party copyright to declare.

## Test environments

* local macOS (Apple M4), R 4.5.2: `R CMD check --as-cran`
* win-builder, R-devel (2026-12-17 r91109 ucrt): 1 NOTE, below
* GitHub Actions, five-platform matrix (`.github/workflows/R-CMD-check.yaml`)
* the declared floor, R >= 4.0.0, by a token-level scan of every R file
  (`tools/check_r_version_floor.R`, not shipped)

## R CMD check results

0 errors | 0 warnings | 1-2 notes.

On win-builder, one NOTE from the incoming feasibility check:

* "Possibly misspelled words in DESCRIPTION: Malmquist, disposability". Both
  are spelled correctly: the Malmquist productivity index, and weak
  disposability of undesirable outputs, are standard terms in this field.

Locally, one or two NOTEs from the machine rather than the package:

* "checking HTML version of manual": the local HTML Tidy is too old to run.
  Always present here.
* "checking for future file timestamps ... unable to verify current time":
  only when the time server cannot be reached, so it comes and goes between
  runs on the same sources.

## Reverse dependencies

None: no CRAN package depends on, imports or suggests `DEA`.
