# Wilson's outlier statistic

Wilson's (1993) ratio-of-determinants statistic for finding single DMUs,
or groups of DMUs, that lie far from the rest of the data. For every
group of up to `ndel` DMUs it computes the share of the data's volume
that is left once the group is removed; a group whose removal takes much
more than any other is a candidate outlier. It is a screen to run before
fitting a frontier, which a few remote DMUs can define on their own.

## Usage

``` r
dea_outlier(x, y, data = NULL, ndel = 3, nlen = 25, fit = NULL, ...)

# S3 method for class 'dea_outlier'
print(x, ...)
# S3 method for class 'dea_outlier'
plot(x, xlab = "Number of DMUs removed",
     ylab = "log ratio", ...)
```

## Arguments

- x, y, data:

  Inputs and outputs, in any of the forms accepted by
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md). For
  the methods, an object of class `"dea_outlier"`.

- ndel:

  The largest group of DMUs to consider removing together. Every group
  of size 1 to `ndel` is evaluated, so the work grows as \\n^{ndel}\\;
  groups of three or fewer are computed by a closed form and are fast.

- nlen:

  How many of the smallest ratios to keep for each group size.

- fit:

  Optional. A
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md) fit of
  the same DMUs, scored against themselves. Its efficient DMUs that are
  in no other DMU's reference set — the ones
  [`summary()`](https://rdrr.io/r/base/summary.html) lists — are then
  marked in the results.

- xlab, ylab:

  Axis labels for `plot`.

- ...:

  Passed to [`plot`](https://rdrr.io/r/graphics/plot.default.html) by
  the `plot` method; ignored by `print`; refused by `dea_outlier`.

## Value

An object of class `"dea_outlier"`:

- subsets:

  A data frame, one row per kept group: `deleted` (group size), `rank`,
  `ratio` (\\R_L\\), `log_ratio` (\\\log(R_L / R\_{\min})\\), `dmus`
  (the DMU names), `index` (their row numbers) and, with `fit`,
  `isolated` (those of the group that are efficient in `fit` and in no
  other DMU's reference set).

- ratio:

  An `nlen` by `ndel` matrix of log ratios, column \\r\\ for groups of
  size \\r\\, smallest first. The same layout as `ratio` from
  `Benchmarking::outlier.ap`.

- rmin:

  The smallest \\R_L\\ for each group size.

- imat:

  An `ndel` by `ndel` matrix whose row \\r\\ holds the row numbers of
  the group of size \\r\\ with the smallest ratio.

- isolated:

  With `fit`, the names of the DMUs it flags.

## Details

Stack inputs and outputs into \\Z = \[X\\ Y\]\\, an \\n \times (p+q)\\
matrix. For a group \\L\\ of DMUs, \$\$R_L = \frac{\det(Z\_{(L)}'
Z\_{(L)})}{\det(Z'Z)}\$\$ where \\Z\_{(L)}\\ drops the rows in \\L\\.
\\Z\\ is not centred, as in Wilson's paper and in
`Benchmarking::outlier.ap`. \\R_L\\ lies in \\\[0, 1\]\\, and it does
not change when any input or output is rescaled.

It is computed as \\R_L = \det(I - H\_{LL})\\, with \\H =
Z(Z'Z)^{-1}Z'\\ the hat matrix, by the matrix determinant lemma; for a
single DMU this is one minus its leverage. \\H\\ is formed once, so each
group costs the determinant of a small matrix.

**Reading the result.** Wilson's diagnostic is a picture, and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws it: for
each group size, \\\log(R_L/R\_{\min})\\ for the `nlen` smallest ratios,
with a dashed line through the second smallest. If the smallest group is
unremarkable, the second is close to it and the dashed line sits near 0.
A dashed line well above 0 at some group size means that one group
stands apart from every other group of that size. The paper gives no
threshold, and none is applied here: `dea_outlier()` reports and never
labels a DMU an outlier. [`print()`](https://rdrr.io/r/base/print.html)
shows, for each group size, the smallest group and this gap.

A group whose removal leaves fewer independent DMUs than there are
variables has \\R_L = 0\\. The determinant gives rounding noise there,
so such groups are found by the rank of what is left (exact when DMUs
tie or are duplicated) and set to 0. They tie at a log ratio of 0, and
every other group of that size then has `Inf`. Groups with equal ratios
keep the order in which they are enumerated, so the lower-numbered group
comes first.

**Wilson's measure and
[`summary()`](https://rdrr.io/r/base/summary.html).**
[`summary()`](https://rdrr.io/r/base/summary.html) of a
[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md) fit
lists efficient DMUs that appear in no other DMU's reference set: they
are on the frontier because nothing in the sample resembles them. That
is a statement about the frontier. Wilson's statistic is about the whole
data cloud, inefficient DMUs included, and finds DMUs that are remote in
any direction. A DMU flagged by both is efficient only because it is
alone, and is the case most worth checking by hand; `fit` marks such
DMUs.

The search is exhaustive. It refuses more than ten million groups of
size three or less, or one million of a larger size; Wilson's FEAR
package has a faster search for bigger problems.

## Compared with Benchmarking

On the data in the tests, `rmin` agrees with `Benchmarking::outlier.ap`
to \\10^{-15}\\ and `ratio` to \\10^{-13}\\. One difference:
`outlier.ap` records the minimising group only when a later group beats
the running minimum, so when the first group it enumerates (DMUs 1 to
\\r\\) has the smallest ratio, its row of `imat` is `NA`. Here every
group is ranked, and that group is reported.

## References

Wilson, P. W. (1993). Detecting outliers in deterministic nonparametric
frontier models with multiple outputs. *Journal of Business and Economic
Statistics* 11, 319–323.

Bogetoft, P. and Otto, L. (2011). *Benchmarking with DEA, SFA, and R*,
section 5.13. New York: Springer.

## See also

[`summary.dea`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
for efficient DMUs in no other reference set;
[`dea_subsample`](https://davidhbernstein.github.io/DEA/reference/dea_subsample.md)
and
[`dea_orderm`](https://davidhbernstein.github.io/DEA/reference/dea_orderm.md)
for frontiers less sensitive to a few extreme DMUs.

## Examples

``` r
set.seed(42)
n <- 25
x <- matrix(runif(2 * n, 1, 10), n, 2, dimnames = list(NULL, c("labour", "capital")))
y <- matrix((x[, 1] * x[, 2])^0.4 * runif(n, 0.6, 1), n, 1,
            dimnames = list(NULL, "output"))
x[7, 1] <- 30          # one DMU uses far more labour
y[19, 1] <- y[19, 1] * 3  # another produces far more

w <- dea_outlier(x, y, ndel = 3, fit = dea(x, y))
w
#> --- Wilson (1993) outlier statistic ---
#> DMUs: 25   inputs: 2   outputs: 1   (0.01 sec)
#> 
#> R = share of det(Z'Z) left after removing the group (smaller is more remote).
#> log ratio of the 2nd smallest R to the smallest: a large gap means the
#> smallest group stands apart. No threshold is applied; see plot().
#> 
#>  removed  smallest       R   gap
#>        1        19 0.15580 0.904
#>        2     7, 19 0.02250 1.693
#>        3 7, 19, 21 0.01703 0.014
#> 
#> Efficient in `fit` and in no other DMU's reference set: 10
plot(w)

head(w$subsets[, c("deleted", "rank", "ratio", "dmus", "isolated")])
#>   deleted rank     ratio dmus isolated
#> 1       1    1 0.1557613   19         
#> 2       1    2 0.3846186    7         
#> 3       1    3 0.8267728   22         
#> 4       1    4 0.8690997    3         
#> 5       1    5 0.8707548   14         
#> 6       1    6 0.8972795   21         
```
