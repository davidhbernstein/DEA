# Categorical environmental variables, as nested reference sets

Score each DMU only against units whose environment was no more
favourable than its own. The categorical model of Banker and Morey
(1986b), implemented by restricting the reference set rather than by
their mixed-integer program.

## Usage

``` r
dea_categorical(x, y, category, data = NULL,
                rts = c("vrs", "crs", "nirs", "ndrs"),
                orientation = c("in", "out"),
                slack = TRUE, peers = TRUE, scaling = TRUE)

# S3 method for class 'dea_categorical'
print(x, ...)
# S3 method for class 'dea_categorical'
summary(object, ...)
```

## Arguments

- x, y, data:

  Inputs and outputs, in any of the forms accepted by
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md). For
  the `print` method, an object of class `"dea_categorical"`.

- category:

  The environment, as an **ordered** factor or a numeric rank, one entry
  per DMU, or a column name when `data` is given. **Higher means more
  favourable.** An unordered factor is refused.

- rts, orientation, slack, peers, scaling:

  As in [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md).

- object:

  An object of class `"dea_categorical"`.

- ...:

  Ignored.

## Value

An object of class `c("dea_categorical", "dea")`. Beyond the usual
components:

- category, category_levels, n_category:

  The environment as an ordered factor, its levels from least to most
  favourable, and how many there are.

- reference_size:

  How many DMUs each unit was scored against.

- pooled_eff:

  What the same fit gives with no categories at all.

- category_effect:

  How much the DMU's efficiency improves, on the common \\(0,1\]\\
  scale, from being compared only with units no better placed. Never
  negative.

## Details

A school in a deprived catchment, a hospital in a rural district, a
branch in a small town: the DMU operates in an environment it did not
choose and cannot change, and scoring it against units in easier
environments measures the environment rather than the management. The
environment is *ordered* but is not a quantity — "more deprived" is a
rank, not a number of units of anything — so it cannot simply be added
as an input.

The fix is a restriction on who may be a peer, and nothing else. Order
the categories from least to most favourable; a DMU in category \\k\\ is
scored against every DMU in categories \\1..k\\. That is `xref`/`yref`
applied once per category: no new program and no integer variables. Two
identities follow and are worth knowing, because they make the output
readable: the *top* category's scores are exactly the pooled ones, and
the *bottom* category's are exactly an ordinary fit on that subset
alone.

**Banker and Morey's own formulation is deliberately not built.** Theirs
is a mixed-integer program, and Charnes, Cooper, Lewin and Seiford
(1994, ch. 3) are explicit that it "incorrectly prescribes categories
that are undefined or meaningless" — it can hand a DMU a target in a
category that does not exist. Adapting the solution procedure rather
than the model is both correct and allows several categorical variables
at once, which the mixed-integer version does not.

**Which end is which is asked for explicitly**, because getting it
backwards does not error, it silently answers the opposite question.
`category` must be an ordered factor or a numeric rank; an unordered
factor is refused, since alphabetical order is not an ordering of
environments. The reference-set size per category is printed so the
direction is visible in the output rather than taken on trust.

**Nesting costs sample size, and the cost falls on category 1**, which
is scored against its own members alone. A design that is comfortable
pooled can be far below the \\n \ge 3(p+q)\\ rule of thumb once split,
with almost everything efficient by dimension rather than by
performance. The scores stay finite and plausible, so a warning is the
only notice there is, and it is raised per category with the category
named.

**If the categories are not nested, this is the wrong function.** Public
versus private universities are not ordered — neither environment's
advantages are a subset of the other's — and inventing an order produces
a number that answers nothing. The right analysis there is a separate
one per group, or a metafrontier through `xref`/`yref`.
[`summary()`](https://rdrr.io/r/base/summary.html) says so.

## References

Banker, R. D. and Morey, R. C. (1986b). The use of categorical variables
in data envelopment analysis. *Management Science* 32, 1613–1627.

Charnes, A., Cooper, W. W., Lewin, A. Y. and Seiford, L. M. (1994).
*Data Envelopment Analysis: Theory, Methodology and Application*.
Kluwer.

## See also

[`dea_nd`](https://davidhbernstein.github.io/DEA/reference/dea_nd.md)
for variables that are continuous but outside the DMU's control,
[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md).

## Examples

``` r
set.seed(21)
n <- 90
x <- matrix(runif(n * 2, 2, 10), n, 2,
            dimnames = list(NULL, c("staff", "budget")))
env <- rep(1:3, length.out = n)
y <- matrix((x[, 1] * x[, 2])^0.4 * c(1, 1.15, 1.32)[env] *
            exp(-abs(rnorm(n, 0, 0.2))), n, 1, dimnames = list(NULL, "output"))
catg <- factor(c("deprived", "average", "affluent")[env],
               levels = c("deprived", "average", "affluent"), ordered = TRUE)

r <- dea_categorical(x, y, catg)
r
#> --- Categorical environment: nested reference sets ---
#> technology:  VRS, input orientation
#> DMUs: 90   inputs: 2   outputs: 1   categories: 3   (0.025 sec)
#> 
#> category 1 is the LEAST favourable environment and is scored against
#> itself alone; each later one is scored against every category up to it
#>   category  n reference mean_eff mean_pooled effect
#> 1 deprived 30        30   0.9157      0.7488 0.1669
#> 2  average 30        60   0.9166      0.7756 0.1410
#> 3 affluent 30        90   0.9012      0.9012 0.0000
#> 
#> `effect` is how much a DMU's efficiency improves on the (0, 1] scale
#> by being compared only with units no better placed than itself.

## The top category is scored against everyone, so it gains nothing.
tapply(r$category_effect, r$category, mean)
#>      deprived       average      affluent 
#>  1.669433e-01  1.409568e-01 -4.078219e-15 
```
