# Cost, revenue and profit efficiency

Efficiency when prices are known. Technical efficiency asks whether a
DMU is on the frontier; these ask whether it is at the right *point* on
it. A DMU can be perfectly efficient technically and still be buying the
wrong input mix for the prices it faces, and only a price-based measure
sees that.

## Usage

``` r
dea_cost(x, y, w, data = NULL,
         rts = c("vrs", "crs", "nirs", "ndrs"),
         peers = TRUE, scaling = TRUE,
         xref = NULL, yref = NULL, dataref = NULL, ...)

dea_revenue(x, y, r, data = NULL,
            rts = c("vrs", "crs", "nirs", "ndrs"),
            peers = TRUE, scaling = TRUE,
            xref = NULL, yref = NULL, dataref = NULL, ...)

dea_profit(x, y, w, r, data = NULL,
           direction = c("both", "in", "out", "unit", "mean", "range"),
           rts = c("vrs", "nirs"),
           peers = TRUE, scaling = TRUE,
           xref = NULL, yref = NULL, dataref = NULL, ...)

# S3 method for class 'dea_price'
plot(x, ...)
```

## Arguments

- x, y, data:

  Inputs and outputs, in any of the forms accepted by
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md).

- w:

  Input prices. Either a length-\\p\\ numeric vector, meaning one price
  list faced by every DMU, or an \\n \times p\\ matrix or data frame
  with one row per DMU, or – with `data` – column names or a one-sided
  formula. All prices must be strictly positive. A bare vector is read
  as a shared price list, *not* as one observation per DMU; when \\n =
  p\\ makes the two readings indistinguishable, the call is refused
  rather than guessed. A named vector, or a matrix with column names,
  whose names are the input names in any order is matched to the inputs
  by name; names that match only some of them are an error, and
  unrelated names (or none) mean position order.

- r:

  Output prices, in the same forms, with \\q\\ in place of \\p\\.

- rts:

  Returns to scale, as in
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md).
  `dea_profit()` accepts only `"vrs"` and `"nirs"`; see **Details**.

- direction:

  For `dea_profit()`, the direction \\g\\ the profit gap is normalized
  by, in the forms
  [`dea_ddf`](https://davidhbernstein.github.io/DEA/reference/dea_ddf.md)
  accepts — including `"range"`, which normalizes by the value of the
  distance to the ideal point. The one direction it cannot use is a zero
  one: the gap is divided by \\w'g_x + r'g_y\\, so a DMU at the ideal
  point, whose range direction is zero by construction, is an error here
  where
  [`dea_ddf`](https://davidhbernstein.github.io/DEA/reference/dea_ddf.md)
  answers it with \\\beta = 0\\.

- peers, scaling, xref, yref, dataref:

  As in [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md).

- ...:

  In [`plot()`](https://rdrr.io/r/graphics/plot.default.html), passed to
  the underlying plotting call. In the fitting functions, not used:
  present only so that arguments written for another DEA package –
  `RTS`, `ORIENTATION`, `SLACK`, `W` from Benchmarking, `model` from
  rDEA, `maxslack` from deaR – stop with an error that gives this
  package's spelling, rather than R's bare “unused argument”.

## Value

An object of class `"dea_price"`, a list whose components include:

- eff:

  Overall efficiency. For cost and revenue, a ratio in \\(0, 1\]\\ where
  1 is best. For profit, the Nerlovian gap, where **0 is best and larger
  is worse**.

- technical, allocative:

  The two factors of `eff`. Cost and revenue efficiency *multiply*:
  `eff == technical * allocative`. The Nerlovian gap *adds*:
  `eff == technical + allocative`.

- optimal, observed:

  Minimum cost and observed cost, or maximum revenue and observed
  revenue. Not present for `dea_profit()`, which reports `profit_max`
  and `profit_obs` instead.

- optimal_q:

  The cost-minimizing input mix, or the revenue-maximizing output mix,
  in the caller's units. Also returned by
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html).

- lambda, status, dmu, ref, n, nref, p, q:

  As in [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md).

## Details

**The decomposition is the point.** Cost efficiency is \$\$CE_o =
\frac{\min\\w_o'x : (x, y_o) \in T\\}{w_o'x_o} = \theta_o \times
AE_o\$\$ the first factor being the input-oriented radial score and the
second the loss from using the wrong mix at these prices. Both are in
\\(0, 1\]\\, and a DMU is cost efficient only if it is both technically
and allocatively efficient. Revenue efficiency decomposes the same way
against the output-oriented score.

**Profit is not a ratio, and this implementation does not pretend it
is.** Observed profit is routinely zero and sometimes negative, so
\\\Pi_o/\Pi^\*\\ is undefined or meaningless exactly where the question
matters. The measure used is the Nerlovian one, the profit gap
normalized by the value of a direction, \$\$\frac{\Pi^\* -
\Pi_o}{w_o'g_x + r_o'g_y}\$\$ which the Chambers-Chung-Fare duality
splits exactly into the directional distance \\\beta\\ in the same
direction plus an allocative remainder. Both parts are non-negative and
bigger is worse, matching
[`dea_ddf`](https://davidhbernstein.github.io/DEA/reference/dea_ddf.md)
and reversing the convention of the other two functions.

**Constant and non-decreasing returns are refused for profit**, and this
is a property of the problem rather than a gap in the implementation:
over a cone, one profitable reference DMU makes maximum profit
unbounded, because scaling that DMU up scales its profit up with it.
Maximum profit is a variable-returns concept.

**An external reference set can make the cost program infeasible** under
variable returns, for the same reason it can for
[`dea_sbm`](https://davidhbernstein.github.io/DEA/reference/dea_sbm.md):
the program must match the evaluated DMU's output from a convex
combination of the reference DMUs, and an outsider producing more than
any of them cannot be matched. `NA` is returned with a warning naming
the cause. Under constant returns the cone always reaches, so this does
not arise.

**Prices are assumed exogenous to the DMU.** Nothing here tests that,
and where a DMU is large enough to move its own prices the measures
answer a question about a price-taker that the DMU is not.

## References

Farrell, M. J. (1957). The measurement of productive efficiency.
*Journal of the Royal Statistical Society A* 120, 253–281.

Chambers, R. G., Chung, Y. and Fare, R. (1998). Profit, directional
distance functions, and Nerlovian efficiency. *Journal of Optimization
Theory and Applications* 98, 351–364.

## See also

[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md),
[`dea_ddf`](https://davidhbernstein.github.io/DEA/reference/dea_ddf.md),
[`dea_cross`](https://davidhbernstein.github.io/DEA/reference/dea_cross.md)

## Examples

``` r
X <- as.matrix(charnes1981[, paste0("x", 1:5)])
Y <- as.matrix(charnes1981[, paste0("y", 1:3)])

## One price list faced by every school site.
ce <- dea_cost(X, Y, w = c(1.4, 0.9, 2.1, 1.2, 1.0), rts = "crs")
ce
#> --- Cost efficiency ---
#> technology:  CRS
#> DMUs: 70   inputs: 5   outputs: 3   (0.008 sec)
#> 
#> cost efficiency (1 = best)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.6229  0.7533  0.7931  0.8087  0.8465  1.0000 
#> 
#>   = technical  x  allocative
#>              Min. 1st Qu. Median   Mean 3rd Qu. Max.
#> technical  0.7883  0.9002 0.9404 0.9378  1.0000    1
#> allocative 0.7226  0.8051 0.8516 0.8616  0.9186    1
#> 
#> fully cost efficient: 2 of 70  (19 are technically efficient, of which 17 use the wrong mix for their prices)

## The decomposition is exact, and this is what it buys: sites that are on the
## frontier but are not buying the cheapest mix that would keep them there.
sum(ce$technical > 1 - 1e-9)      # technically efficient
#> [1] 19
sum(ce$eff == 1)                  # AND allocatively efficient
#> [1] 2

## Revenue efficiency, with prices on the three outputs.
re <- dea_revenue(X, Y, r = c(3, 2.5, 1.8), rts = "crs")
re
#> --- Revenue efficiency ---
#> technology:  CRS
#> DMUs: 70   inputs: 5   outputs: 3   (0.008 sec)
#> 
#> revenue efficiency (1 = best)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.5295  0.6643  0.7943  0.7869  0.8822  1.0000 
#> 
#>   = technical  x  allocative
#>              Min. 1st Qu. Median   Mean 3rd Qu. Max.
#> technical  0.7883  0.9002 0.9404 0.9378   1.000    1
#> allocative 0.6228  0.7482 0.8267 0.8351   0.925    1
#> 
#> fully revenue efficient: 8 of 70  (19 are technically efficient, of which 11 use the wrong mix for their prices)
all.equal(unname(re$eff), unname(re$technical * re$allocative))
#> [1] TRUE

## Profit efficiency needs prices on both sides, and variable returns.
pe <- dea_profit(X, Y, w = c(1.4, 0.9, 2.1, 1.2, 1.0), r = c(3, 2.5, 1.8))
all.equal(unname(pe$eff), unname(pe$technical + pe$allocative))
#> [1] TRUE
```
