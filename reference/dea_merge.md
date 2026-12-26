# Potential gains from mergers

Scores hypothetical mergers against the existing technology and splits
the potential gain into learning, harmony and size effects, after
Bogetoft and Wang (2005). A merged unit uses the sum of its partners'
inputs to produce the sum of their outputs, and is scored against the
original reference set.

## Usage

``` r
dea_merge(x, y, groups, data = NULL,
          rts = c("vrs", "crs", "nirs", "ndrs"),
          orientation = c("in", "out"), scaling = TRUE,
          xref = NULL, yref = NULL, dataref = NULL, ...)

# S3 method for class 'dea_merge'
print(x, digits = 4, ...)

# S3 method for class 'dea_merge'
plot(x, ...)
```

## Arguments

- x, y, data:

  Inputs and outputs of the DMUs that may merge, in any of the forms
  accepted by
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md). For
  `print` and `plot`, an object of class `"dea_merge"`.

- groups:

  A list with one element per merger, each giving the DMUs that merge,
  by position or by name: `list(c(1, 2), c("C", "D"))`. Mergers may
  share DMUs, since they are alternatives rather than one plan. Names on
  the list label the mergers; otherwise the members are joined by `"+"`.
  A merger of one DMU is allowed and decomposes into that DMU's own
  score.

- rts:

  Returns to scale, as in
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md).
  `"fdh"` is not offered: the harmony effect averages the partners,
  which is a convexity argument.

- orientation:

  `"in"` or `"out"`, as in
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md).

- scaling, xref, yref, dataref:

  As in [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md).
  With an external reference set, both the partners and the merged units
  are scored against it; it may have a different number of DMUs.

- digits:

  Rounding for `print`.

- ...:

  Ignored by `print`; passed to
  [`barplot`](https://rdrr.io/r/graphics/barplot.html) by `plot`;
  refused by `dea_merge`.

## Value

An object of class `"dea_merge"`:

- table:

  A data frame with one row per merger: `merger`, `members`, `eff`,
  `estar`, `learning`, `harmony` and `size`.

- eff, estar, learning, harmony, size:

  The same columns as named vectors.

- individual:

  Each DMU's own score against the reference set.

- groups:

  The mergers-by-DMUs 0/1 matrix.

- merged_x, merged_y:

  The merged units' inputs and outputs.

- status:

  lpSolve status of the merged, projected and harmony programs, one row
  per merger.

## Details

For a merger of DMUs in a group \\G\\, \$\$E =
\mathrm{score}\Big(\sum\_{j\in G} x_j,\\ \sum\_{j\in G} y_j\Big)\$\$
with [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md)'s
radial score against the reference set. In input orientation \\E \< 1\\
means the merged unit could produce its outputs with the share \\E\\ of
its inputs; in output orientation, where scores are \\\phi \ge 1\\, \\E
\> 1\\ means it could expand its outputs by that factor. Either is a
potential gain: the technology says such a unit is possible, not that
the merger delivers it. A score on the other side of 1 places the merged
unit beyond the frontier: by this measure the partners do better apart,
and the decomposition shows which effect says so.

Part of \\E\\ is only the partners' own inefficiency, which they could
remove without merging. Projecting each partner onto the frontier first
(\\e_j x_j\\ in input orientation, \\e_j y_j\\ in output orientation)
and summing gives \$\$E^\* = \mathrm{score}(\textrm{summed
projections}), \qquad \textrm{learning} = E / E^\*,\$\$
\$\$\textrm{harmony} = \mathrm{score}(\textrm{summed projections} /
\|G\|), \qquad \textrm{size} = E^\* / \textrm{harmony},\$\$ so that \\E
= \textrm{learning} \times \textrm{harmony} \times \textrm{size}\\
exactly. Harmony is the gain from combining the partners' input-output
mixes at their average size, and size is what remains, the effect of
operating at the merged scale. Under constant returns a score does not
change when a point is scaled, so size is 1 identically.

**A merged unit can lie outside the technology.** Under `"vrs"` or
`"nirs"` the frontier stops at the largest reference DMUs, and a merger
adds up outputs. In input orientation a merged unit producing more of
some output than any convex combination of the reference DMUs has no
feasible score: its `eff`, `estar`, `learning` and `size` are `NA`, with
status 2, and a warning names it. This is common. On
[`dea_sim`](https://davidhbernstein.github.io/DEA/reference/dea_sim.md)
data with two inputs and one output, 100 random pairs per seed and five
seeds, 89% of pairs at \\n = 50\\ and 87% at \\n = 200\\ were infeasible
under `"vrs"` or `"nirs"` in input orientation, and none under `"crs"`
or `"ndrs"`. Output orientation does not have this problem for merged
units, whose inputs are sums. Which technology fits a merger question is
a modelling choice, and `dea_merge()` does not make it.

If a partner has no score of its own, as can happen against an external
reference set, its projection is undefined and `dea_merge()` stops,
naming it.

## Compared with Benchmarking

On the data in the tests, `eff`, `estar` and `harmony` agree with
`Benchmarking::dea.merge` to about \\10^{-12}\\ under `"crs"`, `"vrs"`
and `"ndrs"` (Benchmarking's `"irs"`), in both orientations and with a
40-DMU external reference set. Where this function reports `NA` for a
merged unit outside the technology, `dea.merge` returns `Inf` for the
score and carries it into `learning` (`NaN`) and `size` (`Inf`). Where a
partner has no score of its own, `dea.merge` uses `-Inf` in the
projection and returns 0 for `Estar` and `harmony`; this function stops
instead.

## References

Bogetoft, P. and Wang, D. (2005). Estimating the potential gains from
mergers. *Journal of Productivity Analysis* 23, 145–171.

Bogetoft, P. and Otto, L. (2011). *Benchmarking with DEA, SFA, and R*,
chapter 9. New York: Springer.

## See also

[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md) for the
scores used throughout.

## Examples

``` r
## Two inputs, one output. DMUs 1 and 2 are efficient but specialised; the
## average of the two is not, so merging them has a harmony gain.
x <- cbind(labour = c(1, 4, 2, 4, 3), capital = c(4, 1, 2, 4, 6))
y <- cbind(output = rep(1, 5))
m <- suppressWarnings(dea_merge(x, y, list(c(1, 2), c(3, 4)), rts = "crs"))
m
#> --- Potential gains from mergers (Bogetoft and Wang) ---
#> technology:  CRS, input orientation
#> mergers: 2   DMUs: 5   (0.01 sec)
#> 
#> eff < 1: the merged unit could produce its outputs with that share of its inputs;
#> eff > 1: the partners do better apart.
#> eff = learning x harmony x size
#> 
#>  merger members    eff estar learning harmony size
#>     1+2       2 0.8000   0.8   1.0000     0.8    1
#>     3+4       2 0.6667   1.0   0.6667     1.0    1

## Under variable returns in input orientation, a merger that produces more
## than any DMU in the sample has no score.
suppressWarnings(dea_merge(x, y, list(c(1, 2)), rts = "vrs"))$table
#>   merger members eff estar learning harmony size
#> 1    1+2       2  NA    NA       NA     0.8   NA

sim <- dea_sim(80, 2, 2, seed = 3)
dea_merge(sim$x, sim$y, list(c(1, 2), c(3, 4, 5)), rts = "vrs",
          orientation = "out")
#> --- Potential gains from mergers (Bogetoft and Wang) ---
#> technology:  VRS, output orientation
#> mergers: 2   DMUs: 80   (0.02 sec)
#> 
#> eff > 1: the merged unit could expand its outputs by that factor;
#> eff < 1: the partners do better apart.
#> eff = learning x harmony x size
#> 
#>  merger members    eff  estar learning harmony   size
#>     1+2       2 0.6265 0.5917   1.0589  1.1071 0.5344
#>   3+4+5       3 0.5171 0.4943   1.0462  1.2306 0.4016
```
