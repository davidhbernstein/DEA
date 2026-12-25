# Extreme-efficient DMUs and efficient faces

Classifies every DMU as extreme efficient, efficient but not extreme,
weakly efficient or inefficient (Charnes, Cooper and Thrall 1991), and
lists the maximal faces of the efficient frontier with the efficient
DMUs that span each (Tone's 2010 "maximal friends"), marking the
full-dimensional ones. These are the frontier's corners and facets,
which any sensitivity analysis of the efficient set starts from.

## Usage

``` r
dea_facets(x, y, data = NULL, rts = c("vrs", "crs", "nirs", "ndrs"),
           orientation = c("in", "out"), max_sets = 1e5, ...)

# S3 method for class 'dea_facets'
print(x, ...)

# S3 method for class 'dea_facets'
plot(x, ...)
```

## Arguments

- x, y, data:

  Inputs and outputs, in any of the forms accepted by
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md). For
  `print` and `plot`, an object of class `"dea_facets"`.

- rts:

  Returns to scale, as in
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md).

- orientation:

  The radial orientation used only to tell weakly efficient DMUs (radial
  score 1 with slack left) from inefficient ones. The other classes and
  the faces do not depend on it.

- max_sets:

  The most sets of DMUs to examine while looking for faces; see Details.

- ...:

  Ignored by `print`; passed to
  [`barplot`](https://rdrr.io/r/graphics/barplot.html) by `plot`;
  refused by `dea_facets`.

## Value

An object of class `"dea_facets"`:

- class:

  Each DMU's class, named by DMU: `"extreme efficient"`, `"efficient"`,
  `"weakly efficient"` or `"inefficient"`.

- table:

  The same as a data frame, with the radial score.

- faces:

  A list of the maximal efficient faces, each the names of the efficient
  DMUs on it, largest dimension first.

- face_index:

  The same faces as row numbers.

- dim:

  Each face's dimension.

- full_dimensional:

  Whether each face has dimension \\p + q - 1\\: a facet of the
  frontier.

## Details

**Classes.** A DMU is *efficient* when it is Pareto-Koopmans efficient
(no slack left in the additive model), *weakly efficient* when its
radial score is 1 but slack remains, and *inefficient* otherwise. An
efficient DMU is *extreme* when it is not a combination of other DMUs –
a vertex of the frontier, or under `"crs"` an extreme ray. The test is
exact: an efficient DMU \\o\\ is a combination of others exactly when
some combination of the other DMUs, under the same returns to scale,
uses no more input and produces no more output than \\o\\, because that
combination, dominating an efficient DMU, must equal it. Deleting an
extreme DMU changes the frontier; deleting an efficient but not extreme
one does not.

**Faces.** A set of efficient DMUs lies on one efficient face exactly
when their centroid is efficient, since the centroid is inside their
convex hull and the smallest face containing it contains them all (Tone
2010 calls such a set "friends"). Every subset of such a set is one too,
so the maximal sets are found by growing sets one DMU at a time and
keeping only those all of whose smaller subsets passed. The centroid is
tested with the additive model.

A face's dimension is the affine dimension of its DMUs under a
technology with a returns-to-scale row and the linear dimension under
`"crs"`, where faces are cones through the origin. A face of dimension
\\p + q - 1\\ is a facet.

The number of sets examined grows quickly with the number of efficient
DMUs; `max_sets` stops the search with an error rather than let it run
for hours.

On simulated data with two inputs and two outputs, 25 DMUs, six seeds,
under `"crs"` and `"vrs"`, the faces are identical to those of
`deaR::maximal_friends`. On simulated data with two inputs and one
output, 60 DMUs, four seeds, the extreme efficient DMUs are exactly
those whose
[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md)
super-efficiency score exceeds 1 or does not exist.

## References

Charnes, A., Cooper, W. W. and Thrall, R. M. (1991). A structure for
classifying and characterizing efficiency and inefficiency in data
envelopment analysis. *Journal of Productivity Analysis* 2, 197–237.

Tone, K. (2010). Variations on the theme of slacks-based measure of
efficiency in DEA. *European Journal of Operational Research* 200,
901–907.

## See also

[`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md) with
`super = TRUE`,
[`dea_add`](https://davidhbernstein.github.io/DEA/reference/dea_add.md)
for the efficiency test,
[`summary.dea`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
for efficient DMUs in no other reference set.

## Examples

``` r
## The vrs frontier runs 1 -> 2 -> 4; DMU 3 is the midpoint of 2 and 4, and
## DMU 5 uses the least input but produces less than DMU 1.
x <- c(1, 2, 3, 4, 1); y <- c(1, 3, 4, 5, 0.5)
f <- suppressWarnings(dea_facets(x, y, rts = "vrs"))
f
#> --- Extreme-efficient DMUs and efficient faces ---
#> technology:  VRS   DMUs: 5   inputs: 1   outputs: 1   (0.01 sec)
#> 
#> 
#> extreme efficient         efficient  weakly efficient       inefficient 
#>                 3                 1                 1                 0 
#> 
#> maximal efficient faces: 2, of which 2 full-dimensional (dimension 1)
#>   [1, facet] 2, 3, 4
#>   [1, facet] 1, 2
f$class
#>                   1                   2                   3                   4 
#> "extreme efficient" "extreme efficient"         "efficient" "extreme efficient" 
#>                   5 
#>  "weakly efficient" 

sim <- dea_sim(30, 2, 1, seed = 2)
dea_facets(sim$x, sim$y, rts = "crs")
#> --- Extreme-efficient DMUs and efficient faces ---
#> technology:  CRS   DMUs: 30   inputs: 2   outputs: 1   (0.01 sec)
#> 
#> 
#> extreme efficient         efficient  weakly efficient       inefficient 
#>                 4                 0                 0                26 
#> 
#> maximal efficient faces: 3, of which 3 full-dimensional (dimension 2)
#>   [2, facet] 2, 21
#>   [2, facet] 2, 28
#>   [2, facet] 27, 28
```
