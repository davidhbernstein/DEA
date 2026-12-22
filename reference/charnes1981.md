# Program Follow Through: the original data envelopment analysis data set

Seventy US primary school sites from Program Follow Through, a federally
sponsored programme of remedial assistance to disadvantaged pupils. This
is the data set on which Charnes, Cooper and Rhodes introduced and
applied the model that carries their name, and it remains the standard
worked example in the field.

## Usage

``` r
data(charnes1981)
```

## Format

A data frame with 70 rows and 10 columns.

- `site`:

  School site name. Not unique: 38 distinct names across 70 rows, since
  several cities contributed more than one site — New York and
  Philadelphia nine each.

- `pft`:

  Logical. `TRUE` for the 49 sites enrolled in Program Follow Through
  (rows 1–49), `FALSE` for the 21 that were not (rows 50–70).

- `x1`:

  Input: education level of the mother.

- `x2`:

  Input: highest occupation of a family member.

- `x3`:

  Input: parental visits to the school.

- `x4`:

  Input: time spent with children on school-related topics.

- `x5`:

  Input: number of teachers at the site.

- `y1`:

  Output: reading score.

- `y2`:

  Output: mathematics score.

- `y3`:

  Output: self-esteem score.

## Details

Five inputs and three outputs on seventy units, which by the rule of
thumb \\n \ge 3(p+q)\\ is comfortably enough — 70 against 24 — and is
nonetheless a problem in eight dimensions. Expect a large efficient set,
and see the discussion of the curse of dimensionality in
[`dea_rate`](https://davidhbernstein.github.io/DEA/reference/dea_sim.md)
before reading much into the scores of the units that reach 1.

The `pft` flag makes this a natural example for an explicit reference
technology: scoring the enrolled sites against the frontier spanned by
the non-enrolled ones, or the reverse, is a metafrontier comparison and
is what `xref`/`yref` are for.

## Source

Charnes, A., Cooper, W. W. and Rhodes, E. (1981). Evaluating program and
managerial efficiency: an application of data envelopment analysis to
Program Follow Through. *Management Science* 27, 668–697.

The values here are identical to those distributed as
`Benchmarking::charnes1981` and `npsf::ccr81`; the two were checked
against each other before this copy was made and agree on every one of
the \\70 \times 8\\ measurements. The columns have been renamed and the
programme indicator turned into a logical, but no number has been
altered.

## Note

The site names are as distributed, including the misspellings “Chigago”
and “Philidelphia”. They are left alone rather than silently corrected,
so that this copy can be compared against the others without a diff
appearing where none belongs.

## References

Charnes, A., Cooper, W. W. and Rhodes, E. (1978). Measuring the
efficiency of decision making units. *European Journal of Operational
Research* 2, 429–444.

## Examples

``` r
data(charnes1981)
x <- charnes1981[, c("x1", "x2", "x3", "x4", "x5")]
y <- charnes1981[, c("y1", "y2", "y3")]

## The model of the original paper: constant returns, input oriented.
ccr <- dea(x, y, rts = "crs", orientation = "in")
ccr
#> --- Data envelopment analysis ---
#> model:       radial (Debreu-Farrell)
#> technology:  CRS, input orientation
#> DMUs: 70   inputs: 5   outputs: 3   (0.019 sec)
#> 
#> theta (input-oriented, 1 = on the frontier)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.7883  0.9002  0.9404  0.9378  1.0000  1.0000 
#> 
#> efficient DMUs: 19 of 70

## Variable returns, and the scale decomposition between the two.
dea_rts(x, y, orientation = "in")
#> --- Returns to scale (input orientation) ---
#> DMUs: 70   inputs: 5   outputs: 3
#> 
#> classification
#> 
#> irs crs drs 
#>  17  19  34 
#> 
#> scale efficiency
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.8733  0.9839  0.9936  0.9838  1.0000  1.0000 
#> 
#> at most productive scale size (SE = 1): 19 of 70

# \donttest{
## Score the enrolled sites against the frontier spanned by the sites that
## were NOT enrolled -- a metafrontier comparison, not an internal ranking.
## Only 21 sites span that frontier, fewer than 3(p + q) = 24 for these eight
## variables, so dea() warns about the curse of dimensionality (see ?dea).
## The warning is silenced here; read the scores with it in mind.
inp <- charnes1981$pft
suppressWarnings(dea(x[inp, ], y[inp, ], rts = "vrs", orientation = "in",
                     xref = x[!inp, ], yref = y[!inp, ]))
#> --- Data envelopment analysis ---
#> model:       radial (Debreu-Farrell)
#> technology:  VRS, input orientation
#> DMUs: 49   inputs: 5   outputs: 3   (0.008 sec)
#> scored against an EXTERNAL reference set of 21 DMUs; scores are not bounded by 1
#> 
#> theta (input-oriented, 1 = on the frontier)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.7963  0.9521  1.0724  1.1004  1.1925  2.1543 
#> 
#> efficient DMUs: 0 of 49
# }
```
