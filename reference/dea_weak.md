# Weak disposability of undesirable outputs

The directional distance function on the weak-disposability technology,
where bad outputs can be reduced only by scaling the activity back
rather than thrown away freely. Chung, Fare and Grosskopf (1997), with
the variable-returns formulation of Kuosmanen (2005).

## Usage

``` r
dea_weak(x, y, bad, data = NULL,
         direction = c("goods_bads", "all", "bads"),
         rts = c("vrs", "crs"),
         technology = c("kuosmanen", "fare"),
         peers = TRUE, scaling = TRUE)

# S3 method for class 'dea_weak'
print(x, ...)
```

## Arguments

- x, y, data:

  Inputs and the *good* outputs, in any of the forms accepted by
  [`dea`](https://davidhbernstein.github.io/DEA/reference/dea.md). For
  the `print` method, an object of class `"dea_weak"`.

- bad:

  The undesirable outputs, one column each.

- direction:

  `"goods_bads"` raises good output and lowers bad output together,
  holding inputs — the Chung-Fare-Grosskopf default. `"all"` also
  contracts inputs; `"bads"` moves only the bads. A numeric vector of
  length \\p+q+b\\ or a matrix with one row per DMU gives an explicit
  direction. Every entry is a **magnitude**: the signs are already in
  the program, so a negative entry is refused. Names that are the
  variable names in any order are matched by name.

- rts:

  `"vrs"` or `"crs"`. The one-sided technologies have no standard
  weak-disposability form and are not offered.

- technology:

  Which variable-returns formulation. Ignored under `"crs"`, where the
  two are the same program.

- peers, scaling:

  As in
  [`dea_ddf`](https://davidhbernstein.github.io/DEA/reference/dea_ddf.md).

- ...:

  Ignored.

## Value

An object of class `c("dea_weak", "dea")`. `eff` is \\\beta\\: the
proportion by which good output could rise and bad output fall at the
same time, 0 on the frontier and larger worse, as in
[`dea_ddf`](https://davidhbernstein.github.io/DEA/reference/dea_ddf.md).
Also `lambda` and, for the Kuosmanen form, `mu`; `bad`; and `null_joint`
with `n_clean`.

## Details

[`dea_undesirable`](https://davidhbernstein.github.io/DEA/reference/dea_undesirable.md)
offers two routes that are honest rearrangements of an ordinary program,
and neither encodes the one thing everybody believes about pollution:
that you cannot simply stop producing it. Under free disposal a DMU may
always cut its bad output at no cost, so the model will cheerfully
prescribe less pollution and the same product.

Weak disposability is an equality row: \$\$\sum_j \lambda_j x\_{ij} \le
x\_{io} - \beta g\_{xi}\$\$ \$\$\sum_j \lambda_j y\_{rj} \ge y\_{ro} +
\beta g\_{yr}\$\$ \$\$\sum_j \lambda_j b\_{fj} = b\_{fo} - \beta
g\_{bf}\$\$ so the bads can be reduced only by moving along the
technology rather than by assumption.

**Null-jointness is a property of the data, not a constraint.** The
technology means what it is supposed to mean only if no good output can
be had without some bad; a DMU with positive goods and zero bads says
the opposite, and one such row lets the frontier claim that clean
production is already feasible. It cannot be imposed by a constraint, so
it is checked, reported by
[`print()`](https://rdrr.io/r/base/print.html), and warned about.

## Which variable-returns formulation, and how much it matters

Fare and Grosskopf's variable-returns version applies one abatement
factor to the whole sample, which in linear form is the single-intensity
program above with \\\sum\lambda = 1\\. Kuosmanen (2005) showed this is
not the minimal technology satisfying weak disposability and variable
returns, and gave a two-vector form in which each DMU carries its own
abatement factor: \$\$\sum_j (\lambda_j + \mu_j) x\_{ij} \le x\_{io} -
\beta g\_{xi}, \quad \sum_j (\lambda_j + \mu_j) = 1\$\$ with the good
and bad rows still in \\\lambda\\ alone, so \\\sum\lambda\\ may fall
below 1 while the input side still averages to one. That is strictly
more freedom — \\\mu = 0\\ is always available — so Kuosmanen's
technology contains Fare and Grosskopf's and \\\beta\_{K} \ge
\beta\_{FG}\\ is an identity.

How much larger is not an identity, and the answer depends almost
entirely on the *direction*, which neither paper discusses. From
`horserace/weak_disposability_experiment.R`, 50 replications at
\\n=60\\:

|            |          |              |          |           |
|------------|----------|--------------|----------|-----------|
| direction  | coupling | \\\mu\\ used | mean gap | max gap   |
| goods_bads | prop     | 6.6%         | 0.00091  | 0.113     |
| goods_bads | steep    | 0.7%         | 0.00017  | 0.107     |
| bads       | prop     | 16.6%        | 0.00435  | 0.203     |
| bads       | flat     | **30.0%**    | 0.01347  | **0.393** |
| all        | flat     | 2.1%         | 0.00039  | 0.097     |

On the standard direction the second vector is used for a few per cent
of DMUs and the mean gap is a thousandth — but the largest gap is 0.1
even there, so the choice bites a few units hard rather than everyone a
little. It matters most when the direction asks for bads to be cut and
nothing else, which is exactly when scaling the activity back is the
attractive move and \\\mu\\ is what permits it.

What it does not much change is *who* is on the frontier: the efficient
set differs between the formulations for 0.2% to 0.7% of DMUs. The
formulation is a question about the size of measured inefficiency far
more than about its classification.

Kuosmanen's is the default because it is the one satisfying minimal
extrapolation. Fare and Grosskopf's is kept for reproducing published
results, the same reason
[`dea_mult`](https://davidhbernstein.github.io/DEA/reference/dea_mult.md)
keeps the 1982 model. Under `"crs"` there is no convexity row, \\\mu\\
only adds slack that free disposal already allows, and the two are the
same program — `technology` is then ignored and says so.

## Does weak disposability change the answer

If it did not, the honest thing would be to say so and point at the
one-liner in
[`dea_undesirable`](https://davidhbernstein.github.io/DEA/reference/dea_undesirable.md).
Against the same direction and the same data, with the bad treated as a
freely disposable input instead:

|          |           |             |            |                  |
|----------|-----------|-------------|------------|------------------|
| coupling | mean weak | mean strong | difference | rank correlation |
| prop     | 0.0508    | 0.0519      | -0.0011    | 0.955            |
| steep    | 0.0663    | 0.0697      | -0.0034    | 0.951            |
| flat     | 0.0866    | 0.0950      | -0.0084    | 0.917            |

Weak disposability gives the smaller \\\beta\\ — it is the smaller
technology, so less improvement is available — by between 2% and 10% of
the level, and the rankings agree at 0.92 to 0.96 rather than exactly.

The gap is largest where the good-bad coupling is *weakest*, which is
the opposite of the natural guess. When bads move almost independently
of output, the free-disposal model finds plenty of apparently costless
abatement — peers with similar output and much lower emissions — and
weak disposability forbids exactly that. When bads are tightly tied to
output there is little free abatement to find and the two models nearly
agree.

## References

Chung, Y. H., Fare, R. and Grosskopf, S. (1997). Productivity and
undesirable outputs: a directional distance function approach. *Journal
of Environmental Management* 51, 229–240.

Fare, R., Grosskopf, S., Lovell, C. A. K. and Pasurka, C. (1989).
Multilateral productivity comparisons when some outputs are undesirable.
*Review of Economics and Statistics* 71, 90–98.

Kuosmanen, T. (2005). Weak disposability in nonparametric production
analysis with undesirable outputs. *American Journal of Agricultural
Economics* 87, 1077–1082.

## See also

[`dea_undesirable`](https://davidhbernstein.github.io/DEA/reference/dea_undesirable.md)
for the two cheaper routes,
[`dea_ddf`](https://davidhbernstein.github.io/DEA/reference/dea_ddf.md)
for the directional model on an ordinary technology.

## Examples

``` r
set.seed(7)
n <- 50
x <- matrix(runif(n * 2, 5, 20), n, 2,
            dimnames = list(NULL, c("capital", "energy")))
product <- matrix((x[, 1] * x[, 2])^0.4 * exp(-abs(rnorm(n, 0, 0.2))), n, 1,
                  dimnames = list(NULL, "product"))
## Null-joint by construction: emissions rise with output, so nobody is clean.
co2 <- matrix(product[, 1]^1.1 * exp(rnorm(n, 0, 0.15)), n, 1,
              dimnames = list(NULL, "CO2"))

w <- dea_weak(x, product, co2)
w
#> --- Weak disposability of undesirable outputs ---
#> technology:  VRS, kuosmanen formulation
#> DMUs: 50   inputs: 2   good outputs: 1   bad outputs: 1   (0.004 sec)
#> bad output(s): CO2
#> 
#> beta: the proportion by which good output could rise and bad output
#> fall together; 0 is on the frontier and larger is worse
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.0000  0.0000  0.0051  0.0456  0.0957  0.1679 
#> 
#> on the frontier (beta = 0): 25 of 50
#> null-jointness: holds -- no DMU produces goods without bads

## The bad-output row is an equality, which is the whole model.
peer <- as.numeric(w$lambda %*% co2)
max(abs(peer - (co2[, 1] - w$eff * co2[, 1])))
#> [1] 8.224887e-11
```
