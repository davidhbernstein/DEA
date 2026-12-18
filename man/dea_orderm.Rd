\name{dea_orderm}
\alias{dea_orderm}
\alias{dea_orderalpha}
\alias{print.dea_partial}
\alias{summary.dea_partial}
\alias{plot.dea_partial}
\alias{efficiency.dea_partial}
\alias{nobs.dea_partial}
\title{Order-m and order-alpha partial frontiers}
\description{
Efficiency against a frontier that a single extreme unit cannot drag. The
order-\eqn{m} score compares a DMU with the \emph{expected} best of \eqn{m}
units drawn from those that produce at least as much (input orientation) or use
no more (output orientation); the order-\eqn{\alpha} score compares it with the
\eqn{\alpha}-quantile of the same comparison. Both tend to the free disposal
hull score as \eqn{m} grows or \eqn{\alpha} goes to 1, and both converge at
\eqn{\sqrt{n}}{root-n}, unlike DEA and FDH.
}
\usage{
dea_orderm(x, y, data = NULL, m = 25, orientation = c("in", "out"),
           xref = NULL, yref = NULL, dataref = NULL)

dea_orderalpha(x, y, data = NULL, alpha = 0.95, orientation = c("in", "out"),
               xref = NULL, yref = NULL, dataref = NULL)
}
\arguments{
\item{x, y, data}{Inputs and outputs, in any of the forms \code{\link{dea}}
accepts.}
\item{m}{The number of comparable units drawn: a whole number, at least 1.
\code{m = 1} compares with the average comparable unit; large \code{m}
approaches the full FDH frontier.}
\item{alpha}{A number in \eqn{(0, 1]}. \code{alpha = 1} is the FDH frontier;
smaller values let a share \eqn{1 - \alpha} of comparable units lie beyond
it.}
\item{orientation}{\code{"in"} (the default) or \code{"out"}.}
\item{xref, yref, dataref}{An external reference set, as in
\code{\link{dea}}.}
}
\value{
An object of class \code{"dea_partial"} with components \code{eff} (the
partial-frontier score), \code{fdh} (the full FDH score it tends to),
\code{n_comparable} (how many reference units each DMU was compared with),
\code{status} (0, or 2 where no unit was comparable, which only an external
reference set can produce), \code{m} or \code{alpha}, and the data.
\code{print()} counts the units beyond the partial frontier, \code{summary()}
adds a table by DMU, and \code{plot()} draws the partial score against the FDH
score.
\code{efficiency(fit, type = "score")} returns \code{eff} for an input-oriented
fit and \code{1 / eff} for an output-oriented one, so that larger is better in
both, with 1 on the partial frontier; \code{type = "natural"}, the default,
returns \code{eff} as it is. Unlike a radial score, the score can exceed 1:
a unit beyond the partial frontier does better than the benchmark it is held
to.
}
\details{
\strong{Scores cross 1, by design.} A DMU can do better than the expected best
of \eqn{m} comparable units, so input-oriented \eqn{\theta_m > 1} (output
\eqn{\lambda_m < 1}) is a normal result: the unit lies beyond the partial
frontier. A few units far beyond it are the candidates for outliers, which is
one of the two main uses of these estimators; the other is a score the rest of
the sample can trust not to have been set by one observation. With one gross
outlier added to a 150-unit simulated sample, the other units' FDH scores moved
by 0.68 on average, their order-\eqn{m} (\eqn{m = 25}) scores by 0.22, and
their order-\eqn{\alpha} (\eqn{\alpha = 0.95}) scores by 0.018.

\strong{Choosing \eqn{m} or \eqn{\alpha}.} No rule fixes either. The usual
advice is to look at the share of units beyond the frontier as the parameter
varies and pick a value past which it stops falling quickly. That share depends
heavily on the dimension: a unit's comparable set shrinks fast as inputs and
outputs are added, and with only a few comparable units the expected best of
\eqn{m} is easy to beat. In a 150-unit sample with two inputs and two outputs,
\eqn{m = 25} left more than half the units beyond the frontier.

\strong{Exact, not simulated.} The usual implementation approximates the
expectation with Monte Carlo draws. Over the empirical distribution it has a
closed form: with the \eqn{k} comparable units' ratios sorted,
\eqn{r_{(1)} \le \dots \le r_{(k)}},
\deqn{\theta_m = \sum_{l=1}^{k} r_{(l)} \left[ \left(\frac{k-l+1}{k}\right)^m - \left(\frac{k-l}{k}\right)^m \right],}{theta_m = sum_l r_(l) [((k-l+1)/k)^m - ((k-l)/k)^m],}
and symmetrically for the maximum under output orientation. The estimand is
the same; there is no simulation noise and no number of draws to choose. The
order-\eqn{\alpha} score is \eqn{\inf\{\theta : F(\theta) > 1 - \alpha\}} on
the empirical distribution of the same ratios (output: the corresponding
supremum of the survivor function).

\strong{Free disposal only.} The order-\eqn{m} frontier is not convex. Convex
variants exist in the literature but are a different estimator without this
closed form. The ratios are computed exactly as \code{dea(rts = "fdh")}
computes them, so the limits are that function's scores exactly, zero inputs
included.

\strong{The DMU is in its own comparison set.} Each unit is compared with every
unit that produces at least as much, itself included, so a self-referenced fit
always has at least one comparable unit.
}
\references{
Cazals, C., Florens, J.-P. and Simar, L. (2002). Nonparametric frontier
estimation: a robust approach. \emph{Journal of Econometrics} 106, 1--25.

Aragon, Y., Daouia, A. and Thomas-Agnan, C. (2005). Nonparametric frontier
estimation: a conditional quantile-based approach. \emph{Econometric Theory}
21, 358--389.

Daouia, A. and Simar, L. (2007). Nonparametric efficiency analysis: a
multivariate conditional quantile approach. \emph{Journal of Econometrics}
140, 375--400.
}
\seealso{
\code{\link{dea}} with \code{rts = "fdh"}, the full frontier these tend to;
\code{\link{dea_ladder}} for the sensitivity of a DEA score to its peers.
}
\examples{
s <- dea_sim(100, p = 1, q = 1, seed = 1)
om <- dea_orderm(s$x, s$y, m = 25)
om
summary(dea_orderalpha(s$x, s$y, alpha = 0.95))

## The share of units beyond the frontier as m grows.
sapply(c(5, 10, 25, 50, 100), function(m)
  mean(dea_orderm(s$x, s$y, m = m)$eff > 1))
}
