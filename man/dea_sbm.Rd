\name{dea_sbm}
\alias{dea_sbm}
\title{Slacks-based measure of efficiency}
\description{
Tone's (2001) slacks-based measure: a non-radial efficiency score that is 1 if
and only if the DMU is Pareto-Koopmans efficient, units invariant, and monotone
in every input and output slack.
}
\usage{
dea_sbm(x, y, data = NULL,
        rts = c("vrs", "crs", "nirs", "ndrs"),
        orientation = c("none", "in", "out"),
        peers = TRUE, scaling = TRUE,
        xref = NULL, yref = NULL, dataref = NULL,
        super = FALSE, \dots)
}
\arguments{
\item{x, y, data}{Inputs and outputs, in any of the forms accepted by
\code{\link{dea}}. Every value must be strictly positive: the measure divides
each slack by the DMU's own level.}
\item{rts}{Returns to scale, as in \code{\link{dea}}. There is no \code{"fdh"}
option -- the measure is defined on a convex technology.}
\item{orientation}{\code{"none"} (the default) scores input and output slack
together, as a ratio; \code{"in"} scores input slack only and \code{"out"}
output slack only. All three return a score in \eqn{(0, 1]}.}
\item{peers, scaling, xref, yref, dataref}{As in \code{\link{dea}}.}
\item{super}{If \code{TRUE}, each efficient DMU is scored by Tone's (2002)
slacks-based super-efficiency instead of 1; see the section below. Not
available with an external reference set, as for \code{\link{dea}}.}
\item{\dots}{Not used. Present only so that arguments written for another DEA package -- \code{RTS}, \code{ORIENTATION}, \code{SLACK}, \code{DUAL}, \code{DIRECT}, \code{XREF} from \pkg{Benchmarking}, \code{model} from \pkg{rDEA}, \code{maxslack} or \code{dmu_ref} from \pkg{deaR} -- stop with an error that gives this package's spelling, rather than R's bare \dQuote{unused argument}.}
}
\value{
An object of class \code{"dea"}, with the same components as
\code{\link{dea}}'s return value; \code{eff} holds \eqn{\rho} and
\code{model} is \code{"sbm"}. Slacks are always computed. \code{efficient}
is Pareto-Koopmans efficiency: the same thing as \code{eff == 1} for the
non-oriented measure, and stricter for an oriented one, which can score 1
while slack remains on the side it does not measure. For an oriented fit the
DMUs scoring 1 are checked against the non-oriented measure, and only the
slacks on the measured side are reported. With \code{super = TRUE},
\code{super_status} holds the lpSolve status of each efficient DMU's
super-efficiency program (\code{NA} for the others), and \code{efficient}
still refers to the ordinary measure.
}
\details{
The non-oriented measure is
\deqn{\rho = \frac{1 - (1/p)\sum_i s_i^-/x_{io}}{1 + (1/q)\sum_r s_r^+/y_{ro}}}
minimized over the technology. It answers a different question from the radial
score: not \dQuote{by what common factor can every input be cut} but
\dQuote{what fraction of each input is being wasted}. The two coincide only
when no slack remains at the radial projection, and \eqn{\rho \le \theta}
always.

\strong{The fractional program is solved exactly.} A ratio of linear forms is
not a linear program, and the Charnes-Cooper change of variable used here --
introduce \eqn{t > 0}, substitute \eqn{\Lambda = t\lambda} and \eqn{S = ts},
and normalize the denominator to 1 -- turns it into one without approximation.

\strong{The oriented measures are one-sided by construction.} \eqn{\rho_I} sees
only input waste and \eqn{\rho_O} only forgone output, so a DMU can score 1 on
one of them while carrying slack on the other side. Use \code{"none"} unless
the orientation is a substantive assumption about what the DMU controls.

\strong{An external reference set can make the program infeasible.} The
balance constraints are equalities with non-negative slacks, so they require
some convex combination of the reference DMUs to weakly dominate the evaluated
point in every input \emph{and} every output. A DMU scored against its own
sample dominates itself, so this is free; a point scored against someone
else's frontier may lie outside the estimated technology, and then there is no
solution. \code{dea_sbm()} reports \code{NA} and warns, naming the cause.
\code{\link{dea}} has no such problem --- its radial score simply falls below
1 for a point outside the technology --- so use it when scoring out of sample.

\strong{Zeros.} Because every slack is divided by the DMU's own level, a zero
input or output has no defined contribution. \code{dea_sbm()} stops rather than
substituting a small number, which would make the score depend on the number
chosen. Use \code{\link{dea}}, whose radial score tolerates zeros, or
\code{\link{dea_ddf}}, whose additive measure never divides by the data.
}
\section{The Russell measure}{
The oriented Russell measure of Fare and Lovell (1978) is the oriented SBM, so
it needs no function of its own. The input measure cuts each input by its own
factor \eqn{\theta_i \le 1} and averages them,
\eqn{\min\, (1/p)\sum_i \theta_i}{min (1/p) sum_i theta_i} subject to
\eqn{\sum_j \lambda_j x_{ij} \le \theta_i x_{io}} and
\eqn{\sum_j \lambda_j y_{rj} \ge y_{ro}}. Writing
\eqn{\theta_i = 1 - s_i^-/x_{io}} turns this into the input-oriented SBM
program, so
\deqn{\mathrm{Russell}_I = \rho_I, \qquad \mathrm{Russell}_O = 1/\rho_O,}{Russell_I = rho_I,   Russell_O = 1 / rho_O,}
where the output measure
\eqn{\max\, (1/q)\sum_r \phi_r}{max (1/q) sum_r phi_r}, with
\eqn{\phi_r = 1 + s_r^+/y_{ro} \ge 1}, is reported on the scale of
\code{\link{dea}}'s output score rather than SBM's \eqn{(0, 1]}. Both identities
are pinned in the tests to \code{npsf::tenonradial} and
\code{deaR::model_nonradial}, which agree with \code{dea_sbm()} to
\eqn{10^{-11}}. With a single input (output) the input (output) measure is also
the radial score.

The factors themselves come from the slacks:
\code{1 - slacks(fit)[, "sx_x1"] / x[, 1]} is \eqn{\theta_1} at one optimum. They
need not be unique, so other software can report different factors with the
same average.

Two further points. \pkg{npsf} accepts a zero input (its help speaks of
reducing each positive input), while \code{dea_sbm()} refuses zeros, for the
reason under Zeros above. And the non-oriented, or graph, Russell measure is a
nonlinear program that \code{dea_sbm()} does not solve; its linear version, the enhanced Russell measure of Pastor,
Ruiz and Sirvent (1999), is the non-oriented SBM computed with
\code{orientation = "none"}.
}
\section{Super-efficiency}{
With \code{super = TRUE} an efficient DMU \eqn{o} is removed from the reference
set and scored by how far it would have to move -- inputs up, outputs down -- to
enter the technology of the others (Tone 2002):
\deqn{\delta = \min \frac{(1/p)\sum_i \bar x_i / x_{io}}{(1/q)\sum_r \bar y_r / y_{ro}}}{delta = min [(1/p) sum xbar_i / x_io] / [(1/q) sum ybar_r / y_ro]}
over points \eqn{(\bar x, \bar y)}{(xbar, ybar)} with
\eqn{\bar x \ge x_o}{xbar >= x_o} and \eqn{0 \le \bar y \le y_o}{0 <= ybar <= y_o}
that a combination of the other DMUs reaches, under the same returns to scale.
\eqn{\delta \ge 1}{delta >= 1}, and larger means the DMU stands further beyond
the others. \code{orientation = "in"} holds \eqn{\bar y = y_o}{ybar = y_o} and
scores only the numerator; \code{"out"} holds \eqn{\bar x = x_o}{xbar = x_o}, and
\eqn{\delta}{delta} is the reciprocal of the largest denominator. The program is
linearised exactly, as the ordinary non-oriented measure is.

Inefficient DMUs keep their ordinary score, as with \code{dea(super = TRUE)}, so
\code{eff} ranks every DMU on one scale. The non-oriented program always has a
solution; an oriented one under a technology other than \code{"crs"} may not,
when no combination of the others can be reached by moving one side only. Such
a DMU's score is \code{NA} with a warning.

On Tone's six power plants, and on simulated data in every orientation under
\code{"crs"} and \code{"vrs"}, the scores agree with
\code{deaR::model_sbmsupereff} to \eqn{10^{-10}}, with the same DMUs left
without a score.
}
\references{
Fare, R. and Lovell, C. A. K. (1978). Measuring the technical efficiency of
production. \emph{Journal of Economic Theory} 19, 150--162.

Pastor, J. T., Ruiz, J. L. and Sirvent, I. (1999). An enhanced DEA Russell
graph efficiency measure. \emph{European Journal of Operational Research} 115,
596--607.

Tone, K. (2001). A slacks-based measure of efficiency in data envelopment
analysis. \emph{European Journal of Operational Research} 130, 498--509.

Tone, K. (2002). A slacks-based measure of super-efficiency in data
envelopment analysis. \emph{European Journal of Operational Research} 143,
32--41.
}
\seealso{\code{\link{dea}}, \code{\link{dea_ddf}}}
\examples{
sim <- dea_sim(60, p = 2, q = 1, seed = 1)

rho <- dea_sbm(sim$x, sim$y, rts = "vrs")
rho

## rho <= theta, with equality exactly where the radial projection leaves no
## slack behind.
th <- dea(sim$x, sim$y, rts = "vrs", orientation = "in")
all(rho$eff <= th$eff + 1e-8)
identical(rho$eff == 1, unname(th$efficient))
}
