\name{dea_hyperbolic}
\alias{dea_hyperbolic}
\title{The hyperbolic graph measure of technical efficiency}
\description{
The hyperbolic graph measure of Fare, Grosskopf and Lovell (1985): the factor
by which every input can be contracted while every output is expanded by its
reciprocal. It is what Benchmarking calls \code{ORIENTATION = "graph"}, under
every technology Benchmarking offers.
}
\usage{
dea_hyperbolic(x, y, data = NULL,
               rts = c("crs", "vrs", "nirs", "ndrs", "fdh"),
               slack = TRUE, peers = TRUE, scaling = TRUE,
               xref = NULL, yref = NULL, dataref = NULL, ...)
}
\arguments{
\item{x, y, data}{Inputs and outputs, in any of the forms accepted by
\code{\link{dea}}.}
\item{rts}{Returns to scale: \code{"crs"} (by the square-root identity),
\code{"vrs"}, \code{"nirs"} and \code{"ndrs"} (by bisection), or \code{"fdh"}
(by enumeration). See Details.}
\item{slack}{Compute the second-stage slacks at the hyperbolic projection.
With \code{FALSE}, \code{efficient} is \code{eff == 1}.}
\item{peers}{Keep the intensity matrix \code{lambda}.}
\item{scaling}{Rescale columns before solving, as in \code{\link{dea}}.}
\item{xref, yref, dataref}{An external reference set, as in
\code{\link{dea}}. It may have a different number of DMUs from \code{x}.}
\item{\dots}{Not used. An argument from another DEA package is refused with the
spelling to use here.}
}
\value{
An object of class \code{c("dea_hyperbolic", "dea")} with
\code{model = "hyperbolic"} and \code{orientation = "graph"}, so that
\code{print}, \code{summary}, \code{\link{efficiency}}, \code{\link{peers}},
\code{\link{slacks}}, \code{fitted} and \code{plot} work as for
\code{\link{dea}}. The fields are those of \code{dea()}, with:
\item{eff}{\eqn{\delta}, in \eqn{(0, 1]} when the reference set contains the
DMU; 1 is on the frontier and smaller is worse. Against an external reference
set a DMU outside that technology scores above 1.}
\item{theta}{Under \code{rts = "crs"}, the input-oriented radial score that
\eqn{\delta} is the square root of; \code{NULL} under the other technologies,
where no such identity holds.}
\item{lambda, slack_x, slack_y, sum_lambda}{At the hyperbolic projection
\eqn{(\delta x, y / \delta)}. Under \code{"crs"}, the radial solution divided
by \eqn{\delta}; under the others, the intensities that leave the largest total
slack there, the second stage of \code{\link{dea}} at that point.}
\item{efficient}{\eqn{\delta = 1} and no slack at the projection. It is the
Pareto-efficient set, the same as \code{dea()}'s under the same \code{rts} (see
Details).}
\item{status}{0 when solved. Under the bisection, 2 for a DMU that no
\eqn{\delta} puts in the technology (it makes an output no reference DMU
without its zero inputs makes), with \code{eff} \code{NA}; other codes are
lpSolve's, for a program that failed after every retry.}
}
\details{
For a DMU \eqn{(x, y)} and technology \eqn{T},
\deqn{\delta(x, y) = \min \{ \delta > 0 : (\delta x, y / \delta) \in T \}.}
Inputs and outputs move together, by the same proportion in opposite
directions, which is what a radial measure cannot do and a directional
distance does additively (\code{\link{dea_ddf}} with
\code{direction = "both"}).

\strong{Under constant returns it is the square root of the input-oriented
score.} \eqn{T} is a cone, so \eqn{(\delta x, y / \delta) \in T} exactly when
\eqn{(\delta^2 x, y) \in T}, and the least such \eqn{\delta^2} is the
input-oriented score \eqn{\theta}: \eqn{\delta = \sqrt{\theta}}. The same
rescaling carries the rest of the solution over: an intensity vector
\eqn{\lambda} attaining \eqn{\theta} gives \eqn{\lambda / \delta} attaining
\eqn{\delta}, and the slacks at the projection are the radial slacks divided by
\eqn{\delta}. So the efficient DMUs, the peers and the status codes are exactly
those of \code{dea(x, y, rts = "crs", orientation = "in")}, and that is how it
is computed: no new program is solved.

\strong{Under \code{"vrs"}, \code{"nirs"} and \code{"ndrs"} it is not a
linear program}, because \eqn{y / \delta} enters the output constraints. It is
solved by bisection on \eqn{\delta}, as Benchmarking does. Feasibility is
monotone -- if \eqn{(\delta x, y / \delta)} is in \eqn{T}, so is the point for
any larger \eqn{\delta}, by free disposability -- so the feasible
\eqn{\delta} form a half-line and bisection closes on its end. Each step asks
whether \eqn{(\delta x, y / \delta)} is in \eqn{T} through the
input-oriented radial program at that point (in \eqn{T} exactly when its score
is at most 1), because an optimum is accurate to rounding where a feasibility
verdict is only as sharp as the solver's tolerance. The bracket starts from
\eqn{\sqrt{\theta_{crs}}}, which bounds \eqn{\delta} from below because
every technology here lies inside the cone, and stops at a relative width of
\eqn{10^{-10}}, about 33 steps; the reported \eqn{\delta} is the feasible end.
Which DMUs score exactly 1 is not left to the bisection: \eqn{\delta = 1}
exactly when the DMU is on the weak frontier in either direction, input score
1 or output score 1, and that is read from \code{dea()}'s radial scores.

The alternative, the linearisation of Fare, Grosskopf and Zaim (2002), replaces
\eqn{y / \delta} by its first-order expansion \eqn{y (2 - \delta)} around
\eqn{\delta = 1}. Since \eqn{2 - \delta \le 1 / \delta}, it loosens the
output constraints and reports a smaller \eqn{\delta} than the exact one, by
more the further a DMU is from the frontier, so it is not used.

\strong{Under \code{"fdh"} it is computed by enumeration}, as \code{dea()}
computes FDH: \eqn{(\delta x, y / \delta)} is in the free disposal hull when
one reference DMU \eqn{j} has \eqn{x_j \le \delta x} and
\eqn{y_j \ge y / \delta}, so \eqn{\delta = \min_j \max(\max_i x_{ij} / x_i,
\max_r y_r / y_{rj})}. That is exact.

\strong{Benchmarking reports this measure floored at 0.1.} Its bisection
starts there, so a true \eqn{\delta} below 0.1 comes back as 0.1; this
function has no floor.
Under \code{"fdh"} with ties in the data, Benchmarking 0.33 can also report a
score above the free disposal hull's own minimum: on integer data in the tests
it gives 1 for a DMU whose \eqn{\delta} is 3/4. This function enumerates the
reference DMUs, as above, and agrees with that minimum.

\strong{Conventions.} \eqn{\delta} is on the input side's scale: the projection
uses \eqn{\delta} times the inputs and \eqn{1/\delta} times the outputs.
Benchmarking reports the same number. Some texts report \eqn{1/\delta \ge 1}
instead.
}
\references{
Fare, R., Grosskopf, S. and Lovell, C. A. K. (1985). \emph{The Measurement of
Efficiency of Production}. Kluwer-Nijhoff, Boston.

Fare, R., Grosskopf, S. and Zaim, O. (2002). Hyperbolic efficiency and return
to the dollar. \emph{European Journal of Operational Research} 136, 671--679.
}
\seealso{\code{\link{dea}}, \code{\link{dea_ddf}}, \code{\link{efficiency}}}
\examples{
sim <- dea_sim(60, p = 2, q = 1, seed = 1)

fit <- dea_hyperbolic(sim$x, sim$y)
fit

## The identity that defines it under constant returns.
radial <- dea(sim$x, sim$y, rts = "crs", orientation = "in")
max(abs(fit$eff - sqrt(radial$eff)))

## The projection contracts inputs and expands outputs by the same factor.
head(cbind(delta = fit$eff, fitted(fit)), 3)

## Variable returns, by bisection: never below the constant-returns score,
## and the same efficient set as dea().
vfit <- dea_hyperbolic(sim$x, sim$y, rts = "vrs")
summary(vfit$eff - fit$eff)
identical(vfit$efficient, dea(sim$x, sim$y, rts = "vrs")$efficient)
}
