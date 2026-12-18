\name{dea_hyperbolic}
\alias{dea_hyperbolic}
\title{The hyperbolic graph measure of technical efficiency}
\description{
The hyperbolic graph measure of Fare, Grosskopf and Lovell (1985): the factor
by which every input can be contracted while every output is expanded by its
reciprocal. It is what Benchmarking calls \code{ORIENTATION = "graph"}.
Constant returns to scale only.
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
\item{rts}{Returns to scale. Only \code{"crs"} is computed; the others are
refused with a message, because there the measure is a nonlinear program (see
Details). Kept as an argument so that a call naming another technology is told
why rather than given a constant-returns answer.}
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
\item{theta}{The constant-returns input-oriented radial score that \eqn{\delta}
is the square root of.}
\item{lambda, slack_x, slack_y, sum_lambda}{At the hyperbolic projection
\eqn{(\delta x, y / \delta)}: the radial solution divided by \eqn{\delta}.}
\item{efficient, status}{Those of the radial fit, which are the same thing
(see Details).}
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

\strong{Under any other technology it is not a linear program}, because
\eqn{y / \delta} enters the output constraints. It can be solved by bisection on
\eqn{\delta}, each step a feasibility problem (Benchmarking does this), or
approximated by the linearisation of Fare, Grosskopf and Zaim (2002), which
replaces \eqn{y / \delta} by its first-order expansion \eqn{y (2 - \delta)}
around \eqn{\delta = 1}. Since \eqn{2 - \delta \le 1 / \delta}, the
approximation loosens the output constraints and reports a smaller
\eqn{\delta} than the exact one, by more the further a DMU is from the
frontier. This package offers neither yet, and refuses rather than returning a
constant-returns answer under another name.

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
}
