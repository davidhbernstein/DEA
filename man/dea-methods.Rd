\name{dea-methods}
\alias{efficiency}
\alias{efficiency.dea}
\alias{peers}
\alias{peers.dea}
\alias{slacks}
\alias{slacks.dea}
\alias{multipliers}
\alias{multipliers.dea}
\alias{multipliers.dea_cross}
\alias{print.dea}
\alias{summary.dea}
\alias{plot.dea}
\alias{fitted.dea}
\alias{nobs.dea}
\title{Methods for objects of class "dea"}
\description{
Extractors and display methods shared by \code{\link{dea}},
\code{\link{dea_sbm}} and \code{\link{dea_ddf}}, which all return the same
class.
}
\usage{
efficiency(object, \dots)
\method{efficiency}{dea}(object, type = c("natural", "score"), \dots)

peers(object, \dots)
\method{peers}{dea}(object, threshold = 1e-08, count = FALSE, \dots)

slacks(object, \dots)
\method{slacks}{dea}(object, \dots)

multipliers(object, \dots)
\method{multipliers}{dea}(object, \dots)
\method{multipliers}{dea_cross}(object, \dots)

\method{print}{dea}(x, \dots)
\method{summary}{dea}(object, \dots)
\method{plot}{dea}(x, ngrid = 400, \dots)
\method{fitted}{dea}(object, \dots)
\method{nobs}{dea}(object, \dots)
}
\arguments{
\item{object, x}{An object of class \code{"dea"}, or -- for
\code{multipliers()} -- one of class \code{"dea_cross"}.}
\item{type}{\code{"natural"} returns the model's own measure --- \eqn{\theta},
\eqn{\phi}, \eqn{\rho} or \eqn{\beta}. \code{"score"} maps all of them onto
\eqn{(0, 1]} with 1 meaning efficient, which is what a table comparing models
needs. Two kinds of score go past 1 on that scale, because a DMU can do better
than the frontier it is measured against: super-efficiency
(\code{dea(super = TRUE)}), and the partial frontiers of
\code{\link{dea_orderm}} and \code{\link{dea_orderalpha}}, where
\code{efficiency()} takes the same \code{type} argument.}
\item{threshold}{Intensity weights at or below this are not reported as peers.
At the default, or any value below it, every weight the fit kept is a peer: a
fit zeroes weights below \code{1e-8} unless the peer is so much larger than
the DMU that even that weight supplies at least a millionth of the DMU's value
in some input or output.}
\item{count}{For \code{peers()}: if \code{TRUE}, return one row per reference
DMU with the number of \emph{other} DMUs whose reference set contains it, rather
than the long table of peers.}
\item{ngrid}{Number of grid points used to trace the frontier in
\code{plot()}.}
\item{\dots}{Passed to the underlying plot, or ignored.}
}
\value{
\code{efficiency} and \code{nobs} return numeric vectors; \code{peers} returns
a data frame with columns \code{dmu}, \code{peer} and \code{lambda}, or with
\code{count = TRUE} one with columns \code{peer}, \code{referenced_by} and
\code{share} (\code{referenced_by} over the number of DMUs), most-referenced
first. The \code{dmu} and \code{peer} columns hold the DMUs' names when the
data had row names, and their row numbers (integers) when it did not, so
\code{data$id[peers(fit)$peer]} indexes the right rows either way;
\code{slacks} and \code{fitted} return matrices with one row per DMU.
\code{print} and \code{summary} return their argument invisibly.
\code{plot()} returns the traced frontier invisibly when there is one input and
one output, and otherwise the plotted scores, with the drawn density (and
its bandwidth \code{bw}) as attribute \code{"density"}.
}
\details{
\code{efficiency(object, "score")} deliberately \emph{fails} for a directional
fit whose direction is neither purely input nor purely output. \eqn{\beta} is
an additive distance measured in units of \eqn{g} and there is no ratio it
corresponds to; a formula such as \eqn{(1-\beta)/(1+\beta)} would produce a
number that looks comparable to a Farrell score and is not. For the same
reason it fails for a \code{\link{dea_weak}} fit, whose \eqn{\beta} is a
directional distance on goods and bads. It also fails for a
\code{\link{dea_congestion}} fit, whose \code{eff} is a congestion ratio: the
efficiency scores it compares are \code{1 / fit$phi_strong} and
\code{1 / fit$phi_weak}.

\code{fitted()} returns the frontier projection: where each DMU would sit if it
were efficient. For a radial fit with slacks that is the radial projection with
the remaining slack removed, so the result is a Pareto-Koopmans point. For a
\code{\link{dea_nd}} fit only the discretionary variables are scaled, and the
fixed ones move by their slack alone. For a \code{\link{dea_weak}} fit it is
the point along the direction, with a column for each bad output; for a
\code{\link{dea_undesirable}} fit by translation the bad output is reported
in the caller's units rather than translated.

\code{plot()} draws the estimated frontier when there is one input and one
output, and the distribution of scores otherwise: a histogram with a kernel
density \emph{reflected at the frontier}. Scores have a hard boundary there and
usually an atom on it, so an ordinary \code{density()} leaks probability past
the boundary and is biased down exactly where the mass is. The reflection and
the Silverman bandwidth are the ones \code{\link{dea_boot}} smooths with, so
the curve is the density that procedure resamples from. Scores on both sides
of the boundary (super-efficiency) get an ordinary density. The frontier is traced by
\emph{evaluating} the fitted technology on a grid of input levels rather than
by joining up the efficient DMUs, so the same code draws it correctly under
every returns-to-scale assumption --- including the free disposal hull's
staircase --- and puts the vertical and horizontal faces where they actually
are.

\strong{Peer sets are not unique.} These linear programs frequently have
multiple optima, so \code{peers()} reports one valid benchmark set rather than
the benchmark set. Efficiency scores are unique; the weights achieving them
generally are not.

\strong{Facet participation.} \code{peers(fit, count = TRUE)} tabulates how
often each reference DMU appears in other DMUs' reference sets, which says
which units are actually doing the enveloping. A DMU is not counted as its own
referrer: every efficient DMU is its own projection, so that would add one to
all of them and say nothing. \code{summary()} prints the top of this table.

\strong{\code{summary()} names the efficient DMUs that envelop no one.} An
efficient DMU that appears in no other DMU's reference set is efficient by
default rather than by comparison: nothing in the sample is benchmarked against
it, so nothing in the sample resembles it, and a mistyped value in it would
show up in no other DMU's score. This is the cheap half of DEA's sensitivity to
a single observation --- see \code{\link{dea_ladder}} for the other half, how
much an inefficient DMU's score rests on any one of the units that do envelop
it. Note that \dQuote{its own optimal \eqn{\lambda} is \eqn{e_o}} would be a
different and empty statement: that is true of every efficient DMU.
}
\section{The multiplier form}{
\code{multipliers()} returns one matrix, not a list: one row per DMU, and one
column per weight, named \code{v_} followed by the input's name for the weights
\eqn{v} on the inputs, \code{u_} followed by the output's name for the weights
\eqn{u} on the outputs, and \code{u0} where the technology has an intercept. So
with inputs \code{x1}, \code{x2} and outputs \code{y1}, \code{y2}, the columns
are \code{v_x1}, \code{v_x2}, \code{u_y1}, \code{u_y2}, and
\code{multipliers(fit)[, "v_x1"]} is the weight on \code{x1}. (The fit itself
also keeps them as the fields \code{fit$v}, \code{fit$u} and \code{fit$u0}.)
They are the prices that make the DMU look as good as it possibly can while
valuing no reference DMU above break-even, and they satisfy \eqn{v'x_o = 1}
(input orientation) in the caller's own units.

\strong{For an efficient DMU they are not unique.} An efficient unit generally
has a whole face of optimal weight vectors, every one giving it the same score
of 1 and giving other DMUs different ones, so what comes back is one vertex of
that face and another solver may return a different vertex. The score is
unique; the prices supporting it are not. \code{\link{dea_cross}} exists
largely to deal with the consequences.
}

\seealso{\code{\link{dea}}, \code{\link{dea_sbm}}, \code{\link{dea_ddf}}}
\examples{
sim <- dea_sim(60, p = 1, q = 1, seed = 1)
fit <- dea(sim$x, sim$y, rts = "vrs")

summary(fit)
head(efficiency(fit, "score"))
head(peers(fit))
head(peers(fit, count = TRUE))
head(slacks(fit))
head(fitted(fit))

plot(fit)
}
