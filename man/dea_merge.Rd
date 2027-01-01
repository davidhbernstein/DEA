\name{dea_merge}
\alias{dea_merge}
\alias{print.dea_merge}
\alias{plot.dea_merge}
\title{Potential gains from mergers}
\description{
Scores hypothetical mergers against the existing technology and splits the
potential gain into learning, harmony and size effects, after Bogetoft and Wang
(2005). A merged unit uses the sum of its partners' inputs to produce the sum of
their outputs, and is scored against the original reference set.
}
\usage{
dea_merge(x, y, groups, data = NULL,
          rts = c("vrs", "crs", "nirs", "ndrs"),
          orientation = c("in", "out"), scaling = TRUE,
          xref = NULL, yref = NULL, dataref = NULL, \dots)

\method{print}{dea_merge}(x, digits = 4, \dots)

\method{plot}{dea_merge}(x, \dots)
}
\arguments{
\item{x, y, data}{Inputs and outputs of the DMUs that may merge, in any of the
forms accepted by \code{\link{dea}}. For \code{print} and \code{plot}, an
object of class \code{"dea_merge"}.}
\item{groups}{A list with one element per merger, each giving the DMUs that
merge, by position or by name: \code{list(c(1, 2), c("C", "D"))}. Mergers may
share DMUs, since they are alternatives rather than one plan. Names on the list
label the mergers; otherwise the members are joined by \code{"+"}. A merger of
one DMU is allowed and decomposes into that DMU's own score.}
\item{rts}{Returns to scale, as in \code{\link{dea}}. \code{"fdh"} is not
offered: the harmony effect averages the partners, which is a convexity
argument.}
\item{orientation}{\code{"in"} or \code{"out"}, as in \code{\link{dea}}.}
\item{scaling, xref, yref, dataref}{As in \code{\link{dea}}. With an external
reference set, both the partners and the merged units are scored against it;
it may have a different number of DMUs.}
\item{digits}{Rounding for \code{print}.}
\item{\dots}{Ignored by \code{print}; passed to \code{\link[graphics]{barplot}}
by \code{plot}; refused by \code{dea_merge}.}
}
\value{
An object of class \code{"dea_merge"}:
\item{table}{A data frame with one row per merger: \code{merger},
\code{members}, \code{eff}, \code{estar}, \code{learning}, \code{harmony} and
\code{size}.}
\item{eff, estar, learning, harmony, size}{The same columns as named vectors.}
\item{individual}{Each DMU's own score against the reference set.}
\item{groups}{The mergers-by-DMUs 0/1 matrix.}
\item{merged_x, merged_y}{The merged units' inputs and outputs.}
\item{status}{lpSolve status of the merged, projected and harmony programs,
one row per merger.}
}
\details{
For a merger of DMUs in a group \eqn{G},
\deqn{E = \mathrm{score}\Big(\sum_{j\in G} x_j,\ \sum_{j\in G} y_j\Big)}{E = score(sum of x_j, sum of y_j)}
with \code{\link{dea}}'s radial score against the reference set. In input
orientation \eqn{E < 1} means the merged unit could produce its outputs with
the share \eqn{E} of its inputs; in output orientation, where scores are
\eqn{\phi \ge 1}, \eqn{E > 1} means it could expand its outputs by that factor.
Either is a potential gain: the technology says such a unit is possible, not
that the merger delivers it. A score on the other side of 1 places the merged
unit beyond the frontier: by this measure the partners do better apart, and
the decomposition shows which effect says so.

Part of \eqn{E} is only the partners' own inefficiency, which they could remove
without merging. Projecting each partner onto the frontier first (\eqn{e_j x_j}
in input orientation, \eqn{e_j y_j} in output orientation) and summing gives
\deqn{E^* = \mathrm{score}(\textrm{summed projections}), \qquad
      \textrm{learning} = E / E^*,}{E* = score(summed projections),  learning = E / E*,}
\deqn{\textrm{harmony} = \mathrm{score}(\textrm{summed projections} / |G|),
      \qquad \textrm{size} = E^* / \textrm{harmony},}{harmony = score(summed projections / |G|),  size = E* / harmony,}
so that \eqn{E = \textrm{learning} \times \textrm{harmony} \times
\textrm{size}}{E = learning x harmony x size} exactly. Harmony is the gain from
combining the partners' input-output mixes at their average size, and size is
what remains, the effect of operating at the merged scale. Under constant
returns a score does not change when a point is scaled, so size is 1
identically.

\strong{A merged unit can lie outside the technology.} Under \code{"vrs"} or
\code{"nirs"} the frontier stops at the largest reference DMUs, and a merger
adds up outputs. In input orientation a merged unit producing more of some
output than any convex combination of the reference DMUs has no feasible score:
its \code{eff}, \code{estar}, \code{learning} and \code{size} are \code{NA},
with status 2, and a warning names it. This is common. On
\code{\link{dea_sim}} data with two inputs and one output, 100 random pairs per
seed and 100 seeds, 86\% of pairs at \eqn{n = 50} and 84\% at \eqn{n = 200}
(standard errors 0.7 and 0.5 points) were infeasible under \code{"vrs"} or
\code{"nirs"} in input orientation, and none under \code{"crs"} or
\code{"ndrs"}. The script is \code{tools/merge_congestion_null.R} in the
package's development repository. Output orientation does not have this
problem for merged units, whose inputs are sums. Which technology fits a merger
question is a modelling choice, and \code{dea_merge()} does not make it.

If a partner has no score of its own, as can happen against an external
reference set, its projection is undefined and \code{dea_merge()} stops,
naming it.
}
\section{Compared with Benchmarking}{
On the data in the tests, \code{eff}, \code{estar} and \code{harmony} agree with
\code{Benchmarking::dea.merge} to about \eqn{10^{-12}} under \code{"crs"},
\code{"vrs"} and \code{"ndrs"} (Benchmarking's \code{"irs"}), in both
orientations and with a 40-DMU external reference set. Where this function
reports \code{NA} for a merged unit outside the technology, \code{dea.merge}
returns \code{Inf} for the score and carries it into \code{learning}
(\code{NaN}) and \code{size} (\code{Inf}). Where a partner has no score of its
own, \code{dea.merge} uses \code{-Inf} in the projection and returns 0 for
\code{Estar} and \code{harmony}; this function stops instead.
}
\references{
Bogetoft, P. and Wang, D. (2005). Estimating the potential gains from mergers.
\emph{Journal of Productivity Analysis} 23, 145--171.

Bogetoft, P. and Otto, L. (2011). \emph{Benchmarking with DEA, SFA, and R},
chapter 9. New York: Springer.
}
\seealso{\code{\link{dea}} for the scores used throughout.}
\examples{
## Two inputs, one output. DMUs 1 and 2 are efficient but specialised; the
## average of the two is not, so merging them has a harmony gain.
x <- cbind(labour = c(1, 4, 2, 4, 3), capital = c(4, 1, 2, 4, 6))
y <- cbind(output = rep(1, 5))
m <- suppressWarnings(dea_merge(x, y, list(c(1, 2), c(3, 4)), rts = "crs"))
m

## Under variable returns in input orientation, a merger that produces more
## than any DMU in the sample has no score.
suppressWarnings(dea_merge(x, y, list(c(1, 2)), rts = "vrs"))$table

sim <- dea_sim(80, 2, 2, seed = 3)
dea_merge(sim$x, sim$y, list(c(1, 2), c(3, 4, 5)), rts = "vrs",
          orientation = "out")
}
