\name{dea_facets}
\alias{dea_facets}
\alias{print.dea_facets}
\alias{plot.dea_facets}
\title{Extreme-efficient DMUs and efficient faces}
\description{
Classifies every DMU as extreme efficient, efficient but not extreme, weakly
efficient or inefficient (Charnes, Cooper and Thrall 1991), and lists the
maximal faces of the efficient frontier with the efficient DMUs that span each
(Tone's 2010 "maximal friends"), marking the full-dimensional ones. These are
the frontier's corners and facets, which any sensitivity analysis of the
efficient set starts from.
}
\usage{
dea_facets(x, y, data = NULL, rts = c("vrs", "crs", "nirs", "ndrs"),
           orientation = c("in", "out"), max_sets = 1e5, \dots)

\method{print}{dea_facets}(x, \dots)

\method{plot}{dea_facets}(x, \dots)
}
\arguments{
\item{x, y, data}{Inputs and outputs, in any of the forms accepted by
\code{\link{dea}}. For \code{print} and \code{plot}, an object of
class \code{"dea_facets"}.}
\item{rts}{Returns to scale, as in \code{\link{dea}}.}
\item{orientation}{The radial orientation used only to tell weakly efficient
DMUs (radial score 1 with slack left) from inefficient ones. The other classes
and the faces do not depend on it.}
\item{max_sets}{The most sets of DMUs to examine while looking for faces; see
Details.}
\item{\dots}{Ignored by \code{print}; passed to \code{\link[graphics]{barplot}}
by \code{plot}; refused by \code{dea_facets}.}
}
\value{
An object of class \code{"dea_facets"}:
\item{class}{Each DMU's class, named by DMU: \code{"extreme efficient"},
\code{"efficient"}, \code{"weakly efficient"} or \code{"inefficient"}.}
\item{table}{The same as a data frame, with the radial score.}
\item{faces}{A list of the maximal efficient faces, each the names of the
efficient DMUs on it, largest dimension first.}
\item{face_index}{The same faces as row numbers.}
\item{dim}{Each face's dimension.}
\item{full_dimensional}{Whether each face has dimension \eqn{p + q - 1}: a
facet of the frontier.}
}
\details{
\strong{Classes.} A DMU is \emph{efficient} when it is Pareto-Koopmans efficient
(no slack left in the additive model), \emph{weakly efficient} when its radial
score is 1 but slack remains, and \emph{inefficient} otherwise. An efficient
DMU is \emph{extreme} when it is not a combination of other DMUs -- a vertex of
the frontier, or under \code{"crs"} an extreme ray. The test is exact: an
efficient DMU \eqn{o} is a combination of others exactly when some combination
of the other DMUs, under the same returns to scale, uses no more input and
produces no more output than \eqn{o}, because that combination, dominating an
efficient DMU, must equal it. Deleting an extreme DMU changes the frontier;
deleting an efficient but not extreme one does not.

\strong{Faces.} A set of efficient DMUs lies on one efficient face exactly when
their centroid is efficient, since the centroid is inside their convex hull and
the smallest face containing it contains them all (Tone 2010 calls such a set
"friends"). Every subset of such a set is one too, so the maximal sets are
found by growing sets one DMU at a time and keeping only those all of whose
smaller subsets passed. The centroid is tested with the additive model.

A face's dimension is the affine dimension of its DMUs under a technology with
a returns-to-scale row and the linear dimension under \code{"crs"}, where faces
are cones through the origin. A face of dimension \eqn{p + q - 1} is a facet.

The number of sets examined grows quickly with the number of efficient DMUs;
\code{max_sets} stops the search with an error rather than let it run for
hours.

On simulated data with two inputs and two outputs, 25 DMUs, six seeds, under
\code{"crs"} and \code{"vrs"}, the faces are identical to those of
\code{deaR::maximal_friends}. On simulated data with two inputs and one
output, 60 DMUs, four seeds, the extreme efficient DMUs are exactly those whose
\code{\link{dea}} super-efficiency score exceeds 1 or does not exist.
}
\references{
Charnes, A., Cooper, W. W. and Thrall, R. M. (1991). A structure for
classifying and characterizing efficiency and inefficiency in data envelopment
analysis. \emph{Journal of Productivity Analysis} 2, 197--237.

Tone, K. (2010). Variations on the theme of slacks-based measure of efficiency
in DEA. \emph{European Journal of Operational Research} 200, 901--907.
}
\seealso{\code{\link{dea}} with \code{super = TRUE}, \code{\link{dea_add}} for
the efficiency test, \code{\link{summary.dea}} for efficient DMUs in no other
reference set.}
\examples{
## The vrs frontier runs 1 -> 2 -> 4; DMU 3 is the midpoint of 2 and 4, and
## DMU 5 uses the least input but produces less than DMU 1.
x <- c(1, 2, 3, 4, 1); y <- c(1, 3, 4, 5, 0.5)
f <- suppressWarnings(dea_facets(x, y, rts = "vrs"))
f
f$class

sim <- dea_sim(30, 2, 1, seed = 2)
dea_facets(sim$x, sim$y, rts = "crs")
}
