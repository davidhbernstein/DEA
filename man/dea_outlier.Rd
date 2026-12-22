\name{dea_outlier}
\alias{dea_outlier}
\alias{print.dea_outlier}
\alias{plot.dea_outlier}
\title{Wilson's outlier statistic}
\description{
Wilson's (1993) ratio-of-determinants statistic for finding single DMUs, or
groups of DMUs, that lie far from the rest of the data. For every group of up to
\code{ndel} DMUs it computes the share of the data's volume that is left once
the group is removed; a group whose removal takes much more than any other is a
candidate outlier. It is a screen to run before fitting a frontier, which a few
remote DMUs can define on their own.
}
\usage{
dea_outlier(x, y, data = NULL, ndel = 3, nlen = 25, fit = NULL, \dots)

\method{print}{dea_outlier}(x, \dots)
\method{plot}{dea_outlier}(x, xlab = "Number of DMUs removed",
     ylab = "log ratio", \dots)
}
\arguments{
\item{x, y, data}{Inputs and outputs, in any of the forms accepted by
\code{\link{dea}}. For the methods, an object of class \code{"dea_outlier"}.}
\item{ndel}{The largest group of DMUs to consider removing together. Every
group of size 1 to \code{ndel} is evaluated, so the work grows as
\eqn{n^{ndel}}; groups of three or fewer are computed by a closed form and are
fast.}
\item{nlen}{How many of the smallest ratios to keep for each group size.}
\item{fit}{Optional. A \code{\link{dea}} fit of the same DMUs, scored against
themselves. Its efficient DMUs that are in no other DMU's reference set --- the
ones \code{summary()} lists --- are then marked in the results.}
\item{xlab, ylab}{Axis labels for \code{plot}.}
\item{\dots}{Passed to \code{\link{plot}} by the \code{plot} method; ignored by
\code{print}; refused by \code{dea_outlier}.}
}
\value{
An object of class \code{"dea_outlier"}:
\item{subsets}{A data frame, one row per kept group: \code{deleted} (group
size), \code{rank}, \code{ratio} (\eqn{R_L}), \code{log_ratio}
(\eqn{\log(R_L / R_{\min})}), \code{dmus} (the DMU names), \code{index} (their
row numbers) and, with \code{fit}, \code{isolated} (those of the group that are
efficient in \code{fit} and in no other DMU's reference set).}
\item{ratio}{An \code{nlen} by \code{ndel} matrix of log ratios, column
\eqn{r} for groups of size \eqn{r}, smallest first. The same layout as
\code{ratio} from \code{Benchmarking::outlier.ap}.}
\item{rmin}{The smallest \eqn{R_L} for each group size.}
\item{imat}{An \code{ndel} by \code{ndel} matrix whose row \eqn{r} holds the row
numbers of the group of size \eqn{r} with the smallest ratio.}
\item{isolated}{With \code{fit}, the names of the DMUs it flags.}
}
\details{
Stack inputs and outputs into \eqn{Z = [X\; Y]}, an \eqn{n \times (p+q)}
matrix. For a group \eqn{L} of DMUs,
\deqn{R_L = \frac{\det(Z_{(L)}' Z_{(L)})}{\det(Z'Z)}}
where \eqn{Z_{(L)}} drops the rows in \eqn{L}. \eqn{Z} is not centred, as in
Wilson's paper and in \code{Benchmarking::outlier.ap}. \eqn{R_L} lies in
\eqn{[0, 1]}, and it does not change when any input or output is rescaled.

It is computed as \eqn{R_L = \det(I - H_{LL})}, with \eqn{H = Z(Z'Z)^{-1}Z'} the
hat matrix, by the matrix determinant lemma; for a single DMU this is one minus
its leverage. \eqn{H} is formed once, so each group costs the determinant of a
small matrix.

\strong{Reading the result.} Wilson's diagnostic is a picture, and
\code{plot()} draws it: for each group size, \eqn{\log(R_L/R_{\min})} for the
\code{nlen} smallest ratios, with a dashed line through the second smallest. If
the smallest group is unremarkable, the second is close to it and the dashed
line sits near 0. A dashed line well above 0 at some group size means that one
group stands apart from every other group of that size. The paper gives no
threshold, and none is applied here: \code{dea_outlier()} reports and never
labels a DMU an outlier. \code{print()} shows, for each group size, the
smallest group and this gap.

A group whose removal leaves fewer independent DMUs than there are variables
has \eqn{R_L = 0}. The determinant gives rounding noise there, so such groups
are found by the rank of what is left (exact when DMUs tie or are duplicated)
and set to 0. They tie at a log ratio of 0, and every other group of that size
then has \code{Inf}.
Groups with equal ratios keep the order in which they are enumerated, so the
lower-numbered group comes first.

\strong{Wilson's measure and \code{summary()}.} \code{summary()} of a
\code{\link{dea}} fit lists efficient DMUs that appear in no other DMU's
reference set: they are on the frontier because nothing in the sample resembles
them. That is a statement about the frontier. Wilson's statistic is about the
whole data cloud, inefficient DMUs included, and finds DMUs that are remote in
any direction. A DMU flagged by both is efficient only because it is alone, and
is the case most worth checking by hand; \code{fit} marks such DMUs.

The search is exhaustive. It refuses more than ten million groups of size three
or less, or one million of a larger size; Wilson's FEAR package has a faster
search for bigger problems.
}
\section{Compared with Benchmarking}{
On the data in the tests, \code{rmin} agrees with
\code{Benchmarking::outlier.ap} to \eqn{10^{-15}} and \code{ratio} to
\eqn{10^{-13}}. One difference: \code{outlier.ap} records the minimising group
only when a later group beats the running minimum, so when the first group it
enumerates (DMUs 1 to \eqn{r}) has the smallest ratio, its row of \code{imat} is
\code{NA}. Here every group is ranked, and that group is reported.
}
\references{
Wilson, P. W. (1993). Detecting outliers in deterministic nonparametric
frontier models with multiple outputs. \emph{Journal of Business and Economic
Statistics} 11, 319--323.

Bogetoft, P. and Otto, L. (2011). \emph{Benchmarking with DEA, SFA, and R},
section 5.13. New York: Springer.
}
\seealso{\code{\link{summary.dea}} for efficient DMUs in no other reference
set; \code{\link{dea_subsample}} and \code{\link{dea_orderm}} for frontiers less
sensitive to a few extreme DMUs.}
\examples{
set.seed(42)
n <- 25
x <- matrix(runif(2 * n, 1, 10), n, 2, dimnames = list(NULL, c("labour", "capital")))
y <- matrix((x[, 1] * x[, 2])^0.4 * runif(n, 0.6, 1), n, 1,
            dimnames = list(NULL, "output"))
x[7, 1] <- 30          # one DMU uses far more labour
y[19, 1] <- y[19, 1] * 3  # another produces far more

w <- dea_outlier(x, y, ndel = 3, fit = dea(x, y))
w
plot(w)
head(w$subsets[, c("deleted", "rank", "ratio", "dmus", "isolated")])
}
