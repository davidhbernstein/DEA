\name{dea_subsample}
\alias{dea_subsample}
\alias{print.dea_subsample}
\alias{summary.dea_subsample}
\alias{plot.dea_subsample}
\title{Confidence intervals by the m out of n bootstrap}
\description{
Subsampling intervals for radial efficiency scores: draw \eqn{m < n}
observations, without replacement unless \code{replace = TRUE}, rescale by the
estimator's convergence rate, and invert. Simar and Wilson (2011), with the data-driven choice of \eqn{m}
following Politis, Romano and Wolf.
}
\usage{
dea_subsample(object, m = NULL, B = 2000, alpha = 0.05,
              m_grid = NULL, B_select = 200L, window = 3L,
              seed = NULL, ncores = 1L, progress = interactive(),
              replace = FALSE)

\method{print}{dea_subsample}(x, \dots)
\method{summary}{dea_subsample}(object, \dots)
\method{plot}{dea_subsample}(x, sort = TRUE, \dots)
}
\arguments{
\item{object}{A self-referenced radial fit from \code{\link{dea}}. Unlike
\code{\link{dea_boot}}, \code{rts = "fdh"} is accepted. Fits from \code{\link{dea_nd}}, \code{\link{dea_wr}} and
\code{\link{dea_categorical}} are refused: this procedure would re-solve them
without their restrictions.}
\item{m}{Subsample size. \code{NULL} chooses it by minimum volatility.}
\item{B}{Replications at the chosen \code{m}.}
\item{alpha}{Interval level.}
\item{m_grid}{Candidate values of \code{m}. The default is twelve points
spaced geometrically between about \eqn{n^{0.4}} and \eqn{n^{0.9}}.}
\item{B_select}{Replications used at each candidate while choosing \code{m}.
Smaller than \code{B} on purpose: the selection only needs the endpoints to be
comparable across \code{m}.}
\item{window}{Half-width of the neighbourhood the volatility is computed over.}
\item{seed, ncores, progress}{As in \code{\link{dea_boot}}.}
\item{replace}{\code{FALSE}, the default, draws each subsample without
replacement (subsampling). \code{TRUE} draws it with replacement, the
\eqn{m}-bootstrap. Both are in Simar and Wilson (2011). See \sQuote{With
replacement}.}
\item{x}{An object of class \code{"dea_subsample"}.}
\item{sort}{For \code{plot}, order the DMUs by their bias-corrected
estimate. \code{FALSE} keeps the data order.}
\item{\dots}{For \code{plot}, passed to \code{plot()}; otherwise ignored.}
}
\value{
An object of class \code{"dea_subsample"} whose \code{table} has one row per DMU
with \code{eff}, \code{bias_corrected}, \code{ci_lower}, \code{ci_upper} and
\code{n_valid}. Also \code{m}, \code{m_grid}, \code{endpoint_path},
\code{volatility}, \code{eligible}, \code{kappa} and \code{replace}.

\code{plot()} draws the intervals one row per DMU, as
\code{\link{plot.dea_boot}} does, and returns the plotted rows invisibly.
}
\details{
\code{\link{dea_boot}} resamples all \eqn{n} observations. For a boundary
estimator that is not known to be consistent: the score's limiting distribution
is driven by how many observations land near the frontier, and an
\eqn{n}-out-of-\eqn{n} resample reproduces the sample's own boundary rather than
the population's. Simar and Wilson (2011) propose subsampling instead.

Writing \eqn{\kappa} for the convergence exponent that \code{\link{dea_rate}}
already knows --- \eqn{2/(p+q+1)} under variable returns, \eqn{2/(p+q)} under
constant, \eqn{1/(p+q)} under free disposal ---
\eqn{n^{\kappa}(\hat\theta_n - \theta)} has a limiting distribution, and
\deqn{T^*_m = m^{\kappa}(\hat\theta^*_m - \hat\theta_n)}
estimates it, where \eqn{\hat\theta^*_m} scores the same observation against a
subsample of size \eqn{m}. Inverting gives the reported interval. No orientation
branch is needed: input-oriented \eqn{\theta} is biased up and \eqn{\theta^*_m}
is larger still, output-oriented \eqn{\phi} is biased down and \eqn{\phi^*_m}
smaller still, and the signs carry themselves.

It also covers the case \code{\link{dea_boot}} refuses. Free disposal has no
smoothed homogeneous bootstrap --- the hull is not convex --- and subsampling is
the scheme Jeong and Simar (2006) propose for it.

\strong{Choosing \eqn{m} is the whole difficulty.} The theory asks for
\eqn{m \to \infty} with \eqn{m/n \to 0} and says nothing about which \eqn{m} to
use at the \eqn{n} in front of you. The minimum-volatility rule computes the
interval across a grid and takes the \eqn{m} whose neighbourhood moves the
endpoints least, on the argument that a flat stretch is where the asymptotics
have bitten. Two things about the implementation:

\itemize{
\item Only candidates with a \emph{full} window are eligible. A clipped window
averages over fewer neighbours, and a standard deviation over fewer points is
smaller for no reason connected to stability --- so clipping biases the rule
toward the extreme \eqn{m}. Observed before this was fixed: on a 100-DMU fit the
rule picked the first grid point at volatility 0.0107 against 0.0109 for a
candidate in the middle of a genuinely flat stretch, purely because one was
scored on four neighbours and the other on seven.
\item Politis, Romano and Wolf choose \eqn{m} for \emph{one} parameter; here
there are \eqn{n} intervals at once. The volatility is therefore computed on the
\emph{mean} endpoints across DMUs and one \eqn{m} serves all of them. That
aggregation is a choice the method does not make, so \code{m_grid},
\code{endpoint_path} and \code{volatility} are returned for inspection and
\code{summary()} prints the path.
}
}
\section{What subsampling costs, and who pays}{
Scoring an original observation against a subsample can have no solution at all:
under variable returns the point may lie outside the smaller hull, and then there
is no answer rather than a large one. That is not an edge case, and the burden
falls on exactly the DMUs an analyst cares about. Share of replications with no
solution, on \code{dea_sim(returns = 0.9)}, output-oriented, variable returns:
\tabular{lrrr}{
 \tab \eqn{m=n^{0.4}} \tab \eqn{m=n^{0.6}} \tab \eqn{m=n^{0.8}} \cr
\eqn{n=60}, all DMUs \tab 31.3\% \tab 15.7\% \tab 6.3\% \cr
\eqn{n=60}, called efficient \tab \strong{58.1\%} \tab 39.2\% \tab 22.1\% \cr
\eqn{n=60}, interior \tab 26.5\% \tab 11.5\% \tab 3.5\% \cr
\eqn{n=150}, all DMUs \tab 27.3\% \tab 13.3\% \tab 5.0\% \cr
\eqn{n=150}, called efficient \tab \strong{59.6\%} \tab 42.7\% \tab 24.9\%
}
The worst single DMU lost between 63\% and 97\% of its draws. So the interval for
a frontier DMU is built from the fewest observations, and a smaller \eqn{m} makes
that worse at exactly the rate that makes the asymptotics better.

\code{n_valid} is therefore reported per DMU, an interval needs at least
\eqn{\lceil 2/\alpha \rceil} valid draws to be reported at all --- below that the
\eqn{\alpha/2} quantile is extrapolation into an empty tail rather than an order
statistic --- and anything short comes back \code{NA} with a warning naming the
count.
}
\section{Does it cover better than dea_boot}{
Measured against \code{dea_sim}'s closed-form truth, 100 replications,
output-oriented variable returns, nominal 95\%, both methods on the same fit in
every replication:
\tabular{lrrrr}{
 \tab coverage \tab frontier \tab interior \tab width \cr
\eqn{n=50}, \code{dea_boot} \tab 0.814 \tab 0.794 \tab 0.819 \tab 0.170 \cr
\eqn{n=50}, \code{dea_subsample} \tab 0.811 \tab \strong{0.602} \tab 0.871 \tab 0.157 \cr
\eqn{n=200}, \code{dea_boot} \tab 0.879 \tab 0.710 \tab 0.897 \tab 0.089 \cr
\eqn{n=200}, \code{dea_subsample} \tab \strong{0.925} \tab 0.695 \tab \strong{0.950} \tab 0.097
}
Three things to take from it, and only one of them is a recommendation.

\strong{At \eqn{n=200} it is a real improvement, and it is the interior that
improves.} Overall coverage rises 0.046 with a paired standard error of 0.0047
(\eqn{t = 9.8}), and interior coverage reaches 0.950 against a nominal 0.95 ---
which is the package's largest documented inference weakness closed, not
narrowed.

\strong{At \eqn{n=50} it is not an improvement at all.} The paired difference is
-0.003 and does not resolve. Subsampling needs sample size, which is what
\eqn{m \to \infty} with \eqn{m/n \to 0} asks for and what \eqn{n=50} cannot give.

\strong{It never helps the frontier DMUs} --- 0.794 to 0.602 at \eqn{n=50} and
0.710 to 0.695 at \eqn{n=200} --- because that is where the infeasibility above
concentrates. If the units of interest are the ones the fit calls efficient,
this method has nothing to offer them and the smaller \eqn{m} the selection
prefers makes it worse.
}
\section{In more dimensions}{
The table above is one design, two inputs and one output. Repeated at
\eqn{n=200}, returns 0.9, with the baseline rerun on fresh seeds as a control
(100 replications per design, \code{B = 200}, nominal 95\%):
\tabular{lrrrrr}{
 \tab boot, interior \tab subsample, interior \tab paired gain (se) \tab boot width \tab subsample width \cr
\eqn{p=2, q=1} \tab 0.891 \tab 0.943 \tab +0.052 (0.005) \tab 0.089 \tab 0.094 \cr
\eqn{p=2, q=2} \tab 0.713 \tab 0.912 \tab +0.199 (0.007) \tab 0.136 \tab 0.196 \cr
\eqn{p=3, q=2} \tab \strong{0.501} \tab 0.850 \tab +0.349 (0.010) \tab 0.170 \tab 0.237
}
The control reproduces the baseline to within its Monte Carlo error. Past it,
\strong{the bootstrap's interior coverage collapses with the dimension}, to
about one half at \eqn{p + q = 5}, and subsampling's falls much more slowly. So
the recommendation above gets stronger as the dimension grows, but it is not a
cure: neither method reaches nominal at \eqn{p + q} of 4 or 5. Subsampling's
intervals are wider, and they need to be.

Counting an \code{NA} interval as a miss lowers subsampling's overall coverage
to 0.911 / 0.888 / 0.811. About 12--14\% of frontier DMUs get \code{NA}, against
under 1\% of interior ones. On the frontier, with \code{NA} counted as a miss,
subsampling covers 0.68 / 0.83 / 0.74 against the bootstrap's 0.71 / 0.83 / 0.82,
so the statement above that it does not help the frontier holds in every
dimension measured.
}
\section{Input orientation}{
\strong{Input-oriented intervals can fail badly, whichever method is used, and
more data does not help.} A variable-returns hull cannot reach below the
smallest input in the sample. A DMU whose true benchmark lies below it has a
score the data do not determine at any \eqn{n}, and its interval usually
misses. The output-oriented counterpart, a benchmark above the largest output,
is a finite-sample matter that fades as \eqn{n} grows.

Coverage off the estimated frontier, nominal 95\%, on the same samples in both
orientations: \code{dea_sim(200, p, q, returns = 0.9)}, inputs uniform on
\eqn{[1, 2]}, \code{rts = "vrs"}, \code{B = 200}, 100 replications.
\emph{Inside} restricts to DMUs whose true benchmark is inside the data.
\tabular{llrrr}{
method \tab orientation \tab \eqn{p=2, q=1} \tab \eqn{p=2, q=2} \tab \eqn{p=3, q=2} \cr
bootstrap \tab output \tab 0.891 \tab 0.731 \tab 0.526 \cr
bootstrap \tab input \tab 0.444 \tab 0.340 \tab 0.186 \cr
bootstrap \tab input, inside \tab 0.866 \tab 0.733 \tab 0.525 \cr
subsampling \tab output \tab 0.940 \tab 0.918 \tab 0.866 \cr
subsampling \tab input \tab 0.510 \tab 0.487 \tab 0.409 \cr
subsampling \tab input, inside \tab 0.958 \tab 0.922 \tab 0.911
}
Only 41 to 49\% of DMUs have their benchmark inside the data here. That share
depends on how widely the inputs are spread, and \eqn{[1, 2]} is a narrow range.
With inputs uniform on \eqn{[1, 5]} it is 79\% at \eqn{p=2, q=1} and 72\% at
\eqn{p=3, q=2}, and input-oriented coverage rises to 0.691 and 0.277 for the
bootstrap and 0.828 and 0.759 for subsampling. In output orientation the same
samples give 0.880 and 0.287, and 0.936 and 0.841, so a wider range narrows the
gap but does not close it for subsampling.
Which DMUs are affected cannot be seen in practice, since it depends on the true
score. Where the question allows a choice, use the output orientation for
intervals.
}
\section{With replacement}{
Simar and Wilson (2011) give two consistent schemes with \eqn{m < n}: drawing
without replacement, the default here, and with it, the \eqn{m}-bootstrap,
\code{replace = TRUE}. A repeated DMU adds nothing to a technology, so at the
same \eqn{m} the second has fewer distinct reference DMUs. Coverage of nominal
95\% intervals on the same samples: \code{dea_sim(n, p, q, returns = 0.9)},
variable returns, output orientation, \code{B = 200}, \eqn{m} chosen by the
rule, 200 samples per row, \code{NA} counted as a miss.
\tabular{lrrrrrrrr}{
 \tab interior, without \tab with \tab frontier, without \tab with \tab frontier \code{NA}, without \tab with \tab mean \eqn{m}, without \tab with \cr
\eqn{n=100, p=2, q=1} \tab 0.920 \tab 0.925 \tab 0.648 \tab 0.658 \tab 0.119 \tab 0.079 \tab 21 \tab 27 \cr
\eqn{n=100, p=2, q=2} \tab 0.882 \tab 0.883 \tab 0.806 \tab 0.814 \tab 0.098 \tab 0.072 \tab 17 \tab 22 \cr
\eqn{n=100, p=3, q=2} \tab 0.826 \tab 0.832 \tab 0.713 \tab 0.720 \tab 0.102 \tab 0.071 \tab 21 \tab 26 \cr
\eqn{n=200, p=2, q=1} \tab 0.949 \tab 0.954 \tab 0.697 \tab 0.712 \tab 0.179 \tab 0.138 \tab 33 \tab 41 \cr
\eqn{n=200, p=2, q=2} \tab 0.918 \tab 0.917 \tab 0.826 \tab 0.837 \tab 0.125 \tab 0.098 \tab 24 \tab 33 \cr
\eqn{n=200, p=3, q=2} \tab 0.860 \tab 0.854 \tab 0.750 \tab 0.767 \tab 0.142 \tab 0.076 \tab 34 \tab 46
}
\strong{It changes little.} Interior coverage moves by at most 0.006 either
way. Frontier coverage rises by 0.007 to 0.017, and fewer frontier DMUs are left
without an interval. The rule chooses a larger \eqn{m} with replacement, which
works against the difference; a fixed \code{m} was not compared. Neither reaches
nominal coverage at \eqn{p + q} of 4 or 5. The script and every number are in
\code{tools/subsample_replace.R} and \code{tools/subsample_replace_results.csv}
in the package's development repository.
}
\references{
Jeong, S.-O. and Simar, L. (2006). Linearly interpolated FDH estimators of
multivariate efficiency scores. \emph{Journal of Multivariate Analysis} 97,
2141--2161.

Politis, D. N., Romano, J. P. and Wolf, M. (1999). \emph{Subsampling}. Springer.

Simar, L. and Wilson, P. W. (2011). Inference by the \eqn{m} out of \eqn{n}
bootstrap in nonparametric frontier models. \emph{Journal of Productivity
Analysis} 36, 33--53.
}
\seealso{\code{\link{dea_boot}} for the full-sample bootstrap this is an
alternative to, \code{\link{dea_rate}} for the exponent, \code{\link{dea}}.}
\examples{
sim <- dea_sim(80, p = 2, q = 1, returns = 0.9, seed = 5)
fit <- dea(sim$x, sim$y, rts = "vrs", orientation = "out", slack = FALSE)

r <- dea_subsample(fit, m = 20, B = 200, seed = 1, progress = FALSE)
r

## The m selection, as a path to be inspected rather than trusted. On 80 DMUs
## the default grid reaches down to m = 6, where a few efficient DMUs lose most
## of their draws to infeasibility and are reported as NA, so start it at 20.
\donttest{
sel <- dea_subsample(fit, m_grid = seq(20, 50, by = 5), B = 200, B_select = 50,
                     seed = 1, progress = FALSE)
summary(sel)
}
}
