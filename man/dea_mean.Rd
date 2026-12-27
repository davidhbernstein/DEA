\name{dea_mean}
\alias{dea_mean}
\alias{print.dea_mean}
\title{Inference about mean efficiency}
\description{
A bias-corrected estimate of the mean efficiency of the population a sample was
drawn from, with a confidence interval and, given \code{mu}, a test that the
mean equals it. The method is that of Kneip, Simar and Wilson (2015).

The interval most often reported, the mean of the DEA scores plus or minus 1.96
standard errors, is wrong here at any sample size once there are more than two
or three inputs and outputs, because the scores' bias does not average out.
}
\usage{
dea_mean(object, mu = NULL, alpha = 0.05, splits = 20L,
         centre = c("full", "subset"), seed = NULL, ncores = 1L,
         variance = c("plain", "corrected"))

\method{print}{dea_mean}(x, digits = 4, \dots)
}
\arguments{
\item{object}{A fit from \code{\link{dea}} with \code{rts = "vrs"} or
\code{"crs"}, in either orientation, scored against its own sample.}
\item{mu}{The mean score under the null hypothesis, on the fit's own scale:
\eqn{\theta} for an input-oriented fit, \eqn{\phi \ge 1} for an output-oriented
one. \code{NULL} gives an interval and no test.}
\item{alpha}{One minus the confidence level.}
\item{splits}{Number of random half-sample splits the bias estimate is averaged
over. One is the 2015 paper's own choice; more remove noise that depends only
on the draw.}
\item{centre}{Matters only when \eqn{n_\kappa < n}, which is \eqn{p + q \ge 4}
under \code{"vrs"} and \eqn{p + q \ge 5} under \code{"crs"}. \code{"full"}
centres the interval on all \eqn{n} scores, \code{"subset"} on
\eqn{n_\kappa} of them drawn at random. See Details.}
\item{seed}{Seed for the random splits; the caller's random number stream is
restored afterwards.}
\item{ncores}{Number of forked processes for the splits. The draws for a given
\code{seed} depend on whether it is 1.}
\item{variance}{\code{"plain"}, the default, uses the variance of the scores, as
Kneip, Simar and Wilson (2015) do. \code{"corrected"} adds the square of the
estimated bias to it (Simar and Zelenyuk 2020), which widens the interval. See
Details.}
\item{x}{A \code{dea_mean} object.}
\item{digits}{Decimal places to print.}
\item{\dots}{Ignored.}
}
\value{
An object of class \code{"dea_mean"}: \code{estimate} (the bias-corrected mean),
\code{mean_eff} (the plain mean of the scores), \code{bias} and
\code{bias_splits} (the average bias estimate and the one from each split),
\code{se}, \code{ci}, \code{mu}, \code{statistic} and \code{p_value} (\code{NA}
without \code{mu}), \code{sigma} (the standard deviation of the scores, divisor
\eqn{n}, without the correction whichever \code{variance} is asked for),
\code{variance}, \code{kappa}, \code{n_kappa}, \code{centre}, \code{splits},
\code{alpha}, the fit and its dimensions.
}
\details{
Write \eqn{\kappa = 2/(p+q+1)} under \code{"vrs"} and \eqn{2/(p+q)} under
\code{"crs"}. A DEA score's bias is about \eqn{C n^{-\kappa}}, and so is that of
the mean of \eqn{n} of them, while the mean's standard error is
\eqn{\sigma n^{-1/2}}.

\strong{Bias.} The sample is split at random into halves, each half is scored
against itself, and the two means are averaged to \eqn{\bar\mu_{n/2}}. The bias
estimate is \eqn{B = (\bar\mu_{n/2} - \bar\mu_n)/(2^\kappa - 1)}, averaged over
\code{splits} splits.

\strong{Standard error.} It is \eqn{\sigma/\sqrt{n_\kappa}}, with
\eqn{n_\kappa = \min(n, \lfloor n^{2\kappa} \rfloor)}. For
\eqn{\kappa < 1/2} the interval is therefore wider than \eqn{n} DMUs would
suggest, and it has to be: what the correction leaves of the bias shrinks more
slowly than \eqn{n^{-1/2}}.

\strong{Variance.} \eqn{\sigma^2} averages the scores' squared distances from
their own mean, which is itself biased. Simar and Zelenyuk (2020) measure them
from the bias-corrected mean instead, which gives \eqn{\sigma^2 + B^2}.
\code{variance = "corrected"} puts that in the standard error. The correction
vanishes as \eqn{n} grows, leaves the estimate alone, and can only widen the
interval, so a test that already rejects too rarely will reject more rarely
still.

\strong{Centre.} With \eqn{n_\kappa < n}, \code{"subset"} has the nominal
coverage in the limit but depends on which DMUs are drawn. \code{"full"} has the
same width about a better estimate, so in the limit it covers \emph{more} often
than nominal and its test rejects a true null less often. A rejection under
\code{"full"} is then the stronger evidence.

\strong{Odd n.} The second half has one DMU more than the first.

\strong{Not covered.} \code{"nirs"} and \code{"ndrs"} have no theorem.
\code{"fdh"} has one, but the paper's own coverage of a nominal 95\% interval
is 47\% at \eqn{p = q = 1}, \eqn{n = 100}, and lower in more dimensions, so it
is refused. Comparing two groups' means, or two technologies, needs the 2016
paper's further splitting and is not offered: do not subtract two
\code{dea_mean()} results from one frontier.
}
\section{Size at ordinary sample sizes}{
The paper's guarantees are limits, and at ordinary sample sizes the test can
reject a true null too often. The table gives the percentage of samples in which
a 5\% test rejects the true mean, for half-normal inefficiency with mean 0.3 on
smooth frontiers (1000 samples at each \eqn{n}, 10 splits). The simulation
error is 0.7 points at a true 5\%, 1.1 at 15\% and at most 1.6 anywhere.
\dQuote{naive} is the mean plus or minus 1.96 \eqn{\sigma/\sqrt n} with no
correction.
\tabular{llrrrrrrr}{
\code{rts} \tab orientation \tab \eqn{p, q} \tab naive, 100 \tab full, 100 \tab subset, 100 \tab naive, 400 \tab full, 400 \tab subset, 400 \cr
vrs \tab in \tab 1, 1 \tab 24.3 \tab 9.0 \tab 9.0 \tab 12.9 \tab 5.3 \tab 5.3 \cr
vrs \tab in \tab 2, 1 \tab 71.4 \tab 14.5 \tab 14.5 \tab 59.2 \tab 13.7 \tab 13.7 \cr
vrs \tab in \tab 2, 2 \tab 100.0 \tab 5.1 \tab 12.9 \tab 100.0 \tab 3.7 \tab 11.9 \cr
vrs \tab in \tab 3, 2 \tab 100.0 \tab 1.9 \tab 11.4 \tab 100.0 \tab 1.1 \tab 10.4 \cr
vrs \tab out \tab 1, 1 \tab 19.0 \tab 9.1 \tab 9.1 \tab 11.6 \tab 6.4 \tab 6.4 \cr
vrs \tab out \tab 2, 1 \tab 60.4 \tab 15.5 \tab 15.5 \tab 46.6 \tab 11.4 \tab 11.4 \cr
vrs \tab out \tab 2, 2 \tab 98.2 \tab 6.9 \tab 13.7 \tab 99.3 \tab 1.6 \tab 8.9 \cr
vrs \tab out \tab 3, 2 \tab 100.0 \tab 5.3 \tab 12.4 \tab 100.0 \tab 0.1 \tab 7.5 \cr
crs \tab in \tab 1, 1 \tab 6.3 \tab 6.8 \tab 6.8 \tab 6.8 \tab 7.1 \tab 7.1 \cr
crs \tab in \tab 2, 1 \tab 21.3 \tab 9.5 \tab 9.5 \tab 12.2 \tab 5.7 \tab 5.7 \cr
crs \tab in \tab 2, 2 \tab 87.8 \tab 12.7 \tab 12.7 \tab 86.6 \tab 8.4 \tab 8.4 \cr
crs \tab in \tab 3, 2 \tab 99.5 \tab 2.3 \tab 8.9 \tab 100.0 \tab 0.8 \tab 6.9 \cr
crs \tab out \tab 1, 1 \tab 7.2 \tab 6.6 \tab 6.6 \tab 5.1 \tab 5.0 \tab 5.0 \cr
crs \tab out \tab 2, 1 \tab 17.5 \tab 6.7 \tab 6.7 \tab 10.6 \tab 6.1 \tab 6.1 \cr
crs \tab out \tab 2, 2 \tab 73.5 \tab 13.4 \tab 13.4 \tab 71.9 \tab 8.0 \tab 8.0 \cr
crs \tab out \tab 3, 2 \tab 96.1 \tab 3.9 \tab 9.6 \tab 98.7 \tab 0.3 \tab 7.3
}

Read it in three parts.
\itemize{
\item \strong{The uncorrected interval is unusable} beyond two dimensions.
\item \strong{Where \eqn{n_\kappa = n}} (\eqn{p + q \le 3} under \code{"vrs"},
\eqn{\le 4} under \code{"crs"}) the test over-rejects, worst at the largest
\eqn{p + q} in that range: about 15\% under \code{"vrs"} with
\eqn{p + q = 3} at \eqn{n = 100}, and 11 to 14\% at \eqn{n = 400}. A
p-value near 0.05 is
not evidence there. The paper reports the same: 82\% coverage of a 95\%
interval at \eqn{p = 2, q = 1, n = 100}.
\item \strong{In more dimensions} \code{"full"} rejected 1.9 to 6.9\% of the
time at \eqn{n = 100}, close to nominal, and is conservative at \eqn{n = 400},
at most 3.7\%. \code{"subset"} rejected 7 to 14\% of the time. Neither holds
everywhere: see the harder design below.
}
\strong{The corrected variance.} The next table compares
\code{variance = "plain"} and \code{"corrected"} on the same samples, with the
same bias estimates: the designs above at \eqn{n = 100}, on fresh seeds.
\tabular{llrrrrr}{
\code{rts} \tab orientation \tab \eqn{p, q} \tab full, plain \tab full, corrected \tab subset, plain \tab subset, corrected \cr
vrs \tab in \tab 1, 1 \tab 8.6 \tab 8.2 \tab 8.6 \tab 8.2 \cr
vrs \tab in \tab 2, 1 \tab 15.1 \tab 13.5 \tab 15.1 \tab 13.5 \cr
vrs \tab in \tab 2, 2 \tab 6.3 \tab 3.2 \tab 10.7 \tab 6.7 \cr
vrs \tab in \tab 3, 2 \tab 2.9 \tab 1.0 \tab 13.2 \tab 5.3 \cr
vrs \tab out \tab 1, 1 \tab 9.3 \tab 9.1 \tab 9.3 \tab 9.1 \cr
vrs \tab out \tab 2, 1 \tab 14.0 \tab 13.1 \tab 14.0 \tab 13.1 \cr
vrs \tab out \tab 2, 2 \tab 4.5 \tab 2.9 \tab 13.5 \tab 9.1 \cr
vrs \tab out \tab 3, 2 \tab 4.5 \tab 2.5 \tab 14.8 \tab 9.8 \cr
crs \tab in \tab 1, 1 \tab 5.7 \tab 5.7 \tab 5.7 \tab 5.7 \cr
crs \tab in \tab 2, 1 \tab 8.7 \tab 8.6 \tab 8.7 \tab 8.6 \cr
crs \tab in \tab 2, 2 \tab 12.5 \tab 10.5 \tab 12.5 \tab 10.5 \cr
crs \tab in \tab 3, 2 \tab 3.9 \tab 2.0 \tab 8.5 \tab 6.0 \cr
crs \tab out \tab 1, 1 \tab 6.7 \tab 6.6 \tab 6.7 \tab 6.6 \cr
crs \tab out \tab 2, 1 \tab 7.1 \tab 7.1 \tab 7.1 \tab 7.1 \cr
crs \tab out \tab 2, 2 \tab 13.0 \tab 12.1 \tab 13.0 \tab 12.1 \cr
crs \tab out \tab 3, 2 \tab 3.6 \tab 2.4 \tab 9.6 \tab 7.5
}
\itemize{
\item \strong{It does not cure the worst cases.} Where \eqn{n_\kappa = n} it
lowers the rejection rate by at most 2 points, and with \eqn{p + q = 3} under
\code{"vrs"} the rate stays at 13 to 14\%.
\item \strong{It helps \code{"subset"} most}, by 2 to 8 points where
\eqn{n_\kappa < n}, though every one of those rates is still above 5\%.
\item \strong{\code{"full"} becomes more conservative} there, having been at or
below about 6\% already.
}
At \eqn{n = 400} the changes are smaller: at most 4 points with \code{"subset"}
and 1.4 with \code{"full"}.

\strong{A harder design.} Simar and Zelenyuk's own has inputs uniform on
\eqn{[0, 1]}, one output and much more inefficiency,
\eqn{\phi = 1 + |N(0, 1)|}. Coverage of nominal 95\% intervals under
\code{"vrs"}, output oriented (1000 samples at \eqn{n = 100}, 500 at
\eqn{n = 500}, 20 splits; simulation error 0.008 to 0.015):
\tabular{llrrrr}{
\eqn{p, q} \tab \eqn{n} \tab full, plain \tab full, corrected \tab subset, plain \tab subset, corrected \cr
1, 1 \tab 100 \tab 0.828 \tab 0.836 \tab 0.828 \tab 0.836 \cr
1, 1 \tab 500 \tab 0.914 \tab 0.914 \tab 0.914 \tab 0.914 \cr
3, 1 \tab 100 \tab 0.723 \tab 0.788 \tab 0.692 \tab 0.750 \cr
3, 1 \tab 500 \tab 0.964 \tab 0.970 \tab 0.872 \tab 0.896
}
So \code{"full"} is not always cautious in higher dimensions: with three
inputs, one output and 100 DMUs it misses the true mean 28\% of the time here.
The correction helps, by up to 6.5 points, and is not enough.

The plain columns of the second table differ from the first by at most 2.4
points, which is simulation error. An earlier version of the first table, with
500 samples at \eqn{n = 400}, read 15.0\% at \eqn{n = 400}, output oriented,
\eqn{p, q = 2, 1} under \code{"vrs"}. Its own seeds give 15.0 again; the
current table's give 11.4 and the second table's samples 9.6. At 15\% the
standard error with 500 samples is 1.6 points, so that cell was high by
chance.

With exponential inefficiency (in the earlier run only) the pattern is the
same as in the first table and mostly milder; output oriented, \eqn{\phi} then
has such a heavy tail that even the true scores reject 8 to 11\% of the time at
\eqn{n = 100}. The scripts are \code{tools/d3_size.R}, with both runs of the
first table in \code{d3_size_results.csv} and \code{d3_size_results_2.csv},
\code{tools/mean_variance_size.R} with its \code{_results.csv}, and
\code{tools/mean_variance_sz_design.R}, in the package's development
repository.
}
\references{
Kneip, A., Simar, L. and Wilson, P. W. (2015). When bias kills the variance:
central limit theorems for DEA and FDH efficiency scores. \emph{Econometric
Theory} 31, 394--422. \doi{10.1017/S0266466614000413}

Kneip, A., Simar, L. and Wilson, P. W. (2016). Testing hypotheses in
nonparametric models of production. \emph{Journal of Business & Economic
Statistics} 34, 435--456. \doi{10.1080/07350015.2015.1049747}

Simar, L. and Wilson, P. W. (2020). Technical, allocative and overall
efficiency: estimation and inference. \emph{European Journal of Operational
Research} 282, 1164--1176. \doi{10.1016/j.ejor.2019.10.011}

Simar, L. and Zelenyuk, V. (2020). Improving finite sample approximation by
central limit theorems for estimates from data envelopment analysis.
\emph{European Journal of Operational Research} 284, 1002--1015.
\doi{10.1016/j.ejor.2020.01.036}
}
\seealso{\code{\link{dea_boot}} and \code{\link{dea_subsample}} for intervals
on individual scores, \code{\link{dea_rts_test}} for a test of returns to
scale, \code{\link{dea_rate}} for \eqn{\kappa}.}
\examples{
## One input and one output under constant returns. The population mean of
## theta is 1/1.3 = 0.769.
d <- dea_sim(100, p = 1, q = 1, seed = 1)
fit <- dea(d$x, d$y, rts = "crs")
dea_mean(fit, mu = 1 / 1.3, seed = 1)

## The interval that ignores the bias, beside the one that does not, with
## three inputs and outputs under variable returns.
d <- dea_sim(100, p = 2, q = 1, returns = 0.8, seed = 2)
fit <- dea(d$x, d$y, orientation = "out")
m <- dea_mean(fit, seed = 1)
rbind(
  naive = m$mean_eff + c(-1.96, 1.96) * m$sigma / sqrt(m$n),
  corrected = m$ci
)
1 / 0.7 # the population mean of phi
}
\keyword{htest}
