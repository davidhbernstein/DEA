\name{dea_boot}
\alias{dea_boot}
\alias{print.dea_boot}
\alias{summary.dea_boot}
\alias{plot.dea_boot}
\title{Bias correction and confidence intervals by the Simar-Wilson bootstrap}
\description{
The smoothed bootstrap of Simar and Wilson for a radial DEA fit: bias-corrected
efficiency estimates and confidence intervals. The default is their
homogeneous bootstrap (1998); \code{method = "heterogeneous"} is their general
bootstrap (2000), which lets the distribution of inefficiency vary with the
input-output mix.
}
\usage{
dea_boot(object, B = 2000, alpha = 0.05,
         bw = c("silverman", "nrd0", "ucv", "sj"),
         seed = NULL, ncores = 1L, progress = interactive(),
         method = c("homogeneous", "heterogeneous"))

\method{print}{dea_boot}(x, \dots)
\method{summary}{dea_boot}(object, \dots)
\method{plot}{dea_boot}(x, sort = TRUE, \dots)
}
\arguments{
\item{object}{A fit from \code{\link{dea}}, scored against its own sample
(no \code{xref}), not a super-efficiency or free-disposal-hull fit. Fits from \code{\link{dea_nd}}, \code{\link{dea_wr}} and
\code{\link{dea_categorical}} are refused: this procedure would re-solve them
without their restrictions. For the
\code{print} method, an object of class \code{"dea_boot"}.}
\item{B}{Bootstrap replications. 2000 is the usual recommendation; each one
costs a full DEA sweep. The run is not quite \code{B} times the cost of the
fit, because the original fit and the reference technology are computed once
and do not scale with \code{B}: measured, that fixed part is about half the
cost of a \code{B = 200} run, so ten times the replications costs about five
times the time rather than ten.}
\item{alpha}{One minus the nominal coverage of the interval.}
\item{bw}{Bandwidth for the kernel smoothing, as a rule name or a positive
number. \code{"silverman"} is the robust normal-reference rule Simar and Wilson
use, applied to the reflected sample; the others are \code{\link[stats]{bw.nrd0}},
\code{\link[stats]{bw.ucv}} and \code{\link[stats]{bw.SJ}}. For
\code{method = "heterogeneous"} a rule name gives the multivariate normal
reference rule of Simar and Wilson (2000, eq. 4.15) and a number is used as
\eqn{h} directly; see the section on that method.}
\item{seed}{Integer seed. The caller's random-number stream is restored
afterwards.}
\item{ncores}{Replications run in parallel through \code{parallel::mclapply}
when this exceeds 1. Not available on Windows; a request there runs serially
with a message. A parallel run is reproducible for a given \code{seed} and
\code{ncores}, but does not give the same draws as a serial one.}
\item{progress}{Print a counter while running serially.}
\item{method}{\code{"homogeneous"} (the default, Simar and Wilson 1998) or
\code{"heterogeneous"} (Simar and Wilson 2000). The default is unchanged from
earlier versions, and so are its results for a given \code{seed}.}
\item{x}{An object of class \code{"dea_boot"}.}
\item{sort}{For \code{plot}, order the DMUs by their bias-corrected
estimate. \code{FALSE} keeps the data order.}
\item{\dots}{Ignored.}
}
\value{
An object of class \code{"dea_boot"}. Its \code{table} component is a data
frame with one row per DMU and columns \code{dmu}, \code{eff}, \code{bias},
\code{se}, \code{bias_corrected}, \code{ci_lower}, \code{ci_upper} and
\code{correct_worthwhile}. The full \code{n} by \code{B} matrix of bootstrap
scores is returned as \code{boot}, and the bandwidth actually used as
\code{bw}. Also returned: \code{method}; \code{redraws}, the number of
draws the heterogeneous bootstrap discarded and redrew (0 for the homogeneous
one); and \code{n_missing}, for each DMU the number of replications in which
it lay outside the pseudo-technology and so has no score. Its statistics use
the remaining replications; a DMU with none has \code{NA}. \code{dea_boot()}
warns when any DMU has no score, or scores from fewer than half of the
replications.
}
\details{
\strong{Why it is needed.} The DEA frontier is spanned by the observed DMUs, so
it lies inside the true one: every efficiency score is biased toward 1, and the
bias is not small. A DEA score reported on its own is a point estimate of
unknown accuracy from an estimator with a known, one-signed bias. This is the
largest gap between how DEA is used in practice and what is known about it.

\strong{Smoothing and reflection.} Resampling the estimated efficiencies
directly is inconsistent: it puts an atom of probability on each observed
score, in particular a large one on 1, so the pseudo-frontier is a fixed set of
points rather than a draw from a density. Smoothing with a Gaussian kernel
fixes that but would leak probability past the boundary at 1, exactly where the
mass is. The remedy is reflection: smooth the \eqn{2n}-point set
\eqn{\{\hat\theta_i\} \cup \{2 - \hat\theta_i\}}, which is symmetric about 1 by
construction, then fold draws back across it.

\strong{Whether to use the correction.} \code{bias_corrected} is
\eqn{2\hat\theta - \mathrm{mean}(\hat\theta^*)}. Simar and Wilson warn against
applying it unconditionally: it removes a bias but adds the variance of the
estimate of that bias, and is a net loss unless the bias is large relative to
the bootstrap standard error. Their rule of thumb --- correct only when
\eqn{|bias|/se > 1/\sqrt{3}} --- is evaluated per DMU and reported as
\code{correct_worthwhile}, rather than being applied silently.

\strong{Intervals.} The interval is the percentile interval for
\eqn{\hat\theta - \theta}, inverted, and so is centred near
\code{bias_corrected} rather than near \code{eff}.
}
\section{The algorithm, step by step}{
Each step of Algorithm #1 of Simar and Wilson (1998), and what this function
does for it. Stated explicitly because the details are where bootstrap
procedures for frontier models differ from one another, and two implementations
that describe themselves the same way can be doing different things.

\enumerate{
\item \emph{Fit.} \eqn{\hat\theta_i} for \eqn{i = 1, \dots, n} comes from the
supplied \code{\link{dea}} object; it is not recomputed here. The fit must be
scored against its own sample, because the procedure resamples the same units
that span the technology.

\item \emph{Reflect.} Form the \eqn{2n}-point set
\eqn{\{\hat\theta_i\} \cup \{2 - \hat\theta_i\}}. This is exact in either
orientation: \eqn{\theta \in (0, 1]} and \eqn{\phi \in [1, \infty)} both have
their boundary at 1.

\item \emph{Bandwidth.} \eqn{h} is computed on the reflected set of \eqn{2n}
points, not on the \eqn{n} original scores. The default \code{"silverman"} is
the robust normal-reference rule \eqn{0.9 \min(s, IQR/1.349)(2n)^{-1/5}}.
The alternatives are offered because the choice is genuinely open --- the
reflected density is bimodal enough that a normal reference oversmooths it ---
and a positive number may be given directly.

\item \emph{Resample and smooth.} Draw \eqn{\beta_i^*} with replacement from
the reflected set and set
\eqn{\tilde\theta_i^* = \bar\beta^* + (\beta_i^* + h\varepsilon_i - \bar\beta^*)/\sqrt{1 + h^2/s^2_{refl}}},
with \eqn{\varepsilon_i} standard normal. The denominator is the variance
correction: adding \eqn{h\varepsilon} inflates the variance by \eqn{h^2}, and
without rescaling the pseudo-sample is overdispersed.

\item \emph{Fold.} Map draws back across the boundary ---
\eqn{\theta^* = 2 - \tilde\theta^*} where \eqn{\tilde\theta^* > 1} for an input
orientation, and the mirror for an output orientation. The smoothed density is
symmetric about 1 by construction, so folding is measure preserving and no mass
crosses the boundary. In input orientation a smoothed draw at or above 2 (or at
or below 0) would fold to \eqn{\theta^* \le 0}, which is not an efficiency;
such a draw is redrawn, so \eqn{\theta^*} comes from the smoothed density
restricted to \eqn{(0, 1]}. (Version 1.1.0 clamped it to \eqn{10^{-12}}, which
could give an observed DMU a score near \eqn{10^{12}} in that replication.
A replication with no such draw gives the same scores as before.)

\item \emph{Build the pseudo-sample.} Move each DMU along its own orientation
so that its efficiency \emph{relative to the estimated frontier} becomes
\eqn{\theta^*_i} instead of \eqn{\hat\theta_i}: \eqn{x^*_i = x_i \hat\theta_i / \theta^*_i}
for an input orientation, \eqn{y^*_i = y_i \hat\theta_i / \theta^*_i} for an
output one.

\item \emph{Re-estimate.} The \strong{technology} is the pseudo-sample; the
points \strong{evaluated} against it are the original observations. Scoring the
pseudo-points against themselves would simply reproduce \eqn{\hat\theta}.

\item \emph{Read off.} Over \code{B} replications:
\eqn{bias = \mathrm{mean}(\hat\theta^*) - \hat\theta},
\eqn{se = \mathrm{sd}(\hat\theta^*)}, and
\code{bias_corrected} \eqn{= \hat\theta - bias = 2\hat\theta - \mathrm{mean}(\hat\theta^*)}.
The interval is the percentile interval on \eqn{\hat\theta^* - \hat\theta}
inverted, i.e. \eqn{2\hat\theta - q_{1-\alpha/2}} to
\eqn{2\hat\theta - q_{\alpha/2}}, which is an interval for \eqn{\theta} rather
than for \eqn{\hat\theta}.
}

Bootstrap scores routinely cross 1 --- \eqn{\theta^*} above it, \eqn{\phi^*}
below --- because the pseudo-technology is a shrunken copy of the estimated one
and an original observation need not lie inside it. That tail \emph{is} the
interval, and it is not clamped.
}

\section{The heterogeneous bootstrap}{
\code{method = "heterogeneous"} follows the algorithm of Simar and Wilson
(2000), section 4.2 (steps [1]-[11] of their discussion paper version). It is
written here for an input orientation; output orientation is the mirror image
(output angles, input levels, \eqn{\phi}), built by that symmetry, which the
paper does not write out.

\enumerate{
\item \emph{Coordinates.} Each DMU is written \eqn{(y, \eta, \delta)}: its
outputs, the \eqn{p - 1} polar angles of its inputs,
\eqn{\eta_j = \arctan(x_{j+1} / x_1)}, and \eqn{\delta = 1 / \hat\theta \ge 1}.
The first input must therefore be positive for every DMU.

\item \emph{Kernel.} The rows are stacked with their reflections
\eqn{(y, \eta, 2 - \delta)}. \eqn{\Sigma_1} is Campbell's (1980) robust
M-estimate of the covariance of the rows, as the paper recommends, and
\eqn{\Sigma_2 = D \Sigma_1 D} with \eqn{D = \mathrm{diag}(1, \dots, 1, -1)}.
The robust estimate matters: \eqn{\delta} is heavy-tailed, and with the
sample covariance the noise added to it swamps the data.

\item \emph{Draw.} Resample \eqn{n} of the \eqn{2n} rows, add
\eqn{h \varepsilon} with \eqn{\varepsilon \sim N(0, \Sigma_1)} or
\eqn{N(0, \Sigma_2)} as the row is original or reflected, shrink about the
draw's mean by \eqn{(1 + h^2)^{-1/2}}, and fold \eqn{\delta^* < 1} back to
\eqn{2 - \delta^*}.

\item \emph{Place.} The input vector \eqn{(1, \tan\eta^*)} is scored at
output \eqn{y^*} against the \emph{original} sample, which puts it on the
estimated frontier (eq. 4.16), and multiplied by \eqn{\delta^*} (eq. 4.17).
A draw with a negative level, an angle outside \eqn{[0, \pi/2)}, or no
frontier point at its level (an output beyond what the sample can produce,
under variable returns) is redrawn; the count is returned as \code{redraws}.
The paper deletes out-of-support draws instead; redrawing keeps \eqn{n}
pseudo-DMUs.

\item \emph{Re-estimate and read off} exactly as in steps 7 and 8 above. Under
variable returns an observed DMU can lie outside a pseudo-technology and then has no
score in that replication, as in the paper's own example; \code{n_missing}
counts these. The pseudo-DMUs are smoothed draws, so the edges of the sample
are not reproduced:
\itemize{
\item input orientation: a DMU whose outputs are above every pseudo-DMU's is
outside. Each DMU with the largest value of some output always is, in every
replication;
\item output orientation: a DMU whose inputs no convex combination of the
pseudo-DMUs' inputs can match is outside. Each DMU with the smallest value of
some input always is, and with \eqn{p > 1} usually others at the low-input end
of the frontier as well. On \code{dea_sim(40, p = 2, q = 1)}, seeds 1 to 4,
two to four DMUs had no score in any replication and so have \code{NA}
intervals, and 10 to 14 more lost some replications.
}
Under constant returns no DMU is ever outside. Where a DMU's interval matters
and it is \code{NA}, the homogeneous bootstrap, which keeps every pseudo-DMU's
mix and moves it only radially, scores every DMU.
}

\strong{Bandwidth.} The default \eqn{h = (4/(p+q+2))^{1/(p+q+4)}
n^{-1/(p+q+4)}} is the paper's normal reference rule. The paper itself
prefers a weighted least-squares cross-validation (its appendix), which is not
implemented; a number passed as \code{bw} is used as \eqn{h}.

\strong{Coverage.} On a variable-returns design with two inputs and one output, 300 paired
replications, nominal 0.95, the intervals covered:
\tabular{lccc}{
design, n \tab homogeneous \tab heterogeneous \tab heterogeneous, \eqn{h/4} \cr
mix-dependent, 50 \tab 0.806 \tab 0.711 \tab 0.819 \cr
constant, 50 \tab 0.852 \tab 0.749 \tab 0.831 \cr
mix-dependent, 200 \tab 0.834 \tab 0.774 \tab 0.847 \cr
constant, 200 \tab 0.899 \tab 0.802 \tab 0.860 \cr
}
Inefficiency is \eqn{\theta = e^{-u}} with \eqn{u} exponential. In the
mix-dependent design the mean of \eqn{u} rises from 0.03 to 0.53 across the
input mix; in the constant design it is fixed at their average.
At the default bandwidth the heterogeneous intervals are wider and cover less
than the homogeneous ones in every design: the pseudo-samples are
over-smoothed and the bias is overstated. At a quarter of it (the bottom of the
range the paper's cross-validation searches, not tuned on these designs) the
heterogeneous bootstrap covers best on the mix-dependent design and gives up
a little where inefficiency does not depend on the mix. The bandwidth decides
whether this method helps; pass a number as \code{bw} to set it. The script
is \code{tools/c1_coverage.R} in the package's development repository.
}

\section{Input orientation}{
\strong{Input-oriented intervals can fail badly, whichever method is used, and
more data does not help.} A variable-returns hull cannot reach below the
smallest input in the sample. A DMU whose true benchmark lies below it has a
score the data do not determine at any \eqn{n}, and its interval nearly always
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
\section{What is assumed, and when it fails}{
\strong{Individual scores, not mean efficiency.} Both bootstraps give bias
corrections and intervals for each DMU's score. Neither is inference about
\emph{mean} efficiency. Under variable returns the bias of a mean of DEA
scores shrinks like \eqn{n^{-2/(p+q+1)}} while its standard error shrinks like
\eqn{n^{-1/2}}, so from \eqn{p + q = 3} the bias is not negligible and beyond
it dominates: an interval for the mean built from the scores' sample variance
does not cover at its nominal rate however large \eqn{n} is. Kneip,
Simar and Wilson (2015) give central limit theorems for means with a
generalised-jackknife bias correction, which \code{\link{dea_mean}} computes.
Kneip, Simar and Wilson (2016) give the tests built on them (comparing mean
efficiency across groups, convexity, returns to scale), using sample splitting.
This package does not implement those.

\strong{Homogeneity.} This is the \emph{homogeneous} bootstrap: it assumes the
distribution of inefficiency does not depend on the input-output mix, so that
one common density of \eqn{\theta} may be resampled for every DMU. Where
inefficiency varies systematically with the inputs --- large units
systematically closer to the frontier than small ones, say --- the assumption
fails and the procedure is not consistent. The remedy is the heterogeneous
bootstrap of Simar and Wilson (2000), which conditions the resampled density on
\eqn{(x, y)}: \code{method = "heterogeneous"}, described above, with its
measured coverage.

\strong{Checking homogeneity is harder than it looks.} The obvious check is to
regress the estimated scores on the inputs and outputs and read off an F
test. Do not: it rejects homogeneity on data that satisfy it, essentially
always. Across 200 samples from \code{\link{dea_sim}}, which draws inefficiency
independently of \eqn{x} by construction, that test rejected at the nominal 10,
5 and 1 per cent levels in 100 per cent of samples. The reason is that the
estimator manufactures the association being looked for --- the scores are not
independent of one another, they are all measured against one frontier
estimated from the whole sample, and the DEA bias is larger in sparse regions
of the input space than in dense ones. On the samples above the correlation
between \eqn{x} and the \emph{true} \eqn{\theta} is \eqn{+0.04} and the
correlation between \eqn{x} and the \emph{estimated} \eqn{\hat\theta} is
\eqn{-0.36}. This is the same dependence that invalidates conventional
standard errors in two-stage DEA regression (Simar and Wilson, 2007).

Replacing the F distribution with a null simulated from the fitted homogeneous
model removes that objection but does not produce a usable test either; the
measurement is in \code{horserace/homogeneity_experiment.R} of the package's
development repository. So the assumption is documented here rather than
tested, and a user who suspects it fails should treat the intervals with
corresponding caution rather than look for a diagnostic in this package.

\strong{Convexity.} The resampling scheme is built for the convex DEA
estimator. Under \code{rts = "fdh"} the relevant procedure is the subsampling
bootstrap of Jeong and Simar (2006), not this one, and \code{dea_boot} refuses
a free-disposal-hull fit rather than returning something inapplicable.

\strong{Super-efficiency.} Refused. The Andersen-Petersen score is not an
estimator of a distance to the true frontier, so there is no bias to correct.

\strong{Boundary DMUs.} The sampling distribution of a DMU estimated as
efficient is one-sided, and intervals are hardest exactly there. Coverage
should be judged separately for frontier and interior units rather than
averaged; the harness in \code{horserace/} of the package's development
repository reports the split for that reason, and the split is where this
implementation's calibration actually lies. On a variable-returns design with
two inputs and one output, 300 replications at \code{B = 200}, these intervals
cover 0.887 of the frontier units and 0.593 of the interior ones at n = 50, and
0.829 against 0.723 at n = 200, against a nominal 0.95. The frontier coverage
is the best of the four implementations raced; the interior coverage is not.
Read a single averaged coverage number for this or any other implementation
with that in mind.

\strong{More inputs and outputs.} Interior coverage falls fast with the
dimension. At n = 200, output-oriented variable returns, it was 0.891 with two
inputs and one output, 0.713 with two and two, and 0.501 with three and two,
against a nominal 0.95 (100 replications each). \code{\link{dea_subsample}}
covered 0.943 / 0.912 / 0.850 on the same fits; see its section
"In more dimensions". With more than one output, or p + q above 3, prefer it
for interior DMUs.

\strong{Choosing \code{B}.} 2000 is the usual recommendation. Interval
endpoints are sample quantiles, so a small \code{B} interpolates the tails from
few order statistics, and going from 200 to 2000 is worth about +0.008 in
coverage here -- real, measured over 300 replications on paired data, and small
next to how far every implementation of this procedure sits below nominal. Cost
is affine rather than linear in \code{B}: the original fit and the reference
technology are computed once, and on the measured design they account for about
half of a \code{B = 200} run, so raising \code{B} tenfold costs about five
times the time.
}

\references{
Simar, L. and Wilson, P. W. (1998). Sensitivity analysis of efficiency scores:
how to bootstrap in nonparametric frontier models. \emph{Management Science}
44, 49--61.

Simar, L. and Wilson, P. W. (2000). A general methodology for bootstrapping in
nonparametric frontier models. \emph{Journal of Applied Statistics} 27,
779--802.

Simar, L. and Wilson, P. W. (2007). Estimation and inference in two-stage,
semi-parametric models of production processes. \emph{Journal of Econometrics}
136, 31--64.

Simar, L. and Wilson, P. W. (1998). A general methodology for bootstrapping in
nonparametric frontier models. Discussion paper 9811, Institut de Statistique,
Universite catholique de Louvain. (The working-paper version of the 2000
article, whose equation and step numbers are cited above.)

Kneip, A., Simar, L. and Wilson, P. W. (2015). When bias kills the variance:
central limit theorems for DEA and FDH efficiency scores. \emph{Econometric
Theory} 31, 394--422. \doi{10.1017/S0266466614000413}

Kneip, A., Simar, L. and Wilson, P. W. (2016). Testing hypotheses in
nonparametric models of production. \emph{Journal of Business & Economic
Statistics} 34, 435--456. \doi{10.1080/07350015.2015.1049747}

Campbell, N. A. (1980). Robust procedures in multivariate analysis I: robust
covariance estimation. \emph{Applied Statistics} 29, 231--237.

Jeong, S.-O. and Simar, L. (2006). Linearly interpolated FDH efficiency score
for nonconvex frontiers. \emph{Journal of Multivariate Analysis} 97,
2141--2161.
}
\seealso{\code{\link{dea_subsample}} for the m out of n alternative, which is
what free disposal needs and what Simar and Wilson (2011) recommend when the
full-sample bootstrap's consistency is in doubt; \code{\link{dea}},
\code{\link{dea_rate}}}
\examples{
sim <- dea_sim(40, p = 1, q = 1, seed = 3)
fit <- dea(sim$x, sim$y, rts = "vrs", orientation = "in")

## B is tiny here so the example runs quickly; use 2000 in practice.
b <- dea_boot(fit, B = 50, seed = 1, progress = FALSE)
b
head(b$table)

## The correction moves the estimates toward the truth.
c(raw = mean(fit$eff - sim$theta),
  corrected = mean(b$table$bias_corrected - sim$theta))
}
