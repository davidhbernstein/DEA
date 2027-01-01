\name{dea_congestion}
\alias{dea_congestion}
\alias{print.dea_congestion}
\title{Input congestion}
\description{
Whether using less of an input would give more output. Two output-oriented
scores are compared: one on the ordinary technology, where extra input can be
left idle at no cost, and one where the chosen inputs must be used at exactly
the DMU's own levels. The ratio is the share of attainable output lost to
congestion, after Fare, Grosskopf and Lovell (1985, 1994).
}
\usage{
dea_congestion(x, y, data = NULL, congested = NULL,
               rts = c("vrs", "crs"), peers = TRUE, scaling = TRUE,
               xref = NULL, yref = NULL, dataref = NULL, \dots)

\method{print}{dea_congestion}(x, \dots)
}
\arguments{
\item{x, y, data}{Inputs and outputs, in any of the forms accepted by
\code{\link{dea}}. For the \code{print} method, an object of class
\code{"dea_congestion"}.}
\item{congested}{The inputs that may be congesting, by name or position. They
are held at the DMU's own levels by an equality row in the weak program; the
other inputs stay freely disposable. The default, every input, asks whether the
DMU is congested at all; naming one input asks whether that input is the one.}
\item{rts}{\code{"vrs"} or \code{"crs"}, used in both programs.}
\item{peers, scaling}{As in \code{\link{dea_weak}}.}
\item{xref, yref, dataref}{An external reference set, as in \code{\link{dea}}.
It may have a different number of DMUs from the evaluated set.}
\item{\dots}{Ignored by \code{print}; refused by \code{dea_congestion}.}
}
\value{
An object of class \code{c("dea_congestion", "dea")}, with \code{model}
\code{"congestion"} and \code{orientation} \code{"out"}. \code{eff} and
\code{congestion} are both the congestion measure
\eqn{C = \phi_W / \phi_S}, in \eqn{(0, 1]}: 1 means no output is lost to
congestion. Also \code{phi_strong} (\eqn{\phi_S}, the output score from
\code{\link{dea}}), \code{phi_weak} (\eqn{\phi_W}), \code{congested_dmu}
(\eqn{C < 1}), \code{congested} (the names of the inputs held by equality),
\code{efficient} (both scores equal to 1), \code{lambda} and \code{sum_lambda}
from the weak program, and \code{status} and \code{strong_status}.
}
\details{
For DMU \eqn{o},
\deqn{\phi_S = \max \phi \;\; \mathrm{s.t.} \;\; X\lambda \le x_o, \; Y\lambda \ge \phi y_o}
\deqn{\phi_W = \max \phi \;\; \mathrm{s.t.} \;\; X^F\lambda \le x^F_o, \; X^C\lambda = x^C_o, \; Y\lambda \ge \phi y_o}
with \eqn{\sum\lambda = 1} under \code{"vrs"}, where \eqn{X^C} are the
\code{congested} inputs and \eqn{X^F} the rest. The weak program is a smaller
technology, so \eqn{\phi_W \le \phi_S} always, and
\deqn{\phi_S = \phi_W \times \frac{1}{C}}
splits the output shortfall exactly into technical inefficiency that remains
once congestion is allowed for (\eqn{\phi_W}) and the part due to congestion.
A DMU with \eqn{C < 1} could reach \eqn{1/C} times more output on the
ordinary frontier, which may idle some of the congested input, than on the
frontier that must use all of it.

The equality row is the same weak-disposability row that
\code{\link{dea_weak}} puts on a bad output, and the weak program is solved by
\code{dea_weak}'s solver with the congested inputs in the bad block and the
direction \eqn{(0, y_o, 0)}, so its \eqn{\beta} is \eqn{\phi_W - 1}.

Scores within \code{1e-9} of 1 are set to 1, so that \code{congested_dmu} is not
triggered by solver rounding.

\strong{An external reference set can leave the weak program infeasible.} Under
\code{"vrs"} a DMU whose congested inputs lie outside the range of the
reference set's has no convex combination matching them exactly. That DMU's
\eqn{\phi_W} and \eqn{C} are \code{NA} with \code{status} 2, and a warning
names it. With the DMU's own sample as reference the program is always
feasible, since the DMU can match itself.

\eqn{C} is not an efficiency score, and an inefficient DMU can have
\eqn{C = 1}, so \code{\link{efficiency}(fit, "score")} refuses;
\code{1 / fit$phi_strong} and \code{1 / fit$phi_weak} are the two efficiency
scores. \code{slacks()} has no meaning here and says so; \code{fitted()} gives the weak
projection, inputs unchanged and outputs times \eqn{\phi_W}.
}
\section{Congestion is found where there is none}{
The measure compares two frontiers estimated from the same finite sample, and
the frontier with the equality row is estimated from far fewer feasible
combinations. On \code{\link{dea_sim}} data, whose data-generating process has
no congestion at all, the default call (every input congested, \code{"vrs"})
reports \eqn{C < 1} for a sizeable share of DMUs. On 100 seeds at each size
(standard errors of the shares 0.2 to 1.0 points):
\tabular{lrrrrr}{
inputs \tab \eqn{n} \tab mean \eqn{C} \tab share with \eqn{C < 1} \tab smallest \eqn{C}, typical sample \tab smallest \eqn{C}, any \cr
1 \tab 50 \tab 0.994 \tab 7.1\% \tab 0.83 \tab 0.19 \cr
1 \tab 200 \tab 0.998 \tab 3.1\% \tab 0.84 \tab 0.18 \cr
1 \tab 800 \tab 0.999 \tab 1.7\% \tab 0.83 \tab 0.26 \cr
2 \tab 50 \tab 0.973 \tab 23\% \tab 0.52 \tab 0.11 \cr
2 \tab 200 \tab 0.988 \tab 14\% \tab 0.51 \tab 0.10 \cr
2 \tab 800 \tab 0.995 \tab 8.3\% \tab 0.47 \tab 0.22
}
\dQuote{Typical sample} is the median over the seeds of each sample's smallest
\eqn{C}; \dQuote{any} is the smallest in all 100. The script is
\code{tools/merge_congestion_null.R} in the package's development repository.
The mean goes to 1 as \eqn{n} grows, as it should, but slowly, and a few DMUs at
the edge of the input range can show large spurious congestion at any sample
size. A finding of congestion for a handful of DMUs is therefore weak evidence
by itself; one that holds for a named input across much of the sample is
stronger.
}
\section{The form used}{
Fare, Grosskopf and Lovell also wrote weak disposability of inputs with a scaling
factor, \eqn{X^C\lambda = \sigma x^C_o} with \eqn{0 < \sigma \le 1}. The plain
equality above (\eqn{\sigma = 1}) is the form the later literature usually
presents as their approach, and is the one implemented. The two can differ, and
other congestion measures (Cooper, Thompson and Thrall's slack-based approach
among them) are not offered here.
}
\references{
Fare, R., Grosskopf, S. and Lovell, C. A. K. (1985). \emph{The Measurement of
Efficiency of Production}. Boston: Kluwer-Nijhoff.

Fare, R., Grosskopf, S. and Lovell, C. A. K. (1994). \emph{Production
Frontiers}. Cambridge: Cambridge University Press.
}
\seealso{\code{\link{dea_weak}} for the same equality row on a bad output,
\code{\link{dea}} for the strong score.}
\examples{
## One input, one output: past x = 3, more input gives less output.
x <- c(1, 2, 3, 4, 5)
y <- c(1, 3, 4, 3, 2)
cg <- suppressWarnings(dea_congestion(x, y))
cg
## DMUs 4 and 5 reach 4/3 and 2 times their output on the ordinary frontier,
## by idling input, and are efficient once they must use all of it.
cbind(strong = cg$phi_strong, weak = cg$phi_weak, C = cg$eff)

## Which of two inputs is congesting? dea_sim() data have no congestion, so
## these counts are the spurious rate described in the section above.
set.seed(3)
d <- dea_sim(60, 2, 1)
cg1 <- dea_congestion(d$x, d$y, congested = 1)
cg2 <- dea_congestion(d$x, d$y, congested = 2)
c(input1 = sum(cg1$congested_dmu), input2 = sum(cg2$congested_dmu))
}
