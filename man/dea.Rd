\name{dea}
\alias{dea}
\title{Radial technical efficiency}
\description{
Debreu-Farrell radial efficiency by data envelopment analysis, under any of
five returns-to-scale assumptions and either orientation, with optional
second-stage slacks and Andersen-Petersen super-efficiency.
}
\usage{
dea(x, y, data = NULL,
    rts = c("vrs", "crs", "nirs", "ndrs", "fdh"),
    orientation = c("in", "out"),
    slack = TRUE, super = FALSE, multipliers = FALSE,
    peers = TRUE, scaling = TRUE,
    xref = NULL, yref = NULL, dataref = NULL, \dots)
}
\arguments{
\item{x}{Inputs, one row per decision-making unit (DMU) and one column per
input. A matrix, a data frame, or a numeric vector for a single input. With
\code{data} supplied it may instead be a character vector of column names or a
one-sided formula such as \code{~ labour + capital}.}
\item{y}{Outputs, in the same forms as \code{x}.}
\item{data}{Optional data frame holding the columns named by \code{x} and
\code{y}.}
\item{rts}{Returns to scale, i.e. the restriction placed on the intensity
weights:
\describe{
  \item{\code{"vrs"}}{variable, \eqn{\sum\lambda = 1}; the BCC model of Banker,
  Charnes and Cooper (1984). The default.}
  \item{\code{"crs"}}{constant, \eqn{\lambda} unrestricted; the CCR model of
  Charnes, Cooper and Rhodes (1978).}
  \item{\code{"nirs"}}{non-increasing, \eqn{\sum\lambda \le 1}.}
  \item{\code{"ndrs"}}{non-decreasing, \eqn{\sum\lambda \ge 1}.}
  \item{\code{"fdh"}}{free disposal hull, \eqn{\lambda} binary; drops convexity
  altogether (Deprins, Simar and Tulkens 1984).}
}
Matching ignores case, and \code{"drs"}/\code{"irs"} are accepted as aliases
for \code{"nirs"}/\code{"ndrs"}, which is how \pkg{Benchmarking} spells them.}
\item{orientation}{\code{"in"} contracts inputs at fixed output and returns
\eqn{\theta \in (0, 1]}; \code{"out"} expands outputs at fixed input and
returns \eqn{\phi \ge 1}. Both equal 1 on the frontier. Use
\code{\link{efficiency}(fit, "score")} to put either on a common \eqn{(0, 1]}
scale.}
\item{slack}{Run the second-stage slack-maximizing program. Its cost is small
-- the constraint matrix does not depend on the DMU -- and without it the
\code{efficient} component reports radial efficiency rather than
Pareto-Koopmans efficiency. See \sQuote{Details}.}
\item{super}{Andersen-Petersen (1993) super-efficiency: score each DMU against
a technology it is excluded from, which breaks the ties among the efficient
units. See \sQuote{Details} for the infeasibility that comes with it.}
\item{multipliers}{Also solve the \emph{multiplier} (dual) program at each
DMU and return the optimal weights \eqn{v} on the inputs, \eqn{u} on the
outputs and the returns-to-scale intercept \eqn{u_0}. Off by default because
it is a second linear program per DMU and most callers want the score, which
strong duality makes identical either way. Not available for
\code{rts = "fdh"}, which is not convex and so has no multiplier form. See
\sQuote{Details} and \code{\link{multipliers}}.}
\item{peers}{Keep the \eqn{n \times n} matrix of intensity weights. Set
\code{FALSE} for large samples, where it is the dominant memory cost.}
\item{scaling}{Rescale every input and output column to mean one before
solving. Radial efficiency is invariant to the units of each variable, so this
changes no answer and conditions the linear program considerably better;
slacks are returned in the original units either way.}
\item{xref, yref}{An explicit reference technology: the DMUs that SPAN the
frontier, where \code{x} and \code{y} are the DMUs SCORED against it. Both must
be given together. Default \code{NULL} uses \code{x} and \code{y} themselves,
which is ordinary DEA. Columns are matched to \code{x} and \code{y} by name
when their names are the same variables in another order, and by position
when they share no names.}
\item{dataref}{Data frame for \code{xref}/\code{yref} when those are given as
names or formulas. Defaults to \code{data}.}
\item{\dots}{Not used. Present only so that arguments written for another DEA package -- \code{RTS}, \code{ORIENTATION}, \code{SLACK}, \code{DUAL}, \code{DIRECT}, \code{XREF} from \pkg{Benchmarking}, \code{model} from \pkg{rDEA}, \code{maxslack} or \code{dmu_ref} from \pkg{deaR} -- stop with an error that gives this package's spelling, rather than R's bare \dQuote{unused argument}.}
}
\value{
An object of class \code{"dea"}: a list whose components are
\item{eff}{Named numeric vector of efficiency scores, on the orientation's own
scale.}
\item{model, rts, orientation, super}{The specification, as resolved.}
\item{lambda}{Matrix of intensity weights, evaluated DMUs by reference DMUs, or
\code{NULL} when \code{peers = FALSE}.}
\item{sum_lambda}{Row sums of \code{lambda} from the first-stage program.}
\item{slack_x, slack_y}{Input and output slacks in the original units, or
\code{NULL} when \code{slack = FALSE}.}
\item{efficient}{Logical. Pareto-Koopmans efficiency when slacks were computed
-- on the frontier radially AND with no slack left -- and radial efficiency
otherwise. Under \code{super = TRUE}, where no slacks are computed, it is the
radial judgement on the super-efficiency scale (\code{eff >= 1} input-oriented,
\code{eff <= 1} output-oriented), and \code{TRUE} where the program is
infeasible, which there only an efficient DMU can be.}
\item{status}{Per-DMU solver code: 0 an optimal solve, 2 an infeasible
program, anything else a numerical failure. The three call for different
responses -- nothing, a statement about the data, and a conditioning problem --
and DMUs that are not solved are reported as \code{NA} with a warning saying
which of the three it was. Under \code{rts = "fdh"} no linear program is
solved, but the codes mean the same thing: a DMU with no dominating peer is
reported as 2, so the field can be read the same way across every technology.}
\item{mult_status}{The same, for the multiplier (dual) program, and present
only when \code{multipliers = TRUE}. It is a \emph{separate} field because it
can differ from \code{status}: the two are different linear programs, and a
DMU whose score solved can still have weights that did not. Failures are
reported with their own warning.

The codes do not mean quite what they mean for the envelopment program. If
that program is feasible and bounded then strong duality makes its dual
feasible and bounded too, so an infeasible dual is a contradiction rather than
a statement about the data --- which is why the dual is retried on a fresh
program where the envelopment sweep would not bother. The converse case is
ordinary: under \code{super = TRUE} an infeasible envelopment program has an
unbounded dual, and both are reported, one as \code{NA} score and the other as
\code{NA} weights.}
\item{v, u, u0}{With \code{multipliers = TRUE}, the optimal weights of the
multiplier program: \code{v} and \code{u} are matrices with one row per
evaluated DMU and one column per input or output, and \code{u0} is a named
vector, or \code{NULL} under \code{rts = "crs"}, which has no intercept. All
three are \code{NULL} when \code{multipliers = FALSE}. \code{\link{multipliers}}
returns them as one matrix.}
\item{multipliers, slack, scaling}{The arguments of those names, as given.
\code{multipliers} is a logical flag, not the weights.}
\item{dmu, ref}{Character labels of the evaluated and the reference DMUs: their
row names, or their row numbers where the data have none. \code{\link{peers}}
uses the same labels.}
\item{self_ref}{\code{TRUE} when the DMUs were scored against themselves,
\code{FALSE} when \code{xref} and \code{yref} gave another reference set.}
\item{x, y, xref, yref}{The data, as coerced.}
\item{n, nref, p, q}{Counts of evaluated DMUs, reference DMUs, inputs and
outputs.}
\item{total_time}{Elapsed seconds.}
\item{call}{The matched call.}
}
\details{
\strong{The radial score is not the whole story.} A DMU projected onto a
vertical or horizontal face of the frontier is radially efficient and still
dominated: some input can be cut further without giving up any output. The
second stage maximizes total slack at the radial projection, and
\code{efficient} combines the two into the Pareto-Koopmans judgement. Where the
two differ, \code{print()} says so. \code{\link{dea_sbm}} builds the same
judgement into a single number.

\strong{Peer sets are not unique.} These linear programs frequently have
multiple optima, so \code{lambda} is one valid set of benchmarks rather than
the set. Efficiency scores are unique; the weights that achieve them generally
are not, and no DEA package can make them so.

\strong{Super-efficiency and infeasibility.} Removing a DMU from its own
reference set can leave the program with no solution at all: under
\code{"vrs"}, \code{"nirs"} or \code{"ndrs"} a DMU at the edge of the input
space may have no other unit able to dominate it. \code{eff} is \code{NA}
there. That is the correct answer and not a numerical failure -- a package
that returns a large finite number instead is reporting something the model
does not define. Infeasibility cannot occur for input-oriented \code{"crs"}.

\strong{The curse of dimensionality.} DEA is consistent but converges slowly,
at a rate that worsens with every variable added: see \code{\link{dea_rate}}.
With \eqn{n < 3(p+q)} most DMUs are efficient by dimension alone and
\code{dea()} warns.

\strong{Sampling variation.} Because the frontier is spanned by the observed
DMUs it lies inside the true one, so every score is biased toward 1. See
\code{\link{dea_boot}} for the bias correction and confidence intervals.
}
\section{Negative data}{
Under \code{rts = "vrs"} or \code{"fdh"} the radial score does not change when a
constant is added to every DMU's value of a variable it holds fixed: the outputs
in input orientation, the inputs in output orientation (Ali and Seiford 1990).
Negative values in those variables are therefore accepted. They are shifted,
for the reference set and the evaluated DMUs alike, so that each such column's
smallest value is 1, and the programs are solved on the shifted copy; the fit
keeps the original data, so \code{fitted()} and the slacks are in the caller's
units, and \code{translated} is \code{TRUE}. Under the other technologies, and
in the scaled variables, negative values are refused. On such a fit
\code{multipliers = TRUE} is refused, because the intercept would refer to the
shifted variables, and so are \code{\link{dea_boot}}, \code{\link{dea_subsample}},
\code{\link{dea_ladder}} and \code{\link{dea_reg}}, which re-solve from the
stored data; shifting the variable before calling them gives the same scores.
}
\references{
Ali, A. I. and Seiford, L. M. (1990). Translation invariance in data
envelopment analysis. \emph{Operations Research Letters} 9, 403--405.

Andersen, P. and Petersen, N. C. (1993). A procedure for ranking efficient
units in data envelopment analysis. \emph{Management Science} 39, 1261--1264.

Banker, R. D., Charnes, A. and Cooper, W. W. (1984). Some models for estimating
technical and scale inefficiencies in data envelopment analysis.
\emph{Management Science} 30, 1078--1092.

Charnes, A., Cooper, W. W. and Rhodes, E. (1978). Measuring the efficiency of
decision making units. \emph{European Journal of Operational Research} 2,
429--444.

Deprins, D., Simar, L. and Tulkens, H. (1984). Measuring labor-efficiency in
post offices. In M. Marchand, P. Pestieau and H. Tulkens (eds),
\emph{The Performance of Public Enterprises}. North-Holland.
}
\seealso{\code{\link{dea_sbm}}, \code{\link{dea_ddf}}, \code{\link{dea_rts}},
\code{\link{dea_boot}}, \code{\link{efficiency}}, \code{\link{dea_sim}}}
\examples{
sim <- dea_sim(60, p = 2, q = 1, seed = 1)

fit <- dea(sim$x, sim$y, rts = "vrs", orientation = "in")
fit
head(efficiency(fit))
head(peers(fit))

## The weights behind each score, from the multiplier program.
head(multipliers(dea(sim$x, sim$y, rts = "vrs", multipliers = TRUE)))

## The same call from a data frame, naming columns.
d <- sim$data
dea(x = c("x1", "x2"), y = "y1", data = d, rts = "crs")

## Score one group against another group's frontier.
dea(sim$x[1:10, ], sim$y[1:10, , drop = FALSE], rts = "vrs",
    xref = sim$x[11:60, ], yref = sim$y[11:60, , drop = FALSE])
}
