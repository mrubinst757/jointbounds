\name{l2_sensitivity_grid}
\alias{l2_sensitivity_grid}
\alias{print.jointbounds_l2_grid}
\title{Continuous-outcome L2 sensitivity surfaces and tipping frontiers}
\usage{
l2_sensitivity_grid (data, Y, A, C, X, grid, delta = c(1, 1), model = c("net", "separated"), method = c("both",
    "cs", "sharp"), folds = 5L, nuisance_method = c("SuperLearner", "glm"), sl_lib_prop = sl_libs,
    sl_lib_miss = sl_libs, sl_lib_outcome = sl_libs, basis = NULL, seed = 1L, control = list(),
    diagnostic_control = list(), sl_libs = "SL.glm", propensity_clip = clip, response_clip = clip,
    clip = 1e-04, cs_center = FALSE, mass_balance = TRUE, saturation_tol = NULL,
    solver = c("positive", "primal_dual"))

\method{print}{jointbounds_l2_grid}(x, ...)

l2_tipping_frontier(x, threshold = 0, endpoint = c("both", "lower", "upper"), plot = FALSE)

\method{plot}{jointbounds_l2_frontier}(x, ...)
}
\arguments{
  \item{solver}{The default \code{"positive"} uses the restricted dual.
  For sharp bounds in the net model, \code{"primal_dual"} solves the
  empirical primal and dual with ECOSolveR and Matrix. It permits zero
  budget prices. Only \code{control$maxit} applies. Incompatible with
  \code{saturation_tol}.}
  \item{saturation_tol}{Optional nonnegative absolute tolerance per ATE
  endpoint in outcome units. \code{NULL} disables reuse (default).
  Use zero for exact plateaus only. Requires the net model, mass balance,
  and \code{method = "sharp"} or \code{"both"}.}
  \item{mass_balance}{For sieve fits, enforce the additional balance equation
  \eqn{E[(1-e_a)(L-M)]=0} and normalize respondent weights within each
  arm. The equation is omitted when implied by existing constraints.
  Set to \code{FALSE} for the legacy fit. CS bounds are unchanged.}
  \item{cs_center}{The default uses the uncentered fourth moment. Set \code{TRUE} to center squared residuals by their conditional mean. This can tighten the population bound but may increase truncation of estimated interaction moments.}
\item{clip}{Common two-sided clipping threshold, default 1e-4. Probabilities are restricted to [clip, 1-clip]; no observations are removed.}
\item{propensity_clip, response_clip}{Overrides for treatment and response probabilities. Both must be finite scalars strictly between zero and 0.5. Reused reference fits supply both settings; older fits use response clipping at 1e-4.}

\item{sl_libs}{Common SuperLearner library for all nuisance regressions. Model-specific \code{sl_lib_prop}, \code{sl_lib_miss}, and \code{sl_lib_outcome} override it.}
  \item{data, Y, A, C, X, delta, model, method, folds, nuisance_method, sl_lib_prop, sl_lib_miss, sl_lib_outcome, basis, seed, control, diagnostic_control}{As in \code{l2_bounds()}.}
  \item{grid}{Data frame containing delta_M and delta_K for the primary net model, or delta_R and delta_K for the separated model. Legacy delta_A is accepted. Arm-specific columns may use suffixes _0 and _1.}
  \item{x}{A grid object or its results data frame.}
  \item{threshold}{Null threshold defining the tipping frontier.}
  \item{endpoint}{Both endpoint inequalities by default; use lower or upper for an explicitly one-sided crossing.}
  \item{plot}{Draw the frontier before returning it.}
  \item{...}{Additional base-graphics arguments.}
}
\value{\code{l2_sensitivity_grid()} returns a grid object with results,
endpoint diagnostics for every sharp fit, one diagnostic summary row per grid
pair, and the raw nested diagnostics. \code{l2_tipping_frontier()} returns a
plot-ready frontier data frame.}
\description{Evaluates arm and ATE bounds over a two-dimensional sensitivity
grid and extracts the first threshold crossing, using linear interpolation
between adjacent grid points. Interpolation is descriptive; use \code{l2_tipping_band()} for finite-grid confidence limits. Sharp-solver diagnostics are retained separately
for every radius pair; if anything is flagged, one consolidated warning lists
the affected grid IDs. Groups that do not cross are explicitly marked.}
\details{
With \code{saturation_tol} enabled the grid fixes one set of nuisances,
weights and basis functions. It considers larger radii along one axis
at a time, with the other arm-specific radius held fixed, and returns
the original row order. It checks the lower and upper endpoints of
each arm separately. A zero radius fixes a tilt and its placeholder
multiplier cannot establish saturation.

An analytic check assigns the available mass to the most favorable
observed outcomes within balance groups. If this is feasible and
attains the outcome bound implied by the pointwise floor and total
mass, larger positive budgets on the same axis give the same endpoint.
This sufficient check can miss plateaus. Otherwise the usual solver
runs, with one retry for flagged fits. Warnings alone never justify reuse.

For positive tolerance the solver may also reuse a diagnostic-passing
dual fit. A feasible comparison tilt is obtained by projecting onto the
balance restrictions and shrinking toward one to meet both budgets.
For squared radii \eqn{b' > b}, the numerical bound on the signed
endpoint error is the dual minus feasible primal value at \eqn{b}, plus
\eqn{\lambda(b'-b)}. Each arm gets half the tolerance. The reported
value uses the dual evaluated at the new budget, including this outward
adjustment. Balance and feasibility checks are subject to floating-point
precision. If the check fails, the grid solves the point separately.

The optional \code{saturation} table records arm, endpoint, ATE endpoint,
source grid ID, axis, error bound and retry status. The four kinds are
\code{optimized} (solver run), \code{analytic} (attained upper limit on the
signed value), \code{exact} (constant extension), and \code{bounded}
(dual extension within tolerance). The ordinary diagnostic table only
contains numerical fits. The results columns \code{lower_extrapolated}
and \code{upper_extrapolated} mark reuse in either contributing arm.
The corresponding \code{lower_reuse_error} and \code{upper_reuse_error}
sum bounds for the reused terms only. They exclude solver error from
other terms and all sampling uncertainty. Inference, CS bounds and
one-step scores are never extrapolated.
}
\examples{
d <- simulate_l2_data(300, seed = 2)
g <- expand.grid(delta_R = c(0, .2), delta_A = c(0, .1))
s <- l2_sensitivity_grid(d, "Y", "A", "C", c("X1", "X2"),
  grid = g, delta = .5, method = "cs", folds = 2)
f <- l2_tipping_frontier(s)
if (any(f$tipped_on_grid)) plot(f)
}
