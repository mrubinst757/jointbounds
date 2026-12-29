\name{l2_sensitivity_grid}
\alias{l2_sensitivity_grid}
\alias{print.jointbounds_l2_grid}
\title{Continuous-outcome L2 sensitivity surfaces and tipping frontiers}
\usage{
l2_sensitivity_grid (data, Y, A, C, X, grid, delta = c(1, 1), model = c("net", "separated"), method = c("both",
    "cs", "sharp"), folds = 5L, nuisance_method = c("SuperLearner", "glm"), sl_lib_prop = sl_libs,
    sl_lib_miss = sl_libs, sl_lib_outcome = sl_libs, basis = NULL, seed = 1L, control = list(),
    diagnostic_control = list(), sl_libs = "SL.glm", propensity_clip = clip, response_clip = clip,
    clip = 1e-04, cs_center = FALSE, mass_balance = TRUE)

\method{print}{jointbounds_l2_grid}(x, ...)

l2_tipping_frontier(x, threshold = 0, endpoint = c("both", "lower", "upper"), plot = FALSE)

\method{plot}{jointbounds_l2_frontier}(x, ...)
}
\arguments{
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
\examples{
d <- simulate_l2_data(300, seed = 2)
g <- expand.grid(delta_R = c(0, .2), delta_A = c(0, .1))
s <- l2_sensitivity_grid(d, "Y", "A", "C", c("X1", "X2"),
  grid = g, delta = .5, method = "cs", folds = 2)
f <- l2_tipping_frontier(s)
if (any(f$tipped_on_grid)) plot(f)
}
