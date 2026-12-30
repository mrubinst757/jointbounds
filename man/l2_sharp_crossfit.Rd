\name{l2_sharp_crossfit}
\alias{l2_sharp_crossfit}
\title{Cross-fitted plug-in and doubly robust sharp L2 endpoints}
\usage{
l2_sharp_crossfit (data, Y, A, C, X, delta = c(1, 1), delta_R = c(0.2, 0.2), delta_A = c(0.2, 0.2),
    delta_M = delta_R, model = c("net", "separated"), folds = 5L, basis = NULL, nuisance_method = c("SuperLearner",
        "glm"), sl_lib_prop = sl_libs, sl_lib_miss = sl_libs, sl_lib_outcome = sl_libs, seed = 1L,
    control = list(), diagnostic_control = list(), conf_level = 0.95, boundary_tol = 1e-07,
    nuisance_source = c("estimated", "oracle_error"), nuisance_error_rate = 0.25, nuisance_error_scale = 1,
    nuisance_error_sign = c(e = 1, rho = -1, regression = 1), delta_K = NULL, propensity_clip = clip,
    sl_libs = "SL.glm", response_clip = clip, clip = 1e-04, nuisance_fit = NULL, learner_fallback = c("error", "glm"),
    sl_lib_second_stage = NULL, second_stage_method = NULL, mass_balance = TRUE,
    solver = c("positive", "primal_dual"))
}
\arguments{
  \item{solver}{The default \code{"positive"} uses the restricted dual.
  For sharp bounds in the net model, \code{"primal_dual"} solves the
  empirical primal and dual with ECOSolveR and Matrix. It permits zero
  budget prices. Only \code{control$maxit} applies. Incompatible with
  \code{saturation_tol}.}
  \item{mass_balance}{For sieve fits, enforce the additional balance equation
  \eqn{E[(1-e_a)(L-M)]=0} and normalize respondent weights within each
  arm. The equation is omitted when implied by existing constraints.
  Set to \code{FALSE} for the legacy fit. CS bounds are unchanged.}
\item{learner_fallback}{On SuperLearner failure, stop with the original error by default (\code{"error"}). The explicit \code{"glm"} option permits a substitute GLM with a warning. Initial-fit reuse inherits its saved policy. Older caches default to error for new regressions; cached predictions are not recomputed. The legacy benchmark strategy supports error only.}
\item{nuisance_fit}{Reusable output from \code{l2_initial_fit()}. Supplies cached structural predictions, folds, seed, structural learners, and clipping. Requires the same ordered data. Sharp estimation requires the three-way strategy. Dual fitting and second-stage regressions still run separately.}
\item{clip}{Common two-sided clipping threshold, default 1e-4. Probabilities are restricted to [clip, 1-clip]; no observations are removed.}
\item{propensity_clip, response_clip}{Overrides for treatment and response probabilities. Both must be finite scalars strictly between zero and 0.5. Reused reference fits supply both settings; older fits use response clipping at 1e-4.}

\item{sl_libs}{Common SuperLearner library for all nuisance regressions. Model-specific \code{sl_lib_prop}, \code{sl_lib_miss}, and \code{sl_lib_outcome} override it.}

\item{sl_lib_second_stage}{Optional SuperLearner library for the conditional dual-loss and derivative regressions. With a cached \code{nuisance_fit}, an explicitly supplied \code{sl_lib_second_stage}, \code{sl_lib_outcome}, or \code{sl_libs} controls these newly fitted regressions; otherwise the cached outcome library is used.}

\item{second_stage_method}{Optional \code{"SuperLearner"} or \code{"glm"} method for the newly fitted conditional dual-loss and derivative regressions. It defaults to the structural nuisance method, including the cached method.}

  \item{data, Y, A, C, X, delta, delta_R, delta_A, delta_K, delta_M, model, basis,
  nuisance_method, sl_lib_prop, sl_lib_miss, sl_lib_outcome, seed, control,
  diagnostic_control}{As
  in \code{l2_bounds()}. Both the separated and reduced-form net-M models are
  supported.}
  \item{folds}{Number of cross-fitting folds when nuisances are fitted. At
  least three are used so structural nuisance and dual fitting, pseudo-outcome
  regression, and final score evaluation use disjoint observations. This
  argument is ignored in controlled-error simulations, which fit no regressions.}
  \item{conf_level}{Wald confidence level.}
  \item{boundary_tol}{Tolerance for declaring the mixture lower envelope active.}
  \item{nuisance_source}{Use cross-fitted nuisance models, or directly
  construct nuisance estimates by adding controlled errors to known DGP
  functions. The latter requires simulated DGP columns and uses no sample
  splitting.}
  \item{nuisance_error_rate}{Exponent alpha in the error magnitude
  \eqn{n^{-\alpha}}. Set this to zero for fixed misspecification.}
  \item{nuisance_error_scale}{Scalar or named vector with entries \code{e},
  \code{rho}, \code{mu}, and \code{regression}; the last controls errors in the
  conditional loss and derivative regressions. A legacy three-entry vector
  uses the regression magnitude for \code{mu}.}
  \item{nuisance_error_sign}{Independently configurable signs, each equal to
  -1 or 1, for the \code{e}, \code{rho}, \code{mu}, and \code{regression} errors.}
}
\value{The \code{influence_covariance} and \code{estimate_covariance} lists contain joint lower/upper covariance matrices by estimator; the latter divides by the sample size. A list containing arm and ATE endpoint estimates, standard errors,
confidence intervals, outward identified-set intervals, influence scores,
fold identifiers, an endpoint-by-fold diagnostic table, a consolidated
diagnostic summary, and the original nested dual and active-set diagnostics.
For simulated DGP data,
\code{true_eif} uses exact
sampling scores and quadrature-based conditional EIF regressions.}
\description{
Fits the empirical sieve dual on training folds and evaluates it on held-out
folds. The plug-in estimator uses inverse respondent weights. The augmented
estimator estimates the conditional dual-loss regression and the conditional
derivative regressions for the structural propensity and response probability.
The response derivative includes the KKT multiplier when the moving mixture
lower envelope binds.
In controlled-error simulations, the dual solution and \eqn{H} are recomputed
from perturbed structural nuisances, while the conditional loss and derivative
regressions are separately perturbed around their DGP values.
}
\details{
Double robustness applies to evaluation of a fixed correctly specified dual
loss: either its conditional respondent-law regression or the respondent
sampling score must be consistently estimated. It does not protect against an
inconsistent dual optimizer or inconsistent structural nuisance values inside
the dual loss. Wald intervals also require a unique regular optimizer and a
stable active set.
For root-n inference the manuscript requires the second-order products
\eqn{r_m r_\gamma + r_\gamma(r_e+r_\rho) + r_e r_{d_e} +
r_\rho r_{d_\rho} + r_e^2 + r_\rho^2 + r_e r_\rho = o_p(n^{-1/2})},
together with dual excess risk and numerical primal--dual gap of
\eqn{o_p(n^{-1/2})}. Uniform \eqn{o_p(n^{-1/4})} nuisance rates are sufficient
but not necessary.
}
\examples{
d <- simulate_l2_data(400, seed = 2)
fit <- l2_sharp_crossfit(d, "Y", "A", "C", c("X1", "X2"),
  delta = .5, delta_R = .2, delta_A = .1, folds = 2,
  nuisance_method = "glm", control = list(maxit = 200))
fit$ate
}

\section{Primal-dual inference}{
The general solver recovers held-out tilts by stationarity. On flat
directions it uses a weighted least squares projection of the training
excess over the pointwise floor on the balance basis among tied rows.
The predicted excess is nonnegative and vanishes away from ties.
Regular inference requires consistent fitted scores, the primal-dual
product rates and a common derivative across relevant optimal solutions.
Inspect the fold diagnostics including \code{complementarity_M} and
\code{complementarity_K} (absolute shadow price times unused squared
budget). Treat \code{allocation_sensitive}, \code{budget_transition}
and \code{heldout_dual_violation} as warnings against relying on Wald
or multiplier intervals without further checks.}
\section{Sparse derivative regressions}{
If SuperLearner gives every
learner zero weight, the surviving requested member with the smallest
internal cross-validation error is used with a warning and status
\code{best_cv_member}. No additional learner is introduced.
Set \code{options(jointbounds.zero_ensemble = "error")} to require
a hard stop instead. See \code{y_nonzero} in the learner diagnostics.}
\section{Predictor diagnostics}{
The \code{predictor_diagnostics} table records training-set design checks,
including context (fold, model and arm where applicable), training size,
design rank, constant predictors, duplicate columns, and a representative
set of linearly dependent design columns. \code{status} is \code{ok},
\code{redundant}, or \code{unchecked}. Factor predictors are contrast-coded;
single-observed-level factors are separately flagged. Numerical rank is
checked after column scaling with QR tolerance 1e-7.

Checks run before each nuisance fit and on the actual screened training subsets
used by SL.glm inside SuperLearner. Sharp and CS fits include pseudo-outcome
regressions; sensitivity-band tables include the grid index. Reused caches
carry previously computed structural diagnostics and must be rebuilt if they
predate this feature. Checks issue warnings but do not remove predictors or
alter estimates. They do not establish absence of separation or reliability
of every prediction. One possible redundant column set is reported; the choice
can depend on column order. Older plug-in fitting paths report warnings but do
not expose this combined table.
}
