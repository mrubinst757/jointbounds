# jointbounds

`jointbounds` bounds causal effects under joint sensitivity to informative
missingness and unmeasured confounding. It implements the methods in *Joint
Distributional Sensitivity Analysis for Unmeasured Confounding and Mixed
Informative Missingness* and retains the original mixed-missingness methods of
*Bounding causal effects with an unknown mixture of informative and
non-informative missingness* (https://arxiv.org/pdf/2411.16902).

> **`jointbounds` supersedes `marbounds`.** All `marbounds` functionality is
> included here, and `marbounds` will not receive further development.

### Migrating from marbounds

- Replace `library(marbounds)` with `library(jointbounds)`, and
  `marbounds::f()` with `jointbounds::f()`.
- Exported function names and arguments are unchanged. For example,
  `mar_bounds()`, `generate_ate()`, `multiplier_bootstrap_grid()` and the
  `l2_*()` functions all work as before.
- S3 classes are renamed from `marbounds_*` to `jointbounds_*`; for example,
  `marbounds_l2` becomes `jointbounds_l2`. Update any code that calls
  `inherits()` on the old class names.
- Version 0.4.0 fixes several bugs from `marbounds` 0.3.0 that can change
  numerical results. Among them, the default binary analyses previously used
  marginal-mean nuisances. See [NEWS.md](NEWS.md).

## Key features

- **Generic data interface**: Provide a `data.frame` with columns for outcome `Y`, treatment `A`, missingness indicator `C`, and covariates `X`.
- **Nuisance estimation**: SuperLearner with user-specified libraries and V-fold cross-fitting for propensity score, missingness probabilities, and outcome regressions.
- **Point-identified ATE**: Cross-fitted AIPW estimation and Wald inference under MAR and no unmeasured confounding via `generate_ate()`.
- **User-specified estimand**: Average treatment effect (ATE), composite ATE (Ψ₁), or separable direct effect (Ψ₂).
- **User-specified assumptions**: General bounds, bounded proportion of informative missingness (δ), monotonicity (positive/negative), bounded outcome risk (τ), or point identification under known sensitivity parameters.
- **Multiplier bootstrap**: Simultaneous inference over a grid of sensitivity parameters via multiplier bootstrap.
- **Continuous outcomes**:
  - **Bounds**: global L2 Cauchy--Schwarz bounds, empirical sharp sieve-dual
    bounds with cross-fitted EIF inference, and reduced-form net-missingness
    (`model = "net"`) and prevalence--severity (`model = "separated"`)
    models.
  - **L-infinity comparisons** (`l2_linf_bounds()`): sign-aware Hölder outer
    bounds and sharp-sieve LP bounds. These are plug-in estimates without
    inference: the sharp LP is inverse-probability weighted, and neither
    interval has a doubly robust estimator.
  - **Uncertainty**: multiplier simultaneous bands and bootstrap uncertainty.
  - **Sensitivity and calibration**: sensitivity surfaces, tipping frontiers,
    and covariate-omission calibration frontiers.

The continuous module defaults to cross-fitted SuperLearner nuisance models.
Its `sharp` method is an empirical conditional-normalization sieve-dual
optimization; it is not an alias for the CS method.
See [THEORY_AUDIT.md](THEORY_AUDIT.md) for a formula-by-formula map from the
companion manuscript to the exported functions and the remaining nonregular or
theoretical-only cases.

## Installation

Install the current development version from GitHub:

```r
remotes::install_github("mrubinst757/jointbounds")
```

The legacy `marbounds` release is still on R-universe
(`install.packages("marbounds", repos = "https://mrubinst757.r-universe.dev")`),
but new work should use `jointbounds`. The two packages can be installed side
by side, but they export the same function names, so attach only one of them.

Requires: `SuperLearner` (and its dependencies).

## Quick example

Install and load the package, then load SuperLearner (required for nuisance estimation). Simulated data: `Y` outcome, `A` treatment, `C` missingness (1 = missing), `X` covariates.

```r
library(jointbounds)
suppressPackageStartupMessages(library(SuperLearner))

n <- 500
set.seed(1)
X <- runif(n, -2, 2)
A <- rbinom(n, 1, plogis(X))
C <- rbinom(n, 1, 0.2 + 0.1 * A)
Y <- ifelse(C == 1, NA, rbinom(n, 1, plogis(0.5 * A + 0.3 * X)))
dat <- data.frame(Y = Y, A = A, C = C, X = X)

# General bounds on ATE (no extra assumptions)
fit <- mar_bounds(dat, Y = "Y", A = "A", C = "C", X = "X",
                  estimand = "ate", assumption = "general",
                  sl_lib_prop = "SL.glm", sl_lib_miss = "SL.glm", sl_lib_outcome = "SL.glm")

fit$result

fit2 <- mar_bounds(dat, Y = "Y", A = "A", C = "C", X = "X",
                   assumption = "bounded_risk",
                   param_grid = list(
                     delta_0u = seq(0.5, 1, 0.1),
                     delta_1u = seq(0.5, 1, 0.1),
                     tau_1 = seq(1.5, 5, 0.5),
                     tau_0 = seq(1.5, 5, 0.5)
                   ),
                   sl_lib = "SL.glm")
# Check the dataframe output
fit2$result
```

When MAR and no unmeasured confounding are maintained, obtain the
point-identified ATE with a cross-fitted doubly robust estimator:

```r
ate_fit <- generate_ate(
  dat, Y = "Y", A = "A", C = "C", X = "X",
  folds = 5, nuisance_method = "SuperLearner"
)
ate_fit$ate
ate_fit$diagnostic_summary
```

## Continuous-outcome L2 example

`simulate_l2_data()` uses Gaussian potential-outcome errors by default, with
configurable finite-eighth-moment t tails, overlap, nonlinear nuisance
functions, missingness prevalence/severity, and concentrated tilts.

```r
dat_cont <- simulate_l2_data(1000, seed = 2026)

# The default DGP has residual confounding. Set confounding_strength = 0 for
# treatment exchangeability given X.
l2_oracle_sensitivity_parameters(dat_cont)

# Select the violated assumptions explicitly:
dat_mar  <- simulate_l2_data(1000, violation = "mar")
dat_nuc  <- simulate_l2_data(1000, violation = "nuc")
dat_both <- simulate_l2_data(1000, violation = "both")

fit_l2 <- l2_bounds(
  dat_cont,
  Y = "Y", A = "A", C = "C", X = c("X1", "X2"),
  delta_M = 0.20,
  delta_K = 0.15,
  method = "both",
  nuisance_method = "SuperLearner",
  return_true_bounds = TRUE
)

fit_l2$ate
fit_l2$diagnostics
fit_l2$true_bounds$cs$ate    # simulation-only oracle CS comparison
fit_l2$true_bounds$sharp$ate # simulation-only oracle sharp-sieve comparison

# Cross-fitted sharp-bound inference. Cyclic three-stage splitting keeps
# structural nuisance/dual fitting, pseudo-outcome regression, and final
# influence-score evaluation on disjoint observations.
fit_cf <- l2_sharp_crossfit(
  dat_cont, "Y", "A", "C", c("X1", "X2"),
  delta_M = 0.20, delta_K = 0.15,
  folds = 5, nuisance_method = "SuperLearner"
)
fit_cf$ate

# The joint framework nests both single-mechanism analyses.
fit_nuc_only <- l2_bounds(
  dat_cont, "Y", "A", "C", c("X1", "X2"),
  delta_M = 0, delta_K = .15, method = "both"
)
fit_mar_only <- l2_bounds(
  dat_cont, "Y", "A", "C", c("X1", "X2"),
  delta_M = .20, delta_K = 0, method = "both"
)

# Monte Carlo comparison of endpoint bias, RMSE, SE calibration, and coverage.
# Supply truth = c(lower = ..., upper = ...) when analytic/reference endpoints
# are available; otherwise a large simulated empirical-sieve reference is used.
sim_cf <- l2_compare_dr_plugin(
  B = 200, n = 1000, truth_n = 30000,
  delta_M = 0.20, delta_K = 0.15,
  nuisance_simulation = "oracle_error",
  nuisance_error_rate = 0.25,
  nuisance_error_scale = c(e = 1, rho = 1, mu = 1, regression = 1),
  nuisance_error_sign = c(e = 1, rho = -1, mu = 1, regression = -1)
)
sim_cf$summary
sim_cf$bound_coverage
sim_cf$oracle_parameters
sim_cf$evaluated_parameters
sim_cf$linf_bounds
sim_cf$linf_sharp_bounds
sim_cf$bound_comparison

# Prespecified paper study (use profile = "fast" before a full run).
design <- l2_simulation_design("fast")
# study <- l2_simulation_study(design, B = 10, truth_n = 2000, folds = 3)
# plot(study, "coverage")

# Separate Monte Carlo assessment of leave-covariate-out AIPW calibration.
# cal_mc <- l2_calibration_simulation(B = 100, n = 1000, truth_n = 30000)

# Compare sharp L2 and CS outer endpoints. The CS rows contain plug-in and EIF
# estimators and are identified by bound_method = "cs".
# sim_cf <- l2_compare_dr_plugin(..., l2_method = "both")

# The summary contains plugin, dr (error-added EIF), and true_eif. In the
# controlled-error mode no regressions are fitted and cross-fitting is not
# used: e, rho, mu, and the second-stage regressions are directly perturbed.

# Set nuisance_error_rate = 0 for fixed misspecification, or use
# nuisance_simulation = "estimated" to refit the requested learners.

# If sensitivity radii are omitted, the simulation defaults to the
# minimal oracle DGP parameters. Use parameter_evaluation = "oracle" to force
# oracle calibration even when sensitivity arguments were also supplied.

# density_ratio_link = "bounded" (the default) gives finite L-infinity
# density-ratio radii. With "linear", active mechanisms have infinite
# L-infinity radii and the corresponding outer interval is unbounded.

# For a sharp-for-sieve comparison (requires lpSolve):
# sim_cf <- l2_compare_dr_plugin(..., linf_method = "both", linf_max_n = 1000)

# Data-facing L-infinity comparison. The default net model bounds
# |M_a - 1| <= delta_M_inf and |K_a - 1| <= delta_K_inf; the outer interval
# uses the sign-aware Holder radius. Plug-in estimates only (no DR estimator,
# no standard errors); the sharp LP is IPW and ignores the outcome regression.
linf <- l2_linf_bounds(
  dat_cont, "Y", "A", "C", c("X1", "X2"),
  delta_M_inf = 0.2, delta_K_inf = 0.3, method = "outer"
)

grid <- expand.grid(
  delta_M = seq(0, 0.4, length.out = 5),
  delta_K = seq(0, 0.3, length.out = 5)
)
surface <- l2_sensitivity_grid(
  dat_cont, "Y", "A", "C", c("X1", "X2"),
  grid = grid, model = "net", method = "cs"
)
frontier <- l2_tipping_frontier(surface)
if (any(frontier$tipped_on_grid)) plot(frontier)

# Optional plug-in shortcut. Only reuse an endpoint after proving it is flat.
sieve <- l2_sensitivity_grid(
  dat_cont, "Y", "A", "C", c("X1", "X2"), grid,
  method = "sharp", model = "net", saturation_tol = 0
)
subset(sieve$saturation, kind %in% c("exact", "bounded"))

# Simultaneous multiplier bands over both endpoints and the full grid.
# Use keep_fits = TRUE only if the individual pointwise fits are also needed.
surface_band <- l2_sensitivity_band(
  dat_cont, "Y", "A", "C", c("X1", "X2"), grid,
  model = "net", bound_method = "cs", estimator = "eif", B = 1000,
  keep_fits = TRUE
)
surface_band$outward

# Invert the bounds: least delta_K jointly sufficient with each delta_M
# to reproduce an observed benchmark discrepancy.
l2_calibration_frontier(surface, benchmark = 0.1,
                        type = "discrepancy")

# Jointly calibrate total hidden distortion from an observed benchmark tilt.
l2_calibrate(M = c(0.9, 1, 1.1), benchmark = "observed_data")
```

For a net-model plug-in grid with mass balance, `saturation_tol = 0`
uses an explicit feasible tilt to check whether the arm endpoint has
reached its limit. With a positive tolerance (for example, `1` for
one dollar per ATE endpoint), the grid can also reuse an earlier dual
fit with an outward adjustment. It checks the primal-dual gap plus
the multiplier times the increase in squared radius, allowing half
the tolerance per arm. A small multiplier or solver warning alone
never triggers reuse. Check `sieve$saturation` for the source row,
axis and error bound. The default is `NULL`. This shortcut is for
plug-in computation only. Use `l2_sensitivity_band()` for inference.

Many leave-covariate-out benchmarks can also be estimated together. The cap is
applied separately within each retained-set size, so a ten-covariate analysis
does not require enumerating every possible subset.

```r
bench <- l2_aipw_benchmarks(
  dat_cont, "Y", "A", "C", c("X1", "X2"),
  p_z = 0:1, max_per_pz = 5,
  estimator = "both", variance = TRUE
)
benchmark_band <- l2_benchmark_band(bench, B = 1000)
calibration_band <- l2_calibration_band(
  surface_band, bench, calibration = "toward_zero", alpha = 1, B = 1000
)
plot(calibration_band)
signed_band <- l2_calibration_band(
  surface_band, bench, calibration = "signed", alpha = 2, B = 1000
)
frontiers <- l2_benchmark_frontiers(
  surface, bench, estimator = "aipw", calibration = "toward_zero",
  alpha = 1, plot = TRUE
)
signed_frontiers <- l2_benchmark_frontiers(
  surface, bench, estimator = "aipw", calibration = "signed", alpha = 2
)
l2_equal_radius(frontiers)

comparison <- l2_equal_radius_comparison(
  surface, frontiers, threshold = 0, uncertainty = TRUE,
  conf_level = 0.90, plot = TRUE
)
```

The optional AIPW variance uses the paired reduced-minus-full influence score.
The curves give joint \eqn{(\delta_M,\delta_K)} budgets, with each radius equal
across treatment arms, at which the chosen interval contains the target. They do
not identify a MAR-versus-NUC decomposition.

Both `l2_calibration_frontier()` and the benchmark/frontier-band wrappers
support the same two targets, writing `full = psi_X`, `reduced = psi_Z`:

- `calibration = "toward_zero"` (default):
  `full - sign(full) * alpha * abs(reduced - full)`.
- `calibration = "signed"`: `full + alpha * (reduced - full)`.

`alpha` must be positive. At `alpha = 1`, the signed target is exactly the
reduced-covariate estimate. Both modes transform the paired influence scores
using the same target formula. Only toward-zero inference excludes exact zero
references or discrepancies. Explicit `type = "target"` values are unchanged.
For coherent calibration, use the surface's zero-budget estimate and score
as the full-X benchmark. The default band inversion checks both endpoints.

The `pointwise_*` frontier limits are pointwise in the horizontal radius:
they use Bonferroni-adjusted Wald bands over both endpoints and every searched
vertical radius. `simultaneous_*` limits use a common multiplier critical
value across all grid points and supplied benchmarks by default. Set
`simultaneous_scope = "all_benchmarks"` for this joint coverage across omitted
sets, or `simultaneous_scope = "per_benchmark"` for separate coverage of each
benchmark's full frontier. For example:

```r
joint <- l2_calibration_band(surface_band, bench,
                            simultaneous_scope = "all_benchmarks")
separate <- l2_calibration_band(surface_band, bench,
                               simultaneous_scope = "per_benchmark")
```

The latter does not ensure that all benchmark frontiers are covered together.
Neither option changes the point estimates or pointwise frontier intervals.
An `NA` edge means no
crossing was found within the grid. Linear interpolation is a plotting
approximation; grid coverage alone does not guarantee off-grid coverage.
The equal-radius summary is the smallest common value \eqn{x} for which
\eqn{(\delta_M,\delta_K)=(x,x)} can reproduce a benchmark on the evaluated
grid; it is an E-value-like robustness summary on the model's L2 scale.
The comparison reports each calibrated radius relative to the smallest common
radius at which the overall ATE bounds include the null.
Its dot plot places the number of omitted covariates on the vertical axis and
uses slight jitter when multiple benchmark sets have the same size.
With `uncertainty = TRUE`, horizontal intervals transform the paired AIPW Wald
intervals for the benchmark discrepancies. The red band is a Wald
location-shift approximation for the overall tipping value that holds the
estimated sensitivity-width surface fixed; joint bootstrap surfaces are needed
for fully simultaneous inference.

To compute bounds using conservative joint calibration, select upper
confidence limits for the frontier radii:

```r
calibration <- l2_calibration_band(surface_band, bench,
  calibration = "toward_zero", alpha = 1,
  simultaneous_scope = "all_benchmarks")
calibrated_grid <- l2_calibrated_grid(calibration,
  selection = "simultaneous_upper", radius_x = 0, benchmark_id = 1)
calibrated_bounds <- l2_sensitivity_band(
  dat_cont, "Y", "A", "C", c("X1", "X2"),
  grid = calibrated_grid, model = "net", bound_method = "cs")
```

Use the same model and bound method as in the calibration surface. Replace
`radius_x = 0` with an evaluated missingness radius, or omit it for all radii.
`selection = "pointwise_upper"` is appropriate for a prespecified horizontal
radius; `"estimate"` selects the point-calibrated grid. Simultaneous limits
permit selection across evaluated horizontal radii; selection across omitted
sets additionally requires `simultaneous_scope = "all_benchmarks"`.
The helper selects evaluated grid points rather than interpolated radii and
stops if a requested crossing is unavailable. This accounts for calibration
uncertainty only: the returned bound estimator's ordinary fixed-grid intervals
do not automatically give valid inference after choosing radii from the data.

Separate observed-data calibrations of informative missingness and unmeasured
confounding are not jointly identified. `l2_calibrate()` requires
`conditional_on = "exchangeability"` for an observed `R` benchmark or
`conditional_on = "MAR"` for an observed `K` benchmark. A reduced-form `M`
benchmark measures their combined distortion without attributing it.

The sharp result is exact for the empirical conditional-normalization sieve
specified by `basis`. Always inspect optimizer convergence, achieved divergence
budgets, and normalization residuals in `fit_l2$diagnostics` before reporting a
sharp endpoint.

## References

- Rubinstein, M., Agniel, D., Horvitz-Lennon, M., & Normand, S.-L. *Joint
  Distributional Sensitivity Analysis for Unmeasured Confounding and Mixed
  Informative Missingness.* Working paper. The `l2_*()` functions and the
  continuous-outcome methods follow this paper.
- Rubinstein, M., Agniel, D., Han, L., Horvitz-Lennon, M., & Normand, S.-L.
  (2026). *Bounding causal effects with an unknown mixture of informative and
  non-informative missingness.* Journal of Causal Inference (accepted).
  https://arxiv.org/pdf/2411.16902. `mar_bounds()` and the binary-outcome
  methods follow this paper; they were formerly distributed as `marbounds`.

Run `citation("jointbounds")` for citation details.

Note: by default, the bounded_risk option uses the method that assumes $\mu_a^\star/\mu_a \le \min(1/\mu_a, \tau_a)$, outlined in detail the Appendix. The option in the main paper may be recovered using the ``bounded_risk_unbounded_tau'' option.

### Frontier inference and direct optimization

`l2_calibration_band()` defaults to finite-grid inversion and returns the
`compatibility` table of estimated, inner, and outer sets. Use
`simultaneous_scope = "all_benchmarks"` for coverage across retained covariate
sets. `interpolate = TRUE` is an optional descriptive interpolation, not a
between-grid confidence guarantee. Both signed and toward-zero alpha-calibration
remain available through the `calibration` and `alpha` arguments.

For a fixed target rather than an estimated benchmark, use
`l2_tipping_band(surface, threshold = 0)` with a surface produced by
`l2_sensitivity_band(..., keep_fits = TRUE)`. Both tipping functions use the lower endpoint when the
baseline AIPW estimate exceeds the target and the upper endpoint when it
falls below. Tipping critical values use the selected endpoint across the grid.
Surface bands still cover both endpoints. Direction selection assumes a
consistent estimate and a fixed nonzero baseline contrast. Use
`endpoint = "both"` near the target. Missing baselines and exact ties
automatically use both inequalities. Supply `baseline = ...` for older fits
or a results data frame. Calibration still checks both inequalities.

For the paper's optional grid-free convex computation, use
`l2_frontier_direct(data, Y, A, C, X, delta_M = .1, target = 0,
 nuisance_method = "glm")`. This requires CVXR and returns the smallest common
confounding radius, arm tilts, solver status, and feasibility residuals. It is a
plug-in empirical sieve calculation without a confidence interval.

Cross-fitted CS and sharp results return `influence_covariance` and
`estimate_covariance`, each indexed by estimator (for example, `$eif`). CS
`moment_diagnostics` flags nonpositive required estimated moments and truncation;
ordinary smooth inference is not justified at these boundaries. See
[THEORY_AUDIT.md](THEORY_AUDIT.md) for the complete functionality map and limits.
For fixed targets, continuous inference is the default. Keep the same basis and
other settings across the grid, with common sensitivity radii across arms.

```r
tip <- l2_tipping_band(surface)
tip$frontier                         # continuous crossings at fitted rows
tip$grid_frontier                    # original grid target
r <- range(tip$frontier$delta_M)
l2_tipping_at(tip, seq(r[1], r[2], length.out = 101))
```

The simultaneous limits use nesting and convexity in squared radii. Between
rows the lower limit uses the row to the right, and the squared upper limit
is interpolated linearly in squared missingness radius. NA for an upper limit
means no finite certificate. Estimates are descriptive. Use `continuous = FALSE`
to target grid crossings. The separate `interpolate = TRUE` option requests
legacy descriptive crossings. Estimated-target calibration remains grid-based.

To inspect a partially usable surface, run
`tip <- l2_tipping_band(surface, nonfinite = "omit")` and inspect
`tip$omitted` for original grid IDs, radii, endpoints, contrasts and SEs.
Each failed pair is removed before computing the tipping critical value.
Continuous limits use adjacent retained knots, without extrapolating beyond
the retained missingness range. Omitting points based on the data can
invalidate nominal coverage. Prefer refitting after diagnosing unstable
points. Large but finite estimates are not removed.

The sharp solver now scales its default optimization steps to the RMS of
the observed arm outcomes and initializes active multipliers inversely
with their radii. Refit existing sharp surfaces to benefit from this change.

## CS sample splitting

`l2_cs_crossfit()` now uses rotating three-stage splitting by default: fit
structural nuisances on the training folds, regress residual powers on a
separate fold, and evaluate scores on the held-out fold. This follows the
paper's recommended construction. The nuisance rates and moment assumptions
remain necessary. Use `moment_strategy = "shared_training"` to reproduce
learned-nuisance results from version 0.4.0; that approach needs additional
stability assumptions because the residuals are constructed in sample.
Controlled `nuisance_source = "oracle_error"` simulations are unchanged.

For an existing sensitivity surface containing the zero-radius pair, retain fits
with `keep_fits = TRUE` and pass `reference_fit = fit` to
`l2_aipw_benchmarks()`. This reuses the exact full-X AIPW estimate and scores;
the reduced analyses inherit its training folds and learner settings. Use
`variance = TRUE` for calibration bands. Without a supplied fit, match data,
seed, folds, libraries and propensity clipping to reproduce the default
three-stage zero-radius analysis. Earlier saved surfaces need one refit.

### Learner libraries, balance formulas, and frontier plots

Use `sl_libs = c("SL.glm", "SL.mean")` for all SuperLearner regressions.
Override individual models with `sl_lib_prop`, `sl_lib_miss`, or
`sl_lib_outcome`. Use `sl_lib_second_stage` to separately control the sharp
dual-loss/derivative regressions or the CS residual-moment regressions, and
`second_stage_method` to select `"SuperLearner"` or `"glm"` for that stage.
When `nuisance_fit` is supplied, its structural predictions and structural
learner settings are reused, but explicit downstream `sl_lib_second_stage`,
`sl_lib_outcome`, or `sl_libs` settings still control the newly fitted
second-stage regressions. These options pass through `l2_sensitivity_band()`
to the endpoint estimators. The older
`mar_bounds(sl_lib = ...)` interface remains supported.

Sharp bounds default to `basis = NULL`: an intercept plus covariate means
(indicators for factors). Supply a one-sided formula for richer balance:

```r
fit <- l2_sensitivity_band(dat, Y = y, A = a, C = ".missing", X = x,
  grid = grid, bound_method = "sharp", keep_fits = TRUE,
  sl_libs = c("SL.glm", "SL.mean"), sl_lib_outcome = "SL.glm",
  basis = ~ splines::ns(age, df = 3) + income + age:income)
# age and income must be among the covariate names in x.
tip <- l2_tipping_band(fit)
l2_plot_frontier(tip, uncertainty = "none")
l2_plot_frontier(tip, uncertainty = "simultaneous")
# For a previously constructed multi-benchmark calibration band cal:
l2_plot_frontier(cal, uncertainty = "both", facet = TRUE)
# Grid-only display:
plot(tip, uncertainty = "simultaneous", interpolate = FALSE)
```

Formulas must include an intercept and only covariates in `X`; `~ .` means X.
Cross-fitting learns spline knots, polynomial transformations, and scaling on
the training fold. Richer bases may improve approximation but complicate fitting.

The continuous tipping ribbon displays conservative simultaneous limits.
Use `l2_tipping_at(tip, radius)` for exact numerical limits at requested
missingness radii. Pointwise intervals stay at the fitted rows. Ordinary
lines between estimates and interpolated calibration curves are descriptive.
Overlaying bands does not create simultaneous
coverage across benchmarks: request `simultaneous_scope = "all_benchmarks"`
when constructing the calibration band.


### Treatment and response probability clipping

L2 estimators and their grid, band, and benchmark wrappers accept `clip = 1e-4`
by default. Both fitted probabilities are restricted to `[clip, 1-clip]`.
Override either mechanism independently:

```r
# Add to l2_sensitivity_band(), l2_sharp_crossfit(), l2_cs_crossfit(),
# l2_bounds(), l2_sensitivity_grid(), or l2_aipw_benchmarks():
# clip = 0.01                           # both thresholds 0.01
# clip = 0.01, response_clip = 0.02     # treatment 0.01, response 0.02
# propensity_clip = 0.01               # response retains its default 1e-4
```

These arguments also work with `generate_ate()`; its existing `trim` argument
remains the default for `clip`. Each threshold must be a finite number strictly
between zero and 0.5. Clipping removes no observations. It stabilizes inverse
weights but may introduce bias when true probabilities fall outside the selected
interval. `reference_fit` reuse inherits both thresholds, keeping full and reduced
benchmark fits consistent. Older reference objects used response clipping at 1e-4.


### Start with one reusable AIPW fit

```r
initial <- l2_initial_fit(dat, Y = y, A = a, C = ".missing", X = x,
  folds = 5, sl_libs = c("SL.glm", "SL.mean"), clip = .01, seed = 42)
initial$ate                         # AIPW estimate, SE, and confidence interval
initial$influence_function$ate      # centered AIPW scores
initial$nuisance                    # held-out e0, e1, rho0, rho1, mu0, mu1

fit <- l2_sensitivity_band(dat, Y = y, A = a, C = ".missing", X = x,
  grid = grid, bound_method = "sharp", nuisance_fit = initial,
  keep_fits = TRUE, B = 1000)
bench <- l2_aipw_benchmarks(dat, Y = y, A = a, C = ".missing", X = x,
  subsets = list(omit_age = setdiff(x, "age")), variance = TRUE,
  reference_fit = initial)
cal <- l2_calibration_band(fit, bench)
tip <- l2_tipping_band(fit)
```

The initial object caches structural predictions for every fold role. Supplying
it reuses these predictions at every radius, arm and endpoint; no full-X
structural model is refitted. Its folds, seed, learners, and clipping supersede
those settings in downstream calls. Radius-specific dual optimization and
pseudo-outcome regressions still run, and reduced-covariate benchmark models
must still be fitted. The same ordered data and covariate list are required.

The default three-way strategy supports both sharp and CS estimation. An initial
fit with `strategy = "shared_training"` supports CS only. This is distinct from
ordinary two-stage `generate_ate()` output, which cannot be used as this cache.
The initial fit and its predictions can be saved with `saveRDS()` and reloaded
with `readRDS()` for later use with identical analysis data.


### Learner failures are explicit

Cross-fitted estimation now stops if a requested SuperLearner fit fails or
returns invalid predictions. The message includes the original error, learner
library, sample size, and fold/model context. It never silently substitutes a
GLM. Standard SuperLearner wrappers and screening functions are resolved without
requiring `library(SuperLearner)`; custom wrappers may be defined globally.

```r
initial <- l2_initial_fit(dat, Y = y, A = a, C = ".missing", X = x,
  nuisance_method = "SuperLearner", sl_libs = "SL.ranger")
# Optional: explicitly allow a GLM substitute, warning on every failed fit.
initial <- l2_initial_fit(dat, Y = y, A = a, C = ".missing", X = x,
  nuisance_method = "SuperLearner", sl_libs = "SL.ranger",
  learner_fallback = "glm")
```

`learner_fallback` also passes through `l2_sensitivity_band()` to sharp/CS
estimation, and is supported by non-legacy AIPW benchmarks. Reused initial fits
supply their saved policy. Constant responses and intercept-only designs use
constant predictions without fitting an unnecessary learner. A failing GLM is
reported rather than replaced by a mean. If SuperLearner retains a usable
ensemble after dropping some library members, the associated warnings remain
visible. The older nuisance-fitting interface now propagates SuperLearner errors
instead of replacing failed fits with marginal means.

Refit initial objects made with older versions: updating the package does not
change models that have already been cached.


### Fold-level predictor redundancy diagnostics

Before fitting each nuisance regression, the package checks its actual training
predictors for constant columns, duplicate design columns, and numerical linear
dependence. This includes the separate treatment-arm/observed-outcome samples
and pseudo-outcome regressions. It also checks SL.glm's internal SuperLearner
training subsets, where a rare category can disappear even when the outer-fold
design has full rank. Warnings identify the model/fold and affected columns.

```r
initial$predictor_diagnostics
subset(initial$predictor_diagnostics, status != "ok")
# After fitting the sensitivity band:
subset(fit$predictor_diagnostics, status != "ok")
```

Columns include `context`, `n_train`, `design_columns`, `rank`,
`constant_predictors`, `duplicate_columns`, `dependent_columns`, and `status`.
The sensitivity-band table also identifies `grid_id`. Benchmarks label their
adjustment set. Refit older initial objects to obtain these diagnostics.

These are checks, not automatic variable selection: predictors are not removed
and warnings do not by themselves stop fitting. The scaled QR check uses
numerical tolerance 1e-7 and reports one possible dependent-column set. It does
not test separation or guarantee that every out-of-sample prediction is
estimable. The older nuisance-fitting interfaces also emit fold-specific
warnings, but do not return the combined table.

## Conditional centering of CS bounds

The default CS bound uses the uncentered fourth moment of the outcome residual.
Set `cs_center = TRUE` in `l2_bounds()`, `l2_cs_crossfit()`, `l2_sensitivity_grid()`,
`l2_bootstrap()` or a CS `l2_sensitivity_band()` to subtract the conditional
mean of the squared residual before squaring it. This can tighten the population
bound when both mechanisms contribute. The smaller interaction moment can
also increase truncation at zero in finite samples. Check `moment_diagnostics`
in the cross-fitted result before interpreting intervals.

Cross-fitting reuses the second-moment regression. The plug-in estimator
fits a second-moment regression on each training fold with the outcome learner.

### Mass balance in the finite sieve

By default the sharp sieve balances the total outcome weight within each
arm. Together with the intercept, the extra equation E[(1-e)(L-M)] = 0
makes the plug-in arm endpoints shift by the same amount when a constant
is added to every outcome. The solver drops this equation if it is redundant,
for example with a constant propensity or zero confounding radius. For
cross-fitting, the propensity derivative also includes the fitted multiplier.
Check the solver diagnostics for the mass residual and near redundancy.
Use `mass_balance = FALSE` to reproduce the earlier sieve and its unnormalized
weights. The CS calculation is unchanged. Finite-basis intervals are outer
bounds and can still depend on the basis.

### Inference on a plateau with discrete data

For the net model with a small, fixed set of covariate and outcome
cells, use the optional ECOSolveR package and supply both new arguments.
For example, with binary respondent outcomes and no covariates, run

```r
z <- l2_sensitivity_band(df, "y", "a", "c", character(),
  grid = expand.grid(delta_M = c(.03, .07, .10), delta_K = c(0, .1)),
  bound_method = "sharp", outcome_support = 0:1, reduced_margin = 1e-4,
  keep_fits = TRUE)
z$reduction
z$results
```

Here c = 1 means missing. Each arm and X stratum needs nonrespondents
and respondents at every specified outcome. Use a prespecified discrete
support, never the distinct values of a continuous cost. This option uses
sample cell proportions, the usual balance basis (or a fixed `basis`
formula), and mass balance. It bypasses cross-fitting and learner options.
The dense solver supports at most 500 outcome-by-X cells per arm.

For each signed arm, try deleting both positive budgets, then M, then K,
then neither. A deleted inequality leaves the tilt free. A zero radius fixes
it at one. Estimated unused **squared** budget must exceed the margin
for every deletion. Near a transition the call stops instead of reporting
a regular interval. The example margin illustrates the units and should
be chosen with budget estimation error in mind. The same reduced solution
and influence scores are reused wherever the tests pass. `source_grid_id`
is the first accepted row. Inference assumes separated decisions and a
locally continuous primal and dual solution for the selected problems.
Numerical checks alone cannot establish these assumptions. This differs
from `saturation_tol`, which bounds numerical error for plug-in values only.

### Optional primal-dual solver

The default `solver = "positive"` retains the restricted sharp dual.
To allow the fitted budget prices to be zero, install ECOSolveR and Matrix
and opt in on the net model. For example, with C = 1 indicating a missing
outcome and X holding column names, use

```r
surface <- l2_sensitivity_band(
  df, "Y", "A", "C", X,
  grid = expand.grid(delta_M = c(0, .05, .1), delta_K = c(0, .1, .2)),
  bound_method = "sharp", solver = "primal_dual",
  nuisance_method = "glm", folds = 3, keep_fits = TRUE
)
surface$results
surface$dual_diagnostics
tip <- l2_tipping_band(surface)
```

The option also works directly in `l2_sharp_crossfit()`, `l2_bounds()`
and `l2_sensitivity_grid()`. Choose a method that includes sharp bounds.
It supports continuous covariates and outcomes without specifying their
support. This solver fits the original empirical budget and balance
constraints in a sparse second-order cone program. Zero radii impose
exact equalities. A slack budget receives zero price to numerical tolerance.
Inspect `complementarity_M` and `complementarity_K` for the absolute price
times the unused squared budget. Solver tolerances are numerical checks,
not a statistical test for a change of regime.

On new observations the estimator uses the fitted stationarity equations.
Where a zero price leaves a tilt undetermined, it projects training excess
above the floor onto the balance basis by weighted least squares on the
tied rows. It truncates negative fitted excesses to zero and uses the floor
away from ties. These predictions are additional nuisance fits and need
the regularity and rate conditions of the primal-dual theorem.
A converged optimization does not establish differentiability. Review
warnings for possible dependence on the chosen allocation, changes of
regime, and held-out violations of dual feasibility before using intervals.
This mode is separate from the discrete cell estimator and the plug-in
plateau option.

### Learner and grid failures

If all SuperLearner weights are zero, the default uses the requested
member with the lowest finite cross-validation error among surviving
learners with finite predictions. The first minimum wins ties. Inspect
`selected_learner`, `selected_cv_risk`, and `y_nonzero` in
`surface$learner_diagnostics`. Use `options(jointbounds.zero_ensemble = "error")`
to require a hard failure at the regression.

`l2_sensitivity_band()` continues past isolated failures and records original
grid IDs and reasons in `surface$failures`. Failed rows have NA estimates
and are excluded from multiplier maxima. Use `on_error = "stop"` to stop
immediately. With `keep_fits = TRUE`, call
`l2_tipping_band(surface, nonfinite = "omit")` to omit failures.
Calibration bands exclude them with a warning. Data-dependent omissions
may affect coverage. If every fit fails, the call stops.
