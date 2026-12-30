# jointbounds 0.4.26

- Both sharp solvers now flag nearly redundant mass balance equations below
  a residual RMS of 0.01. Configure `diagnostic_control$mass_residual_warn`
  or set it to zero to disable the flag. The solver still drops the equation
  only at numerical redundancy (at most 1e-12) when confounding is allowed.
- Inspect `mass_residual_scale` in `diagnostic_table` or in the sensitivity
  band's `dual_diagnostics`.

# jointbounds 0.4.25

- Sensitivity bands continue past isolated failures by default, retaining
  original grid IDs and reporting failed fits separately.

- Recover all-zero SuperLearner ensembles using the best
  surviving requested member by validation risk, with an explicit warning.

- Added an optional sparse primal-dual solver for net sieve cross-fitting,
  simultaneous bands, and plug-in estimates. The restricted positive-price
  dual remains the default. Added complementarity and regularity diagnostics.

# jointbounds 0.4.24

- Added optional finite-support inference for slack budgets in
  `l2_sensitivity_band()`. The solver checks squared-budget margins,
  reuses reduced solutions and scores, and stops at unresolved transitions.

# jointbounds 0.4.23

- Added optional `saturation_tol` to `l2_sensitivity_grid()` for net-model
  plug-in sieve endpoints. The grid reports each reused arm endpoint,
  source row, axis and numerical error bound. Inference is unchanged.

# jointbounds 0.4.16

- Restored the uncentered CS interaction as the default for both models. Use `cs_center = TRUE` for the conditionally centered version introduced in 0.4.15.

# jointbounds 0.4.15

- CS bounds now center squared residuals by their conditional mean in both missingness models. Use `cs_center = FALSE` to reproduce the earlier interaction moment.

# jointbounds 0.4.14

- Continuous tipping limits are now the default. Evaluate simultaneous bands between missingness radii with l2_tipping_at(). Use continuous = FALSE for the original grid target.

# jointbounds 0.4.13

- Use l2_tipping_band(..., continuous = TRUE) for conservative continuous confounding-radius limits from the existing grid bands. Grid inference remains the default.

# jointbounds 0.4.12

- Tipping bands inherit the surface bootstrap settings and expose grid-only crossings in $grid_frontier. The upper limit requires both inner inequalities at the same radius. Surface bands expose $inward with an empty-interval flag.

# jointbounds 0.4.11

- Added `l2_inspect_grid_point()`, which refits one point of a sensitivity grid (by `grid_id` or explicit `radii`) with the same arguments as `l2_sensitivity_band()` and returns a report instead of stopping: the failing regression and call path, every captured warning, the per-regression learner log, and the sharp-dual optimizer flags with a plain-language reading of each.
- Added `l2_grid_flags()` and `$grid_diagnostics` / `$learner_diagnostics` on `l2_sensitivity_band()`. A band with flagged points now warns once with the affected `grid_id` values, and a failure at a grid point names the point and how to inspect it.
- Every nuisance and second-stage regression is now logged in `$learner_diagnostics` (also returned by `l2_sharp_crossfit()`, `l2_cs_crossfit()` and `l2_initial_fit()`): failed library members, SuperLearner ensembles that assign zero weight to every learner, and the magnitude of the regression response. Previously an all-zero ensemble returned zero predictions with only a buried warning.
- The `Error : ...` lines SuperLearner prints through `try()` are captured and attributed to the fold, arm and endpoint that produced them, and included in the warning, instead of reaching the console with no context.
- A SuperLearner ensemble that gives zero weight to every library member now stops with an error naming the fold, arm and endpoint, instead of silently returning zero predictions. The regression is still logged first, so `l2_inspect_grid_point()` reports it. `options(jointbounds.zero_ensemble = "warn")` restores the previous warn-and-continue behavior.
- `l2_tipping_frontier()` gains `interpolate`, defaulting to `FALSE`. The reported radius is now an evaluated grid value (the first at which the interval contains the threshold) instead of a linearly interpolated one, and the endpoints reported with it are the ones estimated at that grid point. This changes the previous behavior, which always interpolated; pass `interpolate = TRUE` to recover it (it warns that the values are descriptive). `l2_tipping_band()` and `l2_calibration_band()` already defaulted to grid-only.
- `l2_plot_radius_benchmarks(interpolate = FALSE)` now draws each bound method in its own color and point shape, with translucent frontier points and confidence bars (new `bound_alpha`, default .6). Omission points become filled circles so their legend no longer competes for the color scale. Bars are not dodged, so every point stays at an evaluated grid value. The `interpolate = TRUE` drawing is unchanged.
- `l2_plot_radius_benchmarks()` gains `show_grid`, which draws a small grey dot at every evaluated (delta_M, delta_K) pair so the frontier and bands can be read against the grid actually used. It is on by default when `interpolate = FALSE` and off otherwise. `l2_tipping_frontier()` now records the grid in an `evaluated_grid` attribute.
- `l2_radius_benchmarks(p_z = ...)` no longer enumerates every combination of covariates. With many covariates, `combn()` overflowed ("NAs introduced by coercion to integer range", "invalid ncol value") for retained-set sizes near `length(X)`. Sets are now sampled (or taken in lexicographic order) directly whenever there are more than 1e5 combinations; smaller problems are unchanged.
- `l2_plot_radius_benchmarks()` gains `footnote` (replace or, with `""`/`FALSE`, remove the automatic caption) and `facet_by = "number_omitted"` (one panel per number of omitted covariates, each with a copy of the frontier and bands).
- Added `l2_sharp_summary()`, which ranks every irregularity in a sharp (or CS) cross-fit, sensitivity band, or grid-point report as `serious`, `caution` or `note`, with its location (grid point, arm, endpoint, fold), a plain-language meaning and a suggested next step. It combines the sharp-dual optimizer flags, the learner log, predictor redundancy, and estimate-level screens: multipliers that swing across folds, enormous second-stage responses, crossed endpoints, large DR versus plug-in gaps, single influential observations, and intervals that fail to nest as the radii grow. The returned `$flagged_points` lists the grid points to pass to `l2_inspect_grid_point()`. `l2_sensitivity_band()` now also keeps `$dual_diagnostics`, the per-fit optimizer table.

# jointbounds 0.4.10

- Radius benchmark plots support axis zoom limits, coloring by omission count or variable names, selection-method captions, and explicit CS/sharp/both display controls. The equal-radius diagonal is dashed.

# jointbounds 0.4.9

- Separated cached structural-nuisance learners from newly fitted sharp derivative and CS residual-moment regressions. Explicit downstream `sl_lib_second_stage`, `sl_lib_outcome`, or `sl_libs` settings are now honored with `nuisance_fit`; `second_stage_method` can independently select SuperLearner or GLM.
- Added direct diagnostics for nonfinite second-stage pseudo-outcomes instead of exposing opaque downstream GLM failures.

# jointbounds 0.4.8

- Added radius-scale covariate-omission benchmarks and a plotting method that overlays benchmark radii on sharp and CS tipping frontiers.
- Restored `p_z`, `max_per_pz`, and reproducible random or lexicographic retained-set selection in `l2_radius_benchmarks()`; explicit `subsets` remain supported.

# jointbounds 0.4.7

- Added fold/model-specific predictor checks for constants, duplicate columns, and numerical linear dependence, including SL.glm's internal SuperLearner training subsets.
- Initial, sharp/CS, sensitivity-band, and benchmark fits retain predictor diagnostic tables. Checks warn without silently removing variables; older cached fits need refitting to obtain diagnostics.

# jointbounds 0.4.6

- SuperLearner failures now stop with the original error and fold/model context. Cross-fitted interfaces support an explicit `learner_fallback = "glm"` option that warns when used; initial references retain the policy.
- Fixed standard learner/screener lookup without attaching SuperLearner, retained support for globally defined custom wrappers, and reject invalid prediction vectors.
- Fixed unnamed predictor matrices in the older pooled outcome path.
- Removed silent error-to-mean substitution in the older SuperLearner nuisance-fitting path. Existing cached fits must be rebuilt to benefit from fitting changes.

# jointbounds 0.4.5

- Added `l2_initial_fit()` for a reusable AIPW reference and structural nuisance cache, with estimate, CI, influence scores, held-out predictions and fold roles.
- Sharp/CS estimators and sensitivity bands accept `nuisance_fit`; benchmarks accept the initial object through `reference_fit`. Data/order and strategy checks prevent incompatible reuse.
- Radius-specific optimization and pseudo-outcome regressions remain separate; reduced-set benchmarks share the fold scheme and settings but refit their own models.

# jointbounds 0.4.4

- Added `response_clip` and shared `clip` arguments to L2 and AIPW estimators and wrappers. Explicit treatment/response overrides take precedence; existing defaults are preserved.
- Both thresholds propagate through nuisance fitting, grids, bootstrap fits, and reference reuse. Oracle simulation references retain their original clipping.

# jointbounds 0.4.3

- Added common `sl_libs` across learner interfaces, retaining individual model overrides.
- Documented default mean-balance basis and richer formulas; spline and polynomial transformations now use training-fold parameters in cross-fitting.
- Added `l2_plot_frontier()` with overlay/facet views, optional uncertainty ribbons, grid-only error bars, and an explicit warning about between-grid inference. Missing crossings remain gaps.

# jointbounds 0.4.2

- Full and reduced AIPW benchmarks now use the same rotating training folds
  and structural prediction routine as zero-radius one-step bounds by default.
  Pass `reference_fit = fit` to reuse an existing reference exactly, including
  its paired scores and learner settings. Old benchmark fits can be reproduced
  with `reference_strategy = "legacy"`.

# jointbounds 0.4.1

- CS residual-moment estimation now defaults to rotating three-stage splitting,
  as recommended in the paper. `moment_strategy = "shared_training"` reproduces
  earlier learned-nuisance fits and requires additional stability assumptions.
  Controlled oracle-error simulations are unchanged.
- Estimated propensity clipping is configurable in both cross-fitted estimators.

## Paper functionality audit

- Added direct convex net-model frontier optimization (`l2_frontier_direct`, optional CVXR).
- Added fixed-target tipping confidence bands (`l2_tipping_band`).
- Calibration confidence inversion now defaults to the evaluated grid; optional interpolation is descriptive. Returned compatibility tables expose inner and outer sets.
- Tipping extraction now checks both endpoints by default, correcting negative-effect tipping.
- Cross-fitted estimators return joint endpoint covariance matrices; CS fits expose moment regularity diagnostics.
- Updated THEORY_AUDIT.md with the paper-to-function map and inference limitations.

# jointbounds 0.4.0

## Toward-zero calibration

- `l2_calibrated_grid()` selects point-calibrated or upper-confidence-limit
  radii for subsequent bound estimation, with pointwise or simultaneous limits.
  It uses evaluated grid points and rejects unavailable crossings. This is
  conservative calibration, not automatic inference for data-selected bounds.

- `l2_calibration_band()` now exposes `simultaneous_scope`: the existing
  `"all_benchmarks"` default covers every omitted set jointly, while
  `"per_benchmark"` computes separate full-grid critical values for each set.

- Calibration frontier functions now default to `calibration = "toward_zero"`:
  `full - sign(full) * alpha * abs(reduced - full)`, with `alpha = 1`.
  Use `calibration = "signed"` to recover the previous omission direction.
  Explicit targets passed to `l2_calibration_frontier(type = "target")`
  are unchanged. Raw benchmark estimates remain signed discrepancies.
- Frontier bands transform the paired full-X and reduced-Z influence scores
  using the same target and check both endpoint inequalities by default.
  Pointwise frontier intervals adjust for both inequalities and all searched vertical radii; multiplier bands retain their
  joint dependence. Missing crossings remain missing rather than being
  replaced by the opposite confidence edge.
  Exact zero references or discrepancies are rejected for toward-zero EIF
  inference; ordinary normal approximations do not cover these boundaries.
- Sharp zero-budget DR endpoints now use the reference AIPW score directly,
  so separate pseudo-outcome regressions cannot split a collapsed interval.

## Renamed from marbounds

- The package is now `jointbounds` and supersedes `marbounds`. Function names
  and arguments are unchanged; replace `library(marbounds)` with
  `library(jointbounds)`. S3 classes were renamed from `marbounds_*` to
  `jointbounds_*` (for example `jointbounds_l2_sensitivity_band`), so code that tests
  `inherits(x, "marbounds_...")` must be updated. Entries below 0.4.0 refer to
  the package under its former name.

## Continuous-outcome L-infinity models

- `l2_linf_bounds()` gains `model = c("net", "separated")`. The new default
  `"net"` implements the manuscript's net L-infinity model,
  `|M_a - 1| <= delta_M_inf` and `|K_a - 1| <= delta_K_inf`; `"separated"`
  keeps the previous prevalence-capped `delta * pi * delta_R_inf` box.
- The L-infinity outer radius is now sign-aware,
  `E|Z| {C^+(X) + C^-(X)} / 2`, where the downward corners respect
  `M_a >= rho_a` and `K_a >= 0`. It is never wider than the previous symmetric
  radius.
- `l2_oracle_sensitivity_parameters()` also returns the minimal net radii
  `delta_M_inf` and `delta_K_inf`; the oracle L-infinity outer and sharp
  bounds and `l2_compare_dr_plugin()` follow the requested `model`.

## Bug fixes

- `estimate_nuisance(V = 1)` previously had an empty training set and silently
  fell back to marginal means. Because `mar_bounds()` uses `V = 1` whenever all
  libraries are `"SL.glm"`, the default binary analyses were affected. With
  `V = 1` nuisances are now fitted and predicted on the full sample.
- `estimate_nuisance(stratify_mu = FALSE)` now includes treatment in the pooled
  outcome model; previously it forced `mu0 == mu1`.
- The smooth-approximation (`smooth_approximation = TRUE`) bounded-risk ATE
  scores used an uncentered and sign-incorrect chain-rule term, which made the
  bounds diverge as `epsilon` shrank. They now converge to the indicator bounds.
- `mar_bounds()` grids now honour the `delta` and `tau` shorthands for every
  ATE and Psi_1 assumption. The bounded-risk grid defaults `tau_1` to `tau_0`,
  matching the scalar path.
- `multiplier_bootstrap_grid(assumption = "bounded_risk")` now uses the same
  masked `min{1 - mu, (tau - 1) mu}` score as `mar_bounds()`, and it no longer
  resets the global RNG seed.

# marbounds 0.3.0

- Controlled nuisance-error simulations no longer claim or perform
  cross-fitting: they directly perturb DGP nuisance functions on the full
  simulated sample. Outcome regressions and CS conditional residual moments
  now receive explicit errors. Sharp simulations recompute the dual solution
  and dual loss H from the contaminated nuisances, while `true_eif` remains
  the exact-nuisance diagnostic.

- Sharp endpoint estimation now uses the manuscript's rotating three-stage
  cross-fitting: structural nuisances/dual fitting, pseudo-outcome regression,
  and final score evaluation are performed on disjoint folds.
- Added `l2_calibration_band()` for combined influence-function pointwise and
  simultaneous calibration-frontier bands obtained by inverting an evaluated
  sensitivity grid.
- Added explicit single-mechanism tests showing that the sharp sieve and
  Cauchy--Schwarz formulas agree when only one L2 mechanism is active and the
  normalization basis contains the relevant optimizer.
- Corrected the legacy bounded-`delta` Psi2 estimator to apply its sensitivity
  radius, use the proper positive-part influence scores, and preserve coherent
  finite-sample endpoints by projecting nonnegative support estimates to zero.

- Added l2_simulation_design() and l2_simulation_study() to reproduce the
  paper's finite-sample and sharpness experiments, with checkpointing, tidy
  operating-characteristic summaries, and publication-ready ggplot methods.
- The continuous DGP now exposes informative-missingness prevalence and
  strength, treatment overlap, nonlinear nuisance functions, concentrated
  tilts, and finite-eighth-moment Student t outcomes. Oracle quadrature and
  sensitivity radii use the same configurable DGP.
- Simulation output distinguishes point-bound containment from outward-Wald
  confidence-set coverage of the true ATE and reports scenario failure rates.

- Added `l2_sensitivity_band()` and `l2_multiplier_band()` implementing the
  standardized multiplier simultaneous bands in the companion paper, including
  outward bands for the entire identified interval.
- Added `l2_linf_bounds()` as a data-facing Holder and sharp-sieve comparison.
  The sharp LP now always enforces the mixture lower envelope, including when a
  symmetric likelihood-ratio radius is greater than one.
- Added cross-fitted CS and sharp inference for the reduced-form net-M model.
- Added `l2_prevalence_bounds()` for the capped L2 prevalence support-function
  bounds on binary composite and separable direct effects.
- Zero missingness budgets are now imposed exactly as M=1 instead of being
  approximated by a very large dual multiplier. Sharp diagnostics now include
  the empirical primal value, primal-dual gap, normalization error, and budget
  violation.
- Added `l2_sharp_crossfit()` for cross-fitted plug-in and augmented doubly
  robust evaluation of empirical sharp sieve endpoints.
- Implemented the conditional dual-loss regression, structural propensity and
  response derivative corrections, and the moving-boundary KKT multiplier.
- Added `l2_compare_dr_plugin()` to compare endpoint bias, standard-error
  calibration, Wald coverage, and true-ATE bound coverage in simulation.
- Added a fast `oracle_error` simulation mode with smooth nuisance errors of
  user-controlled size `n^(-alpha)`. Fixed perturbation directions expose
  first-order plug-in bias instead of averaging it away across replications.
- Simulation summaries now always include `true_eif`, based on exact DGP
  sampling scores and quadrature-based EIF regressions, alongside the plug-in
  and error-contaminated EIF. Nuisance-error signs are independently settable.
- Added oracle DGP calibration for the minimal prevalence, informative-
  missingness, and confounding sensitivity parameters. Simulations default to
  these parameters when the user does not specify radii.
- The continuous DGP now includes configurable residual confounding through a
  treatment mechanism depending on a shared potential-outcome disturbance;
  `confounding_strength = 0` recovers the earlier exchangeable design.
- Added `violation = "mar"`, `"nuc"`, `"both"`, or `"none"` to switch the two
  identifying-assumption violations on independently in data generation and
  Monte Carlo comparisons.
- Added bounded-link DGPs, oracle L-infinity density-ratio radii, and an
  L-infinity/L1 Holder outer-bound comparison with the L2 sharp-sieve interval.
  Linear-link DGPs correctly report infinite L-infinity radii.
- Added an optional sharp L-infinity empirical-sieve linear program enforcing
  pointwise density-ratio envelopes and basis normalization of both M and L.
- Added cross-fitted plug-in and analytic-EIF estimators of the closed-form L2
  Cauchy--Schwarz outer endpoints, available through `l2_method = "cs"` or
  `"both"` in the Monte Carlo comparison.
- Added simultaneous leave-covariate-out combined MAR/NUC benchmarks with
  cross-fitted plug-in and AIPW estimates, optional paired variance estimates,
  capped subset generation by retained-set size, and multi-benchmark frontier
  inversion and plotting.
- Added a styled ggplot display for joint benchmark frontiers and an
  equal-radius summary giving the smallest common L2 budget sufficient to
  reproduce each benchmark.
- Added an overall equal-radius tipping value for the ATE and a ggplot
  dot-plot comparison of calibrated benchmark strength against that tipping
  value. The vertical axis records the number of omitted covariates, with
  slight jitter to reveal overlapping benchmarks.
- Added optional transformed Wald intervals for calibrated equal-radius values
  and a location-shift uncertainty band for the overall tipping radius.
- Corrected the nuisance-error experiment to hold the oracle sieve-dual
  solution fixed across plug-in, contaminated-EIF, and true-EIF evaluations.
  This matches the envelope-theorem comparison and avoids changing the target
  by re-optimizing under deliberately contaminated probabilities.

# marbounds 0.2.0

- Added true conditional DGP quantities and potential missingness variables to
  `simulate_l2_data()`.
- Added cross-fitted SuperLearner nuisance estimation and simulation-only oracle
  Monte Carlo CS comparisons to `l2_bounds()`.
- Added plot-ready tipping frontiers with an S3 plot method.
- Clarified that `method = "sharp"` is the empirical sieve-dual optimizer.

* Added continuous-outcome global L2 sensitivity analysis via `l2_bounds()`.
* Added closed-form Cauchy--Schwarz outer bounds and empirical sharp sieve-dual
  bounds for jointly nonignorable missingness and unmeasured confounding.
* Added the reduced-form net-missingness model based on an L2 restriction on
  `M - 1`.
* Added sensitivity surfaces, tipping frontiers, benchmark calibration, and a
  full nonparametric bootstrap.
* Added `simulate_l2_data()` and a continuous-outcome vignette using Gaussian
  errors that satisfy the paper's polynomial moment restrictions.
* Preserved the original binary-outcome API.

# marbounds 0.1.0

Initial release of the marbounds package for bounding causal effects under mixed informative and non-informative missingness.

## Features

* `mar_bounds()` - Main function for computing bounds on causal effects
* Support for multiple estimands: ATE, composite ATE (Ψ₁), separable direct effect (Ψ₂)
* Multiple assumption types:
  - General bounds (no assumptions)
  - Bounded proportion of informative missingness (δ)
  - Monotonicity (positive/negative)
  - Bounded outcome risk (τ)
  - Point identification under known sensitivity parameters
* SuperLearner integration for nuisance parameter estimation with V-fold cross-fitting
* Multiplier bootstrap for simultaneous inference over parameter grids
* Influence function-based estimators with asymptotic standard errors

## Reference

Rubinstein, M., Agniel, D., Han, L., Horvitz-Lennon, M., & Normand, S.-L. (2026).
Bounding causal effects with an unknown mixture of informative and non-informative missingness.
Journal of Causal Inference (Accepted). https://arxiv.org/pdf/2411.16902

- Added `propensity_clip` to the sharp and CS cross-fitted estimators. The
  threshold applies consistently in nuisance training/evaluation, dual fitting,
  and score construction; it is forwarded through sensitivity-band and
  simulation wrappers. Defaults preserve existing behavior; the paper's
  clipped simulation comparison uses 0.01. Oracle references remain unchanged.
