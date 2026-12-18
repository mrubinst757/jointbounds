make_sharp_fit <- function() {
  d <- simulate_l2_data(250, seed = 101)[, c("Y", "A", "C", "X1", "X2")]
  suppressWarnings(l2_sharp_crossfit(d, "Y", "A", "C", c("X1", "X2"),
    delta_M = c(.2, .2), delta_K = c(.2, .2), nuisance_method = "glm", folds = 3))
}

test_that("a sharp cross-fit is summarised and prints", {
  fit <- make_sharp_fit()
  s <- l2_sharp_summary(fit)
  expect_s3_class(s, "jointbounds_l2_sharp_summary")
  expect_true(s$verdict %in% c("NO ISSUES DETECTED", "NOTES ONLY", "CAUTION", "SERIOUS ISSUES"))
  expect_equal(s$overview$source, "cross-fit")
  expect_equal(s$overview$n_dual_fits, 12L)  # 2 arms x 2 endpoints x 3 folds
  expect_true(all(c("severity", "category", "code", "grid_id", "arm", "endpoint",
    "fold", "detail", "advice") %in% names(s$issues)))
  expect_output(print(s), "sharp-program summary")
})

test_that("optimizer, learner, stability, score and estimate irregularities are caught", {
  fit <- make_sharp_fit()
  dt <- fit$diagnostic_table
  dt$diagnostic_ok[1] <- FALSE
  dt$diagnostic_codes[1] <- "primal_dual_gap;missingness_multiplier_near_zero"
  dt$primal_dual_gap[1] <- 5
  dt$lambda_missingness[1] <- 1e-12
  idx <- which(dt$arm == 0 & dt$endpoint == "lower")
  dt$lambda_K[idx] <- c(1e-3, 1, 1e3)[seq_along(idx)]
  fit$diagnostic_table <- dt
  r <- fit$learner_diagnostics[1, ]
  r$status <- "zero_ensemble"; r$flagged <- TRUE; r$weights <- "SL.glm_All=0"
  r$context <- "sharp dual mean, arm 1 fold 2 endpoint upper"
  fit$learner_diagnostics <- rbind(fit$learner_diagnostics, r)
  n <- length(fit$scores$dr_lower)
  fit$scores$dr_lower[5] <- 200 * stats::sd(fit$scores$dr_lower) * sqrt(n)
  up <- fit$ate$estimator == "dr" & fit$ate$endpoint == "upper"
  fit$ate$estimate[fit$ate$estimator == "dr" & fit$ate$endpoint == "lower"] <-
    fit$ate$estimate[up] + 1

  s <- l2_sharp_summary(fit)
  expect_equal(s$verdict, "SERIOUS ISSUES")
  sev <- stats::setNames(s$by_code$severity, s$by_code$code)
  expect_equal(sev[["primal_dual_gap"]], "serious")
  expect_equal(sev[["missingness_multiplier_near_zero"]], "caution")
  expect_equal(sev[["zero_ensemble"]], "serious")
  expect_true(all(c("unstable_multiplier", "influential_observation",
    "endpoints_crossed") %in% s$by_code$code))
  z <- s$issues[s$issues$code == "zero_ensemble", ]
  expect_equal(z$arm, 1L); expect_equal(z$endpoint, "upper"); expect_equal(z$fold, 2L)
  expect_match(s$issues$detail[s$issues$code == "primal_dual_gap"], "gap 5")
  # Serious issues sort first.
  expect_equal(s$issues$severity[1], "serious")
  expect_output(print(s), "Serious issues")
})

test_that("thresholds can be tightened and max_show validated", {
  fit <- make_sharp_fit()
  expect_error(l2_sharp_summary(fit, max_show = -1), "max_show")
  loose <- l2_sharp_summary(fit)
  tight <- l2_sharp_summary(fit, thresholds = list(score_share = 1e-6))
  expect_gt(sum(tight$issues$code == "influential_observation"),
            sum(loose$issues$code == "influential_observation"))
})

test_that("bands report per-point issues, flagged points and nesting violations", {
  d <- simulate_l2_data(250, seed = 102)[, c("Y", "A", "C", "X1", "X2")]
  grid <- data.frame(delta_M = c(.1, .3), delta_K = c(.1, .3))
  band <- suppressWarnings(l2_sensitivity_band(d, "Y", "A", "C", c("X1", "X2"), grid,
    bound_method = "sharp", nuisance_method = "glm", folds = 3, B = 20))
  expect_true(is.data.frame(band$dual_diagnostics))
  s <- l2_sharp_summary(band)
  expect_equal(s$overview$source, "band")
  expect_equal(s$overview$n_points, 2L)
  expect_equal(s$overview$n_dual_fits, 24L)

  band$dual_diagnostics$diagnostic_ok[band$dual_diagnostics$grid_id == 2][1] <- FALSE
  band$dual_diagnostics$diagnostic_codes[band$dual_diagnostics$grid_id == 2][1] <- "optimizer_nonconvergence"
  band$outward$lower[2] <- band$outward$lower[1] + 100
  s2 <- l2_sharp_summary(band)
  expect_true("nesting_violation" %in% s2$issues$code)
  expect_equal(s2$flagged_points$grid_id[1], 2L)
  expect_gt(s2$flagged_points$n_serious[1], 0L)
  expect_output(print(s2), "Grid points to inspect first")
})

test_that("older bands fall back to counts or ask for a refit", {
  d <- simulate_l2_data(250, seed = 103)[, c("Y", "A", "C", "X1", "X2")]
  grid <- data.frame(delta_M = c(.1, .3), delta_K = c(.1, .3))
  band <- suppressWarnings(l2_sensitivity_band(d, "Y", "A", "C", c("X1", "X2"), grid,
    bound_method = "sharp", nuisance_method = "glm", folds = 3, B = 20))
  old <- band; old$dual_diagnostics <- NULL
  old$grid_diagnostics$flagged_codes[1] <- "primal_dual_gap"
  old$grid_diagnostics$n_flagged[1] <- 1L
  s <- l2_sharp_summary(old)
  expect_true("primal_dual_gap" %in% s$issues$code)
  expect_match(s$issues$detail[s$issues$code == "primal_dual_gap"], "not stored")
  older <- band; older$grid_diagnostics <- NULL
  expect_error(l2_sharp_summary(older), "refit")
})

test_that("a grid-point report with a fit error is summarised", {
  d <- simulate_l2_data(120, seed = 104)[, c("Y", "A", "C", "X1", "X2")]
  local_mocked_bindings(l2_superlearner_fit = function(...) stop("deliberate fit failure"),
    .package = "jointbounds")
  pt <- l2_inspect_grid_point(d, "Y", "A", "C", c("X1", "X2"),
    radii = c(delta_M = .1, delta_K = .1), bound_method = "cs",
    nuisance_method = "SuperLearner", sl_libs = "SL.ranger")
  s <- l2_sharp_summary(pt)
  expect_equal(s$verdict, "SERIOUS ISSUES")
  expect_true(all(c("fit_error", "learner_error") %in% s$issues$code))
  expect_match(s$issues$detail[s$issues$code == "fit_error"], "deliberate fit failure")
})

test_that("a healthy grid-point report and a CS fit are accepted", {
  d <- simulate_l2_data(200, seed = 105)[, c("Y", "A", "C", "X1", "X2")]
  pt <- l2_inspect_grid_point(d, "Y", "A", "C", c("X1", "X2"),
    radii = c(delta_M = .1, delta_K = .1), bound_method = "cs",
    nuisance_method = "glm", folds = 3)
  expect_s3_class(l2_sharp_summary(pt), "jointbounds_l2_sharp_summary")
  cs <- suppressWarnings(l2_cs_crossfit(d, "Y", "A", "C", c("X1", "X2"),
    delta_M = c(.1, .1), delta_K = c(.1, .1), nuisance_method = "glm", folds = 3))
  s <- l2_sharp_summary(cs)
  expect_true(is.na(s$overview$n_dual_fits))
  expect_output(print(s), "sharp-program summary")
})

test_that("invalid input is rejected", {
  expect_error(l2_sharp_summary(list()), "cross-fitted")
  expect_error(l2_sharp_summary(1), "cross-fitted")
})
