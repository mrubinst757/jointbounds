test_that("a collapsed SuperLearner ensemble is logged and its console errors attributed", {
  skip_if_not_installed("SuperLearner")
  old <- options(jointbounds.zero_ensemble = "warn"); on.exit(options(old))
  set.seed(1); n <- 300
  xx <- as.data.frame(matrix(rbinom(n * 4, 1, .5), n, 4))
  names(xx) <- paste0("v", 1:4)
  # A finite response this large overflows the squared residuals inside glm(),
  # the failure seen when the dual solution runs away at a grid point.
  yy <- rnorm(n) * 1e160
  sink <- l2_predictor_sink()
  warns <- character()
  printed <- utils::capture.output(type = "message",
    z <- withCallingHandlers(
      l2_learner_predict(yy, xx, xx, "gaussian", "SuperLearner",
        c("SL.glm", "SL.mean"),
        context = "sharp dual mean, arm 0 fold 2 endpoint upper",
        diagnostic_sink = sink, stage = "second_stage"),
      warning = function(w) {
        warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning")
      }))
  # Nothing reaches the console unattributed; it is in the warning and the log.
  expect_false(any(grepl("^Error", printed)))
  expect_true(any(grepl("sharp dual mean, arm 0 fold 2 endpoint upper.*zero weight to every library member", warns)))
  expect_true(any(grepl("learner error: no valid set of coefficients", warns)))
  expect_true(all(z == 0))
  tab <- l2_learner_table(sink)
  expect_equal(nrow(tab), 1L)
  expect_equal(tab$status, "zero_ensemble")
  expect_true(tab$flagged)
  expect_equal(tab$stage, "second_stage")
  expect_match(tab$failed_members, "SL.glm")
  expect_gt(tab$y_abs_max, 1e153)
  expect_match(tab$console_errors, "no valid set of coefficients")
  expect_match(tab$weights, "SL.glm_All=0")
})

test_that("the console errors reach the warning with their context", {
  skip_if_not_installed("SuperLearner")
  old <- options(jointbounds.zero_ensemble = "warn"); on.exit(options(old))
  set.seed(2); n <- 200
  xx <- data.frame(a = rbinom(n, 1, .5), b = rbinom(n, 1, .5))
  yy <- rnorm(n) * 1e160
  expect_warning(
    l2_learner_predict(yy, xx, xx, "gaussian", "SuperLearner", c("SL.glm", "SL.mean"),
      context = "fold 3 outcome regression, arm 1"),
    "fold 3 outcome regression, arm 1.*learner error: no valid set of coefficients")
})

test_that("healthy fits are logged as ok and glm fits as glm", {
  xx <- data.frame(x = seq(-1, 1, length.out = 60))
  sink <- l2_predictor_sink()
  yy <- as.numeric(xx$x + rnorm(60, sd = .1))
  z1 <- l2_learner_predict(yy, xx, xx, "gaussian", "glm", "SL.glm",
    context = "plain glm", diagnostic_sink = sink)
  z2 <- l2_learner_predict(rep(0:1, 30), xx, xx, "binomial", "SuperLearner",
    c("SL.glm", "SL.mean"), context = "healthy SL", diagnostic_sink = sink)
  tab <- l2_learner_table(sink)
  expect_equal(tab$status[tab$context == "plain glm"], "glm")
  expect_equal(tab$status[tab$context == "healthy SL"], "ok")
  expect_false(any(tab$flagged))
  expect_length(z1, 60); expect_length(z2, 60)
})

test_that("the session log survives a fitting error", {
  local_mocked_bindings(l2_superlearner_fit = function(...) stop("deliberate fit failure"),
    .package = "jointbounds")
  xx <- data.frame(x = seq(-1, 1, length.out = 30)); yy <- rep(0:1, 15)
  log <- jointbounds:::l2_learner_log_start()
  on.exit(jointbounds:::l2_learner_log_stop(), add = TRUE)
  expect_error(l2_learner_predict(yy, xx, xx, "binomial", "SuperLearner", "SL.ranger",
    context = "fold 2 response arm 1"), "deliberate fit failure")
  expect_length(log$rows, 1L)
  expect_equal(log$rows[[1]]$status, "error")
  expect_equal(log$rows[[1]]$context, "fold 2 response arm 1")
})

test_that("l2_inspect_grid_point reports a healthy point and matches the band", {
  d <- simulate_l2_data(250, seed = 91)[, c("Y", "A", "C", "X1", "X2")]
  grid <- data.frame(delta_M = c(.1, .2), delta_K = c(.1, .2))
  band <- l2_sensitivity_band(d, "Y", "A", "C", c("X1", "X2"), grid,
    bound_method = "cs", nuisance_method = "glm", folds = 3, B = 20)
  pt <- l2_inspect_grid_point(d, "Y", "A", "C", c("X1", "X2"), grid = grid,
    grid_id = 2, bound_method = "cs", nuisance_method = "glm", folds = 3)
  expect_s3_class(pt, "jointbounds_l2_grid_point")
  expect_equal(pt$status, "ok")
  expect_null(pt$error)
  expect_gt(nrow(pt$learners), 0L)
  # Same arguments and seed give the same endpoints as the band.
  b <- band$results[band$results$grid_id == 2, ]
  e <- pt$fit$ate[pt$fit$ate$estimator == "eif", ]
  expect_equal(b$estimate[b$endpoint == "lower"], e$estimate[e$endpoint == "lower"])
  expect_equal(b$estimate[b$endpoint == "upper"], e$estimate[e$endpoint == "upper"])
  expect_output(print(pt), "grid-point report")
  # An off-grid point can be probed directly.
  off <- l2_inspect_grid_point(d, "Y", "A", "C", c("X1", "X2"),
    radii = c(delta_M = .3, delta_K = .05), bound_method = "cs",
    nuisance_method = "glm", folds = 3)
  expect_true(is.na(off$grid_id))
  expect_equal(off$radii$delta_M, .3)
})

test_that("l2_inspect_grid_point returns an error report instead of stopping", {
  d <- simulate_l2_data(120, seed = 92)[, c("Y", "A", "C", "X1", "X2")]
  local_mocked_bindings(l2_superlearner_fit = function(...) stop("deliberate fit failure"),
    .package = "jointbounds")
  pt <- l2_inspect_grid_point(d, "Y", "A", "C", c("X1", "X2"),
    radii = c(delta_M = .1, delta_K = .1), bound_method = "cs",
    nuisance_method = "SuperLearner", sl_libs = "SL.ranger")
  expect_equal(pt$status, "error")
  expect_match(conditionMessage(pt$error), "deliberate fit failure")
  expect_match(pt$failed_context, "fold 1 treatment propensity")
  expect_true("l2_cs_crossfit" %in% pt$trace)
  expect_equal(pt$learners$status[1], "error")
  expect_output(print(pt), "stopped with an error")
})

test_that("l2_inspect_grid_point validates how the point is chosen", {
  d <- simulate_l2_data(80, seed = 93)[, c("Y", "A", "C", "X1", "X2")]
  g <- data.frame(delta_M = .1, delta_K = .1)
  x <- c("X1", "X2")
  expect_error(l2_inspect_grid_point(d, "Y", "A", "C", x), "grid_id")
  expect_error(l2_inspect_grid_point(d, "Y", "A", "C", x, grid = g, grid_id = 1,
    radii = c(delta_M = .1)), "not both")
  expect_error(l2_inspect_grid_point(d, "Y", "A", "C", x, grid = g, grid_id = 2),
    "one row number")
  expect_error(l2_inspect_grid_point(d, "Y", "A", "C", x, grid_id = 1), "grid must be")
})

test_that("a failing grid point is named in the band error", {
  d <- simulate_l2_data(120, seed = 94)[, c("Y", "A", "C", "X1", "X2")]
  local_mocked_bindings(l2_superlearner_fit = function(...) stop("deliberate fit failure"),
    .package = "jointbounds")
  grid <- data.frame(delta_M = c(.1, .2), delta_K = c(.1, .2))
  expect_error(l2_sensitivity_band(d, "Y", "A", "C", c("X1", "X2"), grid,
    bound_method = "cs", nuisance_method = "SuperLearner", sl_libs = "SL.ranger", B = 10),
    "Grid point 1 \\(delta_M=0.1, delta_K=0.1\\) failed: .*deliberate fit failure.*l2_inspect_grid_point")
})

test_that("the band returns per-point diagnostics and l2_grid_flags selects flagged ones", {
  d <- simulate_l2_data(250, seed = 95)[, c("Y", "A", "C", "X1", "X2")]
  grid <- data.frame(delta_M = c(.1, .3), delta_K = c(.1, .3))
  band <- l2_sensitivity_band(d, "Y", "A", "C", c("X1", "X2"), grid,
    bound_method = "sharp", nuisance_method = "glm", folds = 3, B = 20)
  gd <- band$grid_diagnostics
  expect_equal(nrow(gd), 2L)
  expect_true(all(c("delta_M", "delta_K", "grid_id", "n_flagged", "flagged_codes",
    "n_learner_flagged", "n_zero_ensemble", "max_abs_second_stage_response") %in% names(gd)))
  expect_true(all(gd$n_endpoint_fits > 0))
  expect_true(is.data.frame(band$learner_diagnostics))
  expect_true(all(c("grid_id", "status", "stage") %in% names(band$learner_diagnostics)))
  expect_equal(nrow(l2_grid_flags(band, only_flagged = FALSE)), 2L)
  flagged <- l2_grid_flags(band)
  expect_true(all(flagged$n_flagged > 0 | flagged$n_learner_flagged > 0, na.rm = TRUE))
  expect_error(l2_grid_flags(list()), "no grid_diagnostics")
})

test_that("a flagged band warns once with the affected grid ids", {
  d <- simulate_l2_data(250, seed = 96)[, c("Y", "A", "C", "X1", "X2")]
  grid <- data.frame(delta_M = c(.1, 5), delta_K = c(.1, 5))
  w <- character()
  band <- withCallingHandlers(
    l2_sensitivity_band(d, "Y", "A", "C", c("X1", "X2"), grid,
      bound_method = "sharp", nuisance_method = "glm", folds = 3, B = 20),
    warning = function(cond) {
      w <<- c(w, conditionMessage(cond)); invokeRestart("muffleWarning")
    })
  flagged <- l2_grid_flags(band)
  if (nrow(flagged)) {
    expect_true(any(grepl("grid points have optimizer or learner flags", w)))
    expect_true(any(grepl(paste0("grid_id: .*", flagged$grid_id[1]), w)))
  } else {
    expect_false(any(grepl("grid points have optimizer or learner flags", w)))
  }
})

test_that("an all-zero SuperLearner ensemble is an error by default, logged for inspection", {
  skip_if_not_installed("SuperLearner")
  set.seed(1); n <- 300
  xx <- as.data.frame(matrix(rbinom(n * 4, 1, .5), n, 4)); names(xx) <- paste0("v", 1:4)
  yy <- rnorm(n) * 1e160
  sink <- l2_predictor_sink()
  expect_error(suppressWarnings(
    l2_learner_predict(yy, xx, xx, "gaussian", "SuperLearner", c("SL.glm", "SL.mean"),
      context = "sharp dual mean, arm 0 fold 2 endpoint upper",
      diagnostic_sink = sink, stage = "second_stage")),
    "sharp dual mean, arm 0 fold 2 endpoint upper: SuperLearner gave zero weight")
  tab <- l2_learner_table(sink)
  expect_equal(tab$status, "zero_ensemble")
})
