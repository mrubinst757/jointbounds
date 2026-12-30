test_that("mass residual flags are configurable and do not change either solver", {
  flag <- "mass_balance_nearly_redundant"
  expect_equal(l2_diagnostic_control()$mass_residual_warn, .01)
  for (bad in list(-1, NA_real_, Inf, c(0, 1), "0.1", TRUE))
    expect_error(l2_diagnostic_control(list(mass_residual_warn = bad)), "mass_residual_warn")
  x <- seq(-1, 1, length.out = 80)
  B <- cbind(1, x)
  e <- .5 + .1*x + .02*x^2
  r <- list(y = sin(12*x), obs = rep(TRUE, 80), e = e, q = 1-e,
            w = rep(1, 80), rho = rep(.6, 80))
  rms <- sqrt(mean(residuals(lm(e ~ x))^2))
  for (solver in c("positive", "primal_dual")) {
    if (solver == "primal_dual" && !requireNamespace("ECOSolveR", quietly = TRUE)) next
    run <- function(ctrl = list(), z = r, k = .1, mass = TRUE)
      l2_dual_arm(z, B, 1-z$rho, .1, k, .1, "net", 1, list(),
                  diagnostic_control = ctrl, mass_balance = mass, solver = solver)
    fit <- run()
    row <- function(f) l2_dual_diagnostic_row(f, 1L, "upper")
    expect_true(fit$mass_active)
    expect_equal(row(fit)$mass_residual_scale, rms)
    expect_true(flag %in% fit$diagnostic_codes)
    expect_match(l2_dual_detail(flag, row(fit)), "residual RMS")
    expect_warning(l2_warn_diagnostics(l2_diagnostic_summary(row(fit))), flag)
    for (threshold in c(0, .001)) {
      alt <- run(list(mass_residual_warn = threshold))
      expect_false(flag %in% alt$diagnostic_codes)
      expect_equal(alt$value, fit$value)
      expect_true(alt$mass_active)
    }
    constant <- run(z = within(r, e[] <- q[] <- .5))
    expect_false(constant$mass_active)
    expect_lte(row(constant)$mass_residual_scale, 1e-12)
    expect_false(flag %in% constant$diagnostic_codes)
    for (off in list(run(k = 0), run(mass = FALSE))) {
      expect_true(is.na(row(off)$mass_residual_scale))
      expect_false(flag %in% off$diagnostic_codes)
    }
  }
})

test_that("sharp sensitivity bands expose fold-level mass diagnostics", {
  set.seed(76)
  x <- rnorm(600)
  d <- data.frame(X = x, A = rbinom(600, 1, plogis(.7*x)),
                  C = rbinom(600, 1, .2), Y = x + rnorm(600))
  band <- suppressWarnings(l2_sensitivity_band(d, "Y", "A", "C", "X",
    grid = data.frame(delta_M = .1, delta_K = c(0, .1)), B = 100,
    bound_method = "sharp", nuisance_method = "glm", folds = 3,
    diagnostic_control = list(mass_residual_warn = 1), on_error = "stop"))
  tab <- band$dual_diagnostics
  expect_equal(nrow(tab), 24L)
  expect_true(all(is.na(tab$mass_residual_scale[tab$grid_id == 1])))
  active <- tab[tab$grid_id == 2, ]
  expect_true(all(is.finite(active$mass_residual_scale)))
  expect_true(all(grepl("mass_balance_nearly_redundant", active$diagnostic_codes)))
})
