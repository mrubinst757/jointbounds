make_paper_band_fixture <- function() {
  v <- rep(c(-.01, .01), 20)
  grid <- data.frame(delta_M = 0, delta_K = c(0, 1))
  fits <- lapply(c(0, 1), function(s) list(
    ate = data.frame(endpoint = c("lower", "upper"), estimator = "eif",
      estimate = c(1 - 2*s, 1 + 2*s)),
    scores = list(eif_lower = v, eif_upper = -v)))
  surface <- structure(list(grid = grid, fits = fits, bound_method = "cs"),
    class = "jointbounds_l2_sensitivity_band")
  bench <- structure(list(results = data.frame(benchmark_id = 1,
    label = "omit", estimator = "aipw", full_estimate = 1, reduced_estimate = .5),
    full_scores = list(aipw = v), target_scores = list(`1_aipw` = -v)),
    class = "jointbounds_l2_benchmarks")
  list(surface = surface, bench = bench)
}

test_that("frontier confidence inversion uses the actual grid by default", {
  f <- make_paper_band_fixture()
  b <- l2_calibration_band(f$surface, f$bench, B = 29)
  expect_equal(b$frontier$estimate, 1)
  expect_equal(b$frontier$simultaneous_low, 1)
  expect_equal(b$frontier$simultaneous_high, 1)
  expect_false(b$interpolate)
  expect_equal(b$compatibility$estimate, c(FALSE, TRUE))
  expect_true(all(!b$compatibility$simultaneous_inner | b$compatibility$estimate))
  expect_true(all(!b$compatibility$estimate | b$compatibility$simultaneous_outer))
  expect_warning(smooth <- l2_calibration_band(f$surface, f$bench, B = 29, interpolate = TRUE), "coverage between evaluated grid points")
  expect_equal(smooth$frontier$estimate, .25)
  expect_match(smooth$inference_note, "descriptive")
  f$surface$fits[[2]]$ate$estimate <- c(.8, 1.2)
  missing <- l2_calibration_band(f$surface, f$bench, B = 29)
  expect_true(is.na(missing$frontier$estimate))
})

test_that("fixed-target tipping bands need no estimated benchmark", {
  f <- make_paper_band_fixture()
  b <- l2_tipping_band(f$surface, B = 29, continuous = FALSE)
  expect_equal(b$frontier$estimate, 1)
  expect_warning(smooth <- l2_tipping_band(f$surface, B = 29, interpolate = TRUE), "coverage between evaluated grid points")
  expect_equal(smooth$frontier$estimate, .5)
  expect_equal(b$target_type, "fixed")
  expect_equal(unique(b$gaps$target), 0)
  expected <- f$surface$fits[[1]]$scores$eif_lower
  expect_equal(b$scores[, 1], expected - mean(expected))
  expect_equal(unique(b$gaps$endpoint), c("lower", "upper"))
  expect_error(l2_tipping_band(f$surface, calibration = "signed"), "fixed target")
})

test_that("tipping requires both endpoints for positive and negative centers", {
  d <- data.frame(delta_M = 0, delta_K = c(0, 1), method = "cs",
    lower = c(-2, -3), upper = c(-1, 1))
  expect_warning(f <- l2_tipping_frontier(d, interpolate = TRUE), "descriptive")
  expect_equal(f$delta_K, .5)
  expect_equal(f$upper, 0)
  # Without interpolation the first evaluated radius with both endpoints
  # compatible is reported, with its own estimated endpoints.
  g <- l2_tipping_frontier(d)
  expect_equal(g$delta_K, 1)
  expect_equal(g$upper, 1)
  expect_equal(l2_tipping_frontier(d, endpoint = "lower")$delta_K, 0)
})

test_that("joint endpoint covariance retains singular cases and correct scaling", {
  d <- simulate_l2_data(120, seed = 812)
  for (fun in list(l2_cs_crossfit, l2_sharp_crossfit)) {
    z <- fun(d, "Y", "A", "C", c("X1", "X2"), delta_M = 0,
      delta_K = 0, folds = 3, nuisance_method = "glm")
    est <- if (inherits(z, "jointbounds_l2_cs_cf")) "eif" else "dr"
    sc <- cbind(z$scores[[paste0(est, "_lower")]], z$scores[[paste0(est, "_upper")]])
    expect_equal(unname(z$influence_covariance[[est]]), unname(cov(sc)))
    expect_equal(unname(z$estimate_covariance[[est]]), unname(cov(sc) / nrow(d)))
    expect_equal(det(z$influence_covariance[[est]]), 0, tolerance = 1e-12)
    expect_equal(unname(diag(z$estimate_covariance[[est]])),
      z$ate$se[z$ate$estimator == est]^2)
  }
})

test_that("direct convex frontier matches an analytic finite-sample answer", {
  skip_if_not_installed("CVXR")
  d <- data.frame(Y = c(0, 0, -1, 1), A = c(0, 0, 1, 1), C = 0)
  nuis <- list(e0 = rep(.5, 4), e1 = rep(.5, 4), rho0 = rep(1, 4),
    rho1 = rep(1, 4), mu0 = rep(0, 4), mu1 = rep(0, 4))
  for (target in c(-.2, .2)) {
    z <- l2_frontier_direct(d, "Y", "A", "C", character(), delta_M = 0,
      target = target, nuisance = nuis, solver = "ECOS")
    expect_equal(z$radius, .4, tolerance = 1e-4)
    expect_true(z$feasible)
    expect_lt(z$target_error, 1e-5)
    expect_equal(z$arms[[2]]$missingness_cost, 0, tolerance = 1e-8)
  }
  no <- l2_frontier_direct(d, "Y", "A", "C", character(), delta_M = 0,
    target = 2, nuisance = nuis, solver = "ECOS")
  expect_equal(no$status, "infeasible")
  expect_equal(no$radius, Inf)
  expect_false(no$feasible)
})
test_that("CS reports nonregular zero moments instead of silently certifying them", {
  d <- simulate_l2_data(120, seed = 912)
  d$Y[d$C == 0] <- 0
  z <- l2_cs_crossfit(d, "Y", "A", "C", c("X1", "X2"),
    delta_M = 0, delta_K = .2, folds = 3, nuisance_method = "glm")
  flags <- z$moment_diagnostics
  expect_true(all(!flags$positive_required_moments[flags$estimator == "eif"]))
})

test_that("inner crossings require both inward inequalities at the same radius", {
  f <- make_paper_band_fixture()$surface
  f$grid <- data.frame(delta_M = 0, delta_K = 0:3)
  f$fits <- rep(f$fits[1], 4)
  ends <- list(c(.001, .002), c(-.001, .001), c(-1, .001), c(-1, 1))
  for (i in seq_along(ends)) f$fits[[i]]$ate$estimate <- ends[[i]]
  s <- l2_multiplier_band(f$fits, B = 199, seed = 42, conf_level = .98,
                          multiplier = "normal")
  f[names(s)] <- s
  b <- l2_tipping_band(f, continuous = FALSE)
  expect_equal(unname(b$critical_value), unname(s$critical_value))
  expect_true(s$inward$empty[2])
  expect_equal(b$compatibility$simultaneous_inner, c(FALSE, FALSE, FALSE, TRUE))
  expect_equal(b$frontier$simultaneous_low, 0)
  expect_equal(b$frontier$estimate, 1)
  expect_equal(b$frontier$simultaneous_high, 3)
  smooth <- suppressWarnings(l2_tipping_band(f, interpolate = TRUE))
  expect_equal(smooth$grid_frontier, b$frontier)
  f$fits[[4]]$ate$estimate <- c(-.001, 1)
  # Each knot fails one inward inequality, but the two chords overlap.
  cont <- l2_tipping_band(f)
  expect_true(is.na(cont$grid_frontier$simultaneous_high))
  expect_true(is.na(l2_tipping_band(f, continuous = FALSE)$frontier$simultaneous_high))
  h <- s$critical_value * s$results$se[1]
  # On [2^2, 3^2], the upper outcome endpoint rises from .001 to 1.
  expected <- sqrt(4 + 5 * (h - .001) / (1 - .001))
  expect_equal(cont$frontier$simultaneous_high, expected)
  expect_true(expected > 2 && expected < 3)
  # At equality the closed inner interval includes the threshold.
  f$fits[[4]]$ate$estimate <- c(-1, 1) * s$critical_value * s$results$se[1]
  expect_equal(l2_tipping_band(f)$frontier$simultaneous_high, 3)
})

test_that("continuous tipping inverts inward chords in squared radii", {
  f <- make_paper_band_fixture()$surface
  f$grid$delta_K <- c(1, 3)
  for (method in c("cs", "sharp")) {
    f$bound_method <- method
    z <- l2_tipping_band(f, B = 199, seed = 9, continuous = TRUE,
                         endpoint_estimator = "eif")
    expect_equal(z$grid_frontier$estimate, 3)
    expect_equal(z$frontier$estimate, sqrt(5))
    for (k in c("pointwise", "simultaneous")) {
      expect_equal(z$frontier[[paste0(k, "_low")]], 1)
      high <- paste0(k, "_high")
      h <- z$gaps[[high]][z$gaps$endpoint == "lower"]
      expect_equal(z$frontier[[high]], sqrt(1 + 8*h[1]/(h[1]-h[2])))
    }
    expect_equal(z$frontier, z$continuous_frontier)
  }
  f$bound_method <- "cs"
  b <- l2_tipping_band(f, threshold = 1, continuous = TRUE, B = 99)
  expect_equal(b$frontier$simultaneous_low, 0)
  expect_gt(b$frontier$simultaneous_high, 1)
  b <- l2_tipping_band(f, threshold = 10, continuous = TRUE, B = 99)
  expect_equal(b$frontier$simultaneous_low, 3)
  expect_true(is.na(b$frontier$simultaneous_high))
  expect_error(l2_tipping_band(f, continuous = TRUE, interpolate = TRUE), "interpolate")
  f$grid$delta_K <- c(1, 1)
  expect_error(l2_tipping_band(f, continuous = TRUE), "unique")
})

test_that("continuous limits handle unsorted slices, singleton rows and both gaps", {
  f <- make_paper_band_fixture()$surface
  f$grid <- data.frame(delta_M = c(0, .1, 0), delta_K = c(1, .5, 0))
  f$fits <- f$fits[c(2, 2, 1)]
  z <- l2_tipping_band(f, B = 99, continuous = TRUE)
  expect_equal(z$frontier$estimate, c(sqrt(.5), .5))
  expect_equal(z$frontier$simultaneous_high[2], .5)
  expect_equal(z$frontier$simultaneous_low, c(0, 0))
  g <- z$gaps
  z$gaps$simultaneous_high <- ifelse(g$delta_M > 0, 0,
    ifelse(g$endpoint == "lower", .25-g$delta_K, .75-g$delta_K))
  expect_equal(l2_continuous_tipping(z)$simultaneous_high, c(sqrt(.75), .5))
})

test_that("continuous is default and interpolates only simultaneous limits across rows", {
  f <- make_paper_band_fixture()$surface
  f$grid <- expand.grid(delta_M = c(1,3), delta_K = c(0,1))
  f$fits <- f$fits[c(1,1,2,2)]
  b <- l2_tipping_band(f, B = 99)
  expect_true(b$continuous)
  expect_equal(b$frontier$estimate, rep(sqrt(.5), 2))
  grid <- l2_tipping_band(f, B = 99, continuous = FALSE)
  expect_equal(b$grid_frontier, grid$frontier)
  expect_error(l2_tipping_at(grid, 2), "continuous")
  expect_error(l2_tipping_at(b, 0), "range")
  b$continuous_frontier$simultaneous_low <- c(2,1)
  b$continuous_frontier$simultaneous_high <- c(4,2)
  z <- l2_tipping_at(b, c(3, sqrt(5), 1, 2))
  expect_equal(z$simultaneous_low, c(1,1,2,1))
  expect_equal(z$simultaneous_high, c(2,sqrt(10),4,sqrt(11.5)))
  expect_equal(is.na(z$pointwise_high), c(FALSE,TRUE,FALSE,TRUE))
  b$continuous_frontier$simultaneous_high <- c(NA,2)
  expect_true(is.na(l2_tipping_at(b, 2)$simultaneous_high))
  b$continuous_frontier$simultaneous_high <- c(4,NA)
  expect_equal(l2_tipping_at(b, 2)$simultaneous_high, 4)
  skip_if_not_installed("ggplot2")
  p <- l2_plot_frontier(b)
  expect_silent(ggplot2::ggplot_build(p))
})

test_that("nesting tightens rows and ribbons stay conservative", {
  d <- data.frame(delta_M = c(0,1,3), simultaneous_low = c(0,2,1),
                  simultaneous_high = c(4,NA,2))
  z <- l2_tighten_tipping(d)
  expect_equal(z$simultaneous_low, c(2,2,1))
  expect_equal(z$simultaneous_high, c(4,4,2))
  v <- l2_tipping_ribbon(z, "delta_M")
  w <- v[v$.panel == 2, ]
  expect_true(all(w$.high^2 + 1e-12 >= 16 - 12*(w$delta_M^2-1)/8))
  expect_true(all(w$.low == 1))
})

test_that("directional tipping selects scores before computing critical values and handles ties", {
  f <- make_paper_band_fixture()$surface
  f$baseline <- 1
  f$fits[[2]]$scores$eif_upper <- f$fits[[2]]$scores$eif_upper * 10000
  b <- l2_tipping_band(f, B = 99)
  both <- l2_tipping_band(f, B = 99, endpoint = "both")
  expect_equal(b$endpoint, "lower")
  expect_true(all(b$suprema <= both$suprema + 1e-12))
  expect_equal(ncol(b$scores), nrow(f$grid))
  expect_equal(b$grid_frontier$simultaneous_high, 1)
  expect_true(is.na(both$grid_frontier$simultaneous_high))
  expect_true(b$frontier$simultaneous_high < 1)
  expect_equal(l2_tipping_band(f, threshold = 1, B = 99)$endpoint, "both")
  for (i in 1:2) {
    f$fits[[i]]$ate$estimate <- -rev(f$fits[[i]]$ate$estimate)
    f$fits[[i]]$scores <- rev(f$fits[[i]]$scores)
    names(f$fits[[i]]$scores) <- c("eif_lower", "eif_upper")
  }
  neg <- l2_tipping_band(f, baseline = -1, B = 99)
  expect_equal(neg$endpoint, "upper")
  expect_equal(neg$frontier$simultaneous_high, b$frontier$simultaneous_high)
})

test_that("inactive scores do not enter tipping maxima or row adjustments", {
  f <- make_paper_band_fixture()$surface
  f$baseline <- 1
  for (i in 1:2) f$fits[[i]]$scores$eif_upper <- rep(c(-1,-1,1,1),10)
  for (ep in c("lower", "upper")) {
    z <- l2_tipping_band(f, B = 499, seed = 28, endpoint = ep)
    both <- l2_tipping_band(f, B = 499, seed = 28, endpoint = "both")
    set.seed(28)
    expected <- replicate(499, {
      xi <- sample(c(-1,1), 40, replace = TRUE)
      max(abs(apply(z$scores, 2, function(v) sum(xi*v)/(sqrt(40)*sd(v)))))
    })
    expect_equal(z$suprema, expected, tolerance = 1e-10)
    expect_equal(as.numeric(z$critical_value),
      as.numeric(quantile(expected, .95, type = 8)))
    expect_true(any(both$suprema > z$suprema + 1e-8))
    expect_equal(z$gaps$pointwise_high, z$gaps$gap + qnorm(1-.05/4)*z$gaps$se)
    expect_equal(ncol(both$scores), 4L)
  }
})

test_that("continuous tipping isolates nonfinite pointwise bands by row", {
  f <- make_paper_band_fixture()$surface
  f$grid <- expand.grid(delta_M = c(0, .1), delta_K = c(0, 1))
  f$fits <- f$fits[c(1, 1, 2, 2)]
  regular <- l2_tipping_band(f, B = 99)
  original <- l2_calibration_band
  local_mocked_bindings(l2_calibration_band = function(...) {
    x <- original(...)
    x$gaps$pointwise_low[1] <- NA_real_
    x$gaps$pointwise_high[1] <- Inf
    x
  }, .package = "jointbounds")
  expect_warning(tip <- l2_tipping_band(f, B = 99),
                 "grid_id=1.*delta_M=0.*delta_K=0.*lower.*pointwise_low=NA.*pointwise_high=Inf")
  for (tab in c("frontier", "continuous_frontier", "grid_frontier")) {
    fields <- c("estimate", "simultaneous_low", "simultaneous_high")
    expect_equal(tip[[tab]][fields], regular[[tab]][fields])
    for (nm in c("pointwise_low", "pointwise_high")) {
      expect_true(is.na(tip[[tab]][[nm]][1]))
      expect_equal(tip[[tab]][[nm]][2], regular[[tab]][[nm]][2])
    }
  }
  expect_equal(l2_tipping_at(tip, .05), l2_tipping_at(regular, .05))
})

test_that("continuous tipping identifies invalid estimates and simultaneous limits", {
  f <- make_paper_band_fixture()$surface
  f$fits[[2]]$ate$estimate[1] <- NA_real_
  expect_error(l2_tipping_band(f, B = 99),
    "grid_id=2.*delta_M=0.*delta_K=1.*lower.*gap=NA.*continuous = FALSE")
  f <- make_paper_band_fixture()$surface
  f$fits[[1]]$scores$eif_upper[2] <- NaN
  expect_error(l2_tipping_band(f, B = 99),
    "grid_id=1.*upper.*se=.*simultaneous_low=.*simultaneous_high=")
  expect_silent(l2_tipping_band(f, B = 99, endpoint = "lower"))
})

test_that("pointwise quantiles avoid rounding a small tail probability to zero", {
  f <- make_paper_band_fixture()$surface
  tip <- l2_tipping_band(f, B = 99, conf_level = 1 - .Machine$double.eps)
  expect_true(all(is.finite(tip$gaps$pointwise_low)))
})

test_that("tipping omits whole pairs before computing critical values", {
  f <- make_paper_band_fixture()$surface
  f$grid <- data.frame(delta_M = c(0, 0, .1, 0), delta_K = c(0, .01, .01, 1))
  f$fits <- f$fits[c(1,1,1,2)]
  f$fits[[2]]$scores$eif_upper <- rep(c(-1e200, 1e200), 20)
  f$fits[[3]]$ate$estimate[1] <- Inf
  f$fits[[3]]$scores$eif_lower <- rep(c(1,1,-1,-1), 10)
  good <- f
  good$fits <- f$fits[c(1,4)]
  good$grid <- f$grid[c(1,4), ]
  expect_error(l2_tipping_band(f, B = 49), "finite endpoint")
  for (cont in c(TRUE,FALSE)) {
    expected <- l2_tipping_band(good, continuous = cont, B = 49)
    expect_warning(z <- l2_tipping_band(f, continuous = cont, B = 49,
      nonfinite = "omit"), "Omitted 2.*invalidate nominal coverage")
    expect_equal(z$omitted$grid_id, c(2,3))
    expect_equal(z$omitted$endpoint, c("upper","lower"))
    expect_equal(z$frontier, expected$frontier)
    expect_equal(z$suprema, expected$suprema)
    expect_equal(z$gaps$pointwise_low, expected$gaps$pointwise_low)
    expect_equal(unique(z$gaps$grid_id), c(1,4))
    expect_equal(z$compatibility$grid_id, c(1,4))
    expect_equal(ncol(z$scores),4)
  }
  expect_warning(one <- l2_tipping_band(f, endpoint = "lower", B = 49,
    nonfinite = "omit"), "Omitted 1")
  expect_equal(one$omitted$grid_id,3)
  expect_equal(one$gaps$grid_id,c(1,2,4))
  f$fits <- rep(f$fits[2],4)
  expect_error(l2_tipping_band(f, nonfinite = "omit"), "No grid points remain")
  expect_silent(clean <- l2_tipping_band(good, nonfinite = "omit", B = 49))
  expect_equal(nrow(clean$omitted),0)
})

test_that("sharp small-radius optimization respects changes in outcome units", {
  d <- simulate_l2_data(600, seed = 218)[,c("Y","A","C","X1","X2")]
  run <- function(unit) {
    d$Y <- d$Y * unit
    fit <- suppressWarnings(l2_sharp_crossfit(d, "Y","A","C",c("X1","X2"),
       folds=3, seed=19, model="net", delta_M=.1, delta_K=.01,
       nuisance_method="glm", clip=.01))
    a <- fit$ate[fit$ate$estimator=="dr", ]
    c(a$estimate,a$se)/unit
  }
  ref <- run(1)
  expect_true(all(is.finite(ref)))
  expect_equal(run(10000),ref,tolerance=1e-5)
})
