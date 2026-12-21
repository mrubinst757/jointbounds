test_that("radius-scale benchmarks return finite arm and combined radii", {
  set.seed(41)
  n <- 800
  x1 <- rnorm(n); x2 <- rnorm(n)
  A <- rbinom(n, 1, plogis(.3 * x1 - .2 * x2))
  R <- rbinom(n, 1, plogis(.7 - .2 * A + .4 * x1 + .3 * x2))
  y_full <- .5 * A + x1 + .7 * x2 + rnorm(n)
  dat <- data.frame(Y = ifelse(R == 1, y_full, NA_real_), A = A,
                    C = 1 - R, X1 = x1, X2 = x2)
  ans <- l2_radius_benchmarks(dat, "Y", "A", "C", c("X1", "X2"),
    subsets = list(`omit X2` = "X1"), folds = 3, seed = 9)
  expect_s3_class(ans, "jointbounds_l2_radius_benchmarks")
  expect_equal(nrow(ans$arm_results), 2L)
  expect_equal(nrow(ans$results), 1L)
  expect_true(all(is.finite(ans$arm_results$delta_M)))
  expect_true(all(is.finite(ans$arm_results$delta_K)))
  expect_true(all(ans$arm_results$delta_M >= 0))
  expect_true(all(ans$arm_results$delta_K >= 0))
  expect_gt(max(ans$arm_results$delta_M, ans$arm_results$delta_K), 0)
  expect_equal(ans$results$delta_M, max(ans$arm_results$delta_M))
  expect_equal(ans$results$delta_K, max(ans$arm_results$delta_K))
  expect_identical(ans$metadata$uncertainty, "not estimated")
})

test_that("default radius benchmarks omit each covariate and all covariates", {
  set.seed(12)
  n <- 500
  dat <- data.frame(X1 = rnorm(n), X2 = rnorm(n))
  dat$A <- rbinom(n, 1, .5)
  R <- rbinom(n, 1, .8)
  dat$C <- 1 - R
  y <- dat$A + dat$X1 + dat$X2 + rnorm(n)
  dat$Y <- ifelse(R == 1, y, NA_real_)
  ans <- l2_radius_benchmarks(dat, "Y", "A", "C", c("X1", "X2"),
                              folds = 2, seed = 3)
  expect_equal(nrow(ans$results), 3L)
  expect_setequal(ans$results$label, c("omit X1", "omit X2", "omit all"))
})

test_that("radius benchmarks sample retained sets within p_z", {
  set.seed(18)
  n <- 600
  dat <- as.data.frame(matrix(rnorm(n * 4), ncol = 4))
  names(dat) <- paste0("X", 1:4)
  dat$A <- rbinom(n, 1, plogis(.2 * dat$X1 - .1 * dat$X2))
  R <- rbinom(n, 1, plogis(1 + .1 * dat$X3))
  dat$C <- 1 - R
  yf <- dat$A + dat$X1 + dat$X2 + rnorm(n)
  dat$Y <- ifelse(R == 1, yf, NA_real_)
  args <- list(data = dat, Y = "Y", A = "A", C = "C",
    X = paste0("X", 1:4), p_z = c(1, 2), max_per_pz = 2,
    subset_selection = "random", folds = 2, seed = 27)
  a <- do.call(l2_radius_benchmarks, args)
  b <- do.call(l2_radius_benchmarks, args)
  expect_equal(nrow(a$results), 4L)
  expect_equal(as.integer(table(a$results$p_z)), c(2L, 2L))
  expect_equal(a$subsets, b$subsets)
  expect_true(all(a$results$n_omitted == 4L - a$results$p_z))
})

test_that("radius benchmark input validation is informative", {
  dat <- data.frame(Y = 1:8, A = rep(0:1, 4), C = 0, X = rnorm(8))
  expect_error(l2_radius_benchmarks(dat, "Y", "A", "C", "X",
    subsets = list("X")), "must omit at least one")
  expect_error(l2_radius_benchmarks(dat, "Y", "A", "C", "X",
    probability_clip = .6), "strictly between")
  expect_error(l2_radius_benchmarks(dat, "Y", "A", "C", "X",
    p_z = 1), "between 0")
})

test_that("radius benchmark plot combines sharp and CS frontier bands", {
  skip_if_not_installed("ggplot2")
  bench <- structure(list(results = data.frame(
    label = c("Omit X1", "Omit X2"), omitted=c("X1", "X2"), n_omitted=c(1L,1L),
    delta_M = c(.05, .12), delta_K = c(.18, .08))),
    class = "jointbounds_l2_radius_benchmarks")
  make_band <- function(shift, estimator, bound_method) structure(list(
    frontier = data.frame(delta_M = c(0, .1, .2),
      estimate = c(.4, .3, .2) + shift,
      pointwise_low = c(.35, .25, .15) + shift,
      pointwise_high = c(.45, .35, .25) + shift,
      simultaneous_low = c(.32, .22, .12) + shift,
      simultaneous_high = c(.48, .38, .28) + shift),
    radius_x = "delta_M", radius_y = "delta_K",
    endpoint_estimator = estimator, bound_method = bound_method,
    conf_level = .95),
    class = "jointbounds_l2_calibration_band")
  sharp <- make_band(.05, "dr", "sharp"); cs <- make_band(0, "eif", "cs")
  p <- plot(bench, frontier = list(`Sharp sieve` = sharp, `CS outer` = cs),
            uncertainty = "simultaneous")
  expect_s3_class(p, "ggplot")
  q <- l2_plot_radius_benchmarks(list(cs=cs,sharp=sharp),bench,
    frontier_type="both",uncertainty="both",color_by="variables_omitted",
    xlim=c(0,.15),ylim=c(0,.5),alpha=.35)
  expect_equal(q$coordinates$limits$x,c(0,.15))
  expect_equal(q$coordinates$limits$y,c(0,.5))
  expect_setequal(q$data$.bound,c("CS outer frontier","Sharp sieve approximation frontier"))
  expect_equal(length(unique(q$data$.object_id)), 2L)
  expect_equal(q$layers[[1]]$aes_params$linetype,"dashed")
  expect_length(unique(ggplot2::ggplot_build(q)$data[[2]]$group),2)
  expect_equal(tail(q$layers, 1)[[1]]$aes_params$alpha, .35)
  expect_error(l2_plot_radius_benchmarks(cs,bench,frontier_type="both"),"requires both")
  bench$metadata <- list(selection_source="sizes",X=c("X1","X2","X3"),p_z=1,max_per_pz=2,subset_selection="random")
  bench$results$omitted <- c("X1,X2","X2,X3")
  q <- l2_plot_radius_benchmarks(cs,bench,color_by="variables_omitted")
  expect_match(q$labels$caption,"There were 3 total covariates")
  expect_match(q$labels$caption,"up to 2 omission sets at random")
  expect_match(q$labels$caption,"Omission-radius points are descriptive estimates")
  expect_match(q$labels$caption,"frontier.*interpolated between grid points")
  expect_equal(tail(q$layers,1)[[1]]$data$label,c("X1, X2","X2, X3"))
  expect_gte(length(p$layers), 4L)
  expect_error(l2_plot_radius_benchmarks(
    structure(data.frame(delta_M = 0, delta_K = 0),
      class = c("jointbounds_l2_frontier", "data.frame")),
    bench, uncertainty = "simultaneous"), "requires every object")
  expect_error(l2_plot_radius_benchmarks(cs, bench, alpha = 1.1),
               "between zero and one")
})

test_that("explicit bound methods distinguish multiple frontier objects", {
  skip_if_not_installed("ggplot2")
  bench <- structure(list(results = data.frame(
    label = "Omit X1", omitted = "X1", n_omitted = 1L,
    delta_M = .05, delta_K = .18)),
    class = "jointbounds_l2_radius_benchmarks")
  make_band <- function(bound_method) structure(list(
    frontier = data.frame(delta_M = c(0, .1), estimate = c(.4, .3)),
    radius_x = "delta_M", radius_y = "delta_K",
    # Both use the same estimator label deliberately: bound_method must win.
    endpoint_estimator = "eif", bound_method = bound_method),
    class = "jointbounds_l2_calibration_band")
  p <- l2_plot_radius_benchmarks(
    list(sharp = make_band("sharp"), cs = make_band("cs")), bench,
    uncertainty = "none")
  expect_setequal(p$data$.bound,
    c("CS outer frontier", "Sharp sieve approximation frontier"))
  expect_equal(length(unique(p$data$.object_id)), 2L)
})

test_that("grid-only radius plot colors bound methods and makes them translucent", {
  skip_if_not_installed("ggplot2")
  bench <- structure(list(results = data.frame(
    label = c("Omit X1", "Omit X2"), omitted = c("X1", "X2"), n_omitted = c(1L, 1L),
    delta_M = c(.05, .12), delta_K = c(.18, .08))),
    class = "jointbounds_l2_radius_benchmarks")
  make_band <- function(shift, estimator, bound_method) structure(list(
    frontier = data.frame(delta_M = c(0, .1, .2), estimate = c(.4, .3, .2) + shift,
      pointwise_low = c(.35, .25, .15) + shift, pointwise_high = c(.45, .35, .25) + shift,
      simultaneous_low = c(.32, .22, .12) + shift, simultaneous_high = c(.48, .38, .28) + shift),
    radius_x = "delta_M", radius_y = "delta_K", endpoint_estimator = estimator,
    bound_method = bound_method, conf_level = .95),
    class = "jointbounds_l2_calibration_band")
  fr <- list(cs = make_band(0, "eif", "cs"), sharp = make_band(.05, "dr", "sharp"))
  p <- l2_plot_radius_benchmarks(fr, bench, interpolate = FALSE,
    uncertainty = "both", label_points = TRUE, bound_alpha = .5)
  b <- ggplot2::ggplot_build(p)
  # Two bound methods get two different colors, mapped through one scale.
  cols <- unique(unlist(lapply(b$data, function(d) if ("colour" %in% names(d)) d$colour)))
  expect_true(all(c("#D55E00", "#0072B2") %in% cols))
  # Frontier points and simultaneous error bars are translucent.
  alphas <- unlist(lapply(b$data, function(d) if ("alpha" %in% names(d)) unique(d$alpha)))
  expect_true(.5 %in% alphas)
  # Omission points are filled circles; they no longer use the colour scale.
  pt <- Filter(function(d) "fill" %in% names(d) && all(d$shape == 21), b$data)
  expect_length(pt, 1L)
  expect_equal(nrow(pt[[1]]), 2L)
  expect_equal(p$labels$colour, "Bound method")
  expect_equal(p$labels$fill, "Number omitted")
  expect_error(l2_plot_radius_benchmarks(fr, bench, interpolate = FALSE, bound_alpha = 2),
    "bound_alpha")
  # The interpolated version keeps its original encoding.
  q <- l2_plot_radius_benchmarks(fr, bench, interpolate = TRUE, uncertainty = "none")
  expect_equal(q$labels$fill, "Bound method")
  expect_equal(q$labels$colour, "Number omitted")
})

test_that("show_grid marks the evaluated grid points", {
  skip_if_not_installed("ggplot2")
  bench <- structure(list(results = data.frame(
    label = "Omit X1", omitted = "X1", n_omitted = 1L,
    delta_M = .05, delta_K = .18)),
    class = "jointbounds_l2_radius_benchmarks")
  gaps <- expand.grid(delta_M = c(0, .1, .2), delta_K = c(.02, .03, .04))
  band <- structure(list(
    frontier = data.frame(delta_M = c(0, .1, .2), estimate = c(.03, .03, .02),
      simultaneous_low = c(.02, .02, .02), simultaneous_high = c(.04, .04, .03)),
    gaps = gaps, radius_x = "delta_M", radius_y = "delta_K",
    bound_method = "sharp"), class = "jointbounds_l2_calibration_band")
  grid_layer <- function(p) Filter(function(d) nrow(d) == 9L &&
    all(c("x", "y") %in% names(d)) && all(d$shape == 20), ggplot2::ggplot_build(p)$data)
  expect_length(grid_layer(l2_plot_radius_benchmarks(band, bench, interpolate = FALSE)), 1L)
  # Off by default for the interpolated drawing, and switchable either way.
  expect_length(grid_layer(l2_plot_radius_benchmarks(band, bench, uncertainty = "none")), 0L)
  expect_length(grid_layer(l2_plot_radius_benchmarks(band, bench, interpolate = FALSE,
    show_grid = FALSE)), 0L)
  expect_length(grid_layer(l2_plot_radius_benchmarks(band, bench, show_grid = TRUE)), 1L)
  expect_error(l2_plot_radius_benchmarks(band, bench, show_grid = "yes"), "show_grid")
  # A frontier without a recorded grid warns only when the grid is requested.
  fr <- structure(data.frame(delta_M = c(0, .1), delta_K = c(.02, .03)),
    class = c("jointbounds_l2_frontier", "data.frame"),
    radius_x = "delta_M", radius_y = "delta_K", endpoint = "both", threshold = 0)
  expect_silent(l2_plot_radius_benchmarks(fr, bench, interpolate = FALSE))
  expect_warning(l2_plot_radius_benchmarks(fr, bench, interpolate = FALSE,
    show_grid = TRUE), "evaluated grid")
  attr(fr, "evaluated_grid") <- gaps
  expect_length(grid_layer(l2_plot_radius_benchmarks(fr, bench, interpolate = FALSE)), 1L)
})

test_that("large covariate sets are sampled without enumerating all combinations", {
  X <- paste0("x", 1:60)
  set.seed(1)
  r <- l2_pick_subsets(X, 55L, 4L, "random")
  expect_length(r, 4L); expect_true(all(lengths(r) == 55L))
  expect_equal(length(unique(lapply(r, paste, collapse = ","))), 4L)
  f <- l2_pick_subsets(X, 59L, 3L, "first")
  expect_equal(f[[1]], X[-60]); expect_equal(f[[2]], X[-59]); expect_equal(f[[3]], X[-58])
  g <- l2_pick_subsets(X, 3L, 2L, "first")
  expect_equal(g[[2]], X[c(1, 2, 4)])
  # Small problems still enumerate exactly.
  s <- l2_pick_subsets(c("a", "b", "c"), 2L, 10L, "first")
  expect_length(s, 3L)
  expect_equal(l2_pick_subsets(X, 0L, 3L), list(character()))
})

test_that("footnote overrides the caption and facet_by splits by number omitted", {
  skip_if_not_installed("ggplot2")
  bench <- structure(list(results = data.frame(
    label = c("Omit X1", "Omit X2", "Omit X1+X2"), omitted = c("X1", "X2", "X1,X2"),
    n_omitted = c(1L, 1L, 2L), delta_M = c(.05, .1, .15), delta_K = c(.03, .04, .05))),
    class = "jointbounds_l2_radius_benchmarks")
  band <- structure(list(
    frontier = data.frame(delta_M = c(0, .1, .2), estimate = c(.03, .03, .02)),
    radius_x = "delta_M", radius_y = "delta_K", bound_method = "sharp"),
    class = "jointbounds_l2_calibration_band")
  p0 <- l2_plot_radius_benchmarks(band, bench, uncertainty = "none")
  expect_match(p0$labels$caption, "total covariates")
  expect_equal(l2_plot_radius_benchmarks(band, bench, uncertainty = "none",
    footnote = "My note")$labels$caption, "My note")
  expect_null(l2_plot_radius_benchmarks(band, bench, uncertainty = "none",
    footnote = "")$labels$caption)
  expect_null(l2_plot_radius_benchmarks(band, bench, uncertainty = "none",
    footnote = FALSE)$labels$caption)
  expect_error(l2_plot_radius_benchmarks(band, bench, footnote = 3), "footnote")
  expect_s3_class(p0$facet, "FacetNull")
  p <- l2_plot_radius_benchmarks(band, bench, uncertainty = "none",
    interpolate = FALSE, facet_by = "number_omitted")
  expect_s3_class(p$facet, "FacetWrap")
  b <- ggplot2::ggplot_build(p)
  expect_equal(length(unique(b$layout$layout$PANEL)), 2L)
  expect_error(l2_plot_radius_benchmarks(band, bench, facet_by = "bad"))
})
