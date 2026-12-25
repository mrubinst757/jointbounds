# Internal joint covariance estimates, retaining singular matrices.
l2_joint_covariance <- function(scores) {
  estimators <- unique(sub("_(lower|upper)$", "", names(scores)))
  influence <- lapply(estimators, function(est) {
    z <- cbind(lower = scores[[paste0(est, "_lower")]],
               upper = scores[[paste0(est, "_upper")]])
    stats::cov(z)
  })
  names(influence) <- estimators
  n <- length(scores[[1L]])
  list(influence = influence, estimate = lapply(influence, function(z) z / n))
}

# First point satisfying every oriented inequality (each column <= 0).
l2_frontier_crossing <- function(x, y, interpolate = FALSE) {
  y <- matrix(y, nrow = length(x))
  for (k in seq_along(x)) {
    if (all(is.finite(y[k, ])) && all(y[k, ] <= 0)) return(x[k])
    if (!interpolate || k == length(x) ||
        any(!is.finite(y[c(k, k + 1L), ]))) next
    lo <- 0; hi <- 1
    for (j in seq_len(ncol(y))) {
      a <- y[k, j]; slope <- y[k + 1L, j] - a
      if (slope > 0) hi <- min(hi, -a / slope)
      else if (slope < 0) lo <- max(lo, -a / slope)
      else if (a > 0) hi <- -Inf
    }
    if (lo <= hi) return(x[k] + lo * (x[k + 1L] - x[k]))
  }
  NA_real_
}

#' Confidence bands for a fixed-target tipping frontier
#'
#' Inverts both endpoint contrast bands for a fixed, nonestimated target.
#' Unlike calibration, no benchmark influence score is subtracted.
#'
#' The grid_frontier table always uses evaluated radii. Its estimate is the
#' first radius where the estimated interval contains the target. The low
#' limit uses the first outer crossing. The high limit uses the first inner
#' crossing, requiring the upper confidence limit of the lower endpoint to
#' be at or below the target AND the lower confidence limit of the upper
#' endpoint to be at or above it. Reversed inner limits give an empty set
#' at that radius. NA for the high limit means no finite upper limit was
#' established on the grid. The frontier table may instead show descriptive
#' interpolation if requested. Bootstrap settings default to those stored
#' in the surface unless explicitly overridden.
#' @param surface Output from `l2_sensitivity_band(..., keep_fits = TRUE)`.
#' @param threshold Fixed target, usually zero.
#' @param ... Arguments to `l2_calibration_band()`, such as `B`, `conf_level`,
#'   `radius_x`, `radius_y`, and `interpolate`. Both endpoints are always used.
#' @return A calibration-band object with `target_type = "fixed"`. The
#'   `compatibility` table contains estimated, inner, and outer grid sets.
#' @export
l2_tipping_band <- function(surface, threshold = 0, ...) {
  if (length(threshold) != 1L || !is.finite(threshold))
    stop("threshold must be one finite number")
  if (is.null(surface$fits) || !length(surface$fits))
    stop("surface must retain fits; use keep_fits = TRUE")
  n <- length(surface$fits[[1L]]$scores[[1L]])
  benchmark <- structure(list(results = data.frame(benchmark_id = 1L,
    label = "fixed target", estimator = "aipw", full_estimate = threshold,
    reduced_estimate = threshold), full_scores = list(aipw = numeric(n)),
    target_scores = list(`1_aipw` = numeric(n)), fixed_target = TRUE),
    class = "jointbounds_l2_benchmarks")
  dots <- list(...)
  if (any(names(dots) %in% c("calibration", "alpha", "active_endpoint",
                             "benchmark_estimator", "benchmarks")))
    stop("Tipping bands use a fixed target and both endpoints")
  # Invert the same simultaneous band as the supplied surface by default.
  for (nm in c("B", "conf_level", "multiplier", "seed"))
    if (!nm %in% names(dots) && !is.null(surface[[nm]]))
      dots[[nm]] <- surface[[nm]]
  if (!"endpoint_estimator" %in% names(dots) && !is.null(surface$estimator))
    dots$endpoint_estimator <- surface$estimator
  out <- do.call(l2_calibration_band, c(list(surface = surface,
    benchmarks = benchmark, calibration = "signed", active_endpoint = "both"), dots))
  # Both gaps are oriented <= 0: lower - target and target - upper.
  # Use the actual grid sets for inference, even when smooth curves are requested.
  sets <- out$compatibility
  rx <- out$radius_x
  ry <- out$radius_y
  grid_frontier <- out$frontier
  columns <- c(estimate = "estimate", pointwise_low = "pointwise_outer",
    pointwise_high = "pointwise_inner", simultaneous_low = "simultaneous_outer",
    simultaneous_high = "simultaneous_inner")
  for (nm in names(columns)) {
    grid_frontier[[nm]] <- vapply(grid_frontier[[rx]], function(r) {
      hit <- sets[[ry]][sets[[rx]] == r & sets[[columns[[nm]]]]]
      if (length(hit)) min(hit) else NA_real_
    }, numeric(1))
  }
  out$grid_frontier <- grid_frontier
  if (!out$interpolate) out$frontier <- grid_frontier
  out$target_type <- "fixed"
  out$threshold <- threshold
  out$call <- match.call()
  out
}
