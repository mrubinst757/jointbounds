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

# Identify invalid inputs separately from a valid but unbounded crossing.
l2_tipping_issues <- function(out, fields) {
  g <- out$gaps
  bad <- !is.finite(as.matrix(g[fields]))
  rows <- which(rowSums(bad) > 0L)
  if (!length(rows)) return(NULL)
  shown <- utils::head(rows, 5L)
  details <- vapply(shown, function(i) {
    cols <- fields[bad[i, ]]
    paste0("grid_id=", g$grid_id[i], " (", out$radius_x, "=", g[[out$radius_x]][i],
      ", ", out$radius_y, "=", g[[out$radius_y]][i], ", ", g$endpoint[i], ") ",
      paste(paste0(cols, "=", unlist(g[i, cols, drop = FALSE], use.names = FALSE)),
            collapse = ", "))
  }, character(1))
  paste0(length(rows), " affected endpoint row(s). ",
         paste(details, collapse = "; "),
         if (length(rows) > length(shown)) " (first 5 shown)" else "")
}

# The two oriented gaps L - c and c - U are convex in the K budget.
# Only the inward chords certify inclusion. Exclusion uses nesting.
l2_continuous_tipping <- function(out) {
  rx <- out$radius_x
  ry <- out$radius_y
  if (!rx %in% c("delta_M", "delta_R") || !ry %in% c("delta_K", "delta_A"))
    stop("Continuous tipping requires a fixed missingness radius and a common confounding radius")
  ans <- out$grid_frontier
  for (i in seq_len(nrow(ans))) {
    z <- out$gaps[out$gaps[[rx]] == ans[[rx]][i], , drop = FALSE]
    s <- sort(unique(z[[ry]]))
    gaps <- function(column) {
      vapply(unique(z$endpoint), function(ep) {
        r <- z[z$endpoint == ep, , drop = FALSE]
        r[[column]][match(s, r[[ry]])]
      }, numeric(length(s)))
    }
    # Crossing accepts either one or both oriented gaps.
    crossing <- function(column)
      sqrt(l2_frontier_crossing(s^2, gaps(column), interpolate = TRUE))
    ans$estimate[i] <- crossing("gap")
    for (kind in c("pointwise", "simultaneous")) {
      low <- paste0(kind, "_low")
      high <- paste0(kind, "_high")
      if (kind == "pointwise" && any(!is.finite(c(z[[low]], z[[high]])))) {
        ans[[low]][i] <- ans[[high]][i] <- NA_real_
        next
      }
      excluded <- matrix(gaps(low), nrow = length(s)) > 0
      lo <- max(c(0, s[rowSums(excluded) > 0]))
      hi <- crossing(high)
      if (is.finite(hi) && hi < lo) {
        warning("Inconsistent ", kind, " bands at ", rx, " = ", ans[[rx]][i],
                "; reporting the uninformative interval [0, Inf).", call. = FALSE)
        lo <- 0
        hi <- NA_real_
      }
      ans[[low]][i] <- lo
      ans[[high]][i] <- hi
    }
  }
  ans
}

#' Confidence bands for a fixed-target tipping frontier
#'
#' The default compares the baseline AIPW estimate to the fixed target.
#' Above the target, the grid estimate and its limits use the first crossings
#' of the lower endpoint and its lower and upper confidence limits, respectively.
#' Below the target, use the upper endpoint and its upper and lower limits.
#' The critical value covers only the selected endpoint(s) across the grid.
#' Direction selection requires
#' a consistent baseline and a fixed population contrast away from zero.
#' Use endpoint = "both" near a tie to require both inequalities. This is
#' also the fallback for a missing or tied baseline.
#' NA for the high limit means no finite upper limit was
#' established on the grid. The frontier table may instead show descriptive
#' interpolation if requested. Bootstrap settings default to those stored
#' in the surface unless explicitly overridden.
#' @param surface Output from `l2_sensitivity_band(..., keep_fits = TRUE)`.
#'
#' Continuous inference is the default for common radii with all other
#' settings and any balance functions held fixed. At each missingness radius,
#' nesting gives a lower limit from the largest excluded confounding radius
#' (or zero). Inward chords in squared confounding radius give the upper limit.
#' Simultaneous limits are tightened across rows by nesting. Use l2_tipping_at()
#' for intermediate missingness radii. Its lower limit uses the next row and
#' its upper limit uses convexity of the squared frontier in squared missingness
#' radius. This relies on valid simultaneous grid bands. NA for an upper limit
#' means no finite certificate. Chord estimates are descriptive.
#' Nonfinite pointwise limits trigger a warning and leave both pointwise
#' frontier limits unavailable at the affected missingness radii. Estimates
#' and simultaneous limits remain available when their inputs are finite.
#' Use continuous = FALSE for grid crossings only. Explicit interpolate = TRUE
#' retains the legacy descriptive option when continuous is omitted.
#' @param nonfinite Default "error" retains strict continuous validation.
#' "omit" removes a radius pair if any selected endpoint has a nonfinite
#' contrast or standard error, before computing critical values. Both endpoints
#' must be usable when endpoint = "both". Rows with no retained pairs disappear.
#' Continuous inference spans only the retained missingness range. Data-dependent
#' omission can invalidate the nominal coverage guarantee.
#' @param baseline Optional baseline ATE estimate overriding the stored AIPW estimate.
#' @param endpoint One of "auto", "both", "lower" or "upper".
#' @param continuous Use continuous tipping limits on both axes (default).
#' @param threshold Fixed target, usually zero.
#' @param ... Arguments to `l2_calibration_band()`, such as `B`, `conf_level`,
#'   `radius_x`, `radius_y`, and `interpolate`.
#' @return A calibration-band object with `target_type = "fixed"`. The
#'   `compatibility` table contains estimated, inner, and outer grid sets.
#'   With omission enabled, `omitted` lists offending endpoint rows by original grid ID.
#' @export
l2_tipping_band <- function(surface, threshold = 0, ..., continuous = TRUE,
                            endpoint = c("auto", "both", "lower", "upper"),
                            baseline = NULL, nonfinite = c("error", "omit")) {
  nonfinite <- match.arg(nonfinite)
  if (length(threshold) != 1L || !is.finite(threshold))
    stop("threshold must be one finite number")
  if (is.null(surface$fits) || !length(surface$fits))
    stop("surface must retain fits; use keep_fits = TRUE")
  if (is.null(baseline)) baseline <- surface$benchmark_reference$estimates[["aipw"]]
  if (is.null(baseline)) baseline <- surface$baseline
  endpoint <- l2_tipping_endpoint(match.arg(endpoint), baseline, threshold)
  n <- length(surface$fits[[1L]]$scores[[1L]])
  benchmark <- structure(list(results = data.frame(benchmark_id = 1L,
    label = "fixed target", estimator = "aipw", full_estimate = threshold,
    reduced_estimate = threshold), full_scores = list(aipw = numeric(n)),
    target_scores = list(`1_aipw` = numeric(n)), fixed_target = TRUE,
    nonfinite = nonfinite),
    class = "jointbounds_l2_benchmarks")
  dots <- list(...)
  if (missing(continuous) && isTRUE(dots$interpolate)) continuous <- FALSE
  if (!is.logical(continuous) || length(continuous) != 1L || is.na(continuous))
    stop("continuous must be TRUE or FALSE")
  if (continuous) {
    if (isTRUE(dots$interpolate))
      stop("Use continuous = TRUE without descriptive interpolate = TRUE")
    grid <- surface$grid
    rx <- if (identical(surface$model, "separated")) "delta_R" else "delta_M"
    ry <- if ("delta_K" %in% names(grid)) "delta_K" else "delta_A"
    if (!all(c(rx, ry) %in% names(grid)) ||
        (!is.null(dots$radius_x) && !identical(dots$radius_x, rx)) ||
        (!is.null(dots$radius_y) && !identical(dots$radius_y, ry)) ||
        any(grepl("^delta_(M|R|A|K)_[01]$", names(grid))))
      stop("Continuous tipping requires common missingness and confounding radii")
    if (anyDuplicated(grid[c(rx, ry)]) ||
        !all(vapply(grid[c(rx, ry)], function(v)
          is.numeric(v) && all(is.finite(v) & v >= 0), logical(1))))
      stop("Supply unique pairs of finite, nonnegative radii")
    for (nm in intersect(c("delta", "delta_0", "delta_1"), names(grid)))
      if (length(unique(grid[[nm]])) > 1L)
        stop("Hold the prevalence cap fixed for continuous tipping")
    dots$radius_x <- rx
    dots$radius_y <- ry
  }
  if (any(names(dots) %in% c("calibration", "alpha", "active_endpoint",
                             "benchmark_estimator", "benchmarks")))
    stop("Tipping bands use a fixed target. Select direction with endpoint")
  # Use the surface draw settings for the selected endpoints.
  for (nm in c("B", "conf_level", "multiplier", "seed"))
    if (!nm %in% names(dots) && !is.null(surface[[nm]]))
      dots[[nm]] <- surface[[nm]]
  if (!"endpoint_estimator" %in% names(dots) && !is.null(surface$estimator))
    dots$endpoint_estimator <- surface$estimator
  out <- do.call(l2_calibration_band, c(list(surface = surface,
    benchmarks = benchmark, calibration = "signed", active_endpoint = endpoint), dots))
  # Selected gaps are oriented <= 0: lower - target and target - upper.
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
  out$continuous <- continuous
  if (continuous) {
    invalid <- l2_tipping_issues(out, c("gap", "se", "simultaneous_low", "simultaneous_high"))
    if (!is.null(invalid))
      stop("Continuous tipping requires finite endpoint contrasts, standard errors and simultaneous limits. ",
           invalid, ". Inspect $gaps with continuous = FALSE and check l2_grid_flags(surface).",
           call. = FALSE)
    missing_pointwise <- l2_tipping_issues(out, c("pointwise_low", "pointwise_high"))
    if (!is.null(missing_pointwise)) {
      warning("Nonfinite pointwise limits. ", missing_pointwise,
              ". Pointwise frontier limits are NA at affected missingness radii. ",
              "Simultaneous inference is retained.", call. = FALSE)
      g <- out$gaps
      affected <- g[[rx]][!is.finite(g$pointwise_low) | !is.finite(g$pointwise_high)]
      out$grid_frontier[grid_frontier[[rx]] %in% affected,
                        c("pointwise_low", "pointwise_high")] <- NA_real_
    }
    out$continuous_frontier <- l2_tighten_tipping(l2_continuous_tipping(out))
    out$frontier <- out$continuous_frontier
    out$inference_note <- paste("Use l2_tipping_at() for simultaneous limits between missingness radii.",
      "The chord estimate is descriptive. NA upper limits are unbounded.")
  }
  out$nonfinite <- nonfinite
  if (NROW(out$omitted)) {
    ids <- unique(out$omitted$grid_id)
    msg <- paste0("Omitted ", length(ids), " grid point(s) with nonfinite contrasts or standard errors ",
                  "(grid_id: ", paste(utils::head(ids, 10L), collapse = ", "),
                  if (length(ids) > 10L) ", ..." else "",
                  "). See $omitted. Data-dependent omission can invalidate nominal coverage.")
    warning(msg, call. = FALSE)
    out$inference_note <- paste(out$inference_note, msg)
  }
  out$baseline <- baseline
  out$endpoint <- endpoint
  out$target_type <- "fixed"
  out$threshold <- threshold
  out$call <- match.call()
  out
}
