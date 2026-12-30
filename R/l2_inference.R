#' Multiplier simultaneous bands for L2 sensitivity endpoints
#'
#' Applies the standardized multiplier process described in the companion paper
#' to a collection of cross-fitted endpoint fits evaluated on the same ordered
#' observations.  This function uses the row-level estimated influence scores
#' returned by `l2_cs_crossfit()` and `l2_sharp_crossfit()`.
#'
#' @param fits A cross-fitted L2 fit, or a named list of such fits evaluated on
#'   the same observations.
#' @param estimator Endpoint estimator whose scores should be used.  Defaults to
#'   `"dr"` for sharp fits and `"eif"` for CS fits.
#' @param B Number of multiplier draws.
#' @param conf_level Simultaneous confidence level.
#' @param multiplier Either Rademacher or standard-normal multipliers.
#' @param seed Random seed.
#' @return An object containing long-form pointwise and simultaneous endpoint
#'   intervals, outward and inward bands (with an empty-interval indicator), the critical value, and the
#'   multiplier suprema.
#' @export
l2_multiplier_band <- function(fits, estimator = NULL, B = 1000L,
                               conf_level = .95,
                               multiplier = c("rademacher", "normal"),
                               seed = 1L) {
  multiplier <- match.arg(multiplier)
  B <- as.integer(B)
  if (length(B) != 1L || !is.finite(B) || B < 2L)
    stop("B must be an integer of at least two")
  if (length(conf_level) != 1L || !is.finite(conf_level) ||
      conf_level <= 0 || conf_level >= 1)
    stop("conf_level must lie strictly between zero and one")
  is_fit <- function(z) is.list(z) && is.data.frame(z$ate) && is.list(z$scores)
  if (is_fit(fits)) fits <- list(fits)
  if (!is.list(fits) || !length(fits) || any(!vapply(fits, is_fit, logical(1))))
    stop("fits must be a cross-fitted L2 fit or a nonempty list of such fits")
  if (is.null(names(fits))) names(fits) <- rep("", length(fits))
  blank <- !nzchar(names(fits))
  names(fits)[blank] <- paste0("theta_", which(blank))
  if (is.null(estimator)) {
    available <- unique(unlist(lapply(fits, function(z) as.character(z$ate$estimator))))
    estimator <- if ("dr" %in% available) "dr" else "eif"
  }
  if (length(estimator) != 1L || !nzchar(estimator))
    stop("estimator must be one nonempty name")

  columns <- list(); rows <- list(); h <- 0L; n <- NULL
  for (j in seq_along(fits)) {
    fit <- fits[[j]]
    for (endpoint in c("lower", "upper")) {
      rr <- fit$ate[fit$ate$estimator == estimator &
                      fit$ate$endpoint == endpoint, , drop = FALSE]
      key <- paste(estimator, endpoint, sep = "_")
      score <- fit$scores[[key]]
      if (nrow(rr) != 1L || is.null(score))
        stop("Fit ", names(fits)[j], " does not contain estimator '",
             estimator, "' and endpoint '", endpoint, "'")
      if (is.null(n)) n <- length(score)
      if (length(score) != n || any(!is.finite(score)))
        stop("All influence-score vectors must be finite and have a common length")
      h <- h + 1L
      score <- score - mean(score)
      columns[[h]] <- score
      rows[[h]] <- data.frame(grid_id = j, label = names(fits)[j],
        endpoint = endpoint, estimator = estimator, estimate = rr$estimate,
        se = stats::sd(score) / sqrt(n), stringsAsFactors = FALSE)
    }
  }
  score_matrix <- do.call(cbind, columns)
  colnames(score_matrix) <- paste0(
    vapply(rows, `[[`, character(1), "label"), "_",
    vapply(rows, `[[`, character(1), "endpoint"))
  sigma <- apply(score_matrix, 2L, stats::sd)
  regular <- is.finite(sigma) & sigma > 0
  if (!any(regular)) stop("All endpoint influence scores have zero variance")
  set.seed(seed)
  suprema <- numeric(B)
  for (b in seq_len(B)) {
    xi <- if (multiplier == "rademacher")
      sample(c(-1, 1), n, replace = TRUE) else stats::rnorm(n)
    process <- colSums(score_matrix[, regular, drop = FALSE] * xi) /
      (sqrt(n) * sigma[regular])
    suprema[b] <- max(abs(process))
  }
  critical <- unname(stats::quantile(suprema, conf_level, type = 8))
  zcrit <- stats::qnorm(1 - (1 - conf_level) / 2)
  results <- do.call(rbind, rows); rownames(results) <- NULL
  results$pointwise_low <- results$estimate - zcrit * results$se
  results$pointwise_high <- results$estimate + zcrit * results$se
  results$simultaneous_low <- results$estimate - critical * results$se
  results$simultaneous_high <- results$estimate + critical * results$se
  outward <- do.call(rbind, lapply(split(results, results$grid_id), function(z) {
    lo <- z[z$endpoint == "lower", , drop = FALSE]
    hi <- z[z$endpoint == "upper", , drop = FALSE]
    data.frame(grid_id = z$grid_id[1L], label = z$label[1L],
      estimator = estimator, lower = lo$estimate, upper = hi$estimate,
      outward_lower = lo$simultaneous_low,
      outward_upper = hi$simultaneous_high, stringsAsFactors = FALSE)
  }))
  rownames(outward) <- NULL
  # Preserve the order of the inward limits. A reversed pair is empty.
  inward <- outward[c("grid_id", "label", "estimator")]
  lo <- results[results$endpoint == "lower", , drop = FALSE]
  hi <- results[results$endpoint == "upper", , drop = FALSE]
  inward$inward_lower <- lo$simultaneous_high[match(inward$grid_id, lo$grid_id)]
  inward$inward_upper <- hi$simultaneous_low[match(inward$grid_id, hi$grid_id)]
  inward$empty <- inward$inward_lower > inward$inward_upper
  out <- list(results = results, outward = outward, inward = inward,
    seed = seed, critical_value = critical,
    scores = score_matrix, suprema = suprema,
    conf_level = conf_level, multiplier = multiplier,
    estimator = estimator, n = n, B = B, call = match.call())
  class(out) <- "jointbounds_l2_multiplier_band"
  out
}

#' Cross-fitted L2 sensitivity surface with simultaneous bands
#'
#' Evaluates either the CS or sharp estimator over a sensitivity grid using a
#' common fold split, then applies `l2_multiplier_band()` jointly over both ATE
#' endpoints and every evaluated grid point.
#'
#' @inheritParams l2_bounds
#' @param grid A nonempty data frame containing the sensitivity-radius columns.
#'   The primary net model uses `delta_M` and `delta_K`; the separated model
#'   uses `delta_R` and `delta_K`. The legacy name `delta_A` is accepted in
#'   place of `delta_K`. Columns may also be arm-specific by ending in `_0`
#'   and `_1`.
#' @param bound_method Use the influence-function CS estimator or the sharp
#'   cross-fitted estimator.
#' @param estimator Estimator passed to `l2_multiplier_band()`; defaults to
#'   `"eif"` for CS and `"dr"` for sharp bounds.
#' @param B Number of multiplier draws.
#' @param conf_level Simultaneous confidence level.
#' @param multiplier Multiplier distribution.
#' @param keep_fits Retain the potentially large list of pointwise fits.
#' @param nuisance_fit Optional `l2_initial_fit()` object; reuses structural
#'   predictions and fold settings at every grid point. Learners for newly
#'   fitted derivative or moment regressions can be supplied through
#'   `sl_lib_second_stage` (or an explicit `sl_libs` or `sl_lib_outcome`) in
#'   `...` and are not overwritten by the structural cache.
#' @param ... Additional arguments passed to `l2_cs_crossfit()` or
#'   `l2_sharp_crossfit()`. For example, `sl_libs` supplies a common learner
#'   library, model-specific library arguments override it, and `basis` sets
#'   the sharp balance formula (NULL balances covariate means). `clip` sets both
#'   probability thresholds; `propensity_clip` and `response_clip` override it.
#'   `learner_fallback = "glm"` explicitly allows a warned GLM substitute
#'   after a failed SuperLearner fit; the default is to stop.
#' @return A multiplier-band object augmented with the sensitivity grid.
#' @section Predictor diagnostics:
#'   `predictor_diagnostics` records fold/model-specific design rank, constant
#'   predictors, duplicate columns and numerical dependencies. Checks warn
#'   without removing predictors, including SL.glm internal training subsets.
#' @section Finding problem grid points:
#'   `learner_diagnostics` has one row per nuisance or second-stage regression
#'   and grid point (failed library members, an all-zero SuperLearner ensemble,
#'   and the size of the regression response). `dual_diagnostics` keeps the
#'   sharp-dual optimizer table of every fit. `grid_diagnostics` summarises each
#'   grid point; `l2_grid_flags()` returns the points with optimizer or learner
#'   flags, `l2_sharp_summary()` ranks every issue found, and
#'   `l2_inspect_grid_point()` refits one of them and reports what
#'   went wrong. A failure at any grid point stops the run and names the point.
#' @param reduced_margin Optional slack threshold in squared-radius units.
#'   With outcome_support, estimates sharp net bands using cell proportions
#'   and reduced primal programs. Requires ECOSolveR, a stable saddle point
#'   and separated decisions. Only basis is accepted in ... in this mode.
#' @param outcome_support Fixed numeric support shared by every arm and X
#'   cell. Each cell needs every response value and some nonrespondents.
#' @export
l2_sensitivity_band <- function(data, Y, A, C, X, grid,
                                delta = c(1, 1),
                                model = c("net", "separated"),
                                bound_method = c("cs", "sharp"),
                                estimator = NULL, B = 1000L,
                                conf_level = .95,
                                multiplier = c("rademacher", "normal"),
                                seed = 1L, keep_fits = FALSE, nuisance_fit = NULL, ...,
                                reduced_margin = NULL, outcome_support = NULL) {
  model <- match.arg(model); bound_method <- match.arg(bound_method)
  multiplier <- match.arg(multiplier)
  if (!is.data.frame(grid) || !nrow(grid))
    stop("grid must be a nonempty data frame")
  dots <- list(...)
  if (!is.null(reduced_margin) || !is.null(outcome_support)) {
    if (model != "net" || bound_method != "sharp" || !is.null(nuisance_fit) ||
        (!is.null(estimator) && !identical(estimator,"eif")) ||
        any(!names(dots) %in% "basis") || (length(dots) && is.null(names(dots))))
      stop("Reduced bands require sharp net estimates, estimator='eif', and only basis in ...")
    return(l2_cell_band(data,Y,A,C,X,grid,outcome_support,reduced_margin,dots$basis,
                        B,conf_level,multiplier,seed,keep_fits))
  }
  if ("saturation_tol" %in% names(dots))
    stop("saturation_tol is only available in l2_sensitivity_grid(). ",
         "One-step estimates and confidence bands require separate grid fits.",
         call. = FALSE)
  if (length(dots) && (is.null(names(dots)) || any(!nzchar(names(dots)))))
    stop("All arguments supplied through ... must be named")
  fits <- vector("list", nrow(grid))
  names(fits) <- paste0("grid_", seq_len(nrow(grid)))
  for (i in seq_len(nrow(grid))) {
    row <- grid[i, , drop = FALSE]
    args <- l2_grid_point_args(row, data, Y, A, C, X, delta, model, seed,
                               conf_level, nuisance_fit, dots)
    fits[[i]] <- tryCatch(
      if (bound_method == "cs") do.call(l2_cs_crossfit, args) else
        do.call(l2_sharp_crossfit, args),
      error = function(e) stop(sprintf(
        "Grid point %d (%s) failed: %s\nRefit just this point with l2_inspect_grid_point(..., grid = grid, grid_id = %d, bound_method = \"%s\") for a report of the failing regression and optimizer.",
        i, l2_grid_label(row), conditionMessage(e), i, bound_method),
        call. = FALSE))
  }
  if (is.null(estimator)) estimator <- if (bound_method == "cs") "eif" else "dr"
  out <- l2_multiplier_band(fits, estimator = estimator, B = B,
    conf_level = conf_level, multiplier = multiplier, seed = seed)
  checks <- lapply(seq_along(fits),function(i) {
    z <- fits[[i]]$predictor_diagnostics
    if (is.null(z) || !nrow(z)) return(NULL)
    cbind(grid_id=i,z)
  })
  out$predictor_diagnostics <- do.call(rbind,checks)
  learners <- lapply(seq_along(fits), function(i) {
    z <- fits[[i]]$learner_diagnostics
    if (is.null(z) || !nrow(z)) return(NULL)
    cbind(grid_id = i, z)
  })
  out$learner_diagnostics <- do.call(rbind, learners)
  duals <- lapply(seq_along(fits), function(i) {
    z <- fits[[i]]$diagnostic_table
    if (is.null(z) || !nrow(z)) return(NULL)
    cbind(grid_id = i, z)
  })
  out$dual_diagnostics <- do.call(rbind, duals)
  out$grid_diagnostics <- l2_grid_diagnostics(fits, grid)
  bad_points <- which(l2_grid_bad(out$grid_diagnostics))
  if (length(bad_points))
    warning(sprintf(
      "%d of %d grid points have optimizer or learner flags (grid_id: %s%s). See l2_grid_flags() and inspect one with l2_inspect_grid_point().",
      length(bad_points), nrow(grid),
      paste(utils::head(bad_points, 20L), collapse = ", "),
      if (length(bad_points) > 20L) ", ..." else ""), call. = FALSE)
  out$baseline <- fits[[1L]]$baseline
  out$grid <- grid
  out$results <- cbind(grid[out$results$grid_id, , drop = FALSE], out$results)
  out$outward <- cbind(grid[out$outward$grid_id, , drop = FALSE], out$outward)
  out$inward <- cbind(grid[out$inward$grid_id, , drop = FALSE], out$inward)
  out$bound_method <- bound_method; out$model <- model
  out$reused_nuisance_fit <- !is.null(nuisance_fit)
  if (!is.null(nuisance_fit)) out$benchmark_reference <- nuisance_fit$benchmark_reference
  if (isTRUE(keep_fits)) out$fits <- fits
  class(out) <- c("jointbounds_l2_sensitivity_band", class(out))
  out
}
