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
#'   and the size of the regression response). For sharp fits, inspect
#'   `dual_diagnostics$mass_residual_scale` for the propensity projection
#'   residual RMS. Set `diagnostic_control = list(mass_residual_warn = 0.01)`
#'   to specify the warning threshold (zero disables this flag).
#'   `dual_diagnostics` keeps the
#'   sharp-dual optimizer table of every fit. `grid_diagnostics` summarises each
#'   grid point; `l2_grid_flags()` returns the points with optimizer or learner
#'   flags, `l2_sharp_summary()` ranks every issue found, and
#'   `l2_inspect_grid_point()` refits one of them and reports what
#'   went wrong.
#' @param on_error Continue after failed fits (default), keeping NA rows and
#'   recording errors in failures, or use "stop" to stop on the first error.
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
                                reduced_margin = NULL, outcome_support = NULL,
                                on_error = c("continue","stop")) {
  on_error <- match.arg(on_error)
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
                        B,conf_level,multiplier,seed,keep_fits,on_error))
  }
  if ("saturation_tol" %in% names(dots))
    stop("saturation_tol is only available in l2_sensitivity_grid(). ",
         "One-step estimates and confidence bands require separate grid fits.",
         call. = FALSE)
  if (length(dots) && (is.null(names(dots)) || any(!nzchar(names(dots)))))
    stop("All arguments supplied through ... must be named")
  fits <- vector("list", nrow(grid))
  names(fits) <- paste0("grid_", seq_len(nrow(grid)))
  if (is.null(estimator)) estimator <- if (bound_method == "cs") "eif" else "dr"
  for (i in seq_len(nrow(grid))) {
    fits[[i]] <- tryCatch({
      row <- grid[i, , drop = FALSE]
      args <- l2_grid_point_args(row, data, Y, A, C, X, delta, model, seed,
                                conf_level, nuisance_fit, dots)
      fit <- if (bound_method == "cs") do.call(l2_cs_crossfit, args) else
        do.call(l2_sharp_crossfit, args)
      for (ep in c("lower","upper")) {
        v <- fit$scores[[paste(estimator,ep,sep="_")]]
        value <- fit$ate$estimate[fit$ate$estimator==estimator & fit$ate$endpoint==ep]
        if (length(value)!=1L || !is.finite(value) || length(v)!=nrow(data) ||
            any(!is.finite(v))) stop("Missing or nonfinite ",estimator," ",ep," estimate or scores")
      }
      fit
    },error=function(e) l2_grid_failure(e,i,grid,bound_method,on_error))
  }
  combined <- l2_grid_combine(fits,grid,estimator,B,conf_level,multiplier,seed)
  out <- combined$out
  fits <- combined$fits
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
  failed <- out$failures$grid_id
  if (length(failed)) {
    out$grid_diagnostics$n_flagged[failed] <- 1L
    out$grid_diagnostics$flagged_codes[failed] <- "fit_failed"
  }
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

# Preserve the original grid IDs even when the multiplier process can
# only be computed on a subset. Failed fits never supply bootstrap draws.
l2_grid_failure <- function(e, i, grid, method, on_error) {
  msg <- sprintf(paste0("Grid point %d (%s) failed: %s. ",
    "Refit using l2_inspect_grid_point(..., grid_id = %d, bound_method = '%s')."),
    i,l2_grid_label(grid[i,,drop=FALSE]),conditionMessage(e),i,method)
  if (on_error=="stop") stop(msg,call.=FALSE)
  list(fit_error=msg)
}

l2_grid_combine <- function(fits, grid, estimator, B, conf_level, multiplier, seed) {
  bad <- which(vapply(fits,function(f) !is.null(f$fit_error),logical(1)))
  good <- setdiff(seq_along(fits),bad)
  if (!length(good)) stop(fits[[1]]$fit_error," No grid point succeeded.",call.=FALSE)
  out <- l2_multiplier_band(fits[good],estimator,B,conf_level,multiplier,seed)
  out$failures <- data.frame(grid_id=bad,grid[bad,,drop=FALSE],
    error=vapply(fits[bad],"[[",character(1),"fit_error"),row.names=NULL)
  out$baseline <- fits[[good[1L]]]$baseline
  if (length(bad)) {
    warning(length(bad)," grid point(s) failed (grid_id ",
      paste(utils::head(bad,20L),collapse=", "),"). See $failures. Bands use successful points only. ",
      "Data-dependent omissions need not preserve nominal coverage.",call.=FALSE)
    for (k in c("results","outward","inward")) {
      z <- out[[k]]
      index <- if (k=="results") rep(seq_along(fits),each=2L) else seq_along(fits)
      if (k=="results") {
        z <- out[[k]][2L*match(index,good)-rep(1:0,length(fits)),,drop=FALSE]
        z$endpoint <- rep(c("lower","upper"),length(fits))
      } else z <- z[match(index,good), ,drop=FALSE]
      z$grid_id <- index
      z$label <- names(fits)[index]
      z$estimator <- estimator
      rownames(z) <- NULL
      out[[k]] <- z
    }
    scores <- matrix(NA_real_,out$n,2L*length(fits))
    scores[,as.vector(rbind(2L*good-1L,2L*good))] <- out$scores
    colnames(scores) <- paste(out$results$label,out$results$endpoint,sep="_")
    out$scores <- scores
    template <- fits[[good[1L]]]
    for (i in bad) {
      a <- template$ate
      a[vapply(a,is.numeric,logical(1))] <- NA_real_
      fits[[i]]$ate <- a
      fits[[i]]$scores <- lapply(template$scores,function(x) rep(NA_real_,length(x)))
    }
  }
  list(out=out,fits=fits)
}
