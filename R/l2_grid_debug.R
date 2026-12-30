#' Inspect one point of a sensitivity grid
#'
#' Re-fits a single grid point exactly as `l2_sensitivity_band()` would, but
#' never stops on a fitting error. It returns a report of what happened: the
#' fit (when it succeeds), the error and the regression it came from (when it
#' does not), every warning with its context, the log of each nuisance and
#' second-stage regression, and the optimizer diagnostics of the sharp dual with
#' a plain-language reading of each flag.
#'
#' Use it on a grid point that `l2_grid_flags()` or a failed run points to. The
#' arguments mirror `l2_sensitivity_band()`; pass the same `data`, columns,
#' `delta`, `model`, `bound_method`, `seed`, `nuisance_fit`, and the same
#' extra arguments in `...` (learner libraries, `folds`, `basis`, `control`,
#' ...) so the point is refit identically.
#'
#' @inheritParams l2_sensitivity_band
#' @param grid The sensitivity grid passed to `l2_sensitivity_band()`. Required
#'   when `grid_id` is used.
#' @param grid_id Row of `grid` to refit. Exactly one of `grid_id` and `radii`
#'   must be supplied.
#' @param radii A named vector or list with the radius columns for one point,
#'   for example `c(delta_M = .5, delta_K = 1)`. Use this to probe a point that
#'   is not on the grid.
#' @param bound_method `"cs"` or `"sharp"`, as in `l2_sensitivity_band()`.
#' @return An object of class `jointbounds_l2_grid_point` with elements
#'   `status` (`"ok"`, `"flagged"` or `"error"`), `fit`, `error`,
#'   `failed_context`, `trace`, `warnings`, `learners` (one row per regression),
#'   `dual` (optimizer diagnostics with explanations, sharp bounds only),
#'   `predictor_diagnostics`, `radii`, and `settings`.
#' @details The `learners` table is the quickest way to see whether a
#'   SuperLearner failure is a symptom of the dual optimizer. At a grid point
#'   where the sharp dual runs away (multipliers near zero), the second-stage
#'   responses (`stage == "second_stage"`) become enormous. Responses near
#'   `1e153` overflow the squared residuals inside `glm()`, so `SL.glm` fails in
#'   every fold, and much smaller ones can already drive the NNLS ensemble
#'   weights to zero. Either way the regression returns zeros and the doubly
#'   robust correction is lost at that point.
#' @examples
#' \dontrun{
#' band <- l2_sensitivity_band(d, "Y", "A", "C", X, grid, bound_method = "sharp")
#' l2_grid_flags(band)
#' pt <- l2_inspect_grid_point(d, "Y", "A", "C", X, grid, grid_id = 7,
#'                             bound_method = "sharp")
#' pt
#' pt$learners
#' }
#' @export
l2_inspect_grid_point <- function(data, Y, A, C, X, grid = NULL,
                                  grid_id = NULL, radii = NULL,
                                  delta = c(1, 1),
                                  model = c("net", "separated"),
                                  bound_method = c("cs", "sharp"),
                                  seed = 1L, conf_level = .95,
                                  nuisance_fit = NULL, ...) {
  model <- match.arg(model); bound_method <- match.arg(bound_method)
  if (!is.null(grid_id) && !is.null(radii))
    stop("Supply either grid_id or radii, not both")
  if (is.null(grid_id) && is.null(radii))
    stop("Supply grid_id (a row of grid) or radii (one point)")
  if (!is.null(grid_id)) {
    if (!is.data.frame(grid) || !nrow(grid))
      stop("grid must be the nonempty data frame given to l2_sensitivity_band() when grid_id is used")
    if (length(grid_id) != 1L || !is.numeric(grid_id) || !is.finite(grid_id) ||
        grid_id != round(grid_id) || grid_id < 1 || grid_id > nrow(grid))
      stop("grid_id must be one row number of grid (1 to ", nrow(grid), ")")
    row <- grid[grid_id, , drop = FALSE]
  } else {
    if (!is.numeric(unlist(radii)) || is.null(names(radii)) ||
        any(!nzchar(names(radii))))
      stop("radii must be a named numeric vector or list")
    row <- as.data.frame(as.list(radii))
  }
  dots <- list(...)
  if (length(dots) && (is.null(names(dots)) || any(!nzchar(names(dots)))))
    stop("All arguments supplied through ... must be named")
  args <- l2_grid_point_args(row, data, Y, A, C, X, delta, model, seed,
                             conf_level, nuisance_fit, dots)
  fn <- if (bound_method == "cs") "l2_cs_crossfit" else "l2_sharp_crossfit"

  log <- l2_learner_log_start()
  on.exit(l2_learner_log_stop(), add = TRUE)
  caught <- character(); trace <- character()
  t0 <- proc.time()[["elapsed"]]
  fit <- tryCatch(withCallingHandlers(do.call(fn, args),
    warning = function(w) {
      caught <<- c(caught, conditionMessage(w)); invokeRestart("muffleWarning")
    },
    error = function(e) {
      trace <<- l2_trace_names(sys.calls())
    }), error = identity)
  elapsed <- proc.time()[["elapsed"]] - t0

  error <- if (inherits(fit, "error")) fit else NULL
  if (!is.null(error)) fit <- NULL
  learners <- if (length(log$rows)) unique(do.call(rbind, log$rows)) else
    data.frame()
  failed_context <- if (nrow(learners) && any(learners$status == "error"))
    utils::tail(learners$context[learners$status == "error"], 1L) else ""
  dual <- l2_dual_report(fit)
  learner_flags <- nrow(learners) > 0L && any(learners$flagged)
  dual_flags <- nrow(dual) > 0L && any(!dual$diagnostic_ok)
  status <- if (!is.null(error)) "error" else
    if (learner_flags || dual_flags) "flagged" else "ok"
  out <- list(
    status = status, grid_id = if (is.null(grid_id)) NA_integer_ else
      as.integer(grid_id),
    radii = row, label = l2_grid_label(row), fit = fit, error = error,
    failed_context = failed_context, trace = trace,
    warnings = l2_count_messages(caught), learners = learners, dual = dual,
    predictor_diagnostics = if (!is.null(fit)) fit$predictor_diagnostics else
      NULL,
    settings = list(bound_method = bound_method, model = model, seed = seed,
                    delta = delta, reused_nuisance_fit = !is.null(nuisance_fit),
                    extra = names(dots)),
    elapsed = elapsed)
  class(out) <- "jointbounds_l2_grid_point"
  out
}

#' Flag problem points on a fitted sensitivity grid
#'
#' Summarises, for each grid point of an `l2_sensitivity_band()` fit, the
#' optimizer flags from the sharp dual and the status of every nuisance and
#' second-stage regression.
#'
#' @param x Output of `l2_sensitivity_band()`.
#' @param only_flagged If `TRUE` (default) return only grid points with at least
#'   one optimizer or learner flag.
#' @return A data frame with the grid columns, `grid_id`, `n_endpoint_fits`,
#'   `n_flagged`, `flagged_codes`, `n_learner_fits`, `n_learner_flagged`,
#'   `n_zero_ensemble`, and `max_abs_second_stage_response`. Pass a `grid_id` to
#'   `l2_inspect_grid_point()` to investigate it. Counts are `NA` where a fit
#'   does not report that diagnostic (for example, optimizer flags for CS
#'   bounds, which have no dual).
#' @export
l2_grid_flags <- function(x, only_flagged = TRUE) {
  gd <- x$grid_diagnostics
  if (is.null(gd))
    stop("x has no grid_diagnostics; refit with l2_sensitivity_band() from jointbounds 0.4.11 or later")
  if (!only_flagged) return(gd)
  gd[l2_grid_bad(gd), , drop = FALSE]
}

l2_grid_bad <- function(gd) {
  (!is.na(gd$n_flagged) & gd$n_flagged > 0) |
    (!is.na(gd$n_learner_flagged) & gd$n_learner_flagged > 0)
}

# Shared by l2_sensitivity_band() and l2_inspect_grid_point() so both refit a
# grid point with identical arguments.
l2_grid_pair <- function(row, nm, default) {
  arm_names <- paste0(nm, c("_0", "_1"))
  if (all(arm_names %in% names(row))) return(as.numeric(row[1, arm_names]))
  if (nm %in% names(row)) return(rep(as.numeric(row[[nm]]), 2L))
  default
}

l2_grid_point_args <- function(row, data, Y, A, C, X, delta, model, seed,
                               conf_level, nuisance_fit, dots) {
  rr <- l2_grid_pair(row, "delta_R", c(0, 0))
  aa <- l2_grid_pair(row, "delta_K", l2_grid_pair(row, "delta_A", c(0, 0)))
  dd <- l2_grid_pair(row, "delta", delta)
  mm <- l2_grid_pair(row, "delta_M", rr)
  base <- list(data = data, Y = Y, A = A, C = C, X = X,
    delta = dd, delta_R = rr, delta_A = aa, delta_M = mm,
    model = model, seed = seed, conf_level = conf_level,
    nuisance_fit = nuisance_fit)
  base[names(dots)] <- NULL
  c(base, dots)
}

l2_grid_label <- function(row) {
  num <- vapply(row, is.numeric, logical(1))
  if (!any(num)) return("")
  paste(names(row)[num], signif(as.numeric(unlist(row[num])), 4), sep = "=",
        collapse = ", ")
}

l2_trace_names <- function(calls) {
  nm <- vapply(calls, function(cl) {
    f <- cl[[1L]]
    if (is.name(f)) as.character(f) else ""
  }, character(1))
  nm <- nm[grepl("^l2_|^SuperLearner$", nm)]
  nm[!duplicated(nm)]
}

l2_count_messages <- function(msgs) {
  if (!length(msgs)) return(data.frame(message = character(), n = integer(),
    stringsAsFactors = FALSE))
  tab <- table(msgs)
  data.frame(message = names(tab), n = as.integer(tab),
             stringsAsFactors = FALSE)[order(-as.integer(tab)), , drop = FALSE]
}

l2_diagnostic_code_help <- function() {
  rbind(
    c("allocation_sensitive", "A flat primal direction can change the propensity derivative.", "Check derivative invariance before interpreting the CI."),
    c("heldout_dual_violation", "A zero-price direction is unbounded at some held-out points.", "Check support and overlap. Do not rely on this interval."),
    c("mass_balance_nearly_redundant", "The propensity projection residual RMS is below diagnostic_control$mass_residual_warn.",
      "Inspect mass_residual_scale and mass_multiplier. If unstable, consider mass_balance = FALSE throughout the analysis."),
    c("budget_transition", "A binding budget has a small normalized shadow price or active constraint gradients are dependent.", "Regular inference may fail near the transition."),
    c("optimizer_nonconvergence", "optim() did not report convergence (for example the iteration limit was reached).", "Raise control = list(maxit = ...); compare with neighbouring grid points."),
    c("nonfinite_objective", "The dual or primal objective is NaN or infinite.", "Check the learner table for enormous second-stage responses."),
    c("normalization_error", "The balance (normalization) constraints are violated beyond diagnostic_control$normalization_tol.", "Usually follows non-convergence; try a smaller basis or rescaled covariates."),
    c("missingness_budget_violation", "The fitted missingness divergence exceeds its budget.", "Treat the endpoint as unreliable."),
    c("confounding_budget_violation", "The fitted confounding divergence exceeds its budget.", "Treat the endpoint as unreliable."),
    c("primal_dual_gap", "Primal and dual values disagree, so the endpoint is not certified optimal.", "Treat the endpoint as unreliable until the optimizer converges."),
    c("missingness_multiplier_near_zero", "The missingness multiplier is below multiplier_min: the budget is effectively inactive or the dual is running away. Second-stage responses scale like 1 / multiplier and can overflow.", "Look at max second-stage response in the learner table."),
    c("confounding_multiplier_near_zero", "The confounding multiplier is below multiplier_min; second-stage responses scale like 1 / multiplier.", "Look at max second-stage response in the learner table."),
    c("missingness_multiplier_large", "The missingness multiplier exceeds multiplier_max: the tilt is pinned near M = 1.", "Check whether the radius is effectively zero."),
    c("confounding_multiplier_large", "The confounding multiplier exceeds multiplier_max: the tilt is pinned near K = 1.", "Check whether the radius is effectively zero."),
    c("missingness_budget_slack", "The missingness budget is inactive at the fitted optimum (fitted divergence below the budget).", "The fitted bound does not use the full radius."),
    c("confounding_budget_slack", "The confounding budget is inactive at the fitted optimum (fitted divergence below the budget).", "The fitted bound does not use the full radius."),
    c("hessian_unavailable", "The Hessian could not be computed.", "Re-run with diagnostic_control = list(compute_hessian = TRUE)."),
    c("negative_local_curvature", "The Hessian has a negative eigenvalue, so the point is not a local minimum.", "Try other starting values via control."),
    c("weak_local_curvature", "The Hessian is nearly singular: the solution is weakly identified.", "Try a smaller basis."),
    c("ill_conditioned_hessian", "The Hessian condition number exceeds diagnostic_control$condition_max.", "Try a smaller basis or rescaled covariates."),
    c("missingness_boundary_saturation", "Nearly all weighted observations sit on the pointwise lower envelope for M.", "The radius may be larger than the data can use."),
    c("confounding_boundary_saturation", "Nearly all weighted observations sit on the pointwise lower boundary for K.", "The radius may be larger than the data can use.")
  ) -> m
  data.frame(code = m[, 1], meaning = m[, 2], hint = m[, 3],
             stringsAsFactors = FALSE)
}

# One row per flagged dual fit with the explanation of each code attached.
l2_dual_report <- function(fit) {
  dt <- fit$diagnostic_table
  if (is.null(dt) || !nrow(dt)) return(data.frame())
  dt$diagnostic_ok <- !is.na(dt$diagnostic_ok) & dt$diagnostic_ok
  dt
}

l2_grid_diagnostics <- function(fits, grid) {
  rows <- lapply(seq_along(fits), function(i) {
    f <- fits[[i]]; dt <- f$diagnostic_table; ld <- f$learner_diagnostics
    bad <- if (is.null(dt)) logical() else is.na(dt$diagnostic_ok) | !dt$diagnostic_ok
    second <- if (is.null(ld) || !nrow(ld)) numeric() else
      ld$y_abs_max[ld$stage == "second_stage"]
    data.frame(grid_id = i,
      n_endpoint_fits = if (is.null(dt)) NA_integer_ else nrow(dt),
      n_flagged = if (is.null(dt)) NA_integer_ else sum(bad),
      flagged_codes = if (is.null(dt)) "" else paste(unique(unlist(
        strsplit(dt$diagnostic_codes[bad], ";", fixed = TRUE))), collapse = ";"),
      n_learner_fits = if (is.null(ld) || !nrow(ld)) NA_integer_ else nrow(ld),
      n_learner_flagged = if (is.null(ld) || !nrow(ld)) NA_integer_ else
        sum(ld$flagged),
      n_zero_ensemble = if (is.null(ld) || !nrow(ld)) NA_integer_ else
        sum(ld$status == "zero_ensemble"),
      max_abs_second_stage_response = if (length(second) &&
        any(is.finite(second))) max(second[is.finite(second)]) else NA_real_,
      stringsAsFactors = FALSE)
  })
  cbind(grid, do.call(rbind, rows), row.names = NULL)
}

#' @export
print.jointbounds_l2_grid_point <- function(x, ...) {
  cat("<jointbounds grid-point report>\n")
  cat("Point: ", x$label, if (!is.na(x$grid_id)) paste0("  (grid_id ", x$grid_id, ")"),
      "\n", sep = "")
  cat("Bound: ", x$settings$bound_method, " / ", x$settings$model,
      "   status: ", toupper(x$status), "   (", round(x$elapsed, 1), "s)\n",
      sep = "")
  if (!is.null(x$error)) {
    cat("\nThe fit stopped with an error:\n  ", conditionMessage(x$error), "\n",
        sep = "")
    if (nzchar(x$failed_context))
      cat("  Last failing regression: ", x$failed_context, "\n", sep = "")
    if (length(x$trace))
      cat("  Call path: ", paste(x$trace, collapse = " > "), "\n", sep = "")
  }
  if (!is.null(x$fit)) {
    ate <- x$fit$ate
    keep <- if ("dr" %in% ate$estimator) "dr" else "eif"
    cat("\nATE endpoints (", keep, "):\n", sep = "")
    print(ate[ate$estimator == keep, c("endpoint", "estimate", "se",
      "conf_low", "conf_high")], row.names = FALSE, digits = 4)
  }
  ld <- x$learners
  if (nrow(ld)) {
    bad <- ld[ld$flagged, , drop = FALSE]
    cat("\nRegressions: ", nrow(ld), " fitted, ", nrow(bad), " flagged",
        if (any(ld$status == "zero_ensemble"))
          paste0(" (", sum(ld$status == "zero_ensemble"),
                 " with an all-zero ensemble: predictions identically 0)"),
        ".\n", sep = "")
    if (nrow(bad)) {
      show <- utils::head(bad, 10L)
      for (k in seq_len(nrow(show)))
        cat(sprintf("  - %s: %s%s, max |response| %s\n", show$context[k],
          show$status[k],
          if (nzchar(show$failed_members[k]))
            paste0(" (failed: ", show$failed_members[k], ")") else "",
          format(show$y_abs_max[k], digits = 3)))
      if (nrow(bad) > nrow(show))
        cat("  ... ", nrow(bad) - nrow(show), " more; see $learners\n", sep = "")
    }
    second <- ld$y_abs_max[ld$stage == "second_stage"]
    second <- second[is.finite(second)]
    outcome_scale <- suppressWarnings(max(1, ld$y_abs_max[
      grepl("outcome regression", ld$context) & is.finite(ld$y_abs_max)]))
    if (length(second) && max(second) / outcome_scale >= 1e6)
      cat("\nSecond-stage responses reach ", format(max(second), digits = 3),
          " (outcome scale about ", format(outcome_scale, digits = 3), ").\n",
          "Responses this large are numerically unreliable: they can make SL.glm\n",
          "fail outright (glm() overflows its squared residuals near 1e153) or drive\n",
          "the NNLS ensemble weights to zero, so the regression returns zeros and the\n",
          "doubly robust correction is lost. Their size comes from the dual solution at\n",
          "this point", if (is.null(x$fit)) " (the fit stopped before optimizer diagnostics were available).\n" else
            "; see the optimizer flags and multipliers below.\n",
          sep = "")
  }
  dual <- x$dual
  if (nrow(dual)) {
    bad <- dual[!dual$diagnostic_ok, , drop = FALSE]
    cat("\nOptimizer: ", nrow(bad), " of ", nrow(dual),
        " endpoint fits flagged.\n", sep = "")
    if (nrow(bad)) {
      help <- l2_diagnostic_code_help()
      codes <- unique(unlist(strsplit(bad$diagnostic_codes, ";", fixed = TRUE)))
      codes <- codes[nzchar(codes)]
      for (cd in codes) {
        h <- help[help$code == cd, , drop = FALSE]
        cat("  - ", cd, if (nrow(h)) paste0(": ", h$meaning), "\n", sep = "")
      }
      cat("  Fits: ", paste0("arm ", bad$arm, " ", bad$endpoint, " fold ",
          bad$fold, collapse = "; "), "\n", sep = "")
      cat("  Multipliers (missingness, confounding): ",
          paste0("[", signif(bad$lambda_missingness, 3), ", ",
                 signif(bad$lambda_K, 3), "]", collapse = " "), "\n", sep = "")
    }
  }
  if (nrow(x$warnings))
    cat("\n", sum(x$warnings$n), " warning(s) captured; see $warnings.\n",
        sep = "")
  cat("\nElements: $fit, $learners, $dual, $warnings, $predictor_diagnostics.\n")
  invisible(x)
}
