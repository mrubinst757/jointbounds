#' Summarise errors and irregularities in a sharp program
#'
#' Collects everything that can go wrong in a sharp (or Cauchy--Schwarz)
#' cross-fitted bound into one ranked list of issues: optimizer and budget
#' flags from the sharp dual, nuisance and second-stage regressions that failed
#' or collapsed, redundant predictors, and implausible estimates. Each issue
#' says where it occurred (grid point, arm, endpoint, fold), what it means, and
#' what to try.
#'
#' @param x One of: the output of `l2_sharp_crossfit()` (or `l2_cs_crossfit()`);
#'   the output of `l2_sensitivity_band()`; or the report returned by
#'   `l2_inspect_grid_point()`. A band fitted before jointbounds 0.4.11 lacks the
#'   diagnostics this function reads and must be refit.
#' @param thresholds Optional named list overriding the screening thresholds:
#'   `multiplier_ratio` (largest tolerated ratio of a dual multiplier across
#'   folds, default 100), `response_ratio` (second-stage response relative to the
#'   outcome scale, default 1e6), `discrepancy_se` (|DR - plug-in| in standard
#'   errors, default 3), `score_share` (largest share of the summed squared
#'   influence scores held by one observation, default .1) and `nesting_se`
#'   (tolerated violation of interval nesting across a grid, in standard errors,
#'   default 1).
#' @param max_show Number of individual serious issues listed when printing.
#' @return An object of class `jointbounds_l2_sharp_summary` with elements
#'   `verdict`, `overview` (counts of fits and flags), `by_code` (one row per
#'   issue type), `issues` (one row per issue with severity, category, code,
#'   location, detail and advice), `flagged_points` (grid points with issues,
#'   for bands) and `thresholds`.
#' @details Severities are `serious` (the endpoint at that location is not
#'   certified and should not be reported without investigation), `caution`
#'   (the endpoint may be fine but is fragile or the model is poorly
#'   conditioned) and `note` (informational, such as an inactive budget). A
#'   flagged fit is not automatically invalid; the summary orders what to look at
#'   first. It reports problems but never changes an estimate.
#'
#'   Checks that compare estimates, such as endpoints crossing, large
#'   differences between the doubly robust and plug-in estimators, or intervals
#'   that fail to nest as the radii grow, are screening heuristics. Estimation
#'   noise can trigger them, so read them together with the optimizer flags.
#' @examples
#' \dontrun{
#' fit <- l2_sharp_crossfit(d, "Y", "A", "C", X, delta_M = .5, delta_K = 1)
#' l2_sharp_summary(fit)
#'
#' band <- l2_sensitivity_band(d, "Y", "A", "C", X, grid, bound_method = "sharp")
#' s <- l2_sharp_summary(band)
#' s$flagged_points   # which grid points to inspect
#' }
#' @export
l2_sharp_summary <- function(x, thresholds = list(), max_show = 10L) {
  th <- utils::modifyList(list(multiplier_ratio = 100, response_ratio = 1e6,
    discrepancy_se = 3, score_share = .1, nesting_se = 1), thresholds)
  if (length(max_show) != 1L || !is.finite(max_show) || max_show < 0)
    stop("max_show must be one nonnegative number")
  rows <- list(); overview <- list()
  add <- function(z) if (!is.null(z) && nrow(z)) rows[[length(rows) + 1L]] <<- z

  if (inherits(x, "jointbounds_l2_sensitivity_band")) {
    source <- "band"
    if (is.null(x$grid_diagnostics))
      stop("x has no grid diagnostics; refit with l2_sensitivity_band() from jointbounds 0.4.11 or later")
    n_points <- nrow(x$grid)
    if (!is.null(x$dual_diagnostics)) {
      add(l2_chk_dual(x$dual_diagnostics, th))
      dual <- x$dual_diagnostics
    } else {
      dual <- NULL
      add(l2_chk_dual_counts(x$grid_diagnostics))
    }
    ld <- x$learner_diagnostics
    add(l2_chk_learners(ld, th))
    pd <- x$predictor_diagnostics
    add(l2_chk_predictors(pd))
    add(l2_chk_band_estimates(x, th))
    add(l2_chk_band_scores(x, th))
    add(l2_chk_nesting(x, th))
    method <- x$bound_method
  } else {
    source <- if (inherits(x, "jointbounds_l2_grid_point")) "grid point" else
      "cross-fit"
    fit <- if (inherits(x, "jointbounds_l2_grid_point")) x$fit else x
    if (inherits(x, "jointbounds_l2_grid_point")) {
      gid <- x$grid_id
      if (!is.null(x$error))
        add(l2_issue("fit_error", paste0(conditionMessage(x$error),
          if (nzchar(x$failed_context))
            paste0(" [last failing regression: ", x$failed_context, "]")),
          grid_id = gid))
      ld <- x$learners
    } else {
      if (!is.list(fit) || !is.data.frame(fit$ate))
        stop("x must be a cross-fitted L2 fit, a sensitivity band, or an l2_inspect_grid_point() report")
      gid <- NA_integer_
      ld <- fit$learner_diagnostics
    }
    n_points <- 1L
    dual <- NULL
    if (!is.null(fit)) {
      dual <- fit$diagnostic_table
      if (!is.null(dual) && nrow(dual)) {
        if (!"grid_id" %in% names(dual)) dual <- cbind(grid_id = gid, dual)
        add(l2_chk_dual(dual, th))
      }
      add(l2_chk_fit_estimates(fit, gid, th))
      pd <- fit$predictor_diagnostics
      if (!is.null(pd) && nrow(pd) && !"grid_id" %in% names(pd))
        pd <- cbind(grid_id = gid, pd)
      add(l2_chk_predictors(pd))
      method <- if (!is.null(dual) && nrow(dual)) "sharp" else "cs"
    } else method <- NA_character_
    if (!is.null(ld) && nrow(ld) && !"grid_id" %in% names(ld))
      ld <- cbind(grid_id = gid, ld)
    add(l2_chk_learners(ld, th))
  }

  issues <- l2_finalise_issues(rows)
  overview <- list(
    source = source, bound_method = method, n_points = n_points,
    n_dual_fits = if (is.null(dual)) NA_integer_ else nrow(dual),
    n_dual_flagged = if (is.null(dual)) NA_integer_ else
      sum(is.na(dual$diagnostic_ok) | !dual$diagnostic_ok),
    n_learner_fits = if (is.null(ld)) 0L else nrow(ld),
    n_learner_flagged = if (is.null(ld) || !nrow(ld)) 0L else sum(ld$flagged),
    n_zero_ensemble = if (is.null(ld) || !nrow(ld)) 0L else
      sum(ld$status == "zero_ensemble"))
  counts <- table(factor(issues$severity, c("serious", "caution", "note")))
  verdict <- if (counts[["serious"]]) "SERIOUS ISSUES" else
    if (counts[["caution"]]) "CAUTION" else if (counts[["note"]])
      "NOTES ONLY" else "NO ISSUES DETECTED"
  out <- list(verdict = verdict, counts = counts, overview = overview,
    by_code = l2_by_code(issues), issues = issues,
    flagged_points = l2_flagged_points(issues),
    thresholds = th, max_show = max_show)
  class(out) <- "jointbounds_l2_sharp_summary"
  out
}

# ---- issue construction ----------------------------------------------------

l2_issue <- function(code, detail = "", grid_id = NA_integer_,
                     arm = NA_integer_, endpoint = NA_character_,
                     fold = NA_integer_) {
  n <- max(length(code), length(detail), length(grid_id), length(arm),
           length(endpoint), length(fold))
  data.frame(code = rep_len(as.character(code), n),
    grid_id = rep_len(as.integer(grid_id), n),
    arm = rep_len(as.integer(arm), n),
    endpoint = rep_len(as.character(endpoint), n),
    fold = rep_len(as.integer(fold), n),
    detail = rep_len(as.character(detail), n), stringsAsFactors = FALSE)
}

l2_issue_catalog <- function() {
  h <- l2_diagnostic_code_help()
  sev <- c(optimizer_nonconvergence = "serious", nonfinite_objective = "serious",
    normalization_error = "serious", missingness_budget_violation = "serious",
    confounding_budget_violation = "serious", primal_dual_gap = "serious",
    missingness_multiplier_near_zero = "caution",
    confounding_multiplier_near_zero = "caution",
    missingness_multiplier_large = "caution",
    confounding_multiplier_large = "caution",
    missingness_budget_slack = "note", confounding_budget_slack = "note",
    hessian_unavailable = "caution", negative_local_curvature = "caution",
    mass_balance_nearly_redundant = "caution",
    weak_local_curvature = "caution", ill_conditioned_hessian = "caution",
    missingness_boundary_saturation = "caution",
    confounding_boundary_saturation = "caution", heldout_dual_violation = "serious",
    allocation_sensitive = "serious", budget_transition = "serious")
  dual <- data.frame(code = h$code, severity = unname(sev[h$code]),
    category = "optimizer", meaning = h$meaning, advice = h$hint,
    stringsAsFactors = FALSE)
  dual$severity[is.na(dual$severity)] <- "caution"
  e <- function(code, severity, category, meaning, advice)
    data.frame(code = code, severity = severity, category = category,
      meaning = meaning, advice = advice, stringsAsFactors = FALSE)
  rbind(dual,
    e("unstable_multiplier", "caution", "optimizer",
      "A dual multiplier varies by orders of magnitude across folds, so the dual solution is not stable across training samples.",
      "Compare with neighbouring grid points; a smaller basis or larger sample can stabilise it."),
    e("best_cv_member", "caution", "learner",
      "SuperLearner assigned all zero weights. The requested member with lowest validation error was used.",
      "Check training response sparsity and predictions across folds."),
    e("zero_ensemble", "serious", "learner",
      "SuperLearner gave zero weight to every library member, so the regression predicts exactly 0 and the doubly robust correction is lost at this fold, arm and endpoint.",
      "Look at the response size in $learners; add a learner that can fit the scale (SL.mean) or fix the optimizer flag that inflates it."),
    e("learner_error", "serious", "learner",
      "A regression failed and the fit stopped.", "Read the detail; set learner_fallback = 'glm' only if a GLM substitute is acceptable."),
    e("learner_member_failed", "caution", "learner",
      "One or more SuperLearner library members failed; the ensemble used the survivors.",
      "Check which members failed in $learners and whether the library is appropriate for these data."),
    e("glm_fallback", "caution", "learner",
      "A SuperLearner fit failed and a GLM substitute was used.", "Estimates at this location rest on a GLM, not the requested library."),
    e("nonfinite_response", "serious", "learner",
      "A regression response contains nonfinite values.", "Inspect the dual fit, overlap and radius at this location."),
    e("huge_pseudo_outcome", "caution", "learner",
      "A second-stage response is many orders of magnitude larger than the outcome. It is numerically unreliable and typically follows a runaway dual.",
      "Check the multipliers and optimizer flags at the same location; consider a smaller radius."),
    e("predictor_redundancy", "caution", "predictor",
      "A training design has constant, duplicate or linearly dependent predictors, so a GLM fit is rank deficient.",
      "Drop or recode the listed predictors; predictors are not removed automatically."),
    e("predictor_unchecked", "note", "predictor",
      "The redundancy check could not be completed.", "See $predictor_diagnostics for the reason."),
    e("nonfinite_estimate", "serious", "estimate",
      "An endpoint estimate or standard error is not finite.", "Do not report this location; inspect the optimizer and learner issues."),
    e("zero_variance", "serious", "estimate",
      "The influence scores have zero variance.", "The standard error is meaningless; check for a degenerate fit."),
    e("endpoints_crossed", "caution", "estimate",
      "The estimated lower endpoint exceeds the upper endpoint.", "Usually estimation noise at very small radii or an optimizer problem; compare with the optimizer flags."),
    e("dr_plugin_discrepancy", "caution", "estimate",
      "The doubly robust and plug-in endpoints differ by several standard errors, so the correction terms are large.",
      "Suggests nuisance error or poor overlap; compare both estimators and check the propensity and response clipping."),
    e("influential_observation", "caution", "estimate",
      "One observation holds a large share of the influence-score variance.", "Check that observation's weights and overlap; Wald intervals may be unreliable."),
    e("nesting_violation", "caution", "estimate",
      "The estimated interval at a larger radius does not contain the interval at a smaller radius by more than the tolerance. The population intervals nest.",
      "Often a sign of a poorly converged optimum at one of the two points; inspect both."),
    e("fit_error", "serious", "fit",
      "The fit stopped with an error.", "Read the detail; l2_inspect_grid_point() gives the call path and learner log."))
}

l2_finalise_issues <- function(rows) {
  cols <- c("severity", "category", "code", "grid_id", "arm", "endpoint",
            "fold", "detail", "advice")
  if (!length(rows)) return(data.frame(severity = character(),
    category = character(), code = character(), grid_id = integer(),
    arm = integer(), endpoint = character(), fold = integer(),
    detail = character(), advice = character(), stringsAsFactors = FALSE))
  z <- do.call(rbind, rows)
  catalog <- l2_issue_catalog()
  i <- match(z$code, catalog$code)
  z$severity <- ifelse(is.na(i), "caution", catalog$severity[i])
  z$category <- ifelse(is.na(i), "other", catalog$category[i])
  z$advice <- ifelse(is.na(i), "", catalog$advice[i])
  z <- z[, cols]
  ord <- order(match(z$severity, c("serious", "caution", "note")),
               z$grid_id, z$arm, z$endpoint, z$fold, na.last = TRUE)
  z <- z[ord, , drop = FALSE]
  rownames(z) <- NULL
  z
}

l2_by_code <- function(issues) {
  if (!nrow(issues)) return(data.frame(severity = character(),
    category = character(), code = character(), n = integer(),
    n_points = integer(), where = character(), stringsAsFactors = FALSE))
  g <- split(issues, issues$code)
  z <- do.call(rbind, lapply(names(g), function(cd) {
    d <- g[[cd]]
    loc <- unique(paste0(ifelse(is.na(d$arm), "", paste0("arm ", d$arm)),
      ifelse(is.na(d$endpoint), "", paste0(" ", d$endpoint))))
    loc <- trimws(loc[nzchar(trimws(loc))])
    data.frame(severity = d$severity[1L], category = d$category[1L],
      code = cd, n = nrow(d), n_points = length(unique(stats::na.omit(d$grid_id))),
      where = paste(utils::head(loc, 4L), collapse = "; "),
      stringsAsFactors = FALSE)
  }))
  z <- z[order(match(z$severity, c("serious", "caution", "note")), -z$n), ,
         drop = FALSE]
  rownames(z) <- NULL
  z
}

l2_flagged_points <- function(issues) {
  z <- issues[!is.na(issues$grid_id), , drop = FALSE]
  if (!nrow(z)) return(data.frame(grid_id = integer(), n_serious = integer(),
    n_caution = integer(), n_note = integer(), codes = character(),
    stringsAsFactors = FALSE))
  g <- split(z, z$grid_id)
  out <- do.call(rbind, lapply(names(g), function(id) {
    d <- g[[id]]
    data.frame(grid_id = as.integer(id), n_serious = sum(d$severity == "serious"),
      n_caution = sum(d$severity == "caution"), n_note = sum(d$severity == "note"),
      codes = paste(unique(d$code), collapse = ";"), stringsAsFactors = FALSE)
  }))
  out <- out[order(-out$n_serious, -out$n_caution, out$grid_id), , drop = FALSE]
  rownames(out) <- NULL
  out
}

# ---- individual checks -----------------------------------------------------

l2_dual_detail <- function(code, r) {
  f <- function(v) format(signif(v, 3))
  switch(code,
    optimizer_nonconvergence = paste0("optim convergence code ", r$convergence,
      if (isTRUE(nzchar(r$optimizer_message))) paste0(" (", r$optimizer_message, ")")),
    nonfinite_objective = "dual or primal objective is not finite",
    mass_balance_nearly_redundant = if (is.null(r$mass_residual_scale))
      "Nearly redundant mass equation" else
      paste0("Propensity residual RMS ", f(r$mass_residual_scale)),
    normalization_error = paste0("max normalization error ", f(r$maximum_normalization_error)),
    primal_dual_gap = paste0("primal-dual gap ", f(r$primal_dual_gap)),
    missingness_budget_violation = paste0("missingness divergence ",
      f(r$missingness_divergence), " vs budget ", f(r$missingness_budget)),
    confounding_budget_violation = paste0("confounding divergence ",
      f(r$confounding_divergence), " vs budget ", f(r$confounding_budget)),
    missingness_multiplier_near_zero = paste0("lambda_missingness = ", f(r$lambda_missingness)),
    missingness_multiplier_large = paste0("lambda_missingness = ", f(r$lambda_missingness)),
    confounding_multiplier_near_zero = paste0("lambda_K = ", f(r$lambda_K)),
    confounding_multiplier_large = paste0("lambda_K = ", f(r$lambda_K)),
    missingness_budget_slack = paste0("divergence ", f(r$missingness_divergence),
      " below budget ", f(r$missingness_budget)),
    confounding_budget_slack = paste0("divergence ", f(r$confounding_divergence),
      " below budget ", f(r$confounding_budget)),
    missingness_boundary_saturation = paste0(f(100 * r$boundary_M_fraction), "% of mass on the lower envelope"),
    confounding_boundary_saturation = paste0(f(100 * r$boundary_K_fraction), "% of mass on the lower boundary"),
    "")
}

l2_chk_dual <- function(dt, th) {
  if (is.null(dt) || !nrow(dt)) return(NULL)
  out <- list()
  fold <- if ("fold" %in% names(dt)) dt$fold else rep(NA_integer_, nrow(dt))
  for (i in seq_len(nrow(dt))) {
    codes <- strsplit(as.character(dt$diagnostic_codes[i]), ";", fixed = TRUE)[[1L]]
    codes <- codes[nzchar(codes)]
    for (cd in codes)
      out[[length(out) + 1L]] <- l2_issue(cd, l2_dual_detail(cd, dt[i, , drop = FALSE]),
        dt$grid_id[i], dt$arm[i], dt$endpoint[i], fold[i])
  }
  # Multipliers that swing by orders of magnitude across folds.
  key <- paste(dt$grid_id, dt$arm, dt$endpoint)
  for (k in unique(key)) {
    d <- dt[key == k, , drop = FALSE]
    for (nm in c("lambda_missingness", "lambda_K")) {
      v <- d[[nm]]; v <- v[is.finite(v) & v > 0]
      if (length(v) > 1L && max(v) / min(v) >= th$multiplier_ratio)
        out[[length(out) + 1L]] <- l2_issue("unstable_multiplier",
          paste0(nm, " ranges from ", format(signif(min(v), 3)), " to ",
                 format(signif(max(v), 3)), " across folds"),
          d$grid_id[1L], d$arm[1L], d$endpoint[1L])
    }
  }
  if (length(out)) do.call(rbind, out)
}

# Band fits that predate the stored per-fit table: counts only.
l2_chk_dual_counts <- function(gd) {
  if (is.null(gd$flagged_codes)) return(NULL)
  out <- list()
  for (i in seq_len(nrow(gd))) {
    codes <- strsplit(as.character(gd$flagged_codes[i]), ";", fixed = TRUE)[[1L]]
    for (cd in codes[nzchar(codes)])
      out[[length(out) + 1L]] <- l2_issue(cd,
        "per-fit detail not stored; refit to see arm, endpoint and fold", gd$grid_id[i])
  }
  if (length(out)) do.call(rbind, out)
}

l2_parse_context <- function(ctx) {
  grab <- function(p) {
    m <- regmatches(ctx, regexpr(p, ctx))
    if (length(m)) m else NA_character_
  }
  list(arm = suppressWarnings(as.integer(sub("arm ", "", grab("arm [01]")))),
       fold = suppressWarnings(as.integer(sub("fold ", "", grab("fold [0-9]+")))),
       endpoint = sub("endpoint ", "", grab("endpoint (lower|upper)")))
}

l2_chk_learners <- function(ld, th) {
  if (is.null(ld) || !nrow(ld)) return(NULL)
  gid <- if ("grid_id" %in% names(ld)) ld$grid_id else rep(NA_integer_, nrow(ld))
  scale <- suppressWarnings(max(1, ld$y_abs_max[grepl("outcome regression", ld$context) &
    is.finite(ld$y_abs_max)]))
  out <- list()
  for (i in seq_len(nrow(ld))) {
    r <- ld[i, , drop = FALSE]; loc <- l2_parse_context(r$context)
    add <- function(code, detail) out[[length(out) + 1L]] <<- l2_issue(code,
      paste0(r$context, ": ", detail), gid[i], loc$arm, loc$endpoint, loc$fold)
    if (r$status == "best_cv_member") add("best_cv_member", r$messages)
    if (r$status == "zero_ensemble")
      add("zero_ensemble", paste0("weights ", r$weights, "; max |response| ",
        format(signif(r$y_abs_max, 3))))
    if (r$status == "error") add("learner_error", r$messages)
    if (r$status == "member_failed")
      add("learner_member_failed", paste0("failed: ", r$failed_members))
    if (r$status == "fallback_glm") add("glm_fallback", r$messages)
    if (isTRUE(r$y_nonfinite > 0))
      add("nonfinite_response", paste0(r$y_nonfinite, " of ", r$n_train, " responses"))
    if (r$stage == "second_stage" && is.finite(r$y_abs_max) &&
        r$y_abs_max / scale >= th$response_ratio)
      add("huge_pseudo_outcome", paste0("max |response| ", format(signif(r$y_abs_max, 3)),
        " vs outcome scale ", format(signif(scale, 3))))
  }
  if (length(out)) do.call(rbind, out)
}

l2_chk_predictors <- function(pd) {
  if (is.null(pd) || !nrow(pd)) return(NULL)
  gid <- if ("grid_id" %in% names(pd)) pd$grid_id else rep(NA_integer_, nrow(pd))
  out <- list()
  red <- pd$status == "redundant"
  if (any(red)) {
    z <- pd[red, , drop = FALSE]; zg <- gid[red]
    key <- paste(zg, z$constant_predictors, z$duplicate_columns, z$dependent_columns)
    for (k in unique(key)) {
      j <- which(key == k); r <- z[j[1L], , drop = FALSE]
      what <- c(if (nzchar(r$constant_predictors)) paste0("constant: ", r$constant_predictors),
        if (nzchar(r$duplicate_columns)) paste0("duplicate: ", r$duplicate_columns),
        if (nzchar(r$dependent_columns)) paste0("dependent: ", r$dependent_columns))
      out[[length(out) + 1L]] <- l2_issue("predictor_redundancy",
        paste0(paste(what, collapse = "; "), " (", length(j), " training design",
               if (length(j) > 1L) "s", ")"), zg[j[1L]])
    }
  }
  un <- pd$status == "unchecked"
  if (any(un)) out[[length(out) + 1L]] <- l2_issue("predictor_unchecked",
    paste0(sum(un), " design(s) could not be checked"), gid[un][1L])
  if (length(out)) do.call(rbind, out)
}

l2_score_share <- function(s) {
  s <- s - mean(s)
  ss <- sum(s^2)
  if (!is.finite(ss) || ss <= 0) return(c(share = NA_real_, row = NA_real_))
  c(share = max(s^2) / ss, row = which.max(s^2))
}

l2_chk_fit_estimates <- function(fit, gid, th) {
  out <- list(); ate <- fit$ate; arm <- fit$arm
  if (any(!is.finite(c(ate$estimate, ate$se))) ||
      (!is.null(arm) && any(!is.finite(c(arm$estimate, arm$se)))))
    out[[length(out) + 1L]] <- l2_issue("nonfinite_estimate",
      "an ATE or arm-level estimate or standard error is not finite", gid)
  zero <- which(is.finite(ate$se) & ate$se == 0)
  for (i in zero) out[[length(out) + 1L]] <- l2_issue("zero_variance",
    paste0(ate$estimator[i], " ", ate$endpoint[i], " has zero standard error"),
    gid, endpoint = ate$endpoint[i])
  for (est in unique(ate$estimator)) {
    lo <- ate[ate$estimator == est & ate$endpoint == "lower", , drop = FALSE]
    hi <- ate[ate$estimator == est & ate$endpoint == "upper", , drop = FALSE]
    if (nrow(lo) == 1L && nrow(hi) == 1L && is.finite(lo$estimate) &&
        is.finite(hi$estimate) && lo$estimate > hi$estimate)
      out[[length(out) + 1L]] <- l2_issue("endpoints_crossed",
        paste0(est, ": lower ", format(signif(lo$estimate, 4)), " > upper ",
               format(signif(hi$estimate, 4))), gid)
  }
  if (all(c("dr", "plugin") %in% ate$estimator)) {
    for (ep in c("lower", "upper")) {
      d <- ate[ate$estimator == "dr" & ate$endpoint == ep, , drop = FALSE]
      p <- ate[ate$estimator == "plugin" & ate$endpoint == ep, , drop = FALSE]
      if (nrow(d) == 1L && nrow(p) == 1L && is.finite(d$se) && d$se > 0 &&
          is.finite(d$estimate) && is.finite(p$estimate) &&
          abs(d$estimate - p$estimate) / d$se >= th$discrepancy_se)
        out[[length(out) + 1L]] <- l2_issue("dr_plugin_discrepancy",
          paste0(ep, ": DR ", format(signif(d$estimate, 4)), " vs plug-in ",
                 format(signif(p$estimate, 4)), " (", format(signif(
                   abs(d$estimate - p$estimate) / d$se, 3)), " SEs)"),
          gid, endpoint = ep)
    }
  }
  for (nm in grep("^(dr|eif)_", names(fit$scores), value = TRUE)) {
    s <- fit$scores[[nm]]
    if (!is.numeric(s) || !length(s)) next
    sh <- l2_score_share(s)
    if (is.finite(sh[["share"]]) && sh[["share"]] >= th$score_share)
      out[[length(out) + 1L]] <- l2_issue("influential_observation",
        paste0(sub("^(dr|eif)_", "", nm), ": observation ", sh[["row"]],
               " holds ", format(signif(100 * sh[["share"]], 3)),
               "% of the squared influence scores"),
        gid, endpoint = sub("^(dr|eif)_", "", nm))
  }
  if (length(out)) do.call(rbind, out)
}

l2_chk_band_estimates <- function(x, th) {
  out <- list(); r <- x$results; o <- x$outward
  bad <- r[!is.finite(r$estimate) | !is.finite(r$se), , drop = FALSE]
  for (i in seq_len(nrow(bad))) out[[length(out) + 1L]] <- l2_issue(
    "nonfinite_estimate", "estimate or standard error is not finite",
    bad$grid_id[i], endpoint = bad$endpoint[i])
  zero <- r[is.finite(r$se) & r$se == 0, , drop = FALSE]
  for (i in seq_len(nrow(zero))) out[[length(out) + 1L]] <- l2_issue(
    "zero_variance", "zero standard error", zero$grid_id[i], endpoint = zero$endpoint[i])
  cr <- o[is.finite(o$lower) & is.finite(o$upper) & o$lower > o$upper, , drop = FALSE]
  for (i in seq_len(nrow(cr))) out[[length(out) + 1L]] <- l2_issue(
    "endpoints_crossed", paste0("lower ", format(signif(cr$lower[i], 4)),
      " > upper ", format(signif(cr$upper[i], 4))), cr$grid_id[i])
  if (length(out)) do.call(rbind, out)
}

l2_chk_band_scores <- function(x, th) {
  S <- x$scores
  if (!is.matrix(S) || !ncol(S)) return(NULL)
  gid <- rep(seq_len(ncol(S) %/% 2L), each = 2L)
  ep <- rep(c("lower", "upper"), length.out = ncol(S))
  out <- list()
  for (j in seq_len(ncol(S))) {
    sh <- l2_score_share(S[, j])
    if (is.finite(sh[["share"]]) && sh[["share"]] >= th$score_share)
      out[[length(out) + 1L]] <- l2_issue("influential_observation",
        paste0(ep[j], ": observation ", sh[["row"]], " holds ",
               format(signif(100 * sh[["share"]], 3)),
               "% of the squared influence scores"), gid[j], endpoint = ep[j])
  }
  if (length(out)) do.call(rbind, out)
}

# Population intervals nest as either radius grows; estimates should nearly do
# so. A violation larger than the standard error points to a poor optimum.
l2_chk_nesting <- function(x, th) {
  g <- x$grid; o <- x$outward
  rc <- names(g)[vapply(g, is.numeric, logical(1)) & grepl("^delta", names(g))]
  if (!length(rc) || nrow(g) < 2L || nrow(g) > 1000L) return(NULL)
  R <- as.matrix(g[rc]); r <- x$results
  se <- function(id, ep) r$se[r$grid_id == id & r$endpoint == ep][1L]
  out <- list()
  for (i in seq_len(nrow(g))) {
    big <- which(vapply(seq_len(nrow(g)), function(j) j != i &&
      all(R[i, ] >= R[j, ]) && any(R[i, ] > R[j, ]), logical(1)))
    worst <- NULL; worst_v <- 0
    for (j in big) {
      vl <- (o$lower[i] - o$lower[j]) / max(se(i, "lower"), se(j, "lower"))
      vu <- (o$upper[j] - o$upper[i]) / max(se(i, "upper"), se(j, "upper"))
      v <- suppressWarnings(max(vl, vu, na.rm = TRUE))
      if (is.finite(v) && v > th$nesting_se && v > worst_v) {
        worst <- j; worst_v <- v
      }
    }
    if (!is.null(worst))
      out[[length(out) + 1L]] <- l2_issue("nesting_violation",
        paste0("interval at grid_id ", o$grid_id[i], " fails to contain grid_id ",
               o$grid_id[worst], " by ", format(signif(worst_v, 3)), " SEs"),
        o$grid_id[i])
  }
  if (length(out)) do.call(rbind, out)
}

#' @export
print.jointbounds_l2_sharp_summary <- function(x, ...) {
  o <- x$overview; n <- x$counts
  cat("<jointbounds sharp-program summary>\n")
  cat("Source: ", o$source, if (!is.na(o$bound_method)) paste0(" (", o$bound_method, ")"),
      if (o$n_points > 1L) paste0(", ", o$n_points, " grid points"), "\n", sep = "")
  cat("Verdict: ", x$verdict, if (x$verdict != "NO ISSUES DETECTED")
        paste0(" - ", n[["serious"]], " serious, ", n[["caution"]], " caution, ",
               n[["note"]], " note"), "\n", sep = "")
  cat("Checked: ", if (is.na(o$n_dual_fits)) "no optimizer diagnostics (CS bound or none stored)"
        else paste0(o$n_dual_fits, " endpoint fits, ", o$n_dual_flagged, " flagged by the optimizer"),
      "; ", o$n_learner_fits, " regressions, ", o$n_learner_flagged, " flagged",
      if (o$n_zero_ensemble) paste0(" (", o$n_zero_ensemble, " all-zero)"), ".\n", sep = "")
  if (!nrow(x$issues)) {
    cat("\nNothing to report. This does not prove the bounds are correct.\n")
    return(invisible(x))
  }
  cat("\nIssue types:\n")
  b <- x$by_code
  for (i in seq_len(nrow(b)))
    cat(sprintf("  [%-7s] %-34s n=%-4d%s%s\n", b$severity[i], b$code[i], b$n[i],
      if (o$n_points > 1L) sprintf(" points=%-3d", b$n_points[i]) else "",
      if (nzchar(b$where[i])) paste0("  ", b$where[i]) else ""))
  cat("\nWhat they mean:\n")
  cat_ <- l2_issue_catalog()
  for (cd in b$code) {
    k <- cat_[cat_$code == cd, , drop = FALSE]
    if (nrow(k)) cat("  - ", cd, ": ", k$meaning, "\n    Try: ", k$advice, "\n", sep = "")
  }
  ser <- x$issues[x$issues$severity == "serious", , drop = FALSE]
  if (nrow(ser) && x$max_show > 0) {
    cat("\nSerious issues (first ", min(nrow(ser), x$max_show), " of ", nrow(ser), "):\n", sep = "")
    for (i in seq_len(min(nrow(ser), x$max_show)))
      cat(sprintf("  %s%s%s%s%s: %s\n", ser$code[i],
        if (!is.na(ser$grid_id[i])) paste0(" grid ", ser$grid_id[i]) else "",
        if (!is.na(ser$arm[i])) paste0(" arm ", ser$arm[i]) else "",
        if (!is.na(ser$endpoint[i])) paste0(" ", ser$endpoint[i]) else "",
        if (!is.na(ser$fold[i])) paste0(" fold ", ser$fold[i]) else "",
        ser$detail[i]))
  }
  fp <- x$flagged_points
  if (nrow(fp) > 1L) {
    cat("\nGrid points to inspect first (l2_inspect_grid_point): ",
        paste(utils::head(fp$grid_id[fp$n_serious > 0], 15L), collapse = ", "), "\n", sep = "")
  }
  cat("\nFull table: $issues. Flags are screening aids; they never change an estimate.\n")
  invisible(x)
}
