# Learner log ---------------------------------------------------------------
#
# A record of every nuisance / pseudo-outcome regression: which library members
# failed, whether the SuperLearner ensemble collapsed to all-zero weights (so the
# predictions are identically zero), how large the regression response was, and
# the messages SuperLearner prints with try() that otherwise reach the console
# without any fold, arm or grid-point context.
#
# Rows go to the fit-local diagnostic sink (surfaced as `$learner_diagnostics`)
# and, while l2_inspect_grid_point() is running, to a session-level log that
# survives an error inside the fit.

.jb_state <- new.env(parent = emptyenv())

l2_learner_log_start <- function() {
  log <- new.env(parent = emptyenv())
  log$rows <- list()
  .jb_state$log <- log
  log
}

l2_learner_log_stop <- function() {
  .jb_state$log <- NULL
  invisible(NULL)
}

# Evaluate `expr` while collecting text SuperLearner prints through try().
# Nothing is printed to the console; the lines are returned instead.
l2_capture_try_output <- function(expr) {
  lines <- character()
  con <- textConnection("lines", "w", local = TRUE)
  old <- options(try.outFile = con)
  on.exit({
    options(old)
    try(close(con), silent = TRUE)
  }, add = TRUE)
  value <- expr
  options(old)
  close(con)
  list(value = value, lines = lines)
}

l2_clean_console <- function(lines) {
  lines <- trimws(sub("^Error\\s*:\\s*", "", lines))
  unique(lines[nzchar(lines)])
}

l2_failed_members <- function(fit, library) {
  flags <- list(fit$errorsInCVLibrary, fit$errorsInLibrary)
  if (!any(unlist(lapply(flags, function(z) z %in% TRUE)))) return(character())
  nm <- if (!is.null(fit$libraryNames)) as.character(fit$libraryNames) else
    as.character(unlist(library))
  failed <- unique(unlist(lapply(flags, function(z)
    if (length(z) == length(nm)) nm[z %in% TRUE] else "unknown")))
  failed[nzchar(failed)]
}

l2_ensemble_weights <- function(fit) {
  w <- fit$coef
  if (is.numeric(w) && length(w)) w else numeric()
}

l2_learner_row <- function(context, stage, family, method, library, y, n_new,
                           status, failed = character(), weights = numeric(),
                           console = character(), messages = character(),
                           selected_learner = NA_character_, selected_cv_risk = NA_real_) {
  fin <- y[is.finite(y)]
  data.frame(
    context = context, stage = stage, family = family, method = method,
    library = paste(unique(as.character(unlist(library))), collapse = ", "),
    n_train = length(y), n_new = n_new,
    y_min = if (length(fin)) min(fin) else NA_real_,
    y_max = if (length(fin)) max(fin) else NA_real_,
    y_abs_max = if (length(fin)) max(abs(fin)) else NA_real_,
    y_nonfinite = sum(!is.finite(y)), y_nonzero = sum(fin!=0),
    status = status, selected_learner = selected_learner, selected_cv_risk = selected_cv_risk,
    flagged = status %in% c("member_failed", "zero_ensemble", "error",
                            "fallback_glm", "best_cv_member"),
    failed_members = paste(failed, collapse = ", "),
    weights = if (length(weights))
      paste0(names(weights), "=", signif(weights, 3), collapse = "; ") else "",
    console_errors = paste(unique(console), collapse = " | "),
    messages = paste(unique(messages), collapse = " | "),
    stringsAsFactors = FALSE)
}

l2_record_learner <- function(sink, row) {
  if (is.environment(sink)) {
    if (is.null(sink$learners)) sink$learners <- list()
    sink$learners[[length(sink$learners) + 1L]] <- row
  }
  log <- .jb_state$log
  if (is.environment(log)) log$rows[[length(log$rows) + 1L]] <- row
  invisible(row)
}

l2_learner_table <- function(sink) {
  rows <- if (is.environment(sink)) sink$learners else NULL
  if (!length(rows)) return(data.frame())
  unique(do.call(rbind, rows))
}

l2_add_learner_table <- function(sink, table) {
  if (!is.null(table) && nrow(table)) {
    if (is.null(sink$learners)) sink$learners <- list()
    sink$learners[[length(sink$learners) + 1L]] <- table
  }
  invisible(NULL)
}

# Use the same cross-validation risks and ordering as SuperLearner.
# No refitting, held-out outcomes, or unrequested models are involved.
l2_best_member <- function(fit, n_new) {
  w <- l2_ensemble_weights(fit)
  if (!length(w) || !all(is.finite(w)) || any(w!=0) ||
      !identical(getOption("jointbounds.zero_ensemble","best"),"best") ||
      is.null(fit$library.predict)) return(NULL)
  pred <- as.matrix(fit$library.predict)
  risk <- fit$cvRisk
  if (length(risk)!=length(w) || ncol(pred)!=length(w) ||
      nrow(pred)!=n_new) return(NULL)
  valid <- is.finite(risk)
  for (err in list(fit$errorsInCVLibrary,fit$errorsInLibrary))
    if (length(err)==length(valid)) valid <- valid & !(err %in% TRUE)
  valid <- valid & apply(pred,2,function(p) all(is.finite(p)))
  if (!any(valid)) return(NULL)
  j <- which.min(replace(risk,!valid,Inf))
  picked <- if (length(fit$libraryNames)) fit$libraryNames[j] else j
  w[j] <- 1
  msg <- sprintf(paste0("All ensemble weights were zero. Used %s, the ",
    "surviving requested learner with lowest cross-validated error (%.6g)."),
    picked,risk[j])
  list(weights=w,name=as.character(picked),risk=unname(risk[j]),
       prediction=as.numeric(pred[,j]),msg=msg)
}
