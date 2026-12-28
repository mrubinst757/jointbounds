#' Cross-fitted plug-in and EIF estimators of the L2 CS outer bounds
#'
#' @inheritParams l2_sharp_crossfit
#' @description
#' When `nuisance_source = "oracle_error"`, treatment, response, outcome-
#' regression, and conditional residual-moment nuisances are directly
#' perturbed. No regressions or cross-fitting are used in that simulation mode.
#'
#' @param cs_center Logical. The default FALSE uses the uncentered fourth
#'   moment. TRUE centers squared residuals using the existing
#'   conditional second-moment regression.
#' @param moment_strategy Use `"three_way"` (default) to fit structural
#'   nuisances, residual-moment regressions, and evaluation scores on disjoint
#'   folds. At least three folds are used. `"shared_training"` reproduces the
#'   previous two-stage implementation; reusing the structural training sample
#'   for residual regressions requires additional stability assumptions.
#'   Ignored for directly constructed oracle-error nuisances.
#' @return Arm and ATE CS endpoints with plug-in and EIF standard errors. For
#'   data returned by `simulate_l2_data()`, an additional `true_eif` diagnostic
#'   evaluates the EIF one-step estimator using the known nuisance functions.
#' @details `influence_covariance` and `estimate_covariance` contain the joint
#'   lower/upper covariance matrices, by estimator; the latter divides by n.
#'   `moment_diagnostics` flags nonpositive estimated moments required by the
#'   sufficient regularity conditions and any truncation to zero. Such flags
#'   mean ordinary EIF intervals are not justified by the smooth expansion.
#'   Positive estimates alone do not establish population regularity.
#' @param sl_libs Common SuperLearner library for all nuisance regressions.
#'   Model-specific `sl_lib_prop`, `sl_lib_miss`, and `sl_lib_outcome` override
#'   it for treatment, missingness, and outcome models.
#' @param sl_lib_second_stage Optional SuperLearner library for the residual-
#'   moment regressions. With a cached `nuisance_fit`, an explicitly supplied
#'   `sl_lib_second_stage`, `sl_lib_outcome`, or `sl_libs` controls these newly
#'   fitted regressions; otherwise the cached outcome library is used for
#'   backward compatibility.
#' @param second_stage_method Optional `"SuperLearner"` or `"glm"` method for
#'   the newly fitted residual-moment regressions. It defaults to the structural
#'   nuisance method, including the cached method.
#' @param clip Common two-sided probability clipping threshold. Each probability
#'   is restricted to `[clip, 1-clip]`. No observations are removed.
#' @param propensity_clip,response_clip Override `clip` for treatment and
#'   response probabilities, respectively. Thresholds must lie strictly between
#'   zero and one half. Reference fits supply both thresholds when reused.
#' @param nuisance_fit Optional reusable output from `l2_initial_fit()`.
#'   Supplies cached structural predictions, folds, seed, learners, and clipping.
#'   Requires identical ordered data; overrides these fitting settings.
#' @param learner_fallback On a SuperLearner fitting or prediction failure,
#'   stop with the original error by default (`"error"`). `"glm"` explicitly
#'   permits a GLM substitute and emits a warning describing the failed fit.
#'   Reused initial fits supply their saved policy; older caches default to
#'   error for new fits. Existing cached predictions are not recomputed.
#' @section Predictor diagnostics:
#'   `predictor_diagnostics` records fold/model-specific design rank, constant
#'   predictors, duplicate columns and numerical dependencies. Checks warn
#'   without removing predictors, including SL.glm internal training subsets.
#' @export
l2_cs_crossfit <- function(data, Y, A, C, X, delta = c(1, 1),
                           delta_R = c(.2, .2), delta_A = c(.2, .2),
                           delta_M = delta_R,
                           model = c("net", "separated"),
                           folds = 5L,
                           nuisance_method = c("SuperLearner", "glm"),
                           sl_lib_prop = sl_libs, sl_lib_miss = sl_libs,
                           sl_lib_outcome = sl_libs,
                           seed = 1L,
                           conf_level = .95,
                           nuisance_source = c("estimated", "oracle_error"),
                           nuisance_error_rate = .25,
                           nuisance_error_scale = 1,
                           nuisance_error_sign = c(e = 1, rho = -1,
                                                   regression = 1),
                           delta_K = NULL, propensity_clip = clip,
                           moment_strategy = c("three_way", "shared_training"), sl_libs = "SL.glm", response_clip = clip, clip = 1e-4, nuisance_fit = NULL, learner_fallback = c("error", "glm"),
                           sl_lib_second_stage = NULL,
                           second_stage_method = NULL, cs_center = FALSE) {
  l2_check_cs_center(cs_center)
  common_library_supplied <- !missing(sl_libs)
  outcome_library_supplied <- !missing(sl_lib_outcome)
  nuisance_method_supplied <- !missing(nuisance_method)
  fallback_supplied <- !missing(learner_fallback)
  learner_fallback <- match.arg(learner_fallback)
  l2_validate_propensity_clip(propensity_clip)
  l2_validate_propensity_clip(response_clip, "response_clip")
  strategy_supplied <- !missing(moment_strategy)
  moment_strategy <- match.arg(moment_strategy)
  nuisance_method <- match.arg(nuisance_method)
  requested_second_stage_method <- second_stage_method
  if (is.null(requested_second_stage_method) && nuisance_method_supplied)
    requested_second_stage_method <- nuisance_method
  if (!is.null(requested_second_stage_method))
    requested_second_stage_method <- match.arg(requested_second_stage_method,
      c("SuperLearner", "glm"))
  second_stage_library <- sl_lib_second_stage
  if (is.null(second_stage_library) &&
      (outcome_library_supplied || common_library_supplied))
    second_stage_library <- sl_lib_outcome
  nuisance_source <- match.arg(nuisance_source)
  model <- match.arg(model)
  predictor_checks <- l2_predictor_sink()
  cache <- NULL
  if (!is.null(nuisance_fit)) {
    if (nuisance_source != "estimated") stop("nuisance_fit cannot be used with oracle_error")
    cache <- l2_cached_reference(nuisance_fit,data,Y,A,C,X)
    folds <- max(cache$fold_id); seed <- cache$seed
    nuisance_method <- cache$method
    sl_lib_prop <- cache$lib_e; sl_lib_miss <- cache$lib_r; sl_lib_outcome <- cache$lib_y
    propensity_clip <- cache$clip; response_clip <- cache$response_clip
    if (!fallback_supplied) learner_fallback <-
      if (is.null(cache$learner_fallback)) "error" else cache$learner_fallback
    if (strategy_supplied && moment_strategy != cache$strategy)
      stop("moment_strategy must match the initial fit")
    moment_strategy <- cache$strategy
  }
  if (is.null(requested_second_stage_method))
    requested_second_stage_method <- nuisance_method
  if (is.null(second_stage_library)) second_stage_library <- sl_lib_outcome

  if (length(conf_level) != 1L || !is.finite(conf_level) ||
      conf_level <= 0 || conf_level >= 1)
    stop("conf_level must lie strictly between zero and one")
  delta <- l2_as_pair(delta, "delta", 1)
  delta_R <- l2_as_pair(delta_R, "delta_R")
  if (!is.null(delta_K)) delta_A <- delta_K
  delta_A <- l2_as_pair(delta_A, "delta_K")
  delta_M <- l2_as_pair(delta_M, "delta_M")
  l2_validate_inputs(data, Y, A, C, X, delta, delta_R, delta_A, delta_M)
  n <- nrow(data)
  controlled_error <- nuisance_source == "oracle_error"
  requested_folds <- as.integer(folds)
  minimum_folds <- if (moment_strategy == "three_way") 3L else 2L
  if (!controlled_error && (length(requested_folds) != 1L ||
      is.na(requested_folds) || requested_folds < 1L || n < minimum_folds))
    stop("Estimated nuisances require a valid fold count and enough observations")
  folds <- if (controlled_error) 1L else
    max(minimum_folds, min(requested_folds, n))
  set.seed(seed)
  fold_id <- if (controlled_error) rep(1L, n) else
    sample(rep(seq_len(folds), length.out = n))
  if (!is.null(cache)) fold_id <- cache$fold_id
  baseline_score <- numeric(n)
  zero_ref <- !controlled_error && all(delta_A == 0) &&
    all((if (model == "net") delta_M else delta_R) == 0)
  ref_strategy <- moment_strategy
  if (!is.null(cache)) ref_splits <- cache$splits
  else if (zero_ref) ref_splits <- l2_reference_splits(data,Y,A,C,X,fold_id,
    ref_strategy,nuisance_method,sl_lib_prop,sl_lib_miss,sl_lib_outcome,propensity_clip,seed,response_clip = response_clip,learner_fallback = learner_fallback)
  zcrit <- stats::qnorm(1 - (1 - conf_level) / 2)
  has_oracle <- all(c("p_A1_given_X", "p_C0_given_X", "p_C1_given_X",
    "mu_Y0_given_XC0", "mu_Y1_given_XC0", "mu_Y0", "mu_Y1", "X1",
    "treatment_lp_X", "confounding_strength") %in% names(data))
  estimators <- c("plugin", "eif", if (has_oracle) "true_eif")
  arm_rows <- vector("list", 4L * length(estimators))
  arm_scores <- vector("list", 4L * length(estimators))
  regularity <- list()
  for (a in 0:1) {
    sc <- lapply(c("psi", "VR", "VA", "W"), function(x)
      stats::setNames(lapply(estimators, function(est) rep(NA_real_, n)), estimators))
    names(sc) <- c("psi", "VR", "VA", "W")
    for (v in seq_len(folds)) {
      if (controlled_error) {
        ## No regressions are fitted in this simulation mode: all nuisance
        ## estimates are directly constructed as DGP functions plus controlled
        ## errors, so sample splitting is neither needed nor used.
        te <- reg <- tr <- rep(TRUE, n)
      } else {
        te <- fold_id == v
        if (moment_strategy == "three_way") {
          regression_fold <- if (v == 1L) folds else v - 1L
          reg <- fold_id == regression_fold
          tr <- !(te | reg)
        } else {
          reg <- tr <- !te
        }
      }
      nonfit <- if (controlled_error || moment_strategy == "shared_training") te else !tr
      ns <- if (zero_ref || !is.null(cache)) ref_splits[[v]] else if (nuisance_source == "oracle_error")
        l2_split_nuisance_oracle_error(data, X, tr, te,
          nuisance_error_rate, nuisance_error_scale, nuisance_error_sign,
          propensity_clip = propensity_clip, response_clip = response_clip) else
        l2_split_nuisance(data, Y, A, C, X, tr, nonfit, nuisance_method,
          sl_lib_prop, sl_lib_miss, sl_lib_outcome, propensity_clip = propensity_clip, response_clip = response_clip,
          learner_fallback = learner_fallback, context = paste("fold",v))
      l2_add_predictor_table(predictor_checks,ns$predictor_diagnostics)
      l2_add_learner_table(predictor_checks,ns$learner_diagnostics)
      if (!controlled_error) {
        if (moment_strategy == "three_way") {
          nonfit_id <- which(nonfit)
          ns$regression <- lapply(ns$test, `[`, match(which(reg), nonfit_id))
          ns$test <- lapply(ns$test, `[`, match(which(te), nonfit_id))
        } else ns$regression <- ns$train
      }
      if (has_oracle) ns0 <- l2_split_nuisance_oracle_error(data, X, tr, te,
        0, c(e = 0, rho = 0, regression = 0),
        c(e = 1, rho = 1, regression = 1))
      if (a == 0L) baseline_score[te] <-
        l2_baseline_score(data[[Y]][te], data[[A]][te], data[[C]][te] == 0, ns$test)
      e <- ns$test[[paste0("e", a)]]; rho <- ns$test[[paste0("rho", a)]]
      mu <- ns$test[[paste0("mu", a)]]
      yy <- data[[Y]][te]; y0 <- yy; y0[!is.finite(y0)] <- 0
      z <- y0 - mu; Rind <- as.numeric(data[[C]][te] == 0)
      Ia <- as.numeric(data[[A]][te] == a); S <- Ia * Rind; g <- e * rho
      if (nuisance_source == "oracle_error") {
        nu <- l2_oracle_cs_moments(data[te, , drop = FALSE], a, mu)
        esc <- l2_nuisance_error_scale(nuisance_error_scale)
        esign <- l2_nuisance_error_sign(nuisance_error_sign)
        emag <- n^(-nuisance_error_rate) * esc[["regression"]] *
          esign[["regression"]]
        for (k in 1:4) nu[[paste0("nu", k)]] <-
          nu[[paste0("nu", k)]] +
          emag * ns$test[[paste0("err_nu", k)]]
        nu$nu2 <- pmax(nu$nu2, 1e-8)
        nu$nu4 <- pmax(nu$nu4, 1e-8)
      } else {
        iao <- data[[A]][reg] == a & data[[C]][reg] == 0
        mutr <- ns$regression[[paste0("mu", a)]]
        ztr <- data[[Y]][reg] - mutr
        nu <- list(nu1 = rep(0, sum(te)))
        for (k in 2:4) nu[[paste0("nu", k)]] <- l2_pseudo_regression(
          data[reg, , drop = FALSE], X, ztr[iao]^k, iao,
          data[te, , drop = FALSE], requested_second_stage_method,
          second_stage_library, learner_fallback,
          paste("CS residual moment",k,"arm",a,"fold",v), predictor_checks)
      }
      b <- delta[a + 1L] * (1 - rho); q <- 1 - e
      moment_scores <- function(k, w, we, wr, nuk, nukm1,
                                e_use = e, rho_use = rho, z_use = z, second = nu$nu2) {
        g_use <- e_use * rho_use
        if (k == 4 && cs_center) {
          return(l2_centered_interaction(z_use, second, nukm1, nuk,
            S / g_use, Ia - e_use, Ia / e_use * (Rind - rho_use), w, we, wr))
        }
        plugin <- S / g_use * w * z_use^k
        eif <- w * nuk + S / g_use * w *
          (z_use^k - nuk - k * nukm1 * z_use) +
          we * nuk * (Ia - e_use) +
          wr * nuk * Ia / e_use * (Rind - rho_use)
        list(plugin = plugin, eif = eif)
      }
      sc$psi$plugin[te] <- S / g * y0
      sc$psi$eif[te] <- mu + S / g * z
       tmp <- if (model == "separated")
         moment_scores(2, b^2, 0, -2 * delta[a + 1L] * b,
                       nu$nu2, nu$nu1) else
         moment_scores(2, rep(1, length(b)), 0, 0,
                       nu$nu2, nu$nu1)
      sc$VR$plugin[te] <- tmp$plugin; sc$VR$eif[te] <- tmp$eif
      tmp <- moment_scores(2, q^2, -2 * q, 0, nu$nu2, nu$nu1)
      sc$VA$plugin[te] <- tmp$plugin; sc$VA$eif[te] <- tmp$eif
       tmp <- if (model == "separated")
         moment_scores(4, q^4 * b^2, -4 * q^3 * b^2,
           -2 * delta[a + 1L] * q^4 * b, nu$nu4, nu$nu3) else
         moment_scores(4, q^4, -4 * q^3, 0, nu$nu4, nu$nu3)
      sc$W$plugin[te] <- tmp$plugin; sc$W$eif[te] <- tmp$eif
      if (has_oracle) {
        e0 <- ns0$test[[paste0("e", a)]]
        rho0 <- ns0$test[[paste0("rho", a)]]
        mu0 <- ns0$test[[paste0("mu", a)]]
        z0 <- y0 - mu0
        nu0 <- l2_oracle_cs_moments(data[te, , drop = FALSE], a, mu0,
          nodes = 200L)
        b0 <- delta[a + 1L] * (1 - rho0); q0 <- 1 - e0
        sc$psi$true_eif[te] <- mu0 + S / (e0 * rho0) * z0
        tmp0 <- if (model == "separated")
          moment_scores(2, b0^2, 0, -2 * delta[a + 1L] * b0,
            nu0$nu2, nu0$nu1, e0, rho0, z0) else
          moment_scores(2, rep(1, length(b0)), 0, 0,
            nu0$nu2, nu0$nu1, e0, rho0, z0)
        sc$VR$true_eif[te] <- tmp0$eif
        tmp0 <- moment_scores(2, q0^2, -2 * q0, 0,
          nu0$nu2, nu0$nu1, e0, rho0, z0)
        sc$VA$true_eif[te] <- tmp0$eif
        tmp0 <- if (model == "separated")
          moment_scores(4, q0^4 * b0^2, -4 * q0^3 * b0^2,
            -2 * delta[a + 1L] * q0^4 * b0, nu0$nu4, nu0$nu3,
            e0, rho0, z0, nu0$nu2) else
          moment_scores(4, q0^4, -4 * q0^3, 0, nu0$nu4, nu0$nu3,
            e0, rho0, z0, nu0$nu2)
        sc$W$true_eif[te] <- tmp0$eif
      }
    }
    for (est in estimators) {
      val <- vapply(sc, function(x) mean(x[[est]]), numeric(1))
      raw_moments <- val
      val[c("VR", "VA", "W")] <- pmax(val[c("VR", "VA", "W")], 0)
      miss_radius <- if (model == "separated")
        delta_R[a + 1L] else delta_M[a + 1L]
      H <- val["VA"] + miss_radius * sqrt(val["W"])
      required <- c(if (miss_radius > 0) "VR",
                    if (delta_A[a + 1L] > 0) "VA",
                    if (miss_radius > 0 && delta_A[a + 1L] > 0) "W")
      regularity[[length(regularity) + 1L]] <- data.frame(arm = a,
        estimator = est, positive_required_moments = all(raw_moments[required] > 0),
        clipped_moments = paste(names(raw_moments)[raw_moments < 0 &
          names(raw_moments) %in% c("VR", "VA", "W")], collapse = ","))
      rad <- miss_radius * sqrt(val["VR"]) +
        delta_A[a + 1L] * sqrt(H)
      ifVR <- if (val["VR"] > 0) miss_radius /
        (2 * sqrt(val["VR"])) else 0
      ifVA <- if (H > 0) delta_A[a + 1L] / (2 * sqrt(H)) else 0
      ifW <- if (H > 0 && val["W"] > 0)
        delta_A[a + 1L] * miss_radius /
          (4 * sqrt(H) * sqrt(val["W"])) else 0
      rad_if <- ifVR * (sc$VR[[est]] - val["VR"]) +
        ifVA * (sc$VA[[est]] - val["VA"]) +
        ifW * (sc$W[[est]] - val["W"])
      psi_if <- sc$psi[[est]] - val["psi"]
      for (endpoint in c("lower", "upper")) {
        sg <- if (endpoint == "lower") -1 else 1
        idx <- length(Filter(Negate(is.null), arm_rows)) + 1L
        rawif <- psi_if + sg * rad_if
        arm_rows[[idx]] <- data.frame(arm = a, endpoint = endpoint,
          estimator = est, estimate = val["psi"] + sg * rad,
          se = stats::sd(rawif) / sqrt(n))
        arm_scores[[idx]] <- rawif
      }
    }
  }
  arm <- do.call(rbind, arm_rows); rownames(arm) <- NULL
  arm$conf_low <- arm$estimate - zcrit * arm$se
  arm$conf_high <- arm$estimate + zcrit * arm$se
  ate <- list(); scores <- list(); j <- 0L
  for (est in estimators) for (ep in c("lower", "upper")) {
    j <- j + 1L; ep0 <- if (ep == "lower") "upper" else "lower"
    i1 <- which(arm$arm == 1 & arm$endpoint == ep & arm$estimator == est)
    i0 <- which(arm$arm == 0 & arm$endpoint == ep0 & arm$estimator == est)
    val <- arm$estimate[i1] - arm$estimate[i0]
    raw <- arm_scores[[i1]] - arm_scores[[i0]]; se <- stats::sd(raw) / sqrt(n)
    ate[[j]] <- data.frame(endpoint = ep, estimator = est, estimate = val,
      se = se, conf_low = val - zcrit * se, conf_high = val + zcrit * se)
    scores[[paste(est, ep, sep = "_")]] <- raw
  }
  ate_df <- do.call(rbind, ate)
  outward <- do.call(rbind, lapply(unique(ate_df$estimator), function(est) {
    lo <- ate_df[ate_df$estimator == est & ate_df$endpoint == "lower", ]
    hi <- ate_df[ate_df$estimator == est & ate_df$endpoint == "upper", ]
    data.frame(estimator = est, lower = lo$conf_low, upper = hi$conf_high)
  }))
  out <- list(arm = arm, ate = ate_df, identified_set_ci = outward,
       scores = scores,
       fold_id = fold_id,
       crossfit_roles = if (controlled_error) NULL else data.frame(
         evaluation_fold = seq_len(folds),
         regression_fold = if (moment_strategy == "three_way")
           c(folds, seq_len(folds - 1L)) else NA_integer_,
         fit_folds = vapply(seq_len(folds), function(v) {
           excluded <- if (moment_strategy == "three_way")
             c(v, if (v == 1L) folds else v - 1L) else v
           paste(setdiff(seq_len(folds), excluded), collapse = ",")
         }, character(1))),
       parameters = list(delta = delta, delta_R = delta_R,
         delta_A = delta_A, delta_K = delta_A,
         delta_M = delta_M, model = model, folds = folds,
         requested_folds = requested_folds,
         propensity_clip = propensity_clip, response_clip = response_clip,
         moment_strategy = moment_strategy, cs_center = cs_center,
         sample_splitting = if (controlled_error)
           "none: nuisances directly perturbed" else
             if (moment_strategy == "three_way") "rotating three-stage cross-fitting"
             else "shared-training cross-fitting"),
       inference_note = paste("EIF intervals use the orthogonal endpoint score;",
         "plug-in intervals condition on fitted nuisances and need not account",
         "for first-order nuisance-estimation error."),
       call = match.call())
  out$moment_diagnostics <- do.call(rbind, regularity)
  out$predictor_diagnostics <- l2_predictor_table(predictor_checks)
  out$learner_diagnostics <- l2_learner_table(predictor_checks)
  out$parameters$learner_fallback <- learner_fallback
  out$parameters$second_stage_method <- requested_second_stage_method
  out$parameters$sl_lib_second_stage <- second_stage_library
  out$reused_nuisance_fit <- !is.null(cache)
  joint <- l2_joint_covariance(out$scores)
  out$influence_covariance <- joint$influence
  out$estimate_covariance <- joint$estimate
  out$baseline <- mean(baseline_score)
  if (zero_ref) out$benchmark_reference <- c(
    l2_reference_scores(data,Y,A,C,fold_id,ref_splits),
    list(signature=l2_reference_signature(data,Y,A,C,X), fold_id=fold_id,
         strategy=ref_strategy, method=nuisance_method, seed=seed,
         clip=propensity_clip, response_clip=response_clip, learner_fallback=learner_fallback, lib_e=sl_lib_prop, lib_r=sl_lib_miss, lib_y=sl_lib_outcome))
  if (zero_ref) {
    rr <- out$benchmark_reference
    rr$estimates["aipw"] <- out$ate$estimate[out$ate$estimator=="eif" & out$ate$endpoint=="lower"]
    rr$centered <- list(plugin=rr$scores$plugin-rr$estimates[["plugin"]],
                        aipw=out$scores$eif_lower)
    out$benchmark_reference <- rr
  }
  if (!is.null(cache)) out$benchmark_reference <- nuisance_fit$benchmark_reference
  class(out) <- c("jointbounds_l2_cs_cf", "list")
  out
}

l2_oracle_cs_moments <- function(data, a, center, nodes = 100L) {
  q <- l2_dgp_error_quantiles(data, nodes)
  mu <- data[[paste0("mu_Y", a)]]; yy <- outer(mu, q, "+")
  link <- as.character(data$density_ratio_link[1L])
  latent <- function(z) if (link == "bounded") tanh(z) else z
  informative_intercept <- l2_dgp_scalar(data, "informative_intercept", -2.4)
  informative_coef <- if ("informative_outcome_coef" %in% names(data))
    data$informative_outcome_coef else rep(.45, nrow(data))
  pui <- if (data$informative_missingness[1L] == 1)
    stats::plogis(outer(informative_intercept + .35 * a + .25 * data$X1,
                        rep(1, length(q))) +
      outer(informative_coef, latent(q))) else
    matrix(0, nrow(data), nodes)
  pA1 <- stats::plogis(outer(data$treatment_lp_X,
    data$confounding_strength[1L] * latent(q), "+"))
  w <- (if (a == 1) pA1 else 1 - pA1) * (1 - pui)
  z <- yy - center
  ans <- list(nu1 = rowSums(w * z) / rowSums(w))
  for (k in 2:4) ans[[paste0("nu", k)]] <- rowSums(w * z^k) / rowSums(w)
  ans
}

l2_check_cs_center <- function(cs_center) {
  if (!is.logical(cs_center) || length(cs_center) != 1L || is.na(cs_center))
    stop("cs_center must be TRUE or FALSE", call. = FALSE)
}

# Conditional variance of the squared residual. Keep the signed regression
# contrast here: nonnegativity is enforced only on the pooled moment.
l2_centered_interaction <- function(z, nu2, nu3, nu4, ip, de, drho, w, we, wr) {
  v <- nu4 - nu2^2
  squared <- (z^2 - nu2)^2
  list(plugin = ip * w * squared,
       eif = w * (v + ip * (squared - v - 4 * nu3 * z)) +
         (we * de + wr * drho) * v)
}
