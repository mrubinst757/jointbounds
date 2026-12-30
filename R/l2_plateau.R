# Plug-in grid only. Each cache lives for one grid with fixed fits and basis.
# Work in signed arm units (upper or negative lower), so larger is worse.
l2_plateau_state <- function(tol, model, method, mass_balance) {
  if (is.null(tol)) return(NULL)
  if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol < 0)
    stop("saturation_tol must be NULL or a finite nonnegative number")
  if (model != "net" || !isTRUE(mass_balance) || method == "cs")
    stop("saturation_tol needs a net sharp sieve fit with mass_balance = TRUE")
  state <- new.env(parent = emptyenv())
  state$tol <- tol / 2
  state$anchors <- vector("list", 4L)
  state
}

# An independent exact check. With K fixed, the outcome weight is M >= rho.
# Otherwise e*M + q*L >= e*floor_M. Total mass is one. The upper bound
# assigns all remaining mass to the best outcome. Construct a feasible
# witness by doing this within identical balance rows (and q when needed).
l2_plateau_cap <- function(y, B, w, rho, q, m, k) {
  best <- max(y)
  at_best <- y == best
  floor_m <- if (m == 0) rep(1, length(y)) else rho
  groups <- if (k == 0) B else cbind(B, q)
  id <- rep.int(1L, length(y))
  n_top <- sum(at_best)
  for (j in seq_len(ncol(groups))) {
    x <- groups[, j]
    if (all(x == x[1L])) next
    # Integer codes avoid merging nearly identical covariates.
    key <- paste(id, match(x, unique(x)))
    levels <- unique(key)
    if (length(levels) > n_top) return(NULL)
    id <- match(key, levels)
  }
  total <- function(x) drop(rowsum(w * x, id, reorder = FALSE))[id]
  top <- total(at_best)
  if (any(top == 0)) return(NULL)
  M <- floor_m + at_best * total(1 - floor_m) / top
  L <- if (k == 0) M else at_best * total(1) / top
  if (sum(w * (M - 1)^2) > m^2 || sum(w * (L - M)^2 / M) > k^2)
    return(NULL)
  floor_weight <- if (k == 0) floor_m else (1 - q) * floor_m
  best + sum(w * floor_weight * (y - best))
}

# A dual fit's reported primal value can violate balance or a budget.
# Project the deviations onto the balance null space, then contract toward
# M=L=1 to meet all inequalities. Convexity bounds both budgets after scaling.
l2_plateau_witness <- function(y, B, w, rho, q, m, k, par, sigma) {
  n <- length(y)
  nu <- list(e1 = 1 - q, rho1 = rho)
  ev <- l2_dual_evaluate(y, rep(1, n), rep(0, n), 1, nu, B, 1,
                         par, sigma, model = "net", delta_M = m)
  if (any(!is.finite(c(ev$M, ev$L)))) return(NA_real_)
  sw <- sqrt(w)
  Q <- qr(B * sw)
  project <- function(z) qr.resid(Q, sw * z) / sw
  u <- if (m == 0) numeric(n) else project(ev$M - 1)
  v <- if (k == 0) u else project(ev$L - 1)
  if (k > 0) {
    h <- project(q)
    h2 <- sum(w * h^2)
    if (h2 > .Machine$double.eps) {
      shift <- h * sum(w * h * (v - u)) / h2
      v <- v - shift
    }
  }
  if (any(!is.finite(c(u, v)))) return(NA_real_)
  t <- min(1, (1 - rho[u < 0]) / -u[u < 0], -1 / v[v < 0])
  if (sum(w * u^2) > m^2) t <- min(t, m / sqrt(sum(w * u^2)))
  spend <- function(s) sum(w * (s * (v - u))^2 / (1 + s * u))
  if (spend(t) > k^2) {
    # The perspective penalty is convex and zero at s=0.
    t <- t * k^2 / spend(t)
  }
  t <- max(0, t) * (1 - 1e-12)
  u <- t * u
  v <- t * v
  residual <- function(z) max(abs(crossprod(B, w * z)) /
                                 pmax(1, colSums(abs(B) * w)))
  if (any(1 + u < rho) || any(1 + v < 0) || sum(w * u^2) > m^2 ||
      sum(w * (v - u)^2 / (1 + u)) > k^2 ||
      max(residual(u), residual(v), abs(sum(w * q * (v - u)))) > 1e-12)
    return(NA_real_)
  sigma * sum(w * y * (1 + (1 - q) * u + q * v))
}

# Use only original anchors, never a chain of approximate extrapolations.
l2_plateau_lookup <- function(anchors, m, k, tol) {
  best <- NULL
  for (a in anchors) {
    if (m == a$m && k > a$k && a$k > 0) {
      change <- a$lk * (k^2 - a$k^2)
      axis <- "delta_K"
    } else if (k == a$k && m > a$m && a$m > 0) {
      change <- a$lm * (m^2 - a$m^2)
      axis <- "delta_M"
    } else next
    error <- a$gap + change
    if (is.finite(error) && is.finite(a$value + change) && error <= tol &&
        (is.null(best) || a$value + change < best$value))
      best <- list(value = a$value + change, error = error, axis = axis,
                   source = a$id, exact = a$exact)
  }
  best
}

l2_plateau_solve <- function(state, arm, r, B, radius_m, radius_k, sigma, solve) {
  slot <- 2L * arm + if (sigma < 0) 1L else 2L
  anchors <- state$anchors[[slot]]
  m <- radius_m
  k <- radius_k
  mark <- function(fit, kind, source = state$id, axis = NA_character_,
                   error = NA_real_, retried = FALSE) {
    fit$plateau <- data.frame(kind = kind, source_grid_id = source,
                              axis = axis, error_bound = error, retried = retried)
    fit
  }
  hit <- l2_plateau_lookup(anchors, m, k, state$tol)
  if (!is.null(hit))
    return(mark(list(value = hit$value), if (hit$exact) "exact" else "bounded",
                hit$source, hit$axis, hit$error))

  use <- which(r$obs)
  if (!length(use)) stop("No observed outcomes in arm")
  y <- r$y[use]
  w <- r$w[use] / sum(r$w[use])
  rho <- r$rho[use]
  q <- r$q[use]
  B <- B[use, , drop = FALSE]
  remember <- function(value, gap, lm, lk, exact) {
    a <- list(id = state$id, m = m, k = k, value = value, gap = gap,
              lm = lm, lk = lk, exact = exact)
    state$anchors[[slot]] <- c(anchors, list(a))
  }
  cap <- l2_plateau_cap(sigma * y, B, w, rho, q, m, k)
  if (!is.null(cap)) {
    remember(cap, 0, 0, 0, TRUE)
    return(mark(list(value = cap), "analytic", error = 0))
  }
  fit <- solve(FALSE)
  retry <- !fit$diagnostic_ok
  if (retry) {
    second <- tryCatch(solve(TRUE), error = function(e) NULL)
    if (!is.null(second) && second$diagnostic_ok) fit <- second
  }
  if (state$tol > 0 && fit$diagnostic_ok && is.finite(fit$value)) {
    feasible <- tryCatch(l2_plateau_witness(y, B, w, rho, q, m, k,
                                           fit$coefficients, sigma),
                         error = function(e) NA_real_)
    gap <- fit$value - feasible
    if (is.finite(gap) && gap >= 0 && gap <= state$tol)
      remember(fit$value, gap, fit$lambda_M, fit$lambda_K, FALSE)
  }
  mark(fit, "optimized", retried = retry)
}

l2_plateau_rows <- function(diagnostics, id) {
  do.call(rbind, lapply(0:1, function(a) {
    do.call(rbind, lapply(c("lower", "upper"), function(ep) {
      fit <- diagnostics[[a + 1L]]$sharp[[ep]]
      lower <- (ep == "lower")
      data.frame(grid_id = id, arm = a, endpoint = ep,
                 ate_endpoint = if (lower == (a == 1)) "lower" else "upper",
                 arm_value = if (lower) -fit$value else fit$value, fit$plateau)
    }))
  }))
}
