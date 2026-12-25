# Borrow information only within the simultaneous coverage event.
l2_tighten_tipping <- function(d) {
  lo <- rev(cummax(rev(d$simultaneous_low)))
  hi <- cummin(ifelse(is.na(d$simultaneous_high), Inf, d$simultaneous_high))
  if (any(lo > hi)) {
    warning("Simultaneous limits contradict nesting across rows; returning uninformative limits.",
            call. = FALSE)
    lo[] <- 0
    hi[] <- Inf
  }
  d$simultaneous_low <- lo
  d$simultaneous_high <- ifelse(is.finite(hi), hi, NA_real_)
  d
}

#' Evaluate a continuous tipping band at missingness radii
#'
#' @param tip A continuous result of `l2_tipping_band()`.
#' @param radius Numeric missingness radii inside the evaluated range.
#' @return A data frame in input order. Between knots the simultaneous lower
#'   limit comes from the right knot. The squared upper limit is interpolated
#'   linearly in squared missingness radius. NA in simultaneous_high means no
#'   finite upper certificate. Pointwise limits apply only at evaluated knots.
#'   The estimate is descriptive.
#' @export
l2_tipping_at <- function(tip, radius) {
  if (!isTRUE(tip$continuous) || !identical(tip$target_type, "fixed"))
    stop("Use a continuous fixed-target result from l2_tipping_band()")
  d <- l2_tighten_tipping(tip$continuous_frontier)
  rx <- tip$radius_x
  x <- d[[rx]]
  if (!is.numeric(radius) || !length(radius) || any(!is.finite(radius)) ||
      any(radius < min(x) | radius > max(x)))
    stop("Supply finite missingness radii inside the evaluated range")
  i <- findInterval(radius, x)
  ans <- d[i, , drop = FALSE]
  rownames(ans) <- NULL
  between <- radius != x[i]
  if (any(between)) {
    j <- i[between]
    t <- (radius[between]^2 - x[j]^2) / (x[j + 1L]^2 - x[j]^2)
    ans[[rx]][between] <- radius[between]
    ans$simultaneous_low[between] <- d$simultaneous_low[j + 1L]
    for (nm in c("estimate", "simultaneous_high")) {
      y <- d[[nm]]
      ans[[nm]][between] <- sqrt((1-t)*y[j]^2 + t*y[j + 1L]^2)
    }
    ans$pointwise_low[between] <- ans$pointwise_high[between] <- NA_real_
  }
  ans
}

# Each panel has its own constant lower edge. Draw the nonincreasing upper
# curve with a left-step approximation so the filled region stays conservative.
l2_tipping_ribbon <- function(d, rx) {
  d <- d[order(d[[rx]]), , drop = FALSE]
  if (nrow(d) < 2L) return(d[FALSE, , drop = FALSE])
  do.call(rbind, lapply(seq_len(nrow(d) - 1L), function(i) {
    j <- i + 1L
    x <- seq(d[[rx]][i], d[[rx]][j], length.out = 101L)
    t <- (x^2 - x[1L]^2) / (x[length(x)]^2 - x[1L]^2)
    y <- sqrt((1-t)*d$simultaneous_high[i]^2 + t*d$simultaneous_high[j]^2)
    z <- d[rep(i, length(x)), , drop = FALSE]
    z[[rx]] <- x
    z$.low <- d$simultaneous_low[j]
    z$.high <- c(y[1L], y[-length(y)])
    z$.panel <- i
    z
  }))
}
