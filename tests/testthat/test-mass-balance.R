test_that("mass balance preserves shifts and detects redundant equations", {
  x <- seq(-1, 1, length.out = 80)
  B <- cbind(1, x)
  e <- plogis(x + x^2)
  r <- list(y = x^2 + sin(12*x), obs = rep(TRUE, 80), e = e, q = 1-e,
            w = 2 + x, rho = rep(.6, 80))
  fit <- function(z, m, k) l2_dual_arm(z, B, 1-r$rho, m, k, m,
                                      "net", 1, list(reltol = 1e-12))
  for (m in c(0, .15)) for (k in c(0, .15)) {
    a <- suppressWarnings(fit(r, m, k))
    b <- suppressWarnings(fit(within(r, y <- y + 24), m, k))
    expect_equal(b$value - a$value, 24, tolerance = 1e-6)
    expect_identical(a$mass_active, k > 0)
    expect_lt(abs(a$mass_error), 1e-4)
  }
  r$e[] <- r$q[] <- .5
  expect_false(suppressWarnings(fit(r, .15, .15))$mass_active)
})

test_that("propensity derivative includes the unprojected mass multiplier", {
  ev <- function(e) l2_dual_evaluate(1:3, rep(1,3), rep(0,3), 1,
    list(e1 = rep(e,3), rho1 = rep(.6,3)), matrix(1,3,1), 1,
    c(log(2), log(3), 0, 0, .7), 1, model = "net")
  h <- 1e-6
  expect_equal((ev(.4+h)$H-ev(.4-h)$H)/(2*h), ev(.4)$d_e, tolerance = 1e-6)
})

test_that("direct sieve preserves mass under outcome translation", {
  skip_if_not_installed("CVXR")
  d <- data.frame(Y = c(0, 0, 0, -1, 0, 1), A = rep(0:1, each = 3), C = 0)
  e <- c(.5, .5, .5, .25, .5, .75)
  nuis <- list(e0 = 1-e, e1 = e, rho0 = rep(1, 6), rho1 = rep(1, 6),
               mu0 = rep(0, 6), mu1 = rep(0, 6))
  fit <- function(y, mass = TRUE) l2_frontier_direct(transform(d, Y = y),
    "Y", "A", "C", character(), target = -4/11 + .03, nuisance = nuis,
    solver = "ECOS", mass_balance = mass)
  z <- fit(d$Y)
  expect_true(z$feasible)
  expect_true(z$arms[[2]]$mass_active)
  expect_false(z$arms[[1]]$mass_active)
  expect_lt(abs(z$arms[[2]]$mass_error), 1e-6)
  expect_equal(z$radius, fit(d$Y + 5)$radius, tolerance = 1e-4)
  expect_false(fit(d$Y, FALSE)$arms[[2]]$mass_active)
})
