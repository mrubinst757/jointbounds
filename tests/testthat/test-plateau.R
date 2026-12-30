plateau_grid <- function(g, tol, method = "sharp", ...) {
  d <- data.frame(A = rep(0:1, 120), C = rep(c(rep(0, 18), 1, 1), 12),
                  Y = rep(c(0,0,1,1), 60))
  l2_sensitivity_grid(d, "Y", "A", "C", character(), g, method = method,
    nuisance_method = "glm", folds = 2, seed = 19, saturation_tol = tol,
    diagnostic_control = list(warn = FALSE), ...)
}

test_that("the exact missingness plateau preserves the original grid and CS rows", {
  g <- data.frame(delta_M = c(.6,.4,.01), delta_K = 0)
  ref <- suppressWarnings(plateau_grid(g, NULL, "both"))
  expect_null(ref$saturation)
  expect_warning(z <- plateau_grid(g, 0, "both"), "plug-in endpoints reused")
  expect_equal(z$results$grid_id, rep(1:3, each = 2))
  expect_equal(z$results$lower[z$results$method == "cs"],
               ref$results$lower[ref$results$method == "cs"])
  expect_false(any(z$results$lower_extrapolated[z$results$method == "cs"]))
  a <- subset(z$saturation, grid_id == 1)
  expect_true(all(a$source_grid_id == 2 & a$kind == "exact" & a$axis == "delta_M"))
  expect_true(all(a$error_bound == 0))
  expect_true(all(z$saturation$kind[z$saturation$grid_id == 3] == "optimized"))
  expect_equal(z$results$lower[2], z$results$lower[4])
  expect_equal(z$results$upper[2], z$results$upper[4])
  expect_equal(nrow(z$diagnostic_table), 4L)
})

test_that("confounding saturation is arm specific and does not cross rows", {
  g <- data.frame(delta_M = c(0,0,.01), delta_K_0 = c(2,3,4), delta_K_1 = .02)
  expect_warning(z <- plateau_grid(g, 0), "plug-in endpoints reused")
  a <- z$saturation
  expect_true(all(a$kind[a$grid_id == 2 & a$arm == 0] == "exact"))
  expect_true(all(a$axis[a$grid_id == 2 & a$arm == 0] == "delta_K"))
  expect_false(any(a$kind[a$grid_id == 3] == "exact"))
  expect_false(any(a$kind[a$arm == 1] == "exact"))
  expect_equal(z$results$lower_extrapolated, c(FALSE, TRUE, FALSE))
})

test_that("bounded reuse respects the squared budget, gap, and sign", {
  g <- data.frame(delta_M = c(.01, .011, .1), delta_K = 0)
  expect_warning(z <- plateau_grid(g, .002), "plug-in endpoints reused")
  expect_true(all(z$saturation$kind[z$saturation$grid_id == 2] == "bounded"))
  expect_false(any(z$saturation$kind[z$saturation$grid_id == 3] == "bounded"))
  expect_true(all(z$results$lower_reuse_error <= .002))
  expect_true(all(z$results$upper_reuse_error <= .002))
  ref <- suppressWarnings(plateau_grid(g, NULL))
  expect_lte(z$results$lower[2], ref$results$lower[2] + 1e-8)
  expect_gte(z$results$upper[2], ref$results$upper[2] - 1e-8)
  expect_lte(ref$results$lower[2] - z$results$lower[2], z$results$lower_reuse_error[2]+1e-8)
  expect_lte(z$results$upper[2] - ref$results$upper[2], z$results$upper_reuse_error[2]+1e-8)
  a <- list(list(id=1L,m=.2,k=.1,lm=2,lk=.001,gap=.02,value=1,exact=FALSE))
  expect_null(l2_plateau_lookup(a,.2,.3,.01))
  expect_null(l2_plateau_lookup(a,.3,.3,1))
  expect_equal(l2_plateau_lookup(a,.2,.3,.1)$error, .02008)
})

test_that("diagnostic failures alone cannot create anchors", {
  state <- l2_plateau_state(.1,"net","sharp",TRUE)
  state$id <- 1L
  rr <- list(obs=c(TRUE,TRUE), w=c(1,1), y=0:1, rho=c(.5,.5), q=c(.5,.5))
  bad <- function(retry) list(value=.1, diagnostic_ok=FALSE,lambda_M=1e-12)
  z <- l2_plateau_solve(state, 1, rr, matrix(1,2,1), .01, 0, -1, bad)
  expect_true(z$plateau$retried)
  expect_null(state$anchors[[3]])
  expect_error(l2_plateau_state(-1,"net","sharp",TRUE),"nonnegative")
  expect_error(l2_plateau_state(0,"net","cs",TRUE),"net sharp")
  expect_error(l2_plateau_state(0,"separated","sharp",TRUE),"net sharp")
  expect_error(l2_plateau_state(0,"net","sharp",FALSE),"mass_balance")
})

test_that("all analytic grid rows require no fabricated optimizer diagnostics", {
  g <- data.frame(delta_M=c(.4,.5),delta_K=0)
  expect_warning(z <- plateau_grid(g,0), "plug-in endpoints reused")
  expect_equal(nrow(z$diagnostic_table),0L)
  expect_true(all(z$diagnostic_summary$n_endpoint_fits == 0))
  expect_true(all(z$saturation$kind %in% c("analytic","exact")))
})

test_that("zero budgets do not create spurious zero-multiplier extensions", {
  z <- list(list(id=1L,m=0,k=.1,lm=0,lk=.2,gap=0,value=1,exact=FALSE))
  expect_null(l2_plateau_lookup(z, .01, .1, .1))
  expect_error(l2_sensitivity_band(data.frame(), "Y","A","C",character(),
    data.frame(delta_M=.1,delta_K=.2), saturation_tol=0),
    "only available in l2_sensitivity_grid", fixed=TRUE)
})

test_that("the analytic check respects floors, mass and basis moments", {
  y <- c(0,1,0,1)
  B <- cbind(1,c(0,0,1,1))
  w <- rep(.25,4)
  rho <- rep(.94,4)
  q <- c(.2,.2,.8,.8)
  expect_null(l2_plateau_cap(-y,B,w,rho,q,.05,0))
  expect_equal(l2_plateau_cap(-y,B,w,rho,q,.07,0),-.47)
  expect_equal(l2_plateau_cap(y,B,w,rho,q,.07,0),.53)
  expect_equal(l2_plateau_cap(-y,B,w,rho,q,0,1.1),-.25)
  expect_equal(l2_plateau_cap(-y,B,w,rho,q,.07,1.1),-.235)
  expect_null(l2_plateau_cap(-y,cbind(1,y),w,rho,q,.07,0))
  expect_null(l2_plateau_cap(-y,B,w,rho,q,.07,.01))
})
