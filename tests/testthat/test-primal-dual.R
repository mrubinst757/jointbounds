pd_example <- function(n=900) {
  set.seed(111)
  X <- rnorm(n)
  A <- rbinom(n,1,plogis(.5*X))
  C <- rbinom(n,1,.15)
  Y <- ifelse(C,NA,rbinom(n,1,.5)*exp(7+.3*X+.5*A+rnorm(n)))
  data.frame(X,A,C,Y)
}

test_that("positive remains the default and zero radii retain baseline scores", {
  d <- pd_example()
  run <- function(...) l2_sharp_crossfit(d,"Y","A","C","X",folds=3,
    delta_M=0,delta_K=0,nuisance_method="glm",...)
  a <- run()
  expect_equal(a$parameters$solver,"positive")
  expect_identical(a$scores,run(solver="positive")$scores)
  expect_identical(a$scores,run(solver="primal_dual")$scores)
  expect_error(run(solver="primal_dual",model="separated"),"net")
})

test_that("the primal-dual solution and the score agree across all budget regimes", {
  skip_if_not_installed("ECOSolveR")
  n <- 200
  y <- rep(0:1,100)
  B <- matrix(1,n)
  r <- list(obs=rep(TRUE,n),y=y,q=rep(.5,n),rho=rep(.94,n),w=rep(1,n))
  for (dm in c(0,.03,.1)) for (dk in c(0,.1,2)) {
    if (dm==0 && dk==0) next
    f <- l2_pd_arm(r,B,dm,dk,-1,l2_diagnostic_control(),TRUE)
    z <- l2_pd_evaluate(y,rep(1,n),rep(0,n),1,list(e1=1-r$q,rho1=r$rho),
                        B,f$coefficients,-1)
    p <- max(.5-.5*dm,.47)
    target <- -(p+max(0,p-dk*sqrt(p*(1-p))))/2
    expect_equal(f$value,target,tolerance=1e-6)
    expect_equal(f$primal_value,target,tolerance=1e-6)
    expect_equal(mean(z$H)+dm^2*f$lambda_M+dk^2*f$lambda_K,target,tolerance=1e-5)
    expect_equal(f$slack_fit,c(dm>.06,dk>1))
    expect_lt(max(f$complementarity),1e-6)
    if (dm>.06 && dk==0) expect_equal(z$d_rho,-y,tolerance=1e-6)
  }
  f <- l2_pd_arm(r,B,.06,0,-1,l2_diagnostic_control(),TRUE)
  expect_true(f$near_transition)
})

test_that("continuous X, costs, and a mass equation give valid held-out score inputs", {
  skip_if_not_installed("ECOSolveR")
  d <- pd_example()
  run <- function(d) suppressWarnings(l2_sensitivity_band(
    d,"Y","A","C","X",expand.grid(delta_M=c(0,.4),delta_K=c(0,.1)),
    bound_method="sharp",solver="primal_dual",B=30,keep_fits=TRUE,
    nuisance_method="glm",folds=3,diagnostic_control=list(warn=FALSE)))
  z <- run(d)
  expect_true(all(is.finite(z$results$se)))
  expect_true(all(is.finite(z$results$estimate)))
  expect_true(any(z$dual_diagnostics$mass_active))
  expect_lt(max(z$dual_diagnostics$maximum_normalization_error),1e-5)
  expect_lt(max(z$dual_diagnostics$maximum_budget_violation),1e-5)
  expect_equal(z$results$estimate[1:2],rep(z$baseline,2),tolerance=1e-6)
  expect_true(nrow(l2_tipping_band(z,B=30)$frontier)>0)
  d$Y <- d$Y/1000
  expect_equal(z$results$estimate/1000,run(d)$results$estimate,tolerance=1e-5)
})

test_that("plug-in program agrees with stationary weights with an active mass row", {
  skip_if_not_installed("ECOSolveR")
  d <- pd_example(1500)
  args <- list(data=d,Y="Y",A="A",C="C",X="X",basis=~X,
    nuisance_method="glm",method="sharp",solver="primal_dual",
    keep_nuisance=TRUE,diagnostic_control=list(warn=FALSE))
  f <- do.call(l2_bounds,c(args,list(delta_M=.04,delta_K=.1)))
  B <- l2_basis(d,"X",~X)
  for (a in 0:1) for (sigma in c(-1,1)) {
    fit <- f$diagnostics[[a+1]]$sharp[[if (sigma==1) "upper" else "lower"]]
    z <- l2_pd_evaluate(d$Y,d$A,d$C,a,f$nuisance,B,fit$coefficients,sigma)
    r <- l2_reference_quantities(d$Y,d$A,d$C,a,f$nuisance)
    est <- weighted.mean(z$H[z$obs],r$w[z$obs])+.04^2*fit$lambda_M+.1^2*fit$lambda_K
    expect_equal(est,fit$value,tolerance=1e-6)
    expect_lt(abs(fit$mass_error),1e-6)
    expect_lt(max(fit$complementarity),1e-4)
  }
  args$keep_nuisance <- NULL
  g <- do.call(l2_sensitivity_grid,c(args,list(grid=data.frame(delta_M=.04,delta_K=.1))))
  expect_equal(g$results$lower,f$ate$lower,tolerance=1e-5)
})
