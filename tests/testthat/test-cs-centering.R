test_that("centering uses the chain rule for both weight derivatives", {
  z <- c(-2, 0, 1)
  m <- c(1, 2, 3)
  ip <- c(2, 0, 4)
  x <- l2_centered_interaction(z, m, .2, 10, ip, .3, -.1, .4, -.2, -.3)
  expect_equal(x$plugin, ip * .4 * (z^2 - m)^2)
  residual <- z^4 - 10 - .8*z - 2*m*(z^2 - m)
  expect_equal(x$eif, (.4 - .2*.3 + .3*.1)*(10 - m^2) + ip*.4*residual)
})

test_that("CS centering affects only the joint contribution", {
  d <- simulate_l2_data(600, seed = 385)
  args <- list(data=d, Y="Y", A="A", C="C", X=c("X1","X2"),
               nuisance_method="glm", delta_K=.2, delta_M=.1, folds=3)
  fit <- do.call(l2_cs_crossfit, args)
  old <- do.call(l2_cs_crossfit, c(args,list(cs_center=FALSE)))
  expect_false(fit$parameters$cs_center)
  expect_equal(fit$ate, old$ate)
  fit <- do.call(l2_cs_crossfit, c(args,list(cs_center=TRUE)))
  expect_true(fit$parameters$cs_center)
  expect_false(isTRUE(all.equal(old$ate$estimate, fit$ate$estimate)))
  expect_error(do.call(l2_cs_crossfit,c(args,list(cs_center=NA))), "cs_center")
  plug <- do.call(l2_bounds,c(args,list(method="cs")))
  expect_false(plug$parameters$cs_center)
  centered <- do.call(l2_bounds,c(args,list(method="cs",cs_center=TRUE)))
  expect_true(all(is.finite(centered$ate$lower)))
  expect_false(isTRUE(all.equal(plug$ate$lower,centered$ate$lower)))
  args$delta_M <- 0
  expect_equal(do.call(l2_cs_crossfit, args)$ate,
               do.call(l2_cs_crossfit, c(args,list(cs_center=TRUE)))$ate)
})
