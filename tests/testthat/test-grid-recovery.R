test_that("a failure cannot shift later grid IDs or enter the multiplier maximum", {
  set.seed(91)
  d <- data.frame(Y=rnorm(120),A=rep(0:1,60),C=0,X=rnorm(120))
  grid <- expand.grid(delta_M=c(0,.1,.2),delta_K=c(0,.1,.2))
  ids <- integer()
  local_mocked_bindings(l2_sharp_crossfit=function(data,delta_M,delta_A,...) {
    i <- which(grid$delta_M==delta_M[1] & grid$delta_K==delta_A[1])
    ids <<- c(ids,i)
    if (i %in% c(1L,5L)) stop("no learner")
    scores <- data$Y*(1+delta_M[1])
    list(ate=data.frame(estimator="dr",endpoint=c("lower","upper"),
        estimate=.12+c(-1,1)*(delta_M[1]+delta_A[1])),
        scores=list(dr_lower=scores,dr_upper=-scores),baseline=.12)
  },.package="jointbounds")
  run <- function(...) l2_sensitivity_band(d,"Y","A","C","X",grid,
    bound_method="sharp",B=10,keep_fits=TRUE,...)
  expect_warning(z <- run(),"failed")
  expect_equal(ids,1:9)
  expect_equal(z$failures$grid_id,c(1L,5L))
  expect_equal(z$results$grid_id,rep(1:9,each=2))
  expect_equal(which(is.na(z$results$estimate)),c(1,2,9,10))
  expect_equal(z$baseline,.12)
  expect_equal(z$critical_value,l2_multiplier_band(z$fits[-c(1,5)],B=10)$critical_value)
  expect_error(l2_tipping_band(z),"failed grid")
  expect_warning(tip <- l2_tipping_band(z,B=10,nonfinite="omit"),"Omitted")
  expect_true(nrow(tip$frontier)>0)
  expect_error(run(on_error="stop"),"Grid point 1")
})

test_that("lowest CV error wins across stages with invalid members excluded", {
  f <- list(coef=rep(0,5),cvRisk=c(.01,.2,.3,.5,.6),libraryNames=letters[1:5],
      errorsInCVLibrary=c(TRUE,rep(FALSE,4)),errorsInLibrary=c(FALSE,TRUE,FALSE,FALSE,FALSE),
      library.predict=matrix(rep(c(1,2,Inf,4,5),each=3),3,5),SL.predict=numeric(3))
  local_mocked_bindings(l2_superlearner_fit=function(...) f,.package="jointbounds")
  sink <- l2_predictor_sink()
  expect_warning(p <- l2_learner_predict(1:10,data.frame(x=1:10),data.frame(x=1:3),
    "gaussian","SuperLearner",letters[1:5],diagnostic_sink=sink),"Used d")
  expect_equal(p,rep(4,3))
  expect_equal(l2_learner_table(sink)$selected_cv_risk,.5)
})
