
test_that("one nonzero floor derivative keeps a requested learner", {
  skip_if_not_installed("SuperLearner")
  old <- options(jointbounds.zero_ensemble=NULL)
  on.exit(options(old))
  d <- data.frame(x=seq_len(100))
  sink <- l2_predictor_sink()
  run <- function(y) l2_learner_predict(y,d,d[1:5,,drop=FALSE],"gaussian",
    "SuperLearner","SL.mean","error",
    "sharp response derivative, arm 0 fold 1 endpoint upper",sink,
    stage="second_stage")
  y <- c(-100,rep(0,99))
  expect_warning(pr <- run(y),"lowest cross-validated error")
  expect_equal(pr,rep(-1,5))
  tab <- l2_learner_table(sink)
  expect_equal(tab$status,"best_cv_member")
  expect_equal(tab$y_nonzero,1)
  expect_equal(run(numeric(100)),rep(0,5))
  options(jointbounds.zero_ensemble="error")
  expect_error(suppressWarnings(run(y)),"1 of 100")
})
