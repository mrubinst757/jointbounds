cell_example <- function() {
  d <- expand.grid(A=0:1,j=1:100)
  d$C <- as.numeric(d$j>94)
  d$Y <- as.numeric(d$j<=47)
  d
}

cell_band <- function(m,k=0,d=cell_example(),...) {
  l2_sensitivity_band(d,"Y","A","C",character(),
    data.frame(delta_M=m,delta_K=k),bound_method="sharp",
    outcome_support=0:1,reduced_margin=.0001,B=30,keep_fits=TRUE,...)
}

test_that("budget slack changes the binary EIF and plateaus share scores", {
  skip_if_not_installed("ECOSolveR")
  d <- cell_example()
  z <- cell_band(c(0,.03,.07,.1))
  expect_equal(z$results$estimate[z$results$endpoint=="lower"],c(0,-.03,-.06,-.06),tolerance=1e-6)
  expect_equal(z$fits[[3]]$scores$eif_lower,
    2*ifelse(d$A==1,d$Y-.47,(1-d$C)*(1-d$Y)-.47),tolerance=1e-5)
  expect_identical(z$fits[[3]]$scores,z$fits[[4]]$scores)
  expect_true(all(z$reduction$source_grid_id[z$reduction$grid_id==4]==3))
  expect_error(cell_band(.06),"transition")
  expect_error(cell_band(.0601),"transition")
  expect_error(cell_band(.08,folds=2),"only basis")
  d$Y[1] <- 2
  expect_error(cell_band(.08,d=d),"outside")
})

test_that("both axes allow reduction independently and jointly", {
  skip_if_not_installed("ECOSolveR")
  z <- cell_band(c(.03,.2,.03,.2),c(.1,.1,2,2))
  expect_equal(z$reduction$dropped_M,rep(c(FALSE,TRUE,FALSE,TRUE),each=4))
  expect_equal(z$reduction$dropped_K,rep(c(FALSE,FALSE,TRUE,TRUE),each=4))
  expect_equal(z$results$estimate[z$results$endpoint=="upper"],
    c(.03+.1*sqrt(.515*.485),.06+.1*sqrt(.53*.47),.515,.53),tolerance=1e-6)
})

test_that("mass price and floor scores agree with cell-law perturbations", {
  skip_if_not_installed("ECOSolveR")
  d <- expand.grid(A=0:1,j=1:100,X=0:2)
  d <- d[!(d$A==1 & d$j>100-10*d$X),]
  d$C <- as.numeric(d$j>90-10*d$X)
  d$Y <- as.numeric(d$j<=35+3*d$X)
  law <- l2_cell_law(d,"Y","A","C","X",0:1,~1,1)
  for (b in list(c(.003,.009),c(Inf,.01),c(.003,Inf))) {
    solve <- function(law) l2_cell_solve(law,-1,b)
    f <- solve(law)
    eps <- .0001
    # Mix the empirical law with a point mass on one observation.
    for (i in c(1,2,200,259)) {
      val <- function(t) {
        z <- law
        x <- z$ix[i]
        px <- z$px*(1-t)
        pa <- px*z$e
        pr <- pa*z$rho
        py <- pr[z$g]*z$py
        px[x] <- px[x]+t
        pa[x] <- pa[x]+t*z$ia[i]
        pr[x] <- pr[x]+t*z$ia[i]*z$R[i]
        if (i %in% z$obs) {
          j <- z$cell[match(i,z$obs)]
          py[j] <- py[j]+t
        }
        z$px <- px
        z$e <- pa/px
        z$rho <- pr/pa
        z$py <- py/pr[z$g]
        z$w <- z$py*px[z$g]
        solve(z)$value
      }
      expect_equal(f$score[i],(val(eps)-val(-eps))/(2*eps),tolerance=2e-3)
    }
  }
})

test_that("reduced cell scores feed tipping bands", {
  skip_if_not_installed("ECOSolveR")
  d <- cell_example()
  d$Y[d$A==0 & d$j>35] <- 0
  grid <- expand.grid(delta_M=c(0,.03,.08,.12),delta_K=c(0,.1,.3))
  z <- cell_band(grid$delta_M,grid$delta_K,d)
  expect_true(nrow(l2_tipping_band(z,B=30)$frontier)>0)
})
