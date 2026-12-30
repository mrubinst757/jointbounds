# General empirical saddle point for the net sieve. Use normalized changes
# u=(M-1)/delta_M, v=(L-M)/delta_K. A zero radius removes a variable.
l2_pd_arm <- function(r, B, dm, dk, sigma, cfg, mass_balance, control=list()) {
  if (!requireNamespace("ECOSolveR", quietly=TRUE) ||
      !requireNamespace("Matrix", quietly=TRUE))
    stop("Install ECOSolveR and Matrix for solver='primal_dual'")
  use <- which(r$obs)
  n <- length(use)
  if (!n) stop("No respondents")
  if (length(setdiff(names(control),"maxit"))) stop("Only control$maxit applies to the primal-dual solver")
  y <- r$y[use]
  q <- r$q[use]
  rho <- r$rho[use]
  w <- r$w[use]/length(r$w)
  if (mass_balance) w <- w/sum(w)
  B <- B[use,,drop=FALSE]
  qrB <- qr(B)
  cols <- qrB$pivot[seq_len(qrB$rank)]
  X <- B[,cols,drop=FALSE]
  mass <- l2_mass_direction(X,q,mass_balance,dk>0)
  scale <- max(dm,dk)
  unit <- max(abs(y))
  if (unit>0) unit <- unit*sqrt(mean((y/unit)^2)) else unit <- 1
  # Scale the objective and moment equalities by n so per-row derivatives
  # stay comparable as the respondent sample grows.
  s <- scale*unit/n
  M <- dm>0
  K <- dk>0
  N <- n*(M+2*K)
  id <- seq_len(n)
  u <- if (M) id else integer()
  v <- if (K) id+M*n else integer()
  aux <- v+n
  cvec <- numeric(N)
  if (M) cvec[u] <- -sigma*w*y*dm/s
  if (K) cvec[v] <- -sigma*w*y*q*dk/s

  # Balance u and v separately. The remaining mass equation uses q
  # residualized against the balance basis for numerical conditioning.
  p <- ncol(X)
  J <- seq_len(p)
  block <- function(j,offset) {
    if (length(j)) list(i=rep(J+offset,n),j=rep(j,each=p),x=as.vector(t(X*(n*w))))
  }
  eq <- list(block(u,0),block(v,M*p))
  ne <- p*(M+K)+mass$active
  if (mass$active) eq[[3L]] <- list(i=rep(ne,n),j=v,x=n*w*mass$z)
  sparse <- function(parts,nr) {
    take <- function(k) unlist(lapply(parts,"[[",k),use.names=FALSE)
    Matrix::sparseMatrix(i=take("i"),j=take("j"),x=take("x"),dims=c(nr,N))
  }
  A <- sparse(eq,ne)
  # h-Gx is nonnegative for the first rows. Then ||sqrt(w) u||<=1,
  # and ||(2v_i,t_i-M_i)||<=t_i+M_i together with sum(w*t)<=1.
  G <- list()
  add <- function(i,j,x) {
    G[[length(G)+1L]] <<- list(i=rep_len(i,length(j)),j=j,x=rep_len(x,length(j)))
  }
  h <- numeric()
  if (M) {
    add(id,u,-1)
    h <- (1-rho)/dm
  }
  if (K) {
    if (M) add(M*n+id,u,-dm/scale)
    add(M*n+id,v,-dk/scale)
    h <- c(h,rep(1/scale,n),n)
    add(length(h),aux,n*w)
  }
  nl <- length(h)
  cones <- integer()
  if (M) {
    cones <- n+1L
    add(nl+1L+id,u,-sqrt(w))
    h <- c(h,1,numeric(n))
  }
  if (K) {
    k <- length(h)+3L*id-2L
    add(k,aux,-1)
    add(k+1L,v,-2)
    add(k+2L,aux,-1)
    if (M) {
      add(k,u,-dm)
      add(k+2L,u,dm)
    }
    h <- c(h,rep(c(1,0,-1),n))
    cones <- c(cones,rep(3L,n))
  }
  G <- sparse(G,length(h))
  fit <- ECOSolveR::ECOS_csolve(cvec,G,h,list(l=nl,q=cones,e=0L),A,numeric(ne),
    control=ECOSolveR::ecos.control(maxit=if(is.null(control$maxit)) 200L else as.integer(control$maxit),abstol=n*1e-9,reltol=1e-9,feastol=1e-9))
  if (!fit$retcodes["exitFlag"] %in% c(0,10) ||
      !all(is.finite(c(fit$x,fit$y,fit$z))) ||
      max(abs(c(fit$summary[c("pres","dres")],fit$summary["gap"]/n)))>1e-6)
    stop("Primal-dual accuracy checks failed: ",fit$infostring," ",paste(signif(fit$summary,4),collapse=" "))
  m <- if (M) 1+dm*fit$x[u] else rep(1,n)
  l <- if (K) m+dk*fit$x[v] else m
  if (max(rho-m,-l)>1e-6 || any(m<=0)) stop("Infeasible pointwise solution")
  m <- pmax(m,rho)
  l <- if (K) pmax(l,0) else m
  spend <- c(sum(w*(m-1)^2),sum(w*(l-m)^2/m))
  budget <- c(dm^2,dk^2)
  # Price of the M norm cap is twice the price of its squared cap
  # at unit norm. The K cap is already a squared-budget constraint.
  raw <- c(if (M) fit$z[nl+1L]/2 else 0,if (K) n*fit$z[nl] else 0)
  raw <- pmax(raw,0)
  slack <- budget-spend
  free <- budget>0 & slack>1e-5*budget & raw/n<1e-6
  price <- raw*s/ifelse(budget>0,budget,1)
  price[free] <- 0
  if (any(budget>0 & !free & price<=0)) stop("Unresolved binding budget price")
  gm <- gl <- numeric(ncol(B))
  xi <- if (mass$active) (s*n)*fit$y[ne]/(mass$scale*dk) else 0
  if (K) gl[cols] <- -(s*n)*fit$y[J+M*p]/dk+xi*mass$projection
  if (M) gm[cols] <- -(s*n)*fit$y[J]/dm-gl[cols]
  par <- c(if (M) log(price[1]) else Inf,if (K) log(price[2]) else Inf,gm,gl,xi)

  # Outside the fit sample, recover each uniquely determined coordinate
  # by stationarity. For a flat coordinate learn its excess over the floor
  # on the training contact set. Never divide by a zero budget price.
  tol <- max(1e-6,10*max(abs(c(fit$summary[c("pres","dres")],fit$summary["gap"]/n))))
  state <- list(free=free,unit=unit,tol=tol,price=price)
  if (any(free)) {
    z <- l2_pd_terms(y,q,B,par,sigma,price,M,K)
    train <- function(gradient,excess) {
      ok <- abs(gradient)<=unit*tol
      if (!any(ok)) stop("No training contact for a slack budget")
      beta <- stats::lm.wfit(B[ok,,drop=FALSE],excess[ok],w[ok])$coefficients
      beta[is.na(beta)] <- 0
      beta
    }
    if (free[1]) state$M <- train(z$d,m-rho)
    if (free[2]) state$L <- train(z$c,l)
  }
  attr(par,"saddle") <- state
  primal <- sigma*sum(w*y*(m+q*(l-m)))
  value <- sigma*sum(w*y)+s*unname(-fit$summary["dcost"])
  normM <- colSums(B*(w*(m-1)))
  normL <- colSums(B*(w*(l-1)))
  err <- sum(w*q*(l-m))
  # Check linear independence of the gradients after removing fixed
  # coordinates and rows held at pointwise lower bounds. A shadow price
  # at a kink can be positive and nonunique, even with zero duality gap.
  fm <- M & (m-rho>tol)
  fl <- K & (l>tol)
  nc <- sum(fm)+sum(fl)
  blockB <- function(sel,ntop,nbottom)
    rbind(matrix(0,ntop,p),X[sel,,drop=FALSE],matrix(0,nbottom,p))
  D <- matrix(numeric(),nc,0L)
  if (M) D <- cbind(D,blockB(fm,0,sum(fl)))
  if (K) D <- cbind(D,blockB(fl,sum(fm),0))
  if (mass$active) D <- cbind(D,c(-mass$z[fm],mass$z[fl]))
  if (M && !free[1]) D <- cbind(D,c(m[fm]-1,numeric(sum(fl))))
  if (K && !free[2]) D <- cbind(D,c(1-(l[fm]/m[fm])^2,2*(l[fl]/m[fl]-1)))
  singular <- nc<ncol(D) || qr(D,tol=1e-6)$rank<ncol(D)
  ans <- list(value=value,primal_value=primal,primal_dual_gap=value-primal,
    message=fit$infostring,convergence=0L,coefficients=par,solver="primal_dual",
    lambda_R=price[1],lambda_A=price[2],divergence_R=spend[1],divergence_A=spend[2],
    normalization_M=normM,normalization_L=normL,
    maximum_normalization_error=max(abs(c(normM,normL,if(mass_balance) err))),
    maximum_budget_violation=max(0,-slack),mass_error=err,mass_multiplier=xi,
    mass_balance=mass_balance,mass_active=mass$active,mass_residual_scale=mass$scale,
    fixed_missingness_tilt=!M,no_confounding=!K,
    boundary_M_fraction=if (M) sum(w*(m<=rho+cfg$boundary_tol))/sum(w) else 0,
    boundary_K_fraction=if (K) sum(w*(l<=cfg$boundary_tol))/sum(w) else 0,
    slack_fit=free,complementarity=abs(price*slack),
    near_transition=singular || any(budget>0 & !free & raw/n<=tol))
  l2_finish_dual(ans,"net",sigma,dm,dk,cfg)
}

l2_pd_terms <- function(y,q,B,par,sigma,price,M,K) {
  j <- seq_len(ncol(B))
  xi <- as.numeric(par[length(par)])
  alpha <- drop(B%*%par[2+j])+xi*q
  beta <- drop(B%*%par[2+length(j)+j])-xi*q
  c <- sigma*y*q+beta
  k <- if (!K) rep(1,length(y)) else if (price[2]>0)
    pmax(0,1+c/(2*price[2])) else rep(0,length(y))
  d <- if (!K) sigma*y+alpha else sigma*y*(1-q)+alpha+price[2]*(k^2-1)
  list(c=c,d=d,k=k,alpha=alpha,beta=beta,xi=xi)
}

l2_pd_evaluate <- function(y,A,C,a,nuisance,B,par,sigma) {
  state <- attr(par,"saddle")
  M <- par[1]!=Inf
  K <- par[2]!=Inf
  free <- state$free
  price <- state$price
  obs <- A==a & C==0
  yy <- y
  yy[!obs] <- 0
  e <- nuisance[[paste0("e",a)]]
  rho <- nuisance[[paste0("rho",a)]]
  z <- l2_pd_terms(yy,1-e,B,par,sigma,price,M,K)
  tol <- state$unit*state$tol
  m <- if (!M) rep(1,length(y)) else if (free[1])
    rho+(abs(z$d)<=tol)*pmax(0,drop(B%*%state$M)) else
    pmax(rho,1+z$d/(2*price[1]))
  l <- if (free[2]) (abs(z$c)<=tol)*pmax(0,drop(B%*%state$L)) else m*z$k
  # Project the floor price onto the complementary face, also on new rows.
  nu <- if (M) (m==rho)*pmax(0,2*price[1]*(m-1)-z$d) else rep(0,length(m))
  H <- sigma*yy*(e*m+(1-e)*l)+z$alpha*(m-1)+z$beta*(l-1)-
    price[1]*(m-1)^2-price[2]*(l-m)^2/m
  de <- (sigma*yy-z$xi)*(m-l)
  H[!obs] <- de[!obs] <- nu[!obs] <- NA_real_
  violation <- (free[1] & z$d>tol) | (free[2] & z$c>tol)
  sensitive <- (free[1] & abs(z$d)<=tol & abs((sigma*yy-z$xi)*(1-z$k))>tol) |
    (free[2] & abs(z$c)<=tol & abs(sigma*yy-z$xi)>tol)
  list(H=H,d_e=de,d_rho=-nu,M=m,L=l,eta=nu,active=m==rho,obs=obs,
       violation=any(violation[obs]),sensitive=any(sensitive[obs]))
}
