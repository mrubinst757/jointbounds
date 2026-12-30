# Fixed finite support. A removed budget leaves its tilt free. A zero
# radius instead imposes m=1 or l=m exactly.
l2_cell_law <- function(data, Y, A, C, X, support, basis, a) {
  n <- nrow(data)
  if (!is.numeric(support) || !length(support) || anyDuplicated(support) ||
      any(!is.finite(support))) stop("Specify distinct finite outcome_support values")
  if (!n || !all(c(Y,A,C,X) %in% names(data))) stop("Check data and column names")
  if (anyNA(data[c(A,C,X)]) || !all(data[[A]] %in% 0:1) ||
      !all(data[[C]] %in% 0:1) || !is.numeric(data[[Y]]))
    stop("Need binary A and C, complete X and numeric Y")
  ix <- if (length(X)) as.integer(do.call(interaction,
    c(unname(as.list(data[X])), list(drop=TRUE)))) else rep(1L,n)
  nx <- max(ix)
  ia <- as.numeric(data[[A]] == a)
  R <- as.numeric(data[[C]] == 0)
  obs <- which(ia * R == 1)
  iy <- match(data[[Y]][obs], support)
  if (anyNA(iy)) stop("Respondent outcome outside outcome_support")
  count <- tabulate(ix, nx)
  na <- tabulate(ix[ia == 1], nx)
  nr <- tabulate(ix[obs], nx)
  k <- length(support)
  if (any(nr < k | nr == na))
    stop("Need respondents and nonrespondents in each arm and X cell")
  cell <- (ix[obs]-1L)*k + iy
  freq <- tabulate(cell,nx*k)
  if (any(!freq)) stop("Every outcome_support value must occur in each arm and X cell")
  Z <- stats::model.matrix(l2_basis_formula(X,basis),
    data[match(seq_len(nx),ix),,drop=FALSE])
  if (nrow(Z)!=nx || any(!is.finite(Z))) stop("Invalid basis")
  qrZ <- qr(Z)
  Z <- Z[,qrZ$pivot[seq_len(qrZ$rank)],drop=FALSE]
  g <- rep(seq_len(nx),each=k)
  px <- count/n
  py <- freq/nr[g]
  list(g=g, y=rep(support,nx), w=px[g]*py, Z=Z, px=px, py=py,
       e=na/count, rho=nr/na, ix=ix, ia=ia, R=R, obs=obs, cell=cell)
}

# Minimize minus the signed endpoint. The first linear inequalities
# give the floor prices and the next budget rows give the shadow prices.
l2_cell_solve <- function(d, sigma, b) {
  g <- d$g
  w <- d$w
  n <- length(w)
  e <- d$e[g]
  q <- 1-e
  rho <- d$rho[g]
  active <- which(is.finite(b) & b>0)
  if (n>500L) stop("Dense reduced solver is intended for small support (at most 500 cells per arm)")
  I <- diag(n*(2L+length(active)))
  M <- I[seq_len(n),,drop=FALSE]
  L <- I[n+seq_len(n),,drop=FALSE]
  B <- d$Z[g,,drop=FALSE]
  mass <- b[2]>0 && ncol(d$Z)<nrow(d$Z)
  if (mass && qr(cbind(d$Z,1-d$e))$rank == ncol(d$Z))
    stop("Mass restriction changes rank locally. Use a saturated basis")
  AM <- if (b[1]==0) M else crossprod(B,w*M)
  AL <- if (b[2]==0) L-M else crossprod(B,w*L)
  A <- rbind(AM,AL,if (mass) colSums(w*q*(L-M)))
  rhs <- rowSums(A[,seq_len(2*n),drop=FALSE])
  G <- rbind(-M,-L)
  h <- c(-rho,rep(0,n))
  cones <- list()
  for (j in seq_along(active)) {
    Tj <- I[(1+j)*n+seq_len(n),,drop=FALSE]
    G <- rbind(G,colSums(w*Tj))
    h <- c(h,b[active[j]])
    # Columns encode h - Gx in the cone (t+v, 2u, t-v), so tv >= u^2.
    for (i in seq_len(n)) {
      t <- c(0,Tj[i,])
      v <- if (active[j]==1) c(1,0*M[i,]) else c(0,M[i,])
      u <- if (active[j]==1) c(-1,M[i,]) else c(0,L[i,]-M[i,])
      cones[[length(cones)+1L]] <- rbind(t+v,2*u,t-v)
    }
  }
  dims <- list(l=as.integer(length(h)),q=NULL,e=0L)
  if (length(cones)) {
    D <- do.call(rbind,cones)
    G <- rbind(G,-D[,-1,drop=FALSE])
    h <- c(h,D[,1])
    dims$q <- rep(3L,length(cones))
  }
  obj <- -sigma*colSums(w*d$y*(e*M+q*L))
  fit <- ECOSolveR::ECOS_csolve(obj,G,h,dims,A,rhs,
    control=ECOSolveR::ecos.control(maxit=200L,abstol=1e-10,
      reltol=1e-10,feastol=1e-10))
  if (!fit$retcodes["exitFlag"] %in% c(0,10) ||
      max(abs(fit$summary[c("pres","dres","gap")]))>1e-7)
    stop("Reduced solver did not converge accurately: ",fit$infostring)
  m <- drop(M%*%fit$x)
  l <- drop(L%*%fit$x)
  cost <- c(sum(w*(m-1)^2),sum(w*(l-m)^2/m))
  if (max(abs(A%*%fit$x-rhs),rho-m,-l,cost-b)>1e-7)
    stop("Infeasible numerical solution")
  lambda <- numeric(2)
  lambda[active] <- fit$z[2*n+seq_along(active)]
  # ECOS prices multiply b-Ax. Equality rows for zero radii do
  # not depend on the cell law and contribute no score.
  H <- sigma*d$y*(e*m+q*l)-lambda[1]*(m-1)^2-lambda[2]*(l-m)^2/m
  if (b[1]>0) H <- H-drop(B%*%fit$y[seq_len(nrow(AM))])*(m-1)
  if (b[2]>0) H <- H-drop(B%*%fit$y[nrow(AM)+seq_len(nrow(AL))])*(l-1)
  xi <- if (mass) fit$y[nrow(A)] else 0
  H <- H-xi*q*(l-m)
  avg <- function(z) drop(rowsum(d$py*z,g))
  hbar <- avg(H)
  de <- avg((sigma*d$y-xi)*(m-l))
  dr <- -avg(fit$z[seq_len(n)]/w)
  x <- d$ix
  score <- hbar[x]-sum(d$px*hbar)+de[x]*(d$ia-d$e[x])+
    dr[x]*d$ia/d$e[x]*(d$R-d$rho[x])
  o <- d$obs
  score[o] <- score[o]+(H[d$cell]-hbar[x[o]])/(d$e[x[o]]*d$rho[x[o]])
  list(value=-sum(obj*fit$x),score=unname(score),cost=cost,lambda=lambda)
}

l2_cell_select <- function(d, a, sigma, b, margin, cache, id) {
  if (any(!is.finite(b) | b<0)) stop("Invalid squared radii")
  candidates <- list(c(TRUE,TRUE),c(TRUE,FALSE),c(FALSE,TRUE),c(FALSE,FALSE))
  for (omit in candidates) {
    if (any(omit & b==0)) next
    r <- replace(b,omit,Inf)
    key <- paste(c(a,sigma,sprintf("%.17g",r)),collapse="/")
    if (is.null(cache[[key]])) {
      fit <- l2_cell_solve(d,sigma,r)
      cache[[key]] <- fit
    }
    fit <- cache[[key]]
    slack <- b-fit$cost
    if (any(slack[omit] < -margin)) next
    if (any(slack[omit] <= margin))
      stop("Budget transition within reduced_margin. No regular CI certified for arm ",
           a,", sign ",sigma)
    keep <- !omit & b>0
    if (any(fit$lambda[keep] <= 1e-7 | abs(slack[keep])>1e-6))
      stop("Unresolved retained budget in arm ",a,", sign ",sigma,
           ". A regular reduced optimum is required")
    if (is.null(fit$source)) {
      fit$source <- id
      cache[[key]] <- fit
    }
    fit$diagnostics <- data.frame(grid_id=id,arm=a,sign=sigma,
      dropped_M=omit[1],dropped_K=omit[2],slack_M=slack[1],slack_K=slack[2],
      lambda_M=fit$lambda[1],lambda_K=fit$lambda[2],source_grid_id=fit$source)
    return(fit)
  }
}

l2_cell_band <- function(data,Y,A,C,X,grid,support,margin,basis,B,
                         conf_level,multiplier,seed,keep_fits,on_error) {
  if (!requireNamespace("ECOSolveR",quietly=TRUE)) stop("Install ECOSolveR for reduced inference")
  if (!is.numeric(margin) || length(margin)!=1 || !is.finite(margin) || margin<=1e-7)
    stop("reduced_margin must exceed solver tolerance (1e-7) in squared-radius units")
  if (any(!grepl("^delta_(M|R|A|K)(_0|_1)?$",names(grid))) ||
      !all(vapply(grid,is.numeric,logical(1))))
    stop("Supply numeric radius columns only")
  for (nm in c("delta_M","delta_R","delta_K","delta_A")) {
    pair <- paste0(nm,c("_0","_1")) %in% names(grid)
    if (any(pair) && (!all(pair) || nm %in% names(grid))) stop("Invalid arm-specific grid")
  }
  law <- lapply(0:1,function(a) l2_cell_law(data,Y,A,C,X,support,basis,a))
  cache <- new.env(parent=emptyenv())
  mu <- vapply(law,function(d) sum(d$w*d$y),numeric(1))
  fits <- lapply(seq_len(nrow(grid)),function(i) tryCatch({
    row <- grid[i,,drop=FALSE]
    M <- l2_grid_pair(row,"delta_M",l2_grid_pair(row,"delta_R",c(0,0)))
    K <- l2_grid_pair(row,"delta_K",l2_grid_pair(row,"delta_A",c(0,0)))
    if (any(c(M,K)<0)) stop("Negative radius")
    solve_arm <- function(a,s) l2_cell_select(law[[a+1]],a,s,
      c(M[a+1],K[a+1])^2,margin,cache,i)
    lo1 <- solve_arm(1,-1)
    hi0 <- solve_arm(0,1)
    hi1 <- solve_arm(1,1)
    lo0 <- solve_arm(0,-1)
    ate <- data.frame(estimator="eif",endpoint=c("lower","upper"),
      estimate=c(-lo1$value-hi0$value,hi1$value+lo0$value))
    list(ate=ate,scores=list(eif_lower=-lo1$score-hi0$score,
         eif_upper=hi1$score+lo0$score),baseline=diff(mu),
         reduction=rbind(lo1$diagnostics,hi0$diagnostics,hi1$diagnostics,lo0$diagnostics))
  },error=function(e) l2_grid_failure(e,i,grid,"sharp",on_error)))
  names(fits) <- paste0("grid_",seq_along(fits))
  combined <- l2_grid_combine(fits,grid,"eif",B,conf_level,multiplier,seed)
  out <- combined$out
  fits <- combined$fits
  out$grid <- grid
  out$baseline <- diff(mu)
  out$reduction <- do.call(rbind,lapply(fits,"[[","reduction"))
  for (k in c("results","outward","inward"))
    out[[k]] <- cbind(grid[out[[k]]$grid_id,,drop=FALSE],out[[k]])
  out$bound_method <- "sharp"
  out$model <- "net"
  out$reduced_margin <- margin
  if (keep_fits) out$fits <- fits
  class(out) <- c("jointbounds_l2_sensitivity_band",class(out))
  out
}
