# Algebraic checks of the general-covariance decomposition (no simulation).
# Run from the project root: Rscript Data/External/AkgunOkui/ClusterwiseInference/check_general_covariance.R
ao_dir <- file.path("Data", "External", "AkgunOkui", "ClusterwiseInference", "R")
suppressMessages(library(intervals))
for (f in file.path(ao_dir, c("utils.R","trunc_dist.R","variance.R","tsk_clustering.R","pcr_clustering.R","gfe_clustering.R","decomposition.R","tsk_test.R","pcr_test.R","gfe_test.R","wald_test.R","confidence_sets.R"))) sys.source(f, envir=.GlobalEnv)
set.seed(3); N <- 24; Tobs <- 40; K <- 2; G <- 2
X <- array(rnorm(N*Tobs*K), c(N,Tobs,K)); grp <- rep(1:2, each=N/2)
Y <- matrix(0,N,Tobs); for(i in 1:N) Y[i,] <- X[i,,] %*% c(1, if (grp[i]==1) 0.5 else 0.5) + rnorm(Tobs)*(1+i/N)
R <- matrix(c(-1,0,1,0, 0,-1,0,1), 2, byrow=TRUE); rv <- c(0,0)
# 1. homoskedastic equivalence
fit <- panel_clusterwise_regression(Y, X, G, 100, 5); gam <- fit$assignments
Xb <- cw_build_X_big(X, gam); y <- cw_vecY(Y); XtX <- crossprod(Xb)
s2 <- 1.7; Sig <- s2 * solve(XtX)
Lam <- matrix(0,N*K,N*K); for(i in 1:N){ii<-cw_block_index(i,K); Lam[ii,ii] <- s2*crossprod(cw_Xi(X,i))}
o <- compute_phi_decomposition_pcr(R, rv, Sig, Y, X, gam)
g <- compute_phi_decomposition_pcr(R, rv, Sig, Y, X, gam, Lambda_hat = Lam)
cat("homoskedastic: max|v_old-v_new| =", max(abs(o$v-g$v)), " max|w| diff =", max(abs(o$w-g$w)), " stat diff =", o$statistic-g$statistic, "\n")
# 2. robust Lambda (cluster dependence)
for (dep in c("independent","cluster","full")) {
  vd <- estimate_group_variance_pcr_dk(Y, X, gam, fit$alphas, R = R, dependence = dep, bandwidth = 3)
  g2 <- compute_phi_decomposition_pcr(R, rv, vd$Sigma_hat, Y, X, gam, Lambda_hat = vd$Lambda_hat)
  o2 <- compute_phi_decomposition_pcr(R, rv, vd$Sigma_hat, Y, X, gam)
  H <- cw_make_D_big(gam, G, K); C <- R %*% solve(XtX, t(H)); L <- vd$Lambda_hat
  covres <- C %*% L - C %*% L %*% t(C) %*% solve(C %*% L %*% t(C)) %*% C %*% L
  # lift check: X_i' v_y,i = v_S,i
  lift <- max(sapply(1:N, function(i) max(abs(crossprod(cw_Xi(X,i), g2$v[cw_block_index(i,Tobs)]) - g2$v_S[cw_block_index(i,K)]))))
  recon <- max(abs(g2$w + sqrt(g2$statistic)*g2$v - y))
  cat(dep, ": Omega discrepancy", signif(g2$Omega_discrepancy,3), "| stat new/old", signif(g2$statistic,6), signif(o2$statistic,6),
      "| max|Cov(eta,U)|", signif(max(abs(covres)),3), "| lift", signif(lift,3), "| y recon", signif(recon,3),
      "| max|v_new - v_old|", signif(max(abs(g2$v-o2$v)),3), "\n")
}
# 3. full tests
for (dm in c("general","homoskedastic")) {
  set.seed(9); t1 <- perform_pcr_test(Y, X, G, R, rv, nstart = 5, variance_method = "cluster", bandwidth = 3, decomposition = dm)
  cat("PCR", dm, ": stat", signif(t1$statistic,6), " p", signif(t1$p.value,5), " metric", t1$decomposition_metric, "\n")
}
set.seed(9); t3 <- perform_pcr_test(Y, X, G, R, rv, nstart = 5, variance_method = "ols"); cat("PCR ols general p", signif(t3$p.value,5), "disc", signif(t3$decomposition$Omega_discrepancy,3), "\n")
# 4. TSK
for (dm in c("general","homoskedastic")) {
  set.seed(9); t2 <- perform_tsk_test(Y, X, G, R, rv, nstart = 5, variance_method = "independent", decomposition = dm)
  cat("TSK", dm, ": stat", signif(t2$statistic,6), " p", signif(t2$p.value,5), " disc", if (!is.null(t2$decomposition$Omega_discrepancy)) signif(t2$decomposition$Omega_discrepancy,3) else NA, "\n")
}
# TSK homoskedastic equivalence: Upsilon = s2 * I (x) Sigma_metric^{-1}
bh <- ols_est(Y,X); Sm <- Reduce("+", lapply(1:N, function(i) crossprod(cw_Xi(X,i))))/N
km <- kmeans_est(bh, G, 100, 5); Db <- cw_make_D_big(km$assignments, G, K)
Ups <- kronecker(diag(N), s2*solve(Sm)); Am <- solve(crossprod(Db), t(Db)); SigT <- Am %*% Ups %*% t(Am)
a <- compute_phi_decomposition_tsk(R, rv, SigT, as.numeric(t(bh)), N=N, D_big=Db, assignments=km$assignments, Sigma_metric=Sm)
b <- compute_phi_decomposition_tsk(R, rv, SigT, as.numeric(t(bh)), N=N, D_big=Db, assignments=km$assignments, Sigma_metric=Sm, Upsilon_hat=Ups)
cat("TSK homoskedastic: max|v diff|", max(abs(a$v-b$v)), " max|w diff|", max(abs(a$w-b$w)), "\n")
cat("\n--- GFE ---\n")
set.seed(5); N <- 12; Tobs <- 15; K <- 1; G <- 2
X <- array(rnorm(N*Tobs*K), c(N,Tobs,K)); grp <- rep(1:2, each=N/2)
eta0 <- rbind(rnorm(Tobs), rnorm(Tobs))
Y <- matrix(0,N,Tobs); for(i in 1:N) Y[i,] <- X[i,,1]*0.8 + eta0[grp[i],] + as.numeric(arima.sim(list(ar=0.4), Tobs))*(1+i/N)
R <- matrix(c(-1,1),1); rv <- 0
fit <- panel_clusterwise_regression_gfe(Y, X, G, 50, 3); gam <- fit$assignments
# (1) ols: general == original
for (dm in c("homoskedastic","general")) { set.seed(1); t <- perform_gfe_test(Y, X, G, R, rv, nstart=3, variance_method="ols", decomposition=dm); assign(paste0("o_",dm), t) }
cat("ols: max|v diff|", max(abs(o_general$decomposition$v - o_homoskedastic$decomposition$v)), " stat diff", o_general$statistic - o_homoskedastic$statistic,
    " p", o_homoskedastic$p.value, o_general$p.value, "\n")
# (2) Lambda_times against an explicit Lambda
for (dep in c("independent","cluster","full")) {
  ec <- estimate_error_covariance_gfe(Y, X, gam, fit$alphas, fit$etas, bandwidth = 3, dependence = dep)
  NT <- N*Tobs; Lam <- cw_gfe_Lambda_times(ec, diag(NT))
  E <- ec$residuals; Lex <- matrix(0, NT, NT); L <- ec$L_time
  same <- switch(dep, independent = outer(1:N,1:N,"=="), cluster = outer(gam,gam,"=="), full = matrix(TRUE,N,N))
  for (i in 1:N) for (j in 1:N) if (same[i,j]) for (t in 1:Tobs) for (s in 1:Tobs) { l <- t - s; if (abs(l) <= L) {
    g <- if (l >= 0) sum(E[i,(l+1):Tobs]*E[j,1:(Tobs-l)])/Tobs else sum(E[j,(-l+1):Tobs]*E[i,1:(Tobs+l)])/Tobs
    Lex[(i-1)*Tobs+t,(j-1)*Tobs+s] <- (1-abs(l)/(L+1))*g }}
  Z <- matrix(0, NT, G*K+G*Tobs); for (i in 1:N){rr<-cw_block_index(i,Tobs); Z[rr,cw_group_cols(gam[i],K)]<-cw_Xi(X,i); for(tt in 1:Tobs) Z[rr[tt],G*K+(gam[i]-1)*Tobs+tt]<-1}
  C <- cbind(R, matrix(0,1,G*Tobs)) %*% solve(crossprod(Z), t(Z))
  cv <- C %*% Lex - C %*% Lex %*% t(C) %*% solve(C %*% Lex %*% t(C)) %*% C %*% Lex
  set.seed(1); tg <- perform_gfe_test(Y, X, G, R, rv, nstart=3, variance_method=dep, bandwidth=3)
  pd <- tg$decomposition
  cat(dep, ": |Lambda_times - explicit|", signif(max(abs(Lam-Lex)),3), " asym", signif(max(abs(Lam-t(Lam))),3),
      " min eig", signif(min(eigen((Lam+t(Lam))/2, only.values=TRUE)$values),3), " max|Cov(eta,U)|", signif(max(abs(cv)),3),
      " y recon", signif(max(abs(pd$w + sqrt(pd$statistic)*pd$v - cw_vecY(Y))),3),
      " p general", signif(tg$p.value,4), " metric", tg$decomposition_metric, "\n")
}
