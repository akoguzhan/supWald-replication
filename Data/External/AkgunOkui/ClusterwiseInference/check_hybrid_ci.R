# Functional check of cw_hybrid_ci() (one simulated panel per estimator; not a simulation study).
# Run from the project root.
suppressMessages(library(intervals))
ao_dir <- "Data/External/AkgunOkui/ClusterwiseInference/R"
for (f in file.path(ao_dir, c("utils.R","trunc_dist.R","variance.R","tsk_clustering.R","pcr_clustering.R","gfe_clustering.R","decomposition.R","tsk_test.R","pcr_test.R","gfe_test.R","wald_test.R","confidence_sets.R"))) sys.source(f, envir=.GlobalEnv)
set.seed(11); N <- 30; Tobs <- 20; K <- 2; G <- 2
X <- array(rnorm(N*Tobs*K), c(N,Tobs,K)); grp <- rep(1:2, each=N/2)
Y <- matrix(0,N,Tobs); for(i in 1:N) Y[i,] <- X[i,,] %*% c(if (grp[i]==1) 0.3 else 0.5, 1) + rnorm(Tobs)
R <- matrix(c(-1,0,1,0),1)
for (est in c("PCR","TSK","GFE")) {
  set.seed(2)
  fitted <- switch(est, PCR = panel_clusterwise_regression(Y, X, G, 100, 5),
                        TSK = { b <- ols_est(Y,X); k <- kmeans_est(b, G, 100, 5); k$unit_slopes <- b; k },
                        GFE = panel_clusterwise_regression_gfe(Y, X, G, 50, 3))
  vd <- switch(est, PCR = estimate_group_variance_pcr_dk(Y, X, fitted$assignments, fitted$alphas, dependence="independent"),
                    TSK = estimate_group_variance_tsk_dk(Y, X, fitted$assignments, betas = fitted$unit_slopes, dependence="independent"),
                    GFE = NULL)
  args <- list(estimator = est, Y = Y, X = X, G = G, R = R, r0 = 0, fitted = fitted)
  if (est == "PCR") { args$Sigma_hat <- vd$Sigma_hat; args$Lambda_hat <- vd$Lambda_hat }
  if (est == "TSK") { args$Sigma_hat <- vd$Sigma_hat; args$Upsilon_hat <- vd$Upsilon_hat }
  if (est == "GFE") { ec <- estimate_error_covariance_gfe(Y, X, fitted$assignments, fitted$alphas, fitted$etas, dependence = "independent")
                      LT <- function(B) cw_gfe_Lambda_times(ec, B); args$Lambda_times <- LT
                      args$Sigma_hat <- cw_gfe_sigma_from_lambda(Y, X, fitted$assignments, LT) }
  h <- do.call(cw_hybrid_ci, args)
  s <- do.call(cw_hybrid_ci, c(args, list(method = "selective")))
  p0 <- cw_hybrid_pi(0, h$estimate, h$omega, h$line_truncation)   # recomputed from the line set
  cat(sprintf("%s: est %.3f se %.3f | p_sel(r0) %.4f, recomputed %.4f | hybrid: %s len %.3f (bound %.3f) agree %s | selective: %s len %.3f open %s%s\n",
      est, h$estimate, h$omega, h$p_value_r0, p0,
      paste(apply(round(as.matrix(h$intervals),3),1,function(z) paste0("[",z[1],",",z[2],"]")), collapse=" U "), h$length, h$length_bound, h$agrees_with_p_value,
      paste(apply(round(as.matrix(s$intervals),3),1,function(z) paste0("[",z[1],",",z[2],"]")), collapse=" U "), s$length, s$left_open, s$right_open))
}
