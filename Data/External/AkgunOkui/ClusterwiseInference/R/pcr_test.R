# PCR selective‐inference testing
# PCR Wald statistic (same form as TSK)
#' Compute PCR Wald statistic analogous to Two‐Step Kmeans
#'
#' @param R      r x (G*K) contrast matrix
#' @param rvec   r x 1 null hypothesis vector
#' @param alpha_hat (G*K) x 1 estimated group centers from PCR
#' @param Sigma_hat (G*K)x(G*K) known conditional variance
#' @param N      number of units
#' @param Tobs   number of time periods
#' @return numeric Wald statistic H_PCR
#' @export
compute_pcr_statistic <- function(R, rvec, alpha_hat, Sigma_hat, ridge = 1e-10) {
  R <- as.matrix(R); rvec <- as.numeric(rvec); alpha_hat <- as.numeric(alpha_hat)
  d <- as.numeric(R %*% alpha_hat - rvec)
  S_R <- cw_ridge(R %*% Sigma_hat %*% t(R), ridge)
  as.numeric(t(d) %*% cw_solve(S_R, d, ridge = ridge))
}

perform_pcr_test <- function(Y, X, G, R, rvec, max_iter = 100, nstart = 10,
                             variance_method = c("cluster", "independent", "full", "dk", "dk_full", "dk_old", "ols"),
                             init = "random",
                             L_time = NULL,
                             bandwidth = NULL,
                             residual_source = c("unit", "group"),
                             ridge = 1e-10,
                             decomposition = c("general", "homoskedastic")) {
  # GENERAL-COVARIANCE CHANGE: decomposition = "general" (default) builds the
  # perturbation direction and nuisance in the metric of Lambda_hat = Var(S),
  # the covariance implied by variance_method (Theorem 1' of the memo).
  # "homoskedastic" reproduces the original construction. For
  # variance_method = "dk_old" no Lambda_hat is available and the original
  # construction is used.
  variance_method <- match.arg(variance_method)
  residual_source <- match.arg(residual_source)
  decomposition <- match.arg(decomposition)
  Lambda_hat <- NULL
  pcr_out <- panel_clusterwise_regression(Y, X, G, max_iter, nstart, init = init, ridge = ridge)
  gamma <- pcr_out$assignments
  alpha_mat <- pcr_out$alphas
  alpha_hat <- cw_stack_alpha(alpha_mat)
  variance_details <- NULL
  if (variance_method %in% c("cluster", "independent", "full", "dk", "dk_full")) {
    dep <- cw_variance_method_to_dependence(variance_method)
    variance_details <- estimate_group_variance_pcr_dk(
      Y = Y, X = X, assignments = gamma, alphas = alpha_mat, R = R,
      L_time = L_time, bandwidth = bandwidth,
      dependence = dep,
      residual_source = residual_source,
      ridge = ridge
    )
    Sigma_hat <- variance_details$Sigma_hat
    Lambda_hat <- variance_details$Lambda_hat
  } else if (variance_method == "dk_old") {
    Sigma_hat <- estimate_group_variance_pcr(Y, X, gamma, alpha_mat,
                                             L_time = if (!is.null(bandwidth)) bandwidth else L_time,
                                             ridge = ridge)
  } else {
    Sigma_hat <- estimate_group_variance_ols(Y, X, gamma, alphas = alpha_mat,
                                             method = "PCR", ridge = ridge)
    Lambda_hat <- cw_pcr_ols_Lambda(Y, X, gamma, alpha_mat)
  }
  if (decomposition == "homoskedastic") Lambda_hat <- NULL
  pd <- compute_phi_decomposition_pcr(R, rvec, Sigma_hat, Y, X, gamma, ridge = ridge,
                                      Lambda_hat = Lambda_hat)
  phi_intervals <- compute_truncation_set_pcr(pd$v, pd$w, history = pcr_out$history,
                                              X = X, G = G, ridge = ridge)
  H_obs <- pd$statistic
  pval <- cw_selective_chisq_pvalue(H_obs, nrow(as.matrix(R)), phi_intervals)
  list(statistic = H_obs,
       truncation_phi = phi_intervals,
       truncation = cw_phi_to_stat_intervals(phi_intervals),
       p.value = pval,
       alpha_hat = alpha_hat,
       alpha_mat = alpha_mat,
       Sigma_hat = Sigma_hat,
       Sigma_R_hat = if (!is.null(variance_details)) variance_details$Sigma_R_hat else NULL,
       variance_details = variance_details,
       variance_method = variance_method,
       decomposition_metric = pd$metric,
       assignments = gamma,
       pcr_out = pcr_out,
       decomposition = pd)
}
