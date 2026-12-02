#' Perform GFE selective Wald test on slopes
perform_gfe_test <- function(Y, X, G, R, rvec, max_iter = 100, nstart = 10,
                             variance_method = c("cluster", "independent", "full", "dk", "dk_full", "dk_old", "ols"),
                             init = "random",
                             L_time = NULL,
                             bandwidth = NULL,
                             ridge = 1e-10,
                             decomposition = c("general", "homoskedastic")) {
  # GENERAL-COVARIANCE CHANGE: decomposition = "general" (default) builds the
  # perturbation direction, the nuisance and the statistic from one estimate
  # Lambda_hat of Var(y | X) (estimate_error_covariance_gfe(); for
  # variance_method = "ols", Lambda_hat = sigma2_hat I, which reproduces the
  # original test). Sigma_hat is then A_s Lambda_hat A_s', and the score-based
  # estimate of variance_method is kept as Sigma_hat_score. "homoskedastic"
  # reproduces the original construction, also used for "dk_old".
  variance_method <- match.arg(variance_method)
  decomposition <- match.arg(decomposition)
  Lambda_times <- NULL
  Sigma_hat_score <- NULL
  gfe_out <- panel_clusterwise_regression_gfe(Y, X, G, max_iter, nstart, init = init, ridge = ridge)
  gamma <- gfe_out$assignments
  alpha_mat <- gfe_out$alphas
  alpha_hat <- cw_stack_alpha(alpha_mat)
  variance_details <- NULL
  if (variance_method %in% c("cluster", "independent", "full", "dk", "dk_full")) {
    dep <- cw_variance_method_to_dependence(variance_method)
    variance_details <- estimate_group_variance_gfe_dk(
      Y = Y, X = X, assignments = gamma, alphas = alpha_mat,
      etas = gfe_out$etas, R = R,
      L_time = L_time, bandwidth = bandwidth,
      dependence = dep,
      ridge = ridge
    )
    Sigma_hat <- variance_details$Sigma_hat
    if (decomposition == "general") {
      ecov <- estimate_error_covariance_gfe(Y, X, gamma, alpha_mat, gfe_out$etas,
                                            L_time = L_time, bandwidth = bandwidth,
                                            dependence = dep)
      Lambda_times <- function(B) cw_gfe_Lambda_times(ecov, B)
      variance_details$error_covariance <- ecov
    }
  } else if (variance_method == "dk_old") {
    Sigma_hat <- estimate_group_variance_gfe(
      Y, X, gamma, alpha_mat, gfe_out$etas,
      L_time = if (!is.null(bandwidth)) bandwidth else L_time,
      ridge = ridge
    )
  } else {
    ols_var <- estimate_group_variance_gfe_ols(Y = Y, X = X, gamma = gamma,
                                               alpha = alpha_mat, eta = gfe_out$etas,
                                               ridge = ridge)
    Sigma_hat <- ols_var$Sigma_hat
    variance_details <- ols_var
    if (decomposition == "general") {
      s2 <- ols_var$sigma2_hat
      Lambda_times <- function(B) s2 * as.matrix(B)
    }
  }
  if (!is.null(Lambda_times)) {
    Sigma_hat_score <- Sigma_hat
    Sigma_hat <- cw_gfe_sigma_from_lambda(Y, X, gamma, Lambda_times, ridge = ridge)
  }
  pd <- compute_phi_decomposition_gfe_exact(R, rvec, Sigma_hat, Y, X, gamma, ridge = ridge,
                                            Lambda_times = Lambda_times)
  phi_intervals <- compute_truncation_set_gfe(pd$v, pd$w, history = gfe_out$history,
                                              X = X, G = G, ridge = ridge)
  H_obs <- pd$statistic
  pval <- cw_selective_chisq_pvalue(H_obs, nrow(as.matrix(R)), phi_intervals)
  list(statistic = H_obs,
       truncation_phi = phi_intervals,
       truncation = cw_phi_to_stat_intervals(phi_intervals),
       p.value = pval,
       alpha_hat = alpha_hat,
       alpha_mat = alpha_mat,
       etas = gfe_out$etas,
       Sigma_hat = Sigma_hat,
       Sigma_hat_score = Sigma_hat_score,
       decomposition_metric = pd$metric,
       Sigma_R_hat = if (!is.null(variance_details$Sigma_R_hat)) variance_details$Sigma_R_hat else NULL,
       variance_details = variance_details,
       variance_method = variance_method,
       assignments = gamma,
       gfe_out = gfe_out,
       decomposition = pd)
}
