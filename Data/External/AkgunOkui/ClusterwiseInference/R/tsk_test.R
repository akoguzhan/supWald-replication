# tsk_test.R
#' Compute two-step Kmeans Wald statistic
#'
#' @param R r x (G*K) contrast matrix
#' @param rvec r x 1 null vector
#' @param alpha_hat (G*K) x 1 group centers
#' @param Sigma_hat (G*K)x(G*K) conditional variance
#' @param N number of units
#' @param Tobs number of periods
#' @return numeric H_TSK value
#' @export
#' 
compute_tsk_statistic <- function(R, rvec, alpha_hat, Sigma_hat, ridge = 1e-10) {
  R <- as.matrix(R); rvec <- as.numeric(rvec); alpha_hat <- as.numeric(alpha_hat)
  d <- as.numeric(R %*% alpha_hat - rvec)
  S_R <- cw_ridge(R %*% Sigma_hat %*% t(R), ridge)
  as.numeric(t(d) %*% cw_solve(S_R, d, ridge = ridge))
}

perform_tsk_test <- function(Y, X, G, R, rvec, max_iter = 100, nstart = 10,
                             Sigma_metric = NULL,
                             variance_method = c("cluster", "independent", "full", "dk", "dk_full", "mg"),
                             L_time = NULL,
                             bandwidth = NULL,
                             residual_source = c("unit", "group"),
                             ridge = 1e-10,
                             decomposition = c("general", "homoskedastic")) {
  # GENERAL-COVARIANCE CHANGE: decomposition = "general" (default) builds the
  # perturbation direction and nuisance in the metric of Upsilon_hat =
  # Var(beta_hat) implied by variance_method (Theorem 1' of the memo).
  # "homoskedastic" reproduces the original construction, which is also used
  # for variance_method = "mg", for which no Upsilon_hat is available.
  variance_method <- match.arg(variance_method)
  residual_source <- match.arg(residual_source)
  decomposition <- match.arg(decomposition)
  Upsilon_hat <- NULL
  N <- nrow(Y)
  Tobs <- ncol(Y)
  K <- dim(X)[3]
  beta_hat <- ols_est(Y, X)
  tsk_out <- kmeans_est(beta_hat, G, max_iter, nstart, init = "random")
  assignments <- tsk_out$assignments
  alpha_mat <- tsk_out$alphas
  alpha_hat <- cw_stack_alpha(alpha_mat)
  variance_details <- NULL
  if (variance_method %in% c("cluster", "independent", "full", "dk", "dk_full")) {
    dep <- cw_variance_method_to_dependence(variance_method)
    variance_details <- estimate_group_variance_tsk_dk(
      Y = Y, X = X, assignments = assignments, betas = beta_hat,
      alphas = alpha_mat, R = R,
      L_time = L_time, bandwidth = bandwidth,
      dependence = dep,
      residual_source = residual_source,
      ridge = ridge
    )
    Sigma_hat <- variance_details$Sigma_hat
    Upsilon_hat <- variance_details$Upsilon_hat
  } else {
    Sigma_hat <- estimate_group_variance_tsk(assignments, beta_hat, ridge = ridge)
  }
  if (is.null(Sigma_metric)) {
    Sigma_metric <- Reduce("+", lapply(seq_len(N), function(i) crossprod(cw_Xi(X, i)))) / N
  }
  D_big <- cw_make_D_big(assignments, G, K)
  A_list <- generate_projection_matrices_tsk(tsk_out$history, G, K)
  pd <- compute_phi_decomposition_tsk(R, rvec, Sigma_hat, as.numeric(t(beta_hat)),
                                      N = N, Tobs = Tobs, D_big = D_big,
                                      assignments = assignments,
                                      Sigma_metric = Sigma_metric, ridge = ridge,
                                      Upsilon_hat = if (decomposition == "general") Upsilon_hat else NULL)
  phi_intervals <- compute_truncation_set_tsk(pd$v, pd$w, tsk_out$history, A_list, N, G)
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
       assignments = assignments,
       tsk_out = tsk_out,
       decomposition = pd)
}
