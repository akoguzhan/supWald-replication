
wald_test <- function(Y, X, gamma, R, rvec,
                      variance_method = c("cluster", "independent", "full", "dk", "dk_full", "dk_old", "ols"),
                      L_time = NULL,
                      bandwidth = NULL,
                      residual_source = c("unit", "group"),
                      ridge = 1e-10) {
  variance_method <- match.arg(variance_method)
  residual_source <- match.arg(residual_source)
  Y <- as.matrix(Y)
  N <- nrow(Y)
  Tobs <- ncol(Y)
  K <- dim(X)[3]
  G <- max(gamma)
  NT <- N * Tobs
  X_full <- matrix(0, nrow = NT, ncol = G * K)
  y_full <- cw_vecY(Y)
  for (i in seq_len(N)) {
    g <- gamma[i]
    rr <- cw_block_index(i, Tobs)
    cc <- cw_group_cols(g, K)
    X_full[rr, cc] <- cw_Xi(X, i)
  }
  alpha_hat <- as.numeric(cw_solve(crossprod(X_full), crossprod(X_full, y_full), ridge = ridge))
  alpha_mat <- matrix(alpha_hat, nrow = G, byrow = TRUE)
  variance_details <- NULL
  if (variance_method %in% c("cluster", "independent", "full", "dk", "dk_full")) {
    dep <- cw_variance_method_to_dependence(variance_method)
    variance_details <- estimate_group_variance_pcr_dk(
      Y = Y, X = X, assignments = gamma, alphas = alpha_mat, R = R,
      L_time = L_time, bandwidth = bandwidth, dependence = dep,
      residual_source = residual_source, ridge = ridge
    )
    Sigma_hat <- variance_details$Sigma_hat
  } else if (variance_method == "dk_old") {
    Sigma_hat <- estimate_group_variance_pcr(Y, X, gamma, alpha_mat,
                                             L_time = if (!is.null(bandwidth)) bandwidth else L_time,
                                             ridge = ridge)
  } else {
    Sigma_hat <- estimate_group_variance_ols(Y = Y, X = X, assignments = gamma,
                                             alphas = alpha_mat, method = "PCR",
                                             ridge = ridge)
  }
  d <- as.numeric(R %*% alpha_hat - rvec)
  S_R <- cw_ridge(R %*% Sigma_hat %*% t(R), ridge = ridge)
  stat <- as.numeric(t(d) %*% cw_solve(S_R, d, ridge = ridge))
  pval <- 1 - pchisq(stat, df = nrow(as.matrix(R)))
  list(alpha_hat = alpha_hat,
       alpha_mat = alpha_mat,
       Sigma_hat = Sigma_hat,
       Sigma_R_hat = if (!is.null(variance_details)) variance_details$Sigma_R_hat else NULL,
       variance_details = variance_details,
       statistic = stat,
       p.value = pval)
}