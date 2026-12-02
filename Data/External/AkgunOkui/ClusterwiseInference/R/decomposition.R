# decomposition.R
#
# GENERAL-COVARIANCE CHANGE (see ../CHANGES_general_covariance.md).
# Both decompositions now accept the covariance matrix of the statistic on
# which the clustering depends: Lambda = Var(S), S = (X_i'y_i)_i, for PCR and
# Upsilon = Var(beta_hat) for TSK. When it is supplied, the nuisance component
# is the residual of the population regression of S on eta = R theta_hat - r
# in the Lambda metric (Okui, "Should We Restate the Theory for a General
# Covariance Matrix?", Theorem 1'),
#   U_Lambda = S - Lambda C' (C Lambda C')^{-1} eta,
#   v        = Lambda C' (C Lambda C')^{-1/2} dir((C Lambda C')^{-1/2} eta),
# with theta_hat = A S and C = R A, so that S = sqrt(W) v + U_Lambda,
# W = eta' (C Lambda C')^{-1} eta, and eta is independent of U_Lambda for every
# positive definite Lambda. When Lambda = sigma^2 X'X (PCR) or
# Upsilon = sigma^2 I_N (x) Sigma_metric^{-1} (TSK) the construction reduces to
# the original homoskedastic one, which is kept for Lambda = NULL.

#' Compute TSK perturbation decomposition (v, w)
#'
#' @param R numeric r x (G*K) contrast matrix
#' @param r numeric r x 1 null hypothesis vector
#' @param Sigma_hat numeric (G*K)x(G*K) estimated conditional variance of alpha
#' @param beta_hat numeric vector of unit-specific slopes (NK x 1)
#' @param N integer, number of units
#' @param Tobs integer, number of time periods
#' @param D_big numeric matrix (NK x GK) block-dummy matrix: D(gamma) %x% I_K
#' @return A list with components:
#'   \item{v}{numeric NK-vector, perturbation direction}
#'   \item{w}{numeric NK-vector, residual component}
#' @export
compute_phi_decomposition_tsk <- function(R, r, Sigma_hat, beta_hat, N = NULL, Tobs = NULL,
                                          D_big = NULL, assignments = NULL,
                                          Sigma_metric = NULL, ridge = 1e-10,
                                          Upsilon_hat = NULL) {
  R <- as.matrix(R); r <- as.numeric(r)
  beta_hat <- as.numeric(beta_hat)
  if (is.null(D_big)) {
    if (is.null(assignments)) stop("Either D_big or assignments must be supplied.")
    if (is.null(N)) N <- length(assignments)
    K <- length(beta_hat) / N
    D_big <- cw_make_D_big(assignments, max(assignments), K)
  }
  NK <- length(beta_hat)
  GK <- ncol(D_big)
  # infer K from block structure
  if (!is.null(assignments)) {
    G <- max(assignments); K <- GK / G
  } else {
    if (is.null(N)) stop("N must be supplied when assignments is NULL.")
    K <- NK / N; G <- GK / K
  }
  if (!is.null(Upsilon_hat)) {
    # General covariance: Upsilon_hat = Var(beta_hat), NK x NK.
    A_mean <- cw_solve(t(D_big) %*% D_big, t(D_big), ridge = ridge)
    theta_hat <- as.numeric(A_mean %*% beta_hat)
    d <- as.numeric(R %*% theta_hat - r)
    C <- R %*% A_mean
    gd <- cw_general_direction(C, d, Upsilon_hat, ridge = ridge)
    v <- gd$v
    w <- beta_hat - sqrt(max(gd$statistic, 0)) * v
    Omega_R_sigma <- cw_ridge(R %*% Sigma_hat %*% t(R), ridge)
    return(list(v = v, w = w, theta_hat = theta_hat, statistic = gd$statistic,
                direction = gd$direction, metric = "general",
                Omega_R = gd$Omega, Omega_R_sigma = Omega_R_sigma,
                Omega_discrepancy = cw_rel_discrepancy(gd$Omega, Omega_R_sigma)))
  }
  if (is.null(Sigma_metric)) Sigma_metric <- diag(K)
  Sigma_metric <- as.matrix(Sigma_metric)
  V_inv <- kronecker(diag(N), Sigma_metric)
  N_metric <- t(D_big) %*% V_inv %*% D_big
  A_mean <- cw_solve(t(D_big) %*% D_big, t(D_big), ridge = ridge)
  theta_hat <- as.numeric(A_mean %*% beta_hat)
  d <- as.numeric(R %*% theta_hat - r)
  middle <- R %*% cw_solve(N_metric, ridge = ridge) %*% t(R)
  P <- D_big %*% cw_solve(N_metric, ridge = ridge) %*% t(R) %*% cw_solve(middle, ridge = ridge)
  Omega_R <- cw_ridge(R %*% Sigma_hat %*% t(R), ridge)
  root <- cw_sqrtm(Omega_R, inverse = FALSE, ridge = ridge)
  invroot <- cw_sqrtm(Omega_R, inverse = TRUE, ridge = ridge)
  j <- cw_dir(invroot %*% d)
  H_obs <- as.numeric(t(d) %*% cw_solve(Omega_R, d, ridge = ridge))
  v <- as.numeric(P %*% root %*% j)
  w <- beta_hat - sqrt(max(H_obs, 0)) * v
  list(v = v, w = w, theta_hat = theta_hat, statistic = H_obs, direction = j,
       Sigma_metric = Sigma_metric, N_metric = N_metric, metric = "homoskedastic")
}

#' Compute PCR perturbation decomposition (v, w)
#'
#' @param R numeric r x (G*K) contrast matrix
#' @param r numeric r x 1 null hypothesis vector
#' @param Sigma_hat numeric (G*K)x(G*K) estimated conditional variance of alpha
#' @param Y numeric N x Tobs outcome matrix
#' @param X numeric N x Tobs x K regressor array
#' @param gamma integer length-N vector of group labels (1,...,G)
#' @param N integer, number of units
#' @param Tobs integer, number of periods
#'
#' @return A list with components:
#'   \item{v}{numeric NT-vector, perturbation direction in Y-space}
#'   \item{w}{numeric NT-vector, residual component}
#' @export
compute_phi_decomposition_pcr <- function(R, r, Sigma_hat, Y, X, gamma,
                                          N = nrow(Y), Tobs = ncol(Y), ridge = 1e-10,
                                          Lambda_hat = NULL) {
  R <- as.matrix(R); r <- as.numeric(r)
  X_big <- cw_build_X_big(X, gamma, max(gamma))
  y <- cw_vecY(Y)
  XtX <- crossprod(X_big)
  theta_hat <- as.numeric(cw_solve(XtX, crossprod(X_big, y), ridge = ridge))
  d <- as.numeric(R %*% theta_hat - r)
  if (!is.null(Lambda_hat)) {
    # General covariance: Lambda_hat = Var(S), S = (X_i'y_i)_i (NK x NK).
    # theta_hat = (X_gamma'X_gamma)^{-1} H' S, so C = R (X_gamma'X_gamma)^{-1} H'.
    # The clustering depends on y only through S (the term y_i'y_i is common to
    # all groups in every assignment comparison), so the S-space path
    # S(phi) = U_Lambda + phi v_S is lifted to y-space by
    # y(phi) = y + bdiag_i{X_i (X_i'X_i)^{-1}} (S(phi) - S), which satisfies
    # X_i'y_i(phi) = S_i(phi) for every unit and equals y at phi = sqrt(W).
    K <- dim(X)[3]; G <- max(gamma)
    H <- cw_make_D_big(gamma, G, K)
    C <- R %*% cw_solve(XtX, t(H), ridge = ridge)
    gd <- cw_general_direction(C, d, Lambda_hat, ridge = ridge)
    v <- cw_lift_S_to_y(gd$v, X, ridge = ridge)
    w <- y - sqrt(max(gd$statistic, 0)) * v
    Omega_R_sigma <- cw_ridge(R %*% Sigma_hat %*% t(R), ridge)
    return(list(v = v, w = w, theta_hat = theta_hat, statistic = gd$statistic,
                direction = gd$direction, metric = "general", v_S = gd$v,
                Omega_R = gd$Omega, Omega_R_sigma = Omega_R_sigma,
                Omega_discrepancy = cw_rel_discrepancy(gd$Omega, Omega_R_sigma)))
  }
  A <- R %*% cw_solve(XtX, t(R), ridge = ridge)
  P <- X_big %*% cw_solve(XtX, t(R), ridge = ridge) %*% cw_solve(A, ridge = ridge)
  Omega_R <- cw_ridge(R %*% Sigma_hat %*% t(R), ridge)
  root <- cw_sqrtm(Omega_R, inverse = FALSE, ridge = ridge)
  invroot <- cw_sqrtm(Omega_R, inverse = TRUE, ridge = ridge)
  j <- cw_dir(invroot %*% d)
  H_obs <- as.numeric(t(d) %*% cw_solve(Omega_R, d, ridge = ridge))
  v <- as.numeric(P %*% root %*% j)
  w <- y - sqrt(max(H_obs, 0)) * v
  list(v = v, w = w, theta_hat = theta_hat, statistic = H_obs, direction = j,
       metric = "homoskedastic")
}

compute_phi_decomposition_gfe_exact <- function(R, r, Sigma_hat, Y, X, gamma,
                                                ridge = 1e-10, Lambda_times = NULL) {
  # GENERAL-COVARIANCE CHANGE: Lambda_times(B) returns Lambda_hat %*% B with
  # Lambda_hat = Var(y | X) (NT x NT, see estimate_error_covariance_gfe()).
  # When supplied, the decomposition is the general one in y-space:
  #   C = R_full (Z'Z)^{-1} Z', M = Lambda_hat C', Omega = C M,
  #   v = M Omega^{-1/2} j, w = y - sqrt(W) v,
  # and the statistic is W = d' Omega^{-1} d. Lambda_hat = sigma^2 I gives
  # back the original construction.
  R <- as.matrix(R); r <- as.numeric(r)
  Y <- as.matrix(Y)
  N <- nrow(Y); Tobs <- ncol(Y); K <- dim(X)[3]; G <- max(gamma)
  y <- cw_vecY(Y)
  # Design: slopes plus G*T group-time dummies.
  Z <- matrix(0, N * Tobs, G * K + G * Tobs)
  for (i in seq_len(N)) {
    g <- gamma[i]
    rr <- cw_block_index(i, Tobs)
    Z[rr, cw_group_cols(g, K)] <- cw_Xi(X, i)
    for (tt in seq_len(Tobs)) {
      Z[rr[tt], G * K + (g - 1) * Tobs + tt] <- 1
    }
  }
  XtX <- crossprod(Z)
  coef_hat <- as.numeric(cw_solve(XtX, crossprod(Z, y), ridge = ridge))
  theta_hat <- coef_hat[seq_len(G * K)]
  d <- as.numeric(R %*% theta_hat - r)
  R_full <- cbind(R, matrix(0, nrow(R), G * Tobs))
  if (!is.null(Lambda_times)) {
    C <- R_full %*% cw_solve(XtX, t(Z), ridge = ridge)          # r x NT
    M <- Lambda_times(t(C))                                       # NT x r
    Omega <- cw_ridge(C %*% M, ridge)
    invroot <- cw_sqrtm(Omega, inverse = TRUE, ridge = ridge)
    j <- cw_dir(invroot %*% d)
    W <- as.numeric(t(d) %*% cw_solve(Omega, d, ridge = ridge))
    v <- as.numeric(M %*% invroot %*% j)
    w <- y - sqrt(max(W, 0)) * v
    Omega_R_sigma <- cw_ridge(R %*% Sigma_hat %*% t(R), ridge)
    return(list(v = v, w = w, theta_hat = theta_hat, statistic = W,
                direction = j, coef_hat = coef_hat, metric = "general",
                Omega_R = Omega, Omega_R_sigma = Omega_R_sigma,
                Omega_discrepancy = cw_rel_discrepancy(Omega, Omega_R_sigma)))
  }
  A <- R_full %*% cw_solve(XtX, t(R_full), ridge = ridge)
  P <- Z %*% cw_solve(XtX, t(R_full), ridge = ridge) %*% cw_solve(A, ridge = ridge)
  Omega_R <- cw_ridge(R %*% Sigma_hat %*% t(R), ridge)
  root <- cw_sqrtm(Omega_R, inverse = FALSE, ridge = ridge)
  invroot <- cw_sqrtm(Omega_R, inverse = TRUE, ridge = ridge)
  j <- cw_dir(invroot %*% d)
  H_obs <- as.numeric(t(d) %*% cw_solve(Omega_R, d, ridge = ridge))
  v <- as.numeric(P %*% root %*% j)
  w <- y - sqrt(max(H_obs, 0)) * v
  list(v = v, w = w, theta_hat = theta_hat, statistic = H_obs,
       direction = j, coef_hat = coef_hat, metric = "homoskedastic")
}

# GENERAL-COVARIANCE CHANGE (GFE): variance of the GFE slope estimator implied
# by Lambda_hat, A_s Lambda_hat A_s' with theta_hat = A_s y, A_s the first G*K
# rows of (Z'Z)^{-1} Z'. Used as Sigma_hat with decomposition = "general", so
# that the statistic, the naive test and the decomposition use one covariance.
cw_gfe_sigma_from_lambda <- function(Y, X, gamma, Lambda_times, ridge = 1e-10) {
  Y <- as.matrix(Y)
  N <- nrow(Y); Tobs <- ncol(Y); K <- dim(X)[3]; G <- max(gamma)
  Z <- matrix(0, N * Tobs, G * K + G * Tobs)
  for (i in seq_len(N)) {
    g <- gamma[i]
    rr <- cw_block_index(i, Tobs)
    Z[rr, cw_group_cols(g, K)] <- cw_Xi(X, i)
    for (tt in seq_len(Tobs)) Z[rr[tt], G * K + (g - 1) * Tobs + tt] <- 1
  }
  A_s <- cw_solve(crossprod(Z), t(Z), ridge = ridge)[seq_len(G * K), , drop = FALSE]
  cw_ridge(A_s %*% Lambda_times(t(A_s)), ridge)
}


# ---------------------------------------------------------------------------
# GENERAL-COVARIANCE CHANGE: helpers of the general decomposition.
# ---------------------------------------------------------------------------

# Direction of Theorem 1': for eta = C S - r observed as d and Var(S) = Lambda,
#   Omega = C Lambda C', W = d' Omega^{-1} d, j = dir(Omega^{-1/2} d),
#   v = Lambda C' Omega^{-1/2} j  (= P_Lambda j),
# so that S - sqrt(W) v = S - Lambda C' Omega^{-1} d = U_Lambda.
cw_general_direction <- function(C, d, Lambda, ridge = 1e-10) {
  C <- as.matrix(C); d <- as.numeric(d)
  Lambda <- cw_sym(as.matrix(Lambda))
  if (ncol(C) != nrow(Lambda)) stop("C and Lambda have incompatible dimensions.")
  LC <- Lambda %*% t(C)
  Omega <- cw_ridge(C %*% LC, ridge)
  invroot <- cw_sqrtm(Omega, inverse = TRUE, ridge = ridge)
  j <- cw_dir(invroot %*% d)
  W <- as.numeric(t(d) %*% cw_solve(Omega, d, ridge = ridge))
  v <- as.numeric(LC %*% invroot %*% j)
  list(v = v, statistic = W, direction = j, Omega = Omega)
}

# Map an NK-vector in S-space to the NT-vector bdiag_i{X_i (X_i'X_i)^{-1}} s.
cw_lift_S_to_y <- function(s, X, ridge = 1e-10) {
  N <- dim(X)[1]; Tobs <- dim(X)[2]; K <- dim(X)[3]
  s <- as.numeric(s)
  if (length(s) != N * K) stop("s must have length N*K.")
  out <- numeric(N * Tobs)
  for (i in seq_len(N)) {
    Xi <- cw_Xi(X, i)
    out[cw_block_index(i, Tobs)] <- as.numeric(Xi %*% cw_solve(crossprod(Xi), s[cw_block_index(i, K)], ridge = ridge))
  }
  out
}

# Largest absolute difference between two matrices relative to the largest
# absolute entry of the second; reports whether C Lambda C' reproduces
# R Sigma_hat R' (it should, up to the ridge).
cw_rel_discrepancy <- function(A, B) {
  max(abs(A - B)) / max(1e-300, max(abs(B)))
}
