# ==============================================================================
# Covariance estimation shared by the simulations and the applications.
#
#   * i.i.d. errors: sample covariance matrices (fc_sample_cov_blocks), pooled
#     over units with a common covariance matrix; exact Wishart references.
#   * Serially correlated errors: the empirical-Bayes AR(1) estimator
#     (fc_eb_ar1) and the parametric AR(1) Monte Carlo reference
#     (fc_ar1_reference_draw). This is the estimator of the paper.
#   * EWC (below): kept for the comparison with Akgun et al.; not reported.
#
# EWC details.
# Estimator: equal-weighted cosine (EWC, orthonormal series) estimator
#   Omega_hat = K^-1 sum_{j=1}^K Lambda_j Lambda_j',
#   Lambda_j  = sqrt(2/T) sum_t cos{pi j (t - 1/2)/T} (U_t - Ubar),
# with K chosen by the testing-optimal rule of Sun (2013) under an AR(1)
# approximation, applied to the cross-sectional average of the series, as in
# PanelKmeansInference. The cosine basis is orthogonal to the constant, so the
# estimator does not depend on the mean; under Gaussian errors that are
# independent over time, K Omega_hat ~ Wishart(Omega, K) independently of the
# sample mean, and the same holds approximately for fixed K and large T under
# serial dependence.
#
# Monte Carlo reference with Wishart weights: each reference sample draws the
# scaled averages from N(0, Omega_hat_i) and the covariance matrices from
# Wishart(Omega_hat_i, K) / K, and is clustered with the redrawn matrices, so
# that the reference statistics reproduce the effect of covariance estimation
# on the optimized statistic.
# ==============================================================================

# Testing-optimal K of Sun (2013). Xbar: T x m matrix (e.g. the cross-sectional
# average of the unit series). Returns an integer in [Kmin, Tobs - 1].
fc_sun_K <- function(Xbar, Tobs = NROW(Xbar), Kmin = 1L) {
  Xbar <- as.matrix(Xbar)
  r <- apply(Xbar, 2L, function(x) {
    x <- x - mean(x); m <- length(x); den <- sum(x[-m]^2)
    if (den <= 0) 0 else sum(x[-1L] * x[-m]) / den
  })
  r <- pmin(abs(r), 0.97)
  bb <- mean(pi^2 * r / (3 * (1 - r)^2))
  K <- if (bb > 0) ceiling(0.42293 * bb^(-1 / 3) * Tobs^(2 / 3)) else Tobs
  as.integer(min(max(K, Kmin), Tobs - 1L))
}

fc_ewc_basis <- function(Tobs, K) {
  sqrt(2 / Tobs) * cos(pi * outer(seq_len(K), seq_len(Tobs) - 0.5) / Tobs)   # K x T
}

# U: m x T matrix (same convention as estimate_lrv and app_bartlett_lrv).
fc_ewc_lrv <- function(U, K, basis = NULL) {
  U <- as.matrix(U)
  if (is.null(basis)) basis <- fc_ewc_basis(ncol(U), K)
  L <- basis %*% t(U - rowMeans(U))                  # K x m
  S <- crossprod(L) / K
  (S + t(S)) / 2
}

# A: n x q x T array of unit series. Returns a list of n q x q matrices.
fc_ewc_blocks <- function(A, K) {
  basis <- fc_ewc_basis(dim(A)[3L], K)
  lapply(seq_len(dim(A)[1L]), function(i) fc_ewc_lrv(matrix(A[i, , ], nrow = dim(A)[2L]), K, basis))
}

# Full nq x nq estimator of the stacked series (unit-major ordering, as
# app_lrv_full_from_scores). Allows cross-sectional dependence of any form.
fc_ewc_full <- function(A, K) {
  n <- dim(A)[1L]; q <- dim(A)[2L]; Tobs <- dim(A)[3L]
  U <- matrix(NA_real_, n * q, Tobs)
  for (i in seq_len(n)) U[((i - 1L) * q + 1L):(i * q), ] <- matrix(A[i, , ], nrow = q)
  fc_ewc_lrv(U, K)
}

# Cross-sectional average of an n x q x T array, as a T x q matrix.
fc_cross_section_average <- function(A) t(matrix(apply(A, c(2L, 3L), mean), nrow = dim(A)[2L]))

fc_wishart <- function(V, df) stats::rWishart(1L, df, (V + t(V)) / 2)[, , 1L] / df

fc_inv_sqrt_sym <- function(V) {
  e <- eigen((V + t(V)) / 2, symmetric = TRUE)
  e$vectors %*% diag(1 / sqrt(e$values), nrow(V)) %*% t(e$vectors)
}

# Exact Monte Carlo reference with a pooled (common) covariance estimate.
# The observed statistic is the Kmeans gain of X %*% Omega_hat^{-1/2}, where
# df * Omega_hat ~ Wishart(Omega, df) independently of X under Gaussian errors
# that are independent over time. Kmeans in the estimated Mahalanobis metric is
# affine invariant, so the reference draws Z ~ N(0, I), S ~ Wishart(I, df)/df
# and clusters Z %*% S^{-1/2} with the same routine and seed.
fc_pooled_wishart_reference <- function(N, q, G, B, df, nstart, kmeans_seed, draw_seed,
                                        iter_max = ITER_MAX) {
  vapply(seq_len(B), function(b) {
    set.seed(draw_seed + b)
    Z <- matrix(stats::rnorm(N * q), N, q)
    S <- fc_wishart(diag(q), df)
    Zw <- Z %*% fc_inv_sqrt_sym(S)
    fit <- run_multistart_kmeans(Zw, G, nstart = nstart, seed = kmeans_seed, iter_max = iter_max)
    if (inherits(fit, "kmeans_error")) NA_real_ else between_ss(Zw, fit$cluster)
  }, numeric(1L))
}

# Sample covariance matrices of the unit series, imposing independence over
# time (the estimator for designs with i.i.d. errors). A: n x q x T. Returns
# a list of n q x q matrices with divisor T - 1, so that (T - 1) V_hat_i ~
# Wishart(V_i, T - 1) under Gaussian errors that are independent over time.
fc_sample_cov_blocks <- function(A) {
  n <- dim(A)[1L]; q <- dim(A)[2L]; Tobs <- dim(A)[3L]
  lapply(seq_len(n), function(i) {
    U <- matrix(A[i, , ], nrow = q)
    U <- U - rowMeans(U)
    S <- tcrossprod(U) / (Tobs - 1L)
    (S + t(S)) / 2
  })
}

# Location panels with i.i.d. N(0, Sigma) errors: Y is N x T x q (as in
# comp_make_location_panel_q2). Returns the scaled averages of the full sample
# and of the two halves, and the pooled sample covariance matrices (i.i.d.
# imposed) for the full sample and for each half, with their degrees of
# freedom df = N (T_used - 1): df * Omega_hat ~ Wishart(Sigma, df) independently
# of the averages under these errors.
fc_location_panel_summaries <- function(Y) {
  N <- dim(Y)[1L]; Tobs <- dim(Y)[2L]; q <- dim(Y)[3L]
  A <- aperm(Y, c(1L, 3L, 2L))                         # N x q x T
  half <- floor(Tobs / 2L)
  pooled <- function(idx) {
    Ai <- A[, , idx, drop = FALSE]
    list(Omega = Reduce(`+`, fc_sample_cov_blocks(Ai)) / N, df = N * (length(idx) - 1L))
  }
  avg <- function(idx) sqrt(length(idx)) * apply(A[, , idx, drop = FALSE], c(1L, 2L), mean)
  full <- pooled(seq_len(Tobs)); tr <- pooled(seq_len(half)); te <- pooled((half + 1L):Tobs)
  list(full = matrix(avg(seq_len(Tobs)), N, q), training = matrix(avg(seq_len(half)), N, q),
       testing = matrix(avg((half + 1L):Tobs), N, q),
       Omega_full = full$Omega, df_full = full$df, Omega_training = tr$Omega, df_training = tr$df,
       Omega_testing = te$Omega, df_testing = te$df)
}

# ==============================================================================
# Empirical-Bayes AR(1) long-run covariance estimator (EB-AR(1)).
#
# For unit i with demeaned q x T series e_it:
#   1. rho_i: OLS AR(1) coefficient pooled over the q components of the unit,
#      with the Kendall bias correction rho + (1 + 3 rho)/T, clipped to
#      [-rho_max, rho_max].
#   2. Shrinkage toward the cross-sectional mean rho_bar:
#      rho_i^EB = lambda_i rho_i + (1 - lambda_i) rho_bar,
#      lambda_i = tau^2/(tau^2 + s_i^2), s_i^2 = (1 - rho_i^2)/(q (T - 1)),
#      tau^2 = max{var_i(rho_i) - mean_i(s_i^2), 0} (between-unit variance).
#   3. Sigma_u,i: covariance of the AR(1) residuals u_it = e_it - rho_i^EB e_i,t-1.
#   4. V_i = f_T(rho_i^EB) Sigma_u,i, where f_T(r) = [1 - 2 r (1 - r^T)/{T (1 - r^2)}]/(1 - r)^2
#      is the exact finite-T variance factor of sqrt(T) times the mean of an
#      AR(1) with unit innovation variance (it tends to the long-run factor 1/(1 - r)^2).
# Returns list(V = n x q x q array, rho = EB coefficients, rho_raw, lambda, Sigma_u).
# eps: n x q x T array.
# ==============================================================================
fc_ar1_var_factor <- function(r, Tobs) {
  r <- pmin(pmax(r, -0.999), 0.999)
  (1 - 2 * r * (1 - r^Tobs) / (Tobs * (1 - r^2))) / (1 - r)^2
}

fc_eb_ar1 <- function(eps, rho_max = 0.97, shrink = TRUE) {
  n <- dim(eps)[1L]; q <- dim(eps)[2L]; Tobs <- dim(eps)[3L]
  m <- apply(eps, c(1L, 2L), mean)
  e <- eps - as.vector(m)                                   # recycles over the first two dims
  e1 <- e[, , -1L, drop = FALSE]; e0 <- e[, , -Tobs, drop = FALSE]
  num <- rowSums(matrix(e1 * e0, n)); den <- rowSums(matrix(e0^2, n))
  r <- num / den
  r <- pmin(pmax(r + (1 + 3 * r) / Tobs, -rho_max), rho_max)
  s2 <- (1 - r^2) / (q * (Tobs - 1))
  if (shrink && n > 1L) {
    tau2 <- max(stats::var(r) - mean(s2), 0)
    lam <- if (tau2 > 0) tau2 / (tau2 + s2) else rep(0, n)
    rho <- lam * r + (1 - lam) * mean(r)
  } else { lam <- rep(1, n); rho <- r }
  U <- e1 - rho * e0                                        # rho recycles over units
  Su <- array(NA_real_, c(n, q, q))
  for (a in seq_len(q)) for (b in a:q) {
    s <- rowSums(matrix(U[, a, , drop = FALSE] * U[, b, , drop = FALSE], n)) / (Tobs - 1)
    Su[, a, b] <- s; Su[, b, a] <- s
  }
  V <- Su * fc_ar1_var_factor(rho, Tobs)
  list(V = V, rho = rho, rho_raw = r, lambda = lam, Sigma_u = Su)
}

# Degrees-of-freedom factor of the precision: nu = T - 1 for unit-level
# estimates (n (T - 1) for the pooled estimate), factor (nu - q - 1)/nu.
fc_df_factor <- function(nu, q) (nu - q - 1) / nu

# EWC with K fixed in advance: Sun's (2013) testing-optimal rule evaluated at a
# design value rho0 instead of an estimate, so that K depends on T only.
fc_fixed_K <- function(Tobs, q, rho0 = 0.5) {
  bb <- pi^2 * rho0 / (3 * (1 - rho0)^2)
  as.integer(min(max(ceiling(0.42293 * bb^(-1 / 3) * Tobs^(2 / 3)), q + 4L), Tobs - 1L))
}

# Gaussian AR(1) panel with unit-specific coefficients rho (length n) and
# innovation Cholesky factors Lu (n x q^2, column-major flattened lower
# factors), started from the stationary distribution. Returns n x q x T.
fc_sim_ar1_panel <- function(rho, Lu, q, Tobs) {
  n <- length(rho)
  Z <- array(stats::rnorm(n * q * Tobs), c(n, q, Tobs))
  U <- array(0, c(n, q, Tobs))
  for (a in seq_len(q)) for (b in seq_len(a)) U[, a, ] <- U[, a, ] + Lu[, a + q * (b - 1L)] * Z[, b, ]
  out <- array(0, c(n, q, Tobs))
  out[, , 1L] <- U[, , 1L] / sqrt(1 - rho^2)
  for (t in 2:Tobs) out[, , t] <- rho * out[, , t - 1L] + U[, , t]
  out
}

# One reference sample of the parametric AR(1) Monte Carlo test. eb: output of
# fc_eb_ar1() on the data (coefficients rho and innovation covariances
# Sigma_u). Draws a Gaussian AR(1) panel with these parameters, recomputes the
# EB-AR(1) estimator on it, and returns the scaled averages X (n x q) and the
# re-estimated covariance matrices V (n x q x q array) and as a list of blocks.
fc_ar1_reference_draw <- function(eb, Tobs, Lu = NULL) {
  n <- length(eb$rho); q <- dim(eb$Sigma_u)[2L]
  if (is.null(Lu)) Lu <- fc_chol_flat(eb$Sigma_u)
  e <- fc_sim_ar1_panel(eb$rho, Lu, q, Tobs)
  V <- fc_eb_ar1(e)$V
  list(X = matrix(sqrt(Tobs) * apply(e, c(1L, 2L), mean), n, q), V = V,
       blocks = lapply(seq_len(n), function(i) matrix(V[i, , ], q, q)))
}

# Lower Cholesky factors of an n x q x q array, flattened column-major (n x q^2).
fc_chol_flat <- function(O) {
  n <- dim(O)[1L]; q <- dim(O)[2L]
  t(vapply(seq_len(n), function(i) {
    V <- (O[i, , ] + t(O[i, , ])) / 2
    as.vector(t(chol(V + diag(1e-12 * max(1, max(abs(V))), q))))
  }, numeric(q * q)))
}

# List of q x q blocks <-> n x q x q array.
fc_blocks_to_array <- function(B) {
  q <- nrow(B[[1L]]); O <- array(NA_real_, c(length(B), q, q))
  for (i in seq_along(B)) O[i, , ] <- B[[i]]
  O
}
fc_array_to_blocks <- function(O) lapply(seq_len(dim(O)[1L]), function(i) matrix(O[i, , ], dim(O)[2L], dim(O)[3L]))
