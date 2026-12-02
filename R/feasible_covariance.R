# ==============================================================================
# Feasible long-run covariance estimation shared by the simulations and the
# applications.
#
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

# Location panels with i.i.d. N(0, Sigma) errors: Y is N x T x q (as in
# comp_make_location_panel_q2), mean_scaled the n x q matrix of sqrt(T) mu_i.
# Returns the scaled averages of the full sample and of the two halves, and
# the pooled EWC estimates for the full sample and for each half.
fc_location_panel_summaries <- function(Y, Kmin = NULL) {
  N <- dim(Y)[1L]; Tobs <- dim(Y)[2L]; q <- dim(Y)[3L]
  if (is.null(Kmin)) Kmin <- q + 4L
  A <- aperm(Y, c(1L, 3L, 2L))                         # N x q x T
  half <- floor(Tobs / 2L)
  pooled <- function(idx) {
    Ai <- A[, , idx, drop = FALSE]
    K <- fc_sun_K(fc_cross_section_average(Ai), length(idx), Kmin = Kmin)
    list(Omega = Reduce(`+`, fc_ewc_blocks(Ai, K)) / N, K = K)
  }
  avg <- function(idx) sqrt(length(idx)) * apply(A[, , idx, drop = FALSE], c(1L, 2L), mean)
  full <- pooled(seq_len(Tobs)); tr <- pooled(seq_len(half)); te <- pooled((half + 1L):Tobs)
  list(full = matrix(avg(seq_len(Tobs)), N, q), training = matrix(avg(seq_len(half)), N, q),
       testing = matrix(avg((half + 1L):Tobs), N, q),
       Omega_full = full$Omega, K_full = full$K, Omega_training = tr$Omega, K_training = tr$K,
       Omega_testing = te$Omega, K_testing = te$K)
}
