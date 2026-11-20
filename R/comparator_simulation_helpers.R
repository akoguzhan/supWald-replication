# ==============================================================================
# Helpers for the focused selective-comparator simulations.
#
# This file deliberately contains only DGP/estimation helpers. The proposed
# tests and the external comparators continue to be sourced from the existing
# R/ directory, so there is a single implementation of every testing method.
# ==============================================================================

comp_make_location_panel_q2 <- function(N, Tobs, d, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  if (N %% 2L != 0L) stop("N must be even for the balanced two-group design.")
  group <- rep(1:2, each = N / 2L)
  delta <- d * N^(-1 / 4) * Tobs^(-1 / 2)
  mu <- matrix(0, N, 2L)
  mu[group == 1L, 1L] <- -delta / 2
  mu[group == 2L, 1L] <-  delta / 2
  Y <- array(stats::rnorm(N * Tobs * 2L), dim = c(N, Tobs, 2L))
  for (j in 1:2) Y[, , j] <- Y[, , j] + mu[, j]
  list(Y = Y, group = group, delta = delta)
}

comp_location_scaled_summaries <- function(Y) {
  d <- dim(Y)
  if (length(d) != 3L || d[3L] != 2L) stop("Y must be an N x T x 2 array.")
  N <- d[1L]; Tobs <- d[2L]
  Rn <- floor(Tobs / 2L)
  Pn <- Tobs - Rn
  if (Rn < 2L || Pn < 2L) stop("Need at least two observations in each split.")
  avg_block <- function(idx) {
    out <- matrix(NA_real_, N, 2L)
    for (j in 1:2) out[, j] <- rowMeans(Y[, idx, j, drop = TRUE])
    out
  }
  full_bar <- avg_block(seq_len(Tobs))
  train_bar <- avg_block(seq_len(Rn))
  test_bar <- avg_block((Rn + 1L):Tobs)
  list(
    full = sqrt(Tobs) * full_bar,
    training = sqrt(Rn) * train_bar,
    testing = sqrt(Pn) * test_bar,
    R = Rn,
    P = Pn
  )
}

# Static regression design with two regressors and exact common conditional
# covariance of the unit-specific slope estimators. The four sign patterns are
# balanced within each latent group. Hence every unit has X_i'X_i = T I_2,
# while regressors still vary across units and have zero cross-sectional mean at
# every date. This keeps the DGP appropriate for PCR/two-way transformations.
comp_make_static_balanced_design <- function(
    N, Tobs, beta1 = c(0.5, -0.5), beta2 = beta1,
    sigma = 1, seed = NULL
) {
  if (!is.null(seed)) set.seed(seed)
  if (N %% 8L != 0L) stop("N must be divisible by 8 so sign patterns balance within each group.")
  if (Tobs < 8L) stop("Tobs is too small.")
  if (length(beta1) != 2L || length(beta2) != 2L) stop("beta1 and beta2 must have length 2.")

  # Build two centered, orthogonal time series with crossproduct T I_2.
  Z0 <- matrix(stats::rnorm(Tobs * 2L), Tobs, 2L)
  Z0 <- sweep(Z0, 2L, colMeans(Z0), FUN = "-")
  S <- crossprod(Z0) / Tobs
  ee <- eigen((S + t(S)) / 2, symmetric = TRUE)
  if (min(ee$values) <= 1e-10) stop("Degenerate common-regressor draw.")
  Sinvhalf <- ee$vectors %*% diag(1 / sqrt(ee$values), 2L) %*% t(ee$vectors)
  Z <- Z0 %*% Sinvhalf

  group <- rep(1:2, each = N / 2L)
  patterns <- rbind(c(1, 1), c(1, -1), c(-1, 1), c(-1, -1))
  signs <- matrix(NA_real_, N, 2L)
  for (g in 1:2) {
    ii <- which(group == g)
    signs[ii, ] <- patterns[rep(seq_len(4L), length.out = length(ii)), , drop = FALSE]
  }

  X <- array(NA_real_, dim = c(N, Tobs, 2L), dimnames = list(NULL, NULL, c("x1", "x2")))
  for (i in seq_len(N)) {
    X[i, , 1L] <- signs[i, 1L] * Z[, 1L]
    X[i, , 2L] <- signs[i, 2L] * Z[, 2L]
  }

  eta <- stats::rnorm(N)
  U <- matrix(stats::rnorm(N * Tobs, sd = sigma), N, Tobs)
  Y <- matrix(NA_real_, N, Tobs)
  for (i in seq_len(N)) {
    b <- if (group[i] == 1L) beta1 else beta2
    Xi <- matrix(X[i, , ], Tobs, 2L)
    Y[i, ] <- eta[i] + as.numeric(Xi %*% b) + U[i, ]
  }

  list(Y = Y, X = X, group = group, beta1 = beta1, beta2 = beta2, sigma = sigma)
}

# Remove unit fixed effects over a selected time block. Regressors are demeaned
# unit by unit over the same block, which is the appropriate within transform
# for the static model and is harmless in the full-sample balanced design.
comp_static_within_block <- function(dgp, idx) {
  idx <- as.integer(idx)
  Y <- dgp$Y[, idx, drop = FALSE]
  X <- dgp$X[, idx, , drop = FALSE]
  Yw <- Y - rowMeans(Y)
  Xw <- array(NA_real_, dim = dim(X), dimnames = dimnames(X))
  for (j in seq_len(dim(X)[3L])) {
    Xj <- X[, , j, drop = TRUE]
    Xw[, , j] <- Xj - rowMeans(Xj)
  }
  list(Y = Yw, X = Xw)
}

comp_static_unit_betas <- function(dgp, idx) {
  wt <- comp_static_within_block(dgp, idx)
  app_unit_regression_estimates(wt$Y, wt$X)$beta
}

comp_oracle_common_cov_test <- function(beta_hat, group, common_cov) {
  beta_hat <- as.matrix(beta_hat)
  lev <- sort(unique(group))
  if (length(lev) != 2L) stop("Oracle helper requires two groups.")
  i1 <- group == lev[1L]
  i2 <- group == lev[2L]
  d <- colMeans(beta_hat[i1, , drop = FALSE]) - colMeans(beta_hat[i2, , drop = FALSE])
  Vd <- common_cov * (1 / sum(i1) + 1 / sum(i2))
  Vinv <- tryCatch(solve(Vd), error = function(e) NULL)
  if (is.null(Vinv)) return(list(p_value = NA_real_, statistic = NA_real_, valid = FALSE))
  stat <- as.numeric(t(d) %*% Vinv %*% d)
  list(p_value = stats::pchisq(stat, df = ncol(beta_hat), lower.tail = FALSE), statistic = stat, valid = TRUE)
}

comp_max_block_cov_difference <- function(blocks) {
  ref <- blocks[[1L]]
  max(vapply(blocks, function(B) max(abs(B - ref)), numeric(1L)))
}
