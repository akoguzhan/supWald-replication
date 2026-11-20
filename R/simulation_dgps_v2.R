# ==============================================================================
# DGP helpers for the revised simulation design.
#
# The main location simulations work with X_i = sqrt(T) * Ybar_i directly.
# This is the sufficient statistic entering the sup-Wald/Kmeans problem and
# avoids storing an n x T x q array when the covariance is known. A separate
# helper regenerates the underlying iid panel when a pooled covariance estimate
# is needed.
# ==============================================================================

sim_balanced_groups <- function(n, shares = c(0.5, 0.5)) {
  G <- length(shares)
  shares <- shares / sum(shares)
  counts <- floor(n * shares)
  counts[G] <- n - sum(counts[-G])
  rep(seq_len(G), counts)
}

sim_standard_innovation_matrix <- function(n, Tobs, error = c("gaussian", "t5", "chisq", "bernoulli")) {
  error <- match.arg(error)
  if (error == "gaussian") return(matrix(stats::rnorm(n * Tobs), n, Tobs))
  if (error == "t5") return(matrix(stats::rt(n * Tobs, df = 5) / sqrt(5 / 3), n, Tobs))
  if (error == "chisq") return(matrix((stats::rchisq(n * Tobs, df = 4) - 4) / sqrt(8), n, Tobs))
  p <- 0.10
  matrix((stats::rbinom(n * Tobs, size = 1L, prob = p) - p) / sqrt(p * (1 - p)), n, Tobs)
}

sim_standard_scaled_mean <- function(n, Tobs, error = c("gaussian", "t5", "chisq", "bernoulli")) {
  error <- match.arg(error)
  if (error == "gaussian") return(stats::rnorm(n))
  if (error == "chisq") return((stats::rchisq(n, df = 4 * Tobs) - 4 * Tobs) / sqrt(8 * Tobs))
  if (error == "bernoulli") {
    p <- 0.10
    return((stats::rbinom(n, size = Tobs, prob = p) - Tobs * p) / sqrt(Tobs * p * (1 - p)))
  }
  E <- sim_standard_innovation_matrix(n, Tobs, error)
  rowSums(E) / sqrt(Tobs)
}

sim_location_scaled_means <- function(
    n, Tobs, Omega = diag(2), error = c("gaussian", "t5", "chisq", "bernoulli"),
    mean_scaled = NULL, seed = NULL
) {
  error <- match.arg(error)
  if (!is.null(seed)) set.seed(seed)
  q <- nrow(Omega)
  if (ncol(Omega) != q) stop("Omega must be square.")
  if (is.null(mean_scaled)) mean_scaled <- matrix(0, n, q)
  mean_scaled <- as.matrix(mean_scaled)
  if (!all(dim(mean_scaled) == c(n, q))) stop("mean_scaled must be n x q.")
  S <- matrix_sqrt_pd(Omega)
  Zbar <- matrix(NA_real_, n, q)
  for (j in seq_len(q)) Zbar[, j] <- sim_standard_scaled_mean(n, Tobs, error)
  # matrix_sqrt_pd() returns L with L %*% t(L) = Omega. For row vectors,
  # multiply by t(L) so that Cov(Z %*% t(L)) = Omega.
  Zbar %*% t(S) + mean_scaled
}

sim_location_scaled_means_with_pooled_cov <- function(
    n, Tobs, Omega = diag(2), error = c("gaussian", "t5", "chisq", "bernoulli"),
    mean_scaled = NULL, seed = NULL
) {
  error <- match.arg(error)
  if (!is.null(seed)) set.seed(seed)
  if (!all(dim(Omega) == c(2L, 2L))) stop("This helper currently requires q = 2.")
  if (is.null(mean_scaled)) mean_scaled <- matrix(0, n, 2L)
  mean_scaled <- as.matrix(mean_scaled)
  if (!all(dim(mean_scaled) == c(n, 2L))) stop("mean_scaled must be n x 2.")
  E1 <- sim_standard_innovation_matrix(n, Tobs, error)
  E2 <- sim_standard_innovation_matrix(n, Tobs, error)
  S <- matrix_sqrt_pd(Omega)
  # matrix_sqrt_pd() returns L with L %*% t(L) = Omega. Construct
  # [Y1,Y2] = [E1,E2] %*% t(L), not [E1,E2] %*% L.
  Y1 <- S[1, 1] * E1 + S[1, 2] * E2
  Y2 <- S[2, 1] * E1 + S[2, 2] * E2
  X <- cbind(sqrt(Tobs) * rowMeans(Y1), sqrt(Tobs) * rowMeans(Y2)) + mean_scaled
  C1 <- Y1 - rowMeans(Y1)
  C2 <- Y2 - rowMeans(Y2)
  denom <- n * (Tobs - 1L)
  Omega_hat <- matrix(c(
    sum(C1^2) / denom,
    sum(C1 * C2) / denom,
    sum(C1 * C2) / denom,
    sum(C2^2) / denom
  ), 2L, 2L, byrow = TRUE)
  list(X = X, Omega_hat = force_pd(Omega_hat))
}

sim_local_two_group_shift <- function(
    n, d, q = 2L, shares = c(0.5, 0.5), direction = NULL
) {
  if (is.null(direction)) direction <- rep(1 / sqrt(q), q)
  direction <- as.numeric(direction)
  direction <- direction / sqrt(sum(direction^2))
  group <- sim_balanced_groups(n, shares)
  amp <- 0.5 * d * n^(-1 / 4)
  signs <- ifelse(group == 1L, -1, 1)
  mean_scaled_whitened <- outer(signs * amp, direction)
  list(group = group, mean_scaled_whitened = mean_scaled_whitened)
}

sim_gaussian_split_whitened <- function(mean_scaled_whitened, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  mean_scaled_whitened <- as.matrix(mean_scaled_whitened)
  n <- nrow(mean_scaled_whitened)
  q <- ncol(mean_scaled_whitened)
  half_mean <- mean_scaled_whitened / sqrt(2)
  ZR <- matrix(stats::rnorm(n * q), n, q) + half_mean
  ZP <- matrix(stats::rnorm(n * q), n, q) + half_mean
  Zfull <- (ZR + ZP) / sqrt(2)
  list(full = Zfull, training = ZR, testing = ZP)
}

sim_split_known_identity_test <- function(ZR, ZP, G = 2L, nstart = AS_KMEANS_NSTART) {
  ZR <- as.matrix(ZR)
  ZP <- as.matrix(ZP)
  q <- ncol(ZR)
  fit <- run_multistart_kmeans(ZR, G, nstart = nstart, seed = SEED_SPLIT, iter_max = ITER_MAX)
  if (inherits(fit, "kmeans_error") || !cluster_is_admissible(fit$cluster, G)) {
    return(list(p_value = NA_real_, statistic = NA_real_, cluster = NULL, valid = FALSE))
  }
  cl <- fit$cluster
  if (G != 2L) stop("sim_split_known_identity_test() is currently used for G = 2 only.")
  n1 <- sum(cl == 1L)
  n2 <- sum(cl == 2L)
  d <- colMeans(ZP[cl == 1L, , drop = FALSE]) - colMeans(ZP[cl == 2L, , drop = FALSE])
  stat <- sum(d^2) / (1 / n1 + 1 / n2)
  list(p_value = stats::pchisq(stat, df = q, lower.tail = FALSE), statistic = stat, cluster = cl, valid = TRUE)
}

sim_oracle_known_identity_test <- function(Z, group) {
  Z <- as.matrix(Z)
  q <- ncol(Z)
  lev <- sort(unique(group))
  if (length(lev) != 2L) stop("Oracle helper currently requires two true groups.")
  i1 <- group == lev[1L]
  i2 <- group == lev[2L]
  d <- colMeans(Z[i1, , drop = FALSE]) - colMeans(Z[i2, , drop = FALSE])
  stat <- sum(d^2) / (1 / sum(i1) + 1 / sum(i2))
  list(p_value = stats::pchisq(stat, df = q, lower.tail = FALSE), statistic = stat, valid = TRUE)
}

sim_make_covariance_array <- function(
    n, design = c("common_shape", "heterogeneous_shape"), seed = 12345L
) {
  design <- match.arg(design)
  set.seed(seed)
  Omega <- array(NA_real_, dim = c(n, 2L, 2L))
  if (design == "common_shape") {
    Sigma0 <- matrix(c(1, 0.5, 0.5, 1), 2L, 2L)
    scales <- exp(stats::runif(n, -0.7, 0.7))
    for (i in seq_len(n)) Omega[i, , ] <- scales[i] * Sigma0
  } else {
    theta <- stats::runif(n, 0, pi)
    eratio <- stats::runif(n, 0.25, 1)
    scale <- exp(stats::runif(n, -0.35, 0.35))
    for (i in seq_len(n)) {
      cc <- cos(theta[i]); ss <- sin(theta[i])
      R <- matrix(c(cc, -ss, ss, cc), 2L, 2L, byrow = TRUE)
      Omega[i, , ] <- scale[i] * R %*% diag(c(1, eratio[i]), 2L) %*% t(R)
    }
  }
  Omega
}

sim_subset_covariance_array <- function(Omega_master, n) {
  Omega_master[seq_len(n), , , drop = FALSE]
}

sim_fast_ar1_slopes <- function(Y) {
  Y <- as.matrix(Y)
  x <- Y[, -ncol(Y), drop = FALSE]
  y <- Y[, -1L, drop = FALSE]
  xc <- x - rowMeans(x)
  yc <- y - rowMeans(y)
  den <- rowSums(xc^2)
  num <- rowSums(xc * yc)
  num / den
}
