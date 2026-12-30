# ==============================================================================
# Asymptotic sup-Wald tests used in the revised Monte Carlo design.
#
# This file implements:
#   1. the pivotal q = 2, G = 2 asymptotic test under common covariance;
#   2. the pivotal q = 1 test for arbitrary fixed G;
#   3. the q = 2, G = 2 heterogeneous-covariance Gaussian-process test;
#   4. reusable finite-sample Gaussian Monte Carlo reference laws used only in
#      the targeted MC experiment.
#
# It assumes R/00_config.R and R/core_utils.R have already been sourced.
# ==============================================================================

.as_ref_cache <- new.env(parent = emptyenv())

as_symmetrize <- function(A) (as.matrix(A) + t(as.matrix(A))) / 2
as_clamp <- function(x, lo, hi) pmax(lo, pmin(hi, x))

as_inv_sqrt_pd <- function(V, eigen_floor = PD_EIGEN_FLOOR) {
  V <- force_pd(V, eigen_floor = eigen_floor)
  ee <- eigen(V, symmetric = TRUE)
  vals <- pmax(ee$values, eigen_floor * max(1, max(abs(ee$values))))
  ee$vectors %*% diag(1 / sqrt(vals), length(vals)) %*% t(ee$vectors)
}

as_make_psd_root <- function(K, tol = 1e-10) {
  K <- as_symmetrize(K)
  ee <- eigen(K, symmetric = TRUE)
  scale0 <- max(1, max(abs(ee$values)))
  if (min(ee$values) < -tol * scale0) {
    warning(sprintf("Gaussian-process covariance has negative eigenvalue %.3e", min(ee$values)))
  }
  vals <- pmax(ee$values, 0)
  sweep(ee$vectors, 2, sqrt(vals), FUN = "*")
}

as_simulate_gaussian_max <- function(K, nsim, drift = NULL, seed = NULL, chunk = 2000L) {
  if (!is.null(seed)) set.seed(seed)
  A <- as_make_psd_root(K)
  m <- nrow(K)
  if (is.null(drift)) drift <- rep(0, m)
  if (length(drift) != m) stop("drift must have length nrow(K).")
  ans <- numeric(nsim)
  first <- 1L
  while (first <= nsim) {
    b <- min(chunk, nsim - first + 1L)
    E <- matrix(stats::rnorm(m * b), nrow = m, ncol = b)
    G <- A %*% E
    G <- sweep(G, 1, drift, FUN = "+")
    ans[first:(first + b - 1L)] <- apply(G, 2L, max)
    first <- first + b
  }
  ans
}

as_angle_grid <- function(M = AS_ANGLE_GRID) {
  aa <- seq(0, pi, length.out = M + 1L)[-(M + 1L)]
  list(angles = aa, cos_a = cos(aa), sin_a = sin(aa), step = pi / M)
}

# ------------------------------------------------------------------------------
# Pivotal q = 2, G = 2 limit.
# ------------------------------------------------------------------------------

as_g2_kernel <- function(alpha) {
  16 / pi^2 * (sin(alpha) + (pi / 2 - alpha) * cos(alpha) - 1)
}

as_common_g2_reference <- function(
    angle_grid_size = AS_ANGLE_GRID,
    gp_draws = AS_GP_DRAWS,
    seed = SEED_AS_GP
) {
  key <- paste("common_g2", angle_grid_size, gp_draws, seed, sep = "_")
  if (exists(key, envir = .as_ref_cache, inherits = FALSE)) {
    return(get(key, envir = .as_ref_cache, inherits = FALSE))
  }
  grid <- as_angle_grid(angle_grid_size)
  D <- abs(outer(grid$angles, grid$angles, "-"))
  K <- as_symmetrize(as_g2_kernel(D))
  draws <- as_simulate_gaussian_max(K, gp_draws, seed = seed)
  out <- list(
    q = 2L,
    G = 2L,
    kappa = 2 / pi,
    grid = grid,
    covariance = K,
    draws = draws,
    critical_95 = as.numeric(stats::quantile(draws, 0.95, type = 8, names = FALSE))
  )
  assign(key, out, envir = .as_ref_cache)
  out
}

as_common_g2_test <- function(
    X, common_cov = diag(2), reference = NULL,
    nstart = AS_KMEANS_NSTART, seed = SEED_SUP
) {
  X <- as.matrix(X)
  if (ncol(X) != 2L) stop("as_common_g2_test() requires q = 2.")
  if (is.null(reference)) reference <- as_common_g2_reference()
  n <- nrow(X)
  iroot <- as_inv_sqrt_pd(common_cov)
  Z <- X %*% iroot
  fit <- run_multistart_kmeans(Z, 2L, nstart = nstart, seed = seed, iter_max = ITER_MAX)
  if (inherits(fit, "kmeans_error") || !cluster_is_admissible(fit$cluster, 2L)) {
    return(list(p_value = NA_real_, statistic = NA_real_, W = NA_real_, cluster = NULL, valid = FALSE))
  }
  W <- between_ss(Z, fit$cluster)
  S <- sqrt(n) * (W / n - reference$kappa)
  list(
    p_value = mc_pvalue(S, reference$draws),
    statistic = S,
    W = W,
    cluster = fit$cluster,
    whitened = Z,
    valid = TRUE
  )
}

# ------------------------------------------------------------------------------
# Scalar Gaussian optimal quantizers and pivotal q = 1 test for general G.
# ------------------------------------------------------------------------------

.as_phi <- function(x) ifelse(is.finite(x), stats::dnorm(x), 0)
.as_zphi <- function(x) ifelse(is.finite(x), x * stats::dnorm(x), 0)

as_scalar_quantizer <- function(G, tol = 1e-13, maxit = 10000L) {
  G <- as.integer(G)
  if (G < 2L) stop("G must be at least 2.")
  c0 <- stats::qnorm((2 * seq_len(G) - 1) / (2 * G))
  centers <- c0
  for (it in seq_len(maxit)) {
    bounds <- c(-Inf, (centers[-G] + centers[-1L]) / 2, Inf)
    new_centers <- numeric(G)
    for (g in seq_len(G)) {
      a <- bounds[g]
      b <- bounds[g + 1L]
      prob <- stats::pnorm(b) - stats::pnorm(a)
      m1 <- .as_phi(a) - .as_phi(b)
      new_centers[g] <- m1 / prob
    }
    if (max(abs(new_centers - centers)) < tol) {
      centers <- new_centers
      break
    }
    centers <- new_centers
  }
  bounds <- c(-Inf, (centers[-G] + centers[-1L]) / 2, Inf)
  distortion <- 0
  second_phi <- 0
  for (g in seq_len(G)) {
    a <- bounds[g]
    b <- bounds[g + 1L]
    prob <- stats::pnorm(b) - stats::pnorm(a)
    m1 <- .as_phi(a) - .as_phi(b)
    m2 <- prob + .as_zphi(a) - .as_zphi(b)
    cg <- centers[g]
    distortion <- distortion + m2 - 2 * cg * m1 + cg^2 * prob
    second_phi <- second_phi + 4 * cg^2 * m2 - 4 * cg^3 * m1 + cg^4 * prob
  }
  kappa <- 1 - distortion
  variance <- max(second_phi - kappa^2, 0)
  list(G = G, centers = centers, boundaries = bounds, distortion = distortion, kappa = kappa, variance = variance)
}

as_scalar_reference <- function(G) {
  key <- paste0("scalar_G", as.integer(G))
  if (exists(key, envir = .as_ref_cache, inherits = FALSE)) {
    return(get(key, envir = .as_ref_cache, inherits = FALSE))
  }
  qz <- as_scalar_quantizer(G)
  out <- c(qz, list(sd = sqrt(qz$variance), critical_95 = stats::qnorm(0.95) * sqrt(qz$variance)))
  assign(key, out, envir = .as_ref_cache)
  out
}

as_global_kmeans_1d <- function(x, G) {
  x <- as.numeric(x)
  n <- length(x)
  G <- as.integer(G)
  if (G < 1L || G > n) stop("G must lie between 1 and length(x).")
  ord <- order(x)
  z <- x[ord]
  s1 <- c(0, cumsum(z))
  s2 <- c(0, cumsum(z^2))
  sse <- matrix(Inf, n, n)
  for (i in seq_len(n)) {
    jj <- i:n
    m <- jj - i + 1L
    sx <- s1[jj + 1L] - s1[i]
    sx2 <- s2[jj + 1L] - s2[i]
    sse[i, jj] <- pmax(sx2 - sx^2 / m, 0)
  }
  dp <- matrix(Inf, G, n)
  prev <- matrix(NA_integer_, G, n)
  dp[1L, ] <- sse[1L, ]
  if (G >= 2L) {
    for (g in 2:G) {
      for (j in g:n) {
        kk <- (g - 1L):(j - 1L)
        vals <- dp[g - 1L, kk] + sse[kk + 1L, j]
        h <- which.min(vals)
        dp[g, j] <- vals[h]
        prev[g, j] <- kk[h]
      }
    }
  }
  cluster_sorted <- integer(n)
  end <- n
  for (g in G:1L) {
    start <- if (g == 1L) 1L else prev[g, end] + 1L
    cluster_sorted[start:end] <- g
    end <- start - 1L
  }
  cluster <- integer(n)
  cluster[ord] <- cluster_sorted
  total <- sum((x - mean(x))^2)
  within <- dp[G, n]
  list(cluster = cluster, within = within, W = max(total - within, 0))
}

as_scalar_test <- function(X, G = 2L, common_variance = 1, reference = NULL) {
  x <- as.numeric(X) / sqrt(common_variance)
  n <- length(x)
  if (is.null(reference)) reference <- as_scalar_reference(G)
  fit <- as_global_kmeans_1d(x, G)
  S <- sqrt(n) * (fit$W / n - reference$kappa)
  p <- stats::pnorm(S / reference$sd, lower.tail = FALSE)
  list(p_value = p, statistic = S, W = fit$W, cluster = fit$cluster, valid = is.finite(p))
}

# ------------------------------------------------------------------------------
# Heterogeneous q = 2, G = 2 implementation.
# ------------------------------------------------------------------------------

as_inv2_components <- function(a11, a12, a22) {
  detA <- a11 * a22 - a12^2
  if (!is.finite(detA) || detA <= 1e-14) stop("Near-singular 2x2 matrix.")
  c(i11 = a22 / detA, i12 = -a12 / detA, i22 = a11 / detA)
}

as_solve2 <- function(a11, a12, a22, b1, b2) {
  detA <- a11 * a22 - a12^2
  if (!is.finite(detA) || detA <= 1e-14) return(c(NA_real_, NA_real_))
  c((a22 * b1 - a12 * b2) / detA, (-a12 * b1 + a11 * b2) / detA)
}

as_covariance_components <- function(Omega) {
  if (length(dim(Omega)) != 3L || dim(Omega)[2L] != 2L || dim(Omega)[3L] != 2L) {
    stop("Omega must be an n x 2 x 2 array.")
  }
  n <- dim(Omega)[1L]
  v11 <- v12 <- v22 <- p11 <- p12 <- p22 <- numeric(n)
  for (i in seq_len(n)) {
    V <- force_pd(Omega[i, , ])
    v11[i] <- V[1, 1]
    v12[i] <- V[1, 2]
    v22[i] <- V[2, 2]
    P <- solve(V)
    p11[i] <- P[1, 1]
    p12[i] <- P[1, 2]
    p22[i] <- P[2, 2]
  }
  list(v11 = v11, v12 = v12, v22 = v22, p11 = p11, p12 = p12, p22 = p22)
}

as_quad_dist <- function(x1, x2, c1, c2, p11, p12, p22) {
  d1 <- x1 - c1
  d2 <- x2 - c2
  p11 * d1^2 + 2 * p12 * d1 * d2 + p22 * d2^2
}

as_weighted_center <- function(idx, x1, x2, p11, p12, p22) {
  a11 <- sum(p11[idx])
  a12 <- sum(p12[idx])
  a22 <- sum(p22[idx])
  b1 <- sum(p11[idx] * x1[idx] + p12[idx] * x2[idx])
  b2 <- sum(p12[idx] * x1[idx] + p22[idx] * x2[idx])
  as_solve2(a11, a12, a22, b1, b2)
}

as_make_fixed_start_pairs <- function(n, nstart = AS_KMEANS_NSTART, seed = SEED_SUP) {
  old_exists <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (old_exists) old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (old_exists) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(seed)
  out <- matrix(NA_integer_, nrow = nstart, ncol = 2L)
  for (s in seq_len(nstart)) out[s, ] <- sample.int(n, 2L, replace = FALSE)
  unique(out)
}

as_augment_start_pairs <- function(start_pairs, x1, x2, n_directions = 16L) {
  aa <- seq(0, pi, length.out = n_directions + 1L)[-(n_directions + 1L)]
  extra <- matrix(NA_integer_, nrow = length(aa), ncol = 2L)
  for (j in seq_along(aa)) {
    sc <- x1 * cos(aa[j]) + x2 * sin(aa[j])
    extra[j, ] <- c(which.min(sc), which.max(sc))
  }
  unique(rbind(start_pairs, extra))
}

as_weighted_2means <- function(
    X, precision, start_pairs,
    maxit = ITER_MAX, tol = 1e-11, n_extreme = 16L
) {
  X <- as.matrix(X)
  if (ncol(X) != 2L) stop("as_weighted_2means() requires q = 2.")
  x1 <- X[, 1L]
  x2 <- X[, 2L]
  p11 <- precision$p11
  p12 <- precision$p12
  p22 <- precision$p22
  n <- nrow(X)
  pairs <- as_augment_start_pairs(start_pairs, x1, x2, n_directions = n_extreme)
  best_obj <- Inf
  best <- NULL
  for (ss in seq_len(nrow(pairs))) {
    init <- pairs[ss, ]
    C <- rbind(c(x1[init[1L]], x2[init[1L]]), c(x1[init[2L]], x2[init[2L]]))
    cl_old <- rep(0L, n)
    valid <- TRUE
    for (it in seq_len(maxit)) {
      d1 <- as_quad_dist(x1, x2, C[1L, 1L], C[1L, 2L], p11, p12, p22)
      d2 <- as_quad_dist(x1, x2, C[2L, 1L], C[2L, 2L], p11, p12, p22)
      cl <- ifelse(d1 <= d2, 1L, 2L)
      if (length(unique(cl)) < 2L) { valid <- FALSE; break }
      cA <- as_weighted_center(cl == 1L, x1, x2, p11, p12, p22)
      cB <- as_weighted_center(cl == 2L, x1, x2, p11, p12, p22)
      if (any(!is.finite(c(cA, cB)))) { valid <- FALSE; break }
      Cnew <- rbind(cA, cB)
      if (all(cl == cl_old) && max(abs(Cnew - C)) < tol) { C <- Cnew; break }
      C <- Cnew
      cl_old <- cl
    }
    if (!valid) next
    d1 <- as_quad_dist(x1, x2, C[1L, 1L], C[1L, 2L], p11, p12, p22)
    d2 <- as_quad_dist(x1, x2, C[2L, 1L], C[2L, 2L], p11, p12, p22)
    cl <- ifelse(d1 <= d2, 1L, 2L)
    if (length(unique(cl)) < 2L) next
    cA <- as_weighted_center(cl == 1L, x1, x2, p11, p12, p22)
    cB <- as_weighted_center(cl == 2L, x1, x2, p11, p12, p22)
    C <- rbind(cA, cB)
    d1 <- as_quad_dist(x1, x2, C[1L, 1L], C[1L, 2L], p11, p12, p22)
    d2 <- as_quad_dist(x1, x2, C[2L, 1L], C[2L, 2L], p11, p12, p22)
    cl <- ifelse(d1 <= d2, 1L, 2L)
    obj2 <- sum(pmin(d1, d2))
    if (obj2 < best_obj) {
      best_obj <- obj2
      best <- list(centers = C, cluster = cl, obj2 = obj2)
    }
  }
  if (is.null(best)) stop("All weighted Kmeans starts failed.")
  c0 <- as_weighted_center(rep(TRUE, n), x1, x2, p11, p12, p22)
  obj1 <- sum(as_quad_dist(x1, x2, c0[1L], c0[2L], p11, p12, p22))
  W <- obj1 - best$obj2
  list(W = W, B = W / n, cluster = best$cluster, centers = best$centers, obj1 = obj1, obj2 = best$obj2)
}

as_h_reference_g2_q2 <- function(
    Omega, angle_grid_size = AS_ANGLE_GRID,
    gp_draws = AS_GP_DRAWS, seed = SEED_AS_GP
) {
  n <- dim(Omega)[1L]
  comp <- as_covariance_components(Omega)
  grid <- as_angle_grid(angle_grid_size)
  M <- length(grid$angles)
  a0 <- sqrt(2 / pi)
  qmat <- outer(comp$p11, grid$cos_a^2, "*") + outer(2 * comp$p12, grid$cos_a * grid$sin_a, "*") + outer(comp$p22, grid$sin_a^2, "*")
  if (any(qmat <= 0)) stop("Non-positive directional precision encountered.")
  QN <- colMeans(qmat)
  A0N <- a0 * colMeans(sqrt(qmat))
  B0curve <- A0N^2 / QN
  kappa <- max(B0curve)
  cfac <- 2 * A0N / QN
  CovAbsAvg <- matrix(0, M, M)
  cc <- outer(grid$cos_a, grid$cos_a)
  cs <- outer(grid$cos_a, grid$sin_a)
  sc <- outer(grid$sin_a, grid$cos_a)
  ss <- outer(grid$sin_a, grid$sin_a)
  for (i in seq_len(n)) {
    qi <- qmat[i, ]
    cross_i <- comp$p11[i] * cc + comp$p12[i] * (cs + sc) + comp$p22[i] * ss
    den_i <- sqrt(outer(qi, qi))
    rho_i <- as_clamp(cross_i / den_i, -1, 1)
    abs_cov_std <- (2 / pi) * (sqrt(pmax(1 - rho_i^2, 0)) + rho_i * asin(rho_i) - 1)
    CovAbsAvg <- CovAbsAvg + den_i * abs_cov_std
  }
  CovAbsAvg <- as_symmetrize(CovAbsAvg / n)
  K <- as_symmetrize(outer(cfac, cfac) * CovAbsAvg)
  drift <- sqrt(n) * (B0curve - kappa)
  draws <- as_simulate_gaussian_max(K, gp_draws, drift = drift, seed = seed)
  list(
    q = 2L,
    G = 2L,
    n = n,
    kappa = kappa,
    grid = grid,
    B0curve = B0curve,
    drift = drift,
    covariance = K,
    draws = draws,
    critical_95 = as.numeric(stats::quantile(draws, 0.95, type = 8, names = FALSE)),
    precision = comp
  )
}

as_h_test_g2_q2 <- function(
    X, Omega, reference = NULL, start_pairs = NULL,
    nstart = AS_KMEANS_NSTART, seed = SEED_SUP
) {
  X <- as.matrix(X)
  n <- nrow(X)
  if (is.null(reference)) reference <- as_h_reference_g2_q2(Omega)
  precision <- if (!is.null(reference$precision)) reference$precision else as_covariance_components(Omega)
  if (is.null(start_pairs)) start_pairs <- as_make_fixed_start_pairs(n, nstart, seed)
  fit <- tryCatch(as_weighted_2means(X, precision, start_pairs), error = function(e) NULL)
  if (is.null(fit)) return(list(p_value = NA_real_, statistic = NA_real_, W = NA_real_, cluster = NULL, valid = FALSE))
  S <- sqrt(n) * (fit$W / n - reference$kappa)
  list(p_value = mc_pvalue(S, reference$draws), statistic = S, W = fit$W, cluster = fit$cluster, valid = TRUE)
}

# ------------------------------------------------------------------------------
# Finite-sample Gaussian Monte Carlo reference laws. These are used only in the
# targeted MC experiment. With fixed known covariance arrays, a single reference
# law is reusable across all outer replications of the same design cell.
# ------------------------------------------------------------------------------

as_mc_common_g2_q2_reference <- function(
    n, B = TARGET_MC_NULL_DRAWS, nstart = TARGET_MC_NSTART,
    seed = SEED_TARGET_MC
) {
  key <- paste("mc_common", n, B, nstart, seed, sep = "_")
  if (exists(key, envir = .as_ref_cache, inherits = FALSE)) return(get(key, envir = .as_ref_cache))
  out <- numeric(B)
  for (b in seq_len(B)) {
    set.seed(seed + b)
    Z <- matrix(stats::rnorm(2L * n), n, 2L)
    fit <- run_multistart_kmeans(Z, 2L, nstart = nstart, seed = SEED_SUP, iter_max = ITER_MAX)
    out[b] <- if (inherits(fit, "kmeans_error")) NA_real_ else between_ss(Z, fit$cluster)
  }
  out <- out[is.finite(out)]
  ans <- list(W = out, critical_95 = as.numeric(stats::quantile(out, 0.95, type = 8, names = FALSE)))
  assign(key, ans, envir = .as_ref_cache)
  ans
}

as_draw_heterogeneous_gaussian <- function(Omega) {
  comp <- as_covariance_components(Omega)
  n <- length(comp$v11)
  z1 <- stats::rnorm(n)
  z2 <- stats::rnorm(n)
  l11 <- sqrt(comp$v11)
  l21 <- comp$v12 / l11
  l22 <- sqrt(pmax(comp$v22 - l21^2, 1e-14))
  cbind(l11 * z1, l21 * z1 + l22 * z2)
}

as_mc_heterogeneous_g2_q2_reference <- function(
    Omega, B = TARGET_MC_NULL_DRAWS, start_pairs = NULL,
    nstart = TARGET_MC_NSTART, seed = SEED_TARGET_MC
) {
  n <- dim(Omega)[1L]
  precision <- as_covariance_components(Omega)
  if (is.null(start_pairs)) start_pairs <- as_make_fixed_start_pairs(n, nstart, SEED_SUP)
  l11 <- sqrt(precision$v11)
  l21 <- precision$v12 / l11
  l22 <- sqrt(pmax(precision$v22 - l21^2, 1e-14))
  out <- numeric(B)
  for (b in seq_len(B)) {
    set.seed(seed + b)
    z1 <- stats::rnorm(n)
    z2 <- stats::rnorm(n)
    X <- cbind(l11 * z1, l21 * z1 + l22 * z2)
    fit <- tryCatch(as_weighted_2means(X, precision, start_pairs), error = function(e) NULL)
    out[b] <- if (is.null(fit)) NA_real_ else fit$W
  }
  out <- out[is.finite(out)]
  list(W = out, critical_95 = as.numeric(stats::quantile(out, 0.95, type = 8, names = FALSE)), start_pairs = start_pairs)
}

# ------------------------------------------------------------------------------
# Per-replication Monte Carlo reference statistics.
#
# These helpers implement the MC test of Section 2.6 literally: for every
# observed sample a fresh set of B Gaussian reference samples is drawn, and the
# SAME clustering routine (same number of starts, same iteration cap, same
# kmeans seed, hence a common deterministic auxiliary randomization xi) is run
# on each of them. Under Gaussian errors with known covariance this gives an
# exact test for every B (Theorem 4).
#
#   n, q, G      sample size, dimension, number of clusters
#   B            number of reference draws
#   nstart       Kmeans starts (same as for the observed statistic)
#   kmeans_seed  seed used inside run_multistart_kmeans (same as observed)
#   draw_seed    base seed for the Gaussian reference samples
#   nu           if not NULL, each reference statistic is divided by an
#                independent chi^2_nu / nu variable (exact MC test with an
#                estimated common scale, Propositions 7 and S.3)
# ------------------------------------------------------------------------------

as_mc_reference_kmeans <- function(
    n, q = 2L, G = 2L, B = COMPARISON_MC_DRAWS,
    nstart = COMPARISON_KMEANS_NSTART, kmeans_seed = SEED_SUP,
    draw_seed = SEED_NULL, nu = NULL, iter_max = ITER_MAX
) {
  out <- numeric(B)
  for (b in seq_len(B)) {
    set.seed(draw_seed + b)
    Z <- matrix(stats::rnorm(n * q), n, q)
    s <- if (is.null(nu)) 1 else stats::rchisq(1L, df = nu) / nu
    fit <- run_multistart_kmeans(Z, G, nstart = nstart, seed = kmeans_seed, iter_max = iter_max)
    out[b] <- if (inherits(fit, "kmeans_error")) NA_real_ else between_ss(Z, fit$cluster) / s
  }
  out
}

# Heterogeneous known covariance array, weighted 2-means (q = 2, G = 2).
as_mc_reference_weighted <- function(
    Omega, precision, start_pairs, B, draw_seed, n_extreme = 4L
) {
  n <- dim(Omega)[1L]
  l11 <- sqrt(precision$v11)
  l21 <- precision$v12 / l11
  l22 <- sqrt(pmax(precision$v22 - l21^2, 1e-14))
  out <- numeric(B)
  for (b in seq_len(B)) {
    set.seed(draw_seed + b)
    z1 <- stats::rnorm(n); z2 <- stats::rnorm(n)
    X <- cbind(l11 * z1, l21 * z1 + l22 * z2)
    fit <- tryCatch(as_weighted_2means(X, precision, start_pairs, n_extreme = n_extreme), error = function(e) NULL)
    out[b] <- if (is.null(fit)) NA_real_ else fit$W
  }
  out
}

# MC p-values for several numbers of draws, using the first B of a longer
# vector of iid reference statistics. Each prefix is itself an iid sample, so
# every reported p-value is that of a genuine MC test with B draws.
mc_pvalues_by_B <- function(statistic, null_statistics, B_grid) {
  vapply(B_grid, function(B) {
    z <- null_statistics[seq_len(B)]
    if (!is.finite(statistic) || anyNA(z)) return(NA_real_)
    (1 + sum(z >= statistic)) / (B + 1)
  }, numeric(1))
}

# ------------------------------------------------------------------------------
# Pivotal q = 2, G = 3 limit: centered equilateral triangle with circumradius
# 3 sqrt(3) / (2 sqrt(2 pi)), rotations over [0, 2 pi / 3) (as Table S.1).
# ------------------------------------------------------------------------------
as_common_q2g3_reference <- function(gp_draws = AS_GP_DRAWS, seed = SEED_AS_GP + 23L, rotations = 240L) {
  key <- paste("common_q2g3", gp_draws, seed, rotations, sep = "_")
  if (exists(key, envir = .as_ref_cache, inherits = FALSE)) return(get(key, envir = .as_ref_cache))
  Erho <- sqrt(pi / 2); Em <- 3 * sqrt(3) / (2 * pi)
  radius <- Erho * Em
  theta <- seq(0, 2 * pi / 3, length.out = rotations + 1L)[-(rotations + 1L)]
  psi <- (seq_len(72000L) - 0.5) * 2 * pi / 72000L
  mfun <- function(t) pmax(cos(psi - t), cos(psi - t - 2 * pi / 3), cos(psi - t - 4 * pi / 3))
  Mpsi <- vapply(theta, mfun, numeric(length(psi)))
  Emm <- crossprod(Mpsi) / length(psi)
  K <- 4 * radius^2 * (2 * Emm - (pi / 2) * Em^2)
  draws <- as_simulate_gaussian_max((K + t(K)) / 2, nsim = gp_draws, seed = seed, chunk = 1000L)
  out <- list(q = 2L, G = 3L, kappa = radius^2, radius = radius, draws = draws,
              critical_95 = as.numeric(stats::quantile(draws, 0.95, type = 8, names = FALSE)))
  assign(key, out, envir = .as_ref_cache)
  out
}
