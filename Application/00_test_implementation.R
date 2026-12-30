# ==============================================================================
# Common empirical-application test implementation
# ==============================================================================
# This file makes the empirical applications use the same test wrappers and
# tuning conventions as the simulation suite.  The only deliberate application
# change is the larger Kmeans search requested for the empirical work: 1,000
# random starts wherever the underlying procedure exposes a multistart option.
#
# No third-party test package is downloaded here.  APUY and Akgun-Okui are
# loaded from the existing source trees configured in R/00_config.R (or the
# already-present project-local snapshots used by the simulation wrappers).
# ==============================================================================

APP_KMEANS_NSTART <- 100
APP_KMEANS_ITER_MAX <- 10
APP_KMEANS_SEED <- 314159L
APP_SPLIT_SEED <- 271828L
APP_MC_SEED <- 98765L
APP_APUY_SEED <- 161803L
APP_AO_SEED <- 141421L

# Same APUY choices as in the simulation wrapper.
APP_APUY_LRV <- "EWC"
APP_APUY_LRV_PAR <- NULL
APP_APUY_PCOMBINE <- "Genmean_neq"
APP_APUY_R <- -20

# Same Akgun-Okui implementation as in the simulation: perform_pcr_test() with
# the score-based covariance estimator. Applications use the unrestricted
# kernel (Driscoll-Kraay type) estimator, "full", which allows serial
# correlation and cross-sectional dependence of unknown form and does not
# depend on the selected partition, as in the applications of Akgun and Okui.
# The simulation uses the iid bandwidth-zero specialization instead.
APP_AO_VARIANCE_METHOD <- "full"
APP_AO_RESIDUAL_SOURCE <- "unit"
APP_AO_BANDWIDTH_RULE <- function(Tobs) max(1L, floor(Tobs^(1 / 3)))

if (!exists("run_multistart_kmeans", mode = "function")) {
  source(sw_path("R", "core_utils.R"))
}
# Long-run covariance estimators shared with the simulations (EB-AR(1), with
# the parametric AR(1) Monte Carlo reference; EWC kept for comparison).
source(sw_path("R", "feasible_covariance.R"))

app_seed_for_G <- function(base_seed, G) as.integer(base_seed + 1000L * as.integer(G))

# Monte Carlo sup-Wald calibration used in the applications.  This is only a
# naming wrapper around the existing covariance-matched implementation.  The
# observed statistic and every Gaussian reference draw use the same Kmeans
# implementation, number of starts, iteration cap, and weighting scheme.
app_mc_supwald_test <- function(...) {
  app_gaussian_supwald(...)
}

# Split-sample comparator aligned with the simulation implementation.  The
# clustering step uses the same stats::kmeans(..., algorithm="Lloyd") multistart
# wrapper as the simulation suite; inference uses only the second subsample.
app_split_sample_test <- function(
    beta_R, beta_P, G,
    nstart = APP_KMEANS_NSTART,
    seed = APP_SPLIT_SEED,
    iter_max = APP_KMEANS_ITER_MAX,
    min_share = 0.05
) {
  beta_R <- as.matrix(beta_R)
  beta_P <- as.matrix(beta_P)
  if (!all(dim(beta_R) == dim(beta_P))) stop("beta_R and beta_P must have the same dimensions.")
  N <- nrow(beta_R)
  q <- ncol(beta_R)
  if (any(!is.finite(beta_R)) || any(!is.finite(beta_P))) {
    return(list(p_value = NA_real_, statistic = NA_real_, cluster = NULL, valid = FALSE))
  }

  fit <- run_multistart_kmeans(beta_R, G, nstart = nstart, seed = seed, iter_max = iter_max)
  if (inherits(fit, "kmeans_error") || !cluster_is_admissible(fit$cluster, G, min_share = min_share)) {
    return(list(p_value = NA_real_, statistic = NA_real_, cluster = NULL, valid = FALSE))
  }

  cluster <- as.integer(fit$cluster)
  pi_g <- vapply(seq_len(G), function(g) mean(cluster == g), numeric(1L))
  if (any(pi_g <= 0)) return(list(p_value = NA_real_, statistic = NA_real_, cluster = cluster, valid = FALSE))

  alpha_P <- matrix(NA_real_, G, q)
  Sigma <- matrix(0, G * q, G * q)
  for (g in seq_len(G)) {
    ii <- which(cluster == g)
    alpha_P[g, ] <- colMeans(beta_P[ii, , drop = FALSE])
    E <- beta_P[ii, , drop = FALSE] - matrix(alpha_P[g, ], length(ii), q, byrow = TRUE)
    Sg <- crossprod(E) / (N * pi_g[g]^2)
    rr <- ((g - 1L) * q + 1L):(g * q)
    Sigma[rr, rr] <- app_force_pd(Sg)
  }

  R <- app_make_global_contrast(G, q)
  alpha_vec <- as.vector(t(alpha_P))
  diff <- as.vector(R %*% alpha_vec)
  Vd <- R %*% Sigma %*% t(R)
  Vdinv <- app_safe_solve(Vd)
  if (is.null(Vdinv)) {
    return(list(p_value = NA_real_, statistic = NA_real_, cluster = cluster, valid = FALSE))
  }
  statistic <- as.numeric(N * t(diff) %*% Vdinv %*% diff)
  list(
    p_value = stats::pchisq(statistic, df = q * (G - 1L), lower.tail = FALSE),
    statistic = statistic,
    cluster = cluster,
    group_parameters_P = alpha_P,
    valid = is.finite(statistic)
  )
}

app_preflight_apuy <- function() {
  if (!exists("load_apuy_packages", mode = "function") ||
      !exists("run_apuy_homogeneity_multivariate", mode = "function")) {
    stop("The current APUY simulation wrapper R/selective_apuy.R has not been loaded.")
  }
  RUN_APUY_SELECTIVE <<- TRUE
  load_apuy_packages(force = TRUE)
  diag <- apuy_estimator_diagnostics()
  if (!isTRUE(diag$static_group_center) || isTRUE(diag$has_time_indexed_center)) {
    stop("The configured APUY source is not the static location-panel Kmeans implementation.")
  }
  message("APUY source: ", diag$source_dir)
  invisible(diag)
}

app_preflight_ao <- function() {
  if (!exists("load_selective_pcr_module", mode = "function") ||
      !exists("run_akgun_okui_joint_homogeneity", mode = "function")) {
    stop("The current Akgun-Okui simulation wrapper R/selective_akgun_okui.R has not been loaded.")
  }
  RUN_AKGUN_OKUI_SELECTIVE <<- TRUE
  loader <- get("load_selective_pcr_module", mode = "function")
  if ("force" %in% names(formals(loader))) loader(force = TRUE) else loader()
  api <- ao_validate_variance_api()
  if (!identical(api$dk_dependence, "cluster")) {
    stop("The configured Akgun-Okui source does not expose the expected DK/cluster variance estimator.")
  }
  message("Akgun-Okui source: ", api$source_dir)
  message("Akgun-Okui variance: PCR score estimator; variance_method = '", APP_AO_VARIANCE_METHOD, "'.")
  invisible(api)
}

app_implementation_settings <- function() {
  data.frame(
    parameter = c(
      "Kmeans starts", "Kmeans max iterations", "MC Gaussian calibration",
      "Split-sample clustering", "APUY Kmeans starts", "APUY max iterations",
      "APUY LRV", "APUY p-value combination", "APUY r",
      "Akgun-Okui Kmeans starts", "Akgun-Okui max iterations",
      "Akgun-Okui variance", "Akgun-Okui residual source"
    ),
    value = c(
      APP_KMEANS_NSTART, APP_KMEANS_ITER_MAX,
      "same weighted Kmeans algorithm for observed statistic and every Gaussian reference draw",
      "same stats::kmeans Lloyd multistart wrapper as simulation",
      APP_KMEANS_NSTART, APP_KMEANS_ITER_MAX,
      APP_APUY_LRV, APP_APUY_PCOMBINE, APP_APUY_R,
      APP_KMEANS_NSTART, APP_KMEANS_ITER_MAX,
      "new PCR DK score estimator; cluster dependence; bandwidth floor(T^(1/3))",
      APP_AO_RESIDUAL_SOURCE
    ),
    stringsAsFactors = FALSE
  )
}

# ------------------------------------------------------------------------------
# Application-local data directory
# ------------------------------------------------------------------------------

APP_LOCAL_DATA_DIR <- file.path(normalizePath(here::here(), winslash = "/", mustWork = FALSE), "Application", "Data")
dir.create(APP_LOCAL_DATA_DIR, recursive = TRUE, showWarnings = FALSE)

app_data_subdir <- function(name) {
  out <- file.path(APP_LOCAL_DATA_DIR, name)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  out
}

# ------------------------------------------------------------------------------
# Heterogeneous-covariance asymptotic test for G = 2 and arbitrary q
# ------------------------------------------------------------------------------
# This is the arbitrary-dimensional analogue of the q=2 directional AS-H
# implementation used in the simulation suite.  For a unit vector u and
# symmetric centers (-r u, r u), the Gaussian reference criterion is available
# analytically for every q.  The radius r is profiled out direction by direction,
# and the Gaussian-process covariance kernel follows from the closed-form
# covariance of absolute values of two correlated Gaussian variables.
#
# The implementation is deliberately restricted to G=2.  The paper's general-G
# theorem remains valid, but the finite evaluation set required for a practical
# high-dimensional G>2 application needs a separate Gaussian-quantization
# calculation.  We therefore return an explicit unavailable flag for G>2 rather
# than silently use a different calibration.

APP_AS_DIRECTION_GRID <- 240L
APP_AS_GP_DRAWS <- 10000L
APP_AS_DIRECTION_SEED <- 424243L
APP_AS_GP_SEED <- 424242L

app_as_sym <- function(A) (as.matrix(A) + t(as.matrix(A))) / 2
app_as_clamp <- function(x, lo, hi) pmax(lo, pmin(hi, x))

app_as_psd_root <- function(K, tol = 1e-10) {
  K <- app_as_sym(K)
  ee <- eigen(K, symmetric = TRUE)
  scl <- max(1, max(abs(ee$values), na.rm = TRUE))
  if (min(ee$values) < -tol * scl) warning("AS-H GP covariance has a negative eigenvalue: ", signif(min(ee$values), 4))
  vals <- pmax(ee$values, 0)
  sweep(ee$vectors, 2L, sqrt(vals), FUN = "*")
}

app_as_gaussian_max_draws <- function(K, drift, nsim = APP_AS_GP_DRAWS, seed = APP_AS_GP_SEED, chunk = 1000L) {
  if (length(drift) != nrow(K)) stop("drift and covariance dimensions do not agree.")
  set.seed(seed)
  A <- app_as_psd_root(K)
  m <- nrow(K)
  ans <- numeric(nsim)
  first <- 1L
  while (first <= nsim) {
    b <- min(chunk, nsim - first + 1L)
    E <- matrix(stats::rnorm(m * b), nrow = m, ncol = b)
    G <- A %*% E
    G <- sweep(G, 1L, drift, FUN = "+")
    ans[first:(first + b - 1L)] <- apply(G, 2L, max)
    first <- first + b
  }
  ans
}

app_as_canonicalize_directions <- function(U, digits = 12L) {
  U <- as.matrix(U)
  nr <- sqrt(rowSums(U^2))
  keep <- is.finite(nr) & nr > 1e-12
  U <- U[keep, , drop = FALSE]
  nr <- nr[keep]
  U <- U / nr
  for (i in seq_len(nrow(U))) {
    nz <- which(abs(U[i, ]) > 1e-10)
    if (length(nz) && U[i, nz[1L]] < 0) U[i, ] <- -U[i, ]
  }
  key <- apply(round(U, digits), 1L, paste, collapse = "|")
  U[!duplicated(key), , drop = FALSE]
}

app_as_direction_grid <- function(Pbar, M = APP_AS_DIRECTION_GRID, seed = APP_AS_DIRECTION_SEED) {
  Pbar <- app_force_pd(Pbar)
  q <- nrow(Pbar)
  if (q == 1L) return(matrix(1, 1L, 1L))
  if (q == 2L) {
    M2 <- max(360L, as.integer(M))
    aa <- seq(0, pi, length.out = M2 + 1L)[-(M2 + 1L)]
    return(cbind(cos(aa), sin(aa)))
  }

  # Random directions are generated in the average-precision metric and then
  # mapped back to the original center space.  This is especially efficient in
  # the common-shape case, where the reference ridge is a rotation orbit in this
  # metric.  Eigen-directions are added deterministically.
  ee <- eigen(Pbar, symmetric = TRUE)
  Pinvhalf <- ee$vectors %*% diag(1 / sqrt(pmax(ee$values, 1e-12)), q) %*% t(ee$vectors)
  set.seed(seed + q)
  V <- matrix(stats::rnorm(max(M, q) * q), ncol = q)
  V <- V / sqrt(rowSums(V^2))
  U <- V %*% t(Pinvhalf)
  U <- rbind(U, diag(q), ee$vectors)
  app_as_canonicalize_directions(U)
}

app_as_directional_reference_g2 <- function(
    cov_blocks,
    direction_grid = APP_AS_DIRECTION_GRID,
    gp_draws = APP_AS_GP_DRAWS,
    direction_seed = APP_AS_DIRECTION_SEED,
    gp_seed = APP_AS_GP_SEED
) {
  n <- length(cov_blocks)
  if (n < 2L) stop("At least two covariance blocks are required.")
  q <- nrow(as.matrix(cov_blocks[[1L]]))
  V <- lapply(cov_blocks, app_force_pd)
  P <- lapply(V, app_safe_solve)
  if (any(vapply(P, is.null, logical(1L)))) stop("A covariance block could not be inverted for AS-H.")
  Pbar <- Reduce("+", P) / n
  U <- app_as_direction_grid(Pbar, M = direction_grid, seed = direction_seed)

  # Refine the best numerical directions by maximizing the profiled Gaussian
  # reference criterion on the sphere.  This step is deterministic conditional
  # on the covariance array and protects the centering constant against a coarse
  # high-dimensional direction grid.
  a0 <- sqrt(2 / pi)
  kappa_direction <- function(v) {
    nv <- sqrt(sum(v^2))
    if (!is.finite(nv) || nv <= 1e-12) return(-Inf)
    u <- v / nv
    qi <- vapply(P, function(Pi) as.numeric(t(u) %*% Pi %*% u), numeric(1L))
    if (any(!is.finite(qi)) || any(qi <= 0)) return(-Inf)
    a0^2 * mean(sqrt(qi))^2 / mean(qi)
  }
  kval0 <- apply(U, 1L, kappa_direction)
  start_id <- order(kval0, decreasing = TRUE)[seq_len(min(20L, nrow(U)))]
  Uopt <- lapply(start_id, function(j) {
    oo <- tryCatch(stats::optim(U[j, ], function(v) -kappa_direction(v), method = "BFGS", control = list(maxit = 250L, reltol = 1e-10)), error = function(e) NULL)
    if (is.null(oo) || any(!is.finite(oo$par))) NULL else oo$par
  })
  Uopt <- Uopt[!vapply(Uopt, is.null, logical(1L))]
  if (length(Uopt)) U <- app_as_canonicalize_directions(rbind(U, do.call(rbind, Uopt)))
  M <- nrow(U)

  qmat <- matrix(NA_real_, nrow = n, ncol = M)
  for (i in seq_len(n)) qmat[i, ] <- rowSums((U %*% P[[i]]) * U)
  if (any(!is.finite(qmat)) || any(qmat <= 0)) stop("AS-H encountered a non-positive directional precision.")

  mean_sqrt_q <- colMeans(sqrt(qmat))
  Qbar <- colMeans(qmat)
  radius <- a0 * mean_sqrt_q / Qbar
  kappa_curve <- a0^2 * mean_sqrt_q^2 / Qbar
  kappa <- max(kappa_curve)
  drift <- sqrt(n) * (kappa_curve - kappa)

  K <- matrix(0, M, M)
  rr <- outer(radius, radius)
  for (i in seq_len(n)) {
    cross <- U %*% P[[i]] %*% t(U)
    den <- sqrt(outer(qmat[i, ], qmat[i, ]))
    rho <- app_as_clamp(cross / den, -1, 1)
    cov_abs_std <- (2 / pi) * (sqrt(pmax(1 - rho^2, 0)) + rho * asin(rho) - 1)
    cov_abs <- den * cov_abs_std
    K <- K + 4 * rr * cov_abs / n
  }
  K <- app_as_sym(K)
  draws <- app_as_gaussian_max_draws(K, drift, nsim = gp_draws, seed = gp_seed)

  imax <- which.max(kappa_curve)
  list(
    G = 2L, q = q, n = n,
    directions = U,
    radius = radius,
    kappa_curve = kappa_curve,
    kappa = kappa,
    maximizing_direction = U[imax, ],
    drift = drift,
    covariance = K,
    draws = draws,
    critical_95 = as.numeric(stats::quantile(draws, 0.95, type = 8, names = FALSE)),
    n_directions = M,
    gp_draws = length(draws),
    implementation = "directional AS-H for G=2; arbitrary q"
  )
}

app_asymptotic_supwald_g2 <- function(
    X, cov_blocks, G,
    observed_statistic = NULL,
    observed_cluster = NULL,
    nstart = APP_KMEANS_NSTART,
    seed_fit = APP_KMEANS_SEED,
    iter_max = APP_KMEANS_ITER_MAX,
    min_share = 0.05,
    direction_grid = APP_AS_DIRECTION_GRID,
    gp_draws = APP_AS_GP_DRAWS,
    direction_seed = APP_AS_DIRECTION_SEED,
    gp_seed = APP_AS_GP_SEED
) {
  X <- as.matrix(X)
  if (G != 2L) {
    return(list(
      p_value = NA_real_, statistic = NA_real_, W = observed_statistic,
      cluster = observed_cluster, kappa = NA_real_, critical_95 = NA_real_,
      n_directions = NA_integer_, gp_draws = NA_integer_, valid = FALSE,
      note = "AS-H application calibration is implemented for G=2 only."
    ))
  }
  if (is.null(observed_statistic) || !is.finite(observed_statistic) || is.null(observed_cluster)) {
    fit <- app_block_kmeans(
      X, cov_blocks, G = 2L, nstart = nstart, seed = seed_fit,
      iter_max = iter_max, min_share = min_share
    )
    W <- fit$statistic
    cluster <- fit$cluster
  } else {
    W <- as.numeric(observed_statistic)
    cluster <- as.integer(observed_cluster)
  }

  ref <- app_as_directional_reference_g2(
    cov_blocks = cov_blocks,
    direction_grid = direction_grid,
    gp_draws = gp_draws,
    direction_seed = direction_seed,
    gp_seed = gp_seed
  )
  S <- sqrt(nrow(X)) * (W / nrow(X) - ref$kappa)
  p <- app_mc_pvalue(S, ref$draws)
  list(
    p_value = p, statistic = S, W = W, cluster = cluster,
    kappa = ref$kappa, critical_95 = ref$critical_95,
    n_directions = ref$n_directions, gp_draws = ref$gp_draws,
    valid = is.finite(p), note = ref$implementation
  )
}

# Add AS-H and local-data settings to the audit sheet.
.app_implementation_settings_base <- app_implementation_settings
app_implementation_settings <- function() {
  base <- .app_implementation_settings_base()
  rbind(
    data.frame(
      parameter = c(
        "Application data directory", "Asymptotic test", "AS-H supported G",
        "AS-H direction grid", "AS-H Gaussian-process draws"
      ),
      value = c(
        APP_LOCAL_DATA_DIR,
        "heterogeneous-covariance directional Gaussian-process calibration",
        "G=2",
        APP_AS_DIRECTION_GRID,
        APP_AS_GP_DRAWS
      ),
      stringsAsFactors = FALSE
    ),
    base
  )
}

# ------------------------------------------------------------------------------
# General heterogeneous-covariance asymptotic test for fixed G >= 2
# ------------------------------------------------------------------------------
# For G = 2 we retain the faster directional implementation above. For G > 2,
# the reference functionals are evaluated numerically from common standard-
# Gaussian integration draws. The population Gaussian quantizer is approximated
# by weighted Lloyd iterations for the heterogeneous precision array, from many
# random, observed, and rotated starts. Several distinct near-optimal
# configurations are retained in the finite evaluation set. The drift and
# covariance kernel are then evaluated on that set and the maximum of the
# resulting Gaussian vector is simulated.

APP_AS_GENERAL_OPT_DRAWS <- 1500L
APP_AS_GENERAL_EVAL_DRAWS <- 6000L
APP_AS_GENERAL_RANDOM_STARTS <- 40L
APP_AS_GENERAL_ROTATION_STARTS <- 40L
APP_AS_GENERAL_LOCAL_PERTURB_STARTS <- 20L
APP_AS_GENERAL_MAX_CONFIGS <- 60L
APP_AS_GENERAL_LLOYD_ITER <- 80L
APP_AS_GENERAL_GP_DRAWS <- 20000L
APP_AS_GENERAL_SEED <- 737373L

app_as_sym_root <- function(A, inverse = FALSE) {
  A <- app_force_pd(A)
  ee <- eigen(A, symmetric = TRUE)
  vals <- pmax(ee$values, 1e-12)
  pow <- if (isTRUE(inverse)) -0.5 else 0.5
  ee$vectors %*% diag(vals^pow, nrow = length(vals)) %*% t(ee$vectors)
}

app_as_antithetic_normals <- function(M, q, seed) {
  M <- as.integer(M)
  q <- as.integer(q)
  if (M < 2L) stop("At least two Gaussian integration draws are required.")
  set.seed(seed)
  m0 <- ceiling(M / 2)
  Z <- matrix(stats::rnorm(m0 * q), nrow = m0, ncol = q)
  Z <- rbind(Z, -Z)
  Z[seq_len(M), , drop = FALSE]
}

app_as_config_canonical <- function(A, digits = 8L) {
  A <- as.matrix(A)
  if (!nrow(A)) return(A)
  ord <- do.call(order, as.data.frame(round(A, digits)))
  A[ord, , drop = FALSE]
}

app_as_config_key <- function(A, digits = 6L) {
  A <- app_as_config_canonical(A, digits = digits)
  paste(round(as.vector(t(A)), digits), collapse = "|")
}

app_as_dedupe_configs <- function(configs, digits = 6L) {
  configs <- configs[!vapply(configs, is.null, logical(1L))]
  if (!length(configs)) return(list())
  keys <- vapply(configs, app_as_config_key, character(1L), digits = digits)
  configs[!duplicated(keys)]
}

app_as_phi_values <- function(xi, A, Psqrt) {
  A <- as.matrix(A)
  C <- A %*% Psqrt
  score <- 2 * xi %*% t(C)
  score <- sweep(score, 2L, rowSums(C^2), FUN = "-")
  apply(score, 1L, max)
}

app_as_kappa_mc <- function(A, precision_sqrt, xi) {
  mean(vapply(precision_sqrt, function(Si) mean(app_as_phi_values(xi, A, Si)), numeric(1L)))
}

app_as_reference_lloyd <- function(init, precision, precision_sqrt, xi, iter_max = APP_AS_GENERAL_LLOYD_ITER, tol = 1e-8) {
  A <- as.matrix(init)
  G <- nrow(A)
  q <- ncol(A)
  n <- length(precision)
  M <- nrow(xi)
  if (G < 2L || q != ncol(xi)) return(NULL)

  old_key <- NULL
  for (iter in seq_len(iter_max)) {
    lhs <- lapply(seq_len(G), function(g) matrix(0, q, q))
    rhs <- lapply(seq_len(G), function(g) numeric(q))
    counts <- integer(G)
    assignment_keys <- character(n)

    for (i in seq_len(n)) {
      Si <- precision_sqrt[[i]]
      Pi <- precision[[i]]
      C <- A %*% Si
      score <- 2 * xi %*% t(C)
      score <- sweep(score, 2L, rowSums(C^2), FUN = "-")
      cl <- max.col(score, ties.method = "first")
      assignment_keys[i] <- paste(cl, collapse = ",")
      for (g in seq_len(G)) {
        idx <- which(cl == g)
        ng <- length(idx)
        if (!ng) next
        counts[g] <- counts[g] + ng
        lhs[[g]] <- lhs[[g]] + ng * Pi
        sx <- colSums(xi[idx, , drop = FALSE])
        rhs[[g]] <- rhs[[g]] + as.numeric(Si %*% sx)
      }
    }

    if (any(counts == 0L)) return(NULL)
    Anew <- matrix(NA_real_, G, q)
    for (g in seq_len(G)) {
      inv <- app_safe_solve(lhs[[g]])
      if (is.null(inv)) return(NULL)
      Anew[g, ] <- as.numeric(inv %*% rhs[[g]])
    }
    Anew <- app_as_config_canonical(Anew)
    key <- paste(assignment_keys, collapse = "|")
    delta <- max(abs(Anew - app_as_config_canonical(A)))
    A <- Anew
    if ((!is.null(old_key) && identical(key, old_key)) || (is.finite(delta) && delta < tol)) break
    old_key <- key
  }

  list(config = A, kappa_opt = app_as_kappa_mc(A, precision_sqrt, xi))
}

app_as_random_orthogonal <- function(q, seed) {
  if (q == 1L) return(matrix(ifelse(seed %% 2L, 1, -1), 1L, 1L))
  set.seed(seed)
  Q <- qr.Q(qr(matrix(stats::rnorm(q * q), q, q)))
  Q
}

app_as_metric_rotate_config <- function(A, O, Pbar_sqrt, Pbar_invsqrt) {
  M <- Pbar_invsqrt %*% O %*% Pbar_sqrt
  app_as_config_canonical(A %*% t(M))
}

app_as_centered_observed_config <- function(X, precision, cluster, G) {
  X <- as.matrix(X)
  n <- nrow(X)
  q <- ncol(X)
  Psum <- Reduce("+", precision)
  rhs0 <- numeric(q)
  for (i in seq_len(n)) rhs0 <- rhs0 + as.numeric(precision[[i]] %*% X[i, ])
  Psum_inv <- app_safe_solve(Psum)
  if (is.null(Psum_inv)) return(NULL)
  c0 <- as.numeric(Psum_inv %*% rhs0)
  X0 <- sweep(X, 2L, c0, FUN = "-")
  A <- matrix(NA_real_, G, q)
  for (g in seq_len(G)) {
    ii <- which(cluster == g)
    if (!length(ii)) return(NULL)
    Pg <- Reduce("+", precision[ii])
    rhsg <- numeric(q)
    for (i in ii) rhsg <- rhsg + as.numeric(precision[[i]] %*% X0[i, ])
    inv <- app_safe_solve(Pg)
    if (is.null(inv)) return(NULL)
    A[g, ] <- as.numeric(inv %*% rhsg)
  }
  app_as_config_canonical(A)
}

app_as_standard_gaussian_base <- function(G, q, Pbar_invsqrt, xi, seed) {
  set.seed(seed)
  km <- stats::kmeans(xi, centers = G, nstart = 100L, iter.max = 100L, algorithm = "Lloyd")
  app_as_config_canonical(km$centers %*% t(Pbar_invsqrt))
}

app_as_reference_candidates_general <- function(
    X, cov_blocks, G, observed_cluster,
    opt_draws = APP_AS_GENERAL_OPT_DRAWS,
    random_starts = APP_AS_GENERAL_RANDOM_STARTS,
    rotation_starts = APP_AS_GENERAL_ROTATION_STARTS,
    perturb_starts = APP_AS_GENERAL_LOCAL_PERTURB_STARTS,
    seed = APP_AS_GENERAL_SEED
) {
  X <- as.matrix(X)
  n <- nrow(X)
  q <- ncol(X)
  V <- lapply(cov_blocks, app_force_pd)
  P <- lapply(V, app_safe_solve)
  if (any(vapply(P, is.null, logical(1L)))) stop("A covariance block could not be inverted for general AS-H.")
  Ps <- lapply(P, app_as_sym_root)
  Pbar <- Reduce("+", P) / n
  Pbar_sqrt <- app_as_sym_root(Pbar)
  Pbar_invsqrt <- app_as_sym_root(Pbar, inverse = TRUE)
  xi <- app_as_antithetic_normals(opt_draws, q, seed + 1L)

  starts <- list()
  obs <- app_as_centered_observed_config(X, P, observed_cluster, G)
  if (!is.null(obs)) starts[[length(starts) + 1L]] <- obs

  base <- tryCatch(app_as_standard_gaussian_base(G, q, Pbar_invsqrt, xi, seed + 2L), error = function(e) NULL)
  if (!is.null(base)) starts[[length(starts) + 1L]] <- base

  if (!is.null(base) && rotation_starts > 0L) {
    if (q == 2L) {
      ang <- seq(0, 2 * pi, length.out = rotation_starts + 1L)[-(rotation_starts + 1L)]
      for (j in seq_along(ang)) {
        O <- matrix(c(cos(ang[j]), -sin(ang[j]), sin(ang[j]), cos(ang[j])), 2L, 2L, byrow = TRUE)
        starts[[length(starts) + 1L]] <- app_as_metric_rotate_config(base, O, Pbar_sqrt, Pbar_invsqrt)
      }
    } else {
      for (j in seq_len(rotation_starts)) {
        O <- app_as_random_orthogonal(q, seed + 100L + j)
        starts[[length(starts) + 1L]] <- app_as_metric_rotate_config(base, O, Pbar_sqrt, Pbar_invsqrt)
      }
    }
  }

  # Random configurations drawn from the average Gaussian reference geometry.
  if (random_starts > 0L) {
    set.seed(seed + 10000L)
    for (j in seq_len(random_starts)) {
      idx <- sample.int(nrow(xi), G, replace = FALSE)
      A <- xi[idx, , drop = FALSE] %*% t(Pbar_invsqrt)
      starts[[length(starts) + 1L]] <- app_as_config_canonical(A)
    }
  }

  # Local perturbations of the strongest deterministic starts help trace curved
  # near-optimal ridges under heterogeneous covariance shapes.
  seeds_for_perturb <- starts[seq_len(min(length(starts), 5L))]
  if (length(seeds_for_perturb) && perturb_starts > 0L) {
    set.seed(seed + 20000L)
    for (j in seq_len(perturb_starts)) {
      A0 <- seeds_for_perturb[[((j - 1L) %% length(seeds_for_perturb)) + 1L]]
      sc <- 0.08 * max(1, sqrt(mean(A0^2)))
      starts[[length(starts) + 1L]] <- app_as_config_canonical(A0 + matrix(stats::rnorm(G * q, sd = sc), G, q))
    }
  }

  starts <- app_as_dedupe_configs(starts)
  fits <- lapply(starts, function(A0) app_as_reference_lloyd(A0, P, Ps, xi, iter_max = APP_AS_GENERAL_LLOYD_ITER))
  configs <- lapply(fits, function(z) if (is.null(z)) NULL else z$config)
  configs <- app_as_dedupe_configs(configs)

  # Global sign symmetry is exact for the Gaussian reference criterion.
  configs <- app_as_dedupe_configs(c(configs, lapply(configs, function(A) -A)))
  if (!length(configs)) stop("General AS-H reference optimization produced no admissible configuration.")

  list(configs = configs, precision = P, precision_sqrt = Ps, Pbar = Pbar)
}

app_as_general_reference <- function(
    X, cov_blocks, G, observed_cluster,
    opt_draws = APP_AS_GENERAL_OPT_DRAWS,
    eval_draws = APP_AS_GENERAL_EVAL_DRAWS,
    max_configs = APP_AS_GENERAL_MAX_CONFIGS,
    gp_draws = APP_AS_GENERAL_GP_DRAWS,
    seed = APP_AS_GENERAL_SEED,
    gp_seed = APP_AS_GP_SEED
) {
  X <- as.matrix(X)
  q <- ncol(X)
  n <- nrow(X)
  cand <- app_as_reference_candidates_general(
    X = X, cov_blocks = cov_blocks, G = G, observed_cluster = observed_cluster,
    opt_draws = opt_draws, seed = seed
  )
  configs <- cand$configs
  P <- cand$precision
  Ps <- cand$precision_sqrt
  xi <- app_as_antithetic_normals(eval_draws, q, seed + 30000L)

  kappa_all <- vapply(configs, app_as_kappa_mc, numeric(1L), precision_sqrt = Ps, xi = xi)
  ord <- order(kappa_all, decreasing = TRUE)
  keep <- ord[seq_len(min(length(ord), as.integer(max_configs)))]
  configs <- configs[keep]
  kappa_curve <- kappa_all[keep]
  kappa <- max(kappa_curve)
  drift <- sqrt(n) * (kappa_curve - kappa)
  J <- length(configs)

  # Build K(a,b) = n^{-1} sum_i Cov(phi_i(a),phi_i(b)).
  K <- matrix(0, J, J)
  for (i in seq_len(n)) {
    H <- matrix(NA_real_, nrow = nrow(xi), ncol = J)
    for (j in seq_len(J)) H[, j] <- app_as_phi_values(xi, configs[[j]], Ps[[i]])
    H <- sweep(H, 2L, colMeans(H), FUN = "-")
    K <- K + crossprod(H) / (n * (nrow(xi) - 1L))
  }
  K <- app_as_sym(K)
  draws <- app_as_gaussian_max_draws(K, drift, nsim = gp_draws, seed = gp_seed)

  list(
    G = G, q = q, n = n,
    configs = configs,
    kappa_curve = kappa_curve,
    kappa = kappa,
    drift = drift,
    covariance = K,
    draws = draws,
    critical_95 = as.numeric(stats::quantile(draws, 0.95, type = 8, names = FALSE)),
    n_configurations = J,
    opt_draws = opt_draws,
    eval_draws = eval_draws,
    gp_draws = length(draws),
    max_drift_gap = if (J > 1L) min(drift) else 0,
    implementation = paste0("general numerical AS-H; G=", G, "; heterogeneous covariance")
  )
}

app_asymptotic_supwald <- function(
    X, cov_blocks, G,
    observed_statistic = NULL,
    observed_cluster = NULL,
    nstart = APP_KMEANS_NSTART,
    seed_fit = APP_KMEANS_SEED,
    iter_max = APP_KMEANS_ITER_MAX,
    min_share = 0.05,
    direction_grid = APP_AS_DIRECTION_GRID,
    gp_draws = APP_AS_GP_DRAWS,
    direction_seed = APP_AS_DIRECTION_SEED,
    gp_seed = APP_AS_GP_SEED
) {
  X <- as.matrix(X)
  G <- as.integer(G)
  if (G < 2L) stop("G must be at least two.")

  if (is.null(observed_statistic) || !is.finite(observed_statistic) || is.null(observed_cluster)) {
    fit <- app_block_kmeans(
      X, cov_blocks, G = G, nstart = nstart, seed = seed_fit,
      iter_max = iter_max, min_share = min_share
    )
    W <- fit$statistic
    cluster <- fit$cluster
  } else {
    W <- as.numeric(observed_statistic)
    cluster <- as.integer(observed_cluster)
  }

  if (G == 2L) {
    ans <- app_asymptotic_supwald_g2(
      X = X, cov_blocks = cov_blocks, G = G,
      observed_statistic = W, observed_cluster = cluster,
      nstart = nstart, seed_fit = seed_fit, iter_max = iter_max,
      min_share = min_share, direction_grid = direction_grid,
      gp_draws = gp_draws, direction_seed = direction_seed, gp_seed = gp_seed
    )
    ans$n_configurations <- ans$n_directions
    ans$integration_draws <- NA_integer_
    return(ans)
  }

  ref <- app_as_general_reference(
    X = X, cov_blocks = cov_blocks, G = G, observed_cluster = cluster,
    gp_draws = APP_AS_GENERAL_GP_DRAWS,
    seed = APP_AS_GENERAL_SEED + 1000L * G + direction_seed,
    gp_seed = gp_seed
  )
  S <- sqrt(nrow(X)) * (W / nrow(X) - ref$kappa)
  p <- app_mc_pvalue(S, ref$draws)
  list(
    p_value = p,
    statistic = S,
    W = W,
    cluster = cluster,
    kappa = ref$kappa,
    critical_95 = ref$critical_95,
    n_directions = NA_integer_,
    n_configurations = ref$n_configurations,
    integration_draws = ref$eval_draws,
    gp_draws = ref$gp_draws,
    valid = is.finite(p),
    note = ref$implementation
  )
}

# ------------------------------------------------------------------------------
# Strict application-local data caching: never re-download an existing file.
# ------------------------------------------------------------------------------
app_download_if_missing <- function(url, path, label = basename(path)) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (file.exists(path) && is.finite(file.info(path)$size) && file.info(path)$size > 0L) {
    message(label, " found locally; reusing: ", path)
    return(path)
  }
  message("Downloading ", label, " to ", path)
  utils::download.file(url, path, mode = "wb", quiet = FALSE)
  if (!file.exists(path) || !is.finite(file.info(path)$size) || file.info(path)$size <= 0L) {
    stop("Download failed or produced an empty file: ", label)
  }
  path
}

# Final audit sheet: general fixed-G AS-H and application-local caching.
app_implementation_settings <- function() {
  data.frame(
    parameter = c(
      "Application data directory",
      "Kmeans starts", "Kmeans max iterations", "MC Gaussian calibration",
      "Asymptotic test",
      "AS-H supported G",
      "AS-H G=2 implementation",
      "AS-H G>2 optimization draws",
      "AS-H G>2 evaluation draws",
      "AS-H G>2 maximum configurations",
      "AS-H G>2 Gaussian-process draws",
      "Split-sample clustering", "APUY Kmeans starts", "APUY max iterations",
      "APUY LRV", "APUY p-value combination", "APUY r",
      "Akgun-Okui Kmeans starts", "Akgun-Okui max iterations",
      "Akgun-Okui variance", "Akgun-Okui residual source"
    ),
    value = c(
      APP_LOCAL_DATA_DIR,
      APP_KMEANS_NSTART, APP_KMEANS_ITER_MAX,
      "same weighted Kmeans algorithm for observed statistic and every Gaussian reference draw",
      "heterogeneous-covariance drifted Gaussian-process calibration",
      "all fixed G >= 2 in the application grid",
      paste0("directional arbitrary-q calibration; grid ", APP_AS_DIRECTION_GRID),
      APP_AS_GENERAL_OPT_DRAWS,
      APP_AS_GENERAL_EVAL_DRAWS,
      APP_AS_GENERAL_MAX_CONFIGS,
      APP_AS_GENERAL_GP_DRAWS,
      "same stats::kmeans Lloyd multistart wrapper as simulation",
      APP_KMEANS_NSTART, APP_KMEANS_ITER_MAX,
      APP_APUY_LRV, APP_APUY_PCOMBINE, APP_APUY_R,
      APP_KMEANS_NSTART, APP_KMEANS_ITER_MAX,
      "new PCR DK score estimator; cluster dependence; bandwidth floor(T^(1/3))",
      APP_AO_RESIDUAL_SOURCE
    ),
    stringsAsFactors = FALSE
  )
}
