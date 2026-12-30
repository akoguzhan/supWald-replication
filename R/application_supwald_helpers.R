# ==============================================================================
# Shared helpers for the empirical applications of the post-Kmeans sup-Wald test
# ==============================================================================

options(stringsAsFactors = FALSE)

app_install_if_missing <- function(packages) {
  for (pkg in packages) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      install.packages(pkg, repos = "https://cloud.r-project.org")
    }
  }
  invisible(TRUE)
}

app_safe_solve <- function(A, tol = 1e-10) {
  A <- as.matrix(A)
  out <- tryCatch(solve(A), error = function(e) NULL)
  if (is.null(out)) {
    if (!requireNamespace("MASS", quietly = TRUE)) {
      install.packages("MASS", repos = "https://cloud.r-project.org")
    }
    out <- tryCatch(MASS::ginv(A, tol = tol), error = function(e) NULL)
  }
  out
}

app_force_pd <- function(A, eigen_floor = 1e-8) {
  A <- as.matrix(A)
  A <- (A + t(A)) / 2
  ee <- eigen(A, symmetric = TRUE)
  ref <- max(1, max(abs(ee$values), na.rm = TRUE))
  val <- pmax(ee$values, eigen_floor * ref)
  ee$vectors %*% diag(val, nrow = length(val)) %*% t(ee$vectors)
}

app_matrix_sqrt_pd <- function(A) {
  A <- app_force_pd(A)
  ee <- eigen(A, symmetric = TRUE)
  ee$vectors %*% diag(sqrt(pmax(ee$values, 0)), nrow = nrow(A))
}

app_mc_pvalue <- function(statistic, null_statistics) {
  z <- null_statistics[is.finite(null_statistics)]
  if (!is.finite(statistic) || length(z) == 0L) return(NA_real_)
  (1 + sum(z >= statistic)) / (length(z) + 1)
}

app_parallel_map <- function(X, FUN, ..., label = "Gaussian calibration") {
  if (exists("sw_parallel_lapply", mode = "function")) {
    return(sw_parallel_lapply(X, FUN, ..., label = label, future_seed = TRUE))
  }
  lapply(X, FUN, ...)
}

app_cluster_is_admissible <- function(cluster, G, min_share = 0.05) {
  if (length(cluster) == 0L || anyNA(cluster) || length(unique(cluster)) != G) {
    return(FALSE)
  }
  tab <- tabulate(as.integer(cluster), nbins = G)
  all(tab > 0L) && all(tab / length(cluster) >= min_share)
}

app_make_global_contrast <- function(G, q) {
  R <- matrix(0, nrow = q * (G - 1L), ncol = q * G)
  for (g in seq_len(G - 1L)) {
    rr <- ((g - 1L) * q + 1L):(g * q)
    cc_g <- ((g - 1L) * q + 1L):(g * q)
    cc_G <- ((G - 1L) * q + 1L):(G * q)
    R[rr, cc_g] <- diag(q)
    R[rr, cc_G] <- -diag(q)
  }
  R
}

# ------------------------------------------------------------------------------
# Kmeans++ initialization and ordinary multistart Lloyd Kmeans
# ------------------------------------------------------------------------------

app_kmeanspp_centers <- function(X, G) {
  X <- as.matrix(X)
  n <- nrow(X)
  if (G < 1L || G > n) stop("Invalid number of clusters.")

  chosen <- integer(G)
  chosen[1L] <- sample.int(n, 1L)
  centers <- matrix(NA_real_, nrow = G, ncol = ncol(X))
  centers[1L, ] <- X[chosen[1L], ]

  if (G >= 2L) {
    min_d2 <- rowSums((X - matrix(centers[1L, ], n, ncol(X), byrow = TRUE))^2)
    for (g in 2:G) {
      min_d2[chosen[seq_len(g - 1L)]] <- 0
      if (!any(is.finite(min_d2) & min_d2 > 0)) {
        remaining <- setdiff(seq_len(n), chosen[seq_len(g - 1L)])
        chosen[g] <- sample(remaining, 1L)
      } else {
        prob <- pmax(min_d2, 0)
        prob[!is.finite(prob)] <- 0
        chosen[g] <- sample.int(n, 1L, prob = prob)
      }
      centers[g, ] <- X[chosen[g], ]
      d2new <- rowSums((X - matrix(centers[g, ], n, ncol(X), byrow = TRUE))^2)
      min_d2 <- pmin(min_d2, d2new)
    }
  }
  centers
}

# Kmeans++ seeding returning the indices of the chosen units.
app_kmeanspp_indices <- function(X, G) {
  X <- as.matrix(X)
  n <- nrow(X)
  chosen <- integer(G)
  chosen[1L] <- sample.int(n, 1L)
  if (G >= 2L) {
    min_d2 <- rowSums((X - matrix(X[chosen[1L], ], n, ncol(X), byrow = TRUE))^2)
    for (g in 2:G) {
      min_d2[chosen[seq_len(g - 1L)]] <- 0
      if (!any(is.finite(min_d2) & min_d2 > 0)) {
        chosen[g] <- sample(setdiff(seq_len(n), chosen[seq_len(g - 1L)]), 1L)
      } else {
        prob <- pmax(min_d2, 0)
        prob[!is.finite(prob)] <- 0
        chosen[g] <- sample.int(n, 1L, prob = prob)
      }
      min_d2 <- pmin(min_d2, rowSums((X - matrix(X[chosen[g], ], n, ncol(X), byrow = TRUE))^2))
    }
  }
  chosen
}

app_lloyd_kmeans_from_centers <- function(X, centers, iter_max = 100L) {
  X <- as.matrix(X)
  centers <- as.matrix(centers)
  G <- nrow(centers)
  n <- nrow(X)

  cluster <- rep(NA_integer_, n)
  for (iter in seq_len(iter_max)) {
    d <- sapply(seq_len(G), function(g) {
      rowSums((X - matrix(centers[g, ], n, ncol(X), byrow = TRUE))^2)
    })
    if (G == 1L) d <- matrix(d, ncol = 1L)
    new_cluster <- max.col(-d, ties.method = "first")
    if (any(tabulate(new_cluster, nbins = G) == 0L)) return(NULL)

    new_centers <- matrix(NA_real_, G, ncol(X))
    for (g in seq_len(G)) {
      new_centers[g, ] <- colMeans(X[new_cluster == g, , drop = FALSE])
    }

    if (identical(new_cluster, cluster)) {
      cluster <- new_cluster
      centers <- new_centers
      break
    }
    cluster <- new_cluster
    centers <- new_centers
  }

  objective <- sum(vapply(seq_len(n), function(i) {
    sum((X[i, ] - centers[cluster[i], ])^2)
  }, numeric(1)))

  list(cluster = cluster, centers = centers, objective = objective)
}

app_kmeans_multistart_pp <- function(
    X, G, nstart = 100L, seed = 314159L, iter_max = 100L,
    min_share = 0.05
) {
  X <- as.matrix(X)
  set.seed(seed)
  best <- NULL

  for (s in seq_len(nstart)) {
    centers <- app_kmeanspp_centers(X, G)
    fit <- app_lloyd_kmeans_from_centers(X, centers, iter_max = iter_max)
    if (is.null(fit)) next
    if (!app_cluster_is_admissible(fit$cluster, G, min_share)) next
    if (is.null(best) || fit$objective < best$objective) best <- fit
  }

  if (is.null(best)) stop("All Kmeans starts failed or produced inadmissible clusters.")
  best
}

# ------------------------------------------------------------------------------
# Block-diagonal covariance matched clustering
# ------------------------------------------------------------------------------

app_check_cov_blocks <- function(cov_blocks, n, q) {
  if (!is.list(cov_blocks) || length(cov_blocks) != n) {
    stop("cov_blocks must be a list with one q x q covariance matrix per unit.")
  }
  lapply(cov_blocks, function(V) {
    V <- as.matrix(V)
    if (!all(dim(V) == c(q, q))) stop("A covariance block has the wrong dimension.")
    app_force_pd(V)
  })
}

app_block_profile_ss <- function(X, cov_blocks, cluster = NULL) {
  X <- as.matrix(X)
  n <- nrow(X)
  q <- ncol(X)
  cov_blocks <- app_check_cov_blocks(cov_blocks, n, q)
  precision <- lapply(cov_blocks, app_safe_solve)
  if (any(vapply(precision, is.null, logical(1)))) return(Inf)

  if (is.null(cluster)) cluster <- rep(1L, n)
  groups <- sort(unique(cluster))
  total <- 0

  for (g in groups) {
    ii <- which(cluster == g)
    Psum <- matrix(0, q, q)
    rhs <- numeric(q)
    for (i in ii) {
      Psum <- Psum + precision[[i]]
      rhs <- rhs + as.numeric(precision[[i]] %*% X[i, ])
    }
    Pinv <- app_safe_solve(Psum)
    if (is.null(Pinv)) return(Inf)
    center <- as.numeric(Pinv %*% rhs)
    for (i in ii) {
      d <- X[i, ] - center
      total <- total + as.numeric(t(d) %*% precision[[i]] %*% d)
    }
  }
  as.numeric(total)
}

app_block_wald_stat <- function(X, cov_blocks, cluster) {
  q0 <- app_block_profile_ss(X, cov_blocks, cluster = NULL)
  qg <- app_block_profile_ss(X, cov_blocks, cluster = cluster)
  as.numeric(q0 - qg)
}

app_block_kmeans <- function(
    X, cov_blocks, G, nstart = 100L, seed = 314159L,
    iter_max = 100L, min_share = 0.05
) {
  X <- as.matrix(X)
  n <- nrow(X)
  q <- ncol(X)
  cov_blocks <- app_check_cov_blocks(cov_blocks, n, q)
  precision <- lapply(cov_blocks, app_safe_solve)
  if (any(vapply(precision, is.null, logical(1)))) {
    stop("A covariance block could not be inverted.")
  }

  # Kmeans++ seeding in the metric of the average precision matrix, so that the
  # routine is invariant to a common linear transformation of the data and the
  # covariance matrices (needed for the exact pooled Wishart Monte Carlo test).
  Pbar <- Reduce(`+`, precision) / n
  Xseed <- X %*% app_matrix_sqrt_pd(Pbar)
  set.seed(seed)
  best <- NULL

  for (s in seq_len(nstart)) {
    seed_idx <- app_kmeanspp_indices(Xseed, G)
    centers <- X[seed_idx, , drop = FALSE]
    cluster <- rep(NA_integer_, n)
    failed <- FALSE

    for (iter in seq_len(iter_max)) {
      dmat <- matrix(NA_real_, n, G)
      for (i in seq_len(n)) {
        for (g in seq_len(G)) {
          d <- X[i, ] - centers[g, ]
          dmat[i, g] <- as.numeric(t(d) %*% precision[[i]] %*% d)
        }
      }
      new_cluster <- max.col(-dmat, ties.method = "first")
      if (any(tabulate(new_cluster, nbins = G) == 0L)) {
        failed <- TRUE
        break
      }

      new_centers <- matrix(NA_real_, G, q)
      for (g in seq_len(G)) {
        ii <- which(new_cluster == g)
        Psum <- matrix(0, q, q)
        rhs <- numeric(q)
        for (i in ii) {
          Psum <- Psum + precision[[i]]
          rhs <- rhs + as.numeric(precision[[i]] %*% X[i, ])
        }
        Pinv <- app_safe_solve(Psum)
        if (is.null(Pinv)) {
          failed <- TRUE
          break
        }
        new_centers[g, ] <- as.numeric(Pinv %*% rhs)
      }
      if (failed) break

      if (identical(new_cluster, cluster)) {
        cluster <- new_cluster
        centers <- new_centers
        break
      }
      cluster <- new_cluster
      centers <- new_centers
    }

    if (failed || anyNA(cluster)) next
    if (!app_cluster_is_admissible(cluster, G, min_share)) next
    objective <- app_block_profile_ss(X, cov_blocks, cluster)
    if (!is.finite(objective)) next

    if (is.null(best) || objective < best$objective) {
      best <- list(cluster = cluster, centers = centers, objective = objective)
    }
  }

  if (is.null(best)) stop("All covariance-matched starts failed.")
  best$statistic <- app_block_wald_stat(X, cov_blocks, best$cluster)
  best
}

# ------------------------------------------------------------------------------
# Full covariance GLS criterion and coordinate optimizer
# ------------------------------------------------------------------------------

app_vec_by_unit <- function(X) as.vector(t(as.matrix(X)))

app_membership_design <- function(cluster, q) {
  D <- stats::model.matrix(~ factor(cluster) - 1)
  kronecker(D, diag(q))
}

app_gls_profile_ss <- function(X, V_inv, cluster = NULL) {
  X <- as.matrix(X)
  n <- nrow(X)
  q <- ncol(X)
  x <- app_vec_by_unit(X)
  if (is.null(cluster)) {
    M <- kronecker(matrix(1, nrow = n, ncol = 1L), diag(q))
  } else {
    M <- app_membership_design(cluster, q)
  }
  H <- t(M) %*% V_inv %*% M
  Hinv <- app_safe_solve(H)
  if (is.null(Hinv)) return(Inf)
  r <- t(M) %*% V_inv %*% x
  as.numeric(t(x) %*% V_inv %*% x - t(r) %*% Hinv %*% r)
}

app_gls_wald_stat <- function(X, V, cluster) {
  V <- app_force_pd(V)
  Vinv <- app_safe_solve(V)
  if (is.null(Vinv)) return(NA_real_)
  q0 <- app_gls_profile_ss(X, Vinv, cluster = NULL)
  qg <- app_gls_profile_ss(X, Vinv, cluster = cluster)
  as.numeric(q0 - qg)
}

app_full_cov_kmeans <- function(
    X, V, G, nstart = 100L, seed = 314159L,
    iter_max = 100L, min_share = 0.05
) {
  X <- as.matrix(X)
  V <- app_force_pd(V)
  Vinv <- app_safe_solve(V)
  if (is.null(Vinv)) stop("Could not invert the covariance matrix.")
  n <- nrow(X)

  set.seed(seed)
  best <- NULL
  for (s in seq_len(nstart)) {
    start_fit <- tryCatch(
      app_lloyd_kmeans_from_centers(X, app_kmeanspp_centers(X, G), iter_max),
      error = function(e) NULL
    )
    if (is.null(start_fit)) next
    cl <- as.integer(start_fit$cluster)
    if (!app_cluster_is_admissible(cl, G, min_share)) next
    current <- app_gls_profile_ss(X, Vinv, cl)

    for (iter in seq_len(iter_max)) {
      changed <- FALSE
      for (i in sample.int(n)) {
        old <- cl[i]
        best_g <- old
        best_obj <- current
        for (g in seq_len(G)) {
          if (g == old) next
          trial <- cl
          trial[i] <- g
          if (!app_cluster_is_admissible(trial, G, min_share)) next
          val <- app_gls_profile_ss(X, Vinv, trial)
          if (is.finite(val) && val < best_obj - 1e-10) {
            best_obj <- val
            best_g <- g
          }
        }
        if (best_g != old) {
          cl[i] <- best_g
          current <- best_obj
          changed <- TRUE
        }
      }
      if (!changed) break
    }

    if (is.null(best) || current < best$objective) {
      best <- list(cluster = cl, objective = current)
    }
  }

  if (is.null(best)) stop("All full-covariance clustering starts failed.")
  best$statistic <- app_gls_wald_stat(X, V, best$cluster)
  best
}

# ------------------------------------------------------------------------------
# HAC covariance estimation for influence scores
# ------------------------------------------------------------------------------

app_bartlett_lrv <- function(U, bandwidth = NULL) {
  U <- as.matrix(U)
  Tobs <- ncol(U)
  U <- U - rowMeans(U)
  if (is.null(bandwidth)) bandwidth <- max(1L, floor(4 * (Tobs / 100)^(2 / 9)))
  bandwidth <- min(as.integer(bandwidth), Tobs - 1L)

  Omega <- U %*% t(U) / Tobs
  if (bandwidth >= 1L) {
    for (h in seq_len(bandwidth)) {
      w <- 1 - h / (bandwidth + 1)
      Gh <- U[, (h + 1L):Tobs, drop = FALSE] %*%
        t(U[, 1L:(Tobs - h), drop = FALSE]) / Tobs
      Omega <- Omega + w * (Gh + t(Gh))
    }
  }
  app_force_pd(Omega)
}

app_lrv_blocks_from_scores <- function(scores, bandwidth = NULL) {
  # scores: n x q x T
  if (length(dim(scores)) != 3L) stop("scores must be n x q x T.")
  n <- dim(scores)[1L]
  q <- dim(scores)[2L]
  lapply(seq_len(n), function(i) {
    U <- matrix(scores[i, , ], nrow = q, ncol = dim(scores)[3L])
    app_bartlett_lrv(U, bandwidth = bandwidth)
  })
}

app_lrv_full_from_scores <- function(scores, bandwidth = NULL) {
  if (length(dim(scores)) != 3L) stop("scores must be n x q x T.")
  n <- dim(scores)[1L]
  q <- dim(scores)[2L]
  Tobs <- dim(scores)[3L]
  U <- matrix(NA_real_, n * q, Tobs)
  for (i in seq_len(n)) {
    rr <- ((i - 1L) * q + 1L):(i * q)
    U[rr, ] <- matrix(scores[i, , ], nrow = q, ncol = Tobs)
  }
  app_bartlett_lrv(U, bandwidth = bandwidth)
}

# ------------------------------------------------------------------------------
# Gaussian calibration for generic asymptotically Gaussian unit estimates
# ------------------------------------------------------------------------------

app_prepare_block_sqrts <- function(cov_blocks) {
  lapply(cov_blocks, app_matrix_sqrt_pd)
}

app_draw_block_gaussian <- function(cov_blocks = NULL, sqrt_blocks = NULL) {
  if (is.null(sqrt_blocks)) {
    if (is.null(cov_blocks)) stop("Provide cov_blocks or sqrt_blocks.")
    sqrt_blocks <- app_prepare_block_sqrts(cov_blocks)
  }
  q <- nrow(sqrt_blocks[[1L]])
  out <- matrix(NA_real_, length(sqrt_blocks), q)
  for (i in seq_along(sqrt_blocks)) {
    out[i, ] <- as.numeric(sqrt_blocks[[i]] %*% stats::rnorm(q))
  }
  out
}

app_gaussian_supwald <- function(
    X, G, B = APPLICATION_NULL_DRAWS,
    covariance_structure = c("blockdiag", "full"),
    cov_blocks = NULL, V_full = NULL,
    nstart = 100L, seed_fit = 314159L, seed_null = 98765L,
    iter_max = 100L, min_share = 0.05,
    keep_null = FALSE, cov_draw_fun = NULL, ref_draw_fun = NULL
) {
  # ref_draw_fun: optional function of no arguments (blockdiag only) that
  # returns a whole reference sample, list(X = n x q matrix, blocks = list of
  # q x q covariance estimates computed from that sample). It replaces the
  # Gaussian draw and cov_draw_fun: e.g. the parametric AR(1) reference of
  # fc_ar1_reference_draw(), which re-estimates the EB-AR(1) long-run
  # covariances in every reference sample (R/feasible_covariance.R).
  # cov_draw_fun: optional function of no arguments, called once per reference
  # draw after the Gaussian draw. It returns the covariance matrices with which
  # that reference sample is clustered (a list of blocks, or the full matrix):
  # e.g. Wishart redraws around the estimates (R/feasible_covariance.R). The
  # reference samples themselves are always drawn from N(0, estimate). NULL
  # gives the plug-in reference, clustered with the estimates.
  covariance_structure <- match.arg(covariance_structure)
  if (!is.null(ref_draw_fun) && covariance_structure != "blockdiag") {
    stop("ref_draw_fun is only available with covariance_structure = 'blockdiag'.")
  }
  X <- as.matrix(X)

  if (covariance_structure == "blockdiag") {
    if (is.null(cov_blocks)) stop("cov_blocks are required for blockdiag calibration.")
    fit_obs <- app_block_kmeans(
      X, cov_blocks, G, nstart = nstart, seed = seed_fit,
      iter_max = iter_max, min_share = min_share
    )
    statistic <- fit_obs$statistic
  } else {
    if (is.null(V_full)) stop("V_full is required for full calibration.")
    V_full <- app_force_pd(V_full)
    fit_obs <- app_full_cov_kmeans(
      X, V_full, G, nstart = nstart, seed = seed_fit,
      iter_max = iter_max, min_share = min_share
    )
    statistic <- fit_obs$statistic
    sqrtV <- app_matrix_sqrt_pd(V_full)
  }

  if (covariance_structure == "blockdiag") {
    sqrt_blocks <- app_prepare_block_sqrts(cov_blocks)
  }

  null_list <- app_parallel_map(
    as.list(seq_len(B)),
    function(b) {
      set.seed(seed_null + b)
      if (covariance_structure == "blockdiag") {
        if (!is.null(ref_draw_fun)) {
          r_b <- ref_draw_fun()
          Z <- r_b$X
          blocks_b <- r_b$blocks
        } else {
          Z <- app_draw_block_gaussian(sqrt_blocks = sqrt_blocks)
          blocks_b <- if (is.null(cov_draw_fun)) cov_blocks else cov_draw_fun()
        }
        fit_b <- tryCatch(
          app_block_kmeans(
            Z, blocks_b, G, nstart = nstart, seed = seed_fit,
            iter_max = iter_max, min_share = min_share
          ),
          error = function(e) NULL
        )
      } else {
        z <- as.numeric(sqrtV %*% stats::rnorm(nrow(V_full)))
        Z <- matrix(z, nrow = nrow(X), ncol = ncol(X), byrow = TRUE)
        V_b <- if (is.null(cov_draw_fun)) V_full else cov_draw_fun()
        fit_b <- tryCatch(
          app_full_cov_kmeans(
            Z, V_b, G, nstart = nstart, seed = seed_fit,
            iter_max = iter_max, min_share = min_share
          ),
          error = function(e) NULL
        )
      }
      if (is.null(fit_b)) NA_real_ else as.numeric(fit_b$statistic)
    },
    label = paste0("Gaussian sup-Wald calibration: B = ", B)
  )
  null <- unlist(null_list, use.names = FALSE)

  ans <- list(
    statistic = statistic,
    p_value = app_mc_pvalue(statistic, null),
    cluster = fit_obs$cluster,
    fit = fit_obs,
    n_valid_null = sum(is.finite(null)),
    B = B,
    valid = is.finite(statistic)
  )
  if (keep_null) ans$null_statistics <- null
  ans
}

# ------------------------------------------------------------------------------
# Patton-Weller split-sample test for general estimated parameter vectors
# ------------------------------------------------------------------------------

app_parameter_split_test <- function(
    beta_R, beta_P, G, nstart = 100L, seed = 271828L,
    iter_max = 100L, min_share = 0.05
) {
  beta_R <- as.matrix(beta_R)
  beta_P <- as.matrix(beta_P)
  if (!all(dim(beta_R) == dim(beta_P))) stop("beta_R and beta_P must have the same dimensions.")
  N <- nrow(beta_R)
  q <- ncol(beta_R)
  if (any(!is.finite(beta_R)) || any(!is.finite(beta_P))) {
    return(list(p_value = NA_real_, statistic = NA_real_, cluster = NULL, valid = FALSE))
  }

  fit <- tryCatch(
    app_kmeans_multistart_pp(
      beta_R, G, nstart = nstart, seed = seed,
      iter_max = iter_max, min_share = min_share
    ),
    error = function(e) NULL
  )
  if (is.null(fit)) {
    return(list(p_value = NA_real_, statistic = NA_real_, cluster = NULL, valid = FALSE))
  }

  cluster <- fit$cluster
  pi_g <- vapply(seq_len(G), function(g) mean(cluster == g), numeric(1))
  alpha_P <- matrix(NA_real_, G, q)
  Sigma_blocks <- vector("list", G)

  for (g in seq_len(G)) {
    ii <- which(cluster == g)
    alpha_P[g, ] <- colMeans(beta_P[ii, , drop = FALSE])
    E <- beta_P[ii, , drop = FALSE] - matrix(alpha_P[g, ], length(ii), q, byrow = TRUE)
    Sigma_blocks[[g]] <- crossprod(E) / (N * pi_g[g]^2)
    Sigma_blocks[[g]] <- app_force_pd(Sigma_blocks[[g]])
  }

  Sigma <- matrix(0, G * q, G * q)
  for (g in seq_len(G)) {
    rr <- ((g - 1L) * q + 1L):(g * q)
    Sigma[rr, rr] <- Sigma_blocks[[g]]
  }

  R <- app_make_global_contrast(G, q)
  alpha_vec <- as.vector(t(alpha_P))
  d <- as.vector(R %*% alpha_vec)
  Vd <- R %*% Sigma %*% t(R)
  Vdinv <- app_safe_solve(Vd)
  if (is.null(Vdinv)) {
    return(list(p_value = NA_real_, statistic = NA_real_, cluster = cluster, valid = FALSE))
  }

  statistic <- as.numeric(N * t(d) %*% Vdinv %*% d)
  list(
    p_value = stats::pchisq(statistic, df = q * (G - 1L), lower.tail = FALSE),
    statistic = statistic,
    cluster = cluster,
    group_parameters_P = alpha_P,
    valid = is.finite(statistic)
  )
}

# ------------------------------------------------------------------------------
# Generic common-regressor unit-by-unit OLS and influence scores
# ------------------------------------------------------------------------------

app_common_regression_estimates <- function(Y, X, coefficient_indices) {
  # Y: T x N. X: T x K, including an intercept if desired.
  Y <- as.matrix(Y)
  X <- as.matrix(X)
  Tobs <- nrow(X)
  if (nrow(Y) != Tobs) stop("Y and X have incompatible time dimensions.")
  N <- ncol(Y)
  K <- ncol(X)
  coefficient_indices <- as.integer(coefficient_indices)
  q <- length(coefficient_indices)

  Q <- crossprod(X) / Tobs
  Qinv <- app_safe_solve(Q)
  if (is.null(Qinv)) stop("The common regressor moment matrix is singular.")

  beta <- matrix(NA_real_, N, K)
  selected <- matrix(NA_real_, N, q)
  residuals <- matrix(NA_real_, N, Tobs)
  scores <- array(NA_real_, dim = c(N, q, Tobs))

  for (i in seq_len(N)) {
    b <- app_safe_solve(crossprod(X)) %*% crossprod(X, Y[, i])
    b <- as.numeric(b)
    e <- as.numeric(Y[, i] - X %*% b)
    beta[i, ] <- b
    selected[i, ] <- b[coefficient_indices]
    residuals[i, ] <- e

    for (t in seq_len(Tobs)) {
      psi_full <- as.numeric(Qinv %*% X[t, ]) * e[t]
      scores[i, , t] <- psi_full[coefficient_indices]
    }
  }

  list(
    beta = beta,
    selected = selected,
    residuals = residuals,
    scores = scores,
    T = Tobs,
    N = N,
    K = K,
    q = q
  )
}

# ------------------------------------------------------------------------------
# Unit-specific regression OLS for panel applications such as convergence
# ------------------------------------------------------------------------------

app_unit_regression_estimates <- function(Y, X) {
  # Y: N x T. X: N x T x K.
  Y <- as.matrix(Y)
  if (length(dim(X)) != 3L) stop("X must be N x T x K.")
  N <- nrow(Y)
  Tobs <- ncol(Y)
  K <- dim(X)[3L]
  if (dim(X)[1L] != N || dim(X)[2L] != Tobs) stop("Y and X dimensions do not match.")
  if (Tobs <= K) stop("Each unit needs more time observations than regressors.")

  beta <- matrix(NA_real_, N, K)
  residuals <- matrix(NA_real_, N, Tobs)
  precision_blocks <- vector("list", N)
  covariance_base_blocks <- vector("list", N)
  scores <- array(NA_real_, dim = c(N, K, Tobs))

  for (i in seq_len(N)) {
    Xi <- matrix(X[i, , ], nrow = Tobs, ncol = K)
    yi <- as.numeric(Y[i, ])
    XtX <- crossprod(Xi)
    XtX_inv <- app_safe_solve(XtX)
    if (is.null(XtX_inv)) stop("A unit-specific design matrix is singular.")
    bi <- as.numeric(XtX_inv %*% crossprod(Xi, yi))
    ei <- as.numeric(yi - Xi %*% bi)

    beta[i, ] <- bi
    residuals[i, ] <- ei
    precision_blocks[[i]] <- XtX
    covariance_base_blocks[[i]] <- app_force_pd(XtX_inv)

    Qinv <- Tobs * XtX_inv
    for (t in seq_len(Tobs)) {
      scores[i, , t] <- as.numeric(Qinv %*% Xi[t, ]) * ei[t]
    }
  }

  sigma2_hat <- sum(residuals^2) / (N * (Tobs - K))

  list(
    beta = beta,
    residuals = residuals,
    precision_blocks = precision_blocks,
    covariance_base_blocks = covariance_base_blocks,
    scores = scores,
    sigma2_hat = sigma2_hat,
    sigma_df = N * (Tobs - K),
    N = N,
    T = Tobs,
    K = K
  )
}

# Exact Gaussian feasible-Wald calibration for grouped regression coefficients.
# This is the regression analogue of the feasible location-model Monte Carlo
# test: only Gaussian coefficient draws and an independent chi-square variance
# pivot are needed under the null.
app_exact_grouped_regression_supwald <- function(
    beta_hat, covariance_base_blocks, sigma2_hat, sigma_df,
    G, B = APPLICATION_NULL_DRAWS, nstart = 100L,
    seed_fit = 314159L, seed_null = 98765L,
    iter_max = 100L, min_share = 0.05,
    keep_null = FALSE
) {
  beta_hat <- as.matrix(beta_hat)
  fit_obs <- app_block_kmeans(
    beta_hat, covariance_base_blocks, G,
    nstart = nstart, seed = seed_fit,
    iter_max = iter_max, min_share = min_share
  )
  numerator <- fit_obs$statistic
  statistic <- numerator / sigma2_hat

  sqrt_blocks <- app_prepare_block_sqrts(covariance_base_blocks)
  null_list <- app_parallel_map(
    as.list(seq_len(B)),
    function(b) {
      set.seed(seed_null + b)
      Z <- app_draw_block_gaussian(sqrt_blocks = sqrt_blocks)
      S <- stats::rchisq(1L, df = sigma_df)
      fit_b <- tryCatch(
        app_block_kmeans(
          Z, covariance_base_blocks, G,
          nstart = nstart, seed = seed_fit,
          iter_max = iter_max, min_share = min_share
        ),
        error = function(e) NULL
      )
      if (is.null(fit_b)) NA_real_ else fit_b$statistic / (S / sigma_df)
    },
    label = paste0("Feasible grouped-regression calibration: B = ", B)
  )
  null <- unlist(null_list, use.names = FALSE)

  ans <- list(
    statistic = statistic,
    numerator = numerator,
    p_value = app_mc_pvalue(statistic, null),
    cluster = fit_obs$cluster,
    fit = fit_obs,
    sigma2_hat = sigma2_hat,
    sigma_df = sigma_df,
    n_valid_null = sum(is.finite(null)),
    B = B,
    valid = is.finite(statistic)
  )
  if (keep_null) ans$null_statistics <- null
  ans
}

# ------------------------------------------------------------------------------
# Output and plotting helpers
# ------------------------------------------------------------------------------

app_write_workbook <- function(sheets, path) {
  if (!requireNamespace("openxlsx", quietly = TRUE)) {
    install.packages("openxlsx", repos = "https://cloud.r-project.org")
  }
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  openxlsx::write.xlsx(sheets, path, overwrite = TRUE)
  invisible(path)
}

app_sanitize_filename <- function(x) {
  x <- gsub("[^A-Za-z0-9]+", "_", x)
  x <- gsub("^_+|_+$", "", x)
  tolower(x)
}
