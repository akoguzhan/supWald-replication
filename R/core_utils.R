# ==============================================================================
# Core utilities: clustering, Wald statistics, covariance estimation, output
# ==============================================================================

install_if_missing <- function(packages) {
  for (pkg in packages) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      install.packages(pkg, repos = "https://cloud.r-project.org")
    }
  }
  invisible(TRUE)
}

install_if_missing(c("MASS", "ggplot2", "dplyr", "tidyr", "openxlsx"))

safe_solve <- function(A, tol = 1e-10) {
  A <- as.matrix(A)
  out <- tryCatch(solve(A), error = function(e) NULL)
  if (is.null(out)) {
    out <- tryCatch(MASS::ginv(A, tol = tol), error = function(e) NULL)
  }
  out
}

force_pd <- function(A, eigen_floor = PD_EIGEN_FLOOR) {
  A <- (as.matrix(A) + t(as.matrix(A))) / 2
  ee <- eigen(A, symmetric = TRUE)
  scale_ref <- max(1, max(abs(ee$values)))
  values <- pmax(ee$values, eigen_floor * scale_ref)
  ee$vectors %*% diag(values, nrow = length(values)) %*% t(ee$vectors)
}

mc_pvalue <- function(statistic, null_statistics) {
  z <- null_statistics[is.finite(null_statistics)]
  if (!is.finite(statistic) || length(z) == 0L) return(NA_real_)
  (1 + sum(z >= statistic)) / (length(z) + 1)
}

cluster_is_admissible <- function(cluster, G, min_share = MIN_CLUSTER_SHARE) {
  if (length(cluster) == 0L || anyNA(cluster) || length(unique(cluster)) != G) {
    return(FALSE)
  }
  shares <- as.numeric(table(cluster)) / length(cluster)
  length(shares) == G && all(shares >= min_share)
}

best_binary_accuracy <- function(cluster, truth) {
  if (length(unique(cluster)) != 2L || length(unique(truth)) != 2L) return(NA_real_)
  c1 <- match(cluster, sort(unique(cluster)))
  t1 <- match(truth, sort(unique(truth)))
  max(mean(c1 == t1), mean((3L - c1) == t1))
}

run_multistart_kmeans <- function(X, G, nstart = NSTARTS_SUP,
                                  seed = SEED_SUP, iter_max = ITER_MAX) {
  X <- as.matrix(X)
  set.seed(seed)
  tryCatch(
    suppressWarnings(stats::kmeans(
      X, centers = G, nstart = nstart, iter.max = iter_max,
      algorithm = "Lloyd"
    )),
    error = function(e) structure(
      list(error_message = conditionMessage(e)), class = "kmeans_error"
    )
  )
}

between_ss <- function(X, cluster) {
  X <- as.matrix(X)
  grand <- colMeans(X)
  ans <- 0
  for (g in sort(unique(cluster))) {
    ii <- which(cluster == g)
    gm <- colMeans(X[ii, , drop = FALSE])
    ans <- ans + length(ii) * sum((gm - grand)^2)
  }
  as.numeric(ans)
}

within_sigma2_panel <- function(Y) {
  # Y may be N x T (q=1) or N x T x q.
  if (length(dim(Y)) == 2L) {
    N <- nrow(Y); Tobs <- ncol(Y); q <- 1L
    centered <- Y - rowMeans(Y)
    return(sum(centered^2) / (N * q * (Tobs - 1L)))
  }
  if (length(dim(Y)) == 3L) {
    N <- dim(Y)[1]; Tobs <- dim(Y)[2]; q <- dim(Y)[3]
    ss <- 0
    for (j in seq_len(q)) {
      M <- Y[, , j, drop = TRUE]
      ss <- ss + sum((M - rowMeans(M))^2)
    }
    return(ss / (N * q * (Tobs - 1L)))
  }
  stop("Y must be an N x T matrix or N x T x q array.")
}

panel_means_matrix <- function(Y) {
  if (length(dim(Y)) == 2L) return(matrix(rowMeans(Y), ncol = 1L))
  if (length(dim(Y)) == 3L) {
    q <- dim(Y)[3]
    return(do.call(cbind, lapply(seq_len(q), function(j) rowMeans(Y[, , j]))))
  }
  stop("Y must be an N x T matrix or N x T x q array.")
}

spherical_wald_from_panel <- function(Y, cluster, sigma2 = NULL) {
  Tobs <- dim(Y)[2]
  Xbar <- panel_means_matrix(Y)
  if (is.null(sigma2)) sigma2 <- within_sigma2_panel(Y)
  Tobs * between_ss(Xbar, cluster) / sigma2
}

make_global_contrast <- function(G, q = 1L) {
  # Differences between groups 1,...,G-1 and group G.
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
# Long-run covariance of an n-dimensional time series. Input is n x T.
# ------------------------------------------------------------------------------
estimate_lrv <- function(U, bandwidth = NULL, kernel = LRV_KERNEL,
                         structure = c("full", "diagonal")) {
  structure <- match.arg(structure)
  U <- as.matrix(U)
  Tobs <- ncol(U)
  U <- U - rowMeans(U)
  if (is.null(bandwidth)) bandwidth <- LRV_BANDWIDTH_RULE(Tobs)
  bandwidth <- min(as.integer(bandwidth), Tobs - 1L)

  Gamma0 <- U %*% t(U) / Tobs
  Omega <- Gamma0

  if (bandwidth >= 1L) {
    for (h in seq_len(bandwidth)) {
      if (kernel == "bartlett") {
        weight <- 1 - h / (bandwidth + 1)
      } else {
        stop("Only the Bartlett kernel is currently implemented.")
      }
      Gh <- U[, (h + 1L):Tobs, drop = FALSE] %*%
        t(U[, 1L:(Tobs - h), drop = FALSE]) / Tobs
      Omega <- Omega + weight * (Gh + t(Gh))
    }
  }

  if (structure == "diagonal") Omega <- diag(diag(Omega), nrow(U))
  force_pd(Omega)
}

# ------------------------------------------------------------------------------
# Covariance-matched GLS criterion for a stacked n x q signal matrix X.
# V is the covariance matrix of vec_by_unit(X).
# ------------------------------------------------------------------------------
vec_by_unit <- function(X) as.vector(t(as.matrix(X)))

membership_design <- function(cluster, q) {
  D <- stats::model.matrix(~ factor(cluster) - 1)
  kronecker(D, diag(q))
}

gls_profile_ss <- function(X, V_inv, cluster = NULL) {
  X <- as.matrix(X)
  n <- nrow(X); q <- ncol(X)
  x <- vec_by_unit(X)
  if (is.null(cluster)) {
    M <- kronecker(matrix(1, nrow = n, ncol = 1), diag(q))
  } else {
    M <- membership_design(cluster, q)
  }
  H <- t(M) %*% V_inv %*% M
  Hinv <- safe_solve(H)
  if (is.null(Hinv)) return(Inf)
  r <- t(M) %*% V_inv %*% x
  as.numeric(t(x) %*% V_inv %*% x - t(r) %*% Hinv %*% r)
}

gls_wald_stat <- function(X, cluster, V) {
  Vinv <- safe_solve(force_pd(V))
  if (is.null(Vinv)) return(NA_real_)
  q0 <- gls_profile_ss(X, Vinv, cluster = NULL)
  qc <- gls_profile_ss(X, Vinv, cluster = cluster)
  as.numeric(q0 - qc)
}

# Fast exact optimizer for scalar G=2 with diagonal covariance. It globally
# minimizes sum_i (x_i-a_g)^2 / v_i over all two-group partitions. In one
# dimension an optimal partition is contiguous after sorting x.
weighted_two_group_1d <- function(x, variance, min_share = MIN_CLUSTER_SHARE) {
  x <- as.numeric(x); variance <- as.numeric(variance)
  n <- length(x)
  if (length(variance) != n || any(!is.finite(variance)) || any(variance <= 0)) {
    stop("variance must contain n strictly positive values.")
  }
  ord <- order(x)
  xs <- x[ord]
  w <- 1 / variance[ord]
  wx <- w * xs
  wx2 <- w * xs^2

  cw <- cumsum(w); cwx <- cumsum(wx); cwx2 <- cumsum(wx2)
  tw <- cw[n]; twx <- cwx[n]; twx2 <- cwx2[n]

  min_n <- max(1L, ceiling(min_share * n))
  if (min_n > n - min_n) stop("No admissible binary split.")
  candidates <- min_n:(n - min_n)

  left_sse <- cwx2[candidates] - cwx[candidates]^2 / cw[candidates]
  rw <- tw - cw[candidates]
  rwx <- twx - cwx[candidates]
  rwx2 <- twx2 - cwx2[candidates]
  right_sse <- rwx2 - rwx^2 / rw
  obj <- left_sse + right_sse
  k <- candidates[which.min(obj)]

  cluster_sorted <- c(rep(1L, k), rep(2L, n - k))
  cluster <- integer(n)
  cluster[ord] <- cluster_sorted

  list(cluster = cluster, objective = min(obj), split_index = k)
}

# General coordinate-descent optimizer for covariance-matched clustering. This
# is used only for robustness designs with a non-diagonal covariance matrix.
#
# PERFORMANCE NOTE (patched): the original implementation evaluated every
# candidate single-unit reassignment by calling gls_profile_ss(), which in
# turn rebuilds the full n x (G*q) design matrix via
# stats::model.matrix(~ factor(cluster) - 1) from scratch. For q == 1 (the
# only case this bundle actually uses with covariance_structure = "full",
# i.e. the "Factor + serial" robustness null law) that R-level model.matrix()
# overhead, not the underlying linear algebra, dominates the run time: with
# nstart = 100, iter_max = 100, n = 30 and B = 9,999 null draws, timing
# showed a single such calibration taking on the order of six and a half
# hours. This version precomputes the quantities that do not depend on the
# cluster assignment (Vinv %*% x and x' Vinv x) once per call, and evaluates
# the profile sum of squares directly from group sums instead of going
# through model.matrix()/kronecker(). For q == 1 this is numerically
# identical to gls_profile_ss(X, Vinv, cluster) -- membership_design(cluster,
# 1) is exactly the 0/1 group-indicator matrix D used below -- because
#   r = t(M) %*% Vinv %*% x = t(D) %*% (Vinv %*% x)
#   H = t(M) %*% Vinv %*% M = t(D) %*% Vinv %*% D
# up to floating-point associativity. The q > 1 case (not exercised by this
# bundle) falls back unchanged to gls_profile_ss().
gls_kmeans_coordinate <- function(X, V, G = 2L, nstart = NSTARTS_SUP,
                                  seed = SEED_SUP, iter_max = ITER_MAX,
                                  min_share = MIN_CLUSTER_SHARE) {
  X <- as.matrix(X)
  n <- nrow(X); q <- ncol(X)
  V <- force_pd(V)
  Vinv <- safe_solve(V)
  if (is.null(Vinv)) stop("Could not invert V.")

  if (q == 1L) {
    x_vec <- as.numeric(X[, 1L])
    VinvX <- as.numeric(Vinv %*% x_vec)
    xtVinvx <- sum(x_vec * VinvX)
    profile_ss <- function(cluster) {
      D <- matrix(0, n, G)
      D[cbind(seq_len(n), cluster)] <- 1
      Hmat <- crossprod(D, Vinv %*% D)
      Hinv <- safe_solve(Hmat)
      if (is.null(Hinv)) return(Inf)
      rvec <- as.numeric(crossprod(D, VinvX))
      as.numeric(xtVinvx - t(rvec) %*% Hinv %*% rvec)
    }
  } else {
    profile_ss <- function(cluster) gls_profile_ss(X, Vinv, cluster)
  }

  best <- NULL
  set.seed(seed)

  for (s in seq_len(nstart)) {
    fit0 <- tryCatch(
      stats::kmeans(X, centers = G, nstart = 1L, iter.max = iter_max,
                    algorithm = "Lloyd"),
      error = function(e) NULL
    )
    if (is.null(fit0)) next
    cl <- as.integer(fit0$cluster)
    if (!cluster_is_admissible(cl, G, min_share)) next

    current <- profile_ss(cl)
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
          if (!cluster_is_admissible(trial, G, min_share)) next
          val <- profile_ss(trial)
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

  if (is.null(best)) stop("All covariance-matched clustering starts failed.")
  best$statistic <- gls_wald_stat(X, best$cluster, V)
  best
}

# Draw N(0,V) robustly. Precompute the square root when many draws use the
# same covariance matrix.
matrix_sqrt_pd <- function(V) {
  V <- force_pd(V)
  ee <- eigen(V, symmetric = TRUE)
  ee$vectors %*% diag(sqrt(pmax(ee$values, 0)), nrow = nrow(V))
}

rmvnorm1 <- function(V = NULL, sqrtV = NULL) {
  if (is.null(sqrtV)) {
    if (is.null(V)) stop("Supply V or sqrtV.")
    sqrtV <- matrix_sqrt_pd(V)
  }
  as.numeric(sqrtV %*% rnorm(nrow(sqrtV)))
}

# ------------------------------------------------------------------------------
# Output helpers
# ------------------------------------------------------------------------------
summarize_pvalues <- function(raw, pvalue_columns, id_columns,
                              alpha = ALPHA) {
  rows <- list(); counter <- 0L
  keys <- unique(raw[id_columns])
  for (j in seq_len(nrow(keys))) {
    idx <- rep(TRUE, nrow(raw))
    for (nm in id_columns) idx <- idx & raw[[nm]] == keys[[nm]][j]
    for (method in names(pvalue_columns)) {
      counter <- counter + 1L
      p <- raw[[pvalue_columns[[method]]]][idx]
      valid <- is.finite(p)
      rows[[counter]] <- cbind(
        keys[j, , drop = FALSE],
        data.frame(
          method = method,
          rejection_rate = if (any(valid)) mean(p[valid] <= alpha) else NA_real_,
          n_valid = sum(valid),
          n_total = length(p),
          failure_rate = if (length(p)) 1 - sum(valid) / length(p) else NA_real_,
          stringsAsFactors = FALSE
        )
      )
    }
  }
  do.call(rbind, rows)
}

save_results_bundle <- function(raw, summary, prefix, output_dir = SIM_RESULTS_DIR) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(raw, file.path(output_dir, paste0(prefix, "_raw.rds")))
  utils::write.csv(raw, file.path(output_dir, paste0(prefix, "_raw.csv")), row.names = FALSE)
  utils::write.csv(summary, file.path(output_dir, paste0(prefix, "_summary.csv")), row.names = FALSE)
  openxlsx::write.xlsx(
    list(raw = raw, summary = summary),
    file.path(output_dir, paste0(prefix, ".xlsx")),
    overwrite = TRUE
  )
  invisible(TRUE)
}

plot_power <- function(summary, signal, facet = NULL, title = NULL,
                       filename = NULL, output_dir = SIM_RESULTS_DIR) {
  dat <- summary[is.finite(summary$rejection_rate), , drop = FALSE]
  p <- ggplot2::ggplot(
    dat,
    ggplot2::aes(x = .data[[signal]], y = rejection_rate,
                 linetype = method, shape = method, group = method)
  ) +
    ggplot2::geom_hline(yintercept = ALPHA, linewidth = 0.3) +
    ggplot2::geom_line(linewidth = 0.6) +
    ggplot2::geom_point(size = 1.5) +
    ggplot2::labs(x = signal, y = "Rejection probability", title = title,
                  linetype = "Test", shape = "Test") +
    ggplot2::theme_bw() +
    ggplot2::theme(legend.position = "bottom")
  if (!is.null(facet)) {
    p <- p + ggplot2::facet_wrap(stats::as.formula(paste("~", facet)))
  }
  if (!is.null(filename)) {
    ggplot2::ggsave(file.path(output_dir, filename), p, width = 8, height = 5)
  }
  p
}
