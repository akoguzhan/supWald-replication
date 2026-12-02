# utils.R
# Basic linear algebra and data utilities
# ============================================================

cw_sym <- function(A) {
  A <- as.matrix(A)
  (A + t(A)) / 2
}

cw_ridge <- function(A, ridge = 1e-10) {
  A <- cw_sym(A)
  ev <- eigen(A, symmetric = TRUE, only.values = TRUE)$values
  min_ev <- min(ev, na.rm = TRUE)
  if (!is.finite(min_ev)) stop("Matrix contains non-finite values.")
  if (min_ev < ridge) A <- A + diag(ridge - min_ev, nrow(A))
  A
}

cw_solve <- function(A, B = NULL, ridge = 1e-10) {
  A <- as.matrix(A)
  out <- tryCatch({
    if (is.null(B)) solve(A) else solve(A, B)
  }, error = function(e) {
    A2 <- cw_ridge(A, ridge)
    if (is.null(B)) solve(A2) else solve(A2, B)
  })
  out
}

cw_sqrtm <- function(A, inverse = FALSE, ridge = 1e-10) {
  A <- cw_ridge(A, ridge)
  ee <- eigen(A, symmetric = TRUE)
  vals <- pmax(ee$values, ridge)
  vals <- if (inverse) 1 / sqrt(vals) else sqrt(vals)
  ee$vectors %*% diag(vals, length(vals)) %*% t(ee$vectors)
}

cw_norm <- function(x) sqrt(sum(as.numeric(x)^2))

cw_dir <- function(x, tol = 1e-12) {
  x <- as.numeric(x)
  nx <- cw_norm(x)
  if (nx <= tol) {
    z <- rep(0, length(x)); z[1] <- 1
    return(z)
  }
  x / nx
}

cw_vecY <- function(Y) as.numeric(t(as.matrix(Y)))

cw_matY <- function(y, N, Tobs) {
  matrix(as.numeric(y), nrow = N, ncol = Tobs, byrow = TRUE)
}

cw_Xi <- function(X, i) {
  matrix(X[i, , ], nrow = dim(X)[2], ncol = dim(X)[3])
}

cw_block_index <- function(i, block_size) ((i - 1) * block_size + 1):(i * block_size)

cw_group_cols <- function(g, K) ((g - 1) * K + 1):(g * K)

cw_make_D_big <- function(assignments, G = max(assignments), K) {
  D <- matrix(0, length(assignments), G)
  D[cbind(seq_along(assignments), assignments)] <- 1
  kronecker(D, diag(K))
}

cw_build_X_big <- function(X, gamma, G = max(gamma)) {
  N <- dim(X)[1]; Tobs <- dim(X)[2]; K <- dim(X)[3]
  X_big <- matrix(0, N * Tobs, G * K)
  for (i in seq_len(N)) {
    rr <- cw_block_index(i, Tobs)
    cc <- cw_group_cols(gamma[i], K)
    X_big[rr, cc] <- cw_Xi(X, i)
  }
  X_big
}

cw_precompute_unit_crossproducts <- function(Y, X) {
  Y <- as.matrix(Y)
  N <- nrow(Y); Tobs <- ncol(Y); K <- dim(X)[3]
  Sxx <- array(0, dim = c(N, K, K))
  Sxy <- matrix(0, N, K)
  Syy <- numeric(N)
  for (i in seq_len(N)) {
    Xi <- cw_Xi(X, i)
    yi <- as.numeric(Y[i, ])
    Sxx[i, , ] <- crossprod(Xi)
    Sxy[i, ] <- crossprod(Xi, yi)
    Syy[i] <- sum(yi^2)
  }
  list(Sxx = Sxx, Sxy = Sxy, Syy = Syy)
}

cw_stack_alpha <- function(alpha_mat) as.numeric(t(alpha_mat))

cw_unstack_alpha <- function(alpha_vec, G, K) matrix(alpha_vec, nrow = G, ncol = K, byrow = TRUE)

# Coerce R_list, r_list into proper lists and check lengths
normalize_Rr_lists <- function(R_list, r_list, GK) {
  # R_list
  if (is.null(R_list)) stop("R_list must be provided.")
  if (!is.list(R_list)) R_list <- list(R_list)
  
  # r_list
  if (is.null(r_list)) stop("r_list must be provided.")
  if (!is.list(r_list)) r_list <- list(r_list)
  
  if (length(R_list) != length(r_list)) {
    stop("R_list and r_list must have the same length.")
  }
  
  # basic dimension checks
  R_list <- lapply(seq_along(R_list), function(j) {
    Rj <- as.matrix(R_list[[j]])
    if (ncol(Rj) != GK) {
      stop("R_list[[", j, "]] must have ", GK, " columns (G*K).")
    }
    Rj
  })
  r_list <- lapply(seq_along(r_list), function(j) {
    rj <- as.matrix(r_list[[j]])
    # allow vector or matrix with matching nrow
    if (nrow(R_list[[j]]) != length(rj) && nrow(R_list[[j]]) != nrow(rj)) {
      stop("Length/rows of r_list[[", j, "]] must match nrow(R_list[[", j, "]]).")
    }
    as.numeric(rj)
  })
  
  list(R_list = R_list, r_list = r_list)
}


#' Compute the (symmetric) Hausdorff distance between two sets of vectors.
#'
#' This function computes the Hausdorff distance between two finite sets
#' of vectors (usually matrices where each row is a point). It is symmetric
#' and invariant to row order, making it useful for evaluating estimated
#' versus true cluster centers or coefficient vectors.
#'
#' @keywords internal
#'
#' @param A A numeric matrix of size G x K. Each row represents a K-dimensional point.
#' @param B A numeric matrix of size G x K. Each row represents a K-dimensional point.
#'
#' @return A non-negative scalar representing the symmetric Hausdorff distance between A and B.
#'
#' @examples
#' \dontrun{
#' A <- matrix(c(1, 2, 3, 4), nrow = 2)
#' B <- matrix(c(1, 2.1, 3.1, 4), nrow = 2)
#' hausdorff_distance(A, B)
#' }
hausdorff_distance <- function(A, B) {
  A <- as.matrix(A)
  B <- as.matrix(B)
  
  if (ncol(A) != ncol(B))
    stop("A and B must have the same number of columns.")
  
  # Distance from A to B
  d_AB <- apply(A, 1, function(a) {
    diff <- B - matrix(a, nrow = nrow(B), ncol = length(a), byrow = TRUE)
    min(sqrt(rowSums(diff^2)))
  })
  
  # Distance from B to A
  d_BA <- apply(B, 1, function(b) {
    diff <- A - matrix(b, nrow = nrow(A), ncol = length(b), byrow = TRUE)
    min(sqrt(rowSums(diff^2)))
  })
  
  max(c(d_AB, d_BA))
}

#' Check if two clusterings are equal up to a permutation.
#'
#' This function returns TRUE if two group assignment vectors define the same clustering
#' up to a permutation of the cluster labels. It checks whether the cross-tabulation
#' of assignments is non-zero only once per group, which implies one-to-one matching.
#'
#' @keywords internal
#'
#' @param cl1 An integer vector of cluster assignments (length N).
#' @param cl2 An integer vector of cluster assignments (length N).
#' @param G   The number of distinct clusters.
#'
#' @return A logical value indicating whether the two clustering vectors define the same partition up to relabeling.
#'
#' @examples
#' \dontrun{
#' same_cl(c(1,1,2,2), c(2,2,1,1), G = 2)  # TRUE
#' same_cl(c(1,1,2,2), c(1,2,1,2), G = 2)  # FALSE
#' }
same_cl <- function(cl1, cl2, G) {
  cl1 <- as.integer(cl1)
  cl2 <- as.integer(cl2)
  
  # Basic checks
  if (length(cl1) != length(cl2)) return(FALSE)
  if (length(unique(cl1)) != G || length(unique(cl2)) != G) return(FALSE)
  
  tab <- table(cl1, cl2)
  
  # Each row must have exactly 1 nonzero entry
  row_ok <- apply(tab, 1, function(x) sum(x > 0) == 1)
  
  # Each column must have exactly 1 nonzero entry
  col_ok <- apply(tab, 2, function(x) sum(x > 0) == 1)
  
  return(all(row_ok) && all(col_ok))
}

#' Estimate unit-level OLS slopes (beta_hat)
#'
#' @param Y    N x Tobs outcome matrix
#' @param X    N x Tobs x K array of regressors
#' @return N x K matrix of OLS estimates
#' @export
ols_est <- function(Y, X) {
  N <- nrow(Y); Tobs <- ncol(Y); K <- dim(X)[3]
  B <- matrix(NA, N, K)
  for (i in 1:N) B[i,] <- solve(t(X[i,,])%*%X[i,,]) %*% t(X[i,,]) %*% Y[i,]
  B
}

#' Initialize cluster centers for k-means or k-means++ algorithm.
#'
#' This function generates initial cluster centers for a K-means clustering
#' routine. Two initialization methods are available: `"random"` (default),
#' which selects G rows randomly from the input data, and `"kmeans++"`, which
#' uses a distance-aware probabilistic approach to choose more informative starting points.
#'
#' @keywords internal
#'
#' @param beta_hat A numeric matrix of shape N x K, representing unit-level slope estimates.
#' @param G An integer indicating the number of clusters to initialize.
#' @param method A character string specifying the initialization method.
#'               Either `"random"` (default) or `"kmeans++"`.
#'
#' @return A numeric matrix of dimension G x K containing the initial cluster centers.
#'
initialize_centers <- function(beta_hat, G, method = c("random", "kmeans++")) {
  method <- match.arg(method)
  N <- nrow(beta_hat)
  
  if (method == "kmeans++") {
    init_idx <- sample(1:N, 1)
    centers <- matrix(beta_hat[init_idx, ], nrow = 1)
    for (g in 2:G) {
      dists <- apply(beta_hat, 1, function(x) min(colSums((t(centers) - x)^2)))
      probs <- dists / sum(dists)
      new_idx <- sample(1:N, 1, prob = probs)
      centers <- rbind(centers, beta_hat[new_idx, ])
    }
  } else {
    centers <- beta_hat[sample(1:N, G), , drop = FALSE]
  }
  
  return(centers)
}

cw_safe_scalar <- function(x) {
  z <- suppressWarnings(as.numeric(x)[1])
  if (is.finite(z)) z else NA_real_
}