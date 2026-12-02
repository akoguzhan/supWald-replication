# tsk_clustering.R

#' Two-Step Kmeans clustering (TSK)
#'
#' Performs Kmeans clustering on unit-level slopes with multiple random
#' initializations of the cluster assignments (not centroids). This is the
#' version consistent with the theoretical setup in the paper, where the
#' initial group labels are random.
#'
#' @param beta_hat N x K matrix of unit slopes.
#' @param G        Number of clusters.
#' @param max_iter Maximum number of iterations per start (default 100).
#' @param nstart   Number of random initializations (default 10).
#' @param init     Ignored; kept for backward compatibility. Random
#'                 assignments are always used (see Details).
#'
#' @return A list with elements:
#'   \item{alphas}{G x K matrix of final cluster centers.}
#'   \item{assignments}{Vector of final cluster labels (length N).}
#'   \item{history}{List of assignment vectors over iterations
#'                  (including the initial random assignment).}
#'   \item{alpha_history}{List of center matrices over iterations
#'                        (aligned with \code{history}).}
#'
#' @details
#' This implementation *always* initializes with random assignments of units
#' to groups, ensuring every cluster is non-empty. Centroid-based or
#' kmeans++-style initializations are intentionally not used, to match the
#' theoretical framework of the paper.
#'
#' @export
kmeans_est <- function(beta_hat, G, max_iter = 100, nstart = 10,
                       init = c("random", "kmeans++")) {
  beta_hat <- as.matrix(beta_hat)
  N <- nrow(beta_hat)
  K <- ncol(beta_hat)
  
  # Match but ignore `init` to avoid breaking old code.
  init <- match.arg(init)
  if (init != "random") {
    warning("For TSK, initializations are always random assignments; ",
            "centroid-based init is ignored.")
  }
  
  best_loss   <- Inf
  best_result <- NULL
  
  # Helper: compute within-cluster sum of squares
  wcss <- function(beta_hat, centers, cluster) {
    sum(rowSums((beta_hat - centers[cluster, , drop = FALSE])^2))
  }
  
  for (start in seq_len(nstart)) {
    
    ## --- 1. Random initial assignments (labels), ensuring all groups non-empty ---
    # Simple way: force at least one unit per group, then randomize the rest.
    if (G > N) stop("G cannot exceed N in kmeans_est.")
    init_labels <- sample(rep(1:G, length.out = N))
    # (init_labels has all 1..G because each appears at least once)
    
    cluster <- init_labels
    
    # Initial centers
    centers <- matrix(NA_real_, G, K)
    for (g in 1:G) {
      members <- beta_hat[cluster == g, , drop = FALSE]
      centers[g, ] <- colMeans(members)
    }
    
    loss <- wcss(beta_hat, centers, cluster)
    
    # Store history
    history       <- list()
    alpha_history <- list()
    history[[1]]       <- cluster
    alpha_history[[1]] <- centers
    
    ## --- 2. Lloyd iterations ---
    for (iter in 2:max_iter) {
      # Compute squared distances from each unit to each center: G x N
      dmat <- matrix(0, nrow = G, ncol = N)
      for (g in 1:G) {
        diff_g <- sweep(beta_hat, 2, centers[g, ], "-")  # N x K
        dmat[g, ] <- rowSums(diff_g^2)
      }
      cluster_new <- apply(dmat, 2, which.min)
      
      # If any cluster empty, abandon this start
      if (length(unique(cluster_new)) < G) {
        loss <- Inf
        break
      }
      
      centers_new <- matrix(NA_real_, G, K)
      for (g in 1:G) {
        members <- beta_hat[cluster_new == g, , drop = FALSE]
        centers_new[g, ] <- colMeans(members)
      }
      
      loss_new <- wcss(beta_hat, centers_new, cluster_new)
      
      history[[iter]]       <- cluster_new
      alpha_history[[iter]] <- centers_new
      
      # Stop if assignments stabilized or loss no longer decreases
      if (loss_new >= loss || all(cluster_new == cluster)) {
        break
      }
      
      cluster <- cluster_new
      centers <- centers_new
      loss    <- loss_new
    }
    
    # Keep best start
    if (loss < best_loss) {
      best_loss <- loss
      best_result <- list(
        alphas        = centers,
        assignments   = cluster,
        history       = history,
        alpha_history = alpha_history
      )
    }
  }
  
  if (is.null(best_result)) {
    stop("kmeans_est failed: all random starts produced empty clusters.")
  }
  
  best_result
}

#' Generate projection matrices A_g^{(m)} for Two-Step Kmeans.
#'
#' Computes the set of groupwise projection matrices \eqn{A^{(m)}_g}
#' used in truncation set calculation for the TSK test. Each projection corresponds
#' to the estimated cluster assignments at iteration \eqn{m} in the clustering history.
#'
#' @keywords internal
#'
#' @param gamma_iterates A list of length M+1 containing the sequence of cluster assignment vectors.
#' @param G Integer, number of groups.
#' @param K Integer, number of regressors.
#'
#' @return A list of length M, where each element is itself a list of G matrices
#'         of size K x (N*K), representing projection matrices for each group.
#'
generate_projection_matrices_tsk <- function(gamma_iterates, G, K) {
  M_real <- length(gamma_iterates) - 1
  A_list <- vector("list", M_real)
  for (m in seq_len(M_real)) {
    gamma <- gamma_iterates[[m]]
    D_big <- cw_make_D_big(gamma, G, K)
    N_tilde <- crossprod(D_big)
    A_list[[m]] <- lapply(seq_len(G), function(g) {
      E_g <- matrix(0, K, G * K)
      E_g[cbind(seq_len(K), cw_group_cols(g, K))] <- 1
      E_g %*% cw_solve(N_tilde, t(D_big))
    })
  }
  A_list
}

#' Compute truncation set for the Two-Step Kmeans test.
#'
#' Computes the valid truncation region for the test statistic
#' \eqn{\phi^2} under a Two-Step Kmeans clustering procedure.
#' It constructs projection-adjusted comparisons across all iterations
#' and all cluster-switch candidates.
#'
#' @keywords internal
#'
#' @param v A numeric vector (N*K x 1) from the phi decomposition (original projection).
#' @param w A numeric vector (N*K x 1) from the phi decomposition (perturbation).
#' @param assignment_history A list of cluster assignment vectors for each iteration.
#' @param A_matrices A list of projection matrices from \code{generate_projection_matrices_tsk()}.
#' @param N Integer, number of units.
#' @param G Integer, number of groups.
#'
#' @return An \code{Intervals} object representing the truncation region for the test.
#'
compute_truncation_set_tsk <- function(v, w, assignment_history, A_matrices, N, G) {
  forbidden <- list()
  M_proj <- length(A_matrices)
  for (m in seq_len(M_proj)) {
    gamma_now <- assignment_history[[m + 1]]
    for (i in seq_len(N)) {
      g_curr <- gamma_now[i]
      Ai_curr <- A_matrices[[m]][[g_curr]]
      K <- nrow(Ai_curr)
      idx <- cw_block_index(i, K)
      v_i <- v[idx]; w_i <- w[idx]
      lhs_v <- v_i - as.numeric(Ai_curr %*% v)
      lhs_w <- w_i - as.numeric(Ai_curr %*% w)
      for (g_alt in setdiff(seq_len(G), g_curr)) {
        Ai_alt <- A_matrices[[m]][[g_alt]]
        rhs_v <- v_i - as.numeric(Ai_alt %*% v)
        rhs_w <- w_i - as.numeric(Ai_alt %*% w)
        a <- sum(rhs_v^2) - sum(lhs_v^2)
        b <- 2 * (sum(rhs_v * rhs_w) - sum(lhs_v * lhs_w))
        c <- sum(rhs_w^2) - sum(lhs_w^2)
        sol <- solve_quadratic_ineq_complement(a, b, c)
        if (!is.null(sol) && length(sol) > 0) forbidden[[length(forbidden) + 1]] <- sol
      }
    }
  }
  cw_intervals_from_forbidden(forbidden, lower = 0)
}