# pcr_clustering.R
#' Clusterwise regression using EM-style alternating least squares.
#'
#' @param Y N x T matrix of outcomes.
#' @param X N x T x K array of regressors.
#' @param G Integer, number of latent clusters.
#' @param max_iter Maximum number of EM iterations per run.
#' @param nstart Number of random or kmeans++ initializations.
#' @param init Method for initializing group labels: "random" (default) or "kmeans++".
#'
#' @return A list with elements:
#' \describe{
#'   \item{alphas}{G x K matrix of estimated group coefficients.}
#'   \item{assignments}{Integer vector of length N with estimated group labels.}
#'   \item{history}{List of assignments across iterations.}
#'   \item{alpha_history}{List of coefficient matrices across iterations.}
#' }
panel_clusterwise_regression <- function(Y, X, G, max_iter = 100, nstart = 10,
                                         init = c("random", "kmeans++"),
                                         ridge = 1e-10, keep_all_starts = FALSE) {
  Y <- as.matrix(Y)
  init <- match.arg(init)
  N <- nrow(Y); K <- dim(X)[3]
  if (G > N) stop("G cannot exceed N.")
  pre <- cw_precompute_unit_crossproducts(Y, X)
  best_loss <- Inf
  best_result <- NULL
  all_starts <- vector("list", nstart)
  for (start in seq_len(nstart)) {
    if (init == "random") {
      gamma <- sample(rep(seq_len(G), length.out = N))
    } else {
      beta_hat <- ols_est(Y, X)
      centers <- initialize_centers(beta_hat, G, method = "kmeans++")
      gamma <- apply(beta_hat, 1, function(b) which.min(rowSums((centers - matrix(b, G, K, byrow = TRUE))^2)))
      if (length(unique(gamma)) < G) gamma <- sample(rep(seq_len(G), length.out = N))
    }
    history <- list(gamma)
    alpha_history <- list()
    loss <- Inf
    converged <- FALSE
    for (iter in seq_len(max_iter)) {
      if (length(unique(gamma)) < G) break
      alpha <- fit_pcr_given_gamma(Y, X, gamma, G, pre = pre, ridge = ridge)
      alpha_history[[iter]] <- alpha
      rss <- pcr_unit_rss(alpha, pre)
      gamma_new <- max.col(-t(rss), ties.method = "first")
      history[[iter + 1]] <- gamma_new
      loss_new <- sum(rss[cbind(gamma_new, seq_len(N))])
      if (length(unique(gamma_new)) < G) {
        loss <- Inf
        break
      }
      if (all(gamma_new == gamma)) {
        gamma <- gamma_new
        loss <- loss_new
        converged <- TRUE
        break
      }
      gamma <- gamma_new
      loss <- loss_new
    }
    if (is.finite(loss) && length(unique(gamma)) == G) {
      alpha <- fit_pcr_given_gamma(Y, X, gamma, G, pre = pre, ridge = ridge)
      final_rss <- pcr_unit_rss(alpha, pre)
      loss <- sum(final_rss[cbind(gamma, seq_len(N))])
      res <- list(alphas = alpha, assignments = gamma,
                  history = history, alpha_history = alpha_history,
                  loss = loss, converged = converged, start = start)
      all_starts[[start]] <- res
      if (loss < best_loss) {
        best_loss <- loss
        best_result <- res
      }
    }
  }
  if (is.null(best_result)) stop("panel_clusterwise_regression failed: all starts produced empty or singular groups.")
  if (keep_all_starts) best_result$all_starts <- all_starts
  best_result
}

# Build PCR projection matrices B_{g}^{(m-1)} analogous to A-matrices in TSK
#
# history: list of length M of integer assignment vectors (1..G)
# X: array N x Tobs x K
# G: number of groups
# Returns: list of length M-1; each element is a list of G matrices B_g of size K x (N*Tobs)
#' Generate PCR projection matrices B_g^{(m)} for each group and iteration
#'
#' @param assignment_history list of cluster assignments at each iteration (length M+1)
#' @param G number of groups
#' @param X N x Tobs x K array of regressors
#' @return list of length M; each element is a list of G matrices B_g of size K x (N*Tobs)
#' @export
generate_projection_matrices_pcr <- function(assignment_history, G, X) {
  lapply(seq_len(length(assignment_history) - 1), function(m) {
    list(gamma_prev = assignment_history[[m]], G = G)
  })
}

pcr_project_y_by_group <- function(y_vec, X, gamma_prev, G = max(gamma_prev), ridge = 1e-10) {
  Ytmp <- cw_matY(y_vec, dim(X)[1], dim(X)[2])
  alpha <- fit_pcr_given_gamma(Ytmp, X, gamma_prev, G, ridge = ridge)
  list(alpha = alpha)
}

# Truncation‐set function for PCR, parallel to TSK version
#
# v, w: vectors of length N*Tobs from compute_phi_decomposition_pcr()
# X, Y: original data (only X needed here)
# history: list length M of assignments
# B_matrices: output of generate_projection_matrices_pcr()
# N, G, Tobs: dimensions
# Returns: numeric vector c(lower, upper) for phi^2, or NULL if empty
#' Compute PCR truncation set for φ² based on projection matrices
#'
#' @param v (N*Tobs)-vector from phi decomposition
#' @param w (N*Tobs)-vector from phi decomposition
#' @param history list of cluster assignments (length M+1)
#' @param B_matrices output from generate_projection_matrices_pcr()
#' @param X N x Tobs x K array of regressors
#' @param N number of units
#' @param G number of groups
#' @param Tobs number of time periods
#' @return Intervals object representing truncation region in φ², or NULL if empty
#' @export
compute_truncation_set_pcr <- function(v, w, history, B_matrices = NULL, X, N = dim(X)[1],
                                       G = max(history[[1]]), Tobs = dim(X)[2], ridge = 1e-10) {
  forbidden <- list()
  M_proj <- length(history) - 1
  for (m in seq_len(M_proj)) {
    gamma_prev <- history[[m]]
    gamma_now <- history[[m + 1]]
    proj_v <- pcr_project_y_by_group(v, X, gamma_prev, G, ridge = ridge)$alpha
    proj_w <- pcr_project_y_by_group(w, X, gamma_prev, G, ridge = ridge)$alpha
    for (i in seq_len(N)) {
      idx_i <- cw_block_index(i, Tobs)
      Xi <- cw_Xi(X, i)
      v_i <- v[idx_i]
      w_i <- w[idx_i]
      g_curr <- gamma_now[i]
      lhs_v <- v_i - as.numeric(Xi %*% proj_v[g_curr, ])
      lhs_w <- w_i - as.numeric(Xi %*% proj_w[g_curr, ])
      for (g_alt in setdiff(seq_len(G), g_curr)) {
        rhs_v <- v_i - as.numeric(Xi %*% proj_v[g_alt, ])
        rhs_w <- w_i - as.numeric(Xi %*% proj_w[g_alt, ])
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

fit_pcr_given_gamma <- function(Y, X, gamma, G = max(gamma), pre = NULL, ridge = 1e-10) {
  if (is.null(pre)) pre <- cw_precompute_unit_crossproducts(Y, X)
  K <- dim(X)[3]
  alpha <- matrix(0, G, K)
  for (g in seq_len(G)) {
    idx <- which(gamma == g)
    if (length(idx) == 0) stop("Empty group in fit_pcr_given_gamma.")
    Sxx_g <- apply(pre$Sxx[idx, , , drop = FALSE], c(2, 3), sum)
    Sxy_g <- colSums(pre$Sxy[idx, , drop = FALSE])
    alpha[g, ] <- as.numeric(cw_solve(Sxx_g, Sxy_g, ridge = ridge))
  }
  alpha
}

pcr_unit_rss <- function(alpha, pre) {
  G <- nrow(alpha); N <- nrow(pre$Sxy)
  rss <- matrix(0, G, N)
  for (g in seq_len(G)) {
    bg <- as.numeric(alpha[g, ])
    for (i in seq_len(N)) {
      rss[g, i] <- pre$Syy[i] - 2 * sum(bg * pre$Sxy[i, ]) + as.numeric(t(bg) %*% pre$Sxx[i, , ] %*% bg)
    }
  }
  rss
}