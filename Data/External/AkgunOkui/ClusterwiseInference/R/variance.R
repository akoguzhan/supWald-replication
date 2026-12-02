estimate_group_variance_gfe_dk <- function(Y, X, assignments, alphas, etas,
                                           R = NULL,
                                           L_time = NULL,
                                           bandwidth = NULL,
                                           dependence = c("cluster", "independent", "full"),
                                           demean = TRUE,
                                           ridge = 1e-10) {
  cw_check_panel_dims(Y, X)
  Tobs <- ncol(as.matrix(Y))
  K <- dim(X)[3]
  G <- max(assignments)
  assignments <- cw_check_assignments(assignments, G = G)
  dependence <- match.arg(dependence)
  sa <- cw_gfe_score_and_A(Y, X, assignments, alphas, etas, ridge = ridge)
  # GFE is not covered by the general decomposition (its assignment step
  # depends on y_i beyond X_i'y_i through the group-time effects), so the
  # score-level LRV is not needed here.
  lrv <- cw_lrv_for_linear_score(sa$zeta_t, sa$A, assignments, G, K,
                                 dependence = dependence,
                                 L_time = L_time, bandwidth = bandwidth,
                                 demean = demean, ridge = 0,
                                 return_score_lrv = FALSE)
  Sigma_hat <- cw_ridge(lrv$LRV / Tobs, ridge = ridge)
  out <- list(Sigma_hat = Sigma_hat,
              Sigma_R_hat = NULL,
              score_t = lrv$score_t,
              LRV = lrv$LRV,
              residuals = sa$residuals,
              A = sa$A,
              assignments = assignments,
              L_time = lrv$L_time,
              bandwidth = lrv$L_time,
              dependence = dependence)
  if (!is.null(R)) {
    R <- as.matrix(R)
    out$Sigma_R_hat <- cw_ridge(R %*% Sigma_hat %*% t(R), ridge = ridge)
  }
  out
}

estimate_group_variance_conditional_dk <- function(method = c("TSK", "PCR", "GFE"),
                                                   Y, X, assignments,
                                                   alphas = NULL,
                                                   etas = NULL,
                                                   betas = NULL,
                                                   R = NULL,
                                                   L_time = NULL,
                                                   bandwidth = NULL,
                                                   dependence = c("cluster", "independent", "full"),
                                                   residual_source = c("unit", "group"),
                                                   demean = TRUE,
                                                   ridge = 1e-10) {
  method <- match.arg(method)
  dependence <- match.arg(dependence)
  residual_source <- match.arg(residual_source)
  if (method == "TSK") {
    return(estimate_group_variance_tsk_dk(Y = Y, X = X, assignments = assignments,
                                          betas = betas, R = R,
                                          L_time = L_time, bandwidth = bandwidth,
                                          dependence = dependence,
                                          residual_source = residual_source,
                                          alphas = alphas,
                                          demean = demean, ridge = ridge))
  }
  if (method == "PCR") {
    return(estimate_group_variance_pcr_dk(Y = Y, X = X, assignments = assignments,
                                          alphas = alphas, R = R,
                                          L_time = L_time, bandwidth = bandwidth,
                                          dependence = dependence,
                                          residual_source = residual_source,
                                          betas = betas,
                                          demean = demean, ridge = ridge))
  }
  estimate_group_variance_gfe_dk(Y = Y, X = X, assignments = assignments,
                                 alphas = alphas, etas = etas, R = R,
                                 L_time = L_time, bandwidth = bandwidth,
                                 dependence = dependence,
                                 demean = demean, ridge = ridge)
}

# GENERAL-COVARIANCE CHANGE (see ../CHANGES_general_covariance.md). In
# addition to the LRV of the group-coefficient scores, A LRV_score A', the
# function returns LRV_score itself: the NK x NK long-run covariance of the
# unit-level scores zeta_t = (X_it e_it)_i under the same dependence
# assumption. It is block diagonal by unit ("independent"), block diagonal by
# selected cluster ("cluster"), or full ("full"). LRV is computed exactly as
# before, so the Wald statistic is unchanged; LRV_score is what the general
# decomposition in decomposition.R needs.
cw_lrv_for_linear_score <- function(zeta_t, A, assignments, G, K,
                                    dependence = c("cluster", "independent", "full"),
                                    L_time = NULL, bandwidth = NULL,
                                    demean = TRUE, ridge = 0,
                                    return_score_lrv = TRUE) {
  zeta_t <- as.matrix(zeta_t)
  A <- as.matrix(A)
  assignments <- cw_check_assignments(assignments, G = G)
  Tobs <- nrow(zeta_t)
  dependence <- match.arg(dependence)
  L_time <- cw_resolve_bandwidth(Tobs, L_time = L_time, bandwidth = bandwidth,
                                 dependence = dependence)
  GK <- G * K
  if (ncol(zeta_t) != length(assignments) * K) stop("zeta_t has incompatible columns.")
  if (nrow(A) != GK || ncol(A) != ncol(zeta_t)) stop("A has incompatible dimensions.")
  NK <- ncol(zeta_t)
  if (dependence == "full") {
    theta_score_t <- zeta_t %*% t(A)
    LRV <- cw_hac_lrv(theta_score_t, L_time = L_time, demean = demean, ridge = ridge)
    LRV_score <- if (isTRUE(return_score_lrv)) {
      cw_hac_lrv(zeta_t, L_time = L_time, demean = demean, ridge = 0)
    } else NULL
    return(list(LRV = LRV, score_t = theta_score_t, L_time = L_time, LRV_score = LRV_score))
  }
  LRV <- matrix(0, GK, GK)
  LRV_score <- if (isTRUE(return_score_lrv)) matrix(0, NK, NK) else NULL
  theta_score_t <- matrix(0, Tobs, GK)
  for (g in seq_len(G)) {
    idx <- which(assignments == g)
    cc <- cw_group_cols(g, K)
    if (length(idx) == 0L) next
    if (dependence == "cluster") {
      cols <- unlist(lapply(idx, cw_block_index, block_size = K), use.names = FALSE)
      Ag <- A[cc, cols, drop = FALSE]
      score_g <- zeta_t[, cols, drop = FALSE] %*% t(Ag)
      theta_score_t[, cc] <- score_g
      LRV[cc, cc] <- cw_hac_lrv(score_g, L_time = L_time, demean = demean, ridge = 0)
      if (isTRUE(return_score_lrv)) {
        LRV_score[cols, cols] <- cw_hac_lrv(zeta_t[, cols, drop = FALSE], L_time = L_time,
                                            demean = demean, ridge = 0)
      }
    } else {
      LRV_g <- matrix(0, K, K)
      score_g <- matrix(0, Tobs, K)
      for (i in idx) {
        cols_i <- cw_block_index(i, K)
        Ai <- A[cc, cols_i, drop = FALSE]
        score_i <- zeta_t[, cols_i, drop = FALSE] %*% t(Ai)
        score_g <- score_g + score_i
        if (demean) score_i <- sweep(score_i, 2, colMeans(score_i), "-")
        LRV_g <- LRV_g + crossprod(score_i) / Tobs
        if (isTRUE(return_score_lrv)) {
          zi <- zeta_t[, cols_i, drop = FALSE]
          if (demean) zi <- sweep(zi, 2, colMeans(zi), "-")
          LRV_score[cols_i, cols_i] <- crossprod(zi) / Tobs
        }
      }
      theta_score_t[, cc] <- score_g
      LRV[cc, cc] <- cw_sym(LRV_g)
    }
  }
  if (ridge > 0) LRV <- cw_ridge(LRV, ridge = ridge)
  list(LRV = cw_sym(LRV), score_t = theta_score_t, L_time = L_time,
       LRV_score = if (is.null(LRV_score)) NULL else cw_sym(LRV_score))
}

estimate_group_variance_tsk_dk <- function(Y, X, assignments, betas = NULL,
                                           R = NULL,
                                           L_time = NULL,
                                           bandwidth = NULL,
                                           dependence = c("cluster", "independent", "full"),
                                           residual_source = c("unit", "group"),
                                           alphas = NULL,
                                           demean = TRUE,
                                           ridge = 1e-10) {
  cw_check_panel_dims(Y, X)
  Y <- as.matrix(Y)
  N <- nrow(Y)
  Tobs <- ncol(Y)
  K <- dim(X)[3]
  G <- max(assignments)
  assignments <- cw_check_assignments(assignments, G = G)
  dependence <- match.arg(dependence)
  residual_source <- match.arg(residual_source)
  rr <- cw_residuals_for_variance(Y, X, assignments = assignments, alphas = alphas,
                                  betas = betas, residual_source = residual_source,
                                  ridge = ridge)
  betas <- rr$betas
  residuals <- rr$residuals
  if (is.null(betas)) stop("TSK variance requires betas or unit residuals from unit regressions.")
  Qbar_inv <- cw_solve(cw_unit_Qbar(X), ridge = ridge)
  H <- cw_make_D_big(assignments, G = G, K = K)
  A <- cw_solve(crossprod(H), t(H), ridge = ridge) %*% Qbar_inv
  zeta_t <- cw_score_array(X, residuals)
  lrv <- cw_lrv_for_linear_score(zeta_t, A, assignments, G, K,
                                 dependence = dependence,
                                 L_time = L_time, bandwidth = bandwidth,
                                 demean = demean, ridge = 0)
  Sigma_hat <- cw_ridge(lrv$LRV / Tobs, ridge = ridge)
  # GENERAL-COVARIANCE CHANGE: Upsilon = Var(beta_hat) = Qbar^{-1} LRV_score Qbar^{-1} / T,
  # the NK x NK matrix of the general decomposition. With A_mean = (H'H)^{-1}H',
  # A_mean Upsilon A_mean' = Sigma_hat up to the ridge.
  Upsilon_hat <- cw_sym(Qbar_inv %*% lrv$LRV_score %*% Qbar_inv) / Tobs
  out <- list(Sigma_hat = Sigma_hat,
              Sigma_R_hat = NULL,
              Upsilon_hat = Upsilon_hat,
              score_t = lrv$score_t,
              LRV = lrv$LRV,
              LRV_score = lrv$LRV_score,
              residuals = residuals,
              betas = betas,
              A = A,
              assignments = assignments,
              L_time = lrv$L_time,
              bandwidth = lrv$L_time,
              dependence = dependence,
              residual_source = residual_source)
  if (!is.null(R)) {
    R <- as.matrix(R)
    out$Sigma_R_hat <- cw_ridge(R %*% Sigma_hat %*% t(R), ridge = ridge)
  }
  out
}

estimate_group_variance_pcr_dk <- function(Y, X, assignments, alphas = NULL,
                                           R = NULL,
                                           L_time = NULL,
                                           bandwidth = NULL,
                                           dependence = c("cluster", "independent", "full"),
                                           residual_source = c("unit", "group"),
                                           betas = NULL,
                                           demean = TRUE,
                                           ridge = 1e-10) {
  cw_check_panel_dims(Y, X)
  Y <- as.matrix(Y)
  Tobs <- ncol(Y)
  K <- dim(X)[3]
  G <- max(assignments)
  assignments <- cw_check_assignments(assignments, G = G)
  dependence <- match.arg(dependence)
  residual_source <- match.arg(residual_source)
  rr <- cw_residuals_for_variance(Y, X, assignments = assignments, alphas = alphas,
                                  betas = betas, residual_source = residual_source,
                                  ridge = ridge)
  residuals <- rr$residuals
  betas <- rr$betas
  Qbar <- cw_unit_Qbar(X)
  H <- cw_make_D_big(assignments, G = G, K = K)
  A <- cw_solve(t(H) %*% Qbar %*% H, t(H), ridge = ridge)
  zeta_t <- cw_score_array(X, residuals)
  lrv <- cw_lrv_for_linear_score(zeta_t, A, assignments, G, K,
                                 dependence = dependence,
                                 L_time = L_time, bandwidth = bandwidth,
                                 demean = demean, ridge = 0)
  Sigma_hat <- cw_ridge(lrv$LRV / Tobs, ridge = ridge)
  # GENERAL-COVARIANCE CHANGE: Lambda = Var(S), S = (X_i'y_i)_i = T * mean_t zeta_t,
  # the NK x NK matrix of the general decomposition. With
  # C = R (X_gamma'X_gamma)^{-1} H', C Lambda C' = R Sigma_hat R' up to the ridge.
  Lambda_hat <- Tobs * lrv$LRV_score
  out <- list(Sigma_hat = Sigma_hat,
              Sigma_R_hat = NULL,
              Lambda_hat = Lambda_hat,
              score_t = lrv$score_t,
              LRV = lrv$LRV,
              LRV_score = lrv$LRV_score,
              residuals = residuals,
              betas = betas,
              A = A,
              assignments = assignments,
              L_time = lrv$L_time,
              bandwidth = lrv$L_time,
              dependence = dependence,
              residual_source = residual_source)
  if (!is.null(R)) {
    R <- as.matrix(R)
    out$Sigma_R_hat <- cw_ridge(R %*% Sigma_hat %*% t(R), ridge = ridge)
  }
  out
}

cw_gfe_residuals <- function(Y, X, assignments, alphas, etas, G = max(assignments)) {
  cw_check_panel_dims(Y, X)
  Y <- as.matrix(Y)
  assignments <- cw_check_assignments(assignments, G = G)
  N <- nrow(Y)
  Tobs <- ncol(Y)
  K <- dim(X)[3]
  alphas <- as.matrix(alphas)
  etas <- as.matrix(etas)
  if (nrow(alphas) != G || ncol(alphas) != K) stop("alphas must be a G x K matrix.")
  if (nrow(etas) != G || ncol(etas) != Tobs) stop("etas must be a G x Tobs matrix.")
  residuals <- matrix(NA_real_, N, Tobs)
  for (i in seq_len(N)) {
    g <- assignments[i]
    Xi <- cw_Xi(X, i)
    residuals[i, ] <- as.numeric(Y[i, ]) - as.numeric(Xi %*% alphas[g, ]) - etas[g, ]
  }
  residuals
}

cw_gfe_score_and_A <- function(Y, X, assignments, alphas, etas, ridge = 1e-10) {
  cw_check_panel_dims(Y, X)
  Y <- as.matrix(Y)
  N <- nrow(Y)
  Tobs <- ncol(Y)
  K <- dim(X)[3]
  G <- max(assignments)
  assignments <- cw_check_assignments(assignments, G = G)
  residuals <- cw_gfe_residuals(Y, X, assignments, alphas, etas, G = G)
  zeta_t <- matrix(0, Tobs, N * K)
  A <- matrix(0, G * K, N * K)
  for (g in seq_len(G)) {
    idx <- which(assignments == g)
    cc <- cw_group_cols(g, K)
    Qg <- matrix(0, K, K)
    for (tt in seq_len(Tobs)) {
      Xmat <- matrix(X[idx, tt, , drop = FALSE], nrow = length(idx), ncol = K)
      Xdd <- sweep(Xmat, 2, colMeans(Xmat), "-")
      for (a in seq_along(idx)) {
        i <- idx[a]
        ii <- cw_block_index(i, K)
        zeta_t[tt, ii] <- Xdd[a, ] * residuals[i, tt]
      }
      Qg <- Qg + crossprod(Xdd)
    }
    Qg <- Qg / Tobs
    Qginv <- cw_solve(Qg, ridge = ridge)
    for (i in idx) {
      A[cc, cw_block_index(i, K)] <- Qginv
    }
  }
  list(zeta_t = zeta_t, A = A, residuals = residuals)
}


cw_resolve_bandwidth <- function(Tobs, L_time = NULL, bandwidth = NULL,
                                 dependence = c("cluster", "independent", "full")) {
  dependence <- match.arg(dependence)
  if (!is.null(bandwidth)) L_time <- bandwidth
  if (dependence == "independent") return(0L)
  if (is.null(L_time)) L_time <- floor(Tobs^(1 / 3))
  max(0L, min(as.integer(L_time), Tobs - 1L))
}

cw_variance_method_to_dependence <- function(variance_method) {
  variance_method <- match.arg(
    variance_method,
    choices = c("independent", "cluster", "full", "dk", "dk_full", "dk_old", "ols", "mg")
  )
  if (variance_method %in% c("independent")) return("independent")
  if (variance_method %in% c("cluster", "dk")) return("cluster")
  if (variance_method %in% c("full", "dk_full")) return("full")
  NA_character_
}

cw_check_panel_dims <- function(Y, X) {
  Y <- as.matrix(Y)
  if (length(dim(X)) != 3L) stop("X must be an N x Tobs x K array.")
  if (nrow(Y) != dim(X)[1] || ncol(Y) != dim(X)[2]) {
    stop("Dimensions of Y and X are incompatible.")
  }
  invisible(TRUE)
}

cw_check_assignments <- function(assignments, G = max(assignments)) {
  assignments <- as.integer(assignments)
  if (any(!is.finite(assignments))) stop("assignments contains non-finite values.")
  if (any(assignments < 1L | assignments > G)) {
    stop("assignments must take values in {1,...,G}.")
  }
  if (any(tabulate(assignments, nbins = G) == 0L)) {
    stop("At least one selected group is empty.")
  }
  assignments
}

cw_unit_Qbar <- function(X) {
  N <- dim(X)[1]
  Tobs <- dim(X)[2]
  K <- dim(X)[3]
  Qbar <- matrix(0, N * K, N * K)
  for (i in seq_len(N)) {
    ii <- cw_block_index(i, K)
    Xi <- cw_Xi(X, i)
    Qbar[ii, ii] <- crossprod(Xi) / Tobs
  }
  Qbar
}

cw_unit_ols_fit <- function(Y, X, ridge = 1e-10) {
  cw_check_panel_dims(Y, X)
  Y <- as.matrix(Y)
  N <- nrow(Y)
  Tobs <- ncol(Y)
  K <- dim(X)[3]
  betas <- matrix(NA_real_, N, K)
  residuals <- matrix(NA_real_, N, Tobs)
  for (i in seq_len(N)) {
    Xi <- cw_Xi(X, i)
    yi <- as.numeric(Y[i, ])
    betas[i, ] <- as.numeric(cw_solve(crossprod(Xi), crossprod(Xi, yi), ridge = ridge))
    residuals[i, ] <- yi - as.numeric(Xi %*% betas[i, ])
  }
  list(betas = betas, residuals = residuals)
}

cw_group_residuals <- function(Y, X, assignments, alphas, G = max(assignments)) {
  cw_check_panel_dims(Y, X)
  Y <- as.matrix(Y)
  assignments <- cw_check_assignments(assignments, G = G)
  N <- nrow(Y)
  Tobs <- ncol(Y)
  K <- dim(X)[3]
  alphas <- as.matrix(alphas)
  if (nrow(alphas) != G || ncol(alphas) != K) stop("alphas must be a G x K matrix.")
  residuals <- matrix(NA_real_, N, Tobs)
  for (i in seq_len(N)) {
    g <- assignments[i]
    Xi <- cw_Xi(X, i)
    residuals[i, ] <- as.numeric(Y[i, ]) - as.numeric(Xi %*% alphas[g, ])
  }
  residuals
}

cw_residuals_for_variance <- function(Y, X, assignments = NULL, alphas = NULL,
                                      betas = NULL,
                                      residual_source = c("unit", "group"),
                                      ridge = 1e-10) {
  residual_source <- match.arg(residual_source)
  if (residual_source == "unit") {
    if (is.null(betas)) {
      fit <- cw_unit_ols_fit(Y, X, ridge = ridge)
      return(list(residuals = fit$residuals, betas = fit$betas))
    }
    Y <- as.matrix(Y)
    betas <- as.matrix(betas)
    N <- nrow(Y)
    Tobs <- ncol(Y)
    K <- dim(X)[3]
    if (nrow(betas) != N || ncol(betas) != K) stop("betas must be an N x K matrix.")
    residuals <- matrix(NA_real_, N, Tobs)
    for (i in seq_len(N)) {
      Xi <- cw_Xi(X, i)
      residuals[i, ] <- as.numeric(Y[i, ]) - as.numeric(Xi %*% betas[i, ])
    }
    return(list(residuals = residuals, betas = betas))
  }
  if (is.null(assignments) || is.null(alphas)) {
    stop("assignments and alphas must be supplied when residual_source = 'group'.")
  }
  list(residuals = cw_group_residuals(Y, X, assignments, alphas), betas = betas)
}

cw_score_array <- function(X, residuals) {
  residuals <- as.matrix(residuals)
  N <- dim(X)[1]
  Tobs <- dim(X)[2]
  K <- dim(X)[3]
  if (nrow(residuals) != N || ncol(residuals) != Tobs) {
    stop("residuals must be an N x Tobs matrix.")
  }
  score_t <- matrix(0, Tobs, N * K)
  for (tt in seq_len(Tobs)) {
    row_tt <- numeric(N * K)
    for (i in seq_len(N)) {
      ii <- cw_block_index(i, K)
      row_tt[ii] <- as.numeric(X[i, tt, ]) * residuals[i, tt]
    }
    score_t[tt, ] <- row_tt
  }
  score_t
}

cw_hac_lrv <- function(score_t, L_time = NULL, bandwidth = NULL,
                       demean = TRUE, ridge = 0) {
  score_t <- as.matrix(score_t)
  Tobs <- nrow(score_t)
  if (Tobs < 2L) stop("At least two time periods are needed.")
  if (!is.null(bandwidth)) L_time <- bandwidth
  if (is.null(L_time)) L_time <- floor(Tobs^(1 / 3))
  L_time <- max(0L, min(as.integer(L_time), Tobs - 1L))
  S <- score_t
  if (demean) S <- sweep(S, 2, colMeans(S), "-")
  LRV <- crossprod(S) / Tobs
  if (L_time > 0L) {
    for (ell in seq_len(L_time)) {
      weight <- 1 - ell / (L_time + 1)
      Gamma <- crossprod(
        S[(ell + 1L):Tobs, , drop = FALSE],
        S[seq_len(Tobs - ell), , drop = FALSE]
      ) / Tobs
      LRV <- LRV + weight * (Gamma + t(Gamma))
    }
  }
  LRV <- cw_sym(LRV)
  if (ridge > 0) LRV <- cw_ridge(LRV, ridge = ridge)
  LRV
}

#' Estimate group-level variance matrix for G clusters
#'
#' Computes a block-diagonal (G*K x G*K) covariance matrix of group-level
#' coefficient estimators based on either unit-level betas (TSK) or pooled
#' OLS residuals (PCR). The logic adapts to the input structure.
#'
#' @keywords internal
#'
#' @param method Either "TSK" or "PCR".
#' @param Y N x T matrix of outcomes.
#' @param X N x T x K array of regressors.
#' @param assignments Integer vector (length N) of cluster labels.
#' @param alphas G x K matrix of group-specific coefficients.
#'
#' @return (G*K) x (G*K) block-diagonal matrix of estimated variances.
#'
estimate_group_variance_ols <- function(Y, X, assignments, alphas = NULL, betas = NULL,
                                        method = c("PCR", "TSK"), ridge = 1e-10) {
  method <- match.arg(method)
  if (method == "TSK") return(estimate_group_variance_tsk(assignments, betas, ridge = ridge))
  Y <- as.matrix(Y)
  N <- nrow(Y); Tobs <- ncol(Y); K <- dim(X)[3]; G <- max(assignments)
  if (is.null(alphas)) stop("alphas must be supplied for PCR OLS variance.")
  Omega <- matrix(0, G * K, G * K)
  for (g in seq_len(G)) {
    idx <- which(assignments == g)
    ng <- length(idx)
    if (ng == 0) next
    Xg <- do.call(rbind, lapply(idx, function(i) cw_Xi(X, i)))
    yg <- as.numeric(t(Y[idx, , drop = FALSE]))
    u <- as.numeric(yg - Xg %*% alphas[g, ])
    sigma2 <- sum(u^2) / max(1, ng * Tobs - K)
    cc <- cw_group_cols(g, K)
    Omega[cc, cc] <- sigma2 * cw_solve(crossprod(Xg), ridge = ridge)
  }
  cw_ridge(Omega, ridge)
}

#' Estimate group-level variance matrix for G clusters
#'
#' Computes a block-diagonal (G*K x G*K) covariance matrix of group-level
#' coefficient estimators based on either unit-level betas (TSK) or pooled
#' OLS residuals (PCR). The logic adapts to the input structure.
#'
#' @keywords internal
#'
#' @param method Either "TSK" or "PCR".
#' @param Y N x T matrix of outcomes.
#' @param X N x T x K array of regressors.
#' @param assignments Integer vector (length N) of cluster labels.
#' @param alphas G x K matrix of group-specific coefficients.
#'
#' @return (G*K) x (G*K) block-diagonal matrix of estimated variances.
#'
estimate_group_variance_tsk <- function(assignments, betas = NULL, ridge = 1e-10) {
  if (is.null(betas)) stop("betas must be supplied.")
  betas <- as.matrix(betas)
  G <- max(assignments); K <- ncol(betas)
  Omega <- matrix(0, G * K, G * K)
  for (g in seq_len(G)) {
    idx <- which(assignments == g) 
    ng <- length(idx)
    cc <- cw_group_cols(g, K)
    if (ng <= 1) {
      Omega[cc, cc] <- diag(ridge, K)
    } else {
      centered <- sweep(betas[idx, , drop = FALSE], 2, colMeans(betas[idx, , drop = FALSE]), "-")
      Omega[cc, cc] <- crossprod(centered) / (ng * (ng - 1))
    }
  }
  cw_ridge(Omega, ridge)
}

estimate_group_variance_pcr <- function(Y, X, assignments, alphas,
                                        L_time = NULL, ridge = 1e-10) {
  Y <- as.matrix(Y)
  N <- nrow(Y); Tobs <- ncol(Y); K <- dim(X)[3]; G <- max(assignments)
  if (is.null(L_time)) L_time <- floor(Tobs^(1 / 3))
  alphas <- as.matrix(alphas)
  Omega <- matrix(0, G * K, G * K)
  for (g in seq_len(G)) {
    idx <- which(assignments == g)
    ng <- length(idx)
    cc <- cw_group_cols(g, K)
    if (ng == 0) next
    Q <- matrix(0, K, K)
    score_t <- matrix(0, Tobs, K)
    for (i in idx) {
      Xi <- cw_Xi(X, i)
      ui <- as.numeric(Y[i, ] - Xi %*% alphas[g, ])
      Q <- Q + crossprod(Xi)
      score_t <- score_t + Xi * as.numeric(ui)
    }
    Q <- Q / (ng * Tobs)
    score_t <- score_t / ng
    S <- crossprod(score_t) / Tobs^2
    if (L_time > 0) {
      for (ell in seq_len(L_time)) {
        weight <- 1 - ell / (L_time + 1)
        Gamma <- crossprod(score_t[(ell + 1):Tobs, , drop = FALSE],
                           score_t[1:(Tobs - ell), , drop = FALSE]) / Tobs^2
        S <- S + weight * (Gamma + t(Gamma))
      }
    }
    Qinv <- cw_solve(Q, ridge = ridge)
    Omega[cc, cc] <- Qinv %*% cw_sym(S) %*% Qinv
  }
  cw_ridge(Omega, ridge)
}

estimate_group_variance_gfe <- function(Y, X, assignments, alphas, etas,
                                        L_time = NULL, ridge = 1e-10) {
  Y <- as.matrix(Y)
  N <- nrow(Y); Tobs <- ncol(Y); K <- dim(X)[3]; G <- max(assignments)
  if (is.null(L_time)) L_time <- floor(Tobs^(1 / 3))
  alphas <- as.matrix(alphas)
  etas <- as.matrix(etas)
  Omega <- matrix(0, G * K, G * K)
  for (g in seq_len(G)) {
    idx <- which(assignments == g)
    ng <- length(idx)
    cc <- cw_group_cols(g, K)
    if (ng <= 1) {
      Omega[cc, cc] <- diag(ridge, K)
      next
    }
    Q <- matrix(0, K, K)
    score_t <- matrix(0, Tobs, K)
    for (tt in seq_len(Tobs)) {
      Xslice <- X[idx, tt, , drop = FALSE]
      Xmat <- matrix(Xslice, nrow = ng, ncol = K)
      xbar <- colMeans(Xmat)
      Xdd <- sweep(Xmat, 2, xbar, "-")
      yhat <- as.numeric(Xmat %*% alphas[g, ]) + etas[g, tt]
      u <- Y[idx, tt] - yhat
      Q <- Q + crossprod(Xdd)
      score_t[tt, ] <- colSums(Xdd * as.numeric(u)) / ng
    }
    Q <- Q / (ng * Tobs)
    S <- crossprod(score_t) / Tobs^2
    if (L_time > 0) {
      for (ell in seq_len(L_time)) {
        weight <- 1 - ell / (L_time + 1)
        Gamma <- crossprod(score_t[(ell + 1):Tobs, , drop = FALSE],
                           score_t[1:(Tobs - ell), , drop = FALSE]) / Tobs^2
        S <- S + weight * (Gamma + t(Gamma))
      }
    }
    Qinv <- cw_solve(Q, ridge = ridge)
    Omega[cc, cc] <- Qinv %*% cw_sym(S) %*% Qinv
  }
  cw_ridge(Omega, ridge)
}

estimate_group_variance_gfe_ols <- function(Y, X, gamma,
                                            alpha = NULL,
                                            eta = NULL,
                                            ridge = 1e-10) {
  Y <- as.matrix(Y)
  
  N <- nrow(Y)
  Tobs <- ncol(Y)
  K <- dim(X)[3]
  G <- max(gamma)
  
  y <- cw_vecY(Y)
  
  # Full GFE design: grouped slopes and group-time effects
  Z <- matrix(0, N * Tobs, G * K + G * Tobs)
  
  for (i in seq_len(N)) {
    g <- gamma[i]
    rr <- cw_block_index(i, Tobs)
    
    Z[rr, cw_group_cols(g, K)] <- cw_Xi(X, i)
    
    for (tt in seq_len(Tobs)) {
      Z[rr[tt], G * K + (g - 1L) * Tobs + tt] <- 1
    }
  }
  
  qrz <- qr(Z, tol = ridge)
  coef_hat <- as.numeric(qr.coef(qrz, y))
  residuals <- as.numeric(qr.resid(qrz, y))
  
  rank_Z <- qrz$rank
  df_resid <- N * Tobs - rank_Z
  
  if (df_resid <= 0L) {
    stop("Non-positive residual degrees of freedom in GFE OLS covariance.")
  }
  
  sigma2_hat <- sum(residuals^2) / df_resid
  
  XtX_inv <- cw_solve(crossprod(Z), ridge = ridge)
  Sigma_full <- sigma2_hat * XtX_inv
  
  slope_idx <- seq_len(G * K)
  
  list(
    Sigma_hat = Sigma_full[slope_idx, slope_idx, drop = FALSE],
    sigma2_hat = sigma2_hat,
    df_resid = df_resid,
    rank = rank_Z,
    coef_hat = coef_hat,
    residuals = residuals
  )
}


# GENERAL-COVARIANCE CHANGE: Lambda = Var(S), S = (X_i'y_i)_i, implied by the
# OLS group variance of estimate_group_variance_ols(method = "PCR"): units are
# independent with the error variance sigma2_g of their selected group, so
# Lambda = bdiag_i(sigma2_{g(i)} X_i'X_i), and A Lambda A' reproduces the
# blocks sigma2_g (X_g'X_g)^{-1} of that estimator exactly.
cw_pcr_ols_Lambda <- function(Y, X, assignments, alphas) {
  Y <- as.matrix(Y)
  N <- nrow(Y); Tobs <- ncol(Y); K <- dim(X)[3]; G <- max(assignments)
  alphas <- as.matrix(alphas)
  sigma2 <- numeric(G)
  for (g in seq_len(G)) {
    idx <- which(assignments == g)
    ng <- length(idx)
    if (ng == 0) next
    Xg <- do.call(rbind, lapply(idx, function(i) cw_Xi(X, i)))
    yg <- as.numeric(t(Y[idx, , drop = FALSE]))
    u <- as.numeric(yg - Xg %*% alphas[g, ])
    sigma2[g] <- sum(u^2) / max(1, ng * Tobs - K)
  }
  Lambda <- matrix(0, N * K, N * K)
  for (i in seq_len(N)) {
    ii <- cw_block_index(i, K)
    Lambda[ii, ii] <- sigma2[assignments[i]] * crossprod(cw_Xi(X, i))
  }
  Lambda
}


# GENERAL-COVARIANCE CHANGE (GFE). The GFE assignment step depends on y_i
# through the group-time effects, i.e. on the whole NT-vector y, so the
# general decomposition needs Lambda = Var(y | X) (NT x NT) or, more
# precisely, only Lambda %*% B for the NT x r matrix B = C'. Lambda is
# estimated by the kernel-tapered sample autocovariances of the GFE residuals,
#   Lambda_hat[(i,t),(j,s)] = k(t-s) Gamma_hat_ij(t-s) 1{j in D(i)},
#   Gamma_hat_ij(l) = T^{-1} sum_u e_iu e_{j,u-l},  k(l) = 1 - |l|/(L+1),
# where D(i) = {i} ("independent", L = 0), the selected group of i
# ("cluster"), or all units ("full"). With the Bartlett taper this matrix is
# positive semidefinite (Schur product of positive semidefinite matrices).
# The matrix is never formed: cw_gfe_Lambda_times() returns Lambda_hat %*% B.
estimate_error_covariance_gfe <- function(Y, X, assignments, alphas, etas,
                                          L_time = NULL, bandwidth = NULL,
                                          dependence = c("cluster", "independent", "full")) {
  cw_check_panel_dims(Y, X)
  dependence <- match.arg(dependence)
  Y <- as.matrix(Y)
  N <- nrow(Y); Tobs <- ncol(Y)
  G <- max(assignments)
  assignments <- cw_check_assignments(assignments, G = G)
  residuals <- cw_gfe_residuals(Y, X, assignments, alphas, etas, G = G)
  L <- cw_resolve_bandwidth(Tobs, L_time = L_time, bandwidth = bandwidth, dependence = dependence)
  blocks <- switch(dependence,
                   independent = lapply(seq_len(N), function(i) i),
                   cluster = lapply(seq_len(G), function(g) which(assignments == g)),
                   full = list(seq_len(N)))
  # Gamma[[b]][[l + 1]] = n_b x n_b matrix of Gamma_hat_ij(l), l = 0..L
  Gamma <- lapply(blocks, function(idx) {
    E <- t(residuals[idx, , drop = FALSE])           # T x n_b
    lapply(0:L, function(l) {
      if (l == 0) return(crossprod(E) / Tobs)
      crossprod(E[(l + 1):Tobs, , drop = FALSE], E[seq_len(Tobs - l), , drop = FALSE]) / Tobs
    })
  })
  structure(list(blocks = blocks, Gamma = Gamma, L_time = L, N = N, Tobs = Tobs,
                 dependence = dependence, residuals = residuals),
            class = "cw_gfe_error_cov")
}

# Lambda_hat %*% B for an NT x r matrix B (rows ordered unit-major, as cw_vecY).
cw_gfe_Lambda_times <- function(ecov, B) {
  B <- as.matrix(B)
  N <- ecov$N; Tobs <- ecov$Tobs; L <- ecov$L_time
  if (nrow(B) != N * Tobs) stop("B must have N*T rows.")
  out <- matrix(0, nrow(B), ncol(B))
  for (b in seq_along(ecov$blocks)) {
    idx <- ecov$blocks[[b]]
    rows <- as.vector(sapply(idx, function(i) cw_block_index(i, Tobs)))   # unit-major
    for (k in seq_len(ncol(B))) {
      Bk <- matrix(B[rows, k], nrow = Tobs, ncol = length(idx))           # T x n_b
      Mk <- Bk %*% t(ecov$Gamma[[b]][[1]])                                # lag 0
      if (L > 0) {
        for (l in seq_len(L)) {
          w <- 1 - l / (L + 1)
          Gl <- ecov$Gamma[[b]][[l + 1]]                                  # Cov(e_t, e_{t-l})
          tt <- (l + 1):Tobs
          # Cov(e_it, e_j,t-l) B_j,t-l  and  Cov(e_it, e_j,t+l) B_j,t+l
          Mk[tt, ] <- Mk[tt, ] + w * Bk[tt - l, , drop = FALSE] %*% t(Gl)
          Mk[tt - l, ] <- Mk[tt - l, ] + w * Bk[tt, , drop = FALSE] %*% Gl
        }
      }
      out[rows, k] <- as.vector(Mk)
    }
  }
  out
}
