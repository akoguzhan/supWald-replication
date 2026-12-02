fit_gfe_given_gamma <- function(Y, X, gamma, G = max(gamma), ridge = 1e-10) {
  Y <- as.matrix(Y)
  N <- nrow(Y); Tobs <- ncol(Y); K <- dim(X)[3]
  alpha <- matrix(0, G, K)
  eta <- matrix(0, G, Tobs)
  for (g in seq_len(G)) {
    idx <- which(gamma == g)
    ng <- length(idx)
    if (ng == 0) stop("Empty group in fit_gfe_given_gamma.")
    Sxx <- matrix(0, K, K)
    Sxy <- numeric(K)
    for (tt in seq_len(Tobs)) {
      Xmat <- matrix(X[idx, tt, , drop = FALSE], nrow = ng, ncol = K)
      yvec <- Y[idx, tt]
      Xdd <- sweep(Xmat, 2, colMeans(Xmat), "-")
      ydd <- yvec - mean(yvec)
      Sxx <- Sxx + crossprod(Xdd)
      Sxy <- Sxy + as.numeric(crossprod(Xdd, ydd))
    }
    alpha[g, ] <- as.numeric(cw_solve(Sxx, Sxy, ridge = ridge))
    for (tt in seq_len(Tobs)) {
      Xmat <- matrix(X[idx, tt, , drop = FALSE], nrow = ng, ncol = K)
      eta[g, tt] <- mean(Y[idx, tt] - as.numeric(Xmat %*% alpha[g, ]))
    }
  }
  list(alphas = alpha, etas = eta)
}

gfe_unit_rss <- function(Y, X, alpha, eta) {
  Y <- as.matrix(Y)
  N <- nrow(Y); Tobs <- ncol(Y); G <- nrow(alpha)
  rss <- matrix(0, G, N)
  for (g in seq_len(G)) {
    for (i in seq_len(N)) {
      Xi <- cw_Xi(X, i)
      fitted <- as.numeric(Xi %*% alpha[g, ]) + eta[g, ]
      rss[g, i] <- sum((Y[i, ] - fitted)^2)
    }
  }
  rss
}

panel_clusterwise_regression_gfe <- function(Y, X, G, max_iter = 100, nstart = 10,
                                             init = c("random", "pcr"), ridge = 1e-10,
                                             keep_all_starts = FALSE) {
  Y <- as.matrix(Y)
  init <- match.arg(init)
  N <- nrow(Y)
  if (G > N) stop("G cannot exceed N.")
  best_loss <- Inf
  best_result <- NULL
  all_starts <- vector("list", nstart)
  for (start in seq_len(nstart)) {
    if (init == "pcr") {
      gamma <- tryCatch(panel_clusterwise_regression(Y, X, G, max_iter = 20, nstart = 1, ridge = ridge)$assignments,
                        error = function(e) sample(rep(seq_len(G), length.out = N)))
      if (length(unique(gamma)) < G) gamma <- sample(rep(seq_len(G), length.out = N))
    } else {
      gamma <- sample(rep(seq_len(G), length.out = N))
    }
    history <- list(gamma)
    alpha_history <- list()
    eta_history <- list()
    loss <- Inf
    converged <- FALSE
    for (iter in seq_len(max_iter)) {
      if (length(unique(gamma)) < G) break
      fit <- fit_gfe_given_gamma(Y, X, gamma, G, ridge = ridge)
      alpha_history[[iter]] <- fit$alphas
      eta_history[[iter]] <- fit$etas
      rss <- gfe_unit_rss(Y, X, fit$alphas, fit$etas)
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
      fit <- fit_gfe_given_gamma(Y, X, gamma, G, ridge = ridge)
      rss <- gfe_unit_rss(Y, X, fit$alphas, fit$etas)
      loss <- sum(rss[cbind(gamma, seq_len(N))])
      res <- list(alphas = fit$alphas, etas = fit$etas,
                  assignments = gamma, history = history,
                  alpha_history = alpha_history, eta_history = eta_history,
                  loss = loss, converged = converged, start = start)
      all_starts[[start]] <- res
      if (loss < best_loss) {
        best_loss <- loss
        best_result <- res
      }
    }
  }
  if (is.null(best_result)) stop("panel_clusterwise_regression_gfe failed: all starts produced empty or singular groups.")
  if (keep_all_starts) best_result$all_starts <- all_starts
  best_result
}

compute_truncation_set_gfe <- function(v, w, history, X, N = dim(X)[1],
                                       G = max(history[[1]]), Tobs = dim(X)[2], ridge = 1e-10) {
  forbidden <- list()
  M_proj <- length(history) - 1
  Vmat <- cw_matY(v, N, Tobs)
  Wmat <- cw_matY(w, N, Tobs)
  for (m in seq_len(M_proj)) {
    gamma_prev <- history[[m]]
    gamma_now <- history[[m + 1]]
    fit_v <- fit_gfe_given_gamma(Vmat, X, gamma_prev, G, ridge = ridge)
    fit_w <- fit_gfe_given_gamma(Wmat, X, gamma_prev, G, ridge = ridge)
    for (i in seq_len(N)) {
      Xi <- cw_Xi(X, i)
      v_i <- Vmat[i, ]
      w_i <- Wmat[i, ]
      g_curr <- gamma_now[i]
      lhs_v <- v_i - as.numeric(Xi %*% fit_v$alphas[g_curr, ] + fit_v$etas[g_curr, ])
      lhs_w <- w_i - as.numeric(Xi %*% fit_w$alphas[g_curr, ] + fit_w$etas[g_curr, ])
      for (g_alt in setdiff(seq_len(G), g_curr)) {
        rhs_v <- v_i - as.numeric(Xi %*% fit_v$alphas[g_alt, ] + fit_v$etas[g_alt, ])
        rhs_w <- w_i - as.numeric(Xi %*% fit_w$alphas[g_alt, ] + fit_w$etas[g_alt, ])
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