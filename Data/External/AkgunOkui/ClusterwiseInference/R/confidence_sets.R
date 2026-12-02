cw_connected_component_containing <- function(ci, point) {
  M <- cw_confidence_set_to_matrix(ci)
  if (nrow(M) == 0L || !is.finite(point)) return(c(NA_real_, NA_real_))
  hit <- which(M[, 1] <= point & point <= M[, 2])
  if (length(hit) > 0L) return(as.numeric(M[hit[1L], ]))
  mid <- rowMeans(M)
  j <- which.min(abs(mid - point))
  as.numeric(M[j, ])
}

cw_exact_ci_from_grid <- function(pfun, center, half_width,
                                  alpha = 0.05,
                                  grid_points = 151L,
                                  refine = FALSE,
                                  tol = 1e-5) {
  if (!is.finite(center) || !is.finite(half_width) || half_width <= 0) {
    return(list(
      intervals = cw_confidence_set_empty(),
      grid = data.frame(kappa = numeric(0), p_value = numeric(0), accepted = logical(0)),
      left_truncated = NA,
      right_truncated = NA
    ))
  }
  
  grid <- seq(center - half_width, center + half_width, length.out = grid_points)
  pvals <- vapply(grid, function(x) {
    out <- try(pfun(x), silent = TRUE)
    if (inherits(out, "try-error")) return(NA_real_)
    cw_safe_scalar(out)
  }, numeric(1))
  
  accepted <- is.finite(pvals) & pvals >= alpha
  if (!any(accepted)) {
    return(list(
      intervals = cw_confidence_set_empty(),
      grid = data.frame(kappa = grid, p_value = pvals, accepted = accepted),
      left_truncated = FALSE,
      right_truncated = FALSE
    ))
  }
  
  # Helper to refine a boundary where the sign changes.  This is optional
  # because exact p-values are themselves numerical and may be mildly noisy.
  refine_boundary <- function(a, b) {
    if (!isTRUE(refine)) return(mean(c(a, b)))
    f <- function(z) pfun(z) - alpha
    val <- try(uniroot(f, interval = c(a, b), tol = 1e-5)$root, silent = TRUE)
    if (inherits(val, "try-error") || !is.finite(val)) return(mean(c(a, b)))
    val
  }
  
  runs <- list()
  i <- 1L
  n <- length(grid)
  while (i <= n) {
    if (!accepted[i]) {
      i <- i + 1L
      next
    }
    start <- i
    while (i < n && accepted[i + 1L]) i <- i + 1L
    end <- i
    
    lo <- grid[start]
    hi <- grid[end]
    if (start > 1L && is.finite(pvals[start - 1L])) {
      lo <- refine_boundary(grid[start - 1L], grid[start])
    }
    if (end < n && is.finite(pvals[end + 1L])) {
      hi <- refine_boundary(grid[end], grid[end + 1L])
    }
    runs[[length(runs) + 1L]] <- c(lo, hi)
    i <- i + 1L
  }
  
  M <- do.call(rbind, runs)
  list(
    intervals = cw_matrix_to_intervals(M),
    grid = data.frame(kappa = grid, p_value = pvals, accepted = accepted),
    left_truncated = isTRUE(accepted[1L]),
    right_truncated = isTRUE(accepted[n])
  )
}

# GENERAL-COVARIANCE CHANGE: Lambda_hat (PCR, Var of S = (X_i'y_i)_i),
# Upsilon_hat (TSK, Var of beta_hat) and Lambda_times (GFE, a function
# returning Var(y | X) %*% B) select the general decomposition; with all NULL
# the original homoskedastic construction is used. For GFE, Sigma_hat should
# then be cw_gfe_sigma_from_lambda(), as in perform_gfe_test().
cw_selective_test_given_fit <- function(estimator, Y, X, G, R, rvec, fitted,
                                     Sigma_hat, ridge = 1e-10,
                                     Lambda_hat = NULL, Upsilon_hat = NULL,
                                     Lambda_times = NULL) {
  R <- as.matrix(R)
  rvec <- as.numeric(rvec)
  assignments <- as.integer(fitted$assignments)
  alpha_mat <- as.matrix(fitted$alphas)
  alpha_hat <- cw_stack_alpha(alpha_mat)
  
  if (estimator == "TSK") {
    beta_hat <- if (!is.null(fitted$unit_slopes)) fitted$unit_slopes else ols_est(Y, X)
    Sigma_metric <- Reduce("+", lapply(seq_len(nrow(Y)), function(i) crossprod(cw_Xi(X, i)))) / nrow(Y)
    D_big <- cw_make_D_big(assignments, G, dim(X)[3])
    A_list <- generate_projection_matrices_tsk(fitted$history, G, dim(X)[3])
    pd <- compute_phi_decomposition_tsk(
      R = R, r = rvec, Sigma_hat = Sigma_hat,
      beta_hat = as.numeric(t(beta_hat)),
      N = nrow(Y), Tobs = ncol(Y), D_big = D_big,
      assignments = assignments, Sigma_metric = Sigma_metric,
      ridge = ridge, Upsilon_hat = Upsilon_hat
    )
    phi_intervals <- compute_truncation_set_tsk(
      pd$v, pd$w, fitted$history, A_list, nrow(Y), G
    )
  } else if (estimator == "PCR") {
    pd <- compute_phi_decomposition_pcr(
      R = R, r = rvec, Sigma_hat = Sigma_hat,
      Y = Y, X = X, gamma = assignments,
      ridge = ridge, Lambda_hat = Lambda_hat
    )
    phi_intervals <- compute_truncation_set_pcr(
      pd$v, pd$w, history = fitted$history, X = X, G = G,
      ridge = ridge
    )
  } else if (estimator == "GFE") {
    pd <- compute_phi_decomposition_gfe_exact(
      R = R, r = rvec, Sigma_hat = Sigma_hat,
      Y = Y, X = X, gamma = assignments,
      ridge = ridge, Lambda_times = Lambda_times
    )
    phi_intervals <- compute_truncation_set_gfe(
      pd$v, pd$w, history = fitted$history, X = X, G = G,
      ridge = ridge
    )
  } else {
    stop("Unknown estimator: ", estimator)
  }
  
  H_obs <- pd$statistic
  pval <- cw_selective_chisq_pvalue(H_obs, nrow(R), phi_intervals)
  list(
    statistic = H_obs,
    truncation_phi = phi_intervals,
    truncation = cw_phi_to_stat_intervals(phi_intervals),
    p.value = pval,
    alpha_hat = alpha_hat,
    alpha_mat = alpha_mat,
    Sigma_hat = Sigma_hat,
    assignments = assignments,
    decomposition = pd,
    estimator = estimator
  )
}

cw_naive_test_given_fit <- function(R, rvec, alpha_hat, Sigma_hat, ridge = 1e-10) {
  R <- as.matrix(R)
  d <- as.numeric(R %*% alpha_hat - as.numeric(rvec))
  S_R <- cw_ridge(R %*% Sigma_hat %*% t(R), ridge = ridge)
  stat <- as.numeric(t(d) %*% cw_solve(S_R, d, ridge = ridge))
  list(statistic = stat, p.value = pchisq(stat, df = nrow(R), lower.tail = FALSE))
}

cw_confidence_set_empty <- function() {
  intervals::Intervals(matrix(numeric(0), ncol = 2))
}

cw_confidence_set_to_matrix <- function(ci) {
  if (inherits(ci, "Intervals")) return(as.matrix(ci))
  if (is.null(ci)) return(matrix(numeric(0), ncol = 2))
  if (length(ci) == 2L && !anyNA(ci)) return(matrix(as.numeric(ci), ncol = 2, byrow = TRUE))
  matrix(numeric(0), ncol = 2)
}

cw_confidence_set_contains <- function(ci, truth) {
  if (!is.finite(truth)) return(NA_real_)
  M <- cw_confidence_set_to_matrix(ci)
  if (nrow(M) == 0L) return(NA_real_)
  as.numeric(any(M[, 1] <= truth & truth <= M[, 2]))
}

cw_confidence_set_length <- function(ci) {
  M <- cw_confidence_set_to_matrix(ci)
  if (nrow(M) == 0L) return(NA_real_)
  if (any(is.infinite(M))) return(Inf)
  sum(M[, 2] - M[, 1])
}

cw_tail_prob_fixed_trunc <- function(h, df, truncation) {
  if (!is.finite(h) || h < 0) return(NA_real_)
  if (is.null(truncation)) return(1 - pchisq(h, df = df))
  gestat <- intervals::Intervals(c(h, Inf))
  numer <- suppressWarnings(intervals::interval_intersection(gestat, truncation))
  if (is.null(numer) || nrow(as.matrix(numer)) == 0L) return(0)
  TChisqRatioApprox(df, numer, truncation)
}

cw_critical_value_fixed_trunc <- function(df, truncation, alpha_test,
                                          upper_init = 10,
                                          upper_max = 1e6,
                                          tol = 1e-6) {
  f <- function(x) cw_tail_prob_fixed_trunc(x, df, truncation) - alpha_test
  f0 <- f(0)
  if (!is.finite(f0)) return(NA_real_)
  if (f0 < 0) return(NA_real_)
  
  upper <- upper_init
  fu <- f(upper)
  while (is.finite(fu) && fu > 0 && upper < upper_max) {
    upper <- upper * 2
    fu <- f(upper)
  }
  if (!is.finite(fu)) return(NA_real_)
  if (upper >= upper_max && fu > 0) return(Inf)
  
  uniroot(f, interval = c(0, upper), tol = tol)$root
}

# Fixed-truncation approximation used in the Monte Carlo simulations.
# It inverts the conditional tail probability h -> P(Q >= h | Q in truncation).
# It does NOT require candidate h values to belong to the fixed truncation set.
cw_selective_ci_fixed_trunc <- function(R, alpha_hat, Sigma_hat, truncation,
                                        conf_level = 0.95,
                                        tol = 1e-6) {
  R <- as.matrix(R)
  if (nrow(R) != 1L) return(c(NA_real_, NA_real_))
  if (is.null(alpha_hat) || is.null(Sigma_hat) || anyNA(Sigma_hat)) return(c(NA_real_, NA_real_))
  
  est <- as.numeric(R %*% alpha_hat)
  var_est <- as.numeric(R %*% Sigma_hat %*% t(R))
  if (!is.finite(est) || !is.finite(var_est) || var_est <= 0) return(c(NA_real_, NA_real_))
  
  crit <- if (is.null(truncation)) {
    qchisq(conf_level, df = 1)
  } else {
    cw_critical_value_fixed_trunc(
      df = 1,
      truncation = truncation,
      alpha_test = 1 - conf_level,
      tol = tol
    )
  }
  
  if (is.na(crit)) return(c(NA_real_, NA_real_))
  if (is.infinite(crit)) return(c(-Inf, Inf))
  
  half <- sqrt(crit * var_est)
  c(est - half, est + half)
}

cw_matrix_to_intervals <- function(M) {
  if (is.null(M) || nrow(M) == 0L) return(cw_confidence_set_empty())
  suppressWarnings(intervals::reduce(intervals::Intervals(M), check_valid = FALSE))
}

# ==============================================================================
# Confidence sets for a single linear restriction c'theta, obtained by test
# inversion with the full-line truncation set (valid in theory), and the
# hybrid sets of McCloskey (2024, Biometrika) modified so that they agree with
# the selective p-value at the hypothesized value r0.
#
# Notation (single restriction, R is 1 x GK): t = R theta_hat, omega^2 =
# Var(t) (the 1 x 1 Omega of the decomposition), r0 the null value of the
# reported test. Along the perturbation path at r0, t(phi) = r0 + phi omega j0
# with j0 = sign(t - r0) and y(phi) = w + phi v. The set of y on this line does
# not depend on the hypothesized value, so the selection event defines one set
# A of values of t (the "line truncation set"), computed once from both
# half-lines (v and -v).
#
# For a hypothesized value theta, with phi = |t - theta| / omega and
# j = sign(t - theta), the selective p-value of the paper is
#   p_sel(theta) = P(chi_1 >= phi | chi_1 in T(theta)),
#   T(theta) = {phi' >= 0 : theta + phi' omega j in A},
# which at theta = r0 is exactly the p-value of cw_selective_test_given_fit().
#
# Hybrid test at theta with error gamma in [0, alpha): the projection interval
# t +- kappa_gamma omega covers c'theta(gamma_hat) with probability >= 1 - gamma
# whatever partition is selected (Scheffe bound: kappa_gamma^2 is the
# 1 - gamma quantile of chi^2_df, df = dimension of the statistic S on which
# all group contrasts are linear: NK for PCR and TSK, NT for GFE; a sharper
# sup-over-partitions quantile can be passed as projection_quantile). The test
# rejects if phi > kappa_gamma, and otherwise if the p-value conditional on
# T(theta) intersected with [0, kappa_gamma] is at most (alpha-gamma)/(1-gamma).
# Its size is at most gamma + (1-gamma)(alpha-gamma)/(1-gamma) = alpha.
# Equivalently it rejects iff pi(theta) = gamma + (1-gamma) p_cond(theta) <= alpha
# (pi = 0 outside the projection interval).
#
# The error gamma depends on theta: gamma(theta) = gamma_bar min{1, |theta-r0|/delta}.
#   * gamma(r0) = 0, so the test at r0 is the paper's selective test: r0 is
#     excluded iff the reported selective p-value is <= alpha (property 1).
#   * Every test has level alpha, so coverage is >= 1 - alpha at every theta.
#   * Outside [r0 - delta, r0 + delta] the set lies in t +- kappa_{gamma_bar} omega,
#     so its length is at most 2 delta + 2 kappa_{gamma_bar} omega and its
#     expected length is finite (property 2).
# The set need not be an interval; it is returned as a union of intervals.
# method = "selective" sets gamma = 0 everywhere: the valid selective set by
# full test inversion, which can be unbounded (Kivaranovic and Leeb, 2021).
# ==============================================================================

# Truncation set of the full line through y in t-space, as a two-column matrix.
# Tp (optional) is the phi-truncation set along +v already computed by the
# selective test; only the -v half-line is then computed here.
cw_line_truncation_set <- function(estimator, Y, X, G, fitted, pd, r0, omega,
                                   Tp = NULL, ridge = 1e-10) {
  v <- pd$v; w <- pd$w
  trunc_fun <- switch(
    estimator,
    PCR = function(vv) compute_truncation_set_pcr(vv, w, history = fitted$history, X = X, G = G, ridge = ridge),
    TSK = function(vv) {
      A_list <- generate_projection_matrices_tsk(fitted$history, G, dim(X)[3])
      compute_truncation_set_tsk(vv, w, fitted$history, A_list, nrow(as.matrix(Y)), G)
    },
    GFE = function(vv) compute_truncation_set_gfe(vv, w, history = fitted$history, X = X, G = G, ridge = ridge),
    stop("Unknown estimator: ", estimator)
  )
  j0 <- sign(as.numeric(pd$direction)[1L]); if (j0 == 0) j0 <- 1
  Tp <- if (is.null(Tp)) as.matrix(trunc_fun(v)) else as.matrix(Tp)
  Tm <- as.matrix(trunc_fun(-v))
  to_t <- function(M, s) {
    if (nrow(M) == 0L) return(matrix(numeric(0), ncol = 2))
    E <- cbind(r0 + s * M[, 1] * omega * j0, r0 + s * M[, 2] * omega * j0)
    cbind(pmin(E[, 1], E[, 2]), pmax(E[, 1], E[, 2]))
  }
  A <- rbind(to_t(Tp, 1), to_t(Tm, -1))
  if (nrow(A) == 0L) return(A)
  as.matrix(suppressWarnings(intervals::reduce(intervals::Intervals(A), check_valid = FALSE)))
}

# log P(a <= |N(0,1)| <= b) for 0 <= a <= b (vectorized), computed in the tail
# that keeps precision.
cw_log_absnorm_mass <- function(a, b) {
  la <- stats::pnorm(a, lower.tail = FALSE, log.p = TRUE)
  lb <- stats::pnorm(b, lower.tail = FALSE, log.p = TRUE)
  out <- log(2) + la + log1p(-exp(pmin(lb - la, 0)))
  out[!(b > a)] <- -Inf
  out
}

cw_logsumexp <- function(x) {
  m <- max(x)
  if (!is.finite(m)) return(-Inf)
  m + log(sum(exp(x - m)))
}

# pi(theta) of the hybrid test (gamma = 0: the selective p-value), with the
# truncated chi_1 tail computed in closed form.
cw_hybrid_pi <- function(theta, t_obs, omega, A, gamma = 0, kappa = Inf) {
  phi_obs <- abs(t_obs - theta) / omega
  if (is.finite(kappa) && phi_obs > kappa) return(0)
  if (nrow(A) == 0L) return(NA_real_)
  if (t_obs >= theta) {
    lo <- (A[, 1] - theta) / omega; hi <- (A[, 2] - theta) / omega
  } else {
    lo <- (theta - A[, 2]) / omega; hi <- (theta - A[, 1]) / omega
  }
  lo <- pmax(lo, 0); hi <- pmin(hi, kappa)
  keep <- hi > lo
  if (!any(keep)) return(NA_real_)
  lo <- lo[keep]; hi <- hi[keep]
  den <- cw_logsumexp(cw_log_absnorm_mass(lo, hi))
  num <- cw_logsumexp(cw_log_absnorm_mass(pmax(lo, phi_obs), hi))
  if (!is.finite(den)) return(NA_real_)
  p_cond <- if (is.finite(num)) min(1, exp(num - den)) else 0
  gamma + (1 - gamma) * p_cond
}

# Selective test (paper's p-value) for the single restriction R theta = r0,
# from a fit of perform_*_test() when available, otherwise recomputed.
cw_hybrid_ci <- function(estimator, Y, X, G, R, r0 = 0, fitted, Sigma_hat,
                         alpha = 0.05,
                         method = c("hybrid", "selective"),
                         gamma_bar = alpha / 10,
                         delta_mult = stats::qnorm(1 - alpha / 2),
                         df_proj = NULL,
                         projection_quantile = NULL,
                         selective_range = 50,
                         grid_points = 401L,
                         refine = TRUE,
                         Lambda_hat = NULL, Upsilon_hat = NULL, Lambda_times = NULL,
                         sel = NULL, line_truncation = NULL,
                         ridge = 1e-10) {
  method <- match.arg(method)
  R <- as.matrix(R)
  if (nrow(R) != 1L) stop("cw_hybrid_ci() is for a single linear restriction (one row of R).")
  if (gamma_bar < 0 || gamma_bar >= alpha) stop("gamma_bar must lie in [0, alpha).")
  Y <- as.matrix(Y)
  N <- nrow(Y); Tobs <- ncol(Y); K <- dim(X)[3]

  # The paper's selective test of R theta = r0 (property 1 refers to it).
  # sel may be the output of perform_*_test() or cw_selective_test_given_fit()
  # for the same R and r0; it must contain decomposition, truncation_phi and p.value.
  if (is.null(sel)) {
    sel <- cw_selective_test_given_fit(estimator, Y, X, G, R, r0, fitted, Sigma_hat,
                                       ridge = ridge, Lambda_hat = Lambda_hat,
                                       Upsilon_hat = Upsilon_hat, Lambda_times = Lambda_times)
  }
  pd <- sel$decomposition
  t_obs <- as.numeric(R %*% pd$theta_hat)
  omega2 <- if (!is.null(pd$Omega_R)) as.numeric(pd$Omega_R) else
    as.numeric(cw_ridge(R %*% Sigma_hat %*% t(R), ridge))
  omega <- sqrt(omega2)
  A <- if (!is.null(line_truncation)) line_truncation else
    cw_line_truncation_set(estimator, Y, X, G, fitted, pd, r0, omega,
                           Tp = sel$truncation_phi, ridge = ridge)

  if (is.null(df_proj)) df_proj <- if (estimator == "GFE") N * Tobs else N * K
  kappa_fun <- if (!is.null(projection_quantile)) projection_quantile else
    function(g) if (g <= 0) Inf else sqrt(stats::qchisq(1 - g, df = df_proj))
  delta <- delta_mult * omega
  gamma_of <- if (method == "hybrid") function(th) gamma_bar * min(1, abs(th - r0) / delta) else function(th) 0

  pfun <- function(th) {
    if (abs(th - r0) <= 1e-12 * max(1, abs(r0))) return(sel$p.value)
    g <- gamma_of(th)
    cw_hybrid_pi(th, t_obs, omega, A, gamma = g, kappa = kappa_fun(g))
  }

  if (method == "hybrid") {
    k_bar <- kappa_fun(gamma_bar)
    lo <- min(r0 - delta, t_obs - k_bar * omega)
    hi <- max(r0 + delta, t_obs + k_bar * omega)
  } else {
    lo <- min(r0, t_obs) - selective_range * omega
    hi <- max(r0, t_obs) + selective_range * omega
  }
  # Grid: uniform, plus the ends of the line truncation set and r0, t_obs.
  extra <- as.numeric(A); extra <- extra[is.finite(extra) & extra > lo & extra < hi]
  grid <- sort(unique(c(seq(lo, hi, length.out = grid_points), extra, r0, t_obs)))
  pv <- vapply(grid, function(z) { out <- try(pfun(z), silent = TRUE); if (inherits(out, "try-error")) NA_real_ else out }, numeric(1))
  acc <- is.finite(pv) & pv > alpha
  r0_idx <- match(r0, grid)
  r0_rejected <- !acc[r0_idx]

  boundary <- function(a, b) {
    if (abs(a - r0) < 1e-12) return(a)
    if (abs(b - r0) < 1e-12) return(b)
    if (!isTRUE(refine)) return((a + b) / 2)
    f <- function(z) { val <- pfun(z); if (!is.finite(val)) -alpha else val - alpha }
    fa <- f(a); fb <- f(b)
    if (!is.finite(fa) || !is.finite(fb) || sign(fa) == sign(fb)) return((a + b) / 2)
    stats::uniroot(f, c(a, b), tol = 1e-8 * max(1, omega))$root
  }
  runs <- list(); i <- 1L; n <- length(grid)
  while (i <= n) {
    if (!acc[i]) { i <- i + 1L; next }
    s <- i
    while (i < n && acc[i + 1L]) i <- i + 1L
    e <- i
    a <- if (s > 1L) boundary(grid[s - 1L], grid[s]) else grid[s]
    b <- if (e < n) boundary(grid[e], grid[e + 1L]) else grid[e]
    runs[[length(runs) + 1L]] <- c(a, b)
    i <- i + 1L
  }
  M <- if (length(runs)) do.call(rbind, runs) else matrix(numeric(0), ncol = 2)
  # When the selective test rejects at r0, r0 is a grid point outside every
  # run; an interval may end at r0, in which case r0 is an open endpoint.
  r0_in <- !r0_rejected
  open_left <- method == "selective" && isTRUE(acc[1L])
  open_right <- method == "selective" && isTRUE(acc[n])
  if (nrow(M) && open_left) M[1, 1] <- -Inf
  if (nrow(M) && open_right) M[nrow(M), 2] <- Inf
  list(
    intervals = if (nrow(M)) intervals::Intervals(M) else cw_confidence_set_empty(),
    length = if (nrow(M)) sum(M[, 2] - M[, 1]) else 0,
    method = method,
    estimate = t_obs,
    omega = omega,
    r0 = r0,
    p_value_r0 = sel$p.value,
    r0_in_set = r0_in,
    r0_excluded_point = r0_rejected,
    agrees_with_p_value = (r0_in == (sel$p.value > alpha)),
    length_bound = if (method == "hybrid") 2 * delta + 2 * kappa_fun(gamma_bar) * omega else Inf,
    delta = delta,
    gamma_bar = if (method == "hybrid") gamma_bar else 0,
    kappa_bar = if (method == "hybrid") kappa_fun(gamma_bar) else Inf,
    df_proj = df_proj,
    left_open = open_left,
    right_open = open_right,
    line_truncation = A,
    selective_test = sel
  )
}

# Containment that respects a point r0 removed from the set.
cw_ci_set_contains <- function(ci, truth, tol = 1e-12) {
  if (!is.finite(truth)) return(NA_real_)
  if (isTRUE(ci$r0_excluded_point) && abs(truth - ci$r0) <= tol * max(1, abs(ci$r0))) return(0)
  cw_confidence_set_contains(ci$intervals, truth)
}

# Both sets from one computation of the line truncation set. args: the
# arguments of cw_hybrid_ci() other than method, line_truncation.
cw_ci_sets <- function(...) {
  args <- list(...)
  args$method <- NULL; args$line_truncation <- NULL
  h <- do.call(cw_hybrid_ci, c(args, list(method = "hybrid")))
  args$sel <- h$selective_test
  args$line_truncation <- h$line_truncation
  s <- do.call(cw_hybrid_ci, c(args, list(method = "selective")))
  list(hybrid = h, selective = s)
}

# Convenience wrapper for the output of perform_tsk_test(), perform_pcr_test()
# or perform_gfe_test() for a single restriction R theta = rvec: reuses the
# fitted clustering, the decomposition and the truncation set of the test.
cw_ci_sets_from_test <- function(estimator, res, Y, X, G, R, rvec, ...) {
  fitted <- switch(estimator, TSK = res$tsk_out, PCR = res$pcr_out, GFE = res$gfe_out,
                   stop("Unknown estimator: ", estimator))
  cw_ci_sets(estimator = estimator, Y = Y, X = X, G = G, R = R, r0 = as.numeric(rvec),
             fitted = fitted, Sigma_hat = res$Sigma_hat, sel = res, ...)
}
