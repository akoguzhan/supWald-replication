# ==============================================================================
# Feasible tests with estimated long-run covariance matrices.
#
# Every feasible procedure estimates the covariance matrices from the simulated
# panel. Procedures with known covariance matrices are benchmarks only.
#
# Data. Location model under the null of homogeneity, errors
#   eps_it = rho * eps_i,t-1 + u_it,   u_it ~ N(0, (1 - rho)^2 Omega_i),
# so that the long-run covariance matrix of eps_it is Omega_i, and scaled
# averages X_i = sqrt(T) mean_t(eps_it).
#
# Long-run covariance estimators.
#   EWC (proposed): Omega_hat_i = K^-1 sum_{j<=K} Lambda_ij Lambda_ij',
#     Lambda_ij = sqrt(2/T) sum_t cos{pi j (t - 1/2)/T} (eps_it - mean_i),
#     K by the testing-optimal rule of Sun (2013) applied to the
#     cross-sectional average, K >= q + 4, K <= T - 1 (as PanelKmeansInference).
#     Under Gaussian errors K Omega_hat_i ~ Wishart(Omega_i, K) exactly for
#     rho = 0 and approximately (fixed K, large T) for rho != 0, independent
#     of X_i.
#   Bartlett (current applications): estimate_lrv() with LRV_BANDWIDTH_RULE.
#   Pooled versions average the unit-level estimates (EWC: nK degrees of
#   freedom).
#
# Part A. Heterogeneous covariance matrices, q = G = 2 (arrays of
#   02_location_robustness.R): rho in {0, 0.5},
#   (n, T) in {(30,80), (50,200), (50,500), (100,500)}.
# Part B. Common covariance matrix Sigma0 (pivotal case), q = G = 2, same grid.
# Part C. Application-like heterogeneous designs, G in {2, 3}:
#   industry-like q = 4, n = 49, T = 504, rho in {0, 0.2};
#   OECD-like     q = 3, n = 29, T = 80,  rho in {0.5, 0.8}.
#   The rho = 0.8 cells are run but not reported in the paper tables
#   (make_paper_output.R drops them); the paper only states that the feasible
#   tests over-reject there because of the difficulty of estimating long-run
#   covariance matrices from short, highly persistent series.
#
# Procedures (all use the same weighted Lloyd routine with the same starts):
#   MC-known       benchmark: weights V_i^-1, references N(0, V_i), where
#                  V_i = Var(X_i) is the exact finite-T covariance (= Omega_i if rho = 0)
#   MC-Bartlett    plug-in Monte Carlo test with unit-level Bartlett weights
#   MC-EWC         plug-in Monte Carlo test with unit-level EWC weights
#   MC-EWC-W       proposed: weights Omega_hat_i^-1 (EWC); each reference sample
#                  draws X_i^(b) ~ N(0, Omega_hat_i) and
#                  K Omega_hat_i^(b) ~ Wishart(Omega_hat_i, K), and is clustered
#                  with weights (Omega_hat_i^(b))^-1
#   AS-H-known     benchmark (Part A): AS-H with the known V_i
#   AS-H-EWC       Part A: AS-H with EWC weights
# Part B procedures:
#   AS-P-known     benchmark (known V_i)
#   AS-P-Bartlett  AS-P with pooled Bartlett estimate
#   AS-P-EWC       AS-P with pooled EWC estimate
#   MC-EWC-W       Monte Carlo test with pooled EWC weights; references draw
#                  X^(b) ~ N(0, Omega_hat) and nK Omega_hat^(b) ~ Wishart(Omega_hat, nK)
#                  (exact under Gaussian errors with rho = 0)
#
# Settings (environment variables):
#   SUPWALD_MODE               paper (default) or quick
#   SUPWALD_ESTCOV_REPS        replications per cell (paper 500, quick 40)
#   SUPWALD_ESTCOV_MC_DRAWS    Monte Carlo draws B (paper 199, quick 39)
#   SUPWALD_ESTCOV_GP_DRAWS    Gaussian-process draws of AS-H-EWC (paper 10000, quick 2000)
#   SUPWALD_ESTCOV_ASH_GRID    directions of AS-H-EWC (paper 181, quick 121)
#   SUPWALD_ESTCOV_NSTART      random starts of weighted Lloyd (10)
#   SUPWALD_ESTCOV_PARTS       comma list of parts to run, default A,B,C
# Results: Simulation/Results/location_estimated_covariance_{raw,summary}.csv,
#          ..._diagnostics.csv and the .xlsx bundle. Checkpointed.
# ==============================================================================

if (!requireNamespace("here", quietly = TRUE)) install.packages("here", repos = "https://cloud.r-project.org")
source(here::here("R", "00_config.R"))
source(sw_path("R", "packages.R"))
source(sw_path("R", "core_utils.R"))
source(sw_path("R", "progress_utils.R"))
source(sw_path("R", "parallel_utils.R"))
source(sw_path("R", "asymptotic_tests.R"))
source(sw_path("R", "simulation_dgps_v2.R"))
source(sw_path("R", "feasible_covariance.R"))

sw_prepare_parallel(); sw_parallel_status()
OUTPUT_DIR <- SIM_RESULTS_DIR
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

env_int <- function(name, paper, quick) {
  as.integer(Sys.getenv(name, unset = as.character(if (MODE == "quick") quick else paper)))
}
ESTCOV_REPS <- env_int("SUPWALD_ESTCOV_REPS", 500L, 40L)
ESTCOV_B <- env_int("SUPWALD_ESTCOV_MC_DRAWS", 199L, 39L)
ESTCOV_GP_DRAWS <- env_int("SUPWALD_ESTCOV_GP_DRAWS", 10000L, 2000L)
ESTCOV_NSTART <- env_int("SUPWALD_ESTCOV_NSTART", 10L, 10L)
ESTCOV_ASH_GRID <- env_int("SUPWALD_ESTCOV_ASH_GRID", 181L, 121L)   # directions of AS-H-EWC
PARTS <- trimws(strsplit(Sys.getenv("SUPWALD_ESTCOV_PARTS", unset = "A,B,C"), ",", fixed = TRUE)[[1L]])
BURN_IN <- 100L
BLOCK <- 10L
SEED_ESTCOV <- 727272L
stopifnot(ESTCOV_B >= 19L, ESTCOV_B <= 999L, ESTCOV_REPS >= 1L, ESTCOV_REPS <= 4999L,
          all(PARTS %in% c("A", "B", "C")))

# ------------------------------------------------------------------------------
# Covariance arrays (n x q x q).
# ------------------------------------------------------------------------------
SIGMA0 <- function(q) { S <- matrix(0.5, q, q); diag(S) <- 1; S }
make_array <- function(n, q, type, seed) {
  if (q == 2L && type %in% c("common_shape", "heterogeneous_shape")) {
    return(sim_make_covariance_array(n, type, seed = seed))      # arrays of script 02
  }
  A <- array(NA_real_, c(n, q, q))
  set.seed(seed)
  for (i in seq_len(n)) {
    A[i, , ] <- switch(type,
      common = SIGMA0(q),
      common_shape = exp(stats::runif(1, -0.7, 0.7)) * SIGMA0(q),
      heterogeneous_shape = {
        Q <- qr.Q(qr(matrix(stats::rnorm(q * q), q)))
        e <- c(1, stats::runif(q - 1L, 0.25, 1))
        exp(stats::runif(1, -0.35, 0.35)) * Q %*% diag(e, q) %*% t(Q)
      })
  }
  A
}

# ------------------------------------------------------------------------------
# Data, estimators and Wishart draws.
# ------------------------------------------------------------------------------
sim_panel <- function(Om, Tobs, rho) {                    # returns n x q x T
  n <- dim(Om)[1L]; q <- dim(Om)[2L]; TT <- Tobs + BURN_IN
  U <- array(0, c(n, q, TT))
  for (i in seq_len(n)) U[i, , ] <- t(chol((1 - rho)^2 * Om[i, , ])) %*% matrix(stats::rnorm(q * TT), q)
  e <- matrix(0, n, q)
  if (rho != 0) for (i in seq_len(n)) e[i, ] <- t(chol((1 - rho)^2 * Om[i, , ] / (1 - rho^2))) %*% stats::rnorm(q)
  out <- array(0, c(n, q, Tobs))
  for (t in seq_len(TT)) {
    e <- rho * e + U[, , t]
    if (t > BURN_IN) out[, , t - BURN_IN] <- e
  }
  out
}

# Shared estimator code (R/feasible_covariance.R), as in the applications.
sun_K <- function(Xbar, Tobs, Kmin) fc_sun_K(Xbar, Tobs, Kmin = Kmin)
ewc_array <- function(eps, K) {                             # eps: n x q x T
  B <- fc_ewc_blocks(eps, K)
  O <- array(NA_real_, c(length(B), nrow(B[[1L]]), nrow(B[[1L]])))
  for (i in seq_along(B)) O[i, , ] <- B[[i]]
  O
}

bartlett_array <- function(eps, bw) {
  n <- dim(eps)[1L]; q <- dim(eps)[2L]
  O <- array(NA_real_, c(n, q, q))
  for (i in seq_len(n)) O[i, , ] <- estimate_lrv(eps[i, , ], bandwidth = bw)
  O
}

# Precision and Cholesky factors are stored flattened: an n x q^2 matrix whose
# column (a - 1) + q (b - 1) + 1 holds element (a, b) of each unit's matrix.
flat <- function(A) matrix(A, nrow = dim(A)[1L])
inv_flat <- function(O) {                                   # O: n x q x q -> flattened inverses
  n <- dim(O)[1L]; q <- dim(O)[2L]
  t(vapply(seq_len(n), function(i) as.vector(solve(force_pd(O[i, , ]))), numeric(q * q)))
}
chol_flat <- function(O) {                                  # lower Cholesky factors, flattened
  n <- dim(O)[1L]; q <- dim(O)[2L]
  t(vapply(seq_len(n), function(i) as.vector(t(chol(force_pd(O[i, , ])))), numeric(q * q)))
}
mult_rows <- function(Mf, X) {                              # rowwise M_i X_i, M flattened
  q <- ncol(X); out <- matrix(0, nrow(X), q)
  for (a in seq_len(q)) for (b in seq_len(q)) out[, a] <- out[, a] + Mf[, a + q * (b - 1L)] * X[, b]
  out
}
draw_gauss <- function(Lf, q) mult_rows(Lf, matrix(stats::rnorm(nrow(Lf) * q), ncol = q))
draw_wishart_inv <- function(O, df) {                       # flattened inverses of Wishart(O_i, df)/df
  n <- dim(O)[1L]; q <- dim(O)[2L]
  t(vapply(seq_len(n), function(i) as.vector(solve(stats::rWishart(1L, df, O[i, , ])[, , 1L] / df)),
           numeric(q * q)))
}
rep_flat <- function(M, n) matrix(as.vector(M), nrow = n, ncol = length(M), byrow = TRUE)

# ------------------------------------------------------------------------------
# Weighted Kmeans (Lloyd) for general q and G, vectorized over units.
# Pf: flattened precision matrices. starts: list of G-vectors of unit indices
# (the common auxiliary randomization of the Monte Carlo test). Returns the
# optimized Wald statistic W = obj(1 center) - obj(G centers). The routine is
# invariant to common translations and scalings of X, to common rescalings of
# the weights and, with common weights, to common linear transformations; it
# initializes at data points and stops when the assignments no longer change.
# ------------------------------------------------------------------------------
weighted_W <- function(X, Pf, starts, iter_max = ITER_MAX) {
  X <- as.matrix(X); n <- nrow(X); q <- ncol(X); G <- length(starts[[1L]])
  ia <- rep(seq_len(q), q); ib <- rep(seq_len(q), each = q)
  PX <- mult_rows(Pf, X)
  quad <- function(cen) { D <- X - matrix(cen, n, q, byrow = TRUE); rowSums(Pf * D[, ia] * D[, ib]) }
  centers <- function(cl) {
    Sg <- rowsum(Pf, cl, reorder = TRUE); Rg <- rowsum(PX, cl, reorder = TRUE)
    t(vapply(seq_len(G), function(g) solve(matrix(Sg[g, ], q), Rg[g, ]), numeric(q)))
  }
  obj1 <- sum(quad(solve(matrix(colSums(Pf), q), colSums(PX))))
  best <- Inf
  for (s in seq_along(starts)) {
    C <- X[starts[[s]], , drop = FALSE]
    cl_old <- integer(n); ok <- TRUE
    for (it in seq_len(iter_max)) {
      D <- vapply(seq_len(G), function(g) quad(C[g, ]), numeric(n))
      cl <- max.col(-D, ties.method = "first")
      if (any(tabulate(cl, nbins = G) == 0L)) { ok <- FALSE; break }
      C <- centers(cl)
      if (identical(cl, cl_old)) break
      cl_old <- cl
    }
    if (!ok) next
    D <- vapply(seq_len(G), function(g) quad(C[g, ]), numeric(n))
    obj <- sum(D[cbind(seq_len(n), max.col(-D, ties.method = "first"))])
    if (obj < best) best <- obj
  }
  if (!is.finite(best)) return(NA_real_)
  obj1 - best
}
make_starts <- function(n, G, nstart, seed) {
  old <- if (exists(".Random.seed", envir = .GlobalEnv)) get(".Random.seed", envir = .GlobalEnv) else NULL
  set.seed(seed)
  out <- lapply(seq_len(nstart), function(s) sample.int(n, G))
  if (!is.null(old)) assign(".Random.seed", old, envir = .GlobalEnv)
  out
}

# Generic Monte Carlo reference: X^(b) ~ N(0, Omega_i) via the flattened
# Cholesky factors Lf, clustered with weights weight_fun() (a fixed flattened
# matrix, or a fresh Wishart-based draw).
mc_refs <- function(Lf, q, weight_fun, starts, B, seed) {
  vapply(seq_len(B), function(b) {
    set.seed(seed + b)
    weighted_W(draw_gauss(Lf, q), weight_fun(), starts)
  }, numeric(1L))
}

# ------------------------------------------------------------------------------
# Cells.
# ------------------------------------------------------------------------------
NT <- data.frame(N = c(30L, 50L, 50L, 100L), T = c(80L, 200L, 500L, 500L))
cells <- list()
add_cell <- function(part, cov, q, G, N, Tobs, rho) {
  cells[[length(cells) + 1L]] <<- data.frame(part = part, cov = cov, q = q, G = G, N = N, T = Tobs,
                                             rho = rho, stringsAsFactors = FALSE)
}
if ("A" %in% PARTS) for (cv in c("common_shape", "heterogeneous_shape")) for (rho in c(0, 0.5))
  for (k in seq_len(nrow(NT))) add_cell("A", cv, 2L, 2L, NT$N[k], NT$T[k], rho)
if ("B" %in% PARTS) for (rho in c(0, 0.5)) for (k in seq_len(nrow(NT))) add_cell("B", "common", 2L, 2L, NT$N[k], NT$T[k], rho)
if ("C" %in% PARTS) for (G in 2:3) {
  for (rho in c(0, 0.2)) add_cell("C", "heterogeneous_shape", 4L, G, 49L, 504L, rho)
  for (rho in c(0.5, 0.8)) add_cell("C", "heterogeneous_shape", 3L, G, 29L, 80L, rho)
}
cells <- do.call(rbind, cells)
cells$id <- seq_len(nrow(cells))
if (nrow(cells) > 40L) stop("At most 40 cells: the seed layout assumes it.")

# Fixed arrays (first N units of a 100-unit master per type and q) and fixed
# references for the known-covariance benchmarks.
MASTER <- list()
for (k in seq_len(nrow(cells))) {
  key <- paste(cells$cov[k], cells$q[k])
  if (is.null(MASTER[[key]])) MASTER[[key]] <- make_array(100L, cells$q[k], cells$cov[k],
    seed = SEED_DATA + if (cells$q[k] == 2L) c(common = 21000L, common_shape = 21001L, heterogeneous_shape = 21002L)[[cells$cov[k]]]
                       else 31000L + 10L * cells$q[k] + match(cells$cov[k], c("common", "common_shape", "heterogeneous_shape")))
}
CELLINFO <- lapply(seq_len(nrow(cells)), function(k) {
  cc <- cells[k, ]
  Om <- MASTER[[paste(cc$cov, cc$q)]][seq_len(cc$N), , , drop = FALSE]
  # Benchmarks use the exact finite-T covariance of X_i,
  # Var(X_i) = f Omega_i with f = 1 - 2 rho (1 - rho^T) / {T (1 - rho^2)}.
  Vx <- Om * (1 - 2 * cc$rho * (1 - cc$rho^cc$T) / (cc$T * (1 - cc$rho^2)))
  info <- list(Omega = Om, Vx = Vx, P = inv_flat(Vx), L = chol_flat(Vx),
               starts = make_starts(cc$N, cc$G, ESTCOV_NSTART, SEED_SUP + 1000L * cc$G + cc$N))
  if (cc$part == "A") info$ref_ash <- as_h_reference_g2_q2(Vx, angle_grid_size = AS_ANGLE_GRID,
                                                           gp_draws = AS_GP_DRAWS, seed = SEED_AS_GP + k)
  if (cc$part == "B") info$ref_asp <- as_common_g2_reference()
  info
})

# ------------------------------------------------------------------------------
# One replication.
# ------------------------------------------------------------------------------
one_rep <- function(k, rep) {
  cc <- cells[k, ]; info <- CELLINFO[[k]]
  N <- cc$N; q <- cc$q; Tobs <- cc$T; starts <- info$starts
  set.seed(SEED_ESTCOV + 100000L * k + rep)
  eps <- sim_panel(info$Omega, Tobs, cc$rho)
  X <- sqrt(Tobs) * apply(eps, c(1L, 2L), mean)                         # n x q
  K <- sun_K(t(apply(eps, c(2L, 3L), mean)), Tobs, Kmin = q + 4L)
  bw <- LRV_BANDWIDTH_RULE(Tobs)
  Oe <- ewc_array(eps, K)
  Ob <- bartlett_array(eps, bw)
  sd0 <- 1000000000L + 20000000L * k + 4000L * rep                   # reference-draw seeds
  out <- list(part = cc$part, cov = cc$cov, q = q, G = cc$G, N = N, T = Tobs, rho = cc$rho,
              rep = rep, K_ewc = K, bw_bartlett = bw)

  if (cc$part %in% c("A", "C")) {
    Pe <- inv_flat(Oe); Pb <- inv_flat(Ob)
    W_known <- weighted_W(X, info$P, starts)
    W_e <- weighted_W(X, Pe, starts)
    W_b <- weighted_W(X, Pb, starts)
    Le <- chol_flat(Oe)
    out$p_mc_known <- mc_pvalue(W_known, mc_refs(info$L, q, function() info$P, starts, ESTCOV_B, sd0))
    out$p_mc_bartlett <- mc_pvalue(W_b, mc_refs(chol_flat(Ob), q, function() Pb, starts, ESTCOV_B, sd0 + 1000L))
    out$p_mc_ewc <- mc_pvalue(W_e, mc_refs(Le, q, function() Pe, starts, ESTCOV_B, sd0 + 2000L))
    out$p_mc_ewc_wishart <- mc_pvalue(W_e, mc_refs(Le, q, function() draw_wishart_inv(Oe, K),
                                                   starts, ESTCOV_B, sd0 + 3000L))
    if (cc$part == "A") {
      r0 <- info$ref_ash
      out$p_ash_known <- mc_pvalue(sqrt(N) * (W_known / N - r0$kappa), r0$draws)
      re <- tryCatch(as_h_reference_g2_q2(Oe, angle_grid_size = ESTCOV_ASH_GRID, gp_draws = ESTCOV_GP_DRAWS,
                                          seed = SEED_AS_GP + 100000L * k + rep), error = function(e) NULL)
      out$p_ash_ewc <- if (is.null(re)) NA_real_ else mc_pvalue(sqrt(N) * (W_e / N - re$kappa), re$draws)
    }
    rel <- vapply(seq_len(N), function(i) {
      R <- t(chol(info$Omega[i, , ]))
      c(max(abs(eigen(t(R) %*% matrix(Pe[i, ], q) %*% R - diag(q), symmetric = TRUE, only.values = TRUE)$values)),
        max(abs(eigen(t(R) %*% matrix(Pb[i, ], q) %*% R - diag(q), symmetric = TRUE, only.values = TRUE)$values)))
    }, numeric(2L))
    out$sqrt_n_max_rel_err_ewc <- sqrt(N) * max(rel[1L, ])
    out$sqrt_n_max_rel_err_bartlett <- sqrt(N) * max(rel[2L, ])
  } else {                                                           # Part B: common covariance
    Ope <- apply(Oe, c(2L, 3L), mean); Opb <- apply(Ob, c(2L, 3L), mean)
    r0 <- info$ref_asp
    out$p_asp_known <- as_common_g2_test(X, info$Vx[1L, , ], reference = r0)$p_value
    out$p_asp_bartlett <- as_common_g2_test(X, Opb, reference = r0)$p_value
    out$p_asp_ewc <- as_common_g2_test(X, Ope, reference = r0)$p_value
    W_e <- weighted_W(X, rep_flat(solve(Ope), N), starts)
    Lp <- rep_flat(t(chol(Ope)), N)
    out$p_mc_ewc_wishart <- mc_pvalue(W_e, vapply(seq_len(ESTCOV_B), function(b) {
      set.seed(sd0 + 3000L + b)
      Ob_b <- stats::rWishart(1L, N * K, Ope)[, , 1L] / (N * K)
      Xb <- draw_gauss(Lp, q)
      weighted_W(Xb, rep_flat(solve(Ob_b), N), starts)
    }, numeric(1L)))
  }
  as.data.frame(out, stringsAsFactors = FALSE)
}

rbind_fill <- function(...) {
  L <- list(...); nm <- unique(unlist(lapply(L, names)))
  do.call(rbind, lapply(L, function(d) { for (m in setdiff(nm, names(d))) d[[m]] <- NA; d[nm] }))
}
nblocks <- ceiling(ESTCOV_REPS / BLOCK)
units <- expand.grid(cell = seq_len(nrow(cells)), block = seq_len(nblocks), KEEP.OUT.ATTRS = FALSE)
res <- sw_parallel_lapply(
  as.list(seq_len(nrow(units))),
  function(ii) {
    u <- units[ii, ]
    reps <- ((u$block - 1L) * BLOCK + 1L):min(u$block * BLOCK, ESTCOV_REPS)
    rows <- lapply(reps, function(r) tryCatch(one_rep(u$cell, r), error = function(e) {
      warning("cell ", u$cell, " rep ", r, ": ", conditionMessage(e)); NULL }))
    rows <- Filter(Negate(is.null), rows)
    if (length(rows)) do.call(rbind_fill, rows) else NULL
  },
  label = paste0("Feasible covariance estimation (", MODE, ")"),
  checkpoint_dir = sw_checkpoint_dir("location_estimated_covariance_v3", settings = list(
    reps = ESTCOV_REPS, B = ESTCOV_B, gp = ESTCOV_GP_DRAWS, ns = ESTCOV_NSTART, parts = PARTS, ashg = ESTCOV_ASH_GRID,
    grid = AS_ANGLE_GRID, gpo = AS_GP_DRAWS, block = BLOCK, burn = BURN_IN))
)
raw <- do.call(rbind_fill, Filter(Negate(is.null), res))
raw <- raw[order(raw$part, raw$cov, raw$q, raw$G, raw$rho, raw$N, raw$T, raw$rep), ]

pcols <- c("MC-known (benchmark)" = "p_mc_known", "MC-Bartlett" = "p_mc_bartlett", "MC-EWC" = "p_mc_ewc",
           "MC-EWC-W (proposed)" = "p_mc_ewc_wishart", "AS-H-known (benchmark)" = "p_ash_known",
           "AS-H-EWC" = "p_ash_ewc", "AS-P-known (benchmark)" = "p_asp_known",
           "AS-P-Bartlett (pooled)" = "p_asp_bartlett", "AS-P-EWC (pooled)" = "p_asp_ewc")
pcols <- pcols[pcols %in% names(raw)]
ids <- c("part", "cov", "q", "G", "rho", "N", "T")
summary <- summarize_pvalues(raw, pcols, ids)
summary <- summary[summary$n_valid > 0L, ]
summary$se <- sqrt(summary$rejection_rate * (1 - summary$rejection_rate) / summary$n_valid)

dcols <- intersect(c("K_ewc", "bw_bartlett", "sqrt_n_max_rel_err_ewc", "sqrt_n_max_rel_err_bartlett"), names(raw))
diag_tab <- aggregate(raw[dcols], raw[ids], function(x) stats::median(x, na.rm = TRUE))

save_results_bundle(raw, summary, "location_estimated_covariance")
utils::write.csv(diag_tab, file.path(OUTPUT_DIR, "location_estimated_covariance_diagnostics.csv"), row.names = FALSE)
wide <- stats::reshape(summary[c(ids, "method", "rejection_rate")], idvar = ids, timevar = "method", direction = "wide")
names(wide) <- sub("rejection_rate.", "", names(wide), fixed = TRUE)
print(wide, digits = 3, row.names = FALSE)
message("11_location_estimated_covariance.R completed.")
