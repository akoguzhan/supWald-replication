# ==============================================================================
# Feasible tests with estimated covariance matrices: i.i.d. and AR(1) errors.
# (Replaces 11_location_estimated_covariance.R in the paper run.)
#
# Data. Location model under the null of homogeneity, unit errors
#   e_it = rho_i e_i,t-1 + u_it,   u_it ~ N(0, (1 - rho_i)^2 Omega_i),
# so that the long-run covariance matrix of unit i is Omega_i, and scaled
# averages X_i = sqrt(T) mean_t(e_it). Covariance arrays as in script 11
# (common Sigma0; common-shape and heterogeneous-shape arrays of script 02;
# random orthogonal heterogeneous shapes for q > 2).
#
# Cells.
#   Part B  common covariance Sigma0 (AS-P), q = G = 2, rho in {0, 0.5},
#           (n, T) in {(30,80), (50,200), (50,500), (100,500)}.
#   Part A  common-shape and heterogeneous-shape arrays (AS-H), same grid.
#   Part R  the three arrays with unit-specific rho_i ~ U(0, 0.5) (drawn once
#           and held fixed), same (n, T) grid.
#   Part C  designs with the dimensions of the applications, heterogeneous
#           shapes, G in {2, 3}: q = 4, n = 49, T = 504, rho in {0, 0.2};
#           q = 3, n = 29, T = 80, rho = 0.5. Monte Carlo tests only (AS-H is
#           implemented for q = G = 2).
#
# Covariance estimators.
#   iid  sample covariance matrices (independence over time imposed), unit by
#        unit (A, R, C) or pooled (B). Used for the cells with i.i.d. errors.
#   EB   empirical-Bayes AR(1) estimator (fc_eb_ar1, R/feasible_covariance.R):
#        the form of the serial correlation (AR(1)) is assumed known, its
#        coefficients are estimated. Used for the cells with serial correlation.
#   EWC  EWC with K fixed in advance (fc_fixed_K: K = 6, 8, 15 for T = 80, 200,
#        500), as in Akgun et al.; computed for the comparison in the text,
#        not reported in the tables.
#
# Procedures (p-values; the summary reports rejection at 5% and 10%).
#   AS-iid / AS-EB / AS-EWC   AS-P (Part B) or AS-H (Part A, R) with the
#        estimated weights times the degrees-of-freedom factor (nu - q - 1)/nu
#        (nu = T - 1 unit level, n (T - 1) pooled; K and nK for EWC) and the
#        Edgeworth-corrected critical value (R/edgeworth.R). "first order":
#        same estimator without either correction.
#   MC-iid   Monte Carlo test with Wishart redraws of the sample covariance
#            matrices (df T - 1 per unit; pooled df n (T - 1), exact in Part B).
#   MC-AR1   parametric Monte Carlo test: each reference sample is a Gaussian
#            AR(1) panel with the fitted EB coefficients and innovation
#            covariances; the EB estimator is recomputed on it.
#   MC-EWC   Wishart MC test with EWC weights (K fixed; comparison only).
#   Benchmarks with the exact Var(X_i): AS (Edgeworth and first order), MC.
# Which procedures enter the paper: with rho = 0 the iid versions, with serial
# correlation the EB versions (make_paper_output.R).
#
# Settings (environment variables):
#   SUPWALD_MODE            paper (default), pilot or quick
#   SUPWALD_EB_REPS         replications per cell (paper 500, pilot 100, quick 20)
#   SUPWALD_EB_MC_DRAWS     Monte Carlo draws B (paper 199, pilot 99, quick 39)
#   SUPWALD_EB_GP_DRAWS     Gaussian-process draws of AS-H with estimated weights (10000)
#   SUPWALD_EB_ASH_GRID     directions of AS-H with estimated weights (181)
#   SUPWALD_EB_NSTART       random starts of weighted Lloyd (10)
#   SUPWALD_EB_PARTS        comma list of parts, default B,A,R,C
#   SUPWALD_EB_EWC          true (default) / false: compute the EWC comparison
# Results: Simulation/Results/location_eb_ar1_{raw,summary,diagnostics}.csv. Checkpointed.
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
source(sw_path("R", "edgeworth.R"))

sw_prepare_parallel(); sw_parallel_status()
OUTPUT_DIR <- SIM_RESULTS_DIR
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

env_int <- function(name, paper, pilot, quick) as.integer(Sys.getenv(name, unset = as.character(sw_by_mode(paper, pilot, quick))))
EB_REPS <- env_int("SUPWALD_EB_REPS", 500L, 100L, 20L)
EB_B <- env_int("SUPWALD_EB_MC_DRAWS", 199L, 99L, 39L)
EB_GP_DRAWS <- env_int("SUPWALD_EB_GP_DRAWS", 10000L, 10000L, 2000L)
EB_ASH_GRID <- env_int("SUPWALD_EB_ASH_GRID", 181L, 181L, 121L)
EB_NSTART <- env_int("SUPWALD_EB_NSTART", 10L, 10L, 10L)
RUN_EWC <- !tolower(Sys.getenv("SUPWALD_EB_EWC", unset = "true")) %in% c("false", "0", "no", "off")
PARTS <- trimws(strsplit(Sys.getenv("SUPWALD_EB_PARTS", unset = "B,A,R,C"), ",", fixed = TRUE)[[1L]])
BURN_IN <- 200L
BLOCK <- 10L
SEED_EB <- 838383L
stopifnot(EB_B >= 19L, EB_REPS >= 1L, all(PARTS %in% c("A", "B", "R", "C")))
invisible(ew_b(2L, 2L))

# ------------------------------------------------------------------------------
# Covariance arrays (n x q x q).
# ------------------------------------------------------------------------------
SIGMA0 <- function(q) { S <- matrix(0.5, q, q); diag(S) <- 1; S }
make_array <- function(n, q, type, seed) {
  if (q == 2L && type %in% c("common_shape", "heterogeneous_shape")) return(sim_make_covariance_array(n, type, seed = seed))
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
array_seed <- function(type, q) {
  if (q == 2L) return(SEED_DATA + c(common = 21000L, common_shape = 21001L, heterogeneous_shape = 21002L)[[type]])
  SEED_DATA + 31000L + 10L * q + match(type, c("common", "common_shape", "heterogeneous_shape"))
}

# ------------------------------------------------------------------------------
# Helpers.
# ------------------------------------------------------------------------------
inv_flat <- function(O) {
  n <- dim(O)[1L]; q <- dim(O)[2L]
  t(vapply(seq_len(n), function(i) as.vector(solve(force_pd(O[i, , ]))), numeric(q * q)))
}
chol_flat <- fc_chol_flat
mult_rows <- function(Mf, X) {
  q <- ncol(X); out <- matrix(0, nrow(X), q)
  for (a in seq_len(q)) for (b in seq_len(q)) out[, a] <- out[, a] + Mf[, a + q * (b - 1L)] * X[, b]
  out
}
draw_gauss <- function(Lf, q) mult_rows(Lf, matrix(stats::rnorm(nrow(Lf) * q), ncol = q))
draw_wishart_inv <- function(O, df) {
  n <- dim(O)[1L]; q <- dim(O)[2L]
  t(vapply(seq_len(n), function(i) as.vector(solve(stats::rWishart(1L, df, O[i, , ])[, , 1L] / df)), numeric(q * q)))
}
rep_flat <- function(M, n) matrix(as.vector(M), nrow = n, ncol = length(M), byrow = TRUE)
mean_array <- function(O) apply(O, c(2L, 3L), mean)
rep_array <- function(M, n) { O <- array(NA_real_, c(n, nrow(M), ncol(M))); for (i in seq_len(n)) O[i, , ] <- M; O }
ewc_array <- function(eps, K) fc_blocks_to_array(fc_ewc_blocks(eps, K))
iid_array <- function(eps) fc_blocks_to_array(fc_sample_cov_blocks(eps))

# Panel with unit-specific AR(1) errors and long-run covariance Omega_i.
sim_panel <- function(Om, Tobs, rho) {
  n <- dim(Om)[1L]; q <- dim(Om)[2L]
  Lu <- chol_flat(Om * (1 - rho)^2)
  out <- array(0, c(n, q, Tobs))
  e <- draw_gauss(Lu, q) / sqrt(1 - rho^2)                 # stationary start
  out[, , 1L] <- e
  for (t in 2:Tobs) { e <- rho * e + draw_gauss(Lu, q); out[, , t] <- e }
  out
}

# Weighted Lloyd for general q and G (as script 11).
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

# ------------------------------------------------------------------------------
# Cells.
# ------------------------------------------------------------------------------
NT <- data.frame(N = c(30L, 50L, 50L, 100L), T = c(80L, 200L, 500L, 500L))
cells <- list()
add_cell <- function(part, cov, q, G, N, Tobs, dgp, rho) {
  cells[[length(cells) + 1L]] <<- data.frame(part = part, cov = cov, q = q, G = G, N = N, T = Tobs, dgp = dgp,
                                             rho = rho, stringsAsFactors = FALSE)
}
if ("B" %in% PARTS) for (r in c(0, 0.5)) for (k in seq_len(nrow(NT)))
  add_cell("B", "common", 2L, 2L, NT$N[k], NT$T[k], paste0("AR1(", r, ")"), r)
if ("A" %in% PARTS) for (cv in c("common_shape", "heterogeneous_shape")) for (r in c(0, 0.5)) for (k in seq_len(nrow(NT)))
  add_cell("A", cv, 2L, 2L, NT$N[k], NT$T[k], paste0("AR1(", r, ")"), r)
if ("R" %in% PARTS) for (cv in c("common", "common_shape", "heterogeneous_shape")) for (k in seq_len(nrow(NT)))
  add_cell("R", cv, 2L, 2L, NT$N[k], NT$T[k], "AR1(U(0,0.5))", NA_real_)
if ("C" %in% PARTS) for (G in 2:3) {
  for (r in c(0, 0.2)) add_cell("C", "heterogeneous_shape", 4L, G, 49L, 504L, paste0("AR1(", r, ")"), r)
  add_cell("C", "heterogeneous_shape", 3L, G, 29L, 80L, "AR1(0.5)", 0.5)
}
cells <- do.call(rbind, cells)
cells$id <- seq_len(nrow(cells))
cells$asym <- cells$q == 2L & cells$G == 2L

MASTER <- list()
for (k in seq_len(nrow(cells))) {
  key <- paste(cells$cov[k], cells$q[k])
  if (is.null(MASTER[[key]])) MASTER[[key]] <- make_array(100L, cells$q[k], cells$cov[k], array_seed(cells$cov[k], cells$q[k]))
}
set.seed(SEED_EB - 1L)
RHO_HET <- stats::runif(100L, 0, 0.5)                       # fixed unit coefficients of Part R

CELLINFO <- lapply(seq_len(nrow(cells)), function(k) {
  cc <- cells[k, ]; N <- cc$N
  Om <- MASTER[[paste(cc$cov, cc$q)]][seq_len(N), , , drop = FALSE]
  rho <- if (is.na(cc$rho)) RHO_HET[seq_len(N)] else rep(cc$rho, N)
  Vx <- Om * (1 - 2 * rho * (1 - rho^cc$T) / (cc$T * (1 - rho^2)))   # exact Var(X_i)
  info <- list(Omega = Om, Vx = Vx, rho = rho, P = inv_flat(Vx), L = chol_flat(Vx),
               starts = make_starts(N, cc$G, EB_NSTART, SEED_SUP + 2000L + 1000L * cc$G + N),
               K_fix = fc_fixed_K(cc$T, cc$q))
  if (cc$asym && cc$cov == "common") info$ref_asp <- as_common_g2_reference()
  if (cc$asym && cc$cov != "common") info$ref_ash <- as_h_reference_g2_q2(Vx, angle_grid_size = AS_ANGLE_GRID,
                                                                          gp_draws = AS_GP_DRAWS, seed = SEED_AS_GP + 500L + k)
  info
})

# ------------------------------------------------------------------------------
# Test helpers.
# ------------------------------------------------------------------------------
# AS-P with pooled covariance V and precision scale c (statistic and p-values).
asp <- function(X, V, c, ref) {
  Z <- X %*% fc_inv_sqrt_sym(V) * sqrt(c)
  fit <- run_multistart_kmeans(Z, 2L, nstart = AS_KMEANS_NSTART, seed = SEED_SUP, iter_max = ITER_MAX)
  if (inherits(fit, "kmeans_error")) return(c(first = NA_real_, ew = NA_real_))
  n <- nrow(X); S <- sqrt(n) * (between_ss(Z, fit$cluster) / n - ref$kappa)
  c(first = mc_pvalue(S, ref$draws), ew = ew_pvalue_draws(S, n, 2L, 2L, ref$draws))
}
# AS-H: W computed with weights c V_i^-1; reference from the shape of V (it is
# invariant to the common scale c).
ash <- function(W, n, ref) {
  if (is.null(ref) || !is.finite(W)) return(c(first = NA_real_, ew = NA_real_))
  S <- sqrt(n) * (W / n - ref$kappa)
  c(first = mc_pvalue(S, ref$draws), ew = ew_pvalue_draws(S, n, 2L, 2L, ref$draws))
}
ash_ref <- function(V, seed) tryCatch(as_h_reference_g2_q2(V, angle_grid_size = EB_ASH_GRID, gp_draws = EB_GP_DRAWS, seed = seed),
                                      error = function(e) NULL)

# Monte Carlo references.
mc_unit_wishart <- function(W, O, df, q, starts, seed) {
  L <- chol_flat(O)
  mc_pvalue(W, vapply(seq_len(EB_B), function(b) {
    set.seed(seed + b)
    weighted_W(draw_gauss(L, q), draw_wishart_inv(O, df), starts)
  }, numeric(1L)))
}
mc_pooled_wishart <- function(W, V, df, n, q, starts, seed) {
  Lp <- rep_flat(t(chol(V)), n)
  mc_pvalue(W, vapply(seq_len(EB_B), function(b) {
    set.seed(seed + b)
    Vb <- stats::rWishart(1L, df, V)[, , 1L] / df
    weighted_W(draw_gauss(Lp, q), rep_flat(solve(Vb), n), starts)
  }, numeric(1L)))
}
mc_ar1 <- function(W, eb, Tobs, starts, seed, pooled) {
  n <- length(eb$rho); Lu <- chol_flat(eb$Sigma_u)
  mc_pvalue(W, vapply(seq_len(EB_B), function(b) {
    set.seed(seed + b)
    r <- fc_ar1_reference_draw(eb, Tobs, Lu)
    Pb <- if (pooled) rep_flat(solve(mean_array(r$V)), n) else inv_flat(r$V)
    weighted_W(r$X, Pb, starts)
  }, numeric(1L)))
}

# ------------------------------------------------------------------------------
# One replication.
# ------------------------------------------------------------------------------
one_rep <- function(k, rep) {
  cc <- cells[k, ]; info <- CELLINFO[[k]]
  N <- cc$N; q <- cc$q; Tobs <- cc$T; starts <- info$starts
  set.seed(SEED_EB + 100000L * k + rep)
  eps <- sim_panel(info$Omega, Tobs, info$rho)
  X <- sqrt(Tobs) * apply(eps, c(1L, 2L), mean)
  Oi <- iid_array(eps)
  eb <- fc_eb_ar1(eps)
  Kf <- info$K_fix
  sd0 <- 1000000000L + 20000000L * k + 5000L * rep
  out <- list(part = cc$part, cov = cc$cov, q = q, G = cc$G, N = N, T = Tobs, dgp = cc$dgp, rep = rep,
              K_ewc = Kf, rho_eb_mean = mean(eb$rho), lambda_mean = mean(eb$lambda))
  out$scale_iid <- mean(vapply(seq_len(N), function(i) sum(diag(solve(info$Vx[i, , ], Oi[i, , ]))) / q, 0))
  out$scale_eb <- mean(vapply(seq_len(N), function(i) sum(diag(solve(info$Vx[i, , ], eb$V[i, , ]))) / q, 0))
  na2 <- c(first = NA_real_, ew = NA_real_)
  put <- function(name, v) { out[[paste0("p_", name, "_first")]] <<- v[["first"]]; out[[paste0("p_", name)]] <<- v[["ew"]] }

  if (cc$cov == "common") {                                     # pooled weights (Part B, and Part R common)
    Vi <- mean_array(Oi); Ve <- mean_array(eb$V)
    nu_i <- N * (Tobs - 1L)
    ref <- info$ref_asp
    put("as_known", if (cc$asym) asp(X, info$Vx[1L, , ], 1, ref) else na2)
    put("as_iid", if (cc$asym) { v <- asp(X, Vi, fc_df_factor(nu_i, q), ref); v[["first"]] <- asp(X, Vi, 1, ref)[["first"]]; v } else na2)
    put("as_eb", if (cc$asym) { v <- asp(X, Ve, fc_df_factor(nu_i, q), ref); v[["first"]] <- asp(X, Ve, 1, ref)[["first"]]; v } else na2)
    out$p_mc_known <- mc_pvalue(weighted_W(X, info$P, starts),
                                vapply(seq_len(EB_B), function(b) { set.seed(sd0 + b); weighted_W(draw_gauss(info$L, q), info$P, starts) }, 0))
    out$p_mc_iid <- mc_pooled_wishart(weighted_W(X, rep_flat(solve(Vi), N), starts), Vi, nu_i, N, q, starts, sd0 + 1000L)
    out$p_mc_ar1 <- mc_ar1(weighted_W(X, rep_flat(solve(Ve), N), starts), eb, Tobs, starts, sd0 + 2000L, pooled = TRUE)
    if (RUN_EWC) {
      Vf <- mean_array(ewc_array(eps, Kf))
      put("as_ewc", if (cc$asym) { v <- asp(X, Vf, fc_df_factor(N * Kf, q), ref); v[["first"]] <- asp(X, Vf, 1, ref)[["first"]]; v } else na2)
      out$p_mc_ewc <- mc_pooled_wishart(weighted_W(X, rep_flat(solve(Vf), N), starts), Vf, N * Kf, N, q, starts, sd0 + 3000L)
    }
  } else {                                                      # unit-level weights
    Wk <- weighted_W(X, info$P, starts)
    Wi <- weighted_W(X, inv_flat(Oi), starts)
    We <- weighted_W(X, inv_flat(eb$V), starts)
    if (cc$asym) {
      put("as_known", ash(Wk, N, info$ref_ash))
      ri <- ash_ref(Oi, SEED_AS_GP + 100000L * k + rep)
      re <- ash_ref(eb$V, SEED_AS_GP + 100000L * k + rep + 30000L)
      v <- ash(fc_df_factor(Tobs - 1L, q) * Wi, N, ri); v[["first"]] <- ash(Wi, N, ri)[["first"]]; put("as_iid", v)
      v <- ash(fc_df_factor(Tobs - 1L, q) * We, N, re); v[["first"]] <- ash(We, N, re)[["first"]]; put("as_eb", v)
    }
    out$p_mc_known <- mc_pvalue(Wk, vapply(seq_len(EB_B), function(b) { set.seed(sd0 + b); weighted_W(draw_gauss(info$L, q), info$P, starts) }, 0))
    out$p_mc_iid <- mc_unit_wishart(Wi, Oi, Tobs - 1L, q, starts, sd0 + 1000L)
    out$p_mc_ar1 <- mc_ar1(We, eb, Tobs, starts, sd0 + 2000L, pooled = FALSE)
    if (RUN_EWC) {
      Of <- ewc_array(eps, Kf)
      Wf <- weighted_W(X, inv_flat(Of), starts)
      if (cc$asym) {
        rf <- ash_ref(Of, SEED_AS_GP + 100000L * k + rep + 60000L)
        v <- ash(fc_df_factor(Kf, q) * Wf, N, rf); v[["first"]] <- ash(Wf, N, rf)[["first"]]; put("as_ewc", v)
      }
      out$p_mc_ewc <- mc_unit_wishart(Wf, Of, Kf, q, starts, sd0 + 3000L)
    }
  }
  as.data.frame(out, stringsAsFactors = FALSE)
}

# ------------------------------------------------------------------------------
# Run.
# ------------------------------------------------------------------------------
rbind_fill <- function(...) {
  L <- list(...); nm <- unique(unlist(lapply(L, names)))
  do.call(rbind, lapply(L, function(d) { for (m in setdiff(nm, names(d))) d[[m]] <- NA; d[nm] }))
}
nblocks <- ceiling(EB_REPS / BLOCK)
units <- expand.grid(cell = seq_len(nrow(cells)), block = seq_len(nblocks), KEEP.OUT.ATTRS = FALSE)
res <- sw_parallel_lapply(
  as.list(seq_len(nrow(units))),
  function(ii) {
    u <- units[ii, ]
    reps <- ((u$block - 1L) * BLOCK + 1L):min(u$block * BLOCK, EB_REPS)
    rows <- lapply(reps, function(r) tryCatch(one_rep(u$cell, r), error = function(e) {
      warning("cell ", u$cell, " rep ", r, ": ", conditionMessage(e)); NULL }))
    rows <- Filter(Negate(is.null), rows)
    if (length(rows)) do.call(rbind_fill, rows) else NULL
  },
  label = paste0("Estimated covariance: iid and EB-AR(1) (", MODE, ")"),
  checkpoint_dir = sw_checkpoint_dir("location_eb_ar1_v2", settings = list(
    reps = EB_REPS, B = EB_B, gp = EB_GP_DRAWS, ns = EB_NSTART, parts = PARTS, ashg = EB_ASH_GRID, ewc = RUN_EWC,
    grid = AS_ANGLE_GRID, gpo = AS_GP_DRAWS, block = BLOCK))
)
raw <- do.call(rbind_fill, Filter(Negate(is.null), res))
raw <- raw[order(raw$part, raw$cov, raw$q, raw$G, raw$dgp, raw$N, raw$T, raw$rep), ]

pcols <- c("AS-known (benchmark)" = "p_as_known", "AS-known first order (benchmark)" = "p_as_known_first",
           "MC-known (benchmark)" = "p_mc_known",
           "AS-iid" = "p_as_iid", "AS-iid first order" = "p_as_iid_first", "MC-iid" = "p_mc_iid",
           "AS-EB" = "p_as_eb", "AS-EB first order" = "p_as_eb_first", "MC-AR1" = "p_mc_ar1",
           "AS-EWC (comparison)" = "p_as_ewc", "AS-EWC first order (comparison)" = "p_as_ewc_first",
           "MC-EWC (comparison)" = "p_mc_ewc")
pcols <- pcols[pcols %in% names(raw)]
ids <- c("part", "cov", "q", "G", "dgp", "N", "T")
summary <- summarize_pvalues(raw, pcols, ids)
summary <- summary[summary$n_valid > 0L, ]
summary$rejection_rate_10 <- vapply(seq_len(nrow(summary)), function(j) {
  z <- summary[j, ]; idx <- rep(TRUE, nrow(raw)); for (nm in ids) idx <- idx & raw[[nm]] == z[[nm]]
  p <- raw[[pcols[[z$method]]]][idx]; mean(p[is.finite(p)] <= 0.10)
}, numeric(1L))
summary$se <- sqrt(summary$rejection_rate * (1 - summary$rejection_rate) / summary$n_valid)
save_results_bundle(raw, summary, "location_eb_ar1")
dcols <- c("K_ewc", "rho_eb_mean", "lambda_mean", "scale_iid", "scale_eb")
diag_tab <- aggregate(raw[dcols], raw[ids], stats::median)
utils::write.csv(diag_tab, file.path(OUTPUT_DIR, "location_eb_ar1_diagnostics.csv"), row.names = FALSE)
wide <- stats::reshape(summary[c(ids, "method", "rejection_rate")], idvar = ids, timevar = "method", direction = "wide")
names(wide) <- sub("rejection_rate.", "", names(wide), fixed = TRUE)
print(wide, digits = 3, row.names = FALSE)
message("13_location_eb_ar1.R completed.")
