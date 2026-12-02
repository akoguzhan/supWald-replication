# ==============================================================================
# Pivotal test for (q, G) = (2, 3) under the Gaussian null, estimated covariance.
#
# Purpose: check the (2, 3) entries of Table 1, which rest on the numerical
# characterization of the optimal three-point quantizer of N(0, I_2) as the
# centered equilateral triangle with circumradius 3 sqrt(3) / (2 sqrt(2 pi)),
# and extend the size evidence beyond G = 2 for q >= 2.
#
# Design: eps_it ~ N(0, Sigma0) i.i.d. over i and t, Sigma0 = [1 0.5; 0.5 1],
# T = SUPWALD_G3_T periods, X_i = sqrt(T) mean_t(eps_it), n in {30, 60, 120, 240},
# Kmeans with G = 3. The covariance matrix is estimated by the pooled EWC
# estimator: unit-level EWC estimates with K cosines (Sun's rule on the
# cross-sectional average, K >= q + 4) averaged over units, so that
# nK Omega_hat ~ Wishart(Sigma0, nK) independently of X under these errors.
# The statistic is W_n computed with weights Omega_hat^-1 (Kmeans on the
# whitened averages).
# Procedures:
#   AS-P-known   benchmark: weights Sigma0^-1
#   AS-P-EWC     S_n = sqrt(n) (W_n / n - kappa_{2,3}), kappa_{2,3} = 27 / (8 pi),
#                p-values from the supremum of the Gaussian process over the
#                rotations of the triangle (same construction as Table 1:
#                240 rotations of [0, 2 pi / 3), covariance in closed form up
#                to a one-dimensional integral).
#   MC-EWC-W     B reference samples per replication: Z^(b) ~ N(0, I_2) and
#                nK S_b ~ Wishart(I_2, nK); Z^(b) is whitened by S_b and
#                clustered by the same routine (same starts, iteration cap and
#                seed). Exact under these errors, because Kmeans in the
#                estimated Mahalanobis metric is affine invariant.
# Optimization diagnostic: the observed W_n is recomputed with
# SUPWALD_G3_CHECK_NSTART starts, and the share of replications in which the
# routine misses the better optimum is reported.
#
# Settings (environment variables):
#   SUPWALD_MODE              paper (default) or quick
#   SUPWALD_G3_REPS           replications per n (paper 2000, quick 200)
#   SUPWALD_G3_MC_DRAWS       B for MC (paper 199, quick 39); 0 skips MC
#   SUPWALD_G3_GP_DRAWS       Gaussian-process draws (paper 4e5, quick 2e4)
#   SUPWALD_G3_NSTART         Kmeans starts of the routine (paper 50, quick 20)
#   SUPWALD_G3_CHECK_NSTART   starts of the optimization check (paper 200, quick 100)
#   SUPWALD_G3_T              number of periods T (100)
# Results: Simulation/Results/location_q2_G3_{raw,summary}.csv,
#          location_q2_G3_reference.csv, and the .xlsx bundle. Checkpointed.
# ==============================================================================

if (!requireNamespace("here", quietly = TRUE)) install.packages("here", repos = "https://cloud.r-project.org")
source(here::here("R", "00_config.R"))
source(sw_path("R", "packages.R"))
source(sw_path("R", "core_utils.R"))
source(sw_path("R", "progress_utils.R"))
source(sw_path("R", "parallel_utils.R"))
source(sw_path("R", "asymptotic_tests.R"))
source(sw_path("R", "feasible_covariance.R"))

sw_prepare_parallel(); sw_parallel_status()
OUTPUT_DIR <- SIM_RESULTS_DIR
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

env_int <- function(name, paper, quick) {
  as.integer(Sys.getenv(name, unset = as.character(if (MODE == "quick") quick else paper)))
}
G3_REPS <- env_int("SUPWALD_G3_REPS", 2000L, 200L)
G3_B <- env_int("SUPWALD_G3_MC_DRAWS", 199L, 39L)
G3_GP_DRAWS <- env_int("SUPWALD_G3_GP_DRAWS", 400000L, 20000L)
G3_NSTART <- env_int("SUPWALD_G3_NSTART", 50L, 20L)
G3_CHECK_NSTART <- env_int("SUPWALD_G3_CHECK_NSTART", 200L, 100L)
G3_T <- env_int("SUPWALD_G3_T", 100L, 100L)
SIGMA0 <- matrix(c(1, 0.5, 0.5, 1), 2L, 2L)
L0 <- t(chol(SIGMA0))

inv_sqrt_sym <- fc_inv_sqrt_sym
sun_K <- function(Xbar, Tobs, Kmin) fc_sun_K(Xbar, Tobs, Kmin = Kmin)        # R/feasible_covariance.R
pooled_ewc <- function(E, K) {                              # E: list of T x q unit series
  A <- aperm(simplify2array(E), c(3L, 2L, 1L))              # n x q x T
  Reduce(`+`, fc_ewc_blocks(A, K)) / length(E)
}
kmeans_W <- function(Z, nstart, seed) {
  fit <- run_multistart_kmeans(Z, 3L, nstart = nstart, seed = seed, iter_max = ITER_MAX)
  if (inherits(fit, "kmeans_error")) NA_real_ else between_ss(Z, fit$cluster)
}
N_GRID <- c(30L, 60L, 120L, 240L)
BLOCK <- 50L
SEED_G3 <- 838383L
stopifnot(G3_REPS >= 1L, G3_REPS <= 99999L, G3_B == 0L || (G3_B >= 19L && G3_B <= 999L))

# ---- Reference law of the pivotal limit (as in Table 1) ----------------------
Erho <- sqrt(pi / 2); Em <- 3 * sqrt(3) / (2 * pi)
radius <- Erho * Em
kappa_23 <- radius^2                                  # = 27 / (8 pi)
R_rot <- 240L
theta <- seq(0, 2 * pi / 3, length.out = R_rot + 1L)[-(R_rot + 1L)]
psi <- (seq_len(72000L) - 0.5) * 2 * pi / 72000L
mfun <- function(t) pmax(cos(psi - t), cos(psi - t - 2 * pi / 3), cos(psi - t - 4 * pi / 3))
Mpsi <- vapply(theta, mfun, numeric(length(psi)))
Emm <- crossprod(Mpsi) / length(psi)
K_tri <- 4 * radius^2 * (2 * Emm - (pi / 2) * Em^2)
rm(Mpsi)
REF_DRAWS <- as_simulate_gaussian_max((K_tri + t(K_tri)) / 2, nsim = G3_GP_DRAWS, seed = SEED_AS_GP + 23L, chunk = 1000L)
REF_TAB <- data.frame(
  kappa = kappa_23, radius = radius, rotations = R_rot, gp_draws = G3_GP_DRAWS,
  c90 = stats::quantile(REF_DRAWS, 0.90, type = 8, names = FALSE),
  c95 = stats::quantile(REF_DRAWS, 0.95, type = 8, names = FALSE),
  c99 = stats::quantile(REF_DRAWS, 0.99, type = 8, names = FALSE)
)
print(REF_TAB, digits = 5)

# ---- One replication ---------------------------------------------------------
one_rep <- function(N, rep) {
  set.seed(SEED_G3 + 100000L * match(N, N_GRID) + rep)
  E <- lapply(seq_len(N), function(i) matrix(stats::rnorm(2L * G3_T), G3_T, 2L) %*% t(L0))   # T x 2
  X <- t(vapply(E, function(Ei) sqrt(G3_T) * colMeans(Ei), numeric(2L)))
  K <- sun_K(Reduce(`+`, E) / N, G3_T, Kmin = 6L)
  Om <- pooled_ewc(E, K)

  W_known <- kmeans_W(X %*% inv_sqrt_sym(SIGMA0), G3_NSTART, SEED_SUP)
  Zhat <- X %*% inv_sqrt_sym(Om)
  W <- kmeans_W(Zhat, G3_NSTART, SEED_SUP)
  S_known <- sqrt(N) * (W_known / N - kappa_23)
  S <- sqrt(N) * (W / N - kappa_23)
  W_chk <- kmeans_W(Zhat, G3_CHECK_NSTART, SEED_SUP + 1L)

  p_mc <- NA_real_
  if (G3_B > 0L) {
    dseed <- 1000000000L + 100000000L * match(N, N_GRID) + 1000L * rep
    ref <- vapply(seq_len(G3_B), function(b) {
      set.seed(dseed + b)
      Zb <- matrix(stats::rnorm(2L * N), N, 2L)
      Sb <- stats::rWishart(1L, N * K, diag(2L))[, , 1L] / (N * K)
      kmeans_W(Zb %*% inv_sqrt_sym(Sb), G3_NSTART, SEED_SUP)
    }, numeric(1L))
    p_mc <- mc_pvalue(W, ref)
  }
  data.frame(
    N = N, replication = rep, T = G3_T, K_ewc = K, W = W, W_known = W_known, W_check = W_chk,
    missed_optimum = is.finite(W) && is.finite(W_chk) && (W_chk > W + 1e-8 * max(1, abs(W))),
    statistic = S, statistic_known = S_known,
    p_as_p_known = mc_pvalue(S_known, REF_DRAWS), p_as_p_ewc = mc_pvalue(S, REF_DRAWS), p_mc_ewc_wishart = p_mc,
    stringsAsFactors = FALSE
  )
}

nblocks <- ceiling(G3_REPS / BLOCK)
units <- expand.grid(N = N_GRID, block = seq_len(nblocks), KEEP.OUT.ATTRS = FALSE)
raw <- do.call(rbind, sw_parallel_lapply(
  as.list(seq_len(nrow(units))),
  function(ii) {
    u <- units[ii, ]
    reps <- ((u$block - 1L) * BLOCK + 1L):min(u$block * BLOCK, G3_REPS)
    do.call(rbind, lapply(reps, function(r) one_rep(u$N, r)))
  },
  label = paste0("Pivotal test, q = 2, G = 3 (", MODE, ")"),
  checkpoint_dir = sw_checkpoint_dir("location_q2_G3_v2", settings = list(
    reps = G3_REPS, B = G3_B, gp = G3_GP_DRAWS, ns = G3_NSTART, chk = G3_CHECK_NSTART, T = G3_T,
    N = N_GRID, block = BLOCK))
))
raw <- raw[order(raw$N, raw$replication), ]

pcols <- c("AS-P-known (benchmark)" = "p_as_p_known", "AS-P-EWC (pooled)" = "p_as_p_ewc")
if (G3_B > 0L) pcols <- c(pcols, "MC-EWC-W (pooled, exact)" = "p_mc_ewc_wishart")
summary <- summarize_pvalues(raw, pcols, "N")
summary$se <- sqrt(summary$rejection_rate * (1 - summary$rejection_rate) / summary$n_valid)
extra <- do.call(rbind, lapply(split(raw, raw$N), function(z) data.frame(
  N = z$N[1L],
  rejection_10pct_as_p_ewc = mean(z$p_as_p_ewc <= 0.10, na.rm = TRUE),
  median_K = stats::median(z$K_ewc),
  mean_statistic = mean(z$statistic, na.rm = TRUE),
  sd_statistic = stats::sd(z$statistic, na.rm = TRUE),
  limit_mean = mean(REF_DRAWS), limit_sd = stats::sd(REF_DRAWS),
  share_missed_optimum = mean(z$missed_optimum),
  stringsAsFactors = FALSE
)))
summary <- merge(summary, extra, by = "N", all.x = TRUE)

save_results_bundle(raw, summary, "location_q2_G3")
utils::write.csv(REF_TAB, file.path(OUTPUT_DIR, "location_q2_G3_reference.csv"), row.names = FALSE)
print(summary, digits = 3)
message("12_location_q2_G3_pivotal.R completed.")
