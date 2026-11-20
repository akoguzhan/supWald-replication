# ==============================================================================
# Validity of the Monte Carlo test with a small number of draws.
#
# Theorem 4.1: under Gaussian errors with known covariance matrices and a
# translation-equivariant clustering routine, P(p_MC <= alpha) equals
# floor(alpha (B + 1)) / (B + 1) for EVERY B, whether or not the routine finds
# the global optimum. Theorem 4.3: with estimated covariance matrices and
# non-Gaussian errors the same holds asymptotically for fixed B.
#
# Panel A (size). For every outer replication one observed sample and
# max(SMALL_B_GRID) Gaussian reference samples are drawn; the p-value with B
# draws uses the first B reference statistics, so each column is a genuine MC
# test with B draws. Designs (q = 2, G = 2, n in {15, 30, 60}):
#   A1 spherical, known I_2, Kmeans with 10 starts;
#   A2 spherical, known I_2, Lloyd from a single random start (local optimum);
#   A3 heterogeneous covariance shapes, known Omega_i, weighted 2-means;
#   A4 feasible: standardized centered chi^2_4 innovations, T = 50, common
#      covariance Omega_0 estimated by the pooled estimator, reference draws
#      from N(0, Omega_hat).
# Panel B (power). Design A1 with n = 60 under the local alternatives
# d in {2, 3, 4}, B in {19, 39, 99, 499}, with AS-P as a benchmark.
# ==============================================================================

if (!requireNamespace("here", quietly = TRUE)) install.packages("here", repos = "https://cloud.r-project.org")
source(here::here("R", "00_config.R"))
source(sw_path("R", "packages.R"))
source(sw_path("R", "core_utils.R"))
source(sw_path("R", "progress_utils.R"))
source(sw_path("R", "parallel_utils.R"))
source(sw_path("R", "asymptotic_tests.R"))
source(sw_path("R", "simulation_dgps_v2.R"))

sw_prepare_parallel(); sw_parallel_status()
OUTPUT_DIR <- SIM_RESULTS_DIR
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

N_GRID <- c(15L, 30L, 60L)
B_GRID <- SMALL_B_GRID
B_MAX <- max(B_GRID)
ALPHAS <- c(0.05, 0.10)
T_FEASIBLE <- 50L
OMEGA0 <- matrix(c(1, 0.5, 0.5, 1), 2L, 2L)
WEIGHTED_NSTART <- 5L
WEIGHTED_EXTREME <- 4L
BLOCK <- 100L
DESIGNS <- c(
  A1 = "Spherical, 10 starts",
  A2 = "Spherical, single start",
  A3 = "Heterogeneous shapes, weighted",
  A4 = "Feasible, chi2(4), estimated covariance"
)
DESIGN_REPS <- c(A1 = SMALL_B_REPS, A2 = SMALL_B_REPS, A3 = ceiling(SMALL_B_REPS / 2), A4 = SMALL_B_REPS)

OMEGA_MASTER <- sim_make_covariance_array(max(N_GRID), "heterogeneous_shape", seed = SEED_DATA + 91001L)
HET <- lapply(setNames(N_GRID, N_GRID), function(N) {
  Om <- sim_subset_covariance_array(OMEGA_MASTER, N)
  list(
    Omega = Om,
    precision = as_covariance_components(Om),
    starts = as_make_fixed_start_pairs(N, WEIGHTED_NSTART, SEED_SUP + N)
  )
})

one_size_rep <- function(design, N, rep) {
  dseed <- SEED_SMALL_B + 10000000L * match(design, names(DESIGNS)) + 100000L * N + 10L * rep
  rseed <- SEED_SMALL_B + 500000000L + 10000000L * match(design, names(DESIGNS)) + 1000L * (N %/% 15L) * 1000L + 100L * rep
  if (design %in% c("A1", "A2")) {
    nst <- if (design == "A1") 10L else 1L
    set.seed(dseed)
    X <- matrix(stats::rnorm(2L * N), N, 2L)
    fit <- run_multistart_kmeans(X, 2L, nstart = nst, seed = SEED_SUP, iter_max = ITER_MAX)
    W <- if (inherits(fit, "kmeans_error")) NA_real_ else between_ss(X, fit$cluster)
    ref <- as_mc_reference_kmeans(N, 2L, 2L, B = B_MAX, nstart = nst, kmeans_seed = SEED_SUP, draw_seed = rseed)
  } else if (design == "A3") {
    h <- HET[[as.character(N)]]
    set.seed(dseed)
    X <- as_draw_heterogeneous_gaussian(h$Omega)
    fit <- tryCatch(as_weighted_2means(X, h$precision, h$starts, n_extreme = WEIGHTED_EXTREME), error = function(e) NULL)
    W <- if (is.null(fit)) NA_real_ else fit$W
    ref <- as_mc_reference_weighted(h$Omega, h$precision, h$starts, B = B_MAX, draw_seed = rseed, n_extreme = WEIGHTED_EXTREME)
  } else {
    dat <- sim_location_scaled_means_with_pooled_cov(
      n = N, Tobs = T_FEASIBLE, Omega = OMEGA0, error = "chisq", seed = dseed
    )
    # Whitening with Omega_hat and drawing N(0, I) references is the same as
    # drawing N(0, Omega_hat) references and whitening them with Omega_hat.
    Z <- dat$X %*% as_inv_sqrt_pd(dat$Omega_hat)
    fit <- run_multistart_kmeans(Z, 2L, nstart = 10L, seed = SEED_SUP, iter_max = ITER_MAX)
    W <- if (inherits(fit, "kmeans_error")) NA_real_ else between_ss(Z, fit$cluster)
    ref <- as_mc_reference_kmeans(N, 2L, 2L, B = B_MAX, nstart = 10L, kmeans_seed = SEED_SUP, draw_seed = rseed)
  }
  p <- mc_pvalues_by_B(W, ref, B_GRID)
  out <- data.frame(design = design, design_label = DESIGNS[[design]], N = N, replication = rep, W = W, stringsAsFactors = FALSE)
  for (j in seq_along(B_GRID)) out[[paste0("p_B", B_GRID[j])]] <- p[j]
  out
}

size_units <- do.call(rbind, lapply(names(DESIGNS), function(dg) {
  nb <- ceiling(DESIGN_REPS[[dg]] / BLOCK)
  expand.grid(design = dg, N = N_GRID, block = seq_len(nb), KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
}))

size_raw <- do.call(rbind, sw_parallel_lapply(
  as.list(seq_len(nrow(size_units))),
  function(ii) {
    u <- size_units[ii, ]
    reps <- ((u$block - 1L) * BLOCK + 1L):min(u$block * BLOCK, DESIGN_REPS[[u$design]])
    do.call(rbind, lapply(reps, function(rep) one_size_rep(u$design, u$N, rep)))
  },
  label = paste0("Small-B MC validity: size (", MODE, ")"),
  checkpoint_dir = sw_checkpoint_dir("location_mc_small_B_size", settings = list(
    reps = DESIGN_REPS, N = N_GRID, B = B_GRID, block = BLOCK, T = T_FEASIBLE,
    wn = WEIGHTED_NSTART, we = WEIGHTED_EXTREME))
))
size_raw <- size_raw[order(size_raw$design, size_raw$N, size_raw$replication), ]

size_summary <- do.call(rbind, lapply(split(size_raw, interaction(size_raw$design, size_raw$N, drop = TRUE)), function(z) {
  do.call(rbind, lapply(B_GRID, function(B) {
    p <- z[[paste0("p_B", B)]]
    ok <- is.finite(p)
    do.call(rbind, lapply(ALPHAS, function(a) {
      r <- mean(p[ok] <= a + 1e-12)
      data.frame(
        design = z$design[1L], design_label = z$design_label[1L], N = z$N[1L],
        B = B, alpha = a,
        exact_level = floor(a * (B + 1) + 1e-9) / (B + 1),
        rejection_rate = r,
        se = sqrt(r * (1 - r) / sum(ok)),
        n_valid = sum(ok), n_total = length(p),
        stringsAsFactors = FALSE
      )
    }))
  }))
}))
rownames(size_summary) <- NULL
size_summary$z_vs_exact <- (size_summary$rejection_rate - size_summary$exact_level) /
  sqrt(size_summary$exact_level * (1 - size_summary$exact_level) / size_summary$n_valid)

# Uniformity of the MC p-values on their grid: Kolmogorov distance between the
# empirical distribution of p_MC and the discrete uniform law on {1,...,B+1}/(B+1).
unif_rows <- do.call(rbind, lapply(split(size_raw, interaction(size_raw$design, size_raw$N, drop = TRUE)), function(z) {
  do.call(rbind, lapply(B_GRID, function(B) {
    p <- z[[paste0("p_B", B)]]; p <- p[is.finite(p)]
    grid <- seq_len(B + 1L) / (B + 1)
    emp <- vapply(grid, function(g) mean(p <= g + 1e-12), numeric(1))
    data.frame(design = z$design[1L], N = z$N[1L], B = B, n = length(p),
               ks_distance = max(abs(emp - grid)), stringsAsFactors = FALSE)
  }))
}))
rownames(unif_rows) <- NULL

# ------------------------------------------------------------------------------
# Panel B: power under local alternatives.
# ------------------------------------------------------------------------------

N_POWER <- 60L
D_POWER <- c(2, 3, 4)
B_POWER <- c(19L, 39L, 99L, 499L)
AS_REF <- as_common_g2_reference()

power_units <- expand.grid(d = D_POWER, block = seq_len(ceiling(SMALL_B_POWER_REPS / BLOCK)), KEEP.OUT.ATTRS = FALSE)
power_raw <- do.call(rbind, sw_parallel_lapply(
  as.list(seq_len(nrow(power_units))),
  function(ii) {
    d <- power_units$d[ii]
    reps <- ((power_units$block[ii] - 1L) * BLOCK + 1L):min(power_units$block[ii] * BLOCK, SMALL_B_POWER_REPS)
    do.call(rbind, lapply(reps, function(rep) {
      loc <- sim_local_two_group_shift(N_POWER, d, q = 2L, direction = c(1, 0))
      set.seed(SEED_SMALL_B + 900000000L + 100000L * round(10 * d) + rep)
      X <- loc$mean_scaled_whitened + matrix(stats::rnorm(2L * N_POWER), N_POWER, 2L)
      as_test <- as_common_g2_test(X, diag(2L), reference = AS_REF, nstart = 10L, seed = SEED_SUP)
      ref <- as_mc_reference_kmeans(
        N_POWER, 2L, 2L, B = max(B_POWER), nstart = 10L, kmeans_seed = SEED_SUP,
        draw_seed = SEED_SMALL_B + 1000000000L + 1000000L * round(10 * d) + 1000L * rep
      )
      p <- mc_pvalues_by_B(as_test$W, ref, B_POWER)
      out <- data.frame(N = N_POWER, d = d, replication = rep, p_as_p = as_test$p_value, stringsAsFactors = FALSE)
      for (j in seq_along(B_POWER)) out[[paste0("p_B", B_POWER[j])]] <- p[j]
      out
    }))
  },
  label = paste0("Small-B MC validity: power (", MODE, ")"),
  checkpoint_dir = sw_checkpoint_dir("location_mc_small_B_power", settings = list(
    reps = SMALL_B_POWER_REPS, N = N_POWER, d = D_POWER, B = B_POWER, block = BLOCK))
))
power_raw <- power_raw[order(power_raw$d, power_raw$replication), ]
pmap <- c("AS-P" = "p_as_p", setNames(paste0("p_B", B_POWER), paste0("MC B=", B_POWER)))
power_summary <- summarize_pvalues(power_raw, pmap, c("N", "d"))

save_results_bundle(size_raw, size_summary, "location_mc_small_B")
utils::write.csv(unif_rows, file.path(OUTPUT_DIR, "location_mc_small_B_uniformity.csv"), row.names = FALSE)
utils::write.csv(power_raw, file.path(OUTPUT_DIR, "location_mc_small_B_power_raw.csv"), row.names = FALSE)
utils::write.csv(power_summary, file.path(OUTPUT_DIR, "location_mc_small_B_power_summary.csv"), row.names = FALSE)

message("10_location_mc_small_B.R completed.")
