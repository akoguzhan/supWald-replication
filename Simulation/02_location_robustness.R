# ==============================================================================
# Location robustness experiments for the asymptotic tests.
#
# Part A: feasible pooled covariance estimation in the pivotal common-covariance
#         case under Gaussian, heavy-tailed, and skewed innovations.
# Part B: the q = 2, G = 2 directional AS-H implementation developed in the
#         diagnostic code under fixed covariance arrays, using the true
#         covariance matrices to isolate the Gaussian-process approximation.
#
# The Monte Carlo test is intentionally absent from both parts.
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

# ------------------------------------------------------------------------------
# Part A. Common covariance, true versus pooled estimated covariance.
# ------------------------------------------------------------------------------

COMMON_DESIGNS <- data.frame(
  N = c(40L, 80L, 160L),
  Tobs = c(50L, 100L, 200L)
)
ERRORS <- c("gaussian", "t5", "chisq")
OMEGA0 <- matrix(c(1, 0.5, 0.5, 1), 2L, 2L)
REF_P <- as_common_g2_reference()
source(sw_path("R", "edgeworth.R"))
ew_p <- function(tst, N) if (is.finite(tst$statistic)) ew_pvalue_draws(tst$statistic, N, 2L, 2L, REF_P$draws) else NA_real_

common_cells <- expand.grid(
  design = seq_len(nrow(COMMON_DESIGNS)),
  error_index = seq_along(ERRORS),
  KEEP.OUT.ATTRS = FALSE
)

common_results <- sw_parallel_lapply(
  as.list(seq_len(nrow(common_cells))),
  function(ii) {
    j <- common_cells$design[ii]
    err <- ERRORS[common_cells$error_index[ii]]
    N <- COMMON_DESIGNS$N[j]
    Tobs <- COMMON_DESIGNS$Tobs[j]
    do.call(rbind, lapply(seq_len(AS_ROBUST_REPS), function(rep) {
      dat <- sim_location_scaled_means_with_pooled_cov(
        n = N,
        Tobs = Tobs,
        Omega = OMEGA0,
        error = err,
        seed = SEED_DATA + 10000000L + 100000L * N + 1000L * Tobs + 10L * common_cells$error_index[ii] + rep
      )
      as_true <- as_common_g2_test(dat$X, OMEGA0, reference = REF_P)
      as_pool <- as_common_g2_test(dat$X, dat$Omega_hat, reference = REF_P)
      data.frame(
        covariance_design = "common",
        error = err,
        N = N,
        T = Tobs,
        n_over_T = N / Tobs,
        replication = rep,
        p_as_true_cov = ew_p(as_true, N),
        p_as_pooled_cov = ew_p(as_pool, N),
        p_as_true_cov_first = as_true$p_value,
        p_as_pooled_cov_first = as_pool$p_value,
        stringsAsFactors = FALSE
      )
    }))
  },
  label = paste0("Common-covariance feasible AS robustness (", MODE, ")")
)
raw_common <- do.call(rbind, common_results)
summary_common <- summarize_pvalues(
  raw_common,
  c("AS-P true covariance" = "p_as_true_cov", "AS-P pooled covariance" = "p_as_pooled_cov",
    "AS-P true covariance (first order)" = "p_as_true_cov_first",
    "AS-P pooled covariance (first order)" = "p_as_pooled_cov_first"),
  c("covariance_design", "error", "N", "T", "n_over_T")
)
save_results_bundle(raw_common, summary_common, "location_common_covariance_robustness")

# ------------------------------------------------------------------------------
# Part B. Fixed covariance arrays, directional q = 2, G = 2 AS-H only.
# ------------------------------------------------------------------------------

N_HET <- c(40L, 80L, 160L)
COV_DESIGNS <- c("common_shape", "heterogeneous_shape")
NMAX <- max(N_HET)
MASTER_ARRAYS <- list(
  common_shape = sim_make_covariance_array(NMAX, "common_shape", seed = SEED_DATA + 21001L),
  heterogeneous_shape = sim_make_covariance_array(NMAX, "heterogeneous_shape", seed = SEED_DATA + 21002L)
)

HET_REFS <- list()
HET_STARTS <- list()
for (cov_design in COV_DESIGNS) {
  for (N in N_HET) {
    key <- paste(cov_design, N, sep = "_")
    Om <- sim_subset_covariance_array(MASTER_ARRAYS[[cov_design]], N)
    HET_REFS[[key]] <- as_h_reference_g2_q2(
      Om,
      angle_grid_size = AS_ANGLE_GRID,
      gp_draws = AS_GP_DRAWS,
      seed = SEED_AS_GP + N + if (cov_design == "heterogeneous_shape") 10000L else 0L
    )
    HET_STARTS[[key]] <- as_make_fixed_start_pairs(N, AS_KMEANS_NSTART, SEED_SUP + N)
  }
}

draw_from_reference <- function(ref) {
  cc <- ref$precision
  n <- length(cc$v11)
  z1 <- stats::rnorm(n)
  z2 <- stats::rnorm(n)
  l11 <- sqrt(cc$v11)
  l21 <- cc$v12 / l11
  l22 <- sqrt(pmax(cc$v22 - l21^2, 1e-14))
  cbind(l11 * z1, l21 * z1 + l22 * z2)
}

het_cells <- expand.grid(
  covariance_design = COV_DESIGNS,
  N = N_HET,
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)

het_results <- sw_parallel_lapply(
  as.list(seq_len(nrow(het_cells))),
  function(ii) {
    cov_design <- het_cells$covariance_design[ii]
    N <- het_cells$N[ii]
    key <- paste(cov_design, N, sep = "_")
    ref <- HET_REFS[[key]]
    starts <- HET_STARTS[[key]]
    Om <- sim_subset_covariance_array(MASTER_ARRAYS[[cov_design]], N)
    do.call(rbind, lapply(seq_len(AS_ROBUST_REPS), function(rep) {
      set.seed(SEED_DATA + 20000000L + 100000L * N + 1000L * match(cov_design, COV_DESIGNS) + rep)
      X <- draw_from_reference(ref)
      tst <- as_h_test_g2_q2(X, Om, reference = ref, start_pairs = starts)
      data.frame(
        covariance_design = cov_design,
        N = N,
        replication = rep,
        kappa_n = ref$kappa,
        p_as_h = tst$p_value,
        statistic_as_h = tst$statistic,
        stringsAsFactors = FALSE
      )
    }))
  },
  label = paste0("Heterogeneous-covariance AS-H robustness (", MODE, ")")
)
raw_het <- do.call(rbind, het_results)
summary_het <- summarize_pvalues(raw_het, c("AS-H directional" = "p_as_h"), c("covariance_design", "N", "kappa_n"))
save_results_bundle(raw_het, summary_het, "location_heterogeneous_asymptotic")

message("02_location_robustness.R completed. MC calibration was not used. The heterogeneous-shape panel is a stress test of the practical directional AS-H implementation.")
