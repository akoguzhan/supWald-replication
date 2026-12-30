# ==============================================================================
# Finite-sample calibration: pivotal asymptotic test versus Monte Carlo test.
#
# Design: q = 2, G = 2, spherical Gaussian null with known covariance I_2,
# n in {15, 30, 60, 120}. Under this design the MC test is exact for every B
# (Theorem 4), whereas AS-P uses the Edgeworth-corrected critical value
# c + b/sqrt(n) (R/edgeworth.R); the first-order AS-P of Corollary 1 is
# reported too.
#
# The MC test is implemented literally: every outer replication draws its own
# B = TARGET_MC_NULL_DRAWS Gaussian reference samples and reruns the same
# Kmeans routine (TARGET_MC_NSTART starts, ITER_MAX Lloyd iterations, common
# kmeans seed) on each of them. No reference sample is shared across
# replications, so the replications are independent and the reported
# rejection frequencies have the usual binomial standard errors.
#
# The small-B validity experiment is in 10_location_mc_small_B.R.
# ==============================================================================

if (!requireNamespace("here", quietly = TRUE)) install.packages("here", repos = "https://cloud.r-project.org")
source(here::here("R", "00_config.R"))
source(sw_path("R", "packages.R"))
source(sw_path("R", "core_utils.R"))
source(sw_path("R", "progress_utils.R"))
source(sw_path("R", "parallel_utils.R"))
source(sw_path("R", "asymptotic_tests.R"))
source(sw_path("R", "simulation_dgps_v2.R"))
source(sw_path("R", "edgeworth.R"))

sw_prepare_parallel(); sw_parallel_status()
OUTPUT_DIR <- SIM_RESULTS_DIR
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

N_COMMON <- c(15L, 30L, 60L, 120L)
AS_REF_COMMON <- as_common_g2_reference()
invisible(ew_b(2L, 2L))
B_MC <- TARGET_MC_NULL_DRAWS
BLOCK <- 50L   # replications per parallel work unit

units <- expand.grid(block = seq_len(ceiling(TARGET_MC_OUTER_REPS / BLOCK)), N = N_COMMON, KEEP.OUT.ATTRS = FALSE)

run_unit <- function(ii) {
  N <- units$N[ii]
  reps <- ((units$block[ii] - 1L) * BLOCK + 1L):min(units$block[ii] * BLOCK, TARGET_MC_OUTER_REPS)
  do.call(rbind, lapply(reps, function(rep) {
    set.seed(SEED_DATA + 40000000L + 100000L * N + rep)
    X <- matrix(stats::rnorm(2L * N), N, 2L)
    as_test <- as_common_g2_test(
      X, common_cov = diag(2L), reference = AS_REF_COMMON,
      nstart = TARGET_MC_NSTART, seed = SEED_SUP
    )
    ref <- as_mc_reference_kmeans(
      n = N, q = 2L, G = 2L, B = B_MC, nstart = TARGET_MC_NSTART,
      kmeans_seed = SEED_SUP,
      draw_seed = SEED_TARGET_MC + 1000000L * (N %/% 15L) + 1000L * rep
    )
    data.frame(
      panel = "common spherical",
      N = N,
      replication = rep,
      p_as = if (is.finite(as_test$statistic)) ew_pvalue_draws(as_test$statistic, N, 2L, 2L, AS_REF_COMMON$draws) else NA_real_,
      p_as_first = as_test$p_value,
      p_mc = mc_pvalue(as_test$W, ref),
      W = as_test$W,
      mc_W_critical_95 = as.numeric(stats::quantile(ref, 0.95, type = 8, names = FALSE)),
      n_ref_valid = sum(is.finite(ref)),
      stringsAsFactors = FALSE
    )
  }))
}

raw <- do.call(rbind, sw_parallel_lapply(
  as.list(seq_len(nrow(units))), run_unit,
  label = paste0("MC finite-sample calibration (", MODE, ")"),
  checkpoint_dir = sw_checkpoint_dir("location_mc_finite_sample", settings = list(v = "edgeworth",
    reps = TARGET_MC_OUTER_REPS, B = B_MC, nstart = TARGET_MC_NSTART, N = N_COMMON, block = BLOCK))
))
raw <- raw[order(raw$N, raw$replication), ]
summary <- summarize_pvalues(raw, c("AS-P" = "p_as", "AS-P (first order)" = "p_as_first", "MC" = "p_mc"), c("panel", "N"))
summary$B_mc <- B_MC
save_results_bundle(raw, summary, "location_mc_finite_sample")

calib <- stats::aggregate(
  cbind(mc_W_critical_95, W) ~ N, data = raw,
  FUN = function(x) mean(x, na.rm = TRUE)
)
names(calib) <- c("N", "mean_mc_W_critical_95", "mean_W")
b95 <- with(ew_b(2L, 2L), b[abs(alpha - 0.05) < 1e-9])
calib$as_W_critical_95 <- calib$N * AS_REF_COMMON$kappa + sqrt(calib$N) * AS_REF_COMMON$critical_95 + b95
calib$as_first_W_critical_95 <- calib$N * AS_REF_COMMON$kappa + sqrt(calib$N) * AS_REF_COMMON$critical_95
calib$as_critical_95 <- AS_REF_COMMON$critical_95
calib$kappa <- AS_REF_COMMON$kappa
calib$B_mc <- B_MC
utils::write.csv(calib, file.path(OUTPUT_DIR, "location_mc_finite_sample_calibration.csv"), row.names = FALSE)

message("08_location_mc_finite_sample.R completed: fresh B = ", B_MC, " reference draws per replication.")
