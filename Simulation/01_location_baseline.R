# ==============================================================================
# Main location experiment: pivotal asymptotic test, q = 2 and G = 2.
#
# Purpose:
#   * establish size and local power of the main AS-P test under the clean
#     common-covariance Gaussian reference experiment;
#   * compare with the naive post-clustering Wald test, sample splitting, and
#     the infeasible oracle;
#   * do NOT run the Monte Carlo test here.
#
# The experiment works with the sufficient statistics X_i = sqrt(T) Ybar_i.
# Under Gaussian errors these are exactly Gaussian for every T, so the exercise
# isolates the cross-sectional first-order approximation and local-power scale.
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

N_GRID <- c(30L, 60L, 120L, 240L)
D_GRID <- seq(0, 5, by = 0.5)
T_NOMINAL <- 100L
Q <- 2L
G <- 2L

reference <- as_common_g2_reference()

run_one <- function(N, d, rep) {
  loc <- sim_local_two_group_shift(N, d, q = Q, shares = c(0.5, 0.5), direction = c(1, 0))
  dat <- sim_gaussian_split_whitened(
    loc$mean_scaled_whitened,
    seed = SEED_DATA + 100000L * N + 1000L * round(10 * d) + rep
  )
  as_test <- as_common_g2_test(dat$full, diag(Q), reference = reference)
  naive_p <- if (is.finite(as_test$W)) stats::pchisq(as_test$W, df = Q * (G - 1L), lower.tail = FALSE) else NA_real_
  split <- sim_split_known_identity_test(dat$training, dat$testing, G = G)
  oracle <- sim_oracle_known_identity_test(dat$full, loc$group)
  acc_as <- if (!is.null(as_test$cluster)) best_binary_accuracy(as_test$cluster, loc$group) else NA_real_
  acc_split <- if (!is.null(split$cluster)) best_binary_accuracy(split$cluster, loc$group) else NA_real_
  data.frame(
    N = N,
    T = T_NOMINAL,
    d = d,
    delta_original = d * N^(-1 / 4) * T_NOMINAL^(-1 / 2),
    replication = rep,
    p_as_p = as_test$p_value,
    p_naive = naive_p,
    p_split = split$p_value,
    p_oracle = oracle$p_value,
    acc_as = acc_as,
    acc_split = acc_split,
    stringsAsFactors = FALSE
  )
}

cells <- expand.grid(N = N_GRID, d = D_GRID, KEEP.OUT.ATTRS = FALSE)
cell_results <- sw_parallel_lapply(
  as.list(seq_len(nrow(cells))),
  function(ii) {
    N <- cells$N[ii]
    d <- cells$d[ii]
    reps <- if (d == 0) AS_MAIN_REPS else AS_POWER_REPS
    do.call(rbind, lapply(seq_len(reps), function(rep) run_one(N, d, rep)))
  },
  label = paste0("Main pivotal AS simulation (", MODE, ")")
)
raw <- do.call(rbind, cell_results)

summary <- summarize_pvalues(
  raw,
  c(
    "AS-P" = "p_as_p",
    "Naive" = "p_naive",
    "Split" = "p_split",
    "Oracle" = "p_oracle"
  ),
  c("N", "T", "d", "delta_original")
)
summary$sample <- paste0("N = ", summary$N)

save_results_bundle(raw, summary, "location_asymptotic_main")
utils::write.csv(summary[summary$d == 0, ], file.path(OUTPUT_DIR, "location_asymptotic_main_size.csv"), row.names = FALSE)
print(plot_power(
  summary,
  signal = "d",
  facet = "sample",
  title = "Pivotal asymptotic test: local power",
  filename = "location_asymptotic_main_power.pdf"
))

acc_summary <- stats::aggregate(
  cbind(acc_as, acc_split) ~ N + T + d,
  data = raw,
  FUN = function(x) mean(x[is.finite(x)])
)
utils::write.csv(acc_summary, file.path(OUTPUT_DIR, "location_asymptotic_main_clustering.csv"), row.names = FALSE)

message("01_location_baseline.R completed. MC calibration was not used.")
