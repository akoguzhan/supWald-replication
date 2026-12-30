# ==============================================================================
# Focused location-model comparator experiment.
#
# Related procedures only:
#   * AS-P sup-Wald (main proposed asymptotic test)
#   * MC sup-Wald test (B = COMPARISON_MC_DRAWS fresh Gaussian draws per
#     replication, same Kmeans routine as for the observed statistic)
#   * naive post-Kmeans Wald
#   * split-sample test
#   * APUY panel selective homogeneity test
#   * Yun-He cross-sectional selective test applied to sqrt(T) * Ybar_i
#   * oracle
#
# Covariance: AS-P, MC, naive, split-sample and oracle estimate the common
# covariance matrix by the pooled sample covariance matrix (independence over
# time imposed, df = N (T - 1)) from the sample they use
# (R/feasible_covariance.R); MC uses the pooled Wishart reference with df
# degrees of freedom, which is exact for these errors. AS-P uses the
# Edgeworth-corrected critical value (R/edgeworth.R). AS-P and MC with the known covariance matrix are
# reported as benchmarks. Yun-He requires a known variance by construction and
# uses sigma^2 = 1; SCI-PK estimates its covariance by its own EWC estimator.
#
# To control runtime, this is one q = 2, G = 2 Gaussian design with four signal
# cells. The separate paper experiments already study sample-size convergence,
# general G, robustness, and Monte Carlo calibration.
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
source(sw_path("R", "selective_apuy.R"))
source(sw_path("R", "selective_yun_he.R"))
source(sw_path("R", "comparator_simulation_helpers.R"))
source(sw_path("R", "edgeworth.R"))
ensure_cran_packages(c("openxlsx", "ggplot2", "dplyr", "tidyr"))

# These two methods are intentionally enabled only in this focused experiment.
RUN_APUY_SELECTIVE <- TRUE

# Preflight the external procedures before workers start. For Yun-He this also
# installs/checks dependencies and fills the local cache once, so workers do
# not compete to download the same files.
message("Preflight: APUY...")
apuy_preflight <- tryCatch({ load_apuy_packages(); TRUE }, error = function(e) {
  warning("APUY preflight failed: ", conditionMessage(e)); FALSE
})
if (!apuy_preflight) stop("APUY is required for Simulation/07_location_comparators.R.")

if (isTRUE(RUN_YUN_HE)) {
  message("Preflight: Yun-He...")
  yh_files <- tryCatch(source_yun_he_code(), error = function(e) {
    warning("Yun-He preflight failed: ", conditionMessage(e)); NULL
  })
  if (is.null(yh_files)) {
    warning("Yun-He is unavailable; its column will be NA.")
    RUN_YUN_HE <- FALSE
  } else {
    if (length(yh_files)) YH_LOCAL_PROPOSED_METHODS <- dirname(yh_files[1L])
    message("Preflight: Yun-He functional self-test...")
    yh_self <- tryCatch({ yun_he_self_test(); TRUE }, error = function(e) {
      warning("Yun-He functional self-test failed: ", conditionMessage(e)); FALSE
    })
    if (!yh_self) { warning("Yun-He self-test failed; its column will be NA."); RUN_YUN_HE <- FALSE }
  }
}

sw_prepare_parallel(); sw_parallel_status()
OUTPUT_DIR <- SIM_RESULTS_DIR
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Common Kmeans settings for the focused comparison (Section 6.2): ten starts
# and at most ITER_MAX = 100 Lloyd iterations for every procedure exposing them.
APUY_FOCUSED_NINIT <- as.integer(Sys.getenv("SUPWALD_APUY_COMP_NINIT", unset = as.character(COMPARISON_KMEANS_NSTART)))
APUY_FOCUSED_ITER_MAX <- as.integer(Sys.getenv("SUPWALD_APUY_COMP_ITER_MAX", unset = as.character(ITER_MAX)))
if (APUY_FOCUSED_NINIT < 1L || APUY_FOCUSED_ITER_MAX < 1L) stop("APUY focused Kmeans settings must be positive.")

apuy_diag <- apuy_estimator_diagnostics()
message("APUY source: ", apuy_diag$source_dir)
message("APUY Kmeans: ", apuy_diag$interpretation)
if (!isTRUE(apuy_diag$static_group_center) || isTRUE(apuy_diag$has_time_indexed_center)) {
  stop("APUY preflight did not recognize the supplied static location-panel Kmeans estimator.")
}

N <- as.integer(Sys.getenv("SUPWALD_LOCATION_COMP_N", unset = "60"))
Tobs <- as.integer(Sys.getenv("SUPWALD_LOCATION_COMP_T", unset = "100"))
D_GRID <- c(0, 2, 3, 4)
COMP_REPS <- as.integer(Sys.getenv(
  "SUPWALD_LOCATION_COMP_REPS",
  unset = if (MODE == "quick") "30" else as.character(COMPARATOR_REPS)
))
COMP_KMEANS_NSTART <- as.integer(Sys.getenv(
  "SUPWALD_LOCATION_COMP_NSTART",
  unset = as.character(COMPARISON_KMEANS_NSTART)
))
COMP_MC_DRAWS <- COMPARISON_MC_DRAWS
G <- 2L
Q <- 2L
reference <- as_common_g2_reference()
invisible(ew_b(Q, G))
ew_p <- function(tst) if (is.finite(tst$statistic)) ew_pvalue_draws(tst$statistic, N, Q, G, reference$draws) else NA_real_

if (N %% 2L != 0L) stop("SUPWALD_LOCATION_COMP_N must be even.")
if (Tobs < 8L) stop("SUPWALD_LOCATION_COMP_T is too small.")
if (COMP_REPS < 1L) stop("SUPWALD_LOCATION_COMP_REPS must be positive.")

run_one <- function(d, rep) {
  seed_data <- SEED_DATA + 71000000L + 10000L * round(10 * d) + rep
  dgp <- comp_make_location_panel_q2(N, Tobs, d, seed = seed_data)
  # Feasible procedures use the pooled sample covariance matrix
  # (R/feasible_covariance.R), computed from the panel used by the test:
  # the full sample, or the clustering and testing halves of sample splitting.
  Z <- fc_location_panel_summaries(dgp$Y)

  as_test <- as_common_g2_test(
    Z$full, common_cov = Z$Omega_full, reference = reference,
    nstart = COMP_KMEANS_NSTART, seed = SEED_SUP + rep
  )
  naive_p <- if (is.finite(as_test$W)) {
    stats::pchisq(as_test$W, df = Q * (G - 1L), lower.tail = FALSE)
  } else NA_real_
  # MC test with the pooled Wishart reference (exact for these errors):
  # Z ~ N(0, I), S ~ Wishart(I, df)/df, df = N (T - 1), same routine and kmeans seed.
  mc_ref <- fc_pooled_wishart_reference(
    N = N, q = Q, G = G, B = COMP_MC_DRAWS, df = Z$df_full, nstart = COMP_KMEANS_NSTART,
    kmeans_seed = SEED_SUP + rep,
    draw_seed = SEED_NULL + 73000000L + 2000000L * round(d) + 1000L * rep
  )
  mc_p <- mc_pvalue(as_test$W, mc_ref)

  # Benchmarks with the known covariance matrix I_2.
  as_known <- as_common_g2_test(
    Z$full, common_cov = diag(Q), reference = reference,
    nstart = COMP_KMEANS_NSTART, seed = SEED_SUP + rep
  )
  mc_known <- mc_pvalue(as_known$W, as_mc_reference_kmeans(
    n = N, q = Q, G = G, B = COMP_MC_DRAWS, nstart = COMP_KMEANS_NSTART,
    kmeans_seed = SEED_SUP + rep,
    draw_seed = SEED_NULL + 73000000L + 2000000L * round(d) + 1000L * rep
  ))

  split <- sim_split_known_identity_test(
    Z$training %*% fc_inv_sqrt_sym(Z$Omega_training),
    Z$testing %*% fc_inv_sqrt_sym(Z$Omega_testing),
    G = G, nstart = COMP_KMEANS_NSTART
  )
  oracle <- sim_oracle_known_identity_test(Z$full %*% fc_inv_sqrt_sym(Z$Omega_full), dgp$group)

  apuy <- tryCatch(
    run_apuy_homogeneity_multivariate(
      dgp$Y, G = G,
      ninit = APUY_FOCUSED_NINIT, iter_max = APUY_FOCUSED_ITER_MAX,
      seed = SEED_DATA + 72000000L + 10000L * round(10 * d) + rep
    ),
    error = function(e) list(
      p_value = NA_real_, valid = FALSE,
      error_message = conditionMessage(e), warnings = character(), cluster = NULL
    )
  )

  yh <- if (!isTRUE(RUN_YUN_HE)) list(p_value = NA_real_, valid = FALSE, error = "Yun-He disabled", cluster = NULL) else tryCatch(
    run_yun_he_selective(
      Z$full, G = G, sigma2 = 1,
      seed = SEED_YUN_HE + 10000L * round(10 * d) + rep,
      iter_max = YH_ITER_MAX
    ),
    error = function(e) list(
      p_value = NA_real_, valid = FALSE,
      error = conditionMessage(e), cluster = NULL
    )
  )

  data.frame(
    N = N,
    T = Tobs,
    q = Q,
    G = G,
    d = d,
    delta_original = dgp$delta,
    replication = rep,
    p_as_p = ew_p(as_test),
    p_as_p_first = as_test$p_value,
    p_mc = mc_p,
    p_as_p_known = ew_p(as_known),
    p_mc_known = mc_known,
    df_cov = Z$df_full,
    p_naive = naive_p,
    p_split = split$p_value,
    p_apuy = apuy$p_value,
    p_yun_he = yh$p_value,
    p_oracle = oracle$p_value,
    acc_as = if (!is.null(as_test$cluster)) best_binary_accuracy(as_test$cluster, dgp$group) else NA_real_,
    acc_split = if (!is.null(split$cluster)) best_binary_accuracy(split$cluster, dgp$group) else NA_real_,
    acc_apuy = if (!is.null(apuy$cluster)) best_binary_accuracy(apuy$cluster, dgp$group) else NA_real_,
    acc_yun_he = if (!is.null(yh$cluster)) best_binary_accuracy(yh$cluster, dgp$group) else NA_real_,
    apuy_valid = isTRUE(apuy$valid) && is.finite(apuy$p_value),
    yun_he_valid = isTRUE(yh$valid) && is.finite(yh$p_value),
    apuy_error = if (!is.null(apuy$error_message)) as.character(apuy$error_message)[1L] else NA_character_,
    apuy_warning = if (!is.null(apuy$warnings) && length(apuy$warnings)) paste(unique(apuy$warnings), collapse = " | ") else NA_character_,
    yun_he_error = if (!is.null(yh$error)) as.character(yh$error)[1L] else NA_character_,
    stringsAsFactors = FALSE
  )
}

cells <- as.list(D_GRID)
checkpoint_dir <- sw_checkpoint_dir(
  "location_selective_comparators_iid_v2",
  settings = list(N = N, T = Tobs, d = D_GRID, reps = COMP_REPS,
                  nstart = COMP_KMEANS_NSTART, apuy_ninit = APUY_FOCUSED_NINIT,
                  apuy_iter = APUY_FOCUSED_ITER_MAX, mc_draws = COMP_MC_DRAWS,
                  yun_he = RUN_YUN_HE, yh_iter = YH_ITER_MAX,
                  yun_he_engine = "native_KmeansInference_v3_no_global_switch")
)
cell_results <- sw_parallel_lapply(
  cells,
  function(d) do.call(rbind, lapply(seq_len(COMP_REPS), function(rep) run_one(d, rep))),
  label = paste0("Location selective comparators (", MODE, ")"),
  checkpoint_dir = checkpoint_dir
)
raw <- do.call(rbind, cell_results)

pmap <- c(
  "AS-P" = "p_as_p",
  "AS-P (first order)" = "p_as_p_first",
  "MC" = "p_mc",
  "AS-P (known covariance)" = "p_as_p_known",
  "MC (known covariance)" = "p_mc_known",
  "Naive" = "p_naive",
  "Split" = "p_split",
  "SCI-PK" = "p_apuy",
  "Yun-He" = "p_yun_he",
  "Oracle" = "p_oracle"
)
summary <- summarize_pvalues(raw, pmap, c("N", "T", "q", "G", "d", "delta_original"))
save_results_bundle(raw, summary, "location_selective_comparators")

validity <- stats::aggregate(
  cbind(apuy_valid = as.numeric(raw$apuy_valid), yun_he_valid = as.numeric(raw$yun_he_valid)) ~ d,
  data = raw, FUN = mean
)
utils::write.csv(validity, file.path(OUTPUT_DIR, "location_selective_comparators_validity.csv"), row.names = FALSE)

# Summarize clustering accuracy method by method. Do not use aggregate() on the
# four columns jointly: aggregate.formula applies complete-case deletion before
# FUN, so one method with unavailable cluster labels can delete every row.
mean_finite <- function(x) {
  x <- as.numeric(x)
  if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
}
if (!nrow(raw)) stop("No comparator replications were returned; inspect the checkpoint/error logs before summarizing.")
dvals <- sort(unique(raw$d))
acc <- do.call(rbind, lapply(dvals, function(dd) {
  z <- raw[raw$d == dd, , drop = FALSE]
  data.frame(
    d = dd,
    acc_as = mean_finite(z$acc_as),
    acc_split = mean_finite(z$acc_split),
    acc_apuy = mean_finite(z$acc_apuy),
    acc_yun_he = mean_finite(z$acc_yun_he),
    n_acc_as = sum(is.finite(z$acc_as)),
    n_acc_split = sum(is.finite(z$acc_split)),
    n_acc_apuy = sum(is.finite(z$acc_apuy)),
    n_acc_yun_he = sum(is.finite(z$acc_yun_he)),
    stringsAsFactors = FALSE
  )
}))
utils::write.csv(acc, file.path(OUTPUT_DIR, "location_selective_comparators_clustering.csv"), row.names = FALSE)

print(plot_power(
  summary,
  signal = "d",
  title = "Location model: focused comparator experiment",
  filename = "location_selective_comparators_power.pdf"
))

message("07_location_comparators.R completed.")
