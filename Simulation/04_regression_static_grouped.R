# ==============================================================================
# Static latent-group regression comparator experiment.
#
# DGP:
#   Y_it = eta_i + X_it' beta_{g_i} + u_it,
# with two regressors, two equally sized latent groups, and Gaussian errors.
# The regressor design is constructed so every unit has the same conditional
# slope covariance while regressors still vary across units. This gives a clean
# AS-P benchmark and is compatible with the Akgun-Okui PCR procedure.
#
# Methods:
#   * AS-P sup-Wald on unit-specific slope estimates, with the Edgeworth-
#     corrected critical value (R/edgeworth.R); first-order version reported too
#   * MC sup-Wald test: B = COMPARISON_MC_DRAWS fresh draws per replication.
#     Because the whitened slope estimates are N(., I) times sigma/sigma_hat
#     and sigma_hat^2 is independent of them, each reference statistic is the
#     Kmeans Wald statistic of an N(0, I) sample divided by chi^2_nu / nu with
#     nu = N (T - 1 - q); the test is exact (cf. Propositions 7 and S.3).
#   * naive post-Kmeans Wald
#   * split-sample test
#   * Akgun-Okui selective PCR joint homogeneity test
#   * oracle
#
# ==============================================================================

if (!requireNamespace("here", quietly = TRUE)) install.packages("here", repos = "https://cloud.r-project.org")
source(here::here("R", "00_config.R"))
source(sw_path("R", "packages.R"))
source(sw_path("R", "core_utils.R"))
source(sw_path("R", "progress_utils.R"))
source(sw_path("R", "parallel_utils.R"))
source(sw_path("R", "asymptotic_tests.R"))
source(sw_path("R", "application_supwald_helpers.R"))
source(sw_path("R", "selective_akgun_okui.R"))
source(sw_path("R", "comparator_simulation_helpers.R"))
source(sw_path("R", "edgeworth.R"))
ensure_cran_packages(c("openxlsx", "ggplot2", "dplyr", "tidyr"))

RUN_AKGUN_OKUI_SELECTIVE <- TRUE
message("Preflight: Akgun-Okui PCR...")
ao_preflight <- tryCatch({ load_selective_pcr_module(); TRUE }, error = function(e) {
  warning("Akgun-Okui preflight failed: ", conditionMessage(e)); FALSE
})
if (!ao_preflight) {
  warning("Akgun-Okui PCR code not found; the SCI-PCR column will be NA.")
  RUN_AKGUN_OKUI_SELECTIVE <- FALSE
}

sw_prepare_parallel(); sw_parallel_status()
OUTPUT_DIR <- SIM_RESULTS_DIR
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

N <- as.integer(Sys.getenv("SUPWALD_REG_COMP_N", unset = "64"))
Tobs <- as.integer(Sys.getenv("SUPWALD_REG_COMP_T", unset = "256"))
D_GRID <- c(0, 2, 3, 4)
COMP_REPS <- as.integer(Sys.getenv(
  "SUPWALD_REG_COMP_REPS",
  unset = if (MODE == "quick") "25" else as.character(COMPARATOR_REPS)
))
COMP_KMEANS_NSTART <- as.integer(Sys.getenv(
  "SUPWALD_REG_COMP_NSTART",
  unset = as.character(COMPARISON_KMEANS_NSTART)
))
COMP_MC_DRAWS <- COMPARISON_MC_DRAWS
G <- 2L
Q <- 2L
BETA1 <- c(0.5, -0.5)
DIRECTION <- c(1, 0)
reference <- as_common_g2_reference()
invisible(ew_b(Q, G))

if (N %% 8L != 0L) stop("SUPWALD_REG_COMP_N must be divisible by 8.")
if (Tobs < 16L) stop("SUPWALD_REG_COMP_T is too small.")
if (COMP_REPS < 1L) stop("SUPWALD_REG_COMP_REPS must be positive.")

run_one <- function(d, rep) {
  delta <- d * N^(-1 / 4) * Tobs^(-1 / 2)
  beta2 <- BETA1 + delta * DIRECTION
  seed_data <- SEED_DATA + 81000000L + 10000L * round(10 * d) + rep
  dgp <- comp_make_static_balanced_design(
    N = N, Tobs = Tobs,
    beta1 = BETA1, beta2 = beta2,
    sigma = 1, seed = seed_data
  )

  wt <- comp_static_within_block(dgp, seq_len(Tobs))
  est <- app_unit_regression_estimates(wt$Y, wt$X)
  cov_diff <- comp_max_block_cov_difference(est$covariance_base_blocks)
  # app_unit_regression_estimates() does not deduct the one within-transformation
  # degree of freedom. Use the correct T - 1 - q residual degrees of freedom here.
  sigma2_within <- sum(est$residuals^2) / (N * (Tobs - 1L - Q))
  common_cov <- sigma2_within * est$covariance_base_blocks[[1L]]

  as_test <- as_common_g2_test(
    est$beta, common_cov = common_cov, reference = reference,
    nstart = COMP_KMEANS_NSTART, seed = SEED_SUP + rep
  )
  naive_p <- if (is.finite(as_test$W)) {
    stats::pchisq(as_test$W, df = Q * (G - 1L), lower.tail = FALSE)
  } else NA_real_
  mc_ref <- as_mc_reference_kmeans(
    n = N, q = Q, G = G, B = COMP_MC_DRAWS, nstart = COMP_KMEANS_NSTART,
    kmeans_seed = SEED_SUP + rep,
    draw_seed = SEED_NULL + 83000000L + 2000000L * round(d) + 1000L * rep,
    nu = N * (Tobs - 1L - Q)
  )
  mc_p <- mc_pvalue(as_test$W, mc_ref)

  Rn <- floor(Tobs / 2L)
  beta_R <- comp_static_unit_betas(dgp, seq_len(Rn))
  beta_P <- comp_static_unit_betas(dgp, (Rn + 1L):Tobs)
  split <- app_parameter_split_test(
    beta_R = beta_R,
    beta_P = beta_P,
    G = G,
    nstart = COMP_KMEANS_NSTART,
    seed = SEED_SPLIT + rep,
    iter_max = ITER_MAX,
    min_share = MIN_CLUSTER_SHARE
  )

  ao <- if (!isTRUE(RUN_AKGUN_OKUI_SELECTIVE)) list(p_value = NA_real_, valid = FALSE, error = "SCI-PCR code unavailable", cluster = NULL) else tryCatch(
    run_akgun_okui_joint_homogeneity(
      Y = wt$Y,
      X = wt$X,
      G = G,
      coefficient_indices = 1:2,
      nstart = SELECTIVE_PCR_NSTART,
      max_iter = ITER_MAX,
      variance_method = "independent",
      residual_source = SELECTIVE_PCR_RESIDUAL_SOURCE,
      seed = SEED_SELECTIVE_PCR + 10000L * round(10 * d) + rep
    ),
    error = function(e) list(
      p_value = NA_real_, valid = FALSE,
      error = conditionMessage(e), cluster = NULL
    )
  )

  oracle <- comp_oracle_common_cov_test(est$beta, dgp$group, common_cov)

  data.frame(
    N = N,
    T = Tobs,
    q = Q,
    G = G,
    d = d,
    delta = delta,
    replication = rep,
    p_as_p = if (is.finite(as_test$statistic)) ew_pvalue_draws(as_test$statistic, N, Q, G, reference$draws) else NA_real_,
    p_as_p_first = as_test$p_value,
    p_mc = mc_p,
    p_naive = naive_p,
    p_split = split$p_value,
    p_akgun_okui = ao$p_value,
    p_oracle = oracle$p_value,
    acc_as = if (!is.null(as_test$cluster)) best_binary_accuracy(as_test$cluster, dgp$group) else NA_real_,
    acc_split = if (!is.null(split$cluster)) best_binary_accuracy(split$cluster, dgp$group) else NA_real_,
    acc_akgun_okui = if (!is.null(ao$cluster)) best_binary_accuracy(ao$cluster, dgp$group) else NA_real_,
    ao_valid = isTRUE(ao$valid) && is.finite(ao$p_value),
    ao_error = if (!is.null(ao$error)) as.character(ao$error)[1L] else NA_character_,
    sigma2_hat = sigma2_within,
    max_common_cov_block_difference = cov_diff,
    stringsAsFactors = FALSE
  )
}

cells <- as.list(D_GRID)
checkpoint_dir <- sw_checkpoint_dir(
  "regression_static_comparators",
  settings = list(v = "edgeworth", N = N, T = Tobs, d = D_GRID, reps = COMP_REPS,
                  nstart = COMP_KMEANS_NSTART, pcr_nstart = SELECTIVE_PCR_NSTART,
                  mc_draws = COMP_MC_DRAWS, ao = RUN_AKGUN_OKUI_SELECTIVE,
                  variance_method = "independent")
)
cell_results <- sw_parallel_lapply(
  cells,
  function(d) do.call(rbind, lapply(seq_len(COMP_REPS), function(rep) run_one(d, rep))),
  label = paste0("Static regression comparators (", MODE, ")"),
  checkpoint_dir = checkpoint_dir
)
raw <- do.call(rbind, cell_results)

pmap <- c(
  "AS-P" = "p_as_p",
  "AS-P (first order)" = "p_as_p_first",
  "MC" = "p_mc",
  "Naive" = "p_naive",
  "Split" = "p_split",
  "SCI-PCR" = "p_akgun_okui",
  "Oracle" = "p_oracle"
)
summary <- summarize_pvalues(raw, pmap, c("N", "T", "q", "G", "d", "delta"))
save_results_bundle(raw, summary, "regression_static_grouped")

validity <- stats::aggregate(ao_valid ~ d, data = raw, FUN = function(x) mean(x, na.rm = TRUE), na.action = stats::na.pass)
names(validity)[2L] <- "akgun_okui_valid_rate"
utils::write.csv(validity, file.path(OUTPUT_DIR, "regression_static_grouped_validity.csv"), row.names = FALSE)

acc <- stats::aggregate(
  cbind(acc_as, acc_split, acc_akgun_okui) ~ d,
  data = raw,
  FUN = function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_,
  na.action = stats::na.pass
)
utils::write.csv(acc, file.path(OUTPUT_DIR, "regression_static_grouped_clustering.csv"), row.names = FALSE)

cov_diag <- stats::aggregate(
  cbind(sigma2_hat, max_common_cov_block_difference) ~ d,
  data = raw,
  FUN = function(x) c(mean = mean(x, na.rm = TRUE), max = max(x, na.rm = TRUE)),
  na.action = stats::na.pass
)
utils::write.csv(cov_diag, file.path(OUTPUT_DIR, "regression_static_grouped_covariance_diagnostics.csv"), row.names = FALSE)

print(plot_power(
  summary,
  signal = "d",
  title = "Static latent-group regression: focused comparator experiment",
  filename = "regression_static_grouped_power.pdf"
))

message("04_regression_static_grouped.R completed.")
