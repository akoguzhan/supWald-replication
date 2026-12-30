# ==============================================================================
# Rate-condition experiment for the pivotal asymptotic test.
#
# The covariance is known and common, so this experiment isolates the unit-level
# Gaussian approximation. The Gaussian benchmark is generated once for each n;
# because X_i = sqrt(T) Ybar_i is exactly Gaussian under Gaussian innovations,
# its null law does not depend on T. The non-Gaussian design uses standardized
# Bernoulli(0.10) innovations, which are bounded but strongly asymmetric. This
# gives a clean, theoretically admissible setting in which the effect of T is
# visible without heavy tails.
#
# For the Bernoulli design we compare:
#   bad      : T ~ sqrt(n), hence n/T diverges;
#   boundary : T = n, hence n/T = 1;
#   good     : T = n^2, hence n/T = 1/n -> 0.
#
# Binomial aggregation is used directly, so even T = n^2 is inexpensive.
# The Monte Carlo test is deliberately not run here.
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

N_GRID <- c(40L, 80L, 160L)
OMEGA0 <- matrix(c(1, 0.5, 0.5, 1), 2L, 2L)
REF <- as_common_g2_reference()
invisible(ew_b(2L, 2L))

make_rate_paths <- function(N) {
  data.frame(
    error = "bernoulli",
    path = c("bad_T_sqrt_n", "boundary_T_n", "good_T_n2"),
    Tobs = c(max(8L, as.integer(round(sqrt(N)))), N, as.integer(N^2)),
    stringsAsFactors = FALSE
  )
}

DESIGNS <- do.call(rbind, lapply(N_GRID, function(N) {
  z <- make_rate_paths(N)
  z$N <- N
  z$n_over_T <- z$N / z$Tobs
  rbind(
    data.frame(error = "gaussian", path = "gaussian_reference", Tobs = 1L, N = N, n_over_T = 0, stringsAsFactors = FALSE),
    z[, c("error", "path", "Tobs", "N", "n_over_T")]
  )
}))
DESIGNS <- DESIGNS[, c("error", "N", "Tobs", "path", "n_over_T")]
utils::write.csv(DESIGNS, file.path(OUTPUT_DIR, "location_rate_design.csv"), row.names = FALSE)

cell_results <- sw_parallel_lapply(
  as.list(seq_len(nrow(DESIGNS))),
  function(ii) {
    dd <- DESIGNS[ii, ]
    N <- dd$N
    Tobs <- dd$Tobs
    do.call(rbind, lapply(seq_len(AS_RATE_REPS), function(rep) {
      X <- sim_location_scaled_means(
        n = N,
        Tobs = Tobs,
        Omega = OMEGA0,
        error = dd$error,
        seed = SEED_DATA + 60000000L + 100000L * N + 1000L * ii + rep
      )
      tst <- as_common_g2_test(X, OMEGA0, reference = REF)
      data.frame(
        error = dd$error,
        N = N,
        T = if (dd$error == "gaussian") Inf else Tobs,
        path = dd$path,
        n_over_T = dd$n_over_T,
        replication = rep,
        p_as_p = if (is.finite(tst$statistic)) ew_pvalue_draws(tst$statistic, N, 2L, 2L, REF$draws) else NA_real_,
        p_as_p_first = tst$p_value,
        statistic = tst$statistic,
        stringsAsFactors = FALSE
      )
    }))
  },
  label = paste0("Rate condition experiment (", MODE, ")")
)

raw <- do.call(rbind, cell_results)
summary <- summarize_pvalues(raw, c("AS-P" = "p_as_p", "AS-P (first order)" = "p_as_p_first"), c("error", "N", "T", "path", "n_over_T"))
save_results_bundle(raw, summary, "location_rate_condition")

# A second compact file reports the quantity that is most informative for the
# theorem: excess rejection relative to the Gaussian finite-n benchmark at the
# same n. The Gaussian row absorbs first-order finite-n AS approximation error.
gauss <- summary[summary$error == "gaussian", c("N", "rejection_rate")]
names(gauss)[2L] <- "gaussian_rejection_rate"
compare <- merge(summary[summary$error == "bernoulli", ], gauss, by = "N", all.x = TRUE, sort = FALSE)
compare$excess_rejection_vs_gaussian <- compare$rejection_rate - compare$gaussian_rejection_rate
compare <- compare[order(compare$N, match(compare$path, c("bad_T_sqrt_n", "boundary_T_n", "good_T_n2"))), ]
utils::write.csv(compare, file.path(OUTPUT_DIR, "location_rate_condition_comparison.csv"), row.names = FALSE)

message("09_location_rate_condition.R completed. The rate experiment uses one Gaussian benchmark per N and bounded asymmetric Bernoulli innovations on the three T paths.")
