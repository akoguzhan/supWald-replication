# ==============================================================================
# General fixed-G experiment for the pivotal asymptotic test.
#
# We use q = 1, where the optimal Gaussian G-point quantizer is unique for every
# fixed G and the pivotal limit is normal. This directly demonstrates that the
# asymptotic theory is not restricted to G = 2, without relying on the numerical
# q = 2, G = 3 quantizer characterization.
#
# The panel has T = 100 periods with i.i.d. N(0, 1) errors. The reported test
# estimates the variance by the pooled EWC estimator (R/feasible_covariance.R);
# the test with the known variance is a benchmark.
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

N_GRID <- c(30L, 60L, 120L, 240L)
T_NOMINAL <- 100L   # periods; the variance is estimated by the pooled EWC estimator
G_GRID <- 2:5

refs <- setNames(lapply(G_GRID, as_scalar_reference), as.character(G_GRID))
quantizer_table <- do.call(rbind, lapply(G_GRID, function(G) {
  rr <- refs[[as.character(G)]]
  data.frame(
    G = G,
    kappa = rr$kappa,
    limit_sd = rr$sd,
    critical_95 = rr$critical_95,
    centers = paste(format(rr$centers, digits = 10), collapse = ";"),
    stringsAsFactors = FALSE
  )
}))
utils::write.csv(quantizer_table, file.path(OUTPUT_DIR, "location_general_G_quantizers.csv"), row.names = FALSE)

cells <- expand.grid(N = N_GRID, G = G_GRID, KEEP.OUT.ATTRS = FALSE)
cell_results <- sw_parallel_lapply(
  as.list(seq_len(nrow(cells))),
  function(ii) {
    N <- cells$N[ii]
    G <- cells$G[ii]
    ref <- refs[[as.character(G)]]
    do.call(rbind, lapply(seq_len(AS_GENERAL_G_REPS), function(rep) {
      set.seed(SEED_DATA + 30000000L + 100000L * N + 1000L * G + rep)
      A <- array(stats::rnorm(N * T_NOMINAL), dim = c(N, 1L, T_NOMINAL))
      X <- sqrt(T_NOMINAL) * apply(A, 1L, mean)
      K <- fc_sun_K(fc_cross_section_average(A), T_NOMINAL, Kmin = 5L)
      s2 <- mean(vapply(fc_ewc_blocks(A, K), function(V) V[1L, 1L], numeric(1L)))
      tst <- as_scalar_test(X, G = G, common_variance = s2, reference = ref)
      tst_known <- as_scalar_test(X, G = G, common_variance = 1, reference = ref)
      data.frame(
        N = N,
        G = G,
        replication = rep,
        kappa = ref$kappa,
        limit_sd = ref$sd,
        p_as_p = tst$p_value,
        p_as_p_known = tst_known$p_value,
        K_ewc = K,
        statistic = tst$statistic,
        stringsAsFactors = FALSE
      )
    }))
  },
  label = paste0("General-G pivotal AS experiment (", MODE, ")")
)
raw <- do.call(rbind, cell_results)
summary <- summarize_pvalues(raw, c("AS-P" = "p_as_p", "AS-P (known variance)" = "p_as_p_known"),
                             c("N", "G", "kappa", "limit_sd"))
save_results_bundle(raw, summary, "location_general_G")

message("03_location_number_groups.R completed. The experiment covers G = 2,...,5 with q = 1.")
