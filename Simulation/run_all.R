# ==============================================================================
# Run the revised paper simulations.
#
# The regression extension is the static latent-group model in
# 04_regression_static_grouped.R. The focused location comparison (07) runs by
# default; set SUPWALD_RUN_COMPARATORS=false to skip it. Comparators whose
# source code is unavailable are reported as NA rather than stopping the run.
#
# Modes (environment variable SUPWALD_MODE):
#   pilot  reduced replications and reference draws, to check the design;
#   paper  the full run reported in the paper (default);
#   quick  a few replications, for testing the code only.
# The Edgeworth constants (Critical Values/edgeworth_constants.R) are computed
# first if Critical Values/Results/edgeworth_constants.csv does not exist or was
# computed in another mode; the asymptotic tests of every script use them.
# ==============================================================================

RUN_MODE <- Sys.getenv("SUPWALD_MODE", unset = "paper")
if (!RUN_MODE %in% c("paper", "pilot", "quick")) stop("SUPWALD_MODE must be 'paper', 'pilot' or 'quick'.")
Sys.setenv(SUPWALD_MODE = RUN_MODE)

if (!requireNamespace("here", quietly = TRUE)) install.packages("here", repos = "https://cloud.r-project.org")
PROJECT_ROOT <- normalizePath(here::here(), winslash = "/", mustWork = FALSE)
Sys.setenv(SUPWALD_PROJECT_ROOT = PROJECT_ROOT)

run_env <- new.env(parent = globalenv())
sys.source(file.path(PROJECT_ROOT, "R", "00_config.R"), envir = run_env)
sys.source(file.path(PROJECT_ROOT, "R", "packages.R"), envir = run_env)
sys.source(file.path(PROJECT_ROOT, "R", "progress_utils.R"), envir = run_env)
sys.source(file.path(PROJECT_ROOT, "R", "parallel_utils.R"), envir = run_env)

message("Revised simulation settings:")
message("  mode                         = ", run_env$MODE)
message("  main size reps               = ", run_env$AS_MAIN_REPS)
message("  main power reps              = ", run_env$AS_POWER_REPS)
message("  robustness reps              = ", run_env$AS_ROBUST_REPS)
message("  rate reps                    = ", run_env$AS_RATE_REPS)
message("  general-G reps               = ", run_env$AS_GENERAL_G_REPS)
message("  AS GP draws                  = ", run_env$AS_GP_DRAWS)
message("  AS angle grid                = ", run_env$AS_ANGLE_GRID)
message("  AS Kmeans starts             = ", run_env$AS_KMEANS_NSTART)
message("  targeted MC enabled          = ", run_env$RUN_TARGETED_MC)
if (run_env$RUN_TARGETED_MC) {
  message("  targeted MC outer reps       = ", run_env$TARGET_MC_OUTER_REPS)
  message("  targeted MC null draws       = ", run_env$TARGET_MC_NULL_DRAWS)
  if (exists("TARGET_MC_CALIBRATION_BATCHES", envir = run_env)) {
  }
  message("  targeted MC Kmeans starts    = ", run_env$TARGET_MC_NSTART)
  message("  heterogeneous MC panel       = ", run_env$RUN_TARGETED_MC_HETERO)
}
message("  location selective comparators = ", run_env$RUN_COMPARATOR_EXPERIMENT)

scripts <- c(
  "00_dgp_sanity_check.R",
  "01_location_baseline.R",
  "03_location_number_groups.R",
  "04_regression_static_grouped.R",
  "09_location_rate_condition.R",
  "13_location_eb_ar1.R",
  "12_location_q2_G3_pivotal.R"
)
# 02_location_robustness.R (known covariance arrays, pooled sample covariance)
# and 11_location_estimated_covariance.R (EWC) are superseded by
# 13_location_eb_ar1.R and no longer run.
if (isTRUE(run_env$RUN_TARGETED_MC)) scripts <- c(scripts, "08_location_mc_finite_sample.R")
if (isTRUE(run_env$RUN_SMALL_B_MC)) scripts <- c(scripts, "10_location_mc_small_B.R")
if (isTRUE(run_env$RUN_COMPARATOR_EXPERIMENT)) scripts <- c(scripts, "07_location_comparators.R")

ew_file <- file.path(PROJECT_ROOT, "Critical Values", "Results", "edgeworth_constants.csv")
ew_mode <- if (file.exists(ew_file)) utils::read.csv(ew_file, stringsAsFactors = FALSE)$mode[1L] else NA_character_
if (!isTRUE(ew_mode == RUN_MODE)) {   # missing, or computed in another mode
  message("\n============================================================")
  message("Computing the Edgeworth constants (Critical Values/edgeworth_constants.R)")
  message("============================================================")
  sys.source(file.path(PROJECT_ROOT, "Critical Values", "edgeworth_constants.R"), envir = new.env(parent = globalenv()))
}

for (s in scripts) {
  message("\n============================================================")
  message("Running Simulation/", s)
  message("============================================================")
  sim_env <- new.env(parent = globalenv())
  sys.source(file.path(PROJECT_ROOT, "Simulation", s), envir = sim_env)
}

try(run_env$sw_shutdown_parallel(), silent = TRUE)
message("All revised paper simulations completed.")
