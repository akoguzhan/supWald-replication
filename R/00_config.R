# ==============================================================================
# Global configuration
# ==============================================================================

options(stringsAsFactors = FALSE)

# Project paths. Inside an RStudio project here::here() resolves the project
# root from the .Rproj file regardless of the current working directory. The
# root is exported as SUPWALD_PROJECT_ROOT so that parallel workers, which do
# not inherit the RStudio project context, resolve the same paths.
if (!requireNamespace("here", quietly = TRUE)) {
  install.packages("here", repos = "https://cloud.r-project.org")
}
PROJECT_ROOT <- Sys.getenv("SUPWALD_PROJECT_ROOT", unset = "")
if (!nzchar(PROJECT_ROOT)) {
  PROJECT_ROOT <- tryCatch(here::here(), error = function(e) getwd())
}
PROJECT_ROOT <- normalizePath(PROJECT_ROOT, winslash = "/", mustWork = FALSE)
Sys.setenv(SUPWALD_PROJECT_ROOT = PROJECT_ROOT)

# sw_path() builds paths inside this project. The selective-inference
# comparators are installed packages, configured at the end of this file.
sw_path <- function(...) file.path(PROJECT_ROOT, ...)

DATA_DIR <- sw_path("Data")
SIM_RESULTS_DIR <- sw_path("Simulation", "Results")
APP_RESULTS_DIR <- sw_path("Application", "Results")
for (d in c(DATA_DIR, SIM_RESULTS_DIR, APP_RESULTS_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# "quick" is a smoke test. "pilot" is a short run (about a tenth of the paper
# replications, B = 99) to check the procedures before the full run. "paper"
# is the intended final configuration.
MODE <- Sys.getenv("SUPWALD_MODE", unset = "paper")
if (!MODE %in% c("paper", "pilot", "quick")) stop("SUPWALD_MODE must be 'paper', 'pilot' or 'quick'.")
# Value of a setting by mode.
sw_by_mode <- function(paper, pilot, quick) switch(MODE, paper = paper, pilot = pilot, quick = quick)

# Multistart count for the sup-Wald and split-sample Kmeans searches.
KMEANS_NSTART <- as.integer(Sys.getenv("SUPWALD_KMEANS_NSTART", unset = "100"))
if (!is.finite(KMEANS_NSTART) || KMEANS_NSTART < 1L) stop("SUPWALD_KMEANS_NSTART must be positive.")
NSTARTS_SUP <- KMEANS_NSTART
NSTARTS_SPLIT <- KMEANS_NSTART

# The comparators use their own package defaults rather than the sup-Wald
# multistart count: PanelKmeansInference uses Ninit = 10 Forgy starts
# with iter.max = 100, and the Akgun-Okui PCR search uses the perform_pcr_test
# default of nstart = 10.
APUY_NINIT <- as.integer(Sys.getenv("SUPWALD_APUY_NINIT", unset = "10"))
APUY_ITER_MAX <- as.integer(Sys.getenv("SUPWALD_APUY_ITER_MAX", unset = "100"))
SELECTIVE_PCR_NSTART <- as.integer(Sys.getenv("SUPWALD_PCR_NSTART", unset = "10"))
APUY_NINIT_APPLICATION <- APUY_NINIT
SELECTIVE_PCR_NSTART_APPLICATION <- SELECTIVE_PCR_NSTART

if (MODE == "quick") {
  MC_REPS <- 50L
  NULL_DRAWS_SPHERICAL <- 999L
  NULL_DRAWS_GAUSSIAN <- 199L
  APPLICATION_NULL_DRAWS <- 999L
} else if (MODE %in% c("paper", "pilot")) {
  MC_REPS <- 1000L
  # Both sup-Wald reference laws are calibrated from known population
  # variance/covariance matrices and cached once per simulation model/design,
  # so they are not nested inside the Monte Carlo replications.
  NULL_DRAWS_SPHERICAL <- 9999L
  NULL_DRAWS_GAUSSIAN <- 9999L
  # Empirical applications report p-values, so use a finer rank grid.
  APPLICATION_NULL_DRAWS <- as.integer(Sys.getenv(
    "SUPWALD_APP_NULL_DRAWS", unset = if (MODE == "pilot") "999" else "9999"
  ))
}

# Environment overrides for long runs without editing any script.
MC_REPS <- as.integer(Sys.getenv("SUPWALD_MC_REPS", unset = as.character(MC_REPS)))
NULL_DRAWS_SPHERICAL <- as.integer(Sys.getenv(
  "SUPWALD_SPHERICAL_NULL_DRAWS", unset = as.character(NULL_DRAWS_SPHERICAL)
))
NULL_DRAWS_GAUSSIAN <- as.integer(Sys.getenv(
  "SUPWALD_ROBUST_NULL_DRAWS", unset = as.character(NULL_DRAWS_GAUSSIAN)
))
APPLICATION_NULL_DRAWS <- as.integer(Sys.getenv(
  "SUPWALD_APP_NULL_DRAWS", unset = as.character(APPLICATION_NULL_DRAWS)
))

if (!is.finite(MC_REPS) || MC_REPS < 1L) stop("SUPWALD_MC_REPS must be positive.")
if (!is.finite(NULL_DRAWS_SPHERICAL) || NULL_DRAWS_SPHERICAL < 19L) {
  stop("SUPWALD_SPHERICAL_NULL_DRAWS must be at least 19.")
}
if (!is.finite(NULL_DRAWS_GAUSSIAN) || NULL_DRAWS_GAUSSIAN < 19L) {
  stop("SUPWALD_ROBUST_NULL_DRAWS must be at least 19.")
}
if (!is.finite(APPLICATION_NULL_DRAWS) || APPLICATION_NULL_DRAWS < 99L) {
  stop("SUPWALD_APP_NULL_DRAWS must be at least 99.")
}
if (!is.finite(APUY_NINIT) || APUY_NINIT < 1L) stop("SUPWALD_APUY_NINIT must be positive.")
if (!is.finite(SELECTIVE_PCR_NSTART) || SELECTIVE_PCR_NSTART < 1L) {
  stop("SUPWALD_PCR_NSTART must be positive.")
}

ALPHA <- 0.05

# ==============================================================================
# Revised paper simulation settings
#
# The broad simulation experiments use the asymptotic test only. The expensive
# Monte Carlo calibration is isolated in Simulation/08_location_mc_finite_sample.R.
# To keep the experiment inexpensive without conditioning the entire size estimate
# on one random reference sample, several reusable Gaussian calibration batches are
# generated per design cell and outer replications are distributed across them.
# ==============================================================================
if (MODE == "quick") {
  AS_MAIN_REPS <- 100L
  AS_POWER_REPS <- 100L
  AS_ROBUST_REPS <- 100L
  AS_RATE_REPS <- 250L
  AS_GENERAL_G_REPS <- 100L
  AS_REGRESSION_REPS <- 100L
  COMPARATOR_REPS <- 50L
  AS_GP_DRAWS <- 10000L
  AS_ANGLE_GRID <- 121L
  AS_KMEANS_NSTART <- 10L
  TARGET_MC_OUTER_REPS <- 200L
  TARGET_MC_NULL_DRAWS <- 199L
  TARGET_MC_CALIBRATION_BATCHES <- 5L
  TARGET_MC_NSTART <- 10L
} else if (MODE == "pilot") {
  AS_MAIN_REPS <- 300L
  AS_POWER_REPS <- 100L
  AS_ROBUST_REPS <- 200L
  AS_RATE_REPS <- 300L
  AS_GENERAL_G_REPS <- 300L
  AS_REGRESSION_REPS <- 200L
  COMPARATOR_REPS <- 200L
  AS_GP_DRAWS <- 100000L
  AS_ANGLE_GRID <- 361L
  AS_KMEANS_NSTART <- 50L
  TARGET_MC_OUTER_REPS <- 300L
  TARGET_MC_NULL_DRAWS <- 199L
  TARGET_MC_CALIBRATION_BATCHES <- 1L
  TARGET_MC_NSTART <- 10L
} else {
  AS_MAIN_REPS <- 1000L
  AS_POWER_REPS <- 1000L
  AS_ROBUST_REPS <- 1000L
  AS_RATE_REPS <- 1500L
  AS_GENERAL_G_REPS <- 1000L
  AS_REGRESSION_REPS <- 1000L
  COMPARATOR_REPS <- 1000L
  AS_GP_DRAWS <- 100000L
  AS_ANGLE_GRID <- 361L
  AS_KMEANS_NSTART <- 50L
  TARGET_MC_OUTER_REPS <- 1000L
  TARGET_MC_NULL_DRAWS <- 999L
  TARGET_MC_CALIBRATION_BATCHES <- 1L  # unused: every replication draws its own reference sample
  TARGET_MC_NSTART <- 10L
}

# Focused comparison experiments (07 and 04). The paper states that every
# procedure exposing these parameters uses ten starts and at most 100 Lloyd
# iterations, and that the MC test uses B = 199 fresh Gaussian draws per
# replication.
COMPARISON_KMEANS_NSTART <- as.integer(Sys.getenv("SUPWALD_COMPARISON_NSTART", unset = "10"))
COMPARISON_MC_DRAWS <- as.integer(Sys.getenv("SUPWALD_COMPARISON_MC_DRAWS", unset = sw_by_mode("199", "99", "99")))

# Small-B Monte Carlo validity experiment (Simulation/10_location_mc_small_B.R).
SMALL_B_REPS <- as.integer(Sys.getenv("SUPWALD_SMALL_B_REPS", unset = sw_by_mode("5000", "1000", "200")))
SMALL_B_POWER_REPS <- as.integer(Sys.getenv("SUPWALD_SMALL_B_POWER_REPS", unset = sw_by_mode("2000", "500", "200")))
SMALL_B_GRID <- c(19L, 29L, 39L, 99L)
SEED_SMALL_B <- 616161L

AS_MAIN_REPS <- as.integer(Sys.getenv("SUPWALD_AS_MAIN_REPS", unset = as.character(AS_MAIN_REPS)))
AS_POWER_REPS <- as.integer(Sys.getenv("SUPWALD_AS_POWER_REPS", unset = as.character(AS_POWER_REPS)))
AS_ROBUST_REPS <- as.integer(Sys.getenv("SUPWALD_AS_ROBUST_REPS", unset = as.character(AS_ROBUST_REPS)))
AS_RATE_REPS <- as.integer(Sys.getenv("SUPWALD_AS_RATE_REPS", unset = as.character(AS_RATE_REPS)))
AS_GENERAL_G_REPS <- as.integer(Sys.getenv("SUPWALD_AS_GENERAL_G_REPS", unset = as.character(AS_GENERAL_G_REPS)))
AS_REGRESSION_REPS <- as.integer(Sys.getenv("SUPWALD_AS_REGRESSION_REPS", unset = as.character(AS_REGRESSION_REPS)))
COMPARATOR_REPS <- as.integer(Sys.getenv("SUPWALD_COMPARATOR_REPS", unset = as.character(COMPARATOR_REPS)))
AS_GP_DRAWS <- as.integer(Sys.getenv("SUPWALD_AS_GP_DRAWS", unset = as.character(AS_GP_DRAWS)))
AS_ANGLE_GRID <- as.integer(Sys.getenv("SUPWALD_AS_ANGLE_GRID", unset = as.character(AS_ANGLE_GRID)))
AS_KMEANS_NSTART <- as.integer(Sys.getenv("SUPWALD_AS_KMEANS_NSTART", unset = as.character(AS_KMEANS_NSTART)))
TARGET_MC_OUTER_REPS <- as.integer(Sys.getenv("SUPWALD_TARGET_MC_REPS", unset = as.character(TARGET_MC_OUTER_REPS)))
TARGET_MC_NULL_DRAWS <- as.integer(Sys.getenv("SUPWALD_TARGET_MC_DRAWS", unset = as.character(TARGET_MC_NULL_DRAWS)))
TARGET_MC_CALIBRATION_BATCHES <- as.integer(Sys.getenv("SUPWALD_TARGET_MC_BATCHES", unset = as.character(TARGET_MC_CALIBRATION_BATCHES)))
TARGET_MC_NSTART <- as.integer(Sys.getenv("SUPWALD_TARGET_MC_NSTART", unset = as.character(TARGET_MC_NSTART)))

if (AS_GP_DRAWS < 1000L) stop("SUPWALD_AS_GP_DRAWS must be at least 1000.")
if (AS_ANGLE_GRID < 31L) stop("SUPWALD_AS_ANGLE_GRID must be at least 31.")
if (TARGET_MC_NULL_DRAWS < 99L) stop("SUPWALD_TARGET_MC_DRAWS must be at least 99.")
if (TARGET_MC_CALIBRATION_BATCHES < 1L) stop("SUPWALD_TARGET_MC_BATCHES must be positive.")

RUN_SMALL_B_MC <- !tolower(Sys.getenv("SUPWALD_RUN_SMALL_B", unset = "true")) %in% c("false", "0", "no", "off")
RUN_TARGETED_MC <- !tolower(Sys.getenv("SUPWALD_RUN_TARGETED_MC", unset = "true")) %in% c("false", "0", "no", "off")
RUN_TARGETED_MC_HETERO <- tolower(Sys.getenv("SUPWALD_RUN_TARGETED_MC_HETERO", unset = "false")) %in% c("true", "1", "yes", "on")
RUN_COMPARATOR_EXPERIMENT <- !tolower(Sys.getenv("SUPWALD_RUN_COMPARATORS", unset = "true")) %in% c("false", "0", "no", "off")

SEED_AS_GP <- 424242L
SEED_TARGET_MC <- 515151L
# The supremum ranges over partitions into G nonempty clusters, so a zero
# minimum share enforces nonemptiness only. Procedures needing at least two
# units in a group impose that locally rather than changing the partition set.
MIN_CLUSTER_SHARE <- 0
ITER_MAX <- 100L
RIDGE <- 1e-10

# Parallelization. Windows-compatible multisession workers. The default leaves
# one physical core free and caps the automatic choice at 8. Override with
# SUPWALD_WORKERS, or disable entirely with SUPWALD_PARALLEL=false.
PARALLEL_ENABLED <- !tolower(Sys.getenv("SUPWALD_PARALLEL", unset = "true")) %in%
  c("false", "0", "no", "off")
.physical_cores <- suppressWarnings(parallel::detectCores(logical = FALSE))
if (!is.finite(.physical_cores)) .physical_cores <- suppressWarnings(parallel::detectCores())
if (!is.finite(.physical_cores)) .physical_cores <- 2L
PARALLEL_WORKERS <- as.integer(Sys.getenv(
  "SUPWALD_WORKERS",
  unset = as.character(max(1L, min(8L, .physical_cores - 1L)))
))
if (!is.finite(PARALLEL_WORKERS) || PARALLEL_WORKERS < 1L) PARALLEL_WORKERS <- 1L

# Legacy switch for the old exact grouped-regression experiment (06), which is
# not part of the paper run.
RUN_HEAVY_EXACT_GROUPED <- tolower(Sys.getenv(
  "SUPWALD_RUN_HEAVY_EXACT_GROUPED", unset = "false"
)) %in% c("true", "1", "yes", "on")

# Reproducibility
SEED_DATA <- 12345L
SEED_SUP <- 314159L
SEED_SPLIT <- 271828L
SEED_NULL <- 98765L
SEED_YUN_HE <- 161803L
SEED_SELECTIVE_PCR <- 141421L

# Long-run variance defaults
LRV_KERNEL <- "bartlett"
LRV_BANDWIDTH_RULE <- function(Tobs) max(1L, floor(4 * (Tobs / 100)^(2 / 9)))
PD_EIGEN_FLOOR <- 1e-8

# ==============================================================================
# Selective-inference comparators
#
# SCI-PK and SCI-PCR come from the authors' R packages, installed from GitHub at
# fixed tags by R/install_dependencies.R. The wrappers check that the installed
# version and commit are the ones below, so that later changes to the packages
# cannot change the results of this replication.
# ==============================================================================

APUY_VERSION <- "0.2.4"
APUY_SHA <- "b8d4c62f50f5a30b578b5bfa18b651ffe9e8e32e"   # PanelKmeansInference@v0.2.4
AO_VERSION <- "0.3.0"
AO_SHA <- "6f55ef4fd2e8db7bd195bea708ded0f1c9ca976d"     # ClusterwiseInference@v0.3.0

sw_check_pinned_package <- function(pkg, version, sha) {
  d <- utils::packageDescription(pkg)
  if (!identical(as.character(d$Version), version)) {
    stop(pkg, " ", d$Version, " is installed; this replication requires version ", version,
         ". Run Rscript R/install_dependencies.R.")
  }
  if (!is.null(d$RemoteSha) && !identical(substr(d$RemoteSha, 1L, 40L), sha)) {
    stop(pkg, " is installed from commit ", d$RemoteSha, "; this replication requires ", sha,
         ". Run Rscript R/install_dependencies.R.")
  }
  invisible(TRUE)
}

# APUY: PanelKmeansInference. The homogeneity comparator is
# panel_homogeneity_test(), which performs the pairwise selective tests and
# combines them into a p-value for the joint homogeneity null.
RUN_APUY_SELECTIVE <- TRUE
# Long-run variance estimator and p-value combination used by
# panel_homogeneity_test(). "Genmean_neq" is the generalized mean with r < 0.
APUY_LRV <- "EWC"
APUY_LRV_PAR <- NULL
APUY_PCOMBINE <- "Genmean_neq"
APUY_R <- -20
# PanelKmeansInference options: decomposition in the metric of the
# estimated long-run covariance ("xi", general covariance), conditioning on the
# selected partition, Forgy initializations. "joint" uses the joint selective
# homogeneity test; "merged" the F_{homo,r} merge of the pairwise tests.
APUY_METRIC <- Sys.getenv("SUPWALD_APUY_METRIC", unset = "xi")
APUY_CONDITIONING <- Sys.getenv("SUPWALD_APUY_CONDITIONING", unset = "partition")
APUY_INIT_TYPE <- Sys.getenv("SUPWALD_APUY_INIT", unset = "forgy")
APUY_HOMOGENEITY_PVALUE <- Sys.getenv("SUPWALD_APUY_PVALUE", unset = "joint")
# Run the APUY check before a long simulation or application run.
APUY_PREFLIGHT <- !tolower(Sys.getenv("SUPWALD_APUY_PREFLIGHT", unset = "true")) %in%
  c("false", "0", "no", "off")

# Yun-He: third-party comparator. The authors' Proposed_methods source files
# would normally be downloaded once and cached under Data/External/YunHe.
#
# Enabled by default; set SUPWALD_RUN_YUN_HE=false to skip it. If
# SUPWALD_YUNHE_DIR is unset, the cached copy in Data/External/YunHe is used.
RUN_YUN_HE <- !tolower(Sys.getenv("SUPWALD_RUN_YUN_HE", unset = "true")) %in% c("false", "0", "no", "off")
YH_REPOSITORY <- "yjyun97/cluster_inf_multiple"
YH_REF <- "main"
YH_CACHE_DIR <- file.path(DATA_DIR, "External", "YunHe")
YH_LOCAL_PROPOSED_METHODS <- Sys.getenv(
  "SUPWALD_YUNHE_DIR",
  unset = if (file.exists(file.path(YH_CACHE_DIR, "functions_pval.R"))) YH_CACHE_DIR else ""
)
# Same Lloyd iteration cap as every other procedure in the comparison.
YH_ITER_MAX <- 100L

# Akgun-Okui: ClusterwiseInference, which contains the general-covariance
# decomposition. perform_pcr_test() is the entry point.
# SELECTIVE_PCR_DECOMPOSITION = "general" builds the perturbation in the metric
# of the estimated Var(X_i'y_i) array; "homoskedastic" reproduces the original.
SELECTIVE_PCR_DECOMPOSITION <- Sys.getenv("SUPWALD_PCR_DECOMPOSITION", unset = "general")
RUN_AKGUN_OKUI_SELECTIVE <- TRUE
# "cluster" corresponds to the General_DK experiment (serial dependence plus
# within-selected-cluster cross-sectional dependence); "independent" corresponds
# to the IIDNormal_OLS experiment.
SELECTIVE_PCR_VARIANCE_METHOD <- Sys.getenv("SUPWALD_PCR_VARIANCE", unset = "cluster")
# estimate_group_variance_pcr_dk() takes the same label under the name
# "dependence"; kept as an alias for the scripts that call it directly.
SELECTIVE_PCR_VARIANCE_DEPENDENCE <- SELECTIVE_PCR_VARIANCE_METHOD
SELECTIVE_PCR_RESIDUAL_SOURCE <- "unit"
SELECTIVE_PCR_BANDWIDTH_RULE <- function(Tobs) max(1L, floor(Tobs^(1 / 3)))
