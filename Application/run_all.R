# ==============================================================================
# Run all empirical applications.
# ==============================================================================
# Scripts run one after another; each script may use the configured workers
# internally, avoiding nested oversubscription.  Test implementation choices are
# centralized in Application/00_test_implementation.R: 100 Kmeans starts and at
# most 10 Lloyd iterations wherever the procedure supports multistart.
# ==============================================================================

if (!requireNamespace("here", quietly = TRUE)) {
  install.packages("here", repos = "https://cloud.r-project.org")
}
PROJECT_ROOT <- normalizePath(here::here(), winslash = "/", mustWork = FALSE)
if (!dir.exists(file.path(PROJECT_ROOT, "Application"))) {
  stop("Application/ was not found under the project root: ", PROJECT_ROOT)
}
Sys.setenv(SUPWALD_PROJECT_ROOT = PROJECT_ROOT)

RUN_MODE <- Sys.getenv("SUPWALD_MODE", unset = "paper")
if (!RUN_MODE %in% c("paper", "pilot", "quick")) stop("SUPWALD_MODE must be 'paper', 'pilot' or 'quick'.")
Sys.setenv(SUPWALD_MODE = RUN_MODE)

scripts <- c(
  "01_cars_location.R",
  "04_oecd_macro_profiles.R",
  "02_ff_industries_regression.R"
)

source(here::here("R", "00_config.R"))
source(sw_path("R", "progress_utils.R"))
source(sw_path("R", "parallel_utils.R"))

message("============================================================")
message("EMPIRICAL APPLICATION SUITE")
message("Mode: ", RUN_MODE)
message("Kmeans starts where multistart is supported: 100")
message("Maximum Lloyd iterations: 10")
message("External test packages: existing local source trees only; no downloads")
message("============================================================")

pb_scripts <- sw_progress(length(scripts), "Application scripts")
for (s in scripts) {
  message("\n============================================================")
  message("Running Application/", s)
  message("============================================================")
  sys.source(sw_path("Application", s), envir = new.env(parent = globalenv()))
  sw_progress_tick(pb_scripts)
}
sw_progress_close(pb_scripts)

if (exists("sw_shutdown_parallel", mode = "function")) sw_shutdown_parallel()
