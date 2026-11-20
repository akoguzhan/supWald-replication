# ==============================================================================
# Sanity checks for the revised location DGP helpers.
#
# This script is intentionally cheap and runs before the simulation suite. It
# checks that the covariance matrix supplied to the DGP is in fact the
# covariance of X_i = sqrt(T) Ybar_i. This catches row/column orientation errors
# in matrix square-root factors before a long Monte Carlo run starts.
# ============================================================================== 

if (!requireNamespace("here", quietly = TRUE)) install.packages("here", repos = "https://cloud.r-project.org")
source(here::here("R", "00_config.R"))
source(sw_path("R", "packages.R"))
source(sw_path("R", "core_utils.R"))
source(sw_path("R", "simulation_dgps_v2.R"))

OUTPUT_DIR <- SIM_RESULTS_DIR
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

OMEGA0 <- matrix(c(1, 0.5, 0.5, 1), 2L, 2L)

X <- sim_location_scaled_means(
  n = 50000L,
  Tobs = 20L,
  Omega = OMEGA0,
  error = "gaussian",
  seed = SEED_DATA + 90000001L
)
emp_direct <- stats::cov(X)
err_direct <- max(abs(emp_direct - OMEGA0))

pooled <- sim_location_scaled_means_with_pooled_cov(
  n = 2000L,
  Tobs = 100L,
  Omega = OMEGA0,
  error = "gaussian",
  seed = SEED_DATA + 90000002L
)
emp_X_pooled <- stats::cov(pooled$X)
err_X_pooled <- max(abs(emp_X_pooled - OMEGA0))
err_Omega_hat <- max(abs(pooled$Omega_hat - OMEGA0))

Xb <- sim_location_scaled_means(
  n = 50000L,
  Tobs = 8L,
  Omega = OMEGA0,
  error = "bernoulli",
  seed = SEED_DATA + 90000003L
)
emp_bernoulli <- stats::cov(Xb)
err_bernoulli <- max(abs(emp_bernoulli - OMEGA0))

out <- data.frame(
  check = c("direct_scaled_means", "pooled_helper_scaled_means", "pooled_covariance_estimator", "bernoulli_scaled_means"),
  max_abs_covariance_error = c(err_direct, err_X_pooled, err_Omega_hat, err_bernoulli),
  tolerance = c(0.04, 0.06, 0.04, 0.04),
  passed = c(err_direct < 0.04, err_X_pooled < 0.06, err_Omega_hat < 0.04, err_bernoulli < 0.04),
  stringsAsFactors = FALSE
)

utils::write.csv(out, file.path(OUTPUT_DIR, "dgp_sanity_check.csv"), row.names = FALSE)
print(out)

if (!all(out$passed)) stop("DGP covariance sanity check failed. Do not run the simulation suite.")
message("00_dgp_sanity_check.R completed: covariance construction is consistent with Omega.")
