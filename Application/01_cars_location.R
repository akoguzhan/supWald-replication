rm(list = ls())

# ==============================================================================
# Application 1: Vehicle manufacturers
# Patton-Weller automobile application and full-sample covariance-matched
# asymptotic and Monte Carlo sup-Wald inference for the reported G grid.
#
# The main statistic uses manufacturer-specific covariance blocks because the
# number of vehicle observations differs across manufacturers. This application
# compares the covariance-matched Monte Carlo test with split-sample inference and the naive
# post-clustering benchmark. APUY is reserved for the genuine panel-location
# application in 04_oecd_macro_profiles.R.
# ==============================================================================

if (!requireNamespace("here", quietly = TRUE)) {
  install.packages("here", repos = "https://cloud.r-project.org")
}
source(here::here("R", "00_config.R"))
source(sw_path("R", "packages.R"))
source(sw_path("R", "data_utils.R"))
source(sw_path("R", "progress_utils.R"))
source(sw_path("R", "parallel_utils.R"))
sw_prepare_parallel()
sw_parallel_status()
source(sw_path("R", "application_supwald_helpers.R"))
source(sw_path("Application", "00_test_implementation.R"))

ensure_cran_packages(c("dplyr", "tidyr", "ggplot2", "VisCollin", "openxlsx", "MASS", "ggrepel"))
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

# ------------------------------------------------------------------------------
# User settings
# ------------------------------------------------------------------------------

G_GRID <- 2:3
G_REPORT <- 2L
ALPHA <- 0.05
MIN_CLUSTER_SHARE <- 0.05
NSTART_SUP <- APP_KMEANS_NSTART
NSTART_PW <- APP_KMEANS_NSTART
ITER_MAX <- APP_KMEANS_ITER_MAX
NULL_DRAWS <- APPLICATION_NULL_DRAWS
SEED_SUP <- APP_KMEANS_SEED
SEED_PW <- APP_SPLIT_SEED
SEED_NULL <- APP_MC_SEED

R_YEARS <- 70:75
P_YEARS <- 76:82
if (!G_REPORT %in% G_GRID) stop("G_REPORT must belong to G_GRID.")

results_dir <- file.path(APP_RESULTS_DIR, "Cars")
data_dir <- app_data_subdir("Cars")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# Load and cache the public ASA/StatLib automobile data
# ------------------------------------------------------------------------------

cars_cache <- file.path(data_dir, "viscollin_cars.rds")
cars_raw <- load_or_build_rds(
  cars_cache,
  builder = function() {
    data_env <- new.env(parent = emptyenv())
    data("cars", package = "VisCollin", envir = data_env)
    data_env$cars
  },
  label = "VisCollin automobile data"
)

cars <- cars_raw %>%
  transmute(
    manufacturer = as.character(make),
    model = as.character(model),
    origin = as.character(origin),
    year = as.integer(year),
    acceleration = as.numeric(accel),
    cylinders = as.numeric(cylinder),
    displacement = as.numeric(engine),
    horsepower = as.numeric(horse),
    mpg = as.numeric(mpg),
    log_weight = log(as.numeric(weight))
  ) %>%
  filter(
    year %in% c(R_YEARS, P_YEARS),
    if_all(c(acceleration, cylinders, displacement, horsepower, mpg, log_weight), is.finite)
  )

attributes <- c(
  "acceleration", "cylinders", "displacement",
  "horsepower", "mpg", "log_weight"
)
q <- length(attributes)

make_R <- unique(cars$manufacturer[cars$year %in% R_YEARS])
make_P <- unique(cars$manufacturer[cars$year %in% P_YEARS])
manufacturers <- sort(intersect(make_R, make_P))
cars <- cars %>% filter(manufacturer %in% manufacturers)

if (length(manufacturers) != 24L) {
  warning(
    "The public R version produced ", length(manufacturers),
    " manufacturers rather than the 24 reported by Patton-Weller."
  )
}

manufacturer_means <- function(dat) {
  dat %>%
    group_by(manufacturer) %>%
    summarise(
      origin = dplyr::first(origin),
      n_models = n(),
      across(all_of(attributes), ~ mean(.x, na.rm = TRUE)),
      .groups = "drop"
    ) %>%
    arrange(manufacturer)
}

standardize_manufacturer_means <- function(means_df) {
  X <- as.matrix(means_df[, attributes, drop = FALSE])
  center <- colMeans(X)
  scale <- apply(X, 2L, stats::sd)
  if (any(!is.finite(scale)) || any(scale <= 0)) stop("An attribute has zero cross-manufacturer variance.")
  Xs <- sweep(sweep(X, 2L, center, "-"), 2L, scale, "/")
  colnames(Xs) <- attributes
  rownames(Xs) <- means_df$manufacturer
  list(X = Xs, center = center, scale = scale)
}

means_R <- manufacturer_means(filter(cars, year %in% R_YEARS))
means_P <- manufacturer_means(filter(cars, year %in% P_YEARS))
means_R <- means_R[match(manufacturers, means_R$manufacturer), , drop = FALSE]
means_P <- means_P[match(manufacturers, means_P$manufacturer), , drop = FALSE]
std_R <- standardize_manufacturer_means(means_R)
std_P <- standardize_manufacturer_means(means_P)

means_full <- manufacturer_means(cars)
means_full <- means_full[match(manufacturers, means_full$manufacturer), , drop = FALSE]
std_full <- standardize_manufacturer_means(means_full)
X_full <- std_full$X

# ------------------------------------------------------------------------------
# Covariance of manufacturer means
# ------------------------------------------------------------------------------

cars_std <- cars
for (j in seq_along(attributes)) {
  v <- attributes[j]
  cars_std[[v]] <- (cars_std[[v]] - std_full$center[j]) / std_full$scale[j]
}

cars_std <- cars_std %>%
  group_by(manufacturer) %>%
  mutate(across(all_of(attributes), ~ .x - mean(.x, na.rm = TRUE), .names = "res_{.col}")) %>%
  ungroup()

E <- as.matrix(cars_std[, paste0("res_", attributes), drop = FALSE])
pooled_df <- nrow(E) - length(manufacturers)
if (pooled_df <= q) stop("Too few within-manufacturer observations to estimate covariance.")
Sigma_within <- app_force_pd(crossprod(E) / pooled_df)
n_i <- means_full$n_models
cov_blocks <- lapply(n_i, function(ni) app_force_pd(Sigma_within / ni))
# Monte Carlo reference with the pooled covariance redrawn from
# Wishart(Sigma_within, pooled_df)/pooled_df in every reference sample. Under
# Gaussian within-manufacturer errors this makes the Monte Carlo test exact,
# because weighted Kmeans with weights n_i Sigma^-1 is invariant to a common
# linear transformation of the data.
wishart_blocks <- function() {
  S <- fc_wishart(Sigma_within, pooled_df)
  lapply(n_i, function(ni) S / ni)
}

# ------------------------------------------------------------------------------
# Inference over G
# ------------------------------------------------------------------------------

test_rows <- list()
assignment_rows <- list()
center_rows <- list()
null_by_G <- list()

pb <- sw_progress(length(G_GRID), "Vehicle-manufacturer application: candidate G")
for (G in G_GRID) {
  message("\nCars: G = ", G)

  mc <- app_mc_supwald_test(
    X = X_full,
    G = G,
    B = NULL_DRAWS,
    covariance_structure = "blockdiag",
    cov_blocks = cov_blocks,
    nstart = NSTART_SUP,
    seed_fit = SEED_SUP + G,
    seed_null = SEED_NULL + 100000L * G,
    iter_max = ITER_MAX,
    min_share = MIN_CLUSTER_SHARE,
    keep_null = G == G_REPORT,
    cov_draw_fun = wishart_blocks
  )

  asym <- app_asymptotic_supwald(
    X = X_full,
    cov_blocks = cov_blocks,
    G = G,
    observed_statistic = mc$statistic,
    observed_cluster = mc$cluster,
    nstart = NSTART_SUP,
    seed_fit = SEED_SUP + G,
    iter_max = ITER_MAX,
    min_share = MIN_CLUSTER_SHARE,
    direction_seed = APP_AS_DIRECTION_SEED + G,
    gp_seed = APP_AS_GP_SEED + G
  )

  naive_p <- stats::pchisq(
    mc$statistic,
    df = q * (G - 1L),
    lower.tail = FALSE
  )

  pw <- app_split_sample_test(
    beta_R = std_R$X,
    beta_P = std_P$X,
    G = G,
    nstart = NSTART_PW,
    seed = SEED_PW + G,
    iter_max = ITER_MAX,
    min_share = MIN_CLUSTER_SHARE
  )

  test_rows[[length(test_rows) + 1L]] <- data.frame(
    application = "Vehicle manufacturers",
    N = length(manufacturers),
    q = q,
    G = G,
    kmeans_nstart = NSTART_SUP,
    kmeans_iter_max = ITER_MAX,
    full_sample_models = nrow(cars),
    asymptotic_statistic = asym$statistic,
    asymptotic_p_value = asym$p_value,
    asymptotic_kappa = asym$kappa,
    asymptotic_critical_95 = asym$critical_95,
    asymptotic_n_directions = if (!is.null(asym$n_directions)) asym$n_directions else NA_integer_,
    asymptotic_n_configurations = if (!is.null(asym$n_configurations)) asym$n_configurations else NA_integer_,
    asymptotic_integration_draws = if (!is.null(asym$integration_draws)) asym$integration_draws else NA_integer_,
    asymptotic_gp_draws = asym$gp_draws,
    asymptotic_available = isTRUE(asym$valid),
    asymptotic_note = if (!is.null(asym$note)) asym$note else NA_character_,
    mc_statistic = mc$statistic,
    mc_p_value = mc$p_value,
    mc_null_draws = NULL_DRAWS,
    mc_valid_null_draws = mc$n_valid_null,
    naive_fixed_partition_p_value = naive_p,
    patton_weller_statistic = pw$statistic,
    patton_weller_p_value = pw$p_value,
    stringsAsFactors = FALSE
  )

  assignment_rows[[length(assignment_rows) + 1L]] <- data.frame(
    G = G,
    manufacturer = manufacturers,
    origin = means_full$origin,
    n_full = means_full$n_models,
    n_R = means_R$n_models,
    n_P = means_P$n_models,
    asymptotic_group = if (!is.null(asym$cluster)) asym$cluster else NA_integer_,
    mc_group = mc$cluster,
    patton_weller_group = if (isTRUE(pw$valid)) pw$cluster else NA_integer_,
    stringsAsFactors = FALSE
  )

  center_rows[[length(center_rows) + 1L]] <- X_full %>%
    as.data.frame() %>%
    mutate(group = mc$cluster) %>%
    group_by(group) %>%
    summarise(across(everything(), mean), .groups = "drop") %>%
    mutate(G = G, .before = 1L)

  if (G == G_REPORT && !is.null(mc$null_statistics)) {
    null_by_G[[as.character(G)]] <- mc$null_statistics
  }

  sw_progress_tick(pb)
}
sw_progress_close(pb)

tests <- bind_rows(test_rows) %>% arrange(G)
assignments <- bind_rows(assignment_rows) %>% arrange(G, mc_group, manufacturer)
centers_sup <- bind_rows(center_rows) %>% arrange(G, group)

sample_summary <- data.frame(
  raw_observations = nrow(cars_raw),
  complete_observations_retained = nrow(cars),
  manufacturers = length(manufacturers),
  R_years = paste(range(R_YEARS), collapse = "--"),
  P_years = paste(range(P_YEARS), collapse = "--"),
  attributes = paste(attributes, collapse = ", "),
  G_grid = paste(G_GRID, collapse = ", "),
  stringsAsFactors = FALSE
)

utils::write.csv(tests, file.path(results_dir, "cars_tests.csv"), row.names = FALSE)
utils::write.csv(assignments, file.path(results_dir, "cars_group_assignments.csv"), row.names = FALSE)
utils::write.csv(centers_sup, file.path(results_dir, "cars_group_centers.csv"), row.names = FALSE)

app_write_workbook(
  list(
    tests = tests,
    sample = sample_summary,
    implementation = app_implementation_settings(),
    assignments = assignments,
    mc_centers = centers_sup
  ),
  file.path(results_dir, "cars_results.xlsx")
)

# ------------------------------------------------------------------------------
# Figures
# ------------------------------------------------------------------------------

# The application uses G=2 only; no across-G p-value figure is produced.

assign_report <- assignments %>% filter(G == G_REPORT) %>%
  arrange(match(manufacturer, manufacturers))
pca <- stats::prcomp(X_full, center = FALSE, scale. = FALSE)
pca_data <- data.frame(
  manufacturer = manufacturers,
  origin = means_full$origin,
  group = factor(assign_report$mc_group),
  PC1 = pca$x[, 1L],
  PC2 = pca$x[, 2L],
  stringsAsFactors = FALSE
)

p_pca <- ggplot(pca_data, aes(PC1, PC2, shape = origin, color = group)) +
  geom_point(size = 2.2) +
  labs(
    x = "First principal component",
    y = "Second principal component",
    color = "Weighted Kmeans group",
    shape = "Origin"
  ) +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = grid::unit(0, "pt"))

if (requireNamespace("ggrepel", quietly = TRUE)) {
  p_pca <- p_pca + ggrepel::geom_text_repel(
    aes(label = manufacturer), size = 2.8, show.legend = FALSE,
    min.segment.length = 0
  )
}
# Printed width, fonts embedded.
ggsave(file.path(results_dir, "cars_pca.pdf"), p_pca, width = 6, height = 4.6, device = grDevices::cairo_pdf)

null_report <- null_by_G[[as.character(G_REPORT)]]
if (!is.null(null_report)) {
  stat_obs <- tests$mc_statistic[tests$G == G_REPORT]
  null_df <- data.frame(statistic = null_report)
  xmax <- max(null_df$statistic, na.rm = TRUE) * 1.05
  p_null <- ggplot(null_df, aes(statistic)) +
    geom_histogram(bins = 40, boundary = 0, closed = "left") +
    annotate(
      "text", x = 0.98 * xmax, y = Inf,
      label = paste0("Observed W = ", formatC(stat_obs, digits = 2, format = "f"),
                     "\nMonte Carlo p = ", formatC(tests$mc_p_value[tests$G == G_REPORT], digits = 4, format = "f")),
      hjust = 1, vjust = 1.3, size = 3.4
    ) +
    coord_cartesian(xlim = c(0, xmax)) +
    labs(x = "Null sup-Wald statistic", y = "Frequency") +
    theme_bw(base_size = 11)
  ggsave(file.path(results_dir, "cars_mc_null_distribution.pdf"), p_null, width = 6.8, height = 4.6)
}

message("Vehicle-manufacturer application complete.")
message("Results written to: ", results_dir)
print(tests)
