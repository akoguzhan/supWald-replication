rm(list = ls())

# ==============================================================================
# Application 4: OECD country macroeconomic profiles
#
# Genuine vector-valued panel-location application. For each country and quarter
# we observe a three-dimensional macroeconomic vector:
#   1. quarterly real GDP growth;
#   2. year-on-year CPI inflation;
#   3. unemployment rate.
#
# The application compares:
#   1. covariance-matched Monte Carlo sup-Wald;
#   2. APUY selective p-value-combination homogeneity;
#   3. split-sample inference;
#   4. naive post-clustering inference.
#
# APUY is used here because the observed object is a genuine N x T x q panel,
# rather than a regression coefficient estimated in a first step.
# ==============================================================================

# ------------------------------------------------------------------------------
# Project paths and shared code
# ------------------------------------------------------------------------------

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
source(sw_path("R", "selective_apuy.R"))
source(sw_path("Application", "00_test_implementation.R"))

ensure_cran_packages(c("dplyr", "tidyr", "ggplot2", "openxlsx", "MASS", "ggrepel"))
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
MIN_CLUSTER_SHARE <- 0.05
ITER_MAX <- APP_KMEANS_ITER_MAX
NSTART_SUP <- APP_KMEANS_NSTART
NSTART_PW <- APP_KMEANS_NSTART
NSTART_APUY <- APP_KMEANS_NSTART
NULL_DRAWS <- APPLICATION_NULL_DRAWS

START_QUARTER <- "2000-Q1"
END_QUARTER <- "2019-Q4"
MIN_COUNTRIES <- 15L

SEED_SUP <- APP_KMEANS_SEED
SEED_PW <- APP_SPLIT_SEED
SEED_NULL <- APP_MC_SEED
SEED_APUY <- APP_APUY_SEED

LRV_BANDWIDTH_RULE <- function(Tobs) max(1L, floor(4 * (Tobs / 100)^(2 / 9)))

results_dir <- file.path(APP_RESULTS_DIR, "OECD_Macro")
data_dir <- app_data_subdir("OECD_Macro")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

# OECD member codes. Aggregates returned by the API are removed by retaining only
# these codes; the final sample is the balanced intersection of the three series.
OECD_CODES <- c(
  "AUS", "AUT", "BEL", "CAN", "CHL", "COL", "CRI", "CZE", "DNK", "EST",
  "FIN", "FRA", "DEU", "GRC", "HUN", "ISL", "IRL", "ISR", "ITA", "JPN",
  "KOR", "LVA", "LTU", "LUX", "MEX", "NLD", "NZL", "NOR", "POL", "PRT",
  "SVK", "SVN", "ESP", "SWE", "CHE", "TUR", "GBR", "USA"
)

# ------------------------------------------------------------------------------
# OECD SDMX API
# ------------------------------------------------------------------------------

# Official OECD Data Explorer series:
# - Quarterly real GDP growth, period on period, chain-linked volume, SA.
# - National CPI, growth rate over one year.
# - Monthly unemployment rate, total, age 15+, calendar and seasonally adjusted.
#
# Raw files are downloaded once and then reused from Data/OECD_Macro.

GDP_URL <- paste0(
  "https://sdmx.oecd.org/public/rest/data/",
  "OECD.SDD.NAD,DSD_NAMAIN1@DF_QNA_EXPENDITURE_GROWTH_OECD,1.0/",
  "Q.....B1GQ......G1.?",
  "startPeriod=", START_QUARTER,
  "&endPeriod=", END_QUARTER,
  "&dimensionAtObservation=AllDimensions",
  "&format=csvfilewithlabels"
)

START_MONTH <- paste0(substr(START_QUARTER, 1L, 4L), "-",
                      sprintf("%02d", 3L * (as.integer(substr(START_QUARTER, 7L, 7L)) - 1L) + 1L))
END_MONTH <- paste0(substr(END_QUARTER, 1L, 4L), "-",
                    sprintf("%02d", 3L * as.integer(substr(END_QUARTER, 7L, 7L))))

CPI_URL <- paste0(
  "https://sdmx.oecd.org/public/rest/data/",
  "OECD.SDD.TPS,DSD_PRICES@DF_PRICES_ALL,1.0/",
  ".M.N.CPI.PA._T.N.GY?",
  "startPeriod=", START_MONTH,
  "&endPeriod=", END_MONTH,
  "&dimensionAtObservation=AllDimensions",
  "&format=csvfilewithlabels"
)

UNEMP_URL <- paste0(
  "https://sdmx.oecd.org/public/rest/data/",
  "OECD.SDD.TPS,DSD_LFS@DF_IALFS_INDIC,1.0/",
  ".UNE_LF_M...Y._T.Y_GE15..M?",
  "startPeriod=", START_MONTH,
  "&endPeriod=", END_MONTH,
  "&dimensionAtObservation=AllDimensions",
  "&format=csvfilewithlabels"
)

download_oecd_csv <- function(url, filename, label) {
  path <- file.path(data_dir, filename)
  app_download_if_missing(url, path, label)
  out <- utils::read.csv(
    path, stringsAsFactors = FALSE, check.names = FALSE,
    na.strings = c("", "..", "NA", "NaN")
  )
  if (nrow(out) == 0L) stop(label, " download returned no observations.")
  out
}

gdp_raw <- download_oecd_csv(GDP_URL, "oecd_q_gdp_growth.csv", "OECD quarterly real GDP growth")
cpi_raw <- download_oecd_csv(CPI_URL, "oecd_m_cpi_inflation.csv", "OECD monthly CPI inflation")
unemp_raw <- download_oecd_csv(UNEMP_URL, "oecd_m_unemployment.csv", "OECD monthly unemployment")

# ------------------------------------------------------------------------------
# Robust OECD CSV parsing
# ------------------------------------------------------------------------------

normalize_colname <- function(x) toupper(gsub("[^A-Z0-9]", "", x))

find_oecd_col <- function(dat, candidates, required = TRUE) {
  nn <- normalize_colname(names(dat))
  cand <- normalize_colname(candidates)
  for (z in cand) {
    hit <- which(nn == z)
    if (length(hit)) return(names(dat)[hit[1L]])
  }
  if (required) {
    stop(
      "Could not find required OECD column. Candidates: ",
      paste(candidates, collapse = ", "),
      ". Available columns: ", paste(names(dat), collapse = ", ")
    )
  }
  NULL
}

extract_oecd_core <- function(dat) {
  ref_col <- find_oecd_col(dat, c("REF_AREA", "Reference area"))
  time_col <- find_oecd_col(dat, c("TIME_PERIOD", "Time period"))
  value_col <- find_oecd_col(dat, c("OBS_VALUE", "Observation value", "Value"))
  label_col <- find_oecd_col(dat, c("Reference area"), required = FALSE)

  out <- data.frame(
    countrycode = as.character(dat[[ref_col]]),
    period = as.character(dat[[time_col]]),
    value = suppressWarnings(as.numeric(dat[[value_col]])),
    stringsAsFactors = FALSE
  )
  if (!is.null(label_col) && !identical(label_col, ref_col)) {
    out$country <- as.character(dat[[label_col]])
  } else {
    out$country <- out$countrycode
  }
  out %>%
    filter(countrycode %in% OECD_CODES, is.finite(value))
}

quarter_index <- function(x) {
  x <- as.character(x)
  yy <- suppressWarnings(as.integer(substr(x, 1L, 4L)))
  qq <- suppressWarnings(as.integer(sub("^.*Q", "", x)))
  4L * yy + qq
}

month_to_quarter <- function(x) {
  x <- as.character(x)
  yy <- suppressWarnings(as.integer(substr(x, 1L, 4L)))
  mm_txt <- sub("^....-", "", x)
  mm <- suppressWarnings(as.integer(substr(mm_txt, 1L, 2L)))
  bad <- !is.finite(mm)
  if (any(bad)) {
    abb <- toupper(substr(mm_txt[bad], 1L, 3L))
    mm[bad] <- match(abb, toupper(month.abb))
  }
  if (any(!is.finite(yy)) || any(!is.finite(mm))) {
    stop("Could not parse one or more OECD monthly TIME_PERIOD values.")
  }
  paste0(yy, "-Q", ((mm - 1L) %/% 3L) + 1L)
}

gdp <- extract_oecd_core(gdp_raw) %>%
  transmute(
    countrycode, country,
    quarter = period,
    gdp_growth = value
  ) %>%
  filter(quarter_index(quarter) >= quarter_index(START_QUARTER),
         quarter_index(quarter) <= quarter_index(END_QUARTER)) %>%
  group_by(countrycode, country, quarter) %>%
  summarise(gdp_growth = mean(gdp_growth), .groups = "drop")

cpi <- extract_oecd_core(cpi_raw) %>%
  mutate(quarter = month_to_quarter(period)) %>%
  group_by(countrycode, country, quarter) %>%
  summarise(
    inflation = if (sum(is.finite(value)) == 3L) mean(value, na.rm = TRUE) else NA_real_,
    n_months_cpi = sum(is.finite(value)),
    .groups = "drop"
  ) %>%
  filter(is.finite(inflation))

unemp <- extract_oecd_core(unemp_raw) %>%
  mutate(quarter = month_to_quarter(period)) %>%
  group_by(countrycode, country, quarter) %>%
  summarise(
    unemployment = if (sum(is.finite(value)) == 3L) mean(value, na.rm = TRUE) else NA_real_,
    n_months_unemp = sum(is.finite(value)),
    .groups = "drop"
  ) %>%
  filter(is.finite(unemployment))

macro <- gdp %>%
  select(countrycode, country, quarter, gdp_growth) %>%
  inner_join(cpi %>% select(countrycode, quarter, inflation),
             by = c("countrycode", "quarter")) %>%
  inner_join(unemp %>% select(countrycode, quarter, unemployment),
             by = c("countrycode", "quarter")) %>%
  arrange(countrycode, quarter_index(quarter))

quarter_grid <- unique(macro$quarter)
quarter_grid <- quarter_grid[order(quarter_index(quarter_grid))]
quarter_grid <- quarter_grid[
  quarter_index(quarter_grid) >= quarter_index(START_QUARTER) &
    quarter_index(quarter_grid) <= quarter_index(END_QUARTER)
]

expected_quarters <- paste0(
  rep(seq(as.integer(substr(START_QUARTER, 1L, 4L)),
          as.integer(substr(END_QUARTER, 1L, 4L))), each = 4L),
  "-Q", rep(1:4, times =
              as.integer(substr(END_QUARTER, 1L, 4L)) -
              as.integer(substr(START_QUARTER, 1L, 4L)) + 1L)
)
expected_quarters <- expected_quarters[
  quarter_index(expected_quarters) >= quarter_index(START_QUARTER) &
    quarter_index(expected_quarters) <= quarter_index(END_QUARTER)
]

balanced_codes <- macro %>%
  group_by(countrycode) %>%
  summarise(
    n_quarters = n_distinct(quarter),
    has_all = all(expected_quarters %in% quarter),
    .groups = "drop"
  ) %>%
  filter(n_quarters == length(expected_quarters), has_all) %>%
  pull(countrycode)

if (length(balanced_codes) < MIN_COUNTRIES) {
  stop(
    "Only ", length(balanced_codes),
    " countries form a balanced three-variable panel over ",
    START_QUARTER, "--", END_QUARTER,
    ". Reduce the sample window or MIN_COUNTRIES if this is unexpected."
  )
}

macro_bal <- macro %>%
  filter(countrycode %in% balanced_codes, quarter %in% expected_quarters) %>%
  arrange(countrycode, quarter_index(quarter))

country_lookup <- macro_bal %>%
  distinct(countrycode, country) %>%
  arrange(countrycode)

countries <- country_lookup$countrycode
country_names <- country_lookup$country
quarters <- expected_quarters
N <- length(countries)
Tobs <- length(quarters)
variables <- c("gdp_growth", "inflation", "unemployment")
q <- length(variables)

# ------------------------------------------------------------------------------
# Build and standardize the N x T x q panel
# ------------------------------------------------------------------------------

panel_array <- array(
  NA_real_,
  dim = c(N, Tobs, q),
  dimnames = list(countries, quarters, variables)
)

for (j in seq_along(variables)) {
  v <- variables[j]
  tmp <- macro_bal[, c("countrycode", "quarter", v)]
  panel_array[cbind(
    match(tmp$countrycode, countries),
    match(tmp$quarter, quarters),
    rep(j, nrow(tmp))
  )] <- tmp[[v]]
}

if (any(!is.finite(panel_array))) {
  stop("Balanced OECD panel contains non-finite observations after construction.")
}

standardization <- data.frame(
  variable = variables,
  center = NA_real_,
  scale = NA_real_,
  stringsAsFactors = FALSE
)

Z <- panel_array
for (j in seq_along(variables)) {
  z <- as.numeric(panel_array[, , j])
  center_j <- mean(z)
  scale_j <- stats::sd(z)
  if (!is.finite(scale_j) || scale_j <= 0) stop("Zero variance in ", variables[j], ".")
  standardization$center[j] <- center_j
  standardization$scale[j] <- scale_j
  Z[, , j] <- (panel_array[, , j] - center_j) / scale_j
}

country_means <- apply(Z, c(1L, 3L), mean)
if (is.null(dim(country_means))) country_means <- matrix(country_means, nrow = N)
rownames(country_means) <- countries
colnames(country_means) <- variables

# Long-run covariance of sqrt(T) times each country's three-dimensional sample
# mean: empirical-Bayes AR(1) estimator (R/feasible_covariance.R), the estimator
# reported in the simulations. Each country's deviations from its own means
# follow a VAR(1) with a common scalar coefficient rho_i, estimated by OLS,
# bias-corrected and shrunk towards the cross-country mean. The Monte Carlo test
# uses the parametric AR(1) reference: every reference panel is simulated from
# the fitted AR(1) model and its covariances are re-estimated by the same
# EB-AR(1) estimator.
Z_nqT <- aperm(Z, c(1L, 3L, 2L))                         # N x q x T
eb_fit <- fc_eb_ar1(Z_nqT)
cov_blocks <- fc_array_to_blocks(eb_fit$V)
eb_Lu <- fc_chol_flat(eb_fit$Sigma_u)
ar1_reference <- function() fc_ar1_reference_draw(eb_fit, Tobs, Lu = eb_Lu)
X_mean <- sqrt(Tobs) * country_means

# ------------------------------------------------------------------------------
# APUY setup check
# ------------------------------------------------------------------------------

RUN_APUY_SELECTIVE <- TRUE
APUY_AVAILABLE <- TRUE
app_preflight_apuy()

# ------------------------------------------------------------------------------
# Split-sample country means for Patton-Weller
# ------------------------------------------------------------------------------

Rn <- floor(Tobs / 2L)
idx_R <- seq_len(Rn)
idx_P <- (Rn + 1L):Tobs

means_R <- apply(Z[, idx_R, , drop = FALSE], c(1L, 3L), mean)
means_P <- apply(Z[, idx_P, , drop = FALSE], c(1L, 3L), mean)
if (is.null(dim(means_R))) means_R <- matrix(means_R, nrow = N)
if (is.null(dim(means_P))) means_P <- matrix(means_P, nrow = N)

# ------------------------------------------------------------------------------
# Inference
# ------------------------------------------------------------------------------

test_rows <- list()
assignment_rows <- list()
center_rows <- list()

pb <- sw_progress(length(G_GRID), "OECD macro-profile application: candidate G")
for (G in G_GRID) {
  message("\nOECD macro profiles: G = ", G)

  mc <- app_mc_supwald_test(
    X = X_mean,
    G = G,
    B = NULL_DRAWS,
    covariance_structure = "blockdiag",
    cov_blocks = cov_blocks,
    nstart = NSTART_SUP,
    seed_fit = SEED_SUP + G,
    seed_null = SEED_NULL + 100000L * G,
    iter_max = ITER_MAX,
    min_share = MIN_CLUSTER_SHARE,
    keep_null = FALSE,
    ref_draw_fun = ar1_reference
  )

  asym <- app_asymptotic_supwald(
    X = X_mean,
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

  apuy <- run_apuy_homogeneity_multivariate(
    Zarr = Z,
    G = G,
    ninit = NSTART_APUY,
    iter_max = ITER_MAX,
    lrv = APP_APUY_LRV,
    lrv_par = APP_APUY_LRV_PAR,
    pcombine_fun = APP_APUY_PCOMBINE,
    r = APP_APUY_R,
    seed = app_seed_for_G(SEED_APUY, G)
  )

  pw <- app_split_sample_test(
    beta_R = means_R,
    beta_P = means_P,
    G = G,
    nstart = NSTART_PW,
    seed = SEED_PW + G,
    iter_max = ITER_MAX,
    min_share = MIN_CLUSTER_SHARE
  )

  test_rows[[length(test_rows) + 1L]] <- data.frame(
    application = "OECD country macroeconomic profiles",
    start_quarter = START_QUARTER,
    end_quarter = END_QUARTER,
    N = N,
    T = Tobs,
    q = q,
    G = G,
    kmeans_nstart = NSTART_SUP,
    kmeans_iter_max = ITER_MAX,
    apuy_ninit = NSTART_APUY,
    apuy_lrv = APP_APUY_LRV,
    apuy_pcombine = APP_APUY_PCOMBINE,
    apuy_r = APP_APUY_R,
    variables = paste(variables, collapse = ", "),
    covariance = "EB-AR(1) long-run covariance; parametric AR(1) MC reference",
    eb_rho_mean = mean(eb_fit$rho),
    eb_rho_min = min(eb_fit$rho),
    eb_rho_max = max(eb_fit$rho),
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
    # SCI-PK p-value used in the paper (APUY_HOMOGENEITY_PVALUE, "joint" by
    # default) and both variants of PanelKmeansInference.
    apuy_pcombine_homogeneity_p_value = apuy$p_value,
    apuy_joint_p_value = if (!is.null(apuy$p_joint)) apuy$p_joint else NA_real_,
    apuy_merged_p_value = if (!is.null(apuy$p_merged)) apuy$p_merged else NA_real_,
    apuy_valid = isTRUE(apuy$valid),
    apuy_p_source = if (!is.null(apuy$p_source)) apuy$p_source else NA_character_,
    apuy_error_message = if (!is.null(apuy$error_message)) apuy$error_message else NA_character_,
    apuy_warnings = if (!is.null(apuy$warnings) && length(apuy$warnings)) paste(apuy$warnings, collapse = " | ") else NA_character_,
    naive_fixed_partition_p_value = naive_p,
    patton_weller_statistic = pw$statistic,
    patton_weller_p_value = pw$p_value,
    stringsAsFactors = FALSE
  )

  assignment_now <- data.frame(
    G = G,
    countrycode = countries,
    country = country_names,
    asymptotic_group = if (!is.null(asym$cluster)) as.integer(asym$cluster) else NA_integer_,
    mc_group = mc$cluster,
    apuy_group = if (!is.null(apuy$cluster) && length(apuy$cluster) == N)
      as.integer(apuy$cluster) else NA_integer_,
    patton_weller_group = if (isTRUE(pw$valid)) as.integer(pw$cluster) else NA_integer_,
    stringsAsFactors = FALSE
  )
  for (j in seq_along(variables)) {
    assignment_now[[variables[j]]] <- country_means[, j]
  }
  assignment_rows[[length(assignment_rows) + 1L]] <- assignment_now

  center_rows[[length(center_rows) + 1L]] <- assignment_now %>%
    group_by(mc_group) %>%
    summarise(
      n = n(),
      across(all_of(variables), mean),
      .groups = "drop"
    ) %>%
    mutate(G = G, .before = 1L)

  sw_progress_tick(pb)
}
sw_progress_close(pb)

tests <- bind_rows(test_rows) %>% arrange(G)
assignments <- bind_rows(assignment_rows) %>%
  arrange(G, mc_group, countrycode)
centers <- bind_rows(center_rows) %>%
  arrange(G, mc_group)

sample_summary <- data.frame(
  source = "OECD Data Explorer / SDMX API",
  start_quarter = START_QUARTER,
  end_quarter = END_QUARTER,
  countries = N,
  quarters = Tobs,
  variables = paste(variables, collapse = ", "),
  g_grid = paste(G_GRID, collapse = ", "),
  cpi_definition = "National CPI, year-on-year growth; quarterly average of monthly rates",
  unemployment_definition = "Unemployment rate, total age 15+; quarterly average of monthly rates",
  gdp_definition = "Real GDP growth, quarter-on-quarter, chain-linked volume, seasonally adjusted",
  stringsAsFactors = FALSE
)

utils::write.csv(
  tests,
  file.path(results_dir, "oecd_macro_tests.csv"),
  row.names = FALSE
)
utils::write.csv(
  assignments,
  file.path(results_dir, "oecd_macro_assignments.csv"),
  row.names = FALSE
)
utils::write.csv(
  centers,
  file.path(results_dir, "oecd_macro_group_centers.csv"),
  row.names = FALSE
)

app_write_workbook(
  list(
    tests = tests,
    sample = sample_summary,
    implementation = app_implementation_settings(),
    standardization = standardization,
    group_centers = centers,
    assignments = assignments
  ),
  file.path(results_dir, "oecd_macro_results.xlsx")
)

# ------------------------------------------------------------------------------
# Figures
# ------------------------------------------------------------------------------

plot_data <- tests %>%
  select(
    G,
    asymptotic_p_value,
    mc_p_value,
    apuy_pcombine_homogeneity_p_value,
    patton_weller_p_value,
    naive_fixed_partition_p_value
  ) %>%
  pivot_longer(-G, names_to = "method", values_to = "p_value") %>%
  mutate(
    method = recode(
      method,
      asymptotic_p_value = "Asymptotic",
      mc_p_value = "Monte Carlo",
      apuy_pcombine_homogeneity_p_value = "SCI-PK",
      patton_weller_p_value = "Patton-Weller",
      naive_fixed_partition_p_value = "Naive"
    ),
    minus_log10_p = -log10(pmax(p_value, 1e-8))
  )

p_g <- ggplot(
  plot_data,
  aes(G, minus_log10_p, linetype = method, shape = method)
) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    linewidth = 0.35
  ) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.2) +
  scale_x_continuous(breaks = G_GRID) +
  labs(
    x = "Number of groups",
    y = expression(-log[10](italic(p)))
  ) +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "bottom",
    legend.title = element_blank()
  )

ggsave(
  file.path(results_dir, "oecd_macro_pvalues_by_G.pdf"),
  p_g,
  width = 7.0,
  height = 4.4
)

assign_report <- assignments %>%
  filter(G == G_REPORT) %>%
  arrange(match(countrycode, countries))

pca <- stats::prcomp(country_means, center = TRUE, scale. = TRUE)
pca_df <- data.frame(
  countrycode = countries,
  country = country_names,
  group = factor(assign_report$mc_group),
  PC1 = pca$x[, 1L],
  PC2 = pca$x[, 2L],
  stringsAsFactors = FALSE
)

p_pca <- ggplot(pca_df, aes(PC1, PC2, color = group, shape = group)) +
  geom_point(size = 2) +
  labs(
    x = "First principal component",
    y = "Second principal component",
    color = "Weighted Kmeans group",
    shape = "Weighted Kmeans group"
  ) +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom")

if (requireNamespace("ggrepel", quietly = TRUE)) {
  p_pca <- p_pca + ggrepel::geom_text_repel(
    aes(label = countrycode),
    size = 2.8,
    show.legend = FALSE,
    min.segment.length = 0,
    max.overlaps = Inf
  )
}

ggsave(
  file.path(results_dir, "oecd_macro_pca.pdf"),
  p_pca,
  width = 6,
  height = 4.4,
  device = grDevices::cairo_pdf   # printed width, fonts embedded
)

centers_report <- centers %>% filter(G == G_REPORT)
heat <- centers_report %>%
  select(mc_group, all_of(variables)) %>%
  pivot_longer(
    all_of(variables),
    names_to = "variable",
    values_to = "mean"
  )

p_heat <- ggplot(
  heat,
  aes(variable, factor(mc_group), fill = mean)
) +
  geom_tile() +
  labs(
    x = NULL,
    y = "Weighted Kmeans group",
    fill = "Mean"
  ) +
  theme_bw(base_size = 11)

ggsave(
  file.path(results_dir, "oecd_macro_group_profiles.pdf"),
  p_heat,
  width = 6.5,
  height = 3.8
)

message("OECD macro-profile application complete.")
message("Balanced sample: N = ", N, ", T = ", Tobs, ".")
message("Results written to: ", results_dir)
print(tests)
