rm(list = ls())

# ==============================================================================
# Application 2: Fama-French industry portfolios
# Public analogue of the Patton-Weller mutual-fund style application.
# Cluster industry factor loadings and test equality of group coefficient vectors using the same test implementations as in the simulation suite.
# Because this is a regression application, the selective comparator is the
# Akgun-Okui PCR procedure. APUY is reserved for the vector panel-location
# application in 04_oecd_macro_profiles.R.
#
# Put this file in: Application/02_ff_industries_regression.R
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
source(sw_path("R", "selective_akgun_okui.R"))
source(sw_path("Application", "00_test_implementation.R"))

ensure_cran_packages(c("dplyr", "tidyr", "ggplot2", "frenchdata", "openxlsx", "MASS"))
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(frenchdata)
})


# ------------------------------------------------------------------------------
# User settings
# ------------------------------------------------------------------------------

G_GRID <- 2:3
G_REPORT <- 2L
ALPHA <- 0.05
START_DATE <- as.Date("1999-01-01")
END_DATE <- as.Date("2000-12-31")
R_START <- as.Date("1999-01-01")
R_END <- as.Date("1999-12-31")
P_START <- as.Date("2000-01-01")
P_END <- as.Date("2000-12-31")

NSTART_SUP <- APP_KMEANS_NSTART
NSTART_PW <- APP_KMEANS_NSTART
ITER_MAX <- APP_KMEANS_ITER_MAX
MIN_CLUSTER_SHARE <- 0.02
NULL_DRAWS <- APPLICATION_NULL_DRAWS
SEED_SUP <- APP_KMEANS_SEED
SEED_PW <- APP_SPLIT_SEED
SEED_NULL <- APP_MC_SEED

# Covariance matrices: empirical-Bayes AR(1) long-run covariance of each
# industry's influence scores (R/feasible_covariance.R), the estimator reported
# in the simulations. The Monte Carlo test uses the parametric AR(1) reference:
# every reference panel of scores is simulated from the fitted AR(1) model and
# its covariances are re-estimated by the same EB-AR(1) estimator.
# Cross-sectional dependence: the full-covariance version replaces the block-
# diagonal estimate by the EWC estimate of the full 196 x 196 long-run
# covariance matrix of the stacked scores (the multivariate analogue of a
# Driscoll-Kraay estimator; fixed-n calibration of the Supplement), with
# K_full >= 2 nq cosines and Wishart(Omega_hat, K_full)/K_full redraws.
RUN_FULL_COVARIANCE_SENSITIVITY <- !tolower(Sys.getenv("SUPWALD_FF_FULL_COV", unset = "true")) %in% c("false", "0", "no", "off")
FULL_G_GRID <- G_GRID
FULL_NULL_DRAWS <- min(APPLICATION_NULL_DRAWS, 999L)
FULL_NSTART <- 20L
SELECTIVE_NSTART <- APP_KMEANS_NSTART

LRV_BANDWIDTH_RULE <- function(Tobs) max(1L, floor(4 * (Tobs / 100)^(2 / 9)))
AO_BANDWIDTH_RULE <- APP_AO_BANDWIDTH_RULE

results_dir <- file.path(APP_RESULTS_DIR, "FF_Industries")
data_dir <- app_data_subdir("FamaFrench")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# Comparator preflight: use the existing local Akgun-Okui package only
# ------------------------------------------------------------------------------

app_preflight_ao()

# ------------------------------------------------------------------------------
# Download public Kenneth French data through the frenchdata package
# ------------------------------------------------------------------------------

resolve_french_name <- function(pattern) {
  fl <- frenchdata::get_french_data_list()$files_list
  hit <- grep(pattern, fl$name, value = TRUE, ignore.case = TRUE)
  if (length(hit) == 0L) stop("No Kenneth French dataset matches: ", pattern)
  if (length(hit) > 1L) {
    exact_daily <- hit[grepl("\\[Daily\\]$", hit, ignore.case = TRUE)]
    if (length(exact_daily) == 1L) hit <- exact_daily
  }
  hit[1L]
}

load_french_object <- function(cache_file, pattern, label) {
  cache_path <- file.path(data_dir, cache_file)
  cached <- load_or_build_rds(
    cache_path,
    builder = function() {
      nm <- resolve_french_name(pattern)
      message("Downloading/reading: ", nm)
      obj <- frenchdata::download_french_data(nm, dir = data_dir)
      if (is.null(obj)) stop("Kenneth French dataset could not be downloaded: ", nm)
      list(name = nm, object = obj)
    },
    label = label
  )
  if (is.list(cached) && all(c("name", "object") %in% names(cached))) return(cached)
  # Compatibility with an old cache containing only the downloaded object.
  list(name = label, object = cached)
}

industry_cached <- load_french_object(
  "ff49_daily.rds", "^49 Industry Portfolios \\[Daily\\]$", "49 Industry Portfolios [Daily]"
)
ff3_cached <- load_french_object(
  "ff3_daily.rds", "^Fama/French 3 Factors \\[Daily\\]$", "Fama/French 3 Factors [Daily]"
)
mom_cached <- load_french_object(
  "mom_daily.rds", "^Momentum Factor \\(Mom\\) \\[Daily\\]$", "Momentum Factor (Mom) [Daily]"
)

industry_name <- industry_cached$name
ff3_name <- ff3_cached$name
mom_name <- mom_cached$name
industry_obj <- industry_cached$object
ff3_obj <- ff3_cached$object
mom_obj <- mom_cached$object

pick_subset <- function(obj, pattern = NULL) {
  ss <- obj$subsets
  if (nrow(ss) == 0L) stop("Downloaded French dataset contains no subsets.")
  if (!is.null(pattern)) {
    idx <- grep(pattern, ss$name, ignore.case = TRUE)
    if (length(idx) > 0L) return(as.data.frame(ss$data[[idx[1L]]]))
  }
  as.data.frame(ss$data[[1L]])
}

# Daily industry files contain value- and equal-weighted return subsets. We use
# value-weighted returns, consistent with standard factor applications.
industry <- pick_subset(industry_obj, "value.*weighted")
ff3 <- pick_subset(ff3_obj)
mom <- pick_subset(mom_obj)

parse_french_date <- function(x) {
  if (inherits(x, "Date")) return(x)
  z <- gsub("[^0-9]", "", as.character(x))
  out <- as.Date(rep(NA_character_, length(z)))
  idx8 <- nchar(z) == 8L
  out[idx8] <- as.Date(z[idx8], format = "%Y%m%d")
  idx10 <- !idx8 & grepl("^\\d{4}-\\d{2}-\\d{2}$", as.character(x))
  out[idx10] <- as.Date(as.character(x)[idx10])
  out
}

find_date_col <- function(dat) {
  idx <- which(tolower(names(dat)) == "date")
  if (length(idx) == 0L) idx <- 1L
  names(dat)[idx[1L]]
}

industry$date <- parse_french_date(industry[[find_date_col(industry)]])
ff3$date <- parse_french_date(ff3[[find_date_col(ff3)]])
mom$date <- parse_french_date(mom[[find_date_col(mom)]])

# Robust name matching for factor columns.
normalized_names <- function(x) toupper(gsub("[^A-Z0-9]", "", x))
find_col <- function(dat, target) {
  nn <- normalized_names(names(dat))
  idx <- which(nn == normalized_names(target))
  if (length(idx) == 0L) stop("Could not find column '", target, "'. Available: ", paste(names(dat), collapse = ", "))
  names(dat)[idx[1L]]
}

mkt_col <- find_col(ff3, "Mkt-RF")
smb_col <- find_col(ff3, "SMB")
hml_col <- find_col(ff3, "HML")
rf_col <- find_col(ff3, "RF")
mom_col <- find_col(mom, "Mom")

industry_date_col <- find_date_col(industry)
industry_cols <- setdiff(names(industry), c(industry_date_col, "date"))
industry_cols <- industry_cols[vapply(industry[industry_cols], is.numeric, logical(1))]
if (length(industry_cols) != 49L) {
  warning("Expected 49 industry return columns; found ", length(industry_cols), ".")
}

factor_df <- data.frame(
  date = ff3$date,
  MKT = as.numeric(ff3[[mkt_col]]) / 100,
  SMB = as.numeric(ff3[[smb_col]]) / 100,
  HML = as.numeric(ff3[[hml_col]]) / 100,
  RF = as.numeric(ff3[[rf_col]]) / 100,
  stringsAsFactors = FALSE
) %>%
  inner_join(
    data.frame(date = mom$date, MOM = as.numeric(mom[[mom_col]]) / 100),
    by = "date"
  )

industry_ret <- industry %>%
  select(date, all_of(industry_cols)) %>%
  mutate(across(all_of(industry_cols), ~ as.numeric(.x) / 100))

panel <- factor_df %>%
  inner_join(industry_ret, by = "date") %>%
  filter(date >= START_DATE, date <= END_DATE) %>%
  arrange(date)

# French missing codes should already be converted by frenchdata; retain only
# dates for which all factors and all 49 industries are observed.
panel <- panel %>%
  filter(if_all(all_of(c("MKT", "SMB", "HML", "RF", "MOM", industry_cols)), is.finite))

if (nrow(panel) < 100L) stop("Too few complete daily observations after merging French data.")
if (!G_REPORT %in% G_GRID) stop("G_REPORT must belong to G_GRID.")

# Full-sample factor regressions
# ------------------------------------------------------------------------------

Y <- as.matrix(panel[, industry_cols, drop = FALSE])
Y <- sweep(Y, 1L, panel$RF, "-")
X <- cbind(
  intercept = 1,
  MKT = panel$MKT,
  SMB = panel$SMB,
  HML = panel$HML,
  MOM = panel$MOM
)

# Cluster only the four factor loadings, as in Patton-Weller's mutual-fund app.
coef_idx <- 2:5
coef_names <- colnames(X)[coef_idx]
full_est <- app_common_regression_estimates(Y, X, coefficient_indices = coef_idx)
Tobs <- full_est$T
q_beta <- length(coef_idx)
eb_fit <- fc_eb_ar1(full_est$scores)
Omega_blocks <- fc_array_to_blocks(eb_fit$V)
eb_Lu <- fc_chol_flat(eb_fit$Sigma_u)
ar1_reference <- function() fc_ar1_reference_draw(eb_fit, Tobs, Lu = eb_Lu)
N_scores <- dim(full_est$scores)[1L]
# For the full nq x nq matrix, K must exceed nq; E[(K Omega_hat)^-1] is
# proportional to 1/(K - nq - 1), so K close to nq makes the inverse explode.
# We use at least twice the dimension (capped at T - 1).
K_full <- min(Tobs - 1L, max(fc_sun_K(fc_cross_section_average(full_est$scores), Tobs,
                                      Kmin = q_beta + 4L), 2L * N_scores * q_beta))

# Pesaran (2004) CD statistic of the regression residuals, documenting the
# cross-sectional dependence that the four factors leave.
pesaran_cd <- function(E) {
  R <- stats::cor(t(E)); n <- nrow(E)
  sqrt(2 * ncol(E) / (n * (n - 1))) * sum(R[upper.tri(R)])
}
cd_statistic <- pesaran_cd(full_est$residuals)
mean_abs_residual_correlation <- {
  R <- stats::cor(t(full_est$residuals)); mean(abs(R[upper.tri(R)]))
}
X_beta <- sqrt(Tobs) * full_est$selected

# Akgun-Okui comparator: remove the industry-specific intercepts by demeaning
# before PCR, so that clustering and testing use exactly the same four slopes as
# the sup-Wald procedure.
N_ind <- length(industry_cols)
Y_pcr <- t(Y)
Y_pcr <- Y_pcr - rowMeans(Y_pcr)
X_slope_pcr <- X[, coef_idx, drop = FALSE]
X_slope_pcr <- sweep(X_slope_pcr, 2L, colMeans(X_slope_pcr), "-")
X_pcr <- array(NA_real_, dim = c(N_ind, Tobs, length(coef_idx)),
               dimnames = list(industry_cols, NULL, coef_names))
for (i in seq_len(N_ind)) X_pcr[i, , ] <- X_slope_pcr

# Patton-Weller split-sample analogue: 1999 clustering, 2000 testing.
estimate_subsample <- function(dat) {
  YS <- as.matrix(dat[, industry_cols, drop = FALSE])
  YS <- sweep(YS, 1L, dat$RF, "-")
  XS <- cbind(1, dat$MKT, dat$SMB, dat$HML, dat$MOM)
  app_common_regression_estimates(YS, XS, coefficient_indices = 2:5)
}

R_data <- panel %>% filter(date >= R_START, date <= R_END)
P_data <- panel %>% filter(date >= P_START, date <= P_END)
if (nrow(R_data) < 100L || nrow(P_data) < 100L) stop("The 1999/2000 split has too few observations.")
est_R <- estimate_subsample(R_data)
est_P <- estimate_subsample(P_data)

# ------------------------------------------------------------------------------
# Inference over G
# ------------------------------------------------------------------------------

test_rows <- list()
assignment_rows <- list()
center_rows <- list()

pb <- sw_progress(length(G_GRID), "Fama-French industry application: candidate G")
for (G in G_GRID) {
  message("\nFama-French industries: G = ", G)

  mc <- app_mc_supwald_test(
    X = X_beta,
    G = G,
    B = NULL_DRAWS,
    covariance_structure = "blockdiag",
    cov_blocks = Omega_blocks,
    nstart = NSTART_SUP,
    seed_fit = SEED_SUP + G,
    seed_null = SEED_NULL + 100000L * G,
    iter_max = ITER_MAX,
    min_share = MIN_CLUSTER_SHARE,
    keep_null = FALSE,
    ref_draw_fun = ar1_reference
  )

  asym <- app_asymptotic_supwald(
    X = X_beta,
    cov_blocks = Omega_blocks,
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
    df = length(coef_idx) * (G - 1L),
    lower.tail = FALSE
  )

  selective_pcr <- run_akgun_okui_joint_homogeneity(
    Y = Y_pcr,
    X = X_pcr,
    G = G,
    coefficient_indices = seq_along(coef_idx),
    nstart = SELECTIVE_NSTART,
    max_iter = ITER_MAX,
    bandwidth = AO_BANDWIDTH_RULE(Tobs),
    variance_method = APP_AO_VARIANCE_METHOD,
    residual_source = APP_AO_RESIDUAL_SOURCE,
    seed = app_seed_for_G(APP_AO_SEED, G)
  )

  pw <- app_split_sample_test(
    beta_R = est_R$selected,
    beta_P = est_P$selected,
    G = G,
    nstart = NSTART_PW,
    seed = SEED_PW + G,
    iter_max = ITER_MAX,
    min_share = MIN_CLUSTER_SHARE
  )

  if (RUN_FULL_COVARIANCE_SENSITIVITY && G %in% FULL_G_GRID) {
    if (!exists("Omega_full")) Omega_full <- fc_ewc_full(full_est$scores, K_full)
    mc_full <- app_mc_supwald_test(
      X = X_beta,
      G = G,
      B = FULL_NULL_DRAWS,
      covariance_structure = "full",
      V_full = Omega_full,
      nstart = FULL_NSTART,
      seed_fit = SEED_SUP + 500000L + G,
      seed_null = SEED_NULL + 500000L + G,
      iter_max = ITER_MAX,
      min_share = MIN_CLUSTER_SHARE,
      cov_draw_fun = function() fc_wishart(Omega_full, K_full)
    )
  } else {
    mc_full <- list(statistic = NA_real_, p_value = NA_real_, cluster = NULL,
                    n_valid_null = NA_integer_)
  }

  test_rows[[length(test_rows) + 1L]] <- data.frame(
    application = "Fama-French 49 industry portfolios",
    start_date = as.character(min(panel$date)),
    end_date = as.character(max(panel$date)),
    N = length(industry_cols),
    T = nrow(panel),
    G = G,
    kmeans_nstart = NSTART_SUP,
    kmeans_iter_max = ITER_MAX,
    ao_variance_method = APP_AO_VARIANCE_METHOD,
    ao_bandwidth = AO_BANDWIDTH_RULE(Tobs),
    coefficients_clustered = paste(coef_names, collapse = ", "),
    covariance = "block-diagonal EB-AR(1) LRV of influence scores; parametric AR(1) MC reference",
    eb_rho_mean = mean(eb_fit$rho),
    eb_rho_min = min(eb_fit$rho),
    eb_rho_max = max(eb_fit$rho),
    full_covariance_ewc_K = if (RUN_FULL_COVARIANCE_SENSITIVITY) K_full else NA_integer_,
    pesaran_cd = cd_statistic,
    mean_abs_residual_correlation = mean_abs_residual_correlation,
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
    akgun_okui_selective_statistic = selective_pcr$statistic,
    akgun_okui_selective_p_value = selective_pcr$p_value,
    akgun_okui_selective_df = selective_pcr$df,
    akgun_okui_decomposition = if (!is.null(selective_pcr$decomposition)) selective_pcr$decomposition else NA_character_,
    akgun_okui_variance_dependence = if (!is.null(selective_pcr$variance_dependence)) selective_pcr$variance_dependence else NA_character_,
    akgun_okui_variance_bandwidth = if (!is.null(selective_pcr$variance_bandwidth)) selective_pcr$variance_bandwidth else NA_integer_,
    patton_weller_statistic = pw$statistic,
    patton_weller_p_value = pw$p_value,
    full_covariance_mc_statistic = mc_full$statistic,
    full_covariance_mc_p_value = mc_full$p_value,
    stringsAsFactors = FALSE
  )

  assignment_now <- data.frame(
    G = G,
    industry = industry_cols,
    asymptotic_group = if (!is.null(asym$cluster)) asym$cluster else NA_integer_,
    mc_group = mc$cluster,
    akgun_okui_group = if (!is.null(selective_pcr$cluster)) selective_pcr$cluster else NA_integer_,
    patton_weller_group = if (isTRUE(pw$valid)) pw$cluster else NA_integer_,
    alpha_annual_pct = 252 * 100 * full_est$beta[, 1L],
    sigma_annual_pct = sqrt(252) * 100 * apply(full_est$residuals, 1L, stats::sd),
    stringsAsFactors = FALSE
  )
  for (k in seq_along(coef_names)) assignment_now[[coef_names[k]]] <- full_est$selected[, k]
  assignment_rows[[length(assignment_rows) + 1L]] <- assignment_now

  center_rows[[length(center_rows) + 1L]] <- assignment_now %>%
    group_by(mc_group) %>%
    summarise(
      n = n(),
      across(all_of(coef_names), mean),
      alpha_annual_pct = mean(alpha_annual_pct),
      sigma_annual_pct = mean(sigma_annual_pct),
      .groups = "drop"
    ) %>%
    mutate(G = G, .before = 1L)

  sw_progress_tick(pb)
}
sw_progress_close(pb)

tests <- bind_rows(test_rows) %>% arrange(G)
assignments <- bind_rows(assignment_rows) %>% arrange(G, mc_group, industry)
centers <- bind_rows(center_rows) %>% arrange(G, mc_group)

sample_summary <- data.frame(
  dataset_industries = industry_name,
  dataset_factors = ff3_name,
  dataset_momentum = mom_name,
  first_date = as.character(min(panel$date)),
  last_date = as.character(max(panel$date)),
  observations = nrow(panel),
  industries = length(industry_cols),
  R_observations = nrow(R_data),
  P_observations = nrow(P_data),
  G_grid = paste(G_GRID, collapse = ", "),
  eb_rho_mean = mean(eb_fit$rho),
  full_covariance_ewc_K = K_full,
  pesaran_cd = cd_statistic,
  mean_abs_residual_correlation = mean_abs_residual_correlation,
  stringsAsFactors = FALSE
)

utils::write.csv(tests, file.path(results_dir, "ff_industry_tests.csv"), row.names = FALSE)
utils::write.csv(assignments, file.path(results_dir, "ff_industry_assignments.csv"), row.names = FALSE)
utils::write.csv(centers, file.path(results_dir, "ff_industry_group_centers.csv"), row.names = FALSE)

app_write_workbook(
  list(
    tests = tests,
    sample = sample_summary,
    implementation = app_implementation_settings(),
    group_centers = centers,
    assignments = assignments
  ),
  file.path(results_dir, "ff_industry_results.xlsx")
)

# ------------------------------------------------------------------------------
# Figures
# ------------------------------------------------------------------------------

plot_data <- tests %>%
  select(G, asymptotic_p_value, mc_p_value, akgun_okui_selective_p_value,
         patton_weller_p_value, naive_fixed_partition_p_value) %>%
  pivot_longer(-G, names_to = "method", values_to = "p_value") %>%
  mutate(
    method = recode(
      method,
      asymptotic_p_value = "Asymptotic",
      mc_p_value = "Monte Carlo",
      akgun_okui_selective_p_value = "SCI-PCR",
      patton_weller_p_value = "Patton-Weller",
      naive_fixed_partition_p_value = "Naive"
    ),
    minus_log10_p = -log10(pmax(p_value, 1e-8))
  )

p_g <- ggplot(plot_data, aes(G, minus_log10_p, linetype = method, shape = method)) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.35) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.2) +
  scale_x_continuous(breaks = G_GRID) +
  labs(x = "Number of groups", y = expression(-log[10](italic(p)))) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", legend.title = element_blank())
ggsave(file.path(results_dir, "ff_industry_pvalues_by_G.pdf"), p_g, width = 7.2, height = 4.5)

centers_report <- centers %>% filter(G == G_REPORT)
heat <- centers_report %>%
  select(mc_group, all_of(coef_names)) %>%
  pivot_longer(all_of(coef_names), names_to = "coefficient", values_to = "estimate")
p_heat <- ggplot(heat, aes(coefficient, factor(mc_group), fill = estimate)) +
  geom_tile() +
  labs(x = NULL, y = "Weighted Kmeans group", fill = "Loading") +
  theme_bw(base_size = 11)
ggsave(file.path(results_dir, "ff_industry_group_loadings_heatmap.pdf"), p_heat,
       width = 6.8, height = 4.8)

assign_report <- assignments %>% filter(G == G_REPORT) %>%
  arrange(match(industry, industry_cols))
pca <- stats::prcomp(full_est$selected, center = TRUE, scale. = TRUE)
pca_df <- data.frame(
  industry = industry_cols,
  # Group 1 is the larger group, as in the tables of the paper.
  group = factor(match(assign_report$mc_group, names(sort(-table(assign_report$mc_group))))),
  PC1 = pca$x[, 1L],
  PC2 = pca$x[, 2L],
  stringsAsFactors = FALSE
)
p_pca <- ggplot(pca_df, aes(PC1, PC2, color = group, shape = group)) +
  geom_point(size = 2) +
  labs(x = "First principal component", y = "Second principal component",
       color = "Weighted Kmeans group", shape = "Weighted Kmeans group") +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom")
if (requireNamespace("ggrepel", quietly = TRUE)) {
  p_pca <- p_pca + ggrepel::geom_text_repel(
    aes(label = industry), size = 2.8, show.legend = FALSE,
    min.segment.length = 0, max.overlaps = Inf
  )
}
# Printed width, fonts embedded.
ggsave(file.path(results_dir, "ff_industry_beta_pca.pdf"), p_pca,
       width = 6, height = 4.8, device = grDevices::cairo_pdf)

message("Fama-French industry application complete.")
message("Results written to: ", results_dir)
print(tests)
