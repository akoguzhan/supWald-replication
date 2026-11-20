# ==============================================================================
# Akgun-Okui selective joint homogeneity test for grouped regressions.
#
# Wrapper around perform_pcr_test() from the installed ClusterwiseInference
# package (GitHub akoguzhan/ClusterwiseInference, tag v0.3.0; installed by
# R/install_dependencies.R), which contains the general-covariance
# decomposition. The package is attached so that its functions are found by
# name, in the main process and in the parallel workers.
# ==============================================================================

.AO_PACKAGE <- "ClusterwiseInference"

.ao_required_functions <- c(
  "perform_pcr_test",
  "panel_clusterwise_regression",
  "estimate_group_variance_pcr_dk",
  "cw_variance_method_to_dependence",
  "cw_resolve_bandwidth",
  "cw_naive_test_given_fit",
  "cw_selective_test_given_fit",
  "cw_stack_alpha",
  "cw_general_direction"
)

# Version and commit of the installed package, for the audit trail.
.ao_source_info <- function() {
  d <- utils::packageDescription(.AO_PACKAGE)
  sha <- if (!is.null(d$RemoteSha)) d$RemoteSha else NA_character_
  paste0(.AO_PACKAGE, " ", d$Version, " (commit ", sha, ")")
}

.ao_loaded_here <- function() {
  paste0("package:", .AO_PACKAGE) %in% search() &&
    all(vapply(.ao_required_functions, exists, logical(1L), mode = "function", inherits = TRUE))
}

load_selective_pcr_module <- function(force = FALSE) {
  if (!force && .ao_loaded_here()) return(invisible(TRUE))
  if (!requireNamespace(.AO_PACKAGE, quietly = TRUE)) {
    stop("Package ", .AO_PACKAGE, " is not installed. Run Rscript R/install_dependencies.R.")
  }
  sw_check_pinned_package(.AO_PACKAGE, AO_VERSION, AO_SHA)
  suppressPackageStartupMessages(library(.AO_PACKAGE, character.only = TRUE))
  missing_fun <- .ao_required_functions[!vapply(.ao_required_functions, exists, logical(1L), mode = "function", inherits = TRUE)]
  if (length(missing_fun)) stop("Installed ", .AO_PACKAGE, " is missing: ", paste(missing_fun, collapse = ", "))
  options(supwald.ao.function.dir = .ao_source_info())
  invisible(TRUE)
}

ao_validate_variance_api <- function() {
  if (!.ao_loaded_here()) load_selective_pcr_module()
  required_args <- c("Y", "X", "assignments", "R", "bandwidth", "dependence", "residual_source")
  have_args <- names(formals(estimate_group_variance_pcr_dk))
  missing_args <- setdiff(required_args, have_args)
  if (length(missing_args)) stop("The installed ClusterwiseInference does not contain the expected new PCR DK API. Missing arguments: ", paste(missing_args, collapse = ", "))
  if (!identical(cw_variance_method_to_dependence("independent"), "independent")) stop("Akgun-Okui variance mapping failed for 'independent'.")
  if (!identical(cw_variance_method_to_dependence("cluster"), "cluster")) stop("Akgun-Okui variance mapping failed for 'cluster'.")
  if (!identical(as.integer(cw_resolve_bandwidth(100L, bandwidth = 7L, dependence = "independent")), 0L)) stop("The independent-score covariance should force bandwidth zero.")
  list(
    source_dir = .ao_source_info(),
    iid_variance_method = "independent",
    iid_dependence = cw_variance_method_to_dependence("independent"),
    iid_bandwidth = cw_resolve_bandwidth(100L, bandwidth = 7L, dependence = "independent"),
    dk_variance_method = "cluster",
    dk_dependence = cw_variance_method_to_dependence("cluster"),
    dk_example_bandwidth = cw_resolve_bandwidth(100L, bandwidth = 4L, dependence = "cluster")
  )
}

make_joint_homogeneity_R <- function(G, K, coefficient_indices = seq_len(K)) {
  coefficient_indices <- as.integer(coefficient_indices)
  if (any(coefficient_indices < 1L | coefficient_indices > K)) stop("coefficient_indices are outside 1:K.")
  r <- (G - 1L) * length(coefficient_indices)
  R <- matrix(0, nrow = r, ncol = G * K)
  rr <- 1L
  for (g in 2:G) {
    for (k in coefficient_indices) {
      R[rr, k] <- -1
      R[rr, (g - 1L) * K + k] <- 1
      rr <- rr + 1L
    }
  }
  R
}

run_akgun_okui_joint_homogeneity <- function(
    Y, X, G,
    coefficient_indices = seq_len(dim(X)[3L]),
    nstart = SELECTIVE_PCR_NSTART,
    max_iter = ITER_MAX,
    bandwidth = SELECTIVE_PCR_BANDWIDTH_RULE(ncol(Y)),
    variance_method = SELECTIVE_PCR_VARIANCE_METHOD,
    residual_source = SELECTIVE_PCR_RESIDUAL_SOURCE,
    seed = SEED_SELECTIVE_PCR,
    ridge = RIDGE,
    decomposition = SELECTIVE_PCR_DECOMPOSITION
) {
  K <- dim(X)[3L]
  if (!RUN_AKGUN_OKUI_SELECTIVE) {
    return(list(p_value = NA_real_, statistic = NA_real_, naive_p_value = NA_real_, naive_statistic = NA_real_, df = (G - 1L) * length(coefficient_indices), cluster = NULL, valid = FALSE))
  }
  R <- make_joint_homogeneity_R(G, K, coefficient_indices)
  rvec <- rep(0, nrow(R))
  if (!.ao_loaded_here()) {
    load_error <- tryCatch({ load_selective_pcr_module(); NULL }, error = function(e) conditionMessage(e))
    if (!is.null(load_error)) return(list(p_value = NA_real_, statistic = NA_real_, naive_p_value = NA_real_, naive_statistic = NA_real_, df = nrow(R), cluster = NULL, valid = FALSE, error = load_error))
  }
  Y <- as.matrix(Y)
  set.seed(seed)
  tryCatch({
    fit <- perform_pcr_test(
      Y = Y, X = X, G = G, R = R, rvec = rvec,
      max_iter = max_iter, nstart = nstart,
      variance_method = variance_method,
      init = "random",
      bandwidth = bandwidth,
      residual_source = residual_source,
      ridge = ridge,
      decomposition = decomposition
    )
    naive <- cw_naive_test_given_fit(R = R, rvec = rvec, alpha_hat = fit$alpha_hat, Sigma_hat = fit$Sigma_hat, ridge = ridge)
    p <- as.numeric(fit$p.value)[1L]
    vd <- fit$variance_details
    Sigma_R <- tryCatch(R %*% fit$Sigma_hat %*% t(R), error = function(e) NULL)
    min_eig <- if (!is.null(Sigma_R) && all(is.finite(Sigma_R))) min(eigen((Sigma_R + t(Sigma_R)) / 2, symmetric = TRUE, only.values = TRUE)$values) else NA_real_
    list(
      p_value = p,
      statistic = as.numeric(fit$statistic)[1L],
      naive_p_value = as.numeric(naive$p.value)[1L],
      naive_statistic = as.numeric(naive$statistic)[1L],
      cluster = fit$assignments,
      alphas = fit$alpha_mat,
      Sigma_hat = fit$Sigma_hat,
      R = R,
      df = nrow(R),
      truncation = fit$truncation,
      variance_method = fit$variance_method,
      decomposition = if (!is.null(fit$decomposition_metric)) fit$decomposition_metric else NA_character_,
      omega_discrepancy = if (!is.null(fit$decomposition$Omega_discrepancy)) fit$decomposition$Omega_discrepancy else NA_real_,
      variance_dependence = if (!is.null(vd$dependence)) as.character(vd$dependence)[1L] else NA_character_,
      variance_bandwidth = if (!is.null(vd$bandwidth)) as.integer(vd$bandwidth)[1L] else NA_integer_,
      variance_residual_source = if (!is.null(vd$residual_source)) as.character(vd$residual_source)[1L] else residual_source,
      sigma_R_min_eigenvalue = min_eig,
      ao_source_dir = .ao_source_info(),
      valid = is.finite(p),
      hypothesis = "joint equality of group-specific regression coefficients"
    )
  }, error = function(e) {
    warning("Akgun-Okui selective PCR test failed: ", conditionMessage(e))
    list(p_value = NA_real_, statistic = NA_real_, naive_p_value = NA_real_, naive_statistic = NA_real_, df = nrow(R), cluster = NULL, valid = FALSE, error = conditionMessage(e))
  })
}

location_panel_to_pcr <- function(Y) {
  Y <- as.matrix(Y)
  N <- nrow(Y); Tobs <- ncol(Y)
  X <- array(1, dim = c(N, Tobs, 1L), dimnames = list(NULL, NULL, "intercept"))
  list(Y = Y, X = X)
}

ar1_panel_to_pcr <- function(Y, include_intercept = TRUE) {
  Y <- as.matrix(Y)
  N <- nrow(Y); Tobs <- ncol(Y) - 1L
  Yreg <- Y[, 2L:(Tobs + 1L), drop = FALSE]
  lagY <- Y[, 1L:Tobs, drop = FALSE]
  if (include_intercept) {
    X <- array(NA_real_, dim = c(N, Tobs, 2L), dimnames = list(NULL, NULL, c("intercept", "lag_y")))
    X[, , 1L] <- 1
    X[, , 2L] <- lagY
  } else {
    Yreg <- Yreg - rowMeans(Yreg)
    lagY <- lagY - rowMeans(lagY)
    X <- array(lagY, dim = c(N, Tobs, 1L), dimnames = list(NULL, NULL, "lag_y"))
  }
  list(Y = Yreg, X = X)
}
