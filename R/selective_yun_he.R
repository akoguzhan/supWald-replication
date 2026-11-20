# ==============================================================================
# Yun and He (2024): selective inference for multiple pairs after K-means
# Global comparator uses choice_of_V = "all", i.e. all selected pairs.
# The complete one-start Lloyd path is retained because it is part of the
# conditioning event used by their code.
# ==============================================================================

# The Yun-He source loader uses the project cache/download helpers. Source them
# defensively so this wrapper also works when it is called from a focused
# standalone simulation launcher rather than from the full project driver.
if (!exists("valid_cached_file", mode = "function") ||
    !exists("download_if_missing", mode = "function")) {
  if (!exists("sw_path", mode = "function")) {
    stop("sw_path() is not defined. Source R/00_config.R before selective_yun_he.R.")
  }
  source(sw_path("R", "data_utils.R"))
}

source_if_needed <- function(path) {
  if (!file.exists(path)) stop("Missing source file: ", path)
  sys.source(path, envir = .GlobalEnv)
}

yh_required_files <- function() {
  c("functions_helper.R", "functions_trunc.R", "functions_settings.R", "functions_pval.R")
}

download_yun_he_code <- function(
    repository = YH_REPOSITORY,
    ref = YH_REF,
    cache_dir = YH_CACHE_DIR
) {
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  filenames <- yh_required_files()
  base_url <- paste0(
    "https://raw.githubusercontent.com/", repository, "/", ref,
    "/Proposed_methods/"
  )
  local_files <- file.path(cache_dir, filenames)
  for (j in seq_along(filenames)) {
    download_if_missing(
      paste0(base_url, filenames[j]),
      local_files[j],
      label = paste0("Yun-He source: ", filenames[j]),
      quiet = TRUE
    )
  }
  local_files
}

source_yun_he_code <- function(local_dir = YH_LOCAL_PROPOSED_METHODS) {
  filenames <- yh_required_files()
  if (nzchar(local_dir)) {
    files <- file.path(local_dir, filenames)
    if (!all(vapply(files, valid_cached_file, logical(1)))) {
      stop("Yun-He source directory is incomplete: ", local_dir)
    }
  } else {
    files <- download_yun_he_code()
  }

  # Dependencies used by the authors' Proposed_methods code. bazar is no
  # longer reliably available from CRAN for current R versions, so do not send
  # it through install.packages(). Install it directly from its GitHub source
  # before KmeansInference when it is missing.
  ensure_cran_packages(c("MASS", "intervals", "pracma", "corpcor"))

  if (!requireNamespace("bazar", quietly = TRUE)) {
    ensure_cran_packages("remotes")
    remotes::install_github(
      "paulponcet/bazar",
      upgrade = "never",
      dependencies = FALSE,
      quiet = TRUE
    )
    if (!requireNamespace("bazar", quietly = TRUE)) {
      stop("Package 'bazar' is required by the Yun-He dependency stack, but its GitHub installation failed.")
    }
  }

  if (!requireNamespace("KmeansInference", quietly = TRUE)) {
    ensure_github_package("KmeansInference", "yiqunchen/KmeansInference")
  }

  for (f in files) source_if_needed(f)
  if (!exists("fun_p_sigma", mode = "function")) {
    stop("fun_p_sigma() was not found after sourcing Yun-He Proposed_methods.")
  }
  invisible(files)
}

# Run exactly the Kmeans routine used by Yun and He. Their Proposed_methods
# code expects the object returned by KmeansInference::kmeans_estimation().
yh_kmeans_estimation <- function(X, G, iter_max = YH_ITER_MAX, seed = SEED_YUN_HE) {
  X <- as.matrix(X)
  if (G < 2L || G >= nrow(X)) stop("Invalid number of clusters for Yun-He test.")
  if (!requireNamespace("KmeansInference", quietly = TRUE)) {
    source_yun_he_code()
  }

  # The current comparator experiment has q = 2, for which the authors' routine
  # is used literally. The fallback below only handles the q = 1 drop-dimension
  # corner case while reproducing their Lloyd loop and stopping rule.
  if (ncol(X) > 1L) {
    return(KmeansInference::kmeans_estimation(
      X = X, k = as.integer(G), iter.max = as.integer(iter_max), seed = as.integer(seed)
    ))
  }

  fast_dist_compute <- function(x, y) {
    x <- as.matrix(x); y <- as.matrix(y)
    outer(rowSums(x^2), rowSums(y^2), "+") - tcrossprod(x, 2 * y)
  }
  set.seed(seed)
  n <- nrow(X); q <- ncol(X)
  iter_T <- 0L
  cluster_assign_list <- vector("list", iter_max)
  centroid_list <- vector("list", iter_max)
  objective_value <- vector("list", iter_max)
  initial_sample <- sample(seq_len(n), G, replace = FALSE)
  current_centroid <- X[initial_sample, , drop = FALSE]
  distance_matrix <- fast_dist_compute(current_centroid, X)
  current_cluster <- apply(distance_matrix, 2L, which.min)
  iter_T <- iter_T + 1L
  centroid_list[[iter_T]] <- current_centroid
  cluster_assign_list[[iter_T]] <- current_cluster
  curr_objective_value <- sum(apply(distance_matrix, 2L, min))
  objective_value[[iter_T]] <- curr_objective_value
  same_cluster <- FALSE
  while ((iter_T <= iter_max) && !same_cluster) {
    for (current_k in seq_len(G)) {
      X_current <- X[current_cluster == current_k, , drop = FALSE]
      if (!nrow(X_current)) stop("Empty cluster in Yun-He Lloyd path.")
      current_centroid[current_k, ] <- colMeans(X_current)
    }
    distance_matrix <- fast_dist_compute(current_centroid, X)
    current_cluster <- apply(distance_matrix, 2L, which.min)
    iter_T <- iter_T + 1L
    centroid_list[[iter_T]] <- current_centroid
    cluster_assign_list[[iter_T]] <- current_cluster
    same_cluster <- all(current_cluster == cluster_assign_list[[iter_T - 1L]])
    curr_objective_value <- sum(apply(distance_matrix, 2L, min))
    objective_value[[iter_T]] <- curr_objective_value
  }
  list(
    cluster = cluster_assign_list,
    centers = centroid_list,
    objective = objective_value,
    iter = iter_T,
    final_cluster = cluster_assign_list[[iter_T]],
    random_init_obs = initial_sample
  )
}

run_yun_he_multiple_pairs <- function(
    X, G = 2L, sigma2 = 1,
    seed = SEED_YUN_HE,
    iter_max = YH_ITER_MAX
) {
  if (!exists("fun_p_sigma", mode = "function")) source_yun_he_code()

  fit <- tryCatch(
    yh_kmeans_estimation(X, G, iter_max = iter_max, seed = seed),
    error = function(e) e
  )
  if (inherits(fit, "error")) {
    return(list(p_value = NA_real_, valid = FALSE, error = conditionMessage(fit), cluster = NULL))
  }

  cluster <- as.integer(fit$cluster[[fit$iter]])
  if (!cluster_is_admissible(cluster, G, min_share = 0)) {
    return(list(p_value = NA_real_, cluster = cluster, fit = fit, valid = FALSE,
                error = "Kmeans did not return all requested clusters."))
  }

  ans <- tryCatch(
    fun_p_sigma(
      X = as.matrix(X),
      res_Kmeans = fit,
      ss = sigma2,
      choice_of_V = "all",
      set_V = NULL
    ),
    error = function(e) e
  )
  if (inherits(ans, "error")) {
    return(list(p_value = NA_real_, cluster = cluster, fit = fit, valid = FALSE,
                error = conditionMessage(ans)))
  }

  p <- suppressWarnings(as.numeric(ans)[1L])
  if (!is.finite(p) || p < -1e-8 || p > 1 + 1e-8) {
    return(list(p_value = NA_real_, cluster = cluster, fit = fit, valid = FALSE,
                error = "fun_p_sigma() did not return a finite p-value in [0,1]."))
  }
  p <- min(max(p, 0), 1)
  list(
    p_value = p,
    cluster = cluster,
    fit = fit,
    valid = TRUE,
    error = NA_character_,
    hypothesis = "all selected cluster pairs"
  )
}

yun_he_self_test <- function(seed = 9182L) {
  set.seed(seed)
  X <- matrix(stats::rnorm(80L * 2L), 80L, 2L)
  ans <- run_yun_he_multiple_pairs(X, G = 2L, sigma2 = 1, seed = seed)
  if (!isTRUE(ans$valid) || !is.finite(ans$p_value)) {
    stop("Yun-He self-test failed: ", ifelse(is.null(ans$error), "unknown error", ans$error))
  }
  message(sprintf("Yun-He self-test: p = %.4f | valid = TRUE", ans$p_value))
  invisible(ans)
}

# Backwards-compatible name used by the earlier simulation scripts.
run_yun_he_selective <- run_yun_he_multiple_pairs
