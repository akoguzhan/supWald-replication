# ==============================================================================
# APUY selective homogeneity test (PanelKmeansInference 0.2.4)
#
# Wrapper around panel_homogeneity_test() from the installed PanelKmeansInference
# package (GitHub akoguzhan/PanelKmeansInference, tag v0.2.4; installed by
# R/install_dependencies.R). That function clusters the panel by Panel Kmeans
# (Forgy initializations), and returns
#   * pval:       the selective pairwise p-values merged by F_{homo,r};
#   * joint_pval: the joint selective test of equality of all cluster means,
# both conditional on the selected partition (conditioning = "partition") and
# with the decomposition in the metric of the estimated long-run covariance
# (metric = "xi"), which allows general covariance matrices. The p-value used
# as "SCI-PK" is chosen by APUY_HOMOGENEITY_PVALUE ("joint" by default; with
# G = 2 there is a single pair and the two coincide).
#
# Failures are not silently converted to NA: the returned object records the
# error message and any warnings, so that a run can be audited afterwards.
# ==============================================================================

.APUY_PACKAGE <- "PanelKmeansInference"

# Version and commit of the installed package, for the audit trail.
.apuy_source_info <- function() {
  d <- utils::packageDescription(.APUY_PACKAGE)
  sha <- if (!is.null(d$RemoteSha)) d$RemoteSha else NA_character_
  paste0(.APUY_PACKAGE, " ", d$Version, " (commit ", sha, ")")
}

.apuy_get_function <- function(fun) {
  if (!requireNamespace(.APUY_PACKAGE, quietly = TRUE)) return(NULL)
  ns <- asNamespace(.APUY_PACKAGE)
  if (exists(fun, envir = ns, mode = "function", inherits = FALSE)) {
    return(get(fun, envir = ns, mode = "function", inherits = FALSE))
  }
  NULL
}

# Checks that the installed package is the version used for the paper. The
# package compiles its C++ truncation-set walk on first use if Rcpp and a
# compiler are available, and otherwise uses its R implementation (same
# p-values, slower).
load_apuy_packages <- function(force = FALSE) {
  if (exists("RUN_APUY_SELECTIVE", inherits = TRUE) && !isTRUE(get("RUN_APUY_SELECTIVE", inherits = TRUE))) return(FALSE)
  if (!requireNamespace(.APUY_PACKAGE, quietly = TRUE)) {
    stop("Package ", .APUY_PACKAGE, " is not installed. Run Rscript R/install_dependencies.R.")
  }
  sw_check_pinned_package(.APUY_PACKAGE, APUY_VERSION, APUY_SHA)
  required <- c("panel_kmeans_estimation", "panel_homogeneity_test", "panel_selective_fit", "selective_test")
  missing <- required[!vapply(required, function(f) !is.null(.apuy_get_function(f)), logical(1L))]
  if (length(missing)) {
    stop("Installed ", .APUY_PACKAGE, " is missing: ", paste(missing, collapse = ", "))
  }
  TRUE
}

apuy_estimator_diagnostics <- function(seed = 91827L) {
  load_apuy_packages(force = TRUE)
  f <- .apuy_get_function("panel_kmeans_estimation")
  if (is.null(f)) stop("panel_kmeans_estimation() not found after loading APUY.")

  fml <- names(formals(f))
  required_formals <- c("Z", "id", "time", "K", "Ninit", "iter.max")
  api_ok <- all(required_formals %in% fml)

  # Functional structural check.  A static panel-Kmeans estimator must return
  # one label per unit and, at every stored Lloyd iteration, one P-vector center
  # per group.  A time-varying coefficient estimator would instead require a
  # time-indexed center/parameter object.
  set.seed(seed)
  N <- 8L; Tobs <- 6L; P <- 2L; K <- 2L
  true_g <- rep(seq_len(K), each = N / K)
  mu <- rbind(c(-1.5, 0.5), c(1.5, -0.5))
  Zarr <- array(0, dim = c(N, Tobs, P))
  for (i in seq_len(N)) for (tt in seq_len(Tobs)) {
    Zarr[i, tt, ] <- mu[true_g[i], ] + stats::rnorm(P, sd = 0.10)
  }
  Z <- matrix(NA_real_, nrow = N * Tobs, ncol = P)
  for (j in seq_len(P)) Z[, j] <- as.numeric(t(Zarr[, , j]))
  id <- rep(seq_len(N), each = Tobs)
  time <- rep(seq_len(Tobs), times = N)

  fit <- tryCatch(
    f(Z = Z, id = id, time = time, K = K, Ninit = 1L, iter.max = 5L, n_cores = 1L),
    error = function(e) e
  )
  functional_ok <- !inherits(fit, "error") && is.list(fit) &&
    length(fit$final_cluster) == N && length(fit$centers) >= 1L
  center_dims_ok <- FALSE
  if (functional_ok) {
    center_dims_ok <- all(vapply(fit$centers, function(th) {
      is.matrix(th) && identical(dim(th), c(K, P))
    }, logical(1L)))
  }

  # A looser source diagnostic is retained only for auditability; it is not the
  # sole criterion because deparse formatting can change across R versions.
  txt <- paste(deparse(body(f)), collapse = " ")
  source_static_pattern <- grepl("aggregate_matrix\\s*\\(\\s*Z\\s*,\\s*gamma_tot\\s*\\)", txt) &&
    grepl("squared_distance\\s*\\(\\s*theta\\s*,\\s*Z\\s*\\)", txt)
  has_explicit_time_center <- grepl("theta_t|theta\\s*\\[.*[,].*t|theta.*time", txt, ignore.case = TRUE)

  list(
    source_dir = .apuy_source_info(),
    api_ok = api_ok,
    functional_static_structure = functional_ok && center_dims_ok,
    source_static_pattern = source_static_pattern,
    static_group_center = api_ok && functional_ok && center_dims_ok,
    has_time_indexed_center = isTRUE(has_explicit_time_center),
    returned_labels = if (functional_ok) length(fit$final_cluster) else NA_integer_,
    expected_labels = N,
    center_dimension = if (functional_ok && length(fit$centers)) paste(dim(fit$centers[[length(fit$centers)]]), collapse = "x") else NA_character_,
    interpretation = "one time-invariant P-vector center per latent group",
    error = if (inherits(fit, "error")) conditionMessage(fit) else NA_character_
  )
}

.apuy_numeric1 <- function(x) {
  if (is.null(x) || length(x) == 0L) return(NA_real_)
  value <- suppressWarnings(as.numeric(x)[1L])
  if (!is.finite(value)) NA_real_ else value
}

.apuy_empty_result <- function(error_message = NA_character_, warnings = character()) {
  list(
    p_value = NA_real_, p_merged = NA_real_, p_joint = NA_real_,
    pairwise_pvalues = NULL, pairs = NULL,
    cluster = NULL, valid = FALSE, p_source = NA_character_,
    error_message = error_message, warnings = warnings
  )
}

.apuy_error_text <- function(x) {
  if (is.null(x) || is.null(x$error_message) || is.na(x$error_message)) return(NA_character_)
  as.character(x$error_message)[1L]
}

.apuy_warning_text <- function(x) {
  if (is.null(x) || !length(x$warnings)) return(NA_character_)
  paste(unique(x$warnings), collapse = " | ")
}

# Panel homogeneity for a scalar outcome. Y is N x T. Z is stacked unit-major
# (all T observations of unit 1, then unit 2, and so on) to match the id and
# time vectors, following the convention of the APUY Monte Carlo scripts.
run_apuy_homogeneity <- function(
    Y, G = 2L,
    ninit = APUY_NINIT,
    iter_max = APUY_ITER_MAX,
    lrv = APUY_LRV,
    lrv_par = APUY_LRV_PAR,
    pcombine_fun = APUY_PCOMBINE,
    r = APUY_R,
    seed = NULL
) {
  if (!RUN_APUY_SELECTIVE) return(.apuy_empty_result("APUY disabled"))
  if (!is.null(seed)) set.seed(seed)
  load_apuy_packages()

  Y <- as.matrix(Y)
  N <- nrow(Y)
  Tobs <- ncol(Y)
  if (N < 2L || Tobs < 2L) stop("Y must be an N x T panel matrix.")

  Z <- matrix(as.numeric(t(Y)), ncol = 1L)
  id_vec <- rep(seq_len(N), each = Tobs)
  time_vec <- rep(seq_len(Tobs), times = N)

  .apuy_call(Z, id_vec, time_vec, G, ninit, iter_max, lrv, lrv_par, pcombine_fun, r)
}

# Multivariate panel homogeneity. Zarr is N x T x q, stacked unit-major so that
# each row of the resulting matrix is one unit-period observation.
run_apuy_homogeneity_multivariate <- function(
    Zarr, G = 2L,
    ninit = APUY_NINIT,
    iter_max = APUY_ITER_MAX,
    lrv = APUY_LRV,
    lrv_par = APUY_LRV_PAR,
    pcombine_fun = APUY_PCOMBINE,
    r = APUY_R,
    seed = NULL
) {
  if (!RUN_APUY_SELECTIVE) return(.apuy_empty_result("APUY disabled"))
  if (!is.null(seed)) set.seed(seed)
  load_apuy_packages()

  d <- dim(Zarr)
  if (length(d) != 3L) stop("Zarr must be an N x T x q array.")
  N <- d[1L]; Tobs <- d[2L]; q <- d[3L]
  Z <- matrix(NA_real_, nrow = N * Tobs, ncol = q)
  for (j in seq_len(q)) Z[, j] <- as.numeric(t(Zarr[, , j, drop = TRUE]))
  id_vec <- rep(seq_len(N), each = Tobs)
  time_vec <- rep(seq_len(Tobs), times = N)

  .apuy_call(Z, id_vec, time_vec, G, ninit, iter_max, lrv, lrv_par, pcombine_fun, r)
}

# Conditional-moment variant. The tested vector stacks the outcome and its
# product with the instrument, so that homogeneity is tested for the
# conditional moment rather than the unconditional mean.
run_apuy_conditional_homogeneity <- function(
    Y, X, G = 2L, x_name = "x",
    ninit = APUY_NINIT,
    iter_max = APUY_ITER_MAX,
    lrv = APUY_LRV,
    lrv_par = APUY_LRV_PAR,
    pcombine_fun = APUY_PCOMBINE,
    r = APUY_R,
    seed = NULL
) {
  if (!RUN_APUY_SELECTIVE) return(.apuy_empty_result("APUY disabled"))
  if (!is.null(seed)) set.seed(seed)
  load_apuy_packages()

  Y <- as.matrix(Y)
  X <- as.matrix(X)
  if (!all(dim(Y) == dim(X))) stop("Y and X must have the same N x T dimensions.")
  N <- nrow(Y)
  Tobs <- ncol(Y)

  base <- as.numeric(t(Y))
  instrument <- as.numeric(t(X))
  Z <- cbind(base, base * instrument)
  colnames(Z) <- c("y", paste0("y_x_", x_name))
  id_vec <- rep(seq_len(N), each = Tobs)
  time_vec <- rep(seq_len(Tobs), times = N)

  .apuy_call(Z, id_vec, time_vec, G, ninit, iter_max, lrv, lrv_par, pcombine_fun, r)
}

.apuy_call <- function(Z, id_vec, time_vec, G, ninit, iter_max,
                       lrv, lrv_par, pcombine_fun, r,
                       metric = APUY_METRIC, conditioning = APUY_CONDITIONING,
                       init_type = APUY_INIT_TYPE, pvalue = APUY_HOMOGENEITY_PVALUE) {
  pvalue <- match.arg(pvalue, c("joint", "merged"))
  fun <- .apuy_get_function("panel_homogeneity_test")
  caught_warnings <- character()
  err <- NA_character_
  ans <- tryCatch(
    withCallingHandlers(
      fun(
        Z = Z, id = id_vec, time = time_vec,
        K = as.integer(G),
        Ninit = as.integer(ninit),
        iter.max = as.integer(iter_max),
        lrv = lrv,
        lrv_par = lrv_par,
        pcombine_fun = pcombine_fun,
        r = r,
        n_cores = 1L,
        metric = metric,
        conditioning = conditioning,
        init_type = init_type
      ),
      warning = function(w) {
        caught_warnings <<- c(caught_warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) {
      err <<- conditionMessage(e)
      NULL
    }
  )

  if (is.null(ans)) {
    return(.apuy_empty_result(err, unique(caught_warnings)))
  }
  p_merged <- .apuy_numeric1(ans$pval)
  p_joint <- .apuy_numeric1(ans$joint_pval)
  p <- if (pvalue == "joint") p_joint else p_merged
  out <- list(
    p_value = p,
    p_merged = p_merged,
    p_joint = p_joint,
    pairwise_pvalues = ans$pairwise_pvalues,
    pairs = ans$pairs,
    cluster = ans$clustering,
    B = ans$B,
    valid = is.finite(p),
    p_source = paste0("panel_homogeneity_test (", pvalue, ", metric = ", metric,
                      ", conditioning = ", conditioning, ")"),
    error_message = err,
    warnings = unique(caught_warnings)
  )
  if (!out$valid && !isTRUE(getOption("supwald.apuy.warned", FALSE))) {
    warning("APUY homogeneity p-value unavailable.")
    options(supwald.apuy.warned = TRUE)
  }
  out
}

# Small self-test used before a long run: confirms the entry point is reachable
# and that a strongly separated panel produces a small p-value.
apuy_self_test <- function(N = 40L, Tobs = 60L, G = 2L, seed = 1L) {
  set.seed(seed)
  Y <- matrix(rnorm(N * Tobs), N, Tobs)
  Y[seq_len(N / 2), ] <- Y[seq_len(N / 2), ] + 3
  res <- run_apuy_homogeneity(Y, G = G)
  message(sprintf(
    "APUY self-test: p = %.4g | valid = %s | package = %s",
    res$p_value, res$valid, .apuy_source_info()
  ))
  invisible(res)
}
