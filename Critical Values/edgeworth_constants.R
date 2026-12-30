# ==============================================================================
# Second-order (Edgeworth-type) constants b_{q,G}(alpha) of the pivotal test.
#
# Under the pivotal Gaussian null (X_i ~ N(0, I_q), known covariance), the
# finite-n quantile of S_n = sqrt(n) (W_n / n - kappa_{q,G}) is
#   q_{1-a}(S_n) = c_{q,G}(a) + b_{q,G}(a) / sqrt(n) + o(n^{-1/2}).
# For each (q, G) and n in N_GRID this script simulates S_n, computes
#   b_n(a) = sqrt(n) {q_{1-a}(S_n) - c_{q,G}(a)}
# on a grid of levels a, and reports b(a) as the average of b_n(a) over the
# sample sizes in N_FIT. It also reports b_n(a) by n, so that the constancy of
# the gap in n can be checked.
#
# (q, G): (1, 2), (1, 3), (1, 4), (1, 5)  [exact normal limit, exact 1-d Kmeans]
#         (2, 2)                          [as_common_g2_reference()]
#         (2, 3)                          [as_common_q2g3_reference()]
# c_{q,G}(a) uses the same reference laws as the tests, so the corrected
# critical value c(a) + b(a)/sqrt(n) is internally consistent.
#
# Run from the project root (before the simulations):
#   Rscript "Critical Values/edgeworth_constants.R"
# Settings: SUPWALD_MODE (paper / pilot / quick) sets the replications per
# (q, G, n): 20000 / 5000 / 1000; override with SUPWALD_EW_REPS.
# SUPWALD_EW_NSTART: Kmeans starts for q >= 2 (default 20).
# Output: Critical Values/Results/edgeworth_constants.csv (q, G, alpha, b, se)
#         Critical Values/Results/edgeworth_constants_by_n.csv
# ==============================================================================

if (!requireNamespace("here", quietly = TRUE)) install.packages("here", repos = "https://cloud.r-project.org")
ROOT <- normalizePath(here::here(), winslash = "/", mustWork = TRUE)
Sys.setenv(SUPWALD_PROJECT_ROOT = ROOT)
source(file.path(ROOT, "R", "00_config.R"))
source(sw_path("R", "packages.R"))
source(sw_path("R", "core_utils.R"))
source(sw_path("R", "progress_utils.R"))
source(sw_path("R", "parallel_utils.R"))
source(sw_path("R", "asymptotic_tests.R"))
sw_prepare_parallel(); sw_parallel_status()

EW_REPS <- as.integer(Sys.getenv("SUPWALD_EW_REPS", unset = c(paper = "20000", pilot = "5000", quick = "1000")[[MODE]]))
EW_NSTART <- as.integer(Sys.getenv("SUPWALD_EW_NSTART", unset = "20"))
N_GRID <- c(30L, 60L, 120L, 240L, 480L)
N_FIT <- c(60L, 120L, 240L, 480L)
ALPHAS <- seq(0.01, 0.20, by = 0.01)
SPECS <- data.frame(q = c(1L, 1L, 1L, 1L, 2L, 2L), G = c(2L, 3L, 4L, 5L, 2L, 3L))
BLOCK <- 1000L
SEED_EW <- 20261215L
OUT_DIR <- sw_path("Critical Values", "Results")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

reference <- function(q, G) {
  if (q == 1L) { r <- as_scalar_reference(G); return(list(kappa = r$kappa, quant = function(a) stats::qnorm(1 - a) * r$sd)) }
  r <- if (G == 2L) as_common_g2_reference() else if (G == 3L) as_common_q2g3_reference(gp_draws = sw_by_mode(400000L, 400000L, 20000L)) else stop("unsupported (q, G)")
  list(kappa = r$kappa, quant = function(a) as.numeric(stats::quantile(r$draws, 1 - a, type = 8, names = FALSE)))
}
REFS <- lapply(seq_len(nrow(SPECS)), function(k) reference(SPECS$q[k], SPECS$G[k]))

W_stat <- function(X, G) {
  if (ncol(X) == 1L) return(as_global_kmeans_1d(X[, 1L], G)$W)
  fit <- run_multistart_kmeans(X, G, nstart = EW_NSTART, seed = SEED_SUP, iter_max = ITER_MAX)
  if (inherits(fit, "kmeans_error")) NA_real_ else between_ss(X, fit$cluster)
}

units <- expand.grid(block = seq_len(ceiling(EW_REPS / BLOCK)), n = N_GRID, spec = seq_len(nrow(SPECS)), KEEP.OUT.ATTRS = FALSE)
res <- sw_parallel_lapply(
  as.list(seq_len(nrow(units))),
  function(ii) {
    u <- units[ii, ]; q <- SPECS$q[u$spec]; G <- SPECS$G[u$spec]; n <- u$n
    reps <- ((u$block - 1L) * BLOCK + 1L):min(u$block * BLOCK, EW_REPS)
    vapply(reps, function(r) {
      set.seed(SEED_EW + 10000000L * u$spec + 100000L * match(n, N_GRID) + r)
      W_stat(matrix(stats::rnorm(n * q), n, q), G)
    }, numeric(1L))
  },
  label = paste0("Edgeworth constants (", MODE, ")"),
  checkpoint_dir = sw_checkpoint_dir("edgeworth_constants", settings = list(reps = EW_REPS, ns = EW_NSTART, n = N_GRID,
                                                                            block = BLOCK, specs = paste(SPECS$q, SPECS$G)),
                                     root = OUT_DIR)
)

by_n <- list()
for (k in seq_len(nrow(SPECS))) for (n in N_GRID) {
  idx <- which(units$spec == k & units$n == n)
  W <- unlist(res[idx]); W <- W[is.finite(W)]
  S <- sqrt(n) * (W / n - REFS[[k]]$kappa)
  qS <- stats::quantile(S, 1 - ALPHAS, type = 8, names = FALSE)
  cA <- vapply(ALPHAS, REFS[[k]]$quant, numeric(1L))
  by_n[[length(by_n) + 1L]] <- data.frame(q = SPECS$q[k], G = SPECS$G[k], n = n, alpha = ALPHAS,
                                          quantile_Sn = qS, c = cA, b_n = sqrt(n) * (qS - cA), reps = length(S))
}
by_n <- do.call(rbind, by_n)
fit <- by_n[by_n$n %in% N_FIT, ]
const <- stats::aggregate(b_n ~ q + G + alpha, data = fit, FUN = mean)
names(const)[names(const) == "b_n"] <- "b"
const$sd_over_n <- stats::aggregate(b_n ~ q + G + alpha, data = fit, FUN = stats::sd)$b_n
const$c <- stats::aggregate(c ~ q + G + alpha, data = fit, FUN = mean)$c
const <- const[order(const$q, const$G, const$alpha), ]
const$mode <- MODE
utils::write.csv(const, file.path(OUT_DIR, "edgeworth_constants.csv"), row.names = FALSE)
utils::write.csv(by_n, file.path(OUT_DIR, "edgeworth_constants_by_n.csv"), row.names = FALSE)
print(const[abs(const$alpha - 0.05) < 1e-9 | abs(const$alpha - 0.10) < 1e-9 | abs(const$alpha - 0.01) < 1e-9, ], digits = 3, row.names = FALSE)
message("Edgeworth constants written to ", OUT_DIR)
