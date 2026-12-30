# ==============================================================================
# Second-order (Edgeworth-type) correction of the asymptotic critical values.
#
# For the centered statistic S_n = sqrt(n) (W_n / n - kappa), the finite-n
# quantile satisfies q_{1-a}(S_n) = c(a) + b(a) / sqrt(n) + o(n^{-1/2}), where
# c(a) is the first-order critical value. The constants b_{q,G}(a) are
# estimated once by "Critical Values/edgeworth_constants.R" in the pivotal
# Gaussian case (common known covariance) and stored in
# Critical Values/Results/edgeworth_constants.csv. The corrected test rejects
# when S_n > c(a) + b(a) / sqrt(n). For AS-H the pivotal constant of the same
# (q, G) is used.
#
# P-values. b(a) is tabulated on a grid of levels; the corrected p-value is the
# smallest grid level at which the corrected test rejects (so the decision at
# every grid level, in particular 1%, 5% and 10%, is exact), and above the grid
# the first-order p-value of S_n - b(a_max) / sqrt(n).
# ==============================================================================

EW_FILE <- sw_path("Critical Values", "Results", "edgeworth_constants.csv")
.ew_cache <- new.env(parent = emptyenv())

ew_constants <- function(file = EW_FILE) {
  if (exists("tab", envir = .ew_cache, inherits = FALSE)) return(get("tab", envir = .ew_cache))
  if (!file.exists(file)) {
    stop("Edgeworth constants not found: run Rscript \"Critical Values/edgeworth_constants.R\" first (", file, ").")
  }
  tab <- utils::read.csv(file, stringsAsFactors = FALSE)
  assign("tab", tab, envir = .ew_cache)
  tab
}

# Grid of levels and constants b(a) for (q, G).
ew_b <- function(q, G) {
  tab <- ew_constants()
  z <- tab[tab$q == q & tab$G == G, , drop = FALSE]
  if (!nrow(z)) stop("No Edgeworth constants for (q, G) = (", q, ", ", G, ").")
  z <- z[order(z$alpha), ]
  list(alpha = z$alpha, b = z$b)
}

# Corrected p-value. S: statistic; n: number of units; quant: function(a)
# returning the first-order critical value c(a); pfun: function(s) returning
# the first-order p-value P(limit >= s).
ew_pvalue <- function(S, n, q, G, quant, pfun) {
  if (!is.finite(S)) return(NA_real_)
  e <- ew_b(q, G)
  cv <- vapply(e$alpha, quant, numeric(1L)) + e$b / sqrt(n)
  rej <- which(S > cv)
  if (length(rej)) return(min(e$alpha[rej]))
  max(pfun(S - e$b[length(e$b)] / sqrt(n)), max(e$alpha) + 1e-12)
}

# Convenience wrappers: reference given by simulated draws, or normal (q = 1).
ew_pvalue_draws <- function(S, n, q, G, draws) {
  ew_pvalue(S, n, q, G,
            quant = function(a) as.numeric(stats::quantile(draws, 1 - a, type = 8, names = FALSE)),
            pfun = function(s) mc_pvalue(s, draws))
}
ew_pvalue_normal <- function(S, n, G, sd) {
  ew_pvalue(S, n, 1L, G,
            quant = function(a) stats::qnorm(1 - a) * sd,
            pfun = function(s) stats::pnorm(s / sd, lower.tail = FALSE))
}
