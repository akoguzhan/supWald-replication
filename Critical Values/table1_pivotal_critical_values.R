# ==============================================================================
# Table S.1 of the supplement: centering constants and critical values of the pivotal
# test for (q,G) in {(1,2),(1,3),(1,4),(2,2),(2,3),(3,2)}.
#
# Run from the project root:
#   Rscript "Critical Values/table1_pivotal_critical_values.R"
#
# Settings follow the notes of Table S.1:
#   q = 1        : exact. c = z_{1-alpha} * sd(phi_{c*}(xi)), c* the Lloyd-Max
#                  quantizer of N(0,1) (Proposition 4(ii)); no simulation.
#   G = 2, q = 2 : maximum of the Gaussian process with covariance (23) over
#                  720 equally spaced directions of the half circle,
#                  10^6 draws.
#   G = 2, q = 3 : 3,000 directions of the sphere (coordinate axes first,
#                  the rest uniform), 4 x 10^5 draws.
#   q = 2, G = 3 : centered equilateral triangle with circumradius
#                  3 sqrt(3)/(2 sqrt(2 pi)) = 1.0365, which numerical optimization
#                  identifies as the optimal three-point quantizer of N(0, I_2);
#                  240 rotations over [0, 2*pi/3), covariance in closed form up to
#                  a one-dimensional integral, 4 x 10^5 draws.
#
# Output: Critical Values/Results/table1_pivotal_critical_values.csv and
#         Critical Values/Results/table1_pivotal_critical_values_rows.tex
#
# SUPWALD_TABLE1_DRAW_SCALE (default 1) multiplies every number of draws; use,
# e.g., 0.01 for a quick check that the script runs.
# ==============================================================================

if (!requireNamespace("here", quietly = TRUE)) install.packages("here", repos = "https://cloud.r-project.org")
ROOT <- normalizePath(here::here(), winslash = "/", mustWork = TRUE)
Sys.setenv(SUPWALD_PROJECT_ROOT = ROOT)
CV_DIR <- file.path(ROOT, "Critical Values")

source(file.path(ROOT, "R", "00_config.R"))
source(file.path(ROOT, "R", "core_utils.R"))
source(file.path(ROOT, "R", "asymptotic_tests.R"))

LEVELS <- c(0.90, 0.95, 0.99)
SCALE <- as.numeric(Sys.getenv("SUPWALD_TABLE1_DRAW_SCALE", unset = "1"))
if (!is.finite(SCALE) || SCALE <= 0) stop("SUPWALD_TABLE1_DRAW_SCALE must be positive.")
draws <- function(n) max(1000L, as.integer(round(n * SCALE)))
SEED <- 20261020L

gp_quantiles <- function(K, n, seed) {
  sim <- as_simulate_gaussian_max(K, nsim = draws(n), seed = seed, chunk = 1000L)
  stats::quantile(sim, probs = LEVELS, type = 8, names = FALSE)
}

g2_kernel_from_directions <- function(U) {
  rho <- tcrossprod(U)
  rho[] <- pmax(-1, pmin(1, rho))
  K <- 16 / pi^2 * (sqrt(1 - rho^2) + rho * asin(rho) - 1)   # eq. (23)
  (K + t(K)) / 2
}

rows <- list()

# ---- q = 1: exact normal limits ---------------------------------------------
for (G in 2:4) {
  ref <- as_scalar_reference(G)
  rows[[length(rows) + 1L]] <- data.frame(
    q = 1L, G = G, kappa = ref$kappa,
    c90 = stats::qnorm(0.90) * ref$sd, c95 = stats::qnorm(0.95) * ref$sd, c99 = stats::qnorm(0.99) * ref$sd,
    grid = NA_integer_, draws = NA_integer_, method = "exact (Lloyd-Max quantizer)"
  )
}

# ---- G = 2, q = 2 and q = 3 -------------------------------------------------
for (spec in list(c(q = 2, M = 720, n = 1e6), c(q = 3, M = 3000, n = 4e5))) {
  q <- as.integer(spec["q"]); M <- as.integer(spec["M"])
  if (q == 2L) {
    aa <- seq(0, pi, length.out = M + 1L)[-(M + 1L)]
    U <- cbind(cos(aa), sin(aa))
  } else {
    set.seed(SEED + q)
    U <- matrix(stats::rnorm(M * q), M, q)
    U[seq_len(q), ] <- diag(q)
    U <- U / sqrt(rowSums(U^2))
  }
  qs <- gp_quantiles(g2_kernel_from_directions(U), spec["n"], SEED + 10L * q)
  rows[[length(rows) + 1L]] <- data.frame(
    q = q, G = 2L, kappa = 2 / pi, c90 = qs[1], c95 = qs[2], c99 = qs[3],
    grid = M, draws = draws(spec["n"]), method = "antipodal geometry (Proposition 3(i))"
  )
}

# ---- q = 2, G = 3: equilateral triangle -------------------------------------
# Write z = rho (cos psi, sin psi), with rho ~ chi_2 independent of psi ~ U(0, 2 pi).
# For the triangle with circumradius r rotated by theta,
#   phi_theta(z) = 2 r rho m_theta(psi) - r^2,  m_theta(psi) = max_g cos(psi - theta - 2 pi g / 3).
# E rho = sqrt(pi/2), E rho^2 = 2 and E m = 3 sqrt(3) / (2 pi), so the optimal radius is
# r* = E(rho) E(m) = 3 sqrt(3) / (2 sqrt(2 pi)) = 1.0365, kappa = r*^2 = 27 / (8 pi) = 1.0743, and
#   Cov(phi_a, phi_b) = 4 r^2 {2 E(m_a m_b) - (pi/2) (E m)^2},
# with E(m_a m_b) computed on a fine grid of psi (the integrand is piecewise smooth).
Erho <- sqrt(pi / 2); Em <- 3 * sqrt(3) / (2 * pi)
radius <- Erho * Em
kappa_tri <- radius^2
R_rot <- 240L
theta <- seq(0, 2 * pi / 3, length.out = R_rot + 1L)[-(R_rot + 1L)]
psi <- (seq_len(72000L) - 0.5) * 2 * pi / 72000L
mfun <- function(t) pmax(cos(psi - t), cos(psi - t - 2 * pi / 3), cos(psi - t - 4 * pi / 3))
Mpsi <- vapply(theta, mfun, numeric(length(psi)))
Emm <- crossprod(Mpsi) / length(psi)
K_tri <- 4 * radius^2 * (2 * Emm - (pi / 2) * Em^2)
qs <- gp_quantiles((K_tri + t(K_tri)) / 2, 4e5, SEED + 23L)
rows[[length(rows) + 1L]] <- data.frame(
  q = 2L, G = 3L, kappa = kappa_tri, c90 = qs[1], c95 = qs[2], c99 = qs[3],
  grid = R_rot, draws = draws(4e5),
  method = sprintf("equilateral triangle, circumradius %.4f (numerically optimal)", radius)
)

tab <- do.call(rbind, rows)
tab <- tab[order(tab$q, tab$G), ]
rownames(tab) <- NULL
print(tab, digits = 5)

out_dir <- file.path(CV_DIR, "Results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
utils::write.csv(tab, file.path(out_dir, "table1_pivotal_critical_values.csv"), row.names = FALSE)
f3 <- function(x) formatC(x, format = "f", digits = 3)
tex <- sprintf("%d & %d & %s & %s & %s & %s \\\\",
               tab$q, tab$G, formatC(tab$kappa, format = "f", digits = 4), f3(tab$c90), f3(tab$c95), f3(tab$c99))
writeLines(tex, file.path(out_dir, "table1_pivotal_critical_values_rows.tex"))
message("Table 1 written to ", out_dir)
