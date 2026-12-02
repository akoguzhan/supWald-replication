# ==============================================================================
# Build the simulation tables (LaTeX rows) and figures (PDF) of Section 6 of
# the paper from the CSV summaries in Simulation/Results.
#
#   Rscript Simulation/make_paper_output.R
#
# Output goes to SUPWALD_PAPER_DIR (default: the Paper/ folder of the project):
#   <dir>/Tables/sim_*.tex     table rows read by main_sup_wald.tex
#   <dir>/Figures/sim_*.pdf    figures included by main_sup_wald.tex A table whose results file is missing is skipped with a
# message, so the script can be run after any subset of the experiments; the
# paper then shows a placeholder row for it.
# Rejection frequencies are in percent; standard errors are binomial.
# ==============================================================================

if (!requireNamespace("here", quietly = TRUE)) install.packages("here", repos = "https://cloud.r-project.org")
source(here::here("R", "00_config.R"))
source(sw_path("R", "core_utils.R"))
source(sw_path("R", "asymptotic_tests.R"))

RES <- SIM_RESULTS_DIR
OUT <- Sys.getenv("SUPWALD_PAPER_DIR", unset = sw_path("Paper"))
TEX <- file.path(OUT, "Tables"); FIG <- file.path(OUT, "Figures")
dir.create(TEX, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG, recursive = TRUE, showWarnings = FALSE)

has <- function(f) file.exists(file.path(RES, f))
rd <- function(f) utils::read.csv(file.path(RES, f), stringsAsFactors = FALSE)
pct <- function(x, digits = 1) ifelse(is.finite(x), formatC(100 * x, format = "f", digits = digits), "--")
se_pct <- function(r, n) pct(sqrt(r * (1 - r) / n), 1)
pick <- function(s, col, ...) {
  cond <- list(...); idx <- rep(TRUE, nrow(s))
  for (nm in names(cond)) idx <- idx & s[[nm]] == cond[[nm]]
  if (sum(idx) != 1L) return(NA_real_)
  s[[col]][idx]
}
getr <- function(s, ...) pick(s, "rejection_rate", ...)
getn <- function(s, ...) pick(s, "n_valid", ...)
write_tex <- function(lines, name) {
  lines <- lines[!grepl("^%", lines)]   # column descriptions stay in this script
  writeLines(lines, file.path(TEX, name))
  message("  wrote Tables/", name)
}
block <- function(label, files, expr) {
  if (!all(vapply(files, has, logical(1)))) {
    message("Skipping ", label, ": missing ", paste(files[!vapply(files, has, logical(1))], collapse = ", "))
    return(invisible(FALSE))
  }
  ok <- tryCatch({ force(expr); TRUE }, error = function(e) {
    message("Skipping ", label, ": ", conditionMessage(e)); FALSE
  })
  invisible(ok)
}
c95 <- as_common_g2_reference()$critical_95   # c_{2,2}(0.95) used by AS-P
sigma2 <- sqrt((8 / pi) * (1 - 2 / pi))

# ---- Table 2: focused location comparison, size ------------------------------
block("location size table", c("location_selective_comparators_summary.csv", "location_selective_comparators_validity.csv"), {
  comp <- rd("location_selective_comparators_summary.csv")
  meth <- c("AS-P", "MC", "Split", "Yun-He", "SCI-PK", "Naive", "Oracle")
  r0 <- vapply(meth, function(m) getr(comp, d = 0, method = m), numeric(1))
  n0 <- vapply(meth, function(m) getn(comp, d = 0, method = m), numeric(1))
  valid <- rd("location_selective_comparators_validity.csv")
  write_tex(c(
    paste0("$(", comp$N[1], ",", comp$T[1], ")$ & ", paste(pct(r0), collapse = " & "), " \\\\"),
    paste0(" & ", paste0("(", se_pct(r0, n0), ")", collapse = " & "), " \\\\"),
    sprintf("%% Share of replications with a valid p-value, minimum over d: SCI-PK %.3f, Yun-He %.3f.",
            min(valid$apuy_valid), min(valid$yun_he_valid))
  ), "sim_location_size_rows.tex")
})

# ---- Figures: shared plotting helper -----------------------------------------
# Grey scale with distinct line types and markers, so that the figures print
# well and no series is identified by colour alone.
STY <- list(
  "AS-P"    = list(col = "#000000", lty = 1, pch = 16),
  "MC"      = list(col = "#000000", lty = 2, pch = 1),
  "Split"   = list(col = "#606060", lty = 3, pch = 17),
  "Yun-He"  = list(col = "#8c8c8c", lty = 4, pch = 4),
  "SCI-PK"  = list(col = "#606060", lty = 5, pch = 15),
  "SCI-PCR" = list(col = "#606060", lty = 5, pch = 15),
  "Oracle"  = list(col = "#a8a8a8", lty = 1, pch = 18)
)
draw_lines <- function(x, ylist, legend_pos = "topleft", ylim = c(0, 1), ylab = "Rejection frequency",
                       main = "", xticks = x, hline = ALPHA) {
  graphics::plot(NA, xlim = range(x), ylim = ylim, xlab = expression(d), ylab = ylab,
                 main = main, font.main = 1, xaxt = "n")
  graphics::axis(1, at = xticks)
  if (!is.null(hline)) graphics::abline(h = hline, col = "grey85", lwd = 1)
  for (m in names(ylist)) {
    st <- STY[[m]]
    graphics::lines(x, ylist[[m]], col = st$col, lty = st$lty, lwd = 1.6)
    graphics::points(x, ylist[[m]], col = st$col, pch = st$pch, cex = 1.05)
  }
  if (!is.null(legend_pos)) {
    graphics::legend(legend_pos, legend = names(ylist), col = sapply(STY[names(ylist)], `[[`, "col"),
                     lty = sapply(STY[names(ylist)], `[[`, "lty"), pch = sapply(STY[names(ylist)], `[[`, "pch"),
                     lwd = 1.6, bty = "n", cex = 0.85)
  }
}
NCOL <- c("#c4c4c4", "#8c8c8c", "#505050", "#000000"); NPCH <- c(1, 2, 0, 16)
draw_by_n <- function(main_sum, method, title, bound = FALSE) {
  NN <- sort(unique(main_sum$N)); dg <- sort(unique(main_sum$d))
  graphics::plot(NA, xlim = range(dg), ylim = c(0, 1), xlab = expression(d), ylab = "Rejection frequency",
                 main = title, font.main = 1)
  graphics::abline(h = ALPHA, col = "grey85")
  for (k in seq_along(NN)) {
    y <- vapply(dg, function(x) getr(main_sum, N = NN[k], d = x, method = method), numeric(1))
    graphics::lines(dg, y, col = NCOL[k], lwd = 1.6); graphics::points(dg, y, col = NCOL[k], pch = NPCH[k], cex = 0.9)
  }
  leg <- paste0("n = ", NN); lc <- NCOL[seq_along(NN)]; ll <- rep(1, length(NN)); lp <- NPCH[seq_along(NN)]
  if (bound) {
    xx <- seq(0, max(dg), length.out = 200)
    graphics::lines(xx, 1 - stats::pnorm((c95 - xx^2 / (2 * pi)) / sigma2), lty = 2, lwd = 1.4)
    leg <- c(leg, "Asymptotic lower bound"); lc <- c(lc, "black"); ll <- c(ll, 2); lp <- c(lp, NA)
  }
  graphics::legend("topleft", legend = leg, col = lc, lty = ll, pch = lp, lwd = 1.5, bty = "n", cex = 0.85)
}

# ---- Figure 1: focused location comparison (power and clustering accuracy) ----
block("focused location figure", c("location_selective_comparators_summary.csv", "location_selective_comparators_clustering.csv"), {
  comp <- rd("location_selective_comparators_summary.csv")
  acc <- rd("location_selective_comparators_clustering.csv")
  dd <- sort(unique(comp$d))
  # Only procedures that estimate the covariance matrix: Yun-He (known variance
  # by construction) and the known-covariance benchmarks stay in Table 2.
  meth <- c("AS-P", "MC", "Split", "SCI-PK", "Oracle")
  grDevices::pdf(file.path(FIG, "sim_location_power.pdf"), width = 9, height = 4.2)
  op <- graphics::par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.2, 0.8), cex = 0.85, las = 1)
  draw_lines(dd, setNames(lapply(meth, function(m) vapply(dd, function(x) getr(comp, d = x, method = m), numeric(1))), meth),
             main = "(a) Rejection frequency")
  acc <- acc[order(acc$d), ]
  draw_lines(acc$d, list("AS-P" = acc$acc_as, "Split" = acc$acc_split, "SCI-PK" = acc$acc_apuy),
             ylim = c(0.5, 1), ylab = "Share of units correctly classified", main = "(b) Accuracy of the estimated partition",
             hline = NULL)
  graphics::par(op); grDevices::dev.off()
  message("  wrote Figures/sim_location_power.pdf")
})

# ---- Figure 2: local power by sample size ------------------------------------
block("power by n figure", "location_asymptotic_main_summary.csv", {
  main <- rd("location_asymptotic_main_summary.csv")
  grDevices::pdf(file.path(FIG, "sim_location_power_by_n.pdf"), width = 10, height = 3.8)
  op <- graphics::par(mfrow = c(1, 3), mar = c(4.2, 4.2, 2.2, 0.6), cex = 0.85, las = 1)
  draw_by_n(main, "AS-P", "(a) AS-P", bound = TRUE)
  draw_by_n(main, "Split", "(b) Sample splitting")
  draw_by_n(main, "Oracle", "(c) Oracle")
  graphics::par(op); grDevices::dev.off()
  message("  wrote Figures/sim_location_power_by_n.pdf")
  NN <- sort(unique(main$N))
  base_rows <- vapply(NN, function(n) paste0(n, " & ", paste(pct(vapply(c("AS-P", "Split", "Oracle", "Naive"),
                                                                        function(m) getr(main, N = n, d = 0, method = m), numeric(1))), collapse = " & "), " \\\\"), character(1))
  write_tex(base_rows, "sim_location_baseline_size_rows.tex")
})

# ---- Table 3: finite-sample calibration (AS-P vs MC) -------------------------
block("MC calibration table", c("location_mc_finite_sample_summary.csv", "location_mc_finite_sample_calibration.csv"), {
  mcs <- rd("location_mc_finite_sample_summary.csv")
  cal <- rd("location_mc_finite_sample_calibration.csv")
  if (!all(c("as_W_critical_95", "mean_mc_W_critical_95") %in% names(cal))) {
    stop("calibration file is from the previous version of 08_location_mc_finite_sample.R; rerun it")
  }
  rows <- vapply(sort(unique(mcs$N)), function(n) {
    ra <- getr(mcs, N = n, method = "AS-P"); rm <- getr(mcs, N = n, method = "MC"); nn <- getn(mcs, N = n, method = "MC")
    cc <- cal[cal$N == n, ]
    paste0(n, " & ", pct(ra), " & (", se_pct(ra, nn), ") & ", pct(rm), " & (", se_pct(rm, nn), ") & ",
           formatC(cc$as_W_critical_95, format = "f", digits = 2), " & ",
           formatC(cc$mean_mc_W_critical_95, format = "f", digits = 2), " \\\\")
  }, character(1))
  write_tex(rows, "sim_mc_calibration_rows.tex")
})

# ---- Table 4: MC test with few draws -----------------------------------------
block("small-B table", c("location_mc_small_B_summary.csv", "location_mc_small_B_power_summary.csv"), {
  sb <- rd("location_mc_small_B_summary.csv")
  Bs <- sort(unique(sb$B)); des <- c("A1", "A2", "A3", "A4")
  lab <- c(A1 = "A1: spherical, 10 starts", A2 = "A2: spherical, one start",
           A3 = "A3: heterogeneous $\\Omega_i$", A4 = "A4: $\\chi^2_4$, $\\widehat\\Omega$")
  ex <- c()
  for (a in c(0.05, 0.10)) for (B in Bs) ex <- c(ex, pct(floor(a * (B + 1) + 1e-9) / (B + 1)))
  rows <- c(paste0("\\multicolumn{2}{l}{Exact level} & ", paste(ex, collapse = " & "), " \\\\"), "\\addlinespace")
  for (dg in des) {
    for (n in sort(unique(sb$N))) {
      vals <- c()
      for (a in c(0.05, 0.10)) for (B in Bs) {
        vals <- c(vals, pct(sb$rejection_rate[sb$design == dg & sb$N == n & sb$B == B & abs(sb$alpha - a) < 1e-9]))
      }
      first <- if (n == min(sb$N)) lab[[dg]] else ""
      rows <- c(rows, paste0(first, " & ", n, " & ", paste(vals, collapse = " & "), " \\\\"))
    }
    if (dg != tail(des, 1)) rows <- c(rows, "\\addlinespace")
  }
  write_tex(rows, "sim_mc_small_B_rows.tex")
  sbp <- rd("location_mc_small_B_power_summary.csv")
  pm <- c("AS-P", paste0("MC B=", c(19, 39, 99, 499)))
  pw <- vapply(sort(unique(sbp$d)), function(x) paste0(" & ", x, " & ",
                                                       paste(pct(vapply(pm, function(m) getr(sbp, d = x, method = m), numeric(1))), collapse = " & "), " & & & \\\\"), character(1))
  write_tex(pw, "sim_mc_small_B_power_rows.tex")
})

# ---- Table 5: rate condition -------------------------------------------------
block("rate table", "location_rate_condition_summary.csv", {
  rate <- rd("location_rate_condition_summary.csv")
  rows <- vapply(sort(unique(rate$N)), function(n) {
    z <- rate[rate$N == n, ]
    g <- z$rejection_rate[z$path == "gaussian_reference"]
    f <- function(p) paste0(pct(z$rejection_rate[z$path == p]), " (", z$T[z$path == p], ")")
    paste0(n, " & ", pct(g), " & ", f("bad_T_sqrt_n"), " & ", f("boundary_T_n"), " & ", f("good_T_n2"), " \\\\")
  }, character(1))
  write_tex(rows, "sim_rate_rows.tex")
})

# ---- Table 6: estimated covariance matrices (script 11) -----------------------
# Cells with rho = 0.8 are run but not reported (see 11_location_estimated_covariance.R).
block("estimated-covariance tables", "location_estimated_covariance_summary.csv", {
  ec <- rd("location_estimated_covariance_summary.csv")
  ec <- ec[ec$rho < 0.8, ]
  key <- function(z) paste(z$part, z$cov, z$q, z$G, z$rho, z$N, z$T)
  cells <- unique(ec[c("part", "cov", "q", "G", "rho", "N", "T")])
  cells <- cells[order(cells$part, cells$cov, cells$q, cells$G, cells$rho, cells$N), ]
  lab <- c(common_shape = "Common shape", heterogeneous_shape = "Heterogeneous shape", common = "Common")
  g <- function(z, m) pct(getr(ec, part = z$part, cov = z$cov, q = z$q, G = z$G, rho = z$rho, N = z$N, T = z$T, method = m))
  het <- cells[cells$part %in% c("A", "C"), ]
  rows_h <- c("% columns: design & q & G & rho & (n,T) & AS-H known & AS-H estimated (EWC) & MC known & MC estimated (EWC, Wishart reference)",
    vapply(seq_len(nrow(het)), function(k) { z <- het[k, ]
      paste0(lab[[z$cov]], " & ", z$q, " & ", z$G, " & ", z$rho, " & $(", z$N, ",", z$T, ")$ & ",
             g(z, "AS-H-known (benchmark)"), " & ", g(z, "AS-H-EWC"), " & ",
             g(z, "MC-known (benchmark)"), " & ", g(z, "MC-EWC-W (proposed)"), " \\\\") }, character(1)))
  write_tex(rows_h, "sim_estcov_heterogeneous_rows.tex")
  com <- cells[cells$part == "B", ]
  rows_c <- c("% columns: rho & (n,T) & AS-P known & AS-P estimated (pooled EWC) & MC estimated (pooled EWC, Wishart reference, exact)",
    vapply(seq_len(nrow(com)), function(k) { z <- com[k, ]
      paste0(z$rho, " & $(", z$N, ",", z$T, ")$ & ", g(z, "AS-P-known (benchmark)"), " & ",
             g(z, "AS-P-EWC (pooled)"), " & ", g(z, "MC-EWC-W (proposed)"), " \\\\") }, character(1)))
  write_tex(rows_c, "sim_estcov_common_rows.tex")
  # Main-text table: rows (n, T); columns rho = 0 and rho = 0.5, each with the
  # asymptotic test with known covariance (benchmark), the asymptotic test with
  # EWC estimates and the Monte Carlo test with EWC estimates and Wishart
  # reference. Panel A: common covariance (AS-P); Panel B: heterogeneous shape (AS-H).
  nt <- unique(cells[cells$part == "B", c("N", "T")]); nt <- nt[order(nt$N, nt$T), ]
  main_row <- function(part, cov, m_known, m_est) vapply(seq_len(nrow(nt)), function(k) {
    vals <- unlist(lapply(c(0, 0.5), function(r) {
      z <- data.frame(part = part, cov = cov, q = 2L, G = 2L, rho = r, N = nt$N[k], T = nt$T[k])
      c(g(z, m_known), g(z, m_est), g(z, "MC-EWC-W (proposed)"))
    }))
    paste0("$(", nt$N[k], ",", nt$T[k], ")$ & ", paste(vals, collapse = " & "), " \\\\")
  }, character(1))
  write_tex(main_row("B", "common", "AS-P-known (benchmark)", "AS-P-EWC (pooled)"), "sim_estcov_main_common_rows.tex")
  write_tex(main_row("A", "heterogeneous_shape", "AS-H-known (benchmark)", "AS-H-EWC"), "sim_estcov_main_heterogeneous_rows.tex")
})

# ---- (q, G) = (2, 3) pivotal test (script 12) ---------------------------------
block("q2 G3 table", "location_q2_G3_summary.csv", {
  g3 <- rd("location_q2_G3_summary.csv")
  rows <- c("% columns: n & AS-P known & AS-P estimated (pooled EWC) & MC estimated (pooled EWC, Wishart reference) & share of samples where the routine misses a better optimum",
    vapply(sort(unique(g3$N)), function(n) paste0(n, " & ",
      pct(getr(g3, N = n, method = "AS-P-known (benchmark)")), " & ",
      pct(getr(g3, N = n, method = "AS-P-EWC (pooled)")), " & ",
      pct(getr(g3, N = n, method = "MC-EWC-W (pooled, exact)")), " & ",
      pct(g3$share_missed_optimum[g3$N == n][1L]), " \\\\"), character(1)))
  write_tex(rows, "sim_q2_G3_rows.tex")
})

# ---- Table 7: general G ------------------------------------------------------
block("general-G table", "location_general_G_summary.csv", {
  gg <- rd("location_general_G_summary.csv")
  rows <- vapply(sort(unique(gg$N)), function(n) paste0(n, " & ", paste(pct(vapply(2:5, function(G) getr(gg, N = n, G = G, method = "AS-P"), numeric(1))), collapse = " & "), " \\\\"), character(1))
  write_tex(rows, "sim_general_G_rows.tex")
})

# ---- Table 8 and Figure 2: regression ----------------------------------------
block("regression table and figure", c("regression_static_grouped_summary.csv", "regression_static_grouped_validity.csv"), {
  reg <- rd("regression_static_grouped_summary.csv")
  if (!"MC" %in% reg$method) stop("regression results are from the previous version of 04_regression_static_grouped.R; rerun it")
  rmeth <- c("AS-P", "MC", "Split", "SCI-PCR", "Naive", "Oracle")
  rr <- vapply(rmeth, function(m) getr(reg, d = 0, method = m), numeric(1))
  rn <- vapply(rmeth, function(m) getn(reg, d = 0, method = m), numeric(1))
  rv <- rd("regression_static_grouped_validity.csv")
  write_tex(c(
    paste0("$(", reg$N[1], ",", reg$T[1], ")$ & ", paste(pct(rr), collapse = " & "), " \\\\"),
    paste0(" & ", paste0("(", se_pct(rr, rn), ")", collapse = " & "), " \\\\"),
    sprintf("%% Share of replications with a valid SCI-PCR p-value, minimum over d: %.3f.", min(rv[[2]]))
  ), "sim_regression_size_rows.tex")
  acc <- if (has("regression_static_grouped_clustering.csv")) rd("regression_static_grouped_clustering.csv") else NULL
  dd <- sort(unique(reg$d))
  meth <- c("AS-P", "MC", "Split", "SCI-PCR", "Oracle")
  grDevices::pdf(file.path(FIG, "sim_regression_power.pdf"), width = 9, height = 4.2)
  op <- graphics::par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.2, 0.8), cex = 0.85, las = 1)
  draw_lines(dd, setNames(lapply(meth, function(m) vapply(dd, function(x) getr(reg, d = x, method = m), numeric(1))), meth),
             main = "(a) Rejection frequency")
  if (!is.null(acc)) {
    acc <- acc[order(acc$d), ]
    draw_lines(acc$d, list("AS-P" = acc$acc_as, "Split" = acc$acc_split, "SCI-PCR" = acc$acc_akgun_okui),
               ylim = c(0.5, 1), ylab = "Share of units correctly classified",
               main = "(b) Accuracy of the estimated partition", hline = NULL)
  }
  graphics::par(op); grDevices::dev.off()
  message("  wrote Figures/sim_regression_power.pdf")
})

message("Paper output written to ", OUT)