# ==============================================================================
# Build the simulation tables (LaTeX rows) and figures (PDF) of Section 6
# and Section S.4 from the CSV summaries in Simulation/Results.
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

# ---- Table 1: focused location comparison, size ------------------------------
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
# well and no series is identified by colour alone. The figures are drawn at
# their printed width, so that the text is 9 points, and with cairo_pdf(), which
# embeds the fonts.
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
                 main = main, font.main = 1, cex.main = 1, xaxt = "n")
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
draw_by_n <- function(main_sum, method, title, bound = FALSE, legend = FALSE) {
  NN <- sort(unique(main_sum$N)); dg <- sort(unique(main_sum$d))
  graphics::plot(NA, xlim = range(dg), ylim = c(0, 1), xlab = expression(d), ylab = "Rejection frequency",
                 main = title, font.main = 1, cex.main = 1)
  graphics::abline(h = ALPHA, col = "grey85")
  for (k in seq_along(NN)) {
    y <- vapply(dg, function(x) getr(main_sum, N = NN[k], d = x, method = method), numeric(1))
    graphics::lines(dg, y, col = NCOL[k], lwd = 1.6); graphics::points(dg, y, col = NCOL[k], pch = NPCH[k], cex = 0.9)
  }
  leg <- paste0("n = ", NN); lc <- NCOL[seq_along(NN)]; ll <- rep(1, length(NN)); lp <- NPCH[seq_along(NN)]
  if (bound) {
    xx <- seq(0, max(dg), length.out = 200)
    graphics::lines(xx, 1 - stats::pnorm((c95 - xx^2 / (2 * pi)) / sigma2), lty = 2, lwd = 1.4)
    leg <- c(leg, "Lower bound"); lc <- c(lc, "black"); ll <- c(ll, 2); lp <- c(lp, NA)
  }
  if (legend) graphics::legend("topleft", legend = leg, col = lc, lty = ll, pch = lp, lwd = 1.5, bty = "n", cex = 0.85)
}

# ---- Figure S.1: focused location comparison (power and clustering accuracy) ----
block("focused location figure", c("location_selective_comparators_summary.csv", "location_selective_comparators_clustering.csv"), {
  comp <- rd("location_selective_comparators_summary.csv")
  acc <- rd("location_selective_comparators_clustering.csv")
  dd <- sort(unique(comp$d))
  # Only procedures that estimate the covariance matrix: Yun-He (known variance
  # by construction) and the known-covariance benchmarks are not plotted.
  meth <- c("AS-P", "MC", "Split", "SCI-PK", "Oracle")
  grDevices::cairo_pdf(file.path(FIG, "sim_location_power.pdf"), width = 6, height = 3.1, pointsize = 9)
  op <- graphics::par(mfrow = c(1, 2), mar = c(3.4, 3.6, 2, 0.6), mgp = c(2.4, 0.7, 0), cex = 1, las = 1)
  draw_lines(dd, setNames(lapply(meth, function(m) vapply(dd, function(x) getr(comp, d = x, method = m), numeric(1))), meth),
             main = "(a) Rejection frequency")
  acc <- acc[order(acc$d), ]
  draw_lines(acc$d, list("AS-P" = acc$acc_as, "Split" = acc$acc_split, "SCI-PK" = acc$acc_apuy),
             ylim = c(0.5, 1), ylab = "Share of units correctly classified", main = "(b) Partition accuracy",
             hline = NULL)
  graphics::par(op); grDevices::dev.off()
  message("  wrote Figures/sim_location_power.pdf")
})

# ---- Figure 1: local power by sample size ------------------------------------
block("power by n figure", "location_asymptotic_main_summary.csv", {
  main <- rd("location_asymptotic_main_summary.csv")
  grDevices::cairo_pdf(file.path(FIG, "sim_location_power_by_n.pdf"), width = 6, height = 2.75, pointsize = 9)
  op <- graphics::par(mfrow = c(1, 3), mar = c(3.4, 3.6, 2, 0.5), mgp = c(2.4, 0.7, 0), cex = 1, las = 1)
  draw_by_n(main, "AS-P", "(a) AS-P", bound = TRUE, legend = TRUE)
  draw_by_n(main, "Split", "(b) Sample splitting")
  draw_by_n(main, "Oracle", "(c) Oracle")
  graphics::par(op); grDevices::dev.off()
  message("  wrote Figures/sim_location_power_by_n.pdf")
  NN <- sort(unique(main$N))
  base_rows <- vapply(NN, function(n) paste0(n, " & ", paste(pct(vapply(c("AS-P", "Split", "Oracle", "Naive"),
                                                                        function(m) getr(main, N = n, d = 0, method = m), numeric(1))), collapse = " & "), " \\\\"), character(1))
  write_tex(base_rows, "sim_location_baseline_size_rows.tex")
})

# ---- Table S.3: finite-sample calibration (AS-P vs MC) -------------------------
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

# ---- Table S.4: MC test with few draws -----------------------------------------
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

# ---- Table S.5: rate condition -------------------------------------------------
block("rate table", "location_rate_condition_summary.csv", {
  rate <- rd("location_rate_condition_summary.csv")
  if ("method" %in% names(rate)) rate <- rate[rate$method == "AS-P", ]   # Edgeworth-corrected test
  rows <- vapply(sort(unique(rate$N)), function(n) {
    z <- rate[rate$N == n, ]
    g <- z$rejection_rate[z$path == "gaussian_reference"]
    f <- function(p) paste0(pct(z$rejection_rate[z$path == p]), " (", z$T[z$path == p], ")")
    paste0(n, " & ", pct(g), " & ", f("bad_T_sqrt_n"), " & ", f("boundary_T_n"), " & ", f("good_T_n2"), " \\\\")
  }, character(1))
  write_tex(rows, "sim_rate_rows.tex")
})

# ---- Tables 2 and S.6-S.8: estimated covariance matrices (script 13) -----------------------
# Reported procedures: with rho = 0 the variance estimator imposes i.i.d. errors
# (AS-iid, MC-iid); with serial correlation it is the empirical-Bayes AR(1)
# estimator (AS-EB, MC-AR1 with the parametric AR(1) reference). AS columns are
# the Edgeworth-corrected tests. The EWC comparison is written to a separate
# file that the paper does not include (one sentence in the text instead).
block("estimated-covariance tables", "location_eb_ar1_summary.csv", {
  ec <- rd("location_eb_ar1_summary.csv")
  g <- function(z, m) pct(getr(ec, part = z$part, cov = z$cov, q = z$q, G = z$G, dgp = z$dgp, N = z$N, T = z$T, method = m))
  serial <- function(dgp) dgp != "AR1(0)"
  m_as <- function(dgp) if (serial(dgp)) "AS-EB" else "AS-iid"
  m_mc <- function(dgp) if (serial(dgp)) "MC-AR1" else "MC-iid"
  lab <- c(common_shape = "Common shape", heterogeneous_shape = "Heterogeneous shape", common = "Common")
  dgp_lab <- function(d) switch(d, "AR1(0)" = "$0$", "AR1(0.5)" = "$0.5$", "AR1(0.2)" = "$0.2$",
                                "AR1(U(0,0.5))" = "$U(0,0.5)$", d)
  cells <- unique(ec[c("part", "cov", "q", "G", "dgp", "N", "T")])
  cells <- cells[order(cells$part, cells$cov, cells$q, cells$G, cells$dgp, cells$N, cells$T), ]

  # Main-text table: rows (n, T); columns rho = 0 (known, iid AS, iid MC) and
  # rho = 0.5 (known, EB AS, AR(1) MC). Panel A: common covariance (AS-P);
  # Panel B: heterogeneous shape (AS-H).
  nt <- unique(cells[cells$part == "B", c("N", "T")]); nt <- nt[order(nt$N, nt$T), ]
  main_row <- function(part, cov) vapply(seq_len(nrow(nt)), function(k) {
    vals <- unlist(lapply(c("AR1(0)", "AR1(0.5)"), function(d) {
      z <- data.frame(part = part, cov = cov, q = 2L, G = 2L, dgp = d, N = nt$N[k], T = nt$T[k])
      c(g(z, "AS-known (benchmark)"), g(z, m_as(d)), g(z, m_mc(d)))
    }))
    paste0("$(", nt$N[k], ",", nt$T[k], ")$ & ", paste(vals, collapse = " & "), " \\\\")
  }, character(1))
  write_tex(main_row("B", "common"), "sim_estcov_main_common_rows.tex")
  write_tex(main_row("A", "heterogeneous_shape"), "sim_estcov_main_heterogeneous_rows.tex")

  # Heterogeneous serial correlation rho_i ~ U(0, 0.5) (Part R).
  het_rho <- cells[cells$part == "R", ]
  rows_r <- c("% columns: design & (n,T) & AS known & AS-EB & AS-EB first order & MC known & MC-AR1",
    vapply(seq_len(nrow(het_rho)), function(k) { z <- het_rho[k, ]
      paste0(lab[[z$cov]], " & $(", z$N, ",", z$T, ")$ & ", g(z, "AS-known (benchmark)"), " & ",
             g(z, "AS-EB"), " & ", g(z, "AS-EB first order"), " & ",
             g(z, "MC-known (benchmark)"), " & ", g(z, "MC-AR1"), " \\\\") }, character(1)))
  write_tex(rows_r, "sim_estcov_hetrho_rows.tex")

  # Supplement: every q = 2, G = 2 cell, Edgeworth and first-order AS.
  full <- cells[cells$part %in% c("A", "B"), ]
  rows_f <- c("% columns: design & rho & (n,T) & AS known & AS known first order & AS estimated & AS estimated first order & MC known & MC estimated",
    vapply(seq_len(nrow(full)), function(k) { z <- full[k, ]
      paste0(lab[[z$cov]], " & ", dgp_lab(z$dgp), " & $(", z$N, ",", z$T, ")$ & ",
             g(z, "AS-known (benchmark)"), " & ", g(z, "AS-known first order (benchmark)"), " & ",
             g(z, m_as(z$dgp)), " & ", g(z, paste(m_as(z$dgp), "first order")), " & ",
             g(z, "MC-known (benchmark)"), " & ", g(z, m_mc(z$dgp)), " \\\\") }, character(1)))
  write_tex(rows_f, "sim_estcov_full_rows.tex")

  # Larger q and G (Part C), Monte Carlo test only.
  big <- cells[cells$part == "C", ]
  if (nrow(big)) {
    rows_c <- c("% columns: q & G & rho & (n,T) & MC known & MC estimated",
      vapply(seq_len(nrow(big)), function(k) { z <- big[k, ]
        paste0(z$q, " & ", z$G, " & ", dgp_lab(z$dgp), " & $(", z$N, ",", z$T, ")$ & ",
               g(z, "MC-known (benchmark)"), " & ", g(z, m_mc(z$dgp)), " \\\\") }, character(1)))
    write_tex(rows_c, "sim_estcov_qG_rows.tex")
  }

  # EWC comparison (not included in the paper).
  if (any(ec$method == "MC-EWC (comparison)")) {
    ew <- cells[cells$part %in% c("A", "B", "R"), ]
    rows_e <- c("% columns: design & rho & (n,T) & AS-EWC & MC-EWC",
      vapply(seq_len(nrow(ew)), function(k) { z <- ew[k, ]
        paste0(lab[[z$cov]], " & ", dgp_lab(z$dgp), " & $(", z$N, ",", z$T, ")$ & ",
               g(z, "AS-EWC (comparison)"), " & ", g(z, "MC-EWC (comparison)"), " \\\\") }, character(1)))
    write_tex(rows_e, "sim_estcov_ewc_comparison_rows.tex")
  }
})

# ---- Table S.9: (q, G) = (2, 3) pivotal test (script 12) ---------------------------------
block("q2 G3 table", "location_q2_G3_summary.csv", {
  g3 <- rd("location_q2_G3_summary.csv")
  rows <- c("% columns: n & AS-P known & AS-P estimated (pooled iid, Edgeworth) & MC estimated (pooled iid, Wishart reference) & share of samples where the routine misses a better optimum",
    vapply(sort(unique(g3$N)), function(n) paste0(n, " & ",
      pct(getr(g3, N = n, method = "AS-P (known covariance)")), " & ",
      pct(getr(g3, N = n, method = "AS-P")), " & ",
      pct(getr(g3, N = n, method = "MC")), " & ",
      pct(g3$share_missed_optimum[g3$N == n][1L]), " \\\\"), character(1)))
  write_tex(rows, "sim_q2_G3_rows.tex")
})

# ---- Table S.10: general G ------------------------------------------------------
block("general-G table", "location_general_G_summary.csv", {
  gg <- rd("location_general_G_summary.csv")
  rows <- vapply(sort(unique(gg$N)), function(n) paste0(n, " & ", paste(pct(vapply(2:5, function(G) getr(gg, N = n, G = G, method = "AS-P"), numeric(1))), collapse = " & "), " \\\\"), character(1))
  write_tex(rows, "sim_general_G_rows.tex")
})

# ---- Table S.2 and Figure S.2: regression ----------------------------------------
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
  grDevices::cairo_pdf(file.path(FIG, "sim_regression_power.pdf"), width = 6, height = 3.1, pointsize = 9)
  op <- graphics::par(mfrow = c(1, 2), mar = c(3.4, 3.6, 2, 0.6), mgp = c(2.4, 0.7, 0), cex = 1, las = 1)
  draw_lines(dd, setNames(lapply(meth, function(m) vapply(dd, function(x) getr(reg, d = x, method = m), numeric(1))), meth),
             main = "(a) Rejection frequency")
  if (!is.null(acc)) {
    acc <- acc[order(acc$d), ]
    draw_lines(acc$d, list("AS-P" = acc$acc_as, "Split" = acc$acc_split, "SCI-PCR" = acc$acc_akgun_okui),
               ylim = c(0.5, 1), ylab = "Share of units correctly classified",
               main = "(b) Partition accuracy", hline = NULL)
  }
  graphics::par(op); grDevices::dev.off()
  message("  wrote Figures/sim_regression_power.pdf")
})

message("Paper output written to ", OUT)