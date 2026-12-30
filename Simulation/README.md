# Simulation design for the sup-Wald paper

The scripts follow Sections 6 and S.4 of the paper. The asymptotic test is the main
procedure; the Monte Carlo (MC) test is run in the focused comparisons and in
two dedicated MC experiments. Every MC p-value is a genuine MC test: each
replication draws its own B Gaussian reference samples and reruns the same
clustering routine (same starts, iteration cap and Kmeans seed) on each.

| script | paper | content |
| --- | --- | --- |
| `00_dgp_sanity_check.R` | – | covariance construction checks |
| `01_location_baseline.R` | Fig. 1 | AS-P, split and oracle size and local power by n, q = G = 2, n in {30,...,240}, T = 100, d in {0,...,5}; pooled sample covariance (i.i.d. imposed); AS-P Edgeworth-corrected, first-order version kept as a column; AS-P with known covariance as benchmark |
| `02_location_robustness.R` | – | superseded by `13` and no longer run by `run_all.R` |
| `03_location_number_groups.R` | Table S.10 | AS-P for q = 1, G = 2,...,5 (exact 1-d Kmeans by dynamic programming), T = 100, pooled sample variance (i.i.d. imposed); Edgeworth-corrected and first-order; known variance as benchmark |
| `04_regression_static_grouped.R` | Table S.2, Fig. S.2 | static grouped-slope model, n = 64, T = 256: AS-P, MC (B = 199, exact with estimated sigma^2), split, SCI-PCR, naive, oracle; AS-P Edgeworth-corrected (first order as a column) |
| `07_location_comparators.R` | Table 1, Fig. S.1 | focused location comparison, n = 60, T = 100: AS-P (Edgeworth) and MC with the pooled sample covariance (i.i.d. imposed; MC with the exact pooled Wishart reference), split, Yun-He (known variance by construction), SCI-PK, naive, oracle; AS-P and MC with known covariance as benchmarks |
| `08_location_mc_finite_sample.R` | Table S.3 | benchmark with known covariance: AS-P vs MC (B = 999) under the spherical Gaussian null, n in {15,30,60,120} |
| `09_location_rate_condition.R` | Table S.5 | benchmark with known covariance: Bernoulli(0.1) innovations on the paths T ~ sqrt(n), T = n, T = n^2 |
| `10_location_mc_small_B.R` | Table S.4 | MC test with B in {19,29,39,99}: spherical (10 starts / single start), heterogeneous known covariances, feasible chi2(4) with estimated covariance; power for B in {19,39,99,499} |
| `11_location_estimated_covariance.R` | – | EWC version of Tables 2 and S.6; superseded by `13` and no longer run |
| `13_location_eb_ar1.R` | Tables 2 and S.6-S.8 | estimated covariance matrices. Part B: common covariance; Part A: common-shape and heterogeneous-shape arrays; rho in {0, 0.5}, (n,T) in {(30,80),(50,200),(50,500),(100,500)}. Part R: heterogeneous rho_i ~ U(0, 0.5). Part C: application-like designs (q = 4, n = 49, T = 504, rho in {0, 0.2}; q = 3, n = 29, T = 80, rho = 0.5; G = 2, 3), MC only. Procedures: i.i.d.-imposed covariance (AS-iid, MC-iid with Wishart reference), EB-AR(1) covariance (AS-EB, MC-AR1 with the parametric AR(1) reference), known covariance (benchmarks); EWC with fixed K as an unreported comparison (`SUPWALD_EB_EWC=false` skips it) |
| `12_location_q2_G3_pivotal.R` | Table S.9 | pivotal test for (q, G) = (2, 3) with the pooled sample covariance (i.i.d. imposed), AS-P (Edgeworth and first order) and exact MC; known covariance as benchmark; optimization diagnostic |
| `make_paper_output.R` | Tables 1-2 and S.2-S.10, Figs. 1, S.1 and S.2 | writes the table rows (`Tables/sim_*.tex`) and the figures to `SUPWALD_PAPER_DIR` (default `Paper/`) |

## Covariance estimation

Two classes of feasible procedures are reported.

* i.i.d. errors: the variance estimator imposes the i.i.d. assumption (sample
  covariance, divisor T - 1, pooled over units when the covariance is common).
  With a common covariance matrix the Monte Carlo test draws the pooled
  estimate from its Wishart law, which makes it exact under Gaussian errors.
* Serially correlated errors: the form of the dependence is known (AR(1)) and
  its parameter is not. The empirical-Bayes AR(1) estimator of
  `R/feasible_covariance.R` (`fc_eb_ar1`) estimates each unit's AR(1)
  coefficient by OLS, applies Kendall's bias correction and shrinks it towards
  the cross-sectional mean; the long-run covariance is f_T(rho_i) Sigma_u,i.
  The Monte Carlo test uses the parametric AR(1) reference: each reference panel
  is simulated from the fitted model and the covariances are re-estimated in it
  (`fc_ar1_reference_draw`).

The EWC estimator of Akgun et al. (fixed K) is computed in `13` for comparison
only; it over-rejects and is not reported. Procedures with known covariance
matrices are benchmarks.

## Edgeworth correction

The asymptotic tests (AS-P, AS-H) use the second-order corrected critical value
c(alpha) + b(alpha) / sqrt(n) (`R/edgeworth.R`). The constants b are estimated
once by `Critical Values/edgeworth_constants.R` (written to
`Critical Values/Results/edgeworth_constants.csv`); `run_all.R` computes them
first when the file is missing or was computed in another mode. The
first-order test is kept as an extra column ("first order").

## Comparator code

* SCI-PK (APUY): R package PanelKmeansInference 0.2.4, installed from
  `akoguzhan/PanelKmeansInference@v0.2.4` (joint selective homogeneity test,
  decomposition in the metric of the estimated long-run covariance; Rcpp is
  used for the truncation-set walk if available).
* SCI-PCR (Akgun-Okui): R package ClusterwiseInference 0.3.0, installed from
  `akoguzhan/ClusterwiseInference@v0.3.0` (general-covariance decomposition).
* Yun-He: `Data/External/YunHe` (needs `KmeansInference` and `bazar` from GitHub).

A comparator whose code cannot be loaded is reported as NA with a warning; the
run continues.

## Running

```
Rscript Simulation/run_all.R           # all paper experiments (SUPWALD_MODE=paper)
Rscript Simulation/make_paper_output.R # tables and figures for Section 6
```

The output goes to `Paper/Tables` and `Paper/Figures`, which `Paper/main_sup_wald.tex`
reads. The paper shows a placeholder for any table or figure whose file does not
exist yet, so it compiles at every stage.

Run a pilot first: `SUPWALD_MODE=pilot` uses reduced replication counts and
reference draws (e.g. 100 replications and B = 99 in `13`) and writes the same
result files, so the tables can be inspected before the full run. Then run with
`SUPWALD_MODE=paper` (the default). Delete `Simulation/Results` (including
`checkpoints`) between the pilot and the paper run, or keep it: checkpoints are
keyed by the settings, so the paper run does not reuse pilot units.

`SUPWALD_MODE=quick` gives a smoke test. Replication counts can be overridden
with `SUPWALD_AS_MAIN_REPS`, `SUPWALD_AS_POWER_REPS`, `SUPWALD_AS_ROBUST_REPS`,
`SUPWALD_AS_RATE_REPS`, `SUPWALD_AS_GENERAL_G_REPS`, `SUPWALD_COMPARATOR_REPS`,
`SUPWALD_TARGET_MC_REPS`, `SUPWALD_TARGET_MC_DRAWS`, `SUPWALD_SMALL_B_REPS`,
`SUPWALD_SMALL_B_POWER_REPS`; Kmeans and MC settings of the focused comparisons
with `SUPWALD_COMPARISON_NSTART` and `SUPWALD_COMPARISON_MC_DRAWS`. Individual
experiments are switched off with `SUPWALD_RUN_COMPARATORS=false`,
`SUPWALD_RUN_TARGETED_MC=false`, `SUPWALD_RUN_SMALL_B=false`, and
`SUPWALD_RUN_YUN_HE=false`.

The long experiments (04, 07, 08, 10, 12, 13) write checkpoints to
`Results/checkpoints`, so an interrupted run resumes where it stopped.

Experiments 07 and 10 account for most of the running time; on a 2-core Linux
machine each takes on the order of an hour.
