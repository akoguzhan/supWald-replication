# Simulation design for the sup-Wald paper

The scripts follow Section 6 of the paper. The asymptotic test is the main
procedure; the Monte Carlo (MC) test is run in the focused comparisons and in
two dedicated MC experiments. Every MC p-value is a genuine MC test: each
replication draws its own B Gaussian reference samples and reruns the same
clustering routine (same starts, iteration cap and Kmeans seed) on each.

| script | paper | content |
| --- | --- | --- |
| `00_dgp_sanity_check.R` | – | covariance construction checks |
| `01_location_baseline.R` | Fig. 1 | AS-P, split and oracle size and local power by n, q = G = 2, n in {30,...,240}, T = 100, d in {0,...,5}; pooled EWC covariance; AS-P with known covariance as benchmark |
| `02_location_robustness.R` | – | superseded by `11` and no longer run by `run_all.R` |
| `03_location_number_groups.R` | Table 7 | AS-P for q = 1, G = 2,...,5 (exact 1-d Kmeans by dynamic programming), T = 100, pooled EWC variance; known variance as benchmark |
| `04_regression_static_grouped.R` | Table 8, Fig. 3 | static grouped-slope model, n = 64, T = 256: AS-P, MC (B = 199, exact with estimated sigma^2), split, SCI-PCR, naive, oracle |
| `07_location_comparators.R` | Table 2, Fig. 2 | focused location comparison, n = 60, T = 100: AS-P and MC with pooled EWC covariance (MC with the exact pooled Wishart reference), split, Yun-He (known variance by construction), SCI-PK, naive, oracle; AS-P and MC with known covariance as benchmarks |
| `08_location_mc_finite_sample.R` | Table 3 | benchmark with known covariance: AS-P vs MC (B = 999) under the spherical Gaussian null, n in {15,30,60,120} |
| `09_location_rate_condition.R` | Table 5 | benchmark with known covariance: Bernoulli(0.1) innovations on the paths T ~ sqrt(n), T = n, T = n^2 |
| `10_location_mc_small_B.R` | Table 4 | MC test with B in {19,29,39,99}: spherical (10 starts / single start), heterogeneous known covariances, feasible chi2(4) with estimated covariance; power for B in {19,39,99,499} |
| `11_location_estimated_covariance.R` | Table 6 | AR(1) errors, covariance matrices estimated by EWC: heterogeneous arrays (MC with Wishart reference, AS-H), common covariance (AS-P and exact MC with pooled EWC), application-like designs (q = 4, n = 49, T = 504; q = 3, n = 29, T = 80; G = 2, 3); known-covariance benchmarks; Bartlett and plug-in versions for comparison. rho = 0.8 cells are run but not reported |
| `12_location_q2_G3_pivotal.R` | new table | pivotal test for (q, G) = (2, 3) with pooled EWC covariance, AS-P and exact MC; known covariance as benchmark; optimization diagnostic |
| `make_paper_output.R` | Tables 2-8, Figs. 1-3 | writes the table rows (`Tables/sim_*.tex`) and the figures to `SUPWALD_PAPER_DIR` (default `Paper/`) |

## Covariance estimation

All feasible procedures estimate the long-run covariance matrices with the EWC
estimator of `R/feasible_covariance.R` (K cosines by Sun's 2013 rule applied to
the cross-sectional average), the estimator used in the applications. With a
common covariance matrix the estimate is pooled over units, and the Monte Carlo
test draws the pooled estimate from its Wishart law, which makes it exact under
Gaussian errors. With unit-specific covariance matrices the Monte Carlo test
redraws each unit's matrix from Wishart(Omega_hat_i, K)/K in every reference
sample. Procedures with known covariance matrices are benchmarks.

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

`SUPWALD_MODE=quick` gives a smoke test. Replication counts can be overridden
with `SUPWALD_AS_MAIN_REPS`, `SUPWALD_AS_POWER_REPS`, `SUPWALD_AS_ROBUST_REPS`,
`SUPWALD_AS_RATE_REPS`, `SUPWALD_AS_GENERAL_G_REPS`, `SUPWALD_COMPARATOR_REPS`,
`SUPWALD_TARGET_MC_REPS`, `SUPWALD_TARGET_MC_DRAWS`, `SUPWALD_SMALL_B_REPS`,
`SUPWALD_SMALL_B_POWER_REPS`; Kmeans and MC settings of the focused comparisons
with `SUPWALD_COMPARISON_NSTART` and `SUPWALD_COMPARISON_MC_DRAWS`. Individual
experiments are switched off with `SUPWALD_RUN_COMPARATORS=false`,
`SUPWALD_RUN_TARGETED_MC=false`, `SUPWALD_RUN_SMALL_B=false`, and
`SUPWALD_RUN_YUN_HE=false`.

The long experiments (04, 07, 08, 10) write checkpoints to
`Results/checkpoints`, so an interrupted run resumes where it stopped.

Experiments 07 and 10 account for most of the running time; on a 2-core Linux
machine each takes on the order of an hour.
